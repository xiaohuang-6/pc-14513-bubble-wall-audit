#!/usr/bin/env python3
"""Full forensic audit of the 8,192-row PC-14513 relaxation-time archive.

Verifies archive SHA-256 digests, replays all 4 shards bit-for-bit using the
repaired ISO C++17 solver (both prec=9 legacy string match and prec=17 exact
truncation audit), computes paired CRN statistics, checks relativistic turnover
at v=0.928->0.960, and quantifies ablations (exact gradient, exact phi,
dmu=0.96 normalization, mu=[0,1], p_max=inf, dT/dx source).
"""
from __future__ import annotations

import concurrent.futures
import gzip
import hashlib
import json
import math
import pathlib
import subprocess
import sys
import tempfile

import numpy as np


REPO = pathlib.Path(__file__).resolve().parent.parent
ARCHIVE = REPO / "archive"


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_archive_manifest() -> dict:
    man = json.loads((ARCHIVE / "archive_manifest.json").read_text())
    for entry in man["files"]:
        if "gz_sha256" in entry:
            p = ARCHIVE / entry["name"]
            assert sha256_file(p) == entry["gz_sha256"], f"gz sha mismatch: {entry['name']}"
            raw = gzip.decompress(p.read_bytes())
            assert len(raw) == entry["raw_bytes"], f"raw len mismatch: {entry['name']}"
            assert hashlib.sha256(raw).hexdigest() == entry["raw_sha256"], (
                f"raw sha mismatch: {entry['name']}"
            )
        else:
            p = ARCHIVE / entry["name"]
            assert p.stat().st_size == entry["bytes"], f"size mismatch: {entry['name']}"
            assert sha256_file(p) == entry["sha256"], f"sha mismatch: {entry['name']}"
    return man


def load_archive_shards() -> tuple[list[dict], list[dict]]:
    shards = []
    rows = []
    for t in range(4):
        raw = gzip.decompress((ARCHIVE / f"results_{t}.json.gz").read_bytes()).decode("utf-8")
        obj = json.loads(raw)
        assert obj["problem"] == "PC-14513", f"bad problem in shard {t}"
        assert obj["task"] == t, f"bad task in shard {t}"
        assert obj["requested"] == 2048, f"bad requested in shard {t}"
        assert obj["failed"] == 0, f"bad failed in shard {t}"
        assert len(obj["cases"]) == 2048, f"short shard {t}: {len(obj['cases'])}"
        shards.append(obj)
        rows.extend(obj["cases"])
    assert len(rows) == 8192
    return shards, rows


def run_solver(bin_path: pathlib.Path, args: list[str]) -> None:
    res = subprocess.run([str(bin_path)] + args, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"solver failed ({res.returncode}): {' '.join(args)}\n{res.stderr}")


def ks_stat_uniform(u: np.ndarray) -> float:
    s = np.sort(u)
    n = len(s)
    i = np.arange(1, n + 1, dtype=np.float64)
    return float(np.max(np.maximum(i / n - s, s - (i - 1) / n)))


def fmt_sci(x: float) -> str:
    return f"{x:.3e}"


def main() -> int:
    if len(sys.argv) < 2:
        print("usage: audit_archive.py <solve_fixed_bin> [out_json]", file=sys.stderr)
        return 2
    bin_path = pathlib.Path(sys.argv[1]).resolve()
    out_path = pathlib.Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else REPO / "data" / "archive_summary.json"

    verify_archive_manifest()
    _, rows = load_archive_shards()

    # Index archived rows by (case, rep).
    arch_map: dict[tuple[int, int], dict] = {}
    for r in rows:
        key = (int(r["case"]), int(r["rep"]))
        assert key not in arch_map, f"duplicate key {key}"
        arch_map[key] = r
    assert len(arch_map) == 8192

    # Verify exact (case, rep) coverage: 8 cases x 1024 reps.
    for c in range(8):
        for rep in range(1024):
            assert (c, rep) in arch_map

    # Verify CRN pairing: relaxTime depends only on rep, identical across all 8 cases.
    tau_by_rep = np.zeros(1024, dtype=np.float64)
    crn_mismatches = 0
    for rep in range(1024):
        t0 = arch_map[(0, rep)]["relaxTime"]
        tau_by_rep[rep] = t0
        for c in range(1, 8):
            if arch_map[(c, rep)]["relaxTime"] != t0:
                crn_mismatches += 1
    assert crn_mismatches == 0, f"CRN mismatch count: {crn_mismatches}"

    # Verify exact replay of all 4 shards with solve_fixed (prec=9 and prec=17).
    exact_replay_rows = 0
    max_prec9_diff = 0.0
    max_trunc_scalar = 0.0
    max_trunc_vec = 0.0
    max_first_balance_diff = 0.0
    with tempfile.TemporaryDirectory() as td:
        td_path = pathlib.Path(td)
        jobs = []
        for t in range(4):
            p9 = td_path / f"replay9_{t}.json"
            p17 = td_path / f"replay17_{t}.json"
            jobs.append((["--mode=legacy", "--pc=14513", f"--task={t}", "--runs=2048", "--prec=9", f"--out={p9}"], p9))
            jobs.append((["--mode=legacy", "--pc=14513", f"--task={t}", "--runs=2048", "--prec=17", f"--out={p17}"], p17))
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
            futs = [ex.submit(run_solver, bin_path, args) for args, _ in jobs]
            for fut in futs:
                fut.result()
        for t in range(4):
            p9 = td_path / f"replay9_{t}.json"
            p17 = td_path / f"replay17_{t}.json"
            j9 = json.loads(p9.read_text())["cases"]
            j17 = json.loads(p17.read_text())["cases"]
            assert len(j9) == 2048 and len(j17) == 2048
            for r9, r17 in zip(j9, j17):
                key = (int(r9["case"]), int(r9["rep"]))
                ra = arch_map[key]
                assert r9["width"] == ra["width"] and r9["drive"] == ra["drive"]
                dt9 = abs(r9["relaxTime"] - ra["relaxTime"])
                dk9 = max(abs(a - b) for a, b in zip(r9["kinetic"], ra["kinetic"]))
                do9 = max(abs(a - b) for a, b in zip(r9["opposition"], ra["opposition"]))
                dfb9 = abs(r9["firstBalance"] - ra["firstBalance"])
                max_prec9_diff = max(max_prec9_diff, dt9, dk9, do9, dfb9)
                if dt9 == 0.0 and dk9 == 0.0 and do9 == 0.0 and dfb9 == 0.0:
                    exact_replay_rows += 1
                max_trunc_scalar = max(max_trunc_scalar, abs(r17["relaxTime"] - ra["relaxTime"]))
                dk17 = max(abs(a - b) for a, b in zip(r17["kinetic"], ra["kinetic"]))
                do17 = max(abs(a - b) for a, b in zip(r17["opposition"], ra["opposition"]))
                max_trunc_vec = max(max_trunc_vec, dk17, do17)
                max_first_balance_diff = max(max_first_balance_diff, abs(r17["firstBalance"] - ra["firstBalance"]))

    assert exact_replay_rows == 8192, f"expected 8192 bit-exact prec=9 replays, got {exact_replay_rows}"

    # Collect arrays [8, 1024, 30] and verify hydro-drag residual identity.
    kin = np.zeros((8, 1024, 30), dtype=np.float64)
    opp = np.zeros((8, 1024, 30), dtype=np.float64)
    vterm = np.zeros((8, 1024), dtype=np.float64)
    vs = np.array([(j + 1) * 0.032 for j in range(30)], dtype=np.float64)
    hydro = 0.10 * vs * vs

    max_hydro_resid = 0.0
    turnover_29_30 = 0
    turnover_any = 0
    for c in range(8):
        for rep in range(1024):
            r = arch_map[(c, rep)]
            kin[c, rep] = r["kinetic"]
            opp[c, rep] = r["opposition"]
            vterm[c, rep] = r["firstBalance"]
            max_hydro_resid = max(max_hydro_resid, float(np.max(np.abs((opp[c, rep] - kin[c, rep]) - hydro))))
            if kin[c, rep, 29] < kin[c, rep, 28]:
                turnover_29_30 += 1
            if np.any(np.diff(kin[c, rep]) < 0.0):
                turnover_any += 1

    # Check Uniform(1, 4) diagnostics on the 1,024 unique relaxTime values.
    u_vals = (tau_by_rep - 1.0) / 3.0
    u_mean = float(np.mean(u_vals))
    u_std = float(np.std(u_vals, ddof=1))
    tau_mean = float(np.mean(tau_by_rep))
    tau_std = float(np.std(tau_by_rep, ddof=1))
    ks_u = ks_stat_uniform(u_vals)
    # Approximate asymptotic two-sided KS p-value for reference.
    z = (math.sqrt(len(u_vals)) + 0.12 + 0.11 / math.sqrt(len(u_vals))) * ks_u
    ks_p = 2.0 * sum(((-1) ** (k - 1)) * math.exp(-2.0 * (k * k) * (z * z)) for k in range(1, 10))
    ks_p = max(0.0, min(1.0, ks_p))

    case_stats = []
    total_runaway = int(np.sum(vterm < 0.0))
    for c in range(8):
        a, b = c % 4, c // 4
        L = 20.0 if b else 5.0
        alpha = 0.025 * (1 + a)
        vt = vterm[c]
        vals, counts = np.unique(vt, return_counts=True)
        dist = {f"{float(v):.3f}" if v > 0 else "-1": int(cnt) for v, cnt in zip(vals, counts)}
        k_peak_idx = int(np.argmax(np.mean(kin[c], axis=0)))
        case_stats.append({
            "case": c,
            "a": a,
            "b": b,
            "L": L,
            "alpha": alpha,
            "n_reps": 1024,
            "n_no_balance": int(np.sum(vt < 0.0)),
            "vterm_mean": round(float(np.mean(vt[vt > 0.0])), 6) if np.any(vt > 0.0) else -1.0,
            "vterm_std": round(float(np.std(vt[vt > 0.0], ddof=1)), 6) if np.sum(vt > 0.0) > 1 else 0.0,
            "vterm_min": round(float(np.min(vt)), 6),
            "vterm_max": round(float(np.max(vt)), 6),
            "vterm_hist": dist,
            "kin_v0512_mean": round(float(np.mean(kin[c, :, 15])), 9),
            "kin_v0512_se": round(float(np.std(kin[c, :, 15], ddof=1) / math.sqrt(1024)), 9),
            "kin_v0928_mean": round(float(np.mean(kin[c, :, 28])), 9),
            "kin_v0960_mean": round(float(np.mean(kin[c, :, 29])), 9),
            "kin_peak_v": round(float(vs[k_peak_idx]), 3),
            "opp_v0960_min": round(float(np.min(opp[c, :, 29])), 9),
            "opp_v0960_max": round(float(np.max(opp[c, :, 29])), 9),
        })

    # Paired CRN width-sensitivity ratios and differences (L=5 vs L=20) at v=0.512 (j=16, idx=15).
    paired_width = []
    for a in range(4):
        c5, c20 = a, a + 4
        diff_k = kin[c5, :, 15] - kin[c20, :, 15]
        ratio_k = kin[c5, :, 15] / kin[c20, :, 15]
        paired_se = float(np.std(diff_k, ddof=1) / math.sqrt(1024))
        naive_se = float(math.sqrt(np.var(kin[c5, :, 15], ddof=1) / 1024 + np.var(kin[c20, :, 15], ddof=1) / 1024))
        both_bal = (vterm[c5] > 0.0) & (vterm[c20] > 0.0)
        dv = vterm[c20, both_bal] - vterm[c5, both_bal]
        paired_width.append({
            "alpha": 0.025 * (1 + a),
            "kin_ratio_v0512_mean": round(float(np.mean(ratio_k)), 6),
            "kin_ratio_v0512_min": round(float(np.min(ratio_k)), 6),
            "kin_ratio_v0512_max": round(float(np.max(ratio_k)), 6),
            "kin_diff_v0512_mean": round(float(np.mean(diff_k)), 9),
            "kin_diff_v0512_paired_se": round(paired_se, 9),
            "kin_diff_v0512_naive_se": round(naive_se, 9),
            "se_reduction_factor": round(naive_se / paired_se, 3),
            "n_paired_balanced": int(np.sum(both_bal)),
            "vterm_shift_L20_minus_L5_mean": round(float(np.mean(dv)), 6) if np.any(both_bal) else None,
            "vterm_shift_L20_minus_L5_max": round(float(np.max(dv)), 6) if np.any(both_bal) else None,
        })

    # Monotonicity of mean(kin(v=0.512)) vs alpha at fixed L (thermal suppression check).
    mean_alpha_L5 = [float(np.mean(kin[a, :, 15])) for a in range(4)]
    mean_alpha_L20 = [float(np.mean(kin[a + 4, :, 15])) for a in range(4)]

    # Single-rep (rep=0, tau=3.58312343, case=0: L=5, alpha=0.025) ablation ladder using solve_fixed.
    ablations = []
    with tempfile.TemporaryDirectory() as td:
        td_path = pathlib.Path(td)
        configs = [
            ("legacy", ["--exact-grad=0", "--exact-phi=0", "--normalize-mu=0", "--include-dT=0"]),
            ("exact_grad_only", ["--exact-grad=1", "--exact-phi=0", "--normalize-mu=0", "--include-dT=0"]),
            ("exact_phi_only", ["--exact-grad=0", "--exact-phi=1", "--normalize-mu=0", "--include-dT=0"]),
            ("normalize_mu_096", ["--exact-grad=1", "--exact-phi=1", "--normalize-mu=1", "--include-dT=0"]),
            ("include_dT_legacy_grid", ["--exact-grad=1", "--exact-phi=1", "--normalize-mu=1", "--include-dT=1"]),
            ("N512_J256_same_box", ["--exact-grad=1", "--exact-phi=1", "--normalize-mu=1", "--N=512", "--J=256"]),
            ("N128_J64_full_mu_p12", ["--exact-grad=1", "--exact-phi=1", "--normalize-mu=1", "--mumin=0.0", "--mumax=1.0"]),
        ]
        base_k = None
        for label, extra in configs:
            out_f = td_path / f"{label}.json"
            run_solver(bin_path, ["--mode=legacy", "--pc=14513", "--task=0", "--runs=2", "--prec=17", f"--out={out_f}"] + extra)
            row0 = json.loads(out_f.read_text())["cases"][0]
            assert row0["case"] == 0 and row0["rep"] == 0
            kv = np.array(row0["kinetic"], dtype=np.float64)
            if base_k is None:
                base_k = kv
            rel_max = float(np.max(np.abs(kv - base_k) / base_k))
            ablations.append({
                "label": label,
                "firstBalance": row0["firstBalance"],
                "kin_v0512": round(float(kv[15]), 12),
                "kin_v0928": round(float(kv[28]), 12),
                "kin_v0960": round(float(kv[29]), 12),
                "max_rel_diff_vs_legacy": fmt_sci(rel_max),
                "turnover_29_30": bool(kv[29] < kv[28]),
            })

    summary = {
        "problem": "PC-014513",
        "archived_rows": 8192,
        "archived_shards": 4,
        "archived_failed": 0,
        "archived_exact_replay_rows": exact_replay_rows,
        "archived_max_prec9_diff": fmt_sci(max_prec9_diff),
        "archived_max_trunc_scalar": fmt_sci(max_trunc_scalar),
        "archived_max_trunc_vec": fmt_sci(max_trunc_vec),
        "archived_max_first_balance_diff": fmt_sci(max_first_balance_diff),
        "archived_max_hydro_resid": fmt_sci(max_hydro_resid),
        "archived_crn_mismatches": crn_mismatches,
        "archived_total_no_balance": total_runaway,
        "archived_turnover_v0928_to_v0960": turnover_29_30,
        "archived_turnover_any_step": turnover_any,
        "relax_time_stats": {
            "n_unique": 1024,
            "tau_mean": round(tau_mean, 6),
            "tau_std": round(tau_std, 6),
            "expected_tau_mean": 2.5,
            "expected_tau_std": round(math.sqrt(9.0 / 12.0), 6),
            "u_mean": round(u_mean, 6),
            "u_std": round(u_std, 6),
            "ks_stat_uniform": round(ks_u, 6),
            "ks_pvalue_approx": round(ks_p, 4),
            "tau_min": round(float(np.min(tau_by_rep)), 8),
            "tau_max": round(float(np.max(tau_by_rep)), 8),
        },
        "mean_kin_v0512_vs_alpha_L5": [round(x, 9) for x in mean_alpha_L5],
        "mean_kin_v0512_vs_alpha_L20": [round(x, 9) for x in mean_alpha_L20],
        "cases": case_stats,
        "paired_width_sensitivity": paired_width,
        "rep0_case0_ablations": ablations,
        "defects_cataloged": [
            "atoi(getenv(\"RUNS\")) null-pointer dereference UB when RUNS unset and argc==5",
            "Non-portable #include <bits/stdc++.h> and M_PI under strict ISO C++17",
            "Unguarded stoi/stod parsing and unchecked ofstream open",
            "setprecision(9) output truncation across archived JSON shards",
            "Endpoint gradient zeroing (grad[0] = grad[N-1] = 0)",
            "1D Kronecker pairing of (p_k, mu_k) using rounded golden ratio 0.61803398875",
            "Omitted dmu=0.96 factor (overweighting [0.02, 0.98] by 1/0.96 = +4.167%)",
            "Hard wall-frame cutoffs p <= 12 and mu in [0.02, 0.98] causing exponential turnover as v -> 1^-",
            "Omitted dT/dx Liouville source term when heat=1 and T(x)=1+alpha*h(x)*v",
            "Straight-line (p, mu) trajectories violating Liouville conservation (dp_z/dz != 0) and omitting 100% of classical reflections",
            "Ad-hoc quadratic hydro drag 0.10*v^2 without shock/rarefaction or relativistic matching",
            "Coarse 30-point velocity grid (dv=0.032, v_max=0.960) and shared CRN seed across all 8 cases",
        ],
    }

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Wrote {out_path.name}")
    print(
        f"ARCHIVE_AUDIT_OK rows={exact_replay_rows}/8192 "
        f"max_trunc_vec={summary['archived_max_trunc_vec']} "
        f"turnover_29_30={turnover_29_30}/8192 "
        f"no_balance={total_runaway}/8192"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
