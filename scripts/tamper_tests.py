#!/usr/bin/env python3
"""Adversarial tamper suite (>=14 independent tests) for PC-14513 verification.

Copies minimal repo state into an isolated temporary directory, injects a
single deliberate defect per test, and asserts that the corresponding checker
(archive verification, replay, theorem verification, lit audit, or repo/leak
check) rejects it with a nonzero exit code.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import pathlib
import shutil
import subprocess
import sys
import tempfile


REPO = pathlib.Path(__file__).resolve().parent.parent


def run(cmd: list[str], cwd: pathlib.Path) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, cwd=str(cwd), capture_output=True, text=True)


def copy_base(dst: pathlib.Path) -> None:
    for sub in ["archive", "scripts", "data", "solver"]:
        shutil.copytree(REPO / sub, dst / sub)
    for fn in ["README.md", "proof.md", "log.md", "manifest.json", "LICENSE", "check_output.txt"]:
        p = REPO / fn
        if p.exists():
            shutil.copy2(p, dst / fn)


def main() -> int:
    if len(sys.argv) < 2:
        print("usage: tamper_tests.py <solve_fixed_bin>", file=sys.stderr)
        return 2
    bin_path = str(pathlib.Path(sys.argv[1]).resolve())

    tests: list[tuple[str, callable]] = []

    def t_corrupt_archive_gz(d: pathlib.Path):
        p = d / "archive" / "results_0.json.gz"
        b = bytearray(p.read_bytes())
        b[len(b) // 2] ^= 0xFF
        p.write_bytes(bytes(b))
        return [sys.executable, "scripts/audit_archive.py", bin_path, str(d / "out.json")]

    def t_corrupt_solve_cpp_digest(d: pathlib.Path):
        p = d / "archive" / "solve.cpp"
        p.write_text(p.read_text() + "// tamper\n")
        return [sys.executable, "scripts/audit_archive.py", bin_path, str(d / "out.json")]

    def t_drop_one_archive_row(d: pathlib.Path):
        p = d / "archive" / "results_1.json.gz"
        obj = json.loads(gzip.decompress(p.read_bytes()).decode())
        obj["cases"].pop()
        p.write_bytes(gzip.compress(json.dumps(obj).encode(), mtime=0))
        return [sys.executable, "scripts/audit_archive.py", bin_path, str(d / "out.json")]

    def t_flip_archive_value_update_manifest(d: pathlib.Path):
        p = d / "archive" / "results_2.json.gz"
        obj = json.loads(gzip.decompress(p.read_bytes()).decode())
        obj["cases"][0]["kinetic"][5] += 1e-5
        raw = json.dumps(obj).encode()
        gz = gzip.compress(raw, mtime=0)
        p.write_bytes(gz)
        man_p = d / "archive" / "archive_manifest.json"
        man = json.loads(man_p.read_text())
        for e in man["files"]:
            if e["name"] == "results_2.json.gz":
                e["gz_bytes"] = len(gz)
                e["gz_sha256"] = hashlib.sha256(gz).hexdigest()
                e["raw_bytes"] = len(raw)
                e["raw_sha256"] = hashlib.sha256(raw).hexdigest()
        man_p.write_text(json.dumps(man, indent=2))
        return [sys.executable, "scripts/audit_archive.py", bin_path, str(d / "out.json")]

    def t_break_crn_pairing_update_manifest(d: pathlib.Path):
        p = d / "archive" / "results_0.json.gz"
        obj = json.loads(gzip.decompress(p.read_bytes()).decode())
        obj["cases"][0]["relaxTime"] += 0.01
        raw = json.dumps(obj).encode()
        gz = gzip.compress(raw, mtime=0)
        p.write_bytes(gz)
        man_p = d / "archive" / "archive_manifest.json"
        man = json.loads(man_p.read_text())
        for e in man["files"]:
            if e["name"] == "results_0.json.gz":
                e["gz_bytes"] = len(gz)
                e["gz_sha256"] = hashlib.sha256(gz).hexdigest()
                e["raw_bytes"] = len(raw)
                e["raw_sha256"] = hashlib.sha256(raw).hexdigest()
        man_p.write_text(json.dumps(man, indent=2))
        return [sys.executable, "scripts/audit_archive.py", bin_path, str(d / "out.json")]

    def t_wrong_sm_htl_coeff(d: pathlib.Path):
        p = d / "scripts" / "lit_audit.py"
        p.write_text(p.read_text().replace("sp.Rational(11, 12)", "sp.Rational(5, 6)"))
        return [sys.executable, "scripts/lit_audit.py", str(d / "out.json")]

    def t_flip_amplitude_sign(d: pathlib.Path):
        p = d / "scripts" / "lit_audit.py"
        p.write_text(p.read_text().replace("-144 * s * t_val", "144 * s * t_val"))
        return [sys.executable, "scripts/lit_audit.py", str(d / "out.json")]

    def t_corrupt_cxsm_benchmark(d: pathlib.Path):
        p = d / "scripts" / "lit_audit.py"
        p.write_text(p.read_text().replace("0.5114", "0.5200"))
        return [sys.executable, "scripts/lit_audit.py", str(d / "out.json")]

    def t_corrupt_thm1_ir_coeff(d: pathlib.Path):
        p = d / "scripts" / "theorems_verify.py"
        p.write_text(p.read_text().replace("G_DOF * (dh2_span_mp**2) * v_test / (4 * mp.pi**2)", "G_DOF * (dh2_span_mp**2) * v_test / (2 * mp.pi**2)"))
        return [sys.executable, "scripts/theorems_verify.py", bin_path, str(d / "out.json"), "--only=thm1"]

    def t_corrupt_thm3_dT_sign(d: pathlib.Path):
        p = d / "scripts" / "theorems_verify.py"
        p.write_text(p.read_text().replace("- p_z * (E_s - v_s * p_z) * Tp / T_s", "+ p_z * (E_s - v_s * p_z) * Tp / T_s"))
        return [sys.executable, "scripts/theorems_verify.py", bin_path, str(d / "out.json"), "--only=thm3"]

    def t_corrupt_thm3_bm_factor(d: pathlib.Path):
        p = d / "scripts" / "theorems_verify.py"
        p.write_text(p.read_text().replace("G_DOF * mp.mpf(2) / 2", "G_DOF * mp.mpf(2) / 4"))
        return [sys.executable, "scripts/theorems_verify.py", bin_path, str(d / "out.json"), "--only=thm3"]

    def t_inject_plain_leak(d: pathlib.Path):
        p = d / "README.md"
        tok = "/" + "pscra" + "tch/sd/x/" + "xhu" + "ang6/bad"
        p.write_text(p.read_text() + "\n" + tok + "\n")
        return [sys.executable, "scripts/check_repo.py", str(d)]

    def t_inject_gz_leak(d: pathlib.Path):
        p = d / "solver" / "leak.txt.gz"
        tok = ("host nid" + "004214 account m" + "5446\n").encode()
        p.write_bytes(gzip.compress(tok, mtime=0))
        return [sys.executable, "scripts/check_repo.py", str(d)]

    def t_unbalanced_dollar_md(d: pathlib.Path):
        p = d / "proof.md"
        p.write_text(p.read_text() + "\nBroken $math delimiter\n")
        return [sys.executable, "scripts/check_repo.py", str(d)]

    def t_corrupt_manifest_sha(d: pathlib.Path):
        p = d / "data" / "lit_audit.json"
        p.write_text(p.read_text() + " ")
        return [sys.executable, "scripts/check_repo.py", str(d)]

    def t_inject_pyc_file(d: pathlib.Path):
        pc = d / "scripts" / "__pycache__"
        pc.mkdir(parents=True, exist_ok=True)
        (pc / "bad.cpython-313.pyc").write_bytes(b"\x00\x00")
        return [sys.executable, "scripts/check_repo.py", str(d)]

    tests = [
        ("corrupt_archive_gz", t_corrupt_archive_gz),
        ("corrupt_solve_cpp_digest", t_corrupt_solve_cpp_digest),
        ("drop_one_archive_row", t_drop_one_archive_row),
        ("flip_archive_value_update_manifest", t_flip_archive_value_update_manifest),
        ("break_crn_pairing_update_manifest", t_break_crn_pairing_update_manifest),
        ("wrong_sm_htl_coeff", t_wrong_sm_htl_coeff),
        ("flip_amplitude_sign", t_flip_amplitude_sign),
        ("corrupt_cxsm_benchmark", t_corrupt_cxsm_benchmark),
        ("corrupt_thm1_ir_coeff", t_corrupt_thm1_ir_coeff),
        ("corrupt_thm3_dT_sign", t_corrupt_thm3_dT_sign),
        ("corrupt_thm3_bm_factor", t_corrupt_thm3_bm_factor),
        ("inject_plain_leak", t_inject_plain_leak),
        ("inject_gz_leak", t_inject_gz_leak),
        ("unbalanced_dollar_md", t_unbalanced_dollar_md),
        ("corrupt_manifest_sha", t_corrupt_manifest_sha),
        ("inject_pyc_file", t_inject_pyc_file),
    ]

    rejected = 0
    for name, fn in tests:
        with tempfile.TemporaryDirectory() as td:
            d = pathlib.Path(td)
            copy_base(d)
            cmd = fn(d)
            res = run(cmd, d)
            if res.returncode != 0:
                rejected += 1
                print(f"  [PASS-REJECT] {name}")
            else:
                print(f"  [FAIL-ACCEPT] {name}", file=sys.stderr)
    print(f"TAMPER_TESTS_REJECTED={rejected}/{len(tests)}")
    return 0 if rejected == len(tests) else 1


if __name__ == "__main__":
    raise SystemExit(main())
