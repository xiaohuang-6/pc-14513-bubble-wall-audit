#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

MODE="full"
if [[ "${1:-}" == "--tamper" ]]; then
    MODE="tamper"
elif [[ "${1:-}" == "--generate" ]]; then
    MODE="generate"
fi

echo "=== BUILD ISO C++17 SOLVER ==="
gzip -dc solver/solve_fixed.cpp.gz > "$TMP/solve_fixed.cpp"
g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror "$TMP/solve_fixed.cpp" -o "$TMP/solve_fixed"
echo "BUILD_OK warnings=0"

if [[ "$MODE" == "tamper" ]]; then
    python3 scripts/tamper_tests.py "$TMP/solve_fixed"
    exit 0
fi

echo "=== SOLVER SELFCHECK ==="
"$TMP/solve_fixed" --mode=selfcheck

if [[ "$MODE" == "generate" ]]; then
    python3 scripts/audit_archive.py "$TMP/solve_fixed" data/archive_summary.json
    python3 scripts/theorems_verify.py "$TMP/solve_fixed" data/theorems_results.json
    python3 scripts/lit_audit.py data/lit_audit.json
    exit 0
fi

echo "=== ARCHIVE AUDIT & BIT-EXACT REPLAY ==="
python3 scripts/audit_archive.py "$TMP/solve_fixed" "$TMP/archive_summary.json"
diff -u data/archive_summary.json "$TMP/archive_summary.json"
echo "ARCHIVE_JSON_MATCH=OK"

echo "=== THEOREMS 1-4 VERIFICATION ==="
python3 scripts/theorems_verify.py "$TMP/solve_fixed" "$TMP/theorems_results.json"
diff -u data/theorems_results.json "$TMP/theorems_results.json"
echo "THEOREMS_JSON_MATCH=OK"

echo "=== PRIMARY-SOURCE AUDIT ==="
python3 scripts/lit_audit.py "$TMP/lit_audit.json"
diff -u data/lit_audit.json "$TMP/lit_audit.json"
echo "LIT_JSON_MATCH=OK"

echo "=== REPO HYGIENE, LEAK & MANIFEST CHECK ==="
python3 scripts/check_repo.py "$ROOT"

echo "=== TAMPER SUITE ==="
TAMPER_OUT="$(python3 scripts/tamper_tests.py "$TMP/solve_fixed")"
echo "$TAMPER_OUT"
TAMPER_SCORE="$(echo "$TAMPER_OUT" | sed -n 's/^TAMPER_TESTS_REJECTED=//p')"

python3 - "$ROOT" "$TAMPER_SCORE" <<'PY'
import json, pathlib, sys
root = pathlib.Path(sys.argv[1])
tamper = sys.argv[2]
arch = json.loads((root / "data" / "archive_summary.json").read_text())
thm = json.loads((root / "data" / "theorems_results.json").read_text())
lit = json.loads((root / "data" / "lit_audit.json").read_text())
t1 = thm["theorem1_bgk_greens_and_ir_log"]
t2 = thm["theorem2_relativistic_cutoff"]
t3 = thm["theorem3_liouville_wkb_and_dT"]
t4 = thm["theorem4_bag_hydrodynamics"]
summary = {
    "archived_crn_mismatches": arch["archived_crn_mismatches"],
    "archived_exact_replay_rows": arch["archived_exact_replay_rows"],
    "archived_max_hydro_resid": arch["archived_max_hydro_resid"],
    "archived_max_prec9_diff": arch["archived_max_prec9_diff"],
    "archived_max_trunc_vec": arch["archived_max_trunc_vec"],
    "archived_rows": arch["archived_rows"],
    "archived_total_no_balance": arch["archived_total_no_balance"],
    "archived_turnover_v0928_to_v0960": arch["archived_turnover_v0928_to_v0960"],
    "claim_type": "partial_result",
    "lit_amp_positivity_checks": len(lit["leading_log_amplitude_positivity"]),
    "lit_cxsm_benchmark_checks": 6,
    "lit_mW_D_rel_shift_pct": lit["sm_htl_thermal_masses"]["mW_D_rel_shift_pct"],
    "lit_upstream_catches": lit["upstream_catches_count"],
    "problem": "PC-014513",
    "tamper_tests_rejected": tamper,
    "thm1_cpp_py_rel_diff": t1["cpp_vs_python_wallframe_v0512"]["rel_diff"],
    "thm1_diff_const_rel_err": t1["diff_const_rel_err_at_kappa_1e3"],
    "thm1_ir_grazing_A_v05": t1["IR_grazing_A_exact_v05"][:12],
    "thm1_ir_grazing_rel_err": t1["IR_grazing_rel_err"],
    "thm2_diffusive_v1_rel_err": t2["diffusive_v1_rel_err_at_09999"],
    "thm2_mu_max_legacy": t2["mu_max_legacy"],
    "thm3_bm_massive_exact": t3["bodeker_moore_massive_exact"][:12],
    "thm3_bm_v09999_rel_err": t3["bodeker_moore_v09999_rel_err"],
    "thm3_L_eff_L5": t3["L_eff_L5"],
    "thm3_v0_eq_rel_err": t3["collisionless_v0_rel_err"],
    "thm4_vJ_alpha01": t4["jouguet_speeds"][-1]["v_J"],
}
print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))
PY
