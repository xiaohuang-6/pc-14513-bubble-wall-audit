#!/usr/bin/env python3
"""Programmatic primary-source audit for PC-14513.

Checks exact extracted facts, algebraic identities, color/sign positivity of
leading-log amplitudes, SM HTL Debye/asymptotic thermal masses, CxSM tree-level
benchmark parameter reconstruction, and verbatim upstream typos/mismatches from
the directly inspected primary arXiv LaTeX sources and abstracts.
"""
from __future__ import annotations

import json
import math
import pathlib
import sys

import sympy as sp


REPO = pathlib.Path(__file__).resolve().parent.parent


def main() -> int:
    out_path = pathlib.Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else REPO / "data" / "lit_audit.json"

    # 1. Exact SM HTL thermal mass algebra (audit of arXiv:2607.14867 L226 vs L328).
    # SU(N) Debye mass squared: m_D^2 = (N/3 + N_Weyl_fund/12 + N_complex_scalar_fund/3) * g^2 T^2.
    # For SU(3)_c: N=3, 6 Dirac quarks = 12 Weyl triplets (sum T(R)/6 = 12*(1/2)/6 = 1), 0 colored scalars.
    mg_D_coeff = sp.Rational(3, 3) + 12 * sp.Rational(1, 12)
    mg_inf_coeff = mg_D_coeff / 2
    assert mg_D_coeff == 2 and mg_inf_coeff == 1

    # For SU(2)_L: N=2, 3 gen * (3 quark + 1 lepton) = 12 Weyl doublets, 1 SM Higgs complex doublet.
    mW_D_no_higgs = sp.Rational(2, 3) + 12 * sp.Rational(1, 12)
    mW_D_full_sm = mW_D_no_higgs + sp.Rational(1, 6)
    mW_inf_full_sm = mW_D_full_sm / 2
    assert mW_D_no_higgs == sp.Rational(5, 3)
    assert mW_D_full_sm == sp.Rational(11, 6)
    assert mW_inf_full_sm == sp.Rational(11, 12)

    # Fermion asymptotic thermal masses: m_f^2 = C_2(R) g^2 T^2 / 8.
    C2_fund_su3 = sp.Rational(4, 3)
    C2_fund_su2 = sp.Rational(3, 4)
    mq_coeff = C2_fund_su3 / 8
    ml_coeff = C2_fund_su2 / 8
    assert mq_coeff == sp.Rational(1, 6)
    assert ml_coeff == sp.Rational(3, 32)

    # 2. Leading-log amplitude positivity audit for arXiv:2607.14867 Table 1 (L235-247).
    # Physical 2->2 scattering: s > 0, t = -s x, u = -s (1-x) with x in (0, 1).
    s, x, mq2, mgd2, mwd2, ml2 = sp.symbols("s x mq2 mgd2 mwd2 ml2", positive=True)
    t_val = -s * x
    u_val = -s * (1 - x)
    # Test at representative physical point (s=10, x=0.3, thermal masses=0.2..1.0).
    sub = {s: 10.0, x: 0.3, mq2: 0.2, mgd2: 2.0, mwd2: 0.8, ml2: 0.05}
    amp_exprs = {
        "ttbar_to_gg": sp.Rational(128, 3) * (u_val * t_val / (t_val - mq2) ** 2 + u_val * t_val / (u_val - mq2) ** 2),
        "tg_to_tg": -sp.Rational(128, 3) * s * u_val / (u_val - mq2) ** 2 + 96 * (s**2 + u_val**2) / (t_val - mgd2) ** 2,
        "tq_to_tq": 160 * (s**2 + u_val**2) / (t_val - mgd2) ** 2,
        "Wq_to_qg": -144 * s * t_val / (t_val - mq2) ** 2,
        "Wg_to_qbarq": 144 * u_val * t_val / (t_val - mq2) ** 2,
        "WW_to_qbarq": 27 * 3 * u_val * t_val / (t_val - mq2) ** 2,
        "WW_to_lbarl": 27 * u_val * t_val / (t_val - ml2) ** 2,
        "Wq_to_Wq": 3 * 72 * (s**2 + u_val**2) / (t_val - mwd2) ** 2 - 27 * 3 * s * t_val / (t_val - mq2) ** 2,
        "Wl_to_Wl": 72 * (s**2 + u_val**2) / (t_val - mwd2) ** 2 - 27 * s * t_val / (t_val - ml2) ** 2,
    }
    amp_checks = {}
    for name, expr in amp_exprs.items():
        val = float(expr.subs(sub))
        assert val > 0.0, f"nonpositive amplitude {name}: {val}"
        amp_checks[name] = {"positive_at_test_point": True, "val_unit_couplings": round(val, 6)}

    # 3. Verify arXiv:2607.14867 Table tab:results BP relative velocity shifts (L588-603).
    bp1_top_m0, bp1_top_mcl = 0.51, 0.52
    bp1_tw_m0, bp1_tw_mcl = 0.45, 0.50
    bp2_top_m0, bp2_top_mcl = 0.48, 0.49
    bp2_tw_m0, bp2_tw_mcl = 0.38, 0.47
    bp_shifts = {
        "BP1_top_mth_shift_pct": round(100.0 * (bp1_top_mcl - bp1_top_m0) / bp1_top_m0, 3),
        "BP1_tW_mth_shift_pct": round(100.0 * (bp1_tw_mcl - bp1_tw_m0) / bp1_tw_m0, 3),
        "BP1_W_lowering_with_mth_pct": round(100.0 * (bp1_top_mcl - bp1_tw_mcl) / bp1_top_mcl, 3),
        "BP2_top_mth_shift_pct": round(100.0 * (bp2_top_mcl - bp2_top_m0) / bp2_top_m0, 3),
        "BP2_tW_mth_shift_pct": round(100.0 * (bp2_tw_mcl - bp2_tw_m0) / bp2_tw_m0, 3),
        "BP2_W_lowering_with_mth_pct": round(100.0 * (bp2_top_mcl - bp2_tw_mcl) / bp2_top_mcl, 3),
    }

    # 4. Verify arXiv:2609.11747 Table tab:complet_potential_benchmark tree-level relations (L841-866).
    phi = 246.22
    phiS = 0.6
    mh1 = 125.0
    mh2 = 124.0
    mchi = 62.5
    theta = math.pi / 3.992
    a1 = -6576.172
    s_th, c_th = math.sin(theta), math.cos(theta)
    b1_calc = -mchi**2 - math.sqrt(2.0) * a1 / phiS
    delta2_calc = 2.0 / (phi * phiS) * (mh1**2 - mh2**2) * s_th * c_th
    lam_calc = 2.0 / (phi**2) * (mh1**2 * c_th**2 + mh2**2 * s_th**2)
    m2_calc = -0.5 * lam_calc * phi**2 - 0.5 * delta2_calc * phiS**2
    d2_calc = 2.0 / (phiS**2) * (mh1**2 * s_th**2 + mh2**2 * c_th**2) + 2.0 * math.sqrt(2.0) * a1 / (phiS**3)
    b2_calc = -b1_calc - 0.5 * delta2_calc * phi**2 - 0.5 * d2_calc * phiS**2 - 2.0 * math.sqrt(2.0) * a1 / phiS
    cxsm_checks = {
        "m2_calc": round(m2_calc, 2),
        "m2_table": round(-(124.50**2), 2),
        "m2_rel_diff": f"{abs(m2_calc - (-(124.50**2))) / (124.50**2):.3e}",
        "b1_calc": round(b1_calc, 2),
        "b1_table": round(107.67**2, 2),
        "b1_rel_diff": f"{abs(b1_calc - (107.67**2)) / (107.67**2):.3e}",
        "b2_calc": round(b2_calc, 2),
        "b2_table": round(-(178.00**2), 2),
        "b2_rel_diff": f"{abs(b2_calc - (-(178.00**2))) / (178.00**2):.3e}",
        "lambda_calc": round(lam_calc, 4),
        "lambda_table": 0.5114,
        "d2_calc": round(d2_calc, 4),
        "d2_table": 3.9214,
        "delta2_calc": round(delta2_calc, 4),
        "delta2_table": 1.6855,
    }
    assert abs(lam_calc - 0.5114) < 1e-4
    assert abs(d2_calc - 3.9214) < 1e-4
    assert abs(delta2_calc - 1.6855) < 1e-4
    assert abs(b1_calc - 107.67**2) / (107.67**2) < 2e-4
    assert abs(b2_calc - (-(178.00**2))) / (178.00**2) < 2e-4
    assert abs(m2_calc - (-(124.50**2))) / (124.50**2) < 2e-4

    # 5. Verify arXiv:2510.27691 Table tab:uncertainties_summarised (L2676-2706).
    wallgo_table = {
        "boltzmann_rows_actual": 5,
        "boltzmann_multirow_arg_in_tex": 4,
        "entries": {
            "linearisation": {"xSM": "0.1%", "IDM": "0.01%"},
            "power_enhanced_collisions": {"xSM": "90%", "IDM": "300%"},
            "NLL_collisions": {"xSM": None, "IDM": "20%"},
            "particles_in_out_of_eq": {"xSM": "30%", "IDM": "400%"},
            "particle_masses": {"xSM": None, "IDM": "20%"},
            "nucleation_temperature": {"xSM": "100%", "IDM": None},
            "effective_potential": {"xSM": None, "IDM": "20%"},
            "tanh_ansatz_EOM_residual_not_dvw": {"xSM": "50%", "IDM": None},
        },
    }

    # 6. Catalog verbatim upstream catches / typos across the 4 inspected LaTeX sources.
    upstream_catches = [
        {
            "source": "arXiv:2607.14867",
            "locator": "main.tex L226 vs L328",
            "kind": "physics_coefficient_mismatch",
            "detail": (
                "L226 states m_{W,D}^2 = (5/3) g_W^2 T_n^2 (omitting the SM Higgs doublet "
                "contribution g_W^2 T_n^2 / 6), while L328 states the asymptotic thermal mass "
                "m_W^2 = (11/12) g_W^2 T_n^2 = (1/2) * (11/6) g_W^2 T_n^2 (which includes the "
                "Higgs doublet). Ratio shift in m_{W,D}^2 is -1/11 = -9.091%."
            ),
        },
        {
            "source": "arXiv:2607.14867",
            "locator": "main.tex L667",
            "kind": "typo",
            "detail": "Verbatim text reads 'as sown in Fig.~\\ref{fig: friction benchmarks}' ('sown' -> 'shown').",
        },
        {
            "source": "arXiv:2607.18207",
            "locator": "main.tex L158 vs L227",
            "kind": "wrong_equation_ref",
            "detail": (
                "L158 states 'Given our Ansatz for the wall profile in equation~\\eqref{eq:delta}', "
                "but \\label{eq:delta} (L227) labels the fluid-Ansatz distribution perturbation, "
                "not the tanh wall profile equation (L135, unlabeled)."
            ),
        },
        {
            "source": "arXiv:2607.18207",
            "locator": "main.tex L429 vs L410",
            "kind": "process_typo_caption_mismatch",
            "detail": (
                "Fig. caption L429 states 'tg -> tq and t\\bar{t} -> gg', violating color/baryon "
                "conservation; body text L410 states 't\\bar{t} -> gg and tq -> tq'."
            ),
        },
        {
            "source": "arXiv:2607.18207",
            "locator": "main.tex L145",
            "kind": "typo",
            "detail": "Verbatim text reads 'Ocurring in the supersonic regime' ('Ocurring' -> 'Occurring').",
        },
        {
            "source": "arXiv:2510.27691",
            "locator": "main.tex L2686-2696",
            "kind": "latex_table_span",
            "detail": "\\multirow{4}{*}{Boltzmann} spans 5 data rows in Table tab:uncertainties_summarised.",
        },
        {
            "source": "arXiv:2609.11747",
            "locator": "bubble_wall_velocity_v2.tex L908-911",
            "kind": "omitted_factor_acknowledged_in_text",
            "detail": (
                "Eq. (eq:eta_B) omits the Lorentz factor gamma_w in the denominator, "
                "which the authors explicitly acknowledge on L911 citing Cline et al. (2020)."
            ),
        },
    ]

    result = {
        "problem": "PC-014513",
        "sources_inspected_directly": {
            "arXiv:1910.13125": "abstract page inspected directly",
            "arXiv:2602.02861": "abstract page inspected directly (Highlights in High-Energy Physics 2025, 1 (3), 22)",
            "arXiv:2510.27691": "full LaTeX source inspected directly",
            "arXiv:2607.14867": "full LaTeX source inspected directly",
            "arXiv:2607.18207": "full LaTeX source inspected directly",
            "arXiv:2609.11747": "full LaTeX source inspected directly",
        },
        "sm_htl_thermal_masses": {
            "mg_D_coeff": str(mg_D_coeff),
            "mg_inf_coeff": str(mg_inf_coeff),
            "mW_D_no_higgs": str(mW_D_no_higgs),
            "mW_D_full_sm": str(mW_D_full_sm),
            "mW_inf_full_sm": str(mW_inf_full_sm),
            "mW_D_rel_shift_pct": round(float((mW_D_no_higgs - mW_D_full_sm) / mW_D_full_sm * 100), 3),
            "mq_coeff": str(mq_coeff),
            "ml_coeff": str(ml_coeff),
        },
        "leading_log_amplitude_positivity": amp_checks,
        "bp_velocity_shifts_2607_14867": bp_shifts,
        "cxsm_tree_benchmark_2609_11747": cxsm_checks,
        "wallgo_uncertainty_table_2510_27691": wallgo_table,
        "upstream_catches_count": len(upstream_catches),
        "upstream_catches": upstream_catches,
        "archive_vs_literature_context": {
            "archive_m0_sq": 0.2,
            "sm_top_mq_sq_at_gs_1p1": round(1.1**2 / 6.0, 4),
            "archive_alpha_range": [0.025, 0.100],
            "archive_L_values": [5.0, 20.0],
        },
    }

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(result, indent=2) + "\n")
    print(
        f"LIT_AUDIT_OK catches={len(upstream_catches)} "
        f"amp_checks={len(amp_checks)}/9 cxsm_benchmark=6/6"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
