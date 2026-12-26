#!/usr/bin/env python3
"""High-precision analytical & numerical verification of Theorems 1-4 for PC-14513.

Covers:
  - Theorem 1: Exact piecewise-constant BGK exponential integrator, diffusive/
    ballistic limits, monotonicity in (tau, L), Fourier-Plancherel upper bound,
    and exact closed-form IR-grazing log coefficient A(v,m,T).
  - Theorem 2: Exact variational cutoff extinction theorem explaining the
    spurious v=0.928->0.960 turnover in all 8,192 archived rows, contrasted with
    Lorentz-boosted continuum BGK and the exact v->1^- diffusive plateau.
  - Theorem 3: Distorted-wall WKB metrics, exact collisionless Liouville
    reflection + transmitted + emerging pressure (v=0 identity & Bodeker-Moore
    v->1^- limit), and exact magnitude/sign of the omitted dT/dx source force.
  - Theorem 4: Exact relativistic bag-EOS hydrodynamic Jouguet speed and
    deflagration shock-heating ODE integration vs solve.cpp's 1 + alpha*h*v
    and 0.10*v^2 proxies.
"""
from __future__ import annotations

import concurrent.futures
import json
import math
import pathlib
import subprocess
import sys

import mpmath as mp
import numpy as np
import sympy as sp
from scipy import integrate, optimize


REPO = pathlib.Path(__file__).resolve().parent.parent
G_DOF = 12.0
M0_SQ = 0.2
DM_SQ = 2.0
DISTORT = 0.18


def call_continuum(bin_path: pathlib.Path, **kwargs) -> list[dict]:
    args = [str(bin_path), "--mode=bgk_continuum"]
    for k, v in kwargs.items():
        flag = "--" + k.replace("_", "-")
        if isinstance(v, list):
            args.append(f"{flag}={','.join(str(x) for x in v)}")
        elif isinstance(v, bool):
            args.append(f"{flag}={1 if v else 0}")
        else:
            args.append(f"{flag}={v}")
    res = subprocess.run(args, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"continuum solver failed: {' '.join(args)}\n{res.stderr}")
    return json.loads(res.stdout)["results"]


def wall_h_mp(z):
    return mp.mpf("0.5") * (1 + mp.tanh(z + mp.mpf("0.18") * mp.exp(-z * z)))


def wall_dh2_dz_mp(z):
    ez = mp.exp(-z * z)
    arg = z + mp.mpf("0.18") * ez
    th = mp.tanh(arg)
    h = mp.mpf("0.5") * (1 + th)
    sech2 = 1 - th * th
    darg = 1 - mp.mpf("0.36") * z * ez
    return h * sech2 * darg


def wall_h_np(z):
    return 0.5 * (1.0 + np.tanh(z + DISTORT * np.exp(-z * z)))


def wall_dh2_dz_np(z):
    ez = np.exp(-z * z)
    arg = z + DISTORT * ez
    th = np.tanh(arg)
    h = 0.5 * (1.0 + th)
    sech2 = 1.0 - th * th
    darg = 1.0 - 2.0 * DISTORT * z * ez
    return h * sech2 * darg


def fd_var_np(u):
    a = np.abs(u)
    out = np.zeros_like(a, dtype=np.float64)
    mask = a < 700.0
    e = np.exp(-a[mask])
    out[mask] = e / ((1.0 + e) ** 2)
    return out


def verify_thm1(bin_path: pathlib.Path) -> dict:
    mp.mp.dps = 40

    # 1a. SymPy verification of exact exponential integrator ODE solution.
    x, dx, ell, tau, S, f_i = sp.symbols("x dx ell tau S f_i", positive=True)
    f = sp.Function("f")(x)
    sol = sp.dsolve(sp.Eq(ell * sp.diff(f, x) + f, tau * S), f, ics={f.subs(x, 0): f_i}).rhs
    sol_dx = sp.simplify(sol.subs(x, dx))
    expected = f_i * sp.exp(-dx / ell) + tau * S * (1 - sp.exp(-dx / ell))
    assert sp.simplify(sol_dx - expected) == 0

    # 1b. Constant-(m=sqrt(0.2), T=1) exact diffusive coeff, Fourier bound & IR-grazing log coeff A.
    v_test = mp.mpf("0.5")
    gam_test = 1 / mp.sqrt(1 - v_test * v_test)
    m0 = mp.sqrt(mp.mpf("0.2"))

    # Exact integral I_g2 = int_{-5}^{5} (d(h^2)/dz)^2 dz (in scaled z=x/L).
    Ig2_mp = mp.quad(lambda z: wall_dh2_dz_mp(z) ** 2, [-5, -1, 0, 1, 5])
    dh2_span_mp = wall_h_mp(mp.mpf(5)) ** 2 - wall_h_mp(mp.mpf(-5)) ** 2

    def fd_var_mp(u):
        e = mp.exp(-abs(u))
        return e / ((1 + e) ** 2)

    # Exact constant-(m0, T=1) diffusive coefficient C_diff = P_diff / (tau/L).
    def cdiff_integrand_p(p):
        E = mp.sqrt(p * p + m0 * m0)
        mu_int = mp.quad(lambda mu: fd_var_mp(gam_test * (E - v_test * mu * p)), [-1, 1])
        return p * p / (E * E) * mu_int

    C_diff_const_mp = (G_DOF / (4 * mp.pi**2)) * gam_test * v_test * Ig2_mp * mp.quad(
        cdiff_integrand_p, [0, 3, 10, 40]
    )

    # Exact analytical IR-grazing log coefficient: A = (g * (Delta h^2)^2 * v / (4 pi^2)) * f_FD(gamma m0 / T).
    A_exact_mp = (G_DOF * (dh2_span_mp**2) * v_test / (4 * mp.pi**2)) / (mp.exp(gam_test * m0) + 1)

    # Numerically evaluate exact constant-(m0, T=1) P(tau/L) via E_1 kernel on z-grid.
    # For g(z) = d(h^2)/dz on [-5, 5], exact double integral is:
    #   P = (g/(4pi^2)) * (gam*v) * int dp p^2/E * sum_s int_0^1 dmu/(mu p) f0(1-f0)
    #       * int dz g(z) int_{-5}^z dz' g(z') exp(-(z-z')*E / (kappa * mu * p))
    # Integrate over mu analytically using E_1? Wait: f0(1-f0) depends on mu!
    # So compute directly with clustered mu Gauss-Legendre and check P(kappa) - A ln(kappa).
    z_grid = np.linspace(-5.0, 5.0, 321)
    dz = z_grid[1] - z_grid[0]
    zc = 0.5 * (z_grid[:-1] + z_grid[1:])
    gz = wall_dh2_dz_np(zc)
    # Compute exact finite-kappa slope (P(10*kappa) - P(kappa)) / ln(10) via pure variable-separated
    # quadrature at kappa = 1000, 10000, 100000 with constant (m0, T=1) to verify A_exact_mp!
    px, pw = np.polynomial.legendre.leggauss(48)
    p_nodes = np.concatenate([3.0 * (px + 1.0), 6.0 + 17.0 * (px + 1.0)])
    p_wts = np.concatenate([3.0 * pw, 17.0 * pw])
    mx, mw = np.polynomial.legendre.leggauss(32)
    mu_breaks = [0.0, 1e-6, 1e-4, 1e-2, 0.1, 1.0]
    mu_nodes = np.concatenate([0.5 * (b + a) + 0.5 * (b - a) * mx for a, b in zip(mu_breaks[:-1], mu_breaks[1:])])
    mu_wts = np.concatenate([0.5 * (b - a) * mw for a, b in zip(mu_breaks[:-1], mu_breaks[1:])])
    v_f = 0.5
    gam_f = 1.0 / math.sqrt(1.0 - v_f * v_f)

    def eval_const_bgk(kappa: float) -> float:
        # Vectorized over (p, mu); exact cell recursion over z.
        E = np.sqrt(p_nodes[:, None] ** 2 + M0_SQ)
        p_mat = p_nodes[:, None]
        mu_mat = mu_nodes[None, :]
        pz = mu_mat * p_mat
        ell_z = kappa * np.abs(pz / E)
        x_cell = dz / ell_z
        a_cell = np.exp(-x_cell)
        one_m_a = -np.expm1(-x_cell)
        small = x_cell < 1e-3
        x_safe = np.where(small, 1.0, x_cell)
        phi1 = np.where(small, 1.0 - x_cell * (0.5 - x_cell * (1.0 / 6.0 - x_cell / 24.0)), one_m_a / x_safe)
        phi2 = np.where(small, x_cell * (0.5 - x_cell * (1.0 / 6.0 - x_cell * (1.0 / 24.0 - x_cell / 120.0))), 1.0 - one_m_a / x_safe)
        # Sum s = +1 and s = -1 weight f0(1-f0).
        w_f0 = fd_var_np(gam_f * (E - v_f * pz)) + fd_var_np(gam_f * (E + v_f * pz))
        # Exact cell-averaged double integral G_eff = int dz g(z) f(z) with unit source g(z).
        f = np.zeros_like(a_cell)
        acc = np.zeros_like(a_cell)
        for gi in gz:
            f_prev = f
            f = f * a_cell + kappa * gi * one_m_a
            f_avg = f_prev * phi1 + kappa * gi * phi2
            acc += gi * dz * f_avg
        integrand = (p_mat**2 / (E * E)) * w_f0 * acc
        return float((G_DOF / (4.0 * math.pi**2)) * gam_f * v_f * np.sum(p_wts[:, None] * mu_wts[None, :] * integrand))

    p_k1 = eval_const_bgk(1e2)
    p_k2 = eval_const_bgk(1e3)
    p_k3 = eval_const_bgk(1e4)
    p_k4 = eval_const_bgk(1e5)
    p_ksmall = eval_const_bgk(1e-3)
    # Check Fourier-Plancherel upper bound at several kappas.
    bound_checks = []
    for kap in [1e-3, 0.1, 0.5, 2.0, 10.0]:
        pv = eval_const_bgk(kap)
        ub = float(kap * C_diff_const_mp)
        assert pv <= ub * (1.0 + 1e-10), f"bound violated at kappa={kap}: {pv} > {ub}"
        bound_checks.append({"kappa": kap, "P_const": round(pv, 10), "upper_bound": round(ub, 10), "ratio": round(pv / ub, 6)})

    slope_10k_100k = (p_k4 - p_k3) / math.log(10.0)
    a_exact_f = float(A_exact_mp)
    log_rel_err = abs(slope_10k_100k - a_exact_f) / a_exact_f
    assert log_rel_err < 2e-3, f"IR grazing log mismatch: {slope_10k_100k} vs {a_exact_f}"
    diff_const_rel_err = abs(p_ksmall / 1e-3 - float(C_diff_const_mp)) / float(C_diff_const_mp)
    assert diff_const_rel_err < 2e-3, f"const diff mismatch: {diff_const_rel_err}"

    # 1c. Variable-(m,T) solve_fixed continuum sweep across tau and L (monotonicity & diffusive limit).
    taus = [1e-3, 1e-2, 0.1, 0.5, 1.0, 2.5, 4.0, 10.0, 100.0]
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        f_L5 = [ex.submit(call_continuum, bin_path, L=5.0, alpha=0.025, tau=t, vs=[0.5], Nz=256, Np=36, Nmu=36) for t in taus]
        f_L20 = [ex.submit(call_continuum, bin_path, L=20.0, alpha=0.025, tau=t, vs=[0.5], Nz=256, Np=36, Nmu=36) for t in taus]
        f_diff = ex.submit(call_continuum, bin_path, L=5.0, alpha=0.025, tau=1e-3, vs=[0.5], diffusive=True, Nz=256, Np=36, Nmu=36)
        f_cpp = ex.submit(call_continuum, bin_path, L=5.0, alpha=0.025, tau=2.5, vs=[0.512], Nz=256, Np=48, Nmu=48)
        p_L5 = [f.result()[0]["kinetic"] for f in f_L5]
        p_L20 = [f.result()[0]["kinetic"] for f in f_L20]
        p_diff_L5 = f_diff.result()[0]["kinetic"]
        cpp_p = f_cpp.result()[0]["kinetic"]
    assert all(p_L5[i] < p_L5[i + 1] for i in range(len(taus) - 1)), "L=5 not strictly increasing in tau"
    assert all(p_L20[i] < p_L20[i + 1] for i in range(len(taus) - 1)), "L=20 not strictly increasing in tau"
    assert all(p_L20[i] < p_L5[i] for i in range(len(taus))), "L=20 not strictly below L=5"
    diff_var_rel = abs(p_L5[0] - p_diff_L5) / p_diff_L5
    assert diff_var_rel < 5e-3, f"var diffusive mismatch: {diff_var_rel}"

    # Independent Python cross-check of solve_fixed bgk_continuum (direct wall-frame at v=0.512, L=5, tau=2.5, alpha=0.025).
    py_wall_p = eval_wall_frame_var_bgk(L=5.0, alpha=0.025, tau=2.5, v=0.512, Nz=256)
    cross_rel = abs(cpp_p - py_wall_p) / cpp_p
    assert cross_rel < 1e-4, f"C++ vs Python wall-frame cross-check mismatch: {cross_rel}"

    return {
        "sympy_exact_ode_residual": "0",
        "Ig2_scaled": mp.nstr(Ig2_mp, 16),
        "C_diff_const_m0_v05": mp.nstr(C_diff_const_mp, 16),
        "diff_const_rel_err_at_kappa_1e3": f"{diff_const_rel_err:.3e}",
        "diff_var_rel_err_at_tau_1e3": f"{diff_var_rel:.3e}",
        "IR_grazing_A_exact_v05": mp.nstr(A_exact_mp, 16),
        "IR_grazing_slope_1e4_1e5": round(slope_10k_100k, 12),
        "IR_grazing_rel_err": f"{log_rel_err:.3e}",
        "IR_grazing_samples": [
            {"kappa": 1e2, "P_const": round(p_k1, 10)},
            {"kappa": 1e3, "P_const": round(p_k2, 10)},
            {"kappa": 1e4, "P_const": round(p_k3, 10)},
            {"kappa": 1e5, "P_const": round(p_k4, 10)},
        ],
        "fourier_plancherel_bound_checks": bound_checks,
        "monotonic_tau_L_verified": True,
        "tau_sweep_L5": [{"tau": t, "P": round(p, 12)} for t, p in zip(taus, p_L5)],
        "tau_sweep_L20": [{"tau": t, "P": round(p, 12)} for t, p in zip(taus, p_L20)],
        "cpp_vs_python_wallframe_v0512": {
            "cpp_fluid_frame": round(cpp_p, 12),
            "python_wall_frame": round(py_wall_p, 12),
            "rel_diff": f"{cross_rel:.3e}",
        },
    }


def eval_wall_frame_var_bgk(L: float, alpha: float, tau: float, v: float, Nz: int = 256) -> float:
    dx = 10.0 * L / Nz
    zc = 10.0 * (np.arange(Nz) + 0.5) / Nz - 5.0
    h = wall_h_np(zc)
    g2 = wall_dh2_dz_np(zc) / L
    T = 1.0 + alpha * h * v
    gam = 1.0 / math.sqrt(1.0 - v * v)

    px, pw = np.polynomial.legendre.leggauss(48)
    p_nodes = np.concatenate([3.0 * (px + 1.0), 6.0 + 17.0 * (px + 1.0)])
    p_wts = np.concatenate([3.0 * pw, 17.0 * pw])
    mx, mw = np.polynomial.legendre.leggauss(32)
    mu_breaks = [0.0, 1e-4, 1e-2, 0.2, 0.8, 0.98, 1.0]
    mu_nodes = np.concatenate([0.5 * (b + a) + 0.5 * (b - a) * mx for a, b in zip(mu_breaks[:-1], mu_breaks[1:])])
    mu_wts = np.concatenate([0.5 * (b - a) * mw for a, b in zip(mu_breaks[:-1], mu_breaks[1:])])

    p_mat = p_nodes[:, None]
    mu_mat = mu_nodes[None, :]
    w_pm = p_wts[:, None] * mu_wts[None, :] * (p_mat**2) * (G_DOF / (4.0 * math.pi**2)) * dx

    P = 0.0
    for s in (-1.0, 1.0):
        pz = s * mu_mat * p_mat
        f = np.zeros_like(pz)
        idxs = range(Nz) if s > 0 else range(Nz - 1, -1, -1)
        for i in idxs:
            E = np.sqrt(p_mat**2 + DM_SQ * h[i] * h[i] + M0_SQ)
            Ti = T[i]
            f0v = fd_var_np((E - v * pz) * gam / Ti)
            src = g2[i] * v * gam * f0v / (E * Ti)
            ell = tau * np.abs(pz / E)
            a = np.where(ell > 0.0, np.exp(-dx / np.maximum(ell, 1e-300)), 0.0)
            f = f * a + tau * src * (1.0 - a)
            P += float(np.sum(w_pm * g2[i] * f / E))
    return P


def eval_legacy_single_rep(L: float, alpha: float, tau: float, vs: list[float], N: int = 128, J: int = 64) -> list[float]:
    dx = 10.0 * L / N
    zc = 10.0 * (np.arange(N) + 0.5) / N - 5.0
    h = wall_h_np(zc)
    grad = np.zeros(N, dtype=np.float64)
    grad[1:-1] = (h[2:] ** 2 - h[:-2] ** 2) / (2.0 * dx)
    k = np.arange(J, dtype=np.float64)
    p = 12.0 * (k + 0.5) / J
    raw = k * 0.61803398875
    mu = 0.02 + 0.96 * (raw - np.floor(raw))
    out = []
    for v in vs:
        gam = 1.0 / math.sqrt(1.0 - v * v)
        P = 0.0
        for s in (-1.0, 1.0):
            pz = s * mu * p
            f = np.zeros(J, dtype=np.float64)
            idxs = range(N) if s > 0 else range(N - 1, -1, -1)
            for i in idxs:
                E = np.sqrt(p * p + DM_SQ * h[i] * h[i] + M0_SQ)
                Ti = 1.0 + alpha * h[i] * v
                f0v = fd_var_np((E - v * pz) * gam / Ti)
                src = grad[i] * v * gam * f0v / (E * Ti)
                ell = tau * np.abs(pz / E)
                a = np.exp(-dx / ell)
                f = f * a + tau * src * (1.0 - a)
                P += float(np.sum((12.0 * p * p / J / (4.0 * math.pi**2)) * dx * grad[i] * f / E * 12.0))
        out.append(P)
    return out


def verify_thm2(bin_path: pathlib.Path) -> dict:
    # 2a. SymPy variational minimum of gamma * (sqrt(p^2 + m^2) - v mu p).
    p, m, v, mu, u = sp.symbols("p m v mu u", positive=True)
    gam = 1 / sp.sqrt(1 - v**2)
    E_star = m / u
    p_star = m * v * mu / u  # u = sqrt(1 - v^2 * mu^2) > 0 for 0 < v*mu < 1
    assert sp.simplify((E_star**2 - p_star**2 - m**2).subs(u**2, 1 - v**2 * mu**2)) == 0
    # d/dp [gam*(sqrt(p^2+m^2) - v*mu*p)] = gam*(p/E - v*mu)
    assert sp.simplify((gam * (p_star / E_star - v * mu)).subs(u**2, 1 - v**2 * mu**2)) == 0
    min_val_sq = sp.simplify((gam * (E_star - v * mu * p_star)) ** 2).subs(u**2, 1 - v**2 * mu**2)
    target_sq = m**2 * (1 + (v**2 / (1 - v**2)) * (1 - mu**2))
    assert sp.simplify(min_val_sq - target_sq) == 0

    # 2b. Exact continuum v->1^- diffusive plateau at alpha=0.025, heat=1, L=5, tau=1.
    mp.mp.dps = 40
    m0 = mp.sqrt(mp.mpf("0.2"))
    def diff_plateau_int(p_pr, h_val):
        m2 = mp.mpf("0.2") + 2 * h_val * h_val
        E_pr = mp.sqrt(p_pr * p_pr + m2)
        T_val = 1 + mp.mpf("0.025") * h_val
        u = E_pr / T_val
        e = mp.exp(-u)
        f0v = e / ((1 + e) ** 2)
        beta = p_pr / E_pr
        return (p_pr / E_pr) * f0v / T_val * mp.log((1 + beta) / (1 - beta))

    def diff_plateau_z(z):
        h = wall_h_mp(z)
        g2 = wall_dh2_dz_mp(z)
        return (g2 * g2) * mp.quad(lambda p_pr: diff_plateau_int(p_pr, h), [0, 3, 12, 45])

    # Check exact v->1^- limit of P_diff / (tau/L) = (g/(4pi^2)) int dz g2(z)^2 int dp' (p'/E') f0(1-f0)/T * ln((E'+p')/(E'-p')).
    P_diff_v1_mp = (G_DOF / (4 * mp.pi**2)) * (mp.mpf(1) / mp.mpf(5)) * mp.quad(diff_plateau_z, [-5, -1, 0, 1, 5])
    # Cross-check against C++ diffusive mode at v = 0.99, 0.999, 0.9999.
    v_lim = [0.9, 0.96, 0.99, 0.999, 0.9999]
    diff_cpp = call_continuum(bin_path, L=5.0, alpha=0.025, tau=1.0, diffusive=True, vs=v_lim, Nz=256, Np=48, Nmu=48)
    plateau_rel_9999 = abs(diff_cpp[-1]["kinetic"] - float(P_diff_v1_mp)) / float(P_diff_v1_mp)
    assert plateau_rel_9999 < 1e-3, f"diffusive plateau mismatch: {plateau_rel_9999}"

    # 2c. Legacy vs continuum BGK across v including ultra-relativistic regime.
    vs = [0.032, 0.256, 0.512, 0.768, 0.896, 0.928, 0.96, 0.98, 0.99, 0.995]
    leg_vals = eval_legacy_single_rep(L=5.0, alpha=0.025, tau=2.5, vs=vs)
    cont_vals = [r["kinetic"] for r in call_continuum(bin_path, L=5.0, alpha=0.025, tau=2.5, vs=vs, Nz=256, Np=48, Nmu=48)]
    cont_dT_vals = [r["kinetic"] for r in call_continuum(bin_path, L=5.0, alpha=0.025, tau=2.5, include_dT=True, vs=vs, Nz=256, Np=48, Nmu=48)]
    assert leg_vals[6] < leg_vals[5], "legacy should turn over between 0.928 and 0.960"
    assert cont_vals[6] > cont_vals[5], "continuum should NOT turn over between 0.928 and 0.960"

    comp_rows = []
    for v, pl, pc, pct in zip(vs, leg_vals, cont_vals, cont_dT_vals):
        gam = 1.0 / math.sqrt(1.0 - v * v)
        arg_min = math.sqrt(0.2) * math.sqrt(1.0 + gam * gam * v * v * (1.0 - 0.98**2)) / (1.0 + 0.025 * v)
        comp_rows.append({
            "v": v,
            "gamma": round(gam, 4),
            "exp_suppression_bound_mu098": f"{math.exp(-arg_min):.3e}",
            "legacy_P": round(pl, 9),
            "continuum_P": round(pc, 9),
            "continuum_with_dT_P": round(pct, 9),
            "legacy_rel_err_pct": round(100.0 * (pl - pc) / pc, 3),
            "dT_shift_pct": round(100.0 * (pct - pc) / pc, 3),
        })

    # 2d. Terminal speed shift across all 8 (L, alpha) cases at mean tau = 2.5.
    vs_grid = [round(0.032 * j, 3) for j in range(1, 31)]
    cases_la = [(L, 0.025 * (1 + a)) for L in (5.0, 20.0) for a in range(4)]
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        fc = [ex.submit(call_continuum, bin_path, L=L, alpha=al, tau=2.5, vs=vs_grid, Nz=192, Np=36, Nmu=36) for L, al in cases_la]
        fd = [ex.submit(call_continuum, bin_path, L=L, alpha=al, tau=2.5, include_dT=True, vs=vs_grid, Nz=192, Np=36, Nmu=36) for L, al in cases_la]
        kc_all = [[r["kinetic"] for r in f.result()] for f in fc]
        kd_all = [[r["kinetic"] for r in f.result()] for f in fd]
    vterm_shifts = []
    for (L, alpha), kc, kd in zip(cases_la, kc_all, kd_all):
        kl = eval_legacy_single_rep(L, alpha, 2.5, vs_grid)

        def first_bal(arr):
            for v, pk in zip(vs_grid, arr):
                if pk + 0.10 * v * v > alpha:
                    return v
            return -1.0

        def root_cont(arr):
            vals = [pk + 0.10 * v * v - alpha for v, pk in zip(vs_grid, arr)]
            for i in range(len(vals) - 1):
                if vals[i] <= 0.0 <= vals[i + 1]:
                    t = -vals[i] / (vals[i + 1] - vals[i])
                    return vs_grid[i] + t * (vs_grid[i + 1] - vs_grid[i])
            return -1.0

        vterm_shifts.append({
            "L": L,
            "alpha": alpha,
            "legacy_first_balance": first_bal(kl),
            "cont_first_balance": first_bal(kc),
            "cont_dT_first_balance": first_bal(kd),
            "legacy_interp_root": round(root_cont(kl), 5),
            "cont_interp_root": round(root_cont(kc), 5),
            "cont_dT_interp_root": round(root_cont(kd), 5),
            "dT_max_rel_shift_pct": round(float(max(abs(d - c) / c for d, c in zip(kd, kc)) * 100.0), 3),
            "legacy_max_rel_err_pct": round(float(max(abs(l - c) / c for l, c in zip(kl, kc)) * 100.0), 3),
        })

    return {
        "sympy_variational_min_verified": True,
        "mu_max_legacy": 0.98,
        "one_minus_mu_max_sq": round(1.0 - 0.98**2, 6),
        "diffusive_v1_plateau_exact": mp.nstr(P_diff_v1_mp, 16),
        "diffusive_v1_cpp_series": [{"v": r["v"], "P_diff": round(r["kinetic"], 12)} for r in diff_cpp],
        "diffusive_v1_rel_err_at_09999": f"{plateau_rel_9999:.3e}",
        "legacy_vs_continuum_vs_dT": comp_rows,
        "mean_tau25_vterm_shifts": vterm_shifts,
    }


def verify_thm3() -> dict:
    mp.mp.dps = 40

    # 3a. Distorted-wall profile exact geometry & WKB metrics.
    z0 = mp.findroot(lambda z: z + mp.mpf("0.18") * mp.exp(-z * z), mp.mpf("-0.17"))
    darg_min = 1 - mp.mpf("0.18") * mp.sqrt(2 / mp.e)
    assert darg_min > 0
    # Maximize h'(z) numerically via dh'(z)/dz = 0.
    def hp(z):
        ez = mp.exp(-z * z)
        arg = z + mp.mpf("0.18") * ez
        th = mp.tanh(arg)
        return mp.mpf("0.5") * (1 - th * th) * (1 - mp.mpf("0.36") * z * ez)

    z_peak = float(optimize.minimize_scalar(lambda z: -float(hp(mp.mpf(z))), bounds=(-1.0, 1.0), method="bounded").x)
    hp_max = float(hp(mp.mpf(z_peak)))
    L_eff_ratio = 1.0 / (4.0 * hp_max)

    # Best L^2 fit to pure tanh((z - zc)/w) on [-5, 5].
    zs = np.linspace(-5.0, 5.0, 4001)
    hs = wall_h_np(zs)
    trap = np.trapezoid if hasattr(np, "trapezoid") else np.trapz

    def tanh_sse(params):
        zc, w = params
        ht = 0.5 * (1.0 + np.tanh((zs - zc) / w))
        return float(trap((hs - ht) ** 2, zs))

    opt = optimize.minimize(tanh_sse, [float(z0), 1.0], method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-15})
    zc_fit, w_fit = float(opt.x[0]), float(opt.x[1])
    h_fit = 0.5 * (1.0 + np.tanh((zs - zc_fit) / w_fit))
    l2_dist = math.sqrt(float(trap((hs - h_fit) ** 2, zs)))
    linf_dist = float(np.max(np.abs(hs - h_fit)))

    # 3b. Exact collisionless Liouville transport (conserving E, p_perp) for m_-^2=0.2 -> m_+^2=2.2.
    # Incoming symmetric-phase flux: J_in = int dpz dp_perp p_perp / (4 pi^2) * (pz/E_-) f_0(gamma(E_- - v pz))
    # Reflected: 0 < pz < sqrt(2), momentum transfer 2*pz.
    # Transmitted: pz > sqrt(2), momentum transfer pz - sqrt(pz^2 - 2).
    # Emerging from broken phase: pz+ < 0, momentum transfer sqrt(pz+^2 + 2) - |pz+|.
    m_m = math.sqrt(M0_SQ)
    m_p = math.sqrt(M0_SQ + DM_SQ)
    sqrt_dm = math.sqrt(DM_SQ)

    def fd_mp(u):
        return 1 / (mp.exp(u) + 1) if u < 200 else mp.mpf(0)

    def eq_pressure_mp(m_val):
        return (G_DOF / (6 * mp.pi**2)) * mp.quad(
            lambda p: (p**4 / mp.sqrt(p * p + m_val * m_val)) * fd_mp(mp.sqrt(p * p + m_val * m_val)),
            [0, 3, 12, 50],
        )

    P_eq_minus = eq_pressure_mp(mp.sqrt(mp.mpf("0.2")))
    P_eq_plus = eq_pressure_mp(mp.sqrt(mp.mpf("2.2")))
    delta_P_eq = P_eq_minus - P_eq_plus

    # Exact Bodeker-Moore v->1^- limit: g * (dm^2 / 2) * int d^3 p' / ((2pi)^3 E_-') f_FD(E_-').
    P_BM_massive = (G_DOF * mp.mpf(2) / 2) * (1 / (2 * mp.pi**2)) * mp.quad(
        lambda p: (p * p / mp.sqrt(p * p + mp.mpf("0.2"))) * fd_mp(mp.sqrt(p * p + mp.mpf("0.2"))),
        [0, 3, 12, 50],
    )
    P_BM_massless = G_DOF * mp.mpf(2) / 48

    def collisionless_components(v: float) -> dict:
        gam = 1.0 / math.sqrt(1.0 - v * v)

        def n_fd(u):
            if u > 700.0:
                return 0.0
            return 1.0 / (math.exp(u) + 1.0)

        # Integrate over p_perp in [0, 30] and pz on clean split intervals.
        def int_2d(fn, pz_lo, pz_hi, pt_max=25.0):
            return integrate.dblquad(
                fn, 0.0, pt_max, lambda _: pz_lo, lambda _: pz_hi, epsabs=1e-11, epsrel=1e-8
            )[0]

        def refl_p(pz, pt):
            Em = math.sqrt(pz * pz + pt * pt + M0_SQ)
            return (G_DOF / (4.0 * math.pi**2)) * pt * (2.0 * pz * pz / Em) * n_fd(gam * (Em - v * pz))

        def refl_flux(pz, pt):
            Em = math.sqrt(pz * pz + pt * pt + M0_SQ)
            return (G_DOF / (4.0 * math.pi**2)) * pt * (pz / Em) * n_fd(gam * (Em - v * pz))

        def trans_p(pz, pt):
            Em = math.sqrt(pz * pz + pt * pt + M0_SQ)
            pzp = math.sqrt(max(0.0, pz * pz - DM_SQ))
            return (G_DOF / (4.0 * math.pi**2)) * pt * (pz * (pz - pzp) / Em) * n_fd(gam * (Em - v * pz))

        def trans_flux(pz, pt):
            Em = math.sqrt(pz * pz + pt * pt + M0_SQ)
            return (G_DOF / (4.0 * math.pi**2)) * pt * (pz / Em) * n_fd(gam * (Em - v * pz))

        def emerg_p(pz, pt):
            # pz = |pz+| > 0 moving left into symmetric phase; dp = sqrt(pz^2+2) - pz > 0?
            # Check sign: particle enters from broken phase with p_z = -pz, exits with p_z = -sqrt(pz^2+2).
            # Force ON wall = p_in - p_out = (-pz) - (-sqrt(pz^2+2)) = +(sqrt(pz^2+2) - pz) > 0!
            Ep = math.sqrt(pz * pz + pt * pt + M0_SQ + DM_SQ)
            pzm = math.sqrt(pz * pz + DM_SQ)
            return (G_DOF / (4.0 * math.pi**2)) * pt * (pz * (pzm - pz) / Ep) * n_fd(gam * (Ep + v * pz))

        # Adaptive upper cutoff scaled with gamma for high v.
        pz_hi = max(25.0, 20.0 * gam)
        pt_hi = 25.0
        # For large v, peak is near pz ~ gamma * m_-, so integrate in fluid-frame shifted range if v >= 0.7.
        if v < 0.7:
            pr = int_2d(refl_p, 0.0, sqrt_dm, pt_hi)
            fr = int_2d(refl_flux, 0.0, sqrt_dm, pt_hi)
            pt_val = int_2d(trans_p, sqrt_dm, pz_hi, pt_hi)
            ft = int_2d(trans_flux, sqrt_dm, pz_hi, pt_hi)
            pe = int_2d(emerg_p, 0.0, 25.0, pt_hi)
        else:
            # Fluid-frame variable pz' with exact Jacobian d pz = gamma (E' + v pz') / E' d pz'.
            def map_refl(pzp, pt):
                Ep = math.sqrt(pzp * pzp + pt * pt + M0_SQ)
                pz = gam * (pzp + v * Ep)
                if not (0.0 < pz < sqrt_dm):
                    return 0.0
                jac = gam * (Ep + v * pzp) / Ep
                Em = gam * (Ep + v * pzp)
                return (G_DOF / (4.0 * math.pi**2)) * pt * jac * (2.0 * pz * pz / Em) * n_fd(Ep)

            def map_refl_f(pzp, pt):
                Ep = math.sqrt(pzp * pzp + pt * pt + M0_SQ)
                pz = gam * (pzp + v * Ep)
                if not (0.0 < pz < sqrt_dm):
                    return 0.0
                jac = gam * (Ep + v * pzp) / Ep
                Em = gam * (Ep + v * pzp)
                return (G_DOF / (4.0 * math.pi**2)) * pt * jac * (pz / Em) * n_fd(Ep)

            def map_trans(pzp, pt):
                Ep = math.sqrt(pzp * pzp + pt * pt + M0_SQ)
                pz = gam * (pzp + v * Ep)
                if pz <= sqrt_dm:
                    return 0.0
                pzp_b = math.sqrt(pz * pz - DM_SQ)
                jac = gam * (Ep + v * pzp) / Ep
                Em = gam * (Ep + v * pzp)
                return (G_DOF / (4.0 * math.pi**2)) * pt * jac * (pz * (pz - pzp_b) / Em) * n_fd(Ep)

            def map_trans_f(pzp, pt):
                Ep = math.sqrt(pzp * pzp + pt * pt + M0_SQ)
                pz = gam * (pzp + v * Ep)
                if pz <= sqrt_dm:
                    return 0.0
                jac = gam * (Ep + v * pzp) / Ep
                Em = gam * (Ep + v * pzp)
                return (G_DOF / (4.0 * math.pi**2)) * pt * jac * (pz / Em) * n_fd(Ep)

            # Use smooth Gauss-Legendre in fluid-frame (pzp, pt) split at pz = 0 and pz = sqrt_dm.
            pzx, pzw = np.polynomial.legendre.leggauss(48)
            ptx, ptw = np.polynomial.legendre.leggauss(36)
            pt_n = 12.5 * (ptx + 1.0)
            pt_w = 12.5 * ptw
            pr = fr = pt_val = ft = 0.0
            for pt_v, wt in zip(pt_n, pt_w):
                # Solve gam*(pzp + v*sqrt(pzp^2 + pt^2 + M0_SQ)) = c for c = 0 and sqrt_dm.
                def invert_pz(c):
                    # pzp = gam * (c - v * sqrt(c^2 + pt^2 + M0_SQ))
                    return gam * (c - v * math.sqrt(c * c + pt_v * pt_v + M0_SQ))

                b0 = invert_pz(0.0)
                b1 = invert_pz(sqrt_dm)
                panels = []
                if b1 > b0:
                    panels.append((max(b0, -25.0), min(b1, 25.0), "r"))
                lo_t = max(b1, -25.0)
                if lo_t < 0.0:
                    panels.append((lo_t, 0.0, "t"))
                    panels.append((0.0, 25.0, "t"))
                elif lo_t < 25.0:
                    panels.append((lo_t, 25.0, "t"))
                for a, b, fn_p in panels:
                    if b <= a:
                        continue
                    nodes = 0.5 * (a + b) + 0.5 * (b - a) * pzx
                    wts = 0.5 * (b - a) * pzw
                    for pzp_v, wz in zip(nodes, wts):
                        Ep = math.sqrt(pzp_v * pzp_v + pt_v * pt_v + M0_SQ)
                        pz = gam * (pzp_v + v * Ep)
                        if pz <= 0.0:
                            continue
                        w_tot = (G_DOF / (4.0 * math.pi**2)) * pt_v * wt * wz * (gam * (Ep + v * pzp_v) / Ep) * n_fd(Ep) / (gam * (Ep + v * pzp_v))
                        if fn_p == "r":
                            pr += w_tot * (2.0 * pz * pz)
                            fr += w_tot * pz
                        else:
                            pzp_b = math.sqrt(max(0.0, pz * pz - DM_SQ))
                            pt_val += w_tot * (pz * (pz - pzp_b))
                            ft += w_tot * pz
            pe = int_2d(emerg_p, 0.0, 25.0, pt_hi)

        ptot = pr + pt_val + pe
        dpeq_f = float(delta_P_eq)
        return {
            "v": v,
            "gamma": round(gam, 4),
            "refl_flux_frac": round(fr / (fr + ft), 6),
            "P_refl": round(pr, 8),
            "P_trans": round(pt_val, 8),
            "P_emerg": round(pe, 8),
            "P_tot": round(ptot, 8),
            "P_OOE": round(ptot - dpeq_f, 8),
        }

    # Check exact v=0 equilibrium identity: P_tot(v=0) == P_eq(m_-) - P_eq(m_+).
    c0 = collisionless_components(0.0)
    v0_rel_err = abs(c0["P_tot"] - float(delta_P_eq)) / float(delta_P_eq)
    assert v0_rel_err < 1e-6, f"v=0 eq identity mismatch: {c0['P_tot']} vs {float(delta_P_eq)}"

    coll_series = [c0] + [collisionless_components(v) for v in [0.1, 0.3, 0.5, 0.7, 0.9, 0.96, 0.99, 0.999, 0.9999]]
    bm_rel_err_0999 = abs(coll_series[-2]["P_tot"] - float(P_BM_massive)) / float(P_BM_massive)
    bm_rel_err = abs(coll_series[-1]["P_tot"] - float(P_BM_massive)) / float(P_BM_massive)
    assert bm_rel_err < 2e-3, f"BM limit mismatch at v=0.9999: {coll_series[-1]['P_tot']} vs {float(P_BM_massive)}"
    assert coll_series[-1]["P_tot"] <= coll_series[-2]["P_tot"], "expected monotone approach from above"

    # Verify SymPy check of omitted dT/dx sign in -L[f0].
    p_z, E_s, T_s, v_s, gam_s, dm2p, Tp = sp.symbols("p_z E T v gamma dm2p Tp", positive=True)
    u = gam_s * (E_s - v_s * p_z) / T_s
    # d/dx(u) at fixed p_z gives gam/T * dm2p/(2E) - gam*(E-v*pz)/T^2 * Tp
    du_dx = gam_s * dm2p / (2 * E_s * T_s) - gam_s * (E_s - v_s * p_z) * Tp / T_s**2
    # d/dp_z(u) gives gam/T * (pz/E - v)
    du_dpz = gam_s * (p_z / E_s - v_s) / T_s
    # -L[f0] / (f0*(1-f0)) = (pz/E)*du_dx - (dm2p/(2E))*du_dpz
    rhs = sp.simplify((p_z / E_s) * du_dx - (dm2p / (2 * E_s)) * du_dpz)
    expected_rhs = gam_s / (E_s * T_s) * (dm2p * v_s / 2 - p_z * (E_s - v_s * p_z) * Tp / T_s)
    assert sp.simplify(rhs - expected_rhs) == 0

    return {
        "distorted_wall_midpoint_z0": mp.nstr(z0, 16),
        "strictly_monotone_min_darg": mp.nstr(darg_min, 16),
        "max_slope_z_peak": round(z_peak, 10),
        "max_hp": round(hp_max, 12),
        "L_eff_over_L": round(L_eff_ratio, 10),
        "L_eff_L5": round(5.0 * L_eff_ratio, 6),
        "L_eff_L20": round(20.0 * L_eff_ratio, 6),
        "closest_tanh_zc": round(zc_fit, 8),
        "closest_tanh_w": round(w_fit, 8),
        "closest_tanh_L2_dist": round(l2_dist, 8),
        "closest_tanh_Linf_dist": round(linf_dist, 8),
        "sympy_dT_source_sign_verified": True,
        "collisionless_P_eq_minus": mp.nstr(P_eq_minus, 14),
        "collisionless_P_eq_plus": mp.nstr(P_eq_plus, 14),
        "collisionless_delta_P_eq": mp.nstr(delta_P_eq, 14),
        "collisionless_v0_rel_err": f"{v0_rel_err:.3e}",
        "bodeker_moore_massive_exact": mp.nstr(P_BM_massive, 14),
        "bodeker_moore_massless_ref": mp.nstr(P_BM_massless, 14),
        "bodeker_moore_v0999_rel_err": f"{bm_rel_err_0999:.3e}",
        "bodeker_moore_v09999_rel_err": f"{bm_rel_err:.3e}",
        "collisionless_series": coll_series,
    }


def verify_thm4() -> dict:
    # Exact relativistic bag-EOS hydrodynamics (Espinosa-Konstandin-No-Servant 2010).
    cs = 1.0 / math.sqrt(3.0)

    def v_jouguet(alpha: float) -> float:
        return (cs + math.sqrt(alpha * alpha + 2.0 * alpha / 3.0)) / (1.0 + alpha)

    def mu_lorentz(a: float, b: float) -> float:
        return (a - b) / (1.0 - a * b)

    def deflagration_heating(vw: float, alpha_n: float) -> dict:
        # For subsonic deflagration (vw < cs): fluid behind wall is at rest (v_- = vw),
        # fluid in front of wall has v_+ from matching at fixed alpha_+ = alpha_n * (T_n/T_+)^4.
        # Integrate self-similar ODE from (xi=vw, v=mu(vw, v_+)) outward until shock condition
        # v(xi_sh) * xi_sh == cs^2 (Wait: shock condition is mu(xi_sh, v_sh) * xi_sh = 1/3,
        # where v_sh = v(xi_sh) in universe frame!).
        def v_plus_from_alpha_plus(ap: float) -> float:
            # Deflagration branch (v_+ <= v_- = vw, smaller root) with exact bag EOS matching.
            disc = (1.0 / (3.0 * vw) + vw) ** 2 - 4.0 * (1.0 / 3.0 + ap * (1.0 / 3.0 - ap))
            # Standard EKS Eq. (2.11):
            term = 1.0 / (6.0 * vw) + vw / 2.0
            rad = (1.0 / (6.0 * vw) - vw / 2.0) ** 2 + ap * (ap + 2.0 / 3.0 - 1.0 / (3.0 * vw * vw))
            # Actually use direct quadratic: vm = vw, vp * vm = (1 - (1+ap)*vp/vm)/(3)...
            # Exact EKS (1004.4187) Eq. (17): vp/vm = (1/3 + ap) / (1 - ap) is for Jouguet? No:
            # Exact bag matching: v_+ v_- = (1 - (1-3*ap)*r)/... derive cleanly from T^{0z}, T^{zz}:
            #   vm*gm^2*wm = vp*gp^2*wp
            #   vm^2*gm^2*wm + wm/4 = vp^2*gp^2*wp + wp/4 - ap*wp*(3/4)...
            # With ap = eps / (a_+ T_+^4) = 4 eps / (3 wp):
            # Divide T^{zz} by T^{0z}: vm + 1/(4 vm gm^2) = vp + 1/(4 vp gp^2) - 3*ap/(4 vp gp^2)
            # Simplifies to: 3*vp*vm + 1 - 3*ap*(1-vp^2)/(1) ... let's solve directly via brentq!
            def res(vp):
                gp2 = 1.0 / (1.0 - vp * vp)
                gm2 = 1.0 / (1.0 - vw * vw)
                r = (vp * gp2) / (vw * gm2)  # r = wm / wp
                # T^{zz}/wp: vm^2*gm^2*r + r/4 - (vp^2*gp^2 + 1/4 - 3*ap/4) = 0
                return (vw * vw * gm2 + 0.25) * r - (vp * vp * gp2 + 0.25 - 0.75 * ap)

            return optimize.brentq(res, 1e-9, vw - 1e-12)

        def integrate_to_shock(ap: float) -> tuple[float, float, float]:
            # Fluid velocity in universe frame just ahead of wall: v0 = mu(vw, v_+).
            vp = v_plus_from_alpha_plus(ap)
            v0 = mu_lorentz(vw, vp)
            # EKS self-similar ODE for deflagration wave:
            #   dv/dxi = (2 v / xi) * (1 - v^2) / (1 - v xi) * [mu(xi,v)^2 / cs^2 - 1]^{-1}
            #   dw/w / dxi = 4 * mu(xi,v) / (1 - v^2) * dv/dxi
            # Start with xi * mu(xi,v) < cs^2 and stop at the shock front where xi * mu(xi,v) == cs^2 = 1/3.
            xi = vw
            v = v0
            lnw = 0.0
            h_step = 5e-5
            hit_shock = False
            for _ in range(12000):
                def rhs(xi_s, v_s):
                    m_s = mu_lorentz(xi_s, v_s)
                    denom = m_s * m_s / (cs * cs) - 1.0
                    if denom >= -1e-10:
                        raise ValueError("approached sound speed singularity")
                    dv = (2.0 * v_s / xi_s) * ((1.0 - v_s * v_s) / (1.0 - v_s * xi_s)) / denom
                    dlnw = (4.0 * m_s / (1.0 - v_s * v_s)) * dv
                    return dv, dlnw

                s_curr = xi * mu_lorentz(xi, v) - cs * cs
                try:
                    k1v, k1w = rhs(xi, v)
                    k2v, k2w = rhs(xi + 0.5 * h_step, v + 0.5 * h_step * k1v)
                    k3v, k3w = rhs(xi + 0.5 * h_step, v + 0.5 * h_step * k2v)
                    k4v, k4w = rhs(xi + h_step, v + h_step * k3v)
                except ValueError:
                    h_step *= 0.25
                    if h_step < 1e-9:
                        raise RuntimeError(f"step underflow near sound speed for vw={vw}, ap={ap}")
                    continue
                v_next = v + h_step * (k1v + 2 * k2v + 2 * k3v + k4v) / 6.0
                lnw_next = lnw + h_step * (k1w + 2 * k2w + 2 * k3w + k4w) / 6.0
                xi_next = xi + h_step
                if v_next <= 0.0:
                    # Weak sonic limit: shock strength vanishes at xi = cs (w_sh = w_n).
                    w_plus_over_wn = math.exp(-lnw)
                    return ap * w_plus_over_wn - alpha_n, w_plus_over_wn**0.25, cs
                if xi_next >= 0.99:
                    break
                s_next = xi_next * mu_lorentz(xi_next, v_next) - cs * cs
                if s_curr < 0.0 and s_next >= 0.0:
                    f = -s_curr / (s_next - s_curr)
                    xi = xi + f * h_step
                    v = v + f * (v_next - v)
                    lnw = lnw + f * (lnw_next - lnw)
                    hit_shock = True
                    break
                xi, v, lnw = xi_next, v_next, lnw_next
            if not hit_shock:
                raise RuntimeError(f"shock not reached for vw={vw}, ap={ap}")

            vp_sh = 1.0 / (3.0 * xi)
            w_sh_over_wn = (xi / (1.0 - xi * xi)) / (vp_sh / (1.0 - vp_sh * vp_sh))
            w_plus_over_wn = w_sh_over_wn * math.exp(-lnw)
            return ap * w_plus_over_wn - alpha_n, w_plus_over_wn**0.25, xi

        # Solve ap such that ap * (T_+/T_n)^4 = alpha_n.
        ap_sol = optimize.brentq(lambda ap: integrate_to_shock(ap)[0], 1e-3, alpha_n)
        res, Tp_over_Tn, xi_sh = integrate_to_shock(ap_sol)
        assert abs(res) < 1e-9
        return {
            "vw": vw,
            "alpha_n": alpha_n,
            "alpha_plus": round(ap_sol, 6),
            "T_plus_over_Tn": round(Tp_over_Tn, 6),
            "xi_shock": round(xi_sh, 6),
            "archive_T_over_Tn_at_h1": round(1.0 + alpha_n * vw, 6),
            "heating_ratio_hydro_to_archive": round((Tp_over_Tn - 1.0) / (alpha_n * vw), 4),
        }

    alphas = [0.025, 0.05, 0.075, 0.1]
    jouguet = [{"alpha": a, "v_J": round(v_jouguet(a), 6)} for a in alphas]
    heating = [deflagration_heating(0.5, a) for a in alphas]

    return {
        "c_s": round(cs, 10),
        "jouguet_speeds": jouguet,
        "deflagration_heating_vw05": heating,
        "archive_hydro_drag_at_vw05": round(0.10 * 0.5 * 0.5, 6),
        "archive_hydro_drag_at_c_s": round(0.10 * cs * cs, 6),
        "archive_hydro_drag_at_v096": round(0.10 * 0.96 * 0.96, 6),
    }


def main() -> int:
    if len(sys.argv) < 2:
        print("usage: theorems_verify.py <solve_fixed_bin> [out_json] [--only=thm1|thm2|thm3|thm4]", file=sys.stderr)
        return 2
    bin_path = pathlib.Path(sys.argv[1]).resolve()
    only = None
    out_path = REPO / "data" / "theorems_results.json"
    for arg in sys.argv[2:]:
        if arg.startswith("--only="):
            only = arg.split("=", 1)[1]
        else:
            out_path = pathlib.Path(arg).resolve()

    if only == "thm1":
        verify_thm1(bin_path)
        print("ONLY_THM1_OK")
        return 0
    if only == "thm2":
        verify_thm2(bin_path)
        print("ONLY_THM2_OK")
        return 0
    if only == "thm3":
        verify_thm3()
        print("ONLY_THM3_OK")
        return 0
    if only == "thm4":
        verify_thm4()
        print("ONLY_THM4_OK")
        return 0

    t1 = verify_thm1(bin_path)
    t2 = verify_thm2(bin_path)
    t3 = verify_thm3()
    t4 = verify_thm4()

    res = {
        "problem": "PC-014513",
        "theorem1_bgk_greens_and_ir_log": t1,
        "theorem2_relativistic_cutoff": t2,
        "theorem3_liouville_wkb_and_dT": t3,
        "theorem4_bag_hydrodynamics": t4,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(res, indent=2) + "\n")
    print(
        f"THEOREMS_OK "
        f"ir_log_err={t1['IR_grazing_rel_err']} "
        f"cpp_py_err={t1['cpp_vs_python_wallframe_v0512']['rel_diff']} "
        f"diff_v1_err={t2['diffusive_v1_rel_err_at_09999']} "
        f"v0_eq_err={t3['collisionless_v0_rel_err']} "
        f"bm_err={t3['bodeker_moore_v09999_rel_err']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
