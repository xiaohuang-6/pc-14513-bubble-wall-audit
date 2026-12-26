# PC-14513: Relaxation-Time Archive Audit, Exact BGK/Cutoff/Liouville/Hydro Theorems & Primary-Source Audit

**Claim type:** `partial result` (no official checking program exists for `PC-14513`).

This repository provides a self-contained, fully reproducible partial result toward [PC-14513 · Terminal wall speed of strong thermal electroweak bubbles](https://openrsi.foundation/openrsi-physics/#commons/p/PC-014513). It does **not** solve the full open problem (coupled non-$\tanh$ scalar-field EOMs, beyond-leading-log $2 \to 2$ collision operators with self-consistent thermal masses, nonlinear $\delta f$ backreaction, full relativistic hydrodynamics across all regimes, or non-WKB quantum transport at $L_w T_n \sim \mathcal{O}(1)$).

## Headline Results

1. **8,192-row archive audit & portable ISO C++17 repair (`solver/solve_fixed.cpp.gz`).**
   - SHA-256 verified against `archive/archive_manifest.json`; bit-exact replay of all `8,192 / 8,192` rows (`max_prec9_diff = 0.000e+00`, `crn_mismatches = 0`, `max_trunc_vec = 5.000e-10`, `max_trunc_scalar = 4.995e-09`, `max_hydro_resid = 5.000e-10`).
   - `8,192 / 8,192` rows exhibit a kinetic drag turnover from $v = 0.928$ to $v = 0.960$; `628 / 8,192` rows (all in case 7: $L = 20, \alpha = 0.100$) report `firstBalance = -1`.
   - Paired CRN width-sensitivity ratio $P_{\text{kin}}(L=5)/P_{\text{kin}}(L=20)$ at $v = 0.512$ is $3.793$–$3.794$ (range $3.600$–$3.963$, below the naive diffusive ratio $4.000$ due to $\tau/L$ crossover), with CRN pairing reducing SE by $1.459$–$1.460\times$.
   - Catalogs 12 concrete defects and repairs compilation under `-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror` with zero warnings.
2. **Theorem 1 — Exact BGK Green's function, crossover bounds & IR-grazing logarithm.**
   - Exact cell update verified symbolically (residual $0$), exact $\tau/L$ scale invariance, strict monotonicity ($\partial_\tau P > 0$, $\partial_L P < 0$), constant-$(m_0, T_0)$ Fourier–Plancherel bound $P_{\text{const}}(\kappa) \le \kappa C_{\text{diff}}$ (diffusive match `8.759e-06`), exact closed-form IR-grazing log coefficient $A(0.5, m_0) = 0.05678450722956839$ (matched to `3.365e-05`), and C++ fluid-frame vs. Python wall-frame agreement to `3.125e-08`.
3. **Theorem 2 — Relativistic cutoff extinction theorem.**
   - Exact proof that $\mu \le \mu_{\max} = 0.98$ enforces exponential extinction as $v \to 1^-$, explaining the universal turnover on all `8,192` archived rows (legacy error reaches `-22.11%` at $v=0.960$ and `-72.28%` at $v=0.995$ for $L=5, \alpha=0.025, \tau=2.5$, while true continuum diffusive drag approaches the finite plateau `0.01592651882010086`, matched to `4.883e-04` at $v = 0.9999$).
4. **Theorem 3 — Distorted-wall WKB geometry, omitted $T'$ source & collisionless Liouville pressure.**
   - Effective local thickness $L_{\text{eff}}/L = 0.4632912036$ ($L_{\text{eff}} T_n = 2.316456$ at $L=5$), closest pure $\tanh$ fit (`L^2 = 0.02356431`, `L^inf = 0.01835253`), exact omitted $-p_z(E-vp_z)T'/T$ source (reducing continuum drag by up to `41.35%`), exact $v = 0$ equilibrium identity (`9.719e-09`), classical reflection carrying `15.98%` of flux and `46.86%` of collisionless pressure at $v = 0.5$, and massive Bödeker–Moore limit `0.44277009840406` (matched from above to `5.639e-04` at $v = 0.9999$).
5. **Theorem 4 — Relativistic bag-EOS hydrodynamics & primary-source audit.**
   - Exact Jouguet speeds $v_J \in [0.691559, 0.776580]$ and EKS (2010) subsonic deflagration heating at $v_w = 0.5$ exceed `archive/solve.cpp`'s linear $1 + \alpha v_w$ proxy by $2.17\times$–$3.84\times$.
   - Direct audit of all 6 references in `problem.json` (`9/9` leading-log amplitude positivity checks, `6/6` CxSM tree-level benchmark checks, and `7` verbatim upstream catches including `arXiv:2607.14867` L226 vs L328 $m_{W,D}^2$ Higgs-doublet mismatch of `-9.091%`).

## Repository Layout

- `archive/` — Original `problem.json`, `README.md`, `solve.cpp`, lossless `gzip -9 -n` copies of `results_0..3.json.gz`, and `archive_manifest.json` (original batch submission script and raw scheduler logs are omitted to avoid publishing cluster account/path metadata; originally run as a 4-task OpenMP CPU array with `RUNS=2048` per task, 128 threads/task, `g++ -O3 -march=znver3 -std=c++17 -fopenmp`).
- `solver/` — Portable ISO C++17 repaired solver (`solve_fixed.cpp.gz`) and usage notes (`README.md`).
- `scripts/` — `audit_archive.py`, `theorems_verify.py`, `lit_audit.py`, `tamper_tests.py` (16 adversarial tests), and `check_repo.py`.
- `data/` — Canonical JSON outputs (`archive_summary.json`, `theorems_results.json`, `lit_audit.json`).
- `proof.md` — Complete proofs of Theorems 1–4 and audit tables.
- `log.md` — Honest engineering log of caught bugs, sign fixes, and verification iterations.
- `trace/events.jsonl` — Clean structured session trace.
- `verify.sh` & `check_output.txt` — Deterministic end-to-end verification script and byte-identical canonical log.
- `manifest.json` — SHA-256 hashes of repository artifacts.

## Reproducing

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Supports `--tamper` (runs only the 16 adversarial tamper tests) and `--generate` (regenerates `data/*.json`). Verified with `g++ 14.3.0`, Python `3.13.18`, `numpy 2.5.4`, `scipy 1.18.1`, `sympy 1.14.0`, `mpmath 1.4.1`, and `flint 0.9.0`.

## License

Code is licensed under Apache-2.0; text, proofs, and derived data are licensed under CC BY 4.0. See `LICENSE`.
