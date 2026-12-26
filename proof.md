# Rigorous Analytical Derivations, Archive Audit, and Verification (`PC-14513`)

> **Scope disclaimer (honest `partial result`).** This document does **not** resolve the full open problem **PC-14513** (coupled non-$\tanh$ scalar-field equations of motion, beyond-leading-log $2 \to 2$ collision operators with self-consistent thermal masses, nonlinear $\delta f$ backreaction, full relativistic hydrodynamics across deflagration/hybrid/detonation branches, and non-WKB quantum transport at $L_w T_n \sim \mathcal{O}(1)$). Instead, it delivers: (i) a complete bit-exact forensic audit and portable ISO C++17 repair of the 8,192-row archived relaxation-time dataset; (ii) **Theorems 1–4** with exact symbolic, arbitrary-precision (`mpmath` 40 dps), and Lorentz-boosted continuum BGK verifications; and (iii) a programmatic audit of all six primary sources listed in `problem.json` (four full arXiv LaTeX sources and two abstracts).

---

## 0. Archived Model Specification

In `archive/solve.cpp` (`pc = 14513`, `heat = 1`), all quantities are in units of the baseline plasma temperature $T_n = 1$, with $g = 12$ fermionic degrees of freedom, mass-squared profile $m^2(h) = m_0^2 + \Delta m^2 h^2$ ($m_0^2 = 0.2$, $\Delta m^2 = 2.0$), dimensionless coordinate $z = x/L \in [-5, 5]$, and distorted wall profile
$$h(z) = \frac{1}{2}\Bigl[1 + \tanh\bigl(z + c\, e^{-z^2}\bigr)\Bigr], \qquad c = 0.18.$$
The eight control cases are indexed by $a = \text{case} \bmod 4 \in \{0,1,2,3\}$ and $b = \lfloor \text{case}/4 \rfloor \in \{0,1\}$, setting
$$\alpha = 0.025(1 + a) \in \{0.025, 0.050, 0.075, 0.100\}, \qquad L = \begin{cases} 5 & (b = 0), \\ 20 & (b = 1). \end{cases}$$
Each replicate $\text{rep} \in \{0, \dots, 1023\}$ draws $\tau = 1 + 3 U$ with $U \sim \mathrm{Uniform}(0,1)$ from `std::mt19937_64` seeded by $1000003 \times 14513 + \text{rep}$ (independent of $\text{case}$, creating exact common-random-numbers pairing across all 8 cases). On the discrete speed grid $v_j = 0.032\, j$ ($j = 1, \dots, 30$; $v \in [0.032, 0.960]$) with $\gamma = (1 - v^2)^{-1/2}$, imposed heating is $T(z) = 1 + \alpha h(z) v$, local equilibrium is $f_0 = [\exp(\gamma(E - v p_z)/T) + 1]^{-1}$, and total opposition is $P_{\text{opp}}(v) = P_{\text{kin}}(v) + 0.10\, v^2$. The reported `firstBalance` is the smallest $v_j$ with $P_{\text{opp}}(v_j) > \alpha$ (or $-1$ if absent).

---

## 1. Forensic Audit of the 8,192-Row Archive

Verified by `scripts/audit_archive.py` and summarized in `data/archive_summary.json`:

- **Integrity & bit-exact replay:** All four shards (`results_0..3.json.gz`, 2,048 rows each, `failed = 0`, 8,192 rows total) pass SHA-256 verification against `archive/archive_manifest.json` and replay bit-identically with `solver/solve_fixed.cpp.gz --mode=legacy --prec=9` (`8192/8192` rows, `max_prec9_diff = 0.000e+00`).
- **Output truncation:** Comparing `prec = 9` archived values to `prec = 17` gives `max_trunc_scalar = 4.995e-09` (`relaxTime`), `max_trunc_vec = 5.000e-10` (`kinetic` / `opposition`), and `max_hydro_resid = 5.000e-10` for $P_{\text{opp}} - P_{\text{kin}} - 0.10 v^2$.
- **CRN pairing & RNG quality:** `crn_mismatches = 0` across all 1,024 replicate IDs. On the 1,024 unique $\tau$ values: sample mean $2.491433$ (expected $2.5$), SD $0.855517$ (expected $\sqrt{3}/2 \approx 0.866025$), uniform KS statistic $D = 0.015466$ ($p \approx 0.9659$).
- **Universal turnover & missing balances:** `8192/8192` rows (100%) decrease in `kinetic` between $v = 0.928$ and $v = 0.960$. All `628/8192` rows with `firstBalance = -1` occur in case 7 ($L = 20, \alpha = 0.100$: `628/1024 = 61.33%` have no crossing on $v \le 0.960$; the remaining `396` cross at $v = 0.960$).
- **Paired width sensitivity ($v = 0.512$):** Mean kinetic ratio $P_{\text{kin}}(L=5)/P_{\text{kin}}(L=20)$ is $3.793921$ ($\alpha=0.025$), $3.793484$ ($0.050$), $3.793064$ ($0.075$), and $3.792660$ ($0.100$), spanning $[3.600, 3.963]$ rather than the naive diffusive value $4.000$ because $L = 5$ ($\tau/L \in [0.2, 0.8]$) enters the ballistic-crossover regime. CRN pairing cuts the difference standard error by $1.459$–$1.460\times$ relative to naive unpaired variance. On mutually balanced pairs, widening $L$ from $5$ to $20$ raises mean `firstBalance` by $+0.072313$ ($\alpha=0.025$, $n=1024$), $+0.077219$ ($0.050$, $n=1024$), $+0.085156$ ($0.075$, $n=1024$), and $+0.110061$ ($0.100$, $n=396$).
- **Defect catalog & single-rep ablation ladder (`case=0, rep=0`, $\tau = 3.58312343$):** Twelve defects are cataloged in `data/archive_summary.json` (including `atoi(getenv("RUNS"))` null-dereference UB, non-portable `<bits/stdc++.h>` and `M_PI`, endpoint gradient zeroing, rounded `0.61803398875`, omitted $\Delta\mu = 0.96$ normalization inflating weights by $1/0.96 = +4.167\%$, hard cutoffs $p \le 12$ and $\mu \in [0.02, 0.98]$, omitted $T'$ source, straight-line non-Liouville trajectories, ad-hoc $0.10 v^2$ drag, and coarse $\Delta v = 0.032$ grid). Ablation max relative shifts vs legacy: `exact_grad_only` (`2.031e-03`), `exact_phi_only` (`3.401e-11`), `normalize_mu_096` (`3.852e-02`), `N512_J256_same_box` (`5.936e-02`, still turns over), `include_dT_legacy_grid` (`1.156e-01`), and `N128_J64_full_mu_p12` (`1.935e-01`, **eliminates turnover**).

---

## 2. Theorem 1: Exact BGK Green's Function, Crossover Bounds, and IR-Grazing Logarithm

**Statement.** Consider the straight-line relaxation-time kinetic equation along $x \in [-5L, 5L]$ for fixed $(p, \mu, s)$ with $p_z = s \mu p$, $E(x) = \sqrt{p^2 + m^2(x)}$, and $\ell(x) = \tau |p_z|/E(x)$:
$$\frac{p_z}{E(x)} \partial_x \delta f_s + \frac{\delta f_s}{\tau} = S(x), \qquad S(x) = \frac{d(h^2)}{dx} \frac{\gamma v f_0(1-f_0)}{E(x) T(x)},$$
with $\delta f_{+1}(-5L) = 0$ and $\delta f_{-1}(+5L) = 0$.

1. **Exact local update & scale invariance.** On any cell of width $\Delta x$ with constant $(\ell, S)$, the exact unique solution of $\ell f' + f = \tau S$ is $f(x + \Delta x) = f(x) e^{-\Delta x/\ell} + \tau S (1 - e^{-\Delta x/\ell})$, verified symbolically with residual $0$. In scaled coordinate $z = x/L$ with $g(z) = d(h^2)/dz > 0$, the continuous kinetic pressure $P_{\text{kin}}(v, \alpha, L, \tau)$ depends on $(L, \tau)$ **solely** through the Knudsen-like ratio $\kappa = \tau/L$.
2. **Strict monotonicity.** Since $g(z) > 0$, $S(z) > 0$, and the Green's kernel
   $$K_\kappa(z, z'; p, \mu) = \exp\!\left(-\frac{1}{\kappa}\left|\int_{z'}^z \frac{E(z'')}{|p_z|}\, dz''\right|\right)$$
   satisfies $\partial_\kappa K_\kappa > 0$ pointwise for all $z \neq z'$, we have $\partial_\tau P_{\text{kin}} > 0$ and $\partial_L P_{\text{kin}} < 0$ everywhere for both constant and variable $(m, T)$.
3. **Constant-$(m_0, T_0)$ Fourier–Plancherel bound & diffusive limit.** When $m(x) \equiv m_0$ and $T(x) \equiv 1$, the convolution kernel $k_\kappa(u) = \kappa e^{-|u|/\ell_z}$ ($\ell_z = \kappa \mu p/E$) has nonnegative Fourier transform $\widehat{k}_\kappa(\omega) = \frac{2\kappa \ell_z}{1 + (\omega \ell_z)^2} \le 2\kappa \ell_z$, which by Plancherel's theorem yields
   $$P_{\text{const}}(\kappa) \le \kappa\, C_{\text{diff}}(v, m_0), \qquad C_{\text{diff}}(v, m_0) = \frac{g \gamma v}{4\pi^2} I_{g^2} \int_0^\infty \frac{p^2}{E^2}\, dp \int_{-1}^1 d\mu\, f_0(1-f_0),$$
   with $I_{g^2} = \int_{-5}^5 g(z)^2\, dz$, and exact diffusive asymptote $P_{\text{const}}(\kappa)/\kappa \to C_{\text{diff}}$ as $\kappa \to 0^+$.
4. **Exact IR-grazing logarithm.** Removing the grazing cutoff ($\mu \in [0, 1]$) at fixed $v \in (0, 1)$, $m_0 > 0$, and $T_0 = 1$, splitting $W(\mu) = f_{0,+}(1-f_{0,+}) + f_{0,-}(1-f_{0,-}) = W(0) + O(\mu^2)$, and evaluating $\int_0^1 \mu^{-1} e^{-|z-z'|/(a\mu)}\, d\mu = E_1(|z-z'|/a)$ ($a = \kappa p/E$) gives, via $p\, dp/E = dE$:
   $$P_{\text{const}}(\kappa) = A(v, m_0)\, \ln \kappa + B(v, m_0) + O(\kappa^{-1}), \qquad A(v, m_0) = \frac{g (\Delta h^2)^2 v}{4\pi^2} \frac{1}{e^{\gamma m_0} + 1},$$
   where $\Delta h^2 = h(5)^2 - h(-5)^2$.

**Numerical verification (`data/theorems_results.json`).**
- `Ig2_scaled = 0.3825862239211345`, `C_diff_const_m0_v05 = 0.04345998298300531`; at $\kappa = 10^{-3}$, $P_{\text{const}}/\kappa$ matches $C_{\text{diff}}$ to relative error `8.759e-06`.
- Fourier–Plancherel bound $P_{\text{const}}/(\kappa C_{\text{diff}}) \le 1$ holds at all five checks: `0.999991` ($\kappa=10^{-3}$), `0.996366` ($0.1$), `0.937499` ($0.5$), `0.693169` ($2.0$), `0.312558` ($10.0$).
- Exact IR-grazing coefficient at $v=0.5$: $A = 0.05678450722956839$ vs finite-difference slope $(P(10^5)-P(10^4))/\ln 10 = 0.056782596643$ (relative error **`3.365e-05`**).
- Variable-$(m, T)$ scale invariance holds identically across matching $\kappa = \tau/L$: `(L=5, tau=1.0)` and `(L=20, tau=4.0)` both yield `0.005124904086`; `(L=5, tau=2.5)` and `(L=20, tau=10.0)` both yield `0.012200155209`.
- Independent C++ fluid-frame vs Python wall-frame at `(L=5, alpha=0.025, tau=2.5, v=0.512)`: `0.01253388693` vs `0.012533886538` (relative difference **`3.125e-08`**).

---

## 3. Theorem 2: Relativistic Cutoff Extinction Theorem and Continuum Limit

**Statement.** For any $m > 0$, $v \in (0, 1)$, and $\mu \in [0, 1)$, the function $\psi(p) = \gamma(\sqrt{p^2 + m^2} - v\mu p)$ on $p \ge 0$ attains its unique global minimum at $p_* = m v \mu / \sqrt{1 - v^2 \mu^2}$, with value
$$\min_{p \ge 0}\, \gamma\bigl(\sqrt{p^2 + m^2} - v\mu p\bigr) = m \gamma \sqrt{1 - v^2 \mu^2} = m \sqrt{1 + \gamma^2 v^2 (1 - \mu^2)}.$$
*Proof.* Differentiating gives $\psi'(p) = \gamma(p/E - v\mu)$, which vanishes uniquely at $p/E = v\mu \iff p = p_*$; $\psi''(p) = \gamma m^2 / E^3 > 0$ proves strict convexity. Substituting $E_* = m/\sqrt{1-v^2\mu^2}$ yields the stated minimum (verified symbolically with zero residual). $\square$

**Corollary 2a (Spurious exponential extinction).** Because `archive/solve.cpp` restricts $\mu \le \mu_{\max} = 0.98$ ($1 - \mu_{\max}^2 = 0.0396 > 0$), every mode in its integrand obeys $f_0(1-f_0) \le \exp(-m_{\min}\sqrt{1 + 0.0396\,\gamma^2 v^2}/T_{\max})$, forcing $P_{\text{kin}}^{\text{legacy}}(v) \to 0$ exponentially as $\gamma \to \infty$ ($v \to 1^-$). This is the exact mechanism behind the turnover observed on all `8,192/8,192` archived rows between $v = 0.928$ and $v = 0.960$ (and persists at $4\times$ resolution `N=512, J=256`, while disappearing as soon as $\mu \in [0, 1]$ is restored).

**Corollary 2b (Exact continuum Lorentz-boosted diffusive plateau).** Transforming to fluid rest-frame coordinates $(p', \mu')$ at reference mass $m_{\text{ref}} = m_0$ via $p_z = \gamma(p_z' + v E')$, $p_\perp = p_\perp'$, Jacobian $dp_z = \frac{\gamma(E'+vp_z')}{E'} dp_z'$, the true continuum diffusive pressure satisfies (for $T = 1 + \alpha h v$):
$$\lim_{v \to 1^-} P_{\text{diff}}(v; L, \tau, \alpha) = \frac{g\tau}{4\pi^2 L} \int_{-5}^5 g(z)^2\, dz \int_0^\infty \frac{p'}{E'(p',z)} \frac{f_0(1-f_0)}{T(z)} \ln\!\left(\frac{E'(p',z)+p'}{E'(p',z)-p'}\right) dp' > 0.$$
For `L=5, alpha=0.025, tau=1`, 40-dps `mpmath` gives **`0.01592651882010086`**, matched by `solve_fixed --mode=bgk_continuum --diffusive=1` at $v = 0.9999$ (`0.01591874234`, rel err **`4.883e-04`**).

**Quantitative legacy error at `(L=5, alpha=0.025, tau=2.5)`:** Legacy deviates from the continuum BGK result by `+0.197%` ($v=0.032$), `-0.320%` ($0.512$), `-2.538%` ($0.768$), `-8.357%` ($0.896$), `-12.692%` ($0.928$), **`-22.110%` ($0.960$)**, **`-36.902%` ($0.980$)**, **`-54.449%` ($0.990$)**, and **`-72.278%` ($0.995$)**. At mean $\tau = 2.5$ for case 7 (`L=20, alpha=0.100`), legacy reports a false runaway (`-1`), continuum BGK without $T'$ finds a steady root at `0.95445` (`firstBalance = 0.960`), and restoring the omitted $T'$ term returns it to runaway (`-1`).

---

## 4. Theorem 3: Distorted-Wall WKB Metrics, Omitted $T'$ Source, and Collisionless Liouville Pressure

1. **Exact distorted-wall geometry.** For $\phi(z) = z + 0.18 e^{-z^2}$, $\phi'(z) = 1 - 0.36 z e^{-z^2}$ attains its unique global minimum at $z = 1/\sqrt{2}$ with value $1 - 0.18\sqrt{2/e} = 0.8456025007070728 > 0$, proving $h(z)$ is strictly increasing on $\mathbb{R}$. Its unique midpoint $h(z_0) = 1/2$ lies at $z_0 = -0.1745957291358355$, peak slope $\max_z h'(z) = 0.539617411333$ occurs at $z_{\text{peak}} = -0.2831838334$, and effective local wall thickness is $L_{\text{eff}}/L = [4 \max h']^{-1} = 0.4632912036$ — giving $L_{\text{eff}} T_n = \mathbf{2.316456}$ ($L=5$, entering the doubtful WKB regime) and $9.265824$ ($L=20$). The best $L^2([-5,5])$ pure $\tanh((z-z_c)/w)$ fit has $(z_c, w) = (-0.14075076, 0.98115254)$, $\|h - h_{\tanh}\|_{L^2} = 0.02356431$, and $\|h - h_{\tanh}\|_{L^\infty} = 0.01835253$.
2. **Exact omitted $T'$ Liouville source term.** For $f_0 = f_0(\gamma(E - v p_z)/T(x))$ under $\mathcal{L} = (p_z/E)\partial_x - \frac{1}{2}(m^2)' E^{-1}\partial_{p_z}$, the exact RHS source $-\mathcal{L}[f_0]$ for $\mathcal{L}[\delta f] + \delta f/\tau = S$ is (verified symbolically with residual $0$):
   $$S(x) = \frac{\gamma f_0(1-f_0)}{E T}\left[\frac{d(h^2)}{dx}\, v - \frac{p_z(E - v p_z)}{T}\,\frac{dT}{dx}\right].$$
   Since $T' = \alpha v h' > 0$, the omitted $T'$ term **reduces** friction relative to `solve.cpp`, shifting continuum BGK downward by up to `10.35%`–`41.35%` across the 8 control cases at $\tau = 2.5$ (and shifting the interpolated `L=5, alpha=0.1` root from `0.86055` to `0.90926`).
3. **Exact collisionless Liouville transport & Bödeker–Moore limit.** Conserving $(E, p_\perp)$ (so $p_z^2 + m^2(x) = \text{const}$) partitions particles into reflected ($0 < p_{z,-} < \sqrt{\Delta m^2} = \sqrt{2}$, momentum transfer $2 p_{z,-}$), transmitted ($p_{z,-} > \sqrt{2}$, transfer $p_{z,-} - \sqrt{p_{z,-}^2 - 2}$), and emerging ($p_{z,+} < 0$, transfer $\sqrt{p_{z,+}^2 + 2} - |p_{z,+}|$). At $v = 0$, the exact equilibrium identity $P_{\text{tot}}(0) = P_{\text{eq}}(m_-) - P_{\text{eq}}(m_+) = 0.32010847311098$ holds to relative error **`9.719e-09`**. At $v = 0.5$, classical reflection carries **`15.98%`** of incoming particle flux and **`0.196876 / 0.420119 = 46.86%`** of total collisionless pressure — completely omitted by `solve.cpp`'s straight-line characteristics. As $v \to 1^-$, $P_{\text{tot}}(v)$ converges from above at $\mathcal{O}(1/\gamma^2)$ to the exact massive Bödeker–Moore pressure
   $$P_{\text{BM}} = g\,\frac{\Delta m^2}{2}\int \frac{d^3 p'}{(2\pi)^3 E_-'}\, f_{\text{FD}}(E_-') = 0.44277009840406$$
   ($-11.45\%$ below the massless fermion reference $g\Delta m^2 T^2/48 = 0.5$), with `0.44663277` at $v=0.999$ (`+0.872%`) and `0.44301976` at $v=0.9999$ (rel err **`5.639e-04`**).

---

## 5. Theorem 4: Relativistic Bag-EOS Hydrodynamics vs. Imposed Proxies

For a relativistic plasma with $c_s = 1/\sqrt{3} \approx 0.577350$, exact Jouguet speeds are $v_J(\alpha) = \frac{c_s + \sqrt{\alpha^2 + 2\alpha/3}}{1 + \alpha}$, giving $v_J = 0.691559, 0.730140, 0.756465, 0.776580$ across $\alpha \in \{0.025, 0.050, 0.075, 0.100\}$. Integrating the exact Espinosa–Konstandin–No–Servant (2010) self-similar deflagration ODE outward from a subsonic wall at $v_w = 0.5$ to the shock front ($\xi_{\text{sh}} \mu(\xi_{\text{sh}}, v_{\text{sh}}) = c_s^2$) yields:

| $\alpha_n$ | $\alpha_+$ | Exact $T_+/T_n$ | $\xi_{\text{shock}}$ | Archive $1 + \alpha_n v_w$ | Ratio $\frac{T_+ - T_n}{\alpha_n v_w T_n}$ |
|---:|---:|---:|---:|---:|---:|
| 0.025 | 0.020725 | 1.047994 | 0.581322 | 1.0125 | **3.840$\times$** |
| 0.050 | 0.037539 | 1.074289 | 0.587892 | 1.0250 | **2.972$\times$** |
| 0.075 | 0.052502 | 1.093252 | 0.593522 | 1.0375 | **2.487$\times$** |
| 0.100 | 0.066288 | 1.108259 | 0.598316 | 1.0500 | **2.165$\times$** |

Thus `archive/solve.cpp`'s imposed heating $T = 1 + \alpha h v$ underestimates true subsonic deflagration plasma heating by **$2.17\times$–$3.84\times$** at $v_w = 0.5$, while its ad-hoc quadratic drag $0.10 v^2$ omits the hydrodynamic sound-speed barrier and shock-wave transition entirely.

---

## 6. Primary-Source Audit (`data/lit_audit.json`)

All six references in `problem.json` were inspected directly (full arXiv LaTeX for `2510.27691`, `2607.14867`, `2607.18207`, `2609.11747`; abstract pages for `1910.13125`, `2602.02861`). Programmatic checks verify `9/9` leading-log $|{\cal M}|^2$ positivity signs in `2607.14867`, `6/6` CxSM tree-level parameter reconstructions in `2609.11747` (rel diff $\le 9.55 \times 10^{-5}$), BP1/BP2 velocity shifts in `2607.14867`, and `7` verbatim upstream catches (notably `2607.14867` L226 stating $m_{W,D}^2 = \frac{5}{3} g_W^2 T_n^2$ without the SM Higgs doublet $\frac{1}{6} g_W^2 T_n^2$ included in L328's $m_W^2 = \frac{11}{12} g_W^2 T_n^2 = \frac{1}{2} \cdot \frac{11}{6} g_W^2 T_n^2$, a $-9.091\%$ shift; `2607.18207` L158 mis-citing `\eqref{eq:delta}` for the $\tanh$ wall profile; and `2607.18207` L429 writing $tg \to tq$ instead of $tq \to tq$). Note also the thematic proximity of the archive's baseline mass $m_0^2 = 0.2$ to the SM top-quark thermal mass $m_q^2 = g_s^2 T^2/6 \approx 0.2017 T^2$ at $g_s = 1.1$.
