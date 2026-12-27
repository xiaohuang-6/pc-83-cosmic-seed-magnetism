# Seed Fields for Magnetism in Galaxies and Galaxy Clusters: Certified MHD, Causality, Blazar-Cascade, Battery, and Dynamo Bounds

**Problem:** [PC-83 · Seed fields for magnetism in galaxies and galaxy clusters](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000083) (`PC-000083`, `Cosmology / Cosmic magnetic fields`, `open`)

**Claim type:** **Partial result** (six certified analytical theorems—including **Theorem 6(b)**, which establishes new differential-form Lagrangian helicity-budget bounds on un-shed net helical fractions across Milky Way, `CARLA J1510+5958`, and Coma benchmarks, alongside extensions of `arXiv:2206.07513` in 6(a) and `arXiv:2406.11798` in 6(c)—verified via SymPy symbolic proofs and 80-decimal-digit `python-flint` `arb` interval certificates, plus a verbatim primary-source audit across 21 open-access arXiv papers spanning 2002–2026, including all 6 sources listed on the live PC-83 problem card; 2 additional primary sources, `arXiv:2206.07513` and `arXiv:2406.11798`, were opened directly in revision 2 for novelty attribution).

---

## 0. Honest Scope and Relationship to the Open Problem

PC-83 asks: *"Which seed fields supplied magnetic flux in galaxies and galaxy clusters, and can gas amplification produce their observed strengths and structure?"*

Two core parts of this question remain open in Nature and are **not** claimed as solved here:
1. Identifying the unique historical physical origin of cosmic seed fields (inflationary vs. phase-transition vs. astrophysical ejecta/batteries) requires next-generation observations (e.g., CTAO, SKA, CMB-S4/LiteBIRD, and high-redshift proto-cluster Faraday tomography).
2. Proving global three-dimensional nonlinear turbulent-dynamo saturation and ordered large-scale field evolution at realistic astrophysical Reynolds and Lundquist numbers ($Re, S, R_m \gtrsim 10^{15}$) from arbitrary seed geometries remains analytically open.

What **is** proved rigorously here are six self-contained analytical theorems (Theorems 1–6) plus seven verbatim primary-source audit findings (`F1`–`F7`) across six papers that pin down the admissible seed-field phase space, reconcile recent 2025–2026 observational claims against MHD decay laws, establish exact amplification and helicity-quenching thresholds, prove new conservative helicity-budget caps distinguishing which specific epoch/system pairs fall below unity (**Theorem 6(b)**), and correct genuine mathematical, scaling, and numerical errors in the published literature.

### Novelty vs. Established Literature (Honest Attribution)

To make explicit what is **new** relative to the established literature versus what cites, extends, certifies, or audits prior work:

| Component | Status relative to literature | How it advances PC-83 |
| --- | --- | --- |
| **Theorem 6 (a)** — Non-helical Gaussian Hosking integral $I_H = 2\pi^2\int_0^\infty E_M(k)^2 k^{-4}\,dk$ | **Known:** already given by Zhou, Sharma & Brandenburg (2022, `arXiv:2206.07513`), Eq. (31) at $k=0$ (with closed-form constants in Eqs. (35)–(36) for piecewise $k^4/k^{-5/3}$ and $k^4/k^{-2}$ spectra, verified here as $2560\pi^2/323$ and $65536\pi^2/13125$ in our $\langle B^2\rangle$ convention). **New extension only:** helical $+k^2 H_M(k)^2$ term with sharp factor-2 realizability envelope, closed-form sharp/Gaussian Batchelor constants ($c_H^{\rm sharp} = 2048\pi^2/625$, $c_H^{\rm gauss} = 81\sqrt{2}\pi^4/512$, general $n > -1/2$ IR pole), and mapping `arXiv:2503.09599` `tab:brec` to Gaussian $I_H = 2.49\times 10^{-57}$ to $2.36\times 10^{-49}\,\mathrm{G^4\,Mpc^5}$. | Removes cutoff/convention ambiguity specifically for the Batchelor spectrum used in recombination PMF studies and bounds the Gaussian helicity variance of `arXiv:2503.09599` seeds (subject to non-Gaussian enhancement $C_M^2$). |
| **Theorem 6 (b)** — Exact differential-form Lagrangian helicity-budget bounds unifying $\mathcal{M}_1 = B_0\lambda_B^{1/2}$ and $\mathcal{M}_H = B_0\lambda_B^{5/4}$ via gas compression $\Delta_{\rm gas} = n_e(z)/n_{e,0}$ | **New** closed-form pullback inequality and quantitative epoch-by-system benchmark table across MW, `CARLA J1510+5958`, and Coma | Sharpens **which causal epochs and seed scales** can supply $f_{H,\rm ord} = 1$ net-helical flux conservatively: **excludes** only pairs with $f_{H,\rm ord}^{\max} < 1$ (EWPT for MW warm ISM `0.200`, `CARLA` `0.0157`, Coma `5.0e-5`–`2.2e-4`, and MW dense at bubble scale `0.010`; QCD for Coma `0.083`–`0.36`, and BBN-capped QCD marginally for `CARLA` `0.992`; BBN `1 MeV` only marginally for Coma `1 Mpc` at `0.513`; and `arXiv:2503.09599` `10 pG, 1 kpc` seeds for all five benchmarks). **Leaves allowed** QCD and BBN causal seeds for MW (`63.2`/`12.6` BBN-capped QCD; `1659`/`332` QCD eq.; `10263`/`2053` BBN) and `CARLA` at QCD/BBN equipartition (`26.0`/`161`). |
| **Theorem 6 (c)** — Two-stage partially helical decay: $\max$ of helical & non-helical laws with switch-over time | **Known:** already established by Brandenburg & Banerjee (2024, `arXiv:2406.11798`), Eqs. (19)–(23) (exponent $1/(p-q) = 3/2$ for Hosking ideal; Eq. (25) resistivity/non-Gaussianity factor $C_M \sim 20\text{--}50$). **New extension only:** general $(p, q, \gamma)$ Lundquist-scaling parameterization ($\gamma \neq 0$, e.g. Sweet–Parker $t_c/t_* = \epsilon_{H*}^{-17/12}$, $\alpha_{\mathcal{M}} = 6/17$, plus Saffman/Batchelor) recast in terms of $\mathcal{M} = B\lambda_B^{1/2}$ and evaluated on entropy-conserving EWPT/QCD-to-recombination $R_t$. | Quantifies Stage-1 survival (`EWPT` non-helical clears $\mathcal{M}_{\rm void}$ by `250x` under Hosking ideal; Stage-2 switchover at $\epsilon_{H,\rm crit} = 8.98\times 10^{-9}$) and compares the void floor directly against the galactic/cluster helicity thresholds in 6(b). |
| **Theorem 3 (b)** — Exact unbiased two-aperture estimator $\hat{S}$ and annular variance identity (refuting `arXiv:2506.22285` App. A) | **New** exact algebraic correction and variance identity | Removes the `815/323 = 2.5232x` underestimation bias in extreme-blazar void cascade lower-bound photometry. |
| **Theorems 1, 2, 3 (a, c), 4, 5 & Findings `F1`–`F7`** | **Certification / synthesis / primary-source audit** of established realizability, causality, MHD decay, blazar IC timing, Biermann/Harrison, dynamo/quenching, and 2002–2026 papers | Fixes concrete mathematical/numerical slips in 6 papers and supplies 80-dps certified benchmarks used inside Theorem 6. (Revision 1 fixed the factor-of-2 $H_M$ normalization in Theorem 1 and the $\varepsilon^{ijk}\mathcal{C}_{j,k}$ index-order sign in Theorem 4.3.) |

---

## 1. Theorem 1 — Spectral Realizability, Analytic Causality Floor, and Smoothing-Scale Conversion

Let $\mathbf{B}(\mathbf{x})$ be a statistically homogeneous, isotropic, real, divergence-free random magnetic field with Fourier two-point correlator
$$\langle B_i^*(\mathbf{k}) B_j(\mathbf{k}') \rangle = (2\pi)^3 \delta^3(\mathbf{k}-\mathbf{k}') \left[ P_{ij}(\hat{\mathbf{k}}) P_B(k) + i \epsilon_{ijl} \hat{k}_l P_H(k) \right],$$
where $P_{ij}(\hat{\mathbf{k}}) = \delta_{ij} - \hat{k}_i \hat{k}_j$ and $P_B(k), P_H(k) \in \mathbb{R}$.

### Statement

1. **Exact Realizability Spectrum.** The Hermitian spectral tensor $M_{ij}(\mathbf{k}) = P_{ij}(\hat{\mathbf{k}}) P_B(k) + i \epsilon_{ijl} \hat{k}_l P_H(k)$ has exact eigenvalues $\{0,\; P_B(k) - P_H(k),\; P_B(k) + P_H(k)\}$. Positive semidefiniteness holds if and only if
   $$P_B(k) \ge 0, \qquad |P_H(k)| \le P_B(k).$$
   In terms of the energy and helicity spectra $E_M(k) = k^2 P_B(k)/\pi^2$ and $H_M(k) = k P_H(k)/\pi^2$ satisfying $\langle B^2 \rangle = \int_0^\infty E_M(k)\,dk$ and $\langle \mathbf{A}\cdot\mathbf{B} \rangle = \int_0^\infty H_M(k)\,dk$ (in Coulomb gauge $\mathbf{A}(\mathbf{k}) = i\mathbf{k}\times\mathbf{B}(\mathbf{k})/k^2$, so $\langle A_a^*(\mathbf{k}) B_a(\mathbf{k}')\rangle = (2\pi)^3\delta^3(\mathbf{k}-\mathbf{k}')\,\frac{2P_H(k)}{k}$), this yields the sharp realizability inequality
   $$|H_M(k)| \le \frac{1}{k} E_M(k) = \frac{2}{k}\!\left(\frac{E_M(k)}{2}\right), \qquad |\mathcal{H}_M| \le \lambda_B \langle B^2 \rangle = 2\lambda_B \mathcal{E}_M, \qquad \lambda_B \equiv \frac{\int_0^\infty k^{-1} E_M(k)\,dk}{\int_0^\infty E_M(k)\,dk},$$
   where $\mathcal{E}_M = \frac{1}{2}\langle B^2 \rangle$. *(Revision-1 fix: v0 wrote $H_M = 2k P_H/\pi^2$ and $|\mathcal{H}_M|\le 2\lambda_B\langle B^2\rangle$, off by a factor of $2$ from $\langle \mathbf{A}\cdot\mathbf{B}\rangle$; SymPy now verifies $\mathrm{Tr}(R^*\!M) = +2P_H/k$ explicitly.)*
2. **Analytic Causality Floor.** If $C_{ij}(\mathbf{r}) = \langle B_i(\mathbf{x}) B_j(\mathbf{x}+\mathbf{r}) \rangle$ has compact support $|\mathbf{r}| \le r_H$ (post-inflationary causal generation), then $\hat{C}_{ij}(\mathbf{k})$ is entire analytic in $\mathbf{k}$. Solenoidality $k_i \hat{C}_{ij}(\mathbf{k}) = 0$ combined with analyticity at $\mathbf{k} = 0$ forces the symmetric part to take the form $f(k^2)(k^2 \delta_{ij} - k_i k_j)$, giving $P_B(k) = c_0 k^2 + O(k^4)$ ($n_B \ge 2$, $E_M(k) \propto k^4$, the **Batchelor** spectrum). Although the antisymmetric term $i g(k^2)\epsilon_{ijl} k_l$ is individually analytic and transverse at $O(k^1)$, the realizability inequality $|P_H(k)| \le P_B(k)$ forces its linear coefficient $g_1 = 0$ because $\lim_{k\to 0^+} (|g_1| k)/(|c_0| k^2) = +\infty$ for $g_1 \neq 0$. Thus $P_H(k) = O(k^3)$ ($n_H \ge 3$, $H_M(k) \propto k^4$).
3. **Exact Gaussian-Window Normalization and $B_\lambda / b_{\rm rms}$ Conversion.** For $P_B(k) = A k^n$ smoothed with a Gaussian kernel $W(k\lambda) = e^{-k^2 \lambda^2 / 2}$:
   $$A = \frac{2\pi^2 \lambda^{n+3} B_\lambda^2}{\Gamma\!\left(\frac{n+3}{2}\right)}, \qquad \frac{B_{\lambda_2}}{B_{\lambda_1}} = \left(\frac{\lambda_1}{\lambda_2}\right)^{(n+3)/2}.$$
   For a sharp UV cutoff $k \le k_D$, the ratio to the total rms field $b_{\rm rms} = \left[\pi^{-2}\int_0^{k_D} A k^{n+2}\,dk\right]^{1/2}$ is
   $$\frac{B_\lambda}{b_{\rm rms}} = \left[\frac{n+3}{2}\,\Gamma\!\left(\frac{n+3}{2}\right)\right]^{1/2} (\lambda k_D)^{-(n+3)/2} \left[1 - \frac{\Gamma\!\left(\frac{n+3}{2}, \lambda^2 k_D^2\right)}{\Gamma\!\left(\frac{n+3}{2}\right)}\right]^{1/2}.$$
   For the Batchelor spectrum ($n = 2$), the sharp-cutoff prefactor is $C_{\rm Batch} = \sqrt{\frac{15\sqrt{\pi}}{8}}$, whereas a Gaussian UV cutoff $e^{-k^2/k_G^2}$ gives $B_\lambda / b_{\rm rms} = (1 + \lambda^2 k_G^2)^{-5/4}$ (prefactor $1$). When the coherence scale tracks the Alfvén scale ($k_D^{-1} \propto b_{\rm pmf}$), $B_{1\,\mathrm{Mpc}} \propto b_{\rm pmf}^{7/2}$, so doubling $b_{\rm pmf}$ multiplies $B_{1\,\mathrm{Mpc}}$ by $2^{7/2} = 8\sqrt{2}$.

### Proof Outline and Verification

By $\mathrm{SO}(3)$ invariance, orient $\hat{\mathbf{k}} = (0,0,1)$. In the orthonormal helicity basis $\mathbf{e}_\pm = \frac{1}{\sqrt{2}}(1, \mp i, 0)^T$, $\mathbf{e}_0 = (0,0,1)^T$, direct multiplication yields $M \mathbf{e}_\pm = (P_B \pm P_H)\mathbf{e}_\pm$ and $M \mathbf{e}_0 = 0$. The Gaussian integral follows from substituting $u = k^2 \lambda^2$. All symbolic identities, transversality checks, limit proofs, and 80-dps `arb` inversions of Table `tab:brec` of `arXiv:2503.09599` are verified deterministically in `scripts/prove_theorem_1.py` (`data/theorem_1_results.json`).

---

## 2. Theorem 2 — Unified MHD Decay Phase Law, $\Lambda$CDM Damping, Photon-Drag Crossover, and BBN Bounds

### Statement

1. **Universal $(p, q, \gamma)$ Self-Similar Decay Law.** Consider freely decaying, magnetically dominated MHD turbulence in conformal/rescaled coordinates with conserved integral invariant $I = B^p \lambda_B^q = \mathrm{const}$ ($p, q > 0$) and decay timescale $\tau \propto S^\gamma \lambda_B / v_A$ ($v_A \propto B$, Lundquist number $S \propto B \lambda_B$). Setting $\frac{d(B^2)}{dt} = -\frac{B^2}{\tau}$ with $\tau \sim t$ gives the unique self-similar solution $\lambda_B \propto t^{\alpha_\lambda}$, $B \propto t^{-\alpha_B}$, $E_M \propto t^{-\alpha_{E_M}}$, with
   $$\alpha_\lambda = \frac{p}{p(1+\gamma) + q(1-\gamma)}, \qquad \alpha_B = \frac{q}{p}\alpha_\lambda, \qquad \alpha_{E_M} = 2\alpha_B, \qquad B(\lambda_B) \propto \lambda_B^{-q/p}.$$
   Special cases verified symbolically:
   - **Maximally helical ideal MHD** ($p=2, q=1, \gamma=0$): $\alpha_\lambda = 2/3$, $\alpha_B = 1/3$, $\alpha_{E_M} = 2/3$, trajectory $B \propto \lambda_B^{-1/2}$. **Blazar-Bound Invariance Corollary:** Because the short-correlation-length void gamma-ray bound scales as $B_{\min}(\lambda_B) \propto \lambda_B^{-1/2}$, a maximally helical ideal inverse cascade preserves the product $B \lambda_B^{1/2}$ identically, freezing its margin above the blazar bound.
   - **Non-helical Hosking integral, ideal/fast-reconnection MHD** ($p=4, q=5, \gamma=0$; `arXiv:2203.03573`): $\alpha_\lambda = 4/9$, $\alpha_B = 5/9$, $\alpha_{E_M} = 10/9$, trajectory $B \propto \lambda_B^{-5/4}$.
   - **Non-helical Hosking integral, Sweet–Parker reconnection** ($p=4, q=5, \gamma=1/2$): $\alpha_\lambda = 8/17$, $\alpha_B = 10/17$, $\alpha_{E_M} = 20/17$.
   - **Saffman ideal MHD** ($p=2, q=3, \gamma=0$): $\alpha_\lambda = 2/5$, $\alpha_B = 3/5$, $B \propto \lambda_B^{-3/2}$.
   - **Loitsyansky/Batchelor ideal MHD** ($p=2, q=5, \gamma=0$): $\alpha_\lambda = 2/7$, $\alpha_B = 5/7$, $B \propto \lambda_B^{-5/2}$.
   - **Hall-MHD Hosking cascade** ($\tau_{\rm Hall} \propto \lambda_B^2 / B$): $\alpha_\lambda = 4/13$, $\alpha_B = 5/13$, $\alpha_{E_M} = 10/13$.
2. **Exact $\Lambda$CDM Post-Recombination Logarithmic-Time Damping.** In matter domination (`arXiv:astro-ph/0410032`), $t_{\rm eddy}/t_H = \mathrm{const}$ under the rescaled time variable $d\tilde{t} = dt / a^{3/2}$. In flat $\Lambda$CDM with $H(a) = H_0 \sqrt{\Omega_m a^{-3} + \Omega_\Lambda}$ and $c = \Omega_\Lambda / \Omega_m$, $\tilde{t}(a)$ has the exact closed-form antiderivative
   $$H_0 \sqrt{\Omega_m}\,\tilde{t}(a) = -\frac{2}{3}\,\mathrm{arsinh}\!\left(\frac{1}{\sqrt{c a^3}}\right) + \mathrm{const}.$$
   Evaluating from $z_{\rm rec} = 1090$ to $z=10$ and $z=0$ quantifies $B(z=0)/B(z=10)$ directly for every decay family (Section 7 compares against the $\approx 17\%$ damping quoted in `arXiv:2503.09599`).
3. **Photon-Drag Dissipation Redshift Crossover.** Solving $v_A^2 / L_{\rm phys}^2 = \alpha H$ with $v_A^2 \propto B_0^2 (1+z)$, $L_{\rm phys} = L_0/(1+z)$, and $\alpha \propto (1+z)^4$ yields
   $$1 + z_{\rm diss} \propto \left(\frac{B_0}{L_0}\right)^{2/3} \;\text{(RD, }H \propto (1+z)^2\text{)}, \qquad 1 + z_{\rm diss} \propto \left(\frac{B_0}{L_0}\right)^{4/5} \;\text{(MD, }H \propto (1+z)^{3/2}\text{)}.$$
   For a spectrum $B_0(L) \propto L^{-(n_B+3)/2}$, halving $L$ shifts $z_{\rm diss}$ by $2^{7/3}$ (Batchelor RD) or $2^{14/5}$ (Batchelor MD), and $2^{2/3}$ (scale-invariant RD) or $2^{4/5}$ (scale-invariant MD).
4. **Exact BBN $\Delta N_{\rm eff}$ Bound.** From $g_{*S}(T_{\rm BBN}) = 43/4$ and $g_{*S}(T_0) = 43/11$ ($g_{*S,\mathrm{BBN}}/g_{*S,0} = 11/4$), entropy conservation gives
   $$\Delta N_{\rm eff} = \frac{8}{7}\left(\frac{11}{4}\right)^{4/3}\frac{u_{B,0}}{u_{\gamma,0}}, \qquad B_{0,\max}(\Delta N_{\rm eff}) = \sqrt{8\pi u_{\gamma,0}}\left[\frac{7}{8}\left(\frac{4}{11}\right)^{4/3}\Delta N_{\rm eff}\right]^{1/2}.$$

Verified in `scripts/prove_theorem_2.py` (`data/theorem_2_results.json`).

---

## 3. Theorem 3 — Blazar Pair-Cascade Deflection, Time Delay, Chernoff Bound, and Exact Two-Aperture Photometry Theorem

### Statement

1. **Redshift-Independent Lorentz Factor and Cascade Scaling Laws.** For inverse-Compton upscattering of blackbody CMB photons ($\langle \epsilon_{\rm CMB}(z) \rangle = \frac{\pi^4}{30\zeta(3)} k_B T_0 (1+z)$) to observed photon energy $E_{\gamma,\mathrm{obs}} = \frac{4}{3}\gamma_e^2 \langle \epsilon_{\rm CMB}(z)\rangle / (1+z)$, the factor $(1+z)$ cancels identically: $\gamma_e = \sqrt{3 E_{\gamma,\mathrm{obs}}/(4\langle\epsilon_0\rangle)} \propto E_{\gamma,\mathrm{obs}}^{1/2} (1+z)^0$. Consequently $l_e \propto (1+z)^{-4} E_{\gamma,\mathrm{obs}}^{-1/2}$, and for a flux-conserved comoving field $B(z) = B_0(1+z)^2$ ($R_L \propto E_{\gamma,\mathrm{obs}}^{1/2} B_0^{-1} (1+z)^{-2}$):
   - **Coherent regime** ($\lambda_B \gg l_e$): $\delta = l_e/R_L \propto B_0 (1+z)^{-2} E_{\gamma,\mathrm{obs}}^{-1}$, and $T_{d,\mathrm{obs}} = (1+z)\frac{l_e}{2c}\delta^2 \propto B_0^2 (1+z)^{-7} E_{\gamma,\mathrm{obs}}^{-5/2}$. (At fixed $E_e$, $\delta \propto B_0 E_e^{-2}$.)
   - **Diffusive regime** ($\lambda_B \ll l_e$): $\delta = \sqrt{l_e \lambda_B}/R_L \propto B_0 \lambda_B^{1/2} E_{\gamma,\mathrm{obs}}^{-3/4}$ (physical $\lambda_B$), and $T_{d,\mathrm{obs}} \propto B_0^2 \lambda_B (1+z)^{-3} E_{\gamma,\mathrm{obs}}^{-2}$ (or $(1+z)^{-4} \lambda_{B,0}$ for comoving $\lambda_{B,0}$). At fixed $E_e$, $\delta \propto B_0 \lambda_B^{1/2} E_e^{-3/2}$.
   - For fixed physical $B(z)=B_0$, the coherent time delay scales as $(1+z)^{-11}$ and the diffusive delay as $(1+z)^{-7}$.
2. **Exact Two-Aperture Photometry Unbiased Estimator and Annular Variance.** Given aperture counts $Y_1 = p_1 S + \pi r_1^2 b$ and $Y_2 = p_2 S + \pi r_2^2 b$ ($r_2 > r_1$, containment fractions $p_2 > p_1$, with $r_2^2 p_1 \neq r_1^2 p_2$), the unique unbiased estimator of the source signal $S$ is
   $$\hat{S} = \frac{r_2^2 Y_1 - r_1^2 Y_2}{r_2^2 p_1 - r_1^2 p_2},$$
   with exact variance (writing $Y_2 = Y_1 + A$ in terms of independent inner-circle and annular counts $Y_1, A$)
   $$\mathrm{Var}(\hat{S}) = \frac{(r_2^2 - r_1^2)^2 \mathrm{Var}(Y_1) + r_1^4 \mathrm{Var}(A)}{(r_2^2 p_1 - r_1^2 p_2)^2}.$$
   If one replaces the denominator by $r_2^2 - r_1^2$ while setting $p_i = r_i$ (as printed in `arXiv:2506.22285`, Appendix A), the estimator carries the exact multiplicative bias
   $$\frac{\hat{S}_{\rm printed}}{S} = \frac{r_1 r_2}{r_1 + r_2} = \frac{0.68 \times 0.95}{0.68 + 0.95} = \frac{323}{815},$$
   underestimating $S$ by an exact factor of $815/323 \approx 2.5232$. Moreover, for a 2D Gaussian PSF, $r_{95}/r_{68} = \sqrt{\ln 20 / \ln(25/8)} \approx 1.6215$, distinct from $0.95/0.68 \approx 1.3971$.
3. **One-Sided Chernoff Threshold.** Under $H_0: B = 0$ with boundary constraint $B \ge 0$, the 95% CL critical value of $\Delta \chi^2 = \chi^2_0 - \chi^2_\infty$ is $[\Phi^{-1}(0.95)]^2 = 2.7055434540954\ldots$ (matching the `2.71` threshold used in `arXiv:2506.22285`).

Verified in `scripts/prove_theorem_3.py` (`data/theorem_3_results.json`).

---

## 4. Theorem 4 — Biermann Battery, Harrison Generalized Vorticity, and Second-Order Thomson-Scattering Curl Identity

### Statement

1. **Two-Fluid Biermann Battery and Barotropic Zero-Flux Corollary.** Retaining both electron and proton inertia for quasi-neutral plasma ($n_e = n_p$), balancing pressure gradients against the electric field gives $\mathbf{E}_{\rm Bier} = -\frac{m_p}{m_p+m_e}\frac{\nabla p_e}{e n_e} + \frac{m_e}{m_p+m_e}\frac{\nabla p_p}{e n_p}$. For cold ions and $p_e = n_e k_B T_e$, Faraday's law yields (up to the $m_e/(m_p+m_e) \approx 5.446\times 10^{-4}$ inertia correction)
   $$\partial_t \mathbf{B} = \nabla\times(\mathbf{v}_e\times\mathbf{B} - \eta\nabla\times\mathbf{B}) - \frac{c k_B}{e}\frac{\nabla n_e}{n_e}\times\nabla T_e = \nabla\times(\mathbf{v}_e\times\mathbf{B} - \eta\nabla\times\mathbf{B}) + \frac{c k_B}{e}\frac{\nabla T_e\times\nabla n_e}{n_e}.$$
   If $p_e = f(n_e)$ is barotropic, $\nabla\times(\nabla p_e / n_e) = 0$ identically, so zero magnetic flux is generated. Over duration $\tau$ with temperature jump $\Delta T_e$ and density/temperature gradient lengths $L_n, L_T$, $|\mathbf{B}_{\rm Bier}| \le \frac{c k_B \Delta T_e \tau}{e L_n L_T}$.
2. **Harrison Generalized-Vorticity Conservation.** In the radiation era, Thomson drag pins electrons to the photon fluid while ions spin down more slowly, conserving the generalized vorticity $\boldsymbol{\omega}_i + \frac{e}{m_p c}\mathbf{B}$ modulo drag/viscosity/baroclinic terms. Thus $B_{\rm Harr} \simeq -(m_p c / e)\,\omega_b$, where $m_p c / e$ is certified to 80 dps in CGS units ($\mathrm{G\cdot s}$).
3. **Exact Second-Order Thomson-Scattering Contraction Identity.** Given $\mathcal{C}_j = -K \rho_\gamma V_j$ with $K = 4\sigma_T/(3e)$ and $V_j = u_{ej} - u_{\gamma j} + \frac{1}{8} u_e^l \Pi_{jl}$ (`arXiv:2606.16680`, Eq. (80) `eq:Ohm_final`), the exact spatial derivative is $\mathcal{C}_{j,k} = -K\left(\rho_{\gamma,k} V_j + \rho_\gamma V_{j,k}\right)$. Because $(\nabla\times\mathbf{A})^i = \varepsilon^{ijk} A_{k,j} = -\varepsilon^{ijk} A_{j,k}$, contracting with $\varepsilon^{ijk}$ gives
   $$\varepsilon^{ijk}\mathcal{C}_{j,k} = -(\nabla\times\boldsymbol{\mathcal{C}})^i = -K\,\varepsilon^{ijk}\!\left(\rho_{\gamma,k} V_j + \rho_\gamma V_{j,k}\right) = +K\left[\nabla\rho_\gamma\times\mathbf{V} + \rho_\gamma(\nabla\times\mathbf{V})\right]^i.$$
   *(Revision-1 fix: v0 erroneously printed $-K[\nabla\rho_\gamma\times\mathbf{V} + \rho_\gamma(\nabla\times\mathbf{V})]^i = +(\nabla\times\boldsymbol{\mathcal{C}})^i$ and tested `curl C` rather than $\varepsilon^{ijk}\mathcal{C}_{j,k}$. In index form, the corrected identity carries $-K\varepsilon^{ijk}(\rho_{\gamma,k} V_j + \rho_\gamma V_{j,k})$, which is the exact negative of the index form $+K\varepsilon^{ijk}(\rho_{\gamma,k} V_j + \rho_\gamma V_{j,k})$ printed on the right-hand side of Eq. (93) `eq:C2_full` in `arXiv:2606.16680` once its index collision `l -> j` is repaired; this confirms audit finding `F4`.)*

Verified symbolically and numerically in `scripts/prove_theorem_4.py` (`data/theorem_4_results.json`).

---

## 5. Theorem 5 — Galactic and Cluster Amplification Thresholds, Memory Erasure, $\alpha\Omega$ Dynamo Eigenvalue, and Helicity Quenching

### Statement

1. **Flux-Freezing Collapse.** Isotropic homologous collapse ($\rho_f/\rho_i = \Delta$) amplifies $B_f = B_i \Delta^{2/3}$; 1D disk collapse at fixed surface density amplifies $B_\parallel = B_{i,\parallel}\Delta$ while leaving $B_\perp$ invariant. Even for a $5\text{--}10\,\mathrm{pG}$ primordial seed (`arXiv:2503.09599`), pure isotropic collapse yields $50\text{--}100\,\mathrm{nG}$ in galaxies ($\Delta = 10^6$) and $0.17\text{--}1.0\,\mathrm{nG}$ in clusters ($\Delta = 200\text{--}10^3$), falling short of observed $\mu\mathrm{G}$ fields by $10^1\text{--}10^4\times$ without dynamo amplification.
2. **Kazantsev Small-Scale Dynamo (SSD) Critical Seed and Memory Erasure.** For kinematic growth $B^2(t) = B_0^2 \exp(t/\tau_d)$ with $\tau_d = (L/v) Re^{-1/2} / c_d$, saturation at $B_{\rm sat} = \sqrt{4\pi f_{\rm sat} \rho v^2}$ within time $t_{\rm avail}$ requires
   $$B_0 \ge B_{\rm crit} = B_{\rm sat} \exp\!\left[-c_d \frac{t_{\rm avail} v}{2L} Re^{1/2}\right].$$
   For all $B_0 > B_{\rm crit}$, $\partial B_{\rm sat}/\partial B_0 = 0$: saturated amplitude erases seed memory. High-redshift proto-clusters such as `CARLA J1510+5958` ($z = 1.72$, $B \ge 0.4\,\mu\mathrm{G}$; `arXiv:2606.12522`) compress $t_{\rm avail}$ to $\approx 3.74\,\mathrm{Gyr}$, providing a sharp lower bound on $Re$ as a function of $B_0$.
3. **Local Parker/RSS Mean-Field $\alpha\Omega$ Dynamo Eigenvalue.** For the lowest symmetric mode $k_z = \pi/(2h)$ of $(\gamma + \eta_t k_z^2)^2 = -i k_z \alpha_0 S$, the growth rate in terms of dynamo number $D = |\alpha_0 S h^3/\eta_t^2|$ is
   $$\gamma = \frac{\eta_t}{h^2}\left(\sqrt{\frac{\pi D}{4}} - \frac{\pi^2}{4}\right),$$
   yielding the exact marginal threshold $D_{\rm crit} = \pi^3 / 4 \approx 7.7516$ (compare $D_{\rm crit} \sim 6$ for the full slab boundary-value problem in `arXiv:1903.03744`).
4. **Catastrophic Magnetic-Helicity Quenching and Flux Escape.** From steady-state magnetic helicity balance $\boldsymbol{\mathcal{E}}\cdot\overline{\mathbf{B}} = -\eta\langle\mathbf{j}\cdot\mathbf{b}\rangle - \frac{1}{2}\nabla\cdot\mathbf{F}_H$, with $|\langle\mathbf{j}\cdot\mathbf{b}\rangle| \le k_m B_{\rm eq}^2$ and $\eta = \eta_t / R_m$, the large-scale field satisfies
   $$\frac{\overline{B}^2}{B_{\rm eq}^2} \le \frac{k_m}{k_{\rm bar} R_m} + \frac{|\nabla\cdot\mathbf{F}_H|}{2\eta_t k_{\rm bar} B_{\rm eq}^2}.$$
   In a closed box ($\mathbf{F}_H = 0$), Milky Way parameters ($R_m \sim 10^{18}$) catastrophically cap $\overline{B}$ at the sub-pG scale; escaping catastrophic quenching requires an open-boundary helicity flux $\nabla\cdot\mathbf{F}_H \neq 0$.

Verified in `scripts/prove_theorem_5.py` (`data/theorem_5_results.json`).

---

## 6. Theorem 6 — Helical Gaussian Hosking Integral, Lagrangian Differential-Form Helicity-Budget Bounds (New), and $(p, q, \gamma)$ Two-Stage Decay Extension

**Theorem 6(b)** constitutes the submission's **primary new theoretical result** directly addressing both parts of PC-83 (*which seed fields supplied magnetic flux* and *whether conservative amplification can supply the observed net-helical ordered flux*). Parts 6(a) and 6(c) build explicitly on **Zhou, Sharma & Brandenburg (2022, `arXiv:2206.07513`)** and **Brandenburg & Banerjee (2024, `arXiv:2406.11798`)**, respectively; only the specific extensions noted below are claimed as new.

### Statement

1. **Gaussian Hosking Integral (known non-helical formula from `arXiv:2206.07513`, with helical and Batchelor extensions).** Let $\mathbf{B}(\mathbf{x})$ be a statistically homogeneous, isotropic, real, solenoidal **Gaussian** random magnetic field with Theorem 1's spectral tensor $M_{ij}(\mathbf{k}) = P_{ij}(\hat{\mathbf{k}}) P_B(k) + i\epsilon_{ijl}\hat{k}_l P_H(k)$ and Coulomb-gauge potential $\mathbf{A}(\mathbf{k}) = i\mathbf{k}\times\mathbf{B}(\mathbf{k})/k^2$. Evaluating the connected Wick contraction of the Hosking integral $I_H \equiv \int_{\mathbb{R}^3} d^3r\,\mathrm{Cov}(h(\mathbf{x}), h(\mathbf{x}+\mathbf{r}))$ ($h = \mathbf{A}\cdot\mathbf{B}$) yields
   $$I_H = \frac{2}{\pi^2}\int_0^\infty \left[P_B(k)^2 + P_H(k)^2\right] dk = 2\pi^2 \int_0^\infty \frac{E_M(k)^2 + k^2 H_M(k)^2}{k^4}\,dk.$$
   - *Comparison with `arXiv:2206.07513`:* The non-helical part ($P_H = H_M = 0$) reproduces **Eq. (31)** (`eqn:Sph_gaussian`) of Zhou, Sharma & Brandenburg (2022, `arXiv:2206.07513`) at $k = 0$, where $\mathrm{Sp}(h)/k^2 \to 4\int_0^\infty (E_M^{\rm ZSB})^2 k^{-4}\,dk$ and $I_H = 2\pi^2\lim_{k\to 0}\mathrm{Sp}(h)/k^2 = 8\pi^2\int_0^\infty (E_M^{\rm ZSB})^2 k^{-4}\,dk$ (matching our convention $E_M = 2 E_M^{\rm ZSB}$ since $\langle B^2\rangle = 2\mathcal{E}_M$). For piecewise $k^4/k^{-s}$ spectra, SymPy confirms ZSB22 **Eqs. (35)–(36)**: $s=5/3$ gives $\mathrm{Sp}(h)/k^2 = \frac{5120}{323}\mathcal{E}_M^2\xi_M^5$ ($c_H(\xi_M,\langle B^2\rangle) = \frac{2560\pi^2}{323} \approx 78.2235$) and $s=2$ gives $\frac{131072}{13125}\mathcal{E}_M^2\xi_M^5$ ($c_H(\xi_M,\langle B^2\rangle) = \frac{65536\pi^2}{13125} \approx 49.2811$). **This non-helical Gaussian integral is therefore established literature, not claimed as new.**
   - *Extensions beyond `arXiv:2206.07513`:* (i) Including $P_H(k)$ yields the exact $+k^2 H_M(k)^2$ term and, via Theorem 1's realizability bound $|P_H(k)| \le P_B(k)$, the sharp envelope $I_H^{(0)} \le I_H \le 2 I_H^{(0)}$ (maximal helicity **doubles** the variance per unit volume). (ii) For pure Batchelor causal spectra ($n_B = 2$, $E_M \propto k^4$), defining $c_H(\ell) \equiv I_H / (\langle B^2 \rangle^2 \ell^5)$ gives (with $\lambda_B = \int k^{-1} E_M\,dk / \int E_M\,dk$ and $L_{\rm int} = \frac{3\pi}{4}\lambda_B$):
     - Sharp UV cutoff ($k \le k_D$, $\lambda_B = \frac{5}{4k_D}$): $c_H^{\rm sharp}(\lambda_B) = \frac{2048\pi^2}{625} \approx 32.3407$, $c_H^{\rm sharp}(L_{\rm int}) = \frac{2097152}{151875\pi^3} \approx 0.44534$.
     - Gaussian UV cutoff ($e^{-k^2/k_G^2}$, $\lambda_B = \frac{4}{3\sqrt{\pi}k_G}$): $c_H^{\rm gauss}(\lambda_B) = \frac{81\sqrt{2}\pi^4}{512} \approx 21.7936$, $c_H^{\rm gauss}(L_{\rm int}) = \frac{2\sqrt{2}}{3\pi} \approx 0.30011$.
     - General $P_B = A k^n e^{-k^2/k_G^2}$: $c_H(n)$ converges for all $n > -\frac{1}{2}$ and exhibits an IR pole as $n \to -\frac{1}{2}^+$.
   - *Non-Gaussianity caveat:* Both `arXiv:2206.07513` (Sec. 3) and `arXiv:2406.11798` (Eq. (25), $I_H = C_M^2\xi_M^5 v_A^4$ with $C_M \sim 20\text{--}50$) emphasize that evolved, non-Gaussian MHD turbulence exhibits a substantially larger $I_H$ than the Gaussian value. Accordingly, all Hosking-channel caps below are labeled explicitly as **Gaussian $1\sigma$** estimates.

2. **Exact Differential-Form Lagrangian Helicity-Budget Theorem (New).** Let a Lagrangian plasma parcel of comoving ($z=0$) volume $V_{L,0}$ collapse by **any** smooth orientation-preserving ideal MHD map $\mathbf{x} = \boldsymbol{\Phi}(\mathbf{X})$ (isotropic, disk, filamentary, or triaxial; $\det J = \Delta_{\rm gas}^{-1}$) into a physical galactic or cluster region of volume $V_{\rm sys}$ at redshift $z$, where $\Delta_{\rm gas} = V_{L,0}/V_{\rm sys} = n_{e,\rm phys}(z)/n_{e,0}$. Because $A$ is a 1-form and $B = dA$ is a 2-form pulled back identically under ideal freezing ($A_i = (J^{-1})_{ai} A_{0a}$, $B_i = (\det J)^{-1} J_{ib} B_{0b}$), magnetic helicity satisfies $\int_{V_{\rm sys}} \mathbf{A}\cdot\mathbf{B}\,d^3x = \int_{V_{L,0}} \mathbf{A}_0\cdot\mathbf{B}_0\,d^3X$ identically. To supply a target ordered field of rms strength $\overline{B}$, effective wavenumber $k_{\rm ord}$, and net helical fraction $f_{H,\rm ord} \equiv |\mathcal{H}_{M,\rm ord}|/(V_{\rm sys}\overline{B}^2/k_{\rm ord}) \in (0, 1]$ **purely conservatively** (zero open-boundary helicity shedding $\mathbf{F}_H\cdot\mathbf{n}=0$, $R_m\to\infty$) from a primordial seed $(B_0, \lambda_B, \epsilon_{H0})$ ($\epsilon_{H0} = |\langle\mathbf{A}_0\cdot\mathbf{B}_0\rangle|/(\lambda_B B_0^2) \in [0, 1]$):
   - **Mean-helicity channel** (governed by $\mathcal{M}_1 \equiv B_0\lambda_B^{1/2}$):
     $$\mathcal{M}_1 = B_0\lambda_B^{1/2} \;\ge\; \overline{B}\sqrt{\frac{f_{H,\rm ord}}{\epsilon_{H0}\, k_{\rm ord}\, \Delta_{\rm gas}}}.$$
   - **Non-helical Gaussian Hosking fluctuation channel** ($\epsilon_{H0} = 0$, $V_{L,0} \gg \lambda_B^3$, $1\sigma$ RMS; governed by $\mathcal{M}_H \equiv B_0\lambda_B^{5/4}$):
     $$\mathcal{M}_H = B_0\lambda_B^{5/4} \;\ge\; \overline{B}\left(\frac{f_{H,\rm ord}^2\, V_{\rm sys}^2}{c_H\, k_{\rm ord}^2\, V_{L,0}}\right)^{1/4}.$$
   Equivalently, any seed with invariant $\mathcal{M}$ caps the un-shed net helical fraction at $f_{H,\rm ord} \le (\mathcal{M}/\mathcal{M}_{\rm req}(f_{H,\rm ord}=1))^2$. (Only epoch/system pairs with $f_{H,\rm ord}^{\max} < 1$ are excluded from supplying fully net-helical $f_{H,\rm ord} = 1$ flux conservatively.)

3. **Two-Stage $(p, q, \gamma)$ Partially Helical Decay Law (known $\max$/switch-over structure from `arXiv:2406.11798`, extended to general $(p, q, \gamma)$).** Brandenburg & Banerjee (2024, `arXiv:2406.11798`, Eqs. (19)–(23)) already establish that fractionally helical MHD decay approximately follows the **maximum** of the helical and non-helical decay laws with switch-over time $t_\ast = t_0[2\xi_M(t_0)\mathcal{E}_M(t_0)/(I_M\rho_0)]^{1/(p-q)}$ (giving $1/(p-q) = 3/2$ for Hosking ideal $p=10/9, q=4/9$, recovering Tevzadze et al. 2012's exponent $2$ for $p=1, q=1/2$). **That maximum/switch-over law is therefore established literature, not claimed as new.** Extending it algebraically to arbitrary conserved invariant $I = B^p \lambda_B^q$ ($q/p > 1/2$) and Lundquist-scaling timescale $\tau \propto S^\gamma \lambda_B / v_A$ gives the crossover
   $$\frac{\lambda_c}{\lambda_*} = \epsilon_{H*}^{-\frac{p}{2q-p}}, \qquad \frac{B_c}{B_*} = \epsilon_{H*}^{\frac{q}{2q-p}}, \qquad \frac{t_c}{t_*} = \epsilon_{H*}^{-\frac{p(1+\gamma)+q(1-\gamma)}{2q-p}},$$
   and, in terms of the blazar-bound figure of merit $\mathcal{M}(t) = B(t)\lambda_B(t)^{1/2}$ at finite conformal processing ratio $R_t = t_f/t_* \ge 1$,
   $$\frac{B(t_f)\lambda_B(t_f)^{1/2}}{B_*\lambda_*^{1/2}} = \max\!\left\{\epsilon_{H*}^{1/2},\; R_t^{-\alpha_{\mathcal{M}}}\right\}, \qquad \alpha_{\mathcal{M}} \equiv \alpha_B - \frac{\alpha_\lambda}{2} = \frac{2q-p}{2[p(1+\gamma)+q(1-\gamma)]}.$$
   Special cases: Hosking ideal ($-2/3, 5/6, -3/2$; $\alpha_{\mathcal{M}} = 1/3$, recovering `arXiv:2406.11798` Eq. (23)), Hosking Sweet–Parker ($-2/3, 5/6, -17/12$; $\alpha_{\mathcal{M}} = 6/17$), Saffman ($-1/2, 3/4, -5/4$; $\alpha_{\mathcal{M}} = 2/5$), and Loitsyansky/Batchelor ($-1/4, 5/8, -7/8$; $\alpha_{\mathcal{M}} = 4/7$).

### Quantitative Implications for PC-83 (`data/theorem_6_results.json`)

Using $\omega_b = 0.0224, h = 0.67, Y_p = 0.245$ ($n_{e,0} = 2.2074\times 10^{-7}\,\mathrm{cm}^{-3}$), exact cosmological horizon/equipartition ceilings are:
- **EWPT** ($T_* = 100\,\mathrm{GeV}, g_* = 106.75$, $r_{H,0} = 5.836\times 10^{-10}\,\mathrm{Mpc}$, $B_0^{\rm eq} = 2.610\,\mu\mathrm{G}$): $\mathcal{M}_{1,\max}^{\rm EWPT} = 6.304\times 10^{-11}\,\mathrm{G\cdot Mpc^{1/2}}$ (bubble scale $10^{-2} r_{H,0}$: $6.304\times 10^{-12}$; BBN-capped $0.690\,\mu\mathrm{G}$: $1.668\times 10^{-11}$).
- **QCD** ($T_* = 150\,\mathrm{MeV}, g_* = 17.25$, $r_{H,0} = 5.272\times 10^{-7}\,\mathrm{Mpc}$, $B_0^{\rm eq} = 3.536\,\mu\mathrm{G}$): $\mathcal{M}_{1,\max}^{\rm QCD,eq} = 2.567\times 10^{-9}\,\mathrm{G\cdot Mpc^{1/2}}$; **BBN-capped** ($B_0 = 0.690\,\mu\mathrm{G}$ at $r_{H,0}(150\,\mathrm{MeV})$): $\mathcal{M}_{1,\max}^{\rm QCD,BBN} = 5.012\times 10^{-10}\,\mathrm{G\cdot Mpc^{1/2}}$.
- **BBN** ($T_* = 1\,\mathrm{MeV}, g_* = 10.75$, $r_{H,0} = 8.556\times 10^{-5}\,\mathrm{Mpc}$, $\Delta N_{\rm eff} = 0.2 \implies B_0 = 0.690\,\mu\mathrm{G}$): $\mathcal{M}_{1,\max}^{\rm BBN} = 6.386\times 10^{-9}\,\mathrm{G\cdot Mpc^{1/2}}$, $\mathcal{M}_{H,\max}^{\rm BBN} = 5.681\times 10^{-12}\,\mathrm{G\cdot Mpc^{5/4}}$ (Gaussian).
- **JPA25 recombination window** ($10\,\mathrm{pG}, 1\,\mathrm{kpc}$): $\mathcal{M}_1 = 3.162\times 10^{-13}\,\mathrm{G\cdot Mpc^{1/2}}$, $\mathcal{M}_H = 1.778\times 10^{-15}\,\mathrm{G\cdot Mpc^{5/4}}$. (Gaussian sharp-cutoff inversion of `tab:brec` gives $I_H = 2.49\times 10^{-57}$ to $2.36\times 10^{-49}\,\mathrm{G^4\,Mpc^5}$.)

| System ($\Delta_{\rm gas}$, $\overline{B}$, $k_{\rm ord}^{-1}$) | $\mathcal{M}_{1,\rm req}$ ($\mathrm{G\,Mpc^{1/2}}$) | $f_{H,\rm ord}^{\max}$ (EWPT eq / bubble) | $f_{H,\rm ord}^{\max}$ (QCD eq / BBN-cap) | $f_{H,\rm ord}^{\max}$ (BBN $1\,\mathrm{MeV}$ causal) | $f_{H,\rm ord}^{\max}$ (JPA25 $10\,\mathrm{pG}$ hel / Gauss Hosk $1\sigma$) | $B_0^{\rm req}$ ($1\,\mathrm{Mpc}$ hel, nG) |
| --- | --- | --- | --- | --- | --- | --- |
| MW dense disk ($2.27\times 10^6$, $3\,\mu\mathrm{G}$, $1\,\mathrm{kpc}$) | `6.303e-11` | `1.000` / **`0.0100`** | `1659` / `63.2` | `10263` | **`2.52e-5`** / **`3.58e-9`** | `0.0630` |
| MW warm ISM ($4.53\times 10^5$, $3\,\mu\mathrm{G}$, $1\,\mathrm{kpc}$) | `1.409e-10` | **`0.200`** / **`2.00e-3`** | `332` / `12.6` | `2053` | **`5.03e-6`** / **`1.60e-9`** | `0.1409` |
| `CARLA J1510+5958` ($3.16\times 10^4$, $0.4\,\mu\mathrm{G}$, $50\,\mathrm{kpc}$) | `5.032e-10` | **`0.0157`** / **`1.57e-4`** | `26.0` / **`0.992`** | `161` | **`3.95e-7`** / **`2.79e-12`** | `0.5032` |
| Coma core $300\,\mathrm{kpc}$ ($1.36\times 10^4$, $5\,\mu\mathrm{G}$, $10\,\mathrm{kpc}$) | `4.289e-9` | **`2.16e-4`** / **`2.16e-6`** | **`0.358`** / **`0.0137`** | `2.22` | **`5.44e-9`** / **`2.49e-14`** | `4.289` |
| Coma bulk $1\,\mathrm{Mpc}$ ($2.27\times 10^3$, $3\,\mu\mathrm{G}$, $20\,\mathrm{kpc}$) | `8.914e-9` | **`5.00e-5`** / **`5.00e-7`** | **`0.0829`** / **`0.00316`** | **`0.513`** | **`1.26e-9`** / **`2.32e-15`** | `8.914` |

*(Bold entries mark epoch/system pairs with $f_{H,\rm ord}^{\max} < 1$.)*

**Direct advance on PC-83 (corrected in revision 2 to match the table strictly):**
1. **Causal primordial seeds are NOT ruled out overall** for the Milky Way or `CARLA J1510+5958`, and it is **false** that only Mpc-scale inflationary helical seeds can supply fully helical flux. Specifically:
   - **Milky Way (dense disk & warm ISM):** **Allowed** for QCD equipartition (`1659`, `332`), BBN-capped QCD (`63.2`, `12.6`), and BBN $1\,\mathrm{MeV}$ causal seeds (`10263`, `2053`); dense disk is also borderline at EWPT equipartition (`1.000`). Only **EWPT bubble-scale** (`0.0100`, `2.00e-3`), **EWPT equipartition for warm ISM** (`0.200`), and **`arXiv:2503.09599` `10 pG, 1 kpc` seeds** (`2.52e-5`/`5.03e-6` helical; `3.58e-9`/`1.60e-9` Gaussian $1\sigma$ Hosking) fall below unity.
   - **`CARLA J1510+5958` ($z=1.72$):** **Allowed** for QCD equipartition (`26.0`) and BBN $1\,\mathrm{MeV}$ causal seeds (`161`), borderline at BBN-capped QCD (`0.992`), and **excluded** ($< 1$) only for EWPT equipartition (`0.0157`), EWPT bubble scale (`1.57e-4`), and `10 pG, 1 kpc` seeds (`3.95e-7` helical; `2.79e-12` Gaussian $1\sigma$ Hosking).
   - **Coma-like clusters (core $300\,\mathrm{kpc}$ & bulk $1\,\mathrm{Mpc}$):** **Excluded** ($< 1$) for EWPT (`2.16e-4`, `5.00e-5`), QCD equipartition (`0.358`, `0.0829`), BBN-capped QCD (`0.0137`, `0.00316`), and `10 pG, 1 kpc` seeds (`5.44e-9`, `1.26e-9` helical). At the BBN $1\,\mathrm{MeV}$ causal ceiling, Coma core remains **allowed** (`2.22`) while Coma bulk $1\,\mathrm{Mpc}$ sits at `0.513`—only a **factor-of-2** deficit, sensitive to exact $\overline{B}$, $k_{\rm ord}$, $n_e$, and $f_{H,\rm ord}$ (and $T_{*,\max}\approx 0.51\,\mathrm{MeV}$ at fixed $g_* = 10.75$). By contrast, Mpc-scale helical inflationary seeds remain allowed for MW (`0.063–0.141 nG`) and `CARLA` (`0.503 nG`), whereas $f_{H,\rm ord} = 1$ Coma requires `4.29–8.91 nG` (above CMB limits).
2. **Consequence for amplification:** Only for those excluded epoch/system pairs ($f_{H,\rm ord}^{\max} < 1$) must observed ordered fields be explained by non-helical sheared loops ($f_{H,\rm ord} \ll 1$), open-boundary dynamo helicity shedding ($\nabla\cdot\mathbf{F}_H \neq 0$, linking to Theorem 5), or localized astrophysical helical injection—whereas QCD/BBN-scale helical causal seeds retain sufficient conserved helicity for MW (and `CARLA` at equipartition). *(Non-Gaussianity caveat: under `arXiv:2406.11798` Eq. (25)'s $C_M \sim 20\text{--}50$ enhancement of $I_H$, the Gaussian $1\sigma$ Hosking caps rise by $C_M$ in $\sqrt{I_H}$—i.e. $C_M^2$ in $f_{H,\rm ord}^{\max}$—so only the strongest deficits such as `10 pG, 1 kpc` remain far below unity.)*
3. **Cosmic voids vs. structures:** Under Stage-1 Hosking ideal decay ($R_t = 1.175\times 10^{12}$ to $z_{\rm rec}$, $\alpha_{\mathcal{M}} = 1/3$, $\Lambda$CDM $z=10\to 0$ drop `12.10%`), even a non-helical EWPT equipartition field retains $\mathcal{M}_1 \approx 5.25\times 10^{-15}\,\mathrm{G\cdot Mpc^{1/2}}$—`250x` above the void blazar floor $2.1\times 10^{-17}\,\mathrm{G\cdot Mpc^{1/2}}$ (with Stage-2 switchover at $\epsilon_{H*} \ge 8.98\times 10^{-9}$)—whereas $\mathcal{M}_{1,\max}^{\rm EWPT}/\mathcal{M}_{\rm void} = 3.00\times 10^6$ (squared $= 9.0\times 10^{12}$).

Verified symbolically and to 80 dps in `scripts/prove_theorem_6.py` (`data/theorem_6_results.json`); the Gaussian factor `2` in $I_H$ was independently cross-checked by 3D periodic Fourier Monte-Carlo realizations (non-helical and maximally helical, agreeing to `< 1%`; see `log.md`).

---

## 7. Verbatim Primary-Source Audit (`F1`–`F7`)

All 21 primary open-access arXiv LaTeX sources (including all 6 listed on the live PC-83 card: `astro-ph/0207240`, `2503.09599`/`s41550-025-02737-x`, `1410.1893`, `2606.12522`, `1903.03744`/`10.3390/galaxies7020047`, and `1408.5623`) were downloaded and audited in `scripts/audit_literature.py` against `data/pc83_literature_extract.json`:

- **F1 — `arXiv:2506.22285` (Blunier, Neronov & Semikoz 2026, A&A), Appendix A, line 259:** Printed aperture-photometry estimator $S = (0.95^2 S_{68} - 0.68^2 S_{95})/(0.95^2 - 0.68^2)$ uses denominator $0.44010$ instead of $0.68 \times 0.95 \times (0.95 - 0.68) = 0.17442$, underestimating $S$ by exact factor $815/323$ ($\approx 2.5232\times$), and substitutes containment fractions $(0.68, 0.95)$ as degree radii (Gaussian $r_{95}/r_{68} \approx 1.6215$ vs. $1.3971$).
- **F2 — `arXiv:2506.22285`, Eq. (1) (`eq:delay`), line 108:** Quotes $T_d = 2\times 10^2 (1+z)^{-5} (E_\gamma/100\,\mathrm{GeV})^{-5/2}(B/10^{-16}\,\mathrm{G})^2\,\mathrm{yr}$. The local $l_e$-limited delay gives $0.1294\,\mathrm{yr}$ and $(1+z)^{-7}$ (differing by $1.314^2 = 1.7266\times$ at `1ES 0502+675`, $z = 0.314$). In the distant pair-production geometry $T_d = (1+z)\frac{D_{\gamma\gamma}}{2c}\delta^2$, the $200\,\mathrm{yr}$ prefactor requires $D_{\gamma\gamma} \approx 101.9\,\mathrm{Mpc}$; fixed comoving EBL ($n_{\rm EBL} \propto (1+z)^3$) gives $(1+z)^{-6}$, so $(1+z)^{-5}$ holds only when $D_{\gamma\gamma}(z) \propto (1+z)^{-2}$. On `1ES 0229+200`, the reported bound ($0.5\times 10^{-17}\,\mathrm{G}$) is $142\times$ weaker than H.E.S.S.+Fermi-LAT 2023 (`arXiv:2306.05132`, $7.1\times 10^{-16}\,\mathrm{G}$) and $3.6\times$ weaker than MAGIC+Fermi-LAT 2023 (`arXiv:2210.03321`, $1.8\times 10^{-17}\,\mathrm{G}$).
- **F3 — `arXiv:1303.7121` (Durrer & Neronov 2013, A&ARv 21, 62), `section5.tex`, Eq. (`e5:deflection`), lines 501–503:** Both regime inequalities are swapped ($D_{\rm IC} \gg \lambda_B$ printed for the coherent formula $D_{\rm IC}/R_L$, and $D_{\rm IC} \ll \lambda_B$ for the diffusive formula $\sqrt{D_{\rm IC}\lambda_B}/R_L$), and the diffusive energy exponent is printed as $E_e^{-1}$ instead of $E_e^{-3/2}$.
- **F4 — `arXiv:2606.16680` (Osano 2026), Eq. (80) `eq:Ohm_final` (L1352), Eq. (92) `eq:Cjk` (L1491), Eq. (93) `eq:C2_full` (L1503), Eq. (95) `eq:lambda_def` (L1528), Eq. (96) `eq:C2_lambda` (L1548), Eq. (112) `eq:B_today` (L1783), `fig:today` (L1814–1818):** Seven verified errors, rechecked directly against Theorem 4.3's corrected contraction $\varepsilon^{ijk}\mathcal{C}_{j,k} = -K\varepsilon^{ijk}(\rho_{\gamma,k} V_j + \rho_\gamma V_{j,k}) = +K[\nabla\rho_\gamma\times\mathbf{V} + \rho_\gamma(\nabla\times\mathbf{V})]^i = -(\nabla\times\boldsymbol{\mathcal{C}})^i$: (i) product-rule sign error in Eq. (92) `eq:Cjk` (writes $+K[\rho_{\gamma,k} V_j - \rho_\gamma V_{j,k}]$, contracting on the test field to $+K(1+y)$ vs. exact $+K(1+2x)(1+y)$); (ii) overall sign flip in Eq. (93) `eq:C2_full` relative to Eq. (80) `eq:Ohm_final` (once `l -> j`, Eq. (93)'s RHS $+K\varepsilon^{ijk}(\rho_{\gamma,k} V_j + \rho_\gamma V_{j,k}) = -K[\nabla\rho_\gamma\times\mathbf{V} + \rho_\gamma(\nabla\times\mathbf{V})]^i$ yields $-K(1+2x)(1+y)$ vs. exact $+K(1+2x)(1+y)$, and Eq. (96) `eq:C2_lambda` inherits both errors); (iii) tensor-index collision $\varepsilon^{ilk}\mathcal{C}^{(2)}_{j,k}$ (free $j$, repeated $l$); (iv) phase-dropping positive assumption $\lambda = 1$ in Eq. (95) `eq:lambda_def`; (v) $10^{-17}\times 1100^{-2} = 8.264\times 10^{-24}\,\mathrm{G} \neq 10^{-22.8}\,\mathrm{G}$ (off by $\approx 1.92\times$); (vi) `fig:today` caption quotes $1.5\times 10^{-25}\,\mathrm{G}$ versus $1.0\text{--}1.4\times 10^{-23}\,\mathrm{G}$ in the body/table ($67\text{--}93\times$ discrepancy); (vii) caption states $3.8\times 10^{-24}\,\mathrm{G}$ "exceeds" $7.1\times 10^{-24}\,\mathrm{G}$.
- **F5 — `arXiv:2503.09599` (Jedamzik, Pogosian & Abel 2025, *Nature Astronomy* `s41550-025-02737-x`), Tables `tab:params`, `tab:scales`, `tab:brec`:** Run B row 4 lists $b_{\rm ini} = 16.84\,\mathrm{nG}$ versus the exact doubling progression $1.98, 3.96, 7.92, 15.84\,\mathrm{nG}$ ($+1.00\,\mathrm{nG}$ / $+6.31\%$ anomaly flagged for author confirmation). Meanwhile `tab:params` $\chi^2$ sums agree to rounding ($\Delta\chi^2_{\rm PL+DESI} = -4.7772$ vs. $-4.7$), `tab:brec` follows the exact Batchelor $2^{7/2} = 11.3137$ scaling (`11.3095, 11.3158, 11.3488`), and the quoted $\approx 17\%$ damping ($z=10\to 0$) is close to exact flat-$\Lambda$CDM Hosking logarithmic-time decay (`19.35%` drop; EdS `20.80%`; helical `12.10%`).
- **F6 — `arXiv:1408.5623` (Hortua & Castañeda 2014, IAU Symp. 306), `Hortua.tex`, lines 44, 58, 62, 135:** Causal coherence length prose inverted ("must be not less than the Hubble horizon"); `eq:convdensity1` writes $B_l(k)$ instead of $B_l(\mathbf{k}')$ and scalar norm $|\mathbf{k}-\mathbf{k}'|$; `eq:convdensity` uses scalar norm $|\mathbf{k}-\mathbf{k}'|$; Finelli (2008) PRD page typo `0233510` $\to$ `023510`. (`eq:powerPMF` normalization is verified exact.)
- **F7 — `arXiv:1410.1893` (Cho 2014, ApJ 797, 133), `ms.tex`, lines 242–248:** Evaluating $B_{0,\mathrm{crit}} = B_{\rm eq}\exp(-t_H v / 2L)$ at $B_{\rm eq}=10\,\mu\mathrm{G}$, $L/v=1\,\mathrm{Gyr}$, $t_H=13.8\,\mathrm{Gyr}$ gives $0.010\,\mu\mathrm{G}$ ($10\,\mathrm{nG}$), a factor of $10$ below the stated $0.1\,\mu\mathrm{G}$ (which corresponds to $t_H \approx 9.21\,\mathrm{Gyr}$; Cho explicitly cautions that $O(1)$ prefactors were neglected).

---

## 8. Certified 80-dps Numerical Summary

Selected exact 80-decimal-digit `python-flint` `arb` certificates (full precision stored in `data/theorem_{1..6}_results.json` and `data/audit_results.json`):

| Quantity | Certified Value | Source / Benchmark |
| --- | --- | --- |
| Batchelor sharp-cutoff $C_{\rm Batch} = \sqrt{15\sqrt{\pi}/8}$ | `1.8230060258945505` | Theorem 1 (`tab:brec` inversion: $L_D = 1.95, 3.97, 8.25, 16.75\,\mathrm{kpc}$) |
| Batchelor doubling factor $2^{7/2}$ | `11.313708498984760` | `2503.09599` `tab:brec`: `11.3095, 11.3158, 11.3488` |
| $\Lambda$CDM Hosking drop ($z=10\to 0$, $\Omega_m = 0.3066$) | `19.35%` (`0.80652`) | `2503.09599` claims `~17%` (helical `12.10%`, EdS `20.80%`) |
| Photon-drag RD/MD exponents ($B_0/L_0$) | `2/3` (RD), `4/5` (MD) | `2312.11448` Table I Run `4->5`: `0.66644` (RD exact match) |
| BBN upper bound ($\Delta N_{\rm eff} = 0.2$ / $0.5$) | `0.6903 uG` / `1.0915 uG` | $\rho_B/\rho_\gamma = 0.1$ gives `0.5219 uG` |
| `1804.06115` $z=1090$ plasma speeds ($c_s$, $c_A(0.03\,\mathrm{nG})$) | `6.3300`, `4.3288 km/s` | Paper: `6.33`, `4.34 km/s` |
| `1303.7121` $\delta(1\,\mathrm{TeV}, 10^{-17}\,\mathrm{G})$ | `0.1941 deg` | Paper: `0.2 deg` (inequalities swapped, $E_e^{-1}$ typo) |
| `2506.22285` aperture-estimator bias $\hat{S}_{\rm printed}/S$ | `323/815 = 0.39632` | Underestimates $S$ by exact factor `815/323 = 2.52322` |
| One-sided 95% CL Chernoff threshold $[\Phi^{-1}(0.95)]^2$ | `2.70554345409541` | `2506.22285` uses `2.71` (all 7 sources $> 2.7055$) |
| `2503.09599` $5\,\mathrm{pG}$ vs. `2506.22285` void floor at $1\,\mathrm{kpc}$ | `7529x` margin | `5 pG` exceeds `6.64e-16 G` by nearly 4 dex |
| Biermann cosmic-dawn RMS (`2404.03655`) vs. `2.1e-17 G` | `4.67e6 x` deficit | $4.5\times 10^{-24}\,\mathrm{G}$; I-front `2.86e-21 G` (`7353x` deficit) |
| Harrison constant $m_p c / e$ | `1.0439684915e-4 G s` | $m_e/m_p = 5.44617\times 10^{-4}$ |
| `2606.16680` `eq:B_today` error & `fig:today` ratio | `1.9177x` & `66.7-93.3x` | `8.264e-24 G` vs `10^{-22.8} G`; `1.5e-25` vs `1.0-1.4e-23 G` |
| `1410.1893` Cho $B_{0,\mathrm{crit}}(13.8\,\mathrm{Gyr})$ | `0.01008 uG` | Paper: `0.1 uG` (`9.92x` ratio; `t_H = 9.21 Gyr` gives `0.1 uG`) |
| `CARLA J1510+5958` ($z=1.72$, $B\ge 0.4\,\mu\mathrm{G}$) $Re_{\min}$ | `8.03` (`10 pG`), `80.82` (`1e-21 G`) | $10.60$ vs. $33.62$ $e$-folds ($L/v=0.5\,\mathrm{Gyr}, c_d=1$) |
| Local $\alpha\Omega$ dynamo $D_{\rm crit} = \pi^3/4$ | `7.75156917007496` | Subramanian (2019) slab: `~6` |
| Closed-box MW helicity-quenched ceiling ($R_m = 10^{18}$) | `9.4868e-15 G` | Requires open-boundary flux $\nabla\cdot\mathbf{F}_H \neq 0$ |
| Gaussian sharp-cutoff Batchelor $c_H^{\rm sharp}(\lambda_B)$ | `32.340719701489610322` | Theorem 6(a) (exact $2048\pi^2/625$; Gaussian UV $21.7936$; ZSB22 Eqs. (35)–(36) $78.2235, 49.2811$) |
| EWPT equipartition $\mathcal{M}_{1,\max}^{\rm EWPT}$ / QCD BBN-cap $\mathcal{M}_{1,\max}^{\rm QCD,BBN}$ | `6.304e-11` / `5.012e-10 G Mpc^{1/2}` | MW QCD BBN-cap `63.2`/`12.6` (allowed); `CARLA` `0.992` (EWPT `0.0157`) |
| Hosking two-stage crossover $(t_c/t_*, \alpha_{\mathcal{M}})$ | `eps_H^{-3/2}`, `1/3` | Theorem 6(c) (cf. `2406.11798` Eq. (23); `EWPT` non-helical clears void by `250x`) |

Verified deterministically by `bash verify.sh` (byte-identical double run and fresh remote `clean-clone`, rejecting `20/20` adversarial tampers).

---

## 9. Reproduction

```bash
bash verify.sh
```

Requires Python 3.10+, `sympy`, `mpmath`, and `python-flint`. The script refuses `python3 -O`, verifies `manifest.json` SHA-256 digests, checks repository hygiene (`PYC_COUNT=0`, `LEAK_HITS=0`, balanced `$`/`$$`), recomputes all six theorem JSONs and the literature audit JSON identically, and executes `20/20` adversarial tamper tests.
