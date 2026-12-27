# PC-83 · Cosmic Seed Magnetic Fields: Certified MHD, Causality, Blazar-Cascade, Battery, and Dynamo Inequalities

Partial result for [PC-83 · Seed fields for magnetism in galaxies and galaxy clusters](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000083) (`Cosmology / Cosmic magnetic fields`, open).

## Overview

This repository provides **six self-contained analytic theorems** (verified symbolically with SymPy and certified to 80 decimal digits with `python-flint` `arb` interval arithmetic) together with a **verbatim primary-source audit** across **21 open-access arXiv primary papers** spanning 2002–2026 (including all **6 sources listed on the live PC-83 problem card**):

1. **Theorem 1 (`scripts/prove_theorem_1.py`) — Spectral Realizability, Analytic Causality Floor, and Smoothing-Scale Conversion:**
   Exact Hermitian eigenvalue spectrum $\{0, P_B - P_H, P_B + P_H\}$ establishing $|P_H(k)| \le P_B(k)$ ($|H_M(k)| \le \frac{1}{k} E_M(k)$, $|\mathcal{H}_M| \le \lambda_B\langle B^2\rangle = 2\lambda_B\mathcal{E}_M$; factor-of-2 convention corrected in revision 1), the analytic causal floor ($n_B \ge 2$ Batchelor, $n_H \ge 3$ helicity), exact Gaussian-window normalization, and exact sharp-cutoff Batchelor conversion $B_\lambda / b_{\rm rms} = \sqrt{15\sqrt{\pi}/8}\,(\lambda k_D)^{-5/2}$ used to invert Table `tab:brec` of Jedamzik, Pogosian, & Abel (2025, `arXiv:2503.09599` / *Nature Astronomy* `s41550-025-02737-x`).
2. **Theorem 2 (`scripts/prove_theorem_2.py`) — Unified MHD Decay Phase Law, Reconnection Transport, $\Lambda$CDM Late-Time Damping, Photon-Drag Crossover, and BBN Bounds:**
   Closed-form universal exponents $(\alpha_\lambda, \alpha_B, \alpha_{E_M})$ for arbitrary conserved invariant $B^p \lambda_B^q = \mathrm{const}$ and Lundquist-scaling timescale $\tau \propto S^\gamma \lambda_B / v_A$ (covering helical, Hosking integral, Sweet–Parker reconnection, Saffman, Loitsyansky/Batchelor, and Hall-MHD), exact $\Lambda$CDM logarithmic-time damping $z=10\to 0$, exact radiation-to-matter photon-drag dissipation redshift crossover audited against `arXiv:2312.11448` Table I, and exact BBN $\Delta N_{\rm eff}$ upper bounds.
3. **Theorem 3 (`scripts/prove_theorem_3.py`) — Relativistic IC Pair-Cascade Timing, Deflection Regimes, Chernoff Bound, and Exact Two-Aperture Photometry Theorem:**
   Exact QED Thomson inverse-Compton cooling lengths, redshift-independent $\gamma_e(E_{\gamma,\mathrm{obs}})$, coherent vs. diffusive scaling laws ($T_d \propto (1+z)^{-7}$ for comoving flux-conserved $B$), exact Chernoff one-sided 95% CL threshold $\Phi^{-1}(0.95)^2 = 2.70554345\ldots$, and exact minimum-variance two-aperture photometry estimator auditing `arXiv:2506.22285` and `arXiv:1303.7121`.
4. **Theorem 4 (`scripts/prove_theorem_4.py`) — Biermann Battery, Barotropic Zero-Flux, Harrison Generalized Vorticity, and Second-Order Thomson-Scattering Contraction Identity:**
   Two-fluid Biermann derivation with mass-ratio factor $m_p/(m_p+m_e)$, exact barotropic zero-flux corollary, shock/ionization-front and cosmic-dawn (`arXiv:2404.03655`) deficits versus void gamma-ray bounds, Harrison generalized-vorticity constant $m_p c / e$, and exact second-order Thomson-scattering contraction identity $\varepsilon^{ijk}\mathcal{C}_{j,k} = -(\nabla\times\boldsymbol{\mathcal{C}})^i = -K\varepsilon^{ijk}(\rho_{\gamma,k} V_j + \rho_\gamma V_{j,k}) = +K[\nabla\rho_\gamma\times\mathbf{V} + \rho_\gamma(\nabla\times\mathbf{V})]^i$ (sign fixed and directly contracted in revision 1, confirming audit finding `F4` on `arXiv:2606.16680` Eqs. (92), (93), and (96)).
5. **Theorem 5 (`scripts/prove_theorem_5.py`) — Galactic and Cluster Amplification Thresholds, Memory Erasure, $\alpha\Omega$ Dynamo Eigenvalue, and Catastrophic Helicity Quenching:**
   Isotropic ($\Delta^{2/3}$) and 1D disk ($\Delta$) flux-freezing bounds, Kazantsev small-scale dynamo critical seed inequality and asymptotic memory-erasure theorem (auditing `arXiv:1410.1893` and evaluating proto-cluster `CARLA J1510+5958` at $z=1.72$, `arXiv:2606.12522`), exact local Parker/RSS dynamo threshold $D_{\rm crit} = \pi^3/4$, and closed- vs. open-box magnetic-helicity quenching bounds.
6. **Theorem 6 (`scripts/prove_theorem_6.py`) — Helical Gaussian Hosking Integral, Lagrangian Differential-Form Helicity-Budget Bounds (NEW), and $(p, q, \gamma)$ Two-Stage Decay Extension:**
   (a) Reproduces Zhou, Sharma & Brandenburg (2022, `arXiv:2206.07513`) Eq. (31) at $k=0$ and Eqs. (35)–(36) for non-helical Gaussian $I_H$ (not claimed as new); adds the helical $+k^2 H_M(k)^2$ term (factor-2 realizability envelope), exact Batchelor constants ($c_H^{\rm sharp} = 2048\pi^2/625$, $c_H^{\rm gauss} = 81\sqrt{2}\pi^4/512$), and Gaussian $I_H$ mapping of `arXiv:2503.09599` `tab:brec`. (b) **New** differential-form Lagrangian helicity-budget bounds on un-shed $f_{H,\rm ord}$ across Milky Way, `CARLA J1510+5958`, and Coma: exclusions are strictly restricted to pairs with $f_{H,\rm ord}^{\max} < 1$ (EWPT for MW warm ISM `0.200`, `CARLA` `0.0157`, Coma `5.0e-5`–`2.2e-4`, and MW dense at bubble scale `0.010`; QCD for Coma `0.083`–`0.36`, BBN-capped QCD marginally for `CARLA` `0.992`; BBN `1 MeV` only marginally for Coma `1 Mpc` at `0.513`; `10 pG, 1 kpc` seeds for all five benchmarks), while **QCD and BBN causal seeds remain allowed for MW (`63.2`/`12.6` BBN-capped QCD; `1659`/`332` QCD eq.; `10263`/`2053` BBN) and `CARLA` at QCD/BBN equipartition (`26.0`/`161`)**. (c) Builds on Brandenburg & Banerjee (2024, `arXiv:2406.11798`) Eqs. (19)–(23) and (25) (max/switch-over law not claimed as new), extending to general $(p, q, \gamma)$ Lundquist-scaling exponents and entropy-conserving EWPT/QCD-to-recombination $R_t$.
7. **Literature Audit (`scripts/audit_literature.py`) — Seven Verbatim Findings Across Six Papers:**
   Verified against `data/pc83_literature_extract.json` extracted verbatim from open-access arXiv LaTeX sources (`F1`–`F7` detailed in `proof.md`).

## Verification

Requirements: Python 3.10+, `sympy`, `mpmath`, `python-flint`.

```bash
bash verify.sh
```

`verify.sh` refuses `python3 -O`, independently recomputes all six theorem certificates and the literature audit at 80 decimal digits, checks manifest SHA-256 digests and repository hygiene (`PYC_COUNT=0`, `LEAK_HITS=0`, balanced `$`/`$$`), and runs a **20-case adversarial tamper suite** (`20/20` rejected). Reference output is recorded in `check_output.txt`.

## Contents

- `proof.md`: Complete analytic proofs, novelty table, tables, verbatim primary-source audit, and honest partial-result scope.
- `log.md`: Chronological research, audit, revision-1, verification, and submission log.
- `scripts/prove_theorem_{1..6}.py`, `scripts/audit_literature.py`, `scripts/check_all.py`.
- `data/pc83_literature_extract.json`, `data/theorem_{1..6}_results.json`, `data/audit_results.json`.
- `manifest.json`: SHA-256 and byte-size manifest of all files (excluding itself).
- `trace/events.jsonl`: Sanitized, timestamped research tool trajectory.
- `check_output.txt`: Reference byte-identical output from double-run `verify.sh`.

## License

Text, derivations, proofs, and JSON data are released under **CC BY 4.0**. Code and verification scripts are released under **Apache-2.0**.
