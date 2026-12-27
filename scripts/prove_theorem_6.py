#!/usr/bin/env python3
"""Theorem 6: Helical Gaussian Hosking integral extension & Batchelor constants
(extending Zhou, Sharma & Brandenburg 2022, arXiv:2206.07513, Eqs. 31, 35, 36),
NEW Lagrangian differential-form helicity-budget bounds for galaxies and clusters,
and unified (p, q, gamma) two-stage partially helical decay-to-blazar law
(extending Brandenburg & Banerjee 2024, arXiv:2406.11798, Eqs. 19-23, 25).

Directly advances PC-83 by computing sharp conservative upper bounds on the
un-shed net helical fraction f_{H,ord} of observed galactic/cluster fields
from EWPT, QCD, BBN-capped QCD, BBN causal, and JPA25 recombination seeds,
limiting exclusions strictly to epoch/system pairs with f_{H,ord}^{max} < 1.

SymPy exact algebra + 80-decimal-digit python-flint arb interval arithmetic.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import flint
import sympy as sp

if not __debug__:
    raise SystemExit("Refusing to run under python -O (assertions disabled)")

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "theorem_6_results.json"

sys.path.insert(0, str(ROOT / "scripts"))
import prove_theorem_1  # noqa: E402
import prove_theorem_2  # noqa: E402

flint.ctx.dps = 80


def arb_str(x: flint.arb, digits: int = 16) -> str:
    return x.str(digits, radius=False)


def compute_theorem_6() -> dict:
    pi_arb = flint.arb.pi()

    # -------------------------------------------------------------------------
    # Part (a): Exact Gaussian Wick-contraction formula for the Hosking integral
    # -------------------------------------------------------------------------
    # Convention matching Theorem 1:
    #   <B_i^*(k) B_j(k')> = (2pi)^3 delta^3(k-k') M_{ij}(k),
    #   M_{ij}(k) = P_{ij}(khat) P_B(k) + i eps_{ijl} khat_l P_H(k).
    # In Coulomb gauge A(k) = i k x B(k) / k^2, orient khat = (0, 0, 1):
    #   A(k) = (i/k)(-B_y, B_x, 0)^T = R B(k).
    # For a real field, B(-k) = B^*(k), so <B_a(k) B_b(-k)> = <B_a(k) B_b^*(k)> = M_{ba}(k) = M_{ab}^T(k).
    PB, PH, k = sp.symbols("P_B P_H k", positive=True)
    M_conj = sp.Matrix([[PB, sp.I * PH, 0], [-sp.I * PH, PB, 0], [0, 0, 0]])
    # M_bk_bmk[a, b] = <B_a(k) B_b(-k)> = M_{ba}(k) = M_conj.T
    M_bb = M_conj.T
    R = sp.Matrix([[0, -sp.I, 0], [sp.I, 0, 0], [0, 0, 0]]) / k
    assert R.is_hermitian
    assert sp.simplify(R * R - sp.diag(1, 1, 0) / k**2) == sp.zeros(3, 3)

    # Verify mean helicity trace <A_a^*(k) B_a(k)> = Tr(R^* M_conj) = +2 P_H(k) / k (consistent with Theorem 1!)
    assert sp.simplify((R.conjugate() * M_conj).trace() - 2 * PH / k) == 0
    assert sp.simplify((R * M_bb).trace() - 2 * PH / k) == 0
    assert sp.simplify(M_conj.trace() - 2 * PB) == 0

    # Connected Wick contraction of I_H = int d^3r Cov(h(x), h(x+r)):
    #   Cov(h(x), h(x+r)) = <A_a(x) A_b(x+r)><B_a(x) B_b(x+r)> + <A_a(x) B_b(x+r)><B_a(x) A_b(x+r)>.
    # In Fourier space:
    #   term1 = sum_{a,b} <A_a(k) A_b(-k)> <B_a(-k) B_b(k)>
    #   term2 = sum_{a,b} <A_a(k) B_b(-k)> <B_a(-k) A_b(k)>
    AA_k = R * M_bb * R.H
    BB_mk = M_bb.T
    AB_k = R * M_bb
    term1 = sp.simplify(sum(AA_k[a, b] * BB_mk[a, b] for a in range(3) for b in range(3)))
    term2 = sp.simplify(sum(AB_k[a, b] * AB_k[b, a] for a in range(3) for b in range(3)))
    kernel = sp.simplify(term1 + term2)
    assert sp.simplify(term1 - 2 * (PB**2 + PH**2) / k**2) == 0
    assert sp.simplify(term2 - 2 * (PB**2 + PH**2) / k**2) == 0
    assert sp.simplify(kernel - 4 * (PB**2 + PH**2) / k**2) == 0

    # Integrate d^3k / (2pi)^3 = k^2 dk / (2 pi^2):
    IH_dk_P = sp.simplify(kernel * k**2 / (2 * sp.pi**2))
    assert sp.simplify(IH_dk_P - 2 * (PB**2 + PH**2) / sp.pi**2) == 0
    EM_k = k**2 * PB / sp.pi**2
    HM_k = k * PH / sp.pi**2
    assert sp.simplify(IH_dk_P - 2 * sp.pi**2 * (EM_k**2 + k**2 * HM_k**2) / k**4) == 0
    # Realizability envelope: 0 <= P_H^2 <= P_B^2 => I_H^(0) <= I_H <= 2 I_H^(0)
    assert sp.simplify((IH_dk_P.subs(PH, PB) / IH_dk_P.subs(PH, 0)) - 2) == 0

    # Closed-form dimensionless Batchelor (n_B = 2, P_B = A k^2) constants c_H = I_H / (<B^2>^2 lam_B^5)
    # where lam_B = (int k^-1 E_M dk) / (int E_M dk), and L_int = (3pi/4) lam_B.
    A_sym, kD, kG, n_sym = sp.symbols("A k_D k_G n", positive=True)
    B2_s = sp.integrate(A_sym * k**4 / sp.pi**2, (k, 0, kD))
    lamB_s = sp.simplify(sp.integrate(A_sym * k**3 / sp.pi**2, (k, 0, kD)) / B2_s)
    IH_s = sp.simplify((2 / sp.pi**2) * sp.integrate((A_sym * k**2)**2, (k, 0, kD)))
    cH_sharp_lamB = sp.simplify(IH_s / (B2_s**2 * lamB_s**5))
    cH_sharp_Lint = sp.simplify(IH_s / (B2_s**2 * (sp.Rational(3, 4) * sp.pi * lamB_s)**5))
    assert lamB_s == sp.Rational(5, 4) / kD
    assert sp.simplify(cH_sharp_lamB - sp.Rational(2048, 625) * sp.pi**2) == 0
    assert sp.simplify(cH_sharp_Lint - sp.Rational(2097152, 151875) / sp.pi**3) == 0

    B2_g = sp.integrate(A_sym * k**4 * sp.exp(-k**2 / kG**2) / sp.pi**2, (k, 0, sp.oo))
    lamB_g = sp.simplify(sp.integrate(A_sym * k**3 * sp.exp(-k**2 / kG**2) / sp.pi**2, (k, 0, sp.oo)) / B2_g)
    IH_g = sp.simplify((2 / sp.pi**2) * sp.integrate((A_sym * k**2 * sp.exp(-k**2 / kG**2))**2, (k, 0, sp.oo)))
    cH_gauss_lamB = sp.simplify(IH_g / (B2_g**2 * lamB_g**5))
    cH_gauss_Lint = sp.simplify(IH_g / (B2_g**2 * (sp.Rational(3, 4) * sp.pi * lamB_g)**5))
    assert sp.simplify(lamB_g - 4 / (3 * sp.sqrt(sp.pi) * kG)) == 0
    assert sp.simplify(cH_gauss_lamB - sp.Rational(81, 512) * sp.sqrt(2) * sp.pi**4) == 0
    assert sp.simplify(cH_gauss_Lint - 2 * sp.sqrt(2) / (3 * sp.pi)) == 0

    # General Gaussian-cutoff power-law P_B = A k^n exp(-k^2/kG^2) (converges iff n > -1/2)
    B2_gn = A_sym / (2 * sp.pi**2) * kG**(n_sym + 3) * sp.gamma((n_sym + 3) / 2)
    lamB_gn = sp.gamma((n_sym + 2) / 2) / (kG * sp.gamma((n_sym + 3) / 2))
    IH_gn = A_sym**2 / sp.pi**2 * kG**(2 * n_sym + 1) * sp.Integer(2)**(-n_sym - sp.Rational(1, 2)) * sp.gamma(n_sym + sp.Rational(1, 2))
    cH_gn = sp.simplify(IH_gn / (B2_gn**2 * lamB_gn**5))
    assert sp.simplify(cH_gn.subs(n_sym, 2) - cH_gauss_lamB) == 0
    # Check IR-pole divergence: residue at n = -1/2
    assert sp.limit(cH_gn.subs(n_sym, -sp.Rational(1, 2) + sp.Symbol("eps", positive=True)), sp.Symbol("eps", positive=True), 0, "+") == sp.oo

    # 80-dps arb values for c_H
    cH_sharp_arb = (flint.arb(2048) / flint.arb(625)) * pi_arb**2
    cH_sharp_Lint_arb = (flint.arb(2097152) / flint.arb(151875)) / pi_arb**3
    cH_gauss_arb = (flint.arb(81) / flint.arb(512)) * flint.arb(2).sqrt() * pi_arb**4
    cH_gauss_Lint_arb = flint.arb(2) * flint.arb(2).sqrt() / (flint.arb(3) * pi_arb)
    cH_white_gauss_arb = flint.arb(str(sp.N(cH_gn.subs(n_sym, 0), 75)))

    # Cross-check Zhou, Sharma & Brandenburg (2022, arXiv:2206.07513) Eq. (31) at k=0
    # and Eqs. (35)-(36) (note ZSB22 defines E_M = <B^2>/2, so E_M^{ours} = 2 E_M^{ZSB22}
    # and Sp(h) = (I_H / (2 pi^2)) k^2 + O(k^4)):
    kp_s, Ep_s, kp_val, EM_zsb, xi_zsb = sp.symbols("k' E_peak k_peak E_M xi_M", positive=True)
    zsb_cH = {}
    for sv, key, exp_sp_coeff, exp_cH in [
        (sp.Rational(5, 3), "s_5_3_eq35", sp.Rational(5120, 323), sp.Rational(2560, 323) * sp.pi**2),
        (sp.Integer(2), "s_2_eq36", sp.Rational(131072, 13125), sp.Rational(65536, 13125) * sp.pi**2),
    ]:
        I_pw = sp.integrate(Ep_s**2 * (kp_s / kp_val) ** 8 / kp_s**4, (kp_s, 0, kp_val)) + sp.integrate(
            Ep_s**2 * (kp_s / kp_val) ** (-2 * sv) / kp_s**4, (kp_s, kp_val, sp.oo)
        )
        EM_int = sp.integrate(Ep_s * (kp_s / kp_val) ** 4, (kp_s, 0, kp_val)) + sp.integrate(
            Ep_s * (kp_s / kp_val) ** (-sv), (kp_s, kp_val, sp.oo)
        )
        xi_int = sp.integrate(Ep_s * (kp_s / kp_val) ** 4 / kp_s, (kp_s, 0, kp_val)) + sp.integrate(
            Ep_s * (kp_s / kp_val) ** (-sv) / kp_s, (kp_s, kp_val, sp.oo)
        )
        sp_coeff = sp.simplify(4 * I_pw)
        Ep_expr = sp.solve(sp.Eq(EM_int, EM_zsb), Ep_s)[0]
        kp_expr = sp.solve(sp.Eq(sp.simplify(xi_int / EM_int), xi_zsb), kp_val)[0]
        sp_norm = sp.simplify(sp_coeff.subs(Ep_s, Ep_expr).subs(kp_val, kp_expr) / (EM_zsb**2 * xi_zsb**5))
        assert sp.simplify(sp_norm - exp_sp_coeff) == 0
        # Convert Sp(h)/(k^2 EM_zsb^2 xi^5) to c_H(xi_M, <B^2>) = I_H / (<B^2>^2 xi_M^5) using I_H = 2 pi^2 Sp/k^2, <B^2> = 2 EM_zsb
        cH_zsb = sp.simplify(2 * sp.pi**2 * sp_norm / 4)
        assert sp.simplify(cH_zsb - exp_cH) == 0
        zsb_cH[key] = {
            "Sp_over_k2_EM2_xi5_exact": str(sp_norm),
            "cH_xiM_B2_exact": str(cH_zsb),
        }

    # Implied Gaussian Hosking integrals for JPA25 (2503.09599) tab:brec sharp-cutoff inversion
    t1 = prove_theorem_1.compute_theorem_1()
    jpa_IH_rows = []
    for row in t1["jpa_2503_09599_tab_brec_inversion"]:
        b_rec_G = flint.arb(row["b_rec_nG"]) * flint.arb("1e-9")
        # lam_B = (5/4) * k_D^{-1} (in kpc -> Mpc)
        kD_inv_Mpc = flint.arb(row["implied_kD_inv_sharp_kpc"]) / flint.arb(1000)
        lamB_Mpc = (flint.arb(5) / flint.arb(4)) * kD_inv_Mpc
        IH_rec_G4Mpc5 = cH_sharp_arb * b_rec_G**4 * lamB_Mpc**5
        MH_rec_G_Mpc54 = b_rec_G * lamB_Mpc ** (flint.arb(5) / flint.arb(4))
        jpa_IH_rows.append({
            "b_pmf_nG": row["b_pmf_nG"],
            "b_rec_nG": row["b_rec_nG"],
            "lamB_sharp_kpc": arb_str(lamB_Mpc * flint.arb(1000), 10),
            "IH_gaussian_G4_Mpc5": arb_str(IH_rec_G4Mpc5, 12),
            "MH_b_lam_54_G_Mpc54": arb_str(MH_rec_G_Mpc54, 12),
        })

    # -------------------------------------------------------------------------
    # Part (b): Exact Differential-Form Lagrangian Helicity-Budget Theorem
    # -------------------------------------------------------------------------
    # Symbolic proof for an arbitrary 3x3 orientation-preserving Jacobian J (det J != 0):
    # Under ideal flux freezing, A_i(x) = (J^{-1})_{ai} A0_a(X), B_i(x) = (det J)^{-1} J_{ib} B0_b(X),
    # and d^3x = (det J) d^3X. Verify (A.B) d^3x - (A0.B0) d^3X == 0 identically!
    J_entries = sp.symbols("J00 J01 J02 J10 J11 J12 J20 J21 J22", real=True)
    J = sp.Matrix(3, 3, J_entries)
    A0 = sp.Matrix(sp.symbols("A0_0 A0_1 A0_2", real=True))
    B0 = sp.Matrix(sp.symbols("B0_0 B0_1 B0_2", real=True))
    # Use adjugate / det(J) to stay polynomial and exact (works for any det J != 0)
    detJ = J.det()
    J_inv_T = J.adjugate().T / detJ  # (J^{-1})^T A0 has i-th entry (J^{-1})_{ai} A0_a
    A_push = J_inv_T * A0
    B_push = (J * B0) / detJ
    pullback_diff = sp.simplify((A_push.dot(B_push) * detJ - A0.dot(B0)).cancel())
    assert pullback_diff == 0

    # 80-dps arb cosmological constants (CODATA 2018/2022 exact SI + Planck-like params matching Theorem 2 & JPA25)
    c_cgs = flint.arb("2.99792458e10")
    h_cgs = flint.arb("6.62607015e-27")
    hbar_cgs = h_cgs / (flint.arb(2) * pi_arb)
    kB_cgs = flint.arb("1.380649e-16")
    eV_erg = flint.arb("1.602176634e-12")
    mp_cgs = flint.arb("1.67262192369e-24")
    G_cgs = flint.arb("6.67430e-8")
    Mpc_cm = flint.arb("3.0856775814913673e24")
    T0_cmb = flint.arb("2.7255")

    h_hub = flint.arb("0.67")
    H0_cgs = h_hub * flint.arb(100) * flint.arb("1e5") / Mpc_cm
    rho_c0 = flint.arb(3) * H0_cgs**2 / (flint.arb(8) * pi_arb * G_cgs)
    Om_b = flint.arb("0.0224") / h_hub**2
    rho_b0 = Om_b * rho_c0
    Yp = flint.arb("0.245")
    ne0_cm3 = rho_b0 * (flint.arb(1) - Yp / flint.arb(2)) / mp_cgs

    u_g0 = (pi_arb**2 / flint.arb(15)) * (kB_cgs * T0_cmb)**4 / (hbar_cgs * c_cgs)**3
    B_g0 = (flint.arb(8) * pi_arb * u_g0).sqrt()
    gS0 = flint.arb(43) / flint.arb(11)

    t2 = prove_theorem_2.compute_theorem_2()
    B_bbn_02_G = flint.arb(t2["bbn_upper_bounds_arb80"]["B0_max_dNeff_0p2_uG"]) * flint.arb("1e-6")

    def comoving_rH_Mpc(T_GeV: str, g_star: str) -> flint.arb:
        gs = flint.arb(g_star)
        kT = flint.arb(T_GeV) * flint.arb("1e9") * eV_erg
        rho_r = (pi_arb**2 / flint.arb(30)) * gs * kT**4 / (hbar_cgs * c_cgs)**3 / c_cgs**2
        H_star = (flint.arb(8) * pi_arb * G_cgs * rho_r / flint.arb(3)).sqrt()
        a_ratio = (gS0 / gs) ** (flint.arb(1) / flint.arb(3)) * (kB_cgs * T0_cmb / kT)
        return c_cgs / (a_ratio * H_star) / Mpc_cm

    def B0_rad_equip_G(g_star: str) -> flint.arb:
        gs = flint.arb(g_star)
        return B_g0 * ((gs / flint.arb(2)) * (gS0 / gs) ** (flint.arb(4) / flint.arb(3))).sqrt()

    rH_ew = comoving_rH_Mpc("100", "106.75")
    rH_qcd = comoving_rH_Mpc("0.15", "17.25")
    rH_bbn = comoving_rH_Mpc("0.001", "10.75")
    B0_ew_eq = B0_rad_equip_G("106.75")
    B0_qcd_eq = B0_rad_equip_G("17.25")

    M1_ew_eq = B0_ew_eq * rH_ew.sqrt()
    M1_ew_bubble = B0_ew_eq * (rH_ew * flint.arb("0.01")).sqrt()
    M1_ew_bbn = B_bbn_02_G * rH_ew.sqrt()
    M1_qcd_eq = B0_qcd_eq * rH_qcd.sqrt()
    M1_qcd_bbn = B_bbn_02_G * rH_qcd.sqrt()
    M1_bbn_02 = B_bbn_02_G * rH_bbn.sqrt()
    MH_bbn_02 = B_bbn_02_G * rH_bbn ** (flint.arb(5) / flint.arb(4))

    # JPA25 10 pG and 5 pG at 1 kpc, and BNS26 void bound (2.1e-17 G Mpc^{1/2})
    M1_jpa_10 = flint.arb("1e-11") * flint.arb("0.001").sqrt()
    MH_jpa_10 = flint.arb("1e-11") * flint.arb("0.001") ** (flint.arb(5) / flint.arb(4))
    M1_void = flint.arb("2.1e-17")

    # Benchmarks using exact directly measured gas compression Delta_gas = n_e(z) / n_{e,0}
    # (conserves baryon mass and differential-form helicity within the exact same plasma parcel at any z!)
    benchmarks = [
        ("mw_dense_disk", "0.5", "3e-6", "1.0", pi_arb * flint.arb(15)**2 * flint.arb(1)),
        ("mw_warm_ism", "0.1", "3e-6", "1.0", pi_arb * flint.arb(15)**2 * flint.arb(1)),
        ("carla_j1510_z1p72", "6.973e-3", "0.4e-6", "50.0", (flint.arb(4) / flint.arb(3)) * pi_arb * flint.arb(170)**3),
        ("coma_core_300kpc", "3e-3", "5e-6", "10.0", (flint.arb(4) / flint.arb(3)) * pi_arb * flint.arb(300)**3),
        ("coma_bulk_1Mpc", "5e-4", "3e-6", "20.0", (flint.arb(4) / flint.arb(3)) * pi_arb * flint.arb(1000)**3),
    ]
    budget_results = {}
    for name, ne_s, Bbar_s, kinv_kpc_s, Vsys_kpc3 in benchmarks:
        ne_val = flint.arb(ne_s)
        Bbar = flint.arb(Bbar_s)
        kinv_Mpc = flint.arb(kinv_kpc_s) / flint.arb(1000)
        Delta_gas = ne_val / ne0_cm3
        VL_kpc3 = Delta_gas * Vsys_kpc3
        # Required M1 = B0 * lamB^{1/2} (G Mpc^{1/2}) for f_{H,ord} = 1, eps_{H0} = 1
        M1_req = Bbar * (kinv_Mpc / Delta_gas).sqrt()
        # Required MH = B0 * lamB^{5/4} (G Mpc^{5/4}) for f_{H,ord} = 1, 1-sigma Gaussian sharp-cutoff Batchelor
        MH_req = Bbar * (
            Vsys_kpc3**2 * flint.arb(kinv_kpc_s)**2 / (cH_sharp_arb * VL_kpc3) / flint.arb(1000)**5
        ) ** (flint.arb(1) / flint.arb(4))
        # Exact maximum un-shed net helical fraction f_{H,ord}^{max} = (M_avail / M_req)^2
        fH_max_ewpt_eq = (M1_ew_eq / M1_req) ** 2
        fH_max_ewpt_bubble = (M1_ew_bubble / M1_req) ** 2
        fH_max_qcd_eq = (M1_qcd_eq / M1_req) ** 2
        fH_max_qcd_bbn = (M1_qcd_bbn / M1_req) ** 2
        fH_max_bbn_02 = (M1_bbn_02 / M1_req) ** 2
        fH_max_jpa10_hel = (M1_jpa_10 / M1_req) ** 2
        fH_max_jpa10_hosk = (MH_jpa_10 / MH_req) ** 2
        fH_max_bbn_hosk = (MH_bbn_02 / MH_req) ** 2
        # Minimum causal horizon scale lambda_{*,min} at B_0 = B_bbn_02 (for f_{H,ord}=1, eps_{H0}=1)
        lam_min_bbn_Mpc = (M1_req / B_bbn_02_G) ** 2
        # Corresponding maximum generation temperature T_{*,max} in RD (solving r_{H,0}(T) = lam_min, using g_* = 10.75 reference)
        kT_bbn = flint.arb("1e6") * eV_erg
        T_max_ref_MeV = flint.arb(1) * (rH_bbn / lam_min_bbn_Mpc)  # exact at fixed g_*=10.75 (order-unity g_*^1/6 shift noted)
        budget_results[name] = {
            "Delta_gas": arb_str(Delta_gas, 12),
            "M1_req_fH1_G_Mpc12": arb_str(M1_req, 12),
            "MH_req_fH1_sharp_G_Mpc54": arb_str(MH_req, 12),
            "B0_req_1Mpc_helical_nG": arb_str(M1_req * flint.arb("1e9"), 10),
            "B0_req_1kpc_helical_nG": arb_str(M1_req / flint.arb("0.001").sqrt() * flint.arb("1e9"), 10),
            "B0_req_1kpc_hosking_nG": arb_str(MH_req / flint.arb("0.001") ** (flint.arb(5) / flint.arb(4)) * flint.arb("1e9"), 10),
            "fH_max_ewpt_eq": arb_str(fH_max_ewpt_eq, 10),
            "fH_max_ewpt_bubble_1e2": arb_str(fH_max_ewpt_bubble, 10),
            "fH_max_qcd_eq": arb_str(fH_max_qcd_eq, 10),
            "fH_max_qcd_bbn0p2": arb_str(fH_max_qcd_bbn, 10),
            "fH_max_bbn_0p2_causal": arb_str(fH_max_bbn_02, 10),
            "fH_max_bbn_0p2_hosking_1sig": arb_str(fH_max_bbn_hosk, 10),
            "fH_max_jpa10pG_1kpc_helical": arb_str(fH_max_jpa10_hel, 10),
            "fH_max_jpa10pG_1kpc_hosking_1sig": arb_str(fH_max_jpa10_hosk, 10),
            "lam_min_causal_Bbbn0p2_Mpc": arb_str(lam_min_bbn_Mpc, 10),
            "T_max_fixed_g10p75_MeV": arb_str(T_max_ref_MeV, 10),
        }

    # Exact ratio of EWPT equipartition ceiling to void blazar bound (13-order hierarchy!)
    ewpt_vs_void_M1_ratio = M1_ew_eq / M1_void
    ewpt_vs_void_eps_min_if_stage2 = (M1_void / M1_ew_eq) ** 2

    # -------------------------------------------------------------------------
    # Part (c): Exact Two-Stage (p, q, gamma) Partially Helical Transition Law
    # -------------------------------------------------------------------------
    p, q, g, eps_H, Rt = sp.symbols("p q gamma epsilon_H R_t", positive=True)
    # Stage 1 exponents (from Theorem 2):
    a_lam = p / (p * (1 + g) + q * (1 - g))
    a_B = (q / p) * a_lam
    # Blazar-invariant decay exponent in Stage 1: M(t) = B(t) lam(t)^{1/2} propto t^{-alpha_M}
    a_M = sp.simplify(a_B - a_lam / 2)
    assert sp.simplify(a_M - (2 * q - p) / (2 * (p * (1 + g) + q * (1 - g)))) == 0

    # Helicity fraction growth: eps_H(lam) = eps_H0 * (lam/lam_0)^{(2q-p)/p}
    # Crossover eps_H(lam_c) = 1:
    lam_c_ratio = eps_H ** (-p / (2 * q - p))
    B_c_ratio = sp.simplify(lam_c_ratio ** (-q / p))
    t_c_ratio = sp.simplify(lam_c_ratio ** (1 / a_lam))
    # Verify exact invariant preservation at crossover: B_c * lam_c^{1/2} = eps_H^{1/2}
    assert sp.simplify(sp.expand_log(sp.log(B_c_ratio * lam_c_ratio ** sp.Rational(1, 2)) - sp.log(eps_H ** sp.Rational(1, 2)), force=True)) == 0
    # Verify continuity of Stage-1 and Stage-2 piecewise survival factor at R_t = t_c/t_*:
    stage1_at_tc = t_c_ratio ** (-a_M)
    assert sp.simplify(sp.expand_log(sp.log(stage1_at_tc) - sp.log(eps_H ** sp.Rational(1, 2)), force=True)) == 0

    two_stage_families = {}
    for name, pv, qv, gv in [
        ("hosking_ideal_mhd", 4, 5, 0),
        ("hosking_sweet_parker_reconn", 4, 5, sp.Rational(1, 2)),
        ("saffman_ideal", 2, 3, 0),
        ("loitsyansky_batchelor_ideal", 2, 5, 0),
    ]:
        subs = {p: pv, q: qv, g: gv}
        two_stage_families[name] = {
            "lam_c_exp_epsH": str(sp.simplify((-p / (2 * q - p)).subs(subs))),
            "B_c_exp_epsH": str(sp.simplify((q / (2 * q - p)).subs(subs))),
            "t_c_exp_epsH": str(sp.simplify((-(p * (1 + g) + q * (1 - g)) / (2 * q - p)).subs(subs))),
            "alpha_M_stage1": str(sp.simplify(a_M.subs(subs))),
        }
    assert two_stage_families["hosking_ideal_mhd"] == {
        "lam_c_exp_epsH": "-2/3",
        "B_c_exp_epsH": "5/6",
        "t_c_exp_epsH": "-3/2",
        "alpha_M_stage1": "1/3",
    }
    assert two_stage_families["hosking_sweet_parker_reconn"]["t_c_exp_epsH"] == "-17/12"
    assert two_stage_families["hosking_sweet_parker_reconn"]["alpha_M_stage1"] == "6/17"
    assert two_stage_families["saffman_ideal"]["alpha_M_stage1"] == "2/5"
    assert two_stage_families["loitsyansky_batchelor_ideal"]["alpha_M_stage1"] == "4/7"

    # Evaluate Stage-1 conformal-time survival factors from EWPT/QCD to recombination (z=1090, T_rec=0.256 eV)
    # Using exact entropy conservation a_rec / a_* = (g_{*S,*}/g_{*S,0})^{1/3} * (T_* / T_rec):
    T_rec_eV = flint.arb(1091) * kB_cgs * T0_cmb / eV_erg
    Rt_ew_to_rec = (flint.arb("106.75") / gS0) ** (flint.arb(1) / flint.arb(3)) * (flint.arb("1e11") / T_rec_eV)
    Rt_qcd_to_rec = (flint.arb("17.25") / gS0) ** (flint.arb(1) / flint.arb(3)) * (flint.arb("1.5e8") / T_rec_eV)
    # Under Hosking ideal (alpha_M = 1/3), non-helical (eps_H = 0) survival M(t_rec)/M(t_*) = R_t^{-1/3}:
    M1_ew_nonhel_rec = M1_ew_eq * Rt_ew_to_rec ** (-flint.arb(1) / flint.arb(3))
    M1_qcd_nonhel_rec = M1_qcd_eq * Rt_qcd_to_rec ** (-flint.arb(1) / flint.arb(3))
    eps_crit_ew_hosk = Rt_ew_to_rec ** (-flint.arb(2) / flint.arb(3))
    eps_crit_qcd_hosk = Rt_qcd_to_rec ** (-flint.arb(2) / flint.arb(3))
    # Late-time LCDM M(z=0)/M(z=10) factor for non-helical Hosking ideal (time_ratio_lcdm^{-1/3})
    ratio_lcdm = flint.arb(t2["lcdm_damping_z10_to_z0"]["time_ratio_lcdm"])
    lcdm_M1_drop_hosk = flint.arb(1) - ratio_lcdm ** (-flint.arb(1) / flint.arb(3))

    return {
        "theorem": "T6_gaussian_hosking_lagrangian_helicity_budget_two_stage_decay",
        "gaussian_hosking_integral": {
            "P_form": "(2/pi^2) * int_0^oo [P_B(k)^2 + P_H(k)^2] dk",
            "EH_form": "2*pi^2 * int_0^oo [E_M(k)^2 + k^2 * H_M(k)^2] / k^4 dk",
            "max_helical_over_nonhelical_factor": "2",
            "cH_sharp_batchelor_lamB_exact": "2048*pi**2/625",
            "cH_sharp_batchelor_lamB_arb80": arb_str(cH_sharp_arb, 20),
            "cH_sharp_batchelor_Lint_exact": "2097152/(151875*pi**3)",
            "cH_sharp_batchelor_Lint_arb80": arb_str(cH_sharp_Lint_arb, 20),
            "cH_gauss_batchelor_lamB_exact": "81*sqrt(2)*pi**4/512",
            "cH_gauss_batchelor_lamB_arb80": arb_str(cH_gauss_arb, 20),
            "cH_gauss_batchelor_Lint_exact": "2*sqrt(2)/(3*pi)",
            "cH_gauss_batchelor_Lint_arb80": arb_str(cH_gauss_Lint_arb, 20),
            "cH_gauss_white_noise_n0_arb80": arb_str(cH_white_gauss_arb, 15),
            "ir_divergence_index": "-1/2",
            "zsb22_2206_07513_comparison": zsb_cH,
            "jpa_2503_09599_tab_brec_hosking": jpa_IH_rows,
        },
        "lagrangian_helicity_budget": {
            "differential_form_pullback_residual": str(pullback_diff),
            "rho_b0_g_cm3": arb_str(rho_b0, 12),
            "ne0_cm3": arb_str(ne0_cm3, 12),
            "cosmological_ceilings": {
                "rH0_EWPT_100GeV_Mpc": arb_str(rH_ew, 12),
                "B0_EWPT_rad_equip_uG": arb_str(B0_ew_eq * flint.arb("1e6"), 12),
                "M1_EWPT_rad_equip_G_Mpc12": arb_str(M1_ew_eq, 12),
                "M1_EWPT_bubble_1e2_G_Mpc12": arb_str(M1_ew_bubble, 12),
                "M1_EWPT_bbn0p2_G_Mpc12": arb_str(M1_ew_bbn, 12),
                "rH0_QCD_150MeV_Mpc": arb_str(rH_qcd, 12),
                "B0_QCD_rad_equip_uG": arb_str(B0_qcd_eq * flint.arb("1e6"), 12),
                "M1_QCD_rad_equip_G_Mpc12": arb_str(M1_qcd_eq, 12),
                "M1_QCD_bbn0p2_G_Mpc12": arb_str(M1_qcd_bbn, 12),
                "rH0_BBN_1MeV_Mpc": arb_str(rH_bbn, 12),
                "B0_BBN_dNeff_0p2_uG": arb_str(B_bbn_02_G * flint.arb("1e6"), 12),
                "M1_BBN_dNeff_0p2_G_Mpc12": arb_str(M1_bbn_02, 12),
                "MH_BBN_dNeff_0p2_G_Mpc54": arb_str(MH_bbn_02, 12),
                "M1_JPA25_10pG_1kpc_G_Mpc12": arb_str(M1_jpa_10, 12),
                "MH_JPA25_10pG_1kpc_G_Mpc54": arb_str(MH_jpa_10, 12),
                "M1_void_bns26_G_Mpc12": arb_str(M1_void, 10),
                "ewpt_eq_over_void_M1": arb_str(ewpt_vs_void_M1_ratio, 10),
                "ewpt_eq_stage2_eps_min_for_void": arb_str(ewpt_vs_void_eps_min_if_stage2, 10),
            },
            "benchmarks": budget_results,
        },
        "two_stage_partially_helical_decay": {
            "prior_work_bb24_2406_11798": "Eqs. (19)-(20) max(helical, nonhelical) law, Eqs. (21)-(23) switch-over time t_* (exponent 3/2 for Hosking ideal), Eq. (25) C_M^2 non-Gaussian/resistive factor",
            "piecewise_survival_law": "max(epsilon_H^(1/2), R_t^(-(2q-p)/(2*(p*(1+gamma)+q*(1-gamma)))))",
            "alpha_M_formula": str(a_M),
            "families": two_stage_families,
            "conformal_Rt_EWPT_to_rec": arb_str(Rt_ew_to_rec, 10),
            "conformal_Rt_QCD_to_rec": arb_str(Rt_qcd_to_rec, 10),
            "hosking_ideal_nonhelical_EWPT_M1_at_rec_G_Mpc12": arb_str(M1_ew_nonhel_rec, 10),
            "hosking_ideal_nonhelical_QCD_M1_at_rec_G_Mpc12": arb_str(M1_qcd_nonhel_rec, 10),
            "hosking_ideal_epsH_crit_stage2_EWPT": arb_str(eps_crit_ew_hosk, 10),
            "hosking_ideal_epsH_crit_stage2_QCD": arb_str(eps_crit_qcd_hosk, 10),
            "lcdm_z10_to_z0_hosking_M1_frac_drop": arb_str(lcdm_M1_drop_hosk, 10),
        },
    }


def main() -> None:
    res = compute_theorem_6()
    OUT.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(
        "T6_OK "
        f"cH_sharp={res['gaussian_hosking_integral']['cH_sharp_batchelor_lamB_arb80'][:10]} "
        f"M1_EW={res['lagrangian_helicity_budget']['cosmological_ceilings']['M1_EWPT_rad_equip_G_Mpc12'][:10]} "
        f"CARLA_fH_EW={res['lagrangian_helicity_budget']['benchmarks']['carla_j1510_z1p72']['fH_max_ewpt_eq'][:10]} "
        f"MW_fH_JPA={res['lagrangian_helicity_budget']['benchmarks']['mw_dense_disk']['fH_max_jpa10pG_1kpc_helical'][:10]}"
    )


if __name__ == "__main__":
    main()
