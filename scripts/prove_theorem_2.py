#!/usr/bin/env python3
"""Theorem 2: Unified MHD decay phase law, reconnection transport, LCDM late-time
logarithmic damping, photon-drag dissipation crossover, and BBN/CMB bounds.

SymPy exact algebra + 80-decimal-digit python-flint arb interval arithmetic.
"""
from __future__ import annotations

import json
from pathlib import Path

import flint
import sympy as sp

if not __debug__:
    raise SystemExit("Refusing to run under python -O (assertions disabled)")

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "theorem_2_results.json"

flint.ctx.dps = 80


def arb_str(x: flint.arb, digits: int = 25) -> str:
    return x.str(digits, radius=False)


def compute_theorem_2() -> dict:
    # --- Part (a): Exact universal (p, q, gamma) MHD decay exponents ---
    # Conserved invariant: I = B^p * lam^q = const  => B = I^(1/p) * lam^(-q/p)
    # Processing timescale: tau = c_tau * S^gamma * lam / B, with Lundquist number S propto B * lam
    # So tau propto lam^(1 + gamma) * B^(gamma - 1)
    # Self-similar solution d(B^2)/dt = -B^2 / tau and tau ~ t => lam propto t^a_lam, B propto t^(-a_B)
    p, q, g = sp.symbols("p q gamma", real=True)
    # Exponent of lam in tau after substituting B = I^(1/p) * lam^(-q/p):
    tau_lam_exp = sp.simplify((1 + g) - (g - 1) * q / p)
    a_lam = sp.simplify(1 / tau_lam_exp)
    a_B = sp.simplify(q / p * a_lam)
    a_EM = sp.simplify(2 * a_B)
    traj_slope = sp.simplify(-q / p)

    # Check exact ODE residual using explicit power laws lam(t) = t^a_lam, B(t) = t^(-a_B)
    t = sp.Symbol("t", positive=True)
    lam_t = t**a_lam
    B_t = t**(-a_B)
    inv_res = sp.simplify(sp.diff(B_t**p * lam_t**q, t))
    assert inv_res == 0
    tau_t_exp = sp.simplify((1 + g) * a_lam - (g - 1) * a_B)
    assert sp.simplify(tau_t_exp - 1) == 0

    families = [
        ("helical_ideal", 2, 1, 0),
        ("hosking_ideal_mhd", 4, 5, 0),
        ("hosking_sweet_parker_reconn", 4, 5, sp.Rational(1, 2)),
        ("hosking_fast_reconn", 4, 5, 0),
        ("saffman_ideal", 2, 3, 0),
        ("loitsyansky_batchelor_ideal", 2, 5, 0),
        ("helical_sweet_parker_reconn", 2, 1, sp.Rational(1, 2)),
    ]
    family_table = {}
    for name, pv, qv, gv in families:
        al = sp.simplify(a_lam.subs({p: pv, q: qv, g: gv}))
        ab = sp.simplify(a_B.subs({p: pv, q: qv, g: gv}))
        ae = sp.simplify(a_EM.subs({p: pv, q: qv, g: gv}))
        sl = sp.simplify(traj_slope.subs({p: pv, q: qv}))
        # Also verify exact invariance of B * lam^(1/2) for maximally helical ideal cascade
        bl_half_const = (sp.simplify(sl + sp.Rational(1, 2)) == 0)
        family_table[name] = {
            "p": str(pv),
            "q": str(qv),
            "gamma": str(gv),
            "alpha_lambda": str(al),
            "alpha_B": str(ab),
            "alpha_EM": str(ae),
            "B_vs_lambda_slope": str(sl),
            "preserves_B_sqrt_lambda": bool(bl_half_const),
        }
    assert family_table["helical_ideal"]["alpha_lambda"] == "2/3"
    assert family_table["helical_ideal"]["alpha_B"] == "1/3"
    assert family_table["helical_ideal"]["preserves_B_sqrt_lambda"] is True
    assert family_table["hosking_ideal_mhd"]["alpha_lambda"] == "4/9"
    assert family_table["hosking_ideal_mhd"]["alpha_B"] == "5/9"
    assert family_table["hosking_ideal_mhd"]["alpha_EM"] == "10/9"
    assert family_table["hosking_ideal_mhd"]["B_vs_lambda_slope"] == "-5/4"
    assert family_table["hosking_sweet_parker_reconn"]["alpha_lambda"] == "8/17"
    assert family_table["hosking_sweet_parker_reconn"]["alpha_B"] == "10/17"
    assert family_table["saffman_ideal"]["alpha_lambda"] == "2/5"
    assert family_table["loitsyansky_batchelor_ideal"]["alpha_lambda"] == "2/7"

    # Hall-MHD Hosking integral invariance check (2203.03573 / 2208.05988):
    # Hall timescale tau_Hall ~ lam^2 / (d_i * v_A) propto lam^2 / B; with I_H ~ B^4 lam^5 = const:
    tau_hall_lam_exp = sp.Integer(2) + sp.Rational(5, 4)  # 13/4
    a_lam_hall = sp.simplify(1 / tau_hall_lam_exp)
    a_B_hall = sp.simplify(sp.Rational(5, 4) * a_lam_hall)
    assert a_lam_hall == sp.Rational(4, 13)
    assert a_B_hall == sp.Rational(5, 13)

    # --- Part (b): Exact LCDM post-recombination logarithmic damping (z=10 -> z=0) ---
    # In matter domination, d_t_tilde = dt / a^(3/2) = da / (a^(5/2) H(a)) = da / (H0 sqrt(Om) a)
    # In full flat LCDM, H(a) = H0 sqrt(Om a^-3 + OL) => dt_tilde = da / (H0 sqrt(Om) a sqrt(1 + (OL/Om) a^3))
    # Closed-form antiderivative of 1 / (a sqrt(1 + c a^3)) = -(2/3) arsinh(sqrt(1/(c a^3)))!
    a_sym, c_sym = sp.symbols("a c", positive=True)
    F_lcdm = -sp.Rational(2, 3) * sp.asinh(1 / sp.sqrt(c_sym * a_sym**3))
    dF = sp.simplify(sp.diff(F_lcdm, a_sym))
    expected_dF = 1 / (a_sym * sp.sqrt(1 + c_sym * a_sym**3))
    assert sp.simplify(dF - expected_dF) == 0

    # Certified 80-dps arb evaluation for Planck-like parameters used in 2503.09599:
    # Om_m = 0.3066, Om_L = 1 - Om_m = 0.6934, z_rec = 1090, z_10 = 10
    Om = flint.arb("0.3066")
    OL = flint.arb(1) - Om
    c_ratio = OL / Om

    def t_tilde_scaled(a_lo: flint.arb, a_hi: flint.arb) -> flint.arb:
        # int_{a_lo}^{a_hi} da / (a sqrt(1 + c a^3))
        def F(ax: flint.arb) -> flint.arb:
            return -(flint.arb(2) / flint.arb(3)) * (flint.arb(1) / (c_ratio * ax**3).sqrt()).asinh()
        return F(a_hi) - F(a_lo)

    a_rec = flint.arb(1) / flint.arb(1091)
    a_10 = flint.arb(1) / flint.arb(11)
    a_0 = flint.arb(1)
    dt_rec_to_10_lcdm = t_tilde_scaled(a_rec, a_10)
    dt_10_to_0_lcdm = t_tilde_scaled(a_10, a_0)
    dt_10_to_0_eds = flint.arb(11).log()  # pure EdS MD: ln(11)
    dt_rec_to_10_eds = (flint.arb(1091) / flint.arb(11)).log()
    ratio_lcdm = (dt_rec_to_10_lcdm + dt_10_to_0_lcdm) / dt_rec_to_10_lcdm
    ratio_eds = (dt_rec_to_10_eds + dt_10_to_0_eds) / dt_rec_to_10_eds

    # Predicted B(z=0)/B(z=10) = ratio^(-alpha_B) for each ideal decay family
    damping_z10_to_z0 = {}
    for key in ["hosking_ideal_mhd", "saffman_ideal", "loitsyansky_batchelor_ideal", "helical_ideal"]:
        ab_rat = sp.Rational(family_table[key]["alpha_B"])
        ab_arb = flint.arb(int(ab_rat.p)) / flint.arb(int(ab_rat.q))
        b_rat_lcdm = ratio_lcdm ** (-ab_arb)
        b_rat_eds = ratio_eds ** (-ab_arb)
        damping_z10_to_z0[key] = {
            "B0_over_B10_lcdm": arb_str(b_rat_lcdm, 12),
            "frac_drop_lcdm": arb_str(flint.arb(1) - b_rat_lcdm, 10),
            "B0_over_B10_eds": arb_str(b_rat_eds, 12),
            "frac_drop_eds": arb_str(flint.arb(1) - b_rat_eds, 10),
        }

    # --- Part (c): Exact photon-drag dissipation redshift crossover (RD vs MD) ---
    # v_A^2 / L_phys^2 = alpha * H
    # v_A^2 propto (1+z), L_phys^-2 propto (1+z)^2 => LHS propto (B0/L0)^2 (1+z)^3
    # alpha propto (1+z)^4; H propto (1+z)^2 (RD) or (1+z)^(3/2) (MD)
    # Solve (B0/L0)^2 * Z^3 = Z^(4 + wH) where wH=2 (RD), 3/2 (MD)
    BL, Z, wH, nB = sp.symbols("BL Z w_H n_B", positive=True)
    sol_Z = sp.solve(sp.Eq(BL**2 * Z**3, Z**(4 + wH)), Z)[0]
    exp_RD = sp.simplify(sp.log(sol_Z.subs(wH, 2)) / sp.log(BL))
    exp_MD = sp.simplify(sp.log(sol_Z.subs(wH, sp.Rational(3, 2))) / sp.log(BL))
    assert exp_RD == sp.Rational(2, 3)
    assert exp_MD == sp.Rational(4, 5)
    # For spectral scaling B_0(L) propto L^(-(nB+3)/2), B0/L0 propto L^(-(nB+5)/2)
    z_L_exp_RD = sp.simplify(-exp_RD * (nB + 5) / 2)
    z_L_exp_MD = sp.simplify(-exp_MD * (nB + 5) / 2)
    assert z_L_exp_RD.subs(nB, 2) == sp.Rational(-7, 3)
    assert z_L_exp_RD.subs(nB, -3) == sp.Rational(-2, 3)
    assert z_L_exp_MD.subs(nB, 2) == sp.Rational(-14, 5)
    assert z_L_exp_MD.subs(nB, -3) == sp.Rational(-4, 5)

    r2_batch_RD = flint.arb(2) ** (flint.arb(7) / flint.arb(3))
    r2_si_RD = flint.arb(2) ** (flint.arb(2) / flint.arb(3))
    r2_batch_MD = flint.arb(2) ** (flint.arb(14) / flint.arb(5))
    r2_si_MD = flint.arb(2) ** (flint.arb(4) / flint.arb(5))

    # Audit Jedamzik, Abel & Ali-Haimoud (2023, arXiv:2312.11448) Table I Runs 2-6
    t1_runs = [
        {"run": 2, "L_kpc": "1.03", "B_ini_pG": "51.0", "B_fin_pG": "3.54", "z_diss": 1000},
        {"run": 3, "L_kpc": "0.713", "B_ini_pG": "121", "B_fin_pG": "2.77", "z_diss": 1500},
        {"run": 4, "L_kpc": "0.492", "B_ini_pG": "327", "B_fin_pG": "0.865", "z_diss": 3300},
        {"run": 5, "L_kpc": "0.339", "B_ini_pG": "827", "B_fin_pG": "0.627", "z_diss": 7850},
        {"run": 6, "L_kpc": "0.224", "B_ini_pG": "2093", "B_fin_pG": "0.738", "z_diss": 18700},
    ]
    run_checks = []
    for i in range(1, len(t1_runs)):
        prev_r, cur_r = t1_runs[i - 1], t1_runs[i]
        BL_ratio = (flint.arb(cur_r["B_ini_pG"]) / flint.arb(cur_r["L_kpc"])) / (
            flint.arb(prev_r["B_ini_pG"]) / flint.arb(prev_r["L_kpc"])
        )
        z_ratio_obs = flint.arb(cur_r["z_diss"]) / flint.arb(prev_r["z_diss"])
        z_ratio_RD = BL_ratio ** (flint.arb(2) / flint.arb(3))
        z_ratio_MD = BL_ratio ** (flint.arb(4) / flint.arb(5))
        eff_exp = z_ratio_obs.log() / BL_ratio.log()
        run_checks.append({
            "pair": f"{prev_r['run']}->{cur_r['run']}",
            "z_prev_to_cur": f"{prev_r['z_diss']}->{cur_r['z_diss']}",
            "BL_ratio": arb_str(BL_ratio, 8),
            "z_ratio_obs": arb_str(z_ratio_obs, 8),
            "z_ratio_pred_RD": arb_str(z_ratio_RD, 8),
            "z_ratio_pred_MD": arb_str(z_ratio_MD, 8),
            "eff_exponent_obs": arb_str(eff_exp, 8),
        })

    # --- Part (d): Exact BBN Delta N_eff upper bound & recombination c_s, c_A check (1804.06115) ---
    # At T_BBN ~ MeV: g_*(T) = 10.75 (photons 2 + e+- 7/2 + 3 nu 21/4), g_{*S}(T_BBN) = 10.75, g_{*S}(T_0) = 3.909...
    # Exact g_{*S,0} = 2 + (7/8)*2*3*(4/11) = 43/11 = 3.9090909...
    gS_bbn = sp.Rational(43, 4)  # 2 + 7/8*(4 + 6) = 2 + 35/4 = 43/4 = 10.75
    gS_0 = sp.Rational(43, 11)   # 2 + 7/8*6*(4/11) = 2 + 21/11 = 43/11
    # Ratio of rho_gamma(T)/rho_gamma(T0) * a^4 = (gS_0 / gS_bbn)^(4/3) (since T_bbn a_bbn = T_0 a_0 (gS_0/gS_bbn)^(1/3))
    # rho_B(T_bbn) / rho_gamma(T_bbn) = [B_0^2/(8pi) / rho_gamma,0] * (gS_bbn / gS_0)^(4/3)
    # Wait: T_bbn*a_bbn / (T_0*a_0) = (gS_0 / gS_bbn)^(1/3) => rho_gamma(T_bbn) a^4 = rho_gamma,0 * (gS_0/gS_bbn)^(4/3)
    # Check: at e+- annihilation, photons get HEATED so T_gamma*a INCREASES by (11/4)^(1/3):
    #   gS_bbn / gS_0 = (43/4) / (43/11) = 11/4! EXACT!
    #   Therefore rho_gamma(T_bbn) * a_bbn^4 = rho_gamma,0 * (4/11)^(4/3) < rho_gamma,0!
    #   So rho_B(T_bbn)/rho_gamma(T_bbn) = [rho_B,0 / rho_gamma,0] * (11/4)^(4/3)!
    #   And Delta N_eff = (8/7) * (11/4)^(4/3) * [rho_B(T_bbn)/rho_gamma(T_bbn)]
    #                   = (8/7) * (11/4)^(8/3) * [rho_B,0 / rho_gamma,0]!
    # Exact check: rho_B/rho_nu = (8/7)*(11/4)^(4/3) * (rho_B/rho_gamma) at T < m_e; before e+- annihilation T_nu = T_gamma so rho_B/rho_nu_1 = (8/7) * rho_B/rho_gamma!
    g_ratio = sp.simplify(gS_bbn / gS_0)
    assert g_ratio == sp.Rational(11, 4)

    # Exact CGS constants (CODATA 2018/2022 exact SI definitions)
    c_cgs = flint.arb("2.99792458e10")
    h_cgs = flint.arb("6.62607015e-27")
    hbar_cgs = h_cgs / (flint.arb(2) * flint.arb.pi())
    kB_cgs = flint.arb("1.380649e-16")
    T0_cmb = flint.arb("2.7255")
    mp_cgs = flint.arb("1.67262192369e-24")
    G_cgs = flint.arb("6.67430e-8")
    Mpc_cm = flint.arb("3.0856775814913673e24")

    # Exact present-day CMB energy density u_gamma,0 = (pi^2 / 15) * (kB T0)^4 / (hbar c)^3
    pi_arb = flint.arb.pi()
    u_gamma_0 = (pi_arb**2 / flint.arb(15)) * (kB_cgs * T0_cmb)**4 / (hbar_cgs * c_cgs)**3
    # B_gamma_0 = sqrt(8 * pi * u_gamma,0)
    B_gamma_0 = (flint.arb(8) * pi_arb * u_gamma_0).sqrt()
    # Before e+- annihilation (T_BBN ~ 1 MeV), T_nu = T_gamma, so 1 neutrino species has (7/8) * u_gamma(T_BBN).
    # Thus Delta N_eff = (8/7) * u_B(T_BBN)/u_gamma(T_BBN) = (8/7) * (11/4)^(4/3) * (B_0 / B_gamma_0)^2.
    # (Wait: note rho_B scales as a^-4; after e+- annih u_gamma*a^4 rises by (11/4)^(4/3), so u_B(T_bbn)/u_gamma(T_bbn) = (11/4)^(4/3)*u_B0/u_gamma0!)
    conv_dneff = (flint.arb(8) / flint.arb(7)) * (flint.arb(11) / flint.arb(4)) ** (flint.arb(4) / flint.arb(3))
    B0_bbn_02 = B_gamma_0 * (flint.arb("0.2") / conv_dneff).sqrt()
    B0_bbn_05 = B_gamma_0 * (flint.arb("0.5") / conv_dneff).sqrt()
    # Also note rho_B/rho_gamma <= 0.1 at BBN (Durrer-Neronov / Grasso-Rubinstein benchmark):
    B0_bbn_r01 = B_gamma_0 * (flint.arb("0.1") / ((flint.arb(11) / flint.arb(4)) ** (flint.arb(4) / flint.arb(3)))).sqrt()

    # Verify Jedamzik-Saveliev (1804.06115) sound speed c_s and Alfven speed c_A at z=1090
    Yp = flint.arb("0.245")
    mu_inv = flint.arb(2) * (flint.arb(1) - Yp) + flint.arb(2) * (Yp / flint.arb(4))  # H+ + He+
    cs_1090_kms = (kB_cgs * T0_cmb * flint.arb(1091) * mu_inv / mp_cgs).sqrt() / flint.arb("1e5")
    H0_cgs = flint.arb("67.0") * flint.arb("1e5") / Mpc_cm
    rho_c0 = flint.arb(3) * H0_cgs**2 / (flint.arb(8) * pi_arb * G_cgs)
    # omega_b = Omega_b h^2 = 0.0222 => Omega_b = 0.0222 / 0.67^2
    rho_b0 = (flint.arb("0.0222") / flint.arb("0.67")**2) * rho_c0
    cA_1090_kms_at_003nG = (flint.arb("0.03e-9") * flint.arb(1091).sqrt() / (flint.arb(4) * pi_arb * rho_b0).sqrt()) / flint.arb("1e5")

    return {
        "theorem": "T2_mhd_decay_reconnection_lcdm_damping_drag_bbn",
        "universal_exponents_formula": {
            "alpha_lambda": str(a_lam),
            "alpha_B": str(a_B),
            "alpha_EM": str(a_EM),
            "B_vs_lambda_slope": str(traj_slope),
        },
        "decay_families": family_table,
        "hall_mhd_hosking": {
            "alpha_lambda": str(a_lam_hall),
            "alpha_B": str(a_B_hall),
            "alpha_EM": str(2 * a_B_hall),
        },
        "lcdm_damping_z10_to_z0": {
            "Omega_m": "0.3066",
            "z_rec": 1090,
            "dt_tilde_rec_to_10_lcdm": arb_str(dt_rec_to_10_lcdm, 14),
            "dt_tilde_10_to_0_lcdm": arb_str(dt_10_to_0_lcdm, 14),
            "dt_tilde_10_to_0_eds": arb_str(dt_10_to_0_eds, 14),
            "time_ratio_lcdm": arb_str(ratio_lcdm, 14),
            "time_ratio_eds": arb_str(ratio_eds, 14),
            "families": damping_z10_to_z0,
            "jpa_2503_09599_claimed_drop": "0.17",
        },
        "photon_drag_crossover": {
            "RD_exponent_BL": str(exp_RD),
            "MD_exponent_BL": str(exp_MD),
            "batchelor_L_half_factor_RD": arb_str(r2_batch_RD, 14),
            "scale_inv_L_half_factor_RD": arb_str(r2_si_RD, 14),
            "batchelor_L_half_factor_MD": arb_str(r2_batch_MD, 14),
            "scale_inv_L_half_factor_MD": arb_str(r2_si_MD, 14),
            "jaah_2312_11448_table1_checks": run_checks,
        },
        "bbn_upper_bounds_arb80": {
            "gS_ratio_exact": str(g_ratio),
            "u_gamma_0_erg_cm3": arb_str(u_gamma_0, 15),
            "B_gamma_0_uG": arb_str(B_gamma_0 * flint.arb("1e6"), 15),
            "B0_max_dNeff_0p2_uG": arb_str(B0_bbn_02 * flint.arb("1e6"), 15),
            "B0_max_dNeff_0p5_uG": arb_str(B0_bbn_05 * flint.arb("1e6"), 15),
            "B0_max_rhoB_over_rhog_0p1_uG": arb_str(B0_bbn_r01 * flint.arb("1e6"), 15),
        },
        "js_1804_06115_plasma_speeds_z1090": {
            "cs_kms_computed": arb_str(cs_1090_kms, 10),
            "cs_kms_paper": "6.33",
            "cA_kms_at_0p03nG_computed": arb_str(cA_1090_kms_at_003nG, 10),
            "cA_kms_paper": "4.34",
        },
    }


def main() -> None:
    res = compute_theorem_2()
    OUT.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(
        "T2_OK "
        f"hosking_drop_lcdm={res['lcdm_damping_z10_to_z0']['families']['hosking_ideal_mhd']['frac_drop_lcdm'][:8]} "
        f"B_bbn(0.2)={res['bbn_upper_bounds_arb80']['B0_max_dNeff_0p2_uG'][:8]}uG"
    )


if __name__ == "__main__":
    main()
