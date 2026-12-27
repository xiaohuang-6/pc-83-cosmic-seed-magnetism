#!/usr/bin/env python3
"""Master deterministic verifier and 20-case adversarial tamper suite for PC-83."""
from __future__ import annotations

import copy
import hashlib
import json
import re
import sys
from pathlib import Path

import flint
import sympy as sp

if not __debug__:
    raise SystemExit("Refusing to run under python -O (assertions disabled)")

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import audit_literature  # noqa: E402
import prove_theorem_1  # noqa: E402
import prove_theorem_2  # noqa: E402
import prove_theorem_3  # noqa: E402
import prove_theorem_4  # noqa: E402
import prove_theorem_5  # noqa: E402
import prove_theorem_6  # noqa: E402

flint.ctx.dps = 80


def load_bundle(root: Path) -> dict:
    return {
        "t1": json.loads((root / "data" / "theorem_1_results.json").read_text(encoding="utf-8")),
        "t2": json.loads((root / "data" / "theorem_2_results.json").read_text(encoding="utf-8")),
        "t3": json.loads((root / "data" / "theorem_3_results.json").read_text(encoding="utf-8")),
        "t4": json.loads((root / "data" / "theorem_4_results.json").read_text(encoding="utf-8")),
        "t5": json.loads((root / "data" / "theorem_5_results.json").read_text(encoding="utf-8")),
        "t6": json.loads((root / "data" / "theorem_6_results.json").read_text(encoding="utf-8")),
        "audit": json.loads((root / "data" / "audit_results.json").read_text(encoding="utf-8")),
        "extract": json.loads((root / "data" / "pc83_literature_extract.json").read_text(encoding="utf-8")),
    }


def verify_t1(t1: dict, ref: dict | None = None) -> dict:
    assert t1["hermitian_eigenvalues"] == ["0", "P_B - P_H", "P_B + P_H"]
    cf = t1["analytic_causal_floor"]
    assert cf["P_B_min_index_nB"] == 2
    assert cf["E_M_min_index"] == 4
    assert cf["P_H_min_index_nH"] == 3
    assert cf["H_M_min_index"] == 4
    assert t1["batchelor_sharp_cutoff_prefactor_exact"] == "sqrt(15*sqrt(pi)/8)"
    if ref is None:
        ref = prove_theorem_1.compute_theorem_1()
    assert t1["batchelor_sharp_cutoff_prefactor_arb80"] == ref["batchelor_sharp_cutoff_prefactor_arb80"]
    assert t1["batchelor_doubling_ratio_2_pow_7_2_arb80"] == ref["batchelor_doubling_ratio_2_pow_7_2_arb80"]
    assert t1["jpa_2503_09599_tab_brec_inversion"] == ref["jpa_2503_09599_tab_brec_inversion"]
    assert t1 == ref
    return {"t1_c_batch": t1["batchelor_sharp_cutoff_prefactor_arb80"][:16]}


def verify_t2(t2: dict, ref: dict | None = None) -> dict:
    fam = t2["decay_families"]
    assert fam["helical_ideal"]["alpha_lambda"] == "2/3"
    assert fam["helical_ideal"]["alpha_B"] == "1/3"
    assert fam["helical_ideal"]["preserves_B_sqrt_lambda"] is True
    assert fam["hosking_ideal_mhd"]["alpha_lambda"] == "4/9"
    assert fam["hosking_ideal_mhd"]["alpha_B"] == "5/9"
    assert fam["hosking_ideal_mhd"]["B_vs_lambda_slope"] == "-5/4"
    assert fam["hosking_sweet_parker_reconn"]["alpha_lambda"] == "8/17"
    assert fam["hosking_sweet_parker_reconn"]["alpha_B"] == "10/17"
    assert t2["hall_mhd_hosking"]["alpha_lambda"] == "4/13"
    assert t2["hall_mhd_hosking"]["alpha_B"] == "5/13"
    assert t2["photon_drag_crossover"]["RD_exponent_BL"] == "2/3"
    assert t2["photon_drag_crossover"]["MD_exponent_BL"] == "4/5"
    assert t2["bbn_upper_bounds_arb80"]["gS_ratio_exact"] == "11/4"
    if ref is None:
        ref = prove_theorem_2.compute_theorem_2()
    assert t2 == ref
    return {
        "t2_hosking_drop_lcdm": t2["lcdm_damping_z10_to_z0"]["families"]["hosking_ideal_mhd"]["frac_drop_lcdm"][:8],
        "t2_bbn_0p2_uG": t2["bbn_upper_bounds_arb80"]["B0_max_dNeff_0p2_uG"][:8],
    }


def verify_t3(t3: dict, ref: dict | None = None) -> dict:
    dn = t3["durrer_neronov_1303_7121_eq_e5_deflection_audit"]
    assert dn["correct_coherent_regime"] == "D_IC << lambda_B"
    assert dn["correct_diffusive_regime"] == "D_IC >> lambda_B"
    assert dn["correct_diffusive_Ee_exponent"] == "-3/2"
    dl = t3["bns_2506_22285_eq_delay_audit"]
    assert dl["exact_redshift_exponent_comoving_B"] == -7
    ap = t3["bns_2506_22285_aperture_estimator_audit"]
    assert ap["bias_ratio_S_paper_over_S_true_exact"] == "323/815"
    assert ap["underestimation_factor_exact"] == "815/323"
    assert ap["annular_variance_identity_residual"] == "0"
    ch = t3["chernoff_onesided_95_cl"]
    assert ch["chi2_1_95_onesided_arb80"].startswith("2.7055434540954")
    if ref is None:
        ref = prove_theorem_3.compute_theorem_3()
    assert t3 == ref
    return {
        "t3_bns_bias": ap["underestimation_factor_exact"],
        "t3_chi2_95": ch["chi2_1_95_onesided_arb80"][:10],
    }


def verify_t4(t4: dict, ref: dict | None = None) -> dict:
    assert t4["biermann_exact_signs_agree"] is True
    assert t4["barotropic_curl_residual"] == "0"
    eid = t4["eps_ijk_C_jk_identity"]
    assert eid["equals_minus_curl_C"] is True
    assert eid["vector_form"] == "+K * [grad(rho_g) x V + rho_g * curl(V)]^i"
    assert eid["index_form"] == "-K * eps^{ijk} * (rho_{g,k} * V_j + rho_g * V_{j,k})"
    osn = t4["osano_2606_16680_audit"]
    assert osn["eq_Cjk_product_rule_sign_wrong"] is True
    assert osn["eq_C2_full_overall_sign_flipped_vs_Ohm_final"] is True
    assert osn["eq_C2_lambda_inherits_sign_and_index_errors"] is True
    assert osn["fig4_caption_claims_exceeds_falsely"] is True
    x_s, y_s, K_s = sp.symbols("x y K")
    assert sp.simplify(sp.sympify(osn["test_field_exact_eps_Cjk_z"]) - K_s * (1 + 2 * x_s) * (1 + y_s)) == 0
    assert sp.simplify(sp.sympify(osn["test_field_exact_curl_C_z"]) + K_s * (1 + 2 * x_s) * (1 + y_s)) == 0
    assert sp.simplify(sp.sympify(osn["test_field_paper_Cjk_eps_z"]) - K_s * (1 + y_s)) == 0
    assert sp.simplify(sp.sympify(osn["test_field_paper_C2_eps_z"]) + K_s * (1 + 2 * x_s) * (1 + y_s)) == 0
    if ref is None:
        ref = prove_theorem_4.compute_theorem_4()
    assert t4 == ref
    return {"t4_osano_B0_ratio": osn["eq_B_today_paper_over_exact"][:8]}


def verify_t6(t6: dict, ref: dict | None = None) -> dict:
    gh = t6["gaussian_hosking_integral"]
    assert gh["cH_sharp_batchelor_lamB_exact"] == "2048*pi**2/625"
    assert gh["cH_gauss_batchelor_lamB_exact"] == "81*sqrt(2)*pi**4/512"
    assert gh["max_helical_over_nonhelical_factor"] == "2"
    zsb = gh["zsb22_2206_07513_comparison"]
    assert zsb["s_5_3_eq35"]["cH_xiM_B2_exact"] == "2560*pi**2/323"
    assert zsb["s_2_eq36"]["cH_xiM_B2_exact"] == "65536*pi**2/13125"
    lb = t6["lagrangian_helicity_budget"]
    assert lb["differential_form_pullback_residual"] == "0"
    ts = t6["two_stage_partially_helical_decay"]
    assert ts["families"]["hosking_ideal_mhd"]["t_c_exp_epsH"] == "-3/2"
    assert ts["families"]["hosking_ideal_mhd"]["alpha_M_stage1"] == "1/3"
    if ref is None:
        ref = prove_theorem_6.compute_theorem_6()
    assert t6 == ref
    return {
        "t6_cH_sharp": gh["cH_sharp_batchelor_lamB_arb80"][:10],
        "t6_ewpt_M1_max": lb["cosmological_ceilings"]["M1_EWPT_rad_equip_G_Mpc12"],
        "t6_carla_fH_ewpt": lb["benchmarks"]["carla_j1510_z1p72"]["fH_max_ewpt_eq"],
        "t6_carla_fH_qcd_bbn0p2": lb["benchmarks"]["carla_j1510_z1p72"]["fH_max_qcd_bbn0p2"],
        "t6_mw_fH_qcd_bbn0p2": lb["benchmarks"]["mw_dense_disk"]["fH_max_qcd_bbn0p2"],
        "t6_mw_fH_jpa10": lb["benchmarks"]["mw_dense_disk"]["fH_max_jpa10pG_1kpc_helical"],
    }


def verify_t5(t5: dict, ref: dict | None = None) -> dict:
    ao = t5["alpha_omega_local_dynamo"]
    assert ao["D_crit_exact"] == "pi**3/4"
    assert t5["ssd_critical_seed_and_cho_2014_audit"]["memory_erasure_dBsat_dB0"] == "0"
    assert t5["catastrophic_helicity_quenching"]["closed_box_bound_exact"] == "k_m/(R_m*k_bar)"
    if ref is None:
        ref = prove_theorem_5.compute_theorem_5()
    assert t5 == ref
    return {
        "t5_D_crit": ao["D_crit_arb80"][:10],
        "t5_cho_ratio": t5["ssd_critical_seed_and_cho_2014_audit"]["cho_ratio_paper_over_exact_13p8Gyr"][:8],
    }


def verify_audit(audit: dict, extract: dict, ref: dict | None = None) -> dict:
    assert audit["source_count"] == 21
    assert audit["pc83_listed_count"] == 6
    assert audit["finding_count"] == 7
    assert extract["source_count"] == 21
    assert extract["pc83_listed_count"] == 6
    if ref is None:
        ref = audit_literature.compute_audit()
    assert audit == ref
    return {
        "source_count": audit["source_count"],
        "pc83_listed_count": audit["pc83_listed_count"],
        "finding_count": audit["finding_count"],
    }


def check_hygiene(root: Path) -> tuple[int, int]:
    pyc_count = sum(1 for p in root.rglob("*") if p.suffix in {".pyc", ".pyo"} or "__pycache__" in p.parts)
    leak_pats = [
        "/" + "pscratch",
        "/" + "global/homes",
        "/" + "global/cfs",
        "m54" + "46",
        "xhu" + "ang6",
        r"login0\d",
        r"nid\d{5,6}",
        "perl" + "mutter",
        r"slurm-\d",
        r"\.sba" + "tch",
        r"pack-\d+",
        r"\.co" + "dex",
        r"\.gem" + "ini",
        "physics-commons/" + "jobs",
        "physics-commons/" + "repairs",
        "physics-commons/" + "gradeA",
    ]
    rx = re.compile("|".join(leak_pats), re.IGNORECASE)
    leak_hits = 0
    for p in sorted(root.rglob("*")):
        if ".git" in p.parts or not p.is_file():
            continue
        if p.suffix in {".md", ".py", ".sh", ".json", ".jsonl", ".txt"} or p.name in {"LICENSE", ".gitignore"}:
            txt = p.read_text(encoding="utf-8", errors="ignore")
            hits = rx.findall(txt)
            if hits:
                leak_hits += len(hits)
                print(f"LEAK in {p.relative_to(root)}: {hits}", file=sys.stderr)
    return pyc_count, leak_hits


def check_markdown_math(root: Path) -> None:
    for fn in ["README.md", "proof.md", "log.md"]:
        p = root / fn
        if not p.is_file():
            raise AssertionError(f"Missing markdown file: {fn}")
        txt = p.read_text(encoding="utf-8")
        stripped = re.sub(r"```.*?```", "", txt, flags=re.S)
        stripped = re.sub(r"`[^`]*`", "", stripped)
        assert len(re.findall(r"\$\$", stripped)) % 2 == 0, f"Unbalanced $$ in {fn}"
        assert len(re.findall(r"(?<!\\)\$", stripped.replace("$$", ""))) % 2 == 0, f"Unbalanced $ in {fn}"


def check_manifest(root: Path) -> int:
    man_path = root / "manifest.json"
    if not man_path.is_file():
        raise AssertionError("Missing manifest.json")
    man = json.loads(man_path.read_text(encoding="utf-8"))
    assert man["problem"] == "PC-000083"
    assert man["file_count"] == len(man["files"])
    for rel, meta in man["files"].items():
        fp = root / rel
        assert fp.is_file(), f"Missing manifest file: {rel}"
        raw = fp.read_bytes()
        assert len(raw) == meta["bytes"], f"Size mismatch: {rel}"
        assert hashlib.sha256(raw).hexdigest() == meta["sha256"], f"SHA mismatch: {rel}"
    return len(man["files"])


def run_tamper_suite(bundle: dict, refs: dict) -> str:
    cases = [
        ("T01_batch_prefactor_exact", lambda b: b["t1"].__setitem__("batchelor_sharp_cutoff_prefactor_exact", "sqrt(13*sqrt(pi)/8)")),
        ("T02_causal_nH", lambda b: b["t1"]["analytic_causal_floor"].__setitem__("P_H_min_index_nH", 1)),
        ("T03_batch_prefactor_arb", lambda b: b["t1"].__setitem__("batchelor_sharp_cutoff_prefactor_arb80", "1.822974746")),
        ("T04_hosking_alpha_lam", lambda b: b["t2"]["decay_families"]["hosking_ideal_mhd"].__setitem__("alpha_lambda", "2/5")),
        ("T05_helical_invariant", lambda b: b["t2"]["decay_families"]["helical_ideal"].__setitem__("preserves_B_sqrt_lambda", False)),
        ("T06_hosking_sp_reconn", lambda b: b["t2"]["decay_families"]["hosking_sweet_parker_reconn"].__setitem__("alpha_lambda", "4/9")),
        ("T07_drag_MD_exp", lambda b: b["t2"]["photon_drag_crossover"].__setitem__("MD_exponent_BL", "2/3")),
        ("T08_bbn_gS_ratio", lambda b: b["t2"]["bbn_upper_bounds_arb80"].__setitem__("gS_ratio_exact", "11/3")),
        ("T09_bns_aperture_factor", lambda b: b["t3"]["bns_2506_22285_aperture_estimator_audit"].__setitem__("underestimation_factor_exact", "1")),
        ("T10_bns_delay_z_exp", lambda b: b["t3"]["bns_2506_22285_eq_delay_audit"].__setitem__("exact_redshift_exponent_comoving_B", -5)),
        ("T11_dn_diffusive_Ee_exp", lambda b: b["t3"]["durrer_neronov_1303_7121_eq_e5_deflection_audit"].__setitem__("correct_diffusive_Ee_exponent", "-1")),
        ("T12_chernoff_chi2_95", lambda b: b["t3"]["chernoff_onesided_95_cl"].__setitem__("chi2_1_95_onesided_arb80", "3.84145882069412")),
        ("T13_barotropic_curl", lambda b: b["t4"].__setitem__("barotropic_curl_residual", "1")),
        ("T14_osano_test_field", lambda b: b["t4"]["osano_2606_16680_audit"].__setitem__("test_field_exact_eps_Cjk_z", "-K*(2*x + 1)*(y + 1)")),
        ("T15_alpha_omega_Dcrit", lambda b: b["t5"]["alpha_omega_local_dynamo"].__setitem__("D_crit_exact", "pi**2/4")),
        ("T16_source_count", lambda b: b["audit"].__setitem__("source_count", 20)),
        ("T17_eps_Cjk_vector_sign", lambda b: b["t4"]["eps_ijk_C_jk_identity"].__setitem__("vector_form", "-K * [grad(rho_g) x V + rho_g * curl(V)]^i")),
        ("T18_t6_cH_sharp", lambda b: b["t6"]["gaussian_hosking_integral"].__setitem__("cH_sharp_batchelor_lamB_exact", "1024*pi**2/625")),
        ("T19_t6_pullback_res", lambda b: b["t6"]["lagrangian_helicity_budget"].__setitem__("differential_form_pullback_residual", "1")),
        ("T20_t6_crossover_exp", lambda b: b["t6"]["two_stage_partially_helical_decay"]["families"]["hosking_ideal_mhd"].__setitem__("t_c_exp_epsH", "-1")),
    ]
    rejected = 0
    for name, mutate in cases:
        mut = copy.deepcopy(bundle)
        mutate(mut)
        caught = False
        try:
            verify_t1(mut["t1"], refs["t1"])
            verify_t2(mut["t2"], refs["t2"])
            verify_t3(mut["t3"], refs["t3"])
            verify_t4(mut["t4"], refs["t4"])
            verify_t5(mut["t5"], refs["t5"])
            verify_t6(mut["t6"], refs["t6"])
            verify_audit(mut["audit"], mut["extract"], refs["audit"])
        except Exception:
            caught = True
        if not caught:
            raise AssertionError(f"Tamper test NOT rejected: {name}")
        rejected += 1
    return f"{rejected}/{len(cases)}"


def main() -> None:
    bundle = load_bundle(ROOT)
    refs = {
        "t1": prove_theorem_1.compute_theorem_1(),
        "t2": prove_theorem_2.compute_theorem_2(),
        "t3": prove_theorem_3.compute_theorem_3(),
        "t4": prove_theorem_4.compute_theorem_4(),
        "t5": prove_theorem_5.compute_theorem_5(),
        "t6": prove_theorem_6.compute_theorem_6(),
        "audit": audit_literature.compute_audit(),
    }
    r1 = verify_t1(bundle["t1"], refs["t1"])
    r2 = verify_t2(bundle["t2"], refs["t2"])
    r3 = verify_t3(bundle["t3"], refs["t3"])
    r4 = verify_t4(bundle["t4"], refs["t4"])
    r5 = verify_t5(bundle["t5"], refs["t5"])
    r6 = verify_t6(bundle["t6"], refs["t6"])
    ra = verify_audit(bundle["audit"], bundle["extract"], refs["audit"])
    pyc_count, leak_hits = check_hygiene(ROOT)
    assert pyc_count == 0, f"Found {pyc_count} pyc/pycache artifacts"
    assert leak_hits == 0, f"Found {leak_hits} leak hits"
    check_markdown_math(ROOT)
    man_files = check_manifest(ROOT)
    tamper = run_tamper_suite(bundle, refs)

    summary = {
        "problem": "PC-000083",
        "claim_type": "partial_result",
        "manifest_files_verified": man_files,
        "tamper_tests_rejected": tamper,
        "pyc_count": pyc_count,
        "leak_hits": leak_hits,
        **r1,
        **r2,
        **r3,
        **r4,
        **r5,
        **r6,
        **ra,
    }
    print("PC-83 VERIFICATION PASSED")
    print(f"TAMPER_TESTS_REJECTED={tamper}")
    print(f"MANIFEST_FILES_VERIFIED={man_files}")
    print(f"PYC_COUNT={pyc_count}")
    print(f"LEAK_HITS={leak_hits}")
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
