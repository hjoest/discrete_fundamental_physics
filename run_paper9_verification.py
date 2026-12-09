#!/usr/bin/env python3
"""Zero-dependency verification suite for Companion Paper IX:
Non-Supersymmetric 2I Supertrace Finiteness, Simplicial Betti Hierarchies,
Induced Gravity, and Two-Loop R[Sigma(216)] WIMP-Multiplet Unification on (P, G_*, Z, <_Z).
"""
from __future__ import annotations

import math

from src.hierarchy_and_thresholds import (
    audit_delta27_quartic_koide_nogo,
    audit_wimp_multiplet_unification_and_portal,
    compute_sakharov_induced_gravity_bracket,
    verify_2i_antipodal_supertrace_and_gw,
    verify_simplicial_betti_hierarchies,
)


def main() -> None:
    print("=" * 80)
    print("EXPERIMENT 1: NON-SUSY 2I ANTIPODAL SUPERTRACE FINITENESS & GW SUM RULE")
    print("=" * 80)
    e1 = verify_2i_antipodal_supertrace_and_gw(max_k=8)
    print(f"  2I 12_a Cayley distance dist(+I_2, -I_2) = {e1['antipodal_dist']} "
          f"(minimal geodesics = {e1['antipodal_geodesics']})")
    for row in e1["rows"]:
        print(f"    k = {row['k']}:  Tr(Delta^k) = {row['tr']:11.6f}   STr(Delta^k) = {row['str']:+.12e}")
    print(f"  Exact analytical k=5 STr = -5/864 = {e1['exact_str_k5']:+.12e}")
    print(f"  Massless GW scalar mass benchmark: M_S(4 dof) = {e1['m_gw_4_gev']:.1f} GeV, "
          f"M_S(7 dof) = {e1['m_gw_7_gev']:.1f} GeV (vs M_A0 = 2462.1 GeV)")
    print(f"  Residual little hierarchy (v_ew / M_A0)^2 = {e1['little_hierarchy_ratio']:.5f} (~1.0%)")

    assert e1["antipodal_dist"] == 5
    assert e1["antipodal_geodesics"] == 12
    for k in range(5):
        assert abs(e1["rows"][k]["str"]) < 1e-14, f"Expected STr=0 at k={k}"
    assert abs(e1["rows"][5]["str"] - (-5.0 / 864.0)) < 1e-14
    print("  [PASS] Experiment 1 verified.\n")

    print("=" * 80)
    print("EXPERIMENT 2: AXIOM 2.2 SIMPLICIAL BETTI-WEIGHT HIERARCHIES & K_4 CHECK")
    print("=" * 80)
    print(f"  {'Complex Gamma':<28s} {'V':>3s} {'E':>3s} {'b1':>3s} {'|G_3|^-b1':>13s} {'|G_*|^-b1':>13s}")
    for row in (e2 := verify_simplicial_betti_hierarchies())["table"]:
        print(f"  {row['name']:<28s} {row['V']:>3d} {row['E']:>3d} {row['b1']:>3d} "
              f"{row['g3_weight']:>13.4e} {row['gstar_weight']:>13.4e}")
    print(f"  Brute-force K_4 on S_3 (46,656 states): flat = {e2['k4_s3_flat_count']}, "
          f"P_flat = {e2['k4_s3_p_flat']:.8f} vs 6^-3 = {e2['k4_s3_exact']:.8f} (err = {e2['k4_s3_err']:.2e})")
    print(f"  4-simplex Delta_4 (b1=6): (1/2)|G_3|^-6 = {e2['alpha_g_delta4_half']:.4e} "
          f"vs alpha_G(m_p) = {e2['alpha_g_exp']:.4e} ({e2['alpha_g_rel_err']*100:+.2f}%)")
    print(f"  2-loop vacuum bubble (b1=2): E_Lambda = M_Z |G_*|^-2 = {e2['e_lam_mev']:.3f} meV")

    assert e2["k4_s3_flat_count"] == 216
    assert e2["k4_s3_err"] < 1e-15
    assert abs(e2["alpha_g_rel_err"]) < 0.015
    assert abs(e2["e_lam_mev"] - 2.299) < 0.01
    print("  [PASS] Experiment 2 verified.\n")

    print("=" * 80)
    print("EXPERIMENT 3: SAKHAROV INDUCED GRAVITY BRACKET ON R[G_3]^2")
    print("=" * 80)
    e3 = compute_sakharov_induced_gravity_bracket()
    print(f"  Target Paper I ratio: M_Pl / Lambda = {e3['target_ratio']:.4e} "
          f"((M_Pl/Lambda)^2 = {e3['target_sq']:.4e})")
    print(f"  Exact identity: 128 (m_p / M_Z)^2 |G_3|^2 = {e3['exact_identity_sq']:.4e}")
    for row in e3["rows"]:
        print(f"  {row['label']:<30s}  min={row['m_pl_over_lam_min']:.3e} ({row['ratio_min']:.3f}x), "
              f"conf={row['m_pl_over_lam_conf']:.3e} ({row['ratio_conf']:.3f}x)")

    pair_g3 = e3["rows"][2]
    single_gstar = e3["rows"][1]
    assert single_gstar["ratio_min"] < 0.01
    assert pair_g3["ratio_conf"] < 1.0 < pair_g3["ratio_min"]
    print("  [PASS] Experiment 3 verified.\n")

    print("=" * 80)
    print("EXPERIMENT 4: TWO-LOOP R[Sigma(216)] WIMP-MULTIPLET UNIFICATION & HIGGS PORTAL")
    print("=" * 80)
    e4 = audit_wimp_multiplet_unification_and_portal(n_steps=600)
    print(f"  |Sigma(216)| = {e4['sigma216_order']}, Wedderburn blocks = {e4['sigma216_blocks']}")
    print(f"  {'Model (2.462 TeV)':<36s} {'aU^-1':>5s} {'Upward (a1,a2,a3)@Lam':>22s} {'sprd':>5s} "
          f"{'sin2_tW':>8s} {'alpha_s':>8s} {'a_em^-1':>8s} {'R_bare':>6s} {'R_Ax12':>6s}")
    for r in e4["unif_rows"]:
        triple = f"({r['a1_lam']:.2f},{r['a2_lam']:.2f},{r['a3_lam']:.2f})"
        print(f"  {r['name']:<36s} {r['aU_inv']:>5.2f} {triple:>22s} {r['spread']:>5.2f} "
              f"{r['sin2']:>8.5f} {r['alpha_s']:>8.5f} {r['alpha_em0']:>8.3f} {r['R_de']:>6.3f} {r['R_de_rw']:>6.3f}")

    print("\n  Coupled 2-loop Higgs Criticality & WIMP Portal Scan (Case 8 multiplet):")
    print(f"  {'lam_HP(M_DM)':>12s} {'lHP(M_fl)':>10s} {'m_h0(crit)':>11s} {'lam(M_fl)@125':>14s} "
          f"{'Omega h^2(1ch)':>14s} {'sigma_SI(cm^2)':>15s} {'vs LZ':>7s}")
    for r in e4["portal_rows"]:
        print(f"  {r['lam_hp0']:>12.3f} {r['lhp_fl']:>10.3f} {r['mh_crit_gev']:>10.2f}G {r['lam_fl_at_125']:>+14.5f} "
              f"{r['omega_h2_single_ch']:>14.4f} {r['sigma_si_cm2']:>15.3e} {r['lz_ratio']:>6.2f}x")

    u_c1 = e4["unif_rows"][1]
    u_c4 = e4["unif_rows"][2]
    u_c8 = e4["unif_rows"][3]
    assert u_c1["spread"] > 2.0 and u_c1["sin2"] > 0.240
    assert u_c4["spread"] < 0.85
    assert u_c8["spread"] < 0.10
    assert abs(u_c8["sin2"] - 0.23122) < 0.0005
    assert abs(u_c8["alpha_s"] - 0.11800) < 0.0006
    assert abs(u_c8["alpha_em0"] - 137.0360) < 0.02
    assert abs(u_c8["R_de_rw"] - 1.653) < 0.02
    p0 = e4["portal_rows"][0]
    p425 = e4["portal_rows"][-1]
    assert abs(p0["mh_crit_gev"] - 124.10) < 0.5 and p0["lam_fl_at_125"] > 0.0
    assert p425["mh_crit_gev"] < 115.0
    print("  [PASS] Experiment 4 verified.\n")

    print("=" * 80)
    print("EXPERIMENT 5: RENORMALIZABLE Delta(27)_f QUARTIC TRIPLET KOIDE NO-GO")
    print("=" * 80)
    e5 = audit_delta27_quartic_koide_nogo(seed=27)
    print(f"  I_4 Delta(27)_f invariance errors: u_f = {e5['i4_err_uf']:.2e}, v_f = {e5['i4_err_vf']:.2e}")
    for r in e5["rows"]:
        m = r["moduli"]
        print(f"    {r['label']:<30s}: |phi| = ({m[0]:.4f}, {m[1]:.4f}, {m[2]:.4f})  Q = {r['Q']:.5f}")
    em = e5["exp_moduli"]
    print(f"    {'Physical charged leptons':<30s}: |phi| = ({em[0]:.4f}, {em[1]:.4f}, {em[2]:.4f})  Q = {e5['exp_Q']:.5f}")

    assert e5["i4_err_uf"] < 1e-14 and e5["i4_err_vf"] < 1e-14
    for r in e5["rows"]:
        assert abs(r["Q"] - 1.0) < 1e-3 or abs(r["Q"] - (1.0 / 3.0)) < 1e-3
    assert abs(e5["exp_Q"] - (2.0 / 3.0)) < 1e-4
    print("  [PASS] Experiment 5 verified.\n")

    print("ALL PAPER IX HIERARCHY, SUPERTRACE, AND WIMP-MULTIPLET VERIFICATIONS PASSED.")


if __name__ == "__main__":
    main()
