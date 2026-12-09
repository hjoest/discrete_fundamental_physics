#!/usr/bin/env python3
"""Complete zero-dependency verification suite for Companion Paper VII:
Non-Perturbative Gauge-Higgs-Fermion Dynamics, Aperiodic Brickwork Quantum Walks,
Two-Loop Flavon-Higgs Running, and Bound-State QCD on (P, G_*, Z, <_Z).

Verifies all theorems and six numerical experiments in docs/paper7.tex:
  1. Aperiodic 4D 600-cell quasicrystal patch (E_8 -> H_4^par + H_4^perp), Vizing edge
     coloring, exact unitarity and local Sigma(216 x 3) gauge invariance of the brickwork
     QCA, plus d > 1 two-fermion Z(2I) local swap-sign anticommutation, braiding, and Pauli
     exclusion.
  2. Dynamical radial symmetry breaking (0 -> v_H > 0) on the 3D 2I 12_a-shell Brillouin
     zone via the discrete 1-loop Coleman-Weinberg effective potential and real-time rolling
     from r(0) = 1e-4 to v_H > 0.
  3. Exact finite-group spectral gaps Delta E_min(2I) and Delta E_min(Sigma(216 x 3)), and
     Migdal-Kadanoff character RG comparison of 2I vs. SU(2) across bare couplings beta.
  4. Full coupled 2-loop Machacek-Vaughn gauge + N_H = 1 -> 2 -> 18 flavon-Higgs Yukawa
     running from Lambda to M_Z (honest comparison of 1-loop vs. 2-loop R_{d/e}, alpha_s,
     sin^2 theta_W, alpha_em^{-1}, Lambda_QCD^(5)), plus 1-loop/2-loop radiative Strong-CP
     Delta(theta_bar_QCD) audit.
  5. Exact 648-element Sigma(216 x 3) vs. continuous SU(3) Wilson area-law string tensions
     sigma_3(beta), sigma_8(beta), Casimir scaling, and bulk freezing crossover beta_f(Sigma).
  6. Gauge-invariant Sigma(216 x 3) color-singlet meson spectroscopy via exact Jacobi
     diagonalization, 3-quark color-singlet Casimir hierarchy, and exact relativistic
     2I-shell nucleon axial coupling g_A.
"""

from __future__ import annotations

import math
import random
import sys

from src.discrete_gravity import build_2i_quaternions
from src.nonperturbative_qft import (
    audit_radiative_strong_cp,
    audit_upward_pdg_rde,
    build_aperiodic_600cell_patch,
    build_sigma648_su3_matrices,
    compare_migdal_kadanoff_2i_vs_su2,
    compare_wilson_area_law_sigma648_vs_su3,
    evaluate_2i_coleman_weinberg_potential,
    greedy_vizing_edge_coloring,
    integrate_two_loop_gstar_rges,
    run_4d_zm_sigma648_mc,
    solve_sigma648_hadron_spectroscopy,
    verify_2d_z2_local_fermion_brickwork,
    verify_aperiodic_brickwork_qca,
    verify_connes_subalgebra_projection,
    verify_sigma648_axiom12_yukawa_hs_ratio,
    verify_zm_group_ring_isotropy,
)


def experiment1_aperiodic_brickwork_and_fermions(sigma_mats) -> None:
    print("=" * 78)
    print("EXPERIMENT 1: APERIODIC 4D 600-CELL BRICKWORK QCA & d>1 FERMION SWAP SIGNS")
    print("=" * 78)
    verts, edges = build_aperiodic_600cell_patch(n_sites_target=32, r_perp_window=1.08)
    delta_max, color_classes = greedy_vizing_edge_coloring(len(verts), edges)
    print(f"Aperiodic 4D 600-cell patch: |V| = {len(verts)}, |E| = {len(edges)}, "
          f"Delta_max = {delta_max}, Vizing colors K = {len(color_classes)} (<= Delta+1 = {delta_max + 1})")
    assert len(color_classes) <= delta_max + 1

    # Verify every color class is a strict vertex-disjoint matching
    for c_idx, layer in enumerate(color_classes):
        seen_v = set()
        for u, v in layer:
            assert u not in seen_v and v not in seen_v, f"Overlap in color {c_idx}"
            seen_v.add(u)
            seen_v.add(v)

    res_bw = verify_aperiodic_brickwork_qca(len(verts), color_classes, sigma_mats, theta=0.37, rng=random.Random(202701))
    print(f"  Brickwork Hilbert dim = {3 * len(verts)} (color triplet x {len(verts)} sites)")
    print(f"  max ||U_bw^dag U_bw - I||  = {res_bw['max_unitarity_err']:.3e}")
    print(f"  max ||G U(U) - U(U^g) G||  = {res_bw['max_gauge_err']:.3e} (random Sigma(216x3) gauge transforms)")
    assert res_bw["max_unitarity_err"] < 1e-13
    assert res_bw["max_gauge_err"] < 1e-13

    res_ferm = verify_2d_z2_local_fermion_brickwork(nx=3, ny=3, theta=0.45, n_steps=12)
    print("\n2D Local Z(2I) Fermion Brickwork & Plaquette Exchange:")
    print(f"  max CAR error ({{c_u, c_v^dag}} - d_uv, {{c_u, c_v}}) = {res_ferm['max_car_err']:.3e}")
    print(f"  2-fermion plaquette braid overlap <0,2|U_braid|0,2>  = {res_ferm['braid_real']:+.6f} {res_ferm['braid_imag']:+.6f}i (exact: -1)")
    print(f"  12-step 3x3 2D walk: max Pauli double-occ prob       = {res_ferm['max_pauli_prob']:.3e}")
    print(f"  12-step 3x3 2D walk: max antisymmetry |psi+psi^T|    = {res_ferm['max_antisym_err']:.3e}")
    print(f"  12-step 3x3 2D walk: max |norm - 1|                  = {res_ferm['max_norm_err']:.3e}")
    assert res_ferm["max_car_err"] < 1e-14
    assert abs(res_ferm["braid_real"] + 1.0) < 1e-13 and abs(res_ferm["braid_imag"]) < 1e-13
    assert res_ferm["max_pauli_prob"] < 1e-14 and res_ferm["max_antisym_err"] < 1e-14
    assert res_ferm["max_norm_err"] < 1e-13
    print("  [PASS] Experiment 1 verified.\n")


def experiment2_dynamical_radial_ssb() -> None:
    print("=" * 78)
    print("EXPERIMENT 2: DYNAMICAL RADIAL SYMMETRY BREAKING (0 -> v_H > 0) ON 2I")
    print("=" * 78)
    res = evaluate_2i_coleman_weinberg_potential(n_grid=12, m0_sq_ratio=0.75)
    print("Discrete 1-loop Coleman-Weinberg potential on 12^3 2I 12_a-shell Brillouin zone:")
    print(f"  Critical bare mass^2 m0_c^2 (top-driven)   = {res['m0_c_sq']:+.6f}")
    print(f"  Chosen strictly positive bare m0^2 (> 0)   = {res['m0_sq_bare']:+.6f} (0.75 * m0_c^2)")
    print(f"  Radiative curvature V''_eff(0) (< 0 -> SSB)= {res['v_pp_origin']:+.6f}")
    print(f"  Global broken minimum v_H (in cutoff units)= {res['v_H_min']:.6f} (V_eff(v_H) = {res['v_eff_min']:+.6e})")
    print(f"  Dynamically generated Higgs mass m_H       = {res['m_H_eff']:.6f}")
    print(f"  Dynamically generated top mass m_t         = {res['m_t_dynamic']:.6f}")
    print(f"  Real-time roll from r(0)=1e-4 -> r(T)      = {res['r_final_dynamical']:.6f} (diff = {abs(res['r_final_dynamical'] - res['v_H_min']):.2e})")
    assert res["m0_sq_bare"] > 0.0
    assert res["v_pp_origin"] < 0.0
    assert res["v_H_min"] > 0.1
    assert abs(res["r_final_dynamical"] - res["v_H_min"]) < 1e-3
    print("  [PASS] Experiment 2 verified.\n")


def experiment3_spectral_gap_and_migdal_kadanoff(qs) -> None:
    print("=" * 78)
    print("EXPERIMENT 3: SPECTRAL GAP & MIGDAL-KADANOFF CHARACTER RG (2I VS. SU(2))")
    print("=" * 78)
    betas = [0.5, 0.7692, 1.5, 2.5, 4.0, 6.0, 8.0, 10.0, 14.0, 18.4615]
    rows = compare_migdal_kadanoff_2i_vs_su2(qs, betas, b_scale=2)
    print(f"2I minimal trace gap Delta E_min(2I) = 1 - phi/2 = {1.0 - 0.5 * (1.0 + math.sqrt(5.0)) / 2.0:.6f}")
    print("Paper I channel-melted coupling at Lambda: beta_ch(4) = 18.4615 / 24 = 0.7692")
    print(f"\n  {'beta':>7} {'u_2I':>10} {'u_SU2':>10} {'RelErr(u)':>11} {'b_eff(2I)':>10} {'b_eff(SU2)':>11} {'RelErr(b)':>11}")
    for r in rows:
        print(f"  {r['beta']:>7.4f} {r['u_2i']:>10.6f} {r['u_su2']:>10.6f} {r['rel_diff_u']:>11.3e} "
              f"{r['beta_eff_2i']:>10.4f} {r['beta_eff_su2']:>11.4f} {r['rel_diff_beta_eff']:>11.3e}")
    # Verify exact 5-design agreement in melted regime (beta <= 4.0) and genuine freezing at undiluted beta_tot = 18.46
    assert rows[1]["rel_diff_u"] < 1e-10   # At beta_ch = 0.7692
    assert rows[4]["rel_diff_u"] < 1e-4    # At beta = 4.0
    assert rows[-1]["rel_diff_u"] > 1e-2   # Genuine freezing separation at undiluted beta_tot = 18.4615!
    print("  [PASS] Experiment 3 verified.\n")


def experiment4_two_loop_rge_and_strong_cp() -> None:
    print("=" * 78)
    print("EXPERIMENT 4: TWO-LOOP N_H=1->2->18 FLAVON-HIGGS RGE & STRONG-CP AUDIT")
    print("=" * 78)
    rge = integrate_two_loop_gstar_rges(n_steps_per_seg=800)
    print("Coupled 1-loop vs. 2-loop running from Lambda = 5.024e13 GeV to M_Z = 91.1876 GeV:")
    print(f"  {'Observable':<26} {'1-Loop (coupled)':>18} {'2-Loop (coupled)':>18} {'PDG 2024':>14}")
    print(f"  {'sin^2 theta_W(M_Z)':<26} {rge['1L_sin2_tw']:>18.5f} {rge['2L_sin2_tw']:>18.5f} {'0.23122':>14}")
    print(f"  {'alpha_s(M_Z)':<26} {rge['1L_alpha_s']:>18.5f} {rge['2L_alpha_s']:>18.5f} {'0.11800':>14}")
    print(f"  {'alpha_em^-1(0)':<26} {rge['1L_alpha_em_0_inv']:>18.4f} {rge['2L_alpha_em_0_inv']:>18.4f} {'137.0360':>14}")
    print(f"  {'R_{d/e}(M_Z) = y_b/y_tau':<26} {rge['1L_R_de']:>18.4f} {rge['2L_R_de']:>18.4f} {'1.6709':>14}")
    print(f"  {'m_b(M_Z) from m_tau (GeV)':<26} {rge['1L_m_b_pred_from_tau_gev']:>18.4f} {rge['2L_m_b_pred_from_tau_gev']:>18.4f} {'2.8500':>14}")
    print(f"  {'m_tau^pole from m_b (MeV)':<26} {rge['1L_m_tau_pole_from_mb_mev']:>18.2f} {rge['2L_m_tau_pole_from_mb_mev']:>18.2f} {'1776.86':>14}")
    print(f"  {'Lambda_QCD^(5) (MeV)':<26} {rge['1L_lambda_qcd5_mev']:>18.2f} {rge['2L_lambda_qcd5_mev']:>18.2f} {'~210.0':>14}")

    up = audit_upward_pdg_rde(n_steps_per_seg=600)
    print("\nPDG-anchored upward 2L+3L-QCD audit (exact alpha_s(M_Z)=0.11800 -> Lambda):")
    print(f"  Required (y_b/y_tau)_Lambda                     = {up['yb_ytau_req_lam']:.4f}  (bare 1.000)")
    print(f"  Required (det M_d/det M_e)_Lambda^(1/3)         = {up['det_req_lam']:.4f}  (bare 1.000)")
    print(f"  Predicted R_3(M_Z) from bare y_b=y_tau          = {up['R3_pred_MZ']:.4f}  (exp 1.6258)")
    print(f"  Predicted (det M_d/det M_e)_MZ^(1/3)            = {up['det_pred_MZ']:.4f}  (exp 1.6652)")
    print(f"  Scale mu where y_b(mu) = y_tau(mu)              = {up['mu_cross_gev']:.3e} GeV")
    print(f"  Parseval 9-flavon suppression factor            = {up['parseval_suppression']:.4f}  -> det_MZ = {up['det_pred_parseval_MZ']:.4f}")
    print(f"  Inter-generation GJ ratios at Lambda            = {up['gj_32_lam']:.2f} (3rd/2nd), {up['gj_13_lam']:.2f} (1st/3rd)  [pred 3.00]")
    hs = verify_sigma648_axiom12_yukawa_hs_ratio()
    print(f"  Axiom 1.2 R[Sigma(216x3)] HS Yukawa norms       = ||M_d||^2={hs['hs2_d']:.1f} (72,8,18), ||M_e||^2={hs['hs2_e']:.1f} (4,8,2)")
    print(f"  Per-left-block RMS ratio y_d/y_e                = {hs['ratio_rms_left']:.6f} (exact 1/sqrt(2); singular-val ratio = {hs['ratio_singular_val']:.6f})")
    print(f"  Axiom 1.2 1/sqrt(2) PDG-anchored RGE            -> R3={up['R3_pred_rw_MZ']:.4f} (exp 1.6258), det^(1/3)={up['det_pred_rw_MZ']:.4f} (exp 1.6652)")
    assert up["R3_pred_MZ"] > 2.25 and up["det_pred_parseval_MZ"] > 1.90
    assert abs(hs["hs2_d"] - 72.0) < 1e-10 and abs(hs["hs2_e"] - 8.0) < 1e-10
    assert abs(hs["ratio_rms_left"] - 1.0 / math.sqrt(2.0)) < 1e-12
    assert abs(hs["ratio_singular_val"] - 1.0) < 1e-12
    assert abs(up["R3_pred_rw_MZ"] - 1.6258) / 1.6258 < 0.01

    cp = audit_radiative_strong_cp()
    print("\nRadiative Strong-CP Audit (Hermitian Yukawas in R[Delta(27)_f], Type-II Z_3^PQ 2HDM):")
    print(f"  Matrix Hermiticity error max |Y_d - Y_d^dag|      = {cp['herm_err']:.3e}")
    print(f"  Tree-level |bar_theta_QCD|                        = {cp['theta_tree']:.3e}")
    print(f"  1-loop Type-II 2HDM Im Tr(Y_q^2)                  = {cp['theta_1l_err']:.3e} (exact zero)")
    print(f"  2-loop mixed Im Tr(Y_u^2 Y_d^2)                   = {cp['theta_2l_y2y2_err']:.3e} (exact zero)")
    print(f"  Jarlskog invariant J_CP                           = {cp['J_CP']:.3e}")
    print(f"  2-loop 2HDM bound (IF soft CP-violating quartic)  = {cp['dtheta_2l_2hdm_unprotected']:.3e} (nEDM bound: < 1e-10)")
    print(f"  3-loop protected Ellis-Gaillard shift (real V_H)  = {cp['dtheta_3l_protected']:.3e}")
    print(f"  2-loop flavon-sector shift at M_fl = 5.17e9 GeV   = {cp['dtheta_flavon']:.3e}")
    assert cp["theta_tree"] < 1e-14 and cp["theta_1l_err"] < 1e-14 and cp["theta_2l_y2y2_err"] < 1e-14
    assert cp["dtheta_3l_protected"] < 1e-10 and cp["dtheta_flavon"] < 1e-10
    print("  [PASS] Experiment 4 verified.\n")


def experiment5_wilson_area_law_sigma648(sigma_mats) -> None:
    print("=" * 78)
    print("EXPERIMENT 5: SIGMA(216 x 3) VS. SU(3) WILSON AREA-LAW STRING TENSION")
    print("=" * 78)
    betas = [0.5, 0.7692, 1.5, 2.5, 4.0, 5.5, 6.5, 7.5, 9.0]
    rows = compare_wilson_area_law_sigma648_vs_su3(sigma_mats, betas)
    print(f"  {'beta':>7} {'sig3(Sig648)':>13} {'sig3(SU3)':>11} {'RelErr(3)':>11} "
          f"{'sig8/sig3(S)':>13} {'sig8/sig3(C)':>13}")
    for r in rows:
        print(f"  {r['beta']:>7.4f} {r['sigma3_sigma648']:>13.6f} {r['sigma3_su3']:>11.6f} {r['rel_diff_3']:>11.3e} "
              f"{r['casimir_ratio_sigma648']:>13.4f} {r['casimir_ratio_su3']:>13.4f}")
    # Verify exact unitary 2-design match at strong/melted couplings (beta <= 2.5) and genuine freezing above ~6.5
    assert rows[1]["rel_diff_3"] < 1e-3  # At beta_ch = 0.7692
    assert rows[2]["rel_diff_3"] < 5e-3  # At beta = 1.5
    assert rows[-1]["rel_diff_3"] > 0.05  # Genuine discrete freezing separation at beta = 9.0
    zm = verify_zm_group_ring_isotropy(sigma_mats)
    print(f"\nAxiom 2.2(1) Bounded Signed-Integer Group Ring Z_M[Sigma(216 x 3)] Isotropy Check:")
    print(f"  18x18 Schur covariance diag                     = [{zm['cov_diag_min']:.12f}, {zm['cov_diag_max']:.12f}] (exact 1/6)")
    print(f"  18x18 Schur max off-diagonal                    = {zm['cov_max_offdiag']:.3e}")
    print(f"  Discrete Gaussian (sigma=1.5, M=8) |d2 ln Z|    = {zm['d2_curv_sig15']:.3e}")
    print(f"  Poisson anisotropy (sigma=2.0) exp(-2pi^2 s^2)  = {zm['poisson_aniso_sig2']:.3e}, beta_f^Z ~ {zm['beta_f_zm_sig2']:.0f} >> 18.46")
    assert zm["cov_max_offdiag"] < 1e-14 and zm["d2_curv_sig15"] < 1e-8 and zm["beta_f_zm_sig2"] > 100.0

    cf = verify_connes_subalgebra_projection(sigma_mats)
    print("\nConnes Subalgebra A_F = C + H + M_3(C) Projection & 48-Fermion Induction:")
    print(f"  24x24 Schur covariance diag errs (C, H, M3)     = ({cf['cov_c_err']:.2e}, {cf['cov_h_err']:.2e}, {cf['cov_m3_err']:.2e})")
    print(f"  24x24 Schur max off-diagonal (C-H-M3)           = {cf['cov_24x24_max_offdiag']:.3e}")
    print(f"  48-fermion induced Dynkin indices (T3, T2, T1)  = ({cf['dynkin_T3']:.1f}, {cf['dynkin_T2']:.1f}, {cf['dynkin_T1_gut']:.1f})")
    print(f"  Dirac hopping traces (r_W=0): L2_rad={cf['dirac_L2_rad']:+.1f}, L4_rad={cf['dirac_L4_rad']:+.1f}, L4_plaq={cf['dirac_L4_plaq']:+.1f}")
    assert cf["cov_24x24_max_offdiag"] < 1e-14
    assert abs(cf["dynkin_T3"] - 6.0) < 1e-12 and abs(cf["dynkin_T2"] - 6.0) < 1e-12 and abs(cf["dynkin_T1_gut"] - 6.0) < 1e-12
    assert cf["dirac_L2_rad"] == -4.0 and cf["dirac_L4_rad"] == 4.0 and cf["dirac_L4_plaq"] == -4.0

    mc4 = run_4d_zm_sigma648_mc(sigma_mats, l_lat=3, n_therm=60, n_meas=35)
    print("\nLive 4D Lattice Monte Carlo (3^4: SU(3) vs. M_3(C) vs. Exact 648-Integer Z_10[Sigma]):")
    print(f"  SU(3) control <P> at beta=6.0 / 18.46           = {mc4['su3_6_P']:.5f} / {mc4['su3_18_P']:.5f}")
    print(f"  M_3(C) gam=0 (no det pin) U(1)_B hot / cold     = {mc4['m3_gam0_hot_u1b']:.4f} / {mc4['m3_gam0_cold_u1b']:.4f} (U(1)_B split)")
    print(f"  M_3(C) lam=gam=40 beta=6.0 <P>/r^4 hot / cold   = {mc4['m3_6_hot_P']:.5f} / {mc4['m3_6_cold_P']:.5f} (u1b={mc4['m3_6_u1b']:.4f}, C_rad(1/0)={mc4['m3_6_crad10']:+.3f})")
    print(f"  Z_10[Sigma] lam=gam=0 (box wall only) <r^2>     = {mc4['zm_lam0_r2']:.2f} (runaway to M=10 wall)")
    print(f"  Z_10[Sigma] lam=gam=40 beta=18.46 hot / cold    = {mc4['zm_18_hot_P']:.5f} / {mc4['zm_18_cold_P']:.5f} (acc={mc4['zm_18_acc']:.3f}, u1b={mc4['zm_18_u1b']:.4f}, C_rad(1/0)={mc4['zm_18_crad10']:+.3f})")
    print(f"  Z_10[Sigma] live cross-block corr(M3,H)/(M3,C)  = {mc4['zm_18_corr_H']:+.4f} / {mc4['zm_18_corr_C']:+.4f} (<r2_H>={mc4['zm_18_r2_H']:.3f}, <r2_C>={mc4['zm_18_r2_C']:.3f})")
    assert mc4["zm_lam0_r2"] > 5.0
    assert abs(mc4["m3_6_hot_P"] - mc4["su3_6_P"]) < 0.04 and abs(mc4["m3_6_hot_P"] - mc4["m3_6_cold_P"]) < 0.03
    assert abs(mc4["zm_18_hot_P"] - mc4["su3_18_P"]) < 0.04 and abs(mc4["zm_18_hot_P"] - mc4["zm_18_cold_P"]) < 0.03
    assert abs(mc4["zm_18_corr_H"]) < 0.15 and abs(mc4["zm_18_corr_C"]) < 0.15
    print("  [PASS] Experiment 5 verified.\n")


def experiment6_hadron_spectroscopy_and_ga(sigma_mats) -> None:
    print("=" * 78)
    print("EXPERIMENT 6: SIGMA(216 x 3) BOUND-STATE SPECTROSCOPY & 2I-SHELL g_A")
    print("=" * 78)
    spec = solve_sigma648_hadron_spectroscopy(sigma_mats, g_sq=2.0)
    print(f"Sigma(216 x 3) minimal non-identity shell: |S_min| = {spec['n_gen_shell']}, "
          f"max Re Tr(g) = {spec['max_re_tr_nonid']:.6f}, Delta E_min = {spec['delta_e_min_sigma']:.6f}")
    print("Exact Sigma(216 x 3) Cayley Casimir hierarchy (3-quark 3x3x3 = 1 + 8 + 8 + 10):")
    print(f"  C_2(1)  = {spec['c2_1']:.6f}  (color-singlet baryon/meson: zero flux energy)")
    print(f"  C_2(3)  = {spec['c2_3']:.6f}  (fundamental quark)")
    print(f"  C_2(8)  = {spec['c2_8']:.6f}  (ratio C_2(8)/C_2(3) = {spec['c2_ratio_8_over_3']:.4f}; SU(3) = 2.2500)")
    print(f"  C_2(6)  = {spec['c2_6']:.6f}  (ratio C_2(6)/C_2(3) = {spec['c2_ratio_6_over_3']:.4f}; SU(3) = 2.5000)")
    print(f"  C_2(10) = {spec['c2_10']:.6f}  (ratio C_2(10)/C_2(3) = {spec['c2_ratio_10_over_3']:.4f}; SU(3) = 4.5000)")
    assert spec["c2_1"] == 0.0 and spec["c2_1"] < spec["c2_3"] < spec["c2_8"] < spec["c2_10"]

    print(f"\nExact Jacobi Diagonalization of 2-Site Sigma(216 x 3) Meson Hamiltonian (E_str = {spec['e_str_raw']:.4f}):")
    print(f"  {'m_q':>7} {'E_vac':>10} {'Gap M_1':>10} {'Gap M_2':>10}")
    for mq, e0, g1, g2 in spec["meson_spectrum"]:
        print(f"  {mq:>7.3f} {e0:>10.5f} {g1:>10.5f} {g2:>10.5f}")
    assert spec["meson_spectrum"][-1][2] > spec["meson_spectrum"][0][2]

    print("\nRelativistic Nucleon Axial-Vector Coupling g_A Across 2I Timelike Velocity Shells (exp = 1.2754):")
    for name, chi_half, ga in spec["ga_table"]:
        print(f"  {name:<32}  |chi_1|/2 = {chi_half:.6f}  ->  g_A = {ga:.4f}")
    # Verify experimental g_A = 1.2754 lies strictly between Shell 1 (12_a) and Shell 2 (20_a)
    assert spec["ga_table"][2][2] < 1.2754 < spec["ga_table"][1][2]
    print("  [PASS] Experiment 6 verified.\n")


def main() -> int:
    qs = build_2i_quaternions()
    sigma_mats = build_sigma648_su3_matrices()
    experiment1_aperiodic_brickwork_and_fermions(sigma_mats)
    experiment2_dynamical_radial_ssb()
    experiment3_spectral_gap_and_migdal_kadanoff(qs)
    experiment4_two_loop_rge_and_strong_cp()
    experiment5_wilson_area_law_sigma648(sigma_mats)
    experiment6_hadron_spectroscopy_and_ga(sigma_mats)
    print("ALL PAPER VII NON-PERTURBATIVE QFT VERIFICATIONS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
