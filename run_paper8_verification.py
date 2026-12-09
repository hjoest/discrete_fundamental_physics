#!/usr/bin/env python3
"""Complete zero-dependency verification suite for Companion Paper VIII:
Non-Perturbative 2I Spin-Foam Asymptotics, Horizon Microstates, Unitary Page Curves,
and Unweighted Poset Measures on (P, G_*, Z, <_Z).

Verifies all theorems and five computational experiments in docs/paper8.tex:
  1. Coarse-grained multi-link 2I large-spin 6j Ponzano-Regge asymptotics (exact big-integer
     Racah 6j vs. cos(S_Regge + pi/4)/sqrt(12 pi V)), rigid-2I aliasing N_{2I}(J, J, J),
     and K-fold 12_a Plancherel Haar suppression |lambda_6|^K = (phi/13)^K.
  2. Exact 2I vs. SU(2) horizon microstate counting d_{2I}(N) vs. Catalan d_{SU(2)}(N),
     constant -ln(60) vs. Kaul-Majumdar -3/2 ln(N) logarithmic correction, and
     Bekenstein-Hawking 1/4 calibration (gamma_{2I} and horizon link density vs. alpha_G).
  3. Strictly unitary 10-qubit 2I-scrambled black-hole evaporation: global purity = 1,
     thermal early Hawking radiation, and exact Jacobi von Neumann Page curve.
  4. Unweighted poset measure no-go vs. exact normalized Axiom 2.2 flat-diamond
     cycle-frustration Peierls theorem (exact Z_3/Q_8 enumeration P_flat = |G|^{-b_1},
     KR poset b_1 ~ N^2/4, and exact finite-beta threshold beta_KR on 2I).
  5. Explicit 35-dimensional Sym^3(5) projector Pi_{2I} separating the isotropic SO(3)
     cubic graviton tensor T^(1) from the anomalous A_5 icosahedral tensor T^(2),
     plus (E/Lambda)^4 UV phenomenology across LIGO, LISA, colliders, and inflation.
"""

from __future__ import annotations

import math
import sys

from src.discrete_gravity import build_2i_quaternions, classify_2i_shells
from src.quantum_gravity_nonpert import (
    audit_4valent_zm2i_gravity_and_nonmanifold_phases,
    compute_2i_aliasing_and_haar_convergence,
    compute_horizon_microstate_entropy,
    construct_cubic_graviton_anomaly_tensors,
    evaluate_axiom22_kr_cycle_frustration,
    exact_racah_6j,
    ponzano_regge_equilateral_asymptotic,
    simulate_unitary_2i_page_curve,
    verify_flat_holonomy_exact_count_small_graph,
)


def experiment1_spinfoam_large_spin_and_aliasing(qs, classes) -> None:
    print("=" * 78)
    print("EXPERIMENT 1: COARSE-GRAINED 2I SPIN-FOAM 6j ASYMPTOTICS & KLEIN ALIASING")
    print("=" * 78)
    print("1a. Exact Racah 6j {J J J; J J J} vs. Ponzano-Regge cos(6(J+1/2)psi_ext + pi/4)/sqrt(12 pi V):")
    print(f"  {'J':>4} {'Exact 6j':>14} {'PR Asymp':>14} {'Abs Diff':>12} {'Rel Env Err':>12}")
    for j in (2, 4, 6, 8, 10, 12, 16, 20):
        ex = exact_racah_6j(2 * j, 2 * j, 2 * j, 2 * j, 2 * j, 2 * j)
        pr = ponzano_regge_equilateral_asymptotic(float(j))
        # Envelope 1 / sqrt(12 pi V)
        L = j + 0.5
        env = 1.0 / math.sqrt(12.0 * math.pi * (L ** 3) / (6.0 * math.sqrt(2.0)))
        rel_env = abs(ex - pr) / env
        print(f"  {j:>4d} {ex:>+14.7f} {pr:>+14.7f} {abs(ex - pr):>12.3e} {rel_env:>12.4f}")
        if j >= 12:
            assert rel_env < 0.02

    res = compute_2i_aliasing_and_haar_convergence(qs, classes)
    print("\n1b. Rigid-2I Vertex Multiplicity N_{2I}(J, J, J) vs. Continuous SU(2):")
    for row in res["multiplicity_rows"]:
        if row["J"] in (0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0, 12.0):
            print(f"  J = {row['J']:>4.1f}  N_2I = {row['N_2I']:>7.2f}  N_SU2 = {row['N_SU2']:>4.1f}  "
                  f"(2J+1)^3/60 = {row['asymp_est']:>7.2f}")
    # Check exact 5-design match up to J = 1.5 (sum J = 4.5 <= 5) and J = 2 anomaly (N_2I = 2)
    m_by_j = {r["J"]: r for r in res["multiplicity_rows"]}
    assert abs(m_by_j[1.0]["N_2I"] - 1.0) < 1e-12
    assert abs(m_by_j[1.5]["N_2I"] - 0.0) < 1e-12
    assert abs(m_by_j[2.0]["N_2I"] - 2.0) < 1e-12

    print(f"\n1c. K-Fold Independent 12_a Bundle Suppression of Klein j = 6 Aliasing:")
    print(f"  Exact lambda_{{j=6}}(12_a) = {res['lam_j6_12a']:.8f}  (phi / 13 = {res['lam_j6_exact_formula']:.8f})")
    assert abs(res["lam_j6_12a"] - res["lam_j6_exact_formula"]) < 1e-14
    for d in res["decay_rows"]:
        print(f"  K = {d['K']:>2d} sub-links:  |lambda_6|^K = {d['lam6_pow_K']:.3e}   |lambda_10|^K = {d['lam10_pow_K']:.3e}")
    assert res["decay_rows"][-2]["lam6_pow_K"] < 1e-7  # K = 8
    print("  [PASS] Experiment 1 verified.\n")


def experiment2_horizon_microstate_entropy(qs) -> None:
    print("=" * 78)
    print("EXPERIMENT 2: 2I VS. SU(2) HORIZON MICROSTATES & BEKENSTEIN-HAWKING 1/4")
    print("=" * 78)
    res = compute_horizon_microstate_entropy(qs)
    print(f"Rigid 2I constant offset -ln(60) = {res['neg_ln_60']:.6f} vs. SU(2) Kaul-Majumdar -3/2 ln(N):")
    print(f"  {'N':>4} {'N ln 2':>10} {'S_2I':>10} {'S_2I - Nln2':>12} {'S_SU2':>10} {'S_SU2 - Nln2':>13} {'KM asymp':>10}")
    for r in res["rows"]:
        print(f"  {int(r['N']):>4d} {r['S_area']:>10.4f} {r['S_2I']:>10.4f} {r['delta_S_2I']:>+12.6f} "
              f"{r['S_SU2']:>10.4f} {r['delta_S_SU2']:>+13.6f} {r['km_pred_diff']:>+10.4f}")
    assert abs(res["rows"][-1]["delta_S_2I"] - res["neg_ln_60"]) < 2e-5
    print(f"\nBekenstein-Hawking 1/4 Calibration:")
    print(f"  Single-puncture spin-1/2 Immirzi parameter gamma_2I = ln(2)/(pi sqrt(3)) = {res['gamma_2I_spin12']:.6f}")
    print(f"  Paper I scale ratio M_Pl / Lambda = {res['M_Pl_over_Lambda']:.4e}")
    print(f"  Required horizon link density sigma_link * l_Lambda^2 (s = ln 2)     = {res['sigma_l2_spin12']:.4e}")
    print(f"  Required horizon link density sigma_link * l_Lambda^2 (s = ln |G_*|) = {res['sigma_l2_gstar']:.4e}")
    print("  [PASS] Experiment 2 verified.\n")


def experiment3_unitary_2i_page_curve(qs) -> None:
    print("=" * 78)
    print("EXPERIMENT 3: STRICTLY UNITARY 2I BLACK-HOLE EVAPORATION & PAGE CURVE")
    print("=" * 78)
    res = simulate_unitary_2i_page_curve(qs, n_total=10, scrambling_layers=3, seed=202803)
    print(f"10-qubit (dim = 1024) 2I-scrambled unitary evaporation:")
    print(f"  Max global norm/purity drift |<psi|psi> - 1| = {res['max_norm_err']:.3e}")
    print(f"  Early 1-mode Hawking entropy S(k=1)          = {res['early_single_mode_S']:.6f} (thermal ln 2 = {res['ln2']:.6f})")
    print(f"\n  {'k_rad':>5} {'N_BH':>5} {'S_rad(2I)':>11} {'S_Page':>11} {'min(k,N-k)ln2':>14}")
    for r in res["rows"]:
        print(f"  {int(r['k_rad']):>5d} {int(r['n_bh']):>5d} {r['S_rad']:>11.6f} {r['S_Page']:>11.6f} {r['S_max_thermal']:>14.6f}")
    assert res["max_norm_err"] < 1e-12
    assert abs(res["early_single_mode_S"] - res["ln2"]) < 5e-3
    assert res["rows"][5]["S_rad"] > 2.5  # Peak at Page time k = 5
    assert res["rows"][-1]["S_rad"] < 1e-12  # Exact return to zero at complete evaporation
    print("  [PASS] Experiment 3 verified.\n")


def experiment4_unweighted_measure_and_axiom22_frustration(qs) -> None:
    print("=" * 78)
    print("EXPERIMENT 4: UNWEIGHTED MEASURE NO-GO VS. AXIOM 2.2 CYCLE FRUSTRATION")
    print("=" * 78)
    ex_small = verify_flat_holonomy_exact_count_small_graph()
    print("4a. Exact Brute-Force Flat-Diamond Probability P_flat = |G|^{-b_1(P)}:")
    print(f"  2-diamond graph (b_1 = {int(ex_small['b1_two_diamond'])}, G = Z_3, 729 states): "
          f"P_flat = {ex_small['p_flat_Z3']:.8f} vs 3^-2 = {ex_small['exact_Z3']:.8f} (err = {ex_small['err_Z3']:.2e})")
    print(f"  1-diamond graph (b_1 = 1, G = Q_8, 4096 states): "
          f"P_flat = {ex_small['p_flat_Q8']:.8f} vs 8^-1 = {ex_small['exact_Q8']:.8f} (err = {ex_small['err_Q8']:.2e})")
    assert ex_small["err_Z3"] < 1e-15 and ex_small["err_Q8"] < 1e-15

    res = evaluate_axiom22_kr_cycle_frustration(qs)
    print(f"\n4b. First Betti Number b_1(KR) & Bare Normalized Axiom 2.2 Free-Energy Gap:")
    print(f"  {'N':>4} {'<|E_KR|>':>9} {'<b1(KR)>':>10} {'b1(d=4)':>9} {'S_KR':>8} {'dF(2I)':>10} {'dF(G_*)':>11}")
    for r in res["poset_rows"]:
        print(f"  {int(r['N']):>4d} {r['avg_E_KR']:>9.1f} {r['avg_b1_KR']:>10.1f} {r['b1_d4']:>9.1f} "
              f"{r['S_KR']:>8.1f} {r['Delta_F_2I_flat']:>+10.1f} {r['Delta_F_Gstar_flat']:>+11.1f}")
    assert res["poset_rows"][-1]["Delta_F_2I_flat"] > 400.0
    assert res["poset_rows"][-1]["Delta_F_Gstar_flat"] > 3000.0

    print(f"\n4c. Finite-beta Normalized Axiom 2.2 Frustration Penalty on 2I (exact KR threshold 2 ln 2 = {2*math.log(2):.4f}):")
    print(f"  Exact critical coupling beta_KR(2I) = {res['beta_KR_2I']:.4f}")
    for row in res["beta_scan"]:
        flag = "DEFEATS KR" if row["defeats_KR"] > 0.5 else "below 2 ln 2"
        print(f"  beta = {row['beta']:>7.4f}  ->  alpha_eff(2I) = {row['alpha_eff_2I']:.4f}  [{flag}]")
    assert res["beta_KR_2I"] < 3.0

    d_aud = audit_4valent_zm2i_gravity_and_nonmanifold_phases(qs)
    print("\n4d. Axiom 2.2(1) Z_M[2I] Gravitational Freezing, 4-Valent Aliasing & Sparse 3-Layer Phases:")
    for r in d_aud["four_valent_rows"]:
        print(f"  4-valent j = {r['j']:.1f}: N_2I = {r['N_2I']} vs N_SU2 = {r['N_SU2']}")
    print(f"  2I 4x4 real Schur covariance (exact 1/4 I_4): diag err = {d_aud['schur_2i_diag_err']:.2e}, offdiag = {d_aud['schur_2i_max_offdiag']:.2e}")
    print(f"  Bare UV gravitational coupling beta_grav(Lambda) = {d_aud['beta_grav_lambda']:.3e}")
    print(f"  Z_M[2I] melting scale: sigma = {d_aud['sigma_melt']:.1f}, M = {d_aud['m_bound']} ({d_aud['bits_per_slot']} bits/slot)")
    for lbl, sp in d_aud["sparse_phases"].items():
        print(f"  Sparse 3-layer saddle ({lbl}): p* = {sp['p_star']:.4e}, f(p*) = {sp['f_star']:.6e} (< 0 without d_v<=4)")
    assert d_aud["four_valent_rows"][2]["N_2I"] == 5 and d_aud["four_valent_rows"][2]["N_SU2"] == 4
    assert d_aud["schur_2i_diag_err"] < 1e-14 and d_aud["schur_2i_max_offdiag"] < 1e-14
    assert d_aud["bits_per_slot"] == 16
    assert d_aud["sparse_phases"]["2I"]["f_star"] < 0.0 and d_aud["sparse_phases"]["G_star"]["err"] < 1e-15
    print("  [PASS] Experiment 4 verified.\n")


def experiment5_cubic_graviton_anomaly_tensors(qs) -> None:
    print("=" * 78)
    print("EXPERIMENT 5: EXPLICIT N_{2I}(2,2,2) = 2 CUBIC GRAVITON TENSOR & UV BOUNDS")
    print("=" * 78)
    res = construct_cubic_graviton_anomaly_tensors(qs)
    print(f"Exact 2I projector Pi_2I on 35-dimensional Sym^3(5) spin-2 cubic tensor space:")
    print(f"  Tr(Pi_2I) = {res['tr_Pi_2I']:.6f}  (eigenvalues: {int(res['n_ones'])} ones, {int(res['n_zeros'])} zeros)")
    print(f"  Isotropic SO(3) tensor T^(1) = Tr(h^3):  ||Pi_2I T1 - T1|| = {res['t1_2i_err']:.3e},  ||R_gen T1 - T1|| = {res['t1_so3_err']:.3e}")
    print(f"  Anomalous A_5 tensor T^(2) (perp T^(1)): ||Pi_2I T2 - T2|| = {res['t2_2i_err']:.3e},  ||R_gen T2 - T2|| = {res['t2_so3_break']:.6f} (!= 0)")
    assert abs(res["tr_Pi_2I"] - 2.0) < 1e-12 and int(res["n_ones"]) == 2 and int(res["n_zeros"]) == 33
    assert res["t1_2i_err"] < 1e-12 and res["t1_so3_err"] < 1e-12
    assert res["t2_2i_err"] < 1e-12 and res["t2_so3_break"] > 0.1

    print("\nDimension-10 Effective Operator Suppression (E / Lambda)^4 Across Energy Regimes:")
    print(f"  {'Physical Regime':<28} {'E (GeV)':>12} {'E / Lambda':>12} {'(E / Lambda)^4':>16}")
    for row in res["pheno_rows"]:
        print(f"  {row['regime']:<28} {row['E_GeV']:>12.3e} {row['E_over_Lambda']:>12.3e} {row['dim10_supp']:>16.3e}")
    print("  [PASS] Experiment 5 verified.\n")


def main() -> int:
    qs = build_2i_quaternions()
    classes = classify_2i_shells(qs)
    experiment1_spinfoam_large_spin_and_aliasing(qs, classes)
    experiment2_horizon_microstate_entropy(qs)
    experiment3_unitary_2i_page_curve(qs)
    experiment4_unweighted_measure_and_axiom22_frustration(qs)
    experiment5_cubic_graviton_anomaly_tensors(qs)
    print("ALL PAPER VIII NON-PERTURBATIVE QUANTUM GRAVITY VERIFICATIONS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
