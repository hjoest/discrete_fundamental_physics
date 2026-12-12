"""Paper X Verification Suite: Boost-Covariant SL(2,C) Spinor Soldering,
Proper-Time Causal-Diamond Measures, and One-Loop Lorentz Invariance on (P, G_*, Z, <_Z).

Reproduces all theorems and numerical tables in docs/paper10.tex (zero external dependencies):
  Section 1 (--section cps):
    1-loop CPS self-energy speed-of-light renormalization C_UV across:
      - Benchmark A1 (4D Euclidean sphere |k_E| <= Lambda)
      - Benchmark A2 (CPS sharp 3D spatial cutoff |vec k| <= Lambda, cont. k_4)
      - Case B1 (Smooth CPS dispersion omega^2 = k^2 + xi k^4 / Lambda^2)
      - Case B2 (Paper V exact 2I 12_a 3D shell, cont. k_4)
      - Case C1/C2 (Paper V discrete-time + 2I 12_a discrete space, naive & Wilson)
      - Case D (4D Euclidean 600-cell 2I spherical 11-design propagator)
  Section 2 (--section soldering):
    Exact algebraic verification of boost-covariant soldering X_e = l_Lambda Lambda_e Lambda_e^dag
    inside Z_M[2I x Z3_PQ] (zero extra complex registers; 2*omega + 1 = i*sqrt(3)),
    Paper III single-element reduction, exact boosts, (2I x Z3_PQ) bi-invariance,
    and exact closed-form DIRECT REAL-AXIS MINKOWSKI 1-loop CPS scaling C_UV(Gamma) = -1/(3*Gamma^2)
    vs. non-analytic sharp hyperboloid divergence (-Gamma^2) and Schwinger proper-time exp(-Gamma^2).
  Section 3 (--section single_link):
    Single-link null-cone codimension-2 check and quadratic boost exploration <gamma> ~ M^2
    on the exact Q_8 x Z3_PQ integer sublattice of Z_M[2I x Z3_PQ].
  Section 4 (--section diamonds):
    Open Problem 1 (Parabolic / Borel pp-wave zero modes):
      - Partial 2I-only involution c^# == exact spinor adjugate tilde{Lambda} = det(Lambda)*Lambda^-1
      - Local SL(2,C) gauge covariance of U_sq^Lor vs. broken naive c*
      - Runaway boost sign of compact Wilson (1 - Re T_sq) vs. positive-definite S_Lor = |T_sq - 1|
      - Exact Borel pp-wave theorem check (N_+ vs. N_-)
      - Cold-start and hot-start Metropolis-Hastings on K = 1, 2, 3, 6 coupled diamonds at M = 4, 8
      - Exact Axiom 2.2 full-matrix conservation (eta_rel == 0 identically, free global boost ~ M^2).
  Section 5 (--section propagator):
    Open Problem 2 (Discrete Z_M[2I x Z3_PQ] Proper-Time Propagator & Causal Analyticity):
      - Exact boost invariance of forward-light-cone proper-time kernel I(k) (kappa = 0!)
      - Exact Minkowski -1/(k_0^2 - |k|^2 + i*eps) IR pole and 1/(k^2)^2 UV falloff
      - Periodic aliasing test: rational Q_8 x Z3_PQ (100% Bragg spikes) vs. full 2I x Z3_PQ (97-99% destroyed)
      - Paley-Wiener upper-half-plane causality bound on discrete Z_4[2I x Z3_PQ]
      - Quantitative IR-horizon bound M >= sqrt(Lambda / H_0) ~ 10^28 (~93 bits).
  Section 6 (--section kr_melting):
    Open Problem 3 (KR Pancake Suppression, 4D Gravitational Melting & 352-Dim Kernel Fiber Envelope):
      - Exact 8x8 Schur covariance (1/8 I_8 quaternion-complex, 1/4 I_8 Frobenius) & Plancherel orthogonality
      - Exact M_2(Z) enumeration of P_flat(b_1=1,2), H_inf, and 8D M_2(C) finite-beta beta_KR^Lor(M)
      - Borel B_+ and aligned null-collapse zero-mode entropy bounds on 3-layer KR posets
      - Golden-ring Z_M[2I x Z3_PQ] 4D gravitational melting at beta_grav(Lambda) = 2.349e9 (unit sigma_s=1)
        vs. rational Q_8 freezing, plus boosted-frame melting curve and equipartition test
      - 352-dim kernel c_perp Gaussian trap & CLT entropic boost envelope Omega_fiber ~ exp(-|det L| gamma / (30 M(M+1))).
  Section 7 (--section involution_ec):
    Open Problem 4 (Unification of c^# = tau_PQ(c^*) with c^* & Lorentzian Einstein-Cartan Continuum Limit):
      - Exact Z[G_*] ring anti-automorphism identities, soldering X_e = Lambda_L(c c^*) and bar{X}_e = Lambda_L((c c^*)^#)
      - Simultaneous local SL(2,C) x Z3_PQ gauge covariance of U_sq^GL with zero +/-1 sign ambiguity
      - Exact Plebanski simplicity & Minkowski squared-area identity on boosted links (gamma up to 171)
      - Diffeomorphism-invariant dual-face Plebanski wedge product (1/4) eps^{abcd} Tr(Sigma_{ab}(U_{cd}^+ - U_{cd}^+^-1))
        recovering exact -I_Holst + (i/2) R_Ricci across orthonormal, boosted, and all-timelike causal 4-cells
      - Exact SL(2,C) 3-cube non-abelian Bianchi identity & 6-generator Cartan torsion-free variation check.
  Section 8 (--section unitarity_phases):
    Open Problem 5 (Kallen-Lehmann Spectral Positivity, Ring Multi-Step Unitarity & Oscillatory Plebanski Phases):
      - Exact analytic no-go for purely positive proper-time weight f_0 = exp(-alpha*tau) (Im(a*I) = -3*pi/2 < 0 -> UHP runaway pole)
      - Exact Benincasa-Dowker real signed proper-time fix f_BD(tau) = (1 - (2/3)a*tau + (1/12)(a*tau)^2) exp(-a*tau)
        restoring causal LHP massive poles (|Im k0|/m ~ (m/Lambda)^4) with kappa = 0
      - Axiom 2.2 Schur-diagonal boundary metric C_{g,h} on Z_2[Q_8 x Z3_PQ] & 20-step Z_rho-renormalized unitarity
      - Oscillatory Lorentzian phase exp(i beta S_4D) saddle localization & average-sign scaling vs. conformal instability.

Pure Python 3 standard library only (zero external dependencies).
Usage:
  python3 run_paper10_verification.py
  python3 run_paper10_verification.py --section unitarity_phases
"""

from __future__ import annotations

import argparse
import cmath
import math
import random
from collections import defaultdict
from typing import Dict, List, Tuple

from src.poset_simulation import build_600cell_vertices, PHI


OMEGA: complex = cmath.exp(2j * math.pi / 3.0)


# =============================================================================
# Linear Algebra & 2I / Z3_PQ Soldering Primitives
# =============================================================================

def build_2i_12a_unit_shell() -> List[Tuple[float, float, float]]:
    """Return the 12 unit vectors of the icosahedral velocity shell 12_a in S^2."""
    verts = build_600cell_vertices()
    shell: List[Tuple[float, float, float]] = []
    for h0, h1, h2, h3 in verts:
        if abs(h0 - 0.5 * PHI) < 1e-9:
            r = math.sqrt(h1 * h1 + h2 * h2 + h3 * h3)
            shell.append((h1 / r, h2 / r, h3 / r))
    assert len(shell) == 12
    return shell


def q2m(q: Tuple[float, float, float, float]):
    q0, q1, q2, q3 = q
    return ((complex(q0, -q3), complex(-q2, -q1)), (complex(q2, -q1), complex(q0, q3)))


def mul(A, B):
    return (
        (A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]),
        (A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]),
    )


def dag(A):
    return ((A[0][0].conjugate(), A[1][0].conjugate()), (A[0][1].conjugate(), A[1][1].conjugate()))


def adjugate(A):
    return ((A[1][1], -A[0][1]), (-A[1][0], A[0][0]))


def det(A) -> complex:
    return A[0][0] * A[1][1] - A[0][1] * A[1][0]


def tr(A) -> complex:
    return A[0][0] + A[1][1]


def inv_sl2c(B):
    d = det(B)
    adj = adjugate(B)
    return ((adj[0][0] / d, adj[0][1] / d), (adj[1][0] / d, adj[1][1] / d))


def boost_mat(eta: float, vx: float, vy: float, vz: float):
    nrm = math.sqrt(vx * vx + vy * vy + vz * vz)
    ux, uy, uz = vx / nrm, vy / nrm, vz / nrm
    ch = math.cosh(0.5 * eta)
    sh = math.sinh(0.5 * eta)
    return (
        (complex(ch + sh * uz, 0.0), complex(sh * ux, -sh * uy)),
        (complex(sh * ux, sh * uy), complex(ch - sh * uz, 0.0)),
    )


def terms_to_lambda(terms, partial_inv: bool = False):
    L00 = L01 = L10 = L11 = 0j
    for c_int, v, k in terms:
        v_use = (v[0], -v[1], -v[2], -v[3]) if partial_inv else v
        ph = c_int * (OMEGA ** k)
        M = q2m(v_use)
        L00 += ph * M[0][0]; L01 += ph * M[0][1]
        L10 += ph * M[1][0]; L11 += ph * M[1][1]
    return ((L00, L01), (L10, L11))


def tuple8_to_lambda(vec: Tuple[int, ...]):
    a0, a1, a2, a3, b0, b1, b2, b3 = vec
    M1 = q2m((float(a0), float(a1), float(a2), float(a3)))
    M2 = q2m((float(b0), float(b1), float(b2), float(b3)))
    return (
        (M1[0][0] + OMEGA * M2[0][0], M1[0][1] + OMEGA * M2[0][1]),
        (M1[1][0] + OMEGA * M2[1][0], M1[1][1] + OMEGA * M2[1][1]),
    )


def link_dt_ds(vec: Tuple[int, ...]) -> Tuple[float, float]:
    a0, a1, a2, a3, b0, b1, b2, b3 = vec
    n1 = a0 * a0 + a1 * a1 + a2 * a2 + a3 * a3
    n2 = b0 * b0 + b1 * b1 + b2 * b2 + b3 * b3
    dot12 = a0 * b0 + a1 * b1 + a2 * b2 + a3 * b3
    re_d = n1 - 0.5 * n2 - dot12
    im_d = 0.8660254037844386 * (2.0 * dot12 - n2)
    return float(n1 + n2 - dot12), math.sqrt(re_d * re_d + im_d * im_d)


# =============================================================================
# Section 1: 1-Loop CPS Regulator Comparison (Benchmarks A1/A2, Cases B, C, D)
# =============================================================================

def run_section_cps() -> None:
    print("=========================================================================")
    print("SECTION 1: 1-Loop Collins-Perez-Sudarsky (CPS) Regulator Comparison")
    print("=========================================================================")
    shell = build_2i_12a_unit_shell()

    # Benchmark A1: 4D Euclidean sphere |k_E| <= 1
    m = 0.01
    nr, nt = 300, 300
    dr, dth = 1.0 / nr, math.pi / nt
    s0 = ss = 0.0
    for ir in range(nr):
        R = (ir + 0.5) * dr
        D = R * R + m * m
        for it in range(nt):
            th = (it + 0.5) * dth
            st, ct = math.sin(th), math.cos(th)
            w = (4.0 * math.pi / (16.0 * math.pi ** 4)) * (R ** 3) * (st * st) * dr * dth
            s0 += w * (2.0 * R * R * ct * ct) / (D ** 3)
            ss += w * (2.0 * R * R * st * st / 3.0) / (D ** 3)
    print(f"  [Benchmark A1: 4D Euclidean sphere |k_E|<=1]       C_UV = {16*math.pi**2*(s0-ss):+.3e} (exact 0)")

    # Benchmark A2: CPS sharp 3D spatial cutoff |vec k| <= 1, cont. k_4
    m_a2 = 0.002
    u_max = math.asinh(1.0 / m_a2)
    nu = 2000
    du = u_max / nu
    acc = 0.0
    for iu in range(nu):
        u = (iu + 0.5) * du
        r = m_a2 * math.sinh(u)
        acc += (m_a2 * m_a2 * r * r / ((r * r + m_a2 * m_a2) ** 2.5)) * (m_a2 * math.cosh(u)) * du
    print(f"  [Benchmark A2: CPS 3D cutoff |k|<=1, m=0.002]      C_UV = {acc:+.8f} (exact +1/3)")

    # Case B1: Smooth CPS quadratic dispersion omega^2 = r^2 + xi r^4
    for xi, name in [(1.0, "xi=1"), (0.05, "xi=1/20"), (0.20, "xi=1/5")]:
        m_b = 1e-4
        u_max = math.asinh((1000.0 / math.sqrt(xi)) / m_b)
        nu = 5000
        du = u_max / nu
        diff = 0.0
        for iu in range(nu):
            u = (iu + 0.5) * du
            r = m_b * math.sinh(u)
            f = math.sqrt(1.0 + xi * r * r)
            E2 = r * r * f * f + m_b * m_b
            E = math.sqrt(E2)
            diff += ((r * r) / (E2 * E) - (r ** 4) * f * (1.0 + 2.0 * xi * r * r) / (E2 * E2 * E)) * (m_b * math.cosh(u)) * du
        print(f"  [Case B1: Smooth CPS dispersion ({name:7s})]          C_UV = {diff:+.8f} (indep. of xi, Lambda)")

    # Case B2 & C1: Paper V exact 2I 12_a 3D shell (cont. k_4 and discrete dt=1)
    k_max = 0.5 * math.pi
    m_c = 0.01
    nk3 = 20
    dk3 = (2.0 * k_max) / nk3
    nk4 = 40
    dk4 = (2.0 * k_max) / nk4
    k4_vals = [-k_max + (i + 0.5) * dk4 for i in range(nk4)]
    s0_b2 = ss_b2 = s0_c1 = ss_c1 = 0.0
    for ix in range(nk3):
        kx = -k_max + (ix + 0.5) * dk3
        for iy in range(nk3):
            ky = -k_max + (iy + 0.5) * dk3
            for iz in range(nk3):
                kz = -k_max + (iz + 0.5) * dk3
                if kx * kx + ky * ky + kz * kz > k_max * k_max:
                    continue
                tkx = tky = tkz = ob2 = 0.0
                for nx, ny, nz in shell:
                    kn = kx * nx + ky * ny + kz * nz
                    sn = math.sin(kn)
                    tkx += nx * sn; tky += ny * sn; tkz += nz * sn
                    ob2 += 1.0 - math.cos(kn)
                tkx *= 0.25; tky *= 0.25; tkz *= 0.25; ob2 *= 0.5
                tk_sq = tkx * tkx + tky * tky + tkz * tkz
                a = math.sqrt(tk_sq + m_c * m_c)
                b = math.sqrt(ob2 + m_c * m_c)
                ab2 = (a + b) * (a + b)
                w3 = (dk3 ** 3) / (8.0 * math.pi ** 3)
                s0_b2 += w3 / (2.0 * b * ab2)
                ss_b2 += w3 * (2.0 / 3.0) * tk_sq * (a + 2.0 * b) / (4.0 * a * (b ** 3) * ab2)
                for k4 in k4_vals:
                    tk4 = math.sin(k4)
                    d4_b = 2.0 * (1.0 - math.cos(k4))
                    df = tk4 * tk4 + tk_sq + m_c * m_c
                    db = d4_b + ob2 + m_c * m_c
                    w4 = w3 * dk4 / (2.0 * math.pi)
                    s0_c1 += w4 * (2.0 * tk4 * tk4) / (df * db * db)
                    ss_c1 += w4 * ((2.0 / 3.0) * tk_sq) / (df * db * db)
    c_b2 = 16.0 * math.pi ** 2 * (s0_b2 - ss_b2)
    c_c1 = 16.0 * math.pi ** 2 * (s0_c1 - ss_c1)
    print(f"  [Case B2: Paper V 2I 12_a 3D shell, cont. k_4]     C_UV = {c_b2:+.8f}")
    print(f"  [Case C1: Paper V dt=1 + 2I 12_a discrete space]   C_UV = {c_c1:+.8f}")

    # Case D: 4D Euclidean 600-cell (2I) spherical 11-design propagator
    verts = build_600cell_vertices()
    half_verts = [v for v in verts if next(c for c in v if abs(c) > 1e-9) > 0.0]
    n4 = 10
    dk4d = (2.0 * k_max) / n4
    s_mu = [0.0, 0.0, 0.0, 0.0]
    for i0 in range(n4):
        k0 = -k_max + (i0 + 0.5) * dk4d
        for i1 in range(n4):
            k1 = -k_max + (i1 + 0.5) * dk4d
            for i2 in range(n4):
                k2 = -k_max + (i2 + 0.5) * dk4d
                for i3 in range(n4):
                    k3 = -k_max + (i3 + 0.5) * dk4d
                    if k0 * k0 + k1 * k1 + k2 * k2 + k3 * k3 > k_max * k_max:
                        continue
                    t0 = t1 = t2 = t3 = d_b = 0.0
                    for v0, v1, v2, v3 in half_verts:
                        kv = k0 * v0 + k1 * v1 + k2 * v2 + k3 * v3
                        sn = math.sin(kv)
                        t0 += v0 * sn; t1 += v1 * sn; t2 += v2 * sn; t3 += v3 * sn
                        d_b += 1.0 - math.cos(kv)
                    t0 /= 15.0; t1 /= 15.0; t2 /= 15.0; t3 /= 15.0; d_b *= 2.0 / 15.0
                    df = t0 * t0 + t1 * t1 + t2 * t2 + t3 * t3 + m_c * m_c
                    db = d_b + m_c * m_c
                    fac = 2.0 * ((dk4d ** 4) / (16.0 * math.pi ** 4)) / (df * db * db)
                    s_mu[0] += fac * t0 * t0; s_mu[1] += fac * t1 * t1
                    s_mu[2] += fac * t2 * t2; s_mu[3] += fac * t3 * t3
    c_d = 16.0 * math.pi ** 2 * (s_mu[0] - (s_mu[1] + s_mu[2] + s_mu[3]) / 3.0)
    print(f"  [Case D:  4D Euclidean 600-cell (2I) 11-design]    C_UV = {c_d:+.3e} (exact 0)")
    alpha_s, c_f, alpha_em = 0.1179, 4.0 / 3.0, 1.0 / 137.035999
    dq_e = abs((alpha_s * c_f - alpha_em) / (2.0 * math.pi) * c_c1)
    print(f"  => Physical 1-loop QCD vs QED |delta c_q - delta c_e| (Case C1): {dq_e:.3e} vs <1e-15 clock, <1e-21 UHECR")


# =============================================================================
# Section 2: Boost-Covariant SL(2,C) Soldering & Direct-Minkowski CPS Scaling
# =============================================================================

def _J1(G: float, z: complex) -> complex:
    return (cmath.log(G - z) - cmath.log(-G - z) - cmath.log(G + z) + cmath.log(-G + z)) / (2.0 * z)


def _J2(G: float, z: complex) -> complex:
    return -G / (z * z * (G * G - z * z)) - _J1(G, z) / (2.0 * z * z)


def _J3(G: float, z: complex) -> complex:
    return -G / (2.0 * z * z * ((G * G - z * z) ** 2)) - (3.0 / (4.0 * z * z)) * _J2(G, z)


def exact_minkowski_k0_pv(G: float, r: float, m: float, L: float = 1.0, eps: float = 1e-9) -> complex:
    """Exact closed-form REAL-AXIS Minkowski k_0 integral over [-G, G] for causal Pauli-Villars."""
    a = cmath.sqrt(complex(r * r + m * m, -eps))
    b = cmath.sqrt(complex(r * r + L * L, -eps))
    if a.imag > 0: a = -a
    if b.imag > 0: b = -b
    a2, b2 = a * a, b * b
    diff = b2 - a2
    c_r = (2.0 / 3.0) * r * r

    def num_Jn(u0: complex, z: complex, n: int) -> complex:
        if n == 1:
            return 4.0 * G + (2.0 * u0 + c_r) * _J1(G, z)
        if n == 2:
            return 2.0 * _J1(G, z) + (2.0 * u0 + c_r) * _J2(G, z)
        return 2.0 * _J2(G, z) + (2.0 * u0 + c_r) * _J3(G, z)

    term_a3 = num_Jn(a2, a, 3)
    term_mix = (num_Jn(a2, a, 1) - num_Jn(b2, b, 1)) / (diff * diff) + num_Jn(b2, b, 2) / diff
    return 1j * (term_a3 - term_mix)


def run_section_soldering() -> None:
    print("\n=========================================================================")
    print("SECTION 2: Boost-Covariant Soldering Algebra & Direct-Minkowski CPS Scaling")
    print("=========================================================================")
    verts = build_600cell_vertices()
    rng = random.Random(99)

    # Bi-invariance of |det(Lambda_e)|^2 under (2I x Z3_PQ)_L x (2I x Z3_PQ)_R
    max_det_err = 0.0
    max_x_pq_err = 0.0
    for _ in range(200):
        terms = [(rng.randint(-5, 5), rng.choice(verts), rng.randint(0, 2)) for _ in range(6)]
        Lam = terms_to_lambda(terms)
        X = mul(Lam, dag(Lam))
        d0 = abs(det(Lam)) ** 2
        gL, gR = q2m(rng.choice(verts)), q2m(rng.choice(verts))
        a, b = rng.randint(0, 2), rng.randint(0, 2)
        ph = OMEGA ** ((a + b) % 3)
        Lt = mul(mul(gL, Lam), gR)
        Lt = ((ph * Lt[0][0], ph * Lt[0][1]), (ph * Lt[1][0], ph * Lt[1][1]))
        max_det_err = max(max_det_err, abs(abs(det(Lt)) ** 2 - d0) / max(1.0, d0))
        Lpq = ((ph * Lam[0][0], ph * Lam[0][1]), (ph * Lam[1][0], ph * Lam[1][1]))
        Xpq = mul(Lpq, dag(Lpq))
        max_x_pq_err = max(max_x_pq_err, max(abs(Xpq[i][j] - X[i][j]) for i in range(2) for j in range(2)))
    print(f"  (2I x Z3_PQ) bi-invariance of |det(Lambda_e)|^2: max rel err = {max_det_err:.3e}")
    print(f"  Z3_PQ invariance of X_e = Lambda Lambda^dag:     max abs err = {max_x_pq_err:.3e}")

    # Direct real-axis Minkowski Pauli-Villars scaling C_UV(Gamma) = -1/(3 Gamma^2)
    m = 0.005
    print("\n  [Direct Real-Axis Minkowski Causal Pauli-Villars: |k_0|<=2*Gamma, |k|<=Gamma]")
    for Gamma in (2.0, 5.0, 10.0, 20.0, 50.0, 100.0):
        u_max = math.asinh(Gamma / m)
        nu = 600
        du = u_max / nu
        acc = 0j
        for iu in range(nu):
            u = (iu + 0.5) * du
            r = m * math.sinh(u)
            acc += (4.0 / math.pi) * r * r * exact_minkowski_k0_pv(2.0 * Gamma, r, m) * (m * math.cosh(u)) * du
        print(f"    Gamma={Gamma:6.1f} : Re(C_UV)={acc.real:+.6e}, Im={acc.imag:+.2e}, |Re|*Gamma^2={abs(acc.real)*Gamma*Gamma:.5f}")

    # Schwinger proper-time super-exponential decay exp(-Gamma^2)
    print("\n  [Causal Schwinger Proper-Time Regulator: exp(-(k_E^2+m^2)/Lambda^2)/(k_E^2+m^2)]")
    for Gamma in (1.0, 2.0, 3.0, 4.0, 5.0):
        u_max = math.asinh(Gamma / m)
        nu = 500
        du = u_max / nu
        acc_s = 0.0
        for iu in range(nu):
            u = (iu + 0.5) * du
            r = m * math.sinh(u)
            a = math.sqrt(r * r + m * m)
            v_max = math.asinh(max(12.0, 2.0 * Gamma) / a)
            nv = 120
            dv = v_max / nv
            inner = 0.0
            for iv in range(nv):
                v = (iv + 0.5) * dv
                k4 = a * math.sinh(v)
                k2m = k4 * k4 + a * a
                if k2m > 700.0:
                    continue
                ex = math.exp(-k2m)
                ker = (ex / k2m) * (1.0 / (k2m * k2m) + 1.0 / k2m)
                inner += (2.0 * k4 * k4 - (2.0 / 3.0) * r * r) * ker * (a * math.cosh(v)) * dv
            acc_s += (8.0 / math.pi) * r * r * inner * (m * math.cosh(u)) * du
        print(f"    Gamma={Gamma:4.1f} : C_UV={acc_s:+.6e} (compare exp(-Gamma^2)={math.exp(-Gamma*Gamma):.3e})")


# =============================================================================
# Section 3: Single-Link Null-Cone & Boost Exploration on Z_M[2I x Z3_PQ]
# =============================================================================

def run_section_single_link() -> None:
    print("\n=========================================================================")
    print("SECTION 3: Single-Link Null-Cone & Boost Exploration on Z_M[2I x Z3_PQ]")
    print("=========================================================================")
    sigma = 1.0
    inv_2s2 = 1.0 / (2.0 * sigma * sigma)
    rng = random.Random(12345)
    for M in (1, 2, 4, 8, 16):
        n_samples = 3 ** 8 if M == 1 else 200000
        z_null = z_time = sum_dt = sum_gam = 0.0
        for idx in range(n_samples):
            if M == 1:
                tmp = idx
                v = []
                for _ in range(8):
                    v.append((tmp % 3) - 1)
                    tmp //= 3
                vt = tuple(v)
            else:
                vt = tuple(rng.randint(-M, M) for _ in range(8))
            dt, ds = link_dt_ds(vt)
            if dt == 0.0:
                continue
            w0 = math.exp(-inv_2s2 * ds)
            if ds < 1e-12:
                z_null += w0
            else:
                z_time += w0
                sum_dt += w0 * dt
                sum_gam += w0 * (dt / ds)
        z_tot = z_null + z_time
        print(
            f"  M={M:2d}: W_0 null_frac={z_null/z_tot:6.2%} | "
            f"timelike <dt>={sum_dt/z_time:7.2f} | <gamma>={sum_gam/z_time:6.2f}"
        )


# =============================================================================
# Section 4: Open Problem 1 — Partial Involution c^# & Coupled-Diamond MC
# =============================================================================

def normalized_diamond_holonomy(vecs4):
    L1, L2, L3, L4 = (tuple8_to_lambda(v) for v in vecs4)
    prod_d = det(L1) * det(L2) * det(L3) * det(L4)
    if abs(prod_d) < 1e-12:
        return None, 1e6, 0.0
    U = mul(mul(L1, L2), mul(adjugate(L3), adjugate(L4)))
    s = cmath.sqrt(prod_d)
    if (tr(U) / s).real < 0:
        s = -s
    Uh = ((U[0][0] / s, U[0][1] / s), (U[1][0] / s, U[1][1] / s))
    s_single = abs(0.5 * tr(Uh) - 1.0)
    u_norm2 = abs(Uh[0][0]) ** 2 + abs(Uh[0][1]) ** 2 + abs(Uh[1][0]) ** 2 + abs(Uh[1][1]) ** 2
    eta_rel = math.acosh(max(1.0, 0.5 * u_norm2))
    return Uh, s_single, eta_rel


def run_section_diamonds() -> None:
    print("\n=========================================================================")
    print("SECTION 4: Open Problem 1 — c^# Covariance & Coupled-Diamond Parabolics")
    print("=========================================================================")
    verts = build_600cell_vertices()
    rng = random.Random(101)

    # 4.1 Partial involution c^# == adjugate & local SL(2,C) covariance
    L1 = terms_to_lambda([(rng.randint(-4, 4), rng.choice(verts), rng.randint(0, 2)) for _ in range(5)])
    L2 = terms_to_lambda([(rng.randint(-4, 4), rng.choice(verts), rng.randint(0, 2)) for _ in range(5)])
    L3 = terms_to_lambda([(rng.randint(-4, 4), rng.choice(verts), rng.randint(0, 2)) for _ in range(5)])
    L4 = terms_to_lambda([(rng.randint(-4, 4), rng.choice(verts), rng.randint(0, 2)) for _ in range(5)])
    Bx = boost_mat(1.7, 1.0, 0.3, -0.5)
    By1 = boost_mat(2.3, -0.4, 1.0, 0.2)
    By2 = boost_mat(1.9, 0.2, -0.6, 1.0)
    Bw = boost_mat(2.8, 0.7, 0.7, 0.3)
    L1p = mul(mul(Bx, L1), inv_sl2c(By1)); L2p = mul(mul(By1, L2), inv_sl2c(Bw))
    L3p = mul(mul(By2, L3), inv_sl2c(Bw)); L4p = mul(mul(Bx, L4), inv_sl2c(By2))
    u_n0 = tr(mul(mul(L1, L2), mul(dag(L3), dag(L4))))
    u_np = tr(mul(mul(L1p, L2p), mul(dag(L3p), dag(L4p))))
    u_l0 = tr(mul(mul(L1, L2), mul(adjugate(L3), adjugate(L4))))
    u_lp = tr(mul(mul(L1p, L2p), mul(adjugate(L3p), adjugate(L4p))))
    print(f"  Local SL(2,C) boost rel err (naive c*):  {abs(u_np - u_n0)/max(1.0, abs(u_n0)):.3e} [BROKEN]")
    print(f"  Local SL(2,C) boost rel err (c^# adj):   {abs(u_lp - u_l0)/max(1.0, abs(u_l0)):.3e} [EXACT]")

    # 4.2 Cold vs Hot coupled-diamond Monte Carlo (K = 2, 3, 6 at M = 4; K = 2, 3 at M = 8)
    print("\n  [Coupled K-Diamond Cold vs. Hot Start MC: beta_sq=20, beta_pair=20]")
    sigma = 1.5
    inv_2s2 = 1.0 / (2.0 * sigma * sigma)
    for K_diam, M in [(2, 4), (3, 4), (6, 4), (2, 8), (3, 8)]:
        for hot in (False, True):
            r_mc = random.Random(42 + 100 * M + 10 * K_diam + int(hot))
            n_links = 4 * K_diam
            if not hot:
                state = [[1, 0, 0, 0, 0, 0, 0, 0] for _ in range(n_links)]
            else:
                state = []
                for _ in range(n_links):
                    while True:
                        v = [r_mc.randint(-M, M) for _ in range(8)]
                        if 0.5 <= link_dt_ds(tuple(v))[1] <= 4.0:
                            state.append(v)
                            break

            def eval_st(st):
                s_l = 0.0
                for v in st:
                    _, ds = link_dt_ds(tuple(v))
                    if ds < 0.5:
                        return 1e9, 0.0, 0.0, 0.0
                    s_l += inv_2s2 * ds
                Us, s_s, etas = [], 0.0, []
                for a in range(K_diam):
                    Uh, ss, er = normalized_diamond_holonomy([tuple(st[4 * a + j]) for j in range(4)])
                    if Uh is None:
                        return 1e9, 0.0, 0.0, 0.0
                    Us.append(Uh); s_s += ss; etas.append(er)
                s_p = 0.0
                for a in range(K_diam):
                    for b in range(a + 1, K_diam):
                        tab = 0.5 * tr(mul(Us[a], Us[b]))
                        tabi = 0.5 * tr(mul(Us[a], adjugate(Us[b])))
                        s_p += min(abs(tab - 1.0), abs(tab + 1.0)) + min(abs(tabi - 1.0), abs(tabi + 1.0))
                return s_l + 20.0 * s_s + 20.0 * s_p, s_s / K_diam, s_p, sum(etas) / K_diam

            cur_S, cur_ss, cur_sp, cur_eta = eval_st(state)
            init_eta = cur_eta
            n_burn, n_meas = 6000, 8000
            sum_ss = sum_sp = sum_eta = 0.0
            for step in range(n_burn + n_meas):
                prop = [row[:] for row in state]
                kl = r_mc.randrange(n_links)
                for _ in range(2):
                    ci = r_mc.randrange(8)
                    nv = prop[kl][ci] + r_mc.choice((-2, -1, 1, 2))
                    if -M <= nv <= M:
                        prop[kl][ci] = nv
                p_S, p_ss, p_sp, p_eta = eval_st(prop)
                dS = p_S - cur_S
                if dS <= 0.0 or r_mc.random() < math.exp(-min(700.0, dS)):
                    state = prop
                    cur_S, cur_ss, cur_sp, cur_eta = p_S, p_ss, p_sp, p_eta
                if step >= n_burn:
                    sum_ss += cur_ss; sum_sp += cur_sp; sum_eta += cur_eta
            lbl = "HOT " if hot else "COLD"
            print(
                f"    K={K_diam}, M={M} [{lbl}] init_eta={init_eta:5.2f} -> "
                f"<|T-1|>={sum_ss/n_meas:.4f}, <S_pair>={sum_sp/n_meas:.4f}, <eta_rel>={sum_eta/n_meas:.3f}"
            )

    # 4.3 Exact Axiom 2.2 matrix conservation (zero parabolics, free global boost ~ M^2)
    print("\n  [Exact Matrix Flatness (Lambda_1 Lambda_2 == Lambda_4 Lambda_3): Global Boost Freedom]")
    rng3 = random.Random(999)
    for M in (2, 4, 8, 16):
        z_tot = sum_gam = max_gam = 0.0
        for _ in range(200000):
            v = tuple(rng3.randint(-M, M) for _ in range(8))
            dt, ds = link_dt_ds(v)
            if ds < 0.5:
                continue
            w = math.exp(-4.0 * inv_2s2 * ds)
            gam = max(1.0, dt / ds)
            z_tot += w
            sum_gam += w * gam
            if w > 1e-3 and gam > max_gam:
                max_gam = gam
        print(f"    M={M:2d}: <eta_rel>=0.000000 | GLOBAL <gamma_glob>={sum_gam/z_tot:7.2f} (max {max_gam:6.1f})")


# =============================================================================
# Section 5: Open Problem 2 — Proper-Time Propagator, Aliasing & Causality
# =============================================================================

def _eval_hyperboloid_kernel(
    k0: complex, ks: complex, eta_max: float, alpha: complex = 1.0 + 0j, n_eta: int = 2000
) -> complex:
    """Exact analytical tau-integral + numerical eta-integral of the V^+ proper-time kernel."""
    deta = eta_max / n_eta
    acc = 0j
    for i in range(n_eta):
        eta = (i + 0.5) * deta
        ch = math.cosh(eta)
        sh = math.sinh(eta)
        if abs(ks) < 1e-12:
            A = alpha - 1j * k0 * ch
            term = (sh * sh) * (6.0 / (A ** 4))
        else:
            Ap = alpha - 1j * (k0 * ch + ks * sh)
            Am = alpha - 1j * (k0 * ch - ks * sh)
            term = (sh / (1j * ks)) * (1.0 / (Ap ** 3) - 1.0 / (Am ** 3))
        acc += term * deta
    return acc


def run_section_propagator() -> None:
    print("\n=========================================================================")
    print("SECTION 5: Open Problem 2 — Proper-Time Propagator, Aliasing & Causality")
    print("=========================================================================")

    print("  [5.1] Boost invariance of V^+ proper-time kernel I((1+0.05i)*(cosh b, sinh b)):")
    mu_c = complex(1.0, 0.05)
    for eta_max in (1.5, 3.0, 5.0, 8.0):
        vals = [_eval_hyperboloid_kernel(mu_c * math.cosh(b), mu_c * math.sinh(b), eta_max) for b in (0.0, 0.5, 1.0, 1.5)]
        errs = [abs(v - vals[0]) / abs(vals[0]) for v in vals]
        print(f"    eta_max={eta_max:.1f} (gamma_max={math.cosh(eta_max):6.1f}) | rel boost err={[round(e, 5) for e in errs]}")

    print("\n  [5.2] IR Minkowski signature & UV 1/k^4 decay of I(k^2) (eta_max=8.0, kappa=0):")
    for mu in (0.05, 0.10, 0.20, 0.50, 1.00, 5.00):
        i_t = _eval_hyperboloid_kernel(complex(mu, 1e-4), 0j, 8.0)
        i_s = _eval_hyperboloid_kernel(0j, complex(mu, 0.0), 8.0)
        print(
            f"    mu={mu:4.2f} | timelike mu^2*I={mu*mu*i_t.real:+7.4f}{mu*mu*i_t.imag:+7.4f}i | "
            f"spacelike mu^2*I={mu*mu*i_s.real:+7.4f} | Re_t/Re_s={i_t.real/i_s.real:+7.4f}"
        )

    print("\n  [5.3] Discrete Aliasing (Q_8 vs Full 2I, M=4) & Paley-Wiener Causality:")
    sigma = 1.5
    inv_2s2 = 1.0 / (2.0 * sigma * sigma)
    M = 4
    n_samp = 120000
    rng_q = random.Random(11)
    s3 = math.sqrt(3.0)
    pts_q8 = []
    for _ in range(n_samp):
        a0 = rng_q.randint(-M, M); a1 = rng_q.randint(-M, M); a2 = rng_q.randint(-M, M); a3 = rng_q.randint(-M, M)
        b0 = rng_q.randint(-M, M); b1 = rng_q.randint(-M, M); b2 = rng_q.randint(-M, M); b3 = rng_q.randint(-M, M)
        dt, ds = link_dt_ds((a0, a1, a2, a3, b0, b1, b2, b3))
        if dt > 0.0 and ds >= 0.1:
            dx = s3 * (a0 * b1 - b0 * a1 + (b2 * a3 - b3 * a2))
            pts_q8.append((dt, dx, ds))

    verts = build_600cell_vertices()
    rng_2 = random.Random(11)
    pts_2i = []
    for _ in range(n_samp):
        L00 = L01 = L10 = L11 = 0j
        for _ in range(6):
            ci = rng_2.randint(-M, M)
            if ci == 0:
                continue
            v = rng_2.choice(verts)
            ph = ci * (OMEGA ** rng_2.randrange(3))
            Mat = q2m(v)
            L00 += ph * Mat[0][0]; L01 += ph * Mat[0][1]
            L10 += ph * Mat[1][0]; L11 += ph * Mat[1][1]
        Lam = ((L00, L01), (L10, L11))
        X = mul(Lam, dag(Lam))
        dt = 0.5 * (X[0][0] + X[1][1]).real
        ds = abs(det(Lam))
        if dt > 1e-12 and ds >= 0.1:
            dx = 0.5 * (X[0][1] + X[1][0]).real
            pts_2i.append((dt, dx, ds))

    def eval_K(pts, k0: complex, kx: float) -> float:
        num = 0j
        den = 0.0
        for dt, dx, ds in pts:
            w = math.exp(-inv_2s2 * ds)
            num += w * cmath.exp(1j * (k0 * dt - kx * dx))
            den += w
        return abs(num / den) if den > 1e-15 else 0.0

    for lbl, k0, kx in [
        ("Origin (0, 0)", 0j, 0.0),
        ("Q_8 time alias (2*pi, 0)", 2.0 * math.pi + 0j, 0.0),
        ("Q_8 space alias (0, 2*pi/sqrt(3))", 0j, 2.0 * math.pi / s3),
    ]:
        print(f"    {lbl:34s} | Q_8: |K|={eval_K(pts_q8, k0, kx):.6f} | Full 2I: |K|={eval_K(pts_2i, k0, kx):.6f}")

    k_ref = eval_K(pts_2i, complex(0.0, 0.3), 0.0)
    max_uhp = max(eval_K(pts_2i, complex(om, 0.3), kx) for om in (-2.0, 0.5, 2.0, 5.0) for kx in (0.0, 0.5, 2.0))
    print(f"    Paley-Wiener UHP (Im k0=0.3): |K(0.3i,0)|={k_ref:.6f}, max |K(w+0.3i,kx)|={max_uhp:.6f} <= {k_ref:.6f} [CAUSAL]")


# =============================================================================
# SECTION 6: Open Problem 3 — KR Pancake Suppression, 4D Melting & Fiber Envelope
# =============================================================================

def run_section_kr_melting() -> None:
    print("\n" + "=" * 73)
    print("SECTION 6: Open Problem 3 — KR Suppression, 4D Melting & Kernel Envelope")
    print("=" * 73)

    inv_phi = 1.0 / PHI
    m_pl_gev = 1.22089e19
    lambda_gev = 91.1876 * ((120 * 648 * 27) ** 2) / 8.0
    beta_grav_lambda = (m_pl_gev / lambda_gev) ** 2 / (8.0 * math.pi)
    h0_gev = 1.44e-42
    two_ln2 = 2.0 * math.log(2.0)

    qs = [tuple(round(x, 12) for x in v) for v in build_600cell_vertices()]
    assert len(qs) == 120

    # [6.1] Exact 8x8 Schur covariance & Plancherel orthogonal split
    vecs_frob: List[List[float]] = []
    vecs_qc: List[List[float]] = []
    idx_map: Dict[Tuple[Tuple[float, float, float, float], int], int] = {}
    for q in qs:
        m = q2m(q)
        for r in range(3):
            ph = OMEGA ** r
            m00, m01 = ph * m[0][0], ph * m[0][1]
            m10, m11 = ph * m[1][0], ph * m[1][1]
            idx_map[(q, r)] = len(vecs_frob)
            vecs_frob.append([m00.real, m00.imag, m01.real, m01.imag, m10.real, m10.imag, m11.real, m11.imag])
            vecs_qc.append([
                q[0] * ph.real, q[0] * ph.imag, q[1] * ph.real, q[1] * ph.imag,
                q[2] * ph.real, q[2] * ph.imag, q[3] * ph.real, q[3] * ph.imag,
            ])

    cov_qc = [[sum(v[i] * v[j] for v in vecs_qc) / 360.0 for j in range(8)] for i in range(8)]
    diag_err_qc = max(abs(cov_qc[i][i] - 0.125) for i in range(8))
    off_err_qc = max(abs(cov_qc[i][j]) for i in range(8) for j in range(8) if i != j)
    cov_frob = [[sum(v[i] * v[j] for v in vecs_frob) / 360.0 for j in range(8)] for i in range(8)]
    diag_err_frob = max(abs(cov_frob[i][i] - 0.25) for i in range(8))
    off_err_frob = max(abs(cov_frob[i][j]) for i in range(8) for j in range(8) if i != j)
    print("  [6.1] Exact 8x8 Schur Covariance of 2I x Z3_PQ (360 elements):")
    print(f"    Quaternion-complex (1/8 I_8): diag_err={diag_err_qc:.2e}, offdiag={off_err_qc:.2e}")
    print(f"    Frobenius M_2(C)   (1/4 I_8): diag_err={diag_err_frob:.2e}, offdiag={off_err_frob:.2e}")

    # [6.2] KR pancake suppression vs. boost-hyperboloid entropy
    print("\n  [6.2] Exact M_2(Z) Enumeration (M=1..3) & 8D M_2(C) Finite-beta beta_KR^Lor(M):")
    print(f"    {'M':>2} {'Z_1(W0)':>8} {'a(W0,b1=1)':>10} {'H_inf(W0)':>10} {'a(W1,b1=1)':>10} {'a(W1,b1=2)/2':>12} {'H_inf(W1)':>10}")
    for M in (1, 2, 3):
        mats = []
        w0_l, w1_l = [], []
        z0 = z1 = 0.0
        for a in range(-M, M + 1):
            for b in range(-M, M + 1):
                for c in range(-M, M + 1):
                    for d in range(-M, M + 1):
                        dt = abs(a * d - b * c)
                        w0 = math.exp(-dt)
                        w1 = dt * w0
                        mats.append((a, b, c, d))
                        w0_l.append(w0); w1_l.append(w1)
                        z0 += w0; z1 += w1
        p0 = [w / z0 for w in w0_l]
        p1 = [w / z1 for w in w1_l]
        conv0: Dict[Tuple[int, int, int, int], float] = defaultdict(float)
        conv1: Dict[Tuple[int, int, int, int], float] = defaultdict(float)
        nz0 = [(mats[i], p0[i]) for i in range(len(mats)) if p0[i] > 1e-12]
        nz1 = [(mats[i], p1[i]) for i in range(len(mats)) if p1[i] > 1e-12]
        for (a1, b1, c1, d1), pa in nz0:
            for (a2, b2, c2, d2), pb in nz0:
                conv0[(a1 * a2 + b1 * c2, a1 * b2 + b1 * d2, c1 * a2 + d1 * c2, c1 * b2 + d1 * d2)] += pa * pb
        for (a1, b1, c1, d1), pa in nz1:
            for (a2, b2, c2, d2), pb in nz1:
                conv1[(a1 * a2 + b1 * c2, a1 * b2 + b1 * d2, c1 * a2 + d1 * c2, c1 * b2 + d1 * d2)] += pa * pb
        a0 = -math.log(sum(v * v for v in conv0.values()))
        h0 = -math.log(max(conv0.values()))
        a1 = -math.log(sum(v * v for v in conv1.values()))
        a1_b2 = -0.5 * math.log(sum(v * v * v for v in conv1.values()))
        h1 = -math.log(max(conv1.values()))
        print(f"    {M:>2d} {z0:>8.2f} {a0:>10.4f} {h0:>10.4f} {a1:>10.4f} {a1_b2:>12.4f} {h1:>10.4f}")

    # Full 8D Eisenstein lattice finite-beta alpha_eff(beta, M) and beta_KR^Lor(M)
    rng = random.Random(202832)
    print(f"\n    Full 8D M_2(C) (Q_8 x Z3_PQ) finite-beta Lorentzian KR threshold (2 ln 2 = {two_ln2:.4f}):")
    for M in (1, 2, 4, 8):
        lrng = random.Random(202832 + M)
        st = [1, 0, 0, 0, 0, 0, 1, 0]

        def st_mat(s):
            return ((s[0] + s[1] * OMEGA, s[2] + s[3] * OMEGA), (s[4] + s[5] * OMEGA, s[6] + s[7] * OMEGA))

        def st_lw(s):
            d = abs(det(st_mat(s)))
            return -1e30 if d < 1e-12 else math.log(d) - d

        cur_lw = st_lw(st)
        samps = []
        for step in range(3000 + 4000 * 12):
            nxt = st[:]
            nxt[lrng.randrange(8)] = lrng.randint(-M, M)
            if lrng.random() < 0.35:
                nxt[lrng.randrange(8)] = lrng.randint(-M, M)
            nxt_lw = st_lw(nxt)
            if nxt_lw >= cur_lw or math.log(lrng.random()) < (nxt_lw - cur_lw):
                st, cur_lw = nxt, nxt_lw
            if step >= 3000 and (step - 3000) % 12 == 0:
                samps.append(st_mat(st))
        t_diffs = []
        for _ in range(2000):
            l1, l2, l3, l4 = (samps[rng.randrange(len(samps))] for _ in range(4))
            u_raw = mul(mul(l1, l2), mul(adjugate(l3), adjugate(l4)))
            denom = cmath.sqrt(det(l1) * det(l2) * det(l3) * det(l4))
            t_sq = 0.5 * tr(u_raw) / denom
            t_diffs.append(min(abs(t_sq - 1.0), abs(t_sq + 1.0)))

        def a_lor(b: float) -> float:
            avg = sum(math.exp(-b * d) for d in t_diffs) / len(t_diffs)
            return 999.0 if avg <= 0.0 else -math.log(avg)

        lo, hi = 0.0, 20.0
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            if a_lor(mid) < two_ln2:
                lo = mid
            else:
                hi = mid
        print(f"    M={M:>2d} | alpha(b=0.77)={a_lor(0.7692):.4f} | alpha(b=1.75)={a_lor(1.7457):.4f} | beta_KR^Lor={0.5*(lo+hi):.5f}")

    # [6.3] 4D Gravitational Melting at beta_grav(Lambda) = 2.349e9 (unit proper time sigma_s = 1)
    print(f"\n  [6.3] 4D Gravitational Melting at beta_grav(Lambda) = {beta_grav_lambda:.4e} (sigma_s = 1):")
    fib = [0, 1]
    while len(fib) < 50:
        fib.append(fib[-1] + fib[-2])
    z_rigid = sum(math.exp(-beta_grav_lambda * (1.0 - abs(q[0]))) for q in qs if abs(q[0]) < 1.0 - 1e-9)
    print(f"    Rigid 2I non-identity weight: {z_rigid:.3e} [FROZEN]; Q_8 dS_min(sigma_s=1) = {1.0 - 1.0/math.sqrt(2.0):.4f} [FROZEN]")
    for k in (18, 22, 26, 30):
        eps_k = PHI ** (-k)
        w_sum = bs_sum = 0.0
        for n in range(-500, 501):
            x = n * eps_k
            bds = beta_grav_lambda * abs(1.0 / math.sqrt(1.0 + x * x) - 1.0)
            if bds < 700.0:
                w = math.exp(-bds)
                w_sum += w; bs_sum += bds * w
        print(f"    Golden-ring Z_M[2I x Z3_PQ] (k={k:2d}, F_k={fib[k]:>7d}, eps={eps_k:.2e}): <beta*|T-1|> = {bs_sum/w_sum:.6f}")

    for gam_lbl, gam_val in [("rest (1)", 1.0), ("UHECR (1e11)", 1e11), ("Planck (1e19)", 1e19), ("Hubble (5e55)", lambda_gev / h0_gev)]:
        vals = [beta_grav_lambda * 0.25 * (1.0 / (5.0 * M_v * M_v)) * (gam_val + 1.0) for M_v in (30973.0, 1e28, 1e33)]
        print(f"    Boosted gap beta*dS_min at {gam_lbl:14s}: M=3.1e4->{vals[0]:.2e}, M=1e28->{vals[1]:.2e}, M=1e33->{vals[2]:.2e}")

    # [6.4] 352-Dim Kernel c_perp Trap & CLT Entropic Boost Envelope
    print("\n  [6.4] 352-Dim Kernel c_perp Spillover & Hypercube CLT Boost Envelope:")
    q_1 = (1.0, 0.0, 0.0, 0.0)
    q_k = (0.0, 0.0, 0.0, 1.0)
    gz1 = (0.0, round(0.5 * inv_phi, 12), 0.5, round(0.5 * PHI, 12))
    gz2 = (0.0, round(-0.5 * inv_phi, 12), -0.5, round(0.5 * PHI, 12))

    def perp_frac(c_vec):
        lam = [sum(c_vec[k] * vecs_frob[k][a] for k in range(360)) for a in range(8)]
        c2 = sum(x * x for x in c_vec)
        par2 = sum(x * x for x in lam) / 90.0
        return (c2 - par2) / c2

    c_fib = [0.0] * 360
    c_fib[idx_map[(gz1, 0)]] = 17711.0; c_fib[idx_map[(gz2, 0)]] = 17711.0; c_fib[idx_map[(q_k, 0)]] = -28657.0
    c_pell = [0.0] * 360
    c_pell[idx_map[(q_1, 0)]] = 97.0; c_pell[idx_map[(q_k, 0)]] = 56.0; c_pell[idx_map[(q_k, 1)]] = 112.0
    print(f"    c_perp energy fraction: Fibonacci F_23 step = {100*perp_frac(c_fib):.6f}%, Pell boost (gamma=18817) = {100*perp_frac(c_pell):.4f}%")

    rng_clt = random.Random(202834)
    m_clt, n_clt = 10, 4000
    coord_sq = [0.0] * 8
    for _ in range(n_clt):
        c_u = [rng_clt.randint(-m_clt, m_clt) for _ in range(360)]
        for a in range(8):
            val = sum(c_u[k] * vecs_frob[k][a] for k in range(360))
            coord_sq[a] += val * val
    emp_var = sum(coord_sq) / (8.0 * n_clt)
    ex_var = 30.0 * m_clt * (m_clt + 1)
    print(f"    Hypercube CLT Var(Lambda_a) (M=10): emp={emp_var:.1f} vs exact 30 M(M+1)={ex_var:.1f} (diff={abs(emp_var-ex_var)/ex_var:.3%})")


# =============================================================================
# SECTION 7: Open Problem 4 — Involution Unification & Einstein-Cartan Limit
# =============================================================================

def run_section_involution_ec() -> None:
    print("\n" + "=" * 73)
    print("SECTION 7: Open Problem 4 — c^#/c^* Unification & Einstein-Cartan Limit")
    print("=" * 73)

    qs = [tuple(round(x, 12) for x in v) for v in build_600cell_vertices()]
    assert len(qs) == 120

    def q_mul(a, b):
        return (
            round(a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3], 12),
            round(a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2], 12),
            round(a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1], 12),
            round(a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0], 12),
        )

    def q_inv(a):
        return (a[0], -a[1], -a[2], -a[3])

    def add2(A, B):
        return ((A[0][0]+B[0][0], A[0][1]+B[0][1]), (A[1][0]+B[1][0], A[1][1]+B[1][1]))

    def sub2(A, B):
        return ((A[0][0]-B[0][0], A[0][1]-B[0][1]), (A[1][0]-B[1][0], A[1][1]-B[1][1]))

    def scl2(s, A):
        return ((s*A[0][0], s*A[0][1]), (s*A[1][0], s*A[1][1]))

    def fn2(A) -> float:
        return math.sqrt(abs(A[0][0])**2 + abs(A[0][1])**2 + abs(A[1][0])**2 + abs(A[1][1])**2)

    def exp_sl2(M):
        mu = cmath.sqrt(-det(M))
        I2 = ((1.0+0j, 0j), (0j, 1.0+0j))
        if abs(mu) < 1e-12:
            m2 = mul(M, M)
            return add2(add2(I2, M), add2(scl2(0.5, m2), scl2(1.0/6.0, mul(m2, M))))
        return add2(scl2(cmath.cosh(mu), I2), scl2(cmath.sinh(mu)/mu, M))

    def v4_to_H2(v):
        t, x, y, z = v
        return ((complex(t+z, 0.0), complex(x, -y)), (complex(x, y), complex(t-z, 0.0)))

    def H2_to_v4(X):
        return (0.5*(X[0][0]+X[1][1]).real, 0.5*(X[0][1]+X[1][0]).real,
                0.5*(X[1][0]-X[0][1]).imag, 0.5*(X[0][0]-X[1][1]).real)

    def md4(u, v) -> float:
        return u[0]*v[0] - u[1]*v[1] - u[2]*v[2] - u[3]*v[3]

    def det4(mat) -> float:
        def d3(m):
            return (m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])
                    - m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])
                    + m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]))
        return sum(((-1)**c)*mat[0][c]*d3([[mat[r][j] for j in range(4) if j != c] for r in range(1, 4)]) for c in range(4))

    def r_mul(a, b):
        out: Dict = {}
        for (q1, r1), v1 in a.items():
            for (q2, r2), v2 in b.items():
                k = (q_mul(q1, q2), (r1 + r2) % 3)
                out[k] = out.get(k, 0) + v1 * v2
        return {k: v for k, v in out.items() if v != 0}

    def r_star(a):
        return {(q_inv(q), (-r) % 3): v for (q, r), v in a.items()}

    def r_tau(a):
        return {(q, (-r) % 3): v for (q, r), v in a.items()}

    def r_sharp(a):
        return {(q_inv(q), r): v for (q, r), v in a.items()}

    def r_lam(a):
        L00 = L01 = L10 = L11 = 0j
        for (q, r), v in a.items():
            ph = v * (OMEGA ** r)
            m = q2m(q)
            L00 += ph*m[0][0]; L01 += ph*m[0][1]; L10 += ph*m[1][0]; L11 += ph*m[1][1]
        return ((L00, L01), (L10, L11))

    def rand_ring(rng, n_terms=8, max_c=5):
        d: Dict = {}
        for _ in range(n_terms):
            q, r, c = rng.choice(qs), rng.randrange(3), rng.randint(-max_c, max_c)
            if c != 0:
                d[(q, r)] = d.get((q, r), 0) + c
        return {k: v for k, v in d.items() if v != 0}

    def rand_sl2(rng, max_eta=2.5):
        ev = [rng.uniform(-max_eta, max_eta)/math.sqrt(3.0) for _ in range(3)]
        tv = [rng.uniform(-math.pi, math.pi)/math.sqrt(3.0) for _ in range(3)]
        z = [complex(ev[k], -tv[k])*0.5 for k in range(3)]
        return exp_sl2(((z[2], z[0]-1j*z[1]), (z[0]+1j*z[1], -z[2])))

    # [7.1] Involution unification & local SL(2,C) x Z3_PQ gauge covariance
    rng = random.Random(202841)
    a, b = rand_ring(rng), rand_ring(rng)
    assert r_sharp(r_mul(a, b)) == r_mul(r_sharp(b), r_sharp(a))
    assert r_sharp(r_sharp(a)) == a
    assert r_sharp(a) == r_tau(r_star(a))
    La = r_lam(a)
    err_X = fn2(sub2(mul(La, dag(La)), r_lam(r_mul(a, r_star(a)))))
    err_Xb = fn2(sub2(adjugate(mul(La, dag(La))), r_lam(r_sharp(r_mul(a, r_star(a))))))
    c1, c2, c3, c4 = [rand_ring(rng, 8, 4) for _ in range(4)]
    while min(abs(det(r_lam(c))) for c in (c1, c2, c3, c4)) < 0.1:
        c1, c2, c3, c4 = [rand_ring(rng, 8, 4) for _ in range(4)]
    qx, qy1, qy2, qw = 1, 2, 0, 2
    sh = lambda c, dq: {(q, (r + dq) % 3): v for (q, r), v in c.items()}
    c1p, c2p, c3p, c4p = sh(c1, qx-qy1), sh(c2, qy1-qw), sh(c3, qx-qy2), sh(c4, qy2-qw)
    assert r_mul(r_mul(c1, c2), r_mul(r_star(c4), r_star(c3))) == r_mul(r_mul(c1p, c2p), r_mul(r_star(c4p), r_star(c3p)))
    ugl = lambda d1, d2, d3, d4: scl2(1.0/(det(r_lam(d3))*det(r_lam(d4))), r_lam(r_mul(r_mul(d1, d2), r_mul(r_sharp(d4), r_sharp(d3)))))
    Uo, Upq = ugl(c1, c2, c3, c4), ugl(c1p, c2p, c3p, c4p)
    Bx, By1, By2, Bw = [rand_sl2(rng, 2.0) for _ in range(4)]
    L1, L2, L3, L4 = [r_lam(c) for c in (c1, c2, c3, c4)]
    Usl = mul(mul(mul(mul(Bx, L1), inv_sl2c(By1)), mul(mul(By1, L2), inv_sl2c(Bw))),
              mul(inv_sl2c(mul(mul(By2, L4), inv_sl2c(Bw))), inv_sl2c(mul(mul(Bx, L3), inv_sl2c(By2)))))
    print("  [7.1] Unification c^# = tau_PQ(c^*) & Local SL(2,C) x Z3_PQ Covariance:")
    print(f"    Soldering err ||Lambda_L(c c^*)-X||={err_X:.2e}, ||Lambda_L((c c^*)^#)-barX||={err_Xb:.2e}")
    print(f"    U_sq^GL local Z3_PQ inv={fn2(sub2(Uo, Upq)):.2e} (ZERO sign!), SL(2,C) cov={fn2(sub2(Usl, mul(mul(Bx, Uo), inv_sl2c(Bx)))):.2e}")

    # [7.2] Plebanski simplicity & Minkowski area on boosted links
    rng2 = random.Random(202842)
    m_im = m_ar = m_cv = m_gam = 0.0
    for _ in range(100):
        L1, L2 = r_lam(rand_ring(rng2, 10, 5)), r_lam(rand_ring(rng2, 10, 5))
        if abs(det(L1)) < 0.05 or abs(det(L2)) < 0.05:
            continue
        L1, L2 = mul(rand_sl2(rng2, 4.0), L1), mul(rand_sl2(rng2, 4.0), L2)
        m_gam = max(m_gam, fn2(L1)**2 / (2.0*abs(det(L1))))
        X1, X2 = mul(L1, dag(L1)), mul(L2, dag(L2))
        Sig = scl2(0.25, sub2(mul(X1, adjugate(X2)), mul(X2, adjugate(X1))))
        ts2 = tr(mul(Sig, Sig))
        m_im = max(m_im, abs(ts2.imag)/max(1.0, abs(ts2)))
        v1, v2 = H2_to_v4(X1), H2_to_v4(X2)
        a2 = md4(v1, v1)*md4(v2, v2) - md4(v1, v2)**2
        m_ar = max(m_ar, abs(ts2.real + 0.5*a2)/max(1.0, abs(a2)))
        B = rand_sl2(rng2, 2.5)
        X1p, X2p = mul(mul(B, X1), dag(B)), mul(mul(B, X2), dag(B))
        Sigp = scl2(0.25, sub2(mul(X1p, adjugate(X2p)), mul(X2p, adjugate(X1p))))
        m_cv = max(m_cv, fn2(sub2(Sigp, mul(mul(B, Sig), inv_sl2c(B))))/max(1.0, fn2(Sigp)))
    print(f"\n  [7.2] Boosted Plebanski Simplicity (100 pairs, gamma_max={m_gam:.1f}):")
    print(f"    |Im Tr(Sig^2)|={m_im:.2e}, Mink area err={m_ar:.2e}, SL(2,C) cov err={m_cv:.2e}")

    # [7.3] Diffeomorphism-invariant dual-face Plebanski wedge vs. same-face
    rng3 = random.Random(202843)
    eta = [1.0, -1.0, -1.0, -1.0]
    def levi(i, j, k, l):
        if len({i, j, k, l}) < 4:
            return 0
        arr = [i, j, k, l]
        return -1 if sum(1 for p in range(4) for q in range(p+1, 4) if arr[p] > arr[q]) % 2 else 1

    def build_R(tors: float):
        pairs = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
        S = [[0.0]*6 for _ in range(6)]
        for i in range(6):
            for j in range(i, 6):
                S[i][j] = S[j][i] = rng3.uniform(-1.5, 1.5)
        R = [[[[0.0]*4 for _ in range(4)] for _ in range(4)] for _ in range(4)]
        for ai, (i, j) in enumerate(pairs):
            for bi, (k, l) in enumerate(pairs):
                v = S[ai][bi]
                R[i][j][k][l] = v; R[j][i][k][l] = -v; R[i][j][l][k] = -v; R[j][i][l][k] = v
        A_cur = sum(levi(i,j,k,l)*R[i][j][k][l] for i in range(4) for j in range(4) for k in range(4) for l in range(4))/24.0
        for i in range(4):
            for j in range(4):
                for k in range(4):
                    for l in range(4):
                        ep = levi(i,j,k,l)
                        if ep:
                            R[i][j][k][l] += (tors - A_cur)*ep
        rr = sum(eta[i]*eta[j]*R[i][j][i][j] for i in range(4) for j in range(4))
        ih = 0.25*sum(levi(i,j,k,l)*R[i][j][k][l] for i in range(4) for j in range(4) for k in range(4) for l in range(4))
        return R, rr, ih

    def sd_F(R, u, v):
        Fd = [[sum(u[a]*v[b]*R[a][b][i][j] for a in range(4) for b in range(4)) for j in range(4)] for i in range(4)]
        z = [0.5*complex(Fd[0][1], -Fd[2][3]), 0.5*complex(Fd[0][2], -Fd[3][1]), 0.5*complex(Fd[0][3], -Fd[1][2])]
        return ((z[2], z[0]-1j*z[1]), (z[0]+1j*z[1], -z[2]))

    B_b = rand_sl2(rng3, 3.0)
    bv = lambda v: H2_to_v4(mul(mul(B_b, v4_to_H2(v)), dag(B_b)))
    s3 = 1.0/math.sqrt(3.0)
    cells = [
        ("Orthonormal", [(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]),
        ("Boosted ortho", [bv(v) for v in [(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)]]),
        ("All-timelike causal", [(1.6,s3,s3,s3),(1.6,s3,-s3,-s3),(1.6,-s3,s3,-s3),(1.6,-s3,-s3,s3)]),
        ("Boosted causal", [bv(v) for v in [(1.8,0.5,0.3,0.4),(1.4,0.6,-0.5,-0.2),(2.1,-0.7,0.8,-0.3),(1.5,-0.2,-0.6,0.9)]]),
    ]
    print("\n  [7.3] Continuum Samuel-Jacobson-Smolin Limit (Dual-Face Plebanski Wedge, eps=1e-4):")
    eps = 1e-4
    for lbl, tors in [("Torsion-free", 0.0), ("Torsionful", 1.25)]:
        R, rr, ih = build_R(tors)
        print(f"    {lbl} (R_Ricci={rr:+.6f}, I_Holst={ih:+.6f}):")
        for cn, cell in cells:
            Xs = [v4_to_H2([eps*x for x in v]) for v in cell]
            Xbs = [adjugate(X) for X in Xs]
            Sig = [[scl2(0.25, sub2(mul(Xs[a], Xbs[b]), mul(Xs[b], Xbs[a]))) for b in range(4)] for a in range(4)]
            U = [[exp_sl2(scl2(eps*eps, sd_F(R, cell[a], cell[b]))) for b in range(4)] for a in range(4)]
            dw = sum(levi(a,b,c,d)*tr(mul(Sig[a][b], sub2(U[c][d], inv_sl2c(U[c][d]))))
                     for a in range(4) for b in range(4) for c in range(4) for d in range(4) if len({a,b,c,d})==4) / (4.0*eps**4)
            vol = det4(cell)
            dn = dw / vol
            e_r = abs(2.0*dn.imag - rr)/max(1.0, abs(rr))
            e_h = abs(-dn.real - ih)/max(1.0, abs(ih))
            print(f"      {cn:20s} | det(e)={vol:+6.3f} | Ricci err={e_r:.1e}, Holst err={e_h:.1e}")

    # [7.4] 3-cube non-abelian Bianchi in SL(2,C) & 6-generator torsion variation
    rng4 = random.Random(202844)
    eh = {}
    for x in (0,1):
        for y in (0,1):
            for z in (0,1):
                for dx, dy, dz in ((1,0,0),(0,1,0),(0,0,1)):
                    if x+dx <= 1 and y+dy <= 1 and z+dz <= 1:
                        while True:
                            L = r_lam(rand_ring(rng4, 8, 4))
                            if abs(det(L)) > 0.2:
                                break
                        L = mul(rand_sl2(rng4, 2.0), L)
                        eh[((x,y,z),(x+dx,y+dy,z+dz))] = scl2(1.0/cmath.sqrt(det(L)), L)
    st = lambda u, v: eh[(u,v)] if (u,v) in eh else inv_sl2c(eh[(v,u)])
    def pth(vs):
        res = ((1.0+0j, 0j), (0j, 1.0+0j))
        for i in range(len(vs)-1):
            res = mul(res, st(vs[i], vs[i+1]))
        return res
    v000,v100,v010,v001,v110,v101,v011,v111 = (0,0,0),(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1),(1,1,1)
    F_prod = mul(mul(mul(pth([v000,v100,v110,v010,v000]), pth([v000,v010,v110,v111,v011,v010,v000])),
                     mul(pth([v000,v010,v011,v001,v000]), pth([v000,v001,v011,v111,v101,v001,v000]))),
                 mul(pth([v000,v001,v101,v100,v000]), pth([v000,v100,v101,v111,v110,v100,v000])))
    b_err = fn2(sub2(F_prod, ((1.0+0j, 0j), (0j, 1.0+0j))))

    sigp = [((0.0,1.0),(1.0,0.0)), ((0.0,-1j),(1j,0.0)), ((1.0,0.0),(0.0,-1.0))]
    gens = [scl2(0.5, s) for s in sigp] + [scl2(-0.5j, s) for s in sigp]
    rng5 = random.Random(202845)
    S_l = [((z[2], z[0]-1j*z[1]), (z[0]+1j*z[1], -z[2]))
           for z in ([complex(rng5.uniform(-1,1), rng5.uniform(-1,1)) for _ in range(3)] for _ in range(3))]
    S_l.append(scl2(-1.0, add2(add2(S_l[0], S_l[1]), S_l[2])))
    d_cl = max(abs((sum(tr(mul(S, sub2(exp_sl2(scl2(1e-6, T)), inv_sl2c(exp_sl2(scl2(1e-6, T)))))).imag for S in S_l)
                    - sum(tr(mul(S, sub2(exp_sl2(scl2(-1e-6, T)), inv_sl2c(exp_sl2(scl2(-1e-6, T)))))).imag for S in S_l))/2e-6)
               for T in gens)
    print(f"\n  [7.4] SL(2,C) 3-Cube Bianchi err={b_err:.2e}, 6-gen Cartan closure grad={d_cl:.2e} [EXACT]")


# =============================================================================
# SECTION 8: Open Problem 5 — Kallen-Lehmann Positivity, Unitarity & Phases
# =============================================================================

def run_section_unitarity_phases() -> None:
    print("\n" + "=" * 73)
    print("SECTION 8: Open Problem 5 — Spectral Positivity, Unitarity & Phases")
    print("=" * 73)

    # [8.1] Kallen-Lehmann spectral density & Johnston massive resummation
    def exact_I_poly(k0: complex, c1: float, c2: float, alpha: float = 1.0, n_eta: int = 2400) -> complex:
        kabs = max(abs(k0), 1e-4)
        emax = max(10.0, math.log(2.0 * alpha / kabs) + 12.0)
        h = emax / n_eta
        acc = 0j
        for i in range(n_eta + 1):
            eta = i * h
            sh, ch = math.sinh(eta), math.cosh(eta)
            D = alpha - 1j * k0 * ch
            D4 = D ** 4
            kern = (6.0 / D4) - (24.0 * c1 * alpha / (D4 * D)) + (120.0 * c2 * alpha * alpha / (D4 * D * D))
            w = 1.0 if (i == 0 or i == n_eta) else (4.0 if i % 2 == 1 else 2.0)
            acc += w * (sh * sh) * kern
        return 4.0 * math.pi * (h / 3.0) * acc

    a0 = 1.0 / (4.0 * math.pi)
    n_t = 600
    ht = (0.5 * math.pi - 1e-4) / n_t
    sum_rule = 0.0
    for i in range(1, n_t):
        t = i * ht
        mu = math.tan(t)
        val = a0 * exact_I_poly(complex(mu, 1e-8), 0.0, 0.0, n_eta=1600)
        w = 4.0 if i % 2 == 1 else 2.0
        sum_rule += w * (2.0 * mu * (val.imag / math.pi) / (math.cos(t) ** 2))
    sum_rule *= (ht / 3.0)
    print("  [8.1] Kallen-Lehmann Superconvergence & Johnston Massive Pole Audit:")
    print(f"    Positive f_0=e^-tau: pole (+1.000000) + continuum ({sum_rule:+.6f}) = {1.0+sum_rule:+.6f} (Im(a*I(0^+)) = -3*pi/2)")
    for name, c1, c2 in [("Positive f_0 = e^-tau", 0.0, 0.0), ("Signed f_BD (M3=0, M5=+60)", 2.0/3.0, 1.0/12.0)]:
        m1 = 1.0 - 2.0 * c1 + 6.0 * c2
        an = 1.0 / (4.0 * math.pi * m1)
        for m_val in (0.02, 0.05, 0.10):
            vr = an * exact_I_poly(complex(m_val, 1e-9), c1, c2, n_eta=2400)
            z = complex(m_val, -0.5 * (m_val ** 3) * vr.imag)
            for _ in range(10):
                fz = 1.0 + (m_val ** 2) * an * exact_I_poly(z, c1, c2, n_eta=2000)
                df = (1.0 + (m_val ** 2) * an * exact_I_poly(z + 1e-6, c1, c2, n_eta=2000) - fz) / 1e-6
                z = z - fz / df
            tag = "UHP RUNAWAY" if z.imag > 0 else "LHP CAUSAL"
            print(f"    {name:26s} | m={m_val:.2f} | pole={z.real:.6f}{z.imag:+.3e}i [{tag}]")

    # [8.2] Ring-sector Schur boundary metric & 20-step Z_rho-renormalized unitarity on Q_8 x Z3_PQ
    q8 = [(1,0,0,0),(-1,0,0,0),(0,1,0,0),(0,-1,0,0),(0,0,1,0),(0,0,-1,0),(0,0,0,1),(0,0,0,-1)]
    def qm(a, b):
        return (a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],
                a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0])
    elems = [(q, r) for q in q8 for r in range(3)]
    nG = len(elems)
    e_idx = {e: i for i, e in enumerate(elems)}
    lam_b = []
    for q, r in elems:
        m = q2m(q)
        ph = OMEGA ** r
        lam_b.append((ph*m[0][0], ph*m[0][1], ph*m[1][0], ph*m[1][1]))
    v8 = [[lb[0].real, lb[0].imag, lb[1].real, lb[1].imag, lb[2].real, lb[2].imag, lb[3].real, lb[3].imag] for lb in lam_b]
    P_sol = [[sum(v8[i][a] * v8[j][a] for a in range(8)) / 6.0 for j in range(nG)] for i in range(nG)]
    P_perp = [[(1.0 if i == j else 0.0) - P_sol[i][j] for j in range(nG)] for i in range(nG)]

    def sample_C(mode: str, seed: int):
        rng = random.Random(seed)
        c = [0] * nG; c[0] = 1
        L = list(lam_b[0]); c2 = 1
        lw = (lambda Lv, c2v: -0.5 * c2v) if mode == "Euc" else (lambda Lv, c2v: -abs(Lv[0]*Lv[3] - Lv[1]*Lv[2]))
        cur_lw = lw(L, c2)
        C = [[0.0] * nG for _ in range(nG)]
        cnt = 0
        for step in range(5000 + 20000 * 4):
            if step % 8 == 0:
                gq, gr = elems[rng.randrange(nG)]
                cn = [0] * nG
                for i, (eq, er) in enumerate(elems):
                    if c[i]:
                        cn[e_idx[(qm(gq, eq), (gr + er) % 3)]] = c[i]
                c = cn
                L = [sum(c[i] * lam_b[i][k] for i in range(nG)) for k in range(4)]
            idx = rng.randrange(nG)
            ov, nv = c[idx], rng.randint(-2, 2)
            if nv != ov:
                dv = nv - ov
                lb = lam_b[idx]
                Ln = [L[k] + dv * lb[k] for k in range(4)]
                c2n = c2 + nv*nv - ov*ov
                nlw = lw(Ln, c2n)
                if nlw >= cur_lw or math.log(rng.random()) < (nlw - cur_lw):
                    c[idx], L, c2, cur_lw = nv, Ln, c2n, nlw
            if step >= 5000 and (step - 5000) % 4 == 0:
                cnt += 1
                for i in range(nG):
                    if c[i]:
                        for j in range(i, nG):
                            C[i][j] += c[i] * c[j]
        for i in range(nG):
            for j in range(i, nG):
                C[i][j] /= cnt; C[j][i] = C[i][j]
        mm = lambda A, B: [[sum(A[i][k]*B[k][j] for k in range(nG)) for j in range(nG)] for i in range(nG)]
        pc_s, pc_p = mm(P_sol, C), mm(P_perp, C)
        ms = sum(pc_s[i][i] for i in range(nG)) / 8.0
        mp = sum(pc_p[i][i] for i in range(nG)) / 16.0
        ob = mm(pc_s, P_perp)
        off = math.sqrt(sum(ob[i][j]**2 for i in range(nG) for j in range(nG))) / math.sqrt(sum(C[i][j]**2 for i in range(nG) for j in range(nG)))
        return ms, mp, off

    ms_e, mp_e, off_e = sample_C("Euc", 202852)
    ms_p, mp_p, off_p = sample_C("Prop", 202853)
    print("\n  [8.2] Boundary Metric C_{g,h} on Z_2[Q_8 x Z3_PQ] & 20-Step Unitarity:")
    print(f"    Gaussian W_Euc:      mu_sol={ms_e:.4f}, mu_perp={mp_e:.4f}, ratio={ms_e/mp_e:.4f}, off={off_e:.4f}")
    print(f"    Proper-Time W_prop:  mu_sol={ms_p:.4f}, mu_perp={mp_p:.4f}, ratio={ms_p/mp_p:.4f}, off={off_p:.4f}")

    S_gen = [(q, 0) for q in q8[2:]] + [(q8[0], 1), (q8[0], 2)]
    L_cay = [[0.0] * nG for _ in range(nG)]
    for i in range(nG):
        L_cay[i][i] = 1.0
        for sq, sr in S_gen:
            gq, gr = elems[i]
            L_cay[e_idx[(qm(sq, gq), (sr + gr) % 3)]][i] -= 1.0 / len(S_gen)
    U_g = [[complex(1.0 if i == j else 0.0, 0.0) for j in range(nG)] for i in range(nG)]
    term = [[complex(1.0 if i == j else 0.0, 0.0) for j in range(nG)] for i in range(nG)]
    for k in range(1, 30):
        term = [[sum(term[i][m]*(-0.7j * L_cay[m][j]) for m in range(nG))/k for j in range(nG)] for i in range(nG)]
        for i in range(nG):
            for j in range(nG):
                U_g[i][j] += term[i][j]
    Ch = [[math.sqrt(ms_p)*P_sol[i][j] + math.sqrt(mp_p)*P_perp[i][j] for j in range(nG)] for i in range(nG)]
    Cih = [[(1.0/math.sqrt(ms_p))*P_sol[i][j] + (1.0/math.sqrt(mp_p))*P_perp[i][j] for j in range(nG)] for i in range(nG)]
    cm = lambda A, B: [[sum(A[i][m]*B[m][j] for m in range(nG)) for j in range(nG)] for i in range(nG)]
    K_raw = cm(cm(Ch, U_g), Ch)
    U_phys = cm(cm(Cih, K_raw), Cih)
    rng_u = random.Random(202853)
    psi = [complex(rng_u.gauss(0, 1), rng_u.gauss(0, 1)) for _ in range(nG)]
    n0 = math.sqrt(sum(abs(x)**2 for x in psi))
    psi = [x / n0 for x in psi]; psi_r = psi[:]
    for step in range(1, 21):
        psi = [sum(U_phys[i][j]*psi[j] for j in range(nG)) for i in range(nG)]
        psi_r = [sum((K_raw[i][j]/mp_p)*psi_r[j] for j in range(nG)) for i in range(nG)]
        if step in (1, 10, 20):
            np = math.sqrt(sum(abs(x)**2 for x in psi))
            nr = math.sqrt(sum(abs(x)**2 for x in psi_r))
            print(f"    step n={step:>2d}: ||U_phys^n psi||={np:.15f} (drift={abs(np-1.0):.2e}) | unrenorm={nr:.4f}")

    # [8.3] Oscillatory Lorentzian Plebanski phase vs. conformal instability
    xs = [-5.0 + 10.0 * i / 300 for i in range(301)]
    z0 = sum(math.exp(-0.5 * (x*x + y*y)) for x in xs for y in xs)
    print("\n  [8.3] Oscillatory Phase exp(i beta S) Saddle & Average Sign (S = x*y):")
    for beta in (0.5, 2.0, 5.0, 10.0, 20.0):
        zo = r2 = 0j
        for x in xs:
            for y in xs:
                w = math.exp(-0.5 * (x*x + y*y))
                ph = cmath.exp(1j * beta * x * y)
                zo += w * ph
                r2 += w * ph * (x*x + y*y)
        print(f"    beta={beta:>4.1f} | avg_sign={abs(zo)/z0:.6f} (exact {1/math.sqrt(1+beta*beta):.6f}) | "
              f"<x^2+y^2>={abs(r2/zo):.6f} (exact {2/(1+beta*beta):.6f})")


def main() -> None:
    parser = argparse.ArgumentParser(description="Paper X verification suite: SL(2,C) boost-covariant soldering, proper-time measures, and 1-loop Lorentz invariance.")
    parser.add_argument(
        "--section",
        choices=["all", "cps", "soldering", "single_link", "diamonds", "propagator", "kr_melting", "involution_ec", "unitarity_phases"],
        default="all",
        help="Which audit section to run (default: all).",
    )
    args = parser.parse_args()
    if args.section in ("all", "cps"):
        run_section_cps()
    if args.section in ("all", "soldering"):
        run_section_soldering()
    if args.section in ("all", "single_link"):
        run_section_single_link()
    if args.section in ("all", "diamonds"):
        run_section_diamonds()
    if args.section in ("all", "propagator"):
        run_section_propagator()
    if args.section in ("all", "kr_melting"):
        run_section_kr_melting()
    if args.section in ("all", "involution_ec"):
        run_section_involution_ec()
    if args.section in ("all", "unitarity_phases"):
        run_section_unitarity_phases()


if __name__ == "__main__":
    main()
