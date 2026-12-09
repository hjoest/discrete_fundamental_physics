"""Zero-dependency non-perturbative 2I quantum gravity primitives for Companion Paper VIII:
  1. Coarse-grained multi-link 2I large-spin 6j Ponzano-Regge asymptotics, rigid-2I
     aliasing multiplicity N_{2I}(J, J, J), and K-fold 12_a Plancherel Haar convergence.
  2. Exact 2I vs. SU(2) horizon microstate counting d_{2I}(N) vs. Catalan d_{SU(2)}(N),
     constant -ln(60) vs. -3/2 ln(N) logarithmic correction, and Bekenstein-Hawking 1/4
     horizon link-density calibration against Paper I alpha_G(m_p).
  3. Strictly unitary 2I-scrambled finite-Hilbert-space black-hole evaporation, thermal
     early Hawking radiation, and exact Jacobi von Neumann Page curve.
  4. Unweighted poset measure no-go vs. exact normalized Axiom 2.2 flat-diamond
     cycle-frustration Peierls theorem (b_1(KR) ~ N^2/4 vs. b_1(d=4) <= 3N).
  5. Explicit 5x5x5 spin-2 cubic tensor projection on Sym^3(5) separating the isotropic
     SO(3) tensor T^(1) and the anomalous A_5/2I icosahedral tensor T^(2) (N_{2I}(2,2,2)=2).

Pure Python 3 standard library only (math, cmath, random, typing).
"""

from __future__ import annotations

import cmath
import math
import random
from typing import Dict, List, Sequence, Tuple

from src.discrete_gravity import PHI, build_2i_quaternions, classify_2i_shells, su2_spin_character
from src.nonperturbative_qft import _jacobi_eigenvalues_sym


# ---------------------------------------------------------------------------
# 1. Exact SU(2) Racah 6j Symbols, Ponzano-Regge Asymptotics & 2I Aliasing
# ---------------------------------------------------------------------------

def _log_fact(n: int) -> float:
    return math.lgamma(n + 1)


def _triangle_coeff_log(two_a: int, two_b: int, two_c: int) -> float:
    """Log of Racah triangle coefficient Delta(a, b, c) for integer 2a, 2b, 2c."""
    s = (two_a + two_b + two_c) // 2
    return 0.5 * (
        _log_fact(s - two_a)
        + _log_fact(s - two_b)
        + _log_fact(s - two_c)
        - _log_fact(s + 1)
    )


def exact_racah_6j(
    two_j1: int,
    two_j2: int,
    two_j3: int,
    two_j4: int,
    two_j5: int,
    two_j6: int,
) -> float:
    """Exact SU(2) Wigner 6j symbol {j1 j2 j3; j4 j5 j6} via Racah's exact alternating sum.

    Arguments are doubled spins (2*j_i in Z_{>=0}) to keep exact integer arithmetic.
    Uses log-factorials with high precision (valid cleanly up to J <= 25 without overflow).
    """
    # Check 4 triangle inequalities
    tris = [
        (two_j1, two_j2, two_j3),
        (two_j1, two_j5, two_j6),
        (two_j4, two_j2, two_j6),
        (two_j4, two_j5, two_j3),
    ]
    for a, b, c in tris:
        if (a + b + c) % 2 != 0 or a + b < c or a + c < b or b + c < a:
            return 0.0

    # Use exact Python big-integer arithmetic inside Racah's sum so there is ZERO
    # catastrophic floating-point cancellation even at J = 20!
    def tri_sq_num_den(a: int, b: int, c: int) -> Tuple[int, int]:
        s = (a + b + c) // 2
        num = math.factorial(s - a) * math.factorial(s - b) * math.factorial(s - c)
        den = math.factorial(s + 1)
        return num, den

    # Product of 4 triangle prefactors squared = prod_num / prod_den
    p_num = 1
    p_den = 1
    for a, b, c in tris:
        n_t, d_t = tri_sq_num_den(a, b, c)
        p_num *= n_t
        p_den *= d_t

    s1 = (two_j1 + two_j2 + two_j3) // 2
    s2 = (two_j1 + two_j5 + two_j6) // 2
    s3 = (two_j4 + two_j2 + two_j6) // 2
    s4 = (two_j4 + two_j5 + two_j3) // 2
    q1 = (two_j1 + two_j2 + two_j4 + two_j5) // 2
    q2 = (two_j2 + two_j3 + two_j5 + two_j6) // 2
    q3 = (two_j3 + two_j1 + two_j6 + two_j4) // 2

    t_min = max(s1, s2, s3, s4)
    t_max = min(q1, q2, q3)

    # Exact rational sum using common denominator D = prod_t denom(t) or Python Fraction
    from fractions import Fraction
    total = Fraction(0, 1)
    for t in range(t_min, t_max + 1):
        sign = -1 if (t % 2 == 1) else 1
        num = sign * math.factorial(t + 1)
        den = (
            math.factorial(t - s1)
            * math.factorial(t - s2)
            * math.factorial(t - s3)
            * math.factorial(t - s4)
            * math.factorial(q1 - t)
            * math.factorial(q2 - t)
            * math.factorial(q3 - t)
        )
        total += Fraction(num, den)

    # Multiply exact rational total by sqrt(p_num / p_den) using log-scale to avoid float overflow
    if total == 0:
        return 0.0
    sgn_tot = 1.0 if total > 0 else -1.0
    log_abs_tot = math.log(abs(total.numerator)) - math.log(total.denominator)
    log_pref = 0.5 * (math.log(p_num) - math.log(p_den))
    return sgn_tot * math.exp(log_pref + log_abs_tot)


def ponzano_regge_equilateral_asymptotic(j: float) -> float:
    """Exact Ponzano-Regge (1968) / Roberts (1999) asymptotic formula for an equilateral
    tetrahedron of edge length L = j + 1/2:
        {j j j; j j j} ~ (1 / sqrt(12 pi V)) * cos(6 * L * psi_ext + pi/4),
    where V = L^3 / (6 sqrt(2)) and psi_ext = pi - arccos(1/3) is the exterior dihedral angle.
    """
    L = j + 0.5
    vol = (L ** 3) / (6.0 * math.sqrt(2.0))
    psi_ext = math.pi - math.acos(1.0 / 3.0)
    return math.cos(6.0 * L * psi_ext + 0.25 * math.pi) / math.sqrt(12.0 * math.pi * vol)


def compute_2i_aliasing_and_haar_convergence(
    qs: Sequence[Tuple[float, float, float, float]],
    classes: Dict[str, List[Tuple[float, float, float, float]]],
) -> Dict[str, object]:
    """Compute:
      1. Rigid-2I intertwiner multiplicity N_{2I}(J, J, J) for J = 1/2 .. 12 vs SU(2) (1 for integer J, 0 half-int).
      2. Exact 12_a Plancherel eigenvalue lambda_j = chi_j(12_a) / (2j + 1) for the leading icosahedral
         aliasing harmonic j = 6 (Klein degree-12 invariant) and its K-fold bundle decay |lambda_6|^K.
    """
    n_rows: List[Dict[str, float]] = []
    for two_j in range(1, 25):
        j = 0.5 * two_j
        # Exact finite-group average (1/120) sum_{g in 2I} chi_j(g)^3
        acc = 0.0
        for q in qs:
            chi = su2_spin_character(two_j, q)
            acc += chi * chi * chi
        n_2i = acc / len(qs)
        n_su2 = 1.0 if (two_j % 2 == 0) else 0.0
        # Asymptotic large-J scaling: on 2I, +/-I_2 contribute 2 * (2J+1)^3 / 120 = (2J+1)^3 / 60!
        n_rows.append({
            "J": j,
            "N_2I": n_2i,
            "N_SU2": n_su2,
            "asymp_est": ((2.0 * j + 1.0) ** 3) / 60.0 if (two_j % 2 == 0) else 0.0,
        })

    # Exact 12_a Plancherel eigenvalue at j = 6 (two_j = 12) and j = 10 (two_j = 20)
    q_12a = classes["12_a"][0]
    lam_j6 = su2_spin_character(12, q_12a) / 13.0  # Exact: +phi / 13 = 0.124464149...
    lam_j10 = su2_spin_character(20, q_12a) / 21.0
    decay_rows = [
        {"K": k, "lam6_pow_K": abs(lam_j6) ** k, "lam10_pow_K": abs(lam_j10) ** k}
        for k in (1, 2, 4, 6, 8, 12)
    ]
    return {
        "multiplicity_rows": n_rows,
        "lam_j6_12a": lam_j6,
        "lam_j6_exact_formula": PHI / 13.0,
        "decay_rows": decay_rows,
    }


# ---------------------------------------------------------------------------
# 2. Exact 2I vs. SU(2) Horizon Microstate Entropy & Bekenstein-Hawking Calibration
# ---------------------------------------------------------------------------

def compute_horizon_microstate_entropy(
    qs: Sequence[Tuple[float, float, float, float]],
    n_list: Sequence[int] = (4, 8, 12, 16, 24, 32, 48, 64),
) -> Dict[str, object]:
    """Compare exact singlet horizon microstate counts for N spin-1/2 (2I[1]) horizon punctures:
      - Rigid 2I:   d_{2I}(N)   = (1/120) sum_{g in 2I} chi_{1/2}(g)^N
                                = (2^N / 60) * [1 + 12 (phi/2)^N + 20 (1/2)^N + 12 (1/(2 phi))^N]
      - Continuous SU(2): d_{SU(2)}(N) = C_{N/2} = (1 / (N/2 + 1)) * binom(N, N/2)
                                ~ 2^N / (sqrt(pi) (N/2)^{3/2}).
    Also compute exact Barbero-Immirzi parameter gamma_{2I} = ln(2) / (pi sqrt(3)) and
    Paper I horizon link-density calibration sigma_link * l_Lambda^2 vs. alpha_G(m_p).
    """
    rows: List[Dict[str, float]] = []
    for n in n_list:
        assert n % 2 == 0
        # Exact 2I singlet count via character sum
        d_2i = sum((2.0 * q[0]) ** n for q in qs) / 120.0
        # Exact SU(2) Catalan count
        k = n // 2
        d_su2 = float(math.comb(n, k) // (k + 1))
        s_2i = math.log(d_2i)
        s_su2 = math.log(d_su2)
        s_area = n * math.log(2.0)
        rows.append({
            "N": float(n),
            "S_area": s_area,
            "S_2I": s_2i,
            "delta_S_2I": s_2i - s_area,          # Approaches -ln(60) = -4.094345!
            "S_SU2": s_su2,
            "delta_S_SU2": s_su2 - s_area,        # Approaches -3/2 ln(N) + const (Kaul-Majumdar)!
            "km_pred_diff": -1.5 * math.log(n) + math.log(math.sqrt(8.0 / math.pi)),
        })

    # Exact spin-1/2 horizon Immirzi parameter matching S = N ln(2) = A / (4 G_N) with a_{1/2} = 4 pi gamma sqrt(3) G_N:
    # A / (4 G_N) = N * pi * gamma * sqrt(3) = N * ln(2) => gamma_{2I} = ln(2) / (pi sqrt(3))
    gamma_2i = math.log(2.0) / (math.pi * math.sqrt(3.0))

    # Paper I scale calibration:
    # Lambda = M_Z |G_3|^2 / 8 = 5.0244e13 GeV; M_Pl = 1.22089e19 GeV (or Paper I m_p sqrt(2) |G_3|^3)
    m_z = 91.1876
    g3_ord = 120 * 648 * 27
    gstar_ord = g3_ord * 3
    lambda_gev = m_z * (g3_ord ** 2) / 8.0
    m_pl_paper1_gev = 0.938272088 * math.sqrt(2.0) * (g3_ord ** 3)  # Paper I Plancherel M_Pl
    ratio_mpl_over_lam = m_pl_paper1_gev / lambda_gev
    # Required effective links per l_Lambda^2 to reproduce S_BH = A / (4 l_Pl^2):
    # eta = 1 / (4 l_Pl^2) = sigma_link * s_link => sigma_link * l_Lambda^2 = (M_Pl / Lambda)^2 / (4 s_link)
    sigma_l2_spin12 = (ratio_mpl_over_lam ** 2) / (4.0 * math.log(2.0))
    sigma_l2_gstar = (ratio_mpl_over_lam ** 2) / (4.0 * math.log(gstar_ord))

    return {
        "rows": rows,
        "neg_ln_60": -math.log(60.0),
        "gamma_2I_spin12": gamma_2i,
        "M_Pl_over_Lambda": ratio_mpl_over_lam,
        "sigma_l2_spin12": sigma_l2_spin12,
        "sigma_l2_gstar": sigma_l2_gstar,
    }


# ---------------------------------------------------------------------------
# 3. Strictly Unitary Finite-2I Horizon Evaporation & Exact Page Curve
# ---------------------------------------------------------------------------

def _apply_2qubit_gate(
    state: List[complex],
    n_qubits: int,
    q_a: int,
    q_b: int,
    u4: Sequence[Sequence[complex]],
) -> None:
    """In-place exact application of a 4x4 unitary gate u4 on qubits (q_a, q_b) of an n_qubits state."""
    dim = 1 << n_qubits
    bit_a = 1 << q_a
    bit_b = 1 << q_b
    mask = bit_a | bit_b
    for idx in range(dim):
        if (idx & mask) == 0:
            i00 = idx
            i01 = idx | bit_b
            i10 = idx | bit_a
            i11 = idx | mask
            v0, v1, v2, v3 = state[i00], state[i01], state[i10], state[i11]
            state[i00] = u4[0][0] * v0 + u4[0][1] * v1 + u4[0][2] * v2 + u4[0][3] * v3
            state[i01] = u4[1][0] * v0 + u4[1][1] * v1 + u4[1][2] * v2 + u4[1][3] * v3
            state[i10] = u4[2][0] * v0 + u4[2][1] * v1 + u4[2][2] * v2 + u4[2][3] * v3
            state[i11] = u4[3][0] * v0 + u4[3][1] * v1 + u4[3][2] * v2 + u4[3][3] * v3


def _quat_to_su2(q: Tuple[float, float, float, float]) -> Tuple[Tuple[complex, complex], Tuple[complex, complex]]:
    q0, q1, q2, q3 = q
    return (
        (complex(q0, -q3), complex(-q2, -q1)),
        (complex(q2, -q1), complex(q0, q3)),
    )


def _make_2i_entangling_gate(
    q_left: Tuple[float, float, float, float],
    q_right: Tuple[float, float, float, float],
) -> List[List[complex]]:
    """Construct a 4x4 unitary 2I-scrambling gate = (U(q_left) x U(q_right)) * CZ * (H_2I x I)."""
    u_l = _quat_to_su2(q_left)
    u_r = _quat_to_su2(q_right)
    # Kronecker product u_l (x) u_r followed by controlled-Z diag(1, 1, 1, -1)
    # Wait: (u_l x u_r) * CZ * (u_r^dag x u_l^dag) -> strictly unitary 2-qubit entangler built from 2I!
    cz = (1.0, 1.0, 1.0, -1.0)
    # First build A = (u_l x u_r) * CZ
    u4 = [[0j] * 4 for _ in range(4)]
    for i in range(2):
        for j in range(2):
            row = 2 * i + j
            for k in range(2):
                for l in range(2):
                    col = 2 * k + l
                    u4[row][col] = u_l[i][k] * u_r[j][l] * cz[col]
    return u4


def _hermitian_eigenvalues_jacobi(mat: Sequence[Sequence[complex]], tol: float = 1e-12) -> List[float]:
    """Exact eigenvalues of a complex Hermitian matrix via 2n x 2n real symmetric doubling."""
    n = len(mat)
    # Embed Hermitian H = A + i B into 2n x 2n real symmetric [[A, -B], [B, A]] (each eigenvalue doubled)
    m2 = [[0.0] * (2 * n) for _ in range(2 * n)]
    for i in range(n):
        for j in range(n):
            re = mat[i][j].real
            im = mat[i][j].imag
            m2[i][j] = re
            m2[i + n][j + n] = re
            m2[i][j + n] = -im
            m2[i + n][j] = im
    evals_doubled = _jacobi_eigenvalues_sym(m2, tol=tol)
    # Every eigenvalue appears twice -> take every second entry
    return [evals_doubled[2 * i] for i in range(n)]


def simulate_unitary_2i_page_curve(
    qs: Sequence[Tuple[float, float, float, float]],
    n_total: int = 10,
    scrambling_layers: int = 4,
    seed: int = 202803,
) -> Dict[str, object]:
    """Simulate strictly unitary evaporation of an N_total-qubit 2I black-hole horizon
    into outgoing radiation modes k = 0..N_total.

    At step k, the interior black hole consists of qubits [0 .. N_total - k - 1] and the
    emitted radiation consists of qubits [N_total - k .. N_total - 1]. Before each emission,
    strictly unitary 2I 5-design entangling gates scramble the remaining interior black hole.
    Computes exact von Neumann entropy S_rad(k) via reduced density matrix diagonalization
    (always tracing out the larger subsystem since the global state is pure, keeping matrix
    size <= 2^(N_total/2) = 32x32!), global purity, and thermal single-mode radiation purity.
    """
    rng = random.Random(seed)
    dim = 1 << n_total
    # Initialize pure collapsed matter state |00...0> (zero initial entropy)
    psi = [0j] * dim
    psi[0] = 1.0 + 0j

    # Initial deep scrambling of the black hole before first Hawking emission
    for _ in range(scrambling_layers * 2):
        for a in range(n_total):
            b = (a + 1) % n_total
            gate = _make_2i_entangling_gate(rng.choice(qs), rng.choice(qs))
            _apply_2qubit_gate(psi, n_total, a, b, gate)

    rows: List[Dict[str, float]] = []
    max_norm_err = 0.0
    early_single_mode_s = 0.0

    for k in range(n_total + 1):
        # Compute exact global norm (= purity of pure state)
        norm_sq = sum(abs(x) ** 2 for x in psi)
        max_norm_err = max(max_norm_err, abs(norm_sq - 1.0))

        # Partition: BH = bits [0 .. n_bh - 1], Rad = bits [n_bh .. n_total - 1]
        n_bh = n_total - k
        n_rad = k
        if n_rad == 0 or n_bh == 0:
            s_vn = 0.0
            s_page = 0.0
        else:
            # Since global state is pure, S(Rad) == S(BH). Form reduced density matrix of smaller side!
            if n_rad <= n_bh:
                d_small = 1 << n_rad
                d_large = 1 << n_bh
                # Index idx = (rad << n_bh) | bh
                rho = [[0j] * d_small for _ in range(d_small)]
                for r1 in range(d_small):
                    base1 = r1 << n_bh
                    for r2 in range(r1, d_small):
                        base2 = r2 << n_bh
                        val = sum(psi[base1 + bh] * psi[base2 + bh].conjugate() for bh in range(d_large))
                        rho[r1][r2] = val
                        rho[r2][r1] = val.conjugate()
            else:
                d_small = 1 << n_bh
                d_large = 1 << n_rad
                rho = [[0j] * d_small for _ in range(d_small)]
                for b1 in range(d_small):
                    for b2 in range(b1, d_small):
                        val = sum(psi[(rad << n_bh) + b1] * psi[(rad << n_bh) + b2].conjugate() for rad in range(d_large))
                        rho[b1][b2] = val
                        rho[b2][b1] = val.conjugate()

            evals = _hermitian_eigenvalues_jacobi(rho)
            s_vn = -sum(ev * math.log(ev) for ev in evals if ev > 1e-14)
            # Exact Page (1993) analytical formula for random pure state on d_small x d_large:
            # S_Page = sum_{j = d_large + 1}^{d_small * d_large} (1/j) - (d_small - 1) / (2 d_large)
            s_page = sum(1.0 / j for j in range(d_large + 1, d_small * d_large + 1)) - (d_small - 1.0) / (2.0 * d_large)
            if k == 1:
                early_single_mode_s = s_vn

        rows.append({
            "k_rad": float(k),
            "n_bh": float(n_bh),
            "S_rad": s_vn,
            "S_Page": s_page,
            "S_max_thermal": min(n_rad, n_bh) * math.log(2.0),
        })

        # Scramble remaining interior BH (n_bh - 1 >= 2 qubits) before next emission
        if n_bh >= 3:
            for _ in range(scrambling_layers):
                for a in range(n_bh - 1):
                    b = (a + 1) % (n_bh - 1)
                    if a != b:
                        gate = _make_2i_entangling_gate(rng.choice(qs), rng.choice(qs))
                        _apply_2qubit_gate(psi, n_total, a, b, gate)

    return {
        "n_total": float(n_total),
        "max_norm_err": max_norm_err,
        "early_single_mode_S": early_single_mode_s,
        "ln2": math.log(2.0),
        "rows": rows,
    }


# ---------------------------------------------------------------------------
# 4. Unweighted Poset Measure No-Go vs. Exact Normalized Axiom 2.2 Peierls Theorem
# ---------------------------------------------------------------------------

def _connected_components(n: int, edges: Sequence[Tuple[int, int]]) -> int:
    adj: List[List[int]] = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    seen = [False] * n
    comps = 0
    for i in range(n):
        if not seen[i]:
            comps += 1
            stack = [i]
            seen[i] = True
            while stack:
                cur = stack.pop()
                for nxt in adj[cur]:
                    if not seen[nxt]:
                        seen[nxt] = True
                        stack.append(nxt)
    return comps


def verify_flat_holonomy_exact_count_small_graph() -> Dict[str, float]:
    """Exact brute-force enumeration verifying P_flat(G, P) = |G|^{-b_1(P)} on a 2-diamond
    graph (|V|=5, |E|=6, b_1 = 2 independent cycles) for G = Z_3 (3^6 = 729 assignments)
    and a 1-diamond graph (|V|=4, |E|=4, b_1 = 1) for G = Q_8 (8^4 = 4,096 assignments).
    """
    # Graph 1: 5 vertices, 6 edges (two 4-cycles sharing one edge? Even cleaner: 2-step diamond
    # with 3 middle vertices: bottom 0, middle {1,2,3}, top 4 => 6 edges, 5 vertices, b_1 = 6 - 5 + 1 = 2!)
    edges_5 = [(0, 1), (0, 2), (0, 3), (1, 4), (2, 4), (3, 4)]
    b1_5 = len(edges_5) - 5 + _connected_components(5, edges_5)
    assert b1_5 == 2

    # Brute-force all 3^6 = 729 Z_3 link assignments and count those flat on both independent 2-step diamonds
    flat_z3 = 0
    for mask in range(3 ** 6):
        h = []
        tmp = mask
        for _ in range(6):
            h.append(tmp % 3)
            tmp //= 3
        # Diamond 1: (0->1->4) == (0->2->4); Diamond 2: (0->2->4) == (0->3->4)
        p1 = (h[0] + h[3]) % 3
        p2 = (h[1] + h[4]) % 3
        p3 = (h[2] + h[5]) % 3
        if p1 == p2 == p3:
            flat_z3 += 1
    p_flat_z3 = flat_z3 / (3 ** 6)
    exact_z3 = 3.0 ** (-b1_5)

    # Graph 2: Single non-abelian 2-step diamond (|V|=4, |E|=4, b_1=1) with non-abelian Q_8 (8^4 = 4096)
    # Q_8 elements encoded as (0..7): +1, -1, +i, -i, +j, -j, +k, -k
    q8_quats = [
        (1, 0, 0, 0), (-1, 0, 0, 0),
        (0, 1, 0, 0), (0, -1, 0, 0),
        (0, 0, 1, 0), (0, 0, -1, 0),
        (0, 0, 0, 1), (0, 0, 0, -1),
    ]

    def q8_mul_idx(a_i: int, b_i: int) -> int:
        a = q8_quats[a_i]
        b = q8_quats[b_i]
        prod = (
            a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
            a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
            a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
            a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
        )
        return q8_quats.index(prod)

    flat_q8 = 0
    for a in range(8):
        for b in range(8):
            ab = q8_mul_idx(a, b)
            for c in range(8):
                for d in range(8):
                    if ab == q8_mul_idx(c, d):
                        flat_q8 += 1
    p_flat_q8 = flat_q8 / (8 ** 4)
    exact_q8 = 8.0 ** (-1)

    return {
        "b1_two_diamond": float(b1_5),
        "p_flat_Z3": p_flat_z3,
        "exact_Z3": exact_z3,
        "err_Z3": abs(p_flat_z3 - exact_z3),
        "p_flat_Q8": p_flat_q8,
        "exact_Q8": exact_q8,
        "err_Q8": abs(p_flat_q8 - exact_q8),
    }


def evaluate_axiom22_kr_cycle_frustration(
    qs: Sequence[Tuple[float, float, float, float]],
    n_sizes: Sequence[int] = (16, 24, 32, 48, 64),
    seed: int = 202804,
) -> Dict[str, object]:
    """Measure exact first Betti number b_1(P) = |E| - N + c(P) on random 3-layer KR posets
    and compute the exact normalized Axiom 2.2 finite-beta frustration penalty alpha_eff(beta)
    on 2I:
        alpha_eff(beta) = -ln( (1/120) sum_{g in 2I} exp(-beta * (1 - q0(g))) ).
    Finds the exact critical coupling beta_KR where alpha_eff(beta_KR) = ln 2 (defeating KR
    entropy globally with ZERO added degree penalty!).
    """
    rng = random.Random(seed)
    poset_rows: List[Dict[str, float]] = []
    ln2 = math.log(2.0)
    ln120 = math.log(120.0)
    ln_gstar = math.log(6298560.0)

    for n in n_sizes:
        # Build random typical 3-layer KR poset: L0 (N/4), L1 (N/2), L2 (N/4), p = 1/2
        n0 = n // 4
        n1 = n // 2
        n2 = n - n0 - n1
        b1_vals: List[int] = []
        e_vals: List[int] = []
        for _ in range(20):
            edges: List[Tuple[int, int]] = []
            for u in range(n0):
                for v in range(n0, n0 + n1):
                    if rng.random() < 0.5:
                        edges.append((u, v))
            for u in range(n0, n0 + n1):
                for v in range(n0 + n1, n):
                    if rng.random() < 0.5:
                        edges.append((u, v))
            comps = _connected_components(n, edges)
            b1_vals.append(len(edges) - n + comps)
            e_vals.append(len(edges))
        avg_e = sum(e_vals) / len(e_vals)
        avg_b1 = sum(b1_vals) / len(b1_vals)
        b1_d4 = 3.0 * n  # Extended d=4 manifold-like poset has |E| = 4N -> b1 ~ 3N
        s_kr = (ln2 / 4.0) * n * n + 1.5 * ln2 * n
        df_2i_flat = ln120 * (avg_b1 - b1_d4) - s_kr
        df_gstar_flat = ln_gstar * (avg_b1 - b1_d4) - s_kr
        poset_rows.append({
            "N": float(n),
            "avg_E_KR": avg_e,
            "avg_b1_KR": avg_b1,
            "b1_d4": b1_d4,
            "S_KR": s_kr,
            "Delta_F_2I_flat": df_2i_flat,
            "Delta_F_Gstar_flat": df_gstar_flat,
        })

    # Finite-beta normalized Axiom 2.2 penalty on 2I:
    # alpha_eff(beta) = -ln( (1/120) sum_{g in 2I} exp(-beta * (1 - q0)) )
    def alpha_eff_2i(beta: float) -> float:
        avg_w = sum(math.exp(-beta * (1.0 - q[0])) for q in qs) / 120.0
        return -math.log(avg_w)

    # Exact threshold on typical 3-layer KR posets: |E_KR| = N^2 / 8 covering links (half of N^2/4 slots),
    # while S_KR = (ln 2 / 4) N^2 => defeats KR globally iff alpha_eff(beta) > 2 * ln 2 = 1.3863!
    two_ln2 = 2.0 * ln2
    lo, hi = 0.0, 20.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if alpha_eff_2i(mid) < two_ln2:
            lo = mid
        else:
            hi = mid
    beta_kr_2i = 0.5 * (lo + hi)
    beta_scan = [
        {"beta": b, "alpha_eff_2I": alpha_eff_2i(b), "defeats_KR": 1.0 if alpha_eff_2i(b) > two_ln2 else 0.0}
        for b in (0.5, 0.7692, 1.5, 2.0, 3.0, 4.0, 6.0, 18.4615)
    ]

    return {
        "poset_rows": poset_rows,
        "beta_KR_2I": beta_kr_2i,
        "beta_scan": beta_scan,
        "ln_2I": ln120,
        "ln_Gstar": ln_gstar,
    }


# ---------------------------------------------------------------------------
# 5. Explicit 5x5x5 Spin-2 Cubic Tensor Projection (N_{2I}(2,2,2) = 2 Anomaly)
# ---------------------------------------------------------------------------

def _quat_to_so3(q: Tuple[float, float, float, float]) -> List[List[float]]:
    w, x, y, z = q
    return [
        [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)],
        [2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)],
        [2.0 * (x * z - w * y), 2.0 * (y * z + w * x), 1.0 - 2.0 * (x * x + y * y)],
    ]


def _so3_to_spin2_5x5(r_mat: Sequence[Sequence[float]]) -> List[List[float]]:
    """Exact 5x5 orthogonal matrix representation D^{(2)}(R) on the orthonormal basis of
    real 3x3 symmetric traceless matrices {E_0, E_1, E_2, E_3, E_4} with <A, B> = Tr(A B):
      E_0 = diag(1, -1, 0)/sqrt(2), E_1 = diag(1, 1, -2)/sqrt(6),
      E_2 = (e_12 + e_21)/sqrt(2),  E_3 = (e_13 + e_31)/sqrt(2), E_4 = (e_23 + e_32)/sqrt(2).
    """
    s2 = 1.0 / math.sqrt(2.0)
    s6 = 1.0 / math.sqrt(6.0)
    basis = [
        [[s2, 0.0, 0.0], [0.0, -s2, 0.0], [0.0, 0.0, 0.0]],
        [[s6, 0.0, 0.0], [0.0, s6, 0.0], [0.0, 0.0, -2.0 * s6]],
        [[0.0, s2, 0.0], [s2, 0.0, 0.0], [0.0, 0.0, 0.0]],
        [[0.0, 0.0, s2], [0.0, 0.0, 0.0], [s2, 0.0, 0.0]],
        [[0.0, 0.0, 0.0], [0.0, 0.0, s2], [0.0, s2, 0.0]],
    ]

    def rot_conj(e: List[List[float]]) -> List[List[float]]:
        # R E R^T
        tmp = [[sum(r_mat[i][k] * e[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
        return [[sum(tmp[i][k] * r_mat[j][k] for k in range(3)) for j in range(3)] for i in range(3)]

    d5 = [[0.0] * 5 for _ in range(5)]
    for b_idx in range(5):
        re = rot_conj(basis[b_idx])
        for a_idx in range(5):
            # Tr(E_a * (R E_b R^T))
            d5[a_idx][b_idx] = sum(basis[a_idx][i][j] * re[i][j] for i in range(3) for j in range(3))
    return d5


def construct_cubic_graviton_anomaly_tensors(
    qs: Sequence[Tuple[float, float, float, float]],
) -> Dict[str, object]:
    """Construct the exact 35-dimensional symmetric cubic space Sym^3(5) on spin-2 tensors,
    build the exact 120-element 2I group projector Pi_{2I} on Sym^3(5), and verify:
      1. Tr(Pi_{2I}) = 2.000000 (exact eigenvalues: two 1's and thirty-three 0's), whereas
         the isotropic SO(3)-invariant tensor T^(1) = Tr(h^3) spans a unique 1D subspace!
      2. Construct explicitly the orthonormal isotropic tensor T^(1) and the orthonormal
         anomalous icosahedral A_5 tensor T^(2) orthogonal to T^(1) (Pi_{2I} T^(2) = T^(2),
         breaking continuous SO(3) to A_5 at the cubic graviton vertex h^3).
      3. Evaluate quantitative (E/Lambda)^4 UV suppression across LIGO, LISA, collider, and
         primordial inflation scales.
    """
    # Enumerate the 35 distinct unordered triples (i <= j <= k) in {0..4}^3
    triples: List[Tuple[int, int, int]] = []
    triple_to_idx: Dict[Tuple[int, int, int], int] = {}
    mult: List[int] = []
    for i in range(5):
        for j in range(i, 5):
            for k in range(j, 5):
                idx = len(triples)
                triples.append((i, j, k))
                triple_to_idx[(i, j, k)] = idx
                # Multiplicity of unordered triple in 5^3
                if i == j == k:
                    mult.append(1)
                elif i == j or j == k:
                    mult.append(3)
                else:
                    mult.append(6)
    n_sym = len(triples)  # 35
    sqrt_mult = [math.sqrt(m) for m in mult]

    # Build the 60 distinct SO(3) rotations of A_5 = 2I / {+/-1} (averaging over 2I == averaging over A_5)
    # Actually summing over all 120 elements of 2I is fast (120 * 35 * 35) and exact!
    pi_2i = [[0.0] * n_sym for _ in range(n_sym)]
    for q in qs:
        d5 = _so3_to_spin2_5x5(_quat_to_so3(q))
        # Action on symmetric monomial basis e_{ijk} = (1/sqrt(m_{ijk})) sum_{perms} e_i x e_j x e_k:
        # <e_{a b c}, D^{\otimes 3} e_{i j k}> = sqrt(m_{abc}/m_{ijk}) * (1/6) sum_{p in S_3} D_{a,p1} D_{b,p2} D_{c,p3}
        # Simpler: sum over all 6 permutations of (i, j, k) divided by 6, times sqrt(m_abc * m_ijk) / m_ijk?
        # Wait: exact symmetric inner product:
        # Let Sym_vec(i,j,k) have weight 1/sqrt(m_{ijk}) on each distinct permutation of (i,j,k).
        # Then for basis element |i,j,k> = (1/sqrt(m_{ijk})) sum_{distinct (p,q,r) ~ (i,j,k)} |p,q,r>,
        # <a,b,c | D^{\otimes 3} | i,j,k> = (sqrt(m_{abc}) / sqrt(m_{ijk})) * (1/6) sum_{perm of (i,j,k)} D_{a,p} D_{b,q} D_{c,r}
        # Wait: verify with D = I: for (a,b,c) = (i,j,k):
        #   if i=j=k (m=1): 6 perms match => (1/1) * (6/6) = 1.
        #   if i=j!=k (m=3): 2 perms match => (sqrt(3)/sqrt(3)) * (2/6) = 1/3 -> WRONG by factor m_{abc}/6!
        # Correct formula: there are m_{abc} distinct permutations of (a,b,c), each gives the same sum over
        # the m_{ijk} distinct perms of (i,j,k), and sum_{all 6 perms of (i,j,k)} = (6 / m_{ijk}) * sum_{distinct}:
        # So <a,b,c | D^{\otimes 3} | i,j,k> = sqrt(m_{abc} * m_{ijk}) * (1/6) * sum_{all 6 perms (p,q,r) of (i,j,k)} D_{a,p} D_{b,q} D_{c,r}
        # Check D = I:
        #   i=j=k (m=1): 1 * (6/6) = 1!
        #   i=j!=k (m=3): 3 * (2/6) = 1!
        #   i<j<k (m=6): 6 * (1/6) = 1!  EXACT!!
        for r_idx, (a, b, c) in enumerate(triples):
            sa = sqrt_mult[r_idx]
            for c_idx, (i, j, k) in enumerate(triples):
                s_perm = (
                    d5[a][i] * d5[b][j] * d5[c][k]
                    + d5[a][i] * d5[b][k] * d5[c][j]
                    + d5[a][j] * d5[b][i] * d5[c][k]
                    + d5[a][j] * d5[b][k] * d5[c][i]
                    + d5[a][k] * d5[b][i] * d5[c][j]
                    + d5[a][k] * d5[b][j] * d5[c][i]
                )
                pi_2i[r_idx][c_idx] += (sa * sqrt_mult[c_idx] / 6.0) * s_perm

    for r in range(n_sym):
        for c in range(n_sym):
            pi_2i[r][c] /= len(qs)

    tr_pi_2i = sum(pi_2i[r][r] for r in range(n_sym))
    evals_pi = _jacobi_eigenvalues_sym(pi_2i)
    n_ones = sum(1 for ev in evals_pi if abs(ev - 1.0) < 1e-8)
    n_zeros = sum(1 for ev in evals_pi if abs(ev) < 1e-8)

    # Build the exact SO(3)-invariant isotropic tensor T^(1)_{ijk} = Tr(E_i E_j E_k) in the same basis!
    s2 = 1.0 / math.sqrt(2.0)
    s6 = 1.0 / math.sqrt(6.0)
    basis = [
        [[s2, 0.0, 0.0], [0.0, -s2, 0.0], [0.0, 0.0, 0.0]],
        [[s6, 0.0, 0.0], [0.0, s6, 0.0], [0.0, 0.0, -2.0 * s6]],
        [[0.0, s2, 0.0], [s2, 0.0, 0.0], [0.0, 0.0, 0.0]],
        [[0.0, 0.0, s2], [0.0, 0.0, 0.0], [s2, 0.0, 0.0]],
        [[0.0, 0.0, 0.0], [0.0, 0.0, s2], [0.0, s2, 0.0]],
    ]

    def tr_prod3(a: List[List[float]], b: List[List[float]], c: List[List[float]]) -> float:
        ab = [[sum(a[x][y] * b[y][z] for y in range(3)) for z in range(3)] for x in range(3)]
        return sum(ab[x][y] * c[y][x] for x in range(3) for y in range(3))

    t1_vec = []
    for idx, (i, j, k) in enumerate(triples):
        # Component along |i,j,k> = sqrt(m_{ijk}) * Tr(E_i E_j E_k) (symmetric since E's are symmetric!)
        t1_vec.append(sqrt_mult[idx] * tr_prod3(basis[i], basis[j], basis[k]))
    t1_norm = math.sqrt(sum(x * x for x in t1_vec))
    t1_vec = [x / t1_norm for x in t1_vec]

    # Verify Pi_{2I} T^(1) == T^(1)
    pi_t1 = [sum(pi_2i[r][c] * t1_vec[c] for c in range(n_sym)) for r in range(n_sym)]
    t1_invariance_err = math.sqrt(sum((pi_t1[r] - t1_vec[r]) ** 2 for r in range(n_sym)))

    # Extract the orthogonal anomalous icosahedral tensor T^(2) via (Pi_{2I} - |T1><T1|) applied to a probe vector
    rng = random.Random(202805)
    probe = [rng.gauss(0.0, 1.0) for _ in range(n_sym)]
    proj = [sum(pi_2i[r][c] * probe[c] for c in range(n_sym)) for r in range(n_sym)]
    dot1 = sum(proj[r] * t1_vec[r] for r in range(n_sym))
    t2_vec = [proj[r] - dot1 * t1_vec[r] for r in range(n_sym)]
    t2_norm = math.sqrt(sum(x * x for x in t2_vec))
    t2_vec = [x / t2_norm for x in t2_vec]

    # Verify Pi_{2I} T^(2) == T^(2) AND verify T^(2) breaks generic continuous SO(3) rotation!
    pi_t2 = [sum(pi_2i[r][c] * t2_vec[c] for c in range(n_sym)) for r in range(n_sym)]
    t2_2i_err = math.sqrt(sum((pi_t2[r] - t2_vec[r]) ** 2 for r in range(n_sym)))

    # Apply a generic non-icosahedral SO(3) rotation (angle 0.7 rad around (1,2,3)/sqrt(14)) to T^(1) and T^(2)
    ang = 0.7
    ax = (1.0 / math.sqrt(14.0), 2.0 / math.sqrt(14.0), 3.0 / math.sqrt(14.0))
    q_gen = (math.cos(0.5 * ang), math.sin(0.5 * ang) * ax[0], math.sin(0.5 * ang) * ax[1], math.sin(0.5 * ang) * ax[2])
    d5_gen = _so3_to_spin2_5x5(_quat_to_so3(q_gen))

    def apply_d3(vec: Sequence[float]) -> List[float]:
        out = [0.0] * n_sym
        for r_idx, (a, b, c) in enumerate(triples):
            sa = sqrt_mult[r_idx]
            acc = 0.0
            for c_idx, (i, j, k) in enumerate(triples):
                s_perm = (
                    d5_gen[a][i] * d5_gen[b][j] * d5_gen[c][k]
                    + d5_gen[a][i] * d5_gen[b][k] * d5_gen[c][j]
                    + d5_gen[a][j] * d5_gen[b][i] * d5_gen[c][k]
                    + d5_gen[a][j] * d5_gen[b][k] * d5_gen[c][i]
                    + d5_gen[a][k] * d5_gen[b][i] * d5_gen[c][j]
                    + d5_gen[a][k] * d5_gen[b][j] * d5_gen[c][i]
                )
                acc += (sa * sqrt_mult[c_idx] / 6.0) * s_perm * vec[c_idx]
            out[r_idx] = acc
        return out

    rot_t1 = apply_d3(t1_vec)
    rot_t2 = apply_d3(t2_vec)
    t1_so3_err = math.sqrt(sum((rot_t1[r] - t1_vec[r]) ** 2 for r in range(n_sym)))
    t2_so3_break = math.sqrt(sum((rot_t2[r] - t2_vec[r]) ** 2 for r in range(n_sym)))

    # Quantitative (E / Lambda)^4 UV bounds across physical regimes (Lambda = 5.0244e13 GeV)
    lambda_gev = 91.1876 * ((120 * 648 * 27) ** 2) / 8.0
    regimes = [
        ("LISA (1 mHz GW)", 4.1357e-27),
        ("LIGO (100 Hz GW)", 4.1357e-22),
        ("HL-LHC / FCC-hh (100 TeV)", 1.0e5),
        ("Inflation (H = 10^12 GeV)", 1.0e12),
        ("Inflation (H = 10^13 GeV)", 1.0e13),
        ("Cutoff scale (E = Lambda)", lambda_gev),
    ]
    pheno_rows = [
        {"regime": name, "E_GeV": e_val, "E_over_Lambda": e_val / lambda_gev, "dim10_supp": (e_val / lambda_gev) ** 4}
        for name, e_val in regimes
    ]

    return {
        "dim_sym3_5": float(n_sym),
        "tr_Pi_2I": tr_pi_2i,
        "n_ones": float(n_ones),
        "n_zeros": float(n_zeros),
        "t1_2i_err": t1_invariance_err,
        "t1_so3_err": t1_so3_err,
        "t2_2i_err": t2_2i_err,
        "t2_so3_break": t2_so3_break,
        "pheno_rows": pheno_rows,
    }


def audit_4valent_zm2i_gravity_and_nonmanifold_phases(
    qs: Sequence[Tuple[float, float, float, float]],
) -> Dict[str, object]:
    """Verify Axiom 2.2(1) Z_M[2I] gravitational freezing resolution, 4-valent tetrahedral
    aliasing onset at j = 3/2, and sparse 3-layer non-manifold free energy saddle point.
    """
    n_g = len(qs)
    # 1. Exact 4-valent tetrahedral intertwiner multiplicity N_{2I}(j, j, j, j) vs N_{SU(2)} = 2j+1
    # Character chi_j(theta) = sin((2j+1)*theta/2) / sin(theta/2)
    def chi_j(j_doubled: int, q: Tuple[float, float, float, float]) -> float:
        w = max(-1.0, min(1.0, q[0]))
        half_th = math.acos(w)
        s = math.sin(half_th)
        if abs(s) < 1e-12:
            sign = 1.0 if w > 0.0 else ((-1.0) ** j_doubled)
            return sign * (j_doubled + 1)
        return math.sin((j_doubled + 1) * half_th) / s

    four_valent_rows = []
    for j2 in (1, 2, 3, 4):
        n_2i = sum(chi_j(j2, q) ** 4 for q in qs) / n_g
        n_su2 = j2 + 1
        four_valent_rows.append({
            "j": j2 / 2.0,
            "N_2I": int(round(n_2i)),
            "N_SU2": n_su2,
            "err": abs(n_2i - round(n_2i)),
        })

    # 2. Exact 4x4 real Schur covariance of 2I on H ~ R^4: (1/120) sum q q^T = (1/4) I_4
    cov = [[sum(q[a] * q[b] for q in qs) / n_g for b in range(4)] for a in range(4)]
    max_diag_err = max(abs(cov[a][a] - 0.25) for a in range(4))
    max_offdiag = max(abs(cov[a][b]) for a in range(4) for b in range(4) if a != b)

    # 3. Bare UV Palatini-Regge coupling beta_grav(Lambda) = (1 / 8pi) (M_Pl / Lambda)^2
    # and Z_M[2I] melting scale sigma_eff = sqrt(30) * sigma >= sqrt(beta_grav)
    m_pl_gev = 1.22089e19
    lambda_gev = 91.1876 * ((120 * 648 * 27) ** 2) / 8.0
    beta_grav_lambda = (m_pl_gev / lambda_gev) ** 2 / (8.0 * math.pi)
    sigma_melt = math.sqrt(beta_grav_lambda / (n_g / 4.0))
    m_bound = int(math.ceil(3.5 * sigma_melt))
    bits_per_slot = math.ceil(math.log2(2 * m_bound + 1))

    # 4. Sparse 3-layer poset saddle point under bare P_flat = |G|^{-b_1} without valence cap:
    # f(p) = p ln|G| + p ln p + (1-p) ln(1-p) minimized at p* = 1 / (|G| + 1) -> f(p*) = -ln(1 + 1/|G|)
    sparse_phases = {}
    for label, g_ord in (("2I", 120), ("G_star", 120 * 648 * 27 * 3)):
        p_star = 1.0 / (g_ord + 1.0)
        f_star = p_star * math.log(g_ord) + p_star * math.log(p_star) + (1.0 - p_star) * math.log(1.0 - p_star)
        exact_f = -math.log(1.0 + 1.0 / g_ord)
        sparse_phases[label] = {
            "p_star": p_star,
            "f_star": f_star,
            "exact_f": exact_f,
            "err": abs(f_star - exact_f),
        }

    return {
        "four_valent_rows": four_valent_rows,
        "schur_2i_diag_err": max_diag_err,
        "schur_2i_max_offdiag": max_offdiag,
        "beta_grav_lambda": beta_grav_lambda,
        "sigma_melt": sigma_melt,
        "m_bound": m_bound,
        "bits_per_slot": bits_per_slot,
        "sparse_phases": sparse_phases,
    }
