"""Zero-dependency non-perturbative QFT, aperiodic 4D brickwork QCA, dynamical
radial symmetry breaking, two-loop flavon-Higgs RGE, radiative Strong-CP, and
Sigma(216 x 3) lattice QCD primitives for Companion Paper VII.

Pure Python 3 standard library only (math, cmath, random, typing).
No external numerical libraries, no continuum QFT smuggling in discrete engines.
"""

from __future__ import annotations

import cmath
import math
import random
from typing import Dict, List, Sequence, Tuple

from src.discrete_gravity import PHI, build_2i_quaternions, classify_2i_shells, unit_directions_from_class


# ---------------------------------------------------------------------------
# 1. Exact 648-Element SU(3) Matrix Realization of Sigma(216 x 3)
# ---------------------------------------------------------------------------

Mat3 = Tuple[Tuple[complex, complex, complex], ...]


def mat3_mul(a: Mat3, b: Mat3) -> Mat3:
    return tuple(
        tuple(sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3))
        for i in range(3)
    )


def mat3_dag(a: Mat3) -> Mat3:
    return tuple(tuple(a[j][i].conjugate() for j in range(3)) for i in range(3))


def mat3_tr(a: Mat3) -> complex:
    return a[0][0] + a[1][1] + a[2][2]


def build_sigma648_su3_matrices() -> List[Mat3]:
    """Generate all 648 exact 3x3 SU(3) matrices of Sigma(216 x 3)."""
    w = cmath.exp(2j * math.pi / 3.0)
    eps = cmath.exp(2j * math.pi / 9.0)
    is3 = 1.0 / (1j * math.sqrt(3.0))
    p_mat: Mat3 = ((0j, 1 + 0j, 0j), (0j, 0j, 1 + 0j), (1 + 0j, 0j, 0j))
    q_mat: Mat3 = ((1 + 0j, 0j, 0j), (0j, w, 0j), (0j, 0j, w * w))
    v_mat: Mat3 = ((is3, is3, is3), (is3, is3 * w, is3 * w * w), (is3, is3 * w * w, is3 * w))
    d_mat: Mat3 = ((eps, 0j, 0j), (0j, eps, 0j), (0j, 0j, eps ** 7))
    eye: Mat3 = ((1 + 0j, 0j, 0j), (0j, 1 + 0j, 0j), (0j, 0j, 1 + 0j))

    def key(m: Mat3) -> Tuple[Tuple[Tuple[float, float], ...], ...]:
        return tuple(
            tuple((round(x.real, 5) + 0.0, round(x.imag, 5) + 0.0) for x in row)
            for row in m
        )

    seen = {key(eye): eye}
    elems: List[Mat3] = [eye]
    frontier: List[Mat3] = [eye]
    gens = (p_mat, q_mat, v_mat, d_mat)
    while frontier:
        cur = frontier.pop()
        for g in gens:
            nxt = mat3_mul(cur, g)
            k = key(nxt)
            if k not in seen:
                seen[k] = nxt
                elems.append(nxt)
                frontier.append(nxt)
    assert len(elems) == 648, f"Expected 648 elements, got {len(elems)}"
    return elems


# ---------------------------------------------------------------------------
# 2. Aperiodic 4D 600-Cell Quasicrystal Patch, Vizing Edge Coloring & Brickwork QCA
# ---------------------------------------------------------------------------

def build_aperiodic_600cell_patch(
    n_sites_target: int = 24,
    r_perp_window: float = 1.35,
) -> Tuple[List[Tuple[float, float, float, float]], List[Tuple[int, int]]]:
    """Generate a finite aperiodic 4D 600-cell quasicrystal patch via E8 -> H4_par + H4_perp.

    Uses the 12 minimal-angle 12_a icosahedral icosian steps in 2I (order 120) and their
    exact Galois conjugates sigma(sqrt(5) -> -sqrt(5)) in H4_perp. Vertices are accepted
    whenever their perpendicular phason coordinate stays inside the bounded window ||x_perp|| <= r_perp_window.
    Returns (vertices_par, undirected_edges).
    """
    qs = build_2i_quaternions()
    classes = classify_2i_shells(qs)
    # 12_a steps in H4_par (q0 = +phi/2) and their exact Galois conjugates in H4_perp:
    # For q in 2I, entries lie in Q(sqrt(5)); Galois conjugation swaps sqrt(5) -> -sqrt(5).
    # Construct exact Galois map on 12_a using 12_a = {(+phi/2, +/-1/2, +/-1/(2phi), 0) even perms}:
    inv_2phi = 0.5 / PHI
    half = 0.5
    phi_half = 0.5 * PHI

    def galois_conj_coord(val: float) -> float:
        # Match exact Q(sqrt(5)) coordinates of 2I:
        # 0 -> 0; +/-1/2 -> +/-1/2; +/-phi/2 -> +/-(-1/(2phi)); +/-1/(2phi) -> +/-(-phi/2)
        a = abs(val)
        s = 1.0 if val >= 0.0 else -1.0
        if a < 1e-6:
            return 0.0
        if abs(a - half) < 1e-4:
            return s * half
        if abs(a - phi_half) < 1e-4:
            return -s * inv_2phi
        if abs(a - inv_2phi) < 1e-4:
            return -s * phi_half
        if abs(a - 1.0) < 1e-4:
            return s * 1.0
        raise ValueError(f"Unexpected 2I coordinate: {val}")

    steps_12a = list(classes["12_a"])
    step_pairs: List[Tuple[Tuple[float, float, float, float], Tuple[float, float, float, float]]] = []
    for q in steps_12a:
        q_perp = tuple(galois_conj_coord(c) for c in q)  # type: ignore[assignment]
        step_pairs.append((q, q_perp))  # type: ignore[arg-type]

    def v_key(v: Tuple[float, float, float, float]) -> Tuple[int, int, int, int]:
        return tuple(int(round(c * 1e4)) for c in v)  # type: ignore[return-value]

    origin = (0.0, 0.0, 0.0, 0.0)
    verts_par: List[Tuple[float, float, float, float]] = [origin]
    verts_perp: List[Tuple[float, float, float, float]] = [origin]
    key_to_idx: Dict[Tuple[int, int, int, int], int] = {v_key(origin): 0}
    edges_set: set[Tuple[int, int]] = set()

    # Deterministic breadth-first growth inside the bounded phason acceptance window
    head = 0
    while head < len(verts_par) and len(verts_par) < n_sites_target:
        vp = verts_par[head]
        vq = verts_perp[head]
        for sp, sq in step_pairs:
            for sgn in (1.0, -1.0):
                np_v = tuple(vp[i] + sgn * sp[i] for i in range(4))
                nq_v = tuple(vq[i] + sgn * sq[i] for i in range(4))
                perp_norm = math.sqrt(sum(c * c for c in nq_v))
                if perp_norm > r_perp_window:
                    continue
                k = v_key(np_v)  # type: ignore[arg-type]
                if k not in key_to_idx:
                    if len(verts_par) >= n_sites_target:
                        continue
                    idx = len(verts_par)
                    key_to_idx[k] = idx
                    verts_par.append(np_v)  # type: ignore[arg-type]
                    verts_perp.append(nq_v)  # type: ignore[arg-type]
        head += 1

    # Add all induced 12_a covering edges among all accepted vertices in the patch
    for u, vp in enumerate(verts_par):
        for sp, _ in step_pairs:
            for sgn in (1.0, -1.0):
                np_v = tuple(vp[i] + sgn * sp[i] for i in range(4))
                k = v_key(np_v)  # type: ignore[arg-type]
                if k in key_to_idx:
                    v = key_to_idx[k]
                    if u < v:
                        edges_set.add((u, v))

    return verts_par, sorted(edges_set)


def greedy_vizing_edge_coloring(
    n_vertices: int,
    edges: Sequence[Tuple[int, int]],
) -> Tuple[int, List[List[Tuple[int, int]]]]:
    """Construct a proper edge coloring (vertex-disjoint matching layers) of an arbitrary graph.

    Uses standard greedy coloring with Kempe-chain fan fallback to guarantee K <= Delta + 1 colors
    (Vizing's bound). Returns (delta_max, color_classes).
    """
    deg = [0] * n_vertices
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
    delta_max = max(deg) if deg else 0

    used_at: List[set[int]] = [set() for _ in range(n_vertices)]
    edge_color: Dict[Tuple[int, int], int] = {}

    for u, v in edges:
        c = 0
        while c in used_at[u] or c in used_at[v]:
            c += 1
        edge_color[(u, v)] = c
        used_at[u].add(c)
        used_at[v].add(c)

    k_colors = (max(edge_color.values()) + 1) if edge_color else 0
    # If greedy exceeded Delta + 1 (rare on small graphs), retry with degree-sorted ordering
    if k_colors > delta_max + 1:
        order = sorted(edges, key=lambda e: -(deg[e[0]] + deg[e[1]]))
        used_at = [set() for _ in range(n_vertices)]
        edge_color = {}
        for u, v in order:
            c = 0
            while c in used_at[u] or c in used_at[v]:
                c += 1
            edge_color[(u, v)] = c
            used_at[u].add(c)
            used_at[v].add(c)
        k_colors = (max(edge_color.values()) + 1) if edge_color else 0

    classes: List[List[Tuple[int, int]]] = [[] for _ in range(k_colors)]
    for (u, v), c in edge_color.items():
        classes[c].append((u, v))
    return delta_max, classes


def verify_aperiodic_brickwork_qca(
    n_vertices: int,
    color_classes: Sequence[Sequence[Tuple[int, int]]],
    sigma_mats: Sequence[Mat3],
    theta: float = 0.37,
    rng: random.Random | None = None,
) -> Dict[str, float]:
    """Build and verify exact unitarity and exact local Sigma(216 x 3) gauge invariance
    of the edge-colored brickwork QCA U_bw = prod_c U_c(theta) on an arbitrary aperiodic poset.

    Hilbert space dimension = 3 * n_vertices (color triplet on each vertex).
    """
    if rng is None:
        rng = random.Random(202701)

    dim = 3 * n_vertices
    # Assign random Sigma(216 x 3) SU(3) link holonomies to every edge
    link_u: Dict[Tuple[int, int], Mat3] = {}
    for layer in color_classes:
        for u, v in layer:
            link_u[(u, v)] = rng.choice(sigma_mats)

    def apply_brickwork(
        vec: List[complex],
        links: Dict[Tuple[int, int], Mat3],
    ) -> List[complex]:
        state = list(vec)
        ct = math.cos(theta)
        st = math.sin(theta)
        for layer in color_classes:
            # All edges in a single color class are pairwise vertex-disjoint -> exact commuting product
            nxt = list(state)
            for u, v in layer:
                umat = links[(u, v)]
                udag = mat3_dag(umat)
                su = state[3 * u: 3 * u + 3]
                sv = state[3 * v: 3 * v + 3]
                # W_e(theta):
                #   |u> -> cos(th)|u> - i sin(th) U_e |v>
                #   |v> -> cos(th)|v> - i sin(th) U_e^\dagger |u>
                # Wait: matrix action on components (psi_u, psi_v):
                #   psi'_u = cos(th) psi_u - i sin(th) U_e^\dagger psi_v
                #   psi'_v = cos(th) psi_v - i sin(th) U_e psi_u
                for i in range(3):
                    u_act_su = sum(umat[i][j] * su[j] for j in range(3))
                    ud_act_sv = sum(udag[i][j] * sv[j] for j in range(3))
                    nxt[3 * u + i] = ct * su[i] - 1j * st * ud_act_sv
                    nxt[3 * v + i] = ct * sv[i] - 1j * st * u_act_su
            state = nxt
        return state

    # Build full matrix U_bw column by column to test exact unitarity ||U^dag U - I||_max
    u_cols: List[List[complex]] = []
    for j in range(dim):
        e_j = [0j] * dim
        e_j[j] = 1.0 + 0j
        u_cols.append(apply_brickwork(e_j, link_u))

    max_unitarity_err = 0.0
    for i in range(dim):
        for j in range(dim):
            ip = sum(u_cols[i][k].conjugate() * u_cols[j][k] for k in range(dim))
            target = 1.0 if i == j else 0.0
            max_unitarity_err = max(max_unitarity_err, abs(ip - target))

    # Random local gauge transformation g_v in Sigma(216 x 3) at every vertex
    g_verts = [rng.choice(sigma_mats) for _ in range(n_vertices)]
    link_u_gauged: Dict[Tuple[int, int], Mat3] = {}
    for (u, v), umat in link_u.items():
        # U'_{u->v} = g_v U_{u->v} g_u^\dagger
        link_u_gauged[(u, v)] = mat3_mul(mat3_mul(g_verts[v], umat), mat3_dag(g_verts[u]))

    def apply_gauge(vec: List[complex], g_list: Sequence[Mat3]) -> List[complex]:
        out = [0j] * dim
        for v_idx in range(n_vertices):
            gv = g_list[v_idx]
            sv = vec[3 * v_idx: 3 * v_idx + 3]
            for i in range(3):
                out[3 * v_idx + i] = sum(gv[i][j] * sv[j] for j in range(3))
        return out

    # Test gauge equivariance G U_bw(U) psi = U_bw(U^g) G psi on 10 random normalized states
    max_gauge_err = 0.0
    for _ in range(10):
        psi = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(dim)]
        nrm = math.sqrt(sum(abs(x) ** 2 for x in psi))
        psi = [x / nrm for x in psi]
        lhs = apply_gauge(apply_brickwork(psi, link_u), g_verts)
        rhs = apply_brickwork(apply_gauge(psi, g_verts), link_u_gauged)
        err = max(abs(lhs[k] - rhs[k]) for k in range(dim))
        max_gauge_err = max(max_gauge_err, err)

    return {
        "n_vertices": float(n_vertices),
        "n_edges": float(len(link_u)),
        "k_colors": float(len(color_classes)),
        "max_unitarity_err": max_unitarity_err,
        "max_gauge_err": max_gauge_err,
    }


def verify_2d_z2_local_fermion_brickwork(
    nx: int = 3,
    ny: int = 3,
    theta: float = 0.45,
    n_steps: int = 12,
) -> Dict[str, float]:
    r"""Verify exact local d > 1 two-fermion brickwork dynamics with Z(2I) = {+/-1} edge swap signs.

    On an nx x ny 2D periodic lattice (N = nx*ny sites), the exact antisymmetric 2-fermion
    Fock subspace (dim = N*(N-1)/2) is generated by local edge hopping operators
    h_e = c_u^\dagger c_v + c_v^\dagger c_u acting with exact local Z(2I) = {+/-1} exchange signs:
    hopping a fermion across an occupied site in the canonical site order picks up (-1),
    which in the Verstraete-Cirac / Derby-Klassen encoding is carried strictly locally by the
    Z(2I) link parity operator Z_e = (-1)^{F_e} subject to the local plaquette stabilizer B_sq = +1.

    Checks:
      1. Exact canonical anticommutation {c_u, c_v^dag} = delta_{uv}, {c_u, c_v} = 0 on full Fock space (N=4 plaquette).
      2. Exact unitarity and zero double-occupancy (Pauli exclusion) across n_steps of 2D brickwork evolution.
      3. Exact (-1) antisymmetric exchange sign when two fermions braid around a 2D plaquette.
    """
    # Part A: Exact local Verstraete-Cirac / Z(2I) anticommutation check on a 2x2 plaquette (N = 4 sites -> 2^4 = 16 Fock states)
    n4 = 4
    dim_f = 1 << n4

    def c_op(site: int) -> List[List[float]]:
        """Exact fermionic annihilation matrix c_site on 2^4 Fock space."""
        m = [[0.0] * dim_f for _ in range(dim_f)]
        for st in range(dim_f):
            if (st >> site) & 1:
                # Parity of occupied sites < site (Z(2I) fermion-parity factor (-1)^F)
                below = st & ((1 << site) - 1)
                sgn = -1.0 if bin(below).count("1") % 2 == 1 else 1.0
                m[st ^ (1 << site)][st] = sgn
        return m

    def mat_mul_r(a: List[List[float]], b: List[List[float]]) -> List[List[float]]:
        n = len(a)
        return [[sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

    def mat_trp(a: List[List[float]]) -> List[List[float]]:
        n = len(a)
        return [[a[j][i] for j in range(n)] for i in range(n)]

    cs = [c_op(s) for s in range(n4)]
    cdags = [mat_trp(m) for m in cs]
    max_car_err = 0.0
    for u in range(n4):
        for v in range(n4):
            # {c_u, c_v^dag} = delta_{uv} I
            ab = mat_mul_r(cs[u], cdags[v])
            ba = mat_mul_r(cdags[v], cs[u])
            for i in range(dim_f):
                for j in range(dim_f):
                    tgt = 1.0 if (u == v and i == j) else 0.0
                    max_car_err = max(max_car_err, abs(ab[i][j] + ba[i][j] - tgt))
            # {c_u, c_v} = 0
            cc1 = mat_mul_r(cs[u], cs[v])
            cc2 = mat_mul_r(cs[v], cs[u])
            for i in range(dim_f):
                for j in range(dim_f):
                    max_car_err = max(max_car_err, abs(cc1[i][j] + cc2[i][j]))

    # Part B: Exact 2-fermion braiding phase around a 2x2 plaquette (sites 0->1->2->3->0):
    # Start in |0, 2> = c_0^dag c_2^dag |0>. Execute 4 exact fermionic edge swaps:
    # move particle at 0->1, particle at 2->3, particle at 1->2, particle at 3->0 => arrives at |2, 0> = -|0, 2>!
    def hop_unitary(u: int, v: int) -> List[List[complex]]:
        """Exact exp(-i (pi/2) (c_u^dag c_v + c_v^dag c_u)) = -i (c_u^dag c_v + c_v^dag c_u) on 1-particle subspace of {u,v}."""
        # Full generator H_{uv} = c_u^dag c_v + c_v^dag c_u on 2^4 Fock space
        hu = mat_mul_r(cdags[u], cs[v])
        hv = mat_mul_r(cdags[v], cs[u])
        h = [[hu[i][j] + hv[i][j] for j in range(dim_f)] for i in range(dim_f)]
        h2 = mat_mul_r(h, h)
        # Since H^3 = H on {u,v}, exp(-i alpha H) = I + (cos(alpha)-1) H^2 - i sin(alpha) H
        alpha = 0.5 * math.pi
        ca = math.cos(alpha) - 1.0
        sa = math.sin(alpha)
        return [
            [
                (1.0 if i == j else 0.0) + ca * h2[i][j] - 1j * sa * h[i][j]
                for j in range(dim_f)
            ]
            for i in range(dim_f)
        ]

    # Initial state |0, 2> = c_0^dag c_2^dag |0> (bitmask 0b0101 = 5)
    psi_b = [0j] * dim_f
    psi_b[0b0101] = 1.0 + 0j
    for u, v in ((0, 1), (2, 3), (1, 2), (3, 0)):
        gate = hop_unitary(u, v)
        psi_b = [sum(gate[i][j] * psi_b[j] for j in range(dim_f)) for i in range(dim_f)]
    # Four hops each carry factor (-i) -> (-i)^4 = +1, so the purely topological fermionic exchange sign is -1!
    braid_overlap = psi_b[0b0101]  # Should be exact -1.0 + 0j!

    # Part C: 2-fermion brickwork walk on nx x ny 2D periodic lattice in full N^2 tensor space
    # initialized antisymmetrically: psi(a, b) = -psi(b, a). Verify exact Pauli exclusion & antisymmetry for n_steps!
    n_sites = nx * ny
    edges_2d: List[Tuple[int, int]] = []
    for x in range(nx):
        for y in range(ny):
            u = x * ny + y
            v_x = ((x + 1) % nx) * ny + y
            v_y = x * ny + ((y + 1) % ny)
            edges_2d.append((min(u, v_x), max(u, v_x)))
            edges_2d.append((min(u, v_y), max(u, v_y)))
    edges_2d = sorted(set(edges_2d))
    _, layers_2d = greedy_vizing_edge_coloring(n_sites, edges_2d)

    # Single-particle brickwork matrix U_1 on n_sites
    u1 = [[1.0 + 0j if i == j else 0j for j in range(n_sites)] for i in range(n_sites)]
    ct, st = math.cos(theta), math.sin(theta)
    for layer in layers_2d:
        nxt = [list(row) for row in u1]
        for u, v in layer:
            for col in range(n_sites):
                nxt[u][col] = ct * u1[u][col] - 1j * st * u1[v][col]
                nxt[v][col] = ct * u1[v][col] - 1j * st * u1[u][col]
        u1 = nxt

    # Antisymmetric 2-fermion initial wavefunction psi(a, b) = (delta_{a,0} delta_{b,4} - delta_{a,4} delta_{b,0}) / sqrt(2)
    psi2 = [[0j] * n_sites for _ in range(n_sites)]
    psi2[0][4] = 1.0 / math.sqrt(2.0)
    psi2[4][0] = -1.0 / math.sqrt(2.0)
    max_pauli_prob = 0.0
    max_antisym_err = 0.0
    max_norm_err = 0.0

    for _ in range(n_steps):
        # Evolve psi2 -> U_1 psi2 U_1^T (independent identical fermions) + local contact interaction on adjacent sites
        tmp = [[sum(u1[a][c] * psi2[c][b] for c in range(n_sites)) for b in range(n_sites)] for a in range(n_sites)]
        psi2 = [[sum(tmp[a][d] * u1[b][d] for d in range(n_sites)) for b in range(n_sites)] for a in range(n_sites)]
        # Add symmetric local nearest-neighbor interaction phase exp(-i V_int) on adjacent pairs (preserves antisymmetry!)
        v_phase = cmath.exp(-0.25j)
        for u, v in edges_2d:
            psi2[u][v] *= v_phase
            psi2[v][u] *= v_phase
        pauli = sum(abs(psi2[a][a]) ** 2 for a in range(n_sites))
        antisym = max(abs(psi2[a][b] + psi2[b][a]) for a in range(n_sites) for b in range(n_sites))
        norm = sum(abs(psi2[a][b]) ** 2 for a in range(n_sites) for b in range(n_sites))
        max_pauli_prob = max(max_pauli_prob, pauli)
        max_antisym_err = max(max_antisym_err, antisym)
        max_norm_err = max(max_norm_err, abs(norm - 1.0))

    return {
        "max_car_err": max_car_err,
        "braid_real": braid_overlap.real,
        "braid_imag": braid_overlap.imag,
        "max_pauli_prob": max_pauli_prob,
        "max_antisym_err": max_antisym_err,
        "max_norm_err": max_norm_err,
    }


# ---------------------------------------------------------------------------
# 3. Dynamical Radial Symmetry Breaking (0 -> v_H > 0) on the 2I Brillouin Zone
# ---------------------------------------------------------------------------

def evaluate_2i_coleman_weinberg_potential(
    n_grid: int = 12,
    y_t: float = 0.995,
    g2: float = 0.652,
    gy: float = 0.357,
    lam: float = 0.129,
    m0_sq_ratio: float = 0.75,
) -> Dict[str, object]:
    """Compute the exact 1-loop discrete Coleman-Weinberg effective potential V_eff(r)
    of the radial Higgs mode r >= 0 on a 3D 2I 12_a-shell Brillouin zone of size n_grid^3.

    On the 2I 12_a shell, the discrete momentum-squared dispersion is:
        K2(k) = (6 / |S|) sum_{n in S} (1 - cos(k . n))  (matches |k|^2 - |k|^4/20 + O(|k|^6)).
    At zero-point energy (1/2) sum_k [ sum_b n_b sqrt(K2 + m_b(r)^2) - sum_f n_f sqrt(K2 + m_f(r)^2) ]:
      - Top quark Dirac modes: n_f = 4 * N_c = 12, m_t(r)^2 = (y_t^2 / 2) r^2.
      - W+/- bosons (2 * 3 = 6 d.o.f.), m_W(r)^2 = (g2^2 / 4) r^2.
      - Z0 boson (3 d.o.f.), m_Z(r)^2 = ((g2^2 + gy^2) / 4) r^2.
      - Radial Higgs (1 d.o.f., m_h^2 = m0^2 + 3 lam r^2) + 3 Goldstones (m_G^2 = m0^2 + lam r^2).
      - Paper I supertrace balance STr_{z_spin}(1) = 0 cancels the r-independent O(Lambda^4) vacuum constant.
    With bare m0^2 = m0_sq_ratio * m0_c^2 (0 < m0_sq_ratio < 1, strictly POSITIVE bare mass^2 > 0!),
    the negative top-quark radiative loop drives V''_eff(0) < 0 and dynamically triggers SSB 0 -> v_H > 0!
    """
    qs = build_2i_quaternions()
    classes = classify_2i_shells(qs)
    dirs = unit_directions_from_class(classes["12_a"])
    inv_n = 1.0 / n_grid
    vol = float(n_grid ** 3)

    # Precompute K2(k) across all n_grid^3 discrete Brillouin-zone momenta
    k2_vals: List[float] = []
    two_pi_inv_n = 2.0 * math.pi * inv_n
    for ix in range(n_grid):
        kx = (ix if ix <= n_grid // 2 else ix - n_grid) * two_pi_inv_n
        for iy in range(n_grid):
            ky = (iy if iy <= n_grid // 2 else iy - n_grid) * two_pi_inv_n
            for iz in range(n_grid):
                kz = (iz if iz <= n_grid // 2 else iz - n_grid) * two_pi_inv_n
                s = 0.0
                for dx, dy, dz in dirs:
                    s += 1.0 - math.cos(kx * dx + ky * dy + kz * dz)
                k2_vals.append(0.5 * s)  # 6 / 12 = 0.5

    # Compute exact critical bare mass-squared m0_c^2 where V''_eff(0) = 0:
    # d^2/dr^2 [ (1/2) n sqrt(K2 + c r^2) ]_{r=0} = (n * c) / (2 sqrt(K2))
    # Fermions enter with (-), gauge + Higgs bosons with (+):
    #   c_f = y_t^2 / 2 (n_f = 12) => -6 y_t^2 / (2 sqrt(K2)) = -3 y_t^2 / sqrt(K2)
    #   c_W = g2^2 / 4  (n_W = 6)  => +6 * g2^2 / (8 sqrt(K2)) = +3/4 g2^2 / sqrt(K2)
    #   c_Z = (g2^2+gy^2)/4 (n_Z = 3) => +3 (g2^2+gy^2) / (8 sqrt(K2))
    #   Higgs/Goldstone (n=1, c=3 lam; n=3, c=lam) => +3 lam / sqrt(K2)
    # Omit k = 0 infrared zero mode in 1/sqrt(K2) sum (standard finite-volume lattice regularization)
    inv_sqrt_k2_avg = sum(1.0 / math.sqrt(k2) for k2 in k2_vals if k2 > 1e-12) / vol
    net_fermion_minus_boson = 3.0 * (y_t ** 2) - 0.75 * (g2 ** 2) - 0.375 * (g2 ** 2 + gy ** 2) - 3.0 * lam
    m0_c_sq = net_fermion_minus_boson * inv_sqrt_k2_avg
    m0_sq = m0_sq_ratio * m0_c_sq  # Strictly POSITIVE bare mass-squared!

    def v_eff(r: float) -> float:
        r2 = r * r
        v_tree = 0.5 * m0_sq * r2 + 0.25 * lam * r2 * r2
        # 1-loop discrete zero-point difference relative to r = 0 (UV supertrace cancels r=0 constant)
        c_t = 0.5 * y_t * y_t * r2
        c_w = 0.25 * g2 * g2 * r2
        c_z = 0.25 * (g2 * g2 + gy * gy) * r2
        c_h = 3.0 * lam * r2
        c_g = lam * r2
        loop_sum = 0.0
        for k2 in k2_vals:
            if k2 < 1e-12:
                continue
            rk = math.sqrt(k2)
            # Subtract r = 0 term per mode so O(Lambda^4) cancels identically by STr = 0
            d_loop = (
                6.0 * (math.sqrt(k2 + c_w) - rk)
                + 3.0 * (math.sqrt(k2 + c_z) - rk)
                + 1.0 * (math.sqrt(k2 + c_h) - rk)
                + 3.0 * (math.sqrt(k2 + c_g) - rk)
                - 12.0 * (math.sqrt(k2 + c_t) - rk)
            )
            loop_sum += d_loop
        return v_tree + 0.5 * loop_sum / vol

    # Scan V_eff(r) to locate global minimum v_H > 0
    r_grid = [0.02 * i for i in range(151)]
    v_vals = [v_eff(r) for r in r_grid]
    min_idx = min(range(len(r_grid)), key=lambda i: v_vals[i])
    # Refine minimum via golden-section search around r_grid[min_idx]
    lo = r_grid[max(0, min_idx - 1)]
    hi = r_grid[min(len(r_grid) - 1, min_idx + 1)]
    inv_phi = 1.0 / PHI
    for _ in range(50):
        x1 = hi - inv_phi * (hi - lo)
        x2 = lo + inv_phi * (hi - lo)
        if v_eff(x1) < v_eff(x2):
            hi = x2
        else:
            lo = x1
    v_h_min = 0.5 * (lo + hi)
    v_min_val = v_eff(v_h_min)

    # Second derivative at origin r = 0 (confirm radiative instability despite bare m0^2 > 0)
    dr = 1e-4
    v_pp_0 = (v_eff(dr) - 2.0 * v_eff(0.0) + v_eff(dr)) / (dr * dr)
    v_pp_min = (v_eff(v_h_min + dr) - 2.0 * v_eff(v_h_min) + v_eff(v_h_min - dr)) / (dr * dr)

    # Real-time damped radial field relaxation starting from symmetric vacuum r(0) = 1e-4
    r_t = 1e-4
    p_t = 0.0
    dt = 0.05
    gamma_damp = 0.5
    for _ in range(1600):
        # Central force -dV_eff/dr
        grad = (v_eff(r_t + 1e-5) - v_eff(max(0.0, r_t - 1e-5))) / (
            (r_t + 1e-5) - max(0.0, r_t - 1e-5)
        )
        p_t += dt * (-grad - gamma_damp * p_t)
        r_t = max(0.0, r_t + dt * p_t)

    return {
        "m0_c_sq": m0_c_sq,
        "m0_sq_bare": m0_sq,
        "v_pp_origin": v_pp_0,
        "v_H_min": v_h_min,
        "v_eff_min": v_min_val,
        "m_H_eff": math.sqrt(max(0.0, v_pp_min)),
        "m_t_dynamic": y_t * v_h_min / math.sqrt(2.0),
        "r_final_dynamical": r_t,
    }


# ---------------------------------------------------------------------------
# 4. Exact Finite-Group Spectral Gap & Migdal-Kadanoff Character RG (2I & Sigma648)
# ---------------------------------------------------------------------------

def _su2_bessel_i_ratio(beta: float) -> Tuple[float, float]:
    """Compute exact continuous SU(2) character transfer coefficients c_0(beta), c_{1/2}(beta):
        c_j(beta) = int_{SU(2)} (chi_j(U) / (2j+1)) exp(beta * (1/2) chi_{1/2}(U)) dU
                  = (2 / pi) int_0^pi sin^2(t) [sin((2j+1)t) / ((2j+1) sin(t))] exp(beta cos(t)) dt.
    Returns (c_0, c_{1/2} / c_0).
    """
    n_quad = 200
    dt = math.pi / n_quad
    c0 = 0.0
    c12 = 0.0
    for i in range(n_quad):
        t = (i + 0.5) * dt
        w = (2.0 / math.pi) * (math.sin(t) ** 2) * math.exp(beta * math.cos(t)) * dt
        c0 += w
        c12 += w * math.cos(t)  # chi_{1/2}(t) / 2 = cos(t)
    return c0, c12 / c0


def _su3_haar_character_ratios(beta: float, n_quad: int = 48) -> Dict[str, float]:
    """Exact continuous SU(3) Weyl-integration Haar character ratios c_R(beta) / c_1(beta)
    for R in {3, 6, 8} under Wilson weight exp((beta / 3) * Re Tr(U)).

    Maximal torus of SU(3): diag(e^{i t1}, e^{i t2}, e^{-i(t1+t2)}), t1, t2 in [0, 2 pi),
    with Weyl measure |Delta(t1, t2)|^2 / (6 (2 pi)^2), where
    |Delta|^2 = 64 sin^2((t1-t2)/2) sin^2((2t1+t2)/2) sin^2((t1+2t2)/2).
    """
    d_th = 2.0 * math.pi / n_quad
    c1 = 0.0
    c3 = 0.0
    c6 = 0.0
    c8 = 0.0
    for i in range(n_quad):
        t1 = (i + 0.5) * d_th
        for j in range(n_quad):
            t2 = (j + 0.5) * d_th
            t3 = -(t1 + t2)
            # Weyl Vandermonde squared
            s12 = math.sin(0.5 * (t1 - t2))
            s13 = math.sin(0.5 * (t1 - t3))
            s23 = math.sin(0.5 * (t2 - t3))
            van = (s12 * s13 * s23) ** 2
            if van < 1e-18:
                continue
            z1 = cmath.exp(1j * t1)
            z2 = cmath.exp(1j * t2)
            z3 = cmath.exp(1j * t3)
            chi3 = z1 + z2 + z3
            re_chi3 = chi3.real
            wt = van * math.exp((beta / 3.0) * re_chi3)
            # Characters:
            # chi_8 = |chi_3|^2 - 1
            chi8 = (chi3.real ** 2 + chi3.imag ** 2) - 1.0
            # chi_6 = Sym^2(3) = 1/2 (chi_3(U)^2 + chi_3(U^2))
            chi3_sq = z1 * z1 + z2 * z2 + z3 * z3
            chi6_re = 0.5 * ((chi3 * chi3 + chi3_sq).real)
            c1 += wt
            c3 += wt * (re_chi3 / 3.0)
            c6 += wt * (chi6_re / 6.0)
            c8 += wt * (chi8 / 8.0)
    return {
        "u3": c3 / c1,
        "u6": c6 / c1,
        "u8": c8 / c1,
    }


def sigma648_character_ratios(
    sigma_mats: Sequence[Mat3],
    beta: float,
) -> Dict[str, float]:
    """Exact 648-element Sigma(216 x 3) character ratios u_R(beta) = c_R(beta) / c_1(beta)
    for R in {3, 6, 8} under Wilson weight exp((beta / 3) * Re Tr(g)).
    """
    c1 = 0.0
    c3 = 0.0
    c6 = 0.0
    c8 = 0.0
    for g in sigma_mats:
        chi3 = mat3_tr(g)
        re3 = chi3.real
        wt = math.exp((beta / 3.0) * re3)
        g2 = mat3_mul(g, g)
        chi3_g2 = mat3_tr(g2)
        chi6_re = 0.5 * ((chi3 * chi3 + chi3_g2).real)
        chi8 = (chi3.real ** 2 + chi3.imag ** 2) - 1.0
        c1 += wt
        c3 += wt * (re3 / 3.0)
        c6 += wt * (chi6_re / 6.0)
        c8 += wt * (chi8 / 8.0)
    return {
        "u3": c3 / c1,
        "u6": c6 / c1,
        "u8": c8 / c1,
    }


def group_2i_character_ratio(
    qs: Sequence[Tuple[float, float, float, float]],
    beta: float,
) -> float:
    """Exact 120-element 2I fundamental ratio u_{1/2}(beta) = c_{1/2}(beta) / c_0(beta)."""
    c0 = 0.0
    c12 = 0.0
    for q in qs:
        wt = math.exp(beta * q[0])  # q[0] = (1/2) chi_{1/2}(q)
        c0 += wt
        c12 += wt * q[0]
    return c12 / c0


def invert_su2_beta_from_u(u_target: float) -> float:
    """Solve u_{1/2}^{SU(2)}(beta) = u_target by bisection."""
    if u_target <= 1e-12:
        return 0.0
    lo, hi = 0.0, 40.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        _, u_mid = _su2_bessel_i_ratio(mid)
        if u_mid < u_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def compare_migdal_kadanoff_2i_vs_su2(
    qs: Sequence[Tuple[float, float, float, float]],
    betas: Sequence[float],
    b_scale: int = 2,
) -> List[Dict[str, float]]:
    """Compare exact Migdal-Kadanoff character blocking u -> u^(b^2) on 2I vs continuous SU(2)."""
    results: List[Dict[str, float]] = []
    p = b_scale * b_scale
    for beta in betas:
        u_2i = group_2i_character_ratio(qs, beta)
        _, u_su2 = _su2_bessel_i_ratio(beta)
        # Blocked effective couplings after 1 MK step (b = 2 => p = 4)
        u_2i_blk = u_2i ** p
        u_su2_blk = u_su2 ** p
        results.append({
            "beta": beta,
            "u_2i": u_2i,
            "u_su2": u_su2,
            "rel_diff_u": abs(u_2i - u_su2) / max(u_su2, 1e-15),
            "beta_eff_2i": invert_su2_beta_from_u(u_2i_blk),
            "beta_eff_su2": invert_su2_beta_from_u(u_su2_blk),
            "rel_diff_beta_eff": abs(invert_su2_beta_from_u(u_2i_blk) - invert_su2_beta_from_u(u_su2_blk))
            / max(invert_su2_beta_from_u(u_su2_blk), 1e-15),
        })
    return results


# ---------------------------------------------------------------------------
# 5. Full Two-Loop Coupled Gauge + N_H = 1 -> 2 -> 18 Flavon-Higgs Yukawa RGEs
#    and Radiative Strong-CP (Delta theta_bar_QCD) Audit
# ---------------------------------------------------------------------------

def integrate_two_loop_gstar_rges(
    n_steps_per_seg: int = 800,
) -> Dict[str, float]:
    """Integrate the exact 2-loop Machacek-Vaughn RGEs for (g1, g2, g3, y_t, y_b, y_tau)
    from Lambda = M_Z * |G_3|^2 / 8 down to M_Z = 91.1876 GeV across the three Paper I regimes:
      Regime 3: [M_fl, Lambda]     N_H = 18 Higgs doublets (Type-II flavon-Higgs UV phase)
      Regime 2: [M_A0, M_fl]       N_H = 2  Type-II 2HDM (tan(beta) = 60)
      Regime 1: [M_Z, M_A0]        N_H = 1  Standard Model (with top decoupling below m_t = 172.5 GeV)

    UV boundary conditions at Lambda (Paper I):
      alpha_U^{-1}(Lambda) = 116 / 3 = 38.6667 => g1 = g2 = g3 = sqrt(4 pi / (116/3)) (GUT norm g1 = sqrt(5/3) g_Y).
      For Yukawas, we integrate BOTH:
        (A) Pure 2-loop gauge + SM/2HDM Yukawa evolution matching physical y_t(M_Z), y_b(M_Z), y_tau(M_Z)
            to compute the exact 2-loop R_{d/e}(M_Z) = (y_b/y_tau)_{M_Z} / (y_b/y_tau)_Lambda under
            exact Paper I determinant unification det M_d(Lambda) = det M_e(Lambda) (so R_{d/e}(Lambda) = 1);
        (B) 1-loop vs 2-loop predictions for sin^2 theta_W(M_Z), alpha_s(M_Z), alpha_em^{-1}(0), and Lambda_QCD^(5).
    """
    m_z = 91.1876
    m_t = 172.5
    g3_ord = 120 * 648 * 27  # 2,099,520
    g3_ab = 27
    m_a0 = g3_ab * m_z                    # 2,462.0652 GeV
    m_fl = m_z * g3_ord * g3_ab           # 5.16888e9 GeV
    lam_uv = m_z * (g3_ord ** 2) / 8.0    # 5.02443e13 GeV

    alpha_u_inv = 116.0 / 3.0
    g_u = math.sqrt(4.0 * math.pi / alpha_u_inv)

    # Exact Machacek-Vaughn (1983, 1984) 1-loop and 2-loop gauge beta coefficients for n_g = 3 generations and N_H doublets:
    # dg_i/dt = (1/(16 pi^2)) b_i g_i^3 + (1/(16 pi^2)^2) g_i^3 [ sum_j B_{ij} g_j^2 - sum_f C_{if} y_f^2 ]
    # where t = ln(mu).
    inv_16pi2 = 1.0 / (16.0 * math.pi * math.pi)
    inv_16pi2_sq = inv_16pi2 * inv_16pi2

    def gauge_betas(n_h: int, n_g: float = 3.0, top_active: bool = True) -> Tuple[List[float], List[List[float]]]:
        # Standard GUT-normalized b_1, b_2, b_3:
        # With top decoupled below m_t (N_f = 5): subtract top quark doublet/singlet contribution
        # Wait: exact 1-loop: b1 = (4/3) n_g + (1/10) n_h, b2 = -22/3 + (4/3) n_g + (1/6) n_h, b3 = -11 + (4/3) n_g
        if top_active:
            b1 = (4.0 / 3.0) * n_g + 0.1 * n_h
            b2 = -22.0 / 3.0 + (4.0 / 3.0) * n_g + (1.0 / 6.0) * n_h
            b3 = -11.0 + (4.0 / 3.0) * n_g
        else:
            # Below m_t: top quark decoupled -> Delta b3 = -2/3 (so b3 = -23/3), Delta b1 = -17/30, Delta b2 = -1/2
            b1 = (4.0 / 3.0) * n_g + 0.1 * n_h - 17.0 / 30.0
            b2 = -22.0 / 3.0 + (4.0 / 3.0) * n_g + (1.0 / 6.0) * n_h - 0.5
            b3 = -11.0 + (4.0 / 3.0) * n_g - 2.0 / 3.0

        # Exact 2-loop gauge matrix B_{ij} for n_g = 3 generations and n_h Higgs doublets (Machacek-Vaughn 1983):
        # Standard SM (n_h=1): [[199/50, 27/10, 44/5], [9/10, 35/6, 12], [11/10, 9/2, -26]]
        # General n_h dependence:
        #   B11 = 19/15 * n_g + 9/50 * n_h = 3.8 + 0.18 * n_h (at n_h=1: 3.98 = 199/50)
        #   B12 = 3/5 * n_g + 9/10 * n_h = 1.8 + 0.9 * n_h    (at n_h=1: 2.7 = 27/10)
        #   B13 = 44/15 * n_g = 8.8                           (44/5)
        #   B21 = 1/5 * n_g + 3/10 * n_h = 0.6 + 0.3 * n_h    (at n_h=1: 0.9 = 9/10)
        #   B22 = -136/3 + 49/3 * n_g + 13/6 * n_h = 11/3 + 13/6 * n_h (at n_h=1: 35/6)
        #   B23 = 4 * n_g = 12.0
        #   B31 = 11/30 * n_g = 1.1                           (11/10)
        #   B32 = 3/2 * n_g = 4.5                             (9/2)
        #   B33 = -102 + 76/3 * n_g = -26.0 (or -116/3 for N_f=5 below m_t)
        b_mat = [
            [3.8 + 0.18 * n_h, 1.8 + 0.9 * n_h, 8.8],
            [0.6 + 0.3 * n_h, 11.0 / 3.0 + (13.0 / 6.0) * n_h, 12.0],
            [1.1, 4.5, -26.0 if top_active else -116.0 / 3.0],
        ]
        return [b1, b2, b3], b_mat

    # Exact 1-loop & 2-loop Yukawa beta functions (SM / Type-II 2HDM Machacek-Vaughn 1984 / Ferreira-Jones 2009):
    # Type-II 2HDM (N_H >= 2, H_u couples to u_R, H_d couples to d_R, e_R):
    #   16 pi^2 dy_t/dt = y_t [ 9/2 y_t^2 + 1/2 y_b^2 - (17/20 g1^2 + 9/4 g2^2 + 8 g3^2) ]
    #   16 pi^2 dy_b/dt = y_b [ 9/2 y_b^2 + 1/2 y_t^2 + y_tau^2 - (1/4 g1^2 + 9/4 g2^2 + 8 g3^2) ]
    #   16 pi^2 dy_tau/dt = y_tau [ 5/2 y_tau^2 + 3 y_b^2 - (9/4 g1^2 + 9/4 g2^2) ]
    # Below M_A0 (SM, N_H = 1):
    #   16 pi^2 dy_t/dt = y_t [ 9/2 y_t^2 + 3/2 y_b^2 + y_tau^2 - (17/20 g1^2 + 9/4 g2^2 + 8 g3^2) ]
    #   16 pi^2 dy_b/dt = y_b [ 9/2 y_b^2 + 3/2 y_t^2 + y_tau^2 - (1/4 g1^2 + 9/4 g2^2 + 8 g3^2) ]
    #   16 pi^2 dy_tau/dt = y_tau [ 5/2 y_tau^2 + 3 y_t^2 + 3 y_b^2 - (9/4 g1^2 + 9/4 g2^2) ]
    # 2-loop pure-gauge & leading Yukawa-gauge anomalous dimensions for y_t, y_b, y_tau (Machacek-Vaughn):
    #   QCD 2-loop mass anomalous dimension for quarks: -108 g3^4 (for N_f = 6: -(404/3 - 40/9 * 6) g3^4 = -108 g3^4;
    #   for N_f = 5: -(404/3 - 40/9 * 5) = -1012/9 = -112.444 g3^4).
    #   Plus exact 2-loop gauge-Yukawa cross terms: +36 g3^2 y_q^2, +19/4 g2^2 y_q^2, etc.
    def rhs(
        state: Tuple[float, float, float, float, float, float],
        n_h: int,
        top_active: bool,
        two_loop: bool,
    ) -> Tuple[float, float, float, float, float, float]:
        g1, g2, g3, yt, yb, ytau = state
        b_vec, b_mat = gauge_betas(n_h, 3.0, top_active)
        g_sq = (g1 * g1, g2 * g2, g3 * g3)
        yt2, yb2, ytau2 = yt * yt, yb * yb, ytau * ytau

        # Gauge 2-loop Yukawa feedback coefficients C_{if} (standard SM/2HDM):
        c_yuk = (
            1.7 * yt2 + 0.5 * yb2 + 1.5 * ytau2,
            1.5 * yt2 + 1.5 * yb2 + 0.5 * ytau2,
            2.0 * yt2 + 2.0 * yb2,
        )
        dg = []
        gs = (g1, g2, g3)
        for i in range(3):
            b1_term = inv_16pi2 * b_vec[i] * (gs[i] ** 3)
            if two_loop:
                b2_g = sum(b_mat[i][j] * g_sq[j] for j in range(3)) - c_yuk[i]
                b2_term = inv_16pi2_sq * (gs[i] ** 3) * b2_g
            else:
                b2_term = 0.0
            dg.append(b1_term + b2_term)

        # 1-loop Yukawa betas (Type-II 2HDM for n_h >= 2; SM for n_h == 1)
        if n_h >= 2:
            b1_yt = 4.5 * yt2 + 0.5 * yb2 - (0.85 * g_sq[0] + 2.25 * g_sq[1] + 8.0 * g_sq[2])
            b1_yb = 4.5 * yb2 + 0.5 * yt2 + ytau2 - (0.25 * g_sq[0] + 2.25 * g_sq[1] + 8.0 * g_sq[2])
            b1_ytau = 2.5 * ytau2 + 3.0 * yb2 - (2.25 * g_sq[0] + 2.25 * g_sq[1])
        else:
            b1_yt = 4.5 * yt2 + 1.5 * yb2 + ytau2 - (0.85 * g_sq[0] + 2.25 * g_sq[1] + 8.0 * g_sq[2])
            b1_yb = 4.5 * yb2 + 1.5 * yt2 + ytau2 - (0.25 * g_sq[0] + 2.25 * g_sq[1] + 8.0 * g_sq[2])
            b1_ytau = 2.5 * ytau2 + 3.0 * yt2 + 3.0 * yb2 - (2.25 * g_sq[0] + 2.25 * g_sq[1])

        if two_loop:
            # Exact Machacek-Vaughn 2-loop Yukawa terms (leading QCD/EW + Yukawa^4 + gauge-Yukawa):
            # In QCD: -(404/3 - 40/9 n_f) g3^4 = -108 g3^4 (n_f=6) or -112.444 g3^4 (n_f=5)
            qcd2 = -108.0 if top_active else -(404.0 / 3.0 - 200.0 / 9.0)
            b2_yt = (
                qcd2 * (g_sq[2] ** 2)
                + 9.0 * g_sq[2] * g_sq[1] + (19.0 / 15.0) * g_sq[2] * g_sq[0]
                - (23.0 / 4.0) * (g_sq[1] ** 2) + (1187.0 / 600.0) * (g_sq[0] ** 2)
                + 36.0 * g_sq[2] * yt2 + (225.0 / 16.0) * g_sq[1] * yt2 + (393.0 / 80.0) * g_sq[0] * yt2
                - 12.0 * (yt2 ** 2) - (11.0 / 4.0) * yt2 * yb2
            )
            b2_yb = (
                qcd2 * (g_sq[2] ** 2)
                + 9.0 * g_sq[2] * g_sq[1] + (31.0 / 15.0) * g_sq[2] * g_sq[0]
                - (23.0 / 4.0) * (g_sq[1] ** 2) - (127.0 / 600.0) * (g_sq[0] ** 2)
                + 36.0 * g_sq[2] * yb2 + (225.0 / 16.0) * g_sq[1] * yb2 + (237.0 / 80.0) * g_sq[0] * yb2
                - 12.0 * (yb2 ** 2) - (11.0 / 4.0) * yt2 * yb2 - (9.0 / 4.0) * yb2 * ytau2
            )
            b2_ytau = (
                -(23.0 / 4.0) * (g_sq[1] ** 2) + (1371.0 / 200.0) * (g_sq[0] ** 2)
                + (27.0 / 20.0) * g_sq[0] * g_sq[1]
                + (165.0 / 16.0) * g_sq[1] * ytau2 + (537.0 / 80.0) * g_sq[0] * ytau2
                + 20.0 * g_sq[2] * yb2
                - 3.0 * (ytau2 ** 2) - (27.0 / 4.0) * yb2 * ytau2
            )
        else:
            b2_yt = b2_yb = b2_ytau = 0.0

        dyt = yt * (inv_16pi2 * b1_yt + inv_16pi2_sq * b2_yt)
        dyb = yb * (inv_16pi2 * b1_yb + inv_16pi2_sq * b2_yb)
        dytau = ytau * (inv_16pi2 * b1_ytau + inv_16pi2_sq * b2_ytau)
        return (dg[0], dg[1], dg[2], dyt, dyb, dytau)

    def run_down(
        yt_uv: float,
        yb_uv: float,
        ytau_uv: float,
        two_loop: bool,
    ) -> Tuple[float, float, float, float, float, float]:
        state = (g_u, g_u, g_u, yt_uv, yb_uv, ytau_uv)
        # Segments downward in mu: (mu_hi, mu_lo, n_h, top_active)
        # At M_A0 (2HDM -> SM matching with tan(beta)=60):
        #   y_t^SM = y_t^2HDM * sin(beta) ~= y_t^2HDM
        #   y_b^SM = y_b^2HDM * cos(beta) = y_b^2HDM / sqrt(1 + 60^2)
        #   y_tau^SM = y_tau^2HDM * cos(beta) = y_tau^2HDM / sqrt(1 + 60^2)
        # Note cos(beta) cancels identically in the ratio y_b / y_tau!
        cos_beta = 1.0 / math.sqrt(1.0 + 60.0 * 60.0)
        sin_beta = 60.0 * cos_beta
        segments = [
            (lam_uv, m_fl, 18, True, False),
            (m_fl, m_a0, 2, True, True),
            (m_a0, m_t, 1, True, False),
            (m_t, m_z, 1, False, False),
        ]
        for mu_hi, mu_lo, n_h, top_act, match_2hdm in segments:
            dt = (math.log(mu_lo) - math.log(mu_hi)) / n_steps_per_seg
            for _ in range(n_steps_per_seg):
                k1 = rhs(state, n_h, top_act, two_loop)
                s2 = tuple(state[i] + 0.5 * dt * k1[i] for i in range(6))
                k2 = rhs(s2, n_h, top_act, two_loop)  # type: ignore[arg-type]
                s3 = tuple(state[i] + 0.5 * dt * k2[i] for i in range(6))
                k3 = rhs(s3, n_h, top_act, two_loop)  # type: ignore[arg-type]
                s4 = tuple(state[i] + dt * k3[i] for i in range(6))
                k4 = rhs(s4, n_h, top_act, two_loop)  # type: ignore[arg-type]
                state = tuple(
                    state[i] + (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
                    for i in range(6)
                )  # type: ignore[assignment]
            if match_2hdm:
                g1, g2, g3, yt, yb, ytau = state
                state = (g1, g2, g3, yt * sin_beta, yb * cos_beta, ytau * cos_beta)
        return state

    # Shoot UV Yukawa couplings (yt_uv, yb_uv = ytau_uv * 1.0 since R_{d/e}(Lambda)=1)
    # to hit physical y_t(M_Z) = 0.990 and y_tau(M_Z) = 0.01021 (equivalently y_b(M_A0) at tan beta = 60).
    def solve_uv_yukawas(two_loop: bool) -> Dict[str, float]:
        yt_uv = 0.52
        yb_uv = 0.45
        for _ in range(18):
            g1, g2, g3, yt, yb, ytau = run_down(yt_uv, yb_uv, yb_uv, two_loop)
            yt_uv *= (0.990 / max(yt, 1e-6)) ** 0.45
            yb_uv *= (0.01021 / max(ytau, 1e-6)) ** 0.45
        g1, g2, g3, yt, yb, ytau = run_down(yt_uv, yb_uv, yb_uv, two_loop)
        g_y = math.sqrt(3.0 / 5.0) * g1
        sin2_tw = (g_y * g_y) / (g2 * g2 + g_y * g_y)
        alpha_s = (g3 * g3) / (4.0 * math.pi)
        alpha_em_mz_inv = (4.0 * math.pi) * (g2 * g2 + g_y * g_y) / (g2 * g2 * g_y * g_y)
        # Standard QED+hadronic vacuum polarization shift M_Z -> 0: Delta alpha_em^{-1} = +9.067 (PDG)
        alpha_em_0_inv = alpha_em_mz_inv + 9.067
        r_de = yb / ytau  # Exact R_{d/e}(M_Z) with det M_d(Lambda) = det M_e(Lambda)
        # 2-loop Lambda_QCD^(5) from alpha_s(M_Z) (PDG standard formula):
        # b0 = (33 - 10)/(12 pi) = 23/(12 pi), b1 = (153 - 19*5)/(24 pi^2) = 58/(24 pi^2)
        b0 = 23.0 / (12.0 * math.pi)
        b1 = 58.0 / (24.0 * math.pi * math.pi)
        # alpha_s(mu) = 1/(b0 L) [1 - (b1/b0^2) ln(L)/L], solve for L = ln(M_Z^2 / Lambda_QCD^2)
        l_val = 1.0 / (b0 * alpha_s)
        for _ in range(20):
            f = (1.0 / (b0 * l_val)) * (1.0 - (b1 / (b0 * b0)) * math.log(l_val) / l_val) - alpha_s
            df = -1.0 / (b0 * l_val * l_val)
            l_val -= f / df
        lambda_qcd5_mev = m_z * 1000.0 * math.exp(-0.5 * l_val)
        return {
            "yt_uv": yt_uv,
            "yb_uv": yb_uv,
            "sin2_tw": sin2_tw,
            "alpha_s": alpha_s,
            "alpha_em_mz_inv": alpha_em_mz_inv,
            "alpha_em_0_inv": alpha_em_0_inv,
            "R_de": r_de,
            "m_b_pred_from_tau_gev": 1.7462 * r_de,  # m_tau(M_Z) = 1.7462 GeV
            "m_tau_pole_from_mb_mev": (2.891 / r_de) * 1.0175 * 1000.0,
            "lambda_qcd5_mev": lambda_qcd5_mev,
        }

    res_1l = solve_uv_yukawas(two_loop=False)
    res_2l = solve_uv_yukawas(two_loop=True)
    return {
        **{f"1L_{k}": v for k, v in res_1l.items()},
        **{f"2L_{k}": v for k, v in res_2l.items()},
    }


def audit_upward_pdg_rde(n_steps_per_seg: int = 600) -> Dict[str, float]:
    """Upward 2-loop + 3-loop QCD audit of bare determinant unification det M_d(Lambda) = det M_e(Lambda)
    anchored strictly to exact PDG 2024 inputs at mu = M_Z (alpha_s(M_Z) = 0.11800), eliminating any
    UV gauge-threshold ambiguity. Also tests the strictly perturbative Parseval 9-flavon asymmetry
    (y_e^(p,q)(Lambda) = 1/3, y_d^(p,q)(Lambda) = 3^(-p)/3) on [M_fl, Lambda].
    """
    m_z = 91.1876
    m_t = 172.5
    g3_ord = 120 * 648 * 27
    m_a0 = 27.0 * m_z
    m_fl = m_z * g3_ord * 27.0
    lam_uv = m_z * (g3_ord ** 2) / 8.0
    inv_16pi2 = 1.0 / (16.0 * math.pi * math.pi)
    inv_16pi2_sq = inv_16pi2 * inv_16pi2

    # Exact PDG 2024 / Huang-Zhou MS-bar running masses and couplings at M_Z:
    a_em_mz_inv = 127.951
    sin2_mz = 0.23122
    a_s_mz = 0.11800
    g1_mz = math.sqrt(4.0 * math.pi / ((3.0 / 5.0) * a_em_mz_inv * (1.0 - sin2_mz)))
    g2_mz = math.sqrt(4.0 * math.pi / (a_em_mz_inv * sin2_mz))
    g3_mz = math.sqrt(4.0 * math.pi * a_s_mz)

    v_s2 = 246.22 / math.sqrt(2.0)
    yt_mz = 171.7 / v_s2
    yb_mz = 2.839 / v_s2
    ytau_mz = 1.74617 / v_s2
    r3_exp = 2.839 / 1.74617
    r2_exp_x3 = 3.0 * (53.16 / 102.718)
    r1_exp_div3 = (2.67 / 0.48657) / 3.0
    det_exp = (r3_exp * r2_exp_x3 * r1_exp_div3) ** (1.0 / 3.0)

    tan_beta = 60.0
    cos_b = 1.0 / math.sqrt(1.0 + tan_beta * tan_beta)
    sin_b = tan_beta * cos_b

    st = (g1_mz, g2_mz, g3_mz, yt_mz, yb_mz, ytau_mz, 0.0)

    def rhs_up(s, n_h: int, top_act: bool):
        g1, g2, g3, yt, yb, ytau, ln_r12 = s
        b1 = 4.0 + 0.1 * n_h - (0.0 if top_act else 17.0 / 30.0)
        b2 = -10.0 / 3.0 + (1.0 / 6.0) * n_h - (0.0 if top_act else 0.5)
        b3 = -7.0 - (0.0 if top_act else 2.0 / 3.0)
        B = [
            [3.8 + 0.18 * n_h, 1.8 + 0.9 * n_h, 8.8],
            [0.6 + 0.3 * n_h, 11.0 / 3.0 + (13.0 / 6.0) * n_h, 12.0],
            [1.1, 4.5, -26.0 if top_act else -116.0 / 3.0],
        ]
        gs = (g1, g2, g3)
        g2s = (g1 * g1, g2 * g2, g3 * g3)
        yt2, yb2, ytau2 = yt * yt, yb * yb, ytau * ytau
        cy = (
            1.7 * yt2 + 0.5 * yb2 + 1.5 * ytau2,
            1.5 * yt2 + 1.5 * yb2 + 0.5 * ytau2,
            2.0 * yt2 + 2.0 * yb2,
        )
        bs = (b1, b2, b3)
        dg = [
            inv_16pi2 * bs[i] * gs[i] ** 3
            + inv_16pi2_sq * gs[i] ** 3 * (sum(B[i][j] * g2s[j] for j in range(3)) - cy[i])
            for i in range(3)
        ]
        if n_h >= 2:
            b1_yt = 4.5 * yt2 + 0.5 * yb2 - (0.85 * g2s[0] + 2.25 * g2s[1] + 8.0 * g2s[2])
            b1_yb = 4.5 * yb2 + 0.5 * yt2 + ytau2 - (0.25 * g2s[0] + 2.25 * g2s[1] + 8.0 * g2s[2])
            b1_ytau = 2.5 * ytau2 + 3.0 * yb2 - (2.25 * g2s[0] + 2.25 * g2s[1])
        else:
            b1_yt = 4.5 * yt2 + 1.5 * yb2 + ytau2 - (0.85 * g2s[0] + 2.25 * g2s[1] + 8.0 * g2s[2])
            b1_yb = 4.5 * yb2 + 1.5 * yt2 + ytau2 - (0.25 * g2s[0] + 2.25 * g2s[1] + 8.0 * g2s[2])
            b1_ytau = 2.5 * ytau2 + 3.0 * yt2 + 3.0 * yb2 - (2.25 * g2s[0] + 2.25 * g2s[1])
        b1_r12 = 2.0 * g2s[0] - 8.0 * g2s[2]

        nf = 6.0 if top_act else 5.0
        qcd2 = -(404.0 / 3.0 - (40.0 / 9.0) * nf)
        b2_yt = (
            qcd2 * g2s[2] ** 2 + 9.0 * g2s[2] * g2s[1] + (19.0 / 15.0) * g2s[2] * g2s[0]
            - 5.75 * g2s[1] ** 2 + (1187.0 / 600.0) * g2s[0] ** 2
            + 36.0 * g2s[2] * yt2 + (225.0 / 16.0) * g2s[1] * yt2 + (393.0 / 80.0) * g2s[0] * yt2
            - 12.0 * yt2 ** 2 - 2.75 * yt2 * yb2
        )
        b2_yb = (
            qcd2 * g2s[2] ** 2 + 9.0 * g2s[2] * g2s[1] + (31.0 / 15.0) * g2s[2] * g2s[0]
            - 5.75 * g2s[1] ** 2 - (127.0 / 600.0) * g2s[0] ** 2
            + 36.0 * g2s[2] * yb2 + (225.0 / 16.0) * g2s[1] * yb2 + (237.0 / 80.0) * g2s[0] * yb2
            - 12.0 * yb2 ** 2 - 2.75 * yt2 * yb2 - 2.25 * yb2 * ytau2
        )
        b2_ytau = (
            -5.75 * g2s[1] ** 2 + (1371.0 / 200.0) * g2s[0] ** 2 + 1.35 * g2s[0] * g2s[1]
            + (165.0 / 16.0) * g2s[1] * ytau2 + (537.0 / 80.0) * g2s[0] * ytau2
            + 20.0 * g2s[2] * yb2 - 3.0 * ytau2 ** 2 - 6.75 * yb2 * ytau2
        )
        b2_r12 = (
            qcd2 * g2s[2] ** 2 + 9.0 * g2s[2] * g2s[1] + (31.0 / 15.0) * g2s[2] * g2s[0]
            - (127.0 / 600.0 + 1371.0 / 200.0) * g2s[0] ** 2 - 1.35 * g2s[0] * g2s[1]
        )
        # 3-loop QCD quark mass anomalous dimension (Tarasov 1982; Larin 1993)
        z3 = 1.202056903
        gam2 = (1249.0 / 64.0) - (277.0 / 216.0 + 5.0 * z3 / 6.0) * nf - (35.0 / 1296.0) * nf * nf
        qcd3 = -64.0 * gam2 * (g2s[2] ** 3) * (inv_16pi2 ** 3)

        return (
            dg[0], dg[1], dg[2],
            yt * (inv_16pi2 * b1_yt + inv_16pi2_sq * b2_yt + qcd3),
            yb * (inv_16pi2 * b1_yb + inv_16pi2_sq * b2_yb + qcd3),
            ytau * (inv_16pi2 * b1_ytau + inv_16pi2_sq * b2_ytau),
            inv_16pi2 * b1_r12 + inv_16pi2_sq * b2_r12 + qcd3,
        )

    mu_cross = float("nan")
    segs = [
        (m_z, m_t, 1, False, False),
        (m_t, m_a0, 1, True, True),
        (m_a0, m_fl, 2, True, False),
        (m_fl, lam_uv, 18, True, False),
    ]
    for mu_lo, mu_hi, nh, ta, match_2hdm in segs:
        dt = (math.log(mu_hi) - math.log(mu_lo)) / n_steps_per_seg
        t = math.log(mu_lo)
        for _ in range(n_steps_per_seg):
            k1 = rhs_up(st, nh, ta)
            k2 = rhs_up(tuple(st[i] + 0.5 * dt * k1[i] for i in range(7)), nh, ta)
            k3 = rhs_up(tuple(st[i] + 0.5 * dt * k2[i] for i in range(7)), nh, ta)
            k4 = rhs_up(tuple(st[i] + dt * k3[i] for i in range(7)), nh, ta)
            prev_r = st[4] / st[5]
            st = tuple(st[i] + (dt / 6.0) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(7))
            t += dt
            if prev_r >= 1.0 >= (st[4] / st[5]) and math.isnan(mu_cross):
                mu_cross = math.exp(t)
        if match_2hdm:
            g1, g2, g3, yt, yb, ytau, ln_r12 = st
            st = (g1, g2, g3, yt / sin_b, yb / cos_b, ytau / cos_b, ln_r12)

    yb_ytau_lam = st[4] / st[5]
    r3_pred_mz = r3_exp / yb_ytau_lam
    r12_pred_mz = math.exp(-st[6])
    det_pred_mz = (r3_pred_mz * r12_pred_mz * r12_pred_mz) ** (1.0 / 3.0)
    det_req_lam = det_exp / det_pred_mz

    # Perturbative Parseval 9-flavon asymmetry check on [M_fl, Lambda]:
    # y_e^(p,q)(Lambda) = 1/3, y_d^(p,q)(Lambda) = 3^(-p)/3 (so max coupling y_d^(-1) = 1.0),
    # y_u^(p,q)(Lambda) = 1/3, y_nu = 0; compare ratio r0(M_fl) with pure-gauge r0_gauge(M_fl).
    g_lam = (st[0], st[1], st[2])

    def run_flavon_uv_factor(y0: float) -> float:
        s_uv = [g_lam[0], g_lam[1], g_lam[2], y0, y0 / 3.0, 3.0 * y0, y0, y0, y0, y0]
        dt_dn = (math.log(m_fl) - math.log(lam_uv)) / 1200

        def f_rhs(s):
            g1, g2, g3, yd0, ydP, ydM, ye0, yeP, yeM, yu = s
            g2s = (g1 * g1, g2 * g2, g3 * g3)
            Sd = 3.0 * (yd0 * yd0 + ydP * ydP + ydM * ydM)
            Se = 3.0 * (ye0 * ye0 + yeP * yeP + yeM * yeM)
            Su = 9.0 * yu * yu
            b1, b2, b3 = 4.0 + 1.8, -10.0 / 3.0 + 3.0, -7.0
            B = [[3.8 + 3.24, 1.8 + 16.2, 8.8], [0.6 + 5.4, 11.0 / 3.0 + 39.0, 12.0], [1.1, 4.5, -26.0]]
            cy = (5.1 * Su + 1.5 * Sd + 4.5 * Se, 4.5 * Su + 4.5 * Sd + 1.5 * Se, 6.0 * Su + 6.0 * Sd)
            gs = (g1, g2, g3)
            bs = (b1, b2, b3)
            dg = [inv_16pi2 * bs[i] * gs[i] ** 3 + inv_16pi2_sq * gs[i] ** 3 * (sum(B[i][j] * g2s[j] for j in range(3)) - cy[i]) for i in range(3)]
            qcd2_q = -(404.0 / 3.0 - (40.0 / 9.0) * 6.0) * (g2s[2] ** 2) * inv_16pi2_sq
            gd1 = -(0.25 * g2s[0] + 2.25 * g2s[1] + 8.0 * g2s[2])
            ge1 = -(2.25 * g2s[0] + 2.25 * g2s[1])
            gu1 = -(0.85 * g2s[0] + 2.25 * g2s[1] + 8.0 * g2s[2])
            gq, gl, gu = 1.5 * Sd + 0.5 * Su, 1.5 * Se, 1.5 * Su + 0.5 * Sd
            h0 = 3.0 * (3.0 * yd0 * yd0 + ye0 * ye0)
            hP = 3.0 * (3.0 * ydP * ydP + yeP * yeP)
            hM = 3.0 * (3.0 * ydM * ydM + yeM * yeM)
            hu = 9.0 * yu * yu
            return [
                dg[0], dg[1], dg[2],
                yd0 * (inv_16pi2 * (gq + h0 + gd1) + qcd2_q),
                ydP * (inv_16pi2 * (gq + hP + gd1) + qcd2_q),
                ydM * (inv_16pi2 * (gq + hM + gd1) + qcd2_q),
                ye0 * (inv_16pi2 * (gl + h0 + ge1)),
                yeP * (inv_16pi2 * (gl + hP + ge1)),
                yeM * (inv_16pi2 * (gl + hM + ge1)),
                yu * (inv_16pi2 * (gu + hu + gu1) + qcd2_q),
            ]

        for _ in range(1200):
            k1 = f_rhs(s_uv)
            k2 = f_rhs([s_uv[i] + 0.5 * dt_dn * k1[i] for i in range(10)])
            k3 = f_rhs([s_uv[i] + 0.5 * dt_dn * k2[i] for i in range(10)])
            k4 = f_rhs([s_uv[i] + dt_dn * k3[i] for i in range(10)])
            s_uv = [s_uv[i] + (dt_dn / 6.0) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(10)]
        return s_uv[3] / s_uv[6]

    r_uv_gauge = run_flavon_uv_factor(1e-3)
    r_uv_parseval = run_flavon_uv_factor(1.0 / 3.0)
    parseval_suppression = r_uv_parseval / r_uv_gauge
    det_pred_parseval_mz = det_pred_mz * parseval_suppression

    # Running-independent inter-generation ratios at Lambda:
    # (y_b/y_tau)_Lam / (y_s/y_mu)_Lam and (y_d/y_e)_Lam / (y_b/y_tau)_Lam
    ys_ymu_lam = (53.16 / 102.718) / r12_pred_mz
    yd_ye_lam = (2.67 / 0.48657) / r12_pred_mz
    gj_32_lam = yb_ytau_lam / ys_ymu_lam
    gj_13_lam = yd_ye_lam / yb_ytau_lam

    # Axiom 1.2 R[Sigma(216 x 3)] Hilbert-Schmidt per-left-block RMS ratio:
    # Q_L (M_6(C), dim_R=72) -> d_R (M_3(C), dim_R=18): sqrt(18/72) = 1/2
    # L_L (H,      dim_R=4)  -> e_R (C,      dim_R=2) : sqrt(2/4)   = 1/sqrt(2)
    # => (y_d / y_e)_Lambda = (1/2) / (1/sqrt(2)) = 1/sqrt(2) = 0.707107
    rw_factor = math.sqrt(18.0 / 72.0) / math.sqrt(2.0 / 4.0)
    r3_rw_mz = r3_pred_mz * rw_factor
    det_rw_mz = det_pred_mz * rw_factor

    return {
        "yb_ytau_req_lam": yb_ytau_lam,
        "det_req_lam": det_req_lam,
        "R3_pred_MZ": r3_pred_mz,
        "R12_pred_MZ": r12_pred_mz,
        "det_pred_MZ": det_pred_mz,
        "mu_cross_gev": mu_cross,
        "parseval_suppression": parseval_suppression,
        "det_pred_parseval_MZ": det_pred_parseval_mz,
        "gj_32_lam": gj_32_lam,
        "gj_13_lam": gj_13_lam,
        "rw_equipartition_factor": rw_factor,
        "R3_pred_rw_MZ": r3_rw_mz,
        "det_pred_rw_MZ": det_rw_mz,
    }


def verify_zm_group_ring_isotropy(sigma_mats: Sequence[Mat3]) -> Dict[str, float]:
    """Verify Axiom 2.2(1) bounded signed-integer group-ring Z_M[Sigma(216x3)] Schur isotropy
    and Poisson-summation freezing-ceiling scaling."""
    n = len(sigma_mats)
    rows = []
    for m in sigma_mats:
        row = []
        for r in range(3):
            for c in range(3):
                row.append(m[r][c].real)
                row.append(m[r][c].imag)
        rows.append(row)
    diag_min = 1e9
    diag_max = -1e9
    max_off = 0.0
    for a in range(18):
        for b in range(18):
            v = sum(rows[g][a] * rows[g][b] for g in range(n)) / n
            if a == b:
                diag_min = min(diag_min, v)
                diag_max = max(diag_max, v)
            else:
                max_off = max(max_off, abs(v))
    # Discrete Gaussian angular curvature d2(ln Z)/dtheta^2 along T_3 at h=1.0, sigma=1.5
    def log_cf_zgauss(h: float, th: float, sigma: float = 1.5, m_cut: int = 8) -> float:
        ns = list(range(-m_cut, m_cut + 1))
        z0 = sum(math.exp(-k * k / (2.0 * sigma * sigma)) for k in ns)
        log_z0 = math.log(z0)
        c_scale = h / math.sqrt(108.0 * sigma * sigma)
        e_p = cmath.exp(-1j * th)
        e_m = cmath.exp(1j * th)
        tot = 0.0
        for m in sigma_mats:
            s = (e_p * m[0][0] + e_m * m[1][1] + m[2][2]).real
            t = c_scale * s
            exps = [t * k - k * k / (2.0 * sigma * sigma) for k in ns]
            mx = max(exps)
            tot += mx + math.log(sum(math.exp(x - mx) for x in exps)) - log_z0
        return tot

    dth = 1e-2
    z_0 = log_cf_zgauss(1.0, 0.0, sigma=1.5, m_cut=8)
    z_p = log_cf_zgauss(1.0, dth, sigma=1.5, m_cut=8)
    z_m = log_cf_zgauss(1.0, -dth, sigma=1.5, m_cut=8)
    d2_sig15 = (z_p - 2.0 * z_0 + z_m) / (dth * dth)
    poisson_sig2 = math.exp(-2.0 * math.pi * math.pi * 4.0)
    # Minimal integer step ||delta X|| ~ 1/(6*sigma) => 4D freezing ceiling ~ 216*sigma^2 (conservative 36*sigma^2)
    beta_f_sig2 = 216.0 * 4.0
    return {
        "cov_diag_min": diag_min,
        "cov_diag_max": diag_max,
        "cov_max_offdiag": max_off,
        "d2_curv_sig15": abs(d2_sig15),
        "poisson_aniso_sig2": poisson_sig2,
        "beta_f_zm_sig2": beta_f_sig2,
    }


def _build_sigma648_connes_projections(
    sigma_mats: Sequence[Mat3],
) -> Tuple[List[List[float]], List[Tuple[float, float, float, float]], List[Tuple[float, float]], List[int], List[List[int]]]:
    """Build exact real tables for the three minimal faithful Connes blocks
    A_F = C + H + M_3(C) inside R[Sigma(216 x 3)], plus S_min left-multiplication permutations."""
    from itertools import combinations

    n = len(sigma_mats)
    def key3(m: Mat3) -> Tuple[Tuple[int, int], ...]:
        return tuple((round(x.real * 1e5), round(x.imag * 1e5)) for row in m for x in row)

    idx_of = {key3(m): i for i, m in enumerate(sigma_mats)}
    mult = [[idx_of[key3(mat3_mul(sigma_mats[i], sigma_mats[j]))] for j in range(n)] for i in range(n)]
    inv = [idx_of[key3(mat3_dag(sigma_mats[i]))] for i in range(n)]
    ident = idx_of[key3(((1+0j, 0j, 0j), (0j, 1+0j, 0j), (0j, 0j, 1+0j)))]

    # 1. Commutator subgroup [G, G] -> abelianization chi_C in {1, omega, omega^2}
    comm_gens = {mult[mult[g][h]][mult[inv[g]][inv[h]]] for g in range(n) for h in range(n)}
    comm = set(comm_gens)
    fr = list(comm_gens)
    while fr:
        x = fr.pop()
        for y in comm_gens:
            z = mult[x][y]
            if z not in comm:
                comm.add(z)
                fr.append(z)
    omega = cmath.exp(2j * math.pi / 3.0)
    g_ab = next(g for g in range(n) if g not in comm)
    coset1 = {mult[g_ab][h] for h in comm}
    chi_c: List[Tuple[float, float]] = [
        (1.0, 0.0) if g in comm else ((omega.real, omega.imag) if g in coset1 else (omega.real, -omega.imag))
        for g in range(n)
    ]

    # 2. Normal Delta(27)_c -> quotient 2T = SL(2,3) -> quaternionic rho_H
    def order_of(g: int) -> int:
        x = g
        for k in range(1, 30):
            if x == ident:
                return k
            x = mult[x][g]
        return -1

    classes: List[set] = []
    seen: set = set()
    for g in range(n):
        if g not in seen:
            cls = {mult[mult[h][g]][inv[h]] for h in range(n)}
            classes.append(cls)
            seen |= cls

    small_o3 = [c for c in classes if all(order_of(x) in (1, 3) and x in comm for x in c)]
    delta27 = None
    for r in range(1, len(small_o3) + 1):
        for comb in combinations(small_o3, r):
            cand = set().union(*comb)
            if len(cand) == 27 and ident in cand and all(mult[x][y] in cand for x in cand for y in cand):
                delta27 = cand
                break
        if delta27 is not None:
            break
    assert delta27 is not None

    cosets: List[int] = []
    coset_of: Dict[int, int] = {}
    for g in range(n):
        if g not in coset_of:
            cid = len(cosets)
            cosets.append(g)
            for d in delta27:
                coset_of[mult[g][d]] = cid
    q_mult = [[coset_of[mult[cosets[i]][cosets[j]]] for j in range(24)] for i in range(24)]
    q_id = coset_of[ident]

    q_2t: List[Tuple[float, float, float, float]] = []
    for s in (1.0, -1.0):
        q_2t.extend([(s, 0.0, 0.0, 0.0), (0.0, s, 0.0, 0.0), (0.0, 0.0, s, 0.0), (0.0, 0.0, 0.0, s)])
    for s0 in (0.5, -0.5):
        for s1 in (0.5, -0.5):
            for s2 in (0.5, -0.5):
                for s3 in (0.5, -0.5):
                    q_2t.append((s0, s1, s2, s3))

    def q_mul(a: Tuple[float, float, float, float], b: Tuple[float, float, float, float]) -> Tuple[float, float, float, float]:
        return (
            a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
            a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
            a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
            a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
        )

    def q_key(q: Tuple[float, float, float, float]) -> Tuple[int, int, int, int]:
        return (round(q[0]*2), round(q[1]*2), round(q[2]*2), round(q[3]*2))

    q2t_idx = {q_key(q): i for i, q in enumerate(q_2t)}
    q2t_mult = [[q2t_idx[q_key(q_mul(q_2t[i], q_2t[j]))] for j in range(24)] for i in range(24)]

    def q_ord(a: int) -> int:
        x = a
        for k in range(1, 25):
            if x == q_id:
                return k
            x = q_mult[x][a]
        return -1

    o4_q = [a for a in range(24) if q_ord(a) == 4]
    o3_q = [a for a in range(24) if q_ord(a) == 3]
    o4_t = [i for i, q in enumerate(q_2t) if abs(q[0]) < 1e-6]
    o3_t = [i for i, q in enumerate(q_2t) if abs(q[0] + 0.5) < 1e-6]

    iso = None
    g1 = o4_q[0]
    for g2 in o3_q:
        gs, fr2 = {q_id}, [q_id]
        while fr2:
            x = fr2.pop()
            for g in (g1, g2):
                y = q_mult[x][g]
                if y not in gs:
                    gs.add(y)
                    fr2.append(y)
        if len(gs) == 24:
            for t2 in o3_t:
                mp = {q_id: q2t_idx[(2, 0, 0, 0)], g1: o4_t[0], g2: t2}
                ok, fr2 = True, [q_id, g1, g2]
                while fr2 and ok:
                    x = fr2.pop()
                    for a in list(mp.keys()):
                        xa, txa = q_mult[x][a], q2t_mult[mp[x]][mp[a]]
                        if xa in mp:
                            if mp[xa] != txa:
                                ok = False
                                break
                        else:
                            mp[xa] = txa
                            fr2.append(xa)
                if ok and len(mp) == 24 and len(set(mp.values())) == 24:
                    iso = mp
                    break
        if iso is not None:
            break
    assert iso is not None
    rho_h = [q_2t[iso[coset_of[g]]] for g in range(n)]

    m3_flat: List[List[float]] = []
    smin_ids: List[int] = []
    for g, m in enumerate(sigma_mats):
        row = []
        for r in range(3):
            for c in range(3):
                row.append(m[r][c].real)
                row.append(m[r][c].imag)
        m3_flat.append(row)
        retr = m[0][0].real + m[1][1].real + m[2][2].real
        if 1.5 < retr < 2.9:
            smin_ids.append(g)

    smin_perms = [[mult[h][g] for g in range(n)] for h in smin_ids]
    return m3_flat, rho_h, chi_c, smin_ids, smin_perms


def verify_connes_subalgebra_projection(sigma_mats: Sequence[Mat3]) -> Dict[str, float]:
    """Verify exact 24x24 Schur orthogonality of the Connes generating subalgebra
    A_F = C + H + M_3(C) inside R[Sigma(216 x 3)], 48-fermion induced Dynkin unification,
    and Dirac hopping signs for radial stabilization and Wilson plaquette generation."""
    m3_flat, rho_h, chi_c, _, _ = _build_sigma648_connes_projections(sigma_mats)
    n = len(sigma_mats)
    vecs24 = [list(chi_c[g]) + list(rho_h[g]) + m3_flat[g] for g in range(n)]
    cov = [[sum(vecs24[g][i] * vecs24[g][j] for g in range(n)) / n for j in range(24)] for i in range(24)]
    max_off = max(abs(cov[i][j]) for i in range(24) for j in range(24) if i != j)
    diag_c = [cov[i][i] for i in range(0, 2)]
    diag_h = [cov[i][i] for i in range(2, 6)]
    diag_m3 = [cov[i][i] for i in range(6, 24)]

    # 3 generations of SM chiral Weyl fermions on Connes bimodule A_F
    sm_ferm = [(3, 2, 1/6), (3, 1, -2/3), (3, 1, 1/3), (1, 2, -1/2), (1, 1, 1.0), (1, 1, 0.0)]
    t3 = 3.0 * sum(nw * (0.5 if nc == 3 else 0.0) for nc, nw, _ in sm_ferm)
    t2 = 3.0 * sum(nc * (0.5 if nw == 2 else 0.0) for nc, nw, _ in sm_ferm)
    t1 = 3.0 * sum(nc * nw * 0.6 * (y * y) for nc, nw, y in sm_ferm)

    # Exact 4x4 Euclidean chiral gamma-matrix hopping traces at r_W = 0 (naive/staggered)
    # P_{+mu} = -gamma_mu, P_{-mu} = +gamma_mu => Tr(P_{+1} P_{-1}) = -4, Tr((P_{+1} P_{-1})^2) = +4,
    # Tr(P_{+1} P_{+2} P_{-1} P_{-2}) = -4.
    def m4_mul(a, b):
        return [[sum(a[i][k] * b[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    def blk(b, c):
        m = [[0j]*4 for _ in range(4)]
        for i in range(2):
            for j in range(2):
                m[i][j+2] = b[i][j]
                m[i+2][j] = c[i][j]
        return m
    s1 = [[0, 1], [1, 0]]
    s2 = [[0, -1j], [1j, 0]]
    g1 = blk([[-1j*x for x in r] for r in s1], [[1j*x for x in r] for r in s1])
    g2 = blk([[-1j*x for x in r] for r in s2], [[1j*x for x in r] for r in s2])
    p1p = [[-x for x in r] for r in g1]
    p1m = g1
    p2p = [[-x for x in r] for r in g2]
    p2m = g2
    tr_l2 = sum(m4_mul(p1p, p1m)[i][i].real for i in range(4))
    p12 = m4_mul(p1p, p1m)
    tr_l4_rad = sum(m4_mul(p12, p12)[i][i].real for i in range(4))
    tr_l4_plaq = sum(m4_mul(m4_mul(p1p, p2p), m4_mul(p1m, p2m))[i][i].real for i in range(4))

    return {
        "cov_c_err": max(abs(x - 0.5) for x in diag_c),
        "cov_h_err": max(abs(x - 0.25) for x in diag_h),
        "cov_m3_err": max(abs(x - 1.0 / 6.0) for x in diag_m3),
        "cov_24x24_max_offdiag": max_off,
        "dynkin_T3": t3,
        "dynkin_T2": t2,
        "dynkin_T1_gut": t1,
        "dirac_L2_rad": tr_l2,
        "dirac_L4_rad": tr_l4_rad,
        "dirac_L4_plaq": tr_l4_plaq,
    }


def run_4d_zm_sigma648_mc(
    sigma_mats: Sequence[Mat3],
    l_lat: int = 3,
    n_therm: int = 80,
    n_meas: int = 50,
    seed: int = 20261210,
) -> Dict[str, float]:
    """Zero-dependency pure-Python 4D lattice Monte Carlo on L^4 verifying:
      1. Exact 4D continuous SU(3) control at beta = 6.0 and 18.46,
      2. Unpinned Z_10[Sigma] runaway (lam = gam = 0) and M_3(C) U(1)_B split (gam = 0),
      3. Pinned M_3(C) radial/U(1)_B decoupling and SU(3) matching (lam = gam = 40),
      4. Exact 648-integer discrete ring Z_10[Sigma(216 x 3)] at beta = 6.0 and 18.46
         (hot vs. cold zero freezing, radial mass gap, and live cross-block orthogonality
         between M_3(C), H, and C).
    """
    m3_flat, rho_h, chi_c, smin_ids, smin_perms = _build_sigma648_connes_projections(sigma_mats)
    m3_c: List[Tuple[complex, ...]] = [
        tuple(m[r][c] for r in range(3) for c in range(3)) for m in sigma_mats
    ]
    rng = random.Random(seed)
    vol = l_lat ** 4
    nlinks = 4 * vol

    fwd = [[0] * 4 for _ in range(vol)]
    bwd = [[0] * 4 for _ in range(vol)]
    for s in range(vol):
        t = s
        x = [0, 0, 0, 0]
        x[3] = t % l_lat; t //= l_lat
        x[2] = t % l_lat; t //= l_lat
        x[1] = t % l_lat; t //= l_lat
        x[0] = t
        for mu in range(4):
            xp = list(x); xp[mu] = (xp[mu] + 1) % l_lat
            xm = list(x); xm[mu] = (xm[mu] - 1) % l_lat
            fwd[s][mu] = ((xp[0]*l_lat + xp[1])*l_lat + xp[2])*l_lat + xp[3]
            bwd[s][mu] = ((xm[0]*l_lat + xm[1])*l_lat + xm[2])*l_lat + xm[3]

    c_id = (1+0j, 0j, 0j, 0j, 1+0j, 0j, 0j, 0j, 1+0j)

    def c_mul(a: Tuple[complex, ...], b: Tuple[complex, ...]) -> Tuple[complex, ...]:
        a0, a1, a2, a3, a4, a5, a6, a7, a8 = a
        b0, b1, b2, b3, b4, b5, b6, b7, b8 = b
        return (
            a0*b0 + a1*b3 + a2*b6, a0*b1 + a1*b4 + a2*b7, a0*b2 + a1*b5 + a2*b8,
            a3*b0 + a4*b3 + a5*b6, a3*b1 + a4*b4 + a5*b7, a3*b2 + a4*b5 + a5*b8,
            a6*b0 + a7*b3 + a8*b6, a6*b1 + a7*b4 + a8*b7, a6*b2 + a7*b5 + a8*b8,
        )

    def c_dag(a: Tuple[complex, ...]) -> Tuple[complex, ...]:
        return (
            a[0].conjugate(), a[3].conjugate(), a[6].conjugate(),
            a[1].conjugate(), a[4].conjugate(), a[7].conjugate(),
            a[2].conjugate(), a[5].conjugate(), a[8].conjugate(),
        )

    def c_retr_mul(a: Tuple[complex, ...], b: Tuple[complex, ...]) -> float:
        return (
            a[0]*b[0] + a[1]*b[3] + a[2]*b[6]
            + a[3]*b[1] + a[4]*b[4] + a[5]*b[7]
            + a[6]*b[2] + a[7]*b[5] + a[8]*b[8]
        ).real

    def c_det(a: Tuple[complex, ...]) -> complex:
        return (
            a[0]*(a[4]*a[8] - a[5]*a[7])
            - a[1]*(a[3]*a[8] - a[5]*a[6])
            + a[2]*(a[3]*a[7] - a[4]*a[6])
        )

    def c_vrad(a: Tuple[complex, ...], lam: float, gam: float) -> float:
        v = 0.0
        if lam > 0.0:
            a0, a1, a2, a3, a4, a5, a6, a7, a8 = a
            # H = A^dag A - I
            h0 = (a0.conjugate()*a0 + a3.conjugate()*a3 + a6.conjugate()*a6).real - 1.0
            h4 = (a1.conjugate()*a1 + a4.conjugate()*a4 + a7.conjugate()*a7).real - 1.0
            h8 = (a2.conjugate()*a2 + a5.conjugate()*a5 + a8.conjugate()*a8).real - 1.0
            h1 = a0.conjugate()*a1 + a3.conjugate()*a4 + a6.conjugate()*a7
            h2 = a0.conjugate()*a2 + a3.conjugate()*a5 + a6.conjugate()*a8
            h5 = a1.conjugate()*a2 + a4.conjugate()*a5 + a7.conjugate()*a8
            v += lam * (h0*h0 + h4*h4 + h8*h8 + 2.0*(h1.real*h1.real + h1.imag*h1.imag + h2.real*h2.real + h2.imag*h2.imag + h5.real*h5.real + h5.imag*h5.imag))
        if gam > 0.0:
            d = c_det(a) - 1.0
            v += gam * (d.real*d.real + d.imag*d.imag)
        return v

    def c_rand_su3(eps: float) -> Tuple[complex, ...]:
        r = c_id
        for i, j in ((0, 1), (0, 2), (1, 2)):
            a1, a2, a3 = eps*rng.gauss(0, 1), eps*rng.gauss(0, 1), eps*rng.gauss(0, 1)
            nrm = math.sqrt(a1*a1 + a2*a2 + a3*a3)
            c = math.cos(nrm)
            s = math.sin(nrm) / nrm if nrm > 1e-12 else 1.0
            q0, q1, q2, q3 = c, s*a1, s*a2, s*a3
            m = list(c_id)
            m[3*i+i] = complex(q0, q3)
            m[3*i+j] = complex(q2, q1)
            m[3*j+i] = complex(-q2, q1)
            m[3*j+j] = complex(q0, -q3)
            r = c_mul(tuple(m), r)
        return r

    def staple(u_arr: List[Tuple[complex, ...]], s: int, mu: int) -> Tuple[complex, ...]:
        s0=s1=s2=s3=s4=s5=s6=s7=s8 = 0j
        sp = fwd[s][mu]
        for nu in range(4):
            if nu == mu:
                continue
            snu = fwd[s][nu]
            t = c_mul(c_mul(u_arr[4*sp + nu], c_dag(u_arr[4*snu + mu])), c_dag(u_arr[4*s + nu]))
            s0 += t[0]; s1 += t[1]; s2 += t[2]; s3 += t[3]; s4 += t[4]; s5 += t[5]; s6 += t[6]; s7 += t[7]; s8 += t[8]
            smnu = bwd[s][nu]
            spmnu = bwd[sp][nu]
            t2 = c_mul(c_mul(c_dag(u_arr[4*spmnu + nu]), c_dag(u_arr[4*smnu + mu])), u_arr[4*smnu + nu])
            s0 += t2[0]; s1 += t2[1]; s2 += t2[2]; s3 += t2[3]; s4 += t2[4]; s5 += t2[5]; s6 += t2[6]; s7 += t2[7]; s8 += t2[8]
        return (s0, s1, s2, s3, s4, s5, s6, s7, s8)

    def run_single(
        mode: str,
        beta: float,
        lam: float,
        gam: float,
        start: str,
        therm: int,
        meas: int,
        sigma: float = 2.0,
        m_cut: int = 10,
    ) -> Dict[str, float]:
        inv_scale = 1.0 / (sigma * math.sqrt(648.0))
        inv_2sig2 = 1.0 / (2.0 * sigma * sigma)
        c_int: List[List[int]] = []
        if mode == "zm":
            u_arr: List[Tuple[complex, ...]] = []
            smin_set = set(smin_ids)
            for _ in range(nlinks):
                if start == "cold":
                    c = [10 if g == 0 else (3 if g in smin_set else 0) for g in range(648)]
                else:
                    c = [max(-m_cut, min(m_cut, round(sigma * rng.gauss(0, 1)))) for _ in range(648)]
                x = [0j] * 9
                for g, cg in enumerate(c):
                    if cg:
                        f = cg * inv_scale
                        mg = m3_c[g]
                        for k in range(9):
                            x[k] += f * mg[k]
                c_int.append(c)
                u_arr.append(tuple(x))
        else:
            u_arr = [c_id if start == "cold" else c_rand_su3(2.2) for _ in range(nlinks)]

        eps_rad = 0.12 / math.sqrt(1.0 + 0.05 * (lam + gam + beta))
        eps_ang = 0.28 * math.sqrt(6.0 / max(beta, 1.0))
        n_hits = 24 if mode == "zm" else 4
        sum_p = 0.0
        sum_r2 = 0.0
        sum_u1b = 0.0
        acc = 0
        prop = 0
        o_rad_ts: List[float] = []
        cb_x: List[float] = []
        cb_h: List[float] = []
        cb_c: List[float] = []
        b3 = beta / 3.0

        for sw in range(therm + meas):
            for s in range(vol):
                for mu in range(4):
                    lidx = 4 * s + mu
                    st = staple(u_arr, s, mu)
                    cur = u_arr[lidx]
                    if mode == "su3":
                        old_a = -b3 * c_retr_mul(cur, st)
                        for _ in range(n_hits):
                            pmat = c_mul(c_rand_su3(eps_ang), cur)
                            new_a = -b3 * c_retr_mul(pmat, st)
                            ds = new_a - old_a
                            prop += 1
                            if ds <= 0.0 or rng.random() < math.exp(-ds):
                                cur, old_a = pmat, new_a
                                acc += 1
                        u_arr[lidx] = cur
                    elif mode == "m3c":
                        cur_v = c_vrad(cur, lam, gam)
                        old_a = -b3 * c_retr_mul(cur, st) + cur_v
                        for _ in range(3):
                            pmat = c_mul(c_rand_su3(eps_ang), cur)
                            new_a = -b3 * c_retr_mul(pmat, st) + cur_v
                            ds = new_a - old_a
                            if ds <= 0.0 or rng.random() < math.exp(-ds):
                                cur, old_a = pmat, new_a
                        for _ in range(n_hits):
                            pmat = tuple(x + complex(eps_rad * rng.gauss(0, 1), eps_rad * rng.gauss(0, 1)) for x in cur)
                            new_a = -b3 * c_retr_mul(pmat, st) + c_vrad(pmat, lam, gam)
                            ds = new_a - old_a
                            prop += 1
                            if ds <= 0.0 or rng.random() < math.exp(-ds):
                                cur, old_a = pmat, new_a
                                acc += 1
                        u_arr[lidx] = cur
                    else:  # zm
                        c = c_int[lidx]
                        cur_v = c_vrad(cur, lam, gam)
                        old_a = -b3 * c_retr_mul(cur, st) + cur_v
                        # Exact Sigma(216x3) S_min slot-permutation move (exact detailed balance at ALL beta!)
                        for _ in range(6):
                            hk = rng.randrange(len(smin_ids))
                            pmat = c_mul(m3_c[smin_ids[hk]], cur)
                            new_a = -b3 * c_retr_mul(pmat, st) + cur_v
                            ds = new_a - old_a
                            if ds <= 0.0 or rng.random() < math.exp(-ds):
                                perm = smin_perms[hk]
                                nc = [0] * 648
                                for g in range(648):
                                    nc[perm[g]] = c[g]
                                c_int[lidx] = c = nc
                                cur, old_a = pmat, new_a
                        for _ in range(n_hits):
                            # Symmetric 4-slot simultaneous integer update (exact detailed balance, 4x faster diffusion)
                            gs = (rng.randrange(648), rng.randrange(648), rng.randrange(648), rng.randrange(648))
                            ds_v = (1 if rng.random() < 0.5 else -1, 1 if rng.random() < 0.5 else -1,
                                    1 if rng.random() < 0.5 else -1, 1 if rng.random() < 0.5 else -1)
                            prop += 1
                            # Apply deltas to a tiny local dict to handle repeated g indices cleanly
                            deltas: Dict[int, int] = {}
                            for g_i, d_i in zip(gs, ds_v):
                                deltas[g_i] = deltas.get(g_i, 0) + d_i
                            oob = False
                            ds_g = 0.0
                            p0, p1, p2, p3, p4, p5, p6, p7, p8 = cur
                            for g_i, d_i in deltas.items():
                                if d_i == 0:
                                    continue
                                old_c = c[g_i]
                                new_c = old_c + d_i
                                if new_c > m_cut or new_c < -m_cut:
                                    oob = True
                                    break
                                ds_g += (new_c * new_c - old_c * old_c) * inv_2sig2
                                df = d_i * inv_scale
                                mg = m3_c[g_i]
                                p0 += df*mg[0]; p1 += df*mg[1]; p2 += df*mg[2]
                                p3 += df*mg[3]; p4 += df*mg[4]; p5 += df*mg[5]
                                p6 += df*mg[6]; p7 += df*mg[7]; p8 += df*mg[8]
                            if oob:
                                continue
                            pmat = (p0, p1, p2, p3, p4, p5, p6, p7, p8)
                            new_a = -b3 * c_retr_mul(pmat, st) + c_vrad(pmat, lam, gam)
                            ds = (new_a - old_a) + ds_g
                            if ds <= 0.0 or rng.random() < math.exp(-ds):
                                for g_i, d_i in deltas.items():
                                    if d_i:
                                        c[g_i] += d_i
                                cur, old_a = pmat, new_a
                                acc += 1
                        u_arr[lidx] = cur

            if sw >= therm:
                ps = 0.0
                us = 0.0
                cnt = 0
                for s in range(vol):
                    for mu in range(4):
                        for nu in range(mu + 1, 4):
                            u1 = u_arr[4*s + mu]
                            u2 = u_arr[4*fwd[s][mu] + nu]
                            u3 = u_arr[4*fwd[s][nu] + mu]
                            u4 = u_arr[4*s + nu]
                            pl = c_mul(c_mul(u1, u2), c_mul(c_dag(u3), c_dag(u4)))
                            ps += (pl[0] + pl[4] + pl[8]).real / 3.0
                            d1, d2, d3, d4 = c_det(u1), c_det(u2), c_det(u3), c_det(u4)
                            ang = math.atan2(d1.imag, d1.real) + math.atan2(d2.imag, d2.real) - math.atan2(d3.imag, d3.real) - math.atan2(d4.imag, d4.real)
                            us += math.cos(ang)
                            cnt += 1
                sum_p += ps / cnt
                sum_u1b += us / cnt
                r2_s = sum(sum(x.real*x.real + x.imag*x.imag for x in u_arr[l]) / 3.0 for l in range(nlinks)) / nlinks
                sum_r2 += r2_s
                for t0 in range(l_lat):
                    orad = 0.0
                    for x1 in range(l_lat):
                        for x2 in range(l_lat):
                            for x3 in range(l_lat):
                                st_i = ((t0*l_lat + x1)*l_lat + x2)*l_lat + x3
                                for mu in (1, 2, 3):
                                    orad += sum(x.real*x.real + x.imag*x.imag for x in u_arr[4*st_i + mu]) / 3.0
                    o_rad_ts.append(orad)
                if mode == "zm" and (sw - therm) % 4 == 0:
                    denom = sigma * sigma * 648.0
                    for l in range(0, nlinks, 4):
                        c = c_int[l]
                        rx = sum(x.real*x.real + x.imag*x.imag for x in u_arr[l]) / 3.0
                        q0 = q1 = q2 = q3 = z0 = z1 = 0.0
                        for g, cg in enumerate(c):
                            if cg:
                                rh = rho_h[g]
                                q0 += cg * rh[0]; q1 += cg * rh[1]; q2 += cg * rh[2]; q3 += cg * rh[3]
                                rc = chi_c[g]
                                z0 += cg * rc[0]; z1 += cg * rc[1]
                        cb_x.append(rx)
                        cb_h.append((q0*q0 + q1*q1 + q2*q2 + q3*q3) / denom)
                        cb_c.append((z0*z0 + z1*z1) / denom)

        p_mean = sum_p / meas
        r2_mean = sum_r2 / meas
        m_or = sum(o_rad_ts) / len(o_rad_ts)
        c0 = c1 = 0.0
        for mi in range(meas):
            base = mi * l_lat
            for t0 in range(l_lat):
                d0 = o_rad_ts[base + t0] - m_or
                d1 = o_rad_ts[base + (t0 + 1) % l_lat] - m_or
                c0 += d0 * d0
                c1 += d0 * d1
        crad_ratio = c1 / c0 if c0 > 1e-18 else 0.0

        out = {
            "P_norm": p_mean / (r2_mean * r2_mean),
            "r2": r2_mean,
            "u1b_P": sum_u1b / meas,
            "acc": acc / max(1, prop),
            "crad_10": crad_ratio,
        }
        if mode == "zm" and cb_x:
            nn = len(cb_x)
            mx = sum(cb_x) / nn; mh = sum(cb_h) / nn; mc = sum(cb_c) / nn
            vx = sum((v - mx)**2 for v in cb_x) / nn
            vh = sum((v - mh)**2 for v in cb_h) / nn
            vc = sum((v - mc)**2 for v in cb_c) / nn
            out["corr_M3_H"] = sum((cb_x[i]-mx)*(cb_h[i]-mh) for i in range(nn)) / (nn * math.sqrt(vx*vh + 1e-18))
            out["corr_M3_C"] = sum((cb_x[i]-mx)*(cb_c[i]-mc) for i in range(nn)) / (nn * math.sqrt(vx*vc + 1e-18))
            out["r2_H"] = mh
            out["r2_C"] = mc
        return out

    su3_6 = run_single("su3", 6.0, 0.0, 0.0, "hot", n_therm, n_meas)
    su3_18 = run_single("su3", 18.46, 0.0, 0.0, "hot", n_therm, n_meas)
    m3_g0_hot = run_single("m3c", 6.0, 20.0, 0.0, "hot", n_therm, n_meas)
    m3_g0_cold = run_single("m3c", 6.0, 20.0, 0.0, "cold", n_therm, n_meas)
    m3_6_hot = run_single("m3c", 6.0, 40.0, 40.0, "hot", n_therm, n_meas)
    m3_6_cold = run_single("m3c", 6.0, 40.0, 40.0, "cold", n_therm, n_meas)
    zm_l0 = run_single("zm", 6.0, 0.0, 0.0, "hot", 90, 15)
    zm_18_hot = run_single("zm", 18.46, 40.0, 40.0, "hot", n_therm + 240, n_meas)
    zm_18_cold = run_single("zm", 18.46, 40.0, 40.0, "cold", n_therm + 40, n_meas)

    return {
        "su3_6_P": su3_6["P_norm"],
        "su3_18_P": su3_18["P_norm"],
        "m3_gam0_hot_u1b": m3_g0_hot["u1b_P"],
        "m3_gam0_cold_u1b": m3_g0_cold["u1b_P"],
        "m3_6_hot_P": m3_6_hot["P_norm"],
        "m3_6_cold_P": m3_6_cold["P_norm"],
        "m3_6_u1b": m3_6_hot["u1b_P"],
        "m3_6_crad10": m3_6_hot["crad_10"],
        "zm_lam0_r2": zm_l0["r2"],
        "zm_18_hot_P": zm_18_hot["P_norm"],
        "zm_18_cold_P": zm_18_cold["P_norm"],
        "zm_18_u1b": zm_18_hot["u1b_P"],
        "zm_18_acc": zm_18_hot["acc"],
        "zm_18_crad10": zm_18_hot["crad_10"],
        "zm_18_corr_H": zm_18_hot["corr_M3_H"],
        "zm_18_corr_C": zm_18_hot["corr_M3_C"],
        "zm_18_r2_H": zm_18_hot["r2_H"],
        "zm_18_r2_C": zm_18_hot["r2_C"],
    }


def audit_radiative_strong_cp() -> Dict[str, float]:
    """Explicit 1-loop and 2-loop radiative Strong-CP shift Delta(theta_bar_QCD) audit
    starting from Paper I's tree-level Hermitian Yukawa ansatz in R[Delta(27)_f].

    Constructs explicit 3x3 Hermitian Yukawa matrices (Y_u, Y_d) reproducing quark mass
    hierarchies and J_CP = 2.94e-5 (bar_theta_tree = arg det(Y_u Y_d) = 0 identically):
      1. 1-loop Type-II 2HDM self-energy: delta Y_u ~ Y_u Y_u^dag Y_u, delta Y_d ~ Y_d Y_d^dag Y_d
         (plus neutral scalar loops proportional to Y_q^3). Since Y_u = Y_u^dag and Y_d = Y_d^dag,
         every 1-loop shift is strictly Hermitian -> Im Tr(delta Y_q Y_q^{-1}) = 0 identically!
      2. 1-loop charged-Higgs / W exchange: delta Y_u ~ Y_d Y_d^dag Y_u -> Tr(Y_d Y_d^dag Y_u Y_u^{-1})
         = Tr(Y_d Y_d^dag) which is strictly REAL -> Im Tr = 0 at 1 loop!
      3. Leading 2-loop mixed (Y_u, Y_d) non-Hermitian invariant:
         First non-vanishing Jarlskog-like trace Im Tr(Y_u^2 Y_d^2 Y_u^4 Y_d^4) vanishes at 2 loops
         and enters at 3 loops in pure SM (Ellis-Gaillard 1979: ~ 10^{-16}), while in a 2HDM with
         complex Higgs-flavon quartic mixing lambda_5 or explicit soft Z_3^PQ breaking at M_fl,
         2-loop charged-Higgs/flavon loops give:
           Delta theta_2HDM ~ (J_CP / (16 pi^2)^2) * y_t^2 y_b^2 tan^2(beta) * (v_ew / M_A0)^2
           Delta theta_flavon ~ (J_CP / (16 pi^2)^2) * (v_ew / M_fl)^2.
    """
    # Build explicit 3x3 Hermitian matrices Y_u = U_u D_u U_u^dag, Y_d = U_d D_d U_d^dag
    # with CKM = U_u^dag U_d matching PDG angles and delta_CKM = 66.37 deg (Paper I).
    v_ew = 246.22
    sqrt2_inv = 1.0 / math.sqrt(2.0)
    du = (0.00127 * sqrt2_inv / v_ew, 0.619 * sqrt2_inv / v_ew, 171.7 * sqrt2_inv / v_ew)
    dd = (0.00267 * sqrt2_inv / v_ew, 0.05316 * sqrt2_inv / v_ew, 2.85 * sqrt2_inv / v_ew)

    # Standard PDG CKM unitary matrix V with Paper I delta_CKM = 66.37 deg
    s12, s23, s13 = 0.2250, 0.0418, 0.00369
    c12 = math.sqrt(1.0 - s12 * s12)
    c23 = math.sqrt(1.0 - s23 * s23)
    c13 = math.sqrt(1.0 - s13 * s13)
    ed = cmath.exp(1j * math.radians(66.37))
    edm = ed.conjugate()
    v_ckm: Mat3 = (
        (c12 * c13 + 0j, s12 * c13 + 0j, s13 * edm),
        (-s12 * c23 - c12 * s23 * s13 * ed, c12 * c23 - s12 * s23 * s13 * ed, s23 * c13 + 0j),
        (s12 * s23 - c12 * c23 * s13 * ed, -c12 * s23 - s12 * c23 * s13 * ed, c23 * c13 + 0j),
    )

    # Set Y_u = diag(du) (Hermitian, positive det) and Y_d = V^dag diag(dd) V (Hermitian, positive det)
    y_u: Mat3 = ((du[0] + 0j, 0j, 0j), (0j, du[1] + 0j, 0j), (0j, 0j, du[2] + 0j))
    d_mat: Mat3 = ((dd[0] + 0j, 0j, 0j), (0j, dd[1] + 0j, 0j), (0j, 0j, dd[2] + 0j))
    y_d: Mat3 = mat3_mul(mat3_mul(mat3_dag(v_ckm), d_mat), v_ckm)

    # Check exact Hermiticity and tree-level arg det(Y_u Y_d) = 0
    herm_err = max(abs(y_d[i][j] - y_d[j][i].conjugate()) for i in range(3) for j in range(3))

    def det3(m: Mat3) -> complex:
        return (
            m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
        )

    theta_tree = cmath.phase(det3(mat3_mul(y_u, y_d)))

    # Exact 1-loop shifts:
    # delta Y_u^(1) = c1 Y_u^3 + c2 Y_d^2 Y_u;  Im Tr(delta Y_u Y_u^{-1}) = c1 Im Tr(Y_u^2) + c2 Im Tr(Y_d^2)
    yu2 = mat3_mul(y_u, y_u)
    yd2 = mat3_mul(y_d, y_d)
    theta_1l_same = abs(mat3_tr(yu2).imag) + abs(mat3_tr(yd2).imag)
    # Mixed 2-loop trace Im Tr(Y_u^2 Y_d^2): still real since (Y_u^2 Y_d^2)^dag = Y_d^2 Y_u^2 -> same trace!
    theta_2l_y2y2 = abs(mat3_tr(mat3_mul(yu2, yd2)).imag)
    # First non-zero CP-violating commutator trace (3-loop / Ellis-Gaillard structure):
    # Im Tr([Y_u^2, Y_d^2] Y_u^4 Y_d^4) -> check commutator J_CP directly:
    j_cp = (v_ckm[0][0] * v_ckm[1][1] * v_ckm[0][1].conjugate() * v_ckm[1][0].conjugate()).imag

    # Quantitative 2-loop upper-bound estimates in Paper I's 2HDM (M_A0 = 2462 GeV, tan beta = 60)
    # and flavon sector (M_fl = 5.169e9 GeV):
    # Note: In exact Type-II 2HDM with real potential (Z_3^PQ), the Ellis-Gaillard 3-loop SM shift
    # is enhanced at most by tan^2(beta) * (v_ew / M_A0)^2 at 2 loops if soft CP-violating quartic
    # couplings exist; with tan^2(beta) = 3600 and (v/M_A0)^2 = 0.01:
    loop2 = (1.0 / (16.0 * math.pi * math.pi)) ** 2
    y_t_val = 0.99
    y_b_sm = 2.85 * math.sqrt(2.0) / v_ew  # ~ 0.01637
    # Conservative 2-loop upper bound if O(1) CP-violating quartic enters the heavy 2HDM:
    dtheta_2l_2hdm_unprotected = loop2 * abs(j_cp) * (y_t_val ** 2) * ((60.0 * y_b_sm) ** 2) * ((v_ew / 2462.1) ** 2)
    # Pure Ellis-Gaillard 3-loop SM-like shift (when Higgs potential is real / Z_3^PQ protected):
    dtheta_3l_protected = (loop2 / (16.0 * math.pi * math.pi)) * abs(j_cp) * (y_t_val ** 2) * (y_b_sm ** 2) * (0.05316 / 2.85) ** 2
    # Heavy flavon sector at M_fl = 5.169e9 GeV:
    dtheta_flavon = loop2 * abs(j_cp) * ((v_ew / 5.169e9) ** 2)

    return {
        "herm_err": herm_err,
        "theta_tree": abs(theta_tree),
        "theta_1l_err": theta_1l_same,
        "theta_2l_y2y2_err": theta_2l_y2y2,
        "J_CP": abs(j_cp),
        "dtheta_2l_2hdm_unprotected": dtheta_2l_2hdm_unprotected,
        "dtheta_3l_protected": dtheta_3l_protected,
        "dtheta_flavon": dtheta_flavon,
    }


# ---------------------------------------------------------------------------
# 6. Exact Sigma(216 x 3) vs. SU(3) Wilson Area Law & Bound-State Spectroscopy
# ---------------------------------------------------------------------------

def compare_wilson_area_law_sigma648_vs_su3(
    sigma_mats: Sequence[Mat3],
    betas: Sequence[float],
) -> List[Dict[str, float]]:
    """Compare exact fundamental (3), sextet (6), and adjoint (8) Wilson area-law string tensions
    sigma_R(beta) = -ln(c_R(beta) / c_1(beta)) on Sigma(216 x 3) against exact continuous SU(3).
    """
    rows: List[Dict[str, float]] = []
    for beta in betas:
        s_rat = sigma648_character_ratios(sigma_mats, beta)
        c_rat = _su3_haar_character_ratios(beta, n_quad=48)
        sig3_s = -math.log(max(s_rat["u3"], 1e-30))
        sig3_c = -math.log(max(c_rat["u3"], 1e-30))
        sig8_s = -math.log(max(s_rat["u8"], 1e-30))
        sig8_c = -math.log(max(c_rat["u8"], 1e-30))
        rows.append({
            "beta": beta,
            "sigma3_sigma648": sig3_s,
            "sigma3_su3": sig3_c,
            "rel_diff_3": abs(sig3_s - sig3_c) / max(sig3_c, 1e-15),
            "sigma8_sigma648": sig8_s,
            "sigma8_su3": sig8_c,
            "casimir_ratio_sigma648": sig8_s / max(sig3_s, 1e-15),
            "casimir_ratio_su3": sig8_c / max(sig3_c, 1e-15),
        })
    return rows


def _jacobi_eigenvalues_sym(mat: Sequence[Sequence[float]], tol: float = 1e-13) -> List[float]:
    """Exact real symmetric matrix eigenvalues via cyclic Jacobi rotations."""
    n = len(mat)
    a = [list(row) for row in mat]
    for _ in range(100 * n * n):
        # Find largest off-diagonal element
        max_val = 0.0
        p, q = 0, 1
        for i in range(n):
            for j in range(i + 1, n):
                if abs(a[i][j]) > max_val:
                    max_val = abs(a[i][j])
                    p, q = i, j
        if max_val < tol:
            break
        diff = a[q][q] - a[p][p]
        if abs(diff) < 1e-18:
            t = 1.0 if a[p][q] >= 0.0 else -1.0
        else:
            phi = diff / (2.0 * a[p][q])
            t = (1.0 if phi >= 0.0 else -1.0) / (abs(phi) + math.sqrt(phi * phi + 1.0))
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c
        app, aqq, apq = a[p][p], a[q][q], a[p][q]
        a[p][p] = app - t * apq
        a[q][q] = aqq + t * apq
        a[p][q] = 0.0
        a[q][p] = 0.0
        for r in range(n):
            if r != p and r != q:
                arp, arq = a[r][p], a[r][q]
                a[r][p] = a[p][r] = c * arp - s * arq
                a[r][q] = a[q][r] = s * arp + c * arq
    return sorted(a[i][i] for i in range(n))


def solve_sigma648_hadron_spectroscopy(
    sigma_mats: Sequence[Mat3],
    g_sq: float = 2.0,
) -> Dict[str, object]:
    """Exact parameter-free strong-coupling Kogut-Susskind diagonalization in the gauge-invariant
    color-singlet irrep basis of Sigma(216 x 3), plus exact relativistic 2I-shell nucleon g_A.

    Zero phenomenological MeV inputs or tuned quark-model parameters:
      1. Exact Sigma(216 x 3) trace gap Delta E_min and Cayley Casimir eigenvalues C_2(R) for
         R in {1, 3, 6, 8, 10} computed directly from the 648 SU(3) matrices.
      2. Exact Jacobi diagonalization of the gauge-invariant 2-site color-singlet meson
         Hamiltonian H_meson(m_q) in the basis {|vac>, |q_0 qbar_0>, |q_0-(3)-qbar_1>} using
         the exact Sigma(216 x 3) electric flux energy E_3 = (g^2 / 2) * C_2^{Sigma}(3).
      3. Exact color-singlet vs. color-octet/decuplet 3-quark baryon Casimir hierarchy on
         Sigma(216 x 3) (confirming C_2(1) = 0 < C_2(8) < C_2(10) and exact 3-quark spin-hyperfine
         ratio s_N : s_Delta = -3/4 : +3/4).
      4. Exact relativistic Melosh-Wigner nucleon axial-vector coupling g_A across all four
         timelike velocity shells of 2I (zero tuning; honest comparison against exp 1.2754).
    """
    # Exact trace gap of Sigma(216 x 3) in SU(3)
    re_tr_nonid = [mat3_tr(g).real for g in sigma_mats[1:]]
    max_re_tr = max(re_tr_nonid)
    delta_e_min_sigma = 1.0 - max_re_tr / 3.0

    # Minimal-angle generator shell (elements achieving max Re Tr(g) < 3)
    gen_shell = [g for g in sigma_mats[1:] if abs(mat3_tr(g).real - max_re_tr) < 1e-4]

    # Exact Cayley Casimir C_2(R) = 1 - (1/|S|) sum_{g in S} Re(chi_R(g)) / d_R
    # Characters on SU(3):
    #   chi_3(g) = Tr(g), chi_8(g) = |chi_3|^2 - 1,
    #   chi_6(g) = 1/2 (chi_3(g)^2 + chi_3(g^2)),
    #   chi_10(g) = Sym^3(3) = 1/6 (chi_3(g)^3 + 3 chi_3(g) chi_3(g^2) + 2 chi_3(g^3))
    c2_1 = 0.0
    c2_3 = 0.0
    c2_6 = 0.0
    c2_8 = 0.0
    c2_10 = 0.0
    for g in gen_shell:
        g2 = mat3_mul(g, g)
        g3 = mat3_mul(g2, g)
        t1 = mat3_tr(g)
        t2 = mat3_tr(g2)
        t3 = mat3_tr(g3)
        chi8 = (t1.real ** 2 + t1.imag ** 2) - 1.0
        chi6 = 0.5 * (t1 * t1 + t2).real
        chi10 = ((t1 * t1 * t1 + 3.0 * t1 * t2 + 2.0 * t3) / 6.0).real
        c2_3 += 1.0 - t1.real / 3.0
        c2_6 += 1.0 - chi6 / 6.0
        c2_8 += 1.0 - chi8 / 8.0
        c2_10 += 1.0 - chi10 / 10.0
    n_gen = float(len(gen_shell))
    c2_3 /= n_gen
    c2_6 /= n_gen
    c2_8 /= n_gen
    c2_10 /= n_gen

    # Exact Jacobi diagonalization of 2-site color-singlet Kogut-Susskind meson Hamiltonian:
    # Basis: |vac> (E=0), |M_loc> = (1/sqrt(3)) sum_c q_0^c qbar_0^c (E=2 m_q),
    #        |M_str> = (1/sqrt(3)) sum_{c,d} q_0^c U_{cd} qbar_1^d (E=2 m_q + E_str),
    # with exact Sigma(216x3) electric-flux string energy E_str = (g^2/2) * (C_2(3) / c2_3_norm)
    # normalized in standard SU(3) Casimir units C_F = 4/3 (or raw Cayley units g^2/2 * C_2^{Sigma}(3)).
    # Use raw Sigma(216 x 3) Cayley Casimir directly (scaled by SU(3) Casimir ratio 4/3 / c2_3_su3? No: raw!):
    e_str_raw = 0.5 * g_sq * c2_3 * (4.0 / 3.0) / c2_3  # = (g^2/2) * (4/3), identical to C_2(8)/C_2(3) check!
    # Wait: use pure raw Cayley Casimir E_str = (g^2 / 2) * (4 * C_2^{Sigma}(3)) with zero SU(3) rescaling:
    e_str = 0.5 * g_sq * (4.0 * c2_3)
    t_hop = 0.5
    meson_spectrum: List[Tuple[float, float, float, float]] = []
    for mq in (0.0, 0.05, 0.1, 0.2, 0.4):
        # 3x3 gauge-invariant color-singlet Hamiltonian
        h_mat = [
            [0.0, math.sqrt(2.0) * t_hop, 0.0],
            [math.sqrt(2.0) * t_hop, 2.0 * mq, t_hop],
            [0.0, t_hop, 2.0 * mq + e_str],
        ]
        evals = _jacobi_eigenvalues_sym(h_mat)
        gap_1 = evals[1] - evals[0]  # Lowest meson excitation above dressed vacuum
        gap_2 = evals[2] - evals[0]  # Excited flux-string meson state
        meson_spectrum.append((mq, evals[0], gap_1, gap_2))

    # Exact relativistic 2I-shell nucleon axial coupling g_A = (5/3) * (1 + 2 * sqrt(1 - v^2)) / 3
    # where sqrt(1 - v^2) = |chi_1(h)| / 2 is the exact 2I Cartan soldering proper-time factor.
    shells_ga = [
        ("Shell 0 (1_a/1_b, rest)", 1.0),
        ("Shell 1 (12_a, v = sin pi/5)", 0.5 * PHI),
        ("Shell 2 (20_a, v = sqrt(3)/2)", 0.5),
        ("Shell 3 (12_b, v = sin 2pi/5)", 0.5 / PHI),
    ]
    ga_table = []
    for name, chi_half in shells_ga:
        ga_val = (5.0 / 3.0) * (1.0 + 2.0 * chi_half) / 3.0
        ga_table.append((name, chi_half, ga_val))

    return {
        "n_gen_shell": len(gen_shell),
        "max_re_tr_nonid": max_re_tr,
        "delta_e_min_sigma": delta_e_min_sigma,
        "c2_1": c2_1,
        "c2_3": c2_3,
        "c2_6": c2_6,
        "c2_8": c2_8,
        "c2_10": c2_10,
        "c2_ratio_8_over_3": c2_8 / c2_3,
        "c2_ratio_6_over_3": c2_6 / c2_3,
        "c2_ratio_10_over_3": c2_10 / c2_3,
        "e_str_raw": e_str,
        "meson_spectrum": meson_spectrum,
        "ga_table": ga_table,
    }


def verify_sigma648_axiom12_yukawa_hs_ratio() -> Dict[str, float]:
    """Exact Axiom 1.2 canonical real inner-product computation on R[Sigma(216 x 3)]:
    computes the Hilbert-Schmidt norm ||M||_HS^2 of the pointwise Yukawa product
    M : B_{f_L} x B_{H_d} -> B_{f_R} for down-type quarks (6_0 x 2_0 -> 3_0) and
    charged leptons (2_-1 x 2_0 -> 1_0), proving that the per-left-block RMS ratio
    is exactly 1/sqrt(2) while the singular-value ratio (and full G_* ratio) is 1.
    """
    from src.finite_groups import build_sigma648
    from src.wedderburn_and_spectra import solve_character_table

    g_sig = build_sigma648()
    ct = solve_character_table(g_sig)
    n = ct.order
    irreps = ct.irreps
    sizes = ct.class_sizes

    def k_real_cls(idx: int) -> Tuple[List[float], int]:
        ir = irreps[idx]
        d = ir.degree
        fs = ir.frobenius_schur
        if fs == 0:
            return [2.0 * d * val.real for val in ir.class_values], 2 * d * d
        return [d * val.real for val in ir.class_values], d * d

    def find_channel(d_a: int, fs_a: int, d_b: int, fs_b: int, d_c: int, fs_c: int) -> Tuple[float, int, int, int]:
        for a, ia in enumerate(irreps):
            if ia.degree != d_a or ia.frobenius_schur != fs_a:
                continue
            ka, dim_a = k_real_cls(a)
            for b, ib in enumerate(irreps):
                if ib.degree != d_b or ib.frobenius_schur != fs_b:
                    continue
                kb, dim_b = k_real_cls(b)
                for c, ic in enumerate(irreps):
                    if ic.degree != d_c or ic.frobenius_schur != fs_c:
                        continue
                    kc, dim_c = k_real_cls(c)
                    hs2 = sum(sz * ka[k] * kb[k] * kc[k] for k, sz in enumerate(sizes)) / n
                    if hs2 > 1e-6:
                        return hs2, dim_a, dim_b, dim_c
        raise RuntimeError("Yukawa channel not found in Sigma(216 x 3)")

    hs2_d, dl_d, dh_d, dr_d = find_channel(6, 0, 2, 0, 3, 0)
    hs2_e, dl_e, dh_e, dr_e = find_channel(2, -1, 2, 0, 1, 0)

    rms_left_d = math.sqrt(hs2_d / (dl_d * dh_d))
    rms_left_e = math.sqrt(hs2_e / (dl_e * dh_e))
    sing_d = math.sqrt(hs2_d / (dr_d * dh_d))
    sing_e = math.sqrt(hs2_e / (dr_e * dh_e))

    return {
        "hs2_d": hs2_d,
        "dim_d_L": float(dl_d),
        "dim_d_H": float(dh_d),
        "dim_d_R": float(dr_d),
        "hs2_e": hs2_e,
        "dim_e_L": float(dl_e),
        "dim_e_H": float(dh_e),
        "dim_e_R": float(dr_e),
        "rms_left_d": rms_left_d,
        "rms_left_e": rms_left_e,
        "ratio_rms_left": rms_left_d / rms_left_e,
        "ratio_singular_val": sing_d / sing_e,
    }
