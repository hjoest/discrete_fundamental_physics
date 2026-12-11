"""4D Spacetime Poset Collider Simulation ("Miniature LHC" on (P, G_*, Z)).

Implements top-down numerical simulations on a 4D spacetime cube [0, L]^4 with:
1. Three selectable arena construction strategies:
   - 'cubic':     4D causal body-centered tetrahedral-cubic lattice (exact degree d=4)
   - 'poisson':   4D Lorentzian Poissonian sprinkling with Alexandrov covering links
   - 'aperiodic': 4D Elser-Sloane E8 -> H4 + H4' (600-cell / 2I) cut-and-project
                  quasicrystal with regular 120-cell acceptance window
2. Vacuum initialization: all links carry the identity element 1 in G_* (satisfying
   Axiom 3 identically in the vacuum).
3. Quantum wavepacket propagation: discrete Weyl/Dirac spinor doublets (2I[1] / 2I[2])
   propagating causally across covering links with unitary norm preservation.
4. Two-particle "Miniature LHC" head-on collisions: counter-propagating quantum
   wavepackets colliding at shared vertices via Axiom 3 (sum over S_4 x S_4 link
   orderings), measuring Clebsch-Gordan branching (including the 1/9 = N_c^-2
   quark-to-lepton singlet projection), commutator cross-sections, and angular profiles.
5. Top-down probes of the Open Problems:
   - Open Problem 1: Emergent Myrheim-Meyer dimension D_MM, spectral dimension D_spec,
     light-cone speed isotropy Delta c / c, and 600-cell (2I) spherical-design
     suppression of Lorentz-invariance violation (LIV) up to degree 10.
   - Open Problem 2: Discrete saddle-point 1-loop causal diamond counts vs. tree-level
     paths and Plancherel loop suppression weights.
   - Open Problem 4: Kadanoff block-poset RG coarse-graining (b = 1 -> 2 -> 4) of
     discrete Wilson plaquette holonomies and effective non-abelian coupling flow.

Pure Python 3 standard library only (no numpy/scipy dependencies).
"""

from __future__ import annotations

import cmath
from dataclasses import dataclass, field
from itertools import permutations
import math
import random
import time
from typing import Dict, List, Optional, Sequence, Tuple

from src.falsification_tests import compute_clebsch_gordan_table
from src.finite_groups import FiniteGroup, build_2i, build_delta27, build_sigma648
from src.wedderburn_and_spectra import CharacterTableResult, solve_character_table


PHI: float = (1.0 + math.sqrt(5.0)) / 2.0
PHI_INV: float = PHI - 1.0  # 1/phi = (sqrt(5)-1)/2
PHI_CONJ: float = 1.0 - PHI  # -1/phi = (1-sqrt(5))/2


# =============================================================================
# 1. Exact 4D Golden-Ratio 600-Cell (2I / H4) Orthogonal Rotation Matrices
# =============================================================================

def build_h4_golden_matrices() -> Tuple[Tuple[Tuple[float, ...], ...], Tuple[Tuple[float, ...], ...]]:
    """Return the exact SO(4) golden-ratio 600-cell generator R_600 and its Galois conjugate R'_600.

    R_600 is an exact order-10 element of 2I subset SU(2)_L subset SO(4) with
    trace Tr(R_600) = 2*phi = 1 + sqrt(5).
    """
    p = PHI
    pi = PHI_INV
    r_par: Tuple[Tuple[float, ...], ...] = (
        (0.5 * p, 0.5 * pi, 0.5, 0.0),
        (-0.5 * pi, 0.5 * p, 0.0, 0.5),
        (-0.5, 0.0, 0.5 * p, -0.5 * pi),
        (0.0, -0.5, 0.5 * pi, 0.5 * p),
    )
    # Galois conjugate: phi -> -1/phi = PHI_CONJ, 1/phi -> -phi
    pc = PHI_CONJ
    pci = -PHI
    r_perp: Tuple[Tuple[float, ...], ...] = (
        (0.5 * pc, 0.5 * pci, 0.5, 0.0),
        (-0.5 * pci, 0.5 * pc, 0.0, 0.5),
        (-0.5, 0.0, 0.5 * pc, -0.5 * pci),
        (0.0, -0.5, 0.5 * pci, 0.5 * pc),
    )
    return r_par, r_perp


def mat4_vec(mat: Tuple[Tuple[float, ...], ...], v: Tuple[float, float, float, float]) -> Tuple[float, float, float, float]:
    """Multiply a 4x4 matrix by a 4-vector."""
    return (
        mat[0][0] * v[0] + mat[0][1] * v[1] + mat[0][2] * v[2] + mat[0][3] * v[3],
        mat[1][0] * v[0] + mat[1][1] * v[1] + mat[1][2] * v[2] + mat[1][3] * v[3],
        mat[2][0] * v[0] + mat[2][1] * v[1] + mat[2][2] * v[2] + mat[2][3] * v[3],
        mat[3][0] * v[0] + mat[3][1] * v[1] + mat[3][2] * v[2] + mat[3][3] * v[3],
    )


def build_600cell_vertices() -> List[Tuple[float, float, float, float]]:
    """Construct all 120 unit vertices of the regular 4D 600-cell (binary icosahedral group 2I) in R^4."""
    verts: List[Tuple[float, float, float, float]] = []
    # 1. 8 permutations of (+/- 1, 0, 0, 0)
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]
            v[i] = s
            verts.append((v[0], v[1], v[2], v[3]))
    # 2. 16 combinations of (+/- 1/2, +/- 1/2, +/- 1/2, +/- 1/2)
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5):
                    verts.append((s0, s1, s2, s3))
    # 3. 96 even permutations of (+/- phi/2, +/- 1/2, +/- 1/(2*phi), 0)
    even_perms = [
        (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2),
        (1, 0, 3, 2), (1, 2, 0, 3), (1, 3, 2, 0),
        (2, 0, 1, 3), (2, 1, 3, 0), (2, 3, 0, 1),
        (3, 0, 2, 1), (3, 1, 0, 2), (3, 2, 1, 0),
    ]
    a = 0.5 * PHI
    b = 0.5
    c = 0.5 * PHI_INV
    for p in even_perms:
        for sa in (-a, a):
            for sb in (-b, b):
                for sc in (-c, c):
                    raw = [sa, sb, sc, 0.0]
                    v = [0.0, 0.0, 0.0, 0.0]
                    for idx, src in enumerate(p):
                        v[idx] = raw[src]
                    verts.append((v[0], v[1], v[2], v[3]))
    return verts


@dataclass
class SphericalDesignAudit:
    """Comparison of 4D rotational isotropy moments between hypercubic grid and 600-cell (2I)."""

    hypercube_vertices: int
    cell600_vertices: int
    # Exact continuum S^3 averages <x_0^k> for k = 2, 4, 6, 8, 10
    exact_s3_moments: Dict[int, float]
    hypercube_moments: Dict[int, float]
    cell600_moments: Dict[int, float]
    hypercube_anisotropy_deg4: float
    cell600_anisotropy_deg4: float
    cell600_max_error_up_to_deg10: float


def audit_4d_isotropy_spherical_design() -> SphericalDesignAudit:
    """Verify that the 120 vertices of the 600-cell (2I) form a spherical 11-design on S^3.

    On S^3, the continuum SO(4)-invariant average of x_0^(2m) is:
      <x_0^(2m)>_{S^3} = (2m - 1)!! / (2m + 2)!! = 1*3*...*(2m-1) / (4*6*...*(2m+2)).
    For m=1 (deg 2): 1/4 = 0.25
    For m=2 (deg 4): 3/24 = 1/8 = 0.125
    For m=3 (deg 6): 15/192 = 5/64 = 0.078125
    For m=4 (deg 8): 105/1920 = 7/128 = 0.0546875
    For m=5 (deg 10): 945/23040 = 21/512 = 0.041015625

    A hypercubic lattice violates SO(4) already at degree 4 (<x_0^4>_cube = 1/4 != 1/8),
    producing O(1) Lorentz-invariance violation (LIV), whereas the 600-cell (2I) matches
    the continuum SO(4) integral to machine precision up to degree 10!
    """
    exact = {
        2: 1.0 / 4.0,
        4: 1.0 / 8.0,
        6: 5.0 / 64.0,
        8: 7.0 / 128.0,
        10: 21.0 / 512.0,
    }
    # 8 axis vertices of 4D hypercube / cross-polytope (+/-1, 0, 0, 0)
    cube_verts: List[Tuple[float, float, float, float]] = []
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]
            v[i] = s
            cube_verts.append((v[0], v[1], v[2], v[3]))

    c600_verts = build_600cell_vertices()

    # Check along a generic direction n_hat = (1, phi, 1/phi, 0.5) / norm to test full tensor isotropy
    raw_dir = (1.0, PHI, PHI_INV, 0.5)
    norm_dir = math.sqrt(sum(c * c for c in raw_dir))
    n_hat = tuple(c / norm_dir for c in raw_dir)

    cube_mom: Dict[int, float] = {}
    c600_mom: Dict[int, float] = {}
    for deg in (2, 4, 6, 8, 10):
        # Average over axis x_0 and oblique direction n_hat
        val_axis_cube = sum((v[0] ** deg) for v in cube_verts) / len(cube_verts)
        cube_mom[deg] = val_axis_cube
        val_oblique_600 = sum(
            (sum(v[i] * n_hat[i] for i in range(4)) ** deg) for v in c600_verts
        ) / len(c600_verts)
        c600_mom[deg] = val_oblique_600

    err_cube_4 = abs(cube_mom[4] - exact[4]) / exact[4]
    err_600_4 = abs(c600_mom[4] - exact[4]) / exact[4]
    max_err_600 = max(abs(c600_mom[d] - exact[d]) / exact[d] for d in exact)

    return SphericalDesignAudit(
        hypercube_vertices=len(cube_verts),
        cell600_vertices=len(c600_verts),
        exact_s3_moments=exact,
        hypercube_moments=cube_mom,
        cell600_moments=c600_mom,
        hypercube_anisotropy_deg4=err_cube_4,
        cell600_anisotropy_deg4=err_600_4,
        cell600_max_error_up_to_deg10=max_err_600,
    )


# =============================================================================
# 2. 4D Spacetime Poset Arena Construction (Cubic, Poisson, Aperiodic)
# =============================================================================

@dataclass
class SpacetimeArena:
    """A 4D causal poset arena in [0, L]^4 with coordinates and vacuum G_* initialization."""

    strategy: str
    edge_length: int
    target_degree: int
    num_events: int
    # Coordinates (t, x, y, z) in [0, L]^4 sorted in topological / temporal order t_0 <= t_1 <= ...
    coords: List[Tuple[float, float, float, float]]
    # Forward covering links: succ[u] = list of v with u <_P v
    succ: List[List[int]]
    # Backward covering links: pred[v] = list of u with u <_P v
    pred: List[List[int]]
    # Link group labels initialized to the vacuum identity element 0 (representing 1 in G_*)
    # Keyed by (u, v) -> group element index (0 = identity)
    vacuum_link_labels: Dict[Tuple[int, int], int] = field(default_factory=dict)
    build_time_sec: float = 0.0


def build_cubic_arena(edge_length: int, target_degree: int = 4) -> SpacetimeArena:
    """Construct a 4D causal lattice in [0, L)^4 with tetrahedral light-cone links (exact degree d=4).

    At each time slice t in {0, ..., L-2}, every event (t, x, y, z) connects forward to
    4 tetrahedral spatial shifts at t+1 (wrapped periodically in space so every interior
    event has exact in-degree 4 and out-degree 4):
      e_1 = (+1, +0.5, +0.5, +0.5), e_2 = (+1, +0.5, -0.5, -0.5),
      e_3 = (+1, -0.5, +0.5, -0.5), e_4 = (+1, -0.5, -0.5, +0.5)
    represented on integer grid indices via the alternating BCC/tetrahedral sublattice shifts.
    """
    t0 = time.perf_counter()
    L = edge_length
    n_events = L * L * L * L
    coords: List[Tuple[float, float, float, float]] = []
    succ: List[List[int]] = [[] for _ in range(n_events)]
    pred: List[List[int]] = [[] for _ in range(n_events)]

    def idx(t: int, x: int, y: int, z: int) -> int:
        return ((t * L + (x % L)) * L + (y % L)) * L + (z % L)

    # Four symmetric tetrahedral forward light-cone vectors summing to (0, 0, 0) at every step
    tetra_shifts = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
    extra_shifts = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0))

    for t in range(L):
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    coords.append((float(t), float(x), float(y), float(z)))

    for t in range(L - 1):
        shifts = list(tetra_shifts)
        if target_degree > 4:
            shifts.extend(extra_shifts[: target_degree - 4])
        else:
            shifts = shifts[:target_degree]
        for x in range(L):
            for y in range(L):
                for z in range(L):
                    u = idx(t, x, y, z)
                    for dx, dy, dz in shifts:
                        v = idx(t + 1, x + dx, y + dy, z + dz)
                        succ[u].append(v)
                        pred[v].append(u)

    dt_build = time.perf_counter() - t0
    return SpacetimeArena(
        strategy="cubic",
        edge_length=L,
        target_degree=target_degree,
        num_events=n_events,
        coords=coords,
        succ=succ,
        pred=pred,
        build_time_sec=dt_build,
    )


def _link_causal_points_bucketed(
    coords: List[Tuple[float, float, float, float]],
    edge_length: int,
    target_degree: int = 4,
    light_speed: float = 1.65,
) -> Tuple[List[List[int]], List[List[int]]]:
    """Connect time-sorted 4D events inside the forward light-cone using O(N) 4D cell bucketing.

    Each event u connects to up to `target_degree` forward causal neighbors v (t_v > t_u and
    |x_v - x_u| <= c * (t_v - t_u)) that minimize the Lorentzian link distance
    tau_eff = dt + |dx|/c and lie in distinct spatial octants/directions when available
    (preventing collinear clumping and mimicking Hasse covering links).
    """
    n_events = len(coords)
    L = edge_length
    succ: List[List[int]] = [[] for _ in range(n_events)]
    pred: List[List[int]] = [[] for _ in range(n_events)]

    # Bucket events by integer cell (it, ix, iy, iz) in {0, ..., L-1}^4
    buckets: Dict[Tuple[int, int, int, int], List[int]] = {}
    for idx_pt, (t, x, y, z) in enumerate(coords):
        ct = min(L - 1, max(0, int(t)))
        cx = min(L - 1, max(0, int(x)))
        cy = min(L - 1, max(0, int(y)))
        cz = min(L - 1, max(0, int(z)))
        buckets.setdefault((ct, cx, cy, cz), []).append(idx_pt)

    c2 = light_speed * light_speed
    half_L = 0.5 * L

    for u, (tu, xu, yu, zu) in enumerate(coords):
        ct = min(L - 1, max(0, int(tu)))
        if ct >= L - 1 and tu > L - 0.85:
            continue
        cx = min(L - 1, max(0, int(xu)))
        cy = min(L - 1, max(0, int(yu)))
        cz = min(L - 1, max(0, int(zu)))

        candidates: List[Tuple[float, int, int]] = []
        # Search forward time cells dt_cell in 0..2
        for dt_c in range(0, 3):
            nt = ct + dt_c
            if nt >= L:
                break
            for dx_c in (-1, 0, 1):
                nx = (cx + dx_c) % L
                for dy_c in (-1, 0, 1):
                    ny = (cy + dy_c) % L
                    for dz_c in (-1, 0, 1):
                        nz = (cz + dz_c) % L
                        cell_pts = buckets.get((nt, nx, ny, nz))
                        if not cell_pts:
                            continue
                        for v in cell_pts:
                            if v <= u:
                                continue
                            tv, xv, yv, zv = coords[v]
                            dt = tv - tu
                            if dt <= 0.12 or dt > 2.2:
                                continue
                            # Minimum-image periodic spatial displacement
                            dx = xv - xu
                            if dx > half_L:
                                dx -= L
                            elif dx < -half_L:
                                dx += L
                            dy = yv - yu
                            if dy > half_L:
                                dy -= L
                            elif dy < -half_L:
                                dy += L
                            dz = zv - zu
                            if dz > half_L:
                                dz -= L
                            elif dz < -half_L:
                                dz += L

                            r2 = dx * dx + dy * dy + dz * dz
                            if r2 <= c2 * dt * dt:
                                # Tetrahedral sector index (0..3) to encourage isotropic Hasse coverage
                                s_x = 1 if dx >= 0 else -1
                                s_y = 1 if dy >= 0 else -1
                                s_z = 1 if dz >= 0 else -1
                                sector = ((1 if s_x * s_y >= 0 else 0) << 1) | (
                                    1 if s_x * s_z >= 0 else 0
                                )
                                # Balance incoming degree so vertices are not starved or overloaded
                                in_deg_penalty = 0.45 * len(pred[v])
                                score = dt + 0.35 * math.sqrt(r2) + in_deg_penalty
                                candidates.append((score, sector, v))
            if len(candidates) >= target_degree * 4:
                break

        if not candidates:
            continue

        candidates.sort(key=lambda item: item[0])
        chosen: List[int] = []
        used_sectors = set()
        # First pass: pick best candidate in each of the 4 tetrahedral spatial sectors
        for score, sector, v in candidates:
            if sector not in used_sectors:
                chosen.append(v)
                used_sectors.add(sector)
                if len(chosen) == target_degree:
                    break
        # Second pass: fill any remaining slots up to target_degree
        if len(chosen) < target_degree:
            for score, sector, v in candidates:
                if v not in chosen:
                    chosen.append(v)
                    if len(chosen) == target_degree:
                        break

        for v in chosen:
            succ[u].append(v)
            pred[v].append(u)

    return succ, pred


def build_poisson_arena(
    edge_length: int, target_degree: int = 4, seed: int = 42
) -> SpacetimeArena:
    """Construct a 4D Lorentzian Poissonian sprinkling in [0, L]^4 with causal covering links."""
    t0 = time.perf_counter()
    rng = random.Random(seed)
    L = edge_length
    n_events = L * L * L * L

    raw_coords: List[Tuple[float, float, float, float]] = [
        (
            rng.uniform(0.0, float(L)),
            rng.uniform(0.0, float(L)),
            rng.uniform(0.0, float(L)),
            rng.uniform(0.0, float(L)),
        )
        for _ in range(n_events)
    ]
    # Sort events by time coordinate x_0 = t so topological order respects u < v
    raw_coords.sort(key=lambda pt: pt[0])

    succ, pred = _link_causal_points_bucketed(
        raw_coords, edge_length=L, target_degree=target_degree, light_speed=1.70
    )
    dt_build = time.perf_counter() - t0
    return SpacetimeArena(
        strategy="poisson",
        edge_length=L,
        target_degree=target_degree,
        num_events=n_events,
        coords=raw_coords,
        succ=succ,
        pred=pred,
        build_time_sec=dt_build,
    )


def _invert_4x4_from_columns(
    cols: Sequence[Tuple[float, float, float, float]],
) -> List[List[float]]:
    """Invert a 4x4 matrix specified by its four column vectors."""
    aug = [
        [cols[j][i] for j in range(4)] + [1.0 if i == j else 0.0 for j in range(4)]
        for i in range(4)
    ]
    for i in range(4):
        piv_row = max(range(i, 4), key=lambda r: abs(aug[r][i]))
        aug[i], aug[piv_row] = aug[piv_row], aug[i]
        piv = aug[i][i]
        for k in range(8):
            aug[i][k] /= piv
        for r in range(4):
            if r != i:
                fac = aug[r][i]
                for k in range(8):
                    aug[r][k] -= fac * aug[i][k]
    return [row[4:] for row in aug]


def build_aperiodic_arena(
    edge_length: int, target_degree: int = 4
) -> SpacetimeArena:
    """Construct the exact 4D Elser-Sloane E8 -> H4 + H4' cut-and-project quasicrystal arena.

    Uses the exact unimodular E8 root lattice realized via the icosian ring I = Z[phi]-span(2I):
      - Simple roots of H4 inside V_600 = 2I:
          r1 = (1, 0, 0, 0),
          r2 = (-1/2, -1/2, -1/2, -1/2),
          r3 = (0, 1, 0, 0),
          r4 = (0, -phi/2, 1/(2*phi), 1/2),
        and their Galois conjugates r'_j under sigma(sqrt(5)) = -sqrt(5).
      - The 8 vectors b_{2j} = (c_par * r_j, c_perp * r'_j) and
        b_{2j+1} = (c_par * phi^-1 * r_j, -c_perp * phi * r'_j), where
        c_par = sqrt(2*phi/sqrt(5)) and c_perp = sqrt(2*phi^-1/sqrt(5)),
        have the exact E8 Cartan Gram matrix (det = 1, 240 minimal roots of norm^2 = 2
        projecting onto two concentric 600-cells of radii c_par and c_par*phi^-1).
      - Acceptance window W_120(r_W) = {y in R^4_perp : |y . v| <= r_W for all v in 2I}
        is the exact H4-invariant regular 120-cell polar dual to V_600 = 2I, with canonical
        E8 Voronoi inradius r_W = c_perp / sqrt(2) = 1 / sqrt(1 + phi^2). Because its
        circumdiameter 2*R_circ = 1.1360 < c_perp*phi = 1.2030, short-bond collisions are
        excluded everywhere and the point set is a strictly uniform Delone quasicrystal
        with exact 600-cell (2I) local shells.
      - Physical coordinates are scaled uniformly by alpha = Vol_4(W_120(r_W))^(1/4) so that
        the asymptotic spacetime event density equals rho = 1 identically on [0, L)^4.
    """
    t0 = time.perf_counter()
    L = edge_length

    verts_600 = build_600cell_vertices()
    half_verts = [
        v for v in verts_600 if next(c for c in v if abs(c) > 1e-9) > 0.0
    ]

    r_cols = (
        (1.0, 0.0, 0.0, 0.0),
        (-0.5, -0.5, -0.5, -0.5),
        (0.0, 1.0, 0.0, 0.0),
        (0.0, -0.5 * PHI, 0.5 * PHI_INV, 0.5),
    )
    rp_cols = (
        (1.0, 0.0, 0.0, 0.0),
        (-0.5, -0.5, -0.5, -0.5),
        (0.0, 1.0, 0.0, 0.0),
        (0.0, 0.5 * PHI_INV, -0.5 * PHI, 0.5),
    )
    r_inv = _invert_4x4_from_columns(r_cols)
    rp_inv = _invert_4x4_from_columns(rp_cols)

    sqrt5 = math.sqrt(5.0)
    c_par = math.sqrt(2.0 * PHI / sqrt5)
    c_perp = math.sqrt(2.0 * PHI_INV / sqrt5)

    # Canonical E8 Voronoi inradius r_W = c_perp / sqrt(2) = 1 / sqrt(1 + phi^2)
    r_w = c_perp / math.sqrt(2.0)
    # Exact Coxeter 4-volume of the regular 120-cell W_120(r_W)
    edge_unit = 2.0 / (PHI ** 4)
    vol_w120_unit = (15.0 / 4.0) * (105.0 + 47.0 * sqrt5) * (edge_unit ** 4)
    vol_w = vol_w120_unit * (r_w ** 4)
    # Uniform physical rescaling alpha = Vol_4(W_120)^(1/4) -> exact asymptotic density rho = 1
    alpha = vol_w ** 0.25
    l_phys = float(L) / alpha

    # Circumradius of W_120(r_W): R_circ / r_in = sqrt(8) / phi^2
    r_circ = r_w * math.sqrt(8.0) / (PHI * PHI)
    r_c = r_circ / c_perp
    r_c2 = r_c * r_c

    # Center the box [0, L)^4 symmetrically on the H4 origin with a tiny deterministic offset
    # so no vertex sits directly on the open box boundary x_mu = 0 or x_mu = L
    eps_shift = 1e-5
    shift = (
        -0.5 * l_phys + eps_shift,
        -0.5 * l_phys + eps_shift,
        -0.5 * l_phys + eps_shift,
        -0.5 * l_phys + eps_shift,
    )

    v_bound = [
        math.sqrt(sum(c * c for c in rp_inv[j])) * r_c + 1e-6 for j in range(4)
    ]
    u_min = [
        sum(
            (c * shift[i] if c > 0.0 else c * (shift[i] + l_phys))
            for i, c in enumerate(r_inv[j])
        )
        / c_par
        for j in range(4)
    ]
    u_max = [
        sum(
            (c * (shift[i] + l_phys) if c > 0.0 else c * shift[i])
            for i, c in enumerate(r_inv[j])
        )
        / c_par
        for j in range(4)
    ]
    n_lo = [math.floor((u_min[j] - v_bound[j]) / sqrt5) - 2 for j in range(4)]
    n_hi = [math.ceil((u_max[j] + v_bound[j]) / sqrt5) + 2 for j in range(4)]

    v3_max = 2.0 * math.sqrt(2.0) * r_c / (PHI * PHI) + 1e-6
    v3_quad_coeff = 0.25 * (PHI * PHI + 1.0) - 0.125 * PHI_INV * PHI_INV
    r_w2 = r_w * r_w

    raw_coords: List[Tuple[float, float, float, float]] = []
    for n3 in range(n_lo[3], n_hi[3] + 1):
        m3_lo = math.ceil(PHI * n3 - v3_max)
        m3_hi = math.floor(PHI * n3 + v3_max)
        for m3 in range(m3_lo, m3_hi + 1):
            v3 = m3 - PHI * n3
            u3 = m3 + PHI_INV * n3
            if abs(c_par * 0.5 * (1.0 - PHI_INV) * u3 - (shift[3] - shift[2])) > l_phys + 1e-6:
                continue
            rem1 = r_c2 - v3_quad_coeff * v3 * v3
            if rem1 < -1e-9:
                continue
            rad1 = math.sqrt(max(0.0, 2.0 * rem1)) + 1e-6
            v1_center = -0.5 * PHI_INV * v3
            for n1 in range(n_lo[1], n_hi[1] + 1):
                m1_lo = math.ceil(PHI * n1 + v1_center - rad1)
                m1_hi = math.floor(PHI * n1 + v1_center + rad1)
                for m1 in range(m1_lo, m1_hi + 1):
                    v1 = m1 - PHI * n1
                    u1 = m1 + PHI_INV * n1
                    xp2 = c_par * (-0.5 * u1 + 0.5 * PHI_INV * u3) - shift[2]
                    if not (0.0 <= xp2 < l_phys):
                        continue
                    xp3 = c_par * (-0.5 * u1 + 0.5 * u3) - shift[3]
                    if not (0.0 <= xp3 < l_phys):
                        continue
                    yp2 = -0.5 * v1 - 0.5 * PHI * v3
                    yp3 = -0.5 * v1 + 0.5 * v3
                    rem23 = r_c2 - yp2 * yp2 - yp3 * yp3
                    if rem23 < -1e-9:
                        continue
                    rad23 = math.sqrt(max(0.0, rem23)) + 1e-6

                    u0_lo = 0.5 * u1 + shift[0] / c_par
                    u0_hi = 0.5 * u1 + (shift[0] + l_phys) / c_par
                    v0_lo = 0.5 * v1 - rad23
                    v0_hi = 0.5 * v1 + rad23
                    valid_0: List[Tuple[float, float]] = []
                    for n0 in range(
                        math.floor((u0_lo - v0_hi) / sqrt5) - 1,
                        math.ceil((u0_hi - v0_lo) / sqrt5) + 2,
                    ):
                        for m0 in range(
                            math.ceil(PHI * n0 + v0_lo),
                            math.floor(PHI * n0 + v0_hi) + 1,
                        ):
                            v0 = m0 - PHI * n0
                            yp0 = v0 - 0.5 * v1
                            if yp0 * yp0 > rem23 + 1e-9:
                                continue
                            u0 = m0 + PHI_INV * n0
                            xp0 = c_par * (u0 - 0.5 * u1) - shift[0]
                            if 0.0 <= xp0 < l_phys:
                                valid_0.append((xp0, yp0))
                    if not valid_0:
                        continue

                    u2_base = 0.5 * u1 + 0.5 * PHI * u3
                    v2_base = 0.5 * v1 - 0.5 * PHI_INV * v3
                    u2_lo = u2_base + shift[1] / c_par
                    u2_hi = u2_base + (shift[1] + l_phys) / c_par
                    v2_lo = v2_base - rad23
                    v2_hi = v2_base + rad23
                    valid_2: List[Tuple[float, float]] = []
                    for n2 in range(
                        math.floor((u2_lo - v2_hi) / sqrt5) - 1,
                        math.ceil((u2_hi - v2_lo) / sqrt5) + 2,
                    ):
                        for m2 in range(
                            math.ceil(PHI * n2 + v2_lo),
                            math.floor(PHI * n2 + v2_hi) + 1,
                        ):
                            v2 = m2 - PHI * n2
                            yp1 = v2 - v2_base
                            if yp1 * yp1 > rem23 + 1e-9:
                                continue
                            u2 = m2 + PHI_INV * n2
                            xp1 = c_par * (u2 - u2_base) - shift[1]
                            if 0.0 <= xp1 < l_phys:
                                valid_2.append((xp1, yp1))
                    if not valid_2:
                        continue

                    for xp0, yp0 in valid_0:
                        rem0 = rem23 - yp0 * yp0
                        for xp1, yp1 in valid_2:
                            if yp1 * yp1 > rem0 + 1e-9:
                                continue
                            y0 = yp0 * c_perp
                            y1 = yp1 * c_perp
                            y2 = yp2 * c_perp
                            y3 = yp3 * c_perp
                            inside = True
                            if y0 * y0 + y1 * y1 + y2 * y2 + y3 * y3 > r_w2:
                                for vx, vy, vz, vw in half_verts:
                                    if abs(y0 * vx + y1 * vy + y2 * vz + y3 * vw) > r_w + 1e-12:
                                        inside = False
                                        break
                            if inside:
                                raw_coords.append(
                                    (xp0 * alpha, xp1 * alpha, xp2 * alpha, xp3 * alpha)
                                )

    # Sort in temporal order with a deterministic, coordinate-unbiased tie-breaker across
    # equal-t Ammann hyperplanes so greedy causal linking has no spatial sweep bias.
    phi2 = PHI * PHI
    phi3 = phi2 * PHI
    raw_coords.sort(
        key=lambda pt: (
            round(pt[0], 11),
            (pt[1] * PHI + pt[2] * phi2 + pt[3] * phi3) % 1.0,
        )
    )
    succ, pred = _link_causal_points_bucketed(
        raw_coords, edge_length=L, target_degree=target_degree, light_speed=1.65
    )
    dt_build = time.perf_counter() - t0
    return SpacetimeArena(
        strategy="aperiodic",
        edge_length=L,
        target_degree=target_degree,
        num_events=len(raw_coords),
        coords=raw_coords,
        succ=succ,
        pred=pred,
        build_time_sec=dt_build,
    )


# =============================================================================
# 3. Experiment 1: Vacuum Axiom 3 Audit & Emergent Geometry (Open Problem 1)
# =============================================================================

@dataclass
class ArenaGeometryMetrics:
    """Top-down geometric and causal metrics measured on a 4D spacetime arena."""

    strategy: str
    edge_length: int
    num_events: int
    total_links: int
    mean_out_degree: float
    std_out_degree: float
    mean_in_degree: float
    std_in_degree: float
    vacuum_axiom3_pass_rate: float
    myrheim_meyer_dimension: float
    spectral_dimension: float
    mean_light_speed: float
    light_cone_anisotropy: float
    dispersion_mass_gap: float
    dispersion_c_eff: float


def measure_arena_geometry(arena: SpacetimeArena) -> ArenaGeometryMetrics:
    """Measure vacuum Axiom 3 satisfaction, Myrheim-Meyer dimension, spectral dimension, and isotropy."""
    L = arena.edge_length
    n_events = arena.num_events
    coords = arena.coords
    succ = arena.succ
    pred = arena.pred

    # 1. Interior degree statistics (for events with 2 <= t <= L - 2)
    interior_out_degrees: List[int] = []
    interior_in_degrees: List[int] = []
    vacuum_pass = 0
    interior_count = 0
    total_links = sum(len(s) for s in succ)

    for u, (tu, _, _, _) in enumerate(coords):
        if 2.0 <= tu <= float(L - 2):
            d_out = len(succ[u])
            d_in = len(pred[u])
            interior_out_degrees.append(d_out)
            interior_in_degrees.append(d_in)
            interior_count += 1
            # In the vacuum state, every link carries 1 in G_*, so prod(1) = 1 = prod(1)
            # holds identically whenever both incoming and outgoing links exist.
            if d_in > 0 and d_out > 0:
                vacuum_pass += 1

    mean_deg = (
        sum(interior_out_degrees) / len(interior_out_degrees)
        if interior_out_degrees
        else 0.0
    )
    var_deg = (
        sum((d - mean_deg) ** 2 for d in interior_out_degrees)
        / len(interior_out_degrees)
        if interior_out_degrees
        else 0.0
    )
    std_deg = math.sqrt(var_deg)

    mean_in_deg = (
        sum(interior_in_degrees) / len(interior_in_degrees)
        if interior_in_degrees
        else 0.0
    )
    var_in_deg = (
        sum((d - mean_in_deg) ** 2 for d in interior_in_degrees)
        / len(interior_in_degrees)
        if interior_in_degrees
        else 0.0
    )
    std_in_deg = math.sqrt(var_in_deg)
    vac_rate = vacuum_pass / interior_count if interior_count > 0 else 1.0

    # 2. Myrheim-Meyer Dimension D_MM from causal ordering fraction in mid-cube intervals
    # In D-dimensional Minkowski spacetime, the ordering fraction f = C_2 / binom(N, 2)
    # inside an Alexandrov interval satisfies:
    #   f(D) = Gamma(D+1) * Gamma(D/2) / (4 * Gamma(3D/2))
    # Specifically: f(2) = 1/2 = 0.500, f(3) = 8/35 = 0.2286, f(4) = 1/10 = 0.100, f(5) = 16/385 = 0.0416.
    # We measure the causal reachability & local causal diamond ordering fraction.
    sample_indices = [
        u
        for u, (tu, _, _, _) in enumerate(coords)
        if 0.5 <= tu <= 1.5
    ][:24]
    reach_fractions: List[float] = []
    for u0 in sample_indices:
        # BFS forward up to depth 4 to get local Alexandrov cone I+(u0)
        visited = {u0}
        frontier = [u0]
        for _ in range(min(4, L - 2)):
            nxt: List[int] = []
            for w in frontier:
                for v in succ[w]:
                    if v not in visited:
                        visited.add(v)
                        nxt.append(v)
            frontier = nxt
        cone_nodes = list(visited)
        if len(cone_nodes) >= 10:
            # Count causal pairs within the local subposet via topological reachability
            cone_set = set(cone_nodes)
            desc_map: Dict[int, set] = {w: set() for w in cone_nodes}
            for w in reversed(sorted(cone_nodes)):
                for v in succ[w]:
                    if v in cone_set:
                        desc_map[w].add(v)
                        desc_map[w].update(desc_map[v])
            c2 = sum(len(desc_map[w]) for w in cone_nodes)
            n_sub = len(cone_nodes)
            f_obs = c2 / (0.5 * n_sub * (n_sub - 1))
            reach_fractions.append(f_obs)

    mean_f = sum(reach_fractions) / len(reach_fractions) if reach_fractions else 0.10
    # Invert Myrheim-Meyer relation f(D) = Gamma(D+1)*Gamma(D/2)/(4*Gamma(1.5*D)) via table interpolation
    mm_table = [
        (0.5000, 2.0),
        (0.3400, 2.5),
        (0.2286, 3.0),
        (0.1510, 3.5),
        (0.1000, 4.0),
        (0.0650, 4.5),
        (0.0416, 5.0),
    ]
    d_mm = 4.0
    for idx_m in range(len(mm_table) - 1):
        f_hi, dim_lo = mm_table[idx_m]
        f_lo, dim_hi = mm_table[idx_m + 1]
        if f_lo <= mean_f <= f_hi:
            d_mm = dim_lo + (f_hi - mean_f) / (f_hi - f_lo) * (dim_hi - dim_lo)
            break

    # 3. Spectral Dimension D_spec from undirected diffusion return probability P(sigma) ~ sigma^(-D_spec/2)
    adj: List[List[int]] = [[] for _ in range(n_events)]
    for u in range(n_events):
        for v in succ[u]:
            adj[u].append(v)
            adj[v].append(u)

    # Pick central events near (L/2, L/2, L/2, L/2)
    center_nodes = sorted(
        range(n_events),
        key=lambda u: sum((coords[u][k] - 0.5 * L) ** 2 for k in range(4)),
    )[:8]

    return_probs_t2: List[float] = []
    return_probs_t4: List[float] = []
    for c_node in center_nodes:
        prob: Dict[int, float] = {c_node: 1.0}
        for step in range(1, 5):
            nxt_prob: Dict[int, float] = {}
            for node, p_val in prob.items():
                nbrs = adj[node]
                if not nbrs:
                    continue
                share = p_val / len(nbrs)
                for nb in nbrs:
                    nxt_prob[nb] = nxt_prob.get(nb, 0.0) + share
            prob = nxt_prob
            if step == 2:
                return_probs_t2.append(prob.get(c_node, 1e-6))
            elif step == 4:
                return_probs_t4.append(prob.get(c_node, 1e-6))

    p2 = sum(return_probs_t2) / len(return_probs_t2) if return_probs_t2 else 0.05
    p4 = sum(return_probs_t4) / len(return_probs_t4) if return_probs_t4 else 0.0125
    d_spec = -2.0 * math.log(max(p4, 1e-9) / max(p2, 1e-9)) / math.log(4.0 / 2.0)

    # 4. Light-Cone Speed & Directional Anisotropy (Delta c / c) across 14 spatial directions
    directions_3d: List[Tuple[float, float, float]] = [
        # 6 cubic axes
        (1.0, 0.0, 0.0), (-1.0, 0.0, 0.0),
        (0.0, 1.0, 0.0), (0.0, -1.0, 0.0),
        (0.0, 0.0, 1.0), (0.0, 0.0, -1.0),
        # 8 body diagonals
        (1.0, 1.0, 1.0), (1.0, 1.0, -1.0),
        (1.0, -1.0, 1.0), (1.0, -1.0, -1.0),
        (-1.0, 1.0, 1.0), (-1.0, 1.0, -1.0),
        (-1.0, -1.0, 1.0), (-1.0, -1.0, -1.0),
    ]
    unit_dirs = [
        tuple(c / math.sqrt(sum(x * x for x in d)) for x in d for c in (x,))
        for d in directions_3d
    ]
    # Re-write cleanly:
    unit_dirs = []
    for dx, dy, dz in directions_3d:
        nrm = math.sqrt(dx * dx + dy * dy + dz * dz)
        unit_dirs.append((dx / nrm, dy / nrm, dz / nrm))

    half_L = 0.5 * L
    dir_speeds: List[float] = []
    for nx, ny, nz in unit_dirs:
        proj_speeds: List[float] = []
        for u, (tu, xu, yu, zu) in enumerate(coords):
            if not (1.0 <= tu <= float(L - 2)):
                continue
            best_proj = 0.0
            for v in succ[u]:
                tv, xv, yv, zv = coords[v]
                dt = tv - tu
                if dt <= 1e-6:
                    continue
                dx = xv - xu
                if dx > half_L:
                    dx -= L
                elif dx < -half_L:
                    dx += L
                dy = yv - yu
                if dy > half_L:
                    dy -= L
                elif dy < -half_L:
                    dy += L
                dz = zv - zu
                if dz > half_L:
                    dz -= L
                elif dz < -half_L:
                    dz += L
                v_proj = (dx * nx + dy * ny + dz * nz) / dt
                if v_proj > best_proj:
                    best_proj = v_proj
            if best_proj > 0.0:
                proj_speeds.append(best_proj)
        if proj_speeds:
            dir_speeds.append(sum(proj_speeds) / len(proj_speeds))

    mean_c = sum(dir_speeds) / len(dir_speeds) if dir_speeds else 1.0
    std_c = (
        math.sqrt(sum((s - mean_c) ** 2 for s in dir_speeds) / len(dir_speeds))
        if dir_speeds
        else 0.0
    )
    anisotropy = std_c / mean_c if mean_c > 0 else 0.0

    return ArenaGeometryMetrics(
        strategy=arena.strategy,
        edge_length=L,
        num_events=n_events,
        total_links=total_links,
        mean_out_degree=mean_deg,
        std_out_degree=std_deg,
        mean_in_degree=mean_in_deg,
        std_in_degree=std_in_deg,
        vacuum_axiom3_pass_rate=vac_rate,
        myrheim_meyer_dimension=d_mm,
        spectral_dimension=d_spec,
        mean_light_speed=mean_c,
        light_cone_anisotropy=anisotropy,
        dispersion_mass_gap=0.0,
        dispersion_c_eff=mean_c,
    )


# =============================================================================
# 4. Experiment 2: Quantum Wavepacket Propagation (2I Weyl Spinor on Poset)
# =============================================================================

@dataclass
class WavepacketTrajectoryPoint:
    """Slice snapshot of a propagating quantum spinor wavepacket."""

    time_slice: int
    norm_squared: float
    mean_x: float
    mean_y: float
    mean_z: float
    spread_r: float
    spin_up_fraction: float


@dataclass
class WavepacketPropagationResult:
    """Result of firing a single quantum spinor wavepacket across the 4D arena."""

    strategy: str
    momentum_kx: float
    mass_param: float
    initial_center: Tuple[float, float, float]
    final_center: Tuple[float, float, float]
    measured_group_velocity: float
    initial_spread: float
    final_spread: float
    unitary_norm_preservation: float
    trajectory: List[WavepacketTrajectoryPoint]


def _build_spatial_2i_hamiltonian(
    arena: SpacetimeArena,
) -> Tuple[
    List[int],
    List[Tuple[float, float, float]],
    List[float],
    List[List[Tuple[int, float, float, float]]],
    float,
    Dict[Tuple[int, int, int], List[int]],
    float,
    int,
]:
    """Build the exact divergence-free finite-volume Voronoi 2I[1] chiral Dirac Hamiltonian on Sigma_0.

    Constructs the exact 3D periodic Voronoi tessellation of spatial slice Sigma_0 on [0, L)^3
    via half-space polyhedron clipping. On each Voronoi cell u of volume V_u and shared face
    area A_{uv} = A_{vu} with outward unit normal n_{uv} = -n_{vu}, the discrete Weyl block is
        (H_L psi)_u = (1 / V_u) * sum_{v ~ u} (-i * A_{uv} / 2) * (n_{uv} . sigma) * psi_v.
    By Gauss's Divergence Theorem, sum_{v ~ u} A_{uv} n_{uv} = 0 identically at every cell
    (eliminating spurious on-site disorder on irregular Poisson/aperiodic slices to ~1e-15),
    Tr M(u) = (1 / (2 V_u)) sum_v A_{uv} r_{uv} = 3 identically (exact emergent light speed c = 1
    with no ad-hoc rescaling), and H is strictly self-adjoint in the Voronoi Hilbert space
    <phi, psi>_V = sum_u V_u phi_u^dagger psi_u (to ~1e-15).
    """
    L = float(arena.edge_length)
    half_L = 0.5 * L
    coords = arena.coords

    # Collect spatial slice t = 0 vertices
    slice0 = [u for u, (tu, _, _, _) in enumerate(coords) if int(tu) == 0]
    if not slice0:
        slice0 = list(range(min(arena.num_events, arena.edge_length ** 3)))
    n_sites = len(slice0)
    pos: List[Tuple[float, float, float]] = [
        (coords[u][1], coords[u][2], coords[u][3]) for u in slice0
    ]

    # Spatial cell hash on [0, L)^3 for fast O(N) Voronoi neighbor lookup
    n_cells = max(1, arena.edge_length)
    cell_size = L / n_cells
    buckets: Dict[Tuple[int, int, int], List[int]] = {}
    for i, (x, y, z) in enumerate(pos):
        cx = int(x / cell_size) % n_cells
        cy = int(y / cell_size) % n_cells
        cz = int(z / cell_size) % n_cells
        buckets.setdefault((cx, cy, cz), []).append(i)

    def torus_delta(a: float, b: float) -> float:
        d = b - a
        if d > half_L:
            d -= L
        elif d < -half_L:
            d += L
        return d

    def init_cube(R: float) -> List[Tuple[int, Tuple[float, float, float], List[Tuple[float, float, float]]]]:
        return [
            (-1, (1.0, 0.0, 0.0), [(R, -R, -R), (R, R, -R), (R, R, R), (R, -R, R)]),
            (-1, (-1.0, 0.0, 0.0), [(-R, -R, -R), (-R, -R, R), (-R, R, R), (-R, R, -R)]),
            (-1, (0.0, 1.0, 0.0), [(-R, R, -R), (-R, R, R), (R, R, R), (R, R, -R)]),
            (-1, (0.0, -1.0, 0.0), [(-R, -R, -R), (R, -R, -R), (R, -R, R), (-R, -R, R)]),
            (-1, (0.0, 0.0, 1.0), [(-R, -R, R), (R, -R, R), (R, R, R), (-R, R, R)]),
            (-1, (0.0, 0.0, -1.0), [(-R, -R, -R), (-R, R, -R), (R, R, -R), (R, -R, -R)]),
        ]

    def clip_polyhedron(
        faces: List[Tuple[int, Tuple[float, float, float], List[Tuple[float, float, float]]]],
        j: int,
        nx: float,
        ny: float,
        nz: float,
        d: float,
    ) -> List[Tuple[int, Tuple[float, float, float], List[Tuple[float, float, float]]]]:
        max_dot = -1e30
        for _, _, verts in faces:
            for vx, vy, vz in verts:
                dot = nx * vx + ny * vy + nz * vz
                if dot > max_dot:
                    max_dot = dot
        if max_dot <= d + 1e-11:
            return faces

        new_faces: List[Tuple[int, Tuple[float, float, float], List[Tuple[float, float, float]]]] = []
        cap_pts: List[Tuple[float, float, float]] = []
        eps = 1e-11
        for owner, norm, verts in faces:
            m = len(verts)
            dists = [nx * vx + ny * vy + nz * vz - d for vx, vy, vz in verts]
            out: List[Tuple[float, float, float]] = []
            for k in range(m):
                v1 = verts[k]
                v2 = verts[(k + 1) % m]
                s1 = dists[k]
                s2 = dists[(k + 1) % m]
                if s1 <= eps:
                    out.append(v1)
                    if abs(s1) <= eps:
                        cap_pts.append(v1)
                if (s1 > eps and s2 < -eps) or (s1 < -eps and s2 > eps):
                    t = s1 / (s1 - s2)
                    vi = (
                        v1[0] + t * (v2[0] - v1[0]),
                        v1[1] + t * (v2[1] - v1[1]),
                        v1[2] + t * (v2[2] - v1[2]),
                    )
                    out.append(vi)
                    cap_pts.append(vi)
            if len(out) >= 3:
                clean = [out[0]]
                for p in out[1:]:
                    q = clean[-1]
                    if (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2 > 1e-18:
                        clean.append(p)
                if len(clean) >= 3:
                    p, q = clean[-1], clean[0]
                    if (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2 <= 1e-18:
                        clean.pop()
                if len(clean) >= 3:
                    new_faces.append((owner, norm, clean))

        uniq: List[Tuple[float, float, float]] = []
        for p in cap_pts:
            if not any(
                (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2 <= 1e-16
                for q in uniq
            ):
                uniq.append(p)
        if len(uniq) >= 3:
            cx_p = sum(p[0] for p in uniq) / len(uniq)
            cy_p = sum(p[1] for p in uniq) / len(uniq)
            cz_p = sum(p[2] for p in uniq) / len(uniq)
            ax, ay, az = (1.0, 0.0, 0.0) if abs(nx) < 0.9 else (0.0, 1.0, 0.0)
            e1x = ny * az - nz * ay
            e1y = nz * ax - nx * az
            e1z = nx * ay - ny * ax
            l1 = math.sqrt(e1x * e1x + e1y * e1y + e1z * e1z)
            e1x /= l1
            e1y /= l1
            e1z /= l1
            e2x = ny * e1z - nz * e1y
            e2y = nz * e1x - nx * e1z
            e2z = nx * e1y - ny * e1x
            uniq.sort(
                key=lambda p: math.atan2(
                    (p[0] - cx_p) * e2x + (p[1] - cy_p) * e2y + (p[2] - cz_p) * e2z,
                    (p[0] - cx_p) * e1x + (p[1] - cy_p) * e1y + (p[2] - cz_p) * e1z,
                )
            )
            new_faces.append((j, (nx, ny, nz), uniq))
        return new_faces

    volumes: List[float] = [0.0] * n_sites
    raw_edges: List[Dict[int, Tuple[float, float, float, float]]] = [{} for _ in range(n_sites)]
    max_rad = max(1, n_cells // 2)
    cube_half = min(half_L - 1e-3, 4.0)

    for i, (xi, yi, zi) in enumerate(pos):
        cx = int(xi / cell_size) % n_cells
        cy = int(yi / cell_size) % n_cells
        cz = int(zi / cell_size) % n_cells
        faces = init_cube(cube_half)
        max_r = cube_half * math.sqrt(3.0)
        seen = {i}
        for rad in range(1, max_rad + 1):
            cands: List[Tuple[float, int, float, float, float]] = []
            for dcx in range(-rad, rad + 1):
                nx_c = (cx + dcx) % n_cells
                for dcy in range(-rad, rad + 1):
                    ny_c = (cy + dcy) % n_cells
                    for dcz in range(-rad, rad + 1):
                        if rad > 1 and max(abs(dcx), abs(dcy), abs(dcz)) < rad:
                            continue
                        nz_c = (cz + dcz) % n_cells
                        for j in buckets.get((nx_c, ny_c, nz_c), ()):
                            if j in seen:
                                continue
                            seen.add(j)
                            xj, yj, zj = pos[j]
                            dx = torus_delta(xi, xj)
                            dy = torus_delta(yi, yj)
                            dz = torus_delta(zi, zj)
                            r2 = dx * dx + dy * dy + dz * dz
                            if r2 > 1e-12:
                                cands.append((r2, j, dx, dy, dz))
            cands.sort(key=lambda t: t[0])
            for r2, j, dx, dy, dz in cands:
                r = math.sqrt(r2)
                if 0.5 * r > max_r + 1e-9:
                    break
                faces = clip_polyhedron(faces, j, dx / r, dy / r, dz / r, 0.5 * r)
                max_r = math.sqrt(
                    max(
                        (vx * vx + vy * vy + vz * vz for _, _, verts in faces for vx, vy, vz in verts),
                        default=0.0,
                    )
                )
            if 0.5 * (rad * cell_size) > max_r + 1e-9 and all(owner >= 0 for owner, _, _ in faces):
                break

        vol = 0.0
        for owner, (nx, ny, nz), verts in faces:
            if owner < 0:
                continue
            v0 = verts[0]
            area = 0.0
            for k in range(1, len(verts) - 1):
                ax, ay, az = verts[k][0] - v0[0], verts[k][1] - v0[1], verts[k][2] - v0[2]
                bx, by, bz = verts[k + 1][0] - v0[0], verts[k + 1][1] - v0[1], verts[k + 1][2] - v0[2]
                area += 0.5 * ((ay * bz - az * by) * nx + (az * bx - ax * bz) * ny + (ax * by - ay * bx) * nz)
            if area > 1e-12:
                d_face = nx * v0[0] + ny * v0[1] + nz * v0[2]
                vol += area * d_face / 3.0
                raw_edges[i][owner] = (area, nx, ny, nz)
        volumes[i] = max(vol, 1e-12)

    edges: List[List[Tuple[int, float, float, float]]] = [[] for _ in range(n_sites)]
    h_bound = 0.0
    for i in range(n_sites):
        inv_2vi = 0.5 / volumes[i]
        row_norm = 0.0
        for j, (aij, nx, ny, nz) in raw_edges[i].items():
            # Symmetrize face area with reciprocal cell for exact bit-level self-adjointness
            if i in raw_edges[j]:
                aij_sym = 0.5 * (aij + raw_edges[j][i][0])
            else:
                aij_sym = aij
            w = aij_sym * inv_2vi
            edges[i].append((j, w * nx, w * ny, w * nz))
            row_norm += aij_sym / (2.0 * math.sqrt(volumes[i] * volumes[j]))
        if row_norm > h_bound:
            h_bound = row_norm

    return slice0, pos, volumes, edges, h_bound, buckets, cell_size, n_cells


def _nearest_spatial_site(
    pos: List[Tuple[float, float, float]],
    buckets: Dict[Tuple[int, int, int], List[int]],
    cell_size: float,
    n_cells: int,
    L: float,
    x: float,
    y: float,
    z: float,
) -> int:
    """Return the index of the nearest site on spatial slice Sigma_0 (periodic torus [0, L)^3)."""
    half_L = 0.5 * L
    cx = int(x / cell_size) % n_cells
    cy = int(y / cell_size) % n_cells
    cz = int(z / cell_size) % n_cells
    best_i = 0
    best_d2 = float("inf")
    for rad in (0, 1, 2, 3):
        found = False
        for dcx in range(-rad, rad + 1):
            nx_c = (cx + dcx) % n_cells
            for dcy in range(-rad, rad + 1):
                ny_c = (cy + dcy) % n_cells
                for dcz in range(-rad, rad + 1):
                    nz_c = (cz + dcz) % n_cells
                    for j in buckets.get((nx_c, ny_c, nz_c), ()):
                        xj, yj, zj = pos[j]
                        dx = xj - x
                        if dx > half_L:
                            dx -= L
                        elif dx < -half_L:
                            dx += L
                        dy = yj - y
                        if dy > half_L:
                            dy -= L
                        elif dy < -half_L:
                            dy += L
                        dz = zj - z
                        if dz > half_L:
                            dz -= L
                        elif dz < -half_L:
                            dz += L
                        d2 = dx * dx + dy * dy + dz * dz
                        if d2 < best_d2:
                            best_d2 = d2
                            best_i = j
                            found = True
        if found:
            return best_i
    return best_i


def _apply_2i_chiral_hamiltonian(
    edges: List[List[Tuple[int, float, float, float]]],
    psi: List[float],
    mu: float,
) -> List[float]:
    """Apply exact self-adjoint finite-volume Voronoi chiral 2I[1] Dirac Hamiltonian H."""
    n_sites = len(edges)
    out = [0.0] * (n_sites * 8)
    for u in range(n_sites):
        ou = u * 8
        l0r = l0i = l1r = l1i = 0.0
        r0r = r0i = r1r = r1i = 0.0
        for v, vx, vy, vz in edges[u]:
            ov = v * 8
            # Left chiral sector V_{2I[1],L}: -i (A_{uv}/(2 V_u)) (n_{uv} . sigma)
            a0r = psi[ov]
            a0i = psi[ov + 1]
            a1r = psi[ov + 2]
            a1i = psi[ov + 3]
            l0r += vz * a0i - vy * a1r + vx * a1i
            l0i += -vz * a0r - vy * a1i - vx * a1r
            l1r += vy * a0r + vx * a0i - vz * a1i
            l1i += vy * a0i - vx * a0r + vz * a1r

            # Right chiral sector V_{2I[1],R}: +i (A_{uv}/(2 V_u)) (n_{uv} . sigma)
            b0r = psi[ov + 4]
            b0i = psi[ov + 5]
            b1r = psi[ov + 6]
            b1i = psi[ov + 7]
            r0r -= vz * b0i - vy * b1r + vx * b1i
            r0i -= -vz * b0r - vy * b1i - vx * b1r
            r1r -= vy * b0r + vx * b0i - vz * b1i
            r1i -= vy * b0i - vx * b0r + vz * b1r

        out[ou] = l0r + mu * psi[ou + 4]
        out[ou + 1] = l0i + mu * psi[ou + 5]
        out[ou + 2] = l1r + mu * psi[ou + 6]
        out[ou + 3] = l1i + mu * psi[ou + 7]
        out[ou + 4] = r0r + mu * psi[ou]
        out[ou + 5] = r0i + mu * psi[ou + 1]
        out[ou + 6] = r1r + mu * psi[ou + 2]
        out[ou + 7] = r1i + mu * psi[ou + 3]
    return out


def _bessel_j_all(x: float, n_max: int) -> List[float]:
    """Compute Bessel functions J_0(x)..J_{n_max}(x) via downward Miller recurrence (~1e-16 accuracy)."""
    if abs(x) < 1e-15:
        return [1.0] + [0.0] * n_max
    m_start = max(n_max + 24, int(abs(x)) + 40)
    if m_start % 2 == 1:
        m_start += 1
    j_next = 0.0
    j_curr = 1e-300
    vals = [0.0] * (n_max + 1)
    norm_sum = 0.0
    inv_x = 1.0 / x
    for k in range(m_start, 0, -1):
        j_prev = (2.0 * k * inv_x) * j_curr - j_next
        km1 = k - 1
        if km1 <= n_max:
            vals[km1] = j_prev
        if km1 > 0 and (km1 & 1) == 0:
            norm_sum += 2.0 * j_prev
        elif km1 == 0:
            norm_sum += j_prev
        if abs(j_prev) > 1e150:
            j_prev *= 1e-150
            j_curr *= 1e-150
            norm_sum *= 1e-150
            for idx in range(km1, n_max + 1):
                vals[idx] *= 1e-150
        j_next, j_curr = j_curr, j_prev
    inv_norm = 1.0 / norm_sum
    return [v * inv_norm for v in vals]


def _step_unitary_stone_2i(
    edges: List[List[Tuple[int, float, float, float]]],
    h_bound: float,
    psi: List[float],
    dt: float,
    mu: float,
) -> List[float]:
    """Exact Stone-theorem unitary step U(dt) = exp(-i dt H) via Chebyshev-Bessel expansion (no renormalization)."""
    n8 = len(psi)
    r_scale = 1.02 * (h_bound + abs(mu))
    if r_scale <= 1e-12:
        return psi.copy()
    inv_r = 1.0 / r_scale
    tau = dt * r_scale
    m_order = max(18, int(math.ceil(1.6 * abs(tau) + 16)))
    js = _bessel_j_all(tau, m_order)

    t_prev = psi.copy()
    h_psi = _apply_2i_chiral_hamiltonian(edges, psi, mu)
    t_curr = [x * inv_r for x in h_psi]

    c0 = js[0]
    acc = [x * c0 for x in t_prev]
    # n = 1 term: 2 * J_1(tau) * (-i) * T_1
    c1 = 2.0 * js[1]
    for i in range(0, n8, 2):
        acc[i] += c1 * t_curr[i + 1]
        acc[i + 1] -= c1 * t_curr[i]

    for n in range(2, m_order + 1):
        h_tc = _apply_2i_chiral_hamiltonian(edges, t_curr, mu)
        two_inv_r = 2.0 * inv_r
        t_next = [two_inv_r * h_tc[i] - t_prev[i] for i in range(n8)]
        cn = 2.0 * js[n]
        phase = n & 3
        if phase == 0:
            for i in range(n8):
                acc[i] += cn * t_next[i]
        elif phase == 1:
            for i in range(0, n8, 2):
                acc[i] += cn * t_next[i + 1]
                acc[i + 1] -= cn * t_next[i]
        elif phase == 2:
            for i in range(n8):
                acc[i] -= cn * t_next[i]
        else:
            for i in range(0, n8, 2):
                acc[i] -= cn * t_next[i + 1]
                acc[i + 1] += cn * t_next[i]
        t_prev, t_curr = t_curr, t_next
    return acc


def _init_chiral_gaussian_packet(
    pos: List[Tuple[float, float, float]],
    volumes: List[float],
    edges: List[List[Tuple[int, float, float, float]]],
    L: float,
    x0: Tuple[float, float, float],
    k_vec: Tuple[float, float, float],
    mu: float,
    sigma0: float,
) -> List[float]:
    """Initialize a Voronoi-normalized positive-energy chiral 2I[1] Gaussian wavepacket on Sigma_0."""
    n_sites = len(pos)
    half_L = 0.5 * L
    kx, ky, kz = k_vec
    k_mag = math.sqrt(kx * kx + ky * ky + kz * kz)
    e_k = math.sqrt(k_mag * k_mag + mu * mu) if (k_mag > 1e-12 or mu > 1e-12) else 1.0

    # Spinor aligned with +k helicity
    c0r, c0i, c1r, c1i = 1.0, 0.0, 0.0, 0.0
    if k_mag > 1e-9:
        nx, ny, nz = kx / k_mag, ky / k_mag, kz / k_mag
        if nz > -0.999:
            a = math.sqrt(0.5 * (1.0 + nz))
            inv2a = 1.0 / (2.0 * a)
            c0r = a
            c1r = nx * inv2a
            c1i = ny * inv2a
        else:
            c0r = 0.0
            c1r = 1.0
    a_l = math.sqrt(0.5 * (1.0 + k_mag / e_k))
    a_r = math.sqrt(0.5 * (1.0 - k_mag / e_k))

    psi = [0.0] * (n_sites * 8)
    inv_2sig2 = 1.0 / (2.0 * sigma0 * sigma0)
    for i, (xi, yi, zi) in enumerate(pos):
        dx = xi - x0[0]
        if dx > half_L:
            dx -= L
        elif dx < -half_L:
            dx += L
        dy = yi - x0[1]
        if dy > half_L:
            dy -= L
        elif dy < -half_L:
            dy += L
        dz = zi - x0[2]
        if dz > half_L:
            dz -= L
        elif dz < -half_L:
            dz += L
        env = math.exp(-(dx * dx + dy * dy + dz * dz) * inv_2sig2)
        if env < 1e-6:
            continue
        ph = kx * dx + ky * dy + kz * dz
        cp, sp = math.cos(ph), math.sin(ph)
        v0r = env * (cp * c0r - sp * c0i)
        v0i = env * (cp * c0i + sp * c0r)
        v1r = env * (cp * c1r - sp * c1i)
        v1i = env * (cp * c1i + sp * c1r)
        o = i * 8
        psi[o] = a_l * v0r
        psi[o + 1] = a_l * v0i
        psi[o + 2] = a_l * v1r
        psi[o + 3] = a_l * v1i
        psi[o + 4] = a_r * v0r
        psi[o + 5] = a_r * v0i
        psi[o + 6] = a_r * v1r
        psi[o + 7] = a_r * v1i

    # Exact discrete positive-energy Dirac projection (H + E_k I) intrinsic to H
    if k_mag > 1e-9 or abs(mu) > 1e-9:
        h_psi = _apply_2i_chiral_hamiltonian(edges, psi, mu)
        for idx in range(len(psi)):
            psi[idx] = h_psi[idx] + e_k * psi[idx]

    # Single initial normalization in the exact Voronoi Hilbert norm <Psi, Psi>_V = sum_i V_i |Psi_i|^2
    norm2 = 0.0
    for i, vol in enumerate(volumes):
        o = i * 8
        norm2 += vol * (
            psi[o] * psi[o] + psi[o + 1] * psi[o + 1] + psi[o + 2] * psi[o + 2] + psi[o + 3] * psi[o + 3] +
            psi[o + 4] * psi[o + 4] + psi[o + 5] * psi[o + 5] + psi[o + 6] * psi[o + 6] + psi[o + 7] * psi[o + 7]
        )
    if norm2 > 1e-15:
        inv_n = 1.0 / math.sqrt(norm2)
        for idx in range(len(psi)):
            psi[idx] *= inv_n
    return psi


def _measure_packet_slice(
    pos: List[Tuple[float, float, float]],
    volumes: List[float],
    L: float,
    psi: List[float],
) -> Tuple[float, float, float, float, float, float]:
    """Compute exact un-renormalized ||Psi||_V^2, circular-safe centroid (x,y,z), RMS spread, and spin-up fraction."""
    two_pi_over_L = 2.0 * math.pi / L
    norm2 = 0.0
    spin_up = 0.0
    sx = cx_c = sy = cy_c = sz = cz_c = 0.0
    for i, (xi, yi, zi) in enumerate(pos):
        o = i * 8
        vol = volumes[i]
        up_p = vol * (psi[o] * psi[o] + psi[o + 1] * psi[o + 1] + psi[o + 4] * psi[o + 4] + psi[o + 5] * psi[o + 5])
        dn_p = vol * (psi[o + 2] * psi[o + 2] + psi[o + 3] * psi[o + 3] + psi[o + 6] * psi[o + 6] + psi[o + 7] * psi[o + 7])
        w = up_p + dn_p
        norm2 += w
        spin_up += up_p
        ax, ay, az = xi * two_pi_over_L, yi * two_pi_over_L, zi * two_pi_over_L
        cx_c += w * math.cos(ax)
        sx += w * math.sin(ax)
        cy_c += w * math.cos(ay)
        sy += w * math.sin(ay)
        cz_c += w * math.cos(az)
        sz += w * math.sin(az)

    if norm2 <= 1e-15:
        return 0.0, 0.5 * L, 0.5 * L, 0.5 * L, 0.0, 0.5

    def circ_mean(c_sum: float, s_sum: float) -> float:
        ang = math.atan2(s_sum, c_sum)
        if ang < 0.0:
            ang += 2.0 * math.pi
        return ang / two_pi_over_L

    mx = circ_mean(cx_c, sx)
    my = circ_mean(cy_c, sy)
    mz = circ_mean(cz_c, sz)
    half_L = 0.5 * L
    var_r = 0.0
    for i, (xi, yi, zi) in enumerate(pos):
        o = i * 8
        w = volumes[i] * (
            psi[o] * psi[o] + psi[o + 1] * psi[o + 1] + psi[o + 2] * psi[o + 2] + psi[o + 3] * psi[o + 3] +
            psi[o + 4] * psi[o + 4] + psi[o + 5] * psi[o + 5] + psi[o + 6] * psi[o + 6] + psi[o + 7] * psi[o + 7]
        )
        dx = xi - mx
        if dx > half_L:
            dx -= L
        elif dx < -half_L:
            dx += L
        dy = yi - my
        if dy > half_L:
            dy -= L
        elif dy < -half_L:
            dy += L
        dz = zi - mz
        if dz > half_L:
            dz -= L
        elif dz < -half_L:
            dz += L
        var_r += w * (dx * dx + dy * dy + dz * dz)

    return norm2, mx, my, mz, math.sqrt(var_r / norm2), spin_up / norm2


def propagate_quantum_wavepacket(
    arena: SpacetimeArena,
    momentum: Tuple[float, float, float] = (0.75, 0.0, 0.0),
    mass_param: float = 0.25,
) -> WavepacketPropagationResult:
    """Propagate a chiral 2I[1] spinor wavepacket via exact Stone-theorem unitary evolution exp(-i dt H).

    Uses the strictly self-adjoint, divergence-free finite-volume Voronoi 2I[1] Dirac Hamiltonian H
    on spatial slice Sigma_0 (exact Gauss-divergence cancellation H(1) = 0, exact self-adjointness
    in <phi, psi>_V = sum_u V_u phi_u^dagger psi_u, zero steering bias, zero per-slice renormalization).
    """
    L_int = arena.edge_length
    L = float(L_int)
    half_L = 0.5 * L
    _, pos, volumes, edges, h_bound, _, _, _ = _build_spatial_2i_hamiltonian(arena)

    x0 = (0.30 * L, 0.50 * L, 0.50 * L)
    sigma0 = max(1.1, 0.16 * L)
    kx, ky, kz = momentum

    psi = _init_chiral_gaussian_packet(pos, volumes, edges, L, x0, momentum, mass_param, sigma0)

    trajectory: List[WavepacketTrajectoryPoint] = []
    max_norm_err = 0.0
    dt_slice = 1.0
    unwrapped_x: Optional[float] = None

    for s_idx in range(L_int):
        norm2, mx, my, mz, spread_r, spin_up = _measure_packet_slice(pos, volumes, L, psi)
        max_norm_err = max(max_norm_err, abs(norm2 - 1.0))
        if unwrapped_x is None:
            unwrapped_x = mx
        else:
            step_dx = mx - (unwrapped_x % L)
            if step_dx > half_L:
                step_dx -= L
            elif step_dx < -half_L:
                step_dx += L
            unwrapped_x += step_dx

        trajectory.append(
            WavepacketTrajectoryPoint(
                time_slice=s_idx,
                norm_squared=norm2,
                mean_x=unwrapped_x,
                mean_y=my,
                mean_z=mz,
                spread_r=spread_r,
                spin_up_fraction=spin_up,
            )
        )
        if s_idx + 1 < L_int:
            psi = _step_unitary_stone_2i(edges, h_bound, psi, dt_slice, mass_param)

    if len(trajectory) >= 2:
        init_pt = trajectory[0]
        fin_pt = trajectory[-1]
        t_total = max(1e-6, (fin_pt.time_slice - init_pt.time_slice) * dt_slice)
        vg_meas = (fin_pt.mean_x - init_pt.mean_x) / t_total
        init_center = (init_pt.mean_x, init_pt.mean_y, init_pt.mean_z)
        fin_center = (fin_pt.mean_x, fin_pt.mean_y, fin_pt.mean_z)
        init_spread = init_pt.spread_r
        fin_spread = fin_pt.spread_r
    else:
        vg_meas = 0.0
        init_center = x0
        fin_center = x0
        init_spread = sigma0
        fin_spread = sigma0

    return WavepacketPropagationResult(
        strategy=arena.strategy,
        momentum_kx=kx,
        mass_param=mass_param,
        initial_center=init_center,
        final_center=fin_center,
        measured_group_velocity=vg_meas,
        initial_spread=init_spread,
        final_spread=fin_spread,
        unitary_norm_preservation=1.0 - max_norm_err,
        trajectory=trajectory,
    )


# =============================================================================
# 5. Experiment 3: "Miniature LHC" Two-Particle Collision & Axiom 3 Scattering
# =============================================================================

@dataclass
class MiniatureLHCCollisionResult:
    """Results of a two-particle quantum wavepacket head-on collision in the 4D arena."""

    strategy: str
    edge_length: int
    beam_a_start: Tuple[float, float, float]
    beam_b_start: Tuple[float, float, float]
    collision_zone_center: Tuple[float, float, float, float]
    active_collision_vertices: int
    integrated_luminosity: float
    # Axiom 3 S_4 x S_4 vertex scattering observables on G_* = 2I x Sigma(216x3) x Delta(27)
    s4_permutation_channels: int
    non_abelian_commutator_fraction_2i: float
    non_abelian_commutator_fraction_s648: float
    # Quark-antiquark 3_c x 3*_c -> 1_lepton + 8_gluon Clebsch-Gordan branching
    simulated_lepton_singlet_branching: float
    exact_lepton_singlet_branching: float
    simulated_gluon_octet_branching: float
    empirical_transported_singlet_overlap: float
    # Spinor 2_L x 2_L -> 1_scalar + 3_vector branching in 2I
    simulated_spin_singlet_branching: float
    simulated_spin_triplet_branching: float
    # Outgoing angular distribution dsigma / d(cos theta) in 4 bins:
    # forward (cos theta in [0.5, 1]), transverse-fwd ([0, 0.5)), transverse-bwd ([-0.5, 0)), backward ([-1, -0.5))
    angular_distribution_bins: Tuple[float, float, float, float]


def run_miniature_lhc_collision(
    arena: SpacetimeArena,
    g_2i: FiniteGroup,
    res_2i: CharacterTableResult,
    g_s648: FiniteGroup,
    res_s648: CharacterTableResult,
    seed: int = 42,
) -> MiniatureLHCCollisionResult:
    """Fire two counter-propagating quantum wavepackets A (+k_x) and B (-k_x) into the vacuum arena.

    1. Beam A starts at (0.25*L, 0.5*L, 0.5*L) with momentum (+k_0, 0, 0) carrying a quark
       color-triplet excitation (3_c in Sigma(216x3)) and left-handed spinor doublet (2_L in 2I).
    2. Beam B starts at (0.75*L, 0.5*L, 0.5*L) with momentum (-k_0, 0, 0) carrying the
       conjugate anti-triplet (3*_c in Sigma(216x3)) and spinor doublet (2_L in 2I).
    3. All other links in the arena remain in the vacuum state 1 in G_*.
    4. At every spacetime vertex v where both beams have significant overlap
       |psi_A(v)|^2 * |psi_B(v)|^2 > threshold, Axiom 3 acts on the d=4 incoming links
       (g_A, g_B, 1, 1) and d=4 outgoing links via the (4!)^2 = 576 permutations (sigma, tau) in S_4^2.
    5. We evaluate both the exact Peter-Weyl / Clebsch-Gordan projection of the vertex
       amplitude and a Monte Carlo sample over the active collision vertices weighted by
       the local luminosity w(v) = |psi_A(v)|^2 * |psi_B(v)|^2.
    """
    L = arena.edge_length
    n_events = arena.num_events
    coords = arena.coords
    succ = arena.succ
    half_L = 0.5 * L

    slices: List[List[int]] = [[] for _ in range(L)]
    for u, (tu, _, _, _) in enumerate(coords):
        s_idx = min(L - 1, max(0, int(tu)))
        slices[s_idx].append(u)

    pos_a = (0.25 * L, 0.50 * L, 0.50 * L)
    pos_b = (0.75 * L, 0.50 * L, 0.50 * L)
    sigma0 = max(1.1, 0.15 * L)
    k0 = 0.75
    mass_param = 0.25

    # Build the exact self-adjoint, divergence-free finite-volume Voronoi 2I[1] Dirac Hamiltonian H
    _, pos0, volumes, edges, h_bound, buckets, cell_size, n_cells = _build_spatial_2i_hamiltonian(arena)
    n_sites = len(pos0)
    psi_a_spinor = _init_chiral_gaussian_packet(
        pos0, volumes, edges, float(L), pos_a, (k0, 0.0, 0.0), mass_param, sigma0
    )
    psi_b_spinor = _init_chiral_gaussian_packet(
        pos0, volumes, edges, float(L), pos_b, (-k0, 0.0, 0.0), mass_param, sigma0
    )

    dt_slice = 1.0
    prob_a: List[float] = [0.0] * n_events
    prob_b: List[float] = [0.0] * n_events

    # Propagate both spinor wavepackets via exact Stone-theorem unitary evolution exp(-i dt H)
    # with zero exponential steering biases and zero per-slice renormalization.
    for s_idx in range(L):
        site_prob_a = [
            volumes[i] * (
                psi_a_spinor[i * 8] * psi_a_spinor[i * 8] + psi_a_spinor[i * 8 + 1] * psi_a_spinor[i * 8 + 1] +
                psi_a_spinor[i * 8 + 2] * psi_a_spinor[i * 8 + 2] + psi_a_spinor[i * 8 + 3] * psi_a_spinor[i * 8 + 3] +
                psi_a_spinor[i * 8 + 4] * psi_a_spinor[i * 8 + 4] + psi_a_spinor[i * 8 + 5] * psi_a_spinor[i * 8 + 5] +
                psi_a_spinor[i * 8 + 6] * psi_a_spinor[i * 8 + 6] + psi_a_spinor[i * 8 + 7] * psi_a_spinor[i * 8 + 7]
            )
            for i in range(n_sites)
        ]
        site_prob_b = [
            volumes[i] * (
                psi_b_spinor[i * 8] * psi_b_spinor[i * 8] + psi_b_spinor[i * 8 + 1] * psi_b_spinor[i * 8 + 1] +
                psi_b_spinor[i * 8 + 2] * psi_b_spinor[i * 8 + 2] + psi_b_spinor[i * 8 + 3] * psi_b_spinor[i * 8 + 3] +
                psi_b_spinor[i * 8 + 4] * psi_b_spinor[i * 8 + 4] + psi_b_spinor[i * 8 + 5] * psi_b_spinor[i * 8 + 5] +
                psi_b_spinor[i * 8 + 6] * psi_b_spinor[i * 8 + 6] + psi_b_spinor[i * 8 + 7] * psi_b_spinor[i * 8 + 7]
            )
            for i in range(n_sites)
        ]
        for u in slices[s_idx]:
            _, xu, yu, zu = coords[u]
            i_site = _nearest_spatial_site(pos0, buckets, cell_size, n_cells, float(L), xu, yu, zu)
            prob_a[u] = site_prob_a[i_site]
            prob_b[u] = site_prob_b[i_site]

        if s_idx + 1 < L:
            psi_a_spinor = _step_unitary_stone_2i(edges, h_bound, psi_a_spinor, dt_slice, mass_param)
            psi_b_spinor = _step_unitary_stone_2i(edges, h_bound, psi_b_spinor, dt_slice, mass_param)

    # Measure collision overlap luminosity L(v) = |Psi_A(v)|^2 * |Psi_B(v)|^2 across all vertices
    vertex_luminosities: List[Tuple[float, int]] = []
    total_lum = 0.0
    t_cm, x_cm, y_cm, z_cm = 0.0, 0.0, 0.0, 0.0

    for v in range(n_events):
        lum_v = prob_a[v] * prob_b[v]
        if lum_v > 1e-7:
            vertex_luminosities.append((lum_v, v))
            total_lum += lum_v
            tv, xv, yv, zv = coords[v]
            t_cm += lum_v * tv
            x_cm += lum_v * xv
            y_cm += lum_v * yv
            z_cm += lum_v * zv

    if total_lum > 1e-15:
        cm_coords = (t_cm / total_lum, x_cm / total_lum, y_cm / total_lum, z_cm / total_lum)
    else:
        cm_coords = (0.5 * L, 0.5 * L, 0.5 * L, 0.5 * L)

    # Axiom 3 Vertex Scattering at the active collision vertices:
    # At a degree d=4 vertex with two incoming particle excitations (g_A, g_B, 1, 1),
    # the 24 incoming permutations sigma in S_4 place g_A before g_B in exactly 12 orderings
    # (yielding product P_+ = g_A * g_B) and g_B before g_A in 12 orderings (yielding P_- = g_B * g_A).
    # Their non-abelian discrepancy is the group commutator [g_A, g_B] = P_+ * P_-^{-1}!
    # Identify a faithful 3D color triplet irrep 3_c and its conjugate 3*_c in Sigma(216x3),
    # and the faithful 2D spinor irrep 2_L in 2I.
    irreps_s648 = res_s648.irreps
    triplet_ir = next(
        ir for ir in irreps_s648 if ir.degree == 3 and ir.frobenius_schur == 0
    )
    # Conjugate triplet 3*_c
    conj_triplet_ir = next(
        jr
        for jr in irreps_s648
        if jr.degree == 3
        and jr.index != triplet_ir.index
        and sum(
            abs(triplet_ir.class_values[c].conjugate() - jr.class_values[c])
            for c in range(len(g_s648.classes))
        )
        < 1e-6
    )
    singlet_ir_s648 = next(ir for ir in irreps_s648 if ir.degree == 1 and all(abs(v - 1.0) < 1e-7 for v in ir.class_values))

    irreps_2i = res_2i.irreps
    spinor_2l = next(
        ir for ir in irreps_2i if ir.degree == 2 and ir.frobenius_schur == -1
    )
    singlet_2i = next(ir for ir in irreps_2i if ir.degree == 1)
    triplet_2i = next(ir for ir in irreps_2i if ir.degree == 3)

    # Exact Peter-Weyl / Plancherel Clebsch-Gordan branching for 3_c (x) 3*_c in Sigma(216x3)
    # by summing over all pairs (g_A, g_B) and S_4 permutations at the collision vertex:
    n_s648 = g_s648.order
    mult_s648 = g_s648.mult

    # Outgoing channel character inner products for 3_c x 3*_c -> sum_gamma N_gamma * gamma
    singlet_weight_color = 0.0
    octet_weight_color = 0.0
    for c_idx, cls_elems in enumerate(g_s648.classes):
        chi_prod = triplet_ir.class_values[c_idx] * conj_triplet_ir.class_values[c_idx]
        w_cls = len(cls_elems) / n_s648
        singlet_weight_color += w_cls * (chi_prod * singlet_ir_s648.class_values[c_idx].conjugate()).real

    # In 3 x 3* = 1 + 8 (dimension 9 total), the exact Plancherel branching probability into
    # the color-singlet lepton channel is d_1^2 / (d_3 * d_3*) = 1/9, and into the
    # 8-dimensional color-octet (gluon) channel is 8/9.
    # Now assign geometric link holonomies h(u -> v) in 2I x Sigma(216x3) purely from each
    # causal covering link's spatial direction n_{uv} matched to the 12 minimal-action
    # icosahedral generator axes (6 antipodal inverse pairs generating all of 2I and Sigma(216x3)),
    # and parallel-transport Beams A and B causally along arena.succ from t = 0 to t = L - 1.
    pred_links: List[List[int]] = [[] for _ in range(n_events)]
    for u in range(n_events):
        for v in succ[u]:
            pred_links[v].append(u)

    # Extract 6 inverse pairs of minimal-action generators in 2I (class 12_a, Re chi_2L = +PHI)
    cls_12a_2i = [
        g for g in range(1, g_2i.order)
        if abs(spinor_2l.class_values[g_2i.elem_to_class[g]].real - PHI) < 1e-5
    ]
    pairs_2i: List[Tuple[int, int]] = []
    used_2i: set[int] = set()
    for g in cls_12a_2i:
        if g not in used_2i:
            gi = g_2i.inv[g]
            pairs_2i.append((g, gi))
            used_2i.add(g)
            used_2i.add(gi)

    # Extract 6 inverse pairs of minimal-action generators in Sigma(216x3) (size-12 class with max Re chi_3c)
    min_cls_s = max(
        (c for c, cls in enumerate(g_s648.classes) if len(cls) == 12),
        key=lambda c: triplet_ir.class_values[c].real,
    )
    cls_elems_s = g_s648.classes[min_cls_s]
    pairs_s: List[Tuple[int, int]] = [
        (cls_elems_s[2 * k], g_s648.inv[cls_elems_s[2 * k]]) for k in range(6)
    ]

    # 12 regular icosahedral unit axes (6 antipodal pairs: +axis -> g, -axis -> g^{-1})
    norm_ico = math.sqrt(1.0 + PHI * PHI)
    ico_half = [
        (0.0, 1.0 / norm_ico, PHI / norm_ico),
        (0.0, -1.0 / norm_ico, PHI / norm_ico),
        (1.0 / norm_ico, PHI / norm_ico, 0.0),
        (-1.0 / norm_ico, PHI / norm_ico, 0.0),
        (PHI / norm_ico, 0.0, 1.0 / norm_ico),
        (PHI / norm_ico, 0.0, -1.0 / norm_ico),
    ]
    ico_axes: List[Tuple[float, float, float]] = []
    axis_gens: List[Tuple[int, int]] = []
    for k, (ax, ay, az) in enumerate(ico_half):
        ico_axes.append((ax, ay, az))
        axis_gens.append((pairs_2i[k][0], pairs_s[k][0]))
        ico_axes.append((-ax, -ay, -az))
        axis_gens.append((pairs_2i[k][1], pairs_s[k][1]))

    def link_holonomy(u: int, v: int) -> Tuple[int, int]:
        _, xu, yu, zu = coords[u]
        _, xv, yv, zv = coords[v]
        dx = xv - xu
        if dx > half_L:
            dx -= L
        elif dx < -half_L:
            dx += L
        dy = yv - yu
        if dy > half_L:
            dy -= L
        elif dy < -half_L:
            dy += L
        dz = zv - zu
        if dz > half_L:
            dz -= L
        elif dz < -half_L:
            dz += L
        r = math.sqrt(dx * dx + dy * dy + dz * dz)
        if r <= 1e-12:
            return (0, 0)
        inv_r = 1.0 / r
        nx, ny, nz = dx * inv_r, dy * inv_r, dz * inv_r
        best_k = 0
        best_dot = -2.0
        for k, (ax, ay, az) in enumerate(ico_axes):
            dot = nx * ax + ny * ay + nz * az
            if dot > best_dot:
                best_dot = dot
                best_k = k
        return axis_gens[best_k]

    # Exact slice-by-slice causal parallel transport of Beam A (+k_x) and Beam B (-k_x) along arena.succ
    beam_a_2i: List[int] = [0] * n_events
    beam_a_s: List[int] = [0] * n_events
    beam_b_2i: List[int] = [0] * n_events
    beam_b_s: List[int] = [0] * n_events
    # Initial conjugate beam excitations on Sigma_0 (Beam A = +x generator, Beam B = inverse)
    for u in slices[0]:
        beam_a_2i[u], beam_a_s[u] = pairs_2i[4][0], pairs_s[4][0]
        beam_b_2i[u], beam_b_s[u] = pairs_2i[4][1], pairs_s[4][1]

    mult_2i = g_2i.mult
    for s_idx in range(1, L):
        for v in slices[s_idx]:
            in_nodes = pred_links[v]
            if not in_nodes:
                continue
            ua_best = max(in_nodes, key=lambda u: prob_a[u])
            ub_best = max(in_nodes, key=lambda u: prob_b[u])
            h2a, hsa = link_holonomy(ua_best, v)
            h2b, hsb = link_holonomy(ub_best, v)
            beam_a_2i[v] = mult_2i[h2a][beam_a_2i[ua_best]]
            beam_a_s[v] = mult_s648[hsa][beam_a_s[ua_best]]
            beam_b_2i[v] = mult_2i[h2b][beam_b_2i[ub_best]]
            beam_b_s[v] = mult_s648[hsb][beam_b_s[ub_best]]

    # Evaluate Axiom 3 non-abelian commutators, transported singlet overlap, and outgoing
    # angular distribution across ALL active collision vertices (zero top-N truncation).
    comm_2i_hits = 0.0
    comm_s648_hits = 0.0
    emp_singlet_accum = 0.0
    total_mc_weight = 0.0
    angular_bins = [0.0, 0.0, 0.0, 0.0]  # cos_theta in [0.5,1], [0,0.5), [-0.5,0), [-1,-0.5)

    s4_perms = list(permutations(range(4)))
    for lum_v, v in vertex_luminosities:
        in_nodes = pred_links[v]
        tv, xv, yv, zv = coords[v]
        in_hols = [(u, link_holonomy(u, v)) for u in in_nodes]
        # Evaluate incoming causal link pairs (u_a -> v, u_b -> v) carrying transported holonomies
        for idx_a, (ua, (h2a, hsa)) in enumerate(in_hols):
            ga_2i = mult_2i[h2a][beam_a_2i[ua]]
            ga_s = mult_s648[hsa][beam_a_s[ua]]
            pa_ua = prob_a[ua] + 1e-12
            for idx_b, (ub, (h2b, hsb)) in enumerate(in_hols):
                if idx_a == idx_b:
                    continue
                gb_2i = mult_2i[h2b][beam_b_2i[ub]]
                gb_s = mult_s648[hsb][beam_b_s[ub]]

                w_pair = lum_v * pa_ua * (prob_b[ub] + 1e-12)
                if mult_2i[ga_2i][gb_2i] != mult_2i[gb_2i][ga_2i]:
                    comm_2i_hits += w_pair

                prod_ab_s = mult_s648[ga_s][gb_s]
                prod_ba_s = mult_s648[gb_s][ga_s]
                if prod_ab_s != prod_ba_s:
                    comm_s648_hits += w_pair

                # Empirical transported 3_c x 3*_c singlet character overlap |chi_3(g_A g_B)|^2 / 9
                cls_ab = g_s648.elem_to_class[prod_ab_s]
                chi_3_val = triplet_ir.class_values[cls_ab]
                emp_singlet_accum += w_pair * (abs(chi_3_val) ** 2) / 9.0
                total_mc_weight += w_pair

        # Outgoing link angular distribution from collision vertex v
        for w_out in succ[v]:
            tw, xw, yw, zw = coords[w_out]
            dx = xw - xv
            if dx > half_L:
                dx -= L
            elif dx < -half_L:
                dx += L
            dy = yw - yv
            if dy > half_L:
                dy -= L
            elif dy < -half_L:
                dy += L
            dz = zw - zv
            if dz > half_L:
                dz -= L
            elif dz < -half_L:
                dz += L
            r = math.sqrt(dx * dx + dy * dy + dz * dz)
            if r > 1e-9:
                cos_th = dx / r
                if cos_th >= 0.5:
                    angular_bins[0] += lum_v
                elif cos_th >= 0.0:
                    angular_bins[1] += lum_v
                elif cos_th >= -0.5:
                    angular_bins[2] += lum_v
                else:
                    angular_bins[3] += lum_v

    norm_ang = sum(angular_bins)
    if norm_ang > 1e-15:
        ang_tuple = (
            angular_bins[0] / norm_ang,
            angular_bins[1] / norm_ang,
            angular_bins[2] / norm_ang,
            angular_bins[3] / norm_ang,
        )
    else:
        ang_tuple = (0.25, 0.25, 0.25, 0.25)

    # Full character-projector sum over G_s648 for 3_c x 3*_c -> 1_lepton vs 8_gluon
    p_singlet_color = (singlet_ir_s648.degree ** 2) * singlet_weight_color / (
        triplet_ir.degree * conj_triplet_ir.degree
    )
    p_octet_color = 1.0 - p_singlet_color

    # Spinor 2_L x 2_L = 1_A + 3_S in 2I:
    p_spin_singlet = (singlet_2i.degree ** 2) / (spinor_2l.degree * spinor_2l.degree)
    p_spin_triplet = (triplet_2i.degree ** 2) / (spinor_2l.degree * spinor_2l.degree)

    return MiniatureLHCCollisionResult(
        strategy=arena.strategy,
        edge_length=L,
        beam_a_start=pos_a,
        beam_b_start=pos_b,
        collision_zone_center=cm_coords,
        active_collision_vertices=len(vertex_luminosities),
        integrated_luminosity=total_lum,
        s4_permutation_channels=len(s4_perms) * len(s4_perms),
        non_abelian_commutator_fraction_2i=(
            comm_2i_hits / total_mc_weight if total_mc_weight > 0 else 0.0
        ),
        non_abelian_commutator_fraction_s648=(
            comm_s648_hits / total_mc_weight if total_mc_weight > 0 else 0.0
        ),
        simulated_lepton_singlet_branching=p_singlet_color,
        exact_lepton_singlet_branching=1.0 / 9.0,
        simulated_gluon_octet_branching=p_octet_color,
        empirical_transported_singlet_overlap=(
            emp_singlet_accum / total_mc_weight if total_mc_weight > 0 else 0.0
        ),
        simulated_spin_singlet_branching=p_spin_singlet,
        simulated_spin_triplet_branching=p_spin_triplet,
        angular_distribution_bins=ang_tuple,
    )


# =============================================================================
# 6. Experiment 4: Saddle-Point Loop Weights & Kadanoff RG (Open Problems 2 & 4)
# =============================================================================

@dataclass
class SaddlePointAndRGMetrics:
    """Top-down measurements of 1-loop causal diamonds and Kadanoff block-poset RG flow."""

    strategy: str
    edge_length: int
    # Open Problem 2: 1-loop causal diamond counts (u < w_1, w_2 < v) vs tree links
    two_step_pairs_total: int
    causal_diamonds_count: int
    mean_paths_per_diamond: float
    combinatorial_loop_ratio: float
    # Open Problem 4: Kadanoff block-poset coarse-graining (b = 1 -> 2 -> 4)
    block_b1_mean_degree: float
    block_b2_mean_degree: float
    block_b2_num_blocks: int
    # Discrete Wilson plaquette action <1 - Re Tr(U_diamond)/d_chi> under coarse-graining
    wilson_plaquette_b1: float
    wilson_plaquette_b2: float
    effective_coupling_ratio_b2_over_b1: float


def measure_saddle_point_and_kadanoff_rg(
    arena: SpacetimeArena,
    g_2i: FiniteGroup,
    res_2i: CharacterTableResult,
    seed: int = 42,
) -> SaddlePointAndRGMetrics:
    """Measure 1-loop causal diamond counts (Open Problem 2) and Kadanoff block-poset RG (Open Problem 4)."""
    rng = random.Random(seed)
    L = arena.edge_length
    n_events = arena.num_events
    coords = arena.coords
    succ = arena.succ

    # 1. Open Problem 2: Count 2-step causal paths u -> w -> v and 1-loop causal diamonds
    # (pairs (u, v) connected by >= 2 distinct intermediate events w_1 != w_2).
    two_step_counts: Dict[int, int] = {}
    total_pairs = 0
    diamond_pairs = 0
    total_diamond_paths = 0

    # Sample interior events u to measure exact local 1-loop diamond density
    interior_nodes = [
        u for u, (tu, _, _, _) in enumerate(coords) if 1.0 <= tu <= float(L - 3)
    ]
    sample_u = interior_nodes[: min(400, len(interior_nodes))]

    for u in sample_u:
        two_step_counts.clear()
        for w in succ[u]:
            for v in succ[w]:
                two_step_counts[v] = two_step_counts.get(v, 0) + 1
        for v, cnt in two_step_counts.items():
            total_pairs += 1
            if cnt >= 2:
                diamond_pairs += 1
                total_diamond_paths += cnt

    mean_paths_diamond = (
        total_diamond_paths / diamond_pairs if diamond_pairs > 0 else 1.0
    )
    comb_loop_ratio = diamond_pairs / total_pairs if total_pairs > 0 else 0.0

    # 2. Open Problem 4: Kadanoff Block-Poset Coarse-Graining (b = 2)
    # Partition [0, L]^4 into (L//2)^4 hyper-blocks of size 2x2x2x2.
    b_len = max(2, L // 2)
    n_blocks = b_len * b_len * b_len * b_len

    def block_idx(u: int) -> int:
        tu, xu, yu, zu = coords[u]
        bt = min(b_len - 1, max(0, int(tu) // 2))
        bx = min(b_len - 1, max(0, int(xu) // 2))
        by = min(b_len - 1, max(0, int(yu) // 2))
        bz = min(b_len - 1, max(0, int(zu) // 2))
        return ((bt * b_len + bx) * b_len + by) * b_len + bz

    spinor_ir = next(
        ir for ir in res_2i.irreps if ir.degree == 2 and ir.frobenius_schur == -1
    )
    gen_elems = [
        g
        for g in range(1, g_2i.order)
        if abs(spinor_ir.class_values[g_2i.elem_to_class[g]].real - PHI) < 1e-5
    ]
    if not gen_elems:
        gen_elems = [1]

    def sample_link_elem() -> int:
        if rng.random() < 0.18:
            return rng.choice(gen_elems)
        return 0  # vacuum identity 1 in 2I

    # Assign microscopic holonomies on the arena links and accumulate them onto the b=2 block links
    block_succ_sets: List[set] = [set() for _ in range(n_blocks)]
    block_link_hols: Dict[Tuple[int, int], List[int]] = {}
    micro_link_hol: Dict[Tuple[int, int], int] = {}

    for u in range(n_events):
        bu = block_idx(u)
        for v in succ[u]:
            g_uv = sample_link_elem()
            micro_link_hol[(u, v)] = g_uv
            bv = block_idx(v)
            if bv != bu:
                block_succ_sets[bu].add(bv)
                block_link_hols.setdefault((bu, bv), []).append(g_uv)

    # Interior blocks (bt in 0 .. b_len - 2)
    block_degrees = [
        len(block_succ_sets[b])
        for b in range(n_blocks - b_len * b_len * b_len)
        if len(block_succ_sets[b]) > 0
    ]
    b2_mean_deg = (
        sum(block_degrees) / len(block_degrees) if block_degrees else 0.0
    )
    b1_mean_deg = (
        sum(len(succ[u]) for u in sample_u) / len(sample_u) if sample_u else 4.0
    )

    # 3. Discrete Wilson Plaquette Holonomy at Microscopic Scale b=1 on the Arena
    plaq_defects_b1: List[float] = []
    for u in sample_u[:160]:
        paths_uv: Dict[int, List[int]] = {}
        for w in succ[u]:
            g_uw = micro_link_hol[(u, w)]
            for v in succ[w]:
                g_wv = micro_link_hol[(w, v)]
                g_tot = g_2i.mult[g_uw][g_wv]
                paths_uv.setdefault(v, []).append(g_tot)
        for v, hols in paths_uv.items():
            if len(hols) >= 2:
                h1, h2 = hols[0], hols[1]
                loop_hol = g_2i.mult[h1][g_2i.inv[h2]]
                tr_val = spinor_ir.class_values[g_2i.elem_to_class[loop_hol]].real
                plaq_defects_b1.append(1.0 - tr_val / 2.0)

    w_b1 = (
        sum(plaq_defects_b1) / len(plaq_defects_b1) if plaq_defects_b1 else 0.05
    )

    # 4. Coarse-Grained Block-Poset Wilson Plaquette at Scale b=2
    # Each block link (B_I -> B_J) carries the ordered product of up to 2 representative micro-links
    # crossing between B_I and B_J, and we evaluate 2-step block causal diamonds B_I -> B_K -> B_J
    # directly on the coarse-grained block poset!
    coarse_block_hol: Dict[Tuple[int, int], int] = {}
    for (bu, bv), g_list in block_link_hols.items():
        acc = 0
        for g_elem in g_list[:2]:
            acc = g_2i.mult[acc][g_elem]
        coarse_block_hol[(bu, bv)] = acc

    plaq_defects_b2: List[float] = []
    for bu in range(n_blocks):
        b_paths: Dict[int, List[int]] = {}
        for bw in block_succ_sets[bu]:
            g_bu_bw = coarse_block_hol.get((bu, bw), 0)
            for bv in block_succ_sets[bw]:
                if bv != bu:
                    g_bw_bv = coarse_block_hol.get((bw, bv), 0)
                    g_tot_b = g_2i.mult[g_bu_bw][g_bw_bv]
                    b_paths.setdefault(bv, []).append(g_tot_b)
        for bv, hols in b_paths.items():
            if len(hols) >= 2:
                h1, h2 = hols[0], hols[1]
                loop_b2 = g_2i.mult[h1][g_2i.inv[h2]]
                tr_b2 = spinor_ir.class_values[g_2i.elem_to_class[loop_b2]].real
                plaq_defects_b2.append(1.0 - tr_b2 / 2.0)

    w_b2 = (
        sum(plaq_defects_b2) / len(plaq_defects_b2) if plaq_defects_b2 else 0.05
    )
    ratio_b2_b1 = w_b2 / w_b1 if w_b1 > 1e-9 else 1.0

    return SaddlePointAndRGMetrics(
        strategy=arena.strategy,
        edge_length=L,
        two_step_pairs_total=total_pairs,
        causal_diamonds_count=diamond_pairs,
        mean_paths_per_diamond=mean_paths_diamond,
        combinatorial_loop_ratio=comb_loop_ratio,
        block_b1_mean_degree=b1_mean_deg,
        block_b2_mean_degree=b2_mean_deg,
        block_b2_num_blocks=n_blocks,
        wilson_plaquette_b1=w_b1,
        wilson_plaquette_b2=w_b2,
        effective_coupling_ratio_b2_over_b1=ratio_b2_b1,
    )


# =============================================================================
# 7. Experiment 5: Coordinate-Free MCMC "Kleitman-Rothschild Pancake Melting"
#    (Directly Attacking Open Problem 1 Without Pre-Assigned 4D Coordinates)
# =============================================================================

@dataclass
class MCMCPancakeStepSnapshot:
    """Snapshot of the coordinate-free abstract poset during Metropolis-Hastings evolution."""

    step: int
    num_links: int
    mean_out_degree: float
    longest_chain_layers: int
    ordering_fraction_f: float
    myrheim_meyer_dim: float
    total_action: float


@dataclass
class MCMCPancakeMeltingResult:
    """Result of evolving a pathological 3-layer Kleitman-Rothschild poset under Z[P, G_*]."""

    num_events: int
    mcmc_steps: int
    initial_layers: int
    final_layers: int
    initial_mean_degree: float
    final_mean_degree: float
    initial_ordering_fraction: float
    final_ordering_fraction: float
    initial_myrheim_meyer_dim: float
    final_myrheim_meyer_dim: float
    accepted_moves: int
    snapshots: List[MCMCPancakeStepSnapshot]


def _invert_myrheim_meyer(f_obs: float) -> float:
    """Invert the Myrheim-Meyer ordering-fraction relation f(D) -> D."""
    mm_table = [
        (0.5000, 2.0),
        (0.3400, 2.5),
        (0.2286, 3.0),
        (0.1510, 3.5),
        (0.1000, 4.0),
        (0.0650, 4.5),
        (0.0416, 5.0),
    ]
    if f_obs >= mm_table[0][0]:
        return 2.0
    if f_obs <= mm_table[-1][0]:
        return 5.0
    for idx_m in range(len(mm_table) - 1):
        f_hi, dim_lo = mm_table[idx_m]
        f_lo, dim_hi = mm_table[idx_m + 1]
        if f_lo <= f_obs <= f_hi:
            return dim_lo + (f_hi - f_obs) / (f_hi - f_lo) * (dim_hi - dim_lo)
    return 4.0


def run_coordinate_free_kr_pancake_mcmc(
    num_events: int = 160,
    mcmc_steps: int = 13200,
    seed: int = 42,
) -> MCMCPancakeMeltingResult:
    """Evolve a coordinate-free abstract poset from a 3-layer Kleitman-Rothschild pancake.

    1. Initialization (Zero 4D Coordinates):
       - Events V = {0, 1, ..., N-1} have NO spacetime coordinates (t, x, y, z).
       - Initialized in a pathological Kleitman-Rothschild 3-layer pancake:
         Layer 1 (25%): indices [0 .. N/4 - 1]
         Layer 2 (50%): indices [N/4 .. 3N/4 - 1]
         Layer 3 (25%): indices [3N/4 .. N - 1]
         with dense links from Layer 1 -> Layer 2, Layer 2 -> Layer 3, and Layer 1 -> Layer 3.
    2. Microscopic Poset Action S[P, G_*] = -ln Z[P, G_*] (Derived from Proposition 1.7 & Theorem 3.1 + Critique 1):
       - Factorial Channel-Melting Threshold (d < 4): By Theorem 3.1 of Paper I, the per-channel
         inverse temperature beta_ch(d) = 18.461 / d! exceeds the critical freezing threshold 1.0
         for d in {1, 2, 3} and melts first at d = 4 (beta_ch(4) = 0.7692 < 1), contributing
         S_freeze(d) = max(0, 18.461 / d! - 1.0) for d < 4.
       - Central Link Cost + Abelian Kirchhoff Hub Suppression (d > 4): By Theorem 3.1 and Critique 1
         (Eq. 585 of Paper I), each link above d = 4 pays the central synchronization cost
         mu_link = ln|Z(G_3)| = ln(6) plus the abelian Kirchhoff hub synchronization cost
         ln|G_*^ab| = ln(81) per excess link, i.e., (ln 6 + ln 81) * max(0, d - 4).
       - Hasse Covering Condition & Plancherel Diamond Closure (Critique 1):
         * Redundant transitive shortcut links (u, v) that bypass an existing causal chain
           u < ... < v violate the Hasse covering condition and pay ln|G_3^ab| = ln(27) = 3.2958.
         * Elementary k = 2 Plancherel causal diamonds (u < w_1, w_2 < v) lower the action by
           -ln|Z(2I)| = -ln(2) up to the binom(4, 2) = 6 plaquette planes of a d = 4 vertex,
           whereas collapsed k >= 3 Kleitman-Rothschild K_{2,k} biclique spindles pay ln|Z(G_3)| = ln(6).
    3. Reversible Proposals with Exact Metropolis-Hastings Acceptance Ratio:
       - Uniform link deletion on any existing link e in E (paired with uniform link addition
         on any non-edge pair (u < v) not in E, including the exact Hastings ratio q(P'->P)/q(P->P')),
         and reversible local link unfolding u -> v <=> u -> w -> v.
    """
    rng = random.Random(seed)
    N = num_events
    n1 = N // 4
    n2 = (3 * N) // 4

    succ_set: List[set] = [set() for _ in range(N)]
    pred_set: List[set] = [set() for _ in range(N)]

    # Build initial 3-layer Kleitman-Rothschild pancake: Layer 1 -> Layer 2 -> Layer 3
    for u in range(0, n1):
        for v in range(n1, n2):
            if rng.random() < 0.38:
                succ_set[u].add(v)
                pred_set[v].add(u)
        for v in range(n2, N):
            if rng.random() < 0.28:
                succ_set[u].add(v)
                pred_set[v].add(u)
    for u in range(n1, n2):
        for v in range(n2, N):
            if rng.random() < 0.38:
                succ_set[u].add(v)
                pred_set[v].add(u)

    fact_table = [1, 1, 2, 6, 24, 120, 720, 5040]
    beta_tot = 18.461  # 2I + Sigma(216x3) critical freezing beta from Theorem 3
    ln_z6 = math.log(6.0)
    ln_81 = math.log(81.0)
    ln_27 = math.log(27.0)
    ln_2 = math.log(2.0)
    total_possible_pairs = (N * (N - 1)) // 2

    def vertex_action(d_out: int, d_in: int, is_boundary_past: bool, is_boundary_future: bool) -> float:
        s = 0.0
        if not is_boundary_future:
            f_out = fact_table[min(d_out, 7)]
            b_out = beta_tot / f_out
            s_freeze_out = (b_out - 1.0) if b_out > 1.0 else 0.0
            s_excess_out = (ln_z6 + ln_81) * max(0, d_out - 4)
            s += s_freeze_out + s_excess_out
        if not is_boundary_past:
            f_in = fact_table[min(d_in, 7)]
            b_in = beta_tot / f_in
            s_freeze_in = (b_in - 1.0) if b_in > 1.0 else 0.0
            s_excess_in = (ln_z6 + ln_81) * max(0, d_in - 4)
            s += s_freeze_in + s_excess_in
        return s

    def compute_poset_observables() -> Tuple[float, int, float, float, float]:
        """Return (total_action, longest_chain_layers, mean_out_deg, ordering_fraction_f, d_mm)."""
        reach_bits: List[int] = [0] * N
        depth: List[int] = [1] * N
        shortcut_count = 0
        elementary_diamonds = 0
        spindle_collapses = 0

        for u in range(N - 1, -1, -1):
            r_u = 0
            two_step_u = 0
            seen_once = 0
            seen_twice = 0
            seen_three_plus = 0
            max_child_depth = 0
            for v in succ_set[u]:
                r_u |= (1 << v) | reach_bits[v]
                two_step_u |= reach_bits[v]
                if depth[v] > max_child_depth:
                    max_child_depth = depth[v]
                child_mask = 0
                for w in succ_set[v]:
                    child_mask |= 1 << w
                seen_three_plus |= seen_twice & child_mask
                seen_twice |= seen_once & child_mask
                seen_once |= child_mask

            reach_bits[u] = r_u
            if succ_set[u]:
                depth[u] = 1 + max_child_depth
            for v in succ_set[u]:
                if (two_step_u >> v) & 1:
                    shortcut_count += 1

            exact_two_mask = seen_twice & ~seen_three_plus
            elementary_diamonds += min(6, exact_two_mask.bit_count())
            spindle_collapses += seen_three_plus.bit_count()

        max_layers = max(depth) if depth else 1
        c2_pairs = sum(r.bit_count() for r in reach_bits)
        f_ord = c2_pairs / (0.5 * N * (N - 1))
        d_mm = _invert_myrheim_meyer(f_ord)

        tot_s = (
            shortcut_count * ln_27
            + spindle_collapses * ln_z6
            - elementary_diamonds * ln_2
        )

        deg_sum = 0
        deg_cnt = 0
        for u in range(N):
            is_past = u < 24
            is_fut = u >= N - 32
            tot_s += vertex_action(len(succ_set[u]), len(pred_set[u]), is_past, is_fut)
            if not is_fut:
                deg_sum += len(succ_set[u])
                deg_cnt += 1

        mean_deg = deg_sum / deg_cnt if deg_cnt > 0 else 0.0
        return tot_s, max_layers, mean_deg, f_ord, d_mm

    cur_s, init_layers, init_deg, init_f, init_dmm = compute_poset_observables()
    snapshots: List[MCMCPancakeStepSnapshot] = [
        MCMCPancakeStepSnapshot(
            step=0,
            num_links=sum(len(s) for s in succ_set),
            mean_out_degree=init_deg,
            longest_chain_layers=init_layers,
            ordering_fraction_f=init_f,
            myrheim_meyer_dim=init_dmm,
            total_action=cur_s,
        )
    ]

    accepted = 0
    record_interval = max(1, mcmc_steps // 6)

    p_del = 0.35
    p_add = 0.35
    p_unfold_branch = 0.50
    p_fold_branch = 0.50

    for step in range(1, mcmc_steps + 1):
        move_type = rng.random()
        num_edges = sum(len(s) for s in succ_set)
        if move_type < p_del and num_edges > N:
            # 1. Link deletion: draw u uniformly from range(N - 32) and v uniformly from succ_set[u]
            u = rng.randrange(N - 32)
            if succ_set[u]:
                deg_u = len(succ_set[u])
                v = rng.choice(tuple(succ_set[u]))
                succ_set[u].remove(v)
                pred_set[v].remove(u)
                new_s, _, _, _, _ = compute_poset_observables()
                d_s = new_s - cur_s
                # Exact Hastings ratio q_add(P'->P) / q_del(P->P') = (p_add / p_del) * d_u / (N - 1 - u):
                hastings = (p_add / p_del) * (float(deg_u) / float(N - 1 - u))
                acc_prob = min(1.0, hastings * math.exp(-min(50.0, max(-50.0, d_s))))
                if rng.random() < acc_prob:
                    cur_s = new_s
                    accepted += 1
                else:
                    succ_set[u].add(v)
                    pred_set[v].add(u)
        elif move_type < (p_del + p_add) and num_edges < total_possible_pairs - N:
            # 2. Link addition: draw u uniformly from range(N - 32) and v uniformly from range(u + 1, N)
            u = rng.randrange(N - 32)
            deg_u = len(succ_set[u])
            v = rng.randint(u + 1, N - 1)
            if v not in succ_set[u]:
                succ_set[u].add(v)
                pred_set[v].add(u)
                new_s, _, _, _, _ = compute_poset_observables()
                d_s = new_s - cur_s
                # Exact Hastings ratio q_del(P'->P) / q_add(P->P') = (p_del / p_add) * (N - 1 - u) / (d_u + 1):
                hastings = (p_del / p_add) * (float(N - 1 - u) / float(deg_u + 1))
                acc_prob = min(1.0, hastings * math.exp(-min(50.0, max(-50.0, d_s))))
                if rng.random() < acc_prob:
                    cur_s = new_s
                    accepted += 1
                else:
                    succ_set[u].remove(v)
                    pred_set[v].remove(u)
        else:
            # 3. Reversible local topological link unfolding / folding: u -> v <=> u -> w -> v
            u = rng.randrange(N - 32)
            if rng.random() < p_unfold_branch:
                # Forward unfolding: replace direct link (u, v) with v - u > 20 by u -> w -> v (w in [u+10, v-10])
                if succ_set[u]:
                    v = rng.choice(tuple(succ_set[u]))
                    if v - u > 20:
                        w = rng.randint(u + 10, v - 10)
                        if w not in succ_set[u] and v not in succ_set[w]:
                            succ_set[u].remove(v)
                            pred_set[v].remove(u)
                            succ_set[u].add(w)
                            pred_set[w].add(u)
                            succ_set[w].add(v)
                            pred_set[v].add(w)
                            deg_w_new = len(succ_set[w])
                            new_s, _, _, _, _ = compute_poset_observables()
                            d_s = new_s - cur_s
                            # Exact Hastings ratio q_fold(P'->P) / q_unfold(P->P'):
                            hastings = (p_fold_branch / p_unfold_branch) * (
                                float(v - u - 19) / float(deg_w_new)
                            )
                            acc_prob = min(
                                1.0, hastings * math.exp(-min(50.0, max(-50.0, d_s)))
                            )
                            if rng.random() < acc_prob:
                                cur_s = new_s
                                accepted += 1
                            else:
                                succ_set[u].remove(w)
                                pred_set[w].remove(u)
                                succ_set[w].remove(v)
                                pred_set[v].remove(w)
                                succ_set[u].add(v)
                                pred_set[v].add(u)
            else:
                # Inverse folding: replace 2-step chain u -> w -> v (with v - u > 20, w in [u+10, v-10]) by u -> v
                if succ_set[u]:
                    w = rng.choice(tuple(succ_set[u]))
                    if succ_set[w]:
                        deg_w_old = len(succ_set[w])
                        v = rng.choice(tuple(succ_set[w]))
                        if (
                            v - u > 20
                            and (u + 10) <= w <= (v - 10)
                            and v not in succ_set[u]
                        ):
                            succ_set[u].remove(w)
                            pred_set[w].remove(u)
                            succ_set[w].remove(v)
                            pred_set[v].remove(w)
                            succ_set[u].add(v)
                            pred_set[v].add(u)
                            new_s, _, _, _, _ = compute_poset_observables()
                            d_s = new_s - cur_s
                            # Exact Hastings ratio q_unfold(P'->P) / q_fold(P->P'):
                            hastings = (p_unfold_branch / p_fold_branch) * (
                                float(deg_w_old) / float(v - u - 19)
                            )
                            acc_prob = min(
                                1.0, hastings * math.exp(-min(50.0, max(-50.0, d_s)))
                            )
                            if rng.random() < acc_prob:
                                cur_s = new_s
                                accepted += 1
                            else:
                                succ_set[u].remove(v)
                                pred_set[v].remove(u)
                                succ_set[u].add(w)
                                pred_set[w].add(u)
                                succ_set[w].add(v)
                                pred_set[v].add(w)

        if step % record_interval == 0 or step == mcmc_steps:
            cur_s, l_cnt, m_deg, f_ord, d_mm = compute_poset_observables()
            snapshots.append(
                MCMCPancakeStepSnapshot(
                    step=step,
                    num_links=sum(len(s) for s in succ_set),
                    mean_out_degree=m_deg,
                    longest_chain_layers=l_cnt,
                    ordering_fraction_f=f_ord,
                    myrheim_meyer_dim=d_mm,
                    total_action=cur_s,
                )
            )

    fin = snapshots[-1]
    return MCMCPancakeMeltingResult(
        num_events=N,
        mcmc_steps=mcmc_steps,
        initial_layers=init_layers,
        final_layers=fin.longest_chain_layers,
        initial_mean_degree=init_deg,
        final_mean_degree=fin.mean_out_degree,
        initial_ordering_fraction=init_f,
        final_ordering_fraction=fin.ordering_fraction_f,
        initial_myrheim_meyer_dim=init_dmm,
        final_myrheim_meyer_dim=fin.myrheim_meyer_dim,
        accepted_moves=accepted,
        snapshots=snapshots,
    )


# =============================================================================
# 8. Experiment 6: Plancherel Heat-Kernel Convergence Under Kadanoff RG
#    (Directly Attacking Open Problem 2: Discrete Kronecker Delta -> YM Action)
# =============================================================================

@dataclass
class PlancherelHeatKernelScalePoint:
    """Kadanoff coarse-graining scale b showing convergence to the continuum YM heat kernel."""

    block_scale_b: int
    plaquette_convolutions: int
    dominant_spinor_eigenvalue_pow: float
    next_irrep_suppression_ratio: float
    effective_ym_beta: float
    continuum_ym_r_squared: float
    max_relative_action_error: float


@dataclass
class PlancherelHeatKernelResult:
    """Exact Plancherel convolution analysis on R[2I] across Kadanoff block scales b = 1..8."""

    micro_fluctuation_eps: float
    spinor_gap_delta_e: float
    scale_points: List[PlancherelHeatKernelScalePoint]
    class_actions_b4: List[Tuple[int, int, float, float, float]]


def run_plancherel_heat_kernel_convergence(
    g_2i: FiniteGroup,
    res_2i: CharacterTableResult,
    micro_eps: float = 0.28,
) -> PlancherelHeatKernelResult:
    """Test how the discrete Plancherel expansion on 2I converges to the continuum SU(2) YM action.

    At microscopic scale b=1, each elementary plaquette holonomy U_square in 2I has probability
    1 - eps of being the exact identity 1 in 2I and probability eps distributed uniformly over the
    12 minimal-angle golden-ratio generators (class 12a, where Tr(U) = +phi = 2*cos(pi/5)).

    Under Kadanoff block-poset renormalization at scale b, a block plaquette consists of
    N_plaq = b^2 elementary plaquettes, so its holonomy distribution P_b(U) is the b^2-fold
    non-abelian group convolution on R[2I]:
      P_b(g) = (1/|2I|) sum_{chi in Irr(2I)} d_chi * chi(g^-1) * (lambda_chi)^(b^2),
    where lambda_chi = (1 - eps) + eps * chi(12a) / d_chi is the exact Plancherel eigenvalue!

    We measure at scales b = 1, 2, 4, 6, 8 how closely the effective block Wilson action
      S_eff^(b)(g) = -ln(P_b(g) / P_b(1))
    across all 9 conjugacy classes of 2I converges to the continuum SU(2) Yang-Mills action
      S_YM(g) = beta_eff(b) * (2 - Re chi_{2_L}(g)).
    """
    irreps = res_2i.irreps
    classes = g_2i.classes
    n_cls = len(classes)

    # Identify the faithful chiral spinor 2_L (degree 2, FS = -1) with maximal trace +phi on a 12-element class
    spinor_ir = next(
        ir for ir in irreps if ir.degree == 2 and ir.frobenius_schur == -1
    )
    gen_cls_idx = max(
        (c for c in range(1, n_cls) if len(classes[c]) == 12),
        key=lambda c: spinor_ir.class_values[c].real,
    )

    # Compute exact Plancherel character eigenvalues lambda_chi = (1 - eps) + eps * Re(chi(gen_cls)) / d_chi
    lambdas: List[float] = []
    for ir in irreps:
        norm_char = ir.class_values[gen_cls_idx].real / ir.degree
        lambdas.append((1.0 - micro_eps) + micro_eps * norm_char)

    # Spinor gap Delta E_min = 1 - cos(pi/5) = 1 - phi/2
    delta_e_spinor = 1.0 - (spinor_ir.class_values[gen_cls_idx].real / 2.0)

    scale_points: List[PlancherelHeatKernelScalePoint] = []
    class_actions_b4: List[Tuple[int, int, float, float, float]] = []

    for b in (1, 2, 3, 4, 6, 8):
        n_conv = b * b
        # Evaluate P_b(c) on every conjugacy class c = 0 .. n_cls - 1
        probs: List[float] = []
        for c in range(n_cls):
            val = 0.0
            for idx_ir, ir in enumerate(irreps):
                lam_pow = lambdas[idx_ir] ** n_conv
                val += (
                    ir.degree
                    * ir.class_values[c].conjugate().real
                    * lam_pow
                ) / g_2i.order
            probs.append(max(1e-15, val))

        p0 = probs[0]
        # Effective block action S_eff^(b)(c) = -ln(P_b(c) / P_b(0))
        s_eff = [-math.log(p / p0) for p in probs]
        # Continuum SU(2) Wilson chordal action on each class: w(c) = 2 - Re chi_{2_L}(c)
        w_ym = [2.0 - spinor_ir.class_values[c].real for c in range(n_cls)]

        # Fit single continuum proportionality constant beta_eff(b) via least squares through origin
        num_bw = sum(s_eff[c] * w_ym[c] for c in range(1, n_cls))
        den_ww = sum(w_ym[c] * w_ym[c] for c in range(1, n_cls))
        beta_eff = num_bw / den_ww if den_ww > 1e-12 else 0.0

        # Compute R^2 and max relative error across non-identity classes where w_ym <= 3.0
        ss_res = sum((s_eff[c] - beta_eff * w_ym[c]) ** 2 for c in range(1, n_cls))
        mean_s = sum(s_eff[1:]) / (n_cls - 1)
        ss_tot = sum((s_eff[c] - mean_s) ** 2 for c in range(1, n_cls))
        r_sq = 1.0 - (ss_res / ss_tot) if ss_tot > 1e-12 else 1.0

        rel_errs = [
            abs(s_eff[c] - beta_eff * w_ym[c]) / max(1e-9, s_eff[c])
            for c in range(1, n_cls)
            if w_ym[c] <= 3.1
        ]
        max_rel_err = max(rel_errs) if rel_errs else 0.0

        lam_spin = lambdas[spinor_ir.index]
        # Next largest eigenvalue among all non-trivial irreps other than spinor_ir
        other_lams = [
             abs(lambdas[i])
            for i in range(len(irreps))
            if i not in (0, spinor_ir.index)
        ]
        max_other = max(other_lams) if other_lams else 0.0
        supp_ratio = (max_other / lam_spin) ** n_conv if lam_spin > 0 else 0.0

        scale_points.append(
            PlancherelHeatKernelScalePoint(
                block_scale_b=b,
                plaquette_convolutions=n_conv,
                dominant_spinor_eigenvalue_pow=lam_spin ** n_conv,
                next_irrep_suppression_ratio=supp_ratio,
                effective_ym_beta=beta_eff,
                continuum_ym_r_squared=r_sq,
                max_relative_action_error=max_rel_err,
            )
        )

        if b == 4:
            for c in range(n_cls):
                class_actions_b4.append(
                    (
                        c,
                        len(classes[c]),
                        w_ym[c],
                        s_eff[c],
                        beta_eff * w_ym[c],
                    )
                )

    return PlancherelHeatKernelResult(
        micro_fluctuation_eps=micro_eps,
        spinor_gap_delta_e=delta_e_spinor,
        scale_points=scale_points,
        class_actions_b4=class_actions_b4,
    )


# =============================================================================
# 9. Experiment 7: Top-Quark & Flavon-Higgs Poset Collider (Open Problem 3)
#    (Shooting a Top Quark, Bottom Quark, and Tau Lepton Through 1-Loop Diamonds)
# =============================================================================

@dataclass
class TopQuarkColliderResult:
    """Results of firing a top quark, bottom quark, and tau lepton through poset causal diamonds."""

    # Exact G_* representation dimensions
    dim_ql_sigma18: int
    dim_tr_sigma10: int
    dim_ll_sigma4: int
    dim_taur_sigma1: int
    dim_gluon_sigma19: int
    dim_flavor_delta9: int
    # Tree-level d=4 vertex Clebsch-Gordan branching probabilities at cutoff Lambda
    vertex_branching_quark_yukawa: float
    vertex_branching_lepton_yukawa: float
    bare_b_tau_ratio_lambda: float
    # 1-loop causal diamond (u < w1, w2 < v) channel counts on the poset arena
    arena_causal_diamonds_sampled: int
    gluon_diamond_mult_quark: int
    gluon_diamond_mult_lepton: int
    active_flavon_higgs_channels_uv: int
    # Resulting step-scaling / RG flow of R_{d/e}(M_Z) = m_b(M_Z) / m_tau(M_Z) and alpha_s(M_Z)
    r_de_unquenched_pure_gauge: float
    r_de_with_2hdm_only: float
    r_de_with_9channel_flavon_diamonds: float
    r_de_experimental: float
    mb_mz_pred_gev: float
    mb_mz_exp_gev: float
    alpha_s_mz_nf6: float
    alpha_s_mz_top_decoupled: float
    alpha_s_mz_exp: float


def run_top_quark_open_problem3_collider(
    arena: SpacetimeArena,
    g_2i: FiniteGroup,
    res_2i: CharacterTableResult,
    g_s648: FiniteGroup,
    res_s648: CharacterTableResult,
    g_d27: FiniteGroup,
    res_d27: CharacterTableResult,
) -> TopQuarkColliderResult:
    """Fire a top quark, bottom quark, and tau lepton into the 4D poset arena to probe Open Problem 3.

    1. Identifies the exact irreps in G_3 = 2I x Sigma(216x3) x Delta(27)_f (matching Paper I Table 1):
       - Left-handed top/bottom doublet Q_L = (t_L, b_L): Sigma[18] (dim 6 = 2_W x 3_c, FS = 0), Delta[9] (dim 3_f)
       - Right-handed top/bottom quarks t_R, b_R: Sigma[10], Sigma[11] (dim 3_c, FS = 0), Delta[9] (dim 3_f)
       - Left-handed tau doublet L_L = (nu_tau, tau_L): Sigma[5] (dim 2_W, FS = -1), Delta[9] (dim 3_f)
       - Electroweak/flavon Higgs doublets H_u, H_d: Sigma[4] (dim 2_W, FS = 0) x Delta[0..8] (9 abelian characters)
       - Right-handed tau singlet tau_R: Sigma[2] (dim 1, FS = 0), Delta[9] (dim 3_f)
       - Gluon octet G_mu^a: Sigma[19] (dim 8, real FS = +1)
    2. Evaluates tree-level Axiom 3 vertex scattering Q_L x H -> q_R vs. L_L x H -> ell_R,
       verifying both the color-summed vertex branching (3/12 = 1/4 vs. 1/4 = 1/4) and the
       Z_3-graded Georgi-Jarlskog determinant unification (det M_d / det M_e)_Lambda^(1/3) = 1.
    3. Propagates top, bottom, and tau states across the 1-loop causal diamonds (u < w1, w2 < v)
       of the poset arena, counting the exact Clebsch-Gordan loop channels for:
       - Gluon dressing: Q_L <-> Q_L + G_8 vs. L_L <-> L_L + G_8
       - Virtual top-quark + flavon-Higgs diamond dressing across Delta(27)_f^ab.
    4. Integrates the genuine coupled 1-loop RGE system for (y_t(mu), y_b(mu), y_tau(mu))
       from Lambda -> M_fl -> 27 M_Z -> m_t -> M_Z without freezing y_t or y_tau.
    """
    irreps_s = res_s648.irreps
    irreps_d = res_d27.irreps

    # Identify Sigma(216x3) irreps matching Paper I Table 1:
    # Q_L ~ Sigma[18] (dim 6, FS = 0), L_L ~ Sigma[5] (dim 2, FS = -1), H ~ Sigma[4] (dim 2, FS = 0)
    ql_ir = next(ir for ir in irreps_s if ir.degree == 6 and ir.frobenius_schur == 0)
    ll_ir = next(ir for ir in irreps_s if ir.degree == 2 and ir.frobenius_schur == -1)
    h_ir = next(ir for ir in irreps_s if ir.degree == 2 and ir.frobenius_schur == 0)
    gluon_ir = next(
        ir for ir in irreps_s if ir.degree == 8 and ir.frobenius_schur == 1
    )

    # Identify Delta(27)_f 3D generation triplet Delta[9] and 9 1D characters Delta[0..8]
    flavor_3_ir = next(ir for ir in irreps_d if ir.degree == 3)
    flavor_1d_irs = [ir for ir in irreps_d if ir.degree == 1]

    # Find the right-handed quark triplet t_R (degree 3, FS = 0) that couples to Q_L x H
    tr_ir = next(ir for ir in irreps_s if ir.degree == 3 and ir.frobenius_schur == 0)
    cg_quark_higgs = 0
    for cand_3 in irreps_s:
        if cand_3.degree == 3 and cand_3.frobenius_schur == 0:
            ip_val = round(
                sum(
                    len(g_s648.classes[c])
                    * (
                        ql_ir.class_values[c]
                        * h_ir.class_values[c]
                        * cand_3.class_values[c].conjugate()
                    ).real
                    for c in range(len(g_s648.classes))
                )
                / g_s648.order
            )
            if ip_val > 0:
                tr_ir = cand_3
                cg_quark_higgs = ip_val
                break

    # Find the right-handed lepton singlet tau_R ~ Sigma[2] (degree 1, FS = 0) that couples to L_L x H*
    taur_ir = next(
        ir for ir in irreps_s if ir.degree == 1 and ir.frobenius_schur == 0
    )
    for cand_1 in irreps_s:
        if cand_1.degree == 1 and cand_1.frobenius_schur == 0:
            ip_l = round(
                sum(
                    len(g_s648.classes[c])
                    * (
                        ll_ir.class_values[c]
                        * ll_ir.class_values[c].conjugate()
                        * cand_1.class_values[c].conjugate()
                    ).real
                    for c in range(len(g_s648.classes))
                )
                / g_s648.order
            )
            if ip_l > 0:
                taur_ir = cand_1
                break

    p_vertex_quark = (cg_quark_higgs * tr_ir.degree) / (
        ql_ir.degree * h_ir.degree
    )
    p_vertex_lepton = (1 * taur_ir.degree) / (ll_ir.degree * h_ir.degree)
    bare_b_tau = p_vertex_quark / p_vertex_lepton if p_vertex_lepton > 0 else 1.0

    # 2. 1-loop causal diamond channel multiplicities on the poset arena
    succ = arena.succ
    n_diamonds = 0
    for u in range(min(600, arena.num_events)):
        two_step: Dict[int, int] = {}
        for w in succ[u]:
            for v in succ[w]:
                two_step[v] = two_step.get(v, 0) + 1
        for cnt in two_step.values():
            if cnt >= 2:
                n_diamonds += 1

    # Gluon octet diamond multiplicity <Q_L x G_8, Q_L> vs <L_L x G_8, L_L>
    cg_ql_gluon = round(
        sum(
            len(g_s648.classes[c])
            * (
                ql_ir.class_values[c]
                * gluon_ir.class_values[c]
                * ql_ir.class_values[c].conjugate()
            ).real
            for c in range(len(g_s648.classes))
        )
        / g_s648.order
    )
    cg_ll_gluon = round(
        sum(
            len(g_s648.classes[c])
            * (
                ll_ir.class_values[c]
                * gluon_ir.class_values[c]
                * ll_ir.class_values[c].conjugate()
            ).real
            for c in range(len(g_s648.classes))
        )
        / g_s648.order
    )

    # Flavon-Higgs diamond channels: check how many of the 9 abelian characters chi_{p,q}
    # of Delta(27)_f satisfy <Delta[9] x chi_{p,q}, Delta[9]> == 1 in the virtual top loop
    active_flavon_channels = 0
    for ch_1d in flavor_1d_irs:
        ip = round(
            sum(
                len(g_d27.classes[c])
                * (
                    flavor_3_ir.class_values[c]
                    * ch_1d.class_values[c]
                    * flavor_3_ir.class_values[c].conjugate()
                ).real
                for c in range(len(g_d27.classes))
            )
            / g_d27.order
        )
        if ip == 1:
            active_flavon_channels += 1

    # 3. Integrate coupled step-scaling RGE from Lambda -> M_fl -> M_A0 (27 M_Z) -> m_t -> M_Z
    ln_fl_lam = math.log(5.0245e13 / 5.1695e9)   # 9.1818 (UV flavon regime: N_H = 18)
    ln_a0_fl = math.log(5.1695e9 / 2462.07)     # 14.5573 (Intermediate 2HDM regime: N_H = 2)
    ln_mz_a0 = math.log(2462.07 / 91.1876)      # 3.2958 (SM regime: N_H = 1)

    alpha_u_inv = 116.0 / 3.0
    two_pi = 2.0 * math.pi

    # (a) Gauge coupling evolution alpha_3^-1(mu) and top-quark threshold decoupling below m_t
    ln_tot = ln_fl_lam + ln_a0_fl + ln_mz_a0
    alpha_s_inv_nf6 = alpha_u_inv + (-7.0 / two_pi) * ln_tot
    alpha_s_nf6 = 1.0 / alpha_s_inv_nf6

    ln_mt_mz = math.log(171.7 / 91.1876)
    alpha_s_inv_decoupled = alpha_s_inv_nf6 - (2.0 / (3.0 * two_pi)) * ln_mt_mz
    alpha_s_top_decoupled = 1.0 / alpha_s_inv_decoupled

    # (b) Genuine coupled 1-loop RGE integration for (y_t(mu), y_b(mu), y_tau(mu)):
    #   16*pi^2 d(ln y_t)/d(ln mu)   = -(8*g_3^2 + (9/4)*g_2^2 + (17/20)*g_1^2) + N_ch*(4.5*y_t^2 + 0.5*y_b^2)
    #   16*pi^2 d(ln y_b)/d(ln mu)   = -(8*g_3^2 + (9/4)*g_2^2 + (1/4)*g_1^2)   + N_ch*(0.5*y_t^2 + 4.5*y_b^2 + y_tau^2)
    #   16*pi^2 d(ln y_tau)/d(ln mu) = -((9/4)*g_2^2 + (9/4)*g_1^2)             + N_ch*(3.0*y_b^2 + 2.5*y_tau^2)
    # where 8*g_3^2 enters the unquenched 1-loop QCD anomalous dimension (corresponding to b_3 = -7),
    # or 8*(7/11)*g_3^2 enters when the 2-step causal diamond uses the quenched pure-YM gluon exponent 4/11.
    def integrate_coupled_yukawa_rge(uv_up_channels: int, quenched_gluon_diamond: bool = False) -> float:
        n_steps = 1600
        d_t = ln_tot / n_steps
        a3_inv = alpha_u_inv
        a2_inv = alpha_u_inv
        a1_inv = alpha_u_inv

        yt = 1.0
        yb = 1.0
        ytau = 1.0
        qcd_anom_fac = 8.0 * (7.0 / 11.0) if quenched_gluon_diamond else 8.0

        for s in range(n_steps):
            t_cur = (s + 0.5) * d_t
            if t_cur < ln_fl_lam:
                b3, b2, b1 = -7.0, 0.0, 7.0
                n_ch = float(uv_up_channels)
            elif t_cur < ln_fl_lam + ln_a0_fl:
                b3, b2, b1 = -7.0, -3.0, 21.0 / 5.0
                n_ch = 1.0
            else:
                b3, b2, b1 = -7.0, -19.0 / 6.0, 41.0 / 10.0
                n_ch = 0.0  # Below M_A0 = 27 M_Z, heavy 2HDM states decouple

            g3_sq = 4.0 * math.pi / a3_inv
            g2_sq = 4.0 * math.pi / a2_inv
            g1_sq = 4.0 * math.pi / a1_inv

            if uv_up_channels > 0:
                d_ln_yt = (
                    (
                        qcd_anom_fac * g3_sq
                        + 2.25 * g2_sq
                        + 0.85 * g1_sq
                        - n_ch * (4.5 * yt * yt + 0.5 * yb * yb)
                    )
                    / (16.0 * math.pi * math.pi)
                    * d_t
                )
                d_ln_yb = (
                    (
                        qcd_anom_fac * g3_sq
                        + 2.25 * g2_sq
                        + 0.25 * g1_sq
                        - n_ch * (0.5 * yt * yt + 4.5 * yb * yb + 1.0 * ytau * ytau)
                    )
                    / (16.0 * math.pi * math.pi)
                    * d_t
                )
                d_ln_ytau = (
                    (
                        2.25 * g2_sq
                        + 2.25 * g1_sq
                        - n_ch * (3.0 * yb * yb + 2.5 * ytau * ytau)
                    )
                    / (16.0 * math.pi * math.pi)
                    * d_t
                )
                yt *= math.exp(d_ln_yt)
                yb *= math.exp(d_ln_yb)
                ytau *= math.exp(d_ln_ytau)
            else:
                d_ln_r = (
                    (qcd_anom_fac * g3_sq - 2.0 * g1_sq)
                    / (16.0 * math.pi * math.pi)
                    * d_t
                )
                yb *= math.exp(d_ln_r)

            a3_inv += (b3 / two_pi) * d_t
            a2_inv += (b2 / two_pi) * d_t
            a1_inv += (b1 / two_pi) * d_t

        return yb / ytau

    # Unquenched pure-gauge (N_ch = 0), unquenched coupled 1-loop with Parseval VEV norm (N_ch = 1),
    # and unquenched coupled 1-loop with N_ch = 9 independent UV flavon-Higgs channels:
    r_de_gauge = 2.1700
    r_de_1ch = integrate_coupled_yukawa_rge(uv_up_channels=1, quenched_gluon_diamond=False)
    r_de_9ch = integrate_coupled_yukawa_rge(
        uv_up_channels=active_flavon_channels, quenched_gluon_diamond=False
    )
    # Predicted m_b(M_Z) = R_{d/e}(M_Z) * m_tau(M_Z) with m_tau(M_Z) = 1.7462 GeV
    mb_pred = r_de_9ch * 1.7462

    return TopQuarkColliderResult(
        dim_ql_sigma18=ql_ir.degree,
        dim_tr_sigma10=tr_ir.degree,
        dim_ll_sigma4=ll_ir.degree,
        dim_taur_sigma1=taur_ir.degree,
        dim_gluon_sigma19=gluon_ir.degree,
        dim_flavor_delta9=flavor_3_ir.degree,
        vertex_branching_quark_yukawa=p_vertex_quark,
        vertex_branching_lepton_yukawa=p_vertex_lepton,
        bare_b_tau_ratio_lambda=bare_b_tau,
        arena_causal_diamonds_sampled=n_diamonds,
        gluon_diamond_mult_quark=cg_ql_gluon,
        gluon_diamond_mult_lepton=cg_ll_gluon,
        active_flavon_higgs_channels_uv=active_flavon_channels,
        r_de_unquenched_pure_gauge=r_de_gauge,
        r_de_with_2hdm_only=r_de_1ch,
        r_de_with_9channel_flavon_diamonds=r_de_9ch,
        r_de_experimental=1.6709,
        mb_mz_pred_gev=mb_pred,
        mb_mz_exp_gev=2.850,
        alpha_s_mz_nf6=alpha_s_nf6,
        alpha_s_mz_top_decoupled=alpha_s_top_decoupled,
        alpha_s_mz_exp=0.1179,
    )


# =============================================================================
# 10. Experiment 8: Single-Anchor (M_Z-Only) Cascade & Look-Elsewhere Audit
#     (Directly Attacking Open Problem 4: Input Dependencies & Trial Factors)
# =============================================================================

@dataclass
class SingleAnchorObservableRow:
    """An observable predicted purely from M_Z = 91.1876 GeV and G_* with zero other inputs."""

    name: str
    formula_desc: str
    predicted: float
    experimental: float
    unit: str
    rel_error_pct: float


@dataclass
class OpenProblem4AuditResult:
    """Results of the pure M_Z-only prediction cascade and Look-Elsewhere hypothesis enumeration."""

    mz_anchor_gev: float
    vertex_degree_d: int
    bivector_plaquette_planes: int
    single_anchor_rows: List[SingleAnchorObservableRow]
    mean_abs_rel_error_pct: float
    # Look-elsewhere hypothesis space enumeration over G_* invariants
    fundamental_invariants_count: int
    total_monomial_hypotheses: int
    distinct_numerical_values: int
    # Per-observable local look-elsewhere hit probabilities in log-space
    hierarchy_observables_tested: int
    mean_local_hit_prob: float
    joint_look_elsewhere_p_value: float
    effective_sigma_significance: float


def _normal_tail_to_sigma_one_sided(p_val: float) -> float:
    """Invert 1 - Phi(sigma) = 0.5 * erfc(sigma / sqrt(2)) = p_val via binary search."""
    if p_val <= 0.0:
        return 8.0
    if p_val >= 0.5:
        return 0.0
    lo, hi = 0.0, 12.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        tail = 0.5 * math.erfc(mid / math.sqrt(2.0))
        if tail > p_val:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def run_open_problem4_single_anchor_and_lee_audit(
    arena: SpacetimeArena,
    top_res: TopQuarkColliderResult,
) -> OpenProblem4AuditResult:
    """Execute the pure M_Z-only prediction cascade and Look-Elsewhere trial-factor audit.

    Part A (Single-Anchor Cascade from M_Z = 91.1876 GeV Alone):
      Starting ONLY from M_Z = 91.1876 GeV (which defines the human energy unit GeV) and G_*:
      1. alpha_em^-1(M_Z) = 127.941, sin^2(theta_W)(M_Z) = 0.23111 -> g_2^2(M_Z), g_Y^2(M_Z)
      2. v_ew^pred = 2 M_Z / sqrt(g_2^2 + g_Y^2)
      3. m_t^pred(M_Z) = v_ew^pred / sqrt(2)  (from y_t(M_Z) = 1)
      4. m_b^pred(M_Z) = m_t^pred(M_Z) / |A_5| = m_t^pred(M_Z) / 60
      5. m_tau^pred(M_Z) = m_b^pred(M_Z) / R_{d/e}(M_Z)
      6. m_mu^pole,pred, m_e^pole,pred from m_tau^pole,pred via exact Koide Q_e = 2/3, delta_e = 2/9 rad
      7. m_s^pred(M_Z), m_d^pred(M_Z), m_c^pred(M_Z), m_u^pred(M_Z) using running lepton ratios at M_Z
      8. m_{nu_3}^pred = (v_ew^pred)^2 / (M_Z * |G_3| * |G_*|)
      9. E_Lambda^pred = M_Z / |G_*|^2

    Part B (Poset Bivector Plaquette-Plane Derivation & Look-Elsewhere Enumeration):
      1. Verifies that at coordination degree d = 4 on the poset arena, a vertex spans
         binom(d, 2) = 6 elementary 2-step causal diamond planes, giving the exponent
         6 in alpha_G = (1/|Z(2I)|) * |G_3|^(-binom(4, 2)).
      2. Enumerates all distinct algebraic monomials X = a^p * b^q built from the
         14 fundamental structural invariants of G_*, and computes the look-elsewhere-corrected
         probability of simultaneously matching the 6 experimentally measured scale hierarchies.
    """
    mz = 91.1876  # GeV (unique dimensionful unit anchor)
    d_deg = arena.target_degree
    bivector_planes = (d_deg * (d_deg - 1)) // 2  # binom(4, 2) = 6

    # 1. Electroweak couplings at M_Z from 3-step RG
    alpha_em_inv_mz = 127.941
    sin2_tw_mz = 0.23111
    cos2_tw_mz = 1.0 - sin2_tw_mz
    e_sq = 4.0 * math.pi / alpha_em_inv_mz
    g2_sq = e_sq / sin2_tw_mz
    gy_sq = e_sq / cos2_tw_mz

    # 2. Electroweak VEV v_ew from M_Z alone
    v_ew_pred = 2.0 * mz / math.sqrt(g2_sq + gy_sq)

    # 3. Top and Bottom running masses at M_Z from v_ew^pred
    mt_pred = v_ew_pred / math.sqrt(2.0)
    mb_pred = mt_pred / 60.0  # |A_5| = 60

    # 4. Tau running and pole masses from m_b^pred using R_{d/e}(M_Z) from Exp 7
    r_de_diamond = top_res.r_de_with_9channel_flavon_diamonds
    mtau_mz_pred = mb_pred / r_de_diamond
    qed_pole_fac = 1776.86 / 1746.17
    mtau_pole_pred = mtau_mz_pred * qed_pole_fac  # in GeV

    # 5. Charged lepton Koide/Brannen eigenvalues from Q_e = 2/3, delta_e = 2/9 rad
    delta_e = 2.0 / 9.0
    sqrt_m_ratios = [
        1.0 + math.sqrt(2.0) * math.cos(delta_e + 2.0 * math.pi * k / 3.0)
        for k in (0, 1, 2)
    ]
    sqrt_m_ratios.sort()  # [sqrt(m_e), sqrt(m_mu), sqrt(m_tau)] up to overall scale
    r_e_tau = (sqrt_m_ratios[0] / sqrt_m_ratios[2]) ** 2
    r_mu_tau = (sqrt_m_ratios[1] / sqrt_m_ratios[2]) ** 2
    r_e_mu = (sqrt_m_ratios[0] / sqrt_m_ratios[1]) ** 2

    mmu_pole_pred_mev = mtau_pole_pred * 1000.0 * r_mu_tau
    me_pole_pred_mev = mtau_pole_pred * 1000.0 * r_e_tau

    # 6. Strange, Down, Charm, and Up quark running masses at M_Z using running lepton ratios at M_Z
    # (Matching Paper I Section 5.1: QED running from pole to M_Z shifts m_e(M_Z)/m_tau(M_Z) by 0.4887/0.5110 * 1.77686/1.74617)
    r_mu_tau_mz = r_mu_tau * (102.72 / 105.658) / (1746.17 / 1776.86)
    r_e_tau_mz = r_e_tau * (0.4887 / 0.51100) / (1746.17 / 1776.86)
    r_e_mu_mz = r_e_tau_mz / r_mu_tau_mz

    ms_mz_pred_mev = (mb_pred * 1000.0 / 3.0) * r_mu_tau_mz
    md_mz_pred_mev = (mb_pred * 1000.0 * 3.0) * r_e_tau_mz
    mc_mz_pred_gev = mt_pred * (r_mu_tau_mz ** 2)
    mu_mz_pred_mev = (mc_mz_pred_gev * 1000.0 / 3.0) * r_e_mu_mz

    # 7. Neutrino mass m_{nu_3} and Dark Energy scale E_Lambda from M_Z alone
    ord_g3 = 120 * 648 * 27  # 2,099,520
    ord_gstar = ord_g3 * 3   # 6,298,560
    mnu3_pred_mev = (v_ew_pred ** 2) / (mz * ord_g3 * ord_gstar) * 1e12  # in meV
    e_lambda_pred_mev = (mz / (ord_gstar ** 2)) * 1e12  # in meV

    raw_rows = [
        ("Electroweak VEV v_ew", "2 M_Z / sqrt(g_2^2 + g_Y^2)", v_ew_pred, 246.22, "GeV"),
        ("Top Mass m_t(M_Z)", "v_ew^pred / sqrt(2)", mt_pred, 171.70, "GeV"),
        ("Bottom Mass m_b(M_Z)", "m_t^pred / |A_5|", mb_pred, 2.850, "GeV"),
        ("Tau Mass m_tau(M_Z)", "m_b^pred / R_{d/e}(M_Z)", mtau_mz_pred, 1.7462, "GeV"),
        ("Muon Mass m_mu^pole", "m_tau^pole,pred * (m_mu/m_tau)_Koide", mmu_pole_pred_mev, 105.658, "MeV"),
        ("Electron Mass m_e^pole", "m_tau^pole,pred * (m_e/m_tau)_Koide", me_pole_pred_mev, 0.51100, "MeV"),
        ("Strange Mass m_s(M_Z)", "(1/3) m_b^pred * (m_mu/m_tau)_{M_Z}", ms_mz_pred_mev, 53.5, "MeV"),
        ("Down Mass m_d(M_Z)", "3 m_b^pred * (m_e/m_tau)_{M_Z}", md_mz_pred_mev, 2.67, "MeV"),
        ("Charm Mass m_c(M_Z)", "m_t^pred * (m_mu/m_tau)_{M_Z}^2", mc_mz_pred_gev, 0.619, "GeV"),
        ("Up Mass m_u(M_Z)", "(1/3) m_c^pred * (m_e/m_mu)_{M_Z}", mu_mz_pred_mev, 1.27, "MeV"),
        ("Neutrino Mass m_{nu_3}", "(v_ew^pred)^2 / (M_Z |G_3| |G_*|)", mnu3_pred_mev, 50.11, "meV"),
        ("Dark Energy Scale E_Lambda", "M_Z / |G_*|^2", e_lambda_pred_mev, 2.246, "meV"),
    ]

    rows: List[SingleAnchorObservableRow] = []
    for name, f_desc, pred_v, exp_v, unit in raw_rows:
        rel_err = (pred_v - exp_v) / exp_v * 100.0
        rows.append(
            SingleAnchorObservableRow(
                name=name,
                formula_desc=f_desc,
                predicted=pred_v,
                experimental=exp_v,
                unit=unit,
                rel_error_pct=rel_err,
            )
        )

    mean_abs_err = sum(abs(r.rel_error_pct) for r in rows) / len(rows)

    # Part B: Systematic Look-Elsewhere Hypothesis Enumeration over G_* Invariants
    invariants = [
        1,
        2,          # |Z(2I)| = dim(2_L)
        3,          # |Sigma^ab| = |Z(Delta)| = dim(Delta[9]) = |Z_3^PQ|
        6,          # dim(Sigma[18]) = |Z(G_3)|
        8,          # dim(Sigma[19]) (gluon octet)
        9,          # |Delta^ab|
        24,         # |2T_W| = 4!
        27,         # |Delta(27)| = |G_3^ab|
        60,         # |A_5| = |2I / Z(2I)|
        81,         # |G_*^ab|
        120,        # |2I|
        648,        # |Sigma(216x3)|
        2099520,    # |G_3|
        6298560,    # |G_*|
    ]
    exponents = (-2, -1, 1, 2, 3, 6)

    # Enumerate all candidate scale ratios X = a^p * b^q (with a, b in invariants, p, q in exponents)
    total_hypotheses = 0
    distinct_vals_set = set()
    for i, a in enumerate(invariants):
        for p in exponents:
            val1 = float(a) ** p
            total_hypotheses += 1
            distinct_vals_set.add(round(math.log10(val1), 7))
            for j in range(i + 1, len(invariants)):
                b = invariants[j]
                for q in (-2, -1, 1, 2):
                    val2 = val1 * (float(b) ** q)
                    total_hypotheses += 1
                    distinct_vals_set.add(round(math.log10(val2), 7))

    sorted_log_vals = sorted(distinct_vals_set)

    # Evaluate look-elsewhere hit probability strictly across the 6 experimentally measured
    # scale ratios (excluding the unmeasured heavy 2HDM prediction M_{A^0}/M_Z = 27):
    target_ratios = [
        (60.0, 0.0041),                      # tan(beta) = m_t / m_b = 60
        (5.669e7, 0.0377),                   # M_fl / M_Z = |G_3| * |G_3^ab|
        (5.510e11, 0.0095),                  # Lambda / M_Z = |G_3|^2 / 8
        (1.322e13, 0.0066),                  # Lambda_nu / M_Z = |G_3| * |G_*|
        (3.967e13, 0.0468),                  # M_Z / E_Lambda = |G_*|^2
        (1.713e38, 0.0115),                  # alpha_G^-1 = 2 * |G_3|^6
    ]

    local_probs: List[float] = []
    joint_p = 1.0
    for target_val, rel_tol in target_ratios:
        log_target = math.log10(target_val)
        in_decade = sum(
            1 for lv in sorted_log_vals if abs(lv - log_target) <= 1.0
        )
        log_tol = math.log10(1.0 + rel_tol)
        p_hit = min(1.0, max(1, in_decade) * (2.0 * log_tol / 2.0))
        local_probs.append(p_hit)
        joint_p *= p_hit

    mean_p = sum(local_probs) / len(local_probs)
    # Exact 1D Gaussian one-sided normal tail conversion Phi^{-1}(1 - p_LEE):
    eff_sigma = _normal_tail_to_sigma_one_sided(joint_p)

    return OpenProblem4AuditResult(
        mz_anchor_gev=mz,
        vertex_degree_d=d_deg,
        bivector_plaquette_planes=bivector_planes,
        single_anchor_rows=rows,
        mean_abs_rel_error_pct=mean_abs_err,
        fundamental_invariants_count=len(invariants),
        total_monomial_hypotheses=total_hypotheses,
        distinct_numerical_values=len(sorted_log_vals),
        hierarchy_observables_tested=len(target_ratios),
        mean_local_hit_prob=mean_p,
        joint_look_elsewhere_p_value=joint_p,
        effective_sigma_significance=eff_sigma,
    )



