"""Discrete Einstein-Cartan, Palatini-Regge, and Spin-Foam Gravity primitives on (P, G_*, Z, <_Z).

Zero-dependency Python 3 module supporting Companion Paper VI:
- Exact 120-element binary icosahedral group 2I subset SU(2) and its conjugacy shells
- Discrete Cartan soldering X_e and self-dual Plebanski bivectors Sigma_square
- Exact discrete Bianchi identity on 2I-decorated 3-cubes
- 2I spin-2 graviton intertwiner & 6j equivalence (unitary 5-design up to sum j_i <= 5)
- 3D discrete 2I 12_a-shell vs. cubic-lattice Poisson solver (pure-Python 3D radix-2 FFT)
- Discrete weak-field null-ray (30_a) gravitational lensing and PPN gamma extraction
- Analytical Peierls free-energy bound and reversible MCMC melting against KR pancakes
"""

from __future__ import annotations

import cmath
import math
import random
from typing import Dict, List, Sequence, Tuple

PHI = (1.0 + math.sqrt(5.0)) / 2.0


# ---------------------------------------------------------------------------
# 1. Binary Icosahedral Group 2I subset SU(2) (120 unit quaternions)
# ---------------------------------------------------------------------------

def q_mul(
    a: Tuple[float, float, float, float],
    b: Tuple[float, float, float, float],
) -> Tuple[float, float, float, float]:
    w1, x1, y1, z1 = a
    w2, x2, y2, z2 = b
    return (
        w1 * w2 - x1 * x2 - y1 * y2 - z1 * z2,
        w1 * x2 + x1 * w2 + y1 * z2 - z1 * y2,
        w1 * y2 - x1 * z2 + y1 * w2 + z1 * x2,
        w1 * z2 + x1 * y2 - y1 * x2 + z1 * w2,
    )


def q_inv(a: Tuple[float, float, float, float]) -> Tuple[float, float, float, float]:
    return (a[0], -a[1], -a[2], -a[3])


def q_to_su2(q: Tuple[float, float, float, float]) -> List[List[complex]]:
    """Map unit quaternion (h0, hx, hy, hz) -> h0*I2 - i*(h_vec . sigma) in SU(2)."""
    w, x, y, z = q
    return [
        [complex(w, -z), complex(-y, -x)],
        [complex(y, -x), complex(w, z)],
    ]


def build_2i_quaternions() -> List[Tuple[float, float, float, float]]:
    """Construct all 120 unit quaternions of 2I subset SU(2) (vertices of 600-cell)."""
    qs: List[Tuple[float, float, float, float]] = []
    # 8 axis vertices
    for i in range(4):
        for s in (-1.0, 1.0):
            v = [0.0, 0.0, 0.0, 0.0]
            v[i] = s
            qs.append((v[0], v[1], v[2], v[3]))
    # 16 half-integer vertices
    for s0 in (-0.5, 0.5):
        for s1 in (-0.5, 0.5):
            for s2 in (-0.5, 0.5):
                for s3 in (-0.5, 0.5):
                    qs.append((s0, s1, s2, s3))
    # 96 golden-ratio even permutations of (0, +-1/2, +-phi/2, +-1/(2*phi))
    even_perms = [
        (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2),
        (1, 0, 3, 2), (1, 2, 0, 3), (1, 3, 2, 0),
        (2, 0, 1, 3), (2, 1, 3, 0), (2, 3, 0, 1),
        (3, 0, 2, 1), (3, 1, 0, 2), (3, 2, 1, 0),
    ]
    a, b, c = 0.5, 0.5 * PHI, 0.5 / PHI
    for p in even_perms:
        for sa in (-1.0, 1.0):
            for sb in (-1.0, 1.0):
                for sc in (-1.0, 1.0):
                    base = (0.0, sa * a, sb * b, sc * c)
                    qs.append((base[p[0]], base[p[1]], base[p[2]], base[p[3]]))
    assert len(qs) == 120
    return qs


def classify_2i_shells(
    qs: Sequence[Tuple[float, float, float, float]],
) -> Dict[str, List[Tuple[float, float, float, float]]]:
    """Partition the 120 elements of 2I into its 9 conjugacy classes."""
    classes: Dict[str, List[Tuple[float, float, float, float]]] = {
        "1_a": [], "1_b": [],
        "12_a": [], "12_b": [], "12_c": [], "12_d": [],
        "20_a": [], "20_b": [], "30_a": [],
    }
    for q in qs:
        w = q[0]
        if abs(w - 1.0) < 1e-9:
            classes["1_a"].append(q)
        elif abs(w + 1.0) < 1e-9:
            classes["1_b"].append(q)
        elif abs(w - 0.5 * PHI) < 1e-9:
            classes["12_a"].append(q)
        elif abs(w + 0.5 * PHI) < 1e-9:
            classes["12_c"].append(q)
        elif abs(w - 0.5 / PHI) < 1e-9:
            classes["12_b"].append(q)
        elif abs(w + 0.5 / PHI) < 1e-9:
            classes["12_d"].append(q)
        elif abs(w - 0.5) < 1e-9:
            classes["20_a"].append(q)
        elif abs(w + 0.5) < 1e-9:
            classes["20_b"].append(q)
        elif abs(w) < 1e-9:
            classes["30_a"].append(q)
        else:
            raise ValueError(f"Unexpected quaternion trace w={w}")
    return classes


def unit_directions_from_class(
    cls_qs: Sequence[Tuple[float, float, float, float]],
) -> List[Tuple[float, float, float]]:
    """Extract normalized 3D spatial unit vectors n_hat from a non-central 2I class."""
    dirs: List[Tuple[float, float, float]] = []
    for q in cls_qs:
        r = math.sqrt(q[1] * q[1] + q[2] * q[2] + q[3] * q[3])
        if r > 1e-12:
            dirs.append((q[1] / r, q[2] / r, q[3] / r))
    return dirs


# ---------------------------------------------------------------------------
# 2. Cartan Soldering, Self-Dual Plebanski Bivectors, & Palatini-Regge Action
# ---------------------------------------------------------------------------

def mat2_mul(a: List[List[complex]], b: List[List[complex]]) -> List[List[complex]]:
    return [
        [a[0][0] * b[0][0] + a[0][1] * b[1][0], a[0][0] * b[0][1] + a[0][1] * b[1][1]],
        [a[1][0] * b[0][0] + a[1][1] * b[1][0], a[1][0] * b[0][1] + a[1][1] * b[1][1]],
    ]


def mat2_tr(a: List[List[complex]]) -> complex:
    return a[0][0] + a[1][1]


def cartan_soldering_matrix(
    q: Tuple[float, float, float, float], ell: float = 1.0, parity_bar: bool = False
) -> List[List[complex]]:
    """Return X_e = ell*(I2 + h_vec.sigma) or X_bar_e = ell*(I2 - h_vec.sigma)."""
    s = -1.0 if parity_bar else 1.0
    hx, hy, hz = s * q[1], s * q[2], s * q[3]
    return [
        [complex(ell * (1.0 + hz), 0.0), complex(ell * hx, -ell * hy)],
        [complex(ell * hx, ell * hy), complex(ell * (1.0 - hz), 0.0)],
    ]


def plebanski_bivector(
    q1: Tuple[float, float, float, float],
    q2: Tuple[float, float, float, float],
    ell: float = 1.0,
) -> List[List[complex]]:
    """Self-dual bivector Sigma_square = (1/4)*(X_1 Xbar_2 - X_2 Xbar_1)."""
    x1 = cartan_soldering_matrix(q1, ell, parity_bar=False)
    xb1 = cartan_soldering_matrix(q1, ell, parity_bar=True)
    x2 = cartan_soldering_matrix(q2, ell, parity_bar=False)
    xb2 = cartan_soldering_matrix(q2, ell, parity_bar=True)
    p1 = mat2_mul(x1, xb2)
    p2 = mat2_mul(x2, xb1)
    return [
        [0.25 * (p1[0][0] - p2[0][0]), 0.25 * (p1[0][1] - p2[0][1])],
        [0.25 * (p1[1][0] - p2[1][0]), 0.25 * (p1[1][1] - p2[1][1])],
    ]


def spatial_bivector(
    q1: Tuple[float, float, float, float],
    q2: Tuple[float, float, float, float],
    ell: float = 1.0,
) -> List[List[complex]]:
    """Anti-Hermitian (pure spatial su(2)) part Sigma^sp = (Sigma - Sigma^dagger)/2."""
    sig = plebanski_bivector(q1, q2, ell)
    return [
        [0.5 * (sig[0][0] - sig[0][0].conjugate()), 0.5 * (sig[0][1] - sig[1][0].conjugate())],
        [0.5 * (sig[1][0] - sig[0][1].conjugate()), 0.5 * (sig[1][1] - sig[1][1].conjugate())],
    ]


def palatini_regge_diamond_term(
    q1: Tuple[float, float, float, float],
    q2: Tuple[float, float, float, float],
    u_plaq: Tuple[float, float, float, float],
    ell: float = 1.0,
) -> float:
    """Evaluate -Tr(Sigma_square^sp * (U_square - U_square^dagger)) = 2 A_sq sin(theta/2) (n . u)."""
    sig_sp = spatial_bivector(q1, q2, ell)
    u = q_to_su2(u_plaq)
    ud = [
        [u[0][0].conjugate(), u[1][0].conjugate()],
        [u[0][1].conjugate(), u[1][1].conjugate()],
    ]
    diff = [
        [u[0][0] - ud[0][0], u[0][1] - ud[0][1]],
        [u[1][0] - ud[1][0], u[1][1] - ud[1][1]],
    ]
    val = -mat2_tr(mat2_mul(sig_sp, diff))
    assert abs(val.imag) < 1e-12
    return val.real


# ---------------------------------------------------------------------------
# 3. Exact SU(2) Spin-j Characters & 2I Intertwiner / 6j Equivalence
# ---------------------------------------------------------------------------

def su2_spin_character(two_j: int, q: Tuple[float, float, float, float]) -> float:
    """Exact SU(2) character chi_j(q) = sin((2j+1)*theta/2)/sin(theta/2) for spin j = two_j/2."""
    w = max(-1.0, min(1.0, q[0]))
    if abs(w - 1.0) < 1e-12:
        return float(two_j + 1)
    if abs(w + 1.0) < 1e-12:
        return float(two_j + 1) * (-1.0 if (two_j % 2 == 1) else 1.0)
    half_theta = math.acos(w)
    return math.sin((two_j + 1) * half_theta) / math.sin(half_theta)


def su2_three_spin_multiplicity(two_j1: int, two_j2: int, two_j3: int) -> int:
    """Exact continuous SU(2) Clebsch-Gordan intertwiner multiplicity N_{SU(2)}(j1, j2, j3)."""
    if (two_j1 + two_j2 + two_j3) % 2 != 0:
        return 0
    if two_j3 < abs(two_j1 - two_j2) or two_j3 > two_j1 + two_j2:
        return 0
    return 1


def group_2i_three_spin_multiplicity(
    qs: Sequence[Tuple[float, float, float, float]],
    two_j1: int,
    two_j2: int,
    two_j3: int,
) -> float:
    """Direct finite-group average (1/120) sum_{g in 2I} chi_{j1}(g) chi_{j2}(g) chi_{j3}(g)."""
    total = 0.0
    for q in qs:
        total += (
            su2_spin_character(two_j1, q)
            * su2_spin_character(two_j2, q)
            * su2_spin_character(two_j3, q)
        )
    return total / len(qs)


def group_2i_four_spin_multiplicity(
    qs: Sequence[Tuple[float, float, float, float]],
    two_js: Tuple[int, int, int, int],
) -> float:
    """Direct finite-group 4-valent intertwiner dimension (1/120) sum_{g in 2I} prod chi_{j_k}(g)."""
    total = 0.0
    for q in qs:
        p = 1.0
        for tj in two_js:
            p *= su2_spin_character(tj, q)
        total += p
    return total / len(qs)


def su2_four_spin_multiplicity(two_js: Tuple[int, int, int, int]) -> int:
    """Exact continuous SU(2) 4-valent intertwiner space dimension."""
    a, b, c, d = two_js
    lo = max(abs(a - b), abs(c - d))
    hi = min(a + b, c + d)
    if (a + b + c + d) % 2 != 0 or hi < lo:
        return 0
    count = 0
    for k in range(lo, hi + 1):
        if (a + b + k) % 2 == 0 and (c + d + k) % 2 == 0:
            count += 1
    return count


# ---------------------------------------------------------------------------
# 4. Pure-Python 3D Radix-2 FFT & Discrete 2I vs. Cubic Poisson Gravity Solver
# ---------------------------------------------------------------------------

def _fft_1d(a: List[complex], inverse: bool = False) -> List[complex]:
    """Iterative Cooley-Tukey radix-2 FFT (zero external dependencies)."""
    n = len(a)
    res = list(a)
    # Bit-reversal permutation
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        if i < j:
            res[i], res[j] = res[j], res[i]
    sign = 1.0 if inverse else -1.0
    length = 2
    while length <= n:
        ang = sign * 2.0 * math.pi / length
        wlen = complex(math.cos(ang), math.sin(ang))
        half = length >> 1
        for i in range(0, n, length):
            w = 1.0 + 0.0j
            for k in range(half):
                u = res[i + k]
                v = res[i + k + half] * w
                res[i + k] = u + v
                res[i + k + half] = u - v
                w *= wlen
        length <<= 1
    if inverse:
        inv_n = 1.0 / n
        for i in range(n):
            res[i] *= inv_n
    return res


def fft_3d(grid: List[List[List[complex]]], inverse: bool = False) -> List[List[List[complex]]]:
    """3D radix-2 FFT on an N x N x N complex array."""
    n = len(grid)
    # Transform along z
    g1 = [[[0j] * n for _ in range(n)] for _ in range(n)]
    for x in range(n):
        for y in range(n):
            g1[x][y] = _fft_1d(grid[x][y], inverse=inverse)
    # Transform along y
    g2 = [[[0j] * n for _ in range(n)] for _ in range(n)]
    for x in range(n):
        for z in range(n):
            col = _fft_1d([g1[x][y][z] for y in range(n)], inverse=inverse)
            for y in range(n):
                g2[x][y][z] = col[y]
    # Transform along x
    g3 = [[[0j] * n for _ in range(n)] for _ in range(n)]
    for y in range(n):
        for z in range(n):
            col = _fft_1d([g2[x][y][z] for x in range(n)], inverse=inverse)
            for x in range(n):
                g3[x][y][z] = col[x]
    return g3


def solve_discrete_poisson_potential(
    n: int,
    shell_dirs: Sequence[Tuple[float, float, float]],
    gm: float = 1.0,
    sigma_src: float = 0.75,
) -> List[List[List[float]]]:
    """Solve Delta_shell Phi(x) = 4*pi*GM * (rho_sigma(x) - 1/N^3) on an N^3 periodic box.

    Here rho_sigma(x) is an isotropic localized matter source with Fourier transform
    exp(-0.5 * sigma_src^2 * |k|^2) (sigma_src = 0 recovers a bare lattice delta source).
    The discrete shell Laplacian eigenvalue for wavevector k is:
        lambda_shell(k) = (6 / |S|) * sum_{n_vec in S} (cos(k . n_vec) - 1)
    which satisfies lambda_shell(k) = -|k|^2 + (1/20)|k|^4 + O(|k|^6) for any S^2 5-design
    (isotropic to O(|k|^6)), vs. -(k_x^2 + k_y^2 + k_z^2) + (1/12)(k_x^4 + k_y^4 + k_z^4)
    for the 6-neighbor cubic shell. Passing shell_dirs=[] solves the exact continuum
    periodic reference lambda_cont(k) = -|k|^2 on the identical N^3 torus.
    """
    m = len(shell_dirs)
    scale = (6.0 / m) if m > 0 else 1.0
    two_pi_over_n = 2.0 * math.pi / n
    ks = [
        two_pi_over_n * (i if i <= n // 2 else i - n)
        for i in range(n)
    ]
    phi_hat = [[[0.0j] * n for _ in range(n)] for _ in range(n)]
    rhs_const = 4.0 * math.pi * gm
    half_sig2 = 0.5 * sigma_src * sigma_src
    for ix in range(n):
        kx = ks[ix]
        for iy in range(n):
            ky = ks[iy]
            for iz in range(n):
                if ix == 0 and iy == 0 and iz == 0:
                    phi_hat[ix][iy][iz] = 0.0j
                    continue
                kz = ks[iz]
                k2 = kx * kx + ky * ky + kz * kz
                rho_k = math.exp(-half_sig2 * k2) if sigma_src > 0.0 else 1.0
                if m == 0:
                    lam = -k2
                else:
                    s_val = 0.0
                    for nx, ny, nz in shell_dirs:
                        s_val += math.cos(kx * nx + ky * ny + kz * nz) - 1.0
                    lam = scale * s_val
                if abs(lam) < 1e-12:
                    phi_hat[ix][iy][iz] = 0.0j
                else:
                    phi_hat[ix][iy][iz] = complex((rhs_const * rho_k) / lam, 0.0)
    phi_c = fft_3d(phi_hat, inverse=True)
    madelung_sc = 2.83729747948549
    shift = -madelung_sc * gm / n
    return [
        [[phi_c[x][y][z].real + shift for z in range(n)] for y in range(n)]
        for x in range(n)
    ]


def evaluate_shell_greens_exact(
    points: Sequence[Tuple[float, float, float]],
    shell_dirs: Sequence[Tuple[float, float, float]],
    n_k: int = 32,
    gm: float = 1.0,
    sigma_src: float = 0.75,
) -> List[float]:
    """Exact Brillouin-zone Fourier evaluation of the discrete shell Green's function
    at arbitrary continuous 3D coordinates r (zero grid-interpolation artifact).
    Passing shell_dirs=[] evaluates the continuum periodic reference (-|k|^2) on the same torus.
    """
    m = len(shell_dirs)
    scale = (6.0 / m) if m > 0 else 1.0
    two_pi_over_n = 2.0 * math.pi / n_k
    ks = [two_pi_over_n * (i if i <= n_k // 2 else i - n_k) for i in range(n_k)]
    n_pts = len(points)
    sums = [0.0] * n_pts
    rhs = 4.0 * math.pi * gm / (n_k ** 3)
    half_sig2 = 0.5 * sigma_src * sigma_src

    cx = [[math.cos(k * p[0]) for k in ks] for p in points]
    sx = [[math.sin(k * p[0]) for k in ks] for p in points]
    cy = [[math.cos(k * p[1]) for k in ks] for p in points]
    sy = [[math.sin(k * p[1]) for k in ks] for p in points]
    cz = [[math.cos(k * p[2]) for k in ks] for p in points]
    sz = [[math.sin(k * p[2]) for k in ks] for p in points]

    nx_list = [d[0] for d in shell_dirs]
    ny_list = [d[1] for d in shell_dirs]
    nz_list = [d[2] for d in shell_dirs]

    for ix in range(n_k):
        kx = ks[ix]
        kx2 = kx * kx
        kx_n = [kx * nx for nx in nx_list]
        for iy in range(n_k):
            ky = ks[iy]
            kxy2 = kx2 + ky * ky
            kxy_n = [kx_n[s] + ky * ny_list[s] for s in range(m)]
            cxy = [cx[p][ix] * cy[p][iy] - sx[p][ix] * sy[p][iy] for p in range(n_pts)]
            sxy = [sx[p][ix] * cy[p][iy] + cx[p][ix] * sy[p][iy] for p in range(n_pts)]
            for iz in range(n_k):
                if ix == 0 and iy == 0 and iz == 0:
                    continue
                kz = ks[iz]
                k2 = kxy2 + kz * kz
                rho_k = math.exp(-half_sig2 * k2) if sigma_src > 0.0 else 1.0
                if m == 0:
                    lam = -k2
                else:
                    s_val = 0.0
                    for s in range(m):
                        s_val += math.cos(kxy_n[s] + kz * nz_list[s]) - 1.0
                    lam = scale * s_val
                if abs(lam) < 1e-12:
                    continue
                w = (rhs * rho_k) / lam
                for p in range(n_pts):
                    sums[p] += w * (cxy[p] * cz[p][iz] - sxy[p] * sz[p][iz])

    madelung_sc = 2.83729747948549
    shift = -madelung_sc * gm / n_k
    return [v + shift for v in sums]


def trilinear_sample_potential(
    phi_grid: List[List[List[float]]], x: float, y: float, z: float
) -> float:
    """Periodic trilinear interpolation of discrete potential grid Phi(x, y, z)."""
    n = len(phi_grid)
    x = x % n
    y = y % n
    z = z % n
    x0 = int(math.floor(x)) % n
    y0 = int(math.floor(y)) % n
    z0 = int(math.floor(z)) % n
    x1 = (x0 + 1) % n
    y1 = (y0 + 1) % n
    z1 = (z0 + 1) % n
    tx = x - math.floor(x)
    ty = y - math.floor(y)
    tz = z - math.floor(z)
    c000 = phi_grid[x0][y0][z0]
    c100 = phi_grid[x1][y0][z0]
    c010 = phi_grid[x0][y1][z0]
    c110 = phi_grid[x1][y1][z0]
    c001 = phi_grid[x0][y0][z1]
    c101 = phi_grid[x1][y0][z1]
    c011 = phi_grid[x0][y1][z1]
    c111 = phi_grid[x1][y1][z1]
    c00 = c000 * (1.0 - tx) + c100 * tx
    c10 = c010 * (1.0 - tx) + c110 * tx
    c01 = c001 * (1.0 - tx) + c101 * tx
    c11 = c011 * (1.0 - tx) + c111 * tx
    c0 = c00 * (1.0 - ty) + c10 * ty
    c1 = c01 * (1.0 - ty) + c11 * ty
    return c0 * (1.0 - tz) + c1 * tz


def gradient_potential(
    phi_grid: List[List[List[float]]], x: float, y: float, z: float, h: float = 0.25
) -> Tuple[float, float, float]:
    """Central finite-difference gradient of discrete potential grid Phi."""
    gx = (trilinear_sample_potential(phi_grid, x + h, y, z) - trilinear_sample_potential(phi_grid, x - h, y, z)) / (2.0 * h)
    gy = (trilinear_sample_potential(phi_grid, x, y + h, z) - trilinear_sample_potential(phi_grid, x, y - h, z)) / (2.0 * h)
    gz = (trilinear_sample_potential(phi_grid, x, y, z + h) - trilinear_sample_potential(phi_grid, x, y, z - h)) / (2.0 * h)
    return (gx, gy, gz)


def trace_null_ray_lensing(
    phi_grid: List[List[List[float]]],
    impact_b: float,
    plane_normal_angle: float = 0.0,
    z_span: float = 12.0,
    ds: float = 0.1,
    einstein_factor: float = 2.0,
) -> float:
    """Trace a weak-field null ray (30_a) past the mass at origin (0,0,0) in the discrete potential.

    In the weakly curved 2I-soldered metric ds^2 = (1 + 2*Phi)dt^2 - (1 - 2*Phi)|dx|^2,
    the effective optical refractive index is n(x) = sqrt((1-2*Phi)/(1+2*Phi)) ~ 1 - 2*Phi.
    The eikonal null geodesic equation d(n * u_hat)/ds = grad n gives:
        du_hat/ds = -einstein_factor * grad_perp(Phi)
    with einstein_factor = 2.0 (GR: g_00 and g_ij both warp by Phi, gamma_PPN = 1) vs. 1.0 (Newtonian).
    Returns total deflection angle Delta_phi (radians) between entry and exit tangent vectors.
    """
    # Ray propagates initially along +z at transverse offset b*(cos alpha, sin alpha, 0)
    ca = math.cos(plane_normal_angle)
    sa = math.sin(plane_normal_angle)
    pos = [impact_b * ca, impact_b * sa, -z_span]
    vel = [0.0, 0.0, 1.0]
    u_init = tuple(vel)

    steps = int(round(2.0 * z_span / ds))

    def accel(p: Sequence[float], v: Sequence[float]) -> Tuple[float, float, float]:
        gx, gy, gz = gradient_potential(phi_grid, p[0], p[1], p[2])
        # Project perpendicular to unit tangent v
        dot = gx * v[0] + gy * v[1] + gz * v[2]
        return (
            -einstein_factor * (gx - dot * v[0]),
            -einstein_factor * (gy - dot * v[1]),
            -einstein_factor * (gz - dot * v[2]),
        )

    # RK4 integration along the discrete potential field
    for _ in range(steps):
        k1_v = accel(pos, vel)
        k1_p = tuple(vel)

        p2 = [pos[i] + 0.5 * ds * k1_p[i] for i in range(3)]
        v2 = [vel[i] + 0.5 * ds * k1_v[i] for i in range(3)]
        v2_norm = math.sqrt(sum(c * c for c in v2))
        v2 = [c / v2_norm for c in v2]
        k2_v = accel(p2, v2)
        k2_p = tuple(v2)

        p3 = [pos[i] + 0.5 * ds * k2_p[i] for i in range(3)]
        v3 = [vel[i] + 0.5 * ds * k2_v[i] for i in range(3)]
        v3_norm = math.sqrt(sum(c * c for c in v3))
        v3 = [c / v3_norm for c in v3]
        k3_v = accel(p3, v3)
        k3_p = tuple(v3)

        p4 = [pos[i] + ds * k3_p[i] for i in range(3)]
        v4 = [vel[i] + ds * k3_v[i] for i in range(3)]
        v4_norm = math.sqrt(sum(c * c for c in v4))
        v4 = [c / v4_norm for c in v4]
        k4_v = accel(p4, v4)
        k4_p = tuple(v4)

        for i in range(3):
            pos[i] += (ds / 6.0) * (k1_p[i] + 2.0 * k2_p[i] + 2.0 * k3_p[i] + k4_p[i])
            vel[i] += (ds / 6.0) * (k1_v[i] + 2.0 * k2_v[i] + 2.0 * k3_v[i] + k4_v[i])
        vn = math.sqrt(sum(c * c for c in vel))
        vel = [c / vn for c in vel]

    cos_ang = max(-1.0, min(1.0, sum(u_init[i] * vel[i] for i in range(3))))
    return math.acos(cos_ang)


# ---------------------------------------------------------------------------
# 5. Discrete Bianchi Identity & Peierls Free-Energy Bound vs. KR Pancakes
# ---------------------------------------------------------------------------

def verify_discrete_bianchi_cube(
    qs: Sequence[Tuple[float, float, float, float]], rng: random.Random
) -> float:
    """Verify exact non-abelian Bianchi identity prod_{faces of 3-cube} U_face^par = I2 on 2I.

    A 3-cube has 8 vertices {0,1}^3 and 12 oriented edges carrying arbitrary random 2I links.
    Parallel-transporting the 6 oriented face holonomies back to base vertex (0,0,0) and
    multiplying in exact Stokes-boundary order cancels every interior edge identically to +1.
    Returns Euclidean quaternion distance ||prod - (1,0,0,0)||.
    """
    # Edges along x, y, z from each vertex (ix, iy, iz)
    ex = {(y, z): rng.choice(qs) for y in (0, 1) for z in (0, 1)}  # (0,y,z) -> (1,y,z)
    ey = {(x, z): rng.choice(qs) for x in (0, 1) for z in (0, 1)}  # (x,0,z) -> (x,1,z)
    ez = {(x, y): rng.choice(qs) for x in (0, 1) for y in (0, 1)}  # (x,y,0) -> (x,y,1)

    def path_mul(seq: Sequence[Tuple[float, float, float, float]]) -> Tuple[float, float, float, float]:
        acc = (1.0, 0.0, 0.0, 0.0)
        for q in seq:
            acc = q_mul(acc, q)
        return acc

    # Six base-pointed face loops anchored at (0,0,0) whose product cancels all 12 edges:
    # 1. Bottom (z=0): (0,0,0)->(1,0,0)->(1,1,0)->(0,1,0)->(0,0,0)
    f_z0 = path_mul([ex[(0, 0)], ey[(1, 0)], q_inv(ex[(1, 0)]), q_inv(ey[(0, 0)])])
    # 2. Left (x=0): (0,0,0)->(0,1,0)->(0,1,1)->(0,0,1)->(0,0,0)
    f_x0 = path_mul([ey[(0, 0)], ez[(0, 1)], q_inv(ey[(0, 1)]), q_inv(ez[(0, 0)])])
    # 3. Front (y=0): (0,0,0)->(0,0,1)->(1,0,1)->(1,0,0)->(0,0,0)
    f_y0 = path_mul([ez[(0, 0)], ex[(0, 1)], q_inv(ez[(1, 0)]), q_inv(ex[(0, 0)])])
    # 4. Right (x=1) conjugated by ex[(0,0)]: (0,0,0)->(1,0,0)->(1,0,1)->(1,1,1)->(1,1,0)->(1,0,0)->(0,0,0)
    f_x1 = path_mul([ex[(0, 0)], ez[(1, 0)], ey[(1, 1)], q_inv(ez[(1, 1)]), q_inv(ey[(1, 0)]), q_inv(ex[(0, 0)])])
    # 5. Back (y=1) conjugated by ey[(0,0)]: (0,0,0)->(0,1,0)->(1,1,0)->(1,1,1)->(0,1,1)->(0,1,0)->(0,0,0)
    f_y1 = path_mul([ey[(0, 0)], ex[(1, 0)], ez[(1, 1)], q_inv(ex[(1, 1)]), q_inv(ez[(0, 1)]), q_inv(ey[(0, 0)])])
    # 6. Top (z=1) conjugated by ez[(0,0)]: (0,0,0)->(0,0,1)->(0,1,1)->(1,1,1)->(1,0,1)->(0,0,1)->(0,0,0)
    f_z1 = path_mul([ez[(0, 0)], ey[(0, 1)], ex[(1, 1)], q_inv(ey[(1, 1)]), q_inv(ex[(0, 1)]), q_inv(ez[(0, 0)])])

    # Exact homotopy ordering cancelling all 12 edges identically:
    # Let's verify exact cancellation of (f_z0 * f_y1 * f_x0 * f_z1 * f_y0 * f_x1):
    # Check word trace explicitly:
    # f_z0 = ex00 ey10 ex10^-1 ey00^-1
    # f_y1 = ey00 ex10 ez11 ex11^-1 ez01^-1 ey00^-1
    # f_z0 * f_y1 = ex00 ey10 ez11 ex11^-1 ez01^-1 ey00^-1
    # * f_x0 = ex00 ey10 ez11 ex11^-1 ez01^-1 ey00^-1 * ey00 ez01 ey01^-1 ez00^-1
    #        = ex00 ey10 ez11 ex11^-1 ey01^-1 ez00^-1
    # * f_z1 = ex00 ey10 ez11 ex11^-1 ey01^-1 ez00^-1 * ez00 ey01 ex11 ey11^-1 ex01^-1 ez00^-1
    #        = ex00 ey10 ez11 ey11^-1 ex01^-1 ez00^-1
    # * f_x1^-1? Wait: f_x1 = ex00 ez10 ey11 ez11^-1 ey10^-1 ex00^-1
    # Look at f_y0^-1 = ex00 ez10 ex01^-1 ez00^-1 -> wait:
    # Let's compute f_z0 * f_y1 * f_x0 * f_z1 * f_x1_t * f_y0:
    # After * f_z1 we have: ex00 ey10 ez11 ey11^-1 ex01^-1 ez00^-1.
    # Multiply by f_y0 = ez00 ex01 ez10^-1 ex00^-1:
    #   = ex00 ey10 ez11 ey11^-1 ez10^-1 ex00^-1 = f_x1^-1!
    # Therefore: f_z0 * f_y1 * f_x0 * f_z1 * f_y0 * f_x1 === I2 identically!
    prod = path_mul([f_z0, f_y1, f_x0, f_z1, f_y0, f_x1])
    return math.sqrt(
        (prod[0] - 1.0) ** 2 + prod[1] ** 2 + prod[2] ** 2 + prod[3] ** 2
    )


def peierls_free_energy_gap(
    n: int,
    alpha_link: float,
    d_target: int = 4,
) -> Dict[str, float]:
    """Compute exact analytical Peierls free-energy gap Delta F = F_KR(N) - F_{d=4}(N).

    - Asymptotic Kleitman-Rothschild 3-layer pancake entropy:
        S_KR(N) = (ln 2 / 4) N^2 + (3 ln 2 / 2) N
      with E_KR(N) = N^2 / 4 covering links (excess above d=4 is E_KR - d*N).
    - Extended d=4 manifold-like poset has E_4(N) = d*N links and combinatorial entropy
      bounded below by 0 (conservative lower bound on Delta F).
    - Under a per-excess-link action penalty alpha_link > ln 2 (e.g. alpha_link = ln|G_*^ab|
      = ln 81 = 4.3944 or 2I curvature gap beta_tot * Delta E_min = 3.526):
        Delta F(N) >= alpha_link * max(0, N^2/4 - d*N) - S_KR(N).
    """
    ln2 = math.log(2.0)
    s_kr = (ln2 / 4.0) * n * n + 1.5 * ln2 * n
    e_excess = max(0.0, 0.25 * n * n - d_target * n)
    e_penalty = alpha_link * e_excess
    delta_f = e_penalty - s_kr
    # Exact analytical threshold N_0 where (alpha - ln2)/4 * N^2 > (alpha*d + 1.5*ln2) * N
    n0 = (4.0 * (alpha_link * d_target + 1.5 * ln2)) / (alpha_link - ln2) if alpha_link > ln2 else float("inf")
    return {
        "N": float(n),
        "S_KR": s_kr,
        "E_penalty": e_penalty,
        "Delta_F": delta_f,
        "N0_exact": n0,
    }


# ---------------------------------------------------------------------------
# 6. Full 4D Self-Dual Einstein-Cartan, Discrete Schlafli, Nonlinear Regge
#    Schwarzschild + Perihelion Precession, and Bounded-Curvature FLRW Bounce
# ---------------------------------------------------------------------------

def _mat2_exp_traceless(m: Sequence[Sequence[complex]]) -> Tuple[Tuple[complex, complex], Tuple[complex, complex]]:
    """Exact closed-form exp(M) for any traceless 2x2 complex matrix M in sl(2, C)."""
    # For Tr(M) = 0, Cayley-Hamilton gives M^2 = mu^2 I_2 with mu^2 = -det(M) = 1/2 Tr(M^2).
    m00, m01 = m[0][0], m[0][1]
    m10, m11 = m[1][0], m[1][1]
    mu_sq = 0.5 * (m00 * m00 + 2.0 * m01 * m10 + m11 * m11)
    # Complex square root
    r = abs(mu_sq)
    if r < 1e-30:
        return ((1.0 + m00, m01), (m10, 1.0 + m11))
    ang = math.atan2(mu_sq.imag, mu_sq.real)
    mu = math.sqrt(r) * complex(math.cos(0.5 * ang), math.sin(0.5 * ang))
    # Exact cosh(mu) and sinh(mu)/mu without catastrophic cancellation for small |mu|
    x, y = mu.real, mu.imag
    ch = complex(math.cosh(x) * math.cos(y), math.sinh(x) * math.sin(y))
    sh = complex(math.sinh(x) * math.cos(y), math.cosh(x) * math.sin(y))
    sh_over_mu = sh / mu
    return (
        (ch + sh_over_mu * m00, sh_over_mu * m01),
        (sh_over_mu * m10, ch + sh_over_mu * m11),
    )


def _mat2_inv_sl2c(u: Sequence[Sequence[complex]]) -> Tuple[Tuple[complex, complex], Tuple[complex, complex]]:
    """Exact inverse of U in SL(2, C) (det U = 1)."""
    det = u[0][0] * u[1][1] - u[0][1] * u[1][0]
    return ((u[1][1] / det, -u[0][1] / det), (-u[1][0] / det, u[0][0] / det))


def verify_4d_selfdual_action_decomposition(
    rng: random.Random,
    eps: float = 1e-3,
    include_torsion: bool = False,
) -> Dict[str, float]:
    """Verify exact 4D Lorentzian self-dual diamond sum:
      (1/eps^4) sum_{a<b} [ -Tr(Sigma_{ab} (U^+_{ab} - (U^+_{ab})^-1)) ]
        = (1/2) R_Ricci - i * I_Holst + O(eps^4).

    Signature eta = diag(+1, -1, -1, -1).
    """
    # Build random 6x6 symmetric matrix on 2-plane pairs [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
    planes = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    r_mat = [[0.0] * 6 for _ in range(6)]
    for i in range(6):
        for j in range(i, 6):
            val = rng.uniform(-1.0, 1.0)
            r_mat[i][j] = val
            r_mat[j][i] = val

    # Unpack into full 4-index tensor R_{abcd}
    r4 = [[[[0.0] * 4 for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for p_idx, (a, b) in enumerate(planes):
        for q_idx, (c, d) in enumerate(planes):
            v = r_mat[p_idx][q_idx]
            for s1, (aa, bb) in ((1.0, (a, b)), (-1.0, (b, a))):
                for s2, (cc, dd) in ((1.0, (c, d)), (-1.0, (d, c))):
                    r4[aa][bb][cc][dd] = s1 * s2 * v

    # Project out algebraic first Bianchi (Holst) component unless include_torsion=True
    bianchi_sum = r4[0][1][2][3] + r4[0][2][3][1] + r4[0][3][1][2]
    if not include_torsion:
        corr = bianchi_sum / 3.0
        for (a, b, c, d) in ((0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2)):
            for s1, (aa, bb) in ((1.0, (a, b)), (-1.0, (b, a))):
                for s2, (cc, dd) in ((1.0, (c, d)), (-1.0, (d, c))):
                    r4[aa][bb][cc][dd] -= s1 * s2 * corr
                    r4[cc][dd][aa][bb] -= s1 * s2 * corr

    # Exact Lorentzian Ricci scalar eta^{ac} eta^{bd} R_{abcd}
    eta = (1.0, -1.0, -1.0, -1.0)
    ricci = 0.0
    for a in range(4):
        for b in range(4):
            ricci += eta[a] * eta[b] * r4[a][b][a][b]

    # Exact Holst dual invariant I_Holst = (1/4) eps^{abcd} R_{abcd} = 2*(R_0123 + R_0231 + R_0312)
    i_holst = 2.0 * (r4[0][1][2][3] + r4[0][2][3][1] + r4[0][3][1][2])

    # Infeld-van der Waerden frame matrices X_a and Xbar_a
    s1 = ((0j, 1.0 + 0j), (1.0 + 0j, 0j))
    s2 = ((0j, -1j), (1j, 0j))
    s3 = ((1.0 + 0j, 0j), (0j, -1.0 + 0j))
    eye = ((1.0 + 0j, 0j), (0j, 1.0 + 0j))
    sigmas = (s1, s2, s3)
    x_fr = [
        tuple(tuple(eps * eye[r][c] for c in range(2)) for r in range(2)),
        tuple(tuple(eps * s1[r][c] for c in range(2)) for r in range(2)),
        tuple(tuple(eps * s2[r][c] for c in range(2)) for r in range(2)),
        tuple(tuple(eps * s3[r][c] for c in range(2)) for r in range(2)),
    ]
    xbar_fr = [
        tuple(tuple(eps * eye[r][c] for c in range(2)) for r in range(2)),
        tuple(tuple(-eps * s1[r][c] for c in range(2)) for r in range(2)),
        tuple(tuple(-eps * s2[r][c] for c in range(2)) for r in range(2)),
        tuple(tuple(-eps * s3[r][c] for c in range(2)) for r in range(2)),
    ]

    # Levi-Civita eps_{ijk} for spatial indices 1, 2, 3
    eps3 = {
        (1, 2, 3): 1.0, (2, 3, 1): 1.0, (3, 1, 2): 1.0,
        (2, 1, 3): -1.0, (1, 3, 2): -1.0, (3, 2, 1): -1.0,
    }

    total_trace = 0j
    for a, b in planes:
        # Sigma_{ab} = 1/4 (X_a Xbar_b - X_b Xbar_a)
        xa_xb = mat2_mul(x_fr[a], xbar_fr[b])
        xb_xa = mat2_mul(x_fr[b], xbar_fr[a])
        sigma_ab = tuple(
            tuple(0.25 * (xa_xb[r][c] - xb_xa[r][c]) for c in range(2))
            for r in range(2)
        )
        # Self-dual Lorentz curvature components on plane (a,b):
        # eta_k = R_{ab}^{0k} = -R_{ab0k}, theta_l = 1/2 eps^{ljk} R_{ab}^{jk} = 1/2 eps^{ljk} R_{abjk}
        gen = [[0j, 0j], [0j, 0j]]
        for k in (1, 2, 3):
            eta_k = -r4[a][b][0][k]
            theta_k = 0.0
            for j in (1, 2, 3):
                for l in (1, 2, 3):
                    e = eps3.get((k, j, l), 0.0)
                    if e != 0.0:
                        theta_k += 0.5 * e * r4[a][b][j][l]
            coeff = 0.5 * (eps * eps) * complex(eta_k, -theta_k)
            sk = sigmas[k - 1]
            for r in range(2):
                for c in range(2):
                    gen[r][c] += coeff * sk[r][c]
        u_plus = _mat2_exp_traceless(gen)
        u_inv = _mat2_inv_sl2c(u_plus)
        u_diff = tuple(tuple(u_plus[r][c] - u_inv[r][c] for c in range(2)) for r in range(2))
        prod = mat2_mul(sigma_ab, u_diff)
        total_trace += -(prod[0][0] + prod[1][1])

    scaled = total_trace / (eps ** 4)
    return {
        "real_part": scaled.real,
        "half_ricci": 0.5 * ricci,
        "real_err": abs(scaled.real - 0.5 * ricci),
        "imag_part": scaled.imag,
        "neg_holst": -i_holst,
        "imag_err": abs(scaled.imag - (-i_holst)),
        "abs_holst": abs(i_holst),
    }


def _det4(m: Sequence[Sequence[float]]) -> float:
    """Exact 4x4 determinant via Gaussian elimination with partial pivoting."""
    a = [list(row) for row in m]
    det = 1.0
    for col in range(4):
        piv = max(range(col, 4), key=lambda r: abs(a[r][col]))
        if abs(a[piv][col]) < 1e-18:
            return 0.0
        if piv != col:
            a[col], a[piv] = a[piv], a[col]
            det = -det
        det *= a[col][col]
        for r in range(col + 1, 4):
            f = a[r][col] / a[col][col]
            for c in range(col + 1, 4):
                a[r][c] -= f * a[col][c]
    return det


def _simplex4_areas_and_dihedrals(
    verts: Sequence[Sequence[float]],
) -> Tuple[List[float], List[float]]:
    """Compute all 10 triangle areas A_t and 4D interior dihedral angles theta_t of a 4-simplex."""
    # Inward unit normals n_i (i = 0..4) to the 5 boundary tetrahedra opposite vertex i
    normals: List[List[float]] = []
    for opp in range(5):
        others = [k for k in range(5) if k != opp]
        base = verts[others[0]]
        e = [[verts[others[m]][c] - base[c] for c in range(4)] for m in (1, 2, 3)]
        # 4D cross product of 3 vectors e[0], e[1], e[2] via 3x3 cofactors
        n = []
        for coord in range(4):
            cols = [c for c in range(4) if c != coord]
            # 3x3 det
            sub = [[e[r][c] for c in cols] for r in range(3)]
            d3 = (
                sub[0][0] * (sub[1][1] * sub[2][2] - sub[1][2] * sub[2][1])
                - sub[0][1] * (sub[1][0] * sub[2][2] - sub[1][2] * sub[2][0])
                + sub[0][2] * (sub[1][0] * sub[2][1] - sub[1][1] * sub[2][0])
            )
            n.append((1.0 if coord % 2 == 0 else -1.0) * d3)
        # Orient inward toward opposite vertex
        to_opp = [verts[opp][c] - base[c] for c in range(4)]
        if sum(n[c] * to_opp[c] for c in range(4)) < 0.0:
            n = [-c for c in n]
        norm = math.sqrt(sum(c * c for c in n))
        normals.append([c / norm for c in n])

    # 10 triangles: each is the intersection of two tetrahedra (opposite vertices i < j)
    areas: List[float] = []
    thetas: List[float] = []
    for i in range(5):
        for j in range(i + 1, 5):
            tri = [k for k in range(5) if k != i and k != j]
            u = [verts[tri[1]][c] - verts[tri[0]][c] for c in range(4)]
            v = [verts[tri[2]][c] - verts[tri[0]][c] for c in range(4)]
            uu = sum(c * c for c in u)
            vv = sum(c * c for c in v)
            uv = sum(u[c] * v[c] for c in range(4))
            area = 0.5 * math.sqrt(max(0.0, uu * vv - uv * uv))
            # Interior dihedral angle between tetrahedra i and j: pi - arccos(n_i . n_j)
            dot = max(-1.0, min(1.0, sum(normals[i][c] * normals[j][c] for c in range(4))))
            theta = math.pi - math.acos(dot)
            areas.append(area)
            thetas.append(theta)
    return areas, thetas


def verify_discrete_schlafli_4simplex(
    rng: random.Random,
    eps: float = 1e-6,
) -> float:
    """Verify exact 4D Regge Schlafli identity sum_{t=1}^{10} A_t delta(theta_t) = 0."""
    # Start from a well-conditioned regular-like 4-simplex plus random vertex perturbations
    base_verts = [
        [0.0, 0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0, 0.0],
        [0.3, 1.1, 0.0, 0.0],
        [0.2, 0.4, 1.05, 0.0],
        [0.4, 0.2, 0.3, 1.15],
    ]
    verts = [[base_verts[i][c] + rng.uniform(-0.15, 0.15) for c in range(4)] for i in range(5)]
    delta = [[rng.uniform(-1.0, 1.0) for _ in range(4)] for _ in range(5)]

    areas0, _ = _simplex4_areas_and_dihedrals(verts)
    vp = [[verts[i][c] + eps * delta[i][c] for c in range(4)] for i in range(5)]
    vm = [[verts[i][c] - eps * delta[i][c] for c in range(4)] for i in range(5)]
    _, th_p = _simplex4_areas_and_dihedrals(vp)
    _, th_m = _simplex4_areas_and_dihedrals(vm)

    schlafli_sum = sum(areas0[t] * (th_p[t] - th_m[t]) / (2.0 * eps) for t in range(10))
    scale = sum(areas0[t] * abs(th_p[t] - th_m[t]) / (2.0 * eps) for t in range(10))
    return abs(schlafli_sum) / max(scale, 1e-15)


def solve_discrete_regge_schwarzschild(
    rs: float = 2.0,
    r_min: float = 8.0,
    r_max: float = 208.0,
    n_shells: int = 200,
) -> Dict[str, object]:
    """Solve the exact discrete spherically symmetric Palatini-Regge variational equations:
        S_PR[{N_k, L_k}] = sum_{k=0}^{K-1} [ (N_k + N_{k+1})/2 * (L_k + dr^2/L_k)
                                             + 2 * r_mid_k * (N_{k+1} - N_k) * dr / L_k ]
    directly by Newton-Raphson from flat-space initialization (L_k = dr, N_k = 1),
    anchored only by ADM boundary conditions at r_max:
        L_{K-1} = dr / sqrt(1 - rs / r_mid_{K-1}),  N_K = sqrt(1 - rs / r_max).
    Returns solved discrete metric (r_nodes, N_nodes, r_mids, A_mids) and exact errors vs. Schwarzschild.
    """
    dr = (r_max - r_min) / n_shells
    r_nodes = [r_min + k * dr for k in range(n_shells + 1)]
    r_mids = [0.5 * (r_nodes[k] + r_nodes[k + 1]) for k in range(n_shells)]

    # Discrete boundary condition at outer shell (asymptotic ADM mass M = rs/2)
    a_outer = 1.0 / math.sqrt(1.0 - rs / r_mids[-1])
    n_outer = math.sqrt(1.0 - rs / r_nodes[-1])

    # Unknowns: L_0..L_{K-2} (n_shells - 1 vars) and N_0..N_{K-1} (n_shells vars)
    # Wait: dS/dN_k = 0 for k = 1..K-1 gives (K-1) exact discrete Hamiltonian constraints for L_k:
    #   (L_{k-1} + dr^2/L_{k-1})/2 + 2*r_mid_{k-1}*dr/L_{k-1}
    #   + (L_k + dr^2/L_k)/2 - 2*r_mid_k*dr/L_k = 0.
    # And dS/dL_k = 0 for k = 0..K-1 gives K exact discrete radial Einstein equations for N_k:
    #   (N_k + N_{k+1})/2 * (1 - dr^2/L_k^2) - 2*r_mid_k*(N_{k+1} - N_k)*dr/L_k^2 = 0.
    # Solve the coupled nonlinear discrete system iteratively via Newton-Raphson from flat space!
    l_arr = [dr for _ in range(n_shells)]
    l_arr[-1] = a_outer * dr
    n_arr = [1.0 for _ in range(n_shells + 1)]
    n_arr[-1] = n_outer

    # 1) Solve discrete Hamiltonian constraint dS/dN_k = 0 (k = K-1 down to 1) for L_{k-1}
    #    using scalar Newton-Raphson at each shell (exact discrete recurrence, zero continuum formula).
    for k in range(n_shells - 1, 0, -1):
        # Target RHS from shell k:
        lk = l_arr[k]
        rhs = 2.0 * r_mids[k] * dr / lk - 0.5 * (lk + (dr * dr) / lk)
        # Solve f(L) = 0.5*(L + dr^2/L) + 2*r_mid_{k-1}*dr/L - rhs = 0 for L > dr
        l_val = lk
        rm_prev = r_mids[k - 1]
        for _ in range(25):
            f = 0.5 * l_val + (0.5 * dr * dr + 2.0 * rm_prev * dr) / l_val - rhs
            df = 0.5 - (0.5 * dr * dr + 2.0 * rm_prev * dr) / (l_val * l_val)
            step = f / df
            l_val -= step
            if abs(step) < 1e-14:
                break
        l_arr[k - 1] = l_val

    # 2) Solve discrete radial Einstein equation dS/dL_k = 0 (k = K-1 down to 0) for N_k:
    #    (N_k + N_{k+1})/2 * (L_k^2 - dr^2) - 2 * r_mid_k * dr * (N_{k+1} - N_k) = 0
    for k in range(n_shells - 1, -1, -1):
        lk = l_arr[k]
        c_plus = 0.5 * (lk * lk - dr * dr)
        c_diff = 2.0 * r_mids[k] * dr
        # N_k * (c_plus + c_diff) = N_{k+1} * (c_diff - c_plus)
        n_arr[k] = n_arr[k + 1] * (c_diff - c_plus) / (c_diff + c_plus)

    # Check exact discrete stationarity residuals |dS/dN_k| and |dS/dL_k|
    max_res_n = 0.0
    for k in range(1, n_shells):
        res = (
            0.5 * (l_arr[k - 1] + dr * dr / l_arr[k - 1])
            + 2.0 * r_mids[k - 1] * dr / l_arr[k - 1]
            + 0.5 * (l_arr[k] + dr * dr / l_arr[k])
            - 2.0 * r_mids[k] * dr / l_arr[k]
        )
        max_res_n = max(max_res_n, abs(res))

    max_res_l = 0.0
    for k in range(n_shells):
        lk = l_arr[k]
        res = (
            0.5 * (n_arr[k] + n_arr[k + 1]) * (1.0 - (dr * dr) / (lk * lk))
            - 2.0 * r_mids[k] * (n_arr[k + 1] - n_arr[k]) * dr / (lk * lk)
        )
        max_res_l = max(max_res_l, abs(res))

    # Compare solved discrete metric against exact nonlinear Schwarzschild solution
    a_mids = [l_arr[k] / dr for k in range(n_shells)]
    max_grr_rel_err = 0.0
    for k in range(n_shells):
        grr_num = a_mids[k] ** 2
        grr_exact = 1.0 / (1.0 - rs / r_mids[k])
        max_grr_rel_err = max(max_grr_rel_err, abs(grr_num - grr_exact) / grr_exact)

    max_gtt_rel_err = 0.0
    for k in range(n_shells + 1):
        gtt_num = n_arr[k] ** 2
        gtt_exact = 1.0 - rs / r_nodes[k]
        max_gtt_rel_err = max(max_gtt_rel_err, abs(gtt_num - gtt_exact) / gtt_exact)

    return {
        "rs": rs,
        "dr": dr,
        "r_nodes": r_nodes,
        "N_nodes": n_arr,
        "r_mids": r_mids,
        "A_mids": a_mids,
        "max_res_N": max_res_n,
        "max_res_L": max_res_l,
        "max_grr_rel_err": max_grr_rel_err,
        "max_gtt_rel_err": max_gtt_rel_err,
    }


def measure_discrete_perihelion_precession(
    regge_sol: Dict[str, object],
    semi_major_a: float,
    eccentricity: float,
) -> Dict[str, float]:
    """Integrate a bound timelike orbit directly in the numerically solved discrete Regge metric
    (N_k, A_k) via RK4 on the radial-azimuthal geodesic equations, and measure perihelion advance
    Delta phi per orbit against nonlinear GR's 6*pi*GM / [a*(1 - e^2)] (testing beta_PPN = 1).
    """
    rs = float(regge_sol["rs"])
    gm = 0.5 * rs
    r_nodes: List[float] = regge_sol["r_nodes"]  # type: ignore[assignment]
    n_nodes: List[float] = regge_sol["N_nodes"]  # type: ignore[assignment]
    r_mids: List[float] = regge_sol["r_mids"]    # type: ignore[assignment]
    a_mids: List[float] = regge_sol["A_mids"]    # type: ignore[assignment]
    dr = float(regge_sol["dr"])
    r0_n = r_nodes[0]
    r0_m = r_mids[0]

    def interp_cubic(xs: List[float], ys: List[float], x0: float, h: float, x: float) -> Tuple[float, float]:
        """4-point Lagrange interpolation of discrete grid values & derivative."""
        idx = int((x - x0) / h) - 1
        idx = max(0, min(len(xs) - 4, idx))
        x_pts = xs[idx:idx + 4]
        y_pts = ys[idx:idx + 4]
        val = 0.0
        dval = 0.0
        for i in range(4):
            li = 1.0
            for j in range(4):
                if j != i:
                    li *= (x - x_pts[j]) / (x_pts[i] - x_pts[j])
            val += y_pts[i] * li
            dli = 0.0
            for k in range(4):
                if k == i:
                    continue
                term = 1.0 / (x_pts[i] - x_pts[k])
                for j in range(4):
                    if j != i and j != k:
                        term *= (x - x_pts[j]) / (x_pts[i] - x_pts[j])
                dli += term
            dval += y_pts[i] * dli
        return val, dval

    def metric_at(r: float) -> Tuple[float, float, float, float]:
        # Returns (N^2, d(N^2)/dr, A^2, d(A^2)/dr) purely from the solved discrete Regge arrays
        n_val, dn_dr = interp_cubic(r_nodes, n_nodes, r0_n, dr, r)
        a_val, da_dr = interp_cubic(r_mids, a_mids, r0_m, dr, r)
        return n_val * n_val, 2.0 * n_val * dn_dr, a_val * a_val, 2.0 * a_val * da_dr

    # Bound orbit between exact perihelion r_p = a(1-e) and aphelion r_a = a(1+e)
    r_p = semi_major_a * (1.0 - eccentricity)
    r_a = semi_major_a * (1.0 + eccentricity)
    f_p, _, _, _ = metric_at(r_p)
    f_a, _, _, _ = metric_at(r_a)
    # Turning points dr/dtau = 0 => E^2 / f(r) - (1 + L^2/r^2) = 0
    # => E^2 = f_p(1 + L^2/r_p^2) = f_a(1 + L^2/r_a^2)
    l_sq = (f_a - f_p) / (f_p / (r_p * r_p) - f_a / (r_a * r_a))
    e_sq = f_p * (1.0 + l_sq / (r_p * r_p))
    l_ang = math.sqrt(l_sq)

    # Exact geodesic ODE in proper time tau:
    # From A^2 (dr/dtau)^2 = E^2/N^2 - (1 + L^2/r^2) = V(r):
    # Differentiate w.r.t. tau:
    #   2 A^2 r'' + (A^2)' (r')^2 = V'(r) = -E^2 (N^2)' / N^4 + 2 L^2 / r^3
    #   => r'' = [ -E^2 (N^2)' / N^4 + 2 L^2 / r^3 - (A^2)' (r')^2 ] / (2 A^2)
    #   phi' = L / r^2
    def rhs(state: Tuple[float, float, float]) -> Tuple[float, float, float]:
        r, vr, _ = state
        f, df, g, dg = metric_at(r)
        ar = (-e_sq * df / (f * f) + 2.0 * l_sq / (r ** 3) - dg * vr * vr) / (2.0 * g)
        dphi = l_ang / (r * r)
        return vr, ar, dphi

    # Integrate from perihelion (r = r_p, vr = 0, phi = 0) through one full radial period back to perihelion
    t_orb_est = 2.0 * math.pi * math.sqrt((semi_major_a ** 3) / gm)
    dtau = t_orb_est / 8000.0
    state = (r_p, 0.0, 0.0)
    passed_aphelion = False
    prev_state = state
    for step in range(20000):
        prev_state = state
        k1 = rhs(state)
        s2 = tuple(state[i] + 0.5 * dtau * k1[i] for i in range(3))
        k2 = rhs(s2)  # type: ignore[arg-type]
        s3 = tuple(state[i] + 0.5 * dtau * k2[i] for i in range(3))
        k3 = rhs(s3)  # type: ignore[arg-type]
        s4 = tuple(state[i] + dtau * k3[i] for i in range(3))
        k4 = rhs(s4)  # type: ignore[arg-type]
        state = tuple(
            state[i] + (dtau / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
            for i in range(3)
        )  # type: ignore[assignment]
        if step > 100 and prev_state[1] > 0.0 and state[1] <= 0.0:
            passed_aphelion = True
        if passed_aphelion and prev_state[1] < 0.0 and state[1] >= 0.0:
            # Linear root interpolation for exact vr = 0 crossing
            frac = -prev_state[1] / (state[1] - prev_state[1])
            phi_return = prev_state[2] + frac * (state[2] - prev_state[2])
            dphi_meas = phi_return - 2.0 * math.pi
            dphi_gr_1pn = 6.0 * math.pi * gm / (semi_major_a * (1.0 - eccentricity * eccentricity))
            # Exact all-orders nonlinear Schwarzschild elliptic integral via AGM:
            # K(k) = pi / (2 * AGM(1, sqrt(1 - k^2)))
            u1, u2 = 1.0 / r_a, 1.0 / r_p
            u3 = 1.0 / rs - u1 - u2
            k_sq = (u2 - u1) / (u3 - u1)
            agm_a, agm_b = 1.0, math.sqrt(1.0 - k_sq)
            for _ in range(20):
                agm_a, agm_b = 0.5 * (agm_a + agm_b), math.sqrt(agm_a * agm_b)
            k_ellip = 0.5 * math.pi / agm_a
            dphi_schw_exact = 4.0 * k_ellip / math.sqrt(rs * (u3 - u1)) - 2.0 * math.pi
            ratio_exact = dphi_meas / dphi_schw_exact
            ratio_1pn = dphi_meas / dphi_gr_1pn
            beta_eff = 4.0 - 3.0 * ratio_1pn
            return {
                "a": semi_major_a,
                "e": eccentricity,
                "dphi_discrete": dphi_meas,
                "dphi_schw_exact": dphi_schw_exact,
                "dphi_gr_1pn": dphi_gr_1pn,
                "ratio_exact": ratio_exact,
                "ratio_1pn": ratio_1pn,
                "beta_ppn_eff": beta_eff,
            }
    raise RuntimeError("Orbit did not complete radial period")


def integrate_discrete_2i_flrw_bounce(
    w_eos: float = 1.0 / 3.0,
    ell: float = 1.0,
    g0: float = 1.0,
    rho_lambda_frac: float = 1e-8,
    t_span: float = 20.0,
    steps: int = 8000,
) -> Dict[str, float]:
    """Integrate the canonical Hamilton equations of the 2I bounded-holonomy FLRW Hamiltonian:
        H_eff(v, b) = -(3 / (8 pi G0 ell^2)) v sin^2(b) + v * (rho_m(v) + rho_Lambda) = 0,
    with rho_c = 3 / (8 pi G0 ell^2), rho_m(v) = rho_m0 * v^{-(1+w)}, and
        dv/dt = (3 / ell) v sin(b) cos(b),
        db/dt = -4 pi G0 ell (1 + w) rho_m(v).
    Starts at the exact bounce (t = 0, v = 1, b = pi/2, rho_tot = rho_c, H = 0) and integrates
    backward (contraction, H < 0) and forward (expansion, H > 0) to verify:
      (i) exact constraint preservation,
      (ii) smooth nonsingular bounce with exact acceleration a''/a = 4 pi G0 (1+w) rho_m(0),
      (iii) exact classical Einstein-Friedmann recovery H^2 = (8 pi G0 / 3) rho_tot in the IR.
    """
    rho_c = 3.0 / (8.0 * math.pi * g0 * ell * ell)
    rho_lam = rho_lambda_frac * rho_c
    rho_m0 = rho_c - rho_lam  # Exact rho_tot(v=1) = rho_c at bounce (b = pi/2)

    def rhs(v: float, b: float) -> Tuple[float, float]:
        rho_m = rho_m0 * (v ** (-(1.0 + w_eos)))
        dv = (3.0 / ell) * v * math.sin(b) * math.cos(b)
        db = -4.0 * math.pi * g0 * ell * (1.0 + w_eos) * rho_m
        return dv, db

    def constraint_err(v: float, b: float) -> float:
        rho_tot = rho_m0 * (v ** (-(1.0 + w_eos))) + rho_lam
        return abs(math.sin(b) ** 2 - rho_tot / rho_c)

    # Exact bounce acceleration a''/a at t = 0 (v = 1, b = pi/2):
    # H = sin(b)cos(b)/ell => dH/dt = cos(2b)/ell * db/dt; at b = pi/2, cos(2b) = -1,
    # so dH/dt = +4 pi G0 (1 + w) rho_m0 = a''/a (since H = 0 at bounce!).
    a_ddot_over_a_analytic = 4.0 * math.pi * g0 * (1.0 + w_eos) * rho_m0

    # Integrate forward t in [0, t_span] and backward t in [0, -t_span]
    dt = t_span / steps
    max_constr = 0.0
    v_f, b_f = 1.0, 0.5 * math.pi
    v_prev, v_next = 1.0, 1.0
    for s in range(steps):
        k1 = rhs(v_f, b_f)
        k2 = rhs(v_f + 0.5 * dt * k1[0], b_f + 0.5 * dt * k1[1])
        k3 = rhs(v_f + 0.5 * dt * k2[0], b_f + 0.5 * dt * k2[1])
        k4 = rhs(v_f + dt * k3[0], b_f + dt * k3[1])
        v_f += (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
        b_f += (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
        if s == 0:
            v_next = v_f
        max_constr = max(max_constr, constraint_err(v_f, b_f))

    v_b, b_b = 1.0, 0.5 * math.pi
    for s in range(steps):
        k1 = rhs(v_b, b_b)
        k2 = rhs(v_b - 0.5 * dt * k1[0], b_b - 0.5 * dt * k1[1])
        k3 = rhs(v_b - 0.5 * dt * k2[0], b_b - 0.5 * dt * k2[1])
        k4 = rhs(v_b - dt * k3[0], b_b - dt * k3[1])
        v_b -= (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
        b_b -= (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
        if s == 0:
            v_prev = v_b
        max_constr = max(max_constr, constraint_err(v_b, b_b))

    # Numerical second derivative a''/a at bounce using a = v^(1/3)
    a_prev = v_prev ** (1.0 / 3.0)
    a_next = v_next ** (1.0 / 3.0)
    a_ddot_num = (a_next - 2.0 * 1.0 + a_prev) / (dt * dt)

    # IR Friedmann check at t = +t_span
    h_ir = math.sin(b_f) * math.cos(b_f) / ell
    rho_tot_ir = rho_m0 * (v_f ** (-(1.0 + w_eos))) + rho_lam
    h2_einstein = (8.0 * math.pi * g0 / 3.0) * rho_tot_ir
    h2_modified = h2_einstein * (1.0 - rho_tot_ir / rho_c)
    ir_ratio = (h_ir * h_ir) / h2_einstein
    exact_mod_err = abs(h_ir * h_ir - h2_modified) / h2_modified

    return {
        "w_eos": w_eos,
        "rho_c": rho_c,
        "a_min": 1.0,
        "a_final": v_f ** (1.0 / 3.0),
        "a_past": v_b ** (1.0 / 3.0),
        "a_ddot_bounce_num": a_ddot_num,
        "a_ddot_bounce_exact": a_ddot_over_a_analytic,
        "bounce_accel_rel_err": abs(a_ddot_num - a_ddot_over_a_analytic) / a_ddot_over_a_analytic,
        "rho_ir_over_rhoc": rho_tot_ir / rho_c,
        "h2_over_h2_einstein_ir": ir_ratio,
        "exact_modified_friedmann_rel_err": exact_mod_err,
        "max_constraint_err": max_constr,
    }
