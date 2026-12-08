"""Reusable zero-dependency finite-group helpers for coupled 2I spacetime-shift,
non-abelian lattice gauge, and dynamical Higgs-Yukawa QCA simulations (Paper V).

All operators are strictly local, strictly unitary, and derived directly from finite
group algebras without continuum PDEs or phenomenological steering heuristics.
"""
from __future__ import annotations

import math
from typing import List, Sequence, Tuple

from src.finite_groups import FiniteGroup, build_group_from_table
from src.wedderburn_and_spectra import CharacterTableResult


def build_q8() -> FiniteGroup:
    """Quaternion group Q_8 (order 8, minimal non-abelian subgroup of 2I and 2T_W)."""
    dec = [(1, 0), (-1, 0), (1, 1), (-1, 1), (1, 2), (-1, 2), (1, 3), (-1, 3)]

    def qmul(a: Tuple[int, int], b: Tuple[int, int]) -> Tuple[int, int]:
        sa, xa = a
        sb, xb = b
        s = sa * sb
        if xa == 0:
            return (s, xb)
        if xb == 0:
            return (s, xa)
        if xa == xb:
            return (-s, 0)
        if (xa, xb) in ((1, 2), (2, 3), (3, 1)):
            return (s, 6 - xa - xb)
        return (-s, 6 - xa - xb)

    return build_group_from_table("Q8", dec, qmul)


def q8_spin_half_matrices() -> List[Tuple[Tuple[complex, complex], Tuple[complex, complex]]]:
    """Faithful unitary 2x2 representation rho_2 : Q_8 -> SU(2).
    Ordering matches build_q8(): 0:1, 1:-1, 2:i, 3:-i, 4:j, 5:-j, 6:k, 7:-k.
    """
    return [
        ((1 + 0j, 0j), (0j, 1 + 0j)),        # 1
        ((-1 + 0j, 0j), (0j, -1 + 0j)),      # -1
        ((0j, -1j), (-1j, 0j)),              # i = -i sigma_x
        ((0j, 1j), (1j, 0j)),                # -i
        ((0j, -1 + 0j), (1 + 0j, 0j)),       # j = -i sigma_y
        ((0j, 1 + 0j), (-1 + 0j, 0j)),       # -j
        ((-1j, 0j), (0j, 1j)),               # k = -i sigma_z
        ((1j, 0j), (0j, -1j)),               # -k
    ]


def icosahedral_12a_unit_vectors() -> List[Tuple[float, float, float]]:
    """The 12 icosahedral unit spatial directions of the 12_a shell (q_0 = phi/2) of 2I."""
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    nrm = math.sqrt(1.0 + phi * phi)
    vecs: List[Tuple[float, float, float]] = []
    for s1 in (-1.0, 1.0):
        for s2 in (-1.0, 1.0):
            vecs.append((0.0, s1 / nrm, s2 * phi / nrm))
            vecs.append((s1 / nrm, s2 * phi / nrm, 0.0))
            vecs.append((s2 * phi / nrm, 0.0, s1 / nrm))
    return vecs


def biinvariant_link_kernel(
    group: FiniteGroup,
    ct: CharacterTableResult,
    irrep_phases: Sequence[complex],
) -> List[complex]:
    """Peter-Weyl convolution kernel K(g) = (1/|G|) sum_rho d_rho phase_rho chi_rho(g)
    implementing the bi-invariant link operator u_E = bigoplus_rho phase_rho Pi_rho.
    """
    inv_n = 1.0 / group.order
    k_vec = [0j] * group.order
    for h in range(group.order):
        ci = group.elem_to_class[h]
        k_vec[h] = sum(
            ir.degree * irrep_phases[r] * ir.class_values[ci]
            for r, ir in enumerate(ct.irreps)
        ) * inv_n
    return k_vec


def cayley_laplacian_eigs(
    group: FiniteGroup,
    ct: CharacterTableResult,
    gen_classes: Sequence[int],
) -> List[float]:
    """Normalized Cayley-Laplacian eigenvalues lambda_rho = 1 - (1/|S| d_rho) sum_{s in S} Re chi_rho(s)."""
    s_size = sum(len(group.classes[ci]) for ci in gen_classes)
    return [
        1.0 - sum(len(group.classes[ci]) * ir.class_values[ci].real for ci in gen_classes) / (s_size * ir.degree)
        for ir in ct.irreps
    ]
