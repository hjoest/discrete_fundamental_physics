"""Zero-dependency computational primitives for Companion Paper IX:
Non-Supersymmetric 2I Supertrace Finiteness, Simplicial Betti Hierarchies,
Induced Gravity, and Two-Loop R[Sigma(216)] WIMP-Multiplet Unification on (P, G_*, Z, <_Z).

All routines use only the Python 3 standard library and existing finite-group modules in src/.
"""
from __future__ import annotations

import cmath
import math
import random
from typing import Dict, List, Sequence, Tuple

from src.discrete_gravity import build_2i_quaternions
from src.finite_groups import build_s3, build_sigma216
from src.wedderburn_and_spectra import compute_wedderburn_blocks, solve_character_table

# Fundamental Paper I group orders and anchor scales
G3_ORDER: int = 120 * 648 * 27         # 2,099,520
G3_AB_ORDER: int = 27
GSTAR_ORDER: int = G3_ORDER * 3        # 6,298,560
MZ_GEV: float = 91.1876
MT_POLE_GEV: float = 172.69
MP_GEV: float = 0.938272088
MPL_GEV: float = 1.220890e19
MA0_GEV: float = MZ_GEV * G3_AB_ORDER                  # 2,462.0652 GeV
MFL_GEV: float = MZ_GEV * G3_ORDER * G3_AB_ORDER       # 5.16888e9 GeV
LAMBDA_UV_GEV: float = MZ_GEV * (G3_ORDER ** 2) / 8.0  # 5.02443e13 GeV


def _qkey(q: Tuple[float, float, float, float]) -> Tuple[float, float, float, float]:
    return (round(q[0], 6), round(q[1], 6), round(q[2], 6), round(q[3], 6))


def _qmul(
    a: Tuple[float, float, float, float],
    b: Tuple[float, float, float, float],
) -> Tuple[float, float, float, float]:
    return (
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
    )


# =============================================================================
# Experiment 1: Exact Non-SUSY 2I Antipodal Supertrace Finiteness & GW Sum Rule
# =============================================================================

def verify_2i_antipodal_supertrace_and_gw(max_k: int = 8) -> Dict[str, object]:
    """Compute exact 12_a Cayley-graph antipodal distance dist(+I_2, -I_2) on 2I,
    exact regular-representation supertraces STr_{z_spin}(Delta_{12a}^k) for k = 0..max_k,
    and the massless Gildener-Weinberg heavy-scalar sum-rule benchmark."""
    quats = build_2i_quaternions()
    n = len(quats)
    idx = {_qkey(q): i for i, q in enumerate(quats)}
    e_idx = idx[_qkey((1.0, 0.0, 0.0, 0.0))]
    minus_e_idx = idx[_qkey((-1.0, 0.0, 0.0, 0.0))]
    phi = 0.5 * (1.0 + math.sqrt(5.0))
    shell_12a = [i for i, q in enumerate(quats) if abs(q[0] - 0.5 * phi) < 1e-5]
    if len(shell_12a) != 12:
        raise RuntimeError(f"Expected 12 elements in 12_a shell, found {len(shell_12a)}")

    mul_table = [[idx[_qkey(_qmul(quats[i], quats[j]))] for j in range(n)] for i in range(n)]

    # Exact BFS distance and exact count of minimal geodesics from +I_2 to -I_2
    dist = {e_idx: 0}
    ways = {e_idx: 1}
    frontier = [e_idx]
    while frontier:
        nxt: List[int] = []
        for u in frontier:
            du = dist[u]
            for s in shell_12a:
                v = mul_table[u][s]
                if v not in dist:
                    dist[v] = du + 1
                    ways[v] = ways[u]
                    nxt.append(v)
                elif dist[v] == du + 1:
                    ways[v] += ways[u]
        frontier = nxt

    antipodal_dist = dist[minus_e_idx]
    antipodal_geodesics = ways[minus_e_idx]

    # Exact STr_{z_spin}(Delta_{12a}^k) = Tr_reg(L_{-I} Delta^k) = 120 * [Delta^k]_{-I_2}
    vec = [0.0] * n
    vec[e_idx] = 1.0
    rows: List[Dict[str, float]] = []
    for k in range(max_k + 1):
        rows.append(
            {
                "k": k,
                "tr": n * vec[e_idx],
                "str": n * vec[minus_e_idx],
            }
        )
        nxt_vec = list(vec)
        for g in range(n):
            val = vec[g]
            if val != 0.0:
                c = -val / 12.0
                for s in shell_12a:
                    nxt_vec[mul_table[s][g]] += c
        vec = nxt_vec

    # Closed-form exact k=5 supertrace: (-1)^5 * 120 * N_geo / 12^5 = -120 * 12 / 12^5 = -5 / 864
    exact_str_k5 = -120.0 * antipodal_geodesics / (12.0 ** 5)

    # Massless Gildener-Weinberg sum-rule diagnostic for heavy scalar mass M_S
    v_ew = 246.22
    m_h = 125.10
    m_w = 80.379
    m_t = 172.5
    rhs_gw = 8.0 * (math.pi ** 2) * (v_ew ** 2) * (m_h ** 2) + 12.0 * (m_t ** 4) - 6.0 * (m_w ** 4) - 3.0 * (MZ_GEV ** 4)
    m_gw_4 = (rhs_gw / 4.0) ** 0.25
    m_gw_7 = (rhs_gw / 7.0) ** 0.25
    little_hierarchy = (v_ew / MA0_GEV) ** 2

    return {
        "antipodal_dist": antipodal_dist,
        "antipodal_geodesics": antipodal_geodesics,
        "rows": rows,
        "exact_str_k5": exact_str_k5,
        "m_gw_4_gev": m_gw_4,
        "m_gw_7_gev": m_gw_7,
        "little_hierarchy_ratio": little_hierarchy,
    }


# =============================================================================
# Experiment 2: Simplicial Betti-Weight Hierarchy Theorem & Brute-Force K_4
# =============================================================================

def verify_simplicial_betti_hierarchies() -> Dict[str, object]:
    """Verify exact Betti numbers b_1(Gamma) = E - V + 1 across elementary causal/simplicial
    complexes, brute-force confirm P_flat(S_3, K_4) = 6^-3, and audit Paper I hierarchy ratios."""
    complexes = [
        ("2-step causal diamond", 4, 4),
        ("Double-diamond (2-loop)", 5, 6),
        ("3-simplex K_4", 4, 6),
        ("3-cube Q_3", 8, 12),
        ("4-simplex K_5 (Delta_4)", 5, 10),
        ("4-cube Q_4", 16, 32),
    ]
    table = []
    for name, v, e in complexes:
        b1 = e - v + 1
        table.append(
            {
                "name": name,
                "V": v,
                "E": e,
                "b1": b1,
                "g3_weight": float(G3_ORDER) ** (-b1),
                "gstar_weight": float(GSTAR_ORDER) ** (-b1),
            }
        )

    # Brute-force check on K_4 (V=4, E=6, b_1=3) over non-abelian S_3 (6^6 = 46,656 assignments)
    s3 = build_s3()
    inv = s3.inv
    mul = s3.mult
    n_flat_k4 = 0
    for e01 in range(6):
        for e02 in range(6):
            e12 = mul[inv[e01]][e02]
            for e03 in range(6):
                e13 = mul[inv[e01]][e03]
                e23 = mul[inv[e02]][e03]
                if mul[e12][e23] == e13:
                    n_flat_k4 += 1
    p_flat_k4_s3 = n_flat_k4 / (6.0 ** 6)
    p_flat_k4_exact = 6.0 ** (-3)

    alpha_g_exp = (MP_GEV / MPL_GEV) ** 2
    alpha_g_delta4_half = 0.5 * (float(G3_ORDER) ** (-6))
    e_lam_mev = MZ_GEV * (float(GSTAR_ORDER) ** (-2)) * 1.0e12

    return {
        "table": table,
        "k4_s3_flat_count": n_flat_k4,
        "k4_s3_p_flat": p_flat_k4_s3,
        "k4_s3_exact": p_flat_k4_exact,
        "k4_s3_err": abs(p_flat_k4_s3 - p_flat_k4_exact),
        "alpha_g_exp": alpha_g_exp,
        "alpha_g_delta4_half": alpha_g_delta4_half,
        "alpha_g_rel_err": (alpha_g_delta4_half / alpha_g_exp) - 1.0,
        "e_lam_mev": e_lam_mev,
        "linkwise_z2_quotient_k5": 2 ** 6,
    }


# =============================================================================
# Experiment 3: Sakharov Induced Gravity Bracket on R[G_3], R[G_*], R[G_3]^2
# =============================================================================

def compute_sakharov_induced_gravity_bracket() -> Dict[str, object]:
    """Compare single-link R[G_3], R[G_*] vs. causal-diamond pair R[G_3]^2, R[G_*]^2
    in Sakharov 1-loop induced gravity against Paper I's M_Pl / Lambda."""
    target_ratio = MPL_GEV / LAMBDA_UV_GEV
    target_sq = target_ratio ** 2
    exact_identity_sq = 128.0 * ((MP_GEV / MZ_GEV) ** 2) * (float(G3_ORDER) ** 2)

    rows = []
    for label, n_tot in [
        ("Single link R[G_3]", float(G3_ORDER)),
        ("Single link R[G_*]", float(GSTAR_ORDER)),
        ("Causal-diamond pair R[G_3]^2", float(G3_ORDER) ** 2),
        ("Causal-diamond pair R[G_*]^2", float(GSTAR_ORDER) ** 2),
    ]:
        n_b = 0.5 * n_tot
        n_f = 0.5 * n_tot
        # Minimal scalars (+1/6 per real dof) + fermions (+1/24 per real dof)
        c_min = (1.0 / 6.0) * n_b + (1.0 / 24.0) * n_f
        # Conformal scalars (xi = 1/6 => 0) + fermions only (+1/24 per real dof)
        c_conf = (1.0 / 24.0) * n_f
        m_min = math.sqrt(c_min / math.pi)
        m_conf = math.sqrt(c_conf / math.pi)
        rows.append(
            {
                "label": label,
                "n_tot": n_tot,
                "m_pl_over_lam_min": m_min,
                "m_pl_over_lam_conf": m_conf,
                "ratio_min": m_min / target_ratio,
                "ratio_conf": m_conf / target_ratio,
            }
        )
    return {
        "target_ratio": target_ratio,
        "target_sq": target_sq,
        "exact_identity_sq": exact_identity_sq,
        "rows": rows,
    }


# =============================================================================
# Experiment 4: Two-Loop R[Sigma(216)] WIMP-Multiplet Unification & Higgs Portal
# =============================================================================

def _hulthen_S(v_rel: float, alpha_eff: float, m_med: float, m_dm: float) -> float:
    eps_v = (v_rel / 2.0) / abs(alpha_eff)
    eps_phi = m_med / m_dm
    eps_star = (math.pi ** 2 / 6.0) * (eps_phi / abs(alpha_eff))
    arg_sh = min(100.0, 2.0 * math.pi * eps_v / eps_star)
    if alpha_eff > 0:
        inside = 1.0 / eps_star - (eps_v / eps_star) ** 2
        cos_t = (
            math.cos(2.0 * math.pi * math.sqrt(inside))
            if inside >= 0
            else math.cosh(2.0 * math.pi * math.sqrt(-inside))
        )
        return (math.pi / eps_v) * math.sinh(arg_sh) / (math.cosh(arg_sh) - cos_t)
    inside = 1.0 / eps_star + (eps_v / eps_star) ** 2
    cosh_t = math.cosh(2.0 * math.pi * math.sqrt(inside))
    return (math.pi / eps_v) * math.sinh(arg_sh) / (cosh_t - math.cosh(arg_sh))


def audit_wimp_multiplet_unification_and_portal(n_steps: int = 600) -> Dict[str, object]:
    """Run exact R[Sigma(216)] Wedderburn decomposition, upward and downward 2-loop gauge
    unification across WIMP-multiplet cases, and coupled 2-loop Higgs criticality +
    Sommerfeld relic density + LZ direct detection across lambda_{H Phi} in [0, 0.425]."""
    g216 = build_sigma216()
    ct216 = solve_character_table(g216)
    blocks216 = [str(b) for b in compute_wedderburn_blocks(ct216.irreps)]

    inv_16pi2 = 1.0 / (16.0 * math.pi * math.pi)
    inv_16pi2_sq = inv_16pi2 * inv_16pi2

    # PDG 2024 MS-bar inputs at M_Z
    a_em_mz_inv = 127.951
    sin2_mz = 0.23122
    a_s_mz = 0.11800
    a2_mz_inv = a_em_mz_inv * sin2_mz
    a1_mz_inv = (3.0 / 5.0) * a_em_mz_inv * (1.0 - sin2_mz)
    a3_mz_inv = 1.0 / a_s_mz
    g1_mz = math.sqrt(4.0 * math.pi / a1_mz_inv)
    g2_mz = math.sqrt(4.0 * math.pi / a2_mz_inv)
    g3_mz = math.sqrt(4.0 * math.pi / a3_mz_inv)
    yt_mz = 0.990

    def run_upward(db_ma: Tuple[float, float, float], dB_ma: Tuple[float, float, float]) -> Dict[str, float]:
        st = (g1_mz, g2_mz, g3_mz, yt_mz)

        def rhs(s, n_h: int, top_act: bool, above_ma: bool):
            g1, g2, g3, yt = s
            db = db_ma if above_ma else (0.0, 0.0, 0.0)
            dB = dB_ma if above_ma else (0.0, 0.0, 0.0)
            b1 = 4.0 + 0.1 * n_h - (0.0 if top_act else 17.0 / 30.0) + db[0]
            b2 = -10.0 / 3.0 + (1.0 / 6.0) * n_h - (0.0 if top_act else 0.5) + db[1]
            b3 = -7.0 - (0.0 if top_act else 2.0 / 3.0) + db[2]
            B = [
                [3.8 + 0.18 * n_h + dB[0], 1.8 + 0.9 * n_h, 8.8],
                [0.6 + 0.3 * n_h, 11.0 / 3.0 + (13.0 / 6.0) * n_h + dB[1], 12.0],
                [1.1, 4.5, (-26.0 if top_act else -116.0 / 3.0) + dB[2]],
            ]
            gs = (g1, g2, g3)
            g2s = (g1 * g1, g2 * g2, g3 * g3)
            bs = (b1, b2, b3)
            cy = (1.7 * yt * yt, 1.5 * yt * yt, 2.0 * yt * yt)
            dg = [
                inv_16pi2 * bs[i] * gs[i] ** 3
                + inv_16pi2_sq * gs[i] ** 3 * (sum(B[i][j] * g2s[j] for j in range(3)) - cy[i])
                for i in range(3)
            ]
            dyt = inv_16pi2 * yt * (4.5 * yt * yt - 0.85 * g2s[0] - 2.25 * g2s[1] - 8.0 * g2s[2])
            return (dg[0], dg[1], dg[2], dyt)

        segs = [
            (MZ_GEV, 172.5, 1, False, False),
            (172.5, MA0_GEV, 1, True, False),
            (MA0_GEV, MFL_GEV, 2, True, True),
            (MFL_GEV, LAMBDA_UV_GEV, 18, True, True),
        ]
        for mu_lo, mu_hi, nh, ta, ama in segs:
            dt = (math.log(mu_hi) - math.log(mu_lo)) / n_steps
            for _ in range(n_steps):
                k1 = rhs(st, nh, ta, ama)
                s2 = tuple(st[i] + 0.5 * dt * k1[i] for i in range(4))
                k2 = rhs(s2, nh, ta, ama)
                s3 = tuple(st[i] + 0.5 * dt * k2[i] for i in range(4))
                k3 = rhs(s3, nh, ta, ama)
                s4 = tuple(st[i] + dt * k3[i] for i in range(4))
                k4 = rhs(s4, nh, ta, ama)
                st = tuple(st[i] + (dt / 6.0) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(4))
        a_lam = tuple(4.0 * math.pi / (st[i] ** 2) for i in range(3))
        return {
            "a1_lam": a_lam[0],
            "a2_lam": a_lam[1],
            "a3_lam": a_lam[2],
            "spread": max(a_lam) - min(a_lam),
        }

    def run_downward(
        aU_inv: float,
        db_ma: Tuple[float, float, float],
        dB_ma: Tuple[float, float, float],
        yd_over_ye_uv: float = 1.0,
    ) -> Dict[str, float]:
        g_u = math.sqrt(4.0 * math.pi / aU_inv)

        def rhs(st, n_h: int, top_act: bool, above_ma: bool):
            g1, g2, g3, yt, yb, ytau = st
            db = db_ma if above_ma else (0.0, 0.0, 0.0)
            dB = dB_ma if above_ma else (0.0, 0.0, 0.0)
            b1 = 4.0 + 0.1 * n_h - (0.0 if top_act else 17.0 / 30.0) + db[0]
            b2 = -10.0 / 3.0 + (1.0 / 6.0) * n_h - (0.0 if top_act else 0.5) + db[1]
            b3 = -7.0 - (0.0 if top_act else 2.0 / 3.0) + db[2]
            B = [
                [3.8 + 0.18 * n_h + dB[0], 1.8 + 0.9 * n_h, 8.8],
                [0.6 + 0.3 * n_h, 11.0 / 3.0 + (13.0 / 6.0) * n_h + dB[1], 12.0],
                [1.1, 4.5, (-26.0 if top_act else -116.0 / 3.0) + dB[2]],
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
            qcd2 = -108.0 if top_act else -(404.0 / 3.0 - 200.0 / 9.0)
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
            return (
                dg[0], dg[1], dg[2],
                yt * (inv_16pi2 * b1_yt + inv_16pi2_sq * b2_yt),
                yb * (inv_16pi2 * b1_yb + inv_16pi2_sq * b2_yb),
                ytau * (inv_16pi2 * b1_ytau + inv_16pi2_sq * b2_ytau),
            )

        cos_b = 1.0 / math.sqrt(1.0 + 3600.0)
        sin_b = 60.0 * cos_b

        def run_once(yt0: float, yb0: float):
            st = (g_u, g_u, g_u, yt0, yb0 * yd_over_ye_uv, yb0)
            segs = [
                (LAMBDA_UV_GEV, MFL_GEV, 18, True, True, False),
                (MFL_GEV, MA0_GEV, 2, True, True, True),
                (MA0_GEV, 172.5, 1, True, False, False),
                (172.5, MZ_GEV, 1, False, False, False),
            ]
            for mu_hi, mu_lo, nh, ta, ama, m2h in segs:
                dt = (math.log(mu_lo) - math.log(mu_hi)) / n_steps
                for _ in range(n_steps):
                    k1 = rhs(st, nh, ta, ama)
                    s2 = tuple(st[i] + 0.5 * dt * k1[i] for i in range(6))
                    k2 = rhs(s2, nh, ta, ama)
                    s3 = tuple(st[i] + 0.5 * dt * k2[i] for i in range(6))
                    k3 = rhs(s3, nh, ta, ama)
                    s4 = tuple(st[i] + dt * k3[i] for i in range(6))
                    k4 = rhs(s4, nh, ta, ama)
                    st = tuple(st[i] + (dt / 6.0) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(6))
                if m2h:
                    g1, g2, g3, yt, yb, ytau = st
                    st = (g1, g2, g3, yt * sin_b, yb * cos_b, ytau * cos_b)
            return st

        yt0, yb0 = 0.52, 0.45
        for _ in range(14):
            g1, g2, g3, yt, yb, ytau = run_once(yt0, yb0)
            yt0 *= (0.990 / max(yt, 1e-6)) ** 0.45
            yb0 *= (0.01021 / max(ytau, 1e-6)) ** 0.45
        g1, g2, g3, yt, yb, ytau = run_once(yt0, yb0)
        g_y = math.sqrt(0.6) * g1
        return {
            "sin2": g_y ** 2 / (g2 ** 2 + g_y ** 2),
            "alpha_s": g3 ** 2 / (4.0 * math.pi),
            "alpha_em0": (4.0 * math.pi) * (g2 ** 2 + g_y ** 2) / (g2 ** 2 * g_y ** 2) + 9.067,
            "R_de": yb / ytau,
        }

    # Unification scenarios
    model_specs = [
        ("Case 0: Paper I (db2=0, omitted)", 116.0 / 3.0, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)),
        ("Case 1: +Phi_DM alone (db2=+1/3)", 116.0 / 3.0, (0.0, 1.0 / 3.0, 0.0), (0.0, 28.0 / 3.0, 0.0)),
        ("Case 4: +Phi_DM + 1x S^+- + Omega_8", 37.0, (0.2, 1.0 / 3.0, 0.5), (36.0 / 25.0, 28.0 / 3.0, 21.0)),
        ("Case 8: +Phi_DM + 2x S^+- + Omega_8", 37.0, (0.4, 1.0 / 3.0, 0.5), (72.0 / 25.0, 28.0 / 3.0, 21.0)),
    ]
    unif_rows = []
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    for name, au, db, dB in model_specs:
        up = run_upward(db, dB)
        dn = run_downward(au, db, dB, yd_over_ye_uv=1.0)
        dn_rw = run_downward(au, db, dB, yd_over_ye_uv=inv_sqrt2)
        unif_rows.append({"name": name, "aU_inv": au, **up, **dn, "R_de_rw": dn_rw["R_de"]})

    # Coupled 2-loop Higgs criticality & WIMP portal scan (Case 8 multiplet)
    gY_mt = 0.35830
    g1_mt = math.sqrt(5.0 / 3.0) * gY_mt
    g2_mt = 0.64779
    g3_mt = 1.1666
    yt_mt = 0.93690
    db8 = (0.4, 1.0 / 3.0, 0.5)
    dB8 = (72.0 / 25.0, 28.0 / 3.0, 21.0)

    def solve_portal_point(lam_hp0: float) -> Dict[str, float]:
        def run_up_lam(mh_val: float) -> Tuple[float, float]:
            lam_mt = 0.12604 + 0.00206 * (mh_val - 125.15)
            st = (g1_mt, g2_mt, g3_mt, yt_mt, lam_mt, 0.0, 0.0)

            def rhs(s, above: bool):
                g1, g2, g3, yt, lam, lhp, lphi = s
                n_h = 2 if above else 1
                db = db8 if above else (0.0, 0.0, 0.0)
                dB = dB8 if above else (0.0, 0.0, 0.0)
                b1 = 4.0 + 0.1 * n_h + db[0]
                b2 = -10.0 / 3.0 + (1.0 / 6.0) * n_h + db[1]
                b3 = -7.0 + db[2]
                B = [
                    [3.8 + 0.18 * n_h + dB[0], 1.8 + 0.9 * n_h, 8.8],
                    [0.6 + 0.3 * n_h, 11.0 / 3.0 + (13.0 / 6.0) * n_h + dB[1], 12.0],
                    [1.1, 4.5, -26.0 + dB[2]],
                ]
                gs = (g1, g2, g3)
                g2s = (g1 * g1, g2 * g2, g3 * g3)
                yt2 = yt * yt
                cy = (1.7 * yt2, 1.5 * yt2, 2.0 * yt2)
                bs = (b1, b2, b3)
                dg = [
                    inv_16pi2 * bs[i] * gs[i] ** 3
                    + inv_16pi2_sq * gs[i] ** 3 * (sum(B[i][j] * g2s[j] for j in range(3)) - cy[i])
                    for i in range(3)
                ]
                dyt = yt * (
                    inv_16pi2 * (4.5 * yt2 - 0.85 * g2s[0] - 2.25 * g2s[1] - 8.0 * g2s[2])
                    + inv_16pi2_sq * (
                        -108.0 * g2s[2] ** 2 + 9.0 * g2s[2] * g2s[1] + (19.0 / 15.0) * g2s[2] * g2s[0]
                        - 5.75 * g2s[1] ** 2 + (1187.0 / 600.0) * g2s[0] ** 2
                        + 36.0 * g2s[2] * yt2 + (225.0 / 16.0) * g2s[1] * yt2 + (393.0 / 80.0) * g2s[0] * yt2
                        - 12.0 * yt2 ** 2 + 6.0 * lam * lam - 12.0 * lam * yt2
                    )
                )
                gY2 = 0.6 * g2s[0]
                b1_lam = (
                    24.0 * lam * lam
                    - (3.0 * gY2 + 9.0 * g2s[1] - 12.0 * yt2) * lam
                    + 0.375 * (gY2 ** 2 + 2.0 * gY2 * g2s[1] + 3.0 * g2s[1] ** 2)
                    - 6.0 * yt2 ** 2
                    + (1.5 * lhp * lhp if above else 0.0)
                )
                b2_lam = (
                    -312.0 * lam ** 3
                    + 36.0 * lam ** 2 * (gY2 + 3.0 * g2s[1])
                    - 144.0 * lam ** 2 * yt2
                    + lam * (
                        (629.0 / 24.0) * gY2 ** 2 + (39.0 / 4.0) * gY2 * g2s[1] - (73.0 / 8.0) * g2s[1] ** 2
                        + 80.0 * g2s[2] * yt2 + (45.0 / 2.0) * g2s[1] * yt2 + (85.0 / 6.0) * gY2 * yt2
                        - 3.0 * yt2 ** 2
                    )
                    - (379.0 / 24.0) * gY2 ** 3 - (559.0 / 24.0) * gY2 ** 2 * g2s[1]
                    - (289.0 / 24.0) * gY2 * g2s[1] ** 2 + (305.0 / 8.0) * g2s[1] ** 3
                    - (19.0 / 4.0) * gY2 ** 2 * yt2 + (21.0 / 2.0) * gY2 * g2s[1] * yt2 - (9.0 / 4.0) * g2s[1] ** 2 * yt2
                    - (8.0 / 3.0) * gY2 * yt2 ** 2 - 32.0 * g2s[2] * yt2 ** 2 + 30.0 * yt2 ** 3
                )
                dlam = inv_16pi2 * b1_lam + inv_16pi2_sq * b2_lam
                if above:
                    dlhp = inv_16pi2 * (
                        lhp * (12.0 * lam + 10.0 * lphi + 4.0 * lhp + 6.0 * yt2 - 1.5 * gY2 - 16.5 * g2s[1])
                        + 6.0 * g2s[1] ** 2
                    )
                    dlphi = inv_16pi2 * (
                        22.0 * lphi * lphi + 2.0 * lhp * lhp - 24.0 * g2s[1] * lphi + 12.0 * g2s[1] ** 2
                    )
                else:
                    dlhp = dlphi = 0.0
                return (dg[0], dg[1], dg[2], dyt, dlam, dlhp, dlphi)

            for mu_lo, mu_hi, above in [(MT_POLE_GEV, MA0_GEV, False), (MA0_GEV, MFL_GEV, True)]:
                if above:
                    st = (st[0], st[1], st[2], st[3], st[4], lam_hp0, 0.10)
                dt = (math.log(mu_hi) - math.log(mu_lo)) / n_steps
                for _ in range(n_steps):
                    k1 = rhs(st, above)
                    s2 = tuple(st[i] + 0.5 * dt * k1[i] for i in range(7))
                    k2 = rhs(s2, above)
                    s3 = tuple(st[i] + 0.5 * dt * k2[i] for i in range(7))
                    k3 = rhs(s3, above)
                    s4 = tuple(st[i] + dt * k3[i] for i in range(7))
                    k4 = rhs(s4, above)
                    st = tuple(st[i] + (dt / 6.0) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(7))
            return st[4], st[5]

        lo, hi = 90.0, 140.0
        for _ in range(26):
            mid = 0.5 * (lo + hi)
            lm, _ = run_up_lam(mid)
            if lm < 0.0:
                lo = mid
            else:
                hi = mid
        mh_crit = 0.5 * (lo + hi)
        lam_125, lhp_fl = run_up_lam(125.10)

        # Single-channel Hulthen Sommerfeld relic density + EW/tree direct detection
        alpha_2 = (1.0 / 127.951) / 0.23122
        g2 = math.sqrt(4.0 * math.pi * alpha_2)
        w_gauge = (24.0 / 192.0) * (g2 ** 4)
        w_portal = (4.0 / 192.0) * (lam_hp0 ** 2)
        w_tot = w_gauge + w_portal
        f0 = ((8.0 / 192.0) * (g2 ** 4) + w_portal) / w_tot
        f1 = ((4.0 / 192.0) * (g2 ** 4)) / w_tot
        f2 = ((12.0 / 192.0) * (g2 ** 4)) / w_tot
        sv_tree = w_tot / (math.pi * MA0_GEV * MA0_GEV)
        xf = 25.5
        for _ in range(8):
            num = den = 0.0
            for i in range(1, 150):
                v = i * 0.01
                w_mb = (v * v) * math.exp(-xf * v * v / 4.0)
                s0 = _hulthen_S(v, +2.0 * alpha_2, 80.379, MA0_GEV)
                s1 = _hulthen_S(v, +1.0 * alpha_2, 80.379, MA0_GEV)
                s2 = _hulthen_S(v, -1.0 * alpha_2, 80.379, MA0_GEV)
                num += w_mb * (f0 * s0 + f1 * s1 + f2 * s2)
                den += w_mb
            s_avg = num / den
            sv_eff = sv_tree * s_avg
            xf = math.log(0.038 * 3.0 * MPL_GEV * MA0_GEV * sv_eff / math.sqrt(106.75 * xf))
        omega_h2 = (1.07e9 * xf) / (math.sqrt(106.75) * MPL_GEV * sv_eff)

        f_n, m_n, m_h, hbar_c = 0.30, 0.9389, 125.10, 1.97327e-14
        amp_tree = lam_hp0 * f_n * m_n / (m_h * m_h)
        amp_ew = math.sqrt(1.2e-47 / (hbar_c ** 2 * (m_n ** 2) / (4.0 * math.pi * MA0_GEV ** 2)))
        sigma_si = (m_n ** 2 / (4.0 * math.pi * MA0_GEV ** 2)) * ((amp_tree + amp_ew) ** 2) * (hbar_c ** 2)
        return {
            "lam_hp0": lam_hp0,
            "lhp_fl": lhp_fl,
            "mh_crit_gev": mh_crit,
            "lam_fl_at_125": lam_125,
            "omega_h2_single_ch": omega_h2,
            "sigma_si_cm2": sigma_si,
            "lz_ratio": sigma_si / 7.40e-46,
        }

    portal_rows = [solve_portal_point(v) for v in (0.00, 0.10, 0.20, 0.30, 0.425)]

    return {
        "sigma216_order": g216.order,
        "sigma216_blocks": blocks216,
        "unif_rows": unif_rows,
        "portal_rows": portal_rows,
    }


# =============================================================================
# Experiment 5: Renormalizable Delta(27)_f Quartic Triplet Alignment No-Go
# =============================================================================

def audit_delta27_quartic_koide_nogo(seed: int = 27) -> Dict[str, object]:
    """Verify invariance of I_4 = sum phi_i^2 phi_j^* phi_k^* under Delta(27)_f and
    globally minimize the renormalizable quartic potential on S^5 across (l2, l4, alpha)."""
    w = cmath.exp(2j * math.pi / 3.0)

    def apply_uf(v: Tuple[complex, complex, complex]) -> Tuple[complex, complex, complex]:
        return (v[0], w * v[1], (w * w) * v[2])

    def apply_vf(v: Tuple[complex, complex, complex]) -> Tuple[complex, complex, complex]:
        return (v[1], v[2], v[0])

    def i4(v: Sequence[complex]) -> complex:
        return (
            (v[0] ** 2) * v[1].conjugate() * v[2].conjugate()
            + (v[1] ** 2) * v[2].conjugate() * v[0].conjugate()
            + (v[2] ** 2) * v[0].conjugate() * v[1].conjugate()
        )

    probe = (0.7 + 0.2j, -0.4 + 0.5j, 0.3 - 0.8j)
    err_uf = abs(i4(apply_uf(probe)) - i4(probe))
    err_vf = abs(i4(apply_vf(probe)) - i4(probe))

    rng = random.Random(seed)
    rows = []
    for label, l2, l4, alpha in [
        ("l2=+1, l4=0 (pure symmetric)", 1.0, 0.0, 0.0),
        ("l2=-1, l4=0 (equal-norm)", -1.0, 0.0, 0.0),
        ("l2=0, l4=-1, alpha=0", 0.0, -1.0, 0.0),
        ("l2=0, l4=+1, alpha=0", 0.0, 1.0, 0.0),
        ("l2=+1, l4=-2, alpha=0", 1.0, -2.0, 0.0),
        ("l2=-1, l4=-1, alpha=pi/3", -1.0, -1.0, math.pi / 3.0),
    ]:
        ca = cmath.exp(1j * alpha)
        best_e = 1e9
        best_r = (0.0, 0.0, 1.0)
        best_q = 1.0
        for _ in range(90):
            z = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(3)]
            nrm = math.sqrt(sum(abs(x) ** 2 for x in z))
            z = [x / nrm for x in z]
            step = 0.25
            for _it in range(220):
                def eng(zz: List[complex]) -> float:
                    a2 = [abs(x) ** 2 for x in zz]
                    s2 = a2[0] * a2[1] + a2[1] * a2[2] + a2[2] * a2[0]
                    return l2 * s2 + l4 * (ca * i4(zz)).real

                e0 = eng(z)
                improved = False
                for _t in range(8):
                    cand = [z[k] + step * complex(rng.gauss(0, 1), rng.gauss(0, 1)) for k in range(3)]
                    cn = math.sqrt(sum(abs(x) ** 2 for x in cand))
                    cand = [x / cn for x in cand]
                    ec = eng(cand)
                    if ec < e0:
                        z = cand
                        e0 = ec
                        improved = True
                if not improved:
                    step *= 0.72
                    if step < 1e-6:
                        break
            rs = tuple(sorted(abs(x) for x in z))
            qv = sum(r * r for r in rs) / (sum(rs) ** 2)
            if e0 < best_e:
                best_e = e0
                best_r = rs
                best_q = qv
        rows.append({"label": label, "min_val": best_e, "moduli": best_r, "Q": best_q})

    me, mmu, mtau = 0.51099895, 105.6583755, 1776.86
    rs_exp = [math.sqrt(me), math.sqrt(mmu), math.sqrt(mtau)]
    n_exp = math.sqrt(sum(r * r for r in rs_exp))
    rs_exp = [r / n_exp for r in rs_exp]
    q_exp = sum(r * r for r in rs_exp) / (sum(rs_exp) ** 2)
    return {
        "i4_err_uf": err_uf,
        "i4_err_vf": err_vf,
        "rows": rows,
        "exp_moduli": tuple(rs_exp),
        "exp_Q": q_exp,
    }
