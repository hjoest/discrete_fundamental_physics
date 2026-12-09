/*
MIT License

Copyright (c) 2026 Holger Joest

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
*/
"use strict";

import {
  G1_CAYLEY_KERNEL,
  G1_VEC,
  G2_IS_COLOR_TRIPLET,
  GSTAR_DERIVED_SCALES,
  M_Z_ANCHOR_GEV,
  STEP_DT,
  intertwiner2I,
  normVec3,
  registerContinuumRelativisticEngine,
  state
} from "./discrete_fundamental_physics.js";

// ============================================================================
// PAPER V IR SEMICLASSICAL / CONTINUUM RELATIVISTIC PLUGIN
// (Strictly separated from pure 2I Cayley-graph core engine)
// ============================================================================
// Loaded after discrete_fundamental_physics.js. Implements the long-wavelength
// (|k|a << 1) IR semiclassical limit justified by Paper V:
//   - Prop. 3.4: 2I 12_a-shell dispersion is rotationally isotropic through O(|k|^4)
//                (5,141x lower anisotropy than a cubic lattice).
//   - Prop. 2.20: Chiral Higgs-Yukawa coin opens mass gap m_f = y_f v / sqrt(2)
//                 with continuous group velocity beta = |p|/E and discrete Zitterbewegung.
//   - Thm. 3.1:  Unitary t-design equivalence (2I 5-design, Sigma(216x3) 2-design)
//                matches tree-level spin/color averages to SU(2) x SU(3) Haar integrals.
//   - Cor. 2.21: Direct 3D U^t phase-space factors (beta^3 scalar, beta(3-beta^2)/2 vector)
//                and 1/t suppression of sub-threshold channels (sqrt(s) < sum m_out).
//
// Disclosed IR continuum approximations still used in this layer:
//   1. Exact continuous Lorentz boosts Lambda(beta_CM) for arbitrary lab frames
//      (discrete 2I lattice breaks continuous boost symmetry at UV scales |k|a ~ 1).
//   2. Hard 2*Gamma_X Breit-Wigner window and 1-vertex on-shell kinematics.

const PAPER_V_IR_METADATA = Object.freeze({
  modeLabel: "Relativistic Continuum Limit (Paper V)",
  derivedFromDiscrete: [
    "Prop. 3.4: 2I 12_a spherical 5-design dispersion isotropy to O(|k|^6)",
    "Prop. 2.20: Radial chiral Higgs-Yukawa mass gap and discrete Zitterbewegung",
    "Thm. 3.1: Unitary t-design equivalence (2I 5-design, Sigma(216x3) 2-design)",
    "Cor. 2.21: 3D discrete-lattice U^t phase space (beta^3, beta(3-beta^2)/2) & 1/t threshold cutoff"
  ],
  continuumApproximations: [
    "Continuous Lorentz boosts Lambda(beta_CM) for arbitrary lab frame velocities",
    "Sharp 2*Gamma_X Breit-Wigner pole window instead of multi-step Fock-space lineshape"
  ]
});

// Paper V physical Breit-Wigner total widths Gamma_X (GeV) for unstable resonances:
const RESONANCE_WIDTH_GEV = {
  z_boson: 2.523,
  w_plus: 2.115,
  w_minus: 2.115,
  higgs_00: 0.00435,
  heavy_higgs_A0: 185.0,
  heavy_higgs_H0: 185.0,
  heavy_higgs_plus: 185.0,
  heavy_higgs_minus: 185.0,
  quark_tR: 1.38, quark_tG: 1.38, quark_tB: 1.38,
  antiquark_tR: 1.38, antiquark_tG: 1.38, antiquark_tB: 1.38
};

function sliderToEnergyGeV(sp, sliderVal) {
  const u = Math.max(0, Math.min(100, Number(sliderVal))) / 100;
  const m0 = sp.restMassGeV;
  const eMax = 50 * M_Z_ANCHOR_GEV;
  if (m0 > 0) {
    if (u <= 0.005) return m0;
    // Map u in (0, 1] logarithmically from m_0 up to eMax so E(u) / m_0 is scale-invariant.
    return m0 * Math.pow(eMax / m0, u);
  }
  // Massless particle (m_0 = 0): sweep beam energy from the G_*-derived electron mass scale m_e up to eMax.
  const eMin = GSTAR_DERIVED_SCALES.leptonGenMassGeV[0];
  return eMin * Math.pow(eMax / eMin, u);
}

function computeBeamKinematics(sp, sliderVal) {
  const energyGeV = sliderToEnergyGeV(sp, sliderVal);
  const m0 = sp.restMassGeV;
  if (m0 <= 0) {
    return {
      energyGeV,
      gamma: Infinity,
      beta: 1.0,
      momentumGeV: energyGeV,
      isMassless: true
    };
  }
  const gamma = Math.max(1.0, energyGeV / m0);
  const beta = gamma <= 1.000001 ? 0.0 : Math.sqrt(Math.max(0, 1.0 - 1.0 / (gamma * gamma)));
  const momentumGeV = Math.sqrt(Math.max(0, energyGeV * energyGeV - m0 * m0));
  return {
    energyGeV,
    gamma,
    beta,
    momentumGeV,
    isMassless: false
  };
}

// Relativistic 4-momentum (energy-momentum) on-shell & Breit-Wigner resonance check:
function checkContinuumChannelKinematics(ray, sqrtSGeV, isFreePropagation) {
  const threshGeV = ray.reduce((s, r) => s + (r.species.restMassGeV || 0), 0);
  if (isFreePropagation || ray.length === 0) {
    return { isOnShell: true, reason: "ok", threshGeV };
  }
  if (ray.length === 1) {
    if (ray[0].species.isUncataloged) {
      return { isOnShell: true, reason: "ok", threshGeV };
    }
    const mA = threshGeV;
    if (mA <= 0) {
      return sqrtSGeV <= 1e-6
        ? { isOnShell: true, reason: "ok", threshGeV: 0 }
        : { isOnShell: false, reason: "off_shell_1body", threshGeV: 0 };
    }
    if (sqrtSGeV + 1e-4 < mA) {
      return { isOnShell: false, reason: "sub_threshold", threshGeV: mA };
    }
    // Physical Breit-Wigner window 2 * Gamma_X, floored by the finite logarithmic energy-slider bin resolution.
    const gammaGeV = RESONANCE_WIDTH_GEV[ray[0].species.id] || 0.0;
    const sliderBinResGeV = 0.05 * mA;
    const poleWindowGeV = Math.max(2.0 * gammaGeV, sliderBinResGeV);
    if (Math.abs(sqrtSGeV - mA) <= poleWindowGeV) {
      return { isOnShell: true, reason: "resonance_pole", threshGeV: mA, gammaGeV, poleWindowGeV };
    }
    return { isOnShell: false, reason: "off_shell_1body", threshGeV: mA, gammaGeV, poleWindowGeV };
  }
  if (sqrtSGeV + 1e-4 < threshGeV) {
    return { isOnShell: false, reason: "sub_threshold", threshGeV };
  }
  return { isOnShell: true, reason: "ok", threshGeV };
}

// Cancellation-free invariant center-of-mass energy sqrt(s) and total lab 4-momentum (E_lab, P_lab, beta_CM).
function computeLabFourMomentum(incomingStates) {
  let sInvariant = 0;
  let labE = 0;
  const labP = [0, 0, 0];
  const inDirs = incomingStates.map(st => {
    const v = G1_VEC[st.c1];
    const vNorm = Math.hypot(v[0], v[1], v[2]);
    return vNorm > 1e-6 ? [v[0] / vNorm, v[1] / vNorm, v[2] / vNorm] : [0, 0, 0];
  });
  for (let i = 0; i < incomingStates.length; i++) {
    const mi = incomingStates[i].species.restMassGeV || 0;
    const Ei = incomingStates[i].kinematics.energyGeV;
    const pi = incomingStates[i].kinematics.momentumGeV;
    labE += Ei;
    labP[0] += pi * inDirs[i][0];
    labP[1] += pi * inDirs[i][1];
    labP[2] += pi * inDirs[i][2];
    sInvariant += mi * mi;
    for (let j = i + 1; j < incomingStates.length; j++) {
      const mj = incomingStates[j].species.restMassGeV || 0;
      const Ej = incomingStates[j].kinematics.energyGeV;
      const pj = incomingStates[j].kinematics.momentumGeV;
      const dotDir = inDirs[i][0] * inDirs[j][0] + inDirs[i][1] * inDirs[j][1] + inDirs[i][2] * inDirs[j][2];
      const denom = Ei * Ej + pi * pj;
      const eeMinusPp = denom > 1e-18
        ? Math.max(0, (mi * mi * Ej * Ej + mj * mj * Ei * Ei - mi * mi * mj * mj) / denom)
        : 0;
      const pairTerm = eeMinusPp + pi * pj * Math.max(0, 1.0 - dotDir);
      sInvariant += 2.0 * pairTerm;
    }
  }
  const sqrtSGeV = incomingStates.length === 1
    ? incomingStates[0].kinematics.energyGeV
    : Math.sqrt(Math.max(0, sInvariant));
  const betaCM = labE > 1e-12 ? [labP[0] / labE, labP[1] / labE, labP[2] / labE] : [0, 0, 0];
  const betaCMMag = Math.hypot(betaCM[0], betaCM[1], betaCM[2]);
  return { sqrtSGeV, E: labE, P: labP, betaCM, betaCMMag };
}

// Exact rest-frame (sum p*_i = 0, sum E*_i = invMassGeV) 4-momenta oriented from a G_1 ray.
function solveBalancedRestMomenta(ray, invMassGeV) {
  const n = ray.length;
  if (n === 0) return [];
  if (n === 1) {
    return [{ E: Math.max(invMassGeV, ray[0].species.restMassGeV || 0), p: [0, 0, 0] }];
  }
  const masses = ray.map(r => Math.max(0, r.species.restMassGeV || 0));
  const mSum = masses.reduce((s, m) => s + m, 0);
  const M = Math.max(invMassGeV, mSum);

  const rayDirs = ray.map((r, idx) => {
    const v = G1_VEC[r.c1] || [0, 0, 0];
    const vn = Math.hypot(v[0], v[1], v[2]);
    return vn > 1e-6 ? [v[0] / vn, v[1] / vn, v[2] / vn] : (idx === 0 ? [1, 0, 0] : idx === 1 ? [0, 1, 0] : [0, 0, 1]);
  });
  const e1 = normVec3(rayDirs[0], [1, 0, 0]);

  if (n === 2) {
    const m0 = masses[0], m1 = masses[1];
    const pMagSq = Math.max(0, ((M * M - (m0 + m1) * (m0 + m1)) * (M * M - (m0 - m1) * (m0 - m1))) / (4 * M * M));
    const pMag = Math.sqrt(pMagSq);
    const E0 = Math.sqrt(m0 * m0 + pMagSq);
    const E1 = Math.sqrt(m1 * m1 + pMagSq);
    return [
      { E: E0, p: [pMag * e1[0], pMag * e1[1], pMag * e1[2]] },
      { E: E1, p: [-pMag * e1[0], -pMag * e1[1], -pMag * e1[2]] }
    ];
  }

  // 3-body (or N >= 3): symmetric closed polygon sum t_i = 0 in the ray's (e1, e2) plane, solved by bisection on scale s.
  const d1 = rayDirs[1];
  const dot10 = d1[0] * e1[0] + d1[1] * e1[1] + d1[2] * e1[2];
  let rawE2 = [d1[0] - dot10 * e1[0], d1[1] - dot10 * e1[1], d1[2] - dot10 * e1[2]];
  if (Math.hypot(rawE2[0], rawE2[1], rawE2[2]) < 1e-4) {
    const ref = Math.abs(e1[1]) < 0.85 ? [0, 1, 0] : [0, 0, 1];
    const dr = ref[0] * e1[0] + ref[1] * e1[1] + ref[2] * e1[2];
    rawE2 = [ref[0] - dr * e1[0], ref[1] - dr * e1[1], ref[2] - dr * e1[2]];
  }
  const e2 = normVec3(rawE2, [0, 1, 0]);
  const unitDirs = Array.from({ length: n }, (_, k) => {
    const ang = (2 * Math.PI * k) / n;
    const ca = Math.cos(ang), sa = Math.sin(ang);
    return [ca * e1[0] + sa * e2[0], ca * e1[1] + sa * e2[1], ca * e1[2] + sa * e2[2]];
  });

  let lo = 0.0, hi = Math.max(1e-6, M);
  for (let it = 0; it < 44; it++) {
    const mid = 0.5 * (lo + hi);
    let eSum = 0;
    for (let i = 0; i < n; i++) eSum += Math.sqrt(masses[i] * masses[i] + mid * mid);
    if (eSum < M) lo = mid;
    else hi = mid;
  }
  const pMag = 0.5 * (lo + hi);
  return unitDirs.map((u, i) => ({
    E: Math.sqrt(masses[i] * masses[i] + pMag * pMag),
    p: [pMag * u[0], pMag * u[1], pMag * u[2]]
  }));
}

// Exact Lorentz boost of (E*, p*) by frame velocity betaVec (|betaVec| < 1).
function boostFourMomentum(eStar, pStar, betaVec) {
  const bMag = Math.hypot(betaVec[0], betaVec[1], betaVec[2]);
  if (bMag < 1e-7) {
    const pMag = Math.hypot(pStar[0], pStar[1], pStar[2]);
    const beta = eStar > 1e-12 ? Math.min(1.0, pMag / eStar) : 0.0;
    return {
      E: eStar,
      p: pStar.slice(),
      beta,
      dir: pMag > 1e-10 ? [pStar[0] / pMag, pStar[1] / pMag, pStar[2] / pMag] : null
    };
  }
  const bClamped = Math.min(0.999999999, bMag);
  const bx = betaVec[0] / bMag, by = betaVec[1] / bMag, bz = betaVec[2] / bMag;
  const gamma = 1.0 / Math.sqrt(Math.max(1e-18, 1.0 - bClamped * bClamped));
  const pPar = pStar[0] * bx + pStar[1] * by + pStar[2] * bz;
  const eLab = gamma * (eStar + bClamped * pPar);
  const coeff = (gamma - 1.0) * pPar + gamma * bClamped * eStar;
  const pLab = [pStar[0] + coeff * bx, pStar[1] + coeff * by, pStar[2] + coeff * bz];
  const pLabMag = Math.hypot(pLab[0], pLab[1], pLab[2]);
  const beta = eLab > 1e-12 ? Math.min(1.0, pLabMag / eLab) : 0.0;
  return {
    E: eLab,
    p: pLab,
    beta,
    dir: pLabMag > 1e-10 ? [pLab[0] / pLabMag, pLab[1] / pLabMag, pLab[2] / pLabMag] : [bx, by, bz]
  };
}

// Continuum relativistic single-step cloud parameters (beta scaling, Zitterbewegung 1-beta blend, Lorentz-boosted drift).
function computeContinuumCloudStepParams(k, kRest, beta, customDir) {
  const effCustomDir = (Array.isArray(customDir) && customDir.length === 3) ? customDir : null;
  const hasMotion = k.rawSpeed > 1e-4 || Boolean(effCustomDir);
  const clampedBeta = hasMotion ? Math.max(0.0, Math.min(1.0, beta)) : 1.0;
  const zitterFrac = hasMotion ? (1.0 - clampedBeta) : 0.0;
  const linkScale = k.rawSpeed > 1e-4 ? (k.unitStepScale * clampedBeta) : k.unitStepScale;
  const spreadScale = k.rawSpeed > 1e-4 ? (k.unitStepScale * Math.max(0.42, clampedBeta)) : k.unitStepScale;
  const zitterScale = kRest.unitStepScale * 1.55;
  const stepDisp = Math.max(linkScale * Math.max(0.22, k.rawSpeed), zitterFrac * zitterScale * 0.42);
  const driftX = effCustomDir ? (effCustomDir[0] * STEP_DT * clampedBeta) : (k.meanDrift[0] * linkScale);
  const driftY = effCustomDir ? (effCustomDir[1] * STEP_DT * clampedBeta) : (k.meanDrift[1] * linkScale);
  const driftZ = effCustomDir ? (effCustomDir[2] * STEP_DT * clampedBeta) : (k.meanDrift[2] * linkScale);
  const isPureRest = hasMotion && clampedBeta <= 1e-4;
  return { clampedBeta, zitterFrac, linkScale, spreadScale, zitterScale, stepDisp, driftX, driftY, driftZ, isPureRest };
}

// Continuum incoming launch geometry (supports stationary fixed-target beams beta = 0 via Zitterbewegung kernel).
function computeContinuumIncomingLaunchParams(k, kRest, st, solved, baseRefSteps, targetCollisionSteps) {
  const beta = st.kinematics ? st.kinematics.beta : 1.0;
  const isSlowIn = k.rawSpeed > 1e-4 && beta < 0.15;
  const seedInKernel = isSlowIn ? kRest : k;
  const effScale = k.rawSpeed > 1e-4 ? (k.unitStepScale * beta) : k.unitStepScale;
  const seedScale = isSlowIn
    ? seedInKernel.unitStepScale * 1.55
    : (k.rawSpeed > 1e-4 ? (k.unitStepScale * Math.max(0.35, beta)) : k.unitStepScale);
  const launchSpan = solved.isFreePropagation
    ? (k.unitStepScale * baseRefSteps * beta)
    : (effScale * targetCollisionSteps);
  return { beta, isSlowIn, seedInKernel, effScale, seedScale, launchSpan };
}

// Paper V unitary t-design + 3D discrete-lattice phase-space channel weight
// (Theorem 2.3 intertwiner, Theorem 3.1 t-design equivalence, Corollary 2.21 & Section 5).
// Returns a strictly positive relative rate weight for any kinematically on-shell ray.
function computePaperVChannelWeight(ray, sqrtSGeV, incomingStates, itemBetas) {
  if (!ray || ray.length === 0) return { weight: 1.0, regime: "identity" };
  const alphaEm = 1.0 / (GSTAR_DERIVED_SCALES.alpha_em_inv_MZ || 127.95);
  const alphaS = GSTAR_DERIVED_SCALES.alpha_s_MZ || 0.118;
  const sin2W = GSTAR_DERIVED_SCALES.sin2_tw_MZ || 0.2312;
  const vEw = GSTAR_DERIVED_SCALES.v_ew || 245.31;

  // 1. 2I Frobenius spin intertwiner multiplicity N_{2I}(in -> out) (Paper V Thm. 2.3)
  let spinMult = 1.0;
  if (Array.isArray(incomingStates) && incomingStates.length > 0) {
    const inS = incomingStates.map(s => s.species?.spin2 ?? 0);
    const outS = ray.map(r => r.species?.spin2 ?? 0);
    if (inS.every(v => v === 0 || v === 1 || v === 2 || v === 4) &&
        outS.every(v => v === 0 || v === 1 || v === 2 || v === 4)) {
      const n2I = intertwiner2I(inS, outS);
      if (n2I > 0) spinMult = n2I;
    }
  }

  // Compute rest-frame beta for 2-body final state from sqrtSGeV and rest masses
  const twoBodyBeta = () => {
    if (ray.length !== 2 || sqrtSGeV <= 1e-9) return 1.0;
    const m0 = ray[0].species?.restMassGeV || 0;
    const m1 = ray[1].species?.restMassGeV || 0;
    const s = sqrtSGeV * sqrtSGeV;
    const lam = Math.max(0, (s - (m0 + m1) * (m0 + m1)) * (s - (m0 - m1) * (m0 - m1)));
    const pStar = Math.sqrt(lam) / (2.0 * sqrtSGeV);
    const eAvg = 0.5 * sqrtSGeV;
    return Math.min(1.0, Math.max(1e-4, pStar / Math.max(1e-9, eAvg)));
  };

  // Helper: recover weak isospin T_3L of a fermion flavor (even for right-handed particle dictionary tags)
  const fermionT3L = (sp) => {
    if (!sp) return 0;
    if (Math.abs(sp.t3L || 0) > 0.1) return Math.abs(sp.t3L);
    const qAbs = Math.abs(sp.qEm3 || 0);
    if (qAbs === 0 && Math.abs(sp.lepton || 0) > 0) return 0.5;   // neutrino
    if (qAbs === 3 && Math.abs(sp.lepton || 0) > 0) return -0.5;  // charged lepton
    if (qAbs === 2 && G2_IS_COLOR_TRIPLET[sp.c2]) return 0.5;     // up-type quark
    if (qAbs === 1 && G2_IS_COLOR_TRIPLET[sp.c2]) return -0.5;    // down-type quark
    return 0;
  };

  const parentSp = (Array.isArray(incomingStates) && incomingStates.length === 1)
    ? incomingStates[0].species
    : null;

  // 2. Single-particle 2-body decays: Paper V Corollary 2.21 & Section 5 exact tree rates
  if (parentSp && ray.length === 2) {
    const pId = parentSp.id || "";
    const r0 = ray[0].species, r1 = ray[1].species;
    const bothFerm = (r0?.spin2 === 1) && (r1?.spin2 === 1);
    const beta = twoBodyBeta();

    // 2a. Scalar / Pseudoscalar decays (h^0, H^0, A^0, H^+/-) -> f fbar, gamma gamma, g g
    if (parentSp.spin2 === 0 && (pId === "higgs_00" || pId.startsWith("heavy_higgs_"))) {
      if (bothFerm) {
        const mf = Math.max(r0.restMassGeV || 0, r1.restMassGeV || 0);
        const ySq = Math.pow(mf / vEw, 2);
        const ps = (pId === "heavy_higgs_A0") ? beta : (beta * beta * beta);
        return { weight: Math.max(1e-12, ySq * ps), regime: "scalar_yukawa_3D" };
      }
      if (r0?.id === "photon" && r1?.id === "photon") {
        const loopSq = Math.pow(alphaEm / (4.0 * Math.PI), 2);
        return { weight: Math.max(1e-12, loopSq), regime: "scalar_loop_em" };
      }
      if ((r0?.id || "").startsWith("gluon") && (r1?.id || "").startsWith("gluon")) {
        const loopSq = Math.pow(alphaS / (3.0 * Math.PI), 2);
        return { weight: Math.max(1e-12, loopSq), regime: "scalar_loop_qcd" };
      }
    }

    // 2b. Z^0 -> f fbar chiral vector-axial rate (Paper V Cor. 2.21, Table 4)
    if (pId === "z_boson" && bothFerm) {
      const t3 = fermionT3L(r0);
      const qEm = Math.abs(r0.qEm3 || 0) / 3.0 * (t3 >= 0 ? 1 : -1);
      const gV = t3 - 2.0 * qEm * sin2W;
      const gA = t3;
      const rate = beta * (gV * gV * 0.5 * (3.0 - beta * beta) + gA * gA * beta * beta);
      return { weight: Math.max(1e-12, rate), regime: "z_chiral_3D" };
    }

    // 2c. W^+/- -> f fbar' V-A rate (Paper V Section 5)
    if ((pId === "w_plus" || pId === "w_minus") && bothFerm) {
      const rate = 0.5 * beta * (3.0 - beta * beta);
      return { weight: Math.max(1e-12, rate), regime: "w_va_3D" };
    }
  }

  // 2d. 2 -> 1 s-channel neutral Higgs fusion (f + fbar -> h^0 / H^0 / A^0):
  //     Suppressed by exact Yukawa coupling squared y_f^2 = (m_f / v_ew)^2 (e.g. ~4e-12 for e^- e^+ -> h^0).
  if (Array.isArray(incomingStates) && incomingStates.length === 2 && ray.length === 1) {
    const outSp = ray[0].species;
    const outId = outSp?.id || "";
    const in0 = incomingStates[0].species, in1 = incomingStates[1].species;
    if (outSp?.spin2 === 0 && (outId === "higgs_00" || outId.startsWith("heavy_higgs_")) &&
        in0?.spin2 === 1 && in1?.spin2 === 1 &&
        Math.abs(in0.baryon || 0) < 0.5 && Math.abs(in1.baryon || 0) < 0.5) {
      const mf = Math.max(in0.restMassGeV || 0, in1.restMassGeV || 0);
      const ySq = Math.pow(mf / vEw, 2);
      return { weight: Math.max(1e-14, ySq), regime: "s_channel_yukawa" };
    }
  }

  // 3. General 2 -> N or multi-body channels: t-design gauge coupling x 3D phase space
  const hasGraviton = ray.some(r => r.species?.id === "graviton");
  const hasQCD = ray.some(r => G2_IS_COLOR_TRIPLET[r.species?.c2] || (r.species?.id || "").startsWith("gluon"));
  const hasWeak = ray.some(r => {
    const id = r.species?.id || "";
    return id === "z_boson" || id === "w_plus" || id === "w_minus" || id === "higgs_00" || id.startsWith("heavy_higgs_");
  });

  let coupling = alphaEm;
  if (hasGraviton) {
    // Gravitational coupling (E / M_Pl)^2, floored so explicitly selected graviton channels stay renderable
    const mPl = 1.2209e19;
    coupling = Math.max(1e-9, Math.pow(Math.max(1.0, sqrtSGeV) / mPl, 2));
  } else if (hasQCD) {
    coupling = alphaS;
  } else if (hasWeak) {
    coupling = alphaEm / Math.max(0.1, sin2W);
  }

  // Higher-multiplicity radiation penalty (alpha / pi)^(N - 2)
  const multPenalty = ray.length > 2 ? Math.pow(Math.max(alphaEm, hasQCD ? alphaS : alphaEm) / Math.PI, ray.length - 2) : 1.0;

  let phaseSpace = 1.0;
  if (ray.length === 2) {
    phaseSpace = twoBodyBeta();
  } else if (Array.isArray(itemBetas) && itemBetas.length === ray.length) {
    for (let i = 0; i < itemBetas.length; i++) {
      phaseSpace *= Math.max(0.05, itemBetas[i]);
    }
  }
  return {
    weight: Math.max(1e-12, spinMult * coupling * multPenalty * phaseSpace),
    regime: hasGraviton ? "gravity_tdesign" : (hasQCD ? "qcd_tdesign" : "ew_tdesign")
  };
}

// Continuum primary outgoing 4-momentum kinematics (CM energies + lab Lorentz boost when |beta_CM| > 0)
// weighted by Paper V unitary t-design + 3D phase-space branching factors.
function computeContinuumPrimaryOutKinematics(ray, solved, sqrtSGeV, incomingStates = null) {
  const kinCheck = checkContinuumChannelKinematics(ray, sqrtSGeV, solved.isFreePropagation);
  const threshGeV = kinCheck.threshGeV;
  if (!kinCheck.isOnShell) {
    return {
      outBeta: 0.0,
      itemBetas: ray.map(() => 0.0),
      itemDirs: ray.map(() => null),
      kinWeight: 0.0,
      threshGeV,
      blockReason: kinCheck.reason,
      paperVWeightRegime: "sub_threshold"
    };
  }
  const labCM = (solved.labFourMomentum && solved.labFourMomentum.betaCMMag > 1e-4)
    ? solved.labFourMomentum.betaCM
    : null;
  if (labCM && ray.length >= 2) {
    const restMoms = solveBalancedRestMomenta(ray, sqrtSGeV);
    const boosted = restMoms.map(rm => boostFourMomentum(rm.E, rm.p, labCM));
    const itemBetas = boosted.map(b => b.beta);
    const itemDirs = boosted.map(b => b.dir);
    const pv = computePaperVChannelWeight(ray, sqrtSGeV, incomingStates, itemBetas);
    return {
      outBeta: Math.max(...itemBetas, 0.0),
      itemBetas,
      itemDirs,
      kinWeight: pv.weight,
      threshGeV,
      blockReason: null,
      paperVWeightRegime: pv.regime
    };
  }
  if (threshGeV <= 0) {
    const itemBetas = ray.map(() => 1.0);
    const pv = computePaperVChannelWeight(ray, sqrtSGeV, incomingStates, itemBetas);
    return {
      outBeta: 1.0,
      itemBetas,
      itemDirs: ray.map(() => null),
      kinWeight: pv.weight,
      threshGeV: 0,
      blockReason: null,
      paperVWeightRegime: pv.regime
    };
  }
  const mElecFloor = GSTAR_DERIVED_SCALES.leptonGenMassGeV[0];
  const rad = Math.max(0.0, 1.0 - (threshGeV * threshGeV) / (sqrtSGeV * sqrtSGeV));
  const Q = Math.max(0.0, sqrtSGeV - threshGeV);
  const sVal = sqrtSGeV * sqrtSGeV;
  const eChar = Math.max(mElecFloor, sqrtSGeV / Math.max(1, ray.length));
  const invMassWeights = ray.map(r => 1.0 / Math.max(eChar, r.species.restMassGeV || 0));
  const invSum = invMassWeights.reduce((s, w) => s + w, 0) || 1.0;
  const itemBetas = ray.map((r, idx) => {
    if (G1_CAYLEY_KERNEL[r.c1].rawSpeed <= 1e-4) return 0.0;
    const m0 = r.species.restMassGeV || 0;
    if (m0 <= 0) return 1.0;
    let eOut;
    if (ray.length === 2) {
      const mOther = ray[1 - idx].species.restMassGeV || 0;
      eOut = Math.max(m0, (sVal + m0 * m0 - mOther * mOther) / (2.0 * sqrtSGeV));
    } else {
      eOut = m0 + Q * (invMassWeights[idx] / invSum);
    }
    const gamma = Math.max(1.0, eOut / m0);
    return Math.sqrt(Math.max(0.0, 1.0 - 1.0 / (gamma * gamma)));
  });
  const pv = computePaperVChannelWeight(ray, sqrtSGeV, incomingStates, itemBetas);
  return {
    outBeta: Math.sqrt(rad),
    itemBetas,
    itemDirs: ray.map(() => null),
    kinWeight: pv.weight,
    threshGeV,
    blockReason: null,
    paperVWeightRegime: pv.regime
  };
}

// Continuum secondary decay kinematics: rest-frame 4-momenta + Lorentz boost by parent lab velocity.
function computeContinuumSecondaryDecayKinematics(decayRay, oc, isUnstableResonance, mSys) {
  const kParent = G1_CAYLEY_KERNEL[oc.c1];
  let parentBetaVec = [0, 0, 0];
  if (isUnstableResonance && (oc.beta || 0) > 1e-4) {
    const pDir = oc.customDir
      ? oc.customDir
      : (kParent.rawSpeed > 1e-4 ? normVec3(kParent.meanDrift, [1, 0, 0]) : null);
    if (pDir) {
      parentBetaVec = [pDir[0] * oc.beta, pDir[1] * oc.beta, pDir[2] * oc.beta];
    }
  }
  if (mSys > 0 && decayRay.length >= 2) {
    return solveBalancedRestMomenta(decayRay, mSys).map(rm => {
      const b = boostFourMomentum(rm.E, rm.p, parentBetaVec);
      return { beta: b.beta, customDir: b.dir };
    });
  }
  const m0_a = decayRay[0]?.species?.restMassGeV || 0;
  const m0_b = decayRay[1]?.species?.restMassGeV || 0;
  const mSumAll = decayRay.reduce((s, r) => s + (r.species.restMassGeV || 0), 0);
  return decayRay.map((dSt, dIdx) => {
    let dBeta = 1.0;
    const mSelf = dSt.species.restMassGeV || 0;
    if (G1_CAYLEY_KERNEL[dSt.c1].rawSpeed <= 1e-4) {
      dBeta = 0.0;
    } else if (mSelf > 0 && mSys > 0) {
      if (decayRay.length === 2) {
        const mOther = dIdx === 0 ? m0_b : m0_a;
        const eSelf = (mSys * mSys + mSelf * mSelf - mOther * mOther) / (2 * mSys);
        dBeta = eSelf > mSelf ? Math.sqrt(Math.max(0, 1.0 - (mSelf / eSelf) ** 2)) : 0.0;
      } else {
        const qExcess = Math.max(0, mSys - mSumAll);
        const eSelf = mSelf + qExcess / decayRay.length;
        dBeta = eSelf > mSelf ? Math.sqrt(Math.max(0, 1.0 - (mSelf / eSelf) ** 2)) : 0.0;
      }
    }
    return { beta: dBeta, customDir: null };
  });
}

if (typeof registerContinuumRelativisticEngine === "function") {
  registerContinuumRelativisticEngine({
    PAPER_V_IR_METADATA,
    RESONANCE_WIDTH_GEV,
    sliderToEnergyGeV,
    computeBeamKinematics,
    checkChannelKinematics: checkContinuumChannelKinematics,
    computeLabFourMomentum,
    solveBalancedRestMomenta,
    boostFourMomentum,
    computePaperVChannelWeight,
    computeCloudStepParams: computeContinuumCloudStepParams,
    computeIncomingLaunchParams: computeContinuumIncomingLaunchParams,
    computePrimaryOutKinematics: computeContinuumPrimaryOutKinematics,
    computeSecondaryDecayKinematics: computeContinuumSecondaryDecayKinematics
  });
}

export {
  PAPER_V_IR_METADATA,
  RESONANCE_WIDTH_GEV,
  sliderToEnergyGeV,
  computeBeamKinematics,
  checkContinuumChannelKinematics,
  computeLabFourMomentum,
  solveBalancedRestMomenta,
  boostFourMomentum,
  computePaperVChannelWeight,
  computeContinuumCloudStepParams,
  computeContinuumIncomingLaunchParams,
  computeContinuumPrimaryOutKinematics,
  computeContinuumSecondaryDecayKinematics
};
