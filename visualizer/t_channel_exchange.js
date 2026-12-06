// ============================================================================
// OPTIONAL SCRIPTED TWO-VERTEX t-CHANNEL VIRTUAL-PHOTON EXCHANGE PLUGIN
// ============================================================================
// Strictly isolated from the core local-vertex G_* engine
// (`discrete_fundamental_physics.js`). Disabled by default
// (`state.enableTChannelExchange = false`).
//
// Each individual vertex strictly obeys Axiom 1.3:
//   Vertex 1 (Emission):   h_1' * w_gamma = h_1
//   Vertex 2 (Absorption): w_gamma * h_2  = h_2'
//   Total closure:         h_1' * h_2'    = h_1 * h_2
//
// IMPORTANT: This plugin explicitly schedules Vertex 1 at the user-chosen
// poset delay `state.posetDecayTime` and aligns starting positions so the
// emitted photon cloud intercepts particle 2. It is a scripted two-vertex
// diagram illustration, NOT an emergent multi-vertex C[G_*] path integral.
// ============================================================================

"use strict";

import {
  ARENA_L,
  G1,
  G1_CAYLEY_KERNEL,
  G1_PURE_STEP_SCALE,
  G1_SHELL,
  G1_VEC,
  GSTAR_DERIVED_SCALES,
  NON_GLUON_SPECIES_LIST,
  N_CAUSAL_STEPS,
  PARTICLE_DICTIONARY,
  STEP_DT,
  checkChannelKinematics,
  computeCloudStats,
  eqGStar,
  getPureCayleyBeta,
  id_C,
  id_r,
  id_t,
  invGStar,
  isContinuumModeActive,
  mulGStar,
  propagateCloudOneStep,
  registerTChannelExchange,
  seedG1Cloud,
  setCollisionT,
  snapshotSlice,
  state
} from "./discrete_fundamental_physics.js";

function findExactTChannelExchangePlan(incomingStates, solved, selectedBranch) {
  if (incomingStates.length !== 2 || selectedBranch) return null;
  const st0 = incomingStates[0], st1 = incomingStates[1];
  const h1 = st0.tuple, h2 = st1.tuple;
  const b1 = st0.kinematics ? st0.kinematics.beta : 0.99;
  const b2 = st1.kinematics ? st1.kinematics.beta : 0.99;
  const g1 = st0.kinematics ? st0.kinematics.gamma : 1.0;
  const g2 = st1.kinematics ? st1.kinematics.gamma : 1.0;
  const q1 = (st0.species.qEm3 || 0) / 3.0;
  const q2 = (st1.species.qEm3 || 0) / 3.0;
  if (Math.abs(q1 * q2) <= 1e-6) return null;

  const useContinuum = typeof isContinuumModeActive === "function" && isContinuumModeActive();
  const sqrtSGeV = solved.sqrtSGeV || 10.0;
  const hasOnShellEWProduction = useContinuum && solved.factorizations.some(f => {
    const ray = f.rays && f.rays[0];
    return Boolean(
      ray && ray.length > 2 &&
      ray.some(r => (r.species.restMassGeV || 0) >= GSTAR_DERIVED_SCALES.M_W) &&
      checkChannelKinematics(ray, sqrtSGeV, false).isOnShell
    );
  });

  const matchCatalogedOut = (tuple, fallbackSp) =>
    NON_GLUON_SPECIES_LIST.find(sp =>
      sp.c2 === tuple[1] && sp.c3 === tuple[2] && sp.c4 === tuple[3] && sp.orbitSet.has(tuple[0])
    ) || fallbackSp;

  const userEmitStep = (flightSteps) =>
    Math.max(2, Math.min(N_CAUSAL_STEPS - flightSteps - 2, Math.round(state.posetDecayTime / STEP_DT)));

  // 1. Head-on antipodal same-charge fermions (e-e-, e+e+, mu-mu-, tau-tau-, low-energy pp, qq, ...):
  //    exact single null-photon exchange h1 = h1' * w_gamma, w_gamma * h2 = h2', h1' * h2' = h1 * h2
  if (
    !hasOnShellEWProduction &&
    (st0.species.spin2 ?? 0) === 1 &&
    (st1.species.spin2 ?? 0) === 1 &&
    q1 * q2 > 0 &&
    h1[0] === G1.inv[h2[0]]
  ) {
    const v1 = G1_VEC[h1[0]];
    const n1 = Math.hypot(v1[0], v1[1], v1[2]) || 1;
    const u1 = [v1[0] / n1, v1[1] / n1, v1[2] / n1];
    let bestSol = null, bestScore = -1e9;
    for (const ra of G1.conjClass(id_r)) {
      const wGam = [ra, id_C, 0, 0];
      const h1p = mulGStar(h1, invGStar(wGam));
      const h2p = mulGStar(wGam, h2);
      if (
        G1_SHELL[h1p[0]] !== 2 || G1_SHELL[h2p[0]] !== 2 ||
        !eqGStar(mulGStar(h1p, wGam), h1) ||
        !eqGStar(mulGStar(wGam, h2), h2p) ||
        !eqGStar(mulGStar(h1p, h2p), mulGStar(h1, h2))
      ) continue;
      // Prefer forward photon emission (u1 . uG > 0) so the two approaching fermions exchange w_gamma
      // BEFORE crossing paths and recoil backward cleanly.
      const vg = G1_VEC[ra];
      const ng = Math.hypot(vg[0], vg[1], vg[2]) || 1;
      const dotFwd = (u1[0] * vg[0] + u1[1] * vg[1] + u1[2] * vg[2]) / ng;
      const outSp1 = matchCatalogedOut(h1p, st0.species);
      const outSp2 = matchCatalogedOut(h2p, st1.species);
      const catBonus = (outSp1 !== st0.species && outSp2 !== st1.species) ? 0.1 : 0.0;
      const score = dotFwd + catBonus;
      if (score > bestScore) {
        bestScore = score;
        const flightSteps = Math.max(3, Math.round(4.0 * (ARENA_L / 10.0)));
        // Compute largest unclipped emitStep whose full (S1, S2, V1, V2) geometry fits inside [0.65, L - 0.65]^3
        const k1 = G1_CAYLEY_KERNEL[h1[0]], k2 = G1_CAYLEY_KERNEL[h2[0]], kG = G1_CAYLEY_KERNEL[ra];
        const d1 = k1.meanDrift.map(v => v * k1.unitStepScale * b1);
        const d2 = k2.meanDrift.map(v => v * k2.unitStepScale * b2);
        const dG = kG.meanDrift.map(v => v * kG.unitStepScale);
        const usable = ARENA_L - 1.3;
        let maxFitEmit = 2;
        for (let es = 2; es <= N_CAUSAL_STEPS - flightSteps - 2; es++) {
          const as = es + flightSteps;
          const pts = [
            [0, 0, 0],
            dG.map(v => v * flightSteps),
            d1.map(v => -v * es),
            dG.map((v, i) => v * flightSteps - as * d2[i])
          ];
          const ok = [0, 1, 2].every(ax =>
            (Math.max(...pts.map(p => p[ax])) - Math.min(...pts.map(p => p[ax]))) <= usable
          );
          if (ok) maxFitEmit = es;
          else break;
        }
        bestSol = {
          mode: "single_photon",
          h1, h2, h1p, h2p, wGam, gamFlightC1: ra,
          outSp1, outSp2, b1, b2,
          emitStep: Math.min(maxFitEmit, userEmitStep(flightSteps)),
          maxFitEmitStep: maxFitEmit,
          flightSteps
        };
      }
    }
    if (bestSol) return bestSol;
  }

  // 2. Co-moving slow charged pair: exact 2-step null-photon product w_V = (r_a, F^2, 1, 1)*(r_b, F^2, 1, 1) = (t_a, 1, 1, 1)
  if (
    h1[0] === h2[0] &&
    G1_CAYLEY_KERNEL[h1[0]].rawSpeed > 1e-4 &&
    Math.abs(b1 - b2) < 0.05 &&
    Number.isFinite(g1) && Number.isFinite(g2) &&
    g1 < 10.0 && g2 < 10.0
  ) {
    const vp = G1_VEC[h1[0]];
    const np = Math.hypot(vp[0], vp[1], vp[2]) || 1;
    const up = [vp[0] / np, vp[1] / np, vp[2] / np];
    let bestSol = null, bestScore = -1e9;
    for (const ta of G1.conjClass(id_t)) {
      const wV = [ta, 0, 0, 0];
      const h1p = mulGStar(h1, invGStar(wV));
      const h2p = mulGStar(wV, h2);
      const sh1 = G1_SHELL[h1p[0]], sh2 = G1_SHELL[h2p[0]];
      if (sh1 === 0 || sh1 === 4 || sh2 === 0 || sh2 === 4) continue;
      if (
        !eqGStar(mulGStar(h1p, wV), h1) ||
        !eqGStar(mulGStar(wV, h2), h2p) ||
        !eqGStar(mulGStar(h1p, h2p), mulGStar(h1, h2))
      ) continue;
      const v1p = G1_VEC[h1p[0]], v2p = G1_VEC[h2p[0]];
      const n1p = Math.hypot(v1p[0], v1p[1], v1p[2]) || 1;
      const n2p = Math.hypot(v2p[0], v2p[1], v2p[2]) || 1;
      const u1p = [v1p[0] / n1p, v1p[1] / n1p, v1p[2] / n1p];
      const u2p = [v2p[0] / n2p, v2p[1] / n2p, v2p[2] / n2p];
      const fwd1 = u1p[0] * up[0] + u1p[1] * up[1] + u1p[2] * up[2];
      const fwd2 = u2p[0] * up[0] + u2p[1] * up[1] + u2p[2] * up[2];
      if (fwd1 < 0.3 || fwd2 < 0.3) continue;
      const diff = [u2p[0] - u1p[0], u2p[1] - u1p[1], u2p[2] - u1p[2]];
      const diffN = Math.hypot(diff[0], diff[1], diff[2]);
      if (diffN < 0.25) continue;
      const vt = G1_VEC[ta];
      const nt = Math.hypot(vt[0], vt[1], vt[2]) || 1;
      const ut = [vt[0] / nt, vt[1] / nt, vt[2] / nt];
      const alignGam = (ut[0] * diff[0] + ut[1] * diff[1] + ut[2] * diff[2]) / diffN;
      if (Math.abs(alignGam) < 0.25) continue;
      const score = diffN + 0.5 * (fwd1 + fwd2);
      if (score > bestScore) {
        bestScore = score;
        bestSol = { h1, h2, h1p, h2p, wGam: wV, gamFlightC1: ta };
      }
    }
    if (bestSol) {
      const flightSteps = Math.max(4, Math.round(4.5 * (ARENA_L / 10.0)));
      return {
        mode: "two_step_photon",
        ...bestSol,
        outSp1: st0.species, outSp2: st1.species, b1, b2,
        emitStep: userEmitStep(flightSteps),
        flightSteps
      };
    }
  }
  return null;
}

function evolveTChannelExchangeArena(incomingStates, _solved, tChannelPlan) {
  const halfL = ARENA_L * 0.5;
  const useContinuum = typeof isContinuumModeActive === "function" && isContinuumModeActive();
  const { h1, h2, h1p, h2p, wGam, gamFlightC1, outSp1, outSp2, b1, b2, emitStep, flightSteps } = tChannelPlan;
  const gamSp = PARTICLE_DICTIONARY.photon;
  const absStep = emitStep + flightSteps;
  setCollisionT(emitStep * STEP_DT);

  const bGam = useContinuum ? 1.0 : getPureCayleyBeta(gamFlightC1);
  const b1p = useContinuum ? b1 : getPureCayleyBeta(h1p[0]);
  const b2p = useContinuum ? b2 : getPureCayleyBeta(h2p[0]);

  const k1 = G1_CAYLEY_KERNEL[h1[0]];
  const k2 = G1_CAYLEY_KERNEL[h2[0]];
  const kGam = G1_CAYLEY_KERNEL[gamFlightC1];
  const d1 = k1.meanDrift.map(v => v * k1.unitStepScale * b1);
  const d2 = k2.meanDrift.map(v => v * k2.unitStepScale * b2);
  const dG = kGam.meanDrift.map(v => v * kGam.unitStepScale * bGam);

  // Center the entire (S1, S2, V1, V2) interaction geometry inside [0.65, L - 0.65]^3 so both
  // incoming particles launch cleanly from opposite outer regions without wall-clamping timing drift.
  const relPts = [
    [0, 0, 0],
    dG.map(v => v * flightSteps),
    d1.map(v => -v * emitStep),
    dG.map((v, i) => v * flightSteps - absStep * d2[i])
  ];
  const shift = [0, 1, 2].map(ax => {
    const mn = Math.min(...relPts.map(p => p[ax]));
    const mx = Math.max(...relPts.map(p => p[ax]));
    return halfL - 0.5 * (mn + mx);
  });
  const clampInBox = (p) => [
    Math.max(0.65, Math.min(ARENA_L - 0.65, p[0])),
    Math.max(0.65, Math.min(ARENA_L - 0.65, p[1])),
    Math.max(0.65, Math.min(ARENA_L - 0.65, p[2]))
  ];
  const startPos = [
    clampInBox(relPts[2].map((v, ax) => v + shift[ax])),
    clampInBox(relPts[3].map((v, ax) => v + shift[ax]))
  ];

  const makeSeed = (c1, pos, beta, maxTr = 12) => {
    const kk = G1_CAYLEY_KERNEL[c1];
    const effScale = !useContinuum
      ? (kk.rawSpeed > 1e-4 ? G1_PURE_STEP_SCALE : kk.unitStepScale)
      : (kk.unitStepScale * Math.max(0.35, beta));
    return seedG1Cloud(pos, kk.transitions.slice(0, maxTr), effScale, 0.35, 0.18, 1.0);
  };

  const tIn = [
    { state: incomingStates[0], effC1: h1[0], beta: b1, sites: makeSeed(h1[0], startPos[0], b1, 24) },
    { state: incomingStates[1], effC1: h2[0], beta: b2, sites: makeSeed(h2[0], startPos[1], b2, 24) }
  ];
  const tOut = [];
  let emitted = false;
  let absorbed = false;
  let photonCloud = null;
  let reactedProb = 0;
  const tSlices = [];

  for (let step = 0; step <= N_CAUSAL_STEPS; step++) {
    const verts = [];

    // Vertex 1 (Emission): h_1 = h_1' * w_gamma in mulGStar
    if (!emitted && step >= emitStep && tIn[0].sites.length > 0) {
      const st1 = computeCloudStats(tIn[0].sites);
      const v1Pos = st1.centroid.slice();
      tIn[0].lastOverlapPos = v1Pos.slice();
      tIn[0].sites = [];
      emitted = true;
      reactedProb = 0.5;
      verts.push({ pos: v1Pos, reactedProb: 0.5 });

      tOut.push({
        trackId: 1,
        originPos: v1Pos.slice(),
        species: outSp1,
        c1: h1p[0],
        tuple: h1p,
        beta: b1p,
        isOnShell: true,
        isCollapsedBranch: true,
        sites: makeSeed(h1p[0], v1Pos, b1p, 12)
      });
      photonCloud = {
        trackId: 2,
        originPos: v1Pos.slice(),
        species: gamSp,
        c1: gamFlightC1,
        tuple: wGam,
        beta: bGam,
        isOnShell: true,
        isCollapsedBranch: true,
        sites: makeSeed(gamFlightC1, v1Pos, bGam, 12)
      };
      tOut.push(photonCloud);
    }

    // Vertex 2 (Absorption): 3D overlap of virtual photon cloud with particle 2 triggers w_gamma * h_2 = h_2'
    if (emitted && !absorbed && photonCloud && photonCloud.sites.length > 0 && tIn[1].sites.length > 0 && step >= emitStep + 2) {
      const stG = computeCloudStats(photonCloud.sites);
      const st2 = computeCloudStats(tIn[1].sites);
      const distG2 = Math.hypot(
        stG.centroid[0] - st2.centroid[0],
        stG.centroid[1] - st2.centroid[1],
        stG.centroid[2] - st2.centroid[2]
      );
      const hitRadius = Math.max(0.65, 0.35 + 0.9 * (stG.rmsWidth + st2.rmsWidth) * 0.5);
      if (distG2 <= hitRadius || step >= absStep + 1) {
        const v2Pos = [
          0.5 * (stG.centroid[0] + st2.centroid[0]),
          0.5 * (stG.centroid[1] + st2.centroid[1]),
          0.5 * (stG.centroid[2] + st2.centroid[2])
        ];
        tIn[1].lastOverlapPos = v2Pos.slice();
        tIn[1].sites = [];
        photonCloud.sites = [];
        absorbed = true;
        reactedProb = 1.0;
        verts.push({ pos: v2Pos, reactedProb: 0.5 });

        tOut.push({
          trackId: 3,
          originPos: v2Pos.slice(),
          species: outSp2,
          c1: h2p[0],
          tuple: h2p,
          beta: b2p,
          isOnShell: true,
          isCollapsedBranch: true,
          sites: makeSeed(h2p[0], v2Pos, b2p, 12)
        });
      }
    }

    tSlices.push(snapshotSlice(step, reactedProb, verts, tIn, tOut, halfL));

    if (step < N_CAUSAL_STEPS) {
      for (const ic of tIn) {
        if (ic.sites.length > 0) {
          ic.sites = propagateCloudOneStep(ic.sites, ic.effC1, ic.state.tuple[1], ic.beta, 0.25, 68);
        }
      }
      for (const oc of tOut) {
        if (oc.sites.length > 0) {
          oc.sites = propagateCloudOneStep(oc.sites, oc.c1, oc.tuple[1], oc.beta, 0.25, 64);
        }
      }
    }
  }
  return tSlices;
}

if (typeof registerTChannelExchange === "function") {
  registerTChannelExchange({
    findExactTChannelExchangePlan,
    evolveTChannelExchangeArena
  });
}

export {
  findExactTChannelExchangePlan,
  evolveTChannelExchangeArena
};
