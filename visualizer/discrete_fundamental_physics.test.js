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

// Zero-dependency ES-module unit tests for the G_* Todd-Coxeter physics engine,
// kinematics, optional plugins, presets, and UI dictionary integrity.
// Run with: node --test visualizer/discrete_fundamental_physics.test.js

import test from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import vm from "node:vm";
import { execFileSync } from "node:child_process";
import { fileURLToPath, pathToFileURL } from "node:url";

import {
  STEP_DT,
  G1,
  G2,
  G3,
  G4,
  mulGStar,
  eqGStar,
  id_r,
  id_t,
  id_z1,
  id_F,
  id_P,
  id_uc,
  id_vc,
  id_z2,
  id_uf,
  id_vf,
  id_q,
  G1_CLASS_NAME,
  G1_SHELL,
  G2_IS_IN_HC,
  G2_IS_COLOR_TRIPLET,
  kirchhoffCurrent,
  intertwiner2I,
  PARTICLE_DICTIONARY,
  ALL_SPECIES_LIST,
  NON_GLUON_SPECIES_LIST,
  GLUON_OCTET_BY_C2,
  getSpeciesById,
  findExactShell0DecayChannels,
  findExactSecondaryDecayChannels,
  checkChannelKinematics,
  solveCayleyVertexFactorizations,
  state,
  getPureCayleyBeta,
  sliceHasActiveParticles,
  computeInterpolatedClouds,
  runCayleySimulation
} from "./discrete_fundamental_physics.js";
import {
  PAPER_V_IR_METADATA,
  computeBeamKinematics,
  computePaperVChannelWeight,
  solveBalancedRestMomenta,
  boostFourMomentum
} from "./continuum_relativistic.js";
import {
  computeYukawaCoinAngle,
  compute2I12aDispersionIsotropy,
  build2ICoherentKernel,
  build2IIRKernel,
  wpInitCoherent2IPacket,
  wpStepUnitary2ICartans,
  wpApplyColorFluxStringPhase,
  wpComputePaperVChannelWeight,
  wpIsForbiddenBySymmetricSchurObstruction,
  wpExtractCoherentCloud
} from "./wavepacket_propagation.js";
import "./t_channel_exchange.js";
import { PRESETS } from "./presets.js";

const VIS_DIR = path.dirname(fileURLToPath(import.meta.url));

function buildIncomingForPreset(presetKey) {
  const p = PRESETS[presetKey];
  return p.slots.slice(0, p.count).map(sl => {
    const sp = getSpeciesById(sl.species);
    if (!sp) throw new Error("Unknown preset species: " + sl.species);
    const c1 = sp.orbitG1[sl.orbitIdx] ?? sp.c1;
    const eSlider = sl.energySlider !== undefined ? sl.energySlider : 34;
    return { species: sp, tuple: [c1, sp.c2, sp.c3, sp.c4], kin: computeBeamKinematics(sp, eSlider) };
  });
}

function applyPresetToState(presetKey, selectedBranch = null) {
  const p = PRESETS[presetKey];
  state.activePreset = presetKey;
  state.particleCount = p.count;
  state.selectedBranch = selectedBranch ? { ...selectedBranch } : null;
  state.secondaryDecayChannel = "";
  for (let i = 0; i < 3; i++) {
    state.slots[i].species = p.slots[i].species;
    state.slots[i].orbitIdx = p.slots[i].orbitIdx;
    state.slots[i].energySlider = p.slots[i].energySlider !== undefined ? p.slots[i].energySlider : 34;
  }
}

// ---------------------------------------------------------------------------
// 1. Todd-Coxeter group construction & exact G_* axioms
// ---------------------------------------------------------------------------
test("Todd-Coxeter finite group orders and defining relations of G_*", () => {
  const pow = (G, x, n) => {
    let acc = 0;
    for (let i = 0; i < n; i++) acc = G.mul[acc][x];
    return acc;
  };
  const comm = (G, a, b) => G.mul[G.mul[a][b]][G.mul[G.inv[a]][G.inv[b]]];
  const isCentral = (G, z) => {
    for (let x = 0; x < G.order; x++) {
      if (G.mul[x][z] !== G.mul[z][x]) return false;
    }
    return true;
  };
  const checkInverses = (G) => {
    for (let x = 0; x < G.order; x++) {
      if (G.mul[x][G.inv[x]] !== 0 || G.mul[G.inv[x]][x] !== 0) return false;
      if (G.mul[0][x] !== x || G.mul[x][0] !== x) return false;
    }
    return true;
  };
  const hcCount = G2_IS_IN_HC.reduce((s, v) => s + (v ? 1 : 0), 0);

  assert.deepEqual([G1.order, G2.order, G3.order, G4.order], [120, 648, 27, 3]);
  assert.equal(G1.order * G2.order * G3.order * G4.order, 6298560);
  assert.deepEqual([checkInverses(G1), checkInverses(G2), checkInverses(G3), checkInverses(G4)], [true, true, true, true]);

  assert.equal(pow(G1, id_r, 4), 0);
  assert.equal(pow(G1, id_t, 10), 0);
  assert.equal(pow(G1, G1.mul[id_r][id_t], 6), 0);
  assert.equal(pow(G1, id_r, 2) === id_z1, true);
  assert.equal(pow(G1, id_t, 5) === id_z1, true);
  assert.equal(isCentral(G1, id_z1), true);

  assert.equal(pow(G2, id_F, 4), 0);
  assert.equal(pow(G2, id_P, 3) === id_z2, true);
  assert.equal(isCentral(G2, id_z2), true);
  assert.equal(comm(G2, id_uc, id_vc) === id_z2, true);
  assert.equal(hcCount, 27);
  assert.equal(G2.conjClass(id_uc).length, 24);

  assert.equal(pow(G3, id_uf, 3), 0);
  assert.equal(pow(G3, id_vf, 3), 0);
  assert.equal(isCentral(G3, comm(G3, id_uf, id_vf)), true);
  assert.equal(comm(G3, id_uf, id_vf) !== 0, true);
  assert.equal(pow(G4, id_q, 3), 0);
});

// ---------------------------------------------------------------------------
// 2. Species dictionary, 24-element gluon orbit, and derived mass hierarchy
// ---------------------------------------------------------------------------
test("Species dictionary integrity, 24-gluon color octet, and mass hierarchy", () => {
  const gluonMasses = Array.from(GLUON_OCTET_BY_C2.values()).map(g => g.restMassGeV);
  const badMeta = ALL_SPECIES_LIST.filter(sp =>
    !sp.name || !sp.symbol || !sp.symbolTex ||
    !sp.orbitSet.has(sp.c1) ||
    sp.qEm3 !== Math.round((sp.t3L + sp.yCharge) * 3)
  ).map(sp => sp.id);
  const M = (id) => PARTICLE_DICTIONARY[id].restMassGeV;
  const hierarchy = [
    M("nu_e"), M("electron"), M("quark_uB"), M("quark_dR"), M("muon"),
    M("pion_0"), M("kaon_0"), M("proton"), M("neutron"), M("tau"),
    M("quark_bR"), M("w_plus"), M("z_boson"), M("higgs_00"), M("quark_tR"), M("heavy_higgs_A0")
  ];

  assert.equal(ALL_SPECIES_LIST.length, 230);
  assert.equal(NON_GLUON_SPECIES_LIST.length, 222);
  assert.equal(GLUON_OCTET_BY_C2.size, 24);
  assert.deepEqual(badMeta, []);
  assert.equal(M("photon") === 0 && M("graviton") === 0 && gluonMasses.every(m => m === 0), true);
  assert.equal(M("neutron") > M("proton") + M("electron") + M("anti_nu_e"), true);
  for (let i = 1; i < hierarchy.length; i++) {
    assert.ok(
      hierarchy[i] > hierarchy[i - 1],
      `Expected mass[${i}] (${hierarchy[i]}) > mass[${i - 1}] (${hierarchy[i - 1]})`
    );
  }
});

// ---------------------------------------------------------------------------
// 3. Relativistic kinematics, on-shell checks, and recoil beta <= 1
// ---------------------------------------------------------------------------
test("Relativistic 4-momentum kinematics and on-shell threshold checks", () => {
  const prevMode = state.simMode;
  state.simMode = "continuum";
  try {
    const h0 = PARTICLE_DICTIONARY.higgs_00;
    const n0 = PARTICLE_DICTIONARY.neutron;
    const gam = PARTICLE_DICTIONARY.photon;
    const mu = PARTICLE_DICTIONARY.muon;
    const mup = PARTICLE_DICTIONARY.muon_plus;
    const hRay = [{ species: h0 }];
    const gRay = [{ species: gam }];
    const muPair = [{ species: mu }, { species: mup }];

    const poleOk = checkChannelKinematics(hRay, h0.restMassGeV, false);
    const excess1Body = checkChannelKinematics(hRay, h0.restMassGeV * 1.5, false);
    const sub1Body = checkChannelKinematics(hRay, h0.restMassGeV * 0.5, false);
    const massless1Body = checkChannelKinematics(gRay, 1.0, false);
    const muPairOn = checkChannelKinematics(muPair, 2 * mu.restMassGeV + 0.1, false);
    const muPairSub = checkChannelKinematics(muPair, 2 * mu.restMassGeV - 0.01, false);

    assert.equal(poleOk.isOnShell, true);
    assert.equal(poleOk.reason, "resonance_pole");
    assert.equal(excess1Body.isOnShell, false);
    assert.equal(excess1Body.reason, "off_shell_1body");
    assert.equal(sub1Body.isOnShell, false);
    assert.equal(sub1Body.reason, "sub_threshold");
    assert.equal(massless1Body.isOnShell, false);
    assert.equal(massless1Body.reason, "off_shell_1body");
    assert.equal(muPairOn.isOnShell, true);
    assert.equal(muPairSub.isOnShell, false);
    assert.equal(muPairSub.reason, "sub_threshold");
    assert.equal(computeBeamKinematics(n0, 0).beta, 0);
    assert.equal(computeBeamKinematics(gam, 0).beta, 1);
  } finally {
    state.simMode = prevMode;
  }
});

test("End-to-end simulation preserves subluminal relativistic recoil speeds (0 <= beta <= 1)", () => {
  for (const presetKey of ["annihilation", "qcd_quark_gluon", "baryon_confinement", "neutron_beta_decay", "lhc_pp_collider"]) {
    applyPresetToState(presetKey, null);
    const sim = runCayleySimulation();
    let maxBeta = 0, minBeta = Infinity, trackCount = 0;
    for (const sl of sim.posetHistory) {
      for (const oc of sl.outgoing) {
        trackCount++;
        if (oc.beta > maxBeta) maxBeta = oc.beta;
        if (oc.beta < minBeta) minBeta = oc.beta;
      }
    }
    assert.ok(sim.posetHistory.length > 5, `${presetKey}: expected > 5 slices`);
    assert.ok(trackCount > 0, `${presetKey}: expected on-shell outgoing tracks`);
    assert.ok(minBeta >= 0 && maxBeta <= 1.0 + 1e-12, `${presetKey}: invalid beta range [${minBeta}, ${maxBeta}]`);
  }
});

// ---------------------------------------------------------------------------
// 4. Axiom 1.3 vertex conservation across ALL 17 curated presets
// ---------------------------------------------------------------------------
test("All 17 presets satisfy exact Axiom 1.3 mulGStar, additive charges, and Kirchhoff currents", () => {
  const presetKeys = Object.keys(PRESETS);
  assert.equal(presetKeys.length, 17);

  let totalRaysVerified = 0;
  for (const key of presetKeys) {
    const incoming = buildIncomingForPreset(key);
    assert.ok(incoming.length >= 1 && incoming.length <= 3);

    const solved = solveCayleyVertexFactorizations(incoming);
    const inQ3 = incoming.reduce((s, st) => s + (st.species.qEm3 || 0), 0);
    const inBL3 = incoming.reduce((s, st) => s + (st.species.bl3 || 0), 0);
    const inJ = [0, 0, 0, 0];
    for (const st of incoming) {
      const j = kirchhoffCurrent(st.tuple);
      for (let k = 0; k < 4; k++) inJ[k] = (inJ[k] + j[k]) % 3;
    }
    const inSpins2 = incoming.map(s => s.species.spin2 ?? 0);
    let rays = 0, mulBad = 0, chargeBad = 0, kirchBad = 0, spinBad = 0;
    for (const f of solved.factorizations) {
      for (const ray of f.rays) {
        rays++;
        let prod = ray[0].tuple.slice();
        for (let k = 1; k < ray.length; k++) prod = mulGStar(prod, ray[k].tuple);
        if (!eqGStar(prod, solved.hTot)) mulBad++;

        const outQ3 = ray.reduce((s, r) => s + (r.species.qEm3 || 0), 0);
        const outBL3 = ray.reduce((s, r) => s + (r.species.bl3 || 0), 0);
        if (outQ3 !== inQ3 || outBL3 !== inBL3) chargeBad++;

        const outJ = [0, 0, 0, 0];
        for (const r of ray) {
          const j = kirchhoffCurrent(r.tuple);
          for (let k = 0; k < 4; k++) outJ[k] = (outJ[k] + j[k]) % 3;
        }
        if (outJ.some((v, k) => v !== inJ[k])) kirchBad++;

        if (intertwiner2I(inSpins2, ray.map(r => r.species.spin2 ?? 0)) <= 0) spinBad++;
      }
    }

    assert.ok(solved.factorizations.length > 0, `${key}: expected >= 1 factorization`);
    assert.equal(mulBad, 0, `${key}: mulGStar mismatch`);
    assert.equal(chargeBad, 0, `${key}: additive charge mismatch`);
    assert.equal(kirchBad, 0, `${key}: Kirchhoff current mismatch`);
    assert.equal(spinBad, 0, `${key}: 2I spin intertwiner N_2I === 0 violation`);
    totalRaysVerified += rays;
  }

  assert.ok(totalRaysVerified > 2000, `Expected > 2000 total verified rays, got ${totalRaysVerified}`);
});

// ---------------------------------------------------------------------------
// 5. Key physical reaction benchmarks (QCD color triplets, baryon fusion, Higgs & beta decay)
// ---------------------------------------------------------------------------
test("QCD quark-gluon scattering spans all 3 quark colors (R, G, B) and SLAC-MIT DIS preset opens inelastic e-p channels", () => {
  const g01 = PARTICLE_DICTIONARY.gluon_01;
  const dR = PARTICLE_DICTIONARY.quark_dR;
  const downChannels = solveCayleyVertexFactorizations([
    { species: g01, tuple: [g01.orbitG1[0], g01.c2, g01.c3, g01.c4], kin: computeBeamKinematics(g01, 34) },
    { species: dR, tuple: [dR.orbitG1[0], dR.c2, dR.c3, dR.c4], kin: computeBeamKinematics(dR, 34) }
  ]).factorizations.map(f => f.rays[0].map(r => r.species.id));

  assert.equal(downChannels.length, 6);
  const downColors = new Set(downChannels.flat().filter(id => id.startsWith("quark_d")));
  assert.deepEqual([...downColors].sort(), ["quark_dB", "quark_dG", "quark_dR"]);

  // Verify Preset 4 (qcd_quark_gluon): SLAC-MIT fixed-target DIS e-(16.5 GeV) + p(rest)
  // and its default inelastic electroproduction branch e- + p -> e-* + p + pi0 (pi0 -> gamma gamma)
  applyPresetToState("qcd_quark_gluon");
  const prevMode = state.simMode;
  state.simMode = "continuum";
  try {
    const p = PRESETS.qcd_quark_gluon;
    state.selectedBranch = p.defaultBranch ? { ...p.defaultBranch } : null;
    state.secondaryDecayChannel = p.defaultSecondaryDecay || "";
    const sim = runCayleySimulation();
    const onShell = sim.solved.factorizations
      .filter(f => checkChannelKinematics(f.rays[0], sim.solved.sqrtSGeV, sim.solved.isFreePropagation).isOnShell)
      .map(f => f.rays[0].map(r => r.species.id).sort().join("+"));
    const defFact = sim.solved.factorizations[p.defaultBranch.factIdx];
    const defBranchSpecies = defFact ? defFact.rays[p.defaultBranch.rayIdx].map(r => r.species.id).sort().join("+") : "";

    const eBeamGeV = sim.incomingStates[0].kinematics.energyGeV;
    assert.ok(eBeamGeV > 14 && eBeamGeV < 20, `SLAC beam energy should be ~16.5 GeV, got ${eBeamGeV}`);
    assert.equal(sim.incomingStates[1].kinematics.beta, 0, "Proton target should be stationary (fixed target)");
    assert.ok(sim.solved.sqrtSGeV > 5.0 && sim.solved.sqrtSGeV < 6.2, `Expected sqrt(s) ~ 5.6 GeV, got ${sim.solved.sqrtSGeV}`);
    assert.ok(onShell.includes("electron+proton"), "Elastic e- + p channel must be open");
    assert.ok(onShell.includes("electron_boosted+pion_0+proton"), "Inelastic e- + p + pi0 DIS channel must be open");
    assert.ok(onShell.includes("electron_boosted+neutron+pion_plus"), "Inelastic e- + n + pi+ DIS channel must be open");
    assert.equal(defBranchSpecies, "electron_boosted+pion_0+proton", "Default DIS branch must be inelastic e-* + p + pi0");
    assert.equal(sim.secondaryResInfo?.species?.id || "", "pion_0", "Secondary decay parent must be pion_0");
    assert.equal(state.secondaryDecayChannel, "photon+photon", "Default secondary decay must be pi0 -> gamma + gamma");
  } finally {
    state.simMode = prevMode;
  }

  // Under u_C = F * d_C, F rotates the Delta(27)_c axes (0,1) <-> (1,0), so:
  // - gluon_10 + quark_uB yields 6 pure g + u_C channels spanning all 3 colors (R, G, B)
  // - gluon_01 + quark_uB directly flips u_B -> u_G and opens weak charged-current W+ + d_G
  const g10 = PARTICLE_DICTIONARY.gluon_10;
  const uB = PARTICLE_DICTIONARY.quark_uB;
  const upPureChannels = solveCayleyVertexFactorizations([
    { species: g10, tuple: [g10.orbitG1[0], g10.c2, g10.c3, g10.c4], kin: computeBeamKinematics(g10, 34) },
    { species: uB, tuple: [uB.orbitG1[0], uB.c2, uB.c3, uB.c4], kin: computeBeamKinematics(uB, 34) }
  ]).factorizations.map(f => f.rays[0].map(r => r.species.id));

  assert.equal(upPureChannels.length, 6);
  const upPureColors = new Set(upPureChannels.flat().filter(id => id.startsWith("quark_u")));
  assert.deepEqual([...upPureColors].sort(), ["quark_uB", "quark_uG", "quark_uR"]);

  const upFlipChannels = solveCayleyVertexFactorizations([
    { species: g01, tuple: [g01.orbitG1[0], g01.c2, g01.c3, g01.c4], kin: computeBeamKinematics(g01, 34) },
    { species: uB, tuple: [uB.orbitG1[0], uB.c2, uB.c3, uB.c4], kin: computeBeamKinematics(uB, 34) }
  ]).factorizations.map(f => f.rays[0].map(r => r.species.id));
  assert.ok(upFlipChannels.some(r => r.includes("w_plus") && r.includes("quark_dG")));
  const upFlipColors = new Set(upFlipChannels.flat().filter(id => /^quark_u[RGB]$/.test(id)));
  assert.deepEqual([...upFlipColors].sort(), ["quark_uB", "quark_uG", "quark_uR"]);
});

test("Baryon confinement, neutron beta decay, non-Abelian 3-gluon, and Shell-0 Higgs decays", () => {
  applyPresetToState("baryon_confinement", null);
  const prevMode = state.simMode;
  state.simMode = "continuum";
  let nFusion, nKin;
  try {
    // 1. Baryon confinement: d_R + d_G + u_B -> n on-shell resonance pole at default slider 36
    const simBar = runCayleySimulation();
    nFusion = simBar.solved.factorizations.find(f => f.rays[0].length === 1 && f.rays[0][0].species.id === "neutron");
    nKin = checkChannelKinematics(nFusion.rays[0], simBar.solved.sqrtSGeV, false);
  } finally {
    state.simMode = prevMode;
  }

  // 2. Neutron beta decay: n -> e- + p + anti_nu_e
  const pBeta = PRESETS.neutron_beta_decay;
  const spN = getSpeciesById(pBeta.slots[0].species);
  const solBeta = solveCayleyVertexFactorizations([{
    species: spN, tuple: [spN.orbitG1[0], spN.c2, spN.c3, spN.c4], kin: computeBeamKinematics(spN, 0)
  }]);
  const betaIds = solBeta.factorizations[0].rays[0].map(r => r.species.id).sort();

  // 3. Non-Abelian 3-gluon: g(1,0) + g(0,1) -> g(1,1) fusion + g + g channel starting with incoming pair
  const p3g = PRESETS.qcd_3gluon;
  const in3g = p3g.slots.slice(0, p3g.count).map(sl => {
    const sp = getSpeciesById(sl.species);
    return { species: sp, tuple: [sp.orbitG1[sl.orbitIdx], sp.c2, sp.c3, sp.c4], kin: computeBeamKinematics(sp, 34) };
  });
  const sol3g = solveCayleyVertexFactorizations(in3g);
  const hasG11Fusion = sol3g.factorizations.some(f => f.rays[0].length === 1 && f.rays[0][0].species.id === "gluon_11");
  const ggChan = sol3g.factorizations.find(f => f.key === "gluon+gluon");
  const ggFirstIds = ggChan ? ggChan.rays[0].map(r => r.species.id) : [];

  // 4. Shell-0 Higgs secondary decays: must include gamma+gamma and g+g with exact antipodal mulGStar
  const h0 = PARTICLE_DICTIONARY.higgs_00;
  const hDec = findExactShell0DecayChannels(h0, [0, 0, 0, 0]);
  const hKeys = hDec.map(d => d.key);
  let hBad = 0;
  for (const d of hDec) {
    for (const ray of d.rays) {
      if (!eqGStar(mulGStar(ray[0].tuple, ray[1].tuple), [0, 0, 0, 0])) hBad++;
    }
  }

  assert.equal(Boolean(nFusion), true);
  assert.equal(nKin.reason, "resonance_pole");
  assert.deepEqual(betaIds, ["anti_nu_e", "electron", "proton"]);
  assert.equal(hasG11Fusion, true);
  assert.deepEqual(ggFirstIds, ["gluon_10", "gluon_01"]);
  assert.equal(hKeys.includes("photon+photon"), true);
  assert.equal(hKeys.includes("gluon+gluon"), true);
  assert.equal(hBad, 0);
});

test("Outgoing massless gluon in qcd_3gluon reaches the [0, L]^3 arena wall and fades smoothly when interpolated", () => {
  applyPresetToState("qcd_3gluon", { factIdx: 2, rayIdx: 0 });
  state.slots[0].energySlider = 85;
  state.slots[1].energySlider = 88;
  const sim = runCayleySimulation();
  let lastVisible = null;
  for (const sl of sim.posetHistory) {
    const g = sl.outgoing.find(oc => oc.trackId === 1 && oc.sites.length > 0 && oc.stats.totalProb >= 1e-4);
    if (g) lastVisible = { step: sl.step, y: g.stats.centroid[1], prob: g.stats.totalProb };
  }
  const tLast = lastVisible.step * STEP_DT;
  const sampleP = (tVal) => {
    const interp = computeInterpolatedClouds(sim.posetHistory, tVal / STEP_DT);
    const entry = interp.outgoing.find(e => e.cloud.trackId === 1);
    return entry ? entry.interpProb : 0;
  };
  const exitInfo = {
    lastVisible,
    p0: sampleP(tLast),
    p40: sampleP(tLast + 0.4 * STEP_DT),
    p70: sampleP(tLast + 0.7 * STEP_DT),
    pEnd: sampleP(tLast + STEP_DT)
  };

  assert.ok(exitInfo.lastVisible !== null, "Expected outgoing g(1,1) track to be visible");
  assert.ok(exitInfo.lastVisible.y < 0.15 || exitInfo.lastVisible.y > 9.85,
    `Expected g(1,1) to reach an arena y-wall before exiting, stopped at y=${exitInfo.lastVisible.y}`);
  assert.ok(exitInfo.p0 > exitInfo.p40 && exitInfo.p40 > exitInfo.p70 && exitInfo.p70 > exitInfo.pEnd,
    `Expected monotonic fade across wall exit: ${JSON.stringify(exitInfo)}`);
  assert.equal(exitInfo.pEnd, 0);
});

test("Secondary Shell-0 resonance decay supports full superposition ('all'), single channel, and 'off'", () => {
  applyPresetToState("qcd_3gluon", { factIdx: 2, rayIdx: 0 });
  state.slots[0].energySlider = 85;
  state.slots[1].energySlider = 88;
  state.posetDecayTime = 5.0;

  // 1. Default / 'all' superposition emits daughters across all h^0 decay channels
  state.secondaryDecayChannel = "all";
  const simAll = runCayleySimulation();
  const afterDecayAll = simAll.posetHistory[20].outgoing.filter(oc => oc.trackId > 2);
  const allSpecies = [...new Set(afterDecayAll.map(oc => oc.species.id))];
  const betasOk = afterDecayAll.every(oc => oc.beta > 0 && oc.beta <= 1.0 + 1e-12);

  // 2. Specific channel ('photon+photon') emits only photons
  state.secondaryDecayChannel = "photon+photon";
  const simGam = runCayleySimulation();
  const afterDecayGam = simGam.posetHistory[20].outgoing.filter(oc => oc.trackId > 2);
  const gamSpecies = [...new Set(afterDecayGam.map(oc => oc.species.id))];

  // 3. 'off' keeps h^0 stable with no secondary decay tracks
  state.secondaryDecayChannel = "off";
  const simOff = runCayleySimulation();
  const afterDecayOff = simOff.posetHistory[20].outgoing.filter(oc => oc.trackId > 2);
  const hStillPresent = simOff.posetHistory[20].outgoing.some(oc => oc.species.id === "higgs_00" && oc.sites.length > 0);

  assert.ok(afterDecayAll.length >= 20, `Expected daughters across all channels, got ${afterDecayAll.length}`);
  assert.ok(allSpecies.length >= 10, `Expected diverse daughter species in 'all' mode, got ${allSpecies.length}`);
  assert.equal(allSpecies.includes("photon"), true);
  assert.equal(allSpecies.includes("electron"), true);
  assert.equal(betasOk, true);
  assert.deepEqual(gamSpecies, ["photon"]);
  assert.equal(afterDecayOff.length, 0);
  assert.equal(hStillPresent, true);
});

test("All unstable Shell-0 scalars (h^0, H_e, H_e†, A^0, H^0, H^+, H^-) decay cleanly while WIMPs stay stable", () => {
  const D = PARTICLE_DICTIONARY;
  const counts = {};
  for (const id of ["higgs_00", "higgs_01", "higgs_01_bar", "heavy_higgs_A0", "heavy_higgs_H0", "heavy_higgs_plus", "heavy_higgs_minus", "wimp_0", "wimp_plus", "wimp_minus"]) {
    const sp = D[id];
    counts[id] = findExactShell0DecayChannels(sp, sp.baseTuple).length;
  }

  // Check annihilation -> H_e + H_e† at high energy with CPT-paired secondary decay
  const prevMode = state.simMode;
  state.simMode = "continuum";
  let sim, heIdx;
  try {
    state.activePreset = "annihilation";
    state.particleCount = 2;
    state.slots[0] = { species: "electron", orbitIdx: 0, energySlider: 100 };
    state.slots[1] = { species: "positron", orbitIdx: 0, energySlider: 100 };
    state.selectedBranch = null;
    const pre = runCayleySimulation();
    heIdx = pre.solved.factorizations.findIndex(f => {
      const ids = f.rays[0].map(r => r.species.id).sort();
      return ids.length === 2 && ids[0] === "higgs_01" && ids[1] === "higgs_01_bar";
    });
    state.selectedBranch = { factIdx: heIdx, rayIdx: 0 };
    state.secondaryDecayChannel = "muon_R+positron";
    state.posetDecayTime = 2.0;
    sim = runCayleySimulation();
  } finally {
    state.simMode = prevMode;
  }

  const lastSlice = sim.posetHistory[22];
  const decTracks = lastSlice.outgoing.filter(oc => oc.trackId > 2);
  const decSpecies = [...new Set(decTracks.map(oc => oc.species.id))].sort();
  // Verify exact Axiom 1.3 (muon_R * positron === H_e with zero c1 overwrite) AND back-to-back continuum lab motion
  const muTrk = decTracks.find(oc => oc.species.id === "muon_R");
  const posTrk = decTracks.find(oc => oc.species.id === "positron");
  const axiom13Exact = Boolean(muTrk && posTrk && eqGStar(mulGStar(muTrk.tuple, posTrk.tuple), D.higgs_01.baseTuple) && G1.mul[muTrk.c1][posTrk.c1] === id_z1);
  const d1 = muTrk ? [muTrk.stats.centroid[0] - muTrk.originPos[0], muTrk.stats.centroid[1] - muTrk.originPos[1], muTrk.stats.centroid[2] - muTrk.originPos[2]] : [0, 0, 0];
  const d2 = posTrk ? [posTrk.stats.centroid[0] - posTrk.originPos[0], posTrk.stats.centroid[1] - posTrk.originPos[1], posTrk.stats.centroid[2] - posTrk.originPos[2]] : [0, 0, 0];
  const dot = (d1[0] * d2[0] + d1[1] * d2[1] + d1[2] * d2[2]) / ((Math.hypot(...d1) * Math.hypot(...d2)) || 1);

  assert.ok(counts.higgs_00 > 0);
  assert.equal(counts.higgs_01, 3);
  assert.equal(counts.higgs_01_bar, 3);
  assert.equal(counts.heavy_higgs_A0, 1);
  assert.equal(counts.heavy_higgs_H0, 4);
  assert.ok(counts.heavy_higgs_plus > 0);
  assert.ok(counts.heavy_higgs_minus > 0);
  assert.equal(counts.wimp_0, 0);
  assert.equal(counts.wimp_plus, 0);
  assert.equal(counts.wimp_minus, 0);
  assert.ok(heIdx >= 0);
  assert.equal(sim.secondaryResInfo?.species?.id, "higgs_01");
  assert.deepEqual(sim.secondaryResInfo?.partners?.map(p => p.id), ["higgs_01_bar"]);
  assert.deepEqual(decSpecies, ["electron", "muon_R", "muon_plus_L", "positron"]);
  assert.equal(axiom13Exact, true, "H_e decay daughters must obey exact Axiom 1.3 (c1_a * c1_b === z_1) with zero c1 overwrite");
  assert.ok(dot < -0.99, `Expected back-to-back H_e daughters in continuum mode, got dot=${dot}`);
});

test("Moving unstable daughters (K+/K-, pi0, mu, W+) offer exact secondary decays with CPT mirroring", () => {
  const D = PARTICLE_DICTIONARY;
  const chKp = findExactSecondaryDecayChannels(D.kaon_plus, D.kaon_plus.baseTuple);
  const chPi0 = findExactSecondaryDecayChannels(D.pion_0, D.pion_0.baseTuple);
  const chMu = findExactSecondaryDecayChannels(D.muon, D.muon.baseTuple);
  const chW = findExactSecondaryDecayChannels(D.w_plus, D.w_plus.baseTuple);
  const chE = findExactSecondaryDecayChannels(D.electron, D.electron.baseTuple);
  const chP = findExactSecondaryDecayChannels(D.proton, D.proton.baseTuple);

  // annihilation -> K+ + K- with in-flight decay at tDecay = 2.0
  state.activePreset = "annihilation";
  state.particleCount = 2;
  state.slots[0] = { species: "electron", orbitIdx: 0, energySlider: 100 };
  state.slots[1] = { species: "positron", orbitIdx: 0, energySlider: 100 };
  state.selectedBranch = null;
  const pre = runCayleySimulation();
  const kIdx = pre.solved.factorizations.findIndex(f => {
    const ids = f.rays[0].map(r => r.species.id).sort();
    return ids.length === 2 && ids[0] === "kaon_minus" && ids[1] === "kaon_plus";
  });
  state.selectedBranch = { factIdx: kIdx, rayIdx: 0 };
  state.secondaryDecayChannel = chKp[0].key;
  state.posetDecayTime = 2.0;
  const sim = runCayleySimulation();
  const decayedTracks = sim.posetHistory.flatMap(sl => sl.outgoing.filter(oc => oc.trackId > 2));
  const decSpecies = [...new Set(decayedTracks.map(oc => oc.species.id))].sort();
  const allChKpExact = chKp.every(c =>
    eqGStar(c.rays[0].reduce((acc, r) => mulGStar(acc, r.tuple), [0, 0, 0, 0]), D.kaon_plus.baseTuple)
  );
  const allChPExact = chP.every(c =>
    eqGStar(c.rays[0].reduce((acc, r) => mulGStar(acc, r.tuple), [0, 0, 0, 0]), D.proton.baseTuple)
  );

  assert.ok(chKp.length > 0, "K+ must have exact secondary decays");
  assert.equal(chKp.some(c => c.rays[0].some(r => G2_IS_COLOR_TRIPLET[r.tuple[1]])), true, "Without dynamical confinement, K+ honestly exposes exact Axiom 1.3 parton-level q qbar decays");
  assert.equal(allChKpExact, true, "Every K+ decay channel must satisfy exact Axiom 1.3 mulGStar");
  assert.equal(chPi0.some(c => c.key === "photon+photon"), true, "pi^0 must include exact gamma+gamma decay");
  assert.ok(chMu.length > 0 && chW.length > 0);
  assert.equal(chE.length, 0, "Elementary electron must remain strictly stable");
  assert.ok(chP.length > 0 && chP.some(c => c.rays[0].some(r => G2_IS_COLOR_TRIPLET[r.tuple[1]])) && allChPExact, "Without dynamical QCD binding, proton honestly exposes exact Axiom 1.3 valence-quark dissociation");
  assert.equal(state.enableTChannelExchange, false, "Scripted two-vertex t-channel exchange must be OFF by default");
  assert.equal(sim.secondaryResInfo?.species?.id, "kaon_plus");
  assert.deepEqual(sim.secondaryResInfo?.partners?.map(p => p.id), ["kaon_minus"]);
  assert.ok(decayedTracks.length > 0, "K+ + K- must decay in-flight at tDecay = 2.0");
  assert.ok(decSpecies.length >= 4, `Expected CPT-mirrored daughters from both K+ and K-, got ${decSpecies}`);
});

test("Complete 6-variant quarks (all 6 flavors), 8-gluon octet, 2HDM quartet, and kaon quartet", () => {
  const quarkSets = ["u", "d", "c", "s", "t", "b"].map(f => [
    f,
    ["quark_" + f + "R", "quark_" + f + "G", "quark_" + f + "B"],
    ["antiquark_" + f + "R", "antiquark_" + f + "G", "antiquark_" + f + "B"]
  ]);
  const g = PARTICLE_DICTIONARY.gluon_01;
  for (const [flav, qs, aqs] of quarkSets) {
    let pairsOk = true, orbitsOk = true;
    for (let i = 0; i < 3; i++) {
      const q = PARTICLE_DICTIONARY[qs[i]];
      const aq = PARTICLE_DICTIONARY[aqs[i]];
      if (!q || !aq) { pairsOk = false; continue; }
      const prod = mulGStar(q.baseTuple, aq.baseTuple);
      if (!eqGStar(prod, [0, 0, 0, 0]) || q.qEm3 + aq.qEm3 !== 0 || q.bl3 + aq.bl3 !== 0) pairsOk = false;
      if (q.orbitG1.length !== 12 || aq.orbitG1.length !== 12) orbitsOk = false;
    }
    const q0 = PARTICLE_DICTIONARY[qs[0]];
    const aq0 = PARTICLE_DICTIONARY[aqs[0]];
    const qOut = new Set(solveCayleyVertexFactorizations([
      { species: g, tuple: g.baseTuple, kin: computeBeamKinematics(g, 34) },
      { species: q0, tuple: q0.baseTuple, kin: computeBeamKinematics(q0, 34) }
    ]).factorizations.flatMap(f => f.rays[0].map(r => r.species.id)).filter(id => qs.includes(id)));
    const aqOut = new Set(solveCayleyVertexFactorizations([
      { species: g, tuple: g.baseTuple, kin: computeBeamKinematics(g, 34) },
      { species: aq0, tuple: aq0.baseTuple, kin: computeBeamKinematics(aq0, 34) }
    ]).factorizations.flatMap(f => f.rays[0].map(r => r.species.id)).filter(id => aqs.includes(id)));

    assert.equal(pairsOk, true, `${flav}: conjugate pair product/charge mismatch`);
    assert.equal(orbitsOk, true, `${flav}: expected pure 12-element 12_a timelike orbit`);
    assert.equal(qOut.size, 3, `${flav}: expected 3 quark colors in gluon scattering`);
    assert.equal(aqOut.size, 3, `${flav}: expected 3 antiquark colors in gluon scattering`);
  }

  const baseGluons = ["gluon_10", "gluon_20", "gluon_01", "gluon_02", "gluon_11", "gluon_22", "gluon_12", "gluon_21"];
  const gluonsOk = baseGluons.every(id => {
    const sp = PARTICLE_DICTIONARY[id];
    return Boolean(sp && sp.isGluon && GLUON_OCTET_BY_C2.get(sp.c2) === sp);
  });
  assert.equal(gluonsOk, true, "All 8 QCD base gluons must map directly into GLUON_OCTET_BY_C2");

  const A0 = PARTICLE_DICTIONARY.heavy_higgs_A0;
  const H0 = PARTICLE_DICTIONARY.heavy_higgs_H0;
  const Hp = PARTICLE_DICTIONARY.heavy_higgs_plus;
  const Hm = PARTICLE_DICTIONARY.heavy_higgs_minus;
  const h2hdmOk =
    A0.c3 === 0 && H0.c3 === 0 && Hp.c3 === 0 && Hm.c3 === 0 &&
    eqGStar(mulGStar(A0.baseTuple, A0.baseTuple), [0, 0, 0, 0]) &&
    eqGStar(mulGStar(H0.baseTuple, H0.baseTuple), [0, 0, 0, 0]) &&
    eqGStar(mulGStar(Hp.baseTuple, Hm.baseTuple), [0, 0, 0, 0]) &&
    Hp.qEm3 === 3 && Hm.qEm3 === -3 &&
    A0.restMassGeV < Hp.restMassGeV && Hp.restMassGeV < H0.restMassGeV &&
    G1_SHELL[PARTICLE_DICTIONARY.wimp_0.c1] === 0 &&
    G1_SHELL[PARTICLE_DICTIONARY.wimp_plus.c1] === 0 &&
    G1_SHELL[PARTICLE_DICTIONARY.wimp_minus.c1] === 0;
  assert.equal(h2hdmOk, true, "Heavy 2HDM quartet (A0, H0, H+, H-) failed conjugate/mass checks");

  const Kp = PARTICLE_DICTIONARY.kaon_plus;
  const Km = PARTICLE_DICTIONARY.kaon_minus;
  const hDecKeys = findExactShell0DecayChannels(PARTICLE_DICTIONARY.higgs_00, [0, 0, 0, 0]).map(d => d.key);
  const kaonsOk =
    eqGStar(mulGStar(Kp.baseTuple, Km.baseTuple), [0, 0, 0, 0]) &&
    Kp.qEm3 === 3 && Km.qEm3 === -3 &&
    Math.abs(Kp.restMassGeV - PARTICLE_DICTIONARY.kaon_0.restMassGeV) < 1e-12 &&
    hDecKeys.includes("kaon_minus+kaon_plus");
  assert.equal(kaonsOk, true, "Charged kaons (K+, K-) failed conjugate/mass/decay checks");
});

test("All species & gluons render purely in the 7 generators {r, t, F, P, u_f, v_f, q} with zero shorthand symbols", () => {
  const all = ALL_SPECIES_LIST.concat(Array.from(GLUON_OCTET_BY_C2.values()));
  const badRe = /(z₁|z_1|z₂|z_2|F₁|F_1|F₂|F_2|F₃|F_3|P̄|\\bar\{P\}|u_c|v_c|w_f)/;
  const badWordRe = /(z₁|z_1|z₂|z_2|F₁|F_1|F₂|F_2|F₃|F_3|P̄|\\bar\{P\}|u_c|v_c|w_f|\bs\b)/;
  const offending = [];
  for (const sp of all) {
    for (const field of ["name", "symbol", "symbolTex"]) {
      if (badRe.test(String(sp[field] || ""))) offending.push(sp.id + "." + field + "=" + sp[field]);
    }
    for (const field of ["word", "wordTex", "tupleStr"]) {
      if (badWordRe.test(String(sp[field] || ""))) offending.push(sp.id + "." + field + "=" + sp[field]);
    }
  }

  assert.deepEqual(offending, []);
  assert.equal(PARTICLE_DICTIONARY.proton.tupleStr, "(t, P⁻¹·F²·P·F⁻¹·P⁻¹·F·P, 1, 1)");
  assert.equal(PARTICLE_DICTIONARY.neutron.tupleStr, "(t, P·F·P⁻¹·F⁻¹·P·F²·P⁻¹, 1, 1)");
  assert.equal(PARTICLE_DICTIONARY.higgs_00.tupleStr, "(1, 1, 1, 1)");
  assert.equal(G1_CLASS_NAME[id_z1], "1_b (r²)");
});

test("Exact quark weak-isospin rule u_C = F*d_C yields p = u_R*d_G*u_B != n = d_R*d_G*u_B", () => {
  const D = PARTICLE_DICTIONARY;
  const mul3 = (a, b, c) => mulGStar(mulGStar(a, b), c);
  const nProd = mul3(D.quark_dR.baseTuple, D.quark_dG.baseTuple, D.quark_uB.baseTuple);
  const pProd = mul3(D.quark_uR.baseTuple, D.quark_dG.baseTuple, D.quark_uB.baseTuple);
  const quarkBetaOk = ["R", "G", "B"].every(c => {
    const d = D["quark_d" + c], u = D["quark_u" + c];
    return eqGStar(mul3(D.electron.baseTuple, u.baseTuple, D.anti_nu_e.baseTuple), [
      G1.mul[G1.mul[D.electron.c1][u.c1]][D.anti_nu_e.c1], d.c2, d.c3, d.c4
    ]) && G2.mul[D.electron.c2][u.c2] === d.c2;
  });
  const pionPlusOk = ["R", "G", "B"].every(c =>
    G2.mul[D["quark_u" + c].c2][D["antiquark_d" + c].c2] === D.pion_plus.c2
  );
  const pFusion = solveCayleyVertexFactorizations([
    { species: D.quark_uR, tuple: D.quark_uR.baseTuple, kin: computeBeamKinematics(D.quark_uR, 36) },
    { species: D.quark_dG, tuple: D.quark_dG.baseTuple, kin: computeBeamKinematics(D.quark_dG, 36) },
    { species: D.quark_uB, tuple: D.quark_uB.baseTuple, kin: computeBeamKinematics(D.quark_uB, 36) }
  ]).factorizations.some(f => f.rays[0].length === 1 && f.rays[0][0].species.id === "proton");

  assert.equal(eqGStar(nProd, D.neutron.baseTuple), true);
  assert.equal(eqGStar(pProd, D.proton.baseTuple), true);
  assert.equal(!eqGStar(D.proton.baseTuple, D.neutron.baseTuple), true);
  assert.equal(D.proton.c2 === G2.mul[id_F][D.neutron.c2], true);
  assert.equal(quarkBetaOk, true);
  assert.equal(pionPlusOk, true);
  assert.equal(pFusion, true);
});

test("Full CPT x chirality x Shell-2 closure across leptons, neutrinos, quarks, nucleons, and H_e", () => {
  const D = PARTICLE_DICTIONARY;
  const uniqueTuples = new Set(ALL_SPECIES_LIST.map(sp => sp.baseTuple.join(","))).size;
  assert.equal(uniqueTuples, ALL_SPECIES_LIST.length);

  const gens = [
    { l: "electron", lp: "positron", nu: "nu_e", prevL: "tau" },
    { l: "muon", lp: "muon_plus", nu: "nu_mu", prevL: "electron" },
    { l: "tau", lp: "tau_plus", nu: "nu_tau", prevL: "muon" }
  ];
  const hasBoostAbsorb = (boson, boosted, target, rightBoson) => boson.orbitG1.some(r => {
    const b = [r, boson.c2, 0, 0];
    const prod = rightBoson ? mulGStar(boosted.baseTuple, b) : mulGStar(b, boosted.baseTuple);
    return target.orbitSet.has(prod[0]) && prod[1] === target.c2 && prod[2] === target.c3 && prod[3] === target.c4;
  });
  const isCptPair = (a, b) =>
    eqGStar(mulGStar(a.baseTuple, b.baseTuple), [0, 0, 0, 0]) &&
    a.qEm3 + b.qEm3 === 0 && a.bl3 + b.bl3 === 0 &&
    Math.abs(a.t3L + b.t3L) < 1e-12 && Math.abs(a.yCharge + b.yCharge) < 1e-12;

  for (const g of gens) {
    const lL = D[g.l], pR = D[g.lp];
    const lR = D[g.l + "_R"], pL = D[g.lp + "_L"];
    const lLb = D[g.l + "_boosted"], pRb = D[g.lp + "_boosted"];
    const lRb = D[g.l + "_R_boosted"], pLb = D[g.lp + "_L_boosted"];
    const nuL = D[g.nu], anR = D["anti_" + g.nu];
    const nuR = D[g.nu + "_R"], anL = D["anti_" + g.nu + "_L"];
    const nuLb = D[g.nu + "_boosted"], anRb = D["anti_" + g.nu + "_boosted"];
    const nuRb = D[g.nu + "_R_boosted"], anLb = D["anti_" + g.nu + "_L_boosted"];
    const prevL = D[g.prevL];

    assert.equal(
      isCptPair(lL, pR) && isCptPair(lR, pL) && isCptPair(lLb, pRb) && isCptPair(lRb, pLb) &&
      isCptPair(nuL, anR) && isCptPair(nuR, anL) && isCptPair(nuLb, anRb) && isCptPair(nuRb, anLb),
      true, `${g.l}: all 8 lepton/neutrino pairs must satisfy exact CPT inversion`
    );
    assert.equal(
      eqGStar(mulGStar(D.higgs_01.baseTuple, prevL.baseTuple), lR.baseTuple) &&
      eqGStar(mulGStar(D.higgs_01_bar.baseTuple, lR.baseTuple), prevL.baseTuple),
      true, `${g.l}: H_e and H_e_bar must invert Yukawa chirality flips`
    );
    assert.equal(
      hasBoostAbsorb(D.photon, lLb, lL, false) && hasBoostAbsorb(D.photon, pRb, pR, true) &&
      hasBoostAbsorb(D.photon, lRb, lR, false) && hasBoostAbsorb(D.photon, pLb, pL, true) &&
      hasBoostAbsorb(D.graviton, nuLb, nuL, false) && hasBoostAbsorb(D.graviton, anRb, anR, true) &&
      hasBoostAbsorb(D.graviton, nuRb, nuR, false) && hasBoostAbsorb(D.graviton, anLb, anL, true),
      true, `${g.l}: all boosted leptons/neutrinos must absorb photon/graviton to Shell 1`
    );
    const comptonWeak = solveCayleyVertexFactorizations([
      { species: D.photon, tuple: D.photon.baseTuple, kin: computeBeamKinematics(D.photon, 60) },
      { species: lLb, tuple: lLb.baseTuple, kin: computeBeamKinematics(lLb, 60) }
    ]).factorizations.some(f => {
      const ids = f.rays[0].map(r => r.species.id);
      return ids.includes("w_minus") && ids.includes(g.nu + "_boosted");
    });
    assert.equal(comptonWeak, true, `${g.l}: photon + l-_L* must open W^- + nu*`);
    assert.equal([pR, lR, pL, lLb, pRb, lRb, pLb].every(sp => Math.abs(sp.restMassGeV - lL.restMassGeV) < 1e-12), true, `${g.l}: all 8 charged lepton states must share exact rest mass`);
    assert.equal([anR, nuR, anL, nuLb, anRb, nuRb, anLb].every(sp => Math.abs(sp.restMassGeV - nuL.restMassGeV) < 1e-18), true, `${g.l}: all 8 neutrino states must share exact rest mass`);
  }

  for (const f of ["u", "d", "c", "s", "t", "b"]) {
    const mRef = D["quark_" + f + "R"].restMassGeV;
    let cptOk = true, comptonOk = true, massesOk = true;
    for (const col of ["R", "G", "B"]) {
      const qL = D["quark_" + f + col], aqR = D["antiquark_" + f + col];
      const qR = D["quark_" + f + col + "_R"], aqL = D["antiquark_" + f + col + "_L"];
      const qLb = D["quark_" + f + col + "_boosted"], aqRb = D["antiquark_" + f + col + "_boosted"];
      const qRb = D["quark_" + f + col + "_R_boosted"], aqLb = D["antiquark_" + f + col + "_L_boosted"];
      if (!(isCptPair(qL, aqR) && isCptPair(qR, aqL) && isCptPair(qLb, aqRb) && isCptPair(qRb, aqLb))) cptOk = false;
      if (!(hasBoostAbsorb(D.photon, qLb, qL, false) && hasBoostAbsorb(D.photon, aqRb, aqR, true) &&
            hasBoostAbsorb(D.photon, qRb, qR, false) && hasBoostAbsorb(D.photon, aqLb, aqL, true))) comptonOk = false;
      if (![qL, aqR, qR, aqL, qLb, aqRb, qRb, aqLb].every(sp => Math.abs(sp.restMassGeV - mRef) < 1e-12)) massesOk = false;
    }
    assert.equal(cptOk, true, `quark ${f}: all 12 CPT pairs must satisfy exact inversion`);
    assert.equal(comptonOk, true, `quark ${f}: all 12 boosted quark/antiquark states must absorb photon to Shell 1`);
    assert.equal(massesOk, true, `quark ${f}: all 24 states must share exact rest mass`);
  }

  const nucleonHiggsOk =
    isCptPair(D.proton, D.antiproton) && isCptPair(D.proton_boosted, D.antiproton_boosted) &&
    isCptPair(D.neutron, D.antineutron) && isCptPair(D.neutron_boosted, D.antineutron_boosted) &&
    isCptPair(D.higgs_01, D.higgs_01_bar) &&
    hasBoostAbsorb(D.photon, D.proton_boosted, D.proton, false) &&
    hasBoostAbsorb(D.photon, D.antiproton_boosted, D.antiproton, true) &&
    hasBoostAbsorb(D.graviton, D.neutron_boosted, D.neutron, false) &&
    hasBoostAbsorb(D.graviton, D.antineutron_boosted, D.antineutron, true) &&
    Math.abs(D.proton_boosted.restMassGeV - D.proton.restMassGeV) < 1e-12 &&
    Math.abs(D.neutron_boosted.restMassGeV - D.neutron.restMassGeV) < 1e-12 &&
    Math.abs(D.higgs_01_bar.restMassGeV - D.higgs_01.restMassGeV) < 1e-12;
  assert.equal(nucleonHiggsOk, true, "Boosted nucleons and H_e_bar failed CPT/boost/mass checks");
});

test("Simulation Mode: Continuum mode conserves 4-momentum in moving pion decay; Pure Cayley mode enforces discrete 2I shell speeds", () => {
  const prevMode = state.simMode;
  try {
    // 1. Continuum relativistic mode on SLAC DIS branch 14 + moving pi0 -> e-* + gamma + e+
    applyPresetToState("qcd_quark_gluon", { factIdx: 14, rayIdx: 0 });
    state.secondaryDecayChannel = "electron_boosted+photon+positron";
    state.posetDecayTime = 2.5;
    state.simMode = "continuum";

    const simCont = runCayleySimulation();
    const piS8 = simCont.posetHistory[8].outgoing.find(o => o.species.id === "pion_0");
    const piS10 = simCont.posetHistory[10].outgoing.find(o => o.species.id === "pion_0");
    const piDisp = [0, 1, 2].map(ax => piS10.stats.centroid[ax] - piS8.stats.centroid[ax]);
    const sec12 = simCont.posetHistory[12].outgoing.filter(o => o.isSecondaryDaughter);
    const sec14 = simCont.posetHistory[14].outgoing.filter(o => o.isSecondaryDaughter);
    const secDots = sec12.map(d12 => {
      const d14 = sec14.find(x => x.trackId === d12.trackId);
      if (!d14) return 0;
      const disp = [0, 1, 2].map(ax => d14.stats.centroid[ax] - d12.stats.centroid[ax]);
      return disp[0] * piDisp[0] + disp[1] * piDisp[1] + disp[2] * piDisp[2];
    });
    const testRay = simCont.secondaryResInfo.channels.find(c => c.key === "electron_boosted+photon+positron").rays[0];
    const mPi = PARTICLE_DICTIONARY.pion_0.restMassGeV;
    const pBeta = [0.85, 0.25, -0.15];
    const gP = 1 / Math.sqrt(1 - (pBeta[0] ** 2 + pBeta[1] ** 2 + pBeta[2] ** 2));
    const boosted = solveBalancedRestMomenta(testRay, mPi).map(rm => boostFourMomentum(rm.E, rm.p, pBeta));
    const sumE = boosted.reduce((s, b) => s + b.E, 0);
    const sumP = [0, 1, 2].map(ax => boosted.reduce((s, b) => s + b.p[ax], 0));
    const errE = Math.abs(sumE - gP * mPi);
    const errP = Math.hypot(sumP[0] - gP * mPi * pBeta[0], sumP[1] - gP * mPi * pBeta[1], sumP[2] - gP * mPi * pBeta[2]);

    // 2. Pure Cayley-graph (2I) mode: locked to 5 quantized 2I shell speeds, no sqrt(s) cutoff
    state.simMode = "cayley";
    const simCay = runCayleySimulation();
    const cayInBetas = simCay.incomingStates.map(inc => inc.kinematics.beta);
    const expectedShell1Beta = getPureCayleyBeta(simCay.incomingStates[0].c1);
    const allOpenInCayley = simCay.solved.factorizations.every(f =>
      checkChannelKinematics(f.rays[0], simCay.solved.sqrtSGeV, false).isOnShell
    );

    assert.ok(Math.hypot(...piDisp) > 0.2, "Primary pion must be moving before decay");
    assert.equal(sec12.length, 3, "Expected 3 secondary daughters from pi0 -> e-* + gamma + e+");
    assert.equal(secDots.length === 3 && secDots.every(d => d > 0), true, "All 3 boosted secondary daughters must move forward along the parent pion in continuum mode");
    assert.ok(errE < 1e-8 && errP < 1e-8, `Expected exact 4-momentum conservation, got errE=${errE}, errP=${errP}`);
    assert.ok(Math.abs(cayInBetas[0] - expectedShell1Beta) < 1e-9 && Math.abs(cayInBetas[1] - expectedShell1Beta) < 1e-9,
      "Pure Cayley mode must lock both Shell-1 beams to discrete 2I shell speed regardless of energySlider");
    assert.equal(allOpenInCayley, true, "Pure Cayley mode must not apply continuum sqrt(s) cutoffs");
  } finally {
    state.simMode = prevMode;
  }
});

test("discrete_fundamental_physics.js is strictly free of continuum SR code and runs standalone without optional plugins", () => {
  const src = fs.readFileSync(path.join(VIS_DIR, "discrete_fundamental_physics.js"), "utf8");
  for (const plugin of ["continuum_relativistic", "wavepacket_propagation", "t_channel_exchange"]) {
    assert.ok(!new RegExp(`from\\s+["'][^"']*${plugin}`).test(src), `discrete_fundamental_physics.js must not import ${plugin}`);
  }
  for (const forbidden of [
    "function sliderToEnergyGeV",
    "function computeBeamKinematics",
    "const RESONANCE_WIDTH_GEV",
    "function solveBalancedRestMomenta",
    "function boostFourMomentum",
    "function wpApply2IHamiltonian",
    "function runWavepacketSimulation",
    "function wpComputePaperVChannelWeight",
    "function isNeutralHiggsSpecies",
    "function isForbiddenBySymmetricSchurObstruction",
    "function findExactTChannelExchangePlan"
  ]) {
    assert.ok(!src.includes(forbidden), `discrete_fundamental_physics.js must not define ${forbidden}`);
  }
  const contSrc = fs.readFileSync(path.join(VIS_DIR, "continuum_relativistic.js"), "utf8");
  assert.ok(!contSrc.includes("wpApply2IHamiltonian"), "continuum_relativistic.js must stay strictly separated from wavepacket_propagation.js");

  // Run discrete_fundamental_physics.js in an isolated Node ESM subprocess with ZERO plugins imported
  const coreUrl = pathToFileURL(path.join(VIS_DIR, "discrete_fundamental_physics.js")).href;
  const presUrl = pathToFileURL(path.join(VIS_DIR, "presets.js")).href;
  const outJson = execFileSync(process.execPath, [
    "--input-type=module",
    "-e",
    `
      import { state, isContinuumModeActive, isWavepacketModeActive, isTChannelExchangeActive, runCayleySimulation } from ${JSON.stringify(coreUrl)};
      import { PRESETS } from ${JSON.stringify(presUrl)};
      const sim1 = runCayleySimulation();
      const p = PRESETS.qcd_quark_gluon;
      state.activePreset = "qcd_quark_gluon";
      state.particleCount = p.count;
      state.selectedBranch = p.defaultBranch ? { ...p.defaultBranch } : null;
      for (let i = 0; i < 3; i++) {
        state.slots[i].species = p.slots[i].species;
        state.slots[i].orbitIdx = p.slots[i].orbitIdx;
      }
      const sim2 = runCayleySimulation();
      console.log(JSON.stringify({
        mode: state.simMode,
        continuumLoaded: isContinuumModeActive(),
        wavepacketLoaded: isWavepacketModeActive(),
        tChannelLoaded: isTChannelExchangeActive(),
        sim1Slices: sim1.posetHistory.length,
        sim2Slices: sim2.posetHistory.length,
        sim2Facts: sim2.solved.factorizations.length
      }));
    `
  ], { encoding: "utf8" });

  const standalone = JSON.parse(outJson);
  assert.equal(standalone.mode, "cayley");
  assert.equal(standalone.continuumLoaded, false);
  assert.equal(standalone.wavepacketLoaded, false);
  assert.equal(standalone.tChannelLoaded, false);
  assert.ok(standalone.sim1Slices > 10 && standalone.sim2Slices > 10);
  assert.equal(standalone.sim2Facts, 20);
});

test("Coherent Cartan-diamond walk mode uses exact unitary 2I walk U = S(I x C) with zero Dirac PDE / Voronoi", () => {
  const prevMode = state.simMode;
  try {
    const spP = PARTICLE_DICTIONARY.proton;
    const c1 = spP.orbitG1[0];
    const kern = build2ICoherentKernel(c1, 0.22);

    // 1. Exact walk unitarity U^dagger U = I (||Psi(n)||^2 === 1 to <1e-12 across 10 steps, zero renormalization)
    let stateMap = wpInitCoherent2IPacket(kern, [2.5, 3.5, 5.0], 0.55, 1.0);
    const normOf = (m) => {
      let s = 0;
      for (const nd of m.values()) {
        for (let i = 0; i < nd.amp.length; i++) s += nd.amp[i] * nd.amp[i];
      }
      return s;
    };
    const n0 = normOf(stateMap);
    const ex0 = wpExtractCoherentCloud(kern, stateMap, 5000);
    for (let s = 0; s < 10; s++) stateMap = wpStepUnitary2ICartans(kern, stateMap, false, 0.0, 10.0);
    const n10 = normOf(stateMap);
    const ex10 = wpExtractCoherentCloud(kern, stateMap, 5000);
    const movedDist = Math.hypot(
      ex10.stats.centroid[0] - ex0.stats.centroid[0],
      ex10.stats.centroid[1] - ex0.stats.centroid[1],
      ex10.stats.centroid[2] - ex0.stats.centroid[2]
    );
    const expectedDist = getPureCayleyBeta(c1) * STEP_DT * 10;

    // 2. End-to-end SLAC-MIT DIS coherent walk with branch 14 + moving pi0 secondary decay
    applyPresetToState("qcd_quark_gluon", { factIdx: 14, rayIdx: 0 });
    state.secondaryDecayChannel = "electron_boosted+photon+positron";
    state.posetDecayTime = 2.5;
    state.wpSigma = 1.2;
    state.simMode = "wavepacket";
    const sim = runCayleySimulation();

    const primSlice = sim.posetHistory.find(sl => sl.outgoing.length === 3 && sl.outgoing.every(o => !o.isSecondaryDaughter));
    const secSlice = sim.posetHistory.find(sl => sl.outgoing.some(o => o.isSecondaryDaughter));
    const secDaughters = secSlice ? secSlice.outgoing.filter(o => o.isSecondaryDaughter) : [];

    // 3. Verify lhc_pp_collider branch 2 (p + p -> p + p + h^0 -> gamma gamma) stays crisp & ballistic
    applyPresetToState("lhc_pp_collider", { factIdx: 2, rayIdx: 0 });
    state.secondaryDecayChannel = "photon+photon";
    state.posetDecayTime = 5.0;
    const simLhc = runCayleySimulation();
    const lhcActive0 = sliceHasActiveParticles(simLhc.posetHistory[0]);
    const lhcInProb0 = simLhc.posetHistory[0].incoming.reduce((a, c) => a + c.stats.totalProb, 0);
    const lhcActiveSlices = simLhc.posetHistory.filter(sl => sliceHasActiveParticles(sl)).length;
    const lhcPhotonSlices = simLhc.posetHistory.filter(sl => sl.outgoing.some(o => o.species.id === "photon"));
    const lastPhSlice = lhcPhotonSlices[Math.min(4, lhcPhotonSlices.length - 1)];
    const phPair = lastPhSlice ? lastPhSlice.outgoing.filter(o => o.species.id === "photon") : [];
    const phSep = phPair.length === 2
      ? Math.hypot(
          phPair[0].stats.centroid[0] - phPair[1].stats.centroid[0],
          phPair[0].stats.centroid[1] - phPair[1].stats.centroid[1],
          phPair[0].stats.centroid[2] - phPair[1].stats.centroid[2]
        )
      : 0;

    assert.ok(kern.M >= 12, `Expected >=12 exact 2I Cartan diamonds, got ${kern.M}`);
    assert.ok(Math.abs(n10 - n0) < 1e-12, `Exact 2I walk U = S(I x C) must preserve ||Psi||^2 = 1 to <1e-12, err=${Math.abs(n10 - n0)}`);
    assert.ok(Math.abs(movedDist - expectedDist) < 0.35, `Walk speed must match 2I Cayley speed: moved=${movedDist.toFixed(2)} vs expected=${expectedDist.toFixed(2)}`);
    assert.equal(ex10.stats.rmsWidth > ex0.stats.rmsWidth, true, "Coherent 2I walk must exhibit genuine multi-site dispersion");
    assert.ok(sim.posetHistory.length > 10);
    assert.equal(primSlice ? primSlice.outgoing.length : 0, 3, "Expected 3 primary outgoing states on SLAC-MIT DIS branch 14");
    assert.equal(secDaughters.length, 3, "Expected 3 secondary coherent daughters from pi0 decay");
    assert.equal(lhcActive0, true, "lhc_pp_collider slice 0 must have active finite incoming superpositions");
    assert.ok(Number.isFinite(lhcInProb0) && Math.abs(lhcInProb0 - 2.0) < 1e-3, `Expected 2 incoming unit-norm clouds, got ${lhcInProb0}`);
    assert.ok(lhcActiveSlices >= 20, `Expected >= 20 active slices on lhc_pp_collider, got ${lhcActiveSlices}`);
    assert.ok(phSep > 2.5, `Outgoing Higgs decay photons must separate crisply (>2.5 units), got ${phSep.toFixed(2)}`);
  } finally {
    state.simMode = prevMode;
  }
});

test("Paper V Mode 2 IR semiclassical weights match 3D scalar Yukawa and Z0 chiral branching ratios", () => {
  assert.ok(PAPER_V_IR_METADATA.derivedFromDiscrete.length >= 4);
  assert.ok(PAPER_V_IR_METADATA.continuumApproximations.length >= 2);

  // 1. h^0 -> b bbar, tau+ tau-, c cbar, gamma gamma (Paper V Cor. 2.22, Table 2)
  const h0 = PARTICLE_DICTIONARY.higgs_00;
  const hIn = [{ species: h0, c1: h0.c1, tuple: h0.baseTuple }];
  const wB = 3.0 * computePaperVChannelWeight(
    [{ species: PARTICLE_DICTIONARY.quark_bR, c1: 10 }, { species: PARTICLE_DICTIONARY.antiquark_bR, c1: 10 }],
    h0.restMassGeV, hIn
  ).weight;
  const wTau = computePaperVChannelWeight(
    [{ species: PARTICLE_DICTIONARY.tau, c1: 10 }, { species: PARTICLE_DICTIONARY.tau_plus, c1: 10 }],
    h0.restMassGeV, hIn
  ).weight;
  const wC = 3.0 * computePaperVChannelWeight(
    [{ species: PARTICLE_DICTIONARY.quark_cR, c1: 10 }, { species: PARTICLE_DICTIONARY.antiquark_cR, c1: 10 }],
    h0.restMassGeV, hIn
  ).weight;
  const wGam = computePaperVChannelWeight(
    [{ species: PARTICLE_DICTIONARY.photon, c1: 1 }, { species: PARTICLE_DICTIONARY.photon, c1: 1 }],
    h0.restMassGeV, hIn
  ).weight;
  const sumF = wB + wTau + wC;
  const brB = (100 * wB) / sumF;
  const brTau = (100 * wTau) / sumF;
  const brC = (100 * wC) / sumF;
  assert.ok(brB > 84 && brB < 89, `Expected h0->bb BR in 84-89%, got ${brB.toFixed(2)}%`);
  assert.ok(brTau > 8.5 && brTau < 11.5, `Expected h0->tautau BR in 8.5-11.5%, got ${brTau.toFixed(2)}%`);
  assert.ok(brC > 3.0 && brC < 4.5, `Expected h0->cc BR in 3.0-4.5%, got ${brC.toFixed(2)}%`);
  assert.ok(wGam < 0.01 * wB, "Loop-induced h0->gamma gamma must be strongly suppressed relative to b bbar");

  // 2. Z^0 -> nu nubar vs e+ e- vs d dbar (Paper V Cor. 2.22, Table 4)
  const z0 = PARTICLE_DICTIONARY.z_boson;
  const zIn = [{ species: z0, c1: z0.c1, tuple: z0.baseTuple }];
  const wNu = computePaperVChannelWeight(
    [{ species: PARTICLE_DICTIONARY.nu_e, c1: 10 }, { species: PARTICLE_DICTIONARY.anti_nu_e, c1: 10 }],
    z0.restMassGeV, zIn
  ).weight;
  const wEl = computePaperVChannelWeight(
    [{ species: PARTICLE_DICTIONARY.electron, c1: 10 }, { species: PARTICLE_DICTIONARY.positron, c1: 10 }],
    z0.restMassGeV, zIn
  ).weight;
  const wD = 3.0 * computePaperVChannelWeight(
    [{ species: PARTICLE_DICTIONARY.quark_dR, c1: 10 }, { species: PARTICLE_DICTIONARY.antiquark_dR, c1: 10 }],
    z0.restMassGeV, zIn
  ).weight;
  const nuOverE = wNu / wEl;
  assert.ok(wD > wNu && wNu > wEl, `Expected Z0 rates d dbar (${wD}) > nu nubar (${wNu}) > e+e- (${wEl})`);
  assert.ok(nuOverE > 1.85 && nuOverE < 2.15, `Expected Z0 nu/e ratio ~1.99, got ${nuOverE.toFixed(3)}`);
});

test("Paper V Mode 3 QCA enforces 2I 12_a 5-design isotropy, Higgs v=0 vs v!=0 mass gap, and unitary Thm. 2.16 flux string", () => {
  // Strict plugin isolation: wavepacket_propagation.js must never import continuum_relativistic.js
  const wpSrc = fs.readFileSync(path.join(VIS_DIR, "wavepacket_propagation.js"), "utf8");
  assert.ok(!/from\s+["'][^"']*continuum_relativistic/.test(wpSrc), "wavepacket_propagation.js must not import continuum_relativistic.js");

  // 1. Paper V Prop. 3.4: 2I 12_a spherical 5-design dispersion isotropy
  const iso = compute2I12aDispersionIsotropy(0.20);
  assert.equal(iso.shellSize, 12, "2I 12_a conjugacy class must contain 12 icosahedral vectors");
  assert.ok(iso.improvementRatio > 3000, `Expected >3000x isotropy gain on 2I 12_a at |k|=0.20, got ${iso.improvementRatio.toFixed(1)}x`);

  // 2. Paper V Thm. 2.19 & Prop. 2.21: symmetric phase (v=0) vs broken phase (v!=0) on top quark
  const top = PARTICLE_DICTIONARY.quark_tR;
  const c1T = top.orbitG1[0];
  const thetaSym = computeYukawaCoinAngle(top, false);
  const thetaBrk = computeYukawaCoinAngle(top, true);
  assert.equal(thetaSym, 0.0, "Symmetric Higgs phase (v=0) must have zero Yukawa angle");
  assert.ok(Math.abs(thetaBrk - Math.PI / 4) < 1e-6, `Top quark y_t = 1 must yield theta_t = pi/4, got ${thetaBrk}`);

  const rawNorm = (m) => {
    let s = 0;
    for (const nd of m.values()) for (let i = 0; i < nd.amp.length; i++) s += nd.amp[i] * nd.amp[i];
    return s;
  };
  const kSym = build2ICoherentKernel(c1T, 0.18, { species: top, higgsBroken: false });
  const kBrk = build2ICoherentKernel(c1T, 0.18, { species: top, higgsBroken: true });
  let mSym = wpInitCoherent2IPacket(kSym, [5, 5, 5], 0.4, 1.0, "L");
  let mBrk = wpInitCoherent2IPacket(kBrk, [5, 5, 5], 0.4, 1.0, "L");
  const c0Sym = wpExtractCoherentCloud(kSym, mSym, 5000).stats.centroid;
  const c0Brk = wpExtractCoherentCloud(kBrk, mBrk, 5000).stats.centroid;
  for (let s = 0; s < 8; s++) {
    mSym = wpStepUnitary2ICartans(kSym, mSym, false, 0.0, 10.0);
    mBrk = wpStepUnitary2ICartans(kBrk, mBrk, false, 0.0, 10.0);
  }
  assert.ok(Math.abs(rawNorm(mSym) - 1.0) < 1e-12, "Symmetric-phase walk must preserve norm to <1e-12");
  assert.ok(Math.abs(rawNorm(mBrk) - 1.0) < 1e-12, "Broken-phase chiral Yukawa walk must preserve norm to <1e-12");
  const stSym = wpExtractCoherentCloud(kSym, mSym, 5000).stats;
  const stBrk = wpExtractCoherentCloud(kBrk, mBrk, 5000).stats;
  const dSym = Math.hypot(stSym.centroid[0] - c0Sym[0], stSym.centroid[1] - c0Sym[1], stSym.centroid[2] - c0Sym[2]);
  const dBrk = Math.hypot(stBrk.centroid[0] - c0Brk[0], stBrk.centroid[1] - c0Brk[1], stBrk.centroid[2] - c0Brk[2]);
  assert.ok(Math.abs(stSym.chiralAsym - 1.0) < 1e-12, "v=0 must preserve 100% left chirality (Thm. 2.19)");
  assert.ok(stBrk.chiralAsym < 0.85, `v!=0 must induce chiral L<->R Zitterbewegung, got chiralAsym=${stBrk.chiralAsym}`);
  assert.ok(dBrk < 0.5 * dSym, `Broken Higgs mass gap must slow top quark (dBrk=${dBrk.toFixed(3)} vs dSym=${dSym.toFixed(3)})`);

  // 3. Paper V Thm. 2.16: Strictly unitary Gauss-law electric-flux string phase confines colored quark
  const q = PARTICLE_DICTIONARY.quark_uR;
  const kQ = build2ICoherentKernel(q.orbitG1[0], 0.18, { species: q, higgsBroken: true, colorConfined: true });
  let mFree = wpInitCoherent2IPacket(kQ, [5, 5, 5], 0.45, 1.0, "L");
  let mFlux = wpInitCoherent2IPacket(kQ, [5, 5, 5], 0.45, 1.0, "L");
  let maxFree = 0, maxFlux = 0;
  for (let s = 0; s < 14; s++) {
    mFree = wpStepUnitary2ICartans(kQ, mFree, false, 0.0, 10.0);
    mFlux = wpStepUnitary2ICartans(kQ, mFlux, false, 0.0, 10.0);
    wpApplyColorFluxStringPhase(mFlux, [5, 5, 5], kQ.h, 0.72);
    const cf = wpExtractCoherentCloud(kQ, mFree, 5000).stats.centroid;
    const cx = wpExtractCoherentCloud(kQ, mFlux, 5000).stats.centroid;
    maxFree = Math.max(maxFree, Math.hypot(cf[0] - 5, cf[1] - 5, cf[2] - 5));
    maxFlux = Math.max(maxFlux, Math.hypot(cx[0] - 5, cx[1] - 5, cx[2] - 5));
  }
  assert.ok(Math.abs(rawNorm(mFlux) - 1.0) < 1e-12, "Thm. 2.16 flux-string phase U_E must preserve norm to <1e-12");
  assert.ok(maxFlux < 0.6 * maxFree, `Flux string must confine colored quark excursion (maxFlux=${maxFlux.toFixed(3)} vs maxFree=${maxFree.toFixed(3)})`);

  // 4. Regression: multi-grid Shell-0 -> Shell-2 Higgs decay (h^0 -> d dbar) never inflates norm (>1.0)
  //    and Thm. 2.16 flux string confines d-dbar while neutral protons escape freely
  const prevMode = state.simMode;
  const prevFlux = state.wpColorFlux;
  const prevHiggs = state.wpHiggsBroken;
  const prevSec = state.secondaryDecayChannel;
  const prevDec = state.posetDecayTime;
  try {
    applyPresetToState("lhc_pp_collider", { factIdx: 2, rayIdx: 0 });
    state.simMode = "wavepacket";
    state.wpHiggsBroken = true;
    state.posetDecayTime = 2.5;
    state.secondaryDecayChannel = "antiquark_dG_boosted+quark_dG_boosted";

    state.wpColorFlux = false;
    const simFree = runCayleySimulation();
    state.wpColorFlux = true;
    const simConf = runCayleySimulation();

    for (const sim of [simFree, simConf]) {
      for (const sl of sim.posetHistory) {
        for (const oc of sl.outgoing) {
          assert.ok(oc.stats.totalProb <= 1.001, `Norm blow-up detected on ${oc.species.id}: p=${oc.stats.totalProb}`);
        }
      }
    }
    const slFree30 = simFree.posetHistory[30];
    const slConf30 = simConf.posetHistory[30];
    const pairDist = (sl, ids) => {
      const a = sl.outgoing.find(o => o.species.id === ids[0]);
      const b = sl.outgoing.find(o => o.species.id === ids[1]);
      if (!a || !b) return 0;
      return Math.hypot(
        a.stats.centroid[0] - b.stats.centroid[0],
        a.stats.centroid[1] - b.stats.centroid[1],
        a.stats.centroid[2] - b.stats.centroid[2]
      );
    };
    const sepFree = pairDist(slFree30, ["quark_dG_boosted", "antiquark_dG_boosted"]);
    const sepConf = pairDist(slConf30, ["quark_dG_boosted", "antiquark_dG_boosted"]);
    const protsConf = slConf30.outgoing.filter(o => o.species.id === "proton");
    const protSepConf = protsConf.length === 2
      ? Math.hypot(
          protsConf[0].stats.centroid[0] - protsConf[1].stats.centroid[0],
          protsConf[0].stats.centroid[1] - protsConf[1].stats.centroid[1],
          protsConf[0].stats.centroid[2] - protsConf[1].stats.centroid[2]
        )
      : 0;
    assert.ok(sepFree > 6.0, `Unconfined d-dbar must separate freely (>6.0), got ${sepFree.toFixed(2)}`);
    assert.ok(sepConf < 2.5, `Flux-string confined d-dbar must stay bound (<2.5), got ${sepConf.toFixed(2)}`);
    assert.ok(protSepConf > 4.5, `Color-neutral protons must escape freely (>4.5), got ${protSepConf.toFixed(2)}`);

    // 5. Paper V Prop. 2.17 (Schur Obstruction, isolated in wavepacket_propagation.js):
    //    symmetric phase (v=0) forbids e_L^- + e_R^+ <-> h^0 in Mode 3 while keeping pure
    //    Cayley-graph solveCayleyVertexFactorizations untouched; broken phase (v!=0) allows
    //    s-channel e^- + e^+ -> h^0 with exact Yukawa suppression y_e^2 << alpha_em
    const eSp = PARTICLE_DICTIONARY.electron;
    const pSp = PARTICLE_DICTIONARY.positron;
    const hSp = PARTICLE_DICTIONARY.higgs_00;
    const gSp = PARTICLE_DICTIONARY.photon;
    const epIn = [
      { species: eSp, c1: eSp.orbitG1[0], tuple: [eSp.orbitG1[0], eSp.c2, eSp.c3, eSp.c4] },
      { species: pSp, c1: pSp.orbitG1[0], tuple: [pSp.orbitG1[0], pSp.c2, pSp.c3, pSp.c4] }
    ];
    applyPresetToState("annihilation", null);
    state.simMode = "wavepacket";
    state.wpHiggsBroken = true;
    const simEpBrk = runCayleySimulation();
    const hasH0Brk = simEpBrk.solved.factorizations.some(f => f.rays[0].length === 1 && f.rays[0][0].species.id === "higgs_00");
    assert.equal(hasH0Brk, true, "Broken phase (v!=0) must allow s-channel e^- + e^+ -> h^0");

    const wH0Mode2 = computePaperVChannelWeight([{ species: hSp, c1: 0 }], hSp.restMassGeV, epIn).weight;
    const wGGMode2 = computePaperVChannelWeight([{ species: gSp, c1: 1 }, { species: gSp, c1: 1 }], hSp.restMassGeV, epIn).weight;
    const wH0Mode3 = wpComputePaperVChannelWeight([{ species: hSp, c1: 0 }], epIn, true);
    const wGGMode3 = wpComputePaperVChannelWeight([{ species: gSp, c1: 1 }, { species: gSp, c1: 1 }], epIn, true);
    assert.ok(wH0Mode2 / wGGMode2 < 1e-8, `Mode 2 e^-e^+->h^0 must be Yukawa-suppressed (<1e-8), got ${wH0Mode2 / wGGMode2}`);
    assert.ok(wH0Mode3 / wGGMode3 < 1e-8, `Mode 3 e^-e^+->h^0 must be Yukawa-suppressed (<1e-8), got ${wH0Mode3 / wGGMode3}`);

    state.wpHiggsBroken = false;
    const simEpSym = runCayleySimulation();
    const hasH0Sym = simEpSym.solved.factorizations.some(f => f.rays[0].length === 1 && f.rays[0][0].species.id === "higgs_00");
    const hasGGSym = simEpSym.solved.factorizations.some(f => f.rays[0].length === 2 && f.rays[0].every(r => r.species.id === "photon"));
    assert.equal(hasH0Sym, false, "Symmetric phase (v=0) in Mode 3 must forbid bare e_L^- + e_R^+ -> h^0 (Paper V Prop. 2.17)");
    assert.equal(hasGGSym, true, "Symmetric phase (v=0) in Mode 3 must keep gauge e_L^- + e_R^+ -> gamma + gamma open");
    assert.equal(wpIsForbiddenBySymmetricSchurObstruction([hSp], [eSp, pSp], false), true, "Symmetric phase (v=0) must forbid bare h^0 -> e_L^- + e_R^+");
    assert.equal(wpIsForbiddenBySymmetricSchurObstruction([hSp], [gSp, gSp], false), false, "Symmetric phase (v=0) must keep h^0 -> gamma + gamma open");
    // Pure Cayley-graph core solver remains strictly unaffected by Mode 3 toggles
    const pureCoreSol = solveCayleyVertexFactorizations(epIn);
    assert.equal(pureCoreSol.factorizations.some(f => f.rays[0].length === 1 && f.rays[0][0].species.id === "higgs_00"), true, "Pure Cayley-graph solver must stay purely algebraic");

    // 6. Optional Mode 2 + 3 bridge (wpUseIRKinematics): strictly unitary rotated 2I chiral walk
    //    with sqrt(s) threshold blocking and Lorentz-boosted secondary decay separation
    const kIR = build2IIRKernel(id_r, 0.18, [0.6, 0.8, 0.0], 0.75, { higgsBroken: true });
    let mapIR = wpInitCoherent2IPacket(kIR, [5, 5, 5], 0.45, 1.0, "dirac_pos");
    for (let s = 0; s < 8; s++) mapIR = wpStepUnitary2ICartans(kIR, mapIR, false, 0.0, 10.0);
    assert.ok(Math.abs(rawNorm(mapIR) - 1.0) < 1e-12, "Rotated IR 2I chiral kernel must preserve norm to <1e-12");

    const prevUseIR = state.wpUseIRKinematics;
    try {
      applyPresetToState("annihilation", { factIdx: 0, rayIdx: 0 });
      state.slots[0].energySlider = 34;
      state.slots[1].energySlider = 34;
      state.simMode = "wavepacket";
      state.wpHiggsBroken = true;
      state.wpUseIRKinematics = true;
      const simSubH0 = runCayleySimulation();
      assert.equal(simSubH0.posetHistory[0].selectedBranchBlockInfo?.reason, "sub_threshold", "Mode 3 + IR must block e+e- -> h0 at sqrt(s)=0.23 GeV");
      assert.equal(simSubH0.posetHistory[20].outgoing.length, 0, "Sub-threshold Mode 3 + IR channel must not emit outgoing h0");

      applyPresetToState("qcd_quark_gluon", { factIdx: 2, rayIdx: 0 });
      state.slots[0].energySlider = 65;
      state.slots[1].energySlider = 0;
      state.posetDecayTime = 5.0;
      state.secondaryDecayChannel = "all";
      const simDisIR = runCayleySimulation();
      const sl28 = simDisIR.posetHistory[28];
      const pIR = sl28.outgoing.find(o => o.species.id === "proton");
      const nuBarIR = sl28.outgoing.find(o => o.species.id === "anti_nu_e");
      assert.ok(pIR && nuBarIR, "Mode 3 + IR DIS branch 2 must produce proton and anti_nu_e from neutron decay");
      const sepPNu = Math.hypot(
        pIR.stats.centroid[0] - nuBarIR.stats.centroid[0],
        pIR.stats.centroid[1] - nuBarIR.stats.centroid[1],
        pIR.stats.centroid[2] - nuBarIR.stats.centroid[2]
      );
      assert.ok(sepPNu > 2.0, `Mode 3 + IR anti_nu_e (v=c) must separate cleanly from proton (>2.0), got ${sepPNu.toFixed(2)}`);
    } finally {
      state.wpUseIRKinematics = prevUseIR;
    }
  } finally {
    state.simMode = prevMode;
    state.wpColorFlux = prevFlux;
    state.wpHiggsBroken = prevHiggs;
    state.secondaryDecayChannel = prevSec;
    state.posetDecayTime = prevDec;
  }
});

test("Optional scripted two-vertex t-channel exchange plugin is OFF by default and obeys Axiom 1.3 when switched ON", () => {
  const prevMode = state.simMode;
  const prevTChan = state.enableTChannelExchange;
  try {
    const checkPreset = (key) => {
      applyPresetToState(key, null);
      state.simMode = "cayley";
      state.enableTChannelExchange = false;
      const simOff = runCayleySimulation();

      state.enableTChannelExchange = true;
      const simOn = runCayleySimulation();
      const plan = simOn.tChannelPlan;
      const v1Exact = Boolean(plan && eqGStar(mulGStar(plan.h1p, plan.wGam), plan.h1));
      const v2Exact = Boolean(plan && eqGStar(mulGStar(plan.wGam, plan.h2), plan.h2p));
      const totExact = Boolean(plan && eqGStar(mulGStar(plan.h1p, plan.h2p), mulGStar(plan.h1, plan.h2)));
      const vertCount = simOn.posetHistory.reduce((s, sl) => s + sl.overlapVertices.length, 0);
      return { offPlan: simOff.tChannelPlan, onMode: plan ? plan.mode : null, v1Exact, v2Exact, totExact, vertCount };
    };

    const moller = checkPreset("t_channel_moller");
    const pp = checkPreset("comoving_pp_exchange");

    assert.equal(moller.offPlan, null, "t_channel_moller must not run scripted exchange when switched OFF");
    assert.equal(moller.onMode, "single_photon", "t_channel_moller must run single_photon exchange when switched ON");
    assert.equal(moller.v1Exact && moller.v2Exact && moller.totExact, true, "Møller t-channel vertices must obey exact Axiom 1.3");
    assert.equal(moller.vertCount, 2, "Møller t-channel must produce 2 distinct reaction vertices");

    assert.equal(pp.offPlan, null, "comoving_pp_exchange must not run scripted exchange when switched OFF");
    assert.equal(pp.onMode, "two_step_photon", "comoving_pp_exchange must run two_step_photon exchange when switched ON");
    assert.equal(pp.v1Exact && pp.v2Exact && pp.totExact, true, "Co-moving p+p t-channel vertices must obey exact Axiom 1.3");
    assert.equal(pp.vertCount, 2, "Co-moving p+p t-channel must produce 2 distinct reaction vertices");
  } finally {
    state.simMode = prevMode;
    state.enableTChannelExchange = prevTChan;
  }
});

// ---------------------------------------------------------------------------
// 6. HTML/UI consistency
// ---------------------------------------------------------------------------
test("Web Worker (sim_worker.js) applies snapshot and returns structuredClone-safe results across all 3 modes", async () => {
  const workerPath = path.join(VIS_DIR, "sim_worker.js");
  assert.doesNotThrow(() => execFileSync(process.execPath, ["--check", workerPath], { stdio: "pipe" }));
  const { applyWorkerSnapshot } = await import("./sim_worker.js");
  const prevMode = state.simMode;
  const prevBranch = state.selectedBranch;
  try {
    for (const mode of ["cayley", "continuum", "wavepacket"]) {
      applyWorkerSnapshot({
        arenaL: 10,
        timeHorizonFactor: 3,
        customProfiles: [],
        activePreset: "annihilation",
        particleCount: 2,
        slots: [
          { species: "electron", orbitIdx: 0, energySlider: 34 },
          { species: "positron", orbitIdx: 0, energySlider: 34 },
          { species: "photon", orbitIdx: 0, energySlider: 34 }
        ],
        selectedBranch: { factIdx: 1, rayIdx: 0 },
        simMode: mode,
        wpSigma: 1.4,
        wpHiggsBroken: true,
        wpColorFlux: false,
        wpUseIRKinematics: false,
        enableTChannelExchange: false,
        voxelBinning: true,
        posetDecayTime: 5.0,
        secondaryDecayChannel: ""
      });
      const sim = runCayleySimulation();
      const cloned = structuredClone(sim);
      assert.ok(cloned.posetHistory.length > 10, `Worker result for ${mode} must be structuredClone-safe`);
      assert.equal(cloned.incomingStates.length, 2);
    }
  } finally {
    state.simMode = prevMode;
    state.selectedBranch = prevBranch;
  }
});

test("visualizer/index.html inline module script compiles cleanly and SM tiles match PARTICLE_DICTIONARY", () => {
  const html = fs.readFileSync(path.join(VIS_DIR, "index.html"), "utf8");
  const scripts = [...html.matchAll(/<script\s+type="module">([\s\S]*?)<\/script>/g)];
  assert.ok(scripts.length >= 1, "Expected at least one inline <script type=\"module\"> block");
  scripts.forEach((m, idx) => {
    const tmpFile = path.join(os.tmpdir(), `gstar-index-module-${process.pid}-${idx}.mjs`);
    fs.writeFileSync(tmpFile, m[1], "utf8");
    try {
      assert.doesNotThrow(() => execFileSync(process.execPath, ["--check", tmpFile], { stdio: "pipe" }));
    } finally {
      fs.unlinkSync(tmpFile);
    }
  });

  const start = html.indexOf("function quarkTileGroups");
  const end = html.indexOf("function fmtPlainMass");
  assert.ok(start > 0 && end > start, "Could not locate SM_MAIN_TILES / SM_HADRON_TILES block");
  const tilesBlock = html.slice(start, end);
  const tileIds = vm.runInNewContext(
    `${tilesBlock}\n[...SM_MAIN_TILES, ...SM_HADRON_TILES].flatMap(t => (t.groups ? t.groups.flatMap(g => g.variants) : t.variants).map(v => v[0]))`
  );
  const dictIds = Object.keys(PARTICLE_DICTIONARY);

  assert.equal(tileIds.length, dictIds.length, "Every cataloged species should appear once in SM tiles");
  assert.equal(new Set(tileIds).size, dictIds.length, "SM tiles should have no duplicate species IDs");
  for (const id of tileIds) {
    assert.ok(dictIds.includes(id), `SM tile references unknown species ID: ${id}`);
  }
});
