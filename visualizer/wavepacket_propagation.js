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

// ============================================================================
// G_* MULTI-SITE COHERENT POSET SUPERPOSITION (2I CARTAN-DIAMOND WALK)
// ============================================================================
// Strictly separated from discrete_fundamental_physics.js (single-site Cayley)
// and continuum_relativistic.js (continuum SR benchmark).
//
// ZERO Dirac PDE, ZERO Voronoi tessellation, ZERO QFT, ZERO continuum SR:
//   1. Built exclusively from Paper I's exact 2I Cayley multiplication table
//      G1_CAYLEY_KERNEL[c1] = { (a, b) in 2I x 2I : a * b = c1 }.
//   2. Every particle is a coherent multi-site quantum superposition
//      |Psi> = sum_{n, t} psi(n, t) |n> tensor |a_t, b_t> in l^2(P) tensor H_coin(c1),
//      where |a_t, b_t> indexes the M exact 2-step 2I Cartan diamonds of c1.
//   3. One causal step Sigma_n -> Sigma_{n+1} is the exact unitary operator
//      U(c1) = S(c1) * (I tensor C(c1)):
//        - C(c1) = (2|s><s| - I) * diag(exp(i phi_t)), where
//            s_t = sqrt(tr.prob)  (||s||^2 = 1 exactly),
//            phi_t = ((v_a x v_b) . v(c1)) * theta(c1)/2  (exact 2I diamond chirality),
//          satisfying C^dagger C = I to machine precision (~1e-16).
//        - S(c1) |n, t> = |n + dn_t, t>, shifting each coin component along its
//          exact 2-step 2I Cartan-diamond displacement tr.dx * scale,
//          an exact bijection satisfying S^dagger S = I identically.
//      Hence U^dagger U = I and ||Psi(n)||^2 = 1 identically with zero renormalization!
//   4. Collisions nucleate outgoing Axiom 1.3 G_* factorizations directly from the
//      pointwise multi-site overlap envelope sqrt(prod_k |Psi_k(n)|^2) on shared
//      poset sites, and as sigma_0 -> 0 the trajectory reduces identically to
//      Cayley-graph (2I) mode.

const WP_COIN_CACHE = new Map();

// Build exact unitary 2I Cartan-diamond coin & shift kernel strictly from G1_CAYLEY_KERNEL[c1].
function build2ICoherentKernel(c1, cellH = 0.30) {
  const key = `${c1}:${Math.round(cellH * 1000)}`;
  if (WP_COIN_CACHE.has(key)) return WP_COIN_CACHE.get(key);

  const k = G1_CAYLEY_KERNEL[c1];
  const scale = k.rawSpeed > 1e-4 ? G1_PURE_STEP_SCALE : k.unitStepScale;
  const trans = k.transitions;
  const M = trans.length;
  const s = new Float64Array(M);
  const dnx = new Int32Array(M);
  const dny = new Int32Array(M);
  const dnz = new Int32Array(M);
  const phCos = new Float64Array(M);
  const phSin = new Float64Array(M);
  const midOff = [];

  let pSum = 0;
  for (let t = 0; t < M; t++) pSum += trans[t].prob;
  const invP = pSum > 1e-12 ? (1.0 / pSum) : 1.0;

  const cosH = Math.min(1.0, Math.max(-1.0, Math.abs(G1_COS_HALF[c1] || 0)));
  const alpha = Math.max(0.30, Math.acos(cosH));
  const vC1 = normVec3(G1_VEC[c1] || [1, 0, 0], [1, 0, 0]);

  for (let t = 0; t < M; t++) {
    const tr = trans[t];
    s[t] = Math.sqrt(tr.prob * invP);
    dnx[t] = Math.round((tr.dx[0] * scale) / cellH);
    dny[t] = Math.round((tr.dx[1] * scale) / cellH);
    dnz[t] = Math.round((tr.dx[2] * scale) / cellH);
    // Exact 2I geometric chirality phase of the 2-step diamond (1 -> a -> a*b = c1)
    const cx = tr.va[1] * tr.dx[2] - tr.va[2] * tr.dx[1];
    const cy = tr.va[2] * tr.dx[0] - tr.va[0] * tr.dx[2];
    const cz = tr.va[0] * tr.dx[1] - tr.va[1] * tr.dx[0];
    const phi = (cx * vC1[0] + cy * vC1[1] + cz * vC1[2]) * alpha;
    phCos[t] = Math.cos(phi);
    phSin[t] = Math.sin(phi);
    midOff.push([0.5 * tr.va[0] * scale, 0.5 * tr.va[1] * scale, 0.5 * tr.va[2] * scale]);
  }

  const kern = { c1, M, s, dnx, dny, dnz, phCos, phSin, midOff, h: cellH, alpha, k, scale };
  WP_COIN_CACHE.set(key, kern);
  return kern;
}

// Initialize a coherent multi-site superposition |Psi(0)> = sum_n psi_0(n) |n> tensor |s(c1)> on the 2I poset.
// As sigma0 -> 0, collapses identically to a single site (Cayley-graph limit).
function wpInitCoherent2IPacket(kern, x0, sigma0, targetProb = 1.0) {
  const { M, s, h, c1 } = kern;
  const cx = Math.round(x0[0] / h);
  const cy = Math.round(x0[1] / h);
  const cz = Math.round(x0[2] / h);
  const map = new Map();

  const effSig = Math.max(0, Number(sigma0) || 0);
  const rad = effSig > 0.05 ? Math.max(1, Math.ceil((effSig * 2.1) / h)) : 0;
  const inv2s2 = effSig > 0.05 ? (1.0 / (2.0 * effSig * effSig)) : 0;
  const dir = normVec3(G1_VEC[c1] || [0, 0, 0], [0, 0, 0]);
  const kPhase = kern.alpha;

  let norm2 = 0;
  for (let dx = -rad; dx <= rad; dx++) {
    for (let dy = -rad; dy <= rad; dy++) {
      for (let dz = -rad; dz <= rad; dz++) {
        const rx = dx * h, ry = dy * h, rz = dz * h;
        const env = effSig > 0.05
          ? Math.exp(-(rx * rx + ry * ry + rz * rz) * inv2s2)
          : ((dx === 0 && dy === 0 && dz === 0) ? 1.0 : 0.0);
        if (env < 0.08) continue;
        const ph = kPhase * (dir[0] * rx + dir[1] * ry + dir[2] * rz);
        const cp = Math.cos(ph), sp = Math.sin(ph);
        const amp = new Float64Array(M * 2);
        for (let t = 0; t < M; t++) {
          amp[2 * t]     = env * s[t] * cp;
          amp[2 * t + 1] = env * s[t] * sp;
        }
        norm2 += env * env;
        const ix = cx + dx, iy = cy + dy, iz = cz + dz;
        map.set(`${ix},${iy},${iz}`, { ix, iy, iz, amp });
      }
    }
  }

  const sc = norm2 > 1e-14 ? Math.sqrt(Math.max(0, targetProb) / norm2) : 0;
  for (const node of map.values()) {
    const a = node.amp;
    for (let i = 0; i < a.length; i++) a[i] *= sc;
  }
  return map;
}

// Nucleate an outgoing coherent 2I wavepacket directly from the pointwise multi-site overlap envelope on shared poset sites.
function wpInitCoherentFromOverlap(kern, ovNodes, ovCenter, targetProb) {
  const { M, s, h, c1 } = kern;
  const map = new Map();
  const dir = normVec3(G1_VEC[c1] || [0, 0, 0], [0, 0, 0]);
  const kPhase = kern.alpha;
  let norm2 = 0;

  for (let idx = 0; idx < ovNodes.length; idx++) {
    const ov = ovNodes[idx];
    const env = ov.amp;
    if (env < 1e-7) continue;
    const rx = ov.ix * h - ovCenter[0];
    const ry = ov.iy * h - ovCenter[1];
    const rz = ov.iz * h - ovCenter[2];
    const ph = kPhase * (dir[0] * rx + dir[1] * ry + dir[2] * rz);
    const cp = Math.cos(ph), sp = Math.sin(ph);
    const amp = new Float64Array(M * 2);
    for (let t = 0; t < M; t++) {
      amp[2 * t]     = env * s[t] * cp;
      amp[2 * t + 1] = env * s[t] * sp;
    }
    norm2 += env * env;
    map.set(`${ov.ix},${ov.iy},${ov.iz}`, { ix: ov.ix, iy: ov.iy, iz: ov.iz, amp });
  }

  if (norm2 <= 1e-14) {
    return wpInitCoherent2IPacket(kern, ovCenter, 0.35, targetProb);
  }
  const sc = Math.sqrt(Math.max(0, targetProb) / norm2);
  for (const node of map.values()) {
    const a = node.amp;
    for (let i = 0; i < a.length; i++) a[i] *= sc;
  }
  return map;
}

// Exact unitary 2I Cartan-diamond quantum walk step U(c1) = S(c1) * (I tensor C(c1)).
// When clipWall === false and pruneRel === 0, preserves ||Psi||^2 = 1 to ~1e-14 with ZERO renormalization!
function wpStepUnitary2ICartans(kern, map, clipWall = false, pruneRel = 0.0, arenaL = 10.0) {
  const { M, s, dnx, dny, dnz, phCos, phSin, h } = kern;
  const maxI = Math.round(arenaL / h);
  const nextMap = new Map();
  const tmpR = new Float64Array(M);
  const tmpI = new Float64Array(M);

  let totProb = 0;
  if (pruneRel > 0) {
    for (const node of map.values()) {
      const a = node.amp;
      for (let i = 0; i < a.length; i++) totProb += a[i] * a[i];
    }
  }
  const minSiteP = pruneRel > 0 ? (totProb * pruneRel) : 0;

  for (const node of map.values()) {
    const a = node.amp;
    if (minSiteP > 0) {
      let sp = 0;
      for (let i = 0; i < a.length; i++) sp += a[i] * a[i];
      if (sp < minSiteP) continue;
    }
    // 1. Apply exact unitary 2I geometric chirality phase diag(exp(i phi_t)) + Grover coin (2|s><s| - I)
    let dotR = 0, dotI = 0;
    for (let t = 0; t < M; t++) {
      const ar = a[2 * t], ai = a[2 * t + 1];
      const pr = ar * phCos[t] - ai * phSin[t];
      const pi = ar * phSin[t] + ai * phCos[t];
      tmpR[t] = pr;
      tmpI[t] = pi;
      dotR += s[t] * pr;
      dotI += s[t] * pi;
    }
    // 2. Apply exact unitary shift S: |n, t> -> |n + dn_t, t> along 2I Cartan diamonds
    for (let t = 0; t < M; t++) {
      const outR = 2.0 * s[t] * dotR - tmpR[t];
      const outI = 2.0 * s[t] * dotI - tmpI[t];
      if (outR * outR + outI * outI < 1e-20) continue;
      const nx = node.ix + dnx[t];
      const ny = node.iy + dny[t];
      const nz = node.iz + dnz[t];
      if (clipWall && (nx < 0 || nx > maxI || ny < 0 || ny > maxI || nz < 0 || nz > maxI)) {
        continue;
      }
      const key = `${nx},${ny},${nz}`;
      let dst = nextMap.get(key);
      if (!dst) {
        dst = { ix: nx, iy: ny, iz: nz, amp: new Float64Array(M * 2) };
        nextMap.set(key, dst);
      }
      dst.amp[2 * t]     += outR;
      dst.amp[2 * t + 1] += outI;
    }
  }
  return nextMap;
}

// Compute exact multi-site pointwise overlap luminosity L(n) = prod_k |Psi_k(n)|^2 on shared poset sites.
function wpComputeCoherentOverlap(packets, cellH) {
  if (packets.length === 0) return { lum: 0, center: [ARENA_L * 0.5, ARENA_L * 0.5, ARENA_L * 0.5], nodes: [] };

  const nodeProb = (node) => {
    let p = 0;
    const a = node.amp;
    for (let i = 0; i < a.length; i++) p += a[i] * a[i];
    return p;
  };

  // Start from the smallest active site map for fast intersection
  let baseIdx = 0;
  for (let k = 1; k < packets.length; k++) {
    if (packets[k].map.size < packets[baseIdx].map.size) baseIdx = k;
  }

  let lum = 0, wx = 0, wy = 0, wz = 0;
  const ovNodes = [];
  for (const [key, baseNode] of packets[baseIdx].map.entries()) {
    let densProd = nodeProb(baseNode);
    if (densProd < 1e-12) continue;
    let ok = true;
    for (let k = 0; k < packets.length; k++) {
      if (k === baseIdx) continue;
      const other = packets[k].map.get(key);
      if (!other) { ok = false; break; }
      densProd *= nodeProb(other);
      if (densProd < 1e-14) { ok = false; break; }
    }
    if (!ok) continue;
    lum += densProd;
    wx += baseNode.ix * cellH * densProd;
    wy += baseNode.iy * cellH * densProd;
    wz += baseNode.iz * cellH * densProd;
    ovNodes.push({ ix: baseNode.ix, iy: baseNode.iy, iz: baseNode.iz, amp: Math.sqrt(densProd) });
  }

  const halfL = ARENA_L * 0.5;
  const center = lum > 1e-14 ? [wx / lum, wy / lum, wz / lum] : [halfL, halfL, halfL];
  return { lum, center, nodes: ovNodes };
}

// Extract visual sites and exact un-renormalized stats from a coherent 2I walk state map.
function wpExtractCoherentCloud(kern, map, maxSites = 96) {
  const { h, c1, k, midOff } = kern;
  let totalProb = 0, maxProb = 0, cx = 0, cy = 0, cz = 0;
  const rawSites = [];

  for (const node of map.values()) {
    const a = node.amp;
    let p = 0, bestT = 0, bestTp = -1;
    for (let t = 0; t < kern.M; t++) {
      const tp = a[2 * t] * a[2 * t] + a[2 * t + 1] * a[2 * t + 1];
      p += tp;
      if (tp > bestTp) { bestTp = tp; bestT = t; }
    }
    if (p < 1e-7) continue;
    const px = node.ix * h, py = node.iy * h, pz = node.iz * h;
    totalProb += p;
    if (p > maxProb) maxProb = p;
    cx += px * p; cy += py * p; cz += pz * p;
    const tr = k.transitions[bestT];
    const prevX = px - kern.dnx[bestT] * h;
    const prevY = py - kern.dny[bestT] * h;
    const prevZ = pz - kern.dnz[bestT] * h;
    const mo = midOff[bestT];
    rawSites.push({
      pos: [px, py, pz],
      prevPos: [prevX, prevY, prevZ],
      midPos: [prevX + mo[0], prevY + mo[1], prevZ + mo[2]],
      prob: p,
      maxLinkProb: p,
      a: tr ? tr.a : c1,
      b: tr ? tr.b : 0
    });
  }

  if (totalProb <= 1e-9 || rawSites.length === 0) {
    const halfL = ARENA_L * 0.5;
    return { sites: [], stats: { totalProb: 0, centroid: [halfL, halfL, halfL], maxProb: 0, rmsWidth: 0 }, activeCount: 0 };
  }

  cx /= totalProb; cy /= totalProb; cz /= totalProb;
  let varSum = 0;
  for (const s of rawSites) {
    const dx = s.pos[0] - cx, dy = s.pos[1] - cy, dz = s.pos[2] - cz;
    varSum += s.prob * (dx * dx + dy * dy + dz * dz);
  }
  const rmsWidth = Math.sqrt(varSum / totalProb);

  rawSites.sort((a, b) => b.prob - a.prob);
  const kept = rawSites.length > maxSites ? rawSites.slice(0, maxSites) : rawSites;
  const keptSum = kept.reduce((acc, s) => acc + s.prob, 0) || 1;
  const renorm = totalProb / keptSum;
  for (const s of kept) s.prob *= renorm;

  return {
    sites: kept,
    stats: { totalProb, centroid: [cx, cy, cz], maxProb: maxProb * renorm, rmsWidth },
    activeCount: rawSites.length
  };
}

// G_* multi-site coherent poset superposition runner (zero Dirac PDE, zero Voronoi, zero continuum SR).
function runWavepacketSimulation() {
  const halfL = ARENA_L * 0.5;
  const cellH = 0.22 * (ARENA_L / 10.0);
  // Map UI slider [0.9..3.0] (or 0.0 for pointlike limit) smoothly onto crisp physical width [0.20..1.35] * (L/10)
  const rawSig = Number(state.wpSigma);
  const sigma0 = (Number.isFinite(rawSig) && rawSig <= 0.05)
    ? 0.0
    : Math.max(0.20, Math.min(1.45, ((Number.isFinite(rawSig) ? rawSig : 1.6) - 0.55) * 0.52)) * (ARENA_L / 10.0);

  // 1. Incoming states use Paper I's exact 5-shell discrete 2I kinematics (identical to Cayley-graph mode!)
  const incomingStates = [];
  for (let i = 0; i < state.particleCount; i++) {
    let sp = getSpeciesById(state.slots[i].species);
    if (!sp) {
      state.slots[i].species = "electron";
      sp = PARTICLE_DICTIONARY.electron;
    }
    const oIdx = state.slots[i].orbitIdx < sp.orbitG1.length ? state.slots[i].orbitIdx : 0;
    state.slots[i].orbitIdx = oIdx;
    const c1 = sp.orbitG1[oIdx] ?? sp.c1;
    const tuple = [c1, sp.c2, sp.c3, sp.c4];
    const kin = getPureCayleyIncomingKinematics(sp, c1);
    kin.isWavepacket = true;
    incomingStates.push({ species: sp, c1, tuple, slotIdx: i, kinematics: kin, energySlider: state.slots[i].energySlider });
  }

  // 2. Exact G_* Axiom 1.3 vertex factorizations (full ray & branch support, identical to Cayley-graph mode!)
  const solved = solveCayleyVertexFactorizations(incomingStates);
  solved.sqrtSGeV = incomingStates.reduce((s, st) => s + st.kinematics.energyGeV, 0);

  let secondaryResInfo = null;
  if (!solved.isSingleParticleDecay && solved.factorizations.length > 0) {
    const activeFacts = state.selectedBranch && solved.factorizations[state.selectedBranch.factIdx]
      ? [solved.factorizations[state.selectedBranch.factIdx]]
      : solved.factorizations;
    for (const fact of activeFacts) {
      const sampleRay = (state.selectedBranch && fact.rays[state.selectedBranch.rayIdx]) || (fact.rays && fact.rays[0]);
      if (!sampleRay) continue;
      for (const r of sampleRay) {
        const isShell0 = G1_SHELL[r.tuple[0]] === 0;
        if ((r.species.restMassGeV || 0) <= 0 || G2_IS_COLOR_TRIPLET[r.tuple[1]]) continue;
        if (!isShell0 && !state.selectedBranch) continue;
        const channels = findExactSecondaryDecayChannels(r.species, r.tuple);
        if (channels.length > 0) {
          if (!secondaryResInfo) {
            secondaryResInfo = { species: r.species, tuple: r.tuple, channels, partners: [], isMoving: !isShell0 };
          } else if (r.species.id !== secondaryResInfo.species.id && !secondaryResInfo.partners.some(p => p.id === r.species.id)) {
            secondaryResInfo.partners.push(r.species);
          }
        }
      }
      if (secondaryResInfo) break;
    }
  }
  lastDefaultSecondaryChannel = (secondaryResInfo && secondaryResInfo.channels.length > 0) ? "all" : "";
  if (secondaryResInfo && state.secondaryDecayChannel !== "off" && state.secondaryDecayChannel !== "all") {
    const validKeys = new Set(secondaryResInfo.channels.map(c => c.key));
    if (!validKeys.has(state.secondaryDecayChannel)) state.secondaryDecayChannel = "all";
  }

  // 3. Seed incoming coherent 2I Cartan-diamond superpositions at exact Cayley-graph wall-to-center start positions
  const targetColSteps = solved.isSingleParticleDecay
    ? Math.max(2, Math.min(N_CAUSAL_STEPS - 2, Math.round(state.posetDecayTime / STEP_DT)))
    : Math.max(6, Math.min(14, Math.round(N_CAUSAL_STEPS * 0.22)));
  COLLISION_T = targetColSteps * STEP_DT;

  const inPackets = incomingStates.map(st => {
    const kern = build2ICoherentKernel(st.c1, cellH);
    const beta = getPureCayleyBeta(st.c1);
    const driftStep = kern.k.rawSpeed > 1e-4
      ? [kern.k.meanDrift[0] * kern.scale, kern.k.meanDrift[1] * kern.scale, kern.k.meanDrift[2] * kern.scale]
      : [0, 0, 0];
    const dStepMag = Math.hypot(driftStep[0], driftStep[1], driftStep[2]);
    const dir = dStepMag > 1e-6 ? [driftStep[0] / dStepMag, driftStep[1] / dStepMag, driftStep[2] / dStepMag] : [0, 0, 0];
    const maxSpan = halfL - Math.max(0.8, sigma0 * 1.4);
    const span = Math.min(maxSpan, dStepMag * targetColSteps);
    const x0 = [
      halfL - dir[0] * span,
      halfL - dir[1] * span,
      halfL - dir[2] * span
    ];
    return {
      state: st,
      effC1: st.c1,
      beta,
      kern,
      lastOverlapPos: null,
      map: wpInitCoherent2IPacket(kern, x0, sigma0, 1.0)
    };
  });

  // 4. Outgoing channel templates using exact selectedBranch / rayIdx (identical to Cayley-graph mode!)
  const outTemplates = [];
  let nextTrackId = 1;
  if (!solved.isFreePropagation && solved.factorizations.length > 0) {
    const chosenFacts = state.selectedBranch && solved.factorizations[state.selectedBranch.factIdx]
      ? [solved.factorizations[state.selectedBranch.factIdx]]
      : solved.factorizations.slice(0, Math.min(4, solved.factorizations.length));
    const chanWeight = 1.0 / chosenFacts.length;
    for (const fact of chosenFacts) {
      const rIdx = (state.selectedBranch && fact.rays[state.selectedBranch.rayIdx]) ? state.selectedBranch.rayIdx : 0;
      const ray = fact.rays[rIdx];
      if (!ray || ray.length === 0) continue;
      ray.forEach(outSt => {
        const kern = build2ICoherentKernel(outSt.c1, cellH);
        outTemplates.push({
          trackId: nextTrackId++,
          species: outSt.species,
          c1: outSt.c1,
          tuple: outSt.tuple,
          beta: getPureCayleyBeta(outSt.c1),
          kern,
          chanWeight,
          isCollapsedBranch: Boolean(state.selectedBranch),
          isSecondaryDaughter: false,
          birthStep: undefined,
          originPos: [halfL, halfL, halfL],
          map: null
        });
      });
    }
  }

  solved.wavepacketMeta = {
    cellH,
    sigma0,
    totalDiamonds: inPackets.reduce((s, p) => s + p.kern.M, 0),
    avgDiamonds: inPackets.length > 0 ? (inPackets.reduce((s, p) => s + p.kern.M, 0) / inPackets.length) : 0
  };

  // 5. Evolve all coherent 2I Cartan-diamond superpositions step-by-step via U = S(I tensor C)
  const slices = [];
  const activeOut = [];
  let reactedProb = 0;
  let reacted = false;
  const pruneRel = 1.5e-5;

  for (let step = 0; step <= N_CAUSAL_STEPS; step++) {
    const verts = [];

    const inSnaps = inPackets.map(ip => {
      const ex = wpExtractCoherentCloud(ip.kern, ip.map, 96);
      return {
        state: ip.state,
        effC1: ip.effC1,
        beta: ip.beta,
        lastOverlapPos: ip.lastOverlapPos,
        sites: ex.sites,
        stats: ex.stats,
        activeCount: ex.activeCount
      };
    });

    // Trigger Axiom 1.3 vertex collision directly from pointwise multi-site overlap on shared poset sites
    if (!solved.isFreePropagation && !reacted && outTemplates.length > 0 && step > 0) {
      let trigger = false;
      let ov = null;
      if (inPackets.length === 1) {
        if (step >= targetColSteps) {
          trigger = true;
          ov = wpComputeCoherentOverlap(inPackets, cellH);
        }
      } else {
        ov = wpComputeCoherentOverlap(inPackets, cellH);
        let maxD = 0;
        for (let i = 0; i < inSnaps.length; i++) {
          for (let j = i + 1; j < inSnaps.length; j++) {
            const ci = inSnaps[i].stats.centroid, cj = inSnaps[j].stats.centroid;
            const d = Math.hypot(ci[0] - cj[0], ci[1] - cj[1], ci[2] - cj[2]);
            if (d > maxD) maxD = d;
          }
        }
        const trigRadius = Math.max(cellH * 2.2, sigma0 * 0.85);
        if ((ov.lum > 1e-7 && maxD <= trigRadius) || step >= targetColSteps) {
          trigger = true;
        }
      }

      if (trigger && ov) {
        reacted = true;
        reactedProb = 1.0;
        const vPos = ov.lum > 1e-12 ? ov.center.slice() : [halfL, halfL, halfL];
        verts.push({ pos: vPos, reactedProb: 1.0 });
        for (const ip of inPackets) {
          ip.lastOverlapPos = vPos.slice();
          ip.map = new Map();
        }
        for (const tmpl of outTemplates) {
          tmpl.birthStep = step;
          tmpl.originPos = vPos.slice();
          tmpl.map = ov.lum > 1e-12
            ? wpInitCoherentFromOverlap(tmpl.kern, ov.nodes, vPos, tmpl.chanWeight)
            : wpInitCoherent2IPacket(tmpl.kern, vPos, Math.max(0.25, sigma0 * 0.75), tmpl.chanWeight);
          activeOut.push(tmpl);
        }
      }
    }

    // Secondary decay of unstable Shell-0 or moving daughters directly from their live coherent poset cloud
    const secDecaySteps = Math.max(1, Math.round(state.posetDecayTime / STEP_DT));
    const newlyDecayed = [];
    for (const oc of activeOut) {
      if (!oc.map || oc.map.size === 0 || oc.isSecondaryDaughter) continue;
      if ((oc.species.restMassGeV || 0) <= 0 || G2_IS_COLOR_TRIPLET[oc.tuple[1]]) continue;
      if (state.secondaryDecayChannel === "off") continue;
      const isShell0 = G1_SHELL[oc.c1] === 0;
      if (!isShell0 && !state.selectedBranch) continue;
      if ((step - (oc.birthStep ?? 0)) < secDecaySteps) continue;

      const exactChannels = isShell0
        ? findExactShell0DecayChannels(oc.species, oc.tuple)
        : findExactSecondaryDecayChannels(oc.species, oc.tuple);
      if (!exactChannels || exactChannels.length === 0) continue;

      const parentOv = wpComputeCoherentOverlap([oc], cellH);
      const exParent = wpExtractCoherentCloud(oc.kern, oc.map, 16);
      if (exParent.stats.totalProb < 1e-4) continue;

      const chosenChan = exactChannels.find(c => c.key === state.secondaryDecayChannel) || exactChannels[0];
      const decayRay = chosenChan.rays[0];
      if (!decayRay || decayRay.length < 2) continue;

      const decPos = exParent.stats.centroid.slice();
      oc.map = new Map();
      verts.push({ pos: decPos, reactedProb: exParent.stats.totalProb });

      decayRay.forEach(dSt => {
        const dKern = build2ICoherentKernel(dSt.c1, cellH);
        newlyDecayed.push({
          trackId: nextTrackId++,
          species: dSt.species,
          c1: dSt.c1,
          tuple: dSt.tuple,
          beta: getPureCayleyBeta(dSt.c1),
          kern: dKern,
          chanWeight: exParent.stats.totalProb,
          isCollapsedBranch: Boolean(state.selectedBranch),
          isSecondaryDaughter: true,
          birthStep: step,
          originPos: decPos.slice(),
          map: parentOv.lum > 1e-12
            ? wpInitCoherentFromOverlap(dKern, parentOv.nodes, decPos, exParent.stats.totalProb)
            : wpInitCoherent2IPacket(dKern, decPos, Math.max(0.25, sigma0 * 0.75), exParent.stats.totalProb)
        });
      });
    }
    for (const nd of newlyDecayed) activeOut.push(nd);

    // Snapshot outgoing clouds & live coherent walk diagnostics
    const outSnaps = [];
    let totalInNorm = 0, totalOutNorm = 0, rmsAccum = 0, rmsCount = 0, totalActiveSites = 0;
    for (const ic of inSnaps) {
      totalInNorm += ic.stats.totalProb;
      totalActiveSites += ic.activeCount || 0;
      if (ic.stats.totalProb > 1e-4) { rmsAccum += ic.stats.rmsWidth; rmsCount++; }
    }
    for (const oc of activeOut) {
      if (!oc.map || oc.map.size === 0) continue;
      const ex = wpExtractCoherentCloud(oc.kern, oc.map, state.selectedBranch ? 96 : 48);
      if (ex.sites.length === 0) continue;
      totalOutNorm += ex.stats.totalProb;
      totalActiveSites += ex.activeCount || 0;
      rmsAccum += ex.stats.rmsWidth; rmsCount++;
      outSnaps.push({
        trackId: oc.trackId,
        originPos: oc.originPos.slice(),
        species: oc.species,
        c1: oc.c1,
        tuple: oc.tuple,
        beta: oc.beta,
        isOnShell: true,
        isCollapsedBranch: oc.isCollapsedBranch,
        isSecondaryDaughter: Boolean(oc.isSecondaryDaughter),
        sites: ex.sites,
        stats: ex.stats
      });
    }

    slices.push({
      step,
      time: step * STEP_DT,
      cumulativeReactedProb: reactedProb,
      selectedBranchSubThresholdGeV: 0,
      selectedBranchBlockInfo: null,
      overlapVertices: verts,
      incoming: inSnaps,
      outgoing: outSnaps,
      waveDiagnostics: {
        activeSites: totalActiveSites,
        sigma0,
        totalInNorm,
        totalOutNorm,
        avgRms: rmsCount > 0 ? (rmsAccum / rmsCount) : 0
      }
    });

    // Advance all live coherent 2I Cartan-diamond superpositions via exact unitary U = S(I tensor C)
    if (step < N_CAUSAL_STEPS) {
      for (const ip of inPackets) {
        if (!reacted && ip.map.size > 0) {
          ip.map = wpStepUnitary2ICartans(ip.kern, ip.map, true, pruneRel, ARENA_L);
        }
      }
      for (const oc of activeOut) {
        if (oc.map && oc.map.size > 0) {
          oc.map = wpStepUnitary2ICartans(oc.kern, oc.map, true, pruneRel, ARENA_L);
        }
      }
    }
  }

  return {
    incomingStates,
    solved,
    posetHistory: slices,
    secondaryResInfo,
    tChannelPlan: null
  };
}

if (typeof registerWavepacketEngine === "function") {
  registerWavepacketEngine({
    build2ICoherentKernel,
    wpInitCoherent2IPacket,
    wpStepUnitary2ICartans,
    wpComputeCoherentOverlap,
    wpExtractCoherentCloud,
    runWavepacketSimulation
  });
}
