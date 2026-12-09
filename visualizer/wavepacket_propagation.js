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
  ARENA_L,
  G1,
  G1_CAYLEY_KERNEL,
  G1_COS_HALF,
  G1_PURE_STEP_SCALE,
  G1_SHELL,
  G1_VEC,
  G2_IS_COLOR_TRIPLET,
  GSTAR_DERIVED_SCALES,
  N_CAUSAL_STEPS,
  PARTICLE_DICTIONARY,
  STEP_DT,
  collectSecondaryResInfo,
  findExactSecondaryDecayChannels,
  findExactShell0DecayChannels,
  getContinuumRelativisticEngine,
  getPureCayleyBeta,
  getPureCayleyIncomingKinematics,
  getSpeciesById,
  id_r,
  intertwiner2I,
  matchSecondaryChannelForDaughter,
  normVec3,
  registerWavepacketEngine,
  setCollisionT,
  setLastDefaultSecondaryChannel,
  solveCayleyVertexFactorizations,
  state
} from "./discrete_fundamental_physics.js";

// ============================================================================
// G_* MULTI-SITE COHERENT POSET SUPERPOSITION (PAPER V 2I CARTAN-DIAMOND QCA)
// ============================================================================
// Strictly separated from discrete_fundamental_physics.js (single-site Cayley)
// and continuum_relativistic.js (Paper V IR semiclassical layer).
//
// ZERO Dirac PDE, ZERO Voronoi tessellation, ZERO QFT, ZERO continuum SR:
//   1. Built exclusively from Paper I's 2I Cayley multiplication table
//      G1_CAYLEY_KERNEL[c1] = { (a, b) in 2I x 2I : a * b = c1 } and Paper V's
//      coupled gauge-matter / chiral Higgs-Yukawa QCA theorems.
//   2. Every particle is a coherent multi-site 2-chirality quantum superposition
//      |Psi> = sum_{n, t} [psi_L(n, t)|L> + psi_R(n, t)|R>] tensor |n, a_t, b_t>
//      in l^2(P) tensor C^2_chiral tensor H_coin(c1).
//   3. One causal step Sigma_n -> Sigma_{n+1} is the unitary operator
//      U(c1, theta_f) = U_E * S_chiral(c1) * (I tensor U_Yuk(theta_f)) * (I tensor C_Grover(c1)):
//        - C_Grover(c1) = (2|s><s| - I) * diag(exp(i phi_t)):
//            Parameter-free rational Grover weights s_t = sqrt(tr.prob) (Paper V Prop. 2.8)
//            and 2I geometric chirality phases phi_t = (theta(c1)/2) * ((v_a x dx) . v_hat(c1))
//            with zero arbitrary angle floor.
//        - U_Yuk(theta_f) = [[cos(theta_f), -i sin(theta_f)], [-i sin(theta_f), cos(theta_f)]]:
//            Paper V Theorem 2.18 & Proposition 2.20 chiral Higgs-Yukawa mass coin.
//            In the symmetric phase (v = 0, wpHiggsBroken === false) or for massless species,
//            theta_f = 0 identically (zero L <-> R transfer). In the broken phase (v != 0),
//            sin(theta_f) = min(sin(pi/3), m_f / v_ew) opens a genuine mass gap & Zitterbewegung.
//        - S_chiral(c1): |n, t, L> -> |n + dn_t, t, L>, |n, t, R> -> |n - dn_t, t, R>
//            (bijective unitary shift along 2I Cartan diamonds, S^dagger S = I identically).
//        - Optional U_E (Paper V Theorem 2.15): strictly unitary Gauss-law electric-flux
//            string phase exp(-i alpha_E C_2(3) |x_n - x_partner|) for colored q-qbar pairs
//            (C_2 = 4/3 for color triplets, C_2 = 0 for color singlets).
//      Hence U^dagger U = I and ||Psi(n)||^2 = 1 to ~1e-14 with ZERO renormalization!
//   4. Collisions apply continuous local unitary amplitude transfer U_int across
//      overlapping poset sites weighted by Paper V's t-design & 3D phase-space factors
//      (Thm. 2.3, Thm. 3.1, Cor. 2.21) with multi-step kinematic phase interference.

const WP_COIN_CACHE = new Map();

// Zero-allocation packed integer voxel key (fast 30-bit SMI for -512 <= i < 512; exact double fallback beyond)
function wpVoxelKey(ix, iy, iz) {
  const ax = ix + 512, ay = iy + 512, az = iz + 512;
  if ((ax | ay | az) >= 0 && ax < 1024 && ay < 1024 && az < 1024) {
    return (ax << 20) | (ay << 10) | az;
  }
  return (ix + 8192) * 268435456 + (iy + 8192) * 16384 + (iz + 8192);
}

// Paper V Proposition 2.20 / Theorem 2.18 parameter-free chiral Higgs-Yukawa coin angle:
//   sin(theta_f) = min(sin(pi/3), m_f / v_ew) in the broken phase (v != 0);
//   theta_f = 0 identically in the symmetric phase (v = 0) or for massless species.
// Note: Paper I yields y_t = 1 => m_t / v_ew = 1/sqrt(2) => theta_t = pi/4 exactly!
function computeYukawaCoinAngle(species, higgsBroken = true, colorConfined = false) {
  let theta = 0.0;
  if (higgsBroken && species && (species.restMassGeV || 0) > 0) {
    const vEw = GSTAR_DERIVED_SCALES.v_ew || 245.31;
    const ratio = Math.min(Math.sin(Math.PI / 3.0), species.restMassGeV / vEw);
    theta = Math.asin(Math.max(0.0, ratio));
  }
  if (colorConfined && species && G2_IS_COLOR_TRIPLET[species.c2]) {
    // Non-abelian flux-string chiral mixing floor at the confinement scale (Paper V Thm. 2.15)
    theta = Math.max(theta, 0.36);
  }
  return theta;
}

// Paper V Proposition 3.4: Direct verification of 2I 12_a spherical 5-design dispersion
// isotropy vs. a 3D cubic lattice using the live Todd-Coxeter G1_VEC vectors.
let CACHED_2I_ISOTROPY = null;
function compute2I12aDispersionIsotropy(kMag = 0.20) {
  if (CACHED_2I_ISOTROPY && Math.abs(CACHED_2I_ISOTROPY.kMag - kMag) < 1e-12) {
    return CACHED_2I_ISOTROPY;
  }
  // Extract the 12 exact unit vectors of conjugacy class 12_a (Shell 1, cos(theta/2) = +phi/2 > 0)
  const cls12a = [];
  for (let g = 0; g < G1.order; g++) {
    if (G1_SHELL[g] === 1 && G1_COS_HALF[g] > 0) cls12a.push(g);
  }
  const dirs2I = cls12a.map(g => normVec3(G1_VEC[g], [1, 0, 0]));
  const dirsCubic = [
    [1, 0, 0], [-1, 0, 0],
    [0, 1, 0], [0, -1, 0],
    [0, 0, 1], [0, 0, -1]
  ];

  // Discrete shell Laplacian dispersion omega^2(k) = (2/N) sum_e (1 - cos(k . e))
  // Normalized by isotropic leading term (1/3) k^2
  const evalAniso = (dirs) => {
    const N = dirs.length;
    const probes = [
      [1, 0, 0],
      [1 / Math.SQRT2, 1 / Math.SQRT2, 0],
      [1 / Math.sqrt(3), 1 / Math.sqrt(3), 1 / Math.sqrt(3)],
      dirs[0],
      normVec3([dirs[0][0] + dirs[1][0], dirs[0][1] + dirs[1][1], dirs[0][2] + dirs[1][2]], [0, 1, 0])
    ];
    let minW = Infinity, maxW = -Infinity;
    for (const u of probes) {
      let s = 0;
      for (let i = 0; i < N; i++) {
        const kd = kMag * (u[0] * dirs[i][0] + u[1] * dirs[i][1] + u[2] * dirs[i][2]);
        s += 1.0 - Math.cos(kd);
      }
      const w2 = (2.0 / N) * s;
      if (w2 < minW) minW = w2;
      if (w2 > maxW) maxW = w2;
    }
    const meanW = 0.5 * (minW + maxW);
    return meanW > 1e-18 ? (maxW - minW) / meanW : 0;
  };

  const aniso2I = evalAniso(dirs2I);
  const anisoCubic = evalAniso(dirsCubic);
  const improvementRatio = aniso2I > 1e-18 ? (anisoCubic / aniso2I) : Infinity;
  const res = {
    kMag,
    shellSize: dirs2I.length,
    aniso2I,
    anisoCubic,
    improvementRatio
  };
  CACHED_2I_ISOTROPY = res;
  return res;
}

// Build unitary 2I Cartan-diamond + chiral Higgs-Yukawa kernel strictly from G1_CAYLEY_KERNEL[c1].
// Backward-compatible signature: build2ICoherentKernel(c1, cellH = 0.16, opts = {})
// When opts is omitted, thetaMass = 0 (pure massless / chiral limit).
function build2ICoherentKernel(c1, cellH = 0.16, opts = null) {
  const species = opts?.species || null;
  const higgsBroken = opts?.higgsBroken ?? false;
  const colorConfined = opts?.colorConfined ?? false;
  const thetaMass = (opts && typeof opts.thetaMass === "number")
    ? opts.thetaMass
    : computeYukawaCoinAngle(species, higgsBroken, colorConfined);

  const k = G1_CAYLEY_KERNEL[c1];
  const isShell0 = k.rawSpeed <= 1e-4;
  // Prevent Shell-0 Cartan diamonds (|dx| ~ 0.056..0.082) from collapsing to (0,0,0) on coarse grids
  const effH = isShell0 ? Math.min(cellH, 0.09) : cellH;
  const thetaKey = thetaMass === 0 ? "0" : thetaMass.toExponential(6);
  const key = `${c1}:${Math.round(effH * 10000)}:${thetaKey}`;
  if (WP_COIN_CACHE.has(key)) return WP_COIN_CACHE.get(key);

  const scale = !isShell0 ? G1_PURE_STEP_SCALE : k.unitStepScale;
  const trans = k.transitions;
  const M = trans.length;
  const s = new Float64Array(M);
  const dnx = new Int32Array(M);
  const dny = new Int32Array(M);
  const dnz = new Int32Array(M);
  const phCos = new Float64Array(M);
  const phSin = new Float64Array(M);
  const midOff = [];

  // Paper V Proposition 2.8: parameter-free rational Grover weights s_t = sqrt(w_t / sum w)
  let pSum = 0;
  for (let t = 0; t < M; t++) pSum += trans[t].prob;
  const invP = pSum > 1e-12 ? (1.0 / pSum) : 1.0;

  // Exact 2I geometric rotation half-angle theta(c1)/2 = arccos(|q_0(c1)|) (ZERO ad-hoc floor)
  const cosH = Math.min(1.0, Math.max(-1.0, Math.abs(G1_COS_HALF[c1] || 0)));
  const halfAngle = Math.acos(cosH);
  const vC1 = normVec3(G1_VEC[c1] || [0, 0, 0], [0, 0, 0]);
  const hasDir = Math.hypot(vC1[0], vC1[1], vC1[2]) > 1e-6;

  for (let t = 0; t < M; t++) {
    const tr = trans[t];
    s[t] = Math.sqrt(tr.prob * invP);
    dnx[t] = Math.round((tr.dx[0] * scale) / effH);
    dny[t] = Math.round((tr.dx[1] * scale) / effH);
    dnz[t] = Math.round((tr.dx[2] * scale) / effH);

    // 2I geometric chirality phase of the 2-step diamond (1 -> a -> a*b = c1); identically 0 on Shell 0
    let phi = 0.0;
    if (hasDir && halfAngle > 1e-9) {
      const cx = tr.va[1] * tr.dx[2] - tr.va[2] * tr.dx[1];
      const cy = tr.va[2] * tr.dx[0] - tr.va[0] * tr.dx[2];
      const cz = tr.va[0] * tr.dx[1] - tr.va[1] * tr.dx[0];
      phi = (cx * vC1[0] + cy * vC1[1] + cz * vC1[2]) * halfAngle;
    }
    phCos[t] = Math.cos(phi);
    phSin[t] = Math.sin(phi);
    midOff.push([0.5 * tr.va[0] * scale, 0.5 * tr.va[1] * scale, 0.5 * tr.va[2] * scale]);
  }

  const kern = {
    c1,
    M,
    s,
    dnx,
    dny,
    dnz,
    dnxR: null,
    dnyR: null,
    dnzR: null,
    irDir: null,
    irStepLen: 0,
    phCos,
    phSin,
    midOff,
    h: effH,
    alpha: halfAngle,
    thetaMass,
    cosMass: Math.cos(thetaMass),
    sinMass: Math.sin(thetaMass),
    k,
    scale
  };
  WP_COIN_CACHE.set(key, kern);
  return kern;
}

// Paper V IR 4-momentum unitary 2I light-cone chiral kernel:
// Rotates the exact 2I light-cone Cartan-diamond kernel (c1 = id_r, speed = 1.0c, M = 16)
// via exact SO(3) Rodrigues rotation onto the IR momentum direction u, with transverse-aligned
// chiral shifts S_chiral (S^dagger S = I identically) and boosted Yukawa coin angle
// sin(theta) = sqrt(1 - beta^2) = m_0 / E (Paper V Prop. 2.20, 0 in symmetric phase v = 0).
function build2IIRKernel(c1, cellH = 0.18, dirVec = null, beta = 1.0, opts = null) {
  const species = opts?.species || null;
  const higgsBroken = opts?.higgsBroken !== false;
  const colorConfined = opts?.colorConfined ?? false;
  const clampedBeta = higgsBroken ? Math.max(0.0, Math.min(1.0, Number(beta) || 0)) : 1.0;
  let thetaMass = Math.acos(clampedBeta);
  if (colorConfined && species && G2_IS_COLOR_TRIPLET[species.c2]) {
    thetaMass = Math.max(thetaMass, 0.36);
  }

  const u = normVec3(dirVec || G1_VEC[c1] || [1, 0, 0], [1, 0, 0]);
  const key = `IR:${Math.round(cellH * 10000)}:${Math.round(u[0] * 1000)},${Math.round(u[1] * 1000)},${Math.round(u[2] * 1000)}:${thetaMass === 0 ? "0" : thetaMass.toExponential(5)}`;
  if (WP_COIN_CACHE.has(key)) return WP_COIN_CACHE.get(key);

  const kLight = G1_CAYLEY_KERNEL[id_r];
  const scale = G1_PURE_STEP_SCALE;
  const rawDrift = [kLight.meanDrift[0] * scale, kLight.meanDrift[1] * scale, kLight.meanDrift[2] * scale];
  const stepLen = Math.hypot(rawDrift[0], rawDrift[1], rawDrift[2]) || STEP_DT;
  const u0 = [rawDrift[0] / stepLen, rawDrift[1] / stepLen, rawDrift[2] / stepLen];

  // Exact Rodrigues SO(3) rotation mapping u0 -> u
  const cross = [
    u0[1] * u[2] - u0[2] * u[1],
    u0[2] * u[0] - u0[0] * u[2],
    u0[0] * u[1] - u0[1] * u[0]
  ];
  const dot = Math.max(-1.0, Math.min(1.0, u0[0] * u[0] + u0[1] * u[1] + u0[2] * u[2]));
  const cNorm = Math.hypot(cross[0], cross[1], cross[2]);
  let rot;
  if (cNorm < 1e-8) {
    rot = dot >= 0
      ? (v) => v.slice()
      : (v) => {
          // 180-degree rotation around an orthogonal axis
          const ref = Math.abs(u0[0]) < 0.8 ? [1, 0, 0] : [0, 1, 0];
          const dr = ref[0] * u0[0] + ref[1] * u0[1] + ref[2] * u0[2];
          const ax = normVec3([ref[0] - dr * u0[0], ref[1] - dr * u0[1], ref[2] - dr * u0[2]], [0, 1, 0]);
          const dv = ax[0] * v[0] + ax[1] * v[1] + ax[2] * v[2];
          return [2 * dv * ax[0] - v[0], 2 * dv * ax[1] - v[1], 2 * dv * ax[2] - v[2]];
        };
  } else {
    const kx = cross[0] / cNorm, ky = cross[1] / cNorm, kz = cross[2] / cNorm;
    rot = (v) => {
      const kv = kx * v[0] + ky * v[1] + kz * v[2];
      const cx = ky * v[2] - kz * v[1];
      const cy = kz * v[0] - kx * v[2];
      const cz = kx * v[1] - ky * v[0];
      return [
        v[0] * dot + cx * cNorm + kx * kv * (1.0 - dot),
        v[1] * dot + cy * cNorm + ky * kv * (1.0 - dot),
        v[2] * dot + cz * cNorm + kz * kv * (1.0 - dot)
      ];
    };
  }

  const trans = kLight.transitions;
  const M = trans.length;
  const s = new Float64Array(M);
  const dnx = new Int32Array(M), dny = new Int32Array(M), dnz = new Int32Array(M);
  const dnxR = new Int32Array(M), dnyR = new Int32Array(M), dnzR = new Int32Array(M);
  const phCos = new Float64Array(M);
  const phSin = new Float64Array(M);
  const midOff = [];

  let pSum = 0;
  for (let t = 0; t < M; t++) pSum += trans[t].prob;
  const invP = pSum > 1e-12 ? (1.0 / pSum) : 1.0;

  for (let t = 0; t < M; t++) {
    const tr = trans[t];
    s[t] = Math.sqrt(tr.prob * invP);
    const rdx = rot([tr.dx[0] * scale, tr.dx[1] * scale, tr.dx[2] * scale]);
    const proj = rdx[0] * u[0] + rdx[1] * u[1] + rdx[2] * u[2];
    const rdxR = [rdx[0] - 2.0 * proj * u[0], rdx[1] - 2.0 * proj * u[1], rdx[2] - 2.0 * proj * u[2]];
    dnx[t] = Math.round(rdx[0] / cellH);
    dny[t] = Math.round(rdx[1] / cellH);
    dnz[t] = Math.round(rdx[2] / cellH);
    dnxR[t] = Math.round(rdxR[0] / cellH);
    dnyR[t] = Math.round(rdxR[1] / cellH);
    dnzR[t] = Math.round(rdxR[2] / cellH);
    phCos[t] = 1.0;
    phSin[t] = 0.0;
    const rva = rot([0.5 * tr.va[0] * scale, 0.5 * tr.va[1] * scale, 0.5 * tr.va[2] * scale]);
    midOff.push(rva);
  }

  const kern = {
    c1,
    M,
    s,
    dnx,
    dny,
    dnz,
    dnxR,
    dnyR,
    dnzR,
    irDir: u,
    irStepLen: stepLen,
    phCos,
    phSin,
    midOff,
    h: cellH,
    alpha: Math.PI / (2.0 * stepLen),
    thetaMass,
    cosMass: Math.cos(thetaMass),
    sinMass: Math.sin(thetaMass),
    k: kLight,
    scale
  };
  WP_COIN_CACHE.set(key, kern);
  return kern;
}

// Initialize a coherent 2-chirality multi-site superposition on the 2I poset:
//   |Psi(0)> = sum_n psi_0(n) |n> tensor (c_L |L> + c_R |R>) tensor |s(c1)>.
//   Storage layout per site: Float64Array(4 * M):
//     [0 .. 2M-1]   = left-chiral (forward +dn_t) amplitudes (re, im)
//     [2M .. 4M-1]  = right-chiral (backward -dn_t) amplitudes (re, im)
// As sigma0 -> 0, collapses identically to a single site (Cayley-graph limit).
function wpInitCoherent2IPacket(kern, x0, sigma0, targetProb = 1.0, chirality = "L") {
  const { M, s, h, c1 } = kern;
  const cx = Math.round(x0[0] / h);
  const cy = Math.round(x0[1] / h);
  const cz = Math.round(x0[2] / h);
  const map = new Map();

  const effSig = Math.max(0, Number(sigma0) || 0);
  const rad = effSig > 0.05 ? Math.max(1, Math.ceil((effSig * 2.1) / h)) : 0;
  const inv2s2 = effSig > 0.05 ? (1.0 / (2.0 * effSig * effSig)) : 0;
  const dir = kern.irDir || normVec3(G1_VEC[c1] || [0, 0, 0], [0, 0, 0]);
  const isDiracPos = chirality === "dirac_pos" || Boolean(kern.irDir);
  const kPhase = kern.irStepLen > 1e-6 ? (Math.PI / (2.0 * kern.irStepLen)) : Math.max(0.35, kern.alpha);
  const wL = isDiracPos
    ? Math.cos(0.5 * kern.thetaMass)
    : (chirality === "R" ? 0.0 : (chirality === "balanced" ? Math.SQRT1_2 : 1.0));
  const wR = isDiracPos
    ? Math.sin(0.5 * kern.thetaMass)
    : (chirality === "R" ? 1.0 : (chirality === "balanced" ? Math.SQRT1_2 : 0.0));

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
        const amp = new Float64Array(M * 4);
        const offR = 2 * M;
        for (let t = 0; t < M; t++) {
          const re = env * s[t] * cp;
          const im = env * s[t] * sp;
          amp[2 * t]     = wL * re;
          amp[2 * t + 1] = wL * im;
          if (isDiracPos) {
            // Positive-energy Dirac eigenstate: R = i * sin(theta/2) * exp(i ph)
            amp[offR + 2 * t]     = -wR * im;
            amp[offR + 2 * t + 1] =  wR * re;
          } else {
            amp[offR + 2 * t]     = wR * re;
            amp[offR + 2 * t + 1] = wR * im;
          }
        }
        norm2 += env * env;
        const ix = cx + dx, iy = cy + dy, iz = cz + dz;
        map.set(wpVoxelKey(ix, iy, iz), { ix, iy, iz, amp });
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

// Coherently inject outgoing amplitude from overlapping poset sites with exact norm conservation:
//   1. Aggregates fine-grid probability density per target voxel (eliminating multi-site grid-ratio
//      constructive blow-up, e.g. Shell-0 h = 0.055 -> Shell-2 h = 0.18).
//   2. Solves ||u + alpha * v||^2 = ||u||^2 + DeltaP at each occupied target voxel so total norm
//      increases by exactly addProb to machine precision (~1e-14) across multi-step overlaps.
function wpAddCoherentFromOverlap(kern, dstMap, ovNodes, ovCenter, addProb, phaseOffset = 0.0) {
  const { M, s, h, c1 } = kern;
  const map = dstMap || new Map();
  if (!ovNodes || ovNodes.length === 0 || addProb <= 1e-14) return map;

  // Step 1: Bin probability density onto target voxel grid (exact norm-preserving re-binning)
  const bins = new Map();
  let binProbSum = 0;
  for (let idx = 0; idx < ovNodes.length; idx++) {
    const ov = ovNodes[idx];
    const e = ov.amp;
    if (e < 1e-9) continue;
    const p = e * e;
    const px = ov.px !== undefined ? ov.px : (ov.ix * h);
    const py = ov.py !== undefined ? ov.py : (ov.iy * h);
    const pz = ov.pz !== undefined ? ov.pz : (ov.iz * h);
    const ix = Math.round(px / h);
    const iy = Math.round(py / h);
    const iz = Math.round(pz / h);
    const key = wpVoxelKey(ix, iy, iz);
    let b = bins.get(key);
    if (!b) {
      b = { ix, iy, iz, p: 0 };
      bins.set(key, b);
    }
    b.p += p;
    binProbSum += p;
  }
  if (binProbSum <= 1e-14) return map;

  const dir = kern.irDir || normVec3(G1_VEC[c1] || [0, 0, 0], [0, 0, 0]);
  const isDiracPos = Boolean(kern.irDir);
  const kPhase = kern.irStepLen > 1e-6 ? (Math.PI / (2.0 * kern.irStepLen)) : Math.max(0.35, kern.alpha);
  const wL = isDiracPos ? Math.cos(0.5 * kern.thetaMass) : 1.0;
  const wR = isDiracPos ? Math.sin(0.5 * kern.thetaMass) : 0.0;
  const offR = 2 * M;
  const probScale = addProb / binProbSum;

  // Step 2: Inject into each target voxel with exact quadratic norm preservation
  //   ||u + alpha * v||^2 = ||u||^2 + dP  =>  alpha = (-b + sqrt(b^2 + 4 dP)) / 2,  b = 2 Re<u, v>.
  for (const [key, b] of bins.entries()) {
    const dP = b.p * probScale;
    if (dP <= 1e-18) continue;
    const rx = b.ix * h - ovCenter[0];
    const ry = b.iy * h - ovCenter[1];
    const rz = b.iz * h - ovCenter[2];
    const ph = kPhase * (dir[0] * rx + dir[1] * ry + dir[2] * rz) + phaseOffset;
    const cp = Math.cos(ph), sp = Math.sin(ph);

    let node = map.get(key);
    if (!node) {
      node = { ix: b.ix, iy: b.iy, iz: b.iz, amp: new Float64Array(M * 4) };
      map.set(key, node);
      const env = Math.sqrt(dP);
      const a = node.amp;
      for (let t = 0; t < M; t++) {
        const re = env * s[t] * cp;
        const im = env * s[t] * sp;
        a[2 * t]     = wL * re;
        a[2 * t + 1] = wL * im;
        if (isDiracPos && wR > 0) {
          a[offR + 2 * t]     = -wR * im;
          a[offR + 2 * t + 1] =  wR * re;
        }
      }
    } else {
      const a = node.amp;
      let dot = 0;
      for (let t = 0; t < M; t++) {
        const vrL = wL * s[t] * cp;
        const viL = wL * s[t] * sp;
        dot += a[2 * t] * vrL + a[2 * t + 1] * viL;
        if (isDiracPos && wR > 0) {
          const vrR = -wR * s[t] * sp;
          const viR =  wR * s[t] * cp;
          dot += a[offR + 2 * t] * vrR + a[offR + 2 * t + 1] * viR;
        }
      }
      const b2 = 2.0 * dot;
      const alpha = 0.5 * (-b2 + Math.sqrt(Math.max(0, b2 * b2 + 4.0 * dP)));
      for (let t = 0; t < M; t++) {
        const re = alpha * s[t] * cp;
        const im = alpha * s[t] * sp;
        a[2 * t]     += wL * re;
        a[2 * t + 1] += wL * im;
        if (isDiracPos && wR > 0) {
          a[offR + 2 * t]     += -wR * im;
          a[offR + 2 * t + 1] +=  wR * re;
        }
      }
    }
  }
  return map;
}

// Backward-compatible wrapper: initialize fresh packet from overlap nodes.
function wpInitCoherentFromOverlap(kern, ovNodes, ovCenter, targetProb) {
  const map = wpAddCoherentFromOverlap(kern, new Map(), ovNodes, ovCenter, targetProb, 0.0);
  if (map.size === 0) {
    return wpInitCoherent2IPacket(kern, ovCenter, 0.35, targetProb);
  }
  return map;
}

// Unitary 2I Cartan-diamond + chiral Higgs-Yukawa quantum walk step:
//   U(c1, theta_f) = S_chiral(c1) * (I tensor U_Yuk(theta_f)) * (I tensor C_Grover(c1)).
// When clipWall === false and pruneRel === 0, preserves ||Psi||^2 = 1 to ~1e-14 with ZERO renormalization!
function wpStepUnitary2ICartans(kern, map, clipWall = false, pruneRel = 0.0, arenaL = 10.0) {
  const { M, s, dnx, dny, dnz, phCos, phSin, cosMass, sinMass, h } = kern;
  const maxI = Math.round(arenaL / h);
  const nextMap = new Map();
  const tmpLR = new Float64Array(M);
  const tmpLI = new Float64Array(M);
  const tmpRR = new Float64Array(M);
  const tmpRI = new Float64Array(M);
  const offR = 2 * M;
  const hasMassMix = Math.abs(sinMass) > 1e-15;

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

    // 1. Apply unitary 2I chirality phase diag(exp(i phi_t)) + Paper V Prop. 2.8 Grover coin (2|s><s| - I)
    //    independently to left-chiral (L) and right-chiral (R) spinor blocks (skipping empty R blocks).
    let dotLR = 0, dotLI = 0, dotRR = 0, dotRI = 0;
    let rEnergy = 0;
    for (let t = 0; t < M; t++) {
      const pc = phCos[t], ps = phSin[t];
      const alr = a[2 * t], ali = a[2 * t + 1];
      const plr = alr * pc - ali * ps;
      const pli = alr * ps + ali * pc;
      tmpLR[t] = plr;
      tmpLI[t] = pli;
      dotLR += s[t] * plr;
      dotLI += s[t] * pli;

      const arr = a[offR + 2 * t], ari = a[offR + 2 * t + 1];
      if (arr !== 0 || ari !== 0) {
        rEnergy += arr * arr + ari * ari;
        const prr = arr * pc - ari * ps;
        const pri = arr * ps + ari * pc;
        tmpRR[t] = prr;
        tmpRI[t] = pri;
        dotRR += s[t] * prr;
        dotRI += s[t] * pri;
      } else {
        tmpRR[t] = 0;
        tmpRI[t] = 0;
      }
    }
    const activeR = hasMassMix || rEnergy > 1e-24;

    // 2. Apply Paper V Theorem 2.18 / Prop. 2.20 unitary chiral Higgs-Yukawa rotation U_Yuk(theta_f):
    //      L' = cos(theta) * gL - i * sin(theta) * gR
    //      R' = -i * sin(theta) * gL + cos(theta) * gR
    // 3. Apply bijective unitary chiral shift S_chiral:
    //      |n, t, L> -> |n + dn_t, t, L>,  |n, t, R> -> |n - dn_t, t, R>.
    for (let t = 0; t < M; t++) {
      const st2 = 2.0 * s[t];
      const gLR = st2 * dotLR - tmpLR[t];
      const gLI = st2 * dotLI - tmpLI[t];
      const gRR = activeR ? (st2 * dotRR - tmpRR[t]) : 0;
      const gRI = activeR ? (st2 * dotRI - tmpRI[t]) : 0;

      let outLR, outLI, outRR, outRI;
      if (hasMassMix) {
        outLR = cosMass * gLR + sinMass * gRI;
        outLI = cosMass * gLI - sinMass * gRR;
        outRR = cosMass * gRR + sinMass * gLI;
        outRI = cosMass * gRI - sinMass * gLR;
      } else {
        outLR = gLR; outLI = gLI;
        outRR = gRR; outRI = gRI;
      }

      if (outLR * outLR + outLI * outLI >= 1e-20) {
        const nx = node.ix + dnx[t];
        const ny = node.iy + dny[t];
        const nz = node.iz + dnz[t];
        if (!clipWall || (nx >= 0 && nx <= maxI && ny >= 0 && ny <= maxI && nz >= 0 && nz <= maxI)) {
          const key = wpVoxelKey(nx, ny, nz);
          let dst = nextMap.get(key);
          if (!dst) {
            dst = { ix: nx, iy: ny, iz: nz, amp: new Float64Array(M * 4) };
            nextMap.set(key, dst);
          }
          dst.amp[2 * t]     += outLR;
          dst.amp[2 * t + 1] += outLI;
        }
      }

      if (activeR && outRR * outRR + outRI * outRI >= 1e-20) {
        const nx = node.ix + (kern.dnxR ? kern.dnxR[t] : -dnx[t]);
        const ny = node.iy + (kern.dnyR ? kern.dnyR[t] : -dny[t]);
        const nz = node.iz + (kern.dnzR ? kern.dnzR[t] : -dnz[t]);
        if (!clipWall || (nx >= 0 && nx <= maxI && ny >= 0 && ny <= maxI && nz >= 0 && nz <= maxI)) {
          const key = wpVoxelKey(nx, ny, nz);
          let dst = nextMap.get(key);
          if (!dst) {
            dst = { ix: nx, iy: ny, iz: nz, amp: new Float64Array(M * 4) };
            nextMap.set(key, dst);
          }
          dst.amp[offR + 2 * t]     += outRR;
          dst.amp[offR + 2 * t + 1] += outRI;
        }
      }
    }
  }
  return nextMap;
}

// Paper V Theorem 2.15: Strictly unitary Gauss-law electric-flux string phase U_E
//   U_E(n) = exp(-i * alpha_E * C_2(3) * |x_n - x_partner|),  C_2(3) = 4/3.
// Strictly preserves ||Psi||^2 = 1 to machine precision (~1e-15) at every site while
// shifting local lattice momentum across the Brillouin zone (Bloch-oscillation confinement).
function wpApplyColorFluxStringPhase(map, partnerCentroid, cellH, alphaE = 0.72) {
  if (!map || map.size === 0 || !partnerCentroid) return;
  const C2_TRIPLET = 4.0 / 3.0;
  const sigmaStr = alphaE * C2_TRIPLET;
  const px0 = partnerCentroid[0], py0 = partnerCentroid[1], pz0 = partnerCentroid[2];
  for (const node of map.values()) {
    const dx = node.ix * cellH - px0;
    const dy = node.iy * cellH - py0;
    const dz = node.iz * cellH - pz0;
    const dist = Math.hypot(dx, dy, dz);
    const phi = -sigmaStr * dist;
    const c = Math.cos(phi), s = Math.sin(phi);
    const a = node.amp;
    for (let i = 0; i < a.length; i += 2) {
      const re = a[i], im = a[i + 1];
      a[i]     = re * c - im * s;
      a[i + 1] = re * s + im * c;
    }
  }
}

// Compute multi-site pointwise overlap luminosity L(n) = prod_k |Psi_k(n)|^2 on shared poset sites.
function wpComputeCoherentOverlap(packets, cellH) {
  if (packets.length === 0) return { lum: 0, center: [ARENA_L * 0.5, ARENA_L * 0.5, ARENA_L * 0.5], nodes: [] };

  const nodeProb = (node) => {
    let p = 0;
    const a = node.amp;
    for (let i = 0; i < a.length; i++) p += a[i] * a[i];
    return p;
  };

  let baseIdx = 0;
  for (let k = 1; k < packets.length; k++) {
    if (packets[k].map.size < packets[baseIdx].map.size) baseIdx = k;
  }
  const baseH = packets[baseIdx].kern ? packets[baseIdx].kern.h : cellH;

  let lum = 0, wx = 0, wy = 0, wz = 0;
  const ovNodes = [];
  for (const [key, baseNode] of packets[baseIdx].map.entries()) {
    let densProd = nodeProb(baseNode);
    if (densProd < 1e-12) continue;
    const px = baseNode.ix * baseH;
    const py = baseNode.iy * baseH;
    const pz = baseNode.iz * baseH;
    let ok = true;
    const matchedKeys = new Array(packets.length);
    matchedKeys[baseIdx] = key;
    for (let k = 0; k < packets.length; k++) {
      if (k === baseIdx) continue;
      const pkH = packets[k].kern ? packets[k].kern.h : cellH;
      const otherKey = Math.abs(pkH - baseH) < 1e-9
        ? key
        : wpVoxelKey(Math.round(px / pkH), Math.round(py / pkH), Math.round(pz / pkH));
      const other = packets[k].map.get(otherKey);
      if (!other) { ok = false; break; }
      matchedKeys[k] = otherKey;
      densProd *= nodeProb(other);
      if (densProd < 1e-14) { ok = false; break; }
    }
    if (!ok) continue;
    lum += densProd;
    wx += px * densProd;
    wy += py * densProd;
    wz += pz * densProd;
    ovNodes.push({
      ix: baseNode.ix,
      iy: baseNode.iy,
      iz: baseNode.iz,
      px,
      py,
      pz,
      amp: Math.sqrt(densProd),
      matchedKeys
    });
  }

  const halfL = ARENA_L * 0.5;
  const center = lum > 1e-14 ? [wx / lum, wy / lum, wz / lum] : [halfL, halfL, halfL];
  return { lum, center, nodes: ovNodes };
}

// Extract visual sites, un-renormalized stats, and chiral polarization (P_L - P_R)/(P_L + P_R).
function wpExtractCoherentCloud(kern, map, maxSites = 96) {
  const { h, c1, k, midOff, M } = kern;
  const offR = 2 * M;
  let totalProb = 0, totalProbL = 0, totalProbR = 0, maxProb = 0, cx = 0, cy = 0, cz = 0;
  const rawSites = [];

  for (const node of map.values()) {
    const a = node.amp;
    let p = 0, pL = 0, pR = 0, bestT = 0, bestTp = -1;
    for (let t = 0; t < M; t++) {
      const tpL = a[2 * t] * a[2 * t] + a[2 * t + 1] * a[2 * t + 1];
      const tpR = a[offR + 2 * t] * a[offR + 2 * t] + a[offR + 2 * t + 1] * a[offR + 2 * t + 1];
      const tp = tpL + tpR;
      pL += tpL;
      pR += tpR;
      p += tp;
      if (tp > bestTp) { bestTp = tp; bestT = t; }
    }
    if (p < 1e-7) continue;
    const px = node.ix * h, py = node.iy * h, pz = node.iz * h;
    totalProb += p;
    totalProbL += pL;
    totalProbR += pR;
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
    return {
      sites: [],
      stats: { totalProb: 0, totalProbL: 0, totalProbR: 0, chiralAsym: 0, centroid: [halfL, halfL, halfL], maxProb: 0, rmsWidth: 0 },
      activeCount: 0
    };
  }

  cx /= totalProb; cy /= totalProb; cz /= totalProb;
  let varSum = 0;
  for (const s of rawSites) {
    const dx = s.pos[0] - cx, dy = s.pos[1] - cy, dz = s.pos[2] - cz;
    varSum += s.prob * (dx * dx + dy * dy + dz * dz);
  }
  const rmsWidth = Math.sqrt(varSum / totalProb);
  const chiralAsym = (totalProbL - totalProbR) / totalProb;

  rawSites.sort((a, b) => b.prob - a.prob);
  const kept = rawSites.length > maxSites ? rawSites.slice(0, maxSites) : rawSites;
  const keptSum = kept.reduce((acc, s) => acc + s.prob, 0) || 1;
  const renorm = totalProb / keptSum;
  for (const s of kept) s.prob *= renorm;

  return {
    sites: kept,
    stats: { totalProb, totalProbL, totalProbR, chiralAsym, centroid: [cx, cy, cz], maxProb: maxProb * renorm, rmsWidth },
    activeCount: rawSites.length
  };
}

// Paper V discrete channel amplitude weights strictly from G_* invariants (zero continuum SR imports):
// Combines 2I intertwiner multiplicity (Thm. 2.3), t-design gauge/Yukawa couplings (Thm. 3.1),
// and 2I discrete-shell phase space (Cor. 2.21).
function wpComputePaperVChannelWeight(ray, incomingStates, higgsBroken) {
  if (!ray || ray.length === 0) return 1.0;
  const alphaEm = 1.0 / (GSTAR_DERIVED_SCALES.alpha_em_inv_MZ || 127.95);
  const alphaS = GSTAR_DERIVED_SCALES.alpha_s_MZ || 0.118;
  const sin2W = GSTAR_DERIVED_SCALES.sin2_tw_MZ || 0.2312;
  const vEw = GSTAR_DERIVED_SCALES.v_ew || 245.31;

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

  const parentSp = (incomingStates && incomingStates.length === 1) ? incomingStates[0].species : null;
  if (parentSp && ray.length === 2) {
    const pId = parentSp.id || "";
    const r0 = ray[0].species, r1 = ray[1].species;
    const bothFerm = (r0?.spin2 === 1) && (r1?.spin2 === 1);
    const bShell = Math.max(0.1, 0.5 * (getPureCayleyBeta(ray[0].c1) + getPureCayleyBeta(ray[1].c1)));
    if (parentSp.spin2 === 0 && (pId === "higgs_00" || pId.startsWith("heavy_higgs_"))) {
      if (bothFerm && higgsBroken) {
        const mf = Math.max(r0.restMassGeV || 0, r1.restMassGeV || 0);
        const ySq = Math.pow(mf / vEw, 2);
        return Math.max(1e-10, ySq * (pId === "heavy_higgs_A0" ? bShell : bShell * bShell * bShell));
      }
      if (r0?.id === "photon" && r1?.id === "photon") return Math.max(1e-10, Math.pow(alphaEm / (4.0 * Math.PI), 2));
      if ((r0?.id || "").startsWith("gluon") && (r1?.id || "").startsWith("gluon")) return Math.max(1e-10, Math.pow(alphaS / (3.0 * Math.PI), 2));
    }
    if (pId === "z_boson" && bothFerm) {
      const t3 = Math.abs(r0.t3L || 0) > 0.1 ? Math.abs(r0.t3L) : 0.5;
      const qAbs = Math.abs(r0.qEm3 || 0) / 3.0;
      const gV = t3 - 2.0 * qAbs * sin2W;
      return Math.max(1e-10, bShell * (gV * gV * 0.5 * (3.0 - bShell * bShell) + t3 * t3 * bShell * bShell));
    }
  }

  // 2 -> 1 s-channel neutral Higgs fusion (f + fbar -> h^0 / H^0 / A^0):
  // Exact Yukawa suppression y_f^2 = (m_f / v_ew)^2 (broken phase) or 0 (symmetric phase, Prop. 2.16)
  if (Array.isArray(incomingStates) && incomingStates.length === 2 && ray.length === 1) {
    const outSp = ray[0].species;
    const outId = outSp?.id || "";
    const in0 = incomingStates[0].species, in1 = incomingStates[1].species;
    if (outSp?.spin2 === 0 && (outId === "higgs_00" || outId.startsWith("heavy_higgs_")) &&
        in0?.spin2 === 1 && in1?.spin2 === 1 &&
        Math.abs(in0.baryon || 0) < 0.5 && Math.abs(in1.baryon || 0) < 0.5) {
      if (!higgsBroken) return 0.0;
      const mf = Math.max(in0.restMassGeV || 0, in1.restMassGeV || 0);
      return Math.max(1e-14, Math.pow(mf / vEw, 2));
    }
  }

  const hasGraviton = ray.some(r => r.species?.id === "graviton");
  const hasQCD = ray.some(r => G2_IS_COLOR_TRIPLET[r.species?.c2] || (r.species?.id || "").startsWith("gluon"));
  const coupling = hasGraviton ? 1e-6 : (hasQCD ? alphaS : alphaEm);
  let ps = 1.0;
  for (const r of ray) ps *= Math.max(0.1, getPureCayleyBeta(r.c1));
  return Math.max(1e-10, spinMult * coupling * ps);
}

// Paper V Proposition 2.16 (Schur Obstruction to Bare Chiral Mixing):
// Strictly isolated in Mode 3 (wavepacket_propagation.js), never polluting the pure
// Cayley-graph algebraic core (discrete_fundamental_physics.js).
// In the symmetric Higgs phase (v = 0, higgsBroken === false), a neutral singlet Higgs
// (h^0, H^0, A^0) cannot couple to a same-weak-chirality elementary fermion pair
// (e.g. e_L^- + e_R^+ or e_R^- + e_L^+) without VEV-induced L <-> R mixing.
function wpIsNeutralHiggsSpecies(sp) {
  if (!sp || sp.spin2 !== 0) return false;
  return sp.id === "higgs_00" || sp.id === "heavy_higgs_H0" || sp.id === "heavy_higgs_A0";
}

function wpIsSameChiralityFermionPair(f1, f2) {
  if (!f1 || !f2 || f1.spin2 !== 1 || f2.spin2 !== 1) return false;
  if (Math.abs(f1.baryon || 0) > 0.5 || Math.abs(f2.baryon || 0) > 0.5) return false;
  const isDoublet1 = Math.abs(f1.t3L || 0) > 0.1;
  const isDoublet2 = Math.abs(f2.t3L || 0) > 0.1;
  return isDoublet1 === isDoublet2;
}

function wpIsForbiddenBySymmetricSchurObstruction(inSpeciesList, outSpeciesList, higgsBroken = true) {
  if (higgsBroken) return false;
  if (inSpeciesList.length === 2 && outSpeciesList.length === 1) {
    return wpIsNeutralHiggsSpecies(outSpeciesList[0]) && wpIsSameChiralityFermionPair(inSpeciesList[0], inSpeciesList[1]);
  }
  if (inSpeciesList.length === 1 && outSpeciesList.length === 2) {
    return wpIsNeutralHiggsSpecies(inSpeciesList[0]) && wpIsSameChiralityFermionPair(outSpeciesList[0], outSpeciesList[1]);
  }
  return false;
}

// Find color-charged q-qbar partner pairs among active tracks for Theorem 2.15 flux-string phase.
function wpFindColoredQQbarPairs(tracks) {
  const pairs = [];
  const used = new Set();
  for (let i = 0; i < tracks.length; i++) {
    if (used.has(i)) continue;
    const ti = tracks[i];
    if (!ti.map || ti.map.size === 0 || !G2_IS_COLOR_TRIPLET[ti.species.c2]) continue;
    for (let j = i + 1; j < tracks.length; j++) {
      if (used.has(j)) continue;
      const tj = tracks[j];
      if (!tj.map || tj.map.size === 0 || !G2_IS_COLOR_TRIPLET[tj.species.c2]) continue;
      if (Math.abs((ti.species.baryon || 0) + (tj.species.baryon || 0)) < 1e-4 &&
          Math.abs(ti.species.baryon || 0) > 0.1) {
        pairs.push([ti, tj]);
        used.add(i);
        used.add(j);
        break;
      }
    }
  }
  return pairs;
}

// G_* multi-site coherent poset superposition runner (zero Dirac PDE, zero Voronoi, zero continuum SR).
function runWavepacketSimulation() {
  const halfL = ARENA_L * 0.5;
  // Adaptive voxel spacing: 0.22 for multi-channel superposition (8-10 concurrent tracks),
  // 0.18 for single selected branch (crisp high-resolution view)
  const cellH = (state.selectedBranch ? 0.18 : 0.22) * (ARENA_L / 10.0);
  const higgsBroken = state.wpHiggsBroken !== false;
  const colorFluxOn = Boolean(state.wpColorFlux);
  const irEngine = typeof getContinuumRelativisticEngine === "function" ? getContinuumRelativisticEngine() : null;
  const useIR = Boolean(state.wpUseIRKinematics && irEngine);
  const isotropy2I = compute2I12aDispersionIsotropy(0.20);

  const rawSig = Number(state.wpSigma);
  const sigma0 = (Number.isFinite(rawSig) && rawSig <= 0.05)
    ? 0.0
    : Math.max(0.20, Math.min(1.45, ((Number.isFinite(rawSig) ? rawSig : 1.6) - 0.55) * 0.52)) * (ARENA_L / 10.0);

  // 1. Incoming states: pure discrete 2I shells by default, or optional Paper V IR 4-momentum kinematics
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
    const kin = useIR
      ? irEngine.computeBeamKinematics(sp, state.slots[i].energySlider)
      : getPureCayleyIncomingKinematics(sp, c1);
    kin.isWavepacket = true;
    incomingStates.push({ species: sp, c1, tuple, slotIdx: i, kinematics: kin, energySlider: state.slots[i].energySlider });
  }

  // 2. Axiom 1.3 G_* vertex factorizations (plus Paper V Prop. 2.16 Schur filter in symmetric phase v = 0)
  const solved = solveCayleyVertexFactorizations(incomingStates);
  if (!higgsBroken && Array.isArray(solved.factorizations)) {
    const inSpArr = incomingStates.map(st => st.species);
    solved.factorizations = solved.factorizations.filter(fact => {
      const r0 = fact.rays?.[0];
      if (!r0) return true;
      const outSpArr = r0.map(r => r.species);
      return !wpIsForbiddenBySymmetricSchurObstruction(inSpArr, outSpArr, false);
    });
  }
  if (useIR) {
    solved.labFourMomentum = irEngine.computeLabFourMomentum(incomingStates);
    solved.sqrtSGeV = solved.labFourMomentum.sqrtSGeV;
  } else {
    solved.sqrtSGeV = incomingStates.reduce((s, st) => s + st.kinematics.energyGeV, 0);
  }

  const secondaryResInfo = collectSecondaryResInfo(solved, solved.sqrtSGeV, useIR);
  if (secondaryResInfo && !higgsBroken && wpIsNeutralHiggsSpecies(secondaryResInfo.resSpecies)) {
    secondaryResInfo.channels = secondaryResInfo.channels.filter(ch => {
      const r0 = ch.rays?.[0];
      return !(r0 && r0.length === 2 && wpIsForbiddenBySymmetricSchurObstruction([secondaryResInfo.resSpecies], [r0[0].species, r0[1].species], false));
    });
  }
  setLastDefaultSecondaryChannel((secondaryResInfo && secondaryResInfo.channels.length > 0) ? "all" : "");
  if (secondaryResInfo && state.secondaryDecayChannel !== "off" && state.secondaryDecayChannel !== "all") {
    const validKeys = new Set(secondaryResInfo.channels.map(c => c.key));
    if (!validKeys.has(state.secondaryDecayChannel)) state.secondaryDecayChannel = "all";
  }

  // 3. Seed incoming coherent 2-chirality 2I Cartan-diamond superpositions
  const targetColSteps = solved.isSingleParticleDecay
    ? Math.max(2, Math.min(N_CAUSAL_STEPS - 2, Math.round(state.posetDecayTime / STEP_DT)))
    : Math.max(6, Math.min(14, Math.round(N_CAUSAL_STEPS * 0.22)));
  setCollisionT(targetColSteps * STEP_DT);

  const inPackets = incomingStates.map(st => {
    const kern = useIR
      ? build2IIRKernel(st.c1, cellH, G1_VEC[st.c1], st.kinematics.beta, {
          species: st.species,
          higgsBroken,
          colorConfined: colorFluxOn
        })
      : build2ICoherentKernel(st.c1, cellH, {
          species: st.species,
          higgsBroken,
          colorConfined: colorFluxOn
        });
    const beta = useIR ? (higgsBroken ? st.kinematics.beta : 1.0) : (getPureCayleyBeta(st.c1) * kern.cosMass);
    let dir, dStepMag;
    if (useIR) {
      dir = beta > 1e-4 ? (kern.irDir || [0, 0, 0]) : [0, 0, 0];
      dStepMag = beta * (kern.irStepLen || STEP_DT);
    } else {
      const driftStep = kern.k.rawSpeed > 1e-4
        ? [kern.k.meanDrift[0] * kern.scale * kern.cosMass, kern.k.meanDrift[1] * kern.scale * kern.cosMass, kern.k.meanDrift[2] * kern.scale * kern.cosMass]
        : [0, 0, 0];
      dStepMag = Math.hypot(driftStep[0], driftStep[1], driftStep[2]);
      dir = dStepMag > 1e-6 ? [driftStep[0] / dStepMag, driftStep[1] / dStepMag, driftStep[2] / dStepMag] : [0, 0, 0];
    }
    const maxSpan = halfL - Math.max(0.8, sigma0 * 1.4);
    const span = Math.min(maxSpan, dStepMag * targetColSteps);
    const x0 = [
      halfL - dir[0] * span,
      halfL - dir[1] * span,
      halfL - dir[2] * span
    ];
    const initChir = useIR ? "dirac_pos" : (G1_SHELL[st.c1] === 0 ? "balanced" : "L");
    return {
      state: st,
      species: st.species,
      effC1: st.c1,
      beta,
      customDir: useIR ? kern.irDir : null,
      kern,
      lastOverlapPos: null,
      map: wpInitCoherent2IPacket(kern, x0, sigma0, 1.0, initChir)
    };
  });

  // 4. Outgoing channel groups weighted by Paper V t-design + 3D phase-space factors
  const outChannels = [];
  let nextTrackId = 1;
  let selectedBranchSubThresholdGeV = 0;
  let selectedBranchBlockInfo = null;
  if (!solved.isFreePropagation && solved.factorizations.length > 0) {
    const chosenFacts = state.selectedBranch && solved.factorizations[state.selectedBranch.factIdx]
      ? [solved.factorizations[state.selectedBranch.factIdx]]
      : solved.factorizations.slice(0, Math.min(useIR ? 12 : 4, solved.factorizations.length));

    const rawWeights = [];
    for (const fact of chosenFacts) {
      const rIdx = (state.selectedBranch && fact.rays[state.selectedBranch.rayIdx]) ? state.selectedBranch.rayIdx : 0;
      const ray = fact.rays[rIdx];
      if (!ray || ray.length === 0) continue;
      if (useIR) {
        const irKin = irEngine.computePrimaryOutKinematics(ray, solved, solved.sqrtSGeV, incomingStates);
        if (irKin.kinWeight <= 0) {
          if (state.selectedBranch) {
            selectedBranchSubThresholdGeV = irKin.threshGeV;
            selectedBranchBlockInfo = { reason: irKin.blockReason || "sub_threshold", threshGeV: irKin.threshGeV };
          }
          continue;
        }
        rawWeights.push({ fact, ray, w: irKin.kinWeight, irKin });
      } else {
        const w = wpComputePaperVChannelWeight(ray, incomingStates, higgsBroken);
        rawWeights.push({ fact, ray, w, irKin: null });
      }
    }
    const wSum = rawWeights.reduce((acc, it) => acc + it.w, 0) || 1.0;

    // Incoming Yukawa energy scale for multi-step kinematic phase mismatch
    const inThetaSum = inPackets.reduce((acc, p) => acc + p.kern.thetaMass, 0);

    for (const item of rawWeights) {
      const chanWeight = item.w / wSum;
      // Skip negligibly weighted channels in uncollapsed superposition (e.g. y_e^2 ~ 1e-10 vs alpha_em)
      if (!state.selectedBranch && chanWeight < 1e-5) continue;
      const tracks = item.ray.map((outSt, idx) => {
        const irBeta = item.irKin ? item.irKin.itemBetas[idx] : null;
        const irDir = item.irKin ? (item.irKin.itemDirs[idx] || G1_VEC[outSt.c1]) : null;
        const kern = useIR
          ? build2IIRKernel(outSt.c1, cellH, irDir, irBeta, {
              species: outSt.species,
              higgsBroken,
              colorConfined: colorFluxOn
            })
          : build2ICoherentKernel(outSt.c1, cellH, {
              species: outSt.species,
              higgsBroken,
              colorConfined: colorFluxOn
            });
        return {
          trackId: nextTrackId++,
          species: outSt.species,
          c1: outSt.c1,
          tuple: outSt.tuple,
          beta: useIR ? (higgsBroken ? irBeta : 1.0) : (getPureCayleyBeta(outSt.c1) * kern.cosMass),
          customDir: useIR ? kern.irDir : null,
          kern,
          chanWeight,
          isCollapsedBranch: Boolean(state.selectedBranch),
          isSecondaryDaughter: false,
          birthStep: undefined,
          originPos: [halfL, halfL, halfL],
          map: null
        };
      });
      const outThetaSum = tracks.reduce((acc, t) => acc + t.kern.thetaMass, 0);
      const phaseMismatch = Math.max(0, outThetaSum - inThetaSum);
      outChannels.push({ chanWeight, phaseMismatch, tracks });
    }
  }

  solved.wavepacketMeta = {
    cellH,
    sigma0,
    higgsBroken,
    colorFluxOn,
    useIR,
    isotropyRatio2I: isotropy2I.improvementRatio,
    totalDiamonds: inPackets.reduce((s, p) => s + p.kern.M, 0),
    avgDiamonds: inPackets.length > 0 ? (inPackets.reduce((s, p) => s + p.kern.M, 0) / inPackets.length) : 0,
    maxThetaMass: inPackets.reduce((m, p) => Math.max(m, p.kern.thetaMass), 0)
  };

  // 5. Evolve all coherent 2-chirality 2I superpositions step-by-step via U = U_E * S_chiral * U_Yuk * C_Grover
  const slices = [];
  const activeOut = [];
  let cumulativeTransferredProb = 0;
  let primaryStarted = false;
  const pruneRel = state.selectedBranch ? 2.5e-5 : 8.0e-5;

  const mapNorm = (m) => {
    if (!m) return 0;
    let s = 0;
    for (const nd of m.values()) {
      const a = nd.amp;
      for (let i = 0; i < a.length; i++) s += a[i] * a[i];
    }
    return s;
  };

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

    // Continuous local unitary vertex transfer U_int across overlapping poset sites
    if (!solved.isFreePropagation && outChannels.length > 0 && step > 0) {
      const minInNorm = Math.min(...inPackets.map(ip => mapNorm(ip.map)));
      if (minInNorm > 1e-4) {
        let doTransfer = false;
        let eta = 0.0;
        let ov = null;

        if (inPackets.length === 1) {
          if (step >= targetColSteps) {
            doTransfer = true;
            eta = Math.PI * 0.5;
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
          const trigRadius = Math.max(cellH * 3.0, sigma0 * 1.15);
          if (ov.lum > 1e-7 && maxD <= trigRadius) {
            doTransfer = true;
            // Smooth unitary mixing angle proportional to pointwise overlap amplitude
            eta = Math.min(Math.PI * 0.48, 0.42 + 1.6 * Math.sqrt(ov.lum));
          } else if (!primaryStarted && step >= targetColSteps) {
            doTransfer = true;
            eta = Math.PI * 0.5;
          }
        }

        if (doTransfer && ov) {
          const cosE = Math.cos(eta);
          const sinE2 = Math.sin(eta) * Math.sin(eta);
          const vPos = ov.lum > 1e-12 ? ov.center.slice() : [halfL, halfL, halfL];

          // Scale incoming site amplitudes by cos(eta) locally (exact unitary depletion)
          let transferredProb = 0;
          if (eta >= Math.PI * 0.499) {
            transferredProb = inPackets.reduce((acc, ip) => acc + mapNorm(ip.map), 0) / inPackets.length;
            for (const ip of inPackets) {
              ip.lastOverlapPos = vPos.slice();
              ip.map = new Map();
            }
          } else if (ov.nodes.length > 0) {
            let avgSiteP = 0;
            for (let idx = 0; idx < ov.nodes.length; idx++) {
              const mk = ov.nodes[idx].matchedKeys;
              let locSum = 0;
              for (let k = 0; k < inPackets.length; k++) {
                const nd = inPackets[k].map.get(mk[k]);
                if (!nd) continue;
                const a = nd.amp;
                let p = 0;
                for (let q = 0; q < a.length; q++) {
                  p += a[q] * a[q];
                  a[q] *= cosE;
                }
                locSum += p;
              }
              avgSiteP += locSum / inPackets.length;
            }
            transferredProb = avgSiteP * sinE2;
            for (const ip of inPackets) ip.lastOverlapPos = vPos.slice();
          }

          if (transferredProb > 1e-9) {
            primaryStarted = true;
            cumulativeTransferredProb = Math.min(1.0, cumulativeTransferredProb + transferredProb);
            verts.push({ pos: vPos, reactedProb: cumulativeTransferredProb });

            for (const ch of outChannels) {
              const addP = transferredProb * ch.chanWeight;
              const phaseOff = -ch.phaseMismatch * step;
              for (const trk of ch.tracks) {
                if (trk.birthStep === undefined) {
                  trk.birthStep = step;
                  trk.originPos = vPos.slice();
                  activeOut.push(trk);
                }
                if (ov.lum > 1e-12 && ov.nodes.length > 0) {
                  trk.map = wpAddCoherentFromOverlap(trk.kern, trk.map, ov.nodes, vPos, addP, phaseOff);
                } else {
                  const fresh = wpInitCoherent2IPacket(trk.kern, vPos, Math.max(0.25, sigma0 * 0.75), addP, G1_SHELL[trk.c1] === 0 ? "balanced" : "L");
                  if (!trk.map) trk.map = fresh;
                  else {
                    for (const [k, nd] of fresh.entries()) {
                      const ex = trk.map.get(k);
                      if (!ex) trk.map.set(k, nd);
                      else for (let q = 0; q < ex.amp.length; q++) ex.amp[q] += nd.amp[q];
                    }
                  }
                }
              }
            }
          }
        }
      }
    }

    // Secondary decay of unstable Shell-0 or moving daughters directly from their live coherent poset cloud
    const secDecaySteps = Math.max(1, Math.round(state.posetDecayTime / STEP_DT));
    const newlyDecayed = [];
    for (const oc of activeOut) {
      if (!oc.map || oc.map.size === 0 || oc.isSecondaryDaughter) continue;
      if ((oc.species.restMassGeV || 0) <= 0) continue;
      if (state.secondaryDecayChannel === "off") continue;
      const isShell0 = G1_SHELL[oc.c1] === 0;
      if (!isShell0 && !state.selectedBranch) continue;
      if ((step - (oc.birthStep ?? 0)) < secDecaySteps) continue;

      let exactChannels = isShell0
        ? findExactShell0DecayChannels(oc.species, oc.tuple)
        : findExactSecondaryDecayChannels(oc.species, oc.tuple);
      if (!higgsBroken && isShell0 && wpIsNeutralHiggsSpecies(oc.species) && Array.isArray(exactChannels)) {
        exactChannels = exactChannels.filter(ch => {
          const r0 = ch.rays?.[0];
          return !(r0 && r0.length === 2 && wpIsForbiddenBySymmetricSchurObstruction([oc.species], [r0[0].species, r0[1].species], false));
        });
      }
      if (!exactChannels || exactChannels.length === 0) continue;

      const parentOv = wpComputeCoherentOverlap([oc], oc.kern.h);
      const exParent = wpExtractCoherentCloud(oc.kern, oc.map, 16);
      if (exParent.stats.totalProb < 1e-4) continue;

      const chosenChan = matchSecondaryChannelForDaughter(exactChannels, state.secondaryDecayChannel);
      if (!chosenChan || !chosenChan.rays || chosenChan.rays.length === 0) continue;
      const decayRay = chosenChan.rays[0];
      if (!decayRay || decayRay.length < 2) continue;

      const decPos = exParent.stats.centroid.slice();
      oc.map = new Map();
      verts.push({ pos: decPos, reactedProb: exParent.stats.totalProb });

      const secKinList = useIR
        ? irEngine.computeSecondaryDecayKinematics(decayRay, oc, true, oc.species.restMassGeV || 0)
        : null;

      decayRay.forEach((dSt, dIdx) => {
        const secBeta = secKinList ? secKinList[dIdx].beta : null;
        const secDir = secKinList ? (secKinList[dIdx].customDir || G1_VEC[dSt.c1]) : null;
        const dKern = useIR
          ? build2IIRKernel(dSt.c1, cellH, secDir, secBeta, {
              species: dSt.species,
              higgsBroken,
              colorConfined: colorFluxOn
            })
          : build2ICoherentKernel(dSt.c1, cellH, {
              species: dSt.species,
              higgsBroken,
              colorConfined: colorFluxOn
            });
        newlyDecayed.push({
          trackId: nextTrackId++,
          species: dSt.species,
          c1: dSt.c1,
          tuple: dSt.tuple,
          beta: useIR ? (higgsBroken ? secBeta : 1.0) : (getPureCayleyBeta(dSt.c1) * dKern.cosMass),
          customDir: useIR ? dKern.irDir : null,
          kern: dKern,
          chanWeight: exParent.stats.totalProb,
          isCollapsedBranch: Boolean(state.selectedBranch),
          isSecondaryDaughter: true,
          birthStep: step,
          originPos: decPos.slice(),
          map: parentOv.lum > 1e-12
            ? wpInitCoherentFromOverlap(dKern, parentOv.nodes, decPos, exParent.stats.totalProb)
            : wpInitCoherent2IPacket(dKern, decPos, Math.max(0.25, sigma0 * 0.75), exParent.stats.totalProb, useIR ? "dirac_pos" : "L")
        });
      });
    }
    for (const nd of newlyDecayed) activeOut.push(nd);

    // Snapshot outgoing clouds & live coherent walk diagnostics
    const outSnaps = [];
    let totalInNorm = 0, totalOutNorm = 0, rmsAccum = 0, rmsCount = 0, totalActiveSites = 0;
    let chiralAccum = 0, chiralCount = 0;
    for (const ic of inSnaps) {
      totalInNorm += ic.stats.totalProb;
      totalActiveSites += ic.activeCount || 0;
      if (ic.stats.totalProb > 1e-4) {
        rmsAccum += ic.stats.rmsWidth; rmsCount++;
        chiralAccum += ic.stats.chiralAsym; chiralCount++;
      }
    }
    for (const oc of activeOut) {
      if (!oc.map || oc.map.size === 0) continue;
      const ex = wpExtractCoherentCloud(oc.kern, oc.map, state.selectedBranch ? 96 : 48);
      if (ex.sites.length === 0) continue;
      totalOutNorm += ex.stats.totalProb;
      totalActiveSites += ex.activeCount || 0;
      rmsAccum += ex.stats.rmsWidth; rmsCount++;
      chiralAccum += ex.stats.chiralAsym; chiralCount++;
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
      cumulativeReactedProb: cumulativeTransferredProb,
      selectedBranchSubThresholdGeV,
      selectedBranchBlockInfo,
      overlapVertices: verts,
      incoming: inSnaps,
      outgoing: outSnaps,
      waveDiagnostics: {
        activeSites: totalActiveSites,
        sigma0,
        totalInNorm,
        totalOutNorm,
        avgRms: rmsCount > 0 ? (rmsAccum / rmsCount) : 0,
        avgChiralAsym: chiralCount > 0 ? (chiralAccum / chiralCount) : 0,
        higgsBroken,
        colorFluxOn,
        useIR
      }
    });

    // Advance all live coherent 2-chirality superpositions via U = U_E * S_chiral * U_Yuk * C_Grover
    if (step < N_CAUSAL_STEPS) {
      for (const ip of inPackets) {
        if (ip.map.size > 0) {
          ip.map = wpStepUnitary2ICartans(ip.kern, ip.map, true, pruneRel, ARENA_L);
        }
      }
      for (const oc of activeOut) {
        if (oc.map && oc.map.size > 0) {
          oc.map = wpStepUnitary2ICartans(oc.kern, oc.map, true, pruneRel, ARENA_L);
        }
      }

      // Optional Theorem 2.15 strictly unitary Gauss-law electric-flux string phase U_E for colored q-qbar pairs
      if (colorFluxOn) {
        const qqPairs = wpFindColoredQQbarPairs(activeOut.length > 0 ? activeOut : inPackets);
        for (const [qTrack, qbarTrack] of qqPairs) {
          const exQ = wpExtractCoherentCloud(qTrack.kern, qTrack.map, 16);
          const exQb = wpExtractCoherentCloud(qbarTrack.kern, qbarTrack.map, 16);
          if (exQ.stats.totalProb > 1e-5 && exQb.stats.totalProb > 1e-5) {
            wpApplyColorFluxStringPhase(qTrack.map, exQb.stats.centroid, qTrack.kern.h);
            wpApplyColorFluxStringPhase(qbarTrack.map, exQ.stats.centroid, qbarTrack.kern.h);
          }
        }
      }
    }
  }

  return {
    incomingStates,
    solved,
    posetHistory: slices,
    secondaryResInfo
  };
}

if (typeof registerWavepacketEngine === "function") {
  registerWavepacketEngine({
    computeYukawaCoinAngle,
    compute2I12aDispersionIsotropy,
    build2ICoherentKernel,
    build2IIRKernel,
    wpInitCoherent2IPacket,
    wpAddCoherentFromOverlap,
    wpStepUnitary2ICartans,
    wpApplyColorFluxStringPhase,
    wpComputeCoherentOverlap,
    wpExtractCoherentCloud,
    wpComputePaperVChannelWeight,
    wpIsForbiddenBySymmetricSchurObstruction,
    runWavepacketSimulation
  });
}

export {
  computeYukawaCoinAngle,
  compute2I12aDispersionIsotropy,
  build2ICoherentKernel,
  build2IIRKernel,
  wpInitCoherent2IPacket,
  wpInitCoherentFromOverlap,
  wpAddCoherentFromOverlap,
  wpStepUnitary2ICartans,
  wpApplyColorFluxStringPhase,
  wpComputeCoherentOverlap,
  wpExtractCoherentCloud,
  wpComputePaperVChannelWeight,
  wpIsForbiddenBySymmetricSchurObstruction,
  runWavepacketSimulation
};
