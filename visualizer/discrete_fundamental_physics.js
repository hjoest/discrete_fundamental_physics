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

// 1. PURE TODD–COXETER COSET ENUMERATION & CAYLEY TABLE ENGINE
const PHI = (1 + Math.sqrt(5)) / 2;
const PHI_INV = PHI - 1;
let ARENA_L = 10.0;
const STEP_DT = 0.50; // 0.50 l_Lambda per discrete causal step
let TIME_HORIZON_FACTOR = 3.0;
let ARENA_T_MAX = ARENA_L * TIME_HORIZON_FACTOR;
let N_CAUSAL_STEPS = Math.round(ARENA_T_MAX / STEP_DT);
let COLLISION_T = 5.0;

function buildGroupToddCoxeter(numGens, genSyms, rels) {
  const ng = 2 * numGens;
  const invGen = Array.from({ length: ng }, (_, i) => (i < numGens ? i + numGens : i - numGens));
  const table = [new Int32Array(ng).fill(-1)];
  const parent = [0];

  function find(x) {
    while (parent[x] !== x) {
      parent[x] = parent[parent[x]];
      x = parent[x];
    }
    return x;
  }

  const qCoinc = [];
  function merge(a, b) {
    let ra = find(a), rb = find(b);
    if (ra === rb) return;
    if (ra > rb) { const tmp = ra; ra = rb; rb = tmp; }
    parent[rb] = ra;
    qCoinc.push([ra, rb]);
    while (qCoinc.length > 0) {
      let [x, y] = qCoinc.pop();
      x = find(x);
      for (let g = 0; g < ng; g++) {
        let ty = table[y][g];
        if (ty !== -1) {
          ty = find(ty);
          let tx = table[x][g];
          if (tx === -1) {
            table[x][g] = ty;
            table[ty][invGen[g]] = x;
          } else {
            tx = find(tx);
            if (tx !== ty) {
              const r1 = tx < ty ? tx : ty, r2 = tx < ty ? ty : tx;
              parent[r2] = r1;
              qCoinc.push([r1, r2]);
            }
          }
        }
      }
    }
  }

  function define(c, g) {
    const nc = table.length;
    table.push(new Int32Array(ng).fill(-1));
    parent.push(nc);
    table[c][g] = nc;
    table[nc][invGen[g]] = c;
    return nc;
  }

  function trace(c, word) {
    let i = 0, j = word.length - 1;
    let fc = find(c), bc = find(c);
    while (i <= j) {
      fc = find(fc);
      const nxt = table[fc][word[i]];
      if (nxt !== -1) { fc = find(nxt); i++; continue; }
      bc = find(bc);
      const prv = table[bc][invGen[word[j]]];
      if (prv !== -1) { bc = find(prv); j--; continue; }
      if (i === j) {
        table[fc][word[i]] = bc;
        table[bc][invGen[word[i]]] = fc;
        return;
      }
      fc = define(fc, word[i]);
      i++;
    }
    if (find(fc) !== find(bc)) merge(fc, bc);
  }

  for (let c = 0; c < table.length; c++) {
    if (find(c) === c) {
      for (const r of rels) {
        if (find(c) !== c) break;
        trace(c, r);
      }
      if (find(c) === c) {
        for (let g = 0; g < ng; g++) {
          if (table[c][g] === -1) define(c, g);
        }
      }
    }
  }

  // Compact surviving cosets to 0 .. |G|-1 (0 = identity coset 1_G)
  const repToId = new Map();
  const idToRep = [];
  for (let i = 0; i < table.length; i++) {
    if (find(i) === i) {
      repToId.set(i, idToRep.length);
      idToRep.push(i);
    }
  }
  const n = idToRep.length;
  const action = Array.from({ length: n }, () => new Int32Array(ng));
  for (let id = 0; id < n; id++) {
    const rep = idToRep[id];
    for (let g = 0; g < ng; g++) {
      action[id][g] = repToId.get(find(table[rep][g]));
    }
  }

  // Shortest generator word for every coset via BFS from identity 0
  const words = Array(n).fill(null);
  words[0] = [];
  const bfs = [0];
  for (let qi = 0; qi < bfs.length; qi++) {
    const u = bfs[qi];
    for (let g = 0; g < ng; g++) {
      const v = action[u][g];
      if (words[v] === null) {
        words[v] = words[u].concat([g]);
        bfs.push(v);
      }
    }
  }

  // Build complete n x n Cayley multiplication table mul[a][b] and inverse table inv[a]
  const mul = Array.from({ length: n }, () => new Int32Array(n));
  const inv = new Int32Array(n);
  for (let a = 0; a < n; a++) {
    for (let b = 0; b < n; b++) {
      let cur = a;
      const wb = words[b];
      for (let k = 0; k < wb.length; k++) cur = action[cur][wb[k]];
      mul[a][b] = cur;
      if (cur === 0) inv[a] = b;
    }
  }

  function evalWord(w) {
    let cur = 0;
    for (const l of w) cur = action[cur][l];
    return cur;
  }

  function conj(a, w) {
    return mul[mul[w][a]][inv[w]];
  }

  function conjClass(a) {
    const s = new Set();
    for (let w = 0; w < n; w++) s.add(conj(a, w));
    return Array.from(s);
  }

  return { order: n, numGens, genSyms, action, words, mul, inv, evalWord, conj, conjClass };
}

// Build G_1, G_2, G_3, G_4 purely from the 7-generator presentation of Definition 2.1:
const r_g1 = 0, t_g1 = 1, ri_g1 = 2, ti_g1 = 3;
const G1 = buildGroupToddCoxeter(2, ["r", "t"], [
  [r_g1, r_g1, t_g1, ri_g1, t_g1, ri_g1, t_g1, ri_g1],
  [r_g1, r_g1, ti_g1, ti_g1, ti_g1, ti_g1, ti_g1]
]);

// G_2 = <F, P | F^4 = P^9 = (FP)^3 = [F, P^3] = [u_c, P] = 1>, u_c = F^2 P F^-2 P^-1 (Order 648)
const F_g2 = 0, P_g2 = 1, Fi_g2 = 2, Pi_g2 = 3;
const uc_word = [F_g2, F_g2, P_g2, F_g2, F_g2, Pi_g2];
const uci_word = [P_g2, F_g2, F_g2, Pi_g2, F_g2, F_g2];
const G2 = buildGroupToddCoxeter(2, ["F", "P"], [
  [F_g2, F_g2, F_g2, F_g2],
  [P_g2, P_g2, P_g2, P_g2, P_g2, P_g2, P_g2, P_g2, P_g2],
  [F_g2, P_g2, F_g2, P_g2, F_g2, P_g2],
  [F_g2, P_g2, P_g2, P_g2, Fi_g2, Pi_g2, Pi_g2, Pi_g2],
  uc_word.concat([P_g2], uci_word, [Pi_g2])
]);

// G_3 = <u_f, v_f | u_f^3 = v_f^3 = w_f^3 = [u_f, w_f] = [v_f, w_f] = 1>, w_f = [u_f, v_f] (Order 27)
const uf_g3 = 0, vf_g3 = 1, ufi_g3 = 2, vfi_g3 = 3;
const wf_word = [uf_g3, vf_g3, ufi_g3, vfi_g3];
const wfi_word = [vf_g3, uf_g3, vfi_g3, ufi_g3];
const G3 = buildGroupToddCoxeter(2, ["u_f", "v_f"], [
  [uf_g3, uf_g3, uf_g3],
  [vf_g3, vf_g3, vf_g3],
  wf_word.concat(wf_word, wf_word),
  [uf_g3].concat(wf_word, [ufi_g3], wfi_word),
  [vf_g3].concat(wf_word, [vfi_g3], wfi_word)
]);

// G_4 = <q | q^3 = 1> (Order 3)
const q_g4 = 0, qi_g4 = 1;
const G4 = buildGroupToddCoxeter(1, ["q"], [[q_g4, q_g4, q_g4]]);

// EXACT GROUP MULTIPLICATION IN G_* = G_1 x G_2 x G_3 x G_4 (LINE 677)
function mulGStar(a, b) {
  return [
    G1.mul[a[0]][b[0]],
    G2.mul[a[1]][b[1]],
    G3.mul[a[2]][b[2]],
    G4.mul[a[3]][b[3]]
  ];
}

function invGStar(a) {
  return [G1.inv[a[0]], G2.inv[a[1]], G3.inv[a[2]], G4.inv[a[3]]];
}

function eqGStar(a, b) {
  return a[0] === b[0] && a[1] === b[1] && a[2] === b[2] && a[3] === b[3];
}

// Exact cyclic subgroup order of any 4-tuple g in G_* by repeated calls to mulGStar
function orderGStar(g) {
  let cur = g.slice();
  for (let k = 1; k <= 180; k++) {
    if (cur[0] === 0 && cur[1] === 0 && cur[2] === 0 && cur[3] === 0) return k;
    cur = mulGStar(cur, g);
  }
  return -1;
}

// 2. RECONSTRUCT 3D VELOCITY VECTORS & 2-STEP CAUSAL DIAMONDS PURELY FROM G1.mul
const id_r = G1.evalWord([r_g1]);
const id_t = G1.evalWord([t_g1]);
const id_ti = G1.evalWord([ti_g1]);
const id_s = G1.evalWord([r_g1, ti_g1]); // s = r t^-1
const id_si = G1.inv[id_s];
const id_z1 = G1.evalWord([r_g1, r_g1]); // z_1 = r^2 = s^3 = t^5
const id_t3 = G1.evalWord([t_g1, t_g1, t_g1]);

// Assign relation half-angle cosine cos(theta/2) = chi_1/2 to each conjugacy class of G_1
const G1_COS_HALF = new Float64Array(G1.order);
const G1_CLASS_NAME = Array(G1.order).fill("");
const G1_SHELL = new Int32Array(G1.order);

function registerG1ConjugacyClass(rep, cosVal, clsName, shellNum) {
  for (const c of G1.conjClass(rep)) {
    G1_COS_HALF[c] = cosVal;
    G1_CLASS_NAME[c] = clsName;
    G1_SHELL[c] = shellNum;
  }
}
registerG1ConjugacyClass(0, 1.0, "1_a", 0);
registerG1ConjugacyClass(id_z1, -1.0, "1_b (r²)", 0);
registerG1ConjugacyClass(id_t, 0.5 * PHI, "12_a", 1);
registerG1ConjugacyClass(G1.mul[id_z1][id_t], -0.5 * PHI, "12_c", 1);
registerG1ConjugacyClass(id_s, 0.5, "20_a", 2);
registerG1ConjugacyClass(G1.mul[id_z1][id_s], -0.5, "20_b", 2);
registerG1ConjugacyClass(id_t3, -0.5 * PHI_INV, "12_d", 3);
registerG1ConjugacyClass(G1.mul[id_z1][id_t3], 0.5 * PHI_INV, "12_b", 3);
registerG1ConjugacyClass(id_r, 0.0, "30_a", 4);

// Exact inner product h_vec(a) . h_vec(b) purely from the Cayley table G1.mul[a][G1.inv[b]]!
function dotCayleyG1(a, b) {
  const abInv = G1.mul[a][G1.inv[b]];
  return G1_COS_HALF[abInv] - G1_COS_HALF[a] * G1_COS_HALF[b];
}

// Galois automorphism sigma: sqrt(5) -> -sqrt(5) (phi -> -phi^-1, swapping 12_a <-> 12_d and 12_c
const G1_COS_HALF_PERP = new Float64Array(G1.order);
for (let c = 0; c < G1.order; c++) {
  const cls = G1_CLASS_NAME[c];
  if (cls === "12_a") G1_COS_HALF_PERP[c] = -0.5 * PHI_INV;
  else if (cls === "12_c") G1_COS_HALF_PERP[c] = 0.5 * PHI_INV;
  else if (cls === "12_d") G1_COS_HALF_PERP[c] = 0.5 * PHI;
  else if (cls === "12_b") G1_COS_HALF_PERP[c] = -0.5 * PHI;
  else G1_COS_HALF_PERP[c] = G1_COS_HALF[c];
}

function dotCayleyG1Perp(a, b) {
  const abInv = G1.mul[a][G1.inv[b]];
  return G1_COS_HALF_PERP[abInv] - G1_COS_HALF_PERP[a] * G1_COS_HALF_PERP[b];
}

// Reconstruct both parallel physical vectors G1_VEC (E_parallel) and perpendicular phason vectors
const G1_VEC = Array(G1.order);
const G1_VEC_PERP = Array(G1.order);
(function reconstructAperiodicSolderingFromCayleyTable() {
  const b0 = id_r, b1 = id_t, b2 = G1.evalWord([t_g1, r_g1]);
  // Parallel physical space E_parallel
  const n0 = Math.sqrt(dotCayleyG1(b0, b0));
  const d10 = dotCayleyG1(b1, b0) / n0;
  const n1 = Math.sqrt(dotCayleyG1(b1, b1) - d10 * d10);
  const d20 = dotCayleyG1(b2, b0) / n0;
  const d21 = (dotCayleyG1(b2, b1) - d20 * d10) / n1;
  const n2 = Math.sqrt(dotCayleyG1(b2, b2) - d20 * d20 - d21 * d21);

  // Perpendicular Galois phason space E_perp (sigma: sqrt(5) -> -sqrt(5))
  const pn0 = Math.sqrt(dotCayleyG1Perp(b0, b0));
  const pd10 = dotCayleyG1Perp(b1, b0) / pn0;
  const pn1 = Math.sqrt(dotCayleyG1Perp(b1, b1) - pd10 * pd10);
  const pd20 = dotCayleyG1Perp(b2, b0) / pn0;
  const pd21 = (dotCayleyG1Perp(b2, b1) - pd20 * pd10) / pn1;
  const pn2 = Math.sqrt(dotCayleyG1Perp(b2, b2) - pd20 * pd20 - pd21 * pd21);

  for (let a = 0; a < G1.order; a++) {
    const x = dotCayleyG1(a, b0) / n0;
    const y = (dotCayleyG1(a, b1) - x * d10) / n1;
    const z = (dotCayleyG1(a, b2) - x * d20 - y * d21) / n2;
    G1_VEC[a] = [x, y, z];

    const px = dotCayleyG1Perp(a, b0) / pn0;
    const py = (dotCayleyG1Perp(a, b1) - px * pd10) / pn1;
    const pz = (dotCayleyG1Perp(a, b2) - px * pd20 - py * pd21) / pn2;
    G1_VEC_PERP[a] = [px, py, pz];
  }
})();

// Precompute for every coset c1 in G_1 all exact 2-step causal diamond factorizations
const G1_TWO_STEP_DIAMONDS = Array.from({ length: G1.order }, () => []);
(function precomputeG1CausalDiamonds() {
  for (let a = 0; a < G1.order; a++) {
    const sa = G1_SHELL[a];
    if (sa !== 1 && sa !== 2 && sa !== 4) continue;
    for (let b = 0; b < G1.order; b++) {
      const sb = G1_SHELL[b];
      if (sb !== 1 && sb !== 2 && sb !== 4) continue;
      const prod = G1.mul[a][b];
      if ((sa === sb && sa === G1_SHELL[prod]) || (sa !== sb && G1_SHELL[prod] > 0)) {
        const pa = G1_VEC_PERP[a], pb = G1_VEC_PERP[b];
        const perpDrift2 =
          Math.pow(pa[0] - pb[0], 2) + Math.pow(pa[1] - pb[1], 2) + Math.pow(pa[2] - pb[2], 2);
        const windowWeight = Math.exp(-perpDrift2 / (PHI * PHI));
        G1_TWO_STEP_DIAMONDS[prod].push([a, b, windowWeight]);
      }
    }
  }
})();

// Exact 3D spatial slice of the 4D aperiodic 600-cell / 2I icosahedral cut-and-project quasicrystal
const G1_ICO_STAR_PAR = [];
const G1_ICO_STAR_PERP = [];
(function extractIcosahedralStarFromG1() {
  const seen = new Set();
  for (let c = 0; c < G1.order; c++) {
    if (G1_CLASS_NAME[c] !== "12_a" || seen.has(c)) continue;
    seen.add(c);
    seen.add(G1.inv[c]);
    const vp = G1_VEC[c], vq = G1_VEC_PERP[c];
    const np = Math.hypot(vp[0], vp[1], vp[2]);
    const nq = Math.hypot(vq[0], vq[1], vq[2]);
    G1_ICO_STAR_PAR.push([vp[0] / np, vp[1] / np, vp[2] / np]);
    G1_ICO_STAR_PERP.push([vq[0] / nq, vq[1] / nq, vq[2] / nq]);
  }
})();

const ICO_QUASICRYSTAL_CACHE = new Map();
function getIcosahedralQuasicrystalVertices(L) {
  const keyL = Math.round(L * 10);
  if (ICO_QUASICRYSTAL_CACHE.has(keyL)) return ICO_QUASICRYSTAL_CACHE.get(keyL);
  const spacing = 1.95;
  const rPerpSq = 1.55 * 1.55;
  const halfL = L * 0.5;
  const pad = spacing * 1.1;
  const visited = new Set(["0,0,0,0,0,0"]);
  const queue = [[0, 0, 0, 0, 0, 0]];
  const verts = [[halfL, halfL, halfL]];
  let head = 0;
  while (head < queue.length && verts.length < 4000) {
    const n = queue[head++];
    for (let k = 0; k < 6; k++) {
      for (const sgn of [1, -1]) {
        const nxt = n.slice();
        nxt[k] += sgn;
        const nKey = nxt.join(",");
        if (visited.has(nKey)) continue;
        visited.add(nKey);
        let qx = 0, qy = 0, qz = 0;
        for (let m = 0; m < 6; m++) {
          qx += nxt[m] * G1_ICO_STAR_PERP[m][0];
          qy += nxt[m] * G1_ICO_STAR_PERP[m][1];
          qz += nxt[m] * G1_ICO_STAR_PERP[m][2];
        }
        if (qx * qx + qy * qy + qz * qz > rPerpSq) continue;
        let px = halfL, py = halfL, pz = halfL;
        for (let m = 0; m < 6; m++) {
          px += nxt[m] * G1_ICO_STAR_PAR[m][0] * spacing;
          py += nxt[m] * G1_ICO_STAR_PAR[m][1] * spacing;
          pz += nxt[m] * G1_ICO_STAR_PAR[m][2] * spacing;
        }
        if (px < -pad || px > L + pad || py < -pad || py > L + pad || pz < -pad || pz > L + pad) continue;
        queue.push(nxt);
        if (px >= 0.25 && px <= L - 0.25 && py >= 0.25 && py <= L - 0.25 && pz >= 0.25 && pz <= L - 0.25) {
          verts.push([px, py, pz]);
        }
      }
    }
  }
  ICO_QUASICRYSTAL_CACHE.set(keyL, verts);
  return verts;
}

// Compute commutator subgroups [G_2, G_2] (order 216) and [G_3, G_3] (order 3) purely from G2.mul
const id_F = G2.evalWord([F_g2]);
const id_C = G2.evalWord([F_g2, F_g2]);
const id_P = G2.evalWord([P_g2]);
const id_Pi = G2.evalWord([Pi_g2]);
const id_uc = G2.evalWord(uc_word);
const id_vc = G2.evalWord([F_g2].concat(uc_word, [Fi_g2]));
const id_Pbar = G2.mul[id_P][id_vc];
const id_Pbar_C = G2.mul[id_C][id_Pbar];
const id_z2 = G2.mul[G2.mul[id_P][id_P]][id_P];
const id_z2i = G2.inv[id_z2]; // Antineutron central element z_2^-1 = P^-3
// Exact SU(2)_{W,L} weak-isospin quaternion subgroup Q_8 = {1, C, F_1^+-1, F_2^+-1, F_3^+-1} subset
const id_TW = G2.mul[G2.mul[id_uc][id_uc]][id_P]; // T_W = u_c^2 P with T_W^3 = P^3 = z_2
const id_F1 = id_F;                                // F_1 = F in Q_8 subset [G_2, G_2]
const id_F1i = G2.inv[id_F1];                      // F_1^-1 = F^3 = C F_1
const id_F2 = G2.conj(id_F, id_TW);                // F_2 = T_W F T_W^-1 in Q_8 subset [G_2, G_2]
const id_F3 = G2.conj(id_F, G2.inv[id_TW]);        // F_3 = T_W^-1 F T_W in Q_8 subset [G_2, G_2]
// Neutron & proton SU(2)_{W,L} color-singlet isospin doublet derived directly from u_C = F * d_C:
//   n = d_R * d_G * u_B = F_3 * P^3,  p = u_R * d_G * u_B = F * n = F_2 * P^3
const id_n_c2 = G2.mul[id_F3][id_z2];
const id_nbar_c2 = G2.inv[id_n_c2];
const id_p_c2 = G2.mul[id_F2][id_z2];
const id_pbar_c2 = G2.inv[id_p_c2];
const id_p_c2_C = G2.mul[id_C][id_p_c2];
const id_pbar_c2_C = G2.inv[id_p_c2_C];
// Chiral flavon-Higgs doublet element converting left-handed doublet e_L^- (F_1^-1, q_Y=0) to
const id_He_c2 = G2.mul[id_Pbar][id_F1];

const id_uf = G3.evalWord([uf_g3]);
const id_vf = G3.evalWord([vf_g3]);
const id_wf = G3.evalWord(wf_word);
const id_q = G4.evalWord([q_g4]);

const G2_AB = new Int32Array(G2.order);
const G2_CENTRAL_TRIALITY_LEN = new Int32Array(G2.order);
const G2_IS_COLOR_TRIPLET = new Uint8Array(G2.order);
const G3_AB_U = new Int32Array(G3.order);
const G3_AB_V = new Int32Array(G3.order);

(function buildAbelianizationFromCayleyTables() {
  // Pure Todd-Coxeter center Z(G_2) computed solely from G2.mul[z][g] === G2.mul[g][z]
  const isCenterG2 = new Uint8Array(G2.order);
  for (let z = 0; z < G2.order; z++) {
    let cent = 1;
    for (let g = 0; g < G2.order; g++) {
      if (G2.mul[z][g] !== G2.mul[g][z]) { cent = 0; break; }
    }
    isCenterG2[z] = cent;
  }
  // Central 3-step triality remainder word length l_{Z(G_2)}(c2) = G2.words[c2^3].length if c2^3 in
  for (let c2 = 0; c2 < G2.order; c2++) {
    const c2Cubed = G2.mul[G2.mul[c2][c2]][c2];
    G2_CENTRAL_TRIALITY_LEN[c2] = isCenterG2[c2Cubed] ? G2.words[c2Cubed].length : 0;
  }
  // [G_2, G_2] generated by all commutators a b a^-1 b^-1 in G2.mul
  const comm2 = new Set([0]);
  const q2 = [0];
  const gens2 = [];
  for (let a = 0; a < G2.order; a += 3) {
    for (let b = 0; b < G2.order; b += 7) {
      gens2.push(G2.mul[G2.mul[a][b]][G2.mul[G2.inv[a]][G2.inv[b]]]);
    }
  }
  while (q2.length > 0) {
    const cur = q2.pop();
    for (const g of gens2) {
      const nxt = G2.mul[cur][g];
      if (!comm2.has(nxt)) { comm2.add(nxt); q2.push(nxt); }
    }
  }
  for (let c = 0; c < G2.order; c++) {
    if (comm2.has(c)) G2_AB[c] = 0;
    else if (comm2.has(G2.mul[c][G2.inv[id_P]])) G2_AB[c] = 1;
    else G2_AB[c] = 2;
    if (
      G2_AB[c] !== 0 &&
      c !== id_Pbar && c !== G2.inv[id_Pbar] &&
      c !== id_Pbar_C && c !== G2.inv[id_Pbar_C] &&
      c !== id_He_c2 && c !== G2.inv[id_He_c2]
    ) {
      G2_IS_COLOR_TRIPLET[c] = 1;
    }
  }

  // G_3 / <w_f> = Z_3 x Z_3 purely from G3.mul
  for (let a = 0; a < 3; a++) {
    for (let b = 0; b < 3; b++) {
      for (let c = 0; c < 3; c++) {
        let el = 0;
        for (let i = 0; i < a; i++) el = G3.mul[el][id_uf];
        for (let i = 0; i < b; i++) el = G3.mul[el][id_vf];
        for (let i = 0; i < c; i++) el = G3.mul[el][id_wf];
        G3_AB_U[el] = a;
        G3_AB_V[el] = b;
      }
    }
  }
})();

function kirchhoffCurrent(g) {
  return [G2_AB[g[1]], G3_AB_U[g[2]], G3_AB_V[g[2]], g[3]];
}

// 3. SINGLE-ANCHOR MASS DERIVATION FROM M_Z = 91.1876 GeV & G_* GROUP ORDERS
const M_Z_ANCHOR_GEV = 91.1876;

// Build the normal color Heisenberg subgroup H_c = <u_c, v_c> and up-type quark cosets F*P*H_c U (F*P*H_c)^-1
const G2_IS_IN_HC = new Uint8Array(G2.order);
const G2_IS_UP_QUARK = new Uint8Array(G2.order);
(function buildColorHeisenbergSubgroupFromCayley() {
  const q = [0];
  G2_IS_IN_HC[0] = 1;
  while (q.length > 0) {
    const cur = q.pop();
    for (const gen of [id_uc, id_vc]) {
      const nxt = G2.mul[cur][gen];
      if (!G2_IS_IN_HC[nxt]) { G2_IS_IN_HC[nxt] = 1; q.push(nxt); }
    }
  }
  const fp = G2.mul[id_F][id_P];
  const fip = G2.mul[id_F1i][id_P];
  for (let h = 0; h < G2.order; h++) {
    if (!G2_IS_IN_HC[h]) continue;
    for (const base of [fp, fip]) {
      const x = G2.mul[base][h];
      G2_IS_UP_QUARK[x] = 1;
      G2_IS_UP_QUARK[G2.inv[x]] = 1;
    }
  }
})();

const GSTAR_DERIVED_SCALES = (function deriveScalesFromMZAndGStarOrders() {
  const ordG1 = G1.order; // 120
  const ordG2 = G2.order; // 648
  const ordG3 = G3.order; // 27
  const ordG4 = G4.order; // 3
  const ordZG1 = 2;       // |Z(2I)| = |{1, z_1}| = 2
  const ordA5 = ordG1 / ordZG1; // |A_5| = 60
  let ordHc = 0;
  for (let i = 0; i < ordG2; i++) if (G2_IS_IN_HC[i]) ordHc++; // 27
  const ord2TW = ordG2 / ordHc; // |2T_W| = 24
  const ordG2ab = 3; // |G_2 / [G_2, G_2]| = 3
  const ordG3ab = 9; // |G_3 / [G_3, G_3]| = 9
  const ordGcoreAb = ordG2ab * ordG3ab; // 27
  const ordGcore = ordG1 * ordG2 * ordG3; // 2,099,520
  const ordGstar = ordGcore * ordG4; // 6,298,560

  // 1. Plancherel hierarchy thresholds from M_Z and group orders
  const M_A0 = M_Z_ANCHOR_GEV * ordGcoreAb; // 27 * M_Z = 2462.065 GeV (= M_DM)
  const M_fl = M_A0 * ordGcore;
  const Lambda_UV = (M_Z_ANCHOR_GEV * ordGcore * ordGstar) / ord2TW;

  // 2. Unification coupling alpha_U^-1 = (|G_1| - |G_4| - 1) / |G_4| = 116 / 3 and 3-stage 1-loop RGE
  const alpha_U_inv = (ordG1 - ordG4 - 1) / ordG4;
  const ln_fl_lam = Math.log(Lambda_UV / M_fl);
  const ln_a0_fl = Math.log(M_fl / M_A0);
  const ln_mz_a0 = Math.log(M_A0 / M_Z_ANCHOR_GEV);
  const twoPi = 2.0 * Math.PI;

  const a1_inv_MZ = alpha_U_inv + (7.0 * ln_fl_lam + 4.2 * ln_a0_fl + 4.1 * ln_mz_a0) / twoPi;
  const a2_inv_MZ = alpha_U_inv + (0.0 * ln_fl_lam - 3.0 * ln_a0_fl - (19.0 / 6.0) * ln_mz_a0) / twoPi;
  const a3_inv_MZ = alpha_U_inv + (-7.0 * (ln_fl_lam + ln_a0_fl + ln_mz_a0)) / twoPi;

  const alpha_em_inv_MZ = (5.0 / 3.0) * a1_inv_MZ + a2_inv_MZ;
  const sin2_tw_MZ = a2_inv_MZ / alpha_em_inv_MZ;
  const cos2_tw_MZ = 1.0 - sin2_tw_MZ;

  // 3. Electroweak VEV v_ew, W mass M_W, Top mass m_t, Bottom mass m_b, 1-loop WIMP splitting
  const e_sq = (4.0 * Math.PI) / alpha_em_inv_MZ;
  const g2_sq = e_sq / sin2_tw_MZ;
  const gy_sq = e_sq / cos2_tw_MZ;
  const v_ew = (2.0 * M_Z_ANCHOR_GEV) / Math.sqrt(g2_sq + gy_sq);
  const M_W = M_Z_ANCHOR_GEV * Math.sqrt(cos2_tw_MZ);
  const tanBeta = ordA5; // |A_5| = 60
  const cos2Beta = (1.0 - tanBeta * tanBeta) / (1.0 + tanBeta * tanBeta);
  const M_Hpm = Math.hypot(M_A0, M_W);
  const M_H0 = Math.hypot(M_A0, M_Z_ANCHOR_GEV * cos2Beta);
  const alpha_2 = 1.0 / a2_inv_MZ;
  const deltaM_DM = 0.5 * alpha_2 * (M_W - cos2_tw_MZ * M_Z_ANCHOR_GEV)
    - (alpha_2 * M_W * M_W / (4.0 * Math.PI * M_A0)) * (1.0 - (cos2_tw_MZ * cos2_tw_MZ) / Math.pow(M_W / M_Z_ANCHOR_GEV, 2));
  const M_DM_pm = M_A0 + deltaM_DM;
  const m_t = v_ew / Math.sqrt(ordZG1);
  const m_b = m_t / ordA5;

  // 3b. Light SM Higgs mass m_h0 from Paper I 2-loop quartic criticality lambda(M_fl) = 0
  const b3_abs = 7.0;
  const a3_inv_mt = a3_inv_MZ + (b3_abs * Math.log(m_t / M_Z_ANCHOR_GEV)) / twoPi;
  const m_h0 = (() => {
    const c1 = 1.0 / (16.0 * Math.PI * Math.PI);
    const c2r = c1 * c1;
    const gY_mz = Math.sqrt(gy_sq), g2_mz = Math.sqrt(g2_sq);
    const g3_mt = Math.sqrt((4.0 * Math.PI) / a3_inv_mt);
    const dt0 = Math.log(m_t / M_Z_ANCHOR_GEV);
    const gY0 = gY_mz + c1 * (41.0 / 6.0) * Math.pow(gY_mz, 3) * dt0;
    const g20 = g2_mz + c1 * (-19.0 / 6.0) * Math.pow(g2_mz, 3) * dt0;
    const yt0 = (Math.sqrt(2.0) * m_t / v_ew) * (1.0 - 4.0 / (3.0 * Math.PI * a3_inv_mt));
    const tMax = Math.log(M_fl / m_t);
    const nSteps = 400, dt = tMax / nSteps;
    const evalLambdaAtMfl = (mH) => {
      let lam = (mH * mH) / (2.0 * v_ew * v_ew);
      let yt = yt0, g3 = g3_mt, g2 = g20, gY = gY0;
      for (let s = 0; s < nSteps; s++) {
        const b_gY = c1 * (41.0 / 6.0) * gY * gY * gY;
        const b_g2 = c1 * (-19.0 / 6.0) * g2 * g2 * g2;
        const b_g3 = c1 * (-7.0) * g3 * g3 * g3 + c2r * (-26.0 * Math.pow(g3, 5));
        const b_yt = c1 * yt * (4.5 * yt * yt - 8.0 * g3 * g3 - 2.25 * g2 * g2 - (17.0 / 12.0) * gY * gY)
          + c2r * yt * (-12.0 * Math.pow(yt, 4) + 36.0 * g3 * g3 * yt * yt - 108.0 * Math.pow(g3, 4));
        const b_lam1 = 24.0 * lam * lam + 12.0 * lam * yt * yt - 6.0 * Math.pow(yt, 4)
          - 3.0 * lam * (3.0 * g2 * g2 + gY * gY)
          + (3.0 / 8.0) * (2.0 * Math.pow(g2, 4) + Math.pow(g2 * g2 + gY * gY, 2));
        const b_lam2 = 30.0 * Math.pow(yt, 6) - 32.0 * g3 * g3 * Math.pow(yt, 4)
          - 3.0 * lam * Math.pow(yt, 4) + 80.0 * g3 * g3 * lam * yt * yt;
        gY += b_gY * dt; g2 += b_g2 * dt; g3 += b_g3 * dt; yt += b_yt * dt;
        lam += (c1 * b_lam1 + c2r * b_lam2) * dt;
      }
      return lam;
    };
    let lo = 100.0, hi = 150.0;
    for (let i = 0; i < 40; i++) {
      const mid = 0.5 * (lo + hi);
      if (evalLambdaAtMfl(mid) > 0.0) hi = mid; else lo = mid;
    }
    return 0.5 * (lo + hi);
  })();

  // 4. 2-step diamond b/tau ratio R_{d/e} = (alpha_U^-1 / alpha_3^-1(M_Z))^(4/11) and Koide/Brannen
  const R_de = Math.pow(alpha_U_inv / a3_inv_MZ, 4.0 / 11.0);
  const m_tau = m_b / R_de;
  const delta_e = 2.0 / ordG3ab;
  const koideVals = [0, 1, 2]
    .map(k => Math.pow(1.0 + Math.sqrt(2.0) * Math.cos(delta_e + (twoPi * k) / 3.0), 2))
    .sort((a, b) => a - b);
  const m_mu = m_tau * (koideVals[1] / koideVals[2]);
  const m_e = m_tau * (koideVals[0] / koideVals[2]);

  const m_s = (m_b / ordG4) * (koideVals[1] / koideVals[2]);
  const m_d = (m_b * ordG4) * (koideVals[0] / koideVals[2]);
  const m_c = m_t * Math.pow(koideVals[1] / koideVals[2], 2);
  const m_u = (m_c / ordG4) * (koideVals[0] / koideVals[1]);
  const m_nu3 = (v_ew * v_ew) / (M_Z_ANCHOR_GEV * ordGcore * ordGstar);
  // Paper I Eq. (6): Brannen/Koide neutrino masses shifted by one 2T_W phase quantum delta_nu = 2/9 + 2*pi/|2T_W|
  const delta_nu = delta_e + twoPi / ord2TW;
  const nuVals = [0, 1, 2]
    .map(k => Math.pow(1.0 + Math.sqrt(2.0) * Math.cos(delta_nu + (twoPi * k) / 3.0), 2))
    .sort((a, b) => a - b);
  const m_nu1 = m_nu3 * (nuVals[0] / nuVals[2]);
  const m_nu2 = m_nu3 * (nuVals[1] / nuVals[2]);

  // 5. 1-loop QCD dimensional transmutation Lambda_QCD and leading-order constituent hadron mass estimates
  // (Paper I Section 7.1 marks first-principles non-perturbative QCD m_p / M_Z as an open problem.)
  const a3_inv_mb = a3_inv_mt - ((23.0 / 3.0) * Math.log(m_t / m_b)) / twoPi;
  const a3_inv_mc = a3_inv_mb - ((25.0 / 3.0) * Math.log(m_b / m_c)) / twoPi;
  const Lambda_QCD = m_c * Math.exp(-(twoPi / ordG3ab) * a3_inv_mc);
  const m_proton = b3_abs * Lambda_QCD + (2.0 * m_u + m_d);
  const m_neutron = b3_abs * Lambda_QCD + (m_u + 2.0 * m_d);
  const m_pion = Lambda_QCD + (m_u + m_d);
  const m_kaon = m_pion * Math.sqrt((m_s + m_d) / (m_u + m_d));

  return {
    M_Z: M_Z_ANCHOR_GEV,
    M_W,
    m_h0,
    M_A0,
    M_Hpm,
    M_H0,
    M_DM: M_A0,
    M_DM_pm,
    Lambda_QCD,
    m_proton,
    m_neutron,
    m_pion,
    m_kaon,
    leptonGenMassGeV: [m_e, m_mu, m_tau],
    upQuarkGenMassGeV: [m_u, m_c, m_t],
    downQuarkGenMassGeV: [m_d, m_s, m_b],
    neutrinoGenMassGeV: [m_nu1, m_nu2, m_nu3]
  };
})();

// Derive rest mass m(h) in GeV of any state strictly from its 4-tuple h = [c1, c2, c3, c4] in G_*.
function deriveMassGeVFromGStarTuple(tuple) {
  const [c1, c2, c3, c4] = tuple;
  const sh1 = G1_SHELL[c1];

  // 1. Null Shell 4 (c1 in 30_a, ds^2(c1) = 0, c3 = 0, c4 = 0):
  if (sh1 === 4 && c3 === 0 && c4 === 0) {
    // Graviton (c2 = 0), Photon (c2 = C = F^2), and the 8 Gluons (c2 in H_c = <u_c, v_c>)
    if (c2 === 0 || c2 === id_C || G2_IS_IN_HC[c2]) return 0.0;
    // Broken electroweak generators in Q_8 subset [G_2, G_2] (Y = q_Y = 0):
    if (c2 === id_F3 || c2 === G2.inv[id_F3]) return GSTAR_DERIVED_SCALES.M_Z;
    return GSTAR_DERIVED_SCALES.M_W;
  }

  // 2. Color-singlet 3-quark baryons (n = d_R d_G u_B = F_3 * P^3, p = u_R d_G u_B = F_2 * P^3):
  if (c3 === 0 && c4 === 0 && (c2 === id_n_c2 || c2 === id_nbar_c2)) {
    return GSTAR_DERIVED_SCALES.m_neutron;
  }
  if (c3 === 0 && c4 === 0 && (c2 === id_p_c2 || c2 === id_pbar_c2 || c2 === id_p_c2_C || c2 === id_pbar_c2_C)) {
    return GSTAR_DERIVED_SCALES.m_proton;
  }

  // 2b. Color-singlet quark-antiquark pseudoscalar mesons on Shell 2 (c2 in {1, F, F^-1}, c4 = 0):
  if (sh1 === 2 && c4 === 0 && (c2 === 0 || c2 === id_F1 || c2 === id_F1i)) {
    return c3 === 0 ? GSTAR_DERIVED_SCALES.m_pion : GSTAR_DERIVED_SCALES.m_kaon;
  }

  // 3. Rest-frame Shell 0 scalars (c1 in {1, z_1} = Z(G_1)):
  if (sh1 === 0) {
    if (c1 === 0 && c2 === 0 && c3 === 0 && c4 === 0) return GSTAR_DERIVED_SCALES.m_h0;
    if (c1 === id_z1 && c2 === 0 && c3 === 0 && c4 === 0) return GSTAR_DERIVED_SCALES.M_H0;
    if (c1 === id_z1 && c2 === id_C && c3 === 0 && c4 === 0) return GSTAR_DERIVED_SCALES.M_A0;
    if (c1 === 0 && (c2 === id_F1 || c2 === id_F1i) && c3 === 0 && c4 === 0) return GSTAR_DERIVED_SCALES.M_Hpm;
    if (c1 === id_z1 && (c2 === id_F3 || c2 === G2.inv[id_F3]) && c3 === 0 && c4 === 0) {
      return GSTAR_DERIVED_SCALES.M_DM;
    }
    if (c1 === id_z1 && (c2 === id_F1 || c2 === id_F1i) && c3 === 0 && c4 === 0) {
      return GSTAR_DERIVED_SCALES.M_DM_pm;
    }
    return GSTAR_DERIVED_SCALES.M_A0;
  }

  // 4. Timelike Spin-1/2 Fermions on Shells 1 & 2:
  const uExp = G3_AB_U[c3];
  const vExp = G3_AB_V[c3];
  // Distinguish Gen 2 (u_f v_f or (u_f v_f)^-1, where uExp === vExp) from Gen 3 (u_f v_f^2, where uExp != vExp)
  const genIdx = vExp === 0 ? 0 : (uExp === vExp ? 1 : 2);

  if (c2 === 0) {
    return GSTAR_DERIVED_SCALES.neutrinoGenMassGeV[genIdx];
  }
  if (G2_IS_COLOR_TRIPLET[c2]) {
    return G2_IS_UP_QUARK[c2]
      ? GSTAR_DERIVED_SCALES.upQuarkGenMassGeV[genIdx]
      : GSTAR_DERIVED_SCALES.downQuarkGenMassGeV[genIdx];
  }
  return GSTAR_DERIVED_SCALES.leptonGenMassGeV[genIdx];
}

// Exact 2I = G_1 irreducible spin characters (Paper V Theorem 2.3):
//   spin 0 (2I[0], 1_+1): chi_0(g) = 1
//   spin 1/2 (2I[1], 2_-1): chi_1(g) = 2 * cos(theta/2)
//   spin 1 (2I[3], 3_+1): chi_3(g) = chi_1(g)^2 - 1
//   spin 2 (2I[7], 5_+1): chi_7(g) = chi_3(g)^2 - chi_3(g) - 1
const CHI_2I = {
  0: Float64Array.from({ length: G1.order }, () => 1.0),
  1: Float64Array.from({ length: G1.order }, (_, g) => 2.0 * G1_COS_HALF[g]),
  2: Float64Array.from({ length: G1.order }, (_, g) => {
    const c = 2.0 * G1_COS_HALF[g];
    return c * c - 1.0;
  }),
  4: Float64Array.from({ length: G1.order }, (_, g) => {
    const c = 2.0 * G1_COS_HALF[g];
    const v = c * c - 1.0;
    return v * v - v - 1.0;
  })
};

// Exact Paper V Frobenius vertex intertwiner multiplicity N_{2I}(in -> out) in Z_{>= 0}:
function intertwiner2I(inSpins2, outSpins2) {
  let sum = 0.0;
  for (let g = 0; g < G1.order; g++) {
    let prod = 1.0;
    for (let i = 0; i < inSpins2.length; i++) prod *= CHI_2I[inSpins2[i]][g];
    for (let j = 0; j < outSpins2.length; j++) prod *= CHI_2I[outSpins2[j]][g];
    sum += prod;
  }
  return Math.round(sum / G1.order);
}

function deriveSpin2FromGStarTuple(tuple, baryon, lepton) {
  const [c1, c2, c3, c4] = tuple;
  if (G1_SHELL[c1] === 4) {
    return (c2 === 0 && c3 === 0 && c4 === 0) ? 4 : 2;
  }
  if ((Math.round(Math.abs(baryon * 3 + lepton)) % 2) === 1) {
    return 1;
  }
  return 0;
}

function makeParticleSpecies(spec) {
  const baseTuple = [spec.c1, spec.c2, spec.c3, spec.c4];
  const orbitG1 = spec.orbitG1 || G1.conjClass(spec.c1);
  const t3L = spec.t3L ?? 0, yCharge = spec.yCharge ?? 0;
  const baryon = spec.baryon ?? 0, lepton = spec.lepton ?? 0;
  const qEm = t3L + yCharge, qEm3 = Math.round(qEm * 3);
  const bl3 = Math.round((baryon - lepton) * 3);
  const spin2 = spec.spin2 ?? deriveSpin2FromGStarTuple(baseTuple, baryon, lepton);
  const sp = {
    id: spec.id,
    c1: spec.c1, c2: spec.c2, c3: spec.c3, c4: spec.c4,
    isCustom: Boolean(spec.isCustom),
    isUncataloged: Boolean(spec.isUncataloged),
    customPos: spec.customPos || null,
    t3L, yCharge, qEm, qEm3, baryon, lepton, bl3, spin2,
    restMassGeV: deriveMassGeVFromGStarTuple(baseTuple),
    baseTuple, orbitG1, orbitSet: new Set(orbitG1),
    order: orderGStar(baseTuple)
  };
  return typeof enrichSpeciesDisplay === "function" ? enrichSpeciesDisplay(sp, spec) : sp;
}

function spDef(id, c1, c2, c3, c4, t3L, yCharge, baryon, lepton, orbitG1) {
  return makeParticleSpecies({ id, c1, c2, c3, c4, t3L, yCharge, baryon, lepton, orbitG1 });
}

function sliderToEnergyGeV(sp, sliderVal) {
  const u = Math.max(0, Math.min(100, Number(sliderVal))) / 100;
  const m0 = sp.restMassGeV;
  const eMax = 50 * M_Z_ANCHOR_GEV;
  if (m0 > 0) {
    if (u <= 0.005) return m0;
    // Map u in (0, 1] logarithmically from m_0 up to eMax so E(u) / m_0 is 100% independent of
    return m0 * Math.pow(eMax / m0, u);
  }
  // Massless particle (m_0 = 0): sweep beam energy from the G_*-derived electron mass scale m_e up to eMax
  const eMin = GSTAR_DERIVED_SCALES.leptonGenMassGeV[0];
  return eMin * Math.pow(eMax / eMin, u);
}

function computeBeamKinematics(sp, sliderVal) {
  const energyGeV = sliderToEnergyGeV(sp, sliderVal);
  const m0 = sp.restMassGeV;
  if (m0 <= 0) {
    // Massless gauge boson / graviton: speed is locked at v = 1.000 c regardless of beam energy!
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

// 230 cataloged species defined purely by (c1, c2, c3, c4) in G_* (each with a single pure G_1 conjugacy class)
// and Wedderburn Cartan charges (T3L, Y, B, L).
const C2_D_R = G2.mul[id_P][id_uc];
const C2_D_G = id_P;
const C2_D_B = G2.mul[id_P][G2.mul[id_uc][id_uc]];
const C2_U_R = G2.mul[id_F][C2_D_R];
const C2_U_G = G2.mul[id_F][C2_D_G];
const C2_U_B = G2.mul[id_F][C2_D_B];
const C3_GEN1 = id_uf;
const C3_GEN2 = G3.mul[id_uf][id_vf];
const C3_GEN3 = G3.mul[id_uf][G3.mul[id_vf][id_vf]];
const C3_GEN1_INV = G3.inv[C3_GEN1];
const C3_GEN2_INV = G3.inv[C3_GEN2];
const C3_GEN3_INV = G3.inv[C3_GEN3];
const C2_UC2 = G2.mul[id_uc][id_uc];
const C2_VC2 = G2.mul[id_vc][id_vc];

function chargedLeptonGen(baseId, plusId, c3, c3Prev) {
  const c3i = G3.inv[c3];
  const qi = G4.inv[id_q];
  const c1R = G1.mul[id_z1][id_t];
  const c3R = G3.mul[id_vf][c3Prev];
  const c3Ri = G3.inv[c3R];
  const c1Lb = G1.mul[id_z1][id_s];
  const c2Lb = G2.mul[id_C][id_F1i];
  const c1Rb = G1.mul[G1.inv[id_r]][c1R];
  return {
    [baseId]: spDef(baseId, id_t, id_F1i, c3, id_q, -0.5, -0.5, 0, 1),
    [plusId]: spDef(plusId, id_ti, id_F1, c3i, qi, 0.5, 0.5, 0, -1),
    [`${baseId}_R`]: spDef(`${baseId}_R`, c1R, id_Pbar, c3R, qi, 0, -1, 0, 1),
    [`${plusId}_L`]: spDef(`${plusId}_L`, G1.inv[c1R], G2.inv[id_Pbar], c3Ri, id_q, 0, 1, 0, -1),
    [`${baseId}_boosted`]: spDef(`${baseId}_boosted`, c1Lb, c2Lb, c3, id_q, -0.5, -0.5, 0, 1),
    [`${plusId}_boosted`]: spDef(`${plusId}_boosted`, G1.inv[c1Lb], G2.inv[c2Lb], c3i, qi, 0.5, 0.5, 0, -1),
    [`${baseId}_R_boosted`]: spDef(`${baseId}_R_boosted`, c1Rb, id_Pbar_C, c3R, qi, 0, -1, 0, 1),
    [`${plusId}_L_boosted`]: spDef(`${plusId}_L_boosted`, G1.inv[c1Rb], G2.inv[id_Pbar_C], c3Ri, id_q, 0, 1, 0, -1)
  };
}

function neutrinoGen(baseId, c3, c3Prev) {
  const c3i = G3.inv[c3];
  const qi = G4.inv[id_q];
  const c1R = G1.mul[id_z1][id_t];
  const c3R = G3.mul[id_vf][c3Prev];
  const c3Ri = G3.inv[c3R];
  const c1Rb = G1.mul[G1.inv[id_r]][c1R];
  return {
    [baseId]: spDef(baseId, id_t, 0, c3, id_q, 0.5, -0.5, 0, 1),
    [`anti_${baseId}`]: spDef(`anti_${baseId}`, id_ti, 0, c3i, qi, -0.5, 0.5, 0, -1),
    [`${baseId}_R`]: spDef(`${baseId}_R`, c1R, 0, c3R, qi, 0, 0, 0, 1),
    [`anti_${baseId}_L`]: spDef(`anti_${baseId}_L`, G1.inv[c1R], 0, c3Ri, id_q, 0, 0, 0, -1),
    [`${baseId}_boosted`]: spDef(`${baseId}_boosted`, id_s, 0, c3, id_q, 0.5, -0.5, 0, 1),
    [`anti_${baseId}_boosted`]: spDef(`anti_${baseId}_boosted`, G1.inv[id_s], 0, c3i, qi, -0.5, 0.5, 0, -1),
    [`${baseId}_R_boosted`]: spDef(`${baseId}_R_boosted`, c1Rb, 0, c3R, qi, 0, 0, 0, 1),
    [`anti_${baseId}_L_boosted`]: spDef(`anti_${baseId}_L_boosted`, G1.inv[c1Rb], 0, c3Ri, id_q, 0, 0, 0, -1)
  };
}

function quarkFlavor(flav, c3, c3Prev, t3L) {
  const c3i = G3.inv[c3];
  const qi = G4.inv[id_q];
  const c3R = G3.mul[id_vf][c3Prev];
  const c3Ri = G3.inv[c3R];
  const yR = t3L > 0 ? 2 / 3 : -1 / 3;
  const cols = t3L > 0 ? [["R", C2_U_R, id_t], ["G", C2_U_G, id_ti], ["B", C2_U_B, id_t]]
    : [["R", C2_D_R, id_t], ["G", C2_D_G, id_ti], ["B", C2_D_B, id_t]];
  const out = {};
  const addBlock = (qSuf, aqSuf, c1Fn, c2Fn, fc3, fc3i, fc4, fc4i, fT3, fY) => {
    for (const [col, c2Base, c1Base] of cols) {
      const c1 = c1Fn(c1Base), c2 = c2Fn(c2Base);
      out[`quark_${flav}${col}${qSuf}`] = spDef(`quark_${flav}${col}${qSuf}`, c1, c2, fc3, fc4, fT3, fY, 1 / 3, 0);
      out[`antiquark_${flav}${col}${aqSuf}`] = spDef(`antiquark_${flav}${col}${aqSuf}`, G1.inv[c1], G2.inv[c2], fc3i, fc4i, -fT3, -fY, -1 / 3, 0);
    }
  };
  const c1LbFn = (c1) => (c1 === id_t ? G1.mul[G1.inv[id_r]][id_t] : id_s);
  const c1RbFn = (c1) => G1.mul[id_z1][c1LbFn(c1)];
  addBlock("", "", (c1) => c1, (c2) => c2, c3, c3i, id_q, qi, t3L, 1 / 6);
  addBlock("_R", "_L", (c1) => G1.mul[id_z1][c1], (c2) => c2, c3R, c3Ri, qi, id_q, 0, yR);
  addBlock("_boosted", "_boosted", c1LbFn, (c2) => G2.mul[id_C][c2], c3, c3i, id_q, qi, t3L, 1 / 6);
  addBlock("_R_boosted", "_L_boosted", c1RbFn, (c2) => G2.mul[id_C][c2], c3R, c3Ri, qi, id_q, 0, yR);
  return out;
}

const PARTICLE_DICTIONARY = {
  // Gauge bosons: photon, 8-gluon QCD color octet, weak bosons
  photon: spDef("photon", id_r, id_C, 0, 0, 0, 0, 0, 0),
  gluon_10: spDef("gluon_10", id_r, id_uc, 0, 0, 0, 0, 0, 0),
  gluon_20: spDef("gluon_20", id_r, C2_UC2, 0, 0, 0, 0, 0, 0),
  gluon_01: spDef("gluon_01", id_r, id_vc, 0, 0, 0, 0, 0, 0),
  gluon_02: spDef("gluon_02", id_r, C2_VC2, 0, 0, 0, 0, 0, 0),
  gluon_11: spDef("gluon_11", id_r, G2.mul[id_uc][id_vc], 0, 0, 0, 0, 0, 0),
  gluon_22: spDef("gluon_22", id_r, G2.mul[C2_UC2][C2_VC2], 0, 0, 0, 0, 0, 0),
  gluon_12: spDef("gluon_12", id_r, G2.mul[id_uc][C2_VC2], 0, 0, 0, 0, 0, 0),
  gluon_21: spDef("gluon_21", id_r, G2.mul[C2_UC2][id_vc], 0, 0, 0, 0, 0, 0),
  w_plus: spDef("w_plus", id_r, id_F1, 0, 0, 1, 0, 0, 0),
  w_minus: spDef("w_minus", id_r, id_F1i, 0, 0, -1, 0, 0, 0),
  z_boson: spDef("z_boson", id_r, id_F3, 0, 0, 0, 0, 0, 0),
  // Charged leptons (Gen I, II, III: full CPT x chirality x Shell-2 closure = 24 states)
  ...chargedLeptonGen("electron", "positron", C3_GEN1, C3_GEN3),
  ...chargedLeptonGen("muon", "muon_plus", C3_GEN2, C3_GEN1),
  ...chargedLeptonGen("tau", "tau_plus", C3_GEN3, C3_GEN2),
  // Neutrinos (Gen I, II, III: full CPT x chirality x Shell-2 closure = 24 states)
  ...neutrinoGen("nu_e", C3_GEN1, C3_GEN3),
  ...neutrinoGen("nu_mu", C3_GEN2, C3_GEN1),
  ...neutrinoGen("nu_tau", C3_GEN3, C3_GEN2),
  // Quarks & antiquarks (6 flavors x 3 colors x CPT x chirality x Shell-2 = 144 states; u_C = F * d_C)
  ...quarkFlavor("u", C3_GEN1, C3_GEN3, 0.5),
  ...quarkFlavor("d", C3_GEN1, C3_GEN3, -0.5),
  ...quarkFlavor("c", C3_GEN2, C3_GEN1, 0.5),
  ...quarkFlavor("s", C3_GEN2, C3_GEN1, -0.5),
  ...quarkFlavor("t", C3_GEN3, C3_GEN2, 0.5),
  ...quarkFlavor("b", C3_GEN3, C3_GEN2, -0.5),
  // Composite hadrons (nucleons: n = d_R d_G u_B, p = u_R d_G u_B = F * n on Shell 1 + Shell 2 boosted; pions & kaons)
  proton: spDef("proton", id_t, id_p_c2, 0, 0, 0.5, 0.5, 1, 0),
  antiproton: spDef("antiproton", id_ti, id_pbar_c2, 0, 0, -0.5, -0.5, -1, 0),
  proton_boosted: spDef("proton_boosted", G1.mul[G1.inv[id_r]][id_t], id_p_c2_C, 0, 0, 0.5, 0.5, 1, 0),
  antiproton_boosted: spDef("antiproton_boosted", G1.inv[G1.mul[G1.inv[id_r]][id_t]], id_pbar_c2_C, 0, 0, -0.5, -0.5, -1, 0),
  neutron: spDef("neutron", id_t, id_n_c2, 0, 0, -0.5, 0.5, 1, 0),
  antineutron: spDef("antineutron", id_ti, id_nbar_c2, 0, 0, 0.5, -0.5, -1, 0),
  neutron_boosted: spDef("neutron_boosted", G1.mul[G1.inv[id_r]][id_t], id_n_c2, 0, 0, -0.5, 0.5, 1, 0),
  antineutron_boosted: spDef("antineutron_boosted", G1.inv[G1.mul[G1.inv[id_r]][id_t]], id_nbar_c2, 0, 0, 0.5, -0.5, -1, 0),
  pion_plus: spDef("pion_plus", G1.mul[id_z1][id_s], id_F1, 0, 0, 1, 0, 0, 0),
  pion_minus: spDef("pion_minus", G1.inv[G1.mul[id_z1][id_s]], id_F1i, 0, 0, -1, 0, 0, 0),
  pion_0: spDef("pion_0", G1.mul[id_z1][id_s], 0, 0, 0, 0, 0, 0, 0),
  kaon_plus: spDef("kaon_plus", G1.mul[id_z1][id_s], id_F1, G3.mul[C3_GEN1][C3_GEN2_INV], 0, 1, 0, 0, 0),
  kaon_minus: spDef("kaon_minus", G1.inv[G1.mul[id_z1][id_s]], id_F1i, G3.mul[C3_GEN2][C3_GEN1_INV], 0, -1, 0, 0, 0),
  kaon_0: spDef("kaon_0", G1.mul[id_z1][id_s], 0, G3.mul[C3_GEN1][C3_GEN2_INV], 0, 0, 0, 0, 0),
  antikaon_0: spDef("antikaon_0", G1.inv[G1.mul[id_z1][id_s]], 0, G3.mul[C3_GEN2][C3_GEN1_INV], 0, 0, 0, 0, 0),
  // Higgs / Type-II 2HDM sector (with CPT conjugate H_e^dagger = H_e^-1; A^0 carries CP involution F^2)
  higgs_00: spDef("higgs_00", 0, 0, 0, 0, 0, 0, 0, 0),
  higgs_01: spDef("higgs_01", id_z1, id_He_c2, id_vf, id_q, 0.5, -0.5, 0, 0),
  higgs_01_bar: spDef("higgs_01_bar", id_z1, G2.inv[id_He_c2], G3.inv[id_vf], G4.inv[id_q], -0.5, 0.5, 0, 0),
  heavy_higgs_A0: spDef("heavy_higgs_A0", id_z1, id_C, 0, 0, 0, 0, 0, 0),
  heavy_higgs_H0: spDef("heavy_higgs_H0", id_z1, 0, 0, 0, 0, 0, 0, 0),
  heavy_higgs_plus: spDef("heavy_higgs_plus", 0, id_F1, 0, 0, 0.5, 0.5, 0, 0),
  heavy_higgs_minus: spDef("heavy_higgs_minus", 0, id_F1i, 0, 0, -0.5, -0.5, 0, 0),
  // WIMP dark matter real weak triplet (all 3 spin-0 scalars on Shell 0) & graviton
  wimp_0: spDef("wimp_0", id_z1, id_F3, 0, 0, 0, 0, 0, 0),
  wimp_plus: spDef("wimp_plus", id_z1, id_F1, 0, 0, 1, 0, 0, 0),
  wimp_minus: spDef("wimp_minus", id_z1, id_F1i, 0, 0, -1, 0, 0, 0),
  graviton: spDef("graviton", id_r, 0, 0, 0, 0, 0, 0, 0)
};

const ALL_SPECIES_LIST = Object.values(PARTICLE_DICTIONARY);

// Full 24-element G_2 gluon color-octet conjugacy class H_c \ Z(G_2) = Conj_{G_2}(u_c):
// 8 projective color-octet directions (a,b) in F_3^2 \ {(0,0)} x 3 central phases z_2^c (c = 0,1,2).
// NON_GLUON_SPECIES_LIST lets every factorization loop handle non-gluons and the 24-element gluon
// conjugacy class cleanly without special-casing or duplicating across gluon basis entries.
for (const gId of ["gluon_10", "gluon_01", "gluon_11", "gluon_20", "gluon_02", "gluon_12", "gluon_21", "gluon_22"]) {
  PARTICLE_DICTIONARY[gId].isGluon = true;
}
const NON_GLUON_SPECIES_LIST = ALL_SPECIES_LIST.filter(sp => !sp.isGluon);
const GLUON_OCTET_BY_C2 = new Map();
const GLUON_OCTET_C2_LIST = [];
(function buildGluonOctetOrbit() {
  for (let a = 0; a < 3; a++) {
    for (let b = 0; b < 3; b++) {
      if (a === 0 && b === 0) continue;
      for (let c = 0; c < 3; c++) {
        let e = 0;
        for (let i = 0; i < a; i++) e = G2.mul[e][id_uc];
        for (let i = 0; i < b; i++) e = G2.mul[e][id_vc];
        for (let i = 0; i < c; i++) e = G2.mul[e][id_z2];
        let sp = c === 0 ? (PARTICLE_DICTIONARY[`gluon_${a}${b}`] || null) : null;
        if (!sp) {
          const pPlain = c === 1 ? "; P³" : "; P⁻³";
          const pTex = c === 1 ? ";\\,P^3" : ";\\,P^{-3}";
          const sym = `g(${a},${b}${pPlain})`;
          const symTex = `g(${a},${b}${pTex})`;
          sp = makeParticleSpecies({
            id: `gluon_${a}${b}_z${c}`,
            name: `Gluon ${sym}`,
            symbol: sym,
            symbolTex: symTex,
            c1: id_r, c2: e, c3: 0, c4: 0,
            t3L: 0, yCharge: 0, baryon: 0, lepton: 0,
            color: "#f97316"
          });
          sp.isGluon = true;
        }
        GLUON_OCTET_BY_C2.set(e, sp);
        GLUON_OCTET_C2_LIST.push(e);
      }
    }
  }
})();
let customProfiles = [];
const customSpeciesMap = new Map();

function getSpeciesById(id) {
  return PARTICLE_DICTIONARY[id] || customSpeciesMap.get(id) || null;
}

// 4. AUTOMATIC AXIOM-1.3 CAYLEY-TABLE FACTORIZATION SOLVER
// Unified exact 2-body factorization engine across NON_GLUON_SPECIES_LIST plus the full
// 24-element G_2 gluon color-octet conjugacy class H_c \ Z(G_2).
function findExactTwoBodyPairs({
  t1, t2, t3, t4,
  totalQEm3, totalBL3,
  inSpins2 = null,
  nonGluonList = NON_GLUON_SPECIES_LIST,
  allowGluon = true,
  excludeId = null,
  maxMassSum = Infinity,
  requireColorSinglet = false,
  requireAntipodal = false,
  inGluonPair = null,
  formatLabel,
  formatLabelTex
}) {
  const results = [];
  const seenKeys = new Set();
  const isOkMass = (a, b) => (a.restMassGeV + b.restMassGeV) < maxMassSum;
  const isOkCharges = (a, b) => ((a.qEm3 + b.qEm3) === totalQEm3) && ((a.bl3 + b.bl3) === totalBL3);
  const isOkSpin = (a, b) => !inSpins2 || intertwiner2I(inSpins2, [a.spin2 ?? 0, b.spin2 ?? 0]) > 0;
  const isAllowed = (sp) => {
    if (excludeId && sp.id === excludeId) return false;
    if (requireColorSinglet && G2_IS_COLOR_TRIPLET[sp.c2]) return false;
    return true;
  };
  const isAntipodal = (a1, b1) => {
    const va = G1_VEC[a1], vb = G1_VEC[b1];
    const s = (t1 === id_z1) ? -1 : 1;
    return Math.hypot(va[0] + s * vb[0], va[1] + s * vb[1], va[2] + s * vb[2]) <= 1e-4;
  };

  const emitPair = (first, second, keyOverride) => {
    const key = keyOverride || [first.id, second.id].sort().join("+");
    if (seenKeys.has(key)) return;
    const rays = [];
    for (const a1 of first.orbitG1) {
      const b1 = G1.mul[G1.inv[a1]][t1];
      if (!second.orbitSet.has(b1)) continue;
      if (requireAntipodal && !isAntipodal(a1, b1)) continue;
      if (first.id === second.id && a1 > b1) continue;
      rays.push([
        { species: first, c1: a1, tuple: [a1, first.c2, first.c3, first.c4] },
        { species: second, c1: b1, tuple: [b1, second.c2, second.c3, second.c4] }
      ]);
    }
    if (rays.length > 0) {
      seenKeys.add(key);
      results.push({
        key,
        label: formatLabel(first.symbol, second.symbol, rays.length),
        labelTex: formatLabelTex(first.symbolTex, second.symbolTex, rays.length),
        rays
      });
    }
  };

  // 1. Non-gluon + Non-gluon pairs
  for (let i = 0; i < nonGluonList.length; i++) {
    const A = nonGluonList[i];
    if (!isAllowed(A)) continue;
    for (let j = i; j < nonGluonList.length; j++) {
      const B = nonGluonList[j];
      if (!isAllowed(B)) continue;
      if (!isOkMass(A, B) || !isOkCharges(A, B) || !isOkSpin(A, B)) continue;
      const matchAB = G2.mul[A.c2][B.c2] === t2 && G3.mul[A.c3][B.c3] === t3 && G4.mul[A.c4][B.c4] === t4;
      const matchBA = G2.mul[B.c2][A.c2] === t2 && G3.mul[B.c3][A.c3] === t3 && G4.mul[B.c4][A.c4] === t4;
      if (!matchAB && !matchBA) continue;
      emitPair(matchAB ? A : B, matchAB ? B : A);
    }
  }

  if (allowGluon) {
    const gBase = PARTICLE_DICTIONARY.gluon_10;
    // 2. Gluon (any of 24 elements in H_c \ Z(G_2)) + Non-gluon Q
    for (let i = 0; i < nonGluonList.length; i++) {
      const Q = nonGluonList[i];
      if (!isAllowed(Q)) continue;
      if (Q.c3 !== t3 || Q.c4 !== t4) continue;
      if (!isOkMass(gBase, Q) || !isOkCharges(gBase, Q) || !isOkSpin(gBase, Q)) continue;
      const gLeftC2 = G2.mul[t2][G2.inv[Q.c2]];
      const gRightC2 = G2.mul[G2.inv[Q.c2]][t2];
      const gLeftSp = GLUON_OCTET_BY_C2.get(gLeftC2);
      const gRightSp = GLUON_OCTET_BY_C2.get(gRightC2);
      if (gLeftSp) emitPair(gLeftSp, Q, `${gLeftSp.id}*${Q.id}`);
      if (gRightSp && gRightC2 !== gLeftC2) emitPair(Q, gRightSp, `${Q.id}*${gRightSp.id}`);
    }

    // 3. Gluon + Gluon across the full 24-element color-octet conjugacy class H_c \ Z(G_2)
    if (t3 === 0 && t4 === 0 && G2_IS_IN_HC[t2] && isOkMass(gBase, gBase) && isOkCharges(gBase, gBase) && isOkSpin(gBase, gBase)) {
      const g1Pairs = [];
      for (const a1 of gBase.orbitG1) {
        const b1 = G1.mul[G1.inv[a1]][t1];
        if (!gBase.orbitSet.has(b1)) continue;
        if (requireAntipodal && !isAntipodal(a1, b1)) continue;
        g1Pairs.push([a1, b1]);
      }
      if (g1Pairs.length > 0) {
        const colorPairs = [];
        for (const c2A of GLUON_OCTET_C2_LIST) {
          const c2B = G2.mul[G2.inv[c2A]][t2];
          if (!GLUON_OCTET_BY_C2.has(c2B)) continue;
          if (t2 === 0 && c2A > c2B) continue;
          colorPairs.push([c2A, c2B]);
        }
        if (inGluonPair) {
          colorPairs.sort((p1, p2) => {
            const m1 = (p1[0] === inGluonPair[0] && p1[1] === inGluonPair[1]) ? 0 : 1;
            const m2 = (p2[0] === inGluonPair[0] && p2[1] === inGluonPair[1]) ? 0 : 1;
            return m1 - m2;
          });
        }
        const validGG = [];
        for (const [c2A, c2B] of colorPairs) {
          const spA = GLUON_OCTET_BY_C2.get(c2A);
          const spB = GLUON_OCTET_BY_C2.get(c2B);
          for (const [a1, b1] of g1Pairs) {
            if (c2A === c2B && a1 > b1) continue;
            if (t2 === 0 && a1 > b1) continue;
            validGG.push([
              { species: spA, c1: a1, tuple: [a1, c2A, 0, 0] },
              { species: spB, c1: b1, tuple: [b1, c2B, 0, 0] }
            ]);
          }
        }
        if (validGG.length > 0) {
          seenKeys.add("gluon+gluon");
          results.push({
            key: "gluon+gluon",
            label: formatLabel("g", "g", validGG.length),
            labelTex: formatLabelTex("g", "g", validGG.length),
            rays: validGG
          });
        }
      }
    }
  }

  return results;
}

function findExactShell0DecayChannels(resSpecies, resTuple) {
  const [rt1, rt2, rt3, rt4] = resTuple;
  if (G1_SHELL[rt1] !== 0) return [];
  const mRes = resSpecies.restMassGeV || 0;
  if (mRes <= 0) return [];
  return findExactTwoBodyPairs({
    t1: rt1, t2: rt2, t3: rt3, t4: rt4,
    totalQEm3: resSpecies.qEm3 || 0,
    totalBL3: resSpecies.bl3 || 0,
    inSpins2: [resSpecies.spin2 ?? 0],
    allowGluon: true,
    excludeId: resSpecies.id,
    maxMassSum: mRes,
    requireColorSinglet: true,
    requireAntipodal: true,
    formatLabel: (aS, bS, n) => T.s0(resSpecies.symbol, aS, bS, n),
    formatLabelTex: (aT, bT) => T.s0Tex(resSpecies.symbolTex, aT, bT)
  });
}

const SECONDARY_DECAY_CACHE = new Map();

function findExactSecondaryDecayChannels(resSpecies, resTuple) {
  const [rt1, rt2] = resTuple;
  const mRes = resSpecies.restMassGeV || 0;
  if (mRes <= 0 || G2_IS_COLOR_TRIPLET[rt2]) return [];
  const cacheKey = `${resSpecies.id}:${rt1}:${rt2}:${resTuple[2]}:${resTuple[3]}`;
  if (SECONDARY_DECAY_CACHE.has(cacheKey)) return SECONDARY_DECAY_CACHE.get(cacheKey);
  let channels;
  if (G1_SHELL[rt1] === 0) {
    channels = findExactShell0DecayChannels(resSpecies, resTuple);
  } else {
    const sol = solveCayleyVertexFactorizations([{
      species: resSpecies,
      tuple: resTuple,
      kin: computeBeamKinematics(resSpecies, 0)
    }]);
    channels = sol.isSingleParticleDecay
      ? sol.factorizations
        .filter(f => f.rays && f.rays.length > 0 && f.rays[0].length >= 2)
        .map(f => {
          const sample = f.rays[0];
          const key = f.key || sample.map(r => r.species.id).sort().join("+");
          const labelTex = sample.map(r => r.species.symbolTex).join(" + ");
          return { key, label: f.label, labelTex, rays: f.rays };
        })
      : [];
  }
  SECONDARY_DECAY_CACHE.set(cacheKey, channels);
  return channels;
}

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

// Relativistic 4-momentum (energy-momentum) on-shell check for an outgoing ray:
function checkChannelKinematics(ray, sqrtSGeV, isFreePropagation) {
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
    // Physical Breit-Wigner window 2 * Gamma_X, floored by the finite logarithmic energy-slider bin resolution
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

function solveCayleyVertexFactorizations(incomingStates) {
  // Exact additive Paper I R[G_*] Hermitian operator eigenvalues (Theorems 3.1-3.2, Table 1):
  const totalQEm3 = incomingStates.reduce((s, st) => s + (st.species.qEm3 || 0), 0);
  const totalBL3 = incomingStates.reduce((s, st) => s + (st.species.bl3 || 0), 0);
  const conservesAdditiveCharges = (speciesList) => {
    let q3 = 0, bl3 = 0;
    for (const sp of speciesList) { q3 += sp.qEm3 || 0; bl3 += sp.bl3 || 0; }
    return q3 === totalQEm3 && bl3 === totalBL3;
  };

  const inSpins2 = incomingStates.map(st => st.species.spin2 ?? 0);
  const conservesSpin2I = (speciesList) => intertwiner2I(inSpins2, speciesList.map(sp => sp.spin2 ?? 0)) > 0;

  // Single particle in [0, L]^4: check if an exothermic 3-body decay factorization A * B * C === h_in
  if (incomingStates.length === 1) {
    const st = incomingStates[0];
    const [t1, t2, t3, t4] = st.tuple;
    const mIn = st.species.restMassGeV || 0;
    const decayFactorizations = [];

    if (mIn > 0) {
      // 1a. Search exothermic 2-body decays A * B === h_in with m_A + m_B < m(h_in) (e.g., h^0 -> gamma + gamma, pi^0 -> gamma + gamma)
      decayFactorizations.push(...findExactTwoBodyPairs({
        t1, t2, t3, t4,
        totalQEm3, totalBL3,
        inSpins2,
        allowGluon: !st.species.isGluon,
        excludeId: st.species.id,
        maxMassSum: mIn,
        requireColorSinglet: !G2_IS_COLOR_TRIPLET[t2],
        formatLabel: T.d2,
        formatLabelTex: T.d2Tex
      }));
    }

    if (mIn > 0) {
      // 1b. General exothermic 3-body decays A * B * C === h_in across all lighter species
      // (automatically finds n -> e- p anti_nu_e, nbar -> e+ pbar nu_e, mu- -> e- anti_nu_e nu_mu, tau decays, etc.)
      const parentIsColorSinglet = !G2_IS_COLOR_TRIPLET[t2];
      const lightList = NON_GLUON_SPECIES_LIST.filter(sp =>
        sp.id !== st.species.id &&
        sp.restMassGeV < mIn &&
        (!parentIsColorSinglet || !G2_IS_COLOR_TRIPLET[sp.c2])
      );
      const byKey234 = new Map();
      for (let idx = 0; idx < lightList.length; idx++) {
        const sp = lightList[idx];
        const k234 = (sp.c2 * 81) + (sp.c3 * 3) + sp.c4;
        let arr = byKey234.get(k234);
        if (!arr) { arr = []; byKey234.set(k234, arr); }
        arr.push(idx);
      }
      const seenDecay3 = new Set();
      for (let kIdx = 0; kIdx < lightList.length; kIdx++) {
        const C = lightList[kIdx];
        const mRem = mIn - C.restMassGeV;
        const t2_AB = G2.mul[t2][G2.inv[C.c2]];
        const t3_AB = G3.mul[t3][G3.inv[C.c3]];
        const t4_AB = G4.mul[t4][G4.inv[C.c4]];
        for (let i = 0; i < lightList.length; i++) {
          const A = lightList[i];
          if (A.restMassGeV >= mRem) continue;
          const a2i = G2.inv[A.c2], a3i = G3.inv[A.c3], a4i = G4.inv[A.c4];
          const kAB = (G2.mul[a2i][t2_AB] * 81) + (G3.mul[a3i][t3_AB] * 3) + G4.mul[a4i][t4_AB];
          const kBA = (G2.mul[t2_AB][a2i] * 81) + (G3.mul[t3_AB][a3i] * 3) + G4.mul[t4_AB][a4i];
          const candSets = kAB === kBA ? [[byKey234.get(kAB), true]] : [[byKey234.get(kAB), true], [byKey234.get(kBA), false]];
          for (const [bIdxList, isAB] of candSets) {
            if (!bIdxList) continue;
            for (const j of bIdxList) {
              if (j < i) continue;
              const B = lightList[j];
              if ((A.restMassGeV + B.restMassGeV) >= mRem) continue;
              const dKey = [A.id, B.id, C.id].sort().join("+");
              if (seenDecay3.has(dKey)) continue;
              if (!conservesAdditiveCharges([A, B, C]) || !conservesSpin2I([A, B, C])) continue;
              const first = isAB ? A : B;
              const second = isAB ? B : A;
              const validTriples = [];
              for (const c1_C of C.orbitG1) {
                const t1_AB = G1.mul[t1][G1.inv[c1_C]];
                for (const a1 of first.orbitG1) {
                  const b1 = G1.mul[G1.inv[a1]][t1_AB];
                  if (second.orbitSet.has(b1)) {
                    validTriples.push([
                      { species: first, c1: a1, tuple: [a1, first.c2, first.c3, first.c4] },
                      { species: second, c1: b1, tuple: [b1, second.c2, second.c3, second.c4] },
                      { species: C, c1: c1_C, tuple: [c1_C, C.c2, C.c3, C.c4] }
                    ]);
                    if (validTriples.length >= 12) break;
                  }
                }
                if (validTriples.length >= 12) break;
              }
              if (validTriples.length > 0) {
                seenDecay3.add(dKey);
                decayFactorizations.push({
                  label: T.d3(first.symbol, second.symbol, C.symbol, validTriples.length),
                  labelTex: T.d3Tex(first.symbolTex, second.symbolTex, C.symbolTex, validTriples.length),
                  rays: validTriples
                });
              }
            }
          }
        }
      }
    }

    const identityFact = {
      label: T.id1(st.species.symbol, st.species.word),
      labelTex: T.id1Tex(st.species.symbolTex, st.species.wordTex),
      rays: [[{ species: st.species, c1: st.tuple[0], tuple: st.tuple }]]
    };

    if (decayFactorizations.length > 0) {
      const shellSum = (f) => f.rays[0].reduce((s, r) => s + G1_SHELL[r.species.c1], 0);
      decayFactorizations.sort((a, b) => (a.rays[0].length - b.rays[0].length) || (shellSum(a) - shellSum(b)));
      return {
        isFreePropagation: false,
        isSingleParticleDecay: true,
        hTot: st.tuple,
        factorizations: decayFactorizations
      };
    }

    return {
      isFreePropagation: true,
      hTot: st.tuple,
      factorizations: [identityFact]
    };
  }

  // Compute exact total product h_tot in G_* = G_1 x G_2 x G_3 x G_4 via mulGStar!
  let hTot = incomingStates[0].tuple.slice();
  for (let i = 1; i < incomingStates.length; i++) {
    hTot = mulGStar(hTot, incomingStates[i].tuple);
  }

  const [t1, t2, t3, t4] = hTot;
  const factorizations = [];

  // A. Search all 1-particle dictionary states A such that [a1, A.c2, A.c3, A.c4] === hTot
  // (including the full 24-element G_2 gluon color-octet conjugacy class H_c \ Z(G_2))
  for (const A of NON_GLUON_SPECIES_LIST) {
    if (A.c2 === t2 && A.c3 === t3 && A.c4 === t4 && A.orbitSet.has(t1) && conservesAdditiveCharges([A]) && conservesSpin2I([A])) {
      factorizations.push({
        label: T.fus(A.symbol, A.word),
        labelTex: T.fusTex(A.symbolTex, A.wordTex),
        rays: [[{ species: A, c1: t1, tuple: [t1, t2, t3, t4] }]]
      });
    }
  }
  const fusionGluon = (t3 === 0 && t4 === 0) ? GLUON_OCTET_BY_C2.get(t2) : null;
  if (fusionGluon && fusionGluon.orbitSet.has(t1) && conservesAdditiveCharges([fusionGluon]) && conservesSpin2I([fusionGluon])) {
    factorizations.push({
      label: T.fus(fusionGluon.symbol, fusionGluon.word),
      labelTex: T.fusTex(fusionGluon.symbolTex, fusionGluon.wordTex),
      rays: [[{ species: fusionGluon, c1: t1, tuple: [t1, t2, t3, t4] }]]
    });
  }

  // B. Search all 2-particle dictionary pairs (A, B) such that h_A * h_B === hTot in G_*
  // Keep NON_GLUON_SPECIES_LIST strictly physical; include only incoming custom particles here so elastic
  const incomingCustomList = [];
  const seenIncomingCustom = new Set();
  for (const st of incomingStates) {
    if (st.species.isCustom && !seenIncomingCustom.has(st.species.id)) {
      seenIncomingCustom.add(st.species.id);
      incomingCustomList.push(st.species);
    }
  }
  const pairNonGluonList = incomingCustomList.length > 0
    ? NON_GLUON_SPECIES_LIST.concat(incomingCustomList)
    : NON_GLUON_SPECIES_LIST;
  const inGluonPair = (incomingStates.length === 2 && incomingStates[0].species.isGluon && incomingStates[1].species.isGluon)
    ? [incomingStates[0].tuple[1], incomingStates[1].tuple[1]]
    : null;
  factorizations.push(...findExactTwoBodyPairs({
    t1, t2, t3, t4,
    totalQEm3, totalBL3,
    inSpins2,
    nonGluonList: pairNonGluonList,
    allowGluon: true,
    inGluonPair,
    formatLabel: T.p2,
    formatLabelTex: T.p2Tex
  }));

  // C. If 3 incoming particles (or if <= 4 two-body factorizations were found, e.g. p + p or n + n collisions)
  if (incomingStates.length === 3 || factorizations.length <= 4) {
    const candidateBosons = [
      PARTICLE_DICTIONARY.higgs_00,
      PARTICLE_DICTIONARY.w_plus,
      PARTICLE_DICTIONARY.w_minus,
      PARTICLE_DICTIONARY.z_boson,
      PARTICLE_DICTIONARY.photon,
      PARTICLE_DICTIONARY.gluon_10,
      PARTICLE_DICTIONARY.pion_0,
      PARTICLE_DICTIONARY.pion_plus,
      PARTICLE_DICTIONARY.pion_minus
    ].filter(Boolean);
    const seenTripleKeys = new Set();
    const emitTriple = (first, second, C, keyOverride) => {
      const tripleKey = keyOverride || [first.id, second.id, C.id].sort().join("+");
      if (seenTripleKeys.has(tripleKey)) return;
      const validTriples = [];
      for (let k = 0; k < Math.min(6, C.orbitG1.length); k++) {
        const c1_C = C.orbitG1[k];
        const t1_AB = G1.mul[t1][G1.inv[c1_C]];
        for (const a1 of first.orbitG1) {
          const b1 = G1.mul[G1.inv[a1]][t1_AB];
          if (second.orbitSet.has(b1)) {
            validTriples.push([
              { species: first, c1: a1, tuple: [a1, first.c2, first.c3, first.c4] },
              { species: second, c1: b1, tuple: [b1, second.c2, second.c3, second.c4] },
              { species: C, c1: c1_C, tuple: [c1_C, C.c2, C.c3, C.c4] }
            ]);
            if (validTriples.length >= 12) break;
          }
        }
        if (validTriples.length >= 12) break;
      }
      if (validTriples.length > 0) {
        seenTripleKeys.add(tripleKey);
        factorizations.push({
          label: T.p3(first.symbol, second.symbol, C.symbol, validTriples.length),
          labelTex: T.p3Tex(first.symbolTex, second.symbolTex, C.symbolTex, validTriples.length),
          rays: validTriples
        });
      }
    };
    const gBase = PARTICLE_DICTIONARY.gluon_10;
    for (const C of candidateBosons) {
      // Solve h_AB * h_C = hTot  <==>  h_AB = hTot * h_C^-1 in G_*
      const t2_AB = G2.mul[t2][G2.inv[C.c2]];
      const t3_AB = G3.mul[t3][G3.inv[C.c3]];
      const t4_AB = G4.mul[t4][G4.inv[C.c4]];
      // Non-gluon + Non-gluon + C
      for (let i = 0; i < NON_GLUON_SPECIES_LIST.length; i++) {
        const A = NON_GLUON_SPECIES_LIST[i];
        for (let j = i; j < NON_GLUON_SPECIES_LIST.length; j++) {
          const B = NON_GLUON_SPECIES_LIST[j];
          if (!conservesAdditiveCharges([A, B, C]) || !conservesSpin2I([A, B, C])) continue;
          const matchAB = G2.mul[A.c2][B.c2] === t2_AB && G3.mul[A.c3][B.c3] === t3_AB && G4.mul[A.c4][B.c4] === t4_AB;
          const matchBA = G2.mul[B.c2][A.c2] === t2_AB && G3.mul[B.c3][A.c3] === t3_AB && G4.mul[B.c4][A.c4] === t4_AB;
          if (!matchAB && !matchBA) continue;
          emitTriple(matchAB ? A : B, matchAB ? B : A, C);
        }
      }
      // Gluon (full 24-element H_c \ Z(G_2)) + Non-gluon Q + C
      for (let i = 0; i < NON_GLUON_SPECIES_LIST.length; i++) {
        const Q = NON_GLUON_SPECIES_LIST[i];
        if (Q.c3 !== t3_AB || Q.c4 !== t4_AB) continue;
        if (!conservesAdditiveCharges([gBase, Q, C]) || !conservesSpin2I([gBase, Q, C])) continue;
        const gLeftC2 = G2.mul[t2_AB][G2.inv[Q.c2]];
        const gRightC2 = G2.mul[G2.inv[Q.c2]][t2_AB];
        const gLeftSp = GLUON_OCTET_BY_C2.get(gLeftC2);
        const gRightSp = GLUON_OCTET_BY_C2.get(gRightC2);
        if (gLeftSp) emitTriple(gLeftSp, Q, C, `${gLeftSp.id}*${Q.id}*${C.id}`);
        if (gRightSp && gRightC2 !== gLeftC2) emitTriple(Q, gRightSp, C, `${Q.id}*${gRightSp.id}*${C.id}`);
      }
    }
  }

  // D. If zero cataloged 1-, 2-, or 3-particle factorizations match hTot (e.g., an uncataloged
  if (factorizations.length === 0) {
    const rawWord = formatGStarTuple(hTot);
    const rawWordTex = formatGStarTupleLatex(hTot);
    const sumT3L = incomingStates.reduce((s, st) => s + (st.species.t3L || 0), 0);
    const sumY = incomingStates.reduce((s, st) => s + (st.species.yCharge || 0), 0);
    const sumB = incomingStates.reduce((s, st) => s + (st.species.baryon || 0), 0);
    const sumL = incomingStates.reduce((s, st) => s + (st.species.lepton || 0), 0);
    const uncatSp = makeParticleSpecies({
      id: `uncataloged_${hTot.join("_")}`,
      name: T.uncN(rawWord),
      symbol: `X${rawWord}`,
      symbolTex: T.uncSymTex(rawWordTex),
      word: rawWord,
      wordTex: rawWordTex,
      tupleStr: rawWord,
      c1: hTot[0],
      c2: hTot[1],
      c3: hTot[2],
      c4: hTot[3],
      t3L: sumT3L,
      yCharge: sumY,
      baryon: sumB,
      lepton: sumL,
      gens: inferActiveGensFromTuple(hTot),
      color: TH.uncCol,
      isUncataloged: true
    });
    factorizations.push({
      label: T.uncL(rawWord),
      labelTex: T.uncTex(rawWordTex),
      rays: [[{ species: uncatSp, c1: hTot[0], tuple: hTot.slice() }]]
    });
  }

  return {
    isFreePropagation: false,
    hTot,
    factorizations
  };
}

// Simulation state (scenarios in presets.js)
const state = {
  activePreset: "annihilation",
  arenaTime: 0.00,
  playing: true,
  speed: 1.0,
  posetDecayTime: 5.0,
  secondaryDecayChannel: "",
  particleCount: 2,
  slots: [
    { species: "electron", orbitIdx: 0, energySlider: 34 },
    { species: "positron", orbitIdx: 0, energySlider: 34 },
    { species: "photon", orbitIdx: 0, energySlider: 34 }
  ],
  // null = show all Cayley solutions; { factIdx, rayIdx } = highlight single Cayley solution
  selectedBranch: null,
  showDiamonds: false,
  showTrails: false,
  showShells: false,
  showLabels: true,
  renderGlow: true,
  renderSqrtLift: true,
  voxelBinning: true,
  interpolateClouds: false,
  helpOpen: false,
  yaw: -0.64,
  pitch: 0.40,
  zoom: 1.06,
  dragging: false,
  lastMouseX: 0,
  lastMouseY: 0
};

let currentSimulation = null;
let lastDefaultSecondaryChannel = "";

// 6. DISCRETE CAUSAL POSET EVOLUTION ON [0, L]^3 x [0, T_max] & 3D PROBABILITY CLOUD ENGINE

// Precompute exact 2-step Cayley transition kernel for all 120 elements c1 in G_1
const G1_POS_SHEET_CLASSES = new Set(["1_a", "12_a", "20_a", "12_b"]);

const G1_CAYLEY_KERNEL = Array.from({ length: G1.order }, (_, c1) => {
  const vc = G1_VEC[c1];
  const vcP = G1_VEC_PERP[c1];
  const vcNorm = Math.hypot(vc[0], vc[1], vc[2]);
  const isNegSheet = G1_COS_HALF[c1] < -1e-6;
  const c1Pos = isNegSheet ? G1.mul[id_z1][c1] : c1;
  const list = [];

  if (vcNorm > 1e-4) {
    for (let aPos = 0; aPos < G1.order; aPos++) {
      if (!G1_POS_SHEET_CLASSES.has(G1_CLASS_NAME[aPos])) continue;
      const bPos = G1.mul[G1.inv[aPos]][c1Pos];
      if (!G1_POS_SHEET_CLASSES.has(G1_CLASS_NAME[bPos])) continue;
      // Exact factorization G1.mul[a][b] === c1 in G_1:
      const a = isNegSheet ? G1.mul[id_z1][aPos] : aPos;
      const b = bPos;
      const bSheet = isNegSheet ? G1.mul[id_z1][bPos] : bPos;
      const va = G1_VEC[a], vb = G1_VEC[bSheet];
      const vaP = G1_VEC_PERP[a], vbP = G1_VEC_PERP[bSheet];
      const dx = [0.5 * (va[0] + vb[0]), 0.5 * (va[1] + vb[1]), 0.5 * (va[2] + vb[2])];
      const dxP = [0.5 * (vaP[0] + vbP[0]), 0.5 * (vaP[1] + vbP[1]), 0.5 * (vaP[2] + vbP[2])];
      const pDist2 = (dxP[0] - vcP[0]) ** 2 + (dxP[1] - vcP[1]) ** 2 + (dxP[2] - vcP[2]) ** 2;
      const w = Math.exp(-pDist2 / 0.85);
      list.push({ a, b, dx, va, vb, pDist2, w });
    }
  } else {
    // Central elements c1 in {1, z_1} with h(c1) = (0,0,0): local isotropic 2-step Zitterbewegung a * b = c1
    for (let a = 0; a < G1.order; a++) {
      const sh = G1_SHELL[a];
      if (sh !== 1 && sh !== 2) continue;
      const b = G1.mul[G1.inv[a]][c1];
      const va = G1_VEC[a], vb = G1_VEC[b];
      const vaP = G1_VEC_PERP[a];
      const dx = [0.28 * va[0], 0.28 * va[1], 0.28 * va[2]];
      const pDist2 = vaP[0] ** 2 + vaP[1] ** 2 + vaP[2] ** 2;
      const w = Math.exp(-pDist2 / 0.85);
      list.push({ a, b, dx, va, vb, pDist2, w });
    }
  }

  list.sort((x, y) => y.w - x.w);
  const wSum = list.reduce((s, x) => s + x.w, 0) || 1;
  let mx = 0, my = 0, mz = 0;
  for (const item of list) {
    item.prob = item.w / wSum;
    mx += item.prob * item.dx[0];
    my += item.prob * item.dx[1];
    mz += item.prob * item.dx[2];
  }
  const rawSpeed = Math.hypot(mx, my, mz);
  // 4D Minkowski soldering scale: 1 causal step of coordinate time STEP_DT moves a null ray by exact c * STEP_DT = STEP_DT
  const unitStepScale = rawSpeed > 1e-4 ? (STEP_DT / rawSpeed) : (STEP_DT * 0.68);
  return { transitions: list, meanDrift: [mx, my, mz], rawSpeed, unitStepScale };
});

// Advance a 3D probability cloud by one discrete causal step Sigma_n -> Sigma_{n+1}
function propagateCloudOneStep(sites, c1, c2 = 0, beta = 1.0, gridRes = 0.25, maxSites = 72, anchorPos = null) {
  const k = G1_CAYLEY_KERNEL[c1];
  const kRest = G1_CAYLEY_KERNEL[id_z1];
  const trialityLen = (G2_IS_COLOR_TRIPLET[c2] && anchorPos) ? 3 : 0;
  const nextMap = new Map();
  const prevTotalProb = sites.reduce((s, x) => s + x.prob, 0);
  if (prevTotalProb < 1e-8) return [];

  const clampedBeta = k.rawSpeed > 1e-4 ? Math.max(0.0, Math.min(1.0, beta)) : 1.0;
  const zitterFrac = k.rawSpeed > 1e-4 ? (1.0 - clampedBeta) : 0.0;
  // Exact directed drift per step = beta * unitStepScale * meanDrift (speed v = beta * c),
  const linkScale = k.rawSpeed > 1e-4 ? (k.unitStepScale * clampedBeta) : k.unitStepScale;
  const spreadScale = k.rawSpeed > 1e-4 ? (k.unitStepScale * Math.max(0.42, clampedBeta)) : k.unitStepScale;
  const zitterScale = kRest.unitStepScale * 1.55;
  const stepDisp = Math.max(linkScale * Math.max(0.22, k.rawSpeed), zitterFrac * zitterScale * 0.42);
  const useBinning = state.voxelBinning !== false;
  const effGridRes = useBinning ? Math.max(0.11, Math.min(gridRes, stepDisp * 0.65)) : 1e-4;
  const effMaxSites = useBinning ? maxSites : Math.min(360, maxSites * 5);
  const minSiteProb = prevTotalProb * 1e-4;
  const minTransProb = prevTotalProb * 1e-5;
  let totalInsideBoxProb = 0;

  const addNextSite = (nx, ny, nz, prevPos, midPos, p, aEff, bEff) => {
    if (nx < 0 || nx > ARENA_L || ny < 0 || ny > ARENA_L || nz < 0 || nz > ARENA_L) {
      return;
    }
    totalInsideBoxProb += p;
    const key = `${Math.round(nx / effGridRes)},${Math.round(ny / effGridRes)},${Math.round(nz / effGridRes)}`;
    const prev = nextMap.get(key);
    if (prev) {
      const tot = prev.prob + p;
      prev.pos[0] = (prev.pos[0] * prev.prob + nx * p) / tot;
      prev.pos[1] = (prev.pos[1] * prev.prob + ny * p) / tot;
      prev.pos[2] = (prev.pos[2] * prev.prob + nz * p) / tot;
      if (p > prev.maxLinkProb) {
        prev.prevPos = prevPos;
        prev.midPos = midPos;
        prev.a = aEff;
        prev.b = bEff;
        prev.maxLinkProb = p;
      }
      prev.prob = tot;
    } else {
      nextMap.set(key, {
        pos: [nx, ny, nz],
        prevPos,
        midPos,
        prob: p,
        maxLinkProb: p,
        a: aEff,
        b: bEff
      });
    }
  };

  const zitterTrans = kRest.transitions.slice(0, 12);
  const zitterProbSum = zitterTrans.reduce((acc, t) => acc + t.prob, 0) || 1;
  const driftX = k.meanDrift[0] * linkScale;
  const driftY = k.meanDrift[1] * linkScale;
  const driftZ = k.meanDrift[2] * linkScale;

  for (const s of sites) {
    if (s.prob < minSiteProb) continue;

    // 1. Pure rest state (beta = 0): isotropic 2-step Zitterbewegung a * b = z_1 in Z(2I) (<dx> = 0
    if (k.rawSpeed > 1e-4 && clampedBeta <= 1e-4) {
      for (const tr of zitterTrans) {
        const p = s.prob * (tr.prob / zitterProbSum);
        if (p < minTransProb) continue;
        const nx = s.pos[0] + tr.dx[0] * zitterScale;
        const ny = s.pos[1] + tr.dx[1] * zitterScale;
        const nz = s.pos[2] + tr.dx[2] * zitterScale;
        const mx = s.pos[0] + 0.5 * tr.va[0] * zitterScale * 0.28;
        const my = s.pos[1] + 0.5 * tr.va[1] * zitterScale * 0.28;
        const mz = s.pos[2] + 0.5 * tr.va[2] * zitterScale * 0.28;
        addNextSite(nx, ny, nz, s.pos.slice(), [mx, my, mz], p, tr.a, tr.b);
      }
      continue;
    }

    const ax = anchorPos ? anchorPos[0] : s.pos[0];
    const ay = anchorPos ? anchorPos[1] : s.pos[1];
    const az = anchorPos ? anchorPos[2] : s.pos[2];
    const rx = s.pos[0] - ax, ry = s.pos[1] - ay, rz = s.pos[2] - az;
    const rOld = Math.hypot(rx, ry, rz);
    const movingOutward = (rx * k.meanDrift[0] + ry * k.meanDrift[1] + rz * k.meanDrift[2]) > 0;

    // 2. Active spatial 2-step diamond transitions G1.mul[a][b] === c1 (and double-cover reflection (z_1
    const wPosSheet = 1.0;
    const wNegSheet = (trialityLen > 0 && movingOutward)
      ? Math.exp(-2.1 + 1.85 * trialityLen * Math.max(0, rOld - 0.15))
      : 0.0;
    const sheetNorm = wPosSheet + wNegSheet;
    const dirWeight = k.rawSpeed > 1e-4 ? (1.0 - 0.65 * zitterFrac) : 1.0;
    const zitWeight = 1.0 - dirWeight;

    for (const tr of k.transitions) {
      for (const sheetSign of (wNegSheet > 1e-4 ? [1, -1] : [1])) {
        const sheetProb = (sheetSign === 1 ? wPosSheet : wNegSheet) / sheetNorm;
        const p = s.prob * tr.prob * sheetProb * dirWeight;
        if (p < minTransProb) continue;
        const fx = (tr.dx[0] - k.meanDrift[0]) * spreadScale;
        const fy = (tr.dx[1] - k.meanDrift[1]) * spreadScale;
        const fz = (tr.dx[2] - k.meanDrift[2]) * spreadScale;
        const nx = s.pos[0] + sheetSign * (driftX + fx);
        const ny = s.pos[1] + sheetSign * (driftY + fy);
        const nz = s.pos[2] + sheetSign * (driftZ + fz);
        const mx = s.pos[0] + 0.5 * sheetSign * (driftX + (tr.va[0] - k.meanDrift[0]) * spreadScale);
        const my = s.pos[1] + 0.5 * sheetSign * (driftY + (tr.va[1] - k.meanDrift[1]) * spreadScale);
        const mz = s.pos[2] + 0.5 * sheetSign * (driftZ + (tr.va[2] - k.meanDrift[2]) * spreadScale);
        const aEff = sheetSign === 1 ? tr.a : G1.mul[id_z1][tr.a];
        const bEff = sheetSign === 1 ? tr.b : G1.mul[id_z1][tr.b];
        addNextSite(nx, ny, nz, s.pos.slice(), [mx, my, mz], p, aEff, bEff);
      }
    }

    // 3. Rest-clock Zitterbewegung component (1 - beta): isotropic 2-step fluctuations around exact
    if (zitWeight > 1e-3) {
      const zStep = zitterScale * Math.max(0.45, zitterFrac);
      for (const tr of zitterTrans) {
        const p = s.prob * (tr.prob / zitterProbSum) * zitWeight;
        if (p < minTransProb) continue;
        const nx = s.pos[0] + driftX + tr.dx[0] * zStep;
        const ny = s.pos[1] + driftY + tr.dx[1] * zStep;
        const nz = s.pos[2] + driftZ + tr.dx[2] * zStep;
        const mx = s.pos[0] + 0.5 * driftX + 0.5 * tr.va[0] * zStep * 0.28;
        const my = s.pos[1] + 0.5 * driftY + 0.5 * tr.va[1] * zStep * 0.28;
        const mz = s.pos[2] + 0.5 * driftZ + 0.5 * tr.va[2] * zStep * 0.28;
        addNextSite(nx, ny, nz, s.pos.slice(), [mx, my, mz], p, tr.a, tr.b);
      }
    }
  }
  let arr = [...nextMap.values()].sort((a, b) => b.prob - a.prob);
  if (arr.length > effMaxSites) {
    arr = arr.slice(0, effMaxSites);
  }
  // Strictly conserve totalInsideBoxProb across the kept sites (unitarity!)
  const rawKept = arr.reduce((s, x) => s + x.prob, 0);
  if (rawKept > 1e-9 && totalInsideBoxProb > 1e-9) {
    const renorm = totalInsideBoxProb / rawKept;
    for (const x of arr) x.prob *= renorm;
  }
  return arr;
}

function computeCloudStats(sites) {
  let tot = 0, cx = 0, cy = 0, cz = 0, maxP = 0;
  for (const s of sites) {
    tot += s.prob;
    cx += s.pos[0] * s.prob;
    cy += s.pos[1] * s.prob;
    cz += s.pos[2] * s.prob;
    if (s.prob > maxP) maxP = s.prob;
  }
  const halfL = ARENA_L * 0.5;
  const centroid = tot > 1e-5 ? [cx / tot, cy / tot, cz / tot] : [halfL, halfL, halfL];
  let varSum = 0;
  if (tot > 1e-5) {
    for (const s of sites) {
      const d2 = (s.pos[0] - centroid[0]) ** 2 + (s.pos[1] - centroid[1]) ** 2 + (s.pos[2] - centroid[2]) ** 2;
      varSum += s.prob * d2;
    }
  }
  return { totalProb: tot, centroid, maxProb: maxP || 1e-4, rmsWidth: tot > 1e-5 ? Math.sqrt(varSum / tot) : 0 };
}

function cloneSites(sites) {
  return sites.map(s => ({
    pos: s.pos.slice(),
    prevPos: s.prevPos.slice(),
    midPos: s.midPos.slice(),
    prob: s.prob,
    maxLinkProb: s.maxLinkProb,
    a: s.a,
    b: s.b
  }));
}

// Run the discrete causal-poset evolution on [0, L]^3 x [0, T_max]
function seedG1Cloud(pos, trans, scale, posFactor, midFactor, totalWeight) {
  const pSum = trans.reduce((s, t) => s + t.prob, 0) || 1;
  return trans.map(tr => {
    const p = totalWeight * (tr.prob / pSum);
    return {
      pos: [pos[0] + tr.dx[0] * scale * posFactor, pos[1] + tr.dx[1] * scale * posFactor, pos[2] + tr.dx[2] * scale * posFactor],
      prevPos: pos.slice(),
      midPos: [pos[0] + midFactor * tr.va[0] * scale, pos[1] + midFactor * tr.va[1] * scale, pos[2] + midFactor * tr.va[2] * scale],
      prob: p, maxLinkProb: p, a: tr.a, b: tr.b
    };
  });
}

function snapshotSlice(step, reactedProb, verts, inList, outList, halfL, subThreshGeV = 0, blockInfo = null) {
  return {
    step,
    time: step * STEP_DT,
    cumulativeReactedProb: Math.min(1.0, reactedProb),
    selectedBranchSubThresholdGeV: subThreshGeV,
    selectedBranchBlockInfo: blockInfo,
    overlapVertices: verts,
    incoming: inList.map(ic => ({
      state: ic.state, effC1: ic.effC1, beta: ic.beta,
      lastOverlapPos: ic.lastOverlapPos ? ic.lastOverlapPos.slice() : null,
      sites: cloneSites(ic.sites), stats: computeCloudStats(ic.sites)
    })),
    outgoing: outList.filter(oc => oc.sites.length > 0).map(oc => ({
      trackId: oc.trackId, originPos: oc.originPos ? oc.originPos.slice() : [halfL, halfL, halfL],
      species: oc.species, c1: oc.c1, tuple: oc.tuple, beta: oc.beta,
      isOnShell: oc.isOnShell, isCollapsedBranch: oc.isCollapsedBranch,
      sites: cloneSites(oc.sites), stats: computeCloudStats(oc.sites)
    }))
  };
}

// General Axiom 1.3 two-vertex t-channel virtual-photon exchange solver for all charged fermions / co-moving charged pairs.
// Emission timing is controlled by the same user-chosen poset delay parameter `state.posetDecayTime` as (1 -> N) decays.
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

  const sqrtSGeV = solved.sqrtSGeV || 10.0;
  const hasOnShellEWProduction = solved.factorizations.some(f => {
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

function evolveCausalPosetArena(incomingStates, solved, selectedBranch, tChannelPlan = null) {
  const sqrtSGeV = solved.sqrtSGeV || 10.0;
  const halfL = ARENA_L * 0.5;
  const baseRefSteps = 8.0 * (ARENA_L / 10.0);

  if (tChannelPlan === null) {
    tChannelPlan = findExactTChannelExchangePlan(incomingStates, solved, selectedBranch);
  }

  if (tChannelPlan) {
    const { h1, h2, h1p, h2p, wGam, gamFlightC1, outSp1, outSp2, b1, b2, emitStep, flightSteps } = tChannelPlan;
    const gamSp = PARTICLE_DICTIONARY.photon;
    const absStep = emitStep + flightSteps;
    COLLISION_T = emitStep * STEP_DT;

    const k1 = G1_CAYLEY_KERNEL[h1[0]];
    const k2 = G1_CAYLEY_KERNEL[h2[0]];
    const kGam = G1_CAYLEY_KERNEL[gamFlightC1];
    const d1 = k1.meanDrift.map(v => v * k1.unitStepScale * b1);
    const d2 = k2.meanDrift.map(v => v * k2.unitStepScale * b2);
    const dG = kGam.meanDrift.map(v => v * kGam.unitStepScale);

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
      return seedG1Cloud(pos, kk.transitions.slice(0, maxTr), kk.unitStepScale * Math.max(0.35, beta), 0.35, 0.18, 1.0);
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
          beta: b1,
          isOnShell: true,
          isCollapsedBranch: true,
          sites: makeSeed(h1p[0], v1Pos, b1, 12)
        });
        photonCloud = {
          trackId: 2,
          originPos: v1Pos.slice(),
          species: gamSp,
          c1: gamFlightC1,
          tuple: wGam,
          beta: 1.0,
          isOnShell: true,
          isCollapsedBranch: true,
          sites: makeSeed(gamFlightC1, v1Pos, 1.0, 12)
        };
        tOut.push(photonCloud);
      }

      // Vertex 2 (Absorption): genuine 3D overlap of virtual photon cloud with particle 2 triggers w_gamma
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
            beta: b2,
            isOnShell: true,
            isCollapsedBranch: true,
            sites: makeSeed(h2p[0], v2Pos, b2, 12)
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

  // Compute collision step horizon so the fastest incoming particle launches from the outer region
  let maxInBeta = 0.0;
  for (const st of incomingStates) {
    const b = st.kinematics ? st.kinematics.beta : 1.0;
    if (b > maxInBeta) maxInBeta = b;
  }
  const targetCollisionSteps = solved.isSingleParticleDecay
    ? Math.max(2, Math.min(N_CAUSAL_STEPS - 2, Math.round(state.posetDecayTime / STEP_DT)))
    : (solved.isFreePropagation
      ? baseRefSteps
      : Math.min(N_CAUSAL_STEPS * 0.62, baseRefSteps / Math.max(0.06, maxInBeta)));
  COLLISION_T = targetCollisionSteps * STEP_DT;

  // 1. Seed initial localized 1-step G_1 probability clouds on Sigma_0 (t = 0)
  const activeIn = incomingStates.map((st, idx) => {
    const effC1 = st.c1;
    const k = G1_CAYLEY_KERNEL[effC1];
    const beta = st.kinematics ? st.kinematics.beta : 1.0;
    const isSlowIn = k.rawSpeed > 1e-4 && beta < 0.15;
    const seedInKernel = isSlowIn ? G1_CAYLEY_KERNEL[id_z1] : k;
    const effScale = k.rawSpeed > 1e-4 ? (k.unitStepScale * beta) : k.unitStepScale;
    const seedScale = isSlowIn
      ? seedInKernel.unitStepScale * 1.55
      : (k.rawSpeed > 1e-4 ? (k.unitStepScale * Math.max(0.35, beta)) : k.unitStepScale);
    const launchSpan = solved.isFreePropagation
      ? (k.unitStepScale * baseRefSteps * beta)
      : (effScale * targetCollisionSteps);
    const hasExplicitPos = Array.isArray(st.species.customPos) && st.species.customPos.length === 3;
    const clampCoord = (v) => Math.max(0.35, Math.min(ARENA_L - 0.35, Number(v) || halfL));
    const sc = hasExplicitPos
      ? [clampCoord(st.species.customPos[0]), clampCoord(st.species.customPos[1]), clampCoord(st.species.customPos[2])]
      : [
          halfL - k.meanDrift[0] * launchSpan,
          halfL - k.meanDrift[1] * launchSpan,
          halfL - k.meanDrift[2] * launchSpan
        ];
    // If multiple incoming particles are genuinely co-moving (same G_1 direction & nearly equal speed),
    if (!hasExplicitPos && k.rawSpeed > 1e-4) {
      const sameDirPeers = incomingStates.filter(o => o.c1 === effC1 && Math.abs((o.kinematics?.beta ?? 1) - beta) < 0.02);
      if (sameDirPeers.length > 1) {
        const peerRank = sameDirPeers.indexOf(st) - 0.5 * (sameDirPeers.length - 1);
        const d = k.meanDrift;
        const ref = Math.abs(d[1]) < 0.85 * k.rawSpeed ? [0, 1, 0] : [1, 0, 0];
        const perp = [
          d[1] * ref[2] - d[2] * ref[1],
          d[2] * ref[0] - d[0] * ref[2],
          d[0] * ref[1] - d[1] * ref[0]
        ];
        const pNorm = Math.hypot(perp[0], perp[1], perp[2]) || 1;
        const sep = 1.65 * peerRank;
        sc[0] += (perp[0] / pNorm) * sep;
        sc[1] += (perp[1] / pNorm) * sep;
        sc[2] += (perp[2] / pNorm) * sep;
      }
    }
    const seedInTrans = isSlowIn ? seedInKernel.transitions.slice(0, 12) : seedInKernel.transitions;
    const seedSites = seedG1Cloud(sc, seedInTrans, seedScale, isSlowIn ? 1.0 : 0.42, isSlowIn ? 0.14 : 0.21, 1.0);
    return { state: st, effC1, beta, sites: seedSites };
  });

  // 2. Prepare outgoing channel templates from solveCayleyVertexFactorizations
  const activeOut = [];
  let nextOutTrackId = 1;
  let selectedBranchSubThresholdGeV = 0;
  let selectedBranchBlockInfo = null;
  if (!solved.isFreePropagation && solved.factorizations.length > 0) {
    const mElecFloor = GSTAR_DERIVED_SCALES.leptonGenMassGeV[0];
    const computeOutBetaAndWeight = (ray) => {
      const kinCheck = checkChannelKinematics(ray, sqrtSGeV, solved.isFreePropagation);
      const threshGeV = kinCheck.threshGeV;
      if (!kinCheck.isOnShell) {
        // Strictly forbidden by 4-momentum conservation (either sub-threshold or off-shell 1-body s != m^2)
        return { outBeta: 0.0, itemBetas: ray.map(() => 0.0), kinWeight: 0.0, threshGeV, blockReason: kinCheck.reason };
      }
      if (threshGeV <= 0) {
        return { outBeta: 1.0, itemBetas: ray.map(() => 1.0), kinWeight: 1.0, threshGeV: 0, blockReason: null };
      }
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
      return { outBeta: Math.sqrt(rad), itemBetas, kinWeight: 1.0, threshGeV, blockReason: null };
    };

    if (selectedBranch) {
      const fact = solved.factorizations[selectedBranch.factIdx] || solved.factorizations[0];
      const ray = fact.rays[selectedBranch.rayIdx % fact.rays.length];
      const { itemBetas, kinWeight, threshGeV, blockReason } = computeOutBetaAndWeight(ray);
      if (kinWeight <= 0) {
        selectedBranchSubThresholdGeV = threshGeV;
        selectedBranchBlockInfo = { reason: blockReason || "sub_threshold", threshGeV };
      } else {
        ray.forEach((outSt, idx) => {
          activeOut.push({
            trackId: nextOutTrackId++,
            originPos: [halfL, halfL, halfL],
            species: outSt.species,
            c1: outSt.c1,
            tuple: outSt.tuple,
            beta: itemBetas[idx],
            kinWeight,
            isOnShell: true,
            isCollapsedBranch: true,
            sites: []
          });
        });
      }
    } else {
      // Uncollapsed superposition: populate representative conjugate G_1 rays across all on-shell outgoing
      const seenKey = new Set();
      solved.factorizations.forEach((fact) => {
        const sampleRay = fact.rays[0] || [];
        const { itemBetas, kinWeight } = computeOutBetaAndWeight(sampleRay);
        if (kinWeight <= 0) return;
        const stride = Math.max(1, Math.floor(fact.rays.length / 5));
        for (let r = 0; r < fact.rays.length; r += stride) {
          fact.rays[r].forEach((outSt, idx) => {
            const key = `${outSt.species.id}:${outSt.c1}`;
            if (seenKey.has(key)) return;
            seenKey.add(key);
            activeOut.push({
              trackId: nextOutTrackId++,
              originPos: [halfL, halfL, halfL],
              species: outSt.species,
              c1: outSt.c1,
              tuple: outSt.tuple,
              beta: itemBetas[idx],
              kinWeight,
              isOnShell: true,
              isCollapsedBranch: false,
              sites: []
            });
          });
        }
      });
    }
  }

  const slices = [];
  let cumulativeReactedProb = 0;
  const singleDecayStep = Math.max(1, Math.round(targetCollisionSteps));

  for (let step = 0; step <= N_CAUSAL_STEPS; step++) {
    const stepOverlapVertices = [];

    // Check genuine 3D Euclidean wavepacket overlap (or 1-particle spontaneous beta-decay at step ===
    if (!solved.isFreePropagation && activeIn.length >= 1 && activeOut.length > 0 && step > 0) {
      const inStats = activeIn.map(ic => computeCloudStats(ic.sites));
      const minRemainingProb = Math.min(...inStats.map(st => st.totalProb));

      if (minRemainingProb > 1e-5) {
        let maxPairDist = 0;
        if (activeIn.length === 1) {
          maxPairDist = step >= singleDecayStep ? 0.0 : 999.0;
        } else {
          for (let i = 0; i < inStats.length; i++) {
            for (let j = i + 1; j < inStats.length; j++) {
              const ci = inStats[i].centroid, cj = inStats[j].centroid;
              const dist = Math.hypot(ci[0] - cj[0], ci[1] - cj[1], ci[2] - cj[2]);
              if (dist > maxPairDist) maxPairDist = dist;
            }
          }
        }

        // Combined wavepacket interaction radius (1 elementary causal link + RMS cloud spread)
        const avgRms = inStats.reduce((s, st) => s + st.rmsWidth, 0) / inStats.length;
        const overlapRadius = Math.max(0.55, Math.min(0.95, 0.42 + 1.15 * avgRms));

        if (maxPairDist <= overlapRadius) {
          // Continuous Gaussian overlap kernel in 3D Euclidean space ( completes to 100% at closest approach )
          const isClosestApproach = maxPairDist <= 0.36 || cumulativeReactedProb > 0.25;
          const overlapFrac = isClosestApproach
            ? 1.0
            : Math.exp(-(maxPairDist * maxPairDist) / (0.35 * overlapRadius * overlapRadius));
          const react = minRemainingProb * overlapFrac;

          if (react > 1e-5) {
            cumulativeReactedProb += react;

            // Overlap vertex is the exact 3D Euclidean midpoint of the intersecting wavepackets
            const vPos = [0, 0, 0];
            for (const st of inStats) {
              vPos[0] += st.centroid[0] / inStats.length;
              vPos[1] += st.centroid[1] / inStats.length;
              vPos[2] += st.centroid[2] / inStats.length;
            }
            stepOverlapVertices.push({ pos: vPos, reactedProb: react });

            // Deplete reacted probability weight from incoming wavepackets (down to 0 when overlapFrac === 1.0)
            activeIn.forEach((ic, idx) => {
              ic.lastOverlapPos = vPos.slice();
              const pTot = inStats[idx].totalProb;
              const factor = overlapFrac >= 0.999 ? 0.0 : Math.max(0.0, 1.0 - react / pTot);
              if (factor <= 1e-5) {
                ic.sites = [];
              } else {
                for (const s of ic.sites) s.prob *= factor;
              }
            });

            // Inject 100% of reacted probability weight at overlap vertex vPos into outgoing factorization clouds
            const totalKinWeight = activeOut.reduce((s, oc) => s + oc.kinWeight, 0) || 1;
            for (const oc of activeOut) {
              if (oc.birthStep === undefined) oc.birthStep = step;
              oc.originPos = vPos.slice();
              const weightForOc = selectedBranch
                ? react
                : (react * (oc.kinWeight / (totalKinWeight * 0.5)));
              const kOut = G1_CAYLEY_KERNEL[oc.c1];
              const isSlowOut = kOut.rawSpeed > 1e-4 && oc.beta < 0.25;
              const seedKernel = isSlowOut ? G1_CAYLEY_KERNEL[id_z1] : kOut;
              const effOutScale = kOut.rawSpeed > 1e-4
                ? (isSlowOut ? seedKernel.unitStepScale * 1.65 : kOut.unitStepScale * Math.max(0.38, oc.beta))
                : kOut.unitStepScale;
              const seedTrans = (kOut.rawSpeed <= 1e-4 || isSlowOut)
                ? seedKernel.transitions.slice(0, 12)
                : kOut.transitions.slice(0, selectedBranch ? 12 : 6);
              oc.sites.push(...seedG1Cloud(vPos, seedTrans, effOutScale, isSlowOut ? 1.0 : 0.35, 0.18, weightForOc));
            }
          }
        }
      }
    }

    // Compute dynamic color-partner center-of-mass anchor for active outgoing colored quarks (no box-center hardcoding)
    const activeColorOut = activeOut.filter(o => o.sites.length > 0 && G2_IS_COLOR_TRIPLET[o.tuple[1]]);
    let outColorAnchor = null;
    if (activeColorOut.length > 0) {
      let cx = 0, cy = 0, cz = 0, wTot = 0;
      for (const co of activeColorOut) {
        const cst = computeCloudStats(co.sites);
        cx += cst.centroid[0] * cst.totalProb;
        cy += cst.centroid[1] * cst.totalProb;
        cz += cst.centroid[2] * cst.totalProb;
        wTot += cst.totalProb;
      }
      if (wTot > 1e-6) {
        outColorAnchor = [cx / wTot, cy / wTot, cz / wTot];
      }
    }

    // Secondary re-overlap and unstable-resonance decay check on activeOut:
    const newDecayClouds = [];
    for (const oc of activeOut) {
      if (oc.sites.length === 0) continue;
      const isConfinedQuark = Boolean(G2_IS_COLOR_TRIPLET[oc.tuple[1]]);
      const isShell0Resonance = G1_SHELL[oc.c1] === 0 && (oc.species.restMassGeV || 0) > 0 && !oc.isSecondaryDaughter;
      const isMovingUnstable = Boolean(selectedBranch) && !oc.isSecondaryDaughter && !isShell0Resonance &&
        (oc.species.restMassGeV || 0) > 0 && !isConfinedQuark;
      const isUnstableResonance = isShell0Resonance || isMovingUnstable;
      if (!isConfinedQuark && !isUnstableResonance) continue;

      const st = computeCloudStats(oc.sites);
      const refAnchor = (activeColorOut.length >= 2 && outColorAnchor) ? outColorAnchor : (oc.originPos || [halfL, halfL, halfL]);
      const curR = Math.hypot(st.centroid[0] - refAnchor[0], st.centroid[1] - refAnchor[1], st.centroid[2] - refAnchor[2]);
      oc.maxR = Math.max(oc.maxR ?? 0, curR);
      oc.prevR = curR;

      const quarkTurnedInward = isConfinedQuark && st.totalProb > 1e-4 && oc.maxR > 0.35 && curR < oc.maxR - 0.025;
      const secondaryDecaySteps = Math.max(1, Math.round(state.posetDecayTime / STEP_DT));
      const resonanceLifetimeReached =
        isUnstableResonance &&
        state.secondaryDecayChannel !== "off" &&
        st.totalProb > 1e-4 &&
        (step - (oc.birthStep ?? 0)) >= secondaryDecaySteps;

      if (quarkTurnedInward || resonanceLifetimeReached) {
        const emittedDecayRays = [];
        let isSuperpositionDecay = false;
        if (isUnstableResonance) {
          const exactChannels = isShell0Resonance
            ? findExactShell0DecayChannels(oc.species, oc.tuple)
            : findExactSecondaryDecayChannels(oc.species, oc.tuple);
          const baseRayIdx = selectedBranch ? selectedBranch.rayIdx : 0;
          if (state.secondaryDecayChannel === "all" && exactChannels.length > 0) {
            isSuperpositionDecay = true;
            const maxSuperCh = isShell0Resonance ? exactChannels.length : Math.min(12, exactChannels.length);
            for (let chIdx = 0; chIdx < maxSuperCh; chIdx++) {
              const ch = exactChannels[chIdx];
              if (!ch.rays || ch.rays.length === 0) continue;
              const rIdx = (baseRayIdx + chIdx + ((oc.trackId || 1) - 1)) % ch.rays.length;
              emittedDecayRays.push(ch.rays[rIdx]);
            }
          } else if (exactChannels.length > 0) {
            let chosenChan = exactChannels.find(c => c.key === state.secondaryDecayChannel) || null;
            if (!chosenChan && state.secondaryDecayChannel) {
              const selIds = state.secondaryDecayChannel.split("+");
              const selTuples = selIds.map(id => PARTICLE_DICTIONARY[id]?.baseTuple).filter(Boolean);
              if (selTuples.length === selIds.length && selTuples.length >= 2) {
                const isCptMirror = (ray) => {
                  if (ray.length !== selTuples.length) return false;
                  const used = new Array(selTuples.length).fill(false);
                  return ray.every(d => {
                    const idx = selTuples.findIndex((t, k) => !used[k] && eqGStar(mulGStar(d.species.baseTuple, t), [0, 0, 0, 0]));
                    if (idx < 0) return false;
                    used[idx] = true;
                    return true;
                  });
                };
                chosenChan = exactChannels.find(c => isCptMirror(c.rays[0])) || null;
              }
            }
            chosenChan = chosenChan || exactChannels[0] || null;
            if (chosenChan && chosenChan.rays.length > 0) {
              const rIdx = (baseRayIdx + ((oc.trackId || 1) - 1)) % chosenChan.rays.length;
              emittedDecayRays.push(chosenChan.rays[rIdx]);
            }
          }
        } else {
          // Confined quark pair re-overlap: find an on-shell multi-body self-closing color-singlet channel
          const selfClosingFact = solved.factorizations.find(
            f => f.rays.length > 0 &&
              f.rays[0].length >= 2 &&
              checkChannelKinematics(f.rays[0], sqrtSGeV, solved.isFreePropagation).isOnShell &&
              f.rays[0].every(r => !G2_IS_COLOR_TRIPLET[r.tuple[1]])
          );
          if (selfClosingFact) {
            const rayIdx = selectedBranch ? (selectedBranch.rayIdx % selfClosingFact.rays.length) : 0;
            emittedDecayRays.push(selfClosingFact.rays[rayIdx]);
          }
        }

        if (emittedDecayRays.length > 0) {
          const decayProb = st.totalProb;
          const decPos = isUnstableResonance ? st.centroid.slice() : refAnchor.slice();
          const mSys = isUnstableResonance ? (oc.species.restMassGeV || 0) : sqrtSGeV;
          oc.sites = [];
          stepOverlapVertices.push({ pos: decPos, reactedProb: decayProb * (isUnstableResonance ? 1.0 : 0.5) });
          for (const decayRay of emittedDecayRays) {
            const share = isUnstableResonance
              ? (decayProb / emittedDecayRays.length)
              : (decayProb / decayRay.length);
            const m0_a = decayRay[0]?.species?.restMassGeV || 0;
            const m0_b = decayRay[1]?.species?.restMassGeV || 0;
            const mSumAll = decayRay.reduce((s, r) => s + (r.species.restMassGeV || 0), 0);
            decayRay.forEach((dSt, dIdx) => {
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
              const propC1 = (isShell0Resonance && oc.tuple[0] === id_z1 && decayRay.length === 2 && dIdx === 1)
                ? G1.mul[id_z1][dSt.c1]
                : dSt.c1;
              const kDec = G1_CAYLEY_KERNEL[propC1];
              const effDecScale = kDec.unitStepScale * Math.max(0.38, dBeta);
              const decSites = seedG1Cloud(decPos, kDec.transitions.slice(0, isSuperpositionDecay ? 6 : 10), effDecScale, 0.35, 0.18, share);
              newDecayClouds.push({
                trackId: nextOutTrackId++,
                birthStep: step,
                originPos: decPos.slice(),
                species: dSt.species,
                c1: propC1,
                tuple: dSt.tuple,
                beta: dBeta,
                kinWeight: 1.0 / emittedDecayRays.length,
                isOnShell: true,
                isSecondaryDaughter: isUnstableResonance,
                isCollapsedBranch: Boolean(selectedBranch) && !isSuperpositionDecay,
                sites: decSites
              });
            });
          }
        }
      }
    }
    // Merge any newly nucleated decay clouds into activeOut
    for (const dc of newDecayClouds) {
      const existing = activeOut.find(o => o.species.id === dc.species.id && o.c1 === dc.c1 && o.sites.length > 0);
      if (existing) {
        existing.sites.push(...dc.sites);
      } else {
        activeOut.push(dc);
      }
    }

    // Snapshot current discrete poset slice Sigma_step
    slices.push(snapshotSlice(step, cumulativeReactedProb, stepOverlapVertices, activeIn, activeOut, halfL, selectedBranchSubThresholdGeV, selectedBranchBlockInfo));

    // Advance all active clouds to the next discrete causal slice Sigma_{step + 1} via G1.mul x G2.mul
    if (step < N_CAUSAL_STEPS) {
      const activeColorIn = activeIn.filter(ic => ic.sites.length > 0 && G2_IS_COLOR_TRIPLET[ic.state.tuple[1]]);
      let inColorAnchor = null;
      if (activeColorIn.length >= 2) {
        let cx = 0, cy = 0, cz = 0, wTot = 0;
        for (const ci of activeColorIn) {
          const cst = computeCloudStats(ci.sites);
          cx += cst.centroid[0] * cst.totalProb;
          cy += cst.centroid[1] * cst.totalProb;
          cz += cst.centroid[2] * cst.totalProb;
          wTot += cst.totalProb;
        }
        if (wTot > 1e-6) inColorAnchor = [cx / wTot, cy / wTot, cz / wTot];
      }
      for (const ic of activeIn) {
        ic.sites = propagateCloudOneStep(ic.sites, ic.effC1, ic.state.tuple[1], ic.beta, 0.25, 68, inColorAnchor);
      }
      const outGridRes = selectedBranch ? 0.25 : 0.34;
      const outMaxSites = selectedBranch ? 64 : 14;
      for (const oc of activeOut) {
        if (oc.sites.length > 0) {
          const anchor = G2_IS_COLOR_TRIPLET[oc.tuple[1]]
            ? ((activeColorOut.length >= 2 && outColorAnchor) ? outColorAnchor : oc.originPos)
            : null;
          oc.sites = propagateCloudOneStep(oc.sites, oc.c1, oc.tuple[1], oc.beta, outGridRes, outMaxSites, anchor);
        }
      }
    }
  }

  return slices;
}

function sliceHasActiveParticles(sl) {
  if (!sl) return false;
  let inProbSum = 0;
  for (const ic of sl.incoming) {
    if (ic.sites.length > 0) inProbSum += ic.stats.totalProb;
  }
  if (inProbSum >= 0.02) return true;
  let outProbSum = 0;
  for (const oc of sl.outgoing) {
    if (oc.sites.length > 0) outProbSum += oc.stats.totalProb;
  }
  return outProbSum >= 0.02;
}

let canvas = typeof document !== "undefined" ? document.getElementById("arena-canvas") : null;
let ctx = canvas ? canvas.getContext("2d") : null;

function resizeCanvas() {
  if (!canvas || !ctx) return;
  const rect = canvas.getBoundingClientRect();
  if (rect.width <= 0 || rect.height <= 0) return;
  const dpr = window.devicePixelRatio || 1;
  canvas.width = Math.floor(rect.width * dpr);
  canvas.height = Math.floor(rect.height * dpr);
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
}
if (typeof window !== "undefined") {
  window.addEventListener("resize", resizeCanvas);
}
if (typeof ResizeObserver !== "undefined" && canvas) {
  new ResizeObserver(resizeCanvas).observe(canvas);
}

function project3D(pt, width, height) {
  const cx = pt[0] - ARENA_L * 0.5;
  const cy = pt[1] - ARENA_L * 0.5;
  const cz = pt[2] - ARENA_L * 0.5;

  const cosY = Math.cos(state.yaw), sinY = Math.sin(state.yaw);
  const cosP = Math.cos(state.pitch), sinP = Math.sin(state.pitch);

  const x1 = cx * cosY - cz * sinY;
  const z1 = cx * sinY + cz * cosY;
  const y2 = cy * cosP + z1 * sinP;
  const z2 = -cy * sinP + z1 * cosP;

  const camDist = 2.35 * ARENA_L;
  const fov = Math.min(width, height) * 0.92 * state.zoom;
  const scale = fov / (camDist + z2);

  return {
    x: width * 0.5 + x1 * scale,
    y: height * 0.5 - y2 * scale,
    depth: z2,
    scale
  };
}

function computeInterpolatedClouds(slices, exactStep) {
  const maxIdx = Math.max(0, slices.length - 1);
  const clamped = Math.max(0, Math.min(maxIdx, exactStep));
  const step0 = Math.floor(clamped);
  const step1 = Math.min(maxIdx, step0 + 1);
  const frac = clamped - step0;
  const s0 = slices[step0];
  const s1 = slices[step1];
  const L = ARENA_L;
  const clampL = (v) => Math.max(0, Math.min(L, v));
  const isActive = (c) => Boolean(c && c.sites && c.sites.length > 0 && c.stats.totalProb >= 1e-4);

  const buildEntry = (cloud, nextCloud) => {
    const c0 = cloud.stats.centroid;
    const p0 = cloud.stats.totalProb;
    if (frac <= 1e-6 || step0 === step1) {
      return { cloud, shift: [0, 0, 0], centroid: c0.slice(), interpProb: p0 };
    }
    if (isActive(nextCloud)) {
      const c1 = nextCloud.stats.centroid;
      const shift = [(c1[0] - c0[0]) * frac, (c1[1] - c0[1]) * frac, (c1[2] - c0[2]) * frac];
      const interpProb = (1 - frac) * p0 + frac * nextCloud.stats.totalProb;
      return {
        cloud,
        shift,
        centroid: [clampL(c0[0] + shift[0]), clampL(c0[1] + shift[1]), clampL(c0[2] + shift[2])],
        interpProb
      };
    }
    // Cloud exits a boundary or decays between step0 and step1: glide smoothly along its
    // G_1 drift to the wall and taper opacity continuously to zero over the full slice step.
    const c1Idx = cloud.effC1 !== undefined ? cloud.effC1 : cloud.c1;
    const k = G1_CAYLEY_KERNEL[c1Idx];
    const beta = Math.max(0, Math.min(1, cloud.beta ?? 1.0));
    const stepScale = (k && k.rawSpeed > 1e-4) ? (k.unitStepScale * beta) : 0;
    const shift = k
      ? [k.meanDrift[0] * stepScale * frac, k.meanDrift[1] * stepScale * frac, k.meanDrift[2] * stepScale * frac]
      : [0, 0, 0];
    const fade = Math.pow(Math.max(0, 1 - frac), 1.35);
    return {
      cloud,
      shift,
      centroid: [clampL(c0[0] + shift[0]), clampL(c0[1] + shift[1]), clampL(c0[2] + shift[2])],
      interpProb: p0 * fade
    };
  };

  const incoming = [];
  for (let i = 0; i < s0.incoming.length; i++) {
    const ic0 = s0.incoming[i];
    if (!isActive(ic0)) continue;
    incoming.push(buildEntry(ic0, s1.incoming[i]));
  }

  const nextOutById = new Map();
  for (const oc1 of s1.outgoing) {
    if (isActive(oc1)) nextOutById.set(oc1.trackId, oc1);
  }
  const seenOutIds = new Set();
  const outgoing = [];
  for (const oc0 of s0.outgoing) {
    if (!isActive(oc0)) continue;
    seenOutIds.add(oc0.trackId);
    outgoing.push(buildEntry(oc0, nextOutById.get(oc0.trackId)));
  }
  if (frac > 0.02 && step1 !== step0) {
    for (const oc1 of s1.outgoing) {
      if (!isActive(oc1) || seenOutIds.has(oc1.trackId)) continue;
      outgoing.push({
        cloud: oc1,
        shift: [0, 0, 0],
        centroid: oc1.stats.centroid.slice(),
        interpProb: oc1.stats.totalProb * frac
      });
    }
  }

  return { step0, step1, frac, incoming, outgoing };
}

function drawArena() {
  if (!canvas || !ctx) return;
  const rect = canvas.getBoundingClientRect();
  const W = rect.width;
  const H = rect.height;
  if (W <= 0 || H <= 0) return;
  ctx.clearRect(0, 0, W, H);

  const L = ARENA_L;
  const halfL = L * 0.5;
  const icoVerts = getIcosahedralQuasicrystalVertices(L);
  const maxHalfDiag = L * 0.866;
  // 1. Faint 3D Aperiodic 600-Cell / 2I Icosahedral Cut-and-Project Quasicrystal Vertices (depth-cued
  const backDots = [], midDots = [], frontDots = [];
  for (const v of icoVerts) {
    const sp = project3D(v, W, H);
    const frontFrac = 0.5 - sp.depth / (2 * maxHalfDiag);
    if (frontFrac < 0.35) backDots.push(sp);
    else if (frontFrac < 0.68) midDots.push(sp);
    else frontDots.push(sp);
  }
  const dotLayers = [
    { pts: backDots, r: TH.dots[0].r, color: TH.dots[0].c },
    { pts: midDots, r: TH.dots[1].r, color: TH.dots[1].c },
    { pts: frontDots, r: TH.dots[2].r, color: TH.dots[2].c }
  ];
  for (const layer of dotLayers) {
    if (layer.pts.length === 0) continue;
    ctx.fillStyle = layer.color;
    ctx.beginPath();
    for (const p of layer.pts) {
      ctx.moveTo(p.x + layer.r, p.y);
      ctx.arc(p.x, p.y, layer.r, 0, Math.PI * 2);
    }
    ctx.fill();
  }

  // 2. Wireframe 3D spatial cube [0, L]^3
  const corners = [
    [0, 0, 0], [L, 0, 0], [L, L, 0], [0, L, 0],
    [0, 0, L], [L, 0, L], [L, L, L], [0, L, L]
  ];
  const edges = [
    [0, 1], [1, 2], [2, 3], [3, 0],
    [4, 5], [5, 6], [6, 7], [7, 4],
    [0, 4], [1, 5], [2, 6], [3, 7]
  ];
  const edgeRenderList = edges.map(([i, j]) => {
    const p1 = project3D(corners[i], W, H);
    const p2 = project3D(corners[j], W, H);
    const avgDepth = 0.5 * (p1.depth + p2.depth);
    // frontFrac = 1 at front-most edge (avgDepth < 0), 0 at back-most edge (avgDepth > 0)
    const frontFrac = Math.max(0, Math.min(1, 0.5 - avgDepth / (2 * maxHalfDiag)));
    return { p1, p2, avgDepth, frontFrac };
  }).sort((a, b) => b.avgDepth - a.avgDepth);
  for (const e of edgeRenderList) {
    ctx.lineWidth = 0.9 + 1.1 * e.frontFrac;
    ctx.strokeStyle = TH.edgeRgba((0.18 + 0.44 * e.frontFrac).toFixed(2));
    ctx.beginPath(); ctx.moveTo(e.p1.x, e.p1.y); ctx.lineTo(e.p2.x, e.p2.y); ctx.stroke();
  }

  ctx.font = TH.axisFont;
  ctx.fillStyle = TH.axisCol;
  const px = project3D([L + 0.35, 0, 0], W, H);
  const py = project3D([0, L + 0.35, 0], W, H);
  const pz = project3D([0, 0, L + 0.35], W, H);
  ctx.fillText(T.ax[0], px.x, px.y);
  ctx.fillText(T.ax[1], py.x, py.y);
  ctx.fillText(T.ax[2], pz.x, pz.y);

  if (!currentSimulation || !currentSimulation.posetHistory) return;

  const t = state.arenaTime;
  const slices = currentSimulation.posetHistory;
  // Map t in [0, T_max] to discrete causal step index stepIdx in [0..N_CAUSAL_STEPS]
  const exactStep = Math.max(0, Math.min(N_CAUSAL_STEPS, t / STEP_DT));
  const useInterp = Boolean(state.interpolateClouds);
  const stepIdx = Math.min(N_CAUSAL_STEPS, useInterp ? Math.floor(exactStep) : Math.round(exactStep));
  const curSlice = slices[stepIdx];

  // 3. Optional G_1 Conjugacy-Class Reference Orbits ([t] in 12_a, [s] in 20_a, [r] in 30_a)
  if (state.showShells) {
    const radScale = 0.24 * L;
    for (let c1 = 0; c1 < G1.order; c1++) {
      const sh = G1_SHELL[c1];
      if (sh !== 1 && sh !== 2 && sh !== 4) continue;
      const v = G1_VEC[c1];
      const pt = [halfL + v[0] * radScale, halfL + v[1] * radScale, halfL + v[2] * radScale];
      if (pt[0] >= 0 && pt[0] <= L && pt[1] >= 0 && pt[1] <= L && pt[2] >= 0 && pt[2] <= L) {
        const sp = project3D(pt, W, H);
        ctx.beginPath();
        ctx.arc(sp.x, sp.y, 1.8, 0, Math.PI * 2);
        ctx.fillStyle = TH.shellFill[sh] || TH.shellFill[1];
        ctx.fill();
      }
    }
  }

  // 4. Optional Worldline Trails: draw historical expectation-value paths <x(t_0)> -> ... -> <x(t_n)>
  if (state.showTrails && stepIdx > 0) {
    const isAwayFromBorder = (c, rms) => {
      const margin = Math.max(0.85, 0.25 + 1.5 * rms);
      return (
        c[0] >= margin && c[0] <= L - margin &&
        c[1] >= margin && c[1] <= L - margin &&
        c[2] >= margin && c[2] <= L - margin
      );
    };

    currentSimulation.incomingStates.forEach((st, idx) => {
      ctx.beginPath();
      let started = false;
      let endVertexPos = null;
      for (let s = 0; s <= stepIdx; s++) {
        const ic = slices[s].incoming[idx];
        if (!ic) continue;
        if (ic.lastOverlapPos) endVertexPos = ic.lastOverlapPos;
        if (ic.stats.totalProb < 0.02) continue;
        if (!isAwayFromBorder(ic.stats.centroid, ic.stats.rmsWidth)) continue;
        const p = project3D(ic.stats.centroid, W, H);
        if (!started) { ctx.moveTo(p.x, p.y); started = true; }
        else ctx.lineTo(p.x, p.y);
      }
      if (started && endVertexPos) {
        const pv = project3D(endVertexPos, W, H);
        ctx.lineTo(pv.x, pv.y);
      }
      if (started) {
        ctx.strokeStyle = st.species.color;
        ctx.globalAlpha = 0.45;
        ctx.lineWidth = 1.6;
        ctx.setLineDash([4, 3]);
        ctx.stroke();
        ctx.setLineDash([]);
        ctx.globalAlpha = 1.0;
      }
    });

    // Outgoing particle worldline trails (stop once the cloud reaches the arena border / begins clipping)
    const outTracks = new Map();
    for (let s = 0; s <= stepIdx; s++) {
      const minTrailProb = Math.min(0.005, 0.25 / Math.max(1, slices[s].outgoing.length));
      for (const oc of slices[s].outgoing) {
        if (oc.stats.totalProb < minTrailProb) continue;
        let trk = outTracks.get(oc.trackId);
        if (!trk) {
          trk = {
            color: oc.species.color,
            isCollapsed: oc.isCollapsedBranch,
            peakProb: oc.stats.totalProb,
            clipped: false,
            points: oc.originPos ? [oc.originPos] : []
          };
          outTracks.set(oc.trackId, trk);
        }
        if (trk.clipped) continue;
        if (oc.stats.totalProb > trk.peakProb) trk.peakProb = oc.stats.totalProb;
        if (
          oc.stats.totalProb < trk.peakProb * 0.985 ||
          !isAwayFromBorder(oc.stats.centroid, oc.stats.rmsWidth)
        ) {
          trk.clipped = true;
          continue;
        }
        trk.points.push(oc.stats.centroid);
      }
    }
    for (const trk of outTracks.values()) {
      if (trk.points.length < 2) continue;
      ctx.beginPath();
      trk.points.forEach((pt, i) => {
        const p = project3D(pt, W, H);
        if (i === 0) ctx.moveTo(p.x, p.y);
        else ctx.lineTo(p.x, p.y);
      });
      ctx.strokeStyle = trk.color;
      ctx.globalAlpha = trk.isCollapsed ? 0.55 : 0.34;
      ctx.lineWidth = trk.isCollapsed ? 1.7 : 1.25;
      ctx.setLineDash([4, 3]);
      ctx.stroke();
      ctx.setLineDash([]);
      ctx.globalAlpha = 1.0;
    }
  }

  // 5. Collect all active 3D probability cloud voxels (discrete slice or optional inter-slice interpolation)
  const voxels = [];
  let totalActiveSites = 0;
  let totalDiamondsDrawn = 0;
  const clampL = (v) => Math.max(0, Math.min(L, v));
  const interp = useInterp
    ? computeInterpolatedClouds(slices, exactStep)
    : {
      incoming: curSlice.incoming
        .filter(c => c.stats.totalProb >= 1e-4)
        .map(cloud => ({ cloud, shift: [0, 0, 0], centroid: cloud.stats.centroid, interpProb: cloud.stats.totalProb })),
      outgoing: curSlice.outgoing
        .filter(c => c.stats.totalProb >= 1e-4)
        .map(cloud => ({ cloud, shift: [0, 0, 0], centroid: cloud.stats.centroid, interpProb: cloud.stats.totalProb }))
    };

  const pushCloudVoxels = (entries, isOutgoing) => {
    const numClouds = Math.max(1, entries.length);
    for (const entry of entries) {
      const { cloud, shift, interpProb } = entry;
      if (interpProb < 1e-4) continue;
      const color = cloud.state ? cloud.state.species.color : cloud.species.color;
      const rgb = hexToRgb(color);
      const maxP = cloud.stats.maxProb;
      const diamondCutoffIdx = isOutgoing && !cloud.isCollapsedBranch ? 3 : 22;
      const visualCloudProb = (isOutgoing && !cloud.isCollapsedBranch)
        ? Math.min(1.0, interpProb * numClouds * 0.45)
        : Math.min(1.0, interpProb);

      const useSqrtLift = state.renderSqrtLift !== false;
      const minRelAmp = useSqrtLift ? 0.08 : 0.01;
      cloud.sites.forEach((site, sIdx) => {
        const rawRel = Math.max(0, site.prob / maxP);
        const relAmp = useSqrtLift ? Math.sqrt(rawRel) : rawRel;
        if (relAmp < minRelAmp) return;
        const pos = useInterp
          ? [clampL(site.pos[0] + shift[0]), clampL(site.pos[1] + shift[1]), clampL(site.pos[2] + shift[2])]
          : site.pos;
        const proj = project3D(pos, W, H);
        totalActiveSites++;
        voxels.push({
          site,
          shift,
          proj,
          color,
          rgb,
          relAmp,
          cloudProb: visualCloudProb,
          drawDiamond: state.showDiamonds && stepIdx > 0 && sIdx < diamondCutoffIdx
        });
      });
    }
  };

  pushCloudVoxels(interp.incoming, false);
  pushCloudVoxels(interp.outgoing, true);

  // Sort 3D probability cloud voxels back-to-front by camera depth for true volumetric blending
  voxels.sort((a, b) => b.proj.depth - a.proj.depth);

  // Render 2-step G1.mul[a][b] = c1 causal diamond links inside the active probability clouds
  for (const v of voxels) {
    if (!v.drawDiamond) continue;
    const pPrev = project3D(useInterp
      ? [clampL(v.site.prevPos[0] + v.shift[0]), clampL(v.site.prevPos[1] + v.shift[1]), clampL(v.site.prevPos[2] + v.shift[2])]
      : v.site.prevPos, W, H);
    const pMid = project3D(useInterp
      ? [clampL(v.site.midPos[0] + v.shift[0]), clampL(v.site.midPos[1] + v.shift[1]), clampL(v.site.midPos[2] + v.shift[2])]
      : v.site.midPos, W, H);
    const pCur = v.proj;
    ctx.beginPath();
    ctx.moveTo(pPrev.x, pPrev.y);
    ctx.lineTo(pMid.x, pMid.y);
    ctx.lineTo(pCur.x, pCur.y);
    ctx.strokeStyle = v.color;
    ctx.globalAlpha = (0.14 + 0.38 * v.relAmp) * Math.min(1.0, v.cloudProb);
    ctx.lineWidth = 1.05;
    ctx.stroke();

    ctx.beginPath();
    ctx.arc(pMid.x, pMid.y, 1.5, 0, Math.PI * 2);
    ctx.fillStyle = v.color;
    ctx.fill();
    ctx.globalAlpha = 1.0;
    totalDiamondsDrawn++;
  }

  // Render volumetric 3D probability density cloud rho(x, t_n) = |psi(x, t_n)|^2
  const useSqrtLift = state.renderSqrtLift !== false;
  if (state.renderGlow !== false) {
    ctx.save();
    ctx.globalCompositeOperation = "screen";
    for (const v of voxels) {
      const [r, g, b] = v.rgb;
      const persp = Math.max(0.55, Math.min(1.65, v.proj.scale / 22));
      const cloudRadius = (7.0 + 18.0 * v.relAmp) * persp;
      const alphaCore = (useSqrtLift ? (0.06 + 0.30 * (v.relAmp ** 1.5)) : (0.36 * v.relAmp)) * Math.min(1.0, v.cloudProb);

      const grad = ctx.createRadialGradient(v.proj.x, v.proj.y, 0.5, v.proj.x, v.proj.y, cloudRadius);
      grad.addColorStop(0.0, `rgba(${r}, ${g}, ${b}, ${alphaCore.toFixed(3)})`);
      grad.addColorStop(0.45, `rgba(${r}, ${g}, ${b}, ${(alphaCore * 0.45).toFixed(3)})`);
      grad.addColorStop(1.0, `rgba(${r}, ${g}, ${b}, 0.0)`);

      ctx.fillStyle = grad;
      ctx.beginPath();
      ctx.arc(v.proj.x, v.proj.y, cloudRadius, 0, Math.PI * 2);
      ctx.fill();
    }
    ctx.restore();
  }

  // Render discrete Z[phi]^3 quasicrystal poset vertices inside the probability cloud
  for (const v of voxels) {
    const nodeRadius = 1.2 + 2.1 * v.relAmp;
    ctx.beginPath();
    ctx.arc(v.proj.x, v.proj.y, nodeRadius, 0, Math.PI * 2);
    ctx.fillStyle = v.color;
    ctx.globalAlpha = (useSqrtLift ? (0.28 + 0.65 * v.relAmp) : (0.93 * v.relAmp)) * Math.min(1.0, v.cloudProb);
    ctx.fill();
  }
  ctx.globalAlpha = 1.0;

  // Render active 3D overlap reaction vertex flash only when Radial glow sprites are enabled
  if (state.renderGlow !== false) {
    for (const ov of curSlice.overlapVertices) {
      const pv = project3D(ov.pos, W, H);
      const flashR = 14 + 24 * Math.min(1.0, ov.reactedProb * 2.5);
      const grad = ctx.createRadialGradient(pv.x, pv.y, 1, pv.x, pv.y, flashR);
      grad.addColorStop(0, TH.flash[0]);
      grad.addColorStop(0.4, TH.flash[1]);
      grad.addColorStop(1, TH.flash[2]);
      ctx.fillStyle = grad;
      ctx.beginPath();
      ctx.arc(pv.x, pv.y, flashR, 0, Math.PI * 2);
      ctx.fill();
    }
  }

  // 6. State labels positioned at emergent expectation values <x(t_n)> (or interpolated <x(t)>)
  if (state.showLabels) {
    const inMinProb = useInterp ? 0.02 : 0.04;
    interp.incoming.forEach((entry, idx) => {
      if (entry.interpProb < inMinProb) return;
      const ic = entry.cloud;
      const cp = project3D(entry.centroid, W, H);
      ctx.font = TH.lblFont;
      ctx.fillStyle = TH.lblCol;
      if (useInterp) ctx.globalAlpha = Math.min(1.0, entry.interpProb / 0.14);
      ctx.fillText(T.stLbl(ic.state.species.symbol, ic.state.tuple, ic.beta ?? 1.0, ic.state.species.restMassGeV <= 0), cp.x + 25, cp.y - 7 + idx * 13);
    });

    if (state.selectedBranch || (interp.outgoing.length > 0 && interp.outgoing.every(e => e.cloud.isCollapsedBranch))) {
      const outMinProb = useInterp ? 0.02 : 0.03;
      interp.outgoing.forEach((entry, idx) => {
        if (entry.interpProb < outMinProb) return;
        const oc = entry.cloud;
        const cp = project3D(entry.centroid, W, H);
        ctx.font = TH.lblFont;
        ctx.fillStyle = TH.lblCol;
        if (useInterp) ctx.globalAlpha = Math.min(1.0, entry.interpProb / 0.14);
        ctx.fillText(T.stLbl(oc.species.symbol, oc.tuple, oc.beta ?? 1.0, oc.species.restMassGeV <= 0), cp.x + 25, cp.y - 7 + idx * 13);
      });
    } else if (interp.outgoing.length > 0 && curSlice.cumulativeReactedProb > 0.05) {
      const labeledSpecies = new Set();
      const minLabelProb = Math.min(0.005, 0.25 / Math.max(1, interp.outgoing.length));
      for (const entry of interp.outgoing) {
        const oc = entry.cloud;
        if (labeledSpecies.has(oc.species.id) || entry.interpProb < minLabelProb) continue;
        labeledSpecies.add(oc.species.id);
        const cp = project3D(entry.centroid, W, H);
        ctx.font = TH.cloudFont;
        ctx.fillStyle = oc.species.color;
        if (useInterp) ctx.globalAlpha = Math.min(1.0, entry.interpProb / Math.max(0.06, minLabelProb * 4));
        ctx.fillText(T.clLbl(oc.species.symbol, oc.c1, oc.isOnShell, oc.beta ?? 1.0, oc.species.restMassGeV <= 0), cp.x + 22, cp.y - 5);
      }
    }
    ctx.globalAlpha = 1.0;
  }

  return { stepIdx, totalActiveSites, totalDiamondsDrawn, curSlice };
}

// Pure headless simulation runner (shared by index.html and minimal.html)
function runCayleySimulation() {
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
    const kin = computeBeamKinematics(sp, state.slots[i].energySlider);
    incomingStates.push({ species: sp, c1, tuple, slotIdx: i, kinematics: kin, energySlider: state.slots[i].energySlider });
  }

  // Cancellation-free invariant center-of-mass energy sqrt(s) = sqrt(sum m_i^2 + 2 sum_{i<j} (E_i E_j
  let sInvariant = 0;
  const inDirs = incomingStates.map(st => {
    const v = G1_VEC[st.c1];
    const vNorm = Math.hypot(v[0], v[1], v[2]);
    return vNorm > 1e-6 ? [v[0] / vNorm, v[1] / vNorm, v[2] / vNorm] : [0, 0, 0];
  });
  for (let i = 0; i < incomingStates.length; i++) {
    const mi = incomingStates[i].species.restMassGeV || 0;
    const Ei = incomingStates[i].kinematics.energyGeV;
    const pi = incomingStates[i].kinematics.momentumGeV;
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
  const sqrtSGeV = incomingStates.length === 1 ? incomingStates[0].kinematics.energyGeV : Math.sqrt(Math.max(0, sInvariant));

  const solved = solveCayleyVertexFactorizations(incomingStates);
  solved.sqrtSGeV = sqrtSGeV;

  // Detect any active on-shell unstable daughter with exact mulGStar secondary decays:
  // Shell-0 resonances in all modes, plus any unstable color-singlet daughter (K, pi, mu, tau, n, W) when a branch is selected.
  let secondaryResInfo = null;
  if (!solved.isSingleParticleDecay) {
    const activeFacts = state.selectedBranch && solved.factorizations[state.selectedBranch.factIdx]
      ? [solved.factorizations[state.selectedBranch.factIdx]]
      : solved.factorizations;
    for (const fact of activeFacts) {
      const sampleRay = (state.selectedBranch && fact.rays && fact.rays.length > 0)
        ? fact.rays[state.selectedBranch.rayIdx % fact.rays.length]
        : (fact.rays && fact.rays[0]);
      if (!sampleRay) continue;
      if (!checkChannelKinematics(sampleRay, sqrtSGeV, solved.isFreePropagation).isOnShell) continue;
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

  lastDefaultSecondaryChannel = secondaryResInfo && secondaryResInfo.channels.length > 0
    ? "all"
    : "";
  if (secondaryResInfo && state.secondaryDecayChannel !== "off" && state.secondaryDecayChannel !== "all") {
    const validKeys = new Set(secondaryResInfo.channels.map(c => c.key));
    if (!validKeys.has(state.secondaryDecayChannel)) {
      state.secondaryDecayChannel = "all";
    }
  }

  const tChannelPlan = findExactTChannelExchangePlan(incomingStates, solved, state.selectedBranch);
  const posetHistory = evolveCausalPosetArena(incomingStates, solved, state.selectedBranch, tChannelPlan);
  currentSimulation = { incomingStates, solved, posetHistory, secondaryResInfo, tChannelPlan };
  return currentSimulation;
}

function advanceArenaTime(dtSec) {
  let nextT = state.arenaTime + dtSec * 1.85 * state.speed;
  const slices = currentSimulation && currentSimulation.posetHistory;
  const nextStepIdx = slices
    ? Math.min(N_CAUSAL_STEPS, Math.round(Math.max(0, Math.min(N_CAUSAL_STEPS, nextT / STEP_DT))))
    : 0;
  if (
    nextT >= ARENA_T_MAX ||
    (nextStepIdx > 0 && slices && !sliceHasActiveParticles(slices[nextStepIdx]))
  ) {
    nextT = 0.0;
  }
  state.arenaTime = Math.max(0, Math.min(ARENA_T_MAX, nextT));
  return state.arenaTime;
}

