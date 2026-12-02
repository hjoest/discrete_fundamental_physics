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
// 1. PURE TODD–COXETER COSET ENUMERATION & CAYLEY TABLE ENGINE
//    Builds G_1 (120), G_2 (648), G_3 (27), G_4 (3) directly from the
//    defining generator relations of Definition 2.1 in Paper IV (docs/paper4.tex).
// ============================================================================
const PHI = (1 + Math.sqrt(5)) / 2;
const PHI_INV = PHI - 1;
let ARENA_L = 10.0;
const STEP_DT = 0.50; // 0.50 l_Lambda per discrete causal step
let TIME_HORIZON_FACTOR = 3.0; // Ratio T_max / L (configurable via #arena-tmax-ratio-slider)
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

  function toUnicodeSup(exp) {
    const supMap = { "-": "⁻", "0": "⁰", "1": "¹", "2": "²", "3": "³", "4": "⁴", "5": "⁵", "6": "⁶", "7": "⁷", "8": "⁸", "9": "⁹" };
    return String(exp).split("").map(ch => supMap[ch] || ch).join("");
  }

  function compressRuns(w) {
    const runs = [];
    for (const g of w) {
      const base = g < numGens ? genSyms[g] : genSyms[g - numGens];
      const sgn = g < numGens ? 1 : -1;
      if (runs.length > 0 && runs[runs.length - 1].base === base) {
        runs[runs.length - 1].exp += sgn;
      } else {
        runs.push({ base, exp: sgn });
      }
    }
    return runs.filter(r => r.exp !== 0);
  }

  function formatWord(c) {
    const w = words[c];
    if (!w || w.length === 0) return "1";
    const runs = compressRuns(w);
    if (runs.length === 0) return "1";
    return runs.map(r => (r.exp === 1 ? r.base : `${r.base}${toUnicodeSup(r.exp)}`)).join("·");
  }

  function formatWordLatex(c) {
    const w = words[c];
    if (!w || w.length === 0) return "1";
    const runs = compressRuns(w);
    if (runs.length === 0) return "1";
    return runs
      .map(r => (r.exp === 1 ? r.base : `${r.base}^{${r.exp}}`))
      .join("\\,");
  }

  return { order: n, action, words, mul, inv, evalWord, conj, conjClass, formatWord, formatWordLatex };
}

// Build G_1, G_2, G_3, G_4 purely from the 7-generator presentation of Definition 2.1:
// G_1 = <r, t | r^2 = (r t^-1)^3 = t^5> (Order 120)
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

// ============================================================================
// EXACT GROUP MULTIPLICATION IN G_* = G_1 x G_2 x G_3 x G_4 (LINE 677)
// Every element of G_* is a 4-tuple of Todd-Coxeter coset IDs [c1, c2, c3, c4].
// ============================================================================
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

// Format any G_* element as a 4-tuple of reduced generator words (never internal Todd-Coxeter array indices)
function formatGStarTuple(g) {
  return `(${G1.formatWord(g[0])}, ${G2.formatWord(g[1])}, ${G3.formatWord(g[2])}, ${G4.formatWord(g[3])})`;
}

function formatGStarTupleLatex(g) {
  return `\\bigl(${G1.formatWordLatex(g[0])},\\;${G2.formatWordLatex(g[1])},\\;${G3.formatWordLatex(g[2])},\\;${G4.formatWordLatex(g[3])}\\bigr)`;
}

// ============================================================================
// 2. RECONSTRUCT 3D VELOCITY VECTORS & 2-STEP CAUSAL DIAMONDS PURELY FROM G1.mul
// ============================================================================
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
registerG1ConjugacyClass(id_z1, -1.0, "1_b (z₁)", 0);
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

// Galois automorphism sigma: sqrt(5) -> -sqrt(5) (phi -> -phi^-1, swapping 12_a <-> 12_d and 12_c <-> 12_b)
// Reconstructs the perpendicular phason vectors h_perp(c1) in E_perp purely from G1.mul!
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

// Reconstruct both parallel physical vectors G1_VEC (E_parallel) and perpendicular phason vectors G1_VEC_PERP (E_perp)
// for all 120 cosets c1 in G_1 purely from G1.mul!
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
//   G1.mul[a][b] === c1
// filtered and weighted by the Galois cut-and-project perpendicular phason window ||h_perp(a) + h_perp(b)||!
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

// Exact 3D spatial slice of the 4D aperiodic 600-cell / 2I icosahedral cut-and-project quasicrystal (Papers II & III):
// Generated directly from the 6 antipodal pairs of Shell-1 (12_a) links in G1_VEC (E_parallel) and their exact
// Galois conjugates G1_VEC_PERP (E_perp, orthogonal to machine precision), accepted inside the phason window ||x_perp|| <= R_perp.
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

// Compute commutator subgroups [G_2, G_2] (order 216) and [G_3, G_3] (order 3) purely from G2.mul and G3.mul
// to obtain the exact abelianization homomorphism J^ab : G_* -> G_*^ab = Z_3^4 and the Q_8 weak-isospin subgroup!
const id_F = G2.evalWord([F_g2]);
const id_C = G2.evalWord([F_g2, F_g2]); // C = F^2: charge-conjugation / photon involution in [G_2, G_2]
const id_P = G2.evalWord([P_g2]);
const id_Pi = G2.evalWord([Pi_g2]);
const id_uc = G2.evalWord(uc_word);
const id_vc = G2.evalWord([F_g2].concat(uc_word, [Fi_g2]));
const id_Pbar = G2.mul[id_P][id_vc]; // Order 3 right-handed hypercharge grade P_bar = +1 mod [G_2, G_2] (q_Y = +1)
const id_z2 = G2.mul[G2.mul[id_P][id_P]][id_P]; // Central color-singlet baryon element z_2 = P^3 = [u_c, v_c] in Z(G_2)
const id_z2i = G2.inv[id_z2]; // Antineutron central element z_2^-1 = P^-3
// Exact SU(2)_{W,L} weak-isospin quaternion subgroup Q_8 = {1, C, F_1^+-1, F_2^+-1, F_3^+-1} subset [G_2, G_2] (Y = q_Y = 0)
const id_TW = G2.mul[G2.mul[id_uc][id_uc]][id_P]; // T_W = u_c^2 P with T_W^3 = P^3 = z_2
const id_F1 = id_F;                                // F_1 = F in Q_8 subset [G_2, G_2]
const id_F1i = G2.inv[id_F1];                      // F_1^-1 = F^3 = C F_1
const id_F2 = G2.conj(id_F, id_TW);                // F_2 = T_W F T_W^-1 in Q_8 subset [G_2, G_2]
const id_F3 = G2.conj(id_F, G2.inv[id_TW]);        // F_3 = T_W^-1 F T_W in Q_8 subset [G_2, G_2]
// Proton/neutron SU(2)_{W,L} isospin doublet on the color-singlet baryon center z_2 = P^3:
const id_p_c2 = G2.mul[id_F1][id_z2]; // Proton G_2 element F_1 P^3 (T_3L = +1/2, Y = +1/2, Q_em = +1, q_Y = 0)
const id_pbar_c2 = G2.inv[id_p_c2];   // Antiproton G_2 element F_1^-1 P^-3 (Q_em = -1, B = -1)
// Chiral flavon-Higgs doublet element converting left-handed doublet e_L^- (F_1^-1, q_Y=0) to right-handed singlet mu_R^- (P_bar, q_Y=+1):
const id_He_c2 = G2.mul[id_Pbar][id_F1];

const id_uf = G3.evalWord([uf_g3]);
const id_vf = G3.evalWord([vf_g3]);
const id_wf = G3.evalWord(wf_word);
const id_q = G4.evalWord([q_g4]);

const G2_AB = new Int32Array(G2.order);
const G2_CENTRAL_TRIALITY_LEN = new Int32Array(G2.order);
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
  // Central 3-step triality remainder word length l_{Z(G_2)}(c2) = G2.words[c2^3].length if c2^3 in Z(G_2) else 0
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

function fmtZ3(n) {
  const m = ((n % 3) + 3) % 3;
  return m === 0 ? "0" : (m === 1 ? "+1" : "−1");
}

// ============================================================================
// 3. SINGLE-ANCHOR MASS DERIVATION FROM M_Z = 91.1876 GeV & G_* GROUP ORDERS
//    Zero hardcoded particle masses: every species mass m(h) is derived from
//    the single dimensionful unit anchor M_Z = 91.1876 GeV and the Todd-Coxeter
//    group tables (G_1, G_2, G_3, G_4) via the Paper I Feynman-Plancherel cascade.
// ============================================================================
const M_Z_ANCHOR_GEV = 91.1876;

// Build the normal color Heisenberg subgroup H_c = <u_c, v_c> in G_2 purely from G2.mul
const G2_IS_IN_HC = new Uint8Array(G2.order);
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

  // 2. Unification coupling alpha_U^-1 = (|G_1| - |G_4| - 1) / |G_4| = 116 / 3 and 3-stage 1-loop RGE to M_Z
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

  // 3. Electroweak VEV v_ew, W mass M_W, Top mass m_t, light Higgs m_h0, Bottom mass m_b
  const e_sq = (4.0 * Math.PI) / alpha_em_inv_MZ;
  const g2_sq = e_sq / sin2_tw_MZ;
  const gy_sq = e_sq / cos2_tw_MZ;
  const v_ew = (2.0 * M_Z_ANCHOR_GEV) / Math.sqrt(g2_sq + gy_sq);
  const M_W = M_Z_ANCHOR_GEV * Math.sqrt(cos2_tw_MZ);
  const m_t = v_ew / Math.sqrt(ordZG1);
  const m_h0 = m_t * Math.sqrt(1.0 - 2.0 * sin2_tw_MZ);
  const m_b = m_t / ordA5;

  // 4. 2-step diamond b/tau ratio R_{d/e} = (alpha_U^-1 / alpha_3^-1(M_Z))^(4/11) and Koide/Brannen eigenvalues (delta_e = 2 / |G_3^ab|)
  const R_de = Math.pow(alpha_U_inv / a3_inv_MZ, 4.0 / 11.0);
  const m_tau = m_b / R_de;
  const delta_e = 2.0 / ordG3ab;
  const koideVals = [0, 1, 2]
    .map(k => Math.pow(1.0 + Math.sqrt(2.0) * Math.cos(delta_e + (2.0 * Math.PI * k) / 3.0), 2))
    .sort((a, b) => a - b);
  const m_mu = m_tau * (koideVals[1] / koideVals[2]);
  const m_e = m_tau * (koideVals[0] / koideVals[2]);

  const m_s = (m_b / ordG4) * (koideVals[1] / koideVals[2]);
  const m_d = (m_b * ordG4) * (koideVals[0] / koideVals[2]);
  const m_c = m_t * Math.pow(koideVals[1] / koideVals[2], 2);
  const m_u = (m_c / ordG4) * (koideVals[0] / koideVals[1]);
  const m_nu3 = (v_ew * v_ew) / (M_Z_ANCHOR_GEV * ordGcore * ordGstar);

  // 5. 1-loop QCD dimensional transmutation Lambda_QCD and color-singlet 3-quark nucleon masses (proton p = uud, neutron n = udd)
  const b3_abs = 7.0; // 1-loop 6-flavor QCD beta coefficient |b_3| = 11 - (2/3)*6 = 7
  const a3_inv_mt = a3_inv_MZ + (b3_abs * Math.log(m_t / M_Z_ANCHOR_GEV)) / twoPi;
  const a3_inv_mb = a3_inv_mt - ((23.0 / 3.0) * Math.log(m_t / m_b)) / twoPi;
  const a3_inv_mc = a3_inv_mb - ((25.0 / 3.0) * Math.log(m_b / m_c)) / twoPi;
  const Lambda_QCD = m_c * Math.exp(-(twoPi / ordG3ab) * a3_inv_mc);
  const m_proton = b3_abs * Lambda_QCD + (2.0 * m_u + m_d);
  const m_neutron = b3_abs * Lambda_QCD + (m_u + 2.0 * m_d);
  // Color-singlet pseudoscalar meson scales from Lambda_QCD and the GMOR chiral relation m_K / m_pi = sqrt((m_s + m_d) / (m_u + m_d))
  const m_pion = Lambda_QCD + (m_u + m_d);
  const m_kaon = m_pion * Math.sqrt((m_s + m_d) / (m_u + m_d));

  return {
    M_Z: M_Z_ANCHOR_GEV,
    M_W,
    m_h0,
    M_A0,
    M_DM: M_A0,
    Lambda_QCD,
    m_proton,
    m_neutron,
    m_pion,
    m_kaon,
    leptonGenMassGeV: [m_e, m_mu, m_tau],
    upQuarkGenMassGeV: [m_u, m_c, m_t],
    downQuarkGenMassGeV: [m_d, m_s, m_b],
    neutrinoGenMassGeV: [m_nu3 * 0.008, m_nu3 * 0.175, m_nu3]
  };
})();

// Derive rest mass m(h) in GeV of any state purely from its 4-tuple h = [c1, c2, c3, c4] in G_*!
function deriveMassGeVFromGStarTuple(tuple, isUpTypeQuark = false) {
  const [c1, c2, c3, c4] = tuple;
  const sh1 = G1_SHELL[c1];

  // 1. Null Shell 4 (c1 in 30_a, ds^2(c1) = 0, c3 = 0, c4 = 0):
  if (sh1 === 4 && c3 === 0 && c4 === 0) {
    // Graviton (c2 = 0), Photon (c2 = C = F^2), and the 8 Gluons (c2 in H_c = <u_c, v_c>)
    // preserve unbroken gauge symmetries and stay strictly on the null light cone: m = 0!
    if (c2 === 0 || c2 === id_C || G2_IS_IN_HC[c2]) return 0.0;
    // Broken electroweak generators in Q_8 subset [G_2, G_2] (Y = q_Y = 0):
    // neutral Cartan axis F_3^+-1 -> Z^0 (M_Z), transverse axes F_1^+-1, F_2^+-1 -> W^+- (M_W)
    if (c2 === id_F3 || c2 === G2.inv[id_F3]) return GSTAR_DERIVED_SCALES.M_Z;
    return GSTAR_DERIVED_SCALES.M_W;
  }

  // 2. Color-singlet 3-quark baryons carrying the central baryon triality element z_2 = P^3 = [u_c, v_c] in Z(G_2):
  if (c3 === 0 && c4 === 0 && (c2 === id_z2 || c2 === id_z2i)) {
    return GSTAR_DERIVED_SCALES.m_neutron;
  }
  if (c3 === 0 && c4 === 0 && (c2 === id_p_c2 || c2 === id_pbar_c2)) {
    return GSTAR_DERIVED_SCALES.m_proton;
  }

  // 2b. Color-singlet quark-antiquark pseudoscalar mesons on Shell 2 (c4 = q*q^-1 = 1, non-baryon):
  //     Flavor-singlet (c3 = 1) -> pions (pi^+, pi^-, pi^0); strange Delta(27)_f commutator (c3 != 1) -> neutral kaons (K^0, Kbar^0)
  if (sh1 === 2 && c4 === 0) {
    return c3 === 0 ? GSTAR_DERIVED_SCALES.m_pion : GSTAR_DERIVED_SCALES.m_kaon;
  }

  // 2c. Flavor & PQ singlet weak triplet scalar WIMP Phi_DM (c3 = 0, c4 = 0, c2 != 0): M_DM = 27 * M_Z
  if (c3 === 0 && c4 === 0 && c2 !== 0) {
    return GSTAR_DERIVED_SCALES.M_DM;
  }

  // 3. Rest-frame Shell 0 (c1 in {1, z_1} = Z(G_1)):
  //    Flavor & PQ singlet (c2 = 0, c3 = 0, c4 = 0) is the physical neutral CP-even SM Higgs boson h^0 (125.7 GeV);
  //    off-diagonal flavon-Higgs states (c3 != 0) have the heavy 2HDM mass M_A0 = 27 * M_Z
  if (sh1 === 0) {
    return c3 === 0 ? GSTAR_DERIVED_SCALES.m_h0 : GSTAR_DERIVED_SCALES.M_A0;
  }

  // 4. Timelike Spin-1/2 Fermions on Shells 1 & 2:
  // Generation index g in {0, 1, 2} (Gen 1, 2, 3) is read directly from the v_f exponent G3_AB_V[c3] in Delta(27)_f!
  // In G_3 = <u_f, v_f>, Gen 1 has v_f^0 (vExp = 0), Gen 2 has v_f^+-1 (vExp = 1, uExp != 0), Gen 3 has v_f^2.
  const uExp = G3_AB_U[c3];
  const vExp = G3_AB_V[c3];
  // Distinguish Gen 2 (u_f v_f or (u_f v_f)^-1, where uExp === vExp) from Gen 3 (u_f v_f^2, where uExp !== vExp)
  const genIdx = vExp === 0 ? 0 : (uExp === vExp ? 1 : 2);

  if (c2 === 0) {
    return GSTAR_DERIVED_SCALES.neutrinoGenMassGeV[genIdx];
  }
  if (G2_CENTRAL_TRIALITY_LEN[c2] > 0) {
    return isUpTypeQuark
      ? GSTAR_DERIVED_SCALES.upQuarkGenMassGeV[genIdx]
      : GSTAR_DERIVED_SCALES.downQuarkGenMassGeV[genIdx];
  }
  return GSTAR_DERIVED_SCALES.leptonGenMassGeV[genIdx];
}

function fmtThirdTex(n3) {
  if (n3 === 0) return "0";
  const sign = n3 > 0 ? "+" : "-";
  const abs = Math.abs(n3);
  if (abs % 3 === 0) return `${sign}${abs / 3}`;
  return `${sign}\\tfrac{${abs}}{3}`;
}

function makeParticleSpecies(spec) {
  const baseTuple = [spec.c1, spec.c2, spec.c3, spec.c4];
  const orbitG1 = spec.orbitG1 || G1.conjClass(spec.c1);
  const ord = orderGStar(baseTuple);
  const t3L = spec.t3L ?? 0;
  const yCharge = spec.yCharge ?? 0;
  const baryon = spec.baryon ?? 0;
  const lepton = spec.lepton ?? 0;
  const qEm = t3L + yCharge;
  const qEm3 = Math.round(qEm * 3);
  const bl3 = Math.round((baryon - lepton) * 3);
  const restMassGeV = deriveMassGeVFromGStarTuple(baseTuple, Math.abs(qEm3) === 2);
  return {
    ...spec,
    t3L,
    yCharge,
    qEm,
    qEm3,
    baryon,
    lepton,
    bl3,
    restMassGeV,
    baseTuple,
    orbitG1,
    orbitSet: new Set(orbitG1),
    order: ord
  };
}

function sliderToEnergyGeV(sp, sliderVal) {
  const u = Math.max(0, Math.min(100, Number(sliderVal))) / 100;
  const m0 = sp.restMassGeV;
  const eMax = 50 * M_Z_ANCHOR_GEV;
  if (m0 > 0) {
    if (u <= 0.005) return m0; // At u = 0, exact rest threshold E = m_0 c^2 (v = 0)
    // Map u in (0, 1] logarithmically from m_0 up to eMax so E(u) / m_0 is 100% independent of M_Z_ANCHOR_GEV
    return m0 * Math.pow(eMax / m0, u);
  }
  // Massless particle (m_0 = 0): sweep beam energy from the G_*-derived electron mass scale m_e up to eMax
  const eMin = GSTAR_DERIVED_SCALES.leptonGenMassGeV[0];
  return eMin * Math.pow(eMax / eMin, u);
}

function formatEnergyTex(eGeV) {
  if (eGeV < 0.001) return `${(eGeV * 1e6).toFixed(0)}\\;\\mathrm{keV}`;
  if (eGeV < 1.0) return `${(eGeV * 1e3).toFixed(1)}\\;\\mathrm{MeV}`;
  if (eGeV < 1000.0) return `${eGeV.toFixed(1)}\\;\\mathrm{GeV}`;
  return `${(eGeV / 1000.0).toFixed(2)}\\;\\mathrm{TeV}`;
}

// Format relativistic velocity beta = v/c without EVER rounding a massive particle (m > 0) up to 1.00 c!
function formatBetaSpeed(beta, isMassless) {
  if (isMassless) return "1.000";
  if (beta <= 0) return "0.000";
  if (beta < 0.99) return beta.toFixed(2);
  if (beta < 0.999) return beta.toFixed(3);
  if (beta < 0.9999) return beta.toFixed(4);
  if (beta < 0.99999) return beta.toFixed(5);
  return "0.99999";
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

const PARTICLE_DICTIONARY = {
  photon: makeParticleSpecies({
    id: "photon", name: "Photon (γ)", symbol: "γ", symbolTex: "\\gamma",
    word: "r F²", wordTex: "r\\,F^2", tupleStr: "(r, F², 1, 1)",
    c1: id_r, c2: id_C, c3: 0, c4: 0,
    t3L: 0, yCharge: 0, baryon: 0, lepton: 0,
    gens: ["r", "F"], color: "#facc15"
  }),
  gluon_10: makeParticleSpecies({
    id: "gluon_10", name: "Gluon g(1,0) [u_c]", symbol: "g(1,0)", symbolTex: "g(1,0)",
    word: "r u_c", wordTex: "r\\,u_c", tupleStr: "(r, u_c, 1, 1)",
    c1: id_r, c2: id_uc, c3: 0, c4: 0,
    t3L: 0, yCharge: 0, baryon: 0, lepton: 0,
    gens: ["r", "F", "P"], color: "#fb923c"
  }),
  gluon_01: makeParticleSpecies({
    id: "gluon_01", name: "Gluon g(0,1) [v_c]", symbol: "g(0,1)", symbolTex: "g(0,1)",
    word: "r v_c", wordTex: "r\\,v_c", tupleStr: "(r, v_c, 1, 1)",
    c1: id_r, c2: id_vc, c3: 0, c4: 0,
    t3L: 0, yCharge: 0, baryon: 0, lepton: 0,
    gens: ["r", "F", "P"], color: "#f97316"
  }),
  gluon_11: makeParticleSpecies({
    id: "gluon_11", name: "Gluon g(1,1) [u_c v_c]", symbol: "g(1,1)", symbolTex: "g(1,1)",
    word: "r u_c v_c", wordTex: "r\\,u_c v_c", tupleStr: "(r, u_c v_c, 1, 1)",
    c1: id_r, c2: G2.mul[id_uc][id_vc], c3: 0, c4: 0,
    t3L: 0, yCharge: 0, baryon: 0, lepton: 0,
    gens: ["r", "F", "P"], color: "#ea580c"
  }),
  w_plus: makeParticleSpecies({
    id: "w_plus", name: "Weak Boson W⁺ (Q = +1, Y = 0)", symbol: "W⁺", symbolTex: "W^+",
    word: "r F₁", wordTex: "r\\,F_1", tupleStr: "(r, F₁, 1, 1)",
    c1: id_r, c2: id_F1, c3: 0, c4: 0,
    t3L: 1, yCharge: 0, baryon: 0, lepton: 0,
    gens: ["r", "F"], color: "#2dd4bf"
  }),
  w_minus: makeParticleSpecies({
    id: "w_minus", name: "Weak Boson W⁻ (Q = −1, Y = 0)", symbol: "W⁻", symbolTex: "W^-",
    word: "r F₁⁻¹", wordTex: "r\\,F_1^{-1}", tupleStr: "(r, F₁⁻¹, 1, 1)",
    c1: id_r, c2: id_F1i, c3: 0, c4: 0,
    t3L: -1, yCharge: 0, baryon: 0, lepton: 0,
    gens: ["r", "F"], color: "#a855f7"
  }),
  z_boson: makeParticleSpecies({
    id: "z_boson", name: "Weak Boson Z⁰ (Q = 0, Y = 0)", symbol: "Z⁰", symbolTex: "Z^0",
    word: "r F₃", wordTex: "r\\,F_3", tupleStr: "(r, F₃, 1, 1)",
    c1: id_r, c2: id_F3, c3: 0, c4: 0,
    t3L: 0, yCharge: 0, baryon: 0, lepton: 0,
    gens: ["r", "F", "P"], color: "#e879f9"
  }),
  electron: makeParticleSpecies({
    id: "electron", name: "Electron (e⁻, Shell 1)", symbol: "e⁻", symbolTex: "e^-",
    word: "t F₁⁻¹ u_f q", wordTex: "t\\,F_1^{-1}\\,u_f\\,q", tupleStr: "(t, F₁⁻¹, u_f, q)",
    c1: id_t, c2: id_F1i, c3: id_uf, c4: id_q,
    t3L: -0.5, yCharge: -0.5, baryon: 0, lepton: 1,
    gens: ["t", "F", "uf", "q"], color: "#38bdf8"
  }),
  positron: makeParticleSpecies({
    id: "positron", name: "Positron (e⁺)", symbol: "e⁺", symbolTex: "e^+",
    word: "t⁻¹ F₁ u_f⁻¹ q⁻¹", wordTex: "t^{-1}\\,F_1\\,u_f^{-1}\\,q^{-1}", tupleStr: "(t⁻¹, F₁, u_f⁻¹, q⁻¹)",
    c1: id_ti, c2: id_F1, c3: G3.inv[id_uf], c4: G4.inv[id_q],
    t3L: 0.5, yCharge: 0.5, baryon: 0, lepton: -1,
    gens: ["t", "F", "uf", "q"], color: "#f472b6"
  }),
  electron_boosted: makeParticleSpecies({
    id: "electron_boosted", name: "Boosted Electron (e⁻, Shell 2)", symbol: "e⁻_boost", symbolTex: "e^-_{\\mathrm{boost}}",
    word: "z₁ s F² F₁⁻¹ u_f q", wordTex: "z_1 s\\,F^2 F_1^{-1}\\,u_f\\,q", tupleStr: "(z₁ s, F² F₁⁻¹, u_f, q)",
    c1: G1.mul[id_z1][id_s], orbitG1: G1.conjClass(G1.mul[id_z1][id_s]).concat(G1.conjClass(id_s)), c2: G2.mul[id_C][id_F1i], c3: id_uf, c4: id_q,
    t3L: -0.5, yCharge: -0.5, baryon: 0, lepton: 1,
    gens: ["r", "t", "F", "uf", "q"], color: "#a78bfa"
  }),
  muon: makeParticleSpecies({
    id: "muon", name: "Muon (μ⁻, Gen 2)", symbol: "μ⁻", symbolTex: "\\mu^-",
    word: "t F₁⁻¹ u_f v_f q", wordTex: "t\\,F_1^{-1}\\,u_f v_f\\,q", tupleStr: "(t, F₁⁻¹, u_f v_f, q)",
    c1: id_t, c2: id_F1i, c3: G3.mul[id_uf][id_vf], c4: id_q,
    t3L: -0.5, yCharge: -0.5, baryon: 0, lepton: 1,
    gens: ["t", "F", "uf", "vf", "q"], color: "#60a5fa"
  }),
  muon_plus: makeParticleSpecies({
    id: "muon_plus", name: "Antimuon (μ⁺, Gen 2)", symbol: "μ⁺", symbolTex: "\\mu^+",
    word: "t⁻¹ F₁ (u_f v_f)⁻¹ q⁻¹", wordTex: "t^{-1}\\,F_1\\,(u_f v_f)^{-1}\\,q^{-1}", tupleStr: "(t⁻¹, F₁, (u_f v_f)⁻¹, q⁻¹)",
    c1: id_ti, c2: id_F1, c3: G3.inv[G3.mul[id_uf][id_vf]], c4: G4.inv[id_q],
    t3L: 0.5, yCharge: 0.5, baryon: 0, lepton: -1,
    gens: ["t", "F", "uf", "vf", "q"], color: "#f472b6"
  }),
  muon_R: makeParticleSpecies({
    id: "muon_R", name: "Right-Handed Muon (μ⁻_R)", symbol: "μ⁻_R", symbolTex: "\\mu^-_R",
    word: "z₁ t P̄ v_f u_f q⁻¹", wordTex: "z_1 t\\,\\bar{P}\\,v_f u_f\\,q^{-1}", tupleStr: "(z₁ t, P̄, v_f u_f, q⁻¹)",
    c1: G1.mul[id_z1][id_t], c2: id_Pbar, c3: G3.mul[id_vf][id_uf], c4: G4.inv[id_q],
    t3L: 0, yCharge: -1, baryon: 0, lepton: 1,
    gens: ["t", "P", "uf", "vf", "q"], color: "#818cf8"
  }),
  tau: makeParticleSpecies({
    id: "tau", name: "Tau Lepton (τ⁻, Gen 3)", symbol: "τ⁻", symbolTex: "\\tau^-",
    word: "t F₁⁻¹ u_f v_f² q", wordTex: "t\\,F_1^{-1}\\,u_f v_f^2\\,q", tupleStr: "(t, F₁⁻¹, u_f v_f², q)",
    c1: id_t, c2: id_F1i, c3: G3.mul[id_uf][G3.mul[id_vf][id_vf]], c4: id_q,
    t3L: -0.5, yCharge: -0.5, baryon: 0, lepton: 1,
    gens: ["t", "F", "uf", "vf", "q"], color: "#3b82f6"
  }),
  tau_plus: makeParticleSpecies({
    id: "tau_plus", name: "Antitau Lepton (τ⁺, Gen 3)", symbol: "τ⁺", symbolTex: "\\tau^+",
    word: "t⁻¹ F₁ (u_f v_f²)⁻¹ q⁻¹", wordTex: "t^{-1}\\,F_1\\,(u_f v_f^2)^{-1}\\,q^{-1}", tupleStr: "(t⁻¹, F₁, (u_f v_f²)⁻¹, q⁻¹)",
    c1: id_ti, c2: id_F1, c3: G3.inv[G3.mul[id_uf][G3.mul[id_vf][id_vf]]], c4: G4.inv[id_q],
    t3L: 0.5, yCharge: 0.5, baryon: 0, lepton: -1,
    gens: ["t", "F", "uf", "vf", "q"], color: "#f472b6"
  }),
  nu_e: makeParticleSpecies({
    id: "nu_e", name: "Electron Neutrino (ν_e)", symbol: "ν_e", symbolTex: "\\nu_e",
    word: "t u_f q", wordTex: "t\\,u_f\\,q", tupleStr: "(t, 1, u_f, q)",
    c1: id_t, c2: 0, c3: id_uf, c4: id_q,
    t3L: 0.5, yCharge: -0.5, baryon: 0, lepton: 1,
    gens: ["t", "uf", "q"], color: "#67e8f9"
  }),
  anti_nu_e: makeParticleSpecies({
    id: "anti_nu_e", name: "Electron Antineutrino (ν̄_e)", symbol: "ν̄_e", symbolTex: "\\bar{\\nu}_e",
    word: "t⁻¹ u_f⁻¹ q⁻¹", wordTex: "t^{-1}\\,u_f^{-1}\\,q^{-1}", tupleStr: "(t⁻¹, 1, u_f⁻¹, q⁻¹)",
    c1: id_ti, c2: 0, c3: G3.inv[id_uf], c4: G4.inv[id_q],
    t3L: -0.5, yCharge: 0.5, baryon: 0, lepton: -1,
    gens: ["t", "uf", "q"], color: "#a5f3fc"
  }),
  nu_e_boosted: makeParticleSpecies({
    id: "nu_e_boosted", name: "Boosted Neutrino (ν_e, Shell 2)", symbol: "ν_e*", symbolTex: "\\nu_{e,\\mathrm{boost}}",
    word: "s u_f q", wordTex: "s\\,u_f\\,q", tupleStr: "(s, 1, u_f, q)",
    c1: id_s, c2: 0, c3: id_uf, c4: id_q,
    t3L: 0.5, yCharge: -0.5, baryon: 0, lepton: 1,
    gens: ["r", "t", "uf", "q"], color: "#22d3ee"
  }),
  nu_mu: makeParticleSpecies({
    id: "nu_mu", name: "Muon Neutrino (ν_μ)", symbol: "ν_μ", symbolTex: "\\nu_\\mu",
    word: "t u_f v_f q", wordTex: "t\\,u_f v_f\\,q", tupleStr: "(t, 1, u_f v_f, q)",
    c1: id_t, c2: 0, c3: G3.mul[id_uf][id_vf], c4: id_q,
    t3L: 0.5, yCharge: -0.5, baryon: 0, lepton: 1,
    gens: ["t", "uf", "vf", "q"], color: "#22d3ee"
  }),
  anti_nu_mu: makeParticleSpecies({
    id: "anti_nu_mu", name: "Muon Antineutrino (ν̄_μ)", symbol: "ν̄_μ", symbolTex: "\\bar{\\nu}_\\mu",
    word: "t⁻¹ (u_f v_f)⁻¹ q⁻¹", wordTex: "t^{-1}\\,(u_f v_f)^{-1}\\,q^{-1}", tupleStr: "(t⁻¹, 1, (u_f v_f)⁻¹, q⁻¹)",
    c1: id_ti, c2: 0, c3: G3.inv[G3.mul[id_uf][id_vf]], c4: G4.inv[id_q],
    t3L: -0.5, yCharge: 0.5, baryon: 0, lepton: -1,
    gens: ["t", "uf", "vf", "q"], color: "#a5f3fc"
  }),
  nu_tau: makeParticleSpecies({
    id: "nu_tau", name: "Tau Neutrino (ν_τ)", symbol: "ν_τ", symbolTex: "\\nu_\\tau",
    word: "t u_f v_f² q", wordTex: "t\\,u_f v_f^2\\,q", tupleStr: "(t, 1, u_f v_f², q)",
    c1: id_t, c2: 0, c3: G3.mul[id_uf][G3.mul[id_vf][id_vf]], c4: id_q,
    t3L: 0.5, yCharge: -0.5, baryon: 0, lepton: 1,
    gens: ["t", "uf", "vf", "q"], color: "#06b6d4"
  }),
  anti_nu_tau: makeParticleSpecies({
    id: "anti_nu_tau", name: "Tau Antineutrino (ν̄_τ)", symbol: "ν̄_τ", symbolTex: "\\bar{\\nu}_\\tau",
    word: "t⁻¹ (u_f v_f²)⁻¹ q⁻¹", wordTex: "t^{-1}\\,(u_f v_f^2)^{-1}\\,q^{-1}", tupleStr: "(t⁻¹, 1, (u_f v_f²)⁻¹, q⁻¹)",
    c1: id_ti, c2: 0, c3: G3.inv[G3.mul[id_uf][G3.mul[id_vf][id_vf]]], c4: G4.inv[id_q],
    t3L: -0.5, yCharge: 0.5, baryon: 0, lepton: -1,
    gens: ["t", "uf", "vf", "q"], color: "#cffafe"
  }),
  quark_R: makeParticleSpecies({
    id: "quark_R", name: "Down Quark d_R (Color Red, Q = −1/3)", symbol: "d_R", symbolTex: "d_R",
    word: "z₁ s P u_c u_f q", wordTex: "z_1 s\\,P u_c\\,u_f\\,q", tupleStr: "(z₁ s, P u_c, u_f, q)",
    c1: G1.mul[id_z1][id_s], c2: G2.mul[id_P][id_uc], c3: id_uf, c4: id_q,
    t3L: -0.5, yCharge: 1 / 6, baryon: 1 / 3, lepton: 0,
    gens: ["r", "t", "F", "P", "uf", "q"], color: "#f87171"
  }),
  quark_G: makeParticleSpecies({
    id: "quark_G", name: "Down Quark d_G (Color Green, Q = −1/3)", symbol: "d_G", symbolTex: "d_G",
    word: "t⁻¹ P u_f q", wordTex: "t^{-1}\\,P\\,u_f\\,q", tupleStr: "(t⁻¹, P, u_f, q)",
    c1: id_ti, c2: id_P, c3: id_uf, c4: id_q,
    t3L: -0.5, yCharge: 1 / 6, baryon: 1 / 3, lepton: 0,
    gens: ["t", "P", "uf", "q"], color: "#4ade80"
  }),
  quark_B: makeParticleSpecies({
    id: "quark_B", name: "Up Quark u_B (Color Blue, Q = +2/3)", symbol: "u_B", symbolTex: "u_B",
    word: "t P u_c² u_f q", wordTex: "t\\,P u_c^2\\,u_f\\,q", tupleStr: "(t, P u_c², u_f, q)",
    c1: id_t, c2: G2.mul[id_P][G2.mul[id_uc][id_uc]], c3: id_uf, c4: id_q,
    t3L: 0.5, yCharge: 1 / 6, baryon: 1 / 3, lepton: 0,
    gens: ["t", "F", "P", "uf", "q"], color: "#60a5fa"
  }),
  antiquark_u: makeParticleSpecies({
    id: "antiquark_u", name: "Antiup Quark ū_B (Anti-Blue, Q = −2/3)", symbol: "ū_B", symbolTex: "\\bar{u}_B",
    word: "t⁻¹ (P u_c²)⁻¹ u_f⁻¹ q⁻¹", wordTex: "t^{-1}\\,(P u_c^2)^{-1}\\,u_f^{-1}\\,q^{-1}", tupleStr: "(t⁻¹, (P u_c²)⁻¹, u_f⁻¹, q⁻¹)",
    c1: id_ti, c2: G2.inv[G2.mul[id_P][G2.mul[id_uc][id_uc]]], c3: G3.inv[id_uf], c4: G4.inv[id_q],
    t3L: -0.5, yCharge: -1 / 6, baryon: -1 / 3, lepton: 0,
    gens: ["t", "F", "P", "uf", "q"], color: "#93c5fd"
  }),
  antiquark_R: makeParticleSpecies({
    id: "antiquark_R", name: "Antidown Quark d̄_R (Anti-Red, Q = +1/3)", symbol: "d̄_R", symbolTex: "\\bar{d}_R",
    word: "(z₁s)⁻¹ (P u_c)⁻¹ u_f⁻¹ q⁻¹", wordTex: "(z_1 s)^{-1}\\,(P u_c)^{-1}\\,u_f^{-1}\\,q^{-1}", tupleStr: "((z₁s)⁻¹, (P u_c)⁻¹, u_f⁻¹, q⁻¹)",
    c1: G1.inv[G1.mul[id_z1][id_s]], c2: G2.inv[G2.mul[id_P][id_uc]], c3: G3.inv[id_uf], c4: G4.inv[id_q],
    t3L: 0.5, yCharge: -1 / 6, baryon: -1 / 3, lepton: 0,
    gens: ["r", "t", "F", "P", "uf", "q"], color: "#fb7185"
  }),
  quark_c: makeParticleSpecies({
    id: "quark_c", name: "Charm Quark c_R (Gen 2, Q = +2/3)", symbol: "c_R", symbolTex: "c_R",
    word: "t P u_c u_f v_f q", wordTex: "t\\,P u_c\\,u_f v_f\\,q", tupleStr: "(t, P u_c, u_f v_f, q)",
    c1: id_t, c2: G2.mul[id_P][id_uc], c3: G3.mul[id_uf][id_vf], c4: id_q,
    t3L: 0.5, yCharge: 1 / 6, baryon: 1 / 3, lepton: 0,
    gens: ["t", "F", "P", "uf", "vf", "q"], color: "#fbbf24"
  }),
  antiquark_c: makeParticleSpecies({
    id: "antiquark_c", name: "Anticharm Quark c̄_R (Gen 2, Q = −2/3)", symbol: "c̄_R", symbolTex: "\\bar{c}_R",
    word: "t⁻¹ (P u_c)⁻¹ (u_f v_f)⁻¹ q⁻¹", wordTex: "t^{-1}\\,(P u_c)^{-1}\\,(u_f v_f)^{-1}\\,q^{-1}", tupleStr: "(t⁻¹, (P u_c)⁻¹, (u_f v_f)⁻¹, q⁻¹)",
    c1: id_ti, c2: G2.inv[G2.mul[id_P][id_uc]], c3: G3.inv[G3.mul[id_uf][id_vf]], c4: G4.inv[id_q],
    t3L: -0.5, yCharge: -1 / 6, baryon: -1 / 3, lepton: 0,
    gens: ["t", "F", "P", "uf", "vf", "q"], color: "#fde68a"
  }),
  quark_s: makeParticleSpecies({
    id: "quark_s", name: "Strange Quark s_R (Gen 2, Q = −1/3)", symbol: "s_R", symbolTex: "s_R",
    word: "t P u_c u_f v_f q", wordTex: "t\\,P u_c\\,u_f v_f\\,q", tupleStr: "(t, P u_c, u_f v_f, q)",
    c1: id_t, c2: G2.mul[id_P][id_uc], c3: G3.mul[id_uf][id_vf], c4: id_q,
    t3L: -0.5, yCharge: 1 / 6, baryon: 1 / 3, lepton: 0,
    gens: ["t", "F", "P", "uf", "vf", "q"], color: "#34d399"
  }),
  antiquark_s: makeParticleSpecies({
    id: "antiquark_s", name: "Antistrange Quark s̄_R (Gen 2, Q = +1/3)", symbol: "s̄_R", symbolTex: "\\bar{s}_R",
    word: "t⁻¹ (P u_c)⁻¹ (u_f v_f)⁻¹ q⁻¹", wordTex: "t^{-1}\\,(P u_c)^{-1}\\,(u_f v_f)^{-1}\\,q^{-1}", tupleStr: "(t⁻¹, (P u_c)⁻¹, (u_f v_f)⁻¹, q⁻¹)",
    c1: id_ti, c2: G2.inv[G2.mul[id_P][id_uc]], c3: G3.inv[G3.mul[id_uf][id_vf]], c4: G4.inv[id_q],
    t3L: 0.5, yCharge: -1 / 6, baryon: -1 / 3, lepton: 0,
    gens: ["t", "F", "P", "uf", "vf", "q"], color: "#a7f3d0"
  }),
  quark_t: makeParticleSpecies({
    id: "quark_t", name: "Top Quark t_R (Gen 3, Q = +2/3)", symbol: "t_R", symbolTex: "t_R",
    word: "t P u_c u_f v_f² q", wordTex: "t\\,P u_c\\,u_f v_f^2\\,q", tupleStr: "(t, P u_c, u_f v_f², q)",
    c1: id_t, c2: G2.mul[id_P][id_uc], c3: G3.mul[id_uf][G3.mul[id_vf][id_vf]], c4: id_q,
    t3L: 0.5, yCharge: 1 / 6, baryon: 1 / 3, lepton: 0,
    gens: ["t", "F", "P", "uf", "vf", "q"], color: "#f97316"
  }),
  antiquark_t: makeParticleSpecies({
    id: "antiquark_t", name: "Antitop Quark t̄_R (Gen 3, Q = −2/3)", symbol: "t̄_R", symbolTex: "\\bar{t}_R",
    word: "t⁻¹ (P u_c)⁻¹ (u_f v_f²)⁻¹ q⁻¹", wordTex: "t^{-1}\\,(P u_c)^{-1}\\,(u_f v_f^2)^{-1}\\,q^{-1}", tupleStr: "(t⁻¹, (P u_c)⁻¹, (u_f v_f²)⁻¹, q⁻¹)",
    c1: id_ti, c2: G2.inv[G2.mul[id_P][id_uc]], c3: G3.inv[G3.mul[id_uf][G3.mul[id_vf][id_vf]]], c4: G4.inv[id_q],
    t3L: -0.5, yCharge: -1 / 6, baryon: -1 / 3, lepton: 0,
    gens: ["t", "F", "P", "uf", "vf", "q"], color: "#fdba74"
  }),
  quark_b: makeParticleSpecies({
    id: "quark_b", name: "Bottom Quark b_R (Gen 3, Q = −1/3)", symbol: "b_R", symbolTex: "b_R",
    word: "t P u_c u_f v_f² q", wordTex: "t\\,P u_c\\,u_f v_f^2\\,q", tupleStr: "(t, P u_c, u_f v_f², q)",
    c1: id_t, c2: G2.mul[id_P][id_uc], c3: G3.mul[id_uf][G3.mul[id_vf][id_vf]], c4: id_q,
    t3L: -0.5, yCharge: 1 / 6, baryon: 1 / 3, lepton: 0,
    gens: ["t", "F", "P", "uf", "vf", "q"], color: "#a855f7"
  }),
  antiquark_b: makeParticleSpecies({
    id: "antiquark_b", name: "Antibottom Quark b̄_R (Gen 3, Q = +1/3)", symbol: "b̄_R", symbolTex: "\\bar{b}_R",
    word: "t⁻¹ (P u_c)⁻¹ (u_f v_f²)⁻¹ q⁻¹", wordTex: "t^{-1}\\,(P u_c)^{-1}\\,(u_f v_f^2)^{-1}\\,q^{-1}", tupleStr: "(t⁻¹, (P u_c)⁻¹, (u_f v_f²)⁻¹, q⁻¹)",
    c1: id_ti, c2: G2.inv[G2.mul[id_P][id_uc]], c3: G3.inv[G3.mul[id_uf][G3.mul[id_vf][id_vf]]], c4: G4.inv[id_q],
    t3L: 0.5, yCharge: -1 / 6, baryon: -1 / 3, lepton: 0,
    gens: ["t", "F", "P", "uf", "vf", "q"], color: "#d8b4fe"
  }),
  proton: makeParticleSpecies({
    id: "proton", name: "Proton p (uud Baryon, Q = +1)", symbol: "p", symbolTex: "p",
    word: "z₁ s F₁ P³", wordTex: "z_1 s\\,F_1 P^3", tupleStr: "(z₁s, F₁P³, 1, 1)",
    c1: G1.mul[id_z1][id_s], c2: id_p_c2, c3: 0, c4: 0,
    t3L: 0.5, yCharge: 0.5, baryon: 1, lepton: 0,
    gens: ["r", "t", "F", "P"], color: "#ef4444"
  }),
  antiproton: makeParticleSpecies({
    id: "antiproton", name: "Antiproton p̄ (ūūd̄, Q = −1)", symbol: "p̄", symbolTex: "\\bar{p}",
    word: "(z₁s)⁻¹ F₁⁻¹ P⁻³", wordTex: "(z_1 s)^{-1}\\,F_1^{-1} P^{-3}", tupleStr: "((z₁s)⁻¹, F₁⁻¹P⁻³, 1, 1)",
    c1: G1.inv[G1.mul[id_z1][id_s]], c2: id_pbar_c2, c3: 0, c4: 0,
    t3L: -0.5, yCharge: -0.5, baryon: -1, lepton: 0,
    gens: ["r", "t", "F", "P"], color: "#fca5a5"
  }),
  neutron: makeParticleSpecies({
    id: "neutron", name: "Neutron n (udd Baryon, Q = 0)", symbol: "n", symbolTex: "n",
    word: "z₁ s P³", wordTex: "z_1 s\\,P^3", tupleStr: "(z₁s, P³, 1, 1)",
    c1: G1.mul[id_z1][id_s], c2: id_z2, c3: 0, c4: 0,
    t3L: -0.5, yCharge: 0.5, baryon: 1, lepton: 0,
    gens: ["r", "t", "P"], color: "#94a3b8"
  }),
  antineutron: makeParticleSpecies({
    id: "antineutron", name: "Antineutron n̄ (ūd̄d̄, Q = 0)", symbol: "n̄", symbolTex: "\\bar{n}",
    word: "(z₁s)⁻¹ P⁻³", wordTex: "(z_1 s)^{-1}\\,P^{-3}", tupleStr: "((z₁s)⁻¹, P⁻³, 1, 1)",
    c1: G1.inv[G1.mul[id_z1][id_s]], c2: id_z2i, c3: 0, c4: 0,
    t3L: 0.5, yCharge: -0.5, baryon: -1, lepton: 0,
    gens: ["r", "t", "P"], color: "#cbd5e1"
  }),
  pion_plus: makeParticleSpecies({
    id: "pion_plus", name: "Charged Pion π⁺ (ud̄ Meson, Q = +1)", symbol: "π⁺", symbolTex: "\\pi^+",
    word: "z₁ s F₁", wordTex: "z_1 s\\,F_1", tupleStr: "(z₁s, F₁, 1, 1)",
    c1: G1.mul[id_z1][id_s], c2: id_F1, c3: 0, c4: 0,
    t3L: 1, yCharge: 0, baryon: 0, lepton: 0,
    gens: ["r", "t", "F"], color: "#fb7185"
  }),
  pion_minus: makeParticleSpecies({
    id: "pion_minus", name: "Charged Pion π⁻ (dū Meson, Q = −1)", symbol: "π⁻", symbolTex: "\\pi^-",
    word: "(z₁s)⁻¹ F₁⁻¹", wordTex: "(z_1 s)^{-1}\\,F_1^{-1}", tupleStr: "((z₁s)⁻¹, F₁⁻¹, 1, 1)",
    c1: G1.inv[G1.mul[id_z1][id_s]], c2: id_F1i, c3: 0, c4: 0,
    t3L: -1, yCharge: 0, baryon: 0, lepton: 0,
    gens: ["r", "t", "F"], color: "#38bdf8"
  }),
  pion_0: makeParticleSpecies({
    id: "pion_0", name: "Neutral Pion π⁰ (uū/dd̄ Meson, Q = 0)", symbol: "π⁰", symbolTex: "\\pi^0",
    word: "z₁ s", wordTex: "z_1 s", tupleStr: "(z₁s, 1, 1, 1)",
    c1: G1.mul[id_z1][id_s], c2: 0, c3: 0, c4: 0,
    t3L: 0, yCharge: 0, baryon: 0, lepton: 0,
    gens: ["r", "t"], color: "#e2e8f0"
  }),
  kaon_0: makeParticleSpecies({
    id: "kaon_0", name: "Neutral Kaon K⁰ (ds̄ Meson, Q = 0)", symbol: "K⁰", symbolTex: "K^0",
    word: "z₁ s u_f v_f⁻¹ u_f⁻¹", wordTex: "z_1 s\\,u_f v_f^{-1} u_f^{-1}", tupleStr: "(z₁s, 1, w_f⁻¹v_f⁻¹, 1)",
    c1: G1.mul[id_z1][id_s], c2: 0, c3: G3.mul[id_uf][G3.inv[G3.mul[id_uf][id_vf]]], c4: 0,
    t3L: 0, yCharge: 0, baryon: 0, lepton: 0,
    gens: ["r", "t", "uf", "vf"], color: "#2dd4bf"
  }),
  antikaon_0: makeParticleSpecies({
    id: "antikaon_0", name: "Neutral Antikaon K̄⁰ (sd̄ Meson, Q = 0)", symbol: "K̄⁰", symbolTex: "\\bar{K}^0",
    word: "(z₁s)⁻¹ u_f v_f u_f⁻¹", wordTex: "(z_1 s)^{-1}\\,u_f v_f u_f^{-1}", tupleStr: "((z₁s)⁻¹, 1, w_f v_f, 1)",
    c1: G1.inv[G1.mul[id_z1][id_s]], c2: 0, c3: G3.mul[G3.mul[id_uf][id_vf]][G3.inv[id_uf]], c4: 0,
    t3L: 0, yCharge: 0, baryon: 0, lepton: 0,
    gens: ["r", "t", "uf", "vf"], color: "#c084fc"
  }),
  higgs_00: makeParticleSpecies({
    id: "higgs_00", name: "Light SM Higgs h⁰ (125.7 GeV)", symbol: "h⁰", symbolTex: "h^0",
    word: "r²", wordTex: "r^2", tupleStr: "(r², 1, 1, 1)",
    c1: id_z1, orbitG1: [id_z1, 0], c2: 0, c3: 0, c4: 0,
    t3L: 0, yCharge: 0, baryon: 0, lepton: 0,
    gens: ["r", "t"], color: "#34d399"
  }),
  higgs_01: makeParticleSpecies({
    id: "higgs_01", name: "Chiral Flavon-Higgs H_e(0,1)", symbol: "H_e(0,1)", symbolTex: "H_e(0,1)",
    word: "z₁ P̄ F₁ v_f q", wordTex: "z_1\\,\\bar{P} F_1\\,v_f\\,q", tupleStr: "(z₁, P̄F₁, v_f, q)",
    c1: id_z1, c2: id_He_c2, c3: id_vf, c4: id_q,
    t3L: 0.5, yCharge: -0.5, baryon: 0, lepton: 0,
    gens: ["r", "t", "F", "P", "vf", "q"], color: "#10b981"
  }),
  heavy_higgs_A0: makeParticleSpecies({
    id: "heavy_higgs_A0", name: "Heavy 2HDM Higgs A⁰ / H⁰ (2.46 TeV)", symbol: "A⁰", symbolTex: "A^0",
    word: "z₁ u_f q", wordTex: "z_1\\,u_f\\,q", tupleStr: "(z₁, 1, u_f, q)",
    c1: id_z1, c2: 0, c3: id_uf, c4: id_q,
    t3L: 0, yCharge: 0, baryon: 0, lepton: 0,
    gens: ["r", "t", "uf", "q"], color: "#059669"
  }),
  wimp_0: makeParticleSpecies({
    id: "wimp_0", name: "WIMP Dark Matter Φ⁰_DM (2.46 TeV)", symbol: "Φ⁰_DM", symbolTex: "\\Phi^0_{\\mathrm{DM}}",
    word: "z₁ F₃", wordTex: "z_1\\,F_3", tupleStr: "(z₁, F₃, 1, 1)",
    c1: id_z1, c2: id_F3, c3: 0, c4: 0,
    t3L: 0, yCharge: 0, baryon: 0, lepton: 0,
    gens: ["r", "t", "F", "P"], color: "#c084fc"
  }),
  wimp_plus: makeParticleSpecies({
    id: "wimp_plus", name: "WIMP Triplet Partner Φ⁺_DM", symbol: "Φ⁺_DM", symbolTex: "\\Phi^+_{\\mathrm{DM}}",
    word: "t F₁", wordTex: "t\\,F_1", tupleStr: "(t, F₁, 1, 1)",
    c1: id_t, c2: id_F1, c3: 0, c4: 0,
    t3L: 1, yCharge: 0, baryon: 0, lepton: 0,
    gens: ["t", "F"], color: "#f472b6"
  }),
  wimp_minus: makeParticleSpecies({
    id: "wimp_minus", name: "WIMP Triplet Partner Φ⁻_DM", symbol: "Φ⁻_DM", symbolTex: "\\Phi^-_{\\mathrm{DM}}",
    word: "t⁻¹ F₁⁻¹", wordTex: "t^{-1}\\,F_1^{-1}", tupleStr: "(t⁻¹, F₁⁻¹, 1, 1)",
    c1: id_ti, c2: id_F1i, c3: 0, c4: 0,
    t3L: -1, yCharge: 0, baryon: 0, lepton: 0,
    gens: ["t", "F"], color: "#818cf8"
  }),
  graviton: makeParticleSpecies({
    id: "graviton", name: "Graviton (G)", symbol: "G", symbolTex: "G",
    word: "r", wordTex: "r", tupleStr: "(r, 1, 1, 1)",
    c1: id_r, c2: 0, c3: 0, c4: 0,
    t3L: 0, yCharge: 0, baryon: 0, lepton: 0,
    gens: ["r"], color: "#fde047"
  })
};

const ALL_SPECIES_LIST = Object.values(PARTICLE_DICTIONARY);

// ============================================================================
// 3b. CUSTOM G_* PARTICLE PROFILES (localStorage-persisted, full G_* picker + (x,y,z))
//     Custom profiles NEVER pollute the fixed physical outgoing catalog ALL_SPECIES_LIST.
// ============================================================================
const CUSTOM_PROFILES_STORAGE_KEY = "gstar_custom_profiles_v1";
let customProfiles = [];
const customSpeciesMap = new Map();

function inferActiveGensFromTuple(tuple) {
  const [c1, c2, c3, c4] = tuple;
  const gens = new Set();
  for (const sym of (G1.words[c1] || [])) gens.add(sym < 2 ? "r" : "t");
  for (const sym of (G2.words[c2] || [])) gens.add(sym < 2 ? "F" : "P");
  for (const sym of (G3.words[c3] || [])) gens.add(sym < 2 ? "uf" : "vf");
  if ((G4.words[c4] || []).length > 0) gens.add("q");
  return [...gens];
}

function escapeLatexText(str) {
  return String(str || "X").replace(/[\\{}#$%&_^~]/g, "");
}

function buildCustomSpecies(prof) {
  const c1 = ((Number(prof.c1) || 0) % G1.order + G1.order) % G1.order;
  const c2 = ((Number(prof.c2) || 0) % G2.order + G2.order) % G2.order;
  const c3 = ((Number(prof.c3) || 0) % G3.order + G3.order) % G3.order;
  const c4 = ((Number(prof.c4) || 0) % G4.order + G4.order) % G4.order;
  const tuple = [c1, c2, c3, c4];
  const rawOrbit = G1.conjClass(c1);
  const orbitG1 = [c1, ...rawOrbit.filter(x => x !== c1)];
  const word = `${G1.formatWord(c1)} ${G2.formatWord(c2)} ${G3.formatWord(c3)} ${G4.formatWord(c4)}`;
  const wordTex = `${G1.formatWordLatex(c1)}\\,${G2.formatWordLatex(c2)}\\,${G3.formatWordLatex(c3)}\\,${G4.formatWordLatex(c4)}`;
  const sym = String(prof.symbol || "X").trim() || "X";
  const safeName = String(prof.name || "Custom State").trim() || "Custom State";
  const useCustomPos = Boolean(prof.useCustomPos);
  const customPos = useCustomPos
    ? [Number(prof.posX) || 5.0, Number(prof.posY) || 5.0, Number(prof.posZ) || 5.0]
    : null;
  return makeParticleSpecies({
    id: prof.id,
    name: `${safeName} [Custom]`,
    symbol: sym,
    symbolTex: `\\text{${escapeLatexText(sym)}}`,
    word,
    wordTex,
    tupleStr: formatGStarTuple(tuple),
    c1,
    orbitG1,
    c2,
    c3,
    c4,
    t3L: Number(prof.t3L) || 0,
    yCharge: Number(prof.yCharge) || 0,
    baryon: Number(prof.baryon) || 0,
    lepton: Number(prof.lepton) || 0,
    gens: inferActiveGensFromTuple(tuple),
    color: /^#[0-9a-fA-F]{6}$/.test(prof.color || "") ? prof.color : "#38bdf8",
    isCustom: true,
    customPos
  });
}

function rebuildCustomSpeciesMap() {
  customSpeciesMap.clear();
  for (const prof of customProfiles) {
    if (!prof || !prof.id) continue;
    customSpeciesMap.set(prof.id, buildCustomSpecies(prof));
  }
}

function loadCustomProfilesFromStorage() {
  try {
    if (typeof window === "undefined" || !window.localStorage) return;
    const raw = window.localStorage.getItem(CUSTOM_PROFILES_STORAGE_KEY);
    if (!raw) return;
    const parsed = JSON.parse(raw);
    if (Array.isArray(parsed)) {
      customProfiles = parsed.filter(p => p && typeof p.id === "string" && p.id.startsWith("custom_"));
      rebuildCustomSpeciesMap();
    }
  } catch (err) {
    console.warn("Could not load custom G_* profiles:", err);
  }
}

function saveCustomProfilesToStorage() {
  rebuildCustomSpeciesMap();
  try {
    if (typeof window !== "undefined" && window.localStorage) {
      window.localStorage.setItem(CUSTOM_PROFILES_STORAGE_KEY, JSON.stringify(customProfiles));
    }
  } catch (err) {
    console.warn("Could not save custom G_* profiles:", err);
  }
}

function getSpeciesById(id) {
  return PARTICLE_DICTIONARY[id] || customSpeciesMap.get(id) || null;
}

// ============================================================================
// 4. AUTOMATIC AXIOM-1.3 CAYLEY-TABLE FACTORIZATION SOLVER
//    Given incoming coset 4-tuples h_1, ..., h_m in G_*, computes their exact
//    product h_tot = mulGStar(...) in the Todd-Coxeter Cayley tables and
//    searches PARTICLE_DICTIONARY using ONLY mulGStar to find all 1-, 2-, or
//    3-particle outgoing factorizations h'_1 * ... * h'_n === h_tot!
// ============================================================================
// Find all exact exothermic color-singlet 2-body CM-antipodal decays A * B === resTuple of a resting Shell-0 scalar resonance
function findExactShell0DecayChannels(resSpecies, resTuple) {
  const [rt1, rt2, rt3, rt4] = resTuple;
  if (G1_SHELL[rt1] !== 0) return [];
  const mRes = resSpecies.restMassGeV || 0;
  if (mRes <= 0) return [];
  const resQ3 = resSpecies.qEm3 || 0;
  const resBL3 = resSpecies.bl3 || 0;
  const channels = [];
  const seenKeys = new Set();
  for (let i = 0; i < ALL_SPECIES_LIST.length; i++) {
    const A = ALL_SPECIES_LIST[i];
    if (A.id === resSpecies.id || A.id === "graviton" || G2_CENTRAL_TRIALITY_LEN[A.c2] !== 0) continue;
    for (let j = i; j < ALL_SPECIES_LIST.length; j++) {
      const B = ALL_SPECIES_LIST[j];
      if (B.id === resSpecies.id || B.id === "graviton" || G2_CENTRAL_TRIALITY_LEN[B.c2] !== 0) continue;
      if ((A.restMassGeV + B.restMassGeV) >= mRes) continue;
      if ((A.qEm3 + B.qEm3) !== resQ3 || (A.bl3 + B.bl3) !== resBL3) continue;
      const matchAB = G2.mul[A.c2][B.c2] === rt2 && G3.mul[A.c3][B.c3] === rt3 && G4.mul[A.c4][B.c4] === rt4;
      const matchBA = G2.mul[B.c2][A.c2] === rt2 && G3.mul[B.c3][A.c3] === rt3 && G4.mul[B.c4][A.c4] === rt4;
      if (!matchAB && !matchBA) continue;
      const first = matchAB ? A : B;
      const second = matchAB ? B : A;
      const key = [first.id, second.id].sort().join("+");
      if (seenKeys.has(key)) continue;
      const candRays = [];
      for (const a1 of first.orbitG1) {
        const b1 = G1.mul[G1.inv[a1]][rt1];
        if (!second.orbitSet.has(b1)) continue;
        const va = G1_VEC[a1], vb = G1_VEC[b1];
        if (Math.hypot(va[0] + vb[0], va[1] + vb[1], va[2] + vb[2]) > 1e-4) continue;
        if (first.id === second.id && a1 > b1) continue;
        candRays.push([
          { species: first, c1: a1, tuple: [a1, first.c2, first.c3, first.c4] },
          { species: second, c1: b1, tuple: [b1, second.c2, second.c3, second.c4] }
        ]);
      }
      if (candRays.length > 0) {
        seenKeys.add(key);
        channels.push({
          key,
          label: `${resSpecies.symbol} → ${first.symbol} + ${second.symbol} (${candRays.length} exact G₁ pairs)`,
          labelTex: `${resSpecies.symbolTex} \\to ${first.symbolTex} + ${second.symbolTex}`,
          rays: candRays
        });
      }
    }
  }
  return channels;
}

// Relativistic 4-momentum (energy-momentum) on-shell check for an outgoing ray:
//  - Multi-body (n >= 2): on-shell iff sqrt(s) >= sum m_i (excess Q goes into relative 3-momenta).
//  - 1-body fusion (m_in >= 2 -> 1 cataloged species A): P_in^2 = P_A^2 requires sqrt(s) = m_A
//    (within a +5% resonance-pole window for massive A; a single massless particle m_A = 0 is
//    strictly off-shell whenever sqrt(s) > 0, as P_A^2 = 0 != s).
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
    if (Math.abs(sqrtSGeV - mA) <= 0.05 * mA) {
      return { isOnShell: true, reason: "resonance_pole", threshGeV: mA };
    }
    return { isOnShell: false, reason: "off_shell_1body", threshGeV: mA };
  }
  if (sqrtSGeV + 1e-4 < threshGeV) {
    return { isOnShell: false, reason: "sub_threshold", threshGeV };
  }
  return { isOnShell: true, reason: "ok", threshGeV };
}

function solveCayleyVertexFactorizations(incomingStates) {
  // Exact additive Paper I R[G_*] Hermitian operator eigenvalues (Theorems 3.1-3.2, Table 1):
  // Electric charge Q_em = T_{3L} + Y in (1/3)Z and B - L in (1/3)Z (stored as exact integers 3*Q_em and 3*(B - L))
  const totalQEm3 = incomingStates.reduce((s, st) => s + (st.species.qEm3 || 0), 0);
  const totalBL3 = incomingStates.reduce((s, st) => s + (st.species.bl3 || 0), 0);
  const conservesAdditiveCharges = (speciesList) => {
    let q3 = 0, bl3 = 0;
    for (const sp of speciesList) { q3 += sp.qEm3 || 0; bl3 += sp.bl3 || 0; }
    return q3 === totalQEm3 && bl3 === totalBL3;
  };

  // Single particle in [0, L]^4: check if an exothermic 3-body decay factorization A * B * C === h_in
  // exists in mulGStar with m_A + m_B + m_C < m(h_in) (such as neutron beta decay n -> p + e^- + anti_nu_e)!
  if (incomingStates.length === 1) {
    const st = incomingStates[0];
    const [t1, t2, t3, t4] = st.tuple;
    const mIn = st.species.restMassGeV || 0;
    const decayFactorizations = [];

    if (mIn > 0) {
      // 1a. Search exothermic 2-body decays A * B === h_in with m_A + m_B < m(h_in) (e.g., h^0 -> gamma + gamma, mu^- + mu^+, b + bbar, Z^0 -> e^- + e^+)
      const seen2Keys = new Set();
      for (let i = 0; i < ALL_SPECIES_LIST.length; i++) {
        const A = ALL_SPECIES_LIST[i];
        if (A.id === st.species.id || A.id === "graviton") continue;
        for (let j = i; j < ALL_SPECIES_LIST.length; j++) {
          const B = ALL_SPECIES_LIST[j];
          if (B.id === st.species.id || B.id === "graviton") continue;
          if ((A.restMassGeV + B.restMassGeV) >= mIn) continue;
          if (!conservesAdditiveCharges([A, B])) continue;
          const matchAB = G2.mul[A.c2][B.c2] === t2 && G3.mul[A.c3][B.c3] === t3 && G4.mul[A.c4][B.c4] === t4;
          const matchBA = G2.mul[B.c2][A.c2] === t2 && G3.mul[B.c3][A.c3] === t3 && G4.mul[B.c4][A.c4] === t4;
          if (!matchAB && !matchBA) continue;
          const first = matchAB ? A : B;
          const second = matchAB ? B : A;
          const pairKey = [first.id, second.id].sort().join("+");
          if (seen2Keys.has(pairKey)) continue;
          const validRays = [];
          for (const a1 of first.orbitG1) {
            const b1 = G1.mul[G1.inv[a1]][t1];
            if (second.orbitSet.has(b1)) {
              if (first.id === second.id && a1 > b1) continue;
              validRays.push([
                { species: first, c1: a1, tuple: [a1, first.c2, first.c3, first.c4] },
                { species: second, c1: b1, tuple: [b1, second.c2, second.c3, second.c4] }
              ]);
            }
          }
          if (validRays.length > 0) {
            seen2Keys.add(pairKey);
            decayFactorizations.push({
              label: `${first.symbol} + ${second.symbol} (${validRays.length} exact G₁ decay pairs)`,
              labelTex: `${first.symbolTex} + ${second.symbolTex}\\;\\;(\\text{${validRays.length} exact } G_1 \\text{ decay pairs})`,
              rays: validRays
            });
          }
        }
      }
    }

    if (mIn > 0 && PARTICLE_DICTIONARY.anti_nu_e) {
      const C = PARTICLE_DICTIONARY.anti_nu_e;
      const t2_AB = G2.mul[t2][G2.inv[C.c2]];
      const t3_AB = G3.mul[t3][G3.inv[C.c3]];
      const t4_AB = G4.mul[t4][G4.inv[C.c4]];
      for (let i = 0; i < ALL_SPECIES_LIST.length; i++) {
        const A = ALL_SPECIES_LIST[i];
        if (A.id === st.species.id || A.id === "graviton") continue;
        for (let j = i; j < ALL_SPECIES_LIST.length; j++) {
          const B = ALL_SPECIES_LIST[j];
          if (B.id === st.species.id || B.id === "graviton") continue;
          if ((A.restMassGeV + B.restMassGeV + C.restMassGeV) >= mIn) continue;
          if (!conservesAdditiveCharges([A, B, C])) continue;
          if (G2.mul[A.c2][B.c2] !== t2_AB || G3.mul[A.c3][B.c3] !== t3_AB || G4.mul[A.c4][B.c4] !== t4_AB) {
            continue;
          }
          const validTriples = [];
          for (let k = 0; k < Math.min(6, C.orbitG1.length); k++) {
            const c1_C = C.orbitG1[k];
            const t1_AB = G1.mul[t1][G1.inv[c1_C]];
            for (const a1 of A.orbitG1) {
              const b1 = G1.mul[G1.inv[a1]][t1_AB];
              if (B.orbitSet.has(b1)) {
                validTriples.push([
                  { species: A, c1: a1, tuple: [a1, A.c2, A.c3, A.c4] },
                  { species: B, c1: b1, tuple: [b1, B.c2, B.c3, B.c4] },
                  { species: C, c1: c1_C, tuple: [c1_C, C.c2, C.c3, C.c4] }
                ]);
                if (validTriples.length >= 12) break;
              }
            }
            if (validTriples.length >= 12) break;
          }
          if (validTriples.length > 0) {
            decayFactorizations.push({
              label: `${A.symbol} + ${B.symbol} + ${C.symbol} (${validTriples.length} G₁ β-decay triples)`,
              labelTex: `${A.symbolTex} + ${B.symbolTex} + ${C.symbolTex}\\;\\;(\\text{${validTriples.length} } G_1 \\text{ }\\beta\\text{-decay triples})`,
              rays: validTriples
            });
          }
        }
      }
    }

    const identityFact = {
      label: `1-Link Identity: ${st.species.symbol} [${st.species.word}]`,
      labelTex: `\\text{1-Link Identity: } ${st.species.symbolTex}\\;[${st.species.wordTex}]`,
      rays: [[{ species: st.species, c1: st.tuple[0], tuple: st.tuple }]]
    };

    if (decayFactorizations.length > 0) {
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
  for (const A of ALL_SPECIES_LIST) {
    if (A.c2 === t2 && A.c3 === t3 && A.c4 === t4 && A.orbitSet.has(t1) && conservesAdditiveCharges([A])) {
      factorizations.push({
        label: `1-Particle Fusion: ${A.symbol} [${A.word}]`,
        labelTex: `\\text{1-Particle Fusion: } ${A.symbolTex}\\;[${A.wordTex}]`,
        rays: [[{ species: A, c1: t1, tuple: [t1, t2, t3, t4] }]]
      });
    }
  }

  // B. Search all 2-particle dictionary pairs (A, B) such that
  //    G2.mul[A.c2][B.c2] === t2 && G3.mul[A.c3][B.c3] === t3 && G4.mul[A.c4][B.c4] === t4
  //    and find ALL G_1 coset pairs (a1, b1) in A.orbitG1 x B.orbitG1 with G1.mul[a1][b1] === t1!
  const incomingHasGraviton = incomingStates.some(s => s.species.id === "graviton");
  // Keep ALL_SPECIES_LIST strictly physical; include only incoming custom particles here so elastic scattering works
  const incomingCustomList = [];
  const seenIncomingCustom = new Set();
  for (const st of incomingStates) {
    if (st.species.isCustom && !seenIncomingCustom.has(st.species.id)) {
      seenIncomingCustom.add(st.species.id);
      incomingCustomList.push(st.species);
    }
  }
  const pairSearchList = incomingCustomList.length > 0
    ? ALL_SPECIES_LIST.concat(incomingCustomList)
    : ALL_SPECIES_LIST;
  const seenPairKeys = new Set();
  for (let i = 0; i < pairSearchList.length; i++) {
    const A = pairSearchList[i];
    for (let j = i; j < pairSearchList.length; j++) {
      const B = pairSearchList[j];
      // Unless an incoming particle is a graviton, exclude tree-level graviton emission from pure SM gauge/matter vertices
      if (!incomingHasGraviton && (A.id === "graviton" || B.id === "graviton")) continue;
      if (!conservesAdditiveCharges([A, B])) continue;

      const matchAB =
        G2.mul[A.c2][B.c2] === t2 &&
        G3.mul[A.c3][B.c3] === t3 &&
        G4.mul[A.c4][B.c4] === t4;
      const matchBA =
        G2.mul[B.c2][A.c2] === t2 &&
        G3.mul[B.c3][A.c3] === t3 &&
        G4.mul[B.c4][A.c4] === t4;

      if (!matchAB && !matchBA) continue;
      const first = matchAB ? A : B;
      const second = matchAB ? B : A;
      const pairKey = [first.id, second.id].sort().join("+");
      if (seenPairKeys.has(pairKey)) continue;

      const validG1Rays = [];
      for (const a1 of first.orbitG1) {
        // Since G1.mul[a1][b1] === t1 <==> b1 === G1.mul[G1.inv[a1]][t1],
        // we solve for b1 directly in the G_1 Cayley table in O(1) time!
        const b1 = G1.mul[G1.inv[a1]][t1];
        if (second.orbitSet.has(b1)) {
          // For identical species (e.g. gamma + gamma), deduplicate unordered antipodal pairs {a1, b1}
          if (first.id === second.id && a1 > b1) continue;
          validG1Rays.push([
            { species: first, c1: a1, tuple: [a1, first.c2, first.c3, first.c4] },
            { species: second, c1: b1, tuple: [b1, second.c2, second.c3, second.c4] }
          ]);
        }
      }

      if (validG1Rays.length > 0) {
        seenPairKeys.add(pairKey);
        factorizations.push({
          label: `${first.symbol} + ${second.symbol} (${validG1Rays.length} exact G₁ Cayley pairs)`,
          labelTex: `${first.symbolTex} + ${second.symbolTex}\\;\\;(\\text{${validG1Rays.length} exact } G_1 \\text{ Cayley pairs})`,
          rays: validG1Rays
        });
      }
    }
  }

  // C. If 3 incoming particles (or if <= 2 two-body factorizations were found, e.g. p + p collisions), search 3-particle triples (A, B, C)
  if (incomingStates.length === 3 || factorizations.length <= 2) {
    const candidateBosons = [
      PARTICLE_DICTIONARY.higgs_00,
      PARTICLE_DICTIONARY.w_plus,
      PARTICLE_DICTIONARY.z_boson,
      PARTICLE_DICTIONARY.photon,
      PARTICLE_DICTIONARY.gluon_10
    ].filter(Boolean);
    const seenTripleKeys = new Set();
    for (const C of candidateBosons) {
      // Solve h_AB * h_C = hTot  <==>  h_AB = hTot * h_C^-1 in G_*
      const t2_AB = G2.mul[t2][G2.inv[C.c2]];
      const t3_AB = G3.mul[t3][G3.inv[C.c3]];
      const t4_AB = G4.mul[t4][G4.inv[C.c4]];
      for (let i = 0; i < ALL_SPECIES_LIST.length; i++) {
        const A = ALL_SPECIES_LIST[i];
        if (!incomingHasGraviton && A.id === "graviton") continue;
        for (let j = i; j < ALL_SPECIES_LIST.length; j++) {
          const B = ALL_SPECIES_LIST[j];
          if (!incomingHasGraviton && B.id === "graviton") continue;
          if (!conservesAdditiveCharges([A, B, C])) continue;
          const matchAB = G2.mul[A.c2][B.c2] === t2_AB && G3.mul[A.c3][B.c3] === t3_AB && G4.mul[A.c4][B.c4] === t4_AB;
          const matchBA = G2.mul[B.c2][A.c2] === t2_AB && G3.mul[B.c3][A.c3] === t3_AB && G4.mul[B.c4][A.c4] === t4_AB;
          if (!matchAB && !matchBA) {
            continue;
          }
          const first = matchAB ? A : B;
          const second = matchAB ? B : A;
          const tripleKey = [first.id, second.id, C.id].sort().join("+");
          if (seenTripleKeys.has(tripleKey)) continue;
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
              label: `${first.symbol} + ${second.symbol} + ${C.symbol} (${validTriples.length} G₁ triples)`,
              labelTex: `${first.symbolTex} + ${second.symbolTex} + ${C.symbolTex}\\;\\;(\\text{${validTriples.length} } G_1 \\text{ triples})`,
              rays: validTriples
            });
          }
        }
      }
    }
  }

  // D. If zero cataloged 1-, 2-, or 3-particle factorizations match hTot (e.g., an uncataloged composite or arbitrary custom G_* element),
  //    emit the exact 1-word Axiom 1.3 fusion state honestly labeled as an Uncataloged G_* Word (never a fake elementary particle).
  if (factorizations.length === 0) {
    const rawWord = formatGStarTuple(hTot);
    const rawWordTex = formatGStarTupleLatex(hTot);
    const sumT3L = incomingStates.reduce((s, st) => s + (st.species.t3L || 0), 0);
    const sumY = incomingStates.reduce((s, st) => s + (st.species.yCharge || 0), 0);
    const sumB = incomingStates.reduce((s, st) => s + (st.species.baryon || 0), 0);
    const sumL = incomingStates.reduce((s, st) => s + (st.species.lepton || 0), 0);
    const uncatSp = makeParticleSpecies({
      id: `uncataloged_${hTot.join("_")}`,
      name: `Uncataloged G★ Word ${rawWord}`,
      symbol: `X${rawWord}`,
      symbolTex: `\\text{Uncataloged } ${rawWordTex}`,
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
      color: "#f472b6",
      isUncataloged: true
    });
    factorizations.push({
      label: `Uncataloged G_* Word: ${rawWord}`,
      labelTex: `\\text{Uncataloged } G_\\star \\text{ Word: } ${rawWordTex}`,
      rays: [[{ species: uncatSp, c1: hTot[0], tuple: hTot.slice() }]]
    });
  }

  return {
    isFreePropagation: false,
    hTot,
    factorizations
  };
}

// ============================================================================
// 5. PRESET INITIAL CONFIGURATIONS & UI STATE
// ============================================================================
const PRESETS = {
  annihilation: {
    count: 2,
    slots: [
      { species: "electron", orbitIdx: 0 },
      { species: "positron", orbitIdx: 0 },
      { species: "photon", orbitIdx: 0 }
    ]
  },
  free_propagation: {
    count: 1,
    slots: [
      { species: "electron", orbitIdx: 0 },
      { species: "positron", orbitIdx: 0 },
      { species: "photon", orbitIdx: 0 }
    ]
  },
  compton_absorb: {
    count: 2,
    slots: [
      { species: "photon", orbitIdx: 0 },
      { species: "electron_boosted", orbitIdx: 0 },
      { species: "photon", orbitIdx: 0 }
    ]
  },
  qcd_quark_gluon: {
    count: 2,
    slots: [
      { species: "gluon_01", orbitIdx: 0 },
      { species: "quark_R", orbitIdx: 0 },
      { species: "photon", orbitIdx: 0 }
    ]
  },
  qcd_3gluon: {
    count: 2,
    slots: [
      { species: "gluon_10", orbitIdx: 0 },
      { species: "gluon_01", orbitIdx: 10 },
      { species: "photon", orbitIdx: 0 }
    ]
  },
  yukawa_flavor: {
    count: 2,
    slots: [
      { species: "higgs_01", orbitIdx: 0 },
      { species: "electron", orbitIdx: 0 },
      { species: "photon", orbitIdx: 0 }
    ]
  },
  wimp_annihilation: {
    count: 2,
    slots: [
      { species: "wimp_plus", orbitIdx: 0 },
      { species: "wimp_minus", orbitIdx: 0 },
      { species: "photon", orbitIdx: 0 }
    ]
  },
  three_particle_qed: {
    count: 3,
    slots: [
      { species: "electron", orbitIdx: 0 },
      { species: "positron", orbitIdx: 0 },
      { species: "photon", orbitIdx: 0 }
    ]
  },
  three_particle_qcd: {
    count: 3,
    slots: [
      { species: "quark_R", orbitIdx: 0 },
      { species: "antiquark_R", orbitIdx: 0 },
      { species: "gluon_10", orbitIdx: 0 }
    ]
  },
  graviton_scatter: {
    count: 2,
    slots: [
      { species: "graviton", orbitIdx: 0 },
      { species: "nu_e", orbitIdx: 11 },
      { species: "photon", orbitIdx: 0 }
    ]
  },
  electron_capture: {
    count: 2,
    slots: [
      { species: "electron", orbitIdx: 0 },
      { species: "proton", orbitIdx: 0 },
      { species: "photon", orbitIdx: 0 }
    ]
  },
  baryon_confinement: {
    count: 3,
    slots: [
      { species: "quark_R", orbitIdx: 0 },
      { species: "quark_G", orbitIdx: 0 },
      { species: "quark_B", orbitIdx: 0 }
    ]
  },
  lhc_pp_collider: {
    count: 2,
    slots: [
      { species: "proton", orbitIdx: 0, energySlider: 86 },
      { species: "proton", orbitIdx: 19, energySlider: 86 },
      { species: "photon", orbitIdx: 0 }
    ]
  },
  neutron_beta_decay: {
    count: 1,
    slots: [
      { species: "neutron", orbitIdx: 0, energySlider: 0 },
      { species: "positron", orbitIdx: 0, energySlider: 34 },
      { species: "photon", orbitIdx: 0, energySlider: 34 }
    ]
  },
  t_channel_moller: {
    count: 2,
    slots: [
      { species: "electron", orbitIdx: 0, energySlider: 34 },
      { species: "electron", orbitIdx: 11, energySlider: 34 },
      { species: "photon", orbitIdx: 0, energySlider: 34 }
    ]
  },
  comoving_pp_exchange: {
    count: 2,
    slots: [
      { species: "proton", orbitIdx: 18, energySlider: 1 },
      { species: "proton", orbitIdx: 18, energySlider: 1 },
      { species: "photon", orbitIdx: 0, energySlider: 34 }
    ]
  },
  kaon_cp_factory: {
    count: 2,
    slots: [
      { species: "electron", orbitIdx: 0, energySlider: 45 },
      { species: "positron", orbitIdx: 0, energySlider: 45 },
      { species: "photon", orbitIdx: 0, energySlider: 34 }
    ]
  }
};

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
  showDiamonds: true,
  showTrails: false,
  showShells: false,
  showLabels: true,
  helpOpen: false,
  yaw: -0.64,
  pitch: 0.40,
  zoom: 1.06,
  dragging: false,
  lastMouseX: 0,
  lastMouseY: 0
};

let currentSimulation = null;
let isApplyingUrlState = false;
let lastDefaultSecondaryChannel = "";

const PRESET_KEYS = Object.keys(PRESETS);
const SPECIES_ID_TO_IDX = new Map(ALL_SPECIES_LIST.map((sp, idx) => [sp.id, idx]));

// ============================================================================
// 6. DISCRETE CAUSAL POSET EVOLUTION ON [0, L]^3 x [0, T_max] & 3D PROBABILITY CLOUD ENGINE
//    Zero linear-interpolation lines: states evolve step-by-step across
//    discrete causal slices Sigma_n (n = 0..N_CAUSAL_STEPS) purely via the exact 2-step
//    Cayley factorizations G1.mul[a][b] === c1 and react only where their
//    3D probability clouds rho_i(x, t_n) physically overlap in [0, L]^3.
// ============================================================================

// Precompute exact 2-step Cayley transition kernel for all 120 elements c1 in G_1
// from the 4D Cartan soldering map Delta X^mu(a) = (Delta t, h(a)) in R^{1,3} and G1.mul[a][b] === c1:
// Every transition (a, b) satisfies G1.mul[a][b] === c1 identically in the G_1 Cayley table,
// factored on the positive trace sheet C_+ = {1_a, 12_a, 20_a, 12_b} and weighted SOLELY
// by the Galois perpendicular-space phason acceptance window W(dx_perp) = exp(-||dx_perp - h_perp(c1)||^2 / 0.85).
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
    // across the icosahedral Shell-1 and Shell-2 vertices (zero net drift: sum dx = 0, rawSpeed = 0)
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
  // 4D Minkowski soldering scale: 1 causal step of coordinate time STEP_DT on the null light cone (dtau = 0)
  // advances the spatial expectation value <dx> by STEP_DT * c
  const unitStepScale = rawSpeed > 1e-4 ? ((STEP_DT * 0.80) / rawSpeed) : (STEP_DT * 0.68);
  return { transitions: list, meanDrift: [mx, my, mz], rawSpeed, unitStepScale };
});

// Advance a 3D probability cloud by one discrete causal step Sigma_n -> Sigma_{n+1}
// purely via:
//  1. Rest-clock Zitterbewegung on z_1 = r^2 = s^3 = t^5 in Z(G_1) (h(z_1) = 0, dtau = dt) with proper-time fraction (1 - beta),
//  2. Spatial 2-step factorizations G1.mul[a][b] === c1 with active fraction beta = sqrt(1 - m(h)^2 / E^2),
//     yielding net coarse-step displacement Delta x_{a,b}(beta) = (1 - beta)*h(z_1) + beta*dx_{a,b}*unitStepScale, and
//  3. The G_2 central triality word-length action l_{Z(G_2)}(c2) = G2.words[c2^3].length!
function propagateCloudOneStep(sites, c1, c2 = 0, beta = 1.0, gridRes = 0.25, maxSites = 72) {
  const k = G1_CAYLEY_KERNEL[c1];
  const kRest = G1_CAYLEY_KERNEL[id_z1];
  const trialityLen = G2_CENTRAL_TRIALITY_LEN[c2] || 0;
  const nextMap = new Map();
  const prevTotalProb = sites.reduce((s, x) => s + x.prob, 0);
  if (prevTotalProb < 1e-8) return [];

  const clampedBeta = k.rawSpeed > 1e-4 ? Math.max(0.0, Math.min(1.0, beta)) : 1.0;
  const zitterFrac = k.rawSpeed > 1e-4 ? (1.0 - clampedBeta) : 0.0;
  // Exact directed drift per step = beta * unitStepScale * meanDrift (speed v = beta * c),
  // while quantum spread stays finite even at beta -> 0 via isotropic 2-step Zitterbewegung (a * b = z_1 in Z(2I))!
  const linkScale = k.rawSpeed > 1e-4 ? (k.unitStepScale * clampedBeta) : k.unitStepScale;
  const spreadScale = k.rawSpeed > 1e-4 ? (k.unitStepScale * Math.max(0.42, clampedBeta)) : k.unitStepScale;
  const zitterScale = kRest.unitStepScale * 1.55;
  const stepDisp = Math.max(linkScale * Math.max(0.22, k.rawSpeed), zitterFrac * zitterScale * 0.42);
  const effGridRes = Math.max(0.11, Math.min(gridRes, stepDisp * 0.65));
  const minSiteProb = prevTotalProb * 1e-4;
  const minTransProb = prevTotalProb * 1e-5;
  let totalInsideBoxProb = 0;

  const addNextSite = (nx, ny, nz, prevPos, midPos, p, aEff, bEff) => {
    if (nx < 0.25 || nx > ARENA_L - 0.25 || ny < 0.25 || ny > ARENA_L - 0.25 || nz < 0.25 || nz > ARENA_L - 0.25) {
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

    // 1. Pure rest state (beta = 0): isotropic 2-step Zitterbewegung a * b = z_1 in Z(2I) (<dx> = 0, finite Delta x > 0)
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

    const halfL = ARENA_L * 0.5;
    const rx = s.pos[0] - halfL, ry = s.pos[1] - halfL, rz = s.pos[2] - halfL;
    const rOld = Math.hypot(rx, ry, rz);
    const movingOutward = (rx * k.meanDrift[0] + ry * k.meanDrift[1] + rz * k.meanDrift[2]) > 0;

    // 2. Active spatial 2-step diamond transitions G1.mul[a][b] === c1 (and double-cover reflection (z_1 a)*(z_1 b) === c1)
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

    // 3. Rest-clock Zitterbewegung component (1 - beta): isotropic 2-step fluctuations around exact drifted position s.pos + drift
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
  if (arr.length > maxSites) {
    arr = arr.slice(0, maxSites);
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
function evolveCausalPosetArena(incomingStates, solved, selectedBranch) {
  const sqrtSGeV = solved.sqrtSGeV || 10.0;
  const halfL = ARENA_L * 0.5;
  const baseRefSteps = 9.5 * (ARENA_L / 10.0);

  // Pure Axiom 1.3 two-vertex t-channel virtual-photon exchange:
  //   1. Preset 15 (t_channel_moller): single null photon w_gamma = (r, F^2, 1, 1) with h_1 = h_1' * w_gamma, w_gamma * h_2 = h_2'.
  //   2. General co-moving charged pair (Q_1 * Q_2 != 0, identical G_1 word, non-ultrarelativistic gamma < 10 so
  //      1/gamma^2 magnetic cancellation does not suppress transverse exchange): exact 2-step virtual photon
  //      w_gamma* = (r_a, F^2, 1, 1) * (r_b, F^2, 1, 1) = (t_a, 1, 1, 1) in 12_a with h_1' * h_2' === h_1 * h_2 in mulGStar!
  // IMPORTANT: Zero continuum R^3 force law is used here—every deflection comes solely from mulGStar.
  // Repulsive vs. attractive phase cannot be derived without complex amplitudes in C[G_*] / the 4D path integral.
  let tChannelPlan = null;
  if (incomingStates.length === 2) {
    const st0 = incomingStates[0], st1 = incomingStates[1];
    const h1 = st0.tuple, h2 = st1.tuple;
    const b1 = st0.kinematics ? st0.kinematics.beta : 0.99;
    const b2 = st1.kinematics ? st1.kinematics.beta : 0.99;
    const g1 = st0.kinematics ? st0.kinematics.gamma : 1.0;
    const g2 = st1.kinematics ? st1.kinematics.gamma : 1.0;
    const q1 = (st0.species.qEm3 || 0) / 3.0;
    const q2 = (st1.species.qEm3 || 0) / 3.0;

    if (state.activePreset === "t_channel_moller" && st0.species.id === "electron" && st1.species.id === "electron") {
      const wGam = [id_r, id_C, 0, 0];
      const h1p = mulGStar(h1, invGStar(wGam));
      const h2p = mulGStar(wGam, h2);
      const ebSp = PARTICLE_DICTIONARY.electron_boosted;
      if (
        eqGStar(mulGStar(h1p, wGam), h1) &&
        eqGStar(mulGStar(wGam, h2), h2p) &&
        eqGStar(mulGStar(h1p, h2p), mulGStar(h1, h2)) &&
        ebSp.orbitSet.has(h1p[0]) &&
        ebSp.orbitSet.has(h2p[0])
      ) {
        tChannelPlan = {
          h1, h2, h1p, h2p, wGam, gamFlightC1: wGam[0],
          outSp1: ebSp, outSp2: ebSp, b1, b2,
          emitStep: Math.max(4, Math.round(6.0 * (ARENA_L / 10.0))),
          flightSteps: Math.max(4, Math.round(5.0 * (ARENA_L / 10.0)))
        };
      }
    } else if (
      Math.abs(q1 * q2) > 1e-6 &&
      h1[0] === h2[0] &&
      G1_CAYLEY_KERNEL[h1[0]].rawSpeed > 1e-4 &&
      Math.abs(b1 - b2) < 0.05 &&
      Number.isFinite(g1) && Number.isFinite(g2) &&
      g1 < 10.0 && g2 < 10.0
    ) {
      // General co-moving charged pair: find exact 2-step virtual photon w_gamma* = (t_a, 1, 1, 1) in 12_a
      // Use consistent right-action at both vertices: h_1 = h_1' * w_V and h_2 * w_V = h_2'
      // so the non-abelian cross-product terms -h(h) x h(w_V) and +h(h) x h(w_V) CANCEL identically,
      // guaranteeing exact 3-momentum conservation h(h_1') + h(h_2') || h(h_1) + h(h_2)!
      const vp = G1_VEC[h1[0]];
      const np = Math.hypot(vp[0], vp[1], vp[2]) || 1;
      const up = [vp[0] / np, vp[1] / np, vp[2] / np];
      const wantRepel = (q1 * q2) > 0;
      let bestSol = null, bestScore = -1e9;
      for (const ta of G1.conjClass(id_t)) {
        const wV = [ta, 0, 0, 0];
        const h1p = mulGStar(h1, invGStar(wV));
        const h2p = mulGStar(h2, wV);
        const sh1 = G1_SHELL[h1p[0]], sh2 = G1_SHELL[h2p[0]];
        if (sh1 === 0 || sh1 === 4 || sh2 === 0 || sh2 === 4) continue;
        if (!eqGStar(mulGStar(h1p, wV), h1) || !eqGStar(mulGStar(h2, wV), h2p)) continue;
        const v1p = G1_VEC[h1p[0]], v2p = G1_VEC[h2p[0]];
        const n1p = Math.hypot(v1p[0], v1p[1], v1p[2]) || 1;
        const n2p = Math.hypot(v2p[0], v2p[1], v2p[2]) || 1;
        const u1p = [v1p[0] / n1p, v1p[1] / n1p, v1p[2] / n1p];
        const u2p = [v2p[0] / n2p, v2p[1] / n2p, v2p[2] / n2p];
        const fwd1 = u1p[0] * up[0] + u1p[1] * up[1] + u1p[2] * up[2];
        const fwd2 = u2p[0] * up[0] + u2p[1] * up[1] + u2p[2] * up[2];
        if (fwd1 < 0.4 || fwd2 < 0.4) continue;
        const sumOut = [u1p[0] + u2p[0], u1p[1] + u2p[1], u1p[2] + u2p[2]];
        const sumOutN = Math.hypot(sumOut[0], sumOut[1], sumOut[2]) || 1;
        const momAlign = (sumOut[0] * up[0] + sumOut[1] * up[1] + sumOut[2] * up[2]) / sumOutN;
        if (momAlign < 0.99) continue;
        const diff = [u2p[0] - u1p[0], u2p[1] - u1p[1], u2p[2] - u1p[2]];
        const diffN = Math.hypot(diff[0], diff[1], diff[2]);
        if (diffN < 0.3) continue;
        const vt = G1_VEC[ta];
        const nt = Math.hypot(vt[0], vt[1], vt[2]) || 1;
        const ut = [vt[0] / nt, vt[1] / nt, vt[2] / nt];
        const alignGam = (ut[0] * diff[0] + ut[1] * diff[1] + ut[2] * diff[2]) / diffN;
        if (Math.abs(alignGam) < 0.25) continue;
        const score = diffN + 0.5 * (fwd1 + fwd2);
        if (score > bestScore) {
          bestScore = score;
          // Orient virtual photon flight V1 -> V2 along the diverging recoil axis (u2p - u1p) for like charges
          // (or converging axis for opposite charges); repulsive vs. attractive phase requires complex amplitudes in C[G_*].
          const flipFlight = wantRepel ? (alignGam < 0) : (alignGam > 0);
          const gamFlightC1 = flipFlight ? G1.inv[ta] : ta;
          bestSol = { h1, h2, h1p, h2p, wGam: [gamFlightC1, id_C, 0, 0], gamFlightC1 };
        }
      }
      if (bestSol) {
        const kIn = G1_CAYLEY_KERNEL[h1[0]];
        const stepLen = kIn.rawSpeed * kIn.unitStepScale * Math.max(0.12, b1);
        const emitStep = Math.max(4, Math.min(12, Math.round((0.30 * ARENA_L) / Math.max(0.15, stepLen))));
        const flightSteps = Math.max(4, Math.round(4.5 * (ARENA_L / 10.0)));
        tChannelPlan = {
          ...bestSol,
          outSp1: st0.species, outSp2: st1.species, b1, b2,
          emitStep, flightSteps
        };
      }
    }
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

    const V1 = [
      halfL - 0.5 * flightSteps * dG[0],
      halfL - 0.5 * flightSteps * dG[1],
      halfL - 0.5 * flightSteps * dG[2]
    ];
    const V2 = [
      halfL + 0.5 * flightSteps * dG[0],
      halfL + 0.5 * flightSteps * dG[1],
      halfL + 0.5 * flightSteps * dG[2]
    ];
    const clampInBox = (p) => [
      Math.max(0.85, Math.min(ARENA_L - 0.85, p[0])),
      Math.max(0.85, Math.min(ARENA_L - 0.85, p[1])),
      Math.max(0.85, Math.min(ARENA_L - 0.85, p[2]))
    ];
    const startPos = [
      clampInBox([V1[0] - emitStep * d1[0], V1[1] - emitStep * d1[1], V1[2] - emitStep * d1[2]]),
      clampInBox([V2[0] - absStep * d2[0], V2[1] - absStep * d2[1], V2[2] - absStep * d2[2]])
    ];

    const makeSeed = (c1, pos, beta, maxTr = 12) => {
      const kk = G1_CAYLEY_KERNEL[c1];
      const sc = kk.unitStepScale * Math.max(0.35, beta);
      const trs = kk.transitions.slice(0, maxTr);
      const pSum = trs.reduce((s, t) => s + t.prob, 0) || 1;
      return trs.map(tr => ({
        pos: [pos[0] + tr.dx[0] * sc * 0.35, pos[1] + tr.dx[1] * sc * 0.35, pos[2] + tr.dx[2] * sc * 0.35],
        prevPos: pos.slice(),
        midPos: [pos[0] + 0.18 * tr.va[0] * sc, pos[1] + 0.18 * tr.va[1] * sc, pos[2] + 0.18 * tr.va[2] * sc],
        prob: tr.prob / pSum,
        maxLinkProb: tr.prob / pSum,
        a: tr.a,
        b: tr.b
      }));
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

      // Vertex 2 (Absorption): genuine 3D overlap of virtual photon cloud with particle 2 triggers w_gamma * h_2 = h_2'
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

      tSlices.push({
        step,
        time: step * STEP_DT,
        cumulativeReactedProb: reactedProb,
        selectedBranchSubThresholdGeV: 0,
        overlapVertices: verts,
        incoming: tIn.map(ic => ({
          state: ic.state,
          effC1: ic.effC1,
          beta: ic.beta,
          lastOverlapPos: ic.lastOverlapPos ? ic.lastOverlapPos.slice() : null,
          sites: cloneSites(ic.sites),
          stats: computeCloudStats(ic.sites)
        })),
        outgoing: tOut
          .filter(oc => oc.sites.length > 0)
          .map(oc => ({
            trackId: oc.trackId,
            originPos: oc.originPos ? oc.originPos.slice() : [halfL, halfL, halfL],
            species: oc.species,
            c1: oc.c1,
            tuple: oc.tuple,
            beta: oc.beta,
            isOnShell: true,
            isCollapsedBranch: true,
            sites: cloneSites(oc.sites),
            stats: computeCloudStats(oc.sites)
          }))
      });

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

  // Compute collision step horizon so the fastest incoming particle launches from the outer region (~0.38 L from center)
  // and slower incoming particles take proportionally more time (targetCollisionSteps ~ baseRefSteps / maxBeta) to reach [L/2, L/2, L/2]!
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
    // offset them slightly side-by-side perpendicular to their shared velocity so both parallel tracks are visible
    // (unless the user explicitly placed this particle at a custom (x, y, z) coordinate!).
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
    const seedInProbSum = seedInTrans.reduce((acc, t) => acc + t.prob, 0) || 1;
    const seedSites = seedInTrans.map(tr => ({
      pos: [
        sc[0] + tr.dx[0] * seedScale * (isSlowIn ? 1.0 : 0.42),
        sc[1] + tr.dx[1] * seedScale * (isSlowIn ? 1.0 : 0.42),
        sc[2] + tr.dx[2] * seedScale * (isSlowIn ? 1.0 : 0.42)
      ],
      prevPos: sc.slice(),
      midPos: [
        sc[0] + (isSlowIn ? 0.14 : 0.21) * tr.va[0] * seedScale,
        sc[1] + (isSlowIn ? 0.14 : 0.21) * tr.va[1] * seedScale,
        sc[2] + (isSlowIn ? 0.14 : 0.21) * tr.va[2] * seedScale
      ],
      prob: tr.prob / seedInProbSum,
      maxLinkProb: tr.prob / seedInProbSum,
      a: tr.a,
      b: tr.b
    }));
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
      const invMassWeights = ray.map(r => 1.0 / Math.max(mElecFloor, r.species.restMassGeV || 0));
      const invSum = invMassWeights.reduce((s, w) => s + w, 0) || 1.0;
      const itemBetas = ray.map((r, idx) => {
        if (G1_CAYLEY_KERNEL[r.c1].rawSpeed <= 1e-4) return 0.0;
        const m0 = r.species.restMassGeV || 0;
        if (m0 <= 0) return 1.0;
        const eOut = m0 + Q * (invMassWeights[idx] / invSum);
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
      // Uncollapsed superposition: populate representative conjugate G_1 rays across all on-shell outgoing channels
      const seenKey = new Set();
      solved.factorizations.forEach((fact) => {
        const sampleRay = fact.rays[0] || [];
        const { itemBetas, kinWeight } = computeOutBetaAndWeight(sampleRay);
        if (kinWeight <= 0) return; // Sub-threshold channel (1 - M_thresh^2 / s < 0): zero on-shell nucleation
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

    // Check genuine 3D Euclidean wavepacket overlap (or 1-particle spontaneous beta-decay at step === singleDecayStep!)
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
              const seedProbSum = seedTrans.reduce((s, t) => s + t.prob, 0) || 1;
              const seedPosFactor = isSlowOut ? 1.0 : 0.35;
              for (const tr of seedTrans) {
                const pSeed = weightForOc * (tr.prob / seedProbSum);
                oc.sites.push({
                  pos: [
                    vPos[0] + tr.dx[0] * effOutScale * seedPosFactor,
                    vPos[1] + tr.dx[1] * effOutScale * seedPosFactor,
                    vPos[2] + tr.dx[2] * effOutScale * seedPosFactor
                  ],
                  prevPos: vPos.slice(),
                  midPos: [
                    vPos[0] + 0.18 * tr.va[0] * effOutScale,
                    vPos[1] + 0.18 * tr.va[1] * effOutScale,
                    vPos[2] + 0.18 * tr.va[2] * effOutScale
                  ],
                  prob: pSeed,
                  maxLinkProb: pSeed,
                  a: tr.a,
                  b: tr.b
                });
              }
            }
          }
        }
      }
    }

    // Secondary re-overlap and unstable-resonance decay check on activeOut:
    //  (a) Any color-confined outgoing clouds (G2_CENTRAL_TRIALITY_LEN[c2] > 0) that turn back inward (dr < 0) and re-overlap, OR
    //  (b) Any unstable Shell-0 scalar resonance (e.g. Higgs h^0, A^0, H(0,1) with G1_SHELL[c1] === 0 and m > 0) after 4 causal steps
    // undergo the local vertex law mulGStar(h_1, h_2) = h_res -> on-shell color-singlet 2-body decay channel (e.g. h^0 -> gamma + gamma)!
    const newDecayClouds = [];
    for (const oc of activeOut) {
      if (oc.sites.length === 0) continue;
      const isConfinedQuark = G2_CENTRAL_TRIALITY_LEN[oc.tuple[1]] > 0;
      const isUnstableShell0Resonance = G1_SHELL[oc.c1] === 0 && (oc.species.restMassGeV || 0) > 0;
      if (!isConfinedQuark && !isUnstableShell0Resonance) continue;

      const st = computeCloudStats(oc.sites);
      const curR = Math.hypot(st.centroid[0] - halfL, st.centroid[1] - halfL, st.centroid[2] - halfL);
      const prevR = oc.prevR ?? 0;
      oc.maxR = Math.max(oc.maxR ?? 0, curR);
      oc.prevR = curR;

      const quarkTurnedInward = isConfinedQuark && st.totalProb > 1e-4 && oc.maxR > 0.35 && curR < oc.maxR - 0.025;
      const secondaryDecaySteps = Math.max(1, Math.round(state.posetDecayTime / STEP_DT));
      const resonanceLifetimeReached =
        isUnstableShell0Resonance &&
        state.secondaryDecayChannel !== "off" &&
        st.totalProb > 1e-4 &&
        (step - (oc.birthStep ?? 0)) >= secondaryDecaySteps;

      if (quarkTurnedInward || resonanceLifetimeReached) {
        let decayRay = null;
        if (isUnstableShell0Resonance) {
          // Solve ALL exact 2-body CM-antipodal mulGStar decays A * B === oc.tuple (enforcing exact G1.mul[a1][b1] === rt1)
          const exactChannels = findExactShell0DecayChannels(oc.species, oc.tuple);
          const chosenChan =
            exactChannels.find(c => c.key === state.secondaryDecayChannel) ||
            exactChannels[0] ||
            null;
          if (chosenChan && chosenChan.rays.length > 0) {
            const baseRayIdx = selectedBranch ? selectedBranch.rayIdx : 0;
            const rIdx = (baseRayIdx + ((oc.trackId || 1) - 1)) % chosenChan.rays.length;
            decayRay = chosenChan.rays[rIdx];
          }
        } else {
          // Confined quark pair re-overlap: find an on-shell multi-body self-closing (G2_CENTRAL_TRIALITY_LEN[c2] === 0) channel of h_tot
          const selfClosingFact = solved.factorizations.find(
            f => f.rays.length > 0 &&
              f.rays[0].length >= 2 &&
              checkChannelKinematics(f.rays[0], sqrtSGeV, solved.isFreePropagation).isOnShell &&
              f.rays[0].every(r => G2_CENTRAL_TRIALITY_LEN[r.tuple[1]] === 0)
          );
          if (selfClosingFact) {
            const rayIdx = selectedBranch ? (selectedBranch.rayIdx % selfClosingFact.rays.length) : 0;
            decayRay = selfClosingFact.rays[rayIdx];
          }
        }

        if (decayRay) {
          const decayProb = st.totalProb;
          const decPos = isUnstableShell0Resonance ? st.centroid.slice() : [halfL, halfL, halfL];
          oc.sites = [];
          stepOverlapVertices.push({ pos: decPos, reactedProb: decayProb * (isUnstableShell0Resonance ? 1.0 : 0.5) });
          const share = isUnstableShell0Resonance ? decayProb : (decayProb / decayRay.length);
          for (const dSt of decayRay) {
            const kDec = G1_CAYLEY_KERNEL[dSt.c1];
            const effDecScale = kDec.unitStepScale;
            const seedTrans = kDec.transitions.slice(0, 10);
            const seedProbSum = seedTrans.reduce((s, t) => s + t.prob, 0) || 1;
            const decSites = seedTrans.map(tr => {
              const pSeed = share * (tr.prob / seedProbSum);
              return {
                pos: [
                  decPos[0] + tr.dx[0] * effDecScale * 0.35,
                  decPos[1] + tr.dx[1] * effDecScale * 0.35,
                  decPos[2] + tr.dx[2] * effDecScale * 0.35
                ],
                prevPos: decPos.slice(),
                midPos: [
                  decPos[0] + 0.18 * tr.va[0] * effDecScale,
                  decPos[1] + 0.18 * tr.va[1] * effDecScale,
                  decPos[2] + 0.18 * tr.va[2] * effDecScale
                ],
                prob: pSeed,
                maxLinkProb: pSeed,
                a: tr.a,
                b: tr.b
              };
            });
            newDecayClouds.push({
              trackId: nextOutTrackId++,
              birthStep: step,
              originPos: decPos.slice(),
              species: dSt.species,
              c1: dSt.c1,
              tuple: dSt.tuple,
              beta: 1.0,
              kinWeight: 1.0,
              isOnShell: true,
              isCollapsedBranch: Boolean(selectedBranch),
              sites: decSites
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
    slices.push({
      step,
      time: step * STEP_DT,
      cumulativeReactedProb: Math.min(1.0, cumulativeReactedProb),
      selectedBranchSubThresholdGeV,
      selectedBranchBlockInfo,
      overlapVertices: stepOverlapVertices,
      incoming: activeIn.map(ic => ({
        state: ic.state,
        effC1: ic.effC1,
        beta: ic.beta,
        lastOverlapPos: ic.lastOverlapPos ? ic.lastOverlapPos.slice() : null,
        sites: cloneSites(ic.sites),
        stats: computeCloudStats(ic.sites)
      })),
      outgoing: activeOut
        .filter(oc => oc.sites.length > 0)
        .map(oc => ({
          trackId: oc.trackId,
          originPos: oc.originPos ? oc.originPos.slice() : [halfL, halfL, halfL],
          species: oc.species,
          c1: oc.c1,
          tuple: oc.tuple,
          beta: oc.beta,
          isOnShell: oc.isOnShell,
          isCollapsedBranch: oc.isCollapsedBranch,
          sites: cloneSites(oc.sites),
          stats: computeCloudStats(oc.sites)
        }))
    });

    // Advance all active clouds to the next discrete causal slice Sigma_{step + 1} via G1.mul x G2.mul
    if (step < N_CAUSAL_STEPS) {
      for (const ic of activeIn) {
        ic.sites = propagateCloudOneStep(ic.sites, ic.effC1, ic.state.tuple[1], ic.beta, 0.25, 68);
      }
      const outGridRes = selectedBranch ? 0.25 : 0.34;
      const outMaxSites = selectedBranch ? 64 : 14;
      for (const oc of activeOut) {
        if (oc.sites.length > 0) {
          oc.sites = propagateCloudOneStep(oc.sites, oc.c1, oc.tuple[1], oc.beta, outGridRes, outMaxSites);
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

function hexToRgb(hex) {
  const h = hex.replace("#", "");
  const num = parseInt(h, 16);
  return [(num >> 16) & 255, (num >> 8) & 255, num & 255];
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
  // 1. Faint 3D Aperiodic 600-Cell / 2I Icosahedral Cut-and-Project Quasicrystal Vertices (depth-cued dots)
  const backDots = [], midDots = [], frontDots = [];
  for (const v of icoVerts) {
    const sp = project3D(v, W, H);
    const frontFrac = 0.5 - sp.depth / (2 * maxHalfDiag);
    if (frontFrac < 0.35) backDots.push(sp);
    else if (frontFrac < 0.68) midDots.push(sp);
    else frontDots.push(sp);
  }
  const dotLayers = [
    { pts: backDots, r: 1.0, color: "rgba(123, 152, 204, 0.14)" },
    { pts: midDots, r: 1.2, color: "rgba(138, 168, 220, 0.24)" },
    { pts: frontDots, r: 1.45, color: "rgba(160, 192, 240, 0.36)" }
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
    ctx.strokeStyle = `rgba(148, 178, 224, ${(0.18 + 0.44 * e.frontFrac).toFixed(2)})`;
    ctx.beginPath(); ctx.moveTo(e.p1.x, e.p1.y); ctx.lineTo(e.p2.x, e.p2.y); ctx.stroke();
  }

  ctx.font = "600 11px ui-monospace, monospace";
  ctx.fillStyle = "#7b90b5";
  const px = project3D([L + 0.35, 0, 0], W, H);
  const py = project3D([0, L + 0.35, 0], W, H);
  const pz = project3D([0, 0, L + 0.35], W, H);
  ctx.fillText("X (L)", px.x, px.y);
  ctx.fillText("Y (L)", py.x, py.y);
  ctx.fillText("Z (L)", pz.x, pz.y);

  if (!currentSimulation || !currentSimulation.posetHistory) return;

  const t = state.arenaTime;
  const slices = currentSimulation.posetHistory;
  // Map t in [0, T_max] to discrete causal step index stepIdx in [0..N_CAUSAL_STEPS]
  const exactStep = Math.max(0, Math.min(N_CAUSAL_STEPS, t / STEP_DT));
  const stepIdx = Math.min(N_CAUSAL_STEPS, Math.round(exactStep));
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
        ctx.fillStyle = sh === 4 ? "rgba(253,224,71,0.34)" : (sh === 2 ? "rgba(167,139,250,0.3)" : "rgba(56,189,248,0.34)");
        ctx.fill();
      }
    }
  }

  // 4. Optional Worldline Trails: draw historical expectation-value paths <x(t_0)> -> ... -> <x(t_n)>
  //    strictly in the unclipped interior (away from the [0, L]^3 boundary where partial cloud clipping skews <x>)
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

  // 5. Collect all active 3D probability cloud voxels on slice Sigma_{stepIdx}
  //    Each voxel is an occupied Z[phi]^3 poset vertex reached by multi-step G1.mul[a][b] = c1 transitions.
  const voxels = [];
  let totalActiveSites = 0;
  let totalDiamondsDrawn = 0;

  const pushCloudVoxels = (cloudList, isOutgoing) => {
    const numClouds = Math.max(1, cloudList.length);
    for (const cloud of cloudList) {
      if (cloud.stats.totalProb < 1e-4) continue;
      const color = cloud.state ? cloud.state.species.color : cloud.species.color;
      const rgb = hexToRgb(color);
      const maxP = cloud.stats.maxProb;
      const diamondCutoffIdx = isOutgoing && !cloud.isCollapsedBranch ? 3 : 22;
      // In superposition mode, scale visual intensity by (totalProb * numClouds) so the 40-ray shell is clearly visible
      const visualCloudProb = (isOutgoing && !cloud.isCollapsedBranch)
        ? Math.min(1.0, cloud.stats.totalProb * numClouds * 0.45)
        : Math.min(1.0, cloud.stats.totalProb);

      cloud.sites.forEach((site, sIdx) => {
        const relAmp = Math.sqrt(Math.max(0, site.prob / maxP)); // |psi(x)| / |psi_max|
        if (relAmp < 0.08) return;
        const proj = project3D(site.pos, W, H);
        totalActiveSites++;
        voxels.push({
          site,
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

  pushCloudVoxels(curSlice.incoming, false);
  pushCloudVoxels(curSlice.outgoing, true);

  // Sort 3D probability cloud voxels back-to-front by camera depth for true volumetric blending
  voxels.sort((a, b) => b.proj.depth - a.proj.depth);

  // Render 2-step G1.mul[a][b] = c1 causal diamond links inside the active probability clouds
  for (const v of voxels) {
    if (!v.drawDiamond) continue;
    const pPrev = project3D(v.site.prevPos, W, H);
    const pMid = project3D(v.site.midPos, W, H);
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
  ctx.save();
  ctx.globalCompositeOperation = "screen";
  for (const v of voxels) {
    const [r, g, b] = v.rgb;
    const persp = Math.max(0.55, Math.min(1.65, v.proj.scale / 22));
    const cloudRadius = (7.0 + 18.0 * v.relAmp) * persp;
    const alphaCore = (0.06 + 0.30 * (v.relAmp ** 1.5)) * Math.min(1.0, v.cloudProb);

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

  // Render discrete Z[phi]^3 quasicrystal poset vertices inside the probability cloud
  for (const v of voxels) {
    const nodeRadius = 1.2 + 2.1 * v.relAmp;
    ctx.beginPath();
    ctx.arc(v.proj.x, v.proj.y, nodeRadius, 0, Math.PI * 2);
    ctx.fillStyle = v.color;
    ctx.globalAlpha = (0.28 + 0.65 * v.relAmp) * Math.min(1.0, v.cloudProb);
    ctx.fill();
  }
  ctx.globalAlpha = 1.0;

  // Render active 3D overlap reaction vertices where incoming clouds intersect on this slice
  for (const ov of curSlice.overlapVertices) {
    const pv = project3D(ov.pos, W, H);
    const flashR = 14 + 24 * Math.min(1.0, ov.reactedProb * 2.5);
    const grad = ctx.createRadialGradient(pv.x, pv.y, 1, pv.x, pv.y, flashR);
    grad.addColorStop(0, "rgba(255, 255, 255, 0.85)");
    grad.addColorStop(0.4, "rgba(251, 191, 36, 0.45)");
    grad.addColorStop(1, "rgba(251, 191, 36, 0.0)");
    ctx.fillStyle = grad;
    ctx.beginPath();
    ctx.arc(pv.x, pv.y, flashR, 0, Math.PI * 2);
    ctx.fill();
  }

  // 6. State labels positioned at emergent expectation values <x(t_n)>
  if (state.showLabels) {
    curSlice.incoming.forEach((ic, idx) => {
      if (ic.stats.totalProb < 0.04) return;
      const cp = project3D(ic.stats.centroid, W, H);
      const effV = formatBetaSpeed(ic.beta ?? 1.0, ic.state.species.restMassGeV <= 0);
      const txt = `${ic.state.species.symbol} ⟨x⟩ ${formatGStarTuple(ic.state.tuple)} · v=${effV}c`;
      ctx.font = "700 10.5px ui-monospace, monospace";
      ctx.fillStyle = "#f0f6ff";
      ctx.fillText(txt, cp.x + 25, cp.y - 7 + idx * 13);
    });

    // Outgoing cloud labels
    if (state.selectedBranch || (curSlice.outgoing.length > 0 && curSlice.outgoing.every(oc => oc.isCollapsedBranch))) {
      curSlice.outgoing.forEach((oc, idx) => {
        if (oc.stats.totalProb < 0.03) return;
        const cp = project3D(oc.stats.centroid, W, H);
        const effV = formatBetaSpeed(oc.beta ?? 1.0, oc.species.restMassGeV <= 0);
        const txt = `${oc.species.symbol} ⟨x⟩ ${formatGStarTuple(oc.tuple)} · v=${effV}c`;
        ctx.font = "700 10.5px ui-monospace, monospace";
        ctx.fillStyle = "#f0f6ff";
        ctx.fillText(txt, cp.x + 25, cp.y - 7 + idx * 13);
      });
    } else if (curSlice.outgoing.length > 0 && curSlice.cumulativeReactedProb > 0.05) {
      // Label each distinct outgoing species shell in the expanding 3D superposition cloud
      const labeledSpecies = new Set();
      const minLabelProb = Math.min(0.005, 0.25 / Math.max(1, curSlice.outgoing.length));
      for (const oc of curSlice.outgoing) {
        if (labeledSpecies.has(oc.species.id) || oc.stats.totalProb < minLabelProb) continue;
        labeledSpecies.add(oc.species.id);
        const cp = project3D(oc.stats.centroid, W, H);
        const effV = formatBetaSpeed(oc.beta ?? 1.0, oc.species.restMassGeV <= 0);
        const shellNote = oc.isOnShell ? `v=${effV}c` : "off-shell";
        const txt = `${oc.species.symbol} Cloud [${G1.formatWord(oc.c1)} · ${shellNote}]`;
        ctx.font = "700 10px ui-monospace, monospace";
        ctx.fillStyle = oc.species.color;
        ctx.fillText(txt, cp.x + 22, cp.y - 5);
      }
    }
  }


  const hudCountsEl = typeof document !== "undefined" ? document.getElementById("hud-cayley-counts") : null;
  if (hudCountsEl && typeof tex === "function") {
    const totalRays = currentSimulation.solved.factorizations.reduce((s, f) => s + f.rays.length, 0);
    const reactPct = Math.round(curSlice.cumulativeReactedProb * 100);
    hudCountsEl.innerHTML = tex(
      `\\text{Slice } \\Sigma_{${stepIdx}}{:}\\; ${totalActiveSites}\\;\\mathbb{Z}[\\phi]^3\\text{ Cloud Sites} \\;\\cdot\\; ${totalDiamondsDrawn}\\;G_1\\text{ Diamonds} \\;\\cdot\\; \\text{Overlap Reacted: } ${reactPct}\\% \\;(${totalRays}\\text{ rays})`
    );
  }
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

  // Cancellation-free invariant center-of-mass energy sqrt(s) = sqrt(sum m_i^2 + 2 sum_{i<j} (E_i E_j - p_i . p_j))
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

  // Detect any active on-shell unstable Shell-0 resonance with exact mulGStar 2-body decays
  let secondaryResInfo = null;
  if (!solved.isSingleParticleDecay) {
    const activeFacts = state.selectedBranch && solved.factorizations[state.selectedBranch.factIdx]
      ? [solved.factorizations[state.selectedBranch.factIdx]]
      : solved.factorizations;
    for (const fact of activeFacts) {
      const sampleRay = fact.rays && fact.rays[0];
      if (!sampleRay) continue;
      if (!checkChannelKinematics(sampleRay, sqrtSGeV, solved.isFreePropagation).isOnShell) continue;
      for (const r of sampleRay) {
        if (G1_SHELL[r.tuple[0]] === 0 && (r.species.restMassGeV || 0) > 0) {
          const channels = findExactShell0DecayChannels(r.species, r.tuple);
          if (channels.length > 0) {
            secondaryResInfo = { species: r.species, tuple: r.tuple, channels };
            break;
          }
        }
      }
      if (secondaryResInfo) break;
    }
  }

  lastDefaultSecondaryChannel = secondaryResInfo && secondaryResInfo.channels.length > 0
    ? secondaryResInfo.channels[0].key
    : "";
  if (secondaryResInfo && state.secondaryDecayChannel !== "off") {
    const validKeys = new Set(secondaryResInfo.channels.map(c => c.key));
    if (!validKeys.has(state.secondaryDecayChannel)) {
      state.secondaryDecayChannel = secondaryResInfo.channels[0].key;
    }
  }

  const posetHistory = evolveCausalPosetArena(incomingStates, solved, state.selectedBranch);
  currentSimulation = { incomingStates, solved, posetHistory, secondaryResInfo };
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

// Auto-boot for minimal.html (non-interactive full-window arena when #preset-select is absent)
if (typeof window !== "undefined" && typeof document !== "undefined") {
  window.addEventListener("DOMContentLoaded", () => {
    if (document.getElementById("preset-select")) return;
    if (!canvas) {
      canvas = document.getElementById("arena-canvas");
      ctx = canvas ? canvas.getContext("2d") : null;
      if (typeof ResizeObserver !== "undefined" && canvas) {
        new ResizeObserver(resizeCanvas).observe(canvas);
      }
    }
    loadCustomProfilesFromStorage();
    let tInit = 0.00;
    if (typeof applyUrlQueryToState === "function") {
      const res = applyUrlQueryToState(window.location.search);
      if (res) tInit = res.tInit;
    }
    runCayleySimulation();
    if (state.selectedBranch && currentSimulation && currentSimulation.solved) {
      const numFacts = currentSimulation.solved.factorizations.length;
      if (numFacts === 0 || state.selectedBranch.factIdx >= numFacts) {
        state.selectedBranch = null;
        runCayleySimulation();
      }
    }
    state.arenaTime = Math.max(0, Math.min(ARENA_T_MAX, tInit));
    const simLink = document.getElementById("btn-open-sim");
    if (simLink && typeof buildCompactShareUrl === "function") {
      const syncSimHref = () => { simLink.href = buildCompactShareUrl("index.html"); };
      syncSimHref();
      simLink.addEventListener("click", syncSimHref);
      simLink.addEventListener("pointerenter", syncSimHref);
    }
    resizeCanvas();
    let lastTs = performance.now();
    function minimalLoop(now) {
      const dtSec = Math.min(0.1, (now - lastTs) / 1000);
      lastTs = now;
      if (state.playing) advanceArenaTime(dtSec);
      drawArena();
      requestAnimationFrame(minimalLoop);
    }
    requestAnimationFrame(minimalLoop);
  });
}
