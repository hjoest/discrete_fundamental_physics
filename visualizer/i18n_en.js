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

// Bound once at startup by discrete_fundamental_physics.js (keeps import graph strictly acyclic)
let _G1 = null, _G2 = null, _G3 = null, _G4 = null;
function bindGStarGroups({ G1, G2, G3, G4 }) {
  _G1 = G1;
  _G2 = G2;
  _G3 = G3;
  _G4 = G4;
}

// Short-keyed English UI labels, LaTeX formatters, particle display metadata, and canvas theme.
const T = {
  ax: ["X (L)", "Y (L)", "Z (L)"],
  cloud: "Cloud",
  off: "off-shell",
  id1: (sym, w) => `1-Link Identity: ${sym} ${w}`,
  id1Tex: (sT, wT) => `\\text{1-Link Identity: } ${sT}\\;${wT}`,
  fus: (sym, w) => `1-Particle Fusion: ${sym} ${w}`,
  fusTex: (sT, wT) => `\\text{1-Particle Fusion: } ${sT}\\;${wT}`,
  s0: (rS, aS, bS, n) => `${rS} → ${aS} + ${bS} (${n} exact G₁ pairs)`,
  s0Tex: (rT, aT, bT) => `${rT} \\to ${aT} + ${bT}`,
  d2: (aS, bS, n) => `${aS} + ${bS} (${n} exact G₁ decay pairs)`,
  d2Tex: (aT, bT, n) => `${aT} + ${bT}\\;\\;(\\text{${n} exact } G_1 \\text{ decay pairs})`,
  d3: (aS, bS, cS, n) => `${aS} + ${bS} + ${cS} (${n} G₁ β-decay triples)`,
  d3Tex: (aT, bT, cT, n) => `${aT} + ${bT} + ${cT}\\;\\;(\\text{${n} } G_1 \\text{ }\\beta\\text{-decay triples})`,
  p2: (aS, bS, n) => `${aS} + ${bS} (${n} exact G₁ Cayley pairs)`,
  p2Tex: (aT, bT, n) => `${aT} + ${bT}\\;\\;(\\text{${n} exact } G_1 \\text{ Cayley pairs})`,
  p3: (aS, bS, cS, n) => `${aS} + ${bS} + ${cS} (${n} G₁ triples)`,
  p3Tex: (aT, bT, cT, n) => `${aT} + ${bT} + ${cT}\\;\\;(\\text{${n} } G_1 \\text{ triples})`,
  uncN: (w) => `Uncataloged G★ Word ${w}`,
  uncL: (w) => `Uncataloged G_* Word: ${w}`,
  uncSymTex: (wT) => `\\text{Uncataloged } ${wT}`,
  uncTex: (wT) => `\\text{Uncataloged } G_\\star \\text{ Word: } ${wT}`,
  hudTex: (step, sites, diam, pct, rays) =>
    `\\text{Slice } \\Sigma_{${step}}{:}\\; ${sites}\\;\\mathbb{Z}[\\phi]^3\\text{ Cloud Sites} \\;\\cdot\\; ${diam}\\;G_1\\text{ Diamonds} \\;\\cdot\\; \\text{Overlap Reacted: } ${pct}\\% \\;(${rays}\\text{ rays})`,
  stLbl: (sym, tuple, beta, isMassless) => `${sym} ⟨x⟩ ${formatGStarTuple(tuple)} · v=${formatBetaSpeed(beta, isMassless)}c`,
  clLbl: (sym, c1, isOnShell, beta, isMassless) => `${sym} ${T.cloud} [${formatWordOf(_G1, c1)} · ${isOnShell ? `v=${formatBetaSpeed(beta, isMassless)}c` : T.off}]`
};

// Canvas styling palette & typography (kept separate from mathematical model)
const TH = {
  dots: [
    { r: 1.0, c: "rgba(123, 152, 204, 0.14)" },
    { r: 1.2, c: "rgba(138, 168, 220, 0.24)" },
    { r: 1.45, c: "rgba(160, 192, 240, 0.36)" }
  ],
  edgeRgba: (a) => `rgba(148, 178, 224, ${a})`,
  axisFont: "600 11px ui-monospace, monospace",
  axisCol: "#7b90b5",
  shellCol: "rgba(123, 144, 181, 0.28)",
  shellFill: { 1: "rgba(56,189,248,0.34)", 2: "rgba(167,139,250,0.3)", 4: "rgba(253,224,71,0.34)" },
  lblFont: "700 10.5px ui-monospace, monospace",
  lblCol: "#f0f6ff",
  cloudFont: "700 10px ui-monospace, monospace",
  flash: ["rgba(255, 255, 255, 0.85)", "rgba(251, 191, 36, 0.45)", "rgba(251, 191, 36, 0.0)"],
  uncCol: "#f472b6",
  defCol: "#38bdf8"
};

function chargedLeptonMeta(baseId, plusId, sym, tex, name, antiName, genTag, baseCol) {
  return {
    [baseId]: [`Left-Handed ${name} (${sym}⁻_L, ${genTag})`, `${sym}⁻_L`, `${tex}^-_L`, baseCol],
    [plusId]: [`Right-Handed ${antiName} (${sym}⁺_R, ${genTag})`, `${sym}⁺_R`, `${tex}^+_R`, "#f472b6"],
    [`${baseId}_R`]: [`Right-Handed ${name} (${sym}⁻_R, ${genTag})`, `${sym}⁻_R`, `${tex}^-_R`, "#818cf8"],
    [`${plusId}_L`]: [`Left-Handed ${antiName} (${sym}⁺_L, ${genTag})`, `${sym}⁺_L`, `${tex}^+_L`, "#fb7185"],
    [`${baseId}_boosted`]: [`Boosted Left-Handed ${name} (${sym}⁻*_L, Shell 2)`, `${sym}⁻*_L`, `${tex}^{-*}_L`, "#a78bfa"],
    [`${plusId}_boosted`]: [`Boosted Right-Handed ${antiName} (${sym}⁺*_R, Shell 2)`, `${sym}⁺*_R`, `${tex}^{+*}_R`, "#f9a8d4"],
    [`${baseId}_R_boosted`]: [`Boosted Right-Handed ${name} (${sym}⁻*_R, Shell 2)`, `${sym}⁻*_R`, `${tex}^{-*}_R`, "#6366f1"],
    [`${plusId}_L_boosted`]: [`Boosted Left-Handed ${antiName} (${sym}⁺*_L, Shell 2)`, `${sym}⁺*_L`, `${tex}^{+*}_L`, "#fda4af"]
  };
}

function neutrinoMeta(baseId, sym, tex, name, baseCol, antiCol, boostCol, antiBoostCol) {
  return {
    [baseId]: [`Left-Handed ${name} Neutrino (ν_${sym}_L)`, `ν_${sym}_L`, `\\nu_{${tex},L}`, baseCol],
    [`anti_${baseId}`]: [`Right-Handed ${name} Antineutrino (ν̄_${sym}_R)`, `ν̄_${sym}_R`, `\\bar{\\nu}_{${tex},R}`, antiCol],
    [`${baseId}_R`]: [`Right-Handed ${name} Neutrino (ν_${sym}_R)`, `ν_${sym}_R`, `\\nu_{${tex},R}`, "#818cf8"],
    [`anti_${baseId}_L`]: [`Left-Handed ${name} Antineutrino (ν̄_${sym}_L)`, `ν̄_${sym}_L`, `\\bar{\\nu}_{${tex},L}`, "#c4b5fd"],
    [`${baseId}_boosted`]: [`Boosted Left-Handed ${name} Neutrino (ν_${sym}*_L, Shell 2)`, `ν_${sym}*_L`, `\\nu^*_{${tex},L}`, boostCol],
    [`anti_${baseId}_boosted`]: [`Boosted Right-Handed ${name} Antineutrino (ν̄_${sym}*_R, Shell 2)`, `ν̄_${sym}*_R`, `\\bar{\\nu}^*_{${tex},R}`, antiBoostCol],
    [`${baseId}_R_boosted`]: [`Boosted Right-Handed ${name} Neutrino (ν_${sym}*_R, Shell 2)`, `ν_${sym}*_R`, `\\nu^*_{${tex},R}`, "#6366f1"],
    [`anti_${baseId}_L_boosted`]: [`Boosted Left-Handed ${name} Antineutrino (ν̄_${sym}*_L, Shell 2)`, `ν̄_${sym}*_L`, `\\bar{\\nu}^*_{${tex},L}`, "#a5b4fc"]
  };
}

function quarkFlavorMeta(flav, symBar, name, antiName, genTag, qPos, qNeg) {
  const gTag = genTag ? `, ${genTag}` : "";
  const colors = [
    ["R", "Red", "#f87171", "#fb7185"],
    ["G", "Green", "#4ade80", "#86efac"],
    ["B", "Blue", "#60a5fa", "#93c5fd"]
  ];
  const modes = [
    ["", "", "L", "R", "", "", ""],
    ["_R", "_L", "R", "L", "Right-Handed ", "Left-Handed ", ""],
    ["_boosted", "_boosted", "L", "R", "Boosted ", "Boosted ", "*"],
    ["_R_boosted", "_L_boosted", "R", "L", "Boosted Right-Handed ", "Boosted Left-Handed ", "*"]
  ];
  const out = {};
  for (const [qSuf, aqSuf, qCh, aqCh, qPre, aqPre, star] of modes) {
    const shTag = star ? ", Shell 2" : "";
    for (const [c, cName, qCol, aqCol] of colors) {
      out[`quark_${flav}${c}${qSuf}`] = [
        `${qPre}${name} Quark ${flav}${star}_${c}${qCh} (Color ${cName}${gTag}${shTag}, Q = ${qPos})`,
        `${flav}${star}_${c}${qCh}`,
        `${flav}${star ? "^*" : ""}_{${c},${qCh}}`,
        qCol
      ];
      out[`antiquark_${flav}${c}${aqSuf}`] = [
        `${aqPre}${antiName} Quark ${symBar}${star}_${c}${aqCh} (Anti-${cName}${gTag}${shTag}, Q = ${qNeg})`,
        `${symBar}${star}_${c}${aqCh}`,
        `\\bar{${flav}}${star ? "^*" : ""}_{${c},${aqCh}}`,
        aqCol
      ];
    }
  }
  return out;
}

// Particle display metadata: [name, symbol, symbolTex, color]
// Exact words & 4-tuples in {1, r, t, F, P, u_f, v_f, q} are computed live from the Todd-Coxeter Cayley tables.
const SP_EN = {
  photon: ["Photon (γ)", "γ", "\\gamma", "#facc15"],
  gluon_10: ["Gluon g(1,0)", "g(1,0)", "g(1,0)", "#fb923c"],
  gluon_20: ["Gluon g(2,0)", "g(2,0)", "g(2,0)", "#fdba74"],
  gluon_01: ["Gluon g(0,1)", "g(0,1)", "g(0,1)", "#f97316"],
  gluon_02: ["Gluon g(0,2)", "g(0,2)", "g(0,2)", "#fb923c"],
  gluon_11: ["Gluon g(1,1)", "g(1,1)", "g(1,1)", "#ea580c"],
  gluon_22: ["Gluon g(2,2)", "g(2,2)", "g(2,2)", "#c2410c"],
  gluon_12: ["Gluon g(1,2)", "g(1,2)", "g(1,2)", "#f97316"],
  gluon_21: ["Gluon g(2,1)", "g(2,1)", "g(2,1)", "#ea580c"],
  w_plus: ["Weak Boson W⁺ (Q = +1, Y = 0)", "W⁺", "W^+", "#2dd4bf"],
  w_minus: ["Weak Boson W⁻ (Q = −1, Y = 0)", "W⁻", "W^-", "#a855f7"],
  z_boson: ["Weak Boson Z⁰ (Q = 0, Y = 0)", "Z⁰", "Z^0", "#e879f9"],
  ...chargedLeptonMeta("electron", "positron", "e", "e", "Electron", "Positron", "Gen 1", "#38bdf8"),
  ...chargedLeptonMeta("muon", "muon_plus", "μ", "\\mu", "Muon", "Antimuon", "Gen 2", "#60a5fa"),
  ...chargedLeptonMeta("tau", "tau_plus", "τ", "\\tau", "Tau Lepton", "Antitau Lepton", "Gen 3", "#3b82f6"),
  ...neutrinoMeta("nu_e", "e", "e", "Electron", "#67e8f9", "#a5f3fc", "#22d3ee", "#bae6fd"),
  ...neutrinoMeta("nu_mu", "μ", "\\mu", "Muon", "#22d3ee", "#a5f3fc", "#0ea5e9", "#7dd3fc"),
  ...neutrinoMeta("nu_tau", "τ", "\\tau", "Tau", "#06b6d4", "#cffafe", "#0284c7", "#67e8f9"),
  ...quarkFlavorMeta("u", "ū", "Up", "Antiup", "", "+2/3", "−2/3"),
  ...quarkFlavorMeta("d", "d̄", "Down", "Antidown", "", "−1/3", "+1/3"),
  ...quarkFlavorMeta("c", "c̄", "Charm", "Anticharm", "Gen 2", "+2/3", "−2/3"),
  ...quarkFlavorMeta("s", "s̄", "Strange", "Antistrange", "Gen 2", "−1/3", "+1/3"),
  ...quarkFlavorMeta("t", "t̄", "Top", "Antitop", "Gen 3", "+2/3", "−2/3"),
  ...quarkFlavorMeta("b", "b̄", "Bottom", "Antibottom", "Gen 3", "−1/3", "+1/3"),
  proton: ["Proton p (uud Baryon, Q = +1)", "p", "p", "#ef4444"],
  antiproton: ["Antiproton p̄ (ūūd̄, Q = −1)", "p̄", "\\bar{p}", "#fca5a5"],
  proton_boosted: ["Boosted Proton p* (Shell 2, Q = +1)", "p*", "p^*", "#f87171"],
  antiproton_boosted: ["Boosted Antiproton p̄* (Shell 2, Q = −1)", "p̄*", "\\bar{p}^*", "#fecaca"],
  neutron: ["Neutron n (udd Baryon, Q = 0)", "n", "n", "#94a3b8"],
  antineutron: ["Antineutron n̄ (ūd̄d̄, Q = 0)", "n̄", "\\bar{n}", "#cbd5e1"],
  neutron_boosted: ["Boosted Neutron n* (Shell 2, Q = 0)", "n*", "n^*", "#64748b"],
  antineutron_boosted: ["Boosted Antineutron n̄* (Shell 2, Q = 0)", "n̄*", "\\bar{n}^*", "#e2e8f0"],
  pion_plus: ["Charged Pion π⁺ (ud̄ Meson, Q = +1)", "π⁺", "\\pi^+", "#fb7185"],
  pion_minus: ["Charged Pion π⁻ (dū Meson, Q = −1)", "π⁻", "\\pi^-", "#38bdf8"],
  pion_0: ["Neutral Pion π⁰ (uū/dd̄ Meson, Q = 0)", "π⁰", "\\pi^0", "#e2e8f0"],
  kaon_plus: ["Charged Kaon K⁺ (us̄ Meson, Q = +1)", "K⁺", "K^+", "#34d399"],
  kaon_minus: ["Charged Kaon K⁻ (sū Meson, Q = −1)", "K⁻", "K^-", "#f472b6"],
  kaon_0: ["Neutral Kaon K⁰ (ds̄ Meson, Q = 0)", "K⁰", "K^0", "#2dd4bf"],
  antikaon_0: ["Neutral Antikaon K̄⁰ (sd̄ Meson, Q = 0)", "K̄⁰", "\\bar{K}^0", "#c084fc"],
  higgs_00: ["Light SM Higgs h⁰ (125.7 GeV)", "h⁰", "h^0", "#34d399"],
  higgs_01: ["Chiral Flavon-Higgs H_e(0,1)", "H_e", "H_e", "#10b981"],
  higgs_01_bar: ["Conjugate Flavon-Higgs H_e†", "H_e†", "H_e^\\dagger", "#059669"],
  heavy_higgs_A0: ["Heavy 2HDM Pseudoscalar Higgs A⁰ (2.46 TeV)", "A⁰", "A^0", "#059669"],
  heavy_higgs_H0: ["Heavy 2HDM Scalar Higgs H⁰ (2.46 TeV)", "H⁰", "H^0", "#14b8a6"],
  heavy_higgs_plus: ["Charged 2HDM Higgs H⁺ (2.46 TeV)", "H⁺", "H^+", "#2dd4bf"],
  heavy_higgs_minus: ["Charged 2HDM Higgs H⁻ (2.46 TeV)", "H⁻", "H^-", "#a855f7"],
  wimp_0: ["WIMP Dark Matter Φ⁰_DM (2.46 TeV)", "Φ⁰_DM", "\\Phi^0_{\\mathrm{DM}}", "#c084fc"],
  wimp_plus: ["WIMP Triplet Partner Φ⁺_DM", "Φ⁺_DM", "\\Phi^+_{\\mathrm{DM}}", "#f472b6"],
  wimp_minus: ["WIMP Triplet Partner Φ⁻_DM", "Φ⁻_DM", "\\Phi^-_{\\mathrm{DM}}", "#818cf8"],
  graviton: ["Graviton (G)", "G", "G", "#fde047"]
};

function toUnicodeSup(exp) {
  const supMap = { "-": "⁻", "0": "⁰", "1": "¹", "2": "²", "3": "³", "4": "⁴", "5": "⁵", "6": "⁶", "7": "⁷", "8": "⁸", "9": "⁹" };
  return String(exp).split("").map(ch => supMap[ch] || ch).join("");
}

function compressRunsOf(grp, w) {
  const runs = [];
  for (const g of w) {
    const base = g < grp.numGens ? grp.genSyms[g] : grp.genSyms[g - grp.numGens];
    const sgn = g < grp.numGens ? 1 : -1;
    if (runs.length > 0 && runs[runs.length - 1].base === base) {
      runs[runs.length - 1].exp += sgn;
    } else {
      runs.push({ base, exp: sgn });
    }
  }
  return runs.filter(r => r.exp !== 0);
}

function formatWordOf(grp, c) {
  const w = grp.words[c];
  if (!w || w.length === 0) return "1";
  const runs = compressRunsOf(grp, w);
  if (runs.length === 0) return "1";
  return runs.map(r => (r.exp === 1 ? r.base : `${r.base}${toUnicodeSup(r.exp)}`)).join("·");
}

function formatGStarTuple(g) {
  return `(${formatWordOf(_G1, g[0])}, ${formatWordOf(_G2, g[1])}, ${formatWordOf(_G3, g[2])}, ${formatWordOf(_G4, g[3])})`;
}

function fmtZ3(n) {
  const m = ((n % 3) + 3) % 3;
  return m === 0 ? "0" : (m === 1 ? "+1" : "−1");
}

function formatBetaSpeed(beta, isMassless) {
  if (isMassless) return "1.000";
  if (beta <= 0) return "0.000";
  if (beta < 0.99) return beta.toFixed(2);
  if (beta < 0.999) return beta.toFixed(3);
  if (beta < 0.9999) return beta.toFixed(4);
  if (beta < 0.99999) return beta.toFixed(5);
  return "0.99999";
}

function hexToRgb(hex) {
  const num = parseInt(String(hex || TH.defCol).replace("#", ""), 16);
  return [(num >> 16) & 255, (num >> 8) & 255, num & 255];
}

function inferActiveGensFromTuple(tuple) {
  const [c1, c2, c3, c4] = tuple;
  const gens = new Set();
  for (const sym of (_G1.words[c1] || [])) gens.add(sym % 2 === 0 ? "r" : "t");
  for (const sym of (_G2.words[c2] || [])) gens.add(sym % 2 === 0 ? "F" : "P");
  for (const sym of (_G3.words[c3] || [])) gens.add(sym % 2 === 0 ? "uf" : "vf");
  if ((_G4.words[c4] || []).length > 0) gens.add("q");
  return [...gens];
}

function enrichSpeciesDisplay(sp, spec) {
  const meta = SP_EN[spec.id] || null;
  const pureTuple = formatGStarTuple(sp.baseTuple);
  const pureTupleTex = formatGStarTupleLatex(sp.baseTuple);
  sp.name = spec.name || (meta ? meta[0] : spec.id);
  sp.symbol = spec.symbol || (meta ? meta[1] : spec.id);
  sp.symbolTex = spec.symbolTex || (meta ? meta[2] : spec.id);
  sp.tupleStr = spec.tupleStr || pureTuple;
  sp.word = spec.word || sp.tupleStr;
  sp.wordTex = spec.wordTex || pureTupleTex;
  sp.color = spec.color || (meta ? meta[3] : TH.defCol);
  sp.gens = spec.gens || inferActiveGensFromTuple(sp.baseTuple);
  return sp;
}

function escapeLatexText(str) {
  return String(str || "X").replace(/[\\{}#$%&_^~]/g, "");
}

function fmtThirdTex(n3) {
  if (n3 === 0) return "0";
  const sign = n3 > 0 ? "+" : "-";
  const abs = Math.abs(n3);
  return abs % 3 === 0 ? `${sign}${abs / 3}` : `${sign}\\tfrac{${abs}}{3}`;
}

function formatEnergyTex(eGeV) {
  if (eGeV < 0.001) return `${(eGeV * 1e6).toFixed(0)}\\;\\mathrm{keV}`;
  if (eGeV < 1.0) return `${(eGeV * 1e3).toFixed(1)}\\;\\mathrm{MeV}`;
  if (eGeV < 1000.0) return `${eGeV.toFixed(1)}\\;\\mathrm{GeV}`;
  return `${(eGeV / 1000.0).toFixed(2)}\\;\\mathrm{TeV}`;
}

function formatWordLatexOf(grp, c) {
  const w = grp.words[c];
  if (!w || w.length === 0) return "1";
  const runs = compressRunsOf(grp, w);
  if (runs.length === 0) return "1";
  return runs.map(r => (r.exp === 1 ? r.base : `${r.base}^{${r.exp}}`)).join("\\,");
}

function formatGStarTupleLatex(g) {
  return `\\bigl(${formatWordLatexOf(_G1, g[0])},\\;${formatWordLatexOf(_G2, g[1])},\\;${formatWordLatexOf(_G3, g[2])},\\;${formatWordLatexOf(_G4, g[3])}\\bigr)`;
}

export {
  T,
  TH,
  SP_EN,
  bindGStarGroups,
  toUnicodeSup,
  compressRunsOf,
  formatWordOf,
  formatGStarTuple,
  fmtZ3,
  formatBetaSpeed,
  hexToRgb,
  inferActiveGensFromTuple,
  enrichSpeciesDisplay,
  escapeLatexText,
  fmtThirdTex,
  formatEnergyTex,
  formatWordLatexOf,
  formatGStarTupleLatex
};
