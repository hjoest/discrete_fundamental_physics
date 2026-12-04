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

// Short-keyed English UI labels, LaTeX formatters, particle display metadata, and canvas theme.
const T = {
  ax: ["X (L)", "Y (L)", "Z (L)"],
  cloud: "Cloud",
  off: "off-shell",
  id1: (sym, w) => `1-Link Identity: ${sym} [${w}]`,
  id1Tex: (sT, wT) => `\\text{1-Link Identity: } ${sT}\\;[${wT}]`,
  fus: (sym, w) => `1-Particle Fusion: ${sym} [${w}]`,
  fusTex: (sT, wT) => `\\text{1-Particle Fusion: } ${sT}\\;[${wT}]`,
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
  clLbl: (sym, c1, isOnShell, beta, isMassless) => `${sym} ${T.cloud} [${formatWordOf(G1, c1)} · ${isOnShell ? `v=${formatBetaSpeed(beta, isMassless)}c` : T.off}]`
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

function quarkFlavorMeta(flav, symBar, name, antiName, genTag, qPos, qNeg, fW, fWT, fWi, fWTi, redC1 = ["t", "t", "t⁻¹", "t^{-1}"]) {
  const gTag = genTag ? `, ${genTag}` : "";
  const [c1R, c1RT, c1Ri, c1RTi] = redC1;
  return {
    [`quark_${flav}R`]: [`${name} Quark ${flav}_R (Color Red${gTag}, Q = ${qPos})`, `${flav}_R`, `${flav}_R`, `${c1R} P u_c ${fW} q`, `${c1RT}\\,P u_c\\,${fWT}\\,q`, `(${c1R}, P u_c, ${fW}, q)`, "#f87171"],
    [`quark_${flav}G`]: [`${name} Quark ${flav}_G (Color Green${gTag}, Q = ${qPos})`, `${flav}_G`, `${flav}_G`, `t⁻¹ P ${fW} q`, `t^{-1}\\,P\\,${fWT}\\,q`, `(t⁻¹, P, ${fW}, q)`, "#4ade80"],
    [`quark_${flav}B`]: [`${name} Quark ${flav}_B (Color Blue${gTag}, Q = ${qPos})`, `${flav}_B`, `${flav}_B`, `t P u_c² ${fW} q`, `t\\,P u_c^2\\,${fWT}\\,q`, `(t, P u_c², ${fW}, q)`, "#60a5fa"],
    [`antiquark_${flav}R`]: [`${antiName} Quark ${symBar}_R (Anti-Red${gTag}, Q = ${qNeg})`, `${symBar}_R`, `\\bar{${flav}}_R`, `${c1Ri} (P u_c)⁻¹ ${fWi} q⁻¹`, `${c1RTi}\\,(P u_c)^{-1}\\,${fWTi}\\,q^{-1}`, `(${c1Ri}, (P u_c)⁻¹, ${fWi}, q⁻¹)`, "#fb7185"],
    [`antiquark_${flav}G`]: [`${antiName} Quark ${symBar}_G (Anti-Green${gTag}, Q = ${qNeg})`, `${symBar}_G`, `\\bar{${flav}}_G`, `t P⁻¹ ${fWi} q⁻¹`, `t\\,P^{-1}\\,${fWTi}\\,q^{-1}`, `(t, P⁻¹, ${fWi}, q⁻¹)`, "#86efac"],
    [`antiquark_${flav}B`]: [`${antiName} Quark ${symBar}_B (Anti-Blue${gTag}, Q = ${qNeg})`, `${symBar}_B`, `\\bar{${flav}}_B`, `t⁻¹ (P u_c²)⁻¹ ${fWi} q⁻¹`, `t^{-1}\\,(P u_c^2)^{-1}\\,${fWTi}\\,q^{-1}`, `(t⁻¹, (P u_c²)⁻¹, ${fWi}, q⁻¹)`, "#93c5fd"]
  };
}

// Particle display metadata: [name, symbol, symbolTex, word, wordTex, tupleStr, color]
const SP_EN = {
  photon: ["Photon (γ)","γ","\\gamma","r F²","r\\,F^2","(r, F², 1, 1)","#facc15"],
  gluon_10: ["Gluon g(1,0) [u_c]","g(1,0)","g(1,0)","r u_c","r\\,u_c","(r, u_c, 1, 1)","#fb923c"],
  gluon_20: ["Gluon g(2,0) [u_c²]","g(2,0)","g(2,0)","r u_c²","r\\,u_c^2","(r, u_c², 1, 1)","#fdba74"],
  gluon_01: ["Gluon g(0,1) [v_c]","g(0,1)","g(0,1)","r v_c","r\\,v_c","(r, v_c, 1, 1)","#f97316"],
  gluon_02: ["Gluon g(0,2) [v_c²]","g(0,2)","g(0,2)","r v_c²","r\\,v_c^2","(r, v_c², 1, 1)","#fb923c"],
  gluon_11: ["Gluon g(1,1) [u_c v_c]","g(1,1)","g(1,1)","r u_c v_c","r\\,u_c v_c","(r, u_c v_c, 1, 1)","#ea580c"],
  gluon_22: ["Gluon g(2,2) [u_c² v_c²]","g(2,2)","g(2,2)","r u_c² v_c²","r\\,u_c^2 v_c^2","(r, u_c² v_c², 1, 1)","#c2410c"],
  gluon_12: ["Gluon g(1,2) [u_c v_c²]","g(1,2)","g(1,2)","r u_c v_c²","r\\,u_c v_c^2","(r, u_c v_c², 1, 1)","#f97316"],
  gluon_21: ["Gluon g(2,1) [u_c² v_c]","g(2,1)","g(2,1)","r u_c² v_c","r\\,u_c^2 v_c","(r, u_c² v_c, 1, 1)","#ea580c"],
  w_plus: ["Weak Boson W⁺ (Q = +1, Y = 0)","W⁺","W^+","r F₁","r\\,F_1","(r, F₁, 1, 1)","#2dd4bf"],
  w_minus: ["Weak Boson W⁻ (Q = −1, Y = 0)","W⁻","W^-","r F₁⁻¹","r\\,F_1^{-1}","(r, F₁⁻¹, 1, 1)","#a855f7"],
  z_boson: ["Weak Boson Z⁰ (Q = 0, Y = 0)","Z⁰","Z^0","r F₃","r\\,F_3","(r, F₃, 1, 1)","#e879f9"],
  electron: ["Electron (e⁻, Shell 1)","e⁻","e^-","t F₁⁻¹ u_f q","t\\,F_1^{-1}\\,u_f\\,q","(t, F₁⁻¹, u_f, q)","#38bdf8"],
  positron: ["Positron (e⁺)","e⁺","e^+","t⁻¹ F₁ u_f⁻¹ q⁻¹","t^{-1}\\,F_1\\,u_f^{-1}\\,q^{-1}","(t⁻¹, F₁, u_f⁻¹, q⁻¹)","#f472b6"],
  electron_boosted: ["Boosted Electron (e⁻, Shell 2)","e⁻_boost","e^-_{\\mathrm{boost}}","z₁ s F² F₁⁻¹ u_f q","z_1 s\\,F^2 F_1^{-1}\\,u_f\\,q","(z₁ s, F² F₁⁻¹, u_f, q)","#a78bfa"],
  muon: ["Muon (μ⁻, Gen 2)","μ⁻","\\mu^-","t F₁⁻¹ u_f v_f q","t\\,F_1^{-1}\\,u_f v_f\\,q","(t, F₁⁻¹, u_f v_f, q)","#60a5fa"],
  muon_plus: ["Antimuon (μ⁺, Gen 2)","μ⁺","\\mu^+","t⁻¹ F₁ (u_f v_f)⁻¹ q⁻¹","t^{-1}\\,F_1\\,(u_f v_f)^{-1}\\,q^{-1}","(t⁻¹, F₁, (u_f v_f)⁻¹, q⁻¹)","#f472b6"],
  muon_R: ["Right-Handed Muon (μ⁻_R)","μ⁻_R","\\mu^-_R","z₁ t P̄ v_f u_f q⁻¹","z_1 t\\,\\bar{P}\\,v_f u_f\\,q^{-1}","(z₁ t, P̄, v_f u_f, q⁻¹)","#818cf8"],
  tau: ["Tau Lepton (τ⁻, Gen 3)","τ⁻","\\tau^-","t F₁⁻¹ u_f v_f² q","t\\,F_1^{-1}\\,u_f v_f^2\\,q","(t, F₁⁻¹, u_f v_f², q)","#3b82f6"],
  tau_plus: ["Antitau Lepton (τ⁺, Gen 3)","τ⁺","\\tau^+","t⁻¹ F₁ (u_f v_f²)⁻¹ q⁻¹","t^{-1}\\,F_1\\,(u_f v_f^2)^{-1}\\,q^{-1}","(t⁻¹, F₁, (u_f v_f²)⁻¹, q⁻¹)","#f472b6"],
  nu_e: ["Electron Neutrino (ν_e)","ν_e","\\nu_e","t u_f q","t\\,u_f\\,q","(t, 1, u_f, q)","#67e8f9"],
  anti_nu_e: ["Electron Antineutrino (ν̄_e)","ν̄_e","\\bar{\\nu}_e","t⁻¹ u_f⁻¹ q⁻¹","t^{-1}\\,u_f^{-1}\\,q^{-1}","(t⁻¹, 1, u_f⁻¹, q⁻¹)","#a5f3fc"],
  nu_e_boosted: ["Boosted Neutrino (ν_e, Shell 2)","ν_e*","\\nu_{e,\\mathrm{boost}}","s u_f q","s\\,u_f\\,q","(s, 1, u_f, q)","#22d3ee"],
  nu_mu: ["Muon Neutrino (ν_μ)","ν_μ","\\nu_\\mu","t u_f v_f q","t\\,u_f v_f\\,q","(t, 1, u_f v_f, q)","#22d3ee"],
  anti_nu_mu: ["Muon Antineutrino (ν̄_μ)","ν̄_μ","\\bar{\\nu}_\\mu","t⁻¹ (u_f v_f)⁻¹ q⁻¹","t^{-1}\\,(u_f v_f)^{-1}\\,q^{-1}","(t⁻¹, 1, (u_f v_f)⁻¹, q⁻¹)","#a5f3fc"],
  nu_tau: ["Tau Neutrino (ν_τ)","ν_τ","\\nu_\\tau","t u_f v_f² q","t\\,u_f v_f^2\\,q","(t, 1, u_f v_f², q)","#06b6d4"],
  anti_nu_tau: ["Tau Antineutrino (ν̄_τ)","ν̄_τ","\\bar{\\nu}_\\tau","t⁻¹ (u_f v_f²)⁻¹ q⁻¹","t^{-1}\\,(u_f v_f^2)^{-1}\\,q^{-1}","(t⁻¹, 1, (u_f v_f²)⁻¹, q⁻¹)","#cffafe"],
  ...quarkFlavorMeta("u", "ū", "Up", "Antiup", "", "+2/3", "−2/3", "u_f", "u_f", "u_f⁻¹", "u_f^{-1}"),
  ...quarkFlavorMeta("d", "d̄", "Down", "Antidown", "", "−1/3", "+1/3", "u_f", "u_f", "u_f⁻¹", "u_f^{-1}", ["z₁ s", "z_1 s", "(z₁s)⁻¹", "(z_1 s)^{-1}"]),
  ...quarkFlavorMeta("c", "c̄", "Charm", "Anticharm", "Gen 2", "+2/3", "−2/3", "u_f v_f", "u_f v_f", "(u_f v_f)⁻¹", "(u_f v_f)^{-1}"),
  ...quarkFlavorMeta("s", "s̄", "Strange", "Antistrange", "Gen 2", "−1/3", "+1/3", "u_f v_f", "u_f v_f", "(u_f v_f)⁻¹", "(u_f v_f)^{-1}"),
  ...quarkFlavorMeta("t", "t̄", "Top", "Antitop", "Gen 3", "+2/3", "−2/3", "u_f v_f²", "u_f v_f^2", "(u_f v_f²)⁻¹", "(u_f v_f^2)^{-1}"),
  ...quarkFlavorMeta("b", "b̄", "Bottom", "Antibottom", "Gen 3", "−1/3", "+1/3", "u_f v_f²", "u_f v_f^2", "(u_f v_f²)⁻¹", "(u_f v_f^2)^{-1}"),
  proton: ["Proton p (uud Baryon, Q = +1)","p","p","z₁ s F₁ P³","z_1 s\\,F_1 P^3","(z₁s, F₁P³, 1, 1)","#ef4444"],
  antiproton: ["Antiproton p̄ (ūūd̄, Q = −1)","p̄","\\bar{p}","(z₁s)⁻¹ F₁⁻¹ P⁻³","(z_1 s)^{-1}\\,F_1^{-1} P^{-3}","((z₁s)⁻¹, F₁⁻¹P⁻³, 1, 1)","#fca5a5"],
  neutron: ["Neutron n (udd Baryon, Q = 0)","n","n","z₁ s P³","z_1 s\\,P^3","(z₁s, P³, 1, 1)","#94a3b8"],
  antineutron: ["Antineutron n̄ (ūd̄d̄, Q = 0)","n̄","\\bar{n}","(z₁s)⁻¹ P⁻³","(z_1 s)^{-1}\\,P^{-3}","((z₁s)⁻¹, P⁻³, 1, 1)","#cbd5e1"],
  pion_plus: ["Charged Pion π⁺ (ud̄ Meson, Q = +1)","π⁺","\\pi^+","z₁ s F₁","z_1 s\\,F_1","(z₁s, F₁, 1, 1)","#fb7185"],
  pion_minus: ["Charged Pion π⁻ (dū Meson, Q = −1)","π⁻","\\pi^-","(z₁s)⁻¹ F₁⁻¹","(z_1 s)^{-1}\\,F_1^{-1}","((z₁s)⁻¹, F₁⁻¹, 1, 1)","#38bdf8"],
  pion_0: ["Neutral Pion π⁰ (uū/dd̄ Meson, Q = 0)","π⁰","\\pi^0","z₁ s","z_1 s","(z₁s, 1, 1, 1)","#e2e8f0"],
  kaon_plus: ["Charged Kaon K⁺ (us̄ Meson, Q = +1)","K⁺","K^+","z₁ s F₁ u_f v_f⁻¹ u_f⁻¹","z_1 s\\,F_1\\,u_f v_f^{-1} u_f^{-1}","(z₁s, F₁, w_f⁻¹v_f⁻¹, 1)","#34d399"],
  kaon_minus: ["Charged Kaon K⁻ (sū Meson, Q = −1)","K⁻","K^-","(z₁s)⁻¹ F₁⁻¹ u_f v_f u_f⁻¹","(z_1 s)^{-1}\\,F_1^{-1}\\,u_f v_f u_f^{-1}","((z₁s)⁻¹, F₁⁻¹, w_f v_f, 1)","#f472b6"],
  kaon_0: ["Neutral Kaon K⁰ (ds̄ Meson, Q = 0)","K⁰","K^0","z₁ s u_f v_f⁻¹ u_f⁻¹","z_1 s\\,u_f v_f^{-1} u_f^{-1}","(z₁s, 1, w_f⁻¹v_f⁻¹, 1)","#2dd4bf"],
  antikaon_0: ["Neutral Antikaon K̄⁰ (sd̄ Meson, Q = 0)","K̄⁰","\\bar{K}^0","(z₁s)⁻¹ u_f v_f u_f⁻¹","(z_1 s)^{-1}\\,u_f v_f u_f^{-1}","((z₁s)⁻¹, 1, w_f v_f, 1)","#c084fc"],
  higgs_00: ["Light SM Higgs h⁰ (125.7 GeV)","h⁰","h^0","r²","r^2","(r², 1, 1, 1)","#34d399"],
  higgs_01: ["Chiral Flavon-Higgs H_e(0,1)","H_e(0,1)","H_e(0,1)","z₁ P̄ F₁ v_f q","z_1\\,\\bar{P} F_1\\,v_f\\,q","(z₁, P̄F₁, v_f, q)","#10b981"],
  heavy_higgs_A0: ["Heavy 2HDM Pseudoscalar Higgs A⁰ (2.46 TeV)","A⁰","A^0","z₁ u_f q","z_1\\,u_f\\,q","(z₁, 1, u_f, q)","#059669"],
  heavy_higgs_H0: ["Heavy 2HDM Scalar Higgs H⁰ (2.46 TeV)","H⁰","H^0","z₁ u_f⁻¹ q⁻¹","z_1\\,u_f^{-1}\\,q^{-1}","(z₁, 1, u_f⁻¹, q⁻¹)","#14b8a6"],
  heavy_higgs_plus: ["Charged 2HDM Higgs H⁺ (2.46 TeV)","H⁺","H^+","z₁ F₁ u_f q","z_1\\,F_1\\,u_f\\,q","(z₁, F₁, u_f, q)","#2dd4bf"],
  heavy_higgs_minus: ["Charged 2HDM Higgs H⁻ (2.46 TeV)","H⁻","H^-","z₁ F₁⁻¹ u_f⁻¹ q⁻¹","z_1\\,F_1^{-1}\\,u_f^{-1}\\,q^{-1}","(z₁, F₁⁻¹, u_f⁻¹, q⁻¹)","#a855f7"],
  wimp_0: ["WIMP Dark Matter Φ⁰_DM (2.46 TeV)","Φ⁰_DM","\\Phi^0_{\\mathrm{DM}}","z₁ F₃","z_1\\,F_3","(z₁, F₃, 1, 1)","#c084fc"],
  wimp_plus: ["WIMP Triplet Partner Φ⁺_DM","Φ⁺_DM","\\Phi^+_{\\mathrm{DM}}","t F₁","t\\,F_1","(t, F₁, 1, 1)","#f472b6"],
  wimp_minus: ["WIMP Triplet Partner Φ⁻_DM","Φ⁻_DM","\\Phi^-_{\\mathrm{DM}}","t⁻¹ F₁⁻¹","t^{-1}\\,F_1^{-1}","(t⁻¹, F₁⁻¹, 1, 1)","#818cf8"],
  graviton: ["Graviton (G)","G","G","r","r","(r, 1, 1, 1)","#fde047"]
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
  return `(${formatWordOf(G1, g[0])}, ${formatWordOf(G2, g[1])}, ${formatWordOf(G3, g[2])}, ${formatWordOf(G4, g[3])})`;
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
  for (const sym of (G1.words[c1] || [])) gens.add(sym % 2 === 0 ? "r" : "t");
  for (const sym of (G2.words[c2] || [])) gens.add(sym % 2 === 0 ? "F" : "P");
  for (const sym of (G3.words[c3] || [])) gens.add(sym % 2 === 0 ? "uf" : "vf");
  if ((G4.words[c4] || []).length > 0) gens.add("q");
  return [...gens];
}

function enrichSpeciesDisplay(sp, spec) {
  const meta = SP_EN[spec.id] || null;
  const word = spec.word || (meta ? meta[3] : formatGStarTuple(sp.baseTuple));
  sp.name = spec.name || (meta ? meta[0] : spec.id);
  sp.symbol = spec.symbol || (meta ? meta[1] : spec.id);
  sp.symbolTex = spec.symbolTex || (meta ? meta[2] : spec.id);
  sp.word = word;
  sp.wordTex = spec.wordTex || (meta ? meta[4] : word);
  sp.tupleStr = spec.tupleStr || (meta ? meta[5] : formatGStarTuple(sp.baseTuple));
  sp.color = spec.color || (meta ? meta[6] : TH.defCol);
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
  return `\\bigl(${formatWordLatexOf(G1, g[0])},\\;${formatWordLatexOf(G2, g[1])},\\;${formatWordLatexOf(G3, g[2])},\\;${formatWordLatexOf(G4, g[3])}\\bigr)`;
}
