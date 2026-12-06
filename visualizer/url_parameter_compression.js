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
  ALL_SPECIES_LIST,
  ARENA_L,
  ARENA_T_MAX,
  G1,
  G2,
  G3,
  G4,
  PARTICLE_DICTIONARY,
  TIME_HORIZON_FACTOR,
  advanceArenaTime,
  canvas,
  currentSimulation,
  customProfiles,
  customSpeciesMap,
  drawArena,
  getSpeciesById,
  initArenaCanvas,
  lastDefaultSecondaryChannel,
  makeParticleSpecies,
  resizeCanvas,
  runCayleySimulation,
  setArenaBounds,
  setCustomProfiles,
  state
} from "./discrete_fundamental_physics.js";
import {
  escapeLatexText,
  formatGStarTuple,
  formatGStarTupleLatex,
  inferActiveGensFromTuple
} from "./i18n_en.js";
import { PRESETS, PRESET_KEYS } from "./presets.js";

const CUSTOM_PROFILES_STORAGE_KEY = "gstar_custom_profiles_v1";
let isApplyingUrlState = false;
function setIsApplyingUrlState(val) {
  isApplyingUrlState = Boolean(val);
}
const SPECIES_ID_TO_IDX = new Map(ALL_SPECIES_LIST.map((sp, idx) => [sp.id, idx]));

function buildCustomSpecies(prof) {
  const c1 = ((Number(prof.c1) || 0) % G1.order + G1.order) % G1.order;
  const c2 = ((Number(prof.c2) || 0) % G2.order + G2.order) % G2.order;
  const c3 = ((Number(prof.c3) || 0) % G3.order + G3.order) % G3.order;
  const c4 = ((Number(prof.c4) || 0) % G4.order + G4.order) % G4.order;
  const tuple = [c1, c2, c3, c4];
  const rawOrbit = G1.conjClass(c1);
  const orbitG1 = [c1, ...rawOrbit.filter(x => x !== c1)];
  const word = formatGStarTuple(tuple);
  const wordTex = formatGStarTupleLatex(tuple);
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
      setCustomProfiles(parsed.filter(p => p && typeof p.id === "string" && p.id.startsWith("custom_")));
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

// ============================================================================
// COMPACT BIT-PACKED BASE64URL (?z=...) & VERBOSE URL PARAMETER CODEC
// ============================================================================
function bytesToBase64Url(bytes) {
  let bin = "";
  for (let i = 0; i < bytes.length; i++) bin += String.fromCharCode(bytes[i]);
  return btoa(bin).replace(/\+/g, "-").replace(/\//g, "_").replace(/=+$/, "");
}

function base64UrlToBytes(str) {
  const clean = String(str || "").replace(/-/g, "+").replace(/_/g, "/");
  const padded = clean + "=".repeat((4 - (clean.length % 4)) % 4);
  try {
    const bin = atob(padded);
    const out = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
    return out;
  } catch {
    return new Uint8Array(0);
  }
}

function encodeStateToCompactToken(opts = {}) {
  const te = new TextEncoder();
  const presetIdx = state.activePreset && PRESETS[state.activePreset]
    ? (PRESET_KEYS.indexOf(state.activePreset) + 1)
    : 0;
  const basePreset = presetIdx > 0 ? PRESETS[PRESET_KEYS[presetIdx - 1]] : null;

  let mask = 0;
  const payload = [];

  // Bit 0: particleCount differs from preset
  const defCount = basePreset ? basePreset.count : 2;
  if (state.particleCount !== defCount) {
    mask |= (1 << 0);
    payload.push(state.particleCount & 0xFF);
  }

  // Bits 1..3: slots 0..2 differ from preset (supports inline Custom G_* profiles via 0xFF sentinel!)
  for (let i = 0; i < 3; i++) {
    const sl = state.slots[i];
    const defSl = basePreset ? basePreset.slots[i] : { species: i === 0 ? "electron" : (i === 1 ? "positron" : "photon"), orbitIdx: 0, energySlider: 34 };
    const defE = defSl.energySlider !== undefined ? defSl.energySlider : 34;
    const defO = defSl.orbitIdx || 0;
    if (sl.species !== defSl.species || sl.orbitIdx !== defO || sl.energySlider !== defE) {
      mask |= (1 << (1 + i));
      const spIdx = SPECIES_ID_TO_IDX.get(sl.species);
      if (spIdx !== undefined && spIdx < 255) {
        payload.push(spIdx, sl.orbitIdx & 0xFF, Math.round(sl.energySlider) & 0xFF);
      } else {
        // Inline Custom G_* particle profile so shared links work across browsers!
        const csp = getSpeciesById(sl.species);
        const prof = customProfiles.find(p => p.id === sl.species) || null;
        const c1 = csp ? csp.c1 : 0;
        const c2 = csp ? csp.c2 : 0;
        const c3 = csp ? csp.c3 : 0;
        const c4 = csp ? csp.c4 : 0;
        const q6 = (v) => Math.max(-127, Math.min(127, Math.round((Number(v) || 0) * 6))) & 0xFF;
        const usePos = Boolean(csp && Array.isArray(csp.customPos));
        const hex = (csp && csp.color ? csp.color : "#38bdf8").replace("#", "");
        const rgb = parseInt(hex, 16) || 0x38bdf8;
        const symBytes = te.encode((prof ? prof.symbol : (csp ? csp.symbol : "X")).slice(0, 12));
        const nameBytes = te.encode((prof ? prof.name : (csp ? csp.name.replace(/\s*\[Custom\]$/, "") : "Custom")).slice(0, 40));
        payload.push(
          0xFF, sl.orbitIdx & 0xFF, Math.round(sl.energySlider) & 0xFF,
          c1 & 0xFF, (c2 >> 8) & 0xFF, c2 & 0xFF, c3 & 0xFF, c4 & 0xFF,
          q6(csp?.t3L), q6(csp?.yCharge), q6(csp?.baryon), q6(csp?.lepton),
          usePos ? 1 : 0
        );
        if (usePos) {
          payload.push(
            Math.max(0, Math.min(255, Math.round(csp.customPos[0] * 10))),
            Math.max(0, Math.min(255, Math.round(csp.customPos[1] * 10))),
            Math.max(0, Math.min(255, Math.round(csp.customPos[2] * 10)))
          );
        }
        payload.push((rgb >> 16) & 0xFF, (rgb >> 8) & 0xFF, rgb & 0xFF);
        payload.push(symBytes.length, ...symBytes);
        payload.push(nameBytes.length, ...nameBytes);
      }
    }
  }

  // Bit 4: selectedBranch (1 byte when factIdx < 15 && rayIdx < 15, else 0xFF + 2 bytes)
  if (state.selectedBranch) {
    mask |= (1 << 4);
    const f = Math.max(0, state.selectedBranch.factIdx | 0);
    const r = Math.max(0, state.selectedBranch.rayIdx | 0);
    if (f < 15 && r < 15) {
      payload.push((f << 4) | r);
    } else {
      payload.push(0xFF, f & 0xFF, r & 0xFF);
    }
  }

  // Bit 5: arena geometry differs from L=10, tmaxRatio=3
  if (Math.round(ARENA_L) !== 10 || Math.round(TIME_HORIZON_FACTOR * 2) !== 6) {
    mask |= (1 << 5);
    payload.push(Math.round(ARENA_L) & 0xFF, Math.round(TIME_HORIZON_FACTOR * 2) & 0xFF);
  }

  // Bit 6: posetDecayTime differs from 5.0
  if (Math.round(state.posetDecayTime * 2) !== 10) {
    mask |= (1 << 6);
    payload.push(Math.max(1, Math.min(255, Math.round(state.posetDecayTime * 2))));
  }

  // Bit 7: secondaryDecayChannel differs from default ("", or active default channel #0)
  if (state.secondaryDecayChannel && state.secondaryDecayChannel !== lastDefaultSecondaryChannel) {
    mask |= (1 << 7);
    if (state.secondaryDecayChannel === "off") {
      payload.push(0);
    } else {
      const chBytes = te.encode(state.secondaryDecayChannel.slice(0, 64));
      payload.push(chBytes.length, ...chBytes);
    }
  }

  // Bit 8: arenaTime != 0 (0.05 resolution in uint16)
  const tEnc = Math.max(0, Math.min(65535, Math.round(state.arenaTime * 20)));
  if (tEnc !== 0) {
    mask |= (1 << 8);
    payload.push((tEnc >> 8) & 0xFF, tEnc & 0xFF);
  }

  // Bit 9: speed != 1.0
  if (state.speed !== 1.0) {
    mask |= (1 << 9);
    payload.push(state.speed <= 0.6 ? 0 : 2);
  }

  // Bit 10: 13-bit boolean flags [tChannel|wavepacketMode|continuumMode|interp|binning|sqrtLift|glow|help|labels|shells|trails|diamonds|play], default = 0x01D1
  const flags =
    (state.playing ? 1 : 0) |
    (state.showDiamonds ? 2 : 0) |
    (state.showTrails ? 4 : 0) |
    (state.showShells ? 8 : 0) |
    (state.showLabels ? 16 : 0) |
    (!opts.stripHelp && state.helpOpen ? 32 : 0) |
    (state.renderGlow !== false ? 64 : 0) |
    (state.renderSqrtLift !== false ? 128 : 0) |
    (state.voxelBinning !== false ? 256 : 0) |
    (state.interpolateClouds ? 512 : 0) |
    (state.simMode === "continuum" ? 1024 : 0) |
    (state.simMode === "wavepacket" ? 2048 : 0) |
    (state.enableTChannelExchange ? 4096 : 0);
  if (flags !== 0x01D1) {
    mask |= (1 << 10);
    payload.push((flags >> 8) & 0xFF, flags & 0xFF);
  }

  // Bit 11: camera yaw/pitch differ from (-0.64, 0.40) -> two signed 12-bit ints (*100) in 3 bytes
  const yInt = Math.max(-2048, Math.min(2047, Math.round(state.yaw * 100)));
  const pInt = Math.max(-2048, Math.min(2047, Math.round(state.pitch * 100)));
  if (yInt !== -64 || pInt !== 40) {
    mask |= (1 << 11);
    const y12 = yInt & 0xFFF;
    const p12 = pInt & 0xFFF;
    payload.push((y12 >> 4) & 0xFF, ((y12 & 0xF) << 4) | ((p12 >> 8) & 0xF), p12 & 0xFF);
  }

  // Bit 12: camera zoom differs from 1.06 -> 1 byte (round(zoom*100) - 45)
  const zInt = Math.round(state.zoom * 100);
  if (zInt !== 106) {
    mask |= (1 << 12);
    payload.push(Math.max(0, Math.min(255, zInt - 45)));
  }

  const header = [((1 << 5) | (presetIdx & 0x1F)) & 0xFF, (mask >> 8) & 0xFF, mask & 0xFF];
  return bytesToBase64Url(header.concat(payload));
}

function decodeCompactTokenToState(token) {
  const bytes = base64UrlToBytes(token);
  if (bytes.length < 3) return null;
  const ver = (bytes[0] >> 5) & 0x07;
  if (ver !== 1) return null;
  const presetIdx = bytes[0] & 0x1F;
  const mask = (bytes[1] << 8) | bytes[2];
  let off = 3;
  const td = new TextDecoder();
  const readByte = () => (off < bytes.length ? bytes[off++] : 0);
  const readSigned8 = () => { const b = readByte(); return b >= 128 ? b - 256 : b; };

  // Reset to clean defaults before applying token
  const presetKey = (presetIdx >= 1 && presetIdx <= PRESET_KEYS.length) ? PRESET_KEYS[presetIdx - 1] : "annihilation";
  const basePreset = PRESETS[presetKey];
  state.activePreset = presetKey;
  state.particleCount = basePreset.count;
  state.selectedBranch = null;
  state.posetDecayTime = 5.0;
  state.secondaryDecayChannel = "";
  state.playing = true;
  state.speed = 1.0;
  state.showDiamonds = false;
  state.showTrails = false;
  state.showShells = false;
  state.showLabels = true;
  state.renderGlow = true;
  state.renderSqrtLift = true;
  state.voxelBinning = true;
  state.interpolateClouds = false;
  state.enableTChannelExchange = false;
  state.simMode = "cayley";
  state.helpOpen = false;
  state.yaw = -0.64;
  state.pitch = 0.40;
  state.zoom = 1.06;
  setArenaBounds(10.0, 3.0);
  for (let i = 0; i < 3; i++) {
    state.slots[i].species = basePreset.slots[i].species;
    state.slots[i].orbitIdx = basePreset.slots[i].orbitIdx;
    state.slots[i].energySlider = basePreset.slots[i].energySlider !== undefined ? basePreset.slots[i].energySlider : 34;
  }

  if (mask & (1 << 0)) {
    const c = readByte();
    if (c >= 1 && c <= 3) state.particleCount = c;
  }

  for (let i = 0; i < 3; i++) {
    if (!(mask & (1 << (1 + i)))) continue;
    const spIdx = readByte();
    const oIdx = readByte();
    const eVal = readByte();
    if (spIdx === 0xFF) {
      const c1 = readByte() % G1.order;
      const c2 = ((readByte() << 8) | readByte()) % G2.order;
      const c3 = readByte() % G3.order;
      const c4 = readByte() % G4.order;
      const t3L = readSigned8() / 6;
      const yCharge = readSigned8() / 6;
      const baryon = readSigned8() / 6;
      const lepton = readSigned8() / 6;
      const usePos = readByte() === 1;
      let posX = 5.0, posY = 5.0, posZ = 5.0;
      if (usePos) {
        posX = readByte() / 10;
        posY = readByte() / 10;
        posZ = readByte() / 10;
      }
      const r = readByte(), g = readByte(), b = readByte();
      const color = "#" + ((1 << 24) | (r << 16) | (g << 8) | b).toString(16).slice(1);
      const symLen = readByte();
      const symbol = td.decode(bytes.slice(off, off + symLen)) || "X";
      off += symLen;
      const nameLen = readByte();
      const name = td.decode(bytes.slice(off, off + nameLen)) || "Custom";
      off += nameLen;
      const profId = `custom_url_${c1}_${c2}_${c3}_${c4}_${i}`;
      const prof = { id: profId, name, symbol, color, c1, c2, c3, c4, t3L, yCharge, baryon, lepton, useCustomPos: usePos, posX, posY, posZ };
      const existingIdx = customProfiles.findIndex(p => p.id === profId);
      if (existingIdx >= 0) customProfiles[existingIdx] = prof;
      else customProfiles.push(prof);
      rebuildCustomSpeciesMap();
      if (typeof refreshAllSpeciesDropdowns === "function") refreshAllSpeciesDropdowns();
      state.slots[i].species = profId;
    } else if (spIdx < ALL_SPECIES_LIST.length) {
      state.slots[i].species = ALL_SPECIES_LIST[spIdx].id;
    }
    const sp = getSpeciesById(state.slots[i].species) || PARTICLE_DICTIONARY.electron;
    state.slots[i].orbitIdx = oIdx < sp.orbitG1.length ? oIdx : 0;
    state.slots[i].energySlider = Math.max(0, Math.min(100, eVal));
  }

  if (mask & (1 << 4)) {
    const b0 = readByte();
    if (b0 === 0xFF) {
      const f = readByte();
      const r = readByte();
      state.selectedBranch = { factIdx: f, rayIdx: r };
    } else {
      state.selectedBranch = { factIdx: (b0 >> 4) & 0xF, rayIdx: b0 & 0xF };
    }
  }

  if (mask & (1 << 5)) {
    const nextL = readByte();
    const nextRatio = readByte() / 2;
    setArenaBounds(nextL, nextRatio);
  } else {
    setArenaBounds(ARENA_L, TIME_HORIZON_FACTOR);
  }

  if (mask & (1 << 6)) {
    state.posetDecayTime = Math.max(0.5, Math.min(ARENA_T_MAX * 0.85, readByte() / 2));
  }

  if (mask & (1 << 7)) {
    const len = readByte();
    if (len === 0) {
      state.secondaryDecayChannel = "off";
    } else {
      state.secondaryDecayChannel = td.decode(bytes.slice(off, off + len));
      off += len;
    }
  }

  let tInit = 0.00;
  if (mask & (1 << 8)) {
    const tEnc = (readByte() << 8) | readByte();
    tInit = tEnc / 20;
  }

  if (mask & (1 << 9)) {
    const spCode = readByte();
    state.speed = spCode === 0 ? 0.5 : (spCode === 2 ? 2.0 : 1.0);
  }

  if (mask & (1 << 10)) {
    const flags = (readByte() << 8) | readByte();
    state.playing = Boolean(flags & 1);
    state.showDiamonds = Boolean(flags & 2);
    state.showTrails = Boolean(flags & 4);
    state.showShells = Boolean(flags & 8);
    state.showLabels = Boolean(flags & 16);
    state.helpOpen = Boolean(flags & 32);
    state.renderGlow = Boolean(flags & 64);
    state.renderSqrtLift = Boolean(flags & 128);
    state.voxelBinning = Boolean(flags & 256);
    state.interpolateClouds = Boolean(flags & 512);
    state.simMode = (flags & 2048) ? "wavepacket" : ((flags & 1024) ? "continuum" : "cayley");
    state.enableTChannelExchange = Boolean(flags & 4096);
  }

  if (mask & (1 << 11)) {
    const b0 = readByte(), b1 = readByte(), b2 = readByte();
    let y12 = (b0 << 4) | ((b1 >> 4) & 0xF);
    let p12 = ((b1 & 0xF) << 8) | b2;
    if (y12 >= 2048) y12 -= 4096;
    if (p12 >= 2048) p12 -= 4096;
    state.yaw = y12 / 100;
    state.pitch = Math.max(-Math.PI * 0.48, Math.min(Math.PI * 0.48, p12 / 100));
  }

  if (mask & (1 << 12)) {
    state.zoom = Math.max(0.45, Math.min(2.8, (readByte() + 45) / 100));
  }

  return { tInit };
}

function buildCompactShareUrl(targetFile = null) {
  const isMinimal = targetFile === "minimal.html";
  const token = encodeStateToCompactToken({ stripHelp: isMinimal });
  if (typeof window === "undefined" || !window.location) {
    return targetFile ? `${targetFile}?z=${token}` : `?z=${token}`;
  }
  if (targetFile) {
    const resolved = new URL(targetFile, window.location.href);
    resolved.search = `?z=${token}`;
    resolved.hash = "";
    return resolved.href;
  }
  const base = window.location.href.split("?")[0].split("#")[0];
  return `${base}?z=${token}${window.location.hash || ""}`;
}

function syncStateToUrl() {
  if (isApplyingUrlState || typeof window === "undefined" || !window.history || !window.history.replaceState) {
    return;
  }
  const params = new URLSearchParams();
  if (state.activePreset) params.set("preset", state.activePreset);
  params.set("count", String(state.particleCount));
  for (let i = 0; i < 3; i++) {
    const sl = state.slots[i];
    params.set(`s${i + 1}`, sl.species);
    params.set(`o${i + 1}`, String(sl.orbitIdx));
    params.set(`e${i + 1}`, String(sl.energySlider));
  }
  if (state.selectedBranch) {
    params.set("branch", String(state.selectedBranch.factIdx));
    params.set("ray", String(state.selectedBranch.rayIdx));
  } else {
    params.set("branch", "all");
  }
  params.set("L", String(ARENA_L));
  params.set("tmaxRatio", String(TIME_HORIZON_FACTOR));
  params.set("tDecay", String(state.posetDecayTime));
  if (state.secondaryDecayChannel) params.set("secDec", state.secondaryDecayChannel);
  params.set("t", state.arenaTime.toFixed(2));
  params.set("play", state.playing ? "1" : "0");
  params.set("speed", String(state.speed));
  params.set("diamonds", state.showDiamonds ? "1" : "0");
  params.set("trails", state.showTrails ? "1" : "0");
  params.set("shells", state.showShells ? "1" : "0");
  params.set("labels", state.showLabels ? "1" : "0");
  params.set("glow", state.renderGlow !== false ? "1" : "0");
  params.set("sqrtLift", state.renderSqrtLift !== false ? "1" : "0");
  params.set("binning", state.voxelBinning !== false ? "1" : "0");
  params.set("interp", state.interpolateClouds ? "1" : "0");
  params.set("tchan", state.enableTChannelExchange ? "1" : "0");
  params.set("mode", (state.simMode === "continuum" || state.simMode === "wavepacket") ? state.simMode : "cayley");
  if (state.simMode === "wavepacket") params.set("wpSigma", String((state.wpSigma ?? 1.6).toFixed(1)));
  params.set("help", state.helpOpen ? "1" : "0");
  params.set("yaw", state.yaw.toFixed(2));
  params.set("pitch", state.pitch.toFixed(2));
  params.set("zoom", state.zoom.toFixed(2));
  const newUrl = `${window.location.pathname}?${params.toString()}${window.location.hash || ""}`;
  window.history.replaceState(null, "", newUrl);
}

function parseVerboseUrlParamsToState(params) {
  const presetParam = params.get("preset");
  if (presetParam && PRESETS[presetParam]) {
    state.activePreset = presetParam;
    const preset = PRESETS[presetParam];
    state.particleCount = preset.count;
    state.selectedBranch = preset.defaultBranch ? { ...preset.defaultBranch } : null;
    state.secondaryDecayChannel = preset.defaultSecondaryDecay || "";
    for (let i = 0; i < 3; i++) {
      state.slots[i].species = preset.slots[i].species;
      state.slots[i].orbitIdx = preset.slots[i].orbitIdx;
      state.slots[i].energySlider = preset.slots[i].energySlider !== undefined ? preset.slots[i].energySlider : 34;
    }
  }

  if (params.has("count")) {
    const c = parseInt(params.get("count"), 10);
    if (c >= 1 && c <= 3) state.particleCount = c;
  }
  for (let i = 0; i < 3; i++) {
    const spKey = params.get(`s${i + 1}`);
    if (spKey && getSpeciesById(spKey)) {
      state.slots[i].species = spKey;
    }
    const sp = getSpeciesById(state.slots[i].species) || PARTICLE_DICTIONARY.electron;
    if (params.has(`o${i + 1}`)) {
      const oIdx = parseInt(params.get(`o${i + 1}`), 10);
      if (!Number.isNaN(oIdx) && oIdx >= 0 && oIdx < sp.orbitG1.length) {
        state.slots[i].orbitIdx = oIdx;
      }
    } else if (state.slots[i].orbitIdx >= sp.orbitG1.length) {
      state.slots[i].orbitIdx = 0;
    }
    if (params.has(`e${i + 1}`)) {
      const eVal = parseFloat(params.get(`e${i + 1}`));
      if (!Number.isNaN(eVal)) {
        state.slots[i].energySlider = Math.max(0, Math.min(100, eVal));
      }
    }
  }

  let nextL = ARENA_L;
  let nextRatio = TIME_HORIZON_FACTOR;
  if (params.has("L")) {
    const lVal = parseFloat(params.get("L"));
    if (!Number.isNaN(lVal)) nextL = lVal;
  }
  if (params.has("tmaxRatio")) {
    const rVal = parseFloat(params.get("tmaxRatio"));
    if (!Number.isNaN(rVal)) nextRatio = rVal;
  }
  setArenaBounds(nextL, nextRatio);

  if (params.has("tDecay")) {
    const tdVal = parseFloat(params.get("tDecay"));
    if (!Number.isNaN(tdVal)) state.posetDecayTime = Math.max(0.5, Math.min(ARENA_T_MAX * 0.85, tdVal));
  }
  if (params.has("secDec")) {
    state.secondaryDecayChannel = params.get("secDec") || "";
  }

  if (params.has("branch")) {
    const bStr = params.get("branch");
    if (bStr === "all" || bStr === "") {
      state.selectedBranch = null;
    } else {
      const fIdx = parseInt(bStr, 10);
      const rIdx = params.has("ray") ? (parseInt(params.get("ray"), 10) || 0) : 0;
      if (!Number.isNaN(fIdx) && fIdx >= 0) {
        state.selectedBranch = { factIdx: fIdx, rayIdx: Math.max(0, rIdx) };
      }
    }
  }

  if (params.has("speed")) {
    const spVal = parseFloat(params.get("speed"));
    if ([0.5, 1, 2].includes(spVal)) state.speed = spVal;
  }
  if (params.has("play")) {
    state.playing = params.get("play") !== "0" && params.get("play") !== "false";
  }

  const parseBool = (val, fallback) => (val === null ? fallback : (val !== "0" && val !== "false"));
  state.showDiamonds = parseBool(params.get("diamonds"), state.showDiamonds);
  state.showTrails = parseBool(params.get("trails"), state.showTrails);
  state.showShells = parseBool(params.get("shells"), state.showShells);
  state.showLabels = parseBool(params.get("labels"), state.showLabels);
  state.renderGlow = parseBool(params.get("glow"), state.renderGlow);
  state.renderSqrtLift = parseBool(params.get("sqrtLift"), state.renderSqrtLift);
  state.voxelBinning = parseBool(params.get("binning"), state.voxelBinning);
  state.interpolateClouds = parseBool(params.get("interp"), state.interpolateClouds);
  state.enableTChannelExchange = parseBool(params.get("tchan"), state.enableTChannelExchange);
  if (params.has("mode")) {
    const m = (params.get("mode") || "").toLowerCase();
    state.simMode = (m === "continuum" || m === "wavepacket") ? m : "cayley";
  }
  if (params.has("wpSigma")) {
    const wv = parseFloat(params.get("wpSigma"));
    if (!Number.isNaN(wv)) state.wpSigma = Math.max(0.8, Math.min(3.5, wv));
  }
  state.helpOpen = parseBool(params.get("help"), false);

  if (params.has("yaw")) {
    const yVal = parseFloat(params.get("yaw"));
    if (!Number.isNaN(yVal)) state.yaw = yVal;
  }
  if (params.has("pitch")) {
    const pVal = parseFloat(params.get("pitch"));
    if (!Number.isNaN(pVal)) state.pitch = Math.max(-Math.PI * 0.48, Math.min(Math.PI * 0.48, pVal));
  }
  if (params.has("zoom")) {
    const zVal = parseFloat(params.get("zoom"));
    if (!Number.isNaN(zVal)) state.zoom = Math.max(0.45, Math.min(2.8, zVal));
  }
  const tParam = params.has("t") ? parseFloat(params.get("t")) : 0.00;
  return { tInit: Number.isNaN(tParam) ? 0.00 : tParam };
}

function applyUrlQueryToState(searchStr) {
  const params = new URLSearchParams(searchStr || "");
  if ([...params.keys()].length === 0) return null;
  const compactToken = params.get("z");
  if (compactToken) {
    try {
      const decoded = decodeCompactTokenToState(compactToken);
      if (decoded) return decoded;
    } catch (err) {
      console.warn("Invalid compact URL token:", err);
    }
  }
  return parseVerboseUrlParamsToState(params);
}

function attachArenaCameraControls(canvasEl, onCameraEnd) {
  if (!canvasEl) return;
  const activePointers = new Map();
  let lastPinchDist = null;

  canvasEl.addEventListener("pointerdown", e => {
    activePointers.set(e.pointerId, { x: e.clientX, y: e.clientY });
    if (canvasEl.setPointerCapture) canvasEl.setPointerCapture(e.pointerId);
    if (activePointers.size === 1) {
      state.dragging = true;
      state.lastMouseX = e.clientX;
      state.lastMouseY = e.clientY;
      lastPinchDist = null;
    } else if (activePointers.size === 2) {
      state.dragging = false;
      const pts = [...activePointers.values()];
      lastPinchDist = Math.hypot(pts[0].x - pts[1].x, pts[0].y - pts[1].y);
    }
  });

  canvasEl.addEventListener("pointermove", e => {
    if (!activePointers.has(e.pointerId)) return;
    activePointers.set(e.pointerId, { x: e.clientX, y: e.clientY });
    if (activePointers.size === 2) {
      const pts = [...activePointers.values()];
      const dist = Math.hypot(pts[0].x - pts[1].x, pts[0].y - pts[1].y);
      if (lastPinchDist && lastPinchDist > 1) {
        state.zoom = Math.max(0.45, Math.min(2.8, state.zoom * (dist / lastPinchDist)));
      }
      lastPinchDist = dist;
      return;
    }
    if (!state.dragging) return;
    const dx = e.clientX - state.lastMouseX;
    const dy = e.clientY - state.lastMouseY;
    state.lastMouseX = e.clientX;
    state.lastMouseY = e.clientY;
    state.yaw += dx * 0.0085;
    state.pitch = Math.max(-Math.PI * 0.48, Math.min(Math.PI * 0.48, state.pitch + dy * 0.0085));
  });

  const endPointer = e => {
    activePointers.delete(e.pointerId);
    if (canvasEl.hasPointerCapture && canvasEl.hasPointerCapture(e.pointerId)) {
      canvasEl.releasePointerCapture(e.pointerId);
    }
    if (activePointers.size === 1) {
      const [pt] = activePointers.values();
      state.dragging = true;
      state.lastMouseX = pt.x;
      state.lastMouseY = pt.y;
      lastPinchDist = null;
    } else {
      state.dragging = false;
      lastPinchDist = null;
    }
    if (typeof onCameraEnd === "function") onCameraEnd();
  };
  canvasEl.addEventListener("pointerup", endPointer);
  canvasEl.addEventListener("pointercancel", endPointer);

  canvasEl.addEventListener("dblclick", () => {
    state.yaw = -0.64;
    state.pitch = 0.40;
    state.zoom = 1.06;
    if (typeof onCameraEnd === "function") onCameraEnd();
  });

  canvasEl.addEventListener("wheel", e => {
    e.preventDefault();
    const factor = Math.exp(-e.deltaY * 0.0012);
    state.zoom = Math.max(0.45, Math.min(2.8, state.zoom * factor));
    if (typeof onCameraEnd === "function") onCameraEnd();
  }, { passive: false });
}

// Auto-boot for minimal.html (full-window arena with camera drag/zoom when #preset-select is absent)
function bootMinimalArena() {
  if (document.getElementById("preset-select")) return;
  if (!canvas) {
    const el = initArenaCanvas(document.getElementById("arena-canvas"));
    if (typeof ResizeObserver !== "undefined" && el) {
      new ResizeObserver(resizeCanvas).observe(el);
    }
  }
  loadCustomProfilesFromStorage();
  let tInit = 0.00;
  const res = applyUrlQueryToState(window.location.search);
  if (res) tInit = res.tInit;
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
  const syncSimHref = () => {
    if (simLink) simLink.href = buildCompactShareUrl("index.html");
  };
  if (simLink) {
    syncSimHref();
    simLink.addEventListener("click", syncSimHref);
    simLink.addEventListener("pointerenter", syncSimHref);
  }
  attachArenaCameraControls(canvas, syncSimHref);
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
}

if (typeof window !== "undefined" && typeof document !== "undefined") {
  if (document.readyState === "loading") {
    window.addEventListener("DOMContentLoaded", bootMinimalArena);
  } else {
    bootMinimalArena();
  }
}

export {
  CUSTOM_PROFILES_STORAGE_KEY,
  isApplyingUrlState,
  setIsApplyingUrlState,
  SPECIES_ID_TO_IDX,
  buildCustomSpecies,
  rebuildCustomSpeciesMap,
  loadCustomProfilesFromStorage,
  saveCustomProfilesToStorage,
  bytesToBase64Url,
  base64UrlToBytes,
  encodeStateToCompactToken,
  decodeCompactTokenToState,
  buildCompactShareUrl,
  syncStateToUrl,
  parseVerboseUrlParamsToState,
  applyUrlQueryToState,
  attachArenaCameraControls
};
