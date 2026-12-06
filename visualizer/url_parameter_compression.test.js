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

// Zero-dependency unit tests for compact ?z= URL state compression and verbose query parsing.
// Run with: node --test visualizer/url_parameter_compression.test.js

const test = require("node:test");
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");

const VIS_DIR = __dirname;

function loadUrlContext() {
  const ctx = vm.createContext({
    console,
    Math,
    Uint8Array,
    TextEncoder,
    TextDecoder,
    URLSearchParams,
    btoa: (s) => Buffer.from(s, "binary").toString("base64"),
    atob: (s) => Buffer.from(s, "base64").toString("binary")
  });
  for (const file of [
    "i18n_en.js",
    "discrete_fundamental_physics.js",
    "continuum_relativistic.js",
    "wavepacket_propagation.js",
    "presets.js",
    "url_parameter_compression.js"
  ]) {
    const fullPath = path.join(VIS_DIR, file);
    vm.runInContext(fs.readFileSync(fullPath, "utf8"), ctx, { filename: fullPath });
  }
  return ctx;
}

const eng = loadUrlContext();
const evalIn = (code) => {
  const val = vm.runInContext(code, eng);
  return val === undefined ? undefined : JSON.parse(JSON.stringify(val));
};

function applyPresetToState(presetKey, selectedBranch = null) {
  evalIn(`(() => {
    const p = PRESETS[${JSON.stringify(presetKey)}];
    state.activePreset = ${JSON.stringify(presetKey)};
    state.particleCount = p.count;
    state.selectedBranch = ${JSON.stringify(selectedBranch)};
    state.secondaryDecayChannel = "";
    for (let i = 0; i < 3; i++) {
      state.slots[i].species = p.slots[i].species;
      state.slots[i].orbitIdx = p.slots[i].orbitIdx;
      state.slots[i].energySlider = p.slots[i].energySlider !== undefined ? p.slots[i].energySlider : 34;
    }
  })()`);
}

test("Compact ?z= URL state encoding/decoding roundtrip preserves simulation state", () => {
  for (const presetKey of ["annihilation", "qcd_quark_gluon", "baryon_confinement", "lhc_pp_collider"]) {
    applyPresetToState(presetKey, { factIdx: 0, rayIdx: 0 });
    const roundtrip = evalIn(`(() => {
      const tok = encodeStateToCompactToken();
      const origSlots = JSON.parse(JSON.stringify(state.slots));
      state.activePreset = "free_propagation";
      state.particleCount = 1;
      state.selectedBranch = null;
      const decoded = decodeCompactTokenToState(tok);
      return {
        ok: Boolean(decoded),
        preset: state.activePreset,
        count: state.particleCount,
        slotsMatch: JSON.stringify(state.slots) === JSON.stringify(origSlots),
        selectedBranch: state.selectedBranch
      };
    })()`);

    assert.equal(roundtrip.ok, true);
    assert.equal(roundtrip.preset, presetKey);
    assert.equal(roundtrip.slotsMatch, true);
    assert.deepEqual(roundtrip.selectedBranch, { factIdx: 0, rayIdx: 0 });
  }
});

test("Compact ?z= roundtrip preserves non-default slot species, orbits, energies, and query parsing", () => {
  applyPresetToState("qcd_quark_gluon", { factIdx: 2, rayIdx: 3 });
  const res = evalIn(`(() => {
    state.slots[0].species = "gluon_11";
    state.slots[0].orbitIdx = 7;
    state.slots[0].energySlider = 62;
    state.slots[1].species = "quark_dB";
    state.slots[1].orbitIdx = 5;
    state.slots[1].energySlider = 48;
    const defaultDiamonds = state.showDiamonds;
    state.showDiamonds = true;
    state.renderGlow = false;
    state.renderSqrtLift = false;
    state.voxelBinning = false;
    state.interpolateClouds = true;
    const defaultTChan = state.enableTChannelExchange;
    state.enableTChannelExchange = true;
    const defaultSimMode = state.simMode;
    state.simMode = "continuum";
    const tok = encodeStateToCompactToken();
    const expectedSlots = JSON.parse(JSON.stringify(state.slots));
    state.activePreset = "annihilation";
    state.selectedBranch = null;
    state.showDiamonds = false;
    state.renderGlow = true;
    state.renderSqrtLift = true;
    state.voxelBinning = true;
    state.interpolateClouds = false;
    state.enableTChannelExchange = false;
    state.simMode = "cayley";
    const viaQuery = applyUrlQueryToState("?z=" + tok);
    const out = {
      ok: Boolean(viaQuery),
      preset: state.activePreset,
      slotsMatch: JSON.stringify(state.slots) === JSON.stringify(expectedSlots),
      selectedBranch: state.selectedBranch,
      defaultDiamonds,
      defaultSimMode,
      defaultTChan,
      restoredDiamonds: state.showDiamonds,
      restoredSmear: [state.renderGlow, state.renderSqrtLift, state.voxelBinning, state.interpolateClouds],
      restoredTChanCompact: state.enableTChannelExchange,
      restoredModeCompact: state.simMode,
      rejectsGarbage: decodeCompactTokenToState("!!!invalid!!!") === null
    };
    state.simMode = "cayley";
    state.enableTChannelExchange = false;
    applyUrlQueryToState("?preset=annihilation&mode=continuum&tchan=1");
    out.restoredModeVerbose = state.simMode;
    out.restoredTChanVerbose = state.enableTChannelExchange;
    state.enableTChannelExchange = false;
    state.simMode = "wavepacket";
    const wpTok = encodeStateToCompactToken();
    state.simMode = "cayley";
    applyUrlQueryToState("?z=" + wpTok);
    out.restoredModeWavepacketCompact = state.simMode;
    state.simMode = "cayley";
    applyUrlQueryToState("?preset=annihilation&mode=wavepacket&wpSigma=2.2");
    out.restoredModeWavepacketVerbose = state.simMode;
    out.restoredWpSigma = state.wpSigma;
    state.simMode = "cayley";
    state.wpSigma = 1.6;
    return out;
  })()`);

  assert.equal(res.ok, true);
  assert.equal(res.preset, "qcd_quark_gluon");
  assert.equal(res.slotsMatch, true);
  assert.deepEqual(res.selectedBranch, { factIdx: 2, rayIdx: 3 });
  assert.equal(res.defaultDiamonds, false);
  assert.equal(res.defaultSimMode, "cayley");
  assert.equal(res.defaultTChan, false);
  assert.equal(res.restoredDiamonds, true);
  assert.deepEqual(res.restoredSmear, [false, false, false, true]);
  assert.equal(res.restoredTChanCompact, true);
  assert.equal(res.restoredTChanVerbose, true);
  assert.equal(res.restoredModeCompact, "continuum");
  assert.equal(res.restoredModeVerbose, "continuum");
  assert.equal(res.restoredModeWavepacketCompact, "wavepacket");
  assert.equal(res.restoredModeWavepacketVerbose, "wavepacket");
  assert.equal(res.restoredWpSigma, 2.2);
  assert.equal(res.rejectsGarbage, true);
});
