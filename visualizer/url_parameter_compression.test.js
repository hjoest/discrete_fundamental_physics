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

import test from "node:test";
import assert from "node:assert/strict";
import { state } from "./discrete_fundamental_physics.js";
import "./continuum_relativistic.js";
import "./wavepacket_propagation.js";
import "./t_channel_exchange.js";
import { PRESETS } from "./presets.js";
import {
  encodeStateToCompactToken,
  decodeCompactTokenToState,
  applyUrlQueryToState
} from "./url_parameter_compression.js";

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

test("Compact ?z= URL state encoding/decoding roundtrip preserves simulation state", () => {
  for (const presetKey of ["annihilation", "qcd_quark_gluon", "baryon_confinement", "lhc_pp_collider"]) {
    applyPresetToState(presetKey, { factIdx: 0, rayIdx: 0 });
    const tok = encodeStateToCompactToken();
    const origSlots = JSON.parse(JSON.stringify(state.slots));
    state.activePreset = "free_propagation";
    state.particleCount = 1;
    state.selectedBranch = null;
    const decoded = decodeCompactTokenToState(tok);

    assert.equal(Boolean(decoded), true);
    assert.equal(state.activePreset, presetKey);
    assert.equal(JSON.stringify(state.slots), JSON.stringify(origSlots));
    assert.deepEqual(state.selectedBranch, { factIdx: 0, rayIdx: 0 });
  }
});

test("Compact ?z= roundtrip preserves non-default slot species, orbits, energies, and query parsing", () => {
  applyPresetToState("qcd_quark_gluon", { factIdx: 2, rayIdx: 3 });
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
  assert.equal(Boolean(viaQuery), true);
  assert.equal(state.activePreset, "qcd_quark_gluon");
  assert.equal(JSON.stringify(state.slots), JSON.stringify(expectedSlots));
  assert.deepEqual(state.selectedBranch, { factIdx: 2, rayIdx: 3 });
  assert.equal(defaultDiamonds, false);
  assert.equal(defaultSimMode, "cayley");
  assert.equal(defaultTChan, false);
  assert.equal(state.showDiamonds, true);
  assert.deepEqual([state.renderGlow, state.renderSqrtLift, state.voxelBinning, state.interpolateClouds], [false, false, false, true]);
  assert.equal(state.enableTChannelExchange, true);
  assert.equal(state.simMode, "continuum");
  assert.equal(decodeCompactTokenToState("!!!invalid!!!"), null);

  state.simMode = "cayley";
  state.enableTChannelExchange = false;
  applyUrlQueryToState("?preset=annihilation&mode=continuum&tchan=1");
  assert.equal(state.simMode, "continuum");
  assert.equal(state.enableTChannelExchange, true);

  state.enableTChannelExchange = false;
  state.simMode = "wavepacket";
  const wpTok = encodeStateToCompactToken();
  state.simMode = "cayley";
  applyUrlQueryToState("?z=" + wpTok);
  assert.equal(state.simMode, "wavepacket");

  state.simMode = "cayley";
  applyUrlQueryToState("?preset=annihilation&mode=wavepacket&wpSigma=2.2");
  assert.equal(state.simMode, "wavepacket");
  assert.equal(state.wpSigma, 2.2);

  state.simMode = "cayley";
  state.wpSigma = 1.6;
});
