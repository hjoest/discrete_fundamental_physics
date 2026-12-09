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

// Dedicated ES-module Web Worker executing heavy G_* simulations off the main UI thread.
// Keeps browser event processing, sliders, camera rotation, and radio controls 100% responsive.

import {
  COLLISION_T,
  lastDefaultSecondaryChannel,
  runCayleySimulation,
  setArenaBounds,
  setCustomProfiles,
  state
} from "./discrete_fundamental_physics.js";
import "./continuum_relativistic.js";
import "./wavepacket_propagation.js";
import "./t_channel_exchange.js";
import { rebuildCustomSpeciesMap } from "./url_parameter_compression.js";

function applyWorkerSnapshot(snap) {
  if (!snap) return;
  if (typeof snap.arenaL === "number" || typeof snap.timeHorizonFactor === "number") {
    setArenaBounds(snap.arenaL, snap.timeHorizonFactor);
  }
  if (Array.isArray(snap.customProfiles)) {
    setCustomProfiles(snap.customProfiles);
    rebuildCustomSpeciesMap();
  }
  state.activePreset = snap.activePreset ?? state.activePreset;
  state.particleCount = snap.particleCount ?? state.particleCount;
  if (Array.isArray(snap.slots)) {
    for (let i = 0; i < Math.min(state.slots.length, snap.slots.length); i++) {
      state.slots[i].species = snap.slots[i].species;
      state.slots[i].orbitIdx = snap.slots[i].orbitIdx;
      state.slots[i].energySlider = snap.slots[i].energySlider;
    }
  }
  state.selectedBranch = snap.selectedBranch ? { ...snap.selectedBranch } : null;
  state.simMode = snap.simMode ?? "cayley";
  state.wpSigma = snap.wpSigma ?? 1.6;
  state.wpHiggsBroken = snap.wpHiggsBroken !== false;
  state.wpColorFlux = Boolean(snap.wpColorFlux);
  state.wpUseIRKinematics = Boolean(snap.wpUseIRKinematics);
  state.enableTChannelExchange = Boolean(snap.enableTChannelExchange);
  if (typeof snap.voxelBinning === "boolean") state.voxelBinning = snap.voxelBinning;
  state.posetDecayTime = snap.posetDecayTime ?? 5.0;
  state.secondaryDecayChannel = snap.secondaryDecayChannel ?? "";
}

if (typeof self !== "undefined" && typeof self.addEventListener === "function") {
  self.addEventListener("message", (ev) => {
    const msg = ev.data;
    if (!msg || msg.type !== "run") return;
    const { id, snapshot } = msg;
    try {
      applyWorkerSnapshot(snapshot);
      const sim = runCayleySimulation();
      self.postMessage({
        type: "result",
        id,
        sim,
        collisionT: COLLISION_T,
        lastDefaultSecondaryChannel,
        secondaryDecayChannel: state.secondaryDecayChannel,
        slots: state.slots.map(s => ({ species: s.species, orbitIdx: s.orbitIdx, energySlider: s.energySlider }))
      });
    } catch (err) {
      self.postMessage({
        type: "error",
        id,
        message: err && err.message ? err.message : String(err)
      });
    }
  });
}

export { applyWorkerSnapshot };
