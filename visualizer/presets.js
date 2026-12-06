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

// Curated initial-condition collider scenarios (data only; not physical laws).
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
    defaultBranch: { factIdx: 14, rayIdx: 0 },
    defaultSecondaryDecay: "photon+photon",
    slots: [
      { species: "electron", orbitIdx: 0, energySlider: 65 },
      { species: "proton", orbitIdx: 11, energySlider: 0 },
      { species: "photon", orbitIdx: 0, energySlider: 34 }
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
      { species: "quark_dR", orbitIdx: 0 },
      { species: "antiquark_dR", orbitIdx: 0 },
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
      { species: "proton", orbitIdx: 11 },
      { species: "photon", orbitIdx: 0 }
    ]
  },
  baryon_confinement: {
    count: 3,
    slots: [
      { species: "quark_dR", orbitIdx: 0, energySlider: 35 },
      { species: "quark_dG", orbitIdx: 1, energySlider: 35 },
      { species: "quark_uB", orbitIdx: 7, energySlider: 35 }
    ]
  },
  lhc_pp_collider: {
    count: 2,
    slots: [
      { species: "proton", orbitIdx: 0, energySlider: 86 },
      { species: "proton", orbitIdx: 11, energySlider: 86 },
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
      { species: "proton", orbitIdx: 0, energySlider: 1 },
      { species: "proton", orbitIdx: 0, energySlider: 1 },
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

const PRESET_KEYS = Object.keys(PRESETS);

export { PRESETS, PRESET_KEYS };
