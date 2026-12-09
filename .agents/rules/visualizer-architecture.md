---
trigger: always_on
---

# Workspace Rules: Visualizer Architecture, Threading, and Deployment

When modifying files under `visualizer/`, enforce these architectural and web-deployment invariants:

1. **Strict Three-Engine Module Isolation:**
   - **Mode 1 (`visualizer/discrete_fundamental_physics.js` — Pure $(2I)$ Cayley-graph, Paper I):** Must remain **100% pure Cayley-graph algebra**. Never place Paper V wavepacket/channel weights, Schur obstructions (`isNeutralHiggsSpecies`, `wpComputePaperVChannelWeight`, etc.), continuum special-relativistic kinematics, or QFT filters inside this file.
   - **Mode 2 (`visualizer/continuum_relativistic.js` — Relativistic continuum limit, Paper V):** Isolated continuum/IR comparison plugin. All continuum approximations (such as arbitrary continuous lab Lorentz boosts) must remain clearly disclosed in code and UI.
   - **Mode 3 (`visualizer/wavepacket_propagation.js` — Coherent Cartan-diamond walk, Paper V):** Owns all Paper V quantum-walk dynamics, chiral Yukawa coins, Gauss-law color flux strings, and symmetric-phase Schur obstructions. Must **never** statically `import` `continuum_relativistic.js`—any optional Mode 2+3 bridge must query the registered plugin dynamically only when opted in by the user.

2. **Non-Blocking UI (Web Worker Execution):**
   - Heavy simulation computations (especially Mode 3 multi-site wavepacket evolutions) must run off the main thread in `visualizer/sim_worker.js` with request coalescing, never synchronously on the browser UI event loop.

3. **Subpath-Safe Relative URLs:**
   - The visualizer is deployed under a URL subpath (not at domain root). All internal page and anchor links in `visualizer/*.html` must be relative (e.g., `href="overview.html#papers"`, `href="documentation.html"`), never root-relative (`/overview.html#papers`).

4. **KaTeX Rendering Hygiene:**
   - Never pass unescaped `&` characters or long prose sentences inside KaTeX `\text{...}` blocks (which causes KaTeX parse errors rendered in red). Write prose as normal HTML and invoke KaTeX strictly on math expressions.

5. **Mandatory Test Verification:**
   - After editing any file under `visualizer/`, run `make test-js` (or at minimum the targeted `node --test` suites covering inline module compilation, norm conservation, and core-engine purity guards) and confirm all tests pass.
