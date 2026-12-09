---
name: visualizer-verify
description: >-
  Runs the full verification and architectural integrity audit for the
  interactive 3D visualizer under visualizer/: executes make test-js, checks
  strict three-engine isolation (pure Mode 1 Cayley core free of Paper V or
  continuum SR logic, no static continuum import in Mode 3), checks subpath-safe
  relative URLs, KaTeX \text{} safety, and Web Worker offloading. Use after any
  edit to visualizer/ files.
---

# Visualizer Verification and Integrity Audit

Run this checklist after editing any file in `visualizer/`.

## Step 1: Run the Full JavaScript Test Suite

```bash
make test-js
```

Confirm all tests pass, including:
- Inline ES-module script compilation check for `visualizer/index.html`
- Mode 1 core-engine purity guard tests (no forbidden continuum or Paper V symbols in `discrete_fundamental_physics.js`)
- Mode 2 relativistic continuum limit / Paper V $t$-design weight tests
- Mode 3 coherent Cartan-diamond walk unitarity (`||Psi||^2 = 1` to `< 1e-12`), symmetric-phase Schur obstruction, and multi-grid overlap norm-conservation tests

## Step 2: Audit Strict Three-Engine Module Boundaries

Verify `.agents/rules/gstar-simulation-integrity.md` and `.agents/rules/visualizer-architecture.md`:

```bash
# 1. Mode 1 core must NOT contain Paper V channel filters or continuum SR imports
grep -n "continuum_relativistic\|wavepacket_propagation\|isNeutralHiggsSpecies\|wpComputePaperV" visualizer/discrete_fundamental_physics.js || true

# 2. Mode 3 must NOT statically import continuum_relativistic.js
grep -n "^import .*continuum_relativistic" visualizer/wavepacket_propagation.js || true
```

Both commands should return **zero** matches.

## Step 3: Audit Deployment Links, KaTeX Hygiene, and Threading

```bash
# 1. No root-relative internal href="/..." links (breaks subpath deployment)
grep -rn 'href="/' visualizer/*.html || true

# 2. Check for raw unescaped & inside KaTeX \text{...} blocks
grep -rn '\\text{[^}]*&' visualizer/*.html visualizer/*.js || true

# 3. Verify simulation runs are dispatched through visualizer/sim_worker.js
grep -n "sim_worker.js" visualizer/index.html || true
```

## Step 4: Report Without Committing

Report the test pass count, runtime, and any boundary/lint findings concisely. Leave changes uncommitted until the user asks to commit.
