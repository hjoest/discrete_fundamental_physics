---
trigger: always_on
---

# Workspace Rules: $G_\star$ Simulation & Visualizer Integrity (No QFT / Continuum Smuggling)

The sole purpose of all simulations, numerical experiments, and visualizers in this repository is to **test, verify, and illustrate the validity (or limitations) of the discrete $(P, G_\star, Z, \prec_Z)$ theory**. This repository is **not** a QFT simulator, a continuum special-relativity simulator, or a continuum PDE showcase.

When writing, auditing, or modifying simulation code (`src/`, `run_*.py`, `visualizer/`), enforce these rules without exception:

1. **Derive Dynamics Strictly from $(P, G_\star, Z, \prec_Z)$ — Never Smuggle QFT or Continuum Physics:**
   - Never substitute textbook QFT formulas, Standard Model phenomenology, continuum Lorentz kinematics, or continuum Dirac/Schrödinger/Klein–Gordon PDE solvers just to make a simulation, plot, or visual animation "look right."
   - If a proposed algorithm introduces mathematical machinery that does not follow directly from the $(P, G_\star, Z, \prec_Z)$ axioms (for example, a finite-volume Voronoi PDE discretization, continuum 4-momentum boosts, or an FFT/cubic-grid solver), you MUST disclose this explicitly to the user *before* implementing it and never present it as pure $G_\star$ microscopic dynamics.

2. **Strict Separation of Any Optional Comparison Layers:**
   - Core $G_\star$ engines (such as `visualizer/discrete_fundamental_physics.js`) must remain **100% free** of continuum special-relativistic kinematics, QFT approximations, and continuum PDE code.
   - Any optional comparison layer (e.g., `visualizer/continuum_relativistic.js` for benchmarking $G_\star$ algebraic channels against continuum 4-momentum conservation) must be strictly isolated in its own plugin file and clearly labeled in both code and UI as a continuum comparison layer, never conflated with pure $G_\star$ dynamics.

3. **Zero Shortcuts, Zero Steering Biases, Zero Fake Verification Checks:**
   - Never inject outcome-driven biases into propagation or scattering (such as exponential directional steering weights `exp(c * (dx/dt - v_g))`, momentum-dependent link weights, arbitrary coordinate hashes standing in for transported gauge holonomies, or forced per-slice wavepacket renormalization that masks non-unitarity).
   - Never write tautological or misleading verification metrics (e.g., testing `cos² + sin² == 1` on hardcoded angles and reporting it as global unitarity, or presenting an exact algebraic character identity as an empirical Monte Carlo simulation without clearly distinguishing the two).

4. **Honesty Over Cosmetics:**
   - If an un-cheated $G_\star$ simulation produces ugly, smeared, slow, noisy, or unexpected results, **report the exact behavior honestly** and diagnose whether the cause is a genuine implementation bug or a real physical/scale property of the finite model (such as finite-box $\lambda \sim L$ diffraction or cubic-lattice subgroup trapping).
   - Never hide an unflattering $G_\star$ outcome by bolting on QFT heuristics, continuum fixes, or ad-hoc visual faking. An honest failure or limitation of the discrete model is scientifically valuable; a faked "right-looking" result is worthless.
