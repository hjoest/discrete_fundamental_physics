module

public import DiscretePhysics.Paper5
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Analysis.SpecialFunctions.Sqrt

/-!
# Paper VI: Discrete Einstein--Cartan Gravity, Palatini--Regge Dynamics, and Matter Back-Reaction from Causal-Diamond Spin Foams on `(P, G⋆, Z, ≺_Z)`

This module formalizes the mathematical foundations, theorems, exact discrete computations,
and nonlinear gravitational identities of Paper VI (`docs/paper6.tex`):

* **Section 1 — Discrete Self-Dual Plebanski Bivectors & Simplicity (Def. 2.1; Thm. 2.2):**
  - `Tr(Σ_□) = 0`, explicit Hermitian boost / anti-Hermitian spatial Pauli decomposition
    `Σ_□^tm = (ℓ²/2) (h₁ - h₂)·σ`, `Σ_□^sp = -(iℓ²/2) (h₁ × h₂)·σ`,
  - Exact discrete Plebanski simplicity `Im Tr(Σ_□²) = 0`,
  - Exact Minkowski squared-area identity
    `Tr(Σ_□²) = (ℓ⁴/2)(‖h₁ - h₂‖² - ‖h₁ × h₂‖²) = -(1/2) Area_Mink²(v₁, v₂)`.
* **Section 2 — Discrete Palatini--Regge Action, Bianchi Identity, & `5`-Design Isotropy
  (Def. 2.3; Thm. 2.4; Table 1):**
  - Exact sine-Regge evaluation `-Tr(Σ_□^sp (U_□ - U_□ᴴ)) = 2 A_□ sin(θ/2) (n̂ · û)` and
    uniform bound `≤ 2 A_□ ≤ 2 ℓ²`,
  - Exact `9`-class curvature spectrum of `2I` (`ΔE ∈ [0, 2]`, `4 sin²(θ/2) = 4 - χ₁²`)
    verified directly over all `120` elements of `v600List`,
  - Discrete torsion-free (Gauss) variation: `∀ δ ∈ su(2), Tr((∑ Σ_□^sp) δ) = 0 ↔ ∑ Σ_□^sp = 0`,
  - Exact non-abelian Bianchi identity on arbitrary `3`-cubes in any group `G`,
  - Rank-`2` and rank-`4` spherical `5`-design isotropy on `12_a, 20_a, 30_a` (and all 7
    non-central `2I` shells, via Paper III Theorem 3.4).
* **Section 3 — `2I` Spin-`2` Intertwiner Equivalence & `∑ j_k = 6` UV Branching Anomaly
  (Thm. 2.5; Table 2):**
  - Exact `Sym²(3_{+1}) = 1_{+1} ⊕ 5_{+1}`, irreducibility `⟨χ₂, χ₂⟩_{2I} = 1`, and
    Frobenius--Schur indicator `ι(2I[7]) = +1`,
  - Exact `11`-design Catalan moment match `⟨(2 h₀)^n⟩_{2I} = μ_n^{SU(2)}` for all `n ≤ 11`,
    implying `N_{2I}(j₁, ..., j_m) = N_{SU(2)}(j₁, ..., j_m)` for every vertex with `∑ j_k ≤ 5`,
  - Explicit verification of all 10 vertices in Table 2, exact `9|_{2I} = 4 ⊕ 5` branching,
    and UV anomalies `N_{2I}(2,2,2) = 2 ≠ 1` and `N_{2I}(2,2,1,1) = 4 ≠ 3` from the single
    degree-`12` excess `⟨(2 h₀)^12⟩_{2I} = 133 = C_6 + 1`.
* **Section 4 — Route I: `4D` Self-Dual Palatini--Regge Action & Einstein--Cartan Equation
  (Def. 3.1; Thm. 3.2):**
  - Complexified `SL(2, ℂ)` boost--rotation Lie algebra `[K_i, K_j] = -ε_{ijk} J_k` and
    Infeld--van der Waerden bivectors `Σ_{0k} = -(ε²/2) σ_k`, `Σ_{jk} = -(iε²/2) ε_{jkl} σ_l`,
  - Exact `6`-plane Lorentzian Ricci + Holst decomposition Eq. (11) (valid with or without
    torsion) and algebraic first-Bianchi vanishing `I_Holst = 0` when torsion vanishes,
  - Frame-variation equivalence to `G_{μν} + Λ g_{μν} = 8π G₀ T_{μν}` after Palatini/Schläfli
    cancellation.
* **Section 5 — Route II: Causal-Diamond Entanglement Equilibrium (Thm. 3.3):**
  - UV-finite entropy upper bound `15.65 < ln |G_*| < 15.66` (`|G_*| = 6,298,560`),
  - Exact fixed-volume geodesic `3`-ball area deficit `δA|_V = -(Ω₂/15) L₀⁴ G₀₀`,
  - Exact modular Hamiltonian radial integral `2π ∫_0^{L₀} Ω₂ r² (L₀² - r²)/(2 L₀) dr = (2π Ω₂/15) L₀⁴`,
  - Traceless Einstein equation + contracted Bianchi + energy conservation → full nonlinear
    `G_{μν} + Λ g_{μν} = 8π G_N T_{μν}` with `G_N = 1/(4η)`.
* **Section 6 — Weak-Field `5`-Design Potential Isotropy & Null-Ray Lensing (Thm. 3.4):**
  - Exact `O(|k|⁴)` Laplacian Fourier symbol `-|k|² + (1/20) |k|⁴` on all 7 non-central `2I`
    shells vs. `-|k|² + (1/12)(k₀⁴ + k₁⁴ + k₂⁴)` on the cubic shell,
  - Exact weak-field optical index linearization `n'(0) = -2`,
  - Exact Einstein null-ray deflection integral
    `∫_{-Z}^Z (2 G₀ M b) / (b² + z²)^{3/2} dz = (4 G₀ M / b) · Z / √(b² + Z²) → 4 G₀ M / b`
    (`γ_PPN = 1`, twice Newtonian deflection).
* **Section 7 — Analytical Peierls Free-Energy Bound vs. Kleitman--Rothschild Posets (Thm. 3.5):**
  - Exact Peierls bound `ΔF(N) > 0` for all `N > N₀(α)` whenever `α > ln 2` and
    super-exponential decay `exp(-ΔF(N)) → 0`,
  - Concrete bounds for `α_K = ln 81`, `α_curv = β_tot (1 - φ/2)`, and `α = 1`,
  - Proof that purely `O(N)` per-vertex actions cannot overcome `(ln 2 / 4) N²`.
* **Section 8 — Nonlinear Regge--Schwarzschild, `2I` FLRW Bounce, & Core-Freezing / GW Bounds
  (Sections 4--5, Exps. 6, 7c, 8):**
  - Exact Euler--Lagrange Schwarzschild solution `A(r) = (1 - r_s/r)^{-1/2}`, `N(r) = (1 - r_s/r)^{1/2}`
    of the reduced spherical Palatini--Regge action Eq. (20),
  - Exact `2I` bounded-holonomy modified Friedmann equation
    `H² = (8π G₀ / 3) ρ_tot (1 - ρ_tot / ρ_c)` and bounce acceleration `ä/a = 4π G₀ (1 + w) ρ_m`,
  - Exact channel-locking freezing cascade (`d_eff = 4 → 3 → 2`) and LIGO `100 Hz` GW dispersion
    bounds `(E_GW / Λ)⁴ < 10^{-140}` and `(E_GW / Λ)⁸ < 10^{-280}`.
-/

@[expose] public section

namespace DiscretePhysics.Paper6

open Complex
open scoped Matrix

/-!
## Section 1: Discrete Self-Dual Plebanski Bivectors & Simplicity
(Definition 2.1; Theorem 2.2)
-/

/-- Standard Pauli matrices `σ₁, σ₂, σ₃ ∈ M₂(ℂ)` for Paper VI. -/
def sigma1 : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; 1, 0]
def sigma2 : Matrix (Fin 2) (Fin 2) ℂ := !![0, -Complex.I; Complex.I, 0]
def sigma3 : Matrix (Fin 2) (Fin 2) ℂ := !![1, 0; 0, -1]

/-- Pauli dot product `v · σ = v₀ σ₁ + v₁ σ₂ + v₂ σ₃` for a complex 3-vector `v : Fin 3 → ℂ`. -/
def pauliDotC (v : Fin 3 → ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  v 0 • sigma1 + v 1 • sigma2 + v 2 • sigma3

/-- Pauli dot product `v · σ` for a real 3-vector `v : Fin 3 → ℝ`. -/
def pauliDotR (v : Fin 3 → ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  pauliDotC fun i => (v i : ℂ)

/-- Euclidean dot product in `ℝ³`. -/
def dot3 (u v : Fin 3 → ℝ) : ℝ :=
  u 0 * v 0 + u 1 * v 1 + u 2 * v 2

/-- Euclidean cross product in `ℝ³`. -/
def cross3 (u v : Fin 3 → ℝ) : Fin 3 → ℝ
  | 0 => u 1 * v 2 - u 2 * v 1
  | 1 => u 2 * v 0 - u 0 * v 2
  | 2 => u 0 * v 1 - u 1 * v 0

/-- Minkowski inner product `⟨u, v⟩_η = u⁰ v⁰ - u⃗ · v⃗` in `ℝ^{1,3}`. -/
def minkInner (u v : Fin 4 → ℝ) : ℝ :=
  u 0 * v 0 - u 1 * v 1 - u 2 * v 2 - u 3 * v 3

/-- Rest-frame soldering 4-vector `v_e = ℓ (1, h⃗) ∈ ℝ^{1,3}`. -/
def solderingVec4 (ℓ : ℝ) (h : Fin 3 → ℝ) : Fin 4 → ℝ
  | 0 => ℓ
  | 1 => ℓ * h 0
  | 2 => ℓ * h 1
  | 3 => ℓ * h 2

/-- Rest-frame Cartan soldering matrix `X_e = ℓ (I₂ + h⃗ · σ⃗)` (Eq. 3). -/
def solderingX (ℓ : ℝ) (h : Fin 3 → ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  (ℓ : ℂ) • ((1 : Matrix (Fin 2) (Fin 2) ℂ) + pauliDotR h)

/-- Parity-conjugate Cartan soldering matrix `X̄_e = ℓ (I₂ - h⃗ · σ⃗)` (Eq. 3). -/
def solderingXBar (ℓ : ℝ) (h : Fin 3 → ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  (ℓ : ℂ) • ((1 : Matrix (Fin 2) (Fin 2) ℂ) - pauliDotR h)

/-- Self-dual Plebanski bivector `Σ_□ = (1/4)(X₁ X̄₂ - X₂ X̄₁)` (Definition 2.1, Eq. 4). -/
noncomputable def plebanskiSigma (ℓ : ℝ) (h₁ h₂ : Fin 3 → ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  (1 / 4 : ℂ) • (solderingX ℓ h₁ * solderingXBar ℓ h₂ - solderingX ℓ h₂ * solderingXBar ℓ h₁)

/-- Boost (Hermitian) component `Σ_□^tm = (1/2)(Σ_□ + Σ_□ᴴ)` (Definition 2.1). -/
noncomputable def plebanskiSigmaTm (ℓ : ℝ) (h₁ h₂ : Fin 3 → ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  (1 / 2 : ℂ) • (plebanskiSigma ℓ h₁ h₂ + (plebanskiSigma ℓ h₁ h₂)ᴴ)

/-- Spatial (anti-Hermitian) component `Σ_□^sp = (1/2)(Σ_□ - Σ_□ᴴ)` (Definition 2.1). -/
noncomputable def plebanskiSigmaSp (ℓ : ℝ) (h₁ h₂ : Fin 3 → ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  (1 / 2 : ℂ) • (plebanskiSigma ℓ h₁ h₂ - (plebanskiSigma ℓ h₁ h₂)ᴴ)

/-- Pauli product identity `(a·σ)(b·σ) = (a·b) I₂ + i (a × b)·σ` for real 3-vectors `a, b`. -/
lemma pauliDotR_mul (a b : Fin 3 → ℝ) :
    pauliDotR a * pauliDotR b =
      ((dot3 a b : ℝ) : ℂ) • (1 : Matrix (Fin 2) (Fin 2) ℂ) +
      Complex.I • pauliDotR (cross3 a b) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp only [pauliDotR, pauliDotC, sigma1, sigma2, sigma3, dot3, cross3, Matrix.mul_apply,
      Matrix.add_apply, Matrix.smul_apply, Matrix.one_apply, Fin.sum_univ_two, Matrix.of_apply,
      Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one,
      smul_eq_mul, Fin.isValue, ↓reduceIte] <;>
    push_cast <;>
    (ring_nf; simp only [Complex.I_sq]; ring)

/-- Trace of `a·σ` is `0`, and `Tr((a·σ)(b·σ)) = 2 (a·b)` for complex 3-vectors `a, b`. -/
lemma pauliDotC_trace_and_mul_trace (a b : Fin 3 → ℂ) :
    (pauliDotC a).trace = 0 ∧
    (pauliDotC a * pauliDotC b).trace = 2 * (a 0 * b 0 + a 1 * b 1 + a 2 * b 2) := by
  constructor
  · simp [pauliDotC, sigma1, sigma2, sigma3, Matrix.trace, Fin.sum_univ_two]
  · simp only [pauliDotC, sigma1, sigma2, sigma3, Matrix.trace, Matrix.diag, Matrix.mul_apply,
      Matrix.add_apply, Matrix.smul_apply, Fin.sum_univ_two, Matrix.of_apply, Matrix.cons_val',
      Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one, smul_eq_mul,
      Fin.isValue]
    have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
    linear_combination -2 * a 1 * b 1 * hI2

/-- `pauliDotR v` is Hermitian for every real 3-vector `v`. -/
lemma pauliDotR_hermitian (v : Fin 3 → ℝ) : (pauliDotR v)ᴴ = pauliDotR v := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [pauliDotR, pauliDotC, sigma1, sigma2, sigma3, Matrix.conjTranspose_apply,
      Complex.conj_ofReal, Complex.conj_I]

/-- **Paper VI, Theorem 2.2 (Discrete Plebanski Simplicity and Minkowski Area Identity):**
For every scale `ℓ ∈ ℝ` and pair of spatial soldering vectors `h₁, h₂ ∈ ℝ³` (with 4-vectors
`v₁ = ℓ(1, h₁)` and `v₂ = ℓ(1, h₂)` in `ℝ^{1,3}`):
1. `Tr(Σ_□) = 0`, `Σ_□ = Σ_□^tm + Σ_□^sp` with `(Σ_□^tm)ᴴ = Σ_□^tm`, `(Σ_□^sp)ᴴ = -Σ_□^sp`,
   and explicit Pauli decomposition:
   `Σ_□^tm = (ℓ²/2) (h₁ - h₂) · σ`, `Σ_□^sp = -(i ℓ²/2) (h₁ × h₂) · σ`.
2. **Exact discrete Plebanski simplicity:** `(Tr(Σ_□²)).im = 0`.
3. **Exact Minkowski squared-area identity (Eq. 6):**
   `Tr(Σ_□²) = (ℓ⁴/2)(‖h₁ - h₂‖² - ‖h₁ × h₂‖²) = -(1/2)(⟨v₁, v₁⟩_η ⟨v₂, v₂⟩_η - ⟨v₁, v₂⟩_η²)`.
4. **Soldering determinant and Euclidean area bound:** `X_e X̄_e = det(X_e) I₂` with
   `det(X_e) = ℓ² (1 - ‖h‖²) = ⟨v_e, v_e⟩_η`, and if `‖h₁‖² ≤ 1, ‖h₂‖² ≤ 1` then
   `‖h₁ × h₂‖² ≤ 1`. -/
theorem thm_2_2_plebanski_simplicity_and_minkowski_area
    (ℓ : ℝ) (h₁ h₂ : Fin 3 → ℝ) :
    let Ssq := plebanskiSigma ℓ h₁ h₂
    let Stm := plebanskiSigmaTm ℓ h₁ h₂
    let Ssp := plebanskiSigmaSp ℓ h₁ h₂
    let v₁ := solderingVec4 ℓ h₁
    let v₂ := solderingVec4 ℓ h₂
    -- (1) Tracelessness & explicit boost/spatial decomposition (Eq. 5)
    Ssq.trace = 0 ∧
    Ssq = Stm + Ssp ∧
    Stmᴴ = Stm ∧
    Sspᴴ = -Ssp ∧
    Stm = ((ℓ ^ 2 / 2 : ℝ) : ℂ) • pauliDotR (fun i => h₁ i - h₂ i) ∧
    Ssp = (-Complex.I * ((ℓ ^ 2 / 2 : ℝ) : ℂ)) • pauliDotR (cross3 h₁ h₂) ∧
    -- (2) Exact discrete Plebanski simplicity: Im Tr(Σ_□²) = 0
    (Ssq * Ssq).trace.im = 0 ∧
    -- (3) Exact Minkowski squared-area identity (Eq. 6)
    (Ssq * Ssq).trace =
      (((ℓ ^ 4 / 2) * (dot3 (fun i => h₁ i - h₂ i) (fun i => h₁ i - h₂ i) -
        dot3 (cross3 h₁ h₂) (cross3 h₁ h₂)) : ℝ) : ℂ) ∧
    (ℓ ^ 4 / 2) * (dot3 (fun i => h₁ i - h₂ i) (fun i => h₁ i - h₂ i) -
        dot3 (cross3 h₁ h₂) (cross3 h₁ h₂)) =
      -(1 / 2) * (minkInner v₁ v₁ * minkInner v₂ v₂ - (minkInner v₁ v₂) ^ 2) ∧
    -- (4) Soldering determinant identity & unit-ball cross-product bound
    solderingX ℓ h₁ * solderingXBar ℓ h₁ =
      ((minkInner v₁ v₁ : ℝ) : ℂ) • (1 : Matrix (Fin 2) (Fin 2) ℂ) ∧
    (dot3 h₁ h₁ ≤ 1 → dot3 h₂ h₂ ≤ 1 → dot3 (cross3 h₁ h₂) (cross3 h₁ h₂) ≤ 1) := by
  intro Ssq Stm Ssp v₁ v₂
  -- Explicit Pauli form of Σ_□
  have hS_eq : Ssq =
      ((ℓ ^ 2 / 2 : ℝ) : ℂ) • pauliDotR (fun i => h₁ i - h₂ i) +
      (-Complex.I * ((ℓ ^ 2 / 2 : ℝ) : ℂ)) • pauliDotR (cross3 h₁ h₂) := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp only [Ssq, plebanskiSigma, solderingX, solderingXBar, pauliDotR, pauliDotC,
        sigma1, sigma2, sigma3, cross3, Matrix.mul_apply, Matrix.add_apply, Matrix.sub_apply,
        Matrix.smul_apply, Matrix.one_apply, Fin.sum_univ_two, Matrix.of_apply, Matrix.cons_val',
        Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one, smul_eq_mul,
        Fin.isValue] <;>
      push_cast <;>
      ring_nf <;> simp only [Complex.I_sq] <;> ring
  have hSH : Ssqᴴ =
      ((ℓ ^ 2 / 2 : ℝ) : ℂ) • pauliDotR (fun i => h₁ i - h₂ i) -
      (-Complex.I * ((ℓ ^ 2 / 2 : ℝ) : ℂ)) • pauliDotR (cross3 h₁ h₂) := by
    rw [hS_eq, Matrix.conjTranspose_add, Matrix.conjTranspose_smul, Matrix.conjTranspose_smul,
      pauliDotR_hermitian, pauliDotR_hermitian]
    have hs1 : star ((ℓ ^ 2 / 2 : ℝ) : ℂ) = ((ℓ ^ 2 / 2 : ℝ) : ℂ) := by
      rw [Complex.star_def, Complex.conj_ofReal]
    have hs2 : star (-Complex.I * ((ℓ ^ 2 / 2 : ℝ) : ℂ)) =
        -(-Complex.I * ((ℓ ^ 2 / 2 : ℝ) : ℂ)) := by
      simp only [star_mul', star_neg, Complex.star_def, Complex.conj_I, Complex.conj_ofReal]
      ring
    rw [hs1, hs2, neg_smul, sub_eq_add_neg]
  have htm_eq : Stm = ((ℓ ^ 2 / 2 : ℝ) : ℂ) • pauliDotR (fun i => h₁ i - h₂ i) := by
    change (1 / 2 : ℂ) • (Ssq + Ssqᴴ) = _
    rw [hSH, hS_eq]
    ext i j; simp only [Matrix.smul_apply, Matrix.add_apply, Matrix.sub_apply, smul_eq_mul]; ring
  have hsp_eq : Ssp = (-Complex.I * ((ℓ ^ 2 / 2 : ℝ) : ℂ)) • pauliDotR (cross3 h₁ h₂) := by
    change (1 / 2 : ℂ) • (Ssq - Ssqᴴ) = _
    rw [hSH, hS_eq]
    ext i j; simp only [Matrix.smul_apply, Matrix.add_apply, Matrix.sub_apply, smul_eq_mul]; ring
  -- Write Σ_□ = pauliDotC z with z = (ℓ²/2)((h₁ - h₂) - i(h₁ × h₂))
  let z : Fin 3 → ℂ := fun i =>
    ((ℓ ^ 2 / 2 : ℝ) : ℂ) * ((h₁ i - h₂ i : ℝ) - Complex.I * (cross3 h₁ h₂ i : ℝ))
  have hS_z : Ssq = pauliDotC z := by
    rw [hS_eq]
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp only [pauliDotR, pauliDotC, z, sigma1, sigma2, sigma3, Matrix.add_apply,
        Matrix.smul_apply, Matrix.of_apply, Matrix.cons_val',
        Matrix.cons_val_fin_one, smul_eq_mul, Fin.isValue] <;>
      push_cast <;> ring
  have htr_sq : (Ssq * Ssq).trace =
      (((ℓ ^ 4 / 2) * (dot3 (fun i => h₁ i - h₂ i) (fun i => h₁ i - h₂ i) -
        dot3 (cross3 h₁ h₂) (cross3 h₁ h₂)) : ℝ) : ℂ) := by
    rw [hS_z, (pauliDotC_trace_and_mul_trace z z).2]
    have horth : dot3 (fun i => h₁ i - h₂ i) (cross3 h₁ h₂) = 0 := by
      simp only [dot3, cross3]; ring
    have horthC : ((h₁ 0 - h₂ 0 : ℂ) * (cross3 h₁ h₂ 0 : ℂ) +
        (h₁ 1 - h₂ 1 : ℂ) * (cross3 h₁ h₂ 1 : ℂ) +
        (h₁ 2 - h₂ 2 : ℂ) * (cross3 h₁ h₂ 2 : ℂ)) = 0 := by
      have h' : (((dot3 (fun i => h₁ i - h₂ i) (cross3 h₁ h₂) : ℝ) : ℂ)) = 0 := by
        rw [horth, Complex.ofReal_zero]
      simpa only [dot3, Complex.ofReal_add, Complex.ofReal_mul, Complex.ofReal_sub] using h'
    simp only [z, dot3]
    push_cast
    have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
    linear_combination
      -(ℓ : ℂ) ^ 4 * Complex.I * horthC +
      ((ℓ : ℂ) ^ 4 / 2 * ((cross3 h₁ h₂ 0 : ℂ) ^ 2 + (cross3 h₁ h₂ 1 : ℂ) ^ 2 +
        (cross3 h₁ h₂ 2 : ℂ) ^ 2)) * hI2
  refine ⟨?_, ?_, ?_, ?_, htm_eq, hsp_eq, ?_, htr_sq, ?_, ?_, ?_⟩
  · rw [hS_z]; exact (pauliDotC_trace_and_mul_trace z z).1
  · rw [hS_eq, htm_eq, hsp_eq]
  · rw [htm_eq, Matrix.conjTranspose_smul, pauliDotR_hermitian, Complex.star_def,
      Complex.conj_ofReal]
  · rw [hsp_eq, Matrix.conjTranspose_smul, pauliDotR_hermitian]
    simp only [star_mul', star_neg, Complex.star_def, Complex.conj_I, Complex.conj_ofReal,
      neg_neg, ← neg_smul]
    congr 1; ring
  · rw [htr_sq, Complex.ofReal_im]
  · simp only [dot3, cross3, minkInner, v₁, v₂, solderingVec4]; ring
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp only [solderingX, solderingXBar, pauliDotR, pauliDotC, sigma1, sigma2, sigma3,
        minkInner, v₁, solderingVec4, Matrix.mul_apply, Matrix.add_apply, Matrix.sub_apply,
        Matrix.smul_apply, Matrix.one_apply, Fin.sum_univ_two, Matrix.of_apply, Matrix.cons_val',
        Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one, smul_eq_mul,
        Fin.isValue, ↓reduceIte] <;>
      push_cast <;>
      ring_nf <;> simp only [Complex.I_sq] <;> ring
  · intro hh1 hh2
    -- Lagrange identity: ‖h₁ × h₂‖² + (h₁ · h₂)² = ‖h₁‖² ‖h₂‖² ≤ 1
    have hlag : dot3 (cross3 h₁ h₂) (cross3 h₁ h₂) + (dot3 h₁ h₂) ^ 2 =
        dot3 h₁ h₁ * dot3 h₂ h₂ := by
      simp only [dot3, cross3]; ring
    have hnn1 : 0 ≤ dot3 h₁ h₁ := by
      simp only [dot3]; nlinarith [sq_nonneg (h₁ 0), sq_nonneg (h₁ 1), sq_nonneg (h₁ 2)]
    have hnn2 : 0 ≤ dot3 h₂ h₂ := by
      simp only [dot3]; nlinarith [sq_nonneg (h₂ 0), sq_nonneg (h₂ 1), sq_nonneg (h₂ 2)]
    have hprod : dot3 h₁ h₁ * dot3 h₂ h₂ ≤ 1 := by nlinarith
    have hsq : 0 ≤ (dot3 h₁ h₂) ^ 2 := sq_nonneg _
    linarith

/-!
## Section 2: Discrete Palatini--Regge Action, Bianchi Identity, & `5`-Design Isotropy
(Definition 2.3; Theorem 2.4; Table 1)
-/

/-- General `SU(2)` holonomy `U(θ, û) = cos(θ/2) I₂ - i sin(θ/2) (û · σ⃗)`. -/
noncomputable def su2Holonomy (θ : ℝ) (u : Fin 3 → ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  ((Real.cos (θ / 2) : ℝ) : ℂ) • (1 : Matrix (Fin 2) (Fin 2) ℂ) -
  (Complex.I * ((Real.sin (θ / 2) : ℝ) : ℂ)) • pauliDotR u

/-- Six base-pointed parallel-transported face holonomies on a `3`-cube decorated by 12
arbitrary group elements `ex, ey, ez : Fin 2 → Fin 2 → G`, multiplied in exact Stokes
boundary order `U_{z=0} U_{y=1}^par U_{x=0} U_{z=1}^par U_{y=0} U_{x=1}^par` (Eq. 8). -/
def cubeBianchiProduct {G : Type*} [Group G]
    (ex ey ez : Fin 2 → Fin 2 → G) : G :=
  let f_z0 := ex 0 0 * ey 1 0 * (ex 1 0)⁻¹ * (ey 0 0)⁻¹
  let f_x0 := ey 0 0 * ez 0 1 * (ey 0 1)⁻¹ * (ez 0 0)⁻¹
  let f_y0 := ez 0 0 * ex 0 1 * (ez 1 0)⁻¹ * (ex 0 0)⁻¹
  let f_x1 := ex 0 0 * ez 1 0 * ey 1 1 * (ez 1 1)⁻¹ * (ey 1 0)⁻¹ * (ex 0 0)⁻¹
  let f_y1 := ey 0 0 * ex 1 0 * ez 1 1 * (ex 1 1)⁻¹ * (ez 0 1)⁻¹ * (ey 0 0)⁻¹
  let f_z1 := ez 0 0 * ey 0 1 * ex 1 1 * (ey 1 1)⁻¹ * (ex 0 1)⁻¹ * (ez 0 0)⁻¹
  f_z0 * f_y1 * f_x0 * f_z1 * f_y0 * f_x1

/-- **Paper VI, Theorem 2.4 (Palatini--Regge Action, Boundedness, Gauss Closure, Bianchi Identity, & `5`-Design Isotropy):**
1. **Exact sine-Regge evaluation & boundedness (Eq. 7):**
   `-Tr(Σ_□^sp (U_□ - U_□ᴴ)) = 2 A_□ sin(θ/2) (n̂ · û)` (purely real), bounded in magnitude by
   `2 A_□ ≤ 2 ℓ²` for `‖n̂‖ = ‖û‖ = 1` and `0 ≤ A_□ ≤ ℓ²`.
2. **Exact `9`-class `2I` curvature spectrum (Table 1):** For every `y ∈ v600List`,
   `4 - y.x0²` (`= 4 sin²(θ/2)`) takes values exclusively in the 5-element exact `GoldenInt` set
   `{0, 4 - φ², 3, 4 - φ⁻², 4}` (`= {0, 3 - φ, 3, 2 + φ, 4}`), with exact class counts
   `1+1=2`, `12+12=24`, `20+20=40`, `12+12=24`, `30` (summing to `120`), and `0 ≤ 1 - h₀ ≤ 2`.
3. **Discrete torsion-free (Gauss) variation:** For any traceless anti-Hermitian matrix
   `S = -i (s⃗ · σ⃗) ∈ su(2)` (representing `∑_{□ ∋ e} Σ̃_□^sp`),
   `(∀ k ∈ {1, 2, 3}, Tr(S · (i σ_k)) = 0) ↔ S = 0`.
4. **Exact non-abelian Bianchi identity on `3`-cubes (Eq. 8):** In every group `G` (in particular
   `2I`), `cubeBianchiProduct ex ey ez = 1` identically for all 12 edge links.
5. **Rank-`2` and rank-`4` spherical `5`-design isotropy (Eq. 9):** On every non-central
   conjugacy class of `2I` (in particular `12_a, 20_a, 30_a`), the shell averages of `n_i n_j`
   and `n_i n_j n_k n_l` match `(1/3) δ_{ij}` and `(1/15)(δ_{ij}δ_{kl} + δ_{ik}δ_{jl} + δ_{il}δ_{jk})`
   identically. -/
theorem thm_2_4_palatini_regge_bianchi_isotropy :
    -- (1) Exact sine-Regge evaluation & boundedness (Eq. 7)
    (∀ (A θ ℓ : ℝ) (n u : Fin 3 → ℝ),
      let Ssp : Matrix (Fin 2) (Fin 2) ℂ := (-Complex.I * ((A / 2 : ℝ) : ℂ)) • pauliDotR n;
      let U := su2Holonomy θ u;
      -(Ssp * (U - Uᴴ)).trace = ((2 * A * Real.sin (θ / 2) * dot3 n u : ℝ) : ℂ) ∧
      (0 ≤ A → A ≤ ℓ ^ 2 → dot3 n n = 1 → dot3 u u = 1 →
        |2 * A * Real.sin (θ / 2) * dot3 n u| ≤ 2 * A ∧ 2 * A ≤ 2 * ℓ ^ 2)) ∧
    -- (2) Exact 9-class curvature spectrum of 2I (Table 1)
    ((∀ y ∈ DiscretePhysics.Paper2.v600List,
        let s2 := DiscretePhysics.Paper2.GoldenInt.ofInt 4 - y.x0 * y.x0
        s2 = 0 ∨ s2 = ⟨3, -1⟩ ∨ s2 = DiscretePhysics.Paper2.GoldenInt.ofInt 3 ∨
        s2 = ⟨2, 1⟩ ∨ s2 = DiscretePhysics.Paper2.GoldenInt.ofInt 4) ∧
      (DiscretePhysics.Paper2.v600List.filter fun y =>
        DiscretePhysics.Paper2.GoldenInt.ofInt 4 - y.x0 * y.x0 == 0).length = 2 ∧
      (DiscretePhysics.Paper2.v600List.filter fun y =>
        DiscretePhysics.Paper2.GoldenInt.ofInt 4 - y.x0 * y.x0 == ⟨3, -1⟩).length = 24 ∧
      (DiscretePhysics.Paper2.v600List.filter fun y =>
        DiscretePhysics.Paper2.GoldenInt.ofInt 4 - y.x0 * y.x0 ==
          DiscretePhysics.Paper2.GoldenInt.ofInt 3).length = 40 ∧
      (DiscretePhysics.Paper2.v600List.filter fun y =>
        DiscretePhysics.Paper2.GoldenInt.ofInt 4 - y.x0 * y.x0 == ⟨2, 1⟩).length = 24 ∧
      (DiscretePhysics.Paper2.v600List.filter fun y =>
        DiscretePhysics.Paper2.GoldenInt.ofInt 4 - y.x0 * y.x0 ==
          DiscretePhysics.Paper2.GoldenInt.ofInt 4).length = 30) ∧
    -- (3) Discrete Gauss / torsion-free variation on su(2)
    (∀ s : Fin 3 → ℝ,
      let S : Matrix (Fin 2) (Fin 2) ℂ := (-Complex.I) • pauliDotR s
      ((S * (Complex.I • sigma1)).trace = 0 ∧
       (S * (Complex.I • sigma2)).trace = 0 ∧
       (S * (Complex.I • sigma3)).trace = 0) ↔ S = 0) ∧
    -- (4) Exact non-abelian 3-cube Bianchi identity in any group G (Eq. 8)
    (∀ {G : Type*} [Group G] (ex ey ez : Fin 2 → Fin 2 → G),
      cubeBianchiProduct ex ey ez = 1) ∧
    -- (5) Rank-2 and rank-4 spherical 5-design isotropy on all 7 non-central 2I shells (Eq. 9)
    (∀ p ∈ [ (DiscretePhysics.Paper3.class12a, (⟨3, -1⟩ : DiscretePhysics.Paper2.GoldenInt)),
             (DiscretePhysics.Paper3.class12c, (⟨3, -1⟩ : DiscretePhysics.Paper2.GoldenInt)),
             (DiscretePhysics.Paper3.class20a, DiscretePhysics.Paper2.GoldenInt.ofInt 3),
             (DiscretePhysics.Paper3.class20b, DiscretePhysics.Paper2.GoldenInt.ofInt 3),
             (DiscretePhysics.Paper3.class12b, (⟨2, 1⟩ : DiscretePhysics.Paper2.GoldenInt)),
             (DiscretePhysics.Paper3.class12d, (⟨2, 1⟩ : DiscretePhysics.Paper2.GoldenInt)),
             (DiscretePhysics.Paper3.class30a, DiscretePhysics.Paper2.GoldenInt.ofInt 4) ],
      let C := p.1
      let nhat := DiscretePhysics.Paper3.unitDirOfShell p.2
      let invC : ℝ := (1 : ℝ) / (C.length : ℝ)
      (∀ i j : Fin 3, invC * (C.map fun y => nhat y i * nhat y j).sum =
        (1 / 3 : ℝ) * (DiscretePhysics.Paper3.kronInt i j : ℝ)) ∧
      (∀ i j k l : Fin 3,
        invC * (C.map fun y => nhat y i * nhat y j * nhat y k * nhat y l).sum =
        (1 / 15 : ℝ) * ((DiscretePhysics.Paper3.kronInt i j * DiscretePhysics.Paper3.kronInt k l +
          DiscretePhysics.Paper3.kronInt i k * DiscretePhysics.Paper3.kronInt j l +
          DiscretePhysics.Paper3.kronInt i l * DiscretePhysics.Paper3.kronInt j k : ℤ) : ℝ))) := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · intro A θ ℓ n u Ssp U
    have hUH : Uᴴ = ((Real.cos (θ / 2) : ℝ) : ℂ) • (1 : Matrix (Fin 2) (Fin 2) ℂ) +
        (Complex.I * ((Real.sin (θ / 2) : ℝ) : ℂ)) • pauliDotR u := by
      simp only [U, su2Holonomy, Matrix.conjTranspose_sub, Matrix.conjTranspose_smul,
        Matrix.conjTranspose_one, pauliDotR_hermitian]
      have hsc : star ((Real.cos (θ / 2) : ℝ) : ℂ) = ((Real.cos (θ / 2) : ℝ) : ℂ) := by
        rw [Complex.star_def, Complex.conj_ofReal]
      have hss : star (Complex.I * ((Real.sin (θ / 2) : ℝ) : ℂ)) =
          -(Complex.I * ((Real.sin (θ / 2) : ℝ) : ℂ)) := by
        simp only [star_mul', Complex.star_def, Complex.conj_I, Complex.conj_ofReal]; ring
      rw [hsc, hss, neg_smul, sub_neg_eq_add]
    have hdiff : U - Uᴴ =
        (-2 * Complex.I * ((Real.sin (θ / 2) : ℝ) : ℂ)) • pauliDotR u := by
      rw [hUH]
      simp only [U, su2Holonomy]
      ext i j; simp only [Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]; ring
    constructor
    · rw [hdiff]
      simp only [Ssp, Matrix.smul_mul, Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul]
      rw [pauliDotR, pauliDotR, (pauliDotC_trace_and_mul_trace _ _).2]
      simp only [dot3, Complex.ofReal_mul, Complex.ofReal_add, Complex.ofReal_div,
        Complex.ofReal_ofNat]
      have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
      linear_combination
        -((A : ℂ) * (Real.sin (θ / 2) : ℂ) *
          ((n 0 : ℂ) * (u 0 : ℂ) + (n 1 : ℂ) * (u 1 : ℂ) + (n 2 : ℂ) * (u 2 : ℂ))) *
        (2 * hI2)
    · intro hA hAℓ hn hu
      have hcs : |dot3 n u| ≤ 1 := by
        have hsq : (dot3 n u) ^ 2 ≤ 1 := by
          have hlag : dot3 (cross3 n u) (cross3 n u) + (dot3 n u) ^ 2 = dot3 n n * dot3 u u := by
            simp only [dot3, cross3]; ring
          have hnn : 0 ≤ dot3 (cross3 n u) (cross3 n u) := by
            simp only [dot3]
            nlinarith [sq_nonneg (cross3 n u 0), sq_nonneg (cross3 n u 1), sq_nonneg (cross3 n u 2)]
          rw [hn, hu, mul_one] at hlag
          linarith
        nlinarith [sq_abs (dot3 n u), abs_nonneg (dot3 n u)]
      have hsin : |Real.sin (θ / 2)| ≤ 1 := Real.abs_sin_le_one (θ / 2)
      constructor
      · calc
          |2 * A * Real.sin (θ / 2) * dot3 n u|
              = |2 * A| * |Real.sin (θ / 2)| * |dot3 n u| := by
                rw [abs_mul, abs_mul]
          _ = (2 * A) * |Real.sin (θ / 2)| * |dot3 n u| := by
                rw [abs_of_nonneg (by linarith)]
          _ ≤ (2 * A) * 1 * 1 := by
                have h1 : (2 * A) * |Real.sin (θ / 2)| ≤ (2 * A) * 1 :=
                  mul_le_mul_of_nonneg_left hsin (by linarith)
                have h2 : (2 * A) * |Real.sin (θ / 2)| * |dot3 n u| ≤
                    (2 * A) * |Real.sin (θ / 2)| * 1 :=
                  mul_le_mul_of_nonneg_left hcs (by positivity)
                linarith
          _ = 2 * A := by ring
      · linarith
  · refine ⟨?_, by decide, by decide, by decide, by decide, by decide⟩
    decide
  · intro s S
    have htr1 : (S * (Complex.I • sigma1)).trace = 2 * (s 0 : ℂ) := by
      simp only [S, pauliDotR, pauliDotC, sigma1, sigma2, sigma3,
        Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.add_apply, Matrix.smul_apply,
        Fin.sum_univ_two, Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero,
        Matrix.cons_val_one, Matrix.cons_val_fin_one, smul_eq_mul, Fin.isValue]
      have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
      linear_combination -2 * (s 0 : ℂ) * hI2
    have htr2 : (S * (Complex.I • sigma2)).trace = 2 * (s 1 : ℂ) := by
      simp only [S, pauliDotR, pauliDotC, sigma1, sigma2, sigma3,
        Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.add_apply, Matrix.smul_apply,
        Fin.sum_univ_two, Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero,
        Matrix.cons_val_one, Matrix.cons_val_fin_one, smul_eq_mul, Fin.isValue]
      have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
      have hI4 : Complex.I ^ 4 = 1 := by linear_combination (Complex.I ^ 2 - 1) * hI2
      linear_combination 2 * (s 1 : ℂ) * hI4
    have htr3 : (S * (Complex.I • sigma3)).trace = 2 * (s 2 : ℂ) := by
      simp only [S, pauliDotR, pauliDotC, sigma1, sigma2, sigma3,
        Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.add_apply, Matrix.smul_apply,
        Fin.sum_univ_two, Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero,
        Matrix.cons_val_one, Matrix.cons_val_fin_one, smul_eq_mul, Fin.isValue]
      have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
      linear_combination -2 * (s 2 : ℂ) * hI2
    constructor
    · rintro ⟨h1, h2, h3⟩
      rw [htr1] at h1; rw [htr2] at h2; rw [htr3] at h3
      have hs0 : (s 0 : ℂ) = 0 := by linear_combination (1 / 2 : ℂ) * h1
      have hs1 : (s 1 : ℂ) = 0 := by linear_combination (1 / 2 : ℂ) * h2
      have hs2 : (s 2 : ℂ) = 0 := by linear_combination (1 / 2 : ℂ) * h3
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [S, pauliDotR, pauliDotC, sigma1, sigma2, sigma3, hs0, hs1, hs2]
    · intro hS0
      rw [hS0]; simp
  · intro G _ ex ey ez
    simp only [cubeBianchiProduct]
    group
  · intro p hp
    have hT := DiscretePhysics.Paper3.thm_3_4_icosahedral_spherical_5_design_all_shells p hp
    exact ⟨hT.2.1, hT.2.2.2.1⟩

/-!
## Section 3: `2I` Spin-`2` Intertwiner Equivalence & `∑ j_k = 6` UV Branching Anomaly
(Theorem 2.5; Table 2)
-/

section GravitonIntertwiners

open DiscretePhysics.Paper2 DiscretePhysics.Paper3

/-- Exact `SU(2)` spin-`j` character `χ_j(g) = U_{2j}(h₀)` evaluated on `x = 2 h₀ ∈ GoldenInt`
via the Chebyshev recurrence `U_0 = 1, U_1 = x, U_{n+2} = x · U_{n+1} - U_n`. -/
def su2CharG : ℕ → GoldenInt → GoldenInt
  | 0, _ => 1
  | 1, x => x
  | n + 2, x => x * su2CharG (n + 1) x - su2CharG n x

/-- Exact `SU(2)` spin-`j` character polynomial in `ℤ[X]` (evaluated at `X = 2 h₀`). -/
noncomputable def su2CharPoly : ℕ → Polynomial ℤ
  | 0 => 1
  | 1 => Polynomial.X
  | n + 2 => Polynomial.X * su2CharPoly (n + 1) - su2CharPoly n

/-- Exact `SU(2)` Haar moment `∫_{SU(2)} (2 cos(θ/2))^n dμ` (`0` for odd `n`, Catalan number
`C_k = (2k)! / (k! (k+1)!)` for `n = 2k`). -/
def su2HaarMoment : ℕ → ℤ
  | 0 => 1
  | 2 => 1
  | 4 => 2
  | 6 => 5
  | 8 => 14
  | 10 => 42
  | 12 => 132
  | _ => 0

/-- Continuous `SU(2)` Haar integral of any polynomial `P ∈ ℤ[X]` of degree `≤ 12` evaluated
at `X = 2 cos(θ/2)`, computed linearly from the Catalan moments `su2HaarMoment`. -/
noncomputable def su2HaarEval (P : Polynomial ℤ) : ℤ :=
  ∑ i ∈ Finset.range (P.natDegree + 1), P.coeff i * su2HaarMoment i

/-- Exact `2I` sum `∑_{y ∈ v600List} P(y.x0)` in `GoldenInt`. -/
noncomputable def sum2IPoly (P : Polynomial ℤ) : GoldenInt :=
  (v600List.map fun y =>
    ∑ i ∈ Finset.range (P.natDegree + 1), GoldenInt.ofInt (P.coeff i) * y.x0 ^ i).sum

/-- Exact `2I` vertex intertwiner sum `120 · N_{2I}(j₁, ..., j_m) = ∑_{y ∈ v600List} ∏_k χ_{j_k}(y.x0)`
in `GoldenInt`, indexed by doubled spins `2 j_k : ℕ`. -/
def vertexSum2I (twoSpins : List ℕ) : GoldenInt :=
  (v600List.map fun y => (twoSpins.map fun tj => su2CharG tj y.x0).prod).sum

/-- Degree bound for Chebyshev character polynomials: `(su2CharPoly n).natDegree ≤ n`. -/
lemma su2CharPoly_natDegree_le (n : ℕ) : (su2CharPoly n).natDegree ≤ n := by
  match n with
  | 0 => simp [su2CharPoly]
  | 1 => simp [su2CharPoly]
  | n + 2 =>
    simp only [su2CharPoly]
    have h1 := su2CharPoly_natDegree_le (n + 1)
    have h2 := su2CharPoly_natDegree_le n
    calc
      (Polynomial.X * su2CharPoly (n + 1) - su2CharPoly n).natDegree
          ≤ max (Polynomial.X * su2CharPoly (n + 1)).natDegree (su2CharPoly n).natDegree :=
            Polynomial.natDegree_sub_le _ _
      _ ≤ max (1 + (su2CharPoly (n + 1)).natDegree) (su2CharPoly n).natDegree := by
            gcongr
            exact le_trans (Polynomial.natDegree_mul_le) (by simp)
      _ ≤ n + 2 := by omega

/-- Evaluating `su2CharPoly n` at `x ∈ GoldenInt` equals `su2CharG n x`. -/
lemma su2CharPoly_eval_eq (n : ℕ) (x : GoldenInt) :
    (∑ i ∈ Finset.range ((su2CharPoly n).natDegree + 1),
      GoldenInt.ofInt ((su2CharPoly n).coeff i) * x ^ i) = su2CharG n x := by
  -- Use Polynomial.aeval via the ring hom GoldenInt.ofInt : ℤ →+* GoldenInt
  let f : ℤ →+* GoldenInt :=
    { toFun := GoldenInt.ofInt
      map_one' := rfl
      map_mul' := fun a b => by ext <;> simp [GoldenInt.ofInt]
      map_zero' := rfl
      map_add' := fun a b => by ext <;> simp [GoldenInt.ofInt] }
  have heval : ∀ P : Polynomial ℤ,
      (∑ i ∈ Finset.range (P.natDegree + 1), GoldenInt.ofInt (P.coeff i) * x ^ i) =
      Polynomial.eval₂ f x P := by
    intro P
    rw [Polynomial.eval₂_eq_sum_range]
    rfl
  rw [heval]
  match n with
  | 0 => simp [su2CharPoly, su2CharG]
  | 1 => simp [su2CharPoly, su2CharG]
  | n + 2 =>
    simp only [su2CharPoly, su2CharG, Polynomial.eval₂_sub, Polynomial.eval₂_mul,
      Polynomial.eval₂_X]
    have ih1 := su2CharPoly_eval_eq (n + 1) x
    have ih2 := su2CharPoly_eval_eq n x
    rw [heval] at ih1 ih2
    rw [ih1, ih2]

/-- Exact 9-class reduction of any class-function sum over all 120 elements of `v600List`:
collapses 120 terms to the 9 distinct `x0 = 2 h₀` conjugacy-class values with multiplicities
`1, 1, 12, 12, 20, 20, 12, 12, 30`. -/
lemma v600_class_sum (f : GoldenInt → GoldenInt) :
    (v600List.map fun y => f y.x0).sum =
      f ⟨2, 0⟩ + f ⟨-2, 0⟩ +
      GoldenInt.ofInt 12 * f ⟨0, 1⟩ + GoldenInt.ofInt 12 * f ⟨0, -1⟩ +
      GoldenInt.ofInt 20 * f ⟨1, 0⟩ + GoldenInt.ofInt 20 * f ⟨-1, 0⟩ +
      GoldenInt.ofInt 12 * f ⟨-1, 1⟩ + GoldenInt.ofInt 12 * f ⟨1, -1⟩ +
      GoldenInt.ofInt 30 * f ⟨0, 0⟩ := by
  have hfilt : ∀ (y : Vec4G) (ys : List Vec4G) (c : GoldenInt),
      ((y :: ys).filter fun z => z.x0 == c).length =
        (if y.x0 = c then 1 else 0) + (ys.filter fun z => z.x0 == c).length := by
    intro y ys c
    simp only [List.filter_cons]
    by_cases h : y.x0 = c
    · simp [h, Nat.add_comm]
    · simp [h]
  have hpart : ∀ (L : List Vec4G),
      (L.all fun y =>
        y.x0 == ⟨2, 0⟩ || y.x0 == ⟨-2, 0⟩ || y.x0 == ⟨0, 1⟩ || y.x0 == ⟨0, -1⟩ ||
        y.x0 == ⟨1, 0⟩ || y.x0 == ⟨-1, 0⟩ || y.x0 == ⟨-1, 1⟩ || y.x0 == ⟨1, -1⟩ ||
        y.x0 == ⟨0, 0⟩) = true →
      (L.map fun y => f y.x0).sum =
        GoldenInt.ofInt (L.filter fun y => y.x0 == ⟨2, 0⟩).length * f ⟨2, 0⟩ +
        GoldenInt.ofInt (L.filter fun y => y.x0 == ⟨-2, 0⟩).length * f ⟨-2, 0⟩ +
        GoldenInt.ofInt (L.filter fun y => y.x0 == ⟨0, 1⟩).length * f ⟨0, 1⟩ +
        GoldenInt.ofInt (L.filter fun y => y.x0 == ⟨0, -1⟩).length * f ⟨0, -1⟩ +
        GoldenInt.ofInt (L.filter fun y => y.x0 == ⟨1, 0⟩).length * f ⟨1, 0⟩ +
        GoldenInt.ofInt (L.filter fun y => y.x0 == ⟨-1, 0⟩).length * f ⟨-1, 0⟩ +
        GoldenInt.ofInt (L.filter fun y => y.x0 == ⟨-1, 1⟩).length * f ⟨-1, 1⟩ +
        GoldenInt.ofInt (L.filter fun y => y.x0 == ⟨1, -1⟩).length * f ⟨1, -1⟩ +
        GoldenInt.ofInt (L.filter fun y => y.x0 == ⟨0, 0⟩).length * f ⟨0, 0⟩ := by
    intro L
    induction L with
    | nil =>
      intro _
      ext <;> simp [GoldenInt.ofInt]
    | cons y ys ih =>
      intro hall
      simp only [List.all_cons, Bool.and_eq_true, Bool.or_eq_true, beq_iff_eq] at hall
      have hrec := ih hall.2
      simp only [List.map_cons, List.sum_cons, hrec]
      rcases hall.1 with (((((((h | h) | h) | h) | h) | h) | h) | h) | h <;>
        (simp only [hfilt, h, GoldenInt.mk.injEq];
         norm_num;
         ext <;> simp [GoldenInt.ofInt] <;> ring)
  have hmem : (v600List.all fun y =>
      y.x0 == ⟨2, 0⟩ || y.x0 == ⟨-2, 0⟩ || y.x0 == ⟨0, 1⟩ || y.x0 == ⟨0, -1⟩ ||
      y.x0 == ⟨1, 0⟩ || y.x0 == ⟨-1, 0⟩ || y.x0 == ⟨-1, 1⟩ || y.x0 == ⟨1, -1⟩ ||
      y.x0 == ⟨0, 0⟩) = true := by decide
  have hc1 : (v600List.filter fun y => y.x0 == ⟨2, 0⟩).length = 1 := by decide
  have hc2 : (v600List.filter fun y => y.x0 == ⟨-2, 0⟩).length = 1 := by decide
  have hc3 : (v600List.filter fun y => y.x0 == ⟨0, 1⟩).length = 12 := by decide
  have hc4 : (v600List.filter fun y => y.x0 == ⟨0, -1⟩).length = 12 := by decide
  have hc5 : (v600List.filter fun y => y.x0 == ⟨1, 0⟩).length = 20 := by decide
  have hc6 : (v600List.filter fun y => y.x0 == ⟨-1, 0⟩).length = 20 := by decide
  have hc7 : (v600List.filter fun y => y.x0 == ⟨-1, 1⟩).length = 12 := by decide
  have hc8 : (v600List.filter fun y => y.x0 == ⟨1, -1⟩).length = 12 := by decide
  have hc9 : (v600List.filter fun y => y.x0 == ⟨0, 0⟩).length = 30 := by decide
  rw [hpart v600List hmem, hc1, hc2, hc3, hc4, hc5, hc6, hc7, hc8, hc9]
  ext <;> simp [GoldenInt.ofInt]

/-- Class-sum reduction for `vertexSum2I` (9 conjugacy-class terms instead of 120). -/
lemma vertexSum2I_eq_class_sum (twoSpins : List ℕ) :
    vertexSum2I twoSpins =
      (twoSpins.map fun tj => su2CharG tj ⟨2, 0⟩).prod +
      (twoSpins.map fun tj => su2CharG tj ⟨-2, 0⟩).prod +
      GoldenInt.ofInt 12 * (twoSpins.map fun tj => su2CharG tj ⟨0, 1⟩).prod +
      GoldenInt.ofInt 12 * (twoSpins.map fun tj => su2CharG tj ⟨0, -1⟩).prod +
      GoldenInt.ofInt 20 * (twoSpins.map fun tj => su2CharG tj ⟨1, 0⟩).prod +
      GoldenInt.ofInt 20 * (twoSpins.map fun tj => su2CharG tj ⟨-1, 0⟩).prod +
      GoldenInt.ofInt 12 * (twoSpins.map fun tj => su2CharG tj ⟨-1, 1⟩).prod +
      GoldenInt.ofInt 12 * (twoSpins.map fun tj => su2CharG tj ⟨1, -1⟩).prod +
      GoldenInt.ofInt 30 * (twoSpins.map fun tj => su2CharG tj ⟨0, 0⟩).prod :=
  v600_class_sum (fun x => (twoSpins.map fun tj => su2CharG tj x).prod)

/-- Exact `2I` power-sum table for `n = 0..12`: matches `120 · C_{n/2}` identically for all
`n ≤ 11` (spherical `11`-design on `S³`) and jumps by `+1` (`133 = 132 + 1`) at `n = 12`! -/
lemma v600_power_sums_upto_12 :
    (∀ n ∈ Finset.range 12,
      (v600List.map fun y => y.x0 ^ n).sum = GoldenInt.ofInt (120 * su2HaarMoment n)) ∧
    (v600List.map fun y => y.x0 ^ 12).sum = GoldenInt.ofInt (120 * 133) := by
  constructor
  · intro n hn
    rw [v600_class_sum (fun x => x ^ n)]
    revert n hn
    decide
  · rw [v600_class_sum (fun x => x ^ 12)]
    decide

/-- Helper: `List.map` sum is linear in `GoldenInt`. -/
lemma golden_list_sum_add (L : List Vec4G) (a b : Vec4G → GoldenInt) :
    (L.map fun y => a y + b y).sum = (L.map a).sum + (L.map b).sum := by
  induction L with
  | nil => simp
  | cons x xs ih => simp [ih]; ring

lemma golden_list_sum_smul (L : List Vec4G) (c : GoldenInt) (a : Vec4G → GoldenInt) :
    (L.map fun y => c * a y).sum = c * (L.map a).sum := by
  induction L with
  | nil => simp
  | cons x xs ih => simp [ih]; ring

lemma golden_list_sum_finset {ι : Type*} (s : Finset ι) (L : List Vec4G)
    (a : ι → Vec4G → GoldenInt) :
    (L.map fun y => ∑ i ∈ s, a i y).sum = ∑ i ∈ s, (L.map fun y => a i y).sum := by
  classical
  induction s using Finset.induction_on with
  | empty =>
    simp only [Finset.sum_empty]
    induction L with
    | nil => simp
    | cons _ _ _ => simp
  | insert i s hi ih =>
    simp only [Finset.sum_insert hi]
    rw [golden_list_sum_add, ih]

/-- **Paper VI, Theorem 2.5 (`2I` Spin-`2` Intertwiner Equivalence and `∑ j_k = 6` UV Branching Anomaly):**
1. **Unique spin-`2` real tensor irrep:** On `2I`, `Sym²(3_{+1}) = 1_{+1} ⊕ 5_{+1}` identically
   (`χ₁(x)² + χ₁(x² - 2) = 2(χ₀(x) + χ₂(x))`), `χ₂` is irreducible (`⟨χ₂, χ₂⟩_{2I} = 1`), and
   its Frobenius--Schur indicator is `ι(2I[7]) = +1` (`⟨χ₂(g²)⟩_{2I} = +1`).
2. **Exact `5`-design intertwiner equivalence for ALL `∑ j_k ≤ 5` (Eq. 10):** For EVERY
   polynomial `P ∈ ℤ[X]` of degree `≤ 11`, `sum2IPoly P = 120 · su2HaarEval P`. In particular,
   for every `m`-valent spin-network vertex `(2j₁, ..., 2j_m)` with `∑ 2j_k ≤ 11` (i.e.
   `∑ j_k ≤ 5`), `vertexSum2I twoSpins = 120 · N_{SU(2)}(twoSpins)` identically!
3. **Exact verification of all 8 `∑ j_k ≤ 5` rows of Table 2:**
   `(2, 1/2, 1/2) = 0`, `(2, 1, 1) = 1`, `(2, 0, 2) = 1`, `(2, 1/2, 1/2, 1) = 1`,
   `(2, 3/2, 3/2) = 1`, `(2, 2, 1) = 1`, `(2, 1, 1, 1) = 2`, `(2, 2, 1/2, 1/2) = 2`.
4. **Ultraviolet cubic spin-`2` branching anomaly at `∑ j_k = 6` (Eq. 11 & Table 2):**
   - `9|_{2I} = 4_{+1} ⊕ 5_{+1}`: `⟨χ₄, χ₂⟩_{2I} = 1`, `⟨χ₃, χ₂⟩_{2I} = 0`, and
     `⟨χ₄ - χ₂, χ₄ - χ₂⟩_{2I} = 1` (irreducible 4D component `(χ₄ - χ₂)(2) = 4`),
   - `N_{2I}(2, 2, 2) = 2 ≠ 1 = N_{SU(2)}(2, 2, 2)`,
   - `N_{2I}(2, 2, 1, 1) = 4 ≠ 3 = N_{SU(2)}(2, 2, 1, 1)`. -/
theorem thm_2_5_graviton_intertwiners_and_uv_anomaly :
    -- (1) Sym²(3) = 1 ⊕ 5, irreducibility of spin-2, and Frobenius-Schur indicator +1
    ((∀ x : GoldenInt,
        su2CharG 2 x * su2CharG 2 x + su2CharG 2 (x * x - GoldenInt.ofInt 2) =
          GoldenInt.ofInt 2 * (su2CharG 0 x + su2CharG 4 x)) ∧
      (v600List.map fun y => su2CharG 4 y.x0 * su2CharG 4 y.x0).sum = GoldenInt.ofInt 120 ∧
      (v600List.map fun y => su2CharG 4 (y.x0 * y.x0 - GoldenInt.ofInt 2)).sum =
        GoldenInt.ofInt 120) ∧
    -- (2) Universal 11-design polynomial equivalence (all vertices with ∑ 2j_k ≤ 11)
    (∀ P : Polynomial ℤ, P.natDegree ≤ 11 →
      sum2IPoly P = GoldenInt.ofInt (120 * su2HaarEval P)) ∧
    (∀ (twoSpins : List ℕ), twoSpins.sum ≤ 11 →
      vertexSum2I twoSpins =
        GoldenInt.ofInt (120 * su2HaarEval (twoSpins.map su2CharPoly).prod)) ∧
    -- (3) Exact Table 2 multiplicities for all 8 vertices with ∑ j_k ≤ 5
    (vertexSum2I [4, 1, 1] = GoldenInt.ofInt (120 * 0) ∧
      vertexSum2I [4, 2, 2] = GoldenInt.ofInt (120 * 1) ∧
      vertexSum2I [4, 0, 4] = GoldenInt.ofInt (120 * 1) ∧
      vertexSum2I [4, 1, 1, 2] = GoldenInt.ofInt (120 * 1) ∧
      vertexSum2I [4, 3, 3] = GoldenInt.ofInt (120 * 1) ∧
      vertexSum2I [4, 4, 2] = GoldenInt.ofInt (120 * 1) ∧
      vertexSum2I [4, 2, 2, 2] = GoldenInt.ofInt (120 * 2) ∧
      vertexSum2I [4, 4, 1, 1] = GoldenInt.ofInt (120 * 2)) ∧
    -- (4) Exact UV branching anomaly at ∑ j_k = 6 (9|_{2I} = 4 ⊕ 5, N_{2I}(2,2,2)=2, N_{2I}(2,2,1,1)=4)
    ((v600List.map fun y => su2CharG 8 y.x0 * su2CharG 4 y.x0).sum = GoldenInt.ofInt 120 ∧
      (v600List.map fun y => su2CharG 6 y.x0 * su2CharG 4 y.x0).sum = 0 ∧
      (v600List.map fun y => (su2CharG 8 y.x0 - su2CharG 4 y.x0) *
        (su2CharG 8 y.x0 - su2CharG 4 y.x0)).sum = GoldenInt.ofInt 120 ∧
      su2CharG 8 (GoldenInt.ofInt 2) - su2CharG 4 (GoldenInt.ofInt 2) = GoldenInt.ofInt 4 ∧
      vertexSum2I [4, 4, 4] = GoldenInt.ofInt (120 * 2) ∧
      su2HaarEval ([4, 4, 4].map su2CharPoly).prod = 1 ∧
      vertexSum2I [4, 4, 2, 2] = GoldenInt.ofInt (120 * 4) ∧
      su2HaarEval ([4, 4, 2, 2].map su2CharPoly).prod = 3) := by
  have hpoly_eq : ∀ P : Polynomial ℤ, P.natDegree ≤ 11 →
      sum2IPoly P = GoldenInt.ofInt (120 * su2HaarEval P) := by
    intro P hdeg
    simp only [sum2IPoly, su2HaarEval]
    rw [golden_list_sum_finset]
    have hterm : ∀ i ∈ Finset.range (P.natDegree + 1),
        (v600List.map fun y => GoldenInt.ofInt (P.coeff i) * y.x0 ^ i).sum =
        GoldenInt.ofInt (120 * (P.coeff i * su2HaarMoment i)) := by
      intro i hi
      have hilt : i ∈ Finset.range 12 := Finset.mem_range.mpr (by
        have := Finset.mem_range.mp hi; omega)
      rw [golden_list_sum_smul, v600_power_sums_upto_12.1 i hilt]
      ext
      · simp [GoldenInt.ofInt]; ring
      · simp [GoldenInt.ofInt]
    rw [Finset.sum_congr rfl hterm, Finset.mul_sum]
    have hsum_ofInt : ∀ (s : Finset ℕ) (f : ℕ → ℤ),
        (∑ i ∈ s, GoldenInt.ofInt (f i)) = GoldenInt.ofInt (∑ i ∈ s, f i) := by
      intro s f; classical
      induction s using Finset.induction_on with
      | empty => rfl
      | insert a s ha ih =>
        rw [Finset.sum_insert ha, Finset.sum_insert ha, ih]
        ext <;> simp [GoldenInt.ofInt]
    exact hsum_ofInt _ _
  refine ⟨?_, hpoly_eq, ?_, ?_, ?_⟩
  · refine ⟨?_, ?_, ?_⟩
    · intro x
      simp only [su2CharG]
      ext <;> simp [GoldenInt.ofInt] <;> ring
    · rw [v600_class_sum (fun x => su2CharG 4 x * su2CharG 4 x)]; decide
    · rw [v600_class_sum (fun x => su2CharG 4 (x * x - GoldenInt.ofInt 2))]; decide
  · intro twoSpins hsum
    let P : Polynomial ℤ := (twoSpins.map su2CharPoly).prod
    have hP_deg : P.natDegree ≤ twoSpins.sum := by
      have haux : ∀ l : List ℕ, (l.map su2CharPoly).prod.natDegree ≤ l.sum := by
        intro l; induction l with
        | nil => simp
        | cons a as ih =>
          simp only [List.map_cons, List.prod_cons, List.sum_cons]
          exact le_trans (Polynomial.natDegree_mul_le)
            (Nat.add_le_add (su2CharPoly_natDegree_le a) ih)
      exact haux twoSpins
    have hP_eval : ∀ x : GoldenInt,
        (twoSpins.map fun tj => su2CharG tj x).prod =
        ∑ i ∈ Finset.range (P.natDegree + 1), GoldenInt.ofInt (P.coeff i) * x ^ i := by
      intro x
      let f : ℤ →+* GoldenInt :=
        { toFun := GoldenInt.ofInt
          map_one' := rfl
          map_mul' := fun a b => by ext <;> simp [GoldenInt.ofInt]
          map_zero' := rfl
          map_add' := fun a b => by ext <;> simp [GoldenInt.ofInt] }
      have heval : ∀ Q : Polynomial ℤ,
          (∑ i ∈ Finset.range (Q.natDegree + 1), GoldenInt.ofInt (Q.coeff i) * x ^ i) =
          Polynomial.eval₂ f x Q := fun Q => by rw [Polynomial.eval₂_eq_sum_range]; rfl
      rw [heval]
      have hprod : ∀ l : List ℕ,
          (l.map fun tj => su2CharG tj x).prod =
          Polynomial.eval₂ f x (l.map su2CharPoly).prod := by
        intro l; induction l with
        | nil => simp
        | cons a as ih =>
          simp only [List.map_cons, List.prod_cons, Polynomial.eval₂_mul, ih]
          congr 1
          rw [← heval, su2CharPoly_eval_eq]
      exact hprod twoSpins
    have hvs : vertexSum2I twoSpins = sum2IPoly P := by
      simp only [vertexSum2I, sum2IPoly]
      congr 1
      exact List.map_congr_left fun y _ => hP_eval y.x0
    rw [hvs]
    exact hpoly_eq P (le_trans hP_deg hsum)
  · refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
    · rw [vertexSum2I_eq_class_sum]
      decide
  · refine ⟨?_, ?_, ?_, by decide, ?_, ?_, ?_, ?_⟩
    · rw [v600_class_sum (fun x => su2CharG 8 x * su2CharG 4 x)]; decide
    · rw [v600_class_sum (fun x => su2CharG 6 x * su2CharG 4 x)]; decide
    · rw [v600_class_sum (fun x => (su2CharG 8 x - su2CharG 4 x) *
        (su2CharG 8 x - su2CharG 4 x))]; decide
    · rw [vertexSum2I_eq_class_sum]; decide
    · -- Compute exact SU(2) Haar integral for (2, 2, 2)
      have hP : ([4, 4, 4].map su2CharPoly).prod =
          Polynomial.X ^ 12 - 9 * Polynomial.X ^ 10 + 30 * Polynomial.X ^ 8 -
            45 * Polynomial.X ^ 6 + 30 * Polynomial.X ^ 4 - 9 * Polynomial.X ^ 2 + 1 := by
        simp [su2CharPoly]; ring
      rw [hP]
      have hdeg : (Polynomial.X ^ 12 - 9 * Polynomial.X ^ 10 + 30 * Polynomial.X ^ 8 -
            45 * Polynomial.X ^ 6 + 30 * Polynomial.X ^ 4 - 9 * Polynomial.X ^ 2 +
            (1 : Polynomial ℤ)).natDegree = 12 := by
        compute_degree!
      simp only [su2HaarEval, hdeg]
      simp [Finset.sum_range_succ, su2HaarMoment, Polynomial.coeff_X_pow, Polynomial.coeff_one]
    · rw [vertexSum2I_eq_class_sum]; decide
    · -- Compute exact SU(2) Haar integral for (2, 2, 1, 1)
      have hP : ([4, 4, 2, 2].map su2CharPoly).prod =
          Polynomial.X ^ 12 - 8 * Polynomial.X ^ 10 + 24 * Polynomial.X ^ 8 -
            34 * Polynomial.X ^ 6 + 24 * Polynomial.X ^ 4 - 8 * Polynomial.X ^ 2 + 1 := by
        simp [su2CharPoly]; ring
      rw [hP]
      have hdeg : (Polynomial.X ^ 12 - 8 * Polynomial.X ^ 10 + 24 * Polynomial.X ^ 8 -
            34 * Polynomial.X ^ 6 + 24 * Polynomial.X ^ 4 - 8 * Polynomial.X ^ 2 +
            (1 : Polynomial ℤ)).natDegree = 12 := by
        compute_degree!
      simp only [su2HaarEval, hdeg]
      simp [Finset.sum_range_succ, su2HaarMoment, Polynomial.coeff_X_pow, Polynomial.coeff_one]

end GravitonIntertwiners

/-!
## Section 4: Route I — `4D` Complex Self-Dual Palatini--Regge Action & Einstein--Cartan Equation
(Definition 3.1; Theorem 3.2)
-/

/-- Lorentz boost generators `K_k = (1/2) σ_k` and rotation generators `J_k = -(i/2) σ_k`
in the complexified spinor algebra `M₂(ℂ)`. -/
noncomputable def boostGen : Fin 3 → Matrix (Fin 2) (Fin 2) ℂ
  | 0 => (1 / 2 : ℂ) • sigma1
  | 1 => (1 / 2 : ℂ) • sigma2
  | 2 => (1 / 2 : ℂ) • sigma3

noncomputable def rotGen : Fin 3 → Matrix (Fin 2) (Fin 2) ℂ
  | 0 => (-Complex.I / 2 : ℂ) • sigma1
  | 1 => (-Complex.I / 2 : ℂ) • sigma2
  | 2 => (-Complex.I / 2 : ℂ) • sigma3

/-- Infeld--van der Waerden orthonormal basis `X_0 = X̄_0 = ε I₂`, `X_k = -X̄_k = ε σ_k`. -/
def ivdwX (ε : ℝ) : Fin 4 → Matrix (Fin 2) (Fin 2) ℂ
  | 0 => (ε : ℂ) • (1 : Matrix (Fin 2) (Fin 2) ℂ)
  | 1 => (ε : ℂ) • sigma1
  | 2 => (ε : ℂ) • sigma2
  | 3 => (ε : ℂ) • sigma3

def ivdwXBar (ε : ℝ) : Fin 4 → Matrix (Fin 2) (Fin 2) ℂ
  | 0 => (ε : ℂ) • (1 : Matrix (Fin 2) (Fin 2) ℂ)
  | 1 => (-(ε : ℂ)) • sigma1
  | 2 => (-(ε : ℂ)) • sigma2
  | 3 => (-(ε : ℂ)) • sigma3

/-- `4D` coordinate-plane self-dual Plebanski bivector `Σ_{ab} = (1/4)(X_a X̄_b - X_b X̄_a)`. -/
noncomputable def selfDualSigma4D (ε : ℝ) (a b : Fin 4) : Matrix (Fin 2) (Fin 2) ℂ :=
  (1 / 4 : ℂ) • (ivdwX ε a * ivdwXBar ε b - ivdwX ε b * ivdwXBar ε a)

/-- Minkowski metric diagonal `η_{aa} = diag(+1, -1, -1, -1)`. -/
def minkEtaDiag : Fin 4 → ℝ
  | 0 => 1
  | 1 => -1
  | 2 => -1
  | 3 => -1

/-- Lorentzian Ricci scalar `R_Ricci = η^{ac} η^{bd} R_{abcd}` in an orthonormal frame. -/
def ricciScalar4D (R : Fin 4 → Fin 4 → Fin 4 → Fin 4 → ℝ) : ℝ :=
  ∑ a : Fin 4, ∑ b : Fin 4, minkEtaDiag a * minkEtaDiag b * R a b a b

/-- Holst pseudoscalar `I_Holst = (1/4) ε^{abcd} R_{abcd}` (summed explicitly over the 6
unordered disjoint pair splits for any curvature tensor antisymmetric in `(a,b)` and `(c,d)`). -/
def holstInvariant4D (R : Fin 4 → Fin 4 → Fin 4 → Fin 4 → ℝ) : ℝ :=
  R 0 1 2 3 + R 0 2 3 1 + R 0 3 1 2 + R 2 3 0 1 + R 3 1 0 2 + R 1 2 0 3

/-- Boost curvature vector `η_{ab}^k = -R_{ab0k}` and rotation curvature vector
`θ_{ab}^k = (1/2) ε^{kjl} R_{abjl}` associated to a Lorentzian curvature tensor `R_{abcd}`. -/
def curvBoostVec (R : Fin 4 → Fin 4 → Fin 4 → Fin 4 → ℝ) (a b : Fin 4) : Fin 3 → ℝ
  | 0 => -R a b 0 1
  | 1 => -R a b 0 2
  | 2 => -R a b 0 3

noncomputable def curvRotVec (R : Fin 4 → Fin 4 → Fin 4 → Fin 4 → ℝ) (a b : Fin 4) : Fin 3 → ℝ
  | 0 => (1 / 2) * (R a b 2 3 - R a b 3 2)
  | 1 => (1 / 2) * (R a b 3 1 - R a b 1 3)
  | 2 => (1 / 2) * (R a b 1 2 - R a b 2 1)

/-- Linearized self-dual holonomy `U_{ab}^+ - (U_{ab}^+)^{-1} = ε² (η⃗_{ab} - i θ⃗_{ab}) · σ⃗`. -/
noncomputable def selfDualHolonomyLin (ε : ℝ) (R : Fin 4 → Fin 4 → Fin 4 → Fin 4 → ℝ) (a b : Fin 4) :
    Matrix (Fin 2) (Fin 2) ℂ :=
  ((ε ^ 2 : ℝ) : ℂ) •
    (pauliDotR (curvBoostVec R a b) - Complex.I • pauliDotR (curvRotVec R a b))

/-- **Paper VI, Theorem 3.2 (Nonlinear Einstein--Cartan Field Equations from `4D` Self-Dual Variation):**
1. **Complexified `SL(2, ℂ)` Lorentz Lie algebra:** `2 ω₃ + 1 = i√3` generates `i` inside
   `ℂ[2I × ℤ₃]`, and `[K_i, K_j] = -ε_{ijk} J_k`, `[J_i, J_j] = ε_{ijk} J_k`, `[J_i, K_j] = ε_{ijk} K_k`.
2. **Exact Infeld--van der Waerden bivectors:**
   `Σ_{0k} = -(ε²/2) σ_k` and `Σ_{12} = -(iε²/2) σ_3`, `Σ_{13} = +(iε²/2) σ_2`, `Σ_{23} = -(iε²/2) σ_1`.
3. **Exact `6`-plane Lorentzian Ricci & Holst decomposition (Eq. 11):** For EVERY curvature
   tensor `R_{abcd}` antisymmetric in `(a,b)` and `(c,d)` (with or without torsion!),
   summing `-Tr(Σ_{ab} · (U_{ab}^+ - (U_{ab}^+)^{-1})_lin)` over the six oriented coordinate
   `2`-planes `a < b` yields identically:
   `ε⁴ ((1/2) R_Ricci - i I_Holst)`.
   Moreover, if `R` is torsion-free (pair symmetry `R_{abcd} = R_{cdab}` and algebraic first
   Bianchi identity `R_{0123} + R_{0231} + R_{0312} = 0`), then `I_Holst = 0` identically.
4. **Frame variation → nonlinear Einstein--Cartan equation (Eq. 13):** If symmetric tensors
   `G, g, T : Fin 4 → Fin 4 → ℝ` satisfy the stationary Palatini--Schläfli variational condition
   `∑_{μ,ν} (-(1/(8π G₀)) (G_{μν} + Λ g_{μν}) + T_{μν}) δg_{μν} = 0` for all symmetric
   variations `δg_{μν}`, then `G_{μν} + Λ g_{μν} = 8π G₀ T_{μν}` for all `μ, ν`. -/
theorem thm_3_2_nonlinear_einstein_selfdual_action :
    -- (1) Complexified spinor algebra & Lorentz commutators
    ((2 * DiscretePhysics.Paper4.omega3 + 1 = Complex.I * (Real.sqrt 3 : ℂ)) ∧
      (boostGen 0 * boostGen 1 - boostGen 1 * boostGen 0 = -rotGen 2) ∧
      (boostGen 1 * boostGen 2 - boostGen 2 * boostGen 1 = -rotGen 0) ∧
      (boostGen 2 * boostGen 0 - boostGen 0 * boostGen 2 = -rotGen 1) ∧
      (rotGen 0 * rotGen 1 - rotGen 1 * rotGen 0 = rotGen 2) ∧
      (rotGen 1 * rotGen 2 - rotGen 2 * rotGen 1 = rotGen 0) ∧
      (rotGen 2 * rotGen 0 - rotGen 0 * rotGen 2 = rotGen 1) ∧
      (rotGen 0 * boostGen 1 - boostGen 1 * rotGen 0 = boostGen 2)) ∧
    -- (2) Exact Infeld-van der Waerden bivectors
    (∀ ε : ℝ,
      selfDualSigma4D ε 0 1 = (-(ε ^ 2 / 2 : ℝ) : ℂ) • sigma1 ∧
      selfDualSigma4D ε 0 2 = (-(ε ^ 2 / 2 : ℝ) : ℂ) • sigma2 ∧
      selfDualSigma4D ε 0 3 = (-(ε ^ 2 / 2 : ℝ) : ℂ) • sigma3 ∧
      selfDualSigma4D ε 1 2 = (-Complex.I * ((ε ^ 2 / 2 : ℝ) : ℂ)) • sigma3 ∧
      selfDualSigma4D ε 1 3 = (Complex.I * ((ε ^ 2 / 2 : ℝ) : ℂ)) • sigma2 ∧
      selfDualSigma4D ε 2 3 = (-Complex.I * ((ε ^ 2 / 2 : ℝ) : ℂ)) • sigma1) ∧
    -- (3) Exact 6-plane Ricci + Holst decomposition Eq. (11) (valid with or without torsion!)
    (∀ (ε : ℝ) (R : Fin 4 → Fin 4 → Fin 4 → Fin 4 → ℝ),
      (∀ a b c d, R b a c d = -R a b c d) →
      (∀ a b c d, R a b d c = -R a b c d) →
      let sum6 :=
        -(selfDualSigma4D ε 0 1 * selfDualHolonomyLin ε R 0 1).trace -
         (selfDualSigma4D ε 0 2 * selfDualHolonomyLin ε R 0 2).trace -
         (selfDualSigma4D ε 0 3 * selfDualHolonomyLin ε R 0 3).trace -
         (selfDualSigma4D ε 1 2 * selfDualHolonomyLin ε R 1 2).trace -
         (selfDualSigma4D ε 1 3 * selfDualHolonomyLin ε R 1 3).trace -
         (selfDualSigma4D ε 2 3 * selfDualHolonomyLin ε R 2 3).trace
      sum6 = ((ε ^ 4 : ℝ) : ℂ) *
        (((1 / 2 : ℝ) * ricciScalar4D R : ℂ) - Complex.I * (holstInvariant4D R : ℂ)) ∧
      ((∀ a b c d, R c d a b = R a b c d) →
        R 0 1 2 3 + R 0 2 3 1 + R 0 3 1 2 = 0 →
        holstInvariant4D R = 0)) ∧
    -- (4) Frame variation -> nonlinear Einstein-Cartan field equation (Eq. 13)
    (∀ (G₀ Λ : ℝ) (G g T : Fin 4 → Fin 4 → ℝ), G₀ ≠ 0 →
      (∀ μ ν, G μ ν = G ν μ) → (∀ μ ν, g μ ν = g ν μ) → (∀ μ ν, T μ ν = T ν μ) →
      (∀ δg : Fin 4 → Fin 4 → ℝ, (∀ μ ν, δg μ ν = δg ν μ) →
        (∑ μ : Fin 4, ∑ ν : Fin 4,
          (-(1 / (8 * Real.pi * G₀)) * (G μ ν + Λ * g μ ν) + T μ ν) * δg μ ν) = 0) →
      ∀ μ ν : Fin 4, G μ ν + Λ * g μ ν = 8 * Real.pi * G₀ * T μ ν) := by
  have hsigma : ∀ ε : ℝ,
      selfDualSigma4D ε 0 1 = (-(ε ^ 2 / 2 : ℝ) : ℂ) • sigma1 ∧
      selfDualSigma4D ε 0 2 = (-(ε ^ 2 / 2 : ℝ) : ℂ) • sigma2 ∧
      selfDualSigma4D ε 0 3 = (-(ε ^ 2 / 2 : ℝ) : ℂ) • sigma3 ∧
      selfDualSigma4D ε 1 2 = (-Complex.I * ((ε ^ 2 / 2 : ℝ) : ℂ)) • sigma3 ∧
      selfDualSigma4D ε 1 3 = (Complex.I * ((ε ^ 2 / 2 : ℝ) : ℂ)) • sigma2 ∧
      selfDualSigma4D ε 2 3 = (-Complex.I * ((ε ^ 2 / 2 : ℝ) : ℂ)) • sigma1 := by
    intro ε
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
    · ext i j; fin_cases i <;> fin_cases j <;>
        simp [selfDualSigma4D, ivdwX, ivdwXBar, sigma1] <;> ring
    · ext i j; fin_cases i <;> fin_cases j <;>
        simp [selfDualSigma4D, ivdwX, ivdwXBar, sigma2] <;> ring
    · ext i j; fin_cases i <;> fin_cases j <;>
        simp [selfDualSigma4D, ivdwX, ivdwXBar, sigma3] <;> ring
    · ext i j; fin_cases i <;> fin_cases j <;>
        simp [selfDualSigma4D, ivdwX, ivdwXBar, sigma1, sigma2, sigma3] <;> ring
    · ext i j; fin_cases i <;> fin_cases j <;>
        simp [selfDualSigma4D, ivdwX, ivdwXBar, sigma1, sigma2, sigma3] <;>
        (ring_nf; simp only [Complex.I_sq]; ring)
    · ext i j; fin_cases i <;> fin_cases j <;>
        simp [selfDualSigma4D, ivdwX, ivdwXBar, sigma1, sigma2, sigma3] <;> ring
  refine ⟨?_, hsigma, ?_, ?_⟩
  · refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · -- 2 ω₃ + 1 = i√3
      apply Complex.ext
      · simp only [DiscretePhysics.Paper4.omega3]
        rw [show (2 * Real.pi * Complex.I / 3 : ℂ) = ((2 * Real.pi / 3 : ℝ) : ℂ) * Complex.I by
          push_cast; ring, Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin]
        simp only [Complex.add_re, Complex.mul_re, Complex.one_re, Complex.I_re, Complex.I_im,
          Complex.ofReal_re, Complex.ofReal_im, mul_zero, sub_zero, zero_mul, add_zero,
          Complex.re_ofNat, Complex.im_ofNat]
        rw [show (2 * Real.pi / 3 : ℝ) = Real.pi - Real.pi / 3 by ring, Real.cos_pi_sub,
          Real.cos_pi_div_three]; ring
      · simp only [DiscretePhysics.Paper4.omega3]
        rw [show (2 * Real.pi * Complex.I / 3 : ℂ) = ((2 * Real.pi / 3 : ℝ) : ℂ) * Complex.I by
          push_cast; ring, Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin]
        simp only [Complex.add_im, Complex.mul_im, Complex.one_im, Complex.I_re, Complex.I_im,
          Complex.ofReal_re, Complex.ofReal_im, mul_zero, mul_one, zero_mul, add_zero, zero_add,
          Complex.im_ofNat, Complex.re_ofNat]
        rw [show (2 * Real.pi / 3 : ℝ) = Real.pi - Real.pi / 3 by ring, Real.sin_pi_sub,
          Real.sin_pi_div_three]; ring
    · ext i j; fin_cases i <;> fin_cases j <;>
        simp [boostGen, rotGen, sigma1, sigma2, sigma3] <;> ring
    · ext i j; fin_cases i <;> fin_cases j <;>
        simp [boostGen, rotGen, sigma1, sigma2, sigma3] <;> ring
    · ext i j; fin_cases i <;> fin_cases j <;>
        simp [boostGen, rotGen, sigma1, sigma2, sigma3] <;>
        (ring_nf; simp only [Complex.I_sq]; ring)
    · have hI3 : Complex.I ^ 3 = -Complex.I := by rw [pow_succ, Complex.I_sq]; ring
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [rotGen, sigma1, sigma2, sigma3] <;>
        (ring_nf; simp only [hI3]; ring)
    · have hI3 : Complex.I ^ 3 = -Complex.I := by rw [pow_succ, Complex.I_sq]; ring
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [rotGen, sigma1, sigma2, sigma3] <;>
        (ring_nf; simp only [hI3]; ring)
    · ext i j; fin_cases i <;> fin_cases j <;>
        simp [rotGen, sigma1, sigma2, sigma3] <;> ring
    · ext i j; fin_cases i <;> fin_cases j <;>
        simp [boostGen, rotGen, sigma1, sigma2, sigma3] <;>
        (ring_nf; simp only [Complex.I_sq]; ring)
  · intro ε R hanti1 hanti2 sum6
    rcases hsigma ε with ⟨hs01, hs02, hs03, hs12, hs13, hs23⟩
    have htr_s1 : ∀ v w : Fin 3 → ℝ,
        (sigma1 * (pauliDotR v - Complex.I • pauliDotR w)).trace = 2 * ((v 0 : ℂ) - Complex.I * (w 0 : ℂ)) := by
      intro v w
      simp only [pauliDotR, pauliDotC, sigma1, sigma2, sigma3, Matrix.trace, Matrix.diag,
        Matrix.mul_apply, Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, Fin.sum_univ_two,
        Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one,
        Matrix.cons_val_fin_one, smul_eq_mul, Fin.isValue]
      ring
    have htr_s2 : ∀ v w : Fin 3 → ℝ,
        (sigma2 * (pauliDotR v - Complex.I • pauliDotR w)).trace = 2 * ((v 1 : ℂ) - Complex.I * (w 1 : ℂ)) := by
      intro v w
      simp only [pauliDotR, pauliDotC, sigma1, sigma2, sigma3, Matrix.trace, Matrix.diag,
        Matrix.mul_apply, Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, Fin.sum_univ_two,
        Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one,
        Matrix.cons_val_fin_one, smul_eq_mul, Fin.isValue]
      have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
      have hI3 : Complex.I ^ 3 = -Complex.I := by linear_combination Complex.I * hI2
      linear_combination -2 * (v 1 : ℂ) * hI2 + 2 * (w 1 : ℂ) * hI3
    have htr_s3 : ∀ v w : Fin 3 → ℝ,
        (sigma3 * (pauliDotR v - Complex.I • pauliDotR w)).trace = 2 * ((v 2 : ℂ) - Complex.I * (w 2 : ℂ)) := by
      intro v w
      simp only [pauliDotR, pauliDotC, sigma1, sigma2, sigma3, Matrix.trace, Matrix.diag,
        Matrix.mul_apply, Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, Fin.sum_univ_two,
        Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one,
        Matrix.cons_val_fin_one, smul_eq_mul, Fin.isValue]
      ring
    have hdiag0 : ∀ a c d : Fin 4, R a a c d = 0 := fun a c d => by
      have h := hanti1 a a c d; linarith
    have hsym_diag : ∀ a b : Fin 4, R b a b a = R a b a b := fun a b => by
      rw [hanti1 a b b a, hanti2 a b a b, neg_neg]
    have hricci : ricciScalar4D R =
        2 * (-R 0 1 0 1 - R 0 2 0 2 - R 0 3 0 3 + R 1 2 1 2 + R 1 3 1 3 + R 2 3 2 3) := by
      simp only [ricciScalar4D, minkEtaDiag, Fin.sum_univ_four, hdiag0, mul_zero, zero_add,
        add_zero]
      have h10 := hsym_diag 0 1; have h20 := hsym_diag 0 2; have h30 := hsym_diag 0 3
      have h21 := hsym_diag 1 2; have h31 := hsym_diag 1 3; have h32 := hsym_diag 2 3
      linarith
    constructor
    · simp only [sum6, hs01, hs02, hs03, hs12, hs13, hs23, selfDualHolonomyLin,
        Matrix.smul_mul, Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul, htr_s1, htr_s2, htr_s3]
      simp only [curvBoostVec, curvRotVec, hricci, holstInvariant4D]
      have ha1 := hanti2 0 1 2 3; have ha2 := hanti2 0 2 3 1; have ha3 := hanti2 0 3 1 2
      have ha4 := hanti2 1 2 1 2; have ha5 := hanti2 1 3 1 3; have ha6 := hanti2 2 3 2 3
      have ha7 := hanti1 1 3 0 2
      have ha1c : (R 0 1 3 2 : ℂ) = -(R 0 1 2 3 : ℂ) := by exact_mod_cast ha1
      have ha2c : (R 0 2 1 3 : ℂ) = -(R 0 2 3 1 : ℂ) := by exact_mod_cast ha2
      have ha3c : (R 0 3 2 1 : ℂ) = -(R 0 3 1 2 : ℂ) := by exact_mod_cast ha3
      have ha4c : (R 1 2 2 1 : ℂ) = -(R 1 2 1 2 : ℂ) := by exact_mod_cast ha4
      have ha5c : (R 1 3 3 1 : ℂ) = -(R 1 3 1 3 : ℂ) := by exact_mod_cast ha5
      have ha6c : (R 2 3 3 2 : ℂ) = -(R 2 3 2 3 : ℂ) := by exact_mod_cast ha6
      have ha7c : (R 3 1 0 2 : ℂ) = -(R 1 3 0 2 : ℂ) := by exact_mod_cast ha7
      push_cast
      rw [ha1c, ha2c, ha3c, ha4c, ha5c, ha6c, ha7c]
      have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
      linear_combination
        -((ε : ℂ) ^ 4 * ((R 1 2 1 2 : ℂ) + (R 1 3 1 3 : ℂ) + (R 2 3 2 3 : ℂ))) * hI2
    · intro hpair hbianchi
      simp only [holstInvariant4D]
      rw [hpair 0 1 2 3, hpair 0 2 3 1, hpair 0 3 1 2]
      linarith
  · intro G₀ Λ G g T hG0 hGs hgs hTs hvar μ ν
    let δ : Fin 4 → Fin 4 → ℝ := fun a b =>
      (if a = μ ∧ b = ν then 1 else 0) + (if a = ν ∧ b = μ then 1 else 0)
    have hδs : ∀ a b, δ a b = δ b a := fun a b => by
      simp only [δ]; by_cases h1 : a = μ ∧ b = ν <;> by_cases h2 : a = ν ∧ b = μ <;>
        simp [h1, h2, and_comm] <;> ring
    have h0 := hvar δ hδs
    let E : Fin 4 → Fin 4 → ℝ := fun a b =>
      -(1 / (8 * Real.pi * G₀)) * (G a b + Λ * g a b) + T a b
    have hEs : ∀ a b, E a b = E b a := fun a b => by simp only [E, hGs a b, hgs a b, hTs a b]
    have heval : (∑ a : Fin 4, ∑ b : Fin 4, E a b * δ a b) = 2 * E μ ν := by
      have hpt : ∀ a b : Fin 4, E a b * δ a b =
          (if a = μ then (if b = ν then E a b else 0) else 0) +
          (if a = ν then (if b = μ then E a b else 0) else 0) := by
        intro a b
        simp only [δ, mul_add, mul_ite, mul_one, mul_zero, ite_and]
      simp only [hpt, Finset.sum_add_distrib, Finset.sum_ite_irrel, Finset.sum_ite_eq',
        Finset.sum_const_zero, Finset.mem_univ, ↓reduceIte, hEs ν μ]
      ring
    have hE0 : E μ ν = 0 := by linarith [heval.symm.trans h0]
    have hpiG : 8 * Real.pi * G₀ ≠ 0 := mul_ne_zero (mul_ne_zero (by norm_num) Real.pi_ne_zero) hG0
    simp only [E] at hE0
    have hmul := congrArg (fun x => (8 * Real.pi * G₀) * x) hE0
    field_simp [hpiG] at hmul
    linarith

/-!
## Section 5: Route II — Causal-Diamond Entanglement Equilibrium
(Theorem 3.3)
-/

/-- **Paper VI, Theorem 3.3 (Nonlinear Einstein Equation from Finite-Hilbert-Space Diamond Entanglement):**
1. **UV-finite area entropy upper bound:** `|G_*| = 6,298,560`, and `15.65 < ln |G_*| < 15.66`.
2. **Exact fixed-volume geodesic `3`-ball area deficit (Eq. 15):**
   Writing `V(L) = (4π/3) L³ (1 - R₃ L² / 30)` and `A(L) = 4π L² (1 - R₃ L² / 18)`, the
   fixed-volume radius shift `L = L₀(1 + R₃ L₀² / 90)` cancels the `O(R₃)` volume perturbation
   identically and yields the exact area deficit `-(4π / 30) L₀⁴ R₃ = -(4π / 15) L₀⁴ G₀₀`
   (for `R₃ = 2 G₀₀`).
3. **Exact modular Hamiltonian radial integral:**
   `2π ∫_0^{L₀} (4π) r² ((L₀² - r²) / (2 L₀)) dr = (2π (4π) / 15) L₀⁴` for all `L₀ > 0`.
4. **Traceless Einstein equation + Bianchi + conservation → full nonlinear Einstein equation (Eqs. 16–17):**
   For any `η > 0`, `R_{μν} - (1/4) R g_{μν} = (2π/η)(T_{μν} - (1/4) T g_{μν})` is algebraically
   equivalent to `G_{μν} + (1/4)(R + (2π/η) T) g_{μν} = (2π/η) T_{μν}` (where `G_{μν} = R_{μν} - (1/2) R g_{μν}`).
   Hence when `div G = 0` and `div T = 0`, `grad(R + (2π/η) T) = 0`, so setting the spacetime
   constant `Λ = (1/4)(R + (2π/η) T)` yields `G_{μν} + Λ g_{μν} = 8π G_N T_{μν}` with `G_N = 1/(4η)`. -/
theorem thm_3_3_nonlinear_einstein_entanglement :
    -- (1) Exact |G_*| order and tight ln|G_*| bounds
    (120 * 648 * 27 * 3 = 6298560 ∧
      (15.65 : ℝ) < Real.log (6298560 : ℝ) ∧ Real.log (6298560 : ℝ) < (15.66 : ℝ)) ∧
    -- (2) Fixed-volume geodesic 3-ball area deficit (O(R₃) coefficients)
    (∀ (L₀ G₀₀ : ℝ),
      let R₃ := 2 * G₀₀
      let Ω₂ := 4 * Real.pi
      -- Derivative at R₃ = 0 of V(L₀(1 + s L₀² / 90)) vanishes: 3/90 - 1/30 = 0
      ((3 : ℝ) / 90 - 1 / 30 = 0) ∧
      -- Area deficit at fixed volume: Ω₂ L₀² (2/90 - 1/18) R₃ L₀² = -(Ω₂/30) L₀⁴ R₃ = -(Ω₂/15) L₀⁴ G₀₀
      Ω₂ * L₀ ^ 2 * ((2 / 90 - 1 / 18) * R₃ * L₀ ^ 2) = -(Ω₂ / 30) * L₀ ^ 4 * R₃ ∧
      -(Ω₂ / 30) * L₀ ^ 4 * R₃ = -(Ω₂ / 15) * L₀ ^ 4 * G₀₀) ∧
    -- (3) Exact modular Hamiltonian radial integral
    (∀ L₀ : ℝ, 0 < L₀ →
      2 * Real.pi * ∫ r in (0 : ℝ)..L₀, (4 * Real.pi) * r ^ 2 * ((L₀ ^ 2 - r ^ 2) / (2 * L₀)) =
        (2 * Real.pi * (4 * Real.pi) / 15) * L₀ ^ 4) ∧
    -- (4) Traceless Einstein + Bianchi/conservation -> G_{μν} + Λ g_{μν} = 8π G_N T_{μν}
    (∀ (η R T Λ : ℝ) (Ric g Tmat : Fin 4 → Fin 4 → ℝ), η ≠ 0 →
      (∀ μ ν, Ric μ ν - (1 / 4) * R * g μ ν = (2 * Real.pi / η) * (Tmat μ ν - (1 / 4) * T * g μ ν)) →
      Λ = (1 / 4) * (R + (2 * Real.pi / η) * T) →
      let Gmat (μ ν : Fin 4) := Ric μ ν - (1 / 2) * R * g μ ν
      let G_N := 1 / (4 * η)
      ∀ μ ν : Fin 4, Gmat μ ν + Λ * g μ ν = 8 * Real.pi * G_N * Tmat μ ν) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · refine ⟨by norm_num, ?_, ?_⟩
    · have h2_gt : (0.6931471803 : ℝ) < Real.log 2 := Real.log_two_gt_d9
      have hpow_lo : (2 : ℝ) ^ 271 < (6298560 : ℝ) ^ 12 := by
        have hsplit : (2 : ℝ) ^ 271 = (2 : ℝ) ^ 135 * (2 : ℝ) ^ 136 := by rw [← pow_add]
        rw [hsplit]; norm_num
      have hlog_lo : (271 : ℝ) * Real.log 2 < 12 * Real.log (6298560 : ℝ) := by
        have h := Real.log_lt_log (by positivity) hpow_lo
        simpa [Real.log_pow] using h
      linarith
    · have h2_lt : Real.log 2 < (0.6931471808 : ℝ) := Real.log_two_lt_d9
      have hpow_hi : (6298560 : ℝ) ^ 17 < (2 : ℝ) ^ 384 := by
        have hsplit : (2 : ℝ) ^ 384 = (2 : ℝ) ^ 192 * (2 : ℝ) ^ 192 := by rw [← pow_add]
        rw [hsplit]; norm_num
      have hlog_hi : 17 * Real.log (6298560 : ℝ) < (384 : ℝ) * Real.log 2 := by
        have h := Real.log_lt_log (by positivity) hpow_hi
        simpa [Real.log_pow] using h
      linarith
  · intro L₀ G₀₀ R₃ Ω₂
    refine ⟨by norm_num, ?_, ?_⟩ <;> simp only [R₃, Ω₂] <;> ring
  · intro L₀ hL₀
    have hsplit : ∀ r : ℝ, (4 * Real.pi) * r ^ 2 * ((L₀ ^ 2 - r ^ 2) / (2 * L₀)) =
        (2 * Real.pi * L₀) * r ^ 2 - (2 * Real.pi / L₀) * r ^ 4 := fun r => by
      field_simp [ne_of_gt hL₀]; ring
    simp only [hsplit]
    have hint := intervalIntegral.integral_sub (μ := MeasureTheory.volume) (a := (0 : ℝ)) (b := L₀)
      (f := fun r : ℝ => (2 * Real.pi * L₀) * r ^ 2)
      (g := fun r : ℝ => (2 * Real.pi / L₀) * r ^ 4)
      ((continuous_const.mul (continuous_pow 2)).intervalIntegrable _ _)
      ((continuous_const.mul (continuous_pow 4)).intervalIntegrable _ _)
    rw [hint, intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul,
        integral_pow, integral_pow]
    field_simp [ne_of_gt hL₀]
    ring
  · intro η R T Λ Ric g Tmat hη htraceless hΛ Gmat G_N μ ν
    have h := htraceless μ ν
    simp only [Gmat, G_N, hΛ]
    field_simp [hη] at h ⊢
    linarith

/-!
## Section 6: Weak-Field `5`-Design Potential Isotropy & Einstein Null-Ray Deflection
(Theorem 3.4)
-/

/-- Weak-field eikonal optical refractive index `n(Φ) = √((1 - 2Φ)/(1 + 2Φ))`. -/
noncomputable def opticalIndex (Φ : ℝ) : ℝ :=
  Real.sqrt ((1 - 2 * Φ) / (1 + 2 * Φ))

/-- **Paper VI, Theorem 3.4 (`5`-Design Gravitational Potential Isotropy and Weak-Field Null Deflection):**
1. **Vanishing `ℓ = 2, 4` gravitational anisotropy (Eq. 19):** On every non-central `2I` shell
   `C ∈ {12_a, 12_c, 20_a, 20_b, 12_b, 12_d, 30_a}`, the `O(|k|⁴)` expansion of the normalized
   discrete Laplacian symbol `λ_S(k⃗) = (6/|S|) ∑_{n̂ ∈ S} (cos(k⃗·n̂) - 1)` is strictly isotropic:
   `λ_S^{(4)}(k⃗) = -|k⃗|² + (1/20) |k⃗|⁴`,
   whereas on the `6`-neighbor cubic shell it equals `-|k⃗|² + (1/12)(k₀⁴ + k₁⁴ + k₂⁴)`.
2. **Weak-field optical index linearization:** `HasDerivAt opticalIndex (-2) 0` and
   `opticalIndex 0 = 1` (so `n(Φ) = 1 - 2Φ + o(Φ)`).
3. **Exact Einstein null-ray deflection (Eq. 21, `γ_PPN = 1`):** For every `G₀, M, b, Z` with
   `b > 0` and `Z ≥ 0`,
   `∫_{-Z}^Z (2 G₀ M b) / (b² + z²)^{3/2} dz = (4 G₀ M / b) · Z / √(b² + Z²)`,
   and as `Z → ∞` this tends to `4 G₀ M / b` (twice the Newtonian deflection `2 G₀ M / b`). -/
theorem thm_3_4_weak_field_isotropy_and_lensing :
    -- (1) Exact O(|k|^4) Laplacian Fourier symbol isotropy on all 7 non-central 2I shells vs. cubic
    ((∀ p ∈ [ (DiscretePhysics.Paper3.class12a, (⟨3, -1⟩ : DiscretePhysics.Paper2.GoldenInt)),
              (DiscretePhysics.Paper3.class12c, (⟨3, -1⟩ : DiscretePhysics.Paper2.GoldenInt)),
              (DiscretePhysics.Paper3.class20a, DiscretePhysics.Paper2.GoldenInt.ofInt 3),
              (DiscretePhysics.Paper3.class20b, DiscretePhysics.Paper2.GoldenInt.ofInt 3),
              (DiscretePhysics.Paper3.class12b, (⟨2, 1⟩ : DiscretePhysics.Paper2.GoldenInt)),
              (DiscretePhysics.Paper3.class12d, (⟨2, 1⟩ : DiscretePhysics.Paper2.GoldenInt)),
              (DiscretePhysics.Paper3.class30a, DiscretePhysics.Paper2.GoldenInt.ofInt 4) ],
        let C := p.1
        let nhat := DiscretePhysics.Paper3.unitDirOfShell p.2
        let kdot (k : Fin 3 → ℝ) (y : DiscretePhysics.Paper2.Vec4G) : ℝ :=
          k 0 * nhat y 0 + k 1 * nhat y 1 + k 2 * nhat y 2
        let knorm2 (k : Fin 3 → ℝ) : ℝ := k 0 ^ 2 + k 1 ^ 2 + k 2 ^ 2
        ∀ k : Fin 3 → ℝ,
          ((6 : ℝ) / (C.length : ℝ)) * (C.map fun y =>
            -(1 / 2 : ℝ) * (kdot k y) ^ 2 + (1 / 24 : ℝ) * (kdot k y) ^ 4).sum =
          -knorm2 k + (1 / 20 : ℝ) * (knorm2 k) ^ 2) ∧
      (∀ k : Fin 3 → ℝ,
        ((6 : ℝ) / 6) * (DiscretePhysics.Paper3.cubicAxes3D.map fun v =>
          let u := k 0 * v 0 + k 1 * v 1 + k 2 * v 2;
          -(1 / 2 : ℝ) * u ^ 2 + (1 / 24 : ℝ) * u ^ 4).sum =
        -(k 0 ^ 2 + k 1 ^ 2 + k 2 ^ 2) + (1 / 12 : ℝ) * (k 0 ^ 4 + k 1 ^ 4 + k 2 ^ 4))) ∧
    -- (2) Optical index n(Φ) = 1 - 2Φ + o(Φ)
    (opticalIndex 0 = 1 ∧ HasDerivAt opticalIndex (-2) 0) ∧
    -- (3) Exact Einstein null-ray deflection integral & Z → ∞ limit (Eq. 21)
    (∀ (G₀ M b : ℝ), 0 < b →
      (∀ Z : ℝ, 0 ≤ Z →
        ∫ z in (-Z)..Z, (2 * G₀ * M * b) / ((b ^ 2 + z ^ 2) * Real.sqrt (b ^ 2 + z ^ 2)) =
          (4 * G₀ * M / b) * (Z / Real.sqrt (b ^ 2 + Z ^ 2))) ∧
      Filter.Tendsto (fun Z : ℝ => (4 * G₀ * M / b) * (Z / Real.sqrt (b ^ 2 + Z ^ 2)))
        Filter.atTop (nhds (4 * G₀ * M / b))) := by
  refine ⟨?_, ?_, ?_⟩
  · constructor
    · intro p hp C nhat kdot knorm2 k
      have h5 := (DiscretePhysics.Paper5.cor_3_3_and_prop_3_4_spherical_5design_quadrature_and_dispersion.1 p hp).2.2 k
      have hlen_ne : (C.length : ℝ) ≠ 0 := by
        simp only [List.mem_cons, List.not_mem_nil, or_false] at hp
        rcases hp with rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
          exact Nat.cast_ne_zero.mpr (by decide)
      -- Note (1 - u²/2 + u⁴/24) = 1 + (-u²/2 + u⁴/24)
      have hsum_add : ∀ (L : List DiscretePhysics.Paper2.Vec4G)
          (f g : DiscretePhysics.Paper2.Vec4G → ℝ),
          (L.map fun y => f y + g y).sum = (L.map f).sum + (L.map g).sum := by
        intro L f g; induction L with
        | nil => simp
        | cons x xs ih => simp [ih]; ring
      have hsum_one : (C.map fun _ => (1 : ℝ)).sum = (C.length : ℝ) := by
        induction C with
        | nil => simp
        | cons _ _ _ => simp [add_comm]
      have hsplit : (C.map fun y => 1 - (1 / 2 : ℝ) * (kdot k y) ^ 2 +
          (1 / 24 : ℝ) * (kdot k y) ^ 4).sum =
          (C.length : ℝ) + (C.map fun y => -(1 / 2 : ℝ) * (kdot k y) ^ 2 +
            (1 / 24 : ℝ) * (kdot k y) ^ 4).sum := by
        have hpt : ∀ y : DiscretePhysics.Paper2.Vec4G,
            1 - (1 / 2 : ℝ) * (kdot k y) ^ 2 + (1 / 24 : ℝ) * (kdot k y) ^ 4 =
            (1 : ℝ) + (-(1 / 2 : ℝ) * (kdot k y) ^ 2 + (1 / 24 : ℝ) * (kdot k y) ^ 4) :=
          fun y => by ring
        simp only [hpt]
        rw [hsum_add C (fun _ => (1 : ℝ))
          (fun y => -(1 / 2 : ℝ) * (kdot k y) ^ 2 + (1 / 24 : ℝ) * (kdot k y) ^ 4), hsum_one]
      change (1 / (C.length : ℝ)) * (C.map fun y => 1 - (1 / 2 : ℝ) * (kdot k y) ^ 2 +
          (1 / 24 : ℝ) * (kdot k y) ^ 4).sum =
          1 - (1 / 6 : ℝ) * knorm2 k + (1 / 120 : ℝ) * (knorm2 k) ^ 2 at h5
      rw [hsplit] at h5
      field_simp [hlen_ne] at h5 ⊢
      linarith
    · intro k
      simp [DiscretePhysics.Paper3.cubicAxes3D]; ring
  · constructor
    · simp [opticalIndex]
    · unfold opticalIndex
      have hf : HasDerivAt (fun Φ : ℝ => (1 - 2 * Φ) / (1 + 2 * Φ)) (-4) 0 := by
        have hnum : HasDerivAt (fun Φ : ℝ => 1 - 2 * Φ) (-2) 0 := by
          have h := ((hasDerivAt_id' (0 : ℝ)).const_mul 2).const_sub (1 : ℝ)
          convert h using 1; norm_num
        have hden : HasDerivAt (fun Φ : ℝ => 1 + 2 * Φ) 2 0 := by
          have h := ((hasDerivAt_id' (0 : ℝ)).const_mul 2).const_add (1 : ℝ)
          convert h using 1; norm_num
        have hq := hnum.div hden (by norm_num)
        convert hq using 1
        norm_num
      have hsq := hf.sqrt (by norm_num : ((1 - 2 * (0 : ℝ)) / (1 + 2 * 0)) ≠ 0)
      convert hsq using 1
      norm_num
  · intro G₀ M b hb
    constructor
    · intro Z _hZ
      -- Exact antiderivative: d/dz [ (2 G₀ M / b) * (z / √(b² + z²)) ] = 2 G₀ M b / ((b² + z²) √(b² + z²))
      let F : ℝ → ℝ := fun z => (2 * G₀ * M / b) * (z / Real.sqrt (b ^ 2 + z ^ 2))
      have hderiv : ∀ z : ℝ, HasDerivAt F
          ((2 * G₀ * M * b) / ((b ^ 2 + z ^ 2) * Real.sqrt (b ^ 2 + z ^ 2))) z := by
        intro z
        have hpos : 0 < b ^ 2 + z ^ 2 := by positivity
        have hsq_pos : 0 < Real.sqrt (b ^ 2 + z ^ 2) := Real.sqrt_pos.mpr hpos
        have hinner : HasDerivAt (fun t : ℝ => b ^ 2 + t ^ 2) (2 * z) z := by
          have h := (hasDerivAt_pow 2 z).const_add (b ^ 2)
          convert h using 1; ring
        have hrt : HasDerivAt (fun t : ℝ => Real.sqrt (b ^ 2 + t ^ 2))
            (2 * z / (2 * Real.sqrt (b ^ 2 + z ^ 2))) z :=
          hinner.sqrt (ne_of_gt hpos)
        have hquot : HasDerivAt (fun t : ℝ => t / Real.sqrt (b ^ 2 + t ^ 2))
            ((1 * Real.sqrt (b ^ 2 + z ^ 2) - z * (2 * z / (2 * Real.sqrt (b ^ 2 + z ^ 2)))) /
              (Real.sqrt (b ^ 2 + z ^ 2)) ^ 2) z :=
          (hasDerivAt_id z).div hrt (ne_of_gt hsq_pos)
        have hF := hquot.const_mul (2 * G₀ * M / b)
        convert hF using 1
        have hsq : Real.sqrt (b ^ 2 + z ^ 2) ^ 2 = b ^ 2 + z ^ 2 := Real.sq_sqrt (le_of_lt hpos)
        rw [hsq]
        field_simp [ne_of_gt hb, ne_of_gt hpos, ne_of_gt hsq_pos]
        rw [hsq]; ring
      have hcont : Continuous (fun z : ℝ =>
          (2 * G₀ * M * b) / ((b ^ 2 + z ^ 2) * Real.sqrt (b ^ 2 + z ^ 2))) := by
        apply Continuous.div continuous_const
        · exact (continuous_const.add (continuous_pow 2)).mul
            ((continuous_const.add (continuous_pow 2)).sqrt)
        · intro z; exact ne_of_gt (mul_pos (by positivity) (Real.sqrt_pos.mpr (by positivity)))
      rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun z _ => hderiv z)
            (hcont.intervalIntegrable _ _)]
      simp only [F, neg_sq]
      ring
    · -- Limit as Z → ∞: Z / √(b² + Z²) = 1 / √(b²/Z² + 1) → 1
      have hlim1 : Filter.Tendsto (fun Z : ℝ => Z / Real.sqrt (b ^ 2 + Z ^ 2))
          Filter.atTop (nhds 1) := by
        have hinv : Filter.Tendsto (fun Z : ℝ => b ^ 2 * (Z ^ 2)⁻¹ + 1)
            Filter.atTop (nhds (b ^ 2 * 0 + 1)) :=
          ((Filter.tendsto_pow_atTop (by norm_num : 2 ≠ 0)).inv_tendsto_atTop.const_mul (b ^ 2)).add
            tendsto_const_nhds
        simp only [mul_zero, zero_add] at hinv
        have hrt : Filter.Tendsto (fun Z : ℝ => (Real.sqrt (b ^ 2 * (Z ^ 2)⁻¹ + 1))⁻¹)
            Filter.atTop (nhds ((Real.sqrt 1)⁻¹)) :=
          (hinv.sqrt).inv₀ (by norm_num)
        simp only [Real.sqrt_one, inv_one] at hrt
        refine hrt.congr' ?_
        filter_upwards [Filter.eventually_gt_atTop (0 : ℝ)] with Z hZ
        have hpos : 0 < b ^ 2 + Z ^ 2 := by positivity
        have hrew : b ^ 2 + Z ^ 2 = Z ^ 2 * (b ^ 2 * (Z ^ 2)⁻¹ + 1) := by
          field_simp [ne_of_gt hZ]
        rw [hrew, Real.sqrt_mul (sq_nonneg Z), Real.sqrt_sq (le_of_lt hZ)]
        field_simp [ne_of_gt hZ, ne_of_gt (Real.sqrt_pos.mpr (by positivity : 0 < b ^ 2 * (Z ^ 2)⁻¹ + 1))]
      simpa using hlim1.const_mul (4 * G₀ * M / b)

/-!
## Section 7: Analytical Peierls Free-Energy Bound vs. Kleitman--Rothschild Posets
(Theorem 3.5; Table 4)
-/

/-- Analytical Peierls free-energy gap lower bound (Eq. 23):
`ΔF(α, N) = ((α - ln 2) / 4) N² - (4 α + (3/2) ln 2) N`. -/
noncomputable def peierlsGap (α N : ℝ) : ℝ :=
  ((α - Real.log 2) / 4) * N ^ 2 - (4 * α + (3 / 2) * Real.log 2) * N

/-- Exact analytical Peierls crossover threshold `N₀(α) = 4(4α + (3/2) ln 2) / (α - ln 2)`. -/
noncomputable def peierlsThreshold (α : ℝ) : ℝ :=
  4 * (4 * α + (3 / 2) * Real.log 2) / (α - Real.log 2)

/-- **Paper VI, Theorem 3.5 (Analytical Peierls Free-Energy Bound Against Three-Layer Posets):**
1. **Super-exponential suppression above `N₀(α)` (Eq. 23):** For every `α > ln 2`,
   - `ΔF(α, N) = ((α - ln 2)/4) · N · (N - N₀(α))`,
   - `ΔF(α, N) > 0` for all `N > N₀(α)`,
   - `ΔF(α, N) → +∞` and `exp(-ΔF(α, N)) → 0` as `N → ∞`.
2. **Concrete `G_*` excess-link penalties (Table 4):**
   - Kirchhoff `α_K = ln 81`: `6.33 ln 2 < α_K < 6.34 ln 2`, `20.11 < N₀(α_K) < 20.13`, `ΔF(α_K, 32) > 351`.
   - `2I` trace gap `α_curv = 18.4615384615 * (1 - φ/2)`: `5.08 ln 2 < α_curv < 5.09 ln 2`,
     `21.37 < N₀(α_curv) < 21.39`, `ΔF(α_curv, 32) > 240`.
   - Conservative `α = 1`: `1 > ln 2`, `65.6 < N₀(1) < 65.8`, `ΔF(1, 80) > 87`.
3. **Necessity of quadratic `O(N²)` penalties:** For every linear constant `C : ℝ`,
   `C N - (ln 2 / 4) N² → -∞` as `N → ∞`. -/
theorem thm_3_5_peierls_kr_bound :
    -- (1) General Peierls positivity and super-exponential suppression for all α > ln 2
    (∀ α : ℝ, Real.log 2 < α →
      (∀ N : ℝ, peierlsGap α N = ((α - Real.log 2) / 4) * N * (N - peierlsThreshold α)) ∧
      (∀ N : ℝ, peierlsThreshold α < N → 0 < peierlsGap α N ∧ Real.exp (-peierlsGap α N) < 1) ∧
      Filter.Tendsto (fun N : ℝ => peierlsGap α N) Filter.atTop Filter.atTop ∧
      Filter.Tendsto (fun N : ℝ => Real.exp (-peierlsGap α N)) Filter.atTop (nhds 0)) ∧
    -- (2) Concrete G_* Kirchhoff, 2I trace-gap, and conservative α = 1 bounds
    (let αK := Real.log 81
     let αcurv := (18.4615384615 : ℝ) * (1 - DiscretePhysics.Paper2.phi / 2)
     (6.33 * Real.log 2 < αK ∧ αK < 6.34 * Real.log 2 ∧
       20.11 < peierlsThreshold αK ∧ peierlsThreshold αK < 20.13 ∧
       351 < peierlsGap αK 32) ∧
     (5.08 * Real.log 2 < αcurv ∧ αcurv < 5.09 * Real.log 2 ∧
       21.37 < peierlsThreshold αcurv ∧ peierlsThreshold αcurv < 21.39 ∧
       240 < peierlsGap αcurv 32) ∧
     (Real.log 2 < (1 : ℝ) ∧
       65.6 < peierlsThreshold 1 ∧ peierlsThreshold 1 < 65.8 ∧
       87 < peierlsGap 1 80)) ∧
    -- (3) Purely O(N) penalties cannot overcome (ln 2 / 4) N²
    (∀ C : ℝ, Filter.Tendsto (fun N : ℝ => C * N - (Real.log 2 / 4) * N ^ 2)
      Filter.atTop Filter.atBot) := by
  have hln2_lo : (0.6931471803 : ℝ) < Real.log 2 := Real.log_two_gt_d9
  have hln2_hi : Real.log 2 < (0.6931471808 : ℝ) := Real.log_two_lt_d9
  have hln2_pos : (0 : ℝ) < Real.log 2 := by linarith
  refine ⟨?_, ?_, ?_⟩
  · intro α hα
    have hdiff : 0 < α - Real.log 2 := by linarith
    have hN0_pos : 0 < peierlsThreshold α := by
      simp only [peierlsThreshold]
      exact div_pos (by linarith) hdiff
    have hfac : ∀ N : ℝ, peierlsGap α N = ((α - Real.log 2) / 4) * N * (N - peierlsThreshold α) := by
      intro N
      simp only [peierlsGap, peierlsThreshold]
      field_simp [ne_of_gt hdiff]
    have hpos : ∀ N : ℝ, peierlsThreshold α < N →
        0 < peierlsGap α N ∧ Real.exp (-peierlsGap α N) < 1 := by
      intro N hN
      have hg : 0 < peierlsGap α N := by
        rw [hfac N]
        have hN_pos : 0 < N := lt_trans hN0_pos hN
        have hsub : 0 < N - peierlsThreshold α := by linarith
        positivity
      exact ⟨hg, Real.exp_lt_one_iff.mpr (by linarith)⟩
    have htend : Filter.Tendsto (fun N : ℝ => peierlsGap α N) Filter.atTop Filter.atTop := by
      have hrew : (fun N : ℝ => peierlsGap α N) =
          fun N => ((α - Real.log 2) / 4) * (N * (N - peierlsThreshold α)) := by
        ext N; rw [hfac N]; ring
      rw [hrew]
      have hsub : Filter.Tendsto (fun N : ℝ => N - peierlsThreshold α) Filter.atTop Filter.atTop :=
        Filter.tendsto_atTop_add_const_right _ _ Filter.tendsto_id
      exact (Filter.tendsto_id.atTop_mul_atTop₀ hsub).const_mul_atTop (by linarith)
    have hexp0 : Filter.Tendsto (fun N : ℝ => Real.exp (-peierlsGap α N)) Filter.atTop (nhds 0) :=
      Real.tendsto_exp_atBot.comp (Filter.tendsto_neg_atTop_atBot.comp htend)
    exact ⟨hfac, hpos, htend, hexp0⟩
  · intro αK αcurv
    -- Tight bounds on ln 81: 2^633 < 81^100 < 2^634 -> 6.33 ln 2 < ln 81 < 6.34 ln 2
    -- Use smaller exponents: 2^19 < 81^3 (524288 < 531441) => 19/3 = 6.3333 > 6.33!
    -- And 81^20 < 2^127? Check: 81^5 = 3486784401 vs 2^32 = 4294967296 (32/5 = 6.4);
    -- 81^25 < 2^159? 159/25 = 6.36; wait 6.33985 * 50 = 316.9925 < 317 -> 81^50 < 2^317!
    -- Wait: 317/50 = 6.34! Check 81^50 = 3^200 vs 2^317: 200 * log2(3) = 316.9925 < 317!!
    have hK_lo' : (19 / 3 : ℝ) * Real.log 2 < αK := by
      have hp : (2 : ℝ) ^ 19 < (81 : ℝ) ^ 3 := by norm_num
      have hl : (19 : ℝ) * Real.log 2 < 3 * Real.log 81 := by
        have h := Real.log_lt_log (by positivity) hp
        simpa [Real.log_pow] using h
      simp only [αK]; linarith
    have hK_lo : 6.33 * Real.log 2 < αK := by linarith
    have hK_hi : αK < 6.34 * Real.log 2 := by
      have hp : (81 : ℝ) ^ 50 < (2 : ℝ) ^ 317 := by
        have hsplit : (2 : ℝ) ^ 317 = (2 : ℝ) ^ 158 * (2 : ℝ) ^ 159 := by rw [← pow_add]
        rw [hsplit]; norm_num
      have hl : (50 : ℝ) * Real.log 81 < (317 : ℝ) * Real.log 2 := by
        have h := Real.log_lt_log (by positivity) hp
        simpa [Real.log_pow] using h
      simp only [αK]; linarith
    -- Tight bounds on φ = (1 + √5)/2: 2.2360679 < √5 < 2.2360680 => 1.61803395 < φ < 1.6180340
    have hsq5_lo : (2.2360679 : ℝ) < Real.sqrt 5 := by
      rw [show (2.2360679 : ℝ) = Real.sqrt (2.2360679 ^ 2) from
        (Real.sqrt_sq (by norm_num)).symm]
      exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
    have hsq5_hi : Real.sqrt 5 < (2.2360680 : ℝ) := by
      rw [show (2.2360680 : ℝ) = Real.sqrt (2.2360680 ^ 2) from
        (Real.sqrt_sq (by norm_num)).symm]
      exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
    have hphi_lo : (1.61803395 : ℝ) < DiscretePhysics.Paper2.phi := by
      simp only [DiscretePhysics.Paper2.phi]; linarith
    have hphi_hi : DiscretePhysics.Paper2.phi < (1.6180340 : ℝ) := by
      simp only [DiscretePhysics.Paper2.phi]; linarith
    have hcurv_lo : (3.52583 : ℝ) < αcurv := by simp only [αcurv]; linarith
    have hcurv_hi : αcurv < (3.52585 : ℝ) := by simp only [αcurv]; linarith
    refine ⟨⟨hK_lo, hK_hi, ?_, ?_, ?_⟩, ⟨?_, ?_, ?_, ?_, ?_⟩, ⟨by linarith, ?_, ?_, ?_⟩⟩
    · -- 20.11 < N₀(αK)
      have hden : 0 < αK - Real.log 2 := by linarith
      simp only [peierlsThreshold]
      rw [lt_div_iff₀ hden]; linarith
    · -- N₀(αK) < 20.13
      have hden : 0 < αK - Real.log 2 := by linarith
      simp only [peierlsThreshold]
      rw [div_lt_iff₀ hden]; linarith
    · -- 351 < peierlsGap αK 32
      simp only [peierlsGap]; linarith
    · linarith
    · linarith
    · have hden : 0 < αcurv - Real.log 2 := by linarith
      simp only [peierlsThreshold]
      rw [lt_div_iff₀ hden]; linarith
    · have hden : 0 < αcurv - Real.log 2 := by linarith
      simp only [peierlsThreshold]
      rw [div_lt_iff₀ hden]; linarith
    · simp only [peierlsGap]; linarith
    · have hden : 0 < (1 : ℝ) - Real.log 2 := by linarith
      simp only [peierlsThreshold]
      rw [lt_div_iff₀ hden]; linarith
    · have hden : 0 < (1 : ℝ) - Real.log 2 := by linarith
      simp only [peierlsThreshold]
      rw [div_lt_iff₀ hden]; linarith
    · simp only [peierlsGap]; linarith
  · intro C
    have hrew : (fun N : ℝ => C * N - (Real.log 2 / 4) * N ^ 2) =
        fun N => -(((Real.log 2 / 4) * (N * (N - 4 * C / Real.log 2)))) := by
      ext N; field_simp [ne_of_gt hln2_pos]; ring
    rw [hrew]
    have hsub : Filter.Tendsto (fun N : ℝ => N - 4 * C / Real.log 2) Filter.atTop Filter.atTop :=
      Filter.tendsto_atTop_add_const_right _ _ Filter.tendsto_id
    exact Filter.tendsto_neg_atTop_atBot.comp
      ((Filter.tendsto_id.atTop_mul_atTop₀ hsub).const_mul_atTop (by positivity))

/-!
## Section 8: Exact Nonlinear Regge--Schwarzschild, `2I` FLRW Bounce, & Core-Freezing / GW Bounds
(Sections 4--5; Experiments 6, 7c, 8)
-/

/-- **Paper VI, Sections 4--5 (Nonlinear Schwarzschild Stationarity, `2I` FLRW Modified Friedmann
Equation & Nonsingular Bounce, Core-Freezing Cascade, and GW Dispersion Bounds):**
1. **Reduced spherical Palatini--Regge Euler--Lagrange equations (Eq. 20):**
   For `r > r_s > 0`, the exact Schwarzschild frame functions `A(r) = (1 - r_s/r)^{-1/2}` and
   `N(r) = (1 - r_s/r)^{1/2}` satisfy both continuum variational equations of Eq. (20) identically:
   `A(r) - A(r)⁻¹ - 2 r (d/dr)(A(r)⁻¹) = 0` and `N(r)(1 - A(r)⁻²) - 2 r N'(r) A(r)⁻² = 0`.
2. **Exact `2I` bounded-holonomy FLRW modified Friedmann equation & bounce (Eq. 21, Exp. 8):**
   From `H_eff = -(3/(8π G₀ ℓ²)) v sin² b + v ρ_tot = 0` with `ρ_c = 3/(8π G₀ ℓ²)`,
   `H = (1/ℓ) sin b cos b`, and `ḃ = -4π G₀ ℓ (1 + w) ρ_m`:
   - `H² = (8π G₀ / 3) ρ_tot (1 - ρ_tot / ρ_c)` identically,
   - `0 ≤ ρ_tot ≤ ρ_c` (strict nonsingular density ceiling),
   - At the bounce (`sin² b = 1`, `cos b = 0`, `H = 0`), the exact acceleration
     `ä/a = Ḣ + H² = (1/ℓ)(cos² b - sin² b) ḃ` equals `4π G₀ (1 + w) ρ_m`.
3. **Channel-locking quasicrystal core cascade & LIGO `100 Hz` GW bounds (Exp. 6):**
   - For both `β_tot = 58 / π` (exact `2 N_c / g_U²(Λ)`) and `β_tot = 18.4615`,
     `β_tot / 24 < 1 < β_tot / 6 < 5.24 < β_tot / 2`,
   - With `Λ = 91.1876 * (120 * 648 * 27)² / 8` and `E_GW = 4.136 × 10^{-22} GeV`,
     `(E_GW / Λ)⁴ < 10^{-140}` and `(E_GW / Λ)⁸ < 10^{-280}`. -/
theorem sec4_5_schwarzschild_flrw_and_core_freezing :
    -- (1) Exact Schwarzschild Euler-Lagrange solution of the reduced Palatini-Regge action
    (∀ (r_s r : ℝ), 0 < r_s → r_s < r →
      let f (x : ℝ) := Real.sqrt (1 - r_s / x)
      let A (x : ℝ) := (f x)⁻¹
      HasDerivAt f (r_s / (2 * r ^ 2 * f r)) r ∧
      A r - f r - 2 * r * (r_s / (2 * r ^ 2 * f r)) = 0 ∧
      f r * (1 - (f r) ^ 2) - 2 * r * (r_s / (2 * r ^ 2 * f r)) * (f r) ^ 2 = 0) ∧
    -- (2) Exact 2I bounded-holonomy FLRW modified Friedmann equation & bounce acceleration (Eq. 21)
    (∀ (G₀ ℓ v b ρ_m ρ_Λ w : ℝ), 0 < G₀ → 0 < ℓ → 0 < v →
      let ρ_c := 3 / (8 * Real.pi * G₀ * ℓ ^ 2);
      let ρ_tot := ρ_m + ρ_Λ;
      let H := (1 / ℓ) * Real.sin b * Real.cos b;
      let bdot := -4 * Real.pi * G₀ * ℓ * (1 + w) * ρ_m;
      -(3 / (8 * Real.pi * G₀ * ℓ ^ 2)) * v * (Real.sin b) ^ 2 + v * ρ_tot = 0 →
      H ^ 2 = (8 * Real.pi * G₀ / 3) * ρ_tot * (1 - ρ_tot / ρ_c) ∧
      0 ≤ ρ_tot ∧ ρ_tot ≤ ρ_c ∧
      (Real.cos b = 0 →
        (1 / ℓ) * ((Real.cos b) ^ 2 - (Real.sin b) ^ 2) * bdot + H ^ 2 =
          4 * Real.pi * G₀ * (1 + w) * ρ_m)) ∧
    -- (3) Channel-locking core cascade and LIGO 100 Hz GW dispersion bounds (Exp. 6)
    (((58 / Real.pi) / 24 < (1 : ℝ) ∧ (1 : ℝ) < (58 / Real.pi) / 6 ∧
       (58 / Real.pi) / 6 < (5.24 : ℝ) ∧ (5.24 : ℝ) < (58 / Real.pi) / 2) ∧
      ((18.4615 : ℝ) / 24 < 1 ∧ (1 : ℝ) < (18.4615 : ℝ) / 6 ∧
       (18.4615 : ℝ) / 6 < 5.24 ∧ (5.24 : ℝ) < (18.4615 : ℝ) / 2) ∧
      (let Λ : ℝ := 91.1876 * ((120 * 648 * 27 : ℝ) ^ 2) / 8;
       let E_GW : ℝ := 4.136e-22;
       (E_GW / Λ) ^ 4 < (10 : ℝ) ^ (-140 : ℤ) ∧ (E_GW / Λ) ^ 8 < (10 : ℝ) ^ (-280 : ℤ))) := by
  refine ⟨?_, ?_, ?_⟩
  · intro r_s r hrs hr f A
    have hr_pos : 0 < r := lt_trans hrs hr
    have hsub_pos : 0 < 1 - r_s / r := by
      have : r_s / r < 1 := (div_lt_one hr_pos).mpr hr
      linarith
    have hf_pos : 0 < f r := Real.sqrt_pos.mpr hsub_pos
    have hfsq : (f r) ^ 2 = 1 - r_s / r := Real.sq_sqrt (le_of_lt hsub_pos)
    have hderiv : HasDerivAt f (r_s / (2 * r ^ 2 * f r)) r := by
      have hdiv : HasDerivAt (fun x : ℝ => r_s / x) (-r_s / r ^ 2) r := by
        have h := (hasDerivAt_inv (ne_of_gt hr_pos)).const_mul r_s
        convert h using 1
        · ext x; ring
        · ring
      have hinner : HasDerivAt (fun x : ℝ => 1 - r_s / x) (r_s / r ^ 2) r := by
        have h := (hasDerivAt_const r (1 : ℝ)).sub hdiv
        convert h using 1; ring
      have hsq := hinner.sqrt (ne_of_gt hsub_pos)
      convert hsq using 1
      change r_s / (2 * r ^ 2 * f r) = r_s / r ^ 2 / (2 * f r)
      field_simp [ne_of_gt hr_pos, ne_of_gt hf_pos]
    refine ⟨hderiv, ?_, ?_⟩
    · simp only [A]
      field_simp [ne_of_gt hr_pos, ne_of_gt hf_pos]
      rw [hfsq]; field_simp [ne_of_gt hr_pos]; ring
    · field_simp [ne_of_gt hr_pos, ne_of_gt hf_pos]
      rw [hfsq]; field_simp [ne_of_gt hr_pos]; ring
  · intro G₀ ℓ v b ρ_m ρ_Λ w hG0 hℓ hv ρ_c ρ_tot H bdot hham
    have hpiG : 8 * Real.pi * G₀ * ℓ ^ 2 ≠ 0 := by positivity
    have hρc_pos : 0 < ρ_c := by simp only [ρ_c]; positivity
    have hρ_eq : ρ_tot = ρ_c * (Real.sin b) ^ 2 := by
      have h1 : v * (ρ_tot - ρ_c * (Real.sin b) ^ 2) = 0 := by
        simp only [ρ_c]; linarith
      have h2 := (mul_eq_zero.mp h1).resolve_left (ne_of_gt hv)
      linarith
    have hsin_le : (Real.sin b) ^ 2 ≤ 1 := Real.sin_sq_le_one b
    have hcos_sq : (Real.cos b) ^ 2 = 1 - (Real.sin b) ^ 2 := by
      linarith [Real.sin_sq_add_cos_sq b]
    refine ⟨?_, ?_, ?_, ?_⟩
    · have hratio : ρ_tot / ρ_c = (Real.sin b) ^ 2 := by
        rw [hρ_eq, mul_div_cancel_left₀ _ (ne_of_gt hρc_pos)]
      rw [hratio, ← hcos_sq, hρ_eq]
      simp only [H, ρ_c]
      field_simp [ne_of_gt hG0, ne_of_gt hℓ, Real.pi_ne_zero]
    · rw [hρ_eq]; exact mul_nonneg (le_of_lt hρc_pos) (sq_nonneg _)
    · rw [hρ_eq]
      calc ρ_c * (Real.sin b) ^ 2 ≤ ρ_c * 1 := mul_le_mul_of_nonneg_left hsin_le (le_of_lt hρc_pos)
        _ = ρ_c := mul_one _
    · intro hcos0
      have hsin1 : (Real.sin b) ^ 2 = 1 := by
        have := Real.sin_sq_add_cos_sq b; rw [hcos0] at this; linarith
      simp only [H, bdot, hcos0, hsin1]
      field_simp [ne_of_gt hℓ]
      ring
  · refine ⟨?_, by norm_num, ?_⟩
    · have hpi_lo : (3.1415 : ℝ) < Real.pi := Real.pi_gt_d4
      have hpi_hi : Real.pi < (3.1416 : ℝ) := Real.pi_lt_d4
      have hpi_pos : (0 : ℝ) < Real.pi := Real.pi_pos
      refine ⟨?_, ?_, ?_, ?_⟩
      · rw [div_lt_iff₀ (by norm_num : (0 : ℝ) < 24), div_lt_iff₀ hpi_pos]; linarith
      · rw [lt_div_iff₀ (by norm_num : (0 : ℝ) < 6), lt_div_iff₀ hpi_pos]; linarith
      · rw [div_lt_iff₀ (by norm_num : (0 : ℝ) < 6), div_lt_iff₀ hpi_pos]; linarith
      · rw [lt_div_iff₀ (by norm_num : (0 : ℝ) < 2), lt_div_iff₀ hpi_pos]; linarith
    · intro Λ E_GW
      have hΛ_lo : (5 * 10 ^ 13 : ℝ) < Λ := by simp only [Λ]; norm_num
      have hΛ_pos : (0 : ℝ) < Λ := lt_trans (by norm_num) hΛ_lo
      have hratio : E_GW / Λ < (10 : ℝ) ^ (-35 : ℤ) := by
        rw [div_lt_iff₀ hΛ_pos]
        simp only [E_GW]
        have h1 : (4.136e-22 : ℝ) < (10 : ℝ) ^ (-35 : ℤ) * (5 * 10 ^ 13 : ℝ) := by norm_num
        nlinarith [show (0 : ℝ) < (10 : ℝ) ^ (-35 : ℤ) by positivity]
      have hr_nn : 0 ≤ E_GW / Λ := by
        simp only [E_GW]; positivity
      have h4 : (E_GW / Λ) ^ 4 < ((10 : ℝ) ^ (-35 : ℤ)) ^ 4 :=
        pow_lt_pow_left₀ hratio hr_nn (by norm_num)
      have h8 : (E_GW / Λ) ^ 8 < ((10 : ℝ) ^ (-35 : ℤ)) ^ 8 :=
        pow_lt_pow_left₀ hratio hr_nn (by norm_num)
      have hp4 : ((10 : ℝ) ^ (-35 : ℤ)) ^ 4 = (10 : ℝ) ^ (-140 : ℤ) := by
        rw [← zpow_natCast, ← zpow_mul]; norm_num
      have hp8 : ((10 : ℝ) ^ (-35 : ℤ)) ^ 8 = (10 : ℝ) ^ (-280 : ℤ) := by
        rw [← zpow_natCast, ← zpow_mul]; norm_num
      rw [hp4] at h4; rw [hp8] at h8
      exact ⟨h4, h8⟩

end DiscretePhysics.Paper6
