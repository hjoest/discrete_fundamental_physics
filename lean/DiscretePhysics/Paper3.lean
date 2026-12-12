module

public import DiscretePhysics.Paper2
public import Mathlib.Analysis.SpecialFunctions.Exp
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
public import Mathlib.LinearAlgebra.FiniteDimensional.Defs
public import Mathlib.LinearAlgebra.Matrix.ConjTranspose
public import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
public import Mathlib.LinearAlgebra.Matrix.Trace
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.LinearCombination

/-!
# Paper III: Discrete Cartan Soldering, Galois Phason Confinement, and Emergent 4D Geometry

This module formalizes the mathematical propositions, theorems, and exact identities of
Paper III (`docs/paper3.tex`):

* **Proposition 2.2 (`prop_2_2_quaternionic_determinant_interval_identity`):**
  For any unit quaternion `U = h⁰ I₂ - i (h · σ) ∈ SU(2)` and scale `ℓ > 0`, the Hermitian
  soldering matrix `X_e = ℓ (I₂ + h · σ) = ℓ (I₂ + (i/2)(U - Uᴴ))` satisfies `X_eᴴ = X_e`,
  `ΔX⁰ = (1/2) Tr(X_e) = ℓ`, `ΔX⃗ = (1/2) Tr(X_e σ⃗) = ℓ h⃗`,
  `det(X_e) = (ΔX⁰)² - ‖ΔX⃗‖² = (ℓ²/4) χ₁² ≥ 0`, and `0 ≤ v ≤ 1` with `v = 1 ↔ χ₁ = 0`.
* **Proposition 2.3 (`prop_2_3_five_soldering_shells`):**
  Directly on the 120-element `600`-cell `V_{600} = 2I ⊂ S^3` from `Paper2`, partitions `2I`
  into all 9 conjugacy classes (`1 + 1 + 12 + 12 + 20 + 20 + 12 + 12 + 30 = 120`) and 5
  velocity shells with exact squared velocities `v² ∈ {0, (5-√5)/8, 3/4, (5+√5)/8, 1}`,
  intervals `det(X_e)/ℓ² ∈ {1, φ²/4, 1/4, φ⁻²/4, 0}`, `U² = -I₂` on the 30-element null shell
  `30_a`, and the free-walk phason/physical variance ratio `v(12_d)² / v(12_a)² = φ²`.
* **Theorem 3.1 (`thm_3_1_galois_trace_gap_and_suppression`):**
  Exact golden-ratio trace gap hierarchy `ΔE_{χ₁}(12_a) = φ⁻²/2`, `ΔE_{χ₂}(12_a) = φ²/2`,
  `ΔE_{χ₂}/ΔE_{χ₁} = φ⁴ = (7 + 3√5)/2`, and exponential convolution suppression
  `0 ≤ (λ_{χ₂}/λ_{χ₁})^(b^2) ≤ exp(-(√5/2) ε b²)` for all `ε ∈ (0, 2 φ⁻²]` and `b : ℕ`.
* **Theorem 3.3 (`thm_3_3_harmonic_coordinate_chart`, `thm_3_3_diamond_parallelogram_closure`,
  `thm_3_3_exact_integrability`) & Section 5 Eq. (25) (`sec5_single_link_greens_strain`):**
  For any finite connected directed Hasse graph `(V, E)`, proves existence and strict
  uniqueness of the pinned Poisson minimizer `L_Z X* = d_Zᵀ ω`, exact non-abelian
  parallelogram diamond closure `U_□ = 1` and `δ_□ X^μ = 0`, zero residual for exact
  cochains, and the universal effective-resistance strain law
  `E[X*] = δ² (1 - (u_0(dst e₀) - u_0(src e₀)))` under any single-link defect.
* **Theorem 3.4 (`thm_3_4_A5_harmonic_multiplicity`,
  `thm_3_4_icosahedral_spherical_5_design_all_shells`,
  `sec4_1_cubic_3d_fourth_moment_violation`):**
  Exact `A₅` spherical-harmonic multiplicities `dim H₂(S²)^{A₅} = 0` and
  `dim H₄(S²)^{A₅} = 0`, exact degree `1..5` isotropic Cartesian moment tensor identities
  directly across all 7 non-central conjugacy classes `12_a, 12_c, 20_a, 20_b, 12_b, 12_d, 30_a`
  of `2I`, and contrast with the 3D cubic lattice (`100%` off-diagonal 4th-moment violation).
* **Section 5 Eq. (24) (`sec5_four_icosahedral_generators_det`):**
  The four explicit generators `g₀, g₁, g₂, g₃ ∈ 12_a` are pairwise non-commuting in `SU(2)`
  and span a 4D volume element with exact determinant `det[ΔX^α(g_μ)] = (1/2) φ⁻³ ℓ⁴ > 0`.
-/

@[expose] public section

namespace DiscretePhysics.Paper3

open scoped BigOperators Matrix Real
open Matrix
open DiscretePhysics.Paper2

/-! ### Section 2.2: Proposition 2.2 — Hermitian Soldering Map and Quaternionic–Determinant Identity -/

/-- Standard Pauli matrices `σ_1, σ_2, σ_3 ∈ M₂(ℂ)`. -/
def pauliMat : Fin 3 → Matrix (Fin 2) (Fin 2) ℂ
  | 0 => !![0, 1; 1, 0]
  | 1 => !![0, -Complex.I; Complex.I, 0]
  | 2 => !![1, 0; 0, -1]

/-- The `SU(2)` matrix `ρ₁(h_e) = h⁰ I₂ - i (h⃗ · σ⃗)` from Paper III Eq. (5). -/
noncomputable def su2OfQuat (h0 : ℝ) (hv : Fin 3 → ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  (h0 : ℂ) • (1 : Matrix (Fin 2) (Fin 2) ℂ) -
    Complex.I • ((hv 0 : ℂ) • pauliMat 0 + (hv 1 : ℂ) • pauliMat 1 + (hv 2 : ℂ) • pauliMat 2)

/-- The Hermitian soldering matrix `X_e = ℓ (I₂ + h⃗ · σ⃗)` from Paper III Eq. (6). -/
noncomputable def hermitianSoldering (ℓ : ℝ) (hv : Fin 3 → ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  (ℓ : ℂ) • ((1 : Matrix (Fin 2) (Fin 2) ℂ) +
    (hv 0 : ℂ) • pauliMat 0 + (hv 1 : ℂ) • pauliMat 1 + (hv 2 : ℂ) • pauliMat 2)

/-- **Paper III, Proposition 2.2 (Quaternionic–Determinant Interval Identity):**
For any unit quaternion `(h⁰, h⃗) ∈ S³ ⊂ ℝ⁴` and positive length scale `ℓ > 0`:
1. `U = ρ₁(h_e)` satisfies `det(U) = 1`, `Tr(U) = 2 h⁰`, and
   `X_e = ℓ (I₂ + (i/2)(U - Uᴴ))`.
2. `X_e` is Hermitian (`X_eᴴ = X_e`), with `(1/2) Tr(X_e) = ℓ` and
   `(1/2) Tr(X_e σ_k) = ℓ h_k` (`k = 0, 1, 2`).
3. `det(X_e) = ℓ² - ∑_k (ℓ h_k)² = (ℓ² / 4) (2 h⁰)²` (with real value `≥ 0`).
4. `v = √(∑_k h_k²)` obeys `0 ≤ v ≤ 1`, and `v = 1 ↔ det(X_e) = 0 ↔ 2 h⁰ = 0`. -/
theorem prop_2_2_quaternionic_determinant_interval_identity
    (h0 : ℝ) (hv : Fin 3 → ℝ) (hunit : h0 ^ 2 + ∑ k : Fin 3, hv k ^ 2 = 1)
    (ℓ : ℝ) (hℓ : 0 < ℓ) :
    let U := su2OfQuat h0 hv
    let X := hermitianSoldering ℓ hv
    let v := Real.sqrt (∑ k : Fin 3, hv k ^ 2)
    U.det = 1 ∧
    U.trace = (2 * h0 : ℂ) ∧
    X = (ℓ : ℂ) • ((1 : Matrix (Fin 2) (Fin 2) ℂ) + (Complex.I / 2) • (U - Uᴴ)) ∧
    Xᴴ = X ∧
    (1 / 2 : ℂ) * X.trace = (ℓ : ℂ) ∧
    (∀ k : Fin 3, (1 / 2 : ℂ) * (X * pauliMat k).trace = ((ℓ * hv k : ℝ) : ℂ)) ∧
    X.det = ((ℓ ^ 2 - ∑ k : Fin 3, (ℓ * hv k) ^ 2 : ℝ) : ℂ) ∧
    X.det = (((ℓ ^ 2 / 4) * (2 * h0) ^ 2 : ℝ) : ℂ) ∧
    0 ≤ (ℓ ^ 2 / 4) * (2 * h0) ^ 2 ∧
    (0 ≤ v ∧ v ≤ 1) ∧
    (v = 1 ↔ 2 * h0 = 0) := by
  intro U X v
  have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
  have hunit' : h0 ^ 2 + (hv 0 ^ 2 + hv 1 ^ 2 + hv 2 ^ 2) = 1 := by
    simpa [Fin.sum_univ_three, add_assoc] using hunit
  have hunitC : (h0 : ℂ) ^ 2 + (hv 0 : ℂ) ^ 2 + (hv 1 : ℂ) ^ 2 + (hv 2 : ℂ) ^ 2 = 1 := by
    exact_mod_cast (by linarith : h0 ^ 2 + hv 0 ^ 2 + hv 1 ^ 2 + hv 2 ^ 2 = 1)
  have hUdet : U.det = 1 := by
    simp only [U, su2OfQuat, pauliMat, Matrix.det_fin_two, Matrix.sub_apply, Matrix.add_apply,
      Matrix.smul_apply, Matrix.one_apply, smul_eq_mul, Fin.isValue,
      Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one,
      ite_true, show (0 : Fin 2) ≠ 1 by decide, show (1 : Fin 2) ≠ 0 by decide, ite_false]
    ring_nf
    simp only [show Complex.I ^ 4 = 1 by rw [show (4 : ℕ) = 2 * 2 by rfl, pow_mul, hI2]; norm_num,
      hI2]
    linear_combination hunitC
  have hUtr : U.trace = (2 * h0 : ℂ) := by
    simp only [U, su2OfQuat, pauliMat, Matrix.trace, Matrix.diag, Fin.sum_univ_two,
      Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, Matrix.one_apply, smul_eq_mul,
      Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, ite_true]
    ring
  have hXeq : X = (ℓ : ℂ) • ((1 : Matrix (Fin 2) (Fin 2) ℂ) + (Complex.I / 2) • (U - Uᴴ)) := by
    have hI3 : Complex.I ^ 3 = -Complex.I := by
      rw [show (3 : ℕ) = 2 + 1 by rfl, pow_succ, hI2]; ring
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [X, U, hermitianSoldering, su2OfQuat, pauliMat, Matrix.conjTranspose_apply,
        Complex.conj_ofReal] <;>
      ring_nf <;>
      simp [hI2, hI3] <;>
      ring
  have hXH : Xᴴ = X := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [X, hermitianSoldering, pauliMat, Matrix.conjTranspose_apply, Complex.conj_ofReal]
  have hXtr : (1 / 2 : ℂ) * X.trace = (ℓ : ℂ) := by
    simp [X, hermitianSoldering, pauliMat, Matrix.trace, Matrix.diag, Fin.sum_univ_two]
    ring
  have hXpauli : ∀ k : Fin 3, (1 / 2 : ℂ) * (X * pauliMat k).trace = ((ℓ * hv k : ℝ) : ℂ) := by
    intro k
    fin_cases k <;>
      simp [X, hermitianSoldering, pauliMat, Matrix.trace, Matrix.diag, Matrix.mul_apply,
        Fin.sum_univ_two]
    · ring
    · linear_combination -(ℓ : ℂ) * (hv 1 : ℂ) * hI2
    · ring
  have hXdet1 : X.det = ((ℓ ^ 2 - ∑ k : Fin 3, (ℓ * hv k) ^ 2 : ℝ) : ℂ) := by
    simp only [X, hermitianSoldering, pauliMat, Matrix.det_fin_two, Fin.sum_univ_three,
      Matrix.add_apply, Matrix.smul_apply, Matrix.one_apply, smul_eq_mul,
      Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one,
      ite_true, show (0 : Fin 2) ≠ 1 by decide, show (1 : Fin 2) ≠ 0 by decide, ite_false]
    push_cast
    ring_nf
    simp [hI2]
    ring
  have hXdet2 : X.det = (((ℓ ^ 2 / 4) * (2 * h0) ^ 2 : ℝ) : ℂ) := by
    rw [hXdet1]
    congr 1
    simp only [Fin.sum_univ_three]
    nlinarith [hunit']
  have hnonneg : 0 ≤ (ℓ ^ 2 / 4) * (2 * h0) ^ 2 := by positivity
  have hv_sum_nonneg : 0 ≤ ∑ k : Fin 3, hv k ^ 2 :=
    Finset.sum_nonneg fun k _ => sq_nonneg (hv k)
  have hv_sum_le : ∑ k : Fin 3, hv k ^ 2 ≤ 1 := by
    have : 0 ≤ h0 ^ 2 := sq_nonneg h0
    linarith
  have hv_bounds : 0 ≤ v ∧ v ≤ 1 := by
    refine ⟨Real.sqrt_nonneg _, ?_⟩
    rw [← Real.sqrt_one]
    exact Real.sqrt_le_sqrt hv_sum_le
  have hv_one : v = 1 ↔ 2 * h0 = 0 := by
    constructor
    · intro hv1
      have hsq : ∑ k : Fin 3, hv k ^ 2 = 1 := by
        have := congrArg (fun t : ℝ => t ^ 2) hv1
        rw [Real.sq_sqrt hv_sum_nonneg, one_pow] at this
        exact this
      have hh0sq : h0 ^ 2 = 0 := by linarith
      have hh0 : h0 = 0 := sq_eq_zero_iff.mp hh0sq
      linarith
    · intro h20
      have hh0 : h0 = 0 := by linarith
      have hsq : ∑ k : Fin 3, hv k ^ 2 = 1 := by nlinarith
      simp [v, hsq]
  exact ⟨hUdet, hUtr, hXeq, hXH, hXtr, hXpauli, hXdet1, hXdet2, hnonneg, hv_bounds, hv_one⟩

/-! ### Section 2.3: Proposition 2.3 — Partition of `2I` into Five Quantized Soldering Shells -/

/-- Exact conjugacy-class slice of `V_{600} = 2I` defined by its doubled real part `2 h⁰ = y.x0`. -/
def classSlice (c : GoldenInt) : List Vec4G :=
  v600List.filter fun y => y.x0 == c

def class1a : List Vec4G := classSlice (GoldenInt.ofInt 2)
def class1b : List Vec4G := classSlice (GoldenInt.ofInt (-2))
def class12a : List Vec4G := classSlice GoldenInt.phiG
def class12c : List Vec4G := classSlice (-GoldenInt.phiG)
def class20a : List Vec4G := classSlice 1
def class20b : List Vec4G := classSlice (-1)
def class12b : List Vec4G := classSlice GoldenInt.phiInvG
def class12d : List Vec4G := classSlice (-GoldenInt.phiInvG)
def class30a : List Vec4G := classSlice 0

/-- Spatial vector `(h¹, h², h³) ∈ ℝ³` of a `600`-cell vertex `y ∈ V_{600}`. -/
noncomputable def spatialVec (y : Vec4G) : Fin 3 → ℝ
  | 0 => GoldenInt.toReal y.x1 / 2
  | 1 => GoldenInt.toReal y.x2 / 2
  | 2 => GoldenInt.toReal y.x3 / 2

lemma class_cardinalities :
    class1a.length = 1 ∧ class1b.length = 1 ∧
    class12a.length = 12 ∧ class12c.length = 12 ∧
    class20a.length = 20 ∧ class20b.length = 20 ∧
    class12b.length = 12 ∧ class12d.length = 12 ∧
    class30a.length = 30 := by
  decide

lemma v600_real_parts_exhaustive :
    ∀ y ∈ v600List,
      y.x0 = GoldenInt.ofInt 2 ∨ y.x0 = GoldenInt.ofInt (-2) ∨
      y.x0 = GoldenInt.phiG ∨ y.x0 = -GoldenInt.phiG ∨
      y.x0 = 1 ∨ y.x0 = -1 ∨
      y.x0 = GoldenInt.phiInvG ∨ y.x0 = -GoldenInt.phiInvG ∨
      y.x0 = 0 := by
  decide

private lemma class_spatial_norm_sq_exact (c sq : GoldenInt)
    (hchk : (classSlice c).all (fun y => y.x1 * y.x1 + y.x2 * y.x2 + y.x3 * y.x3 == sq) = true) :
    ∀ y ∈ classSlice c, ∑ k : Fin 3, spatialVec y k ^ 2 = GoldenInt.toReal sq / 4 := by
  intro y hy
  simp only [List.all_eq_true, beq_iff_eq] at hchk
  have hG := hchk y hy
  have hR := congrArg GoldenInt.toReal hG
  simp only [map_add, map_mul] at hR
  simp only [Fin.sum_univ_three, spatialVec]
  nlinarith

/-- **Paper III, Proposition 2.3 (Partition of `2I` into Five Quantized Soldering Shells):**
Across the 120 elements of `2I = V_{600}`, the 9 conjugacy classes have exact sizes
`1, 1, 12, 12, 20, 20, 12, 12, 30` (summing to 120) and fall into 5 velocity shells:
1. Shell 0 (`1_a, 1_b`, size `2`): `v² = 0`, `det/ℓ² = 1`.
2. Shell 1 (`12_a, 12_c`, size `24`): `v² = (5 - √5)/8`, `det/ℓ² = φ²/4 = (3 + √5)/8`.
3. Shell 2 (`20_a, 20_b`, size `40`): `v² = 3/4`, `det/ℓ² = 1/4`.
4. Shell 3 (`12_b, 12_d`, size `24`): `v² = (5 + √5)/8`, `det/ℓ² = φ⁻²/4 = (3 - √5)/8`.
5. Shell 4 (`30_a`, size `30`): `v² = 1`, `det/ℓ² = 0`, and every element satisfies `U² = -I₂`.
Moreover, the free-walk phason-to-physical squared-step ratio is `v(12_d)² / v(12_a)² = φ²`. -/
theorem prop_2_3_five_soldering_shells :
    (class1a.length + class1b.length + class12a.length + class12c.length +
     class20a.length + class20b.length + class12b.length + class12d.length +
     class30a.length = 120) ∧
    (∀ y ∈ class1a ++ class1b, ∑ k : Fin 3, spatialVec y k ^ 2 = 0) ∧
    (∀ y ∈ class12a ++ class12c,
      ∑ k : Fin 3, spatialVec y k ^ 2 = (5 - Real.sqrt 5) / 8 ∧
      (GoldenInt.toReal y.x0 / 2) ^ 2 = phi ^ 2 / 4) ∧
    (∀ y ∈ class20a ++ class20b,
      ∑ k : Fin 3, spatialVec y k ^ 2 = 3 / 4 ∧
      (GoldenInt.toReal y.x0 / 2) ^ 2 = 1 / 4) ∧
    (∀ y ∈ class12b ++ class12d,
      ∑ k : Fin 3, spatialVec y k ^ 2 = (5 + Real.sqrt 5) / 8 ∧
      (GoldenInt.toReal y.x0 / 2) ^ 2 = (phi⁻¹) ^ 2 / 4) ∧
    (∀ y ∈ class30a,
      ∑ k : Fin 3, spatialVec y k ^ 2 = 1 ∧
      su2OfQuat (GoldenInt.toReal y.x0 / 2) (spatialVec y) ^ 2 = -(1 : Matrix (Fin 2) (Fin 2) ℂ)) ∧
    (((5 + Real.sqrt 5) / 8) / ((5 - Real.sqrt 5) / 8) = phi ^ 2) := by
  have h1a : (classSlice (GoldenInt.ofInt 2)).all
      (fun y => y.x1 * y.x1 + y.x2 * y.x2 + y.x3 * y.x3 == 0) = true := by decide
  have h1b : (classSlice (GoldenInt.ofInt (-2))).all
      (fun y => y.x1 * y.x1 + y.x2 * y.x2 + y.x3 * y.x3 == 0) = true := by decide
  have h12a : (classSlice GoldenInt.phiG).all
      (fun y => y.x1 * y.x1 + y.x2 * y.x2 + y.x3 * y.x3 == ⟨3, -1⟩) = true := by decide
  have h12c : (classSlice (-GoldenInt.phiG)).all
      (fun y => y.x1 * y.x1 + y.x2 * y.x2 + y.x3 * y.x3 == ⟨3, -1⟩) = true := by decide
  have h20a : (classSlice 1).all
      (fun y => y.x1 * y.x1 + y.x2 * y.x2 + y.x3 * y.x3 == GoldenInt.ofInt 3) = true := by decide
  have h20b : (classSlice (-1)).all
      (fun y => y.x1 * y.x1 + y.x2 * y.x2 + y.x3 * y.x3 == GoldenInt.ofInt 3) = true := by decide
  have h12b : (classSlice GoldenInt.phiInvG).all
      (fun y => y.x1 * y.x1 + y.x2 * y.x2 + y.x3 * y.x3 == ⟨2, 1⟩) = true := by decide
  have h12d : (classSlice (-GoldenInt.phiInvG)).all
      (fun y => y.x1 * y.x1 + y.x2 * y.x2 + y.x3 * y.x3 == ⟨2, 1⟩) = true := by decide
  have h30a : (classSlice 0).all
      (fun y => y.x1 * y.x1 + y.x2 * y.x2 + y.x3 * y.x3 == GoldenInt.ofInt 4) = true := by decide
  have hval3m : GoldenInt.toReal ⟨3, -1⟩ / 4 = (5 - Real.sqrt 5) / 8 := by
    have : GoldenInt.toReal ⟨3, -1⟩ = ((3 : ℤ) : ℝ) + ((-1 : ℤ) : ℝ) * phi := rfl
    rw [this]; push_cast; unfold phi; ring
  have hval2p : GoldenInt.toReal ⟨2, 1⟩ / 4 = (5 + Real.sqrt 5) / 8 := by
    have : GoldenInt.toReal ⟨2, 1⟩ = ((2 : ℤ) : ℝ) + ((1 : ℤ) : ℝ) * phi := rfl
    rw [this]; push_cast; unfold phi; ring
  refine ⟨by decide, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro y hy
    simp only [List.mem_append, class1a, class1b] at hy
    rcases hy with h | h
    · simpa using class_spatial_norm_sq_exact _ _ h1a y h
    · simpa using class_spatial_norm_sq_exact _ _ h1b y h
  · intro y hy
    simp only [List.mem_append, class12a, class12c] at hy
    rcases hy with h | h
    · have hx0 : y.x0 = GoldenInt.phiG := by
        simpa [classSlice, beq_iff_eq] using (List.mem_filter.mp h).2
      refine ⟨(class_spatial_norm_sq_exact _ _ h12a y h).trans hval3m, ?_⟩
      rw [hx0, GoldenInt.toReal_phiG]; ring
    · have hx0 : y.x0 = -GoldenInt.phiG := by
        simpa [classSlice, beq_iff_eq] using (List.mem_filter.mp h).2
      refine ⟨(class_spatial_norm_sq_exact _ _ h12c y h).trans hval3m, ?_⟩
      rw [hx0, map_neg, GoldenInt.toReal_phiG]; ring
  · intro y hy
    simp only [List.mem_append, class20a, class20b] at hy
    rcases hy with h | h
    · have hx0 : y.x0 = 1 := by
        simpa [classSlice, beq_iff_eq] using (List.mem_filter.mp h).2
      refine ⟨?_, ?_⟩
      · simpa using class_spatial_norm_sq_exact _ _ h20a y h
      · rw [hx0, map_one]; ring
    · have hx0 : y.x0 = -1 := by
        simpa [classSlice, beq_iff_eq] using (List.mem_filter.mp h).2
      refine ⟨?_, ?_⟩
      · simpa using class_spatial_norm_sq_exact _ _ h20b y h
      · rw [hx0, map_neg, map_one]; ring
  · intro y hy
    simp only [List.mem_append, class12b, class12d] at hy
    rcases hy with h | h
    · have hx0 : y.x0 = GoldenInt.phiInvG := by
        simpa [classSlice, beq_iff_eq] using (List.mem_filter.mp h).2
      refine ⟨(class_spatial_norm_sq_exact _ _ h12b y h).trans hval2p, ?_⟩
      rw [hx0, GoldenInt.toReal_phiInvG]; ring
    · have hx0 : y.x0 = -GoldenInt.phiInvG := by
        simpa [classSlice, beq_iff_eq] using (List.mem_filter.mp h).2
      refine ⟨(class_spatial_norm_sq_exact _ _ h12d y h).trans hval2p, ?_⟩
      rw [hx0, map_neg, GoldenInt.toReal_phiInvG]; ring
  · intro y hy
    have hx0 : y.x0 = 0 := by
      simpa [class30a, classSlice, beq_iff_eq] using (List.mem_filter.mp hy).2
    have hnorm : ∑ k : Fin 3, spatialVec y k ^ 2 = 1 := by
      have := class_spatial_norm_sq_exact _ _ h30a y hy
      simpa using this
    refine ⟨hnorm, ?_⟩
    have hnormC : (spatialVec y 0 : ℂ) ^ 2 + (spatialVec y 1 : ℂ) ^ 2 + (spatialVec y 2 : ℂ) ^ 2 = 1 := by
      have h' : spatialVec y 0 ^ 2 + spatialVec y 1 ^ 2 + spatialVec y 2 ^ 2 = 1 := by
        simpa [Fin.sum_univ_three, add_assoc] using hnorm
      exact_mod_cast h'
    have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
    have hI4 : Complex.I ^ 4 = 1 := by
      rw [show (4 : ℕ) = 2 * 2 by rfl, pow_mul, hI2]; norm_num
    rw [hx0, map_zero, zero_div, sq]
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [su2OfQuat, pauliMat, Matrix.mul_apply, Fin.sum_univ_two] <;>
      ring_nf <;>
      simp only [hI2, hI4]
    · linear_combination -hnormC
    · linear_combination -hnormC
  · have h5sq : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
    have hden : (5 - Real.sqrt 5) / 8 ≠ 0 := by
      have hlt : Real.sqrt 5 < 5 := by
        rw [← Real.sqrt_sq (show (0 : ℝ) ≤ 5 by norm_num)]
        exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
      linarith
    rw [div_eq_iff hden]
    unfold phi
    nlinarith [h5sq]

/-! ### Section 3.1: Theorem 3.1 — Golden-Ratio Trace Gap Hierarchy and Galois Convolution Suppression -/

/-- **Paper III, Theorem 3.1 (Golden-Ratio Trace Gap Hierarchy and Galois Suppression):**
1. On `12_a`, `ΔE_{χ₁}(12_a) = 1 - φ/2 = φ⁻²/2 = (3 - √5)/4`,
   `ΔE_{χ₂}(12_a) = 1 + φ⁻¹/2 = φ²/2 = (3 + √5)/4`, and
   `ΔE_{χ₂}(12_a) / ΔE_{χ₁}(12_a) = φ⁴ = (7 + 3√5)/2`.
2. For all `0 < ε ≤ 2 φ⁻² = 3 - √5` and all `b : ℕ`, the Plancherel eigenvalues
   `λ_{χ₁} = 1 - (ε/2) φ⁻²` and `λ_{χ₂} = 1 - (ε/2) φ²` satisfy
   `0 ≤ (λ_{χ₂} / λ_{χ₁})^(b^2) ≤ exp(-(√5 / 2) ε b²)`. -/
theorem thm_3_1_galois_trace_gap_and_suppression :
    let dE1 : ℝ := 1 - phi / 2
    let dE2 : ℝ := 1 + phi⁻¹ / 2
    (dE1 = (phi⁻¹) ^ 2 / 2 ∧ dE1 = (3 - Real.sqrt 5) / 4) ∧
    (dE2 = phi ^ 2 / 2 ∧ dE2 = (3 + Real.sqrt 5) / 4) ∧
    (dE2 / dE1 = phi ^ 4 ∧ phi ^ 4 = (7 + 3 * Real.sqrt 5) / 2) ∧
    (2 * (phi⁻¹) ^ 2 = 3 - Real.sqrt 5) ∧
    (∀ ε : ℝ, 0 < ε → ε ≤ 2 * (phi⁻¹) ^ 2 → ∀ b : ℕ,
      let l1 := 1 - ε * dE1
      let l2 := 1 - ε * dE2
      0 ≤ (l2 / l1) ^ (b ^ 2) ∧
      (l2 / l1) ^ (b ^ 2) ≤ Real.exp (-(Real.sqrt 5 / 2) * ε * ((b ^ 2 : ℕ) : ℝ))) := by
  intro dE1 dE2
  have hsq : phi ^ 2 = phi + 1 := phi_sq
  have hinv : phi⁻¹ = phi - 1 := phi_inv_eq
  have h5sq : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have hphi_inv2 : (phi⁻¹) ^ 2 = 2 - phi := by
    rw [hinv]; nlinarith [hsq]
  have hdE1_a : dE1 = (phi⁻¹) ^ 2 / 2 := by
    simp only [dE1, hphi_inv2]; ring
  have hdE1_b : dE1 = (3 - Real.sqrt 5) / 4 := by
    simp only [dE1, phi]; ring
  have hdE2_a : dE2 = phi ^ 2 / 2 := by
    simp only [dE2, hinv, hsq]; ring
  have hdE2_b : dE2 = (3 + Real.sqrt 5) / 4 := by
    have : dE2 = 1 + phi⁻¹ / 2 := rfl
    rw [this, hinv]; unfold phi; ring
  have hdE1_pos : 0 < dE1 := by
    rw [hdE1_a]
    exact div_pos (sq_pos_of_pos (inv_pos.mpr phi_pos)) (by norm_num)
  have hphi4 : phi ^ 4 = (7 + 3 * Real.sqrt 5) / 2 := by
    have h4 : phi ^ 4 = 3 * phi + 2 := by nlinarith [hsq]
    rw [h4]; unfold phi; ring
  have hratio : dE2 / dE1 = phi ^ 4 := by
    rw [hdE2_a, hdE1_a]
    have hp : phi ≠ 0 := ne_of_gt phi_pos
    field_simp [hp]
  have h2inv2 : 2 * (phi⁻¹) ^ 2 = 3 - Real.sqrt 5 := by
    rw [hphi_inv2]; unfold phi; ring
  refine ⟨⟨hdE1_a, hdE1_b⟩, ⟨hdE2_a, hdE2_b⟩, ⟨hratio, hphi4⟩, h2inv2, ?_⟩
  intro ε hε0 hε1 b l1 l2
  have hphi2_inv2 : phi ^ 2 * (phi⁻¹) ^ 2 = 1 := by
    have hp : phi ≠ 0 := ne_of_gt phi_pos
    field_simp [hp]
  have hdiff : dE2 - dE1 = Real.sqrt 5 / 2 := by
    rw [hdE2_b, hdE1_b]; ring
  have hl2_nonneg : 0 ≤ l2 := by
    simp only [l2, hdE2_a]
    have hle : ε * (phi ^ 2 / 2) ≤ (2 * (phi⁻¹) ^ 2) * (phi ^ 2 / 2) :=
      mul_le_mul_of_nonneg_right hε1 (by positivity)
    have heq : (2 * (phi⁻¹) ^ 2) * (phi ^ 2 / 2) = 1 := by nlinarith [hphi2_inv2]
    linarith
  have hl1_lt1 : l1 < 1 := by
    simp only [l1]; nlinarith [hdE1_pos]
  have hl1_pos : 0 < l1 := by
    have hlt : dE1 < dE2 := by
      have hs5 : 0 < Real.sqrt 5 := sqrt5_pos
      linarith [hdiff]
    have : l2 < l1 := by simp only [l1, l2]; nlinarith
    linarith
  have hbase_nonneg : 0 ≤ l2 / l1 := div_nonneg hl2_nonneg hl1_pos.le
  refine ⟨pow_nonneg hbase_nonneg _, ?_⟩
  -- Base inequality: `l2 / l1 ≤ exp(-(√5 / 2) ε)`
  have hbase : l2 / l1 ≤ Real.exp (-(Real.sqrt 5 / 2) * ε) := by
    have h1 : l2 / l1 = 1 - (ε * (dE2 - dE1)) / l1 := by
      simp only [l1, l2]
      have hl1ne : 1 - ε * dE1 ≠ 0 := ne_of_gt hl1_pos
      field_simp [hl1ne]
      ring
    have h2 : ε * (dE2 - dE1) ≤ (ε * (dE2 - dE1)) / l1 := by
      rw [le_div_iff₀ hl1_pos]
      have hpos : 0 ≤ ε * (dE2 - dE1) := by
        rw [hdiff]; positivity
      nlinarith
    have h3 : l2 / l1 ≤ 1 - ε * (dE2 - dE1) := by linarith
    have h4 : 1 - ε * (dE2 - dE1) ≤ Real.exp (-(ε * (dE2 - dE1))) := by
      simpa [sub_eq_add_neg, add_comm] using Real.add_one_le_exp (-(ε * (dE2 - dE1)))
    rw [hdiff] at h4
    calc l2 / l1 ≤ 1 - ε * (dE2 - dE1) := h3
      _ = 1 - ε * (Real.sqrt 5 / 2) := by rw [hdiff]
      _ ≤ Real.exp (-(ε * (Real.sqrt 5 / 2))) := by
          simpa [hdiff] using h4
      _ = Real.exp (-(Real.sqrt 5 / 2) * ε) := by ring_nf
  calc (l2 / l1) ^ (b ^ 2)
      ≤ (Real.exp (-(Real.sqrt 5 / 2) * ε)) ^ (b ^ 2) :=
        pow_le_pow_left₀ hbase_nonneg hbase (b ^ 2)
    _ = Real.exp (((b ^ 2 : ℕ) : ℝ) * (-(Real.sqrt 5 / 2) * ε)) := by
        rw [← Real.exp_nat_mul]
    _ = Real.exp (-(Real.sqrt 5 / 2) * ε * ((b ^ 2 : ℕ) : ℝ)) := by ring_nf

/-! ### Section 3.2: Theorem 3.3 — Discrete Hodge–Poisson Soldering & Diamond Integrability -/

section HodgeSoldering

variable {V E : Type*} [Fintype V] [DecidableEq V] [Fintype E]

/-- Incidence coboundary `(d_Z f)(e) = f(dst e) - f(src e)` (Paper III Eq. 12). -/
def coboundary (src dst : E → V) (f : V → ℝ) (e : E) : ℝ :=
  f (dst e) - f (src e)

/-- Adjoint incidence divergence `(d_Zᵀ ω)(u) = ∑_{dst e = u} ω(e) - ∑_{src e = u} ω(e)`. -/
def coboundaryAdj (src dst : E → V) (ω : E → ℝ) (u : V) : ℝ :=
  ∑ e : E, ((if dst e = u then (1 : ℝ) else 0) - (if src e = u then (1 : ℝ) else 0)) * ω e

/-- Combinatorial graph Laplacian `L_Z f = d_Zᵀ (d_Z f)` (Paper III Eq. 13). -/
def graphLaplacian (src dst : E → V) (f : V → ℝ) : V → ℝ :=
  coboundaryAdj src dst (coboundary src dst f)

/-- Quadratic Dirichlet soldering residual `∑_e (d_Z f(e) - ω(e))²` (Paper III Eq. 14). -/
def dirichletResidual (src dst : E → V) (ω : E → ℝ) (f : V → ℝ) : ℝ :=
  ∑ e : E, (coboundary src dst f e - ω e) ^ 2

/-- Fundamental adjoint identity `⟨f, d_Zᵀ ω⟩_V = ⟨d_Z f, ω⟩_E`. -/
lemma inner_coboundaryAdj (src dst : E → V) (f : V → ℝ) (ω : E → ℝ) :
    ∑ u : V, f u * coboundaryAdj src dst ω u =
      ∑ e : E, coboundary src dst f e * ω e := by
  unfold coboundaryAdj coboundary
  simp_rw [Finset.mul_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun e _ => ?_
  have hsub : ∀ u : V,
      f u * (((if dst e = u then (1 : ℝ) else 0) - (if src e = u then (1 : ℝ) else 0)) * ω e) =
      (if dst e = u then f u * ω e else 0) - (if src e = u then f u * ω e else 0) := by
    intro u; split_ifs <;> ring
  simp_rw [hsub, Finset.sum_sub_distrib]
  simp only [Finset.sum_ite_eq, Finset.mem_univ, ↓reduceIte]
  ring

/-- Quadratic Dirichlet energy `⟨f, L_Z f⟩_V = ∑_e (d_Z f(e))²`. -/
lemma inner_graphLaplacian (src dst : E → V) (f g : V → ℝ) :
    ∑ u : V, f u * graphLaplacian src dst g u =
      ∑ e : E, coboundary src dst f e * coboundary src dst g e :=
  inner_coboundaryAdj src dst f (coboundary src dst g)

/-- The pinned subspace `V₀ = {f : V → ℝ | f z₀ = 0}` as a linear submodule of `V → ℝ`. -/
def pinnedSubspace (z0 : V) : Submodule ℝ (V → ℝ) where
  carrier := {f | f z0 = 0}
  add_mem' := fun {a b} ha hb => by change a z0 + b z0 = 0; rw [ha, hb, add_zero]
  zero_mem' := rfl
  smul_mem' := fun c {a} ha => by change c * a z0 = 0; rw [ha, mul_zero]

/-- Projected Laplacian `L₀ : V₀ →ₗ[ℝ] V₀`, setting the `z₀`-coordinate to `0` after `L_Z`. -/
def pinnedLaplacianMap (src dst : E → V) (z0 : V) :
    pinnedSubspace z0 →ₗ[ℝ] pinnedSubspace z0 where
  toFun f := ⟨fun u => if u = z0 then 0 else graphLaplacian src dst f.1 u, by
    change (if z0 = z0 then 0 else _) = 0; simp⟩
  map_add' f g := by
    ext u
    change (if u = z0 then 0 else graphLaplacian src dst (f.1 + g.1) u) =
      (if u = z0 then 0 else graphLaplacian src dst f.1 u) +
      (if u = z0 then 0 else graphLaplacian src dst g.1 u)
    split_ifs
    · simp
    · simp only [graphLaplacian, coboundaryAdj, coboundary, Pi.add_apply]
      rw [← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun e _ => by ring
  map_smul' c f := by
    ext u
    change (if u = z0 then 0 else graphLaplacian src dst (c • f.1) u) =
      c * (if u = z0 then 0 else graphLaplacian src dst f.1 u)
    split_ifs
    · simp
    · simp only [graphLaplacian, coboundaryAdj, coboundary, Pi.smul_apply, smul_eq_mul,
        Finset.mul_sum]
      refine Finset.sum_congr rfl fun e _ => by ring

/-- **Paper III, Theorem 3.3(1) (Unique Harmonic Coordinate Chart & Poisson Normal Equation):**
On any finite connected directed Hasse graph `(V, E)` with reference vertex `z₀ ∈ V` and any
link `1`-cochain `ω : E → ℝ`, there exists a **unique** pinned vertex function `X* : V → ℝ`
(`X* z₀ = 0`) solving the discrete Poisson normal equation `L_Z X* = d_Zᵀ ω`; moreover,
for every `f : V → ℝ` with `f z₀ = 0`,
`E[f] = E[X*] + ∑_e (d_Z (f - X*)(e))²`, so `X*` is the strictly unique global minimizer of
the Dirichlet soldering functional on `{f | f z₀ = 0}`. -/
theorem thm_3_3_harmonic_coordinate_chart
    (src dst : E → V) (z0 : V)
    (hconn : ∀ f : V → ℝ, (∀ e : E, coboundary src dst f e = 0) → ∀ u v : V, f u = f v)
    (ω : E → ℝ) :
    ∃! X : V → ℝ, X z0 = 0 ∧
      (∀ u : V, graphLaplacian src dst X u = coboundaryAdj src dst ω u) ∧
      (∀ f : V → ℝ, f z0 = 0 →
        dirichletResidual src dst ω f =
          dirichletResidual src dst ω X + ∑ e : E, (coboundary src dst (f - X) e) ^ 2) := by
  -- Step 1: `pinnedLaplacianMap` is injective on the finite-dimensional space `pinnedSubspace z0`.
  have hinj : Function.Injective (pinnedLaplacianMap src dst z0) := by
    rw [injective_iff_map_eq_zero]
    intro f hf
    have hL : ∀ u : V, u ≠ z0 → graphLaplacian src dst f.1 u = 0 := by
      intro u hu
      have hu' := congrArg (fun g : pinnedSubspace z0 => g.1 u) hf
      simpa [pinnedLaplacianMap, hu] using hu'
    have hinner : ∑ u : V, f.1 u * graphLaplacian src dst f.1 u = 0 := by
      refine Finset.sum_eq_zero fun u _ => ?_
      by_cases hu : u = z0
      · subst hu; rw [f.2, zero_mul]
      · rw [hL u hu, mul_zero]
    rw [inner_graphLaplacian] at hinner
    have hsq : ∀ e : E, coboundary src dst f.1 e = 0 := by
      intro e
      have h0 : coboundary src dst f.1 e * coboundary src dst f.1 e = 0 := by
        have hge : ∀ e' ∈ (Finset.univ : Finset E),
            0 ≤ coboundary src dst f.1 e' * coboundary src dst f.1 e' :=
          fun e' _ => mul_self_nonneg _
        exact (Finset.sum_eq_zero_iff_of_nonneg hge).mp hinner e (Finset.mem_univ e)
      exact mul_self_eq_zero.mp h0
    ext u
    have heq := hconn f.1 hsq u z0
    exact heq.trans f.2
  -- Step 2: By finite-dimensionality, `pinnedLaplacianMap` is surjective!
  have hsurj : Function.Surjective (pinnedLaplacianMap src dst z0) :=
    LinearMap.injective_iff_surjective.mp hinj
  let rhs : pinnedSubspace z0 :=
    ⟨fun u => if u = z0 then 0 else coboundaryAdj src dst ω u, by
      change (if z0 = z0 then 0 else _) = 0; simp⟩
  rcases hsurj rhs with ⟨Xsub, hXsub⟩
  -- Step 3: Recover the `z0` equation from `∑_u (L_Z X - d_Zᵀ ω)(u) = 0`.
  have hsum_adj : ∀ η : E → ℝ, ∑ u : V, coboundaryAdj src dst η u = 0 := by
    intro η
    have h1 := inner_coboundaryAdj src dst (fun _ => (1 : ℝ)) η
    simp only [one_mul, coboundary, sub_self, zero_mul, Finset.sum_const_zero] at h1
    exact h1
  have hXeq_ne : ∀ u : V, u ≠ z0 → graphLaplacian src dst Xsub.1 u = coboundaryAdj src dst ω u := by
    intro u hu
    have hu' := congrArg (fun g : pinnedSubspace z0 => g.1 u) hXsub
    simpa [pinnedLaplacianMap, rhs, hu] using hu'
  have hXeq : ∀ u : V, graphLaplacian src dst Xsub.1 u = coboundaryAdj src dst ω u := by
    intro u
    by_cases hu : u = z0
    · rw [hu]
      have htot : ∑ v : V, (graphLaplacian src dst Xsub.1 v - coboundaryAdj src dst ω v) = 0 := by
        rw [Finset.sum_sub_distrib, graphLaplacian, hsum_adj, hsum_adj, sub_self]
      have hsplit := Finset.add_sum_erase (Finset.univ : Finset V)
        (fun v => graphLaplacian src dst Xsub.1 v - coboundaryAdj src dst ω v)
        (Finset.mem_univ z0)
      have herase : ∑ v ∈ Finset.univ.erase z0,
          (graphLaplacian src dst Xsub.1 v - coboundaryAdj src dst ω v) = 0 := by
        refine Finset.sum_eq_zero fun v hv => ?_
        rw [hXeq_ne v (Finset.ne_of_mem_erase hv), sub_self]
      rw [herase, add_zero] at hsplit
      linarith
    · exact hXeq_ne u hu
  -- Step 4: Pythagoras / completing the square for any pinned `f`
  have hpyth : ∀ f : V → ℝ, f z0 = 0 →
      dirichletResidual src dst ω f =
        dirichletResidual src dst ω Xsub.1 + ∑ e : E, (coboundary src dst (f - Xsub.1) e) ^ 2 := by
    intro f _
    have hcross : ∑ e : E, coboundary src dst (f - Xsub.1) e * (coboundary src dst Xsub.1 e - ω e) = 0 := by
      have h1 : ∑ e : E, coboundary src dst (f - Xsub.1) e * (coboundary src dst Xsub.1 e - ω e) =
          (∑ e : E, coboundary src dst (f - Xsub.1) e * coboundary src dst Xsub.1 e) -
          (∑ e : E, coboundary src dst (f - Xsub.1) e * ω e) := by
        rw [← Finset.sum_sub_distrib]
        refine Finset.sum_congr rfl fun e _ => by ring
      rw [h1, ← inner_graphLaplacian, ← inner_coboundaryAdj, ← Finset.sum_sub_distrib]
      refine Finset.sum_eq_zero fun u _ => by rw [hXeq u, sub_self]
    unfold dirichletResidual
    rw [← Finset.sum_add_distrib]
    have hstep : ∑ e : E, (coboundary src dst f e - ω e) ^ 2 =
        ∑ e : E, ((coboundary src dst Xsub.1 e - ω e) ^ 2 +
          (coboundary src dst (f - Xsub.1) e) ^ 2 +
          2 * (coboundary src dst (f - Xsub.1) e * (coboundary src dst Xsub.1 e - ω e))) := by
      refine Finset.sum_congr rfl fun e _ => ?_
      have hlin : coboundary src dst f e =
          coboundary src dst Xsub.1 e + coboundary src dst (f - Xsub.1) e := by
        simp [coboundary]; ring
      rw [hlin]; ring
    rw [hstep, Finset.sum_add_distrib, ← Finset.mul_sum, hcross, mul_zero, add_zero]
  refine ⟨Xsub.1, ⟨Xsub.2, hXeq, hpyth⟩, ?_⟩
  -- Uniqueness: any other solution `Y` has `L₀(Y - X) = 0`, hence `Y = X`.
  intro Y ⟨hYz0, hYeq, _⟩
  let Ysub : pinnedSubspace z0 := ⟨Y, hYz0⟩
  have hYimg : pinnedLaplacianMap src dst z0 Ysub = rhs := by
    ext u
    change (if u = z0 then 0 else graphLaplacian src dst Y u) =
      (if u = z0 then 0 else coboundaryAdj src dst ω u)
    split_ifs
    · rfl
    · exact hYeq u
  have heq_sub : Ysub = Xsub := hinj (hYimg.trans hXsub.symm)
  exact congrArg Subtype.val heq_sub

/-- **Paper III, Theorem 3.3(2) (Exact Non-Abelian Diamond Parallelogram Closure):**
On any elementary 2-step Hasse diamond with links `(e₁, e₂, e₃, e₄)` carrying holonomies
in *any* (possibly non-abelian) group `G`:
1. The time soldering defect vanishes identically (`δ_□ X⁰ = ℓ + ℓ - ℓ - ℓ = 0`).
2. Whenever opposite sides carry equal holonomies `(h₁, h₂) = (h₄, h₃)`, both the spatial
   soldering defect `δ_□ X⃗` and the parallelogram holonomy `U_□ = h₁ h₂ h₃⁻¹ h₄⁻¹` vanish
   identically regardless of whether `h₁` and `h₃` commute. -/
theorem thm_3_3_diamond_parallelogram_closure {G : Type*} [Group G]
    (ℓ : ℝ) (hvec : G → Fin 3 → ℝ) (h1 h2 h3 h4 : G)
    (hopp1 : h1 = h4) (hopp2 : h2 = h3) :
    (ℓ + ℓ - ℓ - ℓ = 0) ∧
    (∀ k : Fin 3, ℓ * hvec h1 k + ℓ * hvec h2 k - ℓ * hvec h3 k - ℓ * hvec h4 k = 0) ∧
    (h1 * h2 * h3⁻¹ * h4⁻¹ = 1) := by
  subst hopp1; subst hopp2
  refine ⟨by ring, fun k => by ring, ?_⟩
  group

omit [Fintype V] in
/-- **Paper III, Theorem 3.3(3) (Exact Parallelogram Integrability):**
If `ω = d_Z Y` is an exact 1-cochain (zero circulation on every cycle), then the unique
pinned Poisson solution `X*` is `X*(u) = Y(u) - Y(z₀)`, achieving zero Dirichlet residual
`E[X*] = 0` and exact link reconstruction `X*(dst e) - X*(src e) = ω(e)` on every link. -/
theorem thm_3_3_exact_integrability
    (src dst : E → V) (z0 : V)
    (Y : V → ℝ) (ω : E → ℝ) (hexact : ∀ e : E, coboundary src dst Y e = ω e) :
    let X : V → ℝ := fun u => Y u - Y z0
    X z0 = 0 ∧
    (∀ e : E, coboundary src dst X e = ω e) ∧
    dirichletResidual src dst ω X = 0 ∧
    (∀ u : V, graphLaplacian src dst X u = coboundaryAdj src dst ω u) := by
  intro X
  have hcob : ∀ e : E, coboundary src dst X e = ω e := by
    intro e
    have : coboundary src dst X e = coboundary src dst Y e := by
      simp [X, coboundary]
    rw [this, hexact e]
  refine ⟨sub_self _, hcob, ?_, ?_⟩
  · unfold dirichletResidual
    refine Finset.sum_eq_zero fun e _ => by rw [hcob e, sub_self, zero_pow (by norm_num)]
  · intro u
    unfold graphLaplacian
    have hfun : coboundary src dst X = ω := funext hcob
    rw [hfun]

/-- **Paper III, Section 5 (Eq. 25 — Universal Single-Link Effective-Resistance Strain Law):**
If `ω = d_Z Y + δ · 1_{e₀}` perturbs an exact 1-cochain on a single link `e₀` by `δ`, and
`u₀` solves the unit-impulse Poisson equation `L_Z u₀ = d_Zᵀ (1_{e₀})` (`u₀ z₀ = 0`), then
`X*(u) = (Y u - Y z₀) + δ · u₀ u` solves `L_Z X* = d_Zᵀ ω` and its global harmonic strain
energy satisfies the exact universal quadratic Green's-function law
`E[X*] = δ² · (1 - (u₀(dst e₀) - u₀(src e₀))) = δ² · (1 - R_eff(e₀))`. -/
theorem sec5_single_link_greens_strain
    (src dst : E → V) [DecidableEq E] (z0 : V) (e0 : E)
    (Y u0 : V → ℝ) (δ : ℝ)
    (hu0_pin : u0 z0 = 0)
    (hu0_eq : ∀ u : V,
      graphLaplacian src dst u0 u = coboundaryAdj src dst (fun e => if e = e0 then 1 else 0) u) :
    let ω : E → ℝ := fun e => coboundary src dst Y e + if e = e0 then δ else 0
    let X : V → ℝ := fun u => (Y u - Y z0) + δ * u0 u
    X z0 = 0 ∧
    (∀ u : V, graphLaplacian src dst X u = coboundaryAdj src dst ω u) ∧
    dirichletResidual src dst ω X = δ ^ 2 * (1 - coboundary src dst u0 e0) := by
  intro ω X
  have hXpin : X z0 = 0 := by simp [X, hu0_pin]
  have hcobX : ∀ e : E, coboundary src dst X e = coboundary src dst Y e + δ * coboundary src dst u0 e := by
    intro e; simp [X, coboundary]; ring
  have hXeq : ∀ u : V, graphLaplacian src dst X u = coboundaryAdj src dst ω u := by
    intro u
    have hlin : graphLaplacian src dst X u =
        coboundaryAdj src dst (coboundary src dst Y) u + δ * graphLaplacian src dst u0 u := by
      unfold graphLaplacian coboundaryAdj
      simp_rw [hcobX, mul_add, Finset.sum_add_distrib, Finset.mul_sum]
      congr 1
      refine Finset.sum_congr rfl fun e _ => by ring
    rw [hlin, hu0_eq u]
    unfold coboundaryAdj
    simp_rw [ω, mul_add, Finset.sum_add_distrib, Finset.mul_sum]
    congr 1
    refine Finset.sum_congr rfl fun e _ => by split_ifs <;> ring
  have hu0_energy : ∑ e : E, (coboundary src dst u0 e) ^ 2 = coboundary src dst u0 e0 := by
    have h1 := inner_graphLaplacian src dst u0 u0
    simp_rw [hu0_eq] at h1
    rw [inner_coboundaryAdj] at h1
    have hsq : ∑ e : E, coboundary src dst u0 e * coboundary src dst u0 e =
        ∑ e : E, (coboundary src dst u0 e) ^ 2 :=
      Finset.sum_congr rfl fun e _ => (sq _).symm
    rw [← hsq, ← h1]
    simp
  have hres : dirichletResidual src dst ω X = δ ^ 2 * (1 - coboundary src dst u0 e0) := by
    unfold dirichletResidual
    have hdiff : ∀ e : E,
        (coboundary src dst X e - ω e) ^ 2 =
          δ ^ 2 * (coboundary src dst u0 e) ^ 2 -
          2 * δ ^ 2 * (if e = e0 then coboundary src dst u0 e else 0) +
          (if e = e0 then δ ^ 2 else 0) := by
      intro e
      rw [hcobX e]
      simp only [ω]
      split_ifs <;> ring
    simp_rw [hdiff, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
    rw [hu0_energy]
    simp
    ring
  exact ⟨hXpin, hXeq, hres⟩

end HodgeSoldering

/-! ### Section 3.3: Theorem 3.4 — Exact Icosahedral Spherical 5-Design Isotropy on `S²` -/

/-- **Paper III, Theorem 3.4 (Exact `A₅` Spherical Harmonic Multiplicity Vanishing):**
Using `χ_ℓ(θ) = sin((ℓ + 1/2)θ) / sin(θ/2)` across the 5 conjugacy classes of `I ≅ A₅`,
the multiplicities of `A₅`-invariant spherical harmonics vanish at `ℓ = 2` and `ℓ = 4`:
`dim H₂(S²)^{A₅} = (1·5 + 15·1 + 20·(-1) + 12·0 + 12·0)/60 = 0` and
`dim H₄(S²)^{A₅} = (1·9 + 15·1 + 20·0 + 12·(-1) + 12·(-1))/60 = 0`. -/
theorem thm_3_4_A5_harmonic_multiplicity :
    (Real.sin ((2 + 1 / 2 : ℝ) * (2 * Real.pi / 5)) / Real.sin (Real.pi / 5) = 0) ∧
    (Real.sin ((2 + 1 / 2 : ℝ) * (4 * Real.pi / 5)) / Real.sin (2 * Real.pi / 5) = 0) ∧
    (Real.sin ((4 + 1 / 2 : ℝ) * (2 * Real.pi / 3)) / Real.sin (Real.pi / 3) = 0) ∧
    (Real.sin ((4 + 1 / 2 : ℝ) * (2 * Real.pi / 5)) / Real.sin (Real.pi / 5) = -1) ∧
    (Real.sin ((4 + 1 / 2 : ℝ) * (4 * Real.pi / 5)) / Real.sin (2 * Real.pi / 5) = -1) ∧
    ((1 * 5 + 15 * 1 + 20 * (-1) + 12 * 0 + 12 * 0 : ℚ) / 60 = 0) ∧
    ((1 * 9 + 15 * 1 + 20 * 0 + 12 * (-1) + 12 * (-1) : ℚ) / 60 = 0) := by
  have hs1 : Real.sin (Real.pi / 5) ≠ 0 := ne_of_gt <|
    Real.sin_pos_of_pos_of_lt_pi (by positivity) (by linarith [Real.pi_pos])
  have hs2 : Real.sin (2 * Real.pi / 5) ≠ 0 := ne_of_gt <|
    Real.sin_pos_of_pos_of_lt_pi (by positivity) (by linarith [Real.pi_pos])
  have hs3 : Real.sin (Real.pi / 3) ≠ 0 := ne_of_gt <|
    Real.sin_pos_of_pos_of_lt_pi (by positivity) (by linarith [Real.pi_pos])
  refine ⟨?_, ?_, ?_, ?_, ?_, by norm_num, by norm_num⟩
  · rw [show (2 + 1 / 2 : ℝ) * (2 * Real.pi / 5) = Real.pi by ring, Real.sin_pi, zero_div]
  · rw [show (2 + 1 / 2 : ℝ) * (4 * Real.pi / 5) = 2 * Real.pi by ring, Real.sin_two_pi, zero_div]
  · rw [show (4 + 1 / 2 : ℝ) * (2 * Real.pi / 3) = 3 * Real.pi by ring]
    have h3pi : Real.sin (3 * Real.pi) = 0 := by
      rw [show (3 : ℝ) * Real.pi = 2 * Real.pi + Real.pi by ring,
        Real.sin_add_pi, Real.sin_two_pi, neg_zero]
    rw [h3pi, zero_div]
  · rw [show (4 + 1 / 2 : ℝ) * (2 * Real.pi / 5) = 2 * Real.pi - Real.pi / 5 by ring,
      Real.sin_two_pi_sub]
    exact neg_div_self hs1
  · rw [show (4 + 1 / 2 : ℝ) * (4 * Real.pi / 5) = 4 * Real.pi - 2 * Real.pi / 5 by ring]
    have h4pi : Real.sin (4 * Real.pi - 2 * Real.pi / 5) = -Real.sin (2 * Real.pi / 5) := by
      rw [show 4 * Real.pi - 2 * Real.pi / 5 = (2 * Real.pi - 2 * Real.pi / 5) + 2 * Real.pi by ring,
        Real.sin_add_two_pi, Real.sin_two_pi_sub]
    rw [h4pi]
    exact neg_div_self hs2

/-- Spatial coordinate accessor `k ∈ {0, 1, 2}` of a doubled `600`-cell vertex `y ∈ ℤ[φ]^4`. -/
def spatialG (y : Vec4G) : Fin 3 → GoldenInt
  | 0 => y.x1
  | 1 => y.x2
  | 2 => y.x3

/-- Kronecker delta as an integer (`1` if `i = j`, `0` otherwise). -/
def kronInt (i j : Fin 3) : ℤ := if i = j then 1 else 0

/-- Exact kernel checker for all degree `1..5` isotropic Cartesian moment tensors
(Paper III Eqs. 19–20) on a non-central conjugacy class `C` with doubled spatial norm
squared `normSqG = y₁² + y₂² + y₃² ∈ ℤ[φ]`. -/
def checkShell5Design (C : List Vec4G) (normSqG : GoldenInt) : Bool :=
  let cardG := GoldenInt.ofInt C.length
  let idx : List (Fin 3) := [0, 1, 2]
  -- Degree 1: ∑ y_i = 0
  let ok1 := idx.all fun i =>
    (C.map fun y => spatialG y i).sum == 0
  -- Degree 2: 3 ∑ y_i y_j = |C| · normSqG · δ_{ij}
  let ok2 := idx.all fun i => idx.all fun j =>
    GoldenInt.ofInt 3 * (C.map fun y => spatialG y i * spatialG y j).sum ==
      cardG * normSqG * GoldenInt.ofInt (kronInt i j)
  -- Degree 3: ∑ y_i y_j y_k = 0
  let ok3 := idx.all fun i => idx.all fun j => idx.all fun k =>
    (C.map fun y => spatialG y i * spatialG y j * spatialG y k).sum == 0
  -- Degree 4: 15 ∑ y_i y_j y_k y_l = |C| · normSqG² · (δ_{ij}δ_{kl} + δ_{ik}δ_{jl} + δ_{il}δ_{jk})
  let ok4 := idx.all fun i => idx.all fun j => idx.all fun k => idx.all fun l =>
    let iso := kronInt i j * kronInt k l + kronInt i k * kronInt j l + kronInt i l * kronInt j k
    GoldenInt.ofInt 15 * (C.map fun y =>
      spatialG y i * spatialG y j * spatialG y k * spatialG y l).sum ==
      cardG * normSqG * normSqG * GoldenInt.ofInt iso
  -- Degree 5: ∑ y_{i1} y_{i2} y_{i3} y_{i4} y_{i5} = 0
  let ok5 := idx.all fun i1 => idx.all fun i2 => idx.all fun i3 =>
    idx.all fun i4 => idx.all fun i5 =>
      (C.map fun y =>
        spatialG y i1 * spatialG y i2 * spatialG y i3 * spatialG y i4 * spatialG y i5).sum == 0
  ok1 && ok2 && ok3 && ok4 && ok5

lemma checkShell5Design_12a : checkShell5Design class12a ⟨3, -1⟩ = true := by decide
lemma checkShell5Design_12c : checkShell5Design class12c ⟨3, -1⟩ = true := by decide
lemma checkShell5Design_20a : checkShell5Design class20a (GoldenInt.ofInt 3) = true := by decide
lemma checkShell5Design_20b : checkShell5Design class20b (GoldenInt.ofInt 3) = true := by decide
lemma checkShell5Design_12b : checkShell5Design class12b ⟨2, 1⟩ = true := by decide
lemma checkShell5Design_12d : checkShell5Design class12d ⟨2, 1⟩ = true := by decide
set_option maxHeartbeats 800000 in
lemma checkShell5Design_30a : checkShell5Design class30a (GoldenInt.ofInt 4) = true := by decide

/-- Unit spatial soldering direction `n̂(y) = h⃗ / ‖h⃗‖ ∈ S²` on a shell of doubled norm squared `s`. -/
noncomputable def unitDirOfShell (normSqG : GoldenInt) (y : Vec4G) (i : Fin 3) : ℝ :=
  GoldenInt.toReal (spatialG y i) / Real.sqrt (GoldenInt.toReal normSqG)

private lemma shell_5design_tensors_of_check (C : List Vec4G) (normSqG : GoldenInt)
    (hcard : 0 < C.length) (hnorm : 0 < GoldenInt.toReal normSqG)
    (hchk : checkShell5Design C normSqG = true) :
    let nhat := unitDirOfShell normSqG
    let invC : ℝ := (1 : ℝ) / (C.length : ℝ)
    (∀ i : Fin 3, invC * (C.map fun y => nhat y i).sum = 0) ∧
    (∀ i j : Fin 3, invC * (C.map fun y => nhat y i * nhat y j).sum =
      (1 / 3 : ℝ) * (kronInt i j : ℝ)) ∧
    (∀ i j k : Fin 3, invC * (C.map fun y => nhat y i * nhat y j * nhat y k).sum = 0) ∧
    (∀ i j k l : Fin 3,
      invC * (C.map fun y => nhat y i * nhat y j * nhat y k * nhat y l).sum =
      (1 / 15 : ℝ) * ((kronInt i j * kronInt k l + kronInt i k * kronInt j l +
        kronInt i l * kronInt j k : ℤ) : ℝ)) ∧
    (∀ i1 i2 i3 i4 i5 : Fin 3,
      invC * (C.map fun y =>
        nhat y i1 * nhat y i2 * nhat y i3 * nhat y i4 * nhat y i5).sum = 0) := by
  intro nhat invC
  have hchk' := hchk
  simp only [checkShell5Design, Bool.and_eq_true, List.all_eq_true, beq_iff_eq] at hchk'
  rcases hchk' with ⟨⟨⟨⟨hok1, hok2⟩, hok3⟩, hok4⟩, hok5⟩
  have hmem : ∀ i : Fin 3, i ∈ ([0, 1, 2] : List (Fin 3)) := by decide
  have hmapR : ∀ (L : List Vec4G) (g : Vec4G → GoldenInt),
      (L.map fun y => GoldenInt.toReal (g y)).sum = GoldenInt.toReal (L.map g).sum := by
    intro L g
    induction L with
    | nil => simp
    | cons y ys ih => simp [List.map_cons, List.sum_cons, map_add, ih]
  have hpull : ∀ (L : List Vec4G) (K : ℝ) (f : Vec4G → ℝ),
      (L.map fun y => K * f y).sum = K * (L.map f).sum := by
    intro L K f
    induction L with
    | nil => simp
    | cons y ys ih => simp [List.map_cons, List.sum_cons, mul_add, ih]
  set r : ℝ := Real.sqrt (GoldenInt.toReal normSqG)
  have hr_pos : 0 < r := Real.sqrt_pos.mpr hnorm
  have hr_ne : r ≠ 0 := ne_of_gt hr_pos
  have hr_sq : r ^ 2 = GoldenInt.toReal normSqG := Real.sq_sqrt hnorm.le
  have hc_ne : (C.length : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hcard.ne'
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · intro i
    have hG := hok1 i (hmem i)
    have hrew : (C.map fun y => nhat y i).sum =
        r⁻¹ * (C.map fun y => GoldenInt.toReal (spatialG y i)).sum := by
      rw [← hpull]
      congr 1; ext y; simp [nhat, unitDirOfShell, div_eq_inv_mul, r]
    rw [hrew, hmapR, hG, map_zero, mul_zero, mul_zero]
  · intro i j
    have hG := hok2 i (hmem i) j (hmem j)
    have hR := congrArg GoldenInt.toReal hG
    simp only [map_mul, GoldenInt.toReal_ofInt, Int.cast_ofNat, Int.cast_natCast] at hR
    have hrew : (C.map fun y => nhat y i * nhat y j).sum =
        (r ^ 2)⁻¹ * (C.map fun y => GoldenInt.toReal (spatialG y i * spatialG y j)).sum := by
      rw [← hpull]
      congr 1
      refine List.map_congr_left fun y _ => ?_
      simp only [nhat, unitDirOfShell, map_mul]
      change GoldenInt.toReal (spatialG y i) / r * (GoldenInt.toReal (spatialG y j) / r) =
        (r ^ 2)⁻¹ * (GoldenInt.toReal (spatialG y i) * GoldenInt.toReal (spatialG y j))
      ring
    rw [hrew, hmapR, hr_sq]
    have hs : GoldenInt.toReal (C.map fun y => spatialG y i * spatialG y j).sum =
        (C.length : ℝ) * GoldenInt.toReal normSqG * (kronInt i j : ℝ) / 3 := by
      linarith
    rw [hs]
    simp only [invC]
    have hnorm_ne : GoldenInt.toReal normSqG ≠ 0 := ne_of_gt hnorm
    field_simp [hc_ne, hnorm_ne]
  · intro i j k
    have hG := hok3 i (hmem i) j (hmem j) k (hmem k)
    have hrew : (C.map fun y => nhat y i * nhat y j * nhat y k).sum =
        (r ^ 3)⁻¹ * (C.map fun y =>
          GoldenInt.toReal (spatialG y i * spatialG y j * spatialG y k)).sum := by
      rw [← hpull]
      congr 1
      refine List.map_congr_left fun y _ => ?_
      simp only [nhat, unitDirOfShell, map_mul]
      change GoldenInt.toReal (spatialG y i) / r * (GoldenInt.toReal (spatialG y j) / r) *
          (GoldenInt.toReal (spatialG y k) / r) =
        (r ^ 3)⁻¹ * (GoldenInt.toReal (spatialG y i) * GoldenInt.toReal (spatialG y j) *
          GoldenInt.toReal (spatialG y k))
      ring
    rw [hrew, hmapR, hG, map_zero, mul_zero, mul_zero]
  · intro i j k l
    have hG := hok4 i (hmem i) j (hmem j) k (hmem k) l (hmem l)
    have hR := congrArg GoldenInt.toReal hG
    simp only [map_mul, GoldenInt.toReal_ofInt, Int.cast_ofNat, Int.cast_natCast] at hR
    have hrew : (C.map fun y => nhat y i * nhat y j * nhat y k * nhat y l).sum =
        (r ^ 4)⁻¹ * (C.map fun y =>
          GoldenInt.toReal (spatialG y i * spatialG y j * spatialG y k * spatialG y l)).sum := by
      rw [← hpull]
      congr 1
      refine List.map_congr_left fun y _ => ?_
      simp only [nhat, unitDirOfShell, map_mul]
      change GoldenInt.toReal (spatialG y i) / r * (GoldenInt.toReal (spatialG y j) / r) *
          (GoldenInt.toReal (spatialG y k) / r) * (GoldenInt.toReal (spatialG y l) / r) =
        (r ^ 4)⁻¹ * (GoldenInt.toReal (spatialG y i) * GoldenInt.toReal (spatialG y j) *
          GoldenInt.toReal (spatialG y k) * GoldenInt.toReal (spatialG y l))
      ring
    rw [hrew, hmapR]
    have hr4 : r ^ 4 = GoldenInt.toReal normSqG ^ 2 := by
      rw [show (4 : ℕ) = 2 * 2 by rfl, pow_mul, hr_sq]
    rw [hr4]
    have hs : GoldenInt.toReal
        (C.map fun y => spatialG y i * spatialG y j * spatialG y k * spatialG y l).sum =
        (C.length : ℝ) * GoldenInt.toReal normSqG ^ 2 *
          ((kronInt i j * kronInt k l + kronInt i k * kronInt j l +
            kronInt i l * kronInt j k : ℤ) : ℝ) / 15 := by
      nlinarith
    rw [hs]
    simp only [invC]
    have hnorm_ne : GoldenInt.toReal normSqG ≠ 0 := ne_of_gt hnorm
    field_simp [hc_ne, hnorm_ne]
  · intro i1 i2 i3 i4 i5
    have hG := hok5 i1 (hmem i1) i2 (hmem i2) i3 (hmem i3) i4 (hmem i4) i5 (hmem i5)
    have hrew : (C.map fun y =>
        nhat y i1 * nhat y i2 * nhat y i3 * nhat y i4 * nhat y i5).sum =
        (r ^ 5)⁻¹ * (C.map fun y =>
          GoldenInt.toReal (spatialG y i1 * spatialG y i2 * spatialG y i3 *
            spatialG y i4 * spatialG y i5)).sum := by
      rw [← hpull]
      congr 1
      refine List.map_congr_left fun y _ => ?_
      simp only [nhat, unitDirOfShell, map_mul]
      change GoldenInt.toReal (spatialG y i1) / r * (GoldenInt.toReal (spatialG y i2) / r) *
          (GoldenInt.toReal (spatialG y i3) / r) * (GoldenInt.toReal (spatialG y i4) / r) *
          (GoldenInt.toReal (spatialG y i5) / r) =
        (r ^ 5)⁻¹ * (GoldenInt.toReal (spatialG y i1) * GoldenInt.toReal (spatialG y i2) *
          GoldenInt.toReal (spatialG y i3) * GoldenInt.toReal (spatialG y i4) *
          GoldenInt.toReal (spatialG y i5))
      ring
    rw [hrew, hmapR, hG, map_zero, mul_zero, mul_zero]

/-- **Paper III, Theorem 3.4 (Exact Spherical 5-Design Tensor Isotropy on All 7 Non-Central Shells):**
Every non-central conjugacy class `C ∈ {12_a, 12_c, 20_a, 20_b, 12_b, 12_d, 30_a}` of `2I`
satisfies all five exact isotropic `SO(3)` Cartesian moment tensor identities (Eqs. 19–20):
`⟨n̂_i⟩ = 0`, `⟨n̂_i n̂_j⟩ = (1/3) δ_{ij}`, `⟨n̂_i n̂_j n̂_k⟩ = 0`,
`⟨n̂_i n̂_j n̂_k n̂_l⟩ = (1/15)(δ_{ij}δ_{kl} + δ_{ik}δ_{jl} + δ_{il}δ_{jk})`, and
`⟨n̂_{i₁} n̂_{i₂} n̂_{i₃} n̂_{i₄} n̂_{i₅}⟩ = 0`. -/
theorem thm_3_4_icosahedral_spherical_5_design_all_shells :
    ∀ p ∈ [ (class12a, (⟨3, -1⟩ : GoldenInt)),
            (class12c, (⟨3, -1⟩ : GoldenInt)),
            (class20a, GoldenInt.ofInt 3),
            (class20b, GoldenInt.ofInt 3),
            (class12b, (⟨2, 1⟩ : GoldenInt)),
            (class12d, (⟨2, 1⟩ : GoldenInt)),
            (class30a, GoldenInt.ofInt 4) ],
      let C := p.1
      let nhat := unitDirOfShell p.2
      let invC : ℝ := (1 : ℝ) / (C.length : ℝ)
      (∀ i : Fin 3, invC * (C.map fun y => nhat y i).sum = 0) ∧
      (∀ i j : Fin 3, invC * (C.map fun y => nhat y i * nhat y j).sum =
        (1 / 3 : ℝ) * (kronInt i j : ℝ)) ∧
      (∀ i j k : Fin 3, invC * (C.map fun y => nhat y i * nhat y j * nhat y k).sum = 0) ∧
      (∀ i j k l : Fin 3,
        invC * (C.map fun y => nhat y i * nhat y j * nhat y k * nhat y l).sum =
        (1 / 15 : ℝ) * ((kronInt i j * kronInt k l + kronInt i k * kronInt j l +
          kronInt i l * kronInt j k : ℤ) : ℝ)) ∧
      (∀ i1 i2 i3 i4 i5 : Fin 3,
        invC * (C.map fun y =>
          nhat y i1 * nhat y i2 * nhat y i3 * nhat y i4 * nhat y i5).sum = 0) := by
  have hpos3m : 0 < GoldenInt.toReal ⟨3, -1⟩ := by
    have : GoldenInt.toReal ⟨3, -1⟩ = ((3 : ℤ) : ℝ) + ((-1 : ℤ) : ℝ) * phi := rfl
    rw [this]; push_cast
    have hlt : phi < 2 := by
      unfold phi
      have h9 : Real.sqrt 9 = 3 := by
        rw [show (9 : ℝ) = 3 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
      have h5 : Real.sqrt 5 < 3 := by
        rw [← h9]; exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
      linarith
    linarith
  have hpos2p : 0 < GoldenInt.toReal ⟨2, 1⟩ := by
    have : GoldenInt.toReal ⟨2, 1⟩ = ((2 : ℤ) : ℝ) + ((1 : ℤ) : ℝ) * phi := rfl
    rw [this]; push_cast
    linarith [phi_pos]
  intro p hp
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hp
  rcases hp with rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · exact shell_5design_tensors_of_check class12a ⟨3, -1⟩ (by decide) hpos3m checkShell5Design_12a
  · exact shell_5design_tensors_of_check class12c ⟨3, -1⟩ (by decide) hpos3m checkShell5Design_12c
  · exact shell_5design_tensors_of_check class20a (GoldenInt.ofInt 3) (by decide)
      (by simp) checkShell5Design_20a
  · exact shell_5design_tensors_of_check class20b (GoldenInt.ofInt 3) (by decide)
      (by simp) checkShell5Design_20b
  · exact shell_5design_tensors_of_check class12b ⟨2, 1⟩ (by decide) hpos2p checkShell5Design_12b
  · exact shell_5design_tensors_of_check class12d ⟨2, 1⟩ (by decide) hpos2p checkShell5Design_12d
  · exact shell_5design_tensors_of_check class30a (GoldenInt.ofInt 4) (by decide)
      (by simp) checkShell5Design_30a

/-- **Paper III, Section 4.1 (Contrast with 3D Cubic Lattice):**
On the 6 cubic axis vectors `±e_i ∈ S²`, the fourth-moment tensor gives `1/3` on the diagonal
(vs. `1/5` isotropic) and `0` off-diagonal `i = j ≠ k = l` (vs. `1/15`, a `100%` violation). -/
def cubicAxes3D : List (Fin 3 → ℝ) :=
  [ ![1, 0, 0], ![-1, 0, 0], ![0, 1, 0], ![0, -1, 0], ![0, 0, 1], ![0, 0, -1] ]

theorem sec4_1_cubic_3d_fourth_moment_violation :
    ((1 / 6 : ℝ) * (cubicAxes3D.map fun v => v 0 ^ 4).sum = 1 / 3) ∧
    ((1 / 6 : ℝ) * (cubicAxes3D.map fun v => v 0 ^ 2 * v 1 ^ 2).sum = 0) ∧
    ((1 / 3 : ℝ) ≠ 1 / 5) ∧ ((0 : ℝ) ≠ 1 / 15) := by
  simp [cubicAxes3D]
  norm_num

/-! ### Section 5 (Eq. 24): Four Non-Commuting Icosahedral Generators and 4D Volume Determinant -/

/-- The four explicit `12_a` icosahedral generators `g₀, g₁, g₂, g₃` of Paper III Eq. (24). -/
def exp1GenVec : Fin 4 → Vec4G
  | 0 => ⟨GoldenInt.phiG, -1, -GoldenInt.phiInvG, 0⟩
  | 1 => ⟨GoldenInt.phiG, -1,  GoldenInt.phiInvG, 0⟩
  | 2 => ⟨GoldenInt.phiG,  0, -1, -GoldenInt.phiInvG⟩
  | 3 => ⟨GoldenInt.phiG, -GoldenInt.phiInvG, 0, -1⟩

/-- The `4 × 4` soldered displacement matrix `[ΔX^α(g_μ)]` of Paper III Section 5. -/
noncomputable def exp1DispMatrix (ℓ : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  Matrix.of fun μ α =>
    match α with
    | 0 => ℓ
    | 1 => ℓ * spatialVec (exp1GenVec μ) 0
    | 2 => ℓ * spatialVec (exp1GenVec μ) 1
    | 3 => ℓ * spatialVec (exp1GenVec μ) 2

/-- **Paper III, Section 5 (Eq. 24 — Non-Commuting Generators & 4D Volume Determinant):**
1. All four generators `g₀, g₁, g₂, g₃` belong to the minimal-angle conjugacy class `12_a`.
2. All six distinct pairs `(g_μ, g_ν)` (`μ ≠ ν`) fail to commute in `SU(2)`.
3. Their `4 × 4` displacement matrix has exact determinant `(1/2) φ⁻³ ℓ⁴ > 0` for all `ℓ > 0`. -/
theorem sec5_four_icosahedral_generators_det (ℓ : ℝ) (hℓ : 0 < ℓ) :
    (∀ μ : Fin 4, exp1GenVec μ ∈ class12a) ∧
    (∀ μ ν : Fin 4, μ ≠ ν →
      su2OfQuat (phi / 2) (spatialVec (exp1GenVec μ)) *
        su2OfQuat (phi / 2) (spatialVec (exp1GenVec ν)) ≠
      su2OfQuat (phi / 2) (spatialVec (exp1GenVec ν)) *
        su2OfQuat (phi / 2) (spatialVec (exp1GenVec μ))) ∧
    ((exp1DispMatrix ℓ).det = (1 / 2 : ℝ) * (phi⁻¹) ^ 3 * ℓ ^ 4) ∧
    (0 < (exp1DispMatrix ℓ).det) := by
  have hmem : ∀ μ : Fin 4, exp1GenVec μ ∈ class12a := by decide
  have hsq : phi ^ 2 = phi + 1 := phi_sq
  have hinv : phi⁻¹ = phi - 1 := phi_inv_eq
  have hp_pos : 0 < phi := phi_pos
  have hpi_pos : 0 < phi⁻¹ := inv_pos.mpr hp_pos
  -- Non-commutativity: `[U_μ, U_ν] = 0 ↔ h⃗_μ × h⃗_ν = 0`; check cross product ≠ 0 on all 6 pairs!
  have hnc : ∀ μ ν : Fin 4, μ ≠ ν →
      su2OfQuat (phi / 2) (spatialVec (exp1GenVec μ)) *
        su2OfQuat (phi / 2) (spatialVec (exp1GenVec ν)) ≠
      su2OfQuat (phi / 2) (spatialVec (exp1GenVec ν)) *
        su2OfQuat (phi / 2) (spatialVec (exp1GenVec μ)) := by
    intro μ ν hne hcomm
    -- Compare the `(0, 0)` and `(0, 1)` entries of `U_μ U_ν - U_ν U_μ`
    have h00 := congrFun (congrFun hcomm 0) 0
    have h01 := congrFun (congrFun hcomm 0) 1
    have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
    have hI3 : Complex.I ^ 3 = -Complex.I := by
      rw [show (3 : ℕ) = 2 + 1 by rfl, pow_succ, hI2]; ring
    have h00' : (spatialVec (exp1GenVec μ) 0 : ℂ) * (spatialVec (exp1GenVec ν) 1 : ℂ) =
        (spatialVec (exp1GenVec μ) 1 : ℂ) * (spatialVec (exp1GenVec ν) 0 : ℂ) := by
      simp only [su2OfQuat, pauliMat, Matrix.mul_apply, Fin.sum_univ_two, Matrix.sub_apply,
        Matrix.add_apply, Matrix.smul_apply, Matrix.one_apply, smul_eq_mul,
        Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one,
        ite_true, show (0 : Fin 2) ≠ 1 by decide, show (1 : Fin 2) ≠ 0 by decide, ite_false] at h00
      have hsub := sub_eq_zero.mpr h00
      ring_nf at hsub
      simp only [hI3] at hsub
      have hdiff : (2 * Complex.I) *
          ((spatialVec (exp1GenVec μ) 0 : ℂ) * (spatialVec (exp1GenVec ν) 1 : ℂ) -
           (spatialVec (exp1GenVec μ) 1 : ℂ) * (spatialVec (exp1GenVec ν) 0 : ℂ)) = 0 := by
        linear_combination -hsub
      have h2I : (2 : ℂ) * Complex.I ≠ 0 := mul_ne_zero (by norm_num) Complex.I_ne_zero
      exact sub_eq_zero.mp ((mul_eq_zero.mp hdiff).resolve_left h2I)
    have hcross_z : spatialVec (exp1GenVec μ) 0 * spatialVec (exp1GenVec ν) 1 =
        spatialVec (exp1GenVec μ) 1 * spatialVec (exp1GenVec ν) 0 := by
      exact_mod_cast h00'
    have hcross_x : spatialVec (exp1GenVec μ) 1 * spatialVec (exp1GenVec ν) 2 =
        spatialVec (exp1GenVec μ) 2 * spatialVec (exp1GenVec ν) 1 := by
      simp only [su2OfQuat, pauliMat, Matrix.mul_apply, Fin.sum_univ_two, Matrix.sub_apply,
        Matrix.add_apply, Matrix.smul_apply, Matrix.one_apply, smul_eq_mul,
        Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one,
        ite_true, show (0 : Fin 2) ≠ 1 by decide, ite_false] at h01
      have hsub := sub_eq_zero.mpr h01
      ring_nf at hsub
      simp only [hI2, hI3] at hsub
      have him := congrArg Complex.im hsub
      simp only [Complex.add_im, Complex.sub_im, Complex.mul_im, Complex.neg_im,
        Complex.ofReal_re, Complex.ofReal_im, Complex.I_im,
        Complex.one_im, Complex.zero_im, Complex.im_ofNat, Complex.re_ofNat] at him
      linarith
    fin_cases μ <;> fin_cases ν
    all_goals first
      | exact hne rfl
      | (simp [exp1GenVec, spatialVec, GoldenInt.toReal_phiInvG] at hcross_z hcross_x; done)
      | (simp [exp1GenVec, spatialVec, GoldenInt.toReal_phiInvG] at hcross_z hcross_x;
         nlinarith [hsq, hinv, hp_pos, hpi_pos])
  have hdet : (exp1DispMatrix ℓ).det = (1 / 2 : ℝ) * (phi⁻¹) ^ 3 * ℓ ^ 4 := by
    rw [Matrix.det_succ_row_zero]
    simp [Fin.sum_univ_four, Matrix.det_fin_three, Matrix.submatrix_apply,
      Fin.succAbove, Fin.castSucc, exp1DispMatrix, exp1GenVec, spatialVec]
    have hpi3 : (phi⁻¹) ^ 3 = 2 * phi - 3 := by rw [hinv]; nlinarith [hsq]
    have hpi2 : (phi⁻¹) ^ 2 = 2 - phi := by rw [hinv]; nlinarith [hsq]
    rw [← inv_pow]
    ring_nf
    rw [hpi3, hpi2, hinv]
    ring
  refine ⟨hmem, hnc, hdet, ?_⟩
  rw [hdet]
  positivity

end DiscretePhysics.Paper3
