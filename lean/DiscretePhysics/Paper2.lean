module

public import DiscretePhysics.FiniteDesignGroups
public import DiscretePhysics.Paper1Section2
public import DiscretePhysics.Paper1Sections3to6
public import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
public import Mathlib.Data.Nat.Factorial.DoubleFactorial
public import Mathlib.LinearAlgebra.Matrix.Block
public import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.LinearCombination

/-!
# Paper II: Numerical Poset Collider, 600-Cell Spherical 11-Design, and Exact Identities

This module formalizes the mathematical theorems and exact algebraic/geometric
identities of Paper II (`docs/paper2.tex`):

* **Section 2.1 (`sec2_1_tetrahedral_cubic_lattice`, `sec2_1_elser_sloane_E8_gram`,
  `sec2_1_w120_window_radius`):**
  - Regular-tetrahedron sum `∑ e_a = 0`, norm squared `3`, and pairwise dot product `-1`
    for the 4D tetrahedral-cubic lattice.
  - Exact Elser–Sloane `E_8 → H_4 ⊕ H_4'` cut-and-project basis `b_1, ..., b_8 ∈ ℝ^8`
    from Paper II Eq. (2): proof directly over `ℝ` that the `8 × 8` Gram matrix equals
    the unimodular `E_8` Cartan matrix with `det G = 1`.
  - Exact `W_{120}` acceptance-window radius `r_W = c_⊥ / √2 = 1 / √(1 + φ²)` and
    short-bond exclusion inequality `2 r_W √8 / φ² < c_⊥ φ`.
* **Section 2.2 (`continuum_S3_even_moment`, `thm_2_1_600cell_spherical_11_design`,
  `sec2_2_hypercubic_grid_anisotropy`):**
  - Exact continuum `SO(4)`-invariant `S^3` integral
    `(2 / π) ∫_0^π cos^(2m) θ sin² θ dθ = 2 (2m - 1)!! / (2m + 2)!!`
    (`= 1/4, 1/8, 5/64, 7/128, 21/512` for `m = 1..5`).
  - Explicit 120-vertex `600`-cell `V_{600} ⊂ S^3` (distinct, unit norm), and proof of
    **Theorem 2.1** (`thm_2_1_600cell_spherical_11_design`) that for *every* unit vector
    `n ∈ S^3`, all even directional moments `2m ∈ {2, 4, 6, 8, 10}` equal the continuum
    `S^3` integral identically and all odd moments `2m - 1 ∈ {1, 3, 5, 7, 9, 11}` vanish.
  - Contrast with the 4D hypercubic 8-axis set (`1/4` for all `2m ≥ 2`, failing at `2m = 4`).
* **Sections 2.3 & 3 (`sec2_3_myrheim_meyer_4d`, `sec3_mcmc_action_group_invariants`):**
  - Exact 4D Myrheim–Meyer ordering fraction `f(4) = 1/10` and KR-melting action group
    invariants (`|Z(2I)| = 2`, `|Z(Σ(216×3))| = 3`, `|Z(2I)|·|Z(Σ(216×3))| = 6`,
    `|G⋆ᵃᵇ| = 81`, `|G₃ᵃᵇ| = 27`, `C(4,2) = 6`).
* **Section 4 (`sec4_voronoi_dirac_self_adjoint`, `sec4_voronoi_dirac_divergence_free`,
  `sec4_voronoi_speed_tensor_trace`, `sec4_exp3_peter_weyl_branching`):**
  - Exact self-adjointness of the Voronoi chiral Dirac Hamiltonian in `⟨·, ·⟩_V`,
    divergence-free annihilation of constant spinors, and local speed-tensor trace `= 3`.
  - Exact Peter–Weyl color branching ratios `1/9` (singlet) and `8/9` (octet) and
    `(4!)² = 576` incoming/outgoing link permutations.
* **Sections 5 & 6 (`sec5_plancherel_2I_spectral_gap`, `sec6_delta27_flavon_multiplicity`,
  `sec6_pendleton_ross_and_light_cancellation`):**
  - Exact spectral ordering of all 8 non-trivial `2I` Plancherel eigenvalues on class `12_a`
    for all `ε ∈ (0, 1)`, showing `λ_{2_L}` strictly dominates `λ_{3_{+1}}` and all others.
  - Direct verification on `Delta27` that `⟨Δ[9] ⊗ χ_{p,q}, Δ[9]⟩_{Δ(27)_f} = 1` for all
    9 abelian characters `χ_{p,q}` of `Δ(27)_f`.
  - Exact Pendleton–Ross quasi-fixed point `N_ch y_t² = (16/9) g_3²` and light-generation
    `H_d` wavefunction-trace cancellation.
-/

@[expose] public section

namespace DiscretePhysics.Paper2

open scoped BigOperators Matrix Real
open Matrix
open DiscretePhysics.FiniteDesignGroups
open DiscretePhysics.Paper1Sections3to6

/-! ### Golden Ratio Ring `ℤ[φ]` and Real Embedding -/

/-- The golden ratio `φ = (1 + √5) / 2`. -/
noncomputable def phi : ℝ := (1 + Real.sqrt 5) / 2

lemma phi_pos : 0 < phi := by
  unfold phi
  have h5 : (0 : ℝ) < Real.sqrt 5 := Real.sqrt_pos.mpr (by norm_num)
  linarith

lemma phi_gt_one : 1 < phi := by
  unfold phi
  have h5 : (1 : ℝ) < Real.sqrt 5 := by
    rw [← Real.sqrt_one]
    exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
  linarith

lemma phi_sq : phi ^ 2 = phi + 1 := by
  unfold phi
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  nlinarith

lemma phi_inv_eq : phi⁻¹ = phi - 1 := by
  have hp : phi ≠ 0 := ne_of_gt phi_pos
  field_simp [hp]
  linarith [phi_sq]

lemma phi_add_inv : phi + phi⁻¹ = Real.sqrt 5 := by
  rw [phi_inv_eq]
  unfold phi
  ring

lemma sqrt5_pos : (0 : ℝ) < Real.sqrt 5 := Real.sqrt_pos.mpr (by norm_num)

/-- Exact integer golden-ratio ring `ℤ[φ]`, representing `a + b · φ` with `φ² = φ + 1`. -/
@[ext]
structure GoldenInt where
  a : ℤ
  b : ℤ
  deriving DecidableEq, Repr

namespace GoldenInt

def phiG : GoldenInt := ⟨0, 1⟩
def phiInvG : GoldenInt := ⟨-1, 1⟩
def ofInt (n : ℤ) : GoldenInt := ⟨n, 0⟩

instance : Zero GoldenInt := ⟨⟨0, 0⟩⟩
instance : One GoldenInt := ⟨⟨1, 0⟩⟩
instance : Add GoldenInt := ⟨fun x y => ⟨x.a + y.a, x.b + y.b⟩⟩
instance : Neg GoldenInt := ⟨fun x => ⟨-x.a, -x.b⟩⟩
instance : Sub GoldenInt := ⟨fun x y => ⟨x.a - y.a, x.b - y.b⟩⟩
instance : Mul GoldenInt :=
  ⟨fun x y => ⟨x.a * y.a + x.b * y.b, x.a * y.b + x.b * y.a + x.b * y.b⟩⟩

@[simp] lemma zero_a : (0 : GoldenInt).a = 0 := rfl
@[simp] lemma zero_b : (0 : GoldenInt).b = 0 := rfl
@[simp] lemma one_a : (1 : GoldenInt).a = 1 := rfl
@[simp] lemma one_b : (1 : GoldenInt).b = 0 := rfl
@[simp] lemma add_a (x y : GoldenInt) : (x + y).a = x.a + y.a := rfl
@[simp] lemma add_b (x y : GoldenInt) : (x + y).b = x.b + y.b := rfl
@[simp] lemma neg_a (x : GoldenInt) : (-x).a = -x.a := rfl
@[simp] lemma neg_b (x : GoldenInt) : (-x).b = -x.b := rfl
@[simp] lemma sub_a (x y : GoldenInt) : (x - y).a = x.a - y.a := rfl
@[simp] lemma sub_b (x y : GoldenInt) : (x - y).b = x.b - y.b := rfl
@[simp] lemma mul_a (x y : GoldenInt) : (x * y).a = x.a * y.a + x.b * y.b := rfl
@[simp] lemma mul_b (x y : GoldenInt) : (x * y).b = x.a * y.b + x.b * y.a + x.b * y.b := rfl

instance : CommRing GoldenInt where
  add_assoc x y z := by ext <;> simp <;> ring
  zero_add x := by ext <;> simp
  add_zero x := by ext <;> simp
  nsmul := nsmulRec
  zsmul := zsmulRec
  sub_eq_add_neg x y := by ext <;> simp [sub_eq_add_neg]
  neg_add_cancel x := by ext <;> simp
  add_comm x y := by ext <;> simp <;> ring
  left_distrib x y z := by ext <;> simp <;> ring
  right_distrib x y z := by ext <;> simp <;> ring
  zero_mul x := by ext <;> simp
  mul_zero x := by ext <;> simp
  mul_assoc x y z := by ext <;> simp <;> ring
  one_mul x := by ext <;> simp
  mul_one x := by ext <;> simp
  mul_comm x y := by ext <;> simp <;> ring

/-- Ring homomorphism `ℤ[φ] → ℝ`, sending `⟨a, b⟩ ↦ a + b · φ`. -/
noncomputable def toReal : GoldenInt →+* ℝ where
  toFun x := (x.a : ℝ) + (x.b : ℝ) * phi
  map_one' := by simp
  map_mul' x y := by
    simp only [mul_a, mul_b]
    push_cast
    have h := phi_sq
    linear_combination -(x.b : ℝ) * (y.b : ℝ) * h
  map_zero' := by simp
  map_add' x y := by
    simp only [add_a, add_b]
    push_cast
    ring

@[simp] lemma toReal_ofInt (n : ℤ) : toReal (ofInt n) = (n : ℝ) := by
  simp [toReal, ofInt]

@[simp] lemma toReal_phiG : toReal phiG = phi := by
  simp [toReal, phiG]

@[simp] lemma toReal_phiInvG : toReal phiInvG = phi⁻¹ := by
  rw [phi_inv_eq]
  simp [toReal, phiInvG]
  ring

end GoldenInt

/-! ### Section 2.1: Tetrahedral-Cubic Lattice and Elser–Sloane `E_8 → H_4 ⊕ H_4'` Lattice -/

/-- The four body-centered tetrahedral forward light-cone displacements of Paper II Eq. (1). -/
def tetVec : Fin 4 → Fin 3 → ℤ
  | 0 => ![ 1,  1,  1]
  | 1 => ![ 1, -1, -1]
  | 2 => ![-1,  1, -1]
  | 3 => ![-1, -1,  1]

/-- **Paper II, Section 2.1 (Eq. 1):**
The four tetrahedral-cubic displacements sum to zero, each have squared length `3`,
and have pairwise dot product `-1` (regular tetrahedron). -/
theorem sec2_1_tetrahedral_cubic_lattice :
    (∀ k : Fin 3, ∑ a : Fin 4, tetVec a k = 0) ∧
    (∀ a : Fin 4, ∑ k : Fin 3, tetVec a k * tetVec a k = 3) ∧
    (∀ a b : Fin 4, a ≠ b → ∑ k : Fin 3, tetVec a k * tetVec b k = -1) := by
  decide

/-- The four `H_4` simple roots `r_1, ..., r_4 ∈ ℝ^4` from Paper II Eq. (2). -/
noncomputable def h4Root : Fin 4 → Fin 4 → ℝ
  | 0 => ![1, 0, 0, 0]
  | 1 => ![-1/2, -1/2, -1/2, -1/2]
  | 2 => ![0, 1, 0, 0]
  | 3 => ![0, -phi / 2, phi⁻¹ / 2, 1/2]

/-- Their Galois conjugates `r'_1, ..., r'_4 = σ(r_j) ∈ ℝ^4` under `σ(φ) = -φ⁻¹`. -/
noncomputable def h4RootConj : Fin 4 → Fin 4 → ℝ
  | 0 => ![1, 0, 0, 0]
  | 1 => ![-1/2, -1/2, -1/2, -1/2]
  | 2 => ![0, 1, 0, 0]
  | 3 => ![0, phi⁻¹ / 2, -phi / 2, 1/2]

noncomputable def cPar : ℝ := Real.sqrt (2 * phi / Real.sqrt 5)
noncomputable def cPerp : ℝ := Real.sqrt (2 * phi⁻¹ / Real.sqrt 5)

lemma cPar_sq : cPar ^ 2 = 2 * phi / Real.sqrt 5 := by
  unfold cPar
  exact Real.sq_sqrt (div_nonneg (mul_nonneg (by norm_num) phi_pos.le) sqrt5_pos.le)

lemma cPerp_sq : cPerp ^ 2 = 2 * phi⁻¹ / Real.sqrt 5 := by
  unfold cPerp
  exact Real.sq_sqrt (div_nonneg (mul_nonneg (by norm_num) (inv_nonneg.mpr phi_pos.le)) sqrt5_pos.le)

/-- The 8 Elser–Sloane `E_8` basis vectors `b_{2j-1}, b_{2j} ∈ ℝ^8` from Paper II Section 2.1. -/
noncomputable def e8Basis (i : Fin 8) (k : Fin 8) : ℝ :=
  let j : Fin 4 := ⟨i.1 / 2, by omega⟩
  if i.1 % 2 = 0 then
    if h : k.1 < 4 then cPar * h4Root j ⟨k.1, h⟩
    else cPerp * h4RootConj j ⟨k.1 - 4, by omega⟩
  else
    if h : k.1 < 4 then cPar * phi⁻¹ * h4Root j ⟨k.1, h⟩
    else -cPerp * phi * h4RootConj j ⟨k.1 - 4, by omega⟩

/-- The `8 × 8` Gram matrix `G_{ab} = b_a · b_b` of the Elser–Sloane basis. -/
noncomputable def e8Gram : Matrix (Fin 8) (Fin 8) ℝ :=
  Matrix.of fun i j => ∑ k : Fin 8, e8Basis i k * e8Basis j k

/-- The exact integer `E_8` Cartan matrix realized by the basis ordering `b_1, ..., b_8`. -/
def e8CartanInt : Matrix (Fin 8) (Fin 8) ℤ :=
  !![ 2,  0, -1,  0,  0,  0,  0,  0;
      0,  2,  0, -1,  0,  0,  0,  0;
     -1,  0,  2,  0, -1,  0,  0,  0;
      0, -1,  0,  2,  0, -1,  0,  0;
      0,  0, -1,  0,  2,  0, -1, -1;
      0,  0,  0, -1,  0,  2, -1,  0;
      0,  0,  0,  0, -1, -1,  2,  0;
      0,  0,  0,  0, -1,  0,  0,  2]

private def e8CartanL : Matrix (Fin 8) (Fin 8) ℚ :=
  !![   1,    0,    0,    0,    0,    0,    0, 0;
        0,    1,    0,    0,    0,    0,    0, 0;
     -1/2,    0,    1,    0,    0,    0,    0, 0;
        0, -1/2,    0,    1,    0,    0,    0, 0;
        0,    0, -2/3,    0,    1,    0,    0, 0;
        0,    0,    0, -2/3,    0,    1,    0, 0;
        0,    0,    0,    0, -3/4, -3/4,    1, 0;
        0,    0,    0,    0, -3/4,    0, -3/2, 1]

private def e8CartanU : Matrix (Fin 8) (Fin 8) ℚ :=
  !![2, 0,  -1,   0,   0,   0,   0,    0;
     0, 2,   0,  -1,   0,   0,   0,    0;
     0, 0, 3/2,   0,  -1,   0,   0,    0;
     0, 0,   0, 3/2,   0,  -1,   0,    0;
     0, 0,   0,   0, 4/3,   0,  -1,   -1;
     0, 0,   0,   0,   0, 4/3,  -1,    0;
     0, 0,   0,   0,   0,   0, 1/2, -3/4;
     0, 0,   0,   0,   0,   0,   0,  1/8]

lemma e8CartanInt_det : e8CartanInt.det = 1 := by
  have hLU : (Int.castRingHom ℚ).mapMatrix e8CartanInt = e8CartanL * e8CartanU := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [e8CartanInt, e8CartanL, e8CartanU, Matrix.mul_apply, Fin.sum_univ_eight] <;>
      norm_num
  have hLtri : e8CartanL.BlockTriangular OrderDual.toDual := by
    intro i j hij
    have hlt : i < j := hij
    fin_cases i <;> fin_cases j <;> simp_all [e8CartanL]
  have hUtri : e8CartanU.BlockTriangular id := by
    intro i j hij
    have hlt : j < i := hij
    fin_cases i <;> fin_cases j <;> simp_all [e8CartanU]
  have hdetQ : ((Int.castRingHom ℚ).mapMatrix e8CartanInt).det = 1 := by
    rw [hLU, Matrix.det_mul, Matrix.det_of_isLowerTriangular e8CartanL hLtri,
      Matrix.det_of_isUpperTriangular hUtri]
    simp [Fin.prod_univ_eight, e8CartanL, e8CartanU]
    norm_num
  have hmap : ((Int.castRingHom ℚ) e8CartanInt.det) = 1 :=
    (RingHom.map_det (Int.castRingHom ℚ) e8CartanInt).trans hdetQ
  have hcast : ((e8CartanInt.det : ℤ) : ℚ) = ((1 : ℤ) : ℚ) := by
    rw [Int.cast_one]
    exact hmap
  exact Int.cast_injective hcast

private lemma sum_cPar_cPerp : cPar ^ 2 + cPerp ^ 2 = 2 := by
  have hs5 : Real.sqrt 5 ≠ 0 := ne_of_gt sqrt5_pos
  calc cPar ^ 2 + cPerp ^ 2
      = 2 * (phi + phi⁻¹) / Real.sqrt 5 := by rw [cPar_sq, cPerp_sq]; ring
    _ = 2 * Real.sqrt 5 / Real.sqrt 5 := by rw [phi_add_inv]
    _ = 2 := by field_simp [hs5]

private lemma sum_cPar_inv_cPerp_phi : cPar ^ 2 * phi⁻¹ - cPerp ^ 2 * phi = 0 := by
  have hp : phi ≠ 0 := ne_of_gt phi_pos
  have hs5 : Real.sqrt 5 ≠ 0 := ne_of_gt sqrt5_pos
  rw [cPar_sq, cPerp_sq]
  field_simp [hp, hs5]
  ring

private lemma sum_cPar_inv2_cPerp_phi2 : cPar ^ 2 * (phi⁻¹) ^ 2 + cPerp ^ 2 * phi ^ 2 = 2 := by
  have hp : phi ≠ 0 := ne_of_gt phi_pos
  have hs5 : Real.sqrt 5 ≠ 0 := ne_of_gt sqrt5_pos
  have hadd := phi_add_inv
  calc cPar ^ 2 * (phi⁻¹) ^ 2 + cPerp ^ 2 * phi ^ 2
      = 2 * (phi⁻¹ + phi) / Real.sqrt 5 := by
        rw [cPar_sq, cPerp_sq]
        field_simp [hp, hs5]
    _ = 2 * Real.sqrt 5 / Real.sqrt 5 := by rw [add_comm, hadd]
    _ = 2 := by field_simp [hs5]

private lemma sum_cPar_phi_cPerp_inv : cPar ^ 2 * phi - cPerp ^ 2 * phi⁻¹ = 2 := by
  have hp : phi ≠ 0 := ne_of_gt phi_pos
  have hs5 : Real.sqrt 5 ≠ 0 := ne_of_gt sqrt5_pos
  have hadd := phi_add_inv
  have hdiff : phi - phi⁻¹ = 1 := by rw [phi_inv_eq]; ring
  calc cPar ^ 2 * phi - cPerp ^ 2 * phi⁻¹
      = 2 * ((phi + phi⁻¹) * (phi - phi⁻¹)) / Real.sqrt 5 := by
        rw [cPar_sq, cPerp_sq]
        field_simp [hp, hs5]
        ring
    _ = 2 * (Real.sqrt 5 * 1) / Real.sqrt 5 := by rw [hadd, hdiff]
    _ = 2 := by field_simp [hs5]

private lemma sum_cPar_phi_inv2_cPerp_inv_phi :
    cPar ^ 2 * phi * phi⁻¹ + cPerp ^ 2 * phi⁻¹ * phi = 2 := by
  have hp : phi ≠ 0 := ne_of_gt phi_pos
  have hpi : phi * phi⁻¹ = 1 := mul_inv_cancel₀ hp
  have hpi' : phi⁻¹ * phi = 1 := inv_mul_cancel₀ hp
  calc cPar ^ 2 * phi * phi⁻¹ + cPerp ^ 2 * phi⁻¹ * phi
      = cPar ^ 2 * (phi * phi⁻¹) + cPerp ^ 2 * (phi⁻¹ * phi) := by ring
    _ = cPar ^ 2 + cPerp ^ 2 := by rw [hpi, hpi', mul_one, mul_one]
    _ = 2 := sum_cPar_cPerp

private lemma sum_cPar_phi_inv2_diff :
    cPar ^ 2 * phi * (phi⁻¹) ^ 2 - cPerp ^ 2 * phi⁻¹ * phi ^ 2 = 0 := by
  have hp : phi ≠ 0 := ne_of_gt phi_pos
  have hpi : phi * phi⁻¹ = 1 := mul_inv_cancel₀ hp
  calc cPar ^ 2 * phi * (phi⁻¹) ^ 2 - cPerp ^ 2 * phi⁻¹ * phi ^ 2
      = (cPar ^ 2 * phi⁻¹ - cPerp ^ 2 * phi) * (phi * phi⁻¹) := by ring
    _ = 0 := by rw [sum_cPar_inv_cPerp_phi, zero_mul]

private lemma h4Root_dot_par (a b : Fin 4) :
    ∑ k : Fin 4, h4Root a k * h4Root b k =
      if a = b then 1
      else if (a = 0 ∧ b = 1) ∨ (a = 1 ∧ b = 0) then -1/2
      else if (a = 1 ∧ b = 2) ∨ (a = 2 ∧ b = 1) then -1/2
      else if (a = 2 ∧ b = 3) ∨ (a = 3 ∧ b = 2) then -phi / 2
      else 0 := by
  have hsq := phi_sq
  have hinv := phi_inv_eq
  fin_cases a <;> fin_cases b <;>
    simp [Fin.sum_univ_four, h4Root, hinv] <;>
    nlinarith

private lemma h4RootConj_dot_perp (a b : Fin 4) :
    ∑ k : Fin 4, h4RootConj a k * h4RootConj b k =
      if a = b then 1
      else if (a = 0 ∧ b = 1) ∨ (a = 1 ∧ b = 0) then -1/2
      else if (a = 1 ∧ b = 2) ∨ (a = 2 ∧ b = 1) then -1/2
      else if (a = 2 ∧ b = 3) ∨ (a = 3 ∧ b = 2) then phi⁻¹ / 2
      else 0 := by
  have hsq := phi_sq
  have hinv := phi_inv_eq
  fin_cases a <;> fin_cases b <;>
    simp [Fin.sum_univ_four, h4RootConj, hinv] <;>
    nlinarith

private lemma e8Gram_entry (i j : Fin 8) :
    e8Gram i j =
      (if i.1 % 2 = 0 then cPar else cPar * phi⁻¹) *
        (if j.1 % 2 = 0 then cPar else cPar * phi⁻¹) *
        (∑ k : Fin 4, h4Root ⟨i.1 / 2, by omega⟩ k * h4Root ⟨j.1 / 2, by omega⟩ k) +
      (if i.1 % 2 = 0 then cPerp else -cPerp * phi) *
        (if j.1 % 2 = 0 then cPerp else -cPerp * phi) *
        (∑ k : Fin 4, h4RootConj ⟨i.1 / 2, by omega⟩ k * h4RootConj ⟨j.1 / 2, by omega⟩ k) := by
  simp only [e8Gram, Matrix.of_apply]
  have hsplit : ∑ k : Fin 8, e8Basis i k * e8Basis j k =
      (∑ k : Fin 4, e8Basis i ⟨k.1, by omega⟩ * e8Basis j ⟨k.1, by omega⟩) +
      (∑ k : Fin 4, e8Basis i ⟨k.1 + 4, by omega⟩ * e8Basis j ⟨k.1 + 4, by omega⟩) := by
    simp [Fin.sum_univ_eight, Fin.sum_univ_four]
    ring
  rw [hsplit]
  congr 1
  · rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    simp only [e8Basis, k.2, ↓reduceDIte]
    split_ifs <;> ring
  · rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    have hge : ¬ (k.1 + 4 < 4) := by omega
    have hsub : (⟨k.1 + 4 - 4, by omega⟩ : Fin 4) = k := Fin.ext (by dsimp; omega)
    simp only [e8Basis, hge, ↓reduceDIte, hsub]
    split_ifs <;> ring

/-- **Paper II, Section 2.1 (Elser–Sloane `E_8` Unimodular Gram Matrix):**
The 8 vectors `b_{2j-1} = (c_∥ r_j, c_⊥ r'_j)` and `b_{2j} = (c_∥ φ⁻¹ r_j, -c_⊥ φ r'_j)`
from Eq. (2) have Gram matrix identically equal to the unimodular `E_8` Cartan matrix
(`det G = 1`, all 8 basis roots of norm squared `2`). -/
theorem sec2_1_elser_sloane_E8_gram :
    e8Gram = (Int.castRingHom ℝ).mapMatrix e8CartanInt ∧ e8Gram.det = 1 := by
  have hGram : e8Gram = (Int.castRingHom ℝ).mapMatrix e8CartanInt := by
    ext i j
    rw [e8Gram_entry, h4Root_dot_par, h4RootConj_dot_perp]
    have h1 := sum_cPar_cPerp
    have h2 := sum_cPar_inv_cPerp_phi
    have h3 := sum_cPar_inv2_cPerp_phi2
    have h4 := sum_cPar_phi_cPerp_inv
    have h5 := sum_cPar_phi_inv2_cPerp_inv_phi
    have h6 := sum_cPar_phi_inv2_diff
    fin_cases i <;> fin_cases j <;>
      simp [e8CartanInt] <;>
      linarith [h1, h2, h3, h4, h5, h6]
  refine ⟨hGram, ?_⟩
  rw [hGram, ← RingHom.map_det (Int.castRingHom ℝ) e8CartanInt, e8CartanInt_det]
  simp

/-- **Paper II, Section 2.1 (Eq. 3):**
The regular 120-cell acceptance window radius satisfies `r_W = c_⊥ / √2 = 1 / √(1 + φ²)`,
and its circumdiameter satisfies the strict short-bond exclusion inequality
`2 r_W √8 / φ² < c_⊥ φ`. -/
theorem sec2_1_w120_window_radius :
    cPerp / Real.sqrt 2 = 1 / Real.sqrt (1 + phi ^ 2) ∧
    2 * (cPerp / Real.sqrt 2) * Real.sqrt 8 / phi ^ 2 < cPerp * phi := by
  have hp : 0 < phi := phi_pos
  have hs5 : 0 < Real.sqrt 5 := sqrt5_pos
  have h1p : 0 < 1 + phi ^ 2 := by positivity
  have hrel : 1 + phi ^ 2 = phi * Real.sqrt 5 := by
    have hsq := phi_sq
    have hadd := phi_add_inv
    have hpi : phi * phi⁻¹ = 1 := mul_inv_cancel₀ (ne_of_gt hp)
    have hmul := congrArg (fun t => phi * t) hadd
    nlinarith
  have hrW : cPerp / Real.sqrt 2 = 1 / Real.sqrt (1 + phi ^ 2) := by
    have hposL : 0 ≤ cPerp / Real.sqrt 2 := by
      unfold cPerp; positivity
    have hposR : 0 ≤ 1 / Real.sqrt (1 + phi ^ 2) := by positivity
    rw [← Real.sqrt_sq hposL, ← Real.sqrt_sq hposR]
    congr 1
    rw [div_pow, div_pow, one_pow, cPerp_sq, Real.sq_sqrt (by norm_num),
      Real.sq_sqrt h1p.le, hrel]
    have hpne : phi ≠ 0 := ne_of_gt hp
    have hs5ne : Real.sqrt 5 ≠ 0 := ne_of_gt hs5
    field_simp [hpne, hs5ne]
  refine ⟨hrW, ?_⟩
  have hcPerp_pos : 0 < cPerp := by
    unfold cPerp
    exact Real.sqrt_pos.mpr (by positivity)
  have hsqrt4 : Real.sqrt 4 = 2 := by
    rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  have hsqrt : Real.sqrt 8 / Real.sqrt 2 = 2 := by
    rw [← Real.sqrt_div (by norm_num), show (8 : ℝ) / 2 = 4 by norm_num, hsqrt4]
  have hlhs : 2 * (cPerp / Real.sqrt 2) * Real.sqrt 8 / phi ^ 2 =
      cPerp * (4 / phi ^ 2) := by
    calc 2 * (cPerp / Real.sqrt 2) * Real.sqrt 8 / phi ^ 2
        = cPerp * (2 * (Real.sqrt 8 / Real.sqrt 2) / phi ^ 2) := by ring
      _ = cPerp * (4 / phi ^ 2) := by rw [hsqrt]; ring
  rw [hlhs]
  apply mul_lt_mul_of_pos_left _ hcPerp_pos
  rw [div_lt_iff₀ (sq_pos_of_pos hp)]
  have hphi3 : phi ^ 3 = 2 * phi + 1 := by
    have hsq := phi_sq
    nlinarith
  have h2lt : (2 : ℝ) < Real.sqrt 5 := by
    rw [← hsqrt4]
    exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
  have h2phi : 2 * phi = 1 + Real.sqrt 5 := by unfold phi; ring
  linarith

/-! ### Section 2.2: Exact Continuum `S^3` Integral and Theorem 2.1 (600-Cell Spherical 11-Design) -/

/-- Exact cosine-power integral on `[0, π]`. -/
lemma integral_cos_pow_even_pi (m : ℕ) :
    (∫ θ in (0 : ℝ)..Real.pi, Real.cos θ ^ (2 * m)) =
      Real.pi * (((2 * m - 1).doubleFactorial : ℝ) / ((2 * m).doubleFactorial : ℝ)) := by
  induction m with
  | zero =>
    simp
  | succ k ih =>
    have hred := integral_cos_pow (a := (0 : ℝ)) (b := Real.pi) (n := 2 * k)
    simp only [Real.sin_pi, Real.sin_zero, mul_zero, sub_self, zero_div, zero_add] at hred
    rw [show 2 * (k + 1) = 2 * k + 2 by omega, hred, ih]
    have hden : ((2 * k + 2).doubleFactorial : ℝ) =
        ((2 * k + 2 : ℕ) : ℝ) * ((2 * k).doubleFactorial : ℝ) := by
      rw [Nat.doubleFactorial_add_two]
      push_cast
      ring
    cases k with
    | zero =>
      simp [Nat.doubleFactorial]
      ring
    | succ j =>
      have hnum : ((2 * (j + 1) + 2 - 1).doubleFactorial : ℝ) =
          ((2 * (j + 1) + 1 : ℕ) : ℝ) * ((2 * (j + 1) - 1).doubleFactorial : ℝ) := by
        have heq : 2 * (j + 1) + 2 - 1 = (2 * (j + 1) - 1) + 2 := by omega
        rw [heq, Nat.doubleFactorial_add_two]
        have h1 : 2 * (j + 1) - 1 + 2 = 2 * (j + 1) + 1 := by omega
        rw [h1]
        push_cast
        ring
      rw [hnum, hden]
      have hd1 : ((2 * (j + 1) + 2 : ℕ) : ℝ) ≠ 0 := by positivity
      have hd2 : ((2 * (j + 1)).doubleFactorial : ℝ) ≠ 0 :=
        Nat.cast_ne_zero.mpr (Nat.doubleFactorial_pos _).ne'
      push_cast at hd1 ⊢
      field_simp [hd1, hd2]

/-- Exact continuum `SO(4)`-invariant directional moment on `S^3` (Paper II, Eq. 5):
`(2 / π) ∫_0^π cos^(2m) θ sin² θ dθ = 2 (2m - 1)!! / (2m + 2)!!`
(giving `1/4, 1/8, 5/64, 7/128, 21/512` for `m = 1, 2, 3, 4, 5`). -/
theorem continuum_S3_even_moment (m : ℕ) :
    (2 / Real.pi) * (∫ θ in (0 : ℝ)..Real.pi, Real.cos θ ^ (2 * m) * Real.sin θ ^ 2) =
      (2 * ((2 * m - 1).doubleFactorial : ℝ)) / ((2 * m + 2).doubleFactorial : ℝ) := by
  have hsub : (∫ θ in (0 : ℝ)..Real.pi, Real.cos θ ^ (2 * m) * Real.sin θ ^ 2) =
      (∫ θ in (0 : ℝ)..Real.pi, Real.cos θ ^ (2 * m)) -
      (∫ θ in (0 : ℝ)..Real.pi, Real.cos θ ^ (2 * m + 2)) := by
    have hfun : ∀ θ : ℝ, Real.cos θ ^ (2 * m) * Real.sin θ ^ 2 =
        Real.cos θ ^ (2 * m) - Real.cos θ ^ (2 * m + 2) := fun θ => by
      rw [Real.sin_sq]
      ring
    simp_rw [hfun]
    rw [intervalIntegral.integral_sub] <;>
      apply Continuous.intervalIntegrable <;> fun_prop
  have hred := integral_cos_pow (a := (0 : ℝ)) (b := Real.pi) (n := 2 * m)
  simp only [Real.sin_pi, Real.sin_zero, mul_zero, sub_self, zero_div, zero_add] at hred
  rw [hsub, hred, integral_cos_pow_even_pi m]
  have hden : ((2 * m + 2).doubleFactorial : ℝ) =
      ((2 * m + 2 : ℕ) : ℝ) * ((2 * m).doubleFactorial : ℝ) := by
    rw [Nat.doubleFactorial_add_two]
    push_cast
    ring
  rw [hden]
  have hpi : Real.pi ≠ 0 := ne_of_gt Real.pi_pos
  have h2m2 : ((2 * m + 2 : ℕ) : ℝ) ≠ 0 := by positivity
  have hdf : ((2 * m).doubleFactorial : ℝ) ≠ 0 :=
    Nat.cast_ne_zero.mpr (Nat.doubleFactorial_pos _).ne'
  push_cast at h2m2 ⊢
  field_simp [hpi, h2m2, hdf]
  ring

theorem continuum_S3_even_moments_1_to_5 :
    (2 * ((2 * 1 - 1).doubleFactorial : ℝ)) / ((2 * 1 + 2).doubleFactorial : ℝ) = 1 / 4 ∧
    (2 * ((2 * 2 - 1).doubleFactorial : ℝ)) / ((2 * 2 + 2).doubleFactorial : ℝ) = 1 / 8 ∧
    (2 * ((2 * 3 - 1).doubleFactorial : ℝ)) / ((2 * 3 + 2).doubleFactorial : ℝ) = 5 / 64 ∧
    (2 * ((2 * 4 - 1).doubleFactorial : ℝ)) / ((2 * 4 + 2).doubleFactorial : ℝ) = 7 / 128 ∧
    (2 * ((2 * 5 - 1).doubleFactorial : ℝ)) / ((2 * 5 + 2).doubleFactorial : ℝ) = 21 / 512 := by
  norm_num [Nat.doubleFactorial]

/-- Concrete 4-vector over `ℤ[φ]` for fast exact arithmetic on `V_{600}`. -/
@[ext]
structure Vec4G where
  x0 : GoldenInt
  x1 : GoldenInt
  x2 : GoldenInt
  x3 : GoldenInt
  deriving DecidableEq, Repr

/-- The 12 unsigned even permutations of `(φ, 1, φ⁻¹, 0)` in `ℤ[φ]^4`. -/
def typeCBase : List Vec4G :=
  let p := GoldenInt.phiG
  let o : GoldenInt := 1
  let q := GoldenInt.phiInvG
  let z : GoldenInt := 0
  [ ⟨p, o, q, z⟩, ⟨p, q, z, o⟩, ⟨p, z, o, q⟩,
    ⟨o, p, z, q⟩, ⟨o, q, p, z⟩, ⟨o, z, q, p⟩,
    ⟨q, p, o, z⟩, ⟨q, o, z, p⟩, ⟨q, z, p, o⟩,
    ⟨z, p, q, o⟩, ⟨z, o, p, q⟩, ⟨z, q, o, p⟩ ]

/-- The 8 axis vertices `(±2, 0, 0, 0)` (doubled `600`-cell coordinates in `ℤ[φ]`). -/
def v600TypeA : List Vec4G :=
  let t := GoldenInt.ofInt 2
  let nt := GoldenInt.ofInt (-2)
  [ ⟨t, 0, 0, 0⟩, ⟨nt, 0, 0, 0⟩,
    ⟨0, t, 0, 0⟩, ⟨0, nt, 0, 0⟩,
    ⟨0, 0, t, 0⟩, ⟨0, 0, nt, 0⟩,
    ⟨0, 0, 0, t⟩, ⟨0, 0, 0, nt⟩ ]

/-- The 16 half-integer vertices `(±1, ±1, ±1, ±1)` (doubled `600`-cell coordinates in `ℤ[φ]`). -/
def v600TypeB : List Vec4G :=
  ([1, -1] : List GoldenInt).flatMap fun s0 =>
  ([1, -1] : List GoldenInt).flatMap fun s1 =>
  ([1, -1] : List GoldenInt).flatMap fun s2 =>
  ([1, -1] : List GoldenInt).map fun s3 =>
    ⟨s0, s1, s2, s3⟩

/-- Sign-orbit expansion of a single Type-C base vector `(u0, u1, u2, u3)` (which has one
`0` entry and three nonzero entries): yields 8 distinct signed vertices. -/
def signOrbit8 (u : Vec4G) : List Vec4G :=
  if u.x0 = 0 then
    ([1, -1] : List GoldenInt).flatMap fun s1 =>
    ([1, -1] : List GoldenInt).flatMap fun s2 =>
    ([1, -1] : List GoldenInt).map fun s3 => ⟨0, s1 * u.x1, s2 * u.x2, s3 * u.x3⟩
  else if u.x1 = 0 then
    ([1, -1] : List GoldenInt).flatMap fun s0 =>
    ([1, -1] : List GoldenInt).flatMap fun s2 =>
    ([1, -1] : List GoldenInt).map fun s3 => ⟨s0 * u.x0, 0, s2 * u.x2, s3 * u.x3⟩
  else if u.x2 = 0 then
    ([1, -1] : List GoldenInt).flatMap fun s0 =>
    ([1, -1] : List GoldenInt).flatMap fun s1 =>
    ([1, -1] : List GoldenInt).map fun s3 => ⟨s0 * u.x0, s1 * u.x1, 0, s3 * u.x3⟩
  else
    ([1, -1] : List GoldenInt).flatMap fun s0 =>
    ([1, -1] : List GoldenInt).flatMap fun s1 =>
    ([1, -1] : List GoldenInt).map fun s2 => ⟨s0 * u.x0, s1 * u.x1, s2 * u.x2, 0⟩

/-- The 96 even-permutation vertices `(±φ, ±1, ±φ⁻¹, 0)` (doubled `600`-cell coordinates). -/
def v600TypeC : List Vec4G :=
  typeCBase.flatMap signOrbit8

/-- All 120 doubled vertices `2 · x` of the regular 4D `600`-cell `V_{600} ⊂ S^3`. -/
def v600List : List Vec4G :=
  v600TypeA ++ v600TypeB ++ v600TypeC

/-- Real unit-sphere vertex `x ∈ S^3 ⊂ ℝ^4` corresponding to a doubled vertex `y ∈ ℤ[φ]^4`. -/
noncomputable def toSphereVec (y : Vec4G) : Fin 4 → ℝ
  | 0 => GoldenInt.toReal y.x0 / 2
  | 1 => GoldenInt.toReal y.x1 / 2
  | 2 => GoldenInt.toReal y.x2 / 2
  | 3 => GoldenInt.toReal y.x3 / 2

lemma v600List_length : v600List.length = 120 := by
  decide

lemma v600List_nodup : v600List.Nodup := by
  decide

lemma v600List_norm_sq_four :
    ∀ y ∈ v600List,
      y.x0 * y.x0 + y.x1 * y.x1 + y.x2 * y.x2 + y.x3 * y.x3 = GoldenInt.ofInt 4 := by
  have hA : ∀ y ∈ v600TypeA,
      y.x0 * y.x0 + y.x1 * y.x1 + y.x2 * y.x2 + y.x3 * y.x3 = GoldenInt.ofInt 4 := by decide
  have hB : ∀ y ∈ v600TypeB,
      y.x0 * y.x0 + y.x1 * y.x1 + y.x2 * y.x2 + y.x3 * y.x3 = GoldenInt.ofInt 4 := by decide
  have hCbase : ∀ u ∈ typeCBase,
      u.x0 * u.x0 + u.x1 * u.x1 + u.x2 * u.x2 + u.x3 * u.x3 = GoldenInt.ofInt 4 := by decide
  have hCzero : ∀ u ∈ typeCBase, u.x0 = 0 ∨ u.x1 = 0 ∨ u.x2 = 0 ∨ u.x3 = 0 := by decide
  have hpm : ∀ s : GoldenInt, s = 1 ∨ s = -1 → s * s = 1 := by
    rintro s (rfl | rfl) <;> decide
  intro y hy
  simp only [v600List, List.mem_append] at hy
  rcases hy with (hyA | hyB) | hyC
  · exact hA y hyA
  · exact hB y hyB
  · simp only [v600TypeC, List.mem_flatMap] at hyC
    rcases hyC with ⟨u, hu, hyu⟩
    have hu4 := hCbase u hu
    have huz := hCzero u hu
    unfold signOrbit8 at hyu
    split_ifs at hyu with h0 h1 h2
    · simp only [List.mem_flatMap, List.mem_map, List.mem_cons, List.not_mem_nil, or_false] at hyu
      rcases hyu with ⟨s1, hs1, s2, hs2, s3, hs3, rfl⟩
      rw [h0] at hu4
      simp only [zero_mul, zero_add] at hu4
      have := hpm s1 hs1; have := hpm s2 hs2; have := hpm s3 hs3
      calc (0 : GoldenInt) * 0 + (s1 * u.x1) * (s1 * u.x1) +
            (s2 * u.x2) * (s2 * u.x2) + (s3 * u.x3) * (s3 * u.x3)
          = 0 * 0 + (s1 * s1) * (u.x1 * u.x1) + (s2 * s2) * (u.x2 * u.x2) +
            (s3 * s3) * (u.x3 * u.x3) := by ring
        _ = GoldenInt.ofInt 4 := by simp [*]
    · simp only [List.mem_flatMap, List.mem_map, List.mem_cons, List.not_mem_nil, or_false] at hyu
      rcases hyu with ⟨s0, hs0, s2, hs2, s3, hs3, rfl⟩
      rw [h1] at hu4
      simp only [zero_mul, add_zero] at hu4
      have := hpm s0 hs0; have := hpm s2 hs2; have := hpm s3 hs3
      calc (s0 * u.x0) * (s0 * u.x0) + 0 * 0 +
            (s2 * u.x2) * (s2 * u.x2) + (s3 * u.x3) * (s3 * u.x3)
          = (s0 * s0) * (u.x0 * u.x0) + 0 * 0 + (s2 * s2) * (u.x2 * u.x2) +
            (s3 * s3) * (u.x3 * u.x3) := by ring
        _ = GoldenInt.ofInt 4 := by simp [*]
    · simp only [List.mem_flatMap, List.mem_map, List.mem_cons, List.not_mem_nil, or_false] at hyu
      rcases hyu with ⟨s0, hs0, s1, hs1, s3, hs3, rfl⟩
      rw [h2] at hu4
      simp only [zero_mul, add_zero] at hu4
      have := hpm s0 hs0; have := hpm s1 hs1; have := hpm s3 hs3
      calc (s0 * u.x0) * (s0 * u.x0) + (s1 * u.x1) * (s1 * u.x1) +
            0 * 0 + (s3 * u.x3) * (s3 * u.x3)
          = (s0 * s0) * (u.x0 * u.x0) + (s1 * s1) * (u.x1 * u.x1) + 0 * 0 +
            (s3 * s3) * (u.x3 * u.x3) := by ring
        _ = GoldenInt.ofInt 4 := by simp [*]
    · have h3 : u.x3 = 0 := by tauto
      simp only [List.mem_flatMap, List.mem_map, List.mem_cons, List.not_mem_nil, or_false] at hyu
      rcases hyu with ⟨s0, hs0, s1, hs1, s2, hs2, rfl⟩
      rw [h3] at hu4
      simp only [zero_mul, add_zero] at hu4
      have := hpm s0 hs0; have := hpm s1 hs1; have := hpm s2 hs2
      calc (s0 * u.x0) * (s0 * u.x0) + (s1 * u.x1) * (s1 * u.x1) +
            (s2 * u.x2) * (s2 * u.x2) + 0 * 0
          = (s0 * s0) * (u.x0 * u.x0) + (s1 * s1) * (u.x1 * u.x1) +
            (s2 * s2) * (u.x2 * u.x2) + 0 * 0 := by ring
        _ = GoldenInt.ofInt 4 := by simp [*]

/-- Every vertex of `V_{600}` lies on the unit 3-sphere `S^3 ⊂ ℝ^4`. -/
theorem v600_on_unit_sphere :
    ∀ y ∈ v600List, ∑ k : Fin 4, (toSphereVec y k) ^ 2 = 1 := by
  intro y hy
  have h4 := v600List_norm_sq_four y hy
  have hr := congrArg GoldenInt.toReal h4
  simp only [map_add, map_mul, GoldenInt.toReal_ofInt, Int.cast_ofNat] at hr
  simp only [Fin.sum_univ_four, toSphereVec]
  nlinarith

/-- Four-term multinomial expansion via iterated `add_pow`. -/
lemma four_add_pow {R : Type*} [CommSemiring R] (u0 u1 u2 u3 : R) (k : ℕ) :
    (u0 + u1 + u2 + u3) ^ k =
      ∑ a ∈ Finset.range (k + 1),
      ∑ b ∈ Finset.range (k - a + 1),
      ∑ c ∈ Finset.range (k - a - b + 1),
        ((Nat.choose k a * Nat.choose (k - a) b * Nat.choose (k - a - b) c : ℕ) : R) *
          (u0 ^ a * u1 ^ b * u2 ^ c * u3 ^ (k - a - b - c)) := by
  have h1 : (u0 + u1 + u2 + u3) ^ k = (u0 + (u1 + (u2 + u3))) ^ k := by ring
  rw [h1, add_pow]
  refine Finset.sum_congr rfl fun a ha => ?_
  rw [add_pow u1 (u2 + u3) (k - a), Finset.mul_sum, Finset.sum_mul]
  refine Finset.sum_congr rfl fun b hb => ?_
  rw [add_pow u2 u3 (k - a - b)]
  simp only [Finset.mul_sum, Finset.sum_mul]
  refine Finset.sum_congr rfl fun c hc => ?_
  push_cast
  ring

/-- Helper: sign-averaged power `1^k + (-1)^k` vanishes for odd `k` and equals `2` for even `k`. -/
private lemma sign_pair_pow (k : ℕ) :
    (1 : GoldenInt) ^ k + (-1 : GoldenInt) ^ k =
      if Even k then GoldenInt.ofInt 2 else 0 := by
  have h2 : (1 : GoldenInt) + 1 = GoldenInt.ofInt 2 := by decide
  have h0 : (1 : GoldenInt) + (-1 : GoldenInt) = 0 := by decide
  rcases Nat.even_or_odd k with ⟨r, rfl⟩ | ⟨r, rfl⟩
  · have he : Even (r + r) := ⟨r, rfl⟩
    simp only [he, ↓reduceIte]
    rw [one_pow, ← two_mul, pow_mul, neg_one_sq, one_pow, h2]
  · have ho : ¬ Even (2 * r + 1) := by
      rw [Nat.not_even_iff_odd]; exact ⟨r, rfl⟩
    simp only [ho, ↓reduceIte]
    rw [one_pow, pow_succ, pow_mul, neg_one_sq, one_pow, one_mul, h0]

/-- Monomial sum `∑_{y ∈ v600List} y₀^a y₁^b y₂^c y₃^d` in `ℤ[φ]`. -/
def v600MonomialSum (a b c d : ℕ) : GoldenInt :=
  (v600List.map fun y => y.x0 ^ a * y.x1 ^ b * y.x2 ^ c * y.x3 ^ d).sum

/-- Fast orbit-reduced even monomial sum over the 17 unsigned base orbits of `V_{600}`
(weights `2, 2, 2, 2` for Type A, `16` for Type B, and `8` each for the 12 Type C orbits). -/
def v600EvenOrbitSum (p q r s : ℕ) : GoldenInt :=
  let a := 2 * p; let b := 2 * q; let c := 2 * r; let d := 2 * s
  let tA : GoldenInt :=
    GoldenInt.ofInt 2 *
      ((GoldenInt.ofInt 2 ^ a * (0 : GoldenInt) ^ b * (0 : GoldenInt) ^ c * (0 : GoldenInt) ^ d) +
       ((0 : GoldenInt) ^ a * GoldenInt.ofInt 2 ^ b * (0 : GoldenInt) ^ c * (0 : GoldenInt) ^ d) +
       ((0 : GoldenInt) ^ a * (0 : GoldenInt) ^ b * GoldenInt.ofInt 2 ^ c * (0 : GoldenInt) ^ d) +
       ((0 : GoldenInt) ^ a * (0 : GoldenInt) ^ b * (0 : GoldenInt) ^ c * GoldenInt.ofInt 2 ^ d))
  let tB : GoldenInt := GoldenInt.ofInt 16
  let tC : GoldenInt :=
    GoldenInt.ofInt 8 *
      (typeCBase.map fun u => u.x0 ^ a * u.x1 ^ b * u.x2 ^ c * u.x3 ^ d).sum
  tA + tB + tC

private lemma neg_two_pow_sum (k : ℕ) :
    GoldenInt.ofInt 2 ^ k + GoldenInt.ofInt (-2) ^ k =
      if Even k then GoldenInt.ofInt 2 * GoldenInt.ofInt 2 ^ k else 0 := by
  have hneg : GoldenInt.ofInt (-2) = (-1 : GoldenInt) * GoldenInt.ofInt 2 := by decide
  rw [hneg, mul_pow]
  have hfact : GoldenInt.ofInt 2 ^ k + (-1 : GoldenInt) ^ k * GoldenInt.ofInt 2 ^ k =
      ((1 : GoldenInt) ^ k + (-1 : GoldenInt) ^ k) * GoldenInt.ofInt 2 ^ k := by
    rw [one_pow]; ring
  rw [hfact, sign_pair_pow k]
  split_ifs <;> simp

private lemma zero_pow_of_not_even (k : ℕ) (hk : ¬ Even k) : (0 : GoldenInt) ^ k = 0 :=
  zero_pow (by rintro rfl; exact hk Even.zero)

private lemma v600TypeA_monomial_sum (a b c d : ℕ) :
    (v600TypeA.map fun y => y.x0 ^ a * y.x1 ^ b * y.x2 ^ c * y.x3 ^ d).sum =
      if Even a ∧ Even b ∧ Even c ∧ Even d then
        GoldenInt.ofInt 2 *
          ((GoldenInt.ofInt 2 ^ a * (0 : GoldenInt) ^ b * (0 : GoldenInt) ^ c * (0 : GoldenInt) ^ d) +
           ((0 : GoldenInt) ^ a * GoldenInt.ofInt 2 ^ b * (0 : GoldenInt) ^ c * (0 : GoldenInt) ^ d) +
           ((0 : GoldenInt) ^ a * (0 : GoldenInt) ^ b * GoldenInt.ofInt 2 ^ c * (0 : GoldenInt) ^ d) +
           ((0 : GoldenInt) ^ a * (0 : GoldenInt) ^ b * (0 : GoldenInt) ^ c * GoldenInt.ofInt 2 ^ d))
      else 0 := by
  have hexp : (v600TypeA.map fun y => y.x0 ^ a * y.x1 ^ b * y.x2 ^ c * y.x3 ^ d).sum =
      (GoldenInt.ofInt 2 ^ a + GoldenInt.ofInt (-2) ^ a) * (0 : GoldenInt) ^ b * (0 : GoldenInt) ^ c * (0 : GoldenInt) ^ d +
      (0 : GoldenInt) ^ a * (GoldenInt.ofInt 2 ^ b + GoldenInt.ofInt (-2) ^ b) * (0 : GoldenInt) ^ c * (0 : GoldenInt) ^ d +
      (0 : GoldenInt) ^ a * (0 : GoldenInt) ^ b * (GoldenInt.ofInt 2 ^ c + GoldenInt.ofInt (-2) ^ c) * (0 : GoldenInt) ^ d +
      (0 : GoldenInt) ^ a * (0 : GoldenInt) ^ b * (0 : GoldenInt) ^ c * (GoldenInt.ofInt 2 ^ d + GoldenInt.ofInt (-2) ^ d) := by
    simp [v600TypeA]
    ring
  rw [hexp, neg_two_pow_sum a, neg_two_pow_sum b, neg_two_pow_sum c, neg_two_pow_sum d]
  by_cases ha : Even a <;> by_cases hb : Even b <;> by_cases hc : Even c <;> by_cases hd : Even d <;>
    simp only [ha, hb, hc, hd, and_self, and_false, false_and, ↓reduceIte]
  · ring
  all_goals
    simp [zero_pow_of_not_even, *]

private lemma v600TypeB_monomial_sum (a b c d : ℕ) :
    (v600TypeB.map fun y => y.x0 ^ a * y.x1 ^ b * y.x2 ^ c * y.x3 ^ d).sum =
      if Even a ∧ Even b ∧ Even c ∧ Even d then GoldenInt.ofInt 16 else 0 := by
  have hexp : (v600TypeB.map fun y => y.x0 ^ a * y.x1 ^ b * y.x2 ^ c * y.x3 ^ d).sum =
      ((1 : GoldenInt) ^ a + (-1 : GoldenInt) ^ a) *
      ((1 : GoldenInt) ^ b + (-1 : GoldenInt) ^ b) *
      ((1 : GoldenInt) ^ c + (-1 : GoldenInt) ^ c) *
      ((1 : GoldenInt) ^ d + (-1 : GoldenInt) ^ d) := by
    simp [v600TypeB]
    ring
  rw [hexp, sign_pair_pow a, sign_pair_pow b, sign_pair_pow c, sign_pair_pow d]
  have h16 : GoldenInt.ofInt 2 * GoldenInt.ofInt 2 * GoldenInt.ofInt 2 * GoldenInt.ofInt 2 =
      GoldenInt.ofInt 16 := by decide
  by_cases ha : Even a <;> by_cases hb : Even b <;> by_cases hc : Even c <;> by_cases hd : Even d <;>
    simp [ha, hb, hc, hd, h16]

private lemma typeCBase_has_zero (u : Vec4G) (hu : u ∈ typeCBase) :
    u.x0 = 0 ∨ u.x1 = 0 ∨ u.x2 = 0 ∨ u.x3 = 0 := by
  revert u hu
  decide

private lemma signOrbit8_monomial_sum (u : Vec4G)
    (hu : u.x0 = 0 ∨ u.x1 = 0 ∨ u.x2 = 0 ∨ u.x3 = 0) (a b c d : ℕ) :
    ((signOrbit8 u).map fun y => y.x0 ^ a * y.x1 ^ b * y.x2 ^ c * y.x3 ^ d).sum =
      if Even a ∧ Even b ∧ Even c ∧ Even d then
        GoldenInt.ofInt 8 * (u.x0 ^ a * u.x1 ^ b * u.x2 ^ c * u.x3 ^ d)
      else 0 := by
  have h8 : GoldenInt.ofInt 2 * GoldenInt.ofInt 2 * GoldenInt.ofInt 2 = GoldenInt.ofInt 8 := by
    decide
  unfold signOrbit8
  by_cases h0 : u.x0 = 0
  · simp only [h0, ↓reduceIte]
    have hexp : ((([1, -1] : List GoldenInt).flatMap fun s1 =>
        ([1, -1] : List GoldenInt).flatMap fun s2 =>
        ([1, -1] : List GoldenInt).map fun s3 =>
          (⟨0, s1 * u.x1, s2 * u.x2, s3 * u.x3⟩ : Vec4G)).map
          fun y => y.x0 ^ a * y.x1 ^ b * y.x2 ^ c * y.x3 ^ d).sum =
        ((1 : GoldenInt) ^ b + (-1 : GoldenInt) ^ b) *
        ((1 : GoldenInt) ^ c + (-1 : GoldenInt) ^ c) *
        ((1 : GoldenInt) ^ d + (-1 : GoldenInt) ^ d) *
        ((0 : GoldenInt) ^ a * u.x1 ^ b * u.x2 ^ c * u.x3 ^ d) := by
      simp; ring
    rw [hexp, sign_pair_pow b, sign_pair_pow c, sign_pair_pow d]
    by_cases ha : Even a <;> by_cases hb : Even b <;> by_cases hc : Even c <;> by_cases hd : Even d <;>
      simp [ha, hb, hc, hd, h8, zero_pow_of_not_even]
  · simp only [h0, ↓reduceIte]
    by_cases h1 : u.x1 = 0
    · simp only [h1, ↓reduceIte]
      have hexp : ((([1, -1] : List GoldenInt).flatMap fun s0 =>
          ([1, -1] : List GoldenInt).flatMap fun s2 =>
          ([1, -1] : List GoldenInt).map fun s3 =>
            (⟨s0 * u.x0, 0, s2 * u.x2, s3 * u.x3⟩ : Vec4G)).map
            fun y => y.x0 ^ a * y.x1 ^ b * y.x2 ^ c * y.x3 ^ d).sum =
          ((1 : GoldenInt) ^ a + (-1 : GoldenInt) ^ a) *
          ((1 : GoldenInt) ^ c + (-1 : GoldenInt) ^ c) *
          ((1 : GoldenInt) ^ d + (-1 : GoldenInt) ^ d) *
          (u.x0 ^ a * (0 : GoldenInt) ^ b * u.x2 ^ c * u.x3 ^ d) := by
        simp; ring
      rw [hexp, sign_pair_pow a, sign_pair_pow c, sign_pair_pow d]
      by_cases ha : Even a <;> by_cases hb : Even b <;> by_cases hc : Even c <;> by_cases hd : Even d <;>
        simp [ha, hb, hc, hd, h8, zero_pow_of_not_even]
    · simp only [h1, ↓reduceIte]
      by_cases h2 : u.x2 = 0
      · simp only [h2, ↓reduceIte]
        have hexp : ((([1, -1] : List GoldenInt).flatMap fun s0 =>
            ([1, -1] : List GoldenInt).flatMap fun s1 =>
            ([1, -1] : List GoldenInt).map fun s3 =>
              (⟨s0 * u.x0, s1 * u.x1, 0, s3 * u.x3⟩ : Vec4G)).map
              fun y => y.x0 ^ a * y.x1 ^ b * y.x2 ^ c * y.x3 ^ d).sum =
            ((1 : GoldenInt) ^ a + (-1 : GoldenInt) ^ a) *
            ((1 : GoldenInt) ^ b + (-1 : GoldenInt) ^ b) *
            ((1 : GoldenInt) ^ d + (-1 : GoldenInt) ^ d) *
            (u.x0 ^ a * u.x1 ^ b * (0 : GoldenInt) ^ c * u.x3 ^ d) := by
          simp; ring
        rw [hexp, sign_pair_pow a, sign_pair_pow b, sign_pair_pow d]
        by_cases ha : Even a <;> by_cases hb : Even b <;> by_cases hc : Even c <;> by_cases hd : Even d <;>
          simp [ha, hb, hc, hd, h8, zero_pow_of_not_even]
      · simp only [h2, ↓reduceIte]
        have h3 : u.x3 = 0 := by tauto
        have hexp : ((([1, -1] : List GoldenInt).flatMap fun s0 =>
            ([1, -1] : List GoldenInt).flatMap fun s1 =>
            ([1, -1] : List GoldenInt).map fun s2 =>
              (⟨s0 * u.x0, s1 * u.x1, s2 * u.x2, 0⟩ : Vec4G)).map
              fun y => y.x0 ^ a * y.x1 ^ b * y.x2 ^ c * y.x3 ^ d).sum =
            ((1 : GoldenInt) ^ a + (-1 : GoldenInt) ^ a) *
            ((1 : GoldenInt) ^ b + (-1 : GoldenInt) ^ b) *
            ((1 : GoldenInt) ^ c + (-1 : GoldenInt) ^ c) *
            (u.x0 ^ a * u.x1 ^ b * u.x2 ^ c * (0 : GoldenInt) ^ d) := by
          simp; ring
        rw [hexp, sign_pair_pow a, sign_pair_pow b, sign_pair_pow c, h3]
        by_cases ha : Even a <;> by_cases hb : Even b <;> by_cases hc : Even c <;> by_cases hd : Even d <;>
          simp [ha, hb, hc, hd, h8, zero_pow_of_not_even]

private lemma list_sum_map_flatMap {α β R : Type*} [AddCommMonoid R]
    (L : List α) (f : α → List β) (g : β → R) :
    ((L.flatMap f).map g).sum = (L.map fun x => ((f x).map g).sum).sum := by
  induction L with
  | nil => simp
  | cons x xs ih => simp [List.flatMap_cons, List.map_append, List.sum_append, ih]

private lemma v600TypeC_monomial_sum (a b c d : ℕ) :
    (v600TypeC.map fun y => y.x0 ^ a * y.x1 ^ b * y.x2 ^ c * y.x3 ^ d).sum =
      if Even a ∧ Even b ∧ Even c ∧ Even d then
        GoldenInt.ofInt 8 *
          (typeCBase.map fun u => u.x0 ^ a * u.x1 ^ b * u.x2 ^ c * u.x3 ^ d).sum
      else 0 := by
  unfold v600TypeC
  rw [list_sum_map_flatMap]
  have hterm : ∀ u ∈ typeCBase,
      ((signOrbit8 u).map fun y => y.x0 ^ a * y.x1 ^ b * y.x2 ^ c * y.x3 ^ d).sum =
      if Even a ∧ Even b ∧ Even c ∧ Even d then
        GoldenInt.ofInt 8 * (u.x0 ^ a * u.x1 ^ b * u.x2 ^ c * u.x3 ^ d)
      else 0 := fun u hu => signOrbit8_monomial_sum u (typeCBase_has_zero u hu) a b c d
  rw [List.map_congr_left hterm]
  split_ifs with h
  · rw [← List.sum_map_mul_left]
  · simp

lemma v600MonomialSum_eq (a b c d : ℕ) :
    v600MonomialSum a b c d =
      if Even a ∧ Even b ∧ Even c ∧ Even d then
        v600EvenOrbitSum (a / 2) (b / 2) (c / 2) (d / 2)
      else 0 := by
  unfold v600MonomialSum v600List
  simp only [List.map_append, List.sum_append,
    v600TypeA_monomial_sum, v600TypeB_monomial_sum, v600TypeC_monomial_sum]
  split_ifs with h
  · rcases h with ⟨⟨pa, rfl⟩, ⟨pb, rfl⟩, ⟨pc, rfl⟩, ⟨pd, rfl⟩⟩
    simp only [v600EvenOrbitSum, ← two_mul, Nat.mul_div_right _ (by norm_num : 0 < 2)]
  · simp

/-- Fast factorial-based binomial coefficient for rapid kernel `decide` evaluation. -/
def fastChoose (n k : ℕ) : ℕ :=
  Nat.factorial n / (Nat.factorial k * Nat.factorial (n - k))

lemma fastChoose_eq_choose {n k : ℕ} (hk : k ≤ n) : fastChoose n k = Nat.choose n k :=
  (Nat.choose_eq_factorial_div_factorial hk).symm

/-- Exact integer kernel check of the `600`-cell even-moment identity at degree `2m`
with integer scaling factor `scale = 120 · 2^(2m) · c_{2m}`. -/
def check600CellMoment (m : ℕ) (scale : ℤ) : Bool :=
  (List.range (m + 1)).all fun p =>
  (List.range (m - p + 1)).all fun q =>
  (List.range (m - p - q + 1)).all fun r =>
    let s := m - p - q - r
    let lhsMult : ℤ :=
      (fastChoose (2 * m) (2 * p) * fastChoose (2 * m - 2 * p) (2 * q) *
       fastChoose (2 * m - 2 * p - 2 * q) (2 * r) : ℕ)
    let rhsMult : ℤ :=
      scale * (fastChoose m p * fastChoose (m - p) q * fastChoose (m - p - q) r : ℕ)
    GoldenInt.ofInt lhsMult * v600EvenOrbitSum p q r s == GoldenInt.ofInt rhsMult

lemma check600CellMoment_1 : check600CellMoment 1 120 = true := by decide
lemma check600CellMoment_2 : check600CellMoment 2 240 = true := by decide
lemma check600CellMoment_3 : check600CellMoment 3 600 = true := by decide
lemma check600CellMoment_4 : check600CellMoment 4 1680 = true := by decide
set_option maxHeartbeats 800000 in
lemma check600CellMoment_5 : check600CellMoment 5 5040 = true := by decide

private lemma dot_doubled_eq (n : Fin 4 → ℝ) (y : Vec4G) :
    (∑ k : Fin 4, n k * toSphereVec y k) =
      (1 / 2 : ℝ) *
        (n 0 * GoldenInt.toReal y.x0 + n 1 * GoldenInt.toReal y.x1 +
         n 2 * GoldenInt.toReal y.x2 + n 3 * GoldenInt.toReal y.x3) := by
  simp only [Fin.sum_univ_four, toSphereVec]
  ring

private lemma v600_even_moment_of_check (m : ℕ) (scale : ℤ)
    (hchk : check600CellMoment m scale = true) (n : Fin 4 → ℝ) :
    (v600List.map fun y =>
      (n 0 * GoldenInt.toReal y.x0 + n 1 * GoldenInt.toReal y.x1 +
       n 2 * GoldenInt.toReal y.x2 + n 3 * GoldenInt.toReal y.x3) ^ (2 * m)).sum =
      (scale : ℝ) * (∑ k : Fin 4, n k ^ 2) ^ m := by
  have hinner : ∀ y : Vec4G,
      (n 0 * GoldenInt.toReal y.x0 + n 1 * GoldenInt.toReal y.x1 +
       n 2 * GoldenInt.toReal y.x2 + n 3 * GoldenInt.toReal y.x3) ^ (2 * m) =
        ∑ a ∈ Finset.range (2 * m + 1),
        ∑ b ∈ Finset.range (2 * m - a + 1),
        ∑ c ∈ Finset.range (2 * m - a - b + 1),
          ((Nat.choose (2 * m) a * Nat.choose (2 * m - a) b *
            Nat.choose (2 * m - a - b) c : ℕ) : ℝ) *
            ((n 0 ^ a * n 1 ^ b * n 2 ^ c * n 3 ^ (2 * m - a - b - c)) *
             GoldenInt.toReal (y.x0 ^ a * y.x1 ^ b * y.x2 ^ c * y.x3 ^ (2 * m - a - b - c))) := by
    intro y
    rw [four_add_pow]
    refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ =>
      Finset.sum_congr rfl fun c _ => ?_
    simp only [mul_pow, map_mul, map_pow]
    ring
  simp_rw [hinner]
  have hswap : ∀ (L : List Vec4G) (f : Vec4G → ℕ → ℕ → ℕ → ℝ),
      (L.map fun y =>
        ∑ a ∈ Finset.range (2 * m + 1),
        ∑ b ∈ Finset.range (2 * m - a + 1),
        ∑ c ∈ Finset.range (2 * m - a - b + 1), f y a b c).sum =
      ∑ a ∈ Finset.range (2 * m + 1),
      ∑ b ∈ Finset.range (2 * m - a + 1),
      ∑ c ∈ Finset.range (2 * m - a - b + 1), (L.map fun y => f y a b c).sum := by
    intro L f
    induction L with
    | nil => simp
    | cons y ys ih =>
      simp only [List.map_cons, List.sum_cons, ih]
      simp_rw [← Finset.sum_add_distrib]
  rw [hswap]
  have hpull : ∀ a b c : ℕ,
      (v600List.map fun y =>
        ((Nat.choose (2 * m) a * Nat.choose (2 * m - a) b *
          Nat.choose (2 * m - a - b) c : ℕ) : ℝ) *
          ((n 0 ^ a * n 1 ^ b * n 2 ^ c * n 3 ^ (2 * m - a - b - c)) *
           GoldenInt.toReal (y.x0 ^ a * y.x1 ^ b * y.x2 ^ c * y.x3 ^ (2 * m - a - b - c)))).sum =
      ((Nat.choose (2 * m) a * Nat.choose (2 * m - a) b *
        Nat.choose (2 * m - a - b) c : ℕ) : ℝ) *
        (n 0 ^ a * n 1 ^ b * n 2 ^ c * n 3 ^ (2 * m - a - b - c)) *
        GoldenInt.toReal (v600MonomialSum a b c (2 * m - a - b - c)) := by
    intro a b c
    unfold v600MonomialSum
    have hmap : ∀ (L : List Vec4G) (K : ℝ) (g : Vec4G → GoldenInt),
        (L.map fun y => K * GoldenInt.toReal (g y)).sum = K * GoldenInt.toReal (L.map g).sum := by
      intro L K g
      induction L with
      | nil => simp
      | cons y ys ih =>
        simp only [List.map_cons, List.sum_cons, map_add, mul_add, ih]
    have hrew := hmap v600List
      (((Nat.choose (2 * m) a * Nat.choose (2 * m - a) b *
        Nat.choose (2 * m - a - b) c : ℕ) : ℝ) *
        (n 0 ^ a * n 1 ^ b * n 2 ^ c * n 3 ^ (2 * m - a - b - c)))
      (fun y => y.x0 ^ a * y.x1 ^ b * y.x2 ^ c * y.x3 ^ (2 * m - a - b - c))
    simpa [mul_assoc] using hrew
  simp_rw [hpull, v600MonomialSum_eq]
  rw [Fin.sum_univ_four, four_add_pow (n 0 ^ 2) (n 1 ^ 2) (n 2 ^ 2) (n 3 ^ 2) m,
    Finset.mul_sum]
  have hsum_even : ∀ (N : ℕ) (F : ℕ → ℝ),
      (∀ t ∈ Finset.range (2 * N + 1), ¬ Even t → F t = 0) →
      ∑ t ∈ Finset.range (2 * N + 1), F t = ∑ u ∈ Finset.range (N + 1), F (2 * u) := by
    intro N F hF
    rw [← Finset.sum_filter_of_ne (p := fun t => Even t) (fun t ht hne => by
      by_contra hnot; exact hne (hF t ht hnot))]
    refine Finset.sum_nbij (fun t => t / 2) ?_ ?_ ?_ ?_
    · intro t ht
      simp only [Finset.mem_filter, Finset.mem_range] at ht ⊢
      omega
    · intro t1 ht1 t2 ht2 hdiv
      simp only [Finset.mem_coe, Finset.mem_filter] at ht1 ht2
      rcases ht1.2 with ⟨u1, rfl⟩
      rcases ht2.2 with ⟨u2, rfl⟩
      dsimp only at hdiv
      omega
    · intro u hu
      simp only [Finset.mem_coe, Finset.mem_range] at hu
      refine ⟨2 * u, ?_, by dsimp; omega⟩
      simp only [Finset.mem_coe, Finset.mem_filter, Finset.mem_range]
      exact ⟨by omega, ⟨u, by omega⟩⟩
    · intro t ht
      simp only [Finset.mem_filter] at ht
      rcases ht.2 with ⟨u, rfl⟩
      congr 1; omega
  rw [hsum_even m _ (fun a _ hna => by
    refine Finset.sum_eq_zero fun b _ => Finset.sum_eq_zero fun c _ => ?_
    simp [hna])]
  refine Finset.sum_congr rfl fun p hp => ?_
  have hp' : p ≤ m := Nat.lt_succ_iff.mp (Finset.mem_range.mp hp)
  have hmp : 2 * m - 2 * p = 2 * (m - p) := by omega
  rw [hmp, hsum_even (m - p) _ (fun b _ hnb => by
    refine Finset.sum_eq_zero fun c _ => ?_
    simp [hnb]), Finset.mul_sum]
  refine Finset.sum_congr rfl fun q hq => ?_
  have hq' : q ≤ m - p := Nat.lt_succ_iff.mp (Finset.mem_range.mp hq)
  have hmpq : 2 * (m - p) - 2 * q = 2 * (m - p - q) := by omega
  rw [hmpq, hsum_even (m - p - q) _ (fun c _ hnc => by
    simp only [hnc, false_and, and_false, ↓reduceIte, map_zero, mul_zero]), Finset.mul_sum]
  refine Finset.sum_congr rfl fun r hr => ?_
  have hr' : r ≤ m - p - q := Nat.lt_succ_iff.mp (Finset.mem_range.mp hr)
  have hmpqr : 2 * (m - p - q) - 2 * r = 2 * (m - p - q - r) := by omega
  have hev : Even (2 * p) ∧ Even (2 * q) ∧ Even (2 * r) ∧ Even (2 * (m - p - q - r)) :=
    ⟨⟨p, by omega⟩, ⟨q, by omega⟩, ⟨r, by omega⟩, ⟨m - p - q - r, by omega⟩⟩
  rw [hmpqr]
  simp only [hev, Nat.mul_div_right _ (by norm_num : 0 < 2)]
  have hchk' := hchk
  simp only [check600CellMoment, List.all_eq_true, List.mem_range, beq_iff_eq] at hchk'
  have hG := hchk' p (by omega) q (by omega) r (by omega)
  rw [fastChoose_eq_choose (by omega), fastChoose_eq_choose (by omega),
    fastChoose_eq_choose (by omega), fastChoose_eq_choose (by omega),
    fastChoose_eq_choose (by omega), fastChoose_eq_choose (by omega)] at hG
  have hR := congrArg GoldenInt.toReal hG
  simp only [map_mul, GoldenInt.toReal_ofInt] at hR
  have hmp_back : 2 * m - 2 * p = 2 * (m - p) := by omega
  have hmpq_back : 2 * (m - p) - 2 * q = 2 * (m - p - q) := by omega
  rw [hmp_back, hmpq_back] at hR
  push_cast at hR
  simp only [← pow_mul]
  calc ((Nat.choose (2 * m) (2 * p) * Nat.choose (2 * (m - p)) (2 * q) *
          Nat.choose (2 * (m - p - q)) (2 * r) : ℕ) : ℝ) *
        (n 0 ^ (2 * p) * n 1 ^ (2 * q) * n 2 ^ (2 * r) * n 3 ^ (2 * (m - p - q - r))) *
        GoldenInt.toReal (v600EvenOrbitSum p q r (m - p - q - r))
      = (((Nat.choose (2 * m) (2 * p) : ℝ) * (Nat.choose (2 * (m - p)) (2 * q) : ℝ) *
          (Nat.choose (2 * (m - p - q)) (2 * r) : ℝ)) *
          GoldenInt.toReal (v600EvenOrbitSum p q r (m - p - q - r))) *
        (n 0 ^ (2 * p) * n 1 ^ (2 * q) * n 2 ^ (2 * r) * n 3 ^ (2 * (m - p - q - r))) := by
        push_cast; ring
    _ = ((scale : ℝ) * ((Nat.choose m p : ℝ) * (Nat.choose (m - p) q : ℝ) *
          (Nat.choose (m - p - q) r : ℝ))) *
        (n 0 ^ (2 * p) * n 1 ^ (2 * q) * n 2 ^ (2 * r) * n 3 ^ (2 * (m - p - q - r))) := by
        rw [hR]
    _ = (scale : ℝ) *
        (((Nat.choose m p * Nat.choose (m - p) q * Nat.choose (m - p - q) r : ℕ) : ℝ) *
        (n 0 ^ (2 * p) * n 1 ^ (2 * q) * n 2 ^ (2 * r) * n 3 ^ (2 * (m - p - q - r)))) := by
        push_cast; ring

private lemma v600_odd_moment_zero (k : ℕ) (hk : Odd k) (n : Fin 4 → ℝ) :
    (v600List.map fun y => (∑ j : Fin 4, n j * toSphereVec y j) ^ k).sum = 0 := by
  have hscale : ∀ y : Vec4G,
      (∑ j : Fin 4, n j * toSphereVec y j) ^ k =
        (1 / 2 ^ k : ℝ) *
          (n 0 * GoldenInt.toReal y.x0 + n 1 * GoldenInt.toReal y.x1 +
           n 2 * GoldenInt.toReal y.x2 + n 3 * GoldenInt.toReal y.x3) ^ k := by
    intro y
    rw [dot_doubled_eq, mul_pow, one_div, inv_pow, one_div]
  simp_rw [hscale]
  have hpull0 : ∀ (L : List Vec4G) (K : ℝ) (f : Vec4G → ℝ),
      (L.map fun y => K * f y).sum = K * (L.map f).sum := by
    intro L K f
    induction L with
    | nil => simp
    | cons y ys ih => simp [List.map_cons, List.sum_cons, mul_add, ih]
  rw [hpull0]
  suffices h0 : (v600List.map fun y =>
      (n 0 * GoldenInt.toReal y.x0 + n 1 * GoldenInt.toReal y.x1 +
       n 2 * GoldenInt.toReal y.x2 + n 3 * GoldenInt.toReal y.x3) ^ k).sum = 0 by
    rw [h0, mul_zero]
  have hinner : ∀ y : Vec4G,
      (n 0 * GoldenInt.toReal y.x0 + n 1 * GoldenInt.toReal y.x1 +
       n 2 * GoldenInt.toReal y.x2 + n 3 * GoldenInt.toReal y.x3) ^ k =
        ∑ a ∈ Finset.range (k + 1),
        ∑ b ∈ Finset.range (k - a + 1),
        ∑ c ∈ Finset.range (k - a - b + 1),
          ((Nat.choose k a * Nat.choose (k - a) b *
            Nat.choose (k - a - b) c : ℕ) : ℝ) *
            ((n 0 ^ a * n 1 ^ b * n 2 ^ c * n 3 ^ (k - a - b - c)) *
             GoldenInt.toReal (y.x0 ^ a * y.x1 ^ b * y.x2 ^ c * y.x3 ^ (k - a - b - c))) := by
    intro y
    rw [four_add_pow]
    refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ =>
      Finset.sum_congr rfl fun c _ => ?_
    simp only [mul_pow, map_mul, map_pow]
    ring
  simp_rw [hinner]
  have hswap : ∀ (L : List Vec4G) (f : Vec4G → ℕ → ℕ → ℕ → ℝ),
      (L.map fun y =>
        ∑ a ∈ Finset.range (k + 1),
        ∑ b ∈ Finset.range (k - a + 1),
        ∑ c ∈ Finset.range (k - a - b + 1), f y a b c).sum =
      ∑ a ∈ Finset.range (k + 1),
      ∑ b ∈ Finset.range (k - a + 1),
      ∑ c ∈ Finset.range (k - a - b + 1), (L.map fun y => f y a b c).sum := by
    intro L f
    induction L with
    | nil => simp
    | cons y ys ih =>
      simp only [List.map_cons, List.sum_cons, ih]
      simp_rw [← Finset.sum_add_distrib]
  rw [hswap]
  refine Finset.sum_eq_zero fun a ha => Finset.sum_eq_zero fun b hb =>
    Finset.sum_eq_zero fun c hc => ?_
  have ha' : a ≤ k := Nat.lt_succ_iff.mp (Finset.mem_range.mp ha)
  have hb' : b ≤ k - a := Nat.lt_succ_iff.mp (Finset.mem_range.mp hb)
  have hc' : c ≤ k - a - b := Nat.lt_succ_iff.mp (Finset.mem_range.mp hc)
  have hnotall : ¬ (Even a ∧ Even b ∧ Even c ∧ Even (k - a - b - c)) := by
    rintro ⟨⟨pa, rfl⟩, ⟨pb, rfl⟩, ⟨pc, rfl⟩, ⟨pd, hpd⟩⟩
    rcases hk with ⟨m, hm⟩
    omega
  have hmap : ∀ (L : List Vec4G) (K : ℝ) (g : Vec4G → GoldenInt),
      (L.map fun y => K * GoldenInt.toReal (g y)).sum = K * GoldenInt.toReal (L.map g).sum := by
    intro L K g
    induction L with
    | nil => simp
    | cons y ys ih => simp only [List.map_cons, List.sum_cons, map_add, mul_add, ih]
  have hrew := hmap v600List
    (((Nat.choose k a * Nat.choose (k - a) b * Nat.choose (k - a - b) c : ℕ) : ℝ) *
      (n 0 ^ a * n 1 ^ b * n 2 ^ c * n 3 ^ (k - a - b - c)))
    (fun y => y.x0 ^ a * y.x1 ^ b * y.x2 ^ c * y.x3 ^ (k - a - b - c))
  have hms : v600MonomialSum a b c (k - a - b - c) = 0 := by
    rw [v600MonomialSum_eq]; simp [hnotall]
  have heq : (v600List.map fun y =>
      ((Nat.choose k a * Nat.choose (k - a) b * Nat.choose (k - a - b) c : ℕ) : ℝ) *
        ((n 0 ^ a * n 1 ^ b * n 2 ^ c * n 3 ^ (k - a - b - c)) *
         GoldenInt.toReal (y.x0 ^ a * y.x1 ^ b * y.x2 ^ c * y.x3 ^ (k - a - b - c)))).sum =
      (((Nat.choose k a * Nat.choose (k - a) b * Nat.choose (k - a - b) c : ℕ) : ℝ) *
        (n 0 ^ a * n 1 ^ b * n 2 ^ c * n 3 ^ (k - a - b - c))) *
      GoldenInt.toReal (v600MonomialSum a b c (k - a - b - c)) := by
    simpa [mul_assoc, v600MonomialSum] using hrew
  rw [heq, hms, map_zero, mul_zero]

/-- **Paper II, Theorem 2.1 (Spherical 11-Design Isotropy of the 600-Cell `2I`):**
For every unit direction vector `n ∈ S^3 ⊂ ℝ^4`:
1. All even directional moments `2m ∈ {2, 4, 6, 8, 10}` over the 120 vertices `V_{600}`
   equal the continuum `SO(4)`-invariant `S^3` integral `(1/4, 1/8, 5/64, 7/128, 21/512)`
   identically.
2. All odd directional moments `2m - 1 ∈ {1, 3, 5, 7, 9, 11}` vanish identically. -/
theorem thm_2_1_600cell_spherical_11_design (n : Fin 4 → ℝ) (hn : ∑ k : Fin 4, n k ^ 2 = 1) :
    ((1 / 120 : ℝ) * (v600List.map fun y => (∑ k : Fin 4, n k * toSphereVec y k) ^ 2).sum = 1 / 4) ∧
    ((1 / 120 : ℝ) * (v600List.map fun y => (∑ k : Fin 4, n k * toSphereVec y k) ^ 4).sum = 1 / 8) ∧
    ((1 / 120 : ℝ) * (v600List.map fun y => (∑ k : Fin 4, n k * toSphereVec y k) ^ 6).sum = 5 / 64) ∧
    ((1 / 120 : ℝ) * (v600List.map fun y => (∑ k : Fin 4, n k * toSphereVec y k) ^ 8).sum = 7 / 128) ∧
    ((1 / 120 : ℝ) * (v600List.map fun y => (∑ k : Fin 4, n k * toSphereVec y k) ^ 10).sum = 21 / 512) ∧
    (∀ k ∈ ({1, 3, 5, 7, 9, 11} : Finset ℕ),
      (1 / 120 : ℝ) * (v600List.map fun y => (∑ j : Fin 4, n j * toSphereVec y j) ^ k).sum = 0) := by
  have hstep : ∀ (m : ℕ) (scale : ℤ), check600CellMoment m scale = true →
      (1 / 120 : ℝ) * (v600List.map fun y => (∑ k : Fin 4, n k * toSphereVec y k) ^ (2 * m)).sum =
        (scale : ℝ) / (120 * 2 ^ (2 * m)) := by
    intro m scale hchk
    have hscale : ∀ y : Vec4G,
        (∑ k : Fin 4, n k * toSphereVec y k) ^ (2 * m) =
          (1 / 2 ^ (2 * m) : ℝ) *
            (n 0 * GoldenInt.toReal y.x0 + n 1 * GoldenInt.toReal y.x1 +
             n 2 * GoldenInt.toReal y.x2 + n 3 * GoldenInt.toReal y.x3) ^ (2 * m) := by
      intro y
      rw [dot_doubled_eq, mul_pow, one_div, inv_pow, one_div]
    simp_rw [hscale]
    have hpull0 : ∀ (L : List Vec4G) (K : ℝ) (f : Vec4G → ℝ),
        (L.map fun y => K * f y).sum = K * (L.map f).sum := by
      intro L K f
      induction L with
      | nil => simp
      | cons y ys ih => simp [List.map_cons, List.sum_cons, mul_add, ih]
    rw [hpull0, v600_even_moment_of_check m scale hchk n, hn, one_pow, mul_one]
    ring
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · simpa using (hstep 1 120 check600CellMoment_1).trans (by norm_num)
  · simpa using (hstep 2 240 check600CellMoment_2).trans (by norm_num)
  · simpa using (hstep 3 600 check600CellMoment_3).trans (by norm_num)
  · simpa using (hstep 4 1680 check600CellMoment_4).trans (by norm_num)
  · simpa using (hstep 5 5040 check600CellMoment_5).trans (by norm_num)
  · intro k hk
    have hodd : Odd k := by
      simp only [Finset.mem_insert, Finset.mem_singleton] at hk
      rcases hk with rfl | rfl | rfl | rfl | rfl | rfl
      · exact ⟨0, rfl⟩
      · exact ⟨1, rfl⟩
      · exact ⟨2, rfl⟩
      · exact ⟨3, rfl⟩
      · exact ⟨4, rfl⟩
      · exact ⟨5, rfl⟩
    rw [v600_odd_moment_zero k hodd n, mul_zero]

/-- **Paper II, Section 2.2 (Table 1 — Hypercubic Lattice Anisotropy):**
On the 8 unit axis vectors `V_cube = {±e_μ}`, the moment along `e_0` is identically `1/4`
for every `m ≥ 1`, departing from the isotropic `S^3` moment `1/8` by `100%` already at `2m = 4`. -/
def vCubeList : List (Fin 4 → ℝ) :=
  [ ![1, 0, 0, 0], ![-1, 0, 0, 0],
    ![0, 1, 0, 0], ![0, -1, 0, 0],
    ![0, 0, 1, 0], ![0, 0, -1, 0],
    ![0, 0, 0, 1], ![0, 0, 0, -1] ]

theorem sec2_2_hypercubic_grid_anisotropy (m : ℕ) (hm : 1 ≤ m) :
    (1 / 8 : ℝ) * (vCubeList.map fun x => (x 0) ^ (2 * m)).sum = 1 / 4 ∧
    ((1 / 4 : ℝ) - 1 / 8) / (1 / 8 : ℝ) = 1 := by
  have hm0 : m ≠ 0 := by omega
  constructor
  · simp [vCubeList, pow_mul, zero_pow hm0]
    norm_num
  · norm_num

/-! ### Sections 2.3 & 3: Myrheim–Meyer 4D Fraction and KR-Melting Action Invariants -/

/-- **Paper II, Section 2.3:** Exact 4D Minkowski Myrheim–Meyer ordering fraction
`f(4) = Γ(5)Γ(2) / (2 Γ(6)) = 4! · 1! / (2 · 5!) = 1/10`. -/
theorem sec2_3_myrheim_meyer_4d :
    ((Nat.factorial 4 * Nat.factorial 1 : ℚ) / (2 * Nat.factorial 5)) = 1 / 10 := by
  norm_num [Nat.factorial]

/-- Exact center order `|Z(2I)| = 2` directly on `BinaryIcosahedral = SL(2, 𝔽₅)`. -/
theorem card_center_BinaryIcosahedral :
    Nat.card (Subgroup.center BinaryIcosahedral) = 2 := by
  have hmem : ∀ g : BinaryIcosahedral, g ∈ Subgroup.center BinaryIcosahedral ↔ g = 1 ∨ g = -1 := by
    intro g
    constructor
    · intro hg
      have hc := Subgroup.mem_center_iff.mp hg
      let u : BinaryIcosahedral := ⟨!![1, 1; 0, 1], by decide⟩
      let s : BinaryIcosahedral := ⟨!![0, -1; 1, 0], by decide⟩
      have hu : u.1 * g.1 = g.1 * u.1 := congrArg (fun M : BinaryIcosahedral => M.1) (hc u)
      have hs : s.1 * g.1 = g.1 * s.1 := congrArg (fun M : BinaryIcosahedral => M.1) (hc s)
      have hdet : g.1 0 0 * g.1 1 1 - g.1 0 1 * g.1 1 0 = 1 := by
        rw [← Matrix.det_fin_two]
        exact g.2
      have h00 : g.1 0 1 + g.1 1 1 = g.1 0 0 + g.1 0 1 := by
        simpa [u, Matrix.mul_apply, Fin.sum_univ_two] using congrFun (congrFun hu 0) 1
      have h10 : g.1 1 1 = g.1 1 0 + g.1 1 1 := by
        simpa [u, Matrix.mul_apply, Fin.sum_univ_two] using congrFun (congrFun hu 1) 1
      have h01 : -g.1 1 0 = g.1 0 1 := by
        simpa [s, Matrix.mul_apply, Fin.sum_univ_two] using congrFun (congrFun hs 0) 0
      have h_eq : g.1 0 0 = g.1 1 1 := by
        have := congrArg (fun x => x - g.1 0 1) h00
        simpa using this.symm
      have h_10 : g.1 1 0 = 0 := by
        have := congrArg (fun x => x - g.1 1 1) h10
        simpa using this.symm
      have h_01 : g.1 0 1 = 0 := by
        rw [h_10, neg_zero] at h01
        exact h01.symm
      have hsq : g.1 0 0 * g.1 0 0 = 1 := by
        rw [← h_eq, h_01, h_10] at hdet
        simpa using hdet
      have hval : ∀ x : ZMod 5, x * x = 1 → x = 1 ∨ x = -1 := by decide
      rcases hval (g.1 0 0) hsq with h1 | hm1
      · left; ext i j; fin_cases i <;> fin_cases j <;> simp [h1, h_eq.symm, h_10, h_01]
      · right; ext i j; fin_cases i <;> fin_cases j <;> simp [hm1, h_eq.symm, h_10, h_01]
    · rintro (rfl | rfl)
      · exact Subgroup.one_mem _
      · rw [Subgroup.mem_center_iff]
        intro h; ext i j; simp
  have e : Subgroup.center BinaryIcosahedral ≃ Bool :=
    { toFun := fun g => decide (g.1 = 1)
      invFun := fun b => if b then ⟨1, (hmem 1).mpr (Or.inl rfl)⟩
        else ⟨-1, (hmem (-1)).mpr (Or.inr rfl)⟩
      left_inv := fun ⟨g, hg⟩ => by
        rcases (hmem g).mp hg with rfl | rfl
        · simp
        · have hne : (-1 : BinaryIcosahedral) ≠ 1 := by decide
          simp [hne]
      right_inv := fun b => by
        cases b
        · have hne : (-1 : BinaryIcosahedral) ≠ 1 := by decide
          simp [hne]
        · simp }
  rw [Nat.card_congr e, Nat.card_eq_fintype_card, Fintype.card_bool]

/-- Exact center order `|Z(Σ(216×3))| = 3` directly on `Sigma648 = Delta27 ⋊ SL(2, 𝔽₃)`. -/
theorem card_center_Sigma648 :
    Nat.card (Subgroup.center Sigma648) = 3 := by
  have hmem : ∀ g : Sigma648, g ∈ Subgroup.center Sigma648 ↔
      g.left.x = 0 ∧ g.left.y = 0 ∧ g.right = 1 := by
    intro g
    constructor
    · intro hg
      have hc := Subgroup.mem_center_iff.mp hg
      have hneg := congrArg SemidirectProduct.left (hc (SemidirectProduct.inr (-1)))
      simp only [SemidirectProduct.mul_left, SemidirectProduct.left_inr,
        SemidirectProduct.right_inr, one_mul, map_one, mul_one] at hneg
      have hact_neg : (sl2F3ActionOnDelta27 (-1)) g.left = ⟨-g.left.x, -g.left.y, g.left.z⟩ := by
        ext <;> simp [sl2F3ActionOnDelta27]
      rw [hact_neg] at hneg
      have hneg_zero : ∀ a : ZMod 3, -a = a → a = 0 := by decide
      have hx : g.left.x = 0 := hneg_zero g.left.x (congrArg Delta27.x hneg)
      have hy : g.left.y = 0 := hneg_zero g.left.y (congrArg Delta27.y hneg)
      have hA1 := congrArg SemidirectProduct.left (hc (SemidirectProduct.inl ⟨1, 0, 0⟩))
      have hA2 := congrArg SemidirectProduct.left (hc (SemidirectProduct.inl ⟨0, 1, 0⟩))
      simp only [SemidirectProduct.mul_left, SemidirectProduct.left_inl,
        SemidirectProduct.right_inl, map_one, MulAut.one_apply] at hA1 hA2
      have hcentral : ∀ d : Delta27, g.left * d = d * g.left := fun d => by
        have hmem_z : g.left ∈ Subgroup.center Delta27 := by
          rw [center_Delta27_eq_ker]
          change (g.left.x, g.left.y) = (0, 0)
          exact Prod.ext hx hy
        exact ((Subgroup.mem_center_iff.mp hmem_z) d).symm
      rw [hcentral] at hA1 hA2
      have he1 : (sl2F3ActionOnDelta27 g.right) ⟨1, 0, 0⟩ = ⟨1, 0, 0⟩ :=
        mul_right_cancel hA1.symm
      have he2 : (sl2F3ActionOnDelta27 g.right) ⟨0, 1, 0⟩ = ⟨0, 1, 0⟩ :=
        mul_right_cancel hA2.symm
      have hA : g.right = 1 := by
        have h00 : g.right.1 0 0 = 1 := by
          simpa [sl2F3ActionOnDelta27] using congrArg Delta27.x he1
        have h10 : g.right.1 1 0 = 0 := by
          simpa [sl2F3ActionOnDelta27] using congrArg Delta27.y he1
        have h01 : g.right.1 0 1 = 0 := by
          simpa [sl2F3ActionOnDelta27] using congrArg Delta27.x he2
        have h11 : g.right.1 1 1 = 1 := by
          simpa [sl2F3ActionOnDelta27] using congrArg Delta27.y he2
        ext i j; fin_cases i <;> fin_cases j <;> simp [h00, h10, h01, h11]
      exact ⟨hx, hy, hA⟩
    · rintro ⟨hx, hy, hA⟩
      rw [Subgroup.mem_center_iff]
      intro h
      have hgl : g.left = ⟨0, 0, g.left.z⟩ := Delta27.ext hx hy rfl
      apply SemidirectProduct.ext
      · simp only [SemidirectProduct.mul_left, hA, map_one, MulAut.one_apply]
        rw [hgl]
        have hfix : (sl2F3ActionOnDelta27 h.right) ⟨0, 0, g.left.z⟩ = ⟨0, 0, g.left.z⟩ := by
          ext <;> simp [sl2F3ActionOnDelta27]
        rw [hfix]
        refine Delta27.ext ?_ ?_ ?_
        · change h.left.x + 0 = 0 + h.left.x; ring
        · change h.left.y + 0 = 0 + h.left.y; ring
        · change h.left.z + g.left.z + (h.left.x * 0 - h.left.y * 0) =
            g.left.z + h.left.z + (0 * h.left.y - 0 * h.left.x); ring
      · simp [hA]
  have e : Subgroup.center Sigma648 ≃ ZMod 3 :=
    { toFun := fun g => g.1.left.z
      invFun := fun z => ⟨SemidirectProduct.inl ⟨0, 0, z⟩, (hmem _).mpr ⟨rfl, rfl, rfl⟩⟩
      left_inv := fun ⟨g, hg⟩ => by
        rcases (hmem g).mp hg with ⟨hx, hy, hA⟩
        apply Subtype.ext
        apply SemidirectProduct.ext
        · exact Delta27.ext hx.symm hy.symm rfl
        · exact hA.symm
      right_inv := fun z => rfl }
  rw [Nat.card_congr e, Nat.card_eq_fintype_card, ZMod.card]

/-- **Paper II, Section 3 (KR-Pancake MCMC Action Constants):**
Exact group-theoretic invariants entering the coordinate-free poset action `S[P, G⋆]`. -/
theorem sec3_mcmc_action_group_invariants :
    Nat.card (Subgroup.center BinaryIcosahedral) *
      Nat.card (Subgroup.center Sigma648) = 6 ∧
    Nat.card (Group.Abelianization Gstar) = 81 ∧
    Nat.card (Group.Abelianization G3) = 27 ∧
    Nat.choose 4 2 = 6 := by
  refine ⟨?_, card_abelianization_Gstar, card_abelianization_G3, by decide⟩
  rw [card_center_BinaryIcosahedral, card_center_Sigma648]

/-! ### Section 4: Voronoi Chiral Dirac Operator and Experiment 3 Peter–Weyl Branching -/

/-- Complex `4 × 4` chiral Pauli block `diag(-i n·σ, +i n·σ)` from Paper II Eq. (6). -/
noncomputable def chiralDiracBlock (v : Fin 3 → ℝ) : Matrix (Fin 4) (Fin 4) ℂ :=
  let v0 : ℂ := v 0; let v1 : ℂ := v 1; let v2 : ℂ := v 2
  !![ -Complex.I * v2,                 -Complex.I * (v0 - Complex.I * v1), 0, 0;
      -Complex.I * (v0 + Complex.I * v1), Complex.I * v2,                  0, 0;
       0, 0,  Complex.I * v2,                  Complex.I * (v0 - Complex.I * v1);
       0, 0,  Complex.I * (v0 + Complex.I * v1), -Complex.I * v2 ]

/-- Complex `4 × 4` chiral mass matrix `m · [[0, I_2], [I_2, 0]]`. -/
noncomputable def chiralMassBlock (m : ℝ) : Matrix (Fin 4) (Fin 4) ℂ :=
  Matrix.of fun i j =>
    if (i.1 < 2 ∧ j.1 = i.1 + 2) ∨ (2 ≤ i.1 ∧ i.1 = j.1 + 2) then (m : ℂ) else 0

lemma chiralDiracBlock_conjTranspose (v : Fin 3 → ℝ) :
    (chiralDiracBlock v)ᴴ = -chiralDiracBlock v := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [chiralDiracBlock, Matrix.conjTranspose_apply, Complex.conj_ofReal] <;> ring

lemma chiralDiracBlock_neg (v : Fin 3 → ℝ) :
    chiralDiracBlock (fun k => -v k) = -chiralDiracBlock v := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [chiralDiracBlock] <;> ring

lemma chiralMassBlock_conjTranspose (m : ℝ) :
    (chiralMassBlock m)ᴴ = chiralMassBlock m := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [chiralMassBlock, Matrix.conjTranspose_apply, Complex.conj_ofReal]

/-- The finite-volume Voronoi chiral Dirac operator `H` of Paper II Eq. (6). -/
noncomputable def voronoiDiracOp {V : Type*} [Fintype V]
    (vol : V → ℝ) (area : V → V → ℝ) (normal : V → V → Fin 3 → ℝ) (m : ℝ)
    (ψ : V → Fin 4 → ℂ) (u : V) : Fin 4 → ℂ :=
  fun α =>
    ((vol u : ℂ)⁻¹) *
      ∑ v : V, ((area u v / 2 : ℝ) : ℂ) * ∑ β : Fin 4, chiralDiracBlock (normal u v) α β * ψ v β +
    ∑ β : Fin 4, chiralMassBlock m α β * ψ u β

/-- Voronoi-weighted inner product `⟨Φ, Ψ⟩_V = ∑_u V_u Φ(u)† Ψ(u)`. -/
noncomputable def voronoiInner {V : Type*} [Fintype V]
    (vol : V → ℝ) (φ ψ : V → Fin 4 → ℂ) : ℂ :=
  ∑ u : V, (vol u : ℂ) * ∑ α : Fin 4, star (φ u α) * ψ u α

/-- **Paper II, Section 4.1 (Identity (i) — Exact Self-Adjointness of the Voronoi Dirac Operator):**
For any finite Voronoi mesh with symmetric face areas `A_{uv} = A_{vu}`, antisymmetric unit
normals `n_{vu} = -n_{uv}`, nonzero cell volumes `V_u ≠ 0`, and real mass `m`, the chiral
Dirac operator `H` is strictly self-adjoint in `⟨·, ·⟩_V`: `⟨Φ, H Ψ⟩_V = ⟨H Φ, Ψ⟩_V`. -/
theorem sec4_voronoi_dirac_self_adjoint {V : Type*} [Fintype V]
    (vol : V → ℝ) (hvol : ∀ u, vol u ≠ 0)
    (area : V → V → ℝ) (harea : ∀ u v, area u v = area v u)
    (normal : V → V → Fin 3 → ℝ) (hnorm : ∀ u v k, normal v u k = -normal u v k)
    (m : ℝ) (φ ψ : V → Fin 4 → ℂ) :
    voronoiInner vol φ (voronoiDiracOp vol area normal m ψ) =
      voronoiInner vol (voronoiDiracOp vol area normal m φ) ψ := by
  have hkill : ∀ u : V, (vol u : ℂ) * (vol u : ℂ)⁻¹ = 1 := fun u =>
    mul_inv_cancel₀ (Complex.ofReal_ne_zero.mpr (hvol u))
  have hlhs : voronoiInner vol φ (voronoiDiracOp vol area normal m ψ) =
      (∑ u : V, ∑ v : V, ((area u v / 2 : ℝ) : ℂ) *
        ∑ α : Fin 4, ∑ β : Fin 4,
          star (φ u α) * chiralDiracBlock (normal u v) α β * ψ v β) +
      (∑ u : V, (vol u : ℂ) *
        ∑ α : Fin 4, ∑ β : Fin 4,
          star (φ u α) * chiralMassBlock m α β * ψ u β) := by
    unfold voronoiInner voronoiDiracOp
    simp only [mul_add, Finset.sum_add_distrib]
    congr 1
    · refine Finset.sum_congr rfl fun u _ => ?_
      have h1 : (vol u : ℂ) * ∑ α : Fin 4, star (φ u α) *
          ((vol u : ℂ)⁻¹ * ∑ v : V, ((area u v / 2 : ℝ) : ℂ) *
            ∑ β : Fin 4, chiralDiracBlock (normal u v) α β * ψ v β) =
          ∑ α : Fin 4, ∑ v : V, ((area u v / 2 : ℝ) : ℂ) *
            ∑ β : Fin 4, star (φ u α) * chiralDiracBlock (normal u v) α β * ψ v β := by
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun α _ => ?_
        calc (vol u : ℂ) * (star (φ u α) * ((vol u : ℂ)⁻¹ *
              ∑ v : V, ((area u v / 2 : ℝ) : ℂ) *
                ∑ β : Fin 4, chiralDiracBlock (normal u v) α β * ψ v β))
            = ((vol u : ℂ) * (vol u : ℂ)⁻¹) * (star (φ u α) *
              ∑ v : V, ((area u v / 2 : ℝ) : ℂ) *
                ∑ β : Fin 4, chiralDiracBlock (normal u v) α β * ψ v β) := by ring
          _ = star (φ u α) * ∑ v : V, ((area u v / 2 : ℝ) : ℂ) *
                ∑ β : Fin 4, chiralDiracBlock (normal u v) α β * ψ v β := by
              rw [hkill u, one_mul]
          _ = ∑ v : V, ((area u v / 2 : ℝ) : ℂ) *
                ∑ β : Fin 4, star (φ u α) * chiralDiracBlock (normal u v) α β * ψ v β := by
              rw [Finset.mul_sum]
              refine Finset.sum_congr rfl fun v _ => ?_
              rw [← mul_assoc, mul_comm (star (φ u α)), mul_assoc, Finset.mul_sum]
              congr 1
              refine Finset.sum_congr rfl fun β _ => by ring
      rw [h1, Finset.sum_comm]
      refine Finset.sum_congr rfl fun v _ => ?_
      rw [Finset.mul_sum]
    · refine Finset.sum_congr rfl fun u _ => ?_
      congr 1
      refine Finset.sum_congr rfl fun α _ => ?_
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun β _ => by ring
  have hrhs : voronoiInner vol (voronoiDiracOp vol area normal m φ) ψ =
      (∑ u : V, ∑ v : V, ((area u v / 2 : ℝ) : ℂ) *
        ∑ α : Fin 4, ∑ β : Fin 4,
          star (φ v β) * star (chiralDiracBlock (normal u v) α β) * ψ u α) +
      (∑ u : V, (vol u : ℂ) *
        ∑ α : Fin 4, ∑ β : Fin 4,
          star (φ u β) * star (chiralMassBlock m α β) * ψ u α) := by
    unfold voronoiInner voronoiDiracOp
    simp only [star_add, add_mul, Finset.sum_add_distrib, mul_add]
    congr 1
    · refine Finset.sum_congr rfl fun u _ => ?_
      have hvol_star : star ((vol u : ℂ)⁻¹) = (vol u : ℂ)⁻¹ := by
        rw [star_inv₀, Complex.star_def, Complex.conj_ofReal]
      have h1 : (vol u : ℂ) * ∑ α : Fin 4,
          star ((vol u : ℂ)⁻¹ * ∑ v : V, ((area u v / 2 : ℝ) : ℂ) *
            ∑ β : Fin 4, chiralDiracBlock (normal u v) α β * φ v β) * ψ u α =
          ∑ α : Fin 4, ∑ v : V, ((area u v / 2 : ℝ) : ℂ) *
            ∑ β : Fin 4, star (φ v β) * star (chiralDiracBlock (normal u v) α β) * ψ u α := by
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun α _ => ?_
        rw [star_mul, hvol_star, star_sum]
        calc (vol u : ℂ) * ((∑ v : V, star (((area u v / 2 : ℝ) : ℂ) *
              ∑ β : Fin 4, chiralDiracBlock (normal u v) α β * φ v β)) *
              (vol u : ℂ)⁻¹ * ψ u α)
            = ((vol u : ℂ) * (vol u : ℂ)⁻¹) *
              ((∑ v : V, star (((area u v / 2 : ℝ) : ℂ) *
                ∑ β : Fin 4, chiralDiracBlock (normal u v) α β * φ v β)) * ψ u α) := by ring
          _ = (∑ v : V, star (((area u v / 2 : ℝ) : ℂ) *
                ∑ β : Fin 4, chiralDiracBlock (normal u v) α β * φ v β)) * ψ u α := by
              rw [hkill u, one_mul]
          _ = ∑ v : V, ((area u v / 2 : ℝ) : ℂ) *
                ∑ β : Fin 4, star (φ v β) * star (chiralDiracBlock (normal u v) α β) * ψ u α := by
              rw [Finset.sum_mul]
              refine Finset.sum_congr rfl fun v _ => ?_
              have hstar_area : star ((area u v / 2 : ℝ) : ℂ) = ((area u v / 2 : ℝ) : ℂ) := by
                rw [Complex.star_def, Complex.conj_ofReal]
              rw [star_mul, hstar_area, star_sum, Finset.sum_mul, Finset.sum_mul, Finset.mul_sum]
              refine Finset.sum_congr rfl fun β _ => ?_
              rw [star_mul]; ring
      rw [h1, Finset.sum_comm]
      refine Finset.sum_congr rfl fun v _ => ?_
      rw [Finset.mul_sum]
    · refine Finset.sum_congr rfl fun u _ => ?_
      congr 1
      refine Finset.sum_congr rfl fun α _ => ?_
      rw [star_sum, Finset.sum_mul]
      refine Finset.sum_congr rfl fun β _ => ?_
      rw [star_mul]
  rw [hlhs, hrhs]
  congr 1
  · rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun u _ => Finset.sum_congr rfl fun v _ => ?_
    rw [harea v u]
    congr 1
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun α _ => Finset.sum_congr rfl fun β _ => ?_
    have hD : chiralDiracBlock (normal v u) β α =
        star (chiralDiracBlock (normal u v) α β) := by
      have h1 : star (chiralDiracBlock (normal u v) α β) =
          (chiralDiracBlock (normal u v))ᴴ β α := rfl
      have hnv : normal v u = fun k => -normal u v k := funext (hnorm u v)
      rw [h1, chiralDiracBlock_conjTranspose, hnv, chiralDiracBlock_neg]
    rw [hD]
  · refine Finset.sum_congr rfl fun u _ => ?_
    congr 1
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun α _ => Finset.sum_congr rfl fun β _ => ?_
    have hM : chiralMassBlock m β α = star (chiralMassBlock m α β) := by
      have h1 : star (chiralMassBlock m α β) = (chiralMassBlock m)ᴴ β α := rfl
      rw [h1, chiralMassBlock_conjTranspose]
    rw [hM]

/-- **Paper II, Section 4.1 (Identity (ii) — Divergence-Free Constant-Spinor Annihilation):**
If every Voronoi cell satisfies Gauss's divergence closure `∑_v A_{uv} n_{uv} = 0`, then
the massless Voronoi Dirac operator annihilates every constant spinor identically. -/
theorem sec4_voronoi_dirac_divergence_free {V : Type*} [Fintype V]
    (vol : V → ℝ) (area : V → V → ℝ) (normal : V → V → Fin 3 → ℝ)
    (hdiv : ∀ u (k : Fin 3), ∑ v : V, area u v * normal u v k = 0)
    (c : Fin 4 → ℂ) (u : V) (α : Fin 4) :
    voronoiDiracOp vol area normal 0 (fun _ => c) u α = 0 := by
  unfold voronoiDiracOp
  have hm0 : ∀ β : Fin 4, chiralMassBlock 0 α β = 0 := fun β => by
    simp [chiralMassBlock]
  simp only [hm0, zero_mul, Finset.sum_const_zero, add_zero]
  suffices hsum : ∑ v : V, ((area u v / 2 : ℝ) : ℂ) *
      ∑ β : Fin 4, chiralDiracBlock (normal u v) α β * c β = 0 by
    rw [hsum, mul_zero]
  have hdivC : ∀ k : Fin 3, ∑ v : V, ((area u v / 2 : ℝ) : ℂ) * (normal u v k : ℂ) = 0 := by
    intro k
    have h := congrArg (fun r : ℝ => ((r / 2 : ℝ) : ℂ)) (hdiv u k)
    simp only [zero_div, Complex.ofReal_zero] at h
    rw [← h]
    push_cast
    rw [Finset.sum_div]
    refine Finset.sum_congr rfl fun v _ => by ring
  trans ∑ β : Fin 4, (∑ v : V, ((area u v / 2 : ℝ) : ℂ) *
      chiralDiracBlock (normal u v) α β) * c β
  · simp_rw [Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun β _ => ?_
    rw [Finset.sum_mul]
    refine Finset.sum_congr rfl fun v _ => by ring
  refine Finset.sum_eq_zero fun β _ => ?_
  suffices h0 : ∑ v : V, ((area u v / 2 : ℝ) : ℂ) * chiralDiracBlock (normal u v) α β = 0 by
    rw [h0, zero_mul]
  have h0 := hdivC 0; have h1 := hdivC 1; have h2 := hdivC 2
  have hlin : ∀ (a0 a1 a2 : ℂ),
      ∑ v : V, ((area u v / 2 : ℝ) : ℂ) *
        (a0 * (normal u v 0 : ℂ) + a1 * (normal u v 1 : ℂ) + a2 * (normal u v 2 : ℂ)) = 0 := by
    intro a0 a1 a2
    calc ∑ v : V, ((area u v / 2 : ℝ) : ℂ) *
            (a0 * (normal u v 0 : ℂ) + a1 * (normal u v 1 : ℂ) + a2 * (normal u v 2 : ℂ))
        = a0 * (∑ v : V, ((area u v / 2 : ℝ) : ℂ) * (normal u v 0 : ℂ)) +
          a1 * (∑ v : V, ((area u v / 2 : ℝ) : ℂ) * (normal u v 1 : ℂ)) +
          a2 * (∑ v : V, ((area u v / 2 : ℝ) : ℂ) * (normal u v 2 : ℂ)) := by
          simp_rw [Finset.mul_sum, ← Finset.sum_add_distrib]
          refine Finset.sum_congr rfl fun v _ => by ring
      _ = 0 := by rw [h0, h1, h2]; ring
  fin_cases α <;> fin_cases β <;> simp [chiralDiracBlock]
  · simpa using hlin 0 0 (-Complex.I)
  · rw [← hlin Complex.I 1 0]
    refine Finset.sum_congr rfl fun v _ => ?_
    push_cast
    linear_combination -((area u v : ℂ) / 2) * (normal u v 1 : ℂ) * Complex.I_sq
  · rw [← hlin Complex.I (-1) 0]
    refine Finset.sum_congr rfl fun v _ => ?_
    push_cast
    linear_combination ((area u v : ℂ) / 2) * (normal u v 1 : ℂ) * Complex.I_sq
  · simpa using hlin 0 0 Complex.I
  · simpa using hlin 0 0 Complex.I
  · rw [← hlin Complex.I 1 0]
    refine Finset.sum_congr rfl fun v _ => ?_
    push_cast
    linear_combination -((area u v : ℂ) / 2) * (normal u v 1 : ℂ) * Complex.I_sq
  · rw [← hlin Complex.I (-1) 0]
    refine Finset.sum_congr rfl fun v _ => ?_
    push_cast
    linear_combination ((area u v : ℂ) / 2) * (normal u v 1 : ℂ) * Complex.I_sq
  · simpa using hlin 0 0 (-Complex.I)

/-- **Paper II, Section 4.1 (Identity (iii) — Local Speed-Tensor Trace):**
Because every Voronoi face lies at perpendicular distance `d_{uv}/2`, the pyramid-volume
relation `V_u = (1/6) ∑_v A_{uv} d_{uv}` implies `(1 / (2 V_u)) ∑_v A_{uv} d_{uv} = 3`. -/
theorem sec4_voronoi_speed_tensor_trace {V : Type*} [Fintype V]
    (vol : V → ℝ) (area dist : V → V → ℝ) (u : V)
    (hvol : vol u ≠ 0)
    (hpyr : vol u = (1 / 6 : ℝ) * ∑ v : V, area u v * dist u v) :
    (1 / (2 * vol u)) * ∑ v : V, area u v * dist u v = 3 := by
  have hsum : ∑ v : V, area u v * dist u v = 6 * vol u := by linarith
  rw [hsum]
  field_simp [hvol]
  ring

/-- **Paper II, Section 4.2 (Experiment 3 — Exact Peter–Weyl Branching & Permutation Count):**
For `3_c ⊗ 3̄_c = 1 ⊕ 8`, the Peter–Weyl singlet/octet branching ratios are `1/9` and `8/9`,
and the `d = 4` Axiom 1.3 vertex sums over `(4!)² = 576` incoming/outgoing link permutations. -/
theorem sec4_exp3_peter_weyl_branching :
    ((1 : ℚ) ^ 2 / (3 * 3) = 1 / 9) ∧
    (1 - (1 : ℚ) ^ 2 / (3 * 3) = 8 / 9) ∧
    (Nat.factorial 4) ^ 2 = 576 := by
  norm_num [Nat.factorial]

/-! ### Section 5.2: Exact `2I` Plancherel Eigenvalue Spectral Gap on Class `12_a` -/

/-- Normalized characters `Re χ(12_a) / d_χ` of the 8 non-trivial irreps of `2I` on the
minimal-angle conjugacy class `12_a` (`θ/2 = π/5`):
`2_L, 3_{+1}, 4_s, 5, 6, 4_v, 3_{-1}, 2'`. -/
noncomputable def normalizedChar2I_12a : Fin 8 → ℝ
  | 0 => phi / 2          -- 2_L (faithful chiral spinor)
  | 1 => phi / 3          -- 3_{+1} (icosahedral vector)
  | 2 => 1 / 4            -- 4_s (spin-3/2)
  | 3 => 0                -- 5 (spin-2)
  | 4 => -1 / 6           -- 6 (spin-5/2)
  | 5 => -1 / 4           -- 4_v (A_5 4-dim)
  | 6 => -phi⁻¹ / 3       -- 3_{-1} (Galois-conjugate vector)
  | 7 => -phi⁻¹ / 2       -- 2' (Galois-conjugate spinor)

/-- Plancherel eigenvalue `λ_χ(ε) = (1 - ε) + ε · Re χ(12_a) / d_χ` from Paper II Eq. (8). -/
noncomputable def plancherelEig (ε : ℝ) (r : Fin 8) : ℝ :=
  (1 - ε) + ε * normalizedChar2I_12a r

/-- **Paper II, Section 5.2 (Plancherel Spectral Ordering on `ℝ[2I]`):**
For every `ε ∈ (0, 1)`, the faithful spinor eigenvalue `λ_{2_L}` strictly dominates the
next-largest non-trivial eigenvalue `λ_{3_{+1}} = 1 - ((3 - φ)/3) ε`, which strictly
dominates all remaining 6 non-trivial irreps of `2I`, with positive spectral gap
`ΔE_min = 1 - φ/2 > 0`. -/
theorem sec5_plancherel_2I_spectral_gap (ε : ℝ) (hε0 : 0 < ε) (hε1 : ε < 1) :
    0 < 1 - phi / 2 ∧
    plancherelEig ε 0 = 1 - (1 - phi / 2) * ε ∧
    plancherelEig ε 1 = 1 - ((3 - phi) / 3) * ε ∧
    plancherelEig ε 1 < plancherelEig ε 0 ∧
    (∀ r : Fin 8, r ≠ 0 → r ≠ 1 → plancherelEig ε r < plancherelEig ε 1) := by
  have hp1 : 1 < phi := phi_gt_one
  have hp2 : phi < 2 := by
    unfold phi
    have hsqrt9 : Real.sqrt 9 = 3 := by
      rw [show (9 : ℝ) = 3 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    have h5 : Real.sqrt 5 < 3 := by
      rw [← hsqrt9]
      exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
    linarith
  have hpi_pos : 0 < phi⁻¹ := inv_pos.mpr phi_pos
  refine ⟨by linarith, ?_, ?_, ?_, ?_⟩
  · simp [plancherelEig, normalizedChar2I_12a]; ring
  · simp [plancherelEig, normalizedChar2I_12a]; ring
  · simp only [plancherelEig, normalizedChar2I_12a]
    nlinarith
  · intro r hr0 hr1
    fin_cases r
    · exact absurd rfl hr0
    · exact absurd rfl hr1
    · simp only [plancherelEig, normalizedChar2I_12a]; nlinarith
    · simp only [plancherelEig, normalizedChar2I_12a]; nlinarith
    · simp only [plancherelEig, normalizedChar2I_12a]; nlinarith
    · simp only [plancherelEig, normalizedChar2I_12a]; nlinarith
    · simp only [plancherelEig, normalizedChar2I_12a]; nlinarith
    · simp only [plancherelEig, normalizedChar2I_12a]; nlinarith

/-! ### Section 6: `Δ(27)_f` Flavon Multiplicity and Pendleton–Ross Algebra -/

/-- Primitive cube root of unity `ω = (-1 + i √3) / 2` indexed by `ZMod 3`. -/
noncomputable def omega3Pow (k : ZMod 3) : ℂ :=
  match k.val with
  | 0 => 1
  | 1 => (-1 + Complex.I * Real.sqrt 3) / 2
  | _ => (-1 - Complex.I * Real.sqrt 3) / 2

private lemma omega3Pow_mul_star (k : ZMod 3) : omega3Pow k * star (omega3Pow k) = 1 := by
  have h3 : (Real.sqrt 3 : ℂ) ^ 2 = 3 := by
    rw [← Complex.ofReal_pow, Real.sq_sqrt (by norm_num)]
    norm_num
  have hI : Complex.I ^ 2 = -1 := Complex.I_sq
  fin_cases k
  · change (1 : ℂ) * star (1 : ℂ) = 1
    simp
  · change ((-1 + Complex.I * Real.sqrt 3) / 2) *
      star ((-1 + Complex.I * Real.sqrt 3) / 2) = 1
    simp only [Complex.star_def, map_div₀, map_add, map_neg, map_one, map_mul, map_ofNat,
      Complex.conj_I, Complex.conj_ofReal]
    linear_combination -(1 / 4 : ℂ) * (Real.sqrt 3 : ℂ) ^ 2 * hI + (1 / 4 : ℂ) * h3
  · change ((-1 - Complex.I * Real.sqrt 3) / 2) *
      star ((-1 - Complex.I * Real.sqrt 3) / 2) = 1
    simp only [Complex.star_def, map_div₀, map_sub, map_neg, map_one, map_mul, map_ofNat,
      Complex.conj_I, Complex.conj_ofReal]
    linear_combination -(1 / 4 : ℂ) * (Real.sqrt 3 : ℂ) ^ 2 * hI + (1 / 4 : ℂ) * h3

/-- The 9 one-dimensional abelian characters `χ_{p,q} : Δ(27)_f → ℂ` indexed by `(p, q) ∈ ℤ₃²`. -/
noncomputable def delta27AbelianChar (p q : ZMod 3) (g : Delta27) : ℂ :=
  omega3Pow (p * g.x + q * g.y)

/-- The faithful 3D character `χ_{Δ[9]} : Δ(27)_f → ℂ` (supported on the center `Z(Δ(27))`
with values `3 ω^z` and vanishing outside the center). -/
noncomputable def delta27Irrep3Char (g : Delta27) : ℂ :=
  if g.x = 0 ∧ g.y = 0 then (3 : ℂ) * omega3Pow g.z else 0

/-- **Paper II, Section 6 (Flavon-Higgs Channel Multiplicity):**
Directly on the constructed group `Delta27` of order 27, every one of the `9 = |Δ(27)_fᵃᵇ|`
one-dimensional characters `χ_{p,q}` obeys the exact character inner-product identity
`⟨Δ[9] ⊗ χ_{p,q}, Δ[9]⟩_{Δ(27)_f} = (1/27) ∑_{g ∈ Δ(27)} |χ_{Δ[9]}(g)|² χ_{p,q}(g) = 1`. -/
theorem sec6_delta27_flavon_multiplicity (p q : ZMod 3) :
    (1 / 27 : ℂ) * ∑ g : Delta27,
      (delta27Irrep3Char g * delta27AbelianChar p q g) * star (delta27Irrep3Char g) = 1 := by
  have hterm : ∀ g : Delta27,
      (delta27Irrep3Char g * delta27AbelianChar p q g) * star (delta27Irrep3Char g) =
        if g.x = 0 ∧ g.y = 0 then (9 : ℂ) else 0 := by
    intro ⟨a, b, c⟩
    simp only [delta27Irrep3Char, delta27AbelianChar]
    split_ifs with h
    · rcases h with ⟨rfl, rfl⟩
      have h0 : omega3Pow 0 = 1 := rfl
      simp only [mul_zero, add_zero, h0, mul_one, star_mul]
      have h3s : star (3 : ℂ) = 3 := by simp
      rw [h3s]
      have hmul := omega3Pow_mul_star c
      calc (3 : ℂ) * omega3Pow c * (star (omega3Pow c) * 3)
          = 9 * (omega3Pow c * star (omega3Pow c)) := by ring
        _ = 9 := by rw [hmul, mul_one]
    · simp
  simp_rw [hterm]
  have hsum : (∑ g : Delta27, if g.x = 0 ∧ g.y = 0 then (9 : ℂ) else 0) = 27 := by
    let e : Delta27 ≃ ZMod 3 × ZMod 3 × ZMod 3 :=
      { toFun := fun g => (g.x, g.y, g.z)
        invFun := fun t => ⟨t.1, t.2.1, t.2.2⟩
        left_inv := fun ⟨_, _, _⟩ => rfl
        right_inv := fun ⟨_, _, _⟩ => rfl }
    have heq := Fintype.sum_equiv e
      (fun g : Delta27 => if g.x = 0 ∧ g.y = 0 then (9 : ℂ) else 0)
      (fun t : ZMod 3 × ZMod 3 × ZMod 3 => if t.1 = 0 ∧ t.2.1 = 0 then (9 : ℂ) else 0)
      (fun _ => rfl)
    rw [heq]
    have hnat : (∑ t : ZMod 3 × ZMod 3 × ZMod 3,
        if t.1 = 0 ∧ t.2.1 = 0 then (9 : ℕ) else 0) = 27 := by decide
    have hcast := congrArg (fun n : ℕ => (n : ℂ)) hnat
    simpa [Nat.cast_sum, apply_ite] using hcast
  rw [hsum]
  norm_num

/-- **Paper II, Section 6 (Pendleton–Ross Attractor and Light-Generation Cancellation):**
1. The 1-loop top Yukawa QCD–Yukawa balance `-8 g_3² + (9/2) N_ch y_t² = 0` fixes the
   `N_ch`-independent Pendleton–Ross attractor `N_ch y_t² = (16/9) g_3²`.
2. In the light-generation `1`-loop RGE difference `d ln(y_d/y_e) / d ln μ`, the heavy
   `H_d` wavefunction trace `N_ch (3 y_b² + y_τ²)` cancels identically between `d_R` and `e_R`. -/
theorem sec6_pendleton_ross_and_light_cancellation (g3 g2 g1 yb ytau yt Nch : ℝ) :
    (-8 * g3 ^ 2 + (9 / 2 : ℝ) * Nch * yt ^ 2 = 0 ↔ Nch * yt ^ 2 = (16 / 9 : ℝ) * g3 ^ 2) ∧
    ((-(8 * g3 ^ 2 + (9 / 4) * g2 ^ 2 + (1 / 4) * g1 ^ 2) + Nch * (3 * yb ^ 2 + ytau ^ 2)) -
     (-((9 / 4) * g2 ^ 2 + (9 / 4) * g1 ^ 2) + Nch * (3 * yb ^ 2 + ytau ^ 2)) =
      -8 * g3 ^ 2 + 2 * g1 ^ 2) := by
  constructor
  · constructor <;> intro h <;> linarith
  · ring

end DiscretePhysics.Paper2
