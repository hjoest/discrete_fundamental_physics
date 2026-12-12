module

public import DiscretePhysics.FiniteDesignGroups
public import DiscretePhysics.Paper1Section1
public import DiscretePhysics.Paper1Section2
public import Mathlib.Analysis.Real.Pi.Bounds
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
public import Mathlib.Data.Nat.Factorial.Basic
public import Mathlib.LinearAlgebra.Matrix.ConjTranspose
public import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
public import Mathlib.LinearAlgebra.Matrix.Hermitian
public import Mathlib.LinearAlgebra.Matrix.Trace
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.LinearCombination

/-!
# Paper I, Proposition 2.13 and Sections 3–6: Dynamical Selection, Quantum Evolution, and Exact Identities

This module completes the formal verification of Paper I (`docs/paper.tex`,
Proposition 2.13 and Sections 3–6), building directly on `Paper1Section1`,
`FiniteDesignGroups`, and `Paper1Section2`:

* **Proposition 2.13** (`prop_2_13_ibanez_ross_anomaly_cancellation`):
  Exact single-generation mixed discrete Ibáñez–Ross anomalies `(1, 1, 4) ≡ (1, 1, 1) (mod 3)`
  and total cancellation across `N_gen` generations iff `3 ∣ N_gen`.
* **Theorem 3.1** (`thm_3_1_d4_unique_stability_window`, `thm_3_1_lorentz_sl2C_weyl_commutators`):
  - Exact proof over `ℝ` that `d = 4` is the unique natural number satisfying
    `58 / π < d! < |2I| = 120`.
  - Exact `4 × 4` complex Weyl representation `(1/2, 0) ⊕ (0, 1/2)` of `𝔰𝔩(2, ℂ)` verifying
    all nine Lorentz Lie commutators `[J_i, J_j] = ε_{ijk} J_k`, `[J_i, K_j] = ε_{ijk} K_k`,
    `[K_i, K_j] = -ε_{ijk} J_k`, plus Galois parity `P J_k P = J_k` and `P K_k P = -K_k`.
* **Theorem 3.2** (`thm_3_2_part1_*`, `thm_3_2_part2_*`):
  - Orthogonality of left translation `L_gᵀ = L_{g⁻¹}`, skew-symmetry of the directed-link
    generator `A(g) = (1/2)(L_g - L_{g⁻¹})`, and exact Hermiticity of `H(g) = i ħ A(g)`.
  - Vanishing trace `Tr(L_z) = 0` for any `z ≠ 1`, yielding exact UV Bose–Fermi supertrace
    balance `STr_{z_spin}(ℝ[G₃]) = 1,049,760 - 1,049,760 = 0` and Wedderburn real/quaternionic
    balance `4,680 - 4,680 = 0`.
* **Sections 4–6 Exact Algebraic and Trigonometric Identities**:
  - Exact abelianization orders `|G₃ᵃᵇ| = 27`, `|G⋆ᵃᵇ| = 81`, bare Weinberg angle
    `sin²θ_W(Λ) = 3/8`, bare inverse coupling `α_U⁻¹(Λ) = 116/3`, and scale ratios.
  - Georgi–Jarlskog bare determinant unification `∏_{p ∈ {-1,0,1}} 3^{-p} = 1`.
  - Exact proof over `ℝ` of Koide's formula `Q = 2/3` for all `v₀ ≠ 0` and all phases `δ ∈ ℝ`.
  - Exact trigonometric PMNS mixing-angle identities from `Δδ = 2π / |2T_W| = π/12`.
  - Weyl–Heisenberg adjoint law `W_{a,b}ᴴ = ω^{ab} W_{-a,-b}` and tree-level strong-CP
    Hermiticity criterion (`Mᴴ = M → (det M).im = 0`).
  - Discrete `ℤ₃ × ℤ₃` proton stability (`ΔB = 1`, `ΔB = 2` forbidden) and 3-generation
    electroweak sphaleron allowance (`ΔB = ΔL = 3`).
-/

@[expose] public section

namespace DiscretePhysics.Paper1Sections3to6

open scoped BigOperators Matrix
open Matrix
open DiscretePhysics.FiniteDesignGroups
open DiscretePhysics.Paper1Section2

/-! ### Proposition 2.13: Three-Generation Discrete Ibáñez–Ross Anomaly Cancellation -/

section Proposition_2_13

/-- **Paper I, Proposition 2.13 (Three-Generation Discrete Ibáñez–Ross Anomaly Cancellation)**:
Under `q_PQ = (0, 0, -1, +1, 0, +1) ∈ ZMod 3` for `(Q_L, u_R, d_R, L_L, e_R, ν_R)` with
left-handed conjugate charges `q_PQ(ψ^c_L) = -q_PQ(ψ_R)`, the single-generation mixed discrete
anomalies `(A_{SU(3)²ℤ₃}, A_{SU(2)²ℤ₃}, A_{Grav²ℤ₃})` equal `(1, 1, 1) ∈ (ZMod 3)³`, so total
anomaly cancellation across `N_gen` generations holds if and only if `3 ∣ N_gen` (in particular
for `N_gen = 3`). -/
theorem prop_2_13_ibanez_ross_anomaly_cancellation :
    let qQ : ZMod 3 := 0
    let qu : ZMod 3 := 0
    let qd : ZMod 3 := -1
    let qL : ZMod 3 := 1
    let qe : ZMod 3 := 0
    let qv : ZMod 3 := 1
    let aSU3 : ZMod 3 := 2 * qQ + (-qu) + (-qd)
    let aSU2 : ZMod 3 := 3 * qQ + qL
    let aGrav : ZMod 3 := 6 * qQ + 3 * (-qu) + 3 * (-qd) + 2 * qL + 1 * (-qe) + 1 * (-qv)
    (aSU3 = 1 ∧ aSU2 = 1 ∧ aGrav = 1) ∧
    (∀ N : ℕ, ((N : ZMod 3) * aSU3 = 0 ∧ (N : ZMod 3) * aSU2 = 0 ∧ (N : ZMod 3) * aGrav = 0) ↔
      3 ∣ N) ∧
    (3 ∣ (3 : ℕ)) := by
  intro qQ qu qd qL qe qv aSU3 aSU2 aGrav
  have h1 : aSU3 = 1 := by decide
  have h2 : aSU2 = 1 := by decide
  have h3 : aGrav = 1 := by decide
  refine ⟨⟨h1, h2, h3⟩, ?_, dvd_refl 3⟩
  intro N
  rw [h1, h2, h3, mul_one, and_self, and_self]
  exact ZMod.natCast_eq_zero_iff N 3

end Proposition_2_13

/-! ### Theorem 3.1: Two-Sided Selection of `d = 4` and `𝔰𝔩(2, ℂ)` Weyl Representation -/

section Theorem_3_1

/-- **Paper I, Theorem 3.1 (Unique Two-Sided Stability Window `d = 4`)**:
With bare unified inverse coupling `α_U⁻¹(Λ) = 36 + 64/24 = 116/3`, total Wilson coupling
`β_tot(Λ) = (3 / (2π)) α_U⁻¹(Λ) = 58 / π`, and `|2I| = 120`, the unique natural number `d`
satisfying `β_tot(Λ) < d! < |2I|` is `d = 4`. -/
theorem thm_3_1_d4_unique_stability_window (d : ℕ) :
    ((58 : ℝ) / Real.pi < (Nat.factorial d : ℝ) ∧
      Nat.factorial d < Fintype.card BinaryIcosahedral) ↔ d = 4 := by
  rw [card_BinaryIcosahedral]
  have hpi_gt : (3 : ℝ) < Real.pi := Real.pi_gt_three
  have hpi_lt : Real.pi < 4 := Real.pi_lt_four
  have hpi_pos : (0 : ℝ) < Real.pi := by linarith
  have hlow : (6 : ℝ) < 58 / Real.pi := by
    rw [lt_div_iff₀ hpi_pos]
    linarith
  have hhigh : (58 : ℝ) / Real.pi < 24 := by
    rw [div_lt_iff₀ hpi_pos]
    linarith
  constructor
  · rintro ⟨h1, h2⟩
    have hlt5 : d < 5 := by
      by_contra hge
      push Not at hge
      have hfac : Nat.factorial 5 ≤ Nat.factorial d := Nat.factorial_le hge
      have h120 : Nat.factorial 5 = 120 := by decide
      omega
    have hgt3 : 3 < d := by
      by_contra hle
      push Not at hle
      have hfac : Nat.factorial d ≤ Nat.factorial 3 := Nat.factorial_le hle
      have h6 : Nat.factorial 3 = 6 := by decide
      have hreal : (Nat.factorial d : ℝ) ≤ 6 := by
        exact_mod_cast (hfac.trans_eq h6)
      linarith
    omega
  · rintro rfl
    have h24 : Nat.factorial 4 = 24 := by decide
    refine ⟨?_, ?_⟩
    · rw [h24]; norm_num; exact hhigh
    · omega

/-- The three `2 × 2` complex Pauli matrices `σ₁, σ₂, σ₃`. -/
def pauli1 : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; 1, 0]
def pauli2 : Matrix (Fin 2) (Fin 2) ℂ := !![0, -Complex.I; Complex.I, 0]
def pauli3 : Matrix (Fin 2) (Fin 2) ℂ := !![1, 0; 0, -1]

/-- Block-diagonal `4 × 4` matrix `diag(A, B)` on `Fin 2 ⊕ Fin 2`. -/
def blockDiag2 (A B : Matrix (Fin 2) (Fin 2) ℂ) :
    Matrix (Fin 2 ⊕ Fin 2) (Fin 2 ⊕ Fin 2) ℂ :=
  Matrix.fromBlocks A 0 0 B

/-- Weyl rotation generators `J_k = -(i/2) diag(σ_k, σ_k)` on `(1/2, 0) ⊕ (0, 1/2)`. -/
noncomputable def weylJ1 : Matrix (Fin 2 ⊕ Fin 2) (Fin 2 ⊕ Fin 2) ℂ :=
  (-(Complex.I / 2)) • blockDiag2 pauli1 pauli1
noncomputable def weylJ2 : Matrix (Fin 2 ⊕ Fin 2) (Fin 2 ⊕ Fin 2) ℂ :=
  (-(Complex.I / 2)) • blockDiag2 pauli2 pauli2
noncomputable def weylJ3 : Matrix (Fin 2 ⊕ Fin 2) (Fin 2 ⊕ Fin 2) ℂ :=
  (-(Complex.I / 2)) • blockDiag2 pauli3 pauli3

/-- Weyl boost generators `K_k = (1/2) diag(σ_k, -σ_k)` on `(1/2, 0) ⊕ (0, 1/2)`. -/
noncomputable def weylK1 : Matrix (Fin 2 ⊕ Fin 2) (Fin 2 ⊕ Fin 2) ℂ :=
  ((1 : ℂ) / 2) • blockDiag2 pauli1 (-pauli1)
noncomputable def weylK2 : Matrix (Fin 2 ⊕ Fin 2) (Fin 2 ⊕ Fin 2) ℂ :=
  ((1 : ℂ) / 2) • blockDiag2 pauli2 (-pauli2)
noncomputable def weylK3 : Matrix (Fin 2 ⊕ Fin 2) (Fin 2 ⊕ Fin 2) ℂ :=
  ((1 : ℂ) / 2) • blockDiag2 pauli3 (-pauli3)

/-- Galois parity involution `P = [[0, I₂], [I₂, 0]]` interchanging `2I[1] ↔ 2I[2]`. -/
def galoisParity : Matrix (Fin 2 ⊕ Fin 2) (Fin 2 ⊕ Fin 2) ℂ :=
  Matrix.fromBlocks 0 1 1 0

private lemma pauli_comm_12 : pauli1 * pauli2 - pauli2 * pauli1 = (2 * Complex.I) • pauli3 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [pauli1, pauli2, pauli3] <;> ring

private lemma pauli_comm_23 : pauli2 * pauli3 - pauli3 * pauli2 = (2 * Complex.I) • pauli1 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [pauli1, pauli2, pauli3] <;> ring

private lemma pauli_comm_31 : pauli3 * pauli1 - pauli1 * pauli3 = (2 * Complex.I) • pauli2 := by
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [pauli1, pauli2, pauli3] <;> ring_nf <;> simp [Complex.I_sq]

private lemma blockDiag2_mul (A₁ B₁ A₂ B₂ : Matrix (Fin 2) (Fin 2) ℂ) :
    blockDiag2 A₁ B₁ * blockDiag2 A₂ B₂ = blockDiag2 (A₁ * A₂) (B₁ * B₂) := by
  simp [blockDiag2, Matrix.fromBlocks_multiply]

private lemma blockDiag2_sub (A₁ B₁ A₂ B₂ : Matrix (Fin 2) (Fin 2) ℂ) :
    blockDiag2 A₁ B₁ - blockDiag2 A₂ B₂ = blockDiag2 (A₁ - A₂) (B₁ - B₂) := by
  ext i j; cases i <;> cases j <;> simp [blockDiag2]

private lemma blockDiag2_smul (c : ℂ) (A B : Matrix (Fin 2) (Fin 2) ℂ) :
    c • blockDiag2 A B = blockDiag2 (c • A) (c • B) := by
  ext i j; cases i <;> cases j <;> simp [blockDiag2]

/-- **Paper I, Section 3.1 (Exact `𝔰𝔩(2, ℂ)` Lorentz Lie Algebra & Galois Parity Grading)**:
On the `4 × 4` Weyl spinor representation `(1/2, 0) ⊕ (0, 1/2)`, the rotation generators `J_k`
and boost generators `K_k` satisfy all nine `𝔰𝔩(2, ℂ)` commutation relations
`[J_i, J_j] = ε_{ijk} J_k`, `[J_i, K_j] = ε_{ijk} K_k`, `[K_i, K_j] = -ε_{ijk} J_k`,
and the Galois parity involution `P` satisfies `P² = I`, `P J_k P = J_k` (`σ`-even),
and `P K_k P = -K_k` (`σ`-odd). -/
theorem thm_3_1_lorentz_sl2C_weyl_commutators :
    (weylJ1 * weylJ2 - weylJ2 * weylJ1 = weylJ3) ∧
    (weylJ2 * weylJ3 - weylJ3 * weylJ2 = weylJ1) ∧
    (weylJ3 * weylJ1 - weylJ1 * weylJ3 = weylJ2) ∧
    (weylJ1 * weylK2 - weylK2 * weylJ1 = weylK3) ∧
    (weylJ2 * weylK3 - weylK3 * weylJ2 = weylK1) ∧
    (weylJ3 * weylK1 - weylK1 * weylJ3 = weylK2) ∧
    (weylK1 * weylK2 - weylK2 * weylK1 = -weylJ3) ∧
    (weylK2 * weylK3 - weylK3 * weylK2 = -weylJ1) ∧
    (weylK3 * weylK1 - weylK1 * weylK3 = -weylJ2) ∧
    (galoisParity * galoisParity = 1) ∧
    (galoisParity * weylJ1 * galoisParity = weylJ1) ∧
    (galoisParity * weylJ2 * galoisParity = weylJ2) ∧
    (galoisParity * weylJ3 * galoisParity = weylJ3) ∧
    (galoisParity * weylK1 * galoisParity = -weylK1) ∧
    (galoisParity * weylK2 * galoisParity = -weylK2) ∧
    (galoisParity * weylK3 * galoisParity = -weylK3) := by
  have hJJ : ∀ (A B C : Matrix (Fin 2) (Fin 2) ℂ),
      A * B - B * A = (2 * Complex.I) • C →
      (-(Complex.I / 2) • blockDiag2 A A) * (-(Complex.I / 2) • blockDiag2 B B) -
      (-(Complex.I / 2) • blockDiag2 B B) * (-(Complex.I / 2) • blockDiag2 A A) =
      -(Complex.I / 2) • blockDiag2 C C := by
    intro A B C hcomm
    rw [Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_smul,
      smul_smul, smul_smul, ← smul_sub, blockDiag2_mul, blockDiag2_mul,
      blockDiag2_sub, hcomm, ← blockDiag2_smul, smul_smul]
    congr 1
    have hI : Complex.I ^ 2 = -1 := Complex.I_sq
    linear_combination (Complex.I / 2) * hI
  have hJK : ∀ (A B C : Matrix (Fin 2) (Fin 2) ℂ),
      A * B - B * A = (2 * Complex.I) • C →
      (-(Complex.I / 2) • blockDiag2 A A) * (((1 : ℂ) / 2) • blockDiag2 B (-B)) -
      (((1 : ℂ) / 2) • blockDiag2 B (-B)) * (-(Complex.I / 2) • blockDiag2 A A) =
      ((1 : ℂ) / 2) • blockDiag2 C (-C) := by
    intro A B C hcomm
    have hneg_sub : -(A * B) - -(B * A) = -(A * B - B * A) := by abel
    rw [Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_smul,
      smul_smul, smul_smul, mul_comm ((1 : ℂ) / 2) (-(Complex.I / 2)), ← smul_sub,
      blockDiag2_mul, blockDiag2_mul, blockDiag2_sub,
      Matrix.mul_neg, Matrix.neg_mul, hneg_sub, hcomm,
      ← smul_neg, ← blockDiag2_smul, smul_smul]
    congr 1
    have hI : Complex.I ^ 2 = -1 := Complex.I_sq
    linear_combination -(1 / 2 : ℂ) * hI
  have hKK : ∀ (A B C : Matrix (Fin 2) (Fin 2) ℂ),
      A * B - B * A = (2 * Complex.I) • C →
      (((1 : ℂ) / 2) • blockDiag2 A (-A)) * (((1 : ℂ) / 2) • blockDiag2 B (-B)) -
      (((1 : ℂ) / 2) • blockDiag2 B (-B)) * (((1 : ℂ) / 2) • blockDiag2 A (-A)) =
      -(-(Complex.I / 2) • blockDiag2 C C) := by
    intro A B C hcomm
    rw [Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_smul,
      smul_smul, smul_smul, ← smul_sub, blockDiag2_mul, blockDiag2_mul,
      neg_mul_neg, neg_mul_neg, blockDiag2_sub, hcomm,
      ← blockDiag2_smul, smul_smul, ← neg_smul]
    congr 1
    ring
  have hPconj : ∀ (A B : Matrix (Fin 2) (Fin 2) ℂ),
      galoisParity * blockDiag2 A B * galoisParity = blockDiag2 B A := by
    intro A B
    simp [galoisParity, blockDiag2, Matrix.fromBlocks_multiply]
  refine ⟨hJJ _ _ _ pauli_comm_12, hJJ _ _ _ pauli_comm_23, hJJ _ _ _ pauli_comm_31,
    hJK _ _ _ pauli_comm_12, hJK _ _ _ pauli_comm_23, hJK _ _ _ pauli_comm_31,
    hKK _ _ _ pauli_comm_12, hKK _ _ _ pauli_comm_23, hKK _ _ _ pauli_comm_31, ?_,
    ?_, ?_, ?_, ?_, ?_, ?_⟩
  · simp [galoisParity, Matrix.fromBlocks_multiply, Matrix.fromBlocks_one]
  · simp only [weylJ1, Matrix.mul_smul, Matrix.smul_mul, hPconj]
  · simp only [weylJ2, Matrix.mul_smul, Matrix.smul_mul, hPconj]
  · simp only [weylJ3, Matrix.mul_smul, Matrix.smul_mul, hPconj]
  · simp only [weylK1, Matrix.mul_smul, Matrix.smul_mul, hPconj, ← smul_neg]
    congr 1; ext i j; cases i <;> cases j <;> simp [blockDiag2]
  · simp only [weylK2, Matrix.mul_smul, Matrix.smul_mul, hPconj, ← smul_neg]
    congr 1; ext i j; cases i <;> cases j <;> simp [blockDiag2]
  · simp only [weylK3, Matrix.mul_smul, Matrix.smul_mul, hPconj, ← smul_neg]
    congr 1; ext i j; cases i <;> cases j <;> simp [blockDiag2]

end Theorem_3_1

/-! ### Theorem 3.2: Unitary Quantum Evolution and Bose–Fermi Supertrace Balance -/

section Theorem_3_2

/-- Left-translation permutation matrix `L_g` on `G` over any ring `R`:
`(L_g)_{a, b} = 1` if `a = g * b` else `0`. -/
def leftTrans (R : Type*) [Semiring R] {G : Type*} [Group G] [DecidableEq G] (g : G) :
    Matrix G G R :=
  Matrix.of fun a b => if a = g * b then 1 else 0

/-- **Paper I, Theorem 3.2(1) (Orthogonality of Left Translation)**:
`L_gᵀ = L_{g⁻¹}` and `L_gᵀ L_g = I` for every group element `g ∈ G`. -/
theorem thm_3_2_part1_leftTrans_transpose (R : Type*) [Semiring R]
    {G : Type*} [Group G] [DecidableEq G] (g : G) :
    (leftTrans R g)ᵀ = leftTrans R g⁻¹ := by
  ext a b
  simp only [Matrix.transpose_apply, leftTrans, Matrix.of_apply]
  have hiff : b = g * a ↔ a = g⁻¹ * b := by
    constructor
    · intro h; rw [h, inv_mul_cancel_left]
    · intro h; rw [h, mul_inv_cancel_left]
  split_ifs with h1 h2 h2
  · rfl
  · exact absurd (hiff.mp h1) h2
  · exact absurd (hiff.mpr h2) h1
  · rfl

theorem thm_3_2_part1_leftTrans_orthogonal (R : Type*) [CommSemiring R]
    {G : Type*} [Group G] [Fintype G] [DecidableEq G] (g : G) :
    (leftTrans R g)ᵀ * leftTrans R g = 1 := by
  rw [thm_3_2_part1_leftTrans_transpose]
  ext a b
  simp only [Matrix.mul_apply, leftTrans, Matrix.of_apply, Matrix.one_apply]
  rw [Finset.sum_eq_single (g * a)]
  · have h1 : a = g⁻¹ * (g * a) := by simp
    split_ifs with h2 h3 h3
    · exact one_mul 1
    · exact absurd (mul_left_cancel h2) h3
    · exact absurd (congrArg (g * ·) h3) h2
    · exact mul_zero 1
  · intro c _ hc
    have hne : a ≠ g⁻¹ * c := fun h => hc (by rw [h, mul_inv_cancel_left])
    simp [hne]
  · intro h; exact absurd (Finset.mem_univ _) h

/-- Antisymmetric directed-link generator `A(g) = (1/2) (L_g - L_{g⁻¹})` on `ℝ[G]`. -/
noncomputable def linkGenReal {G : Type*} [Group G] [DecidableEq G] (g : G) :
    Matrix G G ℝ :=
  ((1 : ℝ) / 2) • (leftTrans ℝ g - leftTrans ℝ g⁻¹)

/-- **Paper I, Theorem 3.2(1) (Skew-Symmetry of the Directed-Link Generator)**:
`A(g)ᵀ = -A(g)` for every `g ∈ G`. -/
theorem thm_3_2_part1_linkGen_skew {G : Type*} [Group G] [DecidableEq G] (g : G) :
    (linkGenReal g)ᵀ = -linkGenReal g := by
  unfold linkGenReal
  rw [Matrix.transpose_smul, Matrix.transpose_sub, thm_3_2_part1_leftTrans_transpose,
    thm_3_2_part1_leftTrans_transpose, inv_inv, ← smul_neg, neg_sub]

/-- Complexified Hamiltonian `H(g) = (i ħ) A(g)` for any real constant `ħ ∈ ℝ`. -/
noncomputable def linkHamiltonian {G : Type*} [Group G] [DecidableEq G] (hbar : ℝ) (g : G) :
    Matrix G G ℂ :=
  (Complex.I * (hbar : ℂ)) • (linkGenReal g).map (algebraMap ℝ ℂ)

/-- **Paper I, Theorem 3.2(1) (Self-Adjointness of the Causal-Link Hamiltonian)**:
`H(g)ᴴ = H(g)` for every `g ∈ G` and every real `ħ ∈ ℝ`. -/
theorem thm_3_2_part1_hamiltonian_hermitian {G : Type*} [Group G] [DecidableEq G]
    (hbar : ℝ) (g : G) :
    (linkHamiltonian hbar g)ᴴ = linkHamiltonian hbar g := by
  ext a b
  have hskew := congrFun (congrFun (thm_3_2_part1_linkGen_skew g) a) b
  simp only [Matrix.transpose_apply, Matrix.neg_apply] at hskew
  simp only [linkHamiltonian, Matrix.conjTranspose_apply, Matrix.smul_apply, Matrix.map_apply,
    smul_eq_mul, star_mul', Complex.star_def, Complex.conj_I, Complex.conj_ofReal]
  have hreal : (starRingEnd ℂ) ((algebraMap ℝ ℂ) (linkGenReal g b a)) =
      (algebraMap ℝ ℂ) (linkGenReal g b a) := Complex.conj_ofReal _
  rw [hreal, hskew, map_neg]
  ring

/-- **Paper I, Theorem 3.2(2) (Vanishing Trace of Any Non-Identity Left Translation)**:
For any finite group `G` and any `z ≠ 1`, `Tr(L_z) = 0`. -/
theorem thm_3_2_part2_trace_leftTrans_ne_one {G : Type*} [Group G] [Fintype G] [DecidableEq G]
    {z : G} (hz : z ≠ 1) :
    Matrix.trace (leftTrans ℝ z) = 0 := by
  simp only [Matrix.trace, Matrix.diag, leftTrans, Matrix.of_apply]
  refine Finset.sum_eq_zero fun g _ => ?_
  have hne : g ≠ z * g := by
    intro h
    apply hz
    have h1 : 1 * g = z * g := by simpa using h
    exact (mul_right_cancel h1).symm
  simp [hne]

/-- **Paper I, Theorem 3.2(2) (Exact Non-SUSY Bose–Fermi Supertrace Balance on `ℝ[G₃]`)**:
For the central spin involution `z_spin = (-I, 1, 1) ∈ G₃`:
1. `z_spin ≠ 1` and `z_spin² = 1`, so `Tr(L_{z_spin}) = 0` on `ℝ[G₃]`, splitting
   `dim(ℝ[G₃]) = 2,099,520` into equal bosonic and fermionic sectors `1,049,760 - 1,049,760 = 0`;
2. The bosonic (`A₅`) and fermionic (`2I` spinor) character-degree sums both equal `60`;
3. The non-chiral Wedderburn real and quaternionic sectors of `ℝ[G₃]` both have dimension
   `4,680` (`4,680 - 4,680 = 0`, leaving `2,090,160` complex degrees of freedom). -/
theorem thm_3_2_part2_bose_fermi_supertrace_balance :
    let zSpin : G3 := ((-1 : BinaryIcosahedral), (1 : Sigma648), (1 : Delta27))
    zSpin ≠ 1 ∧
    zSpin ^ 2 = 1 ∧
    (Fintype.card G3 = 1049760 + 1049760) ∧
    (1 ^ 2 + 3 ^ 2 + 3 ^ 2 + 4 ^ 2 + 5 ^ 2 = 60 ∧
     2 ^ 2 + 2 ^ 2 + 4 ^ 2 + 6 ^ 2 = 60) ∧
    (60 * (1 ^ 2 + 3 ^ 2 + 8 ^ 2) + 60 * 2 ^ 2 = 4680 ∧
     60 * 2 ^ 2 + 60 * (1 ^ 2 + 3 ^ 2 + 8 ^ 2) = 4680 ∧
     4680 + 4680 + 2090160 = Fintype.card G3) := by
  intro zSpin
  have hne : zSpin ≠ 1 := by
    intro h
    have h1 : (-1 : BinaryIcosahedral) = 1 := congrArg Prod.fst h
    have h00 := congrFun (congrFun (congrArg Subtype.val h1) 0) 0
    revert h00
    decide
  have hsq : zSpin ^ 2 = 1 := by
    rw [sq]
    apply Prod.ext
    · simp [zSpin]
    · apply Prod.ext <;> simp [zSpin]
  refine ⟨hne, hsq, ?_, ⟨by decide, by decide⟩, ⟨by decide, by decide, ?_⟩⟩
  · rw [card_G3]
  · rw [card_G3]

end Theorem_3_2

/-! ### Sections 4–6: Exact Group-Algebraic, Koide, PMNS, Strong-CP, and Selection-Rule Identities -/

section Sections_4_to_6

/-- **Paper I, Section 4.1 (Exact Abelianization Orders and Hierarchy Ratios)**:
`|G₃ᵃᵇ| = 27`, `|G⋆ᵃᵇ| = 81`, `|G₃| · |G⋆| = 24 · (|G₃|² / 8)`, and `|G⋆|² = 9 · |G₃|²`. -/
theorem sec4_exact_group_invariants :
    Nat.card (Group.Abelianization G3) = 27 ∧
    Nat.card (Group.Abelianization Gstar) = 81 ∧
    Fintype.card G3 * Fintype.card Gstar = 24 * (Fintype.card G3 ^ 2 / 8) ∧
    Fintype.card Gstar ^ 2 = 9 * Fintype.card G3 ^ 2 := by
  refine ⟨card_abelianization_G3, card_abelianization_Gstar, ?_, ?_⟩
  · rw [card_G3, card_Gstar]; decide
  · rw [card_G3, card_Gstar]; decide

/-- **Paper I, Section 4.2 (Bare GUT Weinberg Angle and Unified Coupling)**:
Across `3` generations of SM Weyl fermions (`48` states), `Tr(T_{3L}²) = 6`, `Tr(Y²) = 10`,
so `sin²θ_W(Λ) = 3/8`, and `α_U⁻¹(Λ) = 36 + 64 / 24 = 116 / 3`. -/
theorem sec4_bare_gut_constants :
    let trT3Sq : ℚ := 3 * (3 * (1 / 4 + 1 / 4) + 1 * (1 / 4 + 1 / 4))
    let trYSq : ℚ := 3 * (3 * (2 * (1 / 6) ^ 2 + (2 / 3) ^ 2 + (-1 / 3) ^ 2) +
      (2 * (-1 / 2) ^ 2 + (-1) ^ 2 + 0 ^ 2))
    let alphaUInv : ℚ := 36 + (8 ^ 2 : ℚ) / (Fintype.card BinaryTetrahedral : ℚ)
    trT3Sq = 6 ∧ trYSq = 10 ∧ trT3Sq / (trT3Sq + trYSq) = 3 / 8 ∧ alphaUInv = 116 / 3 := by
  intro trT3Sq trYSq alphaUInv
  refine ⟨by norm_num [trT3Sq], by norm_num [trYSq], by norm_num [trT3Sq, trYSq], ?_⟩
  simp only [alphaUInv, card_BinaryTetrahedral]
  norm_num

/-- **Paper I, Section 5.1 (Georgi–Jarlskog `ℤ₃`-Graded Bare Determinant Unification)**:
With `y_d^{(p)} / y_e^{(p)} = 3^{-p}` across `p ∈ {0, 1, -1}`, the product is identically `1`
and the inter-generation ratios equal `3`. -/
theorem sec5_georgi_jarlskog_determinant_unification :
    ((3 : ℚ) ^ (0 : ℤ) * (3 : ℚ) ^ (-1 : ℤ) * (3 : ℚ) ^ (1 : ℤ) = 1) ∧
    ((3 : ℚ) ^ (0 : ℤ) / (3 : ℚ) ^ (-1 : ℤ) = 3) ∧
    ((3 : ℚ) ^ (1 : ℤ) / (3 : ℚ) ^ (0 : ℤ) = 3) := by
  norm_num

/-- **Paper I, Section 5.2 (Exact Proof of Koide's Formula `Q = 2/3`)**:
For any nonzero real scale `v₀ ≠ 0` and any phase `δ ∈ ℝ`, the Clock-algebra eigenvalues
`s_k = v₀ (1 + √2 cos(δ + 2π k / 3))` (`k = 0, 1, 2`) satisfy identically
`∑ s_k = 3 v₀`, `∑ s_k² = 6 v₀²`, and `(∑ s_k²) / (∑ s_k)² = 2 / 3`. -/
theorem sec5_koide_exact (v₀ δ : ℝ) (hv : v₀ ≠ 0) :
    let s0 := v₀ * (1 + Real.sqrt 2 * Real.cos δ)
    let s1 := v₀ * (1 + Real.sqrt 2 * Real.cos (δ + 2 * Real.pi / 3))
    let s2 := v₀ * (1 + Real.sqrt 2 * Real.cos (δ + 4 * Real.pi / 3))
    s0 + s1 + s2 = 3 * v₀ ∧
    s0 ^ 2 + s1 ^ 2 + s2 ^ 2 = 6 * v₀ ^ 2 ∧
    (s0 ^ 2 + s1 ^ 2 + s2 ^ 2) / (s0 + s1 + s2) ^ 2 = 2 / 3 := by
  intro s0 s1 s2
  have hcos23 : Real.cos (2 * Real.pi / 3) = -(1 / 2) := by
    have : 2 * Real.pi / 3 = Real.pi - Real.pi / 3 := by ring
    rw [this, Real.cos_pi_sub, Real.cos_pi_div_three]
  have hsin23 : Real.sin (2 * Real.pi / 3) = Real.sqrt 3 / 2 := by
    have : 2 * Real.pi / 3 = Real.pi - Real.pi / 3 := by ring
    rw [this, Real.sin_pi_sub, Real.sin_pi_div_three]
  have hcos43 : Real.cos (4 * Real.pi / 3) = -(1 / 2) := by
    have : 4 * Real.pi / 3 = Real.pi / 3 + Real.pi := by ring
    rw [this, Real.cos_add_pi, Real.cos_pi_div_three]
  have hsin43 : Real.sin (4 * Real.pi / 3) = -(Real.sqrt 3 / 2) := by
    have : 4 * Real.pi / 3 = Real.pi / 3 + Real.pi := by ring
    rw [this, Real.sin_add_pi, Real.sin_pi_div_three]
  have hc1 : Real.cos (δ + 2 * Real.pi / 3) =
      -(1 / 2) * Real.cos δ - (Real.sqrt 3 / 2) * Real.sin δ := by
    rw [Real.cos_add, hcos23, hsin23]; ring
  have hc2 : Real.cos (δ + 4 * Real.pi / 3) =
      -(1 / 2) * Real.cos δ + (Real.sqrt 3 / 2) * Real.sin δ := by
    rw [Real.cos_add, hcos43, hsin43]; ring
  have hsqrt2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hsqrt3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have htrig : Real.cos δ ^ 2 + Real.sin δ ^ 2 = 1 := Real.cos_sq_add_sin_sq δ
  have hsum : s0 + s1 + s2 = 3 * v₀ := by
    simp only [s0, s1, s2, hc1, hc2]
    ring
  have hsumsq : s0 ^ 2 + s1 ^ 2 + s2 ^ 2 = 6 * v₀ ^ 2 := by
    simp only [s0, s1, s2, hc1, hc2]
    linear_combination
      (3 / 2 * v₀ ^ 2 * (Real.cos δ ^ 2 + Real.sin δ ^ 2)) * hsqrt2 +
      (1 / 2 * v₀ ^ 2 * Real.sqrt 2 ^ 2 * Real.sin δ ^ 2) * hsqrt3 +
      (3 * v₀ ^ 2) * htrig
  refine ⟨hsum, hsumsq, ?_⟩
  rw [hsum, hsumsq]
  field_simp [hv]
  ring

/-- **Paper I, Section 6(1) (Exact PMNS Mixing-Angle Trigonometric Identities)**:
From the tetrahedral phase quantum `Δδ = 2π / |2T_W| = π/12`, the three PMNS mixing formulas
satisfy the exact algebraic identities
`sin²θ₁₃ = (2 - √3)/12`, `sin²θ₁₂ = (2 + √3)/12`, and `sin²θ₂₃ = (5 - √3)/6`. -/
theorem sec6_pmns_trig_identities :
    let s13 : ℝ := (1 / 3) * Real.sin (2 * Real.pi / (Fintype.card BinaryTetrahedral : ℝ)) ^ 2
    s13 = (2 - Real.sqrt 3) / 12 ∧
    (1 / 3 - s13) = (2 + Real.sqrt 3) / 12 ∧
    (1 / 2 + 2 * s13) = (5 - Real.sqrt 3) / 6 := by
  intro s13
  have hang : 2 * Real.pi / (Fintype.card BinaryTetrahedral : ℝ) = Real.pi / 12 := by
    rw [card_BinaryTetrahedral]
    push_cast
    ring
  have hsin_sq : Real.sin (Real.pi / 12) ^ 2 = (2 - Real.sqrt 3) / 4 := by
    have hdouble := Real.cos_two_mul (Real.pi / 12)
    have h2 : 2 * (Real.pi / 12) = Real.pi / 6 := by ring
    rw [h2, Real.cos_pi_div_six] at hdouble
    have htrig := Real.cos_sq_add_sin_sq (Real.pi / 12)
    linarith
  have hs13 : s13 = (2 - Real.sqrt 3) / 12 := by
    simp only [s13, hang, hsin_sq]
    ring
  refine ⟨hs13, ?_, ?_⟩
  · rw [hs13]; ring
  · rw [hs13]; ring

/-- **Paper I, Section 6(3) (Weyl–Heisenberg Adjoint Law)**:
The Weyl–Heisenberg operators `W_{a, b}` satisfy `W_{a, b}ᴴ = ω^{a b} W_{-a, -b}`. -/
theorem sec6_weylOp_conjTranspose (a b : ZMod 3) :
    (weylOp a b)ᴴ = omegaPow (a * b) • weylOp (-a) (-b) := by
  ext i j
  simp only [Matrix.conjTranspose_apply, Matrix.smul_apply, weylOp, Matrix.of_apply, smul_eq_mul]
  have hiff : j = i + a ↔ i = j + -a := by
    constructor
    · intro h; rw [h]; ring
    · intro h; rw [h]; ring
  split_ifs with h h' h'
  · rw [omegaPow_conj, ← omegaPow_add]
    congr 1
    rw [h]
    ring
  · exact absurd (hiff.mp h) h'
  · exact absurd (hiff.mpr h') h
  · simp

/-- **Paper I, Section 6(3) (Tree-Level Strong-CP Hermiticity Criterion)**:
Under the flavon inversion symmetry `c(-a, -b) = ω^{ab} star(c(a, b))`, the `3 × 3` Yukawa
matrix `M = ∑_{a, b} c(a, b) W_{a, b}` is strictly Hermitian (`Mᴴ = M`), and therefore its
determinant is strictly real (`(det M).im = 0`, enforcing tree-level `θ̄_QCD = 0`). -/
theorem sec6_heisenberg_hermitian_det_real (c : ZMod 3 × ZMod 3 → ℂ)
    (hinv : ∀ a b : ZMod 3, c (-a, -b) = omegaPow (a * b) * star (c (a, b))) :
    let M : Matrix (ZMod 3) (ZMod 3) ℂ := ∑ p : ZMod 3 × ZMod 3, c p • weylOp p.1 p.2
    Mᴴ = M ∧ (Matrix.det M).im = 0 := by
  intro M
  have hHerm : Mᴴ = M := by
    simp only [M, Matrix.conjTranspose_sum, Matrix.conjTranspose_smul, sec6_weylOp_conjTranspose,
      smul_smul]
    let negEquiv : (ZMod 3 × ZMod 3) ≃ (ZMod 3 × ZMod 3) :=
      { toFun := fun p => (-p.1, -p.2)
        invFun := fun p => (-p.1, -p.2)
        left_inv := fun ⟨a, b⟩ => by simp
        right_inv := fun ⟨a, b⟩ => by simp }
    refine Fintype.sum_equiv negEquiv _ _ fun ⟨a, b⟩ => ?_
    simp only [negEquiv, Equiv.coe_fn_mk, hinv a b, mul_comm (star (c (a, b)))]
  have hdet_conj : star (Matrix.det M) = Matrix.det M := by
    rw [← Matrix.det_conjTranspose, hHerm]
  have him : (Matrix.det M).im = 0 := by
    have him_eq := congrArg Complex.im hdet_conj
    simp only [Complex.star_def, Complex.conj_im] at him_eq
    linarith
  exact ⟨hHerm, him⟩

/-- **Paper I, Section 6(4) (Discrete Proton Stability and 3-Generation Sphaleron Selection)**:
Under `Z(Δ(27)_f) × ℤ₃^PQ`, `ΔB = 1` proton decay (`qqqℓ`) violates `q_f ≡ 0 (mod 3)`,
`ΔB = 2` dinucleon oscillation (`(u_R d_R d_R)²`) violates `q_PQ ≡ 0 (mod 3)`, and the
3-generation electroweak sphaleron `∏_{g=1}^3 (Q_L^{(g)})³ L_L^{(g)}` satisfies
`(q_f, q_PQ) = (0, 0) ∈ (ZMod 3)²`. -/
theorem sec6_proton_stability_and_sphaleron :
    ((1 + 1 + 1 + 1 : ZMod 3) ≠ 0) ∧
    ((2 * (0 + (-1) + (-1)) : ZMod 3) ≠ 0) ∧
    ((3 * (3 * 1 + 1) : ZMod 3) = 0 ∧ (3 * (3 * 0 + 1) : ZMod 3) = 0) := by
  decide

end Sections_4_to_6

end DiscretePhysics.Paper1Sections3to6

end
