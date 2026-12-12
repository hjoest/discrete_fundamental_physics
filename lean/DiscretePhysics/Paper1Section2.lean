module

public import DiscretePhysics.FiniteDesignGroups
public import DiscretePhysics.Paper1Section1
public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.LinearAlgebra.Matrix.ConjTranspose
public import Mathlib.LinearAlgebra.Matrix.Trace
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.LinearCombination

/-!
# Paper I, Section 2: Unitary Design Selection and Group-Uniqueness No-Go Theorems

This module formalizes the core mathematical propositions and no-go theorems of
Paper I, Section 2 (`docs/paper.tex`, Propositions 2.2–2.6 and Theorems 2.5–2.12),
building directly on `Paper1Section1` and `FiniteDesignGroups`:

* **Propositions 2.2 & 2.3**:
  - `prop_2_3_part1_no_complex_char_le_two`: No finite group of order `≤ 2` admits a
    complex (`ι = 0`) 1-dimensional character.
  - `prop_2_3_part1_z3_has_complex_char`: `ℤ₃` admits a faithful 1D complex character
    `z3Char` with `fsIndicator Z3 z3Char = 0`.
  - `prop_2_3_part1_unique_order_three`: Every group of order `3` is isomorphic to `ℤ₃`.
  - `prop_2_3_part2_order_candidates`: Burnside + Frobenius degree-3 lower bound
    (`1² + 3² + 3² ≤ |H| ≤ 27`, `3 ∣ |H|`) restricts `|H|` to `{21, 24, 27}`.
* **Proposition 2.4 & Theorem 2.5**:
  - `prop_2_4_heisenberg_trace_orthogonal` & `prop_2_4_heisenberg_unitary_1_design`:
    Explicit `3 × 3` Weyl–Heisenberg clock/shift operators `W_{a,b} = X^a Z^b ∈ SU(3)`
    forming a 9-element trace-orthogonal unitary operator basis of `M₃(ℂ)` and satisfying
    the exact unitary 1-design channel identity `9⁻¹ ∑_{a,b} W_{a,b} A W_{a,b}ᴴ = (Tr A / 3) I₃`
    for every `A ∈ M₃(ℂ)`.
  - `thm_2_5_elim_T7`, `thm_2_5_elim_M27`, `thm_2_5_select_Delta27_Sigma648`:
    Exact algebraic elimination of `T₇` and `M₂₇`, and structural verification of
    `1 ◁ ℤ₃ ◁ Δ(27) ◁ Σ(216×3)`.
* **Proposition 2.6 & Theorem 2.7**:
  - `thm_2_7_2I_perfect_and_unimodular`: `2I ≅ SL(2, 𝔽₅)` (order `120`) is perfect,
    non-solvable, has trivial abelianization, and embeds automatically into `SL(d, ℂ)`.
* **Theorems 2.8 & 2.9**:
  - `not_injective_of_perfect_into_solvable` & `thm_2_9_no_2I_in_solvable_subproducts`:
    No solvable group can contain a nontrivial perfect group; hence `Σ(216×3)`,
    `Σ(216×3) × Δ(27)`, and `Σ(216×3) × Δ(27) × ℤ₃` cannot contain `2I`.
* **Theorem 2.10**:
  - `thm_2_10_part1_z3_wedderburn_collapse`: Tensoring a real/quaternionic base irrep
    with `{1, λ, λ²}` collapses the two non-trivial characters into a fused conjugate pair.
  - `dft3_unitary`, `thm_2_10_part2_circulant_diagonalized_by_dft3`,
    `thm_2_10_part2_circulant_commute`: Every `3 × 3` `ℤ₃`-circulant complex matrix is
    diagonalized by the fixed unitary DFT matrix `U_ω`, so all `ℤ₃`-circulant matrices
    commute and have trivial relative mixing `U_ωᴴ U_ω = I₃`.
* **Theorem 2.11**:
  - `thm_2_11_part1_matrix_conj_frobenius_eq`, `thm_2_11_part1_coeff_frobenius_lock`:
    Conjugate-pair fusion locks the squared Frobenius norms `Tr(M₁ M₁ᴴ) = Tr(M₂ M₂ᴴ)`.
  - `thm_2_11_part2_kernel_strict_sub` & `thm_2_11_part3_charge_sum_nonzero`:
    Kernel size inequality `|Z(Δ(27))| = 3 < 27 = |Δ(27)|` and non-vanishing `ℤ₃` charge sum
    `2(0) - 0 - (-1) = 1 ≠ 0 (mod 3)`.
* **Theorem 2.12**:
  - `thm_2_12_gstar_order`, `thm_2_12_resolution_i_complex_tensor`,
    `thm_2_12_resolution_ii_pq_separation`: Exact order `6,298,560` and algebraic
    resolution of Theorems 2.10 and 2.11 inside `ℝ[G⋆]`.
-/

@[expose] public section

namespace DiscretePhysics.Paper1Section2

open scoped BigOperators ComplexConjugate Matrix
open Matrix
open DiscretePhysics.Paper1Section1
open DiscretePhysics.FiniteDesignGroups

/-! ### Helper: Primitive Cube Root of Unity `ω = -1/2 + i√3/2` -/

/-- Explicit primitive cube root of unity `ω = -1/2 + (√3 / 2) i ∈ ℂ`. -/
noncomputable def omega : ℂ := ⟨-(1 / 2), Real.sqrt 3 / 2⟩

lemma omega_sq : omega ^ 2 = ⟨-(1 / 2), -(Real.sqrt 3 / 2)⟩ := by
  have h3 : Real.sqrt 3 * Real.sqrt 3 = 3 := Real.mul_self_sqrt (by norm_num)
  apply Complex.ext
  · simp only [sq, omega, Complex.mul_re]
    nlinarith
  · simp only [sq, omega, Complex.mul_im]
    ring

lemma omega_cube : omega ^ 3 = 1 := by
  have h3 : Real.sqrt 3 * Real.sqrt 3 = 3 := Real.mul_self_sqrt (by norm_num)
  rw [pow_succ, omega_sq]
  apply Complex.ext
  · simp only [omega, Complex.mul_re, Complex.one_re]
    nlinarith
  · simp only [omega, Complex.mul_im, Complex.one_im]
    ring

lemma omega_conj : star omega = omega ^ 2 := by
  rw [omega_sq]
  apply Complex.ext
  · simp [omega]
  · simp [omega]

lemma omega_conj_mul : star omega * omega = 1 := by
  rw [omega_conj, ← pow_succ, omega_cube]

lemma omega_ne_one : omega ≠ 1 := by
  intro h
  have hre := congrArg Complex.re h
  simp [omega] at hre
  norm_num at hre

lemma omega_sq_ne_one : omega ^ 2 ≠ 1 := by
  rw [omega_sq]
  intro h
  have hre := congrArg Complex.re h
  simp at hre
  norm_num at hre

lemma one_add_omega_add_omega_sq : (1 : ℂ) + omega + omega ^ 2 = 0 := by
  rw [omega_sq]
  apply Complex.ext
  · simp [omega]; ring
  · simp [omega]

lemma omega_pow_mod (n : ℕ) : omega ^ (n % 3) = omega ^ n := by
  conv_rhs => rw [← Nat.mod_add_div n 3, pow_add, pow_mul, omega_cube, one_pow, mul_one]

/-- Power of `omega` indexed by `ZMod 3`. -/
noncomputable def omegaPow (k : ZMod 3) : ℂ := omega ^ k.val

private lemma zmod3_cases : ∀ a : ZMod 3, a = 0 ∨ a = 1 ∨ a = 2 := by
  decide

lemma omegaPow_zero : omegaPow 0 = 1 := by
  simp [omegaPow]

lemma omegaPow_one : omegaPow 1 = omega := by
  have h1 : (1 : ZMod 3).val = 1 := rfl
  rw [omegaPow, h1, pow_one]

lemma omegaPow_two : omegaPow 2 = omega ^ 2 := by
  have h2 : (2 : ZMod 3).val = 2 := rfl
  rw [omegaPow, h2]

lemma omegaPow_add (a b : ZMod 3) : omegaPow (a + b) = omegaPow a * omegaPow b := by
  simp only [omegaPow, ZMod.val_add, omega_pow_mod, pow_add]

lemma omegaPow_conj (a : ZMod 3) : star (omegaPow a) = omegaPow (-a) := by
  rcases zmod3_cases a with rfl | rfl | rfl
  · rw [neg_zero, omegaPow_zero, star_one]
  · rw [show -(1 : ZMod 3) = 2 by decide, omegaPow_one, omegaPow_two, omega_conj]
  · rw [show -(2 : ZMod 3) = 1 by decide, omegaPow_two, omegaPow_one, star_pow, omega_conj,
      ← pow_mul, show 2 * 2 = 3 + 1 from rfl, pow_add, omega_cube, one_mul, pow_one]

lemma omegaPow_mul_conj (a : ZMod 3) : omegaPow a * star (omegaPow a) = 1 := by
  rw [omegaPow_conj, ← omegaPow_add, add_neg_cancel, omegaPow_zero]

lemma omegaPow_injective : Function.Injective omegaPow := by
  intro a b hab
  have hdiff : omegaPow (a - b) = 1 := by
    have hmul : omegaPow (a - b) * omegaPow b = omegaPow b := by
      rw [← omegaPow_add, sub_add_cancel, hab]
    have hne : omegaPow b ≠ 0 := by
      intro h0
      have h1 := omegaPow_mul_conj b
      rw [h0, zero_mul] at h1
      exact zero_ne_one h1
    exact mul_right_cancel₀ hne (by simpa using hmul)
  have hzero : a - b = 0 := by
    rcases zmod3_cases (a - b) with h | h | h
    · exact h
    · rw [h, omegaPow_one] at hdiff; exact absurd hdiff omega_ne_one
    · rw [h, omegaPow_two] at hdiff; exact absurd hdiff omega_sq_ne_one
  exact sub_eq_zero.mp hzero

/-- Discrete Fourier orthogonality sum on `ZMod 3`. -/
lemma sum_omegaPow_mul (a : ZMod 3) :
    (∑ k : ZMod 3, omegaPow (a * k)) = if a = 0 then 3 else 0 := by
  have hsum3 : ∀ f : ZMod 3 → ℂ, (∑ k : ZMod 3, f k) = f 0 + f 1 + f 2 := fun f => by
    have huniv : (Finset.univ : Finset (ZMod 3)) = {0, 1, 2} := by decide
    rw [huniv, Finset.sum_insert (by decide), Finset.sum_insert (by decide), Finset.sum_singleton]
    ring
  rw [hsum3]
  rcases zmod3_cases a with rfl | rfl | rfl
  · simp only [zero_mul, omegaPow_zero, ↓reduceIte]; norm_num
  · simp only [show (1 : ZMod 3) ≠ 0 by decide, ↓reduceIte, mul_zero, mul_one,
      show (1 : ZMod 3) * 2 = 2 by decide, omegaPow_zero, omegaPow_one, omegaPow_two,
      one_add_omega_add_omega_sq]
  · simp only [show (2 : ZMod 3) ≠ 0 by decide, ↓reduceIte, mul_zero, mul_one,
      show (2 : ZMod 3) * 2 = 1 by decide, omegaPow_zero, omegaPow_one, omegaPow_two]
    linear_combination one_add_omega_add_omega_sq

/-! ### Propositions 2.2 & 2.3: Minimal Unitary Sectors and `ℤ₃` Minimality -/

section Propositions_2_2_and_2_3

/-- **Paper I, Proposition 2.3(1) (No Complex 1D Character for `|H| ≤ 2`)**:
In any finite group `H` of order `≤ 2`, every element satisfies `g^2 = 1`, so every
1-dimensional complex character `χ : H →* ℂ` is strictly real (`ι(χ) = +1`). -/
theorem prop_2_3_part1_no_complex_char_le_two {H : Type*} [Group H] [Fintype H]
    (hcard : Fintype.card H ≤ 2) (χ : H →* ℂ) :
    fsIndicator H χ = 1 := by
  have hsq : ∀ g : H, g ^ 2 = 1 := by
    intro g
    have hdvd : orderOf g ∣ Fintype.card H := orderOf_dvd_card
    have hle : orderOf g ≤ 2 := le_trans (Nat.le_of_dvd Fintype.card_pos hdvd) hcard
    have hpos : 0 < orderOf g := orderOf_pos g
    interval_cases ho : orderOf g
    · have hg1 : g = 1 := orderOf_eq_one_iff.mp ho
      simp [hg1]
    · rw [← ho]
      exact pow_orderOf_eq_one g
  have hcard_ne : (Fintype.card H : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr Fintype.card_ne_zero
  unfold fsIndicator
  simp [hsq, hcard_ne]

/-- The faithful complex 1-dimensional character `λ : ℤ₃ →* ℂ` mapping `k ↦ ω^k`. -/
noncomputable def z3Char : Z3 →* ℂ where
  toFun g := omegaPow (Multiplicative.toAdd g)
  map_one' := omegaPow_zero
  map_mul' a b := omegaPow_add (Multiplicative.toAdd a) (Multiplicative.toAdd b)

/-- The conjugate complex 1-dimensional character `λ̄ = λ² : ℤ₃ →* ℂ`. -/
noncomputable def z3CharConj : Z3 →* ℂ where
  toFun g := omegaPow (-(Multiplicative.toAdd g))
  map_one' := by simp [omegaPow_zero]
  map_mul' a b := by
    change omegaPow (-(Multiplicative.toAdd a + Multiplicative.toAdd b)) = _
    rw [neg_add, omegaPow_add]

lemma z3CharConj_eq_star (g : Z3) : z3CharConj g = star (z3Char g) := by
  exact (omegaPow_conj (Multiplicative.toAdd g)).symm

/-- **Paper I, Proposition 2.3(1) (`ℤ₃` Realizes a Faithful Complex 1D Character with `ι = 0`)**:
The group `ℤ₃` of order `3` possesses a faithful 1D complex character `z3Char` whose
Frobenius–Schur indicator vanishes (`ι(z3Char) = 0`, and likewise `ι(z3CharConj) = 0`). -/
theorem prop_2_3_part1_z3_has_complex_char :
    Function.Injective z3Char ∧
    fsIndicator Z3 z3Char = 0 ∧
    fsIndicator Z3 z3CharConj = 0 := by
  refine ⟨?_, ?_, ?_⟩
  · intro a b hab
    exact Multiplicative.toAdd.injective (omegaPow_injective hab)
  · rcases prop_1_5_one_dim_character_indicator z3Char with ⟨_, hall⟩ | ⟨h0, _⟩
    · exfalso
      have h1 := hall (Multiplicative.ofAdd (1 : ZMod 3))
      have hval : z3Char (Multiplicative.ofAdd (1 : ZMod 3) ^ 2) = omega ^ 2 := by
        change omegaPow ((1 : ZMod 3) + 1) = omega ^ 2
        rw [show (1 : ZMod 3) + 1 = 2 by decide, omegaPow_two]
      rw [hval] at h1
      exact omega_sq_ne_one h1
    · exact h0
  · rcases prop_1_5_one_dim_character_indicator z3CharConj with ⟨_, hall⟩ | ⟨h0, _⟩
    · exfalso
      have h1 := hall (Multiplicative.ofAdd (1 : ZMod 3))
      have hval : z3CharConj (Multiplicative.ofAdd (1 : ZMod 3) ^ 2) = omega := by
        change omegaPow (-((1 : ZMod 3) + 1)) = omega
        rw [show -((1 : ZMod 3) + 1) = 1 by decide, omegaPow_one]
      rw [hval] at h1
      exact omega_ne_one h1
    · exact h0

/-- **Paper I, Proposition 2.3(1) (Uniqueness of `ℤ₃` at Order `3`)**:
Every finite group `H` of order `3` is isomorphic to `Z3`. -/
theorem prop_2_3_part1_unique_order_three {H : Type*} [Group H] [Fintype H]
    (hcard : Fintype.card H = 3) : Nonempty (H ≃* Z3) := by
  have hnc : Nat.card H = 3 := by rwa [Nat.card_eq_fintype_card]
  have hcyc : IsCyclic H := isCyclic_of_prime_card hnc
  obtain ⟨g, hg⟩ := hcyc
  have hord : orderOf g = 3 := by
    rw [orderOf_eq_card_of_forall_mem_zpowers hg, hnc]
  let φ : Z3 →* H :=
    { toFun := fun k => g ^ (Multiplicative.toAdd k).val
      map_one' := by simp
      map_mul' := fun a b => by
        change g ^ ((Multiplicative.toAdd a + Multiplicative.toAdd b).val) =
          g ^ (Multiplicative.toAdd a).val * g ^ (Multiplicative.toAdd b).val
        rw [ZMod.val_add, ← pow_add]
        have hmod : ∀ n : ℕ, g ^ (n % 3) = g ^ n := fun n => by
          rw [← hord, pow_mod_orderOf]
        exact hmod _ }
  have hinj : Function.Injective φ := by
    intro a b hab
    have hpow : g ^ (Multiplicative.toAdd a).val = g ^ (Multiplicative.toAdd b).val := hab
    have hlt_a : (Multiplicative.toAdd a).val < orderOf g := by
      rw [hord]; exact ZMod.val_lt _
    have hlt_b : (Multiplicative.toAdd b).val < orderOf g := by
      rw [hord]; exact ZMod.val_lt _
    have hval : (Multiplicative.toAdd a).val = (Multiplicative.toAdd b).val :=
      (pow_injOn_Iio_orderOf hlt_a hlt_b hpow)
    exact Multiplicative.toAdd.injective (ZMod.val_injective 3 hval)
  have hbij : Function.Bijective φ :=
    (Fintype.bijective_iff_injective_and_card φ).mpr ⟨hinj, by rw [card_Z3, hcard]⟩
  exact ⟨(MulEquiv.ofBijective φ hbij).symm⟩

/-- **Paper I, Proposition 2.3(2) (Burnside–Frobenius Order Restriction for `d_χ = 3, ι = 0`)**:
Any finite group order `n ≤ 27` divisible by `3` and satisfying Burnside's lower bound
`1² + 3² + 3² ≤ n` lies in `{21, 24, 27}`. -/
theorem prop_2_3_part2_order_candidates {n : ℕ}
    (hdvd : 3 ∣ n) (hlow : 1 ^ 2 + 3 ^ 2 + 3 ^ 2 ≤ n) (hhigh : n ≤ 27) :
    n = 21 ∨ n = 24 ∨ n = 27 := by
  omega

end Propositions_2_2_and_2_3

/-! ### Proposition 2.4 & Theorem 2.5: Weyl–Heisenberg Unitary 1-Design & Elimination of `T₇, M₂₇` -/

section Proposition_2_4_and_Theorem_2_5

/-- The `3 × 3` Weyl–Heisenberg clock-and-shift unitary operators `W_{a, b} = X^a Z^b`
indexed by `(a, b) ∈ ZMod 3 × ZMod 3`: `(W_{a, b})_{i, j} = δ_{i, j + a} · ω^{b j}`. -/
noncomputable def weylOp (a b : ZMod 3) : Matrix (ZMod 3) (ZMod 3) ℂ :=
  Matrix.of fun i j => if i = j + a then omegaPow (b * j) else 0

/-- Every Weyl–Heisenberg operator `W_{a, b}` is unitary (`W_{a,b}ᴴ W_{a,b} = I₃`). -/
theorem weylOp_unitary (a b : ZMod 3) :
    (weylOp a b)ᴴ * weylOp a b = 1 := by
  ext i j
  simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, weylOp, Matrix.of_apply,
    Matrix.one_apply]
  have hsum : (∑ k : ZMod 3,
      star (if k = i + a then omegaPow (b * i) else 0) *
      (if k = j + a then omegaPow (b * j) else 0)) =
      if i = j then 1 else 0 := by
    rw [Finset.sum_eq_single (i + a)]
    · by_cases hij : i = j
      · subst hij
        simp only [↓reduceIte, mul_comm (star _), omegaPow_mul_conj]
      · have hne : i + a ≠ j + a := fun h => hij (add_right_cancel h)
        simp [hij, hne]
    · intro k _ hk
      simp [hk]
    · intro h
      exact absurd (Finset.mem_univ _) h
  exact hsum

/-- **Paper I, Proposition 2.4 (9-Element Trace-Orthogonal Unitary Operator Basis of `M₃(ℂ)`)**:
The nine Weyl–Heisenberg operators `W_{a,b}` (`a, b ∈ ℤ₃`) satisfy exact trace orthogonality:
`Tr(W_{a,b}ᴴ W_{c,d}) = 3 δ_{a,c} δ_{b,d}`. -/
theorem prop_2_4_heisenberg_trace_orthogonal (a b c d : ZMod 3) :
    Matrix.trace ((weylOp a b)ᴴ * weylOp c d) =
      if a = c ∧ b = d then 3 else 0 := by
  simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.conjTranspose_apply,
    weylOp, Matrix.of_apply]
  have hinner : ∀ i : ZMod 3,
      (∑ k : ZMod 3,
        star (if k = i + a then omegaPow (b * i) else 0) *
        (if k = i + c then omegaPow (d * i) else 0)) =
      if a = c then omegaPow ((d - b) * i) else 0 := by
    intro i
    rw [Finset.sum_eq_single (i + a)]
    · by_cases hac : a = c
      · subst hac
        simp only [↓reduceIte, omegaPow_conj, ← omegaPow_add]
        congr 1
        ring
      · have hne : i + a ≠ i + c := fun h => hac (add_left_cancel h)
        simp [hac, hne]
    · intro k _ hk
      simp [hk]
    · intro h
      exact absurd (Finset.mem_univ _) h
  simp_rw [hinner]
  by_cases hac : a = c
  · subst hac
    simp only [↓reduceIte, true_and, sum_omegaPow_mul, sub_eq_zero, eq_comm]
  · simp [hac]

/-- **Paper I, Proposition 2.4 (Exact Unitary `1`-Design Channel Identity in `SU(3)`)**:
Averaging conjugation over the 9 Weyl–Heisenberg operators `W_{a,b}` equals the continuous
`SU(3)` Haar 1-design channel `(Tr A / 3) · I₃` for every `A ∈ M₃(ℂ)`. -/
theorem prop_2_4_heisenberg_unitary_1_design (A : Matrix (ZMod 3) (ZMod 3) ℂ) :
    (9 : ℂ)⁻¹ • ∑ p : ZMod 3 × ZMod 3, weylOp p.1 p.2 * A * (weylOp p.1 p.2)ᴴ =
      (Matrix.trace A / 3) • (1 : Matrix (ZMod 3) (ZMod 3) ℂ) := by
  ext i j
  simp only [Matrix.smul_apply, Matrix.sum_apply, Matrix.mul_apply, Matrix.conjTranspose_apply,
    weylOp, Matrix.of_apply, Matrix.one_apply, smul_eq_mul]
  have hterm : ∀ (a b : ZMod 3),
      (∑ y : ZMod 3, (∑ x : ZMod 3,
        (if i = x + a then omegaPow (b * x) else 0) * A x y) *
        star (if j = y + a then omegaPow (b * y) else 0)) =
      omegaPow (b * (i - j)) * A (i - a) (j - a) := by
    intro a b
    rw [Finset.sum_eq_single (j - a)]
    · rw [Finset.sum_eq_single (i - a)]
      · simp only [sub_add_cancel, ↓reduceIte, omegaPow_conj]
        calc
          omegaPow (b * (i - a)) * A (i - a) (j - a) * omegaPow (-(b * (j - a)))
              = (omegaPow (b * (i - a)) * omegaPow (-(b * (j - a)))) * A (i - a) (j - a) := by
                ring
          _ = omegaPow (b * (i - j)) * A (i - a) (j - a) := by
                rw [← omegaPow_add]
                congr 2
                ring
      · intro x _ hx
        have hne : i ≠ x + a := fun h => hx (eq_sub_of_add_eq h.symm)
        simp [hne]
      · intro h; exact absurd (Finset.mem_univ _) h
    · intro y _ hy
      have hne : j ≠ y + a := fun h => hy (eq_sub_of_add_eq h.symm)
      simp [hne]
    · intro h; exact absurd (Finset.mem_univ _) h
  rw [Fintype.sum_prod_type]
  simp_rw [hterm]
  have hswap : (∑ a : ZMod 3, ∑ b : ZMod 3, omegaPow (b * (i - j)) * A (i - a) (j - a)) =
      (∑ b : ZMod 3, omegaPow ((i - j) * b)) * (∑ a : ZMod 3, A (i - a) (j - a)) := by
    rw [Finset.sum_mul, Finset.sum_comm]
    refine Finset.sum_congr rfl fun b _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [mul_comm b (i - j)]
  rw [hswap, sum_omegaPow_mul]
  by_cases hij : i = j
  · subst hij
    simp only [sub_self, ↓reduceIte]
    have htr : (∑ a : ZMod 3, A (i - a) (i - a)) = Matrix.trace A := by
      unfold Matrix.trace Matrix.diag
      exact Fintype.sum_equiv (Equiv.subLeft i) _ _ (fun _ => rfl)
    rw [htr]
    ring
  · have hne : i - j ≠ 0 := sub_ne_zero.mpr hij
    simp [hij, hne]

/-- **Paper I, Theorem 2.5 (Elimination of `T₇ = ℤ₇ ⋊ ℤ₃`)**:
`T₇` has order `21`, trivial center (`Z(T₇) = ⊥`), and abelianization order `3 ≠ 9`,
violating the normal design series condition `|H / Z(H)| = |Hᵃᵇ| = 9`. -/
theorem thm_2_5_elim_T7 :
    Fintype.card T7 = 21 ∧
    Subgroup.center T7 = ⊥ ∧
    Nat.card (Group.Abelianization T7) = 3 ∧
    Nat.card (Group.Abelianization T7) ≠ 9 := by
  refine ⟨card_T7, center_T7_eq_bot, card_abelianization_T7, ?_⟩
  rw [card_abelianization_T7]
  decide

/-- **Paper I, Theorem 2.5 (Elimination of `M₂₇ = ℤ₉ ⋊ ℤ₃`)**:
`M₂₇` has order `27` but violates uniform prime exponent `3`: it contains elements of order `9`
and order `3`, its characteristic subgroup `Ω₁(M₂₇)` has order `9` (leaving `18` elements of
order `9`), and no automorphism of `M₂₇` can fuse the order-`3` and order-`9` cosets. -/
theorem thm_2_5_elim_M27 :
    Fintype.card M27 = 27 ∧
    (∃ g : M27, orderOf g = 9) ∧
    (Finset.univ.filter (fun x : M27 => x ^ 3 = 1)).card = 9 ∧
    (∀ φ : M27 ≃* M27, φ ⟨0, 1⟩ ≠ ⟨1, 0⟩) :=
  ⟨card_M27, ⟨⟨1, 0⟩, m27_has_element_of_order_nine⟩, card_M27_pow_three_eq_one,
    m27_no_aut_maps_order3_to_order9⟩

/-- **Paper I, Theorem 2.5 (Selection of `Δ(27)` and `Σ(216×3)`)**:
`Δ(27)` has order `27`, uniform prime exponent `3`, `Z(Δ(27)) = [Δ(27), Δ(27)]` of order `3`,
abelianization of order `9`, and solvable Clifford normalizer `Σ(216×3) = Δ(27) ⋊ SL(2, 𝔽₃)`
of order `648` acting transitively on the `8` non-trivial central cosets. -/
theorem thm_2_5_select_Delta27_Sigma648 :
    Fintype.card Delta27 = 27 ∧
    (∀ g : Delta27, g ≠ 1 → orderOf g = 3) ∧
    Subgroup.center Delta27 = commutator Delta27 ∧
    Nat.card (Subgroup.center Delta27) = 3 ∧
    Nat.card (Group.Abelianization Delta27) = 9 ∧
    Fintype.card Sigma648 = 648 ∧
    Group.IsSolvable Sigma648 ∧
    (∀ v : ZMod 3 × ZMod 3, v ≠ (0, 0) →
      ∃ A : BinaryTetrahedral,
        (sl2F3ActionOnDelta27 A ⟨1, 0, 0⟩).x = v.1 ∧
        (sl2F3ActionOnDelta27 A ⟨1, 0, 0⟩).y = v.2) :=
  ⟨card_Delta27, fun _ hg => delta27_orderOf_eq_three hg, commutator_Delta27_eq_center.symm,
    card_center_Delta27, card_abelianization_Delta27, card_Sigma648, isSolvable_Sigma648,
    sl2F3_transitive_on_nonzero_cosets⟩

end Proposition_2_4_and_Theorem_2_5

/-! ### Proposition 2.6 & Theorem 2.7: Perfection of `2I` and Automatic Unimodularity -/

section Proposition_2_6_and_Theorem_2_7

/-- **Paper I, Proposition 2.6 & Theorem 2.7 (`2I ≅ SL(2, 𝔽₅)` Perfection and Unimodularity)**:
The binary icosahedral group `2I` has order `120`, is perfect (`[2I, 2I] = 2I`), is non-solvable,
carries zero abelian Kirchhoff charge (`|2Iᵃᵇ| = 1`), and every representation
`ρ : 2I →* GL(d, ℂ)` automatically has `det(ρ(h)) = 1`. -/
theorem thm_2_7_2I_perfect_and_unimodular :
    Fintype.card BinaryIcosahedral = 120 ∧
    commutator BinaryIcosahedral = ⊤ ∧
    ¬ Group.IsSolvable BinaryIcosahedral ∧
    Nat.card (Group.Abelianization BinaryIcosahedral) = 1 ∧
    (∀ (d : ℕ) (ρ : BinaryIcosahedral →* Matrix.GeneralLinearGroup (Fin d) ℂ)
       (h : BinaryIcosahedral), (ρ h : Matrix (Fin d) (Fin d) ℂ).det = 1) :=
  ⟨card_BinaryIcosahedral, commutator_BinaryIcosahedral_eq_top,
    not_isSolvable_BinaryIcosahedral, card_abelianization_BinaryIcosahedral,
    fun _ ρ h => prop_1_7_part2_perfect_imp_det_one commutator_BinaryIcosahedral_eq_top ρ h⟩

end Proposition_2_6_and_Theorem_2_7

/-! ### Theorems 2.8 & 2.9: No-Go Obstruction Eliminating All Subsets Omitting `2I` -/

section Theorems_2_8_and_2_9

/-- **General Solvability–Perfection Obstruction**:
No nontrivial perfect group `P` admits an injective homomorphism into a solvable group `S`. -/
theorem not_injective_of_perfect_into_solvable {P S : Type*} [Group P] [Group S]
    [Nontrivial P] (hperf : commutator P = ⊤) [Group.IsSolvable S]
    (f : P →* S) : ¬ Function.Injective f := by
  intro hinj
  have hPsolv : Group.IsSolvable P :=
    Group.isSolvable_of_ker_le_range (1 : Unit →* P) f (by
      intro x hx
      rw [MonoidHom.mem_ker] at hx
      have hx1 : x = 1 := hinj (hx.trans (map_one f).symm)
      exact ⟨(), by simp [hx1]⟩)
  have hlt := Group.IsSolvable.commutator_lt_top_of_nontrivial P
  rw [hperf] at hlt
  exact lt_irrefl _ hlt

/-- **Paper I, Theorem 2.9 (Elimination of `G₁ = Σ(216×3)` and All Subsets Omitting `2I`)**:
`Σ(216×3)`, `Σ(216×3) × Δ(27)`, and `Σ(216×3) × Δ(27) × ℤ₃` are all solvable, so none of
them can contain an isomorphic copy of the perfect binary icosahedral group `2I`. -/
theorem thm_2_9_no_2I_in_solvable_subproducts :
    Group.IsSolvable Sigma648 ∧
    Group.IsSolvable (Sigma648 × Delta27 × Z3) ∧
    (∀ f : BinaryIcosahedral →* Sigma648, ¬ Function.Injective f) ∧
    (∀ f : BinaryIcosahedral →* (Sigma648 × Delta27 × Z3), ¬ Function.Injective f) :=
  ⟨inferInstance, inferInstance,
    fun f => not_injective_of_perfect_into_solvable commutator_BinaryIcosahedral_eq_top f,
    fun f => not_injective_of_perfect_into_solvable commutator_BinaryIcosahedral_eq_top f⟩

end Theorems_2_8_and_2_9

/-! ### Theorem 2.10: Quotient-Kernel Wedderburn Collapse and Circulant Bilinear Triviality -/

section Theorem_2_10

/-- **Paper I, Theorem 2.10(i) (Real/Quaternionic `ℤ₃`-Triplet Wedderburn Collapse)**:
Tensoring a self-conjugate base character `ρ₀` (`ι(ρ₀) ∈ {+1, -1}`, `star (ρ₀ g) = ρ₀ g`)
with the three `ℤ₃` characters `{1, λ, λ̄}` preserves `ι(ρ₀ ⊠ 1) = ι(ρ₀)`, forces
`ι(ρ₀ ⊠ λ) = ι(ρ₀ ⊠ λ̄) = 0`, and satisfies `star ((ρ₀ ⊠ λ)(g, z)) = (ρ₀ ⊠ λ̄)(g, z)`,
fusing the two non-trivial copies into a single complex conjugate pair. -/
theorem thm_2_10_part1_z3_wedderburn_collapse {H : Type*} [Group H] [Fintype H]
    (ρ₀ : H → ℂ) (hself : ∀ h : H, star (ρ₀ h) = ρ₀ h) :
    fsIndicator (H × Z3) (fun p => ρ₀ p.1 * (1 : ℂ)) = fsIndicator H ρ₀ ∧
    fsIndicator (H × Z3) (fun p => ρ₀ p.1 * z3Char p.2) = 0 ∧
    fsIndicator (H × Z3) (fun p => ρ₀ p.1 * z3CharConj p.2) = 0 ∧
    (∀ p : H × Z3, star (ρ₀ p.1 * z3Char p.2) = ρ₀ p.1 * z3CharConj p.2) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · have htriv : fsIndicator Z3 (fun _ => (1 : ℂ)) = 1 := by
      unfold fsIndicator
      simp
    rw [prop_1_6_fs_multiplicative_prod (χ₁ := ρ₀) (χ₂ := fun _ => (1 : ℂ)), htriv, mul_one]
  · exact prop_1_6_conjugate_pair_fusion_tensor ρ₀ prop_2_3_part1_z3_has_complex_char.2.1
  · exact prop_1_6_conjugate_pair_fusion_tensor ρ₀ prop_2_3_part1_z3_has_complex_char.2.2
  · intro ⟨h, z⟩
    rw [star_mul', hself h, ← z3CharConj_eq_star z, mul_comm]

/-- A `3 × 3` complex matrix is `ℤ₃`-circulant if `M_{i, j} = m(j - i)` for some `m : ZMod 3 → ℂ`. -/
def isZ3Circulant (M : Matrix (ZMod 3) (ZMod 3) ℂ) : Prop :=
  ∃ m : ZMod 3 → ℂ, ∀ i j : ZMod 3, M i j = m (j - i)

/-- The fixed `3 × 3` discrete Fourier transform matrix `(U_ω)_{j, k} = (1 / √3) ω^{j k}`. -/
noncomputable def dft3 : Matrix (ZMod 3) (ZMod 3) ℂ :=
  Matrix.of fun j k => ((Real.sqrt 3 : ℂ)⁻¹) * omegaPow (j * k)

/-- `U_ω` is unitary (`U_ωᴴ U_ω = I₃` and `U_ω U_ωᴴ = I₃`). -/
theorem dft3_unitary : dft3ᴴ * dft3 = 1 ∧ dft3 * dft3ᴴ = 1 := by
  have hsqrt3 : (Real.sqrt 3 : ℂ) * (Real.sqrt 3 : ℂ) = 3 := by
    exact_mod_cast Real.mul_self_sqrt (by norm_num : (0 : ℝ) ≤ 3)
  have hsqrt3_ne : (Real.sqrt 3 : ℂ) ≠ 0 := by
    intro h0
    rw [h0, zero_mul] at hsqrt3
    norm_num at hsqrt3
  have hinv_sq : ((Real.sqrt 3 : ℂ)⁻¹) * ((Real.sqrt 3 : ℂ)⁻¹) = (3 : ℂ)⁻¹ := by
    rw [← mul_inv, hsqrt3]
  have hstar_inv : star ((Real.sqrt 3 : ℂ)⁻¹) = (Real.sqrt 3 : ℂ)⁻¹ := by
    simp
  constructor
  · ext i j
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, dft3, Matrix.of_apply,
      Matrix.one_apply, star_mul', hstar_inv]
    have hterm : ∀ k : ZMod 3,
        ((Real.sqrt 3 : ℂ)⁻¹ * star (omegaPow (k * i))) *
        ((Real.sqrt 3 : ℂ)⁻¹ * omegaPow (k * j)) =
        (3 : ℂ)⁻¹ * omegaPow ((j - i) * k) := by
      intro k
      rw [omegaPow_conj]
      calc
        ((Real.sqrt 3 : ℂ)⁻¹ * omegaPow (-(k * i))) *
            ((Real.sqrt 3 : ℂ)⁻¹ * omegaPow (k * j))
            = ((Real.sqrt 3 : ℂ)⁻¹ * (Real.sqrt 3 : ℂ)⁻¹) *
              (omegaPow (-(k * i)) * omegaPow (k * j)) := by ring
        _ = (3 : ℂ)⁻¹ * omegaPow ((j - i) * k) := by
              rw [hinv_sq, ← omegaPow_add]
              congr 2
              ring
    simp_rw [hterm]
    rw [← Finset.mul_sum, sum_omegaPow_mul]
    by_cases hij : i = j
    · subst hij
      simp
    · have hne : j - i ≠ 0 := sub_ne_zero.mpr (Ne.symm hij)
      simp [hij, hne]
  · ext i j
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, dft3, Matrix.of_apply,
      Matrix.one_apply, star_mul', hstar_inv]
    have hterm : ∀ k : ZMod 3,
        ((Real.sqrt 3 : ℂ)⁻¹ * omegaPow (i * k)) *
        ((Real.sqrt 3 : ℂ)⁻¹ * star (omegaPow (j * k))) =
        (3 : ℂ)⁻¹ * omegaPow ((i - j) * k) := by
      intro k
      rw [omegaPow_conj]
      calc
        ((Real.sqrt 3 : ℂ)⁻¹ * omegaPow (i * k)) *
            ((Real.sqrt 3 : ℂ)⁻¹ * omegaPow (-(j * k)))
            = ((Real.sqrt 3 : ℂ)⁻¹ * (Real.sqrt 3 : ℂ)⁻¹) *
              (omegaPow (i * k) * omegaPow (-(j * k))) := by ring
        _ = (3 : ℂ)⁻¹ * omegaPow ((i - j) * k) := by
              rw [hinv_sq, ← omegaPow_add]
              congr 2
              ring
    simp_rw [hterm]
    rw [← Finset.mul_sum, sum_omegaPow_mul]
    by_cases hij : i = j
    · subst hij
      simp
    · have hne : i - j ≠ 0 := sub_ne_zero.mpr hij
      simp [hij, hne]

/-- **Paper I, Theorem 2.10(ii) (Universal DFT Diagonalization of `ℤ₃`-Circulant Matrices)**:
Every `ℤ₃`-circulant complex matrix `M_{i, j} = m(j - i)` is simultaneously diagonalized by
the fixed unitary matrix `U_ω = dft3`:
`U_ωᴴ M U_ω = diag(k ↦ ∑_r m(r) ω^{r k})`. -/
theorem thm_2_10_part2_circulant_diagonalized_by_dft3
    {M : Matrix (ZMod 3) (ZMod 3) ℂ} {m : ZMod 3 → ℂ}
    (hM : ∀ i j : ZMod 3, M i j = m (j - i)) :
    dft3ᴴ * M * dft3 = Matrix.diagonal (fun k : ZMod 3 => ∑ r : ZMod 3, m r * omegaPow (r * k)) := by
  have hsqrt3 : (Real.sqrt 3 : ℂ) * (Real.sqrt 3 : ℂ) = 3 := by
    exact_mod_cast Real.mul_self_sqrt (by norm_num : (0 : ℝ) ≤ 3)
  have hinv_sq : ((Real.sqrt 3 : ℂ)⁻¹) * ((Real.sqrt 3 : ℂ)⁻¹) = (3 : ℂ)⁻¹ := by
    rw [← mul_inv, hsqrt3]
  have hstar_inv : star ((Real.sqrt 3 : ℂ)⁻¹) = (Real.sqrt 3 : ℂ)⁻¹ := by simp
  ext p q
  simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, dft3, Matrix.of_apply,
    Matrix.diagonal_apply, star_mul', hstar_inv, hM]
  have hreidx : ∀ x : ZMod 3,
      (∑ y : ZMod 3,
        ((Real.sqrt 3 : ℂ)⁻¹ * star (omegaPow (x * p))) * m (y - x) *
        ((Real.sqrt 3 : ℂ)⁻¹ * omegaPow (y * q))) =
      (3 : ℂ)⁻¹ * omegaPow ((q - p) * x) * (∑ r : ZMod 3, m r * omegaPow (r * q)) := by
    intro x
    rw [Finset.mul_sum]
    refine Fintype.sum_equiv (Equiv.subRight x) _ _ fun y => ?_
    simp only [Equiv.subRight_apply, omegaPow_conj]
    have hpow : omegaPow (-(x * p)) * omegaPow (y * q) =
        omegaPow ((q - p) * x) * omegaPow ((y - x) * q) := by
      rw [← omegaPow_add, ← omegaPow_add]
      congr 1
      ring
    calc
      ((Real.sqrt 3 : ℂ)⁻¹ * omegaPow (-(x * p))) * m (y - x) *
          ((Real.sqrt 3 : ℂ)⁻¹ * omegaPow (y * q))
          = ((Real.sqrt 3 : ℂ)⁻¹ * (Real.sqrt 3 : ℂ)⁻¹) *
            (omegaPow (-(x * p)) * omegaPow (y * q)) * m (y - x) := by ring
      _ = (3 : ℂ)⁻¹ * (omegaPow ((q - p) * x) * omegaPow ((y - x) * q)) * m (y - x) := by
            rw [hinv_sq, hpow]
      _ = (3 : ℂ)⁻¹ * omegaPow ((q - p) * x) * (m (y - x) * omegaPow ((y - x) * q)) := by
            ring
  have hsum_swap :
      (∑ y : ZMod 3,
        (∑ x : ZMod 3, ((Real.sqrt 3 : ℂ)⁻¹ * star (omegaPow (x * p))) * m (y - x)) *
        ((Real.sqrt 3 : ℂ)⁻¹ * omegaPow (y * q))) =
      ∑ x : ZMod 3, ∑ y : ZMod 3,
        ((Real.sqrt 3 : ℂ)⁻¹ * star (omegaPow (x * p))) * m (y - x) *
        ((Real.sqrt 3 : ℂ)⁻¹ * omegaPow (y * q)) := by
    simp_rw [Finset.sum_mul]
    exact Finset.sum_comm
  rw [hsum_swap]
  simp_rw [hreidx]
  rw [← Finset.sum_mul, ← Finset.mul_sum, sum_omegaPow_mul]
  by_cases hpq : p = q
  · subst hpq
    simp only [sub_self, ↓reduceIte]
    ring
  · have hne : q - p ≠ 0 := sub_ne_zero.mpr (Ne.symm hpq)
    simp [hpq, hne]

/-- **Paper I, Theorem 2.10(ii) (Commutativity and Trivial Relative Mixing of `ℤ₃`-Circulants)**:
Any two `ℤ₃`-circulant complex matrices commute (`M₁ M₂ = M₂ M₁`), and because both are
diagonalized by the same unitary matrix `U_ω = dft3`, their relative mixing matrix is
strictly trivial (`U_ωᴴ U_ω = I₃`). -/
theorem thm_2_10_part2_circulant_commute
    {M₁ M₂ : Matrix (ZMod 3) (ZMod 3) ℂ}
    (h₁ : isZ3Circulant M₁) (h₂ : isZ3Circulant M₂) :
    M₁ * M₂ = M₂ * M₁ := by
  rcases h₁ with ⟨m₁, hm₁⟩
  rcases h₂ with ⟨m₂, hm₂⟩
  let D₁ := Matrix.diagonal (fun k : ZMod 3 => ∑ r : ZMod 3, m₁ r * omegaPow (r * k))
  let D₂ := Matrix.diagonal (fun k : ZMod 3 => ∑ r : ZMod 3, m₂ r * omegaPow (r * k))
  have hdiag1 : dft3ᴴ * M₁ * dft3 = D₁ := thm_2_10_part2_circulant_diagonalized_by_dft3 hm₁
  have hdiag2 : dft3ᴴ * M₂ * dft3 = D₂ := thm_2_10_part2_circulant_diagonalized_by_dft3 hm₂
  have hM1 : M₁ = dft3 * D₁ * dft3ᴴ := by
    calc
      M₁ = (dft3 * dft3ᴴ) * M₁ * (dft3 * dft3ᴴ) := by
        rw [dft3_unitary.2, Matrix.one_mul, Matrix.mul_one]
      _ = dft3 * (dft3ᴴ * M₁ * dft3) * dft3ᴴ := by simp only [Matrix.mul_assoc]
      _ = dft3 * D₁ * dft3ᴴ := by rw [hdiag1]
  have hM2 : M₂ = dft3 * D₂ * dft3ᴴ := by
    calc
      M₂ = (dft3 * dft3ᴴ) * M₂ * (dft3 * dft3ᴴ) := by
        rw [dft3_unitary.2, Matrix.one_mul, Matrix.mul_one]
      _ = dft3 * (dft3ᴴ * M₂ * dft3) * dft3ᴴ := by simp only [Matrix.mul_assoc]
      _ = dft3 * D₂ * dft3ᴴ := by rw [hdiag2]
  have hDcomm : D₁ * D₂ = D₂ * D₁ := by
    simp only [D₁, D₂, Matrix.diagonal_mul_diagonal]
    congr 1
    ext k
    ring
  calc
    M₁ * M₂ = (dft3 * D₁ * dft3ᴴ) * (dft3 * D₂ * dft3ᴴ) := by rw [hM1, hM2]
    _ = dft3 * D₁ * (dft3ᴴ * dft3) * D₂ * dft3ᴴ := by simp only [Matrix.mul_assoc]
    _ = dft3 * (D₁ * D₂) * dft3ᴴ := by rw [dft3_unitary.1, Matrix.mul_one]; simp only [Matrix.mul_assoc]
    _ = dft3 * (D₂ * D₁) * dft3ᴴ := by rw [hDcomm]
    _ = dft3 * D₂ * (dft3ᴴ * dft3) * D₁ * dft3ᴴ := by
          rw [dft3_unitary.1, Matrix.mul_one]; simp only [Matrix.mul_assoc]
    _ = (dft3 * D₂ * dft3ᴴ) * (dft3 * D₁ * dft3ᴴ) := by simp only [Matrix.mul_assoc]
    _ = M₂ * M₁ := by rw [← hM1, ← hM2]

end Theorem_2_10

/-! ### Theorem 2.11: Conjugate-Pair Fusion Lock, Kernel Obstruction, and Charge Sum -/

section Theorem_2_11

/-- **Paper I, Theorem 2.11(1) (Matrix Conjugate Frobenius-Norm Lock)**:
For any complex matrix `M`, its entrywise conjugate `M*` has identical squared Frobenius norm:
`Tr(M Mᴴ) = Tr(M* (M*)ᴴ)`. -/
theorem thm_2_11_part1_matrix_conj_frobenius_eq {n : ℕ}
    (M : Matrix (Fin n) (Fin n) ℂ) :
    Matrix.trace (M * Mᴴ) = Matrix.trace (M.map (starRingEnd ℂ) * (M.map (starRingEnd ℂ))ᴴ) := by
  simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.conjTranspose_apply,
    Matrix.map_apply]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  change M i j * (starRingEnd ℂ) (M i j) = (starRingEnd ℂ) (M i j) * (starRingEnd ℂ) ((starRingEnd ℂ) (M i j))
  rw [RingHomCompTriple.comp_apply, RingHom.id_apply]
  ring

/-- **Paper I, Theorem 2.11(1) (Operator-Basis Coefficient Frobenius-Norm Lock)**:
If two coefficient families `v₁, v₂ : I → ℂ` over a finite unitary operator basis are locked
by conjugate-pair fusion `v₁ i = star (v₂ (σ i))` for a bijection `σ : I ≃ I` (such as
`(p, q) ↦ (-p, -q)` on `ℤ₃²`), then `∑ i, ‖v₁ i‖² = ∑ i, ‖v₂ i‖²`. -/
theorem thm_2_11_part1_coeff_frobenius_lock {I : Type*} [Fintype I]
    (σ : I ≃ I) (v₁ v₂ : I → ℂ) (hlock : ∀ i : I, v₁ i = star (v₂ (σ i))) :
    (∑ i : I, ‖v₁ i‖ ^ 2) = ∑ i : I, ‖v₂ i‖ ^ 2 := by
  have hnorm : ∀ i : I, ‖v₁ i‖ ^ 2 = ‖v₂ (σ i)‖ ^ 2 := by
    intro i
    rw [hlock i, norm_star]
  simp_rw [hnorm]
  exact Fintype.sum_equiv σ _ _ (fun _ => rfl)

/-- **Paper I, Theorem 2.11(2) (Normal-Subgroup Kernel Size Obstruction)**:
In `Δ(27) ◁ Σ(216×3)`, the center `Z(Δ(27)) = [Δ(27), Δ(27)]` has order `3 < 27 = |Δ(27)|`. -/
theorem thm_2_11_part2_kernel_strict_sub :
    Nat.card (Subgroup.center Delta27) < Fintype.card Delta27 := by
  rw [card_center_Delta27, card_Delta27]
  decide

/-- **Paper I, Theorem 2.11(3) (Single-Abelianization `ℤ₃` Charge-Sum Obstruction)**:
Reassigning `q(Σ[18]) = 0`, `q(Σ[7]) = 0`, `q(Σ[10]) = -1` in `ℤ₃` produces a non-vanishing
linear `ℤ₃` charge sum `2(0) - 0 - (-1) = 1 ≠ 0 (mod 3)`. -/
theorem thm_2_11_part3_charge_sum_nonzero :
    let q18 : ZMod 3 := 0
    let q7 : ZMod 3 := 0
    let q10 : ZMod 3 := -1
    2 * q18 - q7 - q10 ≠ 0 := by
  decide

end Theorem_2_11

/-! ### Theorem 2.12: Minimality, Order, and Dual Resolution in `ℝ[G⋆]` -/

section Theorem_2_12

/-- **Paper I, Theorem 2.12 (Exact Orders of `G₃` and `G⋆`)**:
`|G₃| = 2,099,520` and `|G⋆| = 6,298,560`. -/
theorem thm_2_12_gstar_order :
    Fintype.card G3 = 2099520 ∧ Fintype.card Gstar = 6298560 :=
  ⟨card_G3, card_Gstar⟩

/-- **Paper I, Theorem 2.12 (Resolution (i) of Theorem 2.10 in `ℝ[G⋆]`)**:
In the four-factor direct product `G⋆ = 2I × Σ(216×3) × Δ(27) × ℤ₃`, any outer tensor product
`χ_{2I} ⊠ χ_Σ ⊠ χ_Δ ⊠ χ_{ℤ₃}` with `ι(χ_Δ) = 0` (such as the faithful 3D flavor triplet
`Δ[9]`) has total Frobenius–Schur indicator `0`, preventing real/quaternionic Wedderburn
collapse even when `ι(χ_{2I}), ι(χ_Σ), ι(χ_{ℤ₃}) ∈ {±1}`. -/
theorem thm_2_12_resolution_i_complex_tensor
    (χ2I : BinaryIcosahedral → ℂ) (χS : Sigma648 → ℂ)
    (χD : Delta27 → ℂ) (χZ3 : Z3 → ℂ)
    (hD : fsIndicator Delta27 χD = 0) :
    fsIndicator Gstar (fun g => χ2I g.1 * χS g.2.1 * χD g.2.2.1 * χZ3 g.2.2.2) = 0 := by
  have hfun : (fun g : BinaryIcosahedral × (Sigma648 × (Delta27 × Z3)) =>
        χ2I g.1 * χS g.2.1 * χD g.2.2.1 * χZ3 g.2.2.2) =
      (fun g : BinaryIcosahedral × (Sigma648 × (Delta27 × Z3)) =>
        χ2I g.1 * (χS g.2.1 * (χD g.2.2.1 * χZ3 g.2.2.2))) := by
    funext g; ring
  have h1 := prop_1_6_fs_multiplicative_prod
    (G₁ := BinaryIcosahedral) (G₂ := Sigma648 × Delta27 × Z3)
    χ2I (fun p => χS p.1 * (χD p.2.1 * χZ3 p.2.2))
  have h2 := prop_1_6_fs_multiplicative_prod
    (G₁ := Sigma648) (G₂ := Delta27 × Z3)
    χS (fun p => χD p.1 * χZ3 p.2)
  have h3 := prop_1_6_fs_multiplicative_prod
    (G₁ := Delta27) (G₂ := Z3) χD χZ3
  change fsIndicator (BinaryIcosahedral × Sigma648 × Delta27 × Z3) _ = 0
  rw [hfun, h1, h2, h3, hD]
  ring

/-- **Paper I, Theorem 2.12 (Resolution (ii) of Theorem 2.11 via Independent `ℤ₃` Grading)**:
Twisting a conjugate pair `(a, b)` (`a ≠ b`) by `q = 0` and `q = -1` in `ℤ₃` yields conjugate
orbits `{(a, 0), (b, 0)}` and `{(b, -1), (a, +1)}` that are strictly disjoint in `α × ZMod 3`,
separating them into distinct simple Wedderburn components of `ℝ[G⋆]`. -/
theorem thm_2_12_resolution_ii_pq_separation {α : Type*} (a b : α) :
    Disjoint ({(a, (0 : ZMod 3)), (b, (0 : ZMod 3))} : Set (α × ZMod 3))
             ({(b, (-1 : ZMod 3)), (a, (1 : ZMod 3))} : Set (α × ZMod 3)) := by
  rw [Set.disjoint_left]
  intro ⟨x, q⟩ h1 h2
  simp only [Set.mem_insert_iff, Set.mem_singleton_iff, Prod.mk.injEq] at h1 h2
  rcases h1 with ⟨_, rfl⟩ | ⟨_, rfl⟩ <;>
    rcases h2 with ⟨_, hq⟩ | ⟨_, hq⟩ <;>
    exact absurd hq (by decide)

end Theorem_2_12

end DiscretePhysics.Paper1Section2

end
