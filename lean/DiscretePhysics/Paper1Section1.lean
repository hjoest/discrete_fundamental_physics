module

public import DiscretePhysics.FrobeniusTheorem
public import Mathlib.Algebra.MonoidAlgebra.Module
public import Mathlib.Analysis.InnerProductSpace.Basic
public import Mathlib.GroupTheory.Abelianization.Defs
public import Mathlib.GroupTheory.Abelianization.Finite
public import Mathlib.LinearAlgebra.Dimension.Finrank
public import Mathlib.LinearAlgebra.Matrix.GeneralLinearGroup.Defs
public import Mathlib.Order.Cover
public import Mathlib.RepresentationTheory.Maschke
public import Mathlib.RingTheory.SimpleModule.WedderburnArtin

/-!
# Paper I, Section 1: Foundational Kinematic, Algebraic, and Conservation Propositions

This module formalizes Axioms 1.1–1.3 and Propositions 1.4–1.9 of Paper I
(*Discrete Fundamental Physics from a Causal Poset and the Minimal Finite Group $G_\star$*,
`docs/paper.tex`, Section 1):

* **Proposition 1.4** (`prop_1_4_wedderburn_frobenius`): Semisimplicity of `ℝ[G]`
  (Maschke), Artin–Wedderburn decomposition into matrix algebras over finite-dimensional
  real division algebras, Frobenius classification `Dᵢ ≃ₐ[ℝ] ℝ, ℂ, or ℍ`, and the exact
  dimension identity `∑ i, dᵢ² · dim_ℝ(Dᵢ) = |G|`.
* **Proposition 1.5** (`prop_1_5_*`): Frobenius–Schur indicator definition
  `ι(χ) = |G|⁻¹ ∑_{g ∈ G} χ(g²)`, component dimension identity `4 (d/2)² = d²`, and
  exact `{+1, 0}` classification for 1-dimensional complex characters.
* **Proposition 1.6 & Definition 1.2** (`prop_1_6_fs_multiplicative_prod`,
  `prop_1_6_fs_multiplicative_pi`, `def_1_2_real_collapse`): Multiplicativity of the
  Frobenius–Schur indicator on binary and arbitrary finite direct products, real collapse
  `(-1) * (-1) = +1`, and conjugate-pair fusion under tensoring with `ι = 0`.
* **Proposition 1.7** (`prop_1_7_*`): Weyl's unitarity averaging of a Hermitian inner product
  for finite group representations, scalar-phase invariance of degree-`t` projective
  conjugation, `[H, H] ≤ ker(det ∘ ρ)`, automatic `SU(d)` embedding for perfect groups, and
  the abelianization criterion for `SU(d)` embedding.
* **Proposition 1.8** (`prop_1_8_*`): Resolution of the covering-relation triviality trap —
  every fiber is an antichain, `x ⋖_P y → (x, g₁) ⋖_Z (y, g₂)`, equivalence under surjective
  `π_P : Z → P` (non-empty fibers), plus an explicit 3-element counterexample showing that
  without the non-empty fiber hypothesis the converse fails.
* **Proposition 1.9** (`prop_1_9_*`): Abelianization Kirchhoff conservation law (permutation-
  independent conservation in `Gᵃᵇ`), exact balanced fiber count
  `|Gᵃᵇ| · |Kirchhoff(d)| = |G|^(2d)`, and the universal uniform probability upper bound
  `p_joint(d) ≤ 1 / |Gᵃᵇ|` for all `d ≥ 1`.
-/

@[expose] public section

namespace DiscretePhysics.Paper1Section1

open scoped BigOperators MonoidAlgebra

/-! ### Proposition 1.4: Division-Algebra Decomposition of `ℝ[G]` -/

section Proposition_1_4

universe u

variable (G : Type u) [Group G] [Fintype G]

private instance : NeZero (Nat.card G : ℝ) := by
  rw [Nat.card_eq_fintype_card]
  exact ⟨Nat.cast_ne_zero.mpr Fintype.card_ne_zero⟩

/-- **Paper I, Proposition 1.4 (Maschke semisimplicity)**:
For every finite group `G`, the real group algebra `ℝ[G]` is semisimple. -/
theorem prop_1_4_semisimple : IsSemisimpleRing (MonoidAlgebra ℝ G) :=
  inferInstance

/-- **Paper I, Proposition 1.4 (Real Wedderburn–Frobenius Decomposition)**:
For every finite group `G`, `ℝ[G]` is `ℝ`-algebra isomorphic to a finite direct product
`∏ i : Fin n, M_{dᵢ}(Dᵢ)` where each `Dᵢ` is a finite-dimensional real associative division
algebra isomorphic to `ℝ`, `ℂ`, or `Quaternion ℝ` (`ℍ`), and the real dimensions satisfy
`∑ i, dᵢ² * dim_ℝ(Dᵢ) = |G|`. -/
theorem prop_1_4_wedderburn_frobenius :
    ∃ (n : ℕ) (D : Fin n → Type u) (d : Fin n → ℕ)
      (_ : ∀ i, DivisionRing (D i)) (_ : ∀ i, Algebra ℝ (D i))
      (_ : ∀ i, Module.Finite ℝ (D i)),
      (∀ i, NeZero (d i)) ∧
      (∀ i, Nonempty (D i ≃ₐ[ℝ] ℝ) ∨ Nonempty (D i ≃ₐ[ℝ] ℂ) ∨
            Nonempty (D i ≃ₐ[ℝ] Quaternion ℝ)) ∧
      Nonempty (MonoidAlgebra ℝ G ≃ₐ[ℝ] Π i, Matrix (Fin (d i)) (Fin (d i)) (D i)) ∧
      ∑ i : Fin n, (d i) ^ 2 * Module.finrank ℝ (D i) = Fintype.card G := by
  have : IsSemisimpleRing (MonoidAlgebra ℝ G) := prop_1_4_semisimple G
  have : Module.Finite ℝ (MonoidAlgebra ℝ G) :=
    Module.Finite.of_basis (MonoidAlgebra.basis G ℝ)
  obtain ⟨n, D, d, hDiv, hAlg, hFin, hNe, ⟨e⟩⟩ :=
    IsSemisimpleRing.exists_algEquiv_pi_matrix_divisionRing_finite ℝ (MonoidAlgebra ℝ G)
  refine ⟨n, D, d, hDiv, hAlg, hFin, hNe, fun i => frobenius_division_algebra (D i), ⟨e⟩, ?_⟩
  have hdim_lhs : Module.finrank ℝ (MonoidAlgebra ℝ G) = Fintype.card G := by
    rw [Module.finrank_eq_card_basis (MonoidAlgebra.basis G ℝ)]
  have hdim_eq : Module.finrank ℝ (MonoidAlgebra ℝ G) =
      Module.finrank ℝ (Π i : Fin n, Matrix (Fin (d i)) (Fin (d i)) (D i)) :=
    e.toLinearEquiv.finrank_eq
  rw [Module.finrank_pi_fintype] at hdim_eq
  have hterm : ∀ i : Fin n,
      Module.finrank ℝ (Matrix (Fin (d i)) (Fin (d i)) (D i)) =
        (d i) ^ 2 * Module.finrank ℝ (D i) := by
    intro i
    rw [Module.finrank_matrix, Fintype.card_fin, sq]
  simp_rw [hterm] at hdim_eq
  exact hdim_eq.symm.trans hdim_lhs

end Proposition_1_4

/-! ### Proposition 1.5 & Proposition 1.6: Frobenius–Schur Indicator & Multiplicativity -/

section Propositions_1_5_and_1_6

/-- The Frobenius–Schur indicator `ι(χ) = |G|⁻¹ ∑_{g ∈ G} χ(g²)` of a complex class
function `χ : G → ℂ` on a finite group `G` (Paper I, Eq. (3)). -/
noncomputable def fsIndicator (G : Type*) [Group G] [Fintype G] (χ : G → ℂ) : ℂ :=
  (Fintype.card G : ℂ)⁻¹ * ∑ g : G, χ (g ^ 2)

/-- **Paper I, Proposition 1.5 (Component real-dimension arithmetic)**:
The real dimension of a quaternionic block `M_{d/2}(ℍ)` (for even `d`) satisfies
`4 (d/2)² = d²`. -/
theorem prop_1_5_quaternionic_dim_identity {d : ℕ} (hd : Even d) :
    4 * (d / 2) ^ 2 = d ^ 2 := by
  rcases hd with ⟨k, rfl⟩
  have hdiv : (k + k) / 2 = k := by omega
  rw [hdiv]
  ring

/-- **Paper I, Proposition 1.5 (1-dimensional complex characters)**:
For every 1-dimensional complex character `χ : G →* ℂ` of a finite group `G`,
the Frobenius–Schur indicator takes values strictly in `{+1, 0}`, with `ι(χ) = 1`
if and only if `χ(g²) = 1` for all `g ∈ G` (i.e., `χ` is real-valued) and `ι(χ) = 0`
otherwise (complex conjugate pair `χ ≠ χ̄`). -/
theorem prop_1_5_one_dim_character_indicator {G : Type*} [Group G] [Fintype G]
    (χ : G →* ℂ) :
    (fsIndicator G χ = 1 ∧ ∀ g : G, χ (g ^ 2) = 1) ∨
    (fsIndicator G χ = 0 ∧ ∃ g : G, χ (g ^ 2) ≠ 1) := by
  have hcard : (Fintype.card G : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr Fintype.card_ne_zero
  by_cases hall : ∀ g : G, χ (g ^ 2) = 1
  · left
    refine ⟨?_, hall⟩
    simp [fsIndicator, hall, hcard]
  · right
    push Not at hall
    rcases hall with ⟨h, hh⟩
    refine ⟨?_, ⟨h, hh⟩⟩
    have hsum_shift : ∑ g : G, χ ((h * g) ^ 2) = χ (h ^ 2) * ∑ g : G, χ (g ^ 2) := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun g _ => ?_
      simp only [sq, map_mul]
      ring
    have hsum_eq : ∑ g : G, χ ((h * g) ^ 2) = ∑ g : G, χ (g ^ 2) :=
      Fintype.sum_equiv (Equiv.mulLeft h) _ _ (fun _ => rfl)
    have hmul : (1 - χ (h ^ 2)) * ∑ g : G, χ (g ^ 2) = 0 := by
      have : ∑ g : G, χ (g ^ 2) = χ (h ^ 2) * ∑ g : G, χ (g ^ 2) :=
        hsum_eq.symm.trans hsum_shift
      linear_combination this
    have hne : (1 : ℂ) - χ (h ^ 2) ≠ 0 := sub_ne_zero.mpr hh.symm
    have hsum0 : ∑ g : G, χ (g ^ 2) = 0 := (mul_eq_zero.mp hmul).resolve_left hne
    rw [fsIndicator, hsum0, mul_zero]

/-- **Paper I, Proposition 1.6 (Binary Direct Product Multiplicativity)**:
For any finite groups `G₁, G₂` and functions `χ₁ : G₁ → ℂ`, `χ₂ : G₂ → ℂ`,
the Frobenius–Schur indicator of the outer tensor product `χ₁ ⊠ χ₂` factorizes as
`ι(χ₁ ⊠ χ₂) = ι(χ₁) · ι(χ₂)`. -/
theorem prop_1_6_fs_multiplicative_prod
    {G₁ G₂ : Type*} [Group G₁] [Group G₂] [Fintype G₁] [Fintype G₂]
    (χ₁ : G₁ → ℂ) (χ₂ : G₂ → ℂ) :
    fsIndicator (G₁ × G₂) (fun p => χ₁ p.1 * χ₂ p.2) =
      fsIndicator G₁ χ₁ * fsIndicator G₂ χ₂ := by
  unfold fsIndicator
  rw [Fintype.card_prod, Nat.cast_mul, mul_inv, Fintype.sum_prod_type]
  have hsum : (∑ g₁ : G₁, ∑ g₂ : G₂, χ₁ (g₁ ^ 2) * χ₂ (g₂ ^ 2)) =
      (∑ g₁ : G₁, χ₁ (g₁ ^ 2)) * (∑ g₂ : G₂, χ₂ (g₂ ^ 2)) := by
    rw [Finset.sum_mul]
    refine Finset.sum_congr rfl fun g₁ _ => ?_
    rw [Finset.mul_sum]
  simp only [Prod.pow_fst, Prod.pow_snd]
  rw [hsum]
  ring

/-- **Paper I, Proposition 1.6 (k-Fold Direct Product Multiplicativity)**:
For any finite family of finite groups `G j` (`j : κ`), the Frobenius–Schur indicator
of the `k`-fold outer tensor product `⊠_j χ_j` is multiplicative:
`ι(⊠_j χ_j) = ∏_j ι(χ_j)`. -/
theorem prop_1_6_fs_multiplicative_pi
    {κ : Type*} [Fintype κ] [DecidableEq κ]
    {G : κ → Type*} [∀ j, Group (G j)] [∀ j, Fintype (G j)]
    (χ : ∀ j, G j → ℂ) :
    fsIndicator (∀ j, G j) (fun g => ∏ j, χ j (g j)) =
      ∏ j, fsIndicator (G j) (χ j) := by
  unfold fsIndicator
  rw [Fintype.card_pi, Nat.cast_prod, Finset.prod_mul_distrib, ← Finset.prod_inv_distrib]
  congr 1
  have hpow : ∀ g : (∀ j, G j), (∏ j, χ j ((g ^ 2) j)) = ∏ j, χ j ((g j) ^ 2) := by
    intro g
    refine Finset.prod_congr rfl fun j _ => ?_
    simp [Pi.pow_apply]
  simp_rw [hpow]
  exact (Fintype.prod_sum (fun j (g : G j) => χ j (g ^ 2))).symm

/-- **Paper I, Proposition 1.6 (Degree Multiplicativity)**:
The degree `(⊠_j χ_j)(1)` of an outer tensor product equals `∏_j χ_j(1)`. -/
theorem prop_1_6_degree_multiplicative
    {κ : Type*} [Fintype κ]
    {G : κ → Type*} [∀ j, Group (G j)]
    (χ : ∀ j, G j → ℂ) :
    (∏ j, χ j ((1 : ∀ j, G j) j)) = ∏ j, χ j 1 :=
  rfl

/-- **Paper I, Definition 1.2 (Real Collapse)**:
The outer tensor product of two quaternionic representations (`ι = -1`) is real (`ι = +1`). -/
theorem def_1_2_real_collapse
    {G₁ G₂ : Type*} [Group G₁] [Group G₂] [Fintype G₁] [Fintype G₂]
    {χ₁ : G₁ → ℂ} {χ₂ : G₂ → ℂ}
    (h₁ : fsIndicator G₁ χ₁ = -1) (h₂ : fsIndicator G₂ χ₂ = -1) :
    fsIndicator (G₁ × G₂) (fun p => χ₁ p.1 * χ₂ p.2) = 1 := by
  rw [prop_1_6_fs_multiplicative_prod, h₁, h₂]
  norm_num

/-- **Paper I, Section 1 (Conjugate-Pair Fusion under Tensoring)**:
Tensoring any representation with a complex representation (`ι = 0`) yields `ι = 0`. -/
theorem prop_1_6_conjugate_pair_fusion_tensor
    {G₁ G₂ : Type*} [Group G₁] [Group G₂] [Fintype G₁] [Fintype G₂]
    (χ₁ : G₁ → ℂ) {χ₂ : G₂ → ℂ}
    (h₂ : fsIndicator G₂ χ₂ = 0) :
    fsIndicator (G₁ × G₂) (fun p => χ₁ p.1 * χ₂ p.2) = 0 := by
  rw [prop_1_6_fs_multiplicative_prod, h₂, mul_zero]

end Propositions_1_5_and_1_6

/-! ### Proposition 1.7: Unitary Embedding and Unimodularity Criterion -/

section Proposition_1_7

/-- Weyl-averaged Hermitian inner product on a complex inner product space `V`
with respect to a representation `ρ : H →* End_ℂ(V)` of a finite group `H`. -/
noncomputable def weylInner {H V : Type*} [Group H] [Fintype H]
    [NormedAddCommGroup V] [InnerProductSpace ℂ V]
    (ρ : H →* (V →ₗ[ℂ] V)) (u v : V) : ℂ :=
  (Fintype.card H : ℂ)⁻¹ * ∑ h : H, inner ℂ (ρ h u) (ρ h v)

/-- **Paper I, Proposition 1.7 (Weyl Unitarity Averaging — H-invariance)**:
The Weyl-averaged inner product is strictly `H`-invariant. -/
theorem prop_1_7_weyl_invariant {H V : Type*} [Group H] [Fintype H]
    [NormedAddCommGroup V] [InnerProductSpace ℂ V]
    (ρ : H →* (V →ₗ[ℂ] V)) (g : H) (u v : V) :
    weylInner ρ (ρ g u) (ρ g v) = weylInner ρ u v := by
  unfold weylInner
  congr 1
  have hstep : ∀ h : H, inner ℂ (ρ h (ρ g u)) (ρ h (ρ g v)) =
      inner ℂ (ρ (h * g) u) (ρ (h * g) v) := by
    intro h
    simp [map_mul]
  simp_rw [hstep]
  exact Fintype.sum_equiv (Equiv.mulRight g) _ _ (fun _ => rfl)

/-- **Paper I, Proposition 1.7 (Weyl Unitarity Averaging — Conjugate Symmetry)**:
The Weyl-averaged inner product is Hermitian (conjugate-symmetric). -/
theorem prop_1_7_weyl_conj_symm {H V : Type*} [Group H] [Fintype H]
    [NormedAddCommGroup V] [InnerProductSpace ℂ V]
    (ρ : H →* (V →ₗ[ℂ] V)) (u v : V) :
    star (weylInner ρ u v) = weylInner ρ v u := by
  unfold weylInner
  rw [Complex.star_def, map_mul, map_sum]
  have hreal : starRingEnd ℂ ((Fintype.card H : ℂ)⁻¹) = (Fintype.card H : ℂ)⁻¹ := by
    simp
  rw [hreal]
  congr 1
  refine Finset.sum_congr rfl fun h _ => ?_
  exact inner_conj_symm (ρ h v) (ρ h u)

/-- **Paper I, Proposition 1.7 (Weyl Unitarity Averaging — Positive-Definiteness)**:
For every nonzero vector `u ≠ 0`, `(weylInner ρ u u).re > 0`. -/
theorem prop_1_7_weyl_pos_def {H V : Type*} [Group H] [Fintype H]
    [NormedAddCommGroup V] [InnerProductSpace ℂ V]
    (ρ : H →* (V →ₗ[ℂ] V)) {u : V} (hu : u ≠ 0) :
    0 < (weylInner ρ u u).re := by
  unfold weylInner
  have hcard_pos : (0 : ℝ) < (Fintype.card H : ℝ) := Nat.cast_pos.mpr Fintype.card_pos
  have hre : ((Fintype.card H : ℂ)⁻¹ * ∑ h : H, inner ℂ (ρ h u) (ρ h u)).re =
      (Fintype.card H : ℝ)⁻¹ * ∑ h : H, ‖ρ h u‖ ^ 2 := by
    have hinv : ((Fintype.card H : ℂ)⁻¹ : ℂ) = (((Fintype.card H : ℝ)⁻¹ : ℝ) : ℂ) := by
      simp
    rw [hinv, Complex.re_ofReal_mul, Complex.re_sum]
    congr 1
    refine Finset.sum_congr rfl fun h _ => ?_
    exact inner_self_eq_norm_sq (𝕜 := ℂ) (ρ h u)
  rw [hre]
  apply mul_pos (inv_pos.mpr hcard_pos)
  have h1_pos : 0 < ‖ρ 1 u‖ ^ 2 := by
    rw [map_one]
    exact sq_pos_of_pos (norm_pos_iff.mpr hu)
  have hsum_ge : ‖ρ 1 u‖ ^ 2 ≤ ∑ h : H, ‖ρ h u‖ ^ 2 :=
    Finset.single_le_sum (fun h _ => sq_nonneg ‖ρ h u‖) (Finset.mem_univ (1 : H))
  exact lt_of_lt_of_le h1_pos hsum_ge

/-- **Paper I, Proposition 1.7(1) (Scalar-Phase Invariance of Degree-`t` Projective Conjugation)**:
For any unit scalar phase `z ∈ U(1)` (`z * star z = 1`) and any tensor degree `t : ℕ`,
multiplying an operator `U` by `z` leaves the degree-`t` tensor conjugation
`(z^t • A) * X * ((star z)^t • B)` invariant. -/
theorem prop_1_7_part1_scalar_phase_invariance
    {n : ℕ} (z : ℂ) (hz : z * star z = 1) (t : ℕ)
    (A X B : Matrix (Fin n) (Fin n) ℂ) :
    (z ^ t • A) * X * ((star z) ^ t • B) = A * X * B := by
  rw [Matrix.smul_mul, Matrix.smul_mul, Matrix.mul_smul, smul_smul, ← mul_pow,
    hz, one_pow, one_smul]

/-- **Paper I, Proposition 1.7(2) (Commutator Subgroup in `ker(det ∘ ρ)`)**:
For any complex matrix representation `ρ : H →* GL(d, ℂ)` of a group `H`,
the derived subgroup `[H, H]` lies inside `ker(det ∘ ρ)`. -/
theorem prop_1_7_part2_commutator_in_ker_det
    {H : Type*} [Group H] {d : ℕ}
    (ρ : H →* Matrix.GeneralLinearGroup (Fin d) ℂ) :
    commutator H ≤ (Matrix.GeneralLinearGroup.det.comp ρ).ker :=
  Group.Abelianization.commutator_le_ker (Matrix.GeneralLinearGroup.det.comp ρ)

/-- **Paper I, Proposition 1.7(2) (Perfect Groups Embed Automatically into `SL(d, ℂ)` / `SU(d)`)**:
If `H` is perfect (`[H, H] = H`), then `det(ρ(h)) = 1` for every `h ∈ H`. -/
theorem prop_1_7_part2_perfect_imp_det_one
    {H : Type*} [Group H] {d : ℕ}
    (hperf : commutator H = ⊤)
    (ρ : H →* Matrix.GeneralLinearGroup (Fin d) ℂ) (h : H) :
    (ρ h : Matrix (Fin d) (Fin d) ℂ).det = 1 := by
  have hmem : h ∈ (Matrix.GeneralLinearGroup.det.comp ρ).ker := by
    have hle := prop_1_7_part2_commutator_in_ker_det ρ
    rw [hperf] at hle
    exact hle trivial
  have hunit : Matrix.GeneralLinearGroup.det (ρ h) = 1 := hmem
  exact congrArg Units.val hunit

/-- **Paper I, Proposition 1.7(2) (Abelianization Criterion for Unimodularity)**:
A general representation `ρ : H →* GL(d, ℂ)` satisfies `det(ρ(h)) = 1` for all `h ∈ H`
if and only if the induced determinant character on the abelianization `Hᵃᵇ` is trivial. -/
theorem prop_1_7_part2_det_one_iff_abelianization
    {H : Type*} [Group H] {d : ℕ}
    (ρ : H →* Matrix.GeneralLinearGroup (Fin d) ℂ) :
    (∀ h : H, (ρ h : Matrix (Fin d) (Fin d) ℂ).det = 1) ↔
      Group.Abelianization.lift (Matrix.GeneralLinearGroup.det.comp ρ) = 1 := by
  constructor
  · intro hall
    apply Group.Abelianization.hom_ext
    apply MonoidHom.ext
    intro h
    simp only [MonoidHom.comp_apply, Group.Abelianization.lift_apply_of, MonoidHom.one_apply]
    exact Units.ext (hall h)
  · intro htriv h
    have h1 : Group.Abelianization.lift (Matrix.GeneralLinearGroup.det.comp ρ)
        (Group.Abelianization.of h) = 1 := by
      rw [htriv]; rfl
    rw [Group.Abelianization.lift_apply_of] at h1
    exact congrArg Units.val h1

end Proposition_1_7

/-! ### Proposition 1.8: Resolution of the Covering-Relation Triviality Trap -/

section Proposition_1_8

/-- Strict order on `Z ⊆ P × G` induced by `P` (Paper I, Axiom 1.3, Eq. (1)). -/
def InducedLT {P G : Type*} [PartialOrder P] {Z : Set (P × G)} (a b : Z) : Prop :=
  a.1.1 < b.1.1

/-- Covering relation on `Z ⊆ P × G` with respect to `InducedLT`. -/
def InducedCovBy {P G : Type*} [PartialOrder P] {Z : Set (P × G)} (a b : Z) : Prop :=
  InducedLT a b ∧ ∀ w : Z, ¬(InducedLT a w ∧ InducedLT w b)

/-- **Paper I, Proposition 1.8 (Fiber Antichain Property)**:
Every fiber `Z_x = π_P⁻¹(x)` is an antichain under the induced strict order `<_Z`. -/
theorem prop_1_8_fiber_antichain {P G : Type*} [PartialOrder P] {Z : Set (P × G)}
    {a b : Z} (hfiber : a.1.1 = b.1.1) : ¬ InducedLT a b := by
  unfold InducedLT
  rw [hfiber]
  exact lt_irrefl _

/-- **Paper I, Proposition 1.8 (Forward Covering Implication)**:
If `x ⋖_P y` in the base poset `P`, then `(x, g₁) ⋖_Z (y, g₂)` in `Z` for all
`(x, g₁), (y, g₂) ∈ Z` (without requiring surjectivity of `π_P`). -/
theorem prop_1_8_covby_of_base_covby {P G : Type*} [PartialOrder P] {Z : Set (P × G)}
    {a b : Z} (hcov : a.1.1 ⋖ b.1.1) : InducedCovBy a b := by
  refine ⟨hcov.1, ?_⟩
  intro w ⟨haw, hwb⟩
  exact hcov.2 haw hwb

/-- **Paper I, Proposition 1.8 (Full Covering Equivalence under Non-Empty Fibers)**:
Assuming every base event `p ∈ P` has a non-empty fiber in `Z` (i.e., `π_P : Z → P` is
surjective), `(x, g₁) ⋖_Z (y, g₂)` holds if and only if `x ⋖_P y`. -/
theorem prop_1_8_covby_iff_of_surjective {P G : Type*} [PartialOrder P] {Z : Set (P × G)}
    (hsurj : ∀ p : P, ∃ g : G, (p, g) ∈ Z) (a b : Z) :
    InducedCovBy a b ↔ a.1.1 ⋖ b.1.1 := by
  constructor
  · intro ⟨hlt, hno⟩
    refine ⟨hlt, ?_⟩
    intro w haw hwb
    obtain ⟨g, hg⟩ := hsurj w
    exact hno ⟨(w, g), hg⟩ ⟨haw, hwb⟩
  · exact prop_1_8_covby_of_base_covby

/-- **Counterexample without Non-Empty Fibers (Formal Scrutiny Finding)**:
If `Z ⊆ P × G` omits the fiber of an intermediate event (`1 ∈ Fin 3`), then `(0, ()) ⋖_Z (2, ())`
holds in `Z` even though `0` is NOT covered by `2` in `P = Fin 3`. Thus the surjectivity /
non-empty-fiber hypothesis in `prop_1_8_covby_iff_of_surjective` is strictly necessary for the
reverse direction of Proposition 1.8. -/
theorem prop_1_8_counterexample_without_surjectivity :
    let Z : Set (Fin 3 × Unit) := { p | p.1 = 0 ∨ p.1 = 2 }
    let a : Z := ⟨(0, ()), Or.inl rfl⟩
    let b : Z := ⟨(2, ()), Or.inr rfl⟩
    InducedCovBy a b ∧ ¬ (a.1.1 ⋖ b.1.1) := by
  intro Z a b
  refine ⟨⟨show (0 : Fin 3) < 2 by decide, ?_⟩, ?_⟩
  · intro w ⟨haw, hwb⟩
    rcases w.2 with h0 | h2
    · change (0 : Fin 3) < w.1.1 at haw
      rw [h0] at haw
      exact lt_irrefl _ haw
    · change w.1.1 < (2 : Fin 3) at hwb
      rw [h2] at hwb
      exact lt_irrefl _ hwb
  · intro hcov
    exact hcov.2 (by decide : (0 : Fin 3) < 1) (by decide : (1 : Fin 3) < 2)

end Proposition_1_8

/-! ### Proposition 1.9: Abelianization Kirchhoff Conservation Law -/

section Proposition_1_9

/-- Link holonomy `h(x, y) = π_G(x)⁻¹ π_G(y)` (Paper I, Axiom 1.3). -/
def linkHolonomy {P G : Type*} [Group G] (x y : P × G) : G :=
  x.2⁻¹ * y.2

/-- Local ordered product conservation law at a vertex with `m` incoming and `n` outgoing
link holonomies (Paper I, Axiom 1.3, Eq. (2)). -/
def LocalOrderedProductConserved {G : Type*} [Group G] {m n : ℕ}
    (u : Fin m → G) (v : Fin n → G) : Prop :=
  ∃ (σ : Equiv.Perm (Fin m)) (τ : Equiv.Perm (Fin n)),
    (List.ofFn (fun i => u (σ i))).prod = (List.ofFn (fun j => v (τ j))).prod

private lemma map_list_ofFn_prod_comm {G A : Type*} [Monoid G] [CommMonoid A]
    (φ : G →* A) {m : ℕ} (f : Fin m → G) :
    φ (List.ofFn f).prod = ∏ i : Fin m, φ (f i) := by
  rw [map_list_prod, List.map_ofFn]
  induction m with
  | zero => simp
  | succ k ih =>
    rw [List.ofFn_succ, List.prod_cons, Fin.prod_univ_succ]
    congr 1
    exact ih (fun i => f i.succ)

/-- **Paper I, Proposition 1.9 (Abelianization Kirchhoff Conservation Law)**:
At every vertex satisfying the local ordered product conservation law in `G`,
projecting via `φ = Group.Abelianization.of : G → Gᵃᵇ` yields the permutation-independent
Kirchhoff conservation law `∏ i, φ(u_i) = ∏ j, φ(v_j)` in `Gᵃᵇ`. -/
theorem prop_1_9_kirchhoff_conservation {G : Type*} [Group G] {m n : ℕ}
    {u : Fin m → G} {v : Fin n → G}
    (hcons : LocalOrderedProductConserved u v) :
    (∏ i : Fin m, Group.Abelianization.of (u i)) = ∏ j : Fin n, Group.Abelianization.of (v j) := by
  rcases hcons with ⟨σ, τ, heq⟩
  have h1 : Group.Abelianization.of (List.ofFn (fun i => u (σ i))).prod =
      Group.Abelianization.of (List.ofFn (fun j => v (τ j))).prod :=
    congrArg Group.Abelianization.of heq
  rw [map_list_ofFn_prod_comm Group.Abelianization.of,
    map_list_ofFn_prod_comm Group.Abelianization.of] at h1
  have hl : (∏ i : Fin m, Group.Abelianization.of (u (σ i))) =
      ∏ i : Fin m, Group.Abelianization.of (u i) :=
    Fintype.prod_equiv σ _ _ (fun _ => rfl)
  have hr : (∏ j : Fin n, Group.Abelianization.of (v (τ j))) =
      ∏ j : Fin n, Group.Abelianization.of (v j) :=
    Fintype.prod_equiv τ _ _ (fun _ => rfl)
  rw [← hl, ← hr]
  exact h1

/-- Every fiber of `Group.Abelianization.of : G → Gᵃᵇ` has exact cardinality `|G| / |Gᵃᵇ|`,
expressed without division as `|Gᵃᵇ| · |{g ∈ G | φ(g) = a}| = |G|`. -/
private lemma card_abelianization_fiber {G : Type*} [Group G] [Fintype G]
    [DecidableEq (Group.Abelianization G)] [Fintype (Group.Abelianization G)]
    (a : Group.Abelianization G) :
    Fintype.card (Group.Abelianization G) *
      (Finset.univ.filter (fun g : G => Group.Abelianization.of g = a)).card = Fintype.card G := by
  obtain ⟨g₀, rfl⟩ := Group.Abelianization.surjective_of G a
  have hbij : ∀ x : Group.Abelianization G,
      (Finset.univ.filter (fun g : G => Group.Abelianization.of g = x)).card =
      (Finset.univ.filter (fun g : G => Group.Abelianization.of g =
        Group.Abelianization.of g₀)).card := by
    intro x
    obtain ⟨h, rfl⟩ := Group.Abelianization.surjective_of G x
    refine Finset.card_bij (fun g _ => g₀ * h⁻¹ * g) ?_ ?_ ?_
    · intro g hg
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hg ⊢
      rw [map_mul, map_mul, map_inv, hg, inv_mul_cancel_right]
    · intro g₁ _ g₂ _ heq
      exact mul_left_cancel heq
    · intro g hg
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hg
      refine ⟨h * g₀⁻¹ * g, ?_, ?_⟩
      · simp only [Finset.mem_filter, Finset.mem_univ, true_and]
        rw [map_mul, map_mul, map_inv, hg, inv_mul_cancel_right]
      · group
  have hsum : ∑ x : Group.Abelianization G,
      (Finset.univ.filter (fun g : G => Group.Abelianization.of g = x)).card = Fintype.card G := by
    classical
    rw [← Finset.card_biUnion]
    · congr 1
      ext g
      simp
    · intro x _ y _ hxy
      change Disjoint _ _
      rw [Finset.disjoint_left]
      intro g hgx hgy
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hgx hgy
      exact hxy (hgx.symm.trans hgy)
  simp_rw [hbij] at hsum
  rw [Finset.sum_const, Finset.card_univ, smul_eq_mul] at hsum
  exact hsum

/-- **Paper I, Proposition 1.9 (Exact Kirchhoff Counting Identity for Balanced Degree `d ≥ 1`)**:
For every finite group `G` and every balanced coordination degree `d ≥ 1`, the set of
pairs `(u, v) ∈ Gᵈ × Gᵈ` satisfying the abelianized Kirchhoff conservation law has exact
cardinality satisfying `|Gᵃᵇ| · |S_Kirchhoff(d)| = |G|^(2d)`. -/
theorem prop_1_9_kirchhoff_exact_count {G : Type*} [Group G] [Fintype G]
    [DecidableEq (Group.Abelianization G)] [Fintype (Group.Abelianization G)]
    {d : ℕ} (hd : 1 ≤ d) :
    Fintype.card (Group.Abelianization G) *
      (Finset.univ.filter (fun p : (Fin d → G) × (Fin d → G) =>
        (∏ i : Fin d, Group.Abelianization.of (p.1 i)) =
        ∏ j : Fin d, Group.Abelianization.of (p.2 j))).card =
    (Fintype.card G) ^ (2 * d) := by
  obtain ⟨k, rfl⟩ : ∃ k : ℕ, d = k + 1 := ⟨d - 1, by omega⟩
  let splitEquiv :
      ((Fin (k + 1) → G) × (Fin (k + 1) → G)) ≃
      ((Fin (k + 1) → G) × (Fin k → G)) × G :=
    { toFun := fun p => ((p.1, fun i => p.2 i.succ), p.2 0)
      invFun := fun q => (q.1.1, Fin.cons q.2 q.1.2)
      left_inv := fun ⟨u, v⟩ => by
        ext i
        · rfl
        · refine Fin.cases ?_ ?_ i
          · simp
          · intro j; simp
      right_inv := fun ⟨⟨u, vTail⟩, v0⟩ => by
        ext i
        · rfl
        · simp
        · simp }
  let S := Finset.univ.filter (fun p : (Fin (k + 1) → G) × (Fin (k + 1) → G) =>
    (∏ i : Fin (k + 1), Group.Abelianization.of (p.1 i)) =
    ∏ j : Fin (k + 1), Group.Abelianization.of (p.2 j))
  let target : ((Fin (k + 1) → G) × (Fin k → G)) → Group.Abelianization G := fun q =>
    (∏ i : Fin (k + 1), Group.Abelianization.of (q.1 i)) *
    (∏ j : Fin k, Group.Abelianization.of (q.2 j))⁻¹
  let S' := Finset.univ.filter (fun r : ((Fin (k + 1) → G) × (Fin k → G)) × G =>
    Group.Abelianization.of r.2 = target r.1)
  have hcard_eq : S.card = S'.card := by
    refine Finset.card_bij (fun p _ => splitEquiv p) ?_ ?_ ?_
    · intro ⟨u, v⟩ hp
      simp only [S, S', Finset.mem_filter, Finset.mem_univ, true_and, splitEquiv,
        Equiv.coe_fn_mk, target] at hp ⊢
      rw [Fin.prod_univ_succ (f := fun j => Group.Abelianization.of (v j))] at hp
      exact eq_mul_inv_of_mul_eq hp.symm
    · intro p₁ _ p₂ _ h
      exact splitEquiv.injective h
    · intro ⟨⟨u, vTail⟩, v0⟩ hr
      refine ⟨splitEquiv.symm ((u, vTail), v0), ?_, splitEquiv.apply_symm_apply _⟩
      simp only [S, S', Finset.mem_filter, Finset.mem_univ, true_and, splitEquiv,
        Equiv.coe_fn_symm_mk, target] at hr ⊢
      rw [Fin.prod_univ_succ (f := fun j => Group.Abelianization.of (Fin.cons v0 vTail j))]
      simp only [Fin.cons_zero, Fin.cons_succ]
      exact (eq_mul_inv_iff_mul_eq.mp hr).symm
  have hS'_card : S'.card =
      ∑ q : (Fin (k + 1) → G) × (Fin k → G),
        (Finset.univ.filter (fun g : G => Group.Abelianization.of g = target q)).card := by
    have hprod : S' = (Finset.univ.sigma (fun q : (Fin (k + 1) → G) × (Fin k → G) =>
        Finset.univ.filter (fun g : G => Group.Abelianization.of g = target q))).map
        ⟨fun s => (s.1, s.2), fun a b h => by
          cases a; cases b; simp only [Prod.mk.injEq] at h; rcases h with ⟨rfl, rfl⟩; rfl⟩ := by
      ext ⟨q, g⟩
      simp only [S', Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_map,
        Finset.mem_sigma, Sigma.exists]
      constructor
      · intro hg
        exact ⟨q, g, hg, rfl⟩
      · rintro ⟨q', g', hg', heq⟩
        rcases Prod.mk.inj heq with ⟨rfl, rfl⟩
        exact hg'
    rw [hprod, Finset.card_map, Finset.card_sigma]
  rw [hcard_eq, hS'_card, Finset.mul_sum]
  simp_rw [card_abelianization_fiber]
  rw [Finset.sum_const, Finset.card_univ, smul_eq_mul, Fintype.card_prod,
    Fintype.card_fun, Fintype.card_fun, Fintype.card_fin, Fintype.card_fin]
  ring

/-- **Paper I, Proposition 1.9 (Universal Abelianization Upper Bound on `p_joint(d)`)**:
For every finite group `G` and every balanced coordination degree `d ≥ 1`, the exact
probability `p_joint(d)` that an independent uniform pair `(u, v) ∈ Gᵈ × Gᵈ` satisfies
the local ordered product conservation law obeys `p_joint(d) ≤ 1 / |Gᵃᵇ|`. -/
theorem prop_1_9_joint_probability_bound {G : Type*} [Group G] [Fintype G]
    [DecidableEq (Group.Abelianization G)] [Fintype (Group.Abelianization G)]
    {d : ℕ}
    [DecidablePred (fun p : (Fin d → G) × (Fin d → G) => LocalOrderedProductConserved p.1 p.2)]
    (hd : 1 ≤ d) :
    ((Finset.univ.filter (fun p : (Fin d → G) × (Fin d → G) =>
        LocalOrderedProductConserved p.1 p.2)).card : ℚ) /
      ((Fintype.card G : ℚ) ^ (2 * d)) ≤
    1 / (Fintype.card (Group.Abelianization G) : ℚ) := by
  let C := Finset.univ.filter (fun p : (Fin d → G) × (Fin d → G) =>
    LocalOrderedProductConserved p.1 p.2)
  let S := Finset.univ.filter (fun p : (Fin d → G) × (Fin d → G) =>
    (∏ i : Fin d, Group.Abelianization.of (p.1 i)) =
    ∏ j : Fin d, Group.Abelianization.of (p.2 j))
  have hsub : C ⊆ S := by
    intro p hp
    simp only [C, S, Finset.mem_filter, Finset.mem_univ, true_and] at hp ⊢
    exact prop_1_9_kirchhoff_conservation hp
  have hle_nat : Fintype.card (Group.Abelianization G) * C.card ≤ (Fintype.card G) ^ (2 * d) := by
    calc
      Fintype.card (Group.Abelianization G) * C.card
          ≤ Fintype.card (Group.Abelianization G) * S.card :=
        Nat.mul_le_mul_left _ (Finset.card_le_card hsub)
      _ = (Fintype.card G) ^ (2 * d) := prop_1_9_kirchhoff_exact_count hd
  have hle_q : ((Fintype.card (Group.Abelianization G) : ℚ) * (C.card : ℚ)) ≤
      ((Fintype.card G : ℚ) ^ (2 * d)) := by
    exact_mod_cast hle_nat
  have hG_pos : (0 : ℚ) < (Fintype.card G : ℚ) ^ (2 * d) :=
    pow_pos (Nat.cast_pos.mpr Fintype.card_pos) _
  have hab_pos : (0 : ℚ) < (Fintype.card (Group.Abelianization G) : ℚ) :=
    Nat.cast_pos.mpr Fintype.card_pos
  change (C.card : ℚ) / ((Fintype.card G : ℚ) ^ (2 * d)) ≤
    1 / (Fintype.card (Group.Abelianization G) : ℚ)
  rw [div_le_div_iff₀ hG_pos hab_pos]
  linarith

end Proposition_1_9

end DiscretePhysics.Paper1Section1

end
