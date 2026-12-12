module

public import Mathlib.Algebra.Field.ZMod
public import Mathlib.Data.ZMod.Basic
public import Mathlib.GroupTheory.Abelianization.Defs
public import Mathlib.GroupTheory.OrderOfElement
public import Mathlib.GroupTheory.SemidirectProduct
public import Mathlib.GroupTheory.Solvable
public import Mathlib.GroupTheory.SpecificGroups.Cyclic
public import Mathlib.LinearAlgebra.Matrix.SpecialLinearGroup
public import Mathlib.LinearAlgebra.Matrix.Trace
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.LinearCombination

/-!
# Concrete Finite Unitary-Design Groups of Paper I, Section 2

This module constructs the concrete finite groups appearing in Paper I, Section 2
(`docs/paper.tex`, Propositions 2.3–2.6 and Theorems 2.5–2.12) and proves their
exact structural properties with zero `sorry`s:

* `Z3`: cyclic group of order `3`.
* `T7`: non-abelian Frobenius group `ℤ₇ ⋊ ℤ₃` of order `21` (centerless, `|T7ᵃᵇ| = 3`).
* `M27`: non-abelian group `ℤ₉ ⋊ ℤ₃` of order `27` and exponent `9` (non-uniform orders `3` and `9`,
  blocking transitive outer automorphism action on `M27 / Z(M27) \ {1}`).
* `Delta27`: extraspecial Weyl–Heisenberg group `Heis₃(𝔽₃)` of order `27` and uniform prime
  exponent `3`, with `Z(Delta27) = [Delta27, Delta27] ≅ ℤ₃` and `|Delta27 / Z(Delta27)| = 9`.
* `BinaryTetrahedral` (`SL(2, 𝔽₃)`): order `24`, solvable (`Q₈ ◁ 2T`, index `3`), acting
  transitively by automorphisms on `Delta27 / Z(Delta27) \ {1}` while fixing `Z(Delta27)`.
* `Sigma648`: Clifford normalizer `Delta27 ⋊ SL(2, 𝔽₃)` of order `648`, solvable.
* `BinaryIcosahedral` (`SL(2, 𝔽₅)`): order `120`, perfect (`commutator = ⊤`), non-solvable,
  trivial abelianization.
* `G3` (`2I × Σ(216×3) × Δ(27)`, order `2,099,520`) and `Gstar`
  (`2I × Σ(216×3) × Δ(27) × ℤ₃`, order `6,298,560`).
-/

@[expose] public section

namespace DiscretePhysics.FiniteDesignGroups

open Matrix
open scoped commutatorElement

instance : Fact (Nat.Prime 3) := ⟨by decide⟩
instance : Fact (Nat.Prime 5) := ⟨by decide⟩

private lemma sl2_det_eq {F : Type*} [CommRing F] (M : Matrix.SpecialLinearGroup (Fin 2) F) :
    M.1 0 0 * M.1 1 1 - M.1 0 1 * M.1 1 0 = 1 := by
  rw [← Matrix.det_fin_two]
  exact M.2

/-! ### 1. Exact Cardinality of `SL(2, F)` over any Finite Field `F` -/

/-- For any finite field `F` of order `q`, `|SL(2, F)| = q * (q^2 - 1)`. -/
theorem card_SL2_finfield (F : Type*) [Field F] [Fintype F] [DecidableEq F] :
    Fintype.card (Matrix.SpecialLinearGroup (Fin 2) F) =
      Fintype.card F * (Fintype.card F ^ 2 - 1) := by
  let NonzeroVec := { v : F × F // v ≠ (0, 0) }
  let e : Matrix.SpecialLinearGroup (Fin 2) F ≃ NonzeroVec × F :=
    { toFun := fun M =>
        let a := M.1 0 0
        let b := M.1 0 1
        let c := M.1 1 0
        let d := M.1 1 1
        have hne : (a, c) ≠ (0, 0) := by
          intro h
          have ha : a = 0 := congrArg Prod.fst h
          have hc : c = 0 := congrArg Prod.snd h
          have hdet : a * d - b * c = 1 := sl2_det_eq M
          rw [ha, hc] at hdet
          norm_num at hdet
        (⟨(a, c), hne⟩, if a ≠ 0 then b else d)
      invFun := fun ⟨⟨(a, c), hne⟩, t⟩ =>
        if ha : a ≠ 0 then
          ⟨!![a, t; c, a⁻¹ * (1 + t * c)], by
            rw [Matrix.det_fin_two_of]
            field_simp [ha]
            ring⟩
        else
          have hc : c ≠ 0 := by
            intro hc0
            exact hne (Prod.ext (not_not.mp ha) hc0)
          ⟨!![0, -c⁻¹; c, t], by
            rw [Matrix.det_fin_two_of]
            field_simp [hc]
            ring⟩
      left_inv := fun M => by
        dsimp only
        have hdet : M.1 0 0 * M.1 1 1 - M.1 0 1 * M.1 1 0 = 1 := sl2_det_eq M
        by_cases ha : M.1 0 0 = 0
        · have hne : ¬ (M.1 0 0 ≠ 0) := not_not.mpr ha
          have hbc : M.1 0 1 * M.1 1 0 = -1 := by
            rw [ha, zero_mul, zero_sub] at hdet
            exact neg_eq_iff_eq_neg.mp hdet
          have hc : M.1 1 0 ≠ 0 := by
            intro hc0
            rw [hc0, mul_zero] at hbc
            exact one_ne_zero (neg_eq_zero.mp hbc.symm)
          apply Subtype.ext
          ext i j
          simp only [ha, ne_eq, not_true_eq_false, ↓reduceDIte, ↓reduceIte]
          fin_cases i <;> fin_cases j <;> simp
          · exact ha.symm
          · calc
              -(M.1 1 0)⁻¹ = (-1) * (M.1 1 0)⁻¹ := by ring
              _ = (M.1 0 1 * M.1 1 0) * (M.1 1 0)⁻¹ := by rw [hbc]
              _ = M.1 0 1 := mul_inv_cancel_right₀ hc _
        · apply Subtype.ext
          ext i j
          simp only [ha, ne_eq, not_false_eq_true, ↓reduceDIte, ↓reduceIte]
          fin_cases i <;> fin_cases j <;> simp
          have hmul : M.1 0 0 * M.1 1 1 = 1 + M.1 0 1 * M.1 1 0 := eq_add_of_sub_eq hdet
          calc
            (M.1 0 0)⁻¹ * (1 + M.1 0 1 * M.1 1 0)
                = (M.1 0 0)⁻¹ * (M.1 0 0 * M.1 1 1) := by rw [hmul]
            _ = M.1 1 1 := inv_mul_cancel_left₀ ha _
      right_inv := fun ⟨⟨(a, c), hne⟩, t⟩ => by
        by_cases ha : a ≠ 0
        · apply Prod.ext
          · apply Subtype.ext
            simp [ha]
          · simp [ha]
        · have ha0 : a = 0 := not_not.mp ha
          apply Prod.ext
          · apply Subtype.ext
            simp [ha0]
          · simp [ha] }
  rw [Fintype.card_congr e, Fintype.card_prod]
  have hnz : Fintype.card NonzeroVec = Fintype.card F ^ 2 - 1 := by
    have hcard := Fintype.card_subtype_compl (fun v : F × F => v = (0, 0))
    simp [NonzeroVec, Fintype.card_prod, sq] at hcard ⊢
  rw [hnz, mul_comm]

/-! ### 2. Cyclic Group `ℤ₃` -/

/-- The cyclic group `ℤ₃` written multiplicatively. -/
abbrev Z3 := Multiplicative (ZMod 3)

theorem card_Z3 : Fintype.card Z3 = 3 := by
  simp [Z3]

/-! ### 3. Frobenius Group `T₇ = ℤ₇ ⋊ ℤ₃` (Order 21) -/

/-- The non-abelian Frobenius group `T₇ = ℤ₇ ⋊ ℤ₃` of order `21`, with multiplication
`(a₁, b₁) * (a₂, b₂) = (a₁ + 2^(b₁.val) * a₂, b₁ + b₂)`. -/
@[ext]
structure T7 where
  a : ZMod 7
  b : ZMod 3
  deriving DecidableEq

def t7Action (b : ZMod 3) : ZMod 7 := (2 : ZMod 7) ^ b.val

lemma t7Action_zero : t7Action 0 = 1 := rfl

lemma t7Action_add (b₁ b₂ : ZMod 3) :
    t7Action (b₁ + b₂) = t7Action b₁ * t7Action b₂ := by
  fin_cases b₁ <;> fin_cases b₂ <;> decide

instance : Fintype T7 :=
  Fintype.ofEquiv (ZMod 7 × ZMod 3)
    { toFun := fun p => ⟨p.1, p.2⟩
      invFun := fun x => (x.a, x.b)
      left_inv := fun ⟨_, _⟩ => rfl
      right_inv := fun ⟨_, _⟩ => rfl }

instance : Group T7 where
  one := ⟨0, 0⟩
  mul x y := ⟨x.a + t7Action x.b * y.a, x.b + y.b⟩
  inv x := ⟨-(t7Action (-x.b) * x.a), -x.b⟩
  mul_assoc x y z := by
    ext
    · change x.a + t7Action x.b * y.a + t7Action (x.b + y.b) * z.a =
        x.a + t7Action x.b * (y.a + t7Action y.b * z.a)
      rw [t7Action_add]
      ring
    · exact add_assoc x.b y.b z.b
  one_mul x := by
    ext
    · change 0 + t7Action 0 * x.a = x.a
      rw [t7Action_zero]; ring
    · exact zero_add x.b
  mul_one x := by
    ext
    · change x.a + t7Action x.b * 0 = x.a
      ring
    · exact add_zero x.b
  inv_mul_cancel x := by
    ext
    · change -(t7Action (-x.b) * x.a) + t7Action (-x.b) * x.a = 0
      ring
    · exact neg_add_cancel x.b

theorem card_T7 : Fintype.card T7 = 21 := by
  decide

/-- `T₇` is centerless (`Z(T₇) = {1}`). -/
theorem center_T7_eq_bot : Subgroup.center T7 = ⊥ := by
  ext x
  simp only [Subgroup.mem_center_iff, Subgroup.mem_bot]
  constructor
  · intro hx
    have h1 : (⟨1, 0⟩ : T7) * x = x * ⟨1, 0⟩ := hx ⟨1, 0⟩
    have h2 : (⟨0, 1⟩ : T7) * x = x * ⟨0, 1⟩ := hx ⟨0, 1⟩
    have ha1 := congrArg T7.a h1
    have ha2 := congrArg T7.a h2
    rcases x with ⟨a, b⟩
    change (1 : ZMod 7) + t7Action 0 * a = a + t7Action b * 1 at ha1
    change (0 : ZMod 7) + t7Action 1 * a = a + t7Action b * 0 at ha2
    have hb_eq : t7Action b = 1 := by
      have h0 : t7Action 0 = 1 := rfl
      rw [h0] at ha1
      linear_combination -ha1
    have hb : b = 0 := by
      fin_cases b
      · rfl
      · exfalso; revert hb_eq; decide
      · exfalso; revert hb_eq; decide
    have ha_eq : a = 0 := by
      have hact1 : t7Action 1 = 2 := rfl
      rw [hact1] at ha2
      linear_combination ha2
    ext
    · exact ha_eq
    · exact hb
  · rintro rfl g
    simp

/-- The abelianization projection `T₇ →* ℤ₃` given by `(a, b) ↦ b` has kernel `ℤ₇ = [T₇, T₇]`. -/
def t7AbHom : T7 →* Z3 where
  toFun x := Multiplicative.ofAdd x.b
  map_one' := rfl
  map_mul' _ _ := rfl

theorem t7AbHom_surjective : Function.Surjective t7AbHom := fun y =>
  ⟨⟨0, Multiplicative.toAdd y⟩, rfl⟩

/-- The derived subgroup `[T₇, T₇]` equals `ker(t7AbHom)` (the normal `ℤ₇` subgroup). -/
theorem commutator_T7_eq_ker : commutator T7 = t7AbHom.ker := by
  apply le_antisymm
  · exact Group.Abelianization.commutator_le_ker t7AbHom
  · intro x hx
    change x.b = 0 at hx
    have hcomm : ⁅(⟨0, 1⟩ : T7), (⟨x.a, 0⟩ : T7)⁆ = x := by
      rw [commutatorElement_def]
      ext
      · change (0 + t7Action 1 * x.a) + t7Action (1 + 0) * (-(t7Action (-1) * 0)) +
          t7Action (1 + 0 + -1) * (-(t7Action (-0) * x.a)) = x.a
        have hact1 : t7Action 1 = 2 := rfl
        have hact0 : t7Action (1 + 0 + -1) = 1 := rfl
        have hact0' : t7Action (-0) = 1 := rfl
        rw [hact1, hact0, hact0']
        ring
      · change (1 + 0 + -1 + -0 : ZMod 3) = x.b
        rw [hx]; decide
    rw [← hcomm]
    exact Subgroup.commutator_mem_commutator (Subgroup.mem_top _) (Subgroup.mem_top _)

/-- The abelianization of `T₇` is isomorphic to `ℤ₃` and has cardinality `3` (not `9`). -/
theorem card_abelianization_T7 : Nat.card (Group.Abelianization T7) = 3 := by
  have e : Group.Abelianization T7 ≃* Z3 :=
    (QuotientGroup.quotientMulEquivOfEq commutator_T7_eq_ker).trans
      (QuotientGroup.quotientKerEquivOfSurjective t7AbHom t7AbHom_surjective)
  rw [Nat.card_congr e.toEquiv, Nat.card_eq_fintype_card, card_Z3]

/-! ### 4. Exponent-9 Group `M₂₇ = ℤ₉ ⋊ ℤ₃` (Order 27) -/

/-- The non-abelian group `M₂₇ = ℤ₉ ⋊ ℤ₃` of order `27` and exponent `9`, with multiplication
`(a₁, b₁) * (a₂, b₂) = (a₁ + 4^(b₁.val) * a₂, b₁ + b₂)`. -/
@[ext]
structure M27 where
  a : ZMod 9
  b : ZMod 3
  deriving DecidableEq

def m27Action (b : ZMod 3) : ZMod 9 := (4 : ZMod 9) ^ b.val

lemma m27Action_zero : m27Action 0 = 1 := rfl

lemma m27Action_add (b₁ b₂ : ZMod 3) :
    m27Action (b₁ + b₂) = m27Action b₁ * m27Action b₂ := by
  fin_cases b₁ <;> fin_cases b₂ <;> decide

instance : Fintype M27 :=
  Fintype.ofEquiv (ZMod 9 × ZMod 3)
    { toFun := fun p => ⟨p.1, p.2⟩
      invFun := fun x => (x.a, x.b)
      left_inv := fun ⟨_, _⟩ => rfl
      right_inv := fun ⟨_, _⟩ => rfl }

instance : Group M27 where
  one := ⟨0, 0⟩
  mul x y := ⟨x.a + m27Action x.b * y.a, x.b + y.b⟩
  inv x := ⟨-(m27Action (-x.b) * x.a), -x.b⟩
  mul_assoc x y z := by
    ext
    · change x.a + m27Action x.b * y.a + m27Action (x.b + y.b) * z.a =
        x.a + m27Action x.b * (y.a + m27Action y.b * z.a)
      rw [m27Action_add]
      ring
    · exact add_assoc x.b y.b z.b
  one_mul x := by
    ext
    · change 0 + m27Action 0 * x.a = x.a
      rw [m27Action_zero]; ring
    · exact zero_add x.b
  mul_one x := by
    ext
    · change x.a + m27Action x.b * 0 = x.a
      ring
    · exact add_zero x.b
  inv_mul_cancel x := by
    ext
    · change -(m27Action (-x.b) * x.a) + m27Action (-x.b) * x.a = 0
      ring
    · exact neg_add_cancel x.b

theorem card_M27 : Fintype.card M27 = 27 := by
  decide

/-- The generator `(1, 0) ∈ M₂₇` has exact order `9` (so `M₂₇` violates uniform exponent `3`). -/
theorem m27_has_element_of_order_nine : orderOf (⟨1, 0⟩ : M27) = 9 := by
  rw [orderOf_eq_iff (by decide)]
  refine ⟨by decide, ?_⟩
  intro m hm hlt
  interval_cases m <;> decide

/-- The generator `(0, 1) ∈ M₂₇` has exact order `3`. -/
theorem m27_has_element_of_order_three : orderOf (⟨0, 1⟩ : M27) = 3 := by
  rw [orderOf_eq_iff (by decide)]
  refine ⟨by decide, ?_⟩
  intro m hm hlt
  interval_cases m <;> decide

/-- Exact order-3 subgroup `Ω₁(M₂₇) = {x ∈ M₂₇ | x^3 = 1}` has cardinality `9`
(leaving `18` elements of order `9`, i.e., `6` cosets of order `9` vs `2` non-trivial
cosets of order `3`). -/
theorem card_M27_pow_three_eq_one :
    (Finset.univ.filter (fun x : M27 => x ^ 3 = 1)).card = 9 := by
  decide

/-- No automorphism of `M₂₇` can map `(0, 1)` (order `3`) to `(1, 0)` (order `9`). -/
theorem m27_no_aut_maps_order3_to_order9 (φ : M27 ≃* M27) :
    φ ⟨0, 1⟩ ≠ ⟨1, 0⟩ := by
  intro h
  have hord := φ.orderOf_eq ⟨0, 1⟩
  rw [h, m27_has_element_of_order_nine, m27_has_element_of_order_three] at hord
  omega

/-! ### 5. Extraspecial Weyl–Heisenberg Group `Δ(27) = Heis₃(𝔽₃)` (Order 27, Exponent 3) -/

/-- The extraspecial Weyl–Heisenberg group `Δ(27) = Heis₃(𝔽₃)` of order `27` and uniform
prime exponent `3`, presented in symmetric symplectic coordinates:
`(x₁, y₁, z₁) * (x₂, y₂, z₂) = (x₁ + x₂, y₁ + y₂, z₁ + z₂ + (x₁ y₂ - y₁ x₂))`. -/
@[ext]
structure Delta27 where
  x : ZMod 3
  y : ZMod 3
  z : ZMod 3
  deriving DecidableEq

instance : Fintype Delta27 :=
  Fintype.ofEquiv (ZMod 3 × ZMod 3 × ZMod 3)
    { toFun := fun p => ⟨p.1, p.2.1, p.2.2⟩
      invFun := fun g => (g.x, g.y, g.z)
      left_inv := fun ⟨_, _, _⟩ => rfl
      right_inv := fun ⟨_, _, _⟩ => rfl }

instance : Group Delta27 where
  one := ⟨0, 0, 0⟩
  mul a b := ⟨a.x + b.x, a.y + b.y, a.z + b.z + (a.x * b.y - a.y * b.x)⟩
  inv a := ⟨-a.x, -a.y, -a.z⟩
  mul_assoc a b c := by
    ext
    · change a.x + b.x + c.x = a.x + (b.x + c.x); ring
    · change a.y + b.y + c.y = a.y + (b.y + c.y); ring
    · change a.z + b.z + (a.x * b.y - a.y * b.x) + c.z +
        ((a.x + b.x) * c.y - (a.y + b.y) * c.x) =
        a.z + (b.z + c.z + (b.x * c.y - b.y * c.x)) +
        (a.x * (b.y + c.y) - a.y * (b.x + c.x)); ring
  one_mul a := by
    ext
    · change 0 + a.x = a.x; ring
    · change 0 + a.y = a.y; ring
    · change 0 + a.z + (0 * a.y - 0 * a.x) = a.z; ring
  mul_one a := by
    ext
    · change a.x + 0 = a.x; ring
    · change a.y + 0 = a.y; ring
    · change a.z + 0 + (a.x * 0 - a.y * 0) = a.z; ring
  inv_mul_cancel a := by
    ext
    · change -a.x + a.x = 0; ring
    · change -a.y + a.y = 0; ring
    · change -a.z + a.z + (-a.x * a.y - -a.y * a.x) = 0; ring

theorem card_Delta27 : Fintype.card Delta27 = 27 := by
  decide

/-- Every element of `Δ(27)` satisfies `g^3 = 1` (uniform prime exponent `3`). -/
theorem delta27_pow_three (g : Delta27) : g ^ 3 = 1 := by
  have h3 : ∀ t : ZMod 3, t + t + t = 0 := by decide
  rw [pow_succ, pow_succ, pow_one]
  ext
  · change g.x + g.x + g.x = 0; exact h3 g.x
  · change g.y + g.y + g.y = 0; exact h3 g.y
  · change g.z + g.z + (g.x * g.y - g.y * g.x) + g.z +
      ((g.x + g.x) * g.y - (g.y + g.y) * g.x) = 0
    have hsimp : g.z + g.z + (g.x * g.y - g.y * g.x) + g.z +
        ((g.x + g.x) * g.y - (g.y + g.y) * g.x) = g.z + g.z + g.z := by ring
    rw [hsimp]
    exact h3 g.z

/-- Every non-identity element of `Δ(27)` has exact order `3`. -/
theorem delta27_orderOf_eq_three {g : Delta27} (hg : g ≠ 1) : orderOf g = 3 := by
  have hdvd : orderOf g ∣ 3 := orderOf_dvd_of_pow_eq_one (delta27_pow_three g)
  have hne1 : orderOf g ≠ 1 := by
    intro h1
    exact hg (orderOf_eq_one_iff.mp h1)
  have hprime : Nat.Prime 3 := by decide
  exact (hprime.eq_one_or_self_of_dvd _ hdvd).resolve_left hne1

/-- Abelianization projection `Δ(27) →* Multiplicative (ZMod 3 × ZMod 3)` forgetting `z`. -/
def delta27Proj : Delta27 →* Multiplicative (ZMod 3 × ZMod 3) where
  toFun g := Multiplicative.ofAdd (g.x, g.y)
  map_one' := rfl
  map_mul' _ _ := rfl

theorem delta27Proj_surjective : Function.Surjective delta27Proj := fun p =>
  let v := Multiplicative.toAdd p
  ⟨⟨v.1, v.2, 0⟩, rfl⟩

/-- `Z(Δ(27)) = {(0, 0, z) | z ∈ ℤ₃} = ker(delta27Proj)`. -/
theorem center_Delta27_eq_ker : Subgroup.center Delta27 = delta27Proj.ker := by
  ext g
  simp only [Subgroup.mem_center_iff, MonoidHom.mem_ker, delta27Proj, MonoidHom.coe_mk,
    OneHom.coe_mk]
  constructor
  · intro hg
    have hx := congrArg Delta27.z (hg ⟨1, 0, 0⟩)
    have hy := congrArg Delta27.z (hg ⟨0, 1, 0⟩)
    have hgy : g.y = 0 := by
      rcases g with ⟨x, y, z⟩
      change 0 + z + (1 * y - 0 * x) = z + 0 + (x * 0 - y * 1) at hx
      have h2y : (2 : ZMod 3) * y = 0 := by linear_combination hx
      fin_cases y
      · rfl
      · exfalso; revert h2y; decide
      · exfalso; revert h2y; decide
    have hgx : g.x = 0 := by
      rcases g with ⟨x, y, z⟩
      change 0 + z + (0 * y - 1 * x) = z + 0 + (x * 1 - y * 0) at hy
      have h2x : (2 : ZMod 3) * x = 0 := by linear_combination -hy
      fin_cases x
      · rfl
      · exfalso; revert h2x; decide
      · exfalso; revert h2x; decide
    change Multiplicative.ofAdd (g.x, g.y) = Multiplicative.ofAdd (0, 0)
    rw [hgx, hgy]
  · intro hker h
    have hxy : (g.x, g.y) = (0, 0) := Multiplicative.ofAdd.injective hker
    have hgx : g.x = 0 := congrArg Prod.fst hxy
    have hgy : g.y = 0 := congrArg Prod.snd hxy
    ext
    · change h.x + g.x = g.x + h.x; ring
    · change h.y + g.y = g.y + h.y; ring
    · change h.z + g.z + (h.x * g.y - h.y * g.x) = g.z + h.z + (g.x * h.y - g.y * h.x)
      rw [hgx, hgy]; ring

/-- `[Δ(27), Δ(27)] = Z(Δ(27))`. -/
theorem commutator_Delta27_eq_center : commutator Delta27 = Subgroup.center Delta27 := by
  rw [center_Delta27_eq_ker]
  apply le_antisymm
  · exact Group.Abelianization.commutator_le_ker delta27Proj
  · intro g hg
    have hxy : (g.x, g.y) = (0, 0) := Multiplicative.ofAdd.injective hg
    have hgx : g.x = 0 := congrArg Prod.fst hxy
    have hgy : g.y = 0 := congrArg Prod.snd hxy
    have hcomm : ⁅(⟨1, 0, 0⟩ : Delta27), (⟨0, 2 * g.z, 0⟩ : Delta27)⁆ = g := by
      rw [commutatorElement_def]
      ext
      · change (1 + 0 + -1 + -0 : ZMod 3) = g.x; rw [hgx]; ring
      · change (0 + 2 * g.z + -0 + -(2 * g.z) : ZMod 3) = g.y; rw [hgy]; ring
      · change 0 + 0 + (1 * (2 * g.z) - 0 * 0) + -0 + ((1 + 0) * -0 - (0 + 2 * g.z) * -1) +
          -0 + ((1 + 0 + -1) * -(2 * g.z) - (0 + 2 * g.z + -0) * -0) = g.z
        have h4 : (4 : ZMod 3) = 1 := by decide
        calc
          0 + 0 + (1 * (2 * g.z) - 0 * 0) + -0 + ((1 + 0) * -0 - (0 + 2 * g.z) * -1) +
            -0 + ((1 + 0 + -1) * -(2 * g.z) - (0 + 2 * g.z + -0) * -0)
              = (4 : ZMod 3) * g.z := by ring
          _ = g.z := by rw [h4, one_mul]
    rw [← hcomm]
    exact Subgroup.commutator_mem_commutator (Subgroup.mem_top _) (Subgroup.mem_top _)

theorem card_center_Delta27 : Nat.card (Subgroup.center Delta27) = 3 := by
  have e : Subgroup.center Delta27 ≃ ZMod 3 :=
    { toFun := fun g => g.1.z
      invFun := fun z => ⟨⟨0, 0, z⟩, by
        rw [center_Delta27_eq_ker]
        rfl⟩
      left_inv := fun ⟨g, hg⟩ => by
        rw [center_Delta27_eq_ker] at hg
        have hxy : (g.x, g.y) = (0, 0) := Multiplicative.ofAdd.injective hg
        ext
        · exact (congrArg Prod.fst hxy).symm
        · exact (congrArg Prod.snd hxy).symm
        · rfl
      right_inv := fun _ => rfl }
  rw [Nat.card_congr e, Nat.card_eq_fintype_card, ZMod.card]

theorem card_abelianization_Delta27 : Nat.card (Group.Abelianization Delta27) = 9 := by
  have hker : commutator Delta27 = delta27Proj.ker :=
    commutator_Delta27_eq_center.trans center_Delta27_eq_ker
  have e : Group.Abelianization Delta27 ≃* Multiplicative (ZMod 3 × ZMod 3) :=
    (QuotientGroup.quotientMulEquivOfEq hker).trans
      (QuotientGroup.quotientKerEquivOfSurjective delta27Proj delta27Proj_surjective)
  rw [Nat.card_congr e.toEquiv, Nat.card_eq_fintype_card]
  decide

/-- `Δ(27)` is solvable (its commutator subgroup `Z(Δ(27))` is abelian). -/
instance isSolvable_Delta27 : Group.IsSolvable Delta27 := by
  have hcomm_ab : Group.IsSolvable (commutator Delta27) := by
    rw [commutator_Delta27_eq_center]
    infer_instance
  exact Group.isSolvable_commutator_iff.mp hcomm_ab

/-! ### 6. Binary Tetrahedral Group `2T ≅ SL(2, 𝔽₃)` (Order 24, Solvable) & `Σ(216×3)` (Order 648) -/

/-- The binary tetrahedral group `2T ≅ SL(2, 𝔽₃)` of order `24`. -/
abbrev BinaryTetrahedral := Matrix.SpecialLinearGroup (Fin 2) (ZMod 3)

theorem card_BinaryTetrahedral : Fintype.card BinaryTetrahedral = 24 := by
  rw [card_SL2_finfield (ZMod 3), ZMod.card]
  decide

/-- The symplectic action of `SL(2, 𝔽₃)` on `Δ(27)` by automorphisms fixing `Z(Δ(27))` pointwise:
`A · (x, y, z) = (a x + b y, c x + d y, z)`. -/
def sl2F3ActionOnDelta27 : BinaryTetrahedral →* MulAut Delta27 where
  toFun A :=
    { toFun := fun g =>
        ⟨A.1 0 0 * g.x + A.1 0 1 * g.y,
         A.1 1 0 * g.x + A.1 1 1 * g.y,
         g.z⟩
      invFun := fun g =>
        ⟨A⁻¹.1 0 0 * g.x + A⁻¹.1 0 1 * g.y,
         A⁻¹.1 1 0 * g.x + A⁻¹.1 1 1 * g.y,
         g.z⟩
      left_inv := fun g => by
        have hmul : A⁻¹.1 * A.1 = (1 : Matrix (Fin 2) (Fin 2) (ZMod 3)) := by
          rw [← Matrix.SpecialLinearGroup.coe_mul, inv_mul_cancel,
            Matrix.SpecialLinearGroup.coe_one]
        have h00 : A⁻¹.1 0 0 * A.1 0 0 + A⁻¹.1 0 1 * A.1 1 0 = 1 := by
          simpa [Matrix.mul_apply, Fin.sum_univ_two] using congrFun (congrFun hmul 0) 0
        have h01 : A⁻¹.1 0 0 * A.1 0 1 + A⁻¹.1 0 1 * A.1 1 1 = 0 := by
          simpa [Matrix.mul_apply, Fin.sum_univ_two] using congrFun (congrFun hmul 0) 1
        have h10 : A⁻¹.1 1 0 * A.1 0 0 + A⁻¹.1 1 1 * A.1 1 0 = 0 := by
          simpa [Matrix.mul_apply, Fin.sum_univ_two] using congrFun (congrFun hmul 1) 0
        have h11 : A⁻¹.1 1 0 * A.1 0 1 + A⁻¹.1 1 1 * A.1 1 1 = 1 := by
          simpa [Matrix.mul_apply, Fin.sum_univ_two] using congrFun (congrFun hmul 1) 1
        ext
        · linear_combination g.x * h00 + g.y * h01
        · linear_combination g.x * h10 + g.y * h11
        · rfl
      right_inv := fun g => by
        have hmul : A.1 * A⁻¹.1 = (1 : Matrix (Fin 2) (Fin 2) (ZMod 3)) := by
          rw [← Matrix.SpecialLinearGroup.coe_mul, mul_inv_cancel,
            Matrix.SpecialLinearGroup.coe_one]
        have h00 : A.1 0 0 * A⁻¹.1 0 0 + A.1 0 1 * A⁻¹.1 1 0 = 1 := by
          simpa [Matrix.mul_apply, Fin.sum_univ_two] using congrFun (congrFun hmul 0) 0
        have h01 : A.1 0 0 * A⁻¹.1 0 1 + A.1 0 1 * A⁻¹.1 1 1 = 0 := by
          simpa [Matrix.mul_apply, Fin.sum_univ_two] using congrFun (congrFun hmul 0) 1
        have h10 : A.1 1 0 * A⁻¹.1 0 0 + A.1 1 1 * A⁻¹.1 1 0 = 0 := by
          simpa [Matrix.mul_apply, Fin.sum_univ_two] using congrFun (congrFun hmul 1) 0
        have h11 : A.1 1 0 * A⁻¹.1 0 1 + A.1 1 1 * A⁻¹.1 1 1 = 1 := by
          simpa [Matrix.mul_apply, Fin.sum_univ_two] using congrFun (congrFun hmul 1) 1
        ext
        · linear_combination g.x * h00 + g.y * h01
        · linear_combination g.x * h10 + g.y * h11
        · rfl
      map_mul' := fun g₁ g₂ => by
        have hdet : A.1 0 0 * A.1 1 1 - A.1 0 1 * A.1 1 0 = 1 := sl2_det_eq A
        ext
        · change A.1 0 0 * (g₁.x + g₂.x) + A.1 0 1 * (g₁.y + g₂.y) =
            (A.1 0 0 * g₁.x + A.1 0 1 * g₁.y) + (A.1 0 0 * g₂.x + A.1 0 1 * g₂.y)
          ring
        · change A.1 1 0 * (g₁.x + g₂.x) + A.1 1 1 * (g₁.y + g₂.y) =
            (A.1 1 0 * g₁.x + A.1 1 1 * g₁.y) + (A.1 1 0 * g₂.x + A.1 1 1 * g₂.y)
          ring
        · change g₁.z + g₂.z + (g₁.x * g₂.y - g₁.y * g₂.x) =
            g₁.z + g₂.z +
            ((A.1 0 0 * g₁.x + A.1 0 1 * g₁.y) * (A.1 1 0 * g₂.x + A.1 1 1 * g₂.y) -
             (A.1 1 0 * g₁.x + A.1 1 1 * g₁.y) * (A.1 0 0 * g₂.x + A.1 0 1 * g₂.y))
          linear_combination -(g₁.x * g₂.y - g₁.y * g₂.x) * hdet }
  map_one' := by
    ext g <;> simp
  map_mul' A B := by
    ext g
    · change (A.1 * B.1) 0 0 * g.x + (A.1 * B.1) 0 1 * g.y =
        A.1 0 0 * (B.1 0 0 * g.x + B.1 0 1 * g.y) + A.1 0 1 * (B.1 1 0 * g.x + B.1 1 1 * g.y)
      simp only [Matrix.mul_apply, Fin.sum_univ_two]; ring
    · change (A.1 * B.1) 1 0 * g.x + (A.1 * B.1) 1 1 * g.y =
        A.1 1 0 * (B.1 0 0 * g.x + B.1 0 1 * g.y) + A.1 1 1 * (B.1 1 0 * g.x + B.1 1 1 * g.y)
      simp only [Matrix.mul_apply, Fin.sum_univ_two]; ring
    · rfl

/-- `SL(2, 𝔽₃)` acts transitively on the `8` non-trivial central cosets `𝔽₃² \ {0}` of `Δ(27)`. -/
theorem sl2F3_transitive_on_nonzero_cosets (v : ZMod 3 × ZMod 3) (hv : v ≠ (0, 0)) :
    ∃ A : BinaryTetrahedral,
      (sl2F3ActionOnDelta27 A ⟨1, 0, 0⟩).x = v.1 ∧
      (sl2F3ActionOnDelta27 A ⟨1, 0, 0⟩).y = v.2 := by
  rcases v with ⟨a, c⟩
  by_cases ha : a ≠ 0
  · refine ⟨⟨!![a, 0; c, a⁻¹], by rw [Matrix.det_fin_two_of]; field_simp [ha]; ring⟩, ?_, ?_⟩
    · simp [sl2F3ActionOnDelta27]
    · simp [sl2F3ActionOnDelta27]
  · have ha0 : a = 0 := not_not.mp ha
    have hc : c ≠ 0 := fun hc0 => hv (Prod.ext ha0 hc0)
    refine ⟨⟨!![0, -c⁻¹; c, 0], by rw [Matrix.det_fin_two_of]; field_simp [hc]; ring⟩, ?_, ?_⟩
    · simp [sl2F3ActionOnDelta27, ha0]
    · simp [sl2F3ActionOnDelta27]

/-- Every traceless matrix in `SL(2, 𝔽₃)` squares to `-I` (Cayley–Hamilton). -/
private lemma sl2F3_traceless_sq (C : BinaryTetrahedral) (htrC : C.1 0 0 + C.1 1 1 = 0) :
    C * C = -1 := by
  have hdetC : C.1 0 0 * C.1 1 1 - C.1 0 1 * C.1 1 0 = 1 := sl2_det_eq C
  apply Subtype.ext
  ext i j
  change (C.1 * C.1) i j = -(1 : Matrix (Fin 2) (Fin 2) (ZMod 3)) i j
  fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_two]
  · linear_combination C.1 0 0 * htrC - hdetC
  · linear_combination C.1 0 1 * htrC
  · linear_combination C.1 1 0 * htrC
  · linear_combination C.1 1 1 * htrC - hdetC

/-- Exhaustive classification of the 6 traceless matrices in `SL(2, 𝔽₃)`. -/
private lemma sl2F3_traceless_cases (A : BinaryTetrahedral) (htr : A.1 0 0 + A.1 1 1 = 0) :
    A.1 = !![0, 1; 2, 0] ∨ A.1 = !![0, 2; 1, 0] ∨
    A.1 = !![1, 1; 1, 2] ∨ A.1 = !![1, 2; 2, 2] ∨
    A.1 = !![2, 1; 1, 1] ∨ A.1 = !![2, 2; 2, 1] := by
  have hdet : A.1 0 0 * A.1 1 1 - A.1 0 1 * A.1 1 0 = 1 := sl2_det_eq A
  have h11 : A.1 1 1 = -A.1 0 0 := eq_neg_of_add_eq_zero_right htr
  rw [h11] at hdet
  have hcases_all : ∀ a0 a1 a2 : ZMod 3, a0 * -a0 - a1 * a2 = 1 →
      (a0 = 0 ∧ a1 = 1 ∧ a2 = 2) ∨ (a0 = 0 ∧ a1 = 2 ∧ a2 = 1) ∨
      (a0 = 1 ∧ a1 = 1 ∧ a2 = 1) ∨ (a0 = 1 ∧ a1 = 2 ∧ a2 = 2) ∨
      (a0 = 2 ∧ a1 = 1 ∧ a2 = 1) ∨ (a0 = 2 ∧ a1 = 2 ∧ a2 = 2) := by
    decide
  rcases hcases_all (A.1 0 0) (A.1 0 1) (A.1 1 0) hdet with
      ⟨h0, h1, h2⟩ | ⟨h0, h1, h2⟩ | ⟨h0, h1, h2⟩ |
      ⟨h0, h1, h2⟩ | ⟨h0, h1, h2⟩ | ⟨h0, h1, h2⟩
  · left; ext i j; fin_cases i <;> fin_cases j <;> simp [h0, h1, h2, h11]
  · right; left; ext i j; fin_cases i <;> fin_cases j <;> simp [h0, h1, h2, h11]
  · right; right; left; ext i j; fin_cases i <;> fin_cases j <;> simp [h0, h1, h2, h11]; decide
  · right; right; right; left; ext i j; fin_cases i <;> fin_cases j <;> simp [h0, h1, h2, h11]; decide
  · right; right; right; right; left; ext i j; fin_cases i <;> fin_cases j <;>
      simp [h0, h1, h2, h11]; decide
  · right; right; right; right; right; ext i j; fin_cases i <;> fin_cases j <;>
      simp [h0, h1, h2, h11]; decide

/-- The normal Sylow-2 quaternion subgroup `Q₈ ◁ SL(2, 𝔽₃)` consisting of `±I` and the
`6` traceless matrices in `SL(2, 𝔽₃)`. -/
private def q8Subgroup : Subgroup BinaryTetrahedral where
  carrier := { A | A = 1 ∨ A = -1 ∨ A.1 0 0 + A.1 1 1 = 0 }
  one_mem' := Or.inl rfl
  mul_mem' := by
    intro A B hA hB
    rcases hA with rfl | rfl | htrA
    · simpa using hB
    · rcases hB with rfl | rfl | htrB
      · exact Or.inr (Or.inl (by simp))
      · exact Or.inl (by simp)
      · right; right
        have hneg : (-1 : BinaryTetrahedral) * B = -B := by simp
        rw [hneg]
        change -(B.1 0 0) + -(B.1 1 1) = 0
        linear_combination -htrB
    · rcases hB with rfl | rfl | htrB
      · exact Or.inr (Or.inr (by simpa using htrA))
      · right; right
        have hneg : A * (-1 : BinaryTetrahedral) = -A := by simp
        rw [hneg]
        change -(A.1 0 0) + -(A.1 1 1) = 0
        linear_combination -htrA
      · have hA6 := sl2F3_traceless_cases A htrA
        have hB6 := sl2F3_traceless_cases B htrB
        have hcheck : ∀ M N : Matrix (Fin 2) (Fin 2) (ZMod 3),
            A.1 = M → B.1 = N →
            (M * N = 1 ∨ M * N = -1 ∨ (M * N) 0 0 + (M * N) 1 1 = 0) →
            A * B = 1 ∨ A * B = -1 ∨ (A * B).1 0 0 + (A * B).1 1 1 = 0 := by
          intro M N hM hN hMN
          have hAB : (A * B).1 = M * N := by
            rw [Matrix.SpecialLinearGroup.coe_mul, hM, hN]
          rcases hMN with h1 | hneg1 | htr
          · left; exact Subtype.ext (by rw [hAB, h1]; rfl)
          · right; left; exact Subtype.ext (by rw [hAB, hneg1]; rfl)
          · right; right; rw [hAB]; exact htr
        rcases hA6 with hA | hA | hA | hA | hA | hA <;>
          rcases hB6 with hB | hB | hB | hB | hB | hB <;>
          exact hcheck _ _ hA hB (by decide)
  inv_mem' := by
    intro A hA
    rcases hA with rfl | rfl | htrA
    · exact Or.inl inv_one
    · exact Or.inr (Or.inl (by simp))
    · right; right
      have hAinv : A⁻¹ = -A := by
        apply mul_left_cancel (a := A)
        rw [mul_inv_cancel, mul_neg, sl2F3_traceless_sq A htrA, neg_neg]
      rw [hAinv]
      change -(A.1 0 0) + -(A.1 1 1) = 0
      linear_combination -htrA

private instance q8Subgroup_normal : q8Subgroup.Normal where
  conj_mem A hA g := by
    rcases hA with rfl | rfl | htrA
    · exact Or.inl (by simp)
    · exact Or.inr (Or.inl (by simp))
    · right; right
      have htr : Matrix.trace (g.1 * A.1 * g⁻¹.1) = Matrix.trace A.1 := by
        rw [Matrix.trace_mul_comm (g.1 * A.1) g⁻¹.1, ← Matrix.mul_assoc,
          show g⁻¹.1 * g.1 = 1 from by
            rw [← Matrix.SpecialLinearGroup.coe_mul, inv_mul_cancel,
              Matrix.SpecialLinearGroup.coe_one], Matrix.one_mul]
      have htrA' : Matrix.trace A.1 = 0 := by
        simpa [Matrix.trace, Matrix.diag, Fin.sum_univ_two] using htrA
      have htr' : Matrix.trace (g.1 * A.1 * g⁻¹.1) = 0 := htr.trans htrA'
      simpa [Matrix.trace, Matrix.diag, Fin.sum_univ_two] using htr'

private lemma card_q8Subgroup : Nat.card q8Subgroup = 8 := by
  classical
  have hcard : (Finset.univ.filter (fun A : BinaryTetrahedral => A ∈ q8Subgroup)).card = 8 := by
    let f : BinaryTetrahedral → ZMod 3 × ZMod 3 × ZMod 3 × ZMod 3 :=
      fun A => (A.1 0 0, A.1 0 1, A.1 1 0, A.1 1 1)
    let T : Finset (ZMod 3 × ZMod 3 × ZMod 3 × ZMod 3) :=
      Finset.univ.filter (fun t =>
        t.1 * t.2.2.2 - t.2.1 * t.2.2.1 = 1 ∧
        ((t.1 = 1 ∧ t.2.1 = 0 ∧ t.2.2.1 = 0 ∧ t.2.2.2 = 1) ∨
         (t.1 = -1 ∧ t.2.1 = 0 ∧ t.2.2.1 = 0 ∧ t.2.2.2 = -1) ∨
         t.1 + t.2.2.2 = 0))
    have hT : T.card = 8 := by decide
    rw [← hT]
    refine Finset.card_bij (fun A _ => f A) ?_ ?_ ?_
    · intro A hA
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hA
      simp only [T, Finset.mem_filter, Finset.mem_univ, true_and, f]
      refine ⟨sl2_det_eq A, ?_⟩
      rcases hA with rfl | rfl | htr
      · exact Or.inl ⟨rfl, rfl, rfl, rfl⟩
      · exact Or.inr (Or.inl ⟨rfl, rfl, rfl, rfl⟩)
      · exact Or.inr (Or.inr htr)
    · intro A₁ _ A₂ _ heq
      apply Subtype.ext
      ext i j
      fin_cases i <;> fin_cases j
      · exact congrArg Prod.fst heq
      · exact congrArg (fun t => t.2.1) heq
      · exact congrArg (fun t => t.2.2.1) heq
      · exact congrArg (fun t => t.2.2.2) heq
    · intro ⟨a0, a1, a2, a3⟩ ht
      simp only [T, Finset.mem_filter, Finset.mem_univ, true_and] at ht
      rcases ht with ⟨hdet, hq⟩
      let M : BinaryTetrahedral := ⟨!![a0, a1; a2, a3], by rw [Matrix.det_fin_two_of]; exact hdet⟩
      refine ⟨M, ?_, by simp [f, M]⟩
      simp only [Finset.mem_filter, Finset.mem_univ, true_and]
      change M = 1 ∨ M = -1 ∨ M.1 0 0 + M.1 1 1 = 0
      rcases hq with ⟨rfl, rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl, rfl⟩ | htr
      · left; apply Subtype.ext; ext i j; fin_cases i <;> fin_cases j <;> rfl
      · right; left; apply Subtype.ext; ext i j; fin_cases i <;> fin_cases j <;> rfl
      · right; right; exact htr
  rw [Nat.card_eq_fintype_card, Fintype.card_subtype]
  exact hcard

/-- Every commutator of elements in `q8Subgroup` is `1` or `-1` (which lies in `center`). -/
private lemma q8_commutator_le_center : commutator q8Subgroup ≤ Subgroup.center q8Subgroup := by
  rw [commutator_eq_closure, Subgroup.closure_le]
  rintro x ⟨⟨A, hA⟩, ⟨B, hB⟩, rfl⟩
  rw [SetLike.mem_coe, Subgroup.mem_center_iff]
  have hAB : A * B * A⁻¹ * B⁻¹ = 1 ∨ A * B * A⁻¹ * B⁻¹ = -1 := by
    rcases hA with rfl | rfl | htrA
    · left; simp
    · left; simp
    · rcases hB with rfl | rfl | htrB
      · left; simp
      · left; simp
      · have hAinv : A⁻¹ = -A := by
          apply mul_left_cancel (a := A)
          rw [mul_inv_cancel, mul_neg, sl2F3_traceless_sq A htrA, neg_neg]
        have hBinv : B⁻¹ = -B := by
          apply mul_left_cancel (a := B)
          rw [mul_inv_cancel, mul_neg, sl2F3_traceless_sq B htrB, neg_neg]
        have hcomm_eq : A * B * A⁻¹ * B⁻¹ = (A * B) * (A * B) := by
          rw [hAinv, hBinv]; simp [mul_assoc]
        rw [hcomm_eq]
        have hABmem : A * B ∈ q8Subgroup :=
          q8Subgroup.mul_mem (Or.inr (Or.inr htrA)) (Or.inr (Or.inr htrB))
        rcases hABmem with h1 | hneg1 | htrAB
        · left; rw [h1, mul_one]
        · left; rw [hneg1]; simp
        · right; exact sl2F3_traceless_sq (A * B) htrAB
  intro ⟨C, hC⟩
  apply Subtype.ext
  change C * (A * B * A⁻¹ * B⁻¹) = (A * B * A⁻¹ * B⁻¹) * C
  rcases hAB with h1 | hneg1
  · rw [h1, mul_one, one_mul]
  · rw [hneg1]; simp

/-- `2T ≅ SL(2, 𝔽₃)` is solvable (`Q₈ ◁ 2T` with cyclic quotient of prime order `3`). -/
instance isSolvable_BinaryTetrahedral : Group.IsSolvable BinaryTetrahedral := by
  have hQ8_solv : Group.IsSolvable q8Subgroup := by
    have hcomm_comm : ∀ a b : commutator q8Subgroup, a * b = b * a := fun a b => by
      apply Subtype.ext
      have ha := q8_commutator_le_center a.2
      exact ((Subgroup.mem_center_iff.mp ha) b.1).symm
    have hcomm_solv : Group.IsSolvable (commutator q8Subgroup) :=
      Group.isSolvable_of_comm hcomm_comm
    exact Group.isSolvable_commutator_iff.mp hcomm_solv
  have hquot_card : Nat.card (BinaryTetrahedral ⧸ q8Subgroup) = 3 := by
    have hlag := Subgroup.card_eq_card_quotient_mul_card_subgroup q8Subgroup
    rw [Nat.card_eq_fintype_card, card_BinaryTetrahedral, card_q8Subgroup] at hlag
    omega
  have hquot_cyc : IsCyclic (BinaryTetrahedral ⧸ q8Subgroup) :=
    isCyclic_of_prime_card hquot_card
  let : CommGroup (BinaryTetrahedral ⧸ q8Subgroup) := IsCyclic.commGroup
  have hquot_solv : Group.IsSolvable (BinaryTetrahedral ⧸ q8Subgroup) := inferInstance
  exact Group.isSolvable_of_subgroup_quotient q8Subgroup

/-- The derived subgroup `[SL(2, 𝔽₃), SL(2, 𝔽₃)]` equals `Q₈` (order `8`, index `3`). -/
private lemma commutator_BinaryTetrahedral_eq_q8 :
    commutator BinaryTetrahedral = q8Subgroup := by
  have hquot_card : Nat.card (BinaryTetrahedral ⧸ q8Subgroup) = 3 := by
    have hlag := Subgroup.card_eq_card_quotient_mul_card_subgroup q8Subgroup
    rw [Nat.card_eq_fintype_card, card_BinaryTetrahedral, card_q8Subgroup] at hlag
    omega
  have hquot_cyc : IsCyclic (BinaryTetrahedral ⧸ q8Subgroup) :=
    isCyclic_of_prime_card hquot_card
  let : CommGroup (BinaryTetrahedral ⧸ q8Subgroup) := IsCyclic.commGroup
  apply le_antisymm
  · have hle := Group.Abelianization.commutator_le_ker (QuotientGroup.mk' q8Subgroup)
    rwa [QuotientGroup.ker_mk'] at hle
  · -- Show two generators `i = !![0, 1; 2, 0]` and `j = !![1, 1; 1, 2]` of `Q₈` lie in `[2T, 2T]`,
    -- and every element of `Q₈` is a product of `i, j`.
    set K := commutator BinaryTetrahedral
    let mT : BinaryTetrahedral := ⟨!![1, 1; 0, 1], by rw [Matrix.det_fin_two_of]; decide⟩
    let mI : BinaryTetrahedral := ⟨!![0, 1; 2, 0], by rw [Matrix.det_fin_two_of]; decide⟩
    let mJ : BinaryTetrahedral := ⟨!![1, 1; 1, 2], by rw [Matrix.det_fin_two_of]; decide⟩
    let mK : BinaryTetrahedral := ⟨!![2, 1; 1, 1], by rw [Matrix.det_fin_two_of]; decide⟩
    let mS : BinaryTetrahedral := ⟨!![1, 0; 1, 1], by rw [Matrix.det_fin_two_of]; decide⟩
    have hmT_inv : mT⁻¹ = ⟨!![1, 2; 0, 1], by rw [Matrix.det_fin_two_of]; decide⟩ := by
      apply mul_left_cancel (a := mT); rw [mul_inv_cancel]
      apply Subtype.ext; ext i j; fin_cases i <;> fin_cases j <;> decide
    have hmS_inv : mS⁻¹ = ⟨!![1, 0; 2, 1], by rw [Matrix.det_fin_two_of]; decide⟩ := by
      apply mul_left_cancel (a := mS); rw [mul_inv_cancel]
      apply Subtype.ext; ext i j; fin_cases i <;> fin_cases j <;> decide
    have hmI_inv : mI⁻¹ = ⟨!![0, 2; 1, 0], by rw [Matrix.det_fin_two_of]; decide⟩ := by
      apply mul_left_cancel (a := mI); rw [mul_inv_cancel]
      apply Subtype.ext; ext i j; fin_cases i <;> fin_cases j <;> decide
    have hK_mem : mK ∈ K := by
      have hcomm : ⁅mT, mI⁆ = mK := by
        rw [commutatorElement_def, hmT_inv, hmI_inv]
        apply Subtype.ext; ext i j; fin_cases i <;> fin_cases j <;> decide
      rw [← hcomm]
      exact Subgroup.commutator_mem_commutator (Subgroup.mem_top _) (Subgroup.mem_top _)
    have hJ_mem : mJ ∈ K := by
      have hcomm : ⁅mS, mI⁆ = mJ := by
        rw [commutatorElement_def, hmS_inv, hmI_inv]
        apply Subtype.ext; ext i j; fin_cases i <;> fin_cases j <;> decide
      rw [← hcomm]
      exact Subgroup.commutator_mem_commutator (Subgroup.mem_top _) (Subgroup.mem_top _)
    have hneg1_mem : (-1 : BinaryTetrahedral) ∈ K := by
      have hsq : mJ * mJ = -1 := by
        apply Subtype.ext; ext i j; fin_cases i <;> fin_cases j <;> decide
      rw [← hsq]
      exact K.mul_mem hJ_mem hJ_mem
    have hnegI_mem : (-1 : BinaryTetrahedral) * mI ∈ K := by
      have hprod : mJ * mK = (-1 : BinaryTetrahedral) * mI := by
        apply Subtype.ext; ext i j; fin_cases i <;> fin_cases j <;> decide
      rw [← hprod]
      exact K.mul_mem hJ_mem hK_mem
    have hI_mem : mI ∈ K := by
      have hprod : (-1 : BinaryTetrahedral) * ((-1 : BinaryTetrahedral) * mI) = mI := by
        simp
      rw [← hprod]
      exact K.mul_mem hneg1_mem hnegI_mem
    intro A hA
    rcases hA with rfl | rfl | htr
    · exact K.one_mem
    · exact hneg1_mem
    · rcases sl2F3_traceless_cases A htr with h | h | h | h | h | h
      · have : A = mI := Subtype.ext h; rwa [this]
      · have : A = (-1 : BinaryTetrahedral) * mI :=
          Subtype.ext (by rw [h]; ext i j; fin_cases i <;> fin_cases j <;> decide)
        rw [this]; exact hnegI_mem
      · have : A = mJ := Subtype.ext h; rwa [this]
      · have : A = (-1 : BinaryTetrahedral) * mK :=
          Subtype.ext (by rw [h]; ext i j; fin_cases i <;> fin_cases j <;> decide)
        rw [this]; exact K.mul_mem hneg1_mem hK_mem
      · have : A = mK := Subtype.ext h; rwa [this]
      · have : A = (-1 : BinaryTetrahedral) * mJ :=
          Subtype.ext (by rw [h]; ext i j; fin_cases i <;> fin_cases j <;> decide)
        rw [this]; exact K.mul_mem hneg1_mem hJ_mem

theorem card_abelianization_BinaryTetrahedral :
    Nat.card (Group.Abelianization BinaryTetrahedral) = 3 := by
  have e : Group.Abelianization BinaryTetrahedral ≃* (BinaryTetrahedral ⧸ q8Subgroup) :=
    QuotientGroup.quotientMulEquivOfEq commutator_BinaryTetrahedral_eq_q8
  rw [Nat.card_congr e.toEquiv]
  have hlag := Subgroup.card_eq_card_quotient_mul_card_subgroup q8Subgroup
  rw [Nat.card_eq_fintype_card, card_BinaryTetrahedral, card_q8Subgroup] at hlag
  omega

/-- The Clifford `2`-design normalizer `Σ(216×3) = Δ(27) ⋊ SL(2, 𝔽₃)` of order `648`. -/
abbrev Sigma648 := Delta27 ⋊[sl2F3ActionOnDelta27] BinaryTetrahedral

instance : Fintype Sigma648 :=
  Fintype.ofEquiv (Delta27 × BinaryTetrahedral)
    { toFun := fun p => ⟨p.1, p.2⟩
      invFun := fun s => (s.left, s.right)
      left_inv := fun ⟨_, _⟩ => rfl
      right_inv := fun ⟨_, _⟩ => rfl }

theorem card_Sigma648 : Fintype.card Sigma648 = 648 := by
  have e : Sigma648 ≃ Delta27 × BinaryTetrahedral :=
    { toFun := fun s => (s.left, s.right)
      invFun := fun p => ⟨p.1, p.2⟩
      left_inv := fun ⟨_, _⟩ => rfl
      right_inv := fun ⟨_, _⟩ => rfl }
  rw [Fintype.card_congr e, Fintype.card_prod, card_Delta27, card_BinaryTetrahedral]

/-- `Σ(216×3) = Δ(27) ⋊ SL(2, 𝔽₃)` is solvable. -/
instance isSolvable_Sigma648 : Group.IsSolvable Sigma648 :=
  Group.isSolvable_of_ker_le_range
    (SemidirectProduct.inl (N := Delta27) (G := BinaryTetrahedral) (φ := sl2F3ActionOnDelta27))
    (SemidirectProduct.rightHom (N := Delta27) (G := BinaryTetrahedral) (φ := sl2F3ActionOnDelta27))
    (by
      intro x hx
      refine ⟨x.left, ?_⟩
      exact SemidirectProduct.ext rfl hx.symm)

/-- The abelianization of `Σ(216×3)` has order `3` (isomorphic to `2Tᵃᵇ ≅ ℤ₃`). -/
theorem card_abelianization_Sigma648 : Nat.card (Group.Abelianization Sigma648) = 3 := by
  let qHom : Sigma648 →* Group.Abelianization BinaryTetrahedral :=
    Group.Abelianization.of.comp
      (SemidirectProduct.rightHom (N := Delta27) (G := BinaryTetrahedral)
        (φ := sl2F3ActionOnDelta27))
  have hsurj : Function.Surjective qHom :=
    (Group.Abelianization.surjective_of BinaryTetrahedral).comp
      (fun A => ⟨SemidirectProduct.inr A, rfl⟩)
  have hker : commutator Sigma648 = qHom.ker := by
    apply le_antisymm
    · exact Group.Abelianization.commutator_le_ker qHom
    · intro s hs
      set K := commutator Sigma648
      -- Step 1: every `inl g` (`g ∈ Δ(27)`) lies in `commutator Sigma648`.
      have hinl_mem : ∀ g : Delta27,
          (SemidirectProduct.inl (N := Delta27) (G := BinaryTetrahedral)
            (φ := sl2F3ActionOnDelta27) g) ∈ K := by
        intro g
        -- First `⟨g.x, g.y, 0⟩` is `[inr (-1), inl ⟨g.x, g.y, 0⟩]`:
        have hxy_mem : SemidirectProduct.inl (⟨g.x, g.y, 0⟩ : Delta27) ∈ K := by
          have hcomm :
              ⁅(SemidirectProduct.inr (N := Delta27) (G := BinaryTetrahedral)
                  (φ := sl2F3ActionOnDelta27) (-1 : BinaryTetrahedral)),
               (SemidirectProduct.inl (N := Delta27) (G := BinaryTetrahedral)
                  (φ := sl2F3ActionOnDelta27) (⟨g.x, g.y, 0⟩ : Delta27))⁆ =
              SemidirectProduct.inl (⟨g.x, g.y, 0⟩ : Delta27) := by
            rw [commutatorElement_def]
            have hneg_inv : (-1 : BinaryTetrahedral)⁻¹ = -1 := by
              apply mul_left_cancel (a := (-1 : BinaryTetrahedral)); simp
            apply SemidirectProduct.ext
            · simp only [SemidirectProduct.mul_left, SemidirectProduct.mul_right,
                SemidirectProduct.inv_left, SemidirectProduct.inv_right,
                SemidirectProduct.left_inl, SemidirectProduct.right_inl,
                SemidirectProduct.left_inr, SemidirectProduct.right_inr,
                one_mul, mul_one, hneg_inv]
              have hact : sl2F3ActionOnDelta27 (-1 : BinaryTetrahedral) ⟨g.x, g.y, 0⟩ =
                  ⟨-g.x, -g.y, 0⟩ := by
                ext
                · change (-1 : ZMod 3) * g.x + 0 * g.y = -g.x; ring
                · change 0 * g.x + (-1 : ZMod 3) * g.y = -g.y; ring
                · rfl
              have hinv_g : (⟨g.x, g.y, 0⟩ : Delta27)⁻¹ = ⟨-g.x, -g.y, 0⟩ := by
                ext <;> simp [Inv.inv]
              have hmul_neg : (-1 : BinaryTetrahedral) * (-1 : BinaryTetrahedral) = 1 := by simp
              simp only [hact, hinv_g, hmul_neg, inv_one, map_one, MulAut.one_apply, mul_one]
              ext
              · change -g.x + -g.x = g.x
                have h2 : (-1 : ZMod 3) + -1 = 1 := by decide
                calc
                  -g.x + -g.x = ((-1 : ZMod 3) + -1) * g.x := by ring
                  _ = g.x := by rw [h2, one_mul]
              · change -g.y + -g.y = g.y
                have h2 : (-1 : ZMod 3) + -1 = 1 := by decide
                calc
                  -g.y + -g.y = ((-1 : ZMod 3) + -1) * g.y := by ring
                  _ = g.y := by rw [h2, one_mul]
              · change 0 + 0 + (-g.x * -g.y - -g.y * -g.x) = 0; ring
            · simp
          rw [← hcomm]
          exact Subgroup.commutator_mem_commutator (Subgroup.mem_top _) (Subgroup.mem_top _)
        -- Second `⟨0, 0, g.z⟩ ∈ [Δ(27), Δ(27)]`, so `inl ⟨0, 0, g.z⟩ ∈ K`:
        have hz_mem : SemidirectProduct.inl (⟨0, 0, g.z⟩ : Delta27) ∈ K := by
          have hmem : (⟨0, 0, g.z⟩ : Delta27) ∈ commutator Delta27 := by
            rw [commutator_Delta27_eq_center, center_Delta27_eq_ker]
            rfl
          have hle : (commutator Delta27).map
              (SemidirectProduct.inl (N := Delta27) (G := BinaryTetrahedral)
                (φ := sl2F3ActionOnDelta27)) ≤ K := by
            change Subgroup.map _ ⁅(⊤ : Subgroup Delta27), ⊤⁆ ≤ ⁅(⊤ : Subgroup Sigma648), ⊤⁆
            rw [Subgroup.map_commutator]
            exact Subgroup.commutator_mono le_top le_top
          exact hle ⟨⟨0, 0, g.z⟩, hmem, rfl⟩
        have hdecomp : g = (⟨g.x, g.y, 0⟩ : Delta27) * ⟨0, 0, g.z⟩ := by
          ext
          · change g.x = g.x + 0; ring
          · change g.y = g.y + 0; ring
          · change g.z = 0 + g.z + (g.x * 0 - g.y * 0); ring
        rw [hdecomp, map_mul]
        exact K.mul_mem hxy_mem hz_mem
      -- Step 2: `s.right ∈ commutator BinaryTetrahedral`, so `inr s.right ∈ K`.
      have hright_comm : s.right ∈ commutator BinaryTetrahedral := by
        rw [MonoidHom.mem_ker] at hs
        have hker_of : s.right ∈ Group.Abelianization.of.ker := hs
        rwa [Group.Abelianization.ker_of] at hker_of
      have hinr_mem : SemidirectProduct.inr (N := Delta27) (G := BinaryTetrahedral)
          (φ := sl2F3ActionOnDelta27) s.right ∈ K := by
        have hle : (commutator BinaryTetrahedral).map
            (SemidirectProduct.inr (N := Delta27) (G := BinaryTetrahedral)
              (φ := sl2F3ActionOnDelta27)) ≤ K := by
          change Subgroup.map _ ⁅(⊤ : Subgroup BinaryTetrahedral), ⊤⁆ ≤
            ⁅(⊤ : Subgroup Sigma648), ⊤⁆
          rw [Subgroup.map_commutator]
          exact Subgroup.commutator_mono le_top le_top
        exact hle ⟨s.right, hright_comm, rfl⟩
      have hs_eq : s = SemidirectProduct.inl s.left * SemidirectProduct.inr s.right := by
        apply SemidirectProduct.ext <;> simp
      rw [hs_eq]
      exact K.mul_mem (hinl_mem s.left) hinr_mem
  have e : Group.Abelianization Sigma648 ≃* Group.Abelianization BinaryTetrahedral :=
    (QuotientGroup.quotientMulEquivOfEq hker).trans
      (QuotientGroup.quotientKerEquivOfSurjective qHom hsurj)
  rw [Nat.card_congr e.toEquiv, card_abelianization_BinaryTetrahedral]

/-! ### 7. Binary Icosahedral Group `2I ≅ SL(2, 𝔽₅)` (Order 120, Perfect, Non-Solvable) -/

/-- The binary icosahedral group `2I ≅ SL(2, 𝔽₅)` of order `120`. -/
abbrev BinaryIcosahedral := Matrix.SpecialLinearGroup (Fin 2) (ZMod 5)

theorem card_BinaryIcosahedral : Fintype.card BinaryIcosahedral = 120 := by
  rw [card_SL2_finfield (ZMod 5), ZMod.card]
  decide

private def e12 (t : ZMod 5) : BinaryIcosahedral :=
  ⟨!![1, t; 0, 1], by rw [Matrix.det_fin_two_of]; ring⟩

private def e21 (t : ZMod 5) : BinaryIcosahedral :=
  ⟨!![1, 0; t, 1], by rw [Matrix.det_fin_two_of]; ring⟩

private def diag23 : BinaryIcosahedral :=
  ⟨!![2, 0; 0, 3], by rw [Matrix.det_fin_two_of]; decide⟩

private lemma e12_mem_commutator (t : ZMod 5) : e12 t ∈ commutator BinaryIcosahedral := by
  have hcomm : ⁅diag23, e12 (2 * t)⁆ = e12 t := by
    rw [commutatorElement_def]
    have hdiag_inv : diag23⁻¹ = ⟨!![3, 0; 0, 2], by rw [Matrix.det_fin_two_of]; decide⟩ := by
      apply mul_left_cancel (a := diag23)
      rw [mul_inv_cancel]
      apply Subtype.ext
      ext i j; fin_cases i <;> fin_cases j <;> decide
    have he12_inv : (e12 (2 * t))⁻¹ = e12 (-(2 * t)) := by
      apply mul_left_cancel (a := e12 (2 * t))
      rw [mul_inv_cancel]
      apply Subtype.ext
      change (1 : Matrix (Fin 2) (Fin 2) (ZMod 5)) = (e12 (2 * t)).1 * (e12 (-(2 * t))).1
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [e12, Matrix.mul_apply, Fin.sum_univ_two]
    rw [hdiag_inv, he12_inv]
    apply Subtype.ext
    ext i j
    fin_cases t <;> fin_cases i <;> fin_cases j <;> decide
  rw [← hcomm]
  exact Subgroup.commutator_mem_commutator (Subgroup.mem_top _) (Subgroup.mem_top _)

private lemma e21_mem_commutator (t : ZMod 5) : e21 t ∈ commutator BinaryIcosahedral := by
  have hcomm : ⁅diag23⁻¹, e21 (2 * t)⁆ = e21 t := by
    rw [commutatorElement_def, inv_inv]
    have hdiag_inv : diag23⁻¹ = ⟨!![3, 0; 0, 2], by rw [Matrix.det_fin_two_of]; decide⟩ := by
      apply mul_left_cancel (a := diag23)
      rw [mul_inv_cancel]
      apply Subtype.ext
      ext i j; fin_cases i <;> fin_cases j <;> decide
    have he21_inv : (e21 (2 * t))⁻¹ = e21 (-(2 * t)) := by
      apply mul_left_cancel (a := e21 (2 * t))
      rw [mul_inv_cancel]
      apply Subtype.ext
      change (1 : Matrix (Fin 2) (Fin 2) (ZMod 5)) = (e21 (2 * t)).1 * (e21 (-(2 * t))).1
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [e21, Matrix.mul_apply, Fin.sum_univ_two]
    rw [hdiag_inv, he21_inv]
    apply Subtype.ext
    ext i j
    fin_cases t <;> fin_cases i <;> fin_cases j <;> decide
  rw [← hcomm]
  exact Subgroup.commutator_mem_commutator (Subgroup.mem_top _) (Subgroup.mem_top _)

/-- **Perfection of `2I ≅ SL(2, 𝔽₅)`**: `[2I, 2I] = 2I`. -/
theorem commutator_BinaryIcosahedral_eq_top : commutator BinaryIcosahedral = ⊤ := by
  rw [eq_top_iff]
  intro A _
  set K := commutator BinaryIcosahedral
  have hW : (⟨!![0, 1; -1, 0], by rw [Matrix.det_fin_two_of]; decide⟩ : BinaryIcosahedral) ∈ K := by
    have hfac : e12 1 * e21 (-1) * e12 1 =
        (⟨!![0, 1; -1, 0], by rw [Matrix.det_fin_two_of]; decide⟩ : BinaryIcosahedral) := by
      apply Subtype.ext; ext i j; fin_cases i <;> fin_cases j <;> decide
    rw [← hfac]
    exact K.mul_mem (K.mul_mem (e12_mem_commutator 1) (e21_mem_commutator (-1)))
      (e12_mem_commutator 1)
  have hdiag : ∀ (u : ZMod 5) (hu : u ≠ 0),
      (⟨!![u, 0; 0, u⁻¹], by rw [Matrix.det_fin_two_of]; field_simp [hu]; ring⟩ :
        BinaryIcosahedral) ∈ K := by
    intro u hu
    let W : BinaryIcosahedral := ⟨!![0, 1; -1, 0], by rw [Matrix.det_fin_two_of]; decide⟩
    have hWinv : W⁻¹ = ⟨!![0, -1; 1, 0], by rw [Matrix.det_fin_two_of]; decide⟩ := by
      apply mul_left_cancel (a := W)
      rw [mul_inv_cancel]
      apply Subtype.ext; ext i j; fin_cases i <;> fin_cases j <;> decide
    have hfac : e12 u * e21 (-u⁻¹) * e12 u * W⁻¹ =
        ⟨!![u, 0; 0, u⁻¹], by rw [Matrix.det_fin_two_of]; field_simp [hu]; ring⟩ := by
      rw [hWinv]
      apply Subtype.ext
      change (e12 u).1 * (e21 (-u⁻¹)).1 * (e12 u).1 * !![0, -1; 1, 0] = !![u, 0; 0, u⁻¹]
      ext i j
      fin_cases i <;> fin_cases j <;>
        simp [e12, e21, Matrix.mul_apply, Fin.sum_univ_two, hu]
    rw [← hfac]
    exact K.mul_mem (K.mul_mem (K.mul_mem (e12_mem_commutator u) (e21_mem_commutator (-u⁻¹)))
      (e12_mem_commutator u)) (K.inv_mem hW)
  have hdet : A.1 0 0 * A.1 1 1 - A.1 0 1 * A.1 1 0 = 1 := sl2_det_eq A
  by_cases ha : A.1 0 0 ≠ 0
  · let D : BinaryIcosahedral :=
      ⟨!![A.1 0 0, 0; 0, (A.1 0 0)⁻¹], by rw [Matrix.det_fin_two_of]; field_simp [ha]; ring⟩
    have hfac : e21 (A.1 1 0 * (A.1 0 0)⁻¹) * D * e12 ((A.1 0 0)⁻¹ * A.1 0 1) = A := by
      apply Subtype.ext
      change (e21 (A.1 1 0 * (A.1 0 0)⁻¹)).1 * D.1 * (e12 ((A.1 0 0)⁻¹ * A.1 0 1)).1 = A.1
      ext i j
      fin_cases i <;> fin_cases j <;>
        simp [e21, e12, D, Matrix.mul_apply, Fin.sum_univ_two]
      · field_simp [ha]
      · field_simp [ha]
      · have hd : A.1 0 0 * A.1 1 1 = 1 + A.1 0 1 * A.1 1 0 := eq_add_of_sub_eq hdet
        field_simp [ha]
        linear_combination -hd
    rw [← hfac]
    exact K.mul_mem (K.mul_mem (e21_mem_commutator _) (hdiag _ ha)) (e12_mem_commutator _)
  · have ha0 : A.1 0 0 = 0 := not_not.mp ha
    have hbc : A.1 0 1 * A.1 1 0 = -1 := by
      rw [ha0, zero_mul, zero_sub] at hdet
      exact neg_eq_iff_eq_neg.mp hdet
    have hb : A.1 0 1 ≠ 0 := by
      intro hb0
      rw [hb0, zero_mul] at hbc
      exact one_ne_zero (neg_eq_zero.mp hbc.symm)
    let D : BinaryIcosahedral :=
      ⟨!![A.1 0 1, 0; 0, (A.1 0 1)⁻¹], by rw [Matrix.det_fin_two_of]; field_simp [hb]; ring⟩
    let W : BinaryIcosahedral := ⟨!![0, 1; -1, 0], by rw [Matrix.det_fin_two_of]; decide⟩
    have hfac : D * W * e12 (-(A.1 0 1 * A.1 1 1)) = A := by
      apply Subtype.ext
      change D.1 * W.1 * (e12 (-(A.1 0 1 * A.1 1 1))).1 = A.1
      ext i j
      fin_cases i <;> fin_cases j <;>
        simp [D, W, e12, Matrix.mul_apply, Fin.sum_univ_two]
      · exact ha0.symm
      · field_simp [hb]
        linear_combination -hbc
      · field_simp [hb]
    rw [← hfac]
    exact K.mul_mem (K.mul_mem (hdiag _ hb) hW) (e12_mem_commutator _)

instance nontrivial_BinaryIcosahedral : Nontrivial BinaryIcosahedral := by
  refine ⟨⟨1, -1, ?_⟩⟩
  intro h
  have h00 := congrFun (congrFun (congrArg Subtype.val h) 0) 0
  revert h00
  decide

/-- `2I ≅ SL(2, 𝔽₅)` is not solvable. -/
theorem not_isSolvable_BinaryIcosahedral : ¬ Group.IsSolvable BinaryIcosahedral := by
  intro hsolv
  have hlt := Group.IsSolvable.commutator_lt_top_of_nontrivial BinaryIcosahedral
  rw [commutator_BinaryIcosahedral_eq_top] at hlt
  exact lt_irrefl _ hlt

/-- The abelianization of `2I` is trivial (`|2Iᵃᵇ| = 1`). -/
theorem card_abelianization_BinaryIcosahedral :
    Nat.card (Group.Abelianization BinaryIcosahedral) = 1 := by
  change Nat.card (BinaryIcosahedral ⧸ commutator BinaryIcosahedral) = 1
  rw [commutator_BinaryIcosahedral_eq_top]
  have : Subsingleton (BinaryIcosahedral ⧸ (⊤ : Subgroup BinaryIcosahedral)) := by
    refine ⟨fun x y => ?_⟩
    induction x using QuotientGroup.induction_on
    induction y using QuotientGroup.induction_on
    rw [QuotientGroup.eq]
    trivial
  exact Nat.card_eq_one_iff_unique.mpr ⟨inferInstance, inferInstance⟩

/-! ### 8. Direct Products `G₃` and `G⋆` -/

/-- The ungraded three-factor product `G₃ = 2I × Σ(216×3) × Δ(27)` (order `2,099,520`). -/
abbrev G3 := BinaryIcosahedral × Sigma648 × Delta27

/-- The minimal four-factor group `G⋆ = 2I × Σ(216×3) × Δ(27) × ℤ₃` (order `6,298,560`). -/
abbrev Gstar := BinaryIcosahedral × Sigma648 × Delta27 × Z3

theorem card_G3 : Fintype.card G3 = 2099520 := by
  rw [Fintype.card_prod, Fintype.card_prod, card_BinaryIcosahedral, card_Sigma648, card_Delta27]

theorem card_Gstar : Fintype.card Gstar = 6298560 := by
  rw [Fintype.card_prod, Fintype.card_prod, Fintype.card_prod,
    card_BinaryIcosahedral, card_Sigma648, card_Delta27, card_Z3]

/-- Abelianization of a direct product distributes: `(G₁ × G₂)ᵃᵇ ≃* G₁ᵃᵇ × G₂ᵃᵇ`. -/
private def abelianizationProdEquiv (G₁ G₂ : Type*) [Group G₁] [Group G₂] :
    Group.Abelianization (G₁ × G₂) ≃*
      Group.Abelianization G₁ × Group.Abelianization G₂ :=
  let f : Group.Abelianization (G₁ × G₂) →*
      Group.Abelianization G₁ × Group.Abelianization G₂ :=
    Group.Abelianization.lift
      (MonoidHom.prod
        (Group.Abelianization.of.comp (MonoidHom.fst G₁ G₂))
        (Group.Abelianization.of.comp (MonoidHom.snd G₁ G₂)))
  let g : Group.Abelianization G₁ × Group.Abelianization G₂ →*
      Group.Abelianization (G₁ × G₂) :=
    (Group.Abelianization.map (MonoidHom.inl G₁ G₂)).comp (MonoidHom.fst _ _) *
    (Group.Abelianization.map (MonoidHom.inr G₁ G₂)).comp (MonoidHom.snd _ _)
  { toFun := f
    invFun := g
    map_mul' := f.map_mul
    left_inv := fun x => by
      induction x using QuotientGroup.induction_on with | H p =>
      rcases p with ⟨a, b⟩
      change g (f (Group.Abelianization.of (a, b))) = Group.Abelianization.of (a, b)
      simp only [f, g, MonoidHom.mul_apply, MonoidHom.comp_apply,
        Group.Abelianization.lift_apply_of, MonoidHom.prod_apply, MonoidHom.coe_fst,
        MonoidHom.coe_snd, Group.Abelianization.map_of]
      rw [← map_mul]
      simp
    right_inv := fun ⟨x, y⟩ => by
      induction x using QuotientGroup.induction_on with | H a =>
      induction y using QuotientGroup.induction_on with | H b =>
      change f (Group.Abelianization.of (a, 1) * Group.Abelianization.of (1, b)) =
        (Group.Abelianization.of a, Group.Abelianization.of b)
      rw [map_mul]
      simp only [f, Group.Abelianization.lift_apply_of, MonoidHom.prod_apply,
        MonoidHom.comp_apply, MonoidHom.coe_fst, MonoidHom.coe_snd, map_one]
      ext <;> simp }

/-- Exact abelianization order of `G₃`: `|G₃ᵃᵇ| = |2Iᵃᵇ| · |Σ(216×3)ᵃᵇ| · |Δ(27)ᵃᵇ| = 1 · 3 · 9 = 27`. -/
theorem card_abelianization_G3 : Nat.card (Group.Abelianization G3) = 27 := by
  have e1 := abelianizationProdEquiv BinaryIcosahedral (Sigma648 × Delta27)
  have e2 := abelianizationProdEquiv Sigma648 Delta27
  rw [Nat.card_congr e1.toEquiv, Nat.card_prod, Nat.card_congr e2.toEquiv, Nat.card_prod,
    card_abelianization_BinaryIcosahedral, card_abelianization_Sigma648,
    card_abelianization_Delta27]

/-- Exact abelianization order of `G⋆`: `|G⋆ᵃᵇ| = |G₃ᵃᵇ| · |ℤ₃| = 27 · 3 = 81`. -/
theorem card_abelianization_Gstar : Nat.card (Group.Abelianization Gstar) = 81 := by
  have e1 := abelianizationProdEquiv BinaryIcosahedral (Sigma648 × Delta27 × Z3)
  have e2 := abelianizationProdEquiv Sigma648 (Delta27 × Z3)
  have e3 := abelianizationProdEquiv Delta27 Z3
  have hZ3 : Nat.card (Group.Abelianization Z3) = 3 := by
    have hcomm : commutator Z3 = ⊥ := eq_bot_iff.mpr (by
      rw [commutator_eq_closure, Subgroup.closure_le]
      rintro x ⟨a, b, rfl⟩
      simp [commutatorElement_def])
    have eZ : Group.Abelianization Z3 ≃* Z3 :=
      (QuotientGroup.quotientMulEquivOfEq hcomm).trans (QuotientGroup.quotientBot)
    rw [Nat.card_congr eZ.toEquiv, Nat.card_eq_fintype_card, card_Z3]
  rw [Nat.card_congr e1.toEquiv, Nat.card_prod, Nat.card_congr e2.toEquiv, Nat.card_prod,
    Nat.card_congr e3.toEquiv, Nat.card_prod,
    card_abelianization_BinaryIcosahedral, card_abelianization_Sigma648,
    card_abelianization_Delta27, hZ3]

end DiscretePhysics.FiniteDesignGroups

end
