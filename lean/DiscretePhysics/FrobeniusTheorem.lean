module

public import Mathlib.Analysis.Complex.Polynomial.Basic
public import Mathlib.Analysis.Quaternion
public import Mathlib.FieldTheory.Minpoly.Field
public import Mathlib.RingTheory.IntegralClosure.IsIntegral.Basic

/-!
# Frobenius's Theorem (1877)

We give a self-contained formal proof (following Palais 1968) of Frobenius's
classification theorem: every finite-dimensional associative division algebra
`D` over `ℝ` is `ℝ`-algebra isomorphic to `ℝ`, `ℂ`, or Hamilton's quaternions
`Quaternion ℝ` (`ℍ`).

This closes the real Wedderburn–Frobenius decomposition of `ℝ[G]`
(Paper I, Proposition 1.4) with zero external axioms and zero `sorry`s.
-/

public section

namespace DiscretePhysics

open Polynomial

section FrobeniusProof

variable {D : Type*} [DivisionRing D] [Algebra ℝ D]

/-- The set of pure imaginary elements of a real division algebra `D`:
elements whose square is a non-positive real scalar. -/
def pureImag (D : Type*) [DivisionRing D] [Algebra ℝ D] : Set D :=
  { x : D | ∃ r : ℝ, r ≤ 0 ∧ x ^ 2 = algebraMap ℝ D r }

private lemma algebraMap_real_injective : Function.Injective (algebraMap ℝ D) :=
  RingHom.injective (algebraMap ℝ D)

private lemma eq_zero_of_mem_pureImag_of_eq_algebraMap {x : D} {a : ℝ}
    (hx : x ∈ pureImag D) (ha : x = algebraMap ℝ D a) : x = 0 := by
  rcases hx with ⟨r, hr, hsq⟩
  have h1 : algebraMap ℝ D (a ^ 2) = algebraMap ℝ D r := by
    rw [map_pow, ← ha, hsq]
  have h2 : a ^ 2 = r := algebraMap_real_injective h1
  have ha0 : a = 0 := by nlinarith
  rw [ha, ha0, map_zero]

private lemma not_eq_algebraMap_of_mem_pureImag_ne_zero {x : D}
    (hx : x ∈ pureImag D) (hne : x ≠ 0) (a : ℝ) : x ≠ algebraMap ℝ D a := by
  intro ha
  exact hne (eq_zero_of_mem_pureImag_of_eq_algebraMap hx ha)

private lemma mem_pureImag_of_sq_eq_algebraMap_of_not_mem {x : D} {r : ℝ}
    (hnot : ∀ a : ℝ, x ≠ algebraMap ℝ D a) (hsq : x ^ 2 = algebraMap ℝ D r) :
    x ∈ pureImag D := by
  refine ⟨r, ?_, hsq⟩
  by_contra hr
  push Not at hr
  set s := Real.sqrt r
  have hs : s ^ 2 = r := Real.sq_sqrt (le_of_lt hr)
  have hprod : (x - algebraMap ℝ D s) * (x + algebraMap ℝ D s) = 0 := by
    have hcomm : x * algebraMap ℝ D s = algebraMap ℝ D s * x := (Algebra.commutes s x).symm
    calc
      (x - algebraMap ℝ D s) * (x + algebraMap ℝ D s)
          = x * x + x * algebraMap ℝ D s - algebraMap ℝ D s * x -
              algebraMap ℝ D s * algebraMap ℝ D s := by noncomm_ring
      _ = x ^ 2 - (algebraMap ℝ D s) ^ 2 := by rw [hcomm, sq, sq]; abel
      _ = algebraMap ℝ D r - algebraMap ℝ D (s ^ 2) := by rw [hsq, map_pow]
      _ = 0 := by rw [hs, sub_self]
  rcases mul_eq_zero.mp hprod with h1 | h2
  · exact hnot s (sub_eq_zero.mp h1)
  · exact hnot (-s) (by rw [map_neg]; exact eq_neg_of_add_eq_zero_left h2)

private lemma zero_mem_pureImag : (0 : D) ∈ pureImag D :=
  ⟨0, le_refl 0, by simp⟩

private lemma smul_mem_pureImag {x : D} (hx : x ∈ pureImag D) (t : ℝ) :
    t • x ∈ pureImag D := by
  rcases hx with ⟨r, hr, hsq⟩
  refine ⟨t ^ 2 * r, mul_nonpos_of_nonneg_of_nonpos (sq_nonneg t) hr, ?_⟩
  rw [smul_pow, hsq, Algebra.smul_def, ← map_mul]

private lemma neg_mem_pureImag {x : D} (hx : x ∈ pureImag D) : -x ∈ pureImag D := by
  simpa using smul_mem_pureImag hx (-1)

/-- In a finite-dimensional real division algebra, every element satisfies a
monic polynomial of degree at most 2 over `ℝ`, hence `x^2 = r • x + s`. -/
private lemma exists_quadratic_eq [Module.Finite ℝ D] (x : D) :
    ∃ r s : ℝ, x ^ 2 = r • x + algebraMap ℝ D s := by
  have hint : IsIntegral ℝ x := Algebra.IsIntegral.isIntegral x
  set p := minpoly ℝ x
  have hmonic : p.Monic := minpoly.monic hint
  have hp_ne : p ≠ 0 := hmonic.ne_zero
  have haeval : aeval x p = 0 := minpoly.aeval ℝ x
  have hirr : Irreducible p := by
    refine ⟨?_, ?_⟩
    · intro hu
      have hdeg := Polynomial.natDegree_eq_zero_of_isUnit hu
      have h1 : p = 1 := Polynomial.eq_one_of_monic_natDegree_zero hmonic hdeg
      simp [h1] at haeval
    · intro a b hab
      have ha_ne : a ≠ 0 := fun h => hp_ne (by rw [hab, h, zero_mul])
      have hb_ne : b ≠ 0 := fun h => hp_ne (by rw [hab, h, mul_zero])
      have hprod : aeval x a * aeval x b = 0 := by
        rw [← map_mul, ← hab, haeval]
      rcases mul_eq_zero.mp hprod with ha0 | hb0
      · right
        obtain ⟨c, hc⟩ := minpoly.dvd ℝ x ha0
        have hbc : b * c = 1 := by
          apply mul_left_cancel₀ ha_ne
          calc
            a * (b * c) = (a * b) * c := (mul_assoc a b c).symm
            _ = p * c := by rw [← hab]
            _ = a := hc.symm
            _ = a * 1 := (mul_one a).symm
        exact isUnit_iff_exists_inv.mpr ⟨c, hbc⟩
      · left
        obtain ⟨c, hc⟩ := minpoly.dvd ℝ x hb0
        have hac : a * c = 1 := by
          apply mul_left_cancel₀ hb_ne
          calc
            b * (a * c) = (a * b) * c := by ring
            _ = p * c := by rw [← hab]
            _ = b := hc.symm
            _ = b * 1 := (mul_one b).symm
        exact isUnit_iff_exists_inv.mpr ⟨c, hac⟩
  have hdeg_le : p.natDegree ≤ 2 := hirr.natDegree_le_two
  have hdeg_pos : 0 < p.natDegree := by
    by_contra h0
    have hdeg0 : p.natDegree = 0 := Nat.eq_zero_of_not_pos h0
    have h1 : p = 1 := Polynomial.eq_one_of_monic_natDegree_zero hmonic hdeg0
    simp [h1] at haeval
  interval_cases hdeg : p.natDegree
  · -- degree 1
    have hlc : p.coeff 1 = 1 := by
      have h := hmonic.coeff_natDegree
      rwa [hdeg] at h
    have hp_eq : p = X + C (p.coeff 0) := by
      have hsum := Polynomial.as_sum_range_C_mul_X_pow p
      rw [hdeg, Finset.sum_range_succ, Finset.sum_range_one] at hsum
      rw [hlc] at hsum
      rw [hsum]
      simp [add_comm]
    have hx_eq : x + algebraMap ℝ D (p.coeff 0) = 0 := by
      have h := haeval
      rw [hp_eq] at h
      simpa using h
    have hx_val : x = algebraMap ℝ D (-p.coeff 0) := by
      rw [map_neg]
      exact eq_neg_of_add_eq_zero_left hx_eq
    refine ⟨0, (-p.coeff 0) ^ 2, ?_⟩
    rw [zero_smul, zero_add, hx_val, map_pow]
  · -- degree 2
    have hlc : p.coeff 2 = 1 := by
      have h := hmonic.coeff_natDegree
      rwa [hdeg] at h
    have hp_eq : p = X ^ 2 + C (p.coeff 1) * X + C (p.coeff 0) := by
      have hsum := Polynomial.as_sum_range_C_mul_X_pow p
      rw [hdeg, Finset.sum_range_succ, Finset.sum_range_succ, Finset.sum_range_one] at hsum
      rw [hlc] at hsum
      rw [hsum]
      simp [add_comm, add_left_comm]
    have hx_eq : x ^ 2 + p.coeff 1 • x + algebraMap ℝ D (p.coeff 0) = 0 := by
      have h := haeval
      rw [hp_eq] at h
      simpa [Algebra.smul_def, add_assoc] using h
    refine ⟨-p.coeff 1, -p.coeff 0, ?_⟩
    rw [neg_smul, map_neg]
    have h1 : x ^ 2 = -(p.coeff 1 • x + algebraMap ℝ D (p.coeff 0)) :=
      eq_neg_of_add_eq_zero_left (by simpa [add_assoc] using hx_eq)
    rw [h1, neg_add]

/-- Every element of a finite-dimensional real division algebra decomposes as
`algebraMap ℝ D a + v` with `v ∈ pureImag D`. -/
private lemma exists_real_add_pureImag [Module.Finite ℝ D] (x : D) :
    ∃ (a : ℝ) (v : D), v ∈ pureImag D ∧ x = algebraMap ℝ D a + v := by
  by_cases hmem : ∃ a : ℝ, x = algebraMap ℝ D a
  · rcases hmem with ⟨a, ha⟩
    exact ⟨a, 0, zero_mem_pureImag, by simp [ha]⟩
  · push Not at hmem
    rcases exists_quadratic_eq x with ⟨r, s, hquad⟩
    set a : ℝ := r / 2
    set v : D := x - algebraMap ℝ D a
    have hv_not : ∀ b : ℝ, v ≠ algebraMap ℝ D b := by
      intro b hb
      apply hmem (b + a)
      rw [map_add, ← hb]
      simp [v]
    have hv_sq : v ^ 2 = algebraMap ℝ D (s + a ^ 2) := by
      have hcomm : x * algebraMap ℝ D a = algebraMap ℝ D a * x := (Algebra.commutes a x).symm
      have h2a : algebraMap ℝ D (2 * a) * x = r • x := by
        have : (2 : ℝ) * a = r := by ring
        rw [this, Algebra.smul_def]
      calc
        v ^ 2 = (x - algebraMap ℝ D a) * (x - algebraMap ℝ D a) := sq v
        _ = x * x - x * algebraMap ℝ D a - algebraMap ℝ D a * x +
              algebraMap ℝ D a * algebraMap ℝ D a := by noncomm_ring
        _ = x ^ 2 - (algebraMap ℝ D a * x + algebraMap ℝ D a * x) +
              (algebraMap ℝ D a) ^ 2 := by rw [hcomm, sq, sq]; abel
        _ = x ^ 2 - algebraMap ℝ D (2 * a) * x + algebraMap ℝ D (a ^ 2) := by
              rw [map_mul, map_ofNat, two_mul, add_mul, map_pow]
        _ = (r • x + algebraMap ℝ D s) - r • x + algebraMap ℝ D (a ^ 2) := by
              rw [hquad, h2a]
        _ = algebraMap ℝ D (s + a ^ 2) := by rw [map_add]; abel
    refine ⟨a, v, mem_pureImag_of_sq_eq_algebraMap_of_not_mem hv_not hv_sq, ?_⟩
    simp [v]

/-- Key Palais lemma: the set `pureImag D` is closed under addition. -/
private lemma add_mem_pureImag [Module.Finite ℝ D] {x y : D}
    (hx : x ∈ pureImag D) (hy : y ∈ pureImag D) : x + y ∈ pureImag D := by
  by_cases hx0 : x = 0
  · simpa [hx0] using hy
  by_cases hy0 : y = 0
  · simpa [hy0] using hx
  rcases hx with ⟨rx, hrx, hxsq⟩
  rcases hy with ⟨ry, hry, hysq⟩
  by_cases hdep : ∃ a b : ℝ, y = algebraMap ℝ D a + b • x
  · rcases hdep with ⟨a, b, hy_eq⟩
    have hcomm : algebraMap ℝ D a * (b • x) = (b • x) * algebraMap ℝ D a :=
      Algebra.commutes a (b • x)
    have hbx_sq : (b • x) ^ 2 = algebraMap ℝ D (b ^ 2 * rx) := by
      rw [smul_pow, hxsq, Algebra.smul_def, ← map_mul]
    have hy_sq' : y ^ 2 = algebraMap ℝ D (a ^ 2 + b ^ 2 * rx) + (2 * a * b) • x := by
      have hterm : algebraMap ℝ D a * (b • x) + algebraMap ℝ D a * (b • x) =
          (2 * a * b) • x := by
        rw [Algebra.smul_def, Algebra.smul_def, ← mul_assoc, ← map_mul, ← add_mul, ← map_add]
        have h2 : a * b + a * b = 2 * a * b := by ring
        rw [h2]
      calc
        y ^ 2 = (algebraMap ℝ D a + b • x) * (algebraMap ℝ D a + b • x) := by rw [hy_eq, sq]
        _ = algebraMap ℝ D a * algebraMap ℝ D a +
            algebraMap ℝ D a * (b • x) + (b • x) * algebraMap ℝ D a +
            (b • x) * (b • x) := by
              rw [add_mul, mul_add, mul_add]; abel
        _ = (algebraMap ℝ D a) ^ 2 + (algebraMap ℝ D a * (b • x) + algebraMap ℝ D a * (b • x)) +
            (b • x) ^ 2 := by rw [← hcomm, sq, sq]; abel
        _ = algebraMap ℝ D (a ^ 2) + (2 * a * b) • x + algebraMap ℝ D (b ^ 2 * rx) := by
              rw [map_pow, hterm, hbx_sq]
        _ = algebraMap ℝ D (a ^ 2 + b ^ 2 * rx) + (2 * a * b) • x := by
              rw [map_add]; abel
    have hlin : (2 * a * b) • x = algebraMap ℝ D (ry - (a ^ 2 + b ^ 2 * rx)) := by
      rw [map_sub, ← hysq, hy_sq']
      abel
    have hab0 : a = 0 ∨ b = 0 := by
      by_contra hne
      push Not at hne
      have h2ab : 2 * a * b ≠ 0 := mul_ne_zero (mul_ne_zero two_ne_zero hne.1) hne.2
      have hx_real : x = algebraMap ℝ D ((2 * a * b)⁻¹ * (ry - (a ^ 2 + b ^ 2 * rx))) := by
        calc
          x = (2 * a * b)⁻¹ • ((2 * a * b) • x) := by
                rw [smul_smul, inv_mul_cancel₀ h2ab, one_smul]
          _ = (2 * a * b)⁻¹ • algebraMap ℝ D (ry - (a ^ 2 + b ^ 2 * rx)) := by rw [hlin]
          _ = algebraMap ℝ D ((2 * a * b)⁻¹ * (ry - (a ^ 2 + b ^ 2 * rx))) := by
                rw [Algebra.smul_def, map_mul]
      exact not_eq_algebraMap_of_mem_pureImag_ne_zero ⟨rx, hrx, hxsq⟩ hx0 _ hx_real
    rcases hab0 with rfl | rfl
    · have : x + y = (1 + b) • x := by
        rw [hy_eq, map_zero, zero_add, add_smul, one_smul]
      rw [this]
      exact smul_mem_pureImag ⟨rx, hrx, hxsq⟩ (1 + b)
    · have : y = algebraMap ℝ D a := by simpa using hy_eq
      exact absurd this (not_eq_algebraMap_of_mem_pureImag_ne_zero ⟨ry, hry, hysq⟩ hy0 a)
  · push Not at hdep
    have hindep : ∀ r₁ r₂ s : ℝ, r₁ • x + r₂ • y = algebraMap ℝ D s → r₁ = 0 ∧ r₂ = 0 := by
      intro r₁ r₂ s heq
      have hr₂ : r₂ = 0 := by
        by_contra hr₂_ne
        have hy_eq : y = algebraMap ℝ D (r₂⁻¹ * s) + (-(r₂⁻¹ * r₁)) • x := by
          have h1 : r₂ • y = algebraMap ℝ D s - r₁ • x := eq_sub_of_add_eq' heq
          calc
            y = r₂⁻¹ • (r₂ • y) := by rw [smul_smul, inv_mul_cancel₀ hr₂_ne, one_smul]
            _ = r₂⁻¹ • (algebraMap ℝ D s - r₁ • x) := by rw [h1]
            _ = algebraMap ℝ D (r₂⁻¹ * s) + (-(r₂⁻¹ * r₁)) • x := by
                  rw [smul_sub, Algebra.smul_def, ← map_mul, smul_smul, neg_smul, sub_eq_add_neg]
        exact hdep (r₂⁻¹ * s) (-(r₂⁻¹ * r₁)) hy_eq
      refine ⟨?_, hr₂⟩
      by_contra hr₁_ne
      rw [hr₂, zero_smul, add_zero] at heq
      have hx_eq : x = algebraMap ℝ D (r₁⁻¹ * s) := by
        calc
          x = r₁⁻¹ • (r₁ • x) := by rw [smul_smul, inv_mul_cancel₀ hr₁_ne, one_smul]
          _ = r₁⁻¹ • algebraMap ℝ D s := by rw [heq]
          _ = algebraMap ℝ D (r₁⁻¹ * s) := by rw [Algebra.smul_def, map_mul]
      exact not_eq_algebraMap_of_mem_pureImag_ne_zero ⟨rx, hrx, hxsq⟩ hx0 _ hx_eq
    rcases exists_quadratic_eq (x + y) with ⟨r₁, s₁, hq1⟩
    rcases exists_quadratic_eq (x - y) with ⟨r₂, s₂, hq2⟩
    have hsum_lhs : (x + y) ^ 2 + (x - y) ^ 2 = algebraMap ℝ D (2 * rx + 2 * ry) := by
      calc
        (x + y) ^ 2 + (x - y) ^ 2
            = (x + y) * (x + y) + (x - y) * (x - y) := by rw [sq, sq]
        _ = (2 : ℝ) • x ^ 2 + (2 : ℝ) • y ^ 2 := by
              rw [sq, sq, two_smul, two_smul]; noncomm_ring
        _ = algebraMap ℝ D (2 * rx + 2 * ry) := by
              rw [hxsq, hysq, Algebra.smul_def, Algebra.smul_def, ← map_mul, ← map_mul, ← map_add]
    have hsum_rhs : (x + y) ^ 2 + (x - y) ^ 2 =
        (r₁ + r₂) • x + (r₁ - r₂) • y + algebraMap ℝ D (s₁ + s₂) := by
      rw [hq1, hq2, smul_add, smul_sub, add_smul, sub_smul, map_add]
      abel
    have hlin : (r₁ + r₂) • x + (r₁ - r₂) • y =
        algebraMap ℝ D (2 * rx + 2 * ry - (s₁ + s₂)) := by
      rw [map_sub, ← hsum_lhs, hsum_rhs]
      abel
    have ⟨hadd0, hsub0⟩ := hindep (r₁ + r₂) (r₁ - r₂) (2 * rx + 2 * ry - (s₁ + s₂)) hlin
    have hr₁0 : r₁ = 0 := by linarith
    have hxy_sq : (x + y) ^ 2 = algebraMap ℝ D s₁ := by
      simpa [hr₁0] using hq1
    have hxy_not : ∀ a : ℝ, x + y ≠ algebraMap ℝ D a := by
      intro a ha
      apply hdep a (-1)
      rw [neg_one_smul]
      exact eq_add_neg_iff_add_eq.mpr (by rw [add_comm]; exact ha)
    exact mem_pureImag_of_sq_eq_algebraMap_of_not_mem hxy_not hxy_sq

private lemma sub_mem_pureImag [Module.Finite ℝ D] {x y : D}
    (hx : x ∈ pureImag D) (hy : y ∈ pureImag D) : x - y ∈ pureImag D := by
  rw [sub_eq_add_neg]
  exact add_mem_pureImag hx (neg_mem_pureImag hy)

/-- The anticommutator of two pure imaginary elements is a real scalar `-2 * b`. -/
private lemma exists_anticomm_real [Module.Finite ℝ D] {x y : D}
    (hx : x ∈ pureImag D) (hy : y ∈ pureImag D) :
    ∃ b : ℝ, x * y + y * x = algebraMap ℝ D (-2 * b) := by
  rcases hx with ⟨rx, hrx, hxsq⟩
  rcases hy with ⟨ry, hry, hysq⟩
  rcases add_mem_pureImag ⟨rx, hrx, hxsq⟩ ⟨ry, hry, hysq⟩ with ⟨rxy, _, hxysq⟩
  refine ⟨-(rxy - rx - ry) / 2, ?_⟩
  have hscalar : -2 * (-(rxy - rx - ry) / 2) = rxy - rx - ry := by ring
  rw [hscalar, map_sub, map_sub, ← hxysq, ← hxsq, ← hysq, sq, sq, sq]
  noncomm_ring

/-- Any nonzero pure imaginary element can be rescaled to square to `-1`. -/
private lemma exists_unit_imag {x : D} (hx : x ∈ pureImag D) (hne : x ≠ 0) :
    ∃ (u : D) (t : ℝ), t ≠ 0 ∧ u = t • x ∧ u ∈ pureImag D ∧ u ^ 2 = -1 := by
  rcases hx with ⟨r, hr, hsq⟩
  have hr_neg : r < 0 := by
    apply lt_of_le_of_ne hr
    intro hr0
    rw [hr0, map_zero] at hsq
    exact hne (eq_zero_of_pow_eq_zero hsq)
  have hneg_pos : 0 < -r := neg_pos.mpr hr_neg
  set s := Real.sqrt (-r)
  have hs_pos : 0 < s := Real.sqrt_pos.mpr hneg_pos
  have hs_sq : s ^ 2 = -r := Real.sq_sqrt (le_of_lt hneg_pos)
  set t := s⁻¹
  have ht_ne : t ≠ 0 := inv_ne_zero (ne_of_gt hs_pos)
  refine ⟨t • x, t, ht_ne, rfl, smul_mem_pureImag ⟨r, hr, hsq⟩ t, ?_⟩
  rw [smul_pow, hsq, Algebra.smul_def, ← map_mul]
  have htr : t ^ 2 * r = -1 := by
    have hr_ne : r ≠ 0 := ne_of_lt hr_neg
    rw [inv_pow, hs_sq]
    field_simp [hr_ne]
  rw [htr, map_neg, map_one]

/-- **Frobenius's Theorem (1877)**: Every finite-dimensional associative division
algebra `D` over `ℝ` is `ℝ`-algebra isomorphic to `ℝ`, `ℂ`, or `Quaternion ℝ`. -/
theorem frobenius_division_algebra (D : Type*) [DivisionRing D] [Algebra ℝ D]
    [Module.Finite ℝ D] :
    Nonempty (D ≃ₐ[ℝ] ℝ) ∨ Nonempty (D ≃ₐ[ℝ] ℂ) ∨ Nonempty (D ≃ₐ[ℝ] Quaternion ℝ) := by
  by_cases hV0 : ∀ v ∈ pureImag D, v = 0
  · -- Case 1: D ≃ₐ[ℝ] ℝ
    left
    have hbij : Function.Bijective (Algebra.ofId ℝ D) := by
      refine ⟨RingHom.injective (Algebra.ofId ℝ D).toRingHom, ?_⟩
      intro x
      rcases exists_real_add_pureImag x with ⟨a, v, hv, rfl⟩
      refine ⟨a, ?_⟩
      simp [hV0 v hv]
    exact ⟨(AlgEquiv.ofBijective (Algebra.ofId ℝ D) hbij).symm⟩
  · push Not at hV0
    rcases hV0 with ⟨v₀, hv₀, hv₀_ne⟩
    rcases exists_unit_imag hv₀ hv₀_ne with ⟨i, _, _, _, hi_mem, hi_sq⟩
    have hi_mul : i * i = -1 := by simpa [sq] using hi_sq
    have hsmul_mul : ∀ (a b : ℝ) (x y : D), (a • x) * (b • y) = (a * b) • (x * y) := by
      intro a b x y
      rw [Algebra.smul_def, Algebra.smul_def, Algebra.smul_def, map_mul,
        mul_assoc, ← mul_assoc x, ← Algebra.commutes b x, mul_assoc, mul_assoc]
    have hmul_alg : ∀ (a b : ℝ) (x : D), algebraMap ℝ D a * (b • x) = (a * b) • x := by
      intro a b x
      rw [Algebra.smul_def, Algebra.smul_def, ← mul_assoc, ← map_mul]
    have halg_mul : ∀ (a b : ℝ) (x : D), (a • x) * algebraMap ℝ D b = (a * b) • x := by
      intro a b x
      rw [Algebra.smul_def, Algebra.smul_def, mul_assoc, ← Algebra.commutes b x,
        ← mul_assoc, ← map_mul]
    by_cases hV1 : ∀ v ∈ pureImag D, ∃ b : ℝ, v = b • i
    · -- Case 2: D ≃ₐ[ℝ] ℂ
      right; left
      let φ : ℂ →ₐ[ℝ] D :=
        { toFun := fun z => algebraMap ℝ D z.re + z.im • i
          map_one' := by simp
          map_mul' := fun z w => by
            simp only [Complex.mul_re, Complex.mul_im]
            have hexp :
                (algebraMap ℝ D z.re + z.im • i) * (algebraMap ℝ D w.re + w.im • i) =
                algebraMap ℝ D z.re * algebraMap ℝ D w.re +
                algebraMap ℝ D z.re * (w.im • i) +
                (z.im • i) * algebraMap ℝ D w.re +
                (z.im • i) * (w.im • i) := by
              rw [add_mul, mul_add, mul_add]; abel
            rw [hexp, hmul_alg, halg_mul, hsmul_mul, hi_mul, smul_neg,
              ← Algebra.algebraMap_eq_smul_one, map_sub, map_mul, add_smul]
            abel
          map_zero' := by simp
          map_add' := fun z w => by
            simp only [Complex.add_re, Complex.add_im, map_add, add_smul]
            abel
          commutes' := fun r => by simp }
      have hbij : Function.Bijective φ := by
        refine ⟨RingHom.injective φ.toRingHom, ?_⟩
        intro x
        rcases exists_real_add_pureImag x with ⟨a, v, hv, rfl⟩
        rcases hV1 v hv with ⟨b, rfl⟩
        exact ⟨⟨a, b⟩, rfl⟩
      exact ⟨(AlgEquiv.ofBijective φ hbij).symm⟩
    · -- Case 3: D ≃ₐ[ℝ] Quaternion ℝ
      right; right
      push Not at hV1
      rcases hV1 with ⟨w, hw_mem, hw_not⟩
      rcases exists_anticomm_real hw_mem hi_mem with ⟨bw, hbw⟩
      set w' : D := w - bw • i
      have hw'_mem : w' ∈ pureImag D := sub_mem_pureImag hw_mem (smul_mem_pureImag hi_mem bw)
      have hw'_ne : w' ≠ 0 := by
        intro h0
        exact hw_not bw (sub_eq_zero.mp h0)
      have hanti_same : ∀ (t : ℝ) (e : D), e * e = -1 →
          (t • e) * e + e * (t • e) = algebraMap ℝ D (-2 * t) := by
        intro t e he
        have h1 : (t • e) * e = -(algebraMap ℝ D t) := by
          rw [Algebra.smul_def, mul_assoc, he, mul_neg, mul_one]
        have h2 : e * (t • e) = -(algebraMap ℝ D t) := by
          rw [Algebra.smul_def, ← mul_assoc, ← Algebra.commutes t e, mul_assoc, he, mul_neg, mul_one]
        rw [h1, h2, map_mul, map_neg, map_ofNat, neg_mul, two_mul, neg_add]
      have hanti_diff : ∀ (t : ℝ) (e₁ e₂ : D), e₁ * e₂ + e₂ * e₁ = 0 →
          (t • e₁) * e₂ + e₂ * (t • e₁) = 0 := by
        intro t e₁ e₂ h0
        rw [Algebra.smul_def, mul_assoc, ← mul_assoc e₂, ← Algebra.commutes t e₂,
          mul_assoc, ← mul_add, h0, mul_zero]
      have hw'_anti : w' * i + i * w' = 0 := by
        calc
          w' * i + i * w' = (w * i + i * w) - ((bw • i) * i + i * (bw • i)) := by
            simp only [w']; noncomm_ring
          _ = algebraMap ℝ D (-2 * bw) - algebraMap ℝ D (-2 * bw) := by
            rw [hbw, hanti_same bw i hi_mul]
          _ = 0 := sub_self _
      rcases exists_unit_imag hw'_mem hw'_ne with ⟨j, tj, _, hj_eq, hj_mem, hj_sq⟩
      have hj_mul : j * j = -1 := by simpa [sq] using hj_sq
      have hij_anti : j * i + i * j = 0 := by
        rw [hj_eq]
        exact hanti_diff tj w' i hw'_anti
      have hji : j * i = -(i * j) := eq_neg_of_add_eq_zero_left hij_anti
      set k : D := i * j
      have hk_mul : k * k = -1 := by
        calc
          k * k = i * (j * i) * j := by simp only [k, mul_assoc]
          _ = i * (-(i * j)) * j := by rw [hji]
          _ = -((i * i) * (j * j)) := by noncomm_ring
          _ = -1 := by rw [hi_mul, hj_mul]; simp
      have hk_mem : k ∈ pureImag D := ⟨-1, by norm_num, by rw [sq, hk_mul, map_neg, map_one]⟩
      have hik : i * k = -j := by
        calc
          i * k = (i * i) * j := by simp only [k, mul_assoc]
          _ = -j := by rw [hi_mul]; simp
      have hki : k * i = j := by
        calc
          k * i = i * (j * i) := by simp only [k, mul_assoc]
          _ = i * (-(i * j)) := by rw [hji]
          _ = -((i * i) * j) := by noncomm_ring
          _ = j := by rw [hi_mul]; simp
      have hjk : j * k = i := by
        calc
          j * k = (j * i) * j := by simp only [k, mul_assoc]
          _ = (-(i * j)) * j := by rw [hji]
          _ = -(i * (j * j)) := by noncomm_ring
          _ = i := by rw [hj_mul]; simp
      have hkj : k * j = -i := by
        calc
          k * j = i * (j * j) := by simp only [k, mul_assoc]
          _ = -i := by rw [hj_mul]; simp
      -- Every pure imaginary element lies in span_ℝ {i, j, k}
      have hspan : ∀ u ∈ pureImag D, ∃ b c d : ℝ, u = b • i + c • j + d • k := by
        intro u hu
        rcases exists_anticomm_real hu hi_mem with ⟨b, hb⟩
        rcases exists_anticomm_real hu hj_mem with ⟨c, hc⟩
        rcases exists_anticomm_real hu hk_mem with ⟨d, hd⟩
        set z : D := u - b • i - c • j - d • k
        have hzi : z * i + i * z = 0 := by
          have h1 := hanti_same b i hi_mul
          have h2 := hanti_diff c j i hij_anti
          have h3 := hanti_diff d k i (by rw [hki, hik]; abel)
          calc
            z * i + i * z = (u * i + i * u) - ((b • i) * i + i * (b • i)) -
                ((c • j) * i + i * (c • j)) - ((d • k) * i + i * (d • k)) := by
              simp only [z]; noncomm_ring
            _ = algebraMap ℝ D (-2 * b) - algebraMap ℝ D (-2 * b) - 0 - 0 := by
              rw [hb, h1, h2, h3]
            _ = 0 := by abel
        have hzj : z * j + j * z = 0 := by
          have h1 := hanti_diff b i j (by rw [add_comm]; exact hij_anti)
          have h2 := hanti_same c j hj_mul
          have h3 := hanti_diff d k j (by rw [hkj, hjk]; abel)
          calc
            z * j + j * z = (u * j + j * u) - ((b • i) * j + j * (b • i)) -
                ((c • j) * j + j * (c • j)) - ((d • k) * j + j * (d • k)) := by
              simp only [z]; noncomm_ring
            _ = algebraMap ℝ D (-2 * c) - 0 - algebraMap ℝ D (-2 * c) - 0 := by
              rw [hc, h1, h2, h3]
            _ = 0 := by abel
        have hzk : z * k + k * z = 0 := by
          have h1 := hanti_diff b i k (by rw [hik, hki]; abel)
          have h2 := hanti_diff c j k (by rw [hjk, hkj]; abel)
          have h3 := hanti_same d k hk_mul
          calc
            z * k + k * z = (u * k + k * u) - ((b • i) * k + k * (b • i)) -
                ((c • j) * k + k * (c • j)) - ((d • k) * k + k * (d • k)) := by
              simp only [z]; noncomm_ring
            _ = algebraMap ℝ D (-2 * d) - 0 - 0 - algebraMap ℝ D (-2 * d) := by
              rw [hd, h1, h2, h3]
            _ = 0 := by abel
        have hzi' : z * i = -(i * z) := eq_neg_of_add_eq_zero_left hzi
        have hzj' : z * j = -(j * z) := eq_neg_of_add_eq_zero_left hzj
        have hzk_comm : z * k = k * z := by
          calc
            z * k = (z * i) * j := by simp only [k, mul_assoc]
            _ = (-(i * z)) * j := by rw [hzi']
            _ = -(i * (z * j)) := by noncomm_ring
            _ = -(i * (-(j * z))) := by rw [hzj']
            _ = k * z := by simp only [k]; noncomm_ring
        have h2kz : (2 : D) * (k * z) = 0 := by
          calc
            (2 : D) * (k * z) = k * z + k * z := two_mul (k * z)
            _ = z * k + k * z := by rw [hzk_comm]
            _ = 0 := hzk
        have h2ne : (2 : D) ≠ 0 := by
          intro h2
          have h2' : algebraMap ℝ D 2 = algebraMap ℝ D 0 := by
            rw [map_ofNat, map_zero]
            exact h2
          have : (2 : ℝ) = 0 := algebraMap_real_injective h2'
          norm_num at this
        have hkz0 : k * z = 0 := (mul_eq_zero.mp h2kz).resolve_left h2ne
        have hk_ne : k ≠ 0 := by
          intro hk0
          rw [hk0, zero_mul] at hk_mul
          exact one_ne_zero (neg_eq_zero.mp hk_mul.symm)
        have hz0 : z = 0 := (mul_eq_zero.mp hkz0).resolve_left hk_ne
        refine ⟨b, c, d, ?_⟩
        have hsub : u - (b • i + c • j + d • k) = 0 := by
          calc
            u - (b • i + c • j + d • k) = u - b • i - c • j - d • k := by abel
            _ = 0 := hz0
        exact sub_eq_zero.mp hsub
      -- Construct the ℝ-algebra isomorphism Quaternion ℝ ≃ₐ[ℝ] D
      let ψ : Quaternion ℝ →ₐ[ℝ] D :=
        { toFun := fun q => algebraMap ℝ D q.re + q.imI • i + q.imJ • j + q.imK • k
          map_one' := by simp
          map_zero' := by simp
          map_add' := fun p q => by
            simp only [Quaternion.re_add, Quaternion.imI_add, Quaternion.imJ_add,
              Quaternion.imK_add, map_add, add_smul]
            abel
          commutes' := fun r => by simp
          map_mul' := fun p q => by
            simp only [Quaternion.re_mul, Quaternion.imI_mul, Quaternion.imJ_mul,
              Quaternion.imK_mul]
            have h_rhs :
                (algebraMap ℝ D p.re + p.imI • i + p.imJ • j + p.imK • k) *
                (algebraMap ℝ D q.re + q.imI • i + q.imJ • j + q.imK • k) =
                algebraMap ℝ D (p.re * q.re - p.imI * q.imI - p.imJ * q.imJ - p.imK * q.imK) +
                (p.re * q.imI + p.imI * q.re + p.imJ * q.imK - p.imK * q.imJ) • i +
                (p.re * q.imJ - p.imI * q.imK + p.imJ * q.re + p.imK * q.imI) • j +
                (p.re * q.imK + p.imI * q.imJ - p.imJ * q.imI + p.imK * q.re) • k := by
              have hexpand :
                  (algebraMap ℝ D p.re + p.imI • i + p.imJ • j + p.imK • k) *
                  (algebraMap ℝ D q.re + q.imI • i + q.imJ • j + q.imK • k) =
                  algebraMap ℝ D p.re * algebraMap ℝ D q.re +
                  algebraMap ℝ D p.re * (q.imI • i) +
                  algebraMap ℝ D p.re * (q.imJ • j) +
                  algebraMap ℝ D p.re * (q.imK • k) +
                  (p.imI • i) * algebraMap ℝ D q.re +
                  (p.imI • i) * (q.imI • i) +
                  (p.imI • i) * (q.imJ • j) +
                  (p.imI • i) * (q.imK • k) +
                  (p.imJ • j) * algebraMap ℝ D q.re +
                  (p.imJ • j) * (q.imI • i) +
                  (p.imJ • j) * (q.imJ • j) +
                  (p.imJ • j) * (q.imK • k) +
                  (p.imK • k) * algebraMap ℝ D q.re +
                  (p.imK • k) * (q.imI • i) +
                  (p.imK • k) * (q.imJ • j) +
                  (p.imK • k) * (q.imK • k) := by
                simp only [add_mul, mul_add]
                abel
              rw [hexpand]
              have hij_eq : i * j = k := rfl
              simp only [hmul_alg, halg_mul, hsmul_mul, hi_mul, hj_mul, hk_mul,
                hji, hij_eq, hik, hki, hjk, hkj, smul_neg, ← Algebra.algebraMap_eq_smul_one,
                map_sub, map_mul, add_smul, sub_smul]
              abel
            exact h_rhs.symm }
      have hbij : Function.Bijective ψ := by
        refine ⟨RingHom.injective ψ.toRingHom, ?_⟩
        intro x
        rcases exists_real_add_pureImag x with ⟨a, v, hv, rfl⟩
        rcases hspan v hv with ⟨b, c, d, rfl⟩
        exact ⟨⟨a, b, c, d⟩, by simp [ψ, add_assoc]⟩
      exact ⟨(AlgEquiv.ofBijective ψ hbij).symm⟩

end FrobeniusProof

end DiscretePhysics

end
