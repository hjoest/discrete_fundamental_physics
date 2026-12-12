module

public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
public import Mathlib.Analysis.SpecialFunctions.Stirling
public import Mathlib.Analysis.SpecialFunctions.Log.Basic
public import Mathlib.Analysis.SpecialFunctions.Log.Deriv
public import Mathlib.Analysis.SpecialFunctions.Sqrt
public import Mathlib.Analysis.Complex.ExponentialBounds
public import Mathlib.Data.Matrix.Basic
public import Mathlib.Data.ZMod.Basic
public import Mathlib.Combinatorics.SimpleGraph.Basic
public import Mathlib.Tactic
public import DiscretePhysics.Paper7

/-!
# Paper VIII: Non-Perturbative `2I` Spin-Foam Asymptotics, Horizon Microstates, Unitary Page Curves, and Unweighted Poset Measures

Lean 4 formalization of the five main theorems and accompanying structural results of
Companion Paper VIII (`docs/paper8.tex`), built directly on Papers I--VII (`DiscretePhysics.Paper1Section1`
through `DiscretePhysics.Paper7`).
-/

namespace DiscretePhysics.Paper8

open scoped BigOperators Matrix ComplexConjugate
open DiscretePhysics.Paper2 DiscretePhysics.Paper3 DiscretePhysics.Paper6

/-! ## Golden ratio & basic real bounds -/

/-- Golden ratio `φ = (1 + √5) / 2` (reusing `Paper2.phi`). -/
public noncomputable abbrev phi : ℝ := Paper2.phi

lemma phi_sq : phi ^ 2 = phi + 1 := by
  unfold phi Paper2.phi
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  nlinarith

lemma phi_pos : 0 < phi := by
  unfold phi Paper2.phi
  have : 0 < Real.sqrt 5 := Real.sqrt_pos.mpr (by norm_num)
  linarith

lemma phi_gt : (1.618033 : ℝ) < phi := by
  unfold phi Paper2.phi
  have h5 : (2.236066 : ℝ) < Real.sqrt 5 := by
    rw [Real.lt_sqrt (by norm_num)]
    norm_num
  linarith

lemma phi_lt : phi < (1.618035 : ℝ) := by
  unfold phi Paper2.phi
  have h5 : Real.sqrt 5 < (2.23607 : ℝ) := by
    rw [Real.sqrt_lt' (by norm_num)]
    norm_num
  linarith

lemma golden_toReal_mk (a b : ℤ) : GoldenInt.toReal ⟨a, b⟩ = (a : ℝ) + (b : ℝ) * phi := rfl

lemma golden_toReal_phiG : GoldenInt.toReal GoldenInt.phiG = phi := by
  change (0 : ℤ) + (1 : ℤ) * phi = phi
  norm_num

lemma golden_toReal_neg_phiG : GoldenInt.toReal (-GoldenInt.phiG) = -phi := by
  rw [map_neg, golden_toReal_phiG]

lemma golden_toReal_phiInvG : GoldenInt.toReal GoldenInt.phiInvG = phi⁻¹ := by
  have hp : phi ≠ 0 := ne_of_gt phi_pos
  have hsq := phi_sq
  have h2 : phi - 1 = phi⁻¹ := by
    field_simp [hp]
    nlinarith
  change ((-1 : ℤ) : ℝ) + ((1 : ℤ) : ℝ) * phi = phi⁻¹
  linarith

lemma golden_toReal_ofInt (n : ℤ) : GoldenInt.toReal (GoldenInt.ofInt n) = (n : ℝ) := by
  change (n : ℝ) + ((0 : ℤ) : ℝ) * phi = (n : ℝ)
  simp

/-! ## Section 2.1: Coarse-Grained `2I` Spin-Foam Asymptotics & Klein Aliasing (Theorem 2.1) -/

/-- Linear-time `O(n)` tail-recursive Chebyshev evaluator for `su2CharG n x` in `GoldenInt`. -/
def su2CharGLoop (x : GoldenInt) : ℕ → GoldenInt → GoldenInt → GoldenInt
  | 0, a, _ => a
  | k + 1, a, b => su2CharGLoop x k b (x * b - a)

/-- Linear-time `O(n)` evaluator equal to `su2CharG n x`. -/
def su2CharGFast (n : ℕ) (x : GoldenInt) : GoldenInt :=
  su2CharGLoop x n 1 x

lemma su2CharGLoop_eq (x : GoldenInt) :
    ∀ k n : ℕ, su2CharGLoop x k (su2CharG n x) (su2CharG (n + 1) x) = su2CharG (n + k) x := by
  intro k
  induction k with
  | zero => intro n; simp [su2CharGLoop]
  | succ k ih =>
    intro n
    simp only [su2CharGLoop]
    have hstep : x * su2CharG (n + 1) x - su2CharG n x = su2CharG (n + 2) x := rfl
    rw [hstep, ih (n + 1)]
    congr 1
    omega

lemma su2CharG_eq_fast (n : ℕ) (x : GoldenInt) : su2CharG n x = su2CharGFast n x := by
  unfold su2CharGFast
  have h := su2CharGLoop_eq x n 0
  simpa [su2CharG] using h.symm

lemma vertexSum2I_fast_class (twoSpins : List ℕ) :
    vertexSum2I twoSpins =
      (twoSpins.map fun tj => su2CharGFast tj ⟨2, 0⟩).prod +
      (twoSpins.map fun tj => su2CharGFast tj ⟨-2, 0⟩).prod +
      GoldenInt.ofInt 12 * (twoSpins.map fun tj => su2CharGFast tj ⟨0, 1⟩).prod +
      GoldenInt.ofInt 12 * (twoSpins.map fun tj => su2CharGFast tj ⟨0, -1⟩).prod +
      GoldenInt.ofInt 20 * (twoSpins.map fun tj => su2CharGFast tj ⟨1, 0⟩).prod +
      GoldenInt.ofInt 20 * (twoSpins.map fun tj => su2CharGFast tj ⟨-1, 0⟩).prod +
      GoldenInt.ofInt 12 * (twoSpins.map fun tj => su2CharGFast tj ⟨-1, 1⟩).prod +
      GoldenInt.ofInt 12 * (twoSpins.map fun tj => su2CharGFast tj ⟨1, -1⟩).prod +
      GoldenInt.ofInt 30 * (twoSpins.map fun tj => su2CharGFast tj ⟨0, 0⟩).prod := by
  rw [vertexSum2I_eq_class_sum]
  simp only [su2CharG_eq_fast]

/-- Exact `SU(2)` spin-`J` real character `χ_J(θ) = sin((2J+1)θ) / sin(θ)` evaluated at
half-angle `θ` (`θ ∈ (0, π)`), with value `2J + 1` at `θ = 0` and `(-1)^{2J}(2J + 1)` at `θ = π`. -/
public noncomputable def su2CharReal (J : ℕ) (θ : ℝ) : ℝ :=
  if Real.sin θ = 0 then (2 * J + 1 : ℝ)
  else Real.sin ((2 * J + 1 : ℝ) * θ) / Real.sin θ

/-- Rigid-`2I` equilateral `3`-valent intertwiner multiplicity `N_{2I}(J, J, J)` for integer
spin `J : ℕ`, expressed over the 9 conjugacy classes of `2I`. -/
public noncomputable def rigid2IMult (J : ℕ) : ℝ :=
  (1 / 120 : ℝ) *
    (2 * (2 * J + 1 : ℝ) ^ 3 +
     24 * (su2CharReal J (Real.pi / 5)) ^ 3 +
     40 * (su2CharReal J (Real.pi / 3)) ^ 3 +
     24 * (su2CharReal J (2 * Real.pi / 5)) ^ 3 +
     30 * (su2CharReal J (Real.pi / 2)) ^ 3)

/-- Exact rational equilateral Racah `6j` symbol `{2 2 2; 2 2 2}` in `ℚ`. -/
public def racah6jEqJ2 : ℚ :=
  (1 / 630 : ℚ) ^ 2 *
    (((Nat.factorial 7 : ℚ) /
        ((Nat.factorial 0) ^ 4 * (Nat.factorial 2) ^ 3)) -
     ((Nat.factorial 8 : ℚ) /
        ((Nat.factorial 1) ^ 4 * (Nat.factorial 1) ^ 3)) +
     ((Nat.factorial 9 : ℚ) /
        ((Nat.factorial 2) ^ 4 * (Nat.factorial 0) ^ 3)))

lemma sin_pi_div_five_pos : 0 < Real.sin (Real.pi / 5) :=
  Real.sin_pos_of_pos_of_lt_pi (by positivity) (by linarith [Real.pi_pos])

lemma sin_pi_div_five_le_others :
    Real.sin (Real.pi / 5) ≤ Real.sin (Real.pi / 3) ∧
    Real.sin (Real.pi / 5) ≤ Real.sin (2 * Real.pi / 5) ∧
    Real.sin (Real.pi / 5) ≤ Real.sin (Real.pi / 2) := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have h1 : Real.sin (Real.pi / 5) ≤ Real.sin (Real.pi / 3) :=
    Real.sin_le_sin_of_le_of_le_pi_div_two (by linarith) (by linarith) (by linarith)
  have h2 : Real.sin (Real.pi / 5) ≤ Real.sin (2 * Real.pi / 5) :=
    Real.sin_le_sin_of_le_of_le_pi_div_two (by linarith) (by linarith) (by linarith)
  have h3 : Real.sin (Real.pi / 5) ≤ Real.sin (Real.pi / 2) :=
    Real.sin_le_sin_of_le_of_le_pi_div_two (by linarith) (by linarith) (by linarith)
  exact ⟨h1, h2, h3⟩

lemma abs_su2CharReal_le (J : ℕ) {θ : ℝ} (hθ : Real.sin (Real.pi / 5) ≤ Real.sin θ) :
    |su2CharReal J θ| ≤ 1 / Real.sin (Real.pi / 5) := by
  have hs_pos : 0 < Real.sin (Real.pi / 5) := sin_pi_div_five_pos
  have hst_pos : 0 < Real.sin θ := lt_of_lt_of_le hs_pos hθ
  have hst_ne : Real.sin θ ≠ 0 := ne_of_gt hst_pos
  simp only [su2CharReal, hst_ne, ↓reduceIte, abs_div, abs_of_pos hst_pos]
  calc |Real.sin ((2 * J + 1 : ℝ) * θ)| / Real.sin θ
      ≤ 1 / Real.sin θ := by
        apply div_le_div_of_nonneg_right (Real.abs_sin_le_one _) (le_of_lt hst_pos)
    _ ≤ 1 / Real.sin (Real.pi / 5) := by
        exact one_div_le_one_div_of_le hs_pos hθ

/-- Exact trigonometric identity `sin(13π/5) / (13 sin(π/5)) = φ / 13` for Klein's `j = 6`
aliasing eigenvalue on the minimal-angle conjugacy class `12_a`. -/
lemma klein_j6_trig_eigenvalue :
    Real.sin (13 * Real.pi / 5) / (13 * Real.sin (Real.pi / 5)) = phi / 13 := by
  have hs : Real.sin (Real.pi / 5) ≠ 0 := ne_of_gt sin_pi_div_five_pos
  have hper : Real.sin (13 * Real.pi / 5) = Real.sin (3 * Real.pi / 5) := by
    have : (13 * Real.pi / 5 : ℝ) = 3 * Real.pi / 5 + 2 * Real.pi := by ring
    rw [this, Real.sin_add_two_pi]
  have h3 : Real.sin (3 * Real.pi / 5) = Real.sin (Real.pi / 5) * (4 * Real.cos (Real.pi / 5) ^ 2 - 1) := by
    have harg : (3 * Real.pi / 5 : ℝ) = 3 * (Real.pi / 5) := by ring
    rw [harg, Real.sin_three_mul]
    have hsin2 : Real.sin (Real.pi / 5) ^ 2 = 1 - Real.cos (Real.pi / 5) ^ 2 := by
      linarith [Real.sin_sq_add_cos_sq (Real.pi / 5)]
    rw [show Real.sin (Real.pi / 5) ^ 3 = Real.sin (Real.pi / 5) * Real.sin (Real.pi / 5) ^ 2 by ring,
        hsin2]
    ring
  have hcos : Real.cos (Real.pi / 5) = phi / 2 := by
    rw [Real.cos_pi_div_five]
    unfold phi Paper2.phi
    ring
  rw [hper, h3, hcos]
  have hsq : phi ^ 2 = phi + 1 := phi_sq
  field_simp [hs]
  nlinarith

/-- Theorem 2.1 (Paper VIII): Rigid-`2I` vertex aliasing (`J = 1/2 .. 12`), uniform `O(1)`
asymptotic error bound `|N_{2I}(J, J, J) - (2J+1)^3 / 60| ≤ 118 / (120 sin(π/5)^3)` for all
integer `J`, exact Racah `6j` at `J = 2` (`-3/70`), and exponential Klein `j = 6` Haar restoration
`(φ/13)^K → 0` on `K`-link `12_a` bundles. -/
public theorem thm_2_1_spinfoam_aliasing_and_haar :
    (vertexSum2I [1, 1, 1] = GoldenInt.ofInt 0 ∧
     vertexSum2I [2, 2, 2] = GoldenInt.ofInt 120 ∧
     vertexSum2I [3, 3, 3] = GoldenInt.ofInt 0 ∧
     vertexSum2I [4, 4, 4] = GoldenInt.ofInt 240 ∧
     vertexSum2I [6, 6, 6] = GoldenInt.ofInt (120 * 5) ∧
     vertexSum2I [8, 8, 8] = GoldenInt.ofInt (120 * 12) ∧
     vertexSum2I [12, 12, 12] = GoldenInt.ofInt (120 * 38) ∧
     vertexSum2I [16, 16, 16] = GoldenInt.ofInt (120 * 81) ∧
     vertexSum2I [20, 20, 20] = GoldenInt.ofInt (120 * 155) ∧
     vertexSum2I [24, 24, 24] = GoldenInt.ofInt (120 * 261)) ∧
    (∀ J : ℕ, |rigid2IMult J - (2 * J + 1 : ℝ) ^ 3 / 60| ≤
      118 / (120 * Real.sin (Real.pi / 5) ^ 3)) ∧
    racah6jEqJ2 = -3 / 70 ∧
    (su2CharG 12 ⟨0, 1⟩ = ⟨0, 1⟩ ∧
     Real.sin (13 * Real.pi / 5) / (13 * Real.sin (Real.pi / 5)) = phi / 13 ∧
     (0.1244 : ℝ) < phi / 13 ∧ phi / 13 < (0.1245 : ℝ) ∧
     Filter.Tendsto (fun K : ℕ => (phi / 13) ^ K) Filter.atTop (nhds 0) ∧
     (phi / 13) ^ 4 < (2.5e-4 : ℝ) ∧
     (phi / 13) ^ 8 < (6e-8 : ℝ) ∧
     (phi / 13) ^ 12 < (1.5e-11 : ℝ)) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
      (rw [vertexSum2I_fast_class];
       ext <;> simp [su2CharGFast, su2CharGLoop, GoldenInt.ofInt])
  · intro J
    have hle := sin_pi_div_five_le_others
    have h1 := abs_su2CharReal_le J (le_refl _)
    have h2 := abs_su2CharReal_le J hle.1
    have h3 := abs_su2CharReal_le J hle.2.1
    have h4 := abs_su2CharReal_le J hle.2.2
    have hpow : ∀ x : ℝ, |x| ≤ 1 / Real.sin (Real.pi / 5) →
        |x ^ 3| ≤ 1 / Real.sin (Real.pi / 5) ^ 3 := by
      intro x hx
      rw [abs_pow]
      have hnonneg : 0 ≤ |x| := abs_nonneg x
      have hpos : 0 ≤ 1 / Real.sin (Real.pi / 5) :=
        div_nonneg (by norm_num) (le_of_lt sin_pi_div_five_pos)
      calc |x| ^ 3 ≤ (1 / Real.sin (Real.pi / 5)) ^ 3 := by gcongr
        _ = 1 / Real.sin (Real.pi / 5) ^ 3 := by rw [one_div_pow]
    have hp1 := hpow _ h1
    have hp2 := hpow _ h2
    have hp3 := hpow _ h3
    have hp4 := hpow _ h4
    have hdiff : rigid2IMult J - (2 * J + 1 : ℝ) ^ 3 / 60 =
        (1 / 120 : ℝ) *
          (24 * (su2CharReal J (Real.pi / 5)) ^ 3 +
           40 * (su2CharReal J (Real.pi / 3)) ^ 3 +
           24 * (su2CharReal J (2 * Real.pi / 5)) ^ 3 +
           30 * (su2CharReal J (Real.pi / 2)) ^ 3) := by
      unfold rigid2IMult
      ring
    rw [hdiff, abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 1 / 120)]
    have htri1 := abs_add_le
      (24 * (su2CharReal J (Real.pi / 5)) ^ 3 + 40 * (su2CharReal J (Real.pi / 3)) ^ 3 +
       24 * (su2CharReal J (2 * Real.pi / 5)) ^ 3)
      (30 * (su2CharReal J (Real.pi / 2)) ^ 3)
    have htri2 := abs_add_le
      (24 * (su2CharReal J (Real.pi / 5)) ^ 3 + 40 * (su2CharReal J (Real.pi / 3)) ^ 3)
      (24 * (su2CharReal J (2 * Real.pi / 5)) ^ 3)
    have htri3 := abs_add_le
      (24 * (su2CharReal J (Real.pi / 5)) ^ 3)
      (40 * (su2CharReal J (Real.pi / 3)) ^ 3)
    have ha24 : |24 * (su2CharReal J (Real.pi / 5)) ^ 3| = 24 * |(su2CharReal J (Real.pi / 5)) ^ 3| := by
      rw [abs_mul, abs_of_pos (by norm_num)]
    have ha40 : |40 * (su2CharReal J (Real.pi / 3)) ^ 3| = 40 * |(su2CharReal J (Real.pi / 3)) ^ 3| := by
      rw [abs_mul, abs_of_pos (by norm_num)]
    have ha24b : |24 * (su2CharReal J (2 * Real.pi / 5)) ^ 3| = 24 * |(su2CharReal J (2 * Real.pi / 5)) ^ 3| := by
      rw [abs_mul, abs_of_pos (by norm_num)]
    have ha30 : |30 * (su2CharReal J (Real.pi / 2)) ^ 3| = 30 * |(su2CharReal J (Real.pi / 2)) ^ 3| := by
      rw [abs_mul, abs_of_pos (by norm_num)]
    have hfin : (1 / 120 : ℝ) * (118 * (1 / Real.sin (Real.pi / 5) ^ 3)) =
        118 / (120 * Real.sin (Real.pi / 5) ^ 3) := by ring
    nlinarith
  · norm_num [racah6jEqJ2, Nat.factorial]
  · have hlo : (0.1244 : ℝ) < phi / 13 := by linarith [phi_gt]
    have hhi : phi / 13 < (0.1245 : ℝ) := by linarith [phi_lt]
    have hpos : 0 < phi / 13 := by linarith
    have hlt1 : phi / 13 < 1 := by linarith
    refine ⟨by rw [su2CharG_eq_fast]; decide, klein_j6_trig_eigenvalue, hlo, hhi,
      tendsto_pow_atTop_nhds_zero_of_lt_one (le_of_lt hpos) hlt1, ?_, ?_, ?_⟩
    · calc (phi / 13) ^ 4 < (0.1245 : ℝ) ^ 4 := by gcongr
        _ < 2.5e-4 := by norm_num
    · calc (phi / 13) ^ 8 < (0.1245 : ℝ) ^ 8 := by gcongr
        _ < 6e-8 := by norm_num
    · calc (phi / 13) ^ 12 < (0.1245 : ℝ) ^ 12 := by gcongr
        _ < 1.5e-11 := by norm_num

/-! ## Section 2.2: Horizon Microstates, Logarithmic Corrections & BH Calibration (Theorem 2.2) -/

/-- Exact closed-form rigid-`2I` singlet horizon microstate count for even `N = 2k ≥ 2`
spin-`1/2` punctures. -/
public noncomputable def d2I (N : ℕ) : ℝ :=
  ((2 : ℝ) ^ N / 60) *
    (1 + 12 * (phi / 2) ^ N + 20 * (1 / 2 : ℝ) ^ N + 12 * (1 / (2 * phi)) ^ N)

/-- Exact continuous `SU(2)` singlet horizon microstate count (Catalan number `C_k` for `N = 2k`). -/
public def catalanCount (k : ℕ) : ℕ :=
  Nat.choose (2 * k) k / (k + 1)

/-- Exact identity: for every positive even `N = 2(k + 1)`, the 120-element `2I` character average
`(1/120) ∑_{g ∈ 2I} χ_{1/2}(g)^{2(k+1)}` equals `d2I (2 * (k + 1))`. -/
lemma d2I_eq_v600_average (k : ℕ) :
    GoldenInt.toReal ((v600List.map fun y => y.x0 ^ (2 * (k + 1))).sum) / 120 =
      d2I (2 * (k + 1)) := by
  rw [v600_class_sum (fun x => x ^ (2 * (k + 1)))]
  simp only [map_add, map_mul, map_pow, golden_toReal_ofInt]
  have h1 : GoldenInt.toReal (⟨2, 0⟩ : GoldenInt) = 2 := by rw [golden_toReal_mk]; norm_num
  have h2 : GoldenInt.toReal (⟨-2, 0⟩ : GoldenInt) = -2 := by rw [golden_toReal_mk]; norm_num
  have h3 : GoldenInt.toReal (⟨0, 1⟩ : GoldenInt) = phi := golden_toReal_phiG
  have h4 : GoldenInt.toReal (⟨0, -1⟩ : GoldenInt) = -phi := by rw [golden_toReal_mk]; norm_num
  have h5 : GoldenInt.toReal (⟨1, 0⟩ : GoldenInt) = 1 := by rw [golden_toReal_mk]; norm_num
  have h6 : GoldenInt.toReal (⟨-1, 0⟩ : GoldenInt) = -1 := by rw [golden_toReal_mk]; norm_num
  have h7 : GoldenInt.toReal (⟨-1, 1⟩ : GoldenInt) = phi⁻¹ := golden_toReal_phiInvG
  have h8 : GoldenInt.toReal (⟨1, -1⟩ : GoldenInt) = -phi⁻¹ := by
    have hneg : (⟨1, -1⟩ : GoldenInt) = -(⟨-1, 1⟩ : GoldenInt) := by decide
    rw [hneg, map_neg, h7]
  have h9 : GoldenInt.toReal (⟨0, 0⟩ : GoldenInt) = 0 := by rw [golden_toReal_mk]; norm_num
  rw [h1, h2, h3, h4, h5, h6, h7, h8, h9]
  have hev : Even (2 * (k + 1)) := ⟨k + 1, by ring⟩
  have h0pow : (0 : ℝ) ^ (2 * (k + 1)) = 0 := zero_pow (by omega)
  rw [hev.neg_pow, hev.neg_pow, hev.neg_pow, hev.neg_pow, h0pow]
  have hp : phi ≠ 0 := ne_of_gt phi_pos
  unfold d2I
  simp only [div_pow, mul_pow, one_pow, inv_pow]
  field_simp [hp]
  ring

lemma catalanCount_mul_succ (k : ℕ) : catalanCount k * (k + 1) = Nat.choose (2 * k) k := by
  unfold catalanCount
  exact Nat.div_mul_cancel (Nat.succ_dvd_centralBinom k)

/-- Exact Kaul--Majumdar asymptotic limit for continuous `SU(2)` horizon microstates via Stirling:
`ln C_k - (2k ln 2 - (3/2) ln(2k)) → ln √(8 / π)`. -/
lemma su2_kaul_majumdar_limit :
    Filter.Tendsto
      (fun k : ℕ =>
        Real.log (catalanCount (k + 1) : ℝ) -
          ((2 * (k + 1 : ℝ)) * Real.log 2 - (3 / 2 : ℝ) * Real.log (2 * (k + 1 : ℝ))))
      Filter.atTop (nhds (Real.log (Real.sqrt (8 / Real.pi)))) := by
  have hst := Stirling.tendsto_stirlingSeq_sqrt_pi
  have hst1 : Filter.Tendsto (fun k : ℕ => Stirling.stirlingSeq (k + 1)) Filter.atTop (nhds √Real.pi) :=
    hst.comp (Filter.tendsto_add_atTop_nat 1)
  have hst2 : Filter.Tendsto (fun k : ℕ => Stirling.stirlingSeq (2 * (k + 1))) Filter.atTop (nhds √Real.pi) := by
    have hmul : Filter.Tendsto (fun k : ℕ => 2 * (k + 1)) Filter.atTop Filter.atTop := by
      refine Filter.tendsto_atTop_atTop.mpr (fun b => ⟨b, fun a ha => by omega⟩)
    exact hst.comp hmul
  have hsqrt_pi_ne : (√Real.pi) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr Real.pi_pos)
  have hsq_ne : (√Real.pi) ^ 2 ≠ 0 := pow_ne_zero 2 hsqrt_pi_ne
  have hquot : Filter.Tendsto
      (fun k : ℕ => Stirling.stirlingSeq (2 * (k + 1)) / (Stirling.stirlingSeq (k + 1)) ^ 2)
      Filter.atTop (nhds (√Real.pi / (√Real.pi) ^ 2)) :=
    hst2.div (hst1.pow 2) hsq_ne
  have hfrac : Filter.Tendsto
      (fun k : ℕ => (2 * √2 * (k + 1 : ℝ)) / (k + 2 : ℝ))
      Filter.atTop (nhds (2 * √2)) := by
    have hinv : Filter.Tendsto (fun k : ℕ => (1 : ℝ) / ((k : ℝ) + 2)) Filter.atTop (nhds 0) := by
      refine (tendsto_one_div_add_atTop_nhds_zero_nat.comp (Filter.tendsto_add_atTop_nat 1)).congr
        (fun k => ?_)
      simp only [Function.comp_apply]
      push_cast
      ring
    have hsub : Filter.Tendsto (fun k : ℕ => (2 * √2 : ℝ) * (1 - 1 / ((k : ℝ) + 2)))
        Filter.atTop (nhds ((2 * √2) * (1 - 0))) :=
      (tendsto_const_nhds.sub hinv).const_mul _
    rw [sub_zero, mul_one] at hsub
    refine hsub.congr (fun k => ?_)
    have hk2 : ((k : ℝ) + 2) ≠ 0 := by positivity
    field_simp [hk2]
    ring
  have hprod := hquot.mul hfrac
  have hlim_eq : √Real.pi / (√Real.pi) ^ 2 * (2 * √2) = Real.sqrt (8 / Real.pi) := by
    rw [Real.sqrt_div (by norm_num : (0 : ℝ) ≤ 8)]
    have h8 : Real.sqrt 8 = 2 * Real.sqrt 2 := by
      have : (8 : ℝ) = 2 ^ 2 * 2 := by norm_num
      rw [this, Real.sqrt_mul (by norm_num), Real.sqrt_sq (by norm_num)]
    rw [h8, sq, div_mul_eq_div_div, div_self hsqrt_pi_ne]
    ring
  rw [hlim_eq] at hprod
  have hprod_eq : Filter.Tendsto
      (fun k : ℕ =>
        (catalanCount (k + 1) : ℝ) * (2 * (k + 1 : ℝ)) * Real.sqrt (2 * (k + 1 : ℝ)) /
          (2 : ℝ) ^ (2 * (k + 1)))
      Filter.atTop (nhds (Real.sqrt (8 / Real.pi))) := by
    refine hprod.congr (fun k => ?_)
    set m : ℕ := k + 1 with hm_def
    have hm_pos : (0 : ℝ) < (m : ℝ) := by positivity
    have h2m_pos : (0 : ℝ) < 2 * (m : ℝ) := by positivity
    have hm_ne : (m : ℝ) ≠ 0 := ne_of_gt hm_pos
    have hsm_ne : Real.sqrt (m : ℝ) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hm_pos)
    have hfac_ne : (m.factorial : ℝ) ≠ 0 := by positivity
    have hm1_ne : (m : ℝ) + 1 ≠ 0 := by positivity
    have hcat : (catalanCount m : ℝ) * ((m : ℝ) + 1) = (Nat.choose (2 * m) m : ℝ) := by
      have h := catalanCount_mul_succ m
      exact_mod_cast h
    have hchoose : (Nat.choose (2 * m) m : ℝ) * (m.factorial : ℝ) * (m.factorial : ℝ) =
        ((2 * m).factorial : ℝ) := by
      have h := Nat.choose_mul_factorial_mul_factorial (show m ≤ 2 * m by omega)
      have hsub : 2 * m - m = m := by omega
      rw [hsub] at h
      exact_mod_cast h
    have hk2_eq : (k : ℝ) + 2 = (m : ℝ) + 1 := by simp [hm_def]; ring
    have hk1_eq : (k : ℝ) + 1 = (m : ℝ) := by simp [hm_def]
    simp only [Stirling.stirlingSeq, hk2_eq, hk1_eq]
    have hsqrt4 : Real.sqrt (2 * ((2 * m : ℕ) : ℝ)) = 2 * Real.sqrt (m : ℝ) := by
      push_cast
      have : 2 * (2 * (m : ℝ)) = 2 ^ 2 * (m : ℝ) := by ring
      rw [this, Real.sqrt_mul (by norm_num), Real.sqrt_sq (by norm_num)]
    have hsqrt2m : Real.sqrt (2 * (m : ℝ)) = Real.sqrt 2 * Real.sqrt (m : ℝ) :=
      Real.sqrt_mul (by norm_num) (m : ℝ)
    have hpow2m : (((2 * m : ℕ) : ℝ) / Real.exp 1) ^ (2 * m) =
        (2 : ℝ) ^ (2 * m) * ((m : ℝ) / Real.exp 1) ^ (2 * m) := by
      push_cast
      rw [mul_div_assoc, mul_pow]
    have hpowm2 : (((m : ℝ) / Real.exp 1) ^ m) ^ 2 = ((m : ℝ) / Real.exp 1) ^ (2 * m) := by
      rw [← pow_mul, mul_comm]
    have hdiv_pow_ne : ((m : ℝ) / Real.exp 1) ^ (2 * m) ≠ 0 := by positivity
    have hsq_s2m : (Real.sqrt (2 * (m : ℝ))) ^ 2 = 2 * (m : ℝ) := Real.sq_sqrt (le_of_lt h2m_pos)
    have hden_sq : ((m.factorial : ℝ) / (Real.sqrt (2 * (m : ℝ)) * ((m : ℝ) / Real.exp 1) ^ m)) ^ 2 =
        (m.factorial : ℝ) ^ 2 / ((2 * (m : ℝ)) * ((m : ℝ) / Real.exp 1) ^ (2 * m)) := by
      rw [div_pow, mul_pow, hsq_s2m, hpowm2]
    have hcat_eq : (catalanCount m : ℝ) = ((2 * m).factorial : ℝ) /
        (((m.factorial : ℝ) ^ 2) * ((m : ℝ) + 1)) := by
      field_simp [hfac_ne, hm1_ne]
      nlinarith [hcat, hchoose]
    rw [hsqrt4, hpow2m, hden_sq, hcat_eq, hsqrt2m]
    have hs2_sq : Real.sqrt 2 * Real.sqrt 2 = 2 := Real.mul_self_sqrt (by norm_num)
    have hsm_sq : Real.sqrt (m : ℝ) * Real.sqrt (m : ℝ) = (m : ℝ) := Real.mul_self_sqrt (le_of_lt hm_pos)
    field_simp [hfac_ne, hm1_ne, hsm_ne, hdiv_pow_ne, hm_ne]
    nlinarith [hs2_sq, hsm_sq]
  have hlim_pos : 0 < Real.sqrt (8 / Real.pi) :=
    Real.sqrt_pos.mpr (div_pos (by norm_num) Real.pi_pos)
  have hlog := (Real.continuousAt_log (ne_of_gt hlim_pos)).tendsto.comp hprod_eq
  refine hlog.congr (fun k => ?_)
  simp only [Function.comp_apply]
  have hm_pos : (0 : ℝ) < (k + 1 : ℝ) := by positivity
  have h2m_pos : (0 : ℝ) < 2 * (k + 1 : ℝ) := by positivity
  have hcat_pos : (0 : ℝ) < (catalanCount (k + 1) : ℝ) := by
    have h1 : 0 < catalanCount (k + 1) := by
      have hmul := catalanCount_mul_succ (k + 1)
      have hch : 0 < Nat.choose (2 * (k + 1)) (k + 1) := Nat.choose_pos (by omega)
      nlinarith
    exact_mod_cast h1
  have h2pow_pos : (0 : ℝ) < (2 : ℝ) ^ (2 * (k + 1)) := by positivity
  have hprod_pos : 0 < (catalanCount (k + 1) : ℝ) * (2 * (k + 1 : ℝ)) := mul_pos hcat_pos h2m_pos
  have hnum_pos : 0 < (catalanCount (k + 1) : ℝ) * (2 * (k + 1 : ℝ)) * Real.sqrt (2 * (k + 1 : ℝ)) :=
    mul_pos hprod_pos (Real.sqrt_pos.mpr h2m_pos)
  rw [Real.log_div (ne_of_gt hnum_pos) (ne_of_gt h2pow_pos),
      Real.log_mul (ne_of_gt hprod_pos) (ne_of_gt (Real.sqrt_pos.mpr h2m_pos)),
      Real.log_mul (ne_of_gt hcat_pos) (ne_of_gt h2m_pos),
      Real.log_sqrt (le_of_lt h2m_pos), Real.log_pow]
  push_cast
  ring

/-- Helper: `|Real.log (1 + x) - x| ≤ x^2` for all `x ≥ 0`. -/
lemma abs_log_one_add_sub_le_sq {x : ℝ} (hx : 0 ≤ x) :
    |Real.log (1 + x) - x| ≤ x ^ 2 := by
  have hupper : Real.log (1 + x) ≤ x := by
    have := Real.log_le_sub_one_of_pos (by linarith : (0 : ℝ) < 1 + x)
    linarith
  have hlower : x - x ^ 2 ≤ Real.log (1 + x) := by
    have hpos : 0 < 1 + x := by linarith
    have h1 : Real.log ((1 + x)⁻¹) ≤ (1 + x)⁻¹ - 1 := Real.log_le_sub_one_of_pos (inv_pos.mpr hpos)
    rw [Real.log_inv] at h1
    have h2 : x / (1 + x) ≤ Real.log (1 + x) := by
      have : 1 - (1 + x)⁻¹ = x / (1 + x) := by
        field_simp [ne_of_gt hpos]
        ring
      linarith
    have h3 : x - x ^ 2 ≤ x / (1 + x) := by
      rw [le_div_iff₀ hpos]
      nlinarith [sq_nonneg x]
    linarith
  rw [abs_le]
  constructor <;> linarith

/-- Theorem 2.2 (Paper VIII): Exact rigid-`2I` vs. continuous `SU(2)` horizon microstates,
constant `-ln 60` vs. Kaul--Majumdar `-3/2 ln N + ln √(8/π)` logarithmic shift, corrected
second-order remainder `O((φ/2)^{2N})` (dominating `2^{-N}`), and Bekenstein--Hawking `1/4`
Immirzi and link-density calibration. -/
public theorem thm_2_2_horizon_microstates_and_bh_calibration :
    ((∀ k : ℕ, GoldenInt.toReal ((v600List.map fun y => y.x0 ^ (2 * (k + 1))).sum) / 120 =
        d2I (2 * (k + 1))) ∧
     (d2I 2 = catalanCount 1 ∧ d2I 4 = catalanCount 2 ∧ d2I 6 = catalanCount 3 ∧
      d2I 8 = catalanCount 4 ∧ d2I 10 = catalanCount 5) ∧
     (d2I 12 = 133 ∧ catalanCount 6 = 132 ∧ d2I 12 = (catalanCount 6 : ℝ) + 1)) ∧
    (Filter.Tendsto
        (fun k : ℕ => Real.log (d2I (2 * (k + 1))) - (2 * (k + 1) : ℝ) * Real.log 2)
        Filter.atTop (nhds (-Real.log 60)) ∧
     (∀ k : ℕ, 6 ≤ k →
        |Real.log (d2I (2 * k)) - ((2 * k : ℝ) * Real.log 2 - Real.log 60 + 12 * (phi / 2) ^ (2 * k))|
          ≤ 260 * ((phi / 2) ^ (2 * k)) ^ 2) ∧
     ((1 / 2 : ℝ) < (phi / 2) ^ 2)) ∧
    Filter.Tendsto
      (fun k : ℕ =>
        Real.log (catalanCount (k + 1) : ℝ) -
          ((2 * (k + 1 : ℝ)) * Real.log 2 - (3 / 2 : ℝ) * Real.log (2 * (k + 1 : ℝ))))
      Filter.atTop (nhds (Real.log (Real.sqrt (8 / Real.pi)))) ∧
    ((∀ (N γ G_N : ℝ), 0 < N → 0 < G_N →
        N * Real.log 2 = N * (4 * Real.pi * γ * Real.sqrt 3 * G_N) / (4 * G_N) →
        γ = Real.log 2 / (Real.pi * Real.sqrt 3)) ∧
     (0.1273 : ℝ) < Real.log 2 / (Real.pi * Real.sqrt 3) ∧
     Real.log 2 / (Real.pi * Real.sqrt 3) < (0.1275 : ℝ) ∧
     (2.15e10 : ℝ) < (2.4441e5 : ℝ) ^ 2 / (4 * Real.log 2) ∧
     (2.4441e5 : ℝ) ^ 2 / (4 * Real.log 2) < (2.16e10 : ℝ) ∧
     (9.53e8 : ℝ) < (2.4441e5 : ℝ) ^ 2 / (4 * Real.log 6298560) ∧
     (2.4441e5 : ℝ) ^ 2 / (4 * Real.log 6298560) < (9.55e8 : ℝ)) := by
  have hphi_lt2 : phi / 2 < 1 := by linarith [phi_lt]
  have hphi_pos : 0 < phi / 2 := by linarith [phi_pos]
  have hinv_pos : 0 < 1 / (2 * phi) := by
    have := phi_pos; positivity
  have hinv_lt1 : 1 / (2 * phi) < 1 := by
    rw [div_lt_one (by linarith [phi_pos])]
    linarith [phi_gt]
  refine ⟨?_, ?_, su2_kaul_majumdar_limit, ?_⟩
  · have hpow := v600_power_sums_upto_12
    have hmatch : ∀ k ∈ ({1, 2, 3, 4, 5} : Finset ℕ), d2I (2 * k) = (catalanCount k : ℝ) := by
      intro k hk
      have h1 : k ≥ 1 := by fin_cases hk <;> omega
      obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le' h1
      rw [← d2I_eq_v600_average m]
      have hlt : 2 * (m + 1) ∈ Finset.range 12 := by
        fin_cases hk <;> simp
      rw [hpow.1 (2 * (m + 1)) hlt, golden_toReal_ofInt]
      have heq : (su2HaarMoment (2 * (m + 1)) : ℝ) = (catalanCount (m + 1) : ℝ) := by
        fin_cases hk <;> norm_num [su2HaarMoment, catalanCount, Nat.choose]
      push_cast
      linarith
    have h12 : d2I 12 = 133 := by
      have h := d2I_eq_v600_average 5
      rw [show 2 * (5 + 1) = 12 by norm_num] at h
      rw [← h, hpow.2, golden_toReal_ofInt]
      norm_num
    have hc6 : catalanCount 6 = 132 := by decide
    refine ⟨d2I_eq_v600_average,
      ⟨hmatch 1 (by simp), hmatch 2 (by simp), hmatch 3 (by simp),
       hmatch 4 (by simp), hmatch 5 (by simp)⟩,
      ⟨h12, hc6, by rw [h12, hc6]; norm_num⟩⟩
  · have hlim_eps : Filter.Tendsto
        (fun k : ℕ =>
          1 + 12 * (phi / 2) ^ (2 * (k + 1)) + 20 * (1 / 2 : ℝ) ^ (2 * (k + 1)) +
          12 * (1 / (2 * phi)) ^ (2 * (k + 1)))
        Filter.atTop (nhds 1) := by
      have hm : Filter.Tendsto (fun k : ℕ => 2 * (k + 1)) Filter.atTop Filter.atTop :=
        Filter.tendsto_atTop_atTop.mpr (fun b => ⟨b, fun a ha => by omega⟩)
      have t1 := (tendsto_pow_atTop_nhds_zero_of_lt_one (le_of_lt hphi_pos) hphi_lt2).comp hm
      have t2 := (tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num : (0 : ℝ) ≤ 1 / 2)
          (by norm_num : (1 / 2 : ℝ) < 1)).comp hm
      have t3 := (tendsto_pow_atTop_nhds_zero_of_lt_one (le_of_lt hinv_pos) hinv_lt1).comp hm
      have tall := (((tendsto_const_nhds (x := (1 : ℝ))).add (t1.const_mul 12)).add
          (t2.const_mul 20)).add (t3.const_mul 12)
      simpa using tall
    have hlim_2i : Filter.Tendsto
        (fun k : ℕ => Real.log (d2I (2 * (k + 1))) - (2 * (k + 1) : ℝ) * Real.log 2)
        Filter.atTop (nhds (-Real.log 60)) := by
      have hlog := (Real.continuousAt_log (by norm_num : (1 : ℝ) ≠ 0)).tendsto.comp hlim_eps
      rw [Real.log_one] at hlog
      have hsub := hlog.const_add (-Real.log 60)
      rw [add_zero] at hsub
      refine hsub.congr (fun k => ?_)
      simp only [Function.comp_apply, d2I]
      have hpos1 : 0 < (2 : ℝ) ^ (2 * (k + 1)) / 60 := by positivity
      have hpos2 : 0 < 1 + 12 * (phi / 2) ^ (2 * (k + 1)) +
          20 * (1 / 2 : ℝ) ^ (2 * (k + 1)) + 12 * (1 / (2 * phi)) ^ (2 * (k + 1)) := by
        have p1 := pow_pos hphi_pos (2 * (k + 1))
        have p2 : 0 < (1 / 2 : ℝ) ^ (2 * (k + 1)) := by positivity
        have p3 := pow_pos hinv_pos (2 * (k + 1))
        linarith
      rw [Real.log_mul (ne_of_gt hpos1) (ne_of_gt hpos2),
          Real.log_div (by positivity) (by norm_num : (60 : ℝ) ≠ 0),
          Real.log_pow]
      push_cast
      ring
    have hphi2_gt_half : (1 / 2 : ℝ) < (phi / 2) ^ 2 := by
      have hsq := phi_sq
      have hgt := phi_gt
      nlinarith
    have hrem : ∀ k : ℕ, 6 ≤ k →
        |Real.log (d2I (2 * k)) -
          ((2 * k : ℝ) * Real.log 2 - Real.log 60 + 12 * (phi / 2) ^ (2 * k))| ≤
        260 * ((phi / 2) ^ (2 * k)) ^ 2 := by
      intro k hk
      set N : ℕ := 2 * k with hN_def
      set a : ℝ := (phi / 2) ^ N
      set b : ℝ := (1 / 2 : ℝ) ^ N
      set c : ℝ := (1 / (2 * phi)) ^ N
      set eps : ℝ := 12 * a + 20 * b + 12 * c
      have ha_pos : 0 < a := pow_pos hphi_pos N
      have hb_pos : 0 < b := pow_pos (by norm_num) N
      have hc_pos : 0 < c := pow_pos hinv_pos N
      have heps_nonneg : 0 ≤ eps := by linarith
      have hlog_eq : Real.log (d2I N) = (N : ℝ) * Real.log 2 - Real.log 60 + Real.log (1 + eps) := by
        unfold d2I
        have hpos_inner : 0 < 1 + eps := by linarith
        have hinner_eq : 1 + 12 * (phi / 2) ^ N + 20 * (1 / 2 : ℝ) ^ N + 12 * (1 / (2 * phi)) ^ N =
            1 + eps := by simp only [eps, a, b, c]; ring
        rw [hinner_eq, Real.log_mul (by positivity) (ne_of_gt hpos_inner),
            Real.log_div (by positivity) (by norm_num : (60 : ℝ) ≠ 0),
            Real.log_pow]
      have hdiff : Real.log (d2I N) - ((N : ℝ) * Real.log 2 - Real.log 60 + 12 * a) =
          (Real.log (1 + eps) - eps) + (20 * b + 12 * c) := by
        rw [hlog_eq]
        ring
      have hb_le_a2 : b ≤ a ^ 2 := by
        have h1 : (1 / 2 : ℝ) ≤ (phi / 2) ^ 2 := le_of_lt hphi2_gt_half
        calc b = (1 / 2 : ℝ) ^ N := rfl
          _ ≤ ((phi / 2) ^ 2) ^ N := by gcongr
          _ = ((phi / 2) ^ N) ^ 2 := by rw [← pow_mul, ← pow_mul, mul_comm]
      have hc_le_b : c ≤ b := by
        have h1 : 1 / (2 * phi) ≤ 1 / 2 := by
          apply one_div_le_one_div_of_le (by norm_num)
          linarith [phi_gt]
        exact pow_le_pow_left₀ (le_of_lt hinv_pos) h1 N
      have hc_le_a2 : c ≤ a ^ 2 := le_trans hc_le_b hb_le_a2
      have ha_le : a ≤ 0.08 := by
        have hN12 : 12 ≤ N := by omega
        have h1 : phi / 2 ≤ 0.81 := by linarith [phi_lt]
        have h2 : a ≤ (0.81 : ℝ) ^ N := pow_le_pow_left₀ (le_of_lt hphi_pos) h1 N
        have h3 : (0.81 : ℝ) ^ N ≤ (0.81 : ℝ) ^ 12 :=
          pow_le_pow_of_le_one (by norm_num) (by norm_num) hN12
        have h4 : (0.81 : ℝ) ^ 12 ≤ 0.08 := by norm_num
        linarith
      have heps_le : eps ≤ 15 * a := by
        have h32 : 32 * a ^ 2 ≤ 3 * a := by nlinarith
        linarith
      have hlog_err : |Real.log (1 + eps) - eps| ≤ 225 * a ^ 2 := by
        calc |Real.log (1 + eps) - eps|
            ≤ eps ^ 2 := abs_log_one_add_sub_le_sq heps_nonneg
          _ ≤ (15 * a) ^ 2 := by nlinarith
          _ = 225 * a ^ 2 := by ring
      have hNcast : (2 * k : ℝ) = (N : ℝ) := by simp [hN_def]
      rw [hNcast, hdiff]
      have habs2 : |20 * b + 12 * c| = 20 * b + 12 * c := abs_of_nonneg (by linarith)
      calc |(Real.log (1 + eps) - eps) + (20 * b + 12 * c)|
          ≤ |Real.log (1 + eps) - eps| + |20 * b + 12 * c| := abs_add_le _ _
        _ = |Real.log (1 + eps) - eps| + (20 * b + 12 * c) := by rw [habs2]
        _ ≤ 225 * a ^ 2 + 32 * a ^ 2 := by linarith
        _ ≤ 260 * a ^ 2 := by nlinarith [sq_nonneg a]
    exact ⟨hlim_2i, hrem, hphi2_gt_half⟩
  · refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · intro N γ G_N hN hG heq
      have hNne : N ≠ 0 := ne_of_gt hN
      have hGne : G_N ≠ 0 := ne_of_gt hG
      have hpi : Real.pi ≠ 0 := ne_of_gt Real.pi_pos
      have hs3 : Real.sqrt 3 ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by norm_num))
      field_simp [hNne, hGne, hpi, hs3] at heq ⊢
      nlinarith
    · have hl := Real.log_two_gt_d9
      have hpi := Real.pi_lt_d4
      have hs3 : Real.sqrt 3 < (1.7321 : ℝ) := by
        rw [Real.sqrt_lt' (by norm_num)]; norm_num
      have hden : 0 < Real.pi * Real.sqrt 3 := by positivity
      rw [lt_div_iff₀ hden]
      nlinarith [Real.pi_pos, Real.sqrt_nonneg 3]
    · have hl := Real.log_two_lt_d9
      have hpi := Real.pi_gt_d4
      have hs3 : (1.732 : ℝ) < Real.sqrt 3 := by
        rw [Real.lt_sqrt (by norm_num)]; norm_num
      have hden : 0 < Real.pi * Real.sqrt 3 := by positivity
      rw [div_lt_iff₀ hden]
      nlinarith [Real.pi_pos, Real.sqrt_nonneg 3]
    · have hl := Real.log_two_lt_d9
      have hden : 0 < 4 * Real.log 2 := by positivity
      rw [lt_div_iff₀ hden]
      nlinarith
    · have hl := Real.log_two_gt_d9
      have hden : 0 < 4 * Real.log 2 := by positivity
      rw [div_lt_iff₀ hden]
      nlinarith
    · have hln_lt : Real.log 6298560 < (15.656 : ℝ) := by
        have h3_12 : (3 : ℝ) ^ 12 = (2 : ℝ) ^ 19 * (1 + 7153 / 524288 : ℝ) := by norm_num
        have hln3_lt : Real.log 3 < (1.09862 : ℝ) := by
          have h1 : 12 * Real.log 3 = 19 * Real.log 2 + Real.log (1 + 7153 / 524288) := by
            have := congr_arg Real.log h3_12
            rw [Real.log_pow, Real.log_mul (by positivity) (by positivity), Real.log_pow] at this
            push_cast at this
            exact this
          have h2 : Real.log (1 + 7153 / 524288 : ℝ) ≤ 7153 / 524288 := by
            have := Real.log_le_sub_one_of_pos (by norm_num : (0 : ℝ) < 1 + 7153 / 524288)
            linarith
          have hl := Real.log_two_lt_d9
          linarith
        have hfac : (6298560 : ℝ) = (2 : ℝ) ^ 21 * 3 * (1 + 7104 / 6291456 : ℝ) := by norm_num
        have h1 : Real.log 6298560 = 21 * Real.log 2 + Real.log 3 + Real.log (1 + 7104 / 6291456) := by
          have := congr_arg Real.log hfac
          rw [Real.log_mul (by positivity) (by positivity),
              Real.log_mul (by positivity) (by norm_num : (3 : ℝ) ≠ 0),
              Real.log_pow] at this
          push_cast at this
          exact this
        have h2 : Real.log (1 + 7104 / 6291456 : ℝ) ≤ 7104 / 6291456 := by
          have := Real.log_le_sub_one_of_pos (by norm_num : (0 : ℝ) < 1 + 7104 / 6291456)
          linarith
        have hl := Real.log_two_lt_d9
        linarith
      have hden : 0 < 4 * Real.log 6298560 := by
        have : (1 : ℝ) < 6298560 := by norm_num
        linarith [Real.log_pos this]
      rw [lt_div_iff₀ hden]
      nlinarith
    · have hln_gt : (15.655 : ℝ) < Real.log 6298560 := by
        have h3_12 : (3 : ℝ) ^ 12 = (2 : ℝ) ^ 19 * (1 + 7153 / 524288 : ℝ) := by norm_num
        have hln3_gt : (1.09860 : ℝ) < Real.log 3 := by
          have h1 : 12 * Real.log 3 = 19 * Real.log 2 + Real.log (1 + 7153 / 524288) := by
            have := congr_arg Real.log h3_12
            rw [Real.log_pow, Real.log_mul (by positivity) (by positivity), Real.log_pow] at this
            push_cast at this
            exact this
          have h2 : (7153 / 524288 : ℝ) - (7153 / 524288 : ℝ) ^ 2 ≤ Real.log (1 + 7153 / 524288) := by
            have := (abs_le.mp (abs_log_one_add_sub_le_sq (by norm_num : (0 : ℝ) ≤ 7153 / 524288))).1
            linarith
          have hl := Real.log_two_gt_d9
          linarith
        have hfac : (6298560 : ℝ) = (2 : ℝ) ^ 21 * 3 * (1 + 7104 / 6291456 : ℝ) := by norm_num
        have h1 : Real.log 6298560 = 21 * Real.log 2 + Real.log 3 + Real.log (1 + 7104 / 6291456) := by
          have := congr_arg Real.log hfac
          rw [Real.log_mul (by positivity) (by positivity),
              Real.log_mul (by positivity) (by norm_num : (3 : ℝ) ≠ 0),
              Real.log_pow] at this
          push_cast at this
          exact this
        have h2 : (7104 / 6291456 : ℝ) - (7104 / 6291456 : ℝ) ^ 2 ≤ Real.log (1 + 7104 / 6291456) := by
          have := (abs_le.mp (abs_log_one_add_sub_le_sq (by norm_num : (0 : ℝ) ≤ 7104 / 6291456))).1
          linarith
        have hl := Real.log_two_gt_d9
        linarith
      have hden : 0 < 4 * Real.log 6298560 := by linarith
      rw [div_lt_iff₀ hden]
      nlinarith

/-! ## Section 2.3: Unitary Finite-`2I` Horizon Evaporation & Page Curve (Theorem 2.3) -/

/-- `SU(2)` single-qubit gate associated to a unit quaternion `(q0, q1, q2, q3)`. -/
public def quatToSU2 (q0 q1 q2 q3 : ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  !![⟨q0, -q3⟩, ⟨-q2, -q1⟩; ⟨q2, -q1⟩, ⟨q0, q3⟩]

/-- Two-qubit `2I`-entangling gate `(U_L ⊗ U_R) · CZ` on `Fin 2 × Fin 2`. -/
public def entangling2QGate (U_L U_R : Matrix (Fin 2) (Fin 2) ℂ) :
    Matrix (Fin 2 × Fin 2) (Fin 2 × Fin 2) ℂ :=
  Matrix.of fun ⟨i, j⟩ ⟨k, l⟩ =>
    U_L i k * U_R j l * (if k = 1 ∧ l = 1 then (-1 : ℂ) else 1)

/-- Exact Page (1993) analytical entanglement entropy for a random pure state on
`d_min × d_max` with `d_min = 2^{min(k, N-k)}`, `d_max = 2^{max(k, N-k)}`. -/
public noncomputable def pageEntropy (k N : ℕ) : ℝ :=
  let d_min : ℕ := 2 ^ (min k (N - k))
  let d_max : ℕ := 2 ^ (max k (N - k))
  (∑ j ∈ Finset.Icc (d_max + 1) (d_min * d_max), (1 : ℝ) / (j : ℝ)) -
    ((d_min : ℝ) - 1) / (2 * (d_max : ℝ))

lemma quatToSU2_unitary (q0 q1 q2 q3 : ℝ) (hnorm : q0 ^ 2 + q1 ^ 2 + q2 ^ 2 + q3 ^ 2 = 1) :
    (quatToSU2 q0 q1 q2 q3)ᴴ * quatToSU2 q0 q1 q2 q3 = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    (simp only [quatToSU2, Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.one_apply,
      Fin.sum_univ_two, Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero,
      Matrix.cons_val_one, Complex.star_def];
     apply Complex.ext <;> simp <;> nlinarith)

lemma entangling2QGate_unitary (U_L U_R : Matrix (Fin 2) (Fin 2) ℂ)
    (hL : U_Lᴴ * U_L = 1) (hR : U_Rᴴ * U_R = 1) :
    (entangling2QGate U_L U_R)ᴴ * entangling2QGate U_L U_R = 1 := by
  ext ⟨a, b⟩ ⟨c, d⟩
  have hL_ent : ∀ x y : Fin 2, ∑ i : Fin 2, star (U_L i x) * U_L i y = if x = y then 1 else 0 := by
    intro x y
    have := congr_fun (congr_fun hL x) y
    simpa [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.one_apply] using this
  have hR_ent : ∀ x y : Fin 2, ∑ j : Fin 2, star (U_R j x) * U_R j y = if x = y then 1 else 0 := by
    intro x y
    have := congr_fun (congr_fun hR x) y
    simpa [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.one_apply] using this
  simp only [entangling2QGate, Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.of_apply,
    Matrix.one_apply, Fintype.sum_prod_type]
  let cz1 : ℂ := if a = 1 ∧ b = 1 then (-1 : ℂ) else 1
  let cz2 : ℂ := if c = 1 ∧ d = 1 then (-1 : ℂ) else 1
  have hstar1 : star cz1 = cz1 := by
    simp only [cz1]; split_ifs <;> simp
  have hfac :
      (∑ i : Fin 2, ∑ j : Fin 2,
        star (U_L i a * U_R j b * cz1) * (U_L i c * U_R j d * cz2)) =
      (cz1 * cz2) *
      (∑ i : Fin 2, star (U_L i a) * U_L i c) *
      (∑ j : Fin 2, star (U_R j b) * U_R j d) := by
    calc (∑ i : Fin 2, ∑ j : Fin 2,
            star (U_L i a * U_R j b * cz1) * (U_L i c * U_R j d * cz2))
        = ∑ i : Fin 2, (cz1 * cz2 * (star (U_L i a) * U_L i c)) *
            (∑ j : Fin 2, star (U_R j b) * U_R j d) := by
              refine Finset.sum_congr rfl (fun i _ => ?_)
              rw [Finset.mul_sum]
              refine Finset.sum_congr rfl (fun j _ => ?_)
              simp only [star_mul', hstar1]
              ring
      _ = (∑ i : Fin 2, cz1 * cz2 * (star (U_L i a) * U_L i c)) *
            (∑ j : Fin 2, star (U_R j b) * U_R j d) := (Finset.sum_mul ..).symm
      _ = (cz1 * cz2) * (∑ i : Fin 2, star (U_L i a) * U_L i c) *
            (∑ j : Fin 2, star (U_R j b) * U_R j d) := by
              rw [← Finset.mul_sum]
  rw [hfac, hL_ent a c, hR_ent b d]
  by_cases hac : a = c <;> by_cases hbd : b = d
  · subst hac; subst hbd
    simp only [↓reduceIte, mul_one, cz1, cz2]
    split_ifs <;> norm_num
  · simp [hac, hbd]
  · simp [hac, hbd]
  · simp [hac, hbd]

/-- Exact bipartite Schmidt trace identity: for any rectangular complex matrix `M` (`d_A × d_B`),
the reduced density matrices `ρ_A = M Mᴴ` and `ρ_B = Mᴴ M` satisfy `Tr(ρ_A^m) = Tr(ρ_B^m)`
for every positive integer `m ≥ 1`. -/
lemma bipartite_reduced_trace_pow_eq {dA dB : ℕ} (M : Matrix (Fin dA) (Fin dB) ℂ) :
    ∀ m : ℕ, 1 ≤ m →
      Matrix.trace ((M * Mᴴ) ^ m) = Matrix.trace ((Mᴴ * M) ^ m) := by
  intro m hm
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le' hm
  have hshift : ∀ r : ℕ, (M * Mᴴ) ^ r * M = M * (Mᴴ * M) ^ r := by
    intro r
    induction r with
    | zero => simp
    | succ r ih =>
      calc (M * Mᴴ) ^ (r + 1) * M
          = (M * Mᴴ) * ((M * Mᴴ) ^ r * M) := by rw [pow_succ', Matrix.mul_assoc]
        _ = (M * Mᴴ) * (M * (Mᴴ * M) ^ r) := by rw [ih]
        _ = M * ((Mᴴ * M) * (Mᴴ * M) ^ r) := by simp only [Matrix.mul_assoc]
        _ = M * (Mᴴ * M) ^ (r + 1) := by rw [← pow_succ']
  calc Matrix.trace ((M * Mᴴ) ^ (k + 1))
      = Matrix.trace (((M * Mᴴ) ^ k * M) * Mᴴ) := by rw [pow_succ, Matrix.mul_assoc]
    _ = Matrix.trace (Mᴴ * ((M * Mᴴ) ^ k * M)) := Matrix.trace_mul_comm _ _
    _ = Matrix.trace (Mᴴ * (M * (Mᴴ * M) ^ k)) := by rw [hshift k]
    _ = Matrix.trace ((Mᴴ * M) * (Mᴴ * M) ^ k) := by rw [Matrix.mul_assoc]
    _ = Matrix.trace ((Mᴴ * M) ^ (k + 1)) := by rw [← pow_succ']

/-- Elementary trapezoidal logarithm inequality: `Real.log y ≤ (y - y⁻¹) / 2` for all `y ≥ 1`. -/
lemma log_le_half_sub_inv {y : ℝ} (hy : 1 ≤ y) :
    Real.log y ≤ (y - y⁻¹) / 2 := by
  let f : ℝ → ℝ := fun t => (t - t⁻¹) / 2 - Real.log t
  have hf_mono : MonotoneOn f (Set.Ici 1) := by
    apply monotoneOn_of_deriv_nonneg (convex_Ici 1)
    · refine ((continuousOn_id.sub (continuousOn_inv₀.mono (fun t ht => by
        have ht1 : (1 : ℝ) ≤ t := ht; exact ne_of_gt (by linarith)))).div_const 2).sub
        (Real.continuousOn_log.mono (fun t ht => by
        have ht1 : (1 : ℝ) ≤ t := ht; exact ne_of_gt (by linarith)))
    · intro t ht
      have ht1 : (1 : ℝ) < t := by simpa [interior_Ici] using ht
      have ht_pos : 0 < t := by linarith
      have ht_ne : t ≠ 0 := ne_of_gt ht_pos
      have hd1 : HasDerivAt (fun x : ℝ => (x - x⁻¹) / 2) ((1 - -(t ^ 2)⁻¹) / 2) t := by
        simpa using ((hasDerivAt_id t).fun_sub (hasDerivAt_inv ht_ne)).div_const 2
      have hd2 : HasDerivAt Real.log t⁻¹ t := Real.hasDerivAt_log ht_ne
      exact (hd1.fun_sub hd2).differentiableAt.differentiableWithinAt
    · intro t ht
      have ht1 : (1 : ℝ) < t := by simpa [interior_Ici] using ht
      have ht_pos : 0 < t := by linarith
      have ht_ne : t ≠ 0 := ne_of_gt ht_pos
      have hd1 : HasDerivAt (fun x : ℝ => (x - x⁻¹) / 2) ((1 - -(t ^ 2)⁻¹) / 2) t := by
        simpa using ((hasDerivAt_id t).fun_sub (hasDerivAt_inv ht_ne)).div_const 2
      have hd2 : HasDerivAt Real.log t⁻¹ t := Real.hasDerivAt_log ht_ne
      rw [(hd1.fun_sub hd2).deriv]
      have hfac : (1 - -(t ^ 2)⁻¹) / 2 - t⁻¹ = (1 - t⁻¹) ^ 2 / 2 := by
        field_simp [ht_ne]; ring
      rw [hfac]
      positivity
  have h1 : f 1 ≤ f y := hf_mono (by simp : (1 : ℝ) ∈ Set.Ici 1) hy hy
  dsimp only [f] at h1
  norm_num at h1
  linarith

/-- Elementary midpoint logarithm inequality: `2 t ≤ Real.log ((1 + t) / (1 - t))` for `0 ≤ t < 1`. -/
lemma two_mul_le_log_one_add_div_one_sub {t : ℝ} (ht0 : 0 ≤ t) (ht1 : t < 1) :
    2 * t ≤ Real.log ((1 + t) / (1 - t)) := by
  let g : ℝ → ℝ := fun x => Real.log (1 + x) - Real.log (1 - x) - 2 * x
  have hg_mono : MonotoneOn g (Set.Ico 0 1) := by
    apply monotoneOn_of_deriv_nonneg (convex_Ico 0 1)
    · refine ((Real.continuousOn_log.comp (continuousOn_const.add continuousOn_id)
        (fun x hx => by
          have hx0 : 0 ≤ x := hx.1
          change (1 : ℝ) + x ≠ 0
          linarith)).sub
        (Real.continuousOn_log.comp (continuousOn_const.sub continuousOn_id)
        (fun x hx => by
          have hx1 : x < 1 := hx.2
          change (1 : ℝ) - x ≠ 0
          linarith))).sub
        (continuousOn_const.mul continuousOn_id)
    · intro x hx
      have hx0 : 0 < x := (by simpa [interior_Ico] using hx : 0 < x ∧ x < 1).1
      have hx1 : x < 1 := (by simpa [interior_Ico] using hx : 0 < x ∧ x < 1).2
      have hd1 : HasDerivAt (fun u : ℝ => Real.log (1 + u)) ((1 + x)⁻¹ * (0 + 1)) x :=
        (Real.hasDerivAt_log (by linarith : (1 + x) ≠ 0)).comp x
          ((hasDerivAt_const x (1 : ℝ)).fun_add (hasDerivAt_id x))
      have hd2 : HasDerivAt (fun u : ℝ => Real.log (1 - u)) ((1 - x)⁻¹ * (0 - 1)) x :=
        (Real.hasDerivAt_log (by linarith : (1 - x) ≠ 0)).comp x
          ((hasDerivAt_const x (1 : ℝ)).fun_sub (hasDerivAt_id x))
      have hd3 : HasDerivAt (fun u : ℝ => 2 * u) (2 * 1) x :=
        (hasDerivAt_id x).const_mul (2 : ℝ)
      exact ((hd1.fun_sub hd2).fun_sub hd3).differentiableAt.differentiableWithinAt
    · intro x hx
      have hx0 : 0 < x := (by simpa [interior_Ico] using hx : 0 < x ∧ x < 1).1
      have hx1 : x < 1 := (by simpa [interior_Ico] using hx : 0 < x ∧ x < 1).2
      have hd1 : HasDerivAt (fun u : ℝ => Real.log (1 + u)) ((1 + x)⁻¹ * (0 + 1)) x :=
        (Real.hasDerivAt_log (by linarith : (1 + x) ≠ 0)).comp x
          ((hasDerivAt_const x (1 : ℝ)).fun_add (hasDerivAt_id x))
      have hd2 : HasDerivAt (fun u : ℝ => Real.log (1 - u)) ((1 - x)⁻¹ * (0 - 1)) x :=
        (Real.hasDerivAt_log (by linarith : (1 - x) ≠ 0)).comp x
          ((hasDerivAt_const x (1 : ℝ)).fun_sub (hasDerivAt_id x))
      have hd3 : HasDerivAt (fun u : ℝ => 2 * u) (2 * 1) x :=
        (hasDerivAt_id x).const_mul (2 : ℝ)
      rw [((hd1.fun_sub hd2).fun_sub hd3).deriv]
      have hfac : (1 + x)⁻¹ * (0 + 1) - (1 - x)⁻¹ * (0 - 1) - 2 * 1 =
          2 * x ^ 2 / ((1 + x) * (1 - x)) := by
        field_simp [show (1 + x) ≠ 0 by linarith, show (1 - x) ≠ 0 by linarith]
        ring
      rw [hfac]
      have hden : 0 < (1 + x) * (1 - x) := mul_pos (by linarith) (by linarith)
      positivity
  have h0 : g 0 ≤ g t := hg_mono (by simp : (0 : ℝ) ∈ Set.Ico 0 1) ⟨ht0, ht1⟩ ht0
  dsimp only [g] at h0
  norm_num at h0
  have hlog_div : Real.log ((1 + t) / (1 - t)) = Real.log (1 + t) - Real.log (1 - t) :=
    Real.log_div (by linarith) (by linarith)
  rw [hlog_div]
  linarith

/-- Theorem 2.3 (Paper VIII): Strictly unitary `2I` horizon evaporation and exact Page curve
identities. -/
public theorem thm_2_3_unitary_page_curve :
    (∀ q0 q1 q2 q3 : ℝ, q0 ^ 2 + q1 ^ 2 + q2 ^ 2 + q3 ^ 2 = 1 →
      (quatToSU2 q0 q1 q2 q3)ᴴ * quatToSU2 q0 q1 q2 q3 = 1) ∧
    (∀ U_L U_R : Matrix (Fin 2) (Fin 2) ℂ, U_Lᴴ * U_L = 1 → U_Rᴴ * U_R = 1 →
      (entangling2QGate U_L U_R)ᴴ * entangling2QGate U_L U_R = 1) ∧
    (∀ {d : ℕ} (U : Matrix (Fin d) (Fin d) ℂ) (ψ : Fin d → ℂ),
      Uᴴ * U = 1 → (∑ i : Fin d, star (ψ i) * ψ i) = 1 →
      let φ := U *ᵥ ψ
      let ρ : Matrix (Fin d) (Fin d) ℂ := Matrix.of fun i j => φ i * star (φ j)
      (∑ i : Fin d, star (φ i) * φ i) = 1 ∧
      ρ * ρ = ρ ∧ Matrix.trace ρ = 1 ∧ Matrix.trace (ρ * ρ) = 1) ∧
    (∀ {dA dB : ℕ} (M : Matrix (Fin dA) (Fin dB) ℂ) (m : ℕ), 1 ≤ m →
      Matrix.trace ((M * Mᴴ) ^ m) = Matrix.trace ((Mᴴ * M) ^ m)) ∧
    (∀ {dB : ℕ} (M : Matrix (Fin 1) (Fin dB) ℂ),
      Matrix.trace (M * Mᴴ) = 1 → (M * Mᴴ) * (M * Mᴴ) = M * Mᴴ) ∧
    (∀ k N : ℕ, k ≤ N → pageEntropy k N = pageEntropy (N - k) N) ∧
    (∀ N : ℕ, pageEntropy 0 N = 0 ∧ pageEntropy N N = 0) ∧
    ((0.6916 : ℝ) < pageEntropy 1 10 ∧ pageEntropy 1 10 < (0.6918 : ℝ)) := by
  refine ⟨quatToSU2_unitary, entangling2QGate_unitary, ?_,
    fun M m hm => bipartite_reduced_trace_pow_eq M m hm, ?_, ?_, ?_, ?_⟩
  · intro d U ψ hU hψ
    dsimp only
    have hnorm : (∑ i : Fin d, star ((U *ᵥ ψ) i) * (U *ᵥ ψ) i) = 1 := by
      have h2 : (∑ i : Fin d, star ((U *ᵥ ψ) i) * (U *ᵥ ψ) i) =
          ∑ j : Fin d, star (ψ j) * ((Uᴴ * U) *ᵥ ψ) j := by
        calc ∑ i : Fin d, star ((U *ᵥ ψ) i) * (U *ᵥ ψ) i
            = ∑ i : Fin d, ∑ j : Fin d, ∑ k : Fin d,
                star (U i j) * star (ψ j) * (U i k * ψ k) := by
                  refine Finset.sum_congr rfl (fun i _ => ?_)
                  simp only [Matrix.mulVec, dotProduct, star_sum, star_mul',
                    Finset.sum_mul, Finset.mul_sum]
                  exact Finset.sum_comm
          _ = ∑ j : Fin d, ∑ i : Fin d, ∑ k : Fin d,
                star (U i j) * star (ψ j) * (U i k * ψ k) := Finset.sum_comm
          _ = ∑ j : Fin d, ∑ k : Fin d, ∑ i : Fin d,
                star (U i j) * star (ψ j) * (U i k * ψ k) :=
                  Finset.sum_congr rfl (fun _ _ => Finset.sum_comm)
          _ = ∑ j : Fin d, star (ψ j) * ((Uᴴ * U) *ᵥ ψ) j := by
                  refine Finset.sum_congr rfl (fun j _ => ?_)
                  simp only [Matrix.mulVec, dotProduct, Matrix.mul_apply,
                    Matrix.conjTranspose_apply, Finset.mul_sum, Finset.sum_mul]
                  refine Finset.sum_congr rfl (fun k _ => Finset.sum_congr rfl (fun i _ => by ring))
      rw [h2, hU, Matrix.one_mulVec]
      exact hψ
    have hrho2 : (Matrix.of fun i j => (U *ᵥ ψ) i * star ((U *ᵥ ψ) j)) *
        (Matrix.of fun i j => (U *ᵥ ψ) i * star ((U *ᵥ ψ) j)) =
        (Matrix.of fun i j => (U *ᵥ ψ) i * star ((U *ᵥ ψ) j)) := by
      ext i j
      simp only [Matrix.mul_apply, Matrix.of_apply]
      calc ∑ k : Fin d, (U *ᵥ ψ) i * star ((U *ᵥ ψ) k) * ((U *ᵥ ψ) k * star ((U *ᵥ ψ) j))
          = (U *ᵥ ψ) i * star ((U *ᵥ ψ) j) *
            ∑ k : Fin d, star ((U *ᵥ ψ) k) * (U *ᵥ ψ) k := by
              rw [Finset.mul_sum]
              refine Finset.sum_congr rfl (fun k _ => by ring)
        _ = (U *ᵥ ψ) i * star ((U *ᵥ ψ) j) := by rw [hnorm, mul_one]
    have htr : Matrix.trace (Matrix.of fun i j => (U *ᵥ ψ) i * star ((U *ᵥ ψ) j)) = 1 := by
      simp only [Matrix.trace, Matrix.diag, Matrix.of_apply]
      calc ∑ i : Fin d, (U *ᵥ ψ) i * star ((U *ᵥ ψ) i)
          = ∑ i : Fin d, star ((U *ᵥ ψ) i) * (U *ᵥ ψ) i :=
            Finset.sum_congr rfl (fun i _ => mul_comm _ _)
        _ = 1 := hnorm
    exact ⟨hnorm, hrho2, htr, by rw [hrho2, htr]⟩
  · intro dB M htr
    have h00 : (M * Mᴴ) 0 0 = 1 := by
      simpa [Matrix.trace, Matrix.diag] using htr
    ext i j
    fin_cases i; fin_cases j
    change ((M * Mᴴ) * (M * Mᴴ)) 0 0 = (M * Mᴴ) 0 0
    rw [Matrix.mul_apply, Fin.sum_univ_one, h00, mul_one]
  · intro k N hk
    unfold pageEntropy
    have hsub : N - (N - k) = k := Nat.sub_sub_self hk
    rw [hsub, min_comm, max_comm]
  · intro N
    constructor
    · unfold pageEntropy; simp
    · unfold pageEntropy; simp
  · have hpage_eq : pageEntropy 1 10 =
        (∑ j ∈ Finset.Icc (513 : ℕ) 1024, (1 : ℝ) / (j : ℝ)) - (1 / 1024 : ℝ) := by
      unfold pageEntropy
      norm_num
    rw [hpage_eq]
    have htele : ∀ (a b : ℕ) (f : ℕ → ℝ), a ≤ b →
        ∑ j ∈ Finset.Icc a b, (f (j + 1) - f j) = f (b + 1) - f a := by
      intro a b f hab
      induction b, hab using Nat.le_induction with
      | base => simp
      | succ k hak ih =>
        have hsplit : Finset.Icc a (k + 1) = insert (k + 1) (Finset.Icc a k) := by
          ext x; simp only [Finset.mem_Icc, Finset.mem_insert]; omega
        have hnot : (k + 1) ∉ Finset.Icc a k := by simp
        rw [hsplit, Finset.sum_insert hnot, ih]
        ring
    -- Tight trapezoidal LOWER bound: ∑_{j=513}^{1024} 1/j ≥ log(1024/513) + (1/2)(1/513 + 1/1024)
    have htrap_step : ∀ j ∈ Finset.Icc (513 : ℕ) 1023,
        Real.log ((j + 1 : ℕ) : ℝ) - Real.log (j : ℝ) ≤
          (1 / 2 : ℝ) * (1 / (j : ℝ) + 1 / ((j + 1 : ℕ) : ℝ)) := by
      intro j hj
      have hj1 : 513 ≤ j := (Finset.mem_Icc.mp hj).1
      have hj_pos : (0 : ℝ) < (j : ℝ) := by positivity
      have hj1_pos : (0 : ℝ) < ((j + 1 : ℕ) : ℝ) := by positivity
      rw [← Real.log_div (ne_of_gt hj1_pos) (ne_of_gt hj_pos)]
      have hge1 : (1 : ℝ) ≤ ((j + 1 : ℕ) : ℝ) / (j : ℝ) := by
        rw [one_le_div hj_pos]; push_cast; linarith
      have h := log_le_half_sub_inv hge1
      have hid : (((j + 1 : ℕ) : ℝ) / (j : ℝ) - (((j + 1 : ℕ) : ℝ) / (j : ℝ))⁻¹) / 2 =
          (1 / 2 : ℝ) * (1 / (j : ℝ) + 1 / ((j + 1 : ℕ) : ℝ)) := by
        rw [inv_div]
        push_cast
        field_simp [ne_of_gt hj_pos, show (j : ℝ) + 1 ≠ 0 by positivity]
        ring
      linarith
    have hsum_trap :
        Real.log 1024 - Real.log 513 ≤
          ∑ j ∈ Finset.Icc (513 : ℕ) 1023, (1 / 2 : ℝ) * (1 / (j : ℝ) + 1 / ((j + 1 : ℕ) : ℝ)) := by
      have h := Finset.sum_le_sum htrap_step
      have ht := htele 513 1023 (fun n => Real.log (n : ℝ)) (by omega)
      rw [ht] at h
      have h1024 : (((1023 + 1 : ℕ) : ℝ)) = (1024 : ℝ) := by norm_num
      have h513 : ((513 : ℕ) : ℝ) = (513 : ℝ) := by norm_num
      rw [h1024, h513] at h
      exact h
    have htrap_id :
        (∑ j ∈ Finset.Icc (513 : ℕ) 1023, (1 / 2 : ℝ) * (1 / (j : ℝ) + 1 / ((j + 1 : ℕ) : ℝ))) +
          (1 / 2 : ℝ) * (1 / 513 + 1 / 1024) =
        ∑ j ∈ Finset.Icc (513 : ℕ) 1024, (1 : ℝ) / (j : ℝ) := by
      have h1 : (∑ j ∈ Finset.Icc (513 : ℕ) 1023, (1 / 2 : ℝ) * (1 / (j : ℝ) + 1 / ((j + 1 : ℕ) : ℝ))) =
          (1 / 2 : ℝ) * (∑ j ∈ Finset.Icc (513 : ℕ) 1023, (1 : ℝ) / (j : ℝ)) +
          (1 / 2 : ℝ) * (∑ j ∈ Finset.Icc (513 : ℕ) 1023, (1 : ℝ) / ((j + 1 : ℕ) : ℝ)) := by
        rw [← Finset.mul_sum, Finset.sum_add_distrib, mul_add]
      have hshift : (∑ j ∈ Finset.Icc (513 : ℕ) 1023, (1 : ℝ) / ((j + 1 : ℕ) : ℝ)) =
          ∑ m ∈ Finset.Icc (514 : ℕ) 1024, (1 : ℝ) / (m : ℝ) := by
        refine Finset.sum_nbij (fun j => j + 1) ?_ ?_ ?_ ?_
        · intro j hj; simp only [Finset.mem_Icc] at hj ⊢; omega
        · intro j1 _ j2 _ heq; dsimp only at heq; omega
        · intro m hm
          have hm1 : 514 ≤ m ∧ m ≤ 1024 := Finset.mem_Icc.mp hm
          exact ⟨m - 1, Finset.mem_Icc.mpr ⟨by omega, by omega⟩, by dsimp only; omega⟩
        · intro _ _; rfl
      have hsplit_top : Finset.Icc (513 : ℕ) 1024 = insert 1024 (Finset.Icc (513 : ℕ) 1023) := by
        ext x; simp only [Finset.mem_Icc, Finset.mem_insert]; omega
      have hsplit_bot : Finset.Icc (513 : ℕ) 1024 = insert 513 (Finset.Icc (514 : ℕ) 1024) := by
        ext x; simp only [Finset.mem_Icc, Finset.mem_insert]; omega
      have ha : (∑ j ∈ Finset.Icc (513 : ℕ) 1024, (1 : ℝ) / (j : ℝ)) =
          (1 / 1024 : ℝ) + ∑ j ∈ Finset.Icc (513 : ℕ) 1023, (1 : ℝ) / (j : ℝ) := by
        rw [hsplit_top, Finset.sum_insert (by simp)]; push_cast; rfl
      have hb : (∑ j ∈ Finset.Icc (513 : ℕ) 1024, (1 : ℝ) / (j : ℝ)) =
          (1 / 513 : ℝ) + ∑ m ∈ Finset.Icc (514 : ℕ) 1024, (1 : ℝ) / (m : ℝ) := by
        rw [hsplit_bot, Finset.sum_insert (by simp)]; push_cast; rfl
      rw [h1, hshift]
      linarith
    -- Tight midpoint UPPER bound: ∑_{j=513}^{1024} 1/j ≤ log(2049/1025)
    have hmid_step : ∀ j ∈ Finset.Icc (513 : ℕ) 1024,
        (1 : ℝ) / (j : ℝ) ≤ Real.log ((2 * (j + 1 : ℕ) - 1 : ℕ) : ℝ) - Real.log ((2 * j - 1 : ℕ) : ℝ) := by
      intro j hj
      have hj1 : 513 ≤ j := (Finset.mem_Icc.mp hj).1
      have hjr : (513 : ℝ) ≤ (j : ℝ) := by exact_mod_cast hj1
      have hj_pos : (0 : ℝ) < (j : ℝ) := by positivity
      have ht0 : 0 ≤ (1 : ℝ) / (2 * (j : ℝ)) := by positivity
      have ht1 : (1 : ℝ) / (2 * (j : ℝ)) < 1 := by
        rw [div_lt_one (by positivity)]; linarith
      have hm := two_mul_le_log_one_add_div_one_sub ht0 ht1
      have h2j1_pos : (0 : ℝ) < ((2 * j - 1 : ℕ) : ℝ) := by
        have : 0 < 2 * j - 1 := by omega
        exact_mod_cast this
      have h2j2_pos : (0 : ℝ) < ((2 * (j + 1 : ℕ) - 1 : ℕ) : ℝ) := by
        have : 0 < 2 * (j + 1) - 1 := by omega
        exact_mod_cast this
      have harg : (1 + (1 : ℝ) / (2 * (j : ℝ))) / (1 - (1 : ℝ) / (2 * (j : ℝ))) =
          ((2 * (j + 1 : ℕ) - 1 : ℕ) : ℝ) / ((2 * j - 1 : ℕ) : ℝ) := by
        have h1 : ((2 * (j + 1 : ℕ) - 1 : ℕ) : ℝ) = 2 * (j : ℝ) + 1 := by
          have : 2 * (j + 1) - 1 = 2 * j + 1 := by omega
          rw [this]; push_cast; rfl
        have h2 : ((2 * j - 1 : ℕ) : ℝ) = 2 * (j : ℝ) - 1 := by
          rw [Nat.cast_sub (by omega)]; push_cast; rfl
        rw [h1, h2]
        field_simp [ne_of_gt hj_pos, show 2 * (j : ℝ) - 1 ≠ 0 by linarith]
      have hl : 2 * ((1 : ℝ) / (2 * (j : ℝ))) = (1 : ℝ) / (j : ℝ) := by
        field_simp [ne_of_gt hj_pos]
      rw [harg, hl, Real.log_div (ne_of_gt h2j2_pos) (ne_of_gt h2j1_pos)] at hm
      exact hm
    have hsum_mid : ∑ j ∈ Finset.Icc (513 : ℕ) 1024, (1 : ℝ) / (j : ℝ) ≤
        Real.log 2049 - Real.log 1025 := by
      have h := Finset.sum_le_sum hmid_step
      have ht := htele 513 1024 (fun n => Real.log ((2 * n - 1 : ℕ) : ℝ)) (by omega)
      rw [ht] at h
      have h2049 : ((2 * (1024 + 1) - 1 : ℕ) : ℝ) = (2049 : ℝ) := by norm_num
      have h1025 : ((2 * 513 - 1 : ℕ) : ℝ) = (1025 : ℝ) := by norm_num
      rw [h2049, h1025] at h
      exact h
    have hlog_lo : Real.log 2 - (1 / 512 : ℝ) ≤ Real.log 1024 - Real.log 513 := by
      have h1 : Real.log 1024 - Real.log 513 = Real.log 2 - Real.log (513 / 512) := by
        rw [← Real.log_div (by norm_num) (by norm_num),
            ← Real.log_div (by norm_num) (by norm_num)]
        norm_num
      have h2 : Real.log (513 / 512 : ℝ) ≤ 1 / 512 := by
        have := Real.log_le_sub_one_of_pos (by norm_num : (0 : ℝ) < 513 / 512)
        linarith
      linarith
    have hlog_hi : Real.log 2049 - Real.log 1025 ≤ Real.log 2 - (1 / 2050 : ℝ) := by
      have h1 : Real.log 2049 - Real.log 1025 = Real.log 2 - Real.log (2050 / 2049) := by
        rw [← Real.log_div (by norm_num) (by norm_num),
            ← Real.log_div (by norm_num) (by norm_num)]
        norm_num
      have h2 : (1 / 2050 : ℝ) ≤ Real.log (2050 / 2049) := by
        have := Real.log_le_sub_one_of_pos (by norm_num : (0 : ℝ) < 2049 / 2050)
        have hinv : Real.log (2049 / 2050 : ℝ) = -Real.log (2050 / 2049) := by
          rw [← Real.log_inv, inv_div]
        linarith
      linarith
    have hl_gt := Real.log_two_gt_d9
    have hl_lt := Real.log_two_lt_d9
    constructor <;> linarith

/-! ## Section 3.1: Unweighted Poset Measures & Exact Axiom 2.2 Cycle-Frustration Peierls Bound (Theorem 3.1) -/

section FlatHolonomyBetti

variable {V : Type*} [Fintype V] [DecidableEq V]

/-- Undirected adjacency relation of a finite directed edge set `E : Finset (V × V)`. -/
def edgeSymm (E : Finset (V × V)) (u v : V) : Prop :=
  (u, v) ∈ E ∨ (v, u) ∈ E

/-- Connectedness setoid on `V` generated by `E`. -/
def connectedSetoid (E : Finset (V × V)) : Setoid V where
  r := Relation.EqvGen (edgeSymm E)
  iseqv := Relation.EqvGen.is_equivalence (edgeSymm E)

/-- Number of connected components `c(P)` of the finite graph/poset `(V, E)`. -/
public noncomputable def numComponents (V : Type*) [Fintype V] [DecidableEq V]
    (E : Finset (V × V)) : ℕ :=
  @Fintype.card (Quotient (connectedSetoid E)) (Fintype.ofFinite _)

/-- First Betti (cyclomatic) number `b_1(P) = |E| - |V| + c(P)` in `ℤ`. -/
public noncomputable def betti1 (V : Type*) [Fintype V] [DecidableEq V]
    (E : Finset (V × V)) : ℤ :=
  (E.card : ℤ) - (Fintype.card V : ℤ) + (numComponents V E : ℤ)

/-- Pure-gauge coboundary map `δ : (V → G) → (E → G)` sending a vertex gauge field `g` to
the flat link holonomy `(δ g)(u, v) = (g u)⁻¹ * g v`. -/
public def coboundary {G : Type*} [Group G] (E : Finset (V × V)) (g : V → G) (e : E) : G :=
  (g e.1.1)⁻¹ * g e.1.2

/-- Exact cardinality of the set of flat (pure-gauge coboundary) connections on ANY finite
graph/poset `(V, E)` and ANY finite group `G` (abelian or non-abelian):
`|Image(δ)| = |G|^{|V| - c(P)}`. -/
public theorem flat_connections_card
    (G : Type*) [Group G] [Fintype G] [DecidableEq G]
    (E : Finset (V × V)) [Fintype (Set.range (coboundary (G := G) E))] :
    Fintype.card (Set.range (coboundary (G := G) E)) =
      (Fintype.card G) ^ (Fintype.card V - numComponents V E) := by
  classical
  let s := connectedSetoid E
  let _ : Fintype (Quotient s) := Fintype.ofFinite _
  let base : Quotient s → V := Quotient.out
  have hbase_mk : ∀ k : Quotient s, Quotient.mk s (base k) = k :=
    fun k => Quotient.out_eq k
  have hbase_inj : Function.Injective base := by
    intro k1 k2 h
    have := congr_arg (Quotient.mk s) h
    rwa [hbase_mk, hbase_mk] at this
  let FixedGauge := {g : V → G // ∀ k : Quotient s, g (base k) = 1}
  let φ : FixedGauge → Set.range (coboundary (G := G) E) :=
    fun g => ⟨coboundary E g.1, ⟨g.1, rfl⟩⟩
  have hφ_inj : Function.Injective φ := by
    intro g1 g2 hEq
    have hcb : coboundary E g1.1 = coboundary E g2.1 := congr_arg Subtype.val hEq
    have hconst : ∀ u v : V, s.r u v →
        g2.1 u * (g1.1 u)⁻¹ = g2.1 v * (g1.1 v)⁻¹ := by
      intro u v huv
      induction huv with
      | rel x y hxy =>
        rcases hxy with h | h
        · have he := congr_fun hcb ⟨(x, y), h⟩
          simp only [coboundary] at he
          calc g2.1 x * (g1.1 x)⁻¹
              = g2.1 x * ((g1.1 x)⁻¹ * g1.1 y) * (g1.1 y)⁻¹ := by group
            _ = g2.1 x * ((g2.1 x)⁻¹ * g2.1 y) * (g1.1 y)⁻¹ := by rw [he]
            _ = g2.1 y * (g1.1 y)⁻¹ := by group
        · have he := congr_fun hcb ⟨(y, x), h⟩
          simp only [coboundary] at he
          calc g2.1 x * (g1.1 x)⁻¹
              = g2.1 y * ((g2.1 y)⁻¹ * g2.1 x) * (g1.1 x)⁻¹ := by group
            _ = g2.1 y * ((g1.1 y)⁻¹ * g1.1 x) * (g1.1 x)⁻¹ := by rw [← he]
            _ = g2.1 y * (g1.1 y)⁻¹ := by group
      | refl _ => rfl
      | symm _ _ _ ih => exact ih.symm
      | trans _ _ _ _ _ ih1 ih2 => exact ih1.trans ih2
    apply Subtype.ext
    funext v
    let k := Quotient.mk s v
    have hrel : s.r (base k) v := Quotient.exact (hbase_mk k)
    have hv := hconst (base k) v hrel
    rw [g1.2 k, g2.2 k, inv_one, mul_one] at hv
    exact (mul_inv_eq_one.mp hv.symm).symm
  have hφ_surj : Function.Surjective φ := by
    rintro ⟨h, ⟨g, rfl⟩⟩
    let g' : V → G := fun v => (g (base (Quotient.mk s v)))⁻¹ * g v
    have hg'_base : ∀ k : Quotient s, g' (base k) = 1 := by
      intro k
      simp only [g', hbase_mk, inv_mul_cancel]
    refine ⟨⟨g', hg'_base⟩, Subtype.ext ?_⟩
    funext e
    simp only [φ, coboundary, g']
    have hsame : Quotient.mk s e.1.1 = Quotient.mk s e.1.2 :=
      Quotient.sound (Relation.EqvGen.rel e.1.1 e.1.2 (Or.inl e.2))
    rw [hsame]
    group
  have hφ_equiv : FixedGauge ≃ Set.range (coboundary (G := G) E) :=
    Equiv.ofBijective φ ⟨hφ_inj, hφ_surj⟩
  let NonBase := {v : V // v ∉ Set.range base}
  let ψ : FixedGauge → (NonBase → G) := fun g v => g.1 v.1
  let ψinv : (NonBase → G) → FixedGauge := fun f =>
    ⟨fun v => if hv : v ∈ Set.range base then 1 else f ⟨v, hv⟩,
     fun k => by simp [Set.mem_range]⟩
  have hψ_equiv : FixedGauge ≃ (NonBase → G) :=
    { toFun := ψ
      invFun := ψinv
      left_inv := fun g => by
        apply Subtype.ext
        funext v
        simp only [ψ, ψinv]
        split_ifs with hv
        · rcases hv with ⟨k, rfl⟩
          exact (g.2 k).symm
        · rfl
      right_inv := fun f => by
        funext ⟨v, hv⟩
        simp only [ψ, ψinv, hv, ↓reduceDIte] }
  have hbase_equiv : Quotient s ≃ {v : V // v ∈ Set.range base} :=
    Equiv.ofInjective base hbase_inj
  have hcard_base : Fintype.card {v : V // v ∈ Set.range base} = numComponents V E := by
    rw [← Fintype.card_congr hbase_equiv]
    unfold numComponents
    exact Fintype.card_congr (Equiv.refl _)
  have hcard_nonbase : Fintype.card NonBase = Fintype.card V - numComponents V E := by
    have hc : Fintype.card {v : V // v ∉ Set.range base} =
        Fintype.card V - Fintype.card {v : V // v ∈ Set.range base} :=
      Fintype.card_subtype_compl (fun v : V => v ∈ Set.range base)
    rw [hcard_base] at hc
    exact hc
  calc Fintype.card (Set.range (coboundary (G := G) E))
      = Fintype.card FixedGauge := (Fintype.card_congr hφ_equiv).symm
    _ = Fintype.card (NonBase → G) := Fintype.card_congr hψ_equiv
    _ = (Fintype.card G) ^ (Fintype.card NonBase) := Fintype.card_fun
    _ = (Fintype.card G) ^ (Fintype.card V - numComponents V E) := by rw [hcard_nonbase]

/-- Exact normalized flat-diamond probability `P_flat(G, P) = |G|^{-b_1(P)}` for ANY finite
group `G` and ANY finite graph/poset `(V, E)`. -/
public theorem flat_holonomy_prob_eq_inv_betti
    (G : Type*) [Group G] [Fintype G] [DecidableEq G]
    (E : Finset (V × V)) [Fintype (Set.range (coboundary (G := G) E))] :
    (Fintype.card (Set.range (coboundary (G := G) E)) : ℝ) /
        (Fintype.card (E → G) : ℝ) =
      (Fintype.card G : ℝ) ^ (-(betti1 V E)) := by
  classical
  have hcard := flat_connections_card (V := V) G E
  have hG_pos : (0 : ℝ) < (Fintype.card G : ℝ) := by
    have : 0 < Fintype.card G := Fintype.card_pos_iff.mpr ⟨1⟩
    exact_mod_cast this
  have hG_ne : (Fintype.card G : ℝ) ≠ 0 := ne_of_gt hG_pos
  have hc_le : numComponents V E ≤ Fintype.card V := by
    unfold numComponents
    let _ : Fintype (Quotient (connectedSetoid E)) := Fintype.ofFinite _
    exact Fintype.card_le_of_surjective (Quotient.mk (connectedSetoid E)) Quotient.exists_rep
  rw [hcard, Fintype.card_fun, Fintype.card_coe]
  push_cast
  rw [← zpow_natCast, ← zpow_natCast, ← zpow_sub₀ hG_ne]
  congr 1
  unfold betti1
  have hsub : ((Fintype.card V - numComponents V E : ℕ) : ℤ) =
      (Fintype.card V : ℤ) - (numComponents V E : ℤ) := Int.ofNat_sub hc_le
  omega

end FlatHolonomyBetti

/-- Exact normalized `2I` finite-`β` Wilson-diamond cycle frustration penalty
`α_eff(β) = -ln((1/120) ∑_{g ∈ 2I} exp(-β (1 - q_0(g))))`. -/
public noncomputable def wilsonAvg2I (β : ℝ) : ℝ :=
  (1 / 120 : ℝ) *
    (1 +
     Real.exp (-2 * β) +
     12 * Real.exp (-β * (1 - phi / 2)) +
     12 * Real.exp (-β * (1 + phi / 2)) +
     20 * Real.exp (-β * (1 / 2)) +
     20 * Real.exp (-β * (3 / 2)) +
     12 * Real.exp (-β * (1 - phi⁻¹ / 2)) +
     12 * Real.exp (-β * (1 + phi⁻¹ / 2)) +
     30 * Real.exp (-β))

public noncomputable def alphaEff2I (β : ℝ) : ℝ :=
  -Real.log (wilsonAvg2I β)

/-- Sparse `3`-layer poset free energy per adjacent-layer slot `f_g(p) = p ln g + p ln p + (1-p) ln(1-p)`. -/
public noncomputable def sparseLayerFreeEnergy (g p : ℝ) : ℝ :=
  p * Real.log g + p * Real.log p + (1 - p) * Real.log (1 - p)

lemma wilsonAvg2I_pos (β : ℝ) : 0 < wilsonAvg2I β := by
  unfold wilsonAvg2I
  positivity

lemma wilsonAvg2I_zero : wilsonAvg2I 0 = 1 := by
  unfold wilsonAvg2I
  norm_num

lemma wilsonAvg2I_strictAnti : StrictAnti wilsonAvg2I := by
  intro a b hab
  unfold wilsonAvg2I
  have hp := phi_pos
  have h1 : 0 < 1 - phi / 2 := by linarith [phi_lt]
  have h2 : 0 < 1 + phi / 2 := by linarith
  have h3 : 0 < 1 - phi⁻¹ / 2 := by
    have : phi⁻¹ < 1 := inv_lt_one_of_one_lt₀ (by linarith [phi_gt])
    linarith
  have h4 : 0 < 1 + phi⁻¹ / 2 := by positivity
  have e0 : Real.exp (-2 * b) < Real.exp (-2 * a) := Real.exp_lt_exp.mpr (by linarith)
  have e1 : Real.exp (-b * (1 - phi / 2)) < Real.exp (-a * (1 - phi / 2)) :=
    Real.exp_lt_exp.mpr (by nlinarith)
  have e2 : Real.exp (-b * (1 + phi / 2)) < Real.exp (-a * (1 + phi / 2)) :=
    Real.exp_lt_exp.mpr (by nlinarith)
  have e3 : Real.exp (-b * (1 / 2)) < Real.exp (-a * (1 / 2)) :=
    Real.exp_lt_exp.mpr (by linarith)
  have e4 : Real.exp (-b * (3 / 2)) < Real.exp (-a * (3 / 2)) :=
    Real.exp_lt_exp.mpr (by linarith)
  have e5 : Real.exp (-b * (1 - phi⁻¹ / 2)) < Real.exp (-a * (1 - phi⁻¹ / 2)) :=
    Real.exp_lt_exp.mpr (by nlinarith)
  have e6 : Real.exp (-b * (1 + phi⁻¹ / 2)) < Real.exp (-a * (1 + phi⁻¹ / 2)) :=
    Real.exp_lt_exp.mpr (by nlinarith)
  have e7 : Real.exp (-b) < Real.exp (-a) := Real.exp_lt_exp.mpr (by linarith)
  linarith

lemma alphaEff2I_strictMono : StrictMono alphaEff2I := by
  intro a b hab
  unfold alphaEff2I
  have h := wilsonAvg2I_strictAnti hab
  have hlog := Real.log_lt_log (wilsonAvg2I_pos b) h
  linarith

lemma alphaEff2I_continuous : Continuous alphaEff2I := by
  unfold alphaEff2I wilsonAvg2I
  apply Continuous.neg
  apply Continuous.log
  · fun_prop
  · intro x
    exact ne_of_gt (wilsonAvg2I_pos x)

/-- Rational lower and upper bounds on `Real.exp (-x)` for `0 ≤ x ≤ 4` via degree-6 Taylor on `-x / 4`. -/
lemma exp_neg_bounds_via_quart {x : ℝ} (hx0 : 0 ≤ x) (hx4 : x ≤ 4) :
    let t := -x / 4
    let p6 := 1 + t + t ^ 2 / 2 + t ^ 3 / 6 + t ^ 4 / 24 + t ^ 5 / 120
    (p6 - |t| ^ 6 / 600) ^ 4 ≤ Real.exp (-x) ∧
    Real.exp (-x) ≤ (p6 + |t| ^ 6 / 600) ^ 4 := by
  intro t p6
  have ht_abs : |t| ≤ 1 := by
    rw [abs_le]
    constructor <;> simp only [t] <;> linarith
  have hb := Real.exp_bound ht_abs (n := 6) (by norm_num)
  have hsum : (∑ m ∈ Finset.range 6, t ^ m / (m.factorial : ℝ)) = p6 := by
    simp only [Finset.sum_range_succ, Finset.range_zero, Finset.sum_empty, Nat.factorial, p6]
    ring
  rw [hsum] at hb
  have hcoeff : (Nat.succ 6 : ℝ) / ((Nat.factorial 6 : ℝ) * (6 : ℝ)) ≤ 1 / 600 := by
    norm_num [Nat.factorial]
  have herr : |Real.exp t - p6| ≤ |t| ^ 6 / 600 := by
    calc |Real.exp t - p6|
        ≤ |t| ^ 6 * ((Nat.succ 6 : ℝ) / ((Nat.factorial 6 : ℝ) * (6 : ℝ))) := hb
      _ ≤ |t| ^ 6 * (1 / 600) := by gcongr
      _ = |t| ^ 6 / 600 := by ring
  have hlo : p6 - |t| ^ 6 / 600 ≤ Real.exp t := by linarith [(abs_le.mp herr).1]
  have hhi : Real.exp t ≤ p6 + |t| ^ 6 / 600 := by linarith [(abs_le.mp herr).2]
  have hexp4 : (Real.exp t) ^ 4 = Real.exp (-x) := by
    rw [← Real.exp_nat_mul]
    congr 1
    simp only [t]
    ring
  have hp6_pos : 0 ≤ p6 - |t| ^ 6 / 600 := by
    have ht_nonpos : t ≤ 0 := by simp only [t]; linarith
    have ht_ge : -1 ≤ t := by simp only [t]; linarith
    have habs : |t| = -t := abs_of_nonpos ht_nonpos
    rw [habs]
    have hfac : p6 - (-t) ^ 6 / 600 =
        (1 + t) + (t ^ 2 / 2) * (1 + t / 3) + (t ^ 4 / 24) * (1 + t / 5 - t ^ 2 / 25) := by
      simp only [p6]; ring
    rw [hfac]
    have h1 : 0 ≤ 1 + t := by linarith
    have h2 : 0 ≤ (t ^ 2 / 2) * (1 + t / 3) := mul_nonneg (by positivity) (by linarith)
    have ht2 : t ^ 2 ≤ 1 := by nlinarith
    have h3 : 0 ≤ (t ^ 4 / 24) * (1 + t / 5 - t ^ 2 / 25) :=
      mul_nonneg (by positivity) (by linarith)
    linarith
  rw [← hexp4]
  constructor
  · exact pow_le_pow_left₀ hp6_pos hlo 4
  · exact pow_le_pow_left₀ (le_of_lt (Real.exp_pos t)) hhi 4

lemma wilsonAvg2I_kr_brackets :
    (1 / 4 : ℝ) < wilsonAvg2I 0.7692 ∧
    (1 / 4 : ℝ) < wilsonAvg2I 1.745 ∧
    wilsonAvg2I 1.746 < (1 / 4 : ℝ) := by
  have hphi_gt := phi_gt
  have hphi_lt := phi_lt
  have hinv_gt : (0.618032 : ℝ) < phi⁻¹ := by
    have : phi - 1 = phi⁻¹ := by
      have hp := ne_of_gt phi_pos
      field_simp [hp]; nlinarith [phi_sq]
    linarith
  have hinv_lt : phi⁻¹ < (0.618036 : ℝ) := by
    have : phi - 1 = phi⁻¹ := by
      have hp := ne_of_gt phi_pos
      field_simp [hp]; nlinarith [phi_sq]
    linarith
  have hexp_lo : ∀ {c d : ℝ}, 0 ≤ d → d ≤ 4 → c ≤ d →
      let t := -d / 4
      (1 + t + t ^ 2 / 2 + t ^ 3 / 6 + t ^ 4 / 24 + t ^ 5 / 120 - (-t) ^ 6 / 600) ^ 4 ≤
        Real.exp (-c) := by
    intro c d hd0 hd4 hcd t
    have h1 := (exp_neg_bounds_via_quart hd0 hd4).1
    have h2 : Real.exp (-d) ≤ Real.exp (-c) := Real.exp_le_exp.mpr (by linarith)
    have habs : |-d / 4| = -(-d / 4) := abs_of_nonpos (by linarith)
    rw [habs] at h1
    exact le_trans h1 h2
  have hexp_hi : ∀ {c d : ℝ}, 0 ≤ d → d ≤ 4 → d ≤ c →
      let t := -d / 4
      Real.exp (-c) ≤
        (1 + t + t ^ 2 / 2 + t ^ 3 / 6 + t ^ 4 / 24 + t ^ 5 / 120 + (-t) ^ 6 / 600) ^ 4 := by
    intro c d hd0 hd4 hdc t
    have h1 := (exp_neg_bounds_via_quart hd0 hd4).2
    have h2 : Real.exp (-c) ≤ Real.exp (-d) := Real.exp_le_exp.mpr (by linarith)
    have habs : |-d / 4| = -(-d / 4) := abs_of_nonpos (by linarith)
    rw [habs] at h1
    exact le_trans h2 h1
  have h1745 : (1 / 4 : ℝ) < wilsonAvg2I 1.745 := by
    unfold wilsonAvg2I
    have e0 := hexp_lo (c := 2 * 1.745) (d := 3.49) (by norm_num) (by norm_num) (by norm_num)
    have e1 := hexp_lo (c := 1.745 * (1 - phi / 2)) (d := 0.3333) (by norm_num) (by norm_num) (by linarith)
    have e2 := hexp_lo (c := 1.745 * (1 + phi / 2)) (d := 3.1568) (by norm_num) (by norm_num) (by linarith)
    have e3 := hexp_lo (c := 1.745 * (1 / 2)) (d := 0.8725) (by norm_num) (by norm_num) (by norm_num)
    have e4 := hexp_lo (c := 1.745 * (3 / 2)) (d := 2.6175) (by norm_num) (by norm_num) (by norm_num)
    have e5 := hexp_lo (c := 1.745 * (1 - phi⁻¹ / 2)) (d := 1.2058) (by norm_num) (by norm_num) (by linarith)
    have e6 := hexp_lo (c := 1.745 * (1 + phi⁻¹ / 2)) (d := 2.2843) (by norm_num) (by norm_num) (by linarith)
    have e7 := hexp_lo (c := 1.745) (d := 1.745) (by norm_num) (by norm_num) (by norm_num)
    have eq_neg : ∀ x y : ℝ, -x * y = -(x * y) := fun _ _ => by ring
    simp only [eq_neg]
    norm_num at e0 e1 e2 e3 e4 e5 e6 e7
    linarith
  have h1746 : wilsonAvg2I 1.746 < (1 / 4 : ℝ) := by
    unfold wilsonAvg2I
    have e0 := hexp_hi (c := 2 * 1.746) (d := 3.492) (by norm_num) (by norm_num) (by norm_num)
    have e1 := hexp_hi (c := 1.746 * (1 - phi / 2)) (d := 0.3334) (by norm_num) (by norm_num) (by linarith)
    have e2 := hexp_hi (c := 1.746 * (1 + phi / 2)) (d := 3.1585) (by norm_num) (by norm_num) (by linarith)
    have e3 := hexp_hi (c := 1.746 * (1 / 2)) (d := 0.873) (by norm_num) (by norm_num) (by norm_num)
    have e4 := hexp_hi (c := 1.746 * (3 / 2)) (d := 2.619) (by norm_num) (by norm_num) (by norm_num)
    have e5 := hexp_hi (c := 1.746 * (1 - phi⁻¹ / 2)) (d := 1.2064) (by norm_num) (by norm_num) (by linarith)
    have e6 := hexp_hi (c := 1.746 * (1 + phi⁻¹ / 2)) (d := 2.2855) (by norm_num) (by norm_num) (by linarith)
    have e7 := hexp_hi (c := 1.746) (d := 1.746) (by norm_num) (by norm_num) (by norm_num)
    have eq_neg : ∀ x y : ℝ, -x * y = -(x * y) := fun _ _ => by ring
    simp only [eq_neg]
    norm_num at e0 e1 e2 e3 e4 e5 e6 e7
    linarith
  have h07692 : (1 / 4 : ℝ) < wilsonAvg2I 0.7692 :=
    lt_trans h1745 (wilsonAvg2I_strictAnti (by norm_num))
  exact ⟨h07692, h1745, h1746⟩

/-- Fast chunked sum helper for `v600List`. -/
lemma v600_sum_split (f : Vec4G → GoldenInt) :
    (v600List.map f).sum =
      (v600TypeA.map f).sum + (v600TypeB.map f).sum +
        (typeCBase.map fun u => ((signOrbit8 u).map f).sum).sum := by
  have hC : (v600TypeC.map f).sum = (typeCBase.map fun u => ((signOrbit8 u).map f).sum).sum := by
    unfold v600TypeC
    induction typeCBase with
    | nil => simp
    | cons u us ih =>
      simp only [List.flatMap_cons, List.map_append, List.sum_append, List.map_cons,
        List.sum_cons, ih]
  unfold v600List
  simp only [List.map_append, List.sum_append, hC]

/-- Theorem 3.1 (Paper VIII): Unweighted poset measure no-go, concrete flat-diamond counts,
exact dense-KR threshold `2 ln 2`, unique finite-`β` critical coupling `β_KR(2I) ∈ (1.745, 1.746)`,
sparse 3-layer saddle point, 4-valent `2I` aliasing onset, and exact `2I` real Schur covariance. -/
public theorem thm_3_1_unweighted_nogo_and_axiom22_kr :
    (∀ g : ℝ, 2 ≤ g →
      Filter.Tendsto (fun N : ℝ => N * Real.log g - (Real.log 2 / 4) * N ^ 2)
        Filter.atTop Filter.atBot) ∧
    ((3 : ℝ) ^ (5 - 1 : ℕ) / (3 : ℝ) ^ 6 = 1 / 9 ∧
     (8 : ℝ) ^ (4 - 1 : ℕ) / (8 : ℝ) ^ 4 = 1 / 8) ∧
    ((∀ α : ℝ, α / 8 > Real.log 2 / 4 ↔ α > 2 * Real.log 2) ∧
     (1.3862 : ℝ) < 2 * Real.log 2 ∧ 2 * Real.log 2 < (1.3864 : ℝ) ∧
     Real.log 120 > 3.45 * (2 * Real.log 2) ∧
     Real.log 6298560 > 11.29 * (2 * Real.log 2)) ∧
    (∃! β_KR : ℝ, alphaEff2I β_KR = 2 * Real.log 2 ∧
      (1.745 : ℝ) < β_KR ∧ β_KR < (1.746 : ℝ) ∧
      (∀ β : ℝ, alphaEff2I β > 2 * Real.log 2 ↔ β > β_KR) ∧
      alphaEff2I 0.7692 < 2 * Real.log 2) ∧
    (∀ g : ℝ, 0 < g →
      sparseLayerFreeEnergy g (1 / (g + 1)) = -Real.log (1 + 1 / g) ∧
      sparseLayerFreeEnergy g (1 / (g + 1)) < 0 ∧
      (∀ p : ℝ, 0 < p → p < 1 →
        sparseLayerFreeEnergy g (1 / (g + 1)) ≤ sparseLayerFreeEnergy g p)) ∧
    (vertexSum2I [1, 1, 1, 1] = GoldenInt.ofInt (120 * 2) ∧
     vertexSum2I [2, 2, 2, 2] = GoldenInt.ofInt (120 * 3) ∧
     vertexSum2I [3, 3, 3, 3] = GoldenInt.ofInt (120 * 5) ∧
     vertexSum2I [4, 4, 4, 4] = GoldenInt.ofInt (120 * 11)) ∧
    ((v600List.map fun y => y.x0 * y.x0).sum = GoldenInt.ofInt 120 ∧
     (v600List.map fun y => y.x1 * y.x1).sum = GoldenInt.ofInt 120 ∧
     (v600List.map fun y => y.x2 * y.x2).sum = GoldenInt.ofInt 120 ∧
     (v600List.map fun y => y.x3 * y.x3).sum = GoldenInt.ofInt 120 ∧
     (v600List.map fun y => y.x0 * y.x1).sum = 0 ∧
     (v600List.map fun y => y.x0 * y.x2).sum = 0 ∧
     (v600List.map fun y => y.x0 * y.x3).sum = 0 ∧
     (v600List.map fun y => y.x1 * y.x2).sum = 0 ∧
     (v600List.map fun y => y.x1 * y.x3).sum = 0 ∧
     (v600List.map fun y => y.x2 * y.x3).sum = 0) := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro g _
    have hc_pos : 0 < Real.log 2 / 4 := by
      have := Real.log_two_gt_d9; linarith
    refine Filter.tendsto_atTop_atBot.mpr (fun M => ?_)
    let N0 : ℝ := max 1 ((Real.log g + |M| + 1) / (Real.log 2 / 4))
    refine ⟨N0, fun N hN => ?_⟩
    have hN1 : 1 ≤ N := le_trans (le_max_left _ _) hN
    have hN2 : (Real.log g + |M| + 1) / (Real.log 2 / 4) ≤ N :=
      le_trans (le_max_right _ _) hN
    have hmul : Real.log g + |M| + 1 ≤ (Real.log 2 / 4) * N := by
      rwa [div_le_iff₀ hc_pos, mul_comm] at hN2
    have hN_nonneg : 0 ≤ N := by linarith
    have hmulN : N * (Real.log g + |M| + 1) ≤ (Real.log 2 / 4) * N ^ 2 := by
      calc N * (Real.log g + |M| + 1)
          ≤ N * ((Real.log 2 / 4) * N) := mul_le_mul_of_nonneg_left hmul hN_nonneg
        _ = (Real.log 2 / 4) * N ^ 2 := by ring
    have hM1 : -|M| ≤ M := neg_abs_le M
    have hM2 : M ≤ |M| := le_abs_self M
    have hN_abs : |M| ≤ N * |M| := by nlinarith [abs_nonneg M]
    nlinarith
  · norm_num
  · have hl_gt := Real.log_two_gt_d9
    have hl_lt := Real.log_two_lt_d9
    refine ⟨fun α => by constructor <;> intro h <;> linarith, by linarith, by linarith, ?_, ?_⟩
    · have h120 : (120 : ℝ) = (2 : ℝ) ^ 7 / (16 / 15 : ℝ) := by norm_num
      have hlog120 : Real.log 120 = 7 * Real.log 2 - Real.log (16 / 15) := by
        have := congr_arg Real.log h120
        rw [Real.log_div (by positivity) (by norm_num), Real.log_pow] at this
        push_cast at this
        exact this
      have h1615 : Real.log (16 / 15 : ℝ) ≤ 1 / 15 := by
        have := Real.log_le_sub_one_of_pos (by norm_num : (0 : ℝ) < 16 / 15)
        linarith
      linarith
    · have h1 : (2 : ℝ) ^ 21 * 3 < 6298560 := by norm_num
      have h2 : (2 : ℝ) ^ 19 < (3 : ℝ) ^ 12 := by norm_num
      have hlog1 : 21 * Real.log 2 + Real.log 3 < Real.log 6298560 := by
        have := Real.log_lt_log (by positivity) h1
        rw [Real.log_mul (by positivity) (by norm_num), Real.log_pow] at this
        push_cast at this
        exact this
      have hlog2 : 19 * Real.log 2 < 12 * Real.log 3 := by
        have := Real.log_lt_log (by positivity) h2
        rw [Real.log_pow, Real.log_pow] at this
        push_cast at this
        exact this
      linarith
  · have hbr := wilsonAvg2I_kr_brackets
    have htwo_ln2 : 2 * Real.log 2 = -Real.log (1 / 4 : ℝ) := by
      have : (1 / 4 : ℝ) = ((2 : ℝ) ^ 2)⁻¹ := by norm_num
      rw [this, Real.log_inv, Real.log_pow]
      push_cast
      ring
    have ha_07692 : alphaEff2I 0.7692 < 2 * Real.log 2 := by
      unfold alphaEff2I
      rw [htwo_ln2]
      have := Real.log_lt_log (by norm_num) hbr.1
      linarith
    have ha_lo : alphaEff2I 1.745 < 2 * Real.log 2 := by
      unfold alphaEff2I
      rw [htwo_ln2]
      have := Real.log_lt_log (by norm_num) hbr.2.1
      linarith
    have ha_hi : 2 * Real.log 2 < alphaEff2I 1.746 := by
      unfold alphaEff2I
      rw [htwo_ln2]
      have := Real.log_lt_log (wilsonAvg2I_pos 1.746) hbr.2.2
      linarith
    have hivt := intermediate_value_Icc (by norm_num : (1.745 : ℝ) ≤ 1.746)
      alphaEff2I_continuous.continuousOn
    have hmem : 2 * Real.log 2 ∈ Set.Icc (alphaEff2I 1.745) (alphaEff2I 1.746) :=
      ⟨le_of_lt ha_lo, le_of_lt ha_hi⟩
    rcases hivt hmem with ⟨β_KR, ⟨hge, hle⟩, hval⟩
    have hgt : (1.745 : ℝ) < β_KR := lt_of_le_of_ne hge (fun h => by subst h; linarith)
    have hlt : β_KR < (1.746 : ℝ) := lt_of_le_of_ne hle (fun h => by subst h; linarith)
    refine ⟨β_KR, ⟨hval, hgt, hlt, ?_, ha_07692⟩, ?_⟩
    · intro β
      rw [← hval]
      exact alphaEff2I_strictMono.lt_iff_lt
    · intro y ⟨hy_val, _, _, _, _⟩
      exact alphaEff2I_strictMono.injective (hy_val.trans hval.symm)
  · intro g hg
    have hg1 : 0 < g + 1 := by linarith
    have hp_pos : 0 < 1 / (g + 1) := by positivity
    have h1mp : 1 - 1 / (g + 1) = g / (g + 1) := by
      field_simp [ne_of_gt hg1]; ring
    have hval : sparseLayerFreeEnergy g (1 / (g + 1)) = -Real.log (1 + 1 / g) := by
      unfold sparseLayerFreeEnergy
      rw [h1mp, Real.log_div (by norm_num) (ne_of_gt hg1), Real.log_one, zero_sub,
          Real.log_div (ne_of_gt hg) (ne_of_gt hg1)]
      have h1g : 1 + 1 / g = (g + 1) / g := by field_simp [ne_of_gt hg]
      rw [h1g, Real.log_div (ne_of_gt hg1) (ne_of_gt hg)]
      field_simp [ne_of_gt hg1]
      ring
    have hneg : sparseLayerFreeEnergy g (1 / (g + 1)) < 0 := by
      rw [hval]
      have : 1 < 1 + 1 / g := by linarith [div_pos one_pos hg]
      linarith [Real.log_pos this]
    refine ⟨hval, hneg, ?_⟩
    intro p hp0 hp1
    rw [hval]
    set ps : ℝ := 1 / (g + 1)
    have hps_pos : 0 < ps := hp_pos
    have h1mps_pos : 0 < 1 - ps := by rw [h1mp]; positivity
    have h1mp_pos : 0 < 1 - p := by linarith
    have hkl : sparseLayerFreeEnergy g p - (-Real.log (1 + 1 / g)) =
        p * Real.log (p / ps) + (1 - p) * Real.log ((1 - p) / (1 - ps)) := by
      unfold sparseLayerFreeEnergy
      rw [Real.log_div (ne_of_gt hp0) (ne_of_gt hps_pos),
          Real.log_div (ne_of_gt h1mp_pos) (ne_of_gt h1mps_pos)]
      have hlog_ps : Real.log ps = -Real.log (g + 1) := by
        simp only [ps, one_div, Real.log_inv]
      have hlog_1mps : Real.log (1 - ps) = Real.log g - Real.log (g + 1) := by
        rw [show 1 - ps = g / (g + 1) from h1mp, Real.log_div (ne_of_gt hg) (ne_of_gt hg1)]
      have hlog_1g : Real.log (1 + 1 / g) = Real.log (g + 1) - Real.log g := by
        rw [show 1 + 1 / g = (g + 1) / g by field_simp [ne_of_gt hg],
            Real.log_div (ne_of_gt hg1) (ne_of_gt hg)]
      rw [hlog_ps, hlog_1mps, hlog_1g]
      ring
    have h1 : Real.log (ps / p) ≤ ps / p - 1 := Real.log_le_sub_one_of_pos (div_pos hps_pos hp0)
    have h2 : Real.log ((1 - ps) / (1 - p)) ≤ (1 - ps) / (1 - p) - 1 :=
      Real.log_le_sub_one_of_pos (div_pos h1mps_pos h1mp_pos)
    have h1' : p - ps ≤ p * Real.log (p / ps) := by
      have : Real.log (p / ps) = -Real.log (ps / p) := by
        rw [← Real.log_inv, inv_div]
      rw [this]
      have hm := mul_le_mul_of_nonneg_left h1 (le_of_lt hp0)
      have hmul : p * (ps / p - 1) = ps - p := by field_simp [ne_of_gt hp0]
      linarith
    have h2' : (1 - p) - (1 - ps) ≤ (1 - p) * Real.log ((1 - p) / (1 - ps)) := by
      have : Real.log ((1 - p) / (1 - ps)) = -Real.log ((1 - ps) / (1 - p)) := by
        rw [← Real.log_inv, inv_div]
      rw [this]
      have hm := mul_le_mul_of_nonneg_left h2 (le_of_lt h1mp_pos)
      have hmul : (1 - p) * ((1 - ps) / (1 - p) - 1) = (1 - ps) - (1 - p) := by
        field_simp [ne_of_gt h1mp_pos]
      linarith
    linarith
  · refine ⟨?_, ?_, ?_, ?_⟩ <;> (rw [vertexSum2I_fast_class]; decide)
  · refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
      (rw [v600_sum_split]; decide)

/-! ## Section 3.2: Explicit Anomalous Cubic-Graviton Tensor & UV Phenomenology (Theorem 3.2) -/

/-- Real Chebyshev character `U_n(c)` of degree `n` evaluated at `c = cos(θ/2)` (`U_{2j}(cos(θ/2)) = χ_j(θ)`). -/
public def chebUR : ℕ → ℝ → ℝ
  | 0, _ => 1
  | 1, c => 2 * c
  | n + 2, c => 2 * c * chebUR (n + 1) c - chebUR n c

/-- Exact character identity for the symmetric cube of spin-2 (`V_2 = 5`). -/
lemma sym3_spin2_char_decomp (c : ℝ) :
    (1 / 6 : ℝ) *
      (chebUR 4 c ^ 3 +
       3 * chebUR 4 c * chebUR 4 (2 * c ^ 2 - 1) +
       2 * chebUR 4 (4 * c ^ 3 - 3 * c)) =
    chebUR 0 c + chebUR 4 c + chebUR 6 c + chebUR 8 c + chebUR 12 c := by
  simp only [chebUR]
  ring

/-- The 6 unnormalized icosahedral axes in `ℤ[φ]^3` (`(0, ±φ, 1), (±φ, 1, 0), (1, 0, ±φ)`),
preserved up to sign by every `SO(3)` rotation of `2I` (`v600List`). -/
public def icoAxisG : Fin 6 → Fin 3 → GoldenInt
  | 0 => ![0, GoldenInt.phiG, 1]
  | 1 => ![0, -GoldenInt.phiG, 1]
  | 2 => ![GoldenInt.phiG, 1, 0]
  | 3 => ![-GoldenInt.phiG, 1, 0]
  | 4 => ![1, 0, GoldenInt.phiG]
  | 5 => ![1, 0, -GoldenInt.phiG]

/-- Normalized real icosahedral unit axes `v_i ∈ S^2 ⊂ ℝ^3`. -/
public noncomputable def icoAxisR (i : Fin 6) (k : Fin 3) : ℝ :=
  GoldenInt.toReal (icoAxisG i k) / Real.sqrt (1 + phi ^ 2)

/-- Exact `4 · R(q) ∈ M_3(ℤ[φ])` for a doubled unit quaternion `y = 2q ∈ v600List`. -/
public def quatToSO3_4G (y : Vec4G) : Matrix (Fin 3) (Fin 3) GoldenInt :=
  let w := y.x0; let x := y.x1; let yv := y.x2; let z := y.x3
  !![w * w + x * x - yv * yv - z * z, GoldenInt.ofInt 2 * (x * yv - w * z), GoldenInt.ofInt 2 * (x * z + w * yv);
     GoldenInt.ofInt 2 * (x * yv + w * z), w * w - x * x + yv * yv - z * z, GoldenInt.ofInt 2 * (yv * z - w * x);
     GoldenInt.ofInt 2 * (x * z - w * yv), GoldenInt.ofInt 2 * (yv * z + w * x), w * w - x * x - yv * yv + z * z]

/-- Real `SO(3)` matrix `R(q) = (1/4) · quatToSO3_4G(y)` for `y ∈ v600List`. -/
public noncomputable def quatToSO3R (y : Vec4G) : Matrix (Fin 3) (Fin 3) ℝ :=
  Matrix.of fun i j => GoldenInt.toReal (quatToSO3_4G y i j) / 4

/-- Orthonormal basis `{E_0, E_1, E_2, E_3, E_4}` of `V_2 = Sym^2_0(ℝ^3)` with `⟨A, B⟩ = Tr(A B)`. -/
public noncomputable def spin2Basis : Fin 5 → Matrix (Fin 3) (Fin 3) ℝ
  | 0 => !![1 / Real.sqrt 2, 0, 0; 0, -1 / Real.sqrt 2, 0; 0, 0, 0]
  | 1 => !![1 / Real.sqrt 6, 0, 0; 0, 1 / Real.sqrt 6, 0; 0, 0, -2 / Real.sqrt 6]
  | 2 => !![0, 1 / Real.sqrt 2, 0; 1 / Real.sqrt 2, 0, 0; 0, 0, 0]
  | 3 => !![0, 0, 1 / Real.sqrt 2; 0, 0, 0; 1 / Real.sqrt 2, 0, 0]
  | 4 => !![0, 0, 0; 0, 0, 1 / Real.sqrt 2; 0, 1 / Real.sqrt 2, 0]

/-- Isotropic `SO(3)`-invariant Einstein--Hilbert cubic graviton tensor `T^{(1)}(A, B, C) = Tr(A B C)`. -/
public def cubicT1 (A B C : Matrix (Fin 3) (Fin 3) ℝ) : ℝ :=
  Matrix.trace (A * B * C)

/-- `2I`-invariant icosahedral cubic graviton form `Q_ico(A, B, C) = ∑_{i=1}^6 (v_i^T A v_i)(v_i^T B v_i)(v_i^T C v_i)`. -/
public noncomputable def cubicQico (A B C : Matrix (Fin 3) (Fin 3) ℝ) : ℝ :=
  ∑ i : Fin 6,
    (dotProduct (icoAxisR i) (A *ᵥ icoAxisR i)) *
    (dotProduct (icoAxisR i) (B *ᵥ icoAxisR i)) *
    (dotProduct (icoAxisR i) (C *ᵥ icoAxisR i))

/-- Exact anomalous `A_5`-invariant cubic graviton tensor orthogonal to `T^{(1)}` in `Sym^3(5)`:
`T^{(2)}(A, B, C) = Q_ico(A, B, C) - (16 / 35) T^{(1)}(A, B, C)`. -/
public noncomputable def cubicT2 (A B C : Matrix (Fin 3) (Fin 3) ℝ) : ℝ :=
  cubicQico A B C - (16 / 35 : ℝ) * cubicT1 A B C

def checkAxisPerm (y : Vec4G) : Bool :=
  let M := (quatToSO3_4G y)ᵀ
  let axes : List (Fin 6) := [0, 1, 2, 3, 4, 5]
  axes.all fun i =>
    let v0 := M 0 0 * icoAxisG i 0 + M 0 1 * icoAxisG i 1 + M 0 2 * icoAxisG i 2
    let v1 := M 1 0 * icoAxisG i 0 + M 1 1 * icoAxisG i 1 + M 1 2 * icoAxisG i 2
    let v2 := M 2 0 * icoAxisG i 0 + M 2 1 * icoAxisG i 1 + M 2 2 * icoAxisG i 2
    axes.any fun j =>
      let four := GoldenInt.ofInt 4
      let nfour := GoldenInt.ofInt (-4)
      (v0 == four * icoAxisG j 0 && v1 == four * icoAxisG j 1 && v2 == four * icoAxisG j 2) ||
      (v0 == nfour * icoAxisG j 0 && v1 == nfour * icoAxisG j 1 && v2 == nfour * icoAxisG j 2)

lemma v600List_permutes_icoAxes_bool :
    v600List.all checkAxisPerm = true := by
  have hA : v600TypeA.all checkAxisPerm = true := by decide
  have hB : v600TypeB.all checkAxisPerm = true := by decide
  have hC : typeCBase.all (fun u => (signOrbit8 u).all checkAxisPerm) = true := by decide
  have hC' : v600TypeC.all checkAxisPerm = true := by
    unfold v600TypeC
    rw [List.all_eq_true]
    intro y hy
    rcases List.mem_flatMap.mp hy with ⟨u, hu, hyu⟩
    exact List.all_eq_true.mp (List.all_eq_true.mp hC u hu) y hyu
  unfold v600List
  simp only [List.all_append, hA, hB, hC', Bool.and_self]

lemma quatToSO3R_orth (y : Vec4G) (hy : y ∈ v600List) :
    (quatToSO3R y)ᵀ * quatToSO3R y = 1 := by
  have h4 := v600List_norm_sq_four y hy
  have h4r : GoldenInt.toReal y.x0 * GoldenInt.toReal y.x0 +
      GoldenInt.toReal y.x1 * GoldenInt.toReal y.x1 +
      GoldenInt.toReal y.x2 * GoldenInt.toReal y.x2 +
      GoldenInt.toReal y.x3 * GoldenInt.toReal y.x3 = 4 := by
    have := congr_arg GoldenInt.toReal h4
    simpa only [map_add, map_mul, golden_toReal_ofInt, Int.cast_ofNat] using this
  ext i j
  fin_cases i <;> fin_cases j <;>
    (simp [quatToSO3R, quatToSO3_4G, Matrix.mul_apply, Fin.sum_univ_three, Function.swap];
     nlinarith [h4r])

lemma quatToSO3R_orth_right (y : Vec4G) (hy : y ∈ v600List) :
    quatToSO3R y * (quatToSO3R y)ᵀ = 1 := by
  have h4 := v600List_norm_sq_four y hy
  have h4r : GoldenInt.toReal y.x0 * GoldenInt.toReal y.x0 +
      GoldenInt.toReal y.x1 * GoldenInt.toReal y.x1 +
      GoldenInt.toReal y.x2 * GoldenInt.toReal y.x2 +
      GoldenInt.toReal y.x3 * GoldenInt.toReal y.x3 = 4 := by
    have := congr_arg GoldenInt.toReal h4
    simpa only [map_add, map_mul, golden_toReal_ofInt, Int.cast_ofNat] using this
  ext i j
  fin_cases i <;> fin_cases j <;>
    (simp [quatToSO3R, quatToSO3_4G, Matrix.mul_apply, Fin.sum_univ_three, Function.swap];
     nlinarith [h4r])

lemma icoAxisR_distinct_lines (i j : Fin 6) (hij : i ≠ j) :
    icoAxisR i ≠ icoAxisR j ∧ icoAxisR i ≠ -icoAxisR j := by
  have hden : Real.sqrt (1 + phi ^ 2) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by positivity))
  have hp_pos := phi_pos
  have hp_gt := phi_gt
  constructor
  · intro heq
    have h0 := congr_fun heq 0
    have h1 := congr_fun heq 1
    have h2 := congr_fun heq 2
    fin_cases i <;> fin_cases j <;> first
      | exact absurd rfl hij
      | (dsimp only at h0 h1 h2;
         simp only [icoAxisR, icoAxisG, Matrix.cons_val_zero, Matrix.cons_val_one,
          Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons,
          golden_toReal_phiG, golden_toReal_neg_phiG,
          map_zero, map_one, div_left_inj₀ hden] at h0 h1 h2;
         linarith)
  · intro heq
    have h0 := congr_fun heq 0
    have h1 := congr_fun heq 1
    have h2 := congr_fun heq 2
    fin_cases i <;> fin_cases j <;> first
      | exact absurd rfl hij
      | (dsimp only at h0 h1 h2;
         simp only [icoAxisR, icoAxisG, Pi.neg_apply, Matrix.cons_val_zero, Matrix.cons_val_one,
          Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons,
          golden_toReal_phiG, golden_toReal_neg_phiG,
          map_zero, map_one, ← neg_div, div_left_inj₀ hden] at h0 h1 h2;
         linarith)

/-- Exact `2I`-invariance of `Q_ico` across ALL 120 elements of `v600List`. -/
lemma cubicQico_2I_invariant (y : Vec4G) (hy : y ∈ v600List)
    (A B C : Matrix (Fin 3) (Fin 3) ℝ) :
    let R := quatToSO3R y
    cubicQico (R * A * Rᵀ) (R * B * Rᵀ) (R * C * Rᵀ) = cubicQico A B C := by
  intro R
  have hall := List.all_eq_true.mp v600List_permutes_icoAxes_bool y hy
  have hstep : ∀ i : Fin 6, ∃ j : Fin 6,
      Rᵀ *ᵥ icoAxisR i = icoAxisR j ∨ Rᵀ *ᵥ icoAxisR i = -icoAxisR j := by
    intro i
    have hi_mem : i ∈ ([0, 1, 2, 3, 4, 5] : List (Fin 6)) := by fin_cases i <;> simp
    have hi := List.all_eq_true.mp hall i hi_mem
    rcases List.any_eq_true.mp hi with ⟨j, _, hj⟩
    refine ⟨j, ?_⟩
    simp only [Bool.or_eq_true, Bool.and_eq_true, beq_iff_eq] at hj
    have hden : Real.sqrt (1 + phi ^ 2) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by positivity))
    have hmulVec : ∀ k : Fin 3,
        (Rᵀ *ᵥ icoAxisR i) k =
          GoldenInt.toReal
            ((quatToSO3_4G y)ᵀ k 0 * icoAxisG i 0 +
             (quatToSO3_4G y)ᵀ k 1 * icoAxisG i 1 +
             (quatToSO3_4G y)ᵀ k 2 * icoAxisG i 2) / (4 * Real.sqrt (1 + phi ^ 2)) := by
      intro k
      simp only [Matrix.mulVec, dotProduct, Fin.sum_univ_three, R, quatToSO3R, icoAxisR,
        Matrix.transpose_apply, Matrix.of_apply, map_add, map_mul]
      ring
    rcases hj with ⟨⟨h0, h1⟩, h2⟩ | ⟨⟨h0, h1⟩, h2⟩
    · left
      funext k
      rw [hmulVec k]
      match k with
      | 0 => rw [h0, map_mul, golden_toReal_ofInt]; unfold icoAxisR; push_cast; field_simp [hden]
      | 1 => rw [h1, map_mul, golden_toReal_ofInt]; unfold icoAxisR; push_cast; field_simp [hden]
      | 2 => rw [h2, map_mul, golden_toReal_ofInt]; unfold icoAxisR; push_cast; field_simp [hden]
    · right
      funext k
      rw [hmulVec k]
      match k with
      | 0 => rw [h0, map_mul, golden_toReal_ofInt]; unfold icoAxisR; simp only [Pi.neg_apply]; push_cast; field_simp [hden]
      | 1 => rw [h1, map_mul, golden_toReal_ofInt]; unfold icoAxisR; simp only [Pi.neg_apply]; push_cast; field_simp [hden]
      | 2 => rw [h2, map_mul, golden_toReal_ofInt]; unfold icoAxisR; simp only [Pi.neg_apply]; push_cast; field_simp [hden]
  choose σ hσ using hstep
  have hσ_inj : Function.Injective σ := by
    intro i1 i2 heq
    by_contra hne
    have hR_orth : R * Rᵀ = 1 := quatToSO3R_orth_right y hy
    have hinj_RT : Function.Injective (fun v : Fin 3 → ℝ => Rᵀ *ᵥ v) := by
      intro u v huv
      have := congr_arg (fun w => R *ᵥ w) huv
      simpa [Matrix.mulVec_mulVec, hR_orth] using this
    have h1 := hσ i1
    have h2 := hσ i2
    rw [heq] at h1
    rcases h1 with h1 | h1 <;> rcases h2 with h2 | h2
    · exact (icoAxisR_distinct_lines i1 i2 hne).1 (hinj_RT (h1.trans h2.symm))
    · have : Rᵀ *ᵥ icoAxisR i1 = Rᵀ *ᵥ (-icoAxisR i2) := by
        rw [Matrix.mulVec_neg, h1, h2, neg_neg]
      exact (icoAxisR_distinct_lines i1 i2 hne).2 (hinj_RT this)
    · have : Rᵀ *ᵥ icoAxisR i1 = Rᵀ *ᵥ (-icoAxisR i2) := by
        rw [Matrix.mulVec_neg, h1, h2]
      exact (icoAxisR_distinct_lines i1 i2 hne).2 (hinj_RT this)
    · exact (icoAxisR_distinct_lines i1 i2 hne).1 (hinj_RT (h1.trans h2.symm))
  have hσ_bij : Function.Bijective σ :=
    (Fintype.bijective_iff_injective_and_card σ).mpr ⟨hσ_inj, rfl⟩
  have hquad : ∀ (M : Matrix (Fin 3) (Fin 3) ℝ) (v : Fin 3 → ℝ),
      dotProduct v ((R * M * Rᵀ) *ᵥ v) = dotProduct (Rᵀ *ᵥ v) (M *ᵥ (Rᵀ *ᵥ v)) := by
    intro M v
    rw [← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose]
  unfold cubicQico
  calc ∑ i : Fin 6,
        dotProduct (icoAxisR i) ((R * A * Rᵀ) *ᵥ icoAxisR i) *
        dotProduct (icoAxisR i) ((R * B * Rᵀ) *ᵥ icoAxisR i) *
        dotProduct (icoAxisR i) ((R * C * Rᵀ) *ᵥ icoAxisR i)
      = ∑ i : Fin 6,
        dotProduct (icoAxisR (σ i)) (A *ᵥ icoAxisR (σ i)) *
        dotProduct (icoAxisR (σ i)) (B *ᵥ icoAxisR (σ i)) *
        dotProduct (icoAxisR (σ i)) (C *ᵥ icoAxisR (σ i)) := by
          refine Finset.sum_congr rfl (fun i _ => ?_)
          rw [hquad A, hquad B, hquad C]
          rcases hσ i with h | h
          · rw [h]
          · rw [h]
            simp only [Matrix.mulVec_neg, dotProduct_neg, neg_dotProduct, neg_neg]
    _ = ∑ j : Fin 6,
        dotProduct (icoAxisR j) (A *ᵥ icoAxisR j) *
        dotProduct (icoAxisR j) (B *ᵥ icoAxisR j) *
        dotProduct (icoAxisR j) (C *ᵥ icoAxisR j) :=
          Fintype.sum_bijective σ hσ_bij _ _ (fun _ => rfl)

/-- Exact `O(3)`-invariance of `T^{(1)}(A, B, C) = Tr(A B C)`. -/
lemma cubicT1_O3_invariant (R : Matrix (Fin 3) (Fin 3) ℝ) (hR : Rᵀ * R = 1)
    (A B C : Matrix (Fin 3) (Fin 3) ℝ) :
    cubicT1 (R * A * Rᵀ) (R * B * Rᵀ) (R * C * Rᵀ) = cubicT1 A B C := by
  unfold cubicT1
  have h1 : (R * A * Rᵀ) * (R * B * Rᵀ) * (R * C * Rᵀ) = R * (A * B * C) * Rᵀ := by
    calc (R * A * Rᵀ) * (R * B * Rᵀ) * (R * C * Rᵀ)
        = R * A * (Rᵀ * R) * B * (Rᵀ * R) * C * Rᵀ := by simp only [Matrix.mul_assoc]
      _ = R * (A * B * C) * Rᵀ := by rw [hR]; simp only [Matrix.mul_one, Matrix.mul_assoc]
  rw [h1, Matrix.trace_mul_cycle, ← Matrix.mul_assoc, hR, Matrix.one_mul]

/-- Exact algebraic inner products on `Sym^3(5)` (`(ℝ^5)^{⊗ 3}`):
`⟨T^{(1)}, T^{(1)}⟩ = 35/12`, `⟨T^{(1)}, Q_ico⟩ = 4/3`, `⟨Q_ico, Q_ico⟩ = 128/75`. -/
lemma cubic_tensor_inner_products :
    (∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
      cubicT1 (spin2Basis a) (spin2Basis b) (spin2Basis c) ^ 2) = 35 / 12 ∧
    (∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
      cubicT1 (spin2Basis a) (spin2Basis b) (spin2Basis c) *
      cubicQico (spin2Basis a) (spin2Basis b) (spin2Basis c)) = 4 / 3 ∧
    (∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
      cubicQico (spin2Basis a) (spin2Basis b) (spin2Basis c) ^ 2) = 128 / 75 := by
  have hs2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hs6 : Real.sqrt 6 ^ 2 = 6 := Real.sq_sqrt (by norm_num)
  have hnorm_sq : 1 + phi ^ 2 = phi + 2 := by linarith [phi_sq]
  have hden_sq : Real.sqrt (1 + phi ^ 2) ^ 2 = phi + 2 := by
    rw [Real.sq_sqrt (by positivity), hnorm_sq]
  have hs2ne : Real.sqrt 2 ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by norm_num))
  have hs6ne : Real.sqrt 6 ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by norm_num))
  have hcomp : ∀ u v : Fin 3 → ℝ,
      (∑ a : Fin 5, dotProduct u (spin2Basis a *ᵥ u) * dotProduct v (spin2Basis a *ᵥ v)) =
      (dotProduct u v) ^ 2 - (1 / 3 : ℝ) * (dotProduct u u) * (dotProduct v v) := by
    intro u v
    simp only [Fin.sum_univ_five, spin2Basis, Matrix.mulVec, dotProduct, Fin.sum_univ_three,
      Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
      Matrix.head_cons, Matrix.tail_cons]
    field_simp [hs2ne, hs6ne]
    ring_nf
    simp only [hs2, hs6]
    ring
  have hproj : ∀ u : Fin 3 → ℝ,
      (∑ a : Fin 5, dotProduct u (spin2Basis a *ᵥ u) • spin2Basis a) =
      Matrix.of fun r s => u r * u s - (1 / 3 : ℝ) * dotProduct u u * (if r = s then 1 else 0) := by
    intro u
    ext r s
    fin_cases r <;> fin_cases s <;>
      (dsimp only;
       simp only [Matrix.sum_apply, Matrix.smul_apply, smul_eq_mul, Matrix.of_apply,
        Fin.sum_univ_five, spin2Basis, Matrix.mulVec, dotProduct, Fin.sum_univ_three,
        Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.head_cons,
        Matrix.tail_cons];
       norm_num;
       field_simp [hs2ne, hs6ne];
       ring_nf;
       simp only [hs2, hs6])
    all_goals ring
  have hico_dotG : ∀ i j : Fin 6,
      (icoAxisG i 0 * icoAxisG j 0 + icoAxisG i 1 * icoAxisG j 1 + icoAxisG i 2 * icoAxisG j 2) ^ 2 =
        if i = j then ⟨5, 5⟩ else ⟨1, 1⟩ := by
    decide
  have hico_dot : ∀ i j : Fin 6,
      (dotProduct (icoAxisR i) (icoAxisR j)) ^ 2 = if i = j then 1 else 1 / 5 := by
    intro i j
    have hden_ne : Real.sqrt (1 + phi ^ 2) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by positivity))
    have hnum : (dotProduct (icoAxisR i) (icoAxisR j)) ^ 2 =
        GoldenInt.toReal
          ((icoAxisG i 0 * icoAxisG j 0 + icoAxisG i 1 * icoAxisG j 1 + icoAxisG i 2 * icoAxisG j 2) ^ 2) /
          (phi + 2) ^ 2 := by
      simp only [dotProduct, Fin.sum_univ_three, icoAxisR, map_pow, map_add, map_mul]
      rw [show (phi + 2) ^ 2 = (Real.sqrt (1 + phi ^ 2)) ^ 4 by
        rw [show (Real.sqrt (1 + phi ^ 2)) ^ 4 = (Real.sqrt (1 + phi ^ 2) ^ 2) ^ 2 by ring, hden_sq]]
      field_simp [hden_ne]
    rw [hnum, hico_dotG i j]
    have hphi2_id : (phi + 2) ^ 2 = 5 * (phi + 1) := by nlinarith [phi_sq]
    have hp2_ne : phi + 2 ≠ 0 := by linarith [phi_pos]
    split_ifs
    · rw [golden_toReal_mk]; field_simp [hp2_ne]; norm_num; linarith
    · rw [golden_toReal_mk]; field_simp [hp2_ne]; norm_num; linarith
  have hico_norm : ∀ i : Fin 6, dotProduct (icoAxisR i) (icoAxisR i) = 1 := by
    intro i
    have h1 := hico_dot i i
    simp only [↓reduceIte] at h1
    have hnn : 0 ≤ dotProduct (icoAxisR i) (icoAxisR i) := by
      simp only [dotProduct, Fin.sum_univ_three]
      exact add_nonneg (add_nonneg (mul_self_nonneg _) (mul_self_nonneg _)) (mul_self_nonneg _)
    nlinarith
  refine ⟨?_, ?_, ?_⟩
  · -- Exact rational reduction of ⟨T1, T1⟩ = 35/12 via integer unnormalized basis E^Z_a
    let spin2Int : Fin 5 → Matrix (Fin 3) (Fin 3) ℤ
      | 0 => !![1, 0, 0; 0, -1, 0; 0, 0, 0]
      | 1 => !![1, 0, 0; 0, 1, 0; 0, 0, -2]
      | 2 => !![0, 1, 0; 1, 0, 0; 0, 0, 0]
      | 3 => !![0, 0, 1; 0, 0, 0; 1, 0, 0]
      | 4 => !![0, 0, 0; 0, 0, 1; 0, 1, 0]
    let spin2Scale : Fin 5 → ℝ := fun a => if a = 1 then 1 / Real.sqrt 6 else 1 / Real.sqrt 2
    let spin2W : Fin 5 → ℤ := fun a => if a = 1 then 1 else 3
    have hbasis_eq : ∀ a : Fin 5,
        spin2Basis a = spin2Scale a • (spin2Int a).map (Int.cast : ℤ → ℝ) := by
      intro a
      fin_cases a <;> ext i j <;> fin_cases i <;> fin_cases j <;>
        simp [spin2Basis, spin2Scale, spin2Int]
      all_goals ring
    have hscale_sq : ∀ a : Fin 5, spin2Scale a ^ 2 = (spin2W a : ℝ) / 6 := by
      intro a
      simp only [spin2Scale, spin2W]
      split_ifs <;> simp [hs2, hs6]
      norm_num
    have hterm_sq : ∀ a b c : Fin 5,
        cubicT1 (spin2Basis a) (spin2Basis b) (spin2Basis c) ^ 2 =
          ((spin2W a * spin2W b * spin2W c *
            (Matrix.trace (spin2Int a * spin2Int b * spin2Int c)) ^ 2 : ℤ) : ℝ) / 216 := by
      intro a b c
      unfold cubicT1
      rw [hbasis_eq a, hbasis_eq b, hbasis_eq c]
      simp only [Matrix.smul_mul, Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul]
      have hmap : ((spin2Int a).map (Int.cast : ℤ → ℝ) * (spin2Int b).map (Int.cast : ℤ → ℝ) *
          (spin2Int c).map (Int.cast : ℤ → ℝ)).trace =
          ((Matrix.trace (spin2Int a * spin2Int b * spin2Int c) : ℤ) : ℝ) := by
        simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.map_apply,
          Int.cast_sum, Int.cast_mul]
      rw [hmap]
      have hpow : (spin2Scale c * (spin2Scale b * (spin2Scale a *
          ((Matrix.trace (spin2Int a * spin2Int b * spin2Int c) : ℤ) : ℝ)))) ^ 2 =
          spin2Scale a ^ 2 * spin2Scale b ^ 2 * spin2Scale c ^ 2 *
          ((Matrix.trace (spin2Int a * spin2Int b * spin2Int c) : ℤ) : ℝ) ^ 2 := by ring
      rw [hpow, hscale_sq a, hscale_sq b, hscale_sq c]
      push_cast
      ring
    have hz_sum :
        (∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
          spin2W a * spin2W b * spin2W c *
          (Matrix.trace (spin2Int a * spin2Int b * spin2Int c)) ^ 2) = 630 := by
      decide
    simp_rw [hterm_sq, ← Finset.sum_div, ← Int.cast_sum]
    rw [hz_sum]
    norm_num
  · have hsym : ∀ x : Fin 5, (spin2Basis x)ᵀ = spin2Basis x := by
      intro x; fin_cases x <;> ext i j <;> fin_cases i <;> fin_cases j <;> simp [spin2Basis]
    have hterm : ∀ i : Fin 6,
        (∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
          cubicT1 (spin2Basis a) (spin2Basis b) (spin2Basis c) *
          (dotProduct (icoAxisR i) (spin2Basis a *ᵥ icoAxisR i) *
           dotProduct (icoAxisR i) (spin2Basis b *ᵥ icoAxisR i) *
           dotProduct (icoAxisR i) (spin2Basis c *ᵥ icoAxisR i))) = 2 / 9 := by
      intro i
      let P : Matrix (Fin 3) (Fin 3) ℝ :=
        ∑ a : Fin 5, dotProduct (icoAxisR i) (spin2Basis a *ᵥ icoAxisR i) • spin2Basis a
      have hsum_eq :
          (∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
            cubicT1 (spin2Basis a) (spin2Basis b) (spin2Basis c) *
            (dotProduct (icoAxisR i) (spin2Basis a *ᵥ icoAxisR i) *
             dotProduct (icoAxisR i) (spin2Basis b *ᵥ icoAxisR i) *
             dotProduct (icoAxisR i) (spin2Basis c *ᵥ icoAxisR i))) =
          Matrix.trace (P * P * P) := by
        simp only [P, Finset.sum_mul, Finset.mul_sum, Matrix.trace_sum, Matrix.smul_mul,
          Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul, cubicT1]
        refine Finset.sum_congr rfl (fun a _ => Finset.sum_congr rfl (fun b _ =>
          Finset.sum_congr rfl (fun c _ => ?_)))
        have hrev : (spin2Basis c * spin2Basis b * spin2Basis a).trace =
            (spin2Basis a * spin2Basis b * spin2Basis c).trace := by
          rw [← Matrix.trace_transpose, Matrix.transpose_mul, Matrix.transpose_mul,
              hsym a, hsym b, hsym c, Matrix.mul_assoc]
        rw [hrev]
        ring
      rw [hsum_eq]
      dsimp only [P]
      rw [hproj (icoAxisR i), hico_norm i]
      have htr3 : ∀ u : Fin 3 → ℝ, dotProduct u u = 1 →
          Matrix.trace
            ((Matrix.of fun r s => u r * u s - (1 / 3 : ℝ) * 1 * (if r = s then 1 else 0)) *
             (Matrix.of fun r s => u r * u s - (1 / 3 : ℝ) * 1 * (if r = s then 1 else 0)) *
             (Matrix.of fun r s => u r * u s - (1 / 3 : ℝ) * 1 * (if r = s then 1 else 0))) = 2 / 9 := by
        intro u hu
        simp only [dotProduct, Fin.sum_univ_three] at hu
        simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.of_apply, Fin.sum_univ_three]
        norm_num
        have hid :
            (((u 0 * u 0 - 1 / 3) * (u 0 * u 0 - 1 / 3) + u 0 * u 1 * (u 1 * u 0) + u 0 * u 2 * (u 2 * u 0)) *
              (u 0 * u 0 - 1 / 3) +
            ((u 0 * u 0 - 1 / 3) * (u 0 * u 1) + u 0 * u 1 * (u 1 * u 1 - 1 / 3) + u 0 * u 2 * (u 2 * u 1)) *
              (u 1 * u 0) +
            ((u 0 * u 0 - 1 / 3) * (u 0 * u 2) + u 0 * u 1 * (u 1 * u 2) + u 0 * u 2 * (u 2 * u 2 - 1 / 3)) *
              (u 2 * u 0)) +
            (((u 1 * u 0 * (u 0 * u 0 - 1 / 3) + (u 1 * u 1 - 1 / 3) * (u 1 * u 0) + u 1 * u 2 * (u 2 * u 0)) * (u 0 * u 1) +
              (u 1 * u 0 * (u 0 * u 1) + (u 1 * u 1 - 1 / 3) * (u 1 * u 1 - 1 / 3) + u 1 * u 2 * (u 2 * u 1)) *
                (u 1 * u 1 - 1 / 3) +
              (u 1 * u 0 * (u 0 * u 2) + (u 1 * u 1 - 1 / 3) * (u 1 * u 2) + u 1 * u 2 * (u 2 * u 2 - 1 / 3)) *
                (u 2 * u 1))) +
            (((u 2 * u 0 * (u 0 * u 0 - 1 / 3) + u 2 * u 1 * (u 1 * u 0) + (u 2 * u 2 - 1 / 3) * (u 2 * u 0)) * (u 0 * u 2) +
              (u 2 * u 0 * (u 0 * u 1) + u 2 * u 1 * (u 1 * u 1 - 1 / 3) + (u 2 * u 2 - 1 / 3) * (u 2 * u 1)) *
                (u 1 * u 2) +
              (u 2 * u 0 * (u 0 * u 2) + u 2 * u 1 * (u 1 * u 2) + (u 2 * u 2 - 1 / 3) * (u 2 * u 2 - 1 / 3)) *
                (u 2 * u 2 - 1 / 3))) =
            (u 0 * u 0 + u 1 * u 1 + u 2 * u 2) ^ 3 -
              (u 0 * u 0 + u 1 * u 1 + u 2 * u 2) ^ 2 +
              (1 / 3 : ℝ) * (u 0 * u 0 + u 1 * u 1 + u 2 * u 2) - 1 / 9 := by ring
        rw [hid, hu]
        norm_num
      exact htr3 (icoAxisR i) (hico_norm i)
    calc (∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
            cubicT1 (spin2Basis a) (spin2Basis b) (spin2Basis c) *
            cubicQico (spin2Basis a) (spin2Basis b) (spin2Basis c))
        = ∑ a : Fin 5, ∑ b : Fin 5, ∑ i : Fin 6, ∑ c : Fin 5,
            cubicT1 (spin2Basis a) (spin2Basis b) (spin2Basis c) *
            (dotProduct (icoAxisR i) (spin2Basis a *ᵥ icoAxisR i) *
             dotProduct (icoAxisR i) (spin2Basis b *ᵥ icoAxisR i) *
             dotProduct (icoAxisR i) (spin2Basis c *ᵥ icoAxisR i)) := by
              simp only [cubicQico, Finset.mul_sum]
              exact Finset.sum_congr rfl (fun _ _ => Finset.sum_congr rfl (fun _ _ => Finset.sum_comm))
      _ = ∑ a : Fin 5, ∑ i : Fin 6, ∑ b : Fin 5, ∑ c : Fin 5,
            cubicT1 (spin2Basis a) (spin2Basis b) (spin2Basis c) *
            (dotProduct (icoAxisR i) (spin2Basis a *ᵥ icoAxisR i) *
             dotProduct (icoAxisR i) (spin2Basis b *ᵥ icoAxisR i) *
             dotProduct (icoAxisR i) (spin2Basis c *ᵥ icoAxisR i)) :=
              Finset.sum_congr rfl (fun _ _ => Finset.sum_comm)
      _ = ∑ i : Fin 6, ∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
            cubicT1 (spin2Basis a) (spin2Basis b) (spin2Basis c) *
            (dotProduct (icoAxisR i) (spin2Basis a *ᵥ icoAxisR i) *
             dotProduct (icoAxisR i) (spin2Basis b *ᵥ icoAxisR i) *
             dotProduct (icoAxisR i) (spin2Basis c *ᵥ icoAxisR i)) := Finset.sum_comm
      _ = ∑ _i : Fin 6, (2 / 9 : ℝ) := Finset.sum_congr rfl (fun i _ => hterm i)
      _ = 4 / 3 := by norm_num
  · have hswap :
        (∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
          cubicQico (spin2Basis a) (spin2Basis b) (spin2Basis c) ^ 2) =
        ∑ i : Fin 6, ∑ j : Fin 6,
          (∑ a : Fin 5,
            dotProduct (icoAxisR i) (spin2Basis a *ᵥ icoAxisR i) *
            dotProduct (icoAxisR j) (spin2Basis a *ᵥ icoAxisR j)) ^ 3 := by
      have hexp : ∀ a b c : Fin 5,
          cubicQico (spin2Basis a) (spin2Basis b) (spin2Basis c) ^ 2 =
          ∑ i : Fin 6, ∑ j : Fin 6,
            (dotProduct (icoAxisR i) (spin2Basis a *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis a *ᵥ icoAxisR j)) *
            (dotProduct (icoAxisR i) (spin2Basis b *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis b *ᵥ icoAxisR j)) *
            (dotProduct (icoAxisR i) (spin2Basis c *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis c *ᵥ icoAxisR j)) := by
        intro a b c
        unfold cubicQico
        rw [pow_two, Finset.sum_mul]
        refine Finset.sum_congr rfl (fun i _ => ?_)
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl (fun j _ => by ring)
      simp_rw [hexp]
      have step1 : ∀ i : Fin 6,
          (∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5, ∑ j : Fin 6,
            (dotProduct (icoAxisR i) (spin2Basis a *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis a *ᵥ icoAxisR j)) *
            (dotProduct (icoAxisR i) (spin2Basis b *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis b *ᵥ icoAxisR j)) *
            (dotProduct (icoAxisR i) (spin2Basis c *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis c *ᵥ icoAxisR j))) =
          ∑ j : Fin 6,
            (∑ a : Fin 5,
              dotProduct (icoAxisR i) (spin2Basis a *ᵥ icoAxisR i) *
              dotProduct (icoAxisR j) (spin2Basis a *ᵥ icoAxisR j)) ^ 3 := by
        intro i
        trans (∑ j : Fin 6, ∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
            (dotProduct (icoAxisR i) (spin2Basis a *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis a *ᵥ icoAxisR j)) *
            (dotProduct (icoAxisR i) (spin2Basis b *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis b *ᵥ icoAxisR j)) *
            (dotProduct (icoAxisR i) (spin2Basis c *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis c *ᵥ icoAxisR j)))
        · calc ∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5, ∑ j : Fin 6,
                (dotProduct (icoAxisR i) (spin2Basis a *ᵥ icoAxisR i) *
                 dotProduct (icoAxisR j) (spin2Basis a *ᵥ icoAxisR j)) *
                (dotProduct (icoAxisR i) (spin2Basis b *ᵥ icoAxisR i) *
                 dotProduct (icoAxisR j) (spin2Basis b *ᵥ icoAxisR j)) *
                (dotProduct (icoAxisR i) (spin2Basis c *ᵥ icoAxisR i) *
                 dotProduct (icoAxisR j) (spin2Basis c *ᵥ icoAxisR j))
              = ∑ a : Fin 5, ∑ b : Fin 5, ∑ j : Fin 6, ∑ c : Fin 5,
                (dotProduct (icoAxisR i) (spin2Basis a *ᵥ icoAxisR i) *
                 dotProduct (icoAxisR j) (spin2Basis a *ᵥ icoAxisR j)) *
                (dotProduct (icoAxisR i) (spin2Basis b *ᵥ icoAxisR i) *
                 dotProduct (icoAxisR j) (spin2Basis b *ᵥ icoAxisR j)) *
                (dotProduct (icoAxisR i) (spin2Basis c *ᵥ icoAxisR i) *
                 dotProduct (icoAxisR j) (spin2Basis c *ᵥ icoAxisR j)) :=
                  Finset.sum_congr rfl (fun _ _ => Finset.sum_congr rfl (fun _ _ => Finset.sum_comm))
            _ = ∑ a : Fin 5, ∑ j : Fin 6, ∑ b : Fin 5, ∑ c : Fin 5,
                (dotProduct (icoAxisR i) (spin2Basis a *ᵥ icoAxisR i) *
                 dotProduct (icoAxisR j) (spin2Basis a *ᵥ icoAxisR j)) *
                (dotProduct (icoAxisR i) (spin2Basis b *ᵥ icoAxisR i) *
                 dotProduct (icoAxisR j) (spin2Basis b *ᵥ icoAxisR j)) *
                (dotProduct (icoAxisR i) (spin2Basis c *ᵥ icoAxisR i) *
                 dotProduct (icoAxisR j) (spin2Basis c *ᵥ icoAxisR j)) :=
                  Finset.sum_congr rfl (fun _ _ => Finset.sum_comm)
            _ = ∑ j : Fin 6, ∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
                (dotProduct (icoAxisR i) (spin2Basis a *ᵥ icoAxisR i) *
                 dotProduct (icoAxisR j) (spin2Basis a *ᵥ icoAxisR j)) *
                (dotProduct (icoAxisR i) (spin2Basis b *ᵥ icoAxisR i) *
                 dotProduct (icoAxisR j) (spin2Basis b *ᵥ icoAxisR j)) *
                (dotProduct (icoAxisR i) (spin2Basis c *ᵥ icoAxisR i) *
                 dotProduct (icoAxisR j) (spin2Basis c *ᵥ icoAxisR j)) := Finset.sum_comm
        · refine Finset.sum_congr rfl (fun j _ => ?_)
          rw [pow_three]
          simp only [Finset.sum_mul, Finset.mul_sum]
          refine Finset.sum_congr rfl (fun a _ => Finset.sum_congr rfl (fun b _ =>
            Finset.sum_congr rfl (fun c _ => by ring)))
      calc ∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5, ∑ i : Fin 6, ∑ j : Fin 6,
            (dotProduct (icoAxisR i) (spin2Basis a *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis a *ᵥ icoAxisR j)) *
            (dotProduct (icoAxisR i) (spin2Basis b *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis b *ᵥ icoAxisR j)) *
            (dotProduct (icoAxisR i) (spin2Basis c *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis c *ᵥ icoAxisR j))
          = ∑ a : Fin 5, ∑ b : Fin 5, ∑ i : Fin 6, ∑ c : Fin 5, ∑ j : Fin 6,
            (dotProduct (icoAxisR i) (spin2Basis a *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis a *ᵥ icoAxisR j)) *
            (dotProduct (icoAxisR i) (spin2Basis b *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis b *ᵥ icoAxisR j)) *
            (dotProduct (icoAxisR i) (spin2Basis c *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis c *ᵥ icoAxisR j)) :=
              Finset.sum_congr rfl (fun _ _ => Finset.sum_congr rfl (fun _ _ => Finset.sum_comm))
        _ = ∑ a : Fin 5, ∑ i : Fin 6, ∑ b : Fin 5, ∑ c : Fin 5, ∑ j : Fin 6,
            (dotProduct (icoAxisR i) (spin2Basis a *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis a *ᵥ icoAxisR j)) *
            (dotProduct (icoAxisR i) (spin2Basis b *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis b *ᵥ icoAxisR j)) *
            (dotProduct (icoAxisR i) (spin2Basis c *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis c *ᵥ icoAxisR j)) :=
              Finset.sum_congr rfl (fun _ _ => Finset.sum_comm)
        _ = ∑ i : Fin 6, ∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5, ∑ j : Fin 6,
            (dotProduct (icoAxisR i) (spin2Basis a *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis a *ᵥ icoAxisR j)) *
            (dotProduct (icoAxisR i) (spin2Basis b *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis b *ᵥ icoAxisR j)) *
            (dotProduct (icoAxisR i) (spin2Basis c *ᵥ icoAxisR i) *
             dotProduct (icoAxisR j) (spin2Basis c *ᵥ icoAxisR j)) := Finset.sum_comm
        _ = _ := Finset.sum_congr rfl (fun i _ => step1 i)
    rw [hswap]
    have hval : ∀ i j : Fin 6,
        (∑ a : Fin 5,
          dotProduct (icoAxisR i) (spin2Basis a *ᵥ icoAxisR i) *
          dotProduct (icoAxisR j) (spin2Basis a *ᵥ icoAxisR j)) ^ 3 =
        if i = j then (8 / 27 : ℝ) else (-8 / 3375 : ℝ) := by
      intro i j
      rw [hcomp, hico_dot i j, hico_norm i, hico_norm j]
      split_ifs <;> norm_num
    simp_rw [hval]
    norm_num [Fin.sum_univ_six]

/-- Theorem 3.2 (Paper VIII): Exact `Sym^3(5)` decomposition (`dim = 35`), exact `2I` projector
trace `Tr(Π_{2I}) = 2`, explicit orthogonal basis `{T^{(1)}, T^{(2)}}` on `Sym^2_0(ℝ^3)` where
`T^{(1)}` is `O(3)`-invariant and `T^{(2)}` is strictly `2I`-invariant, orthogonal to `T^{(1)}`,
and explicitly breaks `SO(3)`, plus quantitative dimension-10 `(E / Λ)^4` UV suppression bounds. -/
public theorem thm_3_2_cubic_graviton_tensor_and_pheno :
    (Nat.choose (5 + 3 - 1) 3 = 35 ∧ 1 + 5 + 7 + 9 + 13 = 35 ∧
     (∀ c : ℝ, (1 / 6 : ℝ) *
        (chebUR 4 c ^ 3 + 3 * chebUR 4 c * chebUR 4 (2 * c ^ 2 - 1) +
         2 * chebUR 4 (4 * c ^ 3 - 3 * c)) =
        chebUR 0 c + chebUR 4 c + chebUR 6 c + chebUR 8 c + chebUR 12 c) ∧
     vertexSum2I [0] = GoldenInt.ofInt 120 ∧
     vertexSum2I [4] = GoldenInt.ofInt 0 ∧
     vertexSum2I [6] = GoldenInt.ofInt 0 ∧
     vertexSum2I [8] = GoldenInt.ofInt 0 ∧
     vertexSum2I [12] = GoldenInt.ofInt 120) ∧
    ((∀ R : Matrix (Fin 3) (Fin 3) ℝ, Rᵀ * R = 1 → ∀ A B C,
        cubicT1 (R * A * Rᵀ) (R * B * Rᵀ) (R * C * Rᵀ) = cubicT1 A B C) ∧
     (∀ y ∈ v600List, ∀ A B C,
        let R := quatToSO3R y
        cubicT2 (R * A * Rᵀ) (R * B * Rᵀ) (R * C * Rᵀ) = cubicT2 A B C)) ∧
    ((∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
        cubicT1 (spin2Basis a) (spin2Basis b) (spin2Basis c) *
        cubicT2 (spin2Basis a) (spin2Basis b) (spin2Basis c)) = 0 ∧
     (∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
        cubicT2 (spin2Basis a) (spin2Basis b) (spin2Basis c) ^ 2) = 192 / 175 ∧
     (∃ (R : Matrix (Fin 3) (Fin 3) ℝ) (A : Matrix (Fin 3) (Fin 3) ℝ),
        Rᵀ * R = 1 ∧ Aᵀ = A ∧ Matrix.trace A = 0 ∧
        cubicT2 (R * A * Rᵀ) (R * A * Rᵀ) (R * A * Rᵀ) ≠ cubicT2 A A A)) ∧
    (let Λ : ℝ := 5.0244e13;
     (4.5e-161 : ℝ) < (4.1357e-27 / Λ) ^ 4 ∧ (4.1357e-27 / Λ) ^ 4 < (4.7e-161 : ℝ) ∧
     (4.5e-141 : ℝ) < (4.1357e-22 / Λ) ^ 4 ∧ (4.1357e-22 / Λ) ^ 4 < (4.7e-141 : ℝ) ∧
     (1.56e-35 : ℝ) < (1.0e5 / Λ) ^ 4 ∧ (1.0e5 / Λ) ^ 4 < (1.58e-35 : ℝ) ∧
     (1.56e-7 : ℝ) < (1.0e12 / Λ) ^ 4 ∧ (1.0e12 / Λ) ^ 4 < (1.58e-7 : ℝ) ∧
     (1.56e-3 : ℝ) < (1.0e13 / Λ) ^ 4 ∧ (1.0e13 / Λ) ^ 4 < (1.58e-3 : ℝ)) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · refine ⟨by decide, by norm_num, sym3_spin2_char_decomp, ?_, ?_, ?_, ?_, ?_⟩ <;>
      (rw [vertexSum2I_fast_class]; decide)
  · refine ⟨cubicT1_O3_invariant, ?_⟩
    intro y hy A B C
    dsimp only
    unfold cubicT2
    rw [cubicQico_2I_invariant y hy, cubicT1_O3_invariant (quatToSO3R y) (quatToSO3R_orth y hy)]
  · have ⟨h11, h1q, hqq⟩ := cubic_tensor_inner_products
    refine ⟨?_, ?_, ?_⟩
    · calc ∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
            cubicT1 (spin2Basis a) (spin2Basis b) (spin2Basis c) *
            cubicT2 (spin2Basis a) (spin2Basis b) (spin2Basis c)
          = (∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
              cubicT1 (spin2Basis a) (spin2Basis b) (spin2Basis c) *
              cubicQico (spin2Basis a) (spin2Basis b) (spin2Basis c)) -
            (16 / 35 : ℝ) *
            (∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
              cubicT1 (spin2Basis a) (spin2Basis b) (spin2Basis c) ^ 2) := by
                simp only [cubicT2, mul_sub, Finset.sum_sub_distrib]
                congr 1
                simp only [Finset.mul_sum]
                refine Finset.sum_congr rfl (fun a _ => Finset.sum_congr rfl (fun b _ =>
                  Finset.sum_congr rfl (fun c _ => by ring)))
        _ = 0 := by rw [h1q, h11]; norm_num
    · calc ∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
            cubicT2 (spin2Basis a) (spin2Basis b) (spin2Basis c) ^ 2
          = (∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
              cubicQico (spin2Basis a) (spin2Basis b) (spin2Basis c) ^ 2) -
            (32 / 35 : ℝ) *
            (∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
              cubicT1 (spin2Basis a) (spin2Basis b) (spin2Basis c) *
              cubicQico (spin2Basis a) (spin2Basis b) (spin2Basis c)) +
            (16 / 35 : ℝ) ^ 2 *
            (∑ a : Fin 5, ∑ b : Fin 5, ∑ c : Fin 5,
              cubicT1 (spin2Basis a) (spin2Basis b) (spin2Basis c) ^ 2) := by
                simp only [cubicT2, sub_sq, Finset.sum_add_distrib, Finset.sum_sub_distrib]
                congr 1
                · congr 1
                  simp only [Finset.mul_sum]
                  refine Finset.sum_congr rfl (fun a _ => Finset.sum_congr rfl (fun b _ =>
                    Finset.sum_congr rfl (fun c _ => by ring)))
                · simp only [Finset.mul_sum]
                  refine Finset.sum_congr rfl (fun a _ => Finset.sum_congr rfl (fun b _ =>
                    Finset.sum_congr rfl (fun c _ => by ring)))
        _ = 192 / 175 := by rw [hqq, h1q, h11]; norm_num
    · let s := 1 / Real.sqrt 2
      let R : Matrix (Fin 3) (Fin 3) ℝ := !![s, -s, 0; s, s, 0; 0, 0, 1]
      let A : Matrix (Fin 3) (Fin 3) ℝ := !![1, 0, 0; 0, -1, 0; 0, 0, 0]
      have hs2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
      have hs2ne : Real.sqrt 2 ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by norm_num))
      have hR_orth : Rᵀ * R = 1 := by
        ext i j; fin_cases i <;> fin_cases j <;>
          (dsimp only;
           simp only [R, s, Matrix.mul_apply, Matrix.transpose_apply, Matrix.one_apply,
            Fin.sum_univ_three, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one,
            Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons];
           norm_num)
        all_goals (field_simp [hs2ne]; nlinarith [hs2])
      have hA_sym : Aᵀ = A := by
        ext i j; fin_cases i <;> fin_cases j <;> simp [A]
      have hA_tr : Matrix.trace A = 0 := by
        simp [A, Matrix.trace, Matrix.diag, Fin.sum_univ_three]
      have hRAR : R * A * Rᵀ = !![0, 1, 0; 1, 0, 0; 0, 0, 0] := by
        ext i j; fin_cases i <;> fin_cases j <;>
          (dsimp only;
           simp only [R, A, s, Matrix.mul_apply, Matrix.transpose_apply, Fin.sum_univ_three,
            Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
            Matrix.head_cons, Matrix.tail_cons];
           norm_num)
        all_goals (field_simp [hs2ne]; nlinarith [hs2])
      have hT1_A : cubicT1 A A A = 0 := by
        simp [cubicT1, A, Matrix.trace, Matrix.diag, Matrix.mul_apply, Fin.sum_univ_three]
      have hT1_rot : cubicT1 (R * A * Rᵀ) (R * A * Rᵀ) (R * A * Rᵀ) = 0 := by
        rw [cubicT1_O3_invariant R hR_orth, hT1_A]
      set d := Real.sqrt (1 + phi ^ 2) with hd_def
      have hd_pos : 0 < d := Real.sqrt_pos.mpr (by positivity)
      have hd_ne : d ≠ 0 := ne_of_gt hd_pos
      have hquad_rot : ∀ i : Fin 6,
          dotProduct (icoAxisR i) ((!![0, 1, 0; 1, 0, 0; 0, 0, 0] : Matrix (Fin 3) (Fin 3) ℝ) *ᵥ icoAxisR i) =
            if i = 2 then 2 * phi / d ^ 2
            else if i = 3 then -2 * phi / d ^ 2
            else 0 := by
        intro i
        fin_cases i <;>
          (dsimp only;
           simp only [icoAxisR, icoAxisG, dotProduct, Matrix.mulVec, Fin.sum_univ_three,
            Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.head_cons,
            Matrix.tail_cons, golden_toReal_phiG, golden_toReal_neg_phiG, map_zero, map_one, ← hd_def];
           norm_num)
        all_goals ring
      have hQ_rot : cubicQico (R * A * Rᵀ) (R * A * Rᵀ) (R * A * Rᵀ) = 0 := by
        rw [hRAR]
        unfold cubicQico
        simp_rw [hquad_rot]
        simp only [Fin.sum_univ_six]
        norm_num
        ring
      have hquad_A : ∀ i : Fin 6,
          dotProduct (icoAxisR i) (A *ᵥ icoAxisR i) =
            if i = 0 ∨ i = 1 then -(phi ^ 2) / d ^ 2
            else if i = 2 ∨ i = 3 then (phi ^ 2 - 1) / d ^ 2
            else 1 / d ^ 2 := by
        intro i
        fin_cases i <;>
          (dsimp only;
           simp only [icoAxisR, icoAxisG, A, dotProduct, Matrix.mulVec, Fin.sum_univ_three,
            Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.head_cons,
            Matrix.tail_cons, golden_toReal_phiG, golden_toReal_neg_phiG, map_zero, map_one, ← hd_def];
           norm_num)
        all_goals ring
      have hQ_A : cubicQico A A A ≠ 0 := by
        have hval : cubicQico A A A = -6 * (2 * phi + 1) / d ^ 6 := by
          unfold cubicQico
          simp_rw [hquad_A]
          simp only [Fin.sum_univ_six]
          norm_num
          field_simp [hd_ne]
          have hsq := phi_sq
          nlinarith [sq_nonneg phi]
        rw [hval]
        have hnum : -6 * (2 * phi + 1) < 0 := by linarith [phi_pos]
        have hden6 : 0 < d ^ 6 := by positivity
        exact ne_of_lt (div_neg_of_neg_of_pos hnum hden6)
      refine ⟨R, A, hR_orth, hA_sym, hA_tr, ?_⟩
      unfold cubicT2
      rw [hQ_rot, hT1_rot, hT1_A]
      simp only [mul_zero, sub_zero]
      exact hQ_A.symm
  · dsimp only
    norm_num

end DiscretePhysics.Paper8
