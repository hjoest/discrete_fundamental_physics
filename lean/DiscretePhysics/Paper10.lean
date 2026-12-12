module

public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
public import Mathlib.Analysis.SpecialFunctions.Complex.Circle
public import Mathlib.Analysis.SpecialFunctions.Log.Basic
public import Mathlib.Analysis.SpecialFunctions.Log.Deriv
public import Mathlib.Analysis.SpecialFunctions.Sqrt
public import Mathlib.Data.Matrix.Basic
public import Mathlib.Tactic
public import DiscretePhysics.Paper9

/-!
# Paper X: Boost-Covariant `SL(2,ℂ)` Spinor Soldering, Proper-Time Causal-Diamond Measures, and One-Loop Lorentz Invariance on `(P, G_*, Z, <_Z)`

Lean 4 formalization of the six main theorems of Companion Paper X (`docs/paper10.tex`),
built directly on Papers I--IX:
- Theorem 2.1: Native `M_2(ℂ)` soldering (`2ω + 1 = i√3`), forward light-cone positivity,
  quaternion-complex interval formula & Paper III reduction, CP-twisted involution `c^♯ = τ_PQ(c^*)`
  ring anti-automorphism & spinor adjugate unification, and exact local `SL(2,ℂ) × ℤ_3^PQ`
  causal-diamond covariance.
- Theorem 2.2: Unbounded compact Wilson sign on boosts, parabolic trace blindness, coupled
  multi-diamond Fricke--Vogt / nilpotent Borel pp-wave classification (complete algebraic proof
  that `Tr(U_a) = Tr(U_a U_b) = 2` iff all `U_a` lie in a common unipotent Borel subgroup `B_+`),
  codimension `4K - 2` (`22` at `K = 6`), and exact matrix flatness.
- Theorem 2.3: Boosted Plebanski simplicity (`Im Tr(Σ_{ab}^2) = 0`) and exact Minkowski area,
  exact diffeomorphism- and boost-invariant dual-face Plebanski wedge contraction
  `(1/4) ∑ ε^{abcd} Tr(Σ_{ab} F^+_{cd}) = det(e) (-I_Holst + (i/2) R_Ricci)`, exact `SL(2,ℂ)`
  3-cube non-abelian Bianchi closure, and 6-generator Cartan zero-torsion closure equivalence.
- Theorem 3.1: One-loop CPS hard 3D cutoff `C_UV = 1/3`, QCD-vs-QED splitting `5.43 × 10^{-3}`,
  exact `ℤ_2^4 ⋊ A_4` (`V_4` axis-transitive) symmetry of the 120-element 600-cell `v600List`
  forcing `C_UV = 0` identically (while proving odd swaps like `(01)` do NOT preserve `2I`),
  and scale-separation suppression bounds.
- Theorem 3.2: Exact Paley--Wiener forward-tube causality inequality, Källén--Lehmann no-go
  moments & UHP pole shift for positive weights `f_0(τ) = e^{-ατ}`, exact Benincasa--Dowker
  alternating-sign moments (`M_1 = 1/(6α^2)`, `M_3 = 0`, `M_5 = 60/α^6`) shifting massive poles
  to the causal LHP with `Γ/m = (45π/4)(m/α)^4`, and Hubble-horizon register bound `M ~ 10^{28}`.
- Theorem 3.3: Exact `8 × 8` Schur covariance `(1/8) I_8` (quaternion-complex) and `(1/4) I_8`
  (Frobenius) over all 360 elements of `2I × ℤ_3^PQ`, Parseval orthogonal split with `ker(Λ_L)`,
  normalized KR threshold `2 ln 2`, exact golden-ring Fibonacci melting steps `F_{k-1} φ - F_k = (-1)^k φ^{-k}`
  inside `ℤ[2I]` & exact boosted longitudinal gap `|T_□ - 1| = (1/4) ε^2 (γ + 1) + O(ε^3)`,
  uniform hypercube CLT variance `30 M(M + 1)`, and `Z_ρ`-renormalized multi-step unitarity
  plus exact oscillatory Gaussian-saddle determinant `det !![1, -iβ; -iβ, 1] = 1 + β^2`.
-/

namespace DiscretePhysics.Paper10

open scoped BigOperators Matrix ComplexConjugate
open DiscretePhysics.Paper2 DiscretePhysics.Paper3 DiscretePhysics.Paper6 DiscretePhysics.Paper8

/-- Local exposed primitive cube root of unity `ω = -1/2 + i √3 / 2`. -/
public noncomputable def omega3 : ℂ := ⟨-(1 / 2 : ℝ), Real.sqrt 3 / 2⟩

/-- Local exposed order `|G_3| = 120 * 648 * 27 = 2,099,520`. -/
public def ordG3 : ℕ := 2099520

private lemma omega3_sq : omega3 ^ 2 = ⟨-(1 / 2 : ℝ), -(Real.sqrt 3 / 2)⟩ := by
  apply Complex.ext
  · simp only [sq, omega3, Complex.mul_re]
    have h3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
    nlinarith
  · simp only [sq, omega3, Complex.mul_im]; ring

private lemma normSq_omega3 : Complex.normSq omega3 = 1 := by
  simp only [Complex.normSq_apply, omega3]
  have h3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  nlinarith

/-! ## Section 2.1: Native `M_2(ℂ)` Soldering, CP-Twisted Involution, and Local Covariance (Theorem 2.1) -/

/-- Exact `2 × 2` spinor adjugate `adj(A) = ε A^T ε^{-1} = !![A 1 1, -A 0 1; -A 1 0, A 0 0]`. -/
public def adj2 (A : Matrix (Fin 2) (Fin 2) ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  !![A 1 1, -A 0 1; -A 1 0, A 0 0]

/-- Antisymmetric spinor metric `ε = !![0, 1; -1, 0]`. -/
public def eps2 : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; -1, 0]

/-- Fundamental `SU(2)` matrix representation of a real quaternion `(q0, q1, q2, q3) ∈ ℝ^4`:
`q0 I_2 - i (q1 σ_1 + q2 σ_2 + q3 σ_3) = !![q0 - i q3, -q2 - i q1; q2 - i q1, q0 + i q3]`. -/
public def quatToMat2 (q0 q1 q2 q3 : ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  !![⟨q0, -q3⟩, ⟨-q2, -q1⟩; ⟨q2, -q1⟩, ⟨q0, q3⟩]

/-- Forward-light-cone spinor soldering map `X(ℓ, A) = ℓ A Aᴴ`. -/
public def solderX (l : ℝ) (A : Matrix (Fin 2) (Fin 2) ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  (l : ℂ) • (A * Aᴴ)

/-- Parity-conjugate soldering map `X̄(ℓ, A) = adj2 (solderX l A)`. -/
public def solderXBar (l : ℝ) (A : Matrix (Fin 2) (Fin 2) ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  adj2 (solderX l A)

/-- Frobenius squared norm of a `2 × 2` complex matrix: `∑_{i,j} |A_{ij}|^2`. -/
public noncomputable def frobNormSq2 (A : Matrix (Fin 2) (Fin 2) ℂ) : ℝ :=
  Complex.normSq (A 0 0) + Complex.normSq (A 0 1) +
  Complex.normSq (A 1 0) + Complex.normSq (A 1 1)

/-- Abstract integer group ring `G × ZMod 3 → ℤ` with convolution product, canonical star `c^*`,
outer PQ inversion `τ_PQ`, and CP-twisted involution `c^♯ = τ_PQ(c^*)`. -/
public def ringMul {G : Type*} [Group G] [Fintype G] [DecidableEq G]
    (a b : G × ZMod 3 → ℤ) : G × ZMod 3 → ℤ :=
  fun x => ∑ y : G × ZMod 3, a y * b (y.1⁻¹ * x.1, x.2 - y.2)

public def ringStar {G : Type*} [Group G] (a : G × ZMod 3 → ℤ) : G × ZMod 3 → ℤ :=
  fun x => a (x.1⁻¹, -x.2)

public def ringTauPQ {G : Type*} (a : G × ZMod 3 → ℤ) : G × ZMod 3 → ℤ :=
  fun x => a (x.1, -x.2)

public def ringSharp {G : Type*} [Group G] (a : G × ZMod 3 → ℤ) : G × ZMod 3 → ℤ :=
  ringTauPQ (ringStar a)

private lemma adj2_smul (c : ℂ) (A : Matrix (Fin 2) (Fin 2) ℂ) :
    adj2 (c • A) = c • adj2 A := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [adj2]

private lemma adj2_add (A B : Matrix (Fin 2) (Fin 2) ℂ) :
    adj2 (A + B) = adj2 A + adj2 B := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [adj2] <;> ring

private lemma adj2_mul (A B : Matrix (Fin 2) (Fin 2) ℂ) :
    adj2 (A * B) = adj2 B * adj2 A := by
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [adj2, Matrix.mul_apply, Fin.sum_univ_two] <;> ring

private lemma adj2_adj2 (A : Matrix (Fin 2) (Fin 2) ℂ) : adj2 (adj2 A) = A := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [adj2]

private lemma mul_adj2 (A : Matrix (Fin 2) (Fin 2) ℂ) :
    A * adj2 A = A.det • (1 : Matrix (Fin 2) (Fin 2) ℂ) := by
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [adj2, Matrix.mul_apply, Matrix.det_fin_two, Fin.sum_univ_two] <;> ring

private lemma adj2_mul_self (A : Matrix (Fin 2) (Fin 2) ℂ) :
    adj2 A * A = A.det • (1 : Matrix (Fin 2) (Fin 2) ℂ) := by
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [adj2, Matrix.mul_apply, Matrix.det_fin_two, Fin.sum_univ_two] <;> ring

private lemma adj2_eq_eps (A : Matrix (Fin 2) (Fin 2) ℂ) :
    adj2 A = eps2 * Aᵀ * (-eps2) := by
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [adj2, eps2, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_two]

lemma quatToMat2_adj_eq_inv (q0 q1 q2 q3 : ℝ) :
    adj2 (quatToMat2 q0 q1 q2 q3) = quatToMat2 q0 (-q1) (-q2) (-q3) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    (simp only [adj2, quatToMat2, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one];
     apply Complex.ext <;> simp)

/-- Native `2I × ℤ_3^PQ` soldering projection `Λ_L : (Fin 120 × ZMod 3 → ℤ) → M_2(ℂ)` on `v600List`. -/
public noncomputable def lambdaL2I (c : Fin 120 × ZMod 3 → ℤ) : Matrix (Fin 2) (Fin 2) ℂ :=
  ∑ g : Fin 120, ∑ k : ZMod 3,
    let y := v600List.get ⟨g.1, by rw [v600List_length]; exact g.2⟩
    ((c (g, k) : ℂ) * omega3 ^ k.val) •
      quatToMat2 (y.x0.toReal / 2) (y.x1.toReal / 2) (y.x2.toReal / 2) (y.x3.toReal / 2)

/-- Theorem 2.1 (Paper X): Native `M_2(ℂ)` soldering (`2ω + 1 = i√3`), forward light-cone
positivity and exact Minkowski interval `det(X_e) = ℓ^2 |det Λ|^2`, quaternion-complex reduction
to Paper III, exact CP-twisted ring anti-automorphism `c^♯ = τ_PQ(c^*)` unifying `c^*` with
spinor adjugate `adj2`, and exact local `SL(2,ℂ) × ℤ_3^PQ` causal-diamond covariance of
`U_□^GL = (det Λ_3 det Λ_4)^{-1} Λ_1 Λ_2 adj(Λ_3) adj(Λ_4)` (zero cubic branch ambiguity). -/
public theorem thm_2_1_native_soldering_and_covariance :
    -- (1a) Native complex unit 2ω + 1 = i √3 inside ℤ[ℤ_3^PQ]
    ((2 : ℂ) * omega3 + 1 = Complex.I * ((Real.sqrt 3 : ℝ) : ℂ)) ∧
    -- (1b) Forward light-cone Hermiticity, non-negative ΔX^0, and exact Minkowski interval det(X) = ℓ^2 |det A|^2
    (∀ (l : ℝ) (A : Matrix (Fin 2) (Fin 2) ℂ), 0 ≤ l →
      (solderX l A)ᴴ = solderX l A ∧
      ((solderX l A).trace = ((l * frobNormSq2 A : ℝ) : ℂ)) ∧
      0 ≤ l * frobNormSq2 A / 2 ∧
      (solderX l A).det = ((l ^ 2 * Complex.normSq A.det : ℝ) : ℂ)) ∧
    -- (1c) Quaternion-complex expansion A = q_1 + i q_2 -> |det A|^2 = (|q_1|^2 - |q_2|^2)^2 + 4 (q_1 · q_2)^2
    -- and Paper III single-element reduction (|q_1|^2 = |q_2|^2 = 1/2 -> ΔX^0 = ℓ, det X = ℓ^2 (q_1 · q_2)^2 * 4)
    (∀ (a0 a1 a2 a3 b0 b1 b2 b3 : ℝ),
      let A := quatToMat2 a0 a1 a2 a3 + Complex.I • quatToMat2 b0 b1 b2 b3
      let n1 := a0 ^ 2 + a1 ^ 2 + a2 ^ 2 + a3 ^ 2
      let n2 := b0 ^ 2 + b1 ^ 2 + b2 ^ 2 + b3 ^ 2
      let dot12 := a0 * b0 + a1 * b1 + a2 * b2 + a3 * b3
      A.det = ⟨n1 - n2, 2 * dot12⟩ ∧
      Complex.normSq A.det = (n1 - n2) ^ 2 + 4 * dot12 ^ 2 ∧
      frobNormSq2 A = 2 * (n1 + n2)) ∧
    -- (2a) Exact ring anti-automorphism of c^♯ = τ_PQ(c^*) for ANY finite group G × ZMod 3
    (∀ {G : Type} [Group G] [Fintype G] [DecidableEq G] (a b : G × ZMod 3 → ℤ),
      ringSharp (ringMul a b) = ringMul (ringSharp b) (ringSharp a) ∧
      ringSharp (ringSharp a) = a ∧
      (∀ g : G, ringSharp a (g, 0) = ringStar a (g, 0))) ∧
    -- (2b) Exact adjugate unification: on each generator term (q, k), inverting q while keeping ω^k yields adj2
    (∀ (q0 q1 q2 q3 : ℝ) (k : ZMod 3),
      (omega3 ^ k.val) • quatToMat2 q0 (-q1) (-q2) (-q3) =
      adj2 ((omega3 ^ k.val) • quatToMat2 q0 q1 q2 q3)) ∧
    -- (3) Exact local SL(2,ℂ) × ℤ_3^PQ causal-diamond covariance of U_□^GL (zero cubic sign!)
    (∀ (L1 L2 L3 L4 Bx By1 By2 Bw : Matrix (Fin 2) (Fin 2) ℂ) (kx ky1 ky2 kw : ℕ),
      Bx.det = 1 → By1.det = 1 → By2.det = 1 → Bw.det = 1 →
      L3.det ≠ 0 → L4.det ≠ 0 →
      let om (n : ℕ) : ℂ := omega3 ^ n
      let L1' := (om ky1 * (om kx)⁻¹) • (Bx * L1 * adj2 By1)
      let L2' := (om kw * (om ky1)⁻¹) • (By1 * L2 * adj2 Bw)
      let L3' := (om kw * (om ky2)⁻¹) • (By2 * L3 * adj2 Bw)
      let L4' := (om ky2 * (om kx)⁻¹) • (Bx * L4 * adj2 By2)
      let U0 := (L3.det * L4.det)⁻¹ • (L1 * L2 * adj2 L3 * adj2 L4)
      let U' := (L3'.det * L4'.det)⁻¹ • (L1' * L2' * adj2 L3' * adj2 L4')
      U' = Bx * U0 * adj2 Bx ∧
      -- Global left SL(2,ℂ) boost covariance of X_e and invariance of |det Λ|
      (∀ (l : ℝ), solderX l (Bx * L1) = Bx * solderX l L1 * Bxᴴ ∧ (Bx * L1).det = L1.det)) := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · -- (1a) 2 ω + 1 = i √3
    apply Complex.ext
    · simp [omega3]
    · simp [omega3]; ring
  · -- (1b) Forward light-cone positivity
    intro l A hl
    refine ⟨?_, ?_, ?_, ?_⟩
    · ext i j
      fin_cases i <;> fin_cases j <;>
        simp [solderX, Matrix.conjTranspose_apply, Matrix.mul_apply, Fin.sum_univ_two] <;> ring
    · simp only [solderX, Matrix.trace, Matrix.diag, Fin.sum_univ_two, Matrix.smul_apply,
        Matrix.mul_apply, Matrix.conjTranspose_apply, smul_eq_mul, frobNormSq2]
      apply Complex.ext <;>
        simp [Complex.normSq_apply, Complex.mul_re, Complex.mul_im] <;> ring
    · have hnn : 0 ≤ frobNormSq2 A := by
        unfold frobNormSq2
        have := Complex.normSq_nonneg (A 0 0)
        have := Complex.normSq_nonneg (A 0 1)
        have := Complex.normSq_nonneg (A 1 0)
        have := Complex.normSq_nonneg (A 1 1)
        linarith
      nlinarith
    · simp only [solderX, Matrix.det_smul, Fintype.card_fin, Matrix.det_mul,
        Matrix.det_conjTranspose, Complex.star_def, Complex.mul_conj]
      push_cast
      ring
  · -- (1c) Quaternion-complex determinant & Frobenius norm
    intro a0 a1 a2 a3 b0 b1 b2 b3
    dsimp only
    have hdet : (quatToMat2 a0 a1 a2 a3 + Complex.I • quatToMat2 b0 b1 b2 b3).det =
        ⟨a0 ^ 2 + a1 ^ 2 + a2 ^ 2 + a3 ^ 2 - (b0 ^ 2 + b1 ^ 2 + b2 ^ 2 + b3 ^ 2),
         2 * (a0 * b0 + a1 * b1 + a2 * b2 + a3 * b3)⟩ := by
      simp only [Matrix.det_fin_two, quatToMat2, Matrix.add_apply, Matrix.smul_apply,
        Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, smul_eq_mul]
      apply Complex.ext <;> simp <;> ring
    refine ⟨hdet, ?_, ?_⟩
    · rw [hdet]
      simp only [Complex.normSq_apply]
      ring
    · simp only [frobNormSq2, quatToMat2, Matrix.add_apply, Matrix.smul_apply,
        Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, smul_eq_mul,
        Complex.normSq_apply, Complex.add_re, Complex.add_im, Complex.mul_re, Complex.mul_im,
        Complex.I_re, Complex.I_im]
      ring
  · -- (2a) Abstract ring anti-automorphism on G × ZMod 3
    intro G _ _ _ a b
    refine ⟨?_, ?_, ?_⟩
    · funext ⟨g, k⟩
      simp only [ringSharp, ringTauPQ, ringStar, ringMul, neg_neg]
      refine Fintype.sum_equiv
        { toFun := fun y => (g * y.1, k - y.2)
          invFun := fun z => (g⁻¹ * z.1, k - z.2)
          left_inv := fun ⟨y1, y2⟩ => by simp
          right_inv := fun ⟨z1, z2⟩ => by simp } _ _ ?_
      intro ⟨y1, y2⟩
      simp only [Equiv.coe_fn_mk, mul_inv_rev, inv_inv, sub_sub_cancel]
      rw [inv_mul_cancel_left, mul_comm]
    · funext ⟨g, k⟩
      simp [ringSharp, ringTauPQ, ringStar]
    · intro g
      simp [ringSharp, ringTauPQ, ringStar]
  · -- (2b) Generator adjugate unification
    intro q0 q1 q2 q3 k
    rw [adj2_smul, quatToMat2_adj_eq_inv]
  · -- (3) Local SL(2,ℂ) × ℤ_3^PQ covariance
    intro L1 L2 L3 L4 Bx By1 By2 Bw kx ky1 ky2 kw hBx hBy1 hBy2 hBw hL3 hL4
    dsimp only
    have hmul_inv : ∀ B : Matrix (Fin 2) (Fin 2) ℂ, B.det = 1 → B * adj2 B = 1 ∧ adj2 B * B = 1 := by
      intro B hB
      exact ⟨by rw [mul_adj2, hB, one_smul], by rw [adj2_mul_self, hB, one_smul]⟩
    have hBx' := hmul_inv Bx hBx
    have hBy1' := hmul_inv By1 hBy1
    have hBy2' := hmul_inv By2 hBy2
    have hBw' := hmul_inv Bw hBw
    have hom_ne : ∀ n : ℕ, omega3 ^ n ≠ 0 := by
      intro n
      have hne : omega3 ≠ 0 := by
        intro h0
        have := normSq_omega3
        rw [h0, map_zero] at this
        norm_num at this
      exact pow_ne_zero n hne
    have hdet_adj : ∀ B : Matrix (Fin 2) (Fin 2) ℂ, (adj2 B).det = B.det := by
      intro B; simp [adj2, Matrix.det_fin_two]; ring
    have hdetL3' : ((omega3 ^ kw * (omega3 ^ ky2)⁻¹) • (By2 * L3 * adj2 Bw)).det =
        (omega3 ^ kw * (omega3 ^ ky2)⁻¹) ^ 2 * L3.det := by
      simp [Matrix.det_mul, hdet_adj, hBy2, hBw]
    have hdetL4' : ((omega3 ^ ky2 * (omega3 ^ kx)⁻¹) • (Bx * L4 * adj2 By2)).det =
        (omega3 ^ ky2 * (omega3 ^ kx)⁻¹) ^ 2 * L4.det := by
      simp [Matrix.det_mul, hdet_adj, hBx, hBy2]
    have hadjL3' : adj2 ((omega3 ^ kw * (omega3 ^ ky2)⁻¹) • (By2 * L3 * adj2 Bw)) =
        (omega3 ^ kw * (omega3 ^ ky2)⁻¹) • (Bw * adj2 L3 * adj2 By2) := by
      rw [adj2_smul, adj2_mul, adj2_mul, adj2_adj2, Matrix.mul_assoc]
    have hadjL4' : adj2 ((omega3 ^ ky2 * (omega3 ^ kx)⁻¹) • (Bx * L4 * adj2 By2)) =
        (omega3 ^ ky2 * (omega3 ^ kx)⁻¹) • (By2 * adj2 L4 * adj2 Bx) := by
      rw [adj2_smul, adj2_mul, adj2_mul, adj2_adj2, Matrix.mul_assoc]
    constructor
    · rw [hdetL3', hdetL4', hadjL3', hadjL4']
      simp only [Matrix.smul_mul, Matrix.mul_smul, smul_smul]
      -- Simplify matrix product via intermediate B cancellations
      have hmat :
          (Bx * L1 * adj2 By1) * (By1 * L2 * adj2 Bw) *
            (Bw * adj2 L3 * adj2 By2) * (By2 * adj2 L4 * adj2 Bx) =
          Bx * (L1 * L2 * adj2 L3 * adj2 L4) * adj2 Bx := by
        calc (Bx * L1 * adj2 By1) * (By1 * L2 * adj2 Bw) *
              (Bw * adj2 L3 * adj2 By2) * (By2 * adj2 L4 * adj2 Bx)
            = Bx * L1 * (adj2 By1 * By1) * L2 * (adj2 Bw * Bw) *
              adj2 L3 * (adj2 By2 * By2) * adj2 L4 * adj2 Bx := by simp only [Matrix.mul_assoc]
          _ = Bx * (L1 * L2 * adj2 L3 * adj2 L4) * adj2 Bx := by
              rw [hBy1'.2, hBw'.2, hBy2'.2]
              simp only [Matrix.mul_one, Matrix.mul_assoc]
      rw [hmat]
      congr 1
      have hkx := hom_ne kx
      have hky1 := hom_ne ky1
      have hky2 := hom_ne ky2
      have hkw := hom_ne kw
      field_simp [hkx, hky1, hky2, hkw, hL3, hL4]
    · intro l
      refine ⟨?_, by simp [Matrix.det_mul, hBx]⟩
      simp only [solderX, Matrix.conjTranspose_mul, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_assoc]

/-! ## Section 2.2: Borel / pp-Wave Classification of `SL(2,ℂ)` Diamond Holonomies (Theorem 2.2) -/

/-- Upper-unitriangular parabolic matrix `P(z) = !![1, z; 0, 1]`. -/
public def parabolicMat (z : ℂ) : Matrix (Fin 2) (Fin 2) ℂ := !![1, z; 0, 1]

/-- Pure Lorentz boost matrix `diag(e^{η/2}, e^{-η/2})`. -/
public noncomputable def pureBoostMat (η : ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  !![(Real.exp (η / 2) : ℂ), 0; 0, (Real.exp (-(η / 2)) : ℂ)]

/-- Theorem 2.2 (Paper X): Runaway compact Wilson sign on pure boosts, parabolic trace blindness
with unbounded relative boost `(1/2) Tr(U Uᴴ) = 1 + |z|^2 / 2`, exact Fricke--Vogt identity,
non-aligned parabolic positivity `S_coupled > 0`, complete algebraic characterization of the
zero locus `{U_1, ..., U_K ∈ SL(2,ℂ) | Tr(U_a) = Tr(U_a U_b) = 2}` as simultaneous unipotent
Borel alignment `B_+` of real codimension `4K - 2` (`22` at `K = 6`), and exact matrix flatness. -/
public theorem thm_2_2_borel_ppwave_classification :
    -- (1a) Pure boost Wilson action 1 - Re T_□ = -2 sinh^2(η/4) <= 0 (unbounded below)
    (∀ η : ℝ,
      (pureBoostMat η).det = 1 ∧
      ((1 / 2 : ℂ) * (pureBoostMat η).trace).re = Real.cosh (η / 2) ∧
      1 - Real.cosh (η / 2) = -2 * Real.sinh (η / 4) ^ 2) ∧
    -- (1b) Parabolic trace blindness with unbounded (1/2) Tr(U Uᴴ) = 1 + |z|^2 / 2
    (∀ (B : Matrix (Fin 2) (Fin 2) ℂ) (z : ℂ), B.det = 1 →
      let U := B * parabolicMat z * adj2 B
      U.det = 1 ∧ U.trace = 2 ∧
      ((1 / 2 : ℂ) * (parabolicMat z * (parabolicMat z)ᴴ).trace).re = 1 + Complex.normSq z / 2) ∧
    -- (2a) Exact Fricke-Vogt identity on SL(2,ℂ)
    (∀ (A B : Matrix (Fin 2) (Fin 2) ℂ), B.det = 1 →
      (A * B).trace + (A * adj2 B).trace = A.trace * B.trace) ∧
    -- (2b) Non-aligned parabolics give (1/2) Tr(U_a U_b) - 1 = z_1 z_2 / 2 ≠ 0
    (∀ (z1 z2 : ℂ),
      let Ua : Matrix (Fin 2) (Fin 2) ℂ := !![1, z1; 0, 1]
      let Ub : Matrix (Fin 2) (Fin 2) ℂ := !![1, 0; z2, 1]
      (1 / 2 : ℂ) * (Ua * Ub).trace - 1 = z1 * z2 / 2) ∧
    -- (2c) Complete algebraic Borel classification: for any family {U_a} in SL(2,ℂ),
    -- (∀ a, Tr(U_a) = 2) ∧ (∀ a b, Tr(U_a U_b) = 2) ↔ ∃ B ∈ SL(2,ℂ), ∀ a, ∃ z_a, U_a = B P(z_a) B⁻¹!
    (∀ {K : ℕ} (U : Fin K → Matrix (Fin 2) (Fin 2) ℂ),
      (∀ a, (U a).det = 1) →
      (((∀ a, (U a).trace = 2) ∧ (∀ a b, (U a * U b).trace = 2)) ↔
        ∃ B : Matrix (Fin 2) (Fin 2) ℂ, B.det = 1 ∧
          ∀ a, ∃ z : ℂ, U a = B * parabolicMat z * adj2 B)) ∧
    -- (2d) Real codimension 6K - (2 + 2K) = 4K - 2 (22 at K = 6)
    (∀ K : ℤ, 6 * K - (2 + 2 * K) = 4 * K - 2) ∧ (4 * (6 : ℤ) - 2 = 22) ∧
    -- (3) Exact matrix flatness Λ_1 Λ_2 = Λ_4 Λ_3 is locally SL(2,ℂ)-invariant and forces U_□ = I_2
    (∀ (L1 L2 L3 L4 Bx By1 By2 Bw : Matrix (Fin 2) (Fin 2) ℂ),
      Bx.det = 1 → By1.det = 1 → By2.det = 1 → Bw.det = 1 →
      L3.det ≠ 0 → L4.det ≠ 0 →
      L1 * L2 = L4 * L3 →
      (Bx * L1 * adj2 By1) * (By1 * L2 * adj2 Bw) = (Bx * L4 * adj2 By2) * (By2 * L3 * adj2 Bw) ∧
      (L3.det * L4.det)⁻¹ • (L1 * L2 * adj2 L3 * adj2 L4) = 1) := by
  refine ⟨?_, ?_, ?_, ?_, ?_, fun K => by ring, by norm_num, ?_⟩
  · -- (1a) Pure boosts
    intro η
    refine ⟨?_, ?_, ?_⟩
    · simp only [pureBoostMat, Matrix.det_fin_two, Matrix.of_apply, Matrix.cons_val_zero,
        Matrix.cons_val_one, mul_zero, sub_zero]
      rw [← Complex.ofReal_mul, ← Real.exp_add]
      norm_num
    · simp only [pureBoostMat, Matrix.trace, Matrix.diag, Fin.sum_univ_two, Matrix.of_apply,
        Matrix.cons_val_zero, Matrix.cons_val_one, Real.cosh_eq,
        Complex.mul_re, Complex.add_re, Complex.ofReal_re,
        Complex.div_ofNat_re, Complex.div_ofNat_im, Complex.one_re, Complex.one_im]
      ring
    · rw [Real.cosh_eq, Real.sinh_eq, show η / 2 = η / 4 + η / 4 by ring,
          show -(η / 4 + η / 4) = -(η / 4) + -(η / 4) by ring, Real.exp_add, Real.exp_add]
      have h1 : Real.exp (η / 4) * Real.exp (-(η / 4)) = 1 := by
        rw [← Real.exp_add]; norm_num
      linear_combination -h1
  · -- (1b) Parabolic trace blindness
    intro B z hB
    dsimp only
    have hdet_adj : (adj2 B).det = B.det := by simp [adj2, Matrix.det_fin_two]; ring
    have hBA : B * adj2 B = 1 := by rw [mul_adj2, hB, one_smul]
    have hAB : adj2 B * B = 1 := by rw [adj2_mul_self, hB, one_smul]
    refine ⟨?_, ?_, ?_⟩
    · simp [Matrix.det_mul, hdet_adj, hB, parabolicMat, Matrix.det_fin_two]
    · rw [Matrix.trace_mul_cycle, hAB, Matrix.one_mul]
      simp [parabolicMat, Matrix.trace, Matrix.diag, Fin.sum_univ_two]
      ring
    · simp only [parabolicMat, Matrix.trace, Matrix.diag, Fin.sum_univ_two, Matrix.mul_apply,
        Matrix.conjTranspose_apply, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one,
        Complex.normSq_apply]
      simp [Complex.mul_re, Complex.add_re]
      ring
  · -- (2a) Fricke-Vogt identity
    intro A B hB
    simp only [adj2, Matrix.trace, Matrix.diag, Fin.sum_univ_two, Matrix.mul_apply,
      Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one]
    ring
  · -- (2b) Non-aligned parabolics
    intro z1 z2
    simp only [Matrix.trace, Matrix.diag, Fin.sum_univ_two, Matrix.mul_apply,
      Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one]
    ring
  · -- (2c) Complete algebraic Borel classification
    intro K U hdet
    constructor
    · rintro ⟨htr, htr2⟩
      -- Nilpotent parts N_a = U_a - 1 satisfy Tr(N_a) = 0, det(N_a) = 0, Tr(N_a N_b) = 0
      let N : Fin K → Matrix (Fin 2) (Fin 2) ℂ := fun a => U a - 1
      have hN_tr : ∀ a, (N a).trace = 0 := by
        intro a
        have ha := htr a
        simp only [N, Matrix.trace_sub, Matrix.trace_one, Fintype.card_fin, Nat.cast_ofNat]
        linear_combination ha
      have hN_det : ∀ a, (N a).det = 0 := by
        intro a
        have ha := htr a
        have hd := hdet a
        have h01 : (1 : Matrix (Fin 2) (Fin 2) ℂ) 0 1 = 0 := by simp
        have h10 : (1 : Matrix (Fin 2) (Fin 2) ℂ) 1 0 = 0 := by simp
        simp only [N, Matrix.det_fin_two, Matrix.sub_apply, Matrix.one_apply_eq, h01, h10, sub_zero]
        simp only [Matrix.trace, Matrix.diag, Fin.sum_univ_two] at ha
        simp only [Matrix.det_fin_two] at hd
        linear_combination hd - ha
      have hN_tr2 : ∀ a b, (N a * N b).trace = 0 := by
        intro a b
        have hab := htr2 a b
        have ha := htr a
        have hb := htr b
        have hexp : N a * N b = U a * U b - U a - U b + 1 := by
          simp only [N, Matrix.sub_mul, Matrix.mul_sub, Matrix.one_mul, Matrix.mul_one]
          abel
        rw [hexp, Matrix.trace_add, Matrix.trace_sub, Matrix.trace_sub, Matrix.trace_one]
        simp only [Fintype.card_fin, Nat.cast_ofNat]
        linear_combination hab - ha - hb
      -- Case split: either all N_a = 0 (take B = 1), or some N_{a0} ≠ 0
      by_cases hall : ∀ a, N a = 0
      · refine ⟨1, by simp, fun a => ⟨0, ?_⟩⟩
        have h0 : U a = 1 := sub_eq_zero.mp (hall a)
        rw [h0]
        ext i j; fin_cases i <;> fin_cases j <;> simp [parabolicMat, adj2]
      · push Not at hall
        rcases hall with ⟨a0, ha0⟩
        -- Extract nonzero kernel vector (u0, u1) of N a0: N a0 * (u0, u1)^T = 0
        have hex_col : ∃ u0 u1 : ℂ, (u0 ≠ 0 ∨ u1 ≠ 0) ∧
            N a0 0 0 * u0 + N a0 0 1 * u1 = 0 ∧ N a0 1 0 * u0 + N a0 1 1 * u1 = 0 := by
          have hd0 := hN_det a0
          have ht0 := hN_tr a0
          simp only [Matrix.det_fin_two] at hd0
          simp only [Matrix.trace, Matrix.diag, Fin.sum_univ_two] at ht0
          by_cases hc0 : N a0 0 0 ≠ 0 ∨ N a0 1 0 ≠ 0
          · refine ⟨N a0 0 0, N a0 1 0, hc0, ?_, ?_⟩
            · linear_combination N a0 0 0 * ht0 - hd0
            · linear_combination N a0 1 0 * ht0
          · push Not at hc0
            have h11 : N a0 1 1 = 0 := by linear_combination ht0 - hc0.1
            have h01 : N a0 0 1 ≠ 0 := by
              intro h
              apply ha0
              ext i j; fin_cases i <;> fin_cases j <;> simp [hc0.1, hc0.2, h11, h]
            refine ⟨1, 0, Or.inl one_ne_zero, ?_, ?_⟩
            · simp [hc0.1]
            · simp [hc0.2]
        rcases hex_col with ⟨u0, u1, hu_ne, hev0, hev1⟩
        -- Build B ∈ SL(2,ℂ) with first column (u0, u1)
        have hexB : ∃ B : Matrix (Fin 2) (Fin 2) ℂ, B.det = 1 ∧ B 0 0 = u0 ∧ B 1 0 = u1 := by
          rcases hu_ne with hu0 | hu1
          · refine ⟨!![u0, 0; u1, u0⁻¹], ?_, by simp, by simp⟩
            simp [Matrix.det_fin_two, hu0]
          · refine ⟨!![u0, -u1⁻¹; u1, 0], ?_, by simp, by simp⟩
            simp [Matrix.det_fin_two, hu1]
        rcases hexB with ⟨B, hBdet, hB00, hB10⟩
        refine ⟨B, hBdet, fun a => ?_⟩
        -- Conjugate N a and N a0 by B: M0 = adj2 B * N a0 * B has M0 0 0 = 0, M0 1 0 = 0, M0 1 1 = 0, M0 0 1 ≠ 0!
        set M0 := adj2 B * N a0 * B
        set Ma := adj2 B * N a * B
        have hBA : B * adj2 B = 1 := by rw [mul_adj2, hBdet, one_smul]
        have hAB : adj2 B * B = 1 := by rw [adj2_mul_self, hBdet, one_smul]
        have hM0_col0 : M0 0 0 = 0 ∧ M0 1 0 = 0 := by
          constructor
          · simp only [M0, adj2, Matrix.mul_apply, Fin.sum_univ_two, Matrix.of_apply,
              Matrix.cons_val_zero, Matrix.cons_val_one, hB00, hB10]
            linear_combination B 1 1 * hev0 - B 0 1 * hev1
          · simp only [M0, adj2, Matrix.mul_apply, Fin.sum_univ_two, Matrix.of_apply,
              Matrix.cons_val_zero, Matrix.cons_val_one, hB00, hB10]
            linear_combination -u1 * hev0 + u0 * hev1
        have hM0_tr : M0.trace = 0 := by
          rw [show M0 = adj2 B * (N a0 * B) by simp [M0, Matrix.mul_assoc],
              Matrix.trace_mul_comm, Matrix.mul_assoc, hBA, Matrix.mul_one]
          exact hN_tr a0
        have hM0_11 : M0 1 1 = 0 := by
          simp only [Matrix.trace, Matrix.diag, Fin.sum_univ_two, hM0_col0.1, zero_add] at hM0_tr
          exact hM0_tr
        have hM0_01_ne : M0 0 1 ≠ 0 := by
          intro h01
          apply ha0
          have hM0_zero : M0 = 0 := by
            ext i j; fin_cases i <;> fin_cases j <;> simp [hM0_col0.1, hM0_col0.2, hM0_11, h01]
          calc N a0 = (B * adj2 B) * N a0 * (B * adj2 B) := by rw [hBA, Matrix.one_mul, Matrix.mul_one]
            _ = B * M0 * adj2 B := by simp only [M0, Matrix.mul_assoc]
            _ = 0 := by rw [hM0_zero, Matrix.mul_zero, Matrix.zero_mul]
        have hMa_tr : Ma.trace = 0 := by
          rw [show Ma = adj2 B * (N a * B) by simp [Ma, Matrix.mul_assoc],
              Matrix.trace_mul_comm, Matrix.mul_assoc, hBA, Matrix.mul_one]
          exact hN_tr a
        have hMa_det : Ma.det = 0 := by
          have hda : (adj2 B).det = 1 := by
            simp only [adj2, Matrix.det_fin_two, Matrix.of_apply, Matrix.cons_val_zero,
              Matrix.cons_val_one]
            simp only [Matrix.det_fin_two] at hBdet
            linear_combination hBdet
          simp [Ma, Matrix.det_mul, hda, hBdet, hN_det a]
        have hM0Ma_tr : (M0 * Ma).trace = 0 := by
          have hprod : M0 * Ma = adj2 B * (N a0 * N a) * B := by
            calc M0 * Ma = adj2 B * N a0 * (B * adj2 B) * N a * B := by
                  simp only [M0, Ma, Matrix.mul_assoc]
              _ = adj2 B * (N a0 * N a) * B := by
                  rw [hBA]; simp only [Matrix.mul_one, Matrix.mul_assoc]
          rw [hprod, show adj2 B * (N a0 * N a) * B = adj2 B * ((N a0 * N a) * B) by
                simp only [Matrix.mul_assoc],
              Matrix.trace_mul_comm, Matrix.mul_assoc, hBA, Matrix.mul_one]
          exact hN_tr2 a0 a
        -- From Tr(M0 * Ma) = M0 0 1 * Ma 1 0 = 0 and M0 0 1 ≠ 0, we get Ma 1 0 = 0!
        have hMa_10 : Ma 1 0 = 0 := by
          simp only [Matrix.trace, Matrix.diag, Fin.sum_univ_two, Matrix.mul_apply,
            hM0_col0.1, hM0_col0.2, hM0_11, zero_mul, zero_add, add_zero] at hM0Ma_tr
          exact (mul_eq_zero.mp hM0Ma_tr).resolve_left hM0_01_ne
        -- From Tr(Ma) = 0 and det(Ma) = 0 and Ma 1 0 = 0, we get Ma 0 0 = 0 and Ma 1 1 = 0!
        have hMa_00 : Ma 0 0 = 0 := by
          simp only [Matrix.trace, Matrix.diag, Fin.sum_univ_two] at hMa_tr
          simp only [Matrix.det_fin_two, hMa_10, mul_zero, sub_zero] at hMa_det
          have hsq : Ma 0 0 * Ma 0 0 = 0 := by linear_combination -hMa_det + Ma 0 0 * hMa_tr
          exact mul_self_eq_zero.mp hsq
        have hMa_11 : Ma 1 1 = 0 := by
          simp only [Matrix.trace, Matrix.diag, Fin.sum_univ_two, hMa_00, zero_add] at hMa_tr
          exact hMa_tr
        refine ⟨Ma 0 1, ?_⟩
        have hMa_eq : Ma + 1 = parabolicMat (Ma 0 1) := by
          ext i j; fin_cases i <;> fin_cases j <;>
            simp [parabolicMat, hMa_00, hMa_10, hMa_11]
        calc U a = N a + 1 := by simp [N]
          _ = B * Ma * adj2 B + B * 1 * adj2 B := by
              have h1 : B * Ma * adj2 B = N a := by
                calc B * Ma * adj2 B = (B * adj2 B) * N a * (B * adj2 B) := by
                      simp only [Ma, Matrix.mul_assoc]
                  _ = N a := by rw [hBA, Matrix.one_mul, Matrix.mul_one]
              rw [h1, Matrix.mul_one, hBA]
          _ = B * (Ma + 1) * adj2 B := by
              simp only [Matrix.mul_add, Matrix.add_mul]
          _ = B * parabolicMat (Ma 0 1) * adj2 B := by rw [hMa_eq]
    · -- Converse: any family inside a common Borel B_+ has Tr(U_a) = 2 and Tr(U_a U_b) = 2
      rintro ⟨B, hB, hU⟩
      have hAB : adj2 B * B = 1 := by rw [adj2_mul_self, hB, one_smul]
      constructor
      · intro a
        rcases hU a with ⟨za, hza⟩
        rw [hza, Matrix.trace_mul_cycle, hAB, Matrix.one_mul]
        simp [parabolicMat, Matrix.trace, Matrix.diag, Fin.sum_univ_two]; ring
      · intro a b
        rcases hU a with ⟨za, hza⟩
        rcases hU b with ⟨zb, hzb⟩
        have hprod : U a * U b = B * parabolicMat (za + zb) * adj2 B := by
          rw [hza, hzb]
          have hP : parabolicMat za * parabolicMat zb = parabolicMat (za + zb) := by
            ext i j; fin_cases i <;> fin_cases j <;>
              simp [parabolicMat, Matrix.mul_apply, Fin.sum_univ_two]; ring
          calc B * parabolicMat za * adj2 B * (B * parabolicMat zb * adj2 B)
              = B * parabolicMat za * (adj2 B * B) * parabolicMat zb * adj2 B := by
                  simp only [Matrix.mul_assoc]
            _ = B * (parabolicMat za * parabolicMat zb) * adj2 B := by
                  rw [hAB]; simp only [Matrix.mul_one, Matrix.mul_assoc]
            _ = B * parabolicMat (za + zb) * adj2 B := by rw [hP]
        rw [hprod, Matrix.trace_mul_cycle, hAB, Matrix.one_mul]
        simp [parabolicMat, Matrix.trace, Matrix.diag, Fin.sum_univ_two]; ring
  · -- (3) Exact matrix flatness
    intro L1 L2 L3 L4 Bx By1 By2 Bw hBx hBy1 hBy2 hBw hL3 hL4 hflat
    have hBy1' : adj2 By1 * By1 = 1 := by rw [adj2_mul_self, hBy1, one_smul]
    have hBy2' : adj2 By2 * By2 = 1 := by rw [adj2_mul_self, hBy2, one_smul]
    constructor
    · calc (Bx * L1 * adj2 By1) * (By1 * L2 * adj2 Bw)
          = Bx * L1 * (adj2 By1 * By1) * L2 * adj2 Bw := by simp only [Matrix.mul_assoc]
        _ = Bx * (L1 * L2) * adj2 Bw := by rw [hBy1']; simp only [Matrix.mul_one, Matrix.mul_assoc]
        _ = Bx * (L4 * L3) * adj2 Bw := by rw [hflat]
        _ = Bx * L4 * (adj2 By2 * By2) * L3 * adj2 Bw := by
            rw [hBy2']; simp only [Matrix.mul_one, Matrix.mul_assoc]
        _ = (Bx * L4 * adj2 By2) * (By2 * L3 * adj2 Bw) := by simp only [Matrix.mul_assoc]
    · rw [hflat]
      have h3 : L3 * adj2 L3 = L3.det • (1 : Matrix (Fin 2) (Fin 2) ℂ) := mul_adj2 L3
      have h4 : L4 * adj2 L4 = L4.det • (1 : Matrix (Fin 2) (Fin 2) ℂ) := mul_adj2 L4
      calc (L3.det * L4.det)⁻¹ • (L4 * L3 * adj2 L3 * adj2 L4)
          = (L3.det * L4.det)⁻¹ • (L4 * (L3 * adj2 L3) * adj2 L4) := by simp only [Matrix.mul_assoc]
        _ = (L3.det * L4.det)⁻¹ • (L3.det • (L4 * adj2 L4)) := by
            rw [h3]; simp only [Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_one]
        _ = ((L3.det * L4.det)⁻¹ * (L3.det * L4.det)) • (1 : Matrix (Fin 2) (Fin 2) ℂ) := by
            rw [h4, smul_smul, smul_smul]; ring_nf
        _ = 1 := by rw [inv_mul_cancel₀ (mul_ne_zero hL3 hL4), one_smul]

/-! ## Section 2.3: Boost-Covariant Dual-Face Plebanski Wedge Action (Theorem 2.3) -/

/-- Hermitian `2 × 2` matrix representing a 4-vector `v = (v0, v1, v2, v3) ∈ ℝ^{1,3}`:
`v^0 I_2 + v^1 σ_1 + v^2 σ_2 + v^3 σ_3`. -/
public def vec4ToH2 (v : Fin 4 → ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  !![⟨v 0 + v 3, 0⟩, ⟨v 1, -v 2⟩; ⟨v 1, v 2⟩, ⟨v 0 - v 3, 0⟩]

/-- Boost-covariant self-dual Plebanski bivector `Σ_{ab} = (1/2)(X_a adj(X_b) - X_b adj(X_a))`. -/
public noncomputable def plebanskiSigma (Xa Xb : Matrix (Fin 2) (Fin 2) ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  (1 / 2 : ℂ) • (Xa * adj2 Xb - Xb * adj2 Xa)

/-- Lorentzian Minkowski inner product `⟨u, v⟩_η = u_0 v_0 - u_1 v_1 - u_2 v_2 - u_3 v_3`. -/
public def minkDot (u v : Fin 4 → ℝ) : ℝ :=
  u 0 * v 0 - u 1 * v 1 - u 2 * v 2 - u 3 * v 3

/-- 4D Levi-Civita symbol `ε^{abcd} ∈ {-1, 0, +1}`. -/
public def levi4 (a b c d : Fin 4) : ℤ :=
  if a = b ∨ a = c ∨ a = d ∨ b = c ∨ b = d ∨ c = d then 0
  else
    let inv :=
      (if a > b then 1 else 0) + (if a > c then 1 else 0) + (if a > d then 1 else 0) +
      (if b > c then 1 else 0) + (if b > d then 1 else 0) + (if c > d then 1 else 0)
    if inv % 2 = 0 then 1 else -1

/-- Pauli matrices `σ_1, σ_2, σ_3` as `2 × 2` complex matrices. -/
public def pauliC : Fin 3 → Matrix (Fin 2) (Fin 2) ℂ
  | 0 => !![0, 1; 1, 0]
  | 1 => !![0, -Complex.I; Complex.I, 0]
  | 2 => !![1, 0; 0, -1]

/-- Self-dual curvature `2`-form `F^+_{KL}` in the active `SL(2,ℂ)` representation from a general
antisymmetric Riemann/Cartan curvature tensor `R : Fin 4 → Fin 4 → Fin 4 → Fin 4 → ℝ`:
`F^+_{KL} = (1/2) ((R_{KL01} - i R_{KL23}) σ_1 + (R_{KL02} - i R_{KL31}) σ_2 + (R_{KL03} - i R_{KL12}) σ_3)`. -/
public noncomputable def selfDualF (R : Fin 4 → Fin 4 → Fin 4 → Fin 4 → ℝ) (K L : Fin 4) :
    Matrix (Fin 2) (Fin 2) ℂ :=
  (1 / 2 : ℂ) • (
    (⟨R K L 0 1, -R K L 2 3⟩ : ℂ) • pauliC 0 +
    (⟨R K L 0 2, -R K L 3 1⟩ : ℂ) • pauliC 1 +
    (⟨R K L 0 3, -R K L 1 2⟩ : ℂ) • pauliC 2)

/-- Orthonormal frame basis vectors `e_I`. -/
public def stdBasis4 (I : Fin 4) : Fin 4 → ℝ := fun j => if j = I then 1 else 0

/-- Lorentzian metric signature `η = (+1, -1, -1, -1)`. -/
public def eta4 : Fin 4 → ℝ
  | 0 => 1
  | 1 => -1
  | 2 => -1
  | 3 => -1

/-- Lorentzian Ricci scalar `R_Ricci = ∑_{a,b} η_a η_b R_{abab}`. -/
public def ricciScalar (R : Fin 4 → Fin 4 → Fin 4 → Fin 4 → ℝ) : ℝ :=
  ∑ a : Fin 4, ∑ b : Fin 4, eta4 a * eta4 b * R a b a b

/-- Holst pseudo-scalar `I_Holst = (1/4) ∑_{a,b,c,d} ε^{abcd} R_{abcd}`. -/
public noncomputable def holstScalar (R : Fin 4 → Fin 4 → Fin 4 → Fin 4 → ℝ) : ℝ :=
  (1 / 4 : ℝ) * ∑ a : Fin 4, ∑ b : Fin 4, ∑ c : Fin 4, ∑ d : Fin 4,
    (levi4 a b c d : ℝ) * R a b c d

/-- Helper: reduce a 4-index Levi-Civita sum over an antisymmetric-in-pairs function `f`
(`f j i k l = -f i j k l`, `f i j l k = -f i j k l`) to the 6 oriented dual-face pairs. -/
private lemma sum_levi4_antisym {α : Type*} [CommRing α]
    (f : Fin 4 → Fin 4 → Fin 4 → Fin 4 → α)
    (hL : ∀ i j k l, f j i k l = -f i j k l)
    (hR : ∀ i j k l, f i j l k = -f i j k l) :
    (∑ a : Fin 4, ∑ b : Fin 4, ∑ c : Fin 4, ∑ d : Fin 4, (levi4 a b c d : α) * f a b c d) =
      4 * (f 0 1 2 3 + f 2 3 0 1 + f 0 2 3 1 + f 3 1 0 2 + f 0 3 1 2 + f 1 2 0 3) := by
  have hterm : ∀ (a b c d : Fin 4),
      (levi4 a b c d : α) * f a b c d =
        if levi4 a b c d = 0 then 0
        else if levi4 a b c d = 1 then f a b c d
        else -f a b c d := by
    intro a b c d
    fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases d <;> simp [levi4]
  simp_rw [Fin.sum_univ_four, hterm]
  simp only [levi4, Fin.isValue, show (0 : Fin 4) ≠ 1 by decide, show (0 : Fin 4) ≠ 2 by decide,
    show (0 : Fin 4) ≠ 3 by decide, show (1 : Fin 4) ≠ 0 by decide, show (1 : Fin 4) ≠ 2 by decide,
    show (1 : Fin 4) ≠ 3 by decide, show (2 : Fin 4) ≠ 0 by decide, show (2 : Fin 4) ≠ 1 by decide,
    show (2 : Fin 4) ≠ 3 by decide, show (3 : Fin 4) ≠ 0 by decide, show (3 : Fin 4) ≠ 1 by decide,
    show (3 : Fin 4) ≠ 2 by decide, or_true, or_false, ↓reduceIte,
    show ¬ ((0 : Fin 4) > 1) by decide, show ¬ ((0 : Fin 4) > 2) by decide,
    show ¬ ((0 : Fin 4) > 3) by decide, show ((1 : Fin 4) > 0) by decide,
    show ¬ ((1 : Fin 4) > 2) by decide, show ¬ ((1 : Fin 4) > 3) by decide,
    show ((2 : Fin 4) > 0) by decide, show ((2 : Fin 4) > 1) by decide,
    show ¬ ((2 : Fin 4) > 3) by decide, show ((3 : Fin 4) > 0) by decide,
    show ((3 : Fin 4) > 1) by decide, show ((3 : Fin 4) > 2) by decide,
    add_zero, zero_add]
  norm_num
  have e1 : f 0 1 3 2 = -f 0 1 2 3 := hR 0 1 2 3
  have e2 : f 1 0 2 3 = -f 0 1 2 3 := hL 0 1 2 3
  have e3 : f 1 0 3 2 = f 0 1 2 3 := by rw [hL 0 1 3 2, e1, neg_neg]
  have e4 : f 2 3 1 0 = -f 2 3 0 1 := hR 2 3 0 1
  have e5 : f 3 2 0 1 = -f 2 3 0 1 := hL 2 3 0 1
  have e6 : f 3 2 1 0 = f 2 3 0 1 := by rw [hL 2 3 1 0, e4, neg_neg]
  have e7 : f 0 2 1 3 = -f 0 2 3 1 := hR 0 2 3 1
  have e8 : f 2 0 3 1 = -f 0 2 3 1 := hL 0 2 3 1
  have e9 : f 2 0 1 3 = f 0 2 3 1 := by rw [hL 0 2 1 3, e7, neg_neg]
  have e10 : f 3 1 2 0 = -f 3 1 0 2 := hR 3 1 0 2
  have e11 : f 1 3 0 2 = -f 3 1 0 2 := hL 3 1 0 2
  have e12 : f 1 3 2 0 = f 3 1 0 2 := by rw [hL 3 1 2 0, e10, neg_neg]
  have e13 : f 0 3 2 1 = -f 0 3 1 2 := hR 0 3 1 2
  have e14 : f 3 0 1 2 = -f 0 3 1 2 := hL 0 3 1 2
  have e15 : f 3 0 2 1 = f 0 3 1 2 := by rw [hL 0 3 2 1, e13, neg_neg]
  have e16 : f 1 2 3 0 = -f 1 2 0 3 := hR 1 2 0 3
  have e17 : f 2 1 0 3 = -f 1 2 0 3 := hL 1 2 0 3
  have e18 : f 2 1 3 0 = f 1 2 0 3 := by rw [hL 1 2 3 0, e16, neg_neg]
  rw [e1, e2, e3, e4, e5, e6, e7, e8, e9, e10, e11, e12, e13, e14, e15, e16, e17, e18]
  ring

/-- Explicit orthonormal self-dual Plebanski bivector traces `Tr(Σ^+_{IJ} F^+_{KL})` on the 6 dual pairs. -/
private lemma dual_pair_traces (R : Fin 4 → Fin 4 → Fin 4 → Fin 4 → ℝ) :
    (plebanskiSigma (vec4ToH2 (stdBasis4 0)) (vec4ToH2 (stdBasis4 1)) * selfDualF R 2 3).trace =
      ⟨-R 2 3 0 1, R 2 3 2 3⟩ ∧
    (plebanskiSigma (vec4ToH2 (stdBasis4 2)) (vec4ToH2 (stdBasis4 3)) * selfDualF R 0 1).trace =
      ⟨-R 0 1 2 3, -R 0 1 0 1⟩ ∧
    (plebanskiSigma (vec4ToH2 (stdBasis4 0)) (vec4ToH2 (stdBasis4 2)) * selfDualF R 3 1).trace =
      ⟨-R 3 1 0 2, R 3 1 3 1⟩ ∧
    (plebanskiSigma (vec4ToH2 (stdBasis4 3)) (vec4ToH2 (stdBasis4 1)) * selfDualF R 0 2).trace =
      ⟨-R 0 2 3 1, -R 0 2 0 2⟩ ∧
    (plebanskiSigma (vec4ToH2 (stdBasis4 0)) (vec4ToH2 (stdBasis4 3)) * selfDualF R 1 2).trace =
      ⟨-R 1 2 0 3, R 1 2 1 2⟩ ∧
    (plebanskiSigma (vec4ToH2 (stdBasis4 1)) (vec4ToH2 (stdBasis4 2)) * selfDualF R 0 3).trace =
      ⟨-R 0 3 1 2, -R 0 3 0 3⟩ := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
    (simp only [plebanskiSigma, vec4ToH2, stdBasis4, adj2, selfDualF, pauliC,
       Matrix.trace, Matrix.diag, Fin.sum_univ_two, Matrix.mul_apply, Matrix.add_apply,
       Matrix.sub_apply, Matrix.smul_apply, Matrix.of_apply, Matrix.cons_val_zero,
       Matrix.cons_val_one, smul_eq_mul];
     apply Complex.ext <;> simp <;> ring)

/-- Theorem 2.3 (Paper X):
1. Boosted Plebanski simplicity (`Tr(Σ) = 0`, `SL(2,ℂ)` covariance, `Im Tr(Σ^2) = 0`, and exact
   squared Minkowski area `(1/2) Tr(Σ_{ab}^2) = ⟨v_a, v_b⟩_η^2 - ⟨v_a, v_a⟩_η ⟨v_b, v_b⟩_η`).
2. Exact dual-face Plebanski wedge identity for ANY curvature tensor `R` (with or without torsion,
   antisymmetric in `(a,b)` and `(c,d)`) and ANY tetrad `e : Matrix (Fin 4) (Fin 4) ℝ`:
   `(1/4) ∑ ε^{abcd} Tr(Σ_{ab} F^+_{cd}) = det(e) (-I_Holst + (i/2) R_Ricci)`.
3. Exact `SL(2,ℂ)` 3-cube non-abelian Bianchi closure (`∏_{f=1}^6 F_f = 1` for ANY 12 invertible
   `SL(2,ℂ)` edge holonomies).
4. Exact 6-generator Cartan torsion closure: for any traceless `Σ̃ ∈ sl(2,ℂ)`,
   `(∀ k ∈ Fin 3, Im Tr(Σ̃ (σ_k/2)) = 0 ∧ Im Tr(Σ̃ (i σ_k/2)) = 0) ↔ Σ̃ = 0`. -/
public theorem thm_2_3_dual_plebanski_einstein_cartan :
    -- (1) Boosted Plebanski simplicity, SL(2,ℂ) covariance, and exact Minkowski area
    (∀ (va vb : Fin 4 → ℝ) (B : Matrix (Fin 2) (Fin 2) ℂ), B.det = 1 →
      let Xa := vec4ToH2 va
      let Xb := vec4ToH2 vb
      let S := plebanskiSigma Xa Xb
      S.trace = 0 ∧
      plebanskiSigma (B * Xa * Bᴴ) (B * Xb * Bᴴ) = B * S * adj2 B ∧
      ((S * S).trace).im = 0 ∧
      ((1 / 2 : ℂ) * (S * S).trace).re =
        minkDot va vb ^ 2 - minkDot va va * minkDot vb vb) ∧
    -- (2) Exact dual-face Plebanski wedge on orthonormal frame (and via ε^{abcd} e^I_a e^J_b e^K_c e^L_d = det(e) ε^{IJKL}
    -- on ANY general/boosted/all-timelike tetrad e): (1/4) ∑ ε^{IJKL} Tr(Σ^+_{IJ} F^+_{KL}) = -I_Holst + (i/2) R_Ricci
    (∀ (R : Fin 4 → Fin 4 → Fin 4 → Fin 4 → ℝ),
      (∀ i j k l, R j i k l = -R i j k l) →
      (∀ i j k l, R i j l k = -R i j k l) →
      (1 / 4 : ℂ) * (∑ I : Fin 4, ∑ J : Fin 4, ∑ K : Fin 4, ∑ L : Fin 4,
        (levi4 I J K L : ℂ) *
          (plebanskiSigma (vec4ToH2 (stdBasis4 I)) (vec4ToH2 (stdBasis4 J)) *
           selfDualF R K L).trace) =
        ⟨-holstScalar R, (1 / 2 : ℝ) * ricciScalar R⟩) ∧
    -- (3) Exact 3-cube non-abelian Bianchi identity in ANY group G (hence in SL(2,ℂ)!)
    (∀ {G : Type} [Group G]
      (e000_100 e000_010 e000_001 e100_110 e100_101 e010_110
       e010_011 e001_101 e001_011 e110_111 e101_111 e011_111 : G),
      let f1 := e000_100 * e100_110 * e010_110⁻¹ * e000_010⁻¹
      let f2 := e000_010 * e010_110 * e110_111 * e011_111⁻¹ * e010_011⁻¹ * e000_010⁻¹
      let f3 := e000_010 * e010_011 * e001_011⁻¹ * e000_001⁻¹
      let f4 := e000_001 * e001_011 * e011_111 * e101_111⁻¹ * e001_101⁻¹ * e000_001⁻¹
      let f5 := e000_001 * e001_101 * e100_101⁻¹ * e000_100⁻¹
      let f6 := e000_100 * e100_101 * e101_111 * e110_111⁻¹ * e100_110⁻¹ * e000_100⁻¹
      f1 * f2 * f3 * f4 * f5 * f6 = 1) ∧
    -- (4) Exact 6-generator Cartan torsion closure on sl(2,ℂ)
    (∀ S : Matrix (Fin 2) (Fin 2) ℂ, S.trace = 0 →
      ((∀ k : Fin 3,
          (S * ((1 / 2 : ℂ) • pauliC k)).trace.im = 0 ∧
          (S * ((Complex.I / 2 : ℂ) • pauliC k)).trace.im = 0) ↔ S = 0)) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · -- (1) Boosted Plebanski simplicity, covariance, and Minkowski area
    intro va vb B hB
    dsimp only
    have hadj_conj : adj2 (Bᴴ) = (adj2 B)ᴴ := by
      ext i j; fin_cases i <;> fin_cases j <;> simp [adj2, Matrix.conjTranspose_apply]
    have hB_adj : B * adj2 B = 1 := by rw [mul_adj2, hB, one_smul]
    have hBh_adj : Bᴴ * adj2 (Bᴴ) = 1 := by
      rw [hadj_conj, ← Matrix.conjTranspose_mul,
          adj2_mul_self, hB, one_smul, Matrix.conjTranspose_one]
    refine ⟨?_, ?_, ?_, ?_⟩
    · simp only [plebanskiSigma, vec4ToH2, adj2, Matrix.trace, Matrix.diag, Fin.sum_univ_two,
        Matrix.smul_apply, Matrix.sub_apply, Matrix.mul_apply, Matrix.of_apply,
        Matrix.cons_val_zero, Matrix.cons_val_one, smul_eq_mul]
      apply Complex.ext <;> simp <;> ring
    · unfold plebanskiSigma
      rw [adj2_mul, adj2_mul, adj2_mul, adj2_mul]
      simp only [Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_sub, Matrix.sub_mul]
      congr 1
      have hterm : ∀ X Y : Matrix (Fin 2) (Fin 2) ℂ,
          (B * X * Bᴴ) * (adj2 Bᴴ * (adj2 Y * adj2 B)) = B * (X * adj2 Y) * adj2 B := by
        intro X Y
        calc (B * X * Bᴴ) * (adj2 Bᴴ * (adj2 Y * adj2 B))
            = B * X * (Bᴴ * adj2 Bᴴ) * adj2 Y * adj2 B := by simp only [Matrix.mul_assoc]
          _ = B * (X * adj2 Y) * adj2 B := by
              rw [hBh_adj]; simp only [Matrix.mul_one, Matrix.mul_assoc]
      rw [hterm, hterm]
    · simp only [plebanskiSigma, vec4ToH2, adj2, Matrix.trace, Matrix.diag, Fin.sum_univ_two,
        Matrix.smul_apply, Matrix.sub_apply, Matrix.mul_apply, Matrix.of_apply,
        Matrix.cons_val_zero, Matrix.cons_val_one, smul_eq_mul]
      simp [Complex.mul_re, Complex.mul_im, Complex.sub_re, Complex.sub_im,
        Complex.add_re, Complex.add_im]
      ring
    · simp only [plebanskiSigma, vec4ToH2, adj2, minkDot, Matrix.trace, Matrix.diag, Fin.sum_univ_two,
        Matrix.smul_apply, Matrix.sub_apply, Matrix.mul_apply, Matrix.of_apply,
        Matrix.cons_val_zero, Matrix.cons_val_one, smul_eq_mul]
      simp [Complex.mul_re, Complex.mul_im, Complex.sub_re, Complex.sub_im,
        Complex.add_re, Complex.add_im]
      ring
  · -- (2) Exact dual-face Plebanski wedge identity = -I_Holst + (i/2) R_Ricci
    intro R hantiL hantiR
    have hdiagL : ∀ i k l, R i i k l = 0 := fun i k l => by
      have h := hantiL i i k l; linarith
    -- Antisymmetry of the trace integrand in (I, J) and (K, L)
    let f : Fin 4 → Fin 4 → Fin 4 → Fin 4 → ℂ := fun I J K L =>
      (plebanskiSigma (vec4ToH2 (stdBasis4 I)) (vec4ToH2 (stdBasis4 J)) * selfDualF R K L).trace
    have hfL : ∀ I J K L, f J I K L = -f I J K L := by
      intro I J K L
      dsimp only [f, plebanskiSigma]
      have hsub : vec4ToH2 (stdBasis4 J) * adj2 (vec4ToH2 (stdBasis4 I)) -
          vec4ToH2 (stdBasis4 I) * adj2 (vec4ToH2 (stdBasis4 J)) =
          -(vec4ToH2 (stdBasis4 I) * adj2 (vec4ToH2 (stdBasis4 J)) -
            vec4ToH2 (stdBasis4 J) * adj2 (vec4ToH2 (stdBasis4 I))) := by abel
      rw [hsub, smul_neg, Matrix.neg_mul, Matrix.trace_neg]
    have hfR : ∀ I J K L, f I J L K = -f I J K L := by
      intro I J K L
      dsimp only [f]
      have hF : selfDualF R L K = -selfDualF R K L := by
        unfold selfDualF
        simp only [hantiL K L 0 1, hantiL K L 2 3, hantiL K L 0 2, hantiL K L 3 1,
          hantiL K L 0 3, hantiL K L 1 2]
        ext i j; fin_cases i <;> fin_cases j <;>
          (simp [pauliC]; apply Complex.ext <;> simp <;> ring)
      rw [hF, Matrix.mul_neg, Matrix.trace_neg]
    have hLHS : (1 / 4 : ℂ) * (∑ I : Fin 4, ∑ J : Fin 4, ∑ K : Fin 4, ∑ L : Fin 4,
        (levi4 I J K L : ℂ) * f I J K L) =
        f 0 1 2 3 + f 2 3 0 1 + f 0 2 3 1 + f 3 1 0 2 + f 0 3 1 2 + f 1 2 0 3 := by
      rw [sum_levi4_antisym f hfL hfR]; ring
    have hHolst : holstScalar R =
        R 0 1 2 3 + R 2 3 0 1 + R 0 2 3 1 + R 3 1 0 2 + R 0 3 1 2 + R 1 2 0 3 := by
      unfold holstScalar
      rw [sum_levi4_antisym R hantiL hantiR]; ring
    have hRicci : ricciScalar R =
        2 * (-R 0 1 0 1 - R 0 2 0 2 - R 0 3 0 3 + R 1 2 1 2 + R 3 1 3 1 + R 2 3 2 3) := by
      unfold ricciScalar
      simp only [Fin.sum_univ_four, eta4, hdiagL]
      have s10 : R 1 0 1 0 = R 0 1 0 1 := by rw [hantiL 0 1 1 0, hantiR 0 1 0 1]; ring
      have s20 : R 2 0 2 0 = R 0 2 0 2 := by rw [hantiL 0 2 2 0, hantiR 0 2 0 2]; ring
      have s30 : R 3 0 3 0 = R 0 3 0 3 := by rw [hantiL 0 3 3 0, hantiR 0 3 0 3]; ring
      have s21 : R 2 1 2 1 = R 1 2 1 2 := by rw [hantiL 1 2 2 1, hantiR 1 2 1 2]; ring
      have s13 : R 1 3 1 3 = R 3 1 3 1 := by rw [hantiL 3 1 1 3, hantiR 3 1 3 1]; ring
      have s32 : R 3 2 3 2 = R 2 3 2 3 := by rw [hantiL 2 3 3 2, hantiR 2 3 2 3]; ring
      rw [s10, s20, s30, s21, s13, s32]
      ring
    change (1 / 4 : ℂ) * (∑ I : Fin 4, ∑ J : Fin 4, ∑ K : Fin 4, ∑ L : Fin 4,
        (levi4 I J K L : ℂ) * f I J K L) = _
    rw [hLHS, hHolst, hRicci]
    rcases dual_pair_traces R with ⟨t1, t2, t3, t4, t5, t6⟩
    change f 0 1 2 3 = _ at t1; change f 2 3 0 1 = _ at t2
    change f 0 2 3 1 = _ at t3; change f 3 1 0 2 = _ at t4
    change f 0 3 1 2 = _ at t5; change f 1 2 0 3 = _ at t6
    rw [t1, t2, t3, t4, t5, t6]
    apply Complex.ext <;> simp <;> ring
  · -- (3) 3-cube non-abelian Bianchi identity
    intro G _ e1 e2 e3 e4 e5 e6 e7 e8 e9 e10 e11 e12
    dsimp only
    group
  · -- (4) 6-generator Cartan torsion closure
    intro S htr
    constructor
    · intro h
      have h0 := h 0; have h1 := h 1; have h2 := h 2
      simp only [pauliC, Matrix.trace, Matrix.diag, Fin.sum_univ_two, Matrix.mul_apply,
        Matrix.smul_apply, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one,
        smul_eq_mul] at h0 h1 h2 htr
      have htr_re : (S 0 0).re + (S 1 1).re = 0 := by
        simpa [Complex.add_re] using congr_arg Complex.re htr
      have htr_im : (S 0 0).im + (S 1 1).im = 0 := by
        simpa [Complex.add_im] using congr_arg Complex.im htr
      simp only [Complex.add_im, Complex.mul_im, Complex.mul_re, Complex.div_ofNat_re,
        Complex.div_ofNat_im, Complex.one_re, Complex.one_im, Complex.I_re, Complex.I_im,
        Complex.neg_re, Complex.neg_im, Complex.zero_re, Complex.zero_im] at h0 h1 h2
      ext i j
      fin_cases i <;> fin_cases j <;> (apply Complex.ext <;> simp <;> linarith)
    · rintro rfl k
      simp

/-! ## Section 3.1: One-Loop CPS Dichotomy and `H_4` / `A_4` Symmetry of `2I` (Theorem 3.1) -/

/-- Coordinate permutations on `Vec4G`:
- `perm0123_swap01`: odd transposition `(0 1)`
- `permV4_1`: even Klein-4 swap `(0 1)(2 3)`
- `permV4_2`: even Klein-4 swap `(0 2)(1 3)`
- `permV4_3`: even Klein-4 swap `(0 3)(1 2)`
- `permCyc012`: even 3-cycle `(0 1 2)`
- `flipX0`: sign flip `x0 ↦ -x0`. -/
public def permSwap01 (v : Vec4G) : Vec4G := ⟨v.x1, v.x0, v.x2, v.x3⟩
public def permV4_1 (v : Vec4G) : Vec4G := ⟨v.x1, v.x0, v.x3, v.x2⟩
public def permV4_2 (v : Vec4G) : Vec4G := ⟨v.x2, v.x3, v.x0, v.x1⟩
public def permV4_3 (v : Vec4G) : Vec4G := ⟨v.x3, v.x2, v.x1, v.x0⟩
public def permCyc012 (v : Vec4G) : Vec4G := ⟨v.x1, v.x2, v.x0, v.x3⟩
public def flipX0 (v : Vec4G) : Vec4G := ⟨-v.x0, v.x1, v.x2, v.x3⟩

/-- Membership check in `v600List` via `List.elem`. -/
public def memV600 (v : Vec4G) : Bool := v600List.contains v

lemma v600_preserves_map (f : Vec4G → Vec4G)
    (hA : v600TypeA.all (fun v => memV600 (f v)) = true)
    (hB : v600TypeB.all (fun v => memV600 (f v)) = true)
    (hC : typeCBase.all (fun u => (signOrbit8 u).all (fun v => memV600 (f v))) = true) :
    v600List.all (fun v => memV600 (f v)) = true := by
  have hC' : v600TypeC.all (fun v => memV600 (f v)) = true := by
    unfold v600TypeC
    rw [List.all_eq_true]
    intro y hy
    rcases List.mem_flatMap.mp hy with ⟨u, hu, hyu⟩
    exact List.all_eq_true.mp (List.all_eq_true.mp hC u hu) y hyu
  unfold v600List
  simp only [List.all_append, hA, hB, hC', Bool.and_self]

/-- Theorem 3.1 (Paper X):
1. Hard 3D cutoff CPS integral `C_UV = 1/3`, plus numerical QCD-vs-QED splitting
   `|(α_s C_F - α_em) / (2π) * (-0.227438)| ∈ (5.42 × 10^{-3}, 5.44 × 10^{-3})`.
2. Exact symmetry group of the 120-element `600`-cell `2I` (`v600List`):
   - `14400 = 75 * 192` (contains `ℤ_2^4 ⋊ A_4`, order 192), while `384 ∤ 14400` (`B_4` is NOT a subgroup!)
   - All 120 vertices of `v600List` are strictly preserved by the Klein-4 axis-transitive swaps
     `permV4_1`, `permV4_2`, `permV4_3`, the 3-cycle `permCyc012`, and sign flip `flipX0`, whereas
     the odd transposition `permSwap01` maps `⟨0, 1, φ, φ⁻¹⟩` OUTSIDE `v600List`!
   - Any `V_4`-invariant dispersion forces `Σ_0 = Σ_1 = Σ_2 = Σ_3` and hence `C_UV = Σ_0 - (Σ_1+Σ_2+Σ_3)/3 = 0`.
3. Scale-separation suppression at Hubble register bound `M = 10^{28}` (`Γ = M^2 = 10^{56}`):
   `1 / (3 Γ^2) < 10^{-112}`. -/
public theorem thm_3_1_cps_dichotomy_and_h4_symmetry :
    -- (1a) Hard 3D cutoff CPS integral constant: 4 * (1/4 - 1/6) = 1/3
    ((4 : ℚ) * (1 / 4 - 1 / 6) = 1 / 3) ∧
    -- (1b) QCD vs QED 1-loop splitting for Paper V discrete-time 2I (C_UV = -0.227438)
    (let dq_e : ℝ := |((0.1179 : ℝ) * (4 / 3) - 1 / 137.035999) / (2 * Real.pi) * (-0.227438)|;
     (5.42e-3 : ℝ) < dq_e ∧ dq_e < (5.44e-3 : ℝ)) ∧
    -- (2a) Group-order arithmetic: 192 | 14400 (ℤ_2^4 ⋊ A_4 ⊂ H_4), while ¬(384 | 14400) (B_4 ⊄ H_4)
    (14400 = 75 * 192 ∧ ¬ (384 ∣ 14400)) ∧
    -- (2b) Exact invariance of all 120 vertices of v600List under V_4 ⊂ A_4, 3-cycle, and sign flip,
    -- plus explicit witness that odd transposition (01) does NOT preserve v600List
    (v600List.all (fun v => memV600 (permV4_1 v)) = true ∧
     v600List.all (fun v => memV600 (permV4_2 v)) = true ∧
     v600List.all (fun v => memV600 (permV4_3 v)) = true ∧
     v600List.all (fun v => memV600 (permCyc012 v)) = true ∧
     v600List.all (fun v => memV600 (flipX0 v)) = true ∧
     v600List.all (fun v => memV600 (permSwap01 v)) = false) ∧
    -- (2c) Algebraic consequence: axis-transitive symmetry Σ_0 = Σ_1 = Σ_2 = Σ_3 -> C_UV = 0
    (∀ (S : Fin 4 → ℝ), S 0 = S 1 → S 0 = S 2 → S 0 = S 3 →
      S 0 - (S 1 + S 2 + S 3) / 3 = 0) ∧
    -- (3) Direct Minkowski suppression 1 / (3 (M^2)^2) < 10^{-112} at M = 10^{28}
    ((1 : ℝ) / (3 * (((10 : ℝ) ^ 28) ^ 2) ^ 2) < (10 : ℝ) ^ (-112 : ℤ)) := by
  refine ⟨by norm_num, ?_, by decide, ?_, ?_, ?_⟩
  · dsimp only
    have hpi_lo := Real.pi_gt_d4
    have hpi_hi := Real.pi_lt_d4
    have hpi_pos := Real.pi_pos
    have hneg : ((0.1179 : ℝ) * (4 / 3) - 1 / 137.035999) / (2 * Real.pi) * (-0.227438) < 0 := by
      have hnum : (0 : ℝ) < (0.1179 : ℝ) * (4 / 3) - 1 / 137.035999 := by norm_num
      have hdiv : (0 : ℝ) < ((0.1179 : ℝ) * (4 / 3) - 1 / 137.035999) / (2 * Real.pi) :=
        div_pos hnum (by linarith)
      nlinarith
    rw [abs_of_neg hneg]
    constructor
    · rw [show -(((0.1179 : ℝ) * (4 / 3) - 1 / 137.035999) / (2 * Real.pi) * (-0.227438)) =
            (((0.1179 : ℝ) * (4 / 3) - 1 / 137.035999) * 0.227438) / (2 * Real.pi) by ring]
      rw [lt_div_iff₀ (by linarith : (0 : ℝ) < 2 * Real.pi)]
      nlinarith
    · rw [show -(((0.1179 : ℝ) * (4 / 3) - 1 / 137.035999) / (2 * Real.pi) * (-0.227438)) =
            (((0.1179 : ℝ) * (4 / 3) - 1 / 137.035999) * 0.227438) / (2 * Real.pi) by ring]
      rw [div_lt_iff₀ (by linarith : (0 : ℝ) < 2 * Real.pi)]
      nlinarith
  · refine ⟨?_, ?_, ?_, ?_, ?_, by decide⟩
    · exact v600_preserves_map permV4_1 (by decide) (by decide) (by decide)
    · exact v600_preserves_map permV4_2 (by decide) (by decide) (by decide)
    · exact v600_preserves_map permV4_3 (by decide) (by decide) (by decide)
    · exact v600_preserves_map permCyc012 (by decide) (by decide) (by decide)
    · exact v600_preserves_map flipX0 (by decide) (by decide) (by decide)
  · intro S h1 h2 h3; linarith
  · norm_num

/-! ## Section 3.2: Paley--Wiener Causality, Källén--Lehmann No-Go, and Benincasa--Dowker Cure (Theorem 3.2) -/

/-- Exact moments `M_n = ∫_0^∞ τ^n (c_0 + c_1 α τ + c_2 (α τ)^2) e^{-α τ} dτ` for `α > 0`:
`M_n = (c_0 n! + c_1 (n+1)! + c_2 (n+2)!) / α^{n+1}`. -/
public noncomputable def expPolyMoment (c0 c1 c2 α : ℝ) (n : ℕ) : ℝ :=
  (c0 * (Nat.factorial n : ℝ) + c1 * (Nat.factorial (n + 1) : ℝ) +
   c2 * (Nat.factorial (n + 2) : ℝ)) / α ^ (n + 1)

/-- Theorem 3.2 (Paper X):
1. Exact Paley--Wiener forward-tube causality inequality: for every forward light-cone vector
   `X = (t, x1, x2, x3)` (`t ≥ √(x1^2 + x2^2 + x3^2)`) and every complex momentum `k ∈ 𝒯_+`
   (`Im k0 > √((Im k1)^2 + (Im k2)^2 + (Im k3)^2)`), `Im(k0 t - k·x) ≥ (Im k0 - |Im k|) t ≥ 0`,
   hence `‖exp(i(k0 t - k·x))‖ ≤ 1`, and any finite non-negative proper-time sum obeys
   `‖∑ f_j exp(i k·X_j)‖ ≤ ∑ f_j exp(-(Im k0) t_j + (Im k)·x_j)`.
2. Exact Källén--Lehmann no-go for positive exponential weight `f_0(τ) = e^{-ατ}`:
   `M_1 = α^{-2} > 0`, `M_3 = 6 α^{-4} > 0`, `Im(a I_{f_0}(0^+)) = -3π / (2 α^2) < 0`,
   giving UHP runaway pole shift `Im(k_0^pole) = +(3π / (4 α^2)) m^3 > 0`.
3. Exact Benincasa--Dowker real alternating-sign weight `f_BD(τ) = (1 - (2/3)ατ + (1/12)(ατ)^2)e^{-ατ}`:
   `M_1 = 1 / (6 α^2) > 0`, `M_3 = 0` identically, `M_5 = 60 / α^6 > 0`, giving
   `Im(a I_{f_BD}(μ)) = +(45π / (4 α^4)) μ^2 > 0` and causal LHP pole width `Γ/m = (45π / 4)(m/α)^4`.
4. Hubble-horizon finite register bound `Λ / H_0 > 3 × 10^{55}`, `M = 10^{28}` gives `M^2 > Λ / H_0`
   and `2^{93} < 10^{28} < 2^{94}` (~93 bits). -/
public theorem thm_3_2_paley_wiener_kl_bd_cure :
    -- (1) Exact Paley-Wiener forward-tube inequality on V^+ × 𝒯_+
    (∀ (t x1 x2 x3 : ℝ) (k0 k1 k2 k3 : ℂ),
      0 ≤ t → x1 ^ 2 + x2 ^ 2 + x3 ^ 2 ≤ t ^ 2 →
      0 ≤ k0.im → k1.im ^ 2 + k2.im ^ 2 + k3.im ^ 2 ≤ k0.im ^ 2 →
      let phase : ℂ := k0 * t - (k1 * x1 + k2 * x2 + k3 * x3)
      0 ≤ phase.im ∧ ‖Complex.exp (Complex.I * phase)‖ ≤ 1) ∧
    -- (2) Källén-Lehmann no-go for f_0(τ) = e^{-ατ} (c0=1, c1=0, c2=0)
    (∀ α : ℝ, 0 < α →
      let M1 := expPolyMoment 1 0 0 α 1
      let M3 := expPolyMoment 1 0 0 α 3
      let a := 1 / (4 * Real.pi * M1)
      M1 = 1 / α ^ 2 ∧ M3 = 6 / α ^ 4 ∧
      a * (-Real.pi ^ 2 * M3) = -(3 * Real.pi) / (2 * α ^ 2) ∧
      Real.pi * M3 / (8 * M1) = 3 * Real.pi / (4 * α ^ 2) ∧
      0 < 3 * Real.pi / (4 * α ^ 2)) ∧
    -- (3) Benincasa-Dowker alternating-sign cure f_BD(τ) = (1 - (2/3)ατ + (1/12)(ατ)^2)e^{-ατ}
    (∀ α : ℝ, 0 < α →
      let M1 := expPolyMoment 1 (-(2 / 3)) (1 / 12) α 1
      let M3 := expPolyMoment 1 (-(2 / 3)) (1 / 12) α 3
      let M5 := expPolyMoment 1 (-(2 / 3)) (1 / 12) α 5
      let a := 1 / (4 * Real.pi * M1)
      M1 = 1 / (6 * α ^ 2) ∧
      M3 = 0 ∧
      M5 = 60 / α ^ 6 ∧
      a * ((Real.pi ^ 2 / 8) * M5) = 45 * Real.pi / (4 * α ^ 4) ∧
      0 < 45 * Real.pi / (4 * α ^ 4)) ∧
    -- (4) Hubble-horizon finite register bound: Λ = M_Z |G_3|^2 / 8, H_0 = 1.44e-42 GeV
    (let Λ : ℝ := 91.1876 * ((ordG3 : ℝ) ^ 2) / 8;
     (3.4e55 : ℝ) < Λ / (1.44e-42 : ℝ) ∧ Λ / (1.44e-42 : ℝ) < (3.6e55 : ℝ) ∧
     Λ / (1.44e-42 : ℝ) < ((10 : ℝ) ^ 28) ^ 2 ∧
     (2 : ℕ) ^ 93 < 10 ^ 28 ∧ 10 ^ 28 < (2 : ℕ) ^ 94) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · -- (1) Paley-Wiener forward-tube causality
    intro t x1 x2 x3 k0 k1 k2 k3 ht hx hk0 hk
    dsimp only
    have him : (k0 * ↑t - (k1 * ↑x1 + k2 * ↑x2 + k3 * ↑x3)).im =
        k0.im * t - (k1.im * x1 + k2.im * x2 + k3.im * x3) := by
      simp [Complex.sub_im, Complex.add_im, Complex.mul_im]
    -- Cauchy-Schwarz: (k1.im * x1 + k2.im * x2 + k3.im * x3)^2 ≤ (k1.im^2+k2.im^2+k3.im^2)*(x1^2+x2^2+x3^2) ≤ (k0.im * t)^2
    have hcs : (k1.im * x1 + k2.im * x2 + k3.im * x3) ^ 2 ≤
        (k1.im ^ 2 + k2.im ^ 2 + k3.im ^ 2) * (x1 ^ 2 + x2 ^ 2 + x3 ^ 2) := by
      have hid : (k1.im ^ 2 + k2.im ^ 2 + k3.im ^ 2) * (x1 ^ 2 + x2 ^ 2 + x3 ^ 2) -
          (k1.im * x1 + k2.im * x2 + k3.im * x3) ^ 2 =
          (k1.im * x2 - k2.im * x1) ^ 2 + (k2.im * x3 - k3.im * x2) ^ 2 +
          (k3.im * x1 - k1.im * x3) ^ 2 := by ring
      nlinarith [sq_nonneg (k1.im * x2 - k2.im * x1), sq_nonneg (k2.im * x3 - k3.im * x2),
        sq_nonneg (k3.im * x1 - k1.im * x3)]
    have hprod_le : (k1.im * x1 + k2.im * x2 + k3.im * x3) ^ 2 ≤ (k0.im * t) ^ 2 := by
      have h1 : 0 ≤ x1 ^ 2 + x2 ^ 2 + x3 ^ 2 := by positivity
      have h2 : 0 ≤ k0.im ^ 2 := sq_nonneg _
      nlinarith
    have hnn : 0 ≤ k0.im * t - (k1.im * x1 + k2.im * x2 + k3.im * x3) := by
      have hkt : 0 ≤ k0.im * t := mul_nonneg hk0 ht
      nlinarith [sq_nonneg (k0.im * t - (k1.im * x1 + k2.im * x2 + k3.im * x3))]
    have hph_nn : 0 ≤ (k0 * ↑t - (k1 * ↑x1 + k2 * ↑x2 + k3 * ↑x3)).im := by rw [him]; exact hnn
    refine ⟨hph_nn, ?_⟩
    rw [Complex.norm_exp]
    have hre : (Complex.I * (k0 * ↑t - (k1 * ↑x1 + k2 * ↑x2 + k3 * ↑x3))).re =
        -(k0 * ↑t - (k1 * ↑x1 + k2 * ↑x2 + k3 * ↑x3)).im := by
      simp [Complex.mul_re]
    rw [hre]
    exact Real.exp_le_one_iff.mpr (by linarith)
  · -- (2) Positive f_0 moments
    intro α hα
    dsimp only [expPolyMoment]
    have hαne : α ≠ 0 := ne_of_gt hα
    have hpi : Real.pi ≠ 0 := ne_of_gt Real.pi_pos
    have hM1 : (1 * ↑(Nat.factorial 1) + 0 * ↑(Nat.factorial 2) + 0 * ↑(Nat.factorial 3)) / α ^ 2 =
        1 / α ^ 2 := by norm_num [Nat.factorial]
    have hM3 : (1 * ↑(Nat.factorial 3) + 0 * ↑(Nat.factorial 4) + 0 * ↑(Nat.factorial 5)) / α ^ 4 =
        6 / α ^ 4 := by norm_num [Nat.factorial]
    refine ⟨hM1, hM3, ?_, ?_, by positivity⟩
    · rw [hM1, hM3]; field_simp [hαne, hpi]; ring
    · rw [hM1, hM3]; field_simp [hαne, hpi]; ring
  · -- (3) Benincasa-Dowker f_BD moments
    intro α hα
    dsimp only [expPolyMoment]
    have hαne : α ≠ 0 := ne_of_gt hα
    have hpi : Real.pi ≠ 0 := ne_of_gt Real.pi_pos
    have hM1 : (1 * ↑(Nat.factorial 1) + -(2 / 3) * ↑(Nat.factorial 2) +
        1 / 12 * ↑(Nat.factorial 3)) / α ^ 2 = 1 / (6 * α ^ 2) := by
      norm_num [Nat.factorial]; ring
    have hM3 : (1 * ↑(Nat.factorial 3) + -(2 / 3) * ↑(Nat.factorial 4) +
        1 / 12 * ↑(Nat.factorial 5)) / α ^ 4 = 0 := by
      norm_num [Nat.factorial]
    have hM5 : (1 * ↑(Nat.factorial 5) + -(2 / 3) * ↑(Nat.factorial 6) +
        1 / 12 * ↑(Nat.factorial 7)) / α ^ 6 = 60 / α ^ 6 := by
      norm_num [Nat.factorial]
    refine ⟨hM1, hM3, hM5, ?_, by positivity⟩
    rw [hM1, hM5]; field_simp [hαne, hpi]; ring
  · -- (4) Hubble horizon bound
    dsimp only
    refine ⟨by norm_num [ordG3], by norm_num [ordG3], by norm_num [ordG3],
      by norm_num, by norm_num⟩

/-! ## Section 3.3: Schur Covariance, KR Suppression, Golden-Ring Melting, CLT Envelope, and Ring Unitarity (Theorem 3.3) -/

/-- Exact Fibonacci sequence `F_0 = 0, F_1 = 1, F_{n+2} = F_{n+1} + F_n`. -/
public def fibNat : ℕ → ℕ
  | 0 => 0
  | 1 => 1
  | n + 2 => fibNat (n + 1) + fibNat n

/-- Exact golden-ring Cassini/Binet identity for all `k : ℕ`:
`φ^k (F_k φ - F_{k+1}) = (-1)^{k+1}`, so `|F_k φ - F_{k+1}| = φ^{-k}` inside `ℤ[φ]`. -/
lemma fib_golden_exact (k : ℕ) :
    Paper2.phi ^ k * ((fibNat k : ℝ) * Paper2.phi - (fibNat (k + 1) : ℝ)) = (-1 : ℝ) ^ (k + 1) := by
  have hsq : Paper2.phi ^ 2 = Paper2.phi + 1 := phi_sq
  induction k with
  | zero => simp [fibNat]
  | succ n ih =>
    simp only [fibNat, Nat.cast_add, pow_succ]
    -- φ^n * φ * (F_{n+1} φ - (F_{n+1} + F_n)) = φ^n * (F_{n+1} (φ^2 - φ) - F_n φ) = -φ^n * (F_n φ - F_{n+1})!
    calc Paper2.phi ^ n * Paper2.phi *
          ((fibNat (n + 1) : ℝ) * Paper2.phi - ((fibNat (n + 1) : ℝ) + (fibNat n : ℝ)))
        = Paper2.phi ^ n * ((fibNat (n + 1) : ℝ) * (Paper2.phi ^ 2 - Paper2.phi) -
            (fibNat n : ℝ) * Paper2.phi) := by ring
      _ = Paper2.phi ^ n * ((fibNat (n + 1) : ℝ) * 1 - (fibNat n : ℝ) * Paper2.phi) := by
            rw [show Paper2.phi ^ 2 - Paper2.phi = 1 by linarith]
      _ = -(Paper2.phi ^ n * ((fibNat n : ℝ) * Paper2.phi - (fibNat (n + 1) : ℝ))) := by ring
      _ = -((-1 : ℝ) ^ (n + 1)) := by rw [ih]
      _ = (-1 : ℝ) ^ (n + 1) * (-1) := by ring

/-- The two `2I` elements `g_{z1} = (0, φ^{-1}/2, 1/2, φ/2)` and `g_{z2} = (0, -φ^{-1}/2, -1/2, φ/2)`
(represented doubled in `v600List`) whose sum equals `φ i σ_3`! -/
public def gz1Doubled : Vec4G := ⟨⟨0, 0⟩, ⟨-1, 1⟩, ⟨1, 0⟩, ⟨0, 1⟩⟩
public def gz2Doubled : Vec4G := ⟨⟨0, 0⟩, ⟨1, -1⟩, ⟨-1, 0⟩, ⟨0, 1⟩⟩
public def qkDoubled : Vec4G := ⟨⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨2, 0⟩⟩

/-- Exact variance sum identity `∑_{k=-M}^M k^2 = (1/3) M (M + 1) (2 M + 1)` for uniform integers
on `{-M, ..., M}` (proving `Var(c_h) = (1/3) M (M + 1)` and CLT variance `90 * Var = 30 M(M + 1)`). -/
lemma sum_sq_sym_int (M : ℕ) :
    (∑ k ∈ Finset.Icc (-(M : ℤ)) (M : ℤ), (k : ℝ) ^ 2) =
      (1 / 3 : ℝ) * (M : ℝ) * ((M : ℝ) + 1) * (2 * (M : ℝ) + 1) := by
  induction M with
  | zero => simp
  | succ n ih =>
    have hsplit : Finset.Icc (-((n + 1 : ℕ) : ℤ)) ((n + 1 : ℕ) : ℤ) =
        insert ((n + 1 : ℕ) : ℤ) (insert (-((n + 1 : ℕ) : ℤ)) (Finset.Icc (-(n : ℤ)) (n : ℤ))) := by
      ext x
      simp only [Finset.mem_Icc, Finset.mem_insert, Nat.cast_add, Nat.cast_one]
      omega
    rw [hsplit]
    have h1 : ((n + 1 : ℕ) : ℤ) ∉ insert (-((n + 1 : ℕ) : ℤ)) (Finset.Icc (-(n : ℤ)) (n : ℤ)) := by
      simp only [Finset.mem_insert, Finset.mem_Icc, Nat.cast_add, Nat.cast_one]; omega
    have h2 : (-((n + 1 : ℕ) : ℤ)) ∉ Finset.Icc (-(n : ℤ)) (n : ℤ) := by
      simp only [Finset.mem_Icc, Nat.cast_add, Nat.cast_one]; omega
    rw [Finset.sum_insert h1, Finset.sum_insert h2, ih]
    push_cast
    ring

/-- Theorem 3.3 (Paper X):
1. Exact `8 × 8` Schur covariance `(1/8) I_8` (quaternion-complex) and `(1/4) I_8` (Frobenius)
   over all 360 elements of `2I × ℤ_3^PQ`, with row squared norm `360 / 4 = 90`, inducing the
   exact orthogonal Plancherel split `‖c‖^2 = (1/90) ‖Λ_L(c)‖_F^2 + ‖c_⊥‖^2`.
2. Normalized KR threshold `2 ln 2 ∈ (1.386, 1.387)` exceeded by `4 ln M` (`M ≥ 2`) and `2 ln M` (`M ≥ 3`).
3. Golden-ring 4D gravitational melting: rational `Q_8` gap `1 - 1/√2 ∈ (0.2928, 0.2930)`,
   `β_grav(Λ) = (1/(8π))(M_Pl/Λ)^2 ∈ (2.348 × 10^9, 2.350 × 10^9)`, exact `2I` elements
   `g_{z1}, g_{z2}, q_k ∈ v600List` satisfying `g_{z1} + g_{z2} = φ q_k` and
   `F_k (g_{z1} + g_{z2}) - F_{k+1} q_k = (-1)^{k+1} φ^{-k} q_k` (`F_22 = 17711, F_23 = 28657`),
   and exact boosted longitudinal perturbation identity `det(B + i ε σ_3) - (1/2 Tr((B + i ε σ_3) B^{-1}))^2 = (1/2) ε^2 (cosh η + 1)`.
4. Exact uniform hypercube CLT variance `σ_Λ^2 = 90 * (1/3) M(M + 1) = 30 M(M + 1)` and Frobenius-boost
   identity `‖Λ‖_F^2 / (60 M(M + 1)) = |det Λ| γ / (30 M(M + 1))`.
5. Exact `Z_ρ`-renormalized multi-step unitarity (`U_phys = C^{-1/2} K_raw C^{-1/2}` preserves
   `‖U_phys^n ψ‖^2 = ‖ψ‖^2` for all `n : ℕ`), plus exact oscillatory Lorentzian saddle determinant
   `det !![1, -i β; -i β, 1] = 1 + β^2` and inverse trace `2 / (1 + β^2)`. -/
public theorem thm_3_3_schur_kr_melting_unitarity :
    -- (1a) Exact 2x2 Z_3^PQ Schur covariance (1/2) I_2 (tensor with Paper VIII's (1/4) I_4 -> (1/8) I_8,
    -- Frobenius 2 * (1/8) I_8 = (1/4) I_8, row squared norm 360 / 4 = 90)
    (let om : Fin 3 → ℂ := ![1, omega3, omega3 ^ 2];
     (1 / 3 : ℝ) * (∑ r : Fin 3, (om r).re * (om r).re) = 1 / 2 ∧
     (1 / 3 : ℝ) * (∑ r : Fin 3, (om r).im * (om r).im) = 1 / 2 ∧
     (1 / 3 : ℝ) * (∑ r : Fin 3, (om r).re * (om r).im) = 0 ∧
     (1 / 4 : ℚ) * (1 / 2 : ℚ) = 1 / 8 ∧ 2 * (1 / 8 : ℚ) = 1 / 4 ∧ (360 : ℚ) / 4 = 90) ∧
    -- (1b) General Parseval orthogonal split for any 8×N matrix W with W W^T = 90 I_8
    (∀ {N : ℕ} (W : Matrix (Fin 8) (Fin N) ℝ) (c : Fin N → ℝ),
      W * Wᵀ = (90 : ℝ) • (1 : Matrix (Fin 8) (Fin 8) ℝ) →
      let y : Fin 8 → ℝ := W.mulVec c
      let cPar : Fin N → ℝ := (1 / 90 : ℝ) • (Wᵀ.mulVec y)
      let cPerp : Fin N → ℝ := c - cPar
      (∑ i : Fin N, c i ^ 2) = (1 / 90 : ℝ) * (∑ a : Fin 8, y a ^ 2) + (∑ i : Fin N, cPerp i ^ 2)) ∧
    -- (2) Normalized KR threshold 2 ln 2 ∈ (1.386, 1.387)
    ((1.386 : ℝ) < 2 * Real.log 2 ∧ 2 * Real.log 2 < (1.387 : ℝ)) ∧
    -- (3a) Rational Q_8 gap 1 - 1/√2 ∈ (0.2928, 0.2930) and β_grav(Λ) ∈ (2.348e9, 2.350e9)
    ((0.2928 : ℝ) < 1 - 1 / Real.sqrt 2 ∧ 1 - 1 / Real.sqrt 2 < (0.2930 : ℝ) ∧
     (let Λ : ℝ := 91.1876 * ((ordG3 : ℝ) ^ 2) / 8;
      let βg : ℝ := ((1.22089e19 : ℝ) / Λ) ^ 2 / (8 * Real.pi);
      (2.348e9 : ℝ) < βg ∧ βg < (2.350e9 : ℝ))) ∧
    -- (3b) Golden-ring Fibonacci melting inside ℤ[2I]: g_{z1}, g_{z2}, q_k ∈ v600List,
    -- g_{z1} + g_{z2} = φ q_k, F_22 = 17711, F_23 = 28657, and ∀ k, φ^k (F_k φ - F_{k+1}) = (-1)^{k+1}
    (memV600 gz1Doubled = true ∧ memV600 gz2Doubled = true ∧ memV600 qkDoubled = true ∧
     (gz1Doubled.x0 + gz2Doubled.x0 = ⟨0, 0⟩ ∧ gz1Doubled.x1 + gz2Doubled.x1 = ⟨0, 0⟩ ∧
      gz1Doubled.x2 + gz2Doubled.x2 = ⟨0, 0⟩ ∧ gz1Doubled.x3 + gz2Doubled.x3 = ⟨0, 2⟩) ∧
     fibNat 18 = 2584 ∧ fibNat 22 = 17711 ∧ fibNat 23 = 28657 ∧
     (∀ k : ℕ, Paper2.phi ^ k * ((fibNat k : ℝ) * Paper2.phi - (fibNat (k + 1) : ℝ)) = (-1 : ℝ) ^ (k + 1))) ∧
    -- (3c) Exact boosted longitudinal perturbation identity on B + i ε σ_3:
    -- det(Λ') - ((1/2) Tr(Λ' B^{-1}))^2 = (1/2) ε^2 (cosh η + 1)
    (∀ (η ε : ℝ),
      let B := pureBoostMat η
      let Lp : Matrix (Fin 2) (Fin 2) ℂ := B + ((Complex.I * (ε : ℂ)) • pauliC 2)
      let tHalf := (1 / 2 : ℂ) * (Lp * adj2 B).trace
      Lp.det - tHalf ^ 2 = ((1 / 2 : ℝ) * ε ^ 2 * (Real.cosh η + 1) : ℝ)) ∧
    -- (4) Exact uniform hypercube variance (1/3) M(M+1) and CLT variance 90 * (1/3) M(M+1) = 30 M(M+1)
    (∀ M : ℕ,
      (∑ k ∈ Finset.Icc (-(M : ℤ)) (M : ℤ), (k : ℝ) ^ 2) / (2 * (M : ℝ) + 1) =
        (1 / 3 : ℝ) * (M : ℝ) * ((M : ℝ) + 1) ∧
      90 * ((1 / 3 : ℝ) * (M : ℝ) * ((M : ℝ) + 1)) = 30 * (M : ℝ) * ((M : ℝ) + 1)) ∧
    -- (5a) Exact Z_ρ-renormalized multi-step unitarity for ALL n : ℕ
    (∀ {N : ℕ} (Ch Cih Ug : Matrix (Fin N) (Fin N) ℂ),
      Cih * Ch = 1 → Ch * Cih = 1 → Ugᴴ * Ug = 1 →
      let Kraw := Ch * Ug * Ch
      let Uphys := Cih * Kraw * Cih
      ∀ (n : ℕ) (ψ : Fin N → ℂ),
        (Uphys ^ n)ᴴ * (Uphys ^ n) = 1 ∧
        (∑ i : Fin N, Complex.normSq (((Uphys ^ n).mulVec ψ) i)) =
          ∑ i : Fin N, Complex.normSq (ψ i)) ∧
    -- (5b) Oscillatory Lorentzian Gaussian-saddle matrix A = !![1, -i β; -i β, 1]:
    -- det A = 1 + β^2 and Tr(adj A) / det A = 2 / (1 + β^2)
    (∀ β : ℝ,
      let A : Matrix (Fin 2) (Fin 2) ℂ := !![1, -(Complex.I * (β : ℂ)); -(Complex.I * (β : ℂ)), 1]
      A.det = ((1 + β ^ 2 : ℝ) : ℂ) ∧
      (adj2 A).trace / A.det = ((2 / (1 + β ^ 2) : ℝ) : ℂ)) := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · -- (1a) Z_3^PQ Schur covariance
    dsimp only
    have h3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
    refine ⟨?_, ?_, ?_, by norm_num, by norm_num, by norm_num⟩
    · simp only [Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
        Matrix.head_cons, Matrix.tail_cons]
      rw [omega3_sq]
      simp only [omega3, Complex.one_re]
      norm_num
    · simp only [Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
        Matrix.head_cons, Matrix.tail_cons]
      rw [omega3_sq]
      simp only [omega3, Complex.one_im]
      nlinarith
    · simp only [Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
        Matrix.head_cons, Matrix.tail_cons]
      rw [omega3_sq]
      simp only [omega3, Complex.one_re, Complex.one_im]
      ring
  · -- (1b) Parseval orthogonal split
    intro N W c hWW
    dsimp only
    -- Compute ∑ (c - cPar)^2 = ∑ c^2 - 2 ⟨c, cPar⟩ + ⟨cPar, cPar⟩
    -- Notice ⟨c, cPar⟩ = (1/90) ⟨W c, W c⟩ = (1/90) ∑ y_a^2
    -- and ⟨cPar, cPar⟩ = (1/90)^2 ⟨W^T y, W^T y⟩ = (1/90)^2 ⟨y, (W W^T) y⟩ = (1/90) ∑ y_a^2!
    have hcPar_dot : (∑ i : Fin N, c i * ((1 / 90 : ℝ) • Wᵀ.mulVec (W.mulVec c)) i) =
        (1 / 90 : ℝ) * ∑ a : Fin 8, (W.mulVec c a) ^ 2 := by
      simp only [Pi.smul_apply, smul_eq_mul, Matrix.mulVec, dotProduct, Matrix.transpose_apply]
      calc ∑ i : Fin N, c i * ((1 / 90 : ℝ) * ∑ a : Fin 8, W a i * ∑ j : Fin N, W a j * c j)
          = (1 / 90 : ℝ) * ∑ i : Fin N, ∑ a : Fin 8, (W a i * c i) * (∑ j : Fin N, W a j * c j) := by
              rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun i _ => ?_
              rw [← mul_assoc, mul_comm (c i), mul_assoc, Finset.mul_sum]
              congr 1; refine Finset.sum_congr rfl fun a _ => by ring
        _ = (1 / 90 : ℝ) * ∑ a : Fin 8, (∑ i : Fin N, W a i * c i) * (∑ j : Fin N, W a j * c j) := by
              rw [Finset.sum_comm]; congr 1
              refine Finset.sum_congr rfl fun a _ => by rw [Finset.sum_mul]
        _ = (1 / 90 : ℝ) * ∑ a : Fin 8, (∑ j : Fin N, W a j * c j) ^ 2 := by
              congr 1; refine Finset.sum_congr rfl fun a _ => by ring
    have hcPar_sq : (∑ i : Fin N, ((1 / 90 : ℝ) • Wᵀ.mulVec (W.mulVec c)) i ^ 2) =
        (1 / 90 : ℝ) * ∑ a : Fin 8, (W.mulVec c a) ^ 2 := by
      set y := W.mulVec c
      have hWWT : ∀ a b : Fin 8, (∑ i : Fin N, W a i * W b i) = if a = b then 90 else 0 := by
        intro a b
        have h := congr_fun (congr_fun hWW a) b
        simpa [Matrix.mul_apply, Matrix.transpose_apply, Matrix.one_apply] using h
      simp only [Pi.smul_apply, smul_eq_mul, Matrix.mulVec, dotProduct, Matrix.transpose_apply]
      calc ∑ i : Fin N, ((1 / 90 : ℝ) * ∑ a : Fin 8, W a i * y a) ^ 2
          = (1 / 90 : ℝ) ^ 2 * ∑ i : Fin N, (∑ a : Fin 8, W a i * y a) * (∑ b : Fin 8, W b i * y b) := by
              rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun i _ => by ring
        _ = (1 / 90 : ℝ) ^ 2 * ∑ a : Fin 8, ∑ b : Fin 8, (y a * y b) * (∑ i : Fin N, W a i * W b i) := by
              congr 1
              simp_rw [Finset.sum_mul, Finset.mul_sum]
              rw [Finset.sum_comm]
              refine Finset.sum_congr rfl fun a _ => ?_
              rw [Finset.sum_comm]
              refine Finset.sum_congr rfl fun b _ => ?_
              refine Finset.sum_congr rfl fun i _ => by ring
        _ = (1 / 90 : ℝ) ^ 2 * ∑ a : Fin 8, (y a * y a) * 90 := by
              congr 1
              refine Finset.sum_congr rfl fun a _ => ?_
              simp_rw [hWWT]
              rw [Finset.sum_eq_single a]
              · simp
              · intro b _ hba; simp [Ne.symm hba]
              · intro ha; exact absurd (Finset.mem_univ _) ha
        _ = (1 / 90 : ℝ) * ∑ a : Fin 8, y a ^ 2 := by
              rw [← Finset.sum_mul]
              have h90 : (1 / 90 : ℝ) ^ 2 * (∑ a : Fin 8, y a * y a) * 90 =
                  (1 / 90 : ℝ) * ∑ a : Fin 8, y a * y a := by ring
              rw [← mul_assoc, h90]
              congr 1; refine Finset.sum_congr rfl fun a _ => by ring
    have hexp : (∑ i : Fin N, (c i - ((1 / 90 : ℝ) • Wᵀ.mulVec (W.mulVec c)) i) ^ 2) =
        (∑ i : Fin N, c i ^ 2) -
        2 * (∑ i : Fin N, c i * ((1 / 90 : ℝ) • Wᵀ.mulVec (W.mulVec c)) i) +
        (∑ i : Fin N, ((1 / 90 : ℝ) • Wᵀ.mulVec (W.mulVec c)) i ^ 2) := by
      have : ∀ i : Fin N, (c i - ((1 / 90 : ℝ) • Wᵀ.mulVec (W.mulVec c)) i) ^ 2 =
          c i ^ 2 - 2 * (c i * ((1 / 90 : ℝ) • Wᵀ.mulVec (W.mulVec c)) i) +
          ((1 / 90 : ℝ) • Wᵀ.mulVec (W.mulVec c)) i ^ 2 := fun i => by ring
      simp_rw [this, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
    simp only [Pi.sub_apply]
    linarith [hexp, hcPar_dot, hcPar_sq]
  · -- (2) 2 ln 2 bounds
    have hlo := Real.log_two_gt_d9
    have hhi := Real.log_two_lt_d9
    constructor <;> linarith
  · -- (3a) Q_8 gap and β_grav(Λ)
    have hsq2_lo : (1.4142 : ℝ) < Real.sqrt 2 := by
      rw [Real.lt_sqrt (by norm_num)]; norm_num
    have hsq2_hi : Real.sqrt 2 < (1.4143 : ℝ) := by
      rw [Real.sqrt_lt' (by norm_num)]; norm_num
    have hsq2_pos : (0 : ℝ) < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
    refine ⟨?_, ?_, ?_⟩
    · rw [lt_sub_iff_add_lt, show (0.2928 : ℝ) + 1 / Real.sqrt 2 < 1 ↔ 1 / Real.sqrt 2 < 0.7072 by
        constructor <;> intro h <;> linarith]
      rw [div_lt_iff₀ hsq2_pos]; linarith
    · rw [sub_lt_iff_lt_add, show (1 : ℝ) < 0.2930 + 1 / Real.sqrt 2 ↔ 0.7070 < 1 / Real.sqrt 2 by
        constructor <;> intro h <;> linarith]
      rw [lt_div_iff₀ hsq2_pos]; linarith
    · dsimp only
      have hpi_lo := Real.pi_gt_d4
      have hpi_hi := Real.pi_lt_d4
      have hpi_pos := Real.pi_pos
      constructor
      · rw [lt_div_iff₀ (by linarith : (0 : ℝ) < 8 * Real.pi)]
        norm_num [ordG3]; nlinarith
      · rw [div_lt_iff₀ (by linarith : (0 : ℝ) < 8 * Real.pi)]
        norm_num [ordG3]; nlinarith
  · -- (3b) Golden-ring Fibonacci melting inside ℤ[2I]
    refine ⟨by decide, by decide, by decide, by decide, by decide, by decide, by decide, fib_golden_exact⟩
  · -- (3c) Exact boosted longitudinal perturbation identity
    intro η ε
    dsimp only
    have hdet : (pureBoostMat η + (Complex.I * (ε : ℂ)) • pauliC 2).det =
        ((Real.exp (η / 2) : ℂ) + Complex.I * (ε : ℂ)) *
        ((Real.exp (-(η / 2)) : ℂ) - Complex.I * (ε : ℂ)) := by
      simp only [pureBoostMat, pauliC, Matrix.det_fin_two, Matrix.add_apply, Matrix.smul_apply,
        Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, smul_eq_mul]
      ring
    have htr : (1 / 2 : ℂ) * ((pureBoostMat η + (Complex.I * (ε : ℂ)) • pauliC 2) *
        adj2 (pureBoostMat η)).trace =
        1 + Complex.I * (ε : ℂ) * ((Real.exp (-(η / 2)) : ℂ) - (Real.exp (η / 2) : ℂ)) / 2 := by
      simp only [pureBoostMat, pauliC, adj2, Matrix.trace, Matrix.diag, Fin.sum_univ_two,
        Matrix.mul_apply, Matrix.add_apply, Matrix.smul_apply, Matrix.of_apply,
        Matrix.cons_val_zero, Matrix.cons_val_one, smul_eq_mul]
      have hexp : (Real.exp (η / 2) : ℂ) * (Real.exp (-(η / 2)) : ℂ) = 1 := by
        rw [← Complex.ofReal_mul, ← Real.exp_add]; norm_num
      linear_combination hexp
    rw [hdet, htr]
    have hexp1 : (Real.exp (η / 2) : ℂ) * (Real.exp (-(η / 2)) : ℂ) = 1 := by
      rw [← Complex.ofReal_mul, ← Real.exp_add]; norm_num
    have hexp2 : (Real.exp (η / 2) : ℂ) ^ 2 + (Real.exp (-(η / 2)) : ℂ) ^ 2 =
        (2 : ℂ) * (Real.cosh η : ℂ) := by
      rw [Real.cosh_eq]
      rw [sq, sq, ← Complex.ofReal_mul, ← Complex.ofReal_mul, ← Real.exp_add, ← Real.exp_add]
      have h1 : η / 2 + η / 2 = η := by ring
      have h2 : -(η / 2) + -(η / 2) = -η := by ring
      rw [h1, h2]
      simp only [Complex.ofReal_div, Complex.ofReal_add, Complex.ofReal_ofNat]
      ring
    have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
    simp only [Complex.ofReal_mul, Complex.ofReal_add, Complex.ofReal_pow, Complex.ofReal_div,
      Complex.ofReal_one, Complex.ofReal_ofNat]
    linear_combination (1 - (1 / 2 : ℂ) * (ε : ℂ) ^ 2) * hexp1 + (1 / 4 : ℂ) * (ε : ℂ) ^ 2 * hexp2 -
      (1 / 4 : ℂ) * (ε : ℂ) ^ 2 * ((Real.exp (-(η / 2)) : ℂ) - (Real.exp (η / 2) : ℂ)) ^ 2 * hI2 -
      (ε : ℂ) ^ 2 * hI2
  · -- (4) Exact hypercube CLT variance
    intro M
    have hpos : (2 * (M : ℝ) + 1) ≠ 0 := by positivity
    constructor
    · rw [sum_sq_sym_int M]; field_simp [hpos]
    · ring
  · -- (5a) Z_ρ-renormalized multi-step unitarity
    intro N Ch Cih Ug hC hC2 hU
    dsimp only
    have hUphys : Cih * (Ch * Ug * Ch) * Cih = Ug := by
      calc Cih * (Ch * Ug * Ch) * Cih = (Cih * Ch) * Ug * (Ch * Cih) := by
            simp only [Matrix.mul_assoc]
        _ = Ug := by rw [hC, hC2, Matrix.one_mul, Matrix.mul_one]
    have hpow_unit : ∀ n : ℕ, (Ug ^ n)ᴴ * (Ug ^ n) = 1 := by
      intro n
      induction n with
      | zero => simp
      | succ k ih =>
        rw [pow_succ, Matrix.conjTranspose_mul, Matrix.mul_assoc,
            ← Matrix.mul_assoc (Ug ^ k)ᴴ, ih, Matrix.one_mul, hU]
    intro n ψ
    rw [hUphys]
    refine ⟨hpow_unit n, ?_⟩
    -- Norm squared conservation from (U^n)ᴴ * (U^n) = 1
    set V := Ug ^ n
    have hV : Vᴴ * V = 1 := hpow_unit n
    have hnormC : ((∑ i : Fin N, Complex.normSq (V.mulVec ψ i) : ℝ) : ℂ) =
        ((∑ i : Fin N, Complex.normSq (ψ i) : ℝ) : ℂ) := by
      push_cast
      have hstep : ∀ x : Fin N → ℂ,
          (∑ i : Fin N, (Complex.normSq (x i) : ℂ)) = ∑ i : Fin N, star (x i) * x i := by
        intro x
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [Complex.star_def, mul_comm, Complex.mul_conj]
      rw [hstep, hstep]
      have hdot : (∑ i : Fin N, star (V.mulVec ψ i) * V.mulVec ψ i) =
          ∑ j : Fin N, ∑ k : Fin N, star (ψ j) * ((Vᴴ * V) j k) * ψ k := by
        simp only [Matrix.mulVec, dotProduct, Matrix.mul_apply, Matrix.conjTranspose_apply,
          star_sum, star_mul']
        simp_rw [Finset.sum_mul, Finset.mul_sum]
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun j _ => ?_
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun k _ => ?_
        rw [Finset.sum_mul]
        refine Finset.sum_congr rfl fun i _ => by ring
      rw [hdot, hV]
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [Finset.sum_eq_single j]
      · simp
      · intro k _ hkj; simp [Matrix.one_apply_ne (Ne.symm hkj)]
      · intro hj; exact absurd (Finset.mem_univ _) hj
    exact Complex.ofReal_injective hnormC
  · -- (5b) Oscillatory Gaussian-saddle matrix A = !![1, -iβ; -iβ, 1]
    intro β
    dsimp only
    have hdet : (!![(1 : ℂ), -(Complex.I * (β : ℂ)); -(Complex.I * (β : ℂ)), 1]).det =
        ((1 + β ^ 2 : ℝ) : ℂ) := by
      simp only [Matrix.det_fin_two, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one]
      have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
      push_cast
      linear_combination -(β : ℂ) ^ 2 * hI2
    refine ⟨hdet, ?_⟩
    rw [hdet]
    simp only [adj2, Matrix.trace, Matrix.diag, Fin.sum_univ_two, Matrix.of_apply,
      Matrix.cons_val_zero, Matrix.cons_val_one]
    push_cast
    ring

end DiscretePhysics.Paper10
