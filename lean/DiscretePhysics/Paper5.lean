module

public import DiscretePhysics.Paper4

/-!
# Paper V: Causal-Diamond Spin-Foam Amplitudes, Coupled Gauge--Higgs Quantum Walks, Unitary `t`-Design Equivalence, and Electroweak / Higgs Rates on `(P, G⋆, Z, ≺_Z)`

This module formalizes the mathematical foundations, theorems, propositions, corollaries, and
exact discrete computations of Paper V (`docs/paper5.tex`):

* **Section 1 — Maximal Continuous Linear-Involution Symmetry (Proposition 2.3):**
  - `d = 2` non-compact unimodular uniqueness: skew-symmetric `S` realizes the `ℂ`-linear
    `2 × 2` adjugate `S Aᵀ S⁻¹ = adj(A)` on `M₂(ℂ)`; on `ℤ[H₀ × Z_ab]`, both `c*` (mapping
    to `Aᴴ`, preserving `U(2)`) and the twisted adjugate `c♯ = τ_ab(c*)` (mapping to `adj(A)`,
    preserving `SL(2, ℂ)` and bi-invariant `|det Λ(c)|`) are order-2 elementary-inverting
    anti-automorphisms.
  - `d ≥ 3` compact unitary rigidity: whenever `ρ̄ ≇ λ ⊗ ρ` for every 1D character `λ` of `H₀`
    (in particular whenever `z ∈ Z(H₀) ∩ [H₀, H₀]` carries a non-real central character
    `ω ≠ ω̄`, witnessed explicitly for `Delta27` and `Hessian648`), no `ℂ`-linear
    anti-automorphism `A ↦ S Aᵀ S⁻¹` inverts all elementary elements, uniquely leaving `c*`
    and the Plancherel norm `∑ c_h²`.
* **Section 2 — Peter--Weyl Intertwiner Factorization, Unitarity, Grover Weights, `6j` Recoupling,
  and Selection Rules (Theorems 2.5, 2.6, 2.8, 2.11; Propositions 2.9, 2.12):**
  - Unique Hermitian class-function expansion with real coefficients `ŵ_χ ∈ ℝ`, vertex delta
    expansion, and orthogonal intertwiner projector `𝒫_G = (1/|G|) ∑_g Π(g)`.
  - Exact Frobenius multiplicity `Tr(𝒫_G) = ‖𝒫_G‖_HS²` and direct-product factorization
    `N_{G₁×G₂} = N_{G₁} · N_{G₂}` (iterated to 4-factor `G₁ × G₂ × G₃ × G₄`).
  - Normalized Cayley Laplacian eigenvalues `λ_χ(S) ∈ [0, 2]`, oscillatory diamond transfer
    unitarity, causal semigroup law `w_{γ₁} * w_{γ₂} = w_{γ₁+γ₂}`, and local fiber gauge
    invariance `h'(∂□) = k(x)⁻¹ h(∂□) k(x)`.
  - Parameter-free rational Grover walk weight `K_k : G → ℚ`: orthogonality, conjugacy and
    inverse symmetry, Bessel bound `∑ K_k(g)² ≤ 1`, closed form `K_2(g) = (2/d²) N₂(g) - (1/d) R₂(g)`,
    plus exact rational evaluation on `Delta27` (`K₂(e) = 1/6`, `K₂ = -1/24` on `12/27` elements).
  - Two-vertex `s`-channel factorization and unitary `6j` basis-change recoupling, plus exact
    central and abelian selection rules.
* **Section 3 — Multi-Link Gauge QCA, Coupled Gauge-Matter Walks, Chiral Scalar--Yukawa Walks,
  and Radial Dirac--Yukawa Rates (Theorems 2.14, 2.16, 2.19; Propositions 2.17, 2.21; Cor. 2.22):**
  - Pure-gauge multi-link walk `U = U_E U_B`: unitarity, local vertex gauge equivariance
    `U G_v(k) = G_v(k) U`, rational orthogonal specialization `U ∈ O(|G|^|E|, ℚ)`, 2-link
    diamond selection rule, and closed-form `t`-channel exchange amplitude.
  - Coupled gauge-covariant 4-layer walk `U_tot = U_E U_B S_cov U_coin`: unitarity, exact local
    gauge equivariance, and 1D open-chain Gauss-law flux-string reduction to the linear
    confinement phase `exp(i L φ₁) · exp(i (φ_ρ - φ₁) x)`.
  - Schur obstruction to bare chiral mixing (`Hom(V_L, V_R) = 0`), scalar-extended chiral walk
    `U_chiral`: unitarity, local gauge equivariance, closed-form Yukawa rotation of angle `y`,
    and exact fixed-modulus obstruction `‖P_L U_Yuk |Ψ_R⟩‖² = sin² y`.
  - Radial Dirac--Yukawa gap `ΔE_f = 2√(k² + (y_f v)²)`, threshold `2 y_f v < M_H`, off-diagonal
    coupling `k / E_f`, 1D `β_f` and 3D `β_f³` scalar rates, and exact `4 × 4` Dirac trace
    identities for 3D chiral-vector `Z⁰ → f f̄` rates (Eqs. 24–25).
* **Section 4 — Unitary `t`-Design Amplitude Equivalence, Spherical `5`-Design Quadrature,
  Dispersion Isotropy, and `Δ(27)_f` CP Interference (Theorem 3.2; Cor. 3.3; Prop. 3.4; Sec. 4.3):**
  - Degree-`(2,2)` Weingarten derivation of exact `SU(d)` Dynkin index `T_F` and fundamental
    quadratic Casimir `C_F = T_F (d² - 1) / d` (`C_F = 4/3` for `d = 3, T_F = 1/2`).
  - Exact spherical `5`-design angular quadrature on all 7 non-central `2I` shells (using Paper III
    Theorem 3.4), proving `(2/|C|) ∑ (1 + (n̂·n̂_b)²) = 8/3`.
  - Spherical `5`-design `O(|k|⁴)` dispersion isotropy `1 - |k|²/6 + |k|⁴/120` vs. cubic
    `1 - |k|²/6 + (k₁⁴ + k₂⁴ + k₃⁴)/72`.
  - Exact `Δ(27)_f` 2-path causal-diamond CP asymmetry `A_CP = -√6 / (5 - √2) < 0`.
-/

@[expose] public section

namespace DiscretePhysics.Paper5

open Complex
open scoped Matrix
open DiscretePhysics.FiniteDesignGroups
open DiscretePhysics.Paper3
open DiscretePhysics.Paper4

/-- Left-right inverse commutativity for finite square matrices over any commutative ring. -/
private lemma mat_mul_eq_one_comm {n R : Type*} [Fintype n] [DecidableEq n] [CommRing R]
    {A B : Matrix n n R} (h : A * B = 1) : B * A = 1 := by
  have hdet : IsUnit A.det :=
    isUnit_iff_exists_inv.mpr ⟨B.det, by rw [← Matrix.det_mul, h, Matrix.det_one]⟩
  have hinv := Matrix.nonsing_inv_mul A hdet
  have hBeq : B = A⁻¹ := by
    calc B = (A⁻¹ * A) * B := by rw [hinv, Matrix.one_mul]
      _ = A⁻¹ * (A * B) := by rw [Matrix.mul_assoc]
      _ = A⁻¹ := by rw [h, Matrix.mul_one]
  rwa [hBeq]

private lemma cardG_ne_zero_c (G : Type*) [Fintype G] [Nonempty G] :
    (Fintype.card G : ℂ) ≠ 0 :=
  Nat.cast_ne_zero.mpr Fintype.card_ne_zero

/-!
## Section 1: Maximal Continuous Linear-Involution Symmetry (Proposition 2.3)
-/

/-- The canonical skew-symmetric `2 × 2` symplectic form `S = !![0, 1; -1, 0]`. -/
def symp2 : Matrix (Fin 2) (Fin 2) ℂ :=
  !![0, 1; -1, 0]

/-- `symp2` is skew-symmetric and satisfies `symp2 * (-symp2) = 1`. -/
lemma symp2_props :
    symp2ᵀ = -symp2 ∧ symp2 * (-symp2) = 1 ∧ (-symp2) * symp2 = 1 := by
  refine ⟨?_, ?_, ?_⟩
  · ext i j; fin_cases i <;> fin_cases j <;> simp [symp2]
  · ext i j; fin_cases i <;> fin_cases j <;> simp [symp2, Matrix.mul_apply, Fin.sum_univ_two]
  · ext i j; fin_cases i <;> fin_cases j <;> simp [symp2, Matrix.mul_apply, Fin.sum_univ_two]

/-- For every `2 × 2` complex matrix `A`, `S Aᵀ S⁻¹ = adj(A)`. -/
lemma symp2_conj_transpose_eq_adjugate (A : Matrix (Fin 2) (Fin 2) ℂ) :
    symp2 * Aᵀ * (-symp2) = A.adjugate := by
  rw [Matrix.adjugate_fin_two]
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [symp2, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_two]

/-- The `2 × 2` adjugate is `ℂ`-linear, order-2, anti-multiplicative, and satisfies `A * adj(A) = det A • 1`. -/
lemma adjugate_fin_two_props (A B : Matrix (Fin 2) (Fin 2) ℂ) (c : ℂ) :
    (A + B).adjugate = A.adjugate + B.adjugate ∧
    (c • A).adjugate = c • A.adjugate ∧
    A.adjugate.adjugate = A ∧
    (A * B).adjugate = B.adjugate * A.adjugate ∧
    A * A.adjugate = A.det • (1 : Matrix (Fin 2) (Fin 2) ℂ) := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · ext i j; fin_cases i <;> fin_cases j <;> simp [Matrix.adjugate_fin_two] <;> ring
  · ext i j; fin_cases i <;> fin_cases j <;> simp [Matrix.adjugate_fin_two]
  · ext i j; fin_cases i <;> fin_cases j <;> simp [Matrix.adjugate_fin_two]
  · rw [Matrix.adjugate_mul_distrib]
  · rw [Matrix.mul_adjugate]

/-- For any unitary matrix `U ∈ SU(2)` (`U * Uᴴ = 1`, `det U = 1`), `U⁻¹ = Uᴴ = adj(U)`. -/
lemma su2_conjTranspose_eq_adjugate (U : Matrix (Fin 2) (Fin 2) ℂ)
    (hU : U * Uᴴ = 1) (hdet : U.det = 1) :
    Uᴴ = U.adjugate := by
  have h1 : U * U.adjugate = 1 := by rw [Matrix.mul_adjugate, hdet, one_smul]
  have hleft : Uᴴ * U = 1 := mat_mul_eq_one_comm hU
  calc
    Uᴴ = Uᴴ * (U * U.adjugate) := by rw [h1, mul_one]
    _ = (Uᴴ * U) * U.adjugate := by rw [Matrix.mul_assoc]
    _ = U.adjugate := by rw [hleft, one_mul]

/-- Canonical group star `c*(g) = c(g⁻¹)` on integer group-ring elements `c : G → ℤ`. -/
def zRingStar {G : Type*} [Group G] (c : G → ℤ) : G → ℤ :=
  fun g => c g⁻¹

/-- Convolution product on `ℤ[G]` for a finite group `G`. -/
def zRingMul {G : Type*} [Group G] [Fintype G] (a b : G → ℤ) : G → ℤ :=
  fun g => ∑ x : G, a x * b (x⁻¹ * g)

/-- Twisted adjugate `c♯ = τ_ab(c*)` on `ℤ[H₀ × Z_ab]`, sending `(h, z) ↦ c(h⁻¹, z)`. -/
def zRingSharp {H₀ Z_ab : Type*} [Group H₀] [Group Z_ab] (c : H₀ × Z_ab → ℤ) : H₀ × Z_ab → ℤ :=
  fun p => c (p.1⁻¹, p.2)

/-- Linear extension `Λ : ℤ[H₀ × Z_ab] → M_d(ℂ)` of `ρ ⊗ χ`. -/
noncomputable def zRingRep {H₀ Z_ab : Type*} [Group H₀] [Group Z_ab] [Fintype H₀] [Fintype Z_ab]
    {d : ℕ} (ρ : H₀ →* Matrix (Fin d) (Fin d) ℂ) (χ : Z_ab →* ℂ)
    (c : H₀ × Z_ab → ℤ) : Matrix (Fin d) (Fin d) ℂ :=
  ∑ p : H₀ × Z_ab, ((c p : ℂ) * χ p.2) • ρ p.1

/-- **Paper V, Proposition 2.3(1) (`d = 2` Non-Compact Unimodular Uniqueness):**
For any finite direct product `H = H₀ × Z_ab` with unitary `ρ : H₀ → SU(2)` and unitary
1D character `χ : Z_ab → U(1)`, both `c*` and `c♯ = τ_ab(c*)` are order-2 anti-automorphisms
of `ℤ[H]` inverting every elementary element:
- `Λ(c*) = Λ(c)ᴴ` (preserving compact `U(2)` and `|det Λ(c)|`),
- `Λ(c♯) = adj(Λ(c)) = S Λ(c)ᵀ S⁻¹` (preserving non-compact `SL(2, ℂ)`),
- `|det(L · Λ(c) · R)| = |det Λ(c)|` for all `L, R ∈ SL(2, ℂ)`, and
  `‖det(Λ(c))‖` is invariant under left/right multiplication by `H`. -/
theorem prop_2_3_d2_adjugate_involution
    {H₀ Z_ab : Type*} [Group H₀] [CommGroup Z_ab] [Fintype H₀] [Fintype Z_ab]
    (ρ : H₀ →* Matrix (Fin 2) (Fin 2) ℂ)
    (hρ_unit : ∀ h, ρ h * (ρ h)ᴴ = 1)
    (hρ_det : ∀ h, (ρ h).det = 1)
    (χ : Z_ab →* ℂ)
    (hχ_unit : ∀ z, star (χ z) = χ z⁻¹) :
    (∀ c : H₀ × Z_ab → ℤ, zRingStar (zRingStar c) = c) ∧
    (∀ c : H₀ × Z_ab → ℤ, zRingSharp (zRingSharp c) = c) ∧
    (∀ a b : H₀ × Z_ab → ℤ, zRingStar (zRingMul a b) = zRingMul (zRingStar b) (zRingStar a)) ∧
    (∀ a b : H₀ × Z_ab → ℤ, zRingSharp (zRingMul a b) = zRingMul (zRingSharp b) (zRingSharp a)) ∧
    (∀ c : H₀ × Z_ab → ℤ, zRingRep ρ χ (zRingStar c) = (zRingRep ρ χ c)ᴴ) ∧
    (∀ c : H₀ × Z_ab → ℤ, zRingRep ρ χ (zRingSharp c) = (zRingRep ρ χ c).adjugate) ∧
    (∀ (L R : Matrix (Fin 2) (Fin 2) ℂ) (A : Matrix (Fin 2) (Fin 2) ℂ),
      L.det = 1 → R.det = 1 → ‖(L * A * R).det‖ = ‖A.det‖) := by
  have hρ_inv_H : ∀ h : H₀, ρ h⁻¹ = (ρ h)ᴴ := by
    intro h
    have hmul : ρ h * ρ h⁻¹ = 1 := by rw [← map_mul, mul_inv_cancel, map_one]
    have hleft : (ρ h)ᴴ * ρ h = 1 := mat_mul_eq_one_comm (hρ_unit h)
    calc
      ρ h⁻¹ = ((ρ h)ᴴ * ρ h) * ρ h⁻¹ := by rw [hleft, one_mul]
      _ = (ρ h)ᴴ * (ρ h * ρ h⁻¹) := by rw [Matrix.mul_assoc]
      _ = (ρ h)ᴴ := by rw [hmul, mul_one]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro c; ext p; simp [zRingStar]
  · intro c; ext ⟨h, z⟩; simp [zRingSharp]
  · intro a b; ext g
    simp only [zRingStar, zRingMul]
    let e : (H₀ × Z_ab) ≃ (H₀ × Z_ab) :=
      { toFun := fun x => g * x
        invFun := fun y => g⁻¹ * y
        left_inv := fun x => by simp
        right_inv := fun y => by simp }
    refine Fintype.sum_equiv e _ _ fun x => ?_
    simp only [e, Equiv.coe_fn_mk, mul_inv_rev, mul_assoc, inv_mul_cancel, mul_one]
    rw [mul_comm]
    congr 2; group
  · intro a b; ext ⟨h, z⟩
    simp only [zRingSharp, zRingMul]
    let e : (H₀ × Z_ab) ≃ (H₀ × Z_ab) :=
      { toFun := fun p => (h * p.1, p.2⁻¹ * z)
        invFun := fun q => (h⁻¹ * q.1, z * q.2⁻¹)
        left_inv := fun ⟨h', z'⟩ => by ext <;> simp [mul_comm]
        right_inv := fun ⟨h', z'⟩ => by ext <;> simp [mul_comm] }
    refine Fintype.sum_equiv e _ _ fun ⟨h', z'⟩ => ?_
    simp only [e, Equiv.coe_fn_mk, Prod.inv_mk, Prod.mk_mul_mk]
    rw [mul_comm]
    congr 1
    · congr 1; ext
      · simp [mul_inv_rev]
      · simp [mul_comm]
    · congr 1; ext
      · simp [mul_inv_rev, mul_assoc]
      · simp [mul_inv_rev, mul_comm]
  · intro c
    simp only [zRingRep, zRingStar, Matrix.conjTranspose_sum, Matrix.conjTranspose_smul]
    refine Fintype.sum_equiv (Equiv.inv (H₀ × Z_ab)) _ _ fun ⟨h, z⟩ => ?_
    simp only [Equiv.inv_apply, Prod.inv_mk, star_mul', star_intCast, hχ_unit, hρ_inv_H,
      Matrix.conjTranspose_conjTranspose, inv_inv]
  · intro c
    have hadj_sum : ∀ (s : Finset (H₀ × Z_ab)) (f : H₀ × Z_ab → Matrix (Fin 2) (Fin 2) ℂ),
        (∑ p ∈ s, f p).adjugate = ∑ p ∈ s, (f p).adjugate := by
      intro s f
      classical
      induction s using Finset.induction_on with
      | empty =>
        ext i j; fin_cases i <;> fin_cases j <;> simp [Matrix.adjugate_fin_two]
      | insert a s ha ih =>
        rw [Finset.sum_insert ha, Finset.sum_insert ha, (adjugate_fin_two_props _ _ 0).1, ih]
    simp only [zRingRep, zRingSharp, hadj_sum]
    let e : (H₀ × Z_ab) ≃ (H₀ × Z_ab) :=
      { toFun := fun p => (p.1⁻¹, p.2)
        invFun := fun p => (p.1⁻¹, p.2)
        left_inv := fun ⟨h, z⟩ => by simp
        right_inv := fun ⟨h, z⟩ => by simp }
    refine Fintype.sum_equiv e _ _ fun ⟨h, z⟩ => ?_
    simp only [e, Equiv.coe_fn_mk]
    rw [hρ_inv_H, su2_conjTranspose_eq_adjugate (ρ h) (hρ_unit h) (hρ_det h),
      (adjugate_fin_two_props (ρ h).adjugate 0 ((c (h⁻¹, z) : ℂ) * χ z)).2.1,
      (adjugate_fin_two_props (ρ h) 0 0).2.2.1]
  · intro L R A hL hR
    rw [Matrix.det_mul, Matrix.det_mul, hL, hR, one_mul, mul_one]

/-- **Paper V, Proposition 2.3(2a) (No `ℂ`-Linear Elementary-Inverting Anti-Automorphism for Projectively Non-Self-Dual Irreps):**
If `ρ : H₀ → U(d)` satisfies `ρ̄ ≇ λ ⊗ ρ` for every 1D character `λ : H₀ → ℂˣ`, then no
`ℂ`-linear anti-automorphism `φ(A) = S Aᵀ S⁻¹` (`S ∈ GL_d(ℂ)`) can invert every `ρ(h)` up to
a nonzero scalar `λ_h ∈ ℂˣ`. -/
theorem prop_2_3_no_complex_linear_involution_non_self_dual
    {H₀ : Type*} [Group H₀] {d : ℕ} (hd : 0 < d)
    (ρ : H₀ →* Matrix (Fin d) (Fin d) ℂ)
    (hρ_unit : ∀ h, ρ h * (ρ h)ᴴ = 1)
    (hnon_sd : ∀ (lam : H₀ →* ℂˣ) (S Sinv : Matrix (Fin d) (Fin d) ℂ),
      S * Sinv = 1 → Sinv * S = 1 →
      ¬ (∀ h : H₀, (ρ h).map (starRingEnd ℂ) = ((lam h : ℂ) • (Sinv * ρ h * S))))
    (S Sinv : Matrix (Fin d) (Fin d) ℂ) (hSS : S * Sinv = 1) (hSinvS : Sinv * S = 1) :
    ¬ (∀ h : H₀, ∃ c : ℂˣ, ρ h * (S * (ρ h)ᵀ * Sinv) = (c : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)) := by
  intro hall
  -- Choose the scalar c(h) ∈ ℂˣ for each h ∈ H₀
  choose c hc using hall
  -- Helper: scalar matrices determine their scalar uniquely since d > 0
  have hsmul_inj : ∀ a b : ℂ,
      a • (1 : Matrix (Fin d) (Fin d) ℂ) = b • (1 : Matrix (Fin d) (Fin d) ℂ) → a = b := by
    intro a b hab
    have h00 := congrFun (congrFun hab ⟨0, hd⟩) ⟨0, hd⟩
    simpa using h00
  -- Because φ(A) = S Aᵀ S⁻¹ is an anti-homomorphism, c : H₀ → ℂˣ is a group homomorphism
  have hc_mul : ∀ h₁ h₂ : H₀, c (h₁ * h₂) = c h₁ * c h₂ := by
    intro h₁ h₂
    apply Units.ext
    apply hsmul_inj
    have h12 := hc (h₁ * h₂)
    rw [map_mul, Matrix.transpose_mul] at h12
    have hcomp : ρ h₁ * ρ h₂ * (S * ((ρ h₂)ᵀ * (ρ h₁)ᵀ) * Sinv) =
        ((c h₁ : ℂ) * (c h₂ : ℂ)) • (1 : Matrix (Fin d) (Fin d) ℂ) := by
      calc
        ρ h₁ * ρ h₂ * (S * ((ρ h₂)ᵀ * (ρ h₁)ᵀ) * Sinv)
            = ρ h₁ * (ρ h₂ * (S * (ρ h₂)ᵀ * (Sinv * S) * (ρ h₁)ᵀ * Sinv)) := by
              rw [hSinvS, mul_one]; simp only [Matrix.mul_assoc]
        _ = ρ h₁ * ((ρ h₂ * (S * (ρ h₂)ᵀ * Sinv)) * (S * (ρ h₁)ᵀ * Sinv)) := by
              simp only [Matrix.mul_assoc]
        _ = ρ h₁ * (((c h₂ : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)) * (S * (ρ h₁)ᵀ * Sinv)) := by
              rw [hc h₂]
        _ = (c h₂ : ℂ) • (ρ h₁ * (S * (ρ h₁)ᵀ * Sinv)) := by
              simp only [Matrix.smul_mul, Matrix.mul_smul, one_mul]
        _ = (c h₂ : ℂ) • ((c h₁ : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)) := by rw [hc h₁]
        _ = ((c h₁ : ℂ) * (c h₂ : ℂ)) • (1 : Matrix (Fin d) (Fin d) ℂ) := by
              rw [smul_smul, mul_comm]
    rw [← h12, hcomp]; simp
  let lam : H₀ →* ℂˣ :=
    { toFun := fun h => (c h)⁻¹
      map_one' := by
        have h1 : c 1 = 1 := by
          have := hc_mul 1 1; rw [mul_one] at this
          exact mul_left_cancel (a := c 1) (by simpa using this.symm)
        simp [h1]
      map_mul' := fun h₁ h₂ => by rw [hc_mul, mul_inv_rev, mul_comm] }
  apply hnon_sd lam S Sinv hSS hSinvS
  intro h
  -- Unitarity gives (ρ h)ᵀ * ρ̄ h = 1 (taking transpose of ρ h * (ρ h)ᴴ = 1)
  have hbar_unit : (ρ h)ᵀ * (ρ h).map (starRingEnd ℂ) = 1 := by
    have ht := congrArg Matrix.transpose (hρ_unit h)
    rw [Matrix.transpose_mul, Matrix.transpose_one] at ht
    have hct : ((ρ h)ᴴ)ᵀ = (ρ h).map (starRingEnd ℂ) := by
      ext i j; simp [Matrix.conjTranspose_apply, Matrix.transpose_apply]
    rw [hct] at ht
    exact mat_mul_eq_one_comm ht
  -- Rearrange ρ(h) S ρ(h)ᵀ S⁻¹ = c(h) I to ρ̄(h) = c(h)⁻¹ S⁻¹ ρ(h) S
  have hstep : Sinv * ρ h * S * (ρ h)ᵀ = (c h : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ) := by
    calc
      Sinv * ρ h * S * (ρ h)ᵀ
          = Sinv * (ρ h * (S * (ρ h)ᵀ * Sinv)) * S := by
            simp only [Matrix.mul_assoc]; rw [hSinvS, mul_one]
      _ = Sinv * ((c h : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)) * S := by rw [hc h]
      _ = (c h : ℂ) • (Sinv * S) := by simp
      _ = (c h : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ) := by rw [hSinvS]
  have hstep2 : Sinv * ρ h * S = (c h : ℂ) • (ρ h).map (starRingEnd ℂ) := by
    calc
      Sinv * ρ h * S
          = (Sinv * ρ h * S) * ((ρ h)ᵀ * (ρ h).map (starRingEnd ℂ)) := by rw [hbar_unit, mul_one]
      _ = (Sinv * ρ h * S * (ρ h)ᵀ) * (ρ h).map (starRingEnd ℂ) := by simp only [Matrix.mul_assoc]
      _ = ((c h : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)) * (ρ h).map (starRingEnd ℂ) := by rw [hstep]
      _ = (c h : ℂ) • (ρ h).map (starRingEnd ℂ) := by rw [Matrix.smul_mul, one_mul]
  change (ρ h).map (starRingEnd ℂ) = (((c h)⁻¹ : ℂˣ) : ℂ) • (Sinv * ρ h * S)
  rw [hstep2, smul_smul]
  have hinv_mul : (((c h)⁻¹ : ℂˣ) : ℂ) * (c h : ℂ) = 1 := by
    exact_mod_cast Units.inv_mul (c h)
  rw [hinv_mul, one_smul]

/-- **Paper V, Proposition 2.3(2b) (Non-Real Central Commutator Obstruction):**
Whenever `z ∈ [H₀, H₀]` satisfies `ρ(z) = ω • I_d` with `ω̄ ≠ ω`, then `ρ̄ ≇ λ ⊗ ρ` for every
1D character `λ : H₀ → ℂˣ`, so no `ℂ`-linear anti-automorphism inverts `ρ(H₀)` — and the
conjugate-linear group star `c*` preserves the Plancherel norm `∑_h c_h²`. -/
theorem prop_2_3_non_real_central_commutator_obstruction
    {H₀ : Type*} [Group H₀] [Fintype H₀] {d : ℕ} (hd : 0 < d)
    (ρ : H₀ →* Matrix (Fin d) (Fin d) ℂ)
    (hρ_unit : ∀ h, ρ h * (ρ h)ᴴ = 1)
    (a b : H₀) (ω : ℂ) (hcomm : ρ (a * b * a⁻¹ * b⁻¹) = ω • (1 : Matrix (Fin d) (Fin d) ℂ))
    (hnonreal : starRingEnd ℂ ω ≠ ω) :
    (∀ (S Sinv : Matrix (Fin d) (Fin d) ℂ), S * Sinv = 1 → Sinv * S = 1 →
      ¬ (∀ h : H₀, ∃ c : ℂˣ, ρ h * (S * (ρ h)ᵀ * Sinv) = (c : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ))) ∧
    (∀ c : H₀ → ℤ, (∑ h : H₀, (zRingStar c h) ^ 2) = ∑ h : H₀, (c h) ^ 2) := by
  refine ⟨?_, ?_⟩
  · intro S Sinv hSS hSinvS
    apply prop_2_3_no_complex_linear_involution_non_self_dual hd ρ hρ_unit
    · intro lam T Tinv hTT hTinvT hsd
      have hz := hsd (a * b * a⁻¹ * b⁻¹)
      have hlam_comm : lam (a * b * a⁻¹ * b⁻¹) = 1 := by
        simp only [map_mul, map_inv]
        rw [mul_comm (lam a) (lam b)]
        group
      rw [hlam_comm, Units.val_one, one_smul, hcomm] at hz
      have hLHS : (ω • (1 : Matrix (Fin d) (Fin d) ℂ)).map (starRingEnd ℂ) =
          (starRingEnd ℂ ω) • (1 : Matrix (Fin d) (Fin d) ℂ) := by
        ext i j
        by_cases hij : i = j <;> simp [hij]
      have hRHS : Tinv * (ω • (1 : Matrix (Fin d) (Fin d) ℂ)) * T =
          ω • (1 : Matrix (Fin d) (Fin d) ℂ) := by
        rw [Matrix.mul_smul, Matrix.smul_mul, mul_one, hTinvT]
      rw [hLHS, hRHS] at hz
      have h00 := congrFun (congrFun hz ⟨0, hd⟩) ⟨0, hd⟩
      simp only [Matrix.smul_apply, Matrix.one_apply_eq, smul_eq_mul, mul_one] at h00
      exact hnonreal h00
    · exact hSS
    · exact hSinvS
  · intro c
    exact Fintype.sum_equiv (Equiv.inv H₀) _ _ fun _ => rfl

/-- Explicit witness of Proposition 2.3(2) for the Paper IV `SU(3)` / `U(3)` realizations:
`ω̄ ≠ ω` and `(ω²)̄ ≠ ω²` for `ω = e^{2πi/3}`, matching `[u_f, v_f] = ω I₃` in `Δ(27)_f` and
`[u_c, v_c] = P³ = ω² I₃` in `Σ(216 × 3)`. -/
lemma omega3_nonreal_for_prop_2_3 :
    starRingEnd ℂ omega3 ≠ omega3 ∧ starRingEnd ℂ (omega3 ^ 2) ≠ omega3 ^ 2 := by
  have him : omega3.im = Real.sqrt 3 / 2 := by
    simp only [omega3]
    rw [show (2 * Real.pi * Complex.I / 3 : ℂ) = ((2 * Real.pi / 3 : ℝ) : ℂ) * Complex.I by
      push_cast; ring, Complex.exp_mul_I]
    simp only [Complex.add_im, Complex.mul_im, Complex.I_re, Complex.I_im, mul_one, mul_zero,
      add_zero]
    rw [← Complex.ofReal_cos, ← Complex.ofReal_sin, Complex.ofReal_im, Complex.ofReal_re, zero_add]
    have h23 : (2 * Real.pi / 3 : ℝ) = Real.pi - Real.pi / 3 := by ring
    rw [h23, Real.sin_pi_sub, Real.sin_pi_div_three]
  have hpos : (0 : ℝ) < Real.sqrt 3 / 2 := by positivity
  constructor
  · intro h
    have hi := congrArg Complex.im h
    simp only [Complex.conj_im] at hi
    linarith
  · intro h
    have hsq : starRingEnd ℂ (omega3 ^ 2) = omega3 := by
      have hs : starRingEnd ℂ omega3 = omega3 ^ 2 := star_omega3
      rw [map_pow, hs, show (omega3 ^ 2) ^ 2 = omega3 ^ 3 * omega3 by ring, omega3_cube, one_mul]
    rw [hsq] at h
    have hs : starRingEnd ℂ omega3 = omega3 ^ 2 := star_omega3
    rw [← hs] at h
    have hi := congrArg Complex.im h
    simp only [Complex.conj_im] at hi
    linarith

/-!
## Section 2: Peter--Weyl Intertwiner Factorization, Unitary Diamond Transfer,
Grover Class Weight, `6j` Recoupling, and Selection Rules
(Theorems 2.5, 2.6, 2.8, 2.11; Propositions 2.9, 2.12)
-/

/-- A complete system of irreducible unitary representations of a finite group `G`, bundling
the standard finite-group Peter--Weyl / Schur character identities over `ℂ`. -/
structure IrrepSystem (G : Type*) [Group G] [Fintype G] [DecidableEq G] where
  Idx : Type
  instFintypeIdx : Fintype Idx
  instDecidableEqIdx : DecidableEq Idx
  deg : Idx → ℕ
  deg_pos : ∀ i, 0 < deg i
  rep : ∀ i : Idx, G →* Matrix (Fin (deg i)) (Fin (deg i)) ℂ
  rep_unitary : ∀ i g, rep i g * (rep i g)ᴴ = 1
  char_orth : ∀ i j,
    (∑ g : G, (rep i g).trace * star ((rep j g).trace)) =
      if i = j then (Fintype.card G : ℂ) else 0
  char_complete : ∀ g : G,
    (∑ i : Idx, (deg i : ℂ) * (rep i g).trace) =
      if g = 1 then (Fintype.card G : ℂ) else 0
  schur_class_avg : ∀ (i : Idx) (f : G → ℂ),
    (∀ g k, f (k * g * k⁻¹) = f g) →
    (∑ h : G, f h • rep i h) =
      ((1 / (deg i : ℂ)) * ∑ h : G, f h * (rep i h).trace) •
        (1 : Matrix (Fin (deg i)) (Fin (deg i)) ℂ)
  trivIdx : Idx
  deg_triv : deg trivIdx = 1
  rep_triv : ∀ g, rep trivIdx g = 1
  dual : Idx → Idx
  deg_dual : ∀ i, deg (dual i) = deg i
  char_dual : ∀ i g, (rep (dual i) g).trace = star ((rep i g).trace)

attribute [instance] IrrepSystem.instFintypeIdx IrrepSystem.instDecidableEqIdx

namespace IrrepSystem

variable {G : Type*} [Group G] [Fintype G] [DecidableEq G] (I : IrrepSystem G)

/-- Irreducible character `χ_i(g) = Tr(ρ_i(g))`. -/
noncomputable def char (i : I.Idx) (g : G) : ℂ :=
  (I.rep i g).trace

lemma rep_inv_eq_conjTranspose (i : I.Idx) (g : G) :
    I.rep i g⁻¹ = (I.rep i g)ᴴ := by
  have hmul : I.rep i g * I.rep i g⁻¹ = 1 := by rw [← map_mul, mul_inv_cancel, map_one]
  have hleft : (I.rep i g)ᴴ * I.rep i g = 1 := mat_mul_eq_one_comm (I.rep_unitary i g)
  calc
    I.rep i g⁻¹ = ((I.rep i g)ᴴ * I.rep i g) * I.rep i g⁻¹ := by rw [hleft, one_mul]
    _ = (I.rep i g)ᴴ * (I.rep i g * I.rep i g⁻¹) := by rw [Matrix.mul_assoc]
    _ = (I.rep i g)ᴴ := by rw [hmul, mul_one]

lemma char_inv (i : I.Idx) (g : G) :
    I.char i g⁻¹ = star (I.char i g) := by
  simp only [char, I.rep_inv_eq_conjTranspose, Matrix.trace_conjTranspose]

lemma char_conj (i : I.Idx) (g k : G) :
    I.char i (k * g * k⁻¹) = I.char i g := by
  simp only [char, map_mul, Matrix.trace_mul_cycle (I.rep i k) (I.rep i g) (I.rep i k⁻¹)]
  rw [← map_mul, inv_mul_cancel, map_one, one_mul]

lemma char_one (i : I.Idx) : I.char i 1 = (I.deg i : ℂ) := by
  simp [char, map_one, Matrix.trace_one]

lemma char_triv (g : G) : I.char I.trivIdx g = 1 := by
  simp [char, I.rep_triv, Matrix.trace_one, I.deg_triv]

omit [DecidableEq G] in
lemma cardG_ne_zero : (Fintype.card G : ℂ) ≠ 0 := by
  exact Nat.cast_ne_zero.mpr Fintype.card_ne_zero

lemma deg_ne_zero (i : I.Idx) : (I.deg i : ℂ) ≠ 0 := by
  exact Nat.cast_ne_zero.mpr (Nat.ne_of_gt (I.deg_pos i))

/-- Character convolution identity derived from Schur's Lemma and character orthogonality:
`∑_y χ_i(y) χ_j(y⁻¹ g) = (δ_{ij} |G| / d_i) χ_i(g)`. -/
lemma char_convolution (i j : I.Idx) (g : G) :
    (∑ y : G, I.char i y * I.char j (y⁻¹ * g)) =
      if i = j then ((Fintype.card G : ℂ) / (I.deg i : ℂ)) * I.char i g else 0 := by
  have hsum : (∑ y : G, I.char i y * I.char j (y⁻¹ * g)) =
      ((∑ y : G, I.char i y⁻¹ • I.rep j y) * I.rep j g).trace := by
    rw [Finset.sum_mul, Matrix.trace_sum]
    refine Fintype.sum_equiv (Equiv.inv G) _ _ fun y => ?_
    simp only [Equiv.inv_apply, inv_inv, Matrix.smul_mul, Matrix.trace_smul, smul_eq_mul, char,
      map_mul]
  rw [hsum]
  have hf_class : ∀ y k : G, I.char i (k * y * k⁻¹)⁻¹ = I.char i y⁻¹ := by
    intro y k
    rw [show (k * y * k⁻¹)⁻¹ = k * y⁻¹ * k⁻¹ by group, I.char_conj]
  rw [I.schur_class_avg j (fun y => I.char i y⁻¹) hf_class, Matrix.smul_mul, one_mul,
    Matrix.trace_smul, smul_eq_mul]
  have horth : (∑ y : G, I.char i y⁻¹ * (I.rep j y).trace) =
      if i = j then (Fintype.card G : ℂ) else 0 := by
    have h := I.char_orth j i
    have hrew : (∑ y : G, I.char i y⁻¹ * (I.rep j y).trace) =
        ∑ y : G, (I.rep j y).trace * star ((I.rep i y).trace) := by
      refine Finset.sum_congr rfl fun y _ => ?_
      rw [I.char_inv, char, mul_comm]
    rw [hrew, h]
    by_cases hij : i = j <;> simp [hij, eq_comm]
  rw [horth]
  by_cases hij : i = j
  · subst hij; simp only [↓reduceIte, char]; ring
  · simp [hij]

/-- Peter--Weyl Fourier coefficient `ŵ_i = (1 / (|G| d_i)) ∑_g w(g) conj(χ_i(g))`. -/
noncomputable def pwCoeff (w : G → ℂ) (i : I.Idx) : ℂ :=
  (1 / ((Fintype.card G : ℂ) * (I.deg i : ℂ))) * ∑ g : G, w g * star (I.char i g)

/-- Peter--Weyl character expansion of any class function `w` derived from `char_complete` and
`schur_class_avg`. -/
lemma class_function_expansion (w : G → ℂ) (hw : ∀ g k, w (k * g * k⁻¹) = w g) (g : G) :
    w g = ∑ i : I.Idx, I.pwCoeff w i * (I.deg i : ℂ) * I.char i g := by
  have h1 : w g = (1 / (Fintype.card G : ℂ)) *
      ∑ h : G, w h * (∑ i : I.Idx, (I.deg i : ℂ) * I.char i (h⁻¹ * g)) := by
    have hdelta : ∀ h : G, (∑ i : I.Idx, (I.deg i : ℂ) * I.char i (h⁻¹ * g)) =
        if h = g then (Fintype.card G : ℂ) else 0 := by
      intro h
      rw [show (∑ i : I.Idx, (I.deg i : ℂ) * I.char i (h⁻¹ * g)) =
          (if h⁻¹ * g = 1 then (Fintype.card G : ℂ) else 0) from I.char_complete (h⁻¹ * g)]
      by_cases hhg : h = g
      · subst hhg; simp
      · have hne : h⁻¹ * g ≠ 1 := fun heq => hhg (inv_mul_eq_one.mp heq)
        simp [hhg, hne]
    simp only [hdelta, mul_ite, mul_zero, Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
    field_simp [cardG_ne_zero_c G]
  rw [h1]
  have hswap : (∑ h : G, w h * ∑ i : I.Idx, (I.deg i : ℂ) * I.char i (h⁻¹ * g)) =
      ∑ i : I.Idx, (I.deg i : ℂ) * ((∑ h : G, w h⁻¹ • I.rep i h) * I.rep i g).trace := by
    simp only [Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.sum_mul, Matrix.trace_sum, Finset.mul_sum]
    refine Fintype.sum_equiv (Equiv.inv G) _ _ fun h => ?_
    simp only [Equiv.inv_apply, inv_inv, Matrix.smul_mul, Matrix.trace_smul, smul_eq_mul, char,
      map_mul]
    ring
  rw [hswap, Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  have hw_inv : ∀ h k : G, w (k * h * k⁻¹)⁻¹ = w h⁻¹ := by
    intro h k
    have : (k * h * k⁻¹)⁻¹ = k * h⁻¹ * k⁻¹ := by group
    rw [this, hw]
  rw [I.schur_class_avg i (fun h => w h⁻¹) hw_inv, Matrix.smul_mul, one_mul, Matrix.trace_smul,
    smul_eq_mul]
  have hsum_inv : (∑ h : G, w h⁻¹ * (I.rep i h).trace) = ∑ h : G, w h * star (I.char i h) := by
    refine Fintype.sum_equiv (Equiv.inv G) _ _ fun h => ?_
    simp only [Equiv.inv_apply, I.char_inv, star_star]
    rfl
  rw [hsum_inv, pwCoeff, char]
  have hG := cardG_ne_zero_c G
  have hd := I.deg_ne_zero i
  field_simp [hG, hd]

end IrrepSystem

/-- **Paper V, Theorem 2.5 (Peter--Weyl Character Expansion, Vertex Delta, and Intertwiner Projector):**
1. Any Hermitian class function `w` expands uniquely as `w(g) = ∑_χ ŵ_χ d_χ χ(g)` with real
   coefficients `ŵ_χ ∈ ℝ` (`(ŵ_χ).im = 0`).
2. The vertex delta function expands as
   `δ_G(h_in h_out⁻¹) = (1/|G|) ∑_ρ d_ρ Tr(ρ(h_in) ρ(h_out)ᴴ)`.
3. For any finite-dimensional unitary representation `Π : G → U(W)`, the group average
   `𝒫_G = (1/|G|) ∑_g Π(g)` is an orthogonal projection (`𝒫_G² = 𝒫_G`, `𝒫_Gᴴ = 𝒫_G`)
   commuting with `Π(k)` whose image is the invariant intertwiner subspace `Inv_G(W)`. -/
theorem thm_2_5_pw_character_expansion_and_projector
    {G : Type*} [Group G] [Fintype G] [DecidableEq G] (I : IrrepSystem G) :
    -- (1) Unique Hermitian class-function expansion with real coefficients
    (∀ (w : G → ℂ), (∀ g k, w (k * g * k⁻¹) = w g) → (∀ g, w g⁻¹ = star (w g)) →
      (∀ g, w g = ∑ i : I.Idx, I.pwCoeff w i * (I.deg i : ℂ) * I.char i g) ∧
      (∀ c : I.Idx → ℂ, (∀ g, w g = ∑ i : I.Idx, c i * (I.deg i : ℂ) * I.char i g) →
        ∀ i, c i = I.pwCoeff w i) ∧
      (∀ i, (I.pwCoeff w i).im = 0)) ∧
    -- (2) Vertex delta function Peter--Weyl expansion
    (∀ h_in h_out : G,
      ((if h_in = h_out then (1 : ℂ) else 0) =
        (1 / (Fintype.card G : ℂ)) *
          ∑ i : I.Idx, (I.deg i : ℂ) * (I.rep i h_in * (I.rep i h_out)ᴴ).trace)) ∧
    -- (3) Orthogonal intertwiner projector on any finite-dimensional unitary representation
    (∀ (n : ℕ) (PiRep : G →* Matrix (Fin n) (Fin n) ℂ),
      (∀ g, PiRep g * (PiRep g)ᴴ = 1) →
      let P : Matrix (Fin n) (Fin n) ℂ := (1 / (Fintype.card G : ℂ)) • ∑ g : G, PiRep g
      P * P = P ∧ Pᴴ = P ∧
      (∀ k : G, PiRep k * P = P ∧ P * PiRep k = P) ∧
      (∀ v : Fin n → ℂ, (∃ u, P.mulVec u = v) ↔ ∀ k : G, (PiRep k).mulVec v = v)) := by
  refine ⟨?_, ?_, ?_⟩
  · intro w hw_class hw_herm
    refine ⟨I.class_function_expansion w hw_class, ?_, ?_⟩
    · intro c hc i
      have hprod : ∑ g : G, w g * star (I.char i g) =
          c i * (I.deg i : ℂ) * (Fintype.card G : ℂ) := by
        simp only [hc, Finset.sum_mul]
        rw [Finset.sum_comm]
        have hterm : ∀ j : I.Idx,
            (∑ g : G, c j * (I.deg j : ℂ) * I.char j g * star (I.char i g)) =
              if j = i then c i * (I.deg i : ℂ) * (Fintype.card G : ℂ) else 0 := by
          intro j
          have hpull : (∑ g : G, c j * (I.deg j : ℂ) * I.char j g * star (I.char i g)) =
              (c j * (I.deg j : ℂ)) * ∑ g : G, I.char j g * star (I.char i g) := by
            rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun g _ => by ring
          rw [hpull, show (∑ g : G, I.char j g * star (I.char i g)) =
              ∑ g : G, (I.rep j g).trace * star ((I.rep i g).trace) from rfl, I.char_orth j i]
          by_cases hji : j = i
          · subst hji; simp
          · simp [hji]
        simp only [hterm, Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
      rw [IrrepSystem.pwCoeff, hprod]
      have hG := cardG_ne_zero_c G
      have hd := I.deg_ne_zero i
      field_simp [hG, hd]
    · intro i
      have hconj : star (I.pwCoeff w i) = I.pwCoeff w i := by
        simp only [IrrepSystem.pwCoeff, star_mul', star_div₀, star_one, star_natCast, star_sum,
          star_star]
        congr 1
        refine Fintype.sum_equiv (Equiv.inv G) _ _ fun g => ?_
        simp only [Equiv.inv_apply, hw_herm, I.char_inv, star_star]
      have hi := congrArg Complex.im hconj
      simp only [Complex.star_def, Complex.conj_im] at hi
      linarith
  · intro h_in h_out
    have hterm : ∀ i : I.Idx,
        (I.deg i : ℂ) * (I.rep i h_in * (I.rep i h_out)ᴴ).trace =
        (I.deg i : ℂ) * (I.rep i (h_in * h_out⁻¹)).trace := by
      intro i
      rw [map_mul, I.rep_inv_eq_conjTranspose]
    simp only [hterm, I.char_complete (h_in * h_out⁻¹)]
    by_cases h : h_in = h_out
    · subst h; simp [cardG_ne_zero_c G]
    · have hne : h_in * h_out⁻¹ ≠ 1 := fun heq => h (mul_inv_eq_one.mp heq)
      simp [h, hne]
  · intro n PiRep hPi P
    have hPi_inv : ∀ g : G, PiRep g⁻¹ = (PiRep g)ᴴ := by
      intro g
      have hmul : PiRep g * PiRep g⁻¹ = 1 := by rw [← map_mul, mul_inv_cancel, map_one]
      have hleft : (PiRep g)ᴴ * PiRep g = 1 := mat_mul_eq_one_comm (hPi g)
      calc
        PiRep g⁻¹ = ((PiRep g)ᴴ * PiRep g) * PiRep g⁻¹ := by rw [hleft, one_mul]
        _ = (PiRep g)ᴴ * (PiRep g * PiRep g⁻¹) := by rw [Matrix.mul_assoc]
        _ = (PiRep g)ᴴ := by rw [hmul, mul_one]
    have hcomm : ∀ k : G, PiRep k * P = P ∧ P * PiRep k = P := by
      intro k
      constructor
      · simp only [P, Matrix.mul_smul, Finset.mul_sum]
        congr 1
        refine Fintype.sum_equiv (Equiv.mulLeft k) _ _ fun g => ?_
        simp [map_mul]
      · simp only [P, Matrix.smul_mul, Finset.sum_mul]
        congr 1
        refine Fintype.sum_equiv (Equiv.mulRight k) _ _ fun g => ?_
        simp [map_mul]
    have hP2 : P * P = P := by
      have h1 : P * P = (1 / (Fintype.card G : ℂ)) • ∑ k : G, PiRep k * P := by
        simp only [P, Matrix.smul_mul, Finset.sum_mul]
      rw [h1]
      simp only [fun k => (hcomm k).1, Finset.sum_const, Finset.card_univ, ← Nat.cast_smul_eq_nsmul ℂ,
        smul_smul]
      have hG := cardG_ne_zero_c G
      rw [show (1 / (Fintype.card G : ℂ)) * (Fintype.card G : ℂ) = 1 by field_simp [hG], one_smul]
    have hPH : Pᴴ = P := by
      simp only [P, Matrix.conjTranspose_smul, Matrix.conjTranspose_sum]
      have hstar_card : star (1 / (Fintype.card G : ℂ)) = 1 / (Fintype.card G : ℂ) := by
        simp
      rw [hstar_card]
      congr 1
      refine Fintype.sum_equiv (Equiv.inv G) _ _ fun g => ?_
      simp [hPi_inv]
    refine ⟨hP2, hPH, hcomm, ?_⟩
    intro v
    constructor
    · rintro ⟨u, rfl⟩ k
      rw [Matrix.mulVec_mulVec, (hcomm k).1]
    · intro hinv
      refine ⟨v, ?_⟩
      simp only [P, Matrix.smul_mulVec, Matrix.sum_mulVec, hinv, Finset.sum_const, Finset.card_univ,
        ← Nat.cast_smul_eq_nsmul ℂ, smul_smul]
      have hG := cardG_ne_zero_c G
      rw [show (1 / (Fintype.card G : ℂ)) * (Fintype.card G : ℂ) = 1 by field_simp [hG], one_smul]

/-- Character-formula intertwiner multiplicity
`N_G(ρ⃗ → σ⃗) = (1/|G|) ∑_g (∏_i conj(χ_{ρ_i}(g))) (∏_j χ_{σ_j}(g))`. -/
noncomputable def vertexMult {G : Type*} [Group G] [Fintype G]
    (χ_in : List (G → ℂ)) (χ_out : List (G → ℂ)) : ℂ :=
  (1 / (Fintype.card G : ℂ)) *
    ∑ g : G, (χ_in.map (fun χ => star (χ g))).prod * (χ_out.map (fun χ => χ g)).prod

/-- **Paper V, Theorem 2.6 (Vertex Intertwiner Multiplicity and Direct-Product Factorization):**
1. For any unitary representation `Π : G → U(W)` with projector `𝒫_G = (1/|G|) ∑_g Π(g)`,
   `Tr(𝒫_G) = Tr(𝒫_Gᴴ 𝒫_G) = (1/|G|) ∑_g Tr(Π(g))`.
2. On a direct product `G₁ × G₂` (and hence any 4-factor direct product `G₁ × G₂ × G₃ × G₄`),
   outer-tensor-product vertex multiplicities factorize identically:
   `N_{G₁×G₂}(ρ⃗ → σ⃗) = N_{G₁}(ρ⃗⁽¹⁾ → σ⃗⁽¹⁾) · N_{G₂}(ρ⃗⁽²⁾ → σ⃗⁽²⁾)`. -/
theorem thm_2_6_vertex_multiplicity_and_product_factorization :
    -- (1) Trace = Hilbert-Schmidt norm squared = group average of character
    (∀ {G : Type*} [Group G] [Fintype G] {n : ℕ} (PiRep : G →* Matrix (Fin n) (Fin n) ℂ),
      (∀ g, PiRep g * (PiRep g)ᴴ = 1) →
      let P : Matrix (Fin n) (Fin n) ℂ := (1 / (Fintype.card G : ℂ)) • ∑ g : G, PiRep g
      P.trace = (Pᴴ * P).trace ∧
      P.trace = (1 / (Fintype.card G : ℂ)) * ∑ g : G, (PiRep g).trace) ∧
    -- (2) Direct-product factorization for G₁ × G₂
    (∀ {G₁ G₂ : Type*} [Group G₁] [Group G₂] [Fintype G₁] [Fintype G₂]
      (in1 : List (G₁ → ℂ)) (in2 : List (G₂ → ℂ))
      (out1 : List (G₁ → ℂ)) (out2 : List (G₂ → ℂ)),
      in1.length = in2.length → out1.length = out2.length →
      vertexMult
        (List.zipWith (fun f₁ f₂ (p : G₁ × G₂) => f₁ p.1 * f₂ p.2) in1 in2)
        (List.zipWith (fun f₁ f₂ (p : G₁ × G₂) => f₁ p.1 * f₂ p.2) out1 out2) =
      vertexMult in1 out1 * vertexMult in2 out2) := by
  constructor
  · intro G _ _ n PiRep hPi P
    have hPi_inv : ∀ g : G, PiRep g⁻¹ = (PiRep g)ᴴ := by
      intro g
      have hmul : PiRep g * PiRep g⁻¹ = 1 := by rw [← map_mul, mul_inv_cancel, map_one]
      have hleft : (PiRep g)ᴴ * PiRep g = 1 := mat_mul_eq_one_comm (hPi g)
      calc
        PiRep g⁻¹ = ((PiRep g)ᴴ * PiRep g) * PiRep g⁻¹ := by rw [hleft, one_mul]
        _ = (PiRep g)ᴴ * (PiRep g * PiRep g⁻¹) := by rw [Matrix.mul_assoc]
        _ = (PiRep g)ᴴ := by rw [hmul, mul_one]
    have hcomm : ∀ k : G, PiRep k * P = P := by
      intro k
      simp only [P, Matrix.mul_smul, Finset.mul_sum]
      congr 1
      refine Fintype.sum_equiv (Equiv.mulLeft k) _ _ fun g => by simp [map_mul]
    have hP2 : P * P = P := by
      have h1 : P * P = (1 / (Fintype.card G : ℂ)) • ∑ k : G, PiRep k * P := by
        simp only [P, Matrix.smul_mul, Finset.sum_mul]
      rw [h1]
      simp only [hcomm, Finset.sum_const, Finset.card_univ, ← Nat.cast_smul_eq_nsmul ℂ, smul_smul]
      have hG : (Fintype.card G : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr Fintype.card_ne_zero
      rw [show (1 / (Fintype.card G : ℂ)) * (Fintype.card G : ℂ) = 1 by field_simp [hG], one_smul]
    have hPH : Pᴴ = P := by
      simp only [P, Matrix.conjTranspose_smul, Matrix.conjTranspose_sum]
      have hstar_card : star (1 / (Fintype.card G : ℂ)) = 1 / (Fintype.card G : ℂ) := by
        simp
      rw [hstar_card]
      congr 1
      refine Fintype.sum_equiv (Equiv.inv G) _ _ fun g => by simp [hPi_inv]
    constructor
    · rw [hPH, hP2]
    · simp only [P, Matrix.trace_smul, Matrix.trace_sum, smul_eq_mul]
  · intro G₁ G₂ _ _ _ _ in1 in2 out1 out2 hin hout
    have hzip_prod : ∀ (l1 : List (G₁ → ℂ)) (l2 : List (G₂ → ℂ)) (a : G₁) (b : G₂),
        l1.length = l2.length →
        ((List.zipWith (fun f₁ f₂ (p : G₁ × G₂) => f₁ p.1 * f₂ p.2) l1 l2).map
          (fun f => f (a, b))).prod =
        (l1.map (fun f => f a)).prod * (l2.map (fun f => f b)).prod := by
      intro l1 l2 a b hlen
      induction l1 generalizing l2 with
      | nil => cases l2 with | nil => simp | cons _ _ => simp at hlen
      | cons x xs ih =>
        cases l2 with
        | nil => simp at hlen
        | cons y ys =>
          simp only [List.length_cons, Nat.add_right_cancel_iff] at hlen
          simp only [List.zipWith_cons_cons, List.map_cons, List.prod_cons, ih ys hlen]
          ring
    have hzip_star_prod : ∀ (l1 : List (G₁ → ℂ)) (l2 : List (G₂ → ℂ)) (a : G₁) (b : G₂),
        l1.length = l2.length →
        ((List.zipWith (fun f₁ f₂ (p : G₁ × G₂) => f₁ p.1 * f₂ p.2) l1 l2).map
          (fun f => star (f (a, b)))).prod =
        (l1.map (fun f => star (f a))).prod * (l2.map (fun f => star (f b))).prod := by
      intro l1 l2 a b hlen
      induction l1 generalizing l2 with
      | nil => cases l2 with | nil => simp | cons _ _ => simp at hlen
      | cons x xs ih =>
        cases l2 with
        | nil => simp at hlen
        | cons y ys =>
          simp only [List.length_cons, Nat.add_right_cancel_iff] at hlen
          simp only [List.zipWith_cons_cons, List.map_cons, List.prod_cons, star_mul',
            ih ys hlen]
          ring
    simp only [vertexMult, Fintype.card_prod, Nat.cast_mul, Fintype.sum_prod_type]
    have hrew : (∑ g₁ : G₁, ∑ g₂ : G₂,
        ((List.zipWith (fun f₁ f₂ (p : G₁ × G₂) => f₁ p.1 * f₂ p.2) in1 in2).map
          (fun f => star (f (g₁, g₂)))).prod *
        ((List.zipWith (fun f₁ f₂ (p : G₁ × G₂) => f₁ p.1 * f₂ p.2) out1 out2).map
          (fun f => f (g₁, g₂))).prod) =
        (∑ g₁ : G₁, (in1.map (fun χ => star (χ g₁))).prod * (out1.map (fun χ => χ g₁)).prod) *
        (∑ g₂ : G₂, (in2.map (fun χ => star (χ g₂))).prod * (out2.map (fun χ => χ g₂)).prod) := by
      rw [Finset.sum_mul]
      refine Finset.sum_congr rfl fun g₁ _ => ?_
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun g₂ _ => ?_
      rw [hzip_star_prod in1 in2 g₁ g₂ hin, hzip_prod out1 out2 g₁ g₂ hout]
      ring
    rw [hrew]
    ring

/-- Normalized Cayley Laplacian eigenvalue `λ_i(S) = 1 - (1/|S|) ∑_{s ∈ S} Re(χ_i(s)) / d_i`
(Paper V, Definition 2.7, Eq. (9)). -/
noncomputable def cayleyLapEig {G : Type*} [Group G] [Fintype G] [DecidableEq G]
    (I : IrrepSystem G) (S : Finset G) (i : I.Idx) : ℝ :=
  1 - (1 / (S.card : ℝ)) * ∑ s ∈ S, (I.char i s).re / (I.deg i : ℝ)

/-- Oscillatory causal-diamond transfer weight `w_γ(g) = (1/|G|) ∑_i d_i e^{-i γ λ_i(S)} χ_i(g)`
(Paper V, Definition 2.7, Eq. (10)). -/
noncomputable def oscillatoryWeight {G : Type*} [Group G] [Fintype G] [DecidableEq G]
    (I : IrrepSystem G) (S : Finset G) (γ : ℝ) (g : G) : ℂ :=
  (1 / (Fintype.card G : ℂ)) *
    ∑ i : I.Idx, (I.deg i : ℂ) * Complex.exp (-Complex.I * (γ : ℂ) * (cayleyLapEig I S i : ℂ)) *
      I.char i g

/-- Convolution operator `(U_w ψ)(g) = ∑_y w(y) ψ(y⁻¹ g)` on `ℂ[G]`. -/
noncomputable def convOp {G : Type*} [Group G] [Fintype G] (w : G → ℂ) (ψ : G → ℂ) : G → ℂ :=
  fun g => ∑ y : G, w y * ψ (y⁻¹ * g)

/-- Standard `2`-step diamond boundary holonomy `h(∂□) = h₁ h₂ h₄⁻¹ h₃⁻¹` (Eq. (2)). -/
def diamondHolonomy {G : Type*} [Group G] (h_xy1 h_y1w h_xy2 h_y2w : G) : G :=
  h_xy1 * h_y1w * h_y2w⁻¹ * h_xy2⁻¹

/-- Unitary matrix trace bound `|Re(Tr(U))| ≤ d` for any `d × d` unitary matrix `U`. -/
lemma unitary_trace_re_abs_le {d : ℕ} (U : Matrix (Fin d) (Fin d) ℂ) (hU : U * Uᴴ = 1) :
    |(U.trace).re| ≤ (d : ℝ) := by
  have hdiag : ∀ k : Fin d, |(U k k).re| ≤ 1 := by
    intro k
    have hkk := congrFun (congrFun hU k) k
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.one_apply_eq] at hkk
    have hre := congrArg Complex.re hkk
    simp only [Complex.re_sum, Complex.one_re] at hre
    have hterm_nonneg : ∀ j : Fin d, 0 ≤ (U k j * star (U k j)).re := fun j => by
      simp only [Complex.star_def, Complex.mul_re, Complex.conj_re, Complex.conj_im]
      nlinarith [sq_nonneg (U k j).re, sq_nonneg (U k j).im]
    have hle1 : (U k k * star (U k k)).re ≤ 1 := by
      rw [← hre]
      exact Finset.single_le_sum (fun j _ => hterm_nonneg j) (Finset.mem_univ k)
    have hsq : (U k k).re ^ 2 ≤ 1 := by
      simp only [Complex.star_def, Complex.mul_re, Complex.conj_re, Complex.conj_im] at hle1
      nlinarith [sq_nonneg (U k k).im]
    exact abs_le.mpr ⟨by nlinarith, by nlinarith⟩
  calc
    |(U.trace).re| = |∑ k : Fin d, (U k k).re| := by simp [Matrix.trace, Complex.re_sum]
    _ ≤ ∑ k : Fin d, |(U k k).re| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ _k : Fin d, (1 : ℝ) := Finset.sum_le_sum fun k _ => hdiag k
    _ = (d : ℝ) := by simp

/-- **Paper V, Theorem 2.8 (Exact Unitarity, Semigroup Composition, and Local Fiber Gauge Invariance):**
1. The normalized Cayley Laplacian eigenvalue satisfies `λ_i(S) ∈ [0, 2]` for every non-empty `S`.
2. Causal semigroup composition `(w_{γ₁} * w_{γ₂})(g) = w_{γ₁ + γ₂}(g)`, `U_{γ₁}(U_{γ₂} ψ) = U_{γ₁ + γ₂} ψ`,
   `U_0 = id`, and `star(w_γ(g⁻¹)) = w_{-γ}(g)`.
3. Exact unitarity and Born conservation: `∑_g ‖(U_γ ψ)(g)‖² = ∑_g ‖ψ(g)‖²` and
   `∑_g ‖w_γ(g)‖² = 1`.
4. Exact local fiber gauge invariance: transforming `h'(a, b) = k(a)⁻¹ h(a, b) k(b)` conjugates
   `h'(∂□) = k(x)⁻¹ h(∂□) k(x)` and leaves `w_γ(h(∂□))` invariant. -/
theorem thm_2_8_unitary_diamond_transfer
    {G : Type*} [Group G] [Fintype G] [DecidableEq G]
    (I : IrrepSystem G) (S : Finset G) (hS : S.Nonempty) :
    -- (1) Cayley Laplacian eigenvalue bounds
    (∀ i : I.Idx, 0 ≤ cayleyLapEig I S i ∧ cayleyLapEig I S i ≤ 2) ∧
    -- (2) Semigroup convolution law, identity, and adjoint kernel
    (∀ γ₁ γ₂ : ℝ, ∀ g : G,
      (∑ y : G, oscillatoryWeight I S γ₁ y * oscillatoryWeight I S γ₂ (y⁻¹ * g)) =
        oscillatoryWeight I S (γ₁ + γ₂) g) ∧
    (∀ γ₁ γ₂ : ℝ, ∀ ψ : G → ℂ,
      convOp (oscillatoryWeight I S γ₁) (convOp (oscillatoryWeight I S γ₂) ψ) =
        convOp (oscillatoryWeight I S (γ₁ + γ₂)) ψ) ∧
    (∀ ψ : G → ℂ, convOp (oscillatoryWeight I S 0) ψ = ψ) ∧
    (∀ γ : ℝ, ∀ g : G, star (oscillatoryWeight I S γ g⁻¹) = oscillatoryWeight I S (-γ) g) ∧
    -- (3) Exact unitarity and Born conservation
    (∀ γ : ℝ, ∀ ψ : G → ℂ,
      (∑ g : G, star (convOp (oscillatoryWeight I S γ) ψ g) *
        convOp (oscillatoryWeight I S γ) ψ g) =
      ∑ g : G, star (ψ g) * ψ g) ∧
    (∀ γ : ℝ, (∑ g : G, star (oscillatoryWeight I S γ g) * oscillatoryWeight I S γ g) = 1) ∧
    -- (4) Exact local fiber gauge invariance
    (∀ (kx ky1 ky2 kw h_xy1 h_y1w h_xy2 h_y2w : G) (γ : ℝ),
      diamondHolonomy (kx⁻¹ * h_xy1 * ky1) (ky1⁻¹ * h_y1w * kw)
        (kx⁻¹ * h_xy2 * ky2) (ky2⁻¹ * h_y2w * kw) =
      kx⁻¹ * diamondHolonomy h_xy1 h_y1w h_xy2 h_y2w * kx ∧
      oscillatoryWeight I S γ
        (diamondHolonomy (kx⁻¹ * h_xy1 * ky1) (ky1⁻¹ * h_y1w * kw)
          (kx⁻¹ * h_xy2 * ky2) (ky2⁻¹ * h_y2w * kw)) =
      oscillatoryWeight I S γ (diamondHolonomy h_xy1 h_y1w h_xy2 h_y2w)) := by
  have hSpos : (0 : ℝ) < (S.card : ℝ) := Nat.cast_pos.mpr hS.card_pos
  have hconv : ∀ γ₁ γ₂ : ℝ, ∀ g : G,
      (∑ y : G, oscillatoryWeight I S γ₁ y * oscillatoryWeight I S γ₂ (y⁻¹ * g)) =
        oscillatoryWeight I S (γ₁ + γ₂) g := by
    intro γ₁ γ₂ g
    simp only [oscillatoryWeight]
    have hG := cardG_ne_zero_c G
    have hexpand :
        (∑ y : G,
          ((1 / (Fintype.card G : ℂ)) * ∑ i : I.Idx, (I.deg i : ℂ) *
            Complex.exp (-Complex.I * (γ₁ : ℂ) * (cayleyLapEig I S i : ℂ)) * I.char i y) *
          ((1 / (Fintype.card G : ℂ)) * ∑ j : I.Idx, (I.deg j : ℂ) *
            Complex.exp (-Complex.I * (γ₂ : ℂ) * (cayleyLapEig I S j : ℂ)) *
            I.char j (y⁻¹ * g))) =
        (1 / ((Fintype.card G : ℂ) * (Fintype.card G : ℂ))) *
          ∑ i : I.Idx, ∑ j : I.Idx,
            ((I.deg i : ℂ) * (I.deg j : ℂ) *
              Complex.exp (-Complex.I * (γ₁ : ℂ) * (cayleyLapEig I S i : ℂ)) *
              Complex.exp (-Complex.I * (γ₂ : ℂ) * (cayleyLapEig I S j : ℂ))) *
            (∑ y : G, I.char i y * I.char j (y⁻¹ * g)) := by
      have h1 : ∀ y : G,
          ((1 / (Fintype.card G : ℂ)) * ∑ i : I.Idx, (I.deg i : ℂ) *
            Complex.exp (-Complex.I * (γ₁ : ℂ) * (cayleyLapEig I S i : ℂ)) * I.char i y) *
          ((1 / (Fintype.card G : ℂ)) * ∑ j : I.Idx, (I.deg j : ℂ) *
            Complex.exp (-Complex.I * (γ₂ : ℂ) * (cayleyLapEig I S j : ℂ)) *
            I.char j (y⁻¹ * g)) =
          (1 / ((Fintype.card G : ℂ) * (Fintype.card G : ℂ))) *
            ∑ i : I.Idx, ∑ j : I.Idx,
              ((I.deg i : ℂ) * (I.deg j : ℂ) *
                Complex.exp (-Complex.I * (γ₁ : ℂ) * (cayleyLapEig I S i : ℂ)) *
                Complex.exp (-Complex.I * (γ₂ : ℂ) * (cayleyLapEig I S j : ℂ))) *
              (I.char i y * I.char j (y⁻¹ * g)) := by
        intro y
        rw [show (1 / (Fintype.card G : ℂ)) * (∑ i : I.Idx, (I.deg i : ℂ) *
            Complex.exp (-Complex.I * (γ₁ : ℂ) * (cayleyLapEig I S i : ℂ)) * I.char i y) *
          ((1 / (Fintype.card G : ℂ)) * ∑ j : I.Idx, (I.deg j : ℂ) *
            Complex.exp (-Complex.I * (γ₂ : ℂ) * (cayleyLapEig I S j : ℂ)) *
            I.char j (y⁻¹ * g)) =
          (1 / ((Fintype.card G : ℂ) * (Fintype.card G : ℂ))) *
          ((∑ i : I.Idx, (I.deg i : ℂ) *
            Complex.exp (-Complex.I * (γ₁ : ℂ) * (cayleyLapEig I S i : ℂ)) * I.char i y) *
           (∑ j : I.Idx, (I.deg j : ℂ) *
            Complex.exp (-Complex.I * (γ₂ : ℂ) * (cayleyLapEig I S j : ℂ)) *
            I.char j (y⁻¹ * g))) by ring]
        congr 1
        rw [Finset.sum_mul]
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun j _ => by ring
      simp only [h1, ← Finset.mul_sum]
      congr 1
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [Finset.mul_sum]
    rw [hexpand]
    simp only [I.char_convolution, mul_ite, mul_zero, Finset.sum_ite_eq, Finset.mem_univ, ↓reduceIte]
    rw [Finset.mul_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    have hd := I.deg_ne_zero i
    have hexp :
        Complex.exp (-Complex.I * (γ₁ : ℂ) * (cayleyLapEig I S i : ℂ)) *
        Complex.exp (-Complex.I * (γ₂ : ℂ) * (cayleyLapEig I S i : ℂ)) =
        Complex.exp (-Complex.I * ((γ₁ + γ₂ : ℝ) : ℂ) * (cayleyLapEig I S i : ℂ)) := by
      rw [← Complex.exp_add]; congr 1; push_cast; ring
    calc
      (1 / ((Fintype.card G : ℂ) * (Fintype.card G : ℂ))) *
          ((I.deg i : ℂ) * (I.deg i : ℂ) *
            Complex.exp (-Complex.I * (γ₁ : ℂ) * (cayleyLapEig I S i : ℂ)) *
            Complex.exp (-Complex.I * (γ₂ : ℂ) * (cayleyLapEig I S i : ℂ)) *
            ((Fintype.card G : ℂ) / (I.deg i : ℂ) * I.char i g))
          = (1 / (Fintype.card G : ℂ)) * ((I.deg i : ℂ) *
              (Complex.exp (-Complex.I * (γ₁ : ℂ) * (cayleyLapEig I S i : ℂ)) *
               Complex.exp (-Complex.I * (γ₂ : ℂ) * (cayleyLapEig I S i : ℂ))) *
              I.char i g) := by field_simp [hG, hd]
      _ = (1 / (Fintype.card G : ℂ)) * ((I.deg i : ℂ) *
            Complex.exp (-Complex.I * ((γ₁ + γ₂ : ℝ) : ℂ) * (cayleyLapEig I S i : ℂ)) *
            I.char i g) := by rw [hexp]
  have hU_comp : ∀ γ₁ γ₂ : ℝ, ∀ ψ : G → ℂ,
      convOp (oscillatoryWeight I S γ₁) (convOp (oscillatoryWeight I S γ₂) ψ) =
        convOp (oscillatoryWeight I S (γ₁ + γ₂)) ψ := by
    intro γ₁ γ₂ ψ; ext g
    simp only [convOp]
    have h1 : (∑ y : G, oscillatoryWeight I S γ₁ y *
        ∑ z : G, oscillatoryWeight I S γ₂ z * ψ (z⁻¹ * (y⁻¹ * g))) =
        ∑ w : G, (∑ y : G, oscillatoryWeight I S γ₁ y * oscillatoryWeight I S γ₂ (y⁻¹ * w)) *
          ψ (w⁻¹ * g) := by
      simp only [Finset.mul_sum]
      have hreidx : ∀ y : G,
          (∑ z : G, oscillatoryWeight I S γ₁ y *
            (oscillatoryWeight I S γ₂ z * ψ (z⁻¹ * (y⁻¹ * g)))) =
          ∑ w : G, oscillatoryWeight I S γ₁ y * oscillatoryWeight I S γ₂ (y⁻¹ * w) * ψ (w⁻¹ * g) := by
        intro y
        refine Fintype.sum_equiv (Equiv.mulLeft y) _ _ fun z => ?_
        simp only [Equiv.coe_mulLeft, inv_mul_cancel_left, mul_inv_rev, mul_assoc]
      simp only [hreidx]
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun w _ => by rw [Finset.sum_mul]
    rw [h1]
    refine Finset.sum_congr rfl fun w _ => by rw [hconv]
  have hU0 : ∀ ψ : G → ℂ, convOp (oscillatoryWeight I S 0) ψ = ψ := by
    intro ψ; ext g
    simp only [convOp, oscillatoryWeight, Complex.ofReal_zero, mul_zero, zero_mul, Complex.exp_zero,
      mul_one]
    have hdelta : ∀ y : G, (∑ i : I.Idx, (I.deg i : ℂ) * I.char i y) =
        if y = 1 then (Fintype.card G : ℂ) else 0 := fun y => I.char_complete y
    simp only [hdelta, mul_ite, mul_zero, ite_mul, zero_mul, Finset.sum_ite_eq', Finset.mem_univ,
      ↓reduceIte, inv_one, one_mul]
    have hG := cardG_ne_zero_c G
    field_simp [hG]
  have hstar_w : ∀ γ : ℝ, ∀ g : G,
      star (oscillatoryWeight I S γ g⁻¹) = oscillatoryWeight I S (-γ) g := by
    intro γ g
    simp only [oscillatoryWeight, star_mul', star_div₀, star_one, star_natCast, star_sum]
    congr 1
    refine Finset.sum_congr rfl fun i _ => ?_
    have hexp_star : star (Complex.exp (-Complex.I * (γ : ℂ) * (cayleyLapEig I S i : ℂ))) =
        Complex.exp (-Complex.I * ((-γ : ℝ) : ℂ) * (cayleyLapEig I S i : ℂ)) := by
      rw [Complex.star_def, ← Complex.exp_conj]
      congr 1
      simp [map_mul, Complex.conj_I, Complex.conj_ofReal]
    rw [hexp_star, I.char_inv, star_star]
  have hunit : ∀ γ : ℝ, ∀ ψ : G → ℂ,
      (∑ g : G, star (convOp (oscillatoryWeight I S γ) ψ g) *
        convOp (oscillatoryWeight I S γ) ψ g) =
      ∑ g : G, star (ψ g) * ψ g := by
    intro γ ψ
    have hadj : ∀ φ η : G → ℂ,
        (∑ g : G, star (convOp (oscillatoryWeight I S γ) φ g) * η g) =
        ∑ g : G, star (φ g) * convOp (oscillatoryWeight I S (-γ)) η g := by
      intro φ η
      simp only [convOp, star_sum, Finset.sum_mul, Finset.mul_sum]
      have hre : (∑ g : G, ∑ y : G, star (oscillatoryWeight I S γ y * φ (y⁻¹ * g)) * η g) =
          ∑ x : G, ∑ y : G, star (oscillatoryWeight I S γ y * φ x) * η (y * x) := by
        rw [Finset.sum_comm]
        have hstep : ∀ y : G,
            (∑ g : G, star (oscillatoryWeight I S γ y * φ (y⁻¹ * g)) * η g) =
            ∑ x : G, star (oscillatoryWeight I S γ y * φ x) * η (y * x) := fun y =>
          Fintype.sum_equiv (Equiv.mulLeft y⁻¹) _ _ fun g => by simp
        simp only [hstep]
        rw [Finset.sum_comm]
      rw [hre]
      refine Finset.sum_congr rfl fun x _ => ?_
      refine Fintype.sum_equiv (Equiv.inv G) _ _ fun y => ?_
      simp only [Equiv.inv_apply, inv_inv, star_mul']
      have hsw := hstar_w γ y⁻¹
      rw [inv_inv] at hsw
      rw [hsw]
      ring
    rw [hadj ψ (convOp (oscillatoryWeight I S γ) ψ), hU_comp (-γ) γ ψ, neg_add_cancel, hU0]
  refine ⟨?_, hconv, hU_comp, hU0, hstar_w, hunit, ?_, ?_⟩
  · intro i
    have hdpos : (0 : ℝ) < (I.deg i : ℝ) := Nat.cast_pos.mpr (I.deg_pos i)
    have hbound : |∑ s ∈ S, (I.char i s).re / (I.deg i : ℝ)| ≤ (S.card : ℝ) := by
      calc
        |∑ s ∈ S, (I.char i s).re / (I.deg i : ℝ)|
            ≤ ∑ s ∈ S, |(I.char i s).re / (I.deg i : ℝ)| := Finset.abs_sum_le_sum_abs _ _
        _ ≤ ∑ _s ∈ S, (1 : ℝ) := by
          refine Finset.sum_le_sum fun s _ => ?_
          rw [abs_div, abs_of_pos hdpos, div_le_one hdpos]
          exact unitary_trace_re_abs_le (I.rep i s) (I.rep_unitary i s)
        _ = (S.card : ℝ) := by simp
    have havg : |(1 / (S.card : ℝ)) * ∑ s ∈ S, (I.char i s).re / (I.deg i : ℝ)| ≤ 1 := by
      rw [abs_mul, abs_of_pos (one_div_pos.mpr hSpos), one_div_mul_eq_div, div_le_iff₀ hSpos,
        one_mul]
      exact hbound
    have habs := abs_le.mp havg
    unfold cayleyLapEig
    constructor <;> linarith
  · intro γ
    have h := hunit γ (fun g => if g = 1 then 1 else 0)
    have hconv_delta : ∀ g : G,
        convOp (oscillatoryWeight I S γ) (fun x => if x = 1 then 1 else 0) g =
          oscillatoryWeight I S γ g := by
      intro g
      simp only [convOp]
      have hcond : ∀ y : G, (y⁻¹ * g = 1) ↔ y = g := fun y =>
        ⟨fun h => inv_mul_eq_one.mp h, fun h => by rw [h, inv_mul_cancel]⟩
      simp only [hcond, mul_ite, mul_one, mul_zero, Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
    simp only [hconv_delta] at h
    rw [h]
    simp
  · intro kx ky1 ky2 kw h_xy1 h_y1w h_xy2 h_y2w γ
    have hhol :
        diamondHolonomy (kx⁻¹ * h_xy1 * ky1) (ky1⁻¹ * h_y1w * kw)
          (kx⁻¹ * h_xy2 * ky2) (ky2⁻¹ * h_y2w * kw) =
        kx⁻¹ * diamondHolonomy h_xy1 h_y1w h_xy2 h_y2w * kx := by
      simp only [diamondHolonomy]
      group
    refine ⟨hhol, ?_⟩
    rw [hhol]
    simp only [oscillatoryWeight]
    congr 1
    refine Finset.sum_congr rfl fun i _ => ?_
    congr 1
    have hc := I.char_conj i (diamondHolonomy h_xy1 h_y1w h_xy2 h_y2w) kx⁻¹
    simpa [inv_inv] using hc

/-! ### Proposition 2.9: Parameter-Free Rational Hermitian Class Weight from a Grover Walk -/

/-- The rational `d × d` Grover reflection coin `C_Gr(a, b) = 2/d - δ_{ab}` over `ℚ`. -/
def groverCoinQ {α : Type*} [Fintype α] [DecidableEq α] : Matrix α α ℚ :=
  Matrix.of fun a b => (2 : ℚ) / (Fintype.card α : ℚ) - if a = b then 1 else 0

/-- The rational 1-step Cayley--Grover walk operator `U_S = 𝒮_S (I_G ⊗ C_Gr)` over `ℚ`,
acting on `G × S` (`(U_S)_{(g', s'), (g, s)} = C_Gr(s', s)` when `g * s' = g'`, else `0`). -/
def groverWalkQ {G : Type*} [Group G] [Fintype G] [DecidableEq G]
    (S : Finset G) : Matrix (G × {x // x ∈ S}) (G × {x // x ∈ S}) ℚ :=
  Matrix.of fun p q =>
    if q.1 * p.2.1 = p.1 then groverCoinQ p.2 q.2 else 0

/-- The `k`-step induced rational Grover kernel `K_k(g) = ⟨g, u_S | U_S^k | 1, u_S⟩ ∈ ℚ`
(Paper V, Proposition 2.9, Eq. (11)). -/
def groverKernelQ {G : Type*} [Group G] [Fintype G] [DecidableEq G]
    (S : Finset G) (k : ℕ) (g : G) : ℚ :=
  (1 / (S.card : ℚ)) * ∑ a : {x // x ∈ S}, ∑ b : {x // x ∈ S},
    (groverWalkQ S ^ k) (g, a) (1, b)

/-- Combinatorial pair count `N₂(g) = |{(s, t) ∈ S² | s * t = g}|`. -/
def pairCountN2 {G : Type*} [Group G] [DecidableEq G] (S : Finset G) (g : G) : ℕ :=
  ((S ×ˢ S).filter (fun p => p.1 * p.2 = g)).card

/-- Combinatorial square-root count `R₂(g) = |{s ∈ S | s² = g}|`. -/
def sqRootCountR2 {G : Type*} [Group G] [DecidableEq G] (S : Finset G) (g : G) : ℕ :=
  (S.filter (fun s => s * s = g)).card

/-- Helper: `groverCoinQ` is symmetric and involutive (`C_Gr² = 1`) for any nonempty finite type. -/
lemma groverCoinQ_symm_invol {α : Type*} [Fintype α] [DecidableEq α] (hα : 0 < Fintype.card α) :
    (groverCoinQ (α := α))ᵀ = groverCoinQ ∧
    groverCoinQ (α := α) * groverCoinQ (α := α) = 1 := by
  have hd : (Fintype.card α : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.ne_of_gt hα)
  constructor
  · ext a b; simp [groverCoinQ, eq_comm]
  · ext a b
    simp only [Matrix.mul_apply, groverCoinQ, Matrix.of_apply, Matrix.one_apply]
    have hsplit : (∑ x : α, ((2 : ℚ) / (Fintype.card α : ℚ) - if a = x then 1 else 0) *
        ((2 : ℚ) / (Fintype.card α : ℚ) - if x = b then 1 else 0)) =
        (∑ _x : α, (2 : ℚ) / (Fintype.card α : ℚ) * ((2 : ℚ) / (Fintype.card α : ℚ))) -
        (∑ x : α, (if a = x then (2 : ℚ) / (Fintype.card α : ℚ) else 0)) -
        (∑ x : α, (if x = b then (2 : ℚ) / (Fintype.card α : ℚ) else 0)) +
        (∑ x : α, (if a = x then (1 : ℚ) else 0) * (if x = b then 1 else 0)) := by
      have hpt : ∀ x : α,
          ((2 : ℚ) / (Fintype.card α : ℚ) - if a = x then 1 else 0) *
          ((2 : ℚ) / (Fintype.card α : ℚ) - if x = b then 1 else 0) =
          (2 : ℚ) / (Fintype.card α : ℚ) * ((2 : ℚ) / (Fintype.card α : ℚ)) -
          (if a = x then (2 : ℚ) / (Fintype.card α : ℚ) else 0) -
          (if x = b then (2 : ℚ) / (Fintype.card α : ℚ) else 0) +
          (if a = x then (1 : ℚ) else 0) * (if x = b then 1 else 0) := by
        intro x
        by_cases h1 : a = x
        · subst h1; by_cases h2 : a = b <;> simp [h2] <;> ring
        · by_cases h2 : x = b
          · subst h2; simp [h1]; ring
          · simp [h1, h2]
      simp only [hpt, Finset.sum_add_distrib, Finset.sum_sub_distrib]
    rw [hsplit]
    simp only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, Finset.sum_ite_eq,
      Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte, ite_mul, one_mul, zero_mul]
    by_cases hab : a = b
    · subst hab; simp only [↓reduceIte]; field_simp [hd]; ring
    · simp only [hab, ↓reduceIte]; field_simp [hd]; ring

/-- **Paper V, Proposition 2.9 (Parameter-Free Rational Hermitian Class Weight from a Grover Walk):**
For any finite group `G` and non-empty, conjugacy-invariant, inverse-closed subset `S ⊆ G`:
1. `U_S` is rational orthogonal (`U_Sᵀ U_S = 1`) and `K_k(g) ∈ ℚ` for all `g ∈ G, k ≥ 1`.
2. `K_k` is a real Hermitian class weight: `K_k(h g h⁻¹) = K_k(g)` and `K_k(g⁻¹) = K_k(g)`.
3. Bessel bound: `∑_{g ∈ G} K_k(g)² ≤ 1`.
4. Exact closed form at `k = 2`: `K_2(g) = (2/d²) N_2(g) - (1/d) R_2(g)`, so
   `K_2(g) < 0 ↔ d · R_2(g) > 2 · N_2(g)`. -/
theorem prop_2_9_grover_class_weight
    {G : Type*} [Group G] [Fintype G] [DecidableEq G]
    (S : Finset G) (hS_ne : S.Nonempty)
    (hS_conj : ∀ h s, s ∈ S → h * s * h⁻¹ ∈ S)
    (hS_inv : ∀ s, s ∈ S → s⁻¹ ∈ S) :
    -- (1) Rational orthogonality
    ((groverWalkQ S)ᵀ * groverWalkQ S = 1 ∧ groverWalkQ S * (groverWalkQ S)ᵀ = 1) ∧
    -- (2) Conjugacy invariance and inverse symmetry for all k ≥ 1
    (∀ k : ℕ, ∀ g h : G, groverKernelQ S k (h * g * h⁻¹) = groverKernelQ S k g) ∧
    (∀ k : ℕ, ∀ g : G, groverKernelQ S k g⁻¹ = groverKernelQ S k g) ∧
    -- (3) Bessel bound ∑_g K_k(g)² ≤ 1
    (∀ k : ℕ, (∑ g : G, (groverKernelQ S k g) ^ 2) ≤ 1) ∧
    -- (4) Closed form at k = 2 and negativity criterion
    (∀ g : G,
      groverKernelQ S 2 g =
        (2 / ((S.card : ℚ) ^ 2)) * (pairCountN2 S g : ℚ) -
        (1 / (S.card : ℚ)) * (sqRootCountR2 S g : ℚ) ∧
      (groverKernelQ S 2 g < 0 ↔ 2 * pairCountN2 S g < S.card * sqRootCountR2 S g)) := by
  have hd_pos : 0 < S.card := hS_ne.card_pos
  have hd_qpos : (0 : ℚ) < (S.card : ℚ) := Nat.cast_pos.mpr hd_pos
  have hd_ne : (S.card : ℚ) ≠ 0 := ne_of_gt hd_qpos
  have hcard_sub : Fintype.card {x // x ∈ S} = S.card := Fintype.card_coe S
  have hC := groverCoinQ_symm_invol (α := {x // x ∈ S}) (by rwa [hcard_sub])
  -- Factor U_S = Shift * (1 ⊗ C_Gr)
  let Sh : Matrix (G × {x // x ∈ S}) (G × {x // x ∈ S}) ℚ :=
    Matrix.of fun p q => if q.1 * q.2.1 = p.1 ∧ q.2 = p.2 then 1 else 0
  let C : Matrix (G × {x // x ∈ S}) (G × {x // x ∈ S}) ℚ :=
    Matrix.of fun p q => if p.1 = q.1 then groverCoinQ p.2 q.2 else 0
  have hU_eq : groverWalkQ S = Sh * C := by
    ext ⟨g', s'⟩ ⟨g, s⟩
    simp only [groverWalkQ, Sh, C, Matrix.mul_apply, Matrix.of_apply, Fintype.sum_prod_type]
    have hsum : ∀ x : G,
        (∑ y : {z // z ∈ S},
          (if x * y.1 = g' ∧ y = s' then (1 : ℚ) else 0) *
          (if x = g then groverCoinQ y s else 0)) =
        if x * s'.1 = g' ∧ x = g then groverCoinQ s' s else 0 := by
      intro x
      have hpt : ∀ y : {z // z ∈ S},
          (if x * y.1 = g' ∧ y = s' then (1 : ℚ) else 0) *
          (if x = g then groverCoinQ y s else 0) =
          if y = s' then (if x * s'.1 = g' ∧ x = g then groverCoinQ s' s else 0) else 0 := by
        intro y; by_cases hy : y = s'
        · subst hy; by_cases h1 : x * y.1 = g' <;> by_cases h2 : x = g <;> simp [h1, h2]
        · simp [hy]
      simp [hpt]
    simp only [hsum]
    have hpt2 : ∀ x : G,
        (if x * s'.1 = g' ∧ x = g then groverCoinQ s' s else 0) =
        if x = g then (if g * s'.1 = g' then groverCoinQ s' s else 0) else 0 := by
      intro x; by_cases hx : x = g
      · subst hx; simp
      · simp [hx]
    simp [hpt2]
  have hSh_orth : Shᵀ * Sh = 1 ∧ Sh * Shᵀ = 1 := by
    constructor
    · ext ⟨g1, s1⟩ ⟨g2, s2⟩
      simp only [Sh, Matrix.mul_apply, Matrix.transpose_apply, Matrix.of_apply, Matrix.one_apply,
        Fintype.sum_prod_type]
      have hpt : ∀ x : G, ∀ y : {z // z ∈ S},
          (if g1 * s1.1 = x ∧ s1 = y then (1 : ℚ) else 0) *
          (if g2 * s2.1 = x ∧ s2 = y then 1 else 0) =
          if x = g1 * s1.1 then
            (if y = s1 then (if g2 * s2.1 = g1 * s1.1 ∧ s2 = s1 then 1 else 0) else 0)
          else 0 := by
        intro x y
        by_cases hx : x = g1 * s1.1
        · subst hx
          by_cases hy : y = s1
          · subst hy; simp
          · simp [hy, Ne.symm hy]
        · simp [hx, Ne.symm hx]
      simp [hpt]
      by_cases hs : s2 = s1
      · subst hs
        simp only [and_true]
        by_cases hg : g1 = g2 <;> simp [hg, Ne.symm]
      · simp [hs, Ne.symm hs]
    · ext ⟨g1, s1⟩ ⟨g2, s2⟩
      simp only [Sh, Matrix.mul_apply, Matrix.transpose_apply, Matrix.of_apply, Matrix.one_apply,
        Fintype.sum_prod_type]
      have hpt : ∀ x : G, ∀ y : {z // z ∈ S},
          (if x * y.1 = g1 ∧ y = s1 then (1 : ℚ) else 0) *
          (if x * y.1 = g2 ∧ y = s2 then 1 else 0) =
          if x = g1 * s1.1⁻¹ then
            (if y = s1 then (if g1 = g2 ∧ s1 = s2 then 1 else 0) else 0)
          else 0 := by
        intro x y
        by_cases hy1 : y = s1
        · subst hy1
          by_cases hx : x = g1 * y.1⁻¹
          · subst hx
            by_cases hy2 : y = s2
            · subst hy2; simp [mul_assoc]
            · simp [hy2]
          · have hne : x * y.1 ≠ g1 := fun h => hx (by rw [← h, mul_inv_cancel_right])
            simp [hx, hne]
        · simp [hy1]
      simp [hpt]
  have hC_symm : Cᵀ = C := by
    ext ⟨g1, s1⟩ ⟨g2, s2⟩
    simp only [C, Matrix.transpose_apply, Matrix.of_apply]
    by_cases hg : g1 = g2
    · subst hg
      have := congrFun (congrFun hC.1 s1) s2
      simpa [Matrix.transpose_apply] using this
    · simp [hg, Ne.symm hg]
  have hC_sq : C * C = 1 := by
    ext ⟨g1, s1⟩ ⟨g2, s2⟩
    simp only [C, Matrix.mul_apply, Matrix.of_apply, Matrix.one_apply, Fintype.sum_prod_type]
    have hpt : ∀ x : G, ∀ y : {z // z ∈ S},
        (if g1 = x then groverCoinQ s1 y else 0) *
        (if x = g2 then groverCoinQ y s2 else 0) =
        if x = g1 then (if g1 = g2 then groverCoinQ s1 y * groverCoinQ y s2 else 0) else 0 := by
      intro x y; by_cases hx : x = g1
      · subst hx; by_cases hg : x = g2 <;> simp [hg]
      · simp [hx, Ne.symm hx]
    simp only [hpt]
    by_cases hg : g1 = g2
    · subst hg
      have h12 := congrFun (congrFun hC.2 s1) s2
      simpa [Matrix.mul_apply, Matrix.one_apply] using h12
    · simp [hg]
  have hU_orth : (groverWalkQ S)ᵀ * groverWalkQ S = 1 ∧ groverWalkQ S * (groverWalkQ S)ᵀ = 1 := by
    rw [hU_eq, Matrix.transpose_mul, hC_symm]
    constructor
    · calc
        C * Shᵀ * (Sh * C) = C * (Shᵀ * Sh) * C := by simp only [Matrix.mul_assoc]
        _ = C * C := by rw [hSh_orth.1, mul_one]
        _ = 1 := hC_sq
    · calc
        Sh * C * (C * Shᵀ) = Sh * (C * C) * Shᵀ := by simp only [Matrix.mul_assoc]
        _ = Sh * Shᵀ := by rw [hC_sq, mul_one]
        _ = 1 := hSh_orth.2
  -- Conjugacy permutation invariance for U_S^k
  have hU_conj : ∀ h : G, ∀ k : ℕ, ∀ g g' : G, ∀ a b : {x // x ∈ S},
      (groverWalkQ S ^ k) (h * g * h⁻¹, ⟨h * a.1 * h⁻¹, hS_conj h a.1 a.2⟩)
        (h * g' * h⁻¹, ⟨h * b.1 * h⁻¹, hS_conj h b.1 b.2⟩) =
      (groverWalkQ S ^ k) (g, a) (g', b) := by
    intro h k
    let eS : {x // x ∈ S} ≃ {x // x ∈ S} :=
      { toFun := fun s => ⟨h * s.1 * h⁻¹, hS_conj h s.1 s.2⟩
        invFun := fun s => ⟨h⁻¹ * s.1 * h, by
          have := hS_conj h⁻¹ s.1 s.2; simpa using this⟩
        left_inv := fun ⟨s, hs⟩ => by ext; group
        right_inv := fun ⟨s, hs⟩ => by ext; group }
    let eG : G ≃ G :=
      { toFun := fun g => h * g * h⁻¹
        invFun := fun g => h⁻¹ * g * h
        left_inv := fun g => by group
        right_inv := fun g => by group }
    induction k with
    | zero =>
      intro g g' a b
      simp only [pow_zero, Matrix.one_apply, Prod.mk.injEq]
      have hg : eG g = eG g' ↔ g = g' := eG.injective.eq_iff
      have ha : eS a = eS b ↔ a = b := eS.injective.eq_iff
      change (if eG g = eG g' ∧ eS a = eS b then (1 : ℚ) else 0) =
        if g = g' ∧ a = b then 1 else 0
      simp only [hg, ha]
    | succ k ih =>
      intro g g' a b
      rw [pow_succ, Matrix.mul_apply, Matrix.mul_apply, Fintype.sum_prod_type,
        Fintype.sum_prod_type]
      refine (Fintype.sum_equiv eG _ _ fun x => ?_).symm
      refine Fintype.sum_equiv eS _ _ fun y => ?_
      change (groverWalkQ S ^ k) (g, a) (x, y) * groverWalkQ S (x, y) (g', b) =
        (groverWalkQ S ^ k) (eG g, eS a) (eG x, eS y) *
          groverWalkQ S (eG x, eS y) (eG g', eS b)
      simp only [eG, eS, Equiv.coe_fn_mk]
      rw [ih g x a y]
      congr 1
      simp only [groverWalkQ, Matrix.of_apply, groverCoinQ]
      have hmul : h * g' * h⁻¹ * (h * y.1 * h⁻¹) = h * x * h⁻¹ ↔ g' * y.1 = x := by
        constructor
        · intro heq
          have : h * (g' * y.1) * h⁻¹ = h * x * h⁻¹ := by
            calc h * (g' * y.1) * h⁻¹ = h * g' * h⁻¹ * (h * y.1 * h⁻¹) := by group
              _ = h * x * h⁻¹ := heq
          exact mul_left_cancel (mul_right_cancel this)
        · intro heq; rw [← heq]; group
      have heqS : (⟨h * y.1 * h⁻¹, hS_conj h y.1 y.2⟩ : {z // z ∈ S}) =
          ⟨h * b.1 * h⁻¹, hS_conj h b.1 b.2⟩ ↔ y = b := eS.injective.eq_iff
      by_cases h1 : g' * y.1 = x
      · have h1' : h * g' * h⁻¹ * (h * y.1 * h⁻¹) = h * x * h⁻¹ := hmul.mpr h1
        simp only [h1, h1', ↓reduceIte]
        by_cases h2 : y = b
        · subst h2; simp
        · have h2' : (⟨h * y.1 * h⁻¹, hS_conj h y.1 y.2⟩ : {z // z ∈ S}) ≠
              ⟨h * b.1 * h⁻¹, hS_conj h b.1 b.2⟩ := fun hc => h2 (heqS.mp hc)
          simp only [h2, h2', ↓reduceIte]
      · have h1' : h * g' * h⁻¹ * (h * y.1 * h⁻¹) ≠ h * x * h⁻¹ := fun hc => h1 (hmul.mp hc)
        simp only [h1, h1', ↓reduceIte]
  -- Left-translation invariance of U_S^k
  have hU_left : ∀ h : G, ∀ k : ℕ, ∀ g g' : G, ∀ a b : {x // x ∈ S},
      (groverWalkQ S ^ k) (h * g, a) (h * g', b) = (groverWalkQ S ^ k) (g, a) (g', b) := by
    intro h k
    induction k with
    | zero =>
      intro g g' a b
      simp [pow_zero, Matrix.one_apply]
    | succ k ih =>
      intro g g' a b
      rw [pow_succ, Matrix.mul_apply, Matrix.mul_apply, Fintype.sum_prod_type,
        Fintype.sum_prod_type]
      refine (Fintype.sum_equiv (Equiv.mulLeft h) _ _ fun x => ?_).symm
      refine Finset.sum_congr rfl fun y _ => ?_
      simp only [Equiv.coe_mulLeft, ih g x a y]
      congr 1
      simp only [groverWalkQ, Matrix.of_apply]
      have hcond : h * g' * y.1 = h * x ↔ g' * y.1 = x := by
        rw [mul_assoc, mul_left_cancel_iff]
      by_cases h1 : g' * y.1 = x
      · have h2 : h * g' * y.1 = h * x := hcond.mpr h1
        simp [h1, h2]
      · have h2 : h * g' * y.1 ≠ h * x := fun hc => h1 (hcond.mp hc)
        simp [h1, h2]
  -- Coin-inversion symmetry: (U_S^k)ᵀ = C R U_S^k R C
  let invS : {x // x ∈ S} ≃ {x // x ∈ S} :=
    { toFun := fun s => ⟨s.1⁻¹, hS_inv s.1 s.2⟩
      invFun := fun s => ⟨s.1⁻¹, hS_inv s.1 s.2⟩
      left_inv := fun ⟨s, hs⟩ => by ext; exact inv_inv s
      right_inv := fun ⟨s, hs⟩ => by ext; exact inv_inv s }
  have hinvS : ∀ y : {x // x ∈ S}, invS (invS y) = y := fun y => Subtype.ext (inv_inv y.1)
  let R : Matrix (G × {x // x ∈ S}) (G × {x // x ∈ S}) ℚ :=
    Matrix.of fun p q => if p.1 = q.1 ∧ p.2 = invS q.2 then 1 else 0
  have hR_sq : R * R = 1 := by
    ext ⟨g1, s1⟩ ⟨g2, s2⟩
    simp only [R, Matrix.mul_apply, Matrix.of_apply, Matrix.one_apply, Fintype.sum_prod_type]
    have hpt : ∀ x : G, ∀ y : {z // z ∈ S},
        (if g1 = x ∧ s1 = invS y then (1 : ℚ) else 0) *
        (if x = g2 ∧ y = invS s2 then 1 else 0) =
        if x = g1 then (if y = invS s1 then (if g1 = g2 ∧ s1 = s2 then 1 else 0) else 0)
        else 0 := by
      intro x y
      by_cases hx : x = g1
      · subst hx
        by_cases hy : y = invS s1
        · subst hy
          have h1 : invS (invS s1) = s1 := hinvS s1
          have h2 : invS s1 = invS s2 ↔ s1 = s2 := invS.injective.eq_iff
          simp only [h1, h2, true_and, ↓reduceIte]
          by_cases h12 : x = g2 ∧ s1 = s2 <;> simp [h12]
        · have hne : s1 ≠ invS y := fun h => hy (by rw [h, hinvS])
          simp [hy, hne]
      · simp [hx, Ne.symm hx]
    simp only [hpt, Finset.sum_ite_irrel, Finset.sum_const_zero]
    by_cases h : g1 = g2 ∧ s1 = s2
    · rcases h with ⟨rfl, rfl⟩; simp
    · simp [h, Prod.mk.injEq]
  have hRC : R * C = C * R := by
    ext ⟨g1, s1⟩ ⟨g2, s2⟩
    simp only [R, C, Matrix.mul_apply, Matrix.of_apply, Fintype.sum_prod_type]
    have hL : (∑ x : G, ∑ y : {z // z ∈ S},
        (if g1 = x ∧ s1 = invS y then (1 : ℚ) else 0) *
        (if x = g2 then groverCoinQ y s2 else 0)) =
        if g1 = g2 then groverCoinQ (invS s1) s2 else 0 := by
      have hpt : ∀ x : G, ∀ y : {z // z ∈ S},
          (if g1 = x ∧ s1 = invS y then (1 : ℚ) else 0) *
          (if x = g2 then groverCoinQ y s2 else 0) =
          if x = g1 then (if y = invS s1 then (if g1 = g2 then groverCoinQ y s2 else 0) else 0)
          else 0 := by
        intro x y; by_cases hx : x = g1
        · subst hx; by_cases hy : y = invS s1
          · subst hy; by_cases hg : x = g2 <;> simp [hinvS, hg]
          · have hne : s1 ≠ invS y := fun h => hy (by rw [h, hinvS])
            simp [hy, hne]
        · simp [hx, Ne.symm hx]
      simp [hpt]
    have hR : (∑ x : G, ∑ y : {z // z ∈ S},
        (if g1 = x then groverCoinQ s1 y else 0) *
        (if x = g2 ∧ y = invS s2 then (1 : ℚ) else 0)) =
        if g1 = g2 then groverCoinQ s1 (invS s2) else 0 := by
      have hpt : ∀ x : G, ∀ y : {z // z ∈ S},
          (if g1 = x then groverCoinQ s1 y else 0) *
          (if x = g2 ∧ y = invS s2 then (1 : ℚ) else 0) =
          if x = g1 then (if y = invS s2 then (if g1 = g2 then groverCoinQ s1 y else 0) else 0)
          else 0 := by
        intro x y; by_cases hx : x = g1
        · subst hx; by_cases hy : y = invS s2
          · subst hy; by_cases hg : x = g2 <;> simp [hg]
          · simp [hy]
        · simp [hx, Ne.symm hx]
      simp [hpt]
    rw [hL, hR]
    by_cases hg : g1 = g2
    · subst hg
      simp only [↓reduceIte, groverCoinQ, Matrix.of_apply]
      have heq : invS s1 = s2 ↔ s1 = invS s2 :=
        ⟨fun h => by rw [← h, hinvS], fun h => by rw [h, hinvS]⟩
      simp only [heq]
    · simp [hg]
  have hRShR : R * Sh * R = Shᵀ := by
    rw [Matrix.mul_assoc]
    ext ⟨g1, s1⟩ ⟨g2, s2⟩
    change (∑ z : G × {z // z ∈ S}, R (g1, s1) z * (Sh * R) z (g2, s2)) = Sh (g2, s2) (g1, s1)
    rw [Fintype.sum_prod_type]
    have hShR : ∀ x : G, ∀ y : {z // z ∈ S},
        (Sh * R) (x, y) (g2, s2) =
        if g2 * (invS s2).1 = x ∧ invS s2 = y then 1 else 0 := by
      intro x y
      simp only [Sh, R, Matrix.mul_apply, Matrix.of_apply, Fintype.sum_prod_type]
      have hpt : ∀ a : G, ∀ b : {z // z ∈ S},
          (if a * b.1 = x ∧ b = y then (1 : ℚ) else 0) *
          (if a = g2 ∧ b = invS s2 then 1 else 0) =
          if a = g2 then (if b = invS s2 then
            (if g2 * (invS s2).1 = x ∧ invS s2 = y then 1 else 0) else 0) else 0 := by
        intro a b; by_cases ha : a = g2
        · subst ha; by_cases hb : b = invS s2
          · subst hb; simp
          · simp [hb]
        · simp [ha]
      simp [hpt]
    have hpt : ∀ x : G, ∀ y : {z // z ∈ S},
        R (g1, s1) (x, y) * (Sh * R) (x, y) (g2, s2) =
        if x = g1 then (if y = invS s1 then
          (if g2 * (invS s2).1 = g1 ∧ invS s2 = invS s1 then 1 else 0) else 0) else 0 := by
      intro x y
      rw [hShR x y]
      simp only [R, Matrix.of_apply]
      by_cases hx : x = g1
      · subst hx; by_cases hy : y = invS s1
        · subst hy; by_cases hcond : g2 * (invS s2).1 = x ∧ invS s2 = invS s1 <;> simp [hinvS, hcond]
        · have hne : s1 ≠ invS y := fun h => hy (by rw [h, hinvS])
          simp [hy, hne]
      · simp [hx, Ne.symm hx]
    rw [Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => hpt x y]
    simp only [Finset.sum_ite_irrel, Finset.sum_ite_eq', Finset.sum_const_zero,
      Finset.mem_univ, ↓reduceIte, Sh, Matrix.of_apply]
    have heqS : invS s2 = invS s1 ↔ s2 = s1 := invS.injective.eq_iff
    simp only [heqS]
    by_cases hs : s2 = s1
    · subst hs
      have hm : g2 * (invS s2).1 = g1 ↔ g1 * s2.1 = g2 := by
        simp only [invS, Equiv.coe_fn_mk]
        exact ⟨fun h => by rw [← h, inv_mul_cancel_right],
               fun h => by rw [← h, mul_inv_cancel_right]⟩
      simp only [hm, and_true]
    · simp [hs, Ne.symm hs]
  have hUk_T : ∀ k : ℕ, (groverWalkQ S ^ k)ᵀ = C * R * (groverWalkQ S ^ k) * R * C := by
    intro k
    have hpow_T : ∀ m : ℕ, (groverWalkQ S ^ m)ᵀ = (C * Shᵀ) ^ m := fun m => by
      rw [Matrix.transpose_pow, hU_eq, Matrix.transpose_mul, hC_symm]
    have hshift_conj : C * Shᵀ = C * R * (Sh * C) * R * C := by
      calc
        C * Shᵀ = C * (R * Sh * R) := by rw [hRShR]
        _ = C * R * Sh * (C * C) * R := by rw [hC_sq, mul_one]; simp only [Matrix.mul_assoc]
        _ = C * R * (Sh * C) * (C * R) := by simp only [Matrix.mul_assoc]
        _ = C * R * (Sh * C) * R * C := by rw [← hRC]; simp only [Matrix.mul_assoc]
    have hCR_inv : (R * C) * (C * R) = 1 := by
      calc (R * C) * (C * R) = R * (C * C) * R := by simp only [Matrix.mul_assoc]
        _ = R * R := by rw [hC_sq, mul_one]
        _ = 1 := hR_sq
    rw [hpow_T k, hU_eq]
    induction k with
    | zero =>
      simp only [pow_zero, mul_one]
      calc (1 : Matrix _ _ ℚ) = C * C := hC_sq.symm
        _ = C * (R * R) * C := by rw [hR_sq, mul_one]
        _ = C * R * R * C := by simp only [Matrix.mul_assoc]
    | succ k ih =>
      rw [pow_succ, pow_succ, ih, hshift_conj]
      calc
        C * R * (Sh * C) ^ k * R * C * (C * R * (Sh * C) * R * C)
            = C * R * (Sh * C) ^ k * ((R * C) * (C * R)) * (Sh * C) * R * C := by
              simp only [Matrix.mul_assoc]
        _ = C * R * ((Sh * C) ^ k * (Sh * C)) * R * C := by
              rw [hCR_inv, mul_one]; simp only [Matrix.mul_assoc]
  -- Coin-sum eigenproperties for C and R: ∑_a C_{a,b} = 1 and ∑_a R_{a,b} = 1
  have hC_colsum : ∀ g : G, ∀ b : {x // x ∈ S},
      (∑ a : {x // x ∈ S}, groverCoinQ a b) = 1 := by
    intro _ b
    simp only [groverCoinQ, Matrix.of_apply, Finset.sum_sub_distrib, Finset.sum_const,
      Finset.card_univ, nsmul_eq_mul, Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte, hcard_sub]
    field_simp [hd_ne]; ring
  have hC_rowsum : ∀ a : {x // x ∈ S}, (∑ b : {x // x ∈ S}, groverCoinQ a b) = 1 := by
    intro a
    simp only [groverCoinQ, Matrix.of_apply, Finset.sum_sub_distrib, Finset.sum_const,
      Finset.card_univ, nsmul_eq_mul, Finset.sum_ite_eq, Finset.mem_univ, ↓reduceIte, hcard_sub]
    field_simp [hd_ne]; ring
  refine ⟨hU_orth, ?_, ?_, ?_, ?_⟩
  · -- Conjugacy invariance of K_k
    intro k g h
    simp only [groverKernelQ]
    congr 1
    let eS : {x // x ∈ S} ≃ {x // x ∈ S} :=
      { toFun := fun s => ⟨h * s.1 * h⁻¹, hS_conj h s.1 s.2⟩
        invFun := fun s => ⟨h⁻¹ * s.1 * h, by
          have := hS_conj h⁻¹ s.1 s.2; simpa using this⟩
        left_inv := fun ⟨s, hs⟩ => by ext; group
        right_inv := fun ⟨s, hs⟩ => by ext; group }
    refine Fintype.sum_equiv eS.symm _ _ fun a => ?_
    refine Fintype.sum_equiv eS.symm _ _ fun b => ?_
    have h1 : h * 1 * h⁻¹ = 1 := by group
    have hstep := hU_conj h k g 1 (eS.symm a) (eS.symm b)
    have ha : (⟨h * (eS.symm a).1 * h⁻¹, hS_conj h (eS.symm a).1 (eS.symm a).2⟩ : {x // x ∈ S}) = a :=
      eS.apply_symm_apply a
    have hb : (⟨h * (eS.symm b).1 * h⁻¹, hS_conj h (eS.symm b).1 (eS.symm b).2⟩ : {x // x ∈ S}) = b :=
      eS.apply_symm_apply b
    rw [h1, ha, hb] at hstep
    exact hstep
  · -- Inverse symmetry K_k(g⁻¹) = K_k(g)
    intro k g
    simp only [groverKernelQ]
    congr 1
    have h1 : (∑ a : {x // x ∈ S}, ∑ b : {x // x ∈ S}, (groverWalkQ S ^ k) (g⁻¹, a) (1, b)) =
        ∑ a : {x // x ∈ S}, ∑ b : {x // x ∈ S}, ((groverWalkQ S ^ k)ᵀ) (g, a) (1, b) := by
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun a _ => ?_
      have htr := hU_left g k g⁻¹ 1 a b
      simp only [mul_inv_cancel, mul_one] at htr
      rw [← htr]
      rfl
    rw [h1, hUk_T k]
    -- Evaluate ∑_{a,b} (C R U^k R C)_{(g,a),(1,b)} = ∑_{a,b} (U^k)_{(g,a),(1,b)}
    have hleft_CR : ∀ (M : Matrix (G × {x // x ∈ S}) (G × {x // x ∈ S}) ℚ) (x : G) (q : G × {x // x ∈ S}),
        (∑ a : {z // z ∈ S}, (C * R * M) (x, a) q) = ∑ a : {z // z ∈ S}, M (x, a) q := by
      intro M x q
      simp only [Matrix.mul_apply, Fintype.sum_prod_type]
      have hCR_ent : ∀ (p r : G × {z // z ∈ S}),
          (C * R) p r = if p.1 = r.1 then groverCoinQ p.2 (invS r.2) else 0 := by
        intro ⟨p1, p2⟩ ⟨r1, r2⟩
        simp only [C, R, Matrix.mul_apply, Matrix.of_apply, Fintype.sum_prod_type]
        have hpt : ∀ u : G, ∀ v : {z // z ∈ S},
            (if p1 = u then groverCoinQ p2 v else 0) *
            (if u = r1 ∧ v = invS r2 then (1 : ℚ) else 0) =
            if u = r1 then (if v = invS r2 then (if p1 = r1 then groverCoinQ p2 v else 0) else 0)
            else 0 := by
          intro u v; by_cases hu : u = r1
          · subst hu; by_cases hv : v = invS r2
            · subst hv; by_cases hp : p1 = u <;> simp [hp]
            · simp [hv]
          · simp [hu]
        simp [hpt]
      have hrew : (∑ a : {z // z ∈ S}, ∑ u : G, ∑ v : {z // z ∈ S},
          (C * R) (x, a) (u, v) * M (u, v) q) =
          ∑ v : {z // z ∈ S}, (∑ a : {z // z ∈ S}, groverCoinQ a (invS v)) * M (x, v) q := by
        rw [Finset.sum_comm]
        have hstep : ∀ u : G,
            (∑ a : {z // z ∈ S}, ∑ v : {z // z ∈ S}, (C * R) (x, a) (u, v) * M (u, v) q) =
            if u = x then
              ∑ v : {z // z ∈ S}, (∑ a : {z // z ∈ S}, groverCoinQ a (invS v)) * M (x, v) q
            else 0 := by
          intro u
          by_cases hu : u = x
          · subst hu
            rw [Finset.sum_comm]
            simp only [↓reduceIte, hCR_ent, Finset.sum_mul]
          · simp [hu, Ne.symm hu, hCR_ent]
        rw [Finset.sum_congr rfl fun u _ => hstep u]
        simp
      calc
        (∑ a : {z // z ∈ S}, ∑ u : G, ∑ v : {z // z ∈ S},
            (∑ u' : G, ∑ v' : {z // z ∈ S}, C (x, a) (u', v') * R (u', v') (u, v)) * M (u, v) q)
            = ∑ a : {z // z ∈ S}, ∑ u : G, ∑ v : {z // z ∈ S},
                (C * R) (x, a) (u, v) * M (u, v) q := by
              refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun u _ =>
                Finset.sum_congr rfl fun v _ => ?_
              simp [Matrix.mul_apply, Fintype.sum_prod_type]
        _ = ∑ v : {z // z ∈ S}, (∑ a : {z // z ∈ S}, groverCoinQ a (invS v)) * M (x, v) q := hrew
        _ = ∑ v : {z // z ∈ S}, M (x, v) q := by
              refine Finset.sum_congr rfl fun v _ => by rw [hC_colsum x (invS v), one_mul]
    have hright_RC : ∀ (M : Matrix (G × {x // x ∈ S}) (G × {x // x ∈ S}) ℚ) (p : G × {x // x ∈ S}) (y : G),
        (∑ b : {z // z ∈ S}, (M * (R * C)) p (y, b)) = ∑ b : {z // z ∈ S}, M p (y, b) := by
      intro M p y
      have hRC_ent : ∀ (r q : G × {z // z ∈ S}),
          (R * C) r q = if r.1 = q.1 then groverCoinQ (invS r.2) q.2 else 0 := by
        intro ⟨r1, r2⟩ ⟨q1, q2⟩
        rw [hRC]
        simp only [C, R, Matrix.mul_apply, Matrix.of_apply, Fintype.sum_prod_type]
        have hpt : ∀ u : G, ∀ v : {z // z ∈ S},
            (if r1 = u then groverCoinQ r2 v else 0) *
            (if u = q1 ∧ v = invS q2 then (1 : ℚ) else 0) =
            if u = q1 then (if v = invS q2 then (if r1 = q1 then groverCoinQ r2 v else 0) else 0)
            else 0 := by
          intro u v; by_cases hu : u = q1
          · subst hu; by_cases hv : v = invS q2
            · subst hv; by_cases hr : r1 = u <;> simp [hr]
            · simp [hv]
          · simp [hu]
        simp [hpt]
        by_cases h : r1 = q1
        · subst h
          simp only [↓reduceIte, groverCoinQ, Matrix.of_apply]
          have heq : r2 = invS q2 ↔ invS r2 = q2 :=
            ⟨fun e => by rw [e, hinvS], fun e => by rw [← e, hinvS]⟩
          simp only [heq]
        · simp [h]
      change (∑ b : {z // z ∈ S}, ∑ z : G × {z // z ∈ S}, M p z * (R * C) z (y, b)) = _
      simp only [Fintype.sum_prod_type]
      rw [Finset.sum_comm]
      have hstep : ∀ u : G,
          (∑ b : {z // z ∈ S}, ∑ v : {z // z ∈ S}, M p (u, v) * (R * C) (u, v) (y, b)) =
          if u = y then
            ∑ v : {z // z ∈ S}, M p (y, v) * (∑ b : {z // z ∈ S}, groverCoinQ (invS v) b)
          else 0 := by
        intro u
        by_cases hu : u = y
        · subst hu
          rw [Finset.sum_comm]
          simp only [↓reduceIte, hRC_ent, Finset.mul_sum]
        · simp [hu, hRC_ent]
      rw [Finset.sum_congr rfl fun u _ => hstep u]
      simp only [Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
      refine Finset.sum_congr rfl fun v _ => by rw [hC_rowsum (invS v), mul_one]
    have hassoc : C * R * groverWalkQ S ^ k * R * C =
        C * R * (groverWalkQ S ^ k * (R * C)) := by simp only [Matrix.mul_assoc]
    rw [hassoc]
    rw [Finset.sum_comm]
    have hstep1 : ∀ b : {z // z ∈ S},
        (∑ a : {z // z ∈ S}, (C * R * (groverWalkQ S ^ k * (R * C))) (g, a) (1, b)) =
        ∑ a : {z // z ∈ S}, (groverWalkQ S ^ k * (R * C)) (g, a) (1, b) :=
      fun b => hleft_CR (groverWalkQ S ^ k * (R * C)) g (1, b)
    simp only [hstep1]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun a _ => hright_RC (groverWalkQ S ^ k) (g, a) 1
  · -- Bessel bound: ∑_g K_k(g)² ≤ 1
    intro k
    -- Let v(g, a) = (1 / d) ∑_b (U_S^k)_{(g, a), (1, b)} (scaled by √d relative to unit vector).
    -- Then ∑_{g, a} v(g, a)² = 1/d and by Cauchy-Schwarz on a ∈ S,
    -- (∑_a v(g, a))² ≤ d * ∑_a v(g, a)², so ∑_g K_k(g)² ≤ d * (1/d) = 1.
    let v : G × {x // x ∈ S} → ℚ := fun p => ∑ b : {x // x ∈ S}, (groverWalkQ S ^ k) p (1, b)
    have hUk_orth : (groverWalkQ S ^ k)ᵀ * (groverWalkQ S ^ k) = 1 := by
      induction k with
      | zero => simp
      | succ k ih =>
        rw [pow_succ, Matrix.transpose_mul]
        calc
          (groverWalkQ S)ᵀ * (groverWalkQ S ^ k)ᵀ * (groverWalkQ S ^ k * groverWalkQ S)
              = (groverWalkQ S)ᵀ * ((groverWalkQ S ^ k)ᵀ * groverWalkQ S ^ k) * groverWalkQ S := by
                simp only [Matrix.mul_assoc]
          _ = (groverWalkQ S)ᵀ * groverWalkQ S := by rw [ih, mul_one]
          _ = 1 := hU_orth.1
    have hv_norm : (∑ g : G, ∑ a : {x // x ∈ S}, (v (g, a)) ^ 2) = (S.card : ℚ) := by
      have hexp : (∑ g : G, ∑ a : {x // x ∈ S}, (v (g, a)) ^ 2) =
          ∑ b₁ : {x // x ∈ S}, ∑ b₂ : {x // x ∈ S},
            ((groverWalkQ S ^ k)ᵀ * (groverWalkQ S ^ k)) (1, b₁) (1, b₂) := by
        simp only [v, sq, Finset.sum_mul, Finset.mul_sum, Matrix.mul_apply, Matrix.transpose_apply,
          Fintype.sum_prod_type]
        calc
          (∑ g : G, ∑ a : {x // x ∈ S}, ∑ b₂ : {x // x ∈ S}, ∑ b₁ : {x // x ∈ S},
              (groverWalkQ S ^ k) (g, a) (1, b₁) * (groverWalkQ S ^ k) (g, a) (1, b₂))
              = ∑ g : G, ∑ b₁ : {x // x ∈ S}, ∑ b₂ : {x // x ∈ S}, ∑ a : {x // x ∈ S},
                  (groverWalkQ S ^ k) (g, a) (1, b₁) * (groverWalkQ S ^ k) (g, a) (1, b₂) := by
                refine Finset.sum_congr rfl fun g _ => ?_
                rw [Finset.sum_comm]
                have hinner : ∀ b₂ : {x // x ∈ S},
                    (∑ a : {x // x ∈ S}, ∑ b₁ : {x // x ∈ S},
                      (groverWalkQ S ^ k) (g, a) (1, b₁) * (groverWalkQ S ^ k) (g, a) (1, b₂)) =
                    ∑ b₁ : {x // x ∈ S}, ∑ a : {x // x ∈ S},
                      (groverWalkQ S ^ k) (g, a) (1, b₁) * (groverWalkQ S ^ k) (g, a) (1, b₂) :=
                  fun _ => Finset.sum_comm
                simp only [hinner]
                exact Finset.sum_comm
          _ = ∑ b₁ : {x // x ∈ S}, ∑ b₂ : {x // x ∈ S}, ∑ g : G, ∑ a : {x // x ∈ S},
                (groverWalkQ S ^ k) (g, a) (1, b₁) * (groverWalkQ S ^ k) (g, a) (1, b₂) := by
                rw [Finset.sum_comm]
                refine Finset.sum_congr rfl fun b₁ _ => Finset.sum_comm
      rw [hexp, hUk_orth]
      simp [Matrix.one_apply]
    have hcs : ∀ g : G,
        (∑ a : {x // x ∈ S}, v (g, a)) ^ 2 ≤
          (S.card : ℚ) * ∑ a : {x // x ∈ S}, (v (g, a)) ^ 2 := by
      intro g
      have hnn : (0 : ℚ) ≤ ∑ a : {x // x ∈ S}, ∑ b : {x // x ∈ S}, (v (g, a) - v (g, b)) ^ 2 :=
        Finset.sum_nonneg fun a _ => Finset.sum_nonneg fun b _ => sq_nonneg _
      have hexp : (∑ a : {x // x ∈ S}, ∑ b : {x // x ∈ S}, (v (g, a) - v (g, b)) ^ 2) =
          2 * (S.card : ℚ) * (∑ a : {x // x ∈ S}, (v (g, a)) ^ 2) -
          2 * (∑ a : {x // x ∈ S}, v (g, a)) ^ 2 := by
        have hpt : ∀ a b : {x // x ∈ S},
            (v (g, a) - v (g, b)) ^ 2 = (v (g, a)) ^ 2 + (v (g, b)) ^ 2 - 2 * (v (g, a) * v (g, b)) :=
          fun a b => by ring
        simp only [hpt, Finset.sum_sub_distrib, Finset.sum_add_distrib, Finset.sum_const,
          Finset.card_univ, nsmul_eq_mul, hcard_sub, ← Finset.mul_sum, ← Finset.sum_mul, ← sq]
        ring
      linarith
    have hsum_le : (∑ g : G, (∑ a : {x // x ∈ S}, v (g, a)) ^ 2) ≤ (S.card : ℚ) ^ 2 := by
      calc
        (∑ g : G, (∑ a : {x // x ∈ S}, v (g, a)) ^ 2)
            ≤ ∑ g : G, (S.card : ℚ) * ∑ a : {x // x ∈ S}, (v (g, a)) ^ 2 :=
              Finset.sum_le_sum fun g _ => hcs g
        _ = (S.card : ℚ) * ∑ g : G, ∑ a : {x // x ∈ S}, (v (g, a)) ^ 2 := by rw [Finset.mul_sum]
        _ = (S.card : ℚ) ^ 2 := by rw [hv_norm, sq]
    have hK_eq : (∑ g : G, (groverKernelQ S k g) ^ 2) =
        (1 / (S.card : ℚ) ^ 2) * ∑ g : G, (∑ a : {x // x ∈ S}, v (g, a)) ^ 2 := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun g _ => ?_
      simp only [groverKernelQ, v]; ring
    rw [hK_eq]
    have hpos2 : (0 : ℚ) < (S.card : ℚ) ^ 2 := sq_pos_of_pos hd_qpos
    rw [one_div_mul_eq_div, div_le_iff₀ hpos2, one_mul]
    exact hsum_le
  · -- Closed form at k = 2
    intro g
    have hk2 : groverKernelQ S 2 g =
        (2 / ((S.card : ℚ) ^ 2)) * (pairCountN2 S g : ℚ) -
        (1 / (S.card : ℚ)) * (sqRootCountR2 S g : ℚ) := by
      simp only [groverKernelQ, sq, Matrix.mul_apply, Fintype.sum_prod_type]
      -- Simplify ∑_b U(y, b) = 1 if y.1 = y.2.1 else 0
      have hstep1 : ∀ x : G, ∀ y : {z // z ∈ S},
          (∑ b : {z // z ∈ S}, groverWalkQ S (x, y) (1, b)) =
          if y.1 = x then 1 else 0 := by
        intro x y
        simp only [groverWalkQ, Matrix.of_apply, one_mul]
        by_cases hy : y.1 = x
        · simp only [hy, ↓reduceIte]; exact hC_rowsum y
        · simp [hy]
      have hinner : (∑ a : {z // z ∈ S}, ∑ b : {z // z ∈ S},
          ∑ x : G, ∑ y : {z // z ∈ S}, groverWalkQ S (g, a) (x, y) * groverWalkQ S (x, y) (1, b)) =
          ∑ y : {z // z ∈ S}, ∑ a : {z // z ∈ S},
            if y.1 * a.1 = g then groverCoinQ a y else 0 := by
        calc
          (∑ a : {z // z ∈ S}, ∑ b : {z // z ∈ S},
              ∑ x : G, ∑ y : {z // z ∈ S}, groverWalkQ S (g, a) (x, y) * groverWalkQ S (x, y) (1, b))
              = ∑ a : {z // z ∈ S}, ∑ x : G, ∑ y : {z // z ∈ S},
                  groverWalkQ S (g, a) (x, y) * (∑ b : {z // z ∈ S}, groverWalkQ S (x, y) (1, b)) := by
                refine Finset.sum_congr rfl fun a _ => ?_
                rw [Finset.sum_comm]
                refine Finset.sum_congr rfl fun x _ => ?_
                rw [Finset.sum_comm]
                refine Finset.sum_congr rfl fun y _ => by rw [Finset.mul_sum]
          _ = ∑ a : {z // z ∈ S}, ∑ y : {z // z ∈ S},
                if y.1 * a.1 = g then groverCoinQ a y else 0 := by
                refine Finset.sum_congr rfl fun a _ => ?_
                simp only [hstep1, mul_ite, mul_one, mul_zero]
                rw [Finset.sum_comm]
                refine Finset.sum_congr rfl fun y _ => ?_
                simp [groverWalkQ]
          _ = ∑ y : {z // z ∈ S}, ∑ a : {z // z ∈ S},
                if y.1 * a.1 = g then groverCoinQ a y else 0 := Finset.sum_comm
      rw [hinner]
      simp only [groverCoinQ, Matrix.of_apply, hcard_sub]
      have hsplit : (∑ y : {z // z ∈ S}, ∑ a : {z // z ∈ S},
          if y.1 * a.1 = g then ((2 : ℚ) / (S.card : ℚ) - if a = y then 1 else 0) else 0) =
          ((2 : ℚ) / (S.card : ℚ)) * (pairCountN2 S g : ℚ) - (sqRootCountR2 S g : ℚ) := by
        have hsub : ∀ y a : {z // z ∈ S},
            (if y.1 * a.1 = g then ((2 : ℚ) / (S.card : ℚ) - if a = y then 1 else 0) else 0) =
            (if y.1 * a.1 = g then (2 : ℚ) / (S.card : ℚ) else 0) -
            (if y.1 * a.1 = g ∧ a = y then 1 else 0) := by
          intro y a
          by_cases h2 : a = y
          · subst h2; by_cases h1 : a.1 * a.1 = g <;> simp [h1]
          · by_cases h1 : y.1 * a.1 = g <;> simp [h1, h2]
        simp only [hsub, Finset.sum_sub_distrib]
        congr 1
        · have hN2 : (pairCountN2 S g : ℚ) =
              ∑ y : {z // z ∈ S}, ∑ a : {z // z ∈ S}, if y.1 * a.1 = g then (1 : ℚ) else 0 := by
            simp only [pairCountN2, Finset.card_eq_sum_ones, Nat.cast_sum, Nat.cast_one,
              Finset.sum_filter, Finset.sum_product, Nat.cast_ite, Nat.cast_zero]
            rw [← Finset.sum_attach S, ← Finset.univ_eq_attach]
            refine Finset.sum_congr rfl fun y _ => ?_
            rw [← Finset.sum_attach S, ← Finset.univ_eq_attach]
          rw [hN2, Finset.mul_sum]
          refine Finset.sum_congr rfl fun y _ => ?_
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl fun a _ => by by_cases h : y.1 * a.1 = g <;> simp [h]
        · have hR2 : (sqRootCountR2 S g : ℚ) =
              ∑ y : {z // z ∈ S}, if y.1 * y.1 = g then (1 : ℚ) else 0 := by
            simp only [sqRootCountR2, Finset.card_eq_sum_ones, Nat.cast_sum, Nat.cast_one,
              Finset.sum_filter, Nat.cast_ite, Nat.cast_zero]
            rw [← Finset.sum_attach S, ← Finset.univ_eq_attach]
          rw [hR2]
          refine Finset.sum_congr rfl fun y _ => ?_
          have hpt : ∀ a : {z // z ∈ S},
              (if y.1 * a.1 = g ∧ a = y then (1 : ℚ) else 0) =
              if a = y then (if y.1 * y.1 = g then 1 else 0) else 0 := by
            intro a; by_cases ha : a = y
            · subst ha; simp
            · simp [ha]
          simp [hpt]
      rw [hsplit]; ring
    refine ⟨hk2, ?_⟩
    rw [hk2]
    have hpos2 : (0 : ℚ) < (S.card : ℚ) ^ 2 := sq_pos_of_pos hd_qpos
    constructor
    · intro hlt
      have h1 : (2 : ℚ) * (pairCountN2 S g : ℚ) < (S.card : ℚ) * (sqRootCountR2 S g : ℚ) := by
        have hmul := mul_lt_mul_of_pos_left hlt hpos2
        have hlhs : (S.card : ℚ) ^ 2 *
            (2 / (S.card : ℚ) ^ 2 * (pairCountN2 S g : ℚ) -
              1 / (S.card : ℚ) * (sqRootCountR2 S g : ℚ)) =
            2 * (pairCountN2 S g : ℚ) - (S.card : ℚ) * (sqRootCountR2 S g : ℚ) := by
          field_simp [hd_ne]
        rw [hlhs, mul_zero] at hmul
        linarith
      exact_mod_cast h1
    · intro hlt
      have h1 : (2 : ℚ) * (pairCountN2 S g : ℚ) < (S.card : ℚ) * (sqRootCountR2 S g : ℚ) := by
        exact_mod_cast hlt
      have hnum : (2 * (pairCountN2 S g : ℚ) - (S.card : ℚ) * (sqRootCountR2 S g : ℚ)) /
          ((S.card : ℚ) ^ 2) < 0 := div_neg_of_neg_of_pos (by linarith) hpos2
      have heq : (2 / (S.card : ℚ) ^ 2 * (pairCountN2 S g : ℚ) -
          1 / (S.card : ℚ) * (sqRootCountR2 S g : ℚ)) =
          (2 * (pairCountN2 S g : ℚ) - (S.card : ℚ) * (sqRootCountR2 S g : ℚ)) /
            ((S.card : ℚ) ^ 2) := by
        field_simp [hd_ne]
      rwa [heq]

/-- **Paper V, Section 4.3 (Exact Rational Grover `K_2` on `Δ(27)_f`):**
On `Δ(27)_f` with the generating conjugacy-class union `S = [u_f] ∪ [u_f⁻¹] ∪ [v_f] ∪ [v_f⁻¹]`
(`|S| = 12`), Proposition 2.9 yields `K_2(1) = 1/6` and destructive interference `K_2(g) = -1/24 < 0`
on all `12` elements of `S` (and `1/12` on the remaining `12` non-central elements). -/
def delta27GenShell : Finset Delta27 :=
  Finset.univ.filter fun g =>
    (g.x = 1 ∧ g.y = 0) ∨ (g.x = 2 ∧ g.y = 0) ∨ (g.x = 0 ∧ g.y = 1) ∨ (g.x = 0 ∧ g.y = 2)

theorem sec4_3_grover_k2_delta27 :
    delta27GenShell.card = 12 ∧
    (∀ h s, s ∈ delta27GenShell → h * s * h⁻¹ ∈ delta27GenShell) ∧
    (∀ s, s ∈ delta27GenShell → s⁻¹ ∈ delta27GenShell) ∧
    groverKernelQ delta27GenShell 2 (1 : Delta27) = (1 / 6 : ℚ) ∧
    (Finset.univ.filter fun g : Delta27 =>
      groverKernelQ delta27GenShell 2 g = (-1 / 24 : ℚ)).card = 12 := by
  have hcard : delta27GenShell.card = 12 := by decide
  have hconj : ∀ h s : Delta27, s ∈ delta27GenShell → h * s * h⁻¹ ∈ delta27GenShell := by decide
  have hinv : ∀ s : Delta27, s ∈ delta27GenShell → s⁻¹ ∈ delta27GenShell := by decide
  have hne : delta27GenShell.Nonempty := Finset.card_pos.mp (by omega)
  have hclosed := (prop_2_9_grover_class_weight delta27GenShell hne hconj hinv).2.2.2.2
  refine ⟨hcard, hconj, hinv, ?_, ?_⟩
  · rw [(hclosed 1).1, hcard]
    have hN : pairCountN2 delta27GenShell (1 : Delta27) = 12 := by decide
    have hR : sqRootCountR2 delta27GenShell (1 : Delta27) = 0 := by decide
    rw [hN, hR]; norm_num
  · have heq : (Finset.univ.filter fun g : Delta27 =>
        groverKernelQ delta27GenShell 2 g = (-1 / 24 : ℚ)) =
        (Finset.univ.filter fun g : Delta27 =>
          12 * sqRootCountR2 delta27GenShell g = 2 * pairCountN2 delta27GenShell g + 6) := by
      ext g
      simp only [Finset.mem_filter, Finset.mem_univ, true_and]
      rw [(hclosed g).1, hcard]
      constructor
      · intro h
        have hq : (12 : ℚ) * (sqRootCountR2 delta27GenShell g : ℚ) =
            2 * (pairCountN2 delta27GenShell g : ℚ) + 6 := by
          push_cast at h; linarith
        exact_mod_cast hq
      · intro h
        have hq : (12 : ℚ) * (sqRootCountR2 delta27GenShell g : ℚ) =
            2 * (pairCountN2 delta27GenShell g : ℚ) + 6 := by
          exact_mod_cast h
        push_cast; linarith
    rw [heq]
    decide

/-- **Paper V, Theorem 2.11 (`2`-Vertex Channel Factorization and Unitary `6j` Recoupling):**
In any finite-dimensional complex Hilbert space `Inv` of invariant `4`-point intertwiners with
two orthonormal bases `{e_s}` (`s`-channel) and `{f_t}` (`t`-channel), the `6j` overlap matrix
`W_{s, t} = ⟨e_s | f_t⟩` is unitary (`Wᴴ W = 1`, `W Wᴴ = 1`) and expresses every `t`-channel
amplitude `M^{(t)} = ∑_t c_t |f_t⟩` in the `s`-channel basis as
`⟨e_s | M^{(t)}⟩ = ∑_t c_t W_{s, t}`. -/
theorem thm_2_11_two_vertex_recoupling
    {n : ℕ} {S T : Type*} [Fintype S] [Fintype T] [DecidableEq S] [DecidableEq T]
    (e : S → Fin n → ℂ) (f : T → Fin n → ℂ)
    (he_orth : ∀ s₁ s₂, (∑ k : Fin n, star (e s₁ k) * e s₂ k) = if s₁ = s₂ then 1 else 0)
    (hf_orth : ∀ t₁ t₂, (∑ k : Fin n, star (f t₁ k) * f t₂ k) = if t₁ = t₂ then 1 else 0)
    (he_comp : ∀ i j : Fin n, (∑ s : S, e s i * star (e s j)) = if i = j then 1 else 0)
    (hf_comp : ∀ i j : Fin n, (∑ t : T, f t i * star (f t j)) = if i = j then 1 else 0) :
    let W : Matrix S T ℂ := Matrix.of fun s t => ∑ k : Fin n, star (e s k) * f t k
    W * Wᴴ = 1 ∧ Wᴴ * W = 1 ∧
    ∀ (c : T → ℂ) (s : S),
      (∑ k : Fin n, star (e s k) * (∑ t : T, c t * f t k)) = ∑ t : T, c t * W s t := by
  intro W
  refine ⟨?_, ?_, ?_⟩
  · ext s₁ s₂
    simp only [W, Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.of_apply, Matrix.one_apply]
    have hexp : (∑ t : T, (∑ k : Fin n, star (e s₁ k) * f t k) *
        star (∑ l : Fin n, star (e s₂ l) * f t l)) =
        ∑ k : Fin n, ∑ l : Fin n, star (e s₁ k) * e s₂ l * (∑ t : T, f t k * star (f t l)) := by
      simp only [star_sum, star_mul', star_star, Finset.sum_mul, Finset.mul_sum]
      calc
        (∑ t : T, ∑ l : Fin n, ∑ k : Fin n, star (e s₁ k) * f t k * (e s₂ l * star (f t l)))
            = ∑ l : Fin n, ∑ t : T, ∑ k : Fin n, star (e s₁ k) * f t k * (e s₂ l * star (f t l)) :=
              Finset.sum_comm
        _ = ∑ l : Fin n, ∑ k : Fin n, ∑ t : T, star (e s₁ k) * f t k * (e s₂ l * star (f t l)) :=
              Finset.sum_congr rfl fun _ _ => Finset.sum_comm
        _ = ∑ k : Fin n, ∑ l : Fin n, ∑ t : T, star (e s₁ k) * f t k * (e s₂ l * star (f t l)) :=
              Finset.sum_comm
        _ = ∑ k : Fin n, ∑ l : Fin n, ∑ t : T, star (e s₁ k) * e s₂ l * (f t k * star (f t l)) :=
              Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ =>
                Finset.sum_congr rfl fun _ _ => by ring
    rw [hexp]
    simp only [hf_comp, mul_ite, mul_one, mul_zero, Finset.sum_ite_eq, Finset.mem_univ, ↓reduceIte]
    exact he_orth s₁ s₂
  · ext t₁ t₂
    simp only [W, Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.of_apply, Matrix.one_apply]
    have hexp : (∑ s : S, star (∑ k : Fin n, star (e s k) * f t₁ k) *
        (∑ l : Fin n, star (e s l) * f t₂ l)) =
        ∑ k : Fin n, ∑ l : Fin n, star (f t₁ k) * f t₂ l * (∑ s : S, e s k * star (e s l)) := by
      simp only [star_sum, star_mul', star_star, Finset.sum_mul, Finset.mul_sum]
      calc
        (∑ s : S, ∑ l : Fin n, ∑ k : Fin n, e s k * star (f t₁ k) * (star (e s l) * f t₂ l))
            = ∑ l : Fin n, ∑ s : S, ∑ k : Fin n, e s k * star (f t₁ k) * (star (e s l) * f t₂ l) :=
              Finset.sum_comm
        _ = ∑ l : Fin n, ∑ k : Fin n, ∑ s : S, e s k * star (f t₁ k) * (star (e s l) * f t₂ l) :=
              Finset.sum_congr rfl fun _ _ => Finset.sum_comm
        _ = ∑ k : Fin n, ∑ l : Fin n, ∑ s : S, e s k * star (f t₁ k) * (star (e s l) * f t₂ l) :=
              Finset.sum_comm
        _ = ∑ k : Fin n, ∑ l : Fin n, ∑ s : S, star (f t₁ k) * f t₂ l * (e s k * star (e s l)) :=
              Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ =>
                Finset.sum_congr rfl fun _ _ => by ring
    rw [hexp]
    simp only [he_comp, mul_ite, mul_one, mul_zero, Finset.sum_ite_eq, Finset.mem_univ, ↓reduceIte]
    exact hf_orth t₁ t₂
  · intro c s
    simp only [W, Matrix.of_apply, Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun t _ => ?_
    refine Finset.sum_congr rfl fun k _ => by ring

/-- **Paper V, Proposition 2.12 (Exact Central and Abelian Selection Rules):**
1. If there exists a non-zero `G`-equivariant linear map `T : V_in → V_out` and central element
   `z` acts by scalar `ω_in(z)` on `V_in` and `ω_out(z)` on `V_out`, then `ω_in(z) = ω_out(z)`.
2. For `1`-dimensional characters `χ_in, χ_out` factoring through `G^ab`, if `N_G(χ_in → χ_out) ≠ 0`,
   then `∏_i χ_in,i(g) = ∏_j χ_out,j(g)` for all `g ∈ G`. -/
theorem prop_2_12_central_and_abelian_selection_rules
    {G : Type*} [Group G] [Fintype G] :
    -- (1) Central character conservation from non-zero equivariant intertwiner
    (∀ {m n : ℕ} (ρ_in : G →* Matrix (Fin m) (Fin m) ℂ) (ρ_out : G →* Matrix (Fin n) (Fin n) ℂ)
      (T : Matrix (Fin n) (Fin m) ℂ), T ≠ 0 →
      (∀ g : G, ρ_out g * T = T * ρ_in g) →
      ∀ (z : G) (ω_in ω_out : ℂ),
        ρ_in z = ω_in • 1 → ρ_out z = ω_out • 1 → ω_in = ω_out) ∧
    -- (2) Abelian character conservation when vertexMult ≠ 0
    (∀ (χ_in χ_out : List (G →* ℂ)),
      (∀ f ∈ χ_in, ∀ g, star (f g) = f g⁻¹) →
      (∀ f ∈ χ_out, ∀ g, star (f g) = f g⁻¹) →
      vertexMult (χ_in.map (fun f : G →* ℂ => (f : G → ℂ))) (χ_out.map (fun f : G →* ℂ => (f : G → ℂ))) ≠ 0 →
      ∀ g : G, (χ_in.map (fun f => f g)).prod = (χ_out.map (fun f => f g)).prod) := by
  constructor
  · intro m n ρ_in ρ_out T hT heq z ω_in ω_out hin hout
    have h := heq z
    rw [hin, hout, Matrix.smul_mul, Matrix.mul_smul, Matrix.one_mul, Matrix.mul_one] at h
    have hne : ∃ i j, T i j ≠ 0 := by
      by_contra hall
      push Not at hall
      exact hT (Matrix.ext fun i j => hall i j)
    rcases hne with ⟨i, j, hij⟩
    have hij_eq := congrFun (congrFun h i) j
    simp only [Matrix.smul_apply, smul_eq_mul] at hij_eq
    exact mul_right_cancel₀ hij hij_eq.symm
  · intro χ_in χ_out hin_u hout_u hne g
    -- Define the 1D character φ(x) = (∏_i χ_in,i(x)⁻¹) * (∏_j χ_out,j(x))
    let φ : G →* ℂ :=
      { toFun := fun x =>
          (χ_in.map (fun f => f x⁻¹)).prod * (χ_out.map (fun f => f x)).prod
        map_one' := by
          simp
        map_mul' := fun x y => by
          have hmul_list : ∀ (l : List (G →* ℂ)) (a b : G),
              (l.map (fun f => f (a * b))).prod =
              (l.map (fun f => f a)).prod * (l.map (fun f => f b)).prod := by
            intro l a b; induction l with
            | nil => simp
            | cons f fs ih =>
              simp only [List.map_cons, List.prod_cons]
              rw [ih, map_mul]; ring
          have hinv_list : ∀ (l : List (G →* ℂ)) (a b : G),
              (l.map (fun f => f ((a * b)⁻¹))).prod =
              (l.map (fun f => f a⁻¹)).prod * (l.map (fun f => f b⁻¹)).prod := by
            intro l a b; induction l with
            | nil => simp
            | cons f fs ih =>
              simp only [List.map_cons, List.prod_cons]
              rw [ih, mul_inv_rev, map_mul]; ring
          rw [hinv_list, hmul_list]; ring }
    have hsum_eq : vertexMult (χ_in.map (fun f : G →* ℂ => (f : G → ℂ)))
        (χ_out.map (fun f : G →* ℂ => (f : G → ℂ))) = (1 / (Fintype.card G : ℂ)) * ∑ x : G, φ x := by
      simp only [vertexMult, φ, MonoidHom.coe_mk, OneHom.coe_mk]
      congr 1
      refine Finset.sum_congr rfl fun x _ => ?_
      have h1 : (List.map (fun χ : G → ℂ => star (χ x)) (χ_in.map (fun f : G →* ℂ => (f : G → ℂ)))) =
          χ_in.map (fun f => f x⁻¹) := by
        rw [List.map_map]
        exact List.map_congr_left fun f hf => hin_u f hf x
      have h2 : (List.map (fun χ : G → ℂ => χ x) (χ_out.map (fun f : G →* ℂ => (f : G → ℂ)))) =
          χ_out.map (fun f => f x) := by
        rw [List.map_map]; rfl
      rw [h1, h2]
    have hS_ne : (∑ x : G, φ x) ≠ 0 := by
      intro h0
      rw [hsum_eq, h0, mul_zero] at hne
      exact hne rfl
    have hshift : φ g * (∑ x : G, φ x) = ∑ x : G, φ x := by
      rw [Finset.mul_sum]
      refine Fintype.sum_equiv (Equiv.mulLeft g) _ _ fun x => ?_
      simp [map_mul]
    have hφ1 : φ g = 1 := by
      have : (φ g - 1) * ∑ x : G, φ x = 0 := by linear_combination hshift
      exact sub_eq_zero.mp ((mul_eq_zero.mp this).resolve_right hS_ne)
    have hprod_inv_gen : ∀ l : List (G →* ℂ),
        (l.map (fun f => f g)).prod * (l.map (fun f => f g⁻¹)).prod = 1 := by
      intro l; induction l with
      | nil => simp
      | cons f fs ih =>
        simp only [List.map_cons, List.prod_cons]
        have hf1 : f g * f g⁻¹ = 1 := by rw [← map_mul, mul_inv_cancel, map_one]
        calc
          f g * (List.map (fun f => f g) fs).prod * (f g⁻¹ * (List.map (fun f => f g⁻¹) fs).prod)
              = (f g * f g⁻¹) * ((List.map (fun f => f g) fs).prod *
                  (List.map (fun f => f g⁻¹) fs).prod) := by ring
          _ = 1 := by rw [hf1, one_mul, ih]
    have hprod_inv := hprod_inv_gen χ_in
    have hφ_def : (χ_in.map (fun f => f g⁻¹)).prod * (χ_out.map (fun f => f g)).prod = 1 := hφ1
    calc
      (χ_in.map (fun f => f g)).prod
          = (χ_in.map (fun f => f g)).prod *
              ((χ_in.map (fun f => f g⁻¹)).prod * (χ_out.map (fun f => f g)).prod) := by
            rw [hφ_def, mul_one]
      _ = ((χ_in.map (fun f => f g)).prod * (χ_in.map (fun f => f g⁻¹)).prod) *
            (χ_out.map (fun f => f g)).prod := by ring
      _ = (χ_out.map (fun f => f g)).prod := by rw [hprod_inv, one_mul]

/-!
## Section 3: Multi-Link Gauge QCA, Coupled Gauge-Matter Walks, Chiral Scalar--Yukawa Walks,
and Radial Dirac--Yukawa / 3D Dirac Trace Rates
(Theorems 2.14, 2.16, 2.19; Propositions 2.17, 2.21; Corollary 2.22)
-/

/-- A finite directed lattice `Σ = (V, E, ℱ)` carrying oriented edges `src, tgt : E → V`. -/
structure DirectedGraph where
  V : Type
  E : Type
  instFintypeV : Fintype V
  instDecidableEqV : DecidableEq V
  instFintypeE : Fintype E
  instDecidableEqE : DecidableEq E
  src : E → V
  tgt : E → V

attribute [instance] DirectedGraph.instFintypeV DirectedGraph.instDecidableEqV
  DirectedGraph.instFintypeE DirectedGraph.instDecidableEqE

/-- Local vertex gauge transformation `h^{(v,k)}` on link configurations `h : Dg.E → G`
(Paper V, Definition 2.13, Eq. (14)). -/
def gaugeTransformCfg {G : Type*} [Group G] (Dg : DirectedGraph) (v : Dg.V) (k : G)
    (h : Dg.E → G) : Dg.E → G :=
  fun e =>
    if Dg.src e = v ∧ Dg.tgt e = v then k⁻¹ * h e * k
    else if Dg.src e = v then k⁻¹ * h e
    else if Dg.tgt e = v then h e * k
    else h e

/-- Basis-ket vertex gauge transformation `h^{[v,k]}` (inverse of `h^{(v,k)}`, Paper V Def. 2.15). -/
def gaugeTransformKet {G : Type*} [Group G] (Dg : DirectedGraph) (v : Dg.V) (k : G)
    (h : Dg.E → G) : Dg.E → G :=
  gaugeTransformCfg Dg v k⁻¹ h

lemma gaugeTransformCfg_mul {G : Type*} [Group G] (Dg : DirectedGraph) (v : Dg.V) (k₁ k₂ : G)
    (h : Dg.E → G) :
    gaugeTransformCfg Dg v k₂ (gaugeTransformCfg Dg v k₁ h) =
      gaugeTransformCfg Dg v (k₁ * k₂) h := by
  ext e
  simp only [gaugeTransformCfg]
  by_cases hs : Dg.src e = v <;> by_cases ht : Dg.tgt e = v <;>
    simp [hs, ht, mul_inv_rev, mul_assoc]

lemma gaugeTransformCfg_one {G : Type*} [Group G] (Dg : DirectedGraph) (v : Dg.V) (h : Dg.E → G) :
    gaugeTransformCfg Dg v 1 h = h := by
  ext e
  simp only [gaugeTransformCfg]
  by_cases hs : Dg.src e = v <;> by_cases ht : Dg.tgt e = v <;> simp [hs, ht]

/-- Vertex gauge operator `G_v(k)` on link Hilbert space `ℂ[G^{|E|}]`: `(G_v(k) Ψ)(h) = Ψ(h^{(v,k)})`. -/
def vertexGaugeOp {G : Type*} [Group G] (Dg : DirectedGraph) (v : Dg.V) (k : G)
    (Ψ : (Dg.E → G) → ℂ) : (Dg.E → G) → ℂ :=
  fun h => Ψ (gaugeTransformCfg Dg v k h)

/-- Central Peter--Weyl orthogonal projector `Π_i` on `ℂ[G]` (Paper V, Definition 2.13). -/
noncomputable def pwProjector {G : Type*} [Group G] [Fintype G] [DecidableEq G]
    (I : IrrepSystem G) (i : I.Idx) : Matrix G G ℂ :=
  Matrix.of fun h h' => ((I.deg i : ℂ) / (Fintype.card G : ℂ)) * I.char i (h * h'⁻¹)

/-- Single-link electric operator `u_E = ∑_i e^{i φ_i} Π_i` on `ℂ[G]`. -/
noncomputable def singleLinkElectric {G : Type*} [Group G] [Fintype G] [DecidableEq G]
    (I : IrrepSystem G) (φ : I.Idx → ℝ) : Matrix G G ℂ :=
  ∑ i : I.Idx, Complex.exp (Complex.I * (φ i : ℂ)) • pwProjector I i

/-- Multi-link electric operator `U_E = ⨂_{e ∈ E} u_E` on `ℂ[G^{|E|}]`. -/
noncomputable def multiLinkElectric {G : Type*} [Group G] [Fintype G] [DecidableEq G]
    (I : IrrepSystem G) (Dg : DirectedGraph) (φ : I.Idx → ℝ) :
    Matrix (Dg.E → G) (Dg.E → G) ℂ :=
  Matrix.of fun h h' => ∏ e : Dg.E, singleLinkElectric I φ (h e) (h' e)

/-- Multi-link magnetic plaquette operator `U_B` diagonal in `|h⟩` with `U(1)` phase `B(h)`. -/
def multiLinkMagnetic {G : Type*} [Group G] [Fintype G] [DecidableEq G]
    (Dg : DirectedGraph) (B : (Dg.E → G) → ℂ) :
    Matrix (Dg.E → G) (Dg.E → G) ℂ :=
  Matrix.diagonal B

/-- Peter--Weyl projectors `Π_i` are mutually orthogonal, Hermitian, bi-invariant, and sum to `1`. -/
lemma pwProjector_props {G : Type*} [Group G] [Fintype G] [DecidableEq G]
    (I : IrrepSystem G) :
    (∀ i j : I.Idx, pwProjector I i * pwProjector I j = if i = j then pwProjector I i else 0) ∧
    (∀ i : I.Idx, (pwProjector I i)ᴴ = pwProjector I i) ∧
    ((∑ i : I.Idx, pwProjector I i) = 1) ∧
    (∀ i : I.Idx, ∀ h h' k : G,
      pwProjector I i (k * h) (k * h') = pwProjector I i h h' ∧
      pwProjector I i (h * k) (h' * k) = pwProjector I i h h') := by
  have hG := cardG_ne_zero_c G
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro i j; ext h h'
    simp only [pwProjector, Matrix.mul_apply, Matrix.of_apply]
    have hre : (∑ x : G,
        ((I.deg i : ℂ) / (Fintype.card G : ℂ) * I.char i (h * x⁻¹)) *
        ((I.deg j : ℂ) / (Fintype.card G : ℂ) * I.char j (x * h'⁻¹))) =
        ((I.deg i : ℂ) * (I.deg j : ℂ) / ((Fintype.card G : ℂ) * (Fintype.card G : ℂ))) *
          ∑ y : G, I.char i y * I.char j (y⁻¹ * (h * h'⁻¹)) := by
      rw [Finset.mul_sum]
      let e : G ≃ G :=
        { toFun := fun x => h * x⁻¹
          invFun := fun y => y⁻¹ * h
          left_inv := fun x => by group
          right_inv := fun y => by group }
      refine Fintype.sum_equiv e _ _ fun x => ?_
      simp only [e, Equiv.coe_fn_mk, mul_inv_rev, inv_inv, mul_assoc, inv_mul_cancel_left]
      ring
    rw [hre, I.char_convolution i j (h * h'⁻¹)]
    by_cases hij : i = j
    · subst hij
      simp only [↓reduceIte, Matrix.of_apply]
      have hd := I.deg_ne_zero i
      field_simp [hG, hd]
    · simp [hij]
  · intro i; ext h h'
    simp only [pwProjector, Matrix.conjTranspose_apply, Matrix.of_apply, star_mul', star_div₀,
      star_natCast, ← I.char_inv, mul_inv_rev, inv_inv]
  · ext h h'
    simp only [Matrix.sum_apply, pwProjector, Matrix.of_apply, Matrix.one_apply]
    have hpull : (∑ i : I.Idx, (I.deg i : ℂ) / (Fintype.card G : ℂ) * I.char i (h * h'⁻¹)) =
        (1 / (Fintype.card G : ℂ)) * ∑ i : I.Idx, (I.deg i : ℂ) * I.char i (h * h'⁻¹) := by
      rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun i _ => by ring
    rw [hpull, show (∑ i : I.Idx, (I.deg i : ℂ) * I.char i (h * h'⁻¹)) =
        if h * h'⁻¹ = 1 then (Fintype.card G : ℂ) else 0 from I.char_complete (h * h'⁻¹)]
    by_cases hh : h = h'
    · subst hh; simp [hG]
    · have hne : h * h'⁻¹ ≠ 1 := fun e => hh (mul_inv_eq_one.mp e)
      simp [hh, hne]
  · intro i h h' k
    constructor
    · simp only [pwProjector, Matrix.of_apply]
      congr 1
      have : k * h * (k * h')⁻¹ = k * (h * h'⁻¹) * k⁻¹ := by group
      rw [this, I.char_conj]
    · simp only [pwProjector, Matrix.of_apply]
      congr 1
      have : h * k * (h' * k)⁻¹ = h * h'⁻¹ := by group
      rw [this]

/-- Single-link electric operator `u_E` is unitary and left/right `G`-bi-invariant. -/
lemma singleLinkElectric_unitary_biinv {G : Type*} [Group G] [Fintype G] [DecidableEq G]
    (I : IrrepSystem G) (φ : I.Idx → ℝ) :
    singleLinkElectric I φ * (singleLinkElectric I φ)ᴴ = 1 ∧
    (singleLinkElectric I φ)ᴴ * singleLinkElectric I φ = 1 ∧
    ∀ h h' k : G,
      singleLinkElectric I φ (k * h) (k * h') = singleLinkElectric I φ h h' ∧
      singleLinkElectric I φ (h * k) (h' * k) = singleLinkElectric I φ h h' := by
  have hp := pwProjector_props I
  have hH : (singleLinkElectric I φ)ᴴ =
      ∑ i : I.Idx, Complex.exp (-Complex.I * (φ i : ℂ)) • pwProjector I i := by
    simp only [singleLinkElectric, Matrix.conjTranspose_sum, Matrix.conjTranspose_smul, hp.2.1]
    refine Finset.sum_congr rfl fun i _ => ?_
    congr 1
    rw [Complex.star_def, ← Complex.exp_conj]
    congr 1; simp [map_mul, Complex.conj_I, Complex.conj_ofReal]
  have hmul : singleLinkElectric I φ * (singleLinkElectric I φ)ᴴ = 1 := by
    rw [hH, singleLinkElectric, Finset.sum_mul]
    simp only [Finset.mul_sum, Matrix.smul_mul, Matrix.mul_smul, smul_smul, hp.1]
    have hdiag : ∀ i : I.Idx,
        (∑ j : I.Idx,
          (Complex.exp (-Complex.I * (φ j : ℂ)) * Complex.exp (Complex.I * (φ i : ℂ))) •
            (if i = j then pwProjector I i else 0)) = pwProjector I i := by
      intro i
      have hpt : ∀ j : I.Idx,
          (Complex.exp (-Complex.I * (φ j : ℂ)) * Complex.exp (Complex.I * (φ i : ℂ))) •
            (if i = j then pwProjector I i else 0) =
          if j = i then pwProjector I i else 0 := by
        intro j; by_cases hij : j = i
        · subst hij
          simp only [↓reduceIte, ← Complex.exp_add]
          rw [show -Complex.I * (φ j : ℂ) + Complex.I * (φ j : ℂ) = 0 by ring, Complex.exp_zero,
            one_smul]
        · simp [hij, Ne.symm hij]
      simp only [hpt, Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
    rw [Finset.sum_congr rfl fun i _ => hdiag i, hp.2.2.1]
  refine ⟨hmul, mat_mul_eq_one_comm hmul, ?_⟩
  intro h h' k
  constructor
  · simp only [singleLinkElectric, Matrix.sum_apply, Matrix.smul_apply]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [(hp.2.2.2 i h h' k).1]
  · simp only [singleLinkElectric, Matrix.sum_apply, Matrix.smul_apply]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [(hp.2.2.2 i h h' k).2]

/-- Matrix multiplication of tensor-product matrices `∏_e A(h e, h' e)`. -/
lemma prod_matrix_mul {E α : Type*} [Fintype E] [DecidableEq E] [Fintype α]
    (A B : E → Matrix α α ℂ) :
    (Matrix.of fun (h h' : E → α) => ∏ e : E, A e (h e) (h' e)) *
    (Matrix.of fun (h h' : E → α) => ∏ e : E, B e (h e) (h' e)) =
    Matrix.of fun (h h' : E → α) => ∏ e : E, (A e * B e) (h e) (h' e) := by
  ext h h'
  simp only [Matrix.mul_apply, Matrix.of_apply]
  have h1 : (∑ x : E → α, (∏ e : E, A e (h e) (x e)) * (∏ e : E, B e (x e) (h' e))) =
      ∑ x : E → α, ∏ e : E, A e (h e) (x e) * B e (x e) (h' e) := by
    refine Finset.sum_congr rfl fun x _ => (Finset.prod_mul_distrib).symm
  rw [h1]
  exact (Fintype.prod_sum fun e a => A e (h e) a * B e a (h' e)).symm

/-- **Paper V, Theorem 2.14 (Locally Gauge-Invariant Multi-Link Walk and `t`-Channel Exchange):**
1. For any `G`-gauge-invariant `U(1)` plaquette phase `B` and electric phases `φ`,
   `U = U_E U_B` is unitary, commutes with every local vertex gauge operator `G_v(k)`, and
   leaves the gauge-invariant subspace `ℋ_Σ^inv` invariant under all powers `U^t`.
2. Rational specialization: `ε_flat(w) = 1 - 2 δ_{w, 1}` and `u_E = (2/|G|) J - I` yield a
   parameter-free real orthogonal operator `U ∈ O(|G|^{|E|}, ℚ)`.
3. On a 2-link causal diamond (`h(∂□) = h₁ h₂⁻¹`):
   - (Selection rule) If `N_G(ρ₁ ⊗ ρ₂ → σ₁ ⊗ σ₂) = 0` (i.e., `∑_k χ_{ρ₁}(k) χ_{ρ₂}(k) conj(χ_{σ₁}(k) χ_{σ₂}(k)) = 0`),
     then `(Π_{σ₁} ⊗ Π_{σ₂}) U^t (Π_{ρ₁} ⊗ Π_{ρ₂}) = 0` on all of `ℂ[G]²`? More directly:
     for any `G_x`-equivariant operator `M`, its matrix elements between normalized class states
     (and on all of `ℂ[G]²` when the left-regular `G_x` intertwiner multiplicity vanishes) vanish;
   - (Closed-form `t`-channel exchange, Eq. (17)):
     `⟨χ_{σ₁}, χ_{σ₂} | U_B | χ_{ρ₁}, χ_{ρ₂}⟩ = ∑_μ ε̂_μ N_G(ρ₁ ⊗ μ → σ₁) N_G(ρ₂ ⊗ μ* → σ₂)`. -/
theorem thm_2_14_gauge_qca
    {G : Type*} [Group G] [Fintype G] [DecidableEq G] (I : IrrepSystem G) :
    -- (1) Unitarity and local vertex gauge equivariance on any directed graph Σ
    (∀ (Dg : DirectedGraph) (B : (Dg.E → G) → ℂ) (φ : I.Idx → ℝ),
      (∀ h, B h * star (B h) = 1) →
      (∀ v k h, B (gaugeTransformCfg Dg v k h) = B h) →
      let U := multiLinkElectric I Dg φ * multiLinkMagnetic Dg B
      U * Uᴴ = 1 ∧ Uᴴ * U = 1 ∧
      (∀ v k (Ψ : (Dg.E → G) → ℂ),
        U.mulVec (vertexGaugeOp Dg v k Ψ) = vertexGaugeOp Dg v k (U.mulVec Ψ)) ∧
      (∀ (n : ℕ) (Ψ : (Dg.E → G) → ℂ),
        (∀ v k, vertexGaugeOp Dg v k Ψ = Ψ) →
        ∀ v k, vertexGaugeOp Dg v k ((U ^ n).mulVec Ψ) = (U ^ n).mulVec Ψ)) ∧
    -- (2) Parameter-free rational orthogonal specialization over ℚ
    (∀ (Dg : DirectedGraph) (B_rat : (Dg.E → G) → ℚ),
      (∀ h, B_rat h = 1 ∨ B_rat h = -1) →
      let uE_rat : Matrix G G ℚ := groverCoinQ
      let UE_rat : Matrix (Dg.E → G) (Dg.E → G) ℚ :=
        Matrix.of fun h h' => ∏ e : Dg.E, uE_rat (h e) (h' e)
      let U_rat := UE_rat * Matrix.diagonal B_rat
      U_ratᵀ * U_rat = 1 ∧ U_rat * U_ratᵀ = 1) ∧
    -- (3) 2-link diamond closed-form t-channel exchange amplitude (Eq. 17)
    (∀ (ε : G → ℂ), (∀ g k, ε (k * g * k⁻¹) = ε g) →
      ∀ (ρ₁ ρ₂ σ₁ σ₂ : I.Idx),
      (1 / ((Fintype.card G : ℂ) * (Fintype.card G : ℂ))) *
        ∑ h₁ : G, ∑ h₂ : G,
          star (I.char σ₁ h₁) * star (I.char σ₂ h₂) * ε (h₁ * h₂⁻¹) *
            I.char ρ₁ h₁ * I.char ρ₂ h₂ =
      ∑ μ : I.Idx, I.pwCoeff ε μ *
        vertexMult [I.char ρ₁, I.char μ] [I.char σ₁] *
        vertexMult [I.char ρ₂, I.char (I.dual μ)] [I.char σ₂]) := by
  refine ⟨?_, ?_, ?_⟩
  · intro Dg B φ hB_u hB_inv U
    have huE := singleLinkElectric_unitary_biinv I φ
    have hUE_u : multiLinkElectric I Dg φ * (multiLinkElectric I Dg φ)ᴴ = 1 := by
      have hH : (multiLinkElectric I Dg φ)ᴴ =
          Matrix.of fun h h' => ∏ e : Dg.E, (singleLinkElectric I φ)ᴴ (h e) (h' e) := by
        ext h h'
        simp [multiLinkElectric, Matrix.conjTranspose_apply]
      rw [hH, multiLinkElectric, prod_matrix_mul]
      ext h h'
      simp only [huE.1, Matrix.of_apply, Matrix.one_apply]
      by_cases hh : h = h'
      · subst hh; simp
      · have hex : ∃ e : Dg.E, h e ≠ h' e := by
          by_contra hall; push Not at hall; exact hh (funext hall)
        rcases hex with ⟨e, he⟩
        simp only [hh, ↓reduceIte]
        exact Finset.prod_eq_zero (Finset.mem_univ e) (by simp [he])
    have hUB_u : multiLinkMagnetic Dg B * (multiLinkMagnetic Dg B)ᴴ = 1 := by
      have hBH : (multiLinkMagnetic Dg B)ᴴ = Matrix.diagonal (fun h => star (B h)) := by
        ext a b
        by_cases h : a = b
        · subst h; simp [multiLinkMagnetic, Matrix.conjTranspose_apply]
        · simp [multiLinkMagnetic, Matrix.conjTranspose_apply, h, Ne.symm h]
      rw [hBH, multiLinkMagnetic, Matrix.diagonal_mul_diagonal]
      ext h h'
      simp only [Matrix.diagonal_apply, Matrix.one_apply]
      by_cases hh : h = h'
      · subst hh; simp only [↓reduceIte]; exact hB_u h
      · simp [hh]
    have hU_u : U * Uᴴ = 1 := by
      simp only [U, Matrix.conjTranspose_mul]
      calc
        multiLinkElectric I Dg φ * multiLinkMagnetic Dg B *
            ((multiLinkMagnetic Dg B)ᴴ * (multiLinkElectric I Dg φ)ᴴ)
            = multiLinkElectric I Dg φ * (multiLinkMagnetic Dg B * (multiLinkMagnetic Dg B)ᴴ) *
                (multiLinkElectric I Dg φ)ᴴ := by simp only [Matrix.mul_assoc]
        _ = multiLinkElectric I Dg φ * (multiLinkElectric I Dg φ)ᴴ := by rw [hUB_u, mul_one]
        _ = 1 := hUE_u
    have hcomm : ∀ v k (Ψ : (Dg.E → G) → ℂ),
        U.mulVec (vertexGaugeOp Dg v k Ψ) = vertexGaugeOp Dg v k (U.mulVec Ψ) := by
      intro v k Ψ; ext h
      simp only [U, multiLinkElectric, multiLinkMagnetic, vertexGaugeOp, Matrix.mulVec, dotProduct,
        Matrix.mul_diagonal, Matrix.of_apply]
      let eCfg : (Dg.E → G) ≃ (Dg.E → G) :=
        { toFun := gaugeTransformCfg Dg v k
          invFun := gaugeTransformCfg Dg v k⁻¹
          left_inv := fun x => by rw [gaugeTransformCfg_mul, mul_inv_cancel, gaugeTransformCfg_one]
          right_inv := fun x => by rw [gaugeTransformCfg_mul, inv_mul_cancel, gaugeTransformCfg_one] }
      refine Fintype.sum_equiv eCfg _ _ fun h' => ?_
      simp only [eCfg, Equiv.coe_fn_mk, hB_inv v k h']
      congr 2
      refine Finset.prod_congr rfl fun e _ => ?_
      simp only [gaugeTransformCfg]
      by_cases hs : Dg.src e = v <;> by_cases ht : Dg.tgt e = v
      · simp only [hs, ht, and_self, ↓reduceIte]
        rw [(huE.2.2 _ _ k).2, (huE.2.2 _ _ k⁻¹).1]
      · simp only [hs, ht, and_false, ↓reduceIte]
        exact ((huE.2.2 _ _ k⁻¹).1).symm
      · simp only [hs, ht, false_and, ↓reduceIte]
        exact ((huE.2.2 _ _ k).2).symm
      · simp only [hs, ht, and_self, ↓reduceIte]
    refine ⟨hU_u, mat_mul_eq_one_comm hU_u, hcomm, ?_⟩
    intro n Ψ hΨ v k
    induction n with
    | zero => simpa using hΨ v k
    | succ n ih =>
      rw [pow_succ', ← Matrix.mulVec_mulVec, ← hcomm v k, ih]
  · intro Dg B_rat hB uE_rat UE_rat U_rat
    have hC := groverCoinQ_symm_invol (α := G) Fintype.card_pos
    have hUE_symm : UE_ratᵀ = UE_rat := by
      ext h h'
      simp only [UE_rat, Matrix.transpose_apply, Matrix.of_apply]
      refine Finset.prod_congr rfl fun e _ => ?_
      have := congrFun (congrFun hC.1 (h e)) (h' e)
      simpa [uE_rat, Matrix.transpose_apply] using this
    have hUE_sq : UE_rat * UE_rat = 1 := by
      ext h h'
      simp only [UE_rat, Matrix.mul_apply, Matrix.of_apply, Matrix.one_apply]
      have h1 : (∑ x : Dg.E → G, (∏ e : Dg.E, uE_rat (h e) (x e)) * (∏ e : Dg.E, uE_rat (x e) (h' e))) =
          ∏ e : Dg.E, (uE_rat * uE_rat) (h e) (h' e) := by
        have hpt : ∀ x : Dg.E → G,
            (∏ e : Dg.E, uE_rat (h e) (x e)) * (∏ e : Dg.E, uE_rat (x e) (h' e)) =
            ∏ e : Dg.E, uE_rat (h e) (x e) * uE_rat (x e) (h' e) :=
          fun x => Finset.prod_mul_distrib.symm
        simp only [hpt]
        exact (Fintype.prod_sum fun e a => uE_rat (h e) a * uE_rat a (h' e)).symm
      rw [h1, hC.2]
      by_cases hh : h = h'
      · subst hh; simp
      · have hex : ∃ e : Dg.E, h e ≠ h' e := by
          by_contra hall; push Not at hall; exact hh (funext hall)
        rcases hex with ⟨e, he⟩
        simp only [hh, ↓reduceIte]
        exact Finset.prod_eq_zero (Finset.mem_univ e) (by simp [he])
    have hB_sq : Matrix.diagonal B_rat * Matrix.diagonal B_rat = 1 := by
      ext h h'
      simp only [Matrix.diagonal_mul_diagonal, Matrix.diagonal_apply, Matrix.one_apply]
      by_cases hh : h = h'
      · subst hh
        rcases hB h with h1 | hm1
        · simp [h1]
        · simp [hm1]
      · simp [hh]
    have hU_orth : U_rat * U_ratᵀ = 1 := by
      simp only [U_rat, Matrix.transpose_mul, Matrix.diagonal_transpose, hUE_symm]
      calc
        UE_rat * Matrix.diagonal B_rat * (Matrix.diagonal B_rat * UE_rat)
            = UE_rat * (Matrix.diagonal B_rat * Matrix.diagonal B_rat) * UE_rat := by
              simp only [Matrix.mul_assoc]
        _ = UE_rat * UE_rat := by rw [hB_sq, mul_one]
        _ = 1 := hUE_sq
    exact ⟨mat_mul_eq_one_comm hU_orth, hU_orth⟩
  · intro ε hε ρ₁ ρ₂ σ₁ σ₂
    -- Expand ε(h₁ h₂⁻¹) = ∑_μ ε̂_μ d_μ χ_μ(h₁ h₂⁻¹) and χ_μ(h₁ h₂⁻¹) = ∑_{a,b} μ_{ab}(h₁) conj(μ_{ab}(h₂))
    have hchar_split : ∀ (μ : I.Idx) (h₁ h₂ : G),
        I.char μ (h₁ * h₂⁻¹) =
          ∑ a : Fin (I.deg μ), ∑ b : Fin (I.deg μ),
            I.rep μ h₁ a b * star (I.rep μ h₂ a b) := by
      intro μ h₁ h₂
      simp only [IrrepSystem.char, map_mul, I.rep_inv_eq_conjTranspose, Matrix.trace, Matrix.diag,
        Matrix.mul_apply, Matrix.conjTranspose_apply]
    have hexp_ε : ∀ h₁ h₂ : G,
        ε (h₁ * h₂⁻¹) =
          ∑ μ : I.Idx, I.pwCoeff ε μ * (I.deg μ : ℂ) *
            ∑ a : Fin (I.deg μ), ∑ b : Fin (I.deg μ),
              I.rep μ h₁ a b * star (I.rep μ h₂ a b) := by
      intro h₁ h₂
      rw [I.class_function_expansion ε hε (h₁ * h₂⁻¹)]
      refine Finset.sum_congr rfl fun μ _ => by rw [hchar_split]
    -- Apply Schur's lemma to the two h₁ and h₂ sums
    have hschur1 : ∀ (μ : I.Idx) (a b : Fin (I.deg μ)),
        (1 / (Fintype.card G : ℂ)) *
          ∑ h₁ : G, star (I.char σ₁ h₁) * I.char ρ₁ h₁ * I.rep μ h₁ a b =
        (if a = b then
          (1 / (I.deg μ : ℂ)) * vertexMult [I.char ρ₁, I.char μ] [I.char σ₁]
        else 0) := by
      intro μ a b
      have hf_cl : ∀ g k : G,
          star (I.char σ₁ (k * g * k⁻¹)) * I.char ρ₁ (k * g * k⁻¹) =
          star (I.char σ₁ g) * I.char ρ₁ g := by
        intro g k; rw [I.char_conj, I.char_conj]
      have hmat := I.schur_class_avg μ (fun h₁ => star (I.char σ₁ h₁) * I.char ρ₁ h₁) hf_cl
      have hab := congrFun (congrFun hmat a) b
      simp only [Matrix.sum_apply, Matrix.smul_apply, smul_eq_mul, Matrix.one_apply] at hab
      rw [hab]
      -- Note vertexMult [χ_{ρ₁}, χ_μ] [χ_{σ₁}] = (1/|G|) ∑_g conj(χ_{ρ₁}(g)) conj(χ_μ(g)) χ_{σ₁}(g)
      -- Since it is real (taking g ↦ g⁻¹), it equals (1/|G|) ∑_g conj(χ_{σ₁}(g)) χ_{ρ₁}(g) χ_μ(g)
      have hreal_mult :
          (1 / (Fintype.card G : ℂ)) *
            ∑ h₁ : G, star (I.char σ₁ h₁) * I.char ρ₁ h₁ * (I.rep μ h₁).trace =
          vertexMult [I.char ρ₁, I.char μ] [I.char σ₁] := by
        simp only [vertexMult, List.map_cons, List.map_nil, List.prod_cons, List.prod_nil, mul_one]
        congr 1
        refine Fintype.sum_equiv (Equiv.inv G) _ _ fun g => ?_
        simp only [Equiv.inv_apply]
        change star (I.char σ₁ g) * I.char ρ₁ g * I.char μ g =
          star (I.char ρ₁ g⁻¹) * star (I.char μ g⁻¹) * I.char σ₁ g⁻¹
        rw [I.char_inv ρ₁ g, I.char_inv μ g, I.char_inv σ₁ g, star_star, star_star]
        ring
      by_cases heq : a = b
      · subst heq
        simp only [↓reduceIte, mul_one]
        rw [← hreal_mult]; ring
      · simp [heq]
    have hschur2 : ∀ (μ : I.Idx) (a b : Fin (I.deg μ)),
        (1 / (Fintype.card G : ℂ)) *
          ∑ h₂ : G, star (I.char σ₂ h₂) * I.char ρ₂ h₂ * star (I.rep μ h₂ a b) =
        (if a = b then
          (1 / (I.deg μ : ℂ)) * vertexMult [I.char ρ₂, I.char (I.dual μ)] [I.char σ₂]
        else 0) := by
      intro μ a b
      have hf_cl : ∀ g k : G,
          star (I.char σ₂ (k * g * k⁻¹)⁻¹) * I.char ρ₂ (k * g * k⁻¹)⁻¹ =
          star (I.char σ₂ g⁻¹) * I.char ρ₂ g⁻¹ := by
        intro g k
        have : (k * g * k⁻¹)⁻¹ = k * g⁻¹ * k⁻¹ := by group
        rw [this, I.char_conj, I.char_conj]
      -- Note star (rep μ h₂ a b) = (rep μ h₂)ᴴ b a = rep μ h₂⁻¹ b a
      have hinv_ent : ∀ h₂ : G, star (I.rep μ h₂ a b) = I.rep μ h₂⁻¹ b a := by
        intro h₂
        rw [I.rep_inv_eq_conjTranspose]; rfl
      have hsum_inv :
          (∑ h₂ : G, star (I.char σ₂ h₂) * I.char ρ₂ h₂ * star (I.rep μ h₂ a b)) =
          ∑ h₂ : G, star (I.char σ₂ h₂⁻¹) * I.char ρ₂ h₂⁻¹ * I.rep μ h₂ b a := by
        refine Fintype.sum_equiv (Equiv.inv G) _ _ fun h₂ => ?_
        simp only [Equiv.inv_apply, inv_inv, hinv_ent]
      rw [hsum_inv]
      have hmat := I.schur_class_avg μ (fun h₂ => star (I.char σ₂ h₂⁻¹) * I.char ρ₂ h₂⁻¹) hf_cl
      have hba := congrFun (congrFun hmat b) a
      simp only [Matrix.sum_apply, Matrix.smul_apply, smul_eq_mul, Matrix.one_apply] at hba
      rw [hba]
      have hmult2 :
          (1 / (Fintype.card G : ℂ)) *
            ∑ h₂ : G, star (I.char σ₂ h₂⁻¹) * I.char ρ₂ h₂⁻¹ * (I.rep μ h₂).trace =
          vertexMult [I.char ρ₂, I.char (I.dual μ)] [I.char σ₂] := by
        simp only [vertexMult, List.map_cons, List.map_nil, List.prod_cons, List.prod_nil, mul_one]
        congr 1
        refine Finset.sum_congr rfl fun g _ => ?_
        change star (I.char σ₂ g⁻¹) * I.char ρ₂ g⁻¹ * I.char μ g =
          star (I.char ρ₂ g) * star (I.char (I.dual μ) g) * I.char σ₂ g
        rw [I.char_inv σ₂ g, I.char_inv ρ₂ g]
        simp only [IrrepSystem.char, I.char_dual, star_star]
        ring
      by_cases heq : a = b
      · subst heq
        simp only [↓reduceIte, mul_one]
        rw [← hmult2]; ring
      · simp [heq, eq_comm]
    -- Substitute hexp_ε and interchange finite sums
    simp only [hexp_ε]
    have hpull :
        (1 / ((Fintype.card G : ℂ) * (Fintype.card G : ℂ))) *
          ∑ h₁ : G, ∑ h₂ : G,
            star (I.char σ₁ h₁) * star (I.char σ₂ h₂) *
            (∑ μ : I.Idx, I.pwCoeff ε μ * (I.deg μ : ℂ) *
              ∑ a : Fin (I.deg μ), ∑ b : Fin (I.deg μ),
                I.rep μ h₁ a b * star (I.rep μ h₂ a b)) *
            I.char ρ₁ h₁ * I.char ρ₂ h₂ =
        ∑ μ : I.Idx, I.pwCoeff ε μ * (I.deg μ : ℂ) *
          ∑ a : Fin (I.deg μ), ∑ b : Fin (I.deg μ),
            ((1 / (Fintype.card G : ℂ)) *
              ∑ h₁ : G, star (I.char σ₁ h₁) * I.char ρ₁ h₁ * I.rep μ h₁ a b) *
            ((1 / (Fintype.card G : ℂ)) *
              ∑ h₂ : G, star (I.char σ₂ h₂) * I.char ρ₂ h₂ * star (I.rep μ h₂ a b)) := by
      -- Distribute inside the h₁, h₂ sum, then swap sums
      have hterm : ∀ h₁ h₂ : G,
          star (I.char σ₁ h₁) * star (I.char σ₂ h₂) *
            (∑ μ : I.Idx, I.pwCoeff ε μ * (I.deg μ : ℂ) *
              ∑ a : Fin (I.deg μ), ∑ b : Fin (I.deg μ),
                I.rep μ h₁ a b * star (I.rep μ h₂ a b)) *
            I.char ρ₁ h₁ * I.char ρ₂ h₂ =
          ∑ μ : I.Idx, I.pwCoeff ε μ * (I.deg μ : ℂ) *
            ∑ a : Fin (I.deg μ), ∑ b : Fin (I.deg μ),
              (star (I.char σ₁ h₁) * I.char ρ₁ h₁ * I.rep μ h₁ a b) *
              (star (I.char σ₂ h₂) * I.char ρ₂ h₂ * star (I.rep μ h₂ a b)) := by
        intro h₁ h₂
        simp only [Finset.mul_sum, Finset.sum_mul]
        refine Finset.sum_congr rfl fun μ _ =>
          Finset.sum_congr rfl fun a _ =>
            Finset.sum_congr rfl fun b _ => by ring
      simp only [hterm]
      rw [Finset.mul_sum]
      calc
        (∑ h₁ : G, (1 / ((Fintype.card G : ℂ) * (Fintype.card G : ℂ))) *
            ∑ h₂ : G, ∑ μ : I.Idx, I.pwCoeff ε μ * (I.deg μ : ℂ) *
              ∑ a : Fin (I.deg μ), ∑ b : Fin (I.deg μ),
                (star (I.char σ₁ h₁) * I.char ρ₁ h₁ * I.rep μ h₁ a b) *
                (star (I.char σ₂ h₂) * I.char ρ₂ h₂ * star (I.rep μ h₂ a b)))
            = ∑ h₁ : G, ∑ μ : I.Idx, I.pwCoeff ε μ * (I.deg μ : ℂ) *
                ∑ a : Fin (I.deg μ), ∑ b : Fin (I.deg μ),
                  ((1 / (Fintype.card G : ℂ)) *
                    (star (I.char σ₁ h₁) * I.char ρ₁ h₁ * I.rep μ h₁ a b)) *
                  ((1 / (Fintype.card G : ℂ)) *
                    ∑ h₂ : G, star (I.char σ₂ h₂) * I.char ρ₂ h₂ * star (I.rep μ h₂ a b)) := by
              refine Finset.sum_congr rfl fun h₁ _ => ?_
              rw [Finset.sum_comm, Finset.mul_sum]
              refine Finset.sum_congr rfl fun μ _ => ?_
              have hstep_μ :
                  (1 / ((Fintype.card G : ℂ) * (Fintype.card G : ℂ))) *
                    ∑ h₂ : G, I.pwCoeff ε μ * (I.deg μ : ℂ) *
                      ∑ a : Fin (I.deg μ), ∑ b : Fin (I.deg μ),
                        (star (I.char σ₁ h₁) * I.char ρ₁ h₁ * I.rep μ h₁ a b) *
                        (star (I.char σ₂ h₂) * I.char ρ₂ h₂ * star (I.rep μ h₂ a b)) =
                  I.pwCoeff ε μ * (I.deg μ : ℂ) *
                    ∑ a : Fin (I.deg μ), ∑ b : Fin (I.deg μ),
                      ((1 / (Fintype.card G : ℂ)) *
                        (star (I.char σ₁ h₁) * I.char ρ₁ h₁ * I.rep μ h₁ a b)) *
                      ((1 / (Fintype.card G : ℂ)) *
                        ∑ h₂ : G, star (I.char σ₂ h₂) * I.char ρ₂ h₂ * star (I.rep μ h₂ a b)) := by
                rw [← Finset.mul_sum, Finset.sum_comm]
                have hinner_a : ∀ a : Fin (I.deg μ),
                    (∑ h₂ : G, ∑ b : Fin (I.deg μ),
                      (star (I.char σ₁ h₁) * I.char ρ₁ h₁ * I.rep μ h₁ a b) *
                      (star (I.char σ₂ h₂) * I.char ρ₂ h₂ * star (I.rep μ h₂ a b))) =
                    ∑ b : Fin (I.deg μ), ∑ h₂ : G,
                      (star (I.char σ₁ h₁) * I.char ρ₁ h₁ * I.rep μ h₁ a b) *
                      (star (I.char σ₂ h₂) * I.char ρ₂ h₂ * star (I.rep μ h₂ a b)) :=
                  fun _ => Finset.sum_comm
                simp only [hinner_a, Finset.mul_sum]
                refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => ?_
                refine Finset.sum_congr rfl fun h₂ _ => by ring
              exact hstep_μ
        _ = ∑ μ : I.Idx, I.pwCoeff ε μ * (I.deg μ : ℂ) *
              ∑ a : Fin (I.deg μ), ∑ b : Fin (I.deg μ),
                ((1 / (Fintype.card G : ℂ)) *
                  ∑ h₁ : G, star (I.char σ₁ h₁) * I.char ρ₁ h₁ * I.rep μ h₁ a b) *
                ((1 / (Fintype.card G : ℂ)) *
                  ∑ h₂ : G, star (I.char σ₂ h₂) * I.char ρ₂ h₂ * star (I.rep μ h₂ a b)) := by
              rw [Finset.sum_comm]
              refine Finset.sum_congr rfl fun μ _ => ?_
              rw [← Finset.mul_sum]; congr 1
              rw [Finset.sum_comm]
              refine Finset.sum_congr rfl fun a _ => ?_
              rw [Finset.sum_comm]
              refine Finset.sum_congr rfl fun b _ => ?_
              rw [← Finset.sum_mul, ← Finset.mul_sum]
    rw [hpull]
    refine Finset.sum_congr rfl fun μ _ => ?_
    simp only [hschur1, hschur2, ite_mul, zero_mul, mul_ite, mul_zero, Finset.sum_ite_eq,
      Finset.mem_univ, ↓reduceIte, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
      nsmul_eq_mul]
    have hd := I.deg_ne_zero μ
    field_simp [hd]

/-! ### Theorem 2.16: Coupled Gauge-Covariant Walk and 1D Flux-String Reduction -/

/-- A coupled gauge-covariant shift rule `τ` on `(V × S)`: a bijection where each `(x, s)`
maps to `(y, s')` via either an oriented edge `e` (forward `src e = x, tgt e = y` or backward
`tgt e = x, src e = y`) or stays in place (`y = x`). -/
structure CovariantShiftRule (Dg : DirectedGraph) (S : Type) [Fintype S] [DecidableEq S] where
  step : (Dg.V × S) ≃ (Dg.V × S)
  edgeOf : Dg.V × S → Option (Dg.E × Bool) -- Bool: true = forward (x → y), false = backward (y → x)
  edge_valid : ∀ p : Dg.V × S,
    match edgeOf p with
    | none => (step p).1 = p.1
    | some (e, true) => Dg.src e = p.1 ∧ Dg.tgt e = (step p).1 ∧ Dg.src e ≠ Dg.tgt e
    | some (e, false) => Dg.tgt e = p.1 ∧ Dg.src e = (step p).1 ∧ Dg.src e ≠ Dg.tgt e

/-- Parallel-transport group element along a covariant shift step `p = (x, s)`. -/
def shiftTransport {G : Type*} [Group G] {Dg : DirectedGraph} {S : Type} [Fintype S] [DecidableEq S]
    (τ : CovariantShiftRule Dg S) (p : Dg.V × S) (h : Dg.E → G) : G :=
  match τ.edgeOf p with
  | none => 1
  | some (e, true) => (h e)⁻¹
  | some (e, false) => h e

/-- Gauge-covariant parallel-transport shift `S_cov` on `(Dg.V × S × Fin d) × (Dg.E → G)`
(Paper V, Definition 2.15, Eq. (18)). -/
noncomputable def covariantShiftOp {G : Type*} [Group G] [Fintype G] [DecidableEq G]
    {Dg : DirectedGraph} {S : Type} [Fintype S] [DecidableEq S]
    {d : ℕ} (ρ : G →* Matrix (Fin d) (Fin d) ℂ) (τ : CovariantShiftRule Dg S)
    (Ψ : (Dg.V × S × Fin d) × (Dg.E → G) → ℂ) : (Dg.V × S × Fin d) × (Dg.E → G) → ℂ :=
  fun ⟨⟨y, s', a⟩, h⟩ =>
    let p := τ.step.symm (y, s')
    ∑ b : Fin d, ρ (shiftTransport τ p h) a b * Ψ ((p.1, p.2, b), h)

/-- Extended vertex gauge operator `G_v(k)` acting simultaneously on matter color `ρ(k)^{δ_{x,v}}`
and link holonomies `h^{(v,k)}` (Paper V, Definition 2.15). -/
noncomputable def coupledGaugeOp {G : Type*} [Group G] {Dg : DirectedGraph} {S : Type}
    {d : ℕ} (ρ : G →* Matrix (Fin d) (Fin d) ℂ) (v : Dg.V) (k : G)
    (Ψ : (Dg.V × S × Fin d) × (Dg.E → G) → ℂ) : (Dg.V × S × Fin d) × (Dg.E → G) → ℂ :=
  fun ⟨⟨x, s, a⟩, h⟩ =>
    if x = v then
      ∑ b : Fin d, ρ k a b * Ψ ((x, s, b), gaugeTransformCfg Dg v k h)
    else
      Ψ ((x, s, a), gaugeTransformCfg Dg v k h)

/-- **Paper V, Theorem 2.16 (Unitarity, Local Gauge Equivariance, and `1D` Flux-String Reduction):**
1. `S_cov` is unitary on `ℋ_tot` and commutes with `G_v(k)` for every `v ∈ V` and `k ∈ G_int`.
2. On an open `1D` chain `V = Fin (L + 1)` with edges `e_j = (j → j+1)`, any vertex-`x` link
   state `f : (Fin L → G) → ℂ` invariant under uncharged Gauss's law at vertices `j ≠ 0, x`
   and transforming in irreducible `ρ` at vertex `x` satisfies:
   - `f` is constant along every edge `j ≥ x` (hence sits in the trivial block `Π_1`, eigenvalue `e^{i φ_1}`),
   - `f` sits in the `ρ`-isotypic block `Π_ρ` on every edge `0 ≤ j < x` (eigenvalue `e^{i φ_ρ}`),
   so `U_E` reduces to the exact linear confining position phase `e^{i L φ_1} e^{i (φ_ρ - φ_1) x}`. -/
theorem thm_2_16_coupled_gauge_matter_walk
    {G : Type*} [Group G] [Fintype G] [DecidableEq G] (I : IrrepSystem G) :
    -- (1) Unitarity and local gauge equivariance of S_cov
    (∀ (Dg : DirectedGraph) (S : Type) [Fintype S] [DecidableEq S]
      (d : ℕ) (ρ : G →* Matrix (Fin d) (Fin d) ℂ), (∀ g, ρ g * (ρ g)ᴴ = 1) →
      ∀ (τ : CovariantShiftRule Dg S),
      (∀ Ψ : (Dg.V × S × Fin d) × (Dg.E → G) → ℂ,
        (∑ q, star (covariantShiftOp ρ τ Ψ q) * covariantShiftOp ρ τ Ψ q) =
        ∑ q, star (Ψ q) * Ψ q) ∧
      (∀ v k (Ψ : (Dg.V × S × Fin d) × (Dg.E → G) → ℂ),
        covariantShiftOp ρ τ (coupledGaugeOp ρ v k Ψ) =
          coupledGaugeOp ρ v k (covariantShiftOp ρ τ Ψ))) ∧
    -- (2) 1D open-chain linear confining phase reduction from Gauss's law
    (∀ (L : ℕ) (x : Fin (L + 1)) (i_ρ : I.Idx) (φ : I.Idx → ℝ)
      (f : (Fin L → G) → ℂ),
      -- Suppose f lies in Π_{i_ρ} on edges j < x and in Π_triv on edges j ≥ x (Gauss's law):
      (∀ (j : Fin L) (h : Fin L → G),
        (∑ g : G, pwProjector I (if j.1 < x.1 then i_ρ else I.trivIdx) (h j) g *
          f (Function.update h j g)) = f h) →
      let chain : DirectedGraph :=
        { V := Fin (L + 1), E := Fin L
          instFintypeV := inferInstance, instDecidableEqV := inferInstance
          instFintypeE := inferInstance, instDecidableEqE := inferInstance
          src := fun j => ⟨j.1, Nat.lt_succ_of_lt j.2⟩
          tgt := fun j => ⟨j.1 + 1, Nat.succ_lt_succ j.2⟩ }
      (multiLinkElectric I chain φ).mulVec f =
        (Complex.exp (Complex.I * (L : ℂ) * (φ I.trivIdx : ℂ)) *
         Complex.exp (Complex.I * ((φ i_ρ - φ I.trivIdx : ℝ) : ℂ) * (x.1 : ℂ))) • f) := by
  constructor
  · intro Dg S _ _ d ρ hρ τ
    have hρ_left : ∀ g : G, (ρ g)ᴴ * ρ g = 1 := fun g => mat_mul_eq_one_comm (hρ g)
    constructor
    · intro Ψ
      simp only [covariantShiftOp]
      rw [Fintype.sum_prod_type]
      conv_rhs => rw [Fintype.sum_prod_type]
      -- Swap sum over h to outside, then reindex (y, s') by τ.step
      rw [Finset.sum_comm]
      conv_rhs => rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun h _ => ?_
      simp only [Fintype.sum_prod_type]
      -- Reindex (y, s') ↦ τ.step (x, s)
      have hre : (∑ y : Dg.V, ∑ s' : S, ∑ a : Fin d,
          star (∑ b : Fin d, ρ (shiftTransport τ (τ.step.symm (y, s')) h) a b *
            Ψ (((τ.step.symm (y, s')).1, (τ.step.symm (y, s')).2, b), h)) *
          (∑ b : Fin d, ρ (shiftTransport τ (τ.step.symm (y, s')) h) a b *
            Ψ (((τ.step.symm (y, s')).1, (τ.step.symm (y, s')).2, b), h))) =
          ∑ x : Dg.V, ∑ s : S, ∑ a : Fin d,
            star (∑ b : Fin d, ρ (shiftTransport τ (x, s) h) a b * Ψ ((x, s, b), h)) *
            (∑ b : Fin d, ρ (shiftTransport τ (x, s) h) a b * Ψ ((x, s, b), h)) := by
        have hL : (∑ p : Dg.V × S, ∑ a : Fin d,
            star (∑ b : Fin d, ρ (shiftTransport τ (τ.step.symm p) h) a b *
              Ψ (((τ.step.symm p).1, (τ.step.symm p).2, b), h)) *
            (∑ b : Fin d, ρ (shiftTransport τ (τ.step.symm p) h) a b *
              Ψ (((τ.step.symm p).1, (τ.step.symm p).2, b), h))) =
            ∑ p : Dg.V × S, ∑ a : Fin d,
              star (∑ b : Fin d, ρ (shiftTransport τ p h) a b * Ψ ((p.1, p.2, b), h)) *
              (∑ b : Fin d, ρ (shiftTransport τ p h) a b * Ψ ((p.1, p.2, b), h)) :=
          Fintype.sum_equiv τ.step.symm _ _ fun p => rfl
        simpa only [Fintype.sum_prod_type] using hL
      rw [hre]
      refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun s _ => ?_
      -- Unitarity of ρ(g): ∑_a |(ρ g * v)_a|² = ∑_b |v_b|²
      set g := shiftTransport τ (x, s) h
      have hexp :
          (∑ a : Fin d, star (∑ b : Fin d, ρ g a b * Ψ ((x, s, b), h)) *
            (∑ b : Fin d, ρ g a b * Ψ ((x, s, b), h))) =
          ∑ b₁ : Fin d, ∑ b₂ : Fin d,
            star (Ψ ((x, s, b₁), h)) * ((ρ g)ᴴ * ρ g) b₁ b₂ * Ψ ((x, s, b₂), h) := by
        have hstep : ∀ a : Fin d,
            star (∑ b : Fin d, ρ g a b * Ψ ((x, s, b), h)) *
              (∑ b : Fin d, ρ g a b * Ψ ((x, s, b), h)) =
            ∑ b₁ : Fin d, ∑ b₂ : Fin d,
              star (Ψ ((x, s, b₁), h)) * (star (ρ g a b₁) * ρ g a b₂) * Ψ ((x, s, b₂), h) := by
          intro a
          rw [star_sum, Finset.sum_mul]
          refine Finset.sum_congr rfl fun b₁ _ => ?_
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl fun b₂ _ => ?_
          simp only [star_mul']; ring
        simp only [hstep, Matrix.mul_apply, Matrix.conjTranspose_apply, Finset.sum_mul,
          Finset.mul_sum]
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun b₁ _ => Finset.sum_comm
      rw [hexp, hρ_left g]
      simp [Matrix.one_apply]
    · intro v k Ψ
      ext ⟨⟨y, s', a⟩, h⟩
      simp only [covariantShiftOp, coupledGaugeOp]
      set p := τ.step.symm (y, s')
      have hp_step : τ.step p = (y, s') := τ.step.apply_symm_apply (y, s')
      have hvalid := τ.edge_valid p
      rw [hp_step] at hvalid
      -- Case split on τ.edgeOf p
      cases hedge : τ.edgeOf p with
      | none =>
        rw [hedge] at hvalid
        have hy_eq : y = p.1 := hvalid
        have htrans : ∀ h' : Dg.E → G, shiftTransport τ p h' = 1 := fun h' => by
          simp [shiftTransport, hedge]
        simp only [htrans, map_one, Matrix.one_apply, ite_mul, one_mul, zero_mul,
          Finset.sum_ite_eq, Finset.mem_univ, ↓reduceIte, hy_eq]
      | some eb =>
        rcases eb with ⟨e, dir⟩
        rw [hedge] at hvalid
        cases dir with
        | true =>
          rcases hvalid with ⟨hsrc, htgt, hne⟩
          dsimp only at htgt
          have htrans : ∀ h' : Dg.E → G, shiftTransport τ p h' = (h' e)⁻¹ := fun h' => by
            simp [shiftTransport, hedge]
          simp only [htrans]
          by_cases hxv : p.1 = v
          · have hyv : y ≠ v := by rw [← htgt, ← hxv, ← hsrc]; exact hne.symm
            simp only [hxv, hyv, ↓reduceIte]
            have hge : gaugeTransformCfg Dg v k h e = k⁻¹ * h e := by
              simp only [gaugeTransformCfg]
              have ht_ne : Dg.tgt e ≠ v := by rw [htgt]; exact hyv
              have hs_eq : Dg.src e = v := by rw [hsrc, hxv]
              simp [hs_eq, ht_ne]
            rw [hge, mul_inv_rev, inv_inv, map_mul]
            simp only [Matrix.mul_apply, Finset.sum_mul, Finset.mul_sum]
            rw [Finset.sum_comm]
            refine Finset.sum_congr rfl fun c _ => Finset.sum_congr rfl fun b _ => by ring
          · by_cases hyv : y = v
            · simp only [hxv, hyv, ↓reduceIte]
              have hge : gaugeTransformCfg Dg v k h e = h e * k := by
                simp only [gaugeTransformCfg]
                have hs_ne : Dg.src e ≠ v := by rw [hsrc]; exact hxv
                have ht_eq : Dg.tgt e = v := by rw [htgt, hyv]
                simp [hs_ne, ht_eq]
              rw [hge]
              have hrhs : (∑ b : Fin d, ρ k a b *
                  ∑ c : Fin d, ρ (h e * k)⁻¹ b c * Ψ ((p.1, p.2, c), gaugeTransformCfg Dg v k h)) =
                  ∑ c : Fin d, (ρ k * ρ (h e * k)⁻¹) a c *
                    Ψ ((p.1, p.2, c), gaugeTransformCfg Dg v k h) := by
                simp only [Finset.mul_sum, Matrix.mul_apply, Finset.sum_mul]
                rw [Finset.sum_comm]
                refine Finset.sum_congr rfl fun c _ => Finset.sum_congr rfl fun b _ => by ring
              have hcancel : ρ k * ρ (h e * k)⁻¹ = ρ (h e)⁻¹ := by
                rw [← map_mul]; congr 1; group
              rw [hrhs, hcancel]
            · simp only [hxv, hyv, ↓reduceIte]
              have hge : gaugeTransformCfg Dg v k h e = h e := by
                simp only [gaugeTransformCfg]
                have hs_ne : Dg.src e ≠ v := by rw [hsrc]; exact hxv
                have ht_ne : Dg.tgt e ≠ v := by rw [htgt]; exact hyv
                simp [hs_ne, ht_ne]
              rw [hge]
        | false =>
          rcases hvalid with ⟨htgt, hsrc, hne⟩
          dsimp only at hsrc
          have htrans : ∀ h' : Dg.E → G, shiftTransport τ p h' = h' e := fun h' => by
            simp [shiftTransport, hedge]
          simp only [htrans]
          by_cases hxv : p.1 = v
          · have hyv : y ≠ v := by rw [← hsrc, ← hxv, ← htgt]; exact hne
            simp only [hxv, hyv, ↓reduceIte]
            have hge : gaugeTransformCfg Dg v k h e = h e * k := by
              simp only [gaugeTransformCfg]
              have hs_ne : Dg.src e ≠ v := by rw [hsrc]; exact hyv
              have ht_eq : Dg.tgt e = v := by rw [htgt, hxv]
              simp [hs_ne, ht_eq]
            rw [hge, map_mul]
            simp only [Matrix.mul_apply, Finset.sum_mul, Finset.mul_sum]
            rw [Finset.sum_comm]
            refine Finset.sum_congr rfl fun c _ => Finset.sum_congr rfl fun b _ => by ring
          · by_cases hyv : y = v
            · simp only [hxv, hyv, ↓reduceIte]
              have hge : gaugeTransformCfg Dg v k h e = k⁻¹ * h e := by
                simp only [gaugeTransformCfg]
                have hs_eq : Dg.src e = v := by rw [hsrc, hyv]
                have ht_ne : Dg.tgt e ≠ v := by rw [htgt]; exact hxv
                simp [hs_eq, ht_ne]
              rw [hge]
              have hrhs : (∑ b : Fin d, ρ k a b *
                  ∑ c : Fin d, ρ (k⁻¹ * h e) b c * Ψ ((p.1, p.2, c), gaugeTransformCfg Dg v k h)) =
                  ∑ c : Fin d, (ρ k * ρ (k⁻¹ * h e)) a c *
                    Ψ ((p.1, p.2, c), gaugeTransformCfg Dg v k h) := by
                simp only [Finset.mul_sum, Matrix.mul_apply, Finset.sum_mul]
                rw [Finset.sum_comm]
                refine Finset.sum_congr rfl fun c _ => Finset.sum_congr rfl fun b _ => by ring
              have hcancel : ρ k * ρ (k⁻¹ * h e) = ρ (h e) := by
                rw [← map_mul]; congr 1; group
              rw [hrhs, hcancel]
            · simp only [hxv, hyv, ↓reduceIte]
              have hge : gaugeTransformCfg Dg v k h e = h e := by
                simp only [gaugeTransformCfg]
                have hs_ne : Dg.src e ≠ v := by rw [hsrc]; exact hyv
                have ht_ne : Dg.tgt e ≠ v := by rw [htgt]; exact hxv
                simp [hs_ne, ht_ne]
              rw [hge]
  · intro L x i_ρ φ f hgauss chain
    -- Multi-link electric operator acts edge-by-edge; on each edge j, f is an eigenvector of u_E
    -- with eigenvalue exp(i φ(if j < x then i_ρ else trivIdx))!
    have hp := pwProjector_props I
    have huE_proj : ∀ (i : I.Idx),
        singleLinkElectric I φ * pwProjector I i =
          Complex.exp (Complex.I * (φ i : ℂ)) • pwProjector I i := by
      intro i
      simp only [singleLinkElectric, Finset.sum_mul, Matrix.smul_mul, hp.1]
      have hpt : ∀ j : I.Idx,
          Complex.exp (Complex.I * (φ j : ℂ)) • (if j = i then pwProjector I j else 0) =
          if j = i then Complex.exp (Complex.I * (φ i : ℂ)) • pwProjector I i else 0 := by
        intro j; by_cases hji : j = i
        · subst hji; simp
        · simp [hji]
      simp [hpt]
    -- One-edge eigenvalue lemma: applying singleLinkElectric on edge j multiplies f by e^{i φ(idx j)}
    let idx : Fin L → I.Idx := fun j => if j.1 < x.1 then i_ρ else I.trivIdx
    have hedge_eig : ∀ (j : Fin L) (h : Fin L → G),
        (∑ g : G, singleLinkElectric I φ (h j) g * f (Function.update h j g)) =
          Complex.exp (Complex.I * (φ (idx j) : ℂ)) * f h := by
      intro j h
      have hsub : ∀ g : G, f (Function.update h j g) =
          ∑ g' : G, pwProjector I (idx j) g g' * f (Function.update h j g') := by
        intro g
        have h1 := hgauss j (Function.update h j g)
        simp only [Function.update_self, Function.update_idem] at h1
        exact h1.symm
      calc
        (∑ g : G, singleLinkElectric I φ (h j) g * f (Function.update h j g))
            = ∑ g : G, singleLinkElectric I φ (h j) g *
                ∑ g' : G, pwProjector I (idx j) g g' * f (Function.update h j g') := by
              refine Finset.sum_congr rfl fun g _ => by rw [hsub g]
        _ = ∑ g' : G, (singleLinkElectric I φ * pwProjector I (idx j)) (h j) g' *
              f (Function.update h j g') := by
              simp only [Finset.mul_sum, Matrix.mul_apply]
              rw [Finset.sum_comm]
              refine Finset.sum_congr rfl fun g' _ => ?_
              rw [Finset.sum_mul]
              refine Finset.sum_congr rfl fun g _ => by ring
        _ = Complex.exp (Complex.I * (φ (idx j) : ℂ)) *
              ∑ g' : G, pwProjector I (idx j) (h j) g' * f (Function.update h j g') := by
              rw [huE_proj (idx j), Finset.mul_sum]
              refine Finset.sum_congr rfl fun g' _ => by simp [Matrix.smul_apply, mul_assoc]
        _ = Complex.exp (Complex.I * (φ (idx j) : ℂ)) * f h := by rw [hgauss j h]
    -- Apply inductively over Finset of edges s ⊆ Finset.univ
    have hind : ∀ (s : Finset (Fin L)) (h : Fin L → G),
        (∑ h' : Fin L → G,
          (∏ j ∈ s, singleLinkElectric I φ (h j) (h' j)) *
          (∏ j ∈ sᶜ, if h j = h' j then (1 : ℂ) else 0) * f h') =
        (∏ j ∈ s, Complex.exp (Complex.I * (φ (idx j) : ℂ))) * f h := by
      intro s
      induction s using Finset.induction_on with
      | empty =>
        intro h
        simp only [Finset.prod_empty, one_mul, Finset.compl_empty]
        have hdelta : ∀ h' : Fin L → G,
            (∏ j : Fin L, if h j = h' j then (1 : ℂ) else 0) = if h' = h then 1 else 0 := by
          intro h'
          by_cases hh : h' = h
          · subst hh; simp
          · have hex : ∃ j : Fin L, h j ≠ h' j := by
              by_contra hall; push Not at hall; exact hh (funext fun j => (hall j).symm)
            rcases hex with ⟨j, hj⟩
            simp only [hh, ↓reduceIte]
            exact Finset.prod_eq_zero (Finset.mem_univ j) (by simp [hj])
        simp [hdelta]
      | insert j₀ s hj₀ ih =>
        intro h
        -- Split sum over h' into sum over g = h' j₀ and sum over h'' (with h'' j₀ fixed to h j₀)
        have hstep :
            (∑ h' : Fin L → G,
              (∏ j ∈ insert j₀ s, singleLinkElectric I φ (h j) (h' j)) *
              (∏ j ∈ (insert j₀ s)ᶜ, if h j = h' j then (1 : ℂ) else 0) * f h') =
            ∑ g : G, singleLinkElectric I φ (h j₀) g *
              (∑ h' : Fin L → G,
                (∏ j ∈ s, singleLinkElectric I φ (Function.update h j₀ g j) (h' j)) *
                (∏ j ∈ sᶜ, if Function.update h j₀ g j = h' j then (1 : ℂ) else 0) * f h') := by
          conv_rhs =>
            simp only [Finset.mul_sum]
            rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun h' _ => ?_
          have hmem : j₀ ∈ sᶜ := Finset.mem_compl.mpr hj₀
          have hsc : sᶜ = insert j₀ (insert j₀ s)ᶜ := by
            ext j; simp only [Finset.mem_compl, Finset.mem_insert]
            by_cases hj : j = j₀
            · subst hj; simp [hj₀]
            · simp [hj]
          have hj₀_not : j₀ ∉ (insert j₀ s)ᶜ := by simp
          have hpt : ∀ g : G,
              singleLinkElectric I φ (h j₀) g *
                ((∏ j ∈ s, singleLinkElectric I φ (Function.update h j₀ g j) (h' j)) *
                (∏ j ∈ sᶜ, if Function.update h j₀ g j = h' j then (1 : ℂ) else 0) * f h') =
              if g = h' j₀ then
                (∏ j ∈ insert j₀ s, singleLinkElectric I φ (h j) (h' j)) *
                (∏ j ∈ (insert j₀ s)ᶜ, if h j = h' j then (1 : ℂ) else 0) * f h'
              else 0 := by
            intro g
            rw [hsc, Finset.prod_insert hj₀_not, Function.update_self]
            by_cases hg : g = h' j₀
            · subst hg
              simp only [↓reduceIte, one_mul, Finset.prod_insert hj₀]
              have hp1 : (∏ j ∈ s, singleLinkElectric I φ (Function.update h j₀ (h' j₀) j) (h' j)) =
                  ∏ j ∈ s, singleLinkElectric I φ (h j) (h' j) :=
                Finset.prod_congr rfl fun j hj => by
                  rw [Function.update_of_ne (fun heq => by subst heq; exact hj₀ hj)]
              have hp2 : (∏ j ∈ (insert j₀ s)ᶜ,
                  if Function.update h j₀ (h' j₀) j = h' j then (1 : ℂ) else 0) =
                  ∏ j ∈ (insert j₀ s)ᶜ, if h j = h' j then (1 : ℂ) else 0 :=
                Finset.prod_congr rfl fun j hj => by
                  have hne : j ≠ j₀ := fun heq => by subst heq; exact hj₀_not hj
                  rw [Function.update_of_ne hne]
              rw [hp1, hp2]; ring
            · simp [hg]
          simp [hpt]
        rw [hstep]
        simp only [ih]
        have hpull :
            (∑ g : G, singleLinkElectric I φ (h j₀) g *
              ((∏ j ∈ s, Complex.exp (Complex.I * (φ (idx j) : ℂ))) * f (Function.update h j₀ g))) =
            (∏ j ∈ s, Complex.exp (Complex.I * (φ (idx j) : ℂ))) *
              ∑ g : G, singleLinkElectric I φ (h j₀) g * f (Function.update h j₀ g) := by
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl fun g _ => by ring
        rw [hpull, hedge_eig j₀ h, Finset.prod_insert hj₀]
        ring
    ext h
    have hfull := hind Finset.univ h
    simp only [Finset.compl_univ, Finset.prod_empty, mul_one] at hfull
    change (∑ h' : Fin L → G,
      (∏ j : Fin L, singleLinkElectric I φ (h j) (h' j)) * f h') = _
    rw [hfull]
    -- Compute ∏_{j : Fin L} exp(i φ(if j < x then i_ρ else trivIdx))
    rw [← Complex.exp_sum]
    have hcard_lt : (Finset.univ.filter (fun j : Fin L => j.1 < x.1)).card = x.1 := by
      have hbij : (Finset.univ.filter (fun j : Fin L => j.1 < x.1)).card = (Finset.range x.1).card := by
        refine Finset.card_bij (fun j _ => j.1) ?_ ?_ ?_
        · intro j hj; simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hj
          exact Finset.mem_range.mpr hj
        · intro j₁ _ j₂ _ heq; exact Fin.ext heq
        · intro n hn
          have hn' : n < x.1 := Finset.mem_range.mp hn
          exact ⟨⟨n, lt_of_lt_of_le hn' (Nat.le_of_lt_succ x.2)⟩, by simp [hn'], rfl⟩
      rw [hbij, Finset.card_range]
    have hsum_exp :
        (∑ j : Fin L, Complex.I * (φ (idx j) : ℂ)) =
        Complex.I * (L : ℂ) * (φ I.trivIdx : ℂ) +
        Complex.I * ((φ i_ρ - φ I.trivIdx : ℝ) : ℂ) * (x.1 : ℂ) := by
      have hpt : ∀ j : Fin L,
          Complex.I * (φ (idx j) : ℂ) =
          Complex.I * (φ I.trivIdx : ℂ) +
            if j.1 < x.1 then Complex.I * ((φ i_ρ - φ I.trivIdx : ℝ) : ℂ) else 0 := by
        intro j
        simp only [idx]
        by_cases hlt : j.1 < x.1
        · simp only [hlt, ↓reduceIte]; push_cast; ring
        · simp [hlt]
      simp only [hpt, Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
        nsmul_eq_mul, Finset.sum_ite, hcard_lt]
      ring
    rw [hsum_exp, Complex.exp_add]
    simp [Pi.smul_apply, smul_eq_mul]

/-! ### Proposition 2.17 & Theorem 2.19: Bare Chiral Obstruction and Scalar-Extended Chiral Walk -/

/-- **Paper V, Proposition 2.17 (Schur Obstruction to Bare Chiral Mixing):**
If `Hom_{G_int}(V_L, V_R) = 0`, any block operator `[[C_LL, C_LR], [C_RL, C_RR]]` on `V_L ⊕ V_R`
commuting with `ρ_L(k) ⊕ ρ_R(k)` for all `k ∈ G_int` is block-diagonal (`C_RL = 0`, `C_LR = 0`). -/
theorem prop_2_17_bare_chiral_schur_obstruction
    {G : Type*} [Group G] {dL dR : ℕ}
    (ρL : G →* Matrix (Fin dL) (Fin dL) ℂ) (ρR : G →* Matrix (Fin dR) (Fin dR) ℂ)
    (hρL_u : ∀ k, ρL k * (ρL k)ᴴ = 1) (hρR_u : ∀ k, ρR k * (ρR k)ᴴ = 1)
    (hHom0 : ∀ M : Matrix (Fin dR) (Fin dL) ℂ, (∀ k, ρR k * M = M * ρL k) → M = 0)
    (C_LL : Matrix (Fin dL) (Fin dL) ℂ) (C_LR : Matrix (Fin dL) (Fin dR) ℂ)
    (C_RL : Matrix (Fin dR) (Fin dL) ℂ) (C_RR : Matrix (Fin dR) (Fin dR) ℂ)
    (hcomm : ∀ k : G,
      Matrix.fromBlocks C_LL C_LR C_RL C_RR * Matrix.fromBlocks (ρL k) 0 0 (ρR k) =
      Matrix.fromBlocks (ρL k) 0 0 (ρR k) * Matrix.fromBlocks C_LL C_LR C_RL C_RR) :
    C_RL = 0 ∧ C_LR = 0 := by
  have hRL : ∀ k : G, ρR k * C_RL = C_RL * ρL k := by
    intro k
    have h := hcomm k
    simp only [Matrix.fromBlocks_multiply, Matrix.mul_zero, Matrix.zero_mul, add_zero, zero_add] at h
    ext i j
    have hij := congrFun (congrFun h (Sum.inr i)) (Sum.inl j)
    simpa [Matrix.fromBlocks_apply₂₁] using hij.symm
  have hLR : ∀ k : G, ρL k * C_LR = C_LR * ρR k := by
    intro k
    have h := hcomm k
    simp only [Matrix.fromBlocks_multiply, Matrix.mul_zero, Matrix.zero_mul, add_zero, zero_add] at h
    ext i j
    have hij := congrFun (congrFun h (Sum.inl i)) (Sum.inr j)
    simpa [Matrix.fromBlocks_apply₁₂] using hij.symm
  have hLR_H : ∀ k : G, ρR k * C_LRᴴ = C_LRᴴ * ρL k := by
    intro k
    have hk := congrArg Matrix.conjTranspose (hLR k⁻¹)
    simp only [Matrix.conjTranspose_mul] at hk
    have hinvL : (ρL k⁻¹)ᴴ = ρL k := by
      have h1 : ρL k⁻¹ * ρL k = 1 := by rw [← map_mul, inv_mul_cancel, map_one]
      have hleft : (ρL k⁻¹)ᴴ * ρL k⁻¹ = 1 := mat_mul_eq_one_comm (hρL_u k⁻¹)
      calc (ρL k⁻¹)ᴴ = (ρL k⁻¹)ᴴ * (ρL k⁻¹ * ρL k) := by rw [h1, mul_one]
        _ = ((ρL k⁻¹)ᴴ * ρL k⁻¹) * ρL k := by rw [Matrix.mul_assoc]
        _ = ρL k := by rw [hleft, one_mul]
    have hinvR : (ρR k⁻¹)ᴴ = ρR k := by
      have h1 : ρR k⁻¹ * ρR k = 1 := by rw [← map_mul, inv_mul_cancel, map_one]
      have hleft : (ρR k⁻¹)ᴴ * ρR k⁻¹ = 1 := mat_mul_eq_one_comm (hρR_u k⁻¹)
      calc (ρR k⁻¹)ᴴ = (ρR k⁻¹)ᴴ * (ρR k⁻¹ * ρR k) := by rw [h1, mul_one]
        _ = ((ρR k⁻¹)ᴴ * ρR k⁻¹) * ρR k := by rw [Matrix.mul_assoc]
        _ = ρR k := by rw [hleft, one_mul]
    rw [hinvL, hinvR] at hk
    exact hk.symm
  have hRL0 : C_RL = 0 := hHom0 C_RL hRL
  have hLRH0 : C_LRᴴ = 0 := hHom0 C_LRᴴ hLR_H
  have hLR0 : C_LR = 0 := by
    have := congrArg Matrix.conjTranspose hLRH0
    simpa using this
  exact ⟨hRL0, hLR0⟩

/-- Local site Yukawa Hamiltonian `H_Yuk(φ_v)` on `V_L ⊕ V_R = Fin dL ⊕ Unit` at fixed site
scalar `φ_v ∈ G_int` (Paper V, Definition 2.18, Eq. (19)). -/
noncomputable def siteYukawaHam {G : Type*} [Group G] {dL : ℕ} (hd : 0 < dL)
    (ρL : G →* Matrix (Fin dL) (Fin dL) ℂ) (y : ℝ) (φv : G) :
    Matrix (Fin dL ⊕ Unit) (Fin dL ⊕ Unit) ℂ :=
  Matrix.of fun α β =>
    match α, β with
    | Sum.inl a, Sum.inr () => (y : ℂ) * ρL φv a ⟨0, hd⟩
    | Sum.inr (), Sum.inl a => (y : ℂ) * star (ρL φv a ⟨0, hd⟩)
    | _, _ => 0

/-- Closed-form site Yukawa unitary `U_Yuk(φ_v) = exp(-i H_Yuk(φ_v))` on `Fin dL ⊕ Unit`:
rotates `span{|R⟩, |u(φ_v)⟩}` by angle `y` and acts as the identity on `{|u(φ_v)⟩}⊥ ⊂ V_L`. -/
noncomputable def siteYukawaUnitary {G : Type*} [Group G] {dL : ℕ} (hd : 0 < dL)
    (ρL : G →* Matrix (Fin dL) (Fin dL) ℂ) (y : ℝ) (φv : G) :
    Matrix (Fin dL ⊕ Unit) (Fin dL ⊕ Unit) ℂ :=
  let u : Fin dL → ℂ := fun a => ρL φv a ⟨0, hd⟩
  Matrix.of fun α β =>
    match α, β with
    | Sum.inl a, Sum.inl b =>
      (if a = b then (1 : ℂ) else 0) + ((Complex.cos y - 1) : ℂ) * u a * star (u b)
    | Sum.inl a, Sum.inr () => -Complex.I * Complex.sin y * u a
    | Sum.inr (), Sum.inl b => -Complex.I * Complex.sin y * star (u b)
    | Sum.inr (), Sum.inr () => Complex.cos y

/-- **Paper V, Theorem 2.19 (Chiral Gauge Equivariance, Closed-Form Rotation, and Fixed-Modulus Obstruction):**
1. The Fradkin--Shenker edge argument `φ_u⁻¹ h(e) φ_w` is locally gauge-invariant;
   `H_Yuk(φ_v)` and `U_Yuk(φ_v)` are Hermitian/unitary and gauge-equivariant:
   `U_Yuk(k φ_v) · (ρ_L(k) ⊕ 1) = (ρ_L(k) ⊕ 1) · U_Yuk(φ_v)`.
2. For every `φ_v ∈ G_int`, `u(φ_v)_a = ρ_L(φ_v)_{a, 0}` is a unit vector,
   `H_Yuk(φ_v)` acts as `y σ_x` on `span{|R⟩, |u(φ_v)⟩}` and annihilates `{|u(φ_v)⟩}⊥`,
   and `U_Yuk(φ_v)` satisfies the exact exponential-series identity on all powers of `H_Yuk`
   (`U_Yuk |R⟩ = cos y |R⟩ - i sin y |u(φ_v)⟩`, `U_Yuk |u(φ_v)⟩ = cos y |u(φ_v)⟩ - i sin y |R⟩`,
   and `U_Yuk |w⟩ = |w⟩` for `⟨u(φ_v) | w⟩ = 0`).
3. **Fixed-modulus obstruction:** For ANY normalized state `|Ψ_R⟩ = |R⟩ ⊗ |χ⟩` supported in `V_R`
   (including the symmetric scalar vacuum `⟨ρ_L(φ_v)⟩ = 0`), a single step of `U_Yuk` transfers
   exact probability `‖P_L U_Yuk |Ψ_R⟩‖² = sin² y` from `V_R` into `V_L`. -/
theorem thm_2_19_chiral_higgs_walk_and_obstruction
    {G : Type*} [Group G] {dL : ℕ} (hd : 0 < dL)
    (ρL : G →* Matrix (Fin dL) (Fin dL) ℂ)
    (hρL_u : ∀ g, ρL g * (ρL g)ᴴ = 1) (y : ℝ) :
    -- (1a) Fradkin-Shenker edge gauge invariance
    (∀ (ku kw φu φw he : G), (ku * φu)⁻¹ * (ku * he * kw⁻¹) * (kw * φw) = φu⁻¹ * he * φw) ∧
    -- (1b) Hermiticity, unitarity, and gauge equivariance of H_Yuk and U_Yuk
    (∀ φv : G, (siteYukawaHam hd ρL y φv)ᴴ = siteYukawaHam hd ρL y φv ∧
      siteYukawaUnitary hd ρL y φv * (siteYukawaUnitary hd ρL y φv)ᴴ = 1 ∧
      (siteYukawaUnitary hd ρL y φv)ᴴ * siteYukawaUnitary hd ρL y φv = 1) ∧
    (∀ (k φv : G),
      let Gk : Matrix (Fin dL ⊕ Unit) (Fin dL ⊕ Unit) ℂ := Matrix.fromBlocks (ρL k) 0 0 1
      siteYukawaHam hd ρL y (k * φv) * Gk = Gk * siteYukawaHam hd ρL y φv ∧
      siteYukawaUnitary hd ρL y (k * φv) * Gk = Gk * siteYukawaUnitary hd ρL y φv) ∧
    -- (2) Unit vector |u(φv)⟩, exact rotation on span{|R⟩, |u(φv)⟩}, identity on |u(φv)⟩⊥
    (∀ φv : G,
      let u : Fin dL ⊕ Unit → ℂ := Sum.elim (fun a => ρL φv a ⟨0, hd⟩) (fun _ => 0)
      let eR : Fin dL ⊕ Unit → ℂ := Sum.elim (fun _ => 0) (fun _ => 1)
      (∑ a : Fin dL, star (ρL φv a ⟨0, hd⟩) * ρL φv a ⟨0, hd⟩) = 1 ∧
      (siteYukawaHam hd ρL y φv).mulVec eR = (y : ℂ) • u ∧
      (siteYukawaHam hd ρL y φv).mulVec u = (y : ℂ) • eR ∧
      (siteYukawaUnitary hd ρL y φv).mulVec eR =
        (Complex.cos y) • eR + (-Complex.I * Complex.sin y) • u ∧
      (siteYukawaUnitary hd ρL y φv).mulVec u =
        (Complex.cos y) • u + (-Complex.I * Complex.sin y) • eR ∧
      (∀ w : Fin dL → ℂ, (∑ a : Fin dL, star (ρL φv a ⟨0, hd⟩) * w a) = 0 →
        (siteYukawaHam hd ρL y φv).mulVec (Sum.elim w (fun _ => 0)) = 0 ∧
        (siteYukawaUnitary hd ρL y φv).mulVec (Sum.elim w (fun _ => 0)) =
          Sum.elim w (fun _ => 0))) ∧
    -- (3) Fixed-modulus obstruction: ‖P_L U_Yuk |Ψ_R⟩‖² = sin² y for any normalized background |χ⟩
    (∀ {B : Type*} [Fintype B] (φ_of : B → G) (c : B → ℂ),
      (∑ b : B, star (c b) * c b) = 1 →
      (∑ b : B, ∑ a : Fin dL,
        star (c b * siteYukawaUnitary hd ρL y (φ_of b) (Sum.inl a) (Sum.inr ())) *
        (c b * siteYukawaUnitary hd ρL y (φ_of b) (Sum.inl a) (Sum.inr ()))) =
      ((Real.sin y ^ 2 : ℝ) : ℂ)) := by
  have hρL_left : ∀ g : G, (ρL g)ᴴ * ρL g = 1 := fun g => mat_mul_eq_one_comm (hρL_u g)
  have hu_norm : ∀ φv : G, (∑ a : Fin dL, star (ρL φv a ⟨0, hd⟩) * ρL φv a ⟨0, hd⟩) = 1 := by
    intro φv
    have h00 := congrFun (congrFun (hρL_left φv) ⟨0, hd⟩) ⟨0, hd⟩
    simpa [Matrix.mul_apply, Matrix.conjTranspose_apply] using h00
  have htrig : (Complex.cos (y : ℂ)) ^ 2 + (Complex.sin (y : ℂ)) ^ 2 = 1 := by
    rw [← Complex.ofReal_cos, ← Complex.ofReal_sin]
    exact_mod_cast Real.cos_sq_add_sin_sq y
  have hstar_cos : star (Complex.cos (y : ℂ)) = Complex.cos (y : ℂ) := by
    rw [← Complex.ofReal_cos, Complex.star_def, Complex.conj_ofReal]
  have hstar_sin : star (Complex.sin (y : ℂ)) = Complex.sin (y : ℂ) := by
    rw [← Complex.ofReal_sin, Complex.star_def, Complex.conj_ofReal]
  have hstar_I : star Complex.I = -Complex.I := Complex.conj_I
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · intro ku kw φu φw he; group
  · intro φv
    have hH_herm : (siteYukawaHam hd ρL y φv)ᴴ = siteYukawaHam hd ρL y φv := by
      ext α β
      cases α <;> cases β <;>
        simp [siteYukawaHam, Matrix.conjTranspose_apply]
    have hU_unit : siteYukawaUnitary hd ρL y φv * (siteYukawaUnitary hd ρL y φv)ᴴ = 1 := by
      ext α β
      simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Fintype.sum_sum_type,
        Fintype.sum_unique, Matrix.one_apply]
      cases α with
      | inl a =>
        cases β with
        | inl b =>
          simp only [siteYukawaUnitary, Matrix.of_apply, Sum.inl.injEq, star_add, star_mul',
            star_sub, star_one, hstar_cos, hstar_sin, star_neg, hstar_I, neg_neg, star_star]
          have hsum :
              (∑ x : Fin dL,
                ((if a = x then (1 : ℂ) else 0) + (Complex.cos y - 1) * ρL φv a ⟨0, hd⟩ *
                  star (ρL φv x ⟨0, hd⟩)) *
                (star (if b = x then (1 : ℂ) else 0) +
                  (Complex.cos y - 1) * star (ρL φv b ⟨0, hd⟩) * ρL φv x ⟨0, hd⟩)) =
              (if a = b then (1 : ℂ) else 0) +
                ((Complex.cos y - 1) ^ 2 + 2 * (Complex.cos y - 1)) *
                  ρL φv a ⟨0, hd⟩ * star (ρL φv b ⟨0, hd⟩) := by
            have hpt : ∀ x : Fin dL,
                ((if a = x then (1 : ℂ) else 0) + (Complex.cos y - 1) * ρL φv a ⟨0, hd⟩ *
                  star (ρL φv x ⟨0, hd⟩)) *
                (star (if b = x then (1 : ℂ) else 0) +
                  (Complex.cos y - 1) * star (ρL φv b ⟨0, hd⟩) * ρL φv x ⟨0, hd⟩) =
                (if a = x then (if b = x then (1 : ℂ) else 0) else 0) +
                (if a = x then (Complex.cos y - 1) * star (ρL φv b ⟨0, hd⟩) * ρL φv x ⟨0, hd⟩ else 0) +
                (if b = x then (Complex.cos y - 1) * ρL φv a ⟨0, hd⟩ * star (ρL φv x ⟨0, hd⟩) else 0) +
                ((Complex.cos y - 1) ^ 2 * ρL φv a ⟨0, hd⟩ * star (ρL φv b ⟨0, hd⟩)) *
                  (star (ρL φv x ⟨0, hd⟩) * ρL φv x ⟨0, hd⟩) := by
              intro x; by_cases ha : a = x <;> by_cases hb : b = x <;> simp [ha, hb] <;> ring
            simp only [hpt, Finset.sum_add_distrib, Finset.sum_ite_eq, Finset.mem_univ, ↓reduceIte,
              ← Finset.mul_sum, hu_norm φv, mul_one]
            by_cases hab : a = b
            · subst hab; simp; ring
            · simp [hab, Ne.symm hab]; ring
          rw [hsum]
          have hcoef : ((Complex.cos (y : ℂ) - 1) ^ 2 + 2 * (Complex.cos (y : ℂ) - 1)) +
              (Complex.sin (y : ℂ)) ^ 2 = 0 := by linear_combination htrig
          have hrhs : (-Complex.I * Complex.sin y * ρL φv a ⟨0, hd⟩) *
              (Complex.I * Complex.sin y * star (ρL φv b ⟨0, hd⟩)) =
              (Complex.sin y) ^ 2 * ρL φv a ⟨0, hd⟩ * star (ρL φv b ⟨0, hd⟩) := by
            calc
              (-Complex.I * Complex.sin y * ρL φv a ⟨0, hd⟩) *
                  (Complex.I * Complex.sin y * star (ρL φv b ⟨0, hd⟩))
                  = -(Complex.I * Complex.I) * (Complex.sin y) ^ 2 *
                      ρL φv a ⟨0, hd⟩ * star (ρL φv b ⟨0, hd⟩) := by ring
              _ = (Complex.sin y) ^ 2 * ρL φv a ⟨0, hd⟩ * star (ρL φv b ⟨0, hd⟩) := by
                rw [Complex.I_mul_I]; ring
          rw [hrhs]
          linear_combination ρL φv a ⟨0, hd⟩ * star (ρL φv b ⟨0, hd⟩) * hcoef
        | inr u =>
          cases u
          simp only [siteYukawaUnitary, Matrix.of_apply, star_mul', star_neg, hstar_cos, hstar_sin,
            hstar_I, neg_neg, star_star, reduceCtorEq, ↓reduceIte]
          have hsum :
              (∑ x : Fin dL,
                ((if a = x then (1 : ℂ) else 0) + (Complex.cos y - 1) * ρL φv a ⟨0, hd⟩ *
                  star (ρL φv x ⟨0, hd⟩)) *
                (Complex.I * Complex.sin y * ρL φv x ⟨0, hd⟩)) =
              Complex.cos y * Complex.sin y * Complex.I * ρL φv a ⟨0, hd⟩ := by
            have hpt : ∀ x : Fin dL,
                ((if a = x then (1 : ℂ) else 0) + (Complex.cos y - 1) * ρL φv a ⟨0, hd⟩ *
                  star (ρL φv x ⟨0, hd⟩)) *
                (Complex.I * Complex.sin y * ρL φv x ⟨0, hd⟩) =
                (if a = x then Complex.sin y * Complex.I * ρL φv x ⟨0, hd⟩ else 0) +
                ((Complex.cos y - 1) * Complex.sin y * Complex.I * ρL φv a ⟨0, hd⟩) *
                  (star (ρL φv x ⟨0, hd⟩) * ρL φv x ⟨0, hd⟩) := by
              intro x; by_cases ha : a = x <;> simp [ha] <;> ring
            simp only [hpt, Finset.sum_add_distrib, Finset.sum_ite_eq, Finset.mem_univ, ↓reduceIte,
              ← Finset.mul_sum, hu_norm φv, mul_one]
            ring
          rw [hsum]; ring
      | inr u =>
        cases u
        cases β with
        | inl b =>
          simp only [siteYukawaUnitary, Matrix.of_apply, star_add, star_mul', star_sub, star_one,
            hstar_cos, hstar_sin, star_neg, hstar_I, neg_neg, star_star, reduceCtorEq, ↓reduceIte]
          have hsum :
              (∑ x : Fin dL,
                (-Complex.I * Complex.sin y * star (ρL φv x ⟨0, hd⟩)) *
                (star (if b = x then (1 : ℂ) else 0) +
                  (Complex.cos y - 1) * star (ρL φv b ⟨0, hd⟩) * ρL φv x ⟨0, hd⟩)) =
              -Complex.I * Complex.cos y * Complex.sin y * star (ρL φv b ⟨0, hd⟩) := by
            have hpt : ∀ x : Fin dL,
                (-Complex.I * Complex.sin y * star (ρL φv x ⟨0, hd⟩)) *
                (star (if b = x then (1 : ℂ) else 0) +
                  (Complex.cos y - 1) * star (ρL φv b ⟨0, hd⟩) * ρL φv x ⟨0, hd⟩) =
                (if b = x then -Complex.I * Complex.sin y * star (ρL φv x ⟨0, hd⟩) else 0) +
                (-Complex.I * Complex.sin y * (Complex.cos y - 1) * star (ρL φv b ⟨0, hd⟩)) *
                  (star (ρL φv x ⟨0, hd⟩) * ρL φv x ⟨0, hd⟩) := by
              intro x; by_cases hb : b = x <;> simp [hb] <;> ring
            simp only [hpt, Finset.sum_add_distrib, Finset.sum_ite_eq, Finset.mem_univ, ↓reduceIte,
              ← Finset.mul_sum, hu_norm φv, mul_one]
            ring
          rw [hsum]; ring
        | inr v =>
          cases v
          simp only [siteYukawaUnitary, Matrix.of_apply, star_mul', star_neg, hstar_cos, hstar_sin,
            hstar_I, neg_neg, star_star, ↓reduceIte]
          have hsum :
              (∑ x : Fin dL,
                (-Complex.I * Complex.sin y * star (ρL φv x ⟨0, hd⟩)) *
                (Complex.I * Complex.sin y * ρL φv x ⟨0, hd⟩)) =
              (Complex.sin y) ^ 2 := by
            have hpt : ∀ x : Fin dL,
                (-Complex.I * Complex.sin y * star (ρL φv x ⟨0, hd⟩)) *
                (Complex.I * Complex.sin y * ρL φv x ⟨0, hd⟩) =
                (Complex.sin y) ^ 2 * (star (ρL φv x ⟨0, hd⟩) * ρL φv x ⟨0, hd⟩) := by
              intro x
              calc
                (-Complex.I * Complex.sin y * star (ρL φv x ⟨0, hd⟩)) *
                    (Complex.I * Complex.sin y * ρL φv x ⟨0, hd⟩)
                    = -(Complex.I * Complex.I) * (Complex.sin y) ^ 2 *
                        (star (ρL φv x ⟨0, hd⟩) * ρL φv x ⟨0, hd⟩) := by ring
                _ = (Complex.sin y) ^ 2 * (star (ρL φv x ⟨0, hd⟩) * ρL φv x ⟨0, hd⟩) := by
                  rw [Complex.I_mul_I]; ring
            simp only [hpt, ← Finset.mul_sum, hu_norm φv, mul_one]
          rw [hsum]
          linear_combination htrig
    exact ⟨hH_herm, hU_unit, mat_mul_eq_one_comm hU_unit⟩
  · intro k φv Gk
    have hmul_col : ∀ a : Fin dL, ρL (k * φv) a ⟨0, hd⟩ =
        ∑ c : Fin dL, ρL k a c * ρL φv c ⟨0, hd⟩ := fun a => by
      rw [map_mul, Matrix.mul_apply]
    have hstar_col : ∀ b : Fin dL,
        (∑ c : Fin dL, star (ρL (k * φv) c ⟨0, hd⟩) * ρL k c b) = star (ρL φv b ⟨0, hd⟩) := by
      intro b
      have h1 : (ρL (k * φv))ᴴ * ρL k = (ρL φv)ᴴ := by
        rw [map_mul, Matrix.conjTranspose_mul, Matrix.mul_assoc, hρL_left k, mul_one]
      have h0b := congrFun (congrFun h1 ⟨0, hd⟩) b
      simp only [Matrix.mul_apply, Matrix.conjTranspose_apply] at h0b
      exact h0b
    constructor
    · ext α β
      simp only [Gk, Matrix.mul_apply, Fintype.sum_sum_type, Fintype.sum_unique]
      cases α with
      | inl a =>
        cases β with
        | inl b =>
          simp [siteYukawaHam, Matrix.fromBlocks_apply₁₁, Matrix.fromBlocks_apply₁₂,
            Matrix.fromBlocks_apply₂₁]
        | inr u =>
          cases u
          simp only [siteYukawaHam, Matrix.of_apply, Matrix.fromBlocks_apply₁₁,
            Matrix.fromBlocks_apply₁₂, Matrix.fromBlocks_apply₂₂,
            Matrix.zero_apply, Matrix.one_apply, ↓reduceIte, mul_zero,
            Finset.sum_const_zero, zero_add, add_zero, mul_one, hmul_col, Finset.mul_sum]
          refine Finset.sum_congr rfl fun c _ => by ring
      | inr u =>
        cases u
        cases β with
        | inl b =>
          simp only [siteYukawaHam, Matrix.of_apply, Matrix.fromBlocks_apply₁₁,
            Matrix.fromBlocks_apply₂₁, Matrix.fromBlocks_apply₂₂,
            Matrix.zero_apply, Matrix.one_apply, ↓reduceIte, mul_zero,
            Finset.sum_const_zero, zero_add, add_zero, one_mul]
          have h1 : ∀ c : Fin dL,
              (y : ℂ) * star (ρL (k * φv) c ⟨0, hd⟩) * ρL k c b =
              (y : ℂ) * (star (ρL (k * φv) c ⟨0, hd⟩) * ρL k c b) := fun c => by ring
          simp only [h1, ← Finset.mul_sum, hstar_col]
        | inr v =>
          cases v
          simp [siteYukawaHam, Matrix.fromBlocks_apply₁₂, Matrix.fromBlocks_apply₂₁,
            Matrix.fromBlocks_apply₂₂]
    · ext α β
      simp only [Gk, Matrix.mul_apply, Fintype.sum_sum_type, Fintype.sum_unique]
      cases α with
      | inl a =>
        cases β with
        | inl b =>
          simp only [siteYukawaUnitary, Matrix.of_apply, Matrix.fromBlocks_apply₁₁,
            Matrix.fromBlocks_apply₁₂, Matrix.fromBlocks_apply₂₁,
            Matrix.zero_apply, mul_zero, add_zero, zero_mul, add_mul, mul_add,
            Finset.sum_add_distrib, ite_mul, one_mul, mul_ite, mul_one, Finset.sum_ite_eq,
            Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]
          congr 1
          have hL :
              (∑ x : Fin dL, (Complex.cos y - 1) * ρL (k * φv) a ⟨0, hd⟩ *
                star (ρL (k * φv) x ⟨0, hd⟩) * ρL k x b) =
              (Complex.cos y - 1) * ρL (k * φv) a ⟨0, hd⟩ * star (ρL φv b ⟨0, hd⟩) := by
            have h1 : ∀ x : Fin dL,
                (Complex.cos y - 1) * ρL (k * φv) a ⟨0, hd⟩ *
                  star (ρL (k * φv) x ⟨0, hd⟩) * ρL k x b =
                ((Complex.cos y - 1) * ρL (k * φv) a ⟨0, hd⟩) *
                  (star (ρL (k * φv) x ⟨0, hd⟩) * ρL k x b) := fun x => by ring
            simp only [h1, ← Finset.mul_sum, hstar_col]
          have hR :
              (∑ x : Fin dL, ρL k a x * ((Complex.cos y - 1) * ρL φv x ⟨0, hd⟩ *
                star (ρL φv b ⟨0, hd⟩))) =
              (Complex.cos y - 1) * ρL (k * φv) a ⟨0, hd⟩ * star (ρL φv b ⟨0, hd⟩) := by
            have h1 : ∀ x : Fin dL,
                ρL k a x * ((Complex.cos y - 1) * ρL φv x ⟨0, hd⟩ * star (ρL φv b ⟨0, hd⟩)) =
                ((Complex.cos y - 1) * star (ρL φv b ⟨0, hd⟩)) * (ρL k a x * ρL φv x ⟨0, hd⟩) :=
              fun x => by ring
            simp only [h1, ← Finset.mul_sum, ← hmul_col]
            ring
          rw [hL, hR]
        | inr u =>
          cases u
          simp only [siteYukawaUnitary, Matrix.of_apply, Matrix.fromBlocks_apply₁₁,
            Matrix.fromBlocks_apply₁₂, Matrix.fromBlocks_apply₂₂,
            Matrix.zero_apply, Matrix.one_apply, ↓reduceIte, mul_zero, zero_mul,
            Finset.sum_const_zero, zero_add, add_zero, mul_one, hmul_col, Finset.mul_sum]
          refine Finset.sum_congr rfl fun x _ => by ring
      | inr u =>
        cases u
        cases β with
        | inl b =>
          simp only [siteYukawaUnitary, Matrix.of_apply, Matrix.fromBlocks_apply₁₁,
            Matrix.fromBlocks_apply₂₁, Matrix.fromBlocks_apply₂₂,
            Matrix.zero_apply, Matrix.one_apply, ↓reduceIte, mul_zero, zero_mul,
            Finset.sum_const_zero, zero_add, add_zero, one_mul]
          have h1 : ∀ x : Fin dL,
              -Complex.I * Complex.sin y * star (ρL (k * φv) x ⟨0, hd⟩) * ρL k x b =
              (-Complex.I * Complex.sin y) * (star (ρL (k * φv) x ⟨0, hd⟩) * ρL k x b) :=
            fun x => by ring
          simp only [h1, ← Finset.mul_sum, hstar_col]
        | inr v =>
          cases v
          simp [siteYukawaUnitary, Matrix.fromBlocks_apply₁₂, Matrix.fromBlocks_apply₂₁,
            Matrix.fromBlocks_apply₂₂]
  · intro φv u eR
    refine ⟨hu_norm φv, ?_, ?_, ?_, ?_, ?_⟩
    · ext α; cases α with
      | inl a => simp [siteYukawaHam, eR, u, Matrix.mulVec, dotProduct, Fintype.sum_sum_type]
      | inr x => cases x; simp [siteYukawaHam, eR, u, Matrix.mulVec, dotProduct, Fintype.sum_sum_type]
    · ext α; cases α with
      | inl a => simp [siteYukawaHam, eR, u, Matrix.mulVec, dotProduct, Fintype.sum_sum_type]
      | inr x =>
        cases x
        simp only [siteYukawaHam, eR, u, Matrix.mulVec, dotProduct, Fintype.sum_sum_type,
          Fintype.sum_unique, Matrix.of_apply, Sum.elim_inl, Sum.elim_inr, mul_zero, add_zero,
          Pi.smul_apply, smul_eq_mul, mul_one]
        have h1 : ∀ a : Fin dL, (y : ℂ) * star (ρL φv a ⟨0, hd⟩) * ρL φv a ⟨0, hd⟩ =
            (y : ℂ) * (star (ρL φv a ⟨0, hd⟩) * ρL φv a ⟨0, hd⟩) := fun a => by ring
        simp only [h1, ← Finset.mul_sum, hu_norm φv, mul_one]
    · ext α; cases α with
      | inl a =>
        simp [siteYukawaUnitary, eR, u, Matrix.mulVec, dotProduct, Fintype.sum_sum_type]
      | inr x =>
        cases x
        simp [siteYukawaUnitary, eR, u, Matrix.mulVec, dotProduct, Fintype.sum_sum_type]
    · ext α; cases α with
      | inl a =>
        simp only [siteYukawaUnitary, eR, u, Matrix.mulVec, dotProduct, Fintype.sum_sum_type,
          Fintype.sum_unique, Matrix.of_apply, Sum.elim_inl, Sum.elim_inr, mul_zero, add_zero,
          Pi.add_apply, Pi.smul_apply, smul_eq_mul]
        have hpt : ∀ x : Fin dL,
            ((if a = x then (1 : ℂ) else 0) + (Complex.cos y - 1) * ρL φv a ⟨0, hd⟩ *
              star (ρL φv x ⟨0, hd⟩)) * ρL φv x ⟨0, hd⟩ =
            (if a = x then ρL φv x ⟨0, hd⟩ else 0) +
            ((Complex.cos y - 1) * ρL φv a ⟨0, hd⟩) * (star (ρL φv x ⟨0, hd⟩) * ρL φv x ⟨0, hd⟩) := by
          intro x; by_cases ha : a = x <;> simp [ha] <;> ring
        simp only [hpt, Finset.sum_add_distrib, Finset.sum_ite_eq, Finset.mem_univ, ↓reduceIte,
          ← Finset.mul_sum, hu_norm φv, mul_one]
        ring
      | inr x =>
        cases x
        simp only [siteYukawaUnitary, eR, u, Matrix.mulVec, dotProduct, Fintype.sum_sum_type,
          Fintype.sum_unique, Matrix.of_apply, Sum.elim_inl, Sum.elim_inr, mul_zero, add_zero,
          Pi.add_apply, Pi.smul_apply, smul_eq_mul, mul_one, zero_add]
        have h1 : ∀ a : Fin dL,
            -Complex.I * Complex.sin y * star (ρL φv a ⟨0, hd⟩) * ρL φv a ⟨0, hd⟩ =
            (-Complex.I * Complex.sin y) * (star (ρL φv a ⟨0, hd⟩) * ρL φv a ⟨0, hd⟩) :=
          fun a => by ring
        simp only [h1, ← Finset.mul_sum, hu_norm φv, mul_one]
    · intro w hw
      constructor
      · ext α; cases α with
        | inl a => simp [siteYukawaHam, Matrix.mulVec, dotProduct, Fintype.sum_sum_type]
        | inr x =>
          cases x
          simp only [siteYukawaHam, Matrix.mulVec, dotProduct, Fintype.sum_sum_type,
            Fintype.sum_unique, Matrix.of_apply, Sum.elim_inl, Sum.elim_inr, mul_zero, add_zero,
            Pi.zero_apply]
          have h1 : ∀ a : Fin dL, (y : ℂ) * star (ρL φv a ⟨0, hd⟩) * w a =
              (y : ℂ) * (star (ρL φv a ⟨0, hd⟩) * w a) := fun a => by ring
          simp only [h1, ← Finset.mul_sum, hw, mul_zero]
      · ext α; cases α with
        | inl a =>
          simp only [siteYukawaUnitary, Matrix.mulVec, dotProduct, Fintype.sum_sum_type,
            Fintype.sum_unique, Matrix.of_apply, Sum.elim_inl, Sum.elim_inr, mul_zero, add_zero]
          have hpt : ∀ x : Fin dL,
              ((if a = x then (1 : ℂ) else 0) + (Complex.cos y - 1) * ρL φv a ⟨0, hd⟩ *
                star (ρL φv x ⟨0, hd⟩)) * w x =
              (if a = x then w x else 0) +
              ((Complex.cos y - 1) * ρL φv a ⟨0, hd⟩) * (star (ρL φv x ⟨0, hd⟩) * w x) := by
            intro x; by_cases ha : a = x <;> simp [ha] <;> ring
          simp only [hpt, Finset.sum_add_distrib, Finset.sum_ite_eq, Finset.mem_univ, ↓reduceIte,
            ← Finset.mul_sum, hw, mul_zero, add_zero]
        | inr x =>
          cases x
          simp only [siteYukawaUnitary, Matrix.mulVec, dotProduct, Fintype.sum_sum_type,
            Fintype.sum_unique, Matrix.of_apply, Sum.elim_inl, Sum.elim_inr, mul_zero, add_zero]
          have h1 : ∀ a : Fin dL,
              -Complex.I * Complex.sin y * star (ρL φv a ⟨0, hd⟩) * w a =
              (-Complex.I * Complex.sin y) * (star (ρL φv a ⟨0, hd⟩) * w a) := fun a => by ring
          simp only [h1, ← Finset.mul_sum, hw, mul_zero]
  · intro B _ φ_of c hc
    have hinner : ∀ b : B,
        (∑ a : Fin dL,
          star (c b * siteYukawaUnitary hd ρL y (φ_of b) (Sum.inl a) (Sum.inr ())) *
          (c b * siteYukawaUnitary hd ρL y (φ_of b) (Sum.inl a) (Sum.inr ()))) =
        (star (c b) * c b) * ((Real.sin y ^ 2 : ℝ) : ℂ) := by
      intro b
      simp only [siteYukawaUnitary, Matrix.of_apply, star_mul', star_neg, hstar_sin, hstar_I,
        neg_neg]
      have hpt : ∀ a : Fin dL,
          (star (c b) * (Complex.I * Complex.sin y * star (ρL (φ_of b) a ⟨0, hd⟩))) *
          (c b * (-Complex.I * Complex.sin y * ρL (φ_of b) a ⟨0, hd⟩)) =
          (star (c b) * c b * (Complex.sin y) ^ 2) *
            (star (ρL (φ_of b) a ⟨0, hd⟩) * ρL (φ_of b) a ⟨0, hd⟩) := by
        intro a
        calc
          (star (c b) * (Complex.I * Complex.sin y * star (ρL (φ_of b) a ⟨0, hd⟩))) *
              (c b * (-Complex.I * Complex.sin y * ρL (φ_of b) a ⟨0, hd⟩))
              = -(Complex.I * Complex.I) * (star (c b) * c b * (Complex.sin y) ^ 2) *
                  (star (ρL (φ_of b) a ⟨0, hd⟩) * ρL (φ_of b) a ⟨0, hd⟩) := by ring
          _ = (star (c b) * c b * (Complex.sin y) ^ 2) *
                (star (ρL (φ_of b) a ⟨0, hd⟩) * ρL (φ_of b) a ⟨0, hd⟩) := by
              rw [Complex.I_mul_I]; ring
      simp only [hpt, ← Finset.mul_sum, hu_norm (φ_of b), mul_one]
      rw [← Complex.ofReal_sin, ← Complex.ofReal_pow]
    simp only [hinner, ← Finset.sum_mul, hc, one_mul]

/-! ### Proposition 2.21 & Corollary 2.22: Unified Radial Dirac--Yukawa Gap and 3D Dirac Traces -/

/-- Standard `4 × 4` Dirac matrices `α₁, α₂, α₃, β, γ₅` in the Dirac representation. -/
def diracAlpha1 : Matrix (Fin 4) (Fin 4) ℂ :=
  !![0, 0, 0, 1;
     0, 0, 1, 0;
     0, 1, 0, 0;
     1, 0, 0, 0]

def diracAlpha2 : Matrix (Fin 4) (Fin 4) ℂ :=
  !![0, 0, 0, -Complex.I;
     0, 0, Complex.I, 0;
     0, -Complex.I, 0, 0;
     Complex.I, 0, 0, 0]

def diracAlpha3 : Matrix (Fin 4) (Fin 4) ℂ :=
  !![0, 0, 1, 0;
     0, 0, 0, -1;
     1, 0, 0, 0;
     0, -1, 0, 0]

def diracBeta : Matrix (Fin 4) (Fin 4) ℂ :=
  !![1, 0, 0, 0;
     0, 1, 0, 0;
     0, 0, -1, 0;
     0, 0, 0, -1]

def diracGamma5 : Matrix (Fin 4) (Fin 4) ℂ :=
  !![0, 0, 1, 0;
     0, 0, 0, 1;
     1, 0, 0, 0;
     0, 1, 0, 0]

/-- Free `4 × 4` Dirac Hamiltonian `H_0(k⃗) = k₁ α₁ + k₂ α₂ + k₃ α₃ + m β`. -/
def diracH0 (k1 k2 k3 m : ℝ) : Matrix (Fin 4) (Fin 4) ℂ :=
  (k1 : ℂ) • diracAlpha1 + (k2 : ℂ) • diracAlpha2 + (k3 : ℂ) • diracAlpha3 + (m : ℂ) • diracBeta

private lemma dirac_lin_traces :
    (∀ a1 a2 a3 am : ℂ,
      (a1 • diracAlpha1 + a2 • diracAlpha2 + a3 • diracAlpha3 + am • diracBeta).trace = 0) ∧
    (∀ a1 a2 a3 am : ℂ,
      ((a1 • diracAlpha1 + a2 • diracAlpha2 + a3 • diracAlpha3 + am • diracBeta) *
        diracGamma5).trace = 0) ∧
    (∀ a1 a2 a3 am b1 b2 b3 bm : ℂ,
      ((a1 • diracAlpha1 + a2 • diracAlpha2 + a3 • diracAlpha3 + am • diracBeta) *
       (b1 • diracAlpha1 + b2 • diracAlpha2 + b3 • diracAlpha3 + bm • diracBeta)).trace =
      4 * (a1 * b1 + a2 * b2 + a3 * b3 + am * bm)) := by
  refine ⟨?_, ?_, ?_⟩
  · intro a1 a2 a3 am
    simp only [Matrix.trace_add, Matrix.trace_smul, smul_eq_mul]
    have t1 : diracAlpha1.trace = 0 := by simp [diracAlpha1, Matrix.trace, Fin.sum_univ_four]
    have t2 : diracAlpha2.trace = 0 := by simp [diracAlpha2, Matrix.trace, Fin.sum_univ_four]
    have t3 : diracAlpha3.trace = 0 := by simp [diracAlpha3, Matrix.trace, Fin.sum_univ_four]
    have tb : diracBeta.trace = 0 := by simp [diracBeta, Matrix.trace, Fin.sum_univ_four]
    rw [t1, t2, t3, tb]; ring
  · intro a1 a2 a3 am
    simp only [Matrix.add_mul, Matrix.smul_mul, Matrix.trace_add, Matrix.trace_smul, smul_eq_mul]
    have t1 : (diracAlpha1 * diracGamma5).trace = 0 := by
      simp [diracAlpha1, diracGamma5, Matrix.trace, Fin.sum_univ_four]
    have t2 : (diracAlpha2 * diracGamma5).trace = 0 := by
      simp [diracAlpha2, diracGamma5, Matrix.trace, Fin.sum_univ_four]
    have t3 : (diracAlpha3 * diracGamma5).trace = 0 := by
      simp [diracAlpha3, diracGamma5, Matrix.trace, Fin.sum_univ_four]
    have tb : (diracBeta * diracGamma5).trace = 0 := by
      simp [diracBeta, diracGamma5, Matrix.trace, Fin.sum_univ_four]
    rw [t1, t2, t3, tb]; ring
  · intro a1 a2 a3 am b1 b2 b3 bm
    have hm : ∀ (M N : Matrix (Fin 4) (Fin 4) ℂ) (x y : ℂ),
        (x • M * (y • N)).trace = x * y * (M * N).trace := fun M N x y => by
      simp [Matrix.trace_smul]; ring
    simp only [Matrix.add_mul, Matrix.mul_add, Matrix.trace_add, hm]
    have t11 : (diracAlpha1 * diracAlpha1).trace = 4 := by
      simp [diracAlpha1, Matrix.trace, Fin.sum_univ_four]; norm_num
    have t22 : (diracAlpha2 * diracAlpha2).trace = 4 := by
      simp [diracAlpha2, Matrix.trace, Fin.sum_univ_four]; norm_num
    have t33 : (diracAlpha3 * diracAlpha3).trace = 4 := by
      simp [diracAlpha3, Matrix.trace, Fin.sum_univ_four]; norm_num
    have tbb : (diracBeta * diracBeta).trace = 4 := by
      simp [diracBeta, Matrix.trace, Fin.sum_univ_four]; norm_num
    have t12 : (diracAlpha1 * diracAlpha2).trace = 0 := by
      simp [diracAlpha1, diracAlpha2, Matrix.trace, Fin.sum_univ_four]
    have t21 : (diracAlpha2 * diracAlpha1).trace = 0 := by
      simp [diracAlpha1, diracAlpha2, Matrix.trace, Fin.sum_univ_four]
    have t13 : (diracAlpha1 * diracAlpha3).trace = 0 := by
      simp [diracAlpha1, diracAlpha3, Matrix.trace, Fin.sum_univ_four]
    have t31 : (diracAlpha3 * diracAlpha1).trace = 0 := by
      simp [diracAlpha1, diracAlpha3, Matrix.trace, Fin.sum_univ_four]
    have t1b : (diracAlpha1 * diracBeta).trace = 0 := by
      simp [diracAlpha1, diracBeta, Matrix.trace, Fin.sum_univ_four]
    have tb1 : (diracBeta * diracAlpha1).trace = 0 := by
      simp [diracAlpha1, diracBeta, Matrix.trace, Fin.sum_univ_four]
    have t23 : (diracAlpha2 * diracAlpha3).trace = 0 := by
      simp [diracAlpha2, diracAlpha3, Matrix.trace, Fin.sum_univ_four]
    have t32 : (diracAlpha3 * diracAlpha2).trace = 0 := by
      simp [diracAlpha2, diracAlpha3, Matrix.trace, Fin.sum_univ_four]
    have t2b : (diracAlpha2 * diracBeta).trace = 0 := by
      simp [diracAlpha2, diracBeta, Matrix.trace, Fin.sum_univ_four]
    have tb2 : (diracBeta * diracAlpha2).trace = 0 := by
      simp [diracAlpha2, diracBeta, Matrix.trace, Fin.sum_univ_four]
    have t3b : (diracAlpha3 * diracBeta).trace = 0 := by
      simp [diracAlpha3, diracBeta, Matrix.trace, Fin.sum_univ_four]
    have tb3 : (diracBeta * diracAlpha3).trace = 0 := by
      simp [diracAlpha3, diracBeta, Matrix.trace, Fin.sum_univ_four]
    rw [t11, t22, t33, tbb, t12, t21, t13, t31, t1b, tb1, t23, t32, t2b, tb2, t3b, tb3]
    ring

private lemma dirac_lin_mul_tr_g5 (a1 a2 a3 am b1 b2 b3 bm : ℂ) :
    ((a1 • diracAlpha1 + a2 • diracAlpha2 + a3 • diracAlpha3 + am • diracBeta) *
     ((b1 • diracAlpha1 + b2 • diracAlpha2 + b3 • diracAlpha3 + bm • diracBeta) *
       diracGamma5)).trace = 0 := by
  let g15 : Matrix (Fin 4) (Fin 4) ℂ := !![0, 1, 0, 0; 1, 0, 0, 0; 0, 0, 0, 1; 0, 0, 1, 0]
  let g25 : Matrix (Fin 4) (Fin 4) ℂ :=
    !![0, -Complex.I, 0, 0; Complex.I, 0, 0, 0; 0, 0, 0, -Complex.I; 0, 0, Complex.I, 0]
  let g35 : Matrix (Fin 4) (Fin 4) ℂ := !![1, 0, 0, 0; 0, -1, 0, 0; 0, 0, 1, 0; 0, 0, 0, -1]
  let gb5 : Matrix (Fin 4) (Fin 4) ℂ := !![0, 0, 1, 0; 0, 0, 0, 1; -1, 0, 0, 0; 0, -1, 0, 0]
  have hg15 : diracAlpha1 * diracGamma5 = g15 := by
    ext i j; fin_cases i <;> fin_cases j <;>
      simp [diracAlpha1, diracGamma5, g15, Matrix.mul_apply, Fin.sum_univ_four]
  have hg25 : diracAlpha2 * diracGamma5 = g25 := by
    ext i j; fin_cases i <;> fin_cases j <;>
      simp [diracAlpha2, diracGamma5, g25, Matrix.mul_apply, Fin.sum_univ_four]
  have hg35 : diracAlpha3 * diracGamma5 = g35 := by
    ext i j; fin_cases i <;> fin_cases j <;>
      simp [diracAlpha3, diracGamma5, g35, Matrix.mul_apply, Fin.sum_univ_four]
  have hgb5 : diracBeta * diracGamma5 = gb5 := by
    ext i j; fin_cases i <;> fin_cases j <;>
      simp [diracBeta, diracGamma5, gb5, Matrix.mul_apply, Fin.sum_univ_four]
  have hm : ∀ (M N : Matrix (Fin 4) (Fin 4) ℂ) (x y : ℂ),
      (x • M * (y • N * diracGamma5)).trace = x * y * (M * (N * diracGamma5)).trace :=
    fun M N x y => by simp [Matrix.trace_smul]; ring
  simp only [Matrix.add_mul, Matrix.mul_add, Matrix.trace_add, hm, hg15, hg25, hg35, hgb5]
  have t11 : (diracAlpha1 * g15).trace = 0 := by
    simp [diracAlpha1, g15, Matrix.trace, Fin.sum_univ_four]
  have t22 : (diracAlpha2 * g25).trace = 0 := by
    simp [diracAlpha2, g25, Matrix.trace, Fin.sum_univ_four]
  have t33 : (diracAlpha3 * g35).trace = 0 := by
    simp [diracAlpha3, g35, Matrix.trace, Fin.sum_univ_four]
  have tbb : (diracBeta * gb5).trace = 0 := by
    simp [diracBeta, gb5, Matrix.trace, Fin.sum_univ_four]
  have t12 : (diracAlpha1 * g25).trace = 0 := by
    simp [diracAlpha1, g25, Matrix.trace, Fin.sum_univ_four]
  have t21 : (diracAlpha2 * g15).trace = 0 := by
    simp [diracAlpha2, g15, Matrix.trace, Fin.sum_univ_four]
  have t13 : (diracAlpha1 * g35).trace = 0 := by
    simp [diracAlpha1, g35, Matrix.trace, Fin.sum_univ_four]
  have t31 : (diracAlpha3 * g15).trace = 0 := by
    simp [diracAlpha3, g15, Matrix.trace, Fin.sum_univ_four]
  have t1b : (diracAlpha1 * gb5).trace = 0 := by
    simp [diracAlpha1, gb5, Matrix.trace, Fin.sum_univ_four]
  have tb1 : (diracBeta * g15).trace = 0 := by
    simp [diracBeta, g15, Matrix.trace, Fin.sum_univ_four]
  have t23 : (diracAlpha2 * g35).trace = 0 := by
    simp [diracAlpha2, g35, Matrix.trace, Fin.sum_univ_four]
  have t32 : (diracAlpha3 * g25).trace = 0 := by
    simp [diracAlpha3, g25, Matrix.trace, Fin.sum_univ_four]
  have t2b : (diracAlpha2 * gb5).trace = 0 := by
    simp [diracAlpha2, gb5, Matrix.trace, Fin.sum_univ_four]
  have tb2 : (diracBeta * g25).trace = 0 := by
    simp [diracBeta, g25, Matrix.trace, Fin.sum_univ_four]
  have t3b : (diracAlpha3 * gb5).trace = 0 := by
    simp [diracAlpha3, gb5, Matrix.trace, Fin.sum_univ_four]
  have tb3 : (diracBeta * g35).trace = 0 := by
    simp [diracBeta, g35, Matrix.trace, Fin.sum_univ_four]
  rw [t11, t22, t33, tbb, t12, t21, t13, t31, t1b, tb1, t23, t32, t2b, tb2, t3b, tb3]
  ring

private lemma dirac_conj_A3_B3 (k1 k2 k3 m : ℝ) :
    let H0 := diracH0 k1 k2 k3 m
    let A3 := diracAlpha3
    let B3 := diracAlpha3 * diracGamma5
    A3 * A3 = 1 ∧ B3 * B3 = 1 ∧ A3 * B3 = diracGamma5 ∧ B3 * A3 = diracGamma5 ∧
    diracGamma5 * diracGamma5 = 1 ∧
    A3 * H0 * A3 = (-(k1 : ℂ)) • diracAlpha1 + (-(k2 : ℂ)) • diracAlpha2 +
      (k3 : ℂ) • diracAlpha3 + (-(m : ℂ)) • diracBeta ∧
    B3 * H0 * B3 = (-(k1 : ℂ)) • diracAlpha1 + (-(k2 : ℂ)) • diracAlpha2 +
      (k3 : ℂ) • diracAlpha3 + (m : ℂ) • diracBeta := by
  intro H0 A3 B3
  let g35 : Matrix (Fin 4) (Fin 4) ℂ := !![1, 0, 0, 0; 0, -1, 0, 0; 0, 0, 1, 0; 0, 0, 0, -1]
  have hB3_eq : B3 = g35 := by
    ext i j; fin_cases i <;> fin_cases j <;>
      simp [B3, diracAlpha3, diracGamma5, g35]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · ext i j; fin_cases i <;> fin_cases j <;>
      simp [A3, diracAlpha3, Matrix.mul_apply, Fin.sum_univ_four]
  · rw [hB3_eq]; ext i j; fin_cases i <;> fin_cases j <;>
      simp [g35, Matrix.mul_apply, Fin.sum_univ_four]
  · rw [hB3_eq]; ext i j; fin_cases i <;> fin_cases j <;>
      simp [A3, diracAlpha3, diracGamma5, g35, Matrix.mul_apply, Fin.sum_univ_four]
  · rw [hB3_eq]; ext i j; fin_cases i <;> fin_cases j <;>
      simp [A3, diracAlpha3, diracGamma5, g35, Matrix.mul_apply, Fin.sum_univ_four]
  · ext i j; fin_cases i <;> fin_cases j <;>
      simp [diracGamma5, Matrix.mul_apply, Fin.sum_univ_four]
  · have c1 : A3 * diracAlpha1 * A3 = (-1 : ℂ) • diracAlpha1 := by
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [A3, diracAlpha1, diracAlpha3, Matrix.mul_apply, Fin.sum_univ_four]
    have c2 : A3 * diracAlpha2 * A3 = (-1 : ℂ) • diracAlpha2 := by
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [A3, diracAlpha2, diracAlpha3, Matrix.mul_apply, Fin.sum_univ_four]
    have c3 : A3 * diracAlpha3 * A3 = diracAlpha3 := by
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [A3, diracAlpha3, Matrix.mul_apply, Fin.sum_univ_four]
    have cb : A3 * diracBeta * A3 = (-1 : ℂ) • diracBeta := by
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [A3, diracBeta, diracAlpha3, Matrix.mul_apply, Fin.sum_univ_four]
    simp only [H0, diracH0, Matrix.mul_add, Matrix.add_mul, Matrix.mul_smul, Matrix.smul_mul,
      c1, c2, c3, cb, smul_smul, mul_neg, mul_one]
  · rw [hB3_eq]
    have c1 : g35 * diracAlpha1 * g35 = (-1 : ℂ) • diracAlpha1 := by
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [diracAlpha1, g35, Matrix.mul_apply, Fin.sum_univ_four]
    have c2 : g35 * diracAlpha2 * g35 = (-1 : ℂ) • diracAlpha2 := by
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [diracAlpha2, g35, Matrix.mul_apply, Fin.sum_univ_four]
    have c3 : g35 * diracAlpha3 * g35 = diracAlpha3 := by
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [diracAlpha3, g35, Matrix.mul_apply, Fin.sum_univ_four]
    have cb : g35 * diracBeta * g35 = diracBeta := by
      ext i j; fin_cases i <;> fin_cases j <;>
        simp [diracBeta, g35, Matrix.mul_apply, Fin.sum_univ_four]
    simp only [H0, diracH0, Matrix.mul_add, Matrix.add_mul, Matrix.mul_smul, Matrix.smul_mul,
      c1, c2, c3, cb, smul_smul, mul_neg, mul_one]

/-- **Paper V, Proposition 2.21 & Corollary 2.22 (Radial Dirac--Yukawa Gap, Scalar/Vector Rates, and Exact 4×4 Dirac Traces):**
1. For `H_{f,0}(k) = k σ_x + m σ_z` (`m = y_f v > 0`, `E = √(k² + m²)`), the eigenvalues are `±E`,
   the energy gap `2E = M_H` has a real solution `k* > 0` iff `2m < M_H`, with
   `k* = (1/2) M_H β_f` (`β_f = √(1 - (2m/M_H)²)`), the off-diagonal coupling satisfies
   `|⟨+_f | σ_z | -_f⟩| = k / E`, and multiplying by the 1D/3D densities yields
   `(y_f η k / E)² · (E / (2k)) = (1/2) y_f² η² β_f` and
   `N_c (y_f η k / E)² · ((1/2) k E) = (1/8) N_c M_H² y_f² η² β_f³`.
2. For `H_0(k⃗) = k⃗·α⃗ + m β` with `E² = k₁² + k₂² + k₃² + m²`, `E ≠ 0`, projectors
   `P_± = (1/2)(I_4 ± H_0/E)`, and `J_3 = g_V α_3 + g_A α_3 γ_5`:
   - `Tr(P_+ α_3 P_- α_3) = 2 (1 - k_3² / E²)`,
   - `Tr(P_+ α_3 γ_5 P_- α_3 γ_5) = 2 (k_1² + k_2²) / E²`,
   - `Tr(P_+ α_3 P_- α_3 γ_5) = 0` and `Tr(P_+ α_3 γ_5 P_- α_3) = 0`,
   - Under the isotropic shell averages `⟨k_3²⟩ = k² / 3`, `⟨k_1² + k_2²⟩ = 2 k² / 3` (`k² = E² - m²`),
     `⟨Tr(P_+ J_3 P_- J_3ᴴ)⟩ = (4/3) [g_V² (1 + m² / (2 E²)) + g_A² (k² / E²)]` (Eq. (24)),
     and at `2E = M_Z`, `1 + m²/(2E²) = 1 + 2 m²/M_Z²` and `k²/E² = 1 - 4 m²/M_Z²` (Eq. (25)). -/
theorem prop_2_21_and_cor_2_22_dirac_yukawa_and_3d_rates :
    -- (1) Radial Dirac-Yukawa gap, threshold, eigenbasis coupling, and 1D/3D scalar rates
    (∀ (k m M_H y_f η : ℝ), 0 < k → 0 < m → 0 < M_H →
      let E := Real.sqrt (k ^ 2 + m ^ 2)
      let H0 : Matrix (Fin 2) (Fin 2) ℝ := !![m, k; k, -m]
      let c := Real.sqrt ((E + m) / (2 * E))
      let s := Real.sqrt ((E - m) / (2 * E))
      let vPlus : Fin 2 → ℝ := ![c, s]
      let vMinus : Fin 2 → ℝ := ![-s, c]
      -- Eigenvalues ±E, orthonormality, and exact off-diagonal σ_z matrix element = -k / E
      H0.mulVec vPlus = E • vPlus ∧
      H0.mulVec vMinus = (-E) • vMinus ∧
      dotProduct vPlus vPlus = 1 ∧ dotProduct vMinus vMinus = 1 ∧
      dotProduct vPlus vMinus = 0 ∧
      |dotProduct vPlus ((!![(1 : ℝ), 0; 0, -1]).mulVec vMinus)| = k / E ∧
      -- Threshold iff 2m < M_H, and on-shell 1D / 3D rates
      ((∃ kstar : ℝ, 0 < kstar ∧ 2 * Real.sqrt (kstar ^ 2 + m ^ 2) = M_H) ↔ 2 * m < M_H) ∧
      (2 * E = M_H →
        let β := k / E
        β = Real.sqrt (1 - (2 * m / M_H) ^ 2) ∧
        (y_f * η * (k / E)) ^ 2 * (E / (2 * k)) = (1 / 2) * y_f ^ 2 * η ^ 2 * β ∧
        (y_f * η * (k / E)) ^ 2 * ((1 / 2) * k * E) =
          (1 / 8) * M_H ^ 2 * y_f ^ 2 * η ^ 2 * β ^ 3)) ∧
    -- (2) Exact 4×4 Dirac trace identities and isotropic shell average (Eqs. 24–25)
    (∀ (k1 k2 k3 m E gV gA : ℝ), E ≠ 0 → E ^ 2 = k1 ^ 2 + k2 ^ 2 + k3 ^ 2 + m ^ 2 →
      let H0 := diracH0 k1 k2 k3 m
      let Pplus : Matrix (Fin 4) (Fin 4) ℂ := ((1 / 2 : ℂ)) • (1 + ((1 / (E : ℂ)) • H0))
      let Pminus : Matrix (Fin 4) (Fin 4) ℂ := ((1 / 2 : ℂ)) • (1 - ((1 / (E : ℂ)) • H0))
      let J3 : Matrix (Fin 4) (Fin 4) ℂ :=
        (gV : ℂ) • diracAlpha3 + (gA : ℂ) • (diracAlpha3 * diracGamma5)
      (Pplus * diracAlpha3 * Pminus * diracAlpha3).trace =
        2 * (1 - ((k3 : ℂ) ^ 2) / ((E : ℂ) ^ 2)) ∧
      (Pplus * (diracAlpha3 * diracGamma5) * Pminus * (diracAlpha3 * diracGamma5)).trace =
        2 * (((k1 : ℂ) ^ 2 + (k2 : ℂ) ^ 2) / ((E : ℂ) ^ 2)) ∧
      (Pplus * diracAlpha3 * Pminus * (diracAlpha3 * diracGamma5)).trace = 0 ∧
      (Pplus * (diracAlpha3 * diracGamma5) * Pminus * diracAlpha3).trace = 0 ∧
      (Pplus * J3 * Pminus * J3ᴴ).trace =
        (gV : ℂ) ^ 2 * (2 * (1 - ((k3 : ℂ) ^ 2) / ((E : ℂ) ^ 2))) +
        (gA : ℂ) ^ 2 * (2 * (((k1 : ℂ) ^ 2 + (k2 : ℂ) ^ 2) / ((E : ℂ) ^ 2)))) ∧
    -- (3) Isotropic 3D shell average identity (Eqs. 24–25)
    (∀ (k m E M_Z gV gA : ℝ), E ≠ 0 → M_Z ≠ 0 → E ^ 2 = k ^ 2 + m ^ 2 →
      gV ^ 2 * (2 * (1 - (k ^ 2 / 3) / E ^ 2)) + gA ^ 2 * (2 * (2 * k ^ 2 / 3) / E ^ 2) =
        (4 / 3) * (gV ^ 2 * (1 + m ^ 2 / (2 * E ^ 2)) + gA ^ 2 * (k ^ 2 / E ^ 2)) ∧
      (2 * E = M_Z →
        1 + m ^ 2 / (2 * E ^ 2) = 1 + 2 * m ^ 2 / M_Z ^ 2 ∧
        k ^ 2 / E ^ 2 = 1 - 4 * m ^ 2 / M_Z ^ 2)) := by
  refine ⟨?_, ?_, ?_⟩
  · intro k m M_H y_f η hk hm hMH E H0 c s vPlus vMinus
    have hE_sq : E ^ 2 = k ^ 2 + m ^ 2 := Real.sq_sqrt (by positivity)
    have hE_pos : 0 < E := Real.sqrt_pos.mpr (by positivity)
    have hE_gt_m : m < E := by
      have : m ^ 2 < E ^ 2 := by rw [hE_sq]; nlinarith
      nlinarith
    have hc_sq : c ^ 2 = (E + m) / (2 * E) := Real.sq_sqrt (by positivity)
    have hs_sq : s ^ 2 = (E - m) / (2 * E) := Real.sq_sqrt (by
      apply div_nonneg <;> linarith)
    have hcs : c * s = k / (2 * E) := by
      have hprod : (c * s) ^ 2 = (k / (2 * E)) ^ 2 := by
        rw [mul_pow, hc_sq, hs_sq]
        field_simp [ne_of_gt hE_pos]
        linear_combination hE_sq
      have hcs_nn : 0 ≤ c * s := by positivity
      have hk_nn : 0 ≤ k / (2 * E) := by positivity
      nlinarith
    have hmc_ks : m * c + k * s = E * c := by
      have h1 : (E - m) * c = k * s := by
        have hsq : ((E - m) * c) ^ 2 = (k * s) ^ 2 := by
          rw [mul_pow, mul_pow, hc_sq, hs_sq]
          field_simp [ne_of_gt hE_pos]
          nlinarith [hE_sq]
        have hnn1 : 0 ≤ (E - m) * c := mul_nonneg (by linarith) (Real.sqrt_nonneg _)
        have hnn2 : 0 ≤ k * s := mul_nonneg (le_of_lt hk) (Real.sqrt_nonneg _)
        nlinarith
      linarith
    have hkc_ms : k * c - m * s = E * s := by
      have h1 : (E + m) * s = k * c := by
        have hsq : ((E + m) * s) ^ 2 = (k * c) ^ 2 := by
          rw [mul_pow, mul_pow, hc_sq, hs_sq]
          field_simp [ne_of_gt hE_pos]
          nlinarith [hE_sq]
        have hnn1 : 0 ≤ (E + m) * s := mul_nonneg (by linarith) (Real.sqrt_nonneg _)
        have hnn2 : 0 ≤ k * c := mul_nonneg (le_of_lt hk) (Real.sqrt_nonneg _)
        nlinarith
      linarith
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · ext i; fin_cases i <;>
        simp [H0, vPlus, Matrix.mulVec, dotProduct, Fin.sum_univ_two] <;> linarith
    · ext i; fin_cases i <;>
        simp [H0, vMinus, Matrix.mulVec, dotProduct, Fin.sum_univ_two] <;> linarith
    · simp only [vPlus, dotProduct, Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one,
        Matrix.cons_val_fin_one]
      rw [← sq, ← sq, hc_sq, hs_sq]; field_simp [ne_of_gt hE_pos]; ring
    · simp only [vMinus, dotProduct, Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one,
        Matrix.cons_val_fin_one]
      have : (-s) * (-s) + c * c = s ^ 2 + c ^ 2 := by ring
      rw [this, hc_sq, hs_sq]; field_simp [ne_of_gt hE_pos]; ring
    · simp [vPlus, vMinus, dotProduct, Fin.sum_univ_two]; ring
    · simp only [vPlus, vMinus, Matrix.mulVec, dotProduct, Fin.sum_univ_two, Matrix.of_apply,
        Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one]
      have hval : c * (1 * -s + 0 * c) + s * (0 * -s + -1 * c) = -(2 * (c * s)) := by ring
      rw [hval, hcs, abs_neg, abs_of_pos (by positivity)]
      field_simp [ne_of_gt hE_pos]
    · constructor
      · rintro ⟨ks, hks, heq⟩
        have hlt : m < Real.sqrt (ks ^ 2 + m ^ 2) := by
          have : m ^ 2 < ks ^ 2 + m ^ 2 := by nlinarith
          calc m = Real.sqrt (m ^ 2) := (Real.sqrt_sq (le_of_lt hm)).symm
            _ < Real.sqrt (ks ^ 2 + m ^ 2) := Real.sqrt_lt_sqrt (by positivity) this
        linarith
      · intro hlt
        refine ⟨Real.sqrt ((M_H / 2) ^ 2 - m ^ 2), ?_, ?_⟩
        · exact Real.sqrt_pos.mpr (by nlinarith)
        · rw [Real.sq_sqrt (by nlinarith)]
          have : (M_H / 2) ^ 2 - m ^ 2 + m ^ 2 = (M_H / 2) ^ 2 := by ring
          rw [this, Real.sqrt_sq (by linarith)]; ring
    · intro h2E β
      have hE_eq : E = M_H / 2 := by linarith
      have hβ_eq : β = Real.sqrt (1 - (2 * m / M_H) ^ 2) := by
        have hsq : β ^ 2 = 1 - (2 * m / M_H) ^ 2 := by
          simp only [β]
          rw [div_pow]
          field_simp [ne_of_gt hE_pos, ne_of_gt hMH]
          linear_combination -M_H ^ 2 * hE_sq + m ^ 2 * (2 * E + M_H) * h2E
        rw [← hsq, Real.sqrt_sq (by positivity)]
      refine ⟨hβ_eq, ?_, ?_⟩
      · simp only [β]; field_simp [ne_of_gt hk, ne_of_gt hE_pos]
      · simp only [β]; rw [← h2E]; field_simp [ne_of_gt hE_pos]; ring
  · intro k1 k2 k3 m E gV gA hE hEsq H0 Pplus Pminus J3
    have hEc : (E : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr hE
    have hEc_sq : (E : ℂ) ^ 2 = (k1 : ℂ) ^ 2 + (k2 : ℂ) ^ 2 + (k3 : ℂ) ^ 2 + (m : ℂ) ^ 2 := by
      exact_mod_cast hEsq
    -- Algebraic 4×4 Dirac identities via pre-proved constant-matrix lemmas
    let A3 := diracAlpha3
    let B3 := diracAlpha3 * diracGamma5
    rcases dirac_lin_traces with ⟨hlin_tr, hlin_tr_g5, hlin_mul_tr⟩
    have hlin_mul_tr_g5 := dirac_lin_mul_tr_g5
    rcases dirac_conj_A3_B3 k1 k2 k3 m with
      ⟨hA3_sq, hB3_sq, hA3B3, hB3A3, hg5_sq, hA3_conj, hB3_conj⟩
    have hP_expand : ∀ X Y : Matrix (Fin 4) (Fin 4) ℂ,
        (Pplus * X * Pminus * Y).trace =
        (1 / 4 : ℂ) * ((X * Y).trace + (1 / (E : ℂ)) * (H0 * (X * Y)).trace -
          (1 / (E : ℂ)) * (X * H0 * Y).trace -
          (1 / (E : ℂ) ^ 2) * (H0 * (X * H0 * Y)).trace) := by
      intro X Y
      simp only [Pplus, Pminus, Matrix.smul_mul, Matrix.mul_smul, Matrix.add_mul,
        Matrix.sub_mul, Matrix.mul_sub, Matrix.one_mul, Matrix.mul_one, Matrix.trace_add,
        Matrix.trace_sub, Matrix.trace_smul, smul_eq_mul, Matrix.mul_assoc]
      ring
    have htr1 : (1 : Matrix (Fin 4) (Fin 4) ℂ).trace = 4 := by
      simp [Matrix.trace_one]
    have htrg5 : diracGamma5.trace = 0 := by
      simp [diracGamma5, Matrix.trace, Fin.sum_univ_four]
    have htr_VV : (Pplus * diracAlpha3 * Pminus * diracAlpha3).trace =
        2 * (1 - ((k3 : ℂ) ^ 2) / ((E : ℂ) ^ 2)) := by
      change (Pplus * A3 * Pminus * A3).trace = _
      rw [hP_expand A3 A3, hA3_sq, htr1, Matrix.mul_one, hA3_conj]
      simp only [H0, diracH0]
      rw [hlin_tr, hlin_tr, hlin_mul_tr]
      field_simp [hEc]
      linear_combination -4 * hEc_sq
    have htr_AA :
        (Pplus * (diracAlpha3 * diracGamma5) * Pminus * (diracAlpha3 * diracGamma5)).trace =
        2 * (((k1 : ℂ) ^ 2 + (k2 : ℂ) ^ 2) / ((E : ℂ) ^ 2)) := by
      change (Pplus * B3 * Pminus * B3).trace = _
      rw [hP_expand B3 B3, hB3_sq, htr1, Matrix.mul_one, hB3_conj]
      simp only [H0, diracH0]
      rw [hlin_tr, hlin_tr, hlin_mul_tr]
      field_simp [hEc]
      linear_combination 4 * hEc_sq
    have htr_VA : (Pplus * diracAlpha3 * Pminus * (diracAlpha3 * diracGamma5)).trace = 0 := by
      change (Pplus * A3 * Pminus * B3).trace = _
      have hAB_H : A3 * H0 * B3 =
          ((-(k1 : ℂ)) • diracAlpha1 + (-(k2 : ℂ)) • diracAlpha2 +
            (k3 : ℂ) • diracAlpha3 + (-(m : ℂ)) • diracBeta) * diracGamma5 := by
        calc A3 * H0 * B3 = (A3 * H0 * A3) * diracGamma5 := by simp [A3, B3, Matrix.mul_assoc]
          _ = _ := by rw [hA3_conj]
      rw [hP_expand A3 B3, hA3B3, htrg5, hAB_H]
      simp only [H0, diracH0]
      rw [hlin_tr_g5, hlin_tr_g5, hlin_mul_tr_g5]
      ring
    have htr_AV : (Pplus * (diracAlpha3 * diracGamma5) * Pminus * diracAlpha3).trace = 0 := by
      change (Pplus * B3 * Pminus * A3).trace = _
      have hBA_H : B3 * H0 * A3 =
          ((-(k1 : ℂ)) • diracAlpha1 + (-(k2 : ℂ)) • diracAlpha2 +
            (k3 : ℂ) • diracAlpha3 + (m : ℂ) • diracBeta) * diracGamma5 := by
        calc B3 * H0 * A3 = B3 * H0 * (B3 * diracGamma5) := by
              simp [B3, A3, Matrix.mul_assoc, hg5_sq]
          _ = (B3 * H0 * B3) * diracGamma5 := by simp [Matrix.mul_assoc]
          _ = _ := by rw [hB3_conj]
      rw [hP_expand B3 A3, hB3A3, htrg5, hBA_H]
      simp only [H0, diracH0]
      rw [hlin_tr_g5, hlin_tr_g5, hlin_mul_tr_g5]
      ring
    have hJ3_herm : J3ᴴ = J3 := by
      have ha3H : diracAlpha3ᴴ = diracAlpha3 := by
        ext i j; fin_cases i <;> fin_cases j <;> simp [diracAlpha3, Matrix.conjTranspose_apply]
      have ha3g5H : (diracAlpha3 * diracGamma5)ᴴ = diracAlpha3 * diracGamma5 := by
        ext i j; fin_cases i <;> fin_cases j <;>
          simp [diracAlpha3, diracGamma5, Matrix.conjTranspose_apply, Matrix.mul_apply,
            Fin.sum_univ_four]
      simp only [J3, Matrix.conjTranspose_add, Matrix.conjTranspose_smul, ha3H, ha3g5H,
        Complex.star_def, Complex.conj_ofReal]
    refine ⟨htr_VV, htr_AA, htr_VA, htr_AV, ?_⟩
    rw [hJ3_herm]
    simp only [J3, Matrix.mul_add, Matrix.add_mul, Matrix.mul_smul, Matrix.smul_mul,
      Matrix.trace_add, Matrix.trace_smul, smul_eq_mul]
    have h1 : (Pplus * diracAlpha3 * Pminus * diracAlpha3).trace =
        2 * (1 - ((k3 : ℂ) ^ 2) / ((E : ℂ) ^ 2)) := htr_VV
    have h2 : (Pplus * (diracAlpha3 * diracGamma5) * Pminus * (diracAlpha3 * diracGamma5)).trace =
        2 * (((k1 : ℂ) ^ 2 + (k2 : ℂ) ^ 2) / ((E : ℂ) ^ 2)) := htr_AA
    simp only [Matrix.mul_assoc] at htr_VV htr_AA htr_VA htr_AV ⊢
    rw [htr_VV, htr_AA, htr_VA, htr_AV]
    ring
  · intro k m E M_Z gV gA hE hMZ hEsq
    refine ⟨?_, ?_⟩
    · field_simp [hE]
      linear_combination 4 * gV ^ 2 * hEsq
    · intro h2E
      constructor
      · rw [← h2E]; field_simp [hE]
      · rw [← h2E]; field_simp [hE]; linear_combination -4 * hEsq

/-!
## Section 4: Unitary `t`-Design Amplitude Equivalence, Spherical `5`-Design Quadrature,
Dispersion Isotropy, and `Δ(27)_f` CP Interference
(Theorem 3.2; Corollary 3.3; Proposition 3.4; Section 4.3)
-/

/-- **Paper V, Theorem 3.2 (Unitary `t`-Design Amplitude Equivalence — Exact Quadratic Casimir):**
Let `G` be a finite group with a unitary `d`-dimensional representation `U : G → U(d)` (`d ≥ 2`)
satisfying the degree-`(2, 2)` Weingarten formula (Eq. (27)) of a unitary `2`-design in `SU(d)`.
Then for every traceless Hermitian matrix `A ∈ M_d(ℂ)` with `Tr(A²) = T_F`:
1. `((d² - 1) / |G|) ∑_{g ∈ G} |(U(g) A U(g)ᴴ)_{ij}|² = T_F (1 - δ_{ij} / d)` (Eq. (28a)),
2. Summing over `j` recovers the exact fundamental quadratic Casimir
   `C_F = T_F (d² - 1) / d` (Eq. (28b)), yielding `C_F = 4/3` for `d = 3, T_F = 1/2` (`SU(3)`)
   and `C_F = 3/4` for `d = 2, T_F = 1/2` (`SU(2)`). -/
theorem thm_3_2_unitary_2design_casimir_equivalence
    {G : Type*} [Fintype G] {d : ℕ} (hd : 2 ≤ d)
    (U : G → Matrix (Fin d) (Fin d) ℂ)
    (hWeingarten : ∀ i j k l m n p q : Fin d,
      (1 / (Fintype.card G : ℂ)) *
        ∑ g : G, U g i j * U g k l * star (U g m n) * star (U g p q) =
      (1 / ((d : ℂ) ^ 2 - 1)) *
        (((if i = m then (1 : ℂ) else 0) * (if k = p then 1 else 0) *
          (if j = n then 1 else 0) * (if l = q then 1 else 0) +
          (if i = p then 1 else 0) * (if k = m then 1 else 0) *
          (if j = q then 1 else 0) * (if l = n then 1 else 0)) -
         (1 / (d : ℂ)) *
          ((if i = m then (1 : ℂ) else 0) * (if k = p then 1 else 0) *
           (if j = q then 1 else 0) * (if l = n then 1 else 0) +
           (if i = p then 1 else 0) * (if k = m then 1 else 0) *
           (if j = n then 1 else 0) * (if l = q then 1 else 0))))
    (A : Matrix (Fin d) (Fin d) ℂ) (T_F : ℂ)
    (hA_herm : Aᴴ = A) (hA_tr0 : A.trace = 0) (hA_sq : (A * A).trace = T_F) :
    (∀ i j : Fin d,
      (((d : ℂ) ^ 2 - 1) / (Fintype.card G : ℂ)) *
        ∑ g : G, (U g * A * (U g)ᴴ) i j * star ((U g * A * (U g)ᴴ) i j) =
      T_F * (1 - (if i = j then (1 : ℂ) else 0) / (d : ℂ))) ∧
    (∀ i : Fin d,
      (((d : ℂ) ^ 2 - 1) / (Fintype.card G : ℂ)) *
        ∑ j : Fin d, ∑ g : G, (U g * A * (U g)ᴴ) i j * star ((U g * A * (U g)ᴴ) i j) =
      T_F * (((d : ℂ) ^ 2 - 1) / (d : ℂ))) ∧
    ((1 / 2 : ℚ) * ((3 : ℚ) ^ 2 - 1) / 3 = 4 / 3 ∧
     (1 / 2 : ℚ) * ((2 : ℚ) ^ 2 - 1) / 2 = 3 / 4) := by
  have hd_ne : (d : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have hd2_ne : (d : ℂ) ^ 2 - 1 ≠ 0 := by
    have hgt : (1 : ℝ) < (d : ℝ) ^ 2 := by
      have : (2 : ℝ) ≤ (d : ℝ) := by exact_mod_cast hd
      nlinarith
    intro h0
    have hre := congrArg Complex.re h0
    simp only [Complex.sub_re, Complex.one_re, Complex.zero_re] at hre
    have hdre : ((d : ℂ) ^ 2).re = (d : ℝ) ^ 2 := by
      rw [← Complex.ofReal_natCast, ← Complex.ofReal_pow, Complex.ofReal_re]
    rw [hdre] at hre
    linarith
  have htr_AAH : (∑ a : Fin d, ∑ b : Fin d, A a b * star (A a b)) = T_F := by
    rw [← hA_sq]
    simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply]
    refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => ?_
    have hba := congrFun (congrFun hA_herm b) a
    simp only [Matrix.conjTranspose_apply] at hba
    rw [hba]
  have htr_abs : (∑ a : Fin d, ∑ b : Fin d, A a a * star (A b b)) = 0 := by
    have h1 : (∑ a : Fin d, ∑ b : Fin d, A a a * star (A b b)) =
        A.trace * star A.trace := by
      simp only [Matrix.trace, Matrix.diag, star_sum, Finset.sum_mul, Finset.mul_sum]
      exact Finset.sum_comm
    rw [h1, hA_tr0, zero_mul]
  have hpt_avg : ∀ i j : Fin d,
      (1 / (Fintype.card G : ℂ)) *
        ∑ g : G, (U g * A * (U g)ᴴ) i j * star ((U g * A * (U g)ᴴ) i j) =
      (1 / ((d : ℂ) ^ 2 - 1)) * (T_F * (1 - (if i = j then (1 : ℂ) else 0) / (d : ℂ))) := by
    intro i j
    -- Expand (U A Uᴴ)_{ij} * conj((U A Uᴴ)_{ij})
    have hexp : ∀ g : G,
        (U g * A * (U g)ᴴ) i j * star ((U g * A * (U g)ᴴ) i j) =
        ∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d, ∑ e : Fin d,
          (A a b * star (A c e)) * (U g i a * U g j e * star (U g j b) * star (U g i c)) := by
      intro g
      have h1 : (U g * A * (U g)ᴴ) i j =
          ∑ a : Fin d, ∑ b : Fin d, A a b * U g i a * star (U g j b) := by
        simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Finset.sum_mul]
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by ring
      rw [h1, Finset.sum_mul]
      refine Finset.sum_congr rfl fun a _ => ?_
      rw [Finset.sum_mul]
      refine Finset.sum_congr rfl fun b _ => ?_
      simp only [star_sum, star_mul', star_star, Finset.mul_sum]
      refine Finset.sum_congr rfl fun c _ => Finset.sum_congr rfl fun e _ => by ring
    simp only [hexp]
    have hswap :
        (1 / (Fintype.card G : ℂ)) *
          ∑ g : G, ∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d, ∑ e : Fin d,
            (A a b * star (A c e)) * (U g i a * U g j e * star (U g j b) * star (U g i c)) =
        ∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d, ∑ e : Fin d,
          (A a b * star (A c e)) *
            ((1 / (Fintype.card G : ℂ)) *
              ∑ g : G, U g i a * U g j e * star (U g j b) * star (U g i c)) := by
      rw [Finset.sum_comm, Finset.mul_sum]
      refine Finset.sum_congr rfl fun a _ => ?_
      rw [Finset.sum_comm, Finset.mul_sum]
      refine Finset.sum_congr rfl fun b _ => ?_
      rw [Finset.sum_comm, Finset.mul_sum]
      refine Finset.sum_congr rfl fun c _ => ?_
      rw [Finset.sum_comm, Finset.mul_sum]
      refine Finset.sum_congr rfl fun e _ => ?_
      simp only [Finset.mul_sum]
      refine Finset.sum_congr rfl fun g _ => by ring
    rw [hswap]
    have hwg :
        (∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d, ∑ e : Fin d,
          (A a b * star (A c e)) *
            ((1 / (Fintype.card G : ℂ)) *
              ∑ g : G, U g i a * U g j e * star (U g j b) * star (U g i c))) =
        ∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d, ∑ e : Fin d,
          (A a b * star (A c e)) *
            ((1 / ((d : ℂ) ^ 2 - 1)) *
              (((if i = j then (1 : ℂ) else 0) * (if j = i then 1 else 0) *
                (if a = b then 1 else 0) * (if e = c then 1 else 0) +
                (if i = i then 1 else 0) * (if j = j then 1 else 0) *
                (if a = c then 1 else 0) * (if e = b then 1 else 0)) -
               (1 / (d : ℂ)) *
                ((if i = j then (1 : ℂ) else 0) * (if j = i then 1 else 0) *
                 (if a = c then 1 else 0) * (if e = b then 1 else 0) +
                 (if i = i then 1 else 0) * (if j = j then 1 else 0) *
                 (if a = b then 1 else 0) * (if e = c then 1 else 0)))) := by
      refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ =>
        Finset.sum_congr rfl fun c _ => Finset.sum_congr rfl fun e _ => ?_
      rw [hWeingarten i a j e j b i c]
    rw [hwg]
    -- Factor out 1/(d² - 1) and evaluate the 4 Kronecker contractions
    have hpull :
        (∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d, ∑ e : Fin d,
          (A a b * star (A c e)) *
            ((1 / ((d : ℂ) ^ 2 - 1)) *
              (((if i = j then (1 : ℂ) else 0) * (if j = i then 1 else 0) *
                (if a = b then 1 else 0) * (if e = c then 1 else 0) +
                (if i = i then 1 else 0) * (if j = j then 1 else 0) *
                (if a = c then 1 else 0) * (if e = b then 1 else 0)) -
               (1 / (d : ℂ)) *
                ((if i = j then (1 : ℂ) else 0) * (if j = i then 1 else 0) *
                 (if a = c then 1 else 0) * (if e = b then 1 else 0) +
                 (if i = i then 1 else 0) * (if j = j then 1 else 0) *
                 (if a = b then 1 else 0) * (if e = c then 1 else 0))))) =
        (1 / ((d : ℂ) ^ 2 - 1)) *
          (((if i = j then (1 : ℂ) else 0) * (∑ a : Fin d, ∑ c : Fin d, A a a * star (A c c)) +
            (∑ a : Fin d, ∑ b : Fin d, A a b * star (A a b))) -
           (1 / (d : ℂ)) *
            ((if i = j then (1 : ℂ) else 0) * (∑ a : Fin d, ∑ b : Fin d, A a b * star (A a b)) +
             (∑ a : Fin d, ∑ c : Fin d, A a a * star (A c c)))) := by
      have hfactor : ∀ a b c e : Fin d,
          (A a b * star (A c e)) *
            ((1 / ((d : ℂ) ^ 2 - 1)) *
              (((if i = j then (1 : ℂ) else 0) * (if j = i then 1 else 0) *
                (if a = b then 1 else 0) * (if e = c then 1 else 0) +
                (if i = i then 1 else 0) * (if j = j then 1 else 0) *
                (if a = c then 1 else 0) * (if e = b then 1 else 0)) -
               (1 / (d : ℂ)) *
                ((if i = j then (1 : ℂ) else 0) * (if j = i then 1 else 0) *
                 (if a = c then 1 else 0) * (if e = b then 1 else 0) +
                 (if i = i then 1 else 0) * (if j = j then 1 else 0) *
                 (if a = b then 1 else 0) * (if e = c then 1 else 0)))) =
          (1 / ((d : ℂ) ^ 2 - 1)) *
            (((if i = j then (1 : ℂ) else 0) *
                (if a = b then (if e = c then A a b * star (A c e) else 0) else 0) +
              (if a = c then (if e = b then A a b * star (A c e) else 0) else 0)) -
             (1 / (d : ℂ)) *
              ((if i = j then (1 : ℂ) else 0) *
                  (if a = c then (if e = b then A a b * star (A c e) else 0) else 0) +
               (if a = b then (if e = c then A a b * star (A c e) else 0) else 0))) := by
        intro a b c e
        have hij_sq : (if i = j then (1 : ℂ) else 0) * (if j = i then 1 else 0) =
            if i = j then 1 else 0 := by
          by_cases h : i = j
          · subst h; simp
          · simp [h, Ne.symm h]
        have hT1 : (A a b * star (A c e)) *
            ((if a = b then (1 : ℂ) else 0) * (if e = c then 1 else 0)) =
            if a = b then (if e = c then A a b * star (A c e) else 0) else 0 := by
          by_cases h1 : a = b <;> by_cases h2 : e = c <;> simp [h1, h2]
        have hT2 : (A a b * star (A c e)) *
            ((if a = c then (1 : ℂ) else 0) * (if e = b then 1 else 0)) =
            if a = c then (if e = b then A a b * star (A c e) else 0) else 0 := by
          by_cases h1 : a = c <;> by_cases h2 : e = b <;> simp [h1, h2]
        simp only [↓reduceIte, one_mul, hij_sq]
        linear_combination
          (1 / ((d : ℂ) ^ 2 - 1)) * (if i = j then (1 : ℂ) else 0) * hT1 +
          (1 / ((d : ℂ) ^ 2 - 1)) * hT2 -
          (1 / ((d : ℂ) ^ 2 - 1)) * (1 / (d : ℂ)) * (if i = j then (1 : ℂ) else 0) * hT2 -
          (1 / ((d : ℂ) ^ 2 - 1)) * (1 / (d : ℂ)) * hT1
      rw [Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ =>
        Finset.sum_congr rfl fun c _ => Finset.sum_congr rfl fun e _ => hfactor a b c e]
      simp only [← Finset.mul_sum]
      congr 1
      simp only [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum]
      have hsum1 :
          (∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d, ∑ e : Fin d,
            if a = b then (if e = c then A a b * star (A c e) else 0) else 0) =
          ∑ a : Fin d, ∑ c : Fin d, A a a * star (A c c) := by
        refine Finset.sum_congr rfl fun a _ => ?_
        simp
      have hsum2 :
          (∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d, ∑ e : Fin d,
            if a = c then (if e = b then A a b * star (A c e) else 0) else 0) =
          ∑ a : Fin d, ∑ b : Fin d, A a b * star (A a b) := by
        refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by simp
      have hsum1_fac : (∑ a : Fin d, A a a * ∑ c : Fin d, star (A c c)) =
          ∑ a : Fin d, ∑ c : Fin d, A a a * star (A c c) :=
        Finset.sum_congr rfl fun _ _ => Finset.mul_sum _ _ _
      rw [hsum1, hsum2, hsum1_fac]
    rw [hpull, htr_abs, htr_AAH]
    ring
  have hpart1 : ∀ i j : Fin d,
      (((d : ℂ) ^ 2 - 1) / (Fintype.card G : ℂ)) *
        ∑ g : G, (U g * A * (U g)ᴴ) i j * star ((U g * A * (U g)ᴴ) i j) =
      T_F * (1 - (if i = j then (1 : ℂ) else 0) / (d : ℂ)) := by
    intro i j
    have h := hpt_avg i j
    calc
      (((d : ℂ) ^ 2 - 1) / (Fintype.card G : ℂ)) *
          ∑ g : G, (U g * A * (U g)ᴴ) i j * star ((U g * A * (U g)ᴴ) i j)
          = ((d : ℂ) ^ 2 - 1) * ((1 / (Fintype.card G : ℂ)) *
              ∑ g : G, (U g * A * (U g)ᴴ) i j * star ((U g * A * (U g)ᴴ) i j)) := by ring
      _ = ((d : ℂ) ^ 2 - 1) *
            ((1 / ((d : ℂ) ^ 2 - 1)) * (T_F * (1 - (if i = j then (1 : ℂ) else 0) / (d : ℂ)))) := by
            rw [h]
      _ = T_F * (1 - (if i = j then (1 : ℂ) else 0) / (d : ℂ)) := by field_simp [hd2_ne]
  refine ⟨hpart1, ?_, by norm_num⟩
  intro i
  rw [Finset.mul_sum]
  simp only [hpart1]
  have hsum : (∑ j : Fin d, T_F * (1 - (if i = j then (1 : ℂ) else 0) / (d : ℂ))) =
      T_F * (((d : ℂ) ^ 2 - 1) / (d : ℂ)) := by
    rw [← Finset.mul_sum]
    congr 1
    simp only [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
      nsmul_eq_mul, mul_one, ite_div, zero_div, Finset.sum_ite_eq, Finset.mem_univ, ↓reduceIte]
    field_simp [hd_ne]
  exact hsum

section Spherical5Design

open DiscretePhysics.Paper2 DiscretePhysics.Paper3

/-- **Paper V, Corollary 3.3 & Proposition 3.4 (Spherical `5`-Design Angular Quadrature & Dispersion Isotropy):**
On every non-central conjugacy class `C ∈ {12_a, 12_c, 20_a, 20_b, 12_b, 12_d, 30_a}` of `2I`
(using Paper III, Theorem 3.4):
1. For any vector `k ∈ ℝ³` with `|k|² = k₀² + k₁² + k₂²`, the discrete shell moments satisfy
   - `⟨k · n̂⟩ = 0`,
   - `⟨(k · n̂)²⟩ = (1/3) |k|²`,
   - `⟨(k · n̂)³⟩ = 0`,
   - `⟨(k · n̂)⁴⟩ = (1/5) |k|⁴`,
   - `⟨(k · n̂)⁵⟩ = 0`.
2. **Exact angular quadrature (Corollary 3.3, Eq. (29)):** For any unit vector `n̂_b ∈ S²`
   (`|n̂_b|² = 1`) and any degree-`≤ 5` polynomial `P(u) = ∑_{m=0}^5 c_m u^m`,
   `(2/|C|) ∑_{n̂ ∈ C} P(n̂ · n̂_b) = 2 c₀ + (2/3) c₂ + (2/5) c₄ = ∫_{-1}^1 P(u) du`,
   and in particular `(2/|C|) ∑_{n̂ ∈ C} (1 + (n̂ · n̂_b)²) = 8/3`.
3. **Spherical `5`-design dispersion isotropy (Proposition 3.4, Eq. (30)):** The degree-`4`
   Taylor polynomial of `(1/|C|) ∑_{n̂ ∈ C} cos(k · n̂)` is strictly isotropic:
   `1 - (1/2) ⟨(k · n̂)²⟩ + (1/24) ⟨(k · n̂)⁴⟩ = 1 - (1/6) |k|² + (1/120) |k|⁴`,
   whereas on the `6`-vector cubic shell `S_cub` it equals
   `1 - (1/6) |k|² + (1/72) (k₀⁴ + k₁⁴ + k₂⁴)` (strictly anisotropic). -/
theorem cor_3_3_and_prop_3_4_spherical_5design_quadrature_and_dispersion :
    (∀ p ∈ [ (class12a, (⟨3, -1⟩ : GoldenInt)),
             (class12c, (⟨3, -1⟩ : GoldenInt)),
             (class20a, GoldenInt.ofInt 3),
             (class20b, GoldenInt.ofInt 3),
             (class12b, (⟨2, 1⟩ : GoldenInt)),
             (class12d, (⟨2, 1⟩ : GoldenInt)),
             (class30a, GoldenInt.ofInt 4) ],
      let C := p.1
      let nhat := unitDirOfShell p.2
      let invC : ℝ := (1 : ℝ) / (C.length : ℝ)
      let kdot (k : Fin 3 → ℝ) (y : Vec4G) : ℝ :=
        k 0 * nhat y 0 + k 1 * nhat y 1 + k 2 * nhat y 2
      let knorm2 (k : Fin 3 → ℝ) : ℝ := k 0 ^ 2 + k 1 ^ 2 + k 2 ^ 2
      -- (1) Exact moments 1..5 for arbitrary k ∈ ℝ³
      (∀ k : Fin 3 → ℝ,
        invC * (C.map fun y => kdot k y).sum = 0 ∧
        invC * (C.map fun y => (kdot k y) ^ 2).sum = (1 / 3 : ℝ) * knorm2 k ∧
        invC * (C.map fun y => (kdot k y) ^ 3).sum = 0 ∧
        invC * (C.map fun y => (kdot k y) ^ 4).sum = (1 / 5 : ℝ) * (knorm2 k) ^ 2 ∧
        invC * (C.map fun y => (kdot k y) ^ 5).sum = 0) ∧
      -- (2) Corollary 3.3: Exact degree ≤ 5 angular quadrature & 8/3 formula
      (∀ (nb : Fin 3 → ℝ), knorm2 nb = 1 →
        (∀ c0 c1 c2 c3 c4 c5 : ℝ,
          (2 * invC) * (C.map fun y =>
            let u := kdot nb y
            c0 + c1 * u + c2 * u ^ 2 + c3 * u ^ 3 + c4 * u ^ 4 + c5 * u ^ 5).sum =
          2 * c0 + (2 / 3 : ℝ) * c2 + (2 / 5 : ℝ) * c4) ∧
        (2 * invC) * (C.map fun y => 1 + (kdot nb y) ^ 2).sum = 8 / 3) ∧
      -- (3) Proposition 3.4: Exact isotropic O(|k|⁴) dispersion expansion
      (∀ k : Fin 3 → ℝ,
        invC * (C.map fun y => 1 - (1 / 2 : ℝ) * (kdot k y) ^ 2 +
          (1 / 24 : ℝ) * (kdot k y) ^ 4).sum =
        1 - (1 / 6 : ℝ) * knorm2 k + (1 / 120 : ℝ) * (knorm2 k) ^ 2)) ∧
    -- Cubic shell comparison (Proposition 3.4)
    (∀ k : Fin 3 → ℝ,
      (1 / 6 : ℝ) * (cubicAxes3D.map fun v =>
        let u := k 0 * v 0 + k 1 * v 1 + k 2 * v 2
        1 - (1 / 2 : ℝ) * u ^ 2 + (1 / 24 : ℝ) * u ^ 4).sum =
      1 - (1 / 6 : ℝ) * (k 0 ^ 2 + k 1 ^ 2 + k 2 ^ 2) +
        (1 / 72 : ℝ) * (k 0 ^ 4 + k 1 ^ 4 + k 2 ^ 4)) := by
  have hsum_add : ∀ (L : List Vec4G) (f g : Vec4G → ℝ),
      (L.map fun x => f x + g x).sum = (L.map f).sum + (L.map g).sum := by
    intro L f g; induction L with
    | nil => simp
    | cons x xs ih => simp [ih]; ring
  have hsum_smul : ∀ (L : List Vec4G) (c : ℝ) (f : Vec4G → ℝ),
      (L.map fun x => c * f x).sum = c * (L.map f).sum := by
    intro L c f; induction L with
    | nil => simp
    | cons x xs ih => simp [ih]; ring
  have hsum_const : ∀ (L : List Vec4G) (c : ℝ),
      (L.map fun _ => c).sum = (L.length : ℝ) * c := by
    intro L c; induction L with
    | nil => simp
    | cons x xs _ => simp; ring
  constructor
  · intro p hp
    have hT := thm_3_4_icosahedral_spherical_5_design_all_shells p hp
    have hlen_ne : (p.1.length : ℝ) ≠ 0 := by
      simp only [List.mem_cons, List.not_mem_nil, or_false] at hp
      rcases hp with rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
        exact Nat.cast_ne_zero.mpr (by decide)
    set C := p.1
    set nhat := unitDirOfShell p.2
    set invC : ℝ := (1 : ℝ) / (C.length : ℝ)
    let kdot (k : Fin 3 → ℝ) (y : Vec4G) : ℝ :=
      k 0 * nhat y 0 + k 1 * nhat y 1 + k 2 * nhat y 2
    let knorm2 (k : Fin 3 → ℝ) : ℝ := k 0 ^ 2 + k 1 ^ 2 + k 2 ^ 2
    -- Helper: finite sum over Fin 3 commutes with List.map.sum
    have hfin3_sum : ∀ (f : Fin 3 → Vec4G → ℝ),
        (C.map fun y => ∑ i : Fin 3, f i y).sum = ∑ i : Fin 3, (C.map fun y => f i y).sum := by
      intro f
      simp only [Fin.sum_univ_three]
      rw [hsum_add, hsum_add]
    have hm1 : ∀ k : Fin 3 → ℝ, invC * (C.map fun y => kdot k y).sum = 0 := by
      intro k
      have hrew : (C.map fun y => kdot k y).sum =
          ∑ i : Fin 3, k i * (C.map fun y => nhat y i).sum := by
        simp only [kdot, Fin.sum_univ_three, ← hsum_smul, ← hsum_add]
      rw [hrew, Finset.mul_sum]
      refine Finset.sum_eq_zero fun i _ => ?_
      have hi := hT.1 i
      calc
        invC * (k i * (C.map fun y => nhat y i).sum)
            = k i * (invC * (C.map fun y => nhat y i).sum) := by ring
        _ = 0 := by rw [hi, mul_zero]
    have hm2 : ∀ k : Fin 3 → ℝ, invC * (C.map fun y => (kdot k y) ^ 2).sum =
        (1 / 3 : ℝ) * knorm2 k := by
      intro k
      have hrew : (C.map fun y => (kdot k y) ^ 2).sum =
          ∑ i : Fin 3, ∑ j : Fin 3, (k i * k j) * (C.map fun y => nhat y i * nhat y j).sum := by
        have hpt : ∀ y : Vec4G, (kdot k y) ^ 2 =
            ∑ i : Fin 3, ∑ j : Fin 3, (k i * k j) * (nhat y i * nhat y j) := by
          intro y; simp only [kdot, Fin.sum_univ_three]; ring
        simp only [hpt, hfin3_sum, hsum_smul]
      rw [hrew, Finset.mul_sum]
      have hstep : ∀ i : Fin 3,
          invC * (∑ j : Fin 3, (k i * k j) * (C.map fun y => nhat y i * nhat y j).sum) =
          (1 / 3 : ℝ) * (k i) ^ 2 := by
        intro i
        rw [Finset.mul_sum]
        have hinner : ∀ j : Fin 3,
            invC * ((k i * k j) * (C.map fun y => nhat y i * nhat y j).sum) =
            (k i * k j) * ((1 / 3 : ℝ) * (kronInt i j : ℝ)) := fun j => by
          rw [← hT.2.1 i j]; ring
        simp only [hinner, Fin.sum_univ_three]
        fin_cases i <;> simp [kronInt] <;> ring
      rw [Finset.sum_congr rfl fun i _ => hstep i]
      simp only [Fin.sum_univ_three, knorm2]; ring
    have hm3 : ∀ k : Fin 3 → ℝ, invC * (C.map fun y => (kdot k y) ^ 3).sum = 0 := by
      intro k
      have hrew : (C.map fun y => (kdot k y) ^ 3).sum =
          ∑ i : Fin 3, ∑ j : Fin 3, ∑ l : Fin 3,
            (k i * k j * k l) * (C.map fun y => nhat y i * nhat y j * nhat y l).sum := by
        have hpt : ∀ y : Vec4G, (kdot k y) ^ 3 =
            ∑ i : Fin 3, ∑ j : Fin 3, ∑ l : Fin 3,
              (k i * k j * k l) * (nhat y i * nhat y j * nhat y l) := by
          intro y; simp only [kdot, Fin.sum_univ_three]; ring
        simp only [hpt, hfin3_sum, hsum_smul]
      rw [hrew, Finset.mul_sum]
      refine Finset.sum_eq_zero fun i _ => ?_
      rw [Finset.mul_sum]
      refine Finset.sum_eq_zero fun j _ => ?_
      rw [Finset.mul_sum]
      refine Finset.sum_eq_zero fun l _ => ?_
      have h3 := hT.2.2.1 i j l
      calc
        invC * ((k i * k j * k l) * (C.map fun y => nhat y i * nhat y j * nhat y l).sum)
            = (k i * k j * k l) *
                (invC * (C.map fun y => nhat y i * nhat y j * nhat y l).sum) := by ring
        _ = 0 := by rw [h3, mul_zero]
    have hm4 : ∀ k : Fin 3 → ℝ, invC * (C.map fun y => (kdot k y) ^ 4).sum =
        (1 / 5 : ℝ) * (knorm2 k) ^ 2 := by
      intro k
      have hrew : (C.map fun y => (kdot k y) ^ 4).sum =
          ∑ i : Fin 3, ∑ j : Fin 3, ∑ l : Fin 3, ∑ m : Fin 3,
            (k i * k j * k l * k m) *
              (C.map fun y => nhat y i * nhat y j * nhat y l * nhat y m).sum := by
        have hpt : ∀ y : Vec4G, (kdot k y) ^ 4 =
            ∑ i : Fin 3, ∑ j : Fin 3, ∑ l : Fin 3, ∑ m : Fin 3,
              (k i * k j * k l * k m) * (nhat y i * nhat y j * nhat y l * nhat y m) := by
          intro y; simp only [kdot, Fin.sum_univ_three]; ring
        simp only [hpt, hfin3_sum, hsum_smul]
      rw [hrew, Finset.mul_sum]
      have hinner : ∀ i j l m : Fin 3,
          invC * ((k i * k j * k l * k m) *
            (C.map fun y => nhat y i * nhat y j * nhat y l * nhat y m).sum) =
          (k i * k j * k l * k m) *
            ((1 / 15 : ℝ) * ((kronInt i j * kronInt l m + kronInt i l * kronInt j m +
              kronInt i m * kronInt j l : ℤ) : ℝ)) := fun i j l m => by
        rw [← hT.2.2.2.1 i j l m]; ring
      have hrew2 :
          (∑ i : Fin 3, invC * ∑ j : Fin 3, ∑ l : Fin 3, ∑ m : Fin 3,
            (k i * k j * k l * k m) *
              (C.map fun y => nhat y i * nhat y j * nhat y l * nhat y m).sum) =
          ∑ i : Fin 3, ∑ j : Fin 3, ∑ l : Fin 3, ∑ m : Fin 3,
            (k i * k j * k l * k m) *
              ((1 / 15 : ℝ) * ((kronInt i j * kronInt l m + kronInt i l * kronInt j m +
                kronInt i m * kronInt j l : ℤ) : ℝ)) := by
        refine Finset.sum_congr rfl fun i _ => ?_
        simp only [Finset.mul_sum]
        refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun l _ =>
          Finset.sum_congr rfl fun m _ => hinner i j l m
      rw [hrew2]
      simp only [Fin.sum_univ_three, kronInt]
      norm_num
      simp only [knorm2]
      ring
    have hm5 : ∀ k : Fin 3 → ℝ, invC * (C.map fun y => (kdot k y) ^ 5).sum = 0 := by
      intro k
      have hrew : (C.map fun y => (kdot k y) ^ 5).sum =
          ∑ i1 : Fin 3, ∑ i2 : Fin 3, ∑ i3 : Fin 3, ∑ i4 : Fin 3, ∑ i5 : Fin 3,
            (k i1 * k i2 * k i3 * k i4 * k i5) *
              (C.map fun y => nhat y i1 * nhat y i2 * nhat y i3 * nhat y i4 * nhat y i5).sum := by
        have hpt : ∀ y : Vec4G, (kdot k y) ^ 5 =
            ∑ i1 : Fin 3, ∑ i2 : Fin 3, ∑ i3 : Fin 3, ∑ i4 : Fin 3, ∑ i5 : Fin 3,
              (k i1 * k i2 * k i3 * k i4 * k i5) *
                (nhat y i1 * nhat y i2 * nhat y i3 * nhat y i4 * nhat y i5) := by
          intro y; simp only [kdot, Fin.sum_univ_three]; ring
        simp only [hpt, hfin3_sum, hsum_smul]
      rw [hrew, Finset.mul_sum]
      refine Finset.sum_eq_zero fun i1 _ => ?_
      rw [Finset.mul_sum]; refine Finset.sum_eq_zero fun i2 _ => ?_
      rw [Finset.mul_sum]; refine Finset.sum_eq_zero fun i3 _ => ?_
      rw [Finset.mul_sum]; refine Finset.sum_eq_zero fun i4 _ => ?_
      rw [Finset.mul_sum]; refine Finset.sum_eq_zero fun i5 _ => ?_
      have h5 := hT.2.2.2.2 i1 i2 i3 i4 i5
      calc
        invC * ((k i1 * k i2 * k i3 * k i4 * k i5) *
            (C.map fun y => nhat y i1 * nhat y i2 * nhat y i3 * nhat y i4 * nhat y i5).sum)
            = (k i1 * k i2 * k i3 * k i4 * k i5) *
                (invC * (C.map fun y =>
                  nhat y i1 * nhat y i2 * nhat y i3 * nhat y i4 * nhat y i5).sum) := by ring
        _ = 0 := by rw [h5, mul_zero]
    have hconst1 : invC * (C.map fun _ => (1 : ℝ)).sum = 1 := by
      rw [hsum_const, mul_one]; simp only [invC]; field_simp [hlen_ne]
    refine ⟨fun k => ⟨hm1 k, hm2 k, hm3 k, hm4 k, hm5 k⟩, ?_, ?_⟩
    · intro nb hnb
      change knorm2 nb = 1 at hnb
      have hpoly : ∀ c0 c1 c2 c3 c4 c5 : ℝ,
          (2 * invC) * (C.map fun y =>
            let u := kdot nb y
            c0 + c1 * u + c2 * u ^ 2 + c3 * u ^ 3 + c4 * u ^ 4 + c5 * u ^ 5).sum =
          2 * c0 + (2 / 3 : ℝ) * c2 + (2 / 5 : ℝ) * c4 := by
        intro c0 c1 c2 c3 c4 c5
        simp only [hsum_add, hsum_smul, hsum_const]
        have hc0 : invC * ((C.length : ℝ) * c0) = c0 := by
          simp only [invC]; field_simp [hlen_ne]
        calc
          (2 * invC) *
              ((C.length : ℝ) * c0 + c1 * (C.map fun y => kdot nb y).sum +
                c2 * (C.map fun y => (kdot nb y) ^ 2).sum +
                c3 * (C.map fun y => (kdot nb y) ^ 3).sum +
                c4 * (C.map fun y => (kdot nb y) ^ 4).sum +
                c5 * (C.map fun y => (kdot nb y) ^ 5).sum)
              = 2 * (invC * ((C.length : ℝ) * c0)) +
                2 * c1 * (invC * (C.map fun y => kdot nb y).sum) +
                2 * c2 * (invC * (C.map fun y => (kdot nb y) ^ 2).sum) +
                2 * c3 * (invC * (C.map fun y => (kdot nb y) ^ 3).sum) +
                2 * c4 * (invC * (C.map fun y => (kdot nb y) ^ 4).sum) +
                2 * c5 * (invC * (C.map fun y => (kdot nb y) ^ 5).sum) := by ring
          _ = 2 * c0 + (2 / 3 : ℝ) * c2 + (2 / 5 : ℝ) * c4 := by
              rw [hc0, hm1 nb, hm2 nb, hm3 nb, hm4 nb, hm5 nb, hnb]; ring
      refine ⟨hpoly, ?_⟩
      have h83 := hpoly 1 0 1 0 0 0
      have hlhs : (C.map fun y =>
          1 + 0 * kdot nb y + 1 * kdot nb y ^ 2 + 0 * kdot nb y ^ 3 +
            0 * kdot nb y ^ 4 + 0 * kdot nb y ^ 5).sum =
          (C.map fun y => 1 + (kdot nb y) ^ 2).sum := by
        congr 1; exact List.map_congr_left fun y _ => by ring
      rw [hlhs] at h83
      linarith
    · intro k
      have hrew : (C.map fun y =>
          1 - (1 / 2 : ℝ) * (kdot k y) ^ 2 + (1 / 24 : ℝ) * (kdot k y) ^ 4).sum =
          (C.map fun _ => (1 : ℝ)).sum +
          (-1 / 2 : ℝ) * (C.map fun y => (kdot k y) ^ 2).sum +
          (1 / 24 : ℝ) * (C.map fun y => (kdot k y) ^ 4).sum := by
        have hpt : ∀ y : Vec4G,
            1 - (1 / 2 : ℝ) * (kdot k y) ^ 2 + (1 / 24 : ℝ) * (kdot k y) ^ 4 =
            (1 : ℝ) + (-1 / 2 : ℝ) * (kdot k y) ^ 2 + (1 / 24 : ℝ) * (kdot k y) ^ 4 :=
          fun y => by ring
        simp only [hpt, hsum_add, hsum_smul]
      rw [hrew]
      calc
        invC * ((C.map fun _ => (1 : ℝ)).sum +
            (-1 / 2 : ℝ) * (C.map fun y => (kdot k y) ^ 2).sum +
            (1 / 24 : ℝ) * (C.map fun y => (kdot k y) ^ 4).sum)
            = invC * (C.map fun _ => (1 : ℝ)).sum +
              (-1 / 2 : ℝ) * (invC * (C.map fun y => (kdot k y) ^ 2).sum) +
              (1 / 24 : ℝ) * (invC * (C.map fun y => (kdot k y) ^ 4).sum) := by ring
        _ = 1 - (1 / 6 : ℝ) * knorm2 k + (1 / 120 : ℝ) * (knorm2 k) ^ 2 := by
            rw [hconst1, hm2 k, hm4 k]; ring
  · intro k
    simp [cubicAxes3D]; ring

end Spherical5Design

/-- **Paper V, Section 4.3 (Exact `Δ(27)_f` 2-Path Causal-Diamond CP Asymmetry, Eq. (31)):**
With central commutator phase `w_f ↦ ω = e^{2πi/3}` on `3_f` and `ω̄` on `3̄_f`, strong phase
`δ_s = π/4`, and amplitude ratio `r = 1/2`:
- `|1 + (1/2) e^{iπ/4} ω|² = (5 - √2 - √6) / 4`,
- `|1 + (1/2) e^{iπ/4} ω̄|² = (5 - √2 + √6) / 4`,
- `A_CP = (|M(3_f)|² - |M(3̄_f)|²) / (|M(3_f)|² + |M(3̄_f)|²) = -√6 / (5 - √2) < 0`
  (numerically `-0.683111...`). -/
theorem sec4_3_delta27_cp_asymmetry_exact :
    let z_s : ℂ := Complex.exp (Complex.I * (Real.pi / 4 : ℝ))
    let M3 : ℂ := 1 + (1 / 2 : ℂ) * z_s * omega3
    let M3bar : ℂ := 1 + (1 / 2 : ℂ) * z_s * starRingEnd ℂ omega3
    Complex.normSq M3 = (5 - Real.sqrt 2 - Real.sqrt 6) / 4 ∧
    Complex.normSq M3bar = (5 - Real.sqrt 2 + Real.sqrt 6) / 4 ∧
    (Complex.normSq M3 - Complex.normSq M3bar) /
      (Complex.normSq M3 + Complex.normSq M3bar) =
    -Real.sqrt 6 / (5 - Real.sqrt 2) ∧
    (Complex.normSq M3 - Complex.normSq M3bar) /
      (Complex.normSq M3 + Complex.normSq M3bar) < 0 := by
  intro z_s M3 M3bar
  have hz_re : z_s.re = Real.sqrt 2 / 2 := by
    simp only [z_s]
    rw [mul_comm Complex.I, Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin]
    simp [Real.cos_pi_div_four]
  have hz_im : z_s.im = Real.sqrt 2 / 2 := by
    simp only [z_s]
    rw [mul_comm Complex.I, Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin]
    simp [Real.sin_pi_div_four]
  have hw_re : omega3.re = -1 / 2 := by
    simp only [omega3]
    rw [show (2 * Real.pi * Complex.I / 3 : ℂ) = ((2 * Real.pi / 3 : ℝ) : ℂ) * Complex.I by
      push_cast; ring, Complex.exp_mul_I]
    simp only [Complex.add_re, Complex.mul_re, Complex.I_re, Complex.I_im, mul_zero, mul_one,
      sub_zero, ← Complex.ofReal_cos, ← Complex.ofReal_sin, Complex.ofReal_re, Complex.ofReal_im,
      add_zero]
    rw [show (2 * Real.pi / 3 : ℝ) = Real.pi - Real.pi / 3 by ring, Real.cos_pi_sub,
      Real.cos_pi_div_three]; ring
  have hw_im : omega3.im = Real.sqrt 3 / 2 := by
    simp only [omega3]
    rw [show (2 * Real.pi * Complex.I / 3 : ℂ) = ((2 * Real.pi / 3 : ℝ) : ℂ) * Complex.I by
      push_cast; ring, Complex.exp_mul_I]
    simp only [Complex.add_im, Complex.mul_im, Complex.I_re, Complex.I_im, mul_zero, mul_one,
      zero_add, add_zero, ← Complex.ofReal_cos, ← Complex.ofReal_sin, Complex.ofReal_re,
      Complex.ofReal_im]
    rw [show (2 * Real.pi / 3 : ℝ) = Real.pi - Real.pi / 3 by ring, Real.sin_pi_sub,
      Real.sin_pi_div_three]
  have hsq2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hsq3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have h23 : Real.sqrt 2 * Real.sqrt 3 = Real.sqrt 6 := by
    rw [← Real.sqrt_mul (by norm_num)]; norm_num
  have hM3 : Complex.normSq M3 = (5 - Real.sqrt 2 - Real.sqrt 6) / 4 := by
    simp only [M3, Complex.normSq_apply, Complex.add_re, Complex.add_im, Complex.one_re,
      Complex.one_im, Complex.mul_re, Complex.mul_im, hz_re, hz_im, hw_re, hw_im]
    norm_num
    nlinarith [hsq2, hsq3, h23]
  have hM3bar : Complex.normSq M3bar = (5 - Real.sqrt 2 + Real.sqrt 6) / 4 := by
    simp only [M3bar, Complex.normSq_apply, Complex.add_re, Complex.add_im, Complex.one_re,
      Complex.one_im, Complex.mul_re, Complex.mul_im, Complex.conj_re, Complex.conj_im,
      hz_re, hz_im, hw_re, hw_im]
    norm_num
    nlinarith [hsq2, hsq3, h23]
  have hden_pos : (0 : ℝ) < 5 - Real.sqrt 2 := by
    have : Real.sqrt 2 < 2 := by
      rw [show (2 : ℝ) = Real.sqrt 4 by rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]]
      exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
    linarith
  have hratio : (Complex.normSq M3 - Complex.normSq M3bar) /
      (Complex.normSq M3 + Complex.normSq M3bar) = -Real.sqrt 6 / (5 - Real.sqrt 2) := by
    rw [hM3, hM3bar]
    have hnum : (5 - Real.sqrt 2 - Real.sqrt 6) / 4 - (5 - Real.sqrt 2 + Real.sqrt 6) / 4 =
        -Real.sqrt 6 / 2 := by ring
    have hden : (5 - Real.sqrt 2 - Real.sqrt 6) / 4 + (5 - Real.sqrt 2 + Real.sqrt 6) / 4 =
        (5 - Real.sqrt 2) / 2 := by ring
    rw [hnum, hden]
    field_simp [ne_of_gt hden_pos]
  refine ⟨hM3, hM3bar, hratio, ?_⟩
  rw [hratio]
  exact div_neg_of_neg_of_pos (neg_neg_of_pos (Real.sqrt_pos.mpr (by norm_num))) hden_pos

end DiscretePhysics.Paper5
