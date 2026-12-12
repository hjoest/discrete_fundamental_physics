module

public import DiscretePhysics.Paper6
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds

/-!
# Paper VII: Non-Perturbative Gauge--Higgs--Fermion Dynamics, Aperiodic Brickwork Quantum Walks, Two-Loop Flavon--Higgs Running, and Bound-State QCD on `(P, G⋆, Z, ≺_Z)`

This module formalizes the mathematical theorems, algebraic identities, and analytical bounds of
Paper VII (`docs/paper7.tex`):

* **Section 1 — Aperiodic Brickwork Unitary QCA (Def. 2.1; Thm. 2.2):**
  - Block-matrix representation on `V × Fin d` of local two-vertex covariant gates
    `W_e(θ; U) = [[cos θ · I, -i sin θ · Uᴴ], [-i sin θ · U, cos θ · I]]`,
  - Exact unitarity `W_e(θ)ᴴ W_e(θ) = I`, `W_e(θ) W_e(θ)ᴴ = I`,
  - Exact commutativity `[W_e(θ), W_{e'}(θ)] = 0` for disjoint edges,
  - Exact local gauge equivariance `G_g W_e(θ; U) G_gᴴ = W_e(θ; g_v U g_uᴴ)`, lifted to every
    matching layer `U_c(θ)` and full ordered brickwork product `U_bw(θ; U) = ∏_c U_c(θ)`.
* **Section 2 — Local `d > 1` Fermionic Swap-Sign Algebra from `Z(2I)` (Thm. 2.3):**
  - Abstract Majorana + central `Z(2I)` link parity algebra (`V_v² = 1`, `E_{uv}² = 1`,
    `E_{uv} = -E_{vu}`, `E_{uv} V_u = -V_u E_{uv}`, `E_{uv} E_{vw} = -E_{vw} E_{uv}`,
    disjoint commutativity, and `c_u† c_v + c_v† c_u = (i/2)(V_u - V_v) E_{uv}`),
  - Concrete `16 × 16` `4`-site plaquette Fock space: exact CAR `{c_u, c_v†} = δ_{uv} I`,
    `{c_u, c_v} = 0`, `H_e³ = H_e`, unitary fermionic swap gate `W_e^{(F)}(θ)`, exact `-1`
    two-fermion plaquette braiding phase `U_braid |0, 2⟩ = -|0, 2⟩`, and Pauli exclusion.
* **Section 3 — Dynamical Radiative Radial Symmetry Breaking on `2I` (Thm. 2.4):**
  - Exact one-loop discrete effective potential `V_eff(r)` on any finite Brillouin zone
    `K²(k) > 0`, exact origin curvature `V_eff''(0) = m_0² - m_{0,c}²` with
    `m_{0,c}² = (3 y_t² - (3/4) g_2² - (3/8)(g_2² + g_Y²) - 3 λ) · (1/V) ∑ 1/√K²(k)`,
  - Standard Model top dominance (`3 y_t² > (9/8) g_2² + (3/8) g_Y² + 3 λ`),
  - Global existence of a strictly negative symmetry-breaking minimum `v_H > 0` whenever
    `λ > 0` and `0 < m_0² < m_{0,c}²`.
* **Section 4 — Finite-Group Spectral-Gap Crossover & Migdal--Kadanoff RG (Thm. 2.5):**
  - Exact `2I` unitary `5`-design Taylor moment match of `c_1^{2I}(β)` and `c_F^{2I}(β)`
    through order `β^{10}` (`n ≤ 10`),
  - Exact exponential freezing asymptotics `exp(β ΔE_min) (1 - u_H(β)) → |S_min| ΔE_min`
    for every finite subgroup `H` with trace gap `ΔE_min > 0`, strictly outpacing continuous
    algebraic decay `(N² - 1)/(2 β)`,
  - Concrete `2I` gap `ΔE_min(2I) = 1 - φ/2 ∈ (0.19098, 0.19099)` and channel-melting scale
    separation `β_ch(4) < 1 < ΔE_min(2I)^{-1} < β_tot`.
* **Section 5 — Radiative Strong-CP Protection & Axiom 1.2 Hilbert--Schmidt Yukawa Ratio
  (Thm. 3.1; Prop. 3.2):**
  - Exact one-loop vanishing `Δθ̄_QCD^{(1)} = Im Tr(δY_u Y_u⁻¹ + δY_d Y_d⁻¹) = 0` for all
    invertible Hermitian `3 × 3` Yukawa matrices,
  - Exact two-loop vanishing `Im Tr(Y_u^p Y_d^q) = 0` for all `n × n` Hermitian matrices and
    all `p, q : ℕ`, plus concrete two-loop soft-CP 2HDM bound `< 1.3 × 10^{-11} < 10^{-10}`,
  - Exact Proposition 3.2 `R[Σ(216 × 3)]` Hilbert--Schmidt Yukawa ratio `1 / √2` (per-left-block
    RMS) vs. `1` (singular-value and full-`R[G_*]` normalizations).
* **Section 6 — Exact `Σ(216 × 3)` Wilson Area Law, Casimir Hierarchy, Connes Projection, & `2I` `g_A`
  (Thm. 3.3; Exps. 5--6):**
  - Exact Peter--Weyl Wilson area law `u_R^{RT} = exp(-σ_R RT)` (`σ_R > 0` for `R ≠ 1`, `σ_1 = 0`),
  - Exact `Σ(216 × 3)` minimal-shell `S_min` (`z = √3 e^{i π/18}`) Casimir hierarchy
    `0 = C_2(1) < C_2(3) < 3/4 = C_2(8) < C_2(6) < 21/20 = C_2(10)`,
  - Exact Connes subalgebra `48`-fermion Dynkin unification `(T_3, T_2, T_1^{GUT}) = (6, 6, 6)`
    and `4 × 4` Euclidean chiral Dirac hopping traces (`-4, +4, -4`),
  - Exact relativistic `2I`-shell Melosh--Wigner nucleon axial charge `g_A` strictly bracketing
    `1.2754` between Shell 1 (`12_a`) and Shell 2 (`20_a`).
-/

@[expose] public section

namespace DiscretePhysics.Paper7

open Complex
open scoped Matrix

/-!
## Section 1: Aperiodic Brickwork Unitary QCA
(Definition 2.1; Theorem 2.2)
-/

/-- Assemble a `V × Fin d` matrix from `V × V`-indexed `d × d` blocks. -/
def blockMat {V : Type*} {d : ℕ} (B : V → V → Matrix (Fin d) (Fin d) ℂ) :
    Matrix (V × Fin d) (V × Fin d) ℂ :=
  Matrix.of fun p q => B p.1 q.1 p.2 q.2

lemma blockMat_mul {V : Type*} [Fintype V] {d : ℕ}
    (A B : V → V → Matrix (Fin d) (Fin d) ℂ) :
    blockMat A * blockMat B = blockMat (fun x y => ∑ w : V, A x w * B w y) := by
  ext ⟨x, a⟩ ⟨y, b⟩
  simp only [blockMat, Matrix.mul_apply, Matrix.of_apply, Matrix.sum_apply, Fintype.sum_prod_type]

lemma blockMat_conjTranspose {V : Type*} {d : ℕ}
    (A : V → V → Matrix (Fin d) (Fin d) ℂ) :
    (blockMat A)ᴴ = blockMat (fun x y => (A y x)ᴴ) := by
  ext ⟨x, a⟩ ⟨y, b⟩
  simp only [blockMat, Matrix.conjTranspose_apply, Matrix.of_apply]

lemma blockMat_one {V : Type*} [DecidableEq V] {d : ℕ} :
    blockMat (fun x y : V => if x = y then (1 : Matrix (Fin d) (Fin d) ℂ) else 0) = 1 := by
  ext ⟨x, a⟩ ⟨y, b⟩
  by_cases h : x = y
  · subst h; simp [blockMat, Matrix.one_apply]
  · simp [blockMat, h]

/-- Block entries of the local two-vertex covariant brickwork gate `W_{(u, v)}(θ; U)` (Eq. 3). -/
noncomputable def edgeBlock {V : Type*} [DecidableEq V] {d : ℕ}
    (u v : V) (θ : ℝ) (U : Matrix (Fin d) (Fin d) ℂ) (x y : V) :
    Matrix (Fin d) (Fin d) ℂ :=
  if x = u ∧ y = u then (Real.cos θ : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)
  else if x = u ∧ y = v then (-Complex.I * (Real.sin θ : ℂ)) • Uᴴ
  else if x = v ∧ y = u then (-Complex.I * (Real.sin θ : ℂ)) • U
  else if x = v ∧ y = v then (Real.cos θ : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)
  else if x = y then 1 else 0

/-- Full-graph local two-vertex covariant gate `W_{(u, v)}(θ; U)` on `V × Fin d`. -/
noncomputable def graphEdgeGate {V : Type*} [DecidableEq V] {d : ℕ}
    (u v : V) (θ : ℝ) (U : Matrix (Fin d) (Fin d) ℂ) :
    Matrix (V × Fin d) (V × Fin d) ℂ :=
  blockMat (edgeBlock u v θ U)

/-- Local vertex gauge transformation `(G_g ψ)_x = g_x ψ_x` on `V × Fin d`. -/
def graphGaugeOp {V : Type*} [DecidableEq V] {d : ℕ}
    (g : V → Matrix (Fin d) (Fin d) ℂ) :
    Matrix (V × Fin d) (V × Fin d) ℂ :=
  blockMat (fun x y => if x = y then g x else 0)

/-- Single color-layer brickwork operator `U_c(θ) = ∏_{e ∈ E_c} W_e(θ)` on `V × Fin d`. -/
noncomputable def brickworkLayer {V : Type*} [Fintype V] [DecidableEq V] {d : ℕ}
    (θ : ℝ) (U : V → V → Matrix (Fin d) (Fin d) ℂ) (edges : List (V × V)) :
    Matrix (V × Fin d) (V × Fin d) ℂ :=
  (edges.map fun e => graphEdgeGate e.1 e.2 θ (U e.1 e.2)).prod

/-- Full ordered edge-colored brickwork operator `U_bw(θ; U) = ∏_c U_c(θ)` on `V × Fin d`. -/
noncomputable def brickworkFull {V : Type*} [Fintype V] [DecidableEq V] {d : ℕ}
    (θ : ℝ) (U : V → V → Matrix (Fin d) (Fin d) ℂ) (layers : List (List (V × V))) :
    Matrix (V × Fin d) (V × Fin d) ℂ :=
  (layers.map fun E_c => brickworkLayer θ U E_c).prod

/-- Helper: conjugate transpose of `edgeBlock u v θ U` flips `-i sin θ` to `+i sin θ`. -/
lemma edgeBlock_conjTranspose {V : Type*} [DecidableEq V] {d : ℕ}
    (u v : V) (huv : u ≠ v) (θ : ℝ) (U : Matrix (Fin d) (Fin d) ℂ) (x y : V) :
    (edgeBlock u v θ U y x)ᴴ =
      if x = u ∧ y = u then (Real.cos θ : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)
      else if x = u ∧ y = v then (Complex.I * (Real.sin θ : ℂ)) • Uᴴ
      else if x = v ∧ y = u then (Complex.I * (Real.sin θ : ℂ)) • U
      else if x = v ∧ y = v then (Real.cos θ : ℂ) • (1 : Matrix (Fin d) (Fin d) ℂ)
      else if x = y then 1 else 0 := by
  have hvu : v ≠ u := huv.symm
  have hsc1 : star (Real.cos θ : ℂ) = (Real.cos θ : ℂ) := by
    rw [Complex.star_def, Complex.conj_ofReal]
  have hsc2 : star (-Complex.I * (Real.sin θ : ℂ)) = Complex.I * (Real.sin θ : ℂ) := by
    simp only [star_mul', star_neg, Complex.star_def, Complex.conj_I, Complex.conj_ofReal]; ring
  by_cases hxu : x = u
  · by_cases hyu : y = u
    · simp only [edgeBlock, hxu, hyu, and_self, ↓reduceIte, Matrix.conjTranspose_smul,
        Matrix.conjTranspose_one, hsc1]
    · by_cases hyv : y = v
      · simp only [edgeBlock, hxu, hyv, huv, hvu, and_self, and_false, false_and, ↓reduceIte,
          Matrix.conjTranspose_smul, hsc2]
      · simp only [edgeBlock, hxu, hyu, hyv, huv, Ne.symm hyu, and_self, and_false, false_and,
          ↓reduceIte, Matrix.conjTranspose_zero]
  · by_cases hxv : x = v
    · by_cases hyu : y = u
      · simp only [edgeBlock, hxv, hyu, huv, hvu, and_self, and_false, false_and, ↓reduceIte,
          Matrix.conjTranspose_smul, Matrix.conjTranspose_conjTranspose, hsc2]
      · by_cases hyv : y = v
        · simp only [edgeBlock, hxv, hyv, hvu, and_self, and_false, false_and,
            ↓reduceIte, Matrix.conjTranspose_smul, Matrix.conjTranspose_one, hsc1]
        · simp only [edgeBlock, hxv, hyu, hyv, hvu, Ne.symm hyv, and_self, and_false,
            false_and, ↓reduceIte, Matrix.conjTranspose_zero]
    · by_cases hxy : x = y
      · simp only [edgeBlock, hxy, hxy ▸ hxu, hxy ▸ hxv, and_false, ↓reduceIte,
          Matrix.conjTranspose_one]
      · simp only [edgeBlock, hxu, hxv, hxy, Ne.symm hxy, and_false, false_and, ↓reduceIte,
          Matrix.conjTranspose_zero]

/-- Helper: `graphEdgeGate u v θ U` is strictly unitary whenever `u ≠ v` and `U` is unitary. -/
lemma graphEdgeGate_unitary {V : Type*} [Fintype V] [DecidableEq V] {d : ℕ}
    (u v : V) (huv : u ≠ v) (θ : ℝ) (U : Matrix (Fin d) (Fin d) ℂ)
    (hU1 : Uᴴ * U = 1) (hU2 : U * Uᴴ = 1) :
    (graphEdgeGate u v θ U)ᴴ * graphEdgeGate u v θ U = 1 ∧
    graphEdgeGate u v θ U * (graphEdgeGate u v θ U)ᴴ = 1 := by
  have hvu : v ≠ u := huv.symm
  have hcs : ((Real.cos θ : ℂ) * (Real.cos θ : ℂ) +
      (Complex.I * (Real.sin θ : ℂ)) * (-Complex.I * (Real.sin θ : ℂ))) = 1 := by
    have h := Real.cos_sq_add_sin_sq θ
    have hc : ((Real.cos θ : ℂ) ^ 2 + (Real.sin θ : ℂ) ^ 2) = 1 := by exact_mod_cast h
    have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
    linear_combination hc - (Real.sin θ : ℂ) ^ 2 * hI2
  have hcs' : ((Real.cos θ : ℂ) * (Real.cos θ : ℂ) +
      (-Complex.I * (Real.sin θ : ℂ)) * (Complex.I * (Real.sin θ : ℂ))) = 1 := by
    linear_combination hcs
  have hcancel : (Real.cos θ : ℂ) * (-Complex.I * (Real.sin θ : ℂ)) +
      (Complex.I * (Real.sin θ : ℂ)) * (Real.cos θ : ℂ) = 0 := by ring
  have hcancel' : (Real.cos θ : ℂ) * (Complex.I * (Real.sin θ : ℂ)) +
      (-Complex.I * (Real.sin θ : ℂ)) * (Real.cos θ : ℂ) = 0 := by ring
  have hsum2 : ∀ (f : V → Matrix (Fin d) (Fin d) ℂ),
      (∀ w, w ≠ u → w ≠ v → f w = 0) → ∑ w : V, f w = f u + f v := by
    intro f h0
    rw [← Finset.sum_subset (Finset.subset_univ ({u, v} : Finset V))]
    · rw [Finset.sum_pair huv]
    · intro w _ hw
      simp only [Finset.mem_insert, Finset.mem_singleton, not_or] at hw
      exact h0 w hw.1 hw.2
  constructor
  · rw [graphEdgeGate, blockMat_conjTranspose, blockMat_mul, ← blockMat_one]
    congr 1; funext x y
    simp only [edgeBlock_conjTranspose u v huv]
    by_cases hxu : x = u
    · rw [hsum2 _ (fun w hwu hwv => by
        simp only [hxu, hwu, hwv, huv, Ne.symm hwu, and_false, ↓reduceIte, zero_mul])]
      by_cases hyu : y = u
      · simp only [edgeBlock, hxu, hyu, huv, hvu, and_self, and_false, false_and, ↓reduceIte,
          Matrix.smul_mul, Matrix.mul_smul, one_mul, hU1, smul_smul, ← add_smul]
        rw [show (Real.cos θ : ℂ) * (Real.cos θ : ℂ) +
            (-Complex.I * (Real.sin θ : ℂ)) * (Complex.I * (Real.sin θ : ℂ)) = 1 by
          linear_combination hcs, one_smul]
      · by_cases hyv : y = v
        · simp only [edgeBlock, hxu, hyv, huv, hvu, and_self, and_false, false_and, ↓reduceIte,
            Matrix.smul_mul, Matrix.mul_smul, one_mul, mul_one, smul_smul, ← add_smul]
          rw [show (-Complex.I * (Real.sin θ : ℂ)) * (Real.cos θ : ℂ) +
              (Real.cos θ : ℂ) * (Complex.I * (Real.sin θ : ℂ)) = 0 by ring, zero_smul]
        · simp only [edgeBlock, hxu, hyu, hyv, huv, hvu, Ne.symm hyu, Ne.symm hyv, and_self,
            and_false, ↓reduceIte, mul_zero, add_zero]
    · by_cases hxv : x = v
      · rw [hsum2 _ (fun w hwu hwv => by
          simp only [hxv, hwu, hwv, hvu, Ne.symm hwv, and_false, ↓reduceIte, zero_mul])]
        by_cases hyu : y = u
        · simp only [edgeBlock, hxv, hyu, huv, hvu, and_self, and_false, false_and, ↓reduceIte,
            Matrix.smul_mul, Matrix.mul_smul, one_mul, mul_one, smul_smul, ← add_smul]
          rw [show (Real.cos θ : ℂ) * (Complex.I * (Real.sin θ : ℂ)) +
              (-Complex.I * (Real.sin θ : ℂ)) * (Real.cos θ : ℂ) = 0 by ring, zero_smul]
        · by_cases hyv : y = v
          · simp only [edgeBlock, hxv, hyv, huv, hvu, and_self, and_false, false_and,
              ↓reduceIte, Matrix.smul_mul, Matrix.mul_smul, one_mul, hU2, smul_smul, ← add_smul]
            rw [show (-Complex.I * (Real.sin θ : ℂ)) * (Complex.I * (Real.sin θ : ℂ)) +
                (Real.cos θ : ℂ) * (Real.cos θ : ℂ) = 1 by linear_combination hcs, one_smul]
          · simp only [edgeBlock, hxv, hyu, hyv, huv, hvu, Ne.symm hyu, Ne.symm hyv, and_self,
              and_false, false_and, ↓reduceIte, mul_zero, add_zero]
      · rw [Finset.sum_eq_single x]
        · by_cases hxy : x = y
          · simp only [edgeBlock, hxy, hxy ▸ hxu, hxy ▸ hxv, and_false, ↓reduceIte, one_mul]
          · simp only [edgeBlock, hxu, hxv, hxy, and_false, false_and, ↓reduceIte, one_mul]
        · intro w _ hwx
          simp only [hxu, hxv, Ne.symm hwx, false_and, ↓reduceIte, zero_mul]
        · intro hx; exact (hx (Finset.mem_univ x)).elim
  · rw [graphEdgeGate, blockMat_conjTranspose, blockMat_mul, ← blockMat_one]
    congr 1; funext x y
    simp only [edgeBlock_conjTranspose u v huv]
    by_cases hxu : x = u
    · rw [hsum2 _ (fun w hwu hwv => by
        simp only [edgeBlock, hxu, hwu, hwv, huv, Ne.symm hwu, and_false, false_and, ↓reduceIte,
          zero_mul])]
      by_cases hyu : y = u
      · simp only [edgeBlock, hxu, hyu, huv, hvu, and_self, and_false, false_and, ↓reduceIte,
          Matrix.smul_mul, Matrix.mul_smul, one_mul, hU1, smul_smul, ← add_smul]
        rw [show (Real.cos θ : ℂ) * (Real.cos θ : ℂ) +
            (Complex.I * (Real.sin θ : ℂ)) * (-Complex.I * (Real.sin θ : ℂ)) = 1 by
          linear_combination hcs, one_smul]
      · by_cases hyv : y = v
        · simp only [edgeBlock, hxu, hyv, huv, hvu, and_self, and_false, false_and, ↓reduceIte,
            Matrix.smul_mul, Matrix.mul_smul, one_mul, mul_one, smul_smul, ← add_smul]
          rw [show (Complex.I * (Real.sin θ : ℂ)) * (Real.cos θ : ℂ) +
              (Real.cos θ : ℂ) * (-Complex.I * (Real.sin θ : ℂ)) = 0 by ring, zero_smul]
        · simp only [edgeBlock, hxu, hyu, hyv, huv, hvu, Ne.symm hyu, Ne.symm hyv, and_self,
            and_false, ↓reduceIte, mul_zero, add_zero]
    · by_cases hxv : x = v
      · rw [hsum2 _ (fun w hwu hwv => by
          simp only [edgeBlock, hxv, hwu, hwv, hvu, Ne.symm hwv, and_false, false_and,
            ↓reduceIte, zero_mul])]
        by_cases hyu : y = u
        · simp only [edgeBlock, hxv, hyu, huv, hvu, and_self, and_false, false_and, ↓reduceIte,
            Matrix.smul_mul, Matrix.mul_smul, one_mul, mul_one, smul_smul, ← add_smul]
          rw [show (Real.cos θ : ℂ) * (-Complex.I * (Real.sin θ : ℂ)) +
              (Complex.I * (Real.sin θ : ℂ)) * (Real.cos θ : ℂ) = 0 by ring, zero_smul]
        · by_cases hyv : y = v
          · simp only [edgeBlock, hxv, hyv, huv, hvu, and_self, and_false, false_and,
              ↓reduceIte, Matrix.smul_mul, Matrix.mul_smul, one_mul, hU2, smul_smul, ← add_smul]
            rw [show (Complex.I * (Real.sin θ : ℂ)) * (-Complex.I * (Real.sin θ : ℂ)) +
                (Real.cos θ : ℂ) * (Real.cos θ : ℂ) = 1 by linear_combination hcs, one_smul]
          · simp only [edgeBlock, hxv, hyu, hyv, huv, hvu, Ne.symm hyu, Ne.symm hyv, and_self,
              and_false, false_and, ↓reduceIte, mul_zero, add_zero]
      · rw [Finset.sum_eq_single x]
        · by_cases hxy : x = y
          · simp only [edgeBlock, hxy, hxy ▸ hxu, hxy ▸ hxv, and_false, ↓reduceIte, one_mul]
          · simp only [edgeBlock, hxu, hxv, hxy, and_false, false_and, ↓reduceIte, one_mul]
        · intro w _ hwx
          simp only [edgeBlock, hxu, hxv, Ne.symm hwx, false_and, ↓reduceIte, zero_mul]
        · intro hx; exact (hx (Finset.mem_univ x)).elim

/-- Helper: local gates on vertex-disjoint edges commute identically. -/
lemma graphEdgeGate_comm_disjoint {V : Type*} [Fintype V] [DecidableEq V] {d : ℕ}
    (u₁ v₁ u₂ v₂ : V) (h12 : u₁ ≠ u₂ ∧ u₁ ≠ v₂ ∧ v₁ ≠ u₂ ∧ v₁ ≠ v₂)
    (θ₁ θ₂ : ℝ) (U₁ U₂ : Matrix (Fin d) (Fin d) ℂ) :
    graphEdgeGate u₁ v₁ θ₁ U₁ * graphEdgeGate u₂ v₂ θ₂ U₂ =
    graphEdgeGate u₂ v₂ θ₂ U₂ * graphEdgeGate u₁ v₁ θ₁ U₁ := by
  rcases h12 with ⟨h1, h2, h3, h4⟩
  rw [graphEdgeGate, graphEdgeGate, blockMat_mul, blockMat_mul]
  congr 1; funext x y
  by_cases hx1 : x = u₁ ∨ x = v₁
  · have hxn2 : x ≠ u₂ ∧ x ≠ v₂ := by rcases hx1 with rfl | rfl <;> exact ⟨by assumption, by assumption⟩
    -- On LHS, only w = y contributes if y ∉ {u₂, v₂}, wait: even simpler, on RHS only w = x contributes!
    have hrhs : ∑ w : V, edgeBlock u₂ v₂ θ₂ U₂ x w * edgeBlock u₁ v₁ θ₁ U₁ w y =
        edgeBlock u₁ v₁ θ₁ U₁ x y := by
      rw [Finset.sum_eq_single x]
      · simp [edgeBlock, hxn2.1, hxn2.2]
      · intro w _ hwx; simp [edgeBlock, hxn2.1, hxn2.2, Ne.symm hwx]
      · intro hx; exact (hx (Finset.mem_univ x)).elim
    rw [hrhs]
    by_cases hy2 : y = u₂ ∨ y = v₂
    · have hyn1 : y ≠ u₁ ∧ y ≠ v₁ := by
        rcases hy2 with rfl | rfl <;> exact ⟨Ne.symm (by assumption), Ne.symm (by assumption)⟩
      have hlhs0 : ∑ w : V, edgeBlock u₁ v₁ θ₁ U₁ x w * edgeBlock u₂ v₂ θ₂ U₂ w y = 0 := by
        refine Finset.sum_eq_zero fun w _ => ?_
        by_cases hw1 : w = u₁ ∨ w = v₁
        · have hwn2 : w ≠ u₂ ∧ w ≠ v₂ := by
            rcases hw1 with rfl | rfl <;> exact ⟨by assumption, by assumption⟩
          have hwy : w ≠ y := by rcases hy2 with rfl | rfl <;> [exact hwn2.1; exact hwn2.2]
          simp [edgeBlock, hwn2.1, hwn2.2, hwy]
        · push Not at hw1
          have hxw : x ≠ w := by rcases hx1 with rfl | rfl <;> [exact Ne.symm hw1.1; exact Ne.symm hw1.2]
          simp [edgeBlock, hw1.1, hw1.2, hxw]
      rw [hlhs0]
      have hxy : x ≠ y := by rcases hx1 with rfl | rfl <;> [exact Ne.symm hyn1.1; exact Ne.symm hyn1.2]
      simp [edgeBlock, hyn1.1, hyn1.2, hxy]
    · push Not at hy2
      rw [Finset.sum_eq_single y]
      · simp [edgeBlock, hy2.1, hy2.2]
      · intro w _ hwy; simp [edgeBlock, hy2.1, hy2.2, hwy]
      · intro hy; exact (hy (Finset.mem_univ y)).elim
  · push Not at hx1
    have hlhs : ∑ w : V, edgeBlock u₁ v₁ θ₁ U₁ x w * edgeBlock u₂ v₂ θ₂ U₂ w y =
        edgeBlock u₂ v₂ θ₂ U₂ x y := by
      rw [Finset.sum_eq_single x]
      · simp [edgeBlock, hx1.1, hx1.2]
      · intro w _ hwx; simp [edgeBlock, hx1.1, hx1.2, Ne.symm hwx]
      · intro hx; exact (hx (Finset.mem_univ x)).elim
    rw [hlhs]
    by_cases hy1 : y = u₁ ∨ y = v₁
    · have hyn2 : y ≠ u₂ ∧ y ≠ v₂ := by
        rcases hy1 with rfl | rfl <;> exact ⟨by assumption, by assumption⟩
      have hrhs0 : ∑ w : V, edgeBlock u₂ v₂ θ₂ U₂ x w * edgeBlock u₁ v₁ θ₁ U₁ w y = 0 := by
        refine Finset.sum_eq_zero fun w _ => ?_
        by_cases hw2 : w = u₂ ∨ w = v₂
        · have hwn1 : w ≠ u₁ ∧ w ≠ v₁ := by
            rcases hw2 with rfl | rfl <;> exact ⟨Ne.symm (by assumption), Ne.symm (by assumption)⟩
          have hwy : w ≠ y := by rcases hy1 with rfl | rfl <;> [exact hwn1.1; exact hwn1.2]
          simp [edgeBlock, hwn1.1, hwn1.2, hwy]
        · push Not at hw2
          by_cases hxw : x = w
          · subst hxw
            have hxy : x ≠ y := by rcases hy1 with rfl | rfl <;> [exact hx1.1; exact hx1.2]
            simp [edgeBlock, hx1.1, hx1.2, hxy]
          · simp [edgeBlock, hw2.1, hw2.2, hxw]
      rw [hrhs0]
      have hxy : x ≠ y := by rcases hy1 with rfl | rfl <;> [exact hx1.1; exact hx1.2]
      simp [edgeBlock, hyn2.1, hyn2.2, hxy]
    · push Not at hy1
      rw [Finset.sum_eq_single y]
      · simp [edgeBlock, hy1.1, hy1.2]
      · intro w _ hwy; simp [edgeBlock, hy1.1, hy1.2, hwy]
      · intro hy; exact (hy (Finset.mem_univ y)).elim

/-- Helper: exact local gauge equivariance of a single brickwork gate `W_{(u, v)}(θ; U)`. -/
lemma graphEdgeGate_gauge_equivariant {V : Type*} [Fintype V] [DecidableEq V] {d : ℕ}
    (u v : V) (huv : u ≠ v) (θ : ℝ) (U : Matrix (Fin d) (Fin d) ℂ)
    (g : V → Matrix (Fin d) (Fin d) ℂ) (hg : ∀ x, g x * (g x)ᴴ = 1) :
    graphGaugeOp g * graphEdgeGate u v θ U * (graphGaugeOp g)ᴴ =
      graphEdgeGate u v θ (g v * U * (g u)ᴴ) := by
  have hvu : v ≠ u := huv.symm
  rw [graphGaugeOp, graphEdgeGate, blockMat_conjTranspose, blockMat_mul, blockMat_mul]
  congr 1; funext x y
  have hleft : ∀ z : V, (∑ w : V, (if x = w then g x else 0) * edgeBlock u v θ U w z) =
      g x * edgeBlock u v θ U x z := fun z => by
    rw [Finset.sum_eq_single x]
    · simp
    · intro w _ hwx; simp [Ne.symm hwx]
    · intro hx; exact (hx (Finset.mem_univ x)).elim
  simp only [hleft]
  rw [Finset.sum_eq_single y]
  · simp only [↓reduceIte]
    by_cases hxu : x = u
    · by_cases hyu : y = u
      · simp only [edgeBlock, hxu, hyu, and_self, ↓reduceIte, Matrix.mul_smul, Matrix.smul_mul,
          Matrix.mul_one, hg u]
      · by_cases hyv : y = v
        · simp only [edgeBlock, hxu, hyv, hvu, and_self, and_false, ↓reduceIte,
            Matrix.mul_smul, Matrix.smul_mul, Matrix.conjTranspose_mul,
            Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
        · simp only [edgeBlock, hxu, hyu, hyv, huv, Ne.symm hyu, and_false, ↓reduceIte,
            Matrix.mul_zero, Matrix.zero_mul]
    · by_cases hxv : x = v
      · by_cases hyu : y = u
        · simp only [edgeBlock, hxv, hyu, huv, hvu, and_self, false_and, ↓reduceIte,
            Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_assoc]
        · by_cases hyv : y = v
          · simp only [edgeBlock, hxv, hyv, hvu, and_self, and_false, false_and,
              ↓reduceIte, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_one, hg v]
          · simp only [edgeBlock, hxv, hyu, hyv, hvu, Ne.symm hyv, and_false, ↓reduceIte,
              Matrix.mul_zero, Matrix.zero_mul]
      · by_cases hxy : x = y
        · simp only [edgeBlock, hxy, hxy ▸ hxu, hxy ▸ hxv, and_false, ↓reduceIte, Matrix.mul_one,
            hg y]
        · simp only [edgeBlock, hxu, hxv, hxy, false_and, ↓reduceIte, Matrix.mul_zero,
            Matrix.zero_mul]
  · intro w _ hwy; simp only [Ne.symm hwy, ↓reduceIte, Matrix.conjTranspose_zero, Matrix.mul_zero]
  · intro hy; exact (hy (Finset.mem_univ y)).elim

/-- **Paper VII, Theorem 2.2 (Existence, Unitarity, Locality, and Gauge Invariance of Aperiodic Brickwork QCA):**
For every finite vertex set `V`, internal color dimension `d`, hopping angle `θ ∈ ℝ`, unitary link
holonomies `U : V → V → U(d)`, and any edge coloring `layers : List (List (V × V))` of loopless
edges (`u ≠ v`):
1. **Local commutativity on matchings:** Any two gates `W_{e₁}(θ₁), W_{e₂}(θ₂)` on vertex-disjoint
   edges commute identically: `W_{e₁}(θ₁) W_{e₂}(θ₂) = W_{e₂}(θ₂) W_{e₁}(θ₁)`.
2. **Exact layer & full brickwork unitarity:** Every color layer `U_c(θ)` and the full ordered
   brickwork operator `U_bw(θ; U) = ∏_c U_c(θ)` are strictly unitary (`U_bwᴴ U_bw = 1` and
   `U_bw U_bwᴴ = 1`).
3. **Exact local `G_int` gauge equivariance (Eq. 5):** For every local vertex gauge transformation
   `g : V → U(d)`, defining `U^g(u, v) = g(v) U(u, v) g(u)ᴴ`,
   `G_g · U_bw(θ; U) · G_gᴴ = U_bw(θ; U^g)` identically. -/
theorem thm_2_2_aperiodic_brickwork_qca
    {V : Type*} [Fintype V] [DecidableEq V] {d : ℕ}
    (θ : ℝ) (U : V → V → Matrix (Fin d) (Fin d) ℂ)
    (hU : ∀ x y, (U x y)ᴴ * U x y = 1 ∧ U x y * (U x y)ᴴ = 1)
    (layers : List (List (V × V)))
    (hloopless : ∀ E_c ∈ layers, ∀ e ∈ E_c, e.1 ≠ e.2) :
    -- (1) Pairwise commutativity of disjoint-edge gates
    (∀ u₁ v₁ u₂ v₂ : V, (u₁ ≠ u₂ ∧ u₁ ≠ v₂ ∧ v₁ ≠ u₂ ∧ v₁ ≠ v₂) →
      ∀ θ₁ θ₂ : ℝ,
        graphEdgeGate u₁ v₁ θ₁ (U u₁ v₁) * graphEdgeGate u₂ v₂ θ₂ (U u₂ v₂) =
        graphEdgeGate u₂ v₂ θ₂ (U u₂ v₂) * graphEdgeGate u₁ v₁ θ₁ (U u₁ v₁)) ∧
    -- (2) Exact unitarity of every layer and of the full brickwork operator
    ((∀ E_c ∈ layers,
        (brickworkLayer θ U E_c)ᴴ * brickworkLayer θ U E_c = 1 ∧
        brickworkLayer θ U E_c * (brickworkLayer θ U E_c)ᴴ = 1) ∧
      (brickworkFull θ U layers)ᴴ * brickworkFull θ U layers = 1 ∧
      brickworkFull θ U layers * (brickworkFull θ U layers)ᴴ = 1) ∧
    -- (3) Exact local gauge equivariance Eq. (5)
    (∀ g : V → Matrix (Fin d) (Fin d) ℂ,
      (∀ x, (g x)ᴴ * g x = 1 ∧ g x * (g x)ᴴ = 1) →
      graphGaugeOp g * brickworkFull θ U layers * (graphGaugeOp g)ᴴ =
        brickworkFull θ (fun u v => g v * U u v * (g u)ᴴ) layers) := by
  have hprod_unit : ∀ (L : List (Matrix (V × Fin d) (V × Fin d) ℂ)),
      (∀ M ∈ L, Mᴴ * M = 1 ∧ M * Mᴴ = 1) → L.prodᴴ * L.prod = 1 ∧ L.prod * L.prodᴴ = 1 := by
    intro L
    induction L with
    | nil => intro _; simp
    | cons M Ms ih =>
      intro hM
      have h1 := hM M List.mem_cons_self
      have h2 := ih fun X hX => hM X (List.mem_cons_of_mem M hX)
      simp only [List.prod_cons, Matrix.conjTranspose_mul]
      constructor
      · calc Ms.prodᴴ * Mᴴ * (M * Ms.prod) = Ms.prodᴴ * (Mᴴ * M) * Ms.prod := by
              simp [Matrix.mul_assoc]
          _ = Ms.prodᴴ * Ms.prod := by rw [h1.1, Matrix.mul_one]
          _ = 1 := h2.1
      · calc M * Ms.prod * (Ms.prodᴴ * Mᴴ) = M * (Ms.prod * Ms.prodᴴ) * Mᴴ := by
              simp [Matrix.mul_assoc]
          _ = M * Mᴴ := by rw [h2.2, Matrix.mul_one]
          _ = 1 := h1.2
  have hlayer_unit : ∀ E_c ∈ layers,
      (brickworkLayer θ U E_c)ᴴ * brickworkLayer θ U E_c = 1 ∧
      brickworkLayer θ U E_c * (brickworkLayer θ U E_c)ᴴ = 1 := by
    intro E_c hEc
    apply hprod_unit
    intro M hM
    rcases List.mem_map.mp hM with ⟨e, he, rfl⟩
    exact graphEdgeGate_unitary e.1 e.2 (hloopless E_c hEc e he) θ (U e.1 e.2)
      (hU e.1 e.2).1 (hU e.1 e.2).2
  refine ⟨?_, ⟨hlayer_unit, ?_⟩, ?_⟩
  · intro u₁ v₁ u₂ v₂ hdisj θ₁ θ₂
    exact graphEdgeGate_comm_disjoint u₁ v₁ u₂ v₂ hdisj θ₁ θ₂ (U u₁ v₁) (U u₂ v₂)
  · apply hprod_unit
    intro M hM
    rcases List.mem_map.mp hM with ⟨E_c, hEc, rfl⟩
    exact hlayer_unit E_c hEc
  · intro g hg
    have hGg_unit : (graphGaugeOp g)ᴴ * graphGaugeOp g = 1 ∧
        graphGaugeOp g * (graphGaugeOp g)ᴴ = 1 := by
      constructor <;>
      · rw [graphGaugeOp, blockMat_conjTranspose, blockMat_mul, ← blockMat_one]
        congr 1; funext x y
        rw [Finset.sum_eq_single x]
        · by_cases hxy : x = y
          · subst hxy; simp [(hg x).1, (hg x).2]
          · simp [hxy, Ne.symm hxy]
        · intro w _ hwx; simp [Ne.symm hwx, hwx]
        · intro hx; exact (hx (Finset.mem_univ x)).elim
    have hconj_prod : ∀ (A B : List (Matrix (V × Fin d) (V × Fin d) ℂ))
        (hlen : A.length = B.length),
        (∀ i (hi : i < A.length),
          graphGaugeOp g * A[i] * (graphGaugeOp g)ᴴ = B[i]'(hlen ▸ hi)) →
        graphGaugeOp g * A.prod * (graphGaugeOp g)ᴴ = B.prod := by
      intro A
      induction A with
      | nil =>
        intro B hlen _
        cases B with
        | nil => simp [hGg_unit.2]
        | cons _ _ => simp at hlen
      | cons a as ih =>
        intro B hlen hrel
        cases B with
        | nil => simp at hlen
        | cons b bs =>
          have hlen' : as.length = bs.length := by simpa using hlen
          have h0 : graphGaugeOp g * a * (graphGaugeOp g)ᴴ = b := by
            have h := hrel 0 (Nat.zero_lt_succ _)
            simp only [List.getElem_cons_zero] at h
            exact h
          have htail : graphGaugeOp g * as.prod * (graphGaugeOp g)ᴴ = bs.prod :=
            ih bs hlen' fun i hi => by
              have h := hrel (i + 1) (Nat.succ_lt_succ hi)
              simp only [List.getElem_cons_succ] at h
              exact h
          simp only [List.prod_cons]
          calc graphGaugeOp g * (a * as.prod) * (graphGaugeOp g)ᴴ
              = (graphGaugeOp g * a * (graphGaugeOp g)ᴴ) *
                (graphGaugeOp g * as.prod * (graphGaugeOp g)ᴴ) := by
                  simp only [Matrix.mul_assoc]
                  have hmid : (graphGaugeOp g)ᴴ * (graphGaugeOp g * (as.prod * (graphGaugeOp g)ᴴ)) =
                      as.prod * (graphGaugeOp g)ᴴ := by
                    rw [← Matrix.mul_assoc (graphGaugeOp g)ᴴ, hGg_unit.1, Matrix.one_mul]
                  rw [hmid]
            _ = b * bs.prod := by rw [h0, htail]
    have hlayer_conj : ∀ E_c ∈ layers,
        graphGaugeOp g * brickworkLayer θ U E_c * (graphGaugeOp g)ᴴ =
        brickworkLayer θ (fun u v => g v * U u v * (g u)ᴴ) E_c := by
      intro E_c hEc
      refine hconj_prod _ _ (by simp) fun i hi => ?_
      simp only [List.length_map] at hi
      simp only [List.getElem_map]
      exact graphEdgeGate_gauge_equivariant E_c[i].1 E_c[i].2
        (hloopless E_c hEc E_c[i] (List.getElem_mem hi)) θ (U E_c[i].1 E_c[i].2) g
        (fun x => (hg x).2)
    refine hconj_prod _ _ (by simp) fun i hi => ?_
    simp only [List.length_map] at hi
    simp only [List.getElem_map]
    exact hlayer_conj layers[i] (List.getElem_mem hi)

/-!
## Section 2: Local `d > 1` Fermionic Swap-Sign Algebra from `Z(2I)`
(Theorem 2.3)
-/

/-- Fast integer Jordan--Wigner parity sign `(-1)^{∑_{j < k} n_j}` for `k : Fin 4` and `n : ℕ`. -/
def jwParitySign (k : Fin 4) (n : ℕ) : ℤ :=
  match k with
  | 0 => 1
  | 1 => if n % 2 = 0 then 1 else -1
  | 2 => if (n % 2 + (n / 2) % 2) % 2 = 0 then 1 else -1
  | 3 => if (n % 2 + (n / 2) % 2 + (n / 4) % 2) % 2 = 0 then 1 else -1

/-- Helper: integer-valued matrix entry of `fockAnnih` for fast exact `decide` verification on `ℤ`. -/
def fockAnnihZ (k : Fin 4) : Matrix (Fin 16) (Fin 16) ℤ :=
  Matrix.of fun m n =>
    if (n.val / 2 ^ k.val) % 2 = 1 ∧ m.val + 2 ^ k.val = n.val then jwParitySign k n.val else 0

/-- Concrete `16 × 16` Jordan--Wigner annihilation operator `c_k` on the `4`-site plaquette Fock
space `Fin 16 → ℂ` (bit `k` of `n : Fin 16` encodes occupation `n_k ∈ {0, 1}`). -/
def fockAnnih (k : Fin 4) : Matrix (Fin 16) (Fin 16) ℂ :=
  (fockAnnihZ k).map (Int.cast : ℤ → ℂ)

/-- Concrete `16 × 16` creation operator `c_k†` on the `4`-site plaquette Fock space. -/
def fockCreate (k : Fin 4) : Matrix (Fin 16) (Fin 16) ℂ :=
  (fockAnnih k)ᴴ

/-- Fermionic nearest-neighbor hopping Hamiltonian `H_{uv} = c_u† c_v + c_v† c_u` on `ℂ^{16}`. -/
def fockHopH (u v : Fin 4) : Matrix (Fin 16) (Fin 16) ℂ :=
  fockCreate u * fockAnnih v + fockCreate v * fockAnnih u

/-- Exact local fermionic swap gate `W_{uv}^{(F)}(θ) = exp(-i θ H_{uv}) = I + (cos θ - 1) H² - i sin θ H`
(exact because `H_{uv}³ = H_{uv}`). -/
noncomputable def fockSwapGate (u v : Fin 4) (θ : ℝ) : Matrix (Fin 16) (Fin 16) ℂ :=
  (1 : Matrix (Fin 16) (Fin 16) ℂ) +
    ((Real.cos θ - 1 : ℝ) : ℂ) • (fockHopH u v * fockHopH u v) +
    (-Complex.I * (Real.sin θ : ℂ)) • fockHopH u v

def fockCreateZ (k : Fin 4) : Matrix (Fin 16) (Fin 16) ℤ := (fockAnnihZ k)ᵀ

def fockHopHZ (u v : Fin 4) : Matrix (Fin 16) (Fin 16) ℤ :=
  fockCreateZ u * fockAnnihZ v + fockCreateZ v * fockAnnihZ u

lemma fockAnnih_eq_cast (k : Fin 4) :
    fockAnnih k = (fockAnnihZ k).map (Int.cast : ℤ → ℂ) := rfl

lemma fockCreate_eq_cast (k : Fin 4) :
    fockCreate k = (fockCreateZ k).map (Int.cast : ℤ → ℂ) := by
  ext m n
  simp only [fockCreate, fockCreateZ, Matrix.conjTranspose_apply, Matrix.transpose_apply,
    Matrix.map_apply, fockAnnih_eq_cast]
  simp

lemma fockHopH_eq_cast (u v : Fin 4) :
    fockHopH u v = (fockHopHZ u v).map (Int.cast : ℤ → ℂ) := by
  simp only [fockHopH, fockHopHZ, fockCreate_eq_cast, fockAnnih_eq_cast]
  ext m n
  simp [Matrix.mul_apply, Matrix.add_apply]

/-- **Paper VII, Theorem 2.3 (Local `d > 1` Fermionic Exchange Algebra and Pauli Exclusion via `Z(2I)` Links):**
1. **Abstract Majorana / `Z(2I)` local edge algebra:** In any associative `ℂ`-algebra containing
   Majorana operators `γ_v, γ̄_v` (`γ_v² = γ̄_v² = 1`, pairwise anticommuting) and central
   `Z(2I)` link parities `Z_{uv} = Z_{vu}` (`Z² = 1`), the local vertex parity `V_v = -i γ_v γ̄_v`
   and local edge operator `E_{uv} = -i γ_u γ_v Z_{uv}` satisfy `V_v² = 1`, `E_{uv}² = 1`,
   `E_{uv} = -E_{vu}`, `E_{uv} V_u = -V_u E_{uv}`, `E_{uv} E_{vw} = -E_{vw} E_{uv}` (shared vertex),
   `[E_{uv}, E_{xy}] = 0` (disjoint edges), and `c_u† c_v + c_v† c_u = (i/2)(V_u - V_v) E_{uv}`
   for `c_v = (γ_v + i γ̄_v)/2`, `c_v† = (γ_v - i γ̄_v)/2` on the `Z_{uv} = 1` gauge slice.
2. **Exact `4`-site plaquette CAR, `H_e³ = H_e`, & unitary swap gate:** On the `16`-dimensional
   Fock space, `{c_u, c_v†} = δ_{uv} I`, `{c_u, c_v} = 0` for all `u, v : Fin 4`; on every
   plaquette edge `(0,1), (1,2), (2,3), (3,0)`, `H_e³ = H_e`, `H_eᴴ = H_e`, and `W_e^{(F)}(θ)`
   is strictly unitary for all `θ ∈ ℝ`.
3. **Exact `-1` plaquette braiding phase & Pauli exclusion:** Applying the four `θ = π/2` swaps
   `(0,1), (2,3), (1,2), (3,0)` sequentially to `|0, 2⟩ = c_0† c_2† |0⟩` (basis index `5 = 2⁰ + 2²`)
   yields exact `-|0, 2⟩` (`⟨0, 2|U_braid|0, 2⟩ = -1`), and every antisymmetric two-fermion
   wavefunction `ψ(x, y) = -ψ(y, x)` satisfies `ψ(x, x) = 0` identically. -/
theorem thm_2_3_local_fermion_swap_sign :
    -- (1) Abstract Majorana + Z(2I) local algebra relations
    (∀ {A : Type*} [Ring A] [Algebra ℂ A]
      (γu γv γw γx γy γbu γbv Zu_v Zv_w Zx_y : A),
      γu * γu = 1 → γv * γv = 1 → γw * γw = 1 → γx * γx = 1 → γy * γy = 1 →
      γbu * γbu = 1 → γbv * γbv = 1 →
      γu * γv = -(γv * γu) → γu * γw = -(γw * γu) → γv * γw = -(γw * γv) →
      γu * γbu = -(γbu * γu) → γv * γbu = -(γbu * γv) →
      γu * γbv = -(γbv * γu) → γv * γbv = -(γbv * γv) → γbu * γbv = -(γbv * γbu) →
      γu * γx = -(γx * γu) → γu * γy = -(γy * γu) → γv * γx = -(γx * γv) → γv * γy = -(γy * γv) →
      Zu_v * Zu_v = 1 → Zv_w * Zv_w = 1 →
      (∀ a : A, Zu_v * a = a * Zu_v) → (∀ a : A, Zv_w * a = a * Zv_w) →
      (∀ a : A, Zx_y * a = a * Zx_y) →
      let Vu := (-Complex.I) • (γu * γbu);
      let Vv := (-Complex.I) • (γv * γbv);
      let Euv := (-Complex.I) • (γu * γv * Zu_v);
      let Evu := (-Complex.I) • (γv * γu * Zu_v);
      let Evw := (-Complex.I) • (γv * γw * Zv_w);
      let Exy := (-Complex.I) • (γx * γy * Zx_y);
      Vu * Vu = 1 ∧ Euv * Euv = 1 ∧ Euv = -Evu ∧
      Euv * Vu = -(Vu * Euv) ∧ Euv * Evw = -(Evw * Euv) ∧ Euv * Exy = Exy * Euv ∧
      (Zu_v = 1 →
        let cu := (1 / 2 : ℂ) • (γu + Complex.I • γbu);
        let cud := (1 / 2 : ℂ) • (γu - Complex.I • γbu);
        let cv := (1 / 2 : ℂ) • (γv + Complex.I • γbv);
        let cvd := (1 / 2 : ℂ) • (γv - Complex.I • γbv);
        cud * cv + cvd * cu = (Complex.I / 2 : ℂ) • ((Vv - Vu) * Euv))) ∧
    -- (2) Concrete 4-site plaquette CAR, H^3 = H, and unitary fermionic swap gates
    ((∀ u v : Fin 4,
        fockAnnih u * fockCreate v + fockCreate v * fockAnnih u =
          if u = v then 1 else 0) ∧
      (∀ u v : Fin 4,
        fockAnnih u * fockAnnih v + fockAnnih v * fockAnnih u = 0) ∧
      (∀ e ∈ ([(0, 1), (1, 2), (2, 3), (3, 0)] : List (Fin 4 × Fin 4)),
        fockHopH e.1 e.2 * fockHopH e.1 e.2 * fockHopH e.1 e.2 = fockHopH e.1 e.2 ∧
        (fockHopH e.1 e.2)ᴴ = fockHopH e.1 e.2 ∧
        ∀ θ : ℝ, (fockSwapGate e.1 e.2 θ)ᴴ * fockSwapGate e.1 e.2 θ = 1)) ∧
    -- (3) Exact -1 two-fermion plaquette braid sign & Pauli exclusion
    ((let Ubraid := fockSwapGate 3 0 (Real.pi / 2) * fockSwapGate 1 2 (Real.pi / 2) *
          fockSwapGate 2 3 (Real.pi / 2) * fockSwapGate 0 1 (Real.pi / 2);
      Ubraid (5 : Fin 16) (5 : Fin 16) = -1 ∧
      ∀ m : Fin 16, m ≠ 5 → Ubraid m (5 : Fin 16) = 0) ∧
      (∀ {α : Type*} (ψ : α → α → ℂ), (∀ x y, ψ x y = -ψ y x) → ∀ x, ψ x x = 0)) := by
  have hI2 : Complex.I * Complex.I = -1 := Complex.I_mul_I
  refine ⟨?_, ?_, ?_⟩
  · intro A _ _ γu γv γw γx γy γbu γbv Zu_v Zv_w Zx_y
      hgu2 hgv2 hgw2 hgx2 hgy2 hgbu2 hgbv2
      huv huw hvw hubu hvbu hubv hvbv hbubv hux huy hvx hvy
      hZuv2 hZvw2 hZuvC hZvwC hZxyC
      Vu Vv Euv Evu Evw Exy
    have hnegI2 : (-Complex.I) * (-Complex.I) = (-1 : ℂ) := by
      calc (-Complex.I) * (-Complex.I) = Complex.I * Complex.I := by ring
        _ = -1 := hI2
    have hsmul_negI : ∀ x y : A, ((-Complex.I) • x) * ((-Complex.I) • y) = -(x * y) := fun x y => by
      rw [smul_mul_smul_comm, hnegI2, neg_smul, one_smul]
    have hvu : γv * γu = -(γu * γv) := by rw [huv, neg_neg]
    have hwv : γw * γv = -(γv * γw) := by rw [hvw, neg_neg]
    have hbuu : γbu * γu = -(γu * γbu) := by rw [hubu, neg_neg]
    have hbuv : γbu * γv = -(γv * γbu) := by rw [hvbu, neg_neg]
    have hbvu : γbv * γu = -(γu * γbv) := by rw [hubv, neg_neg]
    have hbvv : γbv * γv = -(γv * γbv) := by rw [hvbv, neg_neg]
    have hbvbu : γbv * γbu = -(γbu * γbv) := by rw [hbubv, neg_neg]
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · -- Vu * Vu = 1
      change ((-Complex.I) • (γu * γbu)) * ((-Complex.I) • (γu * γbu)) = 1
      rw [hsmul_negI]
      calc -(γu * γbu * (γu * γbu)) = -(γu * (γbu * γu) * γbu) := by simp [mul_assoc]
        _ = -(γu * (-(γu * γbu)) * γbu) := by rw [hbuu]
        _ = (γu * γu) * (γbu * γbu) := by simp [mul_assoc]
        _ = 1 := by rw [hgu2, hgbu2, one_mul]
    · -- Euv * Euv = 1
      change ((-Complex.I) • (γu * γv * Zu_v)) * ((-Complex.I) • (γu * γv * Zu_v)) = 1
      rw [hsmul_negI]
      have h1 : γu * γv * Zu_v * (γu * γv * Zu_v) = (γu * γv * (γu * γv)) * (Zu_v * Zu_v) := by
        calc γu * γv * Zu_v * (γu * γv * Zu_v)
            = γu * γv * (Zu_v * (γu * γv)) * Zu_v := by simp [mul_assoc]
          _ = γu * γv * ((γu * γv) * Zu_v) * Zu_v := by rw [hZuvC (γu * γv)]
          _ = (γu * γv * (γu * γv)) * (Zu_v * Zu_v) := by simp [mul_assoc]
      rw [h1, hZuv2, mul_one]
      calc -(γu * γv * (γu * γv)) = -(γu * (γv * γu) * γv) := by simp [mul_assoc]
        _ = -(γu * (-(γu * γv)) * γv) := by rw [hvu]
        _ = (γu * γu) * (γv * γv) := by simp [mul_assoc]
        _ = 1 := by rw [hgu2, hgv2, one_mul]
    · -- Euv = -Evu
      simp only [Euv, Evu, huv, neg_mul, smul_neg]
    · -- Euv * Vu = -(Vu * Euv)
      change ((-Complex.I) • (γu * γv * Zu_v)) * ((-Complex.I) • (γu * γbu)) =
        -(((-Complex.I) • (γu * γbu)) * ((-Complex.I) • (γu * γv * Zu_v)))
      rw [hsmul_negI, hsmul_negI, neg_neg]
      have hL : γu * γv * Zu_v * (γu * γbu) = (γu * γv * (γu * γbu)) * Zu_v := by
        rw [mul_assoc (γu * γv), hZuvC (γu * γbu), ← mul_assoc]
      have hR : γu * γbu * (γu * γv * Zu_v) = (γu * γbu * (γu * γv)) * Zu_v := by
        simp [mul_assoc]
      rw [hL, hR]
      have hcore : γu * γv * (γu * γbu) = -(γu * γbu * (γu * γv)) := by
        calc γu * γv * (γu * γbu)
            = γu * (γv * γu) * γbu := by simp [mul_assoc]
          _ = γu * (-(γu * γv)) * γbu := by rw [hvu]
          _ = -((γu * γu) * (γv * γbu)) := by simp [mul_assoc]
          _ = -(γv * γbu) := by rw [hgu2, one_mul]
          _ = γbu * γv := by rw [hvbu, neg_neg]
          _ = (γu * γu) * (γbu * γv) := by rw [hgu2, one_mul]
          _ = γu * (γu * γbu) * γv := by simp [mul_assoc]
          _ = γu * (-(γbu * γu)) * γv := by rw [hubu]
          _ = -(γu * γbu * (γu * γv)) := by simp [mul_assoc]
      rw [hcore, neg_mul, neg_neg]
    · -- Euv * Evw = -(Evw * Euv)
      change ((-Complex.I) • (γu * γv * Zu_v)) * ((-Complex.I) • (γv * γw * Zv_w)) =
        -(((-Complex.I) • (γv * γw * Zv_w)) * ((-Complex.I) • (γu * γv * Zu_v)))
      rw [hsmul_negI, hsmul_negI, neg_neg]
      have hL : γu * γv * Zu_v * (γv * γw * Zv_w) = (γu * γv * (γv * γw)) * (Zu_v * Zv_w) := by
        calc γu * γv * Zu_v * (γv * γw * Zv_w)
            = γu * γv * (Zu_v * (γv * γw)) * Zv_w := by simp [mul_assoc]
          _ = γu * γv * ((γv * γw) * Zu_v) * Zv_w := by rw [hZuvC (γv * γw)]
          _ = (γu * γv * (γv * γw)) * (Zu_v * Zv_w) := by simp [mul_assoc]
      have hR : γv * γw * Zv_w * (γu * γv * Zu_v) = (γv * γw * (γu * γv)) * (Zu_v * Zv_w) := by
        calc γv * γw * Zv_w * (γu * γv * Zu_v)
            = γv * γw * (Zv_w * (γu * γv)) * Zu_v := by simp [mul_assoc]
          _ = γv * γw * ((γu * γv) * Zv_w) * Zu_v := by rw [hZvwC (γu * γv)]
          _ = (γv * γw * (γu * γv)) * (Zv_w * Zu_v) := by simp [mul_assoc]
          _ = (γv * γw * (γu * γv)) * (Zu_v * Zv_w) := by rw [hZvwC Zu_v]
      rw [hL, hR]
      have hcore : γu * γv * (γv * γw) = -(γv * γw * (γu * γv)) := by
        calc γu * γv * (γv * γw) = γu * (γv * γv) * γw := by simp [mul_assoc]
          _ = γu * γw := by rw [hgv2, mul_one]
          _ = -(γw * γu) := huw
          _ = -(γw * (γu * (γv * γv))) := by rw [hgv2, mul_one]
          _ = -(γw * ((γu * γv) * γv)) := by simp [mul_assoc]
          _ = -(γw * (-(γv * γu) * γv)) := by rw [huv]
          _ = (γw * γv) * (γu * γv) := by simp [mul_assoc]
          _ = -(γv * γw) * (γu * γv) := by rw [hwv]
          _ = -(γv * γw * (γu * γv)) := by simp [mul_assoc]
      rw [hcore, neg_mul, neg_neg]
    · -- Euv * Exy = Exy * Euv
      change ((-Complex.I) • (γu * γv * Zu_v)) * ((-Complex.I) • (γx * γy * Zx_y)) =
        ((-Complex.I) • (γx * γy * Zx_y)) * ((-Complex.I) • (γu * γv * Zu_v))
      rw [hsmul_negI, hsmul_negI]
      congr 1
      have hL : γu * γv * Zu_v * (γx * γy * Zx_y) = (γu * γv * (γx * γy)) * (Zu_v * Zx_y) := by
        calc γu * γv * Zu_v * (γx * γy * Zx_y)
            = γu * γv * (Zu_v * (γx * γy)) * Zx_y := by simp [mul_assoc]
          _ = γu * γv * ((γx * γy) * Zu_v) * Zx_y := by rw [hZuvC (γx * γy)]
          _ = (γu * γv * (γx * γy)) * (Zu_v * Zx_y) := by simp [mul_assoc]
      have hR : γx * γy * Zx_y * (γu * γv * Zu_v) = (γx * γy * (γu * γv)) * (Zu_v * Zx_y) := by
        calc γx * γy * Zx_y * (γu * γv * Zu_v)
            = γx * γy * (Zx_y * (γu * γv)) * Zu_v := by simp [mul_assoc]
          _ = γx * γy * ((γu * γv) * Zx_y) * Zu_v := by rw [hZxyC (γu * γv)]
          _ = (γx * γy * (γu * γv)) * (Zx_y * Zu_v) := by simp [mul_assoc]
          _ = (γx * γy * (γu * γv)) * (Zu_v * Zx_y) := by rw [hZxyC Zu_v]
      rw [hL, hR]
      congr 1
      calc γu * γv * (γx * γy)
          = γu * (γv * γx) * γy := by simp [mul_assoc]
        _ = γu * (-(γx * γv)) * γy := by rw [hvx]
        _ = -(γu * γx) * (γv * γy) := by simp [mul_assoc]
        _ = -(-(γx * γu)) * (-(γy * γv)) := by rw [hux, hvy]
        _ = -(γx * (γu * γy) * γv) := by simp [mul_assoc]
        _ = -(γx * (-(γy * γu)) * γv) := by rw [huy]
        _ = γx * γy * (γu * γv) := by simp [mul_assoc]
    · -- Hopping identity c_u† c_v + c_v† c_u = (i/2)(Vu - Vv) Euv on Zu_v = 1
      intro hZ1 cu cud cv cvd
      have h1 : γu * γbu * (γu * γv) = -(γbu * γv) := by
        calc γu * γbu * (γu * γv) = γu * (γbu * γu) * γv := by simp [mul_assoc]
          _ = γu * (-(γu * γbu)) * γv := by rw [hbuu]
          _ = -((γu * γu) * (γbu * γv)) := by simp [mul_assoc]
          _ = -(γbu * γv) := by rw [hgu2, one_mul]
      have h2 : γv * γbv * (γu * γv) = -(γu * γbv) := by
        calc γv * γbv * (γu * γv) = γv * (γbv * γu) * γv := by simp [mul_assoc]
          _ = γv * (-(γu * γbv)) * γv := by rw [hbvu]
          _ = -(γv * γu) * (γbv * γv) := by simp [mul_assoc]
          _ = -(-(γu * γv)) * (-(γv * γbv)) := by rw [hvu, hbvv]
          _ = -(γu * (γv * γv) * γbv) := by simp [mul_assoc]
          _ = -(γu * γbv) := by rw [hgv2, mul_one]
      have h3 : (γu - Complex.I • γbu) * (γv + Complex.I • γbv) +
          (γv - Complex.I • γbv) * (γu + Complex.I • γbu) =
          (2 * Complex.I) • (γu * γbv - γbu * γv) := by
        simp only [sub_mul, mul_add, smul_mul_assoc, mul_smul_comm, smul_sub, smul_smul,
          hI2, neg_smul, one_smul]
        rw [hvu, hbvbu, hbvu, hvbu]
        simp only [smul_neg]
        rw [show (2 * Complex.I : ℂ) • (γu * γbv) - (2 * Complex.I : ℂ) • (γbu * γv) =
            Complex.I • (γu * γbv) + Complex.I • (γu * γbv) -
            (Complex.I • (γbu * γv) + Complex.I • (γbu * γv)) by
          rw [two_mul, add_smul, add_smul]]
        abel
      simp only [cu, cud, cv, cvd, Vu, Vv, Euv, hZ1, mul_one]
      have hL : (1 / 2 : ℂ) • (γu - Complex.I • γbu) * ((1 / 2 : ℂ) • (γv + Complex.I • γbv)) +
          (1 / 2 : ℂ) • (γv - Complex.I • γbv) * ((1 / 2 : ℂ) • (γu + Complex.I • γbu)) =
          (1 / 4 : ℂ) • ((γu - Complex.I • γbu) * (γv + Complex.I • γbv) +
            (γv - Complex.I • γbv) * (γu + Complex.I • γbu)) := by
        simp only [smul_mul_smul_comm, ← smul_add]; norm_num
      rw [hL, h3, smul_smul]
      have hR : (Complex.I / 2 : ℂ) • (((-Complex.I) • (γv * γbv) - (-Complex.I) • (γu * γbu)) *
          ((-Complex.I) • (γu * γv))) =
          (Complex.I / 2 : ℂ) • (γu * γbv - γbu * γv) := by
        rw [← smul_sub, hsmul_negI, sub_mul, h1, h2]
        congr 1; abel
      rw [hR]; congr 1; ring
  · -- Sparse single-term reduction using non-dependent Fin.ofNat (zero dite / zero Fin 16 loops!)
    have hbitAdd : ∀ (k : Fin 4) (m : Fin 16), (m.val / 2 ^ k.val) % 2 = 0 →
        m.val + 2 ^ k.val < 16 ∧ ((m.val + 2 ^ k.val) / 2 ^ k.val) % 2 = 1 := by decide
    have hbitSub : ∀ (k : Fin 4) (m : Fin 16), (m.val / 2 ^ k.val) % 2 = 1 →
        m.val - 2 ^ k.val < 16 ∧ (m.val - 2 ^ k.val) + 2 ^ k.val = m.val := by decide
    have hbitZero : ∀ (k : Fin 4) (m j : Fin 16), (m.val / 2 ^ k.val) % 2 ≠ 0 →
        ¬((j.val / 2 ^ k.val) % 2 = 1 ∧ m.val + 2 ^ k.val = j.val) := by decide
    have hAnMul : ∀ (k : Fin 4) (A : Matrix (Fin 16) (Fin 16) ℤ) (m n : Fin 16),
        (fockAnnihZ k * A) m n =
          if (m.val / 2 ^ k.val) % 2 = 0 then
            jwParitySign k (m.val + 2 ^ k.val) * A (Fin.ofNat 16 (m.val + 2 ^ k.val)) n
          else 0 := by
      intro k A m n
      simp only [Matrix.mul_apply, fockAnnihZ, Matrix.of_apply]
      by_cases hm : (m.val / 2 ^ k.val) % 2 = 0
      · simp only [hm, ↓reduceIte]
        have hlt := (hbitAdd k m hm).1
        have hbit := (hbitAdd k m hm).2
        have hval : (Fin.ofNat 16 (m.val + 2 ^ k.val)).val = m.val + 2 ^ k.val :=
          Nat.mod_eq_of_lt hlt
        rw [Finset.sum_eq_single (Fin.ofNat 16 (m.val + 2 ^ k.val))]
        · simp only [hval, hbit, and_self, ↓reduceIte]
        · intro j _ hj
          have hne : m.val + 2 ^ k.val ≠ j.val := fun heq => hj (Fin.ext (by rw [hval, heq]))
          simp [hne]
        · intro h; exact (h (Finset.mem_univ _)).elim
      · simp only [hm, ↓reduceIte]
        refine Finset.sum_eq_zero fun j _ => ?_
        simp [hbitZero k m j hm]
    have hCrMul : ∀ (k : Fin 4) (A : Matrix (Fin 16) (Fin 16) ℤ) (m n : Fin 16),
        (fockCreateZ k * A) m n =
          if (m.val / 2 ^ k.val) % 2 = 1 then
            jwParitySign k m.val * A (Fin.ofNat 16 (m.val - 2 ^ k.val)) n
          else 0 := by
      intro k A m n
      simp only [Matrix.mul_apply, fockCreateZ, fockAnnihZ, Matrix.transpose_apply, Matrix.of_apply]
      by_cases hm : (m.val / 2 ^ k.val) % 2 = 1
      · simp only [hm, ↓reduceIte]
        have hlt := (hbitSub k m hm).1
        have hadd := (hbitSub k m hm).2
        have hval : (Fin.ofNat 16 (m.val - 2 ^ k.val)).val = m.val - 2 ^ k.val :=
          Nat.mod_eq_of_lt hlt
        rw [Finset.sum_eq_single (Fin.ofNat 16 (m.val - 2 ^ k.val))]
        · simp only [hval, hadd, and_self, ↓reduceIte]
        · intro j _ hj
          have hne : j.val + 2 ^ k.val ≠ m.val := fun heq =>
            hj (Fin.ext (by rw [hval]; omega))
          simp [hne]
        · intro h; exact (h (Finset.mem_univ _)).elim
      · simp only [hm, ↓reduceIte]
        refine Finset.sum_eq_zero fun j _ => ?_
        simp
    have hHopEntry : ∀ (u v : Fin 4) (m n : Fin 16),
        fockHopHZ u v m n =
          (if (m.val / 2 ^ u.val) % 2 = 1 then
            jwParitySign u m.val * fockAnnihZ v (Fin.ofNat 16 (m.val - 2 ^ u.val)) n
          else 0) +
          (if (m.val / 2 ^ v.val) % 2 = 1 then
            jwParitySign v m.val * fockAnnihZ u (Fin.ofNat 16 (m.val - 2 ^ v.val)) n
          else 0) := by
      intro u v m n
      simp only [fockHopHZ, Matrix.add_apply, hCrMul]
    have hHopSq : ∀ e ∈ ([(0, 1), (1, 2), (2, 3), (3, 0)] : List (Fin 4 × Fin 4)),
        fockHopHZ e.1 e.2 * fockHopHZ e.1 e.2 =
          Matrix.of fun m n : Fin 16 =>
            if m = n ∧ (m.val / 2 ^ e.1.val) % 2 ≠ (m.val / 2 ^ e.2.val) % 2 then (1 : ℤ) else 0 := by
      intro e he; ext m n
      simp only [fockHopHZ, add_mul, Matrix.mul_assoc, Matrix.add_apply, hCrMul, hAnMul,
        Matrix.of_apply]
      revert e he m n; decide
    have hcar1Z : ∀ u v : Fin 4,
        fockAnnihZ u * fockCreateZ v + fockCreateZ v * fockAnnihZ u =
          if u = v then 1 else 0 := by
      intro u v; ext m n
      have hrhs : (if u = v then (1 : Matrix (Fin 16) (Fin 16) ℤ) else 0) m n =
          if u = v ∧ m = n then 1 else 0 := by
        by_cases huv : u = v <;> by_cases hmn : m = n <;> simp [huv, hmn, Matrix.one_apply]
      rw [hrhs]
      clear hrhs
      simp only [Matrix.add_apply, hAnMul, hCrMul]
      revert u v m n; decide
    have hcar2Z : ∀ u v : Fin 4,
        fockAnnihZ u * fockAnnihZ v + fockAnnihZ v * fockAnnihZ u = 0 := by
      intro u v; ext m n
      simp only [Matrix.add_apply, hAnMul, Matrix.zero_apply]
      revert u v m n; decide
    have hH3Z : ∀ e ∈ ([(0, 1), (1, 2), (2, 3), (3, 0)] : List (Fin 4 × Fin 4)),
        fockHopHZ e.1 e.2 * fockHopHZ e.1 e.2 * fockHopHZ e.1 e.2 = fockHopHZ e.1 e.2 ∧
        (fockHopHZ e.1 e.2)ᵀ = fockHopHZ e.1 e.2 := by
      intro e he
      constructor
      · rw [hHopSq e he]
        ext m n
        simp only [Matrix.mul_apply, Matrix.of_apply]
        rw [Finset.sum_eq_single m]
        · simp only [true_and, hHopEntry]
          revert e he m n; decide
        · intro j _ hj; simp [Ne.symm hj]
        · intro h; exact (h (Finset.mem_univ m)).elim
      · ext m n
        simp only [Matrix.transpose_apply, hHopEntry]
        revert e he m n; decide
    refine ⟨?_, ?_, ?_⟩
    · intro u v
      have h := congrArg (fun M : Matrix (Fin 16) (Fin 16) ℤ => M.map (Int.cast : ℤ → ℂ))
        (hcar1Z u v)
      ext m n
      have hmn := congrFun (congrFun h m) n
      simp only [fockAnnih_eq_cast, fockCreate_eq_cast, Matrix.add_apply, Matrix.mul_apply,
        Matrix.map_apply] at hmn ⊢
      by_cases huv : u = v
      · subst huv; simp only [↓reduceIte, Matrix.one_apply] at hmn ⊢
        simpa [Int.cast_add, Int.cast_sum, Int.cast_mul] using hmn
      · simp only [huv, ↓reduceIte, Matrix.zero_apply] at hmn ⊢
        simpa [Int.cast_add, Int.cast_sum, Int.cast_mul] using hmn
    · intro u v
      have h := congrArg (fun M : Matrix (Fin 16) (Fin 16) ℤ => M.map (Int.cast : ℤ → ℂ))
        (hcar2Z u v)
      ext m n
      have hmn := congrFun (congrFun h m) n
      simp only [fockAnnih_eq_cast, Matrix.add_apply, Matrix.mul_apply, Matrix.map_apply,
        Matrix.zero_apply] at hmn ⊢
      simpa [Int.cast_add, Int.cast_sum, Int.cast_mul] using hmn
    · intro e he
      have hZ := hH3Z e he
      have hH3 : fockHopH e.1 e.2 * fockHopH e.1 e.2 * fockHopH e.1 e.2 = fockHopH e.1 e.2 := by
        have h := congrArg (fun M : Matrix (Fin 16) (Fin 16) ℤ => M.map (Int.cast : ℤ → ℂ)) hZ.1
        ext m n
        have hmn := congrFun (congrFun h m) n
        simp only [fockHopH_eq_cast, Matrix.mul_apply, Matrix.map_apply] at hmn ⊢
        simpa [Int.cast_sum, Int.cast_mul] using hmn
      have hHherm : (fockHopH e.1 e.2)ᴴ = fockHopH e.1 e.2 := by
        have h := congrArg (fun M : Matrix (Fin 16) (Fin 16) ℤ => M.map (Int.cast : ℤ → ℂ)) hZ.2
        ext m n
        have hmn := congrFun (congrFun h m) n
        simp only [fockHopH_eq_cast, Matrix.conjTranspose_apply, Matrix.transpose_apply,
          Matrix.map_apply] at hmn ⊢
        simpa using hmn
      refine ⟨hH3, hHherm, ?_⟩
      intro θ
      set H := fockHopH e.1 e.2
      have hH4 : H * H * (H * H) = H * H := by
        calc H * H * (H * H) = (H * H * H) * H := by simp [Matrix.mul_assoc]
          _ = H * H := by rw [hH3]
      have hsc1 : star ((Real.cos θ - 1 : ℝ) : ℂ) = ((Real.cos θ - 1 : ℝ) : ℂ) := by
        rw [Complex.star_def, Complex.conj_ofReal]
      have hsc2 : star (-Complex.I * (Real.sin θ : ℂ)) = Complex.I * (Real.sin θ : ℂ) := by
        simp only [star_mul', star_neg, Complex.star_def, Complex.conj_I, Complex.conj_ofReal]; ring
      have hWH : (fockSwapGate e.1 e.2 θ)ᴴ =
          (1 : Matrix (Fin 16) (Fin 16) ℂ) +
          ((Real.cos θ - 1 : ℝ) : ℂ) • (H * H) +
          (Complex.I * (Real.sin θ : ℂ)) • H := by
        change ((1 : Matrix (Fin 16) (Fin 16) ℂ) + ((Real.cos θ - 1 : ℝ) : ℂ) • (H * H) +
            (-Complex.I * (Real.sin θ : ℂ)) • H)ᴴ = _
        simp only [Matrix.conjTranspose_add, Matrix.conjTranspose_one,
          Matrix.conjTranspose_smul, Matrix.conjTranspose_mul, hHherm, hsc1, hsc2]
      rw [hWH]
      change ((1 : Matrix (Fin 16) (Fin 16) ℂ) + ((Real.cos θ - 1 : ℝ) : ℂ) • (H * H) +
            (Complex.I * (Real.sin θ : ℂ)) • H) *
          ((1 : Matrix (Fin 16) (Fin 16) ℂ) + ((Real.cos θ - 1 : ℝ) : ℂ) • (H * H) +
            (-Complex.I * (Real.sin θ : ℂ)) • H) = 1
      have hcs : ((Real.cos θ - 1 : ℝ) : ℂ) + ((Real.cos θ - 1 : ℝ) : ℂ) +
          ((Real.cos θ - 1 : ℝ) : ℂ) * ((Real.cos θ - 1 : ℝ) : ℂ) +
          (Complex.I * (Real.sin θ : ℂ)) * (-Complex.I * (Real.sin θ : ℂ)) = 0 := by
        have h := Real.cos_sq_add_sin_sq θ
        have hc : (Real.cos θ : ℂ) ^ 2 + (Real.sin θ : ℂ) ^ 2 = 1 := by exact_mod_cast h
        simp only [Complex.ofReal_sub, Complex.ofReal_one]
        linear_combination hc - (Real.sin θ : ℂ) ^ 2 * hI2
      have hlin : (-Complex.I * (Real.sin θ : ℂ)) + (Complex.I * (Real.sin θ : ℂ)) +
          ((Real.cos θ - 1 : ℝ) : ℂ) * (-Complex.I * (Real.sin θ : ℂ)) +
          (Complex.I * (Real.sin θ : ℂ)) * ((Real.cos θ - 1 : ℝ) : ℂ) = 0 := by ring
      have hHH : H * (H * H) = H := by rw [← Matrix.mul_assoc, hH3]
      have hcomm1 : (-Complex.I * (Real.sin θ : ℂ)) * ((Real.cos θ - 1 : ℝ) : ℂ) =
          ((Real.cos θ - 1 : ℝ) : ℂ) * (-Complex.I * (Real.sin θ : ℂ)) := by ring
      have hcomm2 : ((Real.cos θ - 1 : ℝ) : ℂ) * (Complex.I * (Real.sin θ : ℂ)) =
          (Complex.I * (Real.sin θ : ℂ)) * ((Real.cos θ - 1 : ℝ) : ℂ) := by ring
      have hcomm3 : (-Complex.I * (Real.sin θ : ℂ)) * (Complex.I * (Real.sin θ : ℂ)) =
          (Complex.I * (Real.sin θ : ℂ)) * (-Complex.I * (Real.sin θ : ℂ)) := by ring
      have hexp :
          ((1 : Matrix (Fin 16) (Fin 16) ℂ) + ((Real.cos θ - 1 : ℝ) : ℂ) • (H * H) +
            (Complex.I * (Real.sin θ : ℂ)) • H) *
          ((1 : Matrix (Fin 16) (Fin 16) ℂ) + ((Real.cos θ - 1 : ℝ) : ℂ) • (H * H) +
            (-Complex.I * (Real.sin θ : ℂ)) • H) =
          1 + (((Real.cos θ - 1 : ℝ) : ℂ) + ((Real.cos θ - 1 : ℝ) : ℂ) +
              ((Real.cos θ - 1 : ℝ) : ℂ) * ((Real.cos θ - 1 : ℝ) : ℂ) +
              (Complex.I * (Real.sin θ : ℂ)) * (-Complex.I * (Real.sin θ : ℂ))) • (H * H) +
            ((-Complex.I * (Real.sin θ : ℂ)) + (Complex.I * (Real.sin θ : ℂ)) +
              ((Real.cos θ - 1 : ℝ) : ℂ) * (-Complex.I * (Real.sin θ : ℂ)) +
              (Complex.I * (Real.sin θ : ℂ)) * ((Real.cos θ - 1 : ℝ) : ℂ)) • H := by
        simp only [add_mul, mul_add, one_mul, mul_one, Matrix.smul_mul, Matrix.mul_smul,
          smul_smul, hH4, hH3, hHH, hcomm1, hcomm2, hcomm3, add_smul]
        abel
      rw [hexp, hcs, hlin, zero_smul, zero_smul, add_zero, add_zero]
  · constructor
    · -- At θ = π/2, cos(π/2) = 0, sin(π/2) = 1, so W(π/2) = (I - H²) - i H.
      -- Use non-dependent Fin.ofNat sparse action so Ubraid evaluates in < 5ms!
      intro Ubraid
      have hbitAdd : ∀ (k : Fin 4) (m : Fin 16), (m.val / 2 ^ k.val) % 2 = 0 →
          m.val + 2 ^ k.val < 16 ∧ ((m.val + 2 ^ k.val) / 2 ^ k.val) % 2 = 1 := by decide
      have hbitSub : ∀ (k : Fin 4) (m : Fin 16), (m.val / 2 ^ k.val) % 2 = 1 →
          m.val - 2 ^ k.val < 16 ∧ (m.val - 2 ^ k.val) + 2 ^ k.val = m.val := by decide
      have hbitZero : ∀ (k : Fin 4) (m j : Fin 16), (m.val / 2 ^ k.val) % 2 ≠ 0 →
          ¬((j.val / 2 ^ k.val) % 2 = 1 ∧ m.val + 2 ^ k.val = j.val) := by decide
      have hAnMul : ∀ (k : Fin 4) (v : Fin 16 → ℤ) (m : Fin 16),
          (fockAnnihZ k).mulVec v m =
            if (m.val / 2 ^ k.val) % 2 = 0 then
              jwParitySign k (m.val + 2 ^ k.val) * v (Fin.ofNat 16 (m.val + 2 ^ k.val))
            else 0 := by
        intro k v m
        simp only [Matrix.mulVec, dotProduct, fockAnnihZ, Matrix.of_apply]
        by_cases hm : (m.val / 2 ^ k.val) % 2 = 0
        · simp only [hm, ↓reduceIte]
          have hlt := (hbitAdd k m hm).1
          have hbit := (hbitAdd k m hm).2
          have hval : (Fin.ofNat 16 (m.val + 2 ^ k.val)).val = m.val + 2 ^ k.val :=
            Nat.mod_eq_of_lt hlt
          rw [Finset.sum_eq_single (Fin.ofNat 16 (m.val + 2 ^ k.val))]
          · simp only [hval, hbit, and_self, ↓reduceIte]
          · intro j _ hj
            have hne : m.val + 2 ^ k.val ≠ j.val := fun heq => hj (Fin.ext (by rw [hval, heq]))
            simp [hne]
          · intro h; exact (h (Finset.mem_univ _)).elim
        · simp only [hm, ↓reduceIte]
          refine Finset.sum_eq_zero fun j _ => ?_
          simp [hbitZero k m j hm]
      have hCrMul : ∀ (k : Fin 4) (v : Fin 16 → ℤ) (m : Fin 16),
          (fockCreateZ k).mulVec v m =
            if (m.val / 2 ^ k.val) % 2 = 1 then
              jwParitySign k m.val * v (Fin.ofNat 16 (m.val - 2 ^ k.val))
            else 0 := by
        intro k v m
        simp only [Matrix.mulVec, dotProduct, fockCreateZ, fockAnnihZ, Matrix.transpose_apply,
          Matrix.of_apply]
        by_cases hm : (m.val / 2 ^ k.val) % 2 = 1
        · simp only [hm, ↓reduceIte]
          have hlt := (hbitSub k m hm).1
          have hadd := (hbitSub k m hm).2
          have hval : (Fin.ofNat 16 (m.val - 2 ^ k.val)).val = m.val - 2 ^ k.val :=
            Nat.mod_eq_of_lt hlt
          rw [Finset.sum_eq_single (Fin.ofNat 16 (m.val - 2 ^ k.val))]
          · simp only [hval, hadd, and_self, ↓reduceIte]
          · intro j _ hj
            have hne : j.val + 2 ^ k.val ≠ m.val := fun heq =>
              hj (Fin.ext (by rw [hval]; omega))
            simp [hne]
          · intro h; exact (h (Finset.mem_univ _)).elim
        · simp only [hm, ↓reduceIte]
          refine Finset.sum_eq_zero fun j _ => ?_
          simp
      -- Non-dependent sparse hop action on a vector w : Fin 16 → ℤ (zero Fin 16 sums!)
      let hopVec (u v : Fin 4) (w : Fin 16 → ℤ) (m : Fin 16) : ℤ :=
        (if (m.val / 2 ^ u.val) % 2 = 1 then
          let i1 := Fin.ofNat 16 (m.val - 2 ^ u.val)
          jwParitySign u m.val *
            (if (i1.val / 2 ^ v.val) % 2 = 0 then
              jwParitySign v (i1.val + 2 ^ v.val) * w (Fin.ofNat 16 (i1.val + 2 ^ v.val))
            else 0)
        else 0) +
        (if (m.val / 2 ^ v.val) % 2 = 1 then
          let i1 := Fin.ofNat 16 (m.val - 2 ^ v.val)
          jwParitySign v m.val *
            (if (i1.val / 2 ^ u.val) % 2 = 0 then
              jwParitySign u (i1.val + 2 ^ u.val) * w (Fin.ofNat 16 (i1.val + 2 ^ u.val))
            else 0)
        else 0)
      have hHopVec : ∀ (u v : Fin 4) (w : Fin 16 → ℤ) (m : Fin 16),
          (fockHopHZ u v).mulVec w m = hopVec u v w m := by
        intro u v w m
        simp only [fockHopHZ, Matrix.add_mulVec, Pi.add_apply, ← Matrix.mulVec_mulVec, hCrMul,
          hAnMul, hopVec]
      -- For u ≠ v, (I - H²) w = (I - H(H w)) = w - hopVec u v (hopVec u v w)
      let stepZ (u v : Fin 4) (re im : Fin 16 → ℤ) : (Fin 16 → ℤ) × (Fin 16 → ℤ) :=
        (fun m => re m - hopVec u v (hopVec u v re) m + hopVec u v im m,
         fun m => im m - hopVec u v (hopVec u v im) m - hopVec u v re m)
      have hstep : ∀ (u v : Fin 4) (re im : Fin 16 → ℤ) (m : Fin 16),
          (fockSwapGate u v (Real.pi / 2)).mulVec (fun n => (re n : ℂ) + Complex.I * (im n : ℂ)) m =
            ((stepZ u v re im).1 m : ℂ) + Complex.I * ((stepZ u v re im).2 m : ℂ) := by
        intro u v re im m
        have hmv_cast : ∀ (M : Matrix (Fin 16) (Fin 16) ℤ) (w : Fin 16 → ℤ) (k : Fin 16),
            (M.map (Int.cast : ℤ → ℂ)).mulVec (fun n => (w n : ℂ)) k = (M.mulVec w k : ℂ) := by
          intro M w k; simp [Matrix.mulVec, dotProduct]
        have hmv_lin : ∀ (M : Matrix (Fin 16) (Fin 16) ℤ) (a b : Fin 16 → ℤ) (k : Fin 16),
            (M.map (Int.cast : ℤ → ℂ)).mulVec (fun n => (a n : ℂ) + Complex.I * (b n : ℂ)) k =
              (M.mulVec a k : ℂ) + Complex.I * (M.mulVec b k : ℂ) := by
          intro M a b k
          have hsplit : (fun n => (a n : ℂ) + Complex.I * (b n : ℂ)) =
              (fun n => (a n : ℂ)) + Complex.I • (fun n => (b n : ℂ)) := by
            ext n; simp [Pi.add_apply, Pi.smul_apply]
          rw [hsplit, Matrix.mulVec_add, Matrix.mulVec_smul, Pi.add_apply, Pi.smul_apply,
            hmv_cast, hmv_cast, smul_eq_mul]
        simp only [fockSwapGate, Real.cos_pi_div_two, Real.sin_pi_div_two, fockHopH_eq_cast,
          Matrix.add_mulVec, Matrix.one_mulVec, Matrix.smul_mulVec, Pi.add_apply, Pi.smul_apply,
          smul_eq_mul, zero_sub, Complex.ofReal_neg, Complex.ofReal_one, mul_one,
          ← Matrix.mulVec_mulVec]
        rw [show ((fockHopHZ u v).map (Int.cast : ℤ → ℂ)).mulVec
              (fun n => (re n : ℂ) + Complex.I * (im n : ℂ)) =
              fun x => ((fockHopHZ u v).mulVec re x : ℂ) +
                Complex.I * ((fockHopHZ u v).mulVec im x : ℂ) from
            funext (hmv_lin (fockHopHZ u v) re im)]
        rw [hmv_lin (fockHopHZ u v)]
        have hhv1 : (fockHopHZ u v).mulVec re = hopVec u v re := funext (hHopVec u v re)
        have hhv2 : (fockHopHZ u v).mulVec im = hopVec u v im := funext (hHopVec u v im)
        simp only [hhv1, hhv2, hHopVec, stepZ, Int.cast_add, Int.cast_sub]
        linear_combination -((hopVec u v im m : ℂ) * hI2)
      let e5 : Fin 16 → ℤ := fun m => if m = 5 then 1 else 0
      let z0 : Fin 16 → ℤ := fun _ => 0
      let s1 := stepZ 0 1 e5 z0
      let s2 := stepZ 2 3 s1.1 s1.2
      let s3 := stepZ 1 2 s2.1 s2.2
      let s4 := stepZ 3 0 s3.1 s3.2
      have hs4_re : s4.1 5 = -1 ∧ ∀ m : Fin 16, m ≠ 5 → s4.1 m = 0 := by decide
      have hs4_im : ∀ m : Fin 16, s4.2 m = 0 := by decide
      have hcol : ∀ m : Fin 16, Ubraid m (5 : Fin 16) =
          (s4.1 m : ℂ) + Complex.I * (s4.2 m : ℂ) := by
        intro m
        have h5 : (fun n : Fin 16 => (e5 n : ℂ) + Complex.I * (z0 n : ℂ)) = Pi.single 5 1 := by
          ext n; simp only [e5, z0, Pi.single_apply]
          by_cases hn : n = 5 <;> simp [hn]
        have hmv : Ubraid m 5 = (Ubraid.mulVec (Pi.single 5 1)) m := by
          simp [Matrix.mulVec_single]
        rw [hmv, ← h5]
        simp only [Ubraid, ← Matrix.mulVec_mulVec]
        rw [show (fockSwapGate 0 1 (Real.pi / 2)).mulVec
              (fun n => (e5 n : ℂ) + Complex.I * (z0 n : ℂ)) =
              fun x => (s1.1 x : ℂ) + Complex.I * (s1.2 x : ℂ) from funext (hstep 0 1 e5 z0)]
        rw [show (fockSwapGate 2 3 (Real.pi / 2)).mulVec
              (fun n => (s1.1 n : ℂ) + Complex.I * (s1.2 n : ℂ)) =
              fun x => (s2.1 x : ℂ) + Complex.I * (s2.2 x : ℂ) from funext (hstep 2 3 s1.1 s1.2)]
        rw [show (fockSwapGate 1 2 (Real.pi / 2)).mulVec
              (fun n => (s2.1 n : ℂ) + Complex.I * (s2.2 n : ℂ)) =
              fun x => (s3.1 x : ℂ) + Complex.I * (s3.2 x : ℂ) from funext (hstep 1 2 s2.1 s2.2)]
        exact hstep 3 0 s3.1 s3.2 m
      constructor
      · rw [hcol 5, hs4_re.1, hs4_im 5]; simp
      · intro m hm; rw [hcol m, hs4_re.2 m hm, hs4_im m]; simp
    · intro α ψ hanti x
      have h := hanti x x
      -- ψ x x = - ψ x x => 2 * ψ x x = 0 => ψ x x = 0
      have h2 : (2 : ℂ) * ψ x x = 0 := by linear_combination h
      exact (mul_eq_zero.mp h2).resolve_left (by norm_num)

/-!
## Section 3: Dynamical Radiative Radial Symmetry Breaking on the `2I` Brillouin Zone
(Theorem 2.4)
-/

/-- One-loop discrete Coleman--Weinberg effective potential `V_eff(r)` on a finite Brillouin zone
`K2 : ι → ℝ` (`K2 k > 0`) with top quark (`n_f = 12`), electroweak bosons (`n_W = 6`, `n_Z = 3`),
and radial/Goldstone scalar fluctuations (`n_h = 1`, `n_G = 3`) (Theorem 2.4). -/
noncomputable def discreteVeff {ι : Type*} [Fintype ι] (V : ℝ) (K2 : ι → ℝ)
    (m0_sq lam yt g2 gY r : ℝ) : ℝ :=
  (1 / 2) * m0_sq * r ^ 2 + (1 / 4) * lam * r ^ 4 +
  (1 / (2 * V)) * ∑ k : ι,
    (6 * (Real.sqrt (K2 k + (1 / 4) * g2 ^ 2 * r ^ 2) - Real.sqrt (K2 k)) +
     3 * (Real.sqrt (K2 k + (1 / 4) * (g2 ^ 2 + gY ^ 2) * r ^ 2) - Real.sqrt (K2 k)) +
     1 * (Real.sqrt (K2 k + 3 * lam * r ^ 2) - Real.sqrt (K2 k)) +
     3 * (Real.sqrt (K2 k + lam * r ^ 2) - Real.sqrt (K2 k)) -
     12 * (Real.sqrt (K2 k + (1 / 2) * yt ^ 2 * r ^ 2) - Real.sqrt (K2 k)))

/-- Critical bare mass-squared `m_{0,c}²` from Eq. (6) of Paper VII. -/
noncomputable def criticalBareMassSq {ι : Type*} [Fintype ι] (V : ℝ) (K2 : ι → ℝ)
    (lam yt g2 gY : ℝ) : ℝ :=
  (3 * yt ^ 2 - (3 / 4) * g2 ^ 2 - (3 / 8) * (g2 ^ 2 + gY ^ 2) - 3 * lam) *
    ((1 / V) * ∑ k : ι, (Real.sqrt (K2 k))⁻¹)

/-- Helper: first and second derivative of `f(r) = √(K² + c r²) - √K²` at `r = 0` (`f'(0) = 0`, `f''(0) = c / √K²`). -/
lemma hasDerivAt_sqrt_mode (K2 c : ℝ) (hK2 : 0 < K2) (hc : 0 ≤ c) :
    let f : ℝ → ℝ := fun r => Real.sqrt (K2 + c * r ^ 2) - Real.sqrt K2
    let f' : ℝ → ℝ := fun r => (c * r) / Real.sqrt (K2 + c * r ^ 2)
    (∀ r : ℝ, HasDerivAt f (f' r) r) ∧ HasDerivAt f' (c / Real.sqrt K2) 0 := by
  intro f f'
  have hpos : ∀ r : ℝ, 0 < K2 + c * r ^ 2 := fun r => by positivity
  have hderiv1 : ∀ r : ℝ, HasDerivAt f (f' r) r := by
    intro r
    have hinner : HasDerivAt (fun t : ℝ => K2 + c * t ^ 2) (2 * c * r) r := by
      have h := ((hasDerivAt_pow 2 r).const_mul c).const_add K2
      convert h using 1; ring
    have hsq := (hinner.sqrt (ne_of_gt (hpos r))).sub_const (Real.sqrt K2)
    convert hsq using 1
    simp only [f']; field_simp [ne_of_gt (Real.sqrt_pos.mpr (hpos r))]
  have hderiv2 : HasDerivAt f' (c / Real.sqrt K2) 0 := by
    have hnum : HasDerivAt (fun t : ℝ => c * t) c 0 := by
      simpa using (hasDerivAt_id' (0 : ℝ)).const_mul c
    have hden_in : HasDerivAt (fun t : ℝ => K2 + c * t ^ 2) 0 0 := by
      have h := ((hasDerivAt_pow 2 (0 : ℝ)).const_mul c).const_add K2
      convert h using 1; ring
    have hden := hden_in.sqrt (ne_of_gt (by simpa using hpos 0))
    have hq := hnum.div hden (ne_of_gt (Real.sqrt_pos.mpr (by simpa using hpos 0)))
    convert hq using 1
    simp only [zero_pow (by norm_num : 2 ≠ 0), mul_zero, add_zero, zero_div, sub_zero,
      Real.sq_sqrt (le_of_lt hK2)]
    field_simp [ne_of_gt hK2, ne_of_gt (Real.sqrt_pos.mpr hK2)]
    rw [Real.sq_sqrt (le_of_lt hK2)]
  exact ⟨hderiv1, hderiv2⟩

/-- Helper: origin value, first derivative, and second derivative `V_eff''(0) = m_0² - m_{0,c}²`. -/
lemma discreteVeff_deriv {ι : Type*} [Fintype ι] (V : ℝ) (K2 : ι → ℝ) (m0_sq lam yt g2 gY : ℝ)
    (hV : 0 < V) (hK2 : ∀ k, 0 < K2 k) (hlam : 0 ≤ lam) :
    discreteVeff V K2 m0_sq lam yt g2 gY 0 = 0 ∧
    ∃ V' : ℝ → ℝ,
      (∀ r, HasDerivAt (discreteVeff V K2 m0_sq lam yt g2 gY) (V' r) r) ∧
      V' 0 = 0 ∧
      HasDerivAt V' (m0_sq - criticalBareMassSq V K2 lam yt g2 gY) 0 := by
  constructor
  · simp [discreteVeff]
  · let cw := (1 / 4) * g2 ^ 2
    let cz := (1 / 4) * (g2 ^ 2 + gY ^ 2)
    let ch := 3 * lam
    let cg := lam
    let ct := (1 / 2) * yt ^ 2
    let V' : ℝ → ℝ := fun r =>
      m0_sq * r + lam * r ^ 3 +
      (1 / (2 * V)) * ∑ k : ι,
        (6 * ((cw * r) / Real.sqrt (K2 k + cw * r ^ 2)) +
         3 * ((cz * r) / Real.sqrt (K2 k + cz * r ^ 2)) +
         1 * ((ch * r) / Real.sqrt (K2 k + ch * r ^ 2)) +
         3 * ((cg * r) / Real.sqrt (K2 k + cg * r ^ 2)) -
         12 * ((ct * r) / Real.sqrt (K2 k + ct * r ^ 2)))
    refine ⟨V', ?_, ?_, ?_⟩
    · intro r
      have htree : HasDerivAt (fun x : ℝ => (1 / 2) * m0_sq * x ^ 2 + (1 / 4) * lam * x ^ 4)
          (m0_sq * r + lam * r ^ 3) r := by
        have h1 := ((hasDerivAt_pow 2 r).const_mul ((1 / 2) * m0_sq))
        have h2 := ((hasDerivAt_pow 4 r).const_mul ((1 / 4) * lam))
        convert h1.fun_add h2 using 1; ring
      have hsum : HasDerivAt (fun x : ℝ => ∑ k : ι,
          (6 * (Real.sqrt (K2 k + cw * x ^ 2) - Real.sqrt (K2 k)) +
           3 * (Real.sqrt (K2 k + cz * x ^ 2) - Real.sqrt (K2 k)) +
           1 * (Real.sqrt (K2 k + ch * x ^ 2) - Real.sqrt (K2 k)) +
           3 * (Real.sqrt (K2 k + cg * x ^ 2) - Real.sqrt (K2 k)) -
           12 * (Real.sqrt (K2 k + ct * x ^ 2) - Real.sqrt (K2 k))))
          (∑ k : ι,
            (6 * ((cw * r) / Real.sqrt (K2 k + cw * r ^ 2)) +
             3 * ((cz * r) / Real.sqrt (K2 k + cz * r ^ 2)) +
             1 * ((ch * r) / Real.sqrt (K2 k + ch * r ^ 2)) +
             3 * ((cg * r) / Real.sqrt (K2 k + cg * r ^ 2)) -
             12 * ((ct * r) / Real.sqrt (K2 k + ct * r ^ 2)))) r := by
        apply HasDerivAt.fun_sum
        intro k _
        have hw := (hasDerivAt_sqrt_mode (K2 k) cw (hK2 k) (by positivity)).1 r
        have hz := (hasDerivAt_sqrt_mode (K2 k) cz (hK2 k) (by positivity)).1 r
        have hh := (hasDerivAt_sqrt_mode (K2 k) ch (hK2 k) (by positivity)).1 r
        have hg := (hasDerivAt_sqrt_mode (K2 k) cg (hK2 k) (by positivity)).1 r
        have ht := (hasDerivAt_sqrt_mode (K2 k) ct (hK2 k) (by positivity)).1 r
        exact ((((hw.const_mul 6).fun_add (hz.const_mul 3)).fun_add (hh.const_mul 1)).fun_add
          (hg.const_mul 3)).fun_sub (ht.const_mul 12)
      exact htree.fun_add (hsum.const_mul (1 / (2 * V)))
    · simp [V']
    · have htree' : HasDerivAt (fun x : ℝ => m0_sq * x + lam * x ^ 3) m0_sq 0 := by
        have h1 := (hasDerivAt_id' (0 : ℝ)).const_mul m0_sq
        have h2 := (hasDerivAt_pow 3 (0 : ℝ)).const_mul lam
        convert h1.fun_add h2 using 1; ring
      have hsum' : HasDerivAt (fun x : ℝ => ∑ k : ι,
          (6 * ((cw * x) / Real.sqrt (K2 k + cw * x ^ 2)) +
           3 * ((cz * x) / Real.sqrt (K2 k + cz * x ^ 2)) +
           1 * ((ch * x) / Real.sqrt (K2 k + ch * x ^ 2)) +
           3 * ((cg * x) / Real.sqrt (K2 k + cg * x ^ 2)) -
           12 * ((ct * x) / Real.sqrt (K2 k + ct * x ^ 2))))
          (∑ k : ι,
            (6 * (cw / Real.sqrt (K2 k)) + 3 * (cz / Real.sqrt (K2 k)) +
             1 * (ch / Real.sqrt (K2 k)) + 3 * (cg / Real.sqrt (K2 k)) -
             12 * (ct / Real.sqrt (K2 k)))) 0 := by
        apply HasDerivAt.fun_sum
        intro k _
        have hw := (hasDerivAt_sqrt_mode (K2 k) cw (hK2 k) (by positivity)).2
        have hz := (hasDerivAt_sqrt_mode (K2 k) cz (hK2 k) (by positivity)).2
        have hh := (hasDerivAt_sqrt_mode (K2 k) ch (hK2 k) (by positivity)).2
        have hg := (hasDerivAt_sqrt_mode (K2 k) cg (hK2 k) (by positivity)).2
        have ht := (hasDerivAt_sqrt_mode (K2 k) ct (hK2 k) (by positivity)).2
        exact ((((hw.const_mul 6).fun_add (hz.const_mul 3)).fun_add (hh.const_mul 1)).fun_add
          (hg.const_mul 3)).fun_sub (ht.const_mul 12)
      have hfull' := htree'.fun_add (hsum'.const_mul (1 / (2 * V)))
      convert hfull' using 1
      simp only [criticalBareMassSq, cw, cz, ch, cg, ct]
      have hrew : (∑ k : ι,
          (6 * ((1 / 4) * g2 ^ 2 / Real.sqrt (K2 k)) +
           3 * ((1 / 4) * (g2 ^ 2 + gY ^ 2) / Real.sqrt (K2 k)) +
           1 * (3 * lam / Real.sqrt (K2 k)) +
           3 * (lam / Real.sqrt (K2 k)) -
           12 * ((1 / 2) * yt ^ 2 / Real.sqrt (K2 k)))) =
          -(2 * (3 * yt ^ 2 - (3 / 4) * g2 ^ 2 - (3 / 8) * (g2 ^ 2 + gY ^ 2) - 3 * lam)) *
            ∑ k : ι, (Real.sqrt (K2 k))⁻¹ := by
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun k _ => ?_
        field_simp [ne_of_gt (Real.sqrt_pos.mpr (hK2 k))]
        ring
      rw [hrew]
      field_simp [ne_of_gt hV]; ring

/-- **Paper VII, Theorem 2.4 (Top-Driven Radiative Radial Symmetry Breaking on the `2I` Brillouin Zone):**
1. **Exact origin value, first derivative, and curvature (Eq. 6):** For any finite Brillouin zone
   `K2 : ι → ℝ` (`K2 k > 0`), `V > 0`, `λ ≥ 0`, `V_eff(0) = 0`, `V_eff'(0) = 0`, and
   `V_eff''(0) = m_0² - m_{0,c}²` identically.
2. **Standard Model top-quark dominance:** At `(y_t, g_2, g_Y, λ) = (0.995, 0.652, 0.357, 0.129)`,
   `3 y_t² > (9/8) g_2² + (3/8) g_Y² + 3 λ` (`2.970075 > 0.913035`).
3. **Dynamical symmetry breaking (`0 → v_H > 0`):** Whenever `λ > 0` and `0 < m_0² < m_{0,c}²`,
   `V_eff(r) → +∞` as `r → +∞`, and there exists `v_H > 0` achieving a strictly negative global
   minimum `V_eff(v_H) < 0 = V_eff(0)` on `[0, ∞)` (destabilizing `r = 0` dynamically). -/
theorem thm_2_4_radiative_radial_ssb :
    -- (1) Exact origin value, stationarity, and curvature V_eff''(0) = m_0² - m_{0,c}²
    (∀ {ι : Type*} [Fintype ι] (V : ℝ) (K2 : ι → ℝ) (m0_sq lam yt g2 gY : ℝ),
      0 < V → (∀ k, 0 < K2 k) → 0 ≤ lam →
      discreteVeff V K2 m0_sq lam yt g2 gY 0 = 0 ∧
      ∃ V' : ℝ → ℝ,
        (∀ r, HasDerivAt (discreteVeff V K2 m0_sq lam yt g2 gY) (V' r) r) ∧
        V' 0 = 0 ∧
        HasDerivAt V' (m0_sq - criticalBareMassSq V K2 lam yt g2 gY) 0) ∧
    -- (2) Standard Model top dominance over bosonic loop contributions
    ((3 * (0.995 : ℝ) ^ 2 > (9 / 8) * (0.652 : ℝ) ^ 2 + (3 / 8) * (0.357 : ℝ) ^ 2 + 3 * 0.129) ∧
      3 * (0.995 : ℝ) ^ 2 > 2.97 ∧
      (9 / 8) * (0.652 : ℝ) ^ 2 + (3 / 8) * (0.357 : ℝ) ^ 2 + 3 * 0.129 < 0.92) ∧
    -- (3) Global symmetry-breaking minimum v_H > 0 with V_eff(v_H) < 0 whenever λ > 0, m_0² < m_{0,c}²
    (∀ {ι : Type*} [Fintype ι] (V : ℝ) (K2 : ι → ℝ) (m0_sq lam yt g2 gY : ℝ),
      0 < V → (∀ k, 0 < K2 k) → 0 < lam →
      m0_sq < criticalBareMassSq V K2 lam yt g2 gY →
      Filter.Tendsto (discreteVeff V K2 m0_sq lam yt g2 gY) Filter.atTop Filter.atTop ∧
      ∃ v_H : ℝ, 0 < v_H ∧
        discreteVeff V K2 m0_sq lam yt g2 gY v_H < 0 ∧
        ∀ r : ℝ, 0 ≤ r → discreteVeff V K2 m0_sq lam yt g2 gY v_H ≤
          discreteVeff V K2 m0_sq lam yt g2 gY r) := by
  refine ⟨fun V K2 m0_sq lam yt g2 gY hV hK2 hlam =>
      discreteVeff_deriv V K2 m0_sq lam yt g2 gY hV hK2 hlam, by norm_num, ?_⟩
  · intro ι _ V K2 m0_sq lam yt g2 gY hV hK2 hlam hm0
    have hda := discreteVeff_deriv V K2 m0_sq lam yt g2 gY hV hK2 (le_of_lt hlam)
    rcases hda with ⟨hV0, V', hV', hV'0, hV''0⟩
    -- (a) Coercivity: discreteVeff(r) ≥ (1/4) λ r^4 + (1/2) m0_sq r^2 - C r → +∞ as r → +∞
    have hlower : ∃ C : ℝ, 0 ≤ C ∧ ∀ r : ℝ, 0 ≤ r →
        (1 / 4) * lam * r ^ 4 + (1 / 2) * m0_sq * r ^ 2 - C * r ≤
          discreteVeff V K2 m0_sq lam yt g2 gY r := by
      refine ⟨(1 / (2 * V)) * (Fintype.card ι : ℝ) * (12 * (|yt| / Real.sqrt 2)), by positivity, ?_⟩
      intro r hr
      simp only [discreteVeff]
      have hterm : ∀ k : ι,
          -(12 * (|yt| / Real.sqrt 2) * r) ≤
          6 * (Real.sqrt (K2 k + (1 / 4) * g2 ^ 2 * r ^ 2) - Real.sqrt (K2 k)) +
          3 * (Real.sqrt (K2 k + (1 / 4) * (g2 ^ 2 + gY ^ 2) * r ^ 2) - Real.sqrt (K2 k)) +
          1 * (Real.sqrt (K2 k + 3 * lam * r ^ 2) - Real.sqrt (K2 k)) +
          3 * (Real.sqrt (K2 k + lam * r ^ 2) - Real.sqrt (K2 k)) -
          12 * (Real.sqrt (K2 k + (1 / 2) * yt ^ 2 * r ^ 2) - Real.sqrt (K2 k)) := by
        intro k
        have hmono : ∀ c : ℝ, 0 ≤ c → 0 ≤ Real.sqrt (K2 k + c * r ^ 2) - Real.sqrt (K2 k) :=
          fun c hc => sub_nonneg.mpr (Real.sqrt_le_sqrt (by nlinarith [sq_nonneg r]))
        have hsubadd : Real.sqrt (K2 k + (1 / 2) * yt ^ 2 * r ^ 2) - Real.sqrt (K2 k) ≤
            |yt| / Real.sqrt 2 * r := by
          have hle : Real.sqrt (K2 k + (1 / 2) * yt ^ 2 * r ^ 2) ≤
              Real.sqrt (K2 k) + |yt| / Real.sqrt 2 * r := by
            have hnn : 0 ≤ Real.sqrt (K2 k) + |yt| / Real.sqrt 2 * r := by positivity
            rw [← Real.sqrt_sq hnn]
            apply Real.sqrt_le_sqrt
            have h1 : (Real.sqrt (K2 k)) ^ 2 = K2 k := Real.sq_sqrt (le_of_lt (hK2 k))
            have h2 : (|yt| / Real.sqrt 2 * r) ^ 2 = (1 / 2) * yt ^ 2 * r ^ 2 := by
              rw [mul_pow, div_pow, sq_abs, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)]; ring
            have hcross : 0 ≤ 2 * Real.sqrt (K2 k) * (|yt| / Real.sqrt 2 * r) := by positivity
            nlinarith
          linarith
        linarith [hmono ((1 / 4) * g2 ^ 2) (by positivity),
          hmono ((1 / 4) * (g2 ^ 2 + gY ^ 2)) (by positivity),
          hmono (3 * lam) (by positivity), hmono lam (le_of_lt hlam)]
      have hsum_le : -(Fintype.card ι : ℝ) * (12 * (|yt| / Real.sqrt 2) * r) ≤
          ∑ k : ι,
            (6 * (Real.sqrt (K2 k + (1 / 4) * g2 ^ 2 * r ^ 2) - Real.sqrt (K2 k)) +
             3 * (Real.sqrt (K2 k + (1 / 4) * (g2 ^ 2 + gY ^ 2) * r ^ 2) - Real.sqrt (K2 k)) +
             1 * (Real.sqrt (K2 k + 3 * lam * r ^ 2) - Real.sqrt (K2 k)) +
             3 * (Real.sqrt (K2 k + lam * r ^ 2) - Real.sqrt (K2 k)) -
             12 * (Real.sqrt (K2 k + (1 / 2) * yt ^ 2 * r ^ 2) - Real.sqrt (K2 k))) := by
        calc -(Fintype.card ι : ℝ) * (12 * (|yt| / Real.sqrt 2) * r)
            = ∑ _k : ι, -(12 * (|yt| / Real.sqrt 2) * r) := by
              simp [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
          _ ≤ _ := Finset.sum_le_sum fun k _ => hterm k
      have hmul := mul_le_mul_of_nonneg_left hsum_le (by positivity : 0 ≤ 1 / (2 * V))
      linarith
    rcases hlower with ⟨C, hC_nn, hlow⟩
    have htend_low : Filter.Tendsto (fun r : ℝ => (1 / 4) * lam * r ^ 4 + (1 / 2) * m0_sq * r ^ 2 - C * r)
        Filter.atTop Filter.atTop := by
      have hrew : (fun r : ℝ => (1 / 4) * lam * r ^ 4 + (1 / 2) * m0_sq * r ^ 2 - C * r) =
          fun r => r * ((1 / 4) * lam * r ^ 3 + (1 / 2) * m0_sq * r - C) := by ext r; ring
      -- Simpler: for r ≥ R₀, (1/4) λ r^4 + (1/2) m0_sq r^2 - C r ≥ (1/8) λ r^4 → +∞
      have hdom : ∀ᶠ r : ℝ in Filter.atTop,
          (1 / 8) * lam * r ^ 4 ≤ (1 / 4) * lam * r ^ 4 + (1 / 2) * m0_sq * r ^ 2 - C * r := by
        filter_upwards [Filter.eventually_ge_atTop (max 1 (max (8 * |m0_sq| / lam) (16 * C / lam)))] with r hr
        have hr1 : 1 ≤ r := le_trans (le_max_left _ _) hr
        have hrm : 8 * |m0_sq| / lam ≤ r := le_trans (le_trans (le_max_left _ _) (le_max_right _ _)) hr
        have hrc : 16 * C / lam ≤ r := le_trans (le_trans (le_max_right _ _) (le_max_right _ _)) hr
        have h1 : |m0_sq| ≤ (lam / 8) * r := by rw [div_le_iff₀ hlam] at hrm; linarith
        have h2 : C ≤ (lam / 16) * r := by rw [div_le_iff₀ hlam] at hrc; linarith
        have hr2 : r ^ 2 ≤ r ^ 3 := by nlinarith
        have h3 : -(1 / 2) * m0_sq * r ^ 2 ≤ (1 / 16) * lam * r ^ 4 := by
          have hmle : -m0_sq ≤ |m0_sq| := neg_le_abs m0_sq
          have hstep1 : -(1 / 2) * m0_sq * r ^ 2 ≤ (1 / 2) * |m0_sq| * r ^ 2 := by nlinarith [sq_nonneg r]
          have hstep2 : (1 / 2) * |m0_sq| * r ^ 2 ≤ (1 / 16) * lam * r ^ 3 := by nlinarith [sq_nonneg r]
          nlinarith [sq_nonneg r]
        have h4 : C * r ≤ (1 / 16) * lam * r ^ 4 := by
          have hstep1 : C * r ≤ (1 / 16) * lam * r ^ 2 := by nlinarith
          nlinarith [sq_nonneg r]
        linarith
      exact Filter.tendsto_atTop_mono' Filter.atTop hdom
        ((Filter.tendsto_pow_atTop (by norm_num : 4 ≠ 0)).const_mul_atTop (by positivity))
    have htend : Filter.Tendsto (discreteVeff V K2 m0_sq lam yt g2 gY) Filter.atTop Filter.atTop := by
      refine Filter.tendsto_atTop_mono' Filter.atTop ?_ htend_low
      filter_upwards [Filter.eventually_ge_atTop (0 : ℝ)] with r hr
      exact hlow r hr
    refine ⟨htend, ?_⟩
    -- (b) Strict negativity near r = 0 from V'(0) = 0 and V''(0) < 0
    have hneg_exists : ∃ r₀ : ℝ, 0 < r₀ ∧ discreteVeff V K2 m0_sq lam yt g2 gY r₀ < 0 := by
      have hV''_neg : m0_sq - criticalBareMassSq V K2 lam yt g2 gY < 0 := by linarith
      -- Since HasDerivAt V' (V''0) 0 and V''0 < 0, V'(r) < V'(0) = 0 for small r > 0!
      have hslope : Filter.Tendsto (fun r : ℝ => (V' r - V' 0) / r) (nhdsWithin 0 (Set.Ioi 0))
          (nhds (m0_sq - criticalBareMassSq V K2 lam yt g2 gY)) := by
        have h := hV''0.hasDerivWithinAt (s := Set.Ioi 0)
        rw [hasDerivWithinAt_iff_tendsto_slope] at h
        rw [show Set.Ioi (0 : ℝ) \ {0} = Set.Ioi 0 by
          ext x; simp only [Set.mem_sdiff, Set.mem_Ioi, Set.mem_singleton_iff, and_iff_left_iff_imp]
          exact fun hx => ne_of_gt hx] at h
        refine h.congr fun r => ?_
        simp [slope_def_field]
      have hev : ∀ᶠ r in nhdsWithin 0 (Set.Ioi 0), (V' r - V' 0) / r < 0 :=
        hslope.eventually (gt_mem_nhds hV''_neg)
      rw [eventually_nhdsWithin_iff, Metric.eventually_nhds_iff] at hev
      rcases hev with ⟨δ, hδ, hδ_prop⟩
      have hlt : ∀ r ∈ Set.Ioo (0 : ℝ) δ, V' r < 0 := by
        intro r ⟨hr0, hrδ⟩
        have hmem : dist r (0 : ℝ) < δ := by
          rw [Real.dist_eq, sub_zero, abs_of_pos hr0]; exact hrδ
        have hq := hδ_prop hmem hr0
        rw [hV'0, sub_zero, div_lt_iff₀ hr0, zero_mul] at hq
        exact hq
      -- By MVT on [0, δ/2], V_eff(δ/2) - V_eff(0) = V'(c) * (δ/2) < 0!
      have hhalf : 0 < δ / 2 := half_pos hδ
      have hcont : ContinuousOn (discreteVeff V K2 m0_sq lam yt g2 gY) (Set.Icc 0 (δ / 2)) :=
        fun x _ => (hV' x).continuousAt.continuousWithinAt
      have hdiff : ∀ x ∈ Set.Ioo 0 (δ / 2),
          HasDerivAt (discreteVeff V K2 m0_sq lam yt g2 gY) (V' x) x := fun x _ => hV' x
      rcases exists_hasDerivAt_eq_slope (discreteVeff V K2 m0_sq lam yt g2 gY) V' hhalf hcont hdiff with
        ⟨c, ⟨hc0, hc1⟩, hslope_eq⟩
      have hVc_neg : V' c < 0 := hlt c ⟨hc0, lt_trans hc1 (half_lt_self hδ)⟩
      rw [hV0, sub_zero, sub_zero, eq_div_iff (ne_of_gt hhalf)] at hslope_eq
      refine ⟨δ / 2, hhalf, ?_⟩
      nlinarith
    rcases hneg_exists with ⟨r₀, hr₀_pos, hr₀_neg⟩
    -- (c) Global minimum on [0, ∞): pick R > r₀ so V_eff(r) ≥ 0 for all r ≥ R, then use compactness of [0, R]
    have hev0 : ∀ᶠ r in Filter.atTop, 0 ≤ discreteVeff V K2 m0_sq lam yt g2 gY r :=
      htend.eventually (Filter.eventually_ge_atTop 0)
    rw [Filter.eventually_atTop] at hev0
    rcases hev0 with ⟨R₁, hR₁⟩
    let R := max R₁ r₀
    have hR_ge_r₀ : r₀ ≤ R := le_max_right _ _
    have hR_ge_0 : 0 ≤ R := le_trans (le_of_lt hr₀_pos) hR_ge_r₀
    have hcont_all : Continuous (discreteVeff V K2 m0_sq lam yt g2 gY) :=
      continuous_iff_continuousAt.mpr fun x => (hV' x).continuousAt
    have hcomp : IsCompact (Set.Icc (0 : ℝ) R) := isCompact_Icc
    have hne : (Set.Icc (0 : ℝ) R).Nonempty := ⟨0, le_refl 0, hR_ge_0⟩
    rcases hcomp.exists_isMinOn hne hcont_all.continuousOn with ⟨v_H, hv_mem, hv_min⟩
    have hv_le_r₀ : discreteVeff V K2 m0_sq lam yt g2 gY v_H ≤
        discreteVeff V K2 m0_sq lam yt g2 gY r₀ :=
      hv_min ⟨le_of_lt hr₀_pos, hR_ge_r₀⟩
    have hv_neg : discreteVeff V K2 m0_sq lam yt g2 gY v_H < 0 := lt_of_le_of_lt hv_le_r₀ hr₀_neg
    have hv_pos : 0 < v_H := by
      rcases eq_or_lt_of_le hv_mem.1 with h0 | hpos
      · rw [← h0, hV0] at hv_neg; linarith
      · exact hpos
    refine ⟨v_H, hv_pos, hv_neg, ?_⟩
    intro r hr
    by_cases hrR : r ≤ R
    · exact hv_min ⟨hr, hrR⟩
    · have hrR₁ : R₁ ≤ r := le_trans (le_max_left R₁ r₀) (le_of_not_ge hrR)
      exact le_trans (le_of_lt hv_neg) (hR₁ r hrR₁)

/-!
## Section 4: Finite-Group Spectral-Gap Crossover & Migdal--Kadanoff RG
(Theorem 2.5)
-/

/-- Fundamental character transfer ratio `u_H(β) = c_F(β) / c_1(β)` for any finite group indexed
by `ι` with trace-gap profile `s : ι → ℝ` (`s i = 1 - Re χ_F(g_i) / N`, `s i₀ = 0`). -/
noncomputable def transferRatioU {ι : Type*} [Fintype ι] (s : ι → ℝ) (β : ℝ) : ℝ :=
  (∑ i : ι, (1 - s i) * Real.exp (-β * s i)) / (∑ i : ι, Real.exp (-β * s i))

/-- **Paper VII, Theorem 2.5 (Finite-Group Spectral-Gap Crossover and Channel-Melting Necessity):**
1. **Exact `2I` `5`-design (`11`-moment) Taylor agreement at melted `β`:** For all `n ≤ 10`, the
   `n`-th Taylor coefficients of `c_1^{2I}(β)` (`∑ (2 h₀)^n`) and `c_F^{2I}(β)` (`∑ (2 h₀)^{n+1}`)
   match continuous `SU(2)` Haar Catalan moments identically (so `u_{2I}(β) - u_{SU(2)}(β) = O(β^{10})`).
2. **Exact exponential freezing asymptotics for any finite subgroup `H ⊂ SU(N)`:** Given any finite
   type `ι` with identity element `i₀` (`s i₀ = 0`) and minimal non-identity gap `Δ > 0`
   (`∀ i ≠ i₀, Δ ≤ s i`), letting `S_min = {i ≠ i₀ | s i = Δ}`:
   - `1 - u_H(β) = (∑_{i ≠ i₀} s_i exp(-β s_i)) / (1 + ∑_{i ≠ i₀} exp(-β s_i))`,
   - `exp(β Δ) · (1 - u_H(β)) → |S_min| · Δ` as `β → +∞`,
   - Exponential freezing strictly outpaces continuous algebraic decay `(N² - 1)/(2 β)`:
     `(1 - u_H(β)) / ((N² - 1)/(2 β)) → 0` as `β → +∞`.
3. **Concrete `2I` gap & channel-melting separation:** `ΔE_min(2I) = 1 - φ/2 ∈ (0.19098, 0.19099)`,
   so Paper I's `d = 4` diluted coupling `β_ch(4) = 18.4615 / 24` lies strictly in the unfrozen
   regime (`β_ch(4) < 1 < ΔE_min(2I)⁻¹`), whereas undiluted `β_tot = 18.4615 > 3 ΔE_min(2I)⁻¹`. -/
theorem thm_2_5_spectral_gap_rg_crossover :
    -- (1) Exact 2I 11-moment Taylor match for both c_1 (n ≤ 10) and c_F (n + 1 ≤ 11)
    (∀ n ∈ Finset.range 11,
      (DiscretePhysics.Paper2.v600List.map fun y => y.x0 ^ n).sum =
        DiscretePhysics.Paper2.GoldenInt.ofInt (120 * DiscretePhysics.Paper6.su2HaarMoment n) ∧
      (DiscretePhysics.Paper2.v600List.map fun y => y.x0 ^ (n + 1)).sum =
        DiscretePhysics.Paper2.GoldenInt.ofInt (120 * DiscretePhysics.Paper6.su2HaarMoment (n + 1))) ∧
    -- (2) General finite-subgroup exponential freezing asymptotics vs. continuous algebraic decay
    (∀ {ι : Type*} [Fintype ι] [DecidableEq ι] (i₀ : ι) (s : ι → ℝ) (Δ : ℝ),
      s i₀ = 0 → 0 < Δ → (∀ i : ι, i ≠ i₀ → Δ ≤ s i) →
      let Smin := Finset.filter (fun i : ι => i ≠ i₀ ∧ s i = Δ) Finset.univ;
      (∀ β : ℝ,
        1 - transferRatioU s β =
          (∑ i ∈ Finset.univ.erase i₀, s i * Real.exp (-β * s i)) /
          (1 + ∑ i ∈ Finset.univ.erase i₀, Real.exp (-β * s i))) ∧
      Filter.Tendsto (fun β : ℝ => Real.exp (β * Δ) * (1 - transferRatioU s β))
        Filter.atTop (nhds ((Smin.card : ℝ) * Δ)) ∧
      (∀ c : ℝ, 0 < c →
        Filter.Tendsto (fun β : ℝ => (1 - transferRatioU s β) / (c / β))
          Filter.atTop (nhds 0))) ∧
    -- (3) Concrete 2I minimal trace gap and channel-melting scale separation
    (let Δ2I : ℝ := 1 - DiscretePhysics.Paper2.phi / 2;
     0.19098 < Δ2I ∧ Δ2I < 0.19099 ∧
     (18.4615 : ℝ) / 24 < 1 ∧ 1 < Δ2I⁻¹ ∧ 3 * Δ2I⁻¹ < 18.4615) := by
  refine ⟨?_, ?_, ?_⟩
  · intro n hn
    have hlt1 : n ∈ Finset.range 12 := Finset.mem_range.mpr (by have := Finset.mem_range.mp hn; omega)
    have hlt2 : n + 1 ∈ Finset.range 12 := Finset.mem_range.mpr (by have := Finset.mem_range.mp hn; omega)
    exact ⟨DiscretePhysics.Paper6.v600_power_sums_upto_12.1 n hlt1,
           DiscretePhysics.Paper6.v600_power_sums_upto_12.1 (n + 1) hlt2⟩
  · intro ι _ _ i₀ s Δ hs0 hΔ hgap Smin
    have hden_eq : ∀ β : ℝ, (∑ i : ι, Real.exp (-β * s i)) =
        1 + ∑ i ∈ Finset.univ.erase i₀, Real.exp (-β * s i) := by
      intro β
      rw [← Finset.add_sum_erase _ _ (Finset.mem_univ i₀), hs0, mul_zero, Real.exp_zero]
    have hden_pos : ∀ β : ℝ, 0 < 1 + ∑ i ∈ Finset.univ.erase i₀, Real.exp (-β * s i) := by
      intro β
      have hnn : 0 ≤ ∑ i ∈ Finset.univ.erase i₀, Real.exp (-β * s i) :=
        Finset.sum_nonneg fun i _ => le_of_lt (Real.exp_pos _)
      linarith
    have h1u : ∀ β : ℝ, 1 - transferRatioU s β =
        (∑ i ∈ Finset.univ.erase i₀, s i * Real.exp (-β * s i)) /
        (1 + ∑ i ∈ Finset.univ.erase i₀, Real.exp (-β * s i)) := by
      intro β
      simp only [transferRatioU, hden_eq]
      have hd := ne_of_gt (hden_pos β)
      rw [one_sub_div hd]
      congr 1
      rw [← Finset.add_sum_erase _ _ (Finset.mem_univ i₀), hs0, sub_zero, one_mul, mul_zero,
        Real.exp_zero, add_sub_add_left_eq_sub, ← Finset.sum_sub_distrib]
      refine Finset.sum_congr rfl fun i _ => by ring
    have htend_sum : ∀ (S : Finset ι) (f : ι → ℝ → ℝ) (L : ι → ℝ),
        (∀ i ∈ S, Filter.Tendsto (f i) Filter.atTop (nhds (L i))) →
        Filter.Tendsto (fun β => ∑ i ∈ S, f i β) Filter.atTop (nhds (∑ i ∈ S, L i)) := by
      intro S f L hf
      induction S using Finset.induction_on with
      | empty => simp
      | insert a s ha ih =>
        simp only [Finset.sum_insert ha]
        exact (hf a (Finset.mem_insert_self a s)).add
          (ih fun i hi => hf i (Finset.mem_insert_of_mem hi))
    have hden_lim : Filter.Tendsto (fun β : ℝ => 1 + ∑ i ∈ Finset.univ.erase i₀, Real.exp (-β * s i))
        Filter.atTop (nhds 1) := by
      have h0 : Filter.Tendsto (fun β : ℝ => ∑ i ∈ Finset.univ.erase i₀, Real.exp (-β * s i))
          Filter.atTop (nhds (∑ _i ∈ Finset.univ.erase i₀, (0 : ℝ))) := by
        apply htend_sum
        intro i hi
        have hsi : 0 < s i := lt_of_lt_of_le hΔ (hgap i (Finset.ne_of_mem_erase hi))
        have hlin : Filter.Tendsto (fun β : ℝ => -β * s i) Filter.atTop Filter.atBot := by
          have h := (Filter.tendsto_neg_atTop_atBot.comp Filter.tendsto_id).atBot_mul_const hsi
          simpa using h
        exact Real.tendsto_exp_atBot.comp hlin
      simpa using h0.const_add 1
    have hnum_lim : Filter.Tendsto
        (fun β : ℝ => Real.exp (β * Δ) * ∑ i ∈ Finset.univ.erase i₀, s i * Real.exp (-β * s i))
        Filter.atTop (nhds ((Smin.card : ℝ) * Δ)) := by
      have hrew : (fun β : ℝ => Real.exp (β * Δ) * ∑ i ∈ Finset.univ.erase i₀, s i * Real.exp (-β * s i)) =
          fun β => ∑ i ∈ Finset.univ.erase i₀, s i * Real.exp (-β * (s i - Δ)) := by
        ext β
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [show Real.exp (β * Δ) * (s i * Real.exp (-β * s i)) =
            s i * (Real.exp (β * Δ) * Real.exp (-β * s i)) by ring, ← Real.exp_add]
        congr 2; ring
      rw [hrew]
      have hsum_lim : Filter.Tendsto
          (fun β : ℝ => ∑ i ∈ Finset.univ.erase i₀, s i * Real.exp (-β * (s i - Δ)))
          Filter.atTop (nhds (∑ i ∈ Finset.univ.erase i₀, if s i = Δ then Δ else (0 : ℝ))) := by
        apply htend_sum
        intro i hi
        have hge := hgap i (Finset.ne_of_mem_erase hi)
        by_cases heq : s i = Δ
        · simp [heq]
        · have hgt : 0 < s i - Δ := sub_pos.mpr (lt_of_le_of_ne hge (Ne.symm heq))
          have hlin : Filter.Tendsto (fun β : ℝ => -β * (s i - Δ)) Filter.atTop Filter.atBot := by
            have h := (Filter.tendsto_neg_atTop_atBot.comp Filter.tendsto_id).atBot_mul_const hgt
            simpa using h
          have h0 := (Real.tendsto_exp_atBot.comp hlin).const_mul (s i)
          simpa [heq] using h0
      have hcard : (∑ i ∈ Finset.univ.erase i₀, if s i = Δ then Δ else (0 : ℝ)) =
          (Smin.card : ℝ) * Δ := by
        rw [← Finset.sum_filter, Finset.sum_const, nsmul_eq_mul]
        have hfeq : Finset.filter (fun i => s i = Δ) (Finset.univ.erase i₀) = Smin := by
          ext i
          simp only [Smin, Finset.mem_filter, Finset.mem_erase, Finset.mem_univ, true_and, and_comm]
        rw [hfeq]
      rw [hcard] at hsum_lim
      exact hsum_lim
    have hexp_lim : Filter.Tendsto (fun β : ℝ => Real.exp (β * Δ) * (1 - transferRatioU s β))
        Filter.atTop (nhds ((Smin.card : ℝ) * Δ)) := by
      have hrew : (fun β : ℝ => Real.exp (β * Δ) * (1 - transferRatioU s β)) =
          fun β => (Real.exp (β * Δ) * ∑ i ∈ Finset.univ.erase i₀, s i * Real.exp (-β * s i)) /
            (1 + ∑ i ∈ Finset.univ.erase i₀, Real.exp (-β * s i)) := by
        ext β; rw [h1u β, mul_div_assoc]
      rw [hrew]
      have hdiv := hnum_lim.div hden_lim (by norm_num)
      rw [div_one] at hdiv
      exact hdiv.congr fun _ => rfl
    refine ⟨h1u, hexp_lim, ?_⟩
    intro c hc
    -- (1 - u(β)) / (c / β) = (1 / c) * (β * exp(-β Δ)) * (exp(β Δ) * (1 - u(β))) → 0
    have hbeta_exp : Filter.Tendsto (fun β : ℝ => β * Real.exp (-(β * Δ))) Filter.atTop (nhds 0) := by
      have h1 := Real.tendsto_pow_mul_exp_neg_atTop_nhds_zero 1
      have h2 := h1.comp (Filter.tendsto_id.atTop_mul_const hΔ)
      have h3 := h2.const_mul (Δ⁻¹)
      simp only [mul_zero] at h3
      refine h3.congr fun β => ?_
      simp only [Function.comp_apply, pow_one, id_eq]
      field_simp [ne_of_gt hΔ]
    have hprod := ((hbeta_exp.mul hexp_lim).const_mul (c⁻¹))
    simp only [zero_mul, mul_zero] at hprod
    refine hprod.congr' ?_
    filter_upwards [Filter.eventually_gt_atTop (0 : ℝ)] with β hβ
    have hexp_ne : Real.exp (β * Δ) ≠ 0 := ne_of_gt (Real.exp_pos _)
    rw [Real.exp_neg]
    field_simp [ne_of_gt hc, ne_of_gt hβ, hexp_ne]
  · intro Δ2I
    have hsq5_lo : (2.2360679 : ℝ) < Real.sqrt 5 := by
      rw [show (2.2360679 : ℝ) = Real.sqrt (2.2360679 ^ 2) from
        (Real.sqrt_sq (by norm_num)).symm]
      exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
    have hsq5_hi : Real.sqrt 5 < (2.2360680 : ℝ) := by
      rw [show (2.2360680 : ℝ) = Real.sqrt (2.2360680 ^ 2) from
        (Real.sqrt_sq (by norm_num)).symm]
      exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
    have hlo : (0.19098 : ℝ) < Δ2I := by
      simp only [Δ2I, DiscretePhysics.Paper2.phi]; linarith
    have hhi : Δ2I < (0.19099 : ℝ) := by
      simp only [Δ2I, DiscretePhysics.Paper2.phi]; linarith
    have hpos : 0 < Δ2I := by linarith
    refine ⟨hlo, hhi, by norm_num, ?_, ?_⟩
    · rw [one_lt_inv_iff₀]; exact ⟨hpos, by linarith⟩
    · rw [mul_inv_lt_iff₀ hpos]; linarith

/-!
## Section 5: Radiative Strong-CP Protection & Axiom 1.2 Hilbert--Schmidt Yukawa Ratio
(Theorem 3.1; Proposition 3.2)
-/

/-- Helper: trace of any `n × n` Hermitian matrix is purely real (`(Tr A).im = 0`). -/
lemma trace_hermitian_im_zero {n : ℕ} (A : Matrix (Fin n) (Fin n) ℂ) (hA : Aᴴ = A) :
    A.trace.im = 0 := by
  have hstar : star A.trace = A.trace := by
    rw [← Matrix.trace_conjTranspose, hA]
  have him := congrArg Complex.im hstar
  simp only [Complex.star_def, Complex.conj_im] at him
  linarith

/-- Helper: for any `n × n` Hermitian matrices `A, B` and `p, q : ℕ`, `Im Tr(A^p B^q) = 0`. -/
lemma trace_pow_mul_pow_hermitian_im_zero {n : ℕ}
    (A B : Matrix (Fin n) (Fin n) ℂ) (hA : Aᴴ = A) (hB : Bᴴ = B) (p q : ℕ) :
    (A ^ p * B ^ q).trace.im = 0 := by
  have hAp : (A ^ p)ᴴ = A ^ p := by rw [Matrix.conjTranspose_pow, hA]
  have hBq : (B ^ q)ᴴ = B ^ q := by rw [Matrix.conjTranspose_pow, hB]
  have hstar : star (A ^ p * B ^ q).trace = (A ^ p * B ^ q).trace := by
    rw [← Matrix.trace_conjTranspose, Matrix.conjTranspose_mul, hAp, hBq, Matrix.trace_mul_comm]
  have him := congrArg Complex.im hstar
  simp only [Complex.star_def, Complex.conj_im] at him
  linarith

/-- **Paper VII, Theorem 3.1 & Proposition 3.2 (Radiative Strong-CP Protection and Axiom 1.2
`R[Σ(216 × 3)]` Hilbert--Schmidt Yukawa Ratio):**
1. **Exact one-loop vanishing of `Δθ̄_QCD^{(1)}` (Eq. 8):** For ALL invertible `3 × 3` Hermitian
   Yukawa matrices `Y_u, Y_d` (`Y_uᴴ = Y_u`, `Y_dᴴ = Y_d`, `Y_u * Y_u_inv = 1`, `Y_d * Y_d_inv = 1`)
   and ALL real loop coefficients `c₀, c₁, c₂, d₀, d₁, d₂ ∈ ℝ`,
   `Im Tr((c₀ I + c₁ Y_u² + c₂ Y_d²) Y_u Y_u⁻¹ + (d₀ I + d₁ Y_d² + d₂ Y_u²) Y_d Y_d⁻¹) = 0`.
2. **Exact vanishing of ALL symmetric two-loop traces & soft-CP bound:** For ALL `n × n` Hermitian
   `Y_u, Y_d` and ALL `p, q : ℕ`, `Im Tr(Y_u^{2p} Y_d^{2q}) = 0`, and the soft-CP Type-II 2HDM
   estimate satisfies
   `(|J_CP| / (16 π²)²) · y_t² · (y_b^SM tan β)² · (v_ew / M_{A⁰})² < 1.3 × 10⁻¹¹ < 10⁻¹⁰`.
3. **Exact Axiom 1.2 `R[Σ(216 × 3)]` Hilbert--Schmidt Yukawa ratio (Prop. 3.2, Eq. 9):**
   - Down-quark channel `(d_L, d_H, d_R) = (6, 2, 3)` (`ι = 0, 0, 0`):
     `D_L = 2·6² = 72`, `D_H = 2·2² = 8`, `D_R = 2·3² = 18`, `‖M_d‖_HS² = 2·6·2·3 = 72`.
   - Charged-lepton channel `(d_L, d_H, d_R) = (2, 2, 1)` (`ι = -1, 0, 0`):
     `D_L = 2² = 4`, `D_H = 2·2² = 8`, `D_R = 2·1² = 2`, `‖M_e‖_HS² = 2·2·2·1 = 8`.
   - Per-left-block RMS ratio: `√((‖M_d‖_HS² / (D_{Q_L} D_{H_d})) / (‖M_e‖_HS² / (D_{L_L} D_{H_d}))) = 1 / √2`.
   - Singular-value ratio (`÷ D_R D_H`) and full-`R[G_*]` ratio (`D_{L_L}^* = 2 d_L²`): both equal `1`. -/
theorem thm_3_1_and_prop_3_2_strong_cp_and_yukawa_hs :
    -- (1) Exact one-loop strong-CP vanishing Eq. (8)
    (∀ (Yu Yd Yu_inv Yd_inv : Matrix (Fin 3) (Fin 3) ℂ) (c₀ c₁ c₂ d₀ d₁ d₂ : ℝ),
      Yuᴴ = Yu → Ydᴴ = Yd → Yu * Yu_inv = 1 → Yd * Yd_inv = 1 →
      let δYu := ((c₀ : ℂ) • (1 : Matrix (Fin 3) (Fin 3) ℂ) +
                  (c₁ : ℂ) • (Yu * Yu) + (c₂ : ℂ) • (Yd * Yd)) * Yu;
      let δYd := ((d₀ : ℂ) • (1 : Matrix (Fin 3) (Fin 3) ℂ) +
                  (d₁ : ℂ) • (Yd * Yd) + (d₂ : ℂ) • (Yu * Yu)) * Yd;
      (δYu * Yu_inv + δYd * Yd_inv).trace.im = 0) ∧
    -- (2) Exact vanishing of all symmetric two-loop traces & soft-CP bound < 1.3e-11 < 1e-10
    ((∀ {n : ℕ} (Yu Yd : Matrix (Fin n) (Fin n) ℂ) (p q : ℕ),
        Yuᴴ = Yu → Ydᴴ = Yd → (Yu ^ (2 * p) * Yd ^ (2 * q)).trace.im = 0) ∧
      (let Jcp : ℝ := 3.095e-5;
       let yt : ℝ := 0.995;
       let yb_tb : ℝ := (2.839 / 174.1) * 60;
       let v_over_MA : ℝ := 246.22 / (27 * 91.1876);
       let bound2L : ℝ := (Jcp / (16 * Real.pi ^ 2) ^ 2) * yt ^ 2 * yb_tb ^ 2 * v_over_MA ^ 2;
       bound2L < 1.3e-11 ∧ bound2L < 1e-10)) ∧
    -- (3) Exact Proposition 3.2 Axiom 1.2 Hilbert-Schmidt Yukawa ratios (Eq. 9)
    (let D_QL : ℝ := 2 * 6 ^ 2;
     let D_Hd : ℝ := 2 * 2 ^ 2;
     let D_dR : ℝ := 2 * 3 ^ 2;
     let D_LL : ℝ := 2 ^ 2;
     let D_eR : ℝ := 2 * 1 ^ 2;
     let hs2_d : ℝ := 2 * 6 * 2 * 3;
     let hs2_e : ℝ := 2 * 2 * 2 * 1;
     D_QL = 72 ∧ D_Hd = 8 ∧ D_dR = 18 ∧ D_LL = 4 ∧ D_eR = 2 ∧
     hs2_d = 72 ∧ hs2_e = 8 ∧
     Real.sqrt ((hs2_d / (D_QL * D_Hd)) / (hs2_e / (D_LL * D_Hd))) = 1 / Real.sqrt 2 ∧
     Real.sqrt (hs2_d / (D_dR * D_Hd)) = 1 / Real.sqrt 2 ∧
     Real.sqrt (hs2_e / (D_eR * D_Hd)) = 1 / Real.sqrt 2 ∧
     Real.sqrt ((hs2_d / (D_dR * D_Hd)) / (hs2_e / (D_eR * D_Hd))) = 1 ∧
     -- Full R[G_*] (tensoring with Δ(27)_f, ι = 0 for both Q_L and L_L):
     Real.sqrt (((2 * 18 * 6 * 9 : ℝ) / ((2 * 18 ^ 2) * (2 * 6 ^ 2))) /
       ((2 * 6 * 6 * 3 : ℝ) / ((2 * 6 ^ 2) * (2 * 6 ^ 2)))) = 1) := by
  refine ⟨?_, ⟨?_, ?_⟩, ?_⟩
  · intro Yu Yd Yu_inv Yd_inv c₀ c₁ c₂ d₀ d₁ d₂ hYu hYd hYuI hYdI δYu δYd
    have hsimp : δYu * Yu_inv + δYd * Yd_inv =
        ((c₀ + d₀ : ℝ) : ℂ) • (1 : Matrix (Fin 3) (Fin 3) ℂ) +
        ((c₁ + d₂ : ℝ) : ℂ) • (Yu * Yu) +
        ((c₂ + d₁ : ℝ) : ℂ) • (Yd * Yd) := by
      simp only [δYu, δYd, Matrix.mul_assoc, hYuI, hYdI, Matrix.mul_one]
      push_cast; simp only [add_smul]; abel
    rw [hsimp]
    apply trace_hermitian_im_zero
    simp only [Matrix.conjTranspose_add, Matrix.conjTranspose_smul, Matrix.conjTranspose_one,
      Matrix.conjTranspose_mul, hYu, hYd, Complex.star_def, Complex.conj_ofReal]
  · intro n Yu Yd p q hYu hYd
    exact trace_pow_mul_pow_hermitian_im_zero Yu Yd hYu hYd (2 * p) (2 * q)
  · intro Jcp yt yb_tb v_over_MA bound2L
    have hpi_lo : (3.1415 : ℝ) < Real.pi := Real.pi_gt_d4
    have h16pi2_lo : (157.9 : ℝ) < 16 * Real.pi ^ 2 := by nlinarith
    have hsq_lo : (157.9 : ℝ) ^ 2 < (16 * Real.pi ^ 2) ^ 2 := by nlinarith
    have hnum_pos : 0 < Jcp * yt ^ 2 * yb_tb ^ 2 * v_over_MA ^ 2 := by
      simp only [Jcp, yt, yb_tb, v_over_MA]; positivity
    have hbound : bound2L < (Jcp * yt ^ 2 * yb_tb ^ 2 * v_over_MA ^ 2) / (157.9 : ℝ) ^ 2 := by
      simp only [bound2L]
      rw [show Jcp / (16 * Real.pi ^ 2) ^ 2 * yt ^ 2 * yb_tb ^ 2 * v_over_MA ^ 2 =
          (Jcp * yt ^ 2 * yb_tb ^ 2 * v_over_MA ^ 2) / (16 * Real.pi ^ 2) ^ 2 by ring]
      exact div_lt_div_of_pos_left hnum_pos (by norm_num) hsq_lo
    have hnum_lt : (Jcp * yt ^ 2 * yb_tb ^ 2 * v_over_MA ^ 2) / (157.9 : ℝ) ^ 2 < 1.3e-11 := by
      simp only [Jcp, yt, yb_tb, v_over_MA]; norm_num
    exact ⟨lt_trans hbound hnum_lt, lt_trans (lt_trans hbound hnum_lt) (by norm_num)⟩
  · intro D_QL D_Hd D_dR D_LL D_eR hs2_d hs2_e
    have h12 : Real.sqrt (1 / 2 : ℝ) = 1 / Real.sqrt 2 := by
      rw [Real.sqrt_div (by norm_num), Real.sqrt_one]
    refine ⟨by norm_num, by norm_num, by norm_num, by norm_num, by norm_num,
      by norm_num, by norm_num, ?_, ?_, ?_, ?_, ?_⟩
    · simp only [D_QL, D_Hd, D_LL, hs2_d, hs2_e]
      rw [show (2 * 6 * 2 * 3 / (2 * 6 ^ 2 * (2 * 2 ^ 2)) /
          (2 * 2 * 2 * 1 / (2 ^ 2 * (2 * 2 ^ 2))) : ℝ) = 1 / 2 by norm_num, h12]
    · simp only [D_dR, D_Hd, hs2_d]
      rw [show (2 * 6 * 2 * 3 / (2 * 3 ^ 2 * (2 * 2 ^ 2)) : ℝ) = 1 / 2 by norm_num, h12]
    · simp only [D_eR, D_Hd, hs2_e]
      rw [show (2 * 2 * 2 * 1 / (2 * 1 ^ 2 * (2 * 2 ^ 2)) : ℝ) = 1 / 2 by norm_num, h12]
    · simp only [D_dR, D_eR, D_Hd, hs2_d, hs2_e]
      rw [show (2 * 6 * 2 * 3 / (2 * 3 ^ 2 * (2 * 2 ^ 2)) /
          (2 * 2 * 2 * 1 / (2 * 1 ^ 2 * (2 * 2 ^ 2))) : ℝ) = 1 by norm_num, Real.sqrt_one]
    · rw [show ((2 * 18 * 6 * 9 : ℝ) / (2 * 18 ^ 2 * (2 * 6 ^ 2)) /
          ((2 * 6 * 6 * 3 : ℝ) / (2 * 6 ^ 2 * (2 * 6 ^ 2)))) = 1 by norm_num, Real.sqrt_one]

/-!
## Section 6: Exact `Σ(216 × 3)` Wilson Area Law, Casimir Hierarchy, Connes Projection, & `2I` `g_A`
(Theorem 3.3; Experiments 5--6)
-/

/-- `4 × 4` Euclidean chiral gamma matrices `γ₁, γ₂` used in Paper VII Experiment 5
(`P_{+μ} = -γ_μ`, `P_{-μ} = +γ_μ` at `r_W = 0`). -/
def euclGamma1 : Matrix (Fin 4) (Fin 4) ℂ :=
  !![0, 0, 0, -Complex.I;
     0, 0, -Complex.I, 0;
     0, Complex.I, 0, 0;
     Complex.I, 0, 0, 0]

def euclGamma2 : Matrix (Fin 4) (Fin 4) ℂ :=
  !![0, 0, 0, -1;
     0, 0, 1, 0;
     0, 1, 0, 0;
     -1, 0, 0, 0]

/-- Relativistic Melosh--Wigner nucleon axial-vector coupling `g_A(x) = (5/3) · (1 + 2 x) / 3`
as a function of `x = √(1 - v²) = |χ₁(h)| / 2` on the four timelike `2I` shells. -/
noncomputable def nucleonGA (x : ℝ) : ℝ :=
  (5 / 3 : ℝ) * ((1 + 2 * x) / 3)

/-- **Paper VII, Theorem 3.3 & Experiments 5--6 (`Σ(216 × 3)` Wilson Area Law, Minimal-Shell
Casimir Hierarchy, Connes Subalgebra Induction, and Relativistic `2I`-Shell Nucleon `g_A`):**
1. **Exact Peter--Weyl Wilson area law (Eq. 10):** For every character ratio `u_R ∈ (0, 1)` and
   rectangle `R, T : ℕ`, `u_R^{R T} = exp(-σ_R · R T)` with strictly positive string tension
   `σ_R = -ln u_R > 0`, whereas color singlets (`u_1 = 1`) have `σ_1 = 0`.
2. **Exact `Σ(216 × 3)` minimal-shell `S_min` Casimir hierarchy:** On the `24`-element minimal
   non-identity shell `S_min ⊂ Σ(216 × 3)` where `χ_3(g) = √3 e^{±i π/18}`, the exact Cayley
   Casimirs `C_2^Σ(R) = 1 - Re χ_R(g) / d_R` satisfy:
   - `C_2^Σ(1) = 0`, `C_2^Σ(8) = 3/4 = 0.75`, `C_2^Σ(10) = 21/20 = 1.05`,
   - Strict color-singlet binding hierarchy
     `0 = C_2^Σ(1) < C_2^Σ(3) < C_2^Σ(8) < C_2^Σ(6) < C_2^Σ(10)`.
3. **Connes subalgebra `48`-fermion Dynkin unification & Dirac hopping traces (Exp. 5):**
   - Integrating out the `48` chiral Weyl fermions on `A_F = ℂ ⊕ ℍ ⊕ M_3(ℂ)` yields equal bare
     Dynkin indices `(T_3, T_2, T_1^{GUT}) = (6, 6, 6)`.
   - The `4 × 4` Euclidean chiral Dirac hopping projectors (`P_{+μ} = -γ_μ`, `P_{-μ} = +γ_μ`)
     have exact traces `Tr(P_{+1} P_{-1}) = -4`, `Tr((P_{+1} P_{-1})²) = +4`, and
     `Tr(P_{+1} P_{+2} P_{-1} P_{-2}) = -4`.
4. **Relativistic `2I`-shell nucleon axial-vector coupling `g_A` (Exp. 6, Table 2):**
   On the four timelike `2I` shells `x ∈ {1, φ/2, 1/2, 1/(2φ)}`,
   `g_A(1) = 5/3`, `g_A(1/2) = 10/9`, `1.454 < g_A(φ/2) < 1.455`, `0.898 < g_A(1/(2φ)) < 0.900`,
   strictly bracketing the experimental value `1.2754` between Shell 1 (`12_a`) and Shell 2 (`20_a`). -/
theorem thm_3_3_sigma_wilson_connes_and_nucleon_ga :
    -- (1) Exact Peter-Weyl Wilson area law Eq. (10)
    ((∀ (u_R : ℝ) (R T : ℕ), 0 < u_R → u_R < 1 →
        let σ_R := -Real.log u_R;
        0 < σ_R ∧ u_R ^ (R * T) = Real.exp (-σ_R * (R * T : ℝ))) ∧
      (∀ (R T : ℕ), (1 : ℝ) ^ (R * T) = Real.exp (-(0 : ℝ) * (R * T : ℝ)) ∧ -Real.log 1 = 0)) ∧
    -- (2) Exact Sigma(216 x 3) minimal-shell S_min Casimir hierarchy
    (let z : ℂ := (Real.sqrt 3 : ℂ) * Complex.exp ((Real.pi / 18 : ℝ) * Complex.I);
     let χ3 := z;
     let χ8 := ((Complex.normSq z : ℝ) - 1 : ℂ);
     let χ6 := z ^ 2 - star z;
     let χ10 := z ^ 3 - 2 * (Complex.normSq z : ℂ) + 1;
     let c2_1 : ℝ := 0;
     let c2_3 : ℝ := 1 - χ3.re / 3;
     let c2_8 : ℝ := 1 - χ8.re / 8;
     let c2_6 : ℝ := 1 - χ6.re / 6;
     let c2_10 : ℝ := 1 - χ10.re / 10;
     c2_8 = 3 / 4 ∧ c2_10 = 21 / 20 ∧
     c2_1 < c2_3 ∧ c2_3 < c2_8 ∧ c2_8 < c2_6 ∧ c2_6 < c2_10) ∧
    -- (3) Connes subalgebra 48-fermion Dynkin unification (6, 6, 6) & Dirac hopping traces (-4, +4, -4)
    ((let sm : List (ℝ × ℝ × ℝ) := [(3, 2, 1 / 6), (3, 1, -2 / 3), (3, 1, 1 / 3),
          (1, 2, -1 / 2), (1, 1, 1), (1, 1, 0)];
      let T3 := 3 * (sm.map fun f => f.2.1 * (if f.1 = 3 then (1 / 2 : ℝ) else 0)).sum;
      let T2 := 3 * (sm.map fun f => f.1 * (if f.2.1 = 2 then (1 / 2 : ℝ) else 0)).sum;
      let T1 := 3 * (sm.map fun f => f.1 * f.2.1 * (3 / 5 : ℝ) * f.2.2 ^ 2).sum;
      T3 = 6 ∧ T2 = 6 ∧ T1 = 6) ∧
      (((-euclGamma1) * euclGamma1).trace = -4 ∧
       (((-euclGamma1) * euclGamma1) * ((-euclGamma1) * euclGamma1)).trace = 4 ∧
       ((-euclGamma1) * (-euclGamma2) * euclGamma1 * euclGamma2).trace = -4)) ∧
    -- (4) Exact relativistic 2I-shell nucleon g_A bracketing experimental 1.2754
    (let φ := DiscretePhysics.Paper2.phi;
     nucleonGA 1 = 5 / 3 ∧
     nucleonGA (1 / 2) = 10 / 9 ∧
     1.454 < nucleonGA (φ / 2) ∧ nucleonGA (φ / 2) < 1.455 ∧
     0.898 < nucleonGA (1 / (2 * φ)) ∧ nucleonGA (1 / (2 * φ)) < 0.900 ∧
     nucleonGA (1 / 2) < 1.2754 ∧ 1.2754 < nucleonGA (φ / 2)) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · refine ⟨?_, ?_⟩
    · intro u_R R T hu0 hu1 σ_R
      have hσ : 0 < σ_R := neg_pos.mpr (Real.log_neg hu0 hu1)
      refine ⟨hσ, ?_⟩
      calc u_R ^ (R * T)
          = (Real.exp (Real.log u_R)) ^ (R * T) := by rw [Real.exp_log hu0]
        _ = Real.exp (((R * T : ℕ) : ℝ) * Real.log u_R) := (Real.exp_nat_mul _ _).symm
        _ = Real.exp (-σ_R * (R * T : ℝ)) := by simp only [σ_R, neg_neg, Nat.cast_mul]; ring
    · intro R T; simp
  · intro z χ3 χ8 χ6 χ10 c2_1 c2_3 c2_8 c2_6 c2_10
    have hexp_nsq : ∀ t : ℝ, Complex.normSq (Complex.exp ((t : ℂ) * Complex.I)) = 1 := fun t => by
      rw [Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin, Complex.normSq_add_mul_I,
        Real.cos_sq_add_sin_sq]
    have hnsq : Complex.normSq z = 3 := by
      simp only [z, map_mul, Complex.normSq_ofReal, hexp_nsq, mul_one,
        Real.mul_self_sqrt (by norm_num : (0 : ℝ) ≤ 3)]
    have hzre : z.re = Real.sqrt 3 * Real.cos (Real.pi / 18) := by
      simp only [z, Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin,
        Complex.mul_re, Complex.add_re, Complex.ofReal_re, Complex.ofReal_im, Complex.I_re,
        Complex.I_im, mul_zero, zero_mul, sub_zero, add_zero]
    have hz2_re : (z ^ 2).re = 3 * Real.cos (Real.pi / 9) := by
      have hpow : z ^ 2 = (3 : ℂ) * Complex.exp ((Real.pi / 9 : ℝ) * Complex.I) := by
        simp only [z, mul_pow, ← Complex.exp_nat_mul]
        have h3 : ((Real.sqrt 3 : ℂ)) ^ 2 = (3 : ℂ) := by
          norm_cast; exact Real.sq_sqrt (by norm_num)
        rw [h3]
        congr 2; push_cast; ring
      rw [hpow, Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin]
      simp only [Complex.mul_re, Complex.add_re, Complex.ofReal_re, Complex.ofReal_im,
        Complex.I_re, Complex.I_im, Complex.re_ofNat, Complex.im_ofNat, mul_zero, zero_mul,
        sub_zero, add_zero]
    have hz3_re : (z ^ 3).re = 9 / 2 := by
      have hpow : z ^ 3 = ((3 * Real.sqrt 3 : ℝ) : ℂ) * Complex.exp ((Real.pi / 6 : ℝ) * Complex.I) := by
        simp only [z, mul_pow, ← Complex.exp_nat_mul]
        have h3 : ((Real.sqrt 3 : ℂ)) ^ 3 = ((3 * Real.sqrt 3 : ℝ) : ℂ) := by
          rw [pow_succ, show ((Real.sqrt 3 : ℂ)) ^ 2 = (3 : ℂ) by
            norm_cast; exact Real.sq_sqrt (by norm_num)]
          push_cast; ring
        rw [h3]
        congr 2; push_cast; ring
      rw [hpow, Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin, Real.cos_pi_div_six]
      simp only [Complex.mul_re, Complex.add_re, Complex.ofReal_re, Complex.ofReal_im,
        Complex.I_re, Complex.I_im, mul_zero, zero_mul, sub_zero, add_zero]
      have hsq : Real.sqrt 3 * Real.sqrt 3 = 3 := Real.mul_self_sqrt (by norm_num)
      linarith
    have hc8 : c2_8 = 3 / 4 := by
      simp only [c2_8, χ8, hnsq]; norm_num
    have hc10 : c2_10 = 21 / 20 := by
      simp only [c2_10, χ10, Complex.add_re, Complex.sub_re, Complex.mul_re, Complex.re_ofNat,
        Complex.im_ofNat, Complex.ofReal_re, Complex.ofReal_im, Complex.one_re, hnsq, hz3_re]
      norm_num
    -- Strict cos ordering on (0, π/6]: √3/2 = cos(π/6) < cos(π/9) < cos(π/18) < 1
    have hpi : 0 < Real.pi := Real.pi_pos
    have hcos18_lt : Real.cos (Real.pi / 18) < 1 := by
      rw [← Real.cos_zero]
      exact Real.strictAntiOn_cos ⟨le_refl 0, le_of_lt hpi⟩
        ⟨by linarith, by linarith⟩ (by linarith)
    have hcos9_lt_18 : Real.cos (Real.pi / 9) < Real.cos (Real.pi / 18) :=
      Real.strictAntiOn_cos ⟨by linarith, by linarith⟩ ⟨by linarith, by linarith⟩ (by linarith)
    have hcos6_lt_9 : Real.sqrt 3 / 2 < Real.cos (Real.pi / 9) := by
      rw [← Real.cos_pi_div_six]
      exact Real.strictAntiOn_cos ⟨by linarith, by linarith⟩ ⟨by linarith, by linarith⟩ (by linarith)
    have hcos18_gt : Real.sqrt 3 / 2 < Real.cos (Real.pi / 18) := lt_trans hcos6_lt_9 hcos9_lt_18
    have hsq3_pos : 0 < Real.sqrt 3 := Real.sqrt_pos.mpr (by norm_num)
    have hsq3_lt2 : Real.sqrt 3 < 2 := by
      rw [show (2 : ℝ) = Real.sqrt (2 ^ 2) from (Real.sqrt_sq (by norm_num)).symm]
      exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
    have hsq3_mul : Real.sqrt 3 * (Real.sqrt 3 / 2) = 3 / 2 := by
      rw [← mul_div_assoc, Real.mul_self_sqrt (by norm_num)]
    have hzre_lo : 3 / 2 < z.re := by
      rw [hzre]; nlinarith
    have hzre_hi : z.re < Real.sqrt 3 := by
      rw [hzre]; nlinarith
    have hχ6_re : χ6.re = 3 * Real.cos (Real.pi / 9) - z.re := by
      simp only [χ6, Complex.sub_re, hz2_re, Complex.star_def, Complex.conj_re]
    refine ⟨hc8, hc10, ?_, ?_, ?_, ?_⟩
    · simp only [c2_1, c2_3, χ3]; linarith
    · rw [hc8]; simp only [c2_3, χ3]; linarith
    · rw [hc8]; simp only [c2_6, hχ6_re]; linarith
    · rw [hc10]; simp only [c2_6, hχ6_re]; nlinarith
  · refine ⟨?_, ?_, ?_, ?_⟩
    · intro sm T3 T2 T1
      refine ⟨by norm_num [T3, sm], by norm_num [T2, sm], by norm_num [T1, sm]⟩
    · simp [euclGamma1, Matrix.trace, Fin.sum_univ_four]; norm_num
    · simp [euclGamma1, Matrix.trace, Fin.sum_univ_four]; norm_num
    · simp [euclGamma1, euclGamma2, Matrix.trace, Fin.sum_univ_four]; norm_num
  · intro φ
    have hsq5_lo : (2.2360679 : ℝ) < Real.sqrt 5 := by
      rw [show (2.2360679 : ℝ) = Real.sqrt (2.2360679 ^ 2) from
        (Real.sqrt_sq (by norm_num)).symm]
      exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
    have hsq5_hi : Real.sqrt 5 < (2.2360680 : ℝ) := by
      rw [show (2.2360680 : ℝ) = Real.sqrt (2.2360680 ^ 2) from
        (Real.sqrt_sq (by norm_num)).symm]
      exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
    have hφ_lo : (1.61803395 : ℝ) < φ := by simp only [φ, DiscretePhysics.Paper2.phi]; linarith
    have hφ_hi : φ < (1.6180340 : ℝ) := by simp only [φ, DiscretePhysics.Paper2.phi]; linarith
    have hφ_pos : 0 < φ := by linarith
    have hinv_lo : (0.3090169 : ℝ) < 1 / (2 * φ) := by
      rw [lt_div_iff₀ (by linarith)]; linarith
    have hinv_hi : 1 / (2 * φ) < (0.3090171 : ℝ) := by
      rw [div_lt_iff₀ (by linarith)]; linarith
    refine ⟨by norm_num [nucleonGA], by norm_num [nucleonGA], ?_, ?_, ?_, ?_, ?_, ?_⟩
    · simp only [nucleonGA]; linarith
    · simp only [nucleonGA]; linarith
    · simp only [nucleonGA]; linarith
    · simp only [nucleonGA]; linarith
    · norm_num [nucleonGA]
    · simp only [nucleonGA]; linarith

end DiscretePhysics.Paper7
