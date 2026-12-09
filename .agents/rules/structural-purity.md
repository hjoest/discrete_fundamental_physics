---
trigger: always_on
---

# Workspace Rules: Mathematical-Physics Structural Purity

When writing or editing papers, documentation, and theoretical derivations in this repository, enforce **strict structural purity and separation**:

1. **Pure Axioms (`\begin{axiom}...\end{axiom}`):**
   - An axiom must state **only the bare postulate or definition** being assumed.
   - Never embed mathematical consequences, known theorems (e.g., Artin–Wedderburn, Frobenius–Schur), proofs, motivations (*"To avoid..."*), or outcome-driven physical jargon (e.g., *"Lorentz spinor, gauge, Higgs, flavor, Yukawa, Connes' Standard Model"*) inside an axiom.
   - Any immediate mathematical consequence of an axiom must be placed *outside* the axiom environment (as an explicit theorem, proposition, or explanatory paragraph).

2. **Strict Statement–Proof Separation in Mathematical Sections (`\begin{theorem}...\end{theorem}` + `\begin{proof}...\end{proof}`):**
   - A paper intended for peer-reviewed journal submission should include a proper **Introduction and Related Work** discussion (either as Section 1 or at the opening of the paper) that situates the work in the peer-reviewed literature with a comprehensive bibliography (typically 25--40+ peer-reviewed references) and makes the paper self-contained without leaning on unpublished companion preprints for its core setup.
   - In the formal mathematical foundation sections (e.g., Sections 1--2, or Sections 2--3 when Section 1 is the Introduction), every theorem, proposition, or lemma must contain **only the hypotheses and the formal claim** (in italics), with no interwoven derivations (*"Because X, we have Y..."*) or conversational remarks, and must be followed immediately by an upright `\begin{proof}...\end{proof}` block containing the derivation, kept as concise as possible without belaboring trivial algebraic steps.
   - In the subsequent physical and numerical sections (where the focus shifts from pure mathematics to physics and simulations), use an integrated physics exposition style without separate `\begin{proof}...\end{proof}` blocks.

3. **Strict Deductive Direction (No Circularity or Outcome-Driven Assumptions):**
   - Never assume or preview physical outcomes (such as Connes' Standard Model algebra $\mathbb{C} \oplus \mathbb{H} \oplus M_3(\mathbb{C})$, $d = 4$ spacetime, chiral spinors, or $N_{\mathrm{gen}} = 3$ generations) inside foundational axioms or early setup paragraphs before they have been derived.
   - Physical identifications must appear strictly as **outcomes** of the mathematical theorems, never as hidden premises.

4. **Clear Separation of Classical Theorems (No Theorem Mishmash):**
   - Never lump multiple distinct theorems into a single conflated clause (e.g., *"By Maschke's, Artin–Wedderburn's, and Frobenius's theorems..."*) or jam conclusions from different theorems into one unexplained equation.
   - State each theorem, its specific hypothesis, and its exact mathematical conclusion in clear, sequential steps.

5. **Strict Linear Deductive Ordering (Zero Forward Dependencies or Unintroduced Assumptions):**
   - Every definition, axiom, proposition, theorem, and proof must depend **exclusively on concepts, definitions, symbols, embeddings, representation indices, and results that have already been explicitly introduced or proven earlier in the document**.
   - Never use an embedding (e.g., $K \subset \mathrm{SU}(d_\chi)$), an algebraic phenomenon (e.g., real collapse or conjugate-pair fusion), a subgroup classification or representation label (e.g., $\Sigma[k]$, $\Delta[9]$), an order cutoff (e.g., $|H| \le 27$), or a physical/numerical quantity (e.g., a multiplet table, charge assignment, or threshold formula) inside a definition, axiom, proposition, or theorem before the proposition, definition, or table that establishes it has appeared.
   - Never bake a theorem's conclusion (e.g., that a $1$-design with a $2$-design normalizer must be extraspecial of uniform prime exponent) into the preceding definition that the theorem is meant to analyze.

6. **Cross-Paper Axiom Numbering, Companion Tables, Bibliographies, and Release Dates:**
   - **Never renumber or re-declare Paper I axioms as new axioms in companion papers:** Paper I's foundational postulates (Axioms 1.1--1.3 and Axiom 2.1) belong to the whole series. Companion papers may remind the reader or quote them verbatim using `\begin{recalledaxiom}{1.1}...\end{recalledaxiom}` retaining their exact Paper I numbers, and may assign new axiom numbers only to genuinely new postulates (such as Paper V's Axiom 2.2).
   - **Never label a mathematical construction or operator as an axiom:** Constructed objects, maps, and operators belong in `\begin{definition}`, not `\begin{axiom}`.
   - **No redundant repetition in companion summary tables:** A companion paper's overview table of quantitative predictions must list strictly that paper's *new* predictions without duplicating Paper I's summary table.
   - **Place own-paper bibliography entries at the end:** In every LaTeX bibliography (`\begin{thebibliography}`), list all external peer-reviewed literature first and place entries citing our own companion papers/preprints (`\bibitem{PaperI}`, `\bibitem{PaperII}`, ...) at the very end of the list.
   - **Single release date on title pages:** When updating a paper for a new Zenodo version, set `\date{...}` to the single new release date (never `(revised ...)`), and leave `\date{...}` unchanged on papers whose content has not changed.
