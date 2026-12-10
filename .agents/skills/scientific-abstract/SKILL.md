---
name: scientific-abstract
description: >-
  Writes, revises, and audits the abstract of a scientific LaTeX paper
  (docs/paper*.tex) to be concise, self-contained, idea-driven, and portable
  across Zenodo, arXiv, and peer-reviewed physics journals. Enforces length
  limits (<= 3,000 characters target, 4,000 absolute ceiling, plus arXiv
  1,920-character awareness), bans internal links and theorem/axiom/section
  references, keeps formulas and numbers sparse and purposeful, removes custom
  LaTeX macros and mega-sentences, and enforces understated academic prose. Use
  whenever drafting a new paper abstract, revising an existing abstract, or
  checking abstracts before release.
---

# Scientific Paper Abstract Writing & Revision Workflow

Use this workflow when drafting a new abstract or revising an existing `\begin{abstract}...\end{abstract}` block in `docs/paper*.tex`.

## Rules (All Mandatory)

1. **Character Budget:**
   - **Standard target:** $\le 3{,}000$ characters (rendered plain text).
   - **Hard ceiling:** $4{,}000$ characters strictly as an absolute maximum when genuinely unavoidable.
   - **arXiv / journal tier:** Whenever the paper is headed for arXiv or a peer-reviewed journal, aim for **150–250 words** and **$\le 1{,}920$ characters** (arXiv's hard limit); always report which tier the abstract meets.

2. **No Internal Links or Structural References:**
   - Never use `\ref{...}`, `\eqref{...}`, `\href{...}`, `\url{...}`, or `\cite{...}` inside the abstract.
   - Never refer explicitly to numbered items in the body (*"Axiom 1.2"*, *"Theorem 2.3"*, *"Proposition 3.2"*, *"Section 4"*, *"Experiment 5"*, *"Table 2"*, *"Open Problem 1"*). State the concept or result directly instead.

3. **Ideas First; Sparse, Purposeful Formulas and Numbers:**
   - Convey the physical and mathematical ideas in clear prose rather than packing the abstract with equations, parameter dumps, or exhaustive numerical tables.
   - Include a formula or number only when it directly carries a core idea (a headline prediction, exact invariant, or decisive bound).

4. **Cold-Reader Standalone Opening (No Series Recap):**
   - Open with the broader scientific problem so a reader unfamiliar with earlier companion preprints immediately understands why the work matters.
   - Do not open with internal series bookkeeping such as *"Companion Papers I–VIII established..."*. If a well-known external concept is relevant, name it plainly in prose (e.g., *"Ponzano--Regge asymptotics"*).

5. **Single-Paragraph Four-Beat Arc:**
   - Write a single cohesive paragraph with four beats:
     1. *Context and open problem* (1–2 sentences),
     2. *Starting point and method* (1 sentence stating what is assumed and what is not),
     3. *Main conceptual and quantitative results* (2–4 sentences),
     4. *Scope, experimental falsifiability, or principal limitation* (1 sentence).
   - Never use `\begin{itemize}`, `\begin{enumerate}`, display equations (`\[...\]`, `\begin{equation}`), or `\footnote` inside the abstract.

6. **Dedicated Title-and-Abstract Page (Preprint Layout):**
   - Place `\newpage` immediately after `\end{abstract}` so Section 1 (*Introduction*) begins cleanly at the top of page 2, leaving the title block and abstract alone on page 1 (standard `JHEP`/`JCAP`/`hep-th` preprint practice; avoids awkward two-line Introduction stubs at the bottom of page 1). Note: if converting to a specific journal class such as APS `revtex4-2`, defer to that journal's class file.

7. **Crisp Sentence Rhythm:**
   - Avoid 100-word catalog sentences chaining `(i) ...; (ii) ...; (iii) ...; (iv) ...; (v) ...`.
   - Keep sentences clear and readable (~20–35 words on average) so a referee grasps the paper's contribution in 30 seconds.

8. **Portable LaTeX and No Throwaway Notation:**
   - Do not introduce symbols or acronyms that are never used again in the abstract.
   - Avoid custom preamble macros (`\Gstar`, `\Gthree`, `\STr`, `\Irr`, `\R`, `\Z`, `\C`, `\Hbb`, `\SU`, `\SO`, `\Tr`, `\BR`, `\Sym`, `\Inv`, `\ab`) inside `\begin{abstract}` so the text copies cleanly into Zenodo and arXiv metadata fields using standard LaTeX (`G_\star`, `\mathbb{R}`, `\mathrm{SU}(3)`) or plain prose.

9. **Epistemic Precision:**
   - Distinguish plainly between what is *proved*, what is *verified numerically*, and what remains *assumed or open*.
   - Every claim in the abstract must be backed by the paper body, and no material caveat that qualifies a headline result may be omitted.

10. **Understated Academic Prose:**
   - Enforce `.agents/rules/natural-academic-prose.md`: no em-dashes (`---`/`—`), no exclamation marks, no boldface slogans (`\textbf`), no script filenames, and no promotional ad-words (*"honest"*, *"transparent"*, *"sharp"*, *"cleanly"*, *"rigorously"*, *"crucially"*, *"strikingly"*, *"remarkably"*, *"compelling"*, *"dramatic"*, *"impressive"*, *"elegant"*, *"seamless"*, *"powerful"*, *"groundbreaking"*, *"breakthrough"*, *"stunning"*, *"extraordinary"*).

## Procedure

### Step 1: Read the Paper and Extract the Core Message
1. Read the title, current abstract (if revising), Introduction, main theorem statements, numerical summary table, and Limitations / Open Problems section.
2. Identify in 3–5 plain-English bullet points:
   - The overarching physics/math question (for a cold reader),
   - The starting premises (and what is *not* assumed),
   - The 2–4 genuinely central results,
   - The main experimental signature and/or honest boundary/caveat.

### Step 2: Draft or Revise the Abstract
1. Write a single paragraph following the four-beat arc and Rules 1–10.
2. Strip out every internal reference, citation key, custom preamble macro, throwaway symbol, and semicolon catalog list.
3. Keep only those numbers and compact inline math expressions that actively illuminate the central idea.

### Step 3: Run the Automated Abstract Audit
Run [check_abstract.py](./scripts/check_abstract.py) on the target paper(s):

```bash
python3 .agents/skills/scientific-abstract/scripts/check_abstract.py docs/paperN.tex
```

Review every metric and flag reported:
- Rendered plain-text character count ($\le 1{,}920$ arXiv-safe; $\le 3{,}000$ standard target; $\le 4{,}000$ hard ceiling),
- Zero forbidden internal references, links, citations, custom macros, or list/display environments,
- Math-character share and maximum sentence length (target $\le 45$ words per sentence; no `(i)...(ii)...(iii)...` mega-sentences),
- Zero prose-rule violations (em-dashes, ad-words, exclamation marks, boldface, script names).

### Step 4: Verify Compilation and Sync Metadata
1. Rebuild the affected PDF (`make paperN`) and verify zero new LaTeX warnings or overfull boxes on the third `pdflatex` pass.
2. If the paper's summary/abstract also appears in `visualizer/overview.html` JSON-LD, keep it consistent when appropriate (without altering unrelated files).
3. Leave changes uncommitted for user review per `.agents/rules/repo-workflow.md`.
