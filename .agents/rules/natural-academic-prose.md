---
trigger: always_on
---

# Workspace Rules: Natural Academic Physics Prose (No LLM Stylistic Tics)

When writing or editing LaTeX papers (`docs/*.tex`) in this repository, write in natural, understated academic theoretical-physics prose that never triggers editorial or referee "AI-generated text" filters:

1. **No Em-Dashes (`---` / `—`):**
   - Never use LaTeX em-dashes (`---`) or Unicode em-dashes (`—`) in titles, abstracts, or body text.
   - Use parentheses `(...)`, commas, colons, semicolons, or split long clauses into separate sentences. (Standard en-dashes `--` for page/number ranges like `155--176` and compound names like `Infeld--van der Waerden` are fine.)

2. **No Boldface Inside Tables or Mid-Paragraph Slogans:**
   - Never bold numbers or entries inside table data cells (`\mathbf{...}` or `\textbf{...}` on numerical results); boldface in tables is allowed only in the column header row (`\toprule ... \midrule`).
   - Never use `\textbf{...}` in the middle of a running paragraph to emphasize a sentence or conclusion (which looks like converted Markdown `**...**`). Use italics (`\emph{...}`) sparingly when emphasis is genuinely needed.

3. **No `\item \textbf{Title Case Slogan:}` Lists:**
   - Avoid structuring sections as bulleted or numbered lists where every item starts with a bold Title-Case slogan (`\item \textbf{Long Title-Case Heading:}`).
   - Prefer normal, flowing academic paragraphs, or when an enumerated list is genuinely clearer, use brief sentence-case italic lead-ins (`\item \emph{First property.}`).

4. **Dry, Understated Academic Tone (No Exclamation Marks, Catchy Ad-Words, or Self-Praising Framing):**
   - Never use exclamation marks (`!`) in scientific prose or proofs.
   - Never use catchy, promotional, or self-congratulatory ad-words in titles, section headings, abstracts, captions, or body prose — including *"honest"* (e.g., *"Honest Assessment"*), *"transparent"*, *"candid"*, *"sharp"* (e.g., *"Sharp Experimental Falsifier"*), *"clean"* / *"cleanly"*, *"master"* (e.g., *"Master Overview"*), *"rigorous"* / *"rigorously"* used as self-praise, *"crucially"*, *"strikingly"*, *"remarkably"*, *"compelling"*, *"dramatic"*, *"impressive"*, *"elegant"*, *"seamless"*, *"powerful"*, *"groundbreaking"*, *"breakthrough"*, *"stunning"*, *"extraordinary"*, *"It is worth noting that"*, or *"delve into"*.
   - Use plain, neutral scientific section titles (such as `Limitations and Open Problems`, `Summary of Quantitative Predictions`, `Experimental Falsifiers`) and let the theorems, equations, and numerical tables speak for themselves.

5. **No Script Filenames or Software Jargon in Abstracts, Prose, or Captions:**
   - Never cite local repository script or module filenames (`run_paper5_verification.py`, `src/gauge_matter_qca.py`, etc.) or software-marketing phrases (*"zero-dependency"*, *"reusable primitives"*, *"from scratch"*) inside the abstract, mathematical/physical prose, or table/figure captions.
   - Keep code and reproducibility references strictly inside a single concise `\paragraph{Code Availability and Reproducibility.}` immediately before `\begin{thebibliography}` (matching the repository URL in the title-page `\thanks` footnote if present).

