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

4. **Dry, Understated Academic Tone (No Exclamation Marks or LLM Intensifiers):**
   - Never use exclamation marks (`!`) in scientific prose or proofs.
   - Avoid typical LLM intensifiers and filler transitions (*"Crucially," "Strikingly," "Remarkably," "It is worth noting that," "delve into"*). Let the equations, theorems, and numerical tables speak for themselves.

