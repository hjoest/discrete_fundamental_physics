---
name: paper-release-audit
description: >-
  Runs a pre-Zenodo and pre-journal release audit on one or all LaTeX papers
  (docs/paper*.tex): checks prose rules (no ad-words, script names outside Code
  Availability, em-dashes, exclamation marks, or mid-paragraph bold), verifies
  cross-paper axiom numbering and title-page dates, rebuilds PDFs via make pdf
  with zero new LaTeX warnings/overfulls, and verifies README.md,
  visualizer/overview.html, visualizer/llms.txt, and Makefile are in sync. Use
  when preparing a paper for Zenodo upload, journal submission, or final QA.
---

# Paper Release Audit Workflow

Use this checklist before releasing a new or revised paper to Zenodo or submitting to a peer-reviewed journal.

## Step 1: Prose, Script-Name, and Ad-Word Audit

Run automated checks across `docs/paper*.tex` (enforcing `.agents/rules/natural-academic-prose.md`):

```bash
# 1. Script filenames must appear ONLY in \paragraph{Code Availability and Reproducibility.}
grep -rn "\.py\|run_paper\|run_falsification\|run_simulation\|run_scrutiny\|gauge_matter_qca" docs/paper*.tex || true

# 2. Catchy / self-congratulatory ad-words must be absent
grep -rni -o "\b\(honest[a-z]*\|transparent[a-z]*\|candid\|crucial[a-z]*\|striking[a-z]*\|remarkabl[a-z]*\|compelling\|dramatic[a-z]*\|impressiv[a-z]*\|elegant[a-z]*\|seamless[a-z]*\|powerful[a-z]*\|groundbreak[a-z]*\|breakthrough[a-z]*\|stunning[a-z]*\|extraordinar[a-z]*\|vivid[a-z]*\|cleanly\|sharp[a-z]*\)\b" docs/paper*.tex || true

# 3. No em-dashes (---) outside empty table cells (& --- &)
grep -n -- "---\|—" docs/paper*.tex | grep -v "& --- &" | grep -v "^docs/paper.*\.tex:[0-9]*:%" || true

# 4. No exclamation marks outside factorials, math spacing (\!), or [!htbp]
grep -rn "!" docs/paper*.tex | grep -v "\[!htbp\]\|[0-9a-zA-Z]!\|\\\\!" || true
```

Also check manually for:
- Mid-paragraph `\textbf{...}` slogans or bold data cells (`\mathbf{...}`) inside tables.
- Software-marketing jargon (*"zero-dependency"*, *"from scratch"*, *"reusable primitives"*) outside the Code Availability note.

## Step 2: Cross-Paper Axiom, Table, and Date Audit

1. Verify that Paper I axioms (Axioms 1.1--1.3, 2.1) are never re-declared with new axiom numbers in companion papers (`docs/paper2.tex`--`docs/paper5.tex`); recalled axioms must use `\begin{recalledaxiom}{1.1}...\end{recalledaxiom}`.
2. Verify that mathematical definitions/operators are in `\begin{definition}`, not `\begin{axiom}`.
3. Verify that companion summary tables list only *new* predictions without repeating Paper I's master table.
4. Verify that all own-paper bibliography entries (`\bibitem{PaperI}`, `\bibitem{PaperII}`, ...) sit at the **very end** of `\begin{thebibliography}`, after all external peer-reviewed references.
5. Check `\date{...}` across `docs/paper*.tex`:
   - Set a single release date (e.g., `\date{December 9, 2026}`) on papers that actually changed for a new Zenodo version.
   - Never use `(revised ...)` on the title page, and leave unchanged papers untouched.

## Step 3: Rebuild PDFs and Verify Clean Third Pass

Run `make pdf` (or the specific `make paperN` target) and verify:
- Exit code `0` with zero unresolved citations or references on the third `pdflatex` pass.
- Zero newly introduced `LaTeX Warning` or `Overfull \hbox` messages.
- If `git diff` flags an untouched PDF whose `.tex` did not change, remember `pdflatex` embeds `/CreationDate`, `/ModDate`, and `/ID` timestamps; revert unchanged PDFs so Zenodo versions stay clean.

## Step 4: Repository & Web Portal Synchronization

Verify that every published paper is consistently listed in:
- `README.md` (paper list and verification commands)
- `Makefile` (`pdf` target and individual `paperN` targets)
- `visualizer/overview.html` (paper card, BibTeX block, JSON-LD, OpenGraph, and top navigation)
- `visualizer/llms.txt`

## Step 5: Report Without Committing

Summarize all audit results, page counts, and any remaining items cleanly. Do **not** commit until the user explicitly asks to commit.
