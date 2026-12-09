---
name: sync-branch-docs
description: >-
  Audits and updates branch-only markdown notes in docs/ on a non-main branch
  after a new paper or major milestone lands on main. Identifies outdated
  branch-only docs missing coverage of the latest paper, updates status notes
  and roadmaps consistently, and checks for stray LaTeX macros in Markdown. Use
  only when working on a non-main branch to synchronize branch-specific
  documentation.
---

# Synchronize Non-`main` Branch Documentation

Use this workflow **only** when the current git branch is a non-`main` branch and you want to bring its branch-only `docs/*.md` files up to date with new papers or milestones from `main`.

## Step 1: Confirm Current Branch

```bash
git branch --show-current
```

- If on `main`, **stop** and confirm with the user—never add branch-only notes or personal roadmaps to `main`.

## Step 2: Audit Branch-Only Markdown Coverage

List all markdown files added on the current branch relative to `main` and check which ones mention the latest paper (e.g., `Paper V`, `Paper VI`, etc.):

```bash
for f in $(git diff --name-only --diff-filter=A main...HEAD | grep '\.md$'); do
  hits=$(grep -ci "Paper V\|Paper~V\|paper5" "$f" || true)
  printf "%3d  %s\n" "$hits" "$f"
done
```

Adjust the pattern to match the latest paper number being synchronized.

## Step 3: Update Affected Notes & Roadmap Docs

For each outdated document:
1. Read the relevant sections before editing so updates integrate cleanly without duplicating existing prose.
2. Distinguish clearly between:
   - What the latest paper formally proved or verified numerically, and
   - What remains an open problem or experimental falsifier.
3. Keep any branch-level status, roadmap, or submission notes mutually consistent across the branch.

## Step 4: Markdown & LaTeX Macro Sanity Check

Verify no custom LaTeX macros (such as `\Gstar`, `\Z`, `\R`, `\C`, `\SU`, `\BR`) leaked into newly edited Markdown lines, since Markdown math renderers expect standard LaTeX (`G_\star`, `\mathbb{Z}`, `\mathbb{R}`, `\mathrm{SU}`, `\mathrm{BR}`):

```bash
git diff -- 'docs/*.md' | grep -E '^\+' | grep -E '\\(Gstar|Gthree|BR|Tr|Irr)\b' || true
```

## Step 5: Report Without Committing

Summarize created and updated files with clickable links and `git diff --stat`. Do **not** commit until the user explicitly asks to commit.
