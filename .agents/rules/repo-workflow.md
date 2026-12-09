---
trigger: always_on
---

# Workspace Rules: Git Commit and Branch Workflow

1. **Never Commit Automatically:**
   - Never run `git commit`, `git push`, or amend commits unless the user explicitly asks to commit.
   - Leave completed edits cleanly in the working tree, summarize what changed, and wait for explicit approval.

2. **Strict Separation Between `main` and Non-`main` Branches:**
   - Always check `git branch --show-current` before creating or editing documentation.
   - The `main` branch contains strictly public repository deliverables: peer-reviewed / Zenodo papers (`docs/paper*.tex` and `docs/paper*.pdf`), verification scripts (`run_*.py`, `src/`), `visualizer/`, `README.md`, `Makefile`, and public workspace rules/skills in `.agents/`.
   - Exploratory essays, personal notes, strategy documents, and branch-only syntheses belong on non-`main` branches—never add them to `main`, and never mention private/non-`main` branch names inside files tracked on `main`.
