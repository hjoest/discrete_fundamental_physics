#!/usr/bin/env python3
"""Audit \\begin{abstract}...\\end{abstract} blocks against the scientific-abstract skill."""

import glob
import re
import sys

CUSTOM_MACROS = [
    r"\\Gstar\b", r"\\Gthree\b", r"\\STr\b", r"\\Irr\b", r"\\BR\b",
    r"\\Sym\b", r"\\Inv\b", r"\\Tr\b", r"\\ab\b",
    r"\\R\b", r"\\Z\b", r"\\C\b", r"\\Q\b", r"\\Hbb\b", r"\\Fbb\b",
    r"\\SU\b", r"\\SO\b", r"\\SL\b", r"\\GL\b", r"\\Sp\b", r"\\U\b",
]

INTERNAL_REFS = [
    r"\\ref\{", r"\\eqref\{", r"\\pageref\{", r"\\cite\{", r"\\href\{", r"\\url\{",
    r"\b(?:Axiom|Axioms|Theorem|Theorems|Proposition|Propositions|Lemma|Lemmas|"
    r"Corollary|Corollaries|Definition|Definitions|Remark|Remarks|Section|Sections|"
    r"Table|Tables|Figure|Figures|Experiment|Experiments|Open Problem|Open Problems)"
    r"~?\d",
]

AD_WORDS = (
    r"\b(?:honest[a-z]*|transparent[a-z]*|candid|sharp[a-z]*|clean(?:ly)?|"
    r"master|rigorous(?:ly)?|crucial(?:ly)?|striking(?:ly)?|remarkabl[a-z]*|"
    r"compelling|dramatic(?:ally)?|impressive(?:ly)?|elegant(?:ly)?|seamless(?:ly)?|"
    r"powerful(?:ly)?|groundbreaking|breakthrough|stunning(?:ly)?|extraordinar[a-z]*|"
    r"vivid(?:ly)?)\b"
)


def extract_abstract(tex: str) -> str | None:
    m = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", tex, re.S)
    return m.group(1).strip() if m else None


def to_plain_text(abstract_tex: str) -> str:
    # Remove LaTeX comments
    text = re.sub(r"(?<!\\)%[^\n]*", "", abstract_tex)
    # Replace \emph{x}, \text{x}, \mathrm{x}, \operatorname{x} with x
    for _ in range(3):
        text = re.sub(r"\\(?:emph|text|mathrm|mathbf|mathbb|mathcal|operatorname)\{([^{}]*)\}", r"\1", text)
    # Remove simple spacing macros and dollar delimiters
    text = text.replace("~", " ").replace(r"\,", " ").replace(r"\;", " ").replace(r"\!", "")
    text = text.replace("$", "")
    text = re.sub(r"\s+", " ", text).strip()
    return text


def split_sentences(plain: str) -> list[str]:
    # Protect common abbreviations
    safe = re.sub(r"\b(e\.g|i\.e|vs|et al|Fig|Sec|Eq)\.", r"\1<DOT>", plain)
    parts = [s.replace("<DOT>", ".").strip() for s in re.split(r"(?<=[.!?])\s+", safe) if s.strip()]
    return parts


def audit_file(path: str) -> int:
    tex = open(path, encoding="utf-8").read()
    abs_tex = extract_abstract(tex)
    if abs_tex is None:
        print(f"[SKIP] {path}: no abstract found")
        return 0

    plain = to_plain_text(abs_tex)
    n_chars = len(plain)
    n_raw = len(abs_tex)
    words = plain.split()
    n_words = len(words)

    math_spans = re.findall(r"\$[^$]+\$", abs_tex)
    math_chars = sum(len(s) for s in math_spans)
    math_pct = (100.0 * math_chars / max(1, n_raw))

    sentences = split_sentences(plain)
    sent_lens = [len(s.split()) for s in sentences]
    max_sent = max(sent_lens) if sent_lens else 0

    errors: list[str] = []
    warnings: list[str] = []

    # 1. Character budget
    if n_chars > 4000:
        errors.append(f"Rendered length {n_chars} chars EXCEEDS 4000-char hard ceiling")
    elif n_chars > 3000:
        warnings.append(f"Rendered length {n_chars} chars exceeds 3000-char target (under 4000 ceiling)")
    elif n_chars > 1920:
        tier = "Zenodo/extended (<=3000; over arXiv 1920 limit)"
    else:
        tier = "arXiv/journal-safe (<=1920)"
    if n_chars > 3000:
        tier = "OVER TARGET (>3000)"

    # 2. Internal refs / links / citations
    for pat in INTERNAL_REFS:
        hits = re.findall(pat, abs_tex)
        if hits:
            errors.append(f"Forbidden internal reference/link: {hits[:5]}")

    # 3. Custom macros
    macro_hits = []
    for pat in CUSTOM_MACROS:
        if re.search(pat, abs_tex):
            macro_hits.append(pat.replace(r"\\", "\\").replace(r"\b", ""))
    if macro_hits:
        warnings.append(f"Custom LaTeX macros in abstract: {', '.join(macro_hits)}")

    # 4. Forbidden structures & page break after abstract
    if re.search(r"\\begin\{(?:itemize|enumerate|equation|align|gather)\}|\\\[|\\footnote\{", abs_tex):
        errors.append("Forbidden list, display equation, or footnote inside abstract")
    if "\n\n" in abs_tex:
        warnings.append("Abstract has multiple paragraphs (prefer single cohesive paragraph)")
    after_abs = tex.split(r"\end{abstract}", 1)[1]
    if not re.match(r"\s*(?:%[^\n]*\n\s*)*\\(?:newpage|clearpage)\b", after_abs):
        warnings.append("Missing \\newpage after \\end{abstract} (Section 1 should start on page 2)")

    # 5. Catalog mega-sentences & math density
    if re.search(r"\(i\).*\(ii\).*\(iii\)", abs_tex, re.S):
        warnings.append("Contains (i)...(ii)...(iii)... catalog structure; prefer crisp separate sentences")
    if max_sent > 50:
        warnings.append(f"Long sentence detected ({max_sent} words; target ~20-35 words)")
    if math_pct > 25.0:
        warnings.append(f"High inline math density ({math_pct:.1f}% of raw abstract characters)")

    # 6. Prose rules
    if re.search(r"---|—", abs_tex):
        errors.append("Em-dash detected in abstract")
    if re.search(r"(?<![\\0-9a-zA-Z])!", abs_tex):
        errors.append("Exclamation mark detected in abstract")
    if re.search(r"\\textbf\{", abs_tex):
        errors.append("Boldface (\\textbf) detected in abstract")
    if re.search(r"\.py\b|run_paper|run_falsification|run_simulation|run_scrutiny", abs_tex):
        errors.append("Script filename detected in abstract")
    ad_hits = re.findall(AD_WORDS, plain, re.I)
    if ad_hits:
        errors.append(f"Promotional ad-words detected: {ad_hits}")

    status = "FAIL" if errors else ("WARN" if warnings else "PASS")
    print(f"[{status}] {path}")
    print(f"  Chars (plain/raw): {n_chars} / {n_raw} | Words: {n_words} | Tier: {tier}")
    print(f"  Sentences: {len(sentences)} (max {max_sent} words) | Inline math: {len(math_spans)} spans ({math_pct:.1f}%)")
    for e in errors:
        print(f"  ERROR: {e}")
    for w in warnings:
        print(f"  WARN : {w}")
    return 1 if errors else 0


def _paper_sort_key(path: str) -> tuple[int, str]:
    m = re.search(r"paper(\d*)\.tex$", path)
    if m:
        return (int(m.group(1)) if m.group(1) else 1, path)
    return (999, path)


def main() -> int:
    paths = sys.argv[1:] or sorted(glob.glob("docs/paper*.tex"), key=_paper_sort_key)
    rc = 0
    for p in paths:
        rc |= audit_file(p)
    return rc


if __name__ == "__main__":
    sys.exit(main())
