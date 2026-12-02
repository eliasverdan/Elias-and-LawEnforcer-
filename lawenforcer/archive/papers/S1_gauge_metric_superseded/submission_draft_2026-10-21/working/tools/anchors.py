"""Print the line spans of the changed blocks in the draft, for CHANGES.md (updated after the referee's fixes)."""
import sys
from pathlib import Path

lines = Path(sys.argv[1]).read_text(encoding="utf-8").split("\n")


def find(s, start=0):
    for i in range(start, len(lines)):
        if s in lines[i]:
            return i
    raise SystemExit(f"not found: {s!r}")


spans = [
    ("pdfauthor", "pdfauthor", "pdfauthor"),
    ("author", "\\author{L. McCurrach", "\\date{}"),
    ("abstract", "\\begin{abstract}", "\\end{abstract}"),
    ("intro item 6", "Apart from the two conditions of", "quantity depends on the value of \\(\\lambda\\) (Section"),
    ("intro what is assumed", "reduce to it or add further input", "reduce to it or add further input"),
    ("Rem 3.5 fewest inputs", "Section~\\ref{sec:inventory}, this one and condition", "need no further input."),
    ("Rem 3.7 KSW", "Nor does (P) refer", "rather than the field-space metric."),
    ("Rem 5.2 S1", "Both statements need the full", "are linear algebra and hold regardless."),
    ("Rem 5.3 Schleich", "For asymptotically flat spacetimes, Schleich", "conformal factors \\cite{Schleich}."),
    ("S4 LMS credit", "This failure above", "count."),
    ("Rem 6.5 volume mode", "The constant mode \\(h=g\\)", "separately. We do not attempt"),
    ("Rem 7.5 pointer", "it also restricts the gauge planes", "is not visible there at all."),
    ("Sec 8 bullet 1", "Apart from the two rows", "value."),
    ("Sec 8 bullet 2", "The other rows that yield", "(P) plus a choice."),
    ("Sec 9 Austermann", "This was noted in \\cite{Austermann}", "Three limitations"),
    ("Sec 9 Restatement 2", "In \\cite{Restatement} the gauge bundle", "separate bundle, whose type"),
    ("Rem 9.1 graviweak", "graviweak proposals must address", "\\cite{NestiPercacci}"),
    ("Rem 9.1 Restatement", "consistent with \\cite{Restatement}", "consistent with \\cite{Restatement}"),
    ("Sec 10 premise", "apart from the ghost condition of Theorem", "each need further input."),
    ("related work", "and the conformal rotation in perturbation theory", "discussed for gravity in \\cite{WittenComplex}"),
    ("sign visible", "is what enters in two places", "\\cite{IMS}. Rule-based"),
    ("conclusion", "Apart from the minimality of the ghost", "rule yields only the window."),
    ("LLM section", "\\section*{Use of large language models}", "checked independently."),
    ("App A intro", "The script \\texttt{gauge\\_metric\\_checks.py}", "It runs 1"),
    ("App A Rem 5.2", "\\item \\emph{Remark~\\ref{rem:signvalue}.}", "symbolically in \\(\\lambda\\) [exact]."),
    ("App A n+3 or more", "the co-metric, at \\(n+3\\) or more", "the co-metric, at \\(n+3\\) or more"),
    ("App A Rem 6.5", "the volume mode on \\(S^n\\)", "and \\(d^2I/da^2\\) there [symbolic]."),
    ("App A versions", "The run reported here used", "The run reported here used"),
    ("bib KnopkiKuntz", "\\bibitem{KnopkiKuntz}", "\\bibitem{KnopkiKuntz}"),
    ("bib Austermann notice/nogo", "\\bibitem{AustermannNotice}", "kill test (scripts and results)"),
    ("bib Restatement", "\\bibitem{Restatement}", "\\bibitem{Restatement}"),
]
for name, a, b in spans:
    i = find(a)
    j = find(b, i)
    print(f"{name:28s} l.{i + 1}" + (f"-{j + 1}" if j != i else ""))
print("total lines:", len(lines) - (1 if lines[-1] == "" else 0))
