"""Finalise the titles and statements of the two papers (12 November 2026, at the author's request).

crux.tex: final title (adds "Lorentzian"), date, no status box, no draft notes; GM's entry dated November 2026.
gauge_metric.tex: the companion's entry takes the crux paper's final title.
Every OLD must occur exactly once. Run from the repository root.
"""
import sys

CRUX = "../archive/papers/crux_paper/crux.tex"
GM = ["S1_gauge_metric/gauge_metric.tex"]

crux_pairs = [
    (r"""\title{What the space of metrics selects in the Standard Model,\\
and what it leaves to be declared}""",
     r"""\title{What the space of Lorentzian metrics selects in the Standard Model,\\
and what it leaves to be declared}"""),
    (r"pdftitle={What the space of metrics selects in the Standard Model, and what it leaves to be declared}",
     r"pdftitle={What the space of Lorentzian metrics selects in the Standard Model, and what it leaves to be declared}"),
    (r"\date{Working draft, 12 November 2026}", r"\date{12 November 2026}"),
    (r"""\begin{center}
\fcolorbox{plancol}{white}{\parbox{0.93\textwidth}{\small\color{plancol}
\textbf{Working draft, 12 November 2026.} Every section is written; three independent referee reads of the whole paper,
and one each of the edits of 6, 8, 9 and 12 November, have been applied.
Text in this colour marks the author's open decisions and is not part of the paper. The title is a working title.}}
\end{center}

""", ""),
    (r"""
\draftnote{the archive's DOI (\file{paper_reading_A_split_2026-10-22/ARCHIVE_PLAN.txt} \S8); whether ``review
passes'' describes the record's referee reads well enough.}""", ""),
    (r"""
\draftnote{the RS submission draft's statement, with one clause added on the review passes; the author's approval is
open, as it is for RS.}""", ""),
    (r"companion paper, submission version, 21 October 2026.", r"companion paper, November 2026."),
]
gm_pairs = [
    (r"""\bibitem{Restatement} L.~McCurrach, \emph{What the space of Lorentzian metrics selects in the Standard Model, and what
must be declared}, in preparation.""",
     r"""\bibitem{Restatement} L.~McCurrach, \emph{What the space of Lorentzian metrics selects in the Standard Model, and what
it leaves to be declared}, companion paper, November 2026."""),
]


def apply(path, pairs):
    s = open(path, encoding="utf-8", newline="").read()
    crlf = "\r\n" in s
    if crlf:
        s = s.replace("\r\n", "\n")
    for o, n in pairs:
        c = s.count(o)
        if c != 1:
            sys.exit("%s: OLD occurs %d times: %r" % (path, c, o[:70]))
        s = s.replace(o, n)
    if crlf:
        s = s.replace("\n", "\r\n")
    open(path, "w", encoding="utf-8", newline="").write(s)
    print(path, "ok", len(pairs))


apply(CRUX, crux_pairs)
for g in GM:
    apply(g, gm_pairs)
