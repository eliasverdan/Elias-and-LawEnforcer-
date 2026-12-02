"""Print the line spans of the changed blocks in the restatement draft, for CHANGES.md (after batch 3)."""
import sys
from pathlib import Path

lines = Path(sys.argv[1]).read_text(encoding="utf-8").split("\n")


def find(s, start=0):
    for i in range(start, len(lines)):
        if s in lines[i]:
            return i
    raise SystemExit(f"not found: {s!r}")


spans = [
    ("date", "\\date{}", "\\date{}"),
    ("abstract", "\\begin{abstract}", "\\end{abstract}"),
    ("Main Thm D premise", "Taken, as a premise, as the group of the whole", "\\(\\Z_2\\) strings."),
    ("Main Thm E cone/linear", "only with a gauge ghost. On the composite cone", "is the separate condition of Theorem~\\ref{mt:datum}."),
    ("Section 2 attribution", "are proved in", "outlines of the proofs, because the selection results rest on them."),
    ("lem:quadric proof", "This is \\cite[Lem.~3.1]{GaugeMetric}", "and (i) applies."),
    ("thm:gauge header", "DeWitt metric {\\cite{GaugeMetric}}]", "DeWitt metric {\\cite{GaugeMetric}}]"),
    ("thm:gauge proof", "This is \\cite[Thm.~3.2]{GaugeMetric}", "are also checked, exactly where possible (A28)."),
    ("prop:gaugestructure attribution", "This is \\cite[Prop.~4.1]{GaugeMetric}", "This is \\cite[Prop.~4.1]{GaugeMetric}"),
    ("cor:conformalsign attribution", "Parts (i) and (ii) are \\cite[Cor.~5.1(i)--(ii)]{GaugeMetric}", "Parts (i) and (ii) are \\cite[Cor.~5.1(i)--(ii)]{GaugeMetric}"),
    ("rem:lambda counting", "\\item Apart from condition~(b), which gives the same form", "condition singles out; the Euclidean contour rule"),
    ("rem:sign TDiff/WTDiff", "The cross term", "is what full diffeomorphism invariance forces on the fibre."),
    ("rem:sign complex n>=3", "metric (\\(n\\ge3\\)), the complex", "metric (\\(n\\ge3\\)), the complex"),
    ("rem:sign symbol level", "Santos \\cite{LMS}, at the level of the symbol.", "Santos \\cite{LMS}, at the level of the symbol."),
    ("rem:sign LMS evidence", "agrees throughout this window is a numerical finding", "eigenvalue \\cite[Rem.~6.5]{GaugeMetric}."),
    ("prop:volume proof", "Parts (i), (iii), (iv) and (v) are \\cite[Prop.~7.1", "All statements are also checked exactly or by rank computation (A27)."),
    ("C5 V_+ scope", "which, in the observer's ultralocal Euclideanisation", "Euclidean gravitational action already has the right sign; the two"),
    ("S1 global form", "fermions once that form is taken, as a premise, for every field", "differ only globally."),
    ("S5 lock scan", "fresh seed, again found none", "fresh seed, again found none"),
    ("S2 sec:shape cone/linear", "(A5), so it does not help either. On the cone", "separate condition of Corollary~\\ref{cor:onebit}."),
    ("S5 FAIL", "The protocol's pre-registered verdict was negative (A9).", "The protocol's pre-registered verdict was negative (A9)."),
    ("S6 novelty", "None of this identification is new; we record two refinements.", "None of this identification is new; we record two refinements."),
    ("S3 W_B row", "a follow-up test with a stricter tail threshold", "a follow-up test with a stricter tail threshold"),
    ("S1 inputs (vii)", "global form \\((\\Spin(1,3)\\times G_{\\rm PS})/\\Z_2\\) taken for every field", "(Section~\\ref{sec:globalform})."),
    ("C5 closing", "and the Lorentzian signature, with the gravitational sign, is why", "\\(\\so(9)\\) or \\(\\so(10)\\); the dynamics,"),
    ("M5 LLM statement", "\\section*{Use of large language models}", "were produced with the same assistance."),
    ("S5 reading N", "If the scalar potential keeps the symmetries of the fluctuated action", "\\cite{DIP}, there is one."),
    ("S5 reading G", "With a general Pati--Salam-invariant potential for the same fields there is no", "prediction either."),
    ("M4 BAU-D text", "the exact absence of \\(\\Delta B=1\\) processes that", "was certified, so the dependence is not robust."),
    ("M4 A25", "RESULTS\\_2026-10-14\\_testS-nu-T", "RESULTS\\_2026-10-14\\_testS-nu-T"),
    ("S7 A28", "sections 1--14 (87 of its 136 checks)", "sections 1--14 (87 of its 136 checks)"),
    ("S7 A31", "sections 15, 20 and 22", "sections 15, 20 and 22"),
    ("bib Finite", "\\bibitem{Finite}", "\\bibitem{Finite}"),
    ("bib Completions", "\\bibitem{Completions}", "\\bibitem{Completions}"),
    ("bib KE10Test", "\\bibitem{KE10Test}", "\\bibitem{KE10Test}"),
    ("bib GaugeMetric", "\\bibitem{GaugeMetric}", "\\bibitem{GaugeMetric}"),
    ("bib AlvarezUG", "\\bibitem{AlvarezUG}", "\\bibitem{AlvarezUG}"),
    ("bib AustermannNotice/NoGo", "\\bibitem{AustermannNotice}", "\\bibitem{AustermannNoGo}"),
]
for name, a, b in spans:
    i = find(a)
    j = find(b, i)
    print(f"{name:34s} l.{i + 1}" + (f"-{j + 1}" if j != i else ""))
print("total lines:", len(lines) - (1 if lines[-1] == "" else 0))
