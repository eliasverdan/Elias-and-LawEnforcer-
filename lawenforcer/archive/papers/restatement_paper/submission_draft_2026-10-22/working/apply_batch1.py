"""Batch 1 of the restatement submission draft (22 Oct 2026): the fixes that need no author decision.

Readiness items (spectral_route_2026-09/notes/paper_readiness_2026-10-21/working/restatement_readiness.txt, sec. 5):
M3 (content), M4, M5, M6, S1-S8, C5, C6, and the knock-ons of the gauge-metric submission version.
Every replacement must match exactly once. Usage: python apply_batch1.py restatement.tex ABSTRACT.txt"""
import sys
import textwrap
from pathlib import Path

tex = Path(sys.argv[1])
s = tex.read_bytes().decode("utf-8")
log = []


def sub(tag, old, new):
    global s
    n = s.count(old)
    assert n == 1, f"{tag}: expected one occurrence, found {n}"
    s = s.replace(old, new)
    log.append(tag)


# S8 the date line
sub("S8 date", r"\date{24 September 2026; revised 26--29 September and 7, 10 and 12 October 2026}", r"\date{}")

# M6, S4, C6 the abstract (arXiv text from ABSTRACT.txt, set in LaTeX)
abstract = Path(sys.argv[2]).read_text(encoding="utf-8").strip()
assert len(abstract) <= 1920, len(abstract)
latex = abstract
for a, b in [("(6,4)", r"\((6,4)\)"), ("SO(10)", r"\(\SO(10)\)"), ("Pati-Salam", "Pati--Salam"),
             ("Majorana-Weyl", "Majorana--Weyl")]:
    assert a in latex, a
    latex = latex.replace(a, b)
body = textwrap.fill(latex, width=118, break_long_words=False, break_on_hyphens=False)
a = s.index("\\begin{abstract}\n") + len("\\begin{abstract}\n")
b = s.index("\\end{abstract}")
s = s[:a] + body + "\n" + s[b:]
log.append(f"M6 abstract ({len(abstract)} characters)")

# rem:lambda, the choice counting, as in the gauge-metric submission version
sub("rem:lambda counting",
    r"""\item Every other known route to \(\lambda\) that yields a value adds a dynamics and one choice (a gauge, a canonical
lift or a choice of field variables), and agrees at the choice the condition singles out, except the self-dual co-metric
outside four dimensions; the Euclidean contour rule of Remark~\ref{rem:sign} yields only a window.""",
    r"""\item Apart from condition~(b), which gives the same form with no further input, and the self-dual co-metric, which
adds only a choice and agrees only in four dimensions, every other known route to \(\lambda\) that yields a value adds
a dynamics and a choice (a gauge, a canonical lift or a choice of field variables), and agrees at the choice the
condition singles out; the Euclidean contour rule of Remark~\ref{rem:sign} yields only a window.""")

# M3 rem:sign, first bullet: precision, prior art, the V_0 clause
sub("M3 rem:sign TDiff/WTDiff",
    r"""null: condition~(a) holds for every DeWitt form and fixes neither the value nor the sign. Adding the Weyl rescalings
\(h\mapsto h+\sigma g\) adds the direction \(g\) to every gauge plane. Since \(G_\lambda(g,g)=n(1+n\lambda)\),
condition~(a) then forces \(\lambda=-1/n\), the degenerate form, with \(g\) in its radical. With all diffeomorphisms
and the Weyl rescalings together it would need \(\lambda=-1/2\) and \(\lambda=-1/n\) at once, which is impossible for
\(n\ge3\). In both restricted formulations the form that is left lives on \(V_0\cong V/\R g\), of inertia \((6,3)\)
for a Lorentzian base of dimension four, whose compact type \(\su(4)\oplus\su(2)\) makes the \(\mathbf{16}\)
vector-like (Remark~\ref{rem:volume}).""",
    r"""null: condition~(a) holds for every DeWitt form and fixes neither the value nor the sign. Adding the Weyl rescalings
\(h\mapsto h+\sigma g\) adds the direction \(g\) to every gauge plane. The cross term
\(G_\lambda(g,k\odot\xi)=2(1+n\lambda)\langle k,\xi\rangle\) vanishes on these planes and
\(G_\lambda(g,g)=n(1+n\lambda)\), so among the DeWitt forms condition~(a) then forces \(\lambda=-1/n\), the degenerate
form, with \(g\) in its radical. This is also the parameter of the graviton block of the gauge-fixed operator of
Weyl-invariant unimodular gravity in the gauge \(\nabla^\nu h_{\mu\nu}-\tfrac1n\nabla_\mu h=0\) of
\cite[eqs.~(2.28), (3.8)]{AlvarezUG}; see also \cite[Rem.~5.2]{GaugeMetric}. With all diffeomorphisms and the Weyl
rescalings together it would need \(\lambda=-1/2\) and \(\lambda=-1/n\) at once, which is impossible for \(n\ge3\).
In both restricted formulations the condition fixes nothing on the conformal direction, which is free in the first and
lies in the radical in the second; what it leaves is the form on \(V_0\cong V/\R g\), of inertia \((6,3)\) for a
Lorentzian base of dimension four, whose compact type \(\su(4)\oplus\su(2)\) makes the \(\mathbf{16}\) vector-like
(Remark~\ref{rem:volume}).""")

# M3 rem:sign, third bullet: the scope of the LMS window; the volume mode for Lambda > 0
sub("M3 rem:sign LMS scope",
    r"""\(\lambda>-1\). And \(\rho=1\) exactly at \(\lambda=-1/2\) \cite[Thm.~6.3, Cor.~6.4]{GaugeMetric}. That the rule
agrees throughout this window rests on the numerical results of \cite{LMS}, for \(\Lambda\le0\). For \(\Lambda>0\)
the reading is not available: on \(S^n\) the gauge modes of the conformal Killing vectors are pure trace, with norm
proportional to \(1+n\lambda\), negative throughout the window, so the rule's premise of a positive gauge block fails
\cite[Rem.~6.5]{GaugeMetric}.""",
    r"""\(\lambda>-1\). And \(\rho=1\) exactly at \(\lambda=-1/2\) \cite[Thm.~6.3, Cor.~6.4]{GaugeMetric}. That the rule
agrees throughout this window rests on the numerical results of \cite{LMS}, for pure gravity with \(\Lambda\le0\) in
the canonical ensemble, at fixed period. For \(\Lambda>0\) the reading is not available: on \(S^n\) the gauge modes of
the conformal Killing vectors are pure trace, with norm proportional to \(1+n\lambda\), negative throughout the window,
so the rule's premise of a positive gauge block fails, and the rule gives the physical volume mode a negative
eigenvalue \cite[Rem.~6.5]{GaugeMetric}.""")

# C5 the remark after Proposition prop:hypercharge, and the closing sentence
sub("C5 V_+ scope",
    r"""Colour and \(B-L\) lie in \(\so(V_+)\), the rotations of the six directions on
which the Euclidean gravitational action already has the right sign; the two""",
    r"""Colour and \(B-L\) lie in \(\so(V_+)\), the rotations of the six directions on
which, in the observer's ultralocal Euclideanisation of Remark~\ref{rem:lambda}, the
Euclidean gravitational action already has the right sign; the two""")
sub("C5 closing sentence",
    r"""form of its gauge group, and the Lorentzian signature is why the type is
Pati--Salam rather than \(\SO(10)\); the dynamics,""",
    r"""form of its gauge group, and the Lorentzian signature, with the gravitational sign, is why the type is
Pati--Salam rather than \(\so(7)\oplus\so(3)\), \(\so(9)\) or \(\SO(10)\); the dynamics,""")

# S1 the boson half of the global form is a premise
sub("S1 Main Thm D",
    r"""element \(\exp(3\pi i(B-L))\). It exists on every oriented four-manifold, with a
Pati--Salam flux on a non-spin one; it admits every inner fluctuation but not an
elementary \((\bar{\mathbf4},\mathbf1,\mathbf2)\) scalar; and its Pati--Salam
breaking leaves \(\Z_2\) strings.""",
    r"""element \(\exp(3\pi i(B-L))\). It exists on every oriented four-manifold, with a
Pati--Salam flux on a non-spin one. Taken as the group of the whole theory, a
premise, it admits every inner fluctuation but not an elementary
\((\bar{\mathbf4},\mathbf1,\mathbf2)\) scalar, and its Pati--Salam breaking leaves
\(\Z_2\) strings.""")
sub("S1 global form, every boson",
    r"""(Corollary~\ref{cor:spinps-strings}). Here it follows from the global form of the
fermions rather than being imposed, and it applies to every boson.""",
    r"""(Corollary~\ref{cor:spinps-strings}). Here it follows from the global form of the
fermions once that form is taken for the whole theory; its extension to every boson
is a premise, since the product and quotient theories have the same local physics.""")
sub("S1 inputs (vii)",
    r"""\item the reading of the construction (a separate gauge bundle, with elementary
gauge fields and declared kinetic terms; Remark~\ref{rem:elementary}).""",
    r"""\item the reading of the construction (a separate gauge bundle, with elementary
gauge fields and declared kinetic terms; Remark~\ref{rem:elementary}), and the
global form \((\Spin(1,3)\times G_{\rm PS})/\Z_2\) taken for every field
(Section~\ref{sec:globalform}).""")

# S2 the scope of Li's sign
sub("S2 Main Thm E",
    r"""only with a gauge ghost. What the Standard Model shape would need is a sign, a
negative single-trace coefficient under a dominant double trace, which the
spectral action does not supply. (Lemma~\ref{lem:density},""",
    r"""only with a gauge ghost. On the composite cone, what the Standard Model shape
would need is a sign, a negative single-trace coefficient under a dominant double
trace, which the spectral action does not supply; that sign selects rank one, and
the common product line is the separate condition of Theorem~\ref{mt:datum}.
(Lemma~\ref{lem:density},""")
sub("S2 sec:shape",
    r"""(A5), so it does not help either. The missing ingredient is a sign, not a
multi-trace structure: a negative single-trace coefficient under a dominant
double trace, the regime of Li \cite{Li1974}.""",
    r"""(A5), so it does not help either. On the cone the missing ingredient is a sign,
not a multi-trace structure: a negative single-trace coefficient under a dominant
double trace, the regime of Li \cite{Li1974}. The sign selects rank one; the
product line is the separate condition of Corollary~\ref{cor:onebit}.""")

# S5 record jargon
sub("S5 label that the lock holds",
    r"""analytic derivative check and a fresh seed, gives the label that the lock holds""",
    r"""analytic derivative check and a fresh seed, confirms that the lock holds""")
sub("S5 FAIL", r"""line. The protocol's decision was FAIL (A9).""",
    r"""line. The protocol's pre-registered verdict was negative (A9).""")
sub("S5 reading N",
    r"""If the scalar potential keeps the symmetries of the fluctuated action (reading N
of \cite{DIP}), there is one.""",
    r"""If the scalar potential keeps the symmetries of the fluctuated action
\cite{DIP}, there is one.""")
sub("S5 reading G",
    r"""With a general Pati--Salam-invariant potential for the same fields (reading G)
there is no prediction either.""",
    r"""With a general Pati--Salam-invariant potential for the same fields there is no
prediction either.""")

# M4 BAU-D was run on 8 October; M-J was closed without a run (with S5 for "reading N")
sub("M4 BAU-D text",
    r"""declared inputs; leptogenesis also uses the exact \(\Delta B=1\) conservation of
reading N. So they bear on such models in general and are not used here. A joint
test of the two, and a scan of the lightest neutrino mass, were frozen but not run.""",
    r"""declared inputs; leptogenesis also uses the exact \(\Delta B=1\) conservation that
holds when the potential keeps the symmetries of the fluctuated action. So they bear
on such models in general and are not used here. A joint test of the two was frozen
but closed without a run, because each of three free declared inputs could decide
its outcome. A scan of the lightest neutrino mass across the Dirac phase \(\delta\)
was run: its certified lower bound on that mass depends on \(\delta\), \(3\)--\(4.25\)~meV
for \(\delta\) between \(124^\circ\) and \(244^\circ\) and at most \(1\)~meV elsewhere.""")
sub("M4 A25",
    r"""(scripts \texttt{tsn\_common.py}, \texttt{tsn\_controls.py}, \texttt{tsn\_run.py}); frozen and not run: \texttt{RESULTS\_2026-09-30\_testBAU-D\_delta\_floor.md} and \texttt{RESULTS\_2026-10-01\_testMJ\_joint\_option1.md}, each with its closure record\\""",
    r"""(scripts \texttt{tsn\_common.py}, \texttt{tsn\_controls.py}, \texttt{tsn\_run.py}) and \texttt{RESULTS\_2026-10-14\_testS-nu-T\_tail\_rule.md}; the scan of the lightest neutrino mass, frozen, closed and then run on 8 October, \texttt{RESULTS\_2026-09-30\_testBAU-D\_delta\_floor.md}; frozen and closed without a run, with its closure record: \texttt{RESULTS\_2026-10-01\_testMJ\_joint\_option1.md}\\""")
sub("M4/S3/S5 Completions bibitem",
    r"""\bibitem{Completions} L.~McCurrach, Tests BAU, BAU-E, BAU-S, BAU-L, S, M-Sigma and S-nu, and Tests BAU-D and M-J (frozen, not run): frozen protocols and results, research record, 29 September -- 13 October 2026.""",
    r"""\bibitem{Completions} L.~McCurrach, pre-registered tests of the later completions (baryogenesis and its variants, the superselected vacuum and its holonomy sector, the multiple-point closure and the scan of the lightest neutrino mass; one joint test frozen and closed without a run): frozen protocols and results, research record, 29 September -- 15 October 2026.""")
sub("S5 kill test",
    r"""\bibitem{KE10Test} L.~McCurrach, the \(K(E_{10})\) chirality kill test: note, scripts and logs, research record, 7 October 2026.""",
    r"""\bibitem{KE10Test} L.~McCurrach, the \(K(E_{10})\) chirality test: note, scripts and logs, research record, 7 October 2026.""")

# S3 the W_B row, up to the follow-up test (with S5 "label OVERLAP")
sub("S3 W_B row",
    r"""a declared alternative (label OVERLAP): spectra with leptogenesis at their own link \(W_R\) mass (\(1\)--\(2.4\times10^{13}\)~GeV) clear the pre-registered margin up to \(26\)-fold under one \(X\)-parity; the sector holds the vacuum metastably \cite{Completions}\\""",
    r"""a declared alternative: spectra with leptogenesis at their own link \(W_R\) mass (\(1\)--\(2.4\times10^{13}\)~GeV) clear the pre-registered margin up to \(26\)-fold under one \(X\)-parity, and a follow-up test with a stricter tail threshold confirms it with other spectra (exact fixed points at \(1.3\)--\(2.3\times10^{13}\)~GeV, up to \(12\)-fold); the sector holds the vacuum metastably \cite{Completions}\\""")

# S6 claim nothing about the novelty of the two refinements
sub("S6 novelty",
    r"""\cite{CCvS2013}. None of this identification is new. Two refinements are new to
this programme; their novelty against the wider literature has not been
checked \cite{Notes}. First, the first-order""",
    r"""\cite{CCvS2013}. None of this identification is new; we record two refinements.
First, the first-order""")

# S7 the check counts of the gauge-metric ancillary file (136 checks in the submission version)
sub("S7 A28",
    r"""the \(\so(4)\) factor and the measure: \texttt{gauge\_metric\_paper/}\allowbreak\texttt{ancillary/}, 87 checks\\""",
    r"""the \(\so(4)\) factor and the measure: \texttt{gauge\_metric\_paper/}\allowbreak\texttt{ancillary/}, sections 1--14 (87 of its 136 checks)\\""")
sub("S7/M3 A31",
    r"""A31 & Where the sign comes from, and what it means (Remark~\ref{rem:sign}): the gauge planes of volume-preserving and Weyl-transverse diffeomorphisms, exact, \texttt{gauge\_metric\_paper/}\allowbreak\texttt{extension\_2026-10-15/}\allowbreak\texttt{gm\_extension\_checks.py}, checks D5 and D5\('\), with its log; the complex form of the condition, the Schur complement over a gauge plane and the conformal Killing modes on \(S^n\): \texttt{gauge\_metric\_paper/}\allowbreak\texttt{ancillary/}, 134 checks\\""",
    r"""A31 & Where the sign comes from, and what it means (Remark~\ref{rem:sign}): the gauge planes of volume-preserving and Weyl-transverse diffeomorphisms, exact, \cite[Rem.~5.2]{GaugeMetric}, and checks D5 and D5\('\) of \texttt{gauge\_metric\_paper/}\allowbreak\texttt{extension\_2026-10-15/}\allowbreak\texttt{gm\_extension\_checks.py}, with its log; the complex form of the condition, the Schur complement over a gauge plane, and the conformal Killing modes and the volume mode on \(S^n\): \texttt{gauge\_metric\_paper/}\allowbreak\texttt{ancillary/}, sections 15--22 (49 of its 136 checks)\\""")

# the gauge-metric submission version and Austermann's records
sub("GM bibitem",
    r"""\bibitem{GaugeMetric} \emph{Which metric on the space of metrics? One gauge principle, and what follows from it: the DeWitt parameter, the conformal sign, the canonical supermetric and the cosmological term}, companion draft, fourth version, 15 October 2026.""",
    r"""\bibitem{GaugeMetric} L.~McCurrach, \emph{Which metric on the space of metrics? One gauge principle, and what follows from it: the DeWitt parameter, the conformal sign, the canonical supermetric and the cosmological term}, in preparation.""")
sub("AustermannNotice", r"""Zenodo, v6, with the correction notice of 15 September 2026""",
    r"""Zenodo, with the correction notice of 15 September 2026""")
sub("AustermannNoGo", r"""the pre-registered kill test}, Zenodo, 16 September 2026""",
    r"""the pre-registered kill test (scripts and results)}, Zenodo, 16 September 2026""")
sub("AlvarezUG bibitem",
    r"""JHEP 05 (2024) 087, arXiv:2310.08555.
""",
    r"""JHEP 05 (2024) 087, arXiv:2310.08555.
\bibitem{AlvarezUG} E.~\'Alvarez, S.~Gonz\'alez-Mart\'{\i}n, M.~Herrero-Valea, C.~P.~Mart\'{\i}n, \emph{Quantum corrections to unimodular gravity}, JHEP 08 (2015) 078, arXiv:1505.01995.
""")

# M5 the statement on the use of language models (as in the gauge-metric paper, without serial commas)
sub("M5 LLM statement",
    "must be declared.\n\n\\appendix\n",
    "must be declared.\n\n\\section*{Use of large language models}\n"
    "Large language models (Anthropic's Claude) were used substantially in the research, drafting and verification of this\n"
    "paper. Every definition, theorem and proof has been reviewed by the author, who takes sole responsibility for the\n"
    "content. The verification scripts listed in Appendix~\\ref{app:sources} were produced with the same assistance.\n\n"
    "\\appendix\n")

tex.write_bytes(s.encode("utf-8"))
print(len(log), "edits:")
for t in log:
    print("  -", t)
