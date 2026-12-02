"""Batch 3 of the restatement submission draft (22 Oct 2026): the fixes from the independent referee report
working/REFEREE_2026-10-22.txt.

Part A applies to any version of the draft (with or without batch 2): MUST-1, SHOULD-1, SHOULD-2 and COULD-1 to -6
and -8. Part B applies only on top of batch 2 (the overlap default): COULD-7 and the referee's condition (2) that
Section 2 say which results come from the gauge-metric paper. COULD-9 is not applied.

Usage: python apply_batch3_referee.py restatement.tex ABSTRACT_arxiv.txt [--part-a-only]"""
import sys
import textwrap
from pathlib import Path

tex, abstract_file = Path(sys.argv[1]), Path(sys.argv[2])
part_a_only = "--part-a-only" in sys.argv[3:]
s = tex.read_bytes().decode("utf-8")
log = []


def sub(tag, old, new):
    global s
    n = s.count(old)
    assert n == 1, f"{tag}: expected one occurrence, found {n}"
    s = s.replace(old, new)
    log.append(tag)


# ---------------------------------------------------------------- part A
# MUST-1: Li's sign on the cone selects the product shape; the separation holds on the linear field
sub("MUST-1 Main Thm E",
    r"""On the composite cone, what the Standard Model shape
would need is a sign, a negative single-trace coefficient under a dominant double
trace, which the spectral action does not supply; that sign selects rank one, and
the common product line is the separate condition of Theorem~\ref{mt:datum}.""",
    r"""On the composite cone, where rank one is the product shape,
what the Standard Model shape would need is a sign, a negative single-trace
coefficient under a dominant double trace, which the spectral action does not
supply. On the linear field the same sign selects rank one but, as a function of
the Takagi values alone, not the product; the product, and with several families a
common product line, is the separate condition of Theorem~\ref{mt:datum}.""")
sub("MUST-1 sec:shape",
    r"""double trace, the regime of Li \cite{Li1974}. The sign selects rank one; the
product line is the separate condition of Corollary~\ref{cor:onebit}.""",
    r"""double trace, the regime of Li \cite{Li1974}. On the cone it selects the product
shape, since there rank one means \(\rank X=1\). On the linear field Li's quartic is
minimal at fixed norm exactly on the rank-one blocks, because
\(\tr[(H^\dagger H)^2]\le(\tr H^\dagger H)^2\) with equality only at rank one, and it
does not tell a product from an entangled rank-one block; the product is then the
separate condition of Corollary~\ref{cor:onebit}.""")

# SHOULD-1: what LMS computed
sub("SHOULD-1 LMS evidence",
    r"""That the rule
agrees throughout this window rests on the numerical results of \cite{LMS}, for pure gravity with \(\Lambda\le0\) in
the canonical ensemble, at fixed period.""",
    r"""That the rule
agrees throughout this window is a numerical finding of \cite{LMS} for pure gravity with \(\Lambda\le0\) in the
canonical ensemble (Euclidean Schwarzschild--AdS black holes in cavities, \(\Lambda=0\) included, and static, spherically
symmetric perturbations, in four dimensions with checks in three and five), which they offer as a hypothesis for
general saddles.""")

# SHOULD-2: BAU-D with its qualifiers
sub("SHOULD-2 BAU-D",
    r"""A scan of the lightest neutrino mass across the Dirac phase \(\delta\)
was run: its certified lower bound on that mass depends on \(\delta\), \(3\)--\(4.25\)~meV
for \(\delta\) between \(124^\circ\) and \(244^\circ\) and at most \(1\)~meV elsewhere.""",
    r"""A scan of the lightest neutrino mass across the Dirac phase \(\delta\) in the
leptogenesis completion was run. In one of the two declared thermal histories the
lower bound it certifies depends on \(\delta\): \(3\)--\(4.25\)~meV for \(\delta\)
between \(124^\circ\) and \(244^\circ\), and at most \(1\)~meV over the rest of the
\(3\sigma\) range, up to \(364^\circ\) (normal ordering). In the other history nothing
was certified, so the dependence is not robust.""")

# COULD-1: row A31
sub("COULD-1 A31",
    r"""the gauge planes of volume-preserving and Weyl-transverse diffeomorphisms, exact, \cite[Rem.~5.2]{GaugeMetric}, and checks D5 and D5\('\) of \texttt{gauge\_metric\_paper/}\allowbreak\texttt{extension\_2026-10-15/}\allowbreak\texttt{gm\_extension\_checks.py}, with its log; the complex form of the condition, the Schur complement over a gauge plane, and the conformal Killing modes and the volume mode on \(S^n\): \texttt{gauge\_metric\_paper/}\allowbreak\texttt{ancillary/}, sections 15--22 (49 of its 136 checks)\\""",
    r"""the gauge planes of volume-preserving and Weyl-transverse diffeomorphisms, exact: \cite[Rem.~5.2]{GaugeMetric}, checked in section 22 of its ancillary script, and, as an earlier exploratory record, checks D5 and D5\('\) of \texttt{gauge\_metric\_paper/}\allowbreak\texttt{extension\_2026-10-15/}\allowbreak\texttt{gm\_extension\_checks.py}; the complex form of the condition, the Schur complement over a gauge plane, and the conformal Killing modes and the volume mode on \(S^n\): \texttt{gauge\_metric\_paper/}\allowbreak\texttt{ancillary/}, sections 15, 20 and 22\\""")

# COULD-2: the hypothesis n >= 3 of GM Prop. 3.6
sub("COULD-2 n>=3",
    r"""Read over complex null covectors it is not: for any nondegenerate complex
metric, the complex""",
    r"""Read over complex null covectors it is not: for any nondegenerate complex
metric (\(n\ge3\)), the complex""")

# COULD-3: rem:sign wording
sub("COULD-3 conformal direction",
    r"""In both restricted formulations the condition fixes nothing on the conformal direction, which is free in the first and
lies in the radical in the second; what it leaves is the form on""",
    r"""In neither restricted formulation does the condition give the conformal direction a sign: it is unconstrained in the
first and lies in the radical in the second. What the condition leaves is the form on""")
sub("COULD-3 forces on the fibre",
    r"""the chirality of the family, is what the full diffeomorphism group leaves on the fibre.""",
    r"""the chirality of the family, is what full diffeomorphism invariance forces on the fibre.""")
sub("COULD-3 symbol level",
    r"""of the contour rule of Liu, Marolf and Santos \cite{LMS}. Relative to it""",
    r"""of the contour rule of Liu, Marolf and Santos \cite{LMS}, at the level of the symbol. Relative to it""")

# COULD-4: S1 wording
sub("COULD-4 Main Thm D",
    r"""Taken as the group of the whole theory, a
premise, it admits""",
    r"""Taken, as a premise, as the group of the whole
theory, it admits""")
sub("COULD-4 global form",
    r"""Here it follows from the global form of the
fermions once that form is taken for the whole theory; its extension to every boson
is a premise, since the product and quotient theories have the same local physics.""",
    r"""Here it follows from the global form fixed by the
fermions once that form is taken, as a premise, for every field; local physics cannot
decide the premise, since for the same fields the product and quotient theories
differ only globally.""")

# COULD-5: so(10), an algebra like the others
sub("COULD-5 so(10)", r"""\(\so(9)\) or \(\SO(10)\); the dynamics,""", r"""\(\so(9)\) or \(\so(10)\); the dynamics,""")

# COULD-6: two S5 replacements
sub("COULD-6 lock scan", r"""analytic derivative check and a fresh seed, confirms that the lock holds""",
    r"""analytic derivative check and a fresh seed, again found none""")
sub("COULD-6 Delta B", r"""the exact \(\Delta B=1\) conservation that""",
    r"""the exact absence of \(\Delta B=1\) processes that""")

# COULD-8: the abstract's last condition
old_abs = "It reduces to one condition, stable under quantum corrections: each family has exactly one heavy right-handed " \
          "neutrino, all on a common product line."
new_abs = "It reduces to one technically natural condition: each family has exactly one heavy right-handed neutrino, all " \
          "along one common direction."
a_txt = abstract_file.read_text(encoding="utf-8").strip()
assert a_txt.count(old_abs) == 1
a_txt = a_txt.replace(old_abs, new_abs)
assert len(a_txt) <= 1920
abstract_file.write_bytes((a_txt + "\n").encode("utf-8"))
latex = a_txt
for x, y in [("(6,4)", r"\((6,4)\)"), ("SO(10)", r"\(\SO(10)\)"), ("Pati-Salam", "Pati--Salam"),
             ("Majorana-Weyl", "Majorana--Weyl")]:
    latex = latex.replace(x, y)
body = textwrap.fill(latex, width=118, break_long_words=False, break_on_hyphens=False)
i = s.index("\\begin{abstract}\n") + len("\\begin{abstract}\n")
j = s.index("\\end{abstract}")
s = s[:i] + body + "\n" + s[j:]
log.append(f"COULD-8 abstract ({len(a_txt)} characters)")

# ---------------------------------------------------------------- part B (only on top of batch 2)
if not part_a_only:
    sub("COULD-7 lem:quadric (ii)",
        r"""two components exchanged by \(k\mapsto-k\), and \(Q(-k)=Q(k)\).""",
        r"""two components exchanged by \(k\mapsto-k\), and \(Q(-k)=Q(k)\). A polynomial that vanishes on an open subset of a
component vanishes on the whole component, so \(Q\) vanishes on the whole cone, and (i) applies.""")
    sub("COULD-7 thm:gauge",
        r"""For the symmetric part, Lemma~\ref{lem:quadric} under (a), or the product hypothesis under
(b), gives""",
        r"""For the symmetric part, Lemma~\ref{lem:quadric} under (a), or the product hypothesis under
(b), together with the symmetries of \(B\) and a polarisation in \(k\), gives""")
    sub("COULD-7 prop:volume (ii)",
        r"""(ii) This is \cite[Prop.~7.1(iii)]{GaugeMetric} at \(n=4\): the first derivative gives""",
        r"""(ii) The first statement is \cite[Prop.~7.1(iii)]{GaugeMetric} at \(n=4\): the first derivative gives""")
    sub("COULD-7 prop:volume (v)",
        r"""under \(\tau_u\), the conformal mode satisfies \(T_gg=-g\) and is even, and a traceless spatial mode or the lapse-like
mode is fixed by both.""",
        r"""under \(\tau_u\), the conformal mode satisfies \(T_gg=-g\) and is even, and a traceless spatial mode or the lapse-like
mode is fixed by both. Since \(G_{-1/2}(h,R_uh)\) is positive, the eigenspaces of \(R_u\) are definite, so the
stabiliser is the sum of their orthogonal algebras, \(\so(6)\oplus\so(4)\).""")
    sub("condition (2) Section 2 attribution",
        "\\section{The fibre and the DeWitt family}\\label{sec:fibre}\n\n",
        "\\section{The fibre and the DeWitt family}\\label{sec:fibre}\n\n"
        "Lemma~\\ref{lem:quadric} to Corollary~\\ref{cor:conformalsign} and Proposition~\\ref{prop:volume} are proved in\n"
        "the companion paper \\cite{GaugeMetric}, apart from the additions noted in their proofs; they are restated here,\n"
        "with outlines of the proofs, because the selection results rest on them.\n\n")
    sub("condition (2) thm:gauge header",
        r"""\begin{theorem}[A gauge characterisation of the DeWitt metric]\label{thm:gauge}""",
        r"""\begin{theorem}[A gauge characterisation of the DeWitt metric {\cite{GaugeMetric}}]\label{thm:gauge}""")

tex.write_bytes(s.encode("utf-8"))
print(len(log), "edits:")
for t in log:
    print("  -", t)
