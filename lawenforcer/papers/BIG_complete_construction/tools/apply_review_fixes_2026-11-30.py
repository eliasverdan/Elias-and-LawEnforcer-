"""30 Nov 2026: fixes from the whole-construction review (spectral_route_2026-09/notes/construction_review_2026-11-30/
SYNTHESIS.md §5 A): tree node D0 for the identification premise (A2) and D2 re-graded; node H3 qualified (the exchange
windows sit on the truncated spectral action's quartic); the ledger's baseline stated; a remark on the separation
step (N0 / SO(10), integer spin, BRST) after Cor. cor:separate. Exact-match edits; pre-copy
working/big_before_review_fixes_2026-11-30.tex."""
import io
import os
import shutil

here = os.path.dirname(os.path.abspath(__file__))
big = os.path.join(here, '..', 'big.tex')
pre = os.path.join(here, "../../../archive/papers/BIG_complete_construction_superseded/working/big_before_review_fixes_2026-11-30.tex")
if not os.path.exists(pre):
    shutil.copyfile(big, pre)
s = io.open(big, encoding='utf-8', newline='').read()


def sub(a, b):
    global s
    n = s.count(a)
    if n != 1:
        raise SystemExit('MISMATCH (%d): %r' % (n, a[:100]))
    s = s.replace(a, b)


# 1. tree: node D0 (the identification premise) before D1, and D2 graded "T given D0"
sub(r"""D1. Which symmetry is gauged? & A gauge algebra that acts unitarily lies in the compact part,""",
    r"""D0. Are the physical fermions the fibre's half-spinor? & Identified by a premise (\((A2)\) of the record): the
physical Pati--Salam bundle and its fermions are separate from the fibre (Cor.~\ref{cor:separate}) and take the type of
its half-spinor bundle. & Not a consequence of the geometry: under an observer's rotations the half-spinor carries spin
two and spin one, it is not a physical state of the gauge-fixed graviton (BRST), and without (N0) the type theorem
admits a Lorentz-trivial internal space, the ten scalars of ordinary \(\SO(10)\). & \textsf{P};
Cor.~\ref{cor:separate}, Rem.~\ref{rem:separation}\\\addlinespace[2pt]
D1. Which symmetry is gauged? & A gauge algebra that acts unitarily lies in the compact part,""")
sub(r"""D2. Which matter? & One half-spinor: a generation of sixteen with \(\nu_R\), and the observed hypercharges. & --- &
\textsf{T}; Props~\ref{prop:sixteen}, \ref{prop:hypercharge}\\""",
    r"""D2. Which matter? & One half-spinor: a generation of sixteen with \(\nu_R\), and the observed hypercharges. & --- &
\textsf{T}, given D0; Props~\ref{prop:sixteen}, \ref{prop:hypercharge}\\""")

# 2. H3 qualified
sub(r"""H3. What would select it? & Declared heavy exchanges on \(HH^\dagger\): on the linear field all three are needed,""",
    r"""H3. What would select it? & Declared heavy exchanges on \(HH^\dagger\), added to the truncated spectral action's
quartic \(b\tr(G^2)\), \(b=2c_4>0\): on the linear field all three are needed,""")

# 3. the ledger's baseline
sub(r"""(vii) is a structural reading. What the construction itself must declare is (i), (ii) and (iv):
one discrete datum of the vacuum and two signs.""",
    r"""(vii) is a structural reading. What the construction itself must declare is (i), (ii) and (iv):
one discrete datum of the vacuum and two signs. These entries are stated against the spectral potential, the reference
dynamics of the record: (ii) and (iv) are signs that the truncated spectral action gets wrong, (iii) a breaking it does
not supply, (v) a tuning as in every spectral model. Measured against a generic renormalisable left--right Pati--Salam
potential, (ii)--(v) are ordinary regions of declared couplings, so the count depends on the baseline it is taken
against.""")

# 4. remark on the separation step, after the proof of Cor. cor:separate
sub(r"""group~\cite{ColemanMandula}.
\end{proof}

The \(\so(4)\) factor is no exception.""",
    r"""group~\cite{ColemanMandula}.
\end{proof}

\begin{remark}[What the separation costs]\label{rem:separation}
The selection of the type in Sections~\ref{sec:why} and~\ref{sec:type} uses an internal space on which the Lorentz group
acts: premise (N0) of Theorem~\ref{why:thm:positivity}. Without (N0) the same theorem admits one further case, a
Lorentz-trivial bundle with a positive form, the ten scalars of ordinary \(\SO(10)\) unification. The corollary above
then separates the physical Pati--Salam bundle from the fibre. So the step from the fibre to the physical fermions is a
premise, node D0 of Table~\ref{tree:tab}: the physical bundle and its sixteen fermions take the type of the fibre's
half-spinor bundle without being it. Two facts show that this step is not a consequence of the geometry. Under the
rotations of an observer's frame the half-spinor bundle's fibre is two copies of spin two and one of spin one, so with
only the connection the metric induces the internal index has integer spin. And the gauge-fixed graviton's field
space, with its ghosts, carries an orthosymplectic-invariant form that restricts to \(G_{-1/2}\); the BRST cohomology of
the spinor module of \((V,G_{-1/2})\) is one line in each half-spin module, so the sixteen are not physical states of the
graviton sector~\cite{Record}. The selection is a statement about the type of a separately posited bundle; it does not
supply the bundle, its connection or its dynamics, which is why the questions of Parts~\ref{part:limits}
and~\ref{part:declared} are open.
\end{remark}

The \(\so(4)\) factor is no exception.""")

io.open(big, 'w', encoding='utf-8', newline='').write(s)
print('ok')
