# 18 Nov 2026. Applies items S7-1 to S7-8 of ../AUDIT_2026-11-18.txt to S7.tex (S7-9 left out, as the audit leans).
import io, os, shutil, sys
here = os.path.dirname(os.path.abspath(__file__))
src = os.path.join(here, 'S7.tex')
pre = os.path.join(here, '../../archive/papers/S7_specification_superseded/S7_before_audit_2026-11-18.tex')
if not os.path.exists(pre):
    shutil.copyfile(src, pre)
s = io.open(src, encoding='utf-8', newline='').read()
nl = '\r\n' if '\r\n' in s else '\n'
s = s.replace('\r\n', '\n')

def rep(a, b):
    global s
    if s.count(a) != 1:
        print('anchor count', s.count(a), ':', a[:70]); sys.exit(1)
    s = s.replace(a, b, 1)

# S7-1
rep(r"""Whether any completion has a mediator of
positive norm in that channel at the weights needed has not been tested.""",
r"""A screen of the record, refereed once, tested this in part~\cite{Record}. With compact weights of gauge type
(Remark~\ref{rem:casimir}\,(iii)) and both sextets as whole multiplets, case (a) needs \(g_R^2L_R>3g_4^2L_4\), and the
largest ratio found is \(1.35\). The vectors of \(\SO(10)\) in the \((\rep6,\rep2,\rep2)\) channel, taken with the sign
of the compact weights, give \(a_p\le a_6\) at leading logarithm, which meets neither (a) nor (b). A weight of the
opposite sign in that channel, the case of Remark~\ref{rem:casimir}\,(ii), has three candidate sources in the record: a
vector of negative norm; the same \(\SO(10)\) vectors when the boundary lies within a factor of about \(0.6\) to \(1\)
of their mass, where the sign depends on the scheme; and a declared multiplet whose action on the Dirac block is not
computed. So the screen leaves the question undetermined, and no input moves. Finite parts at the threshold, two-loop
running and two-step breaking were not computed.""")
# S7-2
rep(r"""\item \emph{A \((\rep6,\rep2,\rep2)\) mediator of positive norm} at the weights that Proposition~\ref{prop:three} needs for a
linear rule of one sign, for example from
\(\SO(10)\) thresholds; not computed.""",
r"""\item \emph{A weight in the \((\rep6,\rep2,\rep2)\) channel} of the sign and size that Remark~\ref{rem:casimir}\,(ii) or
Proposition~\ref{prop:three} needs, from a source of positive norm. The screen described after
Proposition~\ref{prop:three} leaves it undetermined: at leading logarithm the \(\SO(10)\) vectors with the sign of the
compact weights fail, and the finite parts at their threshold are not computed.""")
# S7-3
rep(r"""carries Pati--Salam charge leaves K1.""",
r"""carries Pati--Salam charge leaves K1.
\item \emph{K1 takes the connection as an input.} A later search of the record for an origin of the gauge fields,
refereed, found none~\cite{Record}, and K1 stands as stated. Three of its results bear on K1.
\begin{itemize}
\item Existence is conditional. If the fermions are light because a local symmetry forbids their masses, some subgroup
of the compact group is gauged, and nothing more follows. The subgroup may be finite: the volume element of the fibre's
Clifford algebra lies in \(\Spin(6)\times\Spin(4)\) and acts on the \(\rep{16}\) as \(i\), so the cyclic group of order
four that it generates forbids every mass term, and a discrete gauge symmetry has no gauge field. If the symmetry is
assumed continuous, one generic \(\uu(1)\) in the compact algebra is enough. The Pati--Salam type does not follow.
\item The bundle is separate for a classical reason. Suppose the matter is one half-spin module of a field space that
contains the graviton and the vector fields of a gauge group, and the group acts through the spin group and trivially
on the graviton. Then the module is self-conjugate and every component has a mass term: a spinor of the larger
orthogonal group holds families together with their conjugates~\cite{WilczekZee1982}. A reflection, such as spatial
parity, is not covered. This is a reason for the separation under that premise, not an origin for the gauge fields.
\item Theories with the gauge fields first, and the metric a composite of their curvature, exist as kinematics for the
complex linear theory, with Yang--Mills fields for the centraliser of the gravitational
\(\SU(2)\)~\cite{TorresGomezKrasnov2010}. Their couplings and masses are free parameters, no route was found that puts
the family inside the connection, and for an enlarged group the coupling of fermions as separate fields is not known to
work~\cite{KrasnovPercacci2018}. The record grades this as model building: it fixes no declared input.
\end{itemize}
No premise examined forces the connection to exist. The gauge principle, with its premises named, asks for it and
supplies no origin. That the compact group is gauged, with a connection, stays input (vii) of Table~\ref{tab:ledger}.""")
# S7-4 and S7-8
rep(r"""The three-family opening of Theorem~\ref{thm:casimir} & Proposition~\ref{prop:three}. & R\\""",
r"""The three-family opening of Theorem~\ref{thm:casimir} & Proposition~\ref{prop:three}. & R\\
Origins for the gauge fields: an enlarged internal space, gauge fields first with a composite metric, premises that
would force a connection & No origin found. Existence is conditional and can be met by a finite group; with the
graviton in the field space the half-spin module is self-conjugate; the gauge-first theories fix no input; the gauge
principle supplies no origin (Section~\ref{sec:kept}). & R\\
Weights of gauge type for (iv) and the ordering, with unequal couplings and a weight in the \((\rep6,\rep2,\rep2)\)
channel & Undetermined; no input moves. Remark~\ref{rem:casimir}\,(iii) and the text after
Proposition~\ref{prop:three}. & R\\""")
# S7-5
rep(r"""sign of the boundary mass.""",
r"""sign of the boundary mass. With unequal couplings the compact weights are of gauge type,
\(a_6:a_L:a_R=g_4^2L_4:\tfrac12g_L^2L_L:\tfrac12g_R^2L_R\) for \(w=(-a_6,-a_L,-a_R,p)\), with \(L_i\) the logarithms.
With both sextets as whole multiplets, both orderings at one family then need \(g_R^2L_R>g_4^2L_4\) and a positive
weight in the fourth channel with \(a_6<p<\tfrac12a_6+a_R\), a case of (ii). In a screen of the record, refereed once,
at leading logarithm and with the Pati--Salam running above \(m_R\), the condition on the couplings fails by five per
cent for a boundary at the scale where \(g_R=g_4\), about \(1.2\times10^{15}\)~GeV for the benchmark content, and
holds for boundaries above about \(3\times10^{16}\)~GeV~\cite{Record}.""")
# S7-6
rep(r"""\end{thebibliography}""",
r"""\bibitem{WilczekZee1982} F.~Wilczek, A.~Zee, \emph{Families from spinors}, Phys.\ Rev.\ D 25 (1982) 553, \doi{10.1103/PhysRevD.25.553}.
\bibitem{TorresGomezKrasnov2010} A.~Torres-Gomez, K.~Krasnov, \emph{Gravity--Yang--Mills--Higgs unification by enlarging the gauge group}, Phys.\ Rev.\ D 81 (2010) 085003, \arxiv{0911.3793}, \doi{10.1103/PhysRevD.81.085003}.
\bibitem{KrasnovPercacci2018} K.~Krasnov, R.~Percacci, \emph{Gravity and unification: a review}, Class.\ Quantum Grav.\ 35 (2018) 143001, \arxiv{1712.03061}, \doi{10.1088/1361-6382/aac58d}.
\end{thebibliography}""")
# S7-7
rep(r"""R6 were added after the fourth read.""",
r"""R6 were added after the fourth read. The item on the origin of the gauge fields in Section~\ref{sec:kept}, the sentences on weights of gauge type in
Remark~\ref{rem:casimir} and after Proposition~\ref{prop:three}, the sixth open problem of Section~\ref{sec:open} and
the two corresponding rows of Table~\ref{tab:screens} were added on 18 November 2026 from refereed notes of the record.
Their text in this paper has not been read by a referee.""")
rep(r"""\date{Draft, 16 November 2026 (revised after four referee reads)}""",
    r"""\date{Draft, 18 November 2026 (four referee reads on 16 November; later additions unread)}""")
io.open(src, 'w', encoding='utf-8', newline='').write(s.replace('\n', nl))
print('ok')
