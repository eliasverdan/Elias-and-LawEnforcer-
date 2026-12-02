"""Apply REFEREE2_S8_2026-11-17.txt to tools/S8_src.tex. Each anchor must match exactly once."""
import pathlib, sys
P = pathlib.Path(__file__).resolve().parent / 'S8_src.tex'
s = P.read_text(encoding='utf-8')
R = [
# M2 abstract
(r"""Our main result is a conditional uniqueness theorem. At a flat point, and at the level of symbols, if the
gauge directions of the internal space are those of the diffeomorphisms acting on a section built from the metric,
then the internal space is the space of metric variations, with \(\lambda=-1/2\) and signature \((6,4)\). The
distinguishing principle is that diffeomorphisms are the only gauge redundancy acting on the internal space. It is a
premise, and we do not derive it.""",
 r"""Our main result is a conditional uniqueness theorem. Let one generation be a half-spin module of the
internal space, and let the gauge directions of that space be null with a positive physical quotient. At a flat
point, and at the level of symbols, if those gauge directions are the ones of the diffeomorphisms acting on the
section built from the metric, then the internal space is the space of metric variations, with \(\lambda=-1/2\) and
signature \((6,4)\). The distinguishing principle is that the pure-gauge directions of the internal space are those
of the diffeomorphisms and of nothing else. It is a premise, and we do not derive it."""),
# S1 (A1), (A2), (A5)
(r"""with a nondegenerate symmetric bilinear form \(B\), invariant under the Lorentz isotropy group of the metric at
\(x\), which acts nontrivially on \(T\).""",
 r"""with a nondegenerate symmetric bilinear form \(B\), invariant under the connected Lorentz group at \(x\), or its
spin cover \(\Spin^+(1,3)\), which acts nontrivially on \(T\)."""),
(r"""\item \emph{Fermions.} The fermions of one family form a half-spin module of \((T,B)\), with the Standard Model
algebra embedded in a compact subalgebra of \(\so(T,B)\).""",
 r"""\item \emph{Fermions.} A half-spin module of \((T,B)\) carries the net chiral content of one family, with the
Standard Model algebra embedded in a compact subalgebra of \(\so(T,B)\)."""),
(r"""\item \emph{Diffeomorphisms only.} \(x\) is a flat point, and the gauge planes are spanned by the symbols of the
diffeomorphism action on a section built from the metric. No other gauge redundancy contributes to them.""",
 r"""\item \emph{Diffeomorphisms only.} \(x\) is a flat point (the metric is flat near \(x\)), and the gauge planes are
spanned by the symbols of the diffeomorphism action at the natural section built from the metric or its jets. No
other gauge redundancy contributes to them."""),
# m7
(r"""the four
negative directions are as many as the gauge directions, and they are not physical degrees of freedom""",
 r"""the four
negative directions are as many as the gauge directions, and the physical modes are positive"""),
# S11
(r"""The Main Theorem supersedes both by dropping the natural-bundle premise.""",
 r"""The Main Theorem drops the natural-bundle premise of both, at the price of working at a flat point."""),
# status table: M1, S6, m6
(r"""Proved here in full & Lemma~\ref{why:lem:net}; Propositions~\ref{prop:inertia}, \ref{prop:gaugestructure},
\ref{why:prop:where}, \ref{why:prop:reflect}; Corollary~\ref{cor:conformalsign}; Lemmas~\ref{why:lem:index},
\ref{wn:lem:weights}, \ref{wn:lem:reach}; Proposition~\ref{wn:prop:criterion}; Theorem~\ref{wn:thm:diffeo}; the
propositions of Section~\ref{sec:type} except~\ref{type:time}; Section~\ref{fg:sub:pure};
Proposition~\ref{prop:spinps}\\""",
 r"""Proved here in full & Lemma~\ref{why:lem:net}; the signature statement of Proposition~\ref{why:prop:fact};
Propositions~\ref{prop:inertia}, \ref{prop:gaugestructure}, \ref{why:prop:where}, \ref{why:prop:reflect};
Corollary~\ref{cor:conformalsign}; Lemmas~\ref{why:lem:index}, \ref{wn:lem:weights}, \ref{wn:lem:reach};
Proposition~\ref{wn:prop:criterion}; Theorem~\ref{wn:thm:diffeo}; Theorem~\ref{mt:type} and the propositions of
Section~\ref{sec:type} except~\ref{type:time}; Section~\ref{fg:sub:pure}; Proposition~\ref{prop:spinps} (except its
last sentence, which uses the finite triple of~\cite{Big})\\"""),
(r"""Proved here in outline, with the computation in the record~\cite{Record} & Proposition~\ref{why:prop:fact};""",
 r"""Proved here in outline, with the computation in the record~\cite{Record} & the rest of
Proposition~\ref{why:prop:fact} (one family and its hypercharge on the \(6+4\) embedding);"""),
(r"""Checked numerically & Sections~\ref{sec:why} and~\ref{sec:widen}: every statement was also checked by scripts
archived in the record~\cite{Record}\\""",
 r"""Checked numerically & the statements of Sections~\ref{sec:why} and~\ref{sec:widen} were also checked by scripts
archived in the record~\cite{Record}\\"""),
(r"""The proof of the Main Theorem is complete in this paper, given Theorem~\ref{thm:gauge}. Three of our own references
are unpublished~\cite{Big,SFour,SFive}. No step of the Main Theorem depends on them.""",
 r"""The proof of the Main Theorem is complete in this paper. It uses Lemma~\ref{why:lem:net}, the signature statement
of Proposition~\ref{why:prop:fact}, Lemmas~\ref{why:lem:index}, \ref{wn:lem:weights} and~\ref{wn:lem:reach}, and the
identity~\eqref{fib:star}. Four of our own references are unpublished~\cite{GaugeMetric,Big,SFour,SFive}. No step of
the Main Theorem depends on them."""),
# m2
(r"""and no
Yang--Mills connection with propagating gauge bosons is built from a Lorentzian metric by a regular or
frame-associated natural rule~\cite[Thm.~15.4]{Big},~\cite{SFive}.""",
 r"""and no
Yang--Mills connection of compact type with gauge waves at linear order around flat space is built from a Lorentzian
metric by a regular or frame-associated natural rule~\cite[Thm.~15.4]{Big},~\cite{SFive}."""),
# M3 object (c)
(r"""\item \emph{The indefinite inner product of covariant quantisation}: in a covariant gauge the one-graviton states of
momentum \(k\) are labelled by polarisation tensors in \(V\otimes\C\), and their inner product is a Hermitian form on
\(V\) fixed by the gauge-fixed kinetic operator. It depends on the gauge, and in general on \(k\).""",
 r"""\item \emph{The indefinite inner product of covariant quantisation}: in the Feynman--de~Donder gauge the field
equation is \(\Box h=0\), the one-graviton states of a null momentum \(k\) are labelled by polarisation tensors in
\(V\otimes\C\), and their inner product is the Hermitian extension of the form that multiplies \(\Box\) in the
gauge-fixed action. In a de~Donder gauge with another weight the symbol of the gauge-fixed operator is not
\(\langle k,k\rangle\) times a form on \(V\), the unphysical sector contains dipole states, and no single form on
\(V\) plays this role~\cite{NakanishiOjima1990}."""),
(r"""In every covariant gauge the gauge modes have zero norm for (c), and (d) is positive. Neither fact involves (a). What
(P) adds is the requirement that one form on \(V\), independent of \(k\), serve as (c) for all light-like \(k\) at
once. It identifies (a) with (c). In the minimal, Feynman--de~Donder, gauge this holds: the gauge-fixed kinetic operator
is \(G_{-1/2}(h,\Box h)\) up to normalisation~\cite{tHooftVeltman1974,BarvinskyVilkovisky1985}, so (c) is the
\(k\)-independent form \(G_{-1/2}\). Theorem~\ref{thm:gauge} is the converse: a \(k\)-independent form with null gauge
planes is that one. So (P) is equivalent to the statement that \emph{the internal quadratic space is the polarisation
space of the graviton with its covariant inner product, in the one gauge in which that product does not depend on the
momentum}.""",
 r"""In every covariant gauge the pure-gauge states have zero norm and are orthogonal to the physical ones, and (d) is
positive. Neither fact involves (a). What (P) adds is the requirement that one form on \(V\), independent of \(k\),
have null gauge planes for all light-like \(k\) at once. In the minimal, Feynman--de~Donder, gauge the form (c) does
this: the gauge-fixed kinetic operator is \(G_{-1/2}(h,\Box h)\) up to
normalisation~\cite{tHooftVeltman1974,BarvinskyVilkovisky1985}, so (c) is the \(k\)-independent form \(G_{-1/2}\).
Theorem~\ref{thm:gauge} is the converse: a \(k\)-independent form with null gauge planes is a multiple of that one. So
(P), with graviton positivity to fix the sign, holds exactly when \emph{the internal quadratic form is, up to a
positive factor, the covariant inner product on the graviton's polarisations in the Feynman--de~Donder gauge}. Within
the linear de~Donder family that is the only gauge whose symbol is \(\langle k,k\rangle\) times a form on \(V\)
(Remark~\ref{fib:chain}). In this sense (P) identifies (a) with (c)."""),
# M4 + S3
(r"""First, the selection of the type in Sections~\ref{sec:why}
and~\ref{sec:type} uses only the sign \(\lambda<-1/4\), and the sign needs less than (P). By
Corollary~\ref{cor:conformalsign}(i)--(ii) it follows from a count: four null gauge directions with a positive
quotient need four negative directions, and within the DeWitt family that is \(\lambda<-1/4\). Second, other
routes reach the same form without (P): the canonical reduction of \(G_\lambda\) is the supermetric of the
ADM kinetic term exactly at \(\lambda=-1/2\), and \(G_{-1/2}\) is the Hessian of the volume density
(Remark~\ref{fib:chain}). These add support. They do not derive (P).""",
 r"""First, the selection of the type in Sections~\ref{sec:why}
and~\ref{sec:type} uses only the sign \(\lambda<-1/4\), and the sign is a weaker consequence of (P). By
Corollary~\ref{cor:conformalsign}(i)--(ii) it follows from a count. A form with a totally null subspace of the
dimension of the gauge planes, four, has at least four negative directions, and within the DeWitt family, with the
gravitons positive, that is \(\lambda<-1/4\). The null subspace need not be a gauge plane. Requiring that it be one,
for every light-like \(k\), is (P) and gives the value. We give no independent motivation for the weaker condition.
Second, another route reaches the same form without (P): the canonical reduction of \(G_\lambda\) is the supermetric
of the ADM kinetic term exactly at \(\lambda=-1/2\). In the variables \(g_{\mu\nu}\), \(G_{-1/2}\) is also the Hessian
of the volume density, but in the inverse-metric variables the same Hessian is \(G_{+1/2}\), so that route depends on
the choice of variables (Remark~\ref{fib:chain}). The first adds support. Neither derives (P)."""),
# S2 theorem (iii)
(r"""\item \(x\) is a flat point, and \(s\) is the natural section built from the metric or from its jets (the standing
hypothesis).""",
 r"""\item \(T\) is the fibre at \(x\) of a bundle on which diffeomorphisms act, or the tangent space of its fibre at
\(s(x)\); \(s\) is the natural section built from the metric or from its jets; and \(x\) is a flat point (the standing
hypothesis)."""),
# M1(ii) proof
(r"""So \(\varphi_0\) is an isomorphism, and (N3a) pulled back is
condition (P), which by Theorem~\ref{thm:gauge}(a) gives \(c\,G_{-1/2}\).""",
 r"""So \(\varphi_0\) is an isomorphism. By Schur's lemma the pulled-back form
is \(a\,\tr(g^{-1}hg^{-1}h')+b\,\tr(g^{-1}h)\tr(g^{-1}h')\), and by~\eqref{fib:star} its value on
\(k\odot\xi,k\odot\zeta\) at a null \(k\) is \((2a+4b)\langle k,\xi\rangle\langle k,\zeta\rangle\). So (N3a) gives
\(b=-a/2\): the form is \(a\,G_{-1/2}\). (Theorem~\ref{thm:gauge}(a) gives the same without assuming symmetry or
invariance.)"""),
(r"""Proposition~\ref{prop:gaugestructure} and
(N3b\(^+\)) give \(c>0\) and \((6,4)\).""",
 r"""Proposition~\ref{prop:gaugestructure} and
(N3b\(^+\)) give \(a>0\) and \((6,4)\)."""),
# S4 remark status
(r"""The Pati--Salam symmetry of Section~\ref{sec:type} acts on the fermions,
its connection lives on a separate bundle, and it contributes no gauge plane in \(T\)~\cite[Sec.~15]{Big}.""",
 r"""In the complete account the Pati--Salam bundle is taken to be separate
from the fibre~\cite[Cor.~15.2]{Big}: its gauge transformations act on the fermions and not on the internal field, so
they contribute no gauge plane in \(T\). The separation is a choice. It is supported by the result that, when the
local symmetries that shift the metric fluctuation are the diffeomorphisms, a compact group acting on it as a
symmetry acts trivially~\cite[Lemma~15.7]{Big}."""),
(r"""Then every local redundancy of the internal field is induced by one of the metric, and for
general relativity those are the diffeomorphisms. So (iv) follows from the reading of the internal space as a space
of values of a field built from the metric alone.""",
 r"""Then every local redundancy of the internal field is induced by one of the metric, and for
general relativity those are the diffeomorphisms. In the unimodular and Weyl-invariant formulations they are
different, and the conclusion fails (Remark~\ref{rem:sign}). So (iv) follows from the reading of the internal space
as a space of values of a field built from the metric alone. This reading is a sufficient condition, and it is close
to the conclusion: it already says that the internal degrees of freedom are those of the metric. It relocates the
premise. It does not justify it."""),
# S9 time remark
(r"""It equals the geometric one composed with a charge conjugation, an internal map of determinant \(-1\) on \(V_+\), and
no element of \(\rho(\mathrm O(1,3))\) supplies such a map (part~(iii)).""",
 r"""It differs from the geometric one by a charge conjugation, which induces a map of determinant \(-1\) on \(V_+\), and
no element of \(\rho(\mathrm O(1,3))\) supplies such a map (part~(iii)). Part~(iii) tests the charges \(q_k\) of
\(\su(4)\) only."""),
(r"""Part~(ii), that the geometric time reversal is parity times CPT, uses the CPT theorem, and so holds for local,
Lorentz-invariant, Hermitian Lagrangians on these fermions.""",
 r"""In part~(ii) the identity \(\mathcal P\mathcal T=\Theta\) is algebraic. The equivalence of invariance under
\(\mathcal T\) and under \(\mathcal P\) uses the CPT theorem, and so holds for local, Lorentz-invariant, Hermitian
Lagrangians on these fermions with the usual connection between spin and statistics."""),
# S6 section 6 framing
(r"""Section~\ref{fg:sub:finite} reports results of companion work, and nothing else in the paper depends on
it.""",
 r"""Section~\ref{fg:sub:finite} reports results of companion work. Apart from Proposition~\ref{type:time} and the last
sentence of Proposition~\ref{prop:spinps}, which use its real structures and its finite triple, nothing else in the
paper depends on it."""),
# S12
(r"""

A pure vacuum is thus sufficient for the breaking to the Standard Model. Nothing here shows that the vacuum is pure.
That is a dynamical question, and in the complete account it is a declared input~\cite[Sec.~16]{Big}.""",
 r"""

A pure vacuum in the right-handed carrier is thus sufficient for the breaking to the Standard Model. Nothing here
shows that the vacuum is pure. That is a dynamical question, and in the complete account it is a declared
input~\cite[Sec.~16]{Big}."""),
(r"""They cannot be checked from this paper alone, and no result of
Sections~\ref{sec:fibre}--\ref{sec:type} uses them.}""",
 r"""They cannot be checked from this paper alone, and no result of
Sections~\ref{sec:fibre}--\ref{sec:widen} uses them. Proposition~\ref{type:time} and the last sentence of
Proposition~\ref{prop:spinps} use the real structures and the finite triple described here.}"""),
# m4
(r"""Vacuum & a pure spinor has the Standard Model stabiliser & why the vacuum should be pure\\""",
 r"""Vacuum & a pure spinor of the right-handed carrier has the Standard Model stabiliser & why the vacuum should be
pure\\"""),
# S7
(r"""Three premises of the Main Theorem are not derived, and each is a research question.""",
 r"""None of the premises of the Main Theorem is derived. (A1), with (N0), says what is meant here by a geometric
internal space. The others raise three research questions."""),
(r"""reduces it to the
identification of that metric with the covariant inner product of the graviton's polarisations, and gives the""",
 r"""reduces it to the
identification of that metric with the covariant inner product of the graviton's polarisations in the
Feynman--de~Donder gauge, and gives the"""),
(r"""\item \emph{Why should diffeomorphisms be the only gauge redundancy acting on the internal space?}""",
 r"""\item \emph{Why should the pure-gauge directions of the internal space be those of the diffeomorphisms and of
nothing else?}"""),
(r"""Positivity of the physical modes is unitarity. The half-spin""",
 r"""Positivity of the physical modes is unitarity once \(B\) is read as the covariant inner product, which is the
identification of Section~\ref{fib:sub:status}. The half-spin"""),
# m3
(r"""and conversely one generation needs a ten-dimensional space
(Lemma~\ref{why:lem:net}).""",
 r"""and conversely one generation needs a ten-dimensional space if it is a half-spin
module of a quadratic space (Lemma~\ref{why:lem:net})."""),
# m5
(r"""It is not the frame bundle of the fibre with the structure the metric induces, since
no part of \(\so(6,4)\) commutes with the Lorentz image~\cite[Sec.~15]{Big}.""",
 r"""It is not the frame bundle of the fibre with the structure the metric induces, because
Pati--Salam would then act on the graviton polarisations, and no part of \(\so(6,4)\) commutes with the Lorentz
image~\cite[Sec.~15]{Big}."""),
# S8 pointers
(r"""The
spectral action on the finite geometry accommodates the fermions and does not select
them~\cite[Secs.~19--20]{Big}.""",
 r"""The
spectral action takes the module as an input~\cite[Sec.~6]{Big}; it does not select it."""),
(r"""both excluded, and it does not select the vacuum~\cite[Secs.~19--20]{Big}.""",
 r"""both excluded, and it does not select the vacuum~\cite[Secs.~17--18 and~20.1]{Big}."""),
# S5 + S10 conclusion
(r"""Why
should diffeomorphisms be the only gauge redundancy acting on the internal space?""",
 r"""Why
should the pure-gauge directions of the internal space be those of the diffeomorphisms and of nothing else?"""),
(r"""It shows that, among the ten-dimensional spaces that could carry one generation, the space of metric
variations is distinguished by one stated principle.""",
 r"""It shows that, among the six internal spaces that pass (A1)--(A4), the space of metric variations is the
one whose gauge directions are those of the diffeomorphisms."""),
]
bad = []
for a, b in R:
    n = s.count(a)
    if n != 1:
        bad.append((n, a[:90]))
    else:
        s = s.replace(a, b)
if bad:
    for n, a in bad:
        print('NO UNIQUE MATCH', n, repr(a))
    sys.exit(1)
P.write_text(s, encoding='utf-8', newline='\n')
print('applied', len(R))
