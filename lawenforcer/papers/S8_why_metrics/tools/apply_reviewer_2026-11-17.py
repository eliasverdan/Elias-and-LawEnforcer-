"""Revision of tools/S8_src.tex after the external reviewer's assessment (REVIEW_2026-11-17.md).
Wholesale replacement of the abstract + introduction and of the scope section; insertions elsewhere.
Each anchor must match exactly once."""
import pathlib, sys
P = pathlib.Path(__file__).resolve().parent / 'S8_src.tex'
s = P.read_text(encoding='utf-8')

def between(text, start, end, new, keep_end=True):
    a = text.index(start); b = text.index(end, a)
    assert text.count(start) == 1, start
    return text[:a] + new + (text[b:] if keep_end else text[b + len(end):])

def once(text, old, new):
    assert text.count(old) == 1, (text.count(old), old[:70])
    return text.replace(old, new)

# ------------------------------------------------------------------ abstract and introduction
INTRO = r"""\begin{abstract}
One generation of quarks and leptons, with a right-handed neutrino, can be represented as a half-spinor of a
ten-dimensional quadratic space. The space of metric variations at a point of a four-dimensional spacetime is also
ten-dimensional, and it carries the DeWitt quadratic form, of signature \((6,4)\) on a Lorentzian spacetime, with
compact type Pati--Salam. This correspondence is known. We ask what geometric principle, if any, distinguishes the
space of metrics from other ten-dimensional spaces that could carry one generation, and we answer under stated
premises. If one generation is a half-spin module of a quadratic space, that space has dimension ten and signature
\((6,4)\), \((4,6)\) or definite. On the space of metrics, the condition that the pure-gauge part of every light-like
wave have zero length characterises the DeWitt parameter \(\lambda=-1/2\), and positivity of the graviton then gives
signature \((6,4)\). Positivity of the physical modes alone does not single out the space of metrics. It admits
exactly six ten-dimensional bosonic Lorentz modules, the module of the de~Sitter and anti-de~Sitter algebras among
them. Our main result is a conditional uniqueness theorem. At a flat point, and at the level of symbols, if the
gauge directions of the internal space are those of the diffeomorphisms acting on a section built from the metric,
then the internal space is the space of metric variations, with \(\lambda=-1/2\) and signature \((6,4)\). The
distinguishing principle is that diffeomorphisms are the only gauge redundancy acting on the internal space. It is a
premise, and we do not derive it. The signature then has known consequences. The compact type is Pati--Salam, a
half-spinor is one generation with the observed hypercharges, reflection of the metric acts as left--right parity,
and a pure-spinor vacuum leaves the Standard Model algebra unbroken. The characterisation supplies no gauge fields,
no vacuum, no couplings and no number of families, and it does not explain why the physical fermions should be
spinors of this space. We state these gaps, and we compare the result with other frameworks.
\end{abstract}

\tableofcontents

\section{Introduction}\label{sec:intro}

\subsection{The question}

The fermions of one generation of the Standard Model, with a right-handed neutrino, form a half-spin module of a
ten-dimensional quadratic space: the \(\mathbf{16}\) of \(\Spin(10)\), or of one of its real forms, as observed in
1974--75~\cite{Georgi1975,FritzschMinkowski1975}. In grand unification that space is declared. It is the internal
space of the theory, and nothing in spacetime supplies it.

Spacetime does supply a ten-dimensional space at each point. In four dimensions a metric has ten components, and the
metrics at a point form an open subset of the space \(V=\Sym^2T_x^*X\) of symmetric bilinear forms, whose tangent
space is again \(V\). General relativity gives \(V\) a quadratic form of its own, read off its kinetic term, the
DeWitt metric~\cite{DeWitt}. On a Lorentzian base its signature is \((6,4)\)~\cite{Schmidt1990,GMN1992}, the compact
part of \(\SO(6,4)\) is, up to a finite quotient, the Pati--Salam group
\(\SU(4)\times\SU(2)\times\SU(2)\)~\cite{PatiSalam}, and a half-spinor of \(\Spin(6,4)\) is one Pati--Salam
generation. This was observed by Weinstein~\cite{WeinsteinGU} and published by Austermann~\cite{Austermann}, who
has since withdrawn several claims of the programme in a correction notice to its Zenodo version, among them that no
gauge group is assumed~\cite{AustermannNotice,AustermannNoGo}.

The correspondence is therefore not new, and by itself it is weak evidence. A four-dimensional spacetime supplies
several ten-dimensional spaces, and a counting coincidence among them is likely (Remark~\ref{why:rem:lookelsewhere}).
This paper is organised around one question:
\begin{quote}
\emph{What additional geometric principle distinguishes the space of metrics from the other ten-dimensional spaces
that could carry one Standard Model generation?}
\end{quote}
Our answer is the relation between the gauge directions of the internal space and the diffeomorphism group. We do not
claim that the space of metrics is the internal space of the Standard Model. We ask which premises make it the only
candidate, we state them, and we say which of them we cannot justify.

\subsection{The main result}

The premises are collected here, and each is recalled where it is used.
\begin{enumerate}[label=\textup{(A\arabic*)},leftmargin=3.2em]
\item \emph{Internal space.} At a point \(x\), the internal space is a real vector space \(T\) of finite dimension
with a nondegenerate symmetric bilinear form \(B\), invariant under the Lorentz isotropy group of the metric at
\(x\), which acts nontrivially on \(T\). So the space is bosonic, and spacetime acts on it; the second clause is
premise (N0) of Section~\ref{why:sub:positivity}.
\item \emph{Fermions.} The fermions of one family form a half-spin module of \((T,B)\), with the Standard Model
algebra embedded in a compact subalgebra of \(\so(T,B)\). This is premise (N2). It is assumed, not derived
(Section~\ref{scope:sub:bridge}).
\item \emph{Null gauge directions.} For every light-like covector \(k\), the form \(B\) vanishes on the gauge plane
\(P_k\subset T\), the space of pure-gauge directions of a wave with covector \(k\). On the space of metrics this is
condition (P) of Section~\ref{sec:fibre}; in general it is (N3a).
\item \emph{Positive physical modes.} \(B\) is positive definite on \(P_k^\perp/P_k\). This is (N3b\(^+\)).
\item \emph{Diffeomorphisms only.} \(x\) is a flat point, and the gauge planes are spanned by the symbols of the
diffeomorphism action on a section built from the metric. No other gauge redundancy contributes to them.
\end{enumerate}

\begin{mainthm}[Theorem~\ref{wn:thm:diffeo}]\label{intro:main}
Under \textup{(A1)--(A5)}, the internal space is the space of metric variations. The diffeomorphism action gives a
Lorentz-equivariant isomorphism from \(\Sym^2T_x^*X\) onto \(T\), under which \(B\) is a positive multiple of the DeWitt
form \(G_{-1/2}\), of signature \((6,4)\).
\end{mainthm}

The theorem is a conditional uniqueness statement, and its scope is limited. It is formulated at a flat point. It
concerns the symbols of the diffeomorphism action, not a field theory. The internal space is finite-dimensional and
bosonic. It does not show that (A5) must hold. It shows that if the gauge directions are those of the
diffeomorphisms, no other ten-dimensional space qualifies. Without (A5) five other spaces do
(Theorem~\ref{wn:thm:six}), so (A5) is the premise that carries the result.

\subsection{The supporting results}

\emph{The counting fact} (Section~\ref{sec:why}). Under (A2), a half-spin module of \(\so(p,q)\) carries one
family exactly when \(p+q=10\) and \((p,q)\) is \((6,4)\), \((4,6)\) or definite (Lemma~\ref{why:lem:net},
Proposition~\ref{why:prop:fact}). The dimension follows from the hypercharges alone, through
\(\tr Y=\tr Y^3=0\) and \(\tr Y^5=5/9\). On a Lorentzian four-manifold three ten-dimensional Lorentz modules have
distinct tensor summands. The fact holds on the space of metrics for \(\lambda<-1/4\), and on the module
\(\Lambda^1\oplus\Lambda^2\) of the de~Sitter, anti-de~Sitter and Poincar\'e algebras for every invariant form; it
fails on the Weyl tensors (Proposition~\ref{why:prop:where}).

\emph{The fibre metric} (Section~\ref{sec:fibre}). On the space of metrics, (A3) holds exactly for the multiples of
\(G_{-1/2}\), among all bilinear forms (Theorem~\ref{thm:gauge}), and (A4) then gives signature \((6,4)\): the four
negative directions are as many as the gauge directions, and they are not physical degrees of freedom
(Proposition~\ref{prop:gaugestructure}, Corollary~\ref{cor:conformalsign}). Section~\ref{fib:sub:status} says what
(A3) identifies and why it is a premise.

\emph{Parity and naturality} (Sections~\ref{why:sub:reflect}--\ref{why:sub:positivity}). Reflections act on the
space of metrics with determinant \(-1\), compatibly with one chiral family; on \(\Lambda^1\oplus\Lambda^2\) they are
not compatible (Proposition~\ref{why:prop:reflect}). Among irreducible natural vector bundles of the four-manifold,
those whose spinors carry one family's net chirality are the bundles of symmetric two-tensors, up to density and
orientation twists (Theorem~\ref{why:thm:natural}), and positivity can replace irreducibility
(Theorem~\ref{why:thm:positivity}). The Main Theorem supersedes both by dropping the natural-bundle premise.

\emph{The rivals} (Section~\ref{sec:widen}). With gauge planes of any origin, (A1)--(A4) admit exactly six
ten-dimensional modules of the Lorentz group (Theorem~\ref{wn:thm:six}). The five rivals are algebraically
admissible. We have not shown that any of them belongs to a healthy local theory.

\emph{What the signature sets} (Sections~\ref{sec:type}--\ref{sec:global}). These are consequences and
applications. They are standard representation theory, or results of companion work, and several need further
physical choices. The compact type of \(\so(6,4)\) is Pati--Salam, only a compact algebra can be gauged unitarily,
the half-spinor is one generation with the observed hypercharges, the reflection of the metric acts as left--right
parity (Theorem~\ref{mt:type}), a pure-spinor vacuum leaves exactly the Standard Model algebra
(Corollary~\ref{cor:pure-sm}), and fermion parity is a Pati--Salam gauge element (Proposition~\ref{prop:spinps}).

\subsection{Status of the results}

We distinguish six kinds of statement.
\begin{center}
\small
\begin{tabularx}{\linewidth}{lX}
\toprule
Status & Statements\\
\midrule
Proved here in full & Lemma~\ref{why:lem:net}; Propositions~\ref{prop:inertia}, \ref{prop:gaugestructure},
\ref{why:prop:where}, \ref{why:prop:reflect}; Corollary~\ref{cor:conformalsign}; Lemmas~\ref{why:lem:index},
\ref{wn:lem:weights}, \ref{wn:lem:reach}; Proposition~\ref{wn:prop:criterion}; Theorem~\ref{wn:thm:diffeo}; the
propositions of Section~\ref{sec:type} except~\ref{type:time}; Section~\ref{fg:sub:pure};
Proposition~\ref{prop:spinps}\\
Proved here in outline, with the computation in the record~\cite{Record} & Proposition~\ref{why:prop:fact};
Theorems~\ref{why:thm:natural}, \ref{why:thm:positivity} and~\ref{wn:thm:six}; Proposition~\ref{type:time}\\
Proved in companion work & Theorem~\ref{thm:gauge}, outlined here, in~\cite{GaugeMetric}; everything in
Section~\ref{fg:sub:finite}, in~\cite{Big,SFour}\\
From the literature & the signature of the DeWitt metric; \(\lambda=-1/2\) as the minimal gauge within the DeWitt
family; \((6,4)\) and Pati--Salam; the spectral Pati--Salam model and its Lorentzian datum (credits below)\\
Checked numerically & Sections~\ref{sec:why} and~\ref{sec:widen}: every statement was also checked by scripts
archived in the record~\cite{Record}\\
Premises & (A1)--(A5); for Section~\ref{sec:type}, that a compact group is gauged; for
Section~\ref{sec:finiteglobal}, that the vacuum is a pure spinor, and the premises of~\cite{Big}\\
Exploratory & Remark~\ref{why:rem:lookelsewhere}; the realisations of the rivals in Remark~\ref{wn:rem:premise}\\
\bottomrule
\end{tabularx}
\end{center}
The proof of the Main Theorem is complete in this paper, given Theorem~\ref{thm:gauge}. Three of our own references
are unpublished~\cite{Big,SFour,SFive}. No step of the Main Theorem depends on them. Where a statement does, it says
so. The research record~\cite{Record} holds the scripts, their logs, the pre-registered protocols and the referee
reports, and will be archived with a permanent identifier before publication.

\subsection{What the paper does not claim, and prior work}

The characterisation is kinematic, and two kinds of gap remain (Section~\ref{sec:scope}). The first concerns its
premises: why (A3) should be required of the field-space metric, and why (A5) should hold. The second concerns its
physical reading: why the fermions of nature should be spinors of the selected space, which is (A2). The paper also
supplies no gauge fields. Nothing in the symmetry algebra of the fibre commutes with the Lorentz group, and no
Yang--Mills connection with propagating gauge bosons is built from a Lorentzian metric by a regular or
frame-associated natural rule~\cite[Thm.~15.4]{Big},~\cite{SFive}. It supplies no vacuum, no couplings and no number
of families. These are treated, as declared inputs, in the complete account~\cite{Big}.

Much of what follows is known in parts, and we credit the parts where they occur. The signature of the DeWitt metric
is Schmidt's formula~\cite{Schmidt1990,GMN1992}. Within the DeWitt family, \(\lambda=-1/2\) as the minimal gauge is
known~\cite{GPS2020,Vilkovisky84}, and it is implicit in the de~Donder propagator and in the uniqueness of
linearised Einstein gravity among ghost-free Lagrangians for a symmetric tensor~\cite{VanNieuwenhuizen1973}. The
identification of \((6,4)\) with Pati--Salam and one generation is due to Weinstein~\cite{WeinsteinGU} and to
Austermann~\cite{Austermann}. The finite geometry is the spectral Pati--Salam model of Chamseddine, Connes and
van~Suijlekom~\cite{CCvS2013,CCvS2015}, and its Lorentzian datum is that of Bizi and of Besnard and
Brouder~\cite{Bizi2018,BesnardBrouder2021}. What is new here is the characterisation: the counting converse, the
comparison with the de~Sitter algebras by parity, the selection of the bundle of symmetric two-tensors among natural
vector bundles (whose first step, that irreducible natural vector bundles are of first order, is
in~\cite{KMS1993,Terng1978}), the positivity theorem, and the classification of Section~\ref{sec:widen}, whose
ingredients are standard. A literature search found none of these results stated as such~\cite{Record}.
Sections~\ref{sec:fibre}, \ref{sec:why}, \ref{sec:type}, \ref{sec:finiteglobal} and~\ref{sec:global} are taken
from~\cite{Big} and~\cite{GaugeMetric}. Section~\ref{sec:compare} compares the characterisation with other frameworks.

Throughout, \(X\) is a four-manifold, \(\eta=\diag(1,-1,-1,-1)\), and \(\Spin^+(1,3)\) is the connected spin group.

"""
s = between(s, r"\begin{abstract}", "%%BIG 623-800%%", INTRO)

# ------------------------------------------------------------------ status of (P); restore BIG's chain remark
STATUS_P = r"""%%BIG 623-800%%
\subsection{What (P) identifies, and what it assumes}\label{fib:sub:status}

Theorem~\ref{thm:gauge} shows that (P) selects \(G_{-1/2}\). It does not show that (P) must hold. Four objects are
involved, and they should be kept apart.
\begin{enumerate}[label=\textup{(\alph*)}]
\item \emph{The field-space metric}: a bilinear form on \(V\) at each point, such as the form that multiplies the
velocities in the kinetic term or defines the functional measure. The \(G_\lambda\) are the candidates.
\item \emph{The gauge planes} \(N_k\): the directions tangent to the gauge orbits. They are fixed by the diffeomorphism
action alone, and no bilinear form enters.
\item \emph{The indefinite inner product of covariant quantisation}: in a covariant gauge the one-graviton states of
momentum \(k\) are labelled by polarisation tensors in \(V\otimes\C\), and their inner product is a Hermitian form on
\(V\) fixed by the gauge-fixed kinetic operator. It depends on the gauge, and in general on \(k\).
\item \emph{The physical state space}: the quotient \(N_k^\perp/N_k\) with the form induced by (c), which is positive
definite and independent of the gauge~\cite{Gupta1952,NakanishiOjima1990}.
\end{enumerate}
In every covariant gauge the gauge modes have zero norm for (c), and (d) is positive. Neither fact involves (a). What
(P) adds is the requirement that one form on \(V\), independent of \(k\), serve as (c) for all light-like \(k\) at
once. It identifies (a) with (c). In the minimal, Feynman--de~Donder, gauge this holds: the gauge-fixed kinetic operator
is \(G_{-1/2}(h,\Box h)\) up to normalisation~\cite{tHooftVeltman1974,BarvinskyVilkovisky1985}, so (c) is the
\(k\)-independent form \(G_{-1/2}\). Theorem~\ref{thm:gauge} is the converse: a \(k\)-independent form with null gauge
planes is that one. So (P) is equivalent to the statement that \emph{the internal quadratic space is the polarisation
space of the graviton with its covariant inner product, in the one gauge in which that product does not depend on the
momentum}.

The reason to ask for this is that the sections below use a quadratic space at a point: its signature, its
orthogonal algebra, its Clifford algebra. An inner product that depends on the momentum does not define one. If the
polarisation space of the graviton is to serve as an internal quadratic space at all, its form must be ultralocal, and
the theorem then leaves no freedom. This motivates (P). It does not make it necessary. One may decline to identify (a)
with (c), and no gauge-independent on-shell quantity would change (Remark~\ref{rem:lambda}). We therefore treat (P)
as a premise.

Two facts limit what rests on it. First, the selection of the type in Sections~\ref{sec:why}
and~\ref{sec:type} uses only the sign \(\lambda<-1/4\), and the sign needs less than (P). By
Corollary~\ref{cor:conformalsign}(i)--(ii) it follows from a count: four null gauge directions with a positive
quotient need four negative directions, and within the DeWitt family that is \(\lambda<-1/4\). Second, other
routes reach the same form without (P): the canonical reduction of \(G_\lambda\) is the supermetric of the
ADM kinetic term exactly at \(\lambda=-1/2\), and \(G_{-1/2}\) is the Hessian of the volume density
(Remark~\ref{fib:chain}). These add support. They do not derive (P).

%%BIG 801-857%%"""
s = once(s, "%%BIG 623-800%%\n\n%%BIG 824-857%%", STATUS_P)

# ------------------------------------------------------------------ Theorem 4.5 with its assumptions together
THM = r"""\begin{theorem}[Diffeomorphisms single out the space of metrics]\label{wn:thm:diffeo}
Assume the following.
\begin{enumerate}[label=\textup{(\roman*)}]
\item \(T\) is a real vector space of finite dimension on which \(L=\Spin^+(1,3)\) acts nontrivially \textup{(N0)}, with
a nondegenerate \(L\)-invariant symmetric bilinear form \(B\).
\item A half-spin module of \((T,B)\) carries the net chiral content of one family \textup{(N2)}.
\item \(x\) is a flat point, and \(s\) is the natural section built from the metric or from its jets (the standing
hypothesis).
\item For every null \(k\), the gauge plane \(P_k\) is spanned by symbols of the diffeomorphism action at \(s\), of
any order and in any of the conventions of Section~\ref{why:sub:positivity}. No other gauge redundancy contributes.
\item \(B\) vanishes on every \(P_k\) \textup{(N3a)} and is positive definite on \(P_k^\perp/P_k\)
\textup{(N3b\(^+\))}.
\end{enumerate}
Then \(T\cong Y\oplus\mathbf1\), and \(\varphi_0\) is a Lorentz-equivariant isomorphism from \(\Sym^2V_1\), the space
of metric variations, onto \(T\), mapping \(k\odot V_1\) onto \(P_k\). Pulled back by \(\varphi_0\), \(B\) is
\(c\,G_{-1/2}\) with \(c>0\), of signature \((6,4)\). If in addition spatial reflection acts on \(T\) by a map
\(\rho(P)\) with \(\rho(P)\rho(\Lambda)\rho(P)^{-1}=\rho(P\Lambda P)\), which is an isometry of \(B\) and maps \(P_k\)
to \(P_{Pk}\), then \(\det\rho(P)=-1\).
\end{theorem}"""
s = between(s, r"\begin{theorem}[Diffeomorphisms single out the space of metrics]\label{wn:thm:diffeo}", r"\end{theorem}", THM, keep_end=False)

# ------------------------------------------------------------------ the diffeomorphism premise: content and status
PREMISE = r"""\begin{remark}[The diffeomorphism premise: its content and its status]\label{wn:rem:status}
Assumption~(iv) is what carries Theorem~\ref{wn:thm:diffeo}, so we say what it asserts and what supports it.

\emph{What it asserts.} It concerns the gauge redundancies that contribute gauge planes in \(T\): the local
symmetries that shift the value of the internal field at \(s\). It is not a statement that the complete theory has no
gauge symmetry other than diffeomorphisms. The Pati--Salam symmetry of Section~\ref{sec:type} acts on the fermions,
its connection lives on a separate bundle, and it contributes no gauge plane in \(T\)~\cite[Sec.~15]{Big}.

\emph{When it holds.} Suppose the internal field is a section built from the metric, and the metric is the only
field it depends on. Then every local redundancy of the internal field is induced by one of the metric, and for
general relativity those are the diffeomorphisms. So (iv) follows from the reading of the internal space as a space
of values of a field built from the metric alone. Each rival of Theorem~\ref{wn:thm:six} needs something more: a
vector potential, a two-form, scalars or spinors, with gauge symmetries of their own. In this sense the theorem says
that the space of metrics is the only one of the six that needs no field beyond the metric.

\emph{What is not established.} We do not show that the internal space of nature is of this kind. Three questions
are open. Is there a principle, such as a form of the equivalence principle, that forbids independent internal
gauge redundancies? Are the gauge structures of the five rivals excluded by consistency conditions, for example the
absence of ghosts in a local action? Does the theorem extend from a flat point and from symbols to curved
backgrounds and to interacting theories? We have examined none of these.
\end{remark}

\begin{remark}[Scope]\label{wn:rem:scope}"""
s = once(s, r"\begin{remark}[Scope]\label{wn:rem:scope}", PREMISE)

# ------------------------------------------------------------------ time reversal: how to read Proposition type:time
TREV = r"""So imposing the geometric time reversal is imposing left--right parity. It adds no internal symmetry. Its identities
are forced by counting the parities of gamma matrices; a pre-registered test certifies them exactly in the record's
bases~\cite{Record}.

\begin{remark}[How to read Proposition~\ref{type:time}]\label{type:rem:time}
The proposition is a statement about one construction. It is not a statement about time reversal in particle physics
in general. Its ingredients are these.
\begin{itemize}
\item \emph{The real structure.} \(J\) is an antiunitary map on \(\C^4\otimes S\) with \(J^2=1\) that commutes with
every generator of \(\Cl(7,7)\) up to one common sign and anticommutes with both chiralities. There are two classes,
one for each sign, and they give the same Majorana--Weyl fermions.
\item \emph{``Geometric''.} A reflection acts on the fermions through the lift of its action on the tangent space and
on the fibre: \(\gamma^0\) for the base and \(\Gamma_s\) for the three shifts that \(\rho(T)\) reverses. No internal
transformation is added by hand.
\item \emph{The antiunitary operation.} On one-particle states the time reflection is \(\mathcal T=T_{\rm lin}J\).
\item \emph{What it exchanges.} \(\mathcal T\) maps \((\mathbf4,\mathbf2,\mathbf1)\) to
\((\bar{\mathbf4},\mathbf1,\mathbf2)\) at fixed base chirality and reverses the charges \(q_k\). It is
charge-conjugating.
\item \emph{Why it differs from the usual time reversal.} The time reversal of the Standard Model preserves charges.
It equals the geometric one composed with a charge conjugation, an internal map of determinant \(-1\) on \(V_+\), and
no element of \(\rho(\mathrm O(1,3))\) supplies such a map (part~(iii)).
\end{itemize}
Part~(ii), that the geometric time reversal is parity times CPT, uses the CPT theorem, and so holds for local,
Lorentz-invariant, Hermitian Lagrangians on these fermions.
\end{remark}"""
s = between(s, "So imposing the geometric time reversal is imposing left--right parity.", r"bases~\cite{Record}.", TREV, keep_end=False)

# ------------------------------------------------------------------ Section 6: label the pure-spinor part; 6.2 as companion work
s = once(s, r"""spectral Pati--Salam model~\cite{CCvS2013,CCvS2015}. A polarisation is fixed throughout. We state the results and refer to~\cite{Big} for the proofs that are not short.

%%BIG 1354-1433%%""",
 r"""spectral Pati--Salam model~\cite{CCvS2013,CCvS2015}. A polarisation is fixed throughout. Section~\ref{fg:sub:pure} is
proved here. Section~\ref{fg:sub:finite} reports results of companion work, and nothing else in the paper depends on
it.

%%BIG 1354-1354%%\label{fg:sub:pure}
%%BIG 1355-1433%%

A pure vacuum is thus sufficient for the breaking to the Standard Model. Nothing here shows that the vacuum is pure.
That is a dynamical question, and in the complete account it is a declared input~\cite[Sec.~16]{Big}.""")
s = once(s, r"""\subsection{The finite algebra, the module and the Lorentzian datum}\label{fg:sub:finite}

""", r"""\subsection{The finite algebra, the module and the Lorentzian datum: results of companion work}\label{fg:sub:finite}

\emph{This subsection is a report. Its statements are proved in~\cite[Sec.~6]{Big} and~\cite{SFour}, which are
unpublished, under premises listed there (a real structure, a polarisation, a category of finite algebras and a
nondegeneracy condition). They cannot be checked from this paper alone, and no result of
Sections~\ref{sec:fibre}--\ref{sec:type} uses them.}

""")

# ------------------------------------------------------------------ scope section, rewritten
SCOPE = r"""\section{What the characterisation does not do}\label{sec:scope}

The results above select a kinematic type. This section says what is established and what is open, so that the
characterisation is not read as more than it is. Two kinds of gap should be kept apart. The first concerns the
premises of the uniqueness result: why they should hold physically. The second concerns its physical reading: why the
selected bosonic geometry should furnish the fermions of nature.

\subsection{What is established and what is open}

\begin{center}
\small
\begin{tabularx}{\linewidth}{lXX}
\toprule
Subject & Established here & Open\\
\midrule
Internal dimension & ten, under the half-spin premise (A2) & why the physical fermions have this structure\\
DeWitt parameter & \(\lambda=-1/2\), under (P) & why (P) must hold (Section~\ref{fib:sub:status})\\
Signature & \((6,4)\), under positivity and the gauge structure & why these premises hold\\
Uniqueness & the space of metric variations, under (A1)--(A5), at a flat point, at the level of symbols & why
diffeomorphisms are the only redundancy; curved backgrounds; interactions (Remark~\ref{wn:rem:status})\\
Internal algebra & Pati--Salam compact type & why this algebra is gauged\\
Fermions & a half-spinor is one Pati--Salam generation & why the physical fermions realise this Clifford module
(Section~\ref{scope:sub:bridge})\\
Parity & left--right exchange, for the reflection of the metric & the full physical reading of the geometric
reflections\\
Vacuum & a pure spinor has the Standard Model stabiliser & why the vacuum should be pure\\
Finite geometry & reported from companion work & verification from this paper alone\\
Gauge dynamics & the admissible symmetry type & gauge fields, interactions, dynamics\\
Families & a half-spinor is one generation & why there are three\\
Parameters & none & masses, couplings, mixing angles\\
\bottomrule
\end{tabularx}
\end{center}
The counting fact alone carries no weight: its probability among natural ten-dimensional objects is of order one
(Remark~\ref{why:rem:lookelsewhere}). That estimate is exploratory, and we do not use it as evidence in either
direction. The selection rests on Theorem~\ref{wn:thm:diffeo}.

\subsection{The premises}

Three premises of the Main Theorem are not derived, and each is a research question.
\begin{enumerate}
\item \emph{Why should (P) be required of the field-space metric?} Section~\ref{fib:sub:status} reduces it to the
identification of that metric with the covariant inner product of the graviton's polarisations, and gives the
reason to want an ultralocal form. The identification remains a choice. Only the sign of \(1+4\lambda\) enters the
selection of the type.
\item \emph{Why should diffeomorphisms be the only gauge redundancy acting on the internal space?}
Remark~\ref{wn:rem:status} shows that this follows if the internal space is a space of values of a field built from
the metric alone, and lists what is open.
\item \emph{Why positivity and the half-spin premise?} Positivity of the physical modes is unitarity. The half-spin
premise is the subject of Section~\ref{scope:sub:bridge}.
\end{enumerate}

\subsection{From a symmetry of the fibre to a gauge theory}

An isometry algebra of the internal quadratic space is not a Yang--Mills symmetry. Four steps separate them, and this
paper takes the first two.
\begin{itemize}
\item The fibre geometry determines a candidate symmetry type, \(\so(6,4)\) with compact part of Pati--Salam type.
\item Unitarity on the fermions, and positivity of the Yang--Mills kinetic energy, restrict a gauge algebra to the
compact part (Proposition~\ref{prop:unitary}).
\item That the compact algebra is gauged is a separate physical input.
\item The connection and its dynamics remain to be constructed. They are not part of the metric. The symmetry algebra
of the fibre has zero centraliser of the Lorentz image, and a Yang--Mills connection of compact type built locally
and equivariantly from a Lorentzian metric is flat on spacetimes locally isometric to Minkowski, de~Sitter or
anti-de~Sitter space and, for regular or frame-associated rules, has no gauge waves at linear
order~\cite[Thm.~15.4]{Big},~\cite{SFive}.
\end{itemize}
Likewise the vacuum, the couplings and the number of families are not decided by the fibre. In the complete account
the vacuum reduces to one condition, one heavy right-handed neutrino per family, which no dynamics tested selects and
which is declared, and the number of families is declared~\cite{Big}.

\subsection{From the bosonic geometry to the physical fermions}\label{scope:sub:bridge}

Three propositions should be distinguished.
\begin{itemize}
\item \emph{Geometric selection.} The space of metric variations is selected as the internal quadratic space. This
is the Main Theorem, under its premises.
\item \emph{Representation compatibility.} Its Clifford algebra has a half-spin module with the content of one
generation (Proposition~\ref{prop:sixteen}), and conversely one generation needs a ten-dimensional space
(Lemma~\ref{why:lem:net}).
\item \emph{Physical identification.} The fermion fields of nature are sections of the corresponding spinor bundle.
\end{itemize}
The paper addresses the first two. The third is assumed, as premise (A2), and nothing here derives it. A Clifford
module can be built from any quadratic space, and its existence does not explain why nature should use it. We
regard this as the main conceptual step still missing, and we record what is known along four routes.

\emph{A canonical fermion bundle.} The fermions are sections of a bundle with structure group
\(G_F\) (Proposition~\ref{prop:spinps}), built from the frame bundle and a Pati--Salam bundle. Such a structure
exists on every oriented four-manifold, given a Pati--Salam flux that cancels \(w_2\)~\cite[Prop.~7.2]{Big}. But the
Pati--Salam bundle is an input. It is not the frame bundle of the fibre with the structure the metric induces, since
no part of \(\so(6,4)\) commutes with the Lorentz image~\cite[Sec.~15]{Big}. Whether the fermion bundle can be
obtained from the selected geometry, and not only be compatible with it, is open.

\emph{The combined Clifford structure.} One family, with its spacetime spinor index, is the space of Majorana--Weyl
spinors of \(\Cl(1,3)\mathbin{\hat\otimes}\Cl(6,4)\cong\Cl(7,7)\) (Section~\ref{sec:global}). This is the Clifford
algebra of the tangent space, horizontal plus vertical, of the total space of the bundle of metrics, as in
Weinstein's proposal~\cite{WeinsteinGU}. So the fermions of one family are, pointwise, the spinors of that
fourteen-dimensional space. Promoting this from representation theory to a physical structure has not succeeded:
three ways of using the fourteen directions as a physical arena are each blocked~\cite[Sec.~9.1]{Big}.

\emph{A dynamical principle.} No operator or action is known whose solutions must transform in this module. Writing
a Dirac operator on the chosen module is possible (Section~\ref{fg:sub:finite}), but that presupposes the module. The
spectral action on the finite geometry accommodates the fermions and does not select
them~\cite[Secs.~19--20]{Big}.

\emph{Consistency conditions.} Some discrete data are fixed by consistency once (A2) is granted: the finite Krein
form by real mass shells, the real structure by the Majorana mass (Section~\ref{fg:sub:finite}), and the global form
of the gauge group by the fermions (Section~\ref{sec:global}). Lemma~\ref{why:lem:net} goes one way: given (A2), the
observed hypercharges force dimension ten. None of these gives (A2) itself. Whether locality, covariance, unitarity
and anomaly cancellation together force the fermions into this module is open.

"""
s = between(s, r"\section{What the characterisation does not do}\label{sec:scope}", r"\section{Comparison with other frameworks}\label{sec:compare}", SCOPE)

# ------------------------------------------------------------------ conclusion
s = once(s, r"""What singles out the space of metrics is that its
gauge directions are those of the diffeomorphisms: then""",
 r"""Under the premises of the Main Theorem, what singles out the space of metrics
is that its gauge directions are those of the diffeomorphisms: then""")
s = once(s, r"""The characterisation concerns the kinematic type of a generation.
It does not fix the gauge fields, the vacuum, the couplings or the number of families.""",
 r"""The characterisation concerns the kinematic type of a generation.
It does not fix the gauge fields, the vacuum, the couplings or the number of families. Three questions remain, and we
regard them as the agenda that the result sets. Why should the gauge modes of the field-space metric be null? Why
should diffeomorphisms be the only gauge redundancy acting on the internal space? Why should the fermions of nature
be the spinors of the space so selected? The paper does not show that the Standard Model is forced by the geometry
of spacetime. It shows that, among the ten-dimensional spaces that could carry one generation, the space of metric
variations is distinguished by one stated principle.""")

P.write_text(s, encoding='utf-8', newline='\n')
print('revision applied')
