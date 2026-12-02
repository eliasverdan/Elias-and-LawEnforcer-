"""Fold Test RV (as corrected by its referee; DISPOSITIONS_RV.txt) into tools/S8_src.tex. Anchors must match once."""
import pathlib, sys
P = pathlib.Path(__file__).resolve().parent / 'S8_src.tex'
s = P.read_text(encoding='utf-8')

def once(old, new):
    global s
    assert s.count(old) == 1, (s.count(old), old[:80])
    s = s.replace(old, new)

# ------------------------------------------------------------------ new subsection in sec:widen
SUB = r"""\subsection{A second form: gauge planes of a free gauge theory}\label{wn:sub:feynman}

Theorem~\ref{wn:thm:diffeo} assumes that the gauge planes are those of the diffeomorphisms. This subsection replaces
that assumption by one that does not mention the metric: the gauge planes are those of some free gauge theory on
\(T\), in a Feynman gauge whose kinetic form is \(B\). The diffeomorphisms then come out as a conclusion. The
nullness premise is not removed by this. It becomes the irreducibility of the gauge symmetry
(Lemma~\ref{wn:lem:L}).

Let \(K(k)\) be the symbol of a free local action on \(T\): a symmetric matrix, Lorentz covariant and homogeneous of
degree two in \(k\). The theory is second order and massless, with no dimensionful mixing. For generic \(k\) its
kernel \(G_k=\ker K(k)\) is the space of gauge directions. A Lorentz-covariant gauge-fixing term with symbol \(N(k)\)
is a \emph{Feynman gauge with kinetic form \(B\)} if \(K+N=\langle k,k\rangle B\), and it \emph{fixes only the gauge}
if \(\rank N(k)=\dim G_k\), as for a Faddeev--Popov term with as many conditions as gauge parameters. On \(G_k\) one
has \(N=\langle k,k\rangle B\), so \(G_k\) is \(B\)-nondegenerate (a \(g\) in \(G_k\cap G_k^\perp\) has
\(Ng=0=\langle k,k\rangle Bg\)) and \(N=\langle k,k\rangle B\,\mathrm{Pr}_k\), with \(\mathrm{Pr}_k\) the
\(B\)-orthogonal projector onto \(G_k\).

\begin{definition}[Feynman structure]\label{wn:def:feynman}
A \emph{Feynman structure} on \((T,B)\) is a polynomial \(\Pi(k)\) with values in \(\End T\), homogeneous of degree
two, such that \(\Pi(\Lambda k)=\Lambda\,\Pi(k)\,\Lambda^{-1}\) for \(\Lambda\in L\),
\(\Pi(k)^2=\langle k,k\rangle\,\Pi(k)\), and \(B\,\Pi(k)\) is symmetric. Its gauge-invariant operator is
\(K=\langle k,k\rangle B-B\,\Pi\). For generic \(k\) the gauge directions are \(\operatorname{im}\Pi(k)\), and the
\emph{on-shell gauge plane} at a null \(k\) is \(\lim_{k'\to k}\operatorname{im}\Pi(k')\). The structure is
\emph{irreducible} if the rank of \(\Pi(k)\) at null \(k\) equals its generic rank.
\end{definition}

So \(\Pi=B^{-1}N\) is a Feynman structure, and conversely a Feynman structure gives a local gauge-invariant operator.
For the Maxwell field, \(\Pi(k)A=\langle k,A\rangle k\). For linearised gravity in the de~Donder gauge,
\(\Pi_{\rm dD}(k)h=k\odot\bigl(i_kh-\tfrac12\tr(g^{-1}h)\,k\bigr)\) with \(B=G_{-1/2}\), and \(K\) is the Fierz--Pauli
operator~\cite{FierzPauli1939}. For a two-form field~\cite{KalbRamond1974}, \(\Pi(k)b=k\wedge i_kb\) with the metric
form, of generic rank three and rank two at null \(k\): the symmetry is reducible, and the structure is not
irreducible.

\begin{lemma}[Null image]\label{wn:lem:R1}
At a null \(k\), the image of a Feynman structure is totally \(B\)-null.
\end{lemma}

\begin{proof}
\(B(\Pi x,\Pi y)=x^{\mathsf T}\Pi^{\mathsf T}B\,\Pi y=x^{\mathsf T}B\,\Pi^2y=\langle k,k\rangle\,x^{\mathsf T}B\,\Pi y=0\).
\end{proof}

\begin{lemma}[Weight two]\label{wn:lem:R2}
Let \(k\) be null, with \(H\), \(J\) and \(\mathfrak p\) as in Section~\ref{sec:widen}. Then \([H,\Pi(k)]=2\,\Pi(k)\),
and \(\Pi(k)\) commutes with \(J\) and with the null rotations. So \(\Pi(k)\) maps \(T_a\) into \(T_{a+2}\) and
preserves the helicity, its image is \(\mathfrak p\)-invariant, and
\[
\rank\Pi(k)\;\le\;\sum_a\min\bigl(\dim T_a,\dim T_{a+2}\bigr).
\]
\end{lemma}

\begin{proof}
By covariance \(\Pi(e^tk)=e^{tH}\Pi(k)e^{-tH}\), and by homogeneity \(\Pi(e^tk)=e^{2t}\Pi(k)\). Differentiate at
\(t=0\). \(J\) and the null rotations fix \(k\).
\end{proof}

\begin{lemma}[Nullness is irreducibility]\label{wn:lem:L}
Let \(\Pi\) be a Feynman structure and \(k\) null. If the on-shell gauge plane at \(k\) is totally \(B\)-null, then
\(\Pi\) is irreducible at \(k\), and that plane is \(\operatorname{im}\Pi(k)\). With Lemma~\ref{wn:lem:R1}, the
on-shell gauge plane is null if and only if the rank of \(\Pi\) does not drop on shell.
\end{lemma}

\begin{proof}
Let \(t\) be a covector with \(\langle k,t\rangle\ne0\), put \(k'=k+\epsilon t\), and let \(r\) be the rank of
\(\Pi(k')\) for small \(\epsilon\ne0\). Choose \(g(\epsilon)\), a matrix with \(r\) columns, analytic and of rank \(r\)
at \(\epsilon=0\), whose columns span \(\operatorname{im}\Pi(k')\); its limit spans the on-shell gauge plane. For
\(\epsilon\ne0\) the matrix \(M=g^{\mathsf T}Bg\) is invertible, since \(\Pi/\langle k',k'\rangle\) is a
\(B\)-orthogonal projector, and \(\Pi(k')=\langle k',k'\rangle\,gM^{-1}g^{\mathsf T}B\). So
\(S=\langle k',k'\rangle M^{-1}\) is analytic at \(0\), and \(MS=\langle k',k'\rangle
=\epsilon\,(2\langle k,t\rangle+\epsilon\langle t,t\rangle)\). If the plane is null, \(M=\epsilon M_1+O(\epsilon^2)\),
so \(M_1S(0)=2\langle k,t\rangle\ne0\) and \(S(0)\) is invertible. Then \(\Pi(k)=g(0)S(0)g(0)^{\mathsf T}B\) has rank
\(r\) and image the span of \(g(0)\).
\end{proof}

\begin{proposition}[Feynman structures on the space of metrics]\label{wn:prop:U}
On \(\Sym^2V_1\), with any invariant form, every Feynman structure of generic rank four is
\(E_\beta\,\Pi_{\rm dD}\,E_\beta^{-1}\), where \(E_\beta\) is the automorphism that multiplies the trace part by
\(\beta\ne0\). All of them are irreducible, and the forms \(B\) for which \(B\,\Pi\) is symmetric are the multiples of
\(G_{-1/2}\) transported by \(E_\beta\).
\end{proposition}

\begin{proof}[Idea of the proof]
For \(\langle k,k\rangle\ne0\), \(\Pi/\langle k,k\rangle\) commutes with the stabiliser of \(k\), under which
\(\Sym^2V_1\) is one module of spin two, one of spin one and two of spin zero. So it is a scalar \(a\) on spin two, a
scalar \(b\) on spin one and a \(2\times2\) matrix \(C\) on the spin-zero plane, and \(\Pi^2=\langle k,k\rangle\Pi\)
holds exactly when \(a,b\in\{0,1\}\) and \(C^2=C\). The generic rank is \(5a+3b+\rank C\), so rank four means \(a=0\),
\(b=1\) and \(\rank C=1\). Among the five covariant polynomials of degree two this leaves a one-parameter family, which
is the orbit of \(\Pi_{\rm dD}\) under the \(E_\beta\), and \(G_\lambda\,\Pi_{\rm dD}\) is symmetric only for
\(\lambda=-1/2\). The computation is exact and is in the record~\cite{Record}. On \(\Sym^2V_1\) this is the uniqueness
of the ghost-free Lagrangian of a massless symmetric tensor~\cite{VanNieuwenhuizen1973}, restricted to polynomial
projectors.
\end{proof}

\begin{theorem}[Free gauge theories single out the space of metrics]\label{wn:thm:feynman}
Assume \textup{(i)} and \textup{(ii)} of Theorem~\ref{wn:thm:diffeo}. Let \(\Pi\) be an irreducible Feynman
structure on \((T,B)\), let \(P_k=\operatorname{im}\Pi(k)\) be its gauge plane at null \(k\), and let \(B\) be positive
definite on \(P_k^\perp/P_k\) \textup{(N3b\(^+\))}. Then \textup{(N3a)} holds, the rank of \(\Pi\) is four, and there
is a Lorentz-equivariant isomorphism \(E\) from \(\Sym^2V_1\) onto \(T\) such that
\[
\Pi=E\,\Pi_{\rm dD}\,E^{-1},\qquad P_k=E(k\odot V_1),\qquad B\circ E=c\,G_{-1/2},\quad c>0 .
\]
So \(B\) has signature \((6,4)\), the operator \(K=\langle k,k\rangle B-B\,\Pi\) is the Fierz--Pauli operator, and the
gauge symmetry is that of the linearised diffeomorphisms.
\end{theorem}

\begin{proof}
By Lemma~\ref{wn:lem:R1}, \(P_k\) is null, and by the count before Proposition~\ref{wn:prop:criterion} its dimension
is four. So the bound of Lemma~\ref{wn:lem:R2} must be at least four. On the eleven modules of dimension ten it is
\begin{center}
\small
\begin{tabular}{lcccccc}
\toprule
module & \(Y\oplus\mathbf1\) & \(\Lambda^2\oplus V_1\) & \(\Lambda^2\oplus4\cdot\mathbf1\) &
\(V_1\oplus V_1\oplus2\cdot\mathbf1\) & \(V_1\oplus6\cdot\mathbf1\) & \(M\oplus M\oplus2\cdot\mathbf1\)\\
\midrule
bound & 4 & 3 & 2 & 2 & 1 & 0\\
\bottomrule
\end{tabular}
\end{center}
for the six modules of Theorem~\ref{wn:thm:six}, at most two on the modules with an odd number of \(M\) summands, and
\(6\) and \(4\) on \(W\) and on \(S_3\oplus2\cdot\mathbf1\). On the last two every covariant polynomial of degree two
vanishes at null \(k\), because \((1,1)\otimes(2,0)\) contains neither \((2,0)\) nor \((0,2)\), and likewise for
\((\tfrac32,0)\). So \(T\cong Y\oplus\mathbf1\cong\Sym^2V_1\). By Proposition~\ref{wn:prop:U}, transported to \(T\),
\(\Pi=E\,\Pi_{\rm dD}\,E^{-1}\) for an equivariant isomorphism \(E\), and \(B\circ E=c\,G_{-1/2}\). The image of
\(\Pi_{\rm dD}(k)\) at null \(k\) is \(k\odot V_1\). Positivity gives \(c>0\) and, with
Proposition~\ref{prop:gaugestructure}, the signature. The bounds were also checked over the whole space of
covariant polynomials on each module~\cite{Record}.
\end{proof}

The rivals of Theorem~\ref{wn:thm:six} fail for one reason. At null \(k\), a symbol of degree two raises the boost
weight by two. Each rival needs a null gauge direction of weight zero (Proposition~\ref{wn:prop:criterion}), and
such a direction needs a vector of weight \(-2\) and helicity zero to come from. Among these modules only \(Y\) has
one. The first-order symbols of Remark~\ref{wn:rem:premise} have no such constraint, which is why they could realise
the rivals; they are not the gauge symmetries of a theory of this kind.

\begin{remark}[What the second form does and does not do]\label{wn:rem:feynman}
Theorem~\ref{wn:thm:feynman} replaces assumption~(iv) of Theorem~\ref{wn:thm:diffeo}. The gauge planes need not be
assumed to come from the diffeomorphisms, or from the metric at all. It is enough that they come from a free,
massless, second-order gauge theory with an irreducible symmetry, in a Feynman gauge with kinetic form \(B\). That
the theory is linearised gravity is then a conclusion. Three limits should be stated.

\emph{Nullness is relocated.} By Lemma~\ref{wn:lem:L}, given a Feynman structure, the on-shell gauge plane is null
exactly when the structure is irreducible. So \textup{(N3a)} has not been derived from nothing. It is equivalent to
irreducibility, and the symmetry of \(B\,\Pi\) is the identification of \(B\) with the covariant inner product of
Section~\ref{fib:sub:status}.

\emph{The premise is not a consistency condition.} Healthy free theories lie outside it. A Maxwell field with a
two-form field lives on \(\Lambda^2\oplus V_1\). It has a Feynman structure, and with the signs that make its
physical modes positive its form has signature \((6,4)\). It has three physical modes. Its symmetry is reducible,
and its on-shell gauge plane is four-dimensional but not null: \(k\wedge l\), with \(l\) the conjugate null covector,
has norm \(-\langle k,l\rangle^2\). The theorem excludes it by irreducibility, not by unitarity; its covariant
quantisation needs ghosts for ghosts, so \(B\) on \(T\) is not the whole inner product of its unphysical sector.
Linearised gravity invariant under transverse diffeomorphisms and Weyl rescalings~\cite{ABGV2006} has no Feynman
structure. First-order Maxwell theory, with fields \((A,F)\), also lives on \(\Lambda^2\oplus V_1\) and is not second
order. And \textup{(N2)} is needed: a Maxwell field with six scalars satisfies every other premise, with signature
\((9,1)\).

\emph{What is classical.} On \(\Sym^2V_1\) the statement is the uniqueness of the Fierz--Pauli
Lagrangian~\cite{VanNieuwenhuizen1973}, and Lemma~\ref{wn:lem:R2} is a little-group argument of the kind that relates
helicity to the type of a field~\cite{Weinberg1964}. What is added is the classification over modules: the internal
space is the unknown, and the field is not given in advance. We have not searched the literature for
Lemmas~\ref{wn:lem:R2} and~\ref{wn:lem:L}.
\end{remark}

"""
once("%%BIG 1102-1174%%", SUB + "%%BIG 1102-1174%%")

# ------------------------------------------------------------------ abstract
once(r"""It is a premise, and we do not derive it. The signature then has known consequences.""",
     r"""It is a premise, and we do not derive it. A second form of the theorem replaces it: if the gauge directions are
those of any free, second-order gauge theory with an irreducible gauge symmetry, in a Feynman gauge whose kinetic
form is the internal form, then that theory is linearised gravity. The signature then has known consequences.""")

# ------------------------------------------------------------------ introduction: Main Theorem B
once(r"""Without (A5) five other spaces do
(Theorem~\ref{wn:thm:six}), so (A5) is the premise that carries the result.""",
     r"""Without (A5) five other spaces do
(Theorem~\ref{wn:thm:six}), so (A5) is the premise that carries the result.

A second form replaces (A5) by a premise that does not mention the metric.
\begin{enumerate}[label=\textup{(A\arabic*\('\))},leftmargin=3.2em,start=5]
\item \emph{A free gauge theory.} The gauge planes are those of a free, massless, second-order local gauge theory on
\(T\) with an irreducible gauge symmetry, in a Lorentz-covariant Feynman gauge whose kinetic form is \(B\)
(Definition~\ref{wn:def:feynman}).
\end{enumerate}

\begin{mainthm}[Theorem~\ref{wn:thm:feynman}]\label{intro:mainB}
Under \textup{(A1)}, \textup{(A2)}, \textup{(A4)} and \textup{(A5\('\))}, premise \textup{(A3)} holds, the internal
space is the space of metric variations with \(B\) a positive multiple of \(G_{-1/2}\), of signature \((6,4)\), and
the theory is linearised gravity: its operator is the Fierz--Pauli operator and its gauge symmetry is that of the
linearised diffeomorphisms.
\end{mainthm}

Here the diffeomorphisms are a conclusion. The five rivals fail for one reason: at a light-like \(k\) a gauge-fixing
symbol of second order raises the boost weight by two, and only a spin-two field has room for four null gauge
directions (Lemma~\ref{wn:lem:R2}). Two cautions apply. First, (A3) is not derived from nothing: for such a theory
nullness of the gauge planes is equivalent to irreducibility of the symmetry (Lemma~\ref{wn:lem:L}). Second, (A5\('\))
is not a consistency condition. A Maxwell field with a two-form field is a healthy theory on one of the five rival
spaces, and it is excluded only because its gauge symmetry is reducible (Remark~\ref{wn:rem:feynman}).""")

# ------------------------------------------------------------------ status table
once(r"""Proposition~\ref{wn:prop:criterion}; Theorem~\ref{wn:thm:diffeo}; Theorem~\ref{mt:type} and the propositions of""",
     r"""Proposition~\ref{wn:prop:criterion}; Theorem~\ref{wn:thm:diffeo}; Lemmas~\ref{wn:lem:R1}, \ref{wn:lem:R2},
\ref{wn:lem:L}; Theorem~\ref{wn:thm:feynman}, given Proposition~\ref{wn:prop:U}; Theorem~\ref{mt:type} and the
propositions of""")
once(r"""Theorems~\ref{why:thm:natural}, \ref{why:thm:positivity} and~\ref{wn:thm:six}; Proposition~\ref{type:time}\\""",
     r"""Theorems~\ref{why:thm:natural}, \ref{why:thm:positivity} and~\ref{wn:thm:six}; Propositions~\ref{wn:prop:U}
and~\ref{type:time}\\""")
once(r"""Premises & (A1)--(A5); for Section~\ref{sec:type}""", r"""Premises & (A1)--(A5) and (A5\('\)); for Section~\ref{sec:type}""")

# ------------------------------------------------------------------ remark on the diffeomorphism premise
once(r"""Are the gauge structures of the five rivals excluded by consistency conditions, for example the
absence of ghosts in a local action?""",
     r"""Are the gauge structures of the five rivals excluded by consistency conditions? Section~\ref{wn:sub:feynman}
answers in part: no rival is the polarisation space of an irreducible second-order gauge theory in a Feynman gauge,
but one of them carries a healthy reducible theory.""")

# ------------------------------------------------------------------ scope section
once(r"""Uniqueness & the space of metric variations, under (A1)--(A5), at a flat point, at the level of symbols & why
diffeomorphisms are the only redundancy; curved backgrounds; interactions (Remark~\ref{wn:rem:status})\\""",
     r"""Uniqueness & the space of metric variations, under (A1)--(A5), at a flat point, at the level of symbols; or under
(A5\('\)), for free theories & why the gauge directions are those of the diffeomorphisms, or of an irreducible
second-order theory; curved backgrounds; interactions (Remarks~\ref{wn:rem:status}, \ref{wn:rem:feynman})\\""")
once(r"""Remark~\ref{wn:rem:status} shows that this follows if the internal space is a space of values of a field built from
the metric alone, and lists what is open.""",
     r"""Remark~\ref{wn:rem:status} shows that this follows if the internal space is a space of values of a field built from
the metric alone, and lists what is open. Theorem~\ref{wn:thm:feynman} shows that it also follows if the gauge
directions are those of any irreducible second-order free gauge theory in a Feynman gauge. That premise is weaker in
that it does not mention the metric, but it is still a premise, and a reducible theory on a rival space is healthy
(Remark~\ref{wn:rem:feynman}).""")

# ------------------------------------------------------------------ conclusion
once(r"""It shows that, among the six internal spaces that pass (A1)--(A4), the space of metric variations is the
one whose gauge directions are those of the diffeomorphisms.""",
     r"""It shows that, among the six internal spaces that pass (A1)--(A4), the space of metric variations is the
one whose gauge directions are those of the diffeomorphisms, and the only one that is the polarisation space of an
irreducible second-order free gauge theory in a Feynman gauge.""")

# ------------------------------------------------------------------ appendix
once(r"""Section~\ref{sec:widen} & \file{widened_naturality_2026-11-17/} (protocol, script, referee report, dispositions,
literature search)\\""",
     r"""Section~\ref{sec:widen} & \file{widened_naturality_2026-11-17/} (protocol, script, referee report, dispositions,
literature search)\\
Section~\ref{wn:sub:feynman} & \file{rival_viability_2026-11-17/} (protocol, scripts, referee report with exact
checks, dispositions)\\""")

P.write_text(s, encoding='utf-8', newline='\n')
print('RV folded in')
