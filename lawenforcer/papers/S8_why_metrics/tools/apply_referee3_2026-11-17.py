"""Apply REFEREE3_S8_2026-11-17.txt (read of the Test RV addition) to tools/S8_src.tex. Anchors must match once."""
import pathlib, sys
P = pathlib.Path(__file__).resolve().parent / 'S8_src.tex'
s = P.read_text(encoding='utf-8')
R = [
# ---- M1: paragraph after the proof
(r"""The rivals of Theorem~\ref{wn:thm:six} fail for one reason. At null \(k\), a symbol of degree two raises the boost
weight by two. Each rival needs a null gauge direction of weight zero (Proposition~\ref{wn:prop:criterion}), and
such a direction needs a vector of weight \(-2\) and helicity zero to come from. Among these modules only \(Y\) has
one. The first-order symbols of Remark~\ref{wn:rem:premise} have no such constraint, which is why they could realise
the rivals; they are not the gauge symmetries of a theory of this kind.""",
 r"""The rivals of Theorem~\ref{wn:thm:six} fail for one reason. At null \(k\), a symbol of degree two raises the
boost weight by two, so the part of \(\operatorname{im}\Pi(k)\) in weight zero is \(\Pi(k)T_{-2}\). Among the six
modules only \(Y\oplus\mathbf1\) has a vector of weight \(-2\). Four of the rivals need a null gauge direction of
weight zero (Lemma~\ref{wn:lem:weights}(ii)) and have no vector of weight \(-2\) for it to come from. The fifth,
\(M\oplus M\oplus2\cdot\mathbf1\), has weights \(\pm\tfrac12\) and \(0\) only, and every \(\Pi(k)\) vanishes on it at
null \(k\). The symbols of Remark~\ref{wn:rem:premise} are of order zero or one and have no such constraint, which is
why they could realise the rivals; by the theorem they are not the gauge planes of an irreducible Feynman structure."""),
# ---- M2: conclusion and Remark status
(r"""It shows that, among the six internal spaces that pass (A1)--(A4), the space of metric variations is the
one whose gauge directions are those of the diffeomorphisms, and the only one that is the polarisation space of an
irreducible second-order free gauge theory in a Feynman gauge.""",
 r"""It shows that, among the six internal spaces that pass (A1)--(A4), the space of metric variations is the
one whose gauge directions are those of the diffeomorphisms. It is also the only one whose form \(B\) is the kinetic
form, in a Feynman gauge, of an irreducible second-order free gauge theory with positive physical modes."""),
(r"""answers in part: no rival is the polarisation space of an irreducible second-order gauge theory in a Feynman gauge,
but one of them carries a healthy reducible theory.""",
 r"""answers in part: on no rival is \(B\) the kinetic form, in a Feynman gauge, of an irreducible second-order free
gauge theory with positive physical modes; but one of them carries a healthy reducible theory, whose gauge planes
are not null (Remark~\ref{wn:rem:feynman})."""),
# ---- M3 (a): definition
(r"""The structure is
\emph{irreducible} if the rank of \(\Pi(k)\) at null \(k\) equals its generic rank.""",
 r"""The limit exists and does not depend on the direction of approach. The structure is
\emph{irreducible} if the rank of \(\Pi(k)\) at null \(k\) equals its generic rank; the on-shell gauge plane is then
\(\operatorname{im}\Pi(k)\). This asks more than the absence of gauge symmetries of gauge symmetries. The rank also
drops when a field is absent from the action, as for a shift or Weyl symmetry, since \(\Pi\) then contains
\(\langle k,k\rangle\) times a constant projector. We use ``irreducible'' for both conditions together."""),
# ---- M3 (b) + S1: (A5')
(r"""\item \emph{A free gauge theory.} The gauge planes are those of a free, massless, second-order local gauge theory on
\(T\) with an irreducible gauge symmetry, in a Lorentz-covariant Feynman gauge whose kinetic form is \(B\)
(Definition~\ref{wn:def:feynman}).""",
 r"""\item \emph{A free gauge theory.} The gauge planes are those of a free, massless, second-order local gauge theory on
\(T\) with an irreducible gauge symmetry and no field absent from its action, in a Lorentz-covariant Feynman gauge
that fixes only the gauge and whose kinetic form is \(B\). Precisely: \(P_k\) is the image at \(k\) of an irreducible
Feynman structure on \((T,B)\) (Definition~\ref{wn:def:feynman})."""),
# ---- M3 (c): abstract
(r"""if the gauge directions are
those of any free, second-order gauge theory with an irreducible gauge symmetry, in a Feynman gauge whose kinetic
form is the internal form, then that theory is linearised gravity.""",
 r"""if the gauge directions are
those of any free, massless, second-order gauge theory whose gauge symmetry is irreducible, with no field absent
from the action, in a Feynman gauge whose kinetic form is the internal form, then that theory is linearised
gravity."""),
# ---- M3 (d) + m3 + m4
(r"""The theorem excludes it by irreducibility, not by unitarity; its covariant
quantisation needs ghosts for ghosts, so \(B\) on \(T\) is not the whole inner product of its unphysical sector.
Linearised gravity invariant under transverse diffeomorphisms and Weyl rescalings~\cite{ABGV2006} has no Feynman
structure.""",
 r"""The theorem excludes it by irreducibility, not by unitarity; its covariant
quantisation needs ghosts for ghosts, so \(B\) on \(T\) is not the whole inner product of its unphysical sector. A
theory with a field absent from its action, such as the scalar shifts of Remark~\ref{wn:rem:premise}, is excluded in
the same way. Linearised gravity invariant under transverse diffeomorphisms and Weyl rescalings~\cite{ABGV2006} has
no Feynman gauge of this kind: no Feynman structure has its gauge directions."""),
(r"""\(k\wedge l\), with \(l\) the conjugate null covector,
has norm \(-\langle k,l\rangle^2\).""",
 r"""\(k\wedge l\), with \(l\) a null covector such that \(\langle k,l\rangle\ne0\),
has norm \(-\langle k,l\rangle^2\)."""),
# ---- S9
(r"""Theorem~\ref{wn:thm:feynman} replaces assumption~(iv) of Theorem~\ref{wn:thm:diffeo}. The gauge planes need not be""",
 r"""Theorem~\ref{wn:thm:feynman} keeps (i), (ii) and \textup{(N3b\(^+\))} of Theorem~\ref{wn:thm:diffeo} and replaces
(iii), (iv) and \textup{(N3a)} by one premise. The gauge planes need not be"""),
# ---- S4 + m1: setting paragraph
(r"""A Lorentz-covariant gauge-fixing term with symbol \(N(k)\)
is a \emph{Feynman gauge with kinetic form \(B\)} if \(K+N=\langle k,k\rangle B\), and it \emph{fixes only the gauge}
if \(\rank N(k)=\dim G_k\), as for a Faddeev--Popov term with as many conditions as gauge parameters. On \(G_k\) one
has \(N=\langle k,k\rangle B\), so \(G_k\) is \(B\)-nondegenerate (a \(g\) in \(G_k\cap G_k^\perp\) has
\(Ng=0=\langle k,k\rangle Bg\)) and \(N=\langle k,k\rangle B\,\mathrm{Pr}_k\), with \(\mathrm{Pr}_k\) the
\(B\)-orthogonal projector onto \(G_k\).""",
 r"""A Lorentz-covariant gauge-fixing term with symbol
\(F(k)\) is a \emph{Feynman gauge with kinetic form \(B\)} if \(K+F=\langle k,k\rangle B\), and it \emph{fixes only the
gauge} if \(\rank F(k)=\dim G_k\), as for a Faddeev--Popov term with as many conditions as gauge parameters. \(F\) is
symmetric, and on \(G_k\) one has \(F=\langle k,k\rangle B\). So \(\operatorname{im}F\supset BG_k\), with equality by
the rank condition, and \(\ker F\) is the \(B\)-orthogonal complement \(G_k^\perp\). A vector \(v\) in
\(G_k\cap G_k^\perp\) then has \(Fv=0=\langle k,k\rangle Bv\), so \(G_k\) is \(B\)-nondegenerate for
\(\langle k,k\rangle\ne0\), and \(F=\langle k,k\rangle B\,\mathrm{Pr}_k\), with \(\mathrm{Pr}_k\) the \(B\)-orthogonal
projector onto \(G_k\)."""),
(r"""So \(\Pi=B^{-1}N\) is a Feynman structure, and conversely a Feynman structure gives a local gauge-invariant operator.""",
 r"""So \(\Pi=B^{-1}F\) is a Feynman structure, and conversely a Feynman structure gives a local gauge-invariant operator."""),
# ---- S8: conventions
(r"""of generic rank three and rank two at null \(k\): the symmetry is reducible, and the structure is not
irreducible.""",
 r"""of generic rank three and rank two at null \(k\): the symmetry is reducible, and the structure is not
irreducible. Here \((i_kh)_\nu=g^{\mu\rho}k_\rho h_{\mu\nu}\), \(k\wedge a=k\otimes a-a\otimes k\), and the metric form
on two-forms is \(\langle a\wedge b,a\wedge b\rangle=\langle a,a\rangle\langle b,b\rangle-\langle a,b\rangle^2\). For
the Maxwell field \(B\) is \(-g^{-1}\), which is positive on transverse polarisations. The operator \(K\) of the
de~Donder structure is the Fierz--Pauli symbol up to the normalisation of \(G_\lambda\)."""),
# ---- m2
(r"""Let \(k\) be null, with \(H\), \(J\) and \(\mathfrak p\) as in Section~\ref{sec:widen}.""",
 r"""Let \(k\) be null, with \(H\), \(J\) and \(\mathfrak p\) as in the setting of this section."""),
# ---- S2: Lemma L
(r"""If the on-shell gauge plane at \(k\) is totally \(B\)-null, then
\(\Pi\) is irreducible at \(k\), and that plane is \(\operatorname{im}\Pi(k)\).""",
 r"""If the on-shell gauge plane at \(k\) is totally \(B\)-null, then
the rank of \(\Pi\) does not drop at \(k\), and that plane is \(\operatorname{im}\Pi(k)\)."""),
(r"""Choose \(g(\epsilon)\), a matrix with \(r\) columns, analytic and of rank \(r\)
at \(\epsilon=0\), whose columns span \(\operatorname{im}\Pi(k')\); its limit spans the on-shell gauge plane. For
\(\epsilon\ne0\) the matrix \(M=g^{\mathsf T}Bg\) is invertible, since \(\Pi/\langle k',k'\rangle\) is a
\(B\)-orthogonal projector, and \(\Pi(k')=\langle k',k'\rangle\,gM^{-1}g^{\mathsf T}B\). So
\(S=\langle k',k'\rangle M^{-1}\) is analytic at \(0\), and \(MS=\langle k',k'\rangle
=\epsilon\,(2\langle k,t\rangle+\epsilon\langle t,t\rangle)\). If the plane is null, \(M=\epsilon M_1+O(\epsilon^2)\),
so \(M_1S(0)=2\langle k,t\rangle\ne0\) and \(S(0)\) is invertible. Then \(\Pi(k)=g(0)S(0)g(0)^{\mathsf T}B\) has rank
\(r\) and image the span of \(g(0)\).""",
 r"""Choose \(\gamma(\epsilon)\), a matrix with \(r\) columns, analytic and of rank
\(r\) at \(\epsilon=0\), whose columns span \(\operatorname{im}\Pi(k')\) (a rational one-parameter family of subspaces
extends analytically across \(\epsilon=0\)); its limit spans the on-shell gauge plane. For \(\epsilon\ne0\) the Gram
matrix \(\Gamma=\gamma^{\mathsf T}B\gamma\) is invertible, since \(\Pi/\langle k',k'\rangle\) is a \(B\)-orthogonal
projector, and \(\Pi(k')=\langle k',k'\rangle\,\gamma\Gamma^{-1}\gamma^{\mathsf T}B\). So
\(\Sigma=\langle k',k'\rangle\Gamma^{-1}=\gamma^+\Pi(k')B^{-1}(\gamma^+)^{\mathsf T}\), with \(\gamma^+\) an analytic
left inverse of \(\gamma\), is analytic at \(0\), and \(\Gamma\Sigma=\langle k',k'\rangle
=\epsilon\,(2\langle k,t\rangle+\epsilon\langle t,t\rangle)\). If the plane is null,
\(\Gamma=\epsilon\Gamma_1+O(\epsilon^2)\), so \(\Gamma_1\Sigma(0)=2\langle k,t\rangle\ne0\) and \(\Sigma(0)\) is
invertible. Then \(\Pi(k)=\gamma(0)\Sigma(0)\gamma(0)^{\mathsf T}B\) has rank \(r\) and image the span of
\(\gamma(0)\). Conversely, if the rank does not drop, \(\operatorname{im}\Pi(k')\to\operatorname{im}\Pi(k)\), which is
null by Lemma~\ref{wn:lem:R1}."""),
# ---- m5, m11: Proposition U
(r"""On \(\Sym^2V_1\), with any invariant form, every Feynman structure of generic rank four is
\(E_\beta\,\Pi_{\rm dD}\,E_\beta^{-1}\), where \(E_\beta\) is the automorphism that multiplies the trace part by
\(\beta\ne0\). All of them are irreducible, and the forms \(B\) for which \(B\,\Pi\) is symmetric are the multiples of
\(G_{-1/2}\) transported by \(E_\beta\).""",
 r"""On \((\Sym^2V_1,B)\), for any nondegenerate invariant form \(B\), every Feynman structure of generic rank four is
\(E_\beta\,\Pi_{\rm dD}\,E_\beta^{-1}\), where \(E_\beta\) is the automorphism that multiplies the trace part by
\(\beta\ne0\). All of them are irreducible, and \(B\,\Pi\) is symmetric exactly when
\(B(E_\beta\,\cdot,E_\beta\,\cdot)=c\,G_{-1/2}\)."""),
(r"""of the ghost-free Lagrangian of a massless symmetric tensor~\cite{VanNieuwenhuizen1973}, restricted to polynomial
projectors.""",
 r"""of the ghost-free Lagrangian of a massless symmetric tensor~\cite{VanNieuwenhuizen1973}, restricted to the gauges
in which \(\Pi\) is polynomial."""),
# ---- S3: theorem statement and proof
(r"""So \(B\) has signature \((6,4)\), the operator \(K=\langle k,k\rangle B-B\,\Pi\) is the Fierz--Pauli operator, and the
gauge symmetry is that of the linearised diffeomorphisms.""",
 r"""So \(B\) has signature \((6,4)\), and the operator \(K=\langle k,k\rangle B-B\,\Pi\) and its gauge symmetry are the
Fierz--Pauli operator and the linearised diffeomorphisms, transported by \(E\)."""),
(r"""because \((1,1)\otimes(2,0)\) contains neither \((2,0)\) nor \((0,2)\), and likewise for
\((\tfrac32,0)\). So \(T\cong Y\oplus\mathbf1\cong\Sym^2V_1\). By Proposition~\ref{wn:prop:U}, transported to \(T\),
\(\Pi=E\,\Pi_{\rm dD}\,E^{-1}\) for an equivariant isomorphism \(E\), and \(B\circ E=c\,G_{-1/2}\).""",
 r"""because \((1,1)\otimes(2,0)\) contains neither \((2,0)\) nor \((0,2)\), and
\((1,1)\otimes(\tfrac32,0)\) contains neither \((\tfrac32,0)\), \((0,\tfrac32)\) nor \((0,0)\). So
\(T\cong Y\oplus\mathbf1\cong\Sym^2V_1\). Since \(\Pi\) is irreducible, its generic rank is four. By
Proposition~\ref{wn:prop:U}, applied to \(E_0^{-1}\Pi E_0\) for any equivariant isomorphism
\(E_0\colon\Sym^2V_1\to T\), \(\Pi=E\,\Pi_{\rm dD}\,E^{-1}\) for an equivariant isomorphism \(E\), and
\(B\circ E=c\,G_{-1/2}\)."""),
# ---- m7, m8, m9: intro Main Theorem B
(r"""Under \textup{(A1)}, \textup{(A2)}, \textup{(A4)} and \textup{(A5\('\))}, premise \textup{(A3)} holds, the internal""",
 r"""Under \textup{(A1)}, \textup{(A2)}, \textup{(A4)} and \textup{(A5\('\))}, premise \textup{(A3)} holds (it is contained
in \textup{(A5\('\))}, by Lemma~\ref{wn:lem:L}), the internal"""),
(r"""symbol of second order raises the boost weight by two, and only a spin-two field has room for four null gauge
directions (Lemma~\ref{wn:lem:R2}).""",
 r"""symbol of second order raises the boost weight by two, and only the symmetric tensor has room for four null gauge
directions (Lemma~\ref{wn:lem:R2})."""),
(r"""and it is excluded only because its gauge symmetry is reducible (Remark~\ref{wn:rem:feynman}).""",
 r"""and it is excluded only because its gauge symmetry is reducible, or equivalently because its gauge planes are not
null (Remark~\ref{wn:rem:feynman})."""),
# ---- S5: "the Main Theorem"
(r"""The Main Theorem drops the natural-bundle premise of both, at the price of working at a flat point.""",
 r"""Theorem~\ref{intro:main} drops the natural-bundle premise of both, at the price of working at a flat point."""),
(r"""The proof of the Main Theorem is complete in this paper. It uses""", r"""The proof of Theorem~\ref{intro:main} is complete in this paper. It uses"""),
(r"""No step of
the Main Theorem depends on them.""",
 r"""No step of
Theorem~\ref{intro:main} depends on them. Theorem~\ref{intro:mainB} uses in addition
Lemmas~\ref{wn:lem:R1}--\ref{wn:lem:L} and Proposition~\ref{wn:prop:U}, whose computation is in the record."""),
(r"""None of the premises of the Main Theorem is derived.""",
 r"""None of the premises of Theorem~\ref{intro:main} or of Theorem~\ref{intro:mainB} is derived."""),
(r"""is the Main Theorem, under its premises.""", r"""is Theorem~\ref{intro:main}, under its premises."""),
(r"""Under the premises of the Main Theorem, what singles out""", r"""Under the premises of Theorem~\ref{intro:main}, what singles out"""),
# ---- S6: scope
(r"""Theorem~\ref{wn:thm:feynman} shows that it also follows if the gauge
directions are those of any irreducible second-order free gauge theory in a Feynman gauge. That premise is weaker in
that it does not mention the metric, but it is still a premise, and a reducible theory on a rival space is healthy
(Remark~\ref{wn:rem:feynman}).""",
 r"""Theorem~\ref{wn:thm:feynman} shows that, given (A1), (A2) and (A4), it also
follows if the gauge directions are those of an irreducible second-order free gauge theory in a Feynman gauge whose
kinetic form is \(B\). That premise does not mention the metric, but it is still a premise: it contains (A3)
(Lemma~\ref{wn:lem:L}), and a reducible theory on a rival space is healthy (Remark~\ref{wn:rem:feynman})."""),
(r"""or under
(A5\('\)), for free theories &""", r"""or under
(A1), (A2), (A4) and (A5\('\)), for free theories &"""),
# ---- S7
(r"""The five rivals are algebraically
admissible. We have not shown that any of them belongs to a healthy local theory.""",
 r"""The five rivals are algebraically
admissible. We have not shown that any of them, with its null gauge planes, belongs to a healthy local theory. None
belongs to an irreducible second-order theory in a Feynman gauge, and one carries a healthy reducible theory whose
gauge planes are not null (Section~\ref{wn:sub:feynman})."""),
(r"""We have not asked whether any of these is the gauge symmetry of a healthy
local theory.""",
 r"""We have not asked whether any of these is the gauge symmetry of a healthy
local theory. Section~\ref{wn:sub:feynman} asks this for second-order theories in a Feynman gauge with kinetic form
\(B\): none is, and for \(\Lambda^2\oplus V_1\) the healthy theory of a Maxwell field with a two-form has a different
form on \(\Lambda^2\), for which these gauge directions are not null."""),
(r"""and why (A5) should hold.""", r"""and why (A5) or (A5\('\)) should hold."""),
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
