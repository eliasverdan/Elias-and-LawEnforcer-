"""Apply Referee 7's MUST (M1-M8) and SHOULD (S1-S9) items to tools/S8_src.tex (20 Nov 2026).
Each replacement must match exactly once; otherwise the script stops without writing."""
import io, sys, os
here = os.path.dirname(os.path.abspath(__file__))
path = os.path.join(here, 'S8_src.tex')
src = io.open(path, encoding='utf-8', newline='').read()
crlf = '\r\n' in src
s = src.replace('\r\n', '\n')

R = []
def rep(old, new):
    R.append((old, new))

# S4
rep(r"""operator, which is not admissible on a general curved spacetime, and with an independent connection the operator is
unique. So the dynamics of the fermions comes from the connection, and the metric does not supply the connection.""",
r"""operator, which is not admissible on a general curved spacetime, and with an independent connection the operator is
unique up to rescaling of the fields. So the kinetic operator of the fermions is fixed once a connection is given,
and the metric does not supply the connection.""")
# M7
rep(r"""Remark~\ref{scope:rem:freedom} gives the one condition we know that does select the module, with the reason it
cannot be imposed in the complete account.""",
r"""Remark~\ref{scope:rem:freedom} gives the one condition we know that does select the module, up to multiplicity,
with the reason the complete account does not meet it.""")
# M3a, S2
rep(r"""Consider linear differential operators of order one from these to sections of \(\Sigma_-\otimes S_E^+\), equivariant
under diffeomorphisms, with coefficients built from the metric and its first derivatives. Such an operator is
\(\sigma(\nabla)\), with""",
r"""Consider complex-linear differential operators of order one from these to sections of \(\Sigma_-\otimes S_E^+\),
equivariant under diffeomorphisms, with coefficients built from the metric and its first derivatives and with no
dimensionful constant. By the standard reduction of natural operators, which we assume, such an operator is
\(\sigma(\nabla)\), with""")
# M3b
rep(r"""\(\SO_0(6,4)\) and \(\sigma\) a principal symbol equivariant under the Lorentz group; there is no term of order zero.
Under""",
r"""\(\SO_0(6,4)\) and \(\sigma\) a principal symbol equivariant under the Lorentz group; there is no term of order zero.
(With a constant of dimension mass there are four antilinear terms of order zero, of Majorana type. They are excluded
here, and they are absent once the Pati--Salam group is gauged, as in~(iv).)
Under""")
# M4 (i)
rep(r"""summand of the source and one of the target joined by a vector; three parameters remain after equivariant
redefinitions of the fields.""",
r"""summand of the source and one of the target joined by a vector; three parameters remain after equivariant
redefinitions of the fields and of the equations.""")
# M4 (ii)
rep(r"""\item A symbol is of Dirac type, \(\tilde\sigma(\xi)\sigma(\xi)=g(\xi,\xi)\) for some equivariant \(\tilde\sigma\),
exactly when it is obtained from \(\gamma^\mu\otimes1\) by such redefinitions. So""",
r"""\item Call a symbol of Dirac type if \(\tilde\sigma(\xi)\sigma(\xi)=g(\xi,\xi)\) for some symbol \(\tilde\sigma\) of
order one from the target to the source. A symbol is of Dirac type exactly when it is obtained from
\(\gamma^\mu\otimes1\) by such redefinitions, of the fields and of the equations. So""")
# S1 + M1
rep(r"""transported by the image of the Lorentz group in \(\Spin_0(6,4)\), every Hermitian form on the fibre that this image
preserves has signature \((8,8)\), and so the operator has no conserved positive charge unless the holonomy is
compact. The internal symmetries that commute with it on a general background are the scalars. This""",
r"""transported by the image of the Lorentz group in \(\Spin_0(6,4)\), every non-zero Hermitian form on the fibre that
this image preserves has signature \((8,8)\), and so for generic holonomy no positive Hermitian form on the internal
index is parallel and the current built from one is not conserved; a parallel positive form exists when the holonomy
lies in a compact subgroup, as for a static product metric. On a background with generic holonomy the endomorphisms
of the internal index that commute with the operator form an algebra of dimension two, the scalars on each of the
two Lorentz summands; those that preserve the invariant Hermitian form are a circle and a line, and the compact
part is the overall phase. This""")
# M3c
rep(r"""There is no term of order zero,
since \(\mathbf{16}\otimes\mathbf{16}\) contains no invariant, and no Pauli term, by chirality.""",
r"""There is no term of order zero,
linear by chirality and antilinear since \(\mathbf{16}\otimes\mathbf{16}\) contains no invariant, and no Pauli term,
by chirality.""")
# M2 + S3
rep(r"""first order in the curvature. So ``not admissible'' is established for the operators of Dirac type and, on curved
spacetimes, for that one. The statements""",
r"""first order in the curvature. So ``not admissible on a general curved spacetime'' is established for the operators
of Dirac type, which on flat spacetime are sixteen free Weyl fields. For the member of helicity \(\tfrac52\), which
on flat spacetime is a positive theory, what is established is that its gauge symmetry fails on a curved spacetime;
what it then propagates has not been computed. The invertible symbols not of Dirac type are only weakly hyperbolic,
and no invariant Hermitian kinetic form in the family is definite on the unreduced fields. We have not searched the
literature for the member of helicity \(\tfrac52\) and claim no novelty for (i)--(iii). The statements""")
# S5
rep(r"""each with its conjugate, and all qualify. The generation is the only one
below dimension \(144\).""",
r"""each with its conjugate, and all qualify. The generation and its conjugate are the only irreducible ones
below dimension \(144\).""")
# M5
rep(r"""A representation with \(c=-1\) has at least four colours, so one of isospin \(\tfrac32\) already has index
\(20\); the fermions are therefore isospin doublets with colour content of dimension below \(22\), that is \(4\),
\(20\) or \(20''\) and conjugates; the two of dimension \(20\) exceed the \(\SU(4)\) bound once their cubic anomaly
is cancelled; and with \((\mathbf4,\mathbf2,\mathbf1)\), \((\mathbf4,\mathbf1,\mathbf2)\) and their conjugates only,""",
r"""For \(c=-1\) the colour representation \(R\) has odd quadrality, so at least four colours, and one isospin is an
integer and the other a half-integer. A triplet then has index at least \(16\) for its \(\SU(2)\), and isospin
\(\tfrac32\) at least \(20\); so the fermions are \((R,\mathbf2,\mathbf1)\) or \((R,\mathbf1,\mathbf2)\) with
\(\dim R<22\), that is \(R=\mathbf4\), \(\mathbf{20}\) or \(\mathbf{20}''\) or a conjugate. A doublet with
\(\dim R=20\) uses \(10\) of the \(11\) allowed to its \(\SU(2)\), so no other doublet of that factor fits; two of
them, one on each side, have \(\SU(4)\) index at least \(26\); and one of them leaves room for at most five
fundamental doublets of the other factor (none for the \(\mathbf{20}''\), whose \(\SU(4)\) index is already
\(21\)), with cubic anomaly at most \(10\) against \(14\) or \(70\). And with
\((\mathbf4,\mathbf2,\mathbf1)\), \((\mathbf4,\mathbf1,\mathbf2)\) and their conjugates only,""")
# S6a
rep(r"""A scalar whose vacuum value leaves exactly
the Standard Model group contains a singlet of that group with \(B-L\ne0\);""",
r"""A set of scalars whose vacuum values leave, in any number of steps, exactly
the Standard Model group contains a singlet of that group with \(B-L\ne0\);""")
# S6 notation k
rep(r"""one-loop coefficient for that factor of sign opposite to freedom for every \(N\ge1\) families.""",
r"""one-loop coefficient for that factor of sign opposite to freedom for every number \(k\ge1\) of families.""")
# M6
rep(r"""The scalar sector of the complete account contains this representation and is free on
no factor~\cite{Big,Record}.""",
r"""The scalar sector of the complete account contains this representation: with three families
neither \(\SU(2)\) factor is free, and no factor is once the \((\mathbf{15},\mathbf2,\mathbf2)\) that
renormalisable fermion masses need is included~\cite[Prop.~19.1]{Big}.""")
# S6 b,c,d,e
rep(r"""a scalar \(X\) in \((\bar{\mathbf4},\mathbf1,\mathbf2)\) that is odd under a
gauged \(\Z_2\) is admissible; with three families and one bidoublet all three factors then remain free, and a
vacuum value of rank one leaves exactly the Standard Model group. But \(X\) is an elementary scalar, the direction
of its vacuum value is the sign of a quartic coupling, and the renormalisable theory has an exact global symmetry
under which the right-handed neutrinos stay massless, so their Majorana mass needs a further scale or field. And
if fermions are allowed the same exception, the selection of the first paragraph is lost.""",
r"""a scalar \(X\) in \((\bar{\mathbf4},\mathbf1,\mathbf2)\) that is odd under a
gauged \(\Z_2\) that confines is admissible; with three families and one complex bidoublet the coefficients are
\((31/3,\,3,\,7/3)\) and all three factors remain free, as they do for four families, and a
vacuum value of rank one leaves exactly the Standard Model group. But \(X\) is an elementary scalar, the direction
of its vacuum value is the sign of a quartic coupling, and the renormalisable theory has an exact global symmetry
of the type of \(B-L\), so the neutrinos are Dirac, and a Majorana mass needs a further scale or field. And
if fermions are allowed the same exception, the selection of the first paragraph is lost: it rests on admitting
the exception for bosons only, which is a choice.""")
# M8a
rep(r"""couplings, and the attractive channels are the bidoublet and the colour sextet. With a further confining gauge
group under which the families are neutral, in a search over groups of small rank and their small representations,
no case leaves exactly the Standard Model group, and in every case a family-number symmetry forbids the Majorana
mass. The published dynamical breakings of this group use a condensate in the channel
\((\mathbf4,\mathbf1,\mathbf2)\), families charged under the new force, and fermions neutral under the Pati--Salam
group~\cite{AppelquistShrock2003}; the last two lie outside the premises above. The ranking""",
r"""couplings, and the most attractive channel is the bidoublet or the colour sextet, according to the ratio of the
couplings. With a further confining gauge group under which the families are neutral, and a condensate of fermions,
a search over groups of small rank and their small representations found no case that leaves exactly the Standard
Model group, by the estimate named below except for vector-like new fermions, where it is proved; and in every case
a family-number symmetry forbids the Majorana mass, which does not depend on that estimate. The published dynamical
breaking of this group that we know~\cite{AppelquistShrock2003} uses, as we read it, a condensate in the channel
\((\mathbf4,\mathbf1,\mathbf2)\), families charged under the new force, and fermions neutral under the Pati--Salam
group; the last two lie outside the premises above. We have not checked this reading against the equations of that
paper. The ranking""")
# S7
rep(r"""enumeration and by independent readers, at one loop only~\cite{Record}.""",
r"""enumeration and by independent readers, at one loop only, apart from the reading
of~\cite{AppelquistShrock2003}~\cite{Record}.""")
# S8a
rep(r"""nothing; the space of signature \((6,4)\) it contains is the space of metric variations, on which the centraliser
acts trivially.""",
r"""nothing; the space of signature \((6,4)\) it contains is the space of metric variations, on which the centraliser
acts trivially, for a compact group with a definite invariant form; with an indefinite form on the algebra a second
such space can be declared, and its signature is then an input.""")
# S8b
rep(r"""multiplet of the enlarged group can contain exactly one generation with no cubic anomaly, for example""",
r"""multiplet of the enlarged group can contain exactly one generation with no cubic anomaly in the naive count (what
an anomaly means for generators that act on the spinor index was not settled), for example""")
# S9
rep(r"""generated by \(w_2w_3\) of the two blocks \(V_6\) and \(V_4\)~\cite{WangYou2022};""",
r"""generated by \(w_2w_3\) of the two vector bundles \(V_6\) and \(V_4\), of ranks six and four, associated to the
Pati--Salam bundle~\cite{WangYou2022};""")

bad = [(i, s.count(o)) for i, (o, n) in enumerate(R) if s.count(o) != 1]
if bad:
    print('NOT APPLIED; match counts != 1 for items (index, count):', bad); sys.exit(1)
for o, n in R:
    s = s.replace(o, n)
if crlf:
    s = s.replace('\n', '\r\n')
io.open(path, 'w', encoding='utf-8', newline='').write(s)
print('applied', len(R), 'replacements')
