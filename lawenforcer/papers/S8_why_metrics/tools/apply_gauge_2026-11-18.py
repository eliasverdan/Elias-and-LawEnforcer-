# 18 Nov 2026. Folds the refereed gauge-field results into S8_src.tex and adds two references to assemble.py.
# Sources: spectral_route_2026-09/notes/gauge_sector_2026-11-17/DISPOSITIONS_GS.txt (S4, S10-S12, S16),
# gauge_first_composite_2026-11-17/DISPOSITIONS_GF.txt, vertical_spinor_bundle_2026-11-17/DISPOSITIONS_VSB.txt (V1;
# the flux sentence of the bridge subsection was edited by hand the same day, before this script).
import io, os, shutil, sys
here = os.path.dirname(os.path.abspath(__file__))
src = os.path.join(here, 'S8_src.tex')
pre = os.path.join(here, 'S8_src_pre_gauge_2026-11-18.tex')
if not os.path.exists(pre):
    shutil.copyfile(src, pre)
s = io.open(src, encoding='utf-8', newline='').read()
nl = '\r\n' if '\r\n' in s else '\n'
s = s.replace('\r\n', '\n')

pairs = [
(r"""\item That the compact algebra is gauged is a separate physical input.
""",
r"""\item That the compact algebra is gauged is a separate physical input. A weak form of it follows from an
assumption about the fermions: if they are light because a local symmetry forbids their masses, then some subgroup of
the compact group is gauged. Nothing more follows. The subgroup may be finite: the volume element of the Clifford
algebra lies in \(\Spin(6)\times\Spin(4)\) and acts on the \(\mathbf{16}\) as \(i\), so the cyclic group of order four
that it generates already forbids every mass term, and a discrete gauge symmetry has no gauge field. If the symmetry
is assumed continuous, one generic \(\mathfrak{u}(1)\) in the compact algebra is enough.
"""),
(r"""the vacuum reduces to one condition, one heavy right-handed neutrino per family, which no dynamics tested selects and
which is declared, and the number of families is declared~\cite{Big}.
""",
r"""the vacuum reduces to one condition, one heavy right-handed neutrino per family, which no dynamics tested selects and
which is declared, and the number of families is declared~\cite{Big}.

\begin{remark}[The gauge fields are not further directions of the internal space]\label{scope:rem:closure}
One could try to supply the gauge fields by enlarging the internal space: take the sum \(W\) of the polarisation
spaces of the graviton and of the vector fields of a compact group \(H\), with \(H\) acting on each field as it acts
on that field, and take the matter to be one half-spin module of \(W\). This does not give chiral matter. Let \(H\)
act on \(W\) through \(\Spin(W)\), and suppose it acts trivially on a nondegenerate subspace \(W_0\) of even dimension
\(2m\), with complement \(W_1\). Then
\(S^+(W)\cong S^+(W_0)\otimes S^+(W_1)\oplus S^-(W_0)\otimes S^-(W_1)\) is, as a module of \(H\), the sum of
\(2^{m-1}\) copies of the full spinor module of \(W_1\), which is self-dual. For \(m\ge2\) it carries a nondegenerate
invariant symmetric form, that is, a mass term for every component. The graviton, on which a gauge group acts
trivially~\cite[Cor.~15.2]{Big}, supplies ten such directions, and the four polarisations of each vector field in a
Cartan direction are also fixed by the maximal torus. This is the classical statement that a spinor of the larger
orthogonal group restricts to families together with their conjugates~\cite{WilczekZee1982}; it is of the same kind
as the result of Distler and Garibaldi cited in Section~\ref{sec:compare}. So, under the premise that the matter is
one half-spin module of the field space, a gauge group that leaves the graviton alone and a chiral family cannot
both come from one field space: the gauge fields have to be a separate structure, as in the fourth step above. The
statement needs \(H\) to act through the spin group; a reflection of \(W\), such as spatial parity, exchanges the
two half-spin modules and is not covered. It is a reason for the separation, not an origin for the gauge fields.
The arguments have been checked by computer on examples and by two independent readers~\cite{Record}.
\end{remark}
"""),
(r"""Distler and Garibaldi showed that such embeddings give non-chiral fermions~\cite{DistlerGaribaldi2010}, so a mirror
family is forced~\cite{KrasnovPercacci2018}.""",
r"""Distler and Garibaldi showed that such embeddings give non-chiral fermions~\cite{DistlerGaribaldi2010}, so a mirror
family is forced~\cite{KrasnovPercacci2018}. In the pure-connection formulations of gravity with an enlarged group
the connection is the only field, the metric is a composite of its curvature, and the linearised theory has
Yang--Mills fields for the centraliser of the gravitational \(\SU(2)\), with couplings and masses set by the
function that defines the theory~\cite{TorresGomezKrasnov2010}. That is a theory with the gauge fields first. The
papers of this kind that we have read contain no fermions inside the connection, and the reality conditions of
the Lorentzian theory are open~\cite{KrasnovPercacci2018}."""),
]
for a, b in pairs:
    if b in s:
        continue
    if a not in s:
        print('anchor not found:', a[:60]); sys.exit(1)
    s = s.replace(a, b, 1)
io.open(src, 'w', encoding='utf-8', newline='').write(s.replace('\n', nl))

asm = os.path.join(here, 'assemble.py')
t = io.open(asm, encoding='utf-8', newline='').read()
anchor = " 'Witten1988':"
add = (" 'WilczekZee1982': r\"F.~Wilczek, A.~Zee, \\emph{Families from spinors}, Phys.\\ Rev.\\ D 25 (1982) 553, \\doi{10.1103/PhysRevD.25.553}.\",\n"
       " 'TorresGomezKrasnov2010': r\"A.~Torres-Gomez, K.~Krasnov, \\emph{Gravity--Yang--Mills--Higgs unification by enlarging the gauge group}, Phys.\\ Rev.\\ D 81 (2010) 085003, \\arxiv{0911.3793}, \\doi{10.1103/PhysRevD.81.085003}.\",\n")
if 'WilczekZee1982' not in t:
    assert anchor in t
    t = t.replace(anchor, add + anchor, 1)
    io.open(asm, 'w', encoding='utf-8', newline='').write(t)
print('ok')
