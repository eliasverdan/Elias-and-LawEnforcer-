# 18 Nov 2026. Applies REFEREE5_S8_2026-11-18.txt (M1-M3, S1-S9) to S8_src.tex and adds one reference to assemble.py.
import io, os, shutil, sys
here = os.path.dirname(os.path.abspath(__file__))
src = os.path.join(here, 'S8_src.tex')
pre = os.path.join(here, '../../../archive/papers/S8_why_metrics_superseded/tools/S8_src_pre_referee5_2026-11-18.tex')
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

# M1, S7
rep(r"""In the pure-connection formulations of gravity with an enlarged group
the connection is the only field, the metric is a composite of its curvature, and the linearised theory has
Yang--Mills fields for the centraliser of the gravitational \(\SU(2)\), with couplings and masses set by the
function that defines the theory~\cite{TorresGomezKrasnov2010}. That is a theory with the gauge fields first. The
papers of this kind that we have read contain no fermions inside the connection, and the reality conditions of
the Lorentzian theory are open~\cite{KrasnovPercacci2018}.""",
r"""In the formulations of gravity as a diffeomorphism-invariant gauge theory with an enlarged group, the metric
is a composite field, and the theory linearised about a background that selects the gravitational \(\SU(2)\)
has gravitons, Yang--Mills fields for the centraliser of that \(\SU(2)\), and further massive fields charged
under both, with the Yang--Mills coupling and the masses set by the function that defines the
theory~\cite{TorresGomezKrasnov2010}; in one version the connection is the only field~\cite{Krasnov2012}.
That is a theory with the gauge fields first. The papers of this kind that we have read contain no fermions inside
the connection; the review~\cite{KrasnovPercacci2018} doubts that fermions can be coupled to the enlarged models
even as separate fields, and describes the reality conditions of the Lorentzian theory as not under control.""")
# M2
rep(r"""The arguments have been checked by computer on examples and by two independent readers~\cite{Record}.""",
    r"""The statements behind this remark have been checked by computer on examples and by two independent readers
of the record, and the remark as written here by a third~\cite{Record}.""")
# M3
rep(r"""For a connected group the vector fields alone already
make the module self-conjugate, since their Cartan directions are fixed by the maximal torus.""",
r"""For a connected group the vector fields alone suffice. Their Cartan directions are fixed by the maximal
torus, four for each Cartan generator, so the two half-spin modules are isomorphic as modules of \(H\), each
is self-conjugate whatever the dimension, and every irreducible constituent occurs an even number of times;
the module again carries a nondegenerate invariant symmetric form.""")
# S1, S2
rep(r"""if they are light because a local symmetry forbids their masses, then some subgroup of
the compact group is gauged.""",
    r"""if they are light because a local symmetry of the internal structure forbids their masses, then some subgroup of
the compact group is gauged.""")
rep(r"""acts on the \(\mathbf{16}\) as \(i\), so the cyclic group of order four
that it generates already forbids every mass term, and a discrete gauge symmetry has no gauge field.""",
    r"""acts on the \(\mathbf{16}\) as \(\pm i\), by a sign that depends on the orientation, so the cyclic group of order four
that it generates already forbids every mass term, and a discrete gauge symmetry has no gauge field. This group has
no anomaly on the sixteen fermions of a family~\cite{GarciaEtxebarriaMontero2018}.""")
# S3
rep(r"""The graviton, on which a gauge group must act
trivially~\cite[Cor.~15.2]{Big}, supplies ten such directions.""",
    r"""The graviton, on which an internal gauge group must act trivially (the physical results cited in the proof
of~\cite[Cor.~15.2]{Big}; for a connected group this holds on all ten components, which are \(9+1\) under
the Lorentz group), supplies ten such directions.""")
# S4, S6
rep(r"""The
statement needs \(H\) to act through the spin group; a reflection of \(W\), such as spatial parity, exchanges the
two half-spin modules and is not covered.""",
    r"""The
statement needs \(H\) to act through the spin group. An element that acts on \(W\) with determinant
\(-1\) exchanges the two half-spin modules and is not covered; spatial parity, which is not trivial on the
graviton, is outside the hypotheses in any case. Nor does it concern Remark~\ref{scope:rem:minimal}, where the group
rotates the fields of the space into one another and its own vector fields are not among them.""")
# S5
rep(r"""copies of the full spinor module of \(W_1\), which is self-dual.""",
    r"""copies of the full spinor module of \(W_1\), which is self-conjugate (for a compact group, the same as self-dual).""")
# S8
rep(r"""six and four. There are eight. Let""",
    r"""six and four. There are eight. (On a spin spacetime there are further structures associated to the spin
frame bundle; they are not considered.) Let""")
rep(r"""So a structure carries the flux exactly when the \(\mathbf{16}\) has
half-integer spins under the rotations;""",
    r"""So a structure has \(a+b\) odd, and carries the flux on a spacetime that is not spin, exactly when the
\(\mathbf{16}\) has half-integer spins under the rotations;""")
# S9
rep(r"""metric by a regular or frame-associated natural rule~\cite[Thm.~15.4]{Big},~\cite{SFive}.""",
    r"""metric by a regular or frame-associated natural rule~\cite[Thm.~15.4]{Big},~\cite{SFive}. Nor can they be further
directions of an enlarged internal space with the graviton in it (Remark~\ref{scope:rem:closure}).""")
rep(r"""Internal algebra & Pati--Salam compact type & why this algebra is gauged\\""",
    r"""Internal algebra & Pati--Salam compact type & why this algebra is gauged (a weak form follows if a local symmetry
protects the fermions, Section~\ref{sec:scope})\\""")
rep(r"""Gauge dynamics & the admissible symmetry type & gauge fields, interactions, dynamics\\""",
    r"""Gauge dynamics & the admissible symmetry type; the gauge fields are a separate structure
(Remark~\ref{scope:rem:closure}) & gauge fields, interactions, dynamics\\""")
rep(r"""does not determine one, since a connection has degrees of freedom of its own.""",
    r"""does not determine one.""")
io.open(src, 'w', encoding='utf-8', newline='').write(s.replace('\n', nl))

asm = os.path.join(here, 'assemble.py')
t = io.open(asm, encoding='utf-8', newline='').read()
anchor = " 'Witten1988':"
add = " 'Krasnov2012': r\"K.~Krasnov, \\emph{Spontaneous symmetry breaking and gravity}, Phys.\\ Rev.\\ D 85 (2012) 125023, \\arxiv{1112.5097}, \\doi{10.1103/PhysRevD.85.125023}.\",\n"
if 'Krasnov2012' not in t:
    assert anchor in t
    io.open(asm, 'w', encoding='utf-8', newline='').write(t.replace(anchor, add + anchor, 1))
print('ok')
