"""Apply REFEREE4_S8_2026-11-17.txt to tools/S8_src.tex (Section 8.4: bundle, connection, identification)."""
import pathlib
P = pathlib.Path(__file__).resolve().parent / 'S8_src.tex'
s = P.read_text(encoding='utf-8')

def once(old, new):
    global s
    assert s.count(old) == 1, (s.count(old), old[:70])
    s = s.replace(old, new)

def between(start, end, new):
    global s
    assert s.count(start) == 1, start[:60]
    a = s.index(start); b = s.index(end, a) + len(end)
    s = s[:a] + new + s[b:]

# m4
once(r"""built from the frame bundle and a Pati--Salam bundle. Such a structure""",
     r"""built from the frame bundle and a Pati--Salam bundle modulo \(\langle c\rangle\). Such a structure""")
# m5 + S1
once(r"""timelike vector field, \(W=u^\perp\) with its frame bundle \(Q\), and""",
     r"""timelike vector field, \(W=u^\perp\), oriented by the orientation and the time orientation, with its frame bundle
\(Q\), and""")
once(r"""So \(w_1(E)=w_2(E)=0\): the bundle of metric variations is spin,
whether or not \(X\) is.""",
     r"""For a polarisation \(E=E_+\oplus E_-\) the blocks are orientable, so
\(w_2(E_+)+w_2(E_-)=w_2(E)=0\): the frame bundle of \((E,G_{-1/2})\) reduces to the connected group \(\SO_0(6,4)\) and
lifts to its spin cover, whether or not \(X\) is spin.""")
once(r"""elementary symmetric function is \((\sum_ix_i)^2\). (ii)""",
     r"""elementary symmetric function is \((\sum_ix_i)^2\). Both blocks are orientable, since
\(w_1(\Sym^2_0W)=4\,w_1(W)=0\). (ii)""")
# m1
once(r"""in \(\pi_1(\SO(6)\times\SO(4))\), which is the class killed in
\(G_{\PS}=(\Spin(6)\times\Spin(4))/\langle(-1,-1)\rangle\).""",
     r"""in \(\pi_1(\SO(6)\times\SO(4))\), which is the class of the loops that close in
\(G_{\PS}=(\Spin(6)\times\Spin(4))/\langle(-1,-1)\rangle\).""")
# S4
once(r"""So \(S_E^+\) is associated
to \(Q\) by a representation with the character of \(\C^2\otimes(\Sym^2_0W\oplus W)\otimes\C\): with the connection
that the metric induces, its sections are spatial tensors.""",
     r"""So \(S_E^+\) is isomorphic,
as a bundle associated to \(Q\), to \(\C^2\otimes(\Sym^2_0W\oplus W)\otimes\C\), a bundle of spatial tensors; the
isomorphism is parallel for the connection that the metric induces on \(Q\).""")
# S2 (a), (vi)
once(r"""exists on every oriented, time-oriented \(X\), spin or not.
\end{enumerate}""",
     r"""exists on every oriented, time-oriented \(X\), spin or not. Here the \(\SO(6)\times\SO(4)\)-bundle does not lift to
\(G_{\PS}\); the homomorphism \(\SO(3)\to\SO_0(1,3)\times\SO(6)\times\SO(4)\) lifts to \(G_F\), and the
\(G_F\)-structure is \(Q\times_{\SO(3)}G_F\).
\end{enumerate}""")

READING = r"""What the geometry supplies depends on three things that are easy to run together: a bundle, a connection on it,
and an identification of that bundle with the fibre.

\emph{As bundles}, the geometry supplies a bundle of the kind the fermions need. The two DeWitt blocks give a
Pati--Salam bundle and, with a spin structure on \(X\), a \(G_F\)-structure, and the spacetime spinors tensored with
\(S_E^+\) form a bundle with the content of one generation. On a spacetime that is not spin, one block alone
supplies the flux, by~(vi). So a fermion bundle, with its flux, can be taken associated to the frame bundle, and up
to isomorphism it does not depend on the observer. Four of the eight structures below carry the flux, and they are
different bundles. On a globally hyperbolic spacetime all of them are trivial, since an orientable three-manifold is
parallelisable, so the statement has content only for other topologies. That an admissible bundle exists on every
oriented four-manifold was known~\cite[Prop.~7.2]{Big}. What is shown here is that on a time-oriented Lorentzian one
it can be taken associated to the frame bundle. This fixes nothing observable in a theory that sums over gauge
bundles.

\emph{With only the connection that the metric induces}, the resulting theory is not physical. That connection is
the \(\so(3)\) part of the Levi-Civita connection in the observer's frame, and it depends on \(u\); the Levi-Civita
connection itself acts on \(S_E^+\) through the spin cover of \(\SO_0(6,4)\), preserves no polarisation, and is not
unitary on the internal index (Proposition~\ref{prop:unitary}). Its holonomy lies in the image of the rotation
group. So there is no gauge field other than gravity, the curvature acts on what would be the colours and the weak
isospin~\cite{BDH1982}, and under rotations of the frame the sections, with their spacetime spinor index, transform
with spins \(\tfrac52\), \(\tfrac32\) and \(\tfrac12\). On flat spacetime the connection is trivial and the fields
are sixteen free Weyl fermions: the difference appears only through curvature. This is the reading in which the
gauge field is the frame connection of the fibre. If the Pati--Salam group is kept as a symmetry in it, that
symmetry does not commute with the Lorentz group~\cite{ColemanMandula}, and for the DeWitt blocks it acts on the
graviton polarisations~\cite[Cor.~15.2]{Big}. Apart from this last point the same holds for every structure built
from the observer's frame bundle. Such a structure is a pair of real representations of \(\SO(3)\), of dimensions
six and four. There are eight. For each, the flux \(w_2(V_6)+w_2(V_4)\) is \(w_2(TX)\) exactly when the
\(\mathbf{16}\) carries half-integer spins under the rotations; with the induced connection the fields, a spacetime
spinor times the \(\mathbf{16}\), then have integer spin, which is a topological twist~\cite{Witten1988}. For \(V_6\)
trivial and \(V_4=E_-\), the negative block of the DeWitt form with its own rotation action, the fields have spins
\(0\) and \(1\) under the rotations, eight of each. This is the content, restricted to the rotation group, of four
reduced K\"ahler--Dirac fields in the \(\mathbf4\) of \(\SU(4)\), which in flat Euclidean space, where the twist is by
\(\SO(4)\), Catterall identifies with one Pati--Salam generation~\cite{Catterall2023}. Such fields exist without a
spin structure. In the Euclidean theory a discrete symmetry of these fields has an anomaly that cancels for four
reduced fields, sixteen Weyl fermions in flat space~\cite{BCPT2021}; it is absent in the unitary Lorentzian
form~\cite{CatterallHubisz2026}, and we draw nothing from it. In Lorentzian signature, on flat spacetime, the
Lorentz-invariant theory of such fields is not unitary, while the unitary one keeps only the
rotations~\cite{CatterallHubisz2026}. Only the trivial structure gives sixteen fields of spin \(\tfrac12\) with its
induced connection, and it has no flux~\cite{Record}.

\emph{With an independent connection}, none of this arises, but the link to the fibre is then only an isomorphism
class. Let \(V_6\), \(V_4\) be bundles isomorphic to those above, with a Pati--Salam connection that is not induced
by the metric. No isomorphism with \(E_\pm\) is part of the data: a fixed one would be a soldering, the Pati--Salam
group would then act on the metric variations, and Corollary~15.2 of~\cite{Big} excludes that. The fermions are
sixteen fields of spin \(\tfrac12\) in the usual sense, on a spin spacetime or, with the flux of one block, on any
oriented, time-oriented one. This is the generalised spin structure of~\cite[Prop.~7.2]{Big} for one choice of
\(V_6\) and \(V_4\). On such a bundle the induced connection is one point in the space of connections, and the
difference from it is a one-form with values in the adjoint bundle. In a theory whose Pati--Salam field is a
connection on a bundle of this type, the induced connection can be absorbed into that field. What is left of the
twist is the topological type of the bundle. On a globally hyperbolic spacetime that type is the trivial one.

So on this route there is no topological obstruction between the geometry and a fermion bundle, and what the
geometry does not supply is the Pati--Salam connection: by the results quoted in the previous subsection the metric
does not determine one, since a connection has degrees of freedom of its own. This does not reduce the physical
identification to the gauge-field question. With an independent connection the fermion bundle shares with the fibre
its Clifford module and an isomorphism class, and nothing else. Why the fermions of nature should be sections of
such a bundle remains open, as premise (A2). Parts (i)--(iii) and~(v) of the proposition were suggested by a reader
of an earlier draft. The statements about an independent connection are standard; the reading is ours. The
proposition and the table of eight structures have had one independent check~\cite{Record}."""
between(r"""What the geometry supplies depends on a distinction that is easy to lose""",
        r"""none of this subsection has been refereed.""", READING)

# table row (S4)
once(r"""the bundle of metric variations is spin and has a global
half-spinor bundle, of spatial tensors (Proposition~\ref{scope:prop:vertical}) & why the physical fermions realise
this Clifford module; an independent Pati--Salam bundle (Section~\ref{scope:sub:bridge})\\""",
     r"""the bundle of metric variations is spin and has a global
half-spinor bundle, isomorphic to a bundle of spatial tensors; no topological obstruction to a fermion bundle
(Proposition~\ref{scope:prop:vertical}) & why the physical fermions realise this Clifford module; an independent
Pati--Salam connection (Section~\ref{scope:sub:bridge})\\""")

P.write_text(s, encoding='utf-8', newline='\n')
print('referee 4 applied')
