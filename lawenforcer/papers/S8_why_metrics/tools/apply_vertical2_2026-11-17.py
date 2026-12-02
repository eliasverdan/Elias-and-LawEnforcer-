"""Correct Section 8.4's reading of the vertical spinor bundle: bundle versus connection (17 Nov, later).
The first version said the geometric bundle "is not the physical fermion bundle" because its 16 are spatial tensors.
That holds only for the connection induced by the metric. Anchors must match once."""
import pathlib
P = pathlib.Path(__file__).resolve().parent / 'S8_src.tex'
s = P.read_text(encoding='utf-8')

def between(start, end, new):
    global s
    assert s.count(start) == 1, start[:60]
    a = s.index(start); b = s.index(end, a) + len(end)
    s = s[:a] + new + s[b:]

def once(old, new):
    global s
    assert s.count(old) == 1, (s.count(old), old[:70])
    s = s.replace(old, new)

once(r"""The geometry does supply a spinor bundle of its own. It is instructive to see why that bundle is not the one
needed.""",
     r"""The geometry does supply a spinor bundle of its own, and the next proposition says how far it goes.""")

once(r"""\item As a representation of \(\SO(3)\) that fibre is two copies of spin two plus spin one. So \(S_E^+\) is associated
to \(Q\) by a representation with the character of \(\C^2\otimes(\Sym^2_0W\oplus W)\otimes\C\): it is a bundle of
spatial tensors.""",
     r"""\item As a representation of \(\SO(3)\) that fibre is two copies of spin two plus spin one. So \(S_E^+\) is associated
to \(Q\) by a representation with the character of \(\C^2\otimes(\Sym^2_0W\oplus W)\otimes\C\): with the connection
that the metric induces, its sections are spatial tensors.""")

once(r"""So with the bundles \(E_+\) and \(E_-\) a \(G_F\)-structure
(Proposition~\ref{prop:spinps}) exists if and only if \(X\) is spin.
\end{enumerate}""",
     r"""So with \(V_6=E_+\) and \(V_4=E_-\) a \(G_F\)-structure
(Proposition~\ref{prop:spinps}) exists if and only if \(X\) is spin.
\item With one block only, \(V_6\) trivial and \(V_4=E_-\), or \(V_6=E_+\) and \(V_4\) trivial, a \(G_F\)-structure
exists on every oriented, time-oriented \(X\), spin or not.
\end{enumerate}""")

once(r"""which here reads \(w_2(TX)=0\). The computations are in the
record~\cite{Record}.""",
     r"""which here reads \(w_2(TX)=0\). (vi) With one block
the same condition reads \(w_2(TX)=w_2(TX)\). The computations are in the record~\cite{Record}.""")

between(r"""So on every oriented, time-oriented spacetime the geometry supplies a global bundle with the content of one""",
        r"""of the rotation group, and the action of the boosts is not worked out.""",
        r"""What the geometry supplies depends on a distinction that is easy to lose: a bundle is one thing, and a
connection on it is another.

\emph{As bundles}, the geometry supplies what the fermions need. On a spin spacetime the two DeWitt blocks give a
Pati--Salam bundle with a \(G_F\)-structure, and the spacetime spinors tensored with \(S_E^+\) form a bundle with
the content of one generation. On a spacetime that is not spin, one block alone supplies the flux, by~(vi). So the
fermion bundle, with its flux, can be built from the metric geometry and an observer, and up to isomorphism it does
not depend on the observer. This fixes nothing observable in a theory that sums over gauge bundles, and it leaves a
choice of the block that carries the flux. What it shows is that the existence of the bundle needs no input beyond
the metric.

\emph{With the connection that the metric induces}, the bundle is not physical. That connection is the image of the
Levi-Civita connection in the rotation group. Under it a rotation of space mixes what would be the colours and the
weak isospin, and with a spacetime spinor index the sections have spins \(\tfrac52\), \(\tfrac32\) and \(\tfrac12\).
This is the reading in which the gauge field is the frame connection of the fibre, and it is excluded: the graviton
would carry colour~\cite[Cor.~15.2]{Big}. The same holds for every structure built from the observer's frame bundle.
Such a structure is a pair of real representations of \(\SO(3)\), of dimensions six and four. There are eight. For
each, with its induced connection, the flux \(w_2(V_6)+w_2(V_4)\) is \(w_2(TX)\) exactly when the \(\mathbf{16}\)
carries half-integer spins under the rotations, and the fields, a spacetime spinor times the \(\mathbf{16}\), then
have integer spin: a topological twist~\cite{Witten1988}. For \(V_6\) trivial and \(V_4=E_-\), the negative block of
the DeWitt form with its own rotation action, the fields are differential forms. Their content is that of four
reduced K\"ahler--Dirac fields in the \(\mathbf4\) of \(\SU(4)\), which in the Euclidean setting Catterall identifies
with one Pati--Salam generation~\cite{Catterall2023}; such fields exist without a spin structure, and their anomaly
cancels for multiples of sixteen Weyl fermions~\cite{BCPT2021}. Taken as the fermions of nature with no gauge field
of their own, they have known difficulties: gravity acts on their internal labels~\cite{BDH1982}, and on a
Lorentzian spacetime the Lorentz-invariant theory is not unitary, while the unitary one keeps only the
rotations~\cite{CatterallHubisz2026}. Only the trivial structure gives sixteen fields of spin \(\tfrac12\) with its
induced connection, and it has no flux~\cite{Record}.

\emph{With an independent connection}, none of this arises. A Pati--Salam connection on the same bundle that is not
induced by the metric rotates the internal index by itself alone. The fermions are then sixteen fields of spin
\(\tfrac12\), on a spin spacetime or, with the flux of one block, on any oriented one. The induced connection is one
point in the space of connections, and the difference from it is a one-form with values in the adjoint bundle. In a
theory with a Pati--Salam gauge field the induced connection can be absorbed into that field, so the twist is a
choice of reference connection and not a physical choice.

So on this route the bridge from the geometry to the physical fermions comes down to one item: an independent
Pati--Salam connection. That is the gauge field which, by the results quoted in the previous subsection, the metric
does not supply, since a connection has degrees of freedom of its own. The fermion-bundle question therefore
reduces to the gauge-field question, and adds no further obstruction to it. Why the fermions of nature should be
sections of this bundle is a separate question, and remains open. Parts (i)--(iii) and~(v) of the proposition were
suggested by a reader of an earlier draft. Part~(iv) is at the level of characters of the rotation group, and the
action of the boosts is not worked out. The statements about an independent connection are standard facts about
connections, and the reduction is our reading; none of this subsection has been refereed.""")

P.write_text(s, encoding='utf-8', newline='\n')
print('section 8.4 corrected: bundle versus connection')
