"""Add the vertical-spinor-bundle proposition to Section 8.4 of tools/S8_src.tex (17 Nov, author: "Yes, add it").
Source: spectral_route_2026-09/notes/vertical_spinor_bundle_2026-11-17/ (unrefereed). Anchors must match once."""
import pathlib
P = pathlib.Path(__file__).resolve().parent / 'S8_src.tex'
s = P.read_text(encoding='utf-8')

def once(old, new):
    global s
    assert s.count(old) == 1, (s.count(old), old[:80])
    s = s.replace(old, new)

once(r"""Whether the fermion bundle can be
obtained from the selected geometry, and not only be compatible with it, is open.""",
     r"""The geometry does supply a spinor bundle of its own. It is instructive to see why that bundle is not the one
needed.

\begin{proposition}[The vertical spinor bundle]\label{scope:prop:vertical}
Let \(X\) be oriented and time-oriented, \(E=\Sym^2T^*X\) with the form \(G_{-1/2}\), \(u\) a future-directed unit
timelike vector field, \(W=u^\perp\) with its frame bundle \(Q\), and \(E_\pm\) the positive and negative parts of the
observer's polarisation (Definition~\ref{type:polarisation}).
\begin{enumerate}[label=\textup{(\roman*)}]
\item \(w_1(E)=w_1(TX)\) and \(w_2(E)=w_1(TX)^2\). So \(w_1(E)=w_2(E)=0\): the bundle of metric variations is spin,
whether or not \(X\) is.
\item \(E_+\cong\Sym^2_0W^*\oplus\R\) and \(E_-\cong W^*\oplus\R\) are associated to \(Q\), and the corresponding
homomorphism \(\SO(3)\to\SO(6)\times\SO(4)\) lifts to \(G_{\PS}\). So \(Q\times_{\SO(3)}G_{\PS}\) is a Pati--Salam
bundle and, through \(G_{\PS}\subset\Spin(6,4)\), a spin structure on \(E\). Up to isomorphism it does not depend on
\(u\).
\item Its half-spinor bundle \(S_E^+\) is a complex vector bundle of rank \(16\) over \(X\), with fibre
\((\mathbf4,\mathbf2,\mathbf1)\oplus(\bar{\mathbf4},\mathbf1,\mathbf2)\).
\item As a representation of \(\SO(3)\) that fibre is two copies of spin two plus spin one. So \(S_E^+\) is associated
to \(Q\) by a representation with the character of \(\C^2\otimes(\Sym^2_0W\oplus W)\otimes\C\): it is a bundle of
spatial tensors.
\item \(w_2(E_+)=w_2(E_-)=w_2(TX)\). So with the bundles \(E_+\) and \(E_-\) a \(G_F\)-structure
(Proposition~\ref{prop:spinps}) exists if and only if \(X\) is spin.
\end{enumerate}
\end{proposition}

\begin{proof}
(i) By the splitting principle, with \(x_1,\dots,x_4\) the roots of \(TX\), the roots of \(E\) are \(2x_i\) and
\(x_i+x_j\) for \(i<j\). Modulo two the first vanish, the sum of the others is \(3\sum_ix_i\), and their second
elementary symmetric function is \((\sum_ix_i)^2\). (ii) In the observer's frame \(V_+\) is spanned by the five
traceless spatial modes and the lapse-like mode, and \(V_-\) by the three shifts and the conformal mode
(Section~\ref{sec:type}). A rotation by \(2\pi\) about an axis has weights \(\pm2,\pm1,0\) on \(\Sym^2_0W\) and
\(\pm1,0\) on \(W\), so its total winding is \(3\) in \(\SO(6)\) and \(1\) in \(\SO(4)\). The loop has class \((1,1)\)
in \(\pi_1(\SO(6)\times\SO(4))\), which is the class killed in
\(G_{\PS}=(\Spin(6)\times\Spin(4))/\langle(-1,-1)\rangle\). The future-directed unit timelike fields form a
contractible space, so two observers give isomorphic bundles. (iii) is Proposition~\ref{prop:sixteen}. (iv) The
weights of the rotation on the spinors are \(\tfrac12\sum_i\varepsilon_iw_i\) over the five planes, with
\(w=(2,1,0;1,0)\) and \(\varepsilon_i=\pm1\). They are integers, and in each half-spin module they are
\(\pm2,\pm1,\pm1,0,0\), twice. (v) Modulo two the roots of \(\Sym^2_0W\) are those of \(W\) and two zeros, since the
roots of the oriented bundle \(W\) sum to zero; and \(w_2(TX)=w_2(W)\). The condition for a \(G_F\)-structure is
\(w_2(TX)=w_2(V_6)+w_2(V_4)\)~\cite[Prop.~7.2]{Big}, which here reads \(w_2(TX)=0\). The computations are in the
record~\cite{Record}.
\end{proof}

So on every oriented, time-oriented spacetime the geometry supplies a global bundle with the content of one
generation. It is not the physical fermion bundle, and the reason comes before topology. Its Pati--Salam structure
is the image of the rotation group. A rotation of space mixes what would be the colours and the weak isospin, and
with a spacetime spinor index its sections have spins \(\tfrac52\), \(\tfrac32\) and \(\tfrac12\). They are not
sixteen fields of spin \(\tfrac12\) with internal charges. This is the reading in which the gauge bundle is the
frame bundle of the fibre, and it is excluded: the graviton would carry colour~\cite[Cor.~15.2]{Big}. Any bundle
associated to the frame bundle has the Lorentz group as its structure group, so no construction from an observer
alone can do better. The physical fermion bundle needs a Pati--Salam bundle that is independent of the frame
bundle, and on a non-spin spacetime one with nonzero flux, by~(v). The geometry supplies neither. Parts (i)--(iii)
and~(v) of the proposition were suggested by a reader of an earlier draft; part~(iv) is at the level of characters
of the rotation group, and the action of the boosts is not worked out.""")

once(r"""Fermions & a half-spinor is one Pati--Salam generation & why the physical fermions realise this Clifford module
(Section~\ref{scope:sub:bridge})\\""",
     r"""Fermions & a half-spinor is one Pati--Salam generation; the bundle of metric variations is spin and has a global
half-spinor bundle, of spatial tensors (Proposition~\ref{scope:prop:vertical}) & why the physical fermions realise
this Clifford module; an independent Pati--Salam bundle (Section~\ref{scope:sub:bridge})\\""")

once(r"""Proposition~\ref{prop:spinps} (except its
last sentence, which uses the finite triple of~\cite{Big})\\""",
     r"""Proposition~\ref{prop:spinps} (except its
last sentence, which uses the finite triple of~\cite{Big}); Proposition~\ref{scope:prop:vertical}, given the
existence condition of~\cite[Prop.~7.2]{Big}\\""")

once(r"""Section~\ref{wn:sub:feynman} & \file{rival_viability_2026-11-17/} (protocol, scripts, referee report with exact
checks, dispositions)\\""",
     r"""Section~\ref{wn:sub:feynman} & \file{rival_viability_2026-11-17/} (protocol, scripts, referee report with exact
checks, dispositions)\\
Proposition~\ref{scope:prop:vertical} & \file{vertical_spinor_bundle_2026-11-17/} (note and script)\\""")

P.write_text(s, encoding='utf-8', newline='\n')
print('vertical-bundle proposition added to the source')
