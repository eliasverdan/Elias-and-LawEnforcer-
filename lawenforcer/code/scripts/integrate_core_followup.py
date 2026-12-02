"""Integrate completed follow-up core proofs, preserving the pre-follow-up draft."""
from pathlib import Path
import shutil,json
P=Path('../../archive/papers/reading_A');backup=Path('../results/core_followup_original_sources');backup.mkdir(exist_ok=True)
for p in P.glob('*.tex'):
 if not (backup/p.name).exists():shutil.copy2(p,backup/p.name)
for name in ('main.pdf',):
 if not (backup/name).exists():shutil.copy2(P/name,backup/name)
files={p.name:p.read_text(encoding='utf-8-sig') for p in P.glob('*.tex')}
def rep(name,a,b):
 assert a in files[name],(name,a[:120]);files[name]=files[name].replace(a,b)
rep('main.tex',r'''A numerical rank certificate supports local
rigidity modulo scalings; global uniqueness is not proved.''',r'''An exact rank certificate and an implicit-function argument prove local
rigidity modulo scalings; global uniqueness is not proved.''')
rep('main.tex',r'''Numerical certificates for the specified one-family blocks
support an unchanged volume-form coefficient and exactness when the weak
quantum is constant; the general matter identity is not proved here.''',r'''A Clifford-degree argument protects its volume-form coefficient for arbitrary
finite matter blocks in the product Dirac form. Constant weak quantum gives
exactness for the tested colour-universal blocks, but an exact counterexample
with quark--lepton-split Yukawas rules out that generalisation.''')
rep('sec1_intro.tex',r'''rotation-invariant subfamily and a numerical certificate of local rigidity,
not global uniqueness.''',r'''rotation-invariant subfamily and an exact proof of local rigidity modulo
scalings, not global uniqueness.''')
f='sec2_fibre.tex'
rep(f,r'[Restricted uniqueness and numerical local rigidity]',r'[Restricted uniqueness and exact local rigidity]')
rep(f,r'''\item the numerical Jacobian of the defect map at the observer datum
has rank fifteen and kernel dimension five. The expected kernel consists
of three boosts and two scalings. Modulo the scalings, this supports
local rigidity to the observer family; an exact-rank proof is still needed.'''.replace('\\item','\\item'),r'''\item near an observer datum, every zero of the normalised involution defect
is an observer datum, up to the scale of the Euclidean metric and of its
negative-line vector. Its exact differential has rank fifteen and kernel
dimension five: three boosts and two scalings. The local solution space
modulo these scalings has dimension three.''')
rep(f,r'''\noindent\emph{Analytic argument for (i); numerical evidence for (ii).}''',r'''\begin{proof}''')
a=files[f].index(r'(ii) The defect map')
b=files[f].index(r'\begin{remark}',a)
files[f]=files[f][:a]+r'''(ii) Put \(p=\delta'\), let \(v\) be a negative-line vector, and write
\[
w=G_pv,\quad d=v^TG_pv,\quad Q=G_p-2ww^T/d,\quad
R=G_\eta^{-1}Q,\quad F=R^2-\tfrac1{10}\tr(R^2)1.
\]
At \((p,v)=(I,I)\), in symmetric-matrix coordinates whose off-diagonal
entries are one, differentiation gives
\begin{align*}
\dot G(H)(A,B)&=-\tr(HAB+AHB)
 +\tfrac12\{\tr(HA)\tr B+\tr A\tr(HB)\},\\
\dot w&=\dot Gv+G\dot v,\qquad
\dot d=2\dot v^TGv+v^T\dot Gv,\\
\dot Q&=\dot G-2(\dot w w^T+w\dot w^T)/d+2ww^T\dot d/d^2.
\end{align*}
Together with \(\dot R=G_\eta^{-1}\dot Q\), these determine the rational
\(100\times20\) matrix \(dF\). Its kernel contains \((I,0),(0,I)\) and
\((H_i,H_i)\), where \((H_i)_{0i}=(H_i)_{i0}=-2\), \(i=1,2,3\), all
other entries zero. An exact \(15\times15\) minor is \(486\) (A.18).
These five independent kernel vectors and the nonzero minor prove rank
fifteen, with exactly that kernel.

The exact solution family \(p=c\delta_n,\ v=d_0\delta_n\), with
\(c>0\), \(d_0\ne0\) locally, has the same five-dimensional tangent
space. Lorentz covariance gives the observer solutions; scaling \(p\)
scales \(R\) by \(c^{-2}\), preserving \(F=0\), and scaling \(v\)
preserves its reflection. Select the fifteen components of \(F\) in the
nonzero minor. The implicit-function theorem makes their zero set a
five-dimensional manifold locally. The observer family maps into it with
an invertible tangent map, so fills a neighbourhood. All full zeros lie
there, and the observer family consists of full zeros; hence it is the
entire local zero set. Requiring \(R^2=1\) without normalisation fixes
\(c\). No global uniqueness assertion follows.
\end{proof}

'''+files[f][b:]
rep(f,r'Proposition~\ref{prop:unique} supports its local rigidity numerically.',r'Proposition~\ref{prop:unique} proves its local rigidity modulo scalings.')
rep(f,r'''Direct computation of the three Casimirs on the four sectors
(Appendix~\ref{app:num}, A.1).''',r'''The graded tensor product has total chirality equal to the product of the
two block chiralities. Its positive eigenspace is
\((S_6^+\otimes S_4^+)\oplus(S_6^-\otimes S_4^-)\); the negative
eigenspace has the opposite pairings. Under
\(\mathrm{Spin}(6)\cong\SU(4)\), the half-spin modules are
\(\mathbf4,\bar{\mathbf4}\), while under
\(\mathrm{Spin}(4)\cong\SU(2)_L\times\SU(2)_R\) they are
\((\mathbf2,\mathbf1),(\mathbf1,\mathbf2)\), in the declared chirality
conventions. Substitution gives the asserted branching. The fundamental
Casimir formula \((n^2-1)/(2n)\) gives \(15/8\) and \(3/4\).
Appendix~\ref{app:num}, A.1 provides an independent numerical check.''')
f='sec7c_join.tex'
rep(f,r'''whose holonomy is the Lorentz group.  Pairs of shears or pairs of shifts give
rotations, which lie in \(\mathfrak{ps}\) and fix \(R_n\); a shear or the
lapse-like mode paired with a shift gives a boost or zero, which moves \(R_n\); the
conformal mode is flat.''',r'''whose restricted holonomy algebra is \(\rho_V(\so(1,3))\). Pairs of
shears or pairs of shifts give rotations or zero; rotations lie in
\(\mathfrak{ps}\) and fix \(R_n\). A shear or the lapse-like mode paired
with a shift gives a boost or zero; nonzero boosts move \(R_n\). The
conformal mode is flat. This concerns the undensitized metric \(G_\lambda\).''')
a=files[f].index(r'\noindent\emph{Numerical evidence and analytic route.}');b=files[f].index('For a congruence',a)
files[f]=files[f][:a]+r'''\begin{proof}
For \(\lambda\ne-1/4\), the trace/traceless splitting shows that
\(G_\lambda\) is nondegenerate. Its Levi-Civita connection is
\[
\nabla_h k=D_hk-\tfrac12(hg^{-1}k+kg^{-1}h).
\]
It is torsion-free. Differentiating \(g^{-1}\) gives
\(-g^{-1}hg^{-1}\); substitution verifies metric compatibility for both
the single-trace and double-trace parts separately. Thus the connection is
independent of \(\lambda\). Differentiation once more, with
\(A=g^{-1}h_1\), \(B=g^{-1}h_2\), \(C=g^{-1}h_3\), gives
\[
R(h_1,h_2)h_3=-\tfrac14 g[[A,B],C].
\]
At \(g=\eta\), \(w=[\eta h_1,\eta h_2]\) is \(\eta\)-skew and
\(\rho_V(w)h_3=-(w^Th_3+h_3w)=\eta[w,\eta h_3]\), fixing the sign.
Conformal directions give scalar \(A\) and zero curvature. Commutators
of diagonal and off-diagonal \(\eta\)-self-adjoint matrices span
\(\so(1,3)\); the connection preserves the metric-frame reduction, so
its restricted holonomy algebra is precisely its image on \(V\).
The mode claims follow from these commutators. A.18 checks all basis
triples exactly. A determinant-dependent density multiplying the fibre
metric would require a different calculation.
\end{proof}

'''+files[f][b:]
f='sec5_sm.tex';a=files[f].index(r'\item The certified matrix dictionary');b=files[f].index(r'\end{enumerate}',a)
files[f]=files[f][:a]+r'''\item Extend \(J_+=J_u|_{V_+}\) and \(J_-=J_u|_{V_-}\) by zero on
the other block. Define real rotation generators on \(V\) by
\begin{align*}
\mathcal B&=-\tfrac23J_+,& \mathcal T_R&=\tfrac12J_-,&
\mathcal T_L&=L_u|_{V_-}-\mathcal T_R,\\
\mathcal Y&=\mathcal T_R+\tfrac12\mathcal B,&
\mathcal Q&=\mathcal T_L+\mathcal T_R+\tfrac12\mathcal B.
\end{align*}
Their spin lifts, divided by \(i\), have the physical charges:
\(\mathcal B\) is the full \(B-L\), and
\(\rho(\mathcal B)=2T_{BL}\) in Theorem~\ref{thm:sm}.
With \(C=L_u|_{V_+}-J_+\), a complex-traceless colour generator of
weights \((1,0,-1)\), the consistent rotation identity is
\begin{equation}\label{eq:framedcharges}
L_u=\mathcal Q-2\mathcal B+C.
\end{equation}
The \(\mathcal Q\) weights on \(V_-\) are \(\pm1,0,0\), with the
longitudinal shift and conformal mode neutral. On \(V_+\) they are
\(\pm1/3\); the full \(\mathcal B\) weights there are \(\pm2/3\).
The earlier formula \(Q+(B-L)/2+C\) conflated these normalisations
and used the opposite colour sign. These assignments are conditional on
calibrating the selected lepton's \(B-L\) to \(-1\).
'''+files[f][b:]
a=files[f].index(r'\begin{proof}',files[f].index(r'\label{prop:framed}'));b=files[f].index(r'\end{proof}',a)+len(r'\end{proof}')
files[f]=files[f][:a]+r'''\begin{proof}
(i) Orthogonality and skewness make \(J_-\) send the conformal unit
vector to a unit spatial vector \(u\), with \(J_-u\) its negative.
On \(u^\perp\) it is a quarter turn fixed by the orientation class.
The rotation stabiliser is exactly the circle about \(u\).
(ii) The three distinct real frequency planes of \(L_u|_{V_+}\)
must each be preserved by a commuting \(J_+\). Each admits exactly two
orthogonal complex structures, so there are \(2^3=8\), isolated,
with four per orientation.
(iii) The annihilator of the \(+i\) eigenspace defines a one-dimensional
pure-spinor line. Each zero-plane sign changes the corresponding block
chirality. In the oriented basis of A.15 the sign choices
\((+,+),(+,-),(-,+),(-,-)\) give sectors
\((-1,+1),(-1,-1),(+1,+1),(+1,-1)\). Thus the last selects the
neutrino sector. Its line stabiliser is \(\uu(3)\oplus\uu(2)\);
fixing the vector removes one central phase, giving dimensions 13 and 12.
(iv) Each positive complex plane contributes spin weight \(+1/2\)
on the annihilated spinor. Hence \(\rho(J_+)\ell=3i\ell/2\),
with weights \(-i/2\) on the other three colour spinors. The full
\(B-L\) weights are therefore \((-1,1/3,1/3,1/3)\).
Likewise \(\rho(J_-/2)\ell=i\ell/2\), with right-handed weights
\(\pm1/2\); the other weak factor has left-handed weights
\(\pm1/2\). The resulting electric charges on either particle weak
doublet are \((0,-1)\) for leptons and \((2/3,-1/3)\) for each colour.
Since \(L_u|_{V_+}=J_++C\), substitution gives
\eqref{eq:framedcharges}. A.18 certifies every matrix equality and spinor
weight exactly; the historical A.15 numerical convention is superseded.
\end{proof}'''+files[f][b:]
f='sec7b_quanta.tex';a=files[f].index(r'\begin{proposition}[Matter:')
files[f]=files[f][:a]+r'''\begin{proposition}[Protection of the volume coefficient]\label{prop:volumeprotection}
In the pointwise product model
\([D,Z]=\gamma^\mu\otimes\partial_\mu Z+\gamma_X\otimes[D_F,Z]\),
the coefficient of \(\gamma_X\) in
\(\langle Z[D,Z]^4\rangle/4!\) is independent of arbitrary finite
\(D_F\), including its family matrices. Also,
\(\tr_F(Z[D_F,Z]^{2j})=0\) for \(j\ge1\), whenever \(Z^2=1\).
These statements do not assert that other mixed Clifford coefficients vanish.
\end{proposition}
\begin{proof}
Expand into words with \(k\) matter insertions. Move their \(k\)
spacetime chirality factors to one side, preserving the finite-matrix
order. For \(k=1,2,3,4\), the possible spacetime Clifford grades are
respectively \(\{1,3\},\{0,2\},\{3\},\{0\}\), never four.
Only \(k=0\) contributes to the volume coefficient. This uses no
commutativity between finite matrices. For the second assertion put
\(K=[D_F,Z]\). Then \(\{Z,K\}=0\), and cyclicity makes
\(\tr_F(ZK^{2j})=-\tr_F(ZK^{2j})\). A.18 gives an exact word check.
\end{proof}

'''+files[f][a:]
a=files[f].index(r'\begin{corollary}')
files[f]=files[f][:a]+r'''\begin{proposition}[Limit of frozen-weak exactness]\label{prop:frozenweaklimit}
A constant weak map does not ensure the full operator identity for
arbitrary admissible quark--lepton-dependent Yukawa blocks.
\end{proposition}
\begin{proof}
An exact counterexample uses the A.12 matrices with its equal-orientation
convention, weak map \(y=(1,2,1,1,3)/4\), and colour point
\(y'=(1,2,0,2,0)/3\). Put \(P'=1-y'y'^T\), take the four colour
derivatives \(P'e_1,P'e_3,P'e_4,P'e_5\), and set every weak derivative
to zero. In the particle basis \(|I,a,L/R\rangle\), set
\[
D_p=\sum_{I,a}m_{Ia}
 (|I,a,L\rangle\langle I,a,R|-|I,a,R\rangle\langle I,a,L|),
\qquad D_F=D_p+JD_pJ^{-1},
\]
with \((m_{I1},m_{I2})=(1,2)\) for each quark colour and \((3,4)\)
for the lepton. This is odd, \(J\)-real and \(\chim\)-Krein
self-adjoint. Exact multiplication gives the first-order correction
\((\gamma^1-\gamma^3)/18\), with spacetime indices \(0,1,2,3\).
It is nonzero despite the constant weak map. All matrices and rational
products are recorded in A.18. This leaves the preceding restricted
colour-universal certificate intact and does not alter the protected
volume coefficient.
\end{proof}

'''+files[f][a:]
rep(f,r'''For the specified one-family blocks, the numerical evidence supports an
unchanged volume-form coefficient; the Majorana sector is invisible to it, and
the Yukawa sector enters through a current of first order in the fermion
masses that is confined to the motion of the weak quantum.''',r'''Proposition~\ref{prop:volumeprotection} proves the unchanged volume-form
coefficient for arbitrary finite blocks in this model. Confinement of the
first-order current to motion of the weak map applies only to the tested
colour-universal blocks: Proposition~\ref{prop:frozenweaklimit} gives a
counterexample to its extension to quark--lepton-split Yukawas.''')
f='sec8_status.tex'
rep(f,r'''local rigidity has
only the numerical support of Proposition~\ref{prop:unique}.''',r'''local rigidity modulo scalings is proved by the exact differential and
implicit-function argument of Proposition~\ref{prop:unique}.''')
rep(f,r'''block signatures, and numerical exactness of its volume-form coefficient for the tested
one-family mass blocks;''',r'''block signatures, and protection of its volume-form coefficient for arbitrary
finite mass blocks in the product model. Full frozen-weak exactness fails
for general quark--lepton-split Yukawas (Proposition~\ref{prop:frozenweaklimit});''')
rep(f,r'''complementarity of the fibre and its Lorentz curvature.''',r'''complementarity of the fibre and an analytic formula for its Lorentz
curvature. The framed charge dictionary is fixed in
\eqref{eq:framedcharges}; it uses full \(B-L\) calibrated on the lepton.''')
files['appA_numerics.tex']+=r'''

\paragraph{A.18: exact follow-up certificates.}
The dated follow-up note separates exact proofs from historical floating-point
checks. \texttt{core\_exact\_followup.py} gives the local-rigidity Jacobian
rank \(15\), kernel dimension \(5\), and a minor \(486\). In lexicographic
symmetric coordinates \((00,01,02,03,11,12,13,22,23,33)\), with row-major
flattening of \(F\), the zero-based minor rows are
\(0,1,2,3,4,5,6,7,8,9,11,12,13,22,23\) and columns are
\(0,1,2,3,4,5,6,7,8,10,14,15,16,17,18\).
The same script checks metric compatibility and curvature with zero residual
on all \(1000\) basis triples and finds Lorentz span dimension \(6\).
It gives selected spin weights \(3/2\) for \(J_+\) and \(1/2\) for
\(J_-/2\), and zero residual in \(L_u=\mathcal Q-2\mathcal B+C\).
Its \(625\)-word Clifford enumeration has \(24\) pseudoscalar words with
no matter factors and none with one through four factors.
The successful output is \path{core_exact_followup_run2_output.txt};
the first run caught a factor-of-two script error in weak normalization.

\path{core_matter_exact_counterexample.py} reconstructs the A.12 rational
model and proves the correction \((\gamma^1-\gamma^3)/18\) in
Proposition~\ref{prop:frozenweaklimit}, with exact zero residuals for
oddness, reality and Krein adjointness. Full matrices and the successful
\path{core_matter_exact_counterexample_run4_output.txt} are retained.
The earlier stopped runs record symbolic-expression comparison and growth
issues, not a changed prediction. Floating-point extensions in
\path{core_matter_followup.py} also test split noncommuting two-family
Yukawas and Majorana matrices; these samples are not general proofs.
'''
for name,text in files.items():
 # The literal strings above are ordinary raw LaTeX; leave old sources otherwise unchanged.
 (P/name).write_text(text,encoding='utf-8')
print('Updated core proofs, framed charge conventions, volume theorem, exact matter counterexample and status; sources backed up.')
