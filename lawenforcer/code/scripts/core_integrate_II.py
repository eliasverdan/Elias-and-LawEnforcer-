"""Integrate the core II proofs; preserve all pre-pass TeX and PDF sources."""
from pathlib import Path
import shutil
P=Path('../../archive/papers/reading_A');O=Path('../results/core_proofs_II_original_sources');O.mkdir(exist_ok=False)
for f in P.glob('*.tex'):shutil.copy2(f,O/f.name)
shutil.copy2('../finite_geometry_reading_A_draft.pdf',O/'finite_geometry_reading_A_draft.pdf')
def read(n):return (P/n).read_text(encoding='utf-8-sig')
def write(n,t):(P/n).write_text(t,encoding='utf-8')
def after_statement(t,label,proof):
 start=t.index('\\label{'+label+'}');end=t.index('\\end{proposition}',start)+len('\\end{proposition}')
 return t[:end]+'\n\n'+proof+t[end:]
t=read('sec3_triple.tex')
t=t.replace(r'holds for'+'\n'+r'\(\pi_{CC}\) and \(\pi_{CC}\'\)',r'holds for'+'\n'+r'\(\pi_{CC}\) and \(\pi_{CC}\'\)') if False else t
t=t.replace(r'\(\pi_{CC}\) and \(\pi_{CC}\'\)',r'\(\pi_{CC}\) and \(\pi_{CC}\'\)') if False else t
start=t.index('(residuals');end=t.index('  The two solutions',start)
t=t[:start]+r'and fails for \(\pi_{LR}\).'+t[end:]
t=after_statement(t,'prop:orderzero',r'''\begin{proof}
Use particle and charge-conjugate bases, each identified with
\(\C^4\otimes(\C^2_L\oplus\C^2_R)\), in which \(J\) exchanges the two
summands and conjugates coordinates. Then
\[
\pi(m,q)=\operatorname{diag}(1_4\otimes q,m\otimes1_4),\qquad
\pi(b)^o=\operatorname{diag}(m_b^T\otimes1_4,1_4\otimes q_b^T).
\]
The factors commute on each summand. Exchanging the summands gives the
conjugate solution. For the left/right support assignment the left and
right colour matrices act on the same weak-left subspace; matrix units
\(m_a=E_{01}\), \(m_b=E_{00}\) give a nonzero commutator, with an entry of
absolute value one. A.19 certifies the basis change and every basis pair.
This proves the claim for the three stated assignments.
\end{proof}''')
t=t.replace(r'Let \(\Omega^1\)',r'Assume both displayed blocks are nonzero. Let \(\Omega^1\)',1)
t=t.replace('The physical\n(self-adjoint, \\(J\\)-commuting) parts',r'The images under Hermitian and \(J\)-real projection')
# Exact text is split across lines in the original.
t=t.replace('The physical\n(self-adjoint, \\(J\\)-commuting) parts','The projected physical spaces')
t=t.replace('The physical\n(self-adjoint, \(J\)-commuting) parts',r'The images under Hermitian and \(J\)-real projection')
a=t.index('The second-order space alone');b=t.index('\\end{proposition}',a)
t=t[:a]+r'''Here the displayed \(10\) uses the upper particle--antiparticle block.
Using the lower block instead, the second-order space is
\(\Sym^2(\bar{\mathbf4}\otimes\mathbf2_R)
=(\overline{10},1,3)\oplus(6,1,1)\); the two conventions describe the same
underlying real space. The Dirac part is the bidoublet. The projected
first-order Majorana space has sixteen real dimensions and lies in the
second-order space, but contains matrices of rank two. Thus it is not a
rank-one slice. A nonlinear composite ansatz requires an additional
restriction and does not follow from this linear-span calculation.
'''+t[b:]
t=after_statement(t,'prop:higgs',r'''\begin{proof}
Complexifying the represented algebra gives
\(M_4(\C)\oplus M_2(\C)_L\oplus M_2(\C)_R\).
For the nonzero quaternionic Dirac block, multiplication by matrix units
spans each of the two weak off-diagonal \(2\times2\) blocks, giving
\(4+4=8\) complex dimensions. Colour is the identity. In the right-handed
space \(E=\C^4\otimes\C^2_R\), write \(\ell=e\otimes r\), and set
\(A=\C^4\otimes r\), \(B=e\otimes\C^2_R\). The lower Majorana one-forms
span \(A\otimes B^*\), of dimension eight, and the upper forms supply
another eight. These supports are disjoint from the Dirac forms.
The opposite algebra supplies the missing source-colour and target-weak
matrix units; hence the second-order space consists of both unrestricted
\(8\times8\) off-diagonal right-handed blocks, of dimension \(128\).
The opposite algebra commutes with the Dirac one-forms.

Here physical projection means the real-linear map
\(\mathcal P(X)=(X+X^\dagger+JXJ^{-1}+JX^\dagger J^{-1})/4\);
it means its image, not an intersection with the raw one-form space.
It pairs the Dirac block with its conjugate, leaving eight real
parameters. It turns the lower Majorana block into a complex symmetric
matrix. At first order its image is \(A\odot B\), of complex dimension
eight: the kernel of symmetrisation on \(A\otimes B\) is
\(\Lambda^2(A\cap B)=0\), since \(A\cap B=\C\ell\).
At second order it is all of \(\Sym^2E\), with \(36\) complex or \(72\)
real parameters. Thus the sum has real dimension \(8+72=80\) and is
invariant. The identity
\[
\Sym^2(U\otimes W)=(\Sym^2U\otimes\Sym^2W)
\oplus(\Lambda^2U\otimes\Lambda^2W)
\]
gives the claimed branching (with dual coordinates for the lower block).
For independent \(a=c\otimes r\in A\) and \(b=e\otimes w\in B\),
\(a\odot b\) has rank two. A.19 constructs all these spans exactly.
The stated dimensions exclude zero Dirac or Majorana blocks.
\end{proof}''')
t=after_statement(t,'prop:eq',r'''\begin{proof}
In the preceding bases the colour-universal Dirac block is
\(\operatorname{diag}(1_4\otimes h,1_4\otimes\bar h)\), with \(h\)
weak-off-diagonal. Its first-order double commutators vanish by separate
matrix factors. For the Majorana block, take the opposite central
idempotent \(p=\operatorname{diag}(1_{16},0)\).
Since \([D_{\rm maj},\pi(a)]\) is off-diagonal, commuting it with \(p\)
only changes the sign of one block. Consequently the first-order condition
is exactly \([D_{\rm maj},\pi(a)]=0\), also for the full Dirac operator.

The rank-one outer-product equations say that \(m\otimes1\) and
\(1\otimes q_R\) preserve \(\ell\), with the same eigenvalue, and that
the corresponding rows are preserved. For \(\ell=e\otimes r\), this means
\(m=\operatorname{diag}(M_3,\lambda)\) and, in the basis \((r,r^\perp)\),
\(q_R=\operatorname{diag}(\lambda,\bar\lambda)\), while \(q_L\) is free.
The shared scalar leaves \(18+2+4=24\) real parameters, with the stated
algebra structure. For Schmidt rank two, both weak directions occur, so
\(q_R=\lambda1_2\); a scalar quaternionic matrix forces \(\lambda\in\R\).
On the two-dimensional colour support \(m=\lambda1_2\), on its complement
\(m\) is arbitrary in \(M_2(\C)\), and the cross blocks vanish. The algebra
is \(\R\oplus\HH\oplus M_2(\C)\), of real dimension \(1+4+8=13\).
These arguments apply to all nonzero Schmidt coefficients. Without a
Majorana block the entire real forty-dimensional algebra remains.
\end{proof}''')
t=t.replace('These are the numbers of the companion paper', 'These are the dimensions of the companion paper')
t=t.replace('reproduced\nindependently.', 'now proved by the block equations and independently certified exactly.')
write('sec3_triple.tex',t)

t=read('sec4_lorentzian.tex')
t=after_statement(t,'prop:readings',r'''\begin{proof}
The Clifford relations give \(\Jp^2=1\), \(\Jm^2=-1\), and both
anticommute with \(\gF\). Both anticommute with \(\chip\) and commute
with \(\chim\), while both fundamental symmetries commute with \(\gF\).
If \(s_\beta\) is the bare \(J,\beta\) commutation sign, then
\(\kappa=\varepsilon s_\beta\) and \(\kappa''=-1\), which gives the table.
\end{proof}''')
t=t.replace('the real form of', 'the underlying real space of')
t=t.replace('The dimensions and decompositions are A.4.',r'''In a chirality basis exchanged by \(\Jp\), an odd Hermitian operator is
specified by a complex \(16\times16\) matrix \(M\), with
\(M^T=\kappa M\). Its real dimension is therefore \(2(16\cdot17/2)=272\)
or \(2(16\cdot15/2)=240\). This is the underlying real vector space,
not a real form of half that dimension. Put \(U=(4,2,1)\),
\(W=(\bar4,1,2)\), and use
\(\Sym^2(U\oplus W)=\Sym^2U\oplus(U\otimes W)\oplus\Sym^2W\),
and the analogous exterior identity. Symmetric squares of tensor products
pair symmetric with symmetric and exterior with exterior; exterior squares
pair symmetric with exterior. Together with
\(4\otimes\bar4=1\oplus15\), \(\Sym^2 4=10\),
\(\Lambda^2 4=6\), \(\Sym^2 2=3\), \(\Lambda^2 2=1\), these give each
listed summand and the complex dimensions \(136\) and \(120\).
The odd Clifford degrees on a half-spin module are \(1,3,5\), with
transpose signs \(+,-,+\); the five-form space is one duality half.
Their dimensions \(10,120,126\) identify the stated \(\Spin(10)\) channels.''')
t=after_statement(t,'prop:vectors',r'''\begin{proof}
Every real \(\Gamma(v)\) is \(\Jp\)-real and \(\chim\)-Krein-self-adjoint.
Changing to \(\Jm=\gF\Jp\) reverses its reality sign. Multiplication by
\(i\) restores reality but reverses its Krein-adjoint sign, so neither
choice is in the \((2,2)\) menu. For a weak vector \(\chip\) commutes with
\(\Gamma(v)\), anticommutes with \(\Jm\), and is Krein-self-adjoint;
therefore \(\chip\Gamma(v)\) has both required signs. These four vectors
span the real vector bidoublet in that reading.
\end{proof}''')
t=t.replace('dimensions, and \\(\\Psi=(1+J)\\Psi_p\\).','dimensions.')
t=t.replace('dimensions, and \(\Psi=(1+J)\Psi_p\).',r'''dimensions. For the adopted Grassmann action the particle and antiparticle
coefficients in this Weyl space are independent; the alternative
reconstruction \(\Psi=(1+J)\Psi_p\) is tested separately below.''')
t=t.replace(r'=-1\) (the antiparticle half of \((1+J)\Psi_p\) cancels the particle half);',r'''=-1\). The cancellation in the reconstructed action depends on coefficient
statistics, as specified in Theorem~\ref{thm:fermionic};''')
a=t.index('\\end{theorem}',t.index('\\label{thm:physical}'))+len('\\end{theorem}')
t=t[:a]+r'''

\begin{proof}
Insert \(J=J_M\otimes J_F\gF\), \(\beta=\beta_M\otimes\beta_F\gF\)
into the four defining signs. Since \(J_M^2=1\), \(J_M\chi_M=-\chi_MJ_M\)
and \(J_F\gF=-\gFJ_F\), the total signs are
\((-\varepsilon_F,1,-\kappa_F,-1)\).
Moreover \(\beta(\gamma_0\otimes1)=-1\otimes\beta_F\gF\).
On particles this is \(-1\) if \(\beta_F=\chim\), and \(-\chim\) otherwise;
the two weak chiralities each have sixteen physical components.
The fourteen generators are \(\gamma^\mu\otimes1\) and
\(\chi_M\otimes\Gamma_a\). Their adjoint and reality signs agree across
both sets precisely in the cases stated in (c).
For (d), \(J_M\gamma^\mu=-\gamma^\mu J_M\); conjugating \(i\) restores
commutation. The product signs give the claimed adjoints and oddness.
The six Lorentz generators \(S_{ab}=[\gamma_a,\gamma_b]/4\) obey
\(S_{ab}^\dagger\beta_M+\beta_MS_{ab}=0\), commute with \(\chi_M\),
and obey \([S_{ab},\gamma_c]=\eta_{bc}\gamma_a-\eta_{ac}\gamma_b\).
Together with the vector transformation of derivatives these prove
invariance under the connected Lorentz group. A.19 verifies every
matrix equality exactly, rather than by sampling transformations.
\end{proof}
'''+t[a:]
a=t.index('Two forms are in use:');b=t.index('\\subsection{The reading adopted}',a)
t=t[:a]+r'''We distinguish the Grassmann bilinear
\(\tfrac12(J\widetilde\Psi,D\widetilde\Psi)\), with independent coefficients
on the positive-total-chirality space, from the reconstructed
sesquilinear expression \(\tfrac12(\Psi,D\Psi)\),
\(\Psi=\Psi_p+J\Psi_p\). The former follows the bilinear prescription
of \cite{CC2007,CM}; the latter is motivated by \cite{BBB,Elsner}.
The ordinary complex-vector identities of \cite{BBB} do not by themselves
establish their equivalence as Grassmann actions.

\begin{theorem}[Fermionic actions with stated statistics]\label{thm:fermionic}
Write \(J=CK\), and restrict to positive total chirality. The mass matrix
\(M_0=C^\dagger\beta(\chi_M\otimes D_F)\) has transpose sign
\(\kappa_{\rm tot}\), and each kinetic matrix
\(M_1^\mu=C^\dagger\beta(\gamma^\mu\otimes1)\) has sign
\(-\kappa_{\rm tot}\). Consequently:
\begin{enumerate}[label=(\alph*)]
\item With independent Grassmann coefficients, the \(J\)-bilinear retains
kinetic and Dirac terms and the allowed nonzero right-handed Majorana term
for \((6,6)\) and \((6,2)\). Only the former also has the definite particle
kinetic metric of Theorem~\ref{thm:physical}. It vanishes for \((2,2)\)
and \((2,6)\), after integration by parts in the kinetic term.
\item Put \(s=\varepsilon_{\rm tot}\kappa_{\rm tot}\).
In the reconstructed sesquilinear expression, before its overall factor
\(1/2\), the normal kinetic and Dirac terms have factor \(1+s\) for
commuting coefficients and \(1-s\) for Grassmann coefficients.
The allowed Majorana cross matrix is antisymmetric: its commuting
quadratic expression vanishes, while its Grassmann expression survives.
Thus in \((6,6)\) the commuting reconstruction loses Majorana mass and
the Grassmann reconstruction cancels the normal kinetic and Dirac terms.
Neither gives the full action asserted in the earlier draft.
\item In the surviving bilinear, the colour-singlet Dirac block gives
quark--lepton equality of the corresponding neutral mass magnitudes.
The one-family Majorana block is supported on \(\nu_R\), with an
antisymmetric Lorentz-invariant two-spinor pairing; its family coefficient
is symmetric. This channel is absent when \(m_F=2\).
\item The coefficient space of the scalar channel \(\chi_M\otimes D_F\)
is the finite menu, whereas that of \(1\otimes X\) is \(i\) times that
menu. These are different total operators. On the positive Weyl space,
\((1\otimes X)P_+=(\chi_M\otimes X\gF)P_+\), with \(X\gF\) in the finite
menu; hence the restrictions reparametrise the same mass channels.
\end{enumerate}
\end{theorem}

\begin{proof}
For \(JOJ^{-1}=jO\), \(O^\ddagger=aO\), antiunitarity and
\(J\beta=\varepsilon\kappa\beta J\) give
\((C^\dagger\beta O)^T=\kappa aj(C^\dagger\beta O)\).
The mass operator has \(a=j=1\); \(\gamma^\mu\otimes1\) has
\(a=1,j=-1\). A Grassmann mass expression retains the antisymmetric
matrix part. Interchanging the two Grassmann factors in an integrated
kinetic expression adds one minus sign and integration by parts adds
another, so it retains the symmetric matrix part. This proves (a)'s
selection rule, without applying a commuting quadratic-form identity.

For (b), let \(B\) embed the particle Weyl coefficients and
\(Q=C\bar B\). Reconstruction means
\(\Psi=B\psi+Q\bar\psi\), with independent generators \(\psi,\bar\psi\)
in the Grassmann calculation. For the Dirac mass put
\(H=B^\dagger\beta(\chi_M\otimes D_{\rm dir})B\) and define \(H_a\) by
replacing \(B\) with \(Q\). The signs imply \(H_a^T=sH\).
Canonical ordering gives \(H+H_a^T\) for commuting coefficients and
\(H-H_a^T\) for Grassmann coefficients. For
\(\beta(i\gamma^\mu\otimes1)\), the corresponding relation is
\(H_a^T=-sH\), and integration by parts reverses the sign of the
antiparticle contribution, giving the same two factors. The Majorana
cross block is \(Q^\dagger\beta(\chi_M\otimes D_{\rm maj})B\);
its transpose is its negative. A.19 also checks these expansions directly
in exterior monomials, including first jets and the product rule.

For (c), \(D_{\rm dir}\) is the identity on colour; every nonzero weak
matrix entry therefore acts equally on quarks and leptons.
On the selected \(\nu_R\) two-spinor space, the Majorana cross block,
up to the chosen nonzero mass coefficient and phase, is
\(\epsilon_2=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\).
The Lorentz generators preserve this pairing. On the full Weyl space the
kinetic matrix has rank \(64\) and the displayed nonzero Majorana block
rank \(4\); the particle and antiparticle Majorana blocks both survive.
Antisymmetry of \(\epsilon_2\otimes M_R\) requires \(M_R^T=M_R\).
For (d), the total adjoint and reality conditions on \(1\otimes X\)
require finite Krein anti-self-adjointness and finite \(J_F\)-antireality,
so \(X\in i\mathcal M_F\). Multiplication by \(\gF\) then changes both
signs and sends this space bijectively to \(\mathcal M_F\).
The Weyl identity \(\chi_MP_+=\gF P_+\) proves the operator restriction.
\end{proof}

This correction concerns the reconstruction, conjugation and coefficient
rules just stated. It does not exclude other sesquilinear field
prescriptions or quantisations, and is not a claim that the QED
construction in \cite{BBB} is incorrect. We adopt the unrestricted Weyl
Grassmann bilinear; no equivalence of quantum theories is established.

'''+t[b:]
t=t.replace('Majorana--Weyl fermions); Dirac masses\nonly; no Majorana sector;', 'Majorana--Weyl real subspace); a Dirac-only finite menu, but the unrestricted\nWeyl Grassmann bilinear tested here vanishes; no Majorana sector;')
t=t.replace('both fermionic\nactions complete;', 'the unrestricted Weyl Grassmann bilinear retains all three quadratic\nfermion terms;')
t=t.replace('the dimensions and the equality of\nthe spans are computed (A.13).  (iii) A.13.',r'''the inverse is the same multiplication by \(\chim\).
(iii) The colour-singlet weak off-diagonal map is a complex
\(2\times2\) matrix; its adjoint and reality partners fix the other
blocks, leaving eight real parameters. The four \(\Gamma(d)\) and four
\(i\Gamma(d)\gF\) have the required signs and are linearly independent:
the Clifford grades of these two groups are one and nine. They therefore
span the bidoublet. Neutrality selects the diagonal weak entries in both
groups. Conjugation of \(i\) by \(\Jp\) explains why multiplying a vector
by \(i\) alone fails reality.''')
write('sec4_lorentzian.tex',t)

t=read('sec6_dirac.tex').replace('the real form of','the underlying real space of')
a=t.index('the sesquilinear\naction');b=t.index('\\subsection{Input}',a)
t=t[:a]+r'''the adopted action is the Grassmann bilinear on the unrestricted
positive-total-chirality field. Write
\(\widetilde\Psi=B_p\psi+B_a\zeta\), where \(B_a=C\bar B_p\) and the
particle and antiparticle coefficients \(\psi,\zeta\) are independent
Grassmann generators. In these coordinates set
\(\mathcal K=(B_p,B_a)^T C^\dagger\beta D(B_p,B_a)\). Then
\begin{equation}\label{eq:lagrangian}
S_F=\frac12\int\widetilde\Psi^T C^\dagger\beta D\widetilde\Psi
=\int\left(\psi^T\mathcal K_{pa}\zeta+
\frac12\psi^T\mathcal K_{pp}\psi+
\frac12\zeta^T\mathcal K_{aa}\zeta\right).
\end{equation}
The transpose of differential operators here includes integration by parts;
\(\mathcal K\) is formally antisymmetric, so the two off-diagonal terms
combine as shown. The off-diagonal block supplies the kinetic and Dirac
terms. Its particle kinetic metric is definite, up to the common action
sign, by Theorem~\ref{thm:physical}. For a neutral colour-singlet bidoublet,
its Dirac masses satisfy \(|m_\nu|=|m_u|\), \(|m_e|=|m_d|\).
The diagonal blocks supply the particle and antiparticle right-handed
Majorana pairings. In the particle block this is a nonzero multiple of
\(\tfrac12\nu_R^T\epsilon_2\nu_R\), with
\(\epsilon_2=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\).
The family coefficient must be symmetric.

No equality with \(\tfrac12(\Psi,D\Psi)\) after the substitution
\(\Psi=(1+J)\Psi_p\) is used: Theorem~\ref{thm:fermionic}(b) shows why the
earlier claimed equality fails with consistent coefficient statistics.
Equation~\eqref{eq:lagrangian} is a classical quadratic Grassmann action,
not a construction of the interacting quantum theory.

'''+t[b:]
write('sec6_dirac.tex',t)

t=read('sec1_intro.tex')
t=t.replace('finite space has exactly two ghost-free Lorentzian readings.', 'four candidate finite readings include exactly two with a definite particle\nkinetic metric. This criterion alone is not a proof of a ghost-free quantum theory.')
t=t.replace('structure forces the Connes--Chamseddine bimodule;', 'structure selects the Connes--Chamseddine bimodule or its conjugate among\nthe three displayed assignments;')
t=t.replace('in the \\(6,6\\) reading both', 'in the \\(6,6\\) reading both') if False else t
a=t.index('in the \((6,6)\) reading both');b=t.index('\\item (Section~\\ref{sec:sm})',a)
t=t[:a]+r'''in the \((6,6)\) reading the unrestricted Weyl Grassmann bilinear retains
kinetic, Dirac and right-handed Majorana terms. Its previously claimed
equivalence with the reconstructed sesquilinear action fails under a
consistent coefficient-statistics convention.
'''+t[b:]
t=t.replace('These are floating-point checks, with individual tolerances recorded there;\nthey do not turn sampled identities into analytic proofs.', 'Historical floating-point checks retain their recorded tolerances. The new\nblock, representation and action proofs have exact certificates in A.19;\nsampled identities elsewhere retain their stated limitations.')
write('sec1_intro.tex',t)
t=read('sec8_status.tex')
t=t.replace('the complete fermionic Lagrangian with\na \\(\\nu_R\\) Majorana mass','the complete quadratic Grassmann bilinear with\na \\(\\nu_R\\) Majorana mass')
t=t.replace('the complete fermionic Lagrangian with\na \(\nu_R\) Majorana mass','the quadratic Grassmann bilinear retaining kinetic, Dirac and\n\(\nu_R\) Majorana terms')
t=t.replace('reconstruction of \\cite{Finite} is reproduced numerically and explained by', 'reconstruction of \\cite{Finite} now has the explicit block proof of\nProposition~\\ref{prop:eq} and is related to the stabiliser by')
pos=t.index('\\subsection{Statements that could be false}')
t=t[:pos]+r'''Two earlier interpretations also fail exact tests. The linear first-order
Majorana fluctuation space contains rank-two matrices, so identifying it
as a rank-one slice or automatically imposing a composite scalar scenario
is unjustified. The reconstructed sesquilinear action does not retain
kinetic, Dirac and Majorana terms simultaneously in \((6,6)\) under the
commuting or Grassmann conventions tested here. The independent Weyl
Grassmann bilinear is the working prescription; equivalence of quantum
theories remains unproved. The composite running scenario below remains
an additional ansatz, not a consequence of the fluctuation dimensions.

'''+t[pos:]
write('sec8_status.tex',t)
t=read('sec7_spectral.tex').replace('With the derived Higgs content, the one-loop coefficients of the composite','With the additional composite restriction (not implied by the linear\nfluctuation calculation), the one-loop coefficients of the composite')
write('sec7_spectral.tex',t)
t=read('appA_numerics.tex')+r'''

\paragraph{A.19: exact core proofs and statistics correction.}
The follow-up scripts \texttt{core\_blocks\_II.py},
\texttt{core\_actions\_II.py} and \texttt{core\_exterior\_II.py}
use Python 3.12.14, NumPy 2.5.3 and SymPy 1.14.0, with exact rational
complex matrices after gamma construction. Order zero has residual zero
on all \(576\) complex basis pairs for each colour assignment; the
left/right counterexample has an entry of absolute value one.
Equalizer dimensions are \(40,24,13,24\). Raw fluctuation dimensions are
\(8+16=24\) and \(128\); projected real dimensions are \(24,72\), with
invariant sum \(80\). An explicit projected first-order Majorana block
has rank two, refuting the earlier rank-one-slice interpretation.
All four product-sign tables, kinetic inertias and all six infinitesimal
Lorentz-generator identities hold exactly. The positive-Weyl kinetic
matrix has rank \(64\); each allowed nonzero Majorana matrix has rank \(4\).
The reconstructed normal-term factors, in reading order
\((2,6),(6,6),(6,2),(2,2)\), are \(0,2,0,2\) for commuting coefficients
and \(2,0,2,0\) for Grassmann coefficients. Majorana cross terms vanish
for commuting coefficients and survive for Grassmann coefficients in
\((6,6),(6,2)\). A separate exterior-monomial expansion, with first jets
and integration by parts, confirms these factors. This supersedes the
earlier inference that both actions were complete; historical outputs
are retained. Exact bases, provenance, equalizer kernels, full action
matrices and exterior coefficients are saved with the new results.
The frozen protocol and scope are recorded in
\texttt{RESULTS\_2026-09-18\_core\_proofs\_II.md}.
'''
write('appA_numerics.tex',t)
print('Core II proofs and corrections integrated; pre-pass TeX/PDF preserved in',O)
