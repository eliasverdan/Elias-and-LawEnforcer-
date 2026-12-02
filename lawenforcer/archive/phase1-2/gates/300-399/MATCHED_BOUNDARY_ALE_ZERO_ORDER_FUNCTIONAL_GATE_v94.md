# Matched boundary/ALE zero-order functional gate

## Executive result

The requested construction can be pushed to a unique strongest ansatz using
only operators already present in the \(Y^{14}\) programme. It does not give
a positive full completion, but it produces a minimal obstruction theorem and
identifies the exact additional datum that would complete it.

There are two intrinsic boundary/ALE objects:

1. the conjugate Dirichlet-to-Neumann relative defect;
2. the affine-\(E_6\) Green kernel on the three pointed McKay tips.

The first is genuinely a normalized relative boundary functional. However,
the complete collar antiunitary already proved in the \(Y^{14}\) construction
implies

\[
 \widehat K_+=J\widehat K_-J^{-1},
 \qquad
 \widehat T:=\widehat K_+-J\widehat K_-J^{-1}=0.
\]

Hence its finite-packet relative determinant is one and its zero-order
Majorana defect vanishes. The variation

\[
 \dot Q[W]=P^*WP
\]

is nonzero only after a charged endomorphism \(W\) has been supplied. Since
\(W\mapsto\lambda W\) gives
\(\dot Q\mapsto\lambda\dot Q\), the DtN functional does not fix the missing
Majorana coefficient.

The second object is nonzero and completely canonical:

\[
 G_{\rm tip}
 =D I_3+O(C_{0L}+S_{12}),
 \qquad
 D=\frac{167}{288},
 \quad O=-\frac{25}{288}.
\]

Its three bilinear deck-charge projections are

\[
 G_0=
 \begin{pmatrix}D&0&0\\0&0&O\\0&O&0\end{pmatrix},
 \quad
 G_1=
 \begin{pmatrix}0&O&0\\O&0&0\\0&0&D\end{pmatrix},
 \quad
 G_2=
 \begin{pmatrix}0&0&O\\0&D&0\\O&0&0\end{pmatrix}.
\]

Thus one common kernel really does generate the three required texture
supports, including both arms of \(C_{0L}\), with one common normalization.
This is the positive part of the calculation.

But every \(G_s\) is a generalized permutation matrix with singular values

\[
 \{|D|,|O|,|O|\}.
\]

Consequently the strongest matched assignments

\[
 M_e\propto G_0,
 \qquad
 m_D\propto G_2,
 \qquad
 M_R\propto G_0+G_1+G_2=G_{\rm tip}
\]

give exact twofold charged-lepton and Dirac-neutrino degeneracies. The two
Dirac Gram operators commute. Although the seesaw with the full \(M_R\) does
not commute with the charged-lepton Gram, the degenerate charged pair leaves
a continuous \(U(2)\) diagonalization freedom, so the PMNS matrix is not
determined.

The full Green kernel has

\[
 \frac{z}{y-x}=1,
\]

whereas the direct solar target requires

\[
 r_\star=0.843318637444\ldots.
\]

The minimal pointed/Galois two-weight extension is

\[
 M_R(\alpha,\beta)
 =\alpha G_0+\beta(G_1+G_2).
\]

Writing \(t=\beta/\alpha\), its bridge ratio is

\[
 r(t)=\frac{tO}{tD+O-D}.
\]

The target would require

\[
 \boxed{
 t=t_\star
 =\frac{r_\star(D-O)}{r_\star D-O}
 =0.976379819303\ldots .}
\]

Nothing in the DtN operator, the Green kernel, pointing, or Galois reality
selects \(t_\star\). All real \(t\) preserve the stated symmetries.

The precise remaining datum is therefore not another generation matrix. It
is a canonically normalized gauge-equivariant cubic boundary vertex together
with a nonzero stationary charged profile. Those data must determine
\(t_\star\) and lift the common-kernel singular-value degeneracy.

The symbolic audit is
scripts/307_matched_boundary_ale_zero_order_functional.py (49/49 PASS).

## 1. Candidate boundary functional

Let \(\mathcal E_\Phi\) be a boundary coefficient bundle carrying the charged
pointed-McKay profile, and let \(\mathcal H_{X,L/R}\) denote the boundary
fermion packets for species \(X\). The minimal functional capable of
producing masses has the form

\[
 \begin{aligned}
 \mathcal S_\partial[\Phi,\Psi]
 ={}&\frac12\langle\Phi,\mathcal N_\Phi\Phi\rangle
      +V_{\partial,\ge3}(\Phi)\\
 &+\sum_{X=e,\nu,u,d}
   \langle\Psi_{X,L},\mathcal V_X(\Phi)\Psi_{X,R}\rangle\\
 &+\frac12\langle J\Psi_{\nu,R},
                  \mathcal V_R(\Phi)\Psi_{\nu,R}\rangle
   +\text{h.c.}
 \end{aligned}
\]

Here \(\mathcal N_\Phi\) is the boundary Hessian, naturally a DtN/Schur
operator, while \(\mathcal V_X\) are zero-order gauge-equivariant cubic
vertices. A stationary profile \(\Phi_\star\) gives

\[
 M_X=\mathcal V_X(\Phi_\star),
 \qquad
 M_R=\mathcal V_R(\Phi_\star).
\]

This separates two objects that were previously at risk of being conflated.
The DtN map supplies quadratic propagation or a Hessian. It is not itself the
cubic fermion vertex.

### Source-free quadratic obstruction

On the three affine-\(E_6\) tips, \(G_{\rm tip}>0\), so its inverse is a
positive quadratic kernel. With no source and no derived destabilizing
interaction,

\[
 \mathcal S_{\partial,2}(\Phi)
 =\frac12\langle\Phi,G_{\rm tip}^{-1}\Phi\rangle
\]

has the unique stationary point \(\Phi_\star=0\). In particular the canonical
direction \(\Phi_{\rm nt}\propto(0,1,1)\) is not a stationary solution merely
because it is representation-theoretically distinguished. Pointing selects
its direction if activated; it does not activate it.

## 2. Why the relative DtN route vanishes

Let \(E\) project onto the finite crossing packet and let
\(\widehat K_\pm\) be the packet Schur complements of the two conjugate collar
operators. The natural dimensionless relative functional is

\[
 \mathcal D_E
 =\det_F(\widehat K_+\widehat K_-^{-1})
 =\det_F(1+\widehat K_-^{-1}\widehat T).
\]

The complete post-GHP collar intertwiner gives \(JQ_-J^{-1}=Q_+\), including
the boundary trace, normal convention and lower-order symbol. Therefore

\[
 \widehat T=0,
 \qquad
 \mathcal D_E=1.
\]

This is stronger than saying that no coefficient has yet been evaluated: the
intrinsic conjugate relative defect is exactly absent.

For a deformation \(W\), Green's identity gives

\[
 \dot Q[W]=P^*WP.
\]

Taking \(W=\lambda C_{0L}\) preserves the pointed/Galois support for every
real \(\lambda\), while

\[
 \dot Q[\lambda C_{0L}]
 =\lambda\dot Q[C_{0L}].
\]

Thus this route relocates the unknown coefficient into \(W\); it does not
derive it.

## 3. The matched affine-\(E_6\) ansatz

Define the bilinear charge projectors

\[
 \Pi_s^{\rm bil}(M)
 =\frac13\sum_{k=0}^2
  \omega^{-sk}(U^k)^TMU^k.
\]

Applying them to \(G_{\rm tip}\) gives exactly \(G_0,G_1,G_2\) displayed
above and

\[
 G_{\rm tip}=G_0+G_1+G_2.
\]

Galois exchanges \(G_1\leftrightarrow G_2\). Their sum contains
\(O C_{0L}\) with no orientation choice. Hence the affine-\(E_6\) kernel and
the pointed-McKay bridge are compatible at the support level.

Using the declared generation-charge rules gives

\[
 M_e=y_eG_0,
 \qquad
 m_D=y_\nu G_2.
\]

If all Majorana charge sectors are activated with the same kernel
normalization,

\[
 M_R=y_R(G_0+G_1+G_2)=y_RG_{\rm tip}.
\]

The overall \(y_e,y_\nu,y_R\) do not repair the internal singular-value
degeneracies. Explicitly,

\[
 M_eM_e^*
 =|y_e|^2\operatorname{diag}(D^2,O^2,O^2),
\]

up to ordering, and similarly for \(m_Dm_D^*\). Therefore this common kernel
cannot reproduce three nondegenerate charged-lepton masses.

The degeneracy also means that the charged-pair part of a diagonalizer can be
postcomposed with any \(V_2\in U(2)\). The physical matrix
\(U_{\rm PMNS}=U_e^*U_\nu\) consequently remains continuously ambiguous.

## 4. Propagator-to-mass obstruction

The Green kernel is the inverse of a quadratic ALE operator. Exchange through
it has Schur-complement form

\[
 M_X^{\rm eff}
 =-V_{X,L}^*G_{\rm tip}V_{X,R}.
\]

The maps \(V_{X,L/R}\) are cubic boundary vertices. They are not determined
by \(G_{\rm tip}\). Indeed

\[
 V_{X,L}\mapsto aV_{X,L},
 \qquad
 V_{X,R}\mapsto bV_{X,R}
\]

leaves the ALE geometry and its Green kernel unchanged but sends

\[
 M_X^{\rm eff}\mapsto\bar a b\,M_X^{\rm eff}.
\]

Species-dependent vertex maps are needed for noncommuting flavour operators.
Universal vertices return common functions of the same kernel and hence
commuting Hermitian operators. The required species dependence cannot be
inferred from the propagator alone.

## 5. Dependence on the Wilson texture

There is an important scope fork. The assignments \(M_e\propto G_0\) and
\(m_D\propto G_2\) use the previously declared species-dependent gauge-charge
offsets. Those offsets belong to the Wilson/instanton texture calculation.
Therefore:

- if they are used, the matched construction is a synthesis with the Wilson
  texture, not an independent non-Wilson breaking mechanism;
- if the spectral-algebra/Majorana route is required to be independent of
  the Wilson line, the pointed generation module alone does not select
  different \(s\)-sectors for \(e,\nu,u,d\), and the universal-kernel
  commutativity obstruction applies immediately.

The pointed-McKay result remains independent: it selects the allowed
\(C_{0L}\) direction. The attempted simultaneous \(M_R,m_D,M_e\) numerical
construction does not remain independent once species-specific charge masks
are imported.

## 6. Minimal completion theorem

A positive completion now requires construction of the following objects from
the full \(Y^{14}\) geometry:

1. a boundary coefficient field \(\Phi\) in the pointed charged module;
2. a canonically normalized quadratic operator \(\mathcal N_\Phi\);
3. gauge-equivariant cubic vertices
   \(\mathcal V_e,\mathcal V_\nu,\mathcal V_R\), including their relative
   normalization;
4. a derived boundary effective potential or source with a nonzero global
   stationary point \(\Phi_\star\);
5. an evaluation proving \(\beta/\alpha=t_\star\), or deriving a different
   physical PMNS result directly;
6. at least one additional species-dependent tensor that removes the exact
   \(|O|,|O|\) Dirac singular-value degeneracy.

Items 3 and 4 are logically prior to fitting \(t_\star\). Without them,
declaring the Green matrix to be a mass matrix is a new finite-operator
postulate.

## 7. Strongest theorem now justified

### Matched-kernel obstruction theorem

Assume the regular pointed \(T^*/Q_8\) coefficient module and use only:

- the exactly conjugate \(Y^{14}\) collar DtN operators;
- the affine-\(E_6\) Cartan Green kernel;
- pointed/Galois symmetry;
- the existing bilinear deck-charge projectors;
- one common kernel normalization, with no new cubic vertex tensor.

Then:

1. the conjugate relative DtN Majorana functional is identically zero;
2. the Green-kernel projections generate the correct support patterns;
3. both arms of \(C_{0L}\) occur with equal nonzero coefficient \(O\);
4. every projected Dirac matrix has singular values
   \(\{|D|,|O|,|O|\}\);
5. the common \(M_R\) bridge ratio is \(1\), not \(r_\star\);
6. a fitted ratio requires the new weight
   \(t_\star=0.976379819303\ldots\);
7. the charged-lepton degeneracy leaves the PMNS matrix nonunique.

Therefore these existing data do not define the requested matched zero-order
mass functional. They uniquely identify the missing structure as a
normalized cubic boundary vertex plus a dynamically activated charged
profile, rather than another choice of Majorana direction.

## 8. Adjudication

- **Positive:** one affine-\(E_6\) kernel produces all three charge supports.
- **Positive:** the charged pair automatically supplies the canonical
  pointed bridge \(C_{0L}\).
- **Negative:** the intrinsic conjugate DtN relative functional vanishes.
- **Negative:** the common-kernel Dirac spectra are exactly twofold
  degenerate.
- **Negative:** the common Majorana bridge ratio is \(1\), not the target.
- **Open:** normalized cubic vertices and their species dependence.
- **Open:** a nonzero global stationary charged profile.

The attempt therefore sharpens, but does not close, the full spectral-triple
flavour programme.

## 9. Existence follow-up: the missing pair is absent

SC308 tests whether the two objects isolated above are already hidden in the
transferred Pati--Salam calculus.  The answer is negative for two independent
reasons.

First, for a right-handed fermion in \(R_R=(2_R,1_L,4)\), neither
\(R_R\otimes R_R\otimes(2_R,1_L,4)\) nor its conjugate-\(4\) variant contains
a Pati--Salam singlet.  In particular \(2\otimes2\otimes2\) has no
\(SU(2)\) singlet.  The first allowed Majorana carrier is instead

\[
 \operatorname{Sym}^2(2,4)=(3,10)\oplus(1,6).
\]

On the Standard-Model-first-order seed used in the transfer this carrier is
the composite \(H\sim(k^R)^*\Delta\Delta\).  Hence the interaction contains
two fermions and two Delta fields; it is not the requested elementary cubic
boundary vertex.  A generic initial finite Dirac operator can make the
\((3,10)\oplus(1,6)\) carrier fundamental, but that is additional finite
Dirac data rather than a consequence of the present boundary/ALE geometry.

Second, the gauge-safe three-generation representation factorizes as
\(\pi_F\otimes I_3\).  If
\(D_X=D_X^{(1)}\otimes M_X\), every represented one-form has the form

\[
 (a_0\otimes I_3)[D_X,a_1\otimes I_3]
 =a_0[D_X^{(1)},a_1]\otimes M_X.
\]

Inner fluctuation therefore changes the gauge scalar while preserving the
input generation-matrix direction.  There is no dynamical
\(C_{0L}\)-valued generation field whose vacuum could supply the desired
charged profile.

There are nonzero Delta stationary points of the compact potential at \(S=0\):
rank one and equal-rank-two representatives obey \(w^4=\mu/\kappa^2\).
Both have \(\ker X\ne0\).  Along an \(S\)-variation supported in that kernel,

\[
 \Delta P=-2\mu\epsilon^2+\epsilon^4,
 \qquad \lambda_{\rm Hess}=-4\mu<0.
\]

Thus these profiles are full-field saddles, while the reachable
one-generation global minimum has Delta equal to zero.  The boxed completion
``normalized cubic boundary vertex + dynamically nonzero charged profile''
does not exist in the current \(Y^{14}\) branch.  This is audited by
the SC308 script.

## 10. Boundary-EFT positive completion

The absence in SC308 concerns the bare finite inner-fluctuation and
Pati--Salam scalar branches. It does not prevent a genuine collective field
in the matched boundary EFT.

The nontrivial pointed coefficient ideal is

\[
 I_{\rm nt}=\mathbb C e_1\oplus\mathbb C e_2.
\]

Its Galois-real fixed part is the unique line

\[
 \mathcal L_{\rm nt}=\mathbb R(0,1,1).
\]

A local section \(\Phi_{\rm gen}(x)=\phi(x)(0,1,1)\) is therefore the
minimal gauge-neutral boundary generation field. With
\(K_{\rm tip}=G_{\rm tip}^{-1}\),

\[
 (0,1,1)K_{\rm tip}(0,1,1)^T=\frac{167}{39}.
\]

The normalized pointed vector is
\(\widehat v_{\rm nt}=\sqrt{39/167}(0,1,1)\). Since the canonical
intertwiner \(F\) obeys \(F^*F=2I\), the normalized cubic tensor is

\[
 T_{0L}=\frac{F(\widehat v_{\rm nt})}{\sqrt2}
 =\sqrt{\frac{39}{334}}\,C_{0L},
 \qquad
 \operatorname{tr}(T_{0L}^\dagger T_{0L})=\frac{78}{167}.
\]

If the ALE exchange operator

\[
 -\frac{g_\partial^2}{2M_\partial^2}j^TG_{\rm tip}j
\]

is present, it is exactly Hubbard--Stratonovich equivalent to a local
\(\Phi_{\rm gen}\) field with Gaussian Hessian \(M_\partial^2K_{\rm tip}\)
and linear vertex \(-g_\partial\Phi^Tj\). A fermion derivative expansion
generates a positive kinetic term. In the quartic Wilsonian truncation the
domain

\[
 \lambda_R>0,
 \qquad
 \frac{m_0^2}{\Lambda^2}
 <\frac{y_R^2}{8\pi^2}\frac{78}{167}
\]

has stable nonzero global minima and generates

\[
 M_R^{\rm bridge}
 =y_R\sqrt{\frac{39}{334}}\langle\rho\rangle C_{0L}.
\]

Thus the field, its line, and its normalized tensor geometry are derived, and
a nonempty dynamical domain exists. What remains unclosed is ultraviolet
matching: the present bare \(Y^{14}\) data do not compute
\(g_\partial/M_\partial\), \(m_0^2\), \(\lambda_R\), or \(y_R\), and hence do
not prove that the physical matching is supercritical. A neutral diagonal
field/coupling is also still required to predict \(\beta/\alpha\), and
species-dependent Dirac vertices are required to lift the SC307 degeneracy.
See BOUNDARY_EFT_GENERATION_FIELD_DERIVATION_v94.md and SC309.

## 11. Microscopic matching closure

SC310 computes the matching relations rather than leaving the SC309
coefficients as four unrelated parameters. If a nonzero ALE-exchange
operator is supplied, canonical localization gives

\[
 m_{0,\mathrm{tree}}^2=M_\partial^2,
 \qquad
 y_R=g_\partial,
 \qquad
 G_4=\frac{g_\partial^2}{M_\partial^2},
 \qquad
 \lambda_{R,\mathrm{tree}}=0.
\]

The exact fermion determinant becomes supercritical only when

\[
 G_4\Lambda^2
 >
 4\pi^2\frac{167}{39}
 =
 169.048608716095\ldots .
\]

In the strict minimal matching channel, exact collar conjugation and the
absence of a bare Majorana source vertex instead give

\[
 G_4^{\rm bare}=0,
 \qquad y_R^{\rm bare}=0.
\]

The collective field then decouples. Even assigning the generous universal
benchmark \(G_4=1/(M_{\rm Pl}^{\rm red})^2\) gives
\(G_4M_X^2=1.78927\times10^{-5}\), a strength deficit of
\(9.4479\times10^6\).

The neutral charge-zero sector is two-dimensional,
\(\operatorname{span}\{E_{00},E_{12}+E_{21}\}\), and its two reduced
coefficients remain independent. Common-kernel, unit-Frobenius, and
equal-canonical-line normalizations give respectively

\[
 \frac{\beta}{\alpha}
 =
 1,\quad \frac1{\sqrt2},\quad\sqrt{\frac{71}{167}},
\]

none of which equals \(0.976379819303\ldots\). Finally, two independent
Dirac tensors with nonproportional species coefficients can lift the
degeneracy and give a nonzero Hermitian commutator, but those coefficients
are not selected by the present geometry.

The minimal microscopic route is therefore closed negatively. SC309 is a
consistent conditional EFT extension; activating it requires an additional
strong boundary interaction or a new geometric source. See
BOUNDARY_EFT_MICROSCOPIC_MATCHING_NO_GO_v94.md and SC310.
