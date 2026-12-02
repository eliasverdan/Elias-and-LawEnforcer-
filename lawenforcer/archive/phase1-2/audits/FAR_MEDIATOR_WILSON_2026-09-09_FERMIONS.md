# Physical far mediators on a transparent core

9 September 2026. Analytic supplement for the far-boundary mediator successor. The core is the actual common-origin transparent interval, including any finite central connector. There are no old free junction kinetic constants, no independently chosen seam bridge, and no primitive Wilson-angle potential. This note derives the complete mediator characteristic before taking an angular ratio. It performs no numerical vacuum scan.

**Result.** A physical vectorlike mediator attached to each of the two selected long-far sources of an internal plus/minus pair produces positive loads
\[
 z_\pm(p)=\frac{p\,\sigma_\pm}{p^2+M_\pm^2},
 \qquad \sigma_\pm=|\mu_\pm|^2,\qquad M_\pm>0.
\]
For the transparent core transfer
\[
 {\cal T}=\begin{pmatrix}a&b\\c&d\end{pmatrix},
 \qquad ad-bc=1,
\]
the reduced angular characteristic is
\[
 D(p,x)=(b+z_-d)(c+z_+a)+(1-z_-z_+)x,
 \qquad x=\sin^2(\theta/2).                            \tag{1}
\]
The full heavy cap is \((p^2+M_-^2)(p^2+M_+^2)\), and must be restored for poles and absolute characteristics.

The negative slope band requires sufficiently strong mediator mixing. For equal mediator masses and strengths, the fermion endpoint energies cross exactly once as the common strength increases. At that crossing strict convexity forces a unique interior fermion minimum. A sufficiently suppressed actual gauge contribution then permits an open region of stable interior angular vacua. Homogeneous gauge weights retain the preceding global obstruction. A mediator tower derived from a free geometric collar also retains the aligned sign; its residues cannot be treated as arbitrary strong mixing.

## 1. Physical fields, local action and boundary domain

At the long-far endpoint the physical source is left chiral on \(P_+\) and right chiral on \(P_-\). For each selected source introduce one four-dimensional vectorlike Dirac field \(\chi_\pm\) in the same representation of the actual residual far group. Give it a positive canonical kinetic norm and Dirac mass \(M_\pm>0\). Couple locally with the Hermitian mixing
\[
 \mu_+\bar\chi_{+,R}\Psi_{+,L}
 +\mu_-\bar\chi_{-,L}\Psi_{-,R}
 +\text{Hermitian conjugate}.                         \tag{2}
\]
Phases can be moved into the individual mediator fields; the determinant below depends on \(\sigma_\pm=|\mu_\pm|^2\). No Majorana term is introduced. Such a term, where representations permit it, would define another model.

These are physical positive-norm fields at the far endpoint. The extended Hilbert space contains their canonical norms in addition to the bulk norm. Varying the local action supplies the bulk natural boundary row coupled to the appropriate mediator component and the mediator equation coupled to the selected bulk trace. This preserves the normal Green identity: substituting the natural row into the bulk source/complementary-trace boundary form cancels the mixing contribution from the mediator equation. The Dirac mass matrix is Hermitian.

The domain is consequently the coupled bulk-plus-boundary domain, not a spectral-dependent boundary condition regarded as a stand-alone operator. Its adjoint has the same domain: compactly supported bulk tests first give the usual bulk regularity, and independent variations of the selected source traces and finite mediator coordinates then impose the same natural boundary row and mediator coupling on an adjoint vector. The original fixed short-far complementary conditions are retained. Eliminating the mediator is permissible for a Euclidean determinant at \(p>0\), where its finite block is invertible; it does not remove its Hilbert-space states.

One internal pair has two selected sources, hence two vectorlike mediator Dirac fields. With three families and eight internal pairs per family there are 48 new internal-component Dirac fields, organized as three copies of the six residual-group multiplets \(Q,L,U,D,E,N\). This is not an extra unconstrained mirror or Nambu duplication. It is the field content specified by (2). Equality of masses and mixing across inequivalent far representations is an additional common-parameter choice; the residual gauge group alone does not enforce it.

## 2. Elimination and physical polarization signs

Use the same common oriented core coordinate as in the [common-origin fermion note](COMMON_ORIGIN_WILSON_2026-09-09_FERMIONS.md), and set \(v_R=i\Psi_R\). Projecting the free mediator inverse onto the two chiral factors in (2) kills its scalar numerator and retains its momentum numerator. Its exact positive induced kinetic coefficient is
\[
 K_\pm(p^2)=\frac{\sigma_\pm}{h_\pm(p)},\qquad
 h_\pm(p)=p^2+M_\pm^2>0.                              \tag{3}
\]
Thus the physical long-far equations after elimination are
\[
 L_-+z_-v_-=0,\qquad v_++z_+L_+=0,\qquad z_\pm=pK_\pm.
                                                               \tag{4}
\]
The minus label denotes the source \(v_-\); its complementary trace is \(L_-\). The plus label denotes the source \(L_+\); its complementary trace is \(v_+\). This labeling prevents confusing source chirality with the complementary row carrying its load.

There is a useful real Euclidean block representation of the uneliminated equations. After fixed row and variable phases, each mediator has
\[
 H_\pm(p)=\begin{pmatrix}p&M_\pm\\M_\pm&-p\end{pmatrix},
 \qquad H_\pm^2=h_\pm I,\qquad\det H_\pm=-h_\pm.
\]
If s is its selected source and f its complementary trace, its equations can be written
\[
 f+\mu\xi=0,\qquad
 H\begin{pmatrix}\xi\\\eta\end{pmatrix}
      -\mu s\begin{pmatrix}1\\0\end{pmatrix}=0.         \tag{5}
\]
For real nonnegative \(\mu\), this gives
\(\xi=\mu p\,s/h\), precisely \(f+z s=0\).
These fixed phase choices affect only an overall characteristic sign, not (4), the heavy poles or angular ratios.

## 3. Complete endpoint determinant and heavy caps

At the short far end write
\[
 L(0)=Ue_+,\qquad v_R(0)=Ve_-.
\]
Transport through the complete scalar core gives
\[
 L=aUe_++bVe_-,\qquad v_R=cUe_++dVe_-.
\]
Let \(s_\theta=\sin(\theta/2)\), \(c_\theta=\cos(\theta/2)\), and use the rotated plus/minus basis of the preceding note. Equations (4) give
\[
 {\cal M}_{\rm red}=
 \begin{pmatrix}
  -s_\theta(a+z_-c)&c_\theta(b+z_-d)\\
  c_\theta(c+z_+a)&s_\theta(d+z_+b)
 \end{pmatrix}.                                      \tag{6}
\]
Put
\[
 A=(b+z_-d)(c+z_+a),\qquad
 B=(a+z_-c)(d+z_+b).
\]
Then
\[
 \det{\cal M}_{\rm red}=-[(1-x)A+xB],\qquad
 B-A=(ad-bc)(1-z_-z_+)=1-z_-z_+.                      \tag{7}
\]
Both A and B are positive at every \(p>0\); a negative angular slope is not a Euclidean zero or negative-norm state.

For explicit verification, the full six-amplitude matching system has variables
\((U,V,\xi_-,\eta_-,\xi_+,\eta_+)\) and matrix
\[
 {\cal M}_{\rm full}=
 \begin{pmatrix}
 -s_\theta a&c_\theta b&\mu_-&0&0&0\\
 c_\theta c&s_\theta d&0&0&\mu_+&0\\
 \mu_-s_\theta c&-\mu_-c_\theta d&p&M_-&0&0\\
 0&0&M_-&-p&0&0\\
 -\mu_+c_\theta a&-\mu_+s_\theta b&0&0&p&M_+\\
 0&0&0&0&M_+&-p
 \end{pmatrix}.                                      \tag{8}
\]
Its Schur determinant is
\[
 \det{\cal M}_{\rm full}
 =h_-h_+\det{\cal M}_{\rm red}.
\]
With the fixed sign chosen positive, the full characteristic is therefore
\[
 \begin{split}
 {\cal D}_{\rm full}(p,x)
 ={}&(b h_-+p\sigma_-d)(c h_++p\sigma_+a)\\
    &+[h_-h_+-p^2\sigma_-\sigma_+]x.                  \tag{9}
 \end{split}
\]
This expression has no mediator denominators. It is polynomial in the displayed loads and heavy factors, multiplying the entire core transfer entries. It is the characteristic to use at the bare timelike mediator caps \(h_\pm(im)=0\); dividing by those caps there can lose or invent roots.

At zero mixing, (9) is
\[
 {\cal D}_{\rm full}=h_-h_+(bc+x),
\]
so both free mediator Dirac poles are present. At nonzero mixing those poles generally move through hybridization; the bare cap roots need not remain roots of (9). The 6 by 6 matrix is available when any cap or special pole degeneracy requires direct examination.

For an angular ratio at fixed physical input, \(h_-h_+\) is positive and angle independent, so
\[
 \frac{{\cal D}_{\rm full}(p,x)}
      {{\cal D}_{\rm full}(p,x_r)}
 =\frac{A+(1-z_-z_+)x}{A+(1-z_-z_+)x_r}.              \tag{10}
\]
Canceling this cap in (10) does not delete the additional physical states from the full spectrum.

## 4. Zero modes and determinant multiplicity

Assume finite positive \(M_\pm\). Then \(z_\pm=O(p)\). At \(p=0\) the mediator blocks are invertible and their finite coordinates are fixed by the bulk source; they provide no independent zero-mode amplitudes.

For a scalar core mass profile, write
\[
 a(0)=e^{\mathcal A},\quad d(0)=e^{-\mathcal A},\quad
 b=p e^{\mathcal A}I_-+O(p^3),\quad
 c=p e^{-\mathcal A}I_++O(p^3),
\]
with the positive \(I_\pm\) defined in the common-origin note. Equation (1) has
\[
 D(p,x)=x+p^2 C_0+O(p^2x)+O(p^4),\qquad C_0>0.
\]
At alignment there are exactly the two inherited opposite-chirality zero amplitudes per internal pair, dressed by their finite mediator components. For every \(x>0\), including x=1, the zero-momentum characteristic is nonzero. There are no extra massless mediator mirrors for \(M_\pm>0\).

The two aligned chiral amplitudes generally carry different residual-group representations. They supply one Dirac pair's worth of determinant degrees of freedom; their aligned gauge content remains chiral. This counting language does not assert a gauge-invariant Dirac mass between them.

For each internal pair, the ordinary physical Pauli-spin counting gives
\[
 V_{\rm pair}(x)-V_{\rm pair}(x_r)
 =-\frac1{4\pi^2}\int_0^\infty dp\,p^3
                \log\frac{D(p,x)}{D(p,x_r)}.          \tag{11}
\]
For common family/support parameters there are 24 copies. The extra mediator factors in (9) encode the two additional Dirac fields per pair. They do not multiply (11) by another 2 or add 48 copies of the same angular logarithm. Their hybridized angular dependence is already inside D.

## 5. Exact competing-band criterion

The angular slope is negative precisely where \(z_-z_+>1\). If either selected chirality has no mediator mixing, this cannot occur: one-sided loading leaves the slope equal to one.

For equal \(M_\pm=M_B>0\) and \(\sigma_\pm=\sigma\),
\[
 z(p)=\frac{\sigma p}{p^2+M_B^2},\qquad
 \max_p z=\frac{\sigma}{2M_B}.
\]
A negative band exists exactly when
\[
 \gamma=\sigma/M_B>2.
\]
Its endpoints are
\[
 p_\pm=\frac{\sigma\pm\sqrt{\sigma^2-4M_B^2}}2,
 \qquad p_-p_+=M_B^2,                                 \tag{12}
\]
and \(1-z^2<0\) only for \(p_-<p<p_+\). Both the deep infrared and the ultraviolet retain the positive slope.

For unequal masses and strengths, such a band exists exactly when
\[
 \sigma_-\sigma_+>(M_-+M_+)^2.                        \tag{13}
\]
This follows by requiring the quadratic in \(p^2\),
\[
 p^4+(M_-^2+M_+^2-\sigma_-\sigma_+)p^2+M_-^2M_+^2,
\]
to be negative for a positive argument. A competing band removes the all-momentum monotonicity theorem; it does not by itself prove a broken vacuum.

## 6. A unique fermion endpoint-energy crossing

Fix any positive common mediator mass \(M_B\), a scalar transparent core, and equal strength \(\sigma\) on the two sources. Set
\[
 P=bc>0,\quad Q=ad=P+1,\quad C=ab+cd>0.
\]
Then
\[
 A=P+Cz+Qz^2,\qquad B=Q+Cz+Pz^2,\qquad R=B/A,
\]
and direct differentiation gives
\[
 \frac{\partial R}{\partial z}
 =-\frac{C(1+z^2)+2z(P+Q)}{A^2}<0.                    \tag{14}
\]
As \(\sigma\) increases from zero to infinity, z increases at every fixed \(p>0\), and
\[
 R(p;0)=\frac{ad}{bc},\qquad
 R(p;\infty)=\frac{bc}{ad}=R(p;0)^{-1}.               \tag{15}
\]
The infinite limit is used only to prove existence at finite strength; it is not an admitted infinite-coupling domain.

The common-origin transfer bound \(bc\ge\sinh^2(p\mathcal L)\) implies
\[
 \tanh^2(p\mathcal L)\le R(p;\sigma)
                       \le\coth^2(p\mathcal L).       \tag{16}
\]
Therefore the endpoint integral
\[
 I(\sigma)=\int_0^\infty dp\,p^3\log R(p;\sigma)
\]
is continuous and strictly decreasing, by dominated convergence and strict pointwise ordering. Its limit at infinity is the negative of its positive value at zero. It has exactly one finite zero \(\sigma_*\). Since \(z\le1\) everywhere at \(\sigma\le2M_B\), the zero satisfies
\[
 \sigma_*>2M_B.                                       \tag{17}
\]
No numerical value of \(\sigma_*\) or its dependence on \(M_B\mathcal L\) is assigned here.

At this unique crossing the full fermion endpoint energies are equal. The fermion energy is strictly convex in \(0<x<1\):
\[
 V_F''(x)=\frac6{\pi^2}\int_0^\infty dp\,p^3
          \frac{(R-1)^2}{(1-x+xR)^2}>0.               \tag{18}
\]
The ratio cannot be identically one in momentum for a finite constant mediator mass and strength. Strict logarithmic concavity thus puts every interior fermion energy below its endpoint chord, and there is a unique nondegenerate interior fermion minimum. Its endpoint x derivatives obey \(V_F'(0)<0<V_F'(1)\). This minimum need not lie at x=1/2; the equality in the integrated endpoint energies is not an exact reflection symmetry of each momentum mode.

If a family of actual gauge operators has equal endpoint energies and its angular contribution tends to zero uniformly with its first derivative, and with its second derivative on closed interior intervals, this interior minimum persists for sufficiently small finite gauge contribution. The endpoint derivatives retain their signs and the interior curvature remains positive. Continuity then gives an open successful region in mediator and gauge parameters. This is an analytic existence mechanism, conditional on suppressing the gauge contribution of the actual finite-connector domain. It does not authorize substituting an unrelated old gauge determinant or predict that any specified finite numerical grid contains a successful point.

## 7. Homogeneous gauge weights still forbid an interior global minimum

The endpoint-ratio bound is more general than equal mediator loads. For arbitrary positive \(z_\pm\),
\[
 A=P+C_{\rm mix}+uQ,\quad
 B=Q+C_{\rm mix}+uP,
\]
where \(C_{\rm mix}=z_+ab+z_-cd\ge0\) and \(u=z_-z_+\ge0\).
The ratio is consequently between \(Q/P\) and \(P/Q\). Thus (16) still holds pair by pair with unequal positive mediator data, or with positive multi-mediator kinetic loads.

Suppose the homogeneous minimal gauge operator has the same propagation length T as the massless reference core, so that
\[
 F_W=\frac1{2\sinh^2(pT)},\qquad
 F_Z=\frac4{5\sinh^2(pT)},\qquad bc\ge\sinh^2(pT).
\]
This includes the unit-speed transparent core and its finite connector, with uniform gauge weights and the standard invariant-form normalization. Arbitrary scalar mass profiles do not weaken the bound.

The exact 24-copy Jensen argument of section 7 of the [protected-vacuum fermion note](PROTECTED_PARENT_VACUUM_2026-09-09_FERMIONS.md) then applies unchanged:
\[
 V(x)-[(1-x)V(0)+xV(1)]
 >\frac{6869}{122880\pi^2T^4}x(1-x),
 \qquad0<x<1.                                        \tag{19}
\]
The mediator caps are angle independent, and (11) already includes their full hybridized determinant. There is no missing multiplicity that defeats this bound merely because extra physical heavy fields were introduced.

Accordingly homogeneous gauge weights still allow only endpoint global minima throughout this family. A differing gauge optical length, nonminimal gauge operator or nonuniform gauge-weight profile requires its own comparison; no equality of unrelated length scales is assumed.

## 8. A genuine geometric mediator tower stays below the threshold

For a free source-preserving collar of length \(\delta>0\), the exact induced coefficient is
\[
 K_{\rm collar}(p^2)=\frac{\tanh(p\delta)}p
 =\sum_{n=0}^\infty
       \frac{2/\delta}{p^2+M_n^2},\qquad
 M_n=\frac{(2n+1)\pi}{2\delta}.                        \tag{20}
\]
One derivation is the endpoint Green function of the scalar operator
\(-\partial_y^2+p^2\) with a Neumann endpoint at y=0 and a Dirichlet endpoint at y=\(\delta\). Its normalized modes are
\(\sqrt{2/\delta}\cos(M_ny)\), giving residues \(2/\delta\), while solving the same Green problem directly gives \(\tanh(p\delta)/p\). This is the same complete collar response already obtained from physical Dirac transfer.

Interpreted as a tower of physical mediator poles, its residues obey
\[
 \sigma_n=2/\delta,\qquad
 \gamma_n=\frac{\sigma_n}{M_n}
          =\frac4{(2n+1)\pi}<2.                      \tag{21}
\]
More strongly, the complete positive sum satisfies
\(pK_{\rm collar}=\tanh(p\delta)<1\) for every finite \(p>0\). Every finite partial sum is still smaller. Loading both selected sources with such source-preserving collar responses therefore keeps \(1-z_-z_+>0\), even when the two collar lengths differ.

Thus simply naming a geometric collar mode a heavy mediator does not produce the independently strong \(\gamma>2\) regime. Changing its residue independently of the full geometric transfer changes the construction. A new local interaction could do so, but its physical origin and coefficient restriction must then be stated and tested.

## 9. What has and has not been established

The local far-mediator extension has a full positive Euclidean determinant, explicit heavy caps, a competing-band criterion, a unique fermion endpoint-energy balance, and an analytic interior-vacuum existence mechanism when the actual gauge barrier can be suppressed. The homogeneous-gauge obstruction and the source-preserving geometric-collar obstruction remain.

The balance strength and a successful open region are still action inputs until a further physical restriction derives them. No numerical vacuum, observed mass, gauge coupling, quantum protection or unavoidable cross-sector observable relation is claimed here.
