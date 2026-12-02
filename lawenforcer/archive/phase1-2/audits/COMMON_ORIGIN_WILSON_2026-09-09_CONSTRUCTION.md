# A local common-origin parent with resolved collars and connectors

9 September 2026. A new construction, with its [validation registration](COMMON_ORIGIN_WILSON_2026-09-09_REGISTRATION.md) and [connector addendum](COMMON_ORIGIN_WILSON_2026-09-09_CONNECTOR_REGISTRATION.md). The previous protected hard-weld action is preserved. The new parent replaces its independent fermion seam action with propagation through the same local geometry that supplies the gauge metric.

## 1. Actual local action and declared assumptions

Take a connected interval with coordinate z, times four-dimensional flat spacetime, and a smooth conformally flat metric

\[
 ds^2=a(z)^2(\eta_{\mu\nu}dx^\mu dx^\nu+dz^2),\qquad a(z)>0.
\]

On this fixed background use H=[SU(4) x Spin(5)]/diag Z2 gauge fields and three ordinary complex Dirac copies of R=(4,4). The minimally coupled parent action is the common representation-trace Yang--Mills action plus the covariant Dirac action with a real scalar mass m(z). The trace convention is the same as in the preceding gauge audit; absorb its constant multiplicity into g5. In conformal coordinates the gauge quadratic action is

\[
 S_G^{(2)}=\frac12\int dz\,\rho(z)
       \{\lVert\partial_z A_\mu\rVert^2+p^2\lVert A_\mu\rVert^2\},
 \qquad \rho(z)=\frac{a(z)}{g_5^2}>0.
\]

The conformal Dirac identity in five dimensions is

\[
 \slashed D_g=a^{-3}\slashed D_0 a^2.
\]

The canonical field chi=a^2 Psi therefore has action and positive time norm

\[
 S_F=\int dz\,d^4x\,\bar\chi
   [i\gamma^\mu D_\mu+i\gamma^5 D_z-M(z)]\chi,
 \qquad M(z)=a(z)m(z),\qquad
 \lVert\Psi\rVert_g^2=\int dz\,\chi^\dagger\chi.
\]

The precise Euclidean factors of i can be removed in the two-component transfer convention below. They do not alter this field normalization or the relation M=a m. The canonical gauge vertices retain the connection A; rescaling the connection independently on different edges is not being used.

This is a common physical source for the gauge density and fermion propagation. The conformal factor, lengths, g5 and any microscopic mass remain inputs; the background has not been derived from gravitational field equations. A common trace is an explicit parent action principle. The action has no independent microscopic seam or endpoint kinetic terms. Absence of a seam term follows when the cut is artificial; absence of extra terms at the actual physical boundaries is a minimal matching assumption and is not enforced by the remaining boundary symmetry.

## 2. Domain and what happens to the twelve fermion boundary inputs

The original short-far Gs and long-far G reductions are imposed at the physical endpoints. The same mixed fermion projectors are retained: L on the Spin(4) plus summand and R on its minus summand, with the long projector rotated by the Wilson transport. For the first-order operator, these are maximal isotropic trace conditions in the usual Dirac Green form. With a real scalar mass on a compact interval they give the self-adjoint physical Dirac realization with a positive bulk norm.

At an artificial interior cut, the canonical spinor chi is continuous. The gauge connection is continuous and its weighted normal flux is continuous. These are the natural matching laws of the specified parent action. There are no independent left/right trace kinetic actions at that cut and no free complex bridge. In the previous oriented source conventions, the zero-length transparent limit corresponds to k_Js=k_Jl=0 and a unit bridge up to an oriented spin-frame phase. It is a new ordinary bulk domain, not an attempt to retain independent augmented boundary coordinates with zero norms.

Consequently the former twelve real fermion boundary coordinates are absent as independent action inputs. If finite regions are eliminated, their effective coefficients are fixed functions of their propagation data. Those geometric data have not become predictions merely because they replace boundary coefficients. Arbitrary scalar mass profiles would themselves contain functional freedom; the sign theorem below is uniform over them.

The full gauge differential has index dim(Gs)+dim(G)-dim(H)=21+12-25=8. Its gauge, normal and ghost spectra must be paired as before. The physical gauge inventory and the eight Dirac pairs per family are unchanged by moving an artificial cut or eliminating a segment exactly. A finite connector is part of this bulk interval and its length and modes must remain in the full determinant.

## 3. Exact endpoint-collar matching, rather than independent kinetic constants

For a massless constant collar of conformal length d with the same canonical fermion field, eliminating the physical far trace induces

\[
 k_F(p)=\frac{\tanh(pd)}p
       =d-\frac{p^2d^3}{3}+O(p^4d^5).
\]

In the gauge sector a constant collar density rho gives the complete entrance operator

\[
 N_G(p)=\rho p\,[\tanh(pd)P+\coth(pd)(1-P)],
\]

where P is its physical far allowed gauge subspace, transported to the entrance. Thus the allowed-channel gauge kinetic form factor is

\[
 K_G(p)=\rho\,k_F(p).
\]

This is a concrete cross-sector relation generated by the same segment. It includes an infinite derivative expansion and a complete complementary response. The forbidden-channel admittance is rho/d+rho p^2d/3+..., finite at a finite collar length. The gauge value at an artificial entrance is not subject to a hard far Dirichlet condition; replacing that complementary admittance by such a condition changes the theory.

At low momentum the relation is K_G(0)=rho d and k_F(0)=d. It does not justify taking those constants as exact throughout a one-loop integral. The eliminated determinant caps and the full momentum dependence must be retained. Exact collar elimination simply reconstructs the original longer interval.

## 4. A central connector derives the bridge and both kinetic terms together

For a free massless connector of length d, choose a left source at one entrance and a right source at the other. The exact fermion Schur response is

\[
 k_{Js}(p)=k_{Jl}(p)=\frac{\tanh(pd)}p,
 \qquad |\lambda(p)|=\operatorname{sech}(pd),
 \qquad (p k_J)^2+|\lambda|^2=1.
\]

The removable bridge phase is fixed by oriented spin-frame transport. These are not three freely chosen functions. The leading expansion gives k_J=d-p^2d^3/3+... and lambda=1-p^2d^2/2+..., so even a constant unit bridge with nonzero independent k_J misses terms generated at the same higher order.

The gauge connector has the linked two-entrance DtN form

\[
 N_{G,J}(p)=\rho p
 \begin{pmatrix}\coth(pd)&-\operatorname{csch}(pd)\\
                 -\operatorname{csch}(pd)&\coth(pd)\end{pmatrix}.
\]

Both entrance gauge values exist at finite d; their transport and the connector's Wilson field belong to the parent. It is incorrect to impose an exact hard weld while keeping a nonzero connector length only in the fermion sector. The hard weld is recovered as d tends to zero.

For a massless pair with side lengths Ls,Ll, the angle-independent far and connector caps multiply the Schur determinant to give exactly

\[
 D_{\rm full}(p,x)=\sinh^2[p(L_s+L_l+d)]+x,
 \qquad x=\sin^2(\theta/2),
\]

up to a common angle-independent normalization. In particular a cosh^2(pd) connector cap is needed in the intermediate two-source representation. A free central connector has determined the bridge rather than supplied an arbitrary angular selector, but its full operator has a definite alignment sign.

## 5. Gauge endpoint determinant for an arbitrary positive profile

For one common-trace gauge component solve

\[
 -\partial_z(\rho\,\partial_z A)+\rho p^2 A=0.
\]

In the state (A,rho A') its ordered transfer is a real matrix

\[
 T_G=\begin{pmatrix}\alpha&\beta\\\gamma&\delta\end{pmatrix},
 \qquad \det T_G=1,\quad \beta,\gamma>0\quad(p>0).
\]

The physical-end DtN form is

\[
 N=\begin{pmatrix}A&-B\\-B&C\end{pmatrix},\qquad
 A=\alpha/\beta,\quad B=1/\beta,\quad C=\delta/\beta,
 \quad AC-B^2=\gamma/\beta>0.
\]

Let j_s and j_l(theta) be the orthonormal inclusions of Gs and the rotated G. The complete allowed physical-end form is the 33-dimensional matrix

\[
 \begin{pmatrix}
 A I_{21}&-B j_s^Tj_l(\theta)\\
 -B j_l(\theta)^Tj_s&C I_{12}
 \end{pmatrix}.
\]

Its fixed-input angular determinant ratio is

\[
 [1+F_W\sin^2\theta]^2[1+F_Z\sin^2\theta],\qquad
 F_W=\frac{B^2}{2(AC-B^2)}=\frac1{2\beta\gamma}>0,
 \qquad F_Z=\frac85F_W.
\]

The complete real gauge/normal/ghost weight is 3/2, because the index-eight residual is angle independent. Thus the gauge energy is nonnegative relative to either endpoint and vanishes at both endpoints. No discarded collar or interior normalization depends on theta in the fixed-input ratio. This holds for every positive common density profile, not just the earlier two constant edge values.

## 6. Fermion transfer makes the negative outcome exact

In a canonical real Euclidean transfer convention the fermion matrix satisfies

\[
 T_F'=\begin{pmatrix}M(z)&p\\p&-M(z)\end{pmatrix}T_F,
 \quad T_F(0)=I,\qquad
 T_F=\begin{pmatrix}a&b\\c&d\end{pmatrix}.
\]

Its determinant is one, and b,c>0 for every p>0: the off-diagonal generator entries are positive even when M changes sign. Applying the actual two mixed endpoint conditions to one rotating internal pair gives

\[
 D_{\rm full}(p,x)=bc+x,
 \qquad \frac{D(p,x)}{D(p,0)}=1+\frac{x}{bc}.
\]

Hence every physical fermion factor strictly lowers the energy as x increases. Its cap and sign can be checked directly from a full first-order interface matrix. The condition is not inferred by replacing old independent coefficients with guessed geometric values.

With the 24 physical pair factors,

\[
 V_F(x)=-\frac6{\pi^2}\int_0^\infty dp\,p^3
                      \log\left(1+\frac{x}{b(p)c(p)}\right).
\]

The transfer inequality bc>=sinh^2(pT), where T is the conformal interval length, gives an integrable infrared and ultraviolet envelope. The gauge transfer has the analogous bound beta gamma>=sinh^2(pT), so its angular integrals and endpoint second theta derivatives also converge.

For x<1, V_F(x)>V_F(1), whereas V_G(x)>=V_G(1)=0. Therefore

\[
 \boxed{V(x)>V(1)\quad(0\le x<1).}
\]

The electroweak-symmetric pi endpoint is the unique angular global minimum, with strictly positive endpoint theta curvature. The statement is uniform over all regular positive common profiles and real parent-scalar mass profiles in this transparent domain. Exact resolved collars and connectors cannot evade it. The [fermion proof](COMMON_ORIGIN_WILSON_2026-09-09_FERMIONS.md) and [geometry analysis](COMMON_ORIGIN_WILSON_2026-09-09_GEOMETRY.md) supply the detailed matching, positivity and scope arguments.

If a theta-independent stabilization functional U of these profiles is added, with the same admissible profile set at every angle, the pointwise inequality also excludes any broken joint global minimum: keeping the same profile and changing theta to pi strictly lowers U+V. This conditional comparison does not prove existence of a stabilized joint minimum and does not include new angle-dependent sectors.

## 7. What this construction does and does not accomplish

The construction supplies a local origin for relations among gauge and fermion boundary response functions. It removes the freedom to choose the bridge, kinetic terms, complementary gauge response and higher derivatives independently at an artificial cut. Its negative vacuum result is stronger than failure of a few numerical choices: the entire stated transparent, parent-scalar class selects the wrong angular endpoint.

A real higher-dimensional origin may add transverse modes, matrix-valued spin-connection potentials, Yukawa couplings or nontrivial boundary dynamics. Those are additional operator structures whose effects must be included before using the theorem outside its hypotheses. Merely multiplying both sectors by a positive scalar measure, changing a smooth warp factor, adding real scalar mass profiles or replacing boundary operators by free geometric collars is insufficient.

This is a fixed-background leading angular calculation. It neither derives a gravitational background, forbids all radiative boundary counterterms nor completes a quantum ultraviolet theory. Its concrete implication for the next construction is that a common origin must generate an internal or chiral response beyond transparent parent-scalar transport, while also determining the parameters of that new response.
