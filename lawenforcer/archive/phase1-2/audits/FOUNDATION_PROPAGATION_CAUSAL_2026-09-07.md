# A causal free propagation module for the selected common graph

7 September 2026. New foundational construction. This note changes no Card, earlier audit, canon or manuscript. It uses the **minimal carrier-only graph**, with no Bott extension and no internal operator depending on the compact metric reduction R.

**Result.** The existing charged and completed neutral augmented graph operators give explicit self-adjoint Lorentzian Hamiltonians on a fixed ultrastatic product. Their conserved positive norm includes the endpoint kinetic states. The existing gauge/sigma first-order complex gives compatible vector, scalar and ghost wave equations with causal propagation on the common four-dimensional base. These statements include zero modes. An exactly scalable time-dependent length subfamily also has a unitary propagator. They do not prove the general interacting, variable-domain Lorentzian problem or derive the action from metric geometry.

## 1. Fixed data and exact scope

Use `X=R_t × Sigma`, with the common selected metric `g=−dt²+h`, where `(Sigma,h)` is a closed Riemannian spin three-manifold. A complete noncompact Sigma requires the corresponding essential-self-adjointness, support and coefficient bounds; compactness is the explicit choice proved here. The intervals are the existing marked short and long edges, with strictly positive lengths. Take the background coefficients and sigma/holonomy constant over X and the spacetime gauge connection zero in the product presentation. The internal Hilbert bundles are therefore products over Sigma. This includes a nonempty, topologically trivial member of the carrier-compatible category; it is not a claim that every admitted gauge bundle/background admits that product presentation. Write `Box_g=nabla_mu nabla^mu`; on scalars `−Box_g=partial_t²+Delta_Sigma,0`. The spin convention may be written `{gamma^mu,gamma^nu}=−2g^{mu nu}`; the Hamiltonian and positive probability conventions below use this same signature.

The source constructions are:

- [COMMON_GRAPH_OPERATOR_DOMAIN](<<repo>/audits/COMMON_GRAPH_OPERATOR_DOMAIN_2026-09-07.md>), sections 1–2: charged augmented operator, grading, physical Pauli-spin count and its flat Hamiltonian.
- [NEUTRAL_DOMAIN_COMPLETION](<<repo>/audits/NEUTRAL_DOMAIN_COMPLETION_2026-09-07.md>), sections 2–4: corrected conjugate cap, sheet operator, grading, Real involution and full spin realization. Its completed cap replaces the earlier schematic neutral shortcut.
- [INTERACTING_DOMAIN_RESIDUE](<<repo>/audits/INTERACTING_DOMAIN_RESIDUE_2026-09-07.md>), sections 2–4: eighteen-coordinate sigma action, actual gauge/ghost domain and closed graph complex.
- [UNIFIED_GRAPH_HIGGS](<<repo>/audits/UNIFIED_GRAPH_HIGGS_2026-09-07.md>), sections 2–5 and 7: representations, covariant source projectors and domain, derived Higgs and the common relative-PQ module.
- [FOUNDATION_CONFIGURATION_FIELDS](<<repo>/audits/FOUNDATION_CONFIGURATION_FIELDS_2026-09-07.md>): the field inventory and full endpoint-preserving internal gauge group. In particular the 312 coefficient scalars and eighteen sigma coordinates are different fields.
- [FOUNDATION_PROPAGATION](<<repo>/audits/FOUNDATION_PROPAGATION_2026-09-07.md>): the selected removal of R from physical objects and the action-derived noncommuting kinetic connection and moving-domain obligations.

Throughout, spacetime spin and internal gauge representations are independent carriers. The selected action is minimally coupled to the **base** spin connection. No intrinsic metric-fibre Clifford/soldering map is placed in the internal kinetic operator. In the companion's selected reduced theory R is absent from physical objects; it can be used only as auxiliary presentation data with the expressly enlarged presentation arrows, and no internal action depends on it. The new carrier-topology theorem restricts which bundle objects can use the metric carrier; it supplies none of the kinetic signs or domain choices below.

## 2. Charged Hamiltonian with the actual boundary kinetic states

Use inner products antilinear in the first argument. Write a charged profile as `(L,R)` and put

\[
 D_y=\begin{pmatrix}0&-\partial_y-M\\\partial_y-M&0\end{pmatrix},
 \qquad M=M^\dagger.
 \tag{1}
\]

An internal connection can be included in the covariant derivative. At an endpoint of outward sign epsilon, the source and complement are respectively `(x,y)=(L,epsilon R)` for a left source or `(R,−epsilon L)` for a right source. The actual unitary projectors/frames give the same Green form. Collecting all endpoint slots,

\[
 \langle\psi,D_y\phi\rangle-\langle D_y\psi,\phi\rangle
   =-\langle x_\psi,y_\phi\rangle+\langle y_\psi,x_\phi\rangle.
 \tag{2}
\]

For the physical Hermitian mass/bridge B and strictly positive kinetic length K,

\[
 \mathscr H_\Gamma=\bigoplus_e L^2(I_e;\mathbb C^{2r_e})
                       \oplus(\mathbb C^{d_b},K),
\]
\[
 D_\Gamma(\psi,v)=(D_y\psi,K^{-1}(Bx+y)),\qquad
 \mathcal D_\Gamma=\{\psi\in H^1_{\rm edges},\ v=x_\psi\}.
 \tag{3}
\]

The source halves at the common junction are independent; B couples them. One must not additionally impose the gauge-sector continuity relations on these fermions. The source/complement trace map is jointly surjective. Equation (2) cancels the boundary-component Green form; varying the two traces in the adjoint definition gives exactly (3). Hence this is a self-adjoint compact-resolvent operator. Its eigenvalue-dependent eliminated boundary equation is not its operator domain.

The charged source grading chi_b distinguishes physical left and right slots. On the declared allowed charged blocks,

\[
 [K,\chi_b]=0,\qquad \{B,\chi_b\}=0,
\]
\[
 x(\chi\psi)=\chi_bx(\psi),\qquad
 y(\chi\psi)=-\chi_by(\psi).
 \tag{4}
\]

These are genuine restrictions of the actual charged support: its bridges connect opposite source chiralities and its kinetic blocks preserve them. They remain true when the allowed family matrices vary within those supports. Arbitrary extra same-chirality Dirac bridges would violate the premise. Extending chi to the boundary coordinate makes it a bounded self-adjoint involution preserving the domain, with `chi D_Gamma = −D_Gamma chi`. No extra doubling is required for this charged operator. A self-adjoint ungraded operator alone would not imply the following relativistic square.

Let `D_Sigma=−i sigma^a nabla_a` be the self-adjoint two-component spatial spin Dirac operator. Its spin connection includes the orthonormal frame derivative; the notation does not mean constant Pauli matrices in every chart. On the product Hilbert space define

\[
 H_F=D_\Gamma\otimes I_2-\chi\otimes D_\Sigma,
 \qquad i\partial_t\Psi=H_F\Psi.
 \tag{5}
\]

There is a direct self-adjointness proof. Decompose the compact-base Dirac operator into eigenspaces of eigenvalue mu. On each such subspace, `H_F=D_Gamma−mu chi` is a bounded self-adjoint perturbation of `D_Gamma`, and

\[
 \|(D_\Gamma-\mu\chi)u\|^2
       =\|D_\Gamma u\|^2+\mu^2\|u\|^2.
 \tag{6}
\]

Their self-adjoint Hilbert direct sum has domain

\[
 \operatorname{Dom}H_F
 =\operatorname{Dom}(D_\Gamma\otimes1)
       \cap\operatorname{Dom}(1\otimes D_\Sigma),
 \quad
 H_F^2=D_\Gamma^2\otimes1+1\otimes D_\Sigma^2.
 \tag{7}
\]

The first domain is the closure of the smooth finite spectral tensor core in the norm with weight `1+lambda_Gamma²+mu²`. The square domain has the squared weight; it is not the first-order domain. Stone evolution `exp(−it H_F)` is unitary, preserves the first-order domain, and gives the unique strong solution for data in it and the unique continuous Hilbert solution for arbitrary Hilbert data. In a flat base chart its dispersion is `E²=lambda_Gamma²+|k|²`. On curved Sigma the square is the spin Dirac square, including its usual curvature term; a second independently chosen scalar curvature mass is not silently inserted.

The physical carrier already has left/right KK slots and **two Pauli spin states**. Tensoring an additional four-component spacetime Dirac representation with all these slots would double it. The finite direct sum over the actual charged species preserves self-adjointness; this statement assumes the same time and the same base metric and does not construct unspecified mixed interactions.

## 3. Current conservation includes probability at the endpoints

For a smooth charged solution, define the bulk velocity matrices

\[
 a^a=-\chi\sigma^a,\qquad
 a^y=i\begin{pmatrix}0&-I\\I&0\end{pmatrix}.
\]

They give the bulk density and currents `rho_bulk=psi†psi`, `j^a_bulk=psi†a^a psi`, `j^y_bulk=psi†a^y psi`. In the displayed frame,

\[
 j^y=2\operatorname{Im}(L^\dagger R),\qquad
 j^n=2\operatorname{Im}(x^\dagger y).
 \tag{8}
\]

At each physical vertex/end use its entire positive matrix K_v, including its permitted cross terms, and put

\[
 \rho_v=x_v^\dagger K_v x_v,\qquad
 j_v^a=x_v^\dagger K_v(-\chi_b\sigma^a)x_v.
 \tag{9}
\]

The boundary Hamilton equation is

\[
 iK\partial_t x=Bx+y-K\chi_bD_\Sigma x.
 \tag{10}
\]

Since B is Hermitian and K commutes with the tangential chirality matrices, (10) gives

\[
 \partial_t\rho_v+\operatorname{div}_\Sigma j_v
       =2\operatorname{Im}(x_v^\dagger y_v).
 \tag{11}
\]

Bulk continuity loses exactly this outward flux. Summing the bulk integrals and the endpoint densities gives the local four-dimensional identity

\[
 \partial_t\left[\sum_e\int_{I_e}\rho_e\,dy+\sum_v\rho_v\right]
 +\operatorname{div}_\Sigma
       \left[\sum_e\int_{I_e}j_e\,dy+\sum_v j_v\right]=0.
 \tag{12}
\]

The conserved total is precisely the norm of (3), integrated on Sigma. Dropping the boundary contribution generally makes the bulk norm time dependent; it is not a probability-conserving replacement. The augmented endpoint variable is the trace of the same fermion, so including its norm does not add independent physical species. K positivity is the relevant positive-metric premise. No sign of an eigenvalue of D_Gamma is a negative-norm state.

## 4. Neutral Majorana reality and its spin carrier

Use the **completed** sheet of NEUTRAL_DOMAIN_COMPLETION, not a fresh minus-conjugate cap. It supplies a self-adjoint augmented operator A_s, a domain-preserving grading Gamma_s, and an antiunitary T_s satisfying

\[
 T_s^2=1,\quad T_sA_sT_s^{-1}=A_s,\quad
 \Gamma_s A_s\Gamma_s=-A_s,\quad T_s\Gamma_sT_s^{-1}=-\Gamma_s.
 \tag{13}
\]

These are whole-domain identities, including far kinetic states and the actual transposed/conjugate cap. The local mass is complex symmetric. On a spatial spin frame let `epsilon=[[0,1],[-1,0]]`, and use the spin bundle S on the plus sheet and its conjugate on the minus sheet. The Spin(3)-invariant epsilon tensor is a parallel intertwiner; it is not an extra scalar degeneracy. With the conjugate-spin Weyl operator `D_Sigma^c=−overline(D_Sigma)`, the local formula is

\[
 H_N=A_s\otimes i\epsilon
       -P_+\otimes D_\Sigma-P_-\otimes D_\Sigma^c,
 \qquad P_\pm=(1\pm\Gamma_s)/2.
 \tag{14}
\]

Tensor expressions in (14) mean the corresponding maps between S and its conjugate in the two off-diagonal slots. They glue by `U epsilon U^T=epsilon`, and `D_Sigma epsilon=−epsilon D_Sigma^c`. Thus the two cross terms in the square cancel and

\[
 H_N^2=A_s^2\otimes1+
         P_+\otimes D_\Sigma^2+P_-\otimes(D_\Sigma^c)^2.
 \tag{15}
\]

One can use the same parallel spin intertwiner to identify the conjugate spin space with S. The resulting graded product has the same spectral direct-sum proof as (6)–(7), on the intersection of the sheet and spatial first-order domains. This proves self-adjointness of the product neutral Hamiltonian; it is not just a check of its finite local mass matrix.

In local sheet/spin coordinates the particle-hole involution is `C_N=(tau_x tensor I_2) conjugation`. The coordinate differential operator obeys

\[
 C_N^2=1,\qquad C_NH_NC_N^{-1}=-H_N.
 \tag{16}
\]

Equivalently, its flat momentum symbol has `C_N H_N(k) C_N^{-1}=−H_N(−k)`. The reversal of momentum from complex conjugation must be included. Because C_N is antiunitary, (16) implies that C_N commutes with the time evolution. The Majorana real initial-data subspace `C_N Psi=Psi` is preserved. Use its real/Pfaffian action, or the redundant Nambu action with factor one half, once. The conserved positive solution norm is the full augmented spin/sheet norm; it is a BdG/Majorana propagation norm, **not** a conserved lepton-number charge. Pairing can violate that charge without violating unitarity or (12).

These statements use the corrected local physical neutral domain and its declared minimal spin covariantization. They neither orient an interacting Pfaffian line on every global gauge bundle nor settle global anomalies. The complete conjugate representation and source projectors are necessary in a nontrivial-bundle extension.

## 5. Causal support, not merely self-adjointness

Let f be a smooth real scalar function on Sigma. Multiplying **all** bulk and augmented endpoint coordinates by f preserves every trace condition in (3). It commutes with the internal operator. Therefore

\[
 \|[H_F,f]\|\leq\|df\|_\infty,
 \qquad \|[H_N,f]\|\leq\|df\|_\infty.
 \tag{17}
\]

The second estimate follows from the two conjugate Pauli symbols, each of unit speed. Equivalently, the total current in (12) satisfies `|J_Sigma|<=rho_total`. Integrate continuity over the outside of a base light cone, approximate its Lipschitz moving boundary by smooth cutoffs, and use that inequality: the outward-moving cone boundary cannot gain probability from initially vanishing data. Initially supported data in F therefore stay within `d_h(x,F)<=|t|`. Approximation from the core extends the statement to Hilbert data. This supplies the domain/locality input absent from self-adjointness by itself.

For `P_F=i partial_t−H_F`, the support-defined retarded and advanced inverses on compact-time sources are explicitly

\[
 (G_{\rm ret}f)(t)=-i\int_{-\infty}^{t}e^{-i(t-s)H_F}f(s)\,ds,
\]
\[
 (G_{\rm adv}f)(t)=+i\int_t^{\infty}e^{-i(t-s)H_F}f(s)\,ds.
 \tag{18}
\]

The same formulas hold for H_N, with the compatible reality of data/source. They are two-sided inverses on the appropriate smooth compact-time core; causal support and Cauchy uniqueness fix the extension. This is a Green-hyperbolic module on X with a graph-valued fibre, not an assumption of a boundaryless finite-rank theorem for the hybrid operator. The usual causal terminology/framework is developed by [Bär, Ginoux and Pfäffle](https://arxiv.org/abs/0806.1036); (17)–(18) give the additional graph-domain argument here.

There is a narrower **full graph-distance** statement for the bare local differential/boundary action. Allow f(x,y) with a common value on every boundary coordinate coupled at the same vertex. It then preserves the trace domain and commutes with local K,B. Its bulk commutator is Clifford multiplication by `(d_Sigma f,partial_y f)`, of norm at most `sqrt(|d_Sigma f|²+|partial_y f|²)`. The boundary part sees only the common tangential derivative. The same cutoff argument gives speed one for the product spatial graph metric.

The full graph-distance claim does **not** extend automatically to the supplied Wilson-line potential. Its Hessian is local on X but generally a finite-rank, nonlocal kernel along the interval, because the holonomy depends on the entire edge. Such a bounded matching term still commutes with base cutoffs and preserves (17); it need not commute with graph cutoffs. The common EFT therefore has the proved four-dimensional causal support even when this stronger graph-locality premise is not selected.

## 6. Gauge, bulk scalar, boundary sigma and ghosts share one complex

At the same fixed background, use the closed graph complex from INTERACTING_DOMAIN_RESIDUE:

\[
 \mathcal H_0=\bigoplus_eL^2(I_e,\mathfrak g_e;\rho_e),\quad
 \mathcal H_1=\bigoplus_eL^2(I_e,\mathfrak g_e;\rho_e)\oplus\mathbb R^{18},
\]
\[
 d f=(D_y f,C\gamma_J f),\qquad
 Q_\Gamma=\begin{pmatrix}0&d^\dagger\\d&0\end{pmatrix},\qquad
 A_0=d^\dagger d,\quad A_1=dd^\dagger.
 \tag{19}
\]

Here C^T C is the actual positive semidefinite junction form on allowed traces. Dom d has only the fourteen geometric Dirichlet restrictions. Its junction ghost values lie independently in the two allowed K algebras; they are not restricted to the reference diagonal SM subgroup. The adjoint contains the actual conormal plus C^T boundary-sigma relation. The stated proof of closedness gives Q_Gamma self-adjoint and A_0,A_1 nonnegative self-adjoint with compact resolvent.

Let `a_mu` be an H_0-valued base one-form and `eta` an H_1-valued base scalar; eta includes the bulk A_y fluctuation **and** all eighteen boundary sigma tangent coordinates. With the common signature (−+++), the quadratic gauge-invariant Lorentz action is

\[
 S_{g,0}^{(2)}=\int_X\left[-\frac14\|f_{\mu\nu}\|^2
 -\frac12\langle\partial_\mu\eta-d a_\mu,
                         \partial^\mu\eta-d a^\mu\rangle\right],
 \qquad f_{\mu\nu}=\partial_\mu a_\nu-\partial_\nu a_\mu.
 \tag{20}
\]

The linear transformations are `delta a_mu=partial_mu epsilon`, `delta eta=d epsilon`. A compatible Feynman gauge and BRST-exact auxiliary action are

\[
 G=\nabla^\mu a_\mu-d^\dagger\eta,\quad
 s a_\mu=\partial_\mu c,\ s\eta=dc,\ sc=0,\ s\bar c=b,\ sb=0,
\]
\[
 S_{\rm gf+gh}=\int_X\left[bG+\frac12b^2
                     -\bar c(\Box_g-A_0)c\right].
 \tag{21}
\]

Eliminating b gives `−G²/2`. The sign in G cancels the cross term obtained by integrating (20) by parts. The scalar equation is `(Box_g−A_1)eta=0` and the ghost equation is `(Box_g−A_0)c=0`; multiplying either by minus one gives the positive-time form `partial_t²+Delta_Sigma,0+A_j`. The vector uses the corresponding base de Rham one-form wave operator minus A_0, with its Ricci term on a curved base, not four unrelated scalar Laplacians. On the ultrastatic product, the spatial operators in this positive-time form are

\[
 \Delta_{\Sigma,0}+A_0\quad\hbox{(time component/ghost)},\qquad
 \Delta_{\Sigma,1}+A_0\quad\hbox{(spatial vector)},\qquad
 \Delta_{\Sigma,0}+A_1\quad\hbox{(eta)}.
 \tag{22}
\]

Each tensor sum is nonnegative self-adjoint by its joint spectral construction. Gauge fixing provides an indefinite unphysical vector/ghost description; physical positivity refers to the constrained gauge quotient, not to a positive Hilbert norm for Grassmann ghosts. The sigma/bulk-scalar kinetic norm itself is positive. Neither assigning new independent ghost boundaries nor deleting the eighteen finite coordinates reproduces (19)–(22).

For any one of the nonnegative spatial blocks A, the exact Cauchy solution is

\[
 u(t)=\cos(t\sqrt A)u_0+g_t(A)v_0,\quad
 g_t(\lambda)=\frac{\sin(t\sqrt\lambda)}{\sqrt\lambda},\quad g_t(0)=t.
 \tag{23}
\]

For `u0 in Dom sqrt(A), v0 in H`, this is the finite-energy solution, with conserved energy

\[
 E=\tfrac12\|\dot u\|^2+\tfrac12\|A^{1/2}u\|^2.
 \tag{24}
\]

For the eta block **both norms use all of H_1**, including the boundary-sigma coordinates. Zero modes are retained: their solution is `u0+t v0`. Energy is a seminorm in the zero-mode coordinate, so it cannot by itself control its initial position; the usual Hilbert-plus-energy norm controls solutions on finite time intervals. There is no need to posit a gap or delete the Wilson/photon/enhancement kernels.

The local base energy identity, with the positive internal energy included, gives speed one. Equivalently, approximate by finite internal spectral sums, apply the cutoff estimate with constants independent of the eigenvalues, then pass in the energy norm. Q_Gamma commutes with base cutoffs and its domain is preserved, so the limit is the actual augmented operator. The retarded wave solution is the time convolution of `1_(t>=0) g_t(A)` with the source. The Dirac and wave direct sums thus share the same causal base, despite having different Cauchy data and statistics. A naive common L2 first-order matrix for every boson/ghost/fermion would not prove this.

## 7. A displayed free common action and what it includes

In the fixed product presentation the charged action is explicitly

\[
 S_F^{(2)}=\int dt\left[\frac i2
   (\langle\Psi,\dot\Psi\rangle_K-\langle\dot\Psi,\Psi\rangle_K)
                    -\langle\Psi,H_F\Psi\rangle_K\right].
 \tag{25}
\]

Every bracket integrates over Sigma, the bulk edges and the positive endpoint metrics. Its internal Hamiltonian bracket is `integral psi† D_y psi + x†(Bx+y)`; the Green identity makes their sum Hermitian. Variation on the trace domain gives (5), including (10). The neutral term is the corresponding Real/Pfaffian action with the half factor in a full redundant Nambu presentation, using (14). It is not a second copy of the three physical Majorana families.

At a chosen isolated coefficient-selector minimum the 312 canonically normalized real coordinates have the supplied quadratic action

\[
 S_c^{(2)}=-\frac12\sum_{A=1}^{312}\int_X
       (\partial_\mu\varphi_A\partial^\mu\varphi_A+m_C^2\varphi_A^2).
 \tag{26}
\]

The target and m_C are inputs. With zero fermion background, coefficient–fermion bilinears first contribute at cubic order in fluctuations; this is why the free fermion block uses the target coefficients. Gauge/sigma couplings or separately supplied portals can generate additional quadratic mixing and must be retained when nonzero. The Higgs fluctuation is already the Wilson part of eta; no second elementary doublet is added.

The selected PQ fields have the Lorentzian local action on the same long edge

\[
 S_{\rm PQ}=\int_{X\times I_l}\left[-\frac1{4g_{5P}^2}F_B^{MN}F_{B,MN}
       -(D_MQ)^*D^M Q-m^2|Q|^2\right]
       +S_J+S_{\rm mixed},
 \tag{27}
\]

where S_J uses the fixed endpoint sources/trivializations and S_mixed is the already specified integral colour character coupling. `B_mu=0` at the endpoints and the relative gauge group are retained. The free B vector/ghost have the relative Dirichlet domain, with the paired A_y Neumann condition in a gauge-fixed presentation; its bare Wilson scalar is not separately added, and the source coupling can lift it. At vanishing source profile, the Gaussian Q fluctuation has the natural homogeneous endpoint condition from (27). For nonzero sources take the **full Hessian of (27)**. It includes gauge–Q mixing and the profile-dependent gauge mass. At zero colour background, the mixed topological term has no new quadratic propagator; nonzero backgrounds require its actual variation.

An explicit nonzero-source branch makes that instruction reviewable. Fix `D_M=partial_M−i B_M`, `m>0`, `L>0`, and the Lorentzian source convention `S_J=sum_v integral_X[J_v Q_v+overline(J_v Q_v)]` in the fixed endpoint trivializations. Choose aligned real endpoint sources `J0,JL>0`, the zero relative-PQ holonomy and the stationary profile `Q0=v(y)/sqrt(2)`, where

\[
 v(y)=\frac{\sqrt2[J_0\cosh(m(L-y))+J_L\cosh(my)]}{m\sinh(mL)},
 \quad v''=m^2v,\quad-v'(0)=\sqrt2J_0,\quad v'(L)=\sqrt2J_L.
 \tag{27a}
\]

These are admissible source/phase matching choices for this branch, not a prediction for them. Take `g_5P>0`, normalize `B=g_5P b`, put `Q=(v+h+i pi)/sqrt(2)`, and write g=g_5P in the next formulas only. The complete quadratic local Lagrangian, apart from the cancelled background linear terms, is

\[
 -\frac14 f_b^2-\frac12(\partial h)^2
 -\frac12(\partial_M\pi-gv b_M)(\partial^M\pi-gv b^M)
 -g(\partial_Mv)b^M\pi-\frac{m^2}{2}(h^2+\pi^2).
 \tag{27b}
\]

Use `G_P=partial_M b^M−gv pi` and `−G_P²/2`. The remaining scalar mixing is `−2g v' b_5 pi`. The vector and Dirichlet ghost internal operator is `A_P0=−partial_y²+g²v²`; h has `−partial_y²+m²` with homogeneous Neumann conditions. On `(b5,pi)` the actual internal operator is

\[
 A_{P1}=\begin{pmatrix}
 -\partial_y^2+g^2v^2&2gv'\\
 2gv'&-\partial_y^2+m^2+g^2v^2
 \end{pmatrix},\qquad
 b_5'=gv\pi,\quad\pi'=gv b_5\quad\hbox{at both ends}.
 \tag{27c}
\]

The first boundary relation follows from the gauge-fixed b5 variation, the second from the imaginary scalar variation with fixed sources. Their Robin matrix is symmetric, so integration by parts gives self-adjointness on the H2 domain; the bounded coefficients and finite-interval trace inequality give a closed semibounded quadratic form. No free-source spectrum has been substituted for (27c). On the smooth Dirichlet ghost eigenfunction core, with `d_P f=(f',gv f)`, direct differentiation using `v''=m²v` gives

\[
 A_{P1}d_P=d_P A_{P0}.
 \tag{27d}
\]

The two boundary relations also hold on that core. Thus the profile-dependent gauge partner is retained. In fact the isolated scalar operator (27c) is strictly positive on this aligned branch. Set `a=gv>0`, `r=v'/v`, and write b for b5 in the next formula. Its Robin quadratic form on H1 pairs has the exact factorization

\[
 \begin{split}
 q[b,\pi]&=\int_0^L\left(|b'-a\pi|^2+
                      |\pi'-r\pi-ab|^2\right)dy
                      +[r|\pi|^2]_0^L\geq0,\\
 \left(\frac{\operatorname{Re}(\overline b\pi)}{v}\right)'
   &=g(|b|^2+|\pi|^2)\qquad\hbox{when }q[b,\pi]=0.
 \end{split}
 \tag{27e}
\]

To verify the first equality, expand the squares and integrate their derivative cross terms. The identities `a'=ar` and `r'+r²=m²` give precisely the bulk matrix (27c) and the boundary form `−[2a Re(conjugate(b) pi)]_0^L`. Since `r(0)<0<r(L)` for `J0,JL>0`, the remaining boundary term in (27e) is nonnegative. Equality forces pi to vanish at both ends and `b'=a pi`, `pi'=r pi+ab`. These equations give the second identity; its integral has zero endpoint difference and, since g>0, forces b=pi=0. The operator therefore has no kernel. Its compact resolvent and nonnegative form imply a **strictly positive lowest eigenvalue** for every fixed `g_5P,m,J0,JL,L>0` on this branch. No uniform numerical gap over varying parameters is asserted.

The operators plus the base Laplacian consequently have the same base principal speed and local boundary conditions as before and give causal free propagation. This proves positivity of the isolated aligned-source PQ scalar Hessian, not stability of the complete coupled physical vacuum. General source phases and mixed sectors require their actual covariant Hessians; (27a)–(27e) must not silently be asserted for all of them.

A selected reduced radion contributes `−one half integral[(partial r)²+m_r² r²]` only after the chosen Einstein-frame kinetic normalization and matching are imposed; this is one field, not an independent second L. The external metric in this module is not a propagating graviton. A graviton/constraint/BV action belongs to the next gravitational selection, not to the proof of (5).

Thus a concrete free common action is the sum of (20)–(21), (25), its neutral version, (26), and the actual quadratic part of (27), together with whichever explicitly normalized radion and matched potential Hessians are selected. All terms live on the same X and the same graph. A Wilson potential contributes its supplied quadratic kernel in eta, not a newly derived mass. If the chosen background is off shell, retain its linear source/tadpole as well; existence of the linear propagator does not imply that the background is a physical vacuum.

## 8. Negative potential, wrong kinetic sign and bounded interactions are different

A bounded self-adjoint lower-order perturbation V of a fixed-domain fermion Hamiltonian is self-adjoint on the same domain. If V(t) is bounded, self-adjoint and norm-continuous on finite time intervals, its interaction-picture Dyson terms are defined by strong integrals and bounded by `[(time length) sup||V||]^n/n!`; the series therefore converges in operator norm and gives a unique unitary **mild** propagator. The conjugated interaction-picture family need only be strongly continuous; norm continuity of the unbounded free Hamiltonian's unitary group is not assumed. Invariance of the unbounded generator domain and strong differentiation require further regularity, for example norm-C1 V and the resulting common-domain evolution theorem; they do not follow from the Dyson bound alone. This proves a genuine time-dependent class: fixed K and source polarizations, varying bounded Hermitian bulk masses, local allowed bridges, and smooth bounded gauge potentials represented as zero-order terms. At fixed K, the boundary perturbation has norm

\[
 \|\delta D_b\|=\|K^{-1/2}\delta B K^{-1/2}\|.
 \tag{28}
\]

A base-local V commutes with scalar base cutoffs, preserving causal speed. An arbitrary bounded **nonlocal operator on Sigma** does not; boundedness alone is not locality. Changing the positive K eigenvalues or the endpoint projector changes the domain after normalization and is not covered by (28).

For a bosonic spatial block, a bounded potential V can produce negative eigenvalues while preserving positive kinetic energy and hyperbolic principal part. Since `A+V>=−||V||`, the Cauchy problem exists by spectral calculus, with cosh/sinh on the negative spectrum and the same base support estimate using a shifted energy and Gronwall. A mode with negative mass squared grows exponentially; it diagnoses an unstable background. A negative coefficient of a physical time-derivative quadratic form instead changes the physical norm/ghost question and is excluded by the selected positive kinetic premise. Faddeev–Popov ghosts are gauge-fixing Grassmann variables, a third distinct use of the word. None of these distinctions depends on taking a positive Euclidean determinant by definition.

## 9. Variable coefficients: mandatory metric/domain transport

For varying K, even a single boundary time kinetic term must be symmetrized. In a fixed source frame it contributes

\[
 \frac i2(x^\dagger K\dot x-\dot x^\dagger Kx),\qquad
 iK\dot x=(Bx+y)+\hbox{tangential terms}-\frac i2\dot Kx.
 \tag{29}
\]

Omitting the final term spoils conservation of `x†Kx`. Spatially varying K similarly produces the derivative terms fixed by the symmetrized tangential bilinear, including one half the divergence of its Hermitian current matrix. With a moving source frame, use covariant derivatives and its induced connection. It is not correct to substitute K(x,t) into a constant-matrix equation and retain no derivative vertices.

Writing S=K^(1/2), the time-normalized endpoint state z=Sx has, for a Hermitian unnormalized instantaneous matrix h, the Hamiltonian

\[
 H_z=S^{-1}hS^{-1}
       +\frac i2(\dot S S^{-1}-S^{-1}\dot S).
 \tag{30}
\]

The last matrix is Hermitian and vanishes only under the appropriate commutation. The [companion construction](<<repo>/audits/FOUNDATION_PROPAGATION_2026-09-07.md>) derives the selected noncommuting coefficient connection and its curvature; an alternative flat compatible connection is an interaction change, not a consequence of positivity. In the graph, endpoint-only whitening also changes the trace relation to `z=S gamma psi`. It does **not** put the operator on a fixed domain.

To claim a general time-dependent graph propagator, construct an actual norm-compatible local transport T(t) from the varying Hilbert/domain pair to one fixed pair, transporting bulk fields, source and complementary traces, endpoint norms, conjugate/Real structures and coefficients together. If it is unitary between the selected Hilbert fibres, the transformed Hamiltonian contains `i dot(T) T^-1` in addition to the transported instantaneous operator and the metric connection already fixed by the action. Moving Higgs/sigma polarizations generate precisely such connection vertices. T must also be local on the base to preserve the support proof.

The necessary analytic statement is then one of the following: a proved bounded perturbation of a fixed self-adjoint operator; or a common-domain stable family with the graph-norm regularity and estimates required by a nonautonomous evolution theorem. Instantaneous self-adjointness is insufficient. [Kato's original hyperbolic evolution theorem](https://ilorentz.org/beenakker/MO/Kato_1970.pdf) explicitly requires stability and a regular admissible domain; it is not a theorem that every smooth-looking sequence of self-adjoint boundary problems evolves unitarily. Losing a uniform positive lower bound for K, shrinking an edge to zero, a changing kinetic rank or an uncontrolled trace transport is outside the present theorem. These are precise domain/estimate obligations for the 312-field interacting extension.

## 10. An exactly controlled time-dependent length subfamily

There is nevertheless a useful nonconstant example which can be proved directly. Use fixed dimensionless intervals with all physical lengths scaled by one positive `L(t)`, fixed s and fixed theta/sigma. Select the orthogonal comoving metric `−dt²+h+L(t)² dr²` on each edge. Scale

\[
 K(t)=L(t)\bar K,\qquad M(t)=L(t)^{-1}\bar M,\qquad
 B(t)=\bar B,
 \tag{31}
\]

including the same scaling of the internal background connection. These are declared choices, not a consequence of making the old large-W parameter dynamical. Bulk and endpoint fermion norms in the r coordinate then have the same overall factor L. Multiplying **both** by sqrt(L), including the symmetrized time derivative/spin connection of this metric ansatz, removes that factor and its `dot L/(2L)` term. The trace condition is unchanged and the normalized Hamiltonian is exactly

\[
 H(t)=a(t)\bar D_\Gamma-\chi D_\Sigma,
 \qquad a(t)=L(t)^{-1},
 \quad\operatorname{Dom}H(t)=\mathcal D_*.
 \tag{32}
\]

On every finite time interval assume `0<L_min<=L(t)<=L_max` and C1 regularity. Variation of a multiplies an **unbounded derivative**, so it should not be described as a bounded perturbation. Instead observe

\[
 [H(t),\bar D_\Gamma^2]=[H(t),D_\Sigma^2]=0.
 \tag{33}
\]

Decompose into joint eigenspaces of `bar D_Gamma²` and `D_Sigma²`. They are finite dimensional on the present compact factors; H(t) preserves them and is a continuous Hermitian matrix on each. Its ordinary time-ordered unitary matrix solution exists uniquely. The Hilbert direct sum is strongly continuous and unitary, and preserves exactly the fixed graph norm with weight `1+lambda²+mu²`, because that weight is constant on each block. Dominated spectral approximation gives strong differentiation on D_* and uniqueness. This is an explicit propagator for (32), with the same construction on the completed neutral spin carrier. H(t) at different times need not commute, so one cannot replace time ordering by a single exponential of the integrated Hamiltonian.

The base velocity matrices are unchanged, giving speed one by the time-dependent version of (17). The chosen varying-edge spacetime and its lapse/shift matter: changing to a moving physical y coordinate introduces transport terms, not a new proof obtained by dropping them. An independently varying K/L, a spatially dependent L, a second dynamic relative length s, or the full gravitational radion constraints require further analysis. The gauge/sigma normalization also varies differently under a length change; the fermion proof (31)–(33) is not silently a theorem for its complete nonlinear time-dependent partner.

## 11. What this closes and what remains

The closed result is a classical **free common causal module** with the actual augmented charged and neutral domains, physical spin/Real count, probability at endpoints, a matching gauge/sigma/ghost complex and base causal Green operators. It has an explicit fixed-domain bounded-interaction class and an exactly proved variable-length fermion subfamily. The product assumptions, positive metric bounds, zero-mode treatment and domain restrictions are part of that result.

It remains to derive or select the full varying-background local action and its compatible transports for all fields; prove the nonlinear Lorentzian boundary problem and causal constraints; choose the gravity action and verify its coupled gauge/diffeomorphism BV identity; and construct a renormalized quantum EFT with its quantum measure/anomalies and matching data. A global absolute Lorentzian trace is not needed for the causal propagators constructed here. Conversely, an already computed Euclidean relative determinant or heat coefficient cannot substitute for any of these missing action/domain steps. Nothing in this note upgrades the selected graph into a metric-derived ultraviolet completion.
