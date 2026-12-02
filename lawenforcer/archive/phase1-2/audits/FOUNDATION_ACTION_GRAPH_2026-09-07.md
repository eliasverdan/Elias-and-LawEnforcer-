# Nonlinear graph action, natural boundary currents and a time-dependent domain theorem

7 September 2026. New classical action module. Only this note is written. The Card, prior proofs, canon and manuscript are unchanged. This is the selected carrier-only short/long graph, with the existing Wilson Higgs and relative-PQ module; there is no extra Higgs, Bott sector or R-dependent internal operator.

**Result.** An explicit nonlinear graph and boundary action gives the actual fermion source equation, its positive endpoint probability, the gauge conormal/current equation, sigma equation and boundary contribution to Gauss's law. It also gives a genuine larger propagation class: prescribed sufficiently smooth **time-dependent** coefficient, radius and sigma paths with uniform positive kinetic bounds have a common-domain propagator in their varying physical Hilbert metrics. Spatially varying coefficients and the self-consistent nonlinear hyperbolic boundary problem are not thereby solved.

## 1. Fixed dimensional data, metric and variables

The signature is `g=(−,+,+,+)`. Each edge uses one fixed coordinate interval `0<=r<=1`, with

\[
 G_e=g+\ell_e(b)^2dr^2,\qquad
 \ell_s=\frac{sL_0b}{4},\quad\ell_l=L_0b,\quad b(x)>0,
 \qquad \sqrt{-G_e}=\sqrt{-g}\,\ell_e.
 \tag{1}
\]

Here L0>0 and 0<s<=1 are fixed reference data. The bulk gauge coupling, physical bulk mass and physical boundary coefficients are selected as

\[
 g_{5,e}^{-2}=\rho_{e,0}/L_0,\qquad
 M_e=M_{e,\rm phys}\ \hbox{fixed},\qquad
 K_v=L_0\exp H_v(c),\qquad B_v=B_v(c),
 \quad\mathbb B_\Sigma=L_0^{-2}B_g.
 \tag{2}
\]

B_v is a dimensionless source mass/bridge map; B_g is the fixed positive coset metric, extended by zero on the reference diagonal SM algebra. These two B symbols are different objects. The Card invariant densities and alpha=1 are retained, including the common short SU(4) coupling. On a product of simple/Abelian factors the displayed g5 coefficient denotes its supplied invariant positive form, not an independently introduced X coupling.

At fixed coordinate A_r, changing b changes the physical normal derivative and the dimensionless products ell_e M_phys. It does not rescale M_phys, K or g5 to preserve the earlier dimensionless spectrum. The special `K proportional to L, M proportional to L^−1` theorem in the preceding causal note is **not** the theorem for (2).

The precise multiplets, twenty-three coefficient blocks and full endpoint-preserving gauge group are those in [FOUNDATION_CONFIGURATION_FIELDS](<<repo>/audits/FOUNDATION_CONFIGURATION_FIELDS_2026-09-07.md>) and [UNIFIED_GRAPH_HIGGS](<<repo>/audits/UNIFIED_GRAPH_HIGGS_2026-09-07.md>). There are 312 real c coordinates, eighteen junction sigma coordinates, the existing edge connections and bulk Dirac fields, and the selected relative-PQ connection/messenger. The Wilson Higgs is derived parallel transport of A_l,r. It is not a second boundary doublet. The geometric K endpoint reductions are fixed; the junction sigma is a moving reduction to the diagonal faithful SM subgroup.

The formulas below are local coordinate presentations of associated-bundle contractions. The quotient groups, source supports and conjugate representations of the existing global construction remain imposed. A global representative U of the sigma section is not assumed. The metric g and b can be varied in this action; the independent gravitational action and its scalar-frame normalization are supplied by the common-action synthesis, not derived by the graph variation.

## 2. Nonlinear bosonic and coefficient action

Use anti-Hermitian gauge connections, `D=d+A`, curvature `F=dA+A wedge A`, and a positive invariant Lie-algebra inner product. A gauge transformation acts by `A -> uAu^−1−du u^−1`. The bulk action is

\[
 S_{\rm YM}=-\sum_e\frac1{4g_{5,e}^2}
      \int_{X\times[0,1]}\sqrt{-g}\,\ell_e
      \left[\langle F_{\mu\nu},F^{\mu\nu}\rangle
       +2\ell_e^{-2}\langle F_{\mu r},F^{\mu}{}_r\rangle\right].
 \tag{3}
\]

At the junction let `omega=U^−1(d+A_J)U`, with U a local representative of `(K_s×K_l)/G_diag`. The exact sigma action is

\[
 S_\Sigma=-\frac1{2L_0^2}\int_X\sqrt{-g}
                  \langle\omega_\mu,B_g\omega^\mu\rangle.
 \tag{4}
\]

B_g kills the diagonal algebra h and is Ad(H)-invariant, so (4) is independent of U->Uh. This is the compact nonlinear sigma action, including its target curvature and derivative interactions, not eighteen unrelated flat scalars. Its metric is fixed at L0. No radial completion or sigma UV completion is supplied by (4).

In the reference Frobenius coordinates use

\[
 S_c=-\int_X\sqrt{-g}\left[
       \frac{M_F^2}{2}\sum_{A=1}^{312}\partial_\mu c^A\partial^\mu c^A
       +V_C(c)\right],
\]
\[
 V_C=\frac{m_C^2M_F^2}{2D_*}\prod_g\|c-c_g\|^2,
 \qquad D_*=\prod_{g\ne1}\|c_*-c_g\|^2.
 \tag{5}
\]

Repeated points are removed from the finite declared deck/CP orbit. All target tensors, M_F,m_C and the orbit are supplied data. The 312 kinetic/mass coordinates are fields; the bulk masses and gauge densities in (2) are not included among them. Additional gravity-frame scalar terms are combined with (5) only once.

The selected Wilson matching term is explicitly

\[
 S_W=-\int_X\sqrt{-g}\,V_W,\qquad
 V_W=\frac{\kappa}{L_0^4b^4}(w-w_*)^2,
 \quad\kappa>0,\quad-1<w_*<1.
 \tag{6}
\]

w is the already defined gauge-invariant holonomy/reduction coordinate; it includes the endpoint data required for invariance. This term is local on X and nonlocal along the edge. It is a selected finite EFT matching function, not the result of appending a second full graph determinant. It contributes its actual variation to A_r, sigma and b whenever w depends on those presentations. Other declared radion/PQ/gravity potentials belong to the common potential module; no new values are inferred here.

For completeness the selected PQ local module on the same long edge is

\[
 S_P=\int_{X\times[0,1]}\sqrt{-G_l}\left[
       -\frac1{4g_{5P}^2}F_B^{MN}F_{B,MN}
       -(D_MQ)^*D^MQ-m_Q^2|Q|^2\right]
       +\sum_v\int_X\sqrt{-g}(J_vQ_v+\overline{J_vQ_v})+S_{\rm mix},
 \tag{7}
\]

where DQ=(d−iB)Q, B has its fixed relative boundary trivializations and B_mu=0 there. S_mix is the established integral differential-character coupling using `c1(E_l)^2−3c2(E_l)`, not an unquantized bare colour charge. Its local variation contributes bulk currents. In an endpoint term produced by varying the colour connection, the tangential pullback of B is zero, so it supplies no omitted colour A_mu conormal term at these fixed relative boundaries. The exact source-driven Gaussian branch and its positive scalar form were derived in [FOUNDATION_PROPAGATION_CAUSAL, (27a)–(27e)](<<repo>/audits/FOUNDATION_PROPAGATION_CAUSAL_2026-09-07.md>). Equation (7) does not supply a PQ ultraviolet bound.

## 3. Fermion bulk action and the normal polarization term

One explicit local spin calibration fixes all normal signs. In an orthonormal frame take

\[
 \Gamma^{\hat0}=-\tau_1\otimes I_2,\qquad
 \Gamma^{\hat a}=-i\tau_2\otimes\sigma^a,\qquad
 \Gamma^{\hat r}=-i\tau_3\otimes I_2,
 \quad\chi=\tau_3,
 \quad\{\Gamma^A,\Gamma^B\}=-2\eta^{AB}.
 \tag{8}
\]

Set bar(Psi)=Psi† Gamma^hat0. The symmetrized covariant bulk action for each physical Dirac multiplet is

\[
 S_{F,\rm bulk}=\int_{X\times[0,1]}\sqrt{-G_e}
 \left[\frac i2\big(\overline\Psi\Gamma^M D_M\Psi
             -(D_M\overline\Psi)\Gamma^M\Psi\big)
               -\overline\Psi M_e\Psi\right].
 \tag{9}
\]

Interior variation gives `(i Gamma^M D_M−M_e)Psi=0` and its adjoint. The derivative includes the **five-dimensional** spin connection of (1). In the product frame its contracted expression is

\[
 \Gamma^\mu\left(D_\mu^{(g)}+\tfrac12\partial_\mu\log\ell_e\right)
       +\ell_e^{-1}\Gamma^{\hat r}(\partial_r+A_r).
 \tag{10}
\]

The half-volume derivative is fixed by that connection/action, not an optional radion coupling. At fixed b on a flat base, (8)–(9) give precisely the earlier profile Hamiltonian

\[
 D_y=-i\tau_2\partial_y-\tau_1M_e
       =\begin{pmatrix}0&-\partial_y-M_e\\
                        \partial_y-M_e&0\end{pmatrix},
 \quad H=D_y-\chi D_\Sigma.
 \tag{11}
\]

At an endpoint with epsilon=−1 at r=0 and +1 at r=1, choose `(x,y)=(L,epsilon R)` for a left source or `(R,−epsilon L)` for a right source. The actual mixed projector polarization is used on multiplets with both supports. The symmetrized bulk boundary variation, in these source/complement pairings, is

\[
 \Theta_{\rm bulk}=\frac12\left(
 -\delta x^\dagger y+\delta y^\dagger x
                  +x^\dagger\delta y-y^\dagger\delta x\right).
 \tag{12}
\]

The pairings in (12) contract complementary four-dimensional spin representations. They are not an arbitrary sum of a left and a right Weyl field. Add the explicit polarization term

\[
 S_{\rm pol}=-\frac12\sum_v\int_X\sqrt{-g}
                       (x_v^\dagger y_v+y_v^\dagger x_v).
 \tag{13}
\]

For fixed source maps, (12)+delta(13) is exactly `−delta x† y−y† delta x`. It cancels variation of the complementary data and makes x the variable on which the boundary kinetic/mass action is imposed. There is no extra imposed spectral-parameter boundary condition. Equation (13), its sign and its factor one half are required by (9); replacing (9) by a differently integrated first-order action changes the polarization term accordingly.

## 4. Full sigma-dressed boundary action and its natural fermion equation

Let `s^mu` denote the appropriate source Weyl current matrices. In an orthonormal temporal frame they have `s^0=I`, `s^a=−chi_b sigma^a`. They transform as the Lorentz source/dual intertwiners. Fixed geometric endpoint reductions define the allowed source bundles and their tangential induced connections. In those bundles set

\[
 S_{F,\partial}=\sum_v\int_X\sqrt{-g}\left[
 \frac i2\left(x^\dagger K s^\mu D_\mu x
                 -(D_\mu x)^\dagger K s^\mu x\right)-x^\dagger Bx\right].
 \tag{14}
\]

The K/B maps have their actual chiral representation supports. At the junction use

\[
 K(U,c)=\rho(U)K_*(c)\rho(U)^\dagger,\qquad
 B(U,c)=\rho(U)B_*(c)\rho(U)^\dagger,
\]
\[
 M_N(U,c)=\rho(U)^{-T}M_{N,*}(c)\rho(U)^{-1}
                   \quad\hbox{for a symmetric all-left mass form}.
 \tag{15}
\]

The reference maps are G_diag intertwiners, which is exactly what makes (15) independent of U->Uh. The geometric endpoint projectors and (15) are retained on the **whole** bulk/far/junction source system. There is no extra fermion continuity restriction at the junction, no independent active Majorana form and no new doublet-singlet mass without the existing intertwiner.

Varying x† in (9)+(13)+(14), with compactly supported base variations, gives

\[
 \boxed{\quad y+Bx=
       iK s^\mu D_\mu x+\frac i2D_\mu(Ks^\mu)x.\quad}
 \tag{16}
\]

The derivative in the final term is the covariant divergence of the current matrix, including the volume/spin connection and any genuinely changing source frame. For a parallel fixed polarization, D_mu s^mu=0 and the new piece is `i(D_mu K)s^mu x/2`. In the flat constant-spatial-data temporal chart (16) becomes

\[
 iK\dot x=Bx+y-K\chi_bD_\Sigma x-\frac i2\dot Kx,
 \tag{17}
\]

fixing both the conormal and time-normalization signs against the earlier Hamiltonian. The positive augmented norm and its endpoint flux are therefore derived from this same action. Strict positivity is automatic at each finite c through K=L0 exp H, but a uniform bound on a whole evolution interval still needs a bound on the path c.

The associated coefficient connection is the action-selected

\[
 \Omega_{0,\mu}=\tfrac12K^{-1}D_\mu K.
 \tag{18}
\]

This is the derivative term of the symmetrized reference action, not an extra action added on top of (14). Its noncommuting canonical connection and curvature are derived in [FOUNDATION_PROPAGATION, section 3](<<repo>/audits/FOUNDATION_PROPAGATION_2026-09-07.md>). Inserting both the symmetrized term and a second independently counted copy of (18) would change the theory. Choosing the alternative flat compatible connection also changes its derivative interaction.

For neutral pairing use the complete conjugate spin/gauge carrier and Real involution of [NEUTRAL_DOMAIN_COMPLETION](<<repo>/audits/NEUTRAL_DOMAIN_COMPLETION_2026-09-07.md>). Equivalently, write (9), (13), (14) on that full redundant Nambu carrier with an overall factor **one half**, and impose its Majorana reality relation. Its antisymmetric spin tensor converts the complex symmetric all-left mass into the Hermitian off-diagonal Nambu map. Both the polarization and kinetic variations carry the same half factor, so the physical equation is still (16) in the appropriate Nambu maps; probability and gauge currents have the corresponding physical count. It is incorrect to halve an already reduced Majorana action again, or to add a second full Dirac spin carrier. This is a classical Real action convention; it does not choose an interacting quantum Pfaffian orientation.

Concretely the local redundant boundary data use `K_N=diag(K tensor I2,K^T tensor I2)` and the pairing block `B_N=[[0,Delta],[Delta†,0]]`, `Delta=conjugate(M_N) tensor epsilon2`, with `epsilon2=[[0,1],[-1,0]]`; number-conserving terms have their conjugate blocks as in the complete neutral construction. Their full far/bulk transport is the corrected one in that note. This Nambu expression **replaces** the corresponding physical components of (9),(13),(14); it is never added on top of another copy of those components. With each physical fermion counted once in this sense, the displayed graph action is `S_graph=S_YM+S_Sigma+S_c+S_W+S_P+S_F`, where S_F is precisely the bulk, polarization and source action just specified. The separate common gravitational module is then added once.

## 5. Moving polarizations: the term that a constant projector misses

In the fundamental local description A_r is varied and the geometric endpoint projectors are fixed. The Higgs is its derived transport. If one instead removes A_r and describes the same field by a Wilson-dependent endpoint projector, both source maps and the induced tangential connection vary. They cannot be frozen while differentiating only a matrix determinant.

There is an exact formula for the omitted variation. Write `x=X_P psi`, `y=Y_P psi`, and define `delta_P x=(delta X_P)psi`, `delta_P y=(delta Y_P)psi`. In (12) the actual variations induced by delta psi alone are `delta x−delta_P x` and `delta y−delta_P y`. Consequently the total variation contains

\[
 2\operatorname{Re}\langle\mathcal E_x,\delta x\rangle
       +\mathcal J_{\rm pol}(\delta P)
       +\hbox{explicit coefficient/connection variations},
\]
\[
 \mathcal J_{\rm pol}(\delta P)=
       \operatorname{Re}\left[(\delta_Px)^\dagger y
                              -(\delta_Py)^\dagger x\right],
 \quad\mathcal E_x=iKs^\mu D_\mu x+\tfrac i2D_\mu(Ks^\mu)x-Bx-y.
 \tag{19}
\]

All displayed expressions are integrated with sqrt(−g), and the Nambu version has its half weight. Even on the source equation E_x=0, the last displayed polarization term need not vanish. A varying unitary presentation also varies K,B,s^mu and its connection; their terms must accompany (19). An internal-frame change of the **whole action** is a coordinate change. Keeping only the new P(x) but dropping its induced A_mu or (19) is another action.

For example, the far polarization uses `X_P=(P,1−P)` and `Y_P=(−(1−P),P)` at the outward-positive end. Then `delta_P x=delta P(L−R)` and `delta_P y=delta P(L+R)`, with their actual spin/source identifications. These enter (19) directly. No independent projector scalar is added by this formula. For Wilson transport W, its variation is fixed by the path-ordered connection variation; for convention `partial_r W=−A_r W`,

\[
 \delta W(1)=-W(1)\int_0^1 W(r)^{-1}\delta A_r(r)W(r)\,dr.
 \tag{20}
\]

The resulting endpoint forces and the derivative of (6) thus become the actual distributed A_r equation in that representation. Formula (20) also explains why this finite Wilson matching is nonlocal in graph distance while remaining local on X.

## 6. Gauge conormal, sigma equation and coefficient forces

Define every matter current by its action variation, including the physical Nambu weight:

\[
 \delta S_{\rm matter}\big|_{\delta A}
 =\sum_e\int\sqrt{-G_e}\,\langle J_e^M,\delta A_{e,M}\rangle
       +\sum_v\int_X\sqrt{-g}\,\langle j_v^\mu,\delta A_{v,\mu}\rangle.
 \tag{21}
\]

This fixes the current signs independently of a choice of Hermitian versus anti-Hermitian generator coordinates. For an anti-Hermitian endpoint generator T_a acting on a fixed source bundle, (14) gives explicitly

\[
 (j_F^\mu)_a=\frac i2x^\dagger
                  \{Ks^\mu,T_a\}x.
 \tag{22}
\]

The formula uses all cross terms of K. In a moving-polarization presentation its complete variational current also includes (19) and the induced connection variation. For a fixed geometric source chart, these effects are already accounted for by varying the full fundamental action; they are not a second current appended to (22).

The outward gauge conormal and its natural equation are

\[
 \mathcal E_e^\mu=\frac1{g_{5,e}^2}n_MF_e^{M\mu}
       =\frac{\epsilon}{g_{5,e}^2\ell_e}g^{\mu\nu}F_{e,r\nu},
\]
\[
 \boxed{\quad P_{\rm allow}\bigl(\mathcal E^\mu-j_F^\mu-j_\Sigma^\mu
                                      -j_{\rm other}^\mu\bigr)=0.\quad}
 \tag{23}
\]

Indeed variation of (3) gives `−sqrt(−g) E^mu delta A_mu` at an endpoint and the boundary action gives the plus sign in (21). The allowed projector is the actual K algebra at the two junction traces and the long far end; it is the full short group at the short far end. Geometric Dirichlet components have zero delta A_mu and receive no extra conormal equation. At the junction the two allowed K values are independent. The pure bosonic reference gives `E+B_g A/L0²=0`, checking the sign against the established Robin form.

The matching interior equation is `D_M(sqrt(−G_e) F^{MN}/g5,e²)+sqrt(−G_e) J_e^N+delta S_W/delta A_N=0`, with the current convention (21) and all other declared action terms included. The explicit Wilson functional supplies its generally distributed r component by (20); it is not replaced by a local bulk mass. Its invariant endpoint/sigma dependence is varied in the same equation system.

For the sigma variation put `eta=U^−1 delta U` and use `delta omega=D_omega eta`. With the invariant reference inner product, equations (4) and (15) give

\[
 j_\Sigma^\mu=-L_0^{-2}\operatorname{Ad}_U(B_g\omega^\mu),
\]
\[
 \boxed{\quad P_{\mathfrak m}\left[
 L_0^{-2}D_{\omega,\mu}(B_g\omega^\mu)
                      +\tau_F+\tau_W+\tau_{\rm other}\right]=0.\quad}
 \tag{24}
\]

Here m is a reference complement to h. The fermion force is defined concretely by varying (14)–(15): with `xi=delta U U^−1`, use `delta K=[rho(xi),K]`, `delta B=[rho(xi),B]`, and `delta M_N=−rho(xi)^T M_N−M_N rho(xi)`. The integrand of its fixed-source variation is

\[
 \delta_U\mathcal L_{F,\partial}=
       \frac i2 x^\dagger(\delta_UK)s^\mu
                           \overleftrightarrow D_\mu x
                 -x^\dagger(\delta_UB)x,
 \tag{25}
\]

with the corresponding symmetric mass variation and half count on the Real carrier. If the chosen U presentation also moves the source maps, (19) and its connection terms are included before extracting tau_F. This is an explicit variational prescription for every finite matrix of the 312-coordinate chart, rather than retaining only a bosonic sigma equation. Right-H representative invariance makes the h component of (24) redundant; it is not eighteen additional independent equations plus an extra H equation.

Likewise the coefficient equation, before the common gravitational frame conversion, is

\[
 M_F^2\Box_g c^A-\partial_AV_C-\partial_AV_W+\mathcal J_A=0,
\]
\[
 \mathcal J_A=\sum_v\left[
       \frac i2x^\dagger(\partial_AK)s^\mu
                             \overleftrightarrow D_\mu x
                          -x^\dagger(\partial_AB)x\right]
          +\hbox{the physical neutral and declared portal terms}.
 \tag{26}
\]

The notation “neutral terms” means precisely the half-weighted variation already specified, not an additional unspecified species. For the explicitly selected (6), w has no independent c dependence and `partial_A V_W=0`; the displayed derivative keeps the chain rule visible rather than introducing a new coupling. In a general coordinate chart for H,
`partial_A exp H=integral_0^1 exp((1-u)H)(partial_A H)exp(uH) du`; replacing it by exp(H) partial_A H would discard noncommuting interactions. Equations (18), (25) and (26) are different consequences of the same original action and should not be counted as independent additions.

The radius receives the graph stress force. At fixed A_r, dimensional masses and boundary coefficients, its bulk variation is

\[
 \frac{\delta S_{\rm graph,bulk}}{\delta b(x)}
       =\sum_e\int_0^1dr\,\sqrt{-G_e}\,\frac{T_e{}^r{}_r}{b}.
 \tag{27}
\]

This uses `delta G_rr=2G_rr delta b/b` and the stress tensor of the **full** covariant matter action, including its spin connection. Fixed-L0 boundary kinetic/sigma terms have no additional explicit b prefactor. Equation (6) gives `partial_b V_W=−4V_W/b` at fixed w. The complete b equation also contains the independently selected gravitational/radion potential and scalar metric; it is not obtained by freezing the stress in (27).

## 7. Current balance and Hamiltonian Gauss law

The ungauged probability identity is the local source identity behind (16). In a flat temporal frame the boundary density is x†Kx, its spatial current is x†K s^a x and its divergence equals `2 Im(x†y)`. The bulk outward loss is the same flux. On (1) its covariant integrated form uses bulk measure ell_e and the induced boundary measure; the spin/volume and D K terms in (10),(16) give exactly that balance. A symmetric Majorana mass destroys particle-number symmetry, but its Real one-particle norm remains conserved. It is not a conserved lepton-number charge.

For non-Abelian charge, the action-derived Ward identity is the relevant constraint. With the bulk and boundary fermion equations and the sigma equation imposed, the covariant divergence of the total boundary gauge current equals the corresponding outward bulk matter-current flux, with any declared topological current included. Dropping tau_F or a required term from (19) breaks that identity. At U=1, B_g kills the diagonal algebra, so projecting (23) onto it gives diagonal conormal balance against the fermion/other boundary current. On a general sigma section the same statement uses its moving stabilizer Ad_U h. Pure bosonic diagonal flux zero is recovered only when those matter currents vanish.

An explicit canonical version fixes which boundary charges Gauss's law includes. Write an ADM base metric with lapse N, shift N^i and spatial metric h_ij. On Sigma×[0,1] let `q_ab=diag(h_ij,ell_e²)`, `a=(i,r)`, and define the gauge momentum density

\[
 \Pi_e^a=\frac{\sqrt{h}\,\ell_e}{g_{5,e}^2N}
      q^{ab}\left(F_{tb}-N^iF_{ib}\right).
 \tag{28}
\]

Let Q_e and Q_v be the bulk and boundary charge densities defined by variation with respect to A_t, including the density factors. Q_v includes the sigma canonical momentum contracted with its gauge Killing vector, the positive-K fermion bilinear of (22), and the physical half-weighted neutral current. Variation of A_t gives

\[
 D_a\Pi_e^a+Q_e=0\quad\hbox{in each edge},\qquad
 P_{\rm allow}(\epsilon\Pi^r-Q_v)=0\quad\hbox{at each end}.
 \tag{29}
\]

The second equation is the time component of (23). Align the canonical parameter with the common convention: for `u=exp(−epsilon)`, `delta_epsilon A=D epsilon`, `delta_epsilon psi=−epsilon psi`, and `delta_epsilon U=−epsilon_J U`. With the allowed K endpoint values, the differentiable weak generator can be written without discarding its surface term:

\[
 \mathcal G[\varepsilon]=\sum_e\int\langle\Pi^a,D_a\varepsilon\rangle
       -\sum_e\int\langle Q_e,\varepsilon\rangle
       -\sum_v\int_\Sigma\langle Q_v,\varepsilon_v\rangle.
 \tag{30}
\]

Integrating the first term by parts gives minus the bulk constraint and plus the boundary constraint in (29). The minus signs on Q are required because (21) defines Q by variation with respect to A_t, whereas the canonical matter transformation now uses minus epsilon. The sigma charges belong to the eighteen moving directions; they are not removed by replacing the allowed junction parameters with only the reference diagonal SM ones. First-order fermionic momenta also have their usual primary constraints; use their reduced canonical/Dirac bracket when interpreting (30). In the convention `delta F={F,G[epsilon]}`, the ordinary matrix bracket gives `{G[epsilon],G[eta]}=−G[[epsilon,eta]]`, consistently with the common constraint module. The formula is the classical gauge constraint, not a completed diffeomorphism/BV proof. The relative-PQ gauge parameter vanishes at its ends, so it has its distinct boundary rule rather than an invented extra endpoint gauge charge constraint.

Equations (28)–(30) use the unwhitened action coordinates. After `z=K^(1/2)x`, the induced canonical connection contributes `i z† Omega_c,A z` to the momentum conjugate to any coefficient/sigma coordinate on which that connection depends, with the same physical neutral weight. These momentum shifts must accompany the transformed fermion charge; normalizing x while keeping the old coefficient/sigma momenta would not be a canonical transformation of this action.

## 8. A wider theorem for prescribed time-dependent data

The following theorem concerns propagation in prescribed backgrounds of this action, not solutions of their nonlinear backreaction equations. Take `X=R_t×Sigma` ultrastatic with Sigma closed spin and the same product internal-bundle presentation as the preceding causal theorem. This is a nonempty carrier-compatible sector; it is not a global trivialization theorem for every admitted gauge bundle. Keep the geometric endpoint source maps fixed in the physical gauge. Let b(t), all allowed c(t), and the junction sigma U(t) be C2 on a compact time slab, with fixed s and the dimensional constants (2). Allow a C2 bounded internal A_r(t,r) with the required endpoint representation compatibility; set the spacetime gauge connection to zero for the basic theorem. Assume uniform bounds

\[
 0<\ell_-\leq\ell_e(t)\leq\ell_+,\qquad
 0<k_-I\leq K_v(t)\leq k_+I,
 \tag{31}
\]

and bounded coefficient derivatives on the slab. In a global product presentation U(t) acts in the allowed endpoint group preserving the geometric source polarization. More general changing polarization maps require their full domain transport and are not implicitly included. The charged support identities `[K,chi]=0`, `{B,chi}=0` and the neutral Real/graded domain identities are enforced throughout. If sigma motion mixes charge-labelled channels, use the complete physical conjugate carrier; a fixed “neutral only” projection is not an admissible substitute.

Use **unnormalized** fields on the fixed r intervals. The common ambient vector space has time-dependent Hilbert metric

\[
 G(t)=\operatorname{diag}
       \big(\{\ell_e(t)I\}_{\rm bulk},\{K_v(t)\}_{\rm endpoint}\big),
 \qquad\langle u,v\rangle_t=\langle u,G(t)v\rangle_0.
 \tag{32}
\]

The reference inner product uses dr and fixed endpoint Euclidean metrics and is integrated over Sigma. No endpoint-only whitening is performed. The common first-order domain Y is

\[
 \begin{split}
 Y=\{(\psi,v):\;&\psi\in L^2(\Sigma;H^1_r)
                       \cap H^1(\Sigma;L^2_r),\\
                 &v\in H^1(\Sigma;\mathbb C^{d_b}),
                   \quad v=X\gamma\psi\},
 \end{split}
 \tag{33}
\]

with the declared source constraints and spin bundles. The trace equality is interpreted in its Sobolev trace sense. Boundary H1 in (33) is an additional requirement; it does not follow from the bulk mixed H1 norm alone. Smooth finite spectral/edge functions with trace-compatible boundary coordinates give a dense core in the ambient Hilbert space.

The frozen internal operator is

\[
 D_\Gamma(t)(\psi,v)=\left(
   [-i\tau_2\ell_e(t)^{-1}D_r-\tau_1M_{e,\rm phys}]\psi,
                           K(t)^{-1}(B(t)x+y)\right).
 \tag{34}
\]

The ell factor in the bulk Hilbert norm cancels the ell^−1 normal derivative in its Green form. The same adjoint proof as the fixed graph therefore gives self-adjointness in (32), with the same internal H1/trace domain as a **set**. Because the coefficients are independent of the base point, grading and spatial spectral decomposition give the full frozen Hamiltonian

\[
 H(t)=D_\Gamma(t)-\chi D_\Sigma,
 \qquad\|H(t)u\|_t^2=
          \|D_\Gamma(t)u\|_t^2+\|D_\Sigma u\|_t^2.
 \tag{35}
\]

It is self-adjoint on (33). The neutral completed spin formula has the same estimate after its parallel conjugate-spin identification; its reality is transported with the same positive norm.

The action's temporal connection is

\[
 C(t)=\tfrac12G(t)^{-1}\dot G(t),\qquad
 \dot u=\mathcal A(t)u,
 \quad\mathcal A(t)=-iH(t)-C(t).
 \tag{36}
\]

Its bulk entry is dot(ell)/(2ell), agreeing with (10); its endpoint entry is K^−1 dot(K)/2, agreeing with (17). It generally does **not** preserve the trace domain as a bounded map. That is not required for the bounded-perturbation generator theorem: each frozen A(t) generates a group on the ambient Hilbert space with generator domain Y, and that group preserves its own generator domain.

Here are the actual nonautonomous estimates, rather than an invocation of instantaneous self-adjointness:

1. **Uniform graph norms.** On a fixed positive edge, the bulk component of (34) controls partial_r psi after adding the L2 norm. Endpoint trace and B are bounded by H1_r and the finite boundary norm. Conversely those norms control (34). With (31) and bounded masses/coefficients, all these constants are uniform in t. Equation (35) then controls exactly the mixed bulk and boundary spatial H1 norms in (33). Adding the bounded C(t) preserves the equivalence of these graph norms with one fixed Hilbert norm on Y.
2. **Regularity on the common domain.** The coefficients of partial_r, the source trace matrices and K^−1 are C2 and uniformly bounded in the required matrix/multiplication norms. Thus A(t) is C1 as a bounded map Y->H0. Derivatives of the tangential principal operator vanish in this time-only class. The derivative of C uses the stipulated second derivatives of G.
3. **Stability in the ambient space.** Put `c0=one half sup||G^−1/2 Gdot G^−1/2||`. Adjacent physical norms differ by at most `exp(c0 |t−s|)`. A frozen H(t) group is unitary in its t norm and `||C(t)||_t<=c0`, so its bounded perturbation has growth at most `exp(c0 |duration|)`. In a time-ordered product of frozen groups, the changes between norms telescope over the ordered time slab. Using G(0) as an equivalent reference norm on a slab of length T gives the bound `exp(2c0 T) exp(c0 sum_j duration_j)`, independently of the partition and number of factors. Multiplying a separate fixed M>1 at each step would not establish stability.
4. **The exact evolution theorem.** Apply [Kato 1970, Proposition 3.4, Theorem 6.1 and Remark 6.2](https://ilorentz.org/beenakker/MO/Kato_1970.pdf) with his generator family equal to minus A(t), X=H0 and Y=(33). The theorem uses a stable generator family, a dense fixed domain and continuous differentiability Y->X. Choose its domain isomorphism `S(t)=lambda−A(t)` for a common real lambda above the growth bound. Uniform resolvent and graph estimates make S and its inverse bounded in Y->X and X->Y; S is C1 and commutes with the generator in the theorem's domain sense. These verify its additional domain condition, with zero commutator correction.

Consequently there is a unique invertible evolution U(t,s), strongly continuous on H0 and on Y, with `partial_t U(t,s)u=A(t)U(t,s)u` strongly in H0 for u in Y. No exceptional times are needed under these hypotheses. For such solutions

\[
 \frac d{dt}\langle u,G(t)u\rangle_0=0,
 \qquad U(t,s)^\dagger G(t)U(t,s)=G(s).
 \tag{37}
\]

Density extends the isometry to all Hilbert data, and reverse-time evolution proves it is onto. Thus the propagator is unitary **between the physical Hilbert fibres**, not in a time-independent norm obtained by omitting G. The neutral involution is preserved because the completed H has its particle-hole sign and C(t) respects its Real metric. Base cutoffs commute with G,C and the internal domain, while the spatial Hamiltonian commutator has speed one, so the earlier base causal-support proof applies on the slab.

This theorem includes general time paths of the actual positive kinetic eigenvalues and fixed-dimensional radius, not only the old exactly scalable spectrum. It does not claim that the resulting c(t),b(t),U(t) solve their coupled field equations with arbitrary fermion data. A self-consistent fermion source can immediately produce spatial dependence in those equations.

## 9. Exact remaining domain and classical-closure obligations

The nonlinear action is now specified and its natural variations are reviewable. Its propagation theorem has the stated restricted background scope. The next analytic obligations are concrete:

- For c(x,t) or b(x,t) depending on position, establish the actual mixed Sobolev graph estimate for the first-order bulk operator coupled to the tangential boundary kinetic operator. The product/anticommuting spectral argument in (35) no longer proves it. Matrix positivity by itself does not prove maximality, trace regularity or a common evolving domain.
- If a source projector genuinely changes in the chosen representation, construct a local Sobolev-controlled transport of bulk fields, both traces, K, grading and the complete neutral Real carrier; retain (19) and its induced connection. A finite matrix transport at the endpoint is not the full operator theorem.
- Prove local existence, uniqueness and propagation of constraints for the **coupled** gauge, sigma, c,b and fermion initial-boundary system, with their natural equations (16),(23)–(29). Frozen or prescribed-background fermion evolution is not that result. The sigma target connection, noncommuting K derivatives and gravitational constraints all occur in it.
- Maintain positive b and a uniform positive kinetic stratum on the claimed interval. A shrinking edge, kinetic eigenvalue tending to zero, unbounded c, or changed rank requires a different analysis. No continuation through such a degeneration follows from (37).
- Specify the full diffeomorphism/gauge BV completion and quantum regulator/phase data for this same action. A classical current identity and a well-posed free or prescribed-background equation do not supply the QME, renormalized action or UV completion.

Equations (3)–(18) are a nonlinear action selection with its physical current and domain consequences. They expose the independent dimensional and matching inputs rather than making them disappear into a Euclidean determinant. The result advances classical construction and a tractable causal domain class; it does not claim that the entire interacting quantum programme is closed.
