# Joint nonlinear gauge–sigma boundary estimate and its remaining existence step

Date: 2026-09-08. New analytical successor; no earlier artifact is changed.

**Result.** For smooth constrained solutions of the selected bosonic action, there is a joint high-order a priori estimate in which the highest electric boundary trace cancels. An adapted connection must preserve the actual moving sigma current map; ordinary derivatives of that map do not suffice. Gauss and Bianchi recover the normal derivatives of the characteristic curvature components. The relative PQ messenger, its sources, the mixed colour character and the Wilson potential fit this estimate. This note does **not** claim a general nonlinear existence theorem: the required gauge-compatible approximation/difference construction is identified in section 9, and a concrete failure of the elementary Picard estimate is retained there.

The action, endpoint groups and dimensional choices are [FOUNDATION_ACTION_GRAPH_2026-09-07.md](FOUNDATION_ACTION_GRAPH_2026-09-07.md). The bulk energy, boundary signs and canonical topological correction are [FOUNDATION_EVOLUTION_BOSON_2026-09-07.md](FOUNDATION_EVOLUTION_BOSON_2026-09-07.md), sections 2–7. The theorem already established for the smaller gravity/real-messenger invariant sector remains [FOUNDATION_EVOLUTION_GRAVITY_2026-09-07.md](FOUNDATION_EVOLUTION_GRAVITY_2026-09-07.md). The present estimate does not silently upgrade that sector to the full gauge/phase theory.

## 1. Physical fields, domain and hypotheses

Use `g=(-,+,+,+)` and the fixed unit intervals with `G_e=g+ell_e² dr²`, `ell_s=sL0 b/4`, `ell_l=L0 b`. The dimensional gauge couplings are the selected fixed positive values at L0; b is not absorbed into them. First take g and b as prescribed smooth fields on a compact time slab, with a spacelike base foliation, positive lapse, uniformly positive slice metric and `0<b_-<=b<=b_+`. The simplest displayed coordinate formulas use an ultrastatic flat base. Their covariant energy interpretation is stated below. No bound is uniform as an edge collapses.

The bosonic body has the actual two bulk gauge connections, the **independent** junction sigma, the relative long-edge PQ connection B and charged messenger Q, and the chosen Wilson interaction. Odd fields are zero in this note. The neutral coefficient fields may be retained as their separate positive scalar block; their kinetic matrices enter no body fermion current. No extra elementary Higgs or duplicate sigma is introduced.

At J put

\[
 \mathfrak k=\mathfrak k_s\oplus\mathfrak k_l,
 \qquad \mathfrak h=\mathfrak g_{\rm diag},\qquad
 \mathfrak m=\mathfrak h^\perp\subset\mathfrak k,
 \qquad \dim(\mathfrak k,\mathfrak h,\mathfrak m)=(30,12,18).
 \tag{1}
\]

The orthogonal complement is taken in a fixed Ad(K_s times K_l)-invariant inner product. Write the sigma metric as a fixed positive H-invariant form on m,

\[
 \mathcal B=L_0^{-2}B_g,\qquad
 \mathcal B|_{\mathfrak h}=0,
 \qquad \mathcal B|_{\mathfrak m}>0.
 \tag{2}
\]

H here denotes the diagonal isotropy group, not a magnetic field. B_g need not be a scalar multiple of the normal homogeneous metric. At J the allowed gauge parameters are the independent thirty-dimensional k values; they are not reduced to h. The geometric forbidden complements at the three reduced endpoints still impose the original fourteen essential tangential restrictions. They must not be confused with the eighteen moving sigma directions in (1).

Assume a smooth compatible local bundle/target presentation on the slab. The sigma may be represented locally by `U in K_s times K_l`, modulo right H, but is not set constant. The argument is H-covariant on overlaps. All original geometric source/projector maps are retained. A Wilson-dependent moving representation has to transform the entire connection and both source maps, as in the earlier action and domain notes.

For a finite-order estimate take integer m>=5 and sufficient smoothness for all displayed jets. The positivity constants, a bounded target chart or a finite atlas, fixed graph topology, and prescribed geometric derivatives are controlled. Later estimates bound the required field coefficients through the same order of curvature/sigma/PQ norms. They do not assume an independently bounded mth electric trace.

## 2. Weighted conormals remove a spurious variable-radius boundary coefficient

In a flat base frame define, for each edge,

\[
 E_i=F_{0i},\quad H_{ij}=F_{ij},\quad
 p_i=(g_5^2\ell)^{-1}F_{ri},\quad
 q=(g_5^2\ell)^{-1}F_{0r},\quad
 p_0=-q.
 \tag{3}
\]

Thus p_mu is the coordinate conormal without its outward sign. It is a tangential spacetime covector. The outward signs epsilon_v are included at each endpoint. The positive physical bulk energy is

\[
 \mathscr E_{YM}=\frac12\sum_e\int_{\Sigma\times I_e}
 \left[\frac{\ell}{g_5^2}|E|^2
        +g_5^2\ell\big(|p|^2+|q|^2\big)
        +\frac{\ell}{2g_5^2}|H|^2\right]dx\,dr.
 \tag{4}
\]

The magnetic sum uses both antisymmetric indices in |H|². The boundary flux is `sum epsilon <p_i,E_i>`. Choosing p, rather than differentiating `ell^−1 F_ri` as if ell were constant, is material: the physical boundary relation then has a fixed dimensional coefficient.

For the sigma representative set

\[
 \omega_\mu=U^{-1}(\partial_\mu+A_{J,\mu})U,
 \quad a_\mu=P_{\mathfrak h}\omega_\mu,
 \quad \eta_\mu=P_{\mathfrak m}\omega_\mu.
 \tag{5}
\]

Eta is the independent sigma's covariant derivative in its homogeneous frame. It is not a new copy of a bulk trace. The exact spatial and charge conditions combine into one covector relation,

\[
 P_{\mathfrak k}(\epsilon p_\mu)
       =-\operatorname{Ad}_U\mathcal B\eta_\mu
       \quad\hbox{at J}.
 \tag{6}
\]

For mu=0 this is `epsilon q=Ad_U B eta_0`, the charge condition. For spatial mu it is the conormal in the preceding bosonic note. Conditions at ends without sigma have zero allowed current; the geometric forbidden tangential electric components vanish. The mixed colour term adds no endpoint conormal because the tangential pullback of the relative B is zero there.

If ordinary jets are used, differentiating the right side of (6) produces derivatives of Ad_U. They multiply the top electric trace in the commuted flux, and the separate trace theorem does not control that term at the desired order. This is the concrete issue the following connection resolves.

## 3. The canonical sigma connection and exact current-map parallelism

Let `nabla^h=d+[a, .]` be the canonical H connection on the m and k bundles. It preserves the fixed invariant inner product, m, h and B. On the physical adjoint endpoint bundle define

\[
 \zeta_\mu=\operatorname{Ad}_U\eta_\mu,
 \qquad \widehat D_\mu=D_{A,\mu}-\operatorname{ad}\zeta_\mu.
 \tag{7}
\]

In the U frame this is exactly `d+ad a`, not the full connection `d+ad omega`. Consequently, for every m-valued v,

\[
 \widehat D_\mu(\operatorname{Ad}_U\mathcal Bv)
       =\operatorname{Ad}_U\mathcal B\nabla^h_\mu v.
 \tag{8}
\]

This identity follows by expanding D_A and using `[a,B]=0`. It holds for every repeated ordered tangential/time jet. It is the parallelism of the actual Killing/current map, including its moving kernel, not an assumption that its ordinary derivative vanishes. The physical full K endpoint group continues to act on U and A. Equation (7) is an analytic connection adapted to their joint equations, not a replacement of the action's gauge connection.

The canonical H connection need not equal the Levi-Civita connection of the selected sigma metric. Its difference is algebraic. Define Lambda by

\[
 2\langle\mathcal B\Lambda(X)Y,Z\rangle
 =\langle\mathcal B[X,Y]_{\mathfrak m},Z\rangle
  -\langle\mathcal B[Y,Z]_{\mathfrak m},X\rangle
  +\langle\mathcal B[Z,X]_{\mathfrak m},Y\rangle.
 \tag{9}
\]

The m-valued tangent connection is `nabla^LC=nabla^h+Lambda(eta)`. In particular the canonical torsion is `−[X,Y]_m`; Lambda removes it. This formula is obtained directly from the invariant-metric Koszul identity. Its coefficients are fixed finite tensors. Keeping these terms, the sigma equations can be written

\[
 \begin{split}
 \nabla^h_t\eta_0-\nabla^h_i\eta_i
       +\Lambda(\eta_0)\eta_0-\Lambda(\eta_i)\eta_i
          &=f_\Sigma,\\
 \nabla^h_t\eta_i-\nabla^h_i\eta_0
          &=P_{\mathfrak m}F^U_{0i}-[\eta_0,\eta_i]_{\mathfrak m},
 \qquad F^U=\operatorname{Ad}_{U^{-1}}F_J.
 \end{split}
 \tag{10}
\]

The forcing includes the selected Wilson potential. It is not used to discard its Ward partner in the normal bulk equation. Equation (10)'s second line is the gauged Maurer–Cartan identity, not an extra phenomenological coupling. All connection/torsion differences in the first line are algebraic in eta. The positive sigma energy remains

\[
 \mathscr E_\Sigma=\frac12\int_\Sigma
       \big(\langle\mathcal B\eta_0,\eta_0\rangle
                      +\langle\mathcal B\eta_i,\eta_i\rangle\big).
 \tag{11}
\]

This retains all eighteen independent directions and their momentum. It is not a prescribed Robin coefficient with the sigma equation removed.

## 4. Extending the connection without assuming a high-order potential trace

At each junction end extend zeta into a disjoint edge collar by normal parallel transport. Let T(r,v) be the actual gauge parallel transport with `D_r T=0`, and choose a fixed smooth cutoff rho(r) equal to one near v and zero outside that collar. Define

\[
 \zeta^{ext}_\mu(r)=\rho(r)\operatorname{Ad}_{T(r,v)}\zeta_\mu(v),
 \quad \zeta^{ext}_r=0,
 \quad \widehat D=D_A-\operatorname{ad}\zeta^{ext}.
 \tag{12}
\]

The cutoff rho here is an auxiliary collar function, not the gauge density. Distinct endpoint collars allow the sums independently. Geometric reductions are preserved at their endpoints because the tangential adapted connection is in the corresponding allowed algebra. Normal transport is unitary in the invariant metric.

This extension is gauge covariant. Its differentiated identity is explicit. With

\[
 K_\mu(r)=\int_v^r\operatorname{Ad}_{T(r,s)}F_{r\mu}(s)\,ds,
 \tag{13}
\]

one has

\[
 D_\mu\zeta^{ext}_\nu
 =\rho\operatorname{Ad}_T D^v_\mu\zeta_\nu
                   +[K_\mu,\zeta^{ext}_\nu],
 \qquad
 D_r\zeta^{ext}_\nu=\rho'\operatorname{Ad}_T\zeta_\nu.
 \tag{14}
\]

It follows by differentiating the parallel-transport equation and its initial endpoint value. Thus tangential derivatives of the extension depend on covariant endpoint sigma derivatives and integrals of curvature, rather than derivatives of an arbitrarily extended endpoint A_i trace. Repeated differentiation gives finite ordered integrals and Lie products. Cauchy–Schwarz in r and covariant Sobolev multiplication control these at their actual orders.

The time derivative deserves a separate check. Curvature of the adapted connection is

\[
 \widehat F_{\mu\nu}
  =F_{\mu\nu}-D_\mu\zeta_\nu^{ext}
                   +D_\nu\zeta_\mu^{ext}
                   +[\zeta_\mu^{ext},\zeta_\nu^{ext}].
 \tag{15}
\]

At the endpoint, the Maurer–Cartan identity in (10) and its spatial counterpart give

\[
 \widehat F^U_{\mu\nu}|_J
      =P_{\mathfrak h}F^U_{\mu\nu}
                          -P_{\mathfrak h}[\eta_\mu,\eta_\nu],
 \qquad
 \widehat F_{r\mu}=F_{r\mu}-\rho'\operatorname{Ad}_T\zeta_\mu.
 \tag{16}
\]

In a collar, (14) expresses (15) as bulk F, rho times the transported endpoint tangential F, algebraic eta products and curvature integrals times eta. In particular the component with indices 0i involves a boundary electric trace, but **not an independently assumed time derivative of the sigma connection**. In an mfold commutator it is differentiated at most m−1 times. The trace order required is therefore m−1, not m. Section 6 proves exactly the full bulk Hm bound that controls it. This check prevents a hidden reintroduction of the original top electric trace loss through a coefficient norm.

Likewise the mth adapted derivative of zeta_ext is bounded by mth sigma jets, lower curvature derivatives/integrals and products. The antisymmetric connection curvature in a derivative commutator can alternatively be reduced using (16). No derivative of eta of order m+1 is required in the order-m estimate.

## 5. The joint commuted boundary identity

Let I be any ordered string of m or fewer covariant base time/tangential derivatives. Use hat D on the bulk adjoint tensors and nabla^h on eta, together with the same base tensor connection. By (8), the **exact** differentiated boundary condition is

\[
 P_{\mathfrak k}(\epsilon\widehat D_I p_\mu)
      =-\operatorname{Ad}_U\mathcal B\nabla^h_I\eta_\mu.
 \tag{17}
\]

There is no leftover derivative of U or B multiplying the top electric trace in this equation. In the forbidden geometric directions every commuted tangential electric trace is zero, since those reductions and their tangential connection are preserved. At ends without sigma the allowed conormal is zero.

Commute the bulk Maxwell/Yang–Mills first-order equations and (10). Their common leading boundary contribution is

\[
 \sum_v\epsilon_v
       \langle\widehat D_Ip_i,\widehat D_IE_i\rangle
 +\langle\mathcal B\nabla^h_I\eta_i,
                   P_{\mathfrak m}(\widehat D_IE_i)^U\rangle=0.
 \tag{18}
\]

The first term comes from the bulk positive energy; the second is the electric work in the commuted sigma equation. Equation (17) proves their cancellation pointwise in the base. This is stronger than bounding the top trace by a trace theorem. There is no term `||gamma D_I E||` in the resulting energy estimate.

The remaining commutators have the following exhaustive differential types:

- `hat D^j hat F` times lower jets, with j<=m−1, from commuting covariant derivatives;
- derivatives of zeta_ext up to order m multiplying lower bulk jets, from expressing the physical connection through hat D;
- canonical torsion/metric tensors Lambda and their eta products;
- derivatives of the prescribed g,b coefficients and smooth algebraic curvature/messenger currents;
- derivatives of the selected Wilson force, discussed in section 7.

For example, `[hat D_0,hat D_i^m]` is a sum of `hat D^j ad(hat F_0i) hat D^{m−1−j}`. By (16) its worst endpoint curvature derivative has order m−1. The sigma commutators have the same canonical H curvature and the same trace order. Thus all noncancelled electric traces are lower by at least one derivative and can be estimated from bulk Hm. The canonical connection is metric compatible, so differentiating (11) adds no unaccounted symmetric connection term.

In a covariant prescribed base geometry, p_mu in (3) is a tangential covector and (6) includes its temporal charge component. The base metric connection preserves this tensor identity and the common kinetic pairings. For `G=g+ell(x,t)²dr²`, the unit internal normal is parallel along base directions; differentiating the conormal relation introduces no missing normal-frame rotation. Using a timelike energy multiplier on the base gives the same highest flux (18); geometric deformation/connection terms are volume or lower-order terms. The proof does not invoke ellipticity of a coordinate Hamiltonian at an arbitrary ADM shift.

## 6. Recovering every normal curvature derivative, including the zero-speed components

The evolution equations alone do not solve for the normal derivatives of E_r or H_ij. Their normal principal matrix has a kernel. The physical constraints supply exactly what is missing. In the flat base coordinates of (3), with `u=ell/g5²` and `v=g5² ell`, the identities are

\[
 \begin{split}
 D_r E_i&=D_t(vp_i)+D_i(vq),\\
 D_r p_i&=D_t(uE_i)-D_j(uH_{ji})-\mathcal J_i,\\
 D_r q&=-D_i(uE_i)-\mathcal Q,\\
 D_r H_{ij}&=D_i(vp_j)-D_j(vp_i).
 \end{split}
 \tag{19}
\]

The first and last lines are Bianchi. The second is the spatial Yang–Mills equation, with the densitized current sign defined by that equation. The third is **Gauss**, using the mechanical electric density and the full action current. In particular the PQ Gauss current includes C3(F_colour), and the colour one includes the contribution equivalent to the shifted canonical momentum. These algebraic curvature currents are not set to zero. The normal derivatives of u and v vanish because the selected ell is base dependent but r independent; their base derivatives are retained in (19).

Replace `D_mu=hat D_mu+ad zeta_mu^ext` in (19). All displayed normal derivatives are expressed through one time/tangential derivative, lower products and prescribed coefficients. Commuting with D_r creates `hat F_rmu`, whose second formula in (16) contains no tangential boundary curvature trace. Therefore induction recovers every mixed normal derivative through order m from the time/tangential jet energy and lower orders. No division by the zero normal eigenvalues of the evolution matrix is performed.

Schematically, let T_m be the sum of L2 time/tangential covariant jet norms through m of the first-order fields and sigma, and let N_m include all spatial bulk derivatives through m. On the stated positive smooth patch,

\[
 N_m\leq C_m\big(T_m+P_m(T_{m-1},\mathcal G_m)
                                  +\mathcal G_m T_{m-1}\big),
 \qquad
 \|\gamma\widehat D^{m-1}F\|_{L^2(\Sigma)}\leq C_m N_m.
 \tag{20}
\]

G_m denotes the required prescribed geometric bounds; P_m is a finite polynomial from lower products. The specific polynomial is not universal because the fixed action contains several invariant tensors. Its derivative order is: applying m−1 derivatives to a current uses at most m−1 derivatives of its first-order fields. The last estimate is the ordinary spatial trace theorem after normal recovery. It controls the lower traces in section 5, not the cancelled top trace.

These identities require the curvature-defining constraint F=dA+A², Bianchi and Gauss. For a smooth solution of the actual gauge equations, Bianchi is an identity, and covariant current conservation propagates Gauss. The junction charge condition propagates by the sigma Ward identity, including Wilson forcing and its bulk counterpart. A numerical or analytic approximation that violates these constraints cannot use (19) as if they were identities; their error equations must also be estimated.

As a negative control, omit Gauss in the Abelian principal system and take `E_r=f(r)`, all other curvatures zero, with f supported in the interior. It is a zero-speed solution of the evolution equations, obeys the homogeneous endpoint conditions, and has no time or tangential derivatives. Its arbitrarily large normal derivative is invisible to those energies. Gauss excludes it unless f' has the corresponding charge source. Thus the third line of (19) is indispensable, even away from every boundary.

## 7. Relative PQ and the full lower-order couplings

The relative field has `B_mu|ends=0` and gauge parameter zero at the ends. Put

\[
 P=D_tQ,\qquad R_i=D_iQ,\qquad S=\ell_l^{-1}D_rQ,
 \qquad \epsilon_v S_v=\bar J_v.
 \tag{21}
\]

The constant sources J are expressed in their declared endpoint trivializations. Every positive-order tangential/time covariant derivative of S has zero endpoint value, because B_mu and its tangential derivatives vanish there. The commuted scalar flux therefore vanishes at positive order. At order zero the exact source energy is `−2 Re sum J_v Q_v`; the massive interval completion in the earlier note bounds it below uniformly for ell>=ell_->0. Adding its fixed lower bound produces a coercive energy for Q,P,R,S. It would be incorrect to replace (21) by homogeneous Neumann data before subtracting the sourced background.

The scalar normal recoveries follow directly from its definitions, commutators and wave equation. For example

\[
 D_rQ=\ell S,\quad
 D_rP=D_t(\ell S)+iF_{0r}Q,\quad
 D_rR_i=D_i(\ell S)-iF_{ri}Q,
 \tag{22}
\]

and D_r S is determined by the P evolution, with the prescribed density factors. The signs in (22) use `D=partial−iB` and `[D_mu,D_nu]=−iF_mu nu`. PQ curvature obeys the analogous four lines of (19), with its full Gauss source. Its essential tangential E_i and H_ij traces vanish, so Maxwell boundary flux and every adapted positive-order flux vanish without imposing an incorrect zero normal electric flux.

The mixed topological currents are the actual F_A F_A and F_B F_A algebraic products of first-order curvatures. Their zero-order energy exchanges cancel, as proved in the preceding bosonic note. At order m they are estimated by covariant Leibniz and Sobolev multiplication on the **four-dimensional bulk** slice. With m>=5 these products and the required lower W1,infinity controls are within the same order. An energy-only L2 curvature estimate does not suffice; the existing curvature-concentration counterexample still applies.

The chosen Wilson potential is nonlocal only in r. Its covariant differentiated parallel-transport formula uses integrals of F_mu r and the endpoint sigma/reduction insertions. Its mth base derivative involves at most m−1 derivatives of these curvatures, together with the corresponding sigma jets and prescribed b derivatives. Unitary transport and the three-dimensional base Sobolev product estimate make the force a same-order smooth term on this positive patch. Its endpoint sigma force and distributed normal gauge force must both be retained for the Ward and energy identities. There is no independent Higgs field in this estimate.

## 8. What has actually been proved at high order

For every **already smooth constrained solution** on the positive patch, commute the joint first-order equations with all ordered base time/tangential adapted derivatives through m, add their positive bulk and sigma energies, and add the source-shifted PQ energy and lower position norms when needed. Denote the resulting norm by E_m. Equations (17)–(18) eliminate all top electric boundary traces. Equations (19)–(22) recover the full normal derivatives. Covariant Leibniz, the trace theorem at the lower order in (20), and Sobolev multiplication then give

\[
 \frac d{dt}E_m^2\leq
 P_m\big(1+E_m,\mathcal G_{m+1},\ell_-^{-1},\ell_+,
                    \mathcal B_-^{-1},\mathcal B_+\big),
 \qquad m\geq5.
 \tag{23}
\]

Here P_m is finite on bounded arguments and uses **no field derivative of order m+1** and no separately postulated mth electric trace. This is a same-order polynomial a priori bound. It can be kept in the usual product-estimate form with lower W1,infinity factors times the high norm; (23) does not by itself assert the Lipschitz coefficient/difference estimate needed for a nonlinear iteration.

The derivative count in (23) is reviewable term by term: the highest boundary flux is zero; connection-curvature commutators differentiate (15) at most m−1 times; the endpoint part is estimated by (20); differentiated adapted extensions use at most m sigma jets; current products use m bulk jets; normal recovery at order m differentiates the currents only m−1 times. Metric and warp connections use the declared geometric derivatives G_{m+1}. Covariant Sobolev product bounds can be obtained by applying scalar Sobolev inequalities to the norms of successive covariant derivatives; the pointwise Kato inequality avoids assigning an independently high ordinary potential norm to a unitary connection.

The compatible initial hierarchy includes all time derivatives of the geometric essential conditions, (6), (21), the sigma defining/Maurer–Cartan relations, curvature definition, Gauss and the gauge conditions actually chosen. It is not just a value boundary condition on arbitrary velocities. For example differentiating (21) once gives the source/radius/electric corner equation already derived in the previous note. The charge condition is the temporal part of (6), not a condition that all relative PQ normal electric flux vanishes.

The estimate applies with prescribed smooth g,b. If g,b are themselves evolved, their high norms and their equations must be included in the energy. The matter stress in this bosonic body uses algebraic first-order curvatures and messenger derivatives, so its derivative count is compatible with the usual one-higher potential order for a harmonic gravitational wave block. That observation is **not** a proof of the coupled constrained Einstein/gauge approximation theorem.

The new result is therefore a joint nonlinear boundary a priori estimate plus normal recovery, not merely the zero-order energy identity. It repairs the former half-derivative loss of the top physical electric trace for smooth solutions. It does not claim existence merely from that estimate.

## 9. The exact remaining nonlinear construction, with a failed shortcut

The unresolved step is a convergent approximation and difference theorem that preserves the actual gauge/sigma boundary structure and controls its constraints. Two facts prevent declaring that step automatic.

First, the adapted connection depends on the current sigma and on normal gauge transport. Its curvature bounds are controlled along a solution by (10), (14), (16) and Gauss/Bianchi. A frozen-coefficient or smoothed iterate has to satisfy those identities, or carry controlled error equations for them. Uniform estimates for one smooth solution do not prove that an arbitrary approximation retains the necessary constraint-based normal recovery. The physical K endpoint group and the independent sigma must be present in the approximation; replacing them by a fixed diagonal boundary gauge group changes the problem.

Second, the simplest ordinary-coordinate Picard difference has a specific bad term. Let C_n be the moving sigma current map frozen at iterate n. The difference of two linearized conormals and sigma electric couplings contains

\[
 \delta p_i=-C_n^*\delta\eta_i-(\delta C_n)^*\eta_i^{old},
 \qquad
 \delta(\partial_t\eta_i)=C_n\delta E_i
                           +\delta C_n E_i^{old}+\cdots.
 \tag{24}
\]

The matched terms cancel, but their energy difference still contains

\[
 -\langle(\delta C_n)^*\eta_i^{old},\gamma\delta E_i\rangle
       +\langle\delta\eta_i,\delta C_n\gamma E_i^{old}\rangle.
 \tag{25}
\]

After commuting to the proposed contraction order, the first term again pairs a coefficient difference with a top trace. A plain trace theorem or an ordinary collar lift does not bound it in the desired norm without paying additional regularity. Formula (18) for an individual adapted solution does not make (25) vanish between two different adapted connections. A correctly transported covariant difference/good unknown, together with a compatible gauge reconstruction, may cancel or redistribute it; that estimate is **not** proved here. This is a precise failed Picard argument, not a counterexample to well-posedness of every formulation.

There is a related gauge reconstruction issue. Curvature energies do not control pure-gauge spatial connection derivatives. In temporal gauge one can propagate a specified smooth connection representative by `partial_t A=E`, but the comparison of moving boundary frames and the desired ordinary Sobolev potential orders still needs a compatible gauge estimate. A mixed Hodge/Lorenz/Coulomb estimate must use the actual geometric reductions and sigma charges, including compact Gauss zero-mode conditions. It cannot be imported from a bulk-only problem with arbitrary boundary values.

The primary [Kreiss–Reula–Sarbach–Winicour theorem](https://arxiv.org/abs/0807.3207) concerns a specified symmetric-hyperbolic reduction with maximally dissipative boundary structure. The conservative sigma boundary energy here has not been shown to fit its entire nonlinear construction by the algebra above alone. The primary [Marta wave/Wentzell theorem](https://arxiv.org/abs/2404.05855) treats specified semilinear subcritical nonlinearities; it does not establish the needed derivative gauge-current and independent-coset comparison theorem. These results motivate proof mechanisms, not an automatic upgrade of (23).

No universal full bosonic-body existence claim is made in this note. What is now explicit is the exact derivative cancellation, its adapted connection and torsion terms, the potentially dangerous time-connection curvature, all normal zero-mode recoveries, the relative PQ/source treatment, and the remaining term (25) that a nonlinear comparison construction must handle. The already proved stationary full linear hierarchy and the smaller nonlinear real-messenger/gravity sector remain separate valid results.
