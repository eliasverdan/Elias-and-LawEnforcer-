# Prescribed spacetime-dependent graph fermions: domain, regularity and moving source frames

Date: 2026-09-07. Status: analytical construction on the positive, fixed-rank, complete-carrier stratum. This note proves a prescribed-background result and supplies its compatibility and regularity estimates. It does not assert local existence for the nonlinear Einstein–gauge–sigma–coefficient system, a quantum construction, or an extension through a degenerate kinetic matrix or collapsing edge.

The action and signs are those of [FOUNDATION_ACTION_GRAPH_2026-09-07.md](FOUNDATION_ACTION_GRAPH_2026-09-07.md), especially equations (10), (13)–(19), (31)–(37). The fixed product operator and neutral reality are established in [FOUNDATION_PROPAGATION_CAUSAL_2026-09-07.md](FOUNDATION_PROPAGATION_CAUSAL_2026-09-07.md) and [NEUTRAL_DOMAIN_COMPLETION_2026-09-07.md](NEUTRAL_DOMAIN_COMPLETION_2026-09-07.md). The field inventory remains [FOUNDATION_CONFIGURATION_FIELDS_2026-09-07.md](FOUNDATION_CONFIGURATION_FIELDS_2026-09-07.md): no independent Higgs, Bott carrier or additional fermion species is introduced here.

## 1. The precise problem and result

Let Sigma be a closed smooth spin three-manifold and initially use the ultrastatic base metric `g=−dt²+h`. Each edge has coordinate `0<=r<=1` and metric `G_e=g+ell_e(t,x)²dr²`, with `ell_s=sL0 b/4`, `ell_l=L0 b`. The selected dimensional masses, gauge densities and boundary action remain fixed at L0 as in the action note. In particular `K_v=L0 exp H_v(c)`; this is not the earlier special rescaling `K proportional to L`.

On a compact time slab require smooth prescribed coefficients, a fixed finite graph and complete physical carriers, and uniform bounds

\[
 0<\ell_-\leq\ell_e(t,x)\leq\ell_+,\qquad
 0<k_-I\leq K_v(t,x)\leq k_+I.
 \tag{1}
\]

The actual source maps and their ranks are fixed, or are smoothly transported as in section 5. K commutes with the source chirality matrix. The completed neutral sector obeys its full Real/Clifford relations. Smooth gauge and spin connections, physical bulk masses, supported boundary B matrices, and all bounded frame-connection terms are allowed. A coefficient has to be bounded together with the derivatives used below; smoothness on this compact geometry supplies this locally in time. None of these requirements follows from a sampled determinant.

The resulting statements are:

1. At every time, the action-derived spatial Hamiltonian is self-adjoint on the **augmented first-order domain**, with a uniform estimate controlling both the normal bulk derivative and the tangential derivatives of every boundary state.
2. After a full moving-frame transport, the domain is fixed as a set. C2 time dependence in the operator coefficients, with the indicated spatial control, gives the unique strong domain-preserving propagator by a verified common-domain theorem. The propagator is an isometry between the physical positive Hilbert metrics and respects neutral reality and base causal support.
3. For smooth coefficients and the explicit initial compatibility tower, a finite-jet argument gives all finite Sobolev orders. It treats the unselected endpoint trace as part of the proof, rather than omitting it from differentiated boundary equations.

Here “prescribed” includes spatially dependent c,b,Sigma and connections. It does not mean those functions satisfy their sourced nonlinear field equations. For the full coupled system, a Sobolev-tame coefficient dependence, a compatible nonlinear iteration and propagation of its gravitational/gauge constraints are still separate obligations.

## 2. Hilbert metric, source trace and the actual operator

Use the unnormalized fields of the action note. On a spatial slice the reference vector space is

\[
 \mathcal H_0=\bigoplus_e L^2(\Sigma\times[0,1];E_e)
               \oplus\bigoplus_v L^2(\Sigma;F_v),\qquad
 G(t,x)=\operatorname{diag}(\{\ell_e I\},\{K_v\}).
 \tag{2}
\]

The spin volume density is included in the reference measure. The physical inner product is `integral u†Gv`. Write `u=(psi,v)` and the two source traces as `x=X gamma psi`, `y=Y gamma psi`. They obey the polarized Green identity of the action note; the boundary component is constrained by `v=x` on the operator domain. The Hilbert completion itself has an independent endpoint coordinate: there is no bounded trace map from bulk L2 to its boundary L2 summand.

For fixed source maps, define

\[
 \mathcal Y=\{(\psi,v):\ 
 \psi\in H^1_xL^2_r\cap L^2_xH^1_r,\quad
 v\in H^1_x(F),\quad v=X\gamma\psi\}.
 \tag{3}
\]

This is the usual bulk H1 space on the product, with the **additional** H1 requirement on its selected trace. An arbitrary bulk H1 trace is only H1/2. All norms and the trace relation in (3) are bundle norms; local frames do not assert a global trivialization of every admitted gauge bundle.

In a local source/spin frame the action-derived operator has the form

\[
 \begin{split}
 H_{\rm bulk}\psi&=
  (-i\tau_2\ell_e^{-1}D_r-\tau_1M_e)\psi
       -\chi D_{\Sigma,\ell}\psi+V_{\rm bulk}\psi,\\
 H_vu&=K_v^{-1}(B_vv+y_v)-\chi_vD_{\Sigma,K}v+V_vv.
 \end{split}
 \tag{4}
\]

The spatial metric connections in `D_Sigma,ell` and `D_Sigma,K` are those of the symmetrized action. More invariantly, if the tangential principal part in a fixed density/frame is `−i alpha^a partial_a` and `G alpha^a` is Hermitian, its symmetric realization is

\[
 -i\alpha^a\partial_a
       -\frac i2G^{-1}\partial_a(G\alpha^a),
 \tag{5}
\]

plus the appropriate spin/gauge and frame connections. Formula (5) includes derivatives of the Clifford frame and volume density when these are represented in the coefficients. In the fixed product spin frame it gives the `one half ell^−1 d ell` and `one half K^−1 D K` terms already derived in the action. These terms are generally different in the bulk and endpoint summands. They are bounded zero-order operators on the positive smooth stratum, but need not preserve (3).

The evolution generator is

\[
 \mathcal A(t)=-iH(t)-C(t),\qquad
 C(t)=\tfrac12G^{-1}\dot G,
 \qquad \partial_tu=\mathcal A(t)u,
 \tag{6}
\]

in the original fixed source frame. After a time-dependent frame change, additional connection terms are retained as in section 5; (6) is not reapplied by discarding those terms. The invariant identity is `A†G+GA=−Gdot`, with the spatial integrations and the augmented trace domain understood.

The full principal symbol uses the matched boundary Weyl operator. Replacing it by a scalar boundary kinetic operator, dropping conjugate neutral sheets, or letting a “neutral only” truncation move through charge-mixing sigma backgrounds is a different problem. The theorems below refer to the actual full Clifford source structure.

## 3. Frozen high-frequency estimate and maximality

### 3.1 The frozen model

Choose a base coordinate/frame patch in which the geometric source projector is constant. Freeze base-position coefficients at a point, retaining their smooth r dependence if desired. Denote the resulting internal graph operator by D_j and its constant positive Hilbert metric by G_j. It is the self-adjoint augmented interval operator already proved in the common-domain construction. Its grading chi preserves its domain and anticommutes with D_j. In particular `[K_j,chi_v]=0`; the allowed B blocks and the full neutral carrier have the required support identities. Any extra bounded Hermitian endomorphism can instead be left among lower-order terms.

Fourier transformation in the three base coordinates gives

\[
 H_j(\xi)=D_j-\chi\,\sigma_j(\xi),\qquad
 H_j(\xi)^2=D_j^2+|\xi|_{h_j}^2 I.
 \tag{7}
\]

The neutral spin/conjugation identification gives precisely the same Clifford square on the completed carrier. This is not a claim about a truncated scalar-in-spin neutral matrix. Equation (7), together with the interval graph norm, gives uniformly over the frozen models

\[
 \|u\|_{\mathcal Y_j}\leq
       C\big(\|H_ju\|_{\mathcal H_j}+\|u\|_{\mathcal H_j}\big).
 \tag{8}
\]

The interval estimate controls `partial_r psi` from the bulk component; the unselected y trace is bounded by that H1_r norm. The spatial Fourier norm in (7) controls the endpoint H1 norm as well as the bulk tangential norm. For either sign and lambda sufficiently large,

\[
 R_j^\pm(\lambda)=(H_j\pm i\lambda)^{-1},\qquad
 \|R_j^\pm\|_{\mathcal H_j\to\mathcal H_j}\leq\lambda^{-1},
 \quad
 \|R_j^\pm\|_{\mathcal H_j\to\mathcal Y_j}\leq C.
 \tag{9}
\]

One can use the Fourier direct integral on R3 for these local models, so no artificial condition at the lateral edge of a coordinate patch is introduced. Uniform positivity and finitely many bounded coefficient ranges make C uniform.

This is the relevant parameter estimate for the hybrid problem. It supplies the missing high-frequency control that positivity or frozen self-adjointness alone did not supply. It is not an assertion that a conventional bulk-only Lopatinski condition automatically covers a dynamic boundary variable. The boundary Dirac principal operator and its positive Hilbert summand are essential to (7)–(9).

### 3.2 Variable coefficients: the estimate

Use a finite coordinate cover with bounded overlap and a smooth real partition `sum_j phi_j²=1`. Each phi_j multiplies the bulk and all endpoint components by the same base function; it therefore preserves the trace domain. In each patch straighten source frames, identify densities with a fixed measure, and freeze the principal coefficients. The differences in `ell^−1 partial_r`, the tangential principal symbol, and the coefficient of the source trace `K^−1 y` can be made arbitrarily small as bounded maps Y->H by shrinking the base patch. Connection/mass terms that involve derivatives of the coefficients are bounded H->H and are not required to be small.

Apply (8) to `phi_j u`. The commutators `[H,phi_j]` are bounded multiplication operators, including at the endpoint. Absorbing the small principal/trace-coefficient error and summing over the cover gives

\[
 \|\psi\|_{H^1_xL^2_r}
 +\|\partial_r\psi\|_{L^2}
 +\|v\|_{H^1_x}
 \leq C_*\big(\|Hu\|_{\mathcal H_t}+\|u\|_{\mathcal H_t}\big),
 \qquad u\in\mathcal Y.
 \tag{10}
\]

The reverse boundedness Y->H follows directly from (4) and the trace theorem. Constants are uniform on a compact positive coefficient stratum with uniform spatial modulus of continuity and bounded first-order/connection coefficients. They are not claimed uniform as K or an edge length degenerates.

### 3.3 A resolvent construction, not just an a priori estimate

Symmetry of H on Y follows by summing the polarized bulk Green form, the `K^−1 y` endpoint component, and the spatial integrations in (5). It remains to prove maximality. Define the localized parametrix

\[
 Q_\lambda^\pm=\sum_j\phi_j R_j^\pm(\lambda)\phi_j.
 \tag{11}
\]

Inputs are extended by zero into the local R3 frozen problem and outputs are restricted after the outer cutoff. These maps take H into Y. Direct calculation gives

\[
 (H\pm i\lambda)Q_\lambda^\pm
 =I+E_\lambda^\pm,
 \qquad
 \|E_\lambda^\pm\|\leq C_{\rm ov}\delta
                 +C_{\rm cut,low}/\lambda.
 \tag{12}
\]

Here delta bounds the oscillation of the principal and response-trace coefficients in each patch. The first term uses the uniform H->Y estimate in (9); the second uses its H->H estimate. The bound is independent of the number of patches: Cauchy–Schwarz at each output point uses the overlap bound, while `sum ||phi_j f||²=||f||²` controls the input sum. Derivatives of the chosen cutoffs enter `C_cut,low`; choose the patches first to make the first term below one quarter and then lambda large to make the second below one quarter. It is not necessary to pretend that increasingly fine cutoff derivatives remain small.

Thus `Q_lambda^pm (I+E_lambda^pm)^−1` is a right inverse for both nonreal shifts. Smooth trace-compatible sections are dense in Y. They are also dense in H: arbitrary endpoint Hilbert data can be approximated by smooth traces supported in arbitrarily thin bulk collars, whose bulk L2 norm tends to zero. Formula (10) makes H closed on Y. A closed densely defined symmetric operator with both `H+i lambda` and `H−i lambda` onto is self-adjoint. This proves

\[
 \operatorname{Dom}H(t)=\mathcal Y_t
 \quad\hbox{and the uniform graph-norm equivalence (10).}
 \tag{13}
\]

No claim about the domain of an adjoint has been inferred from formal symmetry alone. The explicit two-sided resolvent construction supplies that step.

## 4. Prescribed spacetime dependence and the common-domain evolution

First keep the source projector fixed, possibly spatially nonconstant. Its domain (3) is independent of time; changes of K and ell affect the Hilbert metric and operator coefficients rather than the trace relation. Equations (10)–(13) show that all frozen generator graph norms are equivalent to the same Y norm. With C2 coefficient dependence in time and the stipulated spatial bounds, `A(t)` is C1 as a bounded map Y->H0. Derivatives of `K^−1y` remain bounded Y->H by the same trace estimate.

Let `c0=one half sup ||G^−1/2 Gdot G^−1/2||`. Each frozen `−iH(t)` is unitary in its t metric, and its bounded temporal-connection perturbation has an exponential bound. Adjacent physical norms differ by at most `exp(c0|t−s|)`. In a chronologically ordered product of frozen groups, these changes telescope along the slab: one obtains a partition-independent bound, rather than multiplying an unrelated M>1 for every factor. Bounded additional frame potentials only change the exponential growth constant.

The precise common-domain result used is [Kato, *Linear evolution equations of “hyperbolic” type* (1970), Proposition 3.4, Theorem 6.1 and Remark 6.2](https://ilorentz.org/beenakker/MO/Kato_1970.pdf). Its inputs here are the stable generator family, the dense common domain Y, and C1 regularity Y->H0. In its notation use generator `−A(t)` and the domain isomorphism `S(t)=lambda−A(t)`. The common resolvent and graph estimates give the required bounded isomorphisms and C1 dependence; the similarity commutator is zero. This is the same theorem as in the time-only note, but its previously missing spatial graph estimate and maximality have now been proved in section 3.

Consequently there is a unique invertible propagator with

\[
 U(t,s):\mathcal H_s\longrightarrow\mathcal H_t,
 \quad U(t,s)\mathcal Y_s=\mathcal Y_t,
 \quad \partial_tU(t,s)u=\mathcal A(t)U(t,s)u,
 \quad U(t,s)^\dagger G(t)U(t,s)=G(s).
 \tag{14}
\]

The derivative is strong in H for domain data. Strong continuity holds in the graph domain as well as in H. The isometry is between physical fibres and does not discard either endpoint kinetic probability or the derivatives of K. The antiunitary neutral involution is preserved on the full completed carrier. Its physical Majorana/Pfaffian half-weight remains an action/counting factor; no extra neutral species has been added to obtain (14).

Multiplication by a base cutoff f preserves Y, commutes with the internal source relation, and has Hamiltonian commutator norm at most `|df|_h` in the ultrastatic case. The usual localized norm identity therefore gives base propagation speed one, with retarded/advanced solutions obtained from (14). This statement concerns base causality. It does not turn an explicitly nonlocal graph Wilson potential into a local interaction in r.

## 5. Moving sigma frames and source projectors

An actual smooth fixed-rank source projector admits local unitary bundle frames. There is also a global-in-time transport over a compact time interval relative to its initial bundle, even if that bundle has no global constant frame. For an orthogonal projector P(t,x), solve

\[
 \partial_tW_v=[\dot P_v,P_v]W_v,\qquad W_v(0,x)=I.
 \tag{15}
\]

The generator is anti-Hermitian. Differentiating `W_v† P_v W_v` gives zero, so `P_v(t)=W_v P_v(0)W_v†`. Smoothness in x and t follows from the finite-dimensional ODE and its differentiated equations. Apply it to the whole compatible projector/Real structure, rather than independently rotating inconsistent truncated sectors.

An endpoint matrix by itself is insufficient for an operator-domain theorem. Extend its anti-Hermitian generator into a disjoint collar of that end using a smooth r cutoff, and solve the analogous ODE on the entire edge bundle. The endpoint values agree with (15), both bulk chiral components receive the same internal transport, and the endpoint source coordinate is transported with the induced source map. Disjoint collars permit independent prescribed endpoint transports; transform bridge matrices and all source maps with them. This constructs a bounded invertible map on H and on every finite Sobolev space, with

\[
 \mathscr W(t)\mathcal Y_0=\mathcal Y_t,
 \qquad
 \widetilde{\mathcal A}
 =\mathscr W^{-1}\mathcal A\mathscr W
          -\mathscr W^{-1}\partial_t\mathscr W,
 \qquad
 \widetilde G=\mathscr W^\dagger G\mathscr W.
 \tag{16}
\]

Spatial and normal derivatives of W produce their required connection terms. The transformed boundary K, B, Majorana map, grading and neutral Real involution accompany the same transport. A general unitary frame identification used in this proof is not being declared an additional physical gauge transformation. If a simultaneous full-carrier transport does not exist for proposed projector data, those data do not satisfy the theorem's hypotheses.

The transformed generator obeys the transformed metric identity. Its temporal connection includes both terms in (16); replacing it by an arbitrarily chosen flat metric connection would change the selected action. The estimates and common-domain proof then apply to the transformed coefficients, and (14) is transported back.

For spatial differentiations it is convenient to choose a **fixed domain connection** after this time transport. On the initial projector bundle one may use

\[
 \nabla^P=P\nabla^0P+(1-P)\nabla^0(1-P),
 \tag{17}
\]

and extend it into the edge collars. It preserves P and induces the connection on x, so `nabla^D(v−X gamma psi)=0` whenever the trace relation holds. This is a device for Sobolev estimates, not a replacement for the physical connection in the action. Their difference is retained among smooth coefficients. A finite collection of smooth base vector fields spanning T Sigma makes these differentiated norms global without assuming one coordinate frame exists on Sigma.

In the common graph's physical gauge, the endpoint geometric reductions/projectors are normally fixed and sigma enters K,B and connections. Removing A_r by a Wilson gauge can make P appear to move. Equations (15)–(17) apply only when all induced connections and both source traces are transformed; a rotating P with the old tangential operator is not equivalent. The projector force `Re[(delta_P x)†y−(delta_P y)†x]` in the action variation remains present when that representation is used. An analytic frame transport does not remove it from sigma or gauge equations.

## 6. Higher derivatives: closing the unselected-trace commutators

### 6.1 The precise derivative difficulty

The first-order theorem alone does not imply preservation of every Sobolev space. Differentiating `ell^−1 partial_r psi` produces a normal derivative of a lower jet. Differentiating `K^−1 y` produces the unselected trace of that jet. Omitting this term would invalidate the regularity needed for a boundary stress tensor. Nor may one infer that `C(t)` preserves Y; in general it does not.

There is nevertheless a closed finite-jet argument for **smooth prescribed coefficients and compatible data**. Work after (16) and use the fixed domain connection (17). In this frame write the bulk evolution locally as

\[
 \partial_t\psi=A^r(t,x,r)\partial_r\psi
             +\sum_a A^a(t,x,r)\nabla_a^D\psi+A^0(t,x,r)\psi,
 \qquad (A^r)^{-1}\ \hbox{uniformly bounded}.
 \tag{18}
\]

The normal matrix is invertible because the finite edge length is positive and the normal Clifford matrix is invertible. All coefficients and their required derivatives are bounded. A finite global spanning family of domain derivatives can replace the coordinate index a in (18).

Define first jets `w_0=partial_t u`, `w_a=nabla_a^D u`. The bulk equation gives the **exact** reconstruction

\[
 \partial_r\psi=(A^r)^{-1}
       \left((w_0)_{\rm bulk}-\sum_a A^a(w_a)_{\rm bulk}
                                  -A^0\psi\right).
 \tag{19}
\]

On a unit interval every H1 function satisfies

\[
 \begin{split}
 f(0)&=\int_0^1 f(r)\,dr-\int_0^1(1-r)f'(r)\,dr,\\
 f(1)&=\int_0^1 f(r)\,dr+\int_0^1r f'(r)\,dr.
 \end{split}
 \tag{20}
\]

Consequently each response trace `y_v=Y_v gamma psi` is a bounded linear map of the Hilbert vector `(u,w_0,w_a)`, by inserting (19) into (20). The bound uses the actual bulk normal equation, not a nonexistent L2 trace theorem. Coefficients may depend on r: the integral kernels are then smooth bounded matrix functions of r. All couplings remain at the same base point x.

### 6.2 A genuine bounded prolongation

Differentiate the bulk and boundary equations with a time derivative or a domain derivative. The diagonal highest-order operator acting on each differentiated u is the same A(t). The remaining terms have only the following forms:

- coefficient derivatives multiplying u or its time/tangential first jets;
- coefficient derivatives multiplying `partial_r psi`, replaced by (19);
- coefficient derivatives multiplying y, replaced by (19)–(20);
- curvature and frame commutators, which are lower-order matrix terms or first tangential derivatives already among the jets.

Thus the first prolongation is an actual equation on a finite direct sum of the same augmented Hilbert space,

\[
 \partial_t\mathbf J_1
   =\big(\operatorname{diag}(\mathcal A,\ldots,\mathcal A)
                        +\mathcal B_1(t)\big)\mathbf J_1,
 \qquad \mathbf J_1=(u,w_0,w_a),
 \tag{21}
\]

where B1 is bounded on that Hilbert space. It consists of smooth multiplications, finite endpoint matrices, and bounded interval integrals of bulk components into endpoint components. Its time derivative and its commutators with the chosen tangential domain derivatives are bounded at the corresponding coefficient regularity. The interval-integral replacement is a proof device for the differentiated equation; it has not changed the original physical boundary action.

The block-diagonal family has common domain `Y⊕...⊕Y`, and its bounded perturbation (21) is stable by Duhamel's estimate in the changing physical norms. It is C1 from that domain to the ambient Hilbert space. The same precise Kato common-domain theorem therefore applies to (21).

There is no assumption that these extra variables are independent physical fields. To identify them with derivatives, start with the already proved solution `u in C(Y) intersect C1(H)`. Its first time and tangential derivatives exist in H. Differentiate its weak equation; the connection (17) preserves the trace relation, so this also differentiates the boundary equation without inventing extra trace values. Formula (19) is valid for this solution, and (20) is valid in L2_x. Thus its derivative vector satisfies (21) in the weak/transposition sense.

Weak uniqueness is available here, rather than assumed: the backward dual problem in the physical metric has the same diagonal generator and a bounded metric-adjoint perturbation. It also preserves the dense domain by the same theorem. Pairing a weak solution with those backward domain solutions shows that zero initial data imply zero solution. Equivalently, time and domain-preserving tangential difference quotients give the same identity. Hence the actual derivatives equal the unique propagator solution of (21). When their initial values lie in Y they remain in Y strongly.

The construction iterates. The bounded class just described is closed under time differentiation and tangential commutation. On each higher prolongation the diagonal normal bulk coefficient remains invertible; its additional bounded bulk terms enter the right side of (19). The same interval identities control its response traces. At every finite order m one obtains

\[
 \partial_t\mathbf J_m
       =\big(\operatorname{diag}\mathcal A+\mathcal B_m(t)\big)
                       \mathbf J_m,
 \qquad \mathcal B_m(t)\in\mathcal B(\mathcal H_0^{N_m}).
 \tag{22}
\]

The finite number N_m is an analytic prolongation count only. For coefficient smoothness of sufficiently high finite order (C^{m+3} is a conservative sufficient assumption here), B_m is C1 in time and has the needed bounded commutators. Repeated weak uniqueness identifies all jets. This is an explicit bounded perturbation theorem for the prolonged system; it is not an unsupported assertion that a nonautonomous propagator preserves powers of its frozen Hamiltonian.

### 6.3 Compatibility and the resulting Sobolev estimate

In the common transported domain define the initial formal time jets recursively by

\[
 u^{[0]}=u_0,\qquad
 u^{[p+1]}=\sum_{j=0}^{p}{p\choose j}
       (\partial_t^j\mathcal A)(0)\,u^{[p-j]}.
 \tag{23}
\]

To assert k spatial derivatives, require initial spatial regularity and the full domain conditions on all time/tangential jets of total order at most k−1. In particular

\[
 u^{[p]}\in\mathcal Y\quad(0\leq p\leq k-1),
 \qquad
 (u^{[p]})_v=X\gamma(u^{[p]})_{\rm bulk},
 \tag{24}
\]

and the corresponding tangential derivatives of these identities up to the remaining order. In an untransported moving frame the derivatives of X are included instead; (16) is precisely what converts that hierarchy into (24).

Already the first compatibility condition is substantive:

\[
 X\gamma(\mathcal A_{\rm bulk}u_0)
       =(\mathcal A u_0)_v.
 \tag{25}
\]

It couples a normal derivative of the initial bulk field to its boundary kinetic equation. It is not the static condition `y+Bx=0`. At each higher order the leading constrained normal jet has coefficient `X A^r`, which is surjective onto the source space because X has full source rank and A^r is invertible. Smooth compatible endpoint jets can therefore be chosen recursively, with their unconstrained complementary jets free; a collar extension realizes any **fixed finite** jet order. This is a finite-order extension assertion, not a proof of simultaneous arbitrary infinite boundary-jet extension.

The all-order compatibility class is nevertheless explicitly nonempty: choose a smooth nonzero bulk initial field supported away from every endpoint and take all endpoint coordinates zero. The local bulk differential operator and its time derivatives preserve that initial support in every formal jet (23), and every initial boundary jet vanishes. Such data satisfy the complete hierarchy. This observation does not assert density of interior-supported data in the augmented Hilbert space, nor does it make arbitrary nonzero boundary initial values automatically compatible to all orders.

The bounded jet evolution gives an energy bound

\[
 E_m(t)\leq C_m\exp(C_m|t-s|)E_m(s),\qquad
 E_m(t)^2=\sum_{p+|\alpha|\leq m}
       \|\partial_t^p(\nabla^D)^\alpha u(t)\|_{G(t)}^2.
 \tag{26}
\]

Use (19) for each lower jet and then differentiate its identity to recover normal derivatives. Inductively this controls the full bulk spatial H^k norm and the endpoint H_x^k norm from the compatible time/tangential hierarchy. In particular the estimate needed for the boundary/bulk stress includes

\[
 \psi\in C_tH_x^kL_r^2\cap C_tH_x^{k-1}H_r^1,
 \quad v\in C_tH_x^k,
 \quad \partial_r\psi\in C_tH_x^{k-1}L_r^2,
 \quad \nabla_a v\in C_tH_x^{k-1}.
 \tag{27}
\]

For smooth compatible data this holds at every finite k. It also holds at any fixed finite order under the stated sufficient coefficient regularity and corresponding compatibility conditions, by the strong finite-jet construction above and completion. No claim is made for an arbitrary H^k datum that fails (24).

For comparison, when all coefficients are time-independent, self-adjointness alone gives preservation of Dom H^k. The same localized derivative estimate and the invertible normal equation identify these powers with the spatial Sobolev spaces and the stationary hierarchy `H^j u in Y`. In the time-dependent problem that stationary hierarchy is replaced by (23)–(24), which also contains derivatives of K, ell and the moving frame.

## 7. What the estimate does and does not give to backreaction

For k>5/2 on the three-dimensional base, H_x^{k−1} is an algebra. The bulk components in (27), regarded as L2_r-valued fields, and their first derivatives give integrated bilinears in H_x^{k−1} by the Hilbert-valued product estimate and Cauchy–Schwarz in r. The selected endpoint field v lies in H_x^k; its tangential derivative bilinears lie in H_x^{k−1}. Equation (20), applied after tangential differentiation, also places the unselected trace y in H_x^{k−1}. Thus products such as `v† y`, the sigma projector force, and the boundary kinetic/current terms have the expected H_x^{k−1} regularity, with coefficient factors controlled on the positive stratum. For a fully local bulk product in all four spatial variables one uses the full H^k conclusion and its four-dimensional Sobolev threshold, rather than misusing the base-only algebra estimate.

This is the missing prescribed-field regularity input for the integrated graph stress. It is not yet a proof that the complete nonlinear equations map a particular finite Sobolev iteration space into itself with no loss. In particular:

- The finite-jet constants use derivatives of the prescribed coefficients. A nonlinear low-regularity theorem needs tame bounds in the actual evolving b,c,sigma,gauge and metric norms, not merely “smooth coefficients.” The physical coefficients include noncommuting K derivatives and moving-frame derivatives.
- The natural gauge conormal and sigma equations carry derivative fermion sources, including the projector force. Their own boundary compatibility and hyperbolic estimates have to be coupled to (24); solving only the fermion hierarchy does not solve that system.
- Finite-Grassmann expansions may make a later hierarchy triangular, but that is a further structure of the coupled equations. Treating a c-number spinor amplitude as a small parameter would be a different argument.
- The full gravitational/gauge constraint propagation and preservation of positive kinetic/length bounds must be shown along the resulting coupled evolution.

The present theorem removes the earlier objection that spatial variation alone leaves the augmented fermion domain entirely unproved. It does not remove those nonlinear closure obligations.

## 8. Explicit limits and negative controls

**Dropping the boundary H1 requirement fails.** A bulk H1 trace need not be H1. In a flat half-cylinder, take tangential Fourier coefficients `a_n=n^−5/4` at frequencies `(n,0,0)` and bulk extensions `a_n exp(−nr)`. Their bulk H1 norm is comparable to `sum n|a_n|²<infinity`, while the selected boundary H1 norm is comparable to `sum n²|a_n|²=infinity`. This is an actual domain counterexample, not a numerical condition-number observation.

**Endpoint-only whitening fails to fix the domain.** Sending `v` to `K^(1/2)v` without a matching bulk trace transport changes `v=X gamma psi` to a coefficient-dependent constraint. Treating the normalized boundary variable as if the old fixed trace relation still held discards precisely the variable-domain issue. The unnormalized metric (2), or the full transport (16), avoids it.

**A variable metric connection need not preserve Y.** The bulk factor `dot ell/(2ell)` and endpoint factor `K^−1 dot K/2` do not generally coincide on the selected trace. Neither a square identity for the full variable operator nor a claim `C Y subset Y` is used above. Bounded perturbation on H with generator domain Y is the correct statement.

**An arbitrary ADM shift invalidates this elliptic proof.** A useful extension allows smooth prescribed lapse N>0 and shift beta with `|beta|_h <=(1−epsilon)N`. In the frozen model the symbol is `beta·xi+N H_D(xi)`, and

\[
 |\beta\cdot\xi+N\lambda_D(\xi)|
 \geq\epsilon N\sqrt{\lambda_\Gamma^2+|\xi|_h^2}
 \tag{28}
\]

on its two Clifford branches, up to bounded lower-order terms. This supplies (8) again. A smooth temporal spin/density identification and the full symmetrized connections then give the same argument. Thus the theorem extends to such prescribed ADM metrics on a compact slab; it does not require a permanently ultrastatic physical geometry.

The strict timelike-coordinate bound is a sufficient condition for this Hamiltonian elliptic method, not a necessary condition for Lorentzian hyperbolicity. At `N=1`, constant shift `beta=(1,0,0)` on a flat torus, a fixed internal eigenvalue lambda gives a Hamiltonian branch `n−sqrt(n²+lambda²)` for frequency `(n,0,0)`. This tends to zero while its tangential H1 norm grows like n. Consequently (10) fails in that coordinate slicing even though the slices remain spacelike. The counterexample forbids silently applying this particular graph estimate to arbitrary lapse/shift choices; another hyperbolic argument may work there.

**Degenerate or incompatible data are excluded.** K losing a uniform lower bound, ell tending to zero, a projector rank jump, loss of the full Real/Clifford source structure, or nonsmooth bundle/domain changes require a different problem. A finite-dimensional smooth unitary chart cannot continue through a rank change. No continuation theorem through any such event follows from (14).

## 9. Relation to symplectic reduction and to the literature

The boundary trace is a constraint in the regular configuration/domain, not a second freely assigned copy of a bulk value. On a fixed bosonic background, the reduced fermionic kinetic pairing is the pullback of

\[
 \Theta_F=\frac i2\left[
 \sum_e\int_\Sigma\!\int_0^1\ell_e
          (\psi^\dagger\delta\psi-\delta\psi^\dagger\psi)\,dr
 +\sum_v\int_\Sigma
          (v^\dagger K_v\delta v-\delta v^\dagger K_vv)\right]
 \tag{29}
\]

to `v=X gamma psi` at the regularity where that trace is defined, with the physical neutral half-weight. Variations of b,c and source frames also vary ell,K,X and generate mixed boson–fermion terms in its exterior derivative. They cannot be ignored when defining conjugate scalar/sigma momenta. Formula (29) is not permission to assign independent continuum bulk CAR and then substitute a boundary delta distribution; the finite constrained mass-matrix reduction and the continuum weak symplectic/domain distinction are treated in the companion foundation evolution synthesis. The Hilbert completion in (2) and the strong trace domain in (3) must remain distinct in that discussion.

The external PDE input used for the evolution step is precisely Kato's common-domain theorem cited in section 4. The local resolvent and jet arguments in sections 3 and 6 are supplied here because the usual bulk Dirac boundary theorems do not automatically include this augmented dynamic boundary space. For comparison, [Bartnik and Chrusciel, *Boundary value problems for Dirac-type equations, with applications*](https://homepage.univie.ac.at/piotr.chrusciel/papers/dirac/Dirac23.pdf), sections 3–7, explicitly distinguish formal symmetry from the weak-to-strong boundary regularity needed for solvability. Their spectral boundary conditions are not being identified with the present kinetic endpoint equation. The base-causal interpretation is consistent with [Bär, *Green-hyperbolic operators on globally hyperbolic spacetimes*](https://arxiv.org/abs/1310.0738); the actual hybrid cutoff/domain estimate is the one established above.

This note is a classical prescribed-background theorem for the selected full graph action on a positive fixed-rank stratum. It supplies maximality, trace regularity, moving-domain transport, the initial compatibility hierarchy and high-order estimates. It neither selects the action from metric geometry nor supplies the remaining coupled nonlinear, BV, renormalization or ultraviolet steps.
