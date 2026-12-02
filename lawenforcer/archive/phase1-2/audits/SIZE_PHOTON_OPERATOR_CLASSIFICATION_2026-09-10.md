# Size–photon response: local operator classification

## 1. Scope and fixed inputs

This note classifies the **parity-even Lorentz contraction of two gauge curvatures**, at total derivative order two, in the existing four-dimensional graph EFT. It does not classify the entire action, propose a new action, or calculate a vacuum. Each curvature counts as one derivative, including a graph derivative. Coefficients are smooth functions of undifferentiated scalar fields and admitted scalar spurions at the same support; derivatives of those coefficients, curvature tensors, and additional field strengths exceed this sector. Fermionic backgrounds vanish. The reference gauge curvature vanishes, the base scalars are constant, and an unbroken electromagnetic generator exists. A flat internal Wilson connection is compatible with these assumptions.

This is a derivative/tensor classification, not a claim that every scalar-dependent coefficient has the same magnitude in an effective expansion. A separately justified canonical-dimension, small-background-field or loop power counting can suppress some of these interactions. Such suppression requires specified scales and background amplitudes; it is not proved by the tensor count. The explicit radius comparison below changes an existing leading local response at the same scalar and derivative order.

“Parity-even” here specifies the photon tensor \(F_{\mu\nu}F^{\mu\nu}\), without a spacetime epsilon tensor. It does not silently impose an additional internal CP automorphism on all coefficient and source fields. The latter is separate data in the [field inventory, line 143](<<repo>/audits/FOUNDATION_CONFIGURATION_FIELDS_2026-09-07.md:143>). An overall CP-invariant pseudoscalar times \(F\widetilde F\) is a different photon tensor. At a CP-breaking reference, physical scalar mixing can require both tensors. Any additional exact CP lift must be applied to the invariant spaces below before calling their unrestricted coefficients CP-even.

The actual edge groups and fixed reductions are specified in the [inventory, lines 25–60](<<repo>/audits/FOUNDATION_CONFIGURATION_FIELDS_2026-09-07.md:25>):

\[
G_s=(SU(4)\times SU(2)_L\times SU(2)_R)/\mathbb Z_2,
\quad G_l=(SU(3)\times\operatorname{Spin}(5)\times U(1)_{6X})/\mathbb Z_6,
\]
\[
K=(SU(3)\times SU(2)_L\times SU(2)_R\times U(1)_{6X})/\mathbb Z_6.
\]

The short far end retains \(G_s\); the long far end retains \(K\). The junction has independent \(K_s\times K_l\) transformations and a field \(\Sigma\in(K_s\times K_l)/\Delta G\), where \(G\) is the faithful SM group. The [sigma and gauge-domain definition, lines 64–87](<<repo>/audits/FOUNDATION_CONFIGURATION_FIELDS_2026-09-07.md:64>) is essential: diagonal \(G\) is a stabilizer of a local sigma frame, not the complete junction gauge group.

The existing relative \(U(1)_{PQ}\) connection also lives on the long edge. Its tangential boundary connection is zero and it has no four-dimensional vector zero mode; see the [inventory, lines 169–182](<<repo>/audits/FOUNDATION_CONFIGURATION_FIELDS_2026-09-07.md:169>).

## 2. Completeness of the bulk tensor structures

In fixed graph coordinates, absorb lengths, densities and normalization conventions into symmetric internal bilinear forms \(H_e^T,H_e^N\). The general bulk term in this sector is

\[
S_{F^2}^{\rm bulk}=-\frac14\sum_e\int_X\!\sqrt{-g}\int_{I_e}\!dr\,
\left[H_e^T(q,r)(F_{\mu\nu},F^{\mu\nu})
+2H_e^N(q,r)(F_{\mu r},F^{\mu}{}_{r})\right]. \tag{1}
\]

There is no invariant contraction between one tangential two-form and one normal-curvature vector using only the base metric and scalar zero-jets: it would leave an unpaired Lorentz index. The graph is one-dimensional, so \(F_{rr}=0\). Derivatives of scalars cannot supply the missing index within the declared derivative budget. These facts exhaust the Lorentz structures. The existing graph theory does not have an independently imposed five-dimensional isotropy axiom; its [metric ansatz and scope, lines 16–24](<<repo>/audits/FOUNDATION_ACTION_2026-09-07.md:16>) therefore do not identify \(H^T\) with \(H^N\). Minimal five-dimensional notation would specialize them to \(\ell_e\rho_e\) and \(\rho_e/\ell_e\), respectively.

For a compact reductive algebra, an invariant symmetric bilinear form has one coefficient on each simple ideal and an arbitrary symmetric form on its abelian center. Cross terms between distinct simple ideals vanish: invariance against one factor and \([\mathfrak g,\mathfrak g]=\mathfrak g\) force them to vanish. The same argument excludes simple–abelian mixing. It also excludes mixing between independent, merely isomorphic simple factors.

| Support | Independent internal forms for each of \(H^T,H^N\) |
|---|---|
| Short bulk | \(SU(4),SU(2)_L,SU(2)_R\): **3** |
| Long bulk, including existing PQ | \(SU(3),\operatorname{Spin}(5)\), and a symmetric \(2\times2\) matrix on \((X,PQ)\): **5** |
| Both edges | **8 tangential and 8 normal coefficient functions** |

The off-diagonal \(X\)–PQ entry is allowed kinetic mixing. The absence of a PQ vector zero mode does not forbid the operator. Without PQ the original graph has six functions of each Lorentz type. The global quotient groups do not alter these adjoint bilinear counts.

This list assumes the existing bulk field content, with no new adjoint-valued scalar projector or preferred base vector. The PQ messenger supplies gauge-invariant scalar combinations such as its norm; it does not split a nonabelian bulk ideal. A Wilson holonomy is not a local undifferentiated bulk scalar: arbitrary functions of whole-edge transport cannot be inserted as primitive graph-local coefficients under this classification.

## 3. Tangential boundary operators and sigma dressing

On an endpoint or junction, tangential curvature traces admit

\[
S_{F^2}^{\partial,T}=-\frac14\sum_v\int_X\sqrt{-g}\,
B_v(q,\Sigma)(\mathbf F_{\mu\nu},\mathbf F^{\mu\nu}). \tag{2}
\]

The geometric Dirichlet cosets have zero tangential connection and curvature traces. Thus the short far-end space is \(\mathfrak g_s\), giving **3** invariant forms. The long far-end space is \(\mathfrak k\), giving **4**. PQ has identically zero tangential boundary curvature at both of its endpoints, so contributes no additional term to (2).

At the junction, \(\mathbf F\) lies in
\(W=\mathfrak k_s\oplus\mathfrak k_l\).
Choose a local representative \(U=(U_s,U_l)\) of \(\Sigma\) and dress
\(\widehat{\mathbf F}=\operatorname{Ad}_{U^{-1}}\mathbf F\).
Changing representatives by \(U\mapsto Uh\) acts by diagonal \(G\) on the dressed curvature. Every symmetric \(G\)-invariant form \(\beta(q)\) therefore gives the globally well-defined term \(\beta(q)(\widehat{\mathbf F},\widehat{\mathbf F})\). Conversely, evaluating any equivariant form at the reference coset gives such a \(G\)-invariant form. This establishes completeness and descent without assuming a global unitary gauge.

Under diagonal \(G\),

\[
W=2\,\mathrm{ad}_{SU(3)}\oplus2\,\mathrm{ad}_{SU(2)_L}
\oplus\mathbb R^4\oplus2V_{|Y|=1}. \tag{3}
\]

Each edge contributes the neutral directions \(T_R^3,X\), plus the real two-plane of charged \(SU(2)_R\) generators. The invariant symmetric forms are consequently

\[
\operatorname{Sym}_2(\mathbb R)\oplus\operatorname{Sym}_2(\mathbb R)
\oplus\operatorname{Sym}_4(\mathbb R)\oplus\operatorname{Herm}_2(\mathbb C),
\]
\[
\dim=3+3+10+4=\boxed{20}. \tag{4}
\]

The last summand follows because the real charged plane has complex commutant; self-adjoint maps on its two-copy multiplicity space are Hermitian complex matrices. Its imaginary off-diagonal entry is still a real symmetric bilinear on the full real space. An additional internal CP rule may restrict it; parity of the spacetime contraction alone does not.

Thus there are **27 tangential boundary coefficient functions** in this bounded symmetry sector, including sigma-dressed cross-edge terms. Counting only separate edge norms misses those terms. These are functions, not 27 fitted constants, and they are not claimed to be 27 independent size–photon observables.

The scalar coefficient fields comprise the implemented 312-real-coordinate chart; their supports and transformation qualifications are fixed in the [inventory, lines 122–143](<<repo>/audits/FOUNDATION_CONFIGURATION_FIELDS_2026-09-07.md:122>). Their family-frame invariant combinations, and covariant contractions with admitted targets or sources, may multiply the corresponding boundary forms. They do not introduce a local family gauge group. Sigma alone has no nonconstant invariant scalar function under the transitive \(K_s\times K_l\) action; its role here is tensor dressing. Fixed source components cannot be treated as invariant unless their transformation and support are retained.

The 312 fields are specified on \(X\) with boundary source supports. Multiplying a bulk term by a boundary coefficient requires an explicitly admitted pullback/coupling support if locality is also required in the graph coordinate. This issue does not affect boundary functions or the already global radius field \(b\). It is not resolved by silently extending all boundary tensors through an edge.

## 4. Domain and positivity qualifications

At the level of formal boundary jets, bilinears in \(F_{\mu n}|_v\), including cross-edge normal-curvature terms, are also covariant two-derivative expressions. They use the full appropriate adjoint trace spaces, not just \(\mathfrak k\): geometric Dirichlet connection components can have nonzero normal curvature. They are **not included in the 27**. Normal-derivative traces are not automatically defined on the original first-derivative form domain. Such terms can produce variations of normal derivatives and demand a new boundary variational realization. Their physical admissibility and invariant count require specifying that enlarged domain. Equation (2), in contrast, uses the admitted tangential boundary values. Even it changes natural rows unless further conditions are imposed.

The exact Card reference sets all tangential boundary gauge kinetics to zero; see the [normalization audit, lines 32–38](<<repo>/audits/PHYSICAL_GAUGE_NORMALIZATION_NEXT_2026-09-08.md:32>). This is a boundary of the positive cone. If \(B_v(q)\succeq0\) for both signs of every allowed neutral fluctuation and \(B_v(q_*)=0\), then

\[
\partial_\eta B_v(q_*)=0. \tag{5}
\]

Proof: for every vector \(u\), \(u^TB_v(q_*+t\eta)u\) has a minimum zero at \(t=0\), so its derivative vanishes; polarization recovers the full symmetric matrix. Therefore the 27 invariant functions are **not arbitrary healthy first jets at the zero-boundary-kinetic reference**. At a strictly positive boundary reference, sufficiently small first-derivative variations are allowed, but choosing it changes the reference quadratic action. Bulk forms are already strictly positive, so this obstruction does not remove the existing bulk \(h(b)\) witness. Positivity is also an independent requirement on the abelian mixing matrices and sigma-dressed boundary forms.

## 5. Projection to the local photon coefficient

Let \(Q_e(q)\) be the physical charge-normalized parallel generator, including its endpoint compatibility. For the current branch the normalization audit proves the [parallel zero-stiffness property, lines 70–85](<<repo>/audits/PHYSICAL_GAUGE_NORMALIZATION_NEXT_2026-09-08.md:70>): the photon has \(F_{\mu r}=0\), satisfies all geometric conditions and lies in the sigma kernel. Its short and long norms are \(8/3\) and \(3\), giving \(Z_\gamma=17b/3\) for the selected minimal coefficients. A unique isolated electromagnetic mode requires the generic symmetry-breaking pattern; enhancement has additional massless modes.

For the general tangential sector,

\[
Z_\gamma(q)=\sum_e\int dr\,H_e^T(q,r)(Q_e(q),Q_e(q))
+\sum_v B_v(q,\Sigma)(\mathbf Q_v(q),\mathbf Q_v(q)). \tag{6}
\]

The photon has zero PQ component in the current flat zero-mode kernel, so the \(X\)–PQ mixed term has no direct contribution to (6). It can affect heavy spectra and thresholds. Normal-curvature bilinears likewise give no primitive scalar–two-photon cubic vertex here: each factor vanishes to first order on a photon fluctuation, while the background curvature also vanishes. They can nevertheless change scalar normalization, massive modes and loops. This statement does not assume they are physically irrelevant.

For the direct local-vertex statement, restrict to the neutral scalar sector with a fixed physical charge generator and common massless gauge kernel; the actual size-response witness satisfies this restriction. Let \(q^A=q_*^A+e_i^A\phi_i+\cdots\), with canonical scalar modes satisfying \(G_{AB}e_i^Ae_j^B=\delta_{ij}\), after gravitational and scalar mixing have been treated. Normalize the external photon only at the background, \(F_{\rm can}=\sqrt{Z_*}\,f\). Then

\[
\boxed{g_{i\gamma\gamma}^{\rm local}=e_i^A\partial_A\ln Z_\gamma\big|_*},
\qquad \mathcal L\supset-\frac14g_{i\gamma\gamma}^{\rm local}\phi_iF_{\rm can}^2. \tag{7}
\]

This is coordinate covariant: \(d\ln Z_\gamma\) is a covector on scalar configuration space and \(e_i\) the normalized physical direction. With retained graph profiles the contraction is a functional pairing. Arbitrary field-dependent rescalings of the charge convention are not allowed. For a single un-mixed radius, (7) becomes \(G_{bb}^{-1/2}\partial_b\ln Z_\gamma\). For \(Z_\gamma=Cb\) and \(\delta b=v_i\phi_i\), it gives \(v_i/b_*\). Constant boundary kinetic terms instead give \(Cv_i/(Cb_*+\tau)\).

There is no missing independent tree-level two-derivative kinetic coefficient from massive-vector kinetic mixing at constant scalar backgrounds. The transverse operator has \(K(p^2)=M^2+p^2H+\cdots\). On the massless kernel the leading coefficient is the restriction of \(H\); eliminating a gapped complementary block contributes \(O(p^4)\). If the photon embedding rotates with scalar fields, (6) still defines a constant-background kinetic susceptibility after the actual embedding is included. However, substituting \(A_\mu=Q(q)a_\mu\) at varying scalars also generates derivative-of-Q scalar--gauge terms at the same derivative order. Differentiating (6) alone is then insufficient for the physical vertex: those terms and frame transport must be retained. The fixed-generator neutral radius result (7) avoids this issue. Loops and integrating out heavy scalars can generate further local functions in (6); they must be matched. The single-photon reduction also fails when additional zero modes enter the complementary block.

## 6. What is and is not physically determined

The [existing matching obstruction, lines 14–61](<<repo>/audits/MATCHING_COMPLETION_OBSTRUCTION_2026-09-08.md:14>) supplies a strictly positive bulk family \(h(b)=\varepsilon\tanh(\log b)\), \(|\varepsilon|<1\). Multiplying only tangential coefficients leaves every nonlinear graph natural row unchanged. At \(b=1,F=0\), its first nonzero field degree is cubic, so the complete reference quadratic action is identical. Nevertheless,

\[
\Delta Z_\gamma=(17/3)b h(b),\qquad
\Delta g_i=(17/3)h'(1)v_i/Z_*.
\]

This is the direct same-reference witness within the classified bulk sector. It does not require arbitrary boundary slopes at a zero positive matrix.

Equation (7) specifies the leading local coefficient of a chosen matched action. Its two-real-photon tensor is proportional to
\((k_1\!\cdot k_2)(\epsilon_1\!\cdot\epsilon_2)-(k_1\!\cdot\epsilon_2)(k_2\!\cdot\epsilon_1)\).
A field redefinition can move contributions among vertices, scalar mixing and source couplings; it cannot erase a nonzero physical response while keeping all induced terms and external-state definitions. An EOM or integration-by-parts basis change must likewise retain the other operators it generates. A marked response to physical length is not removed by renaming its coordinate.

The full on-shell form factor also requires momentum dependence, residue normalization, scalar mixing, nonlocal light-particle loops and higher-derivative corrections. A soft scalar derivative is not by itself the decay amplitude of a massive scalar. The [requirements audit, line 51](<<repo>/audits/REQUIREMENTS_COMPLETION_RESULTS_2026-09-08.md:51>) makes this distinction for the existing loop calculation. On the compact gravitational reference, no asymptotic S-matrix is assumed merely from writing a local vertex.

Operators linear in curvature, scalar/sigma kinetic terms, curvature–gauge terms, nonlocal Wilson functions and higher operators lie outside the specified two-curvature sector. They can change the background, the physical mode directions, thresholds or higher-momentum amplitudes. Thus the completeness proved here is the Lorentz and internal-invariant classification of (1)–(2), with formal normal-boundary jets separately flagged; it is not completeness of the whole EFT or proof that a new principle fixes all of its coefficients.

## 7. Finite algebra and review

The [exact checker](</<repo>/audits/SIZE_RESPONSE_ALGEBRA_2026-09-10.py>) constructs all 465 symmetric-matrix coordinates on the full real 30-dimensional junction representation. Its integer invariance constraints have rank 445 modulo the prime 1000003, while twenty explicit independent rational invariant forms give the opposite rank bound. Thus the rational nullity is exactly twenty, independently of summing the multiplicity dimensions. The [saved result](</<repo>/audits/SIZE_RESPONSE_ALGEBRA_2026-09-10.json>) also verifies physical generator weights and the two-response deformation in the companion test.

A separate source review checked the quotient, charged complex entry, positivity stratum and gapped-complement argument. It identified the varying-photon-embedding qualification; Section 5 was narrowed accordingly before delivery. This is internal mathematical review, not external empirical validation or a proof of every possible domain extension.
