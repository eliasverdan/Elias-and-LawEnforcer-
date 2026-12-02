# Foundation step 1: a definite configuration space

7 September 2026. First constructive step after [the foundational bridge review](FOUNDATIONAL_BRIDGE_REVIEW_2026-09-07.md). Registered in [the scope record](FOUNDATION_CONFIGURATION_2026-09-07_REGISTRATION.md). This note fixes a **conditional candidate configuration category**, proves its nonemptiness and records new compatibility restrictions. It selects no complete action or quantum measure and opens no numbered gate. The broader earlier graph construction is retained in its original category.

## 1. The choice made in this step

Use a four-dimensional dynamical metric and the existing common graph as the internal field construction. The metric bundle provides the geometric carrier class; the gauge connection is independent. This is a metric-based extension, not a claim that independent gauge fields are local composites of the metric.

Fix an oriented smooth spin manifold X with topology R times an oriented three-manifold. Let g vary over smooth time-oriented globally hyperbolic metrics in the chosen spin category. This is an explicit causal/topological selection. Global hyperbolicity supplies a smooth product splitting, but not a preferred observer or time function: see [Bernal and Sanchez](https://arxiv.org/abs/gr-qc/0401112).

Keep a compact reduction R of the selected DeWitt vertical frame bundle as an **even configuration variable**. Do not identify distinct R values by the compact gauge group and do not freeze one physical observer silently. Whether R is constrained algebraically, propagates, or can be removed by an additional proved redundancy is an action/propagation question for the next step. A theory with a fixed R is a restricted background version of this candidate.

The chosen internal field branch is the faithful short Pati–Salam/long Spin(5) graph, its moving junction sigma field, the implemented boundary-coefficient scalar sector, and the relative U(1) PQ connection with its one charge-one source messenger on the existing long interval. Include one positive radius field b(x)=L(x)/L0; hold the ratio s fixed with 0<s<=1. Both proper lengths scale together: ell_s=sL0 b/4 and ell_l=L0 b. Use fixed unit-interval charts, so b is metric data and is not counted again as a moving endpoint coordinate. No kinetic normalization for b in a general coupled action is assumed here.

The optional transverse Bott extension is not inserted into this minimal field list. Its existing positive operator remains a candidate to test in the propagation step. Adding it requires its full bulk/endpoint modules, additional transverse gauge components and a physical status for its chart and weight; it is not an invisible regulator with no field cost.

## 2. Independent fields, derived quantities and fixed data

The bosonic and fermionic inventory is specified in [the field audit](FOUNDATION_CONFIGURATION_FIELDS_2026-09-07.md). In compact notation the extended field object is

\[
 (g,R;\mathcal Q_s,\mathcal Q_l,\mathcal R_{\partial};
   A_s,A_l,\Sigma,c,b; B,Q;\Psi_L,\Psi_R,\Psi_q,\Psi_\ell).
 \tag{1}
\]

The bundle symbols and marked endpoint reductions are the selected carrier data. The other entries have the following roles.

| Variable | Definition and counting rule |
|---|---|
| g | One metric section of the Lorentzian metric bundle. A tetrad presentation would require its frame redundancy, not a second metric. |
| R | One compact reduction of the (6,4) vertical frame bundle along g. Its local space has dimension 24; this is not a physical scalar-mode count. |
| A_s,A_l | Independent connections on the actual short and long edge bundles. The base Pati–Salam connection is a restriction or presentation of A_s, not another gauge field. |
| Sigma | Any smooth section of the junction coset bundle (K_s x K_l)/G. Retain its topological components; do not assume a global unitary-gauge representative. |
| c | Exactly 23 boundary matrix fields, with 312 real coordinates in the current implemented chart. Kinetic matrices use K=exp H with H Hermitian. |
| b | One positive radius field. L0 and s are fixed reference/model parameters in this choice. |
| B,Q | One relative U(1) connection and one charge-one complex messenger on the existing long edge. Fixed endpoint trivializations and source coefficients are retained. |
| Psi_L,Psi_R,Psi_q,Psi_ell | Three families of each actual graph Dirac multiplet, with their source-supported charged/neutral boundary realization. These are odd fields. |

The Wilson Higgs is transport of A_l relative to its endpoint reductions and Sigma. The axion is the circle-valued relative holonomy of B. Neither is an additional field integrated independently of its connection. The representation bundle called F in the earlier notes is not an extra Higgs section. Augmented boundary spinor coordinates are the boundary traces carrying the endpoint Hilbert norm; they are not extra families. Majorana/Nambu doubling is not an extra particle count.

The 312 coordinates consist of sixteen Hermitian 3x3 kinetic blocks, one Hermitian 6x6 kinetic block, five complex 3x3 Dirac bridges and one complex symmetric 6x6 sterile mass block:

\[
 16(9)+36+5(18)+42=312.
 \tag{2}
\]

The neutral 6x6 blocks already contain the allowed high/long cross terms; do not add a separate sterile bridge after counting them. Equal numerical targets do not make distinct matrix fields identical. This is a count of coordinates of the supplied scalar-field chart, not a final count of physical particles or free phenomenological parameters. The precise block paths are in the checker result and field audit.

Spin structure, faithful groups/embeddings, family multiplicity, the chosen graph incidence, s, L0, bulk masses/couplings, selector targets/scales, PQ source data and finite matching coefficients are labelled model data. They are not promoted merely by appearing in the action. Their radius-dependent transport and the full action's allowed coefficient functions remain to be specified; holding every dimensionless Card entry fixed as L varies is not automatically the same model as holding dimensional bulk couplings fixed.

Sections g, total-space fields Psi(x,q), and quantum functionals Psi[g] remain distinct objects. Equation (1) selects the first interpretation with explicit internal fields. It does not identify a graph or transverse coordinate with a second spacetime metric. Fermions are parity-reversed section spaces, or odd-valued sections on a test Grassmann algebra. Ghosts and antifields will belong to a later BV resolution. No ordinary finite-dimensional manifold or already-defined integration measure is claimed.

## 3. Genuine gauge arrows

At the junction both edge bundles have fixed K reductions; the long far end also has a fixed K reduction, and the short far end has the full Pati–Salam group. The physical graph gauge transformations are the independent bulk bundle automorphisms preserving these fixed endpoint reductions. Their junction values lie in K_s x K_l and act on Sigma. They are not restricted to the diagonal G stabilizer of the reference sigma section.

This distinction has a direct linear check. Each K has dimension 15 and G has dimension 12, so the moving sigma orbit has dimension 30-12=18. In the actual cover coordinates, the hypercharge generator maps to three times the SU(2)_R diagonal generator plus the X generator. The checker builds this injection and a rank-18 quotient map. At the reference sigma section, restricting the transformations to its diagonal G stabilizer gives a zero orbit map. That smaller group would not be the completed junction gauge group; its action at other sigma sections need not vanish.

Every arrow transports the connection, sigma, matter, dressed kinetic/mass maps and boundary trace relations together. Gauge-fixed Neumann conditions on an A_y component are not new restrictions on the nonlinear gauge group without a domain argument. Relative PQ transformations are identity at both endpoints; large such transformations identify the axion angle modulo 2pi. No extra endpoint PQ rotation is divided out while its sources are held fixed.

Retain the relative PQ bundle sectors as well. A line bundle on X times I with fixed trivializations at both ends can have a relative class in H2(X times I, X times boundary I;Z)=H1(X;Z), even though its absolute bundle is trivial. This follows from the pair sequence: the restriction maps in degrees one and two are diagonal, leaving the cokernel of the degree-one diagonal. Relative holonomy is a map X to U(1) that can wind; an endpoint-identity gauge transformation preserves that map and its winding. On connected X a large relative gauge map can shift a local real angle lift by a constant integer multiple of 2pi; it cannot remove spatial winding. The action must use the connection/holonomy and boundary trivializations intrinsically.

Base arrows are spin-lifted, orientation/time-orientation-compatible diffeomorphisms carrying all data together and respecting the marked graph. On a fixed structured bundle the automorphisms form an extension of their liftable base image by vertical gauge transformations. There is no assumed canonical semidirect-product splitting. Different geometric R values are not identified just because their abstract principal bundles are isomorphic. Family frame conventions and a global deck/CP symmetry are not automatically extra gauged symmetries.

The detailed morphism laws and counterexamples to incorrect quotients are in [the gauge audit](FOUNDATION_CONFIGURATION_GAUGE_AUDIT_2026-09-07.md). In particular, a connection decomposition A=A0+a is merely affine notation. If A0 is held fixed, a has the corresponding inhomogeneous gauge law; treating it as an adjoint tensor while transforming only a generally changes the total connection incorrectly. Changing the affine origin requires A0'=A0+d and a'=a-d, which preserves A exactly.

## 4. The metric carrier condition and its new topological restriction

Let P_Delta(g,R) denote the compact spin-frame carrier induced along the metric section. First take the full graph configuration groupoid just described. Then restrict to its full subgroupoid satisfying

\[
 \operatorname{Iso}_{G_s}
  (\mathcal Q_s|_{X\times\{t_0\}},P_\Delta(g,R))\ne\varnothing.
 \tag{3}
\]

An isomorphism in (3) is a witness, not another physical field. The slice is arbitrary because an interval is contractible. All genuine graph arrows between admissible objects remain. Naturality of the metric-frame construction makes (3) invariant under spin diffeomorphisms; graph isomorphisms preserve the other carrier class. This defines an actual conditional configuration groupoid without choosing a universal identification across backgrounds.

This is the precise **carrier-only** selection made here. It uses the induced bundle class and does not retain a pointwise physical soldering between internal gauge fields and metric variations. If an action later uses such an identification in its interactions, it must include that structure and recheck the gauge group. Arbitrary internal frame rotations do not preserve a fixed intrinsic soldering map. The present choice is therefore a modest, explicit geometric bridge; it is not a derivation of those stronger couplings.

The [carrier theorem](FOUNDATION_CONFIGURATION_CARRIER_2026-09-07.md) proves on the present topology that (3) is equivalent to

\[
 \boxed{\rho_2 c_1(\det F)=0\in H^2(X;\mathbb Z_2).}
 \tag{4}
\]

Here F is the genuine rank-two weak/hypercharge bundle of the faithful Standard-Model carrier. The actual group embedding sends the generator of pi1(G)=Z to the nontrivial element of pi1(G_s)=Z2, while det F winds once. The metric carrier admits the inherited simply connected product-cover lift. On a three-dimensional homotopy type this lifting obstruction completely classifies the G_s bundle; hence (4) is both necessary and sufficient for ordinary carrier isomorphism.

The integral coefficient sequence gives ker rho2=2H2(X;Z). Thus the condition includes torsion and cannot be tested solely by de Rham flux integrals. Additional specified spin/product-cover lifts, framings or asymptotic trivializations require their own compatibility.

There is a concrete excluded sector on X=R x (S2 x S1): take F=L plus 1 and E=L^-1 plus 1 plus 1, where L has degree one on S2. These are valid faithful SM bundles with det E det F=1, but fail (4). Replacing L by L² passes while keeping the SM bundle nontrivial. The earlier all-faithful-bundle graph is valid in its broader category; imposing metric reuse restricts that category.

On general four-dimensional homotopy types parity is only necessary. For example, a constant metric/reduction on T4 has trivial metric carrier, while det F trivial and c2(F)=1 already give a nontrivial SU(2)_L adjoint class in the short extension. The Euclidean/closed-background sector must therefore be matched separately. Neither triviality of an ordinary bundle on X nor H4(X)=0 eliminates connections, holonomy, framed instanton transitions or boundary topological phases.

## 5. An explicit observer-to-Cartan map

This calculation gives the next propagation step a concrete starting point. It does not choose a physical observer.

Let n be any smooth future-directed unit timelike vector, g(n,n)=-1. Set

\[
 r_n=1+2n\otimes n^\flat,\qquad
 H_n=g+2n^\flat\otimes n^\flat,
\]
\[
 R_n h=r_n^*h-\tfrac12\operatorname{tr}(g^{-1}h)g.
 \tag{5}
\]

The reflection r_n reverses n and fixes its g-orthogonal spatial subspace. H_n is a positive spacetime metric. On the selected vertical DeWitt space,

\[
 R_n^2=1,\qquad G(R_nh,R_nk)=G(h,k),
\]
\[
 \boxed{G(h,R_nk)=\operatorname{tr}(H_n^{-1}hH_n^{-1}k)>0
 \quad\hbox{when }k=h\ne0.}
 \tag{6}
\]

To verify (6), write the trace coordinate t=tr(g^-1 k). Reflection preserves t and g, while R_n reverses the trace. In G at lambda=-1/2, the -t g/2 term cancels the trace-product contribution. The remaining matrix trace is the right-hand side because H_n^-1=r_n g^-1. Positivity follows by conjugating h with H_n^-1/2. In an n-adapted Lorentz frame, the positive subspace is the six-dimensional trace-free block-diagonal space; the three mixed time-space components and the trace give the four negative eigenvectors of R_n. This proves the Cartan splitting and inertia without interpreting those vectors as propagating particles.

The full compact-reduction space has dimension 45-21=24; unit observers in the selected future cone supply a three-dimensional family at each metric. Thus (5) does not parametrize every possible R, nor does it give a foliation without an integrability condition. It also does not identify a vertical Cartan involution with the fundamental symmetry on physical spinors without a specified lift. Changing the future observer can change R_n at fixed g. If both time cones are allowed, R_n=R_-n, so this construction does not itself select a time orientation. Physical equivalence of different reductions remains a separate question.

Equation (6) is a positive majorant on metric variations. It does not turn the original indefinite differential principal symbol into an elliptic one, nor does it derive the flat-coordinate Bott operator or its confining weight. Those remain precisely the next propagation obligations.

## 6. Nonemptiness and validation

An explicit configuration exists on X=R x T3 with its flat product metric and a fixed spin structure. Choose the constant timelike observer and R_n, trivial reference SM and relative PQ bundles, induced trivial edge bundles, zero connections, the reference sigma section, constant b=b0>0 and admissible boundary coefficient targets. Set the messenger Q=0 and fermions to zero odd sections. Here the off-shell smooth form-domain configuration space imposes the essential endpoint/trivialization and fermion trace requirements; natural sourced Robin equations belong to stationarity. The carrier and essential endpoint conditions are compatible. This is a configuration-space witness, not a stationary solution: nonzero source terms or potentials can require different fields once the action is varied. If sourced Robin conditions are instead imposed as an affine configuration restriction, a smooth messenger with the prescribed endpoint jets supplies a witness in that narrower choice.

The [exact checker](FOUNDATION_CONFIGURATION_2026-09-07_CHECKS.py) returns **26/26 passing checks**. It verifies the involution and positive-majorant identities for rational rest and boosted observers; the exact central phases and winding; torsion examples; the rank-18 junction quotient; and the actual coefficient block shapes, Hermitian positivity and total count. Its [result JSON](FOUNDATION_CONFIGURATION_2026-09-07_RESULT.json) includes block paths and input/script hashes. General topology and gauge theorems rely on the written arguments and independent audits, not the finite witnesses.

## 7. What has closed, and the next problem

The first step now has a precise conditional extended field space, genuine gauge arrows, a nonempty metric-compatible category and an explicit observer-to-Cartan construction. It exposes three restrictions that were previously easy to miss: carrier reuse excludes some faithful SM bundles; retaining intrinsic soldering can reduce the proposed internal gauge group; and the supplied coefficient selector already contains a large scalar sector.

The next problem is the physical role of R and the propagation prescription. Starting from (5), determine whether an observer-induced reduction can be auxiliary with proved independence, a constrained gauge/compensator variable, or a physical geometric field. Its answer must then be used in the common action and constraints. No gauge equivalence between reductions, healthy physical mode count, quantum measure, full action or ultraviolet completion is asserted by this configuration result.
