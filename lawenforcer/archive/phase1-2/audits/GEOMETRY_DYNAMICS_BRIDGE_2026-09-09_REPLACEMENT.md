# Geometry-to-dynamics bridge: replacement and fixed-geometry tests

9 September 2026. Read-only audit of the existing constructions, with this note as its only new artifact. No action, registration, Card, proof or numerical result is changed. Line references below were checked against the current source files. No new vacuum calculation or parent construction is performed.

**Finding.** The selected Lorentz-metric geometry supplies a compact carrier and a genuine restriction on admissible bundle sectors. The September 7 physical action deliberately retains that carrier condition while removing the compact reduction from the physical variables and supplying the graph dynamics independently. The later protected, common-origin and branched results are consequences of those supplied actions, domains and auxiliary interval geometries. They survive an abstract replacement that preserves those data. That replacement is a dependency test, not a disproof of geometric explanatory value: an abstract theory would have to postulate the geometric outputs it inherits. The stronger insufficiency test is internal to the original setting: an explicitly allowed positive scalar stiffness can vary at fixed original metric, carrier, graph and classical stationary fields, changing a dimensionless canonical response.

## 1. What the replacement does and does not hold fixed

Retain the physical spacetime metric and spin structure, all faithful group quotients and representations, the admissible principal-bundle classes and any specified lifts or relative boundary data, the genuine gauge/diffeomorphism arrows, and every chosen graph operator, domain, positive inner product, action coefficient and subtraction prescription. Replace only the requirement that the short carrier be presented as originating in the vertical frames of the Lorentz-metric bundle by an abstract carrier with the same retained data.

This is stronger than preserving a Lie algebra or the dimensions of its representations. Dropping central quotients, marked reductions, relative PQ trivializations, source polarizations or a specified lift would change the problem. On the selected globally hyperbolic topology the mod-two condition characterizes ordinary carrier matching, but extra lift/framing data need their own compatibility. On a general four-dimensional homotopy type even that parity condition is insufficient. These qualifications are explicit in [the configuration audit, lines 79–96](<<repo>/audits/FOUNDATION_CONFIGURATION_2026-09-07.md:79>).

If the full physical data are transported by an isomorphism, the associated action, its first and second variations, source-normalized correlators and spectral determinants are transported with them. Their equality is conditional on preserving the domains and measures as well as differential expressions. It does not establish equivalence to a different theory that merely shares a bundle isomorphism class.

The useful question is consequently not whether one can rewrite every geometric theory abstractly. It is which independently variable physical data the original geometry actually restricts, and whether changing an allowed coefficient while leaving that geometry fixed changes the proposed prediction.

## 2. Genuine outputs of the Lorentz-metric construction

For the **selected** DeWitt form on metric variations,

    V_g = Sym^2 T*X,
    G_g(h,k) = tr(g^-1 h g^-1 k)
                 - (1/2) tr(g^-1 h) tr(g^-1 k),

the inertia is (6,4). A compact spin-frame reduction has faithful group

    K_Delta = [Spin(6) x Spin(4)]/diag Z2
            = [SU(4) x SU(2)_L x SU(2)_R]/diag Z2.

This is a derived group/carrier statement conditional on the chosen vertical form and spin category. The map from that carrier to the vertical frames contains geometric information that an abstract bundle alone forgets. The inherited product-cover lift is also part of the argument; it follows using the observer splitting and is independent of the choice of compact reduction. See [the carrier derivation, lines 28–79](<<repo>/audits/FOUNDATION_CONFIGURATION_CARRIER_2026-09-07.md:28>).

Reusing this carrier in the graph imposes a nontrivial global restriction. On the admitted globally hyperbolic spin topology,

    rho_2 c_1(det F) = 0,

including torsion. The odd-degree line-bundle example over R x (S2 x S1) is a faithful Standard Model bundle excluded by metric reuse; its even-degree counterpart is admitted. Thus the metric selection is not an empty relabeling of all faithful gauge bundles. An abstract replacement must impose this restriction separately to reproduce the same model class. See [the compatibility theorem and explicit excluded sector, lines 83–96](<<repo>/audits/FOUNDATION_CONFIGURATION_2026-09-07.md:83>).

The observer-to-Cartan map and its positive majorant are genuine geometric identities too. Their established consequence concerns the indefinite space of metric variations. They neither choose a physical observer nor turn the original indefinite propagation symbol into a positive elliptic one. The notes explicitly separate that identity from a Bott operator and confining weight. See [the observer construction, lines 100–128](<<repo>/audits/FOUNDATION_CONFIGURATION_2026-09-07.md:100>).

These results can provide an explanation for selecting a carrier and excluding some global sectors. The replacement test does not erase that explanatory possibility. It also does not establish that this geometric route uniquely selects all representations, families or interactions later placed on that carrier.

## 3. Where the September 7 physical branch stops using the extra geometry

The configuration explicitly retains **carrier-only matching**. An isomorphism is an existence witness, not a new dynamical field, and no pointwise physical soldering between internal gauge fields and metric variations is retained. Adding such a map to the interactions would require extra structure and a fresh gauge-group analysis. See [configuration, lines 71–81](<<repo>/audits/FOUNDATION_CONFIGURATION_2026-09-07.md:71>).

The propagation step then chooses the reduced physical category C_0 without R. Its enlarged presentation arrows make different R presentations equivalent. This is explicitly a **selection of an R-independent theory**, not a result of integrating out a previously specified R-dependent action or identifying R values by the compact gauge group. The weighted Bott module and physical R-gradient terms are absent. The retained bridge is stated to comprise metric/spin geometry, compact carrier type and the topology restriction, without deriving the independent gauge connection, graph, lengths, flavour targets, coefficients or vertical propagation law. See [propagation, lines 11–32](<<repo>/audits/FOUNDATION_PROPAGATION_2026-09-07.md:11>).

The supplied inputs are unusually explicit: family multiplicity, graph incidence, s, L0, bulk masses/couplings, target tensors, PQ source data and finite matching coefficients are model data. Independent gauge connections are included; they are not local composites of g. See [configuration, lines 7–15 and 49–53](<<repo>/audits/FOUNDATION_CONFIGURATION_2026-09-07.md:7>) and [the fixed-data statement at line 51](<<repo>/audits/FOUNDATION_CONFIGURATION_2026-09-07.md:51>).

The physical action selects, among other terms,

    G_e = g + ell_e(b)^2 dr^2,
    ell_s = s L0 b/4,   ell_l = L0 b,
    F_gravity = M^2 b,   Z_AB = M_F^2 delta_AB,

plus the Yang–Mills forms, source-supported Dirac terms and explicit potentials. G_e defines the kinetic coefficients of a four-dimensional graph-valued theory; it is not an independently varied five-dimensional metric. The selected reference is explicitly tuned. See [the action definition, lines 3–24 and 42–62](<<repo>/audits/FOUNDATION_ACTION_2026-09-07.md:3>).

There are real metric consequences **after** this action choice: the normal derivative and volume factors, the fermion half-volume connection, covariant boundary currents, scalar–metric mixing and the Einstein-frame kinetic metric. But these follow from the selected action and auxiliary product metric. The resulting 313-dimensional hyperbolic scalar kinetic target is explicitly said to differ from the original metric-fibre curvature. See [graph action, lines 119–127](<<repo>/audits/FOUNDATION_ACTION_GRAPH_2026-09-07.md:119>) and [action, lines 148–162](<<repo>/audits/FOUNDATION_ACTION_2026-09-07.md:148>).

The same source notes expose missing off-diagonal Einstein equations when one attempts an unrestricted five-dimensional interpretation. The supplied graph action remains a four-dimensional reduced theory; its exact gravitational-parent status is unproved. See [action, lines 241–247](<<repo>/audits/FOUNDATION_ACTION_2026-09-07.md:241>).

## 4. Later restrictions are substantive, with distinct origins

| Restriction or consequence | What fixes it in the existing construction | What is still independently selected |
|---|---|---|
| Primitive graph locality | A new locality axiom plus actual remnant gauge shifts excludes an independent primitive holonomy potential. | Local scalar potentials, kinetic functions, masses, graph lengths and quantum matching remain free. |
| Protected H junction | Actual H gauge symmetry, uniform junction source chirality and irreducibility force internal-scalar local kinetic/bridge tensors in the declared truncation. | Extending both edges to H, relocating the far reduction, the domain, family count, positive densities, lengths and surviving scalar coefficients. |
| Resolved common interval | Minimal covariant propagation through the same specified finite segment relates complete gauge and fermion response kernels and their caps. | The segment/warp, mass profile, common-trace action principle and absence of extra physical-boundary operators. |
| Branched terminal response | The chosen graph, physical G root, leaf domain and isometric polarized-source incidence determine the summed load and its tower. | Branch inventory/count, geometry, that incidence principle, geometric restoring dynamics and finite local vacuum matching. |

The locality boundary is recorded in [restriction analysis, lines 7–17](<<repo>/audits/RESTRICTIVE_ACTION_SELECTION_2026-09-09.md:7>). It is a physical axiom about the **chosen graph**, not a derived locality rule in the original Lorentz-metric fibre.

For the protected module, H=[SU(4) x Spin(5)]/diag Z2 is an explicitly enlarged gauge theory with new short/long gauge directions, no physical junction sigma, relocated breaking and altered source polarizations. Its H protection is real: formerly allowed nonscalar bridge terms now violate its actual junction symmetry. Nevertheless, H does not relate the surviving k_s, k_l and lambda, and the old scalar/PQ/gravity action cannot simply be imported into the enlarged H region. See [protected junction, lines 11–26](<<repo>/audits/PROTECTED_PARENT_JUNCTION_2026-09-09.md:11>) and [coefficient restriction, lines 109–124](<<repo>/audits/PROTECTED_PARENT_JUNCTION_2026-09-09.md:109>).

The common-origin construction uses a five-dimensional conformal metric on X x I,

    ds^2 = a(z)^2 (eta_mu_nu dx^mu dx^nu + dz^2),
    rho(z)=a(z)/g5^2,   chi=a(z)^2 Psi,   M(z)=a(z)m(z).

These are genuine consequences of the specified minimal geometric action. A finite collar gives k_F=tanh(pd)/p and K_G=rho k_F; a connector additionally gives |lambda|=sech(pd) and (p k_J)^2+|lambda|^2=1, with a genuine two-entrance gauge kernel. The construction removes independent seam parameters. But the interval and a(z) are not identified with the original fibre of four-dimensional Lorentz metrics, and the background has not been derived from gravitational equations. See [common-origin construction, lines 7–46](<<repo>/audits/COMMON_ORIGIN_WILSON_2026-09-09_CONSTRUCTION.md:7>) and [its exact segment relations, lines 52–95](<<repo>/audits/COMMON_ORIGIN_WILSON_2026-09-09_CONSTRUCTION.md:52>).

Similarly, the branched model's inherited Hermitian source metric is an internal positive norm. Isometric incidence fixes unit transmission **within a further domain axiom**; self-adjointness, positivity, Hodge factorization and permutation symmetry alone admit a continuous weighted-transmission family. Ordinary physical-spinor continuity is not the selected mixed-polarization rule. See [branched parent, lines 9–54](<<repo>/audits/BRANCHED_ABSOLUTE_VACUUM_2026-09-09_PARENT.md:9>). This is not evidence that the original DeWitt metric selects the physical junction scattering matrix.

## 5. The stronger fixed-original-geometry response test

The existing local successor supplies the required deformation without constructing another theory from scratch. It retains S2's original metric/carrier setting, all existing fields, its common-radius geometry and the accepted quadratic graph Card. Its local potentials are

    V_c,v = (m_C^2 M_F^2/2) ||c_v-c_v,star||_v^2.

Separate positive vertex masses are explicitly allowed. The target values, graph quadratic data and stationary coefficient configuration do not determine them. See [local parent, lines 11–45](<<repo>/audits/LOCAL_PARENT_ACTION_2026-09-09.md:11>).

Fix the original metric g_0, any admitted presentation R_0 and its induced carrier, the selected DeWitt form and spin data. Also fix b=1, L0, M_F, the graph, all fermion/gauge quadratic inputs, sigma, c_star and the sourced PQ background with its matched singlet constants. Vary only a positive m_C. This leaves the same classical stationary body: the coefficient potential has zero value and first derivative there at every positive m_C. It also leaves the coefficient sector strictly positive. The sourced-radius matching is independent of m_C. The tree Wilson family remains flat; this test does not assume a stable broken vacuum that has never been established. See [the matched stationary family, lines 88–102](<<repo>/audits/LOCAL_PARENT_ACTION_2026-09-09.md:88>).

At that body the canonical field is phi=M_F delta c and its kernel is exactly

    K_c(p_E)=p_E^2 I_312+m_C^2 I_312.

There is no quadratic coefficient/radion or coefficient/fermion mixing there. Choose a fixed unit direction e in one support's intrinsic singlet coefficient space and couple a canonically normalized source to O=e^T phi. Transform e together with the source under a passive family-frame change. The Gaussian response is

    chi_O(p_E^2)=1/(p_E^2+m_C^2),
    chi_O(L0^-2)/L0^2 = 1/[1+(m_C L0)^2].

This is a dimensionless response of a specified physical scalar probe, not an unnormalized coordinate Hessian. Both the kinetic norm and reference length are held fixed, so the change cannot be removed by rescaling the field or changing units. It follows directly from [the actual scalar block, lines 108–114](<<repo>/audits/LOCAL_PARENT_ACTION_2026-09-09.md:108>). It is a tree/Gaussian statement, not a calculation of the full interacting pole.

Moreover, this determinant is theta independent, so its change cancels from the same-background leading Wilson-relative energy. The local-parent note explicitly permits changing the heavy stiffness while preserving that leading angular calculation; relaxation first enters at the displayed higher order under a uniform heavy gap. See [local parent, lines 159–176](<<repo>/audits/LOCAL_PARENT_ACTION_2026-09-09.md:159>). Thus even fixing that leading angular potential does not fix this separate scalar response.

A complementary pre-existing counterexample covers preservation of a selected minimum more generally. In the different local flavour candidate, Delta V=epsilon(J-J_star)^2 preserves the stationary point and a local or global minimum while changing the invariant-source response to chi_epsilon=chi_0/(1+2 epsilon chi_0), provided dJ is nonzero. See [the invariant deformation, lines 19–44](<<repo>/audits/RESTRICTIVE_ACTION_SELECTION_2026-09-09.md:19>). These are separate selected branches; their operators must not be merged. Both demonstrate remaining freedom within admitted local actions, rather than merely the logical possibility of abstractly restating geometric outputs.

## 6. What changes under replacement, and what has been established

Preserving the stated abstract physical data preserves the September 7 action-derived propagation, current and scalar–gravity calculations. It preserves the protected module's Schur restrictions, chiral inventory, gauge index and spectral formulas; the homogeneous angular no-go depends on its positive response envelopes and actual multiplicities. It preserves the common-origin relations and symmetric-vacuum theorem because the same auxiliary-interval transfer problem remains. It preserves the branched conditional low-energy relations, full-cap Casimir divergence and negative shape directions because the same graph, inventory and domains remain. The relevant bounded conclusions are stated in [protected vacuum, lines 5–21](<<repo>/audits/PROTECTED_PARENT_VACUUM_2026-09-09.md:5>), [common-origin vacuum, lines 53–79](<<repo>/audits/COMMON_ORIGIN_WILSON_2026-09-09.md:53>), and [branched absolute vacuum, lines 5–39](<<repo>/audits/BRANCHED_ABSOLUTE_VACUUM_2026-09-09.md:5>).

What disappears from the abstract presentation is the geometric derivation of the carrier, its relationship to vertical frames and the explanation of the sector restriction. If that restriction is dropped rather than transferred, the admissible global theory changes. What does **not** disappear is the ordinary physical spacetime metric or the auxiliary interval metrics retained by the test: causal cones, kinetic normalization and length-dependent spectra still require those specified metric data.

The established bridge is therefore a conditional carrier/topology bridge followed by independently selected but mathematically constrained dynamics. The current files do not exhibit a map from the original Lorentz-metric fibre geometry to a unique physical graph, coefficient action, seam domain or matched vacuum functional. The fixed-geometry scalar-response family shows that at least one nonredundant dynamical freedom survives even after the geometry and stationary fields are fixed. This does not disprove every possible metric-origin observable relation. It identifies precisely where an additional principle or derived coupling would have to act before metric origin could determine the proposed response.

This audit concerns the supplied classical and leading Gaussian constructions. It does not establish a full quantum equivalence, an anomaly-line trivialization, a regulator, a gravitational completion or an empirical prediction. The replacement and deformation arguments are logical dependency tests against the verified local source files, not external scientific review.
