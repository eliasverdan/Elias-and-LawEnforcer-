# Audit of the metric geometry to physical dynamics bridge

9 September 2026. Assessment requested after the common-origin and absolute-vacuum constructions. This is an unnumbered audit, not a successor action or a new vacuum calculation. Historical sources and selected models are unchanged.

**Verdict:** the programme has a substantial conditional kinematic construction, a genuine but limited induced-bundle result, and calculable examples of independently selected dynamics. It does not yet have a derivation from the original metric-bundle premises to the physical field content, graph reduction and predictive action. The recent vacuum work primarily tests those added physical models. This audit also finds that an older general impossibility claim is stronger than its written proof supports; the missing bridge must not be described as universally impossible on that evidence.

## 1. What was audited

The audit asks four separate questions:

1. What follows from the original Lorentz-metric bundle, with every selection premise visible?
2. Where are physical fields, a reduction, an operator and an action independently introduced?
3. Holding the original geometric data fixed, can an admissible physical change alter a normalized response?
4. Which negative results are established in a declared model, and which purported general obstructions have a proof gap?

The normative baseline is the [foundation contract](</<repo>/canon/FOUNDATION_CONTRACT_v94.md:89>) together with the [construction corrections](</<repo>/canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md:20>). Later dated audits supply their particular successor models. Stale introductory claims are not promoted over these corrections. The following table is a dependency audit, not a fresh proof of every imported theorem.

## 2. The actual chain

| Link | What the record establishes | What remains selected or missing |
|---|---|---|
| Spacetime to metric fibre | Given an oriented, time-oriented spin four-manifold, the metric fibre and its tangent, Sym² T*X, are defined. | Four spacetime dimensions, spin category and ontology are starting premises. |
| Metric fibre to quadratic geometry | The invariant nondegenerate bilinear forms are a G_lambda. For positive a, the entire ray lambda < -1/4 has signature (6,4). | The signature sector is a selection; the exact value lambda = -1/2 is not fixed by that signature. The ADM characterization adds its own physical premises. |
| Quadratic geometry to candidate internal algebra and representation | The maximal compact algebra has Pati–Salam type; the half-spin branching gives the algebraic content of a 16. | A compact reduction is selected. A representation identity does not create a propagating chiral field or three physical copies. |
| Vertical geometry to bundle carrier | With the specified compact reduction, vertical spin frames supply an induced diagonal-quotient carrier. The live spin-spacetime branch has a compatible induced product-cover lift. | This is genuine reuse of the carrier, not an independent arbitrary-bundle postulate. It does not supply an arbitrary physical connection, matter dynamics, line/theta choices or an action. |
| Carrier to physical gauge/matter fields | The current physical configuration explicitly contains independent graph connections and odd matter fields, with actual gauge transformations. | These are the physical-extension premise. Internal frame freedom alone is not evidence for propagating gauge particles. |
| Original metric fibre to interval graph | Concrete graph operators, domains and some selected transverse constructions are available. | A physical reduction of the original indefinite operator, with its discarded spectrum and matching, is not supplied. Graph geometry is additional geometric data. |
| Operator to action | Specified elliptic operators yield local heat coefficients; selected Lorentzian and relative constructions have stated domains and scopes. Concrete classical graph actions exist. | Operator realization, positive structure/domain, spectral-action principle or other action principle, cutoff/trace data and finite matching remain required inputs. |
| Action to vacuum and observables | The declared actions have calculable responses and several strong scoped vacuum obstructions. | No demonstrated chain makes a stable observed vacuum and a new successful unfitted relation follow from the original metric-bundle premises. |

The upstream anchors are [F0 through E4](</<repo>/canon/FOUNDATION_CONTRACT_v94.md:119>) and [S0 through S3](</<repo>/canon/FOUNDATION_CONTRACT_v94.md:137>). The additional graph inputs are expressly listed in [the physical configuration](</<repo>/audits/FOUNDATION_CONFIGURATION_2026-09-07.md:51>).

Two distinctions prevent an apparently continuous chain from hiding a change of problem. First, the compact algebra of a tangent-space quadratic form is not automatically an isometry group of the curved metric fibre, or a physical gauge group. The [C2 correction](</<repo>/canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md:24>) explicitly separates these. Second, proving consequences of a selected action is a derivation *within that action*, not a derivation *of that action*.

The original metric does have mathematical content. For the printed normalization its scalar curvature is -9, independent of nondegenerate lambda, and it is not a flat affine metric. Those facts neither select the exact lambda nor identify the independently chosen radion/coefficient kinetic target with that fibre. See [F1-CURV/F1-NOFLAT](</<repo>/canon/FOUNDATION_CONTRACT_v94.md:124>) and [the selected action's distinct scalar target](</<repo>/audits/FOUNDATION_ACTION_2026-09-07.md:162>).

## 3. A substantive correction: the advertised naturality bound is not established as written

Gate 538 advertises a general bound dim G <= n(n-1)/2 and describes Levi–Civita as the largest natural connection a metric admits. Inspection of its actual premises and argument gives four problems:

- Its N3 defines “gauge covariance” to mean that variations of the metric reach the tangent of an entire generic internal gauge orbit. Ordinary covariance under a change of internal frame does not require this.
- Its subtraction of n diffeomorphism functions does not prove that the associated connection variations cannot overlap vertical gauge variations. Such a separation requires a precise configuration-space map and quotient argument.
- The stabilizer of a connection is governed by D_A epsilon = 0. Reducibility to a subgroup H does not make arbitrary H-valued functions into stabilizers, as the stated count assumes.
- The identity n(n+1)/2 - n = dim so(n), and successful tabulation of it, do not prove that Levi–Civita satisfies N3 or saturates a reach theorem.

These are proof issues, not failed numerical tolerances. The relevant text is [the definitions and counting method](</<repo>/gates/500-599/NATURALITY_BOUND_GENERAL_GATE_v94.md:47>) and [the theorem/saturation claim](</<repo>/gates/500-599/NATURALITY_BOUND_GENERAL_GATE_v94.md:117>). Gate 596 already [warns against promoting the counting argument to an unconditional jet-symbol theorem](</<repo>/gates/500-599/MINIMAL_PHYSICAL_EXTENSION_CLASSIFICATION_GATE_v94.md:98>).

A concrete control refutes the broad ordinary-covariance reading. On a Riemannian four-manifold, Levi–Civita induces a natural metric connection on E = Sym² T*X, of rank 10. It is a connection on the full SO(10) orthonormal frame bundle, whose structure group has dimension 45, although its holonomy is restricted to the induced SO(4) image. Its local expression is

    nabla^E h = dh - Gamma^T h - h Gamma.

It obeys the ordinary frame-change law. The analogous induced connection preserves the actual Lorentzian DeWitt form and has structure group SO(6,4). Neither example supplies 21 independent compact gauge fields; neither is claimed to satisfy N3. They distinguish *admitting a natural connection* from *generating arbitrary independent physical connections*.

**Audit disposition:** suspend reliance on the broad bound, saturation and novelty claims until a precise reach theorem is proved. The narrower statement needed here survives without that theorem: the presently specified induced connection is a function of the metric, and the later physical theory independently adds A in an affine space of connections. No displayed construction identifies those independent degrees of freedom with metric dynamics. The canonical E2 wording should be read with this audit qualification, not cited as a universal impossibility result.

There is direct evidence for that narrower boundary. In the [displayed universal first-jet construction](</<repo>/paper/sm_from_lorentzian_metrics_standalone_clean.tex:4776>), the contact form theta_ij = dg_ij - g_ij,k dx^k vanishes on a holonomic metric jet. Pulling back omega_univ = omega_hor + (1/2) g^-1 theta therefore gives exactly the induced Levi–Civita connection. This particular construction has no extra independently variable gauge field. Separately, the [flat-germ isotropy argument](</<repo>/gates/600-699/LAMBDA_HDA_BRIDGE_NECESSITY_GATE_v94.md:72>) remains sound: a universally local metric-natural unit observer would have to be fixed by the Lorentz symmetry of a flat germ, which has no nonzero fixed vector. That excludes such a universal selector on a domain containing flat germs; it does not exclude extra matter clocks, restricted backgrounds or nonlocal constructions.

Gate 539's older phrase that “only existence is input” also exceeds the current accepted scope: a trace or induced logarithmic kinetic coefficient does not determine all bare terms, finite matching, operator choices or higher interactions. The corrected scope is conditional action information, as in S1/S2, not a complete normalization theorem for the physical theory.

## 4. The original fibre to graph transition is another missing bridge

The original total space has four base and ten metric-fibre coordinates. A finite interval graph has one-dimensional internal high-frequency spectral growth; with four base dimensions this is a five-dimensional ultraviolet carrier. Consequently the fourteen-dimensional heat weights cannot simply be used for the graph theory. A reduction must identify the retained physical states, their normalization, the omitted transverse spectrum and induced local operators, in a stated energy regime. The repository records this explicitly in [C17-CARRIER](</<repo>/canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md:39>).

A transverse gap by itself does not establish interacting truncation or remove threshold matching. The weighted Bott construction also changes the principal operator and introduces twists/localization data; it is not a derivation of positive ellipticity from the original indefinite Dirac operator. These are the [C30 and C35 limitations](</<repo>/canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md:52>).

The recent common-origin construction does derive meaningful cross-sector relations, such as rho = a/g5² and a canonically normalized Dirac mass M = a m, from a *specified five-dimensional conformal parent action*. This is useful geometric matching. The parent action, profile, chiral domain and graph are not thereby derived from Lor⁺(T*X). See [the common-origin construction](</<repo>/audits/COMMON_ORIGIN_WILSON_2026-09-09.md:9>).

## 5. Fixed geometry and a stable reference do not remove physical action freedom

There is a direct test stronger than counting inputs. Keep the original metric-bundle data, the admitted carrier, every field, graph marking and endpoint rule of the selected S2 reference. Its positive radius b marks actual physical length. Modify only its existing tangential gauge action by the full-gauge invariant local factor 1+h(b), where

    h_epsilon(b) = epsilon tanh(log b)
                 = epsilon (b² - 1)/(b² + 1),       |epsilon| < 1.

This is a comparison between allowed actions, not a change silently adopted in the frozen S2 action. It respects the symmetries and field inventory that the geometry and selected graph supply. Additional five-dimensional isotropy would be a new restriction; this graph action already distinguishes base and graph directions.

The decisive properties follow directly:

1. For every b>0, |h_epsilon(b)|<|epsilon|<1, so the tangential gauge kinetic coefficient remains positive.
2. h_epsilon(1)=0. At the flat gauge reference the added term starts at (b-1) F_mu nu², of cubic fluctuation degree. The reference value, stress, all tadpoles and the entire quadratic action are unchanged. Thus its classical vacuum and linear stability, pole locations and residues stay fixed.
3. Only tangential curvature is modified. There is no graph derivative in its variation, so no graph endpoint row is added; the normal-curvature and boundary actions remain intact.
4. h_epsilon'(1)=epsilon changes an actual higher response. With the established photon embedding,

       Delta Z_gamma(b) = (17/3) b h_epsilon(b),
       Delta Z_gamma(1) = 0,
       Delta Z_gamma'(1) = (17/3) epsilon.

   For a normalized scalar with delta b = v_i phi_i and calibrated photon coefficient Z_star>0,

       Delta g_(phi_i gamma gamma) = (17/3) epsilon v_i / Z_star.

   The known coupled radius modes have nonzero v_i. This changes a normalized transverse scalar–two-photon vertex while keeping the external quadratic normalization fixed. It is not removed by a field redefinition with sources and induced interactions treated consistently.

The exact variational argument, normalization and scope are in [the existing matching obstruction](</<repo>/audits/MATCHING_COMPLETION_OBSTRUCTION_2026-09-08.md:5>). This audit specializes its positive family to one explicit coefficient. It is a classical local-response counterexample; on the compact gravitational background it does not assert asymptotic scattering states. Multiplying the term by hbar also gives the stated finite one-loop matching ambiguity, not an all-order equivalence or ultraviolet completion.

**Consequence:** even fixing this geometry, the reference vacuum, photon calibration and the full reference quadratic spectrum does not determine the action's physical interactions. A rule excluding or computing epsilon would add real predictive content. This does not show that every possible observable relation is adjustable, or invalidate predictions made conditional on a fully fixed action.

## 6. The abstract replacement test: useful, but not a disproof by itself

Replace the original geometric construction by an abstract carrier in the same induced isomorphism/topological class, with the same groups, representations, fields, graph, domain and coefficients. The subsequent declared operator equations and vacuum calculations are unchanged: they consume these objects, rather than an additional local coupling to the original fibre geometry.

That is a dependency result. Any geometrically derived output can subsequently be postulated abstractly; doing so is not evidence that its geometric derivation was worthless. Here the genuine retained outputs include the candidate algebra/representation and induced-carrier restrictions. The substantive limitation is that the remaining dynamical choices have not been selected by that derivation, as the fixed-geometry deformation above demonstrates.

The carrier restriction is not empty: on the selected globally hyperbolic spin topology, the compatibility condition includes rho_2 c_1(det F)=0, including torsion. The documented odd-degree line-bundle example is excluded whereas its even-degree counterpart is admitted. The replacement must preserve this restriction to compare the same global model class. See [the compatibility result](</<repo>/audits/FOUNDATION_CONFIGURATION_2026-09-07.md:83>).

The selected configuration deliberately uses a [carrier-only isomorphism condition](</<repo>/audits/FOUNDATION_CONFIGURATION_2026-09-07.md:69>), without a pointwise physical identification of gauge fields with metric variations. A stronger identification would be additional structure whose covariance and dynamics must be specified. The subsequent [action explicitly labels its targets, scales and coefficients as inputs](</<repo>/audits/FOUNDATION_ACTION_2026-09-07.md:103>).

## 7. What the recent work has achieved

| Construction | Real progress | What it establishes about the original bridge |
|---|---|---|
| Protected parent junction | Actual enlarged junction symmetry restricts a declared boundary-fermion operator class. | A useful conditional restriction. The new parent group/domain is supplied; the reduced coefficient count is not a complete action count. |
| Common conformal/transparent parent | Exact momentum-dependent gauge/fermion matching removes arbitrary seam coefficients. Its stated profile class selects a symmetric angular ground state. | Genuine cross-sector derivation inside a specified parent. It does not derive that parent from the original metric fibre. |
| Far branches and incidence | A declared isometric source-incidence rule fixes unit transmission in its category. Full determinants expose continuum branch collapse and specified negative shape directions. | The calculation rejects the stated minimal dynamical module. The incidence principle, admissible geometries and restoring dynamics still require a physical origin. |

Sources: [protected coefficient scope](</<repo>/audits/PROTECTED_PARENT_JUNCTION_2026-09-09.md:111>), [common-origin result](</<repo>/audits/COMMON_ORIGIN_WILSON_2026-09-09.md:5>), and [absolute branched vacuum](</<repo>/audits/BRANCHED_ABSOLUTE_VACUUM_2026-09-09.md:5>). The last result does not exclude every ultraviolet resolution, unequal-length metastable configuration or untested domain. Its arbitrarily short-length collapse is a statement about the declared continuum model; a physical cutoff changes what must be matched.

These are worthwhile restriction and exclusion results. They should inform model choice, rather than serve as automatic reasons to add another sector. Passing determinant comparisons or derivative checks supports the stated calculation; it does not verify the physical premises or establish empirical support.

## 8. What would count as repairing the bridge

Physics needs physical postulates; the demand is not to derive an action without any postulates. Even the spectral-action literature introduces an additional action principle for specified spectral data. Its ability to relate coefficients is conditional on that package, not on an unspecified geometry alone. [Chamseddine and Connes, The Spectral Action Principle](https://arxiv.org/abs/hep-th/9606001).

A useful next research deliverable is one precise **bridge proposition**, before another vacuum construction:

> From a frozen set of metric-bundle data and an independently motivated physical principle, derive a specified field/operator/reduction package that forbids or computes a nonredundant coefficient which currently changes a physical response.

It must state its domain, transformations and independent inputs; exhibit how the restriction survives the permitted local matching terms to the claimed order; and identify one response it constrains. In particular, simply setting the comparison coefficient above to zero is a model choice. Showing that an independently justified principle forbids or calculates it would be a substantive step. This mixed vertex is an explicit diagnostic, not a requirement that every future model contain the same radion.

There are two legitimate scopes for that proposition:

- **Fundamental geometric route:** construct the actual map from the original metric-fibre variables to the physical connection/matter/operator, including any additional dynamical geometry and the controlled reduction. A new connection field is allowed as a declared postulate, but then its physical principle and coupling restrictions must do the explanatory work.
- **Restricted effective theory:** accept the independent fields and measured coefficients, fix a finite operator order and an energy regime, and derive an additional relation with an uncertainty estimate. This can be physically predictive without a completed ultraviolet theory, provided omitted terms are controlled. [Burgess, Introduction to Effective Field Theory](https://arxiv.org/abs/hep-th/0701053).

For either scope, validation has three stages: an independently reconstructed derivation; physical consistency and stability in all admitted directions within the stated regime; and a test against data not used to select the result. None can be replaced by the number of internally passing checks.

**Decision supported by this audit:** pause additional vacuum-rescue modules. Retain the kinematic and conditional operator results, qualify the overstated naturality theorem, and require one concrete reduction of physical freedom attributable to an explicit foundational principle before resuming the claim of metric-derived dynamics. The audit supports a missing and underdetermined bridge, not a universal impossibility theorem or a probability that the framework is true.

## 9. Companion audits and verification scope

- [Upstream geometry and connection proof audit](</<repo>/audits/GEOMETRY_DYNAMICS_BRIDGE_2026-09-09_GEOMETRY.md>).
- [Carrier replacement and physical-response audit](</<repo>/audits/GEOMETRY_DYNAMICS_BRIDGE_2026-09-09_REPLACEMENT.md>).
- [Operator and action audit](</<repo>/audits/GEOMETRY_DYNAMICS_BRIDGE_2026-09-09_ACTION.md>).

This pass re-examines source premises, written proofs and explicit action comparisons. It does not rerun the historical numerical suite or claim a new full mathematical/physical validation of every source. The companion reviews are separate AI analyses of shared material, not external specialist review or empirical verification.
