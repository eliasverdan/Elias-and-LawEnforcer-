# Foundation step 1: fields, fixed data and automorphisms of the selected graph

7 September 2026. Independent read-only source audit, followed by this inventory only. It specifies the current classical configuration choice for root's configuration-groupoid construction. It does not edit the Card, earlier notes, canon or monolith and does not claim a quantum or ultraviolet completion.

**Selected branch:** the common short/long graph of `UNIFIED_GRAPH_HIGGS_2026-09-07.md`, its eighteen-coordinate boundary sigma, its original Spin(5) Wilson Higgs, the implemented **312-real-coordinate boundary coefficient sector**, and the relative U(1) PQ connection with the specified charge-one source messenger on the same long interval. Radion promotion and the positive transverse Bott extension are stated separately below. Older PQ packs, an elementary bidoublet, an extra SM interval and a product-colour parent are not stacked onto this field list.

## 1. Exact source map and spacetime category

All paths below are under `<repo>`.

- [UNIFIED_GRAPH_HIGGS](<<repo>/audits/UNIFIED_GRAPH_HIGGS_2026-09-07.md>): lines21–74 fix the gauge bundles and sigma;76–142 the matter and family fields;144–195 the Higgs coordinate;246–283 the transport restriction;285–327 the matching data;329–379 the selected PQ interface;383–441 the quantum scope.
- [COUPLED_ACTION_REDUCTION](<<repo>/audits/COUPLED_ACTION_REDUCTION_2026-09-07.md>): lines75–90 define the coefficient selector;94–107 the action/dressing/no-double-counting rule;120–139 the heavy/light split and finite matching;35–73 the chosen weighted transverse chart.
- [Its checker](<<repo>/audits/COUPLED_ACTION_REDUCTION_2026-09-07_CHECKS.py>): lines92–109 traverse exactly `boundary_fermion_kinetics` and `junction_masses` in the synthetic Card; lines111–143 specify the coefficient symmetry/orbit and test its normalization.
- [INTERACTING_DOMAIN_RESIDUE](<<repo>/audits/INTERACTING_DOMAIN_RESIDUE_2026-09-07.md>): lines94–113 fix the enlarged junction gauge/ghost domain and dressing;137–153 give the graph index and light kernels.
- [SPINOR_COUPLED_VACUUM](<<repo>/audits/SPINOR_COUPLED_VACUUM_2026-09-07.md>): lines5–37 distinguish the selected positive propagation from the indefinite operator;39–76 specify tensor domains and heavy field counts;102–150 specify the reduced radion and matching problem.
- [FOUNDATION_CONFIGURATION_CARRIER](<<repo>/audits/FOUNDATION_CONFIGURATION_CARRIER_2026-09-07.md>): sections2–3 derive the exact mod-two restriction on a globally hyperbolic base; sections4–5 specify carrier-only matching, the full graph automorphisms and the stronger lift/relative-topology caveats.

The unified note uses a **closed oriented spin four-manifold and a Euclidean action** for its global bundle/domain statements. A causal physical construction must separately choose a time-oriented globally hyperbolic Lorentzian base and its support/asymptotic conditions. A closed Euclidean instanton example such as S4 is not itself a globally hyperbolic Lorentzian spacetime. The local representation and bundle formulas transport to an admitted spin Lorentzian category; causal propagation and quantum continuation do not follow merely by reusing the notation X.

This audit uses the marked topological intervals `I_s=[0,s L/4]`, `I_l=[0,L]`, `0<s<=1`, with one common junction and two marked far ends. Both edges share the same base X. The asymmetric groups/end conditions do not supply an edge-exchange gauge symmetry. For a dynamic length, use fixed reference intervals and a specified metric/lapse ansatz rather than integrating separately over a moving endpoint coordinate.

## 2. Gauge bundles and connections

Write `G` for the faithful SM group and use the exact central quotients in the unified note:

\[
 G=(SU(3)\times SU(2)_L\times U(1)_{6Y})/\mathbb Z_6,
\]
\[
 G_s=(SU(4)\times SU(2)_L\times SU(2)_R)/\mathbb Z_2,
 \qquad G_l=(SU(3)\times\mathrm{Spin}(5)\times U(1)_{6X})/\mathbb Z_6,
\]
\[
 K=(SU(3)\times SU(2)_L\times SU(2)_R\times U(1)_{6X})/\mathbb Z_6.
\]

The covering-group embeddings are

\[
 (g_3,g_L,g_R,z)\longmapsto
 (\operatorname{diag}(z g_3,z^{-3}),g_L,g_R)\in G_s,
\]
\[
 (g_3,g_L,g_R,z)\longmapsto(g_3,\operatorname{diag}(g_L,g_R),z)\in G_l,
\]
\[
 (g_3,g_2,z)\longmapsto(g_3,g_2,\operatorname{diag}(z^3,z^{-3}),z)\in K.
\]

Start with a principal G bundle P, extend it to the two edge groups and pull back to the intervals. Denote those edge bundles by Q_s,Q_l. This is an **induced bundle category**, not a sum over independent unrelated short/far colour bundles.

| Independent variable | Support and role | Do not count again |
|---|---|---|
| A_s, a connection on Q_s | X×I_s; Lie algebra dimension21; contains all short PS gauge components A_mu and A_y. | No additional four-dimensional PS/SM vector fields for retained modes. |
| A_l, a connection on Q_l | X×I_l; Lie algebra dimension19; contains long colour, Spin(5), X and A_y. | The long Wilson Higgs is derived from this same connection. |
| Boundary sigma Sigma | A section of the coset bundle in section3; eighteen real target coordinates at the junction. | Not eighteen additional light Higgs/scalar particles, and not fields for the geometric Dirichlet cosets. |

At J both edge bundles have fixed K reductions R_s^J,R_l^J. At the long far end Q_l has a fixed K reduction R_l^F. The short far end retains G_s. Consequently there are six short coset Dirichlet values at J, four long coset Dirichlet values at J, and four at the long far end: **fourteen geometric trace constraints**. There are no sigma coordinates restoring those fourteen directions in the selected action.

The literal bulk gauge densities, normal boundary form and action multiplier alpha=1 are supplied Card data. They are not additional dynamical scalar fields in this choice. A separately normalized four-dimensional gauge term must not duplicate a term already in the graph action. Gauge fixing later adds ghosts, antighosts and auxiliary B fields for the actual gauge algebra; these are not new physical species. Antifields are sources/cotangent coordinates in BV, not another set of Gaussian matter fields.

The quoted graph kernel count `h0=9,h1=1` at a generic Wilson angle, and `h0=12,h1=4` at enhancement, concerns this gauge/sigma complex. It excludes the 312 coefficient scalars, the radion and PQ fields. It is not a statement that the complete action contains only one scalar.

## 3. Fixed endpoint reductions versus the moving sigma reduction

Let `R_b=R_s^J ×_X R_l^J`, a principal `K_s×K_l` bundle. The sigma field is

\[
 \Sigma\in\Gamma\bigl(R_b/\Delta G\bigr)
 \cong\Gamma\bigl(R_b\times_{K_s\times K_l}(K_s\times K_l)/\Delta G\bigr).
\]

The inducing bundle P gives a reference section Sigma_ref. It does **not** follow that every sigma section has a global representative `U:X→K_s×K_l`, or can be put globally into unitary gauge. Locally U is a representative, `U~Uh` with h in G, and the left endpoint gauge transformations act on its coset. The right G is a representative redundancy, not a further independent physical connection or a second eighteen-dimensional scalar multiplet.

The vertical graph gauge group is concretely

\[
 \mathcal G_{\rm graph}
 =\{(u_s,u_l)\in\operatorname{Gau}(Q_s)\times\operatorname{Gau}(Q_l):
 u_s|_J\text{ preserves }R_s^J,
 u_l|_J\text{ preserves }R_l^J,
 u_l|_F\text{ preserves }R_l^F\}.
\]

In local frames its endpoint values lie in K at those ends; its bulk values lie in the full edge groups. It acts on Sigma, the dressed matter and the connections. The two J values are **independent K_s×K_l values**, not constrained to the diagonal SM subgroup.

The subgroup preserving Sigma_ref is the old fixed-diagonal-reduction junction gauge group. It is the residual group of a unitary-gauge chart when that chart exists. Imposing this smaller group before including Sigma loses the extra junction gauge/ghost directions that make the completed complex work. In particular, requiring every automorphism to be induced by `Aut_G(P_ref)` is too restrictive. P constructs the induced bundle category and reference section; its reference diagonal embedding must not also be imposed as an additional fixed physical reduction after Sigma has been made dynamical.

Source-specific matrices are dressed by

\[
 A(U,c)=\rho(U)A_*(c)\rho(U)^\dagger,
 \qquad M(U,c)=\rho(U)^{-T}M_*(c)\rho(U)^{-1}.
\]

Here A_* and M_* are G intertwiners in their actual supports. For varying coefficients, the symmetrized kinetic terms and source-frame derivatives belong to the action. Dressing does not license extra off-support mass terms.

This is a condition on bundle automorphisms preserving the geometric endpoint reductions. Gauge-fixed derivative conditions on A_y or on a ghost representative are not automatically additional restrictions on the nonlinear physical gauge group. Any further restriction must be derived from the full chosen domain/action.

## 4. Fermions: four multiplet kinds, three families, one boundary realization

| Multiplet | Edge | Five-dimensional gauge representation | Family multiplicity |
|---|---|---|---:|
| Psi_L | short | (4,2,1) of G_s | 3 |
| Psi_R | short | (4,1,2) of G_s | 3 |
| Psi_q | long | (3,4,6X=1) of G_l | 3 |
| Psi_l | long | (1,4,6X=−3) of G_l | 3 |

These are five-dimensional Dirac multiplets; the short labels L/R identify their chosen four-dimensional source/chiral roles, not independent five-dimensional Weyl representations. Internal representation dimensions per family are8+8 on the short edge and12+4 on the long edge. Thus there are48 internal Dirac components on each edge before multiplying by spacetime-spin components or retaining modes. This is an unreduced field inventory, not a count of light four-dimensional Dirac particles.

For the faithful SM-induced description set E=(3,1,6Y=−2), F=(1,2,6Y=3), d=det F, det E=d^−1. The long bundles are

\[
 W_l=(F\otimes d^{-1})\oplus\mathbf1\oplus d^{-1},
 \qquad W_q=(E\otimes d)\otimes W_l.
\]

F in this formula is a **representation bundle**, not an added elementary Higgs field. The short endpoint source choices supply complete all-left PS family content. Positive augmented boundary coordinates `v=x` are traces of these same fermions: they supply the boundary Hilbert norm/domain and are not independently added four-dimensional SM species. The Nambu/spin doubling used to realize Majorana pairing is not another family or an extra Dirac particle. Its determinant/Pfaffian weights must remain the ones proved for that realization.

Short bulk/far coefficients are tied over a G_s representation; long bulk coefficients over a Spin(5) spinor; long far coefficients over each Spin(4) summand. Junction terms have the distinct Q,u,d,L,e,N supports allowed by G. No free active-doublet Majorana mass, arbitrary doublet-singlet mass or unrelated neutral projection is added. The complete neutral conjugate domain is retained.

## 5. Freeze the implemented 312-real-coordinate coefficient sector

The concrete present choice is to promote exactly the matrices traversed at lines92–109 of `COUPLED_ACTION_REDUCTION_2026-09-07_CHECKS.py`. Each entry below denotes **one matrix-valued field on X** with its existing source support. At a boundary its value is pulled into the relevant bilinear. The shared weak-multiplet slots are already represented by one matrix, not separate charged and neutral fields.

| Block paths below the Card root | Number of matrix fields | Matrix type | Real components |
|---|---:|---|---:|
| `boundary_fermion_kinetics/junction/high_nonneutral/q`, `/u`, `/d`, `/ell`, `/e` | 5 | K=exp H, H Hermitian3×3 | 45 |
| `boundary_fermion_kinetics/junction/long_nonneutral/q`, `/u`, `/d`, `/ell`, `/e` | 5 | K=exp H, H Hermitian3×3 | 45 |
| `boundary_fermion_kinetics/junction/neutral_6x6` | 1 | K=exp H, H Hermitian6×6 on the two sterile source sectors | 36 |
| `boundary_fermion_kinetics/short_far/Psi_L`, `/Psi_R` | 2 | K=exp H, H Hermitian3×3 | 18 |
| `boundary_fermion_kinetics/long_far/Q_2_1`, `/Q_1_2`, `/L_m_2_1`, `/L_m_1_2` | 4 | K=exp H, H Hermitian3×3 on Spin(4) summands | 36 |
| `junction_masses/charged/lambda_q`, `/lambda_u`, `/lambda_d`, `/lambda_ell`, `/lambda_e` | 5 | complex3×3 bridge | 90 |
| `junction_masses/neutral_6x6` | 1 | complex symmetric6×6 | 42 |
| **Total** | **23** | **17 kinetic + 6 mass/bridge fields** | **312** |

The kinetic count is `16×9+36=180`. The remaining count is `5×18+42=132`. In the neutral symmetric6×6 form the off-diagonal3×3 block contains the sterile Dirac bridge; the diagonal symmetric3×3 blocks contain the two sterile Majorana forms. Do not also add a separate lambda_N field after counting this matrix. The Hermitian6×6 kinetic block likewise replaces separately counted high/long neutral kinetic blocks and their cross term.

Use orthonormal real Frobenius coordinates c and physical scalar coordinates `phi=M_F c`. The target c_*, its finite deck/CP orbit, M_F,m_C, and the coefficient-selector potential are supplied data. Equal numerical entries at a target do not by themselves identify two dynamical matrix fields. The table freezes the implemented chart with no additional cross-representation functional identifications; any additional identification must be declared and checked against the full action. Gauge-forced ties within each represented support must remain.

**Not promoted in this chart:** bulk fermion masses, bulk/far gauge densities, the gauge Robin metric, alpha, lengths, cutoff, finite gravity coefficients and arbitrary new operators. Those remain matched parameters/background data unless separately selected as fields. The checker does not traverse `bulk_fermions`, `bulk_gauge` or `boundary_gauge` when building c. The new quark target is an explicit choice of values in the allowed chart, not a prediction or an excuse to add another five bridge matrices.

The c fields are SM singlets in the reference support description; their dressed insertions are covariant under the enlarged endpoint group. Passive changes of family frame transform the target and other tensors as well. They are not a local U(3) family gauge symmetry and introduce no family gauge connection. Deck/CP transformations may be global symmetries of a specified complete action; they are not automatically gauge identifications. Gauging them or identifying CP-related minima requires an explicit lift and anomaly/domain check, including the PQ/source coefficients.

## 6. The Wilson Higgs is derived transport, not an extra field

The fundamental variable is A_l together with its endpoint reductions and Sigma. Parallel transport W along I_l defines the relative Spin(4) reduction. In an A_y=0 local gauge it can be represented by the smooth S4 projector

\[
 P(n)=\tfrac12(1+H(n)),\qquad n=(h,n_5),\quad n_5^2+h^\dagger h=1.
\]

On the Card ray `h=(0,sin theta)`, `n5=cos theta`, the spinor rotation has half angle, `W_(theta+2pi)=−W_theta`, and P is2pi-periodic. Its four local Higgs coordinates are not an additional elementary bidoublet or nu-doublet integrated independently of A_y.

The allowed n are those obtained from actual transport and sigma sections with the fixed reduction topology. A rank-two projector on an arbitrary bundle can exist without being globally conjugate to the fixed endpoint projector. The weak-instanton example in the unified note has different north/south Chern classes. Therefore there is no unrestricted global S4-map variable in this fixed-endpoint configuration space. A gauge transformation removing A_y also produces A_mu/source-frame derivative terms in a varying background; omitting them changes the action.

The supplied Wilson potential `kappa L^−4(w−w_*)²`, and additional finite Wilson matching functions, are action coefficients, not new independent Higgs species. Their nonlocality along the interval must be retained in the EFT description.

## 7. Base metric, radion and optional transverse extension

**Base metric:** use one metric g on X. For the next quantum-gravity step it may be selected as dynamical; the existing determinant calculations generally hold it external. A tetrad description is an alternative with local Spin(1,3) frame redundancy, not a second independent metric. The selected matter/graph action by itself does not prove the complete diffeomorphism BV/QME extension.

**Radion:** the unified graph fixes L,s. The later reduced Einstein construction adds one positive field `b(x)=L(x)/L0` with canonical coordinate `sqrt(3/2) M4 log b`, under its specified five-dimensional reduction ansatz. At fixed s the two lengths scale together. L0 is a reference parameter; b is the field. Do not integrate a second independent L(x) after introducing b. Promoting s to a second relative-length modulus is a new choice; the large-W parameter trajectory does not make it a dynamical scalar automatically. The bulk/brane gravity weights, possible warp modes, junction stress and higher-dimensional localization/backreaction equations remain to be specified for a fully dynamical graph metric. The reduced one-radius ansatz does not quantize those discarded modes.

**Optional Bott branch:** select the foliation-dependent R9 chart, Euclidean transverse principal symbol, fixed weight, confining profile and epsilon. Fermion bulk **and augmented endpoint** Hilbert spaces tensor the same exterior-form module `E_B=Lambda* C9`, rank512, with one retained zero mode and ordinary trace `coth(u)^9`. Its form grading is not Bose/Fermi statistics. All components remain fermionic. For the weighted bosonic/gauge extension use the scalar and one-form de Rham transverse spaces: in particular there are nine additional massive transverse gauge components with no zero modes. They are not nine new massless gauge fields, and the fermionic index one does not erase their thresholds or the heavy spinor tower.

The 312 coefficient fields are already defined on X; no second tower for them is selected merely by writing a Bott extension for bulk/endpoint graph fields. If they are extended through transverse directions, their action and projection must be separately specified. The transverse coordinates, the frozen weight and the matrices of the Bott operator are not themselves additional four-dimensional scalar fields. The old wrong-sign trace variable and a Morse trace scalar are not silently added to this R9-plus-graph construction. Making the weight, transverse geometry or confinement dynamical adds equations and degrees of freedom not presently frozen here.

## 8. Selected PQ field list and its exact gauge boundary

The selected low-energy module has exactly these new fundamental fields:

1. A relative compact U(1)_PQ connection B on **the existing I_l**, with fixed endpoint trivializations and trivial tangential boundary connection `B_mu=0`.
2. One uncoloured PQ-charge-one complex scalar Q on that same interval, with positive mass parameter m and the specified covariant kinetic/mass action and endpoint sources J0,JL.

Its vertical group is `Gau_rel(B)`: bundle automorphisms equal to identity in both fixed boundary trivializations. Large relative transformations identify the Wilson angle modulo2pi. Globally the holonomy is U(1)-valued; a real t is a local angle, not necessarily a globally defined real function on X. The axion is this holonomy of B, not a second scalar integrated in addition to B5. A Neumann condition on B5 is a gauge-fixed Hodge condition; it must not be used as an extra gauge-invariant restriction on all endpoint-identity maps.

The coupling uses the genuine long-edge colour bundle `E_l=(3,1,6X=−2)` and its integral character `C3=c1(E_l)^2−3c2(E_l)=3Q3`. The mixed action is defined by its differential-character refinement with the boundary trivializations. A bare Q3 coupling without the integral normalization would change the large-gauge problem. J0,JL, their relative phase, m, the PQ kinetic coupling, finite phase conventions and other admitted Wilson coefficients are matching data, not extra fields. Q has two real components and can have a source-induced profile; its actual quadratic spectrum need not equal the free zero-source tower.

There is no massless four-dimensional PQ vector in this relative Dirichlet-vector module; the low-energy compact angle arises from B5. In particular the earlier massless U(1)_V vector is **not** present. The old enlarged U(1)_X×U(1)_V model with S,T and heavy coloured packs, the product U(K) parent, a second interval carrying boundary SM matter/elementary Higgs, and finite deconstruction link/messenger chains are alternatives or regulator proposals. They are not additional simultaneous particle counts. The Gaussian chain bounds do not invent a full interacting PQ/gauge/gravity UV completion. The common graph's total quality and threshold matching remain open.

For separately specified independent PQ and graph bundles, the fixed-base **internal** vertical group is the product `G_graph × Gau_rel(B)`, acting on Q and the shared colour-coupled action as above. The mixed topological interaction does not identify the two gauge groups or create a second colour bundle. Spin lifts and any separately chosen tetrad-frame redundancy are additional structural data, as distinguished next.

## 9. Base diffeomorphisms: an automorphism extension, not an assumed semidirect product

On a fixed structured bundle object, let Aut_struct denote compatible automorphisms of the spin structure, edge bundles, endpoint reductions, relative PQ bundle/trivializations and other **fixed** background data, covering one common base diffeomorphism. Sigma, c, the connections, matter, g and a selected b are transformed fields; they are not required to be pointwise fixed. The allowed base maps preserve orientation and, in the Lorentzian category, time orientation and the chosen support/asymptotic class. They preserve the marked graph incidence and do not act independently on the two copies of X.

There is an exact extension by the image of the lift map,

\[
 1\longrightarrow\mathcal G_{\rm vertical}
 \longrightarrow\operatorname{Aut}_{\rm struct}
 \longrightarrow\operatorname{Diff}_{\rm lift}(X)
 \longrightarrow1.
\]

Here Diff_lift is the image: a diffeomorphism must admit the required spin/bundle/reduction/trivialization lifts. Such lifts are not canonical. The kernel includes the chosen spin-lift automorphisms as well as the internal gauge transformations; a spin lift over the identity frame map has a central sign ambiguity on each connected component. A tetrad presentation introduces local Lorentz frame transformations instead, with its own action and possible ineffective central identifications. Neither presentation should be silently identified with a faithful direct product before its action on every field has been checked. A decomposition into a globally defined `Gau semidirect Diff` is therefore not justified without extra choices and a splitting proof. On a groupoid whose objects vary over bundle topologies, use isomorphisms covering base maps instead of pretending one fixed-bundle automorphism group reaches every topology. A fixed external metric restricts actual within-object spacetime symmetries to its preservers; diffeomorphism covariance between background objects is not the same as quantizing or quotienting that external metric.

A fixed foliation/transverse chart, marked thermal state, source profile or reference geometric tensor similarly either restricts the automorphisms to its preservers or must co-transform as part of the background object. Calling it “auxiliary” does not prove its physical independence. General interval reparametrizations are not an additional gauge freedom of the present fixed-metric graph unless an interval/gravity formulation implementing them is selected.

For root's metric-carrier matching, use an existence/carrier-only isomorphism witness iota, not an intrinsic soldering form. Do not restrict the physical gauge group to transformations preserving one literal iota or to induced Levi–Civita transformations. The companion carrier audit proves the necessary and sufficient `rho_2 c1(det F)=0` condition for ordinary short-carrier bundle matching on the selected globally hyperbolic spin base. This condition includes torsion. The compact reduction R used to construct that carrier must be a named field/background choice; contractibility of its fibre does not by itself make different R physical gauge copies. If carrier matching is imposed, it restricts the admitted bundle category; it does not alter the full endpoint gauge group within an admitted object or retroactively retract the earlier all-faithful-SM-bundle classical construction without that extra match. Matching a prescribed product-cover lift or fixed asymptotic framing is a stronger problem; on a closed four-manifold, the mod-two condition alone is insufficient.

## 10. Exact unresolved selections for the configuration groupoid

- Choose the causal base category and which metric/length/localization variables are dynamical; the present closed-Euclidean and globally-hyperbolic uses are distinct.
- Adopt the312-real-coordinate boundary chart explicitly; any further functional ties, quotient by a gauged family/deck/CP symmetry, or promotion of bulk parameters changes the choice.
- Specify whether the field space includes all smooth sigma sections in the fixed coset bundle or a declared topological component. Never replace this silently by one global U chart.
- If the metric-induced carrier is demanded, impose its actual characteristic-class condition and keep iota carrier-only; do not reduce the connection space to soldered/metric-natural connections.
- Specify the physical endpoint/augmented fermion domains on varying backgrounds, together with the causal gauge/ghost domain and intrinsic measures. Constant-background positive spectral identification is not the complete quantum domain theorem.
- Select the finite EFT order, gravitational/boundary counterterms, phase conventions, source data and common regulator. The field inventory does not itself establish the QME or a physical vacuum.
- The chosen PQ messenger is an EFT module; no unlisted ultraviolet states or universal gravity bound are included. Optional parent constructions require a new inventory and new bundle/phase matching.

This is a concrete selected classical field inventory with an explicit automorphism rule. Its unresolved choices are visible; it is not an assertion that the metric geometry uniquely derives the action or quantum theory.
