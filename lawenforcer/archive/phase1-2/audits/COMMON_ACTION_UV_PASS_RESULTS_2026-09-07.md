# Common action, hybrid residue, ultraviolet quality and the vacuum

7 September 2026. User-authorized successor to INTERACTING_COMPLETION_PASS_RESULTS. The four workstreams have separate registrations, derivations and executable diagnostics. Earlier Cards, engines, proof reports and publications remain unchanged.

This pass supplies a single classical graph/Higgs/PQ construction, an explicit positive twisted-spinor reduction, a full gauge/Goldstone residue calculation on the Wilson-angle family, and a derived all-harmonic ultraviolet bound for a specified messenger theory. It also gives counterexamples showing why the total quantum-gravity PQ bound and an observed coupled vacuum do not follow from the available data. Those counterexamples are substantive results, not additional assumptions labelled as solutions.

## 1. The full gauge/Goldstone calculation

The [hybrid residue calculation](FULL_HYBRID_RESIDUE_2026-09-07.md) retains the actual first-order boundary complex d, its derivative V=d', the vector operator A0=d-dagger d, and the bulk-scalar/boundary-Goldstone operator A1=d d-dagger. On the background A5=theta(x)T with the boundary sigma at its reference, the Feynman-gauge Hessian has diagonal four-vector A0 and scalar A1 blocks, the actual ghost A0, and off-diagonal curvature vertices 2(partial_mu theta)V and their adjoints.

The off-diagonal vertices matter. Constant-background spectral pairing does not justify replacing this varying-background Hessian by three scalar determinants. The calculation explicitly retains the failure of d(theta(x)) to commute with spacetime differentiation. In a common proper-time convention its complete gauge-ray residue is

zeta_G = 3 zeta_0 - (16 pi^2)^-1 integral dt/t integral_0^1 dx
              (5-2x) Tr[e^(-xtA1) V e^(-(1-x)tA0) V-dagger].

Here zeta_0 is the one-real-scalar A0 residue, not a ghost residue with an independently selected physical weight. The extra term combines the diagonal partner correction with the Yang-Mills curvature mixing. The fixed photon and physical Wilson scalar are retained; their angle vertices vanish on the stated generic-angle family. Enhancement points require a different light-field treatment.

The hybrid boundary states can be eliminated exactly in the resolvent. For the canonically normalized Robin matrix S, the A0 bulk reflection is (p-S)(p+S)^-1 and the A1 bulk reflection is its negative, including the Dirichlet/Neumann complementary projectors. The spectral dependence of the latter is essential: differentiating it retains the contributions of boundary Goldstone states to resolvent powers. It is not an ordinary Robin replacement with a fixed new constant.

This permits a continuum calculation through explicit Green functions, without a finite eigenmode cutoff. The notes distinguish the common proper-time identity from the radial momentum-tail estimate. At theta=1.2 relative to pi/2, with short length L/4 and long length L, the continuum-kernel quadrature gives approximately

Delta zeta_G = -0.0068944.

The three-scalar shortcut gives about -0.0003379 on the same diagnostic. The difference is therefore significant compared with the correction being calculated. Exact spatial integration and a Bernstein-ellipse argument now give analytic infrared, ultraviolet and finite-band quadrature errors below 6.58e-8, 9.93e-8 and 5.05e-9 respectively. These are exact-node analytic bounds; floating node construction, input transcription and matrix arithmetic have not been enclosed by directed intervals. Grid refinement is a numerical diagnostic, not that remaining enclosure. This is a gauge-sector reference correction in a stated field convention, not a complete matched Higgs pole or an all-sector kinetic prediction.

## 2. One classical graph, with the original Wilson Higgs

The [unified construction](UNIFIED_GRAPH_HIGGS_2026-09-07.md) fixes the global groups and their faithful embeddings:

- short bulk: [SU(4) x SU(2)_L x SU(2)_R]/Z2;
- long bulk: [SU(3) x Spin(5) x U(1)_(6X)]/Z6;
- endpoint reductions and the junction sigma: a common K containing the faithful SM subgroup;
- PQ: a relative U(1) connection on the existing long edge.

The actual lepton Card, its positive source metrics and its whole conjugate neutral domain are matched explicitly. Complete quark/lepton representations and gauge-compatible family coefficients are supplied. The quark target and scalar-selector coefficients are model data; this is not an observed flavour fit or a claim that every earlier quark diagnostic is unchanged.

The Higgs is the long Spin(5) connection and its relative endpoint reduction. Its global coordinate is the smooth S4 projector P(n)=(1+n.Gamma)/2. Both poles are regular, and the Card's spinor half-angle rotation is reproduced. This resolves the earlier coordinate failure while staying inside the original Spin(5) algebra. The additional unitary cap from the preceding pass is not needed in this selected construction. No independent elementary Higgs is added.

On a faithful quotient bundle the spinor's symplectic pairing is line-valued; no nonexistent square root of the hypercharge determinant line is assumed. The actual projector source/complement map and transported kinetic norm are checked before using their determinant. Varying frames contribute their connection vertices.

A topological restriction remains and is proved directly. A Wilson parallel transport is a bundle isomorphism, so it cannot carry a rank-two subbundle of nonzero second Chern number into a trivial one. On a weak instanton bundle over S4, the north and south pole reductions have different Chern numbers. They are individually smooth projectors but cannot be joined by the proposed global constant-angle trajectory with fixed endpoint reductions. The selected configuration space therefore consists of actual transport-compatible connections and reductions. A coordinate change cannot enlarge it without changing the theory.

Complete short and long boundary chiral packs cancel their localized perturbative anomalies, including the Abelian mixed terms. Their Spin(10) representation extension also controls the four-dimensional global anomaly on the chosen spin category. Augmented positive boundary trace coordinates are parts of the same fields, not extra fermion species. This does not construct the full five-dimensional parity-odd regulator and inflow under all graph and sigma-field transformations; that quantum specification remains necessary.

## 3. Matching the actual bulk spectrum changes the running

The same note computes the one-loop bulk KK representation coefficients, using d(g^-2)/d log(mu)=b/(8 pi^2). A full high-level gauge multiplet contributes 7 C_A/2 and a Dirac representation contributes -4T(R)/3.

| Sector | Long-edge b | Short-edge b |
|---|---:|---:|
| Common colour projection | 5/2 | 6 |
| Weak SU(2)_L projection | 5/2 | -1 |
| Hypercharge projection | -17/6 | 3 |

At short length L/4 their leading common-diagonal Weyl coefficients are respectively 4, 9/4 and -25/12. Bulk matter substantially changes the old pure-Yang-Mills calculation, and the short weak sector screens. These are coefficients in the stated logarithmic threshold-sum prescription. Exact Card thresholds, boundary sigma effects and conversion of the power-law term to a physical five-dimensional coupling still require finite matching. The old numerical PQ running window cannot be copied into this spectrum. Above the transverse localization threshold, its additional spinor and gauge modes enter as well.

## 4. The ultraviolet messenger bound is now derived

The [PQ ultraviolet analysis](PQ_UV_COMPLETION_2026-09-07.md) replaces the previously assumed total harmonic coefficient with an exact calculation for a specified local finite messenger chain. It includes both linear and quadratic endpoint breaking simultaneously, proves positivity of the full Gaussian Hessian, sums every Fourier harmonic, integrates all four-dimensional momenta, and supplies an analytic omitted-momentum bound.

The exact endpoint Green function is obtained from the finite recurrence rather than a continuum approximation. Independent small-matrix checks detect two transcription errors in a source-paper formula; the corrected expressions and their scope are recorded. A Wiener-norm argument controls the complete source saddle, and the quadratic determinant admits an exact convergent harmonic expansion.

For the stated 200-link example, reducing the transfer mass by 20 percent and allowing the specified endpoint quadratic terms gives a messenger contribution to the physical strong angle below

2.53 x 10^-23.

This number is derived for the entire specified Gaussian messenger sector and does not use the old assumed million-times-cutoff-to-the-fourth ultraviolet allowance. Fluctuating gauge and radial fields, the anomaly sector and gravity are outside that Gaussian integral.

The proposed colour deconstruction has a separate quantitative obstruction. Positive tree-level diagonal matching implies min S_instanton <=8 pi^2/[(n+1)g_s^2], with the stated modification when finite thresholds are included. At the former favourable coupling and 200 links, at least one parent action is at most 3.872. There is no controlled dilute-instanton calculation at every site at that point. With the declared requirement S_i>=25, at most 30 links are allowed, while the stressed source class first meets its quality bound at 35. This is an exclusion under the stated matching/control criteria, not every nonperturbative gauge theory.

Finite radial link fields can vanish, permitting unequal parent bundles and independent phases. The smooth continuum common-slice argument does not exclude those finite-action configurations after deconstruction. An explicit two-parent phase potential demonstrates how an uncontrolled term can misalign the low-energy QCD minimum.

Finally, gauge invariance permits a chain-spanning link-product operator with an independent complex coefficient. Its degree suppression can be computed for a supplied gravitational scale and coefficient, but the coefficient itself is not fixed by the Card, the anomaly character or the messenger determinant. These are explicit counterexamples to deriving a universal gauge/gravity PQ bound from the present low-energy premises. Closing that full bound requires a microscopic action/domain and its independent Wilson coefficients, not merely a longer Gaussian calculation.

## 5. A genuine spinor reduction, and its physical cost

The [spinor and vacuum calculation](SPINOR_COUPLED_VACUUM_2026-09-07.md) first proves a local principal-symbol obstruction: the original indefinite metric Dirac square cannot be made positive elliptic by changing a density or adding a smooth confining potential. Nonzero null covectors also obstruct strong ellipticity of the corresponding adjoint square. The propagation choice must change if positive elliptic heat methods are to be used.

On the already selected foliation chart, the new weighted Bott-Dirac operator acts on Lambda* C9 and obeys B_w^2=L_w+2N_form. Its self-adjoint domain, unique even zero mode, gap, Real structure and exact graph tensor reduction are explicit. Every graph spinor is retained once. The first-order domain is the form domain of the squared operator, a distinction corrected during independent review.

This operator has rank 512; that is the minimum for its particular eighteen-generator linear oscillator ansatz. It is a twisted positive spinor model, not the unchanged indefinite rank-16 shape-spinor operator. Its ordinary heat trace is coth(t)^9. The index trace equals one, but using that index in a physical determinant would wrongly erase all heavy components. A full weighted gauge extension also contains nine massive transverse gauge components. Their gap and heat count are now supplied. Exact omitted-mode bounds quantify low-energy decoupling, while local gravitational and gauge thresholds still require matching.

Constant retained profiles close the selected weighted classical matter equations. A varying confinement profile adds explicit complement kinetic terms. Neither the confining weight's dynamics nor its higher-dimensional gravitational stress is determined by choosing its ground state.

## 6. Coupled vacuum equations, a solved benchmark and a nonuniqueness proof

For the scale-free Card family the graph contribution scales as b^-6 W in Einstein frame, where b=L/L0 and the canonical radion is sqrt(3/2) M4 log b. With that contribution alone, a stationary finite radius requires W=0 and then has zero radial Hessian. The graph Casimir energy alone cannot give a strictly stable radius in this family.

Including allowed bulk and localized vacuum terms A/b+B/b^2 gives explicit stationary and stability conditions. At a stationary angular background of graph energy C, selecting vacuum density rho requires A=2rho+4C and B=-rho-5C; the physical radion mass is (40C-4rho)/(3M4^2). The general formulas also retain independent radius dependence of masses and mixed angular/radion Hessians.

A solvable all-harmonic circle benchmark has an interior angular minimum at theta approximately 1.28656432 and a positive radion mass after that matching. This is a solved four-dimensional radion-Einstein example with its spectrum and tensions specified. It is not the actual Card vacuum, an observed fit, or a solution of the full higher-dimensional warp and confinement equations.

There is also an exact nonuniqueness witness for the actual admitted coefficient-scalar sector. If t is the invariant product vanishing at the Card orbit, replacing A_C t by A_C t-a t^2+b t^3 leaves all target values, tadpoles and masses unchanged. For a^2>4A_C b it creates lower vacua. Both potentials are invariant and coercive. Thus the previous quadratic matching data do not select the global vacuum. Allowed finite tensions independently change the radius and spacetime curvature without changing the fixed-radius graph operator.

An observed coupled vacuum therefore cannot be determined from the current data alone. It requires the full matched potential and kinetic metric, the independent gravitational terms, physical scale selection and localization dynamics. Assigning those coefficients is a new model specification; it is not a consequence of the determinant certificates.

## 7. Reproducibility and the remaining boundary of the result

The [combined validator](COMMON_ACTION_UV_PASS_VALIDATION_2026-09-07.py) runs the four new suites and pins the prior physical and interacting completion manifests. Its [result manifest](COMMON_ACTION_UV_PASS_VALIDATION_2026-09-07.json) records checks, hashes and explicit scope flags. Independent reviews cover the hybrid algebra, global group/projector/domain maps, PQ transfer and harmonic bounds, spinor tensor/domain conventions and radion/selector equations.

The tractable closures are now explicit constructions or formulas: one classical graph, the gauge-ray hybrid residue, the complete Gaussian messenger bound, a selected positive spinor reduction and a computed reduced vacuum example. The outstanding physical requirements are the directed numerical arithmetic enclosure and complete matter matching, the full graph quantum regulator/inflow, the interacting gauge/gravity PQ contributions, and selection/evaluation of the actual coupled vacuum. The last three are not implied by the present premises, as the new obstructions and counterexamples demonstrate.
