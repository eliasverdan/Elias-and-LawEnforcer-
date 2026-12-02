# Five-task construction: proofs, explicit models and remaining obstructions

7 September 2026. This is a new research layer following the whole-construction repairs. It does not open Gate 762, replace frozen numerical evidence or promote an experimental prediction. The five requested tasks have different closure statuses: several mathematical gaps are now filled, while the full physical completion is still underdetermined by the supplied programme data.

## 1. Continuous determinants and omitted tails

The [continuous determinant proof](CONTINUOUS_DETERMINANT_PROOF_2026-09-07.md) treats the pinned synthetic Card and its entire exact declared large-W family in the v2 lepton convention. Exact matrix bounds, positive response identities, growing/decaying transfer decomposition and determinant perturbation inequalities replace the previous sampled envelopes. Both full lepton matching determinants are nonzero for every q>0, every real theta and every s=W0/W in (0,1]. For every q>=24,

|R_e(q,theta)| <= 1120 exp(-2q),
|R_N(q,theta)| <= 2240 exp(-2q),
|-2R_e-R_N| <= 4480 exp(-2q).

With radial normalization 1/(8 pi^2), the omitted absolute lepton tail beyond Q>=24 is at most

[4480/(8 pi^2)] exp(-2Q) [Q^3/2+3Q^2/4+3Q/4+3/8].

The infrared estimate is equally uniform in s and theta: |Xi|<=552+216 log(1/q) for 0<q<=1. Hence

integral_0^delta q^3 |Xi(q,theta)| dq/(8 pi^2)
 <= [delta^4/(8 pi^2)] [303/2+54 log(1/delta)], 0<delta<=1.

The companion result gives rigorous, conservatively rounded bounds of 6.528725e-16 for the normalized UV tail above q=24 and 1.110417e-19 for the normalized IR contribution below q=1e-5. Both are uniform along the entire exact family and in theta. The proof also retains an independent, weaker fixed-Card Jensen/Blaschke estimate that allows isolated zeros; the stronger positivity argument actually excludes them for q>0. These estimates are for relative magnitudes. They do not control angle derivatives or determine the fermionic global phase.

**Still needed:** certified finite-band quadrature and derivative estimates for a certified potential/vacuum computation, plus the other physical sectors. Existing numerical diagnostic outputs remain labelled by their original evidential scope; the new analytic proofs are a separate evidential layer.

## 2. One convention for operators, units and matching

The [operator/units/matching note](OPERATOR_UNITS_MATCHING_CONVENTION_2026-09-07.md) fixes a common working interface: Lorentzian (-+++), Euclidean Einstein sign, reduced Planck normalization, q=Lp_E, mu_star=1/L, physical ell_F, actual-variation fibre metric, Gamma-normalized heat moments, full generator Gram forms, v2 fermion frames and action-based multiplicities.

Two consequences prevent another normalization repair from being mistaken for a prediction:

- The same scaled fibre operator has physical eigenvalues lambda_generator/(4 ell_F^2). This does not set ell_F=L or construct a positive realization of the indefinite fibre.
- The dimensionless Card admits a continuous rescaling of all lengths and inverse masses. It cannot select a scale in GeV. The leading Wilson curvature mass is L^-2 U''/zeta, with a physical pole/residue calculation still required.

An explicit Euclidean reference operator is supplied for the scalar/gravity calculation: D_Phi=i gamma^A nabla_A+gamma_* Phi on a specified Riemannian spin product with a unitary coefficient bundle. Its domain and trace must be supplied. The graph matching operator, this reference Dirac operator and the physical indefinite parent are not identified by a notational convention. Their physical identification remains a construction obligation.

## 3. The actual large-W response

The [actual-limit derivation](LARGE_W_ACTUAL_LIMIT_2026-09-07.md) takes s=W0/W to zero analytically in the declared scaling family. It constructs finite matrices at s=0; infinity is not approximated by another large finite W.

The short-edge response is W_h(s,q)=s q A_h+O((s q)^3). Since the high kinetic block also scales as s and the bridge as sqrt(s), its inverse leaves a finite contribution. In the charged sector the limiting Schur term is

-q^-1 Lambda_dagger H(0)^-1 Lambda.

Deleting the short edge would miss this term. The neutral sector splits a surviving high-left response from a massive high-right Majorana block. The latter contributes a first correction -s C(q) M_hh^-1 B(q), including a nonzero q^2 coefficient.

For the stated Card, on s>0, q>0, sq<=1/10, the quantitative response estimates are

||Sigma_e(s,q)-Sigma_e(0,q)|| <= (9/32)s^2 q,
||Sigma_N(s,q)-Sigma_N(0,q)|| <= (9/32)s^2 q+5s(3/25+q/100)^2.

Thus a neutral O(s(1+q)^2) estimate is available on expanding logarithmic windows. The former proposed O(s(1+q)) rate is false there. The positivity argument proves invertibility of the limiting matrices for every positive real q.

Combining those response estimates with the uniform determinant bounds now proves the actual integrated lepton limit, uniformly in theta:

sup_theta |U_s(theta)-U_0(theta)| = O(s log^5(1/s)) -> 0.

Here U_0 is the convergent improper integral of the explicitly constructed s=0 determinants with the current lepton weights. Equation (26) of the derivation gives an explicit bound for finite cutoffs and s, including its applicability conditions. This is a mathematical convergence theorem, not a fit to finite-W samples.

**Still needed:** convergence of angular derivatives and of the other physical sectors; common regulator/kinetic matching; the full vacuum and pole/residue extraction. The declared W trajectory itself is a model input, not a theorem selecting that trajectory from the metric bundle.

## 4. Physical parity and a flavour selector

The [explicit parity/flavour completion](PHYSICAL_CP_FLAVOUR_COMPLETION_2026-09-07.md) supplies a classical gauge-invariant Pati-Salam EFT extending the elementary complex-bidoublet Card: parity partners, Hermitian flavons, two Yukawa operators, a Majorana operator, an actual spatial parity lift and nonnegative scalar/flavour potentials. A real right-breaking vacuum is proved to minimize the displayed tree potential. A degree-six deck-invariant flavon potential selects a chosen finite orbit.

This is a constructive existence result with explicit new inputs. The targets encoded in that potential are not derived from the metric. Two supplied target pairs give exactly the same positive quark mass eigenvalues and different CKM invariants (J approximately 0.0962250 and -0.0269430). Equal matter normalization and the stated symmetry therefore do not fix the flavour selector.

The action has zero tree quark determinant phase on the chosen zero topological branch. It also exposes a concrete remaining obstruction: parity permits

alpha i(det Phi-det Phi*) (|Delta_R|^2-|Delta_L|^2).

Its first derivative displaces the proposed real vacuum when alpha is nonzero, and that phase changes arg det(M_u M_d) in the explicit model. Setting alpha=0 is a matching choice; its radiative stability has not been established.

**Still needed:** a mechanism protecting the scalar phase, heavy-threshold matching, the physical determinant/Pfaffian phase on the complete quotient/bundle/domain category, and realistic lepton/Higgs integration. The elementary bidoublet completion does not automatically extend the Wilson-Higgs graph or preserve its protection mechanism. A parity action on asymmetric domains must also be constructed, not inferred from Hermitian coefficients.

## 5. Reduced scalar/gravity action

The [action calculation](REDUCED_SCALAR_GRAVITY_ACTION_2026-09-07.md) computes every bulk term through a0+a2+a4 for the explicitly declared 14-dimensional Dirac-scalar class and its fixed-product reduction. It includes the potential, scalar kinetic term, nonminimal coupling, gauge term, Einstein coefficient and curvature-squared terms. It also gives formulas resumming the internal heat trace while expanding only base curvature.

The canonical one-scalar reduction has F(h)=F0-h^2/6: xi=1/6 in this class and at this heat order. The corrected internal a4 invariant is 53/(320 ell_F^4); the base quadratic curvature term is proportional to -18 C_Weyl^2+11 E_GB. An Einstein-frame calculation supplies the positive-region scalar kinetic factor and the constant-field stationarity condition V'F-2VF'=0.

Two obstructions are now explicit:

1. For equal Yukawa magnitudes, the formal quartic minimum has F=0 and does not give a healthy Einstein vacuum.
2. For a constant commuting scalar and a positive Laplace cutoff profile, the exact flat-base spectral potential is strictly decreasing in phi^2. Its apparent finite quartic minimum is a truncation artefact. The resummed Einstein coefficient stays positive at finite field; for equal Yukawa magnitudes and no extra matching terms, the corresponding two-derivative Einstein-frame potential instead increases with phi^2 and is minimized at zero. These are results for the stated product operator/domain, not no-go theorems for the Wilson angle or general curved, noncommuting or quantum completions.

**Still needed:** the physical positive operator/domain/trace, its scalar map, field-dependent geometry or stabilization mechanism, higher/boundary terms, and finite gravitational matching coefficients. Adding a fixed c_R integral sqrt(g)R^2 leaves all flat Card relative determinants unchanged. This explicit freedom proves that the complete physical reduced action cannot be uniquely computed from those Card data.

## Integration and the next necessary fixes

These results belong to three distinct constructions: the 761B boundary-response family, the elementary parity/flavour EFT, and the specified Dirac-scalar reference. Combining their successful pieces into one action requires explicit maps of fields, domains, measures and matching coefficients. Treating these maps as automatic would recreate the principal error found in the review.

The next concrete work is therefore to extend the lepton convergence theorem to angular derivatives and the full coupled potential; construct a common physical operator/domain incorporating the chosen Higgs and flavour mechanism; protect and match its strong-CP phase; and evaluate its gravitational/scalar trace with the finite coefficients declared. The new notes give formulas and counterexamples that these choices must pass. They do not claim a unique completion where the existing inputs provably leave freedom.

## Verification

All four companion checkers passed in the combined run. The large-W checker passed 17 checks, the classical parity/flavour checker 20, and the conditional scalar/gravity checker 19. The determinant checker verified rational bounds on the loaded Card, exact mass/frame symmetries, pinned inputs and high-precision factorization identities. The main inequalities and convergence statements are proved in the notes; numerical samples supply no continuum proof constants.

The determinant proof and large-W error arithmetic were independently reviewed. Two separate reviews checked the scalar/gravity signs, dimensions, heat coefficients and Einstein-frame formulas; their product-domain, trace and vacuum-scope corrections are incorporated.

The [validation manifest](FIVE_TASK_CONSTRUCTION_VALIDATION_2026-09-07.json) records commands, statuses, output logs and hashes. Run [the validation script](FIVE_TASK_CONSTRUCTION_VALIDATION_2026-09-07.py) to reproduce the checks. The README and current correction supplement link this new research layer. Frozen engines, the supplied Card and distributed publication PDFs retain their historical versions.
