# Continued construction: derivatives, operators, phases and gravity

7 September 2026. This is the second unnumbered construction pass authorized by the user. It adds proofs and explicit conditional models to the [previous five-task results](FIVE_TASK_CONSTRUCTION_RESULTS_2026-09-07.md). It does not open Gate 762, change the frozen Card or engines, or promote a physical prediction.

The main advance is a continuously controlled, normalized constant-angle gauge-plus-fermion functional, with its actual large-W limit and the derivatives needed for potential curvature. A charged physical graph operator now explains the v2 signs and spectral counting. A separately declared axion EFT supplies a protected colour-phase matching mechanism. The gravitational calculation resums the internal tower, fixes its relative fermion coefficients through base curvature squared, and identifies where a local all-modes-integrated action fails.

These constructions also expose additional omissions: the quark engine retained v1 signs; the raw gauge quartet omitted a field-measure determinant; deck tensors allow lower-degree CP sources; the graph and metric fibre have different ultraviolet spectral dimensions; and massless thresholds obstruct a uniform local curvature expansion.

## 1. Continuous control of the current sectors

Write q=L p_E, s=W0/W, W0=2pi, and use the exact scaling family 0<s<=1 with its literal s=0 response matrices. The [angular proof](ANGULAR_DERIVATIVE_CONTROL_2026-09-07.md) establishes global C3 regularity of the lepton potential, including massless angles. Differentiation through the radial integral is justified through order three. For Xi_ell=-2R_e-R_N its infrared bounds are

|Xi_ell'|<=1944/q,
|Xi_ell''|<=972/q+25920/q^2,
|Xi_ell'''|<=486/q+39366/q^2+708588/q^3.

Every bound is integrable against q^3 dq at zero. For q>=24, the respective bounds are (952,1120,1456)exp(-2q). The normalized omitted ultraviolet tails from q=24 are at most approximately (1.388,1.633,2.122) times 10^-16. Positive endpoint enlargements, rather than a presumed uniform mass gap, establish these estimates.

The potential and its first three angular derivatives converge uniformly to those of the actual limiting determinant. Quantified C1 and C2 error bounds follow from the previously proved function error E(s) and an explicit common third-derivative bound M:

||U_s'-U_0'|| <= (4/3) M^(1/3) E(s)^(2/3),
||U_s''-U_0''|| <= (14/3) M^(2/3) E(s)^(1/3).

The corresponding lepton rates are O(s^(2/3) log^(10/3)(1/s)) and O(s^(1/3) log^(5/3)(1/s)). These constants are conservative; they establish convergence, not a precision vacuum determination. C4 for the actual Card remains unproved. The charged zero-momentum kernel has dimension six at theta=0 modulo 2pi and vanishes away from those angles.

The [other-sector construction](OTHER_SECTOR_CONTROL_2026-09-07.md) supplies the following extensions.

| Sector | New continuous result | Precise scope |
|---|---|---|
| Quarks | Positive-q invertibility, infrared/ultraviolet tails, explicit s=0 responses, global C3 and uniform C3 convergence | New v2 wrapper with the same Q/u/d coefficients and shared lambda_q. The frozen v1 engine is a different boundary problem. |
| Electroweak transverse gauge | Exact positive 14-dimensional compression of the existing 47-dimensional determinant; global C2 and uniform C2 convergence | Current Card: zero tangential and far normal coefficients, PSD junction normal form, stated trace sidecar. |
| Colour octet and short-edge leptoquark gauge blocks | Relative determinants and all angular derivatives vanish exactly | Their current blocks have no Wilson-angle dependence. |

Each quark Schur response differs from its actual limit by at most (13/32)s^2 q when sq<=1/10. The integrated function error is O(s^2 log^4(1/s)), with explicit derivative error bounds. The gauge compression satisfies ||C_s-C_0||<=2s+s^2/24 for every q and theta. Its second-derivative potential error is O(s log^6(1/s)). Both shrinking sectors retain a finite pointlike kinetic response; deleting the short edge would give the wrong limit.

With the measure convention below, these proofs apply simultaneously to the displayed functional

U_GF(s,theta) = (8pi^2)^-1 integral_0^infinity q^3
 [3R_T/2 - 6R_u - 6R_d - 2R_e - R_N] dq.

Thus U_GF is globally C2 and converges uniformly with its first two angular derivatives to the literal s=0 functional. The -6 weights include Dirac statistics and three colours. This is the current graph's constant-background gauge/fermion contribution. Additional scalar and axion sectors are not implicitly included. The result does not compute the external-momentum residue or pole mass.

## 2. The gauge measure correction is required

Exact finite Gaussian elimination gives a residual term in the historical raw quartet:

(1/2) Delta log det P_b - (1/2) Delta log det m_0,

where P_b is the auxiliary boundary penalty and m_0 the ghost mass Gram matrix. At the tested mesh and theta=0.71 it is approximately -5.23615995 times 10^-8, independent of q and gauge parameter. A small momentum-independent remainder is not an integrable ultraviolet tail.

The successor explicitly normalizes the auxiliary Gaussian and ghost/gauge coordinates, subtracting this term. The normalized quartet cancels exactly in the constant flat background and leaves the 3R_T/2 contribution. The checker records both the raw defect and corrected cancellation, rather than treating the discrepancy as roundoff. This normalization is a declared measure choice justified by the Gaussian calculation; the Ward identity alone does not select the full physical measure. The same measure must accompany any continuum regulator comparison.

## 3. A common local physical operator

The [operator/domain construction](COMMON_GRAPH_OPERATOR_DOMAIN_2026-09-07.md) realizes boundary kinetics by adjoining their positive finite-dimensional Hilbert space:

H_K = L2(edges) direct_sum (C^d,K),
Dom D_K = {(psi,v): psi in edgewise H1, v=x_psi},
D_K(psi,v) = (D_y psi, K^-1[Bx_psi+y_psi]).

The domain is independent of the eigenvalue. The Green form and adjoint calculation prove self-adjointness and compact resolvent. Its eigen-equation y+Bx-lambda Kx=0 at lambda=iq gives the actual charged v2 signs after Rhat=iR. A two-Pauli-spin Hamiltonian has H(k)^2=D_K^2+|k|^2, fixing the physical multiplicity without doubling the KK chirality a second time.

The [spectral-identification supplement](COMMON_GRAPH_SPECTRAL_IDENTIFICATION_2026-09-07.md) connects the full charged matching characteristic to this operator, retaining the cap determinant, boundary norms and zero multiplicities. On a cap chart F(z)=B+W(z)-zK has F'(z)=-Gamma(z)^dagger Gamma(z); the cap plus boundary resolvent therefore gives the characteristic's logarithmic derivative. This identifies the finite-s charged spectrum, beyond matching a local Euclidean pencil.

For neutrals, an explicit spin/Nambu doubling with antisymmetric pairing gives a self-adjoint local Real operator and reproduces the accretive mass pencil. Full identification of the original neutral Card's caps and conjugate domain remains necessary. Pointwise particle-hole symmetry does not orient its global Pfaffian line.

There is also a spectral-dimension obstruction to silent reuse: a finite graph with boundary states has one-dimensional internal Weyl growth and hence five-dimensional total ultraviolet growth. The earlier metric-fibre reference has dimension fourteen. Their absolute spectral-action moments and gravitational coefficients need a derivation of the discarded transverse spectrum and its matching scale.

## 4. Protected phase matching and an additional flavour omission

The [protected-phase construction](PROTECTED_PHASE_MATCHING_2026-09-07.md) proves the common-regulator Schur phase identity, keeps kinetic congruences and anomalous basis Jacobians consistent, and computes an added vectorlike heavy determinant phase from its regulated index.

It supplies a concrete EFT below Pati-Salam breaking: a compact PQ scalar, three vectorlike colour triplets, one charged singlet and eight neutral singlets, with stated representations, PQ charges, masses and interactions. Its colour anomaly is three; the mixed hypercharge and gravitational coefficients cancel. On closed spin manifolds with the faithful SM quotient its integer index is

I_PQ = 3 Index(E_D) - Index(det E_D) - 8 Index(1)
     = integral(c1^2-3c2) = 3Q3.

This supplies a well-defined 2pi-periodic axion phase even when Q3 is fractional on the allowed quotient bundles. Under the declared exact anomalous PQ Ward identity and axion zero-mode integration, shifting the compact axion removes any arbitrary constant matched colour-theta parameter from shift-invariant observables. Weak CP remains allowed. Its induced effective-theta displacement is controlled by the CP-odd QCD correlator divided by the susceptibility; it has not been computed or set to zero.

Exact PQ, the new spectrum, its heavy-number symmetry and its scales are additional model input. This construction does not repair an undefined original chiral measure, eliminate non-QCD phase characters, prove PQ quality, select a unique flavour vacuum or supply a viable relic history.

The new flavour issue is concrete. Available deck projectors permit the degree-two CP-odd invariant Im Tr(P_i S P_j T)/M_F^2. Multiplying it by the parity-allowed bidoublet phase operator gives a CP-even parent interaction that sources a phase after flavon symmetry breaking. In the earlier Fourier example this particular invariant vanishes accidentally, but a degree-three invariant survives. Degree-six Jarlskog suppression requires a stronger continuous flavour symmetry and cannot be assumed for the present deck-tensor theory.

## 5. Full internal traces and explicit gravitational matching data

The [trace calculation](EXACT_WILSON_GRAVITY_TRACE_2026-09-07.md) uses a minimally covariantized graph operator on a closed Euclidean base at constant theta. For the charged operator the complete relative KK heat trace, including boundary states, is fixed by its matching determinant. Neutral reuse remains conditional on the full spectral identification above. The full spinful neutral trace requires a one-quarter logarithmic-trace factor; the spin-reduced convention uses one half. Confusing them doubles the Majorana contribution.

For Xi_F with physical fermion weights and a common positive infrared regulator mu/L, all internal spectral orders contribute to

Delta V_mu = (8pi^2 L^4)^-1 integral_mu^infinity q(q^2-mu^2) Xi_F(q,theta) dq,
Delta F_mu = (48pi^2 L^2)^-1 integral_mu^infinity q Xi_F(q,theta) dq,
Delta L_E,curvature^2 = G4 Xi_F(mu,theta)/(16pi^2),
G4 = (-18 C_Weyl^2+11 E_GB)/1440.

The total derivative omitted here integrates to zero on the declared closed base. These expressions resum the internal tower while expanding through second order in base curvature. The proved lepton bounds make the relative potential and Einstein coefficient finite as mu tends to zero. Angular regularity of the latter requires stronger infrared estimates because its radial weight is q rather than q^3.

The actual charged sector has changing zero-mode multiplicity, so its local curvature-squared contribution has a logarithmic massless threshold. A divergence in the combined coefficient depends on the net weighted zero multiplicity; no cancellation with other sectors is established. A uniform physical treatment retains the light fields or the nonlocal curvature terms. Ultraviolet tail control alone does not justify integrating every mode into one local action through these angles.

An independent circle tower is evaluated exactly: potential winding coefficients 3/(16pi^2 L^4 k^5), Einstein coefficients 1/(48pi^2 L^2 k^3), and a logarithmic curvature threshold. On S4 times that circle, the full finite-cutoff heat-profile spectral action is also evaluated as a convergent double spectral sum, with all base and internal orders. This benchmark is not the full Card or the interacting reduced action.

The conditional subtraction prescription states its finite inputs explicitly:

| Matching datum | Declared value or remaining parameter |
|---|---|
| Scale and reference | mu_star=1/L, theta_ref=0 |
| Reference vacuum energy | V_ref=0, a subtraction choice |
| Einstein coefficient | F_ref=M_*^2>0; M_*L is a new parameter |
| Reference angular kinetic coefficient | K_theta,ref=2/L^2, a supplied normalization |
| Independent local C^2, R^2 and Euler terms at the reference | Zero in the displayed subtraction prescription |
| Fermion coupling to gravity | Minimal; no independent curvature endomorphism |
| Axion/flavon sector | New scales, couplings and flavour coefficients explicitly named in their EFT notes; no numerical selection derived |

An Einstein-frame interpretation requires the full F(theta)>0, not merely positivity at the reference. K_theta(theta) away from the reference, boson/ghost/scalar curvature traces, varying scalar couplings and higher operators are still uncomputed. Specifying finite inputs makes a conditional model reviewable; it does not make those inputs predictions of the metric bundle.

## 6. What to fix next

1. **Finish the common neutral spectral identification.** Transport the entire cap and boundary problem into the constructed Real domain, with one Hilbert measure, and then address Pfaffian holonomy on the chosen global bundle category.
2. **Compute the varying-background two-point function.** Start from the corrected action and normalized measure; use the off-shell Ward identity S''R+S'R'=0. Prove the continuum subtraction and extract K_theta(theta), the physical residue and pole. Constant-angle C2 control supplies the potential side only.
3. **Match one physical carrier and scalar sector.** Specify the metric-fibre-to-graph reduction and scale range, and decide how the Wilson scalar, elementary bidoublet/flavons and added PQ fields occur in one action. Their present separate constructions cannot be merged by naming them the same field.
4. **Complete the gravitational trace with light fields retained.** Add the boson, ghost, scalar and new heavy-sector operators with their actual curvature endomorphisms. State boundary terms, finite matching conditions and the light/heavy split; then solve the coupled scalar/gravity vacuum.
5. **Make phase protection and flavour predictive.** Supply a UV protection of PQ quality, compute the relevant CP-odd matching/correlators and choose or derive the flavour coefficients. The allowed lower-degree deck invariants must be included.

Within the present graph model, a near-term computational target is a certified finite-band integration of U_GF and its first two angular derivatives, combined with the tails proved here. That can determine a vacuum and curvature in this declared model. It becomes a physical mass prediction only after the residue and scale matching in items 2 and 3. Whole-operator norm-resolvent convergence for the shrinking graph also remains distinct from the response/determinant convergence already proved.

## 7. Verification and file status

The [combined executable](CONTINUED_CONSTRUCTION_VALIDATION_2026-09-07.py) reruns the four new checkers and writes a [source-hashed validation manifest](CONTINUED_CONSTRUCTION_VALIDATION_2026-09-07.json). It expects the angular exact-inequality assertions and six 80-digit reconstruction cases, 21 other-sector checks, 21 phase checks and 15 operator/trace checks. Independent algebraic review also checked the angular extension, gauge compression/error constants, anomaly and quotient arithmetic, physical spin factors and gravitational coefficients.

Finite checks verify transcription and reproducibility. The accompanying derivations establish the continuous bounds. Neither kind of success is relabelled full physical closure. README and the current correction supplement link these results; historical Cards, engines, prior reports and publication PDFs are retained.
