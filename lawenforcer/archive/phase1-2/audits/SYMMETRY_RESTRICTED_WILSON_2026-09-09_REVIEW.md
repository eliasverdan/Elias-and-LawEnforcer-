# Independent review of the restricted Wilson and residual-spectrum tests

9 September 2026. Read-only audit of the new scientific inputs, code and recorded results; this review is the only artifact written by the reviewer. No historical action, Card, source, registration or result was changed. This is an independent analytic/code review with selected transcription controls, not a second directed numerical certification.

**Disposition: no blocking error found within the recorded diagnostic scope.** The work establishes a restrictive but unrealistic family-symmetric branch, exact angular determinant reductions, an unsuccessful registered interior-vacuum search, and an explicit residual spectral freedom at the same locally stable endpoint. It establishes neither a global minimum theorem nor a realistic or fully quantum pole prediction.

Reviewed files:

- [main report](SYMMETRY_RESTRICTED_WILSON_2026-09-09.md), read after its first complete draft
- [symmetry audit](SYMMETRY_RESTRICTED_WILSON_2026-09-09_SYMMETRY.md)
- [original registration](SYMMETRY_RESTRICTED_WILSON_2026-09-09_REGISTRATION.md), [checker](SYMMETRY_RESTRICTED_WILSON_2026-09-09_CHECKS.py), [result](SYMMETRY_RESTRICTED_WILSON_2026-09-09_RESULT.json)
- [residual registration](SYMMETRY_RESTRICTED_WILSON_2026-09-09_RESIDUAL_REGISTRATION.md), [checker](SYMMETRY_RESTRICTED_WILSON_2026-09-09_RESIDUAL_CHECKS.py), [result](SYMMETRY_RESTRICTED_WILSON_2026-09-09_RESIDUAL_RESULT.json)

Both result source hashes match the current checker files, and every protected input hash in both manifests matches its current file. The original result records fifteen passed checks; the residual result records eleven. These counts include preservation controls, not exclusively mathematical/numerical validations.

## 1. Symmetry and input accounting

The common family symmetry gives the thirty-real-dimensional invariant boundary **background-data** subspace, not thirty surviving scalar fields. All 312 coefficient fluctuations can retain fixed positive masses through invariant local Frobenius potentials. The unbroken body has no family Goldstones. Separate positive kinetic singlets and complex Dirac bridge singlets remain independent. Common kinetic values, zero bulk masses and equal bridge values are explicitly declared slice choices.

The correct physical all-left sterile representation is diag(U*,U). Its invariant kinetic is block diagonal and its symmetric mass has only the cross Dirac block. Consequently the neutral reduction is a Dirac pairing; it is not an independently duplicated charged spectrum plus a second Majorana copy.

The original matter multiplicity is

    3 families x (charged lepton 1 + neutral Dirac 1
                  + up colours 3 + down colours 3) = 24.

The physical controls correctly compare the three-family charged logdet with three scalar factors, and the all-left neutral characteristic with six scalar factors. The neutral Gaussian coefficient is half the charged characteristic coefficient, restoring exactly the same three physical Dirac family contributions.

For the residual comparison, the up sector has nine scalar Dirac contributions with bridge pair (1,lambda_u). The remaining charged lepton, neutral Dirac and down sectors have fifteen contributions with pair (1,1). The coefficient 15+9 therefore preserves the full field inventory. It does not change lambda_q or the neutral bridge when varying lambda_u.

## 2. Gauge angular reduction is an exact Schur identity

Integrating the fourteen far endpoint variables of the full real electroweak matrix leaves a theta-independent far determinant and the near matrix

    K_theta = K_0 + d(p) sin^2(theta) V V^T,
    K_0 = B + diag(rho_s p tanh(p/4), p tanh(p) I_7),
    d(p) = p/[sinh(p) cosh(p)] > 0.                           (1)

In zero-based allowed fourteen-dimensional coordinates, V[7:10]=I_3/sqrt(2) and V[10:13]=-I_3/sqrt(2). The Wilson rotation mixes exactly these three long Spin(4) directions with the Dirichlet coset. Electric-charge invariance gives

    d V^T K_0^(-1) V = diag(a_C,a_C,a_N),    a_C,a_N>0.

Thus the full gauge determinant ratio is

    (1+a_C sin^2(theta))^2 (1+a_N sin^2(theta)).                 (2)

The checker uses the positive solve (1), with the stable exponential form d=4p exp(-2p)/(1-exp(-4p)). It does not extract high-momentum coefficients by subtracting nearly equal determinants. The full real Gaussian weight 3/(16 pi^2) is correct for the p^3 integral. The first two factors represent the real charged pair; the last is the neutral angular factor.

Before the final review, the reviewer independently compared (2) with the full determinant at p in {.15,.8,2.5} and theta in {.3,1.1,2.3}. Maximum charged/full logarithmic discrepancies were respectively 3.12e-15 and 1.60e-14. Direct coefficient solves also agreed with endpoint extraction; its largest absolute discrepancy was 6.47e-12 at p=.15, where the endpoint subtraction is less well conditioned. The production checker adds its own five-momentum controls and independent unreduced energy integrals.

The gauge energy is strictly increasing and concave in y=sin^2(theta). Its endpoints are minima and pi/2 is a maximum. These exact gauge facts do not determine the minima after adding matter.

## 3. Matter reflection factors and the mixed residual formula

For p>0 and positive kappa, the two real reflection factors in each v have magnitude below one. Therefore |v|<exp(-2p), and the convex interpolation of endpoint factors remains strictly positive. The original scalar logdet, its x=sin^2(theta/2) derivatives and its Gaussian coefficient are consistent.

For distinct bridge channels the residual code uses

    A=(1-v_1)(1-v_2), B=(1+v_1)(1+v_2),
    F=(1-x)A+xB,
    d_x log F=2(v_1+v_2)/F.                                 (3)

This correctly reduces to the original equal-bridge factor and derivative. The reviewer additionally tested the **unequal** formula against the independent full physical charged source determinant, without importing either new top-level checker. The comparisons used lambda_u in {.75,1,1.25} and (p,theta) in {(.07,.4),(.7,1.1),(2.3,2.5)}. The maximum discrepancy between the three-family physical logdet and three copies of (3) was 2.67e-15. This control goes beyond merely checking recovery at lambda_u=1.

The original universal energy tails follow from |v|<=exp(-2p). In particular |log(F_theta/F_0)| is bounded by 2 log(coth p), then by 2 log(2/p) in the omitted infrared interval. The displayed matter IR and UV energy bounds are consistent with the multiplicity twenty-four. They do not bound the floating error inside the integration band. Derivative controls are likewise numerical diagnostics rather than directed enclosures.

## 4. Timelike characteristic and first positive pole ordering

The residual checker uses the real timelike transfer with zero bulk mass, so its trigonometric propagation is separate from the Euclidean determinant code. It retains the physical short left/right polarizations, full long spinor rotation, far kinetic rows, junction kinetic terms and both bridges in the twenty-four-source matrix. At theta=pi, and before a cap denominator vanishes, eliminating the caps gives two scalar bridge channels, each with reduced determinant proportional to

    a_(1/4)(m) a_1(m) - lambda^2,
    a_L(m)=z+(z+t)/(1-zt), z=kappa m, t=tan(mL).              (4)

For kappa=.1 the first long cap is the unique zero of 1-kappa m tan(m) below pi/2, approximately 1.42887001121408. The short cap occurs later. All cap eliminations used to obtain (4) are therefore nonsingular on the open interval from zero to that first long cap.

On that interval,

    a'_L(m) = kappa
       + [kappa(1+t^2) + L sec^2(mL)(1+z^2)]/(1-zt)^2 > 0.   (5)

Both responses start at zero; a_1 diverges positively at the first long cap while a_(1/4) remains finite and positive. Their product therefore increases continuously from zero to infinity. Each lambda>0 has exactly one root of (4) before that cap, and no earlier positive root. Since the full characteristic reduces to the two channel factors with nonvanishing cap multipliers there, its first positive pole is the smaller of the two channel roots. This supplies the ordering argument that a singular-value check at a candidate root alone would not provide.

The recorded channel roots at lambda=.75,1,1.25 are approximately .849569902202, 1.011353388296 and 1.122421919548. The full timelike matrix has relative minimum singular values at most 5.87e-17 at these roots. Three small singular values occur for a single channel and six at the coincident lambda_u=1 root, consistent with exact family triplicity plus accidental two-channel degeneracy. The eighty-digit root calculation is not a directed enclosure.

Thus the first up-sector pole is min(m(1),m(lambda_u)); it is not always the root from the changed right channel. The reported first up/electron ratios .840032684948, 1 and 1 correctly retain that ordering. The lepton sector has two coincident channels, hence multiplicity six; the up sector has multiplicity six only at lambda_u=1 and otherwise three. These states are not a realistic three-family charged spectrum. No unwanted additional channel has been discarded or relabelled.

## 5. Vacuum interpretation and limits

All twenty prescribed original parameter points returned no sampled interior minimum. This means the registered seventeen-angle search found no interior minimum to refine. It does not prove their absence between samples, throughout either continuous kinetic slice, or in the full thirty-parameter symmetry family.

At kappa=.1, the common-lambda endpoint energies cross numerically at lambda approximately .711450811630. The pi/2 energy there is approximately .0371155158366 above the endpoints. This is evidence of competing endpoints and an intermediate barrier at that sampled angle. The recorded local endpoint-curvature sign changes are distinct from this energy crossing. None of these calculations is labelled a global phase-boundary certificate, correctly.

In the residual comparison, pi remains the lowest of the seventeen samples, and its computed angular curvatures are approximately .146924180314, .159137011279 and .168097447710. Equation (1) gives K_pi=K_0: pi is an electroweak enhancement endpoint, not the desired generic electroweak-broken phase. The four physical Wilson tangent modes at enhancement transform as a complex Higgs doublet, so a gauge-invariant quadratic potential has one common scalar Hessian coefficient there. Positive ray curvature supports local static Wilson stability in the retained invariant Gaussian construction. This remains conditional on that construction and the explicitly positive transverse coefficient/radion/PQ gaps; it is not a proof of the full interacting quantum vacuum.

The physical comparison is consequently well scoped: the same symmetry class and same locally stable unbroken Wilson endpoint allow a changed first positive charged spectral ratio. The equality of that ratio at the common-bridge point is an additional input choice, not something forced by symmetry plus this vacuum condition. A shifted scalar background, higher loops, matching, physical residues and full currents would be required for a quantum pole or scattering prediction. The current evidence does not exclude every possible relation among other observables in every more restricted completion.

## 6. Required language for reporting

Retain the distinctions already present in the registrations/results: exact characteristic and symmetry identities; analytic omitted-energy bounds; finite-band floating diagnostics; local static stability; lowest registered sample; classical graph poles; and absence of realistic flavour. No empirical fit or Gate 762 promotion is supported. With those distinctions, the result is a substantive negative restriction test and a concrete demonstration of the remaining input freedom.

The complete main-report draft was checked after this review was written. It retains these scope distinctions, the first-pole channel ordering, the accidental multiplicities and the explicit failure to establish the desired realistic observable relation. No blocking scope correction was identified.
