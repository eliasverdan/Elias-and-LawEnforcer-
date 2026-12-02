# Gravity and radius stationarity in the conditional product spectral benchmark

10 September 2026. This is a new conditional model calculation. It does not derive a compact positive internal space, a physical scalar, or a Lorentzian action from the original indefinite metric fibre. No historical source is changed.

**Result:** for the ordinary positive heat spectral action on the specified product, no finite constant radius is stationary. This follows exactly from differentiating the full Euclidean trace at fixed external metric. Including the induced Einstein coefficient confirms that examining the Jordan-frame potential alone would have been insufficient: in the two-external-derivative action the Einstein-frame potential is proportional to the inverse internal heat trace. Its radius derivative is still nonzero, with the opposite sign. The exact trace proof does not depend on that derivative expansion.

## 1. The model and what is varied

Let X be a closed positive four-dimensional spin manifold and K be the unit round S3, rescaled to radius R>0. Let D_X and D_K be the untwisted self-adjoint Dirac operators. A finite-dimensional graded Hermitian space has grading gamma_F, a self-adjoint matrix Phi, and

    gamma_F^2=1, {gamma_F,Phi}=0.

Hold the cutoff Lambda>0 fixed. Supply the internal operator

    Q(R,Phi)=R^-1 D_K tensor gamma_F + 1 tensor Phi,
    Q^2=R^-2 D_K^2 tensor 1 + 1 tensor Phi^2,

and the product operator

    D=D_X tensor 1 + gamma_5 tensor Q,
    D^2=D_X^2 tensor 1 + 1 tensor Q^2

for constant R and Phi. Radius, external metric and any permitted scalar components are independent fields for the constant-field stationarity test. Their varying-field kinetic terms need a further physical realization. A necessary constant-field equation can nevertheless be tested without knowing those kinetic terms.

The action is the ordinary, unnormalized trace

    S_E=Tr exp(-D^2/Lambda^2).

There is no subtraction, supertrace, R-dependent normalization, independently added local potential, or independently added gravity term in this definition. Overall positive constant multiplicity only rescales the equations. This is a classical spectral-action postulate, not the one-loop logarithmic determinant of physical fluctuations.

The positive compact X is an exact mathematical setting for the trace. A physical Lorentzian theory additionally needs continuation or an independently justified Lorentzian prescription. The argument below should not be transferred to an unspecified indefinite operator.

## 2. Exact internal trace

The round-S3 Dirac eigenvalues are plus/minus (n+3/2), each with multiplicity (n+1)(n+2), n=0,1,... . This spectrum and its spectral-action summation are reviewed in [Chamseddine and Connes, The Uncanny Precision of the Spectral Action](https://arxiv.org/abs/0812.0165). Set x=Lambda R and define

    H_K(x)=2 sum_(n>=0) (n+1)(n+2)
                     exp[-(n+3/2)^2/x^2],
    h(Phi)=tr_F exp(-Phi^2/Lambda^2),
    H(R,Phi)=H_K(Lambda R) h(Phi).

Every factor is positive. On each compact positive R interval, the spectral series and its differentiated series converge uniformly. Hence

    dH_K/dR = 4/(Lambda^2 R^3)
                sum_(n>=0) (n+1)(n+2)(n+3/2)^2
                exp[-(n+3/2)^2/(Lambda R)^2] > 0.       (1)

This statement holds for every finite R>0; it is not a large-radius approximation. H_K approaches zero as R approaches zero, and diverges proportionally to R^3 as R grows without bound.

## 3. Exact absence of a product saddle

For constant R,Phi, exact factorization gives

    S_E[g,R,Phi]=K_X(g;Lambda^-2) H_K(Lambda R) h(Phi),
    K_X=Tr_X exp(-D_X^2/Lambda^2)>0.

At fixed external metric and Phi,

    partial_R S_E = K_X h partial_R H_K > 0.            (2)

Joint stationarity requires each allowed partial variation to vanish, including the variation in (2). Therefore there is no finite constant-radius stationary point anywhere in this product family, regardless of whether the external metric equation has been solved. Replacing the external metric by a field-dependent Einstein-frame representative cannot turn a noncritical point into a critical one when the field transformation is invertible.

The conclusion extends to a smooth nonincreasing spectral profile f whenever its trace and differentiated trace exist. After simultaneous diagonalization of the commuting squares, an eigenvalue of D^2 is

    p_(j,n,a)=lambda_X,j^2 + lambda_K,n^2/R^2 + phi_a^2.

Consequently

    partial_R Tr f(D^2/Lambda^2)
      =sum_(j,n,a) f'(p_(j,n,a)/Lambda^2)
                    [-2 lambda_K,n^2/(Lambda^2 R^3)] >= 0.   (3)

It is strictly positive for the heat profile, and more generally if any nonzero internal mode has strictly decreasing active weight. Profiles with plateaus can have non-strict intervals; equation (3) then gives monotonicity, not a strict universal exclusion. No differentiability claim is made at sharp spectral steps without a separate treatment.

Equation (2) is an exact theorem for the supplied positive Euclidean model. It is not a dynamical time-evolution statement and does not determine which endpoint a Lorentzian cosmology would approach. It also does not exclude other actions, non-product backgrounds, R-dependent scalar/connection data constrained by another principle, signed traces, or additional physical terms.

## 4. Induced Einstein coefficient from the same trace

To make the gravitational issue explicit, retain all internal eigenvalues and all constant Phi dependence but expand to two external derivatives. For the ordinary spacetime Dirac square, in the convention P=-(nabla^2+E), E=-R4/4. Thus E+R4/6=-R4/12. The local heat formulas are [Vassilevich, equations 4.26–4.27](https://arxiv.org/html/hep-th/0306138v3).

For four complex Dirac spinor components, write

    C=4/(4 pi)^2=1/(4 pi^2).

Then

    S_E = integral_X sqrt(g) C Lambda^4 H(R,Phi)
               [1 - R4/(12 Lambda^2) + O(external derivatives^4)],

on constant internal backgrounds. The continuation with Lorentzian convention

    S_J=integral sqrt(-g) [F(R,Phi) R4/2 - V_J(R,Phi)
                          - (1/2) K_AB partial q^A partial q^B + ...]

has

    V_J=C Lambda^4 H,
    F=C Lambda^2 H/6 > 0,
    V_J/F=6 Lambda^2.                                  (4)

No expansion in 1/(Lambda R) or Phi/Lambda was used in (4). The approximation is in external curvature and spacetime derivatives only. K_AB and the higher derivative terms are not determined by the constant-background factorization alone; the full operator on varying fields must specify them.

The internal curvature has already entered H_K through the exact Dirac spectrum. It must not be added again as a separate approximate internal-curvature potential while retaining this exact trace.

## 5. The correct constant-field equations

For any two-derivative scalar-tensor action in the above convention, a maximally symmetric constant-field background obeys

    F R4 = 4 V_J,
    partial_A V_J = (R4/2) partial_A F.

Combining these equations gives the frame-independent necessary condition

    partial_A V_J - (2 V_J/F) partial_A F=0,

equivalently

    partial_A(V_J/F^2)=0.                              (5)

This is why monotonicity of V_J by itself would not establish a physical result in a theory whose Planck coefficient varies with the same fields.

Let the constant positive reference M_P define the Einstein frame by g_E=(F/M_P^2)g_J. It is a frame normalization, not an added matching datum. Equation (4) yields

    V_E=M_P^4 V_J/F^2
       =36 M_P^4/[C H(R,Phi)].                         (6)

Therefore

    partial_R V_E=-36 M_P^4 partial_R H/(C H^2)<0.      (7)

There is no finite radius critical point in this truncated scalar-tensor action either. The sign in (7) is opposite to partial_R V_J, illustrating the need to include gravity.

The contradiction can also be read directly from the two equations. The metric equation alone would require R4=24 Lambda^2, whereas the radius equation, because partial_R H is nonzero, requires R4=12 Lambda^2. They cannot hold simultaneously.

**Curvature control:** either displayed curvature is of order the cutoff squared, outside the small-external-curvature regime of a two-derivative expansion. These equations cannot be used to predict a physical high-curvature vacuum or to exclude a general Lorentzian completion. The exact positive Euclidean proof in section 3 is independent of this truncation and remains valid in its stated category.

Under the same frame change, the two-derivative scalar kinetic matrix becomes

    K_E,AB=(M_P^2/F) K_J,AB
            +(3 M_P^2/(2 F^2)) partial_A F partial_B F.

The second term is positive semidefinite, but this does not prove positivity of the complete kinetic matrix. No healthy propagating radion or scalar mass is certified without the remaining calculation. A missing stationary point does not require that calculation to diagnose the present constant-field failure.

## 6. Scalar radial direction

If scaling Phi->s Phi is an allowed field variation, then

    dh(s Phi)/ds=-(2s/Lambda^2)
                     tr[Phi^2 exp(-s^2 Phi^2/Lambda^2)]<0

for s>0 and nonzero Phi. In the two-derivative Einstein frame, V_E increases along this direction; it is minimized at Phi=0 if that point lies in the allowed field space. In a Taylor expansion,

    h(Phi)=N_F - tr(Phi^2)/Lambda^2 + O(Phi^4),
    1/h(Phi)=1/N_F + tr(Phi^2)/(N_F^2 Lambda^2) + O(Phi^4).

Thus the negative quadratic in the Jordan heat potential alone does not establish spontaneous breaking once the correlated Einstein coefficient is varied. This observation is conditional on the scalar variation being allowed: an affine constrained finite-operator space with fixed entries requires its actual tangent directions. The independent radius obstruction does not require allowing Phi to vanish.

This conclusion concerns stationarity of the supplied classical spectral action. Physical fermion determinants, quantum matching, gauge condensates and other vacuum contributions have not been included.

## 7. What additional gravitational matching can change

For clarity, first add only field-independent four-dimensional constants

    F_total=F0+bH, V_total=V0+aH,
    a=C Lambda^4>0, b=C Lambda^2/6>0.

The two-derivative Einstein potential becomes

    V_E=M_P^4 (V0+aH)/(F0+bH)^2,
    dV_E/dH=M_P^4 [aF0-abH-2bV0]/(F0+bH)^3.

A formal finite H critical point is

    H*=F0/b - 2V0/a,

provided H*>0 and F_total(H*)>0. At such a point,

    d^2 V_E/dH^2=-M_P^4 ab/[F_total(H*)]^3<0.

It is a maximum along the H direction, not a stable minimum if that direction has positive physical kinetic norm. Its radius equation still requires R4=12 Lambda^2, so this apparent critical point is outside the controlled external-derivative regime.

More strongly, adding field-independent four-dimensional Einstein or cosmological terms to the **exact** heat action does not alter (2): at fixed external metric those terms have zero radius derivative. They therefore cannot create an exact finite-radius product saddle. The formal truncated critical point above is not evidence of an exact rescue.

Different kinds of matching can change the conclusion. A higher-dimensional cosmological term reduces with an R-dependent internal volume; a higher-dimensional Einstein term also contains internal curvature. Localized terms, physical Casimir/log determinants, curvature-dependent scalar couplings, fluxes, a cutoff promoted to a field, or other radius-dependent contributions can modify the radius equation. They must be specified and justified as new physical input or derived from a completed theory. An R-dependent normalization such as dividing the trace by internal volume also changes the action and invalidates the ordinary-trace proof; it is not a harmless convention once R is varied.

## 8. Why an internal heat truncation can mislead

For large x the round-S3 trace has the two leading terms

    H_K,asym(x)=sqrt(pi) (x^3/2 - x/4),

with its exact remaining spectral terms. The polynomial has an apparent stationary point x=1/sqrt(6), where its value is negative. The exact trace is positive and has strictly positive derivative by (1). That stationary point is therefore an artifact of applying a large-x expression outside its regime.

The exact internal trace and the external derivative expansion solve different problems. Keeping the former exact prevents this internal artifact; it does not by itself control external curvatures of order Lambda^2.

## 9. Scope and next implication

This benchmark has a concrete calculable action and a decisive negative result: its ordinary monotone positive spectral trace does not select a finite constant internal radius. The result survives the correct treatment of its induced Einstein term. No scalar/gauge spectrum about a dynamically selected finite-radius vacuum follows from this action alone.

The remaining constructive question is which independently justified additional contribution or operator structure changes this monotonicity while preserving a healthy physical reduction. Choosing such a contribution to obtain a desired radius would supply a model, but would not derive that radius from the metric-bundle premises. The corrected intrinsic metric-fibre curvature is not part of this positive round-S3 benchmark and has not been silently substituted for its curvature.
