# Registered Wilson-vacuum test of the protected parent module

9 September 2026. The user authorized the next decisive calculation: whether the new protected-junction module selects a stable electroweak-broken Wilson vacuum without a prescribed angular selector. This registration precedes numerical integration, angular scans and parameter searches for the new module. Earlier actions, Cards and results remain unchanged. No Gate 762.

## Fixed action and scope

Use precisely the hard diagonal H gauge weld and uniform short-L/long-R junction source domains in PROTECTED_PARENT_JUNCTION_2026-09-09_DOMAIN.md. Both edges carry H=(SU(4) x Spin(5))/diag Z2; short far is G_s and long far is G. There is no physical junction sigma. Both far fermion polarizations are L on P+ and R on P-. Three common-U(3) families in R=(4,4) are an input.

For this real, parity-even, zero-temperature one-loop calculation on flat noncompact R4, set L0=1, ell_s=1/4 and ell_l=1; take both bulk Dirac masses zero. Set all four positive bulk gauge densities rho_s4,rho_s5,rho_l4,rho_l5 to1 in the invariant forms 2 Tr_SU4,fund and -Tr_SO5,vector (Hermitian equivalent on generators). Set localized gauge kinetic terms to zero. All boundary fermion kinetic lengths are positive fixed inputs. The common junction bridge is real lambda>=0; its phase is irrelevant in this specified Dirac quadratic calculation.

No primitive Wilson potential or fitted angular counterterm is admitted. Integrate the complete gauge/normal/ghost and physical Dirac Gaussian determinants of this module. No old 312-scalar, radion/gravitational or PQ determinant is transplanted: a full successor containing those sectors has not been specified. The result will be the angular vacuum of this fixed-background gauge/fermion module, not a complete coupled vacuum of the original framework or a physical pole prediction.

Use theta in [0,pi], x=sin^2(theta/2), with aligned theta0 and opposite theta pi both gauge enhancement endpoints. Interior points have unbroken colour and electromagnetism. The reference subtraction is V(theta)-V(0) at identical local input values. Comparisons across different input values are comparisons of these separately subtracted angular potentials, not absolute vacuum energies across theories.

## Analytic reductions to verify before interpreting numerical outcomes

For one rotating internal plus/minus pair, define r_e=(tanh(p ell_e)+p k_eF)/(1+p k_eF tanh(p ell_e)), s+=(p k_Js+r_s), s-=(p k_Js+1/r_s), l+=(p k_Jl+1/r_l), l-=(p k_Jl+r_l), and g=lambda^2. The proposed new-domain characteristic ratio is D(x)/D(0), where

    D(x)=(s+ l+ +g)(s- l- +g)+g(s+−s-)(l-−l+)x.

Every far cap is kept in the full characteristic and cancels only in this orientation ratio at fixed inputs. Verify this against an independently assembled full first-order transfer matching matrix. There are eight pairs per family, hence twenty-four identical factors for the parameter classes below; the fermion coefficient is -24/(4 pi^2) integral p^3 log[D(x)/D(0)]. No extra Majorana, spin or Nambu factor.

For the gauge domain, derive its new welded Dirichlet-to-Neumann matrix using the density-weighted projection onto the actual far subalgebras. Verify its ratio equals (1+F_W sin^2 theta)^2(1+F_Z sin^2 theta), with positive factors. For the selected homogeneous densities, the proposed simplification is F_W=1/[2 sinh^2(p(ell_s+ell_l))], F_Z=(8/5)F_W. The complete paired gauge/normal/ghost relative weight is +3/(16 pi^2) integral p^3 log of this ratio. The constant h0−h1=8 contribution cancels in the angular ratio; no physical sigma is added.

Prove and retain the preliminary common-far sign result: if all short-far and long-far kinetic lengths are equal, the fermion D(x) slope is nonnegative at every p. With a nonzero bridge this makes theta pi the strict global minimum after the nonnegative gauge angular contribution is included. This statement is for that entire parameter slice, not the general twelve-coordinate boundary class. The lambda0 case has angle-independent fermions and degenerate gauge endpoint minima.

## Frozen numerical families

1. Common baseline: set every junction and far kinetic length to kappa in {.1,1}, and lambda in {0,.1,.25,.5,1,2,4}. These fourteen cases verify the analytic endpoint conclusion and its local curvatures.
2. Remote contrast: set both junction kinetics to eta in {.1,1}; set both short-far kinetics to a in {.1,1}; set all six long-far kinetics to b in {.01,.03,.1,.3,1,3,10,30}; and lambda in {.1,.25,.5,1,2,4}. These 192 prescribed cases preserve all family and within-endpoint ties while allowing the two physical far ends to differ. They are an existence exploration, not an observed-angle fit or a restriction implied by H.
3. Deterministic transition refinement: for each fixed (eta,a,lambda), bracket any sign changes of either endpoint x-slope as b runs through the listed values. Refine each bracket in log b. Sort the resulting thresholds together with the range endpoints, test the geometric midpoint of each interval in which both angular endpoints are unstable, and include those midpoint cases in the angular search. Record every attempted bracket and candidate; do not silently discard failed or symmetric cases.

For each case evaluate an endpoint-inclusive angular mesh and find stationary points by bracketing the analytic first derivative. The x mesh combines 257 equally spaced points with 10^-j and 1-10^-j for j=2,...,10, to resolve possible minima near enhancement. Classify each stationary point with the analytic second derivative and compare its energy with both endpoints and every other detected stationary point. Report a numerical lowest point as numerical unless separately certified. Endpoints need the finite theta-curvature limits, not a divergent x second derivative at massless enhancement.

If stable interior candidates occur, choose the one with the largest energy separation below the lower endpoint among the prescribed/refined cases, with lexicographic input order to resolve numerical ties. Recheck that candidate with doubled quadrature order, independent adaptive quadrature, multiprecision determinant anchors and a denser angular mesh. Give a small nearby-input check (b times .99 and1.01) of its persistence, registered here rather than selected after seeing a preferred angle. This stability check is not an empirical fit or proof over the full action class.

## Numerical controls and error accounting

Use full-tower transfer/Schur determinants, with no KK truncation. Integrate p in [10^-6,32] with Gauss-Legendre panels [10^-6,.01,.05,.2,.5,1,2,4,8,16,32], comparing orders64 and128. Use log1p and reflection expressions to avoid subtracting nearly equal large-p determinants. Bound the omitted UV energy using the two-collar exponential estimates; bound the IR energy using the logarithmic chiral-endpoint estimates. Treat endpoint curvature omissions separately using their actual small-p leading coefficients. Floating arithmetic and node errors are not directed interval enclosures.

Verify scalar fermion factors against the independent full physical matching matrix at p in {.07,.7,2.3}, theta in {.4,1.1,2.5}, and representative common/contrast inputs chosen before integration: (eta,a,b,lambda)=(.1,.1,.1,1),(.1,.1,1,1),(1,1,.1,.5). Verify the full gauge matrix ratio at the same p/theta nodes. Use multiprecision anchors including an infrared and an ultraviolet point. Preserve all source and input hashes.

The vacuum classification must distinguish a local scalar curvature, an energy comparison over the one-angle physical orbit, positivity of the remaining paired free gauge/fermion operators, and stability of omitted scalar/radion/PQ sectors. A positive angular curvature is not a radiatively corrected physical Higgs pole. At an interior stationary point there is one physical scalar direction and three gauge directions; at an endpoint there are four real Higgs directions whose equal curvature follows from the actual doublet representation under the stated smoothness premise.

---

New outputs use PROTECTED_PARENT_VACUUM_2026-09-09. This registration remains frozen. No numerical outcome is assumed.
