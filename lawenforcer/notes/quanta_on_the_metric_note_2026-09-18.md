# Quanta on the metric — 2026-09-18

Non-canonical; no gate. The identification Y' = normalized observer shear is a hypothesis. The finite geometry supplies a sphere and an algebra, not this map. A local spatial orthonormal triad (including its transport prescription) is required to turn shear into five scalar components; (n,u) alone leaves a local SO(2) freedom. Ordinary derivatives of these components are frame dependent. All results below are conditional on the stated trivialization; no gauge connection is derived.

Units: use the oriented round-sphere form Ω evaluated as det[y,∂0y,∂1y,∂2y,∂3y]. Its total integral is 8π²/3. The earlier normalized finite trace gives half this form. A constant conversion factor into the volume quantum is absorbed here; no Planck-volume normalization is derived. On a Lorentzian patch use sqrt(|det g|), not sqrt(det g). This is a classical constraint ansatz, not a Lorentzian spectral action.

## FROZEN BLOCK — Stage A

A1 (PASS/FAIL, expected PASS with qualification): in a symmetry-adapted homogeneous triad the nonzero comoving shear depends only on time, so rank(dY') ≤ 1 and its four-form is zero for Kasner and Bianchi I/IX. Exact FRW has zero shear and the normalized map is undefined, not a defined constant map. No regular homogeneous extension can supply a nonzero pullback. Script quanta_shear_A.py: exact symbolic determinant zero.
A2 (PASS/FAIL, expected PASS; kill criterion): local existence is allowed by varying both the metric and its comoving congruence, rather than prescribing a congruence on a fixed Minkowski metric. On |r|<1, |t|<π/2 set
y=(sqrt(1-|r|²) sin t, r1,r2,r3,sqrt(1-|r|²) cos t).
Use the five orthonormal traceless spatial matrices B_A of the existing framed basis and S=Σ y_A B_A. Solve E_dot=-ε S E, E(0,r)=I, g=dt²-(EᵀE)_ij dx^i dx^j, n=∂t. This gives det E=1, unit timelike geodesic n, and shear components εy. PASS iff symbolic y²=1 and pullback determinant=1, numerical shear direction error and |Jacobian/sqrt(|g|)-1| < 1e-7, and positive spatial metric at all sample points. Failure to establish a local construction stops the dependent stages.
A3 (INFORMATIVE): a nowhere-vanishing one-map Jacobian on closed connected oriented X makes X a cover of S⁴ and hence diffeomorphic to S⁴. The compact Riemannian theorem must not be misread as providing a compact Lorentzian spacetime with an everywhere timelike n: S⁴ has nonzero Euler characteristic. With two independent maps the authors' spin-manifold theorem is broader; it does not establish existence for prescribed shear maps.
A4 (INFORMATIVE): local frame dependence and absence of a canonical shear map are limitations, not silently removed inputs.

(Results follow below; nothing above this line was edited after the run.)



## Stage A results

A1 PASS with the frozen qualification. In an invariant orthonormal triad, spatial homogeneity makes the shear components functions of time only. Thus three spatial columns of dY' vanish and the four-Jacobian is exactly zero (quanta_shear_A.py, printed A1 determinant 0). Bianchi IX uses its invariant, generally non-coordinate coframe; using a spatially rotating arbitrary triad would change the map and is excluded by this qualification. Kasner has a constant normalized shear wherever nonzero; FRW has no normalized shear at all.

A2 PASS. quanta_shear_A.py proves y·y−1=0 and det[y,dy]=1 symbolically. The ODE has a unique smooth local solution depending smoothly on r. Since tr S=0, d log det E/dt=0. Since E is invertible, h=EᵀE is positive and det h=1. With n=∂t, n·n=1, a=0, vorticity=0, theta=0; in its orthonormal coframe σ=−E^−T (∂t h/2) E^−1=εS. This proves local existence analytically. The four numerical samples independently reconstruct σ from h and its derivative: maximum direction error 3.656606164041786e−16, volume-constraint error 8.881784197001252e−16, minimum spatial eigenvalue 0.9392857257954154. Evidence: quanta_shear_A_run2_output.txt, quanta_shear_A_numbers.json and saved ODE paths. This constructs a metric and congruence together; it is not a solution of Einstein's equations.

A3 INFORMATIVE. The nonzero Jacobian makes a smooth map a local diffeomorphism. A map from closed compact connected X is proper, hence a covering onto S⁴; S⁴ is simply connected. A connected component therefore has degree one, not an arbitrary connected multi-cover. On a noncompact patch none of this yields a volume gap. A global unit timelike field on S⁴ is impossible (Euler characteristic 2); the compact result belongs to the Riemannian theorem, not our Lorentzian local construction. These are analytic/topological statements, not conclusions of random sampling.

A4 INFORMATIVE. A space-dependent rotation of the triad changes ordinary derivatives of its five shear components. The identification remains a hypothesis conditional on a frame prescription. The original geometry does not remove that ambiguity.

Run issue: the first attempt failed before computation because the bundled Python lacked SymPy (and, on inspection, SciPy). Local dependencies were installed under scripts/_deps. No prediction or mathematical code was changed for the successful rerun. Original failed output retained as quanta_shear_A_output.txt. The active runtime differs from the handoff's old runtime; versions are recorded by Stage B.

## Source check before Stage B

The requested ar5iv endpoints were unavailable. The matching primary arXiv HTML was read and saved in results/source_texts/.

- [Geometry and the Quantum: Basics, arXiv:1411.0977](https://arxiv.org/html/1411.0977): equation (3) defines the two-sided relation; Section 3.3, Lemma 5, equation (24) must be checked against the saved text for its exact tag; the four-dimensional decomposition is the half-sum of the two one-sided traces. Theorems 1, 6 and 12 give the one-map obstruction, volume quantization and existence for compact oriented spin four-manifolds at integer volume at least five in normalized units. Section 5 gives a tentative particle picture; this paper defers physical applications. It does not supply the claimed mimetic shear theory.
- [Quanta of Geometry, arXiv:1409.2471](https://arxiv.org/html/1409.2471): equations (11)–(13) use independent sphere maps in a Euclidean constrained Einstein action and obtain a cosmological integration constant. Equations (14)–(15) decompactify to a Lorentzian construction. The extra unit-gradient condition (16), imposed by the separate multiplier term (20), is the mimetic ingredient associated there with spatial volume quantization. Dust is not inferred from the four-volume constraint alone.
- [Mimetic Dark Matter, arXiv:1308.5410](https://arxiv.org/html/1308.5410): equation (1) defines the auxiliary-metric construction; equations (6)–(8) give its metric equation, conserved scalar current and unit-gradient constraint. Equations (11)–(13) identify the additional stress as pressureless potential-flow dust. Our n is not assumed to be the gradient of that scalar, and our normalized shear is not their scalar.

## FROZEN BLOCK — Stage B

The map Y'=σ/|σ| remains a hypothesis, evaluated in a specified local frame. No conclusion about dark matter is assumed.

B1 (PASS/FAIL, expected PASS): for a smooth nonzero shear, the variation of the pullback density is a total divergence δJ=∂μ(C_I^μ δU^I), with U local equal-volume target coordinates. The Euler source for U is W_I=−C_I^μ∂μλ. For composite U=f(g,n,∂g,∂n;frame), the field equations contain the formal adjoints D_g f* W and D_n f* W. quanta_shear_B.py must verify the cofactor identity, an explicit Piola identity and the higher-derivative chain rule with exact zero residuals.
B2 (PASS/FAIL, expected PASS): the generic constraint stress is neither dust nor pure cosmological-constant type. At the origin of the Stage A near-Minkowski FRW perturbation (a=1, ε>0), λ=t²/2 has λ=∂λ=0 but ∂t²λ=1. Its tracefree spatial stress is B0/ε, where B0 has entries (12),(21)=1/√2. PASS iff nonzero anisotropic stress and opposite null contractions are obtained symbolically. This is evaluation of the functional on a constraint-satisfying background, not an Einstein solution.
B3 (PASS/FAIL, expected PASS): a constant λ kills every composite-map source W, and with the norm multiplier zero the stress is proportional to g with null contraction exactly zero. Thus the specified kill criterion (NEC violation for every choice) is not triggered. This does not prove stability or existence of a full on-shell cosmology.
B4 (INFORMATIVE, expected negative): the independent-map inference dλ=0 does not follow after substituting shear. The composite observer equation is a differential adjoint equation, not W=0. A constant-λ branch remains possible but a cosmological integration constant is not established in general.
B5 (INFORMATIVE): fixed normalized background congruence and dynamical unit timelike n are compared explicitly. FRW itself is outside the normalized-shear domain. Small anisotropy can satisfy the constraint for every ε>0 but has a singular ε→0 limit; the stress need not have a regular FRW perturbation expansion.
Proceed to C only if B1–B3 pass. The criterion tests inevitable NEC violation, not an overall validation of this effective theory.

(Results follow below; nothing above this line was edited after the run.)



## Stage B results and full variational derivation

B1 PASS. quanta_shear_B.py prints exact zero for the general cofactor identity, all four non-affine Piola residuals, the higher-derivative Euler/adjoint chain-rule residual and the derivative of normalized shear. Symbolic intermediate expressions are saved in quanta_shear_B_symbolic.txt. Runtime: Python 3.12.14, NumPy 2.5.3, SciPy 1.18.1, SymPy 1.14.0 (printed by the same script).

Source-tag correction (after freezing, not a changed prediction): the half-sum in Section 3.3 of arXiv:1411.0977 is the unnumbered display in Lemma 5, not equation (24). Equations (3) and (15) state the two-sided condition; equation (24) belongs to the preceding two-dimensional calculation. The saved HTML and checked arXiv display establish this.

### Fields, frame convention and action

Use signature (+---), v=sqrt(|det g|), n·n=1, h_mu_nu=g_mu_nu−n_mu n_nu, theta=∇_mu n^mu, and
σ_mu_nu=h_mu^alpha h_nu^beta ∇_(alpha n_beta)−(theta/3)h_mu_nu.
Choose a smooth local oriented spatial orthonormal triad e_a. Write s_A=B_A^{ab}σ(e_a,e_b), r=(Σs_A²)^(1/2)>0, y_A=s_A/r. The triad is part of the ansatz: for metric variations fix a reference triad and use a specified smooth algebraic orthonormalization and projection into n-perp. On the exhibited background choose that reference to reproduce Stage A's coframe. The derivation is valid for any such local first-jet prescription, with its derivatives included in Df; changing the prescription changes the theory. No independent gauge field is inferred.

In a local equal-volume chart U^I on S⁴, Ω=dU^0∧...∧dU^3. Thus U=f(g,n,∂g,∂n;reference frame). Define
J=det(∂_mu U^I), C_I^mu=∂J/∂(∂_mu U^I),
and S=S_EH+S_c, S_EH=(1/(2κ))∫v R d⁴x, S_c=∫λ(J−v)d⁴x.
Boundary terms vanish for compactly supported variations or fixed appropriate boundary data. A physical volume conversion constant can multiply J throughout. It has been set to one and is not determined here.

For a general target chart with Ω=ω(U)d⁴U the same formula uses C_I^mu=ω cof(DU)_I^mu; the ω-derivative cancels in the Euler equation. Equal-volume coordinates make that cancellation explicit.

The exact variation is
δS_c=∫[W_I δU^I+(λv/2)g_mu_nu δg^mu_nu+(J−v)δλ]d⁴x,
W_I=−C_I^mu ∂_mu λ.
This follows from δ(y*Ω)=d[y*(ι_δy Ω)] and integration by parts; it is valid when y depends on g,n. It is precisely that dependence that the independent-map argument would miss.

Let q^a denote the independent components of g^mu_nu and n^mu. For the stated first-jet prescription, define the density-valued adjoint
E_a=(D_q f* W)_a
=W_I ∂f^I/∂q^a−∂_mu[W_I ∂f^I/∂(∂_mu q^a)].
The chain δy=(I−yyᵀ)δs/r is included in f's derivatives, as are the Levi-Civita connection, projectors and triad variation. This is an exact general-form Euler equation, not a phenomenological stress ansatz. Higher-jet frame choices would require the corresponding higher adjoint terms; they have not been assumed.

For the dynamical observer add ∫v τ(g_mu_nu n^mu n^nu−1)d⁴x, using contravariant n as independent variable. On the unit constraint:
G_mu_nu/κ + λ g_mu_nu + 2 E_g,mu_nu/v − 2τ n_mu n_nu=0,
E_n,mu+2vτ n_mu=0,
J=v, n·n=1.
Equivalently T^c_mu_nu=−λg_mu_nu−2E_g,mu_nu/v+2τn_mu n_nu, in the convention δS_c=−(1/2)∫v T^c_mu_nu δg^mu_nu.
Contracting the observer equation fixes τ=−n^mu E_n,mu/(2v); it is not an arbitrary conserved dust density. Its transverse part imposes an additional equation. An extension using normalized n off shell is invariant under local rescalings and makes the longitudinal equation redundant; the physical unit-bundle equations are equivalent. No scalar velocity potential has been imposed.

For a fixed background congruence choose an external timelike vector v0 and set n=v0/sqrt(g(v0,v0)); simply holding a unit n fixed during unrestricted metric variations would be inconsistent. Then δn^alpha=(1/2)n^alpha n_mu n_nu δg^mu_nu. There is no observer Euler equation and no independent τ. Replace E_g by
E_g^fixed=E_g+(1/2)(n^alpha E_n,alpha)n_mu n_nu
in the metric equation above (τ absent). External reference-frame variations are fixed as stated. The omitted observer equations cannot be recovered by declaring this stress separately conserved; on-shell consistency with the Bianchi identity restricts allowed fixed backgrounds.

### FRW and its anisotropic perturbation

For exact FRW, σ=0 and f is undefined. There is no Taylor expansion of this normalized-shear action about exact FRW. A homogeneous Bianchi perturbation still has rank(dy)≤1 and fails J=v.

A controlled inhomogeneous, arbitrarily small metric perturbation exists: take a(t)>0, τ_s(t)=∫_0^t a(s)^3 ds, the Stage A sphere map y(τ_s,r), and evolve
E_dot=(H I−ε S(y))E, H=a_dot/a, E(0,r)=a(0)I.
Then det E=a³, σ_A=εy_A, theta=3H, and J=τ_s_dot=a³=v. It is a constraint-satisfying family approaching FRW in the metric as ε→0, while the normalized map has no value at the endpoint. quanta_shear_B.py checks τ_s_dot=a³ exactly for a=exp(Ht). For bounded intervals the ODE gives h=a²[I−2ε∫S dt+O(ε²)], so this is genuinely small anisotropy in the metric, not a claim of a perturbatively regular action.

B2 PASS. At t=r=0 in the a=1 member, g=η, σ=εe5, y=e5, ∂_mu y=e_(mu+1). Choose λ=t²/2. Here λ=∂λ=0, W=0, ∂t W=−e1. The derivative of shear with respect to a tracefree spatial inverse-metric variation is δs_A=−B_A^{ij}∂t(δg^ij)/2 plus lower-derivative terms. Lower terms vanish in the Euler equation at this point because W=0. This gives T_ij=B0_ij/ε, T00=T0i=0. Spatial derivatives of W vanish here; the observer equation has zero transverse source at this point and its norm multiplier can be zero. This is a local functional evaluation, not an on-shell solution of the full equations.

quanta_shear_B.py prints T12=T21=1/(sqrt(2)ε), other spatial entries zero. Its contractions on k_±=(1,1/sqrt(2),±1/sqrt(2),0) are ±1/(sqrt(2)ε), numerically ±70.71067811865476 for ε=0.01. Thus neither dust (which has only T00 in the n-rest frame) nor vacuum stress (which is isotropic) describes the general functional. This example exhibits possible NEC violation and a singular small-shear limit; it does not prove all solutions violate NEC.

B3 PASS, kill criterion not triggered. For constant λ, W and all its derivatives vanish on any smooth nonzero-shear background. For dynamical n choose τ=0, satisfying the observer equation; fixed normalized n gives the same result. Then T^c=−λg and T^c(k,k)=0 exactly, as printed by quanta_shear_B.py. These are formal constraint/observer-compatible configurations. Finding a metric that also solves the Einstein equation is a separate problem and has not been done.

B4 INFORMATIVE negative. For independent U and J≠0, C is invertible and W=0 forces dλ=0. For composite U, the equations are Df*W together with the Einstein equation, not the independent equation W=0. No surjectivity or boundary argument has established the latter. The independent-map integration-constant theorem does not transfer. A constant-λ branch is allowed, but neither its necessity nor a full cosmological solution is established.

B5 INFORMATIVE. Fixed and dynamical congruences are distinct theories. Neither alone introduces the unit-gradient scalar constraint of mimetic gravity. General source terms include anisotropic stress; no dust or dark matter derivation follows. Stage B passes only its explicit symbolic checks and stated kill criterion, not a stability or phenomenological test.

## FROZEN BLOCK — Stage C

The shear identification remains a hypothesis with the fixed-frame qualification.

C1 (PASS/FAIL, expected PASS for the negative conclusion): the local constraint does NOT give a minimum volume for arbitrary regions. Stage A has v=1, so nested coordinate cubes of side L have volume L⁴→0. quanta_shear_C.py must print volumes below the total sphere volume for shrinking cubes. Integer degree constrains closed global wrapping domains, not arbitrary subregions.
C2 (PASS/FAIL, expected PASS for the restricted conclusion): exact Kasner has constant normalized shear and zero Jacobian; no singularity resolution or replacement geometry follows. Verify constant normalized components and zero four-Jacobian symbolically. Merely approaching a constant direction does not control derivatives, so an asymptotic Kasner no-go requires stronger hypotheses.
C3 (PASS/FAIL, expected PASS): under the additional weak-map ansatz w=(−sqrt(2)a1,−sqrt(2)a2,−sqrt(2)a3,−theta,c)/sqrt(2a²+theta²+c²), a geodesic irrotational congruence has constant w iff its nonzero two-vector (−theta,c) has constant direction. Constant theta and c is an example; geodesicity alone is insufficient. Script must verify |dw/dt|²=(c theta_dot−theta c_dot)²/(theta²+c²)² and zero for constants. The coefficient c along chirality is extra input, not a congruence invariant supplied by the metric.
C4 (INFORMATIVE): this example lies along the neutral conformal direction; zero acceleration gives no longitudinal shift component. The neutral Higgs plane remains conformal plus longitudinal shift. No Higgs vev, potential or mass follows.

(Results follow below; nothing above this line was edited after the run.)



## Stage C results and verdict

C1 PASS for the negative conclusion. quanta_shear_C.py prints cube volumes 0.0625, 0.00390625, 0.000244140625 and 0.0000152587890625 in the Stage A metric, all below the round S⁴ volume 26.318945069571622 in the chosen normalization. The exact family L⁴ proves that arbitrary regions have no minimum positive volume. The global degree statement is not a local minimum-volume statement.

C2 PASS for the restricted exclusion. quanta_shear_C.py checks the Kasner exponents (−1/3,2/3,2/3), both Kasner sums equal to 1, and normalized shear (sqrt(6)/3,−sqrt(6)/6,−sqrt(6)/6) with time derivative (0,0,0) and four-Jacobian zero. More generally any nonzero homogeneous shear has rank at most one. Exact Kasner is outside this constrained, constant-weak-map ansatz. No geometry is derived to replace its singularity. Inhomogeneous anisotropy, a moving weak map, failure of this identification, or breakdown of the smooth description are possibilities only. A direction approaching a constant may still have large derivatives; no general exclusion of asymptotically Kasner singularities has been proved.

C3 PASS. quanta_shear_C.py prints zero symbolic residual for
|dw/dt|²=(c theta_dot−theta c_dot)²/(theta²+c²)²
and zero speed when both coefficients are constant. With a=0 and vorticity=0, constant nonzero expansion and constant c give a constant weak map; the expanding a(t)=exp(Ht) variant from B is a compatible kinematic example. If c is fixed and nonzero, variable theta generally destroys constancy. If c=0 and theta keeps its sign, the map is constant even when the expansion magnitude varies. If theta=c=0, normalization fails.

C4 INFORMATIVE. Geodesicity removes all shift components in this optional weak-map interpretation. Its spacetime-vector component is conformal and therefore neutral. The full neutral Higgs plane also contains the longitudinal shift, which this example does not excite. Chirality is a separate algebraic coordinate. No Higgs dynamics follows.

### Classification of the new work

- Analytic, conditional on a frame prescription: homogeneous rank obstruction on nonzero shear; FRW normalization failure; the local metric/congruence construction; compact covering obstruction; the composite-map variational formula and observer comparison; absence of an arbitrary-region volume gap; the weak-direction constancy criterion.
- Numerical certificates: reconstructed shear and positive spatial metrics in the Stage A ODE samples; exact symbolic verification of the variational identities and local stress evaluation in Stage B; the explicit Kasner and weak-direction checks in Stage C.
- Hypotheses: identifying the colour map with normalized shear; selecting a frame/transport law; identifying weak coordinates with acceleration, expansion and an added chirality coefficient; imposing this Lorentzian classical action.
- Negative or unresolved: no canonical map from (g,n,u) alone was obtained; generic constraint stress is neither dust nor vacuum; NEC violations are possible; no general integration-constant theorem, full on-shell cosmology, minimum volume for arbitrary regions, singularity replacement or Higgs prediction was derived.

The staged kill criteria were not triggered. This is permission to investigate the ansatz further, not evidence that it is a viable gravitational theory.

### Proposed paragraph for Section 7c — for human review, NOT inserted

One possible additional hypothesis is to identify the colour sphere map with the normalized shear of a chosen observer congruence in a specified local frame, while keeping the weak map constant. Homogeneous nonzero shear cannot carry the required four-volume form, and exact FRW has no normalized shear direction. A local inhomogeneous metric and geodesic congruence can nevertheless realize unit pullback Jacobian, so there is no local kinematic obstruction. Substituting shear into a volume-constrained Einstein action changes the variation: the pullback now contributes metric and observer derivative terms, generally including anisotropic stress, and the independent-map cosmological-constant argument does not automatically apply. This ansatz yields neither a local minimum-volume theorem nor a replacement for a Kasner singularity. The identification and its frame prescription remain additional hypotheses.

## FROZEN BLOCK — independent verification of B2 and the repaired Euclideanisation proof

V1 (PASS/FAIL, expected PASS): derive the B2 spatial stress by differentiating normalized shear with respect to the six independent spatial inverse-metric velocities, instead of supplying the resulting tensor. Exact equality with B0/ε required. Script quanta_shear_variation_check.py.
V2 (PASS/FAIL, expected PASS): the repaired two-by-two proof in Proposition prop:euclid has tr(G_eta^−1 |G_delta|)=−6λ(1+2λ)/(1+4λ) and determinant −1 for λ<−1/4. Symbolic residuals must be zero.
INFORMATIVE: this is a stronger independent algebraic check of already stated formulas; no earlier frozen prediction is revised.

(Results follow below; nothing above this line was edited after the run.)



## Independent verification results

V1 PASS: quanta_shear_variation_check.py differentiates the normalized shear with respect to the independent symmetric inverse-metric velocities. It recovers T12=T21=sqrt(2)/(2ε); every entry of the difference from the earlier B2 tensor is exactly zero. This supplies the explicit symbolic differentiation behind the local stress evaluation.

V2 PASS: the same script prints exact zero trace-formula and determinant-formula residuals. The repaired observer-Euclideanisation proof is therefore checked symbolically, independently of the old lambda scan.

A1 analytic detail: a homogeneous metric with comoving normal can be written g=N(t)²dt²−h_ab(t)ω^aω^b, where ω^a are invariant spatial one-forms (coordinate forms for Bianchi I, non-coordinate for Bianchi IX). The normal is n=N^−1∂t. Since the spatial forms are time independent, its spatial second fundamental form is −h_dot/(2N). Subtracting its spatial trace and changing to an invariant orthonormal triad E(t) still gives only time-dependent components. This proves the rank bound without assuming that the Bianchi IX connection coefficients vanish. It applies wherever shear is nonzero. FRW's isotropy makes the tracefree part zero. No arbitrary rotating spatial frame is included in this claim.

No later verification altered any frozen prediction. No claim of dark matter, a derived cosmological solution or a Lorentzian bosonic spectral action is made.

