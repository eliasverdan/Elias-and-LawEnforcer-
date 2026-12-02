# Gate 761B no-fit successor decision sequence

Date: 2026-09-01; updated 2026-09-02  
Status: **noncanonical working register**  
Canonical files changed: none

## 1. Purpose

The immediate target is a mathematically defined one-loop Wilson-line
potential.  Electroweak breaking is still to come from the metric-section/
Wilson-line degree of freedom.  A successor separated high-scale domain is
intended to supply Pati--Salam or lepton-number breaking and a Majorana
boundary datum; that domain is not yet derived, and it is not a second
electroweak Higgs sector.

This sequence is deliberately ordered so that a numerical electroweak minimum
is not calculated before the gauge, ghost and Majorana measures exist.

## 2. No-fit rule

The successor may use only:

1. coefficients already serialized in Card A;
2. signs and phases fixed by one declared Euclidean/Grassmann convention;
3. discrete domains forced by locality, self-adjointness, the BRST/Hodge
   complex, the physical Real structure or anomaly cancellation; and
4. positivity cones that are required for a healthy quadratic form and were
   declared before looking at the Wilson minimum.

It may not:

- move a mass, bridge, kinetic or junction coefficient after seeing a failed
  spectrum;
- add a local Higgs mass counterterm;
- introduce a finite-width collar or hidden Wilson transporter to repair a
  strict point-defect failure;
- choose a Pfaffian sign separately at each Wilson angle; or
- call a sampled nonzero determinant a theorem.

A convention repair is not a fit when it is fixed by an independently checked
free massive anchor and is applied to every configuration.  A new continuous
boundary coupling is a matched EFT input even if it is called geometric.

## 3. Present hard ledger

| block | result | exact limitation |
|---|---|---|
| charged lepton response | pass as a magnitude/response slice; **the charged matching determinant has certified real zeros** (9 at `theta=pi`, 8 at `theta=0` in `0.03<=q<=8`) | the slice never tested zero-freeness; the frozen synthetic Card's charged sector fails the no-unexpected-zero gate under the v1 domain-map sign; under the v2 convention (`audits/GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.md`) the kernel pencil has inertia `(6,6)` with gap `>=0.01145` at nine angles and the determinant is zero-free |
| two coloured response slices | pass | magnitude/response slices only |
| neutral Majorana magnitude | corrected sign and all regions except nine compact q-strips pass; bridge and UV tail are complete; the exact scalar descent of the bounded `48 x 48` projective characteristic to a degree-six polynomial in `cos(theta)` is proved | the official nine-strip atlas is unchanged, but the strips contain genuine double zeros of the characteristic at `theta=pi`, strips 7--9 also at `theta=0` (realness lemma proved), classified as spacelike lepton-response crossings; the interior is strictly positive at 40 digits; the frozen synthetic Card fails the no-unexpected-zero gate under the v1 sign, and under the v2 convention the complete punctured domain `q >= 0` is interval-certified zero-free (`audits/GATE761B_NEUTRAL_V2_ZERO_EXCLUSION_ATLAS_AUDIT.md`) with the origin classified as required active physics (three light Majorana neutrinos, `theta^2` seesaw masses); the physical two-edge Real lift and global Pfaffian orientation remain open |
| scalar-free high-wall Majorana boundary | one or many ordinary Pati--Salam fixed-locus parities fail; no `Spin(10)`/`E6`/`E8` single involution or classified commuting pair supplies the whole completion; the minimal outer/Real `E6` corner is now also falsified | pursue only a genuinely different chiral index/exact-SM embedding; otherwise retain the Majorana matrix as matched EFT data or take the Dirac branch |
| literal Gate-758 shared gauge projector | fail | common ghost plus double `A_5` Dirichlet is not a maximal BFV domain |
| graph-Hodge shared-sector repair | Abelian principal pass | exact modes pair with ghosts; one physical coexact Wentzell factor remains; the full gauge determinant is open |
| local `w^n A_5^2` operators | conditional exact zero ideal | requires the completed local Ward-preserving domain and regulator |
| `Delta B=1,2` operators | conditional triality zero ideal | requires the fixed-point anomaly/inflow and eta test |
| low-energy RG | standard subsystem defined | the full boundary-threshold matching Jacobian is not defined |

The neutral repair changed no coefficient.  It removes a false convention
zero, but it does not reopen Gate 761 by itself.

## 4. Why Route H is the first successor

For a common junction gauge transformation, the ghost is a graph 0-form and
the gauge field is a graph 1-form.  Requiring a local self-adjoint Hilbert
complex makes the derivative carry the Kirchhoff 0-form domain into the dual
anti-Kirchhoff 1-form domain.  On the two-edge tree this gives

\[
 q,c,\bar c,B\in U,
 \qquad E,A^\dagger,A_5,J_c\in U^\perp,
\]

before the already-serialized Hermitian `Z` shear.  This is the
graph-Hodge Route H.  It adds neither a field nor a continuous parameter.

That makes Route H the least contrived candidate, not yet a derived theorem of
the metric bundle.  Its status changes to *derived* only if the programme can
show that the junction is the domain of the metric-bundle de Rham complex,
rather than merely selecting that complex because it repairs Gate 758.

The alternative Route J keeps double `A_5` Dirichlet but adds a junction BFV
reduction sector.  Route J is retained only if Route H fails; it enlarges the
microscopic theory and therefore has a higher burden of derivation.

The first Route-H principal calculation now identifies its residual physical
operator.  If `U` is the common edge line and `W=U^perp`, only

\[
 C=P_W ZP_W|_W
\]

enters the isolated coexact scalar pencil.  Exact gauge modes remain paired
with Kirchhoff ghosts for arbitrary Hermitian `Z`; the coexact mode satisfies
a Wentzell boundary eigenvalue condition.  In the declared conormal
convention its augmented principal symbol is parameter-elliptic and positive
iff `C` is positive semidefinite.  The frozen synthetic Card is already in
this sufficient subchart: all tested normal-junction blocks have positive
spectra and no coefficient was changed.  This is a health check of one Card,
not a derivation that the maximal Card must be positive block by block.

## 5. Ordered decisive gates

### B1. Graph-Hodge uniqueness

Prove, for the inherited common-group junction and without new boundary
fields, that locality, maximal isotropy, self-adjointness and BRST closure
select the Kirchhoff/anti-Kirchhoff pair up to basis equivalence.

- pass: Route H is the unique coefficient-free local domain;
- fail: record every inequivalent discrete domain; do not select one from its
  phenomenology;
- not evaluable: the metric bundle has not supplied a graph differential
  complex.

**Current result.**  `audits/GATE761B_GRAPH_HODGE_UNIQUENESS_AUDIT.md`
proves a conditional uniqueness theorem: once a local two-edge graph, one
common junction gauge transformation, no new dimensionful Robin coefficient
and de Rham/BRST compatibility are assumed, the Kirchhoff/anti-Kirchhoff pair
is unique up to edge basis.  The original metric bundle has not derived the
two-edge graph premise, so this is a successor-theory result rather than a
retroactive claim about the parent theory.

### B2. Gauge-quartet operator

Write the complete quadratic operator for transverse, longitudinal, `A_5`,
ghost, antighost and retained `B` fields on the same domain.  Junction matter
couples to the shifted connection `Q=q+ZE`.  The gauge-fixing plane, however,
must be the canonical pullback of the ordinary `q`-based Lorenz plane.  A
naive replacement `q -> Q` in the gauge fermion is non-Lagrangian for nonzero
compressed `Z` unless an additional compensating BFV transformation is
derived.

Required tests:

1. the full boundary plane is maximal and BRST invariant;
2. the nonzero exact one-form and ghost spectra cancel with the registered
   Gaussian weights;
3. the physical coexact block is retained, not cancelled by assumption;
4. zero modes and the residual four-dimensional gauge volume are quotiented
   explicitly; and
5. the cap, Wilson-angle regulator and subtraction are common to all blocks.

### B3. Strong ellipticity and positivity

Derive the principal mixed-order boundary symbol and state the exact
admissible cone for `Z`.  The cone must follow from a positive Euclidean
quadratic form, not from the eventual Higgs minimum.  The representative
calculation already selects a positive compressed shear
`beta=<w,Zw> >= 0` and, in the broken matrix block, `Z >= 0`.

- pass: the resolvent and determinant exist on the whole preregistered cone;
- fail: Route H is not a working quantum boundary theory for those Card data;
- conditional: a proper subcone is allowed only when it was already required
  by unitarity/positivity and does not depend on the Wilson angle.

The ordinary oblique strong-ellipticity test is not the correct endpoint if
the boundary condition is genuinely Wentzell/dynamical.  The representative
symbol has a homogeneous determinant that vanishes at zero spectral
parameter.  The successor must therefore do one of two things: prove a
self-adjoint positive Wentzell operator on the extended bulk-plus-boundary
Hilbert space, including its heat/zeta measure, or close the retained-`B`
mixed-order BFV symbol directly.  BRST invariance alone is insufficient.

For the isolated shared coexact pencil, the augmented Wentzell parameter
symbol has now passed on `C>=0`.  This does not yet prove the broken full
mixed-order quartet, transverse/tangential matrix blocks, cap coupling,
retained-`B` normalization or the non-Abelian background operator.

The minimal candidate realization is now fixed.  On the positive range of
`C`, use

\[
 \mathcal H_C=L^2(X;W)\oplus L^2(J;\operatorname{Ran}C),
 \qquad \eta=P_{\operatorname{Ran}C}P_W\gamma\phi,
\]

with boundary inner product `(<eta,C eta>)`, and

\[
 \mathbb L_{q,C}(\phi,\eta)=
 \left(( -\partial_5^2+q^2)\phi,
 C_R^{-1}P_{\operatorname{Ran}C}P_W\partial_\nu\phi\right),
\]

while `P_{ker C}P_W partial_nu phi=0`.  Its eigenvalue equation is exactly the
coexact Wentzell pencil already derived.  The boundary component is a
constrained trace of the bulk gauge field, not an independent electroweak
scalar, and introduces no coefficient beyond `C`.  This is a new discrete
operator/domain realization.  It is mathematically standard in spirit:
[generalized Wentzell QFT](https://arxiv.org/abs/1512.05512) establishes that
such dynamical boundary fields can have a well-posed causal quantization.
The model-specific full gauge/BFV extension still has to be proved; general
boundary-gauge analysis also shows why strong ellipticity must be checked
rather than inferred from BRST invariance
([Avramidi--Esposito](https://arxiv.org/abs/hep-th/9710048)).

**Current result.**  `audits/GATE761B_FULL_WENTZELL_BFV_OPERATOR_AUDIT.md`
and
`audits/GATE761B_WENTZELL_UNIFORM_RESOLVENT_AND_CAP_NORMALIZATION_AUDIT.md`
give B2--B3 a free/background-flat Abelian **partial pass** on the
Wilson-angle-independent health cone `K>=0`, `Z>=0`.  They derive the local
augmented transverse operator, exact Green-form cancellation, positive
Rayleigh form, an abstract `L2` sectorial resolvent bound on every fixed
semidefinite stratum, exact/ghost pairing, the retained physical coexact
factor and the Gate-695 nonresidual retained-`B` transfer.  The physical
source is `Q=gamma A+ZE`, and its chart-free characteristic factorizes
algebraically into `det F_Q` times the response.  The certificate now uses
the physical opposite outward-conormal signs at the two interval ends.

The same audit proves that no single rank-blind DN weighting stays uniformly
principal-invertible through every `K,Z` rank jump.  The subsequent
action-derived constrained-Gaussian certificate proves
`det F_Q(theta)/det F_Q(0)` is the exact determinant ratio in its declared
finite lattice regulator, with no extra cap coefficient.  The later
`audits/GATE761B_REPRESENTATION_RESOLVED_FLAT_BFV_LATTICE_AUDIT.md` places
every gauge direction and the full free quartet on one finite mesh.  The
subsequent `audits/GATE761B_FLAT_BFV_CONTINUUM_LIMIT_AUDIT.md` now proves the
physical-`Q` transverse and reduced-coexact norm-resolvent limits, spectral
convergence and complete free-flat `K=0` heat convergence on fixed positive-
`t` compacta, uniformly for `q>=0`.  The later
`audits/GATE761B_FLAT_BFV_BOUNDARY_TRANSFER_AND_UV_ORDER_AUDIT.md` proves the
exact endpoint Schur/Forman identity and the continuum relative-determinant
limit at every fixed `q>0`; that continuum determinant has an integrable
large-`q` tail for that pair.  But each certified mesh `N=1,2,4,8` has a
nonzero `a_(1,h)/q^2` Wilson tail, so its unbounded four-momentum integral
diverges; no all-finite-`N` theorem is claimed.  The remaining regulator
decision is explicit: prove the
continuum-first order for the non-Abelian/residual problem, or construct a
genuinely common covariant 4D+5D regulator/subtraction.
**Addendum 2026-09-03.**  `audits/GATE761B_COMMON_REGULATOR_CONTRACT_v1_NONCANONICAL.md`
fixes the contract: common `theta=0` reference, continuum-first order,
per-sector integrability obligations.  The lepton sectors satisfy it with
no regulator at all (50-digit certificate: `|R_s| <= C(1+q)^2 e^{-2qL}`,
`-6 log q` at the origin); the gauge sector is admitted as a declared
prescription with four open obligations (non-Abelian Ward, residual
BV/Haar pushforward, joint low-`q`/enhancement limit, derivative-background
pilot).  The joint low-`q`/enhancement limit is now closed for the free-flat
quartet (`audits/GATE761B_GAUGE_ENHANCEMENT_ANGLE_JOINT_LIMIT_AUDIT.md`):
nothing is primed at `q > 0`, the near-kernel eigenvalues are `(2/3)q^2 +
(1/6) sin^2 theta` to within a factor `1.62`, and the continuum-first
response integrates to a function continuous through `theta in pi Z`.

The subsequent low-`q` audit removes the opposite radial-endpoint worry for
the Gaussian logarithm.  Same-nullity fixed-angle pairs are bounded at the
origin, while an enhanced/generic pair has only `+/-9 log q`; multiplication
by the four-dimensional `q^3` measure is integrable.  This is not the
stratified residual BV/Haar scalar and is not uniform when `q` and the Wilson
angle approach an enhancement point together.

`audits/GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY_AUDIT.md` now supplies the
successor-coordinate Route-H transverse **template**: one Wilson-rotated
chart-free `47 x 47` electroweak block plus `5 x 5` octet and `2 x 2`
leptoquark templates.  The no-fit
`GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json` now declares the standard
representation traces, every native coordinate frame, charged
realification and the vector-versus-unit-Gram Wilson-angle map.  Its
certificate checks the full covariance package.  This is a natural,
data-free successor convention; the relative cross-factor trace scale is not
forced by the parent geometry, and the Card's own opaque `synthetic` label
still cannot be called a strict read.  The Card normal blocks are
`F_mu5 N_perp F_mu5` action forms rather than shears, but their conversion is
now derived:
`Z=O B^{-1} N_perp B^{-1} O`.  The frozen graph fixes
`O_J=diag(+short,-long)`, and the corrected successor template uses the
resulting cross-edge signs.

`GATE761B_ROUTEH_Q0_RESIDUAL_AND_STABILIZER_AUDIT.md` now fixes the full q=0
rank ledger: `(h0,h1)=(9,1)` generically and `(12,4)` at enhancement points,
with constant index eight, exact nonzero cochain pairing, retained-`B0`
compensation and orbit-Jacobian shape `C|sin(theta)|^3`.  The remaining
residual problem is the stratified scalar BV/Higgs pushforward, not another
zero-mode count.  The free-flat finite quartet and its fixed-positive-`t`
continuum limit now pass.  The lattice relative-determinant `t->0`
interchange, stratified residual pushforward and non-Abelian background Ward
problem remain open.  No coefficient or independent scalar has been added;
this is not yet a full B2--B3 pass.

`GATE761B_COMMON_RELATIVE_HEAT_REGULATOR_AND_HIGGS_UV_AUDIT.md` also fixes
the regulator target: with one coherent local Ward-preserving domain, all
local heat coefficients are Wilson-angle blind, so divergent local
`w^n A5^2` counterterms cancel in the relative determinant.  This does not by
itself exclude a finite nonlocal Wilson curvature growing with `w`.  The later
`GATE761B_UNIFORM_HIGH_SCALE_RESPONSE_DECOUPLING_AUDIT.md` now proves that
stronger theorem under explicit passivity, response-convergence, propagation-
length, coherent-measure and positive-Higgs-residue hypotheses.  It includes
uniform potential and curvature bounds.  The later no-fit sidecar
`audits/GATE761B_NOFIT_LARGE_W_SCALING_FAMILY.json` supplies one predeclared
candidate coefficient trajectory and exactly recovers the base Card.  Its
high-localized kinetic and cross-bridge powers are regularity assumptions
through continuous coefficient space, not parent-derived consequences of
 support.  It still lacks the complete BFV/fermion response, coherent priming,
 uniform renormalized kinetic-residue bound and a regulator valid when `w` exceeds the
Card's fixed cutoff.  The theorem and coefficient ledger are therefore
available.  The later Wilson-Higgs residue audit now proves the exact
classical physical-Schur bound `zeta_H^tree>=2` on that whole trajectory, so
short-edge collapse cannot erase the tree-level Wilson normalization.  The
fully renormalized BRST-invariant residue, complete responses and regulator
valid beyond the fixed cutoff remain open; hence the model-level large-`w`
certificate is still not closed.
**Addendum 2026-09-03.**  `audits/GATE761B_V2_LARGE_W_FERMION_RESPONSE_HYPOTHESES_AUDIT.md`
verifies H1--H5 for the lepton sectors on the predeclared family with
measured constants (H3 with `alpha=1`, constant `0.0177` at every `W`) and
observes the theorem's conclusion directly: the lepton relative integrals
converge to finite `W`-independent limits at first order in `1/W`; the
neutral characteristic stays zero-free along the family.  H6 remains the
decisive gauge item and is not evaluable from fermion data.
`audits/GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_AUDIT.md` then runs the
derivative-background pilot on the electroweak block with exact finite-cutoff
covariance, gauge equivalence and pairing.  Continuum-first, the raw one-loop
residue correction is `theta_0=0.71`: `-0.748`, `theta_0=1.37`: `-0.713` at the grid cutoff and
`-0.747` at `W = 4 W_0`; its cutoff dependence is a `theta`-blind linear
term (the bulk `F_mu5^2` coupling renormalization), its `theta`-dependence is
finite (`+0.035`), and subtracted at the matching scale it is `+0.009`, `+0.043`,
so `zeta_H = zeta_tree + zeta_1` = `2.009`, `2.043`.  At pilot level H6 holds;
Nielsen control, the coloured and fermion blocks, a common matching scheme
across sectors and a uniform bound along the whole family are still open.
`audits/GATE761B_GAUGE_ZERO_FIBRE_EXCISION_AUDIT.md` then shows that the
exact `q = 0` fibre contributes `O(delta^4 log(1/delta))` to the density, so
the Haar/collective normalization of the rank-changing zero modes is a
`theta`-independent volume-suppressed constant (obligation 2 discharged for
the density).  `audits/GATE761B_FERMION_DERIVATIVE_BACKGROUND_PILOT_AUDIT.md`
runs the neutral, charged, up and down blocks in the same derivative-background
construction and scheme under v2: exact transcription and bulk/twist
equivalence, coloured sectors zero-free (inertia `(6,6)`, gap `3.6e-3`), and
a shift-invariance requirement discovered there: the `|p|`-growing far-end
Wentzell pieces make the naive `k^2` coefficient carry a routing-dependent
`O(Lambda^3 k^2)` surface artefact under a sharp cutoff, removed identically
by the connected form `(1/2) sum_n [F(q0,qn)+F(qn,q0)-F(q0,q0)-F(qn,qn)]`.
Fermion result: `zeta_1^F` = `-0.0141`, `-0.0095` at `mu*` (no linear cutoff
term, `W`-independent to `0.5%`).  The gauge pilot was then re-read in the
connected form on four meshes: its tail coefficient is `-1.112` instead of
the naive `-1.541`, so `zeta_1^G` at `mu*` is `-0.265`, `-0.230` and the
combined pilot value is `zeta_H` = `1.721`, `1.761` (positive,
`W`-independent to `0.07%`, finite `theta`-dependence `0.035`; H6 holds at
pilot level).  Nielsen control is not established: the bulk quartet plus
ghosts is exactly Ward intertwined on the lattice, but the frozen coexact
Wentzell term breaks every naive `xi`-family (`P^T C P != 0`; `V''` changes
by `54%` between `xi = 1` and `3`), which sharpens obligation 1 of the
regulator contract to that term.
`audits/GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_AUDIT.md` (2026-09-04)
then removes the assembly altogether: the quadratic form is the exact expansion
of one gauge-invariant lattice action, verified by finite-amplitude gauge
invariance in position space (`2.4e-9`) and by `gamma_2(0) = V''/4` pointwise and
exactly `xi`-independent (`2.0e-13`).  With it the subtracted gauge residue is
`+0.014, -0.042` (`theta_0 = 0.71`, `xi = 1, 3`) and `-0.003, -0.076` (`1.37`), so
`zeta_H` sits within `4%` of the tree value `2` and the pilot's `1.72, 1.76` are
superseded.  The residue is the same size as its own `xi`-spread, i.e. consistent
with zero within the Nielsen ambiguity, and since `V''` is itself one-loop the
leading-order Higgs mass `L^2 V''(theta*)/zeta_tree` is exactly `xi`-independent and
does not involve `zeta_1` at all.
`audits/GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_AUDIT.md` (2026-09-07) corrects that certificate: the first certificate's mode-space Hessian completed the curvature bilinears `C1 = (h/2)<phi_F ad a5, d_x a5>` and `C3 = <phi_F ad a5, U R a_x>` within each mode block (`X + X^dag`) instead of across the block pair (`(X^{(n,m)} + X^{(m,n)}^dag)/2`); with `phi_F` odd in the mode shift the `(0, +-1)` blocks were wrong in sign and weight, the Hessian was not Hermitian and missed the action at `O(eps k)` (mode-space against position-space action: `1e-3` to `7e-2` at orders `eps^1, eps^2`; corrected blocks `1e-7`, exactly Hermitian); T1, the `eps = 0` check and the position-space Ward identity were blind to it by construction.  The action and its
position-space gauge invariance stand; every `k != 0` number is re-derived on four
meshes with the full quadrature: raw `zeta_1^G` = `-0.365, -0.341` (`theta_0 = 0.71`, `xi = 1, 3`) and `-0.350, -0.332` (`1.37`); tail `c` = `-0.431, -0.695`; subtracted at `mu* = 1/L`: `-0.154, +0.001` and `-0.138, +0.010`; `zeta_H = 2 + zeta_1^G + zeta_1^F` = `+1.832, +1.987` and `+1.853, +2.000`; family point `W = 4 W_0` `W`-independent to `0.1%`; meshes `{6, 12, 18, 24}`, `80`-point quadrature; integrate-first raw values by mesh (`theta_0 = 0.71`, `xi = 1`, `k = 0.1`): `-0.480`, `-0.410`, `-0.388`, `-0.378`.  The `4%` statement is withdrawn.  The Nielsen test: the `4 x 2` momentum rule the first-round protocol used is not converged (off by `0.18` in raw `zeta_1^G` at `nl = 6`, reversing the sign of the `xi`-difference; the `5 x 4` rule is within `0.014` of `8 x 8`), so on the `80`-node rule the raw `xi`-difference `zeta_1(xi=3) - zeta_1(xi=1)` is `+0.036` (`nl = 6`), `+0.029` (`nl = 12`) with a `theta`-spread of `0.031`, and the subtracted `xi`-difference is a `theta`-blind constant `+0.182` -> `+0.167` -> `+0.155`/`+0.148` (continuum-first at `theta_0 = 0.71`/`1.37`, raw difference only `+0.025`/`+0.018`): the gauge dependence of the subtracted residue is the gauge dependence of the sharp-cutoff power divergence that the scheme subtracts. Under a sharp four-momentum cutoff the identity acquires a `theta`-blind gauge-dependent constant, so the circle-average criterion is undecidable and its FAIL at every rule and mesh is not evidence against the identity; clause B' must be supplemented by a finite renormalisation condition on the kinetic term before `zeta_1^G` can be quoted across gauges.
`audits/GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_AUDIT.md`
(2026-09-04) then derives that term: the Card's junction boundary states act
on every polarization of `A_mu`, so `sigma` carries them like the transverse
polarizations and `a5` has no independent junction term; with the frozen ghost
the consistent quartet is exactly Ward intertwined and exactly
gauge-parameter independent on the lattice, and its constant-angle response
equals the frozen quartet without `C` to seven digits, so the gauge Wilson
response is the transverse response `3/2 W_T` and the frozen `C` term was a
`0.5`--`24%` gauge-fixing artefact (`11%` on the integrated response).  Still
open: the consistent `(sigma, a5)` block on the derivative background for
`zeta_1^G`, the full Card, and a uniform bound along the whole family.

`audits/GATE761B_NONCANONICAL_H6_OFFSHELL_WARD_INFORMATION_OBSTRUCTION_AUDIT.md`
then closes the question of whether H6 can be read from the present
determinant data: it cannot.  A uniform floor `zeta=2` and a collapsing total
residue `2W_0/W` give identical values on every constant holonomy and obey
the same `2 pi` symmetry, so constant-angle spectra do not identify the
renormalized `p^2` coefficient; and the exact free-flat Hodge/Ward
intertwining, promoted naively to `d -> D_A`, leaves a residual
`ad(D_nu F_mu_nu)` on a generic off-shell background.  The classical floor
`zeta_H^tree>=2` is unchanged.  The minimum next executable pilot is one
derivative-background calculation `theta(x)=theta_0+epsilon cos(kx)` with the
curvature-complete vector Hessian, ghosts and retained `B` from one action and
cutoff, and the full off-shell Slavnov--Taylor identities checked through
order `epsilon^2 k^2` before any slope is extracted.

### B4. Physical Real/Pfaffian completion

Construct one two-edge anti-linear Real map in the fixed Spin(5) component
basis.  It must preserve the fermion domains, all Dirac bridges, both
Majorana blocks, caps and particle triality.

Then define a single Pfaffian-line orientation or eta prescription over the
entire Wilson loop.  A pointwise positive square root of a determinant is not
a substitute.

- pass: the Pfaffian transports continuously and returns with the allowed
  triality phase;
- fail: the proposed Majorana completion is globally inconsistent;
- not evaluable: the metric bundle has not supplied the required Real datum.

The high-wall boundary-condition-first test now has a no-fit answer.  The
audit
`audits/GATE761B_PS_MAJORANA_BOUNDARY_AUTOMORPHISM_AUDIT.md` proves that no
single order-two automorphism of the present Pati--Salam group does both jobs:
colour-preserving inner parities leave an extra Abelian charge which forbids
`N^cN^c`, while charge-conjugating outer parities have `SO(4)` or `USp(4)`
fixed algebra and do not preserve colour `SU(3)`.  A separately declared
Standard-Model high boundary would permit `N^cN^c` and locally preserve
particle triality, but it is new domain data.  The regular family `Z3` leaves
two continuous Majorana phases, so it permits rather than activates the mass.
The follow-on
`audits/GATE761B_PS_MULTI_INVOLUTION_SM_INTERSECTION_NO_GO_AUDIT.md` proves
that simply adding more ordinary Pati--Salam parities does not help.  Any
literal intersection that retains the original colour and chiral weak groups
also retains `B-L` and `T3R` separately, so the extra Abelian charge and the
Majorana obstruction remain.  The worthwhile scalar-free successor must
therefore derive a **cross-factor diagonal gluing** that keeps only
hypercharge, or use an enlarged parent whose nonfactorwise fixed locus selects
both the Standard-Model wall and its Real family datum.

The first enlarged-parent screen does not find an ordinary shortcut.
`Spin(10)`, `E6` and `E8` all fail at the level of one involution or a
classified commuting pair.  For the registered embeddings, `Spin(10)` and
all-inner `E6` retain an extra continuous charge, while an outer `E6`
automorphism sends `27` to `27bar`.  The focused minimal beyond-class test in
`audits/GATE761B_E6_REAL_CORNER_MINIMAL_FALSIFICATION_AUDIT.md` is now
negative as well.  Its involution-only corner misses the Standard Model.  The
smallest order-four relaxation does give the faithful Standard-Model quotient,
but its `27` is self-conjugate, contains a mirror quark doublet and lacks the
registered chiral family.  Its neutral singlet permits a contact but does not
activate a nonzero Majorana term or select its scale; the apparent family
phases are removable by a deck-commuting basis change.  `E6` should therefore
be pursued only through a genuinely different exact-SM embedding or an
index-generating geometry with net chiral index one.  Otherwise the honest
fork is a matched EFT Majorana datum or the Dirac-neutrino branch.  Higher-rank
exceptional parity families and other flux/index constructions remain outside
the screen, not positive evidence for a completion.

**Current result.**  The local Real algebra passes, and
`audits/GATE761B_GLOBAL_TRIALITY_MAPPING_TORUS_AND_INFLOW_AUDIT.md`
first closed the local, pure-discrete and liftable mapping-torus sectors.  The
later
`audits/GATE761B_FAITHFUL_JOINT_QUOTIENT_SPLITTING_AND_ETA_REDUCTION_AUDIT.md`
now removes the former non-liftable-junction ambiguity.  It proves

\[
 \widehat{\mathcal G}_J\cong H\times\mathbb Z_3,
 \qquad H=(SU(3)\times SU(2)\times U(1)_y)/\mathbb Z_6,
\]

admits every `H` bundle independently of the `Z3` bundle, and uses an
anomaly-free three-family integer `U(1)_q` extension plus
`Omega_5^Spin(B(H x U(1)_q))=0` to prove that the complete four-dimensional
endpoint gauge--triality Dai--Freed character vanishes on all those bundles.
This is a topology-general endpoint pass, not a liftable-sector proxy.

The `2 pi` Wilson closing automorphism of the complete regulated five-
dimensional graph domain, its parity/eta representative and the corresponding
six-dimensional relative/cornered mapping-torus index are still not
constructed.  B4 is therefore closed at the endpoint-anomaly layer but
**not evaluable for the full graph Pfaffian orientation**.
**Addendum 2026-09-03.**  `audits/GATE761B_V2_FERMION_PFAFFIAN_LINE_AUDIT.md`
fixes the physical spectral-flow term of the reduction: under v2 the
neutral Pfaffian `Pf Khat = det X24` is real, `2 pi`-periodic under the
Wilson rotation (which realizes the closing map's `-1` on far spinors),
positive for `q > 0` at every angle and of even order twelve at the origin,
so `SF_C mod 2 = 0` for the physical neutral family and the physical
Pfaffian line is trivial; the charged determinant is real and positive.
The remaining term is the regulator/eta representative alone, governed by
`audits/GATE761B_COMMON_REGULATOR_CONTRACT_v1_NONCANONICAL.md`.

The subsequent
`audits/GATE761B_WILSON_CLOSING_AND_GRAPH_PFAFFIAN_MINIMAL_DATA_AUDIT.md`
constructs the coefficient-free closing map on the homogeneous trivial/
liftable slice,

\[
 C_H(y)=\exp[-\pi(y/L)\Gamma_4\Gamma_5],\qquad C_w=1.
\]

It is `+1` at the junction, `-1` on far Spin(5) spinors and `+1` in the
vector/adjoint, and its Nambu lift preserves the registered Real/projector
algebra.  This closes the zero-thickness endpoint relation and reduces the
sign to

\[
 \operatorname{hol}_{\rm Pf}=(-1)^{\operatorname{SF}_C}
 =(-1)^{\operatorname{ind}_2(\partial_\theta+\mathscr A_\theta)}.
\]

The later Spin(11) bulk calculation removes one further ambiguity.  The
compact `32` is quaternionic, and pairing it with the quaternionic five-
dimensional spacetime spinor produces the physical Real Nambu module without
an independent determinant-squaring copy.  On that undoubled module
`Omega_6^Spin(BSpin(11))=0`; the inherited pure and mixed mod-two bulk
coefficients are even, and the odd-order triality factor cannot create a
two-primary sign.  Thus every constructed **absolute closed-bulk** Real
orientation sign vanishes, including the non-liftable quotient sectors.

The later
`audits/GATE761B_EQUIVARIANT_REAL_TYPE_PFAFFIAN_REDUCTION_AUDIT.md`
certifies only an abstract conditional pairing lemma.  Complex or
quaternionic crossing kernels, and a preserved nontrivial real `Z3` isotypic
summand, have even mod-two crossing parity when the complete Real operator,
domain, closing, face/corner data and regulator preserve the required
structures.  The physical neutral census is mixed, however:
`s(L)=1` while `s(N^c)=0`.  It cannot be excised to one nontrivial `Z3`
sector from representation labels alone.  The exact surviving relation is

\[
 \langle w_1(\operatorname{Pf}),[S^1]\rangle
 =\operatorname{ind}_2(\mathscr B_{\rm relative}),
\]

and that relative index is not computed.  The already-certified localized
continuous anomaly remains zero at its stated fixed-face scope, but this does
not choose the regulator eta/Chern--Simons representative or orient the graph
Pfaffian.

`audits/GATE761B_RELATIVE_GRAPH_MASLOV_AMBIGUITY_AUDIT.md` adds an abstract
control.  Under explicitly assumed realizations of the closing signs and a
minimal mixed real `Z3` action on `R^48`, two Lagrangian loops with identical
control data have Maslov parities `0` and `1`, so endpoint signs plus a charge
census cannot select the parity.  This is a control statement: it does not
show that both loops arise from the fixed Card or that the physical graph
index can take both values, and under the no-fit rule neither loop nor any
compensating corner/eta datum may be declared physical after inspecting the
desired sign.  The order-twelve Wilson-origin magnitude remains a conditional
hint only.

The value remains not evaluable because the executable Real/Nambu graph domain,
topology-general Wilson section, regulator representation/faithful eta--CS
class, and relative face/corner taming are absent.  These are structural or
quantized data, not continuous phenomenological fit coefficients.

The geometric fork preregistered in
`workplans/GATE761B_GLOBAL_QUOTIENT_SUCCESSOR_FORK_v1_NONCANONICAL.md` is now
decided by
`audits/GATE761B_INDUCED_BUNDLE_CATEGORY_AND_WILSON_CLOSURE_AUDIT.md`.
The induced vertical-frame sector is not closed under large-gauge mapping
tori and omits independent unit weak-instanton bundles; it therefore fails
as a complete nonperturbative bundle category.  It is retained as the
homogeneous reference sector only.  The unconditional calculation must use
the topology-general faithful joint quotient and explicitly determine its
finite line/theta, obstruction-class, gluing and regulator data.

### B5. Neutral zero exclusion

Replace the successful finite scan by either:

- an analytic coercivity/factorization proof; or
- certified interval singular-value bounds on the compact domain plus an
  analytic ultraviolet bound.

The existing 4,225-point scan is evidence only.  Its minimum lies at the edge
of the registered box, so extrapolation is forbidden.

**Current result.**
`audits/GATE761B_NEUTRAL_PUNCTURED_ZERO_STATUS_AUDIT.md` consolidates the
latest interval chain.  The complete `q=0` Wilson line is now classified: the
origin is the unique zero, every `0<theta<=pi` is nonsingular, and the
six-dimensional light Schur block is `theta^2` times an interval-invertible
factor near the origin.  Thus `det X_24` has exact order `theta^12` along
`q=0`.  The physical active-pole interpretation still requires a Minkowski
residue/normalizability check.

For positive momentum, the exact `S=qA+theta^2B` cone theorem followed by 448
outward-certified Schur boxes excludes every zero on
`0<q<=0.03`, `0<=theta<=pi`; it also proves
`det X24(q,0)=q^6F(q)` with `F` nonzero.  The subsequent exact D/N-response
Schur continuation closes the entire `[8,11]` bridge.  A pole-free native
third-chart pass then certifies 3,520 of the former 33,766 residual cells,
raising the certified fraction of `[0.03,8] x [0,pi]` to
`99.40099716186522%`.  The remaining `0.5990028381347573%` consists of 30,246
rigorously persisted cells in the same nine narrow q-components; the fourth
component now starts at `q=4.6026318359375`.  Failed cells are unknown, not
zero evidence.  Together with the exact `q>=11` theorem, all neutral magnitude
work is now confined to those nine compact strips.  The high-`q` native chart
is ill-conditioned there.

The subsequent projective pilot constructs an exact bounded `48 x 48`
BFV/Forman characteristic `Khat`.  It removes the positive exponential
transfer grading before the quadratic cap and obeys
`det Khat=det(E)^(-4) det X_native`, so it has exactly the native zero set.
Selected whole parents in strips 1--5 respond to a bounded depth-four pilot;
selected parents in strips 6--9 do not close uniformly.  This pilot did not
run the stored atlas and changes none of the official fractions, areas or cell
counts above.

The proposed fixed-chart `46+2` and fallback `44+4` ordinary matrix descent in
`u=sin^2(theta/2)` then fails decisively on strip 6.  Reflection and the
`2 pi` shift act by nontrivial signed row/column transitions, so the residual
is a twisted section rather than a single-valued ordinary matrix of `u`; the
same fixed Schur charts also have a pole at `u=0`.  The determinant transition
multiplier is nevertheless `+1`, so determinant/invariant, projective and
twisted descents remain viable.  The best next target is the exact scalar
`det Khat`: first prove its reflection and `2 pi` symmetries and finite even
trigonometric degree, then certify the resulting polynomial in `cos(theta)`
using overlapping regular Schur charts away from their poles.  A
transition-covariant two-mode treatment is the fallback.  Neither an ordinary
fixed-chart `u` matrix nor brute-force execution of the full atlas is licensed.
B5 has advanced substantially but has not passed globally; the Minkowski
residue classification is also separate.

The scalar route was then executed.
`audits/GATE761B_NEUTRAL_PROJECTIVE_SCALAR_CHARACTERISTIC_PILOT_AUDIT.md`
proves the exact descent `det Khat=P_q(cos theta)` with structural degree cap
six, from the rank-twelve Wilson support and the `+1` reflection and `2 pi`
multipliers, and interpolates it exactly at seven rational Pythagorean nodes;
but the depth-one pilot certifies none of the four selected parents in strips
6--9 because no whole-leaf pivot is verified.
`audits/GATE761B_NEUTRAL_PROJECTIVE_SCALAR_Q_JET_OBSTRUCTION_AUDIT.md`
propagates the analytic first and second `q` jets through all sixteen midpoint
solves and isolates the missing datum, a uniform third-`q`-derivative bound
`M3` with Taylor disc `M3 (q_1-q_0)^3/48`, which may not be estimated from
samples.

The decisive reading came from those frozen jets.
`audits/GATE761B_NEUTRAL_RESIDUAL_STRIP_DOUBLE_ZERO_AUDIT.md` shows that all
sixteen satisfy `f f''/f'^2=1/2` with positive values on both sides of a
common root, the signature of a touching zero, and then certifies at the exact
Wilson endpoint `theta=pi` that the native block is exactly block diagonal and
that its twin `6 x 6` summand determinant has opposite certified real signs at
the frozen endpoints of every one of the nine residual strips (strips 7--9
also at `theta=0`).  Because the partner block gives `det B=-+det A`, the
native determinant carries `det(A)^2`.  The realness lemma is proved by
`audits/GATE761B_NEUTRAL_TWIN_BLOCK_REALNESS_LEMMA_AUDIT.md` (exact
`D x Hermitian pencil` factorization of the twin block), so every residual
strip contains a genuine double zero of the neutral characteristic on the
`theta=pi` boundary, and strips 7--9 also on `theta=0`.  The strips are not dependency artefacts and cannot be
closed by refinement.  B5 therefore changes character: the compact
zero-exclusion target is false for the frozen synthetic Card at `theta=pi`,
and
`audits/GATE761B_NEUTRAL_WILSON_ENDPOINT_ZERO_CLASSIFICATION_AUDIT.md`
identifies the zeros as eigenvalue crossings of the Hermitian junction
response of the long-edge lepton multiplet (spacelike poles `p^2=-q*^2`,
normalizable on the compact edges, `unwanted state`) while
`audits/GATE761B_NEUTRAL_RESIDUAL_STRIP_INTERIOR_40DIGIT_AUDIT.md` shows at 40
digits that strips 7--9 are not zero curves.  The charged matching
determinant has certified real zeros as well.  The frozen synthetic Card is
therefore stopped under section 6.  `audits/GATE761B_LEPTON_WENTZELL_SIGN_ANCHOR_AUDIT.md`
then traces the zeros to the domain map's uniform Wentzell sign for
right-handed junction sources: the one-family response is negative for such
sources, so `qZ_J+W_R` has a real zero near `1/Z_J` for every positive Card,
while the chirality-signed rule clears the charged sector at five angles and
the neutral `theta=0` line, leaving three Yukawa-dressed `theta=pi` crossings.
The domain-map sign convention, which the map itself calls a fixed
realization, must be decided before any successor Card is judged.
`audits/GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.md` decides it at
successor level: kinetic-type boundary terms carry the chirality sign of
the source in its frame, realized as `-1` on right-handed Wentzell
coefficients in the charged `L/R` frame and as the right-handed Darboux sign
`+epsilon` in the neutral all-left frame, both imposing the same far
relation.  The one-family anchors of both chiralities, the Dirac pair in
both frames and the Majorana singlet check it.  Under v2 the frozen
synthetic Card is zero-free in both sectors at real momentum: charged by an
inertia argument (`det=(-1)^6 det P det(N+X^dagger P^-1 X)`) verified at nine
angles, neutral by positivity of the twin pencils at both Wilson endpoints
and dip-free interior margins.  B5 is therefore passed for that Card
under v2: the v2 interval atlas (`audits/GATE761B_NEUTRAL_V2_ZERO_EXCLUSION_ATLAS_AUDIT.md`)
certifies the complete punctured domain `q >= 0`, and the origin null space
is classified as required active physics, three light active Majorana
neutrinos with `theta^2` seesaw masses and timelike poles
(`audits/GATE761B_NEUTRAL_V2_ORIGIN_NULL_SPACE_CLASSIFICATION_AUDIT.md`).  The response-flipped alternative for the charged frame
is rejected (bridge-dominated `theta=pi` zeros).

### B6. Complete Wilson potential

Only after B2--B5 pass, assemble the transverse gauge, physical coexact,
charged, coloured and neutral contributions with their derived
multiplicities.  Test:

1. exact periodicity and Weyl symmetry;
2. regulator and cap independence;
3. ultraviolet finiteness of the nonlocal Wilson-dependent difference;
4. absence of a local positive-power-`w` Higgs counterterm; and
5. whether the global minimum breaks the electroweak group in an open
   admissible region, without moving Card coefficients.

This is the first stage that can say whether electroweak breaking actually
works.

### B7. Scale and RG closure

If B6 passes, derive or bound the length/compositeness scale from the same
spectral data.  Match onto the independent light coefficients, not all raw
Card coordinates, and evolve through every heavy threshold.

The expected light ledger contains the three gauge couplings, Yukawa
matrices, Majorana matrix, Higgs wave-function normalization and potential
parameters, followed by the Weinberg operator below singlet thresholds.
Redundant boundary coordinates and heavy-only response directions are not
independent running light couplings.

### B8. Triality anomaly/inflow closure

Compute localized fixed-point anomalies and Chern--Simons inflow in the same
faithful quotient and eta convention as B4.  The desired result is an exact
non-anomalous particle triality.  Only then may the `Delta B=1,2` zero ideal be
called unconditional.

**Current result.**  Every local anomaly vector vanishes separately, so the
required local Chern--Simons inflow is zero.  All covering-group parity
half-levels are integral and no spectator is forced.  The later faithful-
quotient splitting theorem proves the complete four-dimensional endpoint
gauge--triality anomaly is zero even on non-liftable `H` bundles; the former
correlated-bundle obstruction is closed.  What remains is not another
endpoint anomaly calculation but selection and evaluation of the actual
five-dimensional graph parity/eta representative and its six-dimensional
relative/cornered holonomy.  Particle triality, and hence the
`Delta B=1,2` zero ideal, is now unconditional for the admitted endpoint
matter theory but remains conditional for the complete regulated graph
theory until that operator-level transport passes.

## 6. Stop conditions

Stop and reassess the successor if any of the following occurs:

1. Route H needs a Wilson-angle-dependent positivity restriction;
2. the quartet cancellation needs an unregistered continuous boundary term;
3. no global Real/Pfaffian orientation exists;
4. the anomaly/inflow calculation violates particle triality;
5. the local Ward identity permits `w^2H^\dagger H`; or
6. electroweak breaking appears only after retuning the serialized inputs.

A stop is informative: it says which additional geometric structure a true
successor must derive.

## 7. Current decision

Proceed with the Route-H Wentzell common-regulator completion, the v2
lepton boundary sign convention (now decided at successor level, with the
frozen synthetic Card certified zero-free in both sectors at real
momentum, the complete v2 neutral atlas done and the origin classified as
required active physics) and the graph
Real/eta completion in parallel.  Do not yet integrate a claimed Higgs
potential and do not yet infer the electroweak scale.  The next decisive gauge
object is the representation-resolved common continuum regulator plus the
stratified residual measure; the local quartet algebra, transverse Card
template, cap normalization and q=0 ranks are already separate passes.  The
next decisive topological object is the extension of the now-explicit flat/
liftable `2 pi` closing map to the complete doubled graph domain and the
evaluation of its relative mod-two index and cornered Pfaffian/eta transport
with one equivariant regulator; the topology-general endpoint anomaly and the
localized continuous anomaly have passed only at their stated scopes.  The
minimal `E6` outer/Real corner is no longer a completion candidate unless a
genuinely different chiral embedding or index construction is supplied.

The programme is therefore neither rescued nor rejected at this point.  It
has moved from an underdefined dynamics problem to two sharp tests that can
fail without any fitting freedom.  The neutral test has now produced its first
decisive negative for the frozen synthetic Card: its characteristic has
genuine, classified tachyonic double zeros at the Wilson endpoints in all nine
residual strips, and its charged characteristic has certified real zeros as
well.
