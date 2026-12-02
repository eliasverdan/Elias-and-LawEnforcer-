# Gate 761B full Wilson-potential assembly protocol v1

Date: 2026-09-01; updated 2026-09-02  
Status: **noncanonical preregistration; not yet executable**  
Canonical files changed: none

## 1. Question

Once the physical Wentzell--BFV gauge superdeterminant, corrected neutral
Pfaffian and charged response functions have all passed their own domain and
gap tests, does their no-fit sum generate an interior electroweak-breaking
minimum for the Wilson-line/metric-section angle?

This protocol fixes the sum before that question is evaluated.  The
high-scale Majorana defect is allowed to affect the Wilson potential through
its neutral fermion determinant.  It is not an additional electroweak Higgs.
The minimal `E6` outer/Real-corner candidate has now failed: its faithful-SM
`Z4` relaxation has a mirror/wrong `27` spectrum and permits but does not
activate Majorana mass.  This protocol therefore assumes either a genuinely
different chiral index/embedding or an explicitly declared EFT Majorana
datum; it does not use the failed corner as a derivation.

## 2. Dimensionless convention

Let

\[
 x=pL_H,
 \qquad \widehat V(\theta)=L_H^4[V(\theta)-V(0)],
\]

where `L_H` is the frozen long-edge length and every response engine is called
with the same dimensionless `x`.  With four-dimensional Euclidean angular
integration,

\[
 \widehat V(\theta)
 ={1\over8\pi^2}\int_0^\infty x^3\,\Xi(x,\theta)\,dx.          \tag{1}
\]

Every sector response below is already subtracted at `theta=0`.  No absolute
vacuum-energy constant is included.

## 3. Frozen fermion counting

Define the engine-level logarithmic response ratios:

- `R_e`: the complete three-family `Q=-1` charged response;
- `R_u`: the complete three-family response for one colour in `Q=+2/3`;
- `R_d`: the complete three-family response for one colour in `Q=-1/3`;
- `R_N`: the corrected native-sign neutral Nambu log-Pfaffian magnitude.

The fermion contribution to the real parity-even integrand is frozen as

\[
 \boxed{
 \Xi_F=-2R_e-6R_u-6R_d-R_N .}                                \tag{2}
\]

Reasons:

1. a charged four-dimensional Dirac tower has two physical spin states,
   giving `-2` for the one-spin first-order response;
2. each coloured response has the same spin factor and three colours,
   giving `-6`;
3. `R_N=log|Pf A_N(theta)|-log|Pf A_N(0)|` already contains the Nambu and
   spin doubling, so its Grassmann weight is `-1`, not `-2`; and
4. the three family dimensions are already inside each engine matrix and are
   not multiplied again.

The free/bare anchor must reproduce equal charged-lepton and neutral weights
when their boundary and Majorana contacts are removed.  This is the required
regression test against a hidden factor of two.

More explicitly, the engine conventions must obey

\[
 R_N^{\rm bare}=2R_e^{\rm bare},\qquad
 -R_N^{\rm bare}=-2R_e^{\rm bare}.                         \tag{3}
\]

The first equality is not a fitted normalization: it follows because the
neutral engine explicitly duplicates the two Euclidean spin components before
taking its Pfaffian, whereas the charged engine returns the reduced
first-order block.  The second equality proves that (2) assigns the same
physical Dirac weight to the number-conserving neutral and charged towers.
`audits/GATE761B_FERMION_WEIGHT_ANCHOR.py` is the frozen direct-engine
regression test.  This engine-level convention should not be mixed with a
notation in which `rho` has already been replaced by a squared determinant;
that is the source of otherwise apparent extra factors of `1/2`.

## 4. Gauge counting

The gauge engine must return the full physical, already ghost-reduced
effective-action response

\[
 R_G={3\over2}\log{\det'{\mathbb L}_T(\theta)
                         \over\det'{\mathbb L}_T(0)}
       +{1\over2}\log{\det' L_{\rm coex,C}(\theta)
                         \over\det' L_{\rm coex,C}(0)}
       -{1\over2}\log{\det' L_{\rm gh}(\theta)
                          \over\det' L_{\rm gh}(0)},           \tag{4}
\]

where each determinant is taken over the **complete coupled real generator
block** before distinct invariant blocks are summed.  At nonzero Wilson angle
the electroweak directions are one coupled block and may not be evaluated
component by component; representation multiplicity is already inside that
block.  Blocks which remain identical and unmixed may be multiplied only by
their independently counted real multiplicity.

The factor `3/2` counts the three four-dimensionally transverse components.
The coexact factor is physical and is not removed; the final ghost
half-factor is what remains after one half of the complex ghost determinant
cancels the exact bosonic scalar.  At finite nonzero-mode cutoff, the
auxiliary sector must use Gate 695's full unit-Jacobian sheared thimble
`b=y-i sqrt(lambda)a_L/(xi mu_B)` together with
`mu_B dy/sqrt(2 pi)`; the phrase `B=i b` alone is not the convergent joint
cycle.  Its paired pushforward must not be inserted again after Schur
reduction.  Extending that statement through residual-BV rank changes remains
a prerequisite.

This factorization is now derived as a local free/background-flat Abelian
nonzero-mode template in
`audits/GATE761B_FULL_WENTZELL_BFV_OPERATOR_AUDIT.md`.  The raw transverse
representation assembly now exists in
`audits/GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY_AUDIT.md`: one coupled
`47 x 47` electroweak template plus separate octet and leptoquark templates.
It is not yet an executable full-Card response.  The synthetic Card does not
resolve its opaque `generator_trace_convention="synthetic"`.  A no-fit
standard-representation-trace sidecar now resolves the charge/Gram,
coordinate and charged-realification maps for a **successor fixture**; its
relative cross-factor trace scale is an explicit natural convention, not a
parent-derived number.  The Card's normal blocks are action forms rather than
shears, but the conversion `Z=O B^{-1}N_perp B^{-1}O` is derived and the
frozen graph fixes `O_J=diag(+short,-long)`.

The exact/coexact/ghost and retained-`B` algebra now passes on every fixed
nonresidual graph stratum, and the q=0 cochain ledger fixes
`(h0,h1)=(9,1)` generically and `(12,4)` at enhancement, with orbit-Jacobian
shape `C|sin(theta)|^3`.  What remains is the scalar residual-BV/Haar and
collective-coordinate pushforward through that rank jump and the interacting
background Ward identity.  The complete free-flat gauge quartet now shares
one representation-resolved finite regulator.  Its physical-`Q` transverse
and reduced-coexact operators have mesh-independent norm-resolvent, spectral
and fixed-positive-`t` heat limits, uniformly in `q>=0`.  The physical `Q`
cap is an exact action-derived determinant ratio at finite mesh, but the
mesh-uniform relative `t->0` estimate needed to interchange the continuum
limit with the determinant integral has not been proved.  An independent
discrete Forman/contour theorem would also close that precise gap.

The assembler therefore accepts exactly one finalized `R_G`; it must not
attach the old universal `3/2` multiplier to a new full-quartet determinant.
Conversely it must not delete the physical coexact Wentzell response.  The
gauge contribution is

\[
 \Xi_G=R_G.                                                   \tag{5}
\]

## 5. Complete integrand

After the gauge protocol freezes the definition of `R_G`, use only

\[
 \boxed{\Xi=R_G-2R_e-6R_u-6R_d-R_N.}                          \tag{6}
\]

No sector-dependent normalization may be changed after inspecting
`V(theta)`.  The Pfaffian eta phase is not inserted into the real magnitude
by hand, but the potential is not called physical unless the global
Pfaffian-line/triality audit has licensed the determinant over the entire
Wilson loop.

## 6. Integration and ultraviolet certificate

Use a fixed change of variables, for example

\[
 x={t\over1-t},\qquad t\in[0,1),                              \tag{7}
\]

or a preregistered panel split in `x`.  Evaluate two nested quadrature orders
and two distinct ultraviolet cutoffs.  A pass requires:

1. common pointwise `theta=0` subtraction before summing sectors;
2. analytic or interval control of every chart switch and zero-mode limit;
3. an explicit uniform tail bound, not only a small value at selected
   momenta;
4. agreement of the nested integrals within the frozen tolerance;
5. exponential or otherwise integrable large-`x` Wilson dependence; and
6. no fitted local polynomial counterterm in `theta` or `w`.

The local Ward identity is tested separately: a finite nonlocal Wilson
functional does not license a local `w^2 H^dagger H` operator.

Expected massless or residual modes at the isolated point `x=0` are not a
failure of this integral.  They must be factored in the native determinant or
Pfaffian convention,

\[
 \rho(x,\theta)=x^{r(\theta)}\widehat\rho(x,\theta),
\]

with the null space and integer order `r` explicitly identified and the
reduced factor bounded away from zero.  Since `x^3 log x` is integrable, the
correct spectral gate is “no unexpected zero for `x>0` plus a certified IR
factorization,” not literal nonsingularity on the closed half-line.  A failed
positive-momentum point may not be skipped, and differentiating the potential
still requires a uniform factored derivative bound.

The later neutral calculations now prove this structure throughout the full
strip `0<=q<=0.03`, `0<=theta<=pi`: the origin is the unique zero,
`det X24(q,0)=q^6F(q)` with `F` nonzero, and the six-light-direction Schur
block has the exact two-variable factorization `qA+theta^2B`.  The later
Schur continuation closes the complete `8<=q<=11` bridge.  A pole-free native
third-chart pass then certifies 3,520 of the former 33,766 residual cells,
raising the compact `0.03<=q<=8` coverage to `99.40099716186522%`.  The
remaining `0.5990028381347573%` is 30,246 cells in the same nine q-strips; the
fourth strip now starts at `q=4.6026318359375`.  These cells are unknown, not
zero evidence.

The next projective pilot constructs an exact bounded `48 x 48` BFV/Forman
characteristic `Khat`, removes the common positive transfer grading before cap
assembly, and preserves the native zero set through the fixed positive
determinant multiplier `det(E)^(-4)`.  Selected parents in strips 1--5 respond,
whereas selected parents in strips 6--9 remain open.  It is only a bounded
pilot: it did not run the official atlas and changes none of the coverage,
area or cell counts above.

An ordinary matrix-valued `u=sin^2(theta/2)` descent of the selected fixed
`46+2` and `44+4` Schur charts fails on strip 6.  The residual matrices carry
nontrivial signed reflection/`2 pi` transitions and the same charts have an
`u=0` pole.  This is a chart obstruction, not a physical zero and not a no-go
for determinant, invariant, projective or twisted descent.  The next target is
the scalar `det Khat`: prove reflection/`2 pi` symmetry and finite even
trigonometric degree, then certify it as a polynomial in `cos(theta)` using
overlapping regular Schur charts away from poles.  A transition-covariant
twisted two-mode proof remains the alternative.  Brute execution of the full
atlas and an ordinary fixed-chart `u` matrix are not licensed.  This does
**not** close the remaining compact strips, the full determinant or the
Minkowski residue/normalizability classification.

The scalar route has since been executed: `det Khat` descends exactly to a
polynomial of degree at most six in `cos(theta)`, but its depth-one pilot
certifies no parent and the correlated-`q` second jet shows that a leaf
theorem would need a uniform third-derivative bound.  The frozen jets carry
the double-root signature `f f''/f'^2=1/2`, and the residual-strip double-zero
certificate finds, at the exact Wilson endpoint `theta=pi`, an exact block
decomposition of the native block whose twin `6 x 6` determinant changes
certified real sign across every one of the nine residual strips (strips 7--9
also at `theta=0`).  The realness lemma is proved, so each strip contains a genuine double zero
of the neutral characteristic, classified as a spacelike (tachyonic) pole of
the boundary two-point function driven by the long-edge lepton junction
response; at 40 digits the strips do not extend into the interior, and the
charged characteristic has certified real zeros too.  For this protocol the consequence is direct: the neutral
engine has an "unexpected zero for `x>0`" on the `theta=pi` boundary of the
frozen synthetic Card, so the spectral gate above fails outright for this Card in
both sectors, and refinement of the atlas is no longer the route to a pass.

The high-scale firewall also has a separate model-level prerequisite.  The
uniform response theorem in
`audits/GATE761B_UNIFORM_HIGH_SCALE_RESPONSE_DECOUPLING_AUDIT.md` proves
potential and curvature decoupling under H1--H6.  The later sidecar
`audits/GATE761B_NOFIT_LARGE_W_SCALING_FAMILY.json` now predeclares one
no-fit candidate trajectory before examining the minimum.  It is a
regularity-motivated successor choice, not an action-derived or parent-forced
family, and its fixed Card cutoff does not control the formal infinite-`W`
limit.  The later residue audit proves the classical physical-Schur input
`zeta_H^tree>=2` on this unchanged trajectory.  Before a physical Higgs
curvature is quoted, the engine must still test complete response convergence
and show that the fully renormalized BRST-invariant residue retains a uniform
positive lower bound.  A failure rejects the candidate; its scaling powers
may not be revised after seeing the Higgs result.  The H6 obstruction audit
shows that constant-holonomy determinant data cannot identify the
renormalized `p^2` coefficient at all, so the engine must include the
derivative-background pilot with finite-cutoff Slavnov--Taylor checks before
any Higgs curvature is quoted.

## 7. Symmetry and domain tests

Before minimization, require for the complete sum:

\[
 \widehat V(0)=0,
 \quad \widehat V(-\theta)=\widehat V(\theta),
 \quad \widehat V(\theta+2\pi)=\widehat V(\theta),             \tag{8}
\]

within certified numerical errors.  Every sampled point must also lie on the
same positive gauge domain, neutral Pfaffian chart/orientation and pole-free
fermion domain.  A failed point is not skipped.

## 8. No-fit breaking decision

Only after sections 3--7 pass, locate all stationary points on
`theta in [0,pi]` using interval or bracketed derivative tests.  An
electroweak-breaking pass requires:

1. a global minimum `0<theta_star<pi`;
2. a strictly positive certified curvature at that minimum;
3. a positive distance from every kernel zero and unwanted pole;
4. stability under both registered quadrature refinements and cutoffs; and
5. persistence on a nonzero open ball of the already-admissible Card
   coordinates, without choosing its centre from observed electroweak data.

If the minimum is at `0` or `pi`, or appears only after a coefficient change,
the no-fit breaking test fails.  Such a failure is not repaired by adding a
local Higgs mass.

## 9. Stop line

This protocol remains `NOT EXECUTABLE` until all of the following exist:

- the now-integrable fixed-angle low- and high-momentum tails of the free-flat
  continuum-first Gaussian logarithm completed by joint-angle control,
  promoted to the non-Abelian Ward identity and stratified residual measure,
  or replaced
  by a genuinely common covariant 4D+5D regulator/subtraction; the
  integrate-first order that fails on all four certified meshes is not yet
  licensed;
- a physical corrected neutral engine with the now-certified full low-`q`
  punctured strip and exact origin factors, plus a classification of the nine
  stored compact q-strips in `0.03<=q<=8`, which contain genuine double zeros of the characteristic at
  `theta=pi` (and `theta=0` for strips 7--9), classified as unwanted spacelike
  states; the stop clause of section 8 is triggered for the frozen synthetic
  Card, and the charged characteristic has certified real zeros as well; the
  sign-anchor audit shows these follow from the domain map's uniform Wentzell
  sign for right-handed sources, under which no positive Card can pass, so
  this protocol needs the sign convention decided and then a domain-stable
  Card before it can become executable.  **Status 2026-09-02:** the sign
  convention is decided at successor level by
  `audits/GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.md`, and under it the
  frozen synthetic Card is certified zero-free in both sectors at real
  momentum (charged: kernel inertia `(6,6)`, gap `>=0.01145`; neutral: twin
  pencils positive definite at both Wilson endpoints, dip-free interior).
  The spectral-gate item of this bullet is now fully met for that Card:
  the v2 interval atlas certifies the complete punctured domain `q >= 0`
  (`audits/GATE761B_NEUTRAL_V2_ZERO_EXCLUSION_ATLAS_AUDIT.md`) and the origin
  null space is classified as required active physics
  (`audits/GATE761B_NEUTRAL_V2_ORIGIN_NULL_SPACE_CLASSIFICATION_AUDIT.md`);
  the neutral engine used by the assembly must import the v2 convention
  module rather than the v1 polarizations;
- a globally licensed Pfaffian orientation/eta prescription (**status
  2026-09-03:** the physical spectral-flow term is zero for both lepton
  sectors under v2, `audits/GATE761B_V2_FERMION_PFAFFIAN_LINE_AUDIT.md`; the
  regulator/eta representative remains): the abstract
  even-crossing pairing lemma is conditional, the mixed split-`Z3` neutral
  census prevents a representation-only excision, and the exact
  `w1(Pf)=ind2(relative)` still requires the full equivariant graph domain,
  face/corner data, regulator and eta/CS calculation; and
- a common regulator/subtraction contract for every sector (**status
  2026-09-03:** `audits/GATE761B_COMMON_REGULATOR_CONTRACT_v1_NONCANONICAL.md`;
  lepton sectors certified to need none, gauge sector declared
  continuum-first with the joint low-`q`/enhancement limit closed for the
  free-flat quartet, `audits/GATE761B_GAUGE_ENHANCEMENT_ANGLE_JOINT_LIMIT_AUDIT.md`,
  and the non-Abelian Ward obligation open; coloured sectors not run;
  **2026-09-03:** coloured sectors run under v2 in the fermion derivative-background
  pilot and zero-free at grid level, kernel inertia `(6,6)`, gap `3.6e-3`); and
- verification that the predeclared no-fit large-`W` candidate satisfies the
  complete response and Higgs-residue hypotheses in a regulator valid along
  the family, if high-scale insulation is claimed (**status 2026-09-03:**
  lepton H1--H5 pass with measured constants and first-order convergence of
  the lepton relative integrals, `audits/GATE761B_V2_LARGE_W_FERMION_RESPONSE_HYPOTHESES_AUDIT.md`;
  H6 and the gauge responses remain; **2026-09-03:** the derivative-background
  pilot `audits/GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_AUDIT.md` gives a
  raw `zeta_1` of `theta_0=0.71`: `-0.748`, `theta_0=1.37`: `-0.713` at the grid cutoff with a `theta`-blind linear
  cutoff term that renormalizes `k_long`, and `+0.009`, `+0.043` after subtraction at
  `mu* = 1/L`, i.e. `zeta_H` = `2.009`, `2.043`; exact finite-cutoff Slavnov--Taylor
  checks; Nielsen control, the full Card and a common matching scheme remain;
  **2026-09-03, fermion sectors:** `audits/GATE761B_FERMION_DERIVATIVE_BACKGROUND_PILOT_AUDIT.md`
  runs all four fermion blocks in the same construction and scheme under v2,
  with the `k^2` coefficient read in the shift-invariant connected form (a
  scheme requirement: the sharp cutoff alone carries an `O(Lambda^3 k^2)`
  routing artefact from the `|p|` Wentzell pieces); `zeta_1^F` = `-0.0141`,
  `-0.0095` at `mu*`, `W`-independent, no linear cutoff term; the gauge pilot
  re-read in the connected form on four meshes gives `zeta_1^G` = `-0.265`,
  `-0.230` at `mu*` (superseding `+0.009`, `+0.043`), so the combined pilot
  value is `zeta_H` = `1.721`, `1.761`, positive and `W`-independent; Nielsen
  control not established (the frozen coexact Wentzell term breaks the
  `xi`-family, the bulk quartet is exactly Ward intertwined); **2026-09-04:**
  the junction boundary term is derived, `audits/GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_AUDIT.md`:
  the consistent quartet is exactly Ward intertwined and `xi`-independent, the
  gauge Wilson response is `R_G = 3/2 W_T + const`, and the frozen `C` term is a
  gauge-fixing artefact; **2026-09-04:** the exact lattice quadratic action,
  `audits/GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_AUDIT.md`, replaces the
  assembled Hessian entirely and is verified by finite-amplitude gauge invariance
  and by `gamma_2(0) = V''/4` exactly `xi`-independent; the subtracted gauge residue
  is `+0.014/-0.042` and `-0.003/-0.076`, giving `zeta_H` within `4%` of `2` and
  superseding `1.72, 1.76`; `zeta_1` is an off-shell gauge-dependent quantity whose
  `xi`-spread matches its own size, and the leading-order Higgs mass does not involve
  it; **2026-09-07:** that certificate's mode Hessian is found non-Hermitian at `O(eps k)`
  (curvature bilinears completed within the block instead of across the block pair) and
  corrected, `audits/GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_AUDIT.md`: raw `zeta_1^G` = `-0.365, -0.341` (`theta_0 = 0.71`, `xi = 1, 3`) and `-0.350, -0.332` (`1.37`); tail `c` = `-0.431, -0.695`; subtracted at `mu* = 1/L`: `-0.154, +0.001` and `-0.138, +0.010`; `zeta_H = 2 + zeta_1^G + zeta_1^F` = `+1.832, +1.987` and `+1.853, +2.000`; family point `W = 4 W_0` `W`-independent to `0.1%`; meshes `{6, 12, 18, 24}`, `80`-point quadrature; integrate-first raw values by mesh (`theta_0 = 0.71`, `xi = 1`, `k = 0.1`): `-0.480`, `-0.410`, `-0.388`, `-0.378`; the `zeta_H`-within-`4%` statement is withdrawn;
  the Nielsen test: the `4 x 2` momentum rule the first-round protocol used is not converged (off by `0.18` in raw `zeta_1^G` at `nl = 6`, reversing the sign of the `xi`-difference; the `5 x 4` rule is within `0.014` of `8 x 8`), so on the `80`-node rule the raw `xi`-difference `zeta_1(xi=3) - zeta_1(xi=1)` is `+0.036` (`nl = 6`), `+0.029` (`nl = 12`) with a `theta`-spread of `0.031`, and the subtracted `xi`-difference is a `theta`-blind constant `+0.182` -> `+0.167` -> `+0.155`/`+0.148` (continuum-first at `theta_0 = 0.71`/`1.37`, raw difference only `+0.025`/`+0.018`): the gauge dependence of the subtracted residue is the gauge dependence of the sharp-cutoff power divergence that the scheme subtracts. Under a sharp four-momentum cutoff the identity acquires a `theta`-blind gauge-dependent constant, so the circle-average criterion is undecidable and its FAIL at every rule and mesh is not evidence against the identity; clause B' must be supplemented by a finite renormalisation condition on the kinetic term before `zeta_1^G` can be quoted across gauges; coloured sectors zero-free under v2 at grid
  level; the exact `q = 0` fibre drops out of the density,
  `audits/GATE761B_GAUGE_ZERO_FIBRE_EXCISION_AUDIT.md`).

The next implementation may import the frozen sector engines but may not edit
them in place.  It must record all dependency hashes and exit nonzero on any
failed prerequisite.
