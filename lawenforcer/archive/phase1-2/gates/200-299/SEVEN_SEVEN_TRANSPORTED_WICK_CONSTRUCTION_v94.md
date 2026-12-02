> # PARTLY STALE — the compact-resolvent hypothesis is not supplied (sc224)
> **Withdrawn:** the applicability of this branch to the actual density sector.
> The one-dimensional conformal compactification does not give compact
> resolvent on the unquotiented `SL(4,R)/SO(4)` Plancherel fibre, so every `Tr`
> below must be replaced by a semifinite trace `tau`. **Stands:** the theorem
> under its stated hypothesis, and — per the sc225 advance below — the
> constructed `tau` replacement for the committed scalar-spherical vacuum
> density. **Successor:** `SEVEN_SEVEN_PLANCHEREL_RESOLVENT_OBSTRUCTION_v94.md`.

# Transported Wick functional calculus: compact-resolvent branch

> **sc224 correction (2026-07-14).**  The theorem in this note is valid under
> its stated compact-resolvent hypothesis, but the one-dimensional conformal
> compactification does not supply that hypothesis for the unquotiented
> `SL(4,R)/SO(4)` Plancherel fibre.  In the actual density branch every `Tr`
> below must be replaced by a rigorously constructed semifinite trace `tau`,
> with `tau`-compact resolvent and a Breuer--Fredholm APS calculus.  See
> `SEVEN_SEVEN_PLANCHEREL_RESOLVENT_OBSTRUCTION_v94.md`.

> **sc225 advance (2026-07-14).**  The replacement is now constructed exactly
> for the committed scalar-spherical vacuum density: the Plancherel multiplier
> algebra has a faithful normal semifinite trace, the product vacuum square has
> `tau`-compact resolvent, and the `tau`-trace beta identity holds for
> `Re z>7`.  The off-vacuum theorem below promotes conditionally once the
> family is affiliated with the same algebra and a uniform semifinite APS
> calculus exists.  The missing physical input is the full spinor K-type
> Plancherel lift, not the scalar beta integral.  See
> `SEVEN_SEVEN_SEMIFINITE_PLANCHEREL_PROMOTION_v94.md`.

## 1. Surviving object

Let `A_tau` be the fully GHP-rotated spatial square on an additionally compact
or compact-quotient thirteen-dimensional spatial bundle.  Assume, for `tau`
in a connected
parameter neighbourhood:

1. the APS graph domain is fixed;
2. `A_tau` is an invertible parameter-elliptic operator of order two with
   compact resolvent;
3. the spectrum stays in one positive sector and the negative real ray is a
   common Agmon cut;
4. `tau -> A_tau` is a holomorphic type-(A) family;
5. the standard sectorial APS heat/complex-power calculus applies uniformly.

Define

```text
C(z) = Gamma(z-1/2)/(2 sqrt(pi) Gamma(z)),
zeta_F^tr(z;tau) = i C(z) Tr A_tau^(1/2-z).
```

The superscript `tr` means **transported Wick**, not ordinary trace.  Initially
this is an honest trace for `Re(z)>7`.

## 2. Operator beta integral

For `Re(z)>1/2`, the scalar identity

```text
integral_R (xi^2+lambda)^(-z) dxi/(2 pi)
 = C(z) lambda^(1/2-z)
```

is holomorphic in `lambda` on the plane cut along the negative real ray.
Applying the same holomorphic function to `A_tau` gives

```text
integral_R (xi^2+A_tau)^(-z) dxi/(2 pi)
 = C(z) A_tau^(1/2-z).
```

In the infinite-dimensional problem the equality is first interpreted in the
appropriate operator topology and becomes a trace-norm identity once
`Re(z)>7`.  Multiplying by `i` is the transported vacuum Wick polarization.

This construction works for non-normal sectorial operators; it does not use an
eigenvector basis or a Riesz basis assumption.

## 3. Why it is path-independent

The principal complex power is defined by a Dunford contour around the common
positive sector:

```text
A_tau^q = (1/(2 pi i)) integral_Gamma lambda^q
          (lambda-A_tau)^(-1) dlambda,
q=1/2-z.
```

Because the cut and contour class are fixed, this is a single-valued
holomorphic function of the endpoint operator `A_tau`.  Kato transport may
permute eigenvalues or rotate bases inside colliding clusters, but the total
trace of a holomorphic function is symmetric in the cluster spectrum and does
not retain those labels.  Consequently:

- conjugate eigenvalues may braid without changing the value;
- bounded similarities leave the trace invariant;
- homotopic parameter paths with the same endpoint give the same density;
- no individual time-frequency contour has to be selected mode by mode.

This is the main unlock: Kato transport is needed to control domains and local
clusters, but not to define the final total transported density.

## 4. Conjugate-pair collision

For the obstruction block

```text
A_b=m^2 I+i b sigma_x,
```

the transported density is

```text
i C(z)[(m^2+ib)^(1/2-z)+(m^2-ib)^(1/2-z)].
```

It is continuous and even in `b`, equals `2i C(z)(m^2)^(1/2-z)` at the vacuum,
and has zero first derivative there.  This differs deliberately from the
single real-axis boundary integral of script 214, whose upper and lower modes
receive opposite Wick phases and whose boundary/vacuum limits do not commute.

## 5. Holomorphic variation

For `q=1/2-z`, trace cyclicity in the initial convergence half-plane gives

```text
d/dtau Tr A_tau^q
 = q Tr(A_tau^(q-1) dot(A_tau)).
```

For

```text
A_tau=A_0+tau Q_1+tau^2 Q_0,
```

this becomes

```text
d/dtau zeta_F^tr(z;tau)
 = i C(z)(1/2-z)
   Tr[A_tau^(-1/2-z)(Q_1+2 tau Q_0)].
```

At `tau=0`, the audited channel identities can therefore be applied directly
to this analytic first variation.  Unlike the single real-axis object, no
discontinuous conjugate-pair phase enters.

## 6. Trace thresholds

In thirteen spatial dimensions:

- `A_tau^(1/2-z)` has pseudodifferential order `1-2z`, hence is trace class for
  `Re(z)>7`;
- its first variation against order-one `Q_1` has order `-2z`, hence is trace
  class already for `Re(z)>13/2`;
- the relative difference is obtained by integrating this derivative in
  `tau`, so it has the same relative half-plane.

The earlier spatial resolvent-difference target `S_p`, `p>13/3`, is compatible
with this contour construction but is not used as a substitute for the fixed
spectral cut.

## 7. Meromorphic continuation and residues

Under the standard parameter-dependent sectorial APS calculus, the trace has
the meromorphic continuation supplied by the spatial heat/complex-power
expansion.  The transported density multiplies every resulting Euclidean
coefficient by `i`.  Since `Q_1` and `Q_0` are lower order, they do not alter
the order-two principal symbol or the leading heat coefficient `A_13`.
Therefore

```text
Res_(z=7) zeta_F^tr(z;tau)
 = i A_13/(sqrt(4 pi) Gamma(7)).
```

Lower residues may vary holomorphically with the off-vacuum coefficients.
APS boundary logarithms, if present in a chosen realization, must be retained
according to the boundary calculus rather than silently discarded.

## 8. Exact status

This closes the abstract compact-resolvent **transported Wick density**
under the five fixed-cut sectorial assumptions in section 1.  It does not turn
that object into the real-axis boundary value of a non-self-adjoint Lorentzian
operator.

The remaining promotion work is now concrete:

1. verify the five assumptions for the actual full bundle family, not only the
   finite/model atlas;
2. prove the uniform trace-norm bounds in the APS parameter calculus;
3. fix the conformal compactification/state and fibre-spin multiplicity;
4. on the unquotiented Plancherel branch, first construct the semifinite
   algebra/trace, Breuer--Fredholm boundary family and `tau`-trace-norm
   calculus; then decide whether this transported Wick density is accepted as
   the programme's nonperturbative Lorentzian spectral object.

Script 217 subsequently resolves the fixed-domain issue locally.  The Kato
polar unitary trivializes every uniformly gapped APS patch without changing
the transported trace.  At a tangential zero crossing, however, exact APS
jumps and the global construction must declare either finite crossing-packet
isolation or a spectral section.  See
`SEVEN_SEVEN_APS_DOMAIN_TRIVIALIZATION_v94.md`.

Script 218 closes the family-index part of that fork on every individual Wick
path.  Since the path base is `[0,1]`, its `K^1` obstruction vanishes and a
continuous spectral section always exists.  Exact APS can be matched at both
invertible endpoints precisely when
`sf(B)=ind(P_0,Pi_0)-ind(P_1,Pi_1)=0`.  The primitive E6 determinant-active
family has the required charge-conjugate cancellation.  The same conclusion
is not yet available for the full 13D family because its conformal/fibre-spin
tangential blocks are unspecified.  See
`SEVEN_SEVEN_PATHWISE_SPECTRAL_SECTION_v94.md`.

Script 219 computes the bulk correction carried by one changed boundary mode.
On the product collar its full normal tower gives
`det_R/det_D=a+m coth(m ell)`, with relative heat constant `1/2` and therefore
a boundary normalization scale.  The associated transported relative density
starts at `Re z>1/2`.  Opposite flips of identical charge-conjugate collars
cancel the full correction and scale anomaly, not merely the spectral-flow
integer.  See `SEVEN_SEVEN_COLLAR_DETERMINANT_CORRECTION_v94.md`.

Script 220 adds lower-order collar terms.  The variation is the Poisson
quadratic form, and a defect confined to the finite crossing packet produces a
holomorphic Fredholm determinant after the packet/complement Schur reduction.
Its normalization scale cancels between opposite flips.  A mismatch persisting
over the full 12D boundary is not automatically trace class: the natural
orders `-1` and `-2` are insufficient.  See
`SEVEN_SEVEN_DTN_MISMATCH_v94.md`.

Script 222 performs the complete high-energy symbol audit. Exact
antiunitary equivalence of the full collar boundary problems is sufficient to
intertwine the Poisson, DtN and Robin matching operators exactly. Matching
only the principal symbol is not sufficient: on the 12D boundary the twelve
layers `q_0,...,q_-11` must also cancel. The current action-level Majorana
result and primitive-E6 crossing pairing do not prove that identity for the
unwritten conformal/fibre-spin blocks. See
`SEVEN_SEVEN_DTN_SYMBOL_AUDIT_v94.md`.

Script 223 supplies the missing formal post-GHP intertwiner.  The explicit
quaternionic antiunitary on the Euclidean `Cl(14)` module covers the conformal
gamma, fibre-spin connection and all five Dirac channels.  It transports the
complete collar, square, DtN and Robin/APS-shadow functional calculus, with
the full-symbol rule `xi -> -xi`.  Hence the twelve sc.222 high-energy layers
cancel for an actual charge-conjugate geometric collar.  Script 224 then shows
that the unquotiented Plancherel fibre cannot supply an ordinary
compact-resolvent tangential family.  On the actual density branch the
remaining promotion must be formulated with `tau`-compact resolvent and a
semifinite crossing/domain ledger.  See
`SEVEN_SEVEN_POST_GHP_COLLAR_CONJUGATION_v94.md`.

Script 224 proves the global operator-category obstruction and separates the
two surviving branches.  An added compact quotient retains the ordinary APS
machinery but changes the geometry.  The unquotiented route retains the
Plancherel coefficients and requires a model-specific semifinite von Neumann
algebra, Breuer--Fredholm APS family and `tau`-transported Wick calculus.  See
`SEVEN_SEVEN_PLANCHEREL_RESOLVENT_OBSTRUCTION_v94.md`.

## 9. Verification

`scripts/216_transported_wick_functional_calculus.py` checks conjugate-pair
continuity, braiding and similarity invariance, the operator beta integral for
normal and non-normal blocks, two-path independence, the noncommutative trace
derivative, the thirteen-dimensional thresholds, and the leading residue.
`scripts/217_aps_domain_trivialization.py` verifies the local fixed-domain
promotion and the crossing fork.
`scripts/218_pathwise_spectral_section.py` verifies the vanishing path
obstruction, the endpoint-defect identity, and paired/unpaired crossing models.
`scripts/219_collar_relative_determinant.py` verifies the complete one-mode
normal tower, boundary scale anomaly, and conjugate-pair cancellation.
`scripts/220_dtn_mismatch_fredholm.py` verifies the lower-order Poisson
variation, finite-packet Fredholm factor, Schur reduction and full-boundary
Schatten obstruction.
`scripts/222_dtn_symbol_conjugation_audit.py` verifies the frozen symbol
hierarchy, exact and broken matrix intertwiners, twelve-layer threshold and v94
scope guards.
`scripts/223_post_ghp_collar_charge_conjugation.py` verifies the post-GHP
Clifford real structure, all five channels, cotangent reversal, chirality
exchange, complete collar identities and sectorial square-root calculus.
`scripts/224_plancherel_compact_resolvent_obstruction.py` verifies the
continuous multiplication model, noncompact-resolvent sequence, distinction
between ordinary trace and Plancherel density, semifinite threshold model and
the sc224 manuscript guards.
`scripts/225_semifinite_plancherel_promotion.py` verifies the canonical
multiplier trace, vacuum `tau`-compact resolvent, 13-dimensional density,
`tau`-beta identity, finite-`tau` APS packets, real semifinite spectral flow and
the scalar-spherical/spinor-lift scope guards.
