# Two-track dynamics pivot workplan (v94)

**Commissioned:** 2026-08-27 by the author's instruction to pursue the two
recommended tracks.  **Starting gate:** 736.  This workplan is deliberately
split into one low-risk theorem track and one high-risk discovery track.

The metric bundle is used here as a constraint on admissible representations,
topology, deck grading and local operators.  It is not asked to generate the
physical principal bundle, connection, matter fields, action, Hilbert/Krein
polarisation, state or matching data.  Those inputs remain governed by
`E1-PHYS` and `S1-SA` in `canon/FOUNDATION_CONTRACT_v94.md`.

Neither track claims to close `S3-LOR` or the full `S5-BVOPEN`.  A successful
Track A result is a fixed-background local or boundary-relative quantum-field
theorem.  A successful Track B result is evidence for a new time-dependent
selection mechanism after its own premises are declared.

## Track A -- metric-constrained local quantum EFT

### Gate 736 -- deck-resolved local BRST cohomology

**Question.**  In the Gate-697/699 fixed-metric, dimension-at-most-four,
background-Lorenz-gauge Pati--Salam theory, what do the local BRST groups at
ghost number zero and one permit after the exact deck `Z_3` grading is imposed?

**Required output.**

1. State the field content, engineering dimensions, Pati--Salam
   representations and deck charges used in the census.
2. Separate the continuous-gauge BRST complex from the finite deck grading.
3. Classify the relevant representatives of `H^0_4(s|d)` up to equations of
   motion, BRST-exact terms and total derivatives, at least to the resolution
   needed to decide the committed mass/Yukawa texture claims.
4. Classify the possible `H^1_4(s|d)` gauge-anomaly representatives and verify
   their coefficients vanish for the committed chiral matter content.
5. State exactly which texture zeros and charge-selection statements are
   stable under every admissible symmetry-preserving finite renormalisation,
   and which numerical relations remain independent matching data.

**Exit P -- protected.**  Every registered forbidden operator is absent from
the deck-neutral local cohomology, while the continuous gauge anomaly class
has zero coefficient.  The corresponding zeros are perturbatively stable in
the declared local EFT.

**Exit D -- demotion.**  An independent symmetry-allowed counterterm exists
for a claimed relation.  That relation is demoted immediately to matching
data; no naturalness or loop-smallness argument rescues it.

**Exit O/X.**  The committed charges or field content are insufficiently
specified, or an anomaly/integrity check fails.  Report the obstruction rather
than completing the classification by assumption.

### Gate 737 -- marked-hypersurface BV/BFV pilot

**Question.**  Can the Gate-697/699 local QME be extended to a small, explicit
causal-cylinder problem with a marked hypersurface carrying the programme's
deck grading, in the sense of a modified BV master equation and a boundary BFV
correction?

**Minimum pilot.**  Begin with the smallest gauge sector for which every
field, grading, symplectic form and differential can be written explicitly.
Use the smoothened-boundary pAQFT--BV/BFV construction only within its proved
scope.  The pilot must identify the bulk BV data, boundary phase space, BFV
charge/operator, curvature or master-equation defect, and the regression to
the boundary-free Gate-697/699 local QME.

**Exit B -- boundary pilot closes.**  The finite model satisfies nilpotence,
the modified master-equation identity, deck-charge conservation and the
zero-boundary regression.  This licenses a separately scoped non-Abelian and
chiral extension programme; it does not prove that extension.

**Exit T -- trivial boundary.**  The only admissible deck-resolved boundary
class is cohomologically trivial.  Retain the negative theorem and stop using
this interface as a source of new dynamics.

**Exit C/O/X.**  The construction remains conditional on an unproved
non-Abelian/chiral step, is obstructed, or fails integrity.  No full Pati--Salam
boundary QME may be claimed from an Abelian pilot.

## Track B -- wall-stratum dynamics

### Gate 738 -- corrected scale-honest spectral continuation

Gate 687's frozen threshold was calibrated to the wrong spectral scale.  Its
formal `EXIT G` is therefore retained only at the frozen resolution; the
light-mode question is scientifically inconclusive.

**Question.**  Along controlled paths from the interior point to both the
unframed-leg and framed-leg `A_1` walls, does an eigenbranch of the `z=0` core
operator descend relative to the local nonzero spectral scale, and does its
deck character remain nontrivial?

**Required output.**

1. Track at least the lowest twenty eigenvalues with kernel-rank diagnostics.
2. Match eigenbranches between adjacent path points by spectral projectors or
   overlap assignment, not by sorted index alone.
3. Report absolute eigenvalues, scale-normalised ratios, residuals,
   commutators with the deck operator and charge-purity errors.
4. Repeat with path refinement and multiple KN seeds; attach a reproducible
   payload containing the complete low-spectrum tables.

**Exit L -- genuine charged closing branch.**  One non-kernel eigenbranch has
stable charge `1` or `2`, decreases monotonically under path refinement and
approaches zero relative to the median/local gap with numerical error well
below the observed descent.

**Exit G -- genuinely gapped.**  Every charged branch remains bounded away
from zero in scale-normalised units under refinement.

**Exit A/I.**  A branch becomes neutral/mixed, kernel rank is unstable, the
path assignment is ambiguous, or solver/seed errors are comparable to the
descent.  The result is anomalous or inconclusive and Gate 739 does not run.

### Gate 739 -- nonadiabatic trapping (conditional on Gate 738 `EXIT L`)

This gate is forbidden unless Gate 738 establishes a genuine charged closing
branch.

Let `eta` be proper distance to the wall in the chosen kinetic metric.  Fit
the closing branch to a local mass law, derive rather than assume the leading
`eta-chi` coupling, and compute the Landau--Zener production estimate and
backreaction for a rolling modulus.  Scan the declared initial-velocity and
expansion/friction inputs separately from geometric quantities.

**Exit M -- mechanism.**  Particle production gives a reproducible trapping
basin at the framed wall, robust to the numerical and matching uncertainties.

**Exit N -- no trapping.**  The gap law, coupling, production rate or
backreaction is insufficient.  Record the negative and close the mechanism.

**Exit U/X.**  A kinetic normalisation, state or coupling needed for the
calculation is not fixed.  State the missing datum; do not convert it into a
prediction.

## Integration and stopping rules

- Gates 736--738 may run independently.  Gate 739 is conditional on Gate 738
  `EXIT L` and otherwise remains uncreated.
- New results enter the canon only after their certificates reproduce from a
  clean invocation.  Until then, `STATUS.md`, the foundation contract and the
  predictions ledger are untouched.
- Progress is measured by protected/demoted claims and closed/open premises,
  not by gate count.  A further successor is permitted only if it removes an
  explicit axiom/open dependency or yields a falsifiable quantity independent
  of fitted data.
- The baryogenesis chain, absolute Lorentzian trace, full BV complex-power
  calculus, gauge-unification relation and local-`R^2` inflation route are not
  reopened by this workplan.

