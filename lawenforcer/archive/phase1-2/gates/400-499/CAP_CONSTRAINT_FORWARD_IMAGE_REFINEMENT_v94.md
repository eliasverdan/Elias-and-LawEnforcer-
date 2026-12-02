# Cap-constraint forward-image refinement (v94, script 473)

**Registered 2026-08-04, before execution, with FULL DISCLOSURE of what was
already seen.**  Sections 0-3 were written and saved before the code ran.

## 0. Disclosure (numerology guard)

This is a re-run of gate 472 at higher resolution, written *after* seeing
gate 472's output.  Everything seen is stated here so the registration
cannot be accused of being fitted to it:

- gate 472 gave **EXIT 4** because its `ratio` projection moved 46.6% of its
  width between the coarse (13x13x3x4) and fine (25x25x5x7) grids, against
  a 20% tolerance;
- 48 full hits out of 2,100,000 evaluations;
- `s12` (98.5% of window) and `s13` (97.8%) showed **no** predictive
  content, both stable;
- `s23` projected to `[0.5157, 0.5723]` = 25.7% of its window, stable to
  6.3%, entirely second-octant, with the measured 0.510 just below it;
- ordering census 48 NO / 0 IO.

**The only change made here is grid resolution.**  The constraint region,
its parametrisation, the committed forward map, the measured window, the
projection definition and the 20% stability criterion are all carried over
unchanged from gate 472's registration.  No target, band or criterion is
adjusted.

## 1. What changes

Grid `25 x 25 x 5 x 7` -> **`45 x 45 x 9 x 11`** in
`(u, v, delta, A)`, still times 16 signs and 6 permutations:
19,245,600 forward evaluations (9.2x the fine grid).  Evaluated in chunks
for memory.  Deterministic; no random seeds.

Stability is judged against **gate 472's fine grid** (25x25x5x7) with the
same 20%-of-width criterion, so the comparison is like-for-like with the
one gate 472 already reported.

## 2. Exits (unchanged in meaning from gate 472 section 4)

- **EXIT 2 -- PREDICTION.**  Projections stable to 20%, and at least one
  observable's projection is `<= 50%` of its window.  Report the interval
  and the standing of the measured value.
- **EXIT 3 -- NO PREDICTIVE CONTENT.**  Projections stable, but all cover
  `> 50%` of their windows.
- **EXIT 4 -- STILL UNRESOLVED.**  A projection again moves by more than
  20%.  Reading: the quantity is genuinely resolution-limited at feasible
  cost; report which one and stop.  **A third escalation is forbidden by
  this registration** -- if 9.2x more sampling does not stabilise a
  projection, the honest statement is that min/max boundary estimates are
  the wrong estimator for it, not that more grid is needed.

**Per-observable reporting is mandatory either way**: a single unstable
projection does not license suppressing the stable ones, and stable
projections do not license ignoring an unstable one.

## 3. Controls

- **CTRL-R2.**  Three-grid convergence table (coarse 13, fine 25, ultra 45)
  for every observable, so the trend is visible rather than asserted.
- **CTRL-H.**  Hit count must grow roughly in proportion to the sampling
  density; a wildly disproportionate count indicates a parametrisation bug.
- **CTRL-I.**  The ordering census is repeated.  It remains **search
  evidence, not a no-go**, at any resolution.

**Guard (carried over).**  Nothing here identifies the five-vector (gate
458's rank-3 obstruction stands), supplies the missing spatial package
(gate 462), or upgrades prediction rows 2 or 10.

## 4. Result (script 473, 6/6 -- **EXIT 2, PREDICTION**)

### 4.1 The resolution question is settled

At 9.2x the sampling density every projection is stable, including the one
that fired EXIT 4 in gate 472:

| observable | coarse (13) | fine (25) | ultra (45) | fine->ultra shift |
|---|---|---|---|---|
| `s12` | [0.27174, 0.34203] | [0.26804, 0.34489] | [0.26802, 0.34203] | 3.7% |
| `s13` | [0.02011, 0.02388] | [0.01993, 0.02404] | [0.01992, 0.02409] | 1.3% |
| `s23` | [0.51925, 0.57234] | [0.51570, 0.57234] | [0.51682, 0.57226] | 2.0% |
| `ratio` | [0.03129, 0.03479] | [0.02810, 0.03495] | [0.02871, 0.03500] | 8.8% |

All four are inside the 20% criterion, so **EXIT 4 is resolved into EXIT
2**.  Hit counts 8 / 48 / 359 track sampling density (x9.2 density, x7.5
hits, CTRL-H passed), and the imported machinery reproduces gate 472's
fine-grid count exactly (48, G01) -- the refinement is the same computation,
not a different one.

### 4.2 The prediction

```
sin^2(theta_23)  in  [0.5168, 0.5723]
```

25.2% of the input window, stable to 2.0%.  This is the **support** of the
forward image of the derived C1-C4 region -- the set of values the
constraints permit -- not a likelihood or a central value with an error bar.

**`s12`, `s13` and `ratio` carry no predictive content** (94.9%, 99.4% and
62.9% of their windows).  The derived cap constraints say nothing sharper
than the input window about the solar angle, the reactor angle, or the mass
ratio.  One observable out of four is localised, and only one.

### 4.3 What it does and does not say

**Does:** the prediction lies **entirely in the second octant**.  The whole
first octant is excluded by the derived constraints.  That is a clean,
currently-testable statement, adjudicated by the octant-sensitive
programme (JUNO, DUNE, Hyper-K, NOvA/T2K combined).

**Does not:** claim a tension with measurement.  The registered central
value 0.510 sits just below the interval's lower edge 0.5168, but the
experimental uncertainty on `sin^2 theta_23` is of order 0.02-0.03 -- far
larger than that 0.007 gap.  **0.510 is compatible with this prediction at
well under 1 sigma.**  The printed "OUTSIDE" flag is a statement about the
central value versus the interval support, nothing more, and must not be
quoted as a discrepancy.

**Internal comparison, ADJUDICATED by gate 475 (EXIT A, 9/9): the apparent octant conflict with prediction row 3 was a CONVENTION ARTIFACT, not a divergence.** Row 3's `0.4888` is the labeling-internal value under `nu_3 := (nu_mu - nu_tau)/sqrt2`; in the STANDARD convention used here the same committed tree gives `s23 = 1.0000` (and `s13 = 0.956`), reproducing the monolith's own `rem:solar-flavour-status` numbers exactly. Tree and cap-repaired values are therefore BOTH second octant and there is no conflict. The earlier 'real divergence / author decision' wording was an error of comparison across conventions and is withdrawn.

### 4.4 Ordering

**359 NO hits, 0 IO**, over 19,245,600 evaluations at ultra resolution.
Per the standing house rule this remains **search evidence over a finite
deterministic grid, not a no-go**.  It is, however, now the third
independent construction -- gate 459 (forward fingerprint scan), gate 470
(inversion), gate 473 (constraint forward image) -- in which every
constraint-compatible solution is normal-ordering, and this one covers
19.2M points rather than a handful.

### 4.5 Status

**No prediction row is upgraded by this gate** (registered guard).  Gate
458's rank-3 obstruction stands, gate 462's 0/5 spatial package stands, and
rows 2 and 10 stay OPEN.  What this gate delivers is a **candidate
prediction row awaiting author decision**: an octant statement derived from
constraints that were themselves derived without reference to any
oscillation datum.
