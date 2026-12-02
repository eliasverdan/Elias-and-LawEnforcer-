# Cap-constraint forward-image gate (v94, script 472)

**Registered 2026-08-04, before any evaluation.**  Sections 0-4 were written
and saved before the code was run.  Section 5 records the result.

## 0. Why this gate exists

Gate 470 inverted the committed map and found that the data-implied cap
vector matches the derived geometric pattern to ~4% while its normalisation
sits ~11% above the derived envelope.  Its control CTRL-1b found something
sharper and unexploited: **3 of 40 target points drawn inside the measured
oscillation window admit a root satisfying all four derived constraints.**

That means the derived constraint set is *reachable* from inside the data
window -- and therefore that it picks out a **sub-region** of that window.
Gate 470 could not say which sub-region, because inverting a 4D grid of
targets is prohibitively expensive.

This gate answers it the cheap way, by running the map **forward from the
constraint set instead of backward from the data**.  Sampling the whole
`C1-C4`-satisfying region of cap-entry space and pushing it through the
committed script-459 map costs no root-finding at all, and its image *is*
the answer: the oscillation observables the derived cap constraints predict.

This is different from gate 459, which pushed forward only three specific
fingerprints (and an unrestricted magnitude-class control) and reported a
hit count.  This gate pushes forward the entire derived constraint region
and reports **projections**, not counts.

## 1. The constraint region, parametrised exactly

Write the four cap-flux entries as magnitudes times signs.  With the BC arm
carrying both diagonal entries (gate 459's own assignment
`magnitudes = [bc, bc, ab, ca]`):

```
|d1| = bc (1 + delta/2)      |b1| = ab
|d2| = bc (1 - delta/2)      |b2| = ca
```

The four imported constraints become exact coordinate conditions:

- **C2** (torsion 2+1, gates 452 C-iv / 458):  `|delta| <= 0.10`
- **C3** (Gram/BC dominance, gates 449/451/452): `ab < bc` and `ca < bc`
- **C4** (arm spread `<= 3`, gates 449/450/451): `ab/bc >= 1/3`,
  `ca/bc >= 1/3`
- **C1** (aggregate, gates 447-451/457): `(|d1|+|d2|+|b1|+|b2|)/4 =
  (2 bc + ab + ca)/4 = A` with `A in [0.485, 0.541]`

Note `|d1| + |d2| = 2 bc` exactly, independent of `delta`, so `A` fixes the
overall scale cleanly.  The region is therefore coordinatised by
`(u, v, delta, A) = (ab/bc, ca/bc, delta, A)` on
`[1/3, 1]^2 x [-0.1, 0.1] x [0.485, 0.541]`, together with the 16 sign
patterns and 6 generation permutations that gate 459 already treats as
discrete branches.

**Registered grid:** `25 x 25` in `(u, v)`, `5` values of `delta`, `7`
values of `A`, all `16` signs, all `6` permutations = 2,100,000 forward
evaluations.  Deterministic; no random seeds anywhere in this gate.

## 2. The measured window (imported verbatim from script 459)

```
s12    in (0.268, 0.346)
s13    in (0.0199, 0.0241)
s23    in (0.40, 0.62)
ratio  in (0.025, 0.035)
```

A point is a **full hit** iff all four lie in these ranges, exactly as in
gates 459 and 470.

## 3. What is reported

For the constraint-satisfying set and for its full-hit subset:

1. the forward-image range of each observable over the whole constraint
   region (what the cap constraints allow at all);
2. the **projection of the full-hit subset onto each observable** -- this is
   the predicted sub-region of the measured window;
3. the fractional width of each projection relative to the input window;
4. the NO/IO census of the full hits (bears directly on prediction row 2);
5. where the measured central values `(0.307, 0.022, 0.51, 0.030)` sit
   relative to each projection.

## 4. Exits and controls (declared before evaluation)

- **EXIT 1 -- NO HITS.**  Zero full hits on the registered grid.  This would
  *contradict* gate 470's CTRL-1b (3 of 40 band targets admitted satisfying
  roots), so it is not a physics result but an inconsistency to
  investigate; report and stop.
- **EXIT 2 -- PREDICTION.**  Hits exist and at least one observable's
  full-hit projection is narrower than its input window by a factor `>= 2`.
  Reading: the derived cap constraints localise that observable; report the
  predicted interval and the tension, if any, with the measured value.
- **EXIT 3 -- NO PREDICTIVE CONTENT.**  Hits exist but every projection
  covers `> 50%` of its input window.  Reading: `C1-C4` do not localise the
  oscillation observables; the cap constraints are compatible with the data
  window but say nothing sharper.
- **EXIT 4 -- UNRESOLVED.**  Hits exist but the projections move by more
  than 20% of their width under the registered grid refinement.  Reading:
  resolution-limited, no verdict.

**CTRL-R (refinement).**  The whole computation is repeated at a coarser
grid (`13 x 13 x 3 x 4`).  Projections must agree with the fine grid to
within 20% of their width, or EXIT 4 fires.

**CTRL-G (gate-470 consistency).**  Two checks: (i) the specific
data-implied vector of gate 470 -- arms `(0.3257, 0.7752, 0.5262)`,
aggregate `0.6006` -- must be correctly EXCLUDED here by `C1`, since its
aggregate lies outside `[0.485, 0.541]`; (ii) full hits must exist, matching
gate 470's CTRL-1b.

**Guard.**  A positive result here is a statement about the *committed tree
texture plus the derived cap constraints*.  It does NOT identify the
five-vector (gate 458's rank-3 obstruction is untouched), does NOT supply
the missing spatial package (gate 462), and does NOT by itself upgrade
prediction rows 2 or 10 -- any such upgrade is an author decision taken
against the full record, not something this gate performs.

## 5. Result (script 472, 5/6 -- **EXIT 4, UNRESOLVED**)

### 5.1 The registered verdict

CTRL-R fired: the `ratio` projection moved by **46.6%** of its width
between the coarse and fine grids, against the registered 20% tolerance.
By the letter of section 4, **EXIT 4 fires and no verdict is recorded**.
The single FAIL in 5/6 is that control, working as designed.

The cause is visible: only **48 full hits out of 2,100,000** forward
evaluations (0.0023%).  Min/max projections over so sparse a set are
boundary estimates and converge slowly.

### 5.2 What the run nevertheless establishes

CTRL-G both passed: gate 470's data-implied vector (aggregate 0.6006) is
correctly excluded by C1, and full hits exist, consistent with gate 470's
CTRL-1b.  The per-observable picture:

| observable | fine-grid projection | % of window | refinement shift | measured |
|---|---|---|---|---|
| `s12` | [0.2680, 0.3449] | 98.5% | 4.8% | 0.307 INSIDE |
| `s13` | [0.0199, 0.0240] | 97.8% | 4.2% | 0.022 INSIDE |
| **`s23`** | **[0.5157, 0.5723]** | **25.7%** | **6.3%** | **0.510 OUTSIDE** |
| `ratio` | [0.0281, 0.0350] | 68.5% | **46.6%** | 0.030 INSIDE |

So three of the four projections are stable under refinement, and the
instability that triggered EXIT 4 is in `ratio` -- *not* in the one
observable that shows predictive content.

- `s12` and `s13`: projections fill their windows.  The derived cap
  constraints carry **no predictive content** for the solar and reactor
  angles.  This is a stable conclusion.
- **`s23` is the one candidate prediction**: 25.7% of the window, stable to
  6.3%, and it sits **entirely in the second octant**, with the measured
  central value 0.510 just *below* its lower edge.
- **Ordering: 48 NO hits, 0 IO.**  Per the standing house rule this is
  search evidence over a finite deterministic grid, **not a no-go** -- but
  it is now the third independent construction (gates 459, 470, 472) in
  which the constraint-compatible solutions are exclusively normal-ordering.

### 5.3 Registered continuation

Because EXIT 4 is a resolution verdict rather than a physics verdict, the
correct response is a finer grid under a fresh registration, not a
reinterpretation of this run.  That is **script 473**
(`CAP_CONSTRAINT_FORWARD_IMAGE_REFINEMENT_v94.md`), registered with its
grid and criterion fixed in advance and with full disclosure of what was
seen here.
