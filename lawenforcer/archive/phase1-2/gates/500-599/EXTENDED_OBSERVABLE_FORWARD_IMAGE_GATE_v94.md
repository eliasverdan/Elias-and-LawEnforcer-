# Extended-observable forward image — REGISTRATION BEFORE EVALUATION

**Gate 527 — 2026-08-09**
**Certificate:** `scripts/527_extended_observable_forward_image.py` (to be written)
**Executes:** "Route 1" — extend the observable set pushed through the
committed script-459 map, exploiting the rank-3 obstruction rather than trying
to defeat it.
**Consumes, BY FILE (no reimplementation):**
`scripts/459_solar_full_observable_propagation.py` (the map),
`scripts/472_cap_constraint_forward_image.py` and
`scripts/473_cap_constraint_forward_image_refinement.py` (region sampling,
projections, stability controls); gates 447–458 (the C1–C4 constraints);
prediction ledger rows 2, 8, 10, 21.

---

## 0. Why this gate exists

Gate 458 proved the normalised five-slot observation map has **rank 3**. That
has been read as an obstruction. It is equally an **accounting statement**:
at most three independent quantities are ever being fitted, so every
observable beyond the third is over-determined and therefore *predicted*.

Gates 472/473 exploited exactly one unit of that surplus. With four
oscillation observables (`s12, s13, s23, ratio`) against rank 3, one relation
is over-determined — and it produced **row 21**, the second-octant atmospheric
statement, with no numerical K3 package anywhere in the derivation.

**The surplus has not been exhausted.** Reading `459_...py` directly:
`observables()` already diagonalises the cap matrix, sorts the masses, and
returns the ordering — but only `s12, s13, s23, ratio` are consumed
downstream. The mass eigenvalues and eigenvectors are computed and discarded.

Fixing one absolute scale from the measured `Δm²₃₁` converts those discarded
quantities into three further observables:

$$\Sigma m_\nu,\qquad m_\beta=\sqrt{\textstyle\sum_i|U_{ei}|^2m_i^2},
\qquad m_{\beta\beta}=\bigl|\textstyle\sum_i U_{ei}^2m_i\bigr|$$

all computable from data already in hand (the map's matrix is real symmetric,
so the eigenvector sign pattern supplies the Majorana phases up to that
discrete choice).

**This gate is cheap by construction**: no new physics, no new constraint, no
new machinery. It reads more outputs from a map that already computes them.

## 1. Declared question

> With the absolute scale fixed by the measured atmospheric splitting, what do
> the derived cap constraints C1–C4 predict for $\Sigma m_\nu$, $m_\beta$ and
> $m_{\beta\beta}$?

## 2. What this replaces

**Row 8 is currently dead.** It carries $\Sigma\sim0.1004$ eV,
$m_\beta\sim0.0495$ eV, $m_{\beta\beta}\in[0.0186,0.0490]$ eV — but labelled
*"Conditional benchmark, not a present prediction … belongs to the
flavour-invalid tree IO branch."* It is a number attached to a branch the
programme has abandoned.

This gate computes the same three quantities on the **cap-constrained** branch
that rows 10 and 21 actually live on. Success replaces a dead benchmark with a
live forward image; failure retires row 8 outright. Either is an improvement on
the current state.

## 3. Frozen method

1. **Import 472/473's region sampler and 459's map BY FILE.** Regression
   G01-style: reproduce gate 473's certified `s23 ∈ [0.5168, 0.5723]` and its
   359-solution count exactly before computing anything new.
2. **Fix the scale.** For each surviving point, rescale the mass spectrum so
   the larger mass-squared splitting matches the measured atmospheric value.
   Record the measured input used; it is a *normalisation*, and it costs one
   degree of freedom, which must be stated in the accounting.
3. **Compute** $\Sigma$, $m_\beta$, $m_{\beta\beta}$ per point, carrying the
   eigenvector sign pattern explicitly for $m_{\beta\beta}$.
4. **Project** the C1–C4 image onto each, exactly as gate 473 projected onto
   the oscillation observables.
5. **Stability control**, gate 473's CTRL-R verbatim: refine the grid and
   require each projection to move by less than 20%.

## 4. Frozen accounting (stated in advance so the result cannot be oversold)

- shape parameters fitted: **3** (gate 458 rank)
- scale parameter consumed by the $\Delta m^2_{31}$ normalisation: **1**
- observables in play: `s12, s13, s23, ratio, Σ, m_β, m_ββ` = **7** continuous,
  plus the discrete ordering
- surplus: $7-4=\mathbf{3}$ over-determined relations, of which **one is
  already spent on row 21**

So **at most two genuinely new rows** are available from this gate. Any claim
beyond two is an accounting error and must be caught.

## 5. Pre-registered kills (FROZEN)

- **K1 (voids the run).** If the imported machinery fails to reproduce gate
  473's `s23` interval and 359-solution count, the import has drifted and
  nothing may be reported.
- **K2 (kills a row).** A projection spanning **more than 60%** of its
  plausible physical window carries no predictive content and may not be
  promoted. (Gate 473's own standard: `s23` at 25.2% was promoted; `s12` at
  94.9%, `s13` at 99.4% and `ratio` at 62.9% were explicitly declared to carry
  none.)
- **K3 (kills a row).** Any projection moving more than 20% under grid
  refinement is unstable and may not be promoted — CTRL-R verbatim.
- **K4 (scope guard).** These are **correlations**, valid only given the other
  observables lying in their measured windows, exactly as row 21 states of
  itself. Any row produced must carry that caveat in its own text. A row
  presented as an unconditional forward value is a misreport.
- **K5 (ordering guard).** Gates 459, 470 and 473 have each returned NO-only
  populations, and 473 was 359/359. That is **search evidence, not a no-go**,
  and all three gates declined to promote it. This gate may report the tally
  and may **not** promote an ordering row on tally evidence alone.
- **K6 (the $m_{\beta\beta}$ trap).** The map's matrix is real symmetric, so
  the Majorana phases are restricted to a sign pattern rather than being
  general. $m_{\beta\beta}$ computed this way is therefore conditional on that
  restriction, which is a property of the committed texture and **not** a
  general prediction. If the sign pattern is not itself determined by C1–C4,
  the row must report the envelope over sign choices, not a value.

## 6. Declared exits

- **Exit 1 — one or two new rows.** A projection is localised and stable;
  promote as a candidate row (author decision), and retire or replace row 8.
- **Exit 2 — no localisation.** All three projections are broad. Report, and
  **retire row 8** as a dead benchmark with nothing to replace it. This is a
  clean negative and still an improvement.
- **Exit 3 — accounting failure.** More than two apparently-new relations
  emerge, indicating the rank-3 or scale accounting in §4 is wrong. Halt and
  diagnose; do not promote.
- **Exit 4 — regression failure** (K1).

## 7. Predictions recorded in advance

- **P1.** K1 holds; the imported machinery regresses exactly.
- **P2.** $\Sigma m_\nu$ localises **best** of the three, because with the
  ordering fixed and the splittings measured it is controlled almost entirely
  by the lightest mass, which the C1–C4 shape constrains. Expect it to pass
  K2.
- **P3.** $m_{\beta\beta}$ localises **worst**, because K6's sign pattern
  spreads it. Expect an envelope, not a value.
- **P4.** The NO-only population persists, and K5 correctly prevents promoting
  it.
- **P5.** → **Exit 1**, with one or two rows, most likely $\Sigma$ and possibly
  $m_\beta$.

## 8. What this gate does NOT do

- It does not compute a K3 metric, and does not depend on the Gate-465
  package. It is deliberately orthogonal to that blockage.
- It does not resolve `rem:solar-flavour-status`. Rows 2 and 10 stay open;
  this gate adds correlation content around them, it does not close them.
- It derives no new constraint. C1–C4 are imported unchanged.
- It promotes nothing by itself. Row promotion is an author decision, per
  gates 476, 482 and 487.

---

*(Everything above this line is fixed before evaluation.)*

---

## 9. Results (run of 2026-08-09; script 527, **12/13 computed + 4 asserted**)

**EXIT 3 FIRED, THEN RESOLVED BY DIAGNOSIS.** K1 held. K2 and K3 passed on all
three projections. The Exit-3 accounting guard then fired — three projections
promotable where §4 allows two — and the diagnosis it mandated found the error
**in §4's observable count, not in the rank-3 accounting**. Corrected
conclusion: **two** independent rows, not three.

The one remaining FAIL in the tally is the Exit-3 guard itself. It is left
visible because it fired correctly and caught a real error in this gate's own
registration.

### 9.1 K1 — the import did not drift

- `forward_extended` reproduces `g472.forward` on every shared output to
  **exactly 0.0** (not merely to tolerance) across all six permutations,
  confirming this is retention of discarded data rather than reimplementation.
- Ultra grid (45,9,11), 115,473,600 evaluations: **359 hits**, and
  `s23 ∈ [0.51682, 0.57226]` — gate 473's certified numbers, to the digit.
- **359/359 normal ordering.**

### 9.2 The extended forward image

| observable | committed C1–C4 | relaxed reference | fraction |
|---|---|---|---|
| $\Sigma m_\nu$ | **[0.06320, 0.06605] eV** | [0.05956, 0.07705] | **16.3%** |
| $m_\beta$ | **[0.00914, 0.01044] eV** | [0.00834, 0.01428] | **21.7%** |
| $m_{\beta\beta}$ | **[0.00383, 0.00506] eV** | [0.00004, 0.00532] | **23.2%** |
| $m_{\rm light}$ | [0.00295, 0.00485] eV | — | — |

All three pass K2 (localisation, <60%) and K3 (stability under refinement,
<20%; $m_\beta$ and $m_{\beta\beta}$ shift by 1.8% and 0.5%).

Note the localisation fractions are computed against a **relaxed-constraint
reference** (C1 and C2 widened threefold, C3/C4 relaxed toward zero) rather
than an invented physical window — so the denominator is self-contained and no
external bound is smuggled in.

### 9.3 Exit-3 diagnosis — and a wrong instrument, recorded

The first diagnostic used pairwise correlation with an $|r|>0.95$ threshold,
hypothesising that the three are one direction. **That hypothesis was too
strong and the instrument was wrong.** Observed pairwise $r$: $\sigma$–$m_\beta$
0.890, $\sigma$–$m_{\beta\beta}$ 0.922, $m_\beta$–$m_{\beta\beta}$ 0.771.
Pairwise correlation does not answer "how many independent directions".

The correct test is the effective rank of the standardised data matrix:

| | PC1 | PC2 | PC3 |
|---|---|---|---|
| singular value | 31.27 | 9.11 | 4.04 |
| variance | **90.8%** | 7.7% | 1.5% |
| cumulative | 90.8% | **98.5%** | 100% |

**Effective rank 2** at the 95% threshold, with one direction carrying 90.8%.

So the three projections are **two** independent relations expressed in three
coordinates — exactly what §4's surplus allows (3 relations, one already spent
on row 21). The residual scatter is inherited from the *unpredicted* spread in
$s_{12}$, $s_{13}$ and the ratio (94.9%, 99.4%, 62.9% of their windows per
gate 473), not from new content. **Presenting all three as separate predictions
would be triple-counting.**

### 9.4 What is and is not testable

- $\Sigma m_\nu\approx0.064$ eV sits just above the normal-ordering minimum
  ($\approx0.058$ eV) and an order of magnitude below the current
  cosmological bound. Next-generation surveys targeting $\sigma(\Sigma)\sim0.02$
  eV can test it; a measured $\Sigma\gtrsim0.10$ eV kills it.
- $m_{\beta\beta}\approx0.0044$ eV is **at the edge of next-generation
  $0\nu\beta\beta$ reach** (LEGEND-1000, nEXO). This is the most interesting
  of the three.
- $m_\beta\approx0.0098$ eV is roughly 20× below KATRIN's sensitivity and below
  Project-8-class targets. It is a null-type statement, not a live test.

### 9.5 Standing caveats, all pre-registered

- **K4.** These are **correlations**, valid given the other observables lying
  in their measured windows — exactly as row 21 says of itself. Not
  unconditional forward values.
- **K6.** $m_{\beta\beta}$ uses the **signed** eigenvalues (the Majorana CP
  parities). The map's matrix is real symmetric, so those parities are a sign
  pattern rather than general phases: the figure is conditional on the
  committed texture. Using $|{\rm evals}|$ would have removed all cancellation
  and inflated $m_{\beta\beta}$ — the trap K6 was written to catch.
- **The scale is data, not derived.** $\Delta m^2_{\rm atm}=2.51\times10^{-3}$
  eV² is an input normalisation costing one degree of freedom, and it is in the
  accounting.
- **K5.** The 359/359 normal-ordering tally is search evidence, not a no-go.
  No ordering row is created here, consistent with gates 459, 470 and 473.

### 9.6 Disposition

**Row 8 can be replaced.** Its tree-IO benchmark ($\Sigma\sim0.1004$,
$m_\beta\sim0.0495$, $m_{\beta\beta}\in[0.0186,0.0490]$ eV) belongs to the
flavour-invalid branch and is explicitly not a present prediction. The
cap-constrained values above live on the branch rows 10 and 21 actually
inhabit, and are roughly **an order of magnitude smaller** in every entry.

Recommended: **one row** carrying the absolute-mass content, quoting $\Sigma$
and $m_{\beta\beta}$ as its two independent coordinates and $m_\beta$ as a
derived third, with the K4/K6 caveats in its own text. Promotion is an author
decision (cf. gates 476, 482, 487) and is **not** applied here.

### 9.7 Certificate defects, both disclosed

1. Run 2 crashed with `KeyError: 'mlight'` — the diagnostic quantity was added
   to `forward_extended`'s return but not to `sweep`'s collected keys.
2. Run 3's diagnosis used the wrong statistical instrument (§9.3), and the
   registration's own §4 observable count was wrong. Both are recorded rather
   than silently corrected; the §4 error is the more significant and is exactly
   what the Exit-3 guard exists to catch.

No projection value changed across any run.

Next free script: 528.
