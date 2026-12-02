> # PARTLY STALE — gate 354's own structural claim is WITHDRAWN
> **Withdrawn:** gate 354's result that a graded species-sensitive mediator
> direction supplies structural content (RMS 8.16 at rank 17). At matched
> effort the rank-20 model *without* a third direction reaches RMS 4.60.
> **Stands:** everything else here — this document is the gate 354+355 record
> and is the authority for that withdrawal, and for the partial retraction of
> gate 353. Bannered so a lookup by gate number sees the claim's status.

# Matched-effort control, and a retraction (v94)

**Gates 354 + 355 — 2026-07-27**
**Certificates:** `scripts/354_graded_mediator_third_direction.py` (7/7),
`scripts/355_matched_effort_control.py` (4/4)

---

## Summary

Gate 354 tested whether a \(\mathbb Z_3\)-graded, species-sensitive mediator
direction — the Gate 334/338 object — supplies the third Yukawa span direction
that Gate 353 said was missing. It reached RMS 8.1562 at effective rank 17,
apparently beating the Gate-353 rank-saturated floor of 9.6710 at rank 20, and
concluded that the third direction was structural content.

**Gate 355 withdraws that conclusion, and retracts part of Gate 353 with it.**
The comparison was not effort-matched: Gate 354's variant A received 40
two-stage fits, Gate 353's control received 10. Re-running the Gate-353 control
at 40 starts moves its floor from 9.6710 to **4.5956** — better than Gate 354's
result, with no third direction at all.

---

## The matched-effort table

All three at 40 two-stage starts, identical machinery, identical benchmark:

| model | rank | RMS | max mass miss |
|---|---:|---:|---:|
| 353 A — graded seesaw, no third direction | 12 | 16.6170 | 0.9496 dex |
| **354 A — + one graded mediator direction** | **17** | **8.1562** | **0.5885 dex** |
| 353 B — ungraded seesaw, no third direction | 20 | **4.5956** | 0.5073 dex |

Two things follow immediately.

**1. Gate 354's structural claim is withdrawn.** At equal budget the rank-20
model *without* a third direction beats the rank-17 model *with* one. The
apparent gain was optimisation effort.

**2. Gate 353's central inference is retracted.** That gate argued: the control
is rank-saturated and still cannot get below RMS 9.67, therefore the failure is
not parameter poverty, therefore *the obstruction is the two-spurion
Pati–Salam span itself*. The premise was an under-converged number. At proper
search the saturated model reaches 4.60, and the inference does not survive.

---

## What the corrected data actually say

RMS tracks effective rank monotonically across every model tried:

\[
\text{rank }12\to16.62,\qquad
\text{rank }17\to8.16,\qquad
\text{rank }20\to4.60 .
\]

There is **no evidence of a structural obstruction distinct from parameter
count**. Neither "the two-spurion span is the obstruction" (Gate 353) nor "the
third direction is structural content" (Gate 354) is supported. What is
supported is weaker and duller:

- the *predictive* versions fail — 13 graded inputs give RMS 16.6, and no
  declared, over-determined structure has come close;
- reaching RMS 4.6 costs about as many effective parameters as there are
  observables, which is not a prediction;
- even at saturation the fit does not pass (RMS 4.6 against a pass at \(<1\);
  0.51 dex against a declared 0.03 dex band), and the 40-start run plateaus at
  \(\chi^2=422.4\) from start 20 onward. That residual tension is *suggestive*
  of a genuine obstruction at saturation, but on this evidence it is suggestive
  only — deeper search could lower it further.

The blame is therefore **not localised**. Gate 353's headline — flavour fails
predictively, all four declared routes exhausted — stands. Its diagnostic —
*why* it fails, and where — does not.

---

## The methodological point, recorded because it cost three claims today

Three overstated results today, all from one root cause: **a number produced by
a bounded optimiser was treated as a property of the model.**

1. SC336's \(\eta\)-integrality test compared a boundary term against an index.
2. The first SC336 repair compared a support mask's rank against a matrix rank.
3. Gate 353/354 compared two models at different search budgets.

The first two were the computed quantity not being the claimed quantity. The
third is the same error in a statistical costume: an optimiser's output is a
lower bound on the model's badness, and lower bounds from unequal budgets are
not comparable.

**Standing rule adopted here:** no structural conclusion may be drawn from a
comparison of optimiser outputs unless the budgets are matched and the
convergence plateau is shown. Any gate that compares fits across models must
carry its own matched-effort control, as this one does.

---

## Status of the flavour sector after the correction

Unchanged: all four declared parameter-counted routes (343, 346, 347, 353) fail,
and 354 adds a fifth. The metric bundle does not determine the flavour sector,
and the flavour matrices should be declared as input with the forward-flavour
claims withdrawn.

Changed: the *reason* is no longer claimed. The programme should not assert
that the two-spurion span, or the \(\mathbb Z_3\) grading, or the absence of a
third direction, is the obstruction. On the present evidence flavour behaves
like an ordinary parameter-counting failure, which is a less interesting but
more defensible statement.

Still live, and now the only honest way to reopen the sector: find a structure
whose *predictive* version — effective rank well below 20 — reaches RMS of order
one. Nothing tried has. That is a sharper target than "find a third direction".
