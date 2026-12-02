# Matched-effort re-audit of the flavour gates (v94)

**Gate 356 — 2026-07-27**
**Certificate:** `scripts/356_matched_effort_reaudit.py` (6/6)
**Follows:** `MATCHED_EFFORT_CONTROL_GATE_v94.md` (Gates 354/355)

---

## Why

Gate 355 found that Gate 353's reported control floor (RMS 9.6710, 10 optimiser
starts) was under-converged — at 40 starts the same model reaches 4.5956 — and
that finding invalidated two structural conclusions. The obvious next question
is whether the *earlier* recorded numbers are any better founded. They were
each produced by a bespoke search ladder, none resembling the 40-fit unit that
Gates 353–355 now use.

---

## Raw outcome

All three models re-run under one budget: 40 two-stage RGE fits, staged 8/16/40,
`max_nfev` 150, bounded, `x_scale='jac'`; for models with discrete residue
classes, 5 algebraically-screened classes × 8 starts.

| model | raw | recorded RMS | this protocol | reading |
|---|---:|---:|---:|---|
| Gate 343 (common spurion, Dirac) | 14 | 13.3007 | 15.9676 | recorded **stands** |
| Gate 346 (+ oriented tensor) | 16 | 10.7196 | 16.8927 | recorded **stands** |
| Gate 347 (H₁₅, tiny Dirac) | 22 | 321.93 | **121.2467** | **superseded** |

---

## The adjudication rule I declared was unsound

Gate 356 declared: *within 10% of the recorded value → confirmed converged;
otherwise → superseded.* That is symmetric, and the situation is not.

A least-squares run returns an **upper bound** on \(\inf\chi^2\). Therefore:

- a run finding a **lower** value **supersedes** — genuine new information, and
  the recorded number was not converged;
- a run finding a **higher** value says **nothing** about the recorded number.
  It shows only that this protocol is weaker for that model.

> **You can refute a floor by beating it. You cannot confirm a floor by failing
> to beat it.**

Under the corrected rule only **Gate 347** is superseded (321.93 → 121.25, still
catastrophic and still the worst of the set). Gates 343 and 346 keep their
recorded numbers as the best known bounds: their bespoke ladders — which seeded
from real three-support mass fits and explicitly retained the exact input point
as a start — beat my generic random multistart. That is a point in favour of
those gates' designs, not against them.

The script has been corrected to use the asymmetric rule; the run above was
produced under the unsound one, and its printed "SUPERSEDED" labels for 343 and
346 should be disregarded.

---

## A rank number that should not be quoted

The measured Jacobian ranks were 343 → 14/14, 347 → 13/22, 346 → **3/16**.

The first two are sound, and 347's 13 is a pleasing independent corroboration of
that gate's own claim of "fourteen physical real inputs after the common
family-basis quotient". The 346 value is an **artefact**: that model multiplies
its coefficient block by `SCALES`, whose neutrino entry is \(\sim3\times10^{-13}\),
so a \(10^{-5}\) finite-difference step moves \(Y_\nu\) by \(\sim3\times10^{-18}\)
— below numerical noise, and those directions read as flat. Rank probes on
models with widely separated internal scales need per-parameter step sizing.
Do not quote 346's rank.

---

## The consequence, which is larger than this gate

Every negative flavour result in this programme has the same logical form:
*an optimiser did not get below RMS \(R\), therefore the route fails.* But the
optimiser's output is an upper bound on badness, and upper bounds **fall** with
more search. So:

> Under-search makes negative results look **stronger** than they are, and one
> case has already moved by a factor of two.

This is the opposite of the usual worry, and it applies to Gates 343, 346, 347,
353 and 354 alike. None of their failure claims is safe at its stated
magnitude. What survives unaffected is only what does not come from an
optimiser:

- the **degeneracy no-go** (a singly-graded Hermitian \(3\times3\) has a doubly
  degenerate spectrum) — algebra, not search;
- the **PS proportionality identity** at \(Y_\nu\to0\) — algebra: the measured
  angle sine is \(4\times10^{-9}\), and that is a property of the sum rules, not
  of a fit;
- the **rank measurements** (with the caveat above);
- the **declaration discipline** — knowing exactly what was fixed before fitting.

The honest summary of the flavour sector is therefore weaker than yesterday's
and weaker than this morning's:

**No search has found a predictive (low-rank) model near RMS 1, and several
searches were demonstrably not converged. The sector is unresolved rather than
closed, and the programme should say "we have not found one" rather than "there
isn't one".**

---

## What would actually settle it

Only two things can convert this into a real result:

1. **An analytic obstruction** — of the kind the degeneracy no-go already
   supplies for a sub-case. That is what "closed negative" should mean here.
2. **A genuine global-optimisation argument or bound** on \(\inf\chi^2\) for a
   declared low-rank model — for example a certified relaxation, or an
   exhaustive argument on a compactified parameter domain.

Bounded multistart cannot do it, however many starts are spent. Adding starts
only lowers the bound; it never certifies one.


---

## Addendum, Gate 360: a third downward revision

The high-effort refit (`scripts/360_high_effort_seesaw_refit.py`, 4/4) spent 260 seeded
starts per variant, half of them constructed from Gate 357's analytic charged-sector
solution, then refined at 6 / 16 / 40 RGE steps.

| model | Gate 353 | Gate 355 | **Gate 360** | max mass miss |
|---|---:|---:|---:|---:|
| graded seesaw (13 raw, rank 12) | 16.3968 | 16.6170 | **14.4890** | 1.189 dex |
| ungraded control (25 raw, rank 20) | 9.6710 | 4.5956 | **2.5799** | 0.158 dex |

Both are superseded again — the third successive downward revision. The ungraded control
has now moved 9.67 → 4.60 → 2.58, a factor of 3.75 in total, purely from search effort
and seeding quality. Its largest mass miss is down to 0.16 dex from 0.80.

**Analytic seeding was decisive.** The ungraded model reached RMS 2.82 within the first
60 seeded starts, where 40 random starts in Gate 355 reached only 4.60. This confirms
Gate 356's observation that seeding quality dominates raw budget, and it is why Gate
343's bespoke ladder beat a generic multistart.

**Convergence: still not achieved.** The graded model's plateau flag is **False** — its
best value was still falling at the last seed. So 14.49 is not a floor either. Only the
ungraded stage-1 curve had flattened, and even there the refinement stages then took it
from 2.82 to 2.58.

**What is now robust, and what is not.**

*Not robust:* any statement of the form "route X fails by margin Y". Every such number in
this programme has fallen every time it was re-examined, and none has converged.

*Robust:* the **gap** between the predictive and non-predictive variants. Across three
independent budgets the graded (rank-12) model has stayed roughly 4–6× worse in RMS and
6–8× worse in dex than the ungraded (rank-20) one. The absolute numbers move; the ratio
does not. That gap is the only quantitative flavour statement this programme can
currently defend.
