# The n = 50 uniform-measure ensemble (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 564 — 2026-08-11 (speculation-frontier arc; the 563 T4 successor)**
**Certificate:** `scripts/564_uniform_measure_ensemble.py`
**Consumes:** g.563 (the uniform-measure consequence; n = 12 result CORE
STRAINED 0.5711 ± 0.0552 / FLUX INSIDE 0.5325 ± 0.0741), g.552 + g.561
(flatness + compactness ⟹ uniformity), g.551/549 (the committed evaluator
and solver; the envelope `[0.485, 0.541]`).

## 0. The question

Gate 563's first falsifiable HH number left one live strain: the CORE
ensemble mean sat 0.030 above the envelope top at ≈ 1.9 standard errors
(n = 12). This gate quadruples the sample to settle it at the 3σ_SEM
level: is the strain real — killing the naive uniform-measure HH reading
— or a small-sample fluctuation?

## 0b. Disclosure of the prior (the 523/473 idiom)

With 563's data as prior: if the true CORE mean is 0.571, n = 50 gives
SEM ≈ 0.0078 and the excess (0.030) sits ≈ 3.9σ — refutation would be
expected. I freeze: **~65% Exit R (strain hardens, naive reading
refuted), ~25% Exit I (indeterminate), ~10% Exit C (consistent).** The
protocol is symmetric; the bands decide, not the prior.

## 1. Frozen protocol

- **50 fresh directions**, seed **564**, constructed exactly as 563/551:
  `N(0,1)⁷` draw, node 2 zeroed, normalized, scaled to `|η₀|`; solved at
  `ε = 0.8` (residual `< 1e-8` required; failures reported, never
  replaced); the committed 551 evaluator for 449-CORE and 451-FLUX.
  Chunked execution (5 × 10 directions, checkpointed to
  `_564_ensemble.npz`) purely for runtime hygiene; the protocol is one
  ensemble.
- **Declared statistics:** per aggregate: mean, sample SD, SEM
  (SD/√n), min/max. The n = 12 (seed 563) sample is reported as INFO and
  pooled as INFO; the VERDICT uses the fresh n = 50 alone.
- **Frozen verdict bands, per aggregate** (envelope `[lo, hi] = [0.485,
  0.541]`): **REFUTED-side** if `mean − hi > 3·SEM` (or `lo − mean >
  3·SEM`); **CONSISTENT** if `lo ≤ mean ≤ hi`; **INDETERMINATE**
  otherwise.
- **Gate exits:** **Exit R** if either aggregate is REFUTED-side (the
  naive uniform-measure HH reading is refuted — the speculation line
  closes negative at this level); **Exit C** if both CONSISTENT; **Exit
  I** otherwise (report the n needed for 3σ at the observed spread);
  **Exit M** if `< 35` directions converge.

## 2. Predictions (frozen)

- **P1** ≥ 45 of 50 converge. **P2** spreads consistent with 563
  (rel ~10–14%). **P3** the verdict: per the disclosed prior, most
  likely Exit R via CORE; FLUX likely CONSISTENT or INDETERMINATE.
- **P4** the two-seed pooled means (INFO) agree with the fresh means
  within 1 pooled SEM.

## 3. Scope

Whatever the exit: rows 2/10 remain PARKED (this is a consequence of a
NAMED POSTULATE, not a committed prediction); no ledger/monolith edit;
an Exit R kills the NAIVE (uniform-measure-on-η) HH reading only — a
weighted-measure variant would need its own declared mechanism and is
NOT licensed by an Exit R.

*(Everything above this line was written before the script was run.)*

---

## Results (2026-08-11; script 564, **4/4 computed — EXIT R**)

**THE NAIVE UNIFORM-MEASURE HH READING IS REFUTED.** The disclosed prior
(~65% Exit R) held; the effect strengthened with sample size.

- **50 of 50 directions converged** (P1 exceeded).
- **449-CORE: mean 0.5951, SD 0.0680, SEM 0.0096, range
  [0.3754, 0.7112] — excess 0.0541 above the envelope top = 5.6 σ_SEM →
  REFUTED-side.** (The n = 12 sample's 0.5711 was flattering; the larger
  ensemble moved AWAY from the envelope.)
- 451-FLUX: mean 0.5528 ± SEM 0.0114 — excess 0.0118 = 1.0 σ_SEM →
  INDETERMINATE.
- Pooled n = 62 (INFO): CORE 0.5904 ± 0.0084 — consistent (P4 held).

### What died and what did not

The refuted object is the SIMPLEST version of ideas 1+2: an HH-type
weight that is flat on η (which 552's flatness forced for the COMMITTED
action) and therefore uniform on the compact direction space. Its
ensemble prediction for the CORE aggregate is decisively outside the
committed envelope. **Survivors:** (i) the housed-bit structure and the
dependency graph of g.563 (unchanged — they did not assume uniformity);
(ii) weighted-measure HH variants, IF a mechanism beyond the committed
action supplies the weight — but that is precisely a P-M-class potential
on η, i.e. the same missing input the M-block always needed. **The HH
proposal thus loses its "for free" version and collapses back onto the
specification theorem's demand: no measure without a potential.** The
committed envelope's own base point sits in the LOWER tail of the uniform
ensemble (~15th percentile) — under uniformity the committed value would
be mildly atypical, another face of the same verdict.

Rows 2/10 remain PARKED; no ledger/monolith edits. Next: script 565.
