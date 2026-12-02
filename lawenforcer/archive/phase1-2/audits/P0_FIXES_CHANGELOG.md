# v94 P0 fixes — response to the v91 rigour audit

**Date:** 2026-06-24
**Base file:** `sm_from_lorentzian_metrics_standalone_clean.tex` (promoted from the
audit package `source_material/current_paper/`; the audit extract is kept pristine
as the "as-audited" reference for diffing).
**Build:** compiles clean with Tectonic — 343 pages, exit 0, **0 undefined
references, 0 undefined citations, 0 errors**.

These are the day-scale correctness / integrity fixes (the "P0" tier of the upgrade
plan). They change *honesty labelling and one physics correction*; no theorem
content is added. The split-vs-harden strategic fork is deliberately deferred until
WP-1 (the Krein spectral-action construction) is attempted.

## P0-1 — Proton decay (correctness error)
The proposition claimed a derived proton lifetime from single SU(4) Pati–Salam
leptoquark *gauge-boson* exchange. But SU(4) gauge bosons are q↔ℓ leptoquarks that
**conserve baryon number**; a single exchange gives ΔB=0 amplitudes (e.g. K_L→μe),
not the ΔB=1 `(ū^c d)(ē^c u)` operator. Fixes:
- Proposition title → "Proton lifetime, conditional on a ΔB=1 completion at M_X".
- Proof reframed: the dim-6 estimate is evaluated *for an assumed* ΔB=1 operator;
  explicit caveat that SU(4) gauge exchange conserves B.
- `[Rigour: derived, standard]` → `[Rigour: conditional]` with the B-conservation
  obstruction stated; the geometry fixes the *scale* M_X=√189·Λ_det, not the
  *existence* of the operator.
- Abstract: "proton decay near 10³⁴ yr" → "a conditional proton-decay benchmark…
  (contingent on a baryon-number-violating completion)".

## P0-2 — Spectral signature contradiction (correctness error)
`prop:euclidean-sector` asserted total signature (14,0), an elliptic D_Y, and a
rigorously-defined spectral action. This is **wrong** and contradicted the
(retracted, hence invisible) `rem:wick-signature`. Crucially the as-audited
*compiled* PDF presented the (14,0) claim **live and uncorrected**, because the
correction sits inside an `\iffalse…\fi` block (9796–9953) that also retracts the
SUSY-cancellation proposition. Fixes:
- `prop:euclidean-sector` rewritten self-contained and live: Wick rotation gives
  fibre (9,1) / total **(13,1)** for λ<−1/4 (trace mode keeps (1+4λ)·4<0); D_Y is
  **not** elliptic, D_Y² not positive; polynomial a₀,a₂,a₄ well-defined but the
  full trace is **not** — trace-dependent results are conjectural; (14,0) would
  require λ>−1/4, losing Pati–Salam.
- Removed the citation to the non-existent script `wick.py`; replaced with the
  analytic statement (sign of 1+4λ).
- Dropped two cross-refs to the dead `rem:wick-signature` (the proposition now
  carries the correction itself).

## P0-3 — Phantom verification scripts (integrity)
The three-generation lattice argument cited `91_sector_triple_lattice.py` and
`92_period_fixed_selection.py` as "(15/15 PASS)", but neither script exists anywhere
in the tree (the script set stops at 87). The analytic content (Nikulin gluing,
81+81 mixed-root count, action decomposition 𝒜≥8 / ≥16) is genuinely derived in the
proofs; only the script-verification claim was false. Fixes:
- Both "(15/15 PASS)" claims replaced with "verification pending: script not yet
  committed to the artifact set". Analytic derivations retained.
- (Note: scripts 72/75/77, briefly flagged in the audit reconciliation, **do**
  exist — in `metric_origin_v90/v91/scripts/`; that flag was a false alarm from
  reading the wrong directory. No change needed.)

## P0-4 — v_R scope overclaim (consistency)
Intro said v_R is "structurally fixed … not a postulated input"; the breaking-chain
section said it "introduces v_R as an additional parameter". Reconciled both to the
accurate statement: **v_R is slaved to the R_3 scale (v_R∼1/R_3)** — not an
independent input — but inherits R_3's conditional status, R_3 being the sole open
continuous scale.

## P0-6 — λ headline (already satisfied; no edit needed)
The body (`sec:attractive`) already (i) raises the "λ=−1/2 chosen to fit" objection,
(ii) proves λ<−1/4 and signature (6,4) from positive energy (`thm:covariant-main`),
(iii) separates the three levels (`rem:three-levels`), and (iv) lists λ=−1/2's
distinguishing criteria as non-derivational. The abstract does not overclaim λ=−1/2.
No change required.

## Deferred (P1+, by design)
SPEC (Krein spectral-action construction — the bottleneck), GEN3 (write 91/92 +
in-paper c₁²=8 proof), COMPACT/YM (BRST-closed reduction + connection emergence),
WILSON (A2 classification), MATTER (kinetic-term theorem), DET/R3/HIGGS/FLAV/NU/INFL
(downstream of SPEC). DE magnitude stays an honest concession. See the upgrade
plan / `project_v91_audit` memory.
