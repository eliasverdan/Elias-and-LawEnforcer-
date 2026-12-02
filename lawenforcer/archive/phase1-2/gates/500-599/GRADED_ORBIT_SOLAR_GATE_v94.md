# The graded-orbit solar scan (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 579 — 2026-08-12**
**Certificate:** `scripts/579_graded_orbit_solar_scan.py`
**Commission:** user-directed: run the magnitude-pairing test that g.577
stated as P-A4's falsifiable output. **No postulate is made.** This gate
is a MEASUREMENT with symmetric stakes: it re-runs the committed
g.458/459 full-observable machinery restricted to the graded-orbit class
P-A4 predicts, and reports which way the data falls.
**Consumes:** g.459's committed machinery VERBATIM (`X_ISO = 1/67`,
`LIFT = 0.02`, `sin²θ_ℓ = 0.044` charged rotation, the registered
acceptance bands `S12 (0.268, 0.346)`, `S13 (0.0199, 0.0241)`,
`S23 (0.40, 0.62)`, `RATIO (0.025, 0.035)`, the amplitude envelope
`A (0.485, 0.541)`, real-symmetric entries with free signs, all six
assignment permutations — the g.572 locus rule: the committed assembly is
reused, not reinvented), g.577 (the graded class definition), g.445/458
(the legacy anchors), the standing rules.

## 0. The frozen class and the stakes

**The graded-orbit class (P-A4's leading-order rule, frozen):**
`|b₁| = |b₂| = b`, `|d₁| = |d₂| = d`, signs free — in g.459's
parameterization: magnitudes `(d, d, b, b)`, 16 sign patterns, amplitude
`A = (d + b)/2` in the registered envelope, all 6 permutations. A
2-magnitude slice of 459's 4-magnitude space ⟹ scannable near-
exhaustively (dense grid, no sampling risk).

**The stakes, declared symmetric:**
- **HITS EXIST ⟹ the rule is DATA-VIABLE.** P-A4 survives its stated
  exposure test; the viable pattern space shrinks from 4 free magnitudes
  to 2 WITH full-observable hits; the hit region's structure (ordering,
  `(d, b)` locus, sign patterns) becomes P-A4's sharpened prediction.
  NOT claimed: the solar block solved (the rule is necessary, not
  sufficient; phases/pattern still underived; no ledger change).
- **NO HITS ⟹ the rule is DATA-EXCLUDED at leading order.** Under P-A4
  the cap-flux repair cannot fit the solar set at one spurion power —
  either P-A4 is false or the repair needs beyond-leading structure.
  Then QUANTIFY the required pairing-breaking: scan the neighborhood
  `|b₂|/|b₁| ≠ 1`, `|d₂|/|d₁| ≠ 1` and report the minimal breaking at
  which hits appear — the honest price of keeping both P-A4 and the
  cap-flux repair.
- Either way: record the IO/NO split (459's unrestricted search found
  only NO witnesses; the committed branch is IO-conditional — an IO hit
  in the graded class would be news in its own right).

## 1. Frozen computations

- **T1 — machinery regression (the faithfulness certificate).** Re-run
  g.459's E01–E04 legacy anchors with the reused code: the 445 minimal
  point `(0.4, 0.5, −0.4, −0.5)` proxy-passes, full-fails,
  `s12 ≈ 3.0×10⁻⁴`, NO-like; and the core449 fingerprint's zero-hit
  result reproduces. Any mismatch voids the run (K1).
- **T2 — THE GRADED SCAN.** Deterministic dense grid: ratio
  `t = b/(b+d) ∈ [0.02, 0.98]` (393 points), amplitude (113 points, the
  459 grid), 16 sign patterns, 6 permutations (≈ 4.3M evaluations,
  vectorized as in 459). Count full hits by ordering; record the first
  witnesses and the global nearest-miss (the 459 score function); map
  the hit region if non-empty.
- **T3 — the breaking scan (only if T2 = zero hits).** Neighborhoods
  `|b₂|/|b₁| = 1 + ε_b`, `|d₂|/|d₁| = 1 + ε_d` on a grid of breaking
  sizes: report the minimal `(ε_b, ε_d)` with a full hit.
- **T4 — adjudication + the P-A4 exposure update.** The 577 table's
  exposure row is updated with the outcome; rails: no postulate made,
  458/459's verdicts extended not overwritten, no monolith edit, no
  prediction-row change, rows 2/10 untouched.

## 2. Hand scout (disclosed)

Genuinely uncertain — the honest prior: hits exist ~40–50% (the graded
slice is codimension-2 in the magnitude space where 459's unrestricted
witnesses live; the sign freedom and the LIFT asymmetry could carry it
either way). IO hits ~10% conditional on any hits. This is the first
gate of the week whose outcome I cannot call in advance; that is the
point.

## 3. Pre-registered kills and rails

- **K1 (voids).** T1's faithfulness anchors fail (the reused machinery
  does not reproduce the committed 459 results).
- **K2 (the fork, both branches valid).** T2's outcome selects the
  branch; BOTH are complete exits with their declared deliverables.
- **K3 (rails, verbatim).** No postulate made; the acceptance bands and
  envelope are the REGISTERED 459 values, not retuned; 458/459's nulls
  and witnesses stand; no ledger-row, monolith, or prediction change;
  the D-block stays open; strong CP untouched.

## 4. Declared exits

- **Exit V — THE RULE IS DATA-VIABLE** (hits exist; region mapped).
- **Exit X — THE RULE IS DATA-EXCLUDED at leading order** (zero hits;
  minimal breaking quantified).
- **Exit 3 — MACHINERY (K1).**

*(Everything above this line was written before the script was run.)*

---

## 5. Results (2026-08-12; script 579, **4/4 computed; one disclosed T3 refinement**)

**VERDICT: EXIT X — THE RULE IS DATA-EXCLUDED AT LEADING ORDER — but by a
hair, and the exclusion has sharp structure.**

- **T1 (faithfulness):** the 445 minimal point reproduces its registered
  proxy hit, full-test failure, `s12 = 3.01×10⁻⁴`, NO-like; the core-449
  fingerprint's zero-hit result reproduces. The committed machinery is
  faithfully reused.
- **T2 (the graded scan, ≈4.3M evaluations):** **ZERO full hits** (NO and
  IO both). But the nearest miss is remarkable: entries
  `(−0.862, −0.862, −0.220, −0.220)` — exactly paired — with
  `s13 = 0.0230 ✓`, `s23 = 0.499 ✓`, `ratio = 0.0290 ✓` all IN BAND and
  `s12 = 0.2629` vs the band edge `0.268`: **three of four observables in
  band; a 2% relative miss on the fourth** (459 score 1.53). The nearest
  point sits at the amplitude envelope's top edge.
- **T3 (the refined breaking scan; the frozen coarse grid's `0.30` was a
  resolution artifact, disclosed):** the minimal pairing-breaking with a
  full hit is **ε = 0.20, confined to the BRIDGE pair** (`|b₂|/|b₁| =
  0.8`, mode `b−`) **with the diagonal pairing exactly intact** — landing
  at the `s12` band edge (`0.2681`), NO-like. (At the scanned resolution
  and single-parameter breaking modes.)

### Reading, stated carefully

1. The EXACT leading-order rule dies; the graded EXPANSION survives at a
   natural size: the cap-flux spurion is `O(1)` (`0.51 ± 0.03`), so
   second-order orbit corrections are naturally tens of percent — the
   required 20% is size-compatible. P-A4's exposure SHARPENS rather than
   resolves: **P-A4 + cap-flux repair now requires a specific structured
   correction — bridge-split ~20%, diagonals paired — a far tighter
   target than four free magnitudes.**
2. The bridge/diagonal asymmetry of the required breaking is itself a
   falsifiable fingerprint for any future derivation of the second-order
   orbit structure.
3. **Every hit and near-hit this week remains NO-like** (zero IO
   anywhere) — the tension with the committed IO-conditional branch
   persists and sharpens; JUNO adjudicates.

No postulate made; 458/459 extended, not overwritten; no ledger-row,
monolith, or prediction change. Next free script: 580.
