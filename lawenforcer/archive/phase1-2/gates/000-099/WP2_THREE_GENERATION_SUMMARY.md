# WP-2 — K3 three-generation theorem: verification scripts 91 & 92

**Date:** 2026-06-24
**Status:** the two phantom scripts are now REAL and PASSING; the GEN3 lattice/action
argument is computationally verified. Paper compiles clean (345 pp, 0 undefined
refs/cites/errors). The deeper "is c1²=8 forced" question is **firmed up but not fully
closed** — honestly scoped (see below).

## What WP-2 set out to do
The audit's GEN3 verdict: "three generations NOT DERIVED — c1²=8 imported (Austermann);
same-boundary classes with other indices exist." And P0 had flagged scripts 91/92 as
cited "(15/15 PASS)" but **non-existent** (an integrity defect). WP-2 writes the real
scripts and firms the in-paper argument.

## Deliverables

### Script 91 — `scripts/91_sector_triple_lattice.py` (18/18 PASS)
Verifies, by explicit exact-arithmetic construction, every lattice claim of
`thm:regular-z3-k3`:
- E8 has 240 roots; the maximal-rank embedding `A2 ⊕ E6 ⊂ E8` with `E6 = A2⊥`:
  **72 + 6 + 162 = 240** (the 72/6/162 counts uniquely pin E6×A2).
- The 162 mixed roots split **81 + 81** by nonzero A2-discriminant class in `Z₃`.
- Each mixed root projects to E6-part |norm| **4/3** and A2-part |norm| **2/3** (sum 2)
  — the `(27,3)+(27̄,3̄)` weights.
- Discriminant groups `Z₃`; **Nikulin gluing `q_{E6}+q_{A2}≡0`** (anti-isometry).
- Per-sector spin^c index `(4·(−2)+16)/8 = 1`, total **3** (= the c1²=8 count).

### Script 92 — `scripts/92_period_fixed_selection.py` (13/13 PASS)
Verifies `thm:period-fixed-selection` on the actual K3 lattice `E8(−1)²⊕3H` (signature
(3,19) confirmed) with a genuine indefinite period 3-plane `Σ⊥E8^(1)`:
- Action decomposition `A(2u) = 4(|a²|+(b⁺)²+|(b⁻)²|)` — verified on 2000 random
  (class, period) pairs.
- Unique minimum `A=8` at root classes (b=0, |a²|=2) — per-sector index 1.
- **Isotropic competitors (u²=0, index 2) have `A≥16`** — verified period-independently
  over 200 random admissible periods (min A_iso = 16.14).
- Index ledger: u²=−2 → index 1; u²=0 → index 2.

### Paper updates
The two P0 "verification pending" notes (lines ~6165, ~6229) replaced with the verified
results (18/18, 13/13). The integrity gap (phantom "15/15 PASS") is now closed: the
scripts exist, pass, and are honestly scoped.

## Honest scope — what is and isn't proven
**PROVEN (now computationally, exactly):**
- The full `E6×A2 ⊂ E8` lattice structure, the 81+81 sector split, the Nikulin gluing,
  the per-sector index → 3 generations (= c1²=8).
- **The "other-index" competitors the audit worried about are EXCLUDED:** isotropic
  index-2 classes have `A≥16 > 8 = A(root)` period-independently. So *given the period
  condition*, the action-minimizing class in each nontrivial sector is exactly the
  c1²=8 (per-sector u²=−2) one — this is a real strengthening of GEN3.

**STILL INPUT (not closed by WP-2):**
- The **crepant-cap period condition `Σ⊥E8^(1)`** itself — supplied by
  `thm:colour-period-root-summand` + `cor:derived-period-condition` (the stable-saddle
  orbifold limit), still the load-bearing geometric input.
- The **Wilson-stability step `r>4/3`** that selects n_16=3 over 4
  (`prop:hosotani-closure`).
- Chirality / cokernel-vanishing / no-exotics (the audit's full ask) — not addressed
  here.

**Net:** GEN3 moves from "imported + phantom-verified" to "lattice arithmetic and the
index-2 exclusion genuinely verified; reduced to two clearly-stated inputs (period
condition, Wilson stability)." The Austermann import is now a cross-check, not the sole
support, for the count — but the period condition replaces it as the thing that must be
independently established. Do NOT claim three generations is fully derived.

## Period-condition work (scripts 93, 94, 95) — the "natural next step"
Continuing toward discharging the period condition `Σ⊥E8^(1)` (the cap half `Σ⊥E6`
from the stable-saddle limit + the colour half `Σ⊥A2` from `thm:colour-period-root-summand`),
I found **two more phantom scripts** (93, 94) cited as "verified"/"24/24 PASS" but
non-existent — the same integrity defect as 91/92. Now closed:

- **`scripts/93_action_to_ade_inventory.py` (22/22):** gravitational quadratic-form
  positivity (`(125/4,−2,2)→373/12,2,2`; Ω²-augmented `2999/96,31/8,47/16`; domination
  c=1, 31/16); the **index-3 lattice decomposition** (`[E8:A2⊕E6]=3`, `d(A2)d(E6)=9`,
  ranks 2+6=8, `E6⊥⊗Q=A2⊗Q` corank 2 → the orthogonality equivalence `eq:period-iff`);
  ADE inventory.
- **`scripts/94_bps_period_stability.py` (25/25):** the GB/signature coherence identity
  `8π²(χ−1/|Γ|)=12π²(r−η_sign)` for A1,A2,A5,D4,E6 (12, 64/3, 140/3, 39, 167/3); the
  `η_sign` closed form + cyclic `cot²` identity; the period-stability bounds (i)–(iii) +
  strict selection `8+16ε<16−32√ε` (threshold `ε*=(√5−2)²≈0.0557`), confirmed on the
  real K3 lattice with tilted period at ε≈0, 0.01, 0.053. (Paper "24/24"→"25/25".)
- **`scripts/95_nomixing_clause_scope.py` (7/7) — the honest crux:** demonstrates that a
  **primitive, negative-definite A2 mixing with 3H and admitting unbroken SU(3) EXISTS**.
  So the **no-mixing clause** (`thm:colour-period-root-summand`, the audit's flagged
  "conclusion-as-hypothesis") is **NOT forced by lattice positivity** — it is a genuine
  geometric input (colour gauge-enhancement (−2) cycles placed in an E8(−1) ADE block,
  not 3H). Recorded honestly in `rem:colour-period-sources`.

**Net for the period condition:** verified at the lattice/coherence/stability level
(scripts 93/94, integrity gap closed); the two inputs it rests on are now sharp —
(a) the stable-saddle orbifold limit (cap half), (b) the no-mixing clause (colour half),
the latter shown explicitly to be a geometric assumption, not lattice-forced.
**Fully discharging the period condition = proving the no-mixing clause = the WP-5
A2-embedding classification** (show every SU(3)-realising primitive A2 in the
determinant-active saddle is, up to isometry, the E8-block placement). NOT closed here;
the synthesis rated this "may not be closable."

## Next candidates
- **WP-5 (A2-embedding classification)** — the real remaining GEN3 gap (prove no-mixing).
- Or the kinematic-core split (Phase-A publishable weak claim).
- Or WP-3/4 (compact-sector reduction + YM connection emergence).
