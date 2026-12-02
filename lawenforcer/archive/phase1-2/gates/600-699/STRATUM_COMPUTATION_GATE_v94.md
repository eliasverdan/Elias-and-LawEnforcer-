# Gate 687: the stratum computation — spectra and the functional ON the wall (v94)

**Planned certificate:** `scripts/687_stratum_computation.py`

**Registration frozen on 2026-08-21 before the certificate was created or
run.**  Author authorization: the in-session instruction "do a) and b)"
(2026-08-21).  Read-only inputs: the 684 record (EXIT S; the converged
wall probe), the 675 record + `_675_evals.jsonl` + `_675_state.json`
(the frozen functional venue: the SAME `Λ²` anchor and z-sample, for
comparability), the 549 prelude machinery, `workplans/W_REC_WORKPLAN.md`.

**The question.**  684 proved the stratum is computationally accessible.
Compute ON it: the frozen 675 functional at exact wall points, and the
spectra — do NEW LIGHT MODES appear at the wall, and do they carry the
deck charges 684's McKay reading predicts?

**Scout disclosed in full — the predictions under test, so nothing poses
as blind:**

1. **The functional at the wall:** F at the exact `α₆` point (the 684
   probe point) is expected CONTINUOUS with the 675 landscape
   (≈ F(gmin) = −11.804 up to seed noise 0.28).  **The conjugation
   test:** F at the exact leg-swap image (the `α₄` conjugate) is
   expected EQUAL up to seed noise IF the conjugate-pair reading is a
   symmetry of the functional — a clean test 675's scattered endpoints
   could not perform.  Registered blind.
2. **The spectral prediction (the payoff):** at the wall, the collapsed
   cycle's localized states should appear as NEW SMALL EIGENVALUES of
   the core operator `A(0)†A(0)` relative to the interior reference —
   and their deck charge should be NONTRIVIAL, specifically the
   wall-node's own character up to the orientation convention (the
   conjugate-pair charges {χ¹, χ²}).  This is 684's lattice-level
   McKay statement promoted to a falsifiable spectral test.  The z = 0
   venue is chosen because the deck acts there exactly (a fixed
   generic z-sample breaks equivariance; z = 0 is the fixed point);
   the deck operator on the 100-dim domain is
   `D = (2-rep ⊗ U_V) ⊕ RW` at an order-3 coset-1 element, and
   `‖[D, A(0)†A(0)]‖` must sit at solver-residual grade (the
   gamma-projected solutions are equivariant by construction).
3. **The frozen-venue comparisons:** the gap above the rank-4 kernel at
   the frozen z-sample (η₀ reference: 0.217) — does the wall shrink
   it?  Reported as data.
4. **Honest scope:** nothing here selects the stratum as the vacuum
   (675 FAMILY stands); a light-mode confirmation would EXHIBIT the
   deck-charged content that 685's anomaly reading demands, at census
   grade — a convergence to report, not an adoption.

**The frozen protocol.**  Points: `W1` = the 684 `α₆` wall point;
`W2` = its exact leg-swap image; `W3` = the `α₄`-projection of the
deepest 675 descent endpoint; references `η₀` and `gmin` (cached 675
evaluations reused where keyed).  Seed control at `W1` (3 seeds).
Per point: the 675-frozen functional (primary variant, same `Λ²`); the
frozen z-sample spectrum (kernel gap + 8 low modes); the z = 0 spectrum
with the equivariance check and the deck-charge decomposition of any
modes below the frozen threshold `τ = half the η₀ z = 0 reference gap`
(the threshold is defined RELATIVE to the interior reference, frozen
before any wall spectrum is seen).

## Registered exits

1. **EXIT L — LIGHT MODES CONFIRMED:** new sub-threshold modes at the
   wall, deck charge NONTRIVIAL in the conjugate pair, matching the
   684 prediction up to orientation convention.
2. **EXIT G — GAPPED:** no new light modes at the wall — the McKay
   prediction FAILS at spectral grade; reported exactly (a real
   negative).
3. **EXIT A — ANOMALOUS SPECTRUM:** light modes appear but
   deck-NEUTRAL, or the equivariance check fails beyond residual grade
   — a finding about the machinery or the reading, named.
4. **EXIT H/P — evidence/provenance failure.**

Everything above this line was frozen before the certificate was created or
run.

## Audited evaluation record (2026-08-21)

```text
7/7 checks passed -- FIRST RUN
EXIT G -- GAPPED: no new light modes at the wall; the McKay prediction
fails at spectral grade   [AT THE FROZEN RESOLUTION -- see the design
disclosure below]
COMMON_ID=sc687-7ec7c0b99764ea5494d5
PAYLOAD_SHA256=7ec7c0b99764ea5494d5ee4d05a9694cb01b5f8c8fb208f6ac6a6d2cbdcc4b8b
```

**Design disclosure (a registration error, named).**  The frozen
threshold `τ = half the interior z = 0 gap` was calibrated against the
z-sample scale (~0.2); the ACTUAL interior z = 0 reference gap is
`w0[4] = 1e-4` — the core operator has near-zero structure at every
moduli point (the exceptional-cycle scale), so `τ ≈ 5e-5` made
sub-threshold counts vacuous and EXIT G quasi-automatic.  The formal
exit stands AT THE FROZEN RESOLUTION per discipline; the light-mode
question is INCONCLUSIVE at this design, not settled.  The data capture
was also too thin (no full low lists, no median scale, no kernel-rank
diagnostic at z = 0).  A corrected follow-up design is noted below.

**The two REAL findings of this gate:**

1. **The conjugation symmetry is REFUTED (~5σ):** `|F(W1) − F(W2)| =
   1.035` against seed spread `0.21`.  The leg-swap is an exact LATTICE
   automorphism (684) but NOT a symmetry of the committed KN data: the
   dimension vector is leg-asymmetric (`v` legs `(5,4)` vs `(4,2)`) and
   the framing sits entirely on the c₁ leg (`w = (0,3)` split, 686).
   The two strata are lattice-conjugate but PHYSICALLY INEQUIVALENT —
   a census correction to 684's conjugate-pair reading.  **And the
   deepest point yet measured is the FRAMED-leg wall:** `F(W3) =
   −12.164` (α₄ stratum) — the functional prefers to collapse the
   cycle on the leg that carries the three framing legs.  The 686
   framing puzzle and the 675 valley now point at the same leg.
2. **The functional is continuous onto the wall** (`|F(W1) − F(gmin)| =
   0.049` at seed grade) — computing ON the strata is fully validated;
   and the deck-charge machinery is sound (equivariance at `2e-15`).
   **The single measured low wall mode (`λ = 0.00044`) carries deck
   charge 2 — the 684-predicted χ² up to orientation** — suggestive,
   NOT established (see the design disclosure).

**The corrected follow-up, designed and offered (not run):** a
path-tracking gate — the low z = 0 spectrum as a function of wall
distance along `gmin → W1` (and the framed-leg analogue), full low-20
lists with kernel-rank diagnostics and a scale-honest threshold
(fraction of the median), the descending mode identified and its
charge measured en route.  A mode descending to the wall with charge
χ² would establish EXIT L's content properly.
