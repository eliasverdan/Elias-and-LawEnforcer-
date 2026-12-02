# Gate 680: P-GMA forcing — does the flow-geometric condition cut the state class, and does it pin a number? (v94)

**Planned certificate:** `scripts/680_pgma_forcing.py`

**Registration frozen on 2026-08-21 before the certificate was created or
run.**  Author authorization: the in-session instruction of 2026-08-21
("write and run the certificate") following the 679 report.  Read-only
inputs: the 678 freeze (`39f7abe9…`, A2/A3), 679's CAL-PASS record (the
flow-geometric narrowing), the 663/664 records, `canon/LOGICAL_CHAIN_v94.md`
(the g.535 comparison needle), `workplans/W_AC_WORKPLAN.md`.

**The frozen test (A2 + the 679 narrowing).**  On the committed venue
(tower `ω_l = l + 3/2`, `l = 0..200`; quasi-free CAR; one-particle
modular operator `Δ₁ = B/(1−B)` for symbol `B`), a candidate state is
FLOW-GEOMETRIC iff its modular flow acts as RIGID time translations:
`Δ₁^{is} = T_{a(s)}` with `T_a = e^{iah}`, one `a(s)` for all modes.

**Scout disclosed in full — the expected theorem and both expected
verdicts, so nothing can pose as blind:**

1. **The expected characterization (record-new, though standard
   mathematics — the quasi-free Takesaki statement):** flow-geometric
   ⟺ `log(B/(1−B)) = −β′h` for a constant `β′` ⟺ `B` is the Fermi
   symbol of `h` at SOME inverse temperature — i.e. the selected
   subclass is exactly the KMS FAMILY of the committed evolution.
   Group-generator uniqueness gives ⟹; the Fermi computation gives ⟸.
   663 proved the declared state HAS the property; the record never had
   the UNIQUENESS-of-the-family converse.  On degenerate levels a rigid
   translation acts scalarly, so the argument survives multiplicities;
   the certificate works at 663's scalar venue and notes this.
2. **F-A1 expected to FIRE — at CLASS grade, honestly labelled:** the
   family is nonempty (the declared state), PROPER (generic Bogoliubov
   perturbations fail — two witnesses frozen: a diagonal two-temperature
   symbol, and a level-mixing rotated symbol), and strictly beyond the
   Hadamard comparison class (g.535).  **What it does NOT do: pin a
   number.**  `β′` remains free — exactly 664(iii)'s no-horizon wound —
   and the family is TWO-SIDED (`β′ ≤ 0` members pass too: the tracial
   `B = 1/2` has `K = 0 = 0·h`, and negative-`β′` Fermi symbols are
   flow-geometric; a positivity refinement would need a passivity-type
   principle the record does not contain — judgment remark only).
3. **F-A2 expected NOT to fire, by explicit anti-tuning:** within the
   selected family, relative data are functions of FREE temperatures.
   The certificate will exhibit this constructively: `S_rel(β₁‖β₂)` is
   finite on the tower (per-mode exponential tails — note this also
   defeats the third kill: unlike 664's Wilson/trivial pair, KMS pairs
   at different temperatures are NOT disjoint here), continuous, and
   sweeps a wide range — so it can be TUNED onto committed values
   (the certificate will solve for pairs hitting `κ_x = 0.0286` and
   `ln(Λ_det/v) ≈ 28.74` explicitly, EXHIBITING the tuning curves).  A
   match whose preimage is a continuum, with nothing committed pinning
   the pair, forces nothing.
4. **Kills expected NOT to fire:** not all pass (witnesses), not none
   (the family), not all-disjoint (finite `S_rel`).

Registered blind: every computation (the characterization residuals,
the witnesses, the `S_rel` grid, the tuning solves), and whether the
expected structure survives contact with the numbers.

## Registered exits

1. **EXIT F1 — F-A1 FORCED AT CLASS GRADE; F-A2 NOT FORCED:** the
   flow-geometric condition selects exactly the (two-sided) KMS family
   of the committed evolution — proper, nonempty, beyond-Hadamard; no
   number is pinned (`β′` free; the 664(iii) wound travels).  **683
   then adjudicates: by the frozen bar P-GMA becomes formally
   adoption-ELIGIBLE via F-A1, and the adoption decision must weigh
   that the forced content is a CLASS, not a datum — an author call
   with the price stated.**
2. **EXIT F12 — both candidates forced** (a committed structure pins a
   pair and its relative datum lands at record precision — not
   expected).
3. **EXIT N — neither forced** (a kill fires: all-pass, none-pass, or
   all-disjoint).
4. **EXIT X — the characterization FAILS** (the declared state's
   family is not what 663's theorem implies — a contradiction-grade
   finding).
5. **EXIT H/P — evidence/provenance failure** (incl. the 652 ban).

Everything above this line was frozen before the certificate was created or
run.

## Audited evaluation record (2026-08-21)

```text
8/8 checks passed -- RUN 4 (run-history disclosures below)
EXIT F1 -- F-A1 FORCED AT CLASS GRADE; F-A2 NOT FORCED: the GMA
condition selects exactly the KMS family, pins no number
COMMON_ID=sc680-e3c47f8a72688054e83a
PAYLOAD_SHA256=e3c47f8a72688054e83a51bc93dee8850a83e5b104a30aad74c29d26d15f87b0
```

**Run history (disclosed; all three corrections evaluator-side, no
frozen target touched).**  Run 1 (6/8): the negative-temperature Fermi
branch saturated in floats (`B → 1.0` exactly, so `B/(1−B)` divided by
zero) and the resulting NaNs were SILENTLY DROPPED by `max()` — a
latent evaluator hazard now fixed with the analytic `D₁ = e^{−βh}`
identity (663's own) plus explicit finiteness assertions; and the
second tuning bracket missed (the 201-mode venue saturates near
`S_rel ≈ 16` at `β₂ = 0.05`; the target lives in `(0.02, 0.2)`).  Run 3
(7/8): the logit consistency check cancelled catastrophically at
`B ≈ 1` (`log1p(−B)` on a pre-rounded `B`); repaired via the
opposite-sign Fermi factor.  Run 4: 8/8.

**THE CHARACTERIZATION (record-new, the quasi-free Takesaki
statement).**  On the committed venue, a quasi-free state is
flow-geometric — its modular flow acts as RIGID time translations —
iff its symbol is a Fermi function of `h` at some inverse temperature:
`log(B/(1−B)) = −β′h`.  ⟸ verified to 2.9e-14 including a
negative-`β′` member and the tracial point (the family is TWO-SIDED);
⟹ by generator uniqueness, with BOTH frozen witnesses failing the
rigid-translation test (mode-dependent translation spread 1.0;
level-mixing `‖[K,h]‖ = 0.36`, `|U₀₁| = 0.34`).  663 proved the
declared state's MEMBERSHIP; the record never had the UNIQUENESS of
the family.

**F-A1: FORCED AT CLASS GRADE.**  The selected subclass is exactly the
two-sided KMS family of the committed evolution — nonempty (the
declared state), proper (the witnesses), strictly beyond the Hadamard
comparison class (g.535).  **No number is pinned:** `β′` is free (the
664(iii) no-horizon wound travels), and the orientation `β′ > 0` is
NOT delivered by GMA alone (a passivity-type principle would be a
further, uncommitted input — judgment remark).

**F-A2: NOT FORCED — the anti-tuning exhibited constructively.**
`S_rel` is finite across the grid (kill 3 dead: unlike 664's
Wilson/trivial pair, KMS pairs are not disjoint here; last-mode tail
6.7e-25), and the committed values are hit by TUNING CURVES, not
points: `S_rel(β₁, 1.0) = κ_x = 0.0286` at `β₁ = 1.237128…`, and
`S_rel(50, β₂) = 28.74` at `β₂ = 0.027827…` — continuum preimages,
nothing committed pins a pair.

**Consequence for 683.**  Under the frozen bar (calibration passed AND
a frozen candidate forced), **P-GMA is formally adoption-ELIGIBLE via
F-A1** — the first forcing candidate to fire in the successor-dynamics
sequence — while P-DTN (682 EXIT N) heads to decline.  The 683
adjudication must weigh, with the author, that P-GMA's forced content
is a CLASS, not a datum: adoption buys "the g.604 declared polarization
upgrades from an unexplained choice to the unique flow-geometric (KMS)
family of the committed evolution, with `β` irreducible" — at the
price of one declared principle (the GMA axiom plus its declared-price
inclusion structure, per the 678 freeze).
