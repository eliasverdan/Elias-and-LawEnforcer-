# Independent adversarial audit — v94 programme

**Date:** 2026-06-26. **Method:** multi-agent workflow — 19 per-script auditors + 8 adversarial
dimension reviewers (kinematic spine, K3/ADE lattice, gauge reach, determinant/cutoff,
Wick/Krein trace, flavour/neutrino, citations, internal consistency) → every finding
independently **refute-verified** by a skeptic biased to `is_real=false` → synthesis.
79 agents, ~4.5M tokens. All 22 committed scripts independently re-run green (exit 0) before audit.

**Filtering:** 52 raw findings → **30 survived** refute-biased verification (22 knocked down as
false-positives/over-framed). Survivors: **1 high, 10 medium, 19 low** (13 "confirmed", 17 "partial").

---

## Verdict

The programme's *central honesty architecture* — the two-claim split (unconditional rep/lattice
core vs conditional superstructure), the `rem:lambda-det-forward-vs-calibrated` audit, the
internal-note dependency ledger, and the withdrawn Austermann citation — **holds up**. The
mathematics, where the committed scripts actually compute, is correct (so(6,4) symmetric pair,
E8⊃A2⊕E6 index 3, Nikulin conditions, DeWitt fibre curvature −36, relative-ζ regularity). The
audit found **no fatal mathematical error** in the unconditional core.

But it found **two systemic integrity exposures** the prior self-stocktake did not surface, plus
a scatter of honesty-labelling drift between the abstract and the body:

1. **The single most serious issue — cited verification scripts that do not exist in the
   repository.** The paper cites ~25 numbered scripts with specific PASS counts (27, 28, 30, 32–40,
   42, 48, 55–58, 61–64, 71, 76, 77) backing the flavour/neutrino sector, the Higgs/hierarchy
   sector, the Yang–Mills rigidity, and **two load-bearing kinematic theorems** (`thm:n45-multiplicity`,
   `thm:chi-nu-reduction`). Only scripts **88–108** are committed. So the abstract's "verified by
   the committed scripts" is **unsupported** for those sectors, and several "(20/20 PASS)" claims
   cannot be reproduced. A passing-script citation that points to a non-existent script is worse
   than an unverifiable prose claim. *(FLV-3 high; KIN-3, GAUGE-7, FLV-5)*

2. **Script-claim gap — 14 of 19 committed scripts verify something *weaker* than the prose they
   are cited for** (+1 outright mismatch, script 94). None are buggy; the pattern is
   over-attribution: the script checks a correct narrow algebraic fact while the theorem's
   load-bearing step is asserted or imported. Several "checks" are tautological (hardcoded
   literals that compare `3>0`, `19>2`; a hand-typed `gauge_cost` dict; an `index=3` set by
   construction). Only **91, 95, 103, 104** are faithful to their cited claim.

These are both *fixable without new physics* — but as written they are referee-fatal landmines.

---

## Critical & high-severity findings

### [HIGH] FLV-3 — Flavour-ledger verification scripts absent from the repo `(confirmed)`
`scripts/48,55,56,57,58,71,76,77` and Higgs `30,32,33,35,37` are cited (`rem:generation-assignment`
l.25467; thm proofs 26264, 26409–11; tab 26563) but **do not exist** — only 88–108 are committed.
The `A_4`/`Schur` string hits in the committed scripts are the CC heat-kernel `A_4^iso` and the
DeWitt Gram decoupling — unrelated to the flavour A4 group. **Fix:** commit the cited scripts, or
remove the citations and reword the abstract's "verified by the committed scripts" to scope only
88–108.

---

## Medium findings (10) — grouped

### Honesty-labelling drift (abstract overstates vs body's own hedges)
- **CONS-2** `(partial)` — Abstract + internal-note ledger list **"E6 cap selection" and "index-three
  triple" as *unconditional***, but the body marks exactly these `branch-local` (l.244) and
  "derived inside the stable determinant-active class **using the K3 index input**" (l.686–687),
  itself an accepted input. *Fix:* split the abstract's K3/ADE item — unconditional = the Layer-A
  lattice arithmetic *given the placement*; the *selection* of the E8-enhanced locus is branch-local.
- **KIN-1 (K3 dim)** `(partial)` — Abstract states **three generations as a derived output** (l.115),
  contradicted by the paper's own script 99 ("'three generations is derived' remains contingent")
  and 102 ("an honest INPUT … not a separately-derived output") and `rem:colour-period-sources`.
- **KIN-3 (K3 dim)** `(confirmed)` — Intro Objection-2 rebuttal (l.508–517) repeats "derived" with
  no mention that the crepant-cap period condition rests on the no-mixing clause ≡ the 3-gen input.

### Reverse-engineering surfacing in specific numbers
- **DET-1** `(partial; orig high)` — `eq:V-CW-inst` presents **+1.03 as a forward Bernoulli-sum
  output**, but `rem:lambda-det-forward-vs-calibrated` + script 107 say 1.03 is **back-solved**, and
  script 107's first-principles sum gives ≈ **−1.6 (opposite sign!)**. The same number can't be both.
  *Fix:* rewrite `prop:inst-alpha4` proof to state the first-principles value is O(1) with sign/3rd
  digit unpinned, and 1.03 is the calibrated value.
- **FLV-1** `(partial; orig high)` — Each ±1/12 A4 "cell" sign is **exactly the one needed to push
  the measured anchor toward the observed value** (solar ×e^−1/12, reactor ×e^+1/12, Vcb ×e^−1/12,
  Vub ×e^+1/12 — all reproduced exactly). Back-solving dressed as heat-kernel placement. *Fix:* stop
  calling the sub-leading ledger "zero-parameter"; give a **data-blind** rule fixing each sign, or
  relabel the column "post-dicted" and count the 5 sign DOF.
- **FLV-5** `(confirmed)` — Table headline **m_c/m_u = 588 "0 add."** is reached only via a tuned
  g/M_KK; the genuine first-principles value is **1,530 (factor 2.6 off)**, per the paper's own
  `rem:mass-hierarchy-status`. *Fix:* report 1,530 (parameter-free) with 588 flagged conditional.

### Genuine internal contradictions
- **KIN-1 (Wick dim)** `(partial; orig high)` — `prop:gauge-signature` tabulates the Euclidean fibre
  as **(10,0)/SO(10)** by flipping λ>0 mid-paper — the exact error `rem:wick-signature`'s footnote
  brands as *incorrect* ("correct is (13,1)/(9,1)"). λ=−1/2 is a fixed coupling; a Wick rotation
  doesn't change it. *Fix:* change the table row to (9,1)/SO(9,1); delete the λ-flip proof lines.
- **CONS-1** `(confirmed)` — Inflation M_S quoted **three inconsistent ways** (7.1e13 / 7.7e13 / and
  an implied 8.2e13) against a **stale cutoff 4.3e14** (vs mainline 4.970e14). *Fix:* recompute once
  at the mainline Λ and corrected f6/f5, quote one value everywhere.
- **FLV-4** `(confirmed)` — Leptogenesis paragraph uses **M_R~10^13 GeV** (leftover high-scale seesaw
  the framework abandoned for M_R~10^10) and calls **m_3 "the heaviest"** when the framework's
  inverted spectrum has m_3=0 lightest. *Fix:* use M_R~M_KK~10^10 and rename the heavy state.

### Rep-theory subtlety in a load-bearing theorem
- **KIN-1 (Kinematic dim)** `(partial; orig high)` — `thm:n45-multiplicity` / `thm:chi-nu-reduction`
  justify "multiplicity 1" by **Schur on Spin(10)** (45 once in 16⊗16̄). But Spin(10) is *not* the
  geometric group — the structure group's max compact is **K=Spin(6)×Spin(4)**, under which the
  SU(4)-adjoint (15,1,1) appears with **multiplicity 2** (second copy in the 210). The conclusion
  likely survives via the rank-2 Clifford-bilinear argument (Σ^A span exactly Λ²(10)=45, excluding
  Λ³=210), but **the stated justification is wrong**. *Fix:* replace the Spin(10)-Schur appeal with
  the rank-2 Clifford-bilinear selection argument.

### Reproducibility
- **KIN-3 (Kinematic dim)** `(confirmed)` — `27_adjoint_spinor.py` (T9 20/20) and `28_n45_multiplicity.py`
  (T1a–T5c), backing the two theorems above, are **absent**. *Fix:* commit them or add a manifest.

---

## What held up (credit where due)

- **22 of 52 findings were refuted** by the skeptics — the review agents over-reached on roughly
  40% of their attacks, and the verification stage caught it.
- **Faithful scripts:** 91 (sector triple), 95 (no-mixing scope), 103 (seven-seven factorisation),
  104 (the Λ_det reverse-engineering *audit* itself — its honesty is verified).
- **Correct mathematics where computed:** (so(6,4), so(6)+so(4)) symmetric pair with Killing
  signature (−21,+24); E8 ⊃ A2⊕E6 at index 3 with 162 mixed roots in a nontrivial Z3 class;
  Nikulin 1.14.4 conditions for A2(−1)↪Λ_K3; DeWitt fibre R=−36 (n=4); relative-ζ′(0)=Γ(α)/Γ(β)
  on solvable models to >12 digits.
- **Integrity scaffolding confirmed genuine:** the forward-vs-calibrated remark, the internal-note
  ledger, and the Austermann withdrawal are real, load-bearing honesty work — not window dressing.
- The **(7,7)→(13,1) bridge's own scope statement is honest:** script 103 explicitly does *not*
  claim the absolute non-compact trace; the open no-go is correctly conceded.

---

## Lower-severity findings (19) — terse

**Script-claim gaps (over-attribution; none are bugs):** 92 (assumes the load-bearing min-norm
rep-theory step it should prove), 96 (Nikulin conditions hardcoded; "contains E6" asserted not
checked — KIN-4), 99/102 (index=3 set by construction; "equivalence" oversold; 102's gauge_cost
dict is numerology — KIN-7), 100/101 (residual-root counts faithful but weaker than the *selection*
claim; 101 is mostly tautological), 88 (H1 verified only on a 2×2 toy block — KIN-6 Wick), 93/97/98
(faithful-but-narrow), 108 (signature-independence never tested — only n=4 Euclidean), 106
(Morse gap 189 genuine; 1/11 channel split asserted — DET-4).

**Determinant relabels:** DET-2 ("central value of the band" — 4.97e14 is the 63rd log-percentile,
not the center; say "value at central D_CW=0.357"), CONS-4 (M_X "Observed" column is a *derived*
proton-decay bound, not an observation), DET-4 (1/11 = "uniform over d+2 channels" is a modelling
choice, not derived — but Λ moves only ~few % over 1/9…1/15).

**Flavour labels:** FLV-2 ("0 add." table cells consume m_s/m_d=20, V_us=0.2257, Δm² — relabel as
anchors), FLV-7 (solar/reactor angles "not predicted" yet quoted to six figures — add cross-refs).

**Gauge:** GAUGE-6 (Path-B anomaly sub-argument is circular as worded — weaken to "trivially
compatible"), GAUGE-7 (H¹=0 is generic Maschke, makes the explicit Wilson computation decorative;
cites absent scripts 61–64).

**Kinematic/Wick:** KIN-2 ("compact form SO(10)" structure-group wording vs (9,1)), KIN-5
("unconditional" quietly folds in spinor-as-matter + a YM-unitarity selection of the compact
sector), KIN-6 (`thm:covariant-main` GHP cite covers the conformal sign but not the constraint
derivation — make self-contained), KIN-7 Wick (Kontsevich–Segal allowability stated with endpoint
positivity, not the contour condition), KIN-9 (the (S) ultrastatic weak-anticommutation rescue is
narrowly invoked, not re-proved for the gauge-coupled D_X), KIN-4 Wick (bosonic conformal mode vs
spinor D_Y conflated in `def:krein-structure`), KIN-6 K3 ("n_16≥4 inescapable, hence n_16=3" reads
as a non-sequitur — insert "the n_16=4 *competitor* is inescapable but unstable").

**Citation hygiene:** CIT-1 (O'Neill1966 never \cite'd despite 7 prose uses + whole appendix),
CIT-2 (Hosotani1983 never \cite'd despite load-bearing use), CIT-3 (11 further dead bib entries:
GPY1981, tHooft1976, SchoenYau1979, Witten1981PE/1985, Slansky1981, Mohapatra2003, Giulini1995,
Helgason1978, …), CIT-4 (NguyenPolya2021 — "J. Polya" should be "T. Polya").

---

## Prioritised remediation plan

**P0 — integrity-critical (do before any external sharing):**
1. **Resolve the missing-script citations.** Either (a) commit the cited scripts (19–85 range, esp.
   27, 28, 48, 55–58, 61–64, 71, 76, 77, 30–37), or (b) add a prominent **script-availability
   manifest** in `sec:scope` listing exactly which numbered scripts ship with this version + where
   the rest live (commit hash/DOI), and **reword the abstract** so "verified by the committed
   scripts" scopes only 88–108. *(fixes FLV-3, KIN-3, GAUGE-7, FLV-5 reproducibility)*

**P1 — cheap editorial relabels (referee-landmine removal, no new math):**
2. Align the abstract's "unconditional" list with the body's branch-local labels (CONS-2); change
   three-generations "derived" → "equivalent to the no-mixing input" in abstract + intro (KIN-1/KIN-3).
3. Relabel prediction-table cells: "0 add." → anchor disclosures (FLV-2); m_c/m_u 588 → 1,530
   parameter-free (FLV-5); M_X "Observed" → "constraint, derived" (CONS-4); "central value of the
   band" → "value at central D_CW=0.357" (DET-2).
4. Fix the three internal numeric/sign contradictions: prop:gauge-signature → (9,1) (KIN-1 Wick);
   inflation M_S single-Λ recompute (CONS-1); leptogenesis M_R + m_3 label (FLV-4).

**P1 — contained mathematical fixes (real, but no programme risk):**
5. Replace the **Spin(10)-Schur** justification in `thm:n45-multiplicity`/`thm:chi-nu-reduction`
   with the **rank-2 Clifford-bilinear** argument (KIN-1 Kinematic).
6. Rewrite `prop:inst-alpha4`/`eq:V-CW-inst` so +1.03 is the calibrated, not forward, value (DET-1).
7. Make the ±1/12 cell signs a stated data-blind rule, or drop the "prediction/zero-parameter"
   framing (FLV-1, FLV-7).

**P2 — hygiene (an afternoon):**
8. Wire in or delete the 13 dead bibliography entries (O'Neill, Hosotani first); fix Nguyen–Polya
   initial (CIT-1–4).
9. De-tautologise the hardcoded "checks" in scripts 92, 96, 99, 101, 102; add the E6-in-complement
   check to 96 (KIN-4); replace 102's hand-typed gauge_cost dict with computed dof (KIN-7).

**Net:** none of the 30 findings breaks the unconditional core. The exposure is **reproducibility +
honesty-labelling**, concentrated in the conditional superstructure and the citation surface —
exactly where a hostile referee looks first. P0+P1 are a focused editorial pass; only items 5–7
touch the mathematics, and all three are contained.
