

## 12. Test PT-A2: the aligned form in every discrete class (17 Nov; unrefereed)

Protocol `PROTOCOL_PTA2.txt` (frozen; witness `working/FREEZE_WITNESS_PTA2.txt`). Scripts `working/pta2_models.py`,
`pta2_run.py`, `pta2_analyse.py`; outputs `pta2_run_run1_output.txt`, `pta2_analyse_output.txt`, `pta2_jobs.jsonl`.
Post-hoc work, outside the protocol: `pta2_posthoc.py`, `pta2_posthoc_output.txt`, `pta2_posthoc.jsonl`.

### 12.1 The frozen result

Four classes (signature of H, sign sII of the type-II term). Record windows, NuFIT 6.0. Best χ² after stage 2:

| class | normal ordering (two hops) | inverted ordering |
|---|---|---|
| (+++, −1) | 49.46 / 49.46 | 242.1 |
| (++−, −1) | 25.85 / 30.67 | 274.1 |
| (+++, +1) | 41.19 / 41.19 | 344.0 |
| (++−, +1) | 53.08 / 85.92 | 90.3 |

Stage-1 seeds in (++−, −1), normal ordering: 30.67, 248.79, 25.85, 82.11. No hop moved its starting point.

**Words, as frozen: normal ordering PT-A2 FAILS; inverted ordering PT-A2 FAILS.** Stage 3 did not run (no class
reached ACCEPTABLE). By the protocol's own sentence, "the referee's point is not confirmed under a frozen search".

### 12.2 What the word does and does not say

The word describes the search. It does not say the form has no fit, because the referee's point
(`working/referee/ref8_polish_jobs.jsonl`, first record) evaluated in my model, class (++−, −1), gives χ² 5.92836,
ACCEPTABLE, max pull 1.58. This was checked before the freeze and the protocol says so ("NOT blind"). The frozen
search, 4 seeds × 800 starts plus two hops, did not reach it. The same coordinates with sII = +1 give χ² 863.7.

Facts that do not depend on that point:
- Inverted ordering fails in every class (best 90.3).
- sII = +1 does not help in normal ordering (best 41.2).
- (+++, −1) reproduces PT-A's 49.46 on all four seeds: that class is searched out and fails.

### 12.3 POST HOC: direct tests of the point (not in the protocol; no word attaches)

All in class (++−, −1), normal ordering.

P1, basin hopping started at the point (6 rounds; no round moved it):

| | χ² | label | max pull | largest pulls |
|---|---|---|---|---|
| record windows, NuFIT 6.0 | 5.928 | ACCEPTABLE | 1.58 | s +1.58, s12sq +1.38, d −1.10 |
| scales free, NuFIT 6.0 | 5.491 | ACCEPTABLE | 1.36 | s +1.36, d −1.34, s12sq +1.16 |
| record windows, θ12 = 0.3088 ± 0.0067 | 7.782 | ACCEPTABLE | 1.91 | s +1.91, s12sq +1.34, d −1.01 |
| scales free, same θ12 | 6.630 | ACCEPTABLE | 1.54 | s +1.54, d −1.35, s12sq +1.05 |

δ_PMNS 344–345° (or 15–16° by the lepton mirror); lightest mass 3.5–3.6 meV. The θ12 datum is the partial NuFIT 6.1
update of the protocol (secondary source; every other datum at 6.0).

P2, basin width: 100 restarts at each perturbation scale, counting those that end within 0.5 of 5.928:
scale 0.05: 21; 0.2: 6; 0.5: 5; 1.0: 1. None of the 400 ended lower.

P3, hit rate of the global search (400 starts, then a hop): the referee's seed 9301 reaches 22.06 and the hop takes
it to 5.9284. Six new seeds 9801–9806 end at 199.5, 70.3, 216.3, 82.1, 211.0, 206.5. With the four frozen seeds
(800 starts each): the point is reached from 1 seed in 11, and that one is the seed it was first found with.

### 12.4 Reading

1. The point is a true local minimum of the aligned form, reproduced by two independent codes, and nothing lower has
   been found in about 8,000 global starts and 400 local restarts. It is not a numerical accident.
2. Its basin is narrow: a 5 % perturbation leaves it four times in five. That is why the frozen search missed it, and
   it means the searches cannot claim to have found every such minimum. "Best found 25.9" is an upper bound on what
   the search reaches, not a statement about the form.
3. It holds under the two checks the protocol would have applied in stage 3: released scales (5.49) and the tighter
   solar angle (7.78, still under the line at 9; the referee guessed "near the line", which is right).
4. Counting: 16 parameters, 18 observables, so two degrees of freedom. χ² 5.93 on two is p ≈ 0.05; 7.78 is p ≈ 0.02.
   The labels of Test Y do not use degrees of freedom, so ACCEPTABLE here means "no pull above 3 and χ² ≤ 9", not a
   comfortable fit. The pulls are spread (strange mass, solar angle, down mass), none above 2.
5. In the author's frozen sense of "survives" (FITS + REPRODUCED + ACCEPTABLE under the θ12 update) the answer by
   the protocol is no, since FITS was not reached. In substance: the fit exists, is isolated and hard to find, is
   marginal on two degrees of freedom, and passes the two robustness checks. Status: **an indication, not a result.**

### 12.5 What this changes

- Section 11.3 ("aligned form OPEN") stays OPEN, with this content: one known acceptable point in one class of four,
  normal ordering only, sII = −1 only.
- θ̄ stays a declared input. Even granted the fit, nothing known enforces [H, F] = 0, so the alignment is a declared
  condition and the count does not drop (as the protocol said in advance).
- Predictions at the point, if it were taken seriously: normal ordering; lightest mass ≈ 3.6 meV; δ_PMNS ≈ 344° or 16°.

### 12.6 Owed

A referee read of this section with independent code (launched 17 Nov). Then, only if it stands: a search designed for
narrow basins (the frozen global search is the wrong tool); the second-order log and two-loop θ̄ at the point; a
reason for [H, F] = 0; the official NuFIT 6.1 table; the (++−) and sII classes for PT-H, PT-Z, PT-CP (section 11.4).
