

## 13. Test PT-A3: a search with shown power (17 Nov; unrefereed)

Protocol `PROTOCOL_PTA3.txt` (frozen; witness `working/FREEZE_WITNESS_PTA3.txt`). Scripts `working/pta3_run.py`,
`pta3_analyse.py` (with `pta2_analyse_lib.py`, the `detail` routine of PT-A2 copied verbatim); outputs
`pta3_run_run1_output.txt`, `pta3_analyse_output.txt`, `pta3_stageA.jsonl`, `pta3_stageB.jsonl`, `pta3_stageC.jsonl`.
Read with `DISPOSITIONS_PTA2.txt`.

### 13.1 Design

The 13 charged observables depend on 13 of the 16 parameters and not on the class or the ordering. Stage A solves
that sector alone (neutrino errors × 10⁶) from 8,000 starts per signature of H, all signs of F, G′, s, t sampled.
Stage B starts 12 neutrino scans (t_D, v126, v_t) from every charged solution, for each of the four classes and both
orderings, with the full data. Stage C polishes the best 20 and hops from the best. Not blind: the known solution in
(++−, −1), normal ordering, is the calibration, with its word fixed in advance.

### 13.2 Result

Stage A: (+++) 990 admissible end points with charged χ² ≤ 9 (259 exact), 665 distinct; (++−) 1011 (136 exact),
759 distinct. The cap of 1500 was not reached.

| class | normal ordering | inverted ordering |
|---|---|---|
| (+++, −1) | 36.86 POOR — NOT FOUND | 242.1 POOR — NOT FOUND |
| (++−, −1) | **5.928 ACCEPTABLE — FITS** | 274.0 POOR — NOT FOUND |
| (+++, +1) | 41.19 POOR — NOT FOUND | 634.0 POOR — NOT FOUND |
| (++−, +1) | **6.668 ACCEPTABLE — FITS** | 378.5 POOR — NOT FOUND |

**Calibration: CALIBRATED.** The search, started from nothing, reaches χ² 5.9284 with lightest mass 3.618 meV in
(++−, −1), normal ordering.

The two FITS are the known solution (DISPOSITIONS_PTA2.txt): the same H, F, r, s, t_u to a few per cent; lightest
mass 3.62 / 3.58 meV; δ_PMNS 15.6° / 15.2° or the mirror; v_t on the lower band edge in both; 15 active coordinates,
Jacobian rank 15, so three degrees of freedom; largest Yukawa coupling 0.37. Stage B found exactly one distinct end
point with χ² ≤ 9 in each of the two classes and none anywhere else. The polished lists show the neighbours already
known (6.417, 12.06 for sII = −1) and one more for sII = +1 (7.381, not examined).

### 13.3 Reading, with the limits

1. As far as a search with demonstrated power can tell, the aligned form has one fit: normal ordering, signature
   (++−), either sign of the type-II term. This replaces "one known point, nothing else shown" of the PT-A2
   dispositions.
2. (+++): best 36.86 (sII = −1) and 41.19 (sII = +1) from about 8,000 scans on 665 charged solutions each; no end
   point below 30. PT-A2 had 49.46 and 41.19. Inverted ordering: nothing below 240 in any class.
3. How much power: the known solution was hit by 3 of 9,108 stage-B starts in each (++−) class. So a solution of the
   same kind elsewhere would be expected a few times and missed with a probability of order 5 % (Poisson, mean 3);
   a solution with a narrower basin, or one far from every exact charged solution, could be missed more easily.
   NOT FOUND is a search result, not a proof.
4. Not understood: the nearest kept stage-A solution to the known point's own charged solution is 0.43 away in the
   engine's coordinates, more than the rounding of 0.05, yet the scan reaches the known point. Either the exact
   charged solutions are not isolated (a soft direction) or a neighbouring solution feeds the same basin. If the
   former, "discrete set" in the protocol's design idea is wrong and the enumeration is a sampling. Put to the referee.
5. Unchanged: three degrees of freedom, p ≈ 0.12 (0.05 with the partial θ12 update); the fit is pressed against the
   lower edge of the v_t band; nothing enforces [H, F] = 0, so θ̄ stays a declared input.

### 13.4 Status

Aligned Hermitian form: one solution, found twice by independent codes and now by a frozen search from scratch.
In the sense the author asked ("see if it survives"): it survives a search with power and the robustness checks of
PT-A2 (free scales, partial θ12 update), at a marginal goodness of fit and on a window edge. If taken as a
description of nature it gives normal ordering, lightest mass 3.6 meV, δ_PMNS near 15° or 345° (NuFIT's preferred
region for normal ordering does not single out either). It lowers no input count.
