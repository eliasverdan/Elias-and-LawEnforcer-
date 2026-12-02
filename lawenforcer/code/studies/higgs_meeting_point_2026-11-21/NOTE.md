# Test HSM: the record's light-Higgs self-consistency test at the meeting-point start (21 November 2026)

*Author, 21 Nov, offered "run the record's own light-Higgs self-consistency test at the meeting-point start":
"Yes, run it".*

- *Files:*
  - *`PROTOCOL_HSM.txt`, frozen 16:06:00Z (witness `working/FREEZE_WITNESS_HSM.txt`, prefix sha256 16e3668a…c135, the
    bytes before the marker line).*
  - *`working/hsm_run.py`: GL-HS's search and chain, copied with the start coupling as an argument.*
  - *The control, the six runs and their records, and `hsm_analyze.py`.*
  - *`hsm_family.py`, a reading.*
  - *`working/referee_hsm/`: the referee's report and its own probes.*
- *Refereed 21 Nov: `working/referee_hsm/REFEREE_HSM.txt`, MAJOR REVISION of the reading; the verdict word is
  unchanged. **`DISPOSITIONS_HSM.txt` takes precedence.** This note was revised after the referee's read to follow the
  dispositions, and nobody has re-read the revision.*

## 0. Result

**Higgs window EMPTY at both start couplings, by GL-HS's frozen rules, refereed.** This holds within the cap |E| ≤ 0.01
on the declared PQ-breaking mixing (input (iii)). At Test MP-SC's meeting-point start, with the strict boundary, the
record's own self-consistency test finds no admissible light Higgs: not at the strong limit (t0 = 0), and not at the
offset α_s needs (t0*). (iv) is WRONG at both.

As at GL-HS's points, EMPTY is not one obstruction. It rests on three conditions in three regions:

- **Where self-consistency closes within the cap, the electroweak vacuum fails.** This covers the tan β grid, the
  off-grid pockets and tan β up to the cap. The norm portal gives λ(μ_m) = −0.224 to −0.129. Any vacuum needs more
  than −0.122, and M_h = 125 GeV needs −0.009.
- **Near tan β → 1, the cap decides.** Just beyond it the referee found long-lived vacua with M_h = 116–126 GeV, with
  125 GeV reached at |E| ≈ 0.037–0.046, tan β within 0.4–5 % of 1, at both start couplings.
- **In case H's large-s branch, S1 decides.** There the matched quartic is positive (+0.12; formal M_h 152 GeV), but
  the would-be Higgs is not the lowest doublet.

**What it means.** At the meeting point the light Higgs is either not there or only accommodated, never predicted. Two
points about the cap matter:

- It marks the first-order regime in which the record models the mixing ("first-order regime", GL-H's S2). So the
  125 GeV vacua found at about four times the cap lie outside what the record's model of E controls.
- The mixing is a declared input in any case.

The α_s offset brings the W_R mass to 0.98–1.00 of the matching scale, as intended, but leaves the Higgs sector where it
was.

## 1. Setup

- **Machinery.** GL-HS's library is imported read-only, and its search and chain are copied with the start coupling as
  an argument. The referee's diff confirms these are the only differences.
- **Control.** A same-code check of the chain: it reproduces GL-HS's recorded `1e-05H_sc` solution to 6.3 × 10⁻¹⁰.
- **Settings.**
  - The three R3 cases, matched with MP-SC's F:0.8 one-loop data, which equal the records exactly. The fits'
    matching data differ by 0.04–0.23 % in Λ* and by at most 0.02 % in μ_m.
  - Λ_b = Λ* = 1.0614–1.0627 × 10¹⁵ GeV, boundary B1.
  - λ_N = 10⁴, and λ₀ = 0.41, 0.56, 0.67 for t0* = 0.748, 0.548, 0.459.
- **Conventions.** Every point is an extended-convention GW point, and the two-field part is in the record's form.

## 2. Numbers [C, refereed]

| case | start | refined | self-consistent | admissible | λ(μ_m) of self-consistent | M_WR/μ_m |
|---|---|---|---|---|---|---|
| D | t0 = 0 | 5 (4 fail S1, 1 failed to refine) | 0 | 0 | — | — |
| D | t0* | 5 (fail S1) | 0 | 0 | — | — |
| S | t0 = 0 | 5 (fail S1) | 0 | 0 | — | — |
| S | t0* | 5 (fail S1) | 0 | 0 | — | — |
| H | t0 = 0 | 19 | 15 | 0 | −0.224 to −0.167 | 0.822–0.845 |
| H | t0* | 19 | 10 | 0 | −0.180 to −0.175 | 0.978–0.999 |

- **Composition at t0 = 0.** 11 of the 15 self-consistent states are φ_u-dominated (φ share of h ≥ 0.80, y =
  y_t/cos β). Two are mixed and two σ-dominated.
- **Composition at t0*.** Every grid solution sits at a fourfold near-degeneracy: the levels lie within 10⁻⁸ to
  9 × 10⁻⁶ v², and y ≈ 0.607 is set by the φ/σ crossing. Whether S3 passes there depends on the root finder's
  resolution, so the count of 10 carries no weight.
  Robust φ_u solutions appear only off the grid, at tan β 0.87–0.97, and they also fail the vacuum. GL-HS's caveat on
  f = 10⁻⁵ applies.
- **Model P near misses.** The model-P candidates at D t0*, S t0 and S t0* miss S1 by only 3–4 × 10⁻⁵ v².
- **Off the grid (the referee's refinements).**
  - The pockets at f = 0.5681 and the tan β → 1 end at case D hold self-consistent solutions, with λ = −0.222,
    −0.173, −0.192 and −0.172. None is admissible.
  - The large-s strip at D and S, which the run did not search, has no root at tan β 0.02 and 0.05, and S1 fails
    there.

## 3. The link to Check SO

The conclusion stands; the first version of this note gave the wrong reason for it.

- **The near-window doublets are not self-consistent compositions.** At all six settings, y > 0.85 occurs only with a
  φ share of h ≤ 0.29. The top fit would then need tan β ≳ 1.5, where the b/τ fit forces the down state to σ_d and S1
  fails.
- **For cases D and S they are pure φ_d, which composition excludes** (m_t = 0).
- **The route towards the window** is the declared mixing near tan β → 1, not a larger y.

This check was run for B1 at t0 = 0 and t0* only, with F:0.8's matching data.

## 4. Predictions (scored after the referee)

| | Prediction | Outcome |
|---|---|---|
| H1 | the control passes | held (same-code, 6.3e-10) |
| H2 | EMPTY at t0 = 0 | held |
| H3 | EMPTY at t0* | held |
| H4 | self-consistent solutions at case H only, on the grid | held as worded; fails off the grid |
| H5 | two-field parts negative; −0.25 to −0.10 at t0 = 0; less negative at t0* by 0.01–0.05 | held; held; held on average only |
| H6 | any admissible M_h below 122 GeV | vacuous |

## 5. Limits

- The search was not re-run independently. ORDER's multistart, the threshold terms, the SM side and (iv) come from
  the library.
- tan β → 1 was probed on one branch per setting, and not at D t0* or S t0. (iv) was not computed beyond the cap.
- The λ_N = 10³ convergence check and GL-H's iteration control were not run.
- Only B1 and the one-loop points were used, and Λ* was held fixed at t0*.

## 6. Record lines applied (after the referee)

- `../second_observable_2026-11-21/NOTE.md`: a dated rider recording that the open item has been run, with the
  qualification.

## Rider, 22 Nov 2026 (audit HA; appended, the lines above are unchanged)

- EMPTY here is a statement at mu_m. `../higgs_matching_audit_2026-11-22/` (refereed once; `DISPOSITIONS_HA.txt` takes
  precedence) finds that the one-loop light quartic at these solutions moves by 0.12-0.15 between mu_m and 4 mu_m,
  driven by the scalon stiffness B. So the verdict is not established at one loop.
- Two further items:
  - at t0 the solution with tan b 0.8 has |E| = 7.2e-3, 7 % of K;
  - 13 of the record's 46 B1 solutions carry a second doublet far below m_R, which the SM matching ignores.

## Rider, 22 Nov 2026 (computation CB; appended, the lines above are unchanged)

- `../scalon_stiffness_two_loop_2026-11-22/` (refereed once, MAJOR REVISION; `DISPOSITIONS_CB.txt` takes precedence)
  added the two-loop potential at three of these solutions (t0 tan b 0.2 and 0.8, t0* tan b 0.8).
- At mu_m the two-loop light quartic is -0.20, -0.14 and -0.18 (one loop: -0.18, -0.13, -0.17). It stays below the
  vacuum threshold, so EMPTY at mu_m survives two loops.
- Label B-UNCONTROLLED: at 4 mu_m the two-loop potential has no D5 vacuum. The verdict across scales is not established.
