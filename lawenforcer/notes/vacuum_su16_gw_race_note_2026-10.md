# The su(16) Gildener–Weinberg race on the 80 fields (21–22 October 2026; completed 15 November 2026)

*Another session started this race on 21 Oct, from the 21 Oct stock-take; the author said "id rather try 3(b) first".
Run 1 stopped INCOMPLETE and the folder had no NOTE until now. Test Q9-GW (`N/q9_gw_2026-11-15/`) completed it on
15 Nov. Its referee read runs 1 and 2 and this NOTE's draft.*

- *Files: `working/` (listed in §5).*
- *This NOTE is adopted from Agent R's draft (`N/q9_gw_2026-11-15/working/RACE_NOTE_DRAFT.txt`), with the referee's
  findings applied (`N/q9_gw_2026-11-15/DISPOSITIONS.txt` takes precedence).*
- *Labels: [R] record; [C] computed in runs 1–2 or in Q9-GW; [I] inference.*

## 0. Status

- **The race is complete. The verdict is BAND.**
  - At all ten sampled points with 1.018125 ≤ κ ≤ 1.056875, D5 is the first flat direction, and its GW vacuum is the
    deepest state found by a 120-start arena.
  - This is model building. The su(16) exchange carries the compact sign, against the bundle's SO(6,4) sign, and κ is
    declared.
- **History.**
  - Run 1 (22 Oct) completed 17 of its 18 tasks. The task at κ = 1.04 died of a full disk, not of physics or code, so
    the verdict was INCOMPLETE.
  - Run 2 (15 Nov) resumed run 1's file with the unchanged frozen driver and added κ = 1.04, which is D5-GW.
  - The protocol, the code and run 1 were committed on 24 Oct (01e6e3a), after run 1. Run 2 and the post-run notes
    are not committed (RACE_FROZEN.txt N1–N5).
- **The doublet question** the race left open is answered by Test Q9-GW Part C, not here. Can a light electroweak
  doublet exist at these vacua? It was tested by tuning the lighter doublet massless with a Pati–Salam-invariant common
  bidoublet mass, in the GW reading, at one loop and one family:
  - At the four sampled points where the up-type doublet is the lighter one (κ = 1.05–1.056875), the tuned doublet's
    own vacuum is 100–340 times deeper than the tuned D5 vacuum, and 11–14 times deeper than the untuned one.
  - At the down-type points (1.025–1.04), the induced H mass lifts D5 above the symmetric point before the doublet is
    massless.
  - No point lies between 1.04 and 1.05, and that gap contains the record's m_R (κ ≈ 1.046). The trends and the
    referee's generic argument (Q9-GW NOTE §0) make a pass there implausible.

## 1. The question and the model [R: `working/RACE_FROZEN.txt`, prefix sha256 ecc337e5…c355]

- **The question** (option 3(b) of the 21 Oct stock-take):
  - At κ = 1 the su(16) exchange's tree potential is a pure double trace. D5, E, the spread state and the Higgs
    condensate are then degenerate at tree level, and the running decides the vacuum.
  - Does D5 go flat first in a GW race? Does the up-type doublet stay heavy enough?
- **The model** (R1):
  - The 80 fields of the bidoublet test: 72 for H and 8 for the complex bidoublet Φ.
  - The tree quartic at μ0 = Λ = 1 is lam_spec + κ lam_X16. Here lam_X16 is the su(16) check's exchange of the
    traceless part of the whole Weyl density, −b[Tr(M†M)² − (Tr M†M)²/16], with the compact sign.
  - There are no tree masses. It is one family, with the record's Y0 and g0.
  - The flow is the resummed RK4 flow of treatment T2. V_eff is the tree plus one loop (MS-bar, Landau gauge) plus the
    parent's fermion wall.
- **Per κ** (R2–R3): find the first full-space flat direction t1, then the GW radial minimum and the polished vacuum,
  and run a 120-start arena. A point is D5-GW iff its GW vacuum is PHI0 (Φ = 0, H on D5's orbit) and nothing deeper is
  found.
- **The scan** (R4): κ = 1.000 and su(16)'s rank-one window 1 < κ < 16/15, with bisection.

## 2. The runs [C]

- **Run 1** (21–22 Oct; `race_run1.json`, `race_run1_output.txt`):
  - Phase K passed. 17 of 18 tasks completed (11 grid points and 7 bisection points).
  - κ = 1.04 found t1 = −4.1964985, then died writing its state: "OSError: [Errno 28] No space left on device"
    (l.224-242).
- **Run 2** (15 Nov; `race_run2.json`, `race_run2_output.txt`):
  - Run 1's file was copied byte for byte, then run through the frozen driver (`race_run.py 2 K GRID BISECT VERDICT`).
  - Phase K passed again, and only κ = 1.04 ran. Its nodes and t1 secant repeat run 1's logged lines to every printed
    digit.
  - The authoritative keys are `verdict`, `intervals` and `labels`. `failed_tasks` and `missing_grid` describe run 1
    (N2, N5).

## 3. What the race shows [C: `race_run2.json`]

**3.1 Labels.**

| κ | Label | t1 | First flat direction | Vacuum or competitor | R_E − R_D5 at t1 |
|---|---|---|---|---|---|
| 1.000 | OTHER-FIRST | −8.665 | colour-breaking H | a deeper OTHER exists | +3.87e-2 |
| 1.002–1.015 | OTHER-FIRST | −8.61 to −8.14 | the same class | OTHER, deepest found | +3.90e-2 to +4.02e-2 |
| 1.0175 | NOT-GLOBAL | −7.833 | D5 | PHI0; an OTHER state 1.0 % deeper | +3.85e-2 |
| 1.018125 | D5-GW | −7.730 | D5 | PHI0, deepest found | +3.79e-2 |
| 1.01875 | D5-GW | −7.627 | D5 | PHI0 | +3.73e-2 |
| 1.02 | D5-GW | −7.421 | D5 | PHI0 | +3.60e-2 |
| 1.025 | D5-GW | −6.598 | D5 | PHI0 | +3.11e-2 |
| 1.03 | D5-GW | −5.782 | D5 | PHI0 | +2.65e-2 |
| 1.04 | D5-GW | −4.197 | D5 | PHI0 | +1.80e-2 |
| 1.05 | D5-GW | −2.673 | D5 | PHI0 | +1.07e-2 |
| 1.055 | D5-GW | −1.920 | D5 | PHI0 | +7.45e-3 |
| 1.05625 | D5-GW | −1.730 | D5 | PHI0 | +6.65e-3 |
| 1.056875 | D5-GW | −1.635 | D5 | PHI0 | +6.25e-3 |
| 1.0575, 1.06 | NO-GW | −1.539, −1.149 | D5 | the radial minimum sits on the fermion wall | +5.9e-3, +4.3e-3 |

- **Verdict (R5): BAND,** D5-GW on [1.018125, 1.056875] (width 0.039). NOT-GLOBAL lies below it and NO-GW above it.
- **The lower edge.**
  - For κ ≤ 1.015 the first flat direction is an H direction off D5's orbit. It is not rank one (singular-value ratios
    1 : 0.57–0.65 : 0.57–0.65 : 0.57–0.65), it breaks colour (colour marginals (½, ½, 0, 0)), and it carries a 6–10 %
    sextet fraction.
  - This class differs from the C4 decuplet that the GW test's H-sector run found first. Here the C4 decuplet is not
    flat at t1 (R_C4(t1) = +0.017).
  - At 1.0175 D5 goes flat first, but the colour-breaking state is 1.0 % deeper (40 of 120 starts).
- **The upper edge.** At 1.0575 and 1.06 D5 still goes flat first, but its GW radius passes the fermion wall
  (s_wall = 0.916 μ0).
- **At every D5-GW point:**
  - t1 = t_D5 to 3e-14;
  - D5 is flatter than E at t1 (the brief's η_eff > 0);
  - the RG identity dR/dt = 2B holds to 1e-8;
  - 79–111 of the 120 arena starts reach D5's orbit, and none goes deeper. The arena is a finite search.

**3.2 Scales.** μ0 = 9.766e14 GeV (Test M's Λ; `e2e_common.LAM_GEV`).
- The vacuum scale rises steeply with κ, and ln(mass) is linear in κ. The ν_R Majorana mass runs from 7.8e11 GeV at
  1.018125 to 7.9e14 GeV at 1.056875.
- BIG's m_R = 4.518e13 GeV is the tree-level W_R mass (BIG l.4410-4412). The race's W_R reaches it at κ ≈ 1.046
  (κ − 1 ≈ 0.046). The record's Majorana comparator, M_N = 1.479e14 GeV, is reached at κ ≈ 1.048.
- This is a scale match only. The race's g_L and g_R differ by 5 % at t1, against the record's exact-parity matching.
  BIG's alternative Λ shifts every κ by −0.0012.
- The flow is controlled across the band. The quartic stays at or below 45 % of the tree-unitarity bound, and the
  Yukawa and gauge couplings at or below 43 % of √(4π) (Q9-GW Part B).
- t1 is linear in κ, not in 1/(κ − 1). So the combination round's estimate "m_R = Λ e^(−0.65/|a|)", a two-point fit in
  another parameterisation, does not describe the race (an observation of the referee's).

**3.3 The doublets** (reported in the race; deciding nowhere in it).
- The tree portals at t1 make the down-type doublet the lighter one up to κ = 1.04 (k_u = 0.2314 > k_d = 0.2243 there)
  and the up-type one from 1.05 (0.2264 < 0.2512). The flip is at about κ = 1.041–1.042, so the record's m_R point (κ ≈
  1.046) lies on the up-type side.
- The race's stored `up_share` is computed in the polished vacuum's frame, which is an arbitrary point of D5's orbit.
  Its values run from 0.00 to 0.70 and do not measure the up content.
- Evaluated at the canonical D5 point (Q9-GW Part C), the shares are exactly 0 or 1 at every D5-GW point, with no
  up–down mixing.

## 4. Caveats

- This is model building: the compact sign and κ are both declared.
- One family, one loop, treatment T2, the GW reading and the fermion wall as the EFT boundary. Three families are
  untested.
- The band is a band in a declared parameter. Its width, 0.039 in κ, maps to three decades in the vacuum scale.
- The arena and the 174-start confirmation are finite searches.

## 5. Files (`working/`)

- `RACE_FROZEN.txt`: the protocol, with post-run notes N1–N5. N4 and N5 correct N1.
- `race_common.py`, `race_task.py`, `race_run.py`, and `dev/` (freeze copies and hashes).
- `race_rundev1.*`: the pre-freeze dev run at κ = 1.065. Not cited.
- `race_run1.*`: run 1, INCOMPLETE. `race_run2.*`: run 2, BAND.
- Run 2's state files for κ = 1.04 and Q9-GW's node states are in the Q9-GW session's scratchpad, outside the
  repository. Run 1's states are gone.
