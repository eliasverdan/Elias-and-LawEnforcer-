# Check LD: the benchmark's matching along the one-loop light direction (23 Nov 2026)

**Status: LD-HOLDS and LD-RI-HOLDS** (frozen labels, PROTOCOL_LD s.4).
- Refereed once (`working/referee_ld/REFEREE_LD.txt`): MINOR REVISION of the reading. Both labels, all five controls and
  Q1-Q9 confirmed.
- `DISPOSITIONS_LD.txt` takes precedence; this note is revised to it.
- No deviations.

**In short.**
- **The question.** Check VC found that the record tunes the light Higgs along the tree light direction, while at one
  loop the light doublet is rotated (DISPOSITIONS_VC F6). This check re-runs the record's matching along the one-loop
  direction: Check BV's fixed-order matching and Check RI's aligned RG-improved matching. Only the direction changes;
  every code path is the earlier checks'.
- **The rotation.**
  - The one-loop light direction is 0.057, 0.052 and 0.171 rad from the tree direction at 0.5, 1 and 2 m_R, and 0.076,
    0.017 and 0.146 rad at Check RI's vacuum scales (0.40, 0.81, 1.70 m_R).
  - What runs is the tree direction: it turns 0.196 rad over 0.40-2 m_R and crosses the one-loop direction near
    0.7 m_R. The one-loop direction is about three times more stable across scales (referee).
- **The Higgs mass moves by -0.02 to +0.25 GeV at and below m_R, and by +1.4 to +1.6 GeV at 2 m_R.**
  - Fixed order (Check BV):
    - one loop +0.06, +0.25 and +1.37 GeV at 0.5, 1, 2 m_R;
    - two loops (a) +0.04, +0.25, +1.61 GeV;
    - treatment (b) +0.13, +0.25, +1.60 GeV.
  - RG-improved (Check RI's aligned plane): -0.02, +0.10, +1.48 GeV at k = 1/2, 1, 2.
  - Check VC's referee estimate (+0.05, +0.25, +1.4 GeV at one loop) is confirmed. At m_R the one-loop quartic along the
    new direction, -0.0097888, equals VC's valley value (-0.009788) to 1e-6, like with like.
- **Every label value stays in the window (122.2-128.2 GeV).**
  - Treatment (b), the record's two-loop running: 125.10, 125.17 and 124.83 GeV at 0.5, 1, 2 m_R.
    - The spread falls from 1.75 to 0.34 GeV for the primary extraction. That is below (b)'s own extraction spread
      (0.6-0.7 GeV), which was not redone along r1. Under BV's other two extractions it would be about 0.45-0.97 GeV,
      against BV's 1.47-2.45 (ESTIMATE).
    - The lowest value is now 2.6 GeV inside the window (BV: 1.0), and about 2.2 GeV under the least favourable
      extraction.
  - RG-improved: 125.30, 125.89 and 126.18 GeV; spread 0.88 GeV (aligned: 1.09).
- **Treatment (a) and one loop spread more.**
  - (a): 123.79, 125.17, 126.28 GeV; spread 2.50 GeV (BV: 1.17). (a) omits the two-loop running of V0's couplings, and
    its spread is almost all that omitted running (+1.3 GeV at 0.5 m_R, -1.45 GeV at 2 m_R). The record reads (b); (a)
    sizes the running.
  - One loop alone spreads 5.5 GeV (BV: 4.2), and at 0.5 m_R it still sits 0.14 GeV below the window.
  - At 4 m_R (not a label input) the referee finds the one-loop M_h along the new direction at 130.0 GeV, 1.8 GeV above
    the window. BV's 127.30 GeV there is superseded.
- **What changes for the record.** The benchmark's M_h at m_R moves from 124.56 / 124.92 GeV (one / two loops) to
  124.82 / 125.17 GeV. Under the record's treatment (b), BV's thin-margin concern at 2 m_R is relieved. Nothing lowers
  the input count.

## 1. Question and protocol

- **Why.** Check VC (`../vacuum_caveats_vc_2026-11-23/`, DISPOSITIONS_VC F6): the one-loop doublet block rotates the
  light doublet away from the tree direction r along which the record tunes. Its referee's estimate was +0.05, +0.25
  and +1.4 GeV in Check BV's one-loop M_h, and its named fix was to re-run the matching. The author, 23 Nov: "yes re run
  the benchmark".
- **Protocol.** PROTOCOL_LD.txt, frozen 2026-11-23T20:01:13Z (prefix sha256 3aab84a0...efe47; FREEZE_WITNESS_LD.txt),
  before any LD computation.
  - The direction r1 (s.2.1): the lowest four-fold multiplet of the 16 x 16 doublet block of V0 + V1 (heavy-only
    convention H) at s0 n, on Check VC's subspace X. r1 = P_light r / |P_light r|, with H's projection built on r1
    itself (rounds until the change is below 1e-9).
  - Part B (s.2.2): Check BV's bv_run and bv_btreat procedures at x = 0.5, 1, 2 along r1(x), taken at BV's one-loop
    vacuum and tuning. dl_mf is taken along r1.
  - Part R (s.2.3): the aligned procedure of Check RI's referee at k = 1/2, 1, 2 along r1, taken at RI's stored two-loop
    vacuum.
  - Labels: BV's rules (LD-HOLDS / SHIFTS / FAILS) and RI's rules (LD-RI-HOLDS / MARGINAL / FAILS) along r1.

## 2. What was built (working/)

- `ld_common.py`: constants, the protocol check, helpers (no engine).
- `ld_x.py`: LDSub, vc_common.Sub at a given point with the projection on a given direction. Its Hessian bilinears come
  from Check VC's cache (exact key, or the newest file verified against fresh engine Hessians to 1e-10) or are built in
  one pass for several scales. `light_direction` runs the rounds of s.2.1.
- `ld_dir.py` (the directions, LD-C2, LD-C3, X's side of LD-C4, kappa); `ld_bv.py <tree|r1>` (LD-C1, Part B);
  `ld_btreat.py` (treatment (b)); `ld_ri.py <k> [c5]` (Part R, LD-C5); `ld_score.py`.
- Provenance:
  - Every driver imports one earlier engine read-only (vc_common, bv_common or ri_common) and records in its JSON the
    sha256 of itself and of the check-level modules it imports.
  - The engine libraries below those are not hashed (F9); the referee's exact re-runs stand in.
  - Driver headers carry only the expected outcome; results are here, not in the drivers.
- Runs (all run 1, no reruns):
  - ld_dir 2726 s; ld_bv tree 593 s; ld_bv r1 2996 s; ld_btreat 2804 s; ld_ri 673-1992 s each.
  - The other session's ic_run.py jobs ran throughout, and at most two LD processes ran at once.
  - ld_dir wrote three G files into Check VC's scratch cache. They are not part of the record; the referee verified
    them.

## 3. Controls (all pass; working/ld_score_run1_output.txt; re-scored by the referee)

| control | what | result |
|---|---|---|
| LD-C1 | along r, BV's one-loop lambda and dl_mf at m_R | lambda to 3.1e-9; dl_mf to 7e-18 |
| LD-C2 | first round (projection on r): VC's level and r weight | -2.228806e-3, -1.511441e-3, -1.864498e-2; 0.996768, 0.997283, 0.970935 |
| LD-C3 | convergence, four-fold level, residual, at six points | last change <= 1.1e-10; spread/gap <= 6.5e-14; residual <= 4.8e-14 |
| LD-C4 | plane one-loop vacuum and tuning vs X's joint ones (projection on r1) | s0 to 1.3e-9 relative; m_t^2 to 1.3e-9 m_R^2 |
| LD-C5 | along the referee's aligned direction, RI's referee part F at k = 1 | lambda to 1.4e-7 (M_h 125.7890) |

- dl_mf along r1 does not depend on the doublet shift lam_h. J = V'''(n)[r, r, .] has no doublet component (<= 1.7e-17,
  referee), so the value is the same for every lam_h tried.
- dl_mf is exactly the exchange of n_L, which lies in X. So the match with VC's X-valley quartic compares like with like
  (F9).
- LD-C3's norm condition holds by construction.

## 4. The direction (out/ld_dir.json; signs and the kappa term from the referee)

| point | scale (m_R) | rotation r1 - r (rad, signed) | self-consistency (rad) | at X's joint vacuum (rad) | kappa |
|---|---|---|---|---|---|
| RI k = 1/2 | 0.402 | +0.0757 | 1.3e-6 | - | +0.200 |
| BV x = 0.5 | 0.5 | +0.0569 | 2.3e-6 | 4.7e-7 | - |
| RI k = 1 | 0.815 | -0.0172 | 9.0e-6 | - | -0.007 |
| BV x = 1 | 1 | -0.0521 | 4.7e-5 | 1.7e-6 | - |
| RI k = 2 | 1.699 | -0.1462 | 3.8e-4 | - | -0.359 |
| BV x = 2 | 2 | -0.1708 | 5.5e-4 | 5.9e-5 | - |

- Self-consistency: building H's projection on r1 rather than on r moves the direction by at most 5.5e-4 rad (Q8).
- X's joint vacuum and tuning with the projection on r1 move m_t^2 by +2.231e-3, +1.484e-3 and +1.832e-2 m_R^2 from
  BV's (VC, with the projection on r: +2.2e-3, +1.507e-3, +1.9e-2). The direction there differs from r1 by at most
  6e-5 rad.
- The rotation lies along the tree direction's running tangent (perpendicular parts <= 0.0056 rad).
  - It changes sign. A fit gives -0.158 ln x - 0.058, zero at x = 0.69 (referee).
  - The tree direction r(x) turns 0.196 rad over 0.40-2 m_R, while r1 varies by <= 0.057 rad (0.031 between 1 and
    2 m_R).
  - So the "rotation" is the tree direction running through a nearly scale-stable one-loop direction near 0.7 m_R,
    consistent with the approximate scale independence of V0 + V1 at one loop.
- kappa sizes the neglected term of the RG-improved doublet Hessian (s.2.3). It is large at k = 1/2 and 2, but the term
  multiplies the one-loop block at tau* = tau - ln k (0.80 and 0.85 m_R), near the crossing.
  - Computed by the referee: the term rotates the direction by 3.2e-3 rad at k = 1/2 and 7.0e-3 rad at k = 2, both back
    towards the aligned direction.
  - Effect on M_h: +0.001 and -0.07 GeV (linear).

## 5. Part B: Check BV's matching along r1 (out/ld_bv_r1.json, out/ld_btreat.json; M_h in GeV)

| x | one loop: LD (BV) | two loops (a): LD (BV) | treatment (b): LD (BV) |
|---|---|---|---|
| 0.5 | 122.057 (121.999) | 123.787 (123.752) | 125.104 (124.977) |
| 1 | 124.815 (124.561) | 125.171 (124.918) | = (a) |
| 2 | 127.529 (126.156) | 126.282 (124.670) | 124.832 (123.231) |
| spread | 5.47 (4.16) | 2.50 (1.17) | 0.34 (1.75), primary extraction |

- lambda at one loop: -0.017880, -0.009789, -0.001296 (BV: -0.018054, -0.010601, -0.005894). The shifts in lambda,
  +0.00017, +0.00081 and +0.0046, are VC's referee estimate (+0.00016, +0.0008, +0.0046).
- What changes and what does not:
  - The one-loop vacuum barely moves: s0 by at most 1e-5 relative (at 2 m_R), B_eff by at most 0.06 %. m_t^2 moves by
    the shifts in s.4.
  - What changes is the quartic along the new direction: K_eff by -1.8, +0.9 and +1.1 %, and Lam_eff by -4.8, +4.7 and
    +16.4 %.
  - The light quartic responds at first order in the angle. The couplings r r r w and s^2 r w (w another doublet) are
    SU(2)-allowed, which is why 0.17 rad moves lambda by +0.0046 (referee). The response differs on the two sides of
    the crossing.
- V2/V1 at the one-loop vacuum is +0.053, -8e-6 and -0.156, as in BV. Two loops (a) find a vacuum at every x (s0 x0.946,
  x1.022, x0.947 of one loop, as BV).
- Treatment (b), stage 1 at 2 m_R along r1(2):
  - all seven points are tachyon-free, residual 3.3e-11 (BV-C6 PASS);
  - (a, b, c) = (+6.463e-4, +2.066e-3, +5.890e-4) per e-fold, against BV's (+6.463e-4, +1.847e-3, +4.651e-4) along r;
  - the s^4 coefficient is direction-independent, as it should be. b and c move by +12 % and +27 % for 0.171 rad.
- (b)'s own uncertainty (F1):
  - The extraction spread of 0.6-0.7 GeV (DISPOSITIONS_BV F1) was not redone along r1.
  - BV's two other readings, carried over (ESTIMATE): spreads 0.45 GeV (running coefficients) and 0.97 GeV (the
    x_ext = 4 coefficients), against BV's 1.47 and 2.45.
  - Transferring (b)'s coefficients from r1(2) to r1(0.5) (0.057 rad apart) is worth about +-0.1 GeV at 0.5 m_R.
- (a) against (b) (F2):
  - (b) - (a) is +1.32 GeV at 0.5 m_R and -1.45 GeV at 2 m_R (BV: +1.23, -1.44). The direction changes that gap by 5 % in
    lambda.
  - (a)'s spread is the two-loop running it omits. (b) is the RG-consistent treatment, and it becomes flatter along r1.
- At 4 m_R (not a label input; not redone by protocol; referee, F7):
  - the light multiplet at BV's one-loop point is tachyonic by 0.095 m_R^2;
  - r1(4) is 0.30 rad from r(4);
  - the one-loop M_h along r1 is 130.04 GeV, against BV's 127.30, which is superseded.

## 6. Part R: Check RI's aligned matching along r1 (out/ld_ri_k*.json; M_h in GeV)

| k | vacuum scale (m_R) | LD | aligned (RI's referee) | stored (RI run) |
|---|---|---|---|---|
| 1/2 | 0.402 | 125.299 | 125.321 | 125.133 |
| 1 | 0.815 | 125.887 | 125.789 | 125.603 |
| 2 | 1.699 | 126.183 | 124.699 | 125.600 |
| spread | | 0.88 | 1.09 | 0.47 |

- The shifts against the aligned values, -0.02, +0.10 and +1.48 GeV, are small below about 0.8 m_R and large above, as
  in Part B.
- With the neglected kappa term (s.4), the k = 2 value becomes about 126.11 GeV, still 2.1 GeV inside.
- k = 1/2 had four clamped evaluations (scan points at small s), as in RI's run.

## 7. Labels (frozen)

- **LD-HOLDS.**
  - Along r1, at m_R the one-loop (124.815) and two-loop (a) (125.171) M_h lie in the window.
  - Under treatment (b) the two-loop M_h is in the window at 0.5 m_R (125.104) and 2 m_R (124.832).
  - The margins are >= 2.6 GeV to the lower edge and >= 3.0 GeV to the upper. They exceed every limit sized here
    (<= 0.3 GeV) and (b)'s extraction spread.
- **LD-RI-HOLDS.** 125.299, 125.887 and 126.183 GeV at k = 1/2, 1, 2, each with a vacuum.

## 8. Predictions (PROTOCOL_LD s.5, scored as written; confirmed by the referee)

- Q1, the controls pass (85 %): **TRUE**.
- Q2, the one-loop lambda at m_R within 1e-4 of -0.009788 (70 %): **TRUE** (-0.0097888).
- Q3, the one-loop M_h up by 0.1-0.5 GeV at m_R and 0.7-2.8 GeV at 2 m_R (60 %): **TRUE** (+0.255, +1.373).
- Q4, the two-loop (a) M_h at 2 m_R above BV's 124.670 (75 %): **TRUE** (126.282).
- Q5, the (b) spread below BV's 1.75 GeV (60 %): **TRUE** (0.34, primary extraction).
- Q6, label (LD-HOLDS 85 %): **LD-HOLDS**.
- Q7, label LD-RI (HOLDS 85 %): **LD-RI-HOLDS**.
- Q8, the self-consistency moves r1 by < 1e-3 rad (85 %): **TRUE** (at most 5.5e-4).
- Q9, nothing lowers the count (99 %): **TRUE**.
- Not frozen predictions, ld_dir.py's header expectations: |kappa| < 0.1 (it is 0.20 and 0.36 at k = 1/2 and 2), and
  0.05-0.15 rad at RI's points (k = 1 is 0.017).

## 9. Limits

- **The direction at one loop.**
  - At one loop the direction is exact for the massless multiplet: kinetic mixing does not move a null vector (F3).
  - Not included, as in the record's matching: the light field's one-loop normalisation Z_hh in lambda.
- **Two loops (F4).**
  - The r1 found at the one-loop vacuum is also used at the two-loop vacuum. The one-loop direction there differs by
    7e-3, 4e-3 and 1.3e-2 rad: about -0.004, -0.02 and +0.12 GeV in the two-loop (a) values (ESTIMATE).
  - The two-loop part of the doublet block is not included. 0.01-0.03 rad would mean about 0.1-0.3 GeV at 2 m_R and much
    less at and below m_R (ESTIMATE).
- **Treatment (b).** Its extraction spread (0.6-0.7 GeV) was not redone along r1 (F1). Its coefficients are extracted
  along r1(2) and applied along r1(x), about +-0.1 GeV at 0.5 m_R.
- **Part R.** It uses the fixed-scale doublet block at the vacuum's scale. The RG-improved term proportional to d_tau V
  is computed by the referee but not included: -0.07 GeV at k = 2.
- **x = 4.** Not redone by protocol. The referee's one-loop value is 130.04 GeV (F7).
- **Everything else** is as in Checks BV and RI: one-loop running of the couplings outside (b), V2 at leading hard-region
  order, and the benchmark's setting taken as given.

## 10. What it means for the record

- **Check VC's flag is settled at one loop.** Matching along the one-loop light direction moves the benchmark's M_h by
  -0.02 to +0.25 GeV at and below m_R, and by +1.4 to +1.6 GeV at 2 m_R, as VC's referee estimated.
- **The benchmark stays in the window under every frozen rule.** LD-HOLDS (BV's rules) and LD-RI-HOLDS (RI's rules), with
  margins of at least 2.6 GeV for the label values.
- **The record's two-loop treatment (b) becomes flatter.** M_h is 124.8-125.2 GeV over 0.5-2 m_R. The spread is 0.34 GeV
  for the primary extraction and about 0.45-0.97 GeV under BV's other two, against BV's 1.47-2.45 (ESTIMATE). BV's thin
  margin at 2 m_R (1.03 GeV) becomes 2.6 GeV.
- **What the direction does not fix.** Treatment (a) and one loop alone spread more (2.5 and 5.5 GeV), because what they
  omit, the two-loop running, depends on the scale. At 4 m_R fixed order fails as before, now with a one-loop value
  above the window.
- **For the record's numbers.** BV's and RI's tables should be read with these values where the light direction
  matters.
  - At m_R: 124.82 / 125.17 GeV (one / two loops).
  - Under (b): 125.10 / 125.17 / 124.83 GeV.
  - RG-improved: 125.30 / 125.89 / 126.18 GeV (about 126.11 with the kappa term).
  - BV's 4 m_R row is superseded.
- **Nothing lowers the input count.** The papers are not edited.

## 11. Record lines applied (after the referee)

- `DISPOSITIONS_LD.txt` (new).
- Dated riders:
  - `../benchmark_check_bv_2026-11-22/NOTE.md` (Rider 3);
  - `../rg_improved_matching_ri_2026-11-23/NOTE.md` (Rider 2);
  - `../vacuum_caveats_vc_2026-11-23/NOTE.md`;
  - `../gl_mechanisms_2026-11-06/NOTE.md`;
  - `../higgs_mechanism_ranking_2026-11-22/NOTE.md` (Rider 5);
  - `../premise_inventory_2026-11-16/NOTE.md` (Rider 12).
- Memory.
- Nothing else is edited.
