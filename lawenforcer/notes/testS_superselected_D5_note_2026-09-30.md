# Test S: D5 superselected by the W_B holonomy in the spectral cone reading -- frozen protocol (30 September 2026)

*Written at the author's request ("lets do 1 2 and 3", item 3 of SR/notes/outside_dynamics_2026-09-30/SCOPING.md sec. 2),
from the design brief SR/notes/test_s_2026-09-30/design_brief.txt and the scoping report
SR/notes/outside_dynamics_2026-09-30/S2_topological_vacuum.txt (secs. A1, A9, B1, C1, C3, E). The S0 pins are derived in
SR/notes/test_s_2026-09-30/pins_S0.txt; the build is documented in SR/notes/test_s_2026-09-30/build_report.txt. The
author adopted the builder's seven proposed decisions: the spectral equality is 8, not the brief's 16 (sec. 1.3(a)); the
MS-bar-consistent matching is primary and the brief's literal tree matching is recorded (sec. 1.3(c)); the vev-shifted
towers are a recorded variant (R8); the cap-level spectrum is (0, 0, cap) (sec. 2.2); an S1 structural failure turns FULL or
OVERLAP into MARGINAL (sec. 3.1); set (a) is read from Test BAU-L's record under its pinned prefix (sec. 2.1); the branch
label and the reading of the single-scale cap are as in secs. 1.6 and 2.5. An independent referee (round 1,
NOTES/referee_r1.txt: NOT READY, the physics pins verified independently) found that the comparison-set design mixed
readings of the type-II term and that the sets were generated at a W_R mass the link does not give them; the author's
decisions F1-F16 on that report are implemented in this text (secs. 0.2-0.5, 1.1, 1.4-1.6, 2.1-2.5, 3, 4, 6, 7) and in the
scripts (NOTES/build_report.txt, "round-1 fixes"). Test BAU-L's own referee round 1 then made its design depend on the
X-parity, which the construction does not fix (Test BAU-L v3: co-decisive cone cards L-II, X-parity P, vt < 0, and L-II+,
X-parity P o Z2^L, vt > 0, with the sub-scans L-II-U and L-II-Y); set (a) follows it (secs. 0.5, 2.1, 2.5, 3, 4, 6, 7;
NOTES/build_report.txt, "Test BAU-L v3 update"), and, after Test BAU-L's round 2 (v4: L-II's union is L-II + L-II-U +
L-II-Y), it is read from Test BAU-L's strict records (sec. 2.1; build report, "Test BAU-L v4 update"). The referee's
round 2 (NOTES/referee_r2.txt: READY AFTER FIXES) showed that label B is FAIL or EMPTY before the run (sec. 1.6 (iv)); its
findings are implemented in secs. 0.1-0.5, 1.6, 2.1, 3, 4, 6, 7 (build report, "Referee round 2"). Everything
above the marker line at the end is frozen at the freeze; results are appended below it, verdict first, deviations
recorded there. SR = spectral_route_2026-09/,
NOTES = SR/notes/test_s_2026-09-30/.*

## 0. Question, status and rules

### 0.1 The question

- **The saddle.** In the spectral cone reading (potential and kinetic metric both from the finite spectral triple) the
  declared vacuum D5 is a saddle: six shape tachyons at m^2 = -2 c2 = -4 c4 M_R^2 in the metric G of the Hessian record
  (SR/RESULTS_2026-09-27_physical_hierarchy_hessian.md, verdict SADDLE AT THE PHYSICAL HIERARCHY).
- **The sector.** Take M^4 x K with K = L(3,1) = S^3/Z3, round, radius R, and the flat connection with holonomy
  W_B = exp(4 pi i Y) = exp(2 pi i (B-L)) = diag(w, w, w, 1) on the generator of pi_1 = Z3 (w = exp(2 pi i/3)). b_1 = 0 and
  positive Ricci curvature leave no harmonic twisted 1-form: no Wilson-line modulus. The six shape modes (colour index,
  R-isospin down) carry the characters w^(+-1) and pay the twisted Kaluza-Klein gradient energy lambda_1(w)/R^2 = 3/R^2.
- **Q.** Does that gradient energy exceed the tachyon depth 2 c2 at a declared physical point tied to the neutrino sector,
  for the heavy spectra that make the baryon asymmetry?
- **What the run can decide (referee round 2).** At the W_R mass at which every comparison set made the baryon asymmetry
  (m_R), no spectrum that the cone link admits there is stabilised: this is settled before the run (sec. 1.6 (iv)), so a
  consistent pass, which would make D5 a perturbatively stable discrete datum in the W_B sector (kinematics, not dynamics),
  cannot occur with these comparison sets. The run decides whether candidates under the link L1 exist: label A OVERLAP
  ("candidate spectra for Test S-nu", whose leptogenesis Test S-nu must recompute at m_WR(L1)), MARGINAL, or FAIL (D5
  stays a declared hard constraint and P_U is closed as REFORMULATION).
- **Also decided here.** The S-lin control (the linear (10,1,3) arena cannot be stabilised by W_B) and the P_U card
  (Test U-W: purity by projection) have their own labels.

### 0.2 Not blind

- **The author** combined the scoping's one-loop ingredients by hand before writing the brief, with the brief's (wrong)
  K_A7 = 16, chat4 unknown and tree matching: sigma ~ 0.04/chat4 for a cap-level spectrum (single-scale corner) and
  sigma ~ 6/chat4 for the spectrum of Test BAU run 1's best strict H2 point, M = (6.3e4, 3.00e12, 4.8e13) GeV, which the
  author knew from Test BAU's results text. After the pins (chat4 = 1/2, K_A7 = 8) the author repeated the arithmetic:
  sigma ~ 0.08 at the cap level and sigma ~ 6.6 for that spectrum; OVERLAP needs a strict pass with M_eff below roughly
  6.5e13 GeV (about 6.8e13 GeV with the MS-bar factor). That post-pin estimate is a sigma for a comparison-set spectrum made
  after the brief: a breach of the brief's blindness rule (brief sec. 11), like the builder's estimates below.
- **The referee's correction (round 1, finding 1).** The author's first expectation (set (b) OVERLAP) rested on that very
  entry, which no realisable reading admits: it is Test BAU run 1's class-2 point with vt = -5.0e-10 GeV (Delta = 9.6); P_F
  excludes it by sign (Test BAU-S card F excludes all seven class-2 strict rows by sign) and the doublet content by size
  (|vt| is about 1.95 vt_EW, i.e. w_L > v). The sets were then fixed on reading grounds alone (sec. 2.1), without reference to
  any sigma.
- **The author's expectation for the revised design** (from the published ranges and the definitions, before any sigma_p):
  - Set (b) (P_F, vt > 0): by the scoping read-out its lightest spectra have M_3 ~ 7.1e13 GeV (Test BAU-S; Test BAU run 1's
    vt > 0 H1 passes have M_3 >= 1.3e14 GeV). The author knows one vt > 0 H2 spectrum of Test BAU run 1 from its results
    text, M = (3.00e12, 7.2e13, 1.9e14) GeV; the masses of the other vt > 0 H2 strict passes are unknown to the author. For a
    spectrum at the lower edge of the published range (M_eff ~ 7e13 GeV) the author's one-loop arithmetic gives
    sigma(L1) ~ 1.8, between sigma_lo and sigma_hi (another estimate at the edge of a published range, disclosed here). So
    label A of set (b) is expected to be MARGINAL; OVERLAP only if some entry has M_eff below about 6.8e13 GeV, FAIL only if
    every entry lies above about 1.2e14 GeV.
  - Set (a): unknown (Test BAU-L has not run). It now spans both X-parity declarations of Test BAU-L (after its referee's
    round 1). Card L-II+ (X-parity P o Z2^L, vt > 0) is expected to pass and to give spectra like Test BAU's vt > 0 passes
    (M_3 ~ 7e13-1.9e14 GeV), which puts label A of set (a) at MARGINAL or FAIL unless card L-II (vt < 0) or card F-L
    supplies light spectra (M_3 ~ 5e13 GeV, like the class-2 points), which would give OVERLAP with r < 1.
  - Label B: the author's arithmetic (an entry with r >= 1 has M_eff >= sqrt(sum M^2/3) >= 7.4e13 GeV, and at m_WR = m_R
    sigma <= 0.57) was made exact by the referee (round 2, finding 1) and is now fact (iv) of sec. 1.6: label B is FAIL or
    EMPTY on every set, and P_U SUPERSELECTED is excluded before the run. The spectra light enough to be stabilised are
    exactly those whose leptogenesis used a W_R mass the cone link does not give them. The likeliest overall reading is
    therefore "candidate spectra for Test S-nu" (label A OVERLAP) or FAIL, with P_U INCONCLUSIVE or REFORMULATION.
  - The author did not read Test BAU-L's dry-run logs that print card F-L's recorded vt values (referee round 2,
    finding 8); the author read Test BAU-L's build report, derivations, drafts and referee reports, and the summary lines of
    its dry controls logs.
  - The rules (margin, link, sets, labels A and B) were fixed before these expectations were written, and none was changed
    because of them; the builder's corrections D1-D2 (derived from first principles, NOTES/pins_S0.txt) move sigma by x0.53
    and x1.19.
- **The builder** (the agent that derived the pins and wrote the scripts) knew, before any script existed:
  - the scoping's read-out of the recorded passes: M_3 in [4.8e13, 1.88e14] GeV (Test BAU run 1) and [7.1e13, 1.88e14] GeV,
    95 % above 1e14 (Test BAU-S), from SR/notes/outside_dynamics_2026-09-30/S2_scratch/s2_bau_M3_readout_output.txt
    (a superset filter, by the author);
  - the single-scale crossing mu_c = 4.518e13 GeV (a named control), and, once derived, chat4 = 1/2, t_K = 0.633 and
    K_A7 = 8.
  - From these the builder formed, by mental arithmetic while deriving the pins, the single-scale-corner estimate
    sigma(m_WR = mu_* = mu_c, M_eff = cap) ~ 0.07. So the builder expects the cap-level condition of FULL to fail, and
    expects spectra with M_3 near the cap to be SINGLE-SCALE-CAPPED under L1 (m_WR(L1) = sqrt(sum M^2/8) >~ mu_c for
    M_3 >~ 1.3e14 GeV) and to have sigma far below 1. While reviewing the scripts the builder also formed a one-loop mental
    estimate for a spectrum at the LOWER end of the scoping's superset range (M_3 ~ 5e13 GeV, M_eff ~ M_3): m_WR(L1) ~ 1.7e13
    GeV, mu_* ~ 1e14 GeV and sigma of a few. So the builder expects the label to be decided by the lightest strict passes
    (OVERLAP if they reach the lower end of that range, FAIL or MARGINAL if all sit near the cap). These are disclosed as
    breaches of the letter of the brief's blindness rule by the builder (combinations of chat4 with the control mu_c, the
    one-loop slope of the scoping and published mass ranges); no script computed sigma_p, mu_* or m_WR for any spectrum of
    either comparison set. The pins D1 (K_A7 = 8) and D2 (MS-bar matching) were derived from first principles before these
    estimates; their effects on sigma are stated openly (build_report.txt sec. 2): K_A7 = 8 instead of 16 multiplies m_WR by
    sqrt2 (sigma of an uncapped point by about 0.53 at one loop), the MS-bar convention multiplies sigma by about 1.19.
  - The S-lin label is expected analytically (build notes): on the linear arena the untwisted (1,1,3) block keeps the
    e_R e_R direction at -2 c2 (class-weighted lock). The P_U card's items are largely known from
    SR/notes/outside_dynamics_2026-09-30/S5_purity_principle.txt and s5_checks.py block B. Neither was run with W_B before
    the freeze (only with a synthetic holonomy).
  - Test BAU-L's dry-run logs (referee round 2, finding 8): the builder has not read SR/notes/test_bau_l_2026-09-30/dry/
    baul_run_run1-3_output.txt, which printed card F-L's recorded vt values, nor any other Test BAU-L log or its sec. 0.3.
    From Test BAU-L the builder read its design brief, its build report secs. 8-10, its protocol's secs. 0.1-0.2 and
    headers, the record functions of baul_common.py and baul_run.py, and (control LA, from round 2) the synthetic dry record
    SR/notes/test_bau_l_2026-09-30/dry/baul_run_run5.json, whose card F-L rows are synthetic (no recorded value); the
    builder checked this against the tool log of its own session.
- **Inventory of pre-freeze computations** (all allowed by the brief: S0 pins, S1 certification, control reproductions,
  counts; none evaluates the decisive quantity):
  1. Author, scoping: S2_scratch/s2_explore.py (twisted spectra, t_K for scalar towers, three-family identity, W_B bookkeeping,
     one-loop slopes, KK-extended block; log s2_explore_output.txt); s2_bau_M3_readout.py (M_3 ranges of superset passes).
  2. Builder, scratch (NOTES/builder_scratch/, run from the session scratchpad, logs not kept): proto_zeta.py (zeta data by
     two paths, t_K); proto_chain.py (the chain at the control points only: mu_c at one and two loops, the four LOW-mR rows);
     proto_bloch.py (Bloch coefficients); proto_model.py (twisted block at the aligned benchmark); proto_galerkin.py (the
     Galerkin check at sigma = 0.5, 0.9, 1, 1.1, sigma_hi); proto_carrier.py (chat4 in physical and canonical units; the W_R
     carrier ratio); proto_slin_pu.py (S-lin and the Cl(10) block with a synthetic holonomy diag(-1,-1,1,1) only);
     test_common.py (content table, t_K, GT counts, level-1 forms, synthetic card); vev_tk.py, vev_tk2.py (t_K with shifted
     twisted towers, unit-free).
  3. Builder, counts only: the strict-pass predicate on the recorded sets reproduces the frozen counts (Test BAU run 1:
     7 in H1, 24 in H2; Test BAU-S run 1, cards S and S-profile: 136), first with a one-line count, then through the loader
     of tss_common.py (NOTES/builder_scratch/count_b.py: 167 entries, every frozen count reproduced; set (a) refused because
     Test BAU-L's record does not exist); no mass of any entry was printed or used.
  4. Dry runs (NOTES/dry/): tss_controls.py runs 1-16 (TSS_DRY=1; every control and every S1 condition passes; from
     run 7 the controls LA and S2A and P2(d) are included, and the protocol file itself is hashed: one marker; from run 9
     control LA reads Test BAU-L v3-format records, from run 13 v4-format ones, from run 15 also the pinned frozen-code
     record, and C0 recomputes Test BAU-L's prefix); tss_run.py runs 1-16 (TSS_DRY=1 TSS_SYNTH=1: synthetic spectra,
     synthetic SM couplings, synthetic pins, synthetic holonomy; from run 7 set (a) is read through the loader from the
     SYNTHETIC Test BAU-L-format record written by control LA; runs 10, 12, 14 and 16 with TSS_SYNTH_EMPTY_A=1, the
     synthetic record without any strict pass, so that set (b) decides; run 16 also with TSS_SYNTH_R8_FAIL=1, the forced R8
     table failure; run 1 crashed in a grid, run 2 was refused by the control gate (run number), runs 3-16 completed).
  5. Guard tests (no output files): a real invocation of either script is refused before any file is written
     (EXPECTED_SHA = TO_BE_FROZEN); TSS_SYNTH without TSS_DRY and, for tss_run.py, TSS_DRY without TSS_SYNTH are refused;
     TSS_SYNTH_EMPTY_A or TSS_SYNTH_R8_FAIL outside a synthetic tss_run.py run is refused.
  6. Builder, round 1, counts and signs only (NOTES/builder_scratch/count_b2.py): the revised set-(b) loader on the recorded
     records, with the count checks enforced: 160 entries with vt > 0, 7 with vt < 0 (Test BAU run 1, H2), 167 in all, as the
     referee counted; every card's strict count equals its n_passing_strict. No mass was printed or used.
  7. Builder, Test BAU-L v3 update, counts and signs only: count_b2.py again, after the loaders read record numbers
     through float() (log NOTES/builder_scratch/count_b2_round2_output.txt): 160 / 167 / 7 and every n_passing_strict
     reproduced. The revised set-(a) loader was exercised on SYNTHETIC Test BAU-L v3-format records only (a
     scratch test in the session scratchpad and control LA); Test BAU-L's record does not exist. No mass was printed or
     used.
  8. Builder, referee round 2: control LA also runs the loader on the pinned record written by the frozen Test BAU-L code
     in its dry mode (SR/notes/test_bau_l_2026-09-30/dry/baul_run_run5.json, synthetic texture, not physics; its top-level
     flags patched in memory): set (a) 5 (X-parity P 5), (a') 41, as the referee found, and seven broken variants refused.
     No mass of it was printed or used, and no sigma, mu_* or m_WR was computed for it.
- **The referee (round 1)** read the protocol, the brief, pins_S0, build_report, build_wip_notes and draft v1 (diff against
  the protocol); the three scripts; the dry logs tss_controls run 6 and tss_run run 6; S2_topological_vacuum.txt; the Test BAU
  results section (verdict, caveats, ranges), the Test BAU-S results section (sign, card F), Test BAU-L draft v2 secs. 0-2 and
  the record layout in baul_run.py and baul_common.py; bau_common.passes and bau_run.summarise. Computed:
  NOTES/referee_scratch/r_keys.py (record structure, strict counts per card and job, the count of strict entries with vt < 0,
  the number of distinct triples; no heavy mass printed or used) and NOTES/referee_scratch/r_tk.py (unit-free zeta data and
  t_K). Disclosed: while rating findings 1 and 3 the referee formed rough one-loop mental estimates of sigma for two
  hypothetical spectra at edges of published ranges (the lower end of the scoping's Test BAU-S M_3 range, and M_eff near
  sqrt8 m_R at the corner); no recorded spectrum was used, no script computed them and the values are withheld. This breaches
  the letter of the brief's sec. 11; the ratings rest on the protocol's own disclosed numbers and the scoping read-out.
- **The referee (round 2)** read: this protocol (v5 with the author's Test BAU-L pin); build_report.txt secs. 5-8; the three
  scripts (tss_common.py 988cb5cb..., tss_controls.py da654256..., tss_run.py af386566...); the dry logs tss_controls runs
  13-14 and tss_run runs 11-14; the frozen Test BAU-L protocol above its marker only (prefix 9d02702f...; one byte follows
  the marker, so no results exist); the frozen Test BAU-L scripts (baul_run.py 506ed950..., baul_common.py 096c531e...,
  record functions); SR/notes/test_bau_l_2026-09-30/dry/baul_run_run5.json (a synthetic record written by the frozen
  baul_run.py). Not read: SR/results/baul_controls_run1_output.txt or any other real Test BAU-L output. Computed:
  NOTES/referee_scratch/r2_loader_on_dry_baul.py (log r2_loader_on_dry_baul_output.txt): Test S's loader on that synthetic
  record and on broken variants of it (NOTES/referee_scratch/baul_fmt/), no physics; the prefix hashes of both protocol
  files. Analytic: the label-B bound of sec. 1.6 (iv), from m_R (named control R2), the protocol's own MS-bar factor
  exp(1/11.5), chat4 and t_K, for the class of spectra with r >= 1; no recorded spectrum was used; it reproduces the
  author's disclosed arithmetic of this section. Other: one read-only 'git show' call was issued by mistake, its output
  discarded; it had no effect and nothing was changed. No real Test BAU-L output was read.

### 0.3 The declared setting (as the brief, sec. 2)

- M^4 x L(3,1), L(3,1) round of radius R; W_B on the generator of pi_1 = Z3; rigid flat connection.
- Bulk: elementary Pati-Salam gauge fields and the precursors X_R (4bar,1,2), X_L (4,2,1) (the P image). Families: complete
  16s on a point-like brane (untwisted), coupled to the untwisted bidoublet zero mode (T0 and the PS Yukawa relations kept).
- Scalar sector: the Hessian record's (V, G), V = c4 Tr D^4 - c2 Tr D^2, G = Tr (dD)^2, three families with one precursor,
  H = composite(X) (x) G_fam (DIP D6); only the spectral cone reading.
- **Declared (round-1 F4, the referee's wording):** V, the kinetic metric and the internal gradient come from one bulk
  density c4 [Tr (D_M D_F)^2 + Tr D_F^4] - c2 Tr D_F^2 on M^4 x K (a bulk finite triple carrying the family matrix G_fam).
  There are no brane-localised X terms. The brane families' Majorana masses are the values at the brane. This declared bulk
  density is SO(1,6)-covariant (all seven derivatives enter with the one coefficient c4); that is a statement of what is
  declared, not a derivation: the literal spectral action of families on a point-like brane produces V and G only at the
  brane and with four-dimensional derivatives, i.e. no internal gradient energy for X at all (a brane-localised potential
  would turn the twisted problem into a UV-sensitive -nabla^2 - kappa delta^3 problem, and sigma would not be the
  criterion).
- Not part of the setting: the elementary-X EFT (no test there); the one-sided vacuum's X_L sector, whose cone metric is
  degenerate at X_L = 0 (build_report.txt issue 5: outside S1); its mass is declared outside the cone (Test LR D7,
  kappa_L w^2/2 > 0).

### 0.4 Pins

| item | sha256 |
|---|---|
| SR/results/bau_run_run1.json (set (b)) | bac736816bc79ae52d68735c11b1d58250c82f95a0a2cf911837d21cd82df886 |
| SR/results/bau_sign_run_run1.json (set (b)) | f7aa7064ab284dde56ff42a79890525230159e7379b0c320c1bd22d57f4a3636 |
| Test BAU protocol prefix (record field) | 2b5fc90aca1f992b857e4c1970a43af24628e2d380ae4958330473521b582e63 |
| Test BAU-S protocol prefix (record field) | 9fc88b12ac6b9d6c140edfc8e97d7fcb758fc0b6dd6b52351ea39a71229d55e9 |
| Test BAU-L protocol prefix (set (a); record field of SR/results/baul_run_run<N>.json) | 1ac71075bad30068f79052ccf57fb20816e229fb743f3dc32881ce1a071df50f (Test BAU-L frozen 30 Sep 2026, 22:07; the same value in tss_common.py BAUL_PREFIX_SHA; C0 recomputes it from SR/RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md) |
| SR/results/dt1_run.json (T6) | eb3f5dc81b6de71b8f394f8c880cf4e86ecfe0e2d9de85518a86c7a89d231df0 |
| SR/results/phh_run.json | a04ddbee1c6f11beacc3ff5d74603bef319d6f8fba5831c74308ec3fd031f928 |
| SR/RESULTS_2026-09-27_physical_hierarchy_hessian.md | 0f01eeaa16d15c3489af5c0a4d05fd8f8f9d4050f5418e4df2ede2d4c13fe249 |
| notes/kk_repair_2026-09-27/working/quotient_running_output.txt (R2, R3) | 35439d848878328af46234588151b417491a1c0d2ce6234bd60f465e935a4138 |
| notes/outside_dynamics_2026-09-30/S2_scratch/s2_explore_output.txt (P3) | 184b531b7907f1d17b22b197d7a504cc05109b3b5e6679dc77ec77fb33760ca3 |
| notes/topology_2026-09-25/working/topo_projection_scan_run1_output.txt (T6) | c3b625b49bfca123c93f6938028c8932bd63a23901398e5d8b06e783cc81d034 |
| sources of the copied code: scripts/phh_run.py | 34deaea3322983bb3adcaa3bc6c7323eb5b2b2635a626c222a7923228537564a |
| notes/kk_repair_2026-09-27/working/quotient_running.py | e3b42a917988928a06a8ad22e09eaaade4b831ed88d1fe8d767fa8d2a173cd30 |
| notes/outside_dynamics_2026-09-30/S2_scratch/s2_explore.py | 799c2b3957a2220f980907e1b42ac43488ec2a0171577abafb4d867efab8cdf1 |
| scripts/qs_U_purity.py | 8e343dbbab67ba47d7eff3cf6c998723b2d8b3042ea58953ad50908f5cce0fa0 |
| notes/outside_dynamics_2026-09-30/S5_scratch/s5_checks.py | 4b110b22a1faf16a470b98ccbba2ac4cfafefd759953ef7396a37428fcdd570f |
| notes/topology_2026-09-25/working/topo_projection_scan.py | dca621544a00291583e923426b91b046c69d00c1f34ee9149a60b530100d76a1 |
| notes/kk_repair_2026-09-27/working/quotient_spectrum.py | 5e9561d4f5098757454f773ebfb5460a37339046b63749733bbc47e28b50b12b |
| scripts/bau_common.py (the pass predicate) | 06afad6ebc9ebffaa7626c28e4bf336a99b8b211669e40dc9908d27cdcffc4da |
| notes/test_bau_l_2026-09-30/dry/baul_run_run5.json (control LA: a synthetic record written by the frozen baul_run.py 506ed950...) | 30122b6d4028b49cb0bfcf715c3f0c02192ecc4c8f0e8e1479625b64f96ca919 |

Frozen numbers (derived in sec. 1 and NOTES/pins_S0.txt; reproduced by the controls): chat4 = 1/2; K_A7 = 8;
t_K = 0.632944031532 (declared content, zeta scheme); DELTA_MS = 3/(12 pi); db0 = -11.5; lambda_1 = 3 (L(3,1)), 1/9 (S^1),
5 (S^5/Z3); t_K variants 0.631760542951 (scalar towers), 0.826993343133 (S^1), 0.566280050503 (S^5/Z3);
cap = 1.876547346944294e14 GeV; m_R = 4.5179895474961920e13 GeV (the W_R mass at which every comparison set was generated);
m = 0.3, sigma_hi = 1/(1-m)^2 = 2.0408163265, sigma_lo = 1/(1+m)^2 = 0.5917159763; R_thr = 6.00/6.12 and TUNE = 10 (Test
BAU's pass rule).

### 0.5 Rules

1. **Freeze.** The prefix is the raw bytes of this file up to and including the marker line at the end (it begins
   "(Results follow below"); the marker occurs once; every script recomputes the sha256 and aborts unless it equals
   EXPECTED_SHA. EXPECTED_SHA = 'TO_BE_FROZEN' refuses every real run. The Test BAU-L prefix is pinned in sec. 0.4 and in
   tss_common.py (BAUL_PREFIX_SHA), and C0 recomputes it from Test BAU-L's protocol file (round-1 F14, referee round 2). At
   the freeze, after the final edit of this text, one dry tss_controls run confirms that the marker occurs once and prints
   the prefix sha256, which is then set as EXPECTED_SHA.
2. **Runtime and logs.** Codex CPython 3.12.14 with SR/scripts/_deps (numpy 2.5.3, scipy 1.18.1, mpmath 1.3.0), BLAS threads
   1, PYTHONIOENCODING=utf-8; ASCII output; one log per script and run, SR/results/tss_<name>_runN_output.txt, never
   overwritten (failed runs are kept); records SR/results/tss_<name>.json and tss_<name>_runN.json; every script prints its
   own sha256 and that of tss_common.py and pins every input file it reads (sha256 in the record).
3. **Order.** Test BAU-L is frozen first (its prefix is pinned here), then this protocol; Test BAU-L runs; then
   tss_controls.py --run N and tss_run.py --run N --baul-run M, with M the first complete Test BAU-L run under its frozen
   prefix (default 1; M is recorded). tss_run.py aborts unless the controls JSON of the same run and prefix records every
   control of sec. 4 passing.
4. **INCONCLUSIVE, INCOMPLETE.** A failed control gives "Test S: INCONCLUSIVE (controls)". "Test S: INCOMPLETE (<reason>)"
   follows from any failed input check (round-1 F5): Test BAU-L's record baul_run_run<M>.json absent, not written under its
   pinned prefix, a dry or synthetic record, an incomplete run (failed jobs; a missing cone job 'L-II|H1', 'L-II|H2',
   'L-II-U|...', 'L-II-Y|...', 'L-II+|...'; a missing verdict item 'L-II union', 'L-II+' or 'doublet content'; card F-L
   missing, failed or synthetic), a run field different from M, or not the first complete run under the prefix; a
   comparison-set record whose sha256 or prefix differs, or which is a dry or synthetic record; for every card or job read,
   a strict count different from the record's n_passing_strict; per history, strict records of the L-II union
   (verdict['L-II union']['strict_records']) that differ in number from L-II + L-II-U + L-II-Y, or strict records of L-II+
   that differ in number from L-II+'s; a record of another card; per card and history, records that are not the job's
   strict passes (the same spectra); a record whose vt sign contradicts its card's X-parity; a card F-L strict_L count
   different from the record's count, or a strict_L row with vt >= 0. In R8, a vev table whose x = 0 value differs from
   t_K by more than 1e-9 (no silent rescale): the run completes without R8, writes its record and gives "Test S: INCOMPLETE
   (R8 table: <reason>)", followed by the labels computed, which are recorded but are not a verdict (referee round 2,
   finding 6). A crash of another recorded extra leaves the decisive label standing and is reported.
5. **Tolerances, grids, seeds, sets and rules** never change after the freeze. The workload is fixed; a slower run is not cut.
6. **Development guards.** TSS_DRY=1 (dry run: the prefix is reported, not enforced; outputs only in NOTES/dry/; a real run
   writes only into SR/results). tss_run.py refuses TSS_DRY without TSS_SYNTH and TSS_SYNTH without TSS_DRY; the synthetic
   run uses random heavy spectra (never the recorded ones), SM couplings scaled by (1.035, 0.972, 1.046), synthetic pins,
   a synthetic generation W_R mass (8e11 GeV) and the holonomy diag(-1,-1,1,1) for S-lin and the P_U card, and reads set (a)
   through the loader from the SYNTHETIC Test BAU-L-format record written by control LA of the same run (in
   <output>/tss_synth_baul/runN/, file SYNTHETIC_tss_baul_format_run1.json, never SR/results/baul_run_run*.json), so that no
   physical number of the decisive stage exists before the freeze; with TSS_SYNTH_EMPTY_A=1 (synthetic tss_run.py runs only)
   it reads the synthetic record without any strict pass, so that set (b) decides (the SCREEN branch is exercised before
   the freeze), and with TSS_SYNTH_R8_FAIL=1 (synthetic tss_run.py runs only) the R8 table check of rule 4 is forced to fail.
7. **Reporting.** Every label states the numbers it rests on; the verdict under the frozen rules is reported first.

## 1. Derivations and conventions (frozen)

### 1.1 The decisive quantity

- Per heavy spectrum p = (M_1, M_2, M_3) (physical masses, GeV):
  - M_eff,p^2 = sum_i M_i^4 / sum_i M_i^2 (three-family identity with one precursor, sec. 1.5);
  - the tachyon depth in physical units 2 c2_phys = 4 chat4 M_eff,p^2 = 2 M_eff,p^2 (sec. 1.2);
  - the twisted gap: the lowest eigenvalue of the scalar Laplacian on w-twisted sections of L(3,1) is 3/R^2, so
    M_tw^2 = 3/R^2 = gap^2 with gap = sqrt3/R = mu_*/t_K (sec. 1.4);
  - m_WR,p from the link L1 (sec. 1.3): m_WR,p = sqrt(sum_i M_i^2 / 8);
  - mu_* = mu_*(m_WR,p) from the scale chain (sec. 1.3(c)); if m_WR,p >= m_corner (the single-scale corner, where
    mu_*(m) = m), the point is evaluated at m_WR = mu_* = m_corner and flagged SINGLE-SCALE-CAPPED (sec. 1.6).
- **sigma_p = M_tw^2 / (2 c2_phys) = mu_*^2 / (4 chat4 t_K^2 M_eff,p^2) = mu_*^2 / (2 t_K^2 M_eff,p^2).**
- **M_eff*(m_WR) = mu_*(m_WR) / (sqrt(4 chat4) t_K)** is the heavy mass at which sigma = 1.
- **The generation W_R mass (round-1 F3).** Every comparison set was generated at M_WR = m_R = 4.5179895474961920e13 GeV
  (T_g = M_WR/13, the gauge dilution, the running of m_D to m_R and w in the seesaw depend on it). Per spectrum
  r = m_WR,p(L1)/m_R is recorded and r < 1 is flagged ("the leptogenesis input M_WR = m_R is inadmissible under the cone
  link": with elementary gauge fields the cone needs M_WR <= m_WR(L1)). **Label A** is the label under L1 (sec. 3.1).
  **Label B** evaluates the r >= 1 subset at m_WR = m_R, the sets' own W_R mass, which is admissible on the elementary-gauge
  branch because m_R <= m_WR(L1): sigma_p^B = mu_*(m_R)^2 / (2 t_K^2 M_eff,p^2), one mu_* for every entry.

### 1.2 chat4 = 1/2 (S0.1)

- chat4 is c4 when the spectral action's scalar kinetic term is written as K = (1/2) G (the Hessian record's convention).
- Derivation 1 (heat kernel). E = -1 (x) D_F^2 - i gamma^mu gamma5 (x) D_mu D_F gives tr(E^2) = 4 Tr_F D_F^4 +
  4 Tr_F (D_mu D_F)^2, and f0 a4 contains (f0/(8 pi^2)) [Tr D_F^4 + Tr (D_mu D_F)^2]: kinetic and quartic terms carry the same
  c4 = f0/(8 pi^2) with the same trace. L = c4 G + c4 Tr D^4 - c2 Tr D^2 = 2 c4 [(1/2) G + (1/2) Tr D^4 - ...]: chat4 = 1/2.
- Derivation 2 (canonical fields, the audit's boundary relations kappa_c^2 = 4 pi^2/(f0 a), lambda = 8 g^2 rho,
  sum y_M^2 = 8 g^2): M_eff^2 = lambda h^2 and m^2_shape = -mu^2 = -2 lambda h^2 = -2 M_eff^2, i.e. 4 chat4 = 2.
- Numerical routes (control P1): the gamma-trace identity; a heat-kernel-free Bloch computation of Tr f(D^2) for
  D = -i gamma.d + gamma5 eps cos(k x) (kinetic coefficient f0/(8 pi^2), independent of f2, equal to the quartic
  coefficient); the physical-units Hessian (eigenvalues of (Hess V, 2 c4 G): six shape modes at -2 M_eff^2, radial
  +4 M_eff^2).

### 1.3 Carrier, links, alpha~ and matching (S0.2)

- **(a) The spectral equality.** In the cone the W_R mass is M_WR^2 = 2 c4 g_R^2 G(delta_1 q, delta_1 q) = 2 c4 g_R^2 a r^4 and
  sum_i M_Ni^2 = a r^4, so sum_i (M_Ni/M_WR)^2 = 1/(2 c4 g_R^2) = 8 g_spec^2/g_R^2 with g_spec^2 = pi^2/(2 f0). The equality
  (g_R = g_spec at the boundary; applied to the physical masses without running, declared) is
  **sum_i (M_Ni/M_WR)^2 = 8, L1: m_WR = sqrt(sum_i M_i^2/8).** Equivalently M_WR = g_R h and M_Ni = y_Mi h for the canonical
  vev h of the rank-one carrier (the T3R = +-1 triplet formula), with sum y_M^2 = 8 g^2. The pairing
  (M_WR = g_R w/2, M_N = (y_M/sqrt2) w) of DIP D6 mixes the doublet and triplet conventions and gives 16; it is recorded as a
  variant.
- **(b) L2, the Majorana ceiling (reported).** y_M,3 <= sqrt(4 pi) gives M_WR = g_R(m_WR) M_3/y_M,3 >= g_R M_3/sqrt(4 pi)
  (cone pairing; the brief's g_R M_3/(2 sqrt(2 pi)) is recorded); g_R(m_WR) = g_2(m_WR) from the SM running, solved by
  fixed-point iteration (8 steps). L2 is the most favourable m_WR the ceiling allows.
- **(c) The scale chain.** COPIED from notes/kk_repair_2026-09-27/working/quotient_running.py: SM inputs at M_t = 172.57 GeV
  (Buttazzo et al. formulae as re-typed there), two-loop SM gauge running with the one-loop y_t and its two-loop gauge
  feedback, to m_WR; matching alpha_R(m_WR) = alpha_2(m_WR) (g_L = g_R), 1/alpha~ = (5/2)/alpha_1 - (3/2)/alpha_2 (+ offset,
  below), alpha_3 continuous; two-loop G_3221 running with Phi + chi_L + chi_R (b = (-7, -17/6, -17/6, 9/2)) up to the
  crossing mu_* where D = 1/alpha_3 - 1/alpha~ equals the target; integration DOP853, rtol 1e-10, atol 1e-12; crossing by a
  400-point scan of ln mu on [ln m_WR, ln 1e24] and brentq (xtol 1e-12). alpha~ is the SU(4)-normalised B-L coupling
  (T15 = sqrt(3/8)(B-L)).
- **Matching convention (pinned; AUTHOR DECISION D2).** The zeta-regularised KK threshold is a DR-bar-type quantity and the
  running is MS-bar. MS-bar-consistent one-loop matching: at m_WR the heavy W_R+-, Z' give 1/alpha~ += DELTA_MS
  (= (3/2) C(SU2)/(12 pi)); at the KK end D_MS = D_DR + DELTA_MS (= C(SU3)/(12 pi)), so mu_* is the root of
  D_MS(mu) = + DELTA_MS; DELTA_MS = 3/(12 pi) = 0.0795774715. The brief's literal convention (no offset, target 0) is recorded
  as "tree matching (brief literal)". The two constants add: at one loop the consistent mu_* is 1.091 times the literal one
  (sigma x 1.19).
- **The single-scale corner** m_corner is the root of D_tree,SM(m) = offset + target on the SM trajectory (tree: the Test LR
  crossing mu_c = 4.518e13 GeV; MS-bar: about exp(1/22) times it). For m_WR >= m_corner there is no G_3221 window.

### 1.4 t_K for the declared bulk content (S0.3)

- D(mu) = (1/4 pi)[sum_{t,c} db_{t,c} zeta'_{t,c}(0) - db0 ln(mu^2 R^2)] in the zero-mode EFT, db_{t,c} = w_t (T3 - T~)_{t,c}/6;
  the Lambda dependence cancels per W_B character (zeta(0) + N_0 = 0). ln(mu_* R) = sum db zeta'/(2 db0), t_K = mu_* R/sqrt3.
- Content and gauge: 7D background-field Feynman-'t Hooft gauge; SU(4) massive levels on the scalar spectrum with weight -21,
  zero modes -22 (untwisted only), co-exact A_y +1; X_R and X_L as free complex scalars (+2 per complex component). (T3 - T~)
  per character: adjoint (3, -3/2, -3/2), fundamental (-3/8, 3/8, 0); db0 = -11.5 (= b3 - b~ of the declared G_3221
  content). The unphysical sector of each massive level has net weight 0 (xi-independence).
- Zeta data by two paths (A: binomial series in c0/nu^2 with Hurwitz zeta functions; B: small-t expansion from Hurwitz values
  at negative integers plus the numerical heat-trace integral, t_c = 0.01, 12 powers, 18 terms), for the character-resolved
  towers of L(3,1) (scalars nu^2 - 1, co-exact 1-forms nu^2) and of S^5/Z3 (scalars nu^2 - 4), multiplicities as exact
  quasi-polynomials in nu (period 3) fitted and verified on 400 values.
- **t_K = 0.632944031532** (pure gauge 0.632997879114; scalar towers 0.631760542951; S^1 0.826993343133 = 3 sqrt3/(2 pi);
  S^5/Z3 scalar towers 0.566280050503).
- **Declared, outside the cone reading (round-1 F11).** X_L enters the bookkeeping as a free complex scalar: its towers in
  t_K and its zero mode chi_L in db0 and in the chain. The cone metric gives X_L no quadratic kinetic term at X_L = 0, so
  this content is declared, not derived from the cone reading (a hybrid, as for X_L's mass, sec. 0.3). The numerical effect
  is small: t_K 0.632944 against 0.632998 without the precursors, and about 2 % in the slope of the chain.

### 1.5 Structural facts (S1)

- **Twist bookkeeping.** Under W_B the 40 real coordinates (F, S, X) split into untwisted F 8, S 10, X 4 and twisted S 6
  (colour-lepton entries), X 12 (colour rows); the six shape directions and the six leptoquark generators carry the same
  phases w^(+-1); the four Wilson-line classes with a Higgs zero mode and only leptonic X components act on the 16 as
  W_B^(+-1) (topology review; T1(b) of SR/RESULTS_2026-09-25_T1_topology_check.md).
- **KK-extended block.** At a W_B-invariant stationary point Hess V and G do not couple twisted and untwisted coordinates;
  the internal gradient energy adds lambda G on the twisted block (lambda = 3/R^2 in Hessian units at KK level 1); the six
  shape modes are the only negative twisted modes and cross zero at lambda = 2 c2 - 4 c4 m(u_R)^2 = 2 c2 (1 - O(1e-23)) at
  the physical hierarchy.
- **Curvature (referee remark, round 1).** The a4 terms (1/6) R tr E and the E_F E_R cross term give a conformal-type mass
  for every mode of D_F; on M^4 x K it is uniform, R_K/6 = 1/R^2 on L(3,1) of radius R. It is absorbed in c2 (tuned to the
  physical vacuum) and cancels in sigma.
- **Level-1 twisted gauge sector.** The leptoquark directions t_a = delta_a X0 are flat directions of V and G-orthogonal to
  the shape directions, so the shape modes do not mix with the gauge fields at quadratic order. With the internal-gradient
  combination (m u + g T w) (gauge invariant) and the R_xi gauge-fixing function F = g T^T G u - m w, the level-1 spectrum is
  {lambda - 2 c2 (shape), lambda + M_V^2 (the physical Goldstone-A_y combination), xi (lambda + M_V^2) (unphysical),
  (4/3) lambda + M_V^2 (co-exact A_y)} for the scalars, lambda + M_V^2 for the massive leptoquark vectors and
  xi (lambda + M_V^2) for the ghosts (x6 each), M_V^2 = g^2 G(t_a, t_a).
- **Three families with one precursor** reduce to one family with c4 -> c4 b/a (H (x) G_fam: V and G both scale with a), so the
  shape eigenvalue stays -2 c2 with 2 c2 = 4 c4 M_eff^2, M_eff^2 = sum M^4/sum M^2, and the Galerkin check of one family is
  general (its energy depends on sigma only, after rescaling X).
- **Monotonicity.** The twisted generalized eigenvalues and the Galerkin energy of every twisted configuration do not decrease
  when lambda grows (lambda G is positive semi-definite; the gradient energy is non-negative and linear in lambda; the SM
  orbit has none). So the S1 conditions certified at sigma = sigma_hi hold for every spectrum with sigma_p >= sigma_hi.

### 1.6 The direction of the link (brief sec. 4)

- With elementary bulk gauge fields, 1/g_R^2 = 1/g_spec^2 + (positive), so sum_i (M_Ni/M_WR)^2 >= 8: for fixed heavy masses
  m_WR <= m_WR(L1). mu_* decreases as m_WR rises below the corner, so sigma_p(L1) <= sigma_p on the whole admissible family:
  **L1 is the least favourable member** (S2's "most favourable" is true at fixed m_WR, not at fixed spectra). L1 is kept as the
  spectral prediction.
- The family is bounded below by L2 (the ceiling): sigma_p(L1) <= sigma_p <= sigma_p(L2) (recorded, sec. 2.5 R5).
- The single-scale cap is the same rule on the branch: the corner is the largest m_WR the model admits (mu_* >= m_WR) and it
  lies below m_WR(L1), on the admissible side; capping = m_WR = min(m_WR(L1), m_corner).
- **Three facts about the cap (round-1 F8).** (i) For m_WR >= m_corner the zero-mode EFT below the KK scale is the SM, so
  mu_* equals the SM crossing (the corner) whatever m_WR is: sigma then depends only on M_eff, and capping gives the same
  sigma as "W_R above the KK scale". There the free-tower t_K is least reliable (x >~ 0.4, R8). (ii) Every spectrum with
  M_eff = cap has m_WR(L1) >= cap/sqrt8 = 6.63e13 GeV, above the corner, so (0, 0, cap) and (cap, cap, cap) give the same
  cap-level sigma: the choice of sec. 2.2 is moot. (iii) FULL is excluded before the run by the disclosed cap-level
  estimate (sigma ~ 0.08 at the corner, sec. 0.2).
- **Fact (iv): label B is FAIL or EMPTY for every set (referee round 2, finding 1; the author's disclosed arithmetic of
  sec. 0.2 made exact).** (a) Every comparison set was generated at m_R = 4.518e13 GeV, the tree single-scale crossing
  (named control R2), which lies below the MS-bar corner (about exp(1/22) m_R): label B's points are not capped. (b) At
  m_WR = m_R the tree D vanishes; after the MS-bar offset -DELTA_MS on 1/alpha~ at m_WR, D must still rise by 2 DELTA_MS to
  reach the target +DELTA_MS, and the G_3221 slope is 11.5/(2 pi), so mu_*(m_R) = exp(1/11.5) m_R = 1.0908 m_R at one loop
  (sec. 1.3's factor 1.091; two-loop corrections to the slope move it by well under 1 %). (c) r >= 1 means
  sum M^2 >= 8 m_R^2, and Cauchy-Schwarz gives M_eff^2 = sum M^4/sum M^2 >= sum M^2/3 for any spectrum, hence
  sigma^B = mu_*(m_R)^2/(2 t_K^2 M_eff^2) <= 3 (1.0908)^2/(16 t_K^2) = 0.557 < sigma_lo = 0.5917. (d) For strict passes
  (HIERARCHICAL: at most the two heaviest states can be near-degenerate) M_eff^2 >= 0.45 sum M^2 and sigma^B <= 0.41; when
  M_eff ~ M_3, sigma^B ~ 0.2. The bound holds for (a), (a[P]), (a[PZ]), (a'), (b), (b-full) and (b-neg) ((a') may hold
  non-hierarchical points; (c) still applies). Consequences, each excluded before the run: label B FULL or OVERLAP; the
  OVERLAP reading of sec. 6; P_U SUPERSELECTED; the conflict case of sec. 3.3 (on the r >= 1 subset
  sigma^B <= (mu_*(m_R)/m_corner)^2 sigma^A, about 1.087 sigma^A, so the precedence is moot). And the r >= 1 entries never
  support label A OVERLAP (their sigma^A <= sigma^B <= 0.557), so label A OVERLAP can come only from r < 1 entries. Put
  plainly: at the W_R mass at which every comparison set made the baryon asymmetry, no spectrum that the cone link admits
  there is stabilised; the run decides only whether candidates under L1 exist. The rules are kept; label B stays a record.

## 2. What is computed

### 2.1 Comparison sets (declared before any sigma exists)

The sets were fixed on reading-consistency grounds alone (round-1 F1), independent of any sigma. The type-II coefficient of
an exact point is vt = sgn * avt (record fields).
- **(a) the doublet content (the cone's own type II), under both X-parity declarations.** The sign of the doublet type II
  is (P^2 on fermions)(P^2 on X); the construction fixes the first (P^2 = -1) and not the second, so Test BAU-L (v4, secs.
  0.1, 1.1-1.2) has two co-decisive cone cards. Set (a) is the strict passes of those cards, both histories, as Test BAU-L
  records them: the strict records of L-II's union (verdict['L-II union']['strict_records'], H1 and H2: the strict passes
  of L-II and of its sub-scans L-II-U, the untuned edge, and L-II-Y, the y_t^PS <= 1 edge, each record tagged with its
  card; jobs 'L-II|H1', 'L-II|H2', 'L-II-U|...', 'L-II-Y|...'), all under the X-parity P (vt < 0), and the strict records of
  L-II+ (verdict['L-II+']['strict_records']; jobs 'L-II+|H1', '|H2'; formerly V-sgn) under the X-parity P o Z2^L (vt > 0).
  The loader checks every record against the jobs: per job, the strict count of its exact records equals its
  n_passing_strict; per history, the union's records number L-II + L-II-U + L-II-Y and L-II+'s number L-II+'s; per card
  and history, the records are exactly the job's strict passes (the same spectra, 'M'); every record's vt sign is its
  card's. PLUS the rows of Test BAU-L's card F-L with strict_L = True (the recorded class-2 points of Test BAU
  run 1 that pass strictly under L-II's rules: vt < 0, |vt| <= vt_ceil and the f = 1 vertex; evaluated and reproduced, as
  card F-L's own 'strict' count; X-parity P); deduplicated by spectrum. Every entry is tagged with its X-parity; a spectrum
  found under both declarations is kept once and belongs to both parity subsets. Not read: V3-L, V4-L and V-capG
  (variants) and V6-L (option 1's content with Test M's triplets, not the cone's). Reading: the minimal doublet content
  (c_M = 0, real vt, y_t^PS <= sqrt(4 pi), heavy X_L; Test BAU-L sec. 0.1) under either X-parity declaration. Read from
  SR/results/baul_run_run<M>.json, M the first complete Test BAU-L run under its pinned prefix (--baul-run, default 1;
  recorded); the record must carry that prefix, be complete and not a dry or synthetic run; its sha256 is recorded.
  Recorded and printed in the verdict line: Test BAU-L's doublet-content label with the parity that gives it and its flags,
  and the labels of L-II (over the union with L-II-U and L-II-Y, as Test BAU-L takes it) and of L-II+, with their histories
  and flags. Test BAU-L's pooled labels (V3-L, V-capG, V6-L) are not read.
- **(a[P]) and (a[PZ]), the parity subsets (recorded, each with labels A and B):** the entries of set (a) under the X-parity
  P and under P o Z2^L. A label on (a[P]) speaks for the declaration X-parity P, a label on (a[PZ]) for P o Z2^L.
- **(a') recorded variant (not decisive):** the cone cards' non-strict passes (passing, not HIERARCHICAL or TUNED),
  deduplicated, with their label.
- **(b) the triplet reading with P_F (a screen):** the strict passes with vt > 0 among the strict passes of T0-P(real) in
  Test BAU run 1 (cards 'T0-P(real)|H1', '|H2' of bau_run_run1.json: 7 in H1, 17 in H2, all P_F-ALLOWED at row level by
  Test BAU-S card F) and of cards S and S-profile (P_F) in Test BAU-S run 1 (jobs 'S|H1', 'S|H2', 'S-profile bin k|H1/H2'
  of bau_sign_run_run1.json: all 136 have vt > 0): 160 entries. Triplet content, vt/w held fixed: a screen of another
  content, not a re-run and not the cone's type II (its sign is wrong for the doublet content).
- **(b-full) and (b-neg) recorded variants, each with its label:** all 167 strict passes (Test BAU run 1's free-nuisance
  treatment of vt, both signs: no single realisable reading), and the 7 class-2 entries (vt < 0, Test BAU run 1, H2,
  triplet vertex): excluded by P_F (sign); under the doublet reading those with |vt| > vt_ceil are excluded by size and the
  others are re-evaluated by card F-L (set (a)) (referee round 2, finding 3).
- **Both sets are also screens in m_WR** (round-1 F3): they were generated at M_WR = m_R, while L1 evaluates them at
  m_WR(L1); r and label B (sec. 1.1) record this.
- **Strict pass** (Test BAU's rule, copied from bau_common.passes): accepted, R_lo >= R_thr, R_core_lo >= R_thr/2, not DL2,
  HIERARCHICAL and Delta <= 10. For every card and job read, the loaders require the number of strict passes to equal the
  record's summary n_passing_strict (Test BAU run 1: 7, 24; Test BAU-S run 1: 136 over S and the profile; Test BAU-L: its
  own counts, per cone job), else INCOMPLETE; they require the records not to be dry or synthetic runs (Test BAU run 1's
  record has no such fields; it is pinned by sha256). Record numbers are read through float() (the JSON writes non-finite
  values as strings). The heavy spectrum is the exact point's field 'M' (card F-L: the row's 'M').
- **Decisive set:** (a) if non-empty, otherwise (b). When (b) decides, its labels are printed as "SCREEN <label> (triplet
  content, P_F)" and the verdict line states "the cone cards L-II, L-II-U, L-II-Y, L-II+ (minimal doublet content, both
  X-parities) and card F-L have no strict pass (doublet content <X> under <parity>)", with Test BAU-L's doublet-content
  label X; an empty set (a) does not mean that the cone has no T0 leptogenesis at all (the doublet content may be
  FINE-TUNED-ONLY, THEORY-LIMITED or SEARCH-LIMITED, and a FAIL is scoped by Test BAU-L sec. 0.1).

### 2.2 S2 per spectrum (primary)

- M_eff,p, sum M^2, m_WR,p (L1, K_A7 = 8), mu_* (MS-bar-consistent chain, two loops) or the corner (SINGLE-SCALE-CAPPED),
  sigma_p with chat4 = 1/2 and t_K = 0.632944031532, M_eff*(m_WR,p), r = m_WR,p(L1)/m_R (flag r < 1), vt, the class and
  (set (a)) the X-parity,
  the flag (OK, SINGLE-SCALE-CAPPED, ABOVE-PLANCK for mu_* > Mbar_Pl, NO-CROSSING below 1e24 GeV), and the couplings used by
  R8: g4 = g3(mu_*) (at the corner for capped points) and g_R(m_WR) = the SM g_2 at m_WR (round-1 F9).
- **Label B** (round-1 F3): the r >= 1 subset of each set, evaluated at m_WR = m_R with the same chain (one mu_*(m_R)); the
  cap-level spectrum is evaluated at m_R as well for label B's FULL condition. An empty subset gives "label B EMPTY".
- **The cap-level spectrum** (AUTHOR DECISION D4; moot by sec. 1.6 (ii)): p = (0, 0, cap), cap = 1.876547346944294e14 GeV
  (M_eff = cap, sum M^2 = cap^2, its own L1 m_WR).

### 2.3 S-lin (a consistency check with its own label)

- Its label is fixed analytically before the run (round-1 F12): on any W_B-type holonomy the untwisted (1,1,3) block keeps
  the e_R e_R direction at -2 c2 (the class-weighted lock). The computation checks the code and the arena.
- The pure-Majorana linear arena: H in Sym^2(C^8) (index (I, a), lepton I = 3), V = 2 c4 tr(HH^+)^2 - 2 c2 |H|^2 (the spectral
  potential of one family), flat metric G = 2 |dH|^2, at D5 (H = h E_{(3,0),(3,0)}, h^2 = c2/(2 c4)), coordinates restricted to
  (10,1,3) = Sym^2(C^4) (x) Sym^2(C^2). Untwisted coordinates under W_B: phase W_I W_J = 1. The generalized spectrum of
  (Hess V, G) on them; negatives counted below -1e-6 c2. Recorded: the same on the whole Sym^2(C^8) and on the cone (the X
  lepton row).

### 2.4 The P_U card (Test U-W; a consistency check)

The card's items are fixed analytically (round-1 F12: e.g. item (iii), W_B's SO(6) image is a rotation by 4 pi/3 in three
planes, whose centraliser is u(3) with centre J_+); the computation checks the code and the Jordan-Wigner bookkeeping.
On the Cl(10) block (Jordan-Wigner, V_+ = gammas 0-5, V_- = 6-9, carrier (4,1,2) = chiralities (-,-), mirror (+,+)), with
W_B = exp(2 pi i (B-L)), B-L = (2/3)(1/2) sum_{k<3} s3^(k) on the spinor:
- (i) zero-mode carrier: the W_B-invariant part of the carrier has complex dimension 2, is the lepton row (x) C^2 ("e4 (x) r";
  the invariant rows must be exactly [3] in the carrier's (row, SU(2)_R) order), and every state in it is rank one as a 4 x 2
  matrix and pure (annihilator dimension 5), 20 random r;
- (ii) families: one precursor gives H = (line)(line)^T (x) G_fam; every heavy state has internal purity 1 and weight 1 on the
  common line (random symmetric G_fam);
- (iii) J_+: the SO(6) image of W_B has a 9-dimensional centraliser u(3) whose 1-dimensional centre is spanned by J_+ (the
  V_+ block of the standard J), to 1e-9;
- (iv) J_- is SU(2)_R gauge: for 12 random r the polar part of the moment map of the zero-mode state has V_+ block +-J_+
  (1e-9) and a V_- block of one fixed (anti-)self-dual type that varies with r (spread > 0.1);
- (v) the L/R residue: the mirror half has the same invariant structure (dimension 2, lepton row) and 4 of the 16 states are
  invariant: W_B treats X_R and X_L alike, so the residue stays a spontaneous P breaking as in Test LR.
The card holds iff (i)-(v) hold.

### 2.5 Recorded extras (no label unless stated)

- R1 the other of sets (a) and (b) in full (its labels A and B recorded); the parity subsets (a[P]) and (a[PZ]) and sets
  (a'), (b-full) and (b-neg) with their labels A and B (sec. 2.1); label B of every set.
- R2 variants of the decisive set with labels recorded: tree matching (brief literal); K_A7 = 16 (brief); L2 (cone) and L2
  (brief); one-loop running (both segments); t_K scalar towers only; S^1 (t_K = 0.827, lambda_1 = 1/9); S^5/Z3 (t_K =
  0.566280050503, lambda_1 = 5).
- R3 the single-scale corner: sigma at m_WR = mu_* = m_corner for M_eff = cap and for the decisive set's median M_eff.
- R4 M_eff*(m_WR) on 25 log-spaced points from 1e6 GeV to the corner; the free-y_nu window: for each strict pass the largest
  m_WR with sigma >= 1 and with sigma >= sigma_hi (log interpolation); uninformative alone (Habit B).
- R5 the elementary-gauge branch (AUTHOR DECISION D7): per spectrum [sigma(L1), sigma(L2)]; BRANCH-EXCLUDED if every strict
  pass has sigma(L2) <= sigma_lo, BRANCH-OPEN if some has sigma(L2) >= sigma_hi, BRANCH-MARGINAL otherwise.
- R6 the S1 numbers, copied from the controls record of the same run into the run record (round-1 F13).
- R7 not computed (not cheap): the bounce action W_B -> trivial (needs the non-flat interpolating path on L(3,1) and the
  monolith kernel normalisation); the one-loop running variant of L1 (the cone's Majorana operator is dimension five).
- R8 (AUTHOR DECISION D3; not in the brief) vev-shifted twisted leptoquark towers in t_K: t_K(x) on x = 0, 0.05, ..., 0.6 by
  path B (path A checked on every fourth point), x = M_LQ,vev^2/gap^2 = (g4(mu_*)/g_R(m_WR))^2 (M_WR/mu_*)^2 t_K(x)^2 with
  g_R(m_WR) the SM g_2 at m_WR (M_LQ,vev = g4 h, h = M_WR/g_R(m_WR); round-1 F9), solved by 8 fixed-point steps (x clamped at
  0.6 and flagged), sigma recomputed with t_K(x); label recorded. Omitted, each about 3 % of the vector effect: the X Goldstone
  towers, which pair with the shifted vectors at lambda + M_V^2 (T3's spectrum), and the shape-tower shift -2 M_eff^2. In a
  real run the table's x = 0 value must equal t_K to 1e-9 (no rescale), else INCOMPLETE (rule 4).

## 3. Labels and verdict line

### 3.1 Test S (decisive set): label A (L1) and label B (the r >= 1 subset at m_WR = m_R)

- The same rule gives both labels, on the entries of the decisive set (label A: all strict passes under L1; label B: the
  r >= 1 subset at m_WR = m_R, sec. 1.1):
  - **FULL:** every entry has sigma_p >= sigma_hi, and so does the cap-level spectrum (evaluated the same way).
  - **OVERLAP:** not FULL, and some entry has sigma_p >= sigma_hi.
  - **FAIL:** every entry has sigma_p <= sigma_lo.
  - **MARGINAL:** otherwise.
  - The thresholds are inclusive (sigma_p = sigma_hi counts as >= sigma_hi; sigma_p = sigma_lo as <= sigma_lo).
- FULL and OVERLAP also need the S1 structural conditions (sec. 4.1); if one fails, the label is
  **MARGINAL (S1 STRUCTURAL FAIL)** (AUTHOR DECISION D5). **EMPTY** if there are no entries (label B EMPTY when no entry has
  r >= 1).
- SINGLE-SCALE-CAPPED entries count, evaluated at the corner; only they are counted as capped. Entries flagged ABOVE-PLANCK
  or NO-CROSSING are excluded from the labels and their number is reported (round-1 F7; not expected for these sets).
- For set (a) both labels are computed on the whole set (both X-parity declarations); the same rule on each parity subset
  gives the recorded parity labels (a[P]) and (a[PZ]), printed in the verdict line (sec. 2.1).
- When set (b) decides, both labels are printed as **SCREEN <label> (triplet content, P_F)** (round-1 F2).
- Label B FULL and OVERLAP are excluded before the run for every set (sec. 1.6 (iv)); the rule is kept and label B is a
  record.
- **INCONCLUSIVE (controls)** if a control of sec. 4 fails; **INCOMPLETE** as rule 4.

### 3.2 S-lin (a consistency check)

- **CONE-NECESSARY** if the linear (10,1,3) arena has an untwisted negative mode at D5 (W_B cannot lift it: the
  class-weighted lock); **LINEAR-STABILISABLE** otherwise.

### 3.3 P_U (round-1 F3)

- **P_U SUPERSELECTED** iff set (a) is decisive, label B (of the whole set (a)) is FULL or OVERLAP and the card holds
  (excluded before the run by sec. 1.6 (iv); the rule is kept);
  **P_U REFORMULATION** iff set (a) is decisive, label A is FAIL and P_U is not SUPERSELECTED; **P_U INCONCLUSIVE** otherwise
  (in particular whenever set (b) decides: a screen of another content neither closes nor opens P_U).
- The two conditions can hold together: label A FAIL with label B FULL or OVERLAP (on the r >= 1 subset sigma^B >= sigma^A,
  because m_R <= m_WR(L1) and mu_* does not increase with m_WR, sec. 1.6). SUPERSELECTED is then the label, since label B
  evaluates the spectra at the W_R mass their leptogenesis used; the verdict line states both labels. (With m_gen = m_R this
  case is excluded before the run, sec. 1.6 (iv): the precedence is moot.)
- The parity labels name the X-parity declaration(s) under which a P_U label holds (the subset(s) whose label B is FULL or
  OVERLAP, or whose label A is FAIL).

### 3.4 Verdict line

When set (a) decides: "Test S: <label A> (label A, L1) ; label B (r >= 1 at m_WR = m_R) <label B> [set (a), n strict passes
(L-II n, L-II-U n, L-II-Y n, L-II+ n, F-L n, duplicates n), sigma min/median/max, cap-level sigma, capped n, excluded n,
r < 1 n ; label B subset n] ; X-parity P: label A <label>, label B <label> (n <n>, label B subset <n>) ; X-parity P o Z2^L:
label A <label>, label B <label> (n <n>, label B subset <n>) ; Test BAU-L doublet content <label><flags> under <parity> ;
L-II (with L-II-U and L-II-Y) <label><flags> [H1 <label>, H2 <label>] ; L-II+ <label><flags> [H1 <label>, H2 <label>] ; S1
structural PASS|FAIL ; S-lin <label> ; <P_U label> ; recorded: other set <label A> (label B <label B>) ; (a') <label> ;
(b-full) <label> ; (b-neg)
<label> ; tree matching <label> ; K=16 <label> ; L2 <label> ; one-loop <label> ; t_K scalar <label> ; S^1 <label> ; S^5/Z3
<label> ; vev-shifted towers <label> ; branch <label> ; corner sigma (cap) <x> (median) <y>", the flags being Test BAU-L's
(MARGINAL), EW-DOMINATED, CEILING and TUNE-EDGE as it prints them.
When set (b) decides, the head reads "Test S: SCREEN <label A> (triplet content, P_F) (label A, L1) ; label B SCREEN <label B>
(r >= 1 at m_WR = m_R)", the bracket has no per-card counts, the parity labels are EMPTY, and the line ends with "; the cone
cards L-II, L-II-U, L-II-Y, L-II+ (minimal doublet content, both X-parities) and card F-L have no strict pass (doublet
content <X> under <parity>)".
If label A is OVERLAP (or FULL) and label B is neither FULL nor OVERLAP, the line adds "; label A <label A> without label B
FULL/OVERLAP: candidate spectra for Test S-nu (the leptogenesis was computed at a W_R mass the cone link does not give them)"
when set (a) decides, and "; SCREEN: label A <label A> without label B FULL/OVERLAP: candidate spectra of the triplet content
(P_F) for Test S-nu (...)" when set (b) decides.
If the R8 table check fails (rule 4), the line reads "Test S: INCOMPLETE (R8 table: <reason>) ; the labels computed are
recorded, not a verdict: <the line above>" (vev-shifted towers NOT COMPUTED (R8 table)), after the record is written.

## 4. Controls (all must pass before tss_run.py runs)

- **C0 pins:** the prefix (enforced in a real run); runtime versions; the sha256 of every file of sec. 0.4; Test BAU-L's
  protocol prefix recomputed from its file (one marker) and compared with BAUL_PREFIX_SHA (referee round 2, finding 2).
- **P1 chat4:** (a) tr(E^2) = 4 Tr D^4 + 4 Tr (dD)^2 (3 draws, 1e-12 relative, Clifford relations 1e-14); (b) Bloch, for
  f = e^-v and (1+v) e^-v: A = -f2/(8 pi^2) and B = f0/(16 pi^2) to 1e-6 relative, D = 3 f0/(64 pi^2) to 1e-5, kinetic/quartic
  ratio 1 to 1e-5 (eps in {0.01, 0.02, 0.03}, k in {0.05, 0.1, 0.15, 0.2}, 40 Bloch momenta, p_max = 7.5); (c) physical units,
  3 draws (f0 in [0.5, 3], rng 20260930101): exactly six shape eigenvalues of (Hess V, 2 c4 G) at -2 M_eff^2 (1e-8) and the
  radial at +4 M_eff^2 (1e-8), gradient below 1e-10; (d) canonical route: sum y^2 = 8 g^2, lambda = rho sum y^2 (1e-9),
  M_i = y h, M_eff^2 = lambda h^2 and the canonical shape -2 M_eff^2 (1e-12); CHAT4 = 1/2.
- **P2 carrier, alpha~, matching:** (a) 3 draws (rng 20260930202): W+- degenerate (1e-12), sum M^2/M_WR^2 = 8 at g_R = g_spec
  (1e-9), ratio x 2 c4 g_R^2 = 1 at g_R^2 = 0.29 (1e-9), |delta_LQ H|^2 = |delta_WR H|^2 (1e-12); (b) T15 = sqrt(3/8)(B-L),
  Tr T15^2 = 1/2, the SM hypercharges on the 16, the matching coefficients (constants only); (c) C_A(SU2) = 2, C_A(SU3) = 3
  (1e-12) and DELTA_MS = 3/(12 pi) (1e-14); (d) Chain.to_lr itself (round-1 F16) on 10 synthetic coupling sets, both
  matchings: 1/alpha_Y = 1/alpha_R + (2/3)/alpha~ - (2/3) offset (tree: 0; MS-bar: 2/(12 pi)), g_L = g_R = g_2, g_3 and y_t
  continuous (1e-12).
- **P3 zeta data and t_K:** (a) paths A and B agree for the nine towers (zeta'(0) to 1e-12, S^5/Z3 1e-11; zeta(0) to 1e-12);
  (b) the full S^3 Laplacian (zeta(0) = -1, zeta'(0) = -zeta(3)/(2 pi^2) - ln pi) and the nu^2 (x nu^2) operator (0,
  -zeta(3)/(2 pi^2)), both paths, 1e-12; (c) S^1: t_K = 3 sqrt3/(2 pi) (1e-12); (d) the recorded s2_explore values to their
  printed digits and zeta_c(0) of the co-exact towers = (1, 0, 0); (e) zeta(3) by direct summation (2e5 terms) = closed form
  (1e-9); (f) (T3 - T~) per character from explicit generators and db0 = -11.5 = b3 - b~ of the RGE engine (1e-12);
  (g) t_K = 0.632944031532, the scalar-tower, S^5/Z3 and S^1 values to 1e-11.
- **K1-K4** (the Hessian record's controls, copied): K1 the certified traces Tr D^2 = 46368, Tr D^4 = 63195696 (1e-9);
  K2 the universal seed spectra {-7/2:4, -4:6, 0:9, 8:1} and {-2:4, 0:12, 8:4}; K3 the six shape eigenvalues = -2 c2 at
  (c2, c4) = (2, 1) and (3, 0.7); K4 gauge invariance (1e-10) and 12 gauge zero modes at the CCvS point (residual 1e-6).
- **T2 three-family identity:** three complex symmetric family matrices (hierarchies (1, 0.3, 0.05), (1, 0.1, 0.001),
  (1, 0.6, 0.3); c2 = 1.7, c4 = 0.6; rng 20260930303): exactly six negative eigenvalues at -2 c2 (1e-8), 4 c4 M_eff^2 = 2 c2
  (1e-9), radial 4 c2, and with lambda G on the twisted X coordinates six negatives at lambda = 2 c2 (1 - 1e-6), none at
  2 c2 (1 + 1e-6).
- **T5 spectra:** the L(3,1) scalar and co-exact 1-form multiplicities per character from Gelfand-Tsetlin branching plus the
  Hodge recursion equal the Hopf-weight formulas (l, k <= 29); the sums over characters equal the full dimensions; the
  lowest eigenvalues per character are L(3,1) scalars (8, 3, 3), co-exact (4, 4, 4), S^5/Z3 (12, 5, 5), S^1 (1, 1/9, 1/9).
- **T6 W_B bookkeeping:** the Wilson-line scan (order <= 12) reproduces 488 / 62 / 0 / 0 / 4 classes; the four cone classes act
  on the 16 as W_B^(+-1) with four fermion zero modes; the coordinate split of sec. 1.5; six twisted su(4) generators with the
  shape-mode phases; the recorded dt1_run.json projector check [True x 4].
- **R1** the SM two-loop coefficients (b and B against the reference, 1e-12) and the G_3221 contents' b.
- **R2** the single-scale crossing (tree convention): 4.518e13 GeV at two loops, 5.171e13 GeV at one loop (1e-3 relative);
  Test LR's 4.51803e13 (1e-3).
- **R3** the KK repair LOW-mR crossings (tree convention, g_L = g_R at m_R): LR-chi two loops m_R = 1.545e9 -> 5.016e17 GeV,
  one loop 2.213e9 -> 5.038e17; LR-Delta two loops 1.699e6 -> 5.017e17, one loop 5.412e6 -> 5.038e17 (1e-3 relative; the
  recorded m_R are rounded to four digits).
- **R4** g_2(mu_c) = 0.540744 (Test LR; 1e-4).
- **LA the set-(a) loader** (round-1 F5; Test BAU-L v4 layout), on SYNTHETIC Test BAU-L-format records written by the
  control into <output>/tss_synth_baul/runN/ (synthetic prefix, known counts): the complete record, with the strict records
  of the L-II union and of L-II+ in Test BAU-L's field set, is read with the expected counts (strict passes per cone job:
  L-II 0 in H1 and 3 in H2, one with R_lo written as the JSON string inf; L-II-U 1 and 0;
  L-II-Y 0 and 1, the latter an L-II spectrum; L-II+ 2 and 1 with vt > 0, the latter an L-II spectrum, i.e. under both
  X-parities; F-L strict_L 2, one an L-II spectrum; the non-strict and the non-reproduced F-L rows excluded; the strict
  passes of V3-L, V4-L, V-capG and V6-L ignored; set (a) 7 = 10 - 3 duplicates, X-parity P 5, P o Z2^L 3, both 1; set (a')
  4, one with Delta written inf; the doublet-content, L-II and L-II+ labels) with the X-parity tags and signs; a record with
  no strict pass in any cone card or F-L row is accepted with set (a) empty; records broken by a count mismatch (in L-II and
  in L-II+), a vt sign contradicting the card's X-parity, a union record missing, a record whose spectrum is not the
  job's, a record of another card, dry_run, synthetic, a wrong prefix, a run field different from M, a missing cone job,
  a missing verdict item, an F-L count mismatch, card F-L FAILED, an F-L block marked synthetic, a strict_L row with
  vt >= 0 or an incomplete run are refused (INCOMPLETE); the first-complete-run rule (run 2 refused while run 1 is
  complete; an incomplete run 1 does not block); a missing file, an unpinned prefix (TO_BE_PINNED) and, under the pinned
  BAUL_PREFIX_SHA (the real-run default), a record written under another prefix are refused; the count check used by both
  loaders refuses a mismatch. The synthetic records are named SYNTHETIC_tss_baul_format_run<N>.json. Sub-check on Test
  BAU-L's own layout (referee round 2, finding 5): the pinned record written by the frozen Test BAU-L code in its dry
  mode (sec. 0.4; baul_run.py 506ed950..., dry and synthetic), its top-level flags patched in memory (run 1, a test prefix,
  dry_run and synthetic False, card F-L's synthetic flag and 'strict' count), is accepted with set (a) 5 (X-parity P 5,
  P o Z2^L 0), (a') 41, the strict records {union H1 2, H2 3, L-II+ 0, 0} and the doublet content PASS under X-parity P,
  and seven broken variants of it are refused (a union record dropped, a union record with vt > 0, a union record of
  another card, an n_passing_strict mismatch, 'doublet content' missing, card F-L FAILED, a record spectrum off by 1e-6).
- **S2A the decisive-stage arithmetic** (round-1 F6; synthetic inputs and the named control point only): (a) the one-loop
  MS-bar/tree corner ratio equals exp(1/22) (3e-3; synthetic SM couplings), and at m_R = 1.545e9 GeV (LR-chi, two loops) the
  MS-bar/tree crossing ratio equals exp(2 pi (2 DELTA_MS)/11.5) = 1.0908 (1e-2); (b) sigma_of = mu^2/(2 t_K^2 M^2) and
  meff_star = mu/(sqrt2 t_K) (1e-14); (c) on the synthetic chain a spectrum with m_WR(L1) above the corner is
  SINGLE-SCALE-CAPPED with sigma = corner^2/(2 t_K^2 M_eff^2), and one below it is uncapped with m_WR = sqrt(sum M^2/8) and
  mu_* > m_WR; (d) the label rule on 13 hand-built cases (all >= sigma_hi with the cap below: OVERLAP; FULL; mixed: MARGINAL;
  all <= sigma_lo: FAIL; values exactly at sigma_hi and sigma_lo and just inside them; S1 fail: MARGINAL (S1 STRUCTURAL
  FAIL); EMPTY), the exclusion of ABOVE-PLANCK and NO-CROSSING rows with their count and the capped count, and the P_U logic
  of sec. 3.3; (e) on 12 synthetic spectra m_WR(L2) < m_WR(L1) and sigma(L1) <= sigma(L2); (f) label B on synthetic
  spectra: the r >= 1 subset selected (and only it), every member at m_WR = m_gen with one mu_*, the sigma formula, the label,
  and an empty subset giving EMPTY.

### 4.1 S1 structural conditions (recorded by tss_controls.py; FULL and OVERLAP need them)

- **T1 KK-extended twisted block:** at the aligned benchmark (CCvS Yukawa pattern, s = 2, v = eps/2, delta = c2 - 8 c4 v^2,
  c2 = 2, c4 = 1) for eps = 1e-2 and 1e-3: stationary (1e-8), Hess(tw, un) below 1e-9 and G(tw, un) = 0, exactly six
  twisted negatives at lambda = 0 equal to -2 c2 + 4 c4 m(u_R)^2 (1e-8 c2), six negatives at 0.999999 lambda_c and none at
  1.000001 lambda_c, at 2 c2 and at sigma_hi 2 c2 (with a positive minimum); the untwisted spectrum recorded. The pure-Majorana
  X block: (6, 6, 0, 0) negatives at lambda = 0, 2 c2 (1 -+ 1e-6), sigma_hi 2 c2.
- **T3 level-1 gauge sector:** gauge directions flat (1e-9) and G-orthogonal to the shape directions (1e-12), G(t_a, t_b)
  proportional to the identity; at sigma = sigma_hi and 1 + 1e-6, for g in {0, 0.1, 0.5, 1, 3} and xi in {0.5, 1, 2}: the
  spectrum of sec. 1.5 (1e-8), the physical part xi-independent, vectors and ghosts as stated, no negative physical mode.
- **T4 Galerkin:** analytic gradient against central differences (1e-7); the quadratic shape-mode energy equals
  (1/2)(lambda - 2 c2) G <|z1|^2> (1e-6); at sigma_hi 40 L-BFGS starts (seed 20260930500 + int(1000 sigma)) find nothing below
  the SM orbit (min E >= E_SM - 1e-9 |E_SM|, no start below); search sensitivity: at sigma = 0.9, 20 starts find a lower
  configuration (by more than 1e-4). Quadrature: 6 Gauss-Legendre points in u = |z1|^2 and 12 x 12 in the Hopf angles (exact
  for the degree-(4,4) integrand). Recorded: sigma = 1.

## 5. Priors

Written by the author after the pins, the referees' rounds and the disclosed expectations of sec. 0.2, before any sigma_p
exists. They replace the priors of the first draft (which rested on an entry that no realisable reading admits), of the
second (written before set (a) included card L-II+) and of the third (written before the label-B bound, sec. 1.6 (iv)).

| outcome | prior |
|---|---|
| set (a) non-empty (a strict pass of L-II, L-II-U, L-II-Y or L-II+, or an F-L row with strict_L) | 90 % |
| label A if set (a) decides: OVERLAP / MARGINAL / FAIL / FULL | 35 / 35 / 30 / 0 % |
| label A if set (b) decides (SCREEN): OVERLAP / MARGINAL / FAIL / FULL | 20 / 65 / 15 / 0 % |
| label B (every set): FAIL or EMPTY | 100 % (derived, sec. 1.6 (iv)) |
| "candidate spectra for Test S-nu" printed (the set-(a) note or the SCREEN note) | 34 % |
| P_U: INCONCLUSIVE / REFORMULATION / SUPERSELECTED | 73 / 27 / 0 % (SUPERSELECTED excluded, sec. 1.6 (iv)) |
| INCONCLUSIVE (controls) or INCOMPLETE | 4 % |
| S1 structural conditions PASS | 97 % |
| S-lin CONE-NECESSARY | 97 % |
| P_U card holds | 95 % |
| branch label (R5) of the decisive set: BRANCH-OPEN | 80 % |

- The margin m = 0.3 (a factor about 2 in sigma) is meant to cover the matching convention (x1.19), the vev-shifted towers
  near the corner (up to about x1.2 at x = 0.4), the loop order of the chain and the t_K scheme. It is not meant to cover the
  choice K_A7 = 8 against 16, which is a correction (sec. 1.3(a)), recorded as a variant.

## 6. What the outcomes mean

- **Reachable outcomes (sec. 1.6 (iii)-(iv)).** Set (a) deciding: label A OVERLAP ("candidate spectra for Test S-nu"),
  MARGINAL (or MARGINAL (S1 STRUCTURAL FAIL)) or FAIL (P_U REFORMULATION); label B FAIL or EMPTY; P_U INCONCLUSIVE or
  REFORMULATION. Set (b) deciding: SCREEN OVERLAP (with the SCREEN candidate note), SCREEN MARGINAL or SCREEN FAIL; label B
  SCREEN FAIL or EMPTY; P_U INCONCLUSIVE. Otherwise "INCONCLUSIVE (controls)" or "INCOMPLETE (<reason>)". Excluded before
  the run: FULL (iii); label B FULL or OVERLAP, the OVERLAP reading below and P_U SUPERSELECTED (iv). Their readings are
  kept below as the rules' readings.
- **Scope of every pass (round-1 F10).** FULL and OVERLAP are statements at tree level about the X_R + gauge sector, with
  X_L's positive mass and the stabilisation of K (its radion and moduli) declared. S1 covers neither X_L's twisted modes
  (no quadratic cone metric at X_L = 0; their mass is declared outside the cone, Test LR D7, kappa_L w^2/2) nor the moduli of
  K, nor one-loop corrections to the twisted masses (the margin); T3 is done at F = S = 0, which is harmless (the S
  components of the leptoquark directions are suppressed by v^2/M^2).
- **Readings by set and by label (round-1 F1-F3).** Labels of set (a) speak about the doublet content, the cone's own type
  II, under either X-parity declaration: the construction does not fix the X-parity (Test BAU-L secs. 0.1, 1.1-1.2), so
  the decisive labels are those of the whole set (a), as Test BAU-L's doublet-content label is the better of its two
  cards. A label on the parity subset (a[P]) speaks for the declaration X-parity P (vt < 0), a label on (a[PZ]) for
  P o Z2^L (vt > 0); every reading below names the declaration(s) whose subset carries it, and a pass carried by one subset
  only holds under that declared discrete input. Labels of set (b), printed as SCREEN, speak about spectra of the triplet
  content with P_F (a screen of another content): a SCREEN label is not a statement about the cone, and it neither closes
  nor opens P_U. Both sets were generated
  at M_WR = m_R. Label A evaluates every entry at the link's m_WR(L1), which for r < 1 lies below the M_WR = m_R of its
  leptogenesis (inadmissible for that leptogenesis on the cone); label B evaluates the entries with r >= 1 at m_WR = m_R
  itself, admissible for them on the elementary-gauge branch (sec. 1.6), so that the leptogenesis and Test S use one W_R
  mass.
- **FULL** (set (a) decisive, label A and label B FULL). Every heavy spectrum of the doublet content that makes the baryon
  asymmetry, and the cap itself, leaves the twisted gap above the tachyon with margin: in the W_B sector on the cone, D5 is a
  perturbatively stable discrete datum (both halves: colour by projection, charge by the single zero-mode orbit), with no
  leptoquark or sextet zero mode. It is kinematics: the sector is a metastable choice ("not topological": SU(4) bundles on
  3-manifolds are trivial; the one-loop energy prefers the trivial or maximally twisted sector), its lifetime is unchecked
  (R7), and the input count does not fall (minus the D5 bit, the leptoquark sign and the hard constraint; plus the sector, K,
  its stabilisation, brane families, a bulk finite triple for the X sector (round-1 F4), mu_Phi). Test M's 4D PS running to
  ~1e17 GeV is lost (no PS phase above mu_*); T0 and the PS Yukawa relations survive only with brane families. (FULL is
  excluded before the run by the cap-level estimate, sec. 1.6 (iii).)
- **OVERLAP** (set (a) decisive, label B FULL or OVERLAP, not both labels FULL; excluded before the run, sec. 1.6 (iv)).
  Some passing spectra would be compatible at a W_R
  mass admissible for them (m_WR = m_R on label B's subset), under the X-parity declaration(s) whose subset carries them
  (the parity labels B): the same statement holds on that subset, with the same input
  accounting, and Test S becomes a bound M_eff < M_eff*(m_WR) tying the heaviest nu_R to the leptoquark scale; through T0's
  seesaw it raises m_1,min and Sigma m_nu,min (the only observable handle; Test S-nu, scoping C2, decides whether T0-P
  still passes inside the window). If label A is FAIL at the same time (sec. 3.3), the link L1 itself fails and the
  compatibility rests on m_WR = m_R, below the link (an elementary gauge kinetic term of the size that gives it); the
  reading states this.
- **Candidate spectra** (set (a) decisive, label A OVERLAP or FULL, label B neither FULL nor OVERLAP): "candidate spectra for
  Test S-nu (the leptogenesis was computed at a W_R mass the cone link does not give them)". The spectra compatible under L1
  all have r < 1 (on the r >= 1 subset sigma^B >= sigma^A), and their asymmetry was computed at M_WR = m_R, above the
  m_WR(L1) at which Test S evaluates them (the parity labels A say under which declaration). No statement about D5
  follows until Test S-nu recomputes their leptogenesis at m_WR(L1); P_U stays INCONCLUSIVE.
- **FAIL** (set (a) decisive, label A FAIL, label B neither FULL nor OVERLAP). Under the spectral link the twisted gap never
  beats the tachyon for the doublet content's spectra that make the baryon asymmetry, nor with margin at their own W_R mass
  for those that admit it (label B FAIL, MARGINAL or EMPTY): D5 stays a declared hard constraint; P_U is closed as
  REFORMULATION. If the branch label (R5) is BRANCH-EXCLUDED as well, no admissible m_WR (elementary gauge kinetic terms,
  Majorana ceiling) rescues it; if BRANCH-OPEN, only an m_WR below the spectral link does, which is Habit B unless a
  principle fixes m_WR. The FAIL covers both X-parity declarations and is scoped by Test BAU-L's own scope (minimal doublet
  content, c_M = 0, real vt: a complex vt is option 1's card V6-L, not read).
- **SCREEN labels** (set (b) decisive: no cone card and no F-L row has a strict pass, under either X-parity). SCREEN
  OVERLAP: spectra of the triplet content with P_F would be compatible; the cone itself has no strict T0 pass in its cards
  (doublet content X under <parity>), and the reading states that label (an empty set (a) does not mean that the cone has no
  T0 leptogenesis: the doublet content may be FINE-TUNED-ONLY, THEORY-LIMITED or SEARCH-LIMITED). SCREEN FAIL: not even the
  triplet content's spectra are compatible. A SCREEN candidate note names spectra of the triplet content, not of the cone.
  P_U stays INCONCLUSIVE.
- **MARGINAL.** The margin (m = 0.3, i.e. a factor ~2 in sigma: one-loop corrections, the t_K scheme, two-loop running,
  the matching convention) does not decide; the variants (R2, R8) are reported with it.
- **S-lin CONE-NECESSARY** (a consistency check; the label is fixed analytically). W_B cannot stabilise the linear (10,1,3)
  arena (the charge-bit tachyons are untwisted): the superselection route needs the cone. LINEAR-STABILISABLE would
  contradict the class-weighted lock (a code or arena error).
- **P_U SUPERSELECTED** (set (a) decisive, label B FULL or OVERLAP, the card holding; under the X-parity declaration(s)
  whose subset carries label B; excluded before the run, sec. 1.6 (iv)). P_U would hold without a source of J: W_B's
  centraliser supplies J_+ (proportional to B-L) and J_- is SU(2)_R gauge on the cone; the L/R residue remains a spontaneous
  P breaking. P_U REFORMULATION (set (a) decisive, label A FAIL, not SUPERSELECTED): Test U's verdict stands. P_U
  INCONCLUSIVE otherwise.

## 7. Scripts, outputs, budget

- SR/scripts/tss_common.py: pins, start-up, guards, the copied Hessian model and three-family model, the level-1 gauge forms,
  the Galerkin functional, the spectra and zeta machinery (two paths), the Bloch computation, the carrier checks, the scale
  chain, the links, the evaluation of an entry (L1, L2, fixed m_WR for label B) and the labels, the comparison-set loaders
  (strict predicate; count, sign, union and record checks; the X-parity tags), the synthetic Test BAU-L v4-format records
  of control LA (SYNTHETIC_tss_baul_format_run<N>.json), the Test BAU-L prefix check, the Wilson-line scan, S-lin and the
  P_U card.
- SR/scripts/tss_controls.py: C0, P1-P3, K1-K4, T2, T5, T6, R1-R4, LA, S2A and the S1 conditions T1, T3, T4 ->
  SR/results/tss_controls_runN_output.txt, tss_controls.json, tss_controls_runN.json (control LA also writes its synthetic
  records into SR/results/tss_synth_baul/runN/).
- SR/scripts/tss_run.py --run N --baul-run M: S2 (labels A and B for sets (a), (a[P]), (a[PZ]), (a'), (b), (b-full),
  (b-neg); primary and variants for (a) and (b)), R3-R5, R8, S-lin, the P_U card, labels, verdict line ->
  SR/results/tss_run_runN_output.txt, tss_run.json, tss_run_runN.json. (Development only: TSS_DRY=1 TSS_SYNTH=1,
  TSS_SYNTH_EMPTY_A=1 for the empty synthetic set (a), TSS_SYNTH_R8_FAIL=1 for the forced R8 table failure.)
- Budget (estimates, not rules; single process): controls about 2-3 min (dry: 82-86 s in runs 11-12; 167-253 s in runs
  13-14 with other sessions loading the CPU); the run about 2-4 min for the 167 spectra of sets (b), (b-full), (b-neg) and
  their variants plus set (a) of the four cone cards (about 16 ms per chain evaluation, six per spectrum of sets (a) and
  (b); dry synthetic runs 11-12: 15-17 s, runs 13-14 under load: 53-56 s, runs 15-16 under load: 44-45 s; dry controls
  runs 15-16: 225-226 s).

(Results follow below; nothing above this line was edited after the run.)

## Results (run 1, 30 September 2026)

### Verdict under the frozen rules

**Test S: MARGINAL (label A, the spectral link L1); label B FAIL (as fixed before the run, sec. 1.6 (iv)). Decisive set:
(a), Test BAU-L's cone cards (49 strict passes). S1 structural conditions PASS; S-lin CONE-NECESSARY; the P_U card holds;
P_U INCONCLUSIVE.** The full verdict line is printed below.

- The run: controls ALL PASS and S1 structural PASS (tss_controls run 1, started 23:07:06); tss_run run 1, 23:29:35, 27 s,
  after Test BAU-L's run 1 (record baul_run_run1.json, written under its pinned prefix 9d02702f...11fb). No code or text
  above the marker changed after the freeze (prefix sha256 837e4481...030d, frozen 23:06:45); no deviations.
- **Set (a):** Test BAU-L's strict passes, L-II 9, L-II-U 14, L-II-Y 7 (X-parity P, vt < 0: 31 entries with the F-L row) and
  L-II+ 18 (X-parity P o Z2^L, vt > 0), plus 1 card F-L row with strict_L; no duplicates; every per-job count equal to
  Test BAU-L's n_passing_strict. Test BAU-L: doublet content PASS under both X-parities.
- **Label A (L1, MS-bar-consistent matching, two loops):** sigma_p from 0.079 to 1.107 (median 0.153); no entry reaches
  sigma_hi = 2.04; 38 of 49 are at or below sigma_lo = 0.59, 11 lie between, and 5 have sigma_p >= 1. 26 entries are
  SINGLE-SCALE-CAPPED (at the MS-bar corner, 4.727e13 GeV), none is excluded, and 21 have r < 1. Cap-level sigma 0.079.
  Hence MARGINAL.
- **By X-parity:** P (31 entries, M_3 from 8.0e13 GeV): MARGINAL, sigma up to 1.107 (median 0.29). P o Z2^L (18 entries,
  M_3 >= 1.04e14 GeV): FAIL, sigma at most 0.40.
- **The entries nearest the threshold.** The five with sigma_p >= 1 (1.01-1.11) are all X-parity P, history H2, at the
  chart ceiling of Test BAU-L (vt = -2.52e-10 GeV, y_t^PS = 3.545), with M = (4e4-1e9, 3.0e12, 8.0e13-8.2e13) GeV,
  m_WR(L1) = 2.83e13-2.90e13 GeV, mu_* = 7.4e13-7.5e13 GeV and r = 0.63-0.64. The best H1 entry (L-II-U,
  M = (4.3e12, 5.3e13, 8.2e13) GeV, vt = -9.4e-11 GeV) has sigma_p = 0.88.
- **Label B** (the 28 entries with r >= 1, at m_WR = m_R, mu_* = 4.925e13 GeV): sigma at most 0.20: FAIL, within the bound
  of sec. 1.6 (iv).

### Recorded extras (no label depends on them unless stated)

| variant (set (a), label A) | sigma max | entries >= sigma_hi | label |
|---|---|---|---|
| primary (MS-bar matching, two loops, K_A7 = 8, t_K = 0.632944) | 1.107 | 0 | MARGINAL |
| tree matching (the brief's literal convention) | 0.932 | 0 | MARGINAL |
| K_A7 = 16 (the brief's value) | 2.073 | 1 | OVERLAP |
| L2, the Majorana ceiling (cone pairing) | 5.435 | 14 | OVERLAP |
| L2 (the brief's pairing) | 10.14 | 20 | OVERLAP |
| one-loop running | 1.872 | 0 | MARGINAL |
| t_K of scalar towers only | 1.111 | 0 | MARGINAL |
| S^1 (lambda_1 = 1/9, t_K = 0.827) | 0.649 | 0 | MARGINAL |
| S^5/Z3 (lambda_1 = 5) | 1.383 | 0 | MARGINAL |
| vev-shifted leptoquark towers (R8; x up to 0.375) | 1.112 | 0 | MARGINAL |

- Other sets (label A): set (b), the P_F screen (160 entries): MARGINAL (sigma at most 0.72); (b-full), all 167 recorded
  strict passes of Test BAU run 1 and BAU-S: OVERLAP; (b-neg), the 7 class-2 entries with vt < 0: OVERLAP (sigma up to 7.8);
  (a'), the 226 non-strict passes of card L-II: OVERLAP (sigma up to 34). Label B is FAIL on every set ((b-neg): EMPTY).
- The single-scale corner (m_WR = mu_* = 4.727e13 GeV): sigma 0.079 at M_eff = cap and 0.153 at the set's median M_eff
  (1.35e14 GeV). M_eff*(m_WR) (sigma = 1): 5.28e13 GeV at the corner, 7.6e14 GeV at m_WR = 2.5e12 GeV, rising as m_WR
  falls. The free-y_nu window: sigma >= 1 needs m_WR below 1.2e13-3.2e13 GeV, depending on the entry (uninformative alone).
- The elementary-gauge branch (sigma(L1) <= sigma <= sigma(L2) per spectrum): BRANCH-OPEN (14 entries reach sigma_hi at the
  Majorana ceiling L2, all X-parity P).
- S-lin: the linear (10,1,3) arena keeps 2 untwisted negative modes at D5 (spectrum [-2, -2, 0, 0, 0, 4] in units of c2),
  the cone's X lepton row none: CONE-NECESSARY. The P_U card: items (i)-(v) hold (carrier invariant dimension 2 on row 3,
  rank one, annihilator dimension 5; W_B's centraliser u(3) with centre J_+ to 2e-16; J_- anti-self-dual; the mirror half
  alike).

### Reading (sec. 6)

- **MARGINAL: the margin decides nothing.** For the lightest spectra that make the baryon asymmetry in the doublet content
  (M_3 = 8.0e13-8.2e13 GeV), the twisted Kaluza-Klein gap of L(3,1) in the W_B sector matches the D5 shape tachyon
  (sigma = 1.01-1.11) at the spectral link. For every heavier spectrum it falls short (sigma <= 0.93; <= 0.4 for
  M_3 >= 1e14 GeV). So D5 is neither shown to be stabilised by the holonomy sector nor excluded: it stays a declared hard constraint,
  and P_U stays INCONCLUSIVE (REFORMULATION would need label A FAIL).
- **Label B FAIL, as derived before the run.** At the W_R mass at which the leptogenesis was computed (m_R), no spectrum
  admissible under the cone link is stabilised. The entries nearest the threshold have r = 0.63: under the link their W_R
  mass is 2.9e13 GeV, below the m_R at which their asymmetry was computed.
- **Only a lower m_WR opens a window.** The OVERLAP variants are exactly those that lower m_WR: the Majorana-ceiling end of
  the elementary-gauge branch (L2) and the brief's mixed normalisation (K_A7 = 16). Moving along the branch needs an
  elementary gauge kinetic term of the right size (Habit B, unless a principle fixes m_WR), and every spectrum there would
  need its leptogenesis recomputed at that W_R mass (Test S-nu).
- **The X-parity split.** The near-threshold entries all belong to the X-parity P declaration (vt < 0), and all sit at
  Test BAU-L's chart ceiling (y_t^PS = 3.5, an indicative Landau pole below Lambda). The P o Z2^L passes (M_3 >= 1e14 GeV)
  are not stabilised (sigma <= 0.4).
- **The consistency checks came out as fixed analytically:** S-lin CONE-NECESSARY (W_B cannot lift the linear arena's
  charge-bit tachyons) and the P_U card holding.
- The input accounting of sec. 6 is unchanged, including a bulk finite triple for the X sector.

### Verdict line and run record

```
Test S: MARGINAL (label A, L1) ; label B (r >= 1 at m_WR = m_R) FAIL [set (a), 49 strict passes (L-II 9, L-II-U 14, L-II-Y 7, L-II+ 18, F-L 1, duplicates 0), sigma min 0.07923 median 0.1532 max 1.107, cap-level 0.07921, capped 26, excluded 0, r < 1 21 ; label B subset 28] ; X-parity P: label A MARGINAL, label B FAIL (n 31, label B subset 12) ; X-parity P o Z2^L: label A FAIL, label B FAIL (n 18, label B subset 16) ; Test BAU-L doublet content PASS under both ; L-II (with L-II-U and L-II-Y) PASS [H1 PASS, H2 PASS] ; L-II+ PASS [H1 PASS, H2 PASS] ; S1 structural PASS ; S-lin CONE-NECESSARY ; P_U INCONCLUSIVE ; recorded: other set MARGINAL (label B FAIL) ; (a') OVERLAP ; (b-full) OVERLAP ; (b-neg) OVERLAP ; tree matching MARGINAL ; K=16 OVERLAP ; L2 OVERLAP ; one-loop MARGINAL ; t_K scalar MARGINAL ; S^1 MARGINAL ; S^5/Z3 MARGINAL ; vev-shifted towers MARGINAL ; branch BRANCH-OPEN ; corner sigma (cap) 0.07921 (median) 0.1532
```

- Frozen prefix sha256 dcc2a728550243b07841246c53ef789eca727adfbaea9d8612c15aad2f766d71; scripts tss_common.py 7c25c01d...,
  tss_controls.py 042e092f..., tss_run.py 5a11450e....
- Logs and records: SR/results/tss_controls_run1_output.txt, tss_controls_run1.json; tss_run_run1_output.txt,
  tss_run_run1.json (= tss_run.json). Run elapsed 27 s.

### Controls (run 1)

| control | result |
|---|---|
| C0 | pins, runtime, prefix and the Test BAU-L prefix (recomputed from its protocol file): PASS |
| P1 | chat4 = 1/2: gamma-trace identity; Bloch kinetic/quartic ratio 1.00000006 and 0.99999952; physical-units Hessian: PASS |
| P2 | K_A7 = 8.000000000000 at g_R = g_spec (3 draws); alpha~ normalisation; DELTA_MS = 3/(12 pi); to_lr on synthetic couplings: PASS |
| P3 | zeta data by two paths; full-S^3 control; t_K = 0.632944031532 and the variants: PASS |
| K1-K4 | the Hessian record's traces, seed spectra, shape eigenvalues and gauge invariance: PASS |
| T2, T5, T6 | three-family identity; L(3,1) spectra per character; W_B bookkeeping: PASS |
| R1-R4 | RGE coefficients; mu_c = 4.518e13 GeV (two loops); the LOW-mR crossings; g_2(mu_c): PASS |
| LA | the set-(a) loader on synthetic and frozen-code records, including the refusals: PASS |
| S2A | the decisive-stage arithmetic (MS-bar offsets, links, capping, labels, label B): PASS |
| T1, T3, T4 | S1 structural conditions (twisted block, level-1 gauge sector, Galerkin at sigma_hi): PASS |

### Priors against outcomes

| item | prior | outcome |
|---|---|---|
| set (a) non-empty | 90 % | yes (49 entries) |
| label A if set (a) decides: OVERLAP / MARGINAL / FAIL / FULL | 35 / 35 / 30 / 0 % | **MARGINAL** |
| label B FAIL or EMPTY | 100 % (derived) | FAIL |
| "candidate spectra for Test S-nu" printed | 34 % | no (label A is not OVERLAP) |
| P_U: INCONCLUSIVE / REFORMULATION / SUPERSELECTED | 73 / 27 / 0 % | **INCONCLUSIVE** |
| S1 structural PASS / S-lin CONE-NECESSARY / card holds | 97 / 97 / 95 % | yes / yes / yes |
| branch label BRANCH-OPEN | 80 % | yes |
