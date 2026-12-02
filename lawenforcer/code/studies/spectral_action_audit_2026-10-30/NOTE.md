# The spectral action across the record: an audit (30 Oct 2026)

*Status: six independent audits and two adversarial verification passes, all with scripts and controls
(`working/`). The corrections of §4 were applied on 30–31 Oct at the author's request ("we can record and
correct") and checked by two referees; §4 says how, and §7 holds the errata for the documents that stay
unchanged. Committed b96fe2c (31 Oct).*

The author's request (30 Oct): "audit everything related to the spectral action. it's possible we made a
mistake somewhere. we've used it in many places so check thoroughly."

## 0. Result

**No error found changes a conclusion, a verdict or a grade.** In particular:

- **The main negative result holds.** With a positive cutoff, the spectral action prefers the spread
  Majorana condensate; preferring the SM's rank-one condensate needs a gauge ghost below about 2 m_R
  (`prop:schur`, `thm:lock`). Auditor L re-derived both from scratch.
  - The quadratic gauge form factor was derived two ways (proper-time form factors, and second-order
    spectral perturbation theory with no heat kernel). It equals π_f to 1e-13 for four cutoffs,
    sign-changing and power-law ones included.
  - The lock's weight μ is non-negative in 1,200 comparisons over five cutoff classes. All 365
    rank-one-preferred cases have π_f < 0 on (0, 4M]. There are no counterexamples.
  - Minimising over all configurations, not only at equal norm, gives a stronger statement: at φ = 0, rank
    one is never the unique minimiser for any cutoff.
- **The foundations reproduce the literature.** Auditor F rebuilt the finite triple two ways and checked
  each item against Chamseddine–Connes–Marcolli (CCM, hep-th/0610241) and Chamseddine–Connes–van
  Suijlekom (CCvS, 1304.8050, 1507.08161), equation by equation:
  - the correlated fluctuation image (rank 20 for the special seed, 40 for the general);
  - the a₄ traces and C = 12;
  - every boundary relation;
  - the four cone shapes;
  - the exact flat-space density.
- **The predictions reproduce.** Auditor P checked the RG engines against an independent three-loop
  benchmark, which reproduces Buttazzo et al. 1307.3536 at the Planck scale to 1e-4. Every headline
  number reproduces end to end from its stated boundary conditions.
- **The Lorentzian repair changes nothing the spectral action sees.** The 26 Sep repair leaves
  D_F†D_F = D_E² unchanged, and every later spectral-action computation used the Hermitian Euclidean
  operator (auditor K, from the scripts' code).
- **The one-loop vacuum tests are normalised correctly.** Every one uses the correct spectral kinetic
  coefficient, 2c₄, and counts families consistently (auditor Ua).

**What the audit did find**, each confirmed by a verifier:
- seven local errors. Two reach the papers: the top-mass read-out (Test A 181.7 → 181.3 GeV and four
  more, printed in the restatement, Reading A and the record split) and Reading A's "strictly decreasing"
  wording. The other five sit in the 28 Sep declared-input file and three frozen phase I–II papers;
- a few gaps of scope;
- drift, where papers and notes state a result more broadly than its proof;
- several conventions that are undeclared or used inconsistently.

## 1. Method

- **Brief.** `working/BRIEF.txt` sets out the goal, the rules, a severity scale (ERROR-RESULT,
  ERROR-LOCAL, GAP, DRIFT, CONVENTION, OK) and claim lists for six clusters.
  - Wave 1: F, the triple, the expansion and the boundary relations; L, the vacuum-selection theorems;
    P, the predictions run from spectral boundary data.
  - Wave 2: K, the Lorentzian and Krein forms; Ua, later uses in the notes and the one-loop vacuum tests;
    Ub, the papers, phase I–II and the summaries.
- **Rules.** Each auditor re-derived its claims, with its own scripts and against the literature, before
  reading the record's checks or earlier audits. Every numerical check has a control that fails. The
  record was read-only throughout.
- **Verification.** Two verifiers tried to refute each finding, and each "nothing changes" claim:
  - V1 took the wave-1 and K findings;
  - V2 took Ub's and Ua's.
- **Files.** `working/WAVE1_FINDINGS.txt` is the orchestrator's running list, passed to the wave-2 sweeps
  so they could trace each finding through the record.
- **One error in the brief.** Its pointer to Dang–Wrochna, arXiv:2004.00632, is wrong (that is an
  astrophysics paper). The record's citation, arXiv:2012.00712, is correct (V2 item 6).

## 2. What holds

- **F, foundations.**
  - The triple is built two ways: the restatement's explicit model, and Reading A's Clifford model with J₊
    solved from its equations. KO-dimension 6, order zero, and the equalizer dimensions 40/24/13/24 all hold.
  - The a₄ integrand, checked with explicit gamma matrices: kinetic and quartic coefficients are both
    c₄ = f₀/8π². C = 12, four per family per PS factor.
  - Tr D², Tr D⁴, c₂, c₄ and the J doubling are consistent with CCM eqs. (3.41), (3.44), (4.10).
  - Every boundary relation was re-derived symbolically for N_f families and matches CCM eqs. (4.12),
    (5.6), (5.26), (5.42) and the record's loop coefficients.
  - The density agrees with direct 4D quadrature for five cutoffs.
  - The four cone shapes hold. The model matches CCvS 1507.08161 eqs. (27), (29), (37). The Krein
    identities hold. C_R = −(27/16)·1.
- **L, the vacuum-selection theorems.**
  - Schur convexity and the lock, as in §0.
  - The ghost sits in the vacuum's own unbroken gauge sector: at φ = 0, gluons and SU(2)_L see only massless
    fermions.
  - With the bidoublet on, V ≥ 32 min F, and an SM-like vacuum lies strictly above that bound when
    f(0) > 0.
  - The partner-slope lemma, the physical-hierarchy Hessian formula, NAS Fact 1 and the core of the
    indefinite-trace lemma reproduce.
- **P, predictions.**
  - The record's SM RGEs agree with an independent code to 1e-15, and the Pati–Salam betas match hand
    derivations.
  - Headline numbers rerun end to end: Test A 181.740, Test M 173.5277, finite-Higgs hybrid 186.20,
    m_R = 4.5180e13 GeV, C.1 176.85, LR.3 182.190, T4.C 174.0194.
  - The tests' boundary conditions are the record's and agree with CCM: Y₂ = 4g², λ = 4g²b/a²,
    λ_hs = 2y_ν², λ_s = 8g², f = 2g.
  - CCvS 1507.08161 publishes only unification scales (Λ ≈ 2.5e15, m_R = 4.25e13); these reproduce as
    2.41e15 and 4.23e13. The 16 Sep top and Higgs values reproduce, and so does CCM's y_t(M_Z).
- **K, the Lorentzian and Krein forms.**
  - Job 1's shells (56 real, 8 imaginary, 0 complex) and their stated cause.
  - The eight-datum table: only (J₋, γ_F) passes. (χ₊J₊, γ_F) also passes, but it is the same datum under
    a unitary that commutes with the algebra and γ_F, so the repair is unique up to equivalence.
  - With fluctuations, γ_F·(D_F fluctuated with J₋) equals D_E fluctuated with J₊.
  - The Pfaffian normalisation chain gives exactly the six boundary values in `pt_engine.py`.
- **Ua, later uses.**
  - All 36 rank-one orientation tilt entries reproduce, as do the bidoublet note's 3.0% and 6.1% of b,
    the vector spectra and σ = w²/2. Had a test used the K-normalised masses (§3, F-2), the magnitudes
    would roughly have tripled.
  - The two η's (the single-trace η = −4α and TARGET.md's U(8)-breaking coefficient) are never confused.
  - No route was closed solely by a spectral-action result that does not apply to it.

## 3. Findings after verification

Grades are the verifiers' (V1, V2). "Survives" means the verifier re-derived the consequence.

**ERROR-LOCAL**

- **P-1, the top-mass read-out.** `SR/scripts/pt_engine.py` l.613–619 reads y_t at the fixed scale
  μ = 172.57 GeV, then inverts Buttazzo et al.'s fit, which is defined at μ = M_t. Protocol-consistent
  values, with n* refitted to M_h = 125.20 GeV:

  | test | old (GeV) | consistent (GeV) |
  |---|---|---|
  | Test A | 181.7 | 181.3 |
  | C.1 | 176.9 | 176.7 |
  | finite-Higgs hybrid | 186.2 | ≈ 185.6 |
  | LR.3 | 182.2 | ≈ 181.8 |
  | J.4 | 182.1 | ≈ 181.7 |

  - Test M, T4.C, T4.P and Test Q are self-consistent by construction, so they are unaffected. Test M
    keeps PASS-SHARP (0.958 ≤ 1.301 GeV; Δ_th = 0.721 ≤ 1).
  - Every verdict survives; Test A misses by about 8.8 GeV against a 1.14 GeV allowance.
  - The record's own `results/pt_AC_report.txt` l.102–103 flags the read-out, and the record carries the
    consistent A and C.1 values as non-verdict extras (X_sc). The papers print the fixed-scale digits.
  - RS l.2561's 176.9 is also a rounding slip: the frozen run's 176.848 rounds to 176.8.
  - The hybrid, LR.3 and J.4 refits are linear estimates from the record's own n-scans; A and C.1 are the
    record's exact X_sc refits.
- **F-1, "strictly decreasing".** Reading A says the exact flat-space action is "strictly decreasing
  whenever D_F ≠ 0", has "no nonzero stationary point", and that "no cutoff function supports a finite
  tree vacuum". None of these carries "for f ≥ 0, below the cutoff".
  - For a compactly supported cutoff, including the sharp one, the density is flat beyond the support:
    degenerate minima.
  - Where f ≥ 0 is dropped entirely, the statement is false for sign-changing cutoffs even below the cutoff.
  - The restatement, the lock paper and the record split are already right, and every use is for f ≥ 0.
- **Ua-1, the 28 Sep declared-input file.** It states Σ(M_Ni/M_WR)² = 16 at Λ; the spectral
  single-carrier value is 8. The 16 pairs the doublet W_R convention with the triplet Majorana
  normalisation.
  - The value is unscored. Test S corrected it on 30 Sep, with no pointer back, and one more uncorrected
    copy sits in the outside-dynamics notes.
  - Test A used M_N = 4 M_WR only in its V3 variant and its neutrino-mass output. Rerun with √8: M_t is
    unchanged (181.740), the V3 shift goes from −0.220 to −0.187, and m_ν3^min from 0.0707 to 0.101 eV.
    Test A stays DEAD.
- **U3-a, the frozen note A2.** It sets 1/(16πG) = N_F f₂Λ²/(12π²). That is CCM's 1/κ₀² (their eq. 4.12),
  twice the correct 1/(2κ₀²) (eqs. 3.41, 5.35); V2 confirmed it with an independent S³ × ℝ
  Dirac-spectrum check.
  - Corrected: F₂/F₀ = 2.36e6, and m_A = 1.14e18 GeV instead of 8.09e17.
  - The exclusion survives and strengthens, by 0.15 orders.
- **U3-d, the frozen paper H.** Its lock y_t = g√(2/3) is in a real-field normalisation, 1/√2 of CCM's
  2g/√3, and it is compared with Standard-Model-convention anchors.
  - The consistent mismatch is n = 0.524 (91%), not 0.741 (35%).
  - Its lock quartic 2g²/3 is in the same normalisation: 8g²/3 in the gate-400 chain. So the lock branch
    misses by −0.43, not −0.10, and its claim of a "0%" convention effect is false.
  - The conclusions survive and strengthen.
- **U3-b and U3-c, the frozen paper D.** Its F₂ = 2∫u f (l.340) is the wrong moment for Tr f(D²/Λ²); it
  should be ∫f, though no number moves. Its Scheme-A vacuum statements (`cor:anti`, `thm:loop`,
  `thm:joint`, `thm:verdict`) are minima of the a₂/a₄ truncation at the cutoff. That is the class of
  verdict the 22 Sep audit withdrew from Reading A.
  - The no-go survives.
  - No current paper, START_HERE entry or context pack cites D, A2 or H for these results; PAPERS.md has
    index rows only.

**GAP (all minor)**

- **L-2, the bidoublet.** `prop:schur` and `thm:lock` are results at φ = 0, and the restatement says so.
  - With the bidoublet on, a positive cutoff can prefer rank one: −1.31e-2 at |φ| = 0.3 m_R, reproduced
    independently. The effect scales as (|φ|/m_R)², with a fitted power of 1.998, so it is negligible at
    the physical hierarchy.
  - The record covers φ ≠ 0 only locally (the partner slope, the Hessian). No note applies the lock at
    φ ≠ 0, but several headlines drop the qualifier (DRIFT below).
- **L-1, sector-dependent cutoffs.** In the indefinite-trace lemma (§2(d), route B2 of §3.1), thm:lock
  forces only the symmetric-phase SU(2)_R form factor negative. The unbroken sector can stay healthy if
  π_L ≥ 4|π_R|.
  - Only the cone is affected, and strict K2 excludes it. *31 Oct (Test PSC, `../untested_corners_2026-10-31/NOTE.md` §3, refereed): a ghost or tachyon does result at the vacuum. None of 1396 kept route-B2 pairs is healthy at D5 (the 56 partners of the linear arena by the partner lock, which the record-turn referee also found to hold for the cone's six colour-triplet partners, `../untested_corners_2026-10-31/working/referee_record_2026-10-31.txt` §1.1; W_R in every pair), though the unbroken sector can stay healthy.*
  - The natural (7,7) weights are covered; that claim was not re-derived.
- **L-3, families.** The theorem needs a rank-one top spectrum. It holds family by family, but the weak
  sense of "prefers" does not carry over to three families.
- **L-5, Lemma W.** The form-factor half of Lemma W (π_L = iπ_f) was never checked numerically. Auditor L
  verified it by hand.

**DRIFT**

- **L-6.** Reading A's thm:lock calls π_f the gauge form factor "for any cutoff"; it is proved for
  admissible cutoffs. Reading A only; the lock paper is fixed.
- **L-8.** RS l.2151–2153 cites prop:notree without f ≥ 0. A sign-changing admissible f has a radial
  stationary point (m* = 0.446).
- **L-9.** "All forty random cutoffs sign-changing": a replay of the draws gives 34 of 40. Sixteen prefer
  rank one, all of them sign-changing.
- **The Lorentzian lock class.** It is stated without the condition φ(0) = φ′(0) = 0 in three places:
  RS `rem:lockscope` (iii), Reading A, and the conclusions of the lock rerun's RESULTS file. The lock
  paper's version is the right one; RS (iii) is less precise, not false. Outside that condition the
  density diverges, and the equal-norm comparison sees g only on [0, M].
- **U2-d, stale extension lines.** Reading A says the lock is not extended to curved or Wilson-line
  backgrounds. Those lines were edited on 26–28 Sep, after Test B (24 Sep) and T1 (25 Sep), without
  recording either.
- **Headlines drop "φ = 0" (and "one family").** In Reading A's and the lock paper's abstracts,
  introductions, scope paragraphs and conclusions. The restatement's abstract has the same drop; its
  submission copy has it fixed.
- **Notes that state the lock or Schur convexity more broadly than proved** (Ua; V2 confirmed all ten):
  - OPTIONS.md: "η cannot cross zero ... at any order" (flagged by the 28 Oct audit, never applied);
    "a theorem on every background"; "any positive trace on Y prefers the spread" (flat space only: a
    positive non-monotone cutoff on a circle at LΛ = 2–4 breaks convexity);
  - the same "any order" line in the options survey's A report;
  - the diagnosis, the outside-dynamics screens and the topology–cosmology scoping cite the class-weighted
    and curved extensions without "completely monotone";
  - the brainstorm, the blueprint and the Austermann review state the lock for every configuration;
  - the σ₂ RESULTS file claims Schur convexity for "every single-trace functional".

**CONVENTION**

- **F-2, kinetic normalisation.** The "canonically normalised" masses in Reading A and the lock paper are
  in K-units: K = ½Tr(D_μD)², declared at Reading A sec3b l.92 and l.105–107. The spectral kinetic term is
  2c₄K, so the physical mass² is the printed value divided by 2c₄.
  - The factor is the same for every scalar sector; it is opposite for vectors and absent for fermions.
  - The convention is undeclared in Reading A sec7, the lock paper's vacuum section, RS `rem:local` and
    the summaries.
  - Reading A's supertrace 209 + 99 − 2 mixes K-unit scalar and vector masses with physical fermion masses.
  - Signs, the zero, the crossover m(e_R)² + m(u_R)² = c₂/2c₄ and the count of six all survive.
  - No verdict uses a K-unit magnitude, and Test S, the one magnitude comparison, converts correctly.
- **F-3, family counting.** λ = 8g²ρ, y_M² = 8g², y² = g²/2 and λ_H = g²/2 are three-family values with
  one dominant family; one-family traces give exactly a third. The record states this (V1 refuted the
  "missing qualifier" half), and every use is consistent with it.
- **F-4.** y² = g²/2 is the quaternionic-bidoublet value; the complex-bidoublet value is
  y_t² = 4g²/(3 + n). The tests use a free n, as protocol v2 says.
- **P-3, the scale of n.** The Dirac-structure parameter n is defined at Λ (Tests A, C1, the hybrid), at
  m_R (P, Q, M and the map) or at k_tr (T3B). It is not RG-invariant: in Test A, 1.979 at Λ is 1.902 at
  m_R. T3B l.77 and the n/n_k notation flag the running only in part.
- **P-4, the pole proxy.** Reading A sec7 quotes 186, 176 and 173.537 GeV from a leading-QCD pole proxy
  that reads 1.0–1.8 GeV below the NNLO pole mass with the couplings read at μ = M_t (1.8–2.0 GeV against the
  engine's fixed-scale read-out). The text does not say so.
- **P-5.** "Λ" means M_U in some tests, 1/a in the hybrid and a free cutoff in the canonical-Higgs control
  (declared locally).
- **P-6 and Ua-8, the Majorana stand-in.** The Majorana coupling is a singlet stand-in (declared). The
  vacuum tests take w = M_N from Test M's ratio, M_N/M_WR = 3.34, where their own model gives √8.
  - At the consistent point the total is 0.095–0.104 b, against the reference 0.089–0.097 b.
  - One band edge, the end-to-end test's NLL edge, moves from about 1.063 down to about 1.057, away from
    κ_ref = 1.07 (an interpolation, not a rerun). No verdict changes.
- **K-1.** The repaired operator squares to minus the Euclidean one, D_F² = −D_E², and RS l.1610–1612
  states this. The repair file's item R-A4 counts "the Euclidean sign of the a₄ cross term" as a gain but
  compares only Tr D⁴. Nothing evaluates Tr f(D_F²).
- **K-2, "removes the doubling".** Reading A says the Majorana–Weyl restriction removes the doubling. That
  is imprecise: CCM eq. (1.4) and Connes 2006 already remove it with the Pfaffian of the same J-bilinear.
  The sentence is defensible only for Barrett's sesquilinear form. No number depends on it.
- **Smaller items.**
  - RS uses c₂ with four meanings.
  - "The lock" names three different objects.
  - test_s_nu's SCOPING l.12 writes "−2c₂ = −2M_eff²", merging K-units and physical values; Test S itself
    is right.
  - One blueprint sentence carries two η readings (TARGET.md l.83–85, C_screens l.110–111).
  - In the one-loop tests, b is both the kinetic and the quartic coefficient.
  - The 28 Sep declared-input file has a stale `prop:doublet` citation.
  - P4_referee.md calls the cutoff F, while the restatement calls the cutoff f and the density F.
  - lem:formfactor's positivity wording assumes Hermitian field strengths.

**Refuted by the verifiers**

- **L-4.** The Lorentzian Job 2 script's "Takagi values" construction is notation only: (1, r², r, r) is a
  genuine cone m-vector.
- **L-7, at RS l.246–251.** That sentence carries both "for completely monotone cutoffs" and "class by
  class". The note lines listed under DRIFT stand.
- **P's "not flagged"** (P-1, P-3). The record's own report flags the read-out, and T3B flags n's running
  in part.

## 4. Corrections (applied 30–31 Oct)

**How they were applied.** The scripts are in `working/apply/`; each edit must match exactly once. Two referees then
read the result (`working/referee_papers.txt`: 4 MUST, 6 SHOULD, 13 MINOR; `working/referee_record.txt`: 3 MUST,
9 SHOULD, 10 MINOR), and their fixes are applied as described below. No referee item changes a verdict.

- **The restatement and its submission copy.** `apply_rs.py` (17 edits in RS, 16 in RSsub, which already had the
  abstract's φ = 0), then `apply_rs_round2.py` (9 more in each, the paper referee's R1, R6, R7, R11–R13, R19, R20).
  Besides the proposals below they cover two more copies Ub found, RS l.134–136 (L-7) and RS l.1691 (L-6), and add
  the read-out scale to the protocol sentence at l.2546–2547 and a note to App. B's rows A12 and A17. The Test A
  paragraph now gives n = 1.97, the self-consistent fit. RS builds clean at 42 pp (was 41), RSsub at 41 pp.
  - Not changed: the proof pointer at RS l.1663 (RS_REPOINT_PLAN #29, which the author has not applied). RS's own
    `prop:notree` carries the qualifiers, and Reading A's proof covers it.
- **Reading A: not edited.** The archive plan keeps the committed Reading A unchanged (55b63e4; `ARCHIVE_PLAN.txt`
  D3), and `split.py` reads it as the source of the three split papers. Its corrections are the erratum in §7.1; the
  split papers carry them wherever they hold Reading A's text.
- **The lock, the record and fg** go through the split pipeline (`SPLIT.md` §13): dated blocks in
  `tools/cleanup_{lock,record,fg}.py` (11, 10 and 2 edits) and seven edits to the lock's new text
  (`apply_lock_new_text.py`, revised for the referee's R4 and R7). split.py, abstracts.py, build.py and freeze.py
  were rerun: fg 29 pp, the lock 22 pp (was 21), the record 39 pp, no undefined references, warnings or overfull
  boxes, every freeze check passing. The lock's abstract stays under arXiv's limit (1,915 characters) with two short
  forms, "(bidoublet off)" and "that vacuum"; it still omits "one family" (the referee's optional R18, declined for
  length).
- **Summaries**: START_HERE, PAPERS.md, context/spectral_route.md, context/current_state.md, SR/README.md and
  restatement_paper/README.md (`apply_summaries.py`). Edits inside START_HERE's block "The record to 27 September"
  carry "30 Oct audit".
- **Frozen RESULTS and dated 22 Sep files** (`apply_results_errata.py`): eleven errata appended at the end of each
  file. The script checks that the old bytes are a prefix of the new and that no marker string changed; where a
  script hashes the prefix (Tests A–C, DIP), the erratum states the hash and the script confirms it.
  - RESULTS_2026-09-27_physical_hierarchy_hessian.md takes no append: Test S pins its full sha256
    (`scripts/tss_common.py` l.155), so its erratum is §7.2.
  - The optional RESULTS_2026-09-26_lorentzian_spectral_action.md l.173 needs none: L-4 was refuted.
- **Notes** (`apply_notes.py`): 26 dated notes in 17 files, appended to the cited line or placed within it, so that
  the line numbers other notes cite stay valid. None of these files is hash-pinned. The optional rank-one-orientation
  pointer was not added.
  - `notes/declared_predictions_2026-09-28/protocol_v2.txt` and `protocol_v3.txt` are not edited: v3 is a byte copy of
    the DIP RESULTS file's frozen prefix, made from v2 by `orch_make_v3.py`. The DIP erratum covers their four lines.
  - Notes that quote the frozen runs' digits, and the superseded copies Ua and V2 list (the referee's R20), are left
    as historical quotes; the RESULTS errata are their pointers.
- **Frozen phase I–II papers**: errata in §7.3. The .tex files, scripts 425, 419 and 421, the gates and the canon
  ledger are hash-pinned (the canon is frozen at 9 Sep) and stay unchanged.
- **`pt_engine.py`: unchanged.** Changing the read-out would change every rerun of the frozen tests that use it; the
  RESULTS errata document it.

**The proposal as written.** Line numbers are as of 30 Oct, before the corrections. RS = `restatement_paper/restatement.tex`; RSsub = its submission copy;
RA = `spectral_route_2026-09/paper_reading_A/`; LK, RC = the lock and record splits in
`paper_reading_A_split_2026-10-22/`, with frozen copies LK*, RC* in `frozen/`. A correction to RS must
also go to RSsub, and one to LK or RC must also go to its frozen copy (`tools/freeze.py`). Files with
frozen prefixes (RESULTS_*) and frozen papers take dated notes or errata, never edits.
`working/Ub/Ub_report.txt` (claim Ub6) lists every copy, archival ones included; the archival copies
need no correction.

**Live papers**

- **The digits (P-1).**
  - RS l.2552/RSsub l.2490: 181.7 → 181.3.
  - RS l.2561/RSsub l.2499: 176.9 → 176.7.
  - RS l.2564/RSsub l.2502: 186.2 → 185.6.
  - RA appA_numerics.tex l.907–913: 181.7402, and "186.20 GeV, a miss of 13.6" → ≈185.6, ≈13.0.
  - RA sec8_status.tex l.208.
  - RC appA_numerics.tex l.308–315 and status.tex l.236, with RC*.
- **The kinetic convention (F-2).** State it, and that physical mass² = value/2c₄:
  - RS l.2163–2172 (rem:local)/RSsub l.2094–2102;
  - RA sec7_spectral.tex l.312–322;
  - LK vacuum.tex l.132–143, with LK*.
  - Separately, fix the mixed-units supertrace in RA sec3b_correlated.tex l.124 and l.271–279, and in
    appA l.323–330.
- **The cutoff hypothesis.**
  - F-1: RA sec3b l.178, l.189–191, l.198–199; sec8 l.50–52; sec1 l.156–158; main.tex l.111–113.
  - L-8: RS l.2151–2153/RSsub l.2083–2084 (add "for f ≥ 0, below the cutoff").
  - The proof pointer at RS l.1663/RSsub l.1590 still cites Reading A's faulty proposition. Re-pointing it
    to the lock paper's Prop. 3.3 is planned (RS_REPOINT_PLAN #29) but not applied.
- **φ = 0 (L-2).**
  - LK ABSTRACT_arxiv.txt; intro.tex l.24–28, l.40–41; vacuum.tex l.427–431; conclusion.tex l.5–8,
    l.12–13.
  - RA main.tex l.124–130; sec1 l.164–169; sec7 l.635–640; sec8 l.84–90, l.129–133; sec9 l.167–169.
  - RS l.1787–1789 (mild).
- **Smaller paper fixes.**
  - RA sec7 l.612–621 (L-6); l.673–674 and appA l.464 (34 of 40); l.685–691 and sec8 l.455–457 (stale
    extension lines); l.695 (the Lorentzian condition); l.58–61, l.76–79, l.149 (the proxy's bias).
  - RS l.1812–1813/RSsub (the Lorentzian condition); RS l.1847–1860/RSsub l.1774–1787 (the meanings of c₂).
  - RA sec6_dirac.tex l.81 and sec4_lorentzian.tex l.508–510 (the doubling sentence).

**Summaries**

- START_HERE:
  - l.1501–1502, l.1604, l.1606, l.1701 (digits);
  - l.1250–1253, l.1773–1774, l.2249 (shape-mass convention);
  - l.774 and l.1153 (L-6);
  - l.1162 (34 of 40).
- PAPERS.md l.90 and l.219–220.
- context/spectral_route.md l.76 and l.92.
- SR/README.md l.12–15.

**Frozen RESULTS and dated files** (a dated note below the marker)

- The digits:
  - RESULTS_2026-09-24_predictive_tests.md l.354, l.357, with an optional note on Test A's M_N;
  - RESULTS_2026-09-27_finite_higgs_hybrid.md l.137, l.235;
  - RESULTS_2026-09-24_adjoint_parity_tests.md l.719, l.726, l.765–766.
- The kinetic convention: RESULTS_2026-09-27_physical_hierarchy_hessian.md l.45.
- The "strictly decreasing" wording:
  - RESULTS_2026-09-22_independent_audit.md l.24–25, l.35–36;
  - AUDIT_2026-09-22_independent.md l.22;
  - MANUSCRIPT_UPDATE_2026-09-22.md l.27.
- The Lorentzian condition: RESULTS_2026-09-26_lorentzian_lock_rerun.md l.138–139, l.205–206.
- The heavy-neutrino ratio:
  - RESULTS_2026-09-28_declared_input_predictions.md l.582–586, l.685–687;
  - notes/declared_predictions_2026-09-28/: inventory.txt l.270–272, l.667; design.txt l.409, l.473;
    protocol_v2.txt l.565, l.667; protocol_v3.txt l.584, l.686.
- Schur convexity: RESULTS_2026-09-27_sigma2_gauss_lead.md l.30–31.
- Optional (harmless conventions):
  - RESULTS_2026-09-22_cone_sigma_model.md l.13;
  - RESULTS_2026-09-26_lorentzian_spectral_action.md l.173;
  - RESULTS_2026-09-26_reading_A_lorentzian_repair.md l.444.

**Notes**

- notes/indefinite_trace_lemma_2026-10-28/NOTE.md l.70, l.343 (L-1).
- notes/missing_ingredients_2026-09-22/SYNTHESIS.md l.27–28 (34 of 40).
- notes/dynamics_options_2026-10-13/: OPTIONS.md l.60–61, l.85–86, l.147; working/A_spectral_action.txt
  l.87–88.
- notes/dynamics_diagnosis_2026-09-25/DIAGNOSIS.md l.100–104, l.167.
- notes/brainstorm_dynamics_2026-09-28/BRAINSTORM.md l.27–28.
- notes/dynamics_blueprint_2026-10/NOTE.md l.1251–1252.
- The Austermann review, l.54.
- notes/outside_dynamics_2026-09-30/: S2 l.22–23, l.48–50, l.82–84; S5 l.69.
- notes/topology_cosmology_2026-09-29/SCOPING.md l.457.
- notes/test_s_nu_2026-10-13/SCOPING.md l.12.
- Optional pointers: notes/vacuum_e2e_2026-10/NOTE.md l.108–110; notes/rankone_orientation_2026-10/
  NOTE.md l.135–137 (the three-family test resolves its family caveat).

**Frozen phase I–II papers** (dated errata)

- **A2** (`spectral_algebra_paper/y14_activation_f2_note.tex`):
  - the note: l.67–70, l.166 (12π² → 24π²), l.175–177, l.186, l.191–198;
  - `scripts/425_activation_f2_gravity_lock.py` l.134, l.147;
  - `gates/400-499/ACTIVATION_F2_GATE_v94.md` l.17, l.56–58;
  - `canon/PREDICTIONS_LEDGER_v94.md` l.555.
- **H** (`y14_h15_threshold_note.tex`):
  - the note: l.68–76, l.178–180, l.199–222, l.269–279, l.301–306;
  - scripts 419 (l.378, l.413) and 421 (B1/B2);
  - the ledger, l.507;
  - `gates/400-499/H15_PORTAL_CLOSURE_GATE_v94.md` l.62.
- **D** (`y14_dynamical_spectral_action.tex`):
  - l.340 and App. A l.612–613 (the moment);
  - l.389–394, l.467–476, l.501–516, l.531–534 (add the truncation caveat).
- No error was found carried into C, AP or FM. AP and FM are the deposited papers.

**Scripts (optional)**

- `pt_engine.py` l.613–619: read the couplings at μ = M_t, iterating, as `invert_pole`'s docstring (l.87) requires.
  The docstring at l.609 ("at mu = M_t input") describes the fixed-scale read-out.

## 5. What was not checked

- **F:**
  - the general seed at N_f = 3;
  - Reading A's span dimensions 24/128/72/80;
  - the full correlated-vacuum spectrum (only the −2c₂ shape directions were re-derived);
  - the a₂/a₄ curvature terms, which RS and Reading A do not state;
  - line-by-line reading of `krein_sector.py`, `a6_curvature_splitting.py` and `psl_model.py`.
- **P:**
  - the V7 and V3 code paths;
  - T2, T3B and T4's improved matching;
  - the (k_tr, n) map grid;
  - Tests LD and M-Sigma (boundary conditions read, not rerun);
  - line-by-line reading of `pbm_common.py` and `coupled_running.py`.
- **K:**
  - the sympy classification of the twisted tensor families;
  - the Connes–Lott numbers.
- **V1:**
  - the hybrid, LR.3 and J.4 refits are linear estimates;
  - the one-loop Coleman–Weinberg codes were checked for which kinetic coefficient they state, not re-run;
  - L-1's "natural (7,7) weights covered" was not re-derived.
- **V2:**
  - paper H's perturbative-b rows and its portal and sign theorems;
  - paper D's script 411 and Scheme-B numbers;
  - the end-to-end NLL band at the consistent w (interpolated).

## 6. Files

- `working/BRIEF.txt`: the brief and claim lists.
- `working/WAVE1_FINDINGS.txt`: the running list passed to the wave-2 sweeps.
- `working/{F,L,P,K,Ua,Ub}/<ID>_report.txt`: the six audits.
- `working/{V1,V2}/<ID>_report.txt`: the verification passes, with DISPOSITIONS and line lists.
- Scripts and their `_output.txt` files sit beside each report.
- `working/apply/`: the scripts that applied §4 (`apply_rs.py`, then `apply_rs_round2.py`; `apply_lock_new_text.py`,
  `apply_results_errata.py`, `apply_notes.py`, `apply_summaries.py`), and the diffs the referees read
  (`diff_papers.txt`, `diff_frozen_copies.txt`, `diff_record.txt`, as of before their fixes). The split's own edits
  are in its cleanup modules (`SPLIT.md` §13).
- `working/referee_papers.txt` and `working/referee_record.txt`: the two referee reads of the corrections (31 Oct).

## 7. Errata for the documents kept unchanged

These documents are not edited: Reading A because the evidence archive keeps it as committed, the rest because they
are frozen and hash-pinned. Each item gives the corrected statement; §3 gives the evidence.

### 7.1 Reading A (`spectral_route_2026-09/paper_reading_A/`, kept at 55b63e4)

Line numbers are Reading A's. Where a passage is also in a split paper, that paper carries the correction
(`SPLIT.md` §13).

- **Top masses (P-1).**
  - appA_numerics.tex l.912–913: the hybrid's best M_t is about 185.6 GeV with y_t read at μ = M_t, a miss of about
    13.0 GeV; 186.20 GeV and 13.6 GeV are the engine's fixed-scale read-out. sec8_status.tex l.208: about 185.6, not
    186.2.
  - appA l.907–908's 181.7402 GeV is the control's reproduction of the frozen run and stands; at μ = M_t Test A gives
    181.33 GeV.
- **The kinetic convention (F-2).**
  - The masses of sec3b_correlated.tex l.124–128, appA l.323–324 and appA l.725–742 (A.30) are in the units of
    K = ½Tr(D_μD)², declared at sec3b l.92 and l.105–107. So is sec7_spectral.tex l.312–322's shape mass
    −2c₂ + 4c₄(m(e_R)² + m(u_R)²), where the convention is not stated.
  - The spectral action's kinetic term is 2c₄K, so a physical mass squared is the value divided by 2c₄. Vector masses
    built from the same metric scale by 2c₄ instead; fermion masses are physical.
  - The supertrace 209 + 99 − 2 (sec3b l.271–279, appA l.330) mixes K-unit scalars and vectors with physical
    fermions. With the spectral kinetic term the contributions are 209/4, 4·99 and −2, and the tachyonic sum is 145/4.
    Only the sign is used.
- **The cutoff hypothesis (F-1).** `prop:no-tree-vacuum` (sec3b l.178, l.189–191, l.198–199), sec8 l.50–52, sec1
  l.156–158 and the abstract (main.tex l.111–113) hold for a positive cutoff, below the cutoff: the exact density is
  strictly decreasing while some nonzero eigenvalue of t²D_F²/Λ² lies below the upper end of f's support. "No cutoff
  function supports a finite tree vacuum" holds for f ≥ 0 only, and then below the cutoff. The corrected statements
  are the lock paper's Prop. 3.3 and the restatement's `prop:notree`.
- **"For any cutoff" (L-6).** That π_f is the gauge form factor is proved for admissible cutoffs (the restatement's
  `lem:formfactor`; the lock paper's Thm 4.3). The qualifier belongs at sec7 l.515–517, l.608–621, l.629–634 and
  l.679–683, main.tex l.127–130, sec1 l.166–168, sec8 l.86–90, l.130–132 and l.473–476, and sec9 l.167–170.
- **φ = 0 (L-2).** The Majorana reading of `prop:schur`, and `thm:lock`, hold with the bidoublet off. main.tex
  l.124–130, sec1 l.164–169, sec7 l.635–640, sec8 l.84–90 and l.129–133, and sec9 l.167–169 omit it. With the
  bidoublet on, a positive cutoff can prefer rank one (−1.31 × 10⁻² at |φ| = 0.3 m_R), by an amount ∝ (|φ|/m_R)²,
  negligible at the physical hierarchy.
- **The spot check (L-9).** sec7 l.672–675 and appA l.462–466: sixteen of forty random cutoffs prefer rank one at
  M = 0.3; 34 of the 40 change sign, the sixteen among them.
- **Stale extension lines (U2-d).** sec7 l.685–691 and sec8 l.455–457 are stale: they were edited on 26–28 Sep, after
  Test B (24 Sep) and T1 (25 Sep), without recording either. For completely monotone cutoffs the lock is a theorem on Riemannian backgrounds with gravity and SU(2)_L fields, and
  class by class on flat connections; for healthy admissible cutoffs no flip was found beyond ten cutoff lengths. The
  either-sign theorem itself is not extended (the restatement's `rem:lockscope`).
- **The Lorentzian condition.** sec7 l.695: the one-sided class needs its profile φ to vanish to second order at t = 0
  (the lock paper's `rem:lorentzian-lock`).
- **The pole proxy (P-4).** sec7 l.58–61, l.76–79 and l.149: the leading-QCD proxy reads 1.0–1.8 GeV below the NNLO
  pole mass with the couplings read at μ = M_t (1.8–2.0 GeV against the engine's fixed-scale read-out).
- **The doubling sentence (K-2).** sec4_lorentzian.tex l.508–510 and sec6_dirac.tex l.81: the Pfaffian of the same
  J-bilinear removes the doubling too (Connes 2006; Chamseddine–Connes–Marcolli eq. (1.4)).

### 7.2 RESULTS_2026-09-27_physical_hierarchy_hessian.md (F-2)

Test S pins this file's full sha256 (`scripts/tss_common.py` l.155), so its erratum is here.

- The mass-squared values are generalized eigenvalues of (Hess V, G) with K = ½G (its l.42–44), in the units of K.
- The spectral action's scalar kinetic term is 2c₄K, so a physical mass squared is a value there divided by 2c₄, the
  same factor for every scalar direction of that space. At the truncated stationary point the six shape modes sit at
  −2M_R² physically, −2c₂ in K-units.
- Signs, the exact marginality at the CCvS point, the count of six and the crossover m(e_R)² + m(u_R)² = c₂/(2c₄) are
  unchanged, and no verdict uses a K-unit magnitude. Test S, the one magnitude comparison, converts correctly.

### 7.3 The frozen phase I–II papers (`spectral_algebra_paper/`, 3 Aug)

None of the three is cited for these results by a current paper, START_HERE entry or context pack; PAPERS.md's rows
point here.

- **A2** (`y14_activation_f2_note.tex`).
  - Its tie (l.165–168) sets 1/(16πG) = N_F f₂Λ²/(12π²). That is CCM's 1/κ₀² (their eq. (4.12)), twice
    1/(16πG) = 1/(2κ₀²) (eqs. (3.41), (5.35)).
  - Corrected: 24π² in place of 12π² (l.166); F₂ = 2.64 × 10⁷, F₂/F₀ = 2.36 × 10⁶ and (F₂/F₀)Λ² = 1.3 × 10³⁶ GeV²
    (l.175–177); m_A = 1.14 × 10¹⁸ GeV, not 8.09 × 10¹⁷ (l.186); margins of 8.3, 7.7 and 3.2 orders (l.191–193) and
    16.6 orders (l.197–198); the abstract's 2.4 × 10⁶ and 1.1 × 10¹⁸ GeV (l.67–70).
  - The exclusion survives and strengthens, by 0.15 orders.
  - The same factor sits in script 425 (l.134, l.147), `gates/400-499/ACTIVATION_F2_GATE_v94.md` (l.17, l.56–58) and
    `canon/PREDICTIONS_LEDGER_v94.md` l.555.
- **H** (`y14_h15_threshold_note.tex`).
  - Its lock y_t(Λ) = g₄√(2/3) = 0.5422 (l.178–180) is in a real-field normalisation, 1/√2 of CCM's 2g/√3 = 0.767. It
    is compared with Standard-Model-convention anchors.
  - Corrected: n = 0.524, not 0.741, so anchors and lock are 91 % inconsistent, not 35 % (l.68–70, l.199–201); s = 1/n
    = 1.91.
  - The lock quartic 2g²/3 is 8g²/3 = 1.18 in the gate-400 chain's normalisation, and the sc.410 seed g²/2 is 2g² =
    0.882 (l.216–222).
  - The lock branch gives λ_PS(M_KK) = +0.401 and misses by −0.431, not +0.072 and −0.102 (l.74–76; table l.269,
    l.271; the perturbative-b lock row was not recomputed). The bracket becomes [−0.070, +0.401] and the fork
    (1, 1.91) (l.277–279). §6's "convention 0 %" (l.301–306) is false.
  - The committed-anchor endpoint (0.0884) and its closure stand. Every conclusion survives and strengthens.
  - The same numbers sit in scripts 419 (l.378, l.413) and 421 (B1, B2), the ledger (l.507) and
    `gates/400-499/H15_PORTAL_CLOSURE_GATE_v94.md` l.62.
- **D** (`y14_dynamical_spectral_action.tex`).
  - Its F₂ = 2∫₀^∞ u f(u) du (l.340; App. A l.612–613) is the wrong moment for Tr f(D_A²/Λ²): in the D² argument the
    Λ² moment is ∫ f. No number moves, since every verdict uses only F₂ > 0.
  - Its Scheme-A vacuum statements, `cor:anti` (l.389–394), `thm:loop` (l.467–476), `thm:joint` (l.501–516) and
    `thm:verdict` (l.531–534), are minima of the a₂/a₄ truncation at its stationary points Φ_F² ~ (F₂/F₀)Λ², at the
    cutoff. For f ≥ 0 the exact Scheme-A action has no finite vacuum below the cutoff.
  - `cor:anti`'s ordering holds exactly, since the single trace is Schur-convex; its ratio 1/4 is the quartic's. The
    no-go ("neither required breaking") survives, and Scheme B is unaffected.
