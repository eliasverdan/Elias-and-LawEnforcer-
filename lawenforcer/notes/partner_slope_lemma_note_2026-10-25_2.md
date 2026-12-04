# The partner-slope lemma: record entry (25 October 2026)

*The record entry that the 13 Oct survey asked for (OPT §4 step 2; SA §4.3 R1).*
- *Checks: the frozen protocol `../../RESULTS_2026-10-25_partner_slope_lemma.md` (PSL), with scripts
  `../../scripts/psl_{common,model,run}.py`.*
- *Logs: `../../results/psl_run_run{1,2,3}_output.txt`. Records: `psl_run_run2.json`, and `psl_run.json` (run 3). Run 1's
  JSON was overwritten.*
- *Refereed: `working/referee.txt`, with checks in `working/referee_checks/`. The referee raised 3 MUST-FIX, 5 SHOULD-FIX
  and 6 MINOR items, all accepted (§3).*
- *Nothing here edits a paper, canon/, START_HERE.md or PAPERS.md. Committed 9586362 (26 Oct).*

*Aliases: OPT = `../dynamics_options_2026-10-13/OPTIONS.md`; SA = its `working/A_spectral_action.txt`;
BP = `../dynamics_blueprint_2026-10/NOTE.md`; P4R = `../missing_ingredients_2026-09-22/working/P4_referee.md`;
NAS = `../nonadditive_spectral_2026-10/NOTE.md`; H22N = `../door_h22_sector_selection_2026-10/NOTE.md`;
PA = `../premise_audit_2026-10-25/NOTE.md`; REF = `working/referee.txt`.*

*Normalisation: items 1–3 quote V = Tr g(D²), with metric 2‖dH‖². Items 4–6 quote V = ½Tr g(D²) + t·½Tr g(D_B²),
with metric 2‖dH‖² of the 16. Only signs and counts carry over between the two.*

## 0. Short answer

1. **The lemma is exact as stated, and stronger than stated.** Take a single sector, V = Tr g(D²) for any g, at a
   rank-one Majorana point.
   - **On the cone.** The six partner directions have mass² exactly 2g′(0).
     - Along each partner line the identity is exact, not leading-order: V(x) − V(0) = 2[2g(r²x²) + g(x⁴) − 3g(0)].
     - The 6 × 6 shape block equals 2g′(0) at any radius. The values are masses only at a stationary radius (REF 12).
   - **On the linear arena (72 real).** At the stationary radius there are 56 transverse directions, all at exactly
     2g′(0), plus 15 U(8) zero modes and the radial mode.
   - **For the spectral action**, 2g′(0) = −2f₂, which is negative whenever the trace's Einstein–Hilbert term is
     attractive.
   - Checks: PSL T-A, T-B, T-F, on PHH's 40-coordinate seed, with PHH's certified CCvS spectrum reproduced (K3). The
     referee confirmed them independently.
2. **With Dirac masses at the physical hierarchy (claim G): the pre-registered verdict is FAIL in runs 1 and 2, on
   solver convergence.** Run 3 (deviation D2) was stopped, incomplete, after 1 of 18 cases (that one PASS).
   - Run 2 also found a genuine off-branch stationary point (ε = 10⁻², lowest eigenvalue −2.99865, 2 of 6 in
     tolerance), where claim G as worded fails. Its energy and alignment were not examined.
   - So claim G stands only as a branch-restricted observation, made after the fact.
   - On the branch connected to the aligned rank-one point, every converged point (runs 1–3) had its six eigenvalues
     within 10ε² of 2g′(0).
   - That is an observation, not the pre-registered verdict. It generalises PHH H2 (−2c₂ + O(ε²)) to a non-polynomial
     g.
3. **What the lemma closes stands.** H14 (reading (vii): elementary gauge fields with declared kinetic terms) is
   closed by the lemma with H14′ and H16 kept (BP §2.6), since under H16 the lemma is exact. This closure was
   unrefereed; it is now recorded and refereed.
4. **The record's extension to added fermion sectors is false on the cone. The failure needs a second large
   eigenvalue.**
   - Add a sector M_B = y_B(H − cP6(H)), with weight t: a fermion with its own Yukawas to the (10,1,3) and (6,1,1)
     parts.
   - The partner line shifts that sector's large eigenvalue y_B² r⁴ by y_B²(c²/2)r²x².
   - Radial stationarity fixes only the sum g′(r⁴) + t y_B² g′(y_B² r⁴). So when |y_B| ≠ 1, the term
     g′(y_B² r⁴) ≠ 0 survives (PSL claim D, checked to 10⁻⁴ and re-derived by the referee).
   - **P4's T22 itself (y_B = 1) fails for every cutoff and every c** (REF 2): there the shape coefficient is
     4r²g′(0)[1 + t(1 − c/2)²] < 0. So OPT's sentence "T22 fails once its own a₂ term is kept" is right for T22 as
     P4 posed it.
   - What fails is SA l.92's "closed for any added FERMION trace", for a sector whose (10,1,3) Yukawa differs from the
     16's.
   - **In the a₂ + a₄ truncation** the partners can be stable only if y_B²(1 − t) > 2 (1,400 grid points; re-derived
     by the referee). No multiplicity t ≥ 1 allows that, so the failure needs the full cutoff function.
5. **Counterexamples on the cone.**
   - **PSL T-E** (pre-registered): p = (0.118, −0.971, 3.975, −1.238), t = 1, y_B = 1.5, c = 3.
     - It has f₀ = 1.089 > 0 and f₂ = 0.118 > 0.
     - X block: nine gauge zeros, partners 1.416 (×6), radial 5.17. The referee confirmed it is not a numerical
       artefact.
     - **But its gauge form factor has a ghost** (REF 1). The record's criterion is π_f ≥ 0 on Euclidean momenta below
       2m_R (`lem:formfactor`, `thm:lock`), not f₀ > 0. For E, π_f < 0 for 0.74 < q < 6.75, all below 4r⁴ = 6.76.
     - So E counts only with H14 dropped as well as H16, i.e. with gauge kinetic terms not taken from this trace.
   - **Ghost-free examples** (REF 1, from the same seeded scan; post hoc, found by the referee):
     - p = (0.7349, 0.1800, 1.7359, −3.5635), y_B = 1.5, c = 3: partners 0.101 (×6), radial 10.05, nine zeros;
       min π_f on p ≤ 2m_R is +0.199.
     - p = (0.6128, −0.1803, 2.0833, −4.2494): partners 0.0142 (×6), radial 8.20, nine zeros; min π_f is +0.275.
     - These stabilise the partners with H14 kept.
   - **Every example found** has:
     - π_f < 0 above the cutoff, near p ≈ 5Λ (f₄ = F_f(0) < 0, so π_f ~ 8f₄/q² at large q);
     - its vacuum at the cutoff scale: m_R/Λ = r² ≈ 1.30 for E, and ≈ 0.6–0.65 for the ghost-free examples. There the
       a₂/a₄ reading of f₀ and f₂ is only formal (REF 6). This is SA's "f carries m_R" in another form.
   - **Scan** (recorded, prior-dependent, counted per (cutoff, sector) pair):
     - 716 of 1,773 radial minima have stable partners;
     - 9 of 1,773 are also ghost-free below 2m_R.
     - The single-line test the scan uses is equivalent to X-block positivity, by the residual SU(3) × U(1) (REF 7).
   - **The local-minimum statements are for the X block only** (REF 8). The F block at these points was not computed;
     at F = 0, S is exactly flat.
6. **On the linear arena the extension holds, by a short argument** (REF 4, verified there numerically).
   - Take any dH supported on colour indices {0, 1, 2}: a 42-dimensional real subspace. P6 maps it into itself, and it
     never touches the condensate index (3,0).
   - On it the Hessian is exactly 2[g′(0)‖dH‖² + Σ t y_B² g′(0)‖dH − cP6 dH‖²]. That is negative definite whenever
     f₂ > 0, for any number of Clebsch sectors and any (t > 0, y_B, c).
   - So there are at least 42 tachyons on the linear arena (at E, 42 of T-F's 56).
   - The counterexample therefore does not reach the linear field, which NAS §1 takes as strict K2's arena.
   - [I] It does reach the cone, on the readings where the cone is the arena:
     - an elementary precursor X, under K2′ or the product form (Test S's arena);
     - possibly the constrained rank-one S. Here the record is split: H22N l.159–166 (citing TCS Prop. S3, its own
       carry-over marked [I]) admits it, while NAS §1 (l.27–28, 47–49, M2) excludes the cone as an arena under strict
       K2.

## 1. What changes in the record (not applied here)

| place | now says | should say |
|---|---|---|
| SA l.92 | closed "for any added FERMION trace by the lemma" | closed for one sector, and on the linear arena for any number of Clebsch sectors (≥ 42 tachyons when f₂ > 0). FALSE on the cone for a sector whose (10,1,3) Yukawa differs from the 16's (PSL T-E; ghost-free below 2m_R: REF 1) |
| OPT §1.3, consequence 2; SA §4.2 "Consequences" | the T22 counterexample "fails once its own a₂ term is kept" | correct for P4's T22 (y_B = 1), for every cutoff. The generalisation with y_B ≠ 1 survives on the cone for some sign-changing cutoffs, which are at the cutoff scale and have π_f < 0 above it. P4R's grade stands: "cheapest model building; not a principle" |
| OPT §1.3 header; BP §3.1 H14 row, §3.2, §6, §8; SPEC l.357 | "the partner-slope lemma (unrefereed)" | recorded and refereed (this note; PSL) |
| BP §3.1 H16 row | "fermions closed" | fermions closed on the linear arena (≥ 42 tachyons, any Clebsch sectors); on the cone arena an added sector with an independent (10,1,3) Yukawa is MODEL-BUILDING (declared Yukawas, a sign-changing cutoff, a vacuum at the cutoff scale) |
| PA §2 item (a) | the lemma is the first place where option 1 could hold | the lemma held. Its one gap is the cone-arena extension: model building, and it does not reach the linear arena |

## 2. Scope and limits

- **Arenas.** The cone (X, 16 real) at F = 0, plus T-G's physical-hierarchy check for one sector; and the linear arena
  (72 real) at F = 0. The two-sector points were not tested with Dirac masses, and their F block was not computed.
- **Cutoffs.**
  - The family is f(u) = e^{−u}(p − p′) for low-order p. Its identities are verified (REF 13): φ₀ and φ₂ are CCM's f₀
    and f₂, and f₄ = F_f(0).
  - A radius that is stationary inside the trace needs a sign-changing f. For f ≥ 0 no radius is stationary, for one
    sector or several. So sign-changing f is within the lemma's scope, as in SA §4.2(b).
  - e^{−u}·poly lies outside the restatement's literal "admissible" class (a finite measure); `lem:formfactor` extends
    to it by τ-differentiation (REF 13).
  - Not examined: the positivity of the W_R, Z′ and leptoquark masses and of the Σ form factors. Also unknown is
    whether any partner-stable cutoff has π_f ≥ 0 at all momenta (the scan prior has only negative leading cubic
    coefficients).
- **Not a route.** The cone counterexamples:
  - need a declared extra fermion with an independent Yukawa, a sign-changing cutoff and a vacuum at the cutoff scale;
  - stabilise D5 on the cone only;
  - do not reach the linear arena;
  - lower no input count.

  They move H16's fermion door from CLOSED to MODEL-BUILDING on the cone. They do not reopen the spectral action as a
  dynamics.

## 3. Runs, deviations and referee dispositions

- **Freezing.**
  - The prefix sha256 (377f9af1…a902) was recomputed by the referee.
  - File times are consistent with freezing before run 1 (protocol 11:18:16, psl_common 11:20:51, run 1 11:21:01).
  - All files are untracked, so the order rests on those times (REF 11). The protocol and scripts should be
    committed before any further run.
- **Deviations from the pre-registered rules** (REF 9, 10).
  - D0: T-D, T-F and T-G use Richardson central differences for the polynomial truncation too, where rule 4 asks for
    PHH's exact line fits.
  - D0: T-G adds +10⁻⁶ to its tolerance and a |grad| < 10⁻⁷ gate.
  - D0: T-D's grid excludes |y_B²(1 − t) − 2| ≤ 0.05, and it checks the closed form S(c), not V.
  - None changes a verdict, except that the gradient gate turns non-convergence into FAIL.
  - D1 (run 2): T-G's Newton solver was replaced (an eigen-decomposed step). It made things worse: it inverted
    finite-difference noise on the gauge modes and left the aligned branch once (REF 3).
  - D2 (run 3): a step capped at 0.05, with backtracking on |grad|. The referee judged it not solver-only, since it
    picks the aligned branch after an off-branch counter-instance had appeared. Claim G is therefore restated as
    branch-restricted (REF addendum 2).
  - The run-1 script (sha256 3b76c095…) was not preserved: it was edited while run 1 was running. Its logs agree with
    run 2's byte for byte up to T-G (REF 10).
  - `REC['deviations']` is empty in every run. This list is the record.
- **Runs.**
  - Run 1: everything PASS except T-G (6 of 18 cases unconverged).
  - Run 2: everything PASS except T-G (4 of 18 cases: one other stationary point, one unconverged, two just above the
    gate).
  - Run 3: K1–T-F PASS as before; stopped during T-G after 1 of 18 cases (about 2 h remained). It is incomplete and
    kept as found.
  - **T-G is graded FAIL** (runs 1–2), with claim G a branch-restricted observation. A clean test would project out
    the analytic gauge tangents, use a relative eigenvalue cutoff, and continue from ε = 0 (REF addendum 2).
- **Dispositions.** REF 1–3 (MUST-FIX) are applied in §0 items 2, 4 and 5, and in §1. REF 4–8 (SHOULD-FIX) are applied
  in §0 items 5–6 and §2. REF 9–14 (MINOR) are applied in §3, in the normalisation line above, in §0 item 1 and in §0
  item 3.
