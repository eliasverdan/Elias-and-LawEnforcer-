# The untested spectral-action corners, tested (31 October 2026)

*The author, 31 Oct, after the survey of 19 spectral-action reformulations (`working/survey_2026-10-30.txt`): "lets try
the things we havent tested yet." These are the five corners that survey left untested.*
- *Pre-registered. `COMMON.txt` (the shared setting, observables and verdict words) and the five `*/PROTOCOL.txt` were
  hashed into `FREEZE.txt` before any run; none was edited after.*
- *DE was run by the main session; PSG, PSC, TWR and JOR by four agents. Three referees read them (§7).*
- *Nothing in the record is edited here; §6 lists what a record turn would change. Nothing is committed.*
- *Tags: [C] computed in this folder; [A] an argument given here; [R] the record; [I] inference.*

## 0. Short answer

- **All five corners close, for the constructions and routes tested. None lowers the input count.** Within that: PSG's
  wider generator-insertion class is MODEL-BUILDING; JOR, and TWR's ρ-adjoint action, are NOT-DEFINED as the
  literature stands; and DE closes only with a declared deviation from one mis-designed registered check.

| corner (record pointer) | test | verdict | why, in one line |
|---|---|---|---|
| Door H17: finite Dirac ensembles (BP l.741-742) | DE | as registered INCONCLUSIVE (one check was mis-designed); with deviation D1, CLOSED (theorem + tested) | no weight or β puts any weight near rank one; the measure vanishes there as ε²⁸ and the classical action prefers S8 |
| Functionals built from the PS generators (ITL §2(b); BP §9.3) | PSG | CLOSED (tested), "the vector-supertrace lock"; the wider class MODEL-BUILDING | the gauge sector's own trace gives η > 0 only for w > 0 and the Li sign only for w < −7/54, while health needs w > −1/22 |
| Per-sector cutoffs: gap L-1 / O11 and the one-loop carriers (SAA l.180-184; ITL §2(e)) | PSC | CLOSED (tested), "with per-sector cutoffs a vacuum ghost results" | 0 of 1396 kept pairs healthy at D5; two locks proved for every cutoff |
| A relaxed-first-order twisted phase (VP l.153) | TWR | CLOSED (tested) for A1, A3, A4; A2 NOT-DEFINED | from the D5 seed the twisted fluctuations reach the composite cone, where the action still prefers the spread and the twist fields have wrong-sign kinetic coefficients |
| Jordan geometry's action (P1 l.173-177; A3 l.409-410) | JOR | NOT-DEFINED; CLOSED (tested) under the natural completion | Boyle–Farnsworth define no condition on D, no fluctuations and no action; the completion's action is in `thm:lock`'s class |

- **Results that reach beyond their tests** [C; A].
  1. **The partner lock** (PSC §3.5.2; graded THEOREM by the referee). At a stationary rank-one Majorana point, with
     the radius held by any function of tr HH†, the 56 partner modes have the Euclidean kernel
     Γ_P(q) ∝ qπ_H(q) − 2∫₀^M f, and an exact identity makes its weighted (arcsine) mean over (0, 4M) zero. So for every
     admissible cutoff the partners have a negative Euclidean kernel somewhere below 2m_R: a tachyon at q = 0 if rank
     one is not locally preferred, a spacelike pole if it strictly is. No gauge field enters. Hypotheses: (H1) one
     family, φ = 0, flat ℝ⁴, the R-sector trace; (H2) apart from functions of tr HH†, all the action's H-dependence
     comes from that same trace; (H3) an admissible cutoff; (H4) f not a.e. zero on [0, M]. (H2) is essential: one
     declared extra term −λ tr(HH†)² gives a rank-one preference with healthy partners.
  2. **The Majorana kinetic lock** (PSC §3.5.1). ∫₀^M f = (2/π)∫₀^M √(s/(M−s)) π_H(4s) ds for every integrable cutoff,
     with π_H(q) = ∫₀¹ f(ξ(1−ξ)q) dξ the Majorana field's own form factor. So any rank-one preference, even local,
     forces π_H < 0 below 2m_R: `thm:lock` for the Majorana field itself, with a simpler kernel.
  3. **The vector-supertrace sign split** (PSG). The two signs the vacuum bit needs come from opposite signs of the
     same trace. With the bosonic sign (w < 0) the vector quartic tr M_V⁴ supplies the Li sign, but tr M_V² then
     favours the entangled point E, and all three gauge fields turn ghost long before the Li threshold (−1/22 against
     −7/54). With the fermionic sign η is right and the Li sign wrong.
  4. **The measure** (DE). Eigenvalue repulsion spreads the Takagi values apart, and that cuts both ways. Typical
     spectra come out *less* equal than with independent values, at all 56 points scanned, so the record's [S]
     ("repulsion favours the spread") is wrong as worded. And repulsion suppresses the rank-one stratum: 21 of the 28
     powers of ε come from it. So the [S]'s conclusion (no rank-one vacuum) holds, and its mechanism is half right;
     the classical action's preference for S8 does the rest.
  5. **A non-perturbative bidoublet tilt** (DE-4). With the Barrett–Glaser weight, the bidoublet ensemble favours D5
     over E at every coupling, because the action is affine in H's weak marginal and −log of a Laplace transform is
     concave. This extends BT's one-loop theorem beyond one loop, for that weight. It leaves the Li gap: integrating the
     bidoublet out reduces it by exactly 2/7 classically, and never reverses it.
  6. **Averaged geometries** (DE-5). For any convex cutoff and any positive ensemble of extra geometries in product
     form, the effective potential stays Schur-convex. Averaging over random geometries cannot make the Li sign.
- **Two record corrections found** [C].
  - ITL §2(b) (l.141-142) quotes Σ_a Tr(T_a D T_a D) as "product line 1.4529 against entangled line 1.2300" (rc1 R6).
    The numbers reproduce, but H = l lᵀ pairs the conjugated state Σ conj(l_a) r_a, which in rc1's random complex basis
    is neither product nor maximally entangled ((6,1,1) fractions 0.1901, 0.2120). The intended pair gives 3.3800 and
    0.8450. The conclusion (the functional is not U(8)-invariant) stands.
  - BP H17's [S] wording (item 4 above).
- **What it means** [I]. These were the untested places inside the spectral framework that the survey could name.
  All five close, and three of them close for reasons that are not specific to their families: the Majorana kinetic
  lock holds for every cutoff, the partner lock for every admissible cutoff whenever the trace that induces the
  Majorana kinetic term carries all the H-dependence apart from functions of tr HH†, and the sign split for any weight
  of the vector trace. The record's reading stands, for the constructions tested: a
  spectral functional that sees the vacuum bit needs a Pati–Salam-specific structure with a definite sign, and none
  of the five supplies one.

## 1. DE: finite Dirac ensembles (door H17) — CLOSED (theorem + tested), with deviation D1

`DE/REPORT.txt`. Run by the main session.
- **Verdict.** As registered, no branch of the rule is met (INCONCLUSIVE), only because DE-3's numerical check
  failed: its 3-point fit gave 3.40 against 6 at n = 4. The referee showed the fit gives the same 3.407 on the exact
  probabilities, so the check could not have passed at any sample size; its grid and tolerance were script choices,
  not the frozen text's. Deviation D1 checks the same claim: the exponent n(n−1)/2, so 28 for the full field, follows
  analytically from a substitution, and the formula matches direct sampling (|z| ≤ 0.95), with exact limits
  4, 80, 10752 at n = 2, 3, 4. With D1 every condition holds: CLOSED (theorem + tested).
- **DE-1.** The Takagi pushforward of Lebesgue measure on Sym²(C⁸) is ∏|x_i − x_j| in x = σ², β = 1, no power of x:
  the Jacobian is 2ⁿ∏σ_k∏|σ_j² − σ_k²| (derivation in the report; the referee checked it at n = 8 to 5 × 10⁻¹⁴), and
  direct sampling matches a Markov chain (all |z| ≤ 0.52; an x-power alternative is rejected).
- **DE-2.** 56 points (Barrett–Glaser P(u) = gu + u², five g; the heat-kernel density with a declared confinement, two
  ε; β from 0.1 to 1000): P(r > 0.9) = 0 everywhere (r the largest mass fraction). Every weight is convex, so its
  classical fixed-norm minimum is S8. MEASURE: REPULSION-UNEQUALISES at all 56 points (e.g. ⟨p⟩ 0.1689 against 0.1362
  at g = −1, β = 10; p = 1 is rank one and 1/8 is S8). Read with §0 item 4: on the bare measure repulsion also lowers
  P(r > 0.6) from 1.3 × 10⁻² to 1.2 × 10⁻⁴ (referee).
- **DE-4.** η_ens = W(E) − W(D5) > 0 at all 15 points (β 0.3–100). Both Fact-1 controls vanish to 10⁻¹⁵. In this
  finite model the bidoublet condenses at the Majorana scale (no hierarchy), so η_ens → 2/7 of the shape gap; at the
  physical hierarchy the classical part is O((φ/m_R)²) (SAA L-2) and the fluctuation part is BT's 1–7 % of b.
- **DE-5.** 0 violations in 900 majorisation comparisons on random fuzzy-like spectra with three CM cutoffs; the
  control (a positive non-convex step at the cutoff scale) violates it in 328 of 600.
- **D2 (supplementary).** With the bidoublet integrated out, W(S8) − W(D5) is negative or consistent with zero at every
  β and norm tested once errors are included. The firm statements are no reversal at β ≤ 30 and none classically
  (exactly 2/7 of the gap); at β = 100 the effective sample size (~70) makes the errors unreliable.
- **Scope.** The finite-ensemble (0-dimensional) and averaged-geometry readings of H17. The 4D path-integral reading is
  the perturbative H17 at the spectral action's couplings, already in the record (NAS Fact 3, BT, P2).

## 2. PSG: functionals built from the PS generators — CLOSED (tested); the wider class MODEL-BUILDING

`PSG/REPORT.txt`.
- **Controls** C1–C4 pass. C4 gives the vector-with-ghosts : Dirac F² ratio as −(11/3)C_A : (4/3)T_F exactly for
  SU(2), SU(3), SU(4).
- **PSG-1 (theorem, checked).** Every PS-invariant functional of (D(H), T_a, J, γ_F, χ±) quadratic in H is
  c10‖P10H‖² + c6‖P6H‖² (D = M + M† with M² = 0, a phase symmetry that commutes with every T_a, Schur). D5 and S8 are
  both pure (10,1,3), so none carries the Li sign. No natural quadratic penalty has η's right sign: tr M_V²
  (4.875, 1.875) favours E and the sextet; the first-order violation (12.5, 12.5) and Σ‖[D, π(a)]‖² (5, 5) are
  U(8)-blind at this order.
- **PSG-2.** The PS-invariant (2,2) quartics on Sym²(C⁸) form a 13-dimensional space (numerical rank and characters
  agree); the su(8)-aligned part is 4-dimensional; the generator-insertion quartics span 8. Every single one that puts
  D5 at the global minimum does so with a negative quartic, unbounded along D5's ray. A bounded D5-selecting cone exists
  in the span only for declared combinations (e.g. +Σ_a Tr(T_a D² T_a D²) + γt² with γ > 1.25): MODEL-BUILDING.
- **PSG-3 (the principled member).** S_w = S_F + w S_V, S_V the spectral action of the vector fluctuation operator in
  the background D(H) (three polarisations, ghosts consistent; the statistics weight w_stat = −1/2).
  - Health: all three induced gauge kinetic coefficients stay positive only for w > −1/22 (SU(4) binds; −0.0413 with
    form factors at M = 0.3). At w_stat they are −3.33 (SU(4)), −1.5, −1.5: one-family asymptotic freedom.
  - η(w) = w (B(E) − B(D5)) with B(E) − B(D5) > 0 in all twelve (f, M) blocks (from tr M_V² at small M), so η > 0
    iff w > 0. D5 is below S8 only for w < w_S8 ∈ [−0.1794, −0.1296] (−7/54 at small M).
  - So W_D5(M) is empty in every block, and W_health ∩ W_D5(M) is empty. With 200 starts per run the minimum is the
    colour-breaking sextet for w < 0 and a spread decuplet state for w > 0; never rank one. The a₄ quartic
    tr G² + 3w tr M_V⁴ cannot be both Li-directed (w < −0.1296) and bounded (w > −0.0718).

## 3. PSC: per-sector cutoffs — CLOSED (tested), "a vacuum ghost results"

`PSC/REPORT.txt`.
- **Controls** C1–C4 pass. The closed-form broken-phase kernels agree with an independent direct momentum integration
  to about 10⁻¹⁴; the unbroken generators are massless at D5 and the Ward identity holds with the radius multiplier.
- **The family.** 409 rank-one-preferring f_R in four registered sub-families (two exponentials, damped cosines,
  narrow dips, random signed sums), at M from 10⁻⁶ to 0.3; 1396 (f_L, λ_L, f_R) pairs pass the symmetric-phase filter
  for the unbroken sector. So the audit's premise (L-1: the unbroken sector can stay healthy) holds.
- **At the vacuum.** 0 of 1396 pairs healthy, in all 14 (sub-family, M) cells. Every pair fails twice:
  - the partners, by the partner lock (§0 item 1, with its hypotheses), in 409 of 409 f_R, with the zero at q₀/4M
    between 0.000 (near-threshold cutoffs) and 0.869;
  - W_R±, in all 1396: a negative q = 0 mass term in 1140 (its sign is that of ∫₀^M w f_R) and a negative kinetic slope
    with a spacelike zero in 256. W_R lives on R ⊕ R̄ only, so f_L and λ_L cannot help. Leptoquarks and the (Y, Z′) block
    also fail in most pairs.
  - Recorded separately: W_R has a timelike zero with negative residue (Lee–Wick-type) in 887 of 1234 pairs.
- **Part 6.** Only 6a: the bidoublet's tree fluctuation operator stays affine in ρ_B with per-sector cutoffs, but BT's
  sign theorem also needs it positive, which a sign-changing f_R does not guarantee. 6b was not reached (no healthy
  pair).
- **Deviations**, all stated in the report: the radius held by a fixed-norm multiplier (raw values beside it); an R2
  grid refinement to reach 20 cutoffs per cell; two bugs found and fixed before any result counted; regenerated output
  files (identical sequences); eight near-threshold R3 cutoffs excluded after part 5 (their pairs fail anyway).

## 4. TWR: a relaxed-first-order twisted phase — CLOSED (tested) for A1, A3, A4; A2 NOT-DEFINED

`TWR/REPORT.txt`.
- **Controls.** VP's checks reproduce (the twist fixes the diagonal PS algebra; the witness's squared norms 2 and 8;
  bounded twisted commutators), and TW's kinetic signs (+8 on six shape directions, −8 on six). A first-run control
  failure was a normalisation slip in the check; the failed output is kept.
- **The fluctuations** of 2103.15643 (eq. 5.29, Def. 5.1, ω = ω*) of the D5 seed reach exactly the composite cone pair
  H± = comp(X±), X± ∈ C^{4×2} independent: Jacobian real rank 32 against 144. Twisted first order fails; φ stays 0;
  constant fields give no X_μ. Every rank-one point of this arena is in D5's orbit (the referee has a proof), so the
  Li sign alone would decide. A generic seed reaches the full linear arena; the cone is the D5 seed's.
- **A1 = A3** (Tr f(D†D), equal on the self-adjoint fluctuations) is Laplace type with E = 3S² − P² − γ5{S,P}: KS G4
  at a₄, diagonal-U(8)-invariant, and exactly `lem:density` at Δ = 0. The scan (200 starts × 6 (f, M)) puts the
  minimum at the cone's spread point with the twist field driven to zero (≤ 4.3 × 10⁻⁸); 0 of 200 end at rank one
  (the referee: also far outside the box). The twist scalar's a₄ kinetic term is −2 tr(∂S)² and the Γ-odd twisted
  vector's −(4/3)|X|², which fails the protocol's health criterion; their exact form factors stay positive up to 4Λ,
  so this is not a completed ghost theorem (TW l.25). The Krein pairing is kinetically healthy (KS); selection fails
  anyway.
- **No MODEL-BUILDING route** (completed after the referee): a declared cutoff shape that gave the Li sign on the cone
  would force a gauge ghost (`thm:lock`), and under A1 the twist scalar's and gauge field's kinetic coefficients are
  both ∝ f(0) with opposite signs.
- **A2** (the ρ-adjoint, Tr f(D⁺D)) has complex spectrum and no density for the registered cutoffs: NOT-DEFINED, as
  Devastato–Filaci–Martinetti–Singh (2002.11700 §4.2) leave it. A declared contour would make it H-blind or lock-like.
- **A4** (the twisted fermionic form, the test's own reading) loses ξ₀ and the twist field: a convex 3D density of
  spec D(H), rank one its maximum.
- **Not done:** the Lorentz-violating constant-X_μ branch (door H0b; X_μ is a ghost under A1 anyway); exact form
  factors (a₄ kinetic signs only).

## 5. JOR: Jordan geometry — NOT-DEFINED; CLOSED (tested) under the natural completion

`JOR/REPORT.txt`; the main session's supplementary check `working/jor_supp_farnsworth_2003.01708.txt`.
- **What Boyle–Farnsworth define** (1910.11888, read in full): the algebra (eq. 16), its anticommutator action on the
  fermions (eqs. 15, 17), the inner automorphisms (associators, p. 10) and J as Hermiticity. Not defined: any condition
  on D, a formula for fluctuations, a bosonic action (they doubt the spectral action, p. 9) or a Pati–Salam D_F.
  Farnsworth 2003.01708 builds a calculus for continuous Jordan algebras and lists discrete connections, a discrete
  calculus and a Clifford representation of forms as future steps: it does not change the verdict.
- **Controls** 7/7: the Jordan action reproduces the record's PS data (derivations su(2) + su(2) + su(4); associators
  span exactly the 21 PS generators; L, R, L̄, R̄ the isotypic pieces). BF associativity picks ν_Rν_R only given the SM
  algebra and nonzero Dirac entries (circular, as the record says); with A_PS it fails at D5.
- **The natural completion** (the test's choices, labelled):
  - Grothendieck order one for the Jordan action allows D_F = 0 only (0 of 80 real directions, the bidoublet too).
  - The Jordan maximal-commutant datum prefers S8 and the S-invertible decuplet (17) to D5 (16); the associative one
    gives D5 24, E 13 (`thm:commutant` reproduced).
  - Jordan inner fluctuations reach the whole linear field (72 of 72 after gauge closure).
  - Tr f(D_J²) is a function of spec D_F: minimum S8, D5 the maximum, η = 0, healthy kinetic terms, 56 negative
    Hessian directions at D5 (PSL).

## 6. The record turn (applied 31 Oct, at the author's "Apply them")

*Applied by `working/apply_record_2026-10-31.py`: exact-match edits, run in check mode first. Dated notes are appended
to existing lines, so the line numbers the record cites still hold; only START_HERE and the two packs get new lines.
The diff is `working/diff_record_2026-10-31.txt`; its referee is in §7. Besides the items below, the same run added
dated notes to BP §9.1 items 1 and 2 (the vector-supertrace lock; the Majorana kinetic and partner locks) and to §9.2's
N4 (the entry screen now includes the partner lock), to NAS l.78, l.127 and l.154, to ITL l.61, l.70, l.71, l.344, l.368
and l.370, and fixed the audit note's stale "Not committed at writing" (now b96fe2c).*

*The record-turn referee (`working/referee_record_2026-10-31.txt`: 1 MUST, 6 SHOULD, 16 MINOR) was answered by
`working/apply_record_fixes_2026-10-31.py` (diff `working/diff_record_fixes_2026-10-31.txt`). It restored the partner
lock's hypotheses in both packs (the MUST). It carried DE's two tiers and PSG's MODEL-BUILDING tier wherever the turn
regraded or summarised them, and updated six stale count and status lines in BP. It added a forward pointer for VP
l.153 and fixed the minor wording items. Three of its items reach beyond the list below. They record the same two
regrades where older text still gave the old grades: ITL §3.1 (l.229, l.235), BP l.1344, and the vacuum-bit loop's
CLOSED.md and the last-round, obstruction-audit and premise-audit notes. No note's line count changed.*

- **BP §3.1, the H17 row** (l.871): UNTESTED → CLOSED (tested) for the finite-ensemble and averaged-geometry readings,
  with the [S] annotated (DE), and the same note at §2.6's H17 door (l.742) and §9.3's H17 item (l.1332). The
  UNTESTED count goes from 4 to 3 (H4, H7, H10).
- **BP §2.6 and the H14′ row** (l.705-711, l.868): "f carries m_R" (MODEL-BUILDING) → CLOSED (theorem) by the partner
  lock, under its hypotheses (H1)-(H4): whatever holds the radius, and whatever the cutoff's shape, if all the
  H-dependence apart from functions of tr HH† comes from the trace that induces the Majorana kinetic term. A route
  that adds a declared H-dependent term (H13 dropped) or declares the Majorana kinetic term is unchanged.
- **BP §9.3 and ITL §6, the residues**: "functionals built from the PS generators" → PSG; "the one-loop carriers with
  per-sector effective cutoffs" → PSC (no healthy route-B2 pair exists in the family, so the carriers do not arise).
- **ITL §2(b), l.141-142**: a dated note on the two lines' labels and the intended values (3.3800 / 0.8450).
- **SAA, gap L-1**: answered (PSC).
- **VP l.153** ("remains OPEN"): answered for the grading twist with 2103.15643's fluctuations (TWR); the ρ-adjoint
  action stays undefined in the literature. VP itself is **left unchanged**: its sha256 is recorded in
  `spectral_route_2026-09/results/vacuum_priorities_manifest.json`, and the archive plan lists it as certificate
  A.2 [35]. The answer, which covers VP l.153's first half (its "justified grand representation" half stays with ASA
  L6's inference), is recorded in P1 l.191's dated note, START_HERE and the spectral-route pack's VP entry.
- **P1 l.173-177 and l.191, A3 l.409-410** (Jordan; the twist): answered (JOR, TWR).
- **The survey** (`working/survey_2026-10-30.txt`) is a frozen input of this note (`FREEZE.txt`), so it is not edited;
  this note supersedes its C4, C9, C12, C13 and C19 rows.
- **RS `rem:lockscope`**: **not edited**. The two locks could be stated there, as the author decides.
- **START_HERE and the two context packs**: one entry each; START_HERE also gets a 31 Oct status line and its date.
- **BP's door counts** (§3.1, the 31 Oct update; §9 header): closed 17 (theorem 7, data 4, tested 6), MODEL-BUILDING
  8, OPEN-GENERIC 4, UNTESTED 3 (H4, H7, H10). A 15 Oct referee check (`door_h9_redundancy_2026-10-15/working/
  referee_h9_checks.py` R8) parses this table and asserts that day's 30-row counts; it already fails against the
  32-row table of 20 Oct, so this turn changes nothing for it.

## 7. Referees and dispositions

Three referees, each told to check the deciding computation independently with its own code (`REFEREE_BRIEF.txt`).
All frozen hashes matched `FREEZE.txt`.

| test | referee file | MUST / SHOULD / MINOR | agrees with the verdict | dispositions |
|---|---|---|---|---|
| DE | `working/referee_DE_JOR.txt` | 0 / 4 / 5 | yes, once the as-registered outcome is named | all accepted; `DE/REPORT.txt` revised (two-tier verdict, Jacobian derivation, exact D1 limits, the MEASURE reading, minor fixes) |
| JOR | `working/referee_DE_JOR.txt` | 1 / 3 / 3 | yes, after rewording | all accepted; M1 (two residual sets from an unsaved run) corrected in place to the saved values; the supplement now cites pages and equations |
| PSC | `working/referee_PSC_PSG.txt` | 0 / 2 / 6 | yes; the partner lock graded THEOREM under (H1)-(H4) | all accepted; hypotheses stated; the radial-mode qualifier added |
| PSG | `working/referee_PSC_PSG.txt` | 0 / 0 / 7 | yes | all accepted (wording and scope) |
| TWR | `working/referee_TWR.txt` | 0 / 2 / 9 | yes | all accepted; "ghost" qualified to the kinetic-sign criterion; the MODEL-BUILDING clause completed; the scope names the D5 seed |
| the record turn (§6) | `working/referee_record_2026-10-31.txt` | 1 / 6 / 16 | the two regrades are justified, and the counts recount exactly; the partner lock also holds for the cone's six colour-triplet partners | all accepted; applied by `working/apply_record_fixes_2026-10-31.py`, three of them beyond §6's list (§6 preamble) |

- **What the referees' own checks added.** The DE/JOR referee confirmed the Takagi Jacobian three ways, the exact
  exponent constants, DE-4's affinity on 300 random rank-one points, DE-5 for convex non-CM cutoffs, and every JOR
  dimension in Boyle–Farnsworth's own 8 × 8 picture. The PSC/PSG referee recomputed the broken-phase kernels by a
  direct momentum-space second variation (closing the gap that PSC's C3 checked only e^{−u}), found no cutoff that
  escapes the partner ghost by linear programming over a hat basis, re-derived the W_R group factors, and confirmed
  C4, w_stat, the two-competitor certificate, the 13-dimensional quartic count and the rc1 relabelling. The TWR
  referee rebuilt the finite space, γ matrices and R independently and recomputed the fluctuation rank, the density,
  V(D5) − V_min (2.984428 × 10⁻² at M = 0.3) and the kinetic signs by an exact momentum-space second variation.
- **Totals.** For the five tests: 1 MUST-FIX (JOR's traceability; no verdict impact), 11 SHOULD-FIX, 30 MINOR, all
  accepted, and no verdict changed. For the record turn: 1 MUST-FIX (the packs stated the partner lock without its
  hypothesis (H2)), 6 SHOULD-FIX, 16 MINOR, all accepted.

## 8. Files

- `COMMON.txt`, `FREEZE.txt`, `REFEREE_BRIEF.txt`; `working/survey_2026-10-30.txt` (the 30 Oct survey, copied in).
- `DE/`, `PSG/`, `PSC/`, `TWR/`, `JOR/`: each `PROTOCOL.txt` (frozen), `REPORT.txt`, scripts and saved outputs
  (TWR and JOR also `lit/`).
- `working/jor_supp_farnsworth_2003.01708.txt` (the main session's check).
- `working/referee_*.txt` and `working/referee_checks/` (the referees).
