# Scoping TS: the gauge-loop mechanism on the two-step line

12 Nov 2026. Main session. Asked by the author on 12 Nov ("lets do both"). Brief: `BRIEF.txt` (screens S1-S7 and
the verdict words, fixed before the readers ran). Readers: `working/R_record.txt` (record),
`working/L_literature.txt` (literature). Numbers: `numbers/TSN1_PROTOCOL.txt` (Test TS-N1, main session) and
`numbers/TSN2_PROTOCOL.txt` with `numbers/tsn2/TSN2_REPORT.txt` (Test TS-N2, compute agent), both frozen with a
sha256 witness before any number existed. N = `spectral_route_2026-09/notes/`.

Marks: [R] record, with file; [L] literature, as read by reader L (most equations through an HTML converter);
[C] computed here, with output file; [A] argued here; [I] my inference.

Status: REFEREED once, 12 Nov (`working/referee_ts.txt`: 5 MUST, 15 SHOULD, 7 MAY; the word stands with
changes). All five MUST items are applied in this version; `DISPOSITIONS_TS.txt` lists every item and takes
precedence over this note. The referee's own computations (`working/referee_ts/`) are unrefereed. Record files were annotated on 12 Nov, after the referee reads, at the author's go-ahead (last section).

## 0. Verdict

**TS-RAISES-COUNT.** The proposal is admissible with a declared premise B1'. On the 20 light scalars the gauge
loops do part of what they could not do on 128. For runs longer than about half an e-fold (lam_N >= 0.01) the
neutral triplet vacuum is selected at weak coupling, with the boundary from about 3 to 4e6 times M_WR on the
grid inside variant (a). For shorter runs the one-loop minimum along the charge-breaking direction is the deeper
one. With premises B1' and B3 the model has no light Higgs doublet on the grid, the sign (ii) comes out the
wrong way round or ties, and every repair is a declared input. The count of declared inputs rises by at least 3
against the crux table. Nothing in it uses the bundle beyond the Pati-Salam group, parity, g_L = g_R and the
content.

| Question of the brief | Answer | Source |
|---|---|---|
| (i) neutral, charge-conserving vacuum selected? | As the first flat direction of the tree quartic: 864 of 864. As the deepest one-loop minimum among three rays compared: every point with lam_N >= 0.03, 138 of 144 with lam_N = 0.01, none with lam_N = 0.003. One-loop saddle at 60 points | TS-N1, TS-N2 [C]; referee M4 [C, unrefereed] |
| (ii) M_WR = m_R at controlled coupling? | Inside variant (a): 456 of the 720 CONTROLLED points have Lam_b <= M_C (414 with the one-loop Hessian; 342 where NEUTRAL is also the deeper minimum). The other 264 have Lam_b > M_C, where the 20-scalar flow is not the proposal's theory; variant (b) was not computed | TS-N2 [C]; section 5.3 |
| (iii) which of W1's failures are lost? | The scale and the Landau pole, inside variant (a) and for the model without a light doublet. Not the light Higgs, not sign (ii), not the origin of B1 and B3 | sections 3, 5 |
| at what cost? | Net count +3 at the least, +5 with Lam_b and M_C free, more for a light doublet at a hierarchy above 8 and with the W_B sector | section 7 [I] |

M_WR = m_R holds by construction: Lam_b is iterated at every point until it does. What is computed is the
hierarchy Lam_b/M_WR as a function of lam_N.

Why the word is not TS-CLOSED. As posed (B3 on all 20 scalars) there is no electroweak breaking at all: both
doublets of Phi have a positive mass^2 of order M_WR^2. The record's gauge-loop line has the same failure. Its
first repair, a declared doublet mass, failed there: "within the declared-mass class W1's GW pass and a light
Higgs are incompatible" [R: N/gl_mechanisms_2026-11-06/scope/SCOPING_GLI_GLO.txt l.127]. What worked needed
"a declared portal, a declared det quartic and a declared up-column quartic. M_h is then an input" [R: same,
l.140-141]. On the 20 scalars the record's stability criterion K^2 < 4 B Lam_h holds at 280 of the 720
CONTROLLED points, all with Lam_b/M_WR <= 8.1 (TS-N2 item e, section 5.2 item 7; a formula, no run with a mass
term was made). For any larger hierarchy the repair needs a declared non-norm portal as well. The word is
TS-RAISES-COUNT because the brief's question (iii) asks which of W1's failures are lost and at what cost, and the
record did not close W1 on this failure either. It is not because a clean repair exists.

The reading of P-B3 taken here: "as in W1", where the record already has "the doublet tuning (v)" breaking Phi's
condition [R: N/gl_mechanisms_2026-11-06/NOTE.md l.56]. If the author reads P-B3 strictly, with no mass term
for Phi at all, the literal word is TS-CLOSED by the brief's third limb.

*13 Nov, author's decision:* the "as in W1" reading is kept. The word is TS-RAISES-COUNT.

## 1. The proposal

- P-2step: SU(4) breaks at M_C > m_R; between m_R and M_C the group is G_3221 with exact parity.
- P-content: below M_C the scalars are Phi (1,2,2)_0, Delta_L (1,3,1)_2, Delta_R (1,1,3)_2, 20 real components.
- P-B1': a norm-only quartic lam_N (tr Phi^dag Phi + tr Delta_L^dag Delta_L + tr Delta_R^dag Delta_R)^2 at a
  boundary Lam_b. Variant (a): Lam_b <= M_C. Variant (b): Lam_b > M_C.
- P-B3: no mass terms (classical scale invariance, Gildener-Weinberg).

What prompted it [R]: W1 reaches the band [0.6, 1.7] m_R only through the strong-coupling asymptote, and never
m_R itself, because "the 128-scalar sector sets the GW scale as much as the gauge loops do"
(N/gauge_loop_so77_2026-11-05/REPORT.md l.20, l.25, l.221-222); "Either the content below the boundary changes,
or the type-II boundary is untied from Lam_b" (N/outside_dynamics_brief_2026-11-08/BRIEF.md l.374-375); the
Higgs Parity note recorded that "the gauge-loop notes have no two-step run ... I do not propose one"
(N/higgs_parity_scoping_2026-11-12/NOTE.md l.320). That was an expectation. This note replaces part of it with
a computation; the part about a tuned benchmark is item 7 of section 5.2.

## 2. S1 Admissibility

- The corrected J2 admits SU(4) broken at any M_C >= m_R on the data line, parity kept. "No position is taken on
  one step against two" [R: N/dynamics_blueprint_2026-10/SPEC.md l.311-312, in the 12 Nov addition to J2, which
  is marked there as unrefereed and applied at the author's instruction]. The triplet content is strict K2's
  minimal G_3221 content [R: N/obstruction_audit_2026-10-28/NOTE.md l.182, l.226-231]. So P-2step and P-content
  are admissible.
- The breaker is not free. No menu field breaks SU(4) alone [R: obstruction audit NOTE.md l.223-225]. A (15,1,1)
  is a declared extension whose orbit is "a W1-type premise again" [R: N/outside_dynamics_brief_2026-11-08/
  BRIEF.md l.340-341]; the W_B holonomy enters the colour half of the vacuum bit "as topology"
  [R: N/kk_repair_2026-09-27/SYNTHESIS.md l.100] and costs 4 to 11 declared items [R: N/joint_package_k2_2026-10-15/
  NOTE.md l.525]. Either way the colour half of input (i) is moved, not removed.
- P-B1' is a declared premise. The record does not say whether a norm-only quartic on the light 20 at
  Lam_b <= M_C follows from B1 on the full content.
- The breaker against B3 and B1' [A, referee S11; not computed]. An elementary breaker with a vev at M_C gives
  the light 20 tree-level masses through its portals, and above M_C the breaker and the (10,1,3) share SU(4), so
  those portals have additive gauge terms. P-B3 below M_C is then a tuning of each light mass against M_C^2, not
  a symmetry, unless M_C is itself transmuted. P-B1' at Lam_b <= M_C is a statement about the theory after
  matching at M_C. The record has no number for either.
- Not assessed: the masses the breaker leaves to the coloured parts of the (10,1,3) and (15,2,2); the fermion
  mass relations with the (15,2,2) at M_C ("The ratios b/tau, s/mu and d/e need the (15,2,2) with its own
  Yukawas", R_record.txt R3.d); whether the reduced carrier (1,1,3)_2 inherits B2's standing; the 11 Nov Z_3 on a
  two-step chain. Monopoles: the record's 27 Sep two-step candidate has "monopoles at about 1e16 GeV that must
  be inflated away" [R: R_record.txt l.149].

## 3. S2 The record

Reader R's classification of the gauge-loop line's failures [R: R_record.txt S2], with what this note adds:

| W1 / GL failure | Record's class | On the two-step content |
|---|---|---|
| Scale; Landau pole | content-driven | LOST inside variant (a), for the model without a light doublet [C: TS-N2]: scalar loops are at most 37 % of B on controlled points (W1: 54 %); pole of the 20-scalar flow 10-50 e-folds above Lam_b. Above M_C the content changes and no pole was computed |
| Light Higgs (norm portal) | structural | STAYS [C: TS-N2]: doublets at 0.06-1.2 M_WR on the grid |
| Sign (ii) | structural (GL-S theorem) | STAYS [C: TS-N2]: the top column is the heavier one, or the two tie |
| Sign (iv) | content-driven | no object below M_C; replaced by the declared split "coloured parts at M_C" [R] |
| Delta_L tied to v by parity | structural | STAYS [C]: Delta_L at 0.10-1.25 M_WR; tree mass^2 positive everywhere, one-loop negative at 6 points |
| Neutrinos, leptogenesis | scale- and content-driven | not run; below the one-step corner y_nu = h_t is lost, section 7 |
| Origin of B1, B3 | structural | STAYS; B3 is a larger tuning at lower m_R [R] |

The record's passes and fits sit at m_R = 4.5e13 GeV x (1-1.7). Below that only Test S-nu's searches reach,
down to W_R masses of about 1e13 GeV [R: R_record.txt l.546-549]. Lower bounds found in the repository: m_R
above about 1e10 GeV (the FIT label); type-I seesaw "dead" at M_N <= 2.5e10 GeV unless y_nu is 5e-5 to 6e-3 with
the Yukawa relations lost [R: R_record.txt R4]. A leptogenesis bound m_WR above about 1e11-1e12 GeV for
hierarchical neutrinos is one literature line in an agent file, not a record result.

## 4. S3 The literature

Reader L, 12 Nov, standard physics search terms only [L: L_literature.txt]:

- The only Gildener-Weinberg analysis of a left-right model found is for the doublet content (Holthausen,
  Lindner, Schmidt, arXiv:0911.0710). No radiative-breaking analysis of the triplet content was found. Not
  finding one is not proof that none exists: nine named items were not read (L_literature.txt l.672-675),
  among them Rothstein 1991, described there as the full one-loop equations with Delta_L and the Majorana
  couplings, and two papers on scale-invariant models.
- Tree level, triplet model: rho_2 > 0 gives the neutral vacuum, rho_3 > 2 rho_1 gives parity breaking
  (arXiv:1811.06869, 1907.07153); a norm-only quartic sits exactly on both boundaries. The pure-gauge term of
  16 pi^2 beta(rho_2) is 3 g_R^2 (g_R^2 - 4 g_BL^2) (Chauhan, Dev, Mohapatra, Zhang, arXiv:1811.08789).
- The portal alpha_1 has an additive 6 g_R^4 in its beta function, rho_1 has 3 (3 g_R^4 + 4 g_R^2 g_BL^2 +
  2 g_BL^4): the two run apart at leading order.
- The closest published idea for a light Higgs from a norm-only quartic is "Custodial Naturalness" (de Boer,
  Lindner, Trautner, arXiv:2407.15920). For a Standard Model singlet charged under a U(1)_X it needs equal
  charges for the Higgs and the breaking field and, with the kinetic mixing set to zero at the Planck scale,
  |q^{B-L}| < 3/8. By analogy a triplet of charge 2 lies outside that window; the paper treats a singlet, and
  the analogy was not computed.
- Published SO(10) chains through G_3221 with parity: M_R = 10^10.5 to 10^13.7 GeV (Bertolini, Di Luzio,
  Malinsky).

## 5. S6 Numbers

Both tests ran because S1-S3 left the proposal alive and the direction was not in the record for the reduced
carrier.

### 5.1 Test TS-N1: which direction has the largest tr M_V^4. N1-NEUTRAL

[C: numbers/tsn1_direction_run1_output.txt]

- tr M_V^4 (NEUTRAL) = 2 g^4 + 4 (g^2 + g_B^2)^2; tr M_V^4 (charge-breaking) = 8 g^4 + 4 g_B^4. Difference
  2 g^2 (4 g_B^2 - g^2). This is the record's 2y(6x - y) for the decuplet with g_B^2 = (3/2) g_4^2
  [R: N/gauge_loop_so77_2026-11-05/phase0/P0_RESULTS.md l.53-55], and the same combination as the published
  beta(rho_2) term.
- At all 15 coupling sets of the line (m_R = 1e6 to 4.518e13 GeV, at mu = m_R and at mu = M_C) the maximum over
  the unit sphere is the NEUTRAL value, 300 of 300 starts, 4 massless vectors. Margin 4 g_B^2 - g^2 = +0.56 to
  +1.64.
- Controls: a tie at g_B^2 = g^2/4 and a reversal at g_B^2 = g^2/8, as predicted.
- Deviations: the ascent uses one of the two implementations (the other is used at the named points and at 20
  random points per set); the corner 4.518e13 GeV has no row at mu = M_C.
- Scope. This is the leading-log statement: whose quartic vanishes first. It is not the statement that the
  one-loop potential without a run prefers NEUTRAL. It does not (5.2 item 6).
- [A] Given g_L = g_R and 1/g'^2 = 1/g^2 + 1/g_B^2, the condition 4 g_B^2 > g^2 is sin^2(theta_W) > 1/6 at the
  scale m_R. The Standard Model one-loop running of the measured couplings satisfies it at every scale above M_Z
  (0.231 at M_Z, rising), assuming no new charged states below m_R.

### 5.2 Test TS-N2: the full one-loop flow. TSN2-HEAVY-DOUBLET

[C: numbers/tsn2/TSN2_REPORT.txt; tables in tsn2_analyze_run1_output.txt]

Engine: the record's `betacore.py`, unchanged, on a new model file; 27 quartic invariants by three counting
methods (15 with parity, the literature's count, by two). Checks C1-C5 passed before any grid point; C3
reproduces all 61 monomials of the five published beta functions. Grid: 4 values of m_R x 6 of lam_N x 6 of f x
2 patterns x 3 of y_nu = 864 points, all solved, Lam_b iterated until M_WR = m_R within 0.2 %. The frozen rule
was applied as frozen (referee, s.5).

1. **First flat direction.** NEUTRAL at 864 of 864 points (the tree quartic with running couplings).
2. **Scale and control.** 720 points are CONTROLLED by the frozen rule (all with lam_N <= 0.3; lam_N = 0.6
   fails tree unitarity). Scalar loops are at most 37 % of B. Lam_b/M_WR by lam_N: 1.8-3.5 (0.003), 2.7-8.1
   (0.01), 6.5-100 (0.03), 112-3.3e5 (0.1), 1.4e4-3.7e9 (0.3). ln(Lam_b/mu*) is 40 to 125 times lam_N for
   lam_N <= 0.1.
3. **No light doublet on the grid.** Tree m^2 = alpha_1(mu*) v^2/2 for the lighter doublet, and alpha_1(mu*) is
   0.34-1.02 of its boundary value 2 lam_N on CONTROLLED points. The lighter doublet sits at 0.115-1.24 M_WR
   (tree), 0.059-1.22 M_WR (one-loop Hessian). Along f = 0 to 0.8 its mass^2 never changes sign on any of the
   144 lines; on CONTROLLED points it falls to 0.61 of its f = 0 value at most (tree).
4. **Sign (ii).** For y_nu > 0 and f > 0 the column of Phi coupled to top and nu^c is the heavier doublet at 480
   of 480 points. For y_nu = 0 or f = 0 the two columns tie exactly.
5. **Delta_L.** Tree mass^2 positive at all points, 0.10-1.25 M_WR: neither light nor decoupled. One-loop
   mass^2 negative at 6 points (lam_N = 0.003, pattern D, f = 0.8).
6. **Short runs: the neutral point is not the one-loop vacuum.**
   - delta_R^{++} is tachyonic in the one-loop Hessian at 60 points: 57 at lam_N = 0.003 with f >= 0.4-0.6 and 3
     at lam_N = 0.01 [C: TS-N2]. At f = 0 the finite one-loop terms already remove 81-92 % of its tree mass^2 at
     lam_N = 0.003: the gauge loops' own finite part does most of it, the Majorana loop the rest.
   - Depth of the one-loop minimum along three rays [C: referee, working/referee_ts/ref_depth_run1_output.txt;
     validated against the engine's B at all points and against the agent's exploratory depths at one point;
     unrefereed]. The charge-breaking ray is deeper than NEUTRAL at 144 of 144 points with lam_N = 0.003, f = 0
     included, and at 6 of 144 with lam_N = 0.01; at none with lam_N >= 0.03. Reason [A, referee]: tr M_V^4 is
     larger on NEUTRAL, but its vectors are heavier, so its vev is smaller; with no tree quartic the vector loops
     alone make the charge-breaking ray deeper by about e^0.7.
   - Limits of the depth check: three rays; scalar loops omitted on two of them; whether the charge-breaking
     minimum is itself stable was not checked.
7. **The doublet-mass repair (item e of the frozen protocol).** The record's criterion for a doublet tuned
   light with the portal K kept is 4 (Lam_h - K^2/4B) > 0. On CONTROLLED points [C: TS-N2 item e; referee's
   ref_ranges]:

   | lam_N | 4 (Lam_h - K^2/4B) | positive at | Lam_b/M_WR |
   |---|---|---|---|
   | 0.003 | +0.0021 to +0.0034 | 144 of 144 | 1.8-3.5 |
   | 0.010 | -0.0025 to +0.0033 | 136 of 144 | 2.7-8.1 |
   | 0.030 | -0.100 to -0.040 | 0 of 144 | 6.5-100 |
   | 0.100 | -1.24 to -0.68 | 0 of 144 | 112-3.3e5 |
   | 0.300 | -3.46 to -1.51 | 0 of 144 | 1.4e4-3.7e9 |

   This is a formula, not a matched Standard Model quartic, and no run with a mass term was made. With the depth
   condition of item 6 and variant (a) added, 99 points are left, all at lam_N = 0.01 with Lam_b/M_WR = 2.7-3.5.
   So "the scale failure is lost" and "the doublet can be tuned light by a mass term" hold at disjoint grid
   points.

Deviations of the test that bear on these items (all ten are in the report, s.5.4): the coded Yukawa is the
single SU(2)_R-invariant coupling without Phi-tilde, so the other column couples to b^c and tau^c with the same
h_t and y_nu; f and y_nu are values at m_R, with f = 2 Y_Delta in the usual normalisation; CONTROLLED was
counted with tree masses (720) and with the one-loop Hessian (660); the Landau pole is the scale where a
coupling passes 100.

Outside the frozen rule (exploratory, cannot change the word): for f beyond 0.8 on 16 lines, NEUTRAL or the
solution is lost at f = 0.9-1.3; at the last NEUTRAL point of each line the doublet still has at least half its
f = 0 mass^2. One solved point beyond that has a negative doublet mass^2 (m_R = 3.162e13 GeV, lam_N = 0.01,
pattern S, f = 1.4), where Delta_L is at -1.08 v^2: not a vacuum.

### 5.3 My checks of the decisive lines

[C: numbers/tsn2_main_session_check.py -> tsn2_main_session_check_run1_output.txt; reproduced by the referee's
ref_ranges.py]

- From the published gauge terms alone, by hand, at the first grid point (m_R = 3.236e10 GeV, lam_N = 0.003,
  f = 0): ln(Lam_b/mu*) = 0.1658 against the run's 0.1661; alpha_1(mu*) = 0.00542 against 0.00541.
- The agent's records give m^2(lighter doublet) = alpha_1(mu*)/2 at all 864 points, NEUTRAL first at 864, and the
  top column heavier at 480 of 480.
- Variant (a), Lam_b <= M_C on the record's two-loop line. This count is post hoc and outside the frozen rule.
  It is satisfied at every point with lam_N <= 0.03 for m_R <= 1e12 GeV, and at no point for m_R = 3.162e13 GeV,
  the only grid value near the scale of the record's fits (there M_C is 1.7 m_R and the shortest run already
  gives Lam_b = 2.1 M_WR). CONTROLLED and inside variant (a): 456 points (414 with the one-loop Hessian),
  Lam_b/M_WR = 1.77 to 4.05e6. With NEUTRAL also deeper than both other rays: 342 points, Lam_b/M_WR = 2.73 to
  4.05e6. The upper figure is the grid's largest value, not a bound; the bound is M_C/m_R. M_C is taken from the
  two-loop line and the couplings at m_R from one-loop running; the counts at the edges depend on that mix.
- Not checked by me, nor by the referee: the engine's code; the one-loop Hessian. The engine's terms with
  Delta_L couplings and with f, y_nu have no check against a published equation: C3 sets them to zero. So sign
  (ii), the f-dependence of the doublet mass, the Delta_L mass and the 60 saddle points rest on the engine and
  its internal checks (C5) alone. A partial external check [referee S5, its arithmetic]: the engine's
  Majorana term in B matches the -8 f^4 of Dev, Mohapatra, Zhang (Eq. 6) for three degenerate families.

### 5.4 Why the doublet is heavy

[A, from the published coefficients and C3] A flat direction along Delta_R needs rho_1 -> 0. The pure g^4 terms
that take 2 rho_1 to zero are 3 + 4x + 2x^2 = 7 to 15 times the g^4 term of alpha_1 (x = g_B^2/g^2). So when
rho_1 reaches zero the portal alpha_1 is still close to 2 lam_N, and the bidoublet gets m^2 = alpha_1 v^2/2.

Sending lam_N to zero does not give a controlled light doublet. The run shortens in proportion to lam_N, so
alpha_1(mu*) stays at 0.87-0.94 of 2 lam_N (f = 0, lam_N = 0.003) and the tree mass^2 falls linearly. What
remains is the finite one-loop term, which at f = 0 lowers the doublet's mass^2 by 5-6e-4 v^2 whatever lam_N is
[C: grid records, referee's ref_ranges]. The additive 6 g_R^4 term lowers alpha_1 towards the infrared; from a
zero portal it gives a negative one, as in the record's GL-O. This is the record's norm-portal failure on a
different content.

## 6. What changed against my expectations

- I expected the scale failure to be content-driven. It is, inside variant (a) and for runs longer than about
  half an e-fold.
- I guessed that a Majorana coupling near 0.5 might cancel the gauge splitting and leave a light doublet. It
  does not. Inside the grid the mass^2 falls by at most 39 % at tree level on CONTROLLED points (to 0.29 of its
  f = 0 value at worst with the one-loop Hessian, at a point that is already a one-loop saddle), and beyond the
  grid the neutral vacuum is lost first.
- I had called sign (ii) "conditional rather than structural" below M_C. The computation supports the weaker
  half only: with y_nu = 0 the sign is undetermined (an exact tie), and any y_nu > 0 decides it the wrong way.
- The first version of this note said the neutral vacuum is selected "anywhere from 2" times M_WR, gave the
  doublet-mass repair as available, and had the sign of the lam_N -> 0 argument backwards. The referee corrected
  all three (M1, M3, M4).

Priors against outcome. Scoping: TS-RAISES-COUNT 40 % (the largest). TS-N1: N1-NEUTRAL 85 %. TS-N2:
TSN2-HEAVY-DOUBLET 30 % (the largest), TSN2-CONTROLLED 25 %.

## 7. S4 The count

Units: the crux table's inputs (i)-(vii) and theta-bar, and the gauge-loop premises B1-B3. [I] throughout; the
table is the referee's (M2), checked by me against the lines it cites.

| Item | Change | Net |
|---|---|---|
| (i) weak half | set by the loops given B1', B3, lam_N, Lam_b, where the run is long enough (5.2 item 6) | 0 |
| (i) colour half | moved to the breaker's orientation; the entry stays | 0 |
| (ii) | stays (TS-N2: wrong way or a tie) | 0 |
| (iv) | no object below M_C; replaced by the declared split "coloured parts at M_C" | 0 |
| (v) m_R/Lambda | reappears as B3 ("W1 R7, 'removes the m_R/Lambda tuning of (v)', is contradicted", N/b3_origin_scoping_2026-11-11/working/DISPOSITIONS_B3.txt l.22); a larger tuning at lower m_R | 0 |
| (v) v/Lambda | stays: it is the declared doublet mass | 0 |
| (vi) | the relation y_nu = y_t is lost anywhere on the line below the one-step corner [I, from R_record.txt R4]; no new entry | 0 |
| B1' | declared premise on the light 20 | +1 |
| lam_N | declared number (it sets m_R/Lam_b; nothing in the crux table is traded for it) | +1 |
| Lam_b | 0 if tied to M_C | 0 to +1 |
| SU(4) breaker | (15,1,1) with its orbit and potential, +1 at least; the W_B sector 4-11 | +1 |
| M_C | 0 if a unification premise fixes it (that premise is then declared) | 0 to +1 |
| non-norm portal | needed with the doublet mass for Lam_b/M_WR > 8 (5.2 item 7); the record's working version on the Pati-Salam content took three declared quartics | 0 to +3 |

Net against the crux table: +3 at the least (B1', lam_N, the breaker); +5 with Lam_b and M_C free; +1 to +3 more
for a light doublet at any hierarchy above 8; more with the W_B sector. The doublet mass is not in this sum: it
is the crux table's second tuning of (v). Nothing is removed that is not re-entered.

## 8. S5 Genericity

Generic. The 20-scalar content is the textbook minimal left-right model with triplets, the G_3221 reduction of
the content the record calls "B0 itself" [R: N/safe_ps_full_2026-11-02/REPORT.txt l.368, said of the decuplet
content]. What the computation takes from the fibre is the Pati-Salam group, exact parity and g_L = g_R. The
direction result of TS-N1 holds for any such model with sin^2(theta_W) > 1/6.

## 9. S7 What would reopen it

- A reason for alpha_1(mu*) to vanish, that is, for the bidoublet to be a pseudo-Goldstone field of the quartic.
  The published mechanism (Custodial Naturalness) is for a singlet and, by analogy, excludes charge 2. The
  record has closed the gauge-Higgs and pseudo-Goldstone routes on its own content
  [R: N/order_parameter_check_2026-11-09; not reopened here]. I see no version that the content admits.
- A doublet breaking field (chi_R instead of Delta_R) is K2' and was closed by the author on 12 Nov. Not
  proposed.
- One corner the grid leaves unexamined [referee S13]: lam_N near 0.01 with a declared doublet mass. There item
  e runs from -0.0025 to +0.0033 and brackets the Standard Model quartic's value 0 at 3.2e10 GeV. Its limits:
  Lam_b/M_WR is 2.7-4.7, so nothing of the scale failure is lost; the depth margin over the charge-breaking ray
  is e^-0.3 to e^-0.5 at f = 0; sign (ii) stays; lam_N would be fitted to M_h, so no count falls. Not proposed
  as a continuation.
- No continuation is proposed.

## 10. Limits

- One loop; one bidoublet; no thresholds at M_C or at the heavy scalars; nothing above Lam_b is modelled.
  Variant (b) was not computed. No run with a doublet mass term was made.
- At the short end the "boundary" is not above the spectrum: v/Lam_b = 0.69-1.37 and M_ZR/Lam_b = 0.54-1.10 at
  lam_N = 0.003; 0.30-0.94 and 0.23-0.82 at 0.01 [C: referee's ref_ranges].
- lam_N below 0.003 was not run. The grid's f = 0 points extrapolate to a zero of the one-loop doublet mass^2
  near lam_N of about 6e-4. There Lam_b is below v, delta_R^{++} is tachyonic at one loop and the
  charge-breaking ray is deeper (5.2 item 6), so it is not a light doublet of this vacuum.
- The Phi-tilde Yukawa and misaligned Majorana couplings were not included.
- Reader L read most equations through an HTML converter. The five beta functions used were then reproduced
  independently by the engine (C3), with every Delta_L coupling and f, y_nu set to zero. That confirms the
  transcription for those five and nothing else (5.3).
- Neutrino masses and leptogenesis on the line were not computed.
- The depth comparison of 5.2 item 6 and the recount of section 7 are the referee's and have no referee.

## 11. Referee read and proposed record lines

Referee: `working/referee_ts.txt`; dispositions: `DISPOSITIONS_TS.txt` (takes precedence over this note).

Applied on 12 Nov at the author's go-ahead ("Apply them"), as dated annotations placed after the sentences they concern; no original sentence was deleted. The wording as proposed:

- N/higgs_parity_scoping_2026-11-12/NOTE.md l.307-320: add "Run on 12 Nov (N/gl_two_step_scoping_2026-11-12):
  TS-RAISES-COUNT, refereed. Inside Lam_b <= M_C and for runs longer than half an e-fold the scale failure is
  lost on 20 scalars; the light Higgs and sign (ii) are not; net count +3 at the least."
- N/outside_dynamics_brief_2026-11-08/BRIEF.md s.8.5: add the same pointer after "Either the content below the
  boundary changes".
- N/gl_mechanisms_2026-11-06/NOTE.md: one line in the list of follow-ups.
