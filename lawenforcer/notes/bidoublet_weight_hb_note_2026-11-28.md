# Scoping HB: can the geometry fix the bidoublet's weight pF? (28 Nov 2026)

Brief: `BRIEF_HB.txt`. Predictions: `PREDICTIONS_HB.txt` (written before any structure was computed; not edited after).
Scripts and outputs: `working/`. Unrefereed, single agent. Labels as in the brief.

## Short answer
- **No. The geometry does not fix pF.** The rotated square (sqrt(a) Q10 + sqrt(lam) Q126)^2 gives the record's boundary
  with pS = lN and portals 1, but pF/lN = (a/lam)(Z126/Z10)^2: two free ratios, one in the potential, one in the
  kinetic term. Spin(6,4) fixes neither; any structure that fixes both together gives pF = 1, which fails.
- One structure gives a number in the window: the fibre's own (DeWitt-induced) norms on the 10 and the 126 squared,
  with the spinor norm as kinetic term, give **pF = 1/4** exactly (self-dual 5-forms are counted twice) [C]. Sign right,
  portals 1 at the edge. **It does not count:** nothing says the potential must use the fibre norm and the kinetic term
  the spinor norm (swap them: pF = 4; use one for both: pF = 1); my list of 35 entries puts 6 values inside F1, as many
  as chance predicts (6-7); 1/4 also comes out of n = 4 and lambda = -1/2 three ways, with no mechanism.
- PQ: the square at its edge (b = 0) forbids b84 as well as b86 [C, new], so both stay declared and break the principle.
- Also needed: Test BS's sextet convention for a second sextet T10 (at weight pF), which H_b and Test WR do not contain.
- Count: T_hard stays 7 (at best a swap). Grade: CLOSED as a derivation; prior that a real link exists about 2 %.

## T0 Record check

**Why "the Higgs is the metric section" died** (three independent reasons, all in the record):
- Spin and propagation: "the metric section is spin-2 geometry, not a scalar; the actual propagating Higgs is
  reassigned" [R: audits/PROGRAMME_STOCKTAKE_v94_2026-06-26.md l.101]; "the metric section is a non-propagating order
  parameter", a different field from the propagating doublet [R: _2026-06-29.md l.138-141].
- Scale: the metric VEV is O(1) in Planck units; making it set v needs a suppression of its R^4_- coupling to matter,
  which the paper's own later text contradicts [R: audits/VERIFICATION_LEDGER_2026-07-16.md l.312-314].
- Ghosts: the four negative directions (h_0i and the conformal mode) are where the bidoublet's SU(2)xSU(2) acts;
  making them physical makes ghosts, removing them removes the group [R: planck_line_scoping NOTE l.38 (P2), l.124-126,
  E5 l.143-144; DISPOSITIONS_PL l.24-25 corrects P2's null-direction wording]. Soldering as a field theory: every
  Lorentz-covariant form on V is indefinite, so a kinetic term for the soldering gives ghosts or charged spin-2
  [R: soldering_2026-10/NOTE.md l.231-235]; light extras UNSUPPLIED/TUNED, route CLOSED [R: l.513-518]; the
  "geometric Higgs" (image of the conformal mode) comes tied to the PS-breaking vev and "only a free normalisation
  fixes the ratio of the two scales" [R: l.245-250]. No Lorentz-equivariant soldering T* -> Sym^2 T* exists (Schur);
  so(4) soldering CLOSED [R: so4_soldering_2026-10-12/REPORT.md l.3, l.86].
  The last point already answers the author's question in one form: when the record did tie Phi to the metric, the
  normalisation of Phi against the rest was free.

**What survives** (item 2): V = Sym^2 T* with the DeWitt form at lambda = -1/2 has signature (6,4); V_- =
span{h_0i, g}, G negative definite there [R: so4_soldering REPORT l.63-65]; the eigenvalues against the observer's
majorant are exactly +-1 only at lambda = -1/2 [R: RESULTS_2026-09-18_qg_tests.md l.60]; the four minus signs are
the shifts and the conformal mode, which is why the compact part is SO(6)xSO(4) and not SO(6)xSO(3) [R: soldering
NOTE l.193-200]. Recomputed here (T1, Part A). Phi in the 10 and Delta_R, Delta_L, Sigma, sextet in the 126 of
Sym^2(16) [R: DISPOSITIONS_RF_TD l.6-10; rf_build_output].

**Earlier attempts at the 10-vs-126 weight** (so only what is beyond these is new):
- Contour convergence: "Phi's wave-function weight relative to the 126 is not fixed. The 126 and the 10 are separate
  irreducibles, so each has its own invariant kinetic normalisation" [R: contour_quartic_check NOTE l.48-50].
- Fibre-group start: Phi's weight in the same norm is a choice the group does not make [R: fibre_group_start NOTE
  l.48-50]; start-origin round: "the hardest part is Phi's weight relative to the triplets ... different irreducible
  pieces of every natural structure (the 10 and the 126 of the fibre ...)" [R: start_origin_round NOTE l.33-35].
- RF: pF/lN free = "a/lambda, and Z10/Z126" [R: rotated_form_rf NOTE l.135]; corrections SF-RF-1..5 [R:
  DISPOSITIONS_RF_TD l.12-33].
- SQ: real-fibre form-weighted square is (A - F - S)^2; rotated version gives pF = a/lambda free, a swap; Casimir
  weights a chance-level coincidence; Fierz factor 1 [R: DISPOSITIONS_SQ l.9-13, l.32-40; SQ NOTE l.100-117].
- Check ST: the tie pS = lN is a number swapped for a condition, count 7 [R: DISPOSITIONS_ST l.50-53, l.90].
- LG: gravity's rank-one square has weights xi_i, a swap [R: DISPOSITIONS_LG l.20-21]. Scan: background rate
  [R: DISPOSITIONS_SCAN l.32-33]. Entry spec S3-S7 [R: SPEC_ENTRY.md l.52-95].
Nothing in the record computed the ratio of the fibre-geometric (DeWitt-induced) norms to the spinor norm on the 10
and the 126, the conformal-mode weight as a candidate for a/lambda, or the PQ consequence of the edge b = 0. Those are
graded below.

## T1 The mapping RF-a -> (sqrt(lN) A + sqrt(pF) F + sqrt(pS) S)^2
Script `working/hb_core.py`, output `working/hb_core_output.txt` (one process, threads 1). All four T1 predictions
(M1-M4) held.

**Part A, the fibre** [C, l.3-12 of the output]. Against the observer's Frobenius majorant the DeWitt form G_lambda on
Sym^2 R^(3,1) has eigenvalues +1 (x6) and -1 (x3) plus 1 + 4 lambda on the conformal mode; V_- = span{h_0i, eta};
signature (6,4) for lambda < -1/4. The 4 negative eigenvalues are equal only at lambda = -1/2, and only there is
dim[so(G) & so(majorant)] = 21 = so(6)+so(4) (18 = so(6)+so(3) at -1, -0.75, -0.4, -0.3). Lorentz-invariant for every
lambda. So the record's statements hold, and they say something limiting: **lambda is used up in making the compact
symmetry so(6)+so(4)**; at lambda = -1/2 G is the standard (6,4) form, with no number left over to fix a ratio.

**Part B, the map** [C, l.15-60].
- Built again on its own: Cl(6,4), one invariant Hermitian form on the 16, Casimirs 2.25 (10) and 6.25 (126),
  Q10 + Q126 = Tr X, charge conjugation C with symmetric chiral blocks for rank 1 and rank 5.
- PS content in canonical (U(16)-weight-1) fields: N10 = F + |T10|^2, N126 = A + S + |T126|^2 exactly; Phi lies wholly
  in the 10 and Sigma wholly in the 126, so no Clebsch factor (projectors idempotent on the LR pieces).
- With kinetic term Z10 N10(d) + Z126 N126(d), (sqrt(a) N10 + sqrt(lam) N126)^2 is identical to the record's form with
  lN = lam/Z126^2, **pS/lN = 1, sAS = 1, sAF = sFS = c/(2 sqrt(a lam)) (1 only at the edge), pF/lN =
  (a/lam)(Z126/Z10)^2** (checked at Z126/Z10 = 0.615: 0.1136). So pF = a/lam holds only if Z10 = Z126, i.e. if the kinetic
  term is the U(8,8) form Tr S S^dag or one common normalisation is declared. CQ (NOTE l.48-50) already found Z10/Z126
  free; here it enters squared.
- Sextets: T126 goes with Delta at weight lN (as in H_b); **T10 goes with Phi at weight pF**, a second sextet H_b does
  not contain (RF NOTE l.137 already said this). Spin(6,4) does not allow dropping it. The WR window was measured
  without it; BS2(a) (two sextets) moved M_WR by +19.7 % [R: DISPOSITIONS_BS l.13-15].
- Rotation conventions: under hbar Sbar h, Q10 -> N10 and Q126 -> N126 exactly. Under S -> U S U^T, U = diag(1, i), the
  images on the LR block (Phi, Sigma) and on the decuplets are unchanged; **only T10 and T126 swap** (overlap 0). So
  SF-RF MINOR does not move pF, only which sextet sits with Phi.
- No rotation: Q10 = |T10|^2 - F, Q126 = A + |T126|^2 - S, so the real-fibre square is (sqrt(lam) A - sqrt(a) F -
  sqrt(lam) S)^2 (SQ C2): wrong portal signs. The positive square exists only after the rotation, which is a premise.
- Conditions for pF = a/lam with unit portals, collected: (1) G_L = Spin(6,4), bounded on the real fibre, rotated
  (P-RF); (2) square of one form, at the edge c = 2 sqrt(a lam), b = 0 (SF-RF-2); (3) Z10 = Z126; (4) T10 present at pF;
  (5) Test BS's sextet convention for both sextets, else the gauged Z_3 collapses everything to (Tr X)^2, pF = 1
  (SF-RF-3; S6); (6) PQ terms declared outside the principle (T3); (7) B3 separately (boundedness allows masses).

## T2 Structures, predictions, look-elsewhere
Predictions frozen 09:56:55Z (`working/FREEZE_HB.txt`, sha256 4a36b51d...); scored by `working/hb_lookelsewhere.py`
(output `hb_lookelsewhere_output.txt`). Windows at pS = 1 from WR (unchanged at 10:29 and re-read at the end):
F1 0.225-0.315, R-STANDING 0.188-0.325, R-FLAGS 0.125-0.438.

**(i) Fibre-induced norms against the spinor norm** [C, B1-B2]. With H_a = Tr(B_a S), Delta_A = Tr(B_A S) built from
one C: Q10 = G10/16 and Q126 = G126/32 on the real fibre, where G10 = sum eta_a |H_a|^2 is the DeWitt form and G126
the canonically induced form on Lambda^5 V (1/5! convention, all 252 index sets) restricted to the 126; both
Spin(6,4)-invariant (3e-15, 4e-14), **same relative sign (+)**. On the compact side sum |H|^2 = 16 |S|^2 on the 10,
sum_252 |Delta|^2 = 32 |S|^2 on the 126: the factor 2 is the self-dual pairing (252 sets span only 126 dimensions).
Hence:

| variant | pF/lN | score |
|---|---|---|
| i-a potential (G10 + G126)^2, kinetic spinor norm | **0.25** | F1 hit |
| i-b 126 independent sets | 1 | miss |
| i-c no 1/5! | 1.7e-5 | miss |
| i-d reversed (potential spinor, kinetic fibre) | 4 | miss |
| i-e one norm for both | 1 | miss (S3-c) |

i-a is exact and convention-free given the assignment, but the assignment is the whole content: in canonical fields
only the product (a/lam)(Z126/Z10)^2 is physical, and i-a amounts to declaring that the potential sees the fibre norm
and the kinetic term the spinor norm. No principle in the record or here selects that mixture; the reverse gives 4.
The old metric-section picture does not supply it either: when Phi was tied to the metric (soldering) its
normalisation against the rest was free (soldering NOTE l.245-250). [A]

**(ii) Clebsch / Sym^2(16)** [C]. (Tr X)^2: pF = 1 (= SQ's Fierz factor 1). Casimir-weighted form squared: 0.1296
(R-FLAGS edge); sqrt-Casimir weights: 0.36 (R-FLAGS only; SQ's SO(10) point); inverse: misses. Composite psi psi^T:
(Tr X)^2, pF = 1.

**(iii) Gravity only on the 10.** A scalaron/conformal exchange that sees Q10 only gives a Q10^2 term with no Q10 Q126
portal: not a square (sAF = sFS = 0), weight a free xi. Coupling to both: weights xi_i (LG S1), a swap; conformal xi
for both: pF = 1. The conformal mode alone is one of Phi's four real directions, not an so(4) invariant. FAIL. [A]

**(iv) Conformal-mode weight.** Of 11 pre-registered functions of n = 4, lambda = -1/2, three give 1/4 (lambda^2,
(1+lambda)^2, 1/n), two give 1/3. No mechanism: Part A shows lambda is spent on the compact symmetry, and a
Spin(6,4)-invariant ratio of Q10 and Q126 cannot depend on it (G126 is built from the same G). [C + A]

**(v) Dimensions / group theory.** sqrt(10/126) = 0.282 (F1; no structure produces a fourth root of dimensions);
the PS Casimir point 0.23 (F1; already chance-level in DISPOSITIONS_SQ l.28-29, 39-40); 0.169, 0.4, 0.16 R-FLAGS only.

**(vi) Others.** Weyl/Wick phases have unit modulus (no magnitude); HKT coefficient 1; Yukawa-induced weights free
(swap); Planck value / Lambda_b gives no O(1) number.

**Look-elsewhere** [C]. 35 entries, 21 distinct values, 10 equal to 1. F1: 6 hits (i-a, three from (iv), sqrt(10/126),
PS Casimir); the scan's background scaled to F1's log half-width (0.168, x16.8) expects 6.2-7.1 chance hits (2.9-9.8
with the list); R-STANDING 6 observed vs 10-11.5; R-FLAGS 13 vs 23-26. Against a log-uniform spread of the list's own
values the in-window count is high (6 vs 1.1), because the building blocks (1/2 from lambda, from n = 4, from
self-duality) make 1/4 everywhere; that clustering is what produces the hit, not the window. Simple fractions in F1:
1/4, 2/7, 3/10 (q <= 10). And 1/4 sits on F1's lower grid edge at pS = 1 (f0250_s1000: WORKS-STANDING, margin +0.386,
M_h +0.89 GeV above H_b; wr_table.txt l.54), measured without T10. **No hit counts.**

| condition for i-a to count | status |
|---|---|
| mechanism giving the square with this ratio | none (assignment of norms declared; reverse gives 4) |
| right sign | yes [C] |
| unit portals | only at the edge: a condition (SF-RF-2) |
| S5 PQ items | fails: b86 and b84 forbidden (T3) |
| S6 Z_3 / sextet convention | only under BS's convention, extended to T10 |
| S7 / B3 | not supplied (masses allowed) |
| strict K2 | no conflict |

## T3 The PQ couplings b84, b86
- b86 (R R~ P S): forbidden by every Spin(6,4) form [R: SF-RF-1].
- b84 (R R~ P P): RF found it only in the tied form RF-a' with |e|^2 <= lam b [R: RF NOTE l.112-116]. **New [C, B5]:
  at the square's edge with b = 0 it must vanish.** On the null set s = sqrt(a) Q10 + sqrt(lam) Q126 = 0 the untied term
  2 Re(e Q126 P10) gives V = -1.17 (phase chosen); the tied term 2 Re(e~ s P10) gives V = s^2 + 2 Re(e~ s P10) < 0 just
  off it (V = -1.3e-2 at |e~| = 0.01; two witnesses). V is a homogeneous quartic, so it is unbounded below.
- So the square of one form forbids both PQ couplings the light Higgs uses. They must stay declared, and declared terms
  break Spin(6,4) explicitly (they act on Delta_R and Phi, not on whole Spin(6,4) pieces), so the principle covers only
  the PQ-neutral part of the start. A gauged or form-based principle forbids them (as DISPOSITIONS_SQ S3 for a gauged
  q_Phi); nothing here supplies them.

## T4 Bookkeeping and grade
If i-a were adopted (P-RF + square + "potential = fibre norms, kinetic = spinor norm"):
- Would fall: pF (to 1/4), q = pS/pF (pS = lN, the tie), the portal item (edge).
- Added: the principle P-RF with G_L = Spin(6,4); the edge condition (b = 0, c = 2 sqrt(a lam)); the norm assignment;
  the second sextet T10 with Test BS's convention for it; b84 and b86 still declared, now breaking the principle.
- By the record's rules (Check ST F5: a number for a condition is a swap; SF-RF-2), each fallen item is swapped for a
  condition: net 0 at best, +1 counting T10's convention as new. **T_hard stays 7.** R5: no fall. R3: no relation among
  measured quantities.
- Grade: **CLOSED** for "the geometry fixes pF" across (i)-(vi). The i-a value is recorded as an exact but
  assignment-dependent number, not a mechanism; it could become MODEL-BUILDING only with a principle that puts the
  potential and the kinetic term on different canonical norms, and then still fails S5. Prior a real link exists: ~2 %.
- Deciding run, if anyone wants it anyway: H_b's chain with T10 added at pF = 1/4, pS = lN = 1, portals 1, b84/b86
  declared, Lambda_b re-set, ORDER. It would test viability, not derivation.

## Not checked
- WR is interim (36+ of its points; report 02:12Z, region file 10:29Z, unchanged at the end); the final window may move.
- No benchmark run with T10; the effect of a second sextet on M_h and the margins is unknown here.
- Structures not pre-registered (cannot score): an E6 route (Sym^2(27) = 27bar + 351', the 351' holds both a 10 and a
  126 with extra content; K2 and content problems likely) [H]; non-phase-invariant Spin(6,4) quartics.
- The b = 0 argument uses two numerical witnesses plus homogeneity, not a proof over all configurations of the edge.
- No referee.
