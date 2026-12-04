# Residue run-down: five never-run items

12 Nov 2026. Main session. Asked by the author on 12 Nov ("lets do both"). Brief: `BRIEF.txt` (items, verdict
words and my priors, fixed before any agent ran). One agent per item, each with a protocol frozen by sha256
before it computed any result (RR5 ran a declared machinery probe two minutes before its freeze): `rr1/` to
`rr5/`, reports `rrK/REPORT_RRK.txt`. N = `spectral_route_2026-09/notes/`.

Marks: [R] record, [L] literature read at source, [C] computed (script and output in the item's folder),
[A] argued, [I] inference.

Status: REFEREED once, 12 Nov, by two referees (`working/referee_rr_A.txt` for RR1-RR3: 2 MUST, 14 SHOULD,
7 MAY; `working/referee_rr_B.txt` for RR4-RR5: 6 MUST, 10 SHOULD, 7 MAY). All eight MUST items are applied in
this version; `DISPOSITIONS_RR.txt` lists every item and takes precedence over this note. The referees' own
computations are unrefereed. Record files were annotated on 12 Nov, after the referee reads, at the author's go-ahead (last section).

## 0. Result

None of the five items lowers the count of declared inputs. RR1 to RR3 now have a verdict in place of "not
run". RR4 and RR5 have reduced runs: Test HG-1 as posed, and B1T's sizing in its own 120-direction form, are
still not run.

| Item | What it was | Verdict | Changes a record statement? |
|---|---|---|---|
| RR1 | Y^14 trace definitions outside the indefinite-trace lemma's class; definability of the (7,7) trace | RR1-COVERED with one open sub-item (the agent's frozen reading: the three recorded declared classes count as recorded); definability OPEN-IRRELEVANT for eta_eff on the linear arena (conditional), on the cone bounded [I] | No. One new not-run sub-item, bounded; one stale sentence of the lemma's note |
| RR2 | Non-free orbifolds of N as a chirality repair | RR2-NO-CHIRAL | No. Sharpens "listed as model-building": no non-free quotient keeps the Standard Model group, and the bulk gives no chirality [A]; matter at fixed loci stays declared input, not examined |
| RR3 | Seed O14's two uncomputed forms and kill 2 | RR3-CHANGED, in one label only | No sentence is false; two "not computed" lines can now carry results, and the robustness sentence gets a scope note |
| RR4 | Test HG-1 of the heterotic gate | HG1-PARTIAL (full test not run); reduced arena: a D5-first window at strong mixing, at the wrong scale | Yes: one sentence of the heterotic note does not stand as written (false at x = 0.05; at x = 0.10 in one case of three) |
| RR5 | The D5 basin around B1 with the (15,2,2) | B1T-NARROW at lam_N = 1 on 18 directions run in place of B1T's 120 (not REGION: measured; not RAY: as far as a linear search went); B1T-RAY at GL-W's limit point | No. Does the first half of B1T's "Not done" line, in reduced form; the second half (a tolerance for the window's numbers) stays not done |

## 1. RR1: trace definitions outside the lemma's class

Source of the item [R]: N/indefinite_trace_lemma_2026-10-28/NOTE.md (ITL) s.6, "Definitions of a Y^14 trace that
do not reduce, at constant fields, to s.1" and "The definability of the (7,7) trace stays OPEN as mathematics".

**RR1-COVERED with one open sub-item.** [rr1/REPORT_RR1.txt]

The word against the brief. The brief's COVERED is "every definition found reduces to a recorded class" and its
DECLARED is "escapes exist only through a declared choice". Both describe the outcome: escapes exist, through
three declared classes the record already names (the regulator choice B4, Test PSG's wider class, weights or
operators that are not Pati-Salam-invariant). The agent settled the overlap in its frozen protocol: a definition
that reduces to one of those three counts as reducing to a recorded class. The sub-item below does not reduce to
a recorded class at all.

- The agent listed 27 distinct ways of defining such a trace. It assigns 23 to a recorded result as stated
  (among them horn 1, horn 2, the regulator choice B4, Tests PSG and PSC, Lemma S, Test KS, H8N); in at least
  three of these the assignment carries an inference of the agent's (M4: H8N grades the fermion towers
  OPEN-GENERIC and no trace over a tower was computed; O4; R5). Three more (W2, R2, M1') are decided by the proof
  of a recorded result with a one-step extension, argued there (R2 and W2 with numerical checks, M1' by argument
  only). The 27th, O3, is decided for eta_eff by Lemma U and open for Li's sign.
- The new general statement is **Lemma U** [A; unrefereed as a lemma; referee A re-derived its four steps;
  checks C: rr1_chk_u, finite-dimensional, so they cannot test the step for functionals that are not weighted
  traces]. Hypotheses: (1) horn 2: Pati-Salam acts on the internal factor C^32 only; (2) the functional is
  linear on a space of operators stable under multiplication by matrices on C^32, and invariant under
  conjugation by Pati-Salam (no trace property, positivity or continuity is used); (3) its argument is built
  from the operator by operations that commute with unitary conjugation; (4) every datum other than the Majorana
  field commutes with the U(8) rotation of the R, R-bar indices. Then the value at H and at W H W^T is the same
  for every constant W in U(8), also when H depends on the fibre coordinate. So no definition of this form gives
  eta_eff. Hypothesis (4) fails, and the lemma is silent, for functionals built with the Pati-Salam generators
  (Test PSG: the wider class is MODEL-BUILDING), for weights or operators that are not Pati-Salam-invariant
  (declared), with Dirac blocks on, with Pati-Salam acting on the extra factor (Test KS), and in horn 1. Those
  and the regulator choice B4 are the ways to the bit that remain, each recorded as declared or closed. The
  lemma says nothing about Li's sign.
- At phi = 0 an ordinary trace of a Pati-Salam-invariant operator sees the bit in two places: horn 1
  [C: rr1_chk_h] and with Pati-Salam acting on the extra factor [C: rr1_chk_u, control K5; entry M3, closed by
  Test KS and the hybrid results]. In horn 1 the sign would be set by the definition of the indefinite fibre
  trace [A]. Horn 1 is closed in the record by Lemma G (given the premise script-K) or Lemma F (given H0b and
  H2), under the Clifford compatibility the record states.
- **Definability: OPEN-IRRELEVANT for eta_eff on the linear arena, conditionally. On the cone: open, bounded by
  an inference.** Open: no source the agent read constructs a regularised trace or a summable spectral triple
  for a Dirac-type operator on a non-compact space of signature (p,q), p,q >= 2, with a homogeneous non-compact
  fibre [rr1 s.6; nine of the twelve sources at abstract level; a search of this size does not show that none
  exists]. Not read: Connes and Moscovici's hypoelliptic operator on the bundle of Riemannian metrics, the
  closest construction (Riemannian fibre and transverse metric only) [referee A, from secondary descriptions].
  Irrelevant for eta_eff: in horn 2 at phi = 0 every definition of Lemma U's form is U(8)-blind. Two conditions.
  (1) Horn 1 and the Kaluza-Klein branch (Pati-Salam acting on the extra factor) stay closed: there an ordinary
  trace sees the bit, and in horn 1 a definition would fix its sign [A]. (2) Lemma U says nothing about Li's
  sign. On the composite cone, where a U(8)-invariant Li sign alone would select D5 (ITL l.242), the report
  argues [A; I] that a definition can only choose among the routes B1, B2 and B4; for a fibre-dependent profile
  even that is not shown (sub-item below).
- **Open sub-item (O3).** Li's sign for a fibre-dependent Majorana profile on the composite cone is not decided
  by ITL s.2(d), which needs commuting summands. The agent bounds it, by its own [A] and [I]: in the
  slowly-varying limit ITL applies point by point; beyond it the functional contains a fibre-gradient form
  which, if it carries the fibre's (6,4) signature, leaves no minimisation problem without a declared majorant
  or boundary datum. It is at most a declared-profile route. Not computed. This is a new not-run item of the
  record; the report prices it at a day's work, low prior. Even a healthy sign there would not lower the count
  (next paragraph).

My correction to the report. Its bound (iv) says "the cone itself is outside strict K2", quoting a 30 Oct
sentence of the lemma's note (l.70). The record no longer says that. The cone scoping of 9 Nov (refereed) found
a field constrained to a rank-one cone, tip included, admissible under strict K2 [ARGUED there], and nothing
that confines S to a cone without declaring it: ADMISSIBLE-NOT-REALISED (N/cone_k2_scoping_2026-11-09/
A_REPORT.txt s.2.5; SYNTHESIS.md s.0). SPEC l.134-139 records the companion decision for an elementary X whose
Z_2 confines. The sub-item lives on the composite cone C1 only: on C2 = {x x^T} Li's sign is kinematic and the
remaining datum eta is U(8)-blind (A_REPORT s.1.4), which Lemma U extends to fibre-dependent profiles. So bound
(iv) is replaced, not dropped: on C1 the constraint is itself one declared item, so a derived Li sign there
would leave the count unchanged at best [I, from A_REPORT s.5]. The same correction applies to the report's K2
screen (its s.10) and to the scope of its definability sub-verdict. The word COVERED does not use (iv). (The
wording of this paragraph is referee A's; my first version cited the wrong cone.)

Classes the 27 do not name [referee A]: family-graded weights and twisted spectral triples are decided by the
record (ITL s.3.3; Test TWR). A mixed-order operator of Connes-Moscovici type with its residue trace, and the
choice of a self-adjoint extension or of a boundary condition at the fibre's infinity, are not named: Lemma U
covers each for eta_eff when the choice is Pati-Salam-invariant; for Li's sign no recorded result decides them
as stated. None reaches the bit without a declared choice as far as the referee could see.

Not checked by me or by the referee: the 27 entries one by one; the zeta-regulator check; the literature.

## 2. RR2: non-free orbifolds of N

Source [R]: RESULTS_2026-10-16_testKS_null_direction_signature.md l.436-443, "the chirality repair (non-free
orbifolds), as model-building": listed, not run.

**RR2-NO-CHIRAL.** [rr2/REPORT_RR2.txt]

1. No finite group of isometries of N with fixed points keeps the Standard Model group (record embedding; rr2
   s.2.3 for the one other weak su(2), where the family is self-conjugate before any projection). An isometry
   that commutes with SU(3)_c x SU(2)_L is a phase on C^3 times a unit quaternion acting on S^3 from the other
   side; it has a fixed point on N only if it is trivial on N [A + C]. So Standard-Model-preserving finite
   quotients of N are all free, of the lens type the record has examined. This step does not depend on the
   metric.
   - My hand check: a phase fixes a point of S^5 only if it is 1, a quaternion multiplication fixes a point of
     S^3 only if it is 1, and the pair (-1,-1) is the Z_2 of N itself.
   - Referee A's additions [its own script and argument]: commuting on N lifts to commuting on the cover; every
     orthogonal element of either commutant has determinant +1, so no orientation-reversing isometry commutes;
     elements that only normalise (complex conjugation on C^3) keep only an so(3) of su(3); keeping hypercharge
     as well only restricts further.
2. For any finite group, whatever it breaks, the bulk zero modes on the quotient are absent (round metric) or
   vectorlike under the unbroken group (with fluxes; in the record's model zero modes exist only at four tuned
   flux points): the character-valued index on the cover vanishes [A; the index theorems read only in Witten
   1983's statement of them]. On the record's Killing-sector model [C]: 34 non-free groups: 19 with 188
   non-empty invariant kernels, all with V_L = V_R; 15 with no zero mode.
3. The local index at an isolated fixed point is non-zero and cancels between fixed points [C, for three
   elements]. So chirality from a non-free orbifold of N can only be put in at the fixed loci [I, resting on
   step 2], which is the record's reading ("fixed-point data are INPUT"), now with the bulk alternative argued
   away.

The word against the brief. The brief's CHIRAL-DECLARED is "chirality only with matter or a projection declared
at fixed loci, or with the gauge group broken below the Standard Model". Item 3 and step 1 are that sentence.
The agent's frozen rule took fixed-locus matter out of that word, and scores the outcome NO-CHIRAL: no
projection, character or breaking gives bulk chirality. A non-free orbifold with matter declared at its fixed
loci is still what the record called it, model building, and was not examined.

Limits. "Bulk" means fields that are invariant smooth fields on the cover. Step 2 is for the Riemannian round
metric the 27 Sep Kaluza-Klein line uses; N's natural (5,3) class was not treated. Not covered: fields living
only at the fixed locus, metrics that do not lift (cone angles, blow-ups), string twisted sectors. Not done:
fixed-submanifold contributions; localised anomalies; the tower beyond the Killing sector as a computation;
groups that break the Standard Model beyond 16 involution classes and 18 examples. The index theorems were not
read at their own sources.

## 3. RR3: Seed O14's uncomputed forms

Source [R]: N/csdr_o14_2026-10/NOTE.md s.4.5 l.304-307 ("It was not computed") and s.5 l.337-344 ("inferred, not
computed"); kill 2 "Not reached".

**RR3-CHANGED, in one label only.** [rr3/REPORT_RR3.txt]

- Form (a), the carrier (10,1,1) (x) R^3: DEGENERATE and BLIND on S^5 x S^3, as the record inferred. The form
  "with U(10) x O(3)" as the record names it does not exist as a centraliser in a classical group [A, agent]; two
  realisations were computed, SO(29) and SU(19), on S^3 only. A third and the larger carriers were not, and stay
  inferred. On N both are NO-CARRIER with the family's twist.
- Form (b), N3 as U(3)/(U(2) x Z_3), charge half, a toy with a declared SO(13), no colour and no fermions: 34
  scalars (the earlier model M3 had 6) and a 4D group of dimension 14 (M3: 4). Untwisted, 40 of 40 random starts
  end at V = 0 with the same unbroken dimension, 12 of them matched explicitly to one orbit, and an element of
  the larger group carries M3's charge-conserving vacuum to charge-breaking points at V = 0. Label: BLIND (charge
  half; toy), as O14's frozen protocol defines the word. M3's "UNIQUE (charge half; toy)", which the record
  already states for M3's family only, does not extend to the U(3)-symmetric truncation with the untwisted Z_3.
- With a declared Z_3 twist (27 run, those commuting with toy Pati-Salam): 4 select the charge-conserving orbit
  uniquely, 4 the charge-breaking one, 10 have no extension, 8 have no carrier, 1 is the untwisted case.
- Colour half with the W_B twist: DEGENERATE.
- Nothing is UNIQUE-D5. Kill 1 fires as before. Kill 2 was not reached.
- Cubic terms exist at phi = 0 in form (b): a (1,1,3)-type scalar does couple linearly to carrier bilinears with
  ratios fixed by structure constants, which is what kill 1's first clause asked for. It does not help, because
  phi = 0 is not a vacuum and the exact vacuum set was computed.

No verdict or grade of O14 moves. N3 stays MODEL-BUILDING, with one more declared choice than the record
credited (the twist; 4 of 27 give the charge-conserving class).

The blindness step needs two facts only: the group element lies in the 4D group (the centraliser of the U(2)
action), under which the potential is invariant; and its image has a trivial stabiliser in the toy Pati-Salam
algebra. I read the decisive lines (REPORT_RR3.txt l.99-124). Referee A recomputed both with independent code:
dimension 14, unbroken 4, stabiliser 1 at the M3 vacuum and 0 at the rotated points.

Not done: N3's own Z_2 on the two models (the even rule); Z_3 twists that do not commute with toy Pati-Salam;
twists of the colour model other than 1 and W_B; the SO(10) variant; round metric only for the positive minima;
no loop splitting.

Sentences of the record this bears on (nothing edited): section 7.

## 4. RR4: Test HG-1 of the heterotic gate

Source [R]: N/heterotic_gate_2026-10-28/NOTE.md s.5 l.579-615, "Test HG-1, if wanted"; "Any window it finds is
model building".

**HG1-PARTIAL.** Sub-word of the agent's frozen rule for the reduced arena: RA-WINDOW, in its weakest reading.
[rr4/REPORT_RR4.txt]

The full test was not run. No engine of the record carries its arena (Delta, Delta-bar, both left-right
partners, the bidoublet, a singlet and a propagating (20',1,1)); the agent sized a checked quartic basis for it
at days of work. This is a NOT-RUN for the test as posed, stated as such.

What was run: the resummed one-loop flow on a reduced arena, Delta (10,1,3) + Delta-bar (10bar,1,3) + a complex
singlet, with the supersymmetric-form boundary potential at M_s and B a parameter (x; |B|/|delta m^2| =
0.5 sqrt(1/x - 1)). 22 running quartics on the record's `betacore.py`, unchanged; the control reproduces the
recorded K11b output line by line. Frozen grids of 588 and 96 points.

1. **A D5-first window exists in the reduced arena** [C].
   - Region: x <= 0.10 (|B|/|delta m^2| >= 1.5) with |y| of about g or more, widening to |y| >= 0.5-0.75 g at
     x <= 0.05 and to x = 0.20 when the (20',1,1) weight is on.
   - Count: 172 of 588 points of the frozen grid (95 of 294 with the singlet leaving at M_H, 77 of 294 with it
     light; both at 77 pairs), and 99 of 216 on a third treatment added after the freeze as exploratory.
   - Never at B = 0, never without the singlet coupling, never at x >= 0.3.
   - The robust part is x <= 0.05 (|B|/|delta m^2| >= 2.2). At x = 0.10 the result depends on the heavy
     partner's mass coefficient, which is not computed (D5 first for c <= 4 at f = g, only for c = 0.5 at
     f/g = 1.633), and on the couplings (|y| >= 1.5 g at f/g = 1.633; 2 g or no window at 2.83).
   - Margin over the best named orbit (LK, or CB): median 22 %, above 10 % at 135 of 172 points, 5 % or less at
     13. By the frozen rule, which also counts every minimiser the search found anywhere on the grid: median
     10 %, above 10 % at 93 of 172, and in both singlet treatments at 35 pairs (margins 10 to 18 %). Counting the
     speed-up seeds added after the freeze, 1 of 172; the agent sets those aside because they are not local
     minima (checked at 10 points), and a reader who counts them reads RA-WINDOW-FRAGILE.
2. **It sits at the wrong scale** [C]: wherever D5 is first it breaks radiatively at 1.1e15 to 3.2e17 GeV. At
   no grid point is every quartic followed positive down to m_R: at 564 of 588 one crosses zero by t = 15.2
   (L = 18.66), and at the other 24 the flow breaks down (a coupling beyond 30) at t = 2.4 to 8.0 before any
   crossing. The note's condition (C7) fails everywhere.
3. **One sentence of the record does not stand as written** [C]. N/heterotic_gate_2026-10-28/NOTE.md l.450-451:
   "With the singlet's F-term also in chi's one-loop scalar masses, as s = 1 requires for consistency, D5 is
   never first. This holds for singlet weights up to 3000, at every x tested, and at the record's f/g = 1.633
   (rc6f)". The referee script behind it, `rc6f_singlet.py`, tests the weight 3000 first and prints "never" if
   D5 is not the vacuum there (its l.103-106). D5-first is not monotone in the weight. Case by case, from the
   record's own function [C: agent's ladder; referee B's ladders and scan, working/referee_rr_B/]:
   - x = 0.05: "never" is false in every case the sentence covers. D5 is first in a band of weights: about 18
     to 250 without the singlet's own loop, 18 to 210 with it, and 22 to 150 at f/g = 1.633 with all loop terms,
     ahead of LK by 5 to 10 % at most.
   - x = 0.10: "never" is false only at f = g without the singlet's loop, for weights of about 54 to 95, by
     0.7 % at most. With the singlet's loop on, and at f/g = 1.633, the record's "never" holds.
   - x = 0.2, 0.3 and 0.6: the record's "never" holds in every case.
   - In the bands the record's function breaks at 5e16 to 1.7e17 GeV.
4. **The singlet does not stay at zero by itself.** Its own quartic is zero at tree level and runs negative at
   once (504 of 504 points) [C]. So in this arena the map is conditional on holding the singlet at zero (a mass
   at M_H, above M_s, or by fiat, in the three treatments) [I]. That mass, whose one-loop value and sign the
   string would fix and nothing here computes, is one more datum the window needs.

My check of item 3. The agent's copy of `rc6f_singlet.py` is byte-identical to the record's (diff). I re-ran
its ladder with the interpreter that has scipy (Python 3.11.9) and got the saved output line for line. I read
the bisection in the record's script: it returns None when the vacuum at w = 3000 is not D5, without testing
smaller weights. That ladder covers one of the three cases (f = g, no singlet loop). The other two, and the
band edges, are referee B's runs; I read their outputs and did not re-run them. The recorded K11b reversal at
x = 0.1, w = 34.3 is right; it is one point below the band.

What this does to the heterotic gate's standing [I]: nothing in its grade. The conditions (C4'), (C5), (C7), the
tree-level verdict and the grade "MODEL-BUILDING, not excluded at this order" are untouched [R, referee B at
source]. The note's own tree-level estimate (l.448-449: |B|/|delta m^2| of 1.5 or more, |y| of 0.7 to 1.07 g or
more) is what the resummed flow gives at f = g. The window needs B from the string scale, a singlet coupling
and a singlet mass, and still breaks 25 to 7,000 times above m_R (1.1e15 to 3.2e17 GeV against 4.43e13 GeV). By
the note's own words it is model building.

Left out of the reduced test: the left-right partners and the bidoublet; a propagating (20',1,1); the other
allowed fields; thresholds beyond step decoupling; two loops; the string threshold at M_s (the edge of the
window is sensitive to it, the interior less [A, agent's estimate]). No second implementation of the
22-coupling flow; neither I nor the referee re-ran it.

## 5. RR5: the D5 basin with the (15,2,2)

Source [R]: N/b1_tolerance_2026-11-10/working/B1T_PROTOCOL.txt l.316-325, "Not done: the same sizing with the
(15,2,2) (GL-S's engine), where the window sits".

**B1T-NARROW at lam_N = 1 on 18 directions run in place of B1T's 120 (not REGION: measured; not RAY: as far as
a linear search went); B1T-RAY by the same thresholds at GL-W's own limit point.** [rr5/REPORT_RR5.txt]

B1T's sizing in its own form was not run. What was run is a reduced sizing by a rule the agent froze before
computing.

Test B1T's thresholds, unchanged: REGION if eps_min >= 1e-2, NARROW if 1e-4 <= eps_min < 1e-2, RAY below 1e-4,
where eps is the relative departure from B1 in the flow's own metric.

| Point | eps_min | Nearest face | In per cent of a quartic |
|---|---|---|---|
| Window centre, lam_N = 1 | 1.33e-3 (fails at 1.78e-3) | NO-EXIT: D5's zero moves below m_R | D5's own quartic +0.6 % |
| same, nearest face where another direction comes first | 2.37e-3 (fails at 3.16e-3) | the bidoublet | its quartic 7.1 % below neutral |
| Window centre, lam_N = 1e4 (GL-W's limit point), 3 directions | 2.37e-7 | NO-EXIT; bidoublet at 3.16e-7 | times lam_N: +1.0 %, -9.5 % |
| Upper edge, lam_N = 1, 3 directions | 2.37e-3 | the bidoublet; NO-EXIT at 3.16e-3 | -7.1 %; D5 +1.4 % |
| Lower edge, lam_N = 1, 1 direction | 7.5e-6 | NO-EXIT | D5 +0.003 % |

Points: GL-W's combination (0.5, D) with the fit F(0.5), one of 36. The lam_N = 1 rows are the lam_N = 1 starts
with the same mu* (Lambda_b = 0.862 of GL-W's; M_WR differs by 1.4 %). F(0.8), the only fit at which GL-W's
light doublet is stable, was not run.

- NO-EXIT is a legitimate failing face under B1T's frozen rule ("A start PASSES iff its outcome is D5-FIRST");
  B1T's dispositions name it a scale condition and do not set it aside [R, referee B at source]. With it eps_min
  is 1.33e-3; without it 2.37e-3. Both are NARROW.
- The two words differ because the thresholds are relative: eps scales as about 1/lam_N, so the word follows
  lam_N. The absolute departure lam_N x eps does not (1.3e-3 to 5.6e-3 over the tight directions and four
  decades). The frozen rule reads the word at lam_N = 1.
- Against B1T's own content: the bidoublet face was bracketed at 2.9-3.2e-3 and 7.3 %; here it lies between
  2.37e-3 and 3.16e-3 (7.1 to 9.5 %): the same within the grid. The (15,2,2) leaves the picture unchanged [I].
  Its own faces sit farther out in the metric, at 1.3-1.8e-2; in per cent of the quartic they are nearer, 4 to
  5 % against the bidoublet's 7 to 9 %.
- New: at the window centre the nearest face is the scale condition NO-EXIT, because the centre has mu* only
  1.23 m_R (B1T's point: 1.56). The lower edge's 7.5e-6 is the edge's definition (mu* = 1.001 m_R there), not a
  property of B1.

The qualification. B1T's form needs 120 directions in this content (96 signed basis directions and 24 random
ones), about 9 hours. It was not run. The agent ran 18 directions instead: 16 targeted face normals, a
construction of its own protocol, and 2 of B1T's random kind. What these establish by measurement is
eps_min <= 1.33e-3: the word is not REGION, and no further direction can change that. What they do not
establish by measurement is eps_min >= 1e-4. NARROW rather than RAY rests on a linear sensitivity key over about
26,000 field directions, which found no competitor more sensitive than the bidoublet (a face below 1e-4 would
need 24 times its sensitivity), and on the passing set being an interval, which was not re-checked here. The two
random directions gave 4.2e-2 and 0.56: an untargeted short run would have missed the faces.

Controls, before any new run [C]: B1T's code in its old content reproduces the recorded bracket exactly (eps*
0.0031623, first failure on the bidoublet); GL-W's code reproduces M_WR, mu* and B at the central point to all
printed digits. I read both control outputs (rr5/ctl_b1t_run1_output.txt, ctl_glw_run1_output.txt) and the three
decisive lines of the summary (rr5/rr5_summary_run1_output.txt). Referee B checked every number of the table
against the summary and the tolerance records.

Not done: B1T's own 120 directions; the monotonicity check; the saddle check B1T's referee asked of any rerun
(done at two starts only); the second Majorana pattern; other fits and combinations; a tolerance for the
window's own numbers (M_WR, the light doublet).

Count: unchanged. A declared region is one declared item, as a declared ray is.

## 6. Priors against outcomes

| Item | My prior for the word that came out | Prior that it lowers the count | Outcome on the count |
|---|---|---|---|
| RR1 | COVERED 55 % | under 3 % | does not fall |
| RR2 | NO-CHIRAL 35 % (I expected CHIRAL-DECLARED, 60 %) | under 3 % | does not fall |
| RR3 | CHANGED 10 % (I expected UNCHANGED, 75 %) | under 3 % | does not fall |
| RR4 | PARTIAL 40 % (the largest) | under 3 % | does not fall |
| RR5 | NARROW 55 % (the largest) | under 3 % | does not fall |

RR3 came out against my leading prior. RR2 did so in the word only: what was found (chirality only from declared
fixed-locus matter, with the Standard Model group broken) is what my 60 % described in the brief's wording; the
agent's frozen rule scores it NO-CHIRAL. For RR1 and RR2 the agents' frozen protocols narrowed the brief's
middle words (DECLARED, CHIRAL-DECLARED), so the comparison in those two rows is not like for like. RR5 has two
words; my prior for RAY was 10 %. RR4's reduced-arena window came against the agent's own sub-prior (no window
50 %, window 20 %), and a record sentence failing was in nobody's priors.

## 7. Record lines

Applied on 12 Nov at the author's go-ahead ("Apply them"), as dated annotations placed after the sentences they concern; no original sentence was deleted. The wording as proposed:

- N/csdr_o14_2026-10/NOTE.md l.306-307, after "It was not computed.": "12 Nov (RR3, residue run-down): computed
  in the toy. 34 scalars, a 4D group of dimension 14, cubic terms present. With the untwisted Z3 the vacuum set
  is one orbit and contains charge-breaking points: BLIND (charge half; toy). UNIQUE (charge half; toy) returns
  for 4 of the 26 nontrivial twists that commute with toy Pati-Salam; 4 others select the charge-breaking
  orbit." At l.301 and l.368-369 a pointer to that note is enough; those sentences are already scoped to M3's
  family.
- Same note l.340-343, after "inferred, not computed": "12 Nov (RR3): computed in two realisations, SO(29) and
  SU(19) (U(10) x O(3) itself is not a centraliser in a classical G): DEGENERATE and BLIND on S^5 x S^3,
  NO-CARRIER on N with the family's twist, as inferred. The larger carriers stay inferred."
- Same note l.334-335 (loop robustness, already "in M1 or M2"): "12 Nov (RR3) [I]: this does not carry over to
  M1 over N3 with the declared W_B twist. There one of the degenerate classes (Sigma = 1 on the C^6 block,
  signature (3,1) or (1,3) on R^4) is D5-type throughout, so the bit is the choice among degenerate classes; no
  loop splitting was computed."
- N/indefinite_trace_lemma_2026-10-28/NOTE.md s.6: add a pointer to RR1 (COVERED with one open sub-item; Lemma U
  [A]: U(8)-blindness in horn 2 also for fibre-dependent fields and for linear functionals that are not traces;
  definability OPEN-IRRELEVANT for eta_eff on the linear arena while horn 1 and the Kaluza-Klein branch are
  closed; open: Li's sign for a fibre-dependent profile on the composite cone, not computed). At l.70 and l.343
  of the same note: "9 Nov: the cone is admissible as a declared structure (cone scoping A,
  ADMISSIBLE-NOT-REALISED); see SPEC K2".
- RESULTS_2026-10-16_testKS_null_direction_signature.md l.439-441, and l.349 of the same file ("remain as
  items"): "12 Nov (residue run-down, RR2; refereed): no finite quotient of N with fixed points keeps
  SU(3)_c x SU(2)_L in the record's embedding [A + C]; for any finite group the bulk zero modes are absent or
  vectorlike on the Riemannian metric [A; index theorems read in Witten 1983 only; C on the Killing sector for
  34 groups]. Matter at fixed loci stays declared input and was not examined. RR2-NO-CHIRAL."
- N/dynamics_blueprint_2026-10/NOTE.md s.9.3 lists three of the five items (the ITL residue, O14's two forms and
  kill 2, Test HG-1). Mark the first two as run, with the words above; the definability line stays, with a
  pointer. For Test HG-1 (l.1390): "not run as posed; a reduced arena (Delta, Delta-bar, singlet) was run on
  12 Nov, HG1-PARTIAL: a D5-first window at strong mixing that breaks at 1.1e15 to 3.2e17 GeV; model building".
- N/heterotic_gate_2026-10-28/NOTE.md l.450-451: replace "D5 is never first. This holds for singlet weights up to
  3000, at every x tested, and at the record's f/g = 1.633 (rc6f)" by: "D5 is first only at strong mixing and
  only in a band of singlet weights. At x = 0.05 the band is w of about 18 to 250 (|y| of 0.8 to 2.9 g; 18 to
  210 with the singlet's own loop; 22 to 150 at the record's f/g = 1.633 with all loop terms), with D5 ahead of
  LK by 5 to 10 % at most. At x = 0.10 the band is w of about 54 to 95 with a margin of 0.7 % at most, and it is
  absent once the singlet's own loop is added or at f/g = 1.633. At x = 0.2, 0.3 and 0.6 D5 is never first.
  Above the band LK, then KB-real, come first. In the band t* is 2.2 to 4.6, so the breaking is at 5e16 to
  1.7e17 GeV, not at m_R. The earlier 'never ... up to 3000, at every x tested' came from a search that tested
  the weight 3000 first and stopped there (RR4 and its referee, 12 Nov)."
- Same note, dated pointers where the same claim is repeated or generalised from the x = 0.1 benchmark
  [referee B, S1]: l.724 (s.9, row G2: "keeping the F-term in the one-loop masses flips the order", true at the
  benchmark only); l.456-457 ("percent-level" holds at x = 0.10; at x = 0.05 D5 is ahead by 5 to 10 %; "2.5-12"
  is the tree-F column); l.80-81 (s.0) and l.567-569 (s.5). Suggested pointer: "12 Nov (RR4): in a reduced arena
  D5 is first at |B|/|dm^2| >= 2.2 by 10 % or more, radiatively at 1e15-3e17 GeV; (C7) fails; still model
  building". The conditions (C4'), (C5), (C7) and the grade need no change.
- N/b1_tolerance_2026-11-10/working/B1T_PROTOCOL.txt, below its marker, and under "Limits that remain" of
  DISPOSITIONS_B1T.txt: add "12 Nov (RR5): sized with the (15,2,2) at GL-W's combination (0.5, D), fit F(0.5),
  on 16 targeted and 2 random directions in place of the form's 120: B1T-NARROW at lam_N = 1 (not REGION by
  measurement; not RAY as far as a linear search went). Bidoublet face between 2.37e-3 and 3.16e-3 (7.1 to
  9.5 %); at the window centre the nearest face is NO-EXIT at 1.33e-3. RAY by the same thresholds at
  lam_N = 1e4 (2.4e-7) and at the window's lower edge (7.5e-6, NO-EXIT). The tolerance for the window's own
  numbers stays not done."

## 8. Referee read

Referee A (RR1-RR3): `working/referee_rr_A.txt`. Referee B (RR4-RR5): `working/referee_rr_B.txt`. Dispositions:
`DISPOSITIONS_RR.txt`, which takes precedence over this note. The revised note has had no second read.

## 9. Not in this run-down

Two other never-run items of the record were left out, as I told the author on 12 Nov: the su(16)
Gildener-Weinberg race (another session's work) and the three undecided mixtures of Test SPS-F.
