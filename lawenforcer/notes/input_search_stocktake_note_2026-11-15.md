# Stock-take: the search for the remaining inputs (15 November 2026)

*On 15 Nov the author asked: "yes write them in. let's also take stock of where that leaves the search for the
remaining inputs." The sharpened requirements went into BIG §`sup:sub:conditions` and SPEC (J3 and §4) the same day.
This note takes stock after the rounds of 13–15 November.*

- *No new computation. Each claim cites its folder under `spectral_route_2026-09/notes/`. "Refereed" means refereed in
  that folder; DISPOSITIONS files take precedence over NOTEs.*
- *[I] marks my inference. Not refereed. Nothing outside this folder was edited for this note.*

## 0. Short answer

- **The ledger is unchanged.** It still has seven declared inputs plus θ̄ (BIG, Table `led:tab:inputs`). No round since
  the paper set was drafted has lowered it.
- **What has changed is how precisely each supplier is specified.** For (i), (ii) and (iv), the requirement on anything
  that would supply them is now sharp enough to screen a candidate in hours. Most of the sharpening rests on refereed
  theorems: the lock, the sandwich lemma, the monotone anti-correlation and the signature condition for J.
- **Recombining known physics is close to exhausted** [I]. About 200 structures were screened against those
  requirements, plus some 76,000 pairs and triples of the tested ones. None fixes an input through a consistency
  condition of its own. Every supplier found costs at least one new declared item ("count conservation").
- **The search itself is not exhausted** [I]. What is exhausted is one way of searching. The theorems close classes of
  mechanism, not the question. The one door the record leaves open is door 0, a framework not yet named, and the
  specification is now its entry test (`outside_dynamics_brief_2026-11-08/BRIEF.md` l.254). Four concrete lines remain
  (§4).

## 1. The ledger, input by input

**(i) The Majorana vacuum** (one condition: Li's sign and the orientation η_eff, merged by `cor:onebit`).
- *Requirement* (refereed: `state_structures_2026-11-14/`, `three_family_lock_2026-11-14/`,
  `emergence_complex_structure_2026-11-15/`):
  - What must be selected is D5's orbit, against a spread Majorana mass, E and the sextet.
  - PS-invariant signs suffice, but no positive PS- or U(8)-invariant functional supplies them. This is the lock, and
    it holds at three families against configurations with the same heavy masses (L3F).
  - A point datum also selects the orbit: a majorant-commuting orthogonal complex structure of the right-handed class,
    equivalently a right-handed pure spinor. It breaks PS by hand.
  - On the geometric fibre the datum exists only over a Lorentzian base, and read at an observer it fixes an oriented
    spatial axis and a shear (EMJ).
  - The emergence of a metric with a time direction supplies the majorant (the PS type), not the datum.
  - Only a structure that FORCES the datum, or the invariant signs, lowers the count.
- *Open leads:*
  - the su(16)/Q9 race (§4, item 1);
  - door 0;
  - the definability of the (7,7) trace over Y¹⁴. It is open as mathematics, but judged irrelevant to η_eff on the
    linear arena (conditional) and bounded on the cone (`residue_rundown_2026-11-12/`, RR1).

**(ii) The light top doublet.**
- *Requirement* (refereed: `box_null_loops_2026-11-14/`):
  - a splitting odd in T3R on the doublets left degenerate at tree level;
  - favouring up-type quark couplings over lepton couplings;
  - larger than the one-loop spread in the (15,2,2) fraction (1–3 % of s_max in F);
  - at a stable D5.
  - The gauge loops (every scheme tested) are affine in that fraction, and D5's own loops favour lepton couplings, so
    neither supplies it.
- *Open leads:* the Q9 race, questions (b) and (d); Test BNL on the composite cone (§4, item 2).

**(iii) Peccei–Quinn breaking for one family.** At three families, (vi) implies (iii) on the linear field (BIG). Not an
independent target.

**(iv) The (15,2,2) above the (1,2,2)**, together with the decuplet-over-sextet ordering.
- *Requirement* (scoped, refereed: `state_structures_2026-11-14/` NOTE, referee A's monotone form):
  - A mass rule non-decreasing in every so(10) channel Casimir gets the ordering wrong. A non-increasing one gets (iv)
    wrong.
  - Both together need mixed-sign channel weights with a negative-norm compact-channel mediator, or channels outside
    so(10) with declared mediators.
- *Further, unrefereed* (`deeper_theories_2026-11-15/`, Q_SCREEN_A):
  - (iv) = 8b and the ordering = 8a, so the pattern always takes two signs.
  - The DeWitt norms give it only with a Krein-negative boost channel, a ghost or a fakeon.
- *Open leads:* none without a declared mediator. A fakeon boost channel is bounded at MODEL-BUILDING, like door H7b.

**(v) The two tunings (m_R and v).** As in every spectral model (BIG, Remark `num:rem:tunings`). There is no supplier
lead. Naturalness as a screen is a premise question.

**(vi) The number of families and the Yukawa matrices.**
- No global datum examined counts the families (`counting_route_2026-10-27/`).
- The bounds of 13 Nov are conditional at best (NMIN-CONDITIONAL, H8T-NO-TIGHT, GP-CONSISTENT-NOT-FORCED; unrefereed;
  `family_number_bound_2026-11-13/`).
- Declared Yukawa matrices fit and predict nothing (Test Y).
- No open supplier lead.

**(vii) The reading** (a separate gauge bundle). No geometric origin tested supplies the gauge fields (BIG §`sec:gauge`).
No open supplier lead is recorded.

**θ̄.**
- At the benchmark it is zero at tree level only by declared CP-odd zeros. Running regenerates 10⁻⁵ to 10⁻⁴
  (TB-TENSION, estimate, unrefereed; `theta_bar_scoping_2026-11-11/`).
- This is a phenomenological risk, not a count route (§4, item 3).

## 2. What 13–15 November established

*Refereed:*
- **Test BNL** (14 Nov): the sandwich lemma. (ii) cannot come from one-loop effects in F.
- **State-structure inventory** (14 Nov): 0 of 50 survive. It gives the orbit-level requirement for (i) and the
  monotone anti-correlation for (iv).
- **Test L3F** (14 Nov): the lock holds at three families, at fixed heavy masses.
- **Scoping EMJ** (15 Nov):
  - An orthogonal J needs both signature numbers even, so on the geometric fibre it exists only over a Lorentzian base.
  - Every majorant-commuting J fixes a spatial axis and a shear.
  - Gravity's emergence supplies the majorant, not D5.
  - Rotation-invariant Majorana composites are never rank one.
  - The no-boundary result stays retracted.

*Unrefereed:*
- **Combination round** (14 Nov): no combination of 77 usable structures lowers the count, by strict fall or by merge.
  The one count-neutral trade is the Q9 race.
- **Scoping DT** (15 Nov): 0 of 40 deeper-theory architectures survive.
  - The pure-spinor cone is the record's C3. Among the architectures only supersymmetry forces it, and strict K2
    excludes supersymmetry.
  - Three further screens: no invariant kinetic term for a 64 scalar; CP from Y¹⁴'s tangent group is LR parity only;
    no PS-invariant 5-form flux exists.

## 3. The pattern, and what it does and does not show [I]

- **Count conservation holds at every level tried:** single structures, combinations and deeper-theory architectures.
  Each supplier moves an input into a new arena and adds at least one declared item there.
- **The failures are structural.** Four results are theorems about the construction, not about the mechanisms tried:
  - the lock (positivity);
  - the sandwich lemma (affinity in the (15,2,2) fraction);
  - the monotone anti-correlation (componentwise dominance);
  - the signature condition for J.
  So they close whole classes of mechanism.
- **So the inputs behave like boundary data of the completion:** dials of a theory whose consistency conditions have
  not been found. They do not behave like outputs of a missed calculation.
- **What this does not show** is that the inputs cannot be derived. The theorems cover classes: positive invariant
  functionals, one-loop effects in F, monotone Casimir rules and geometric fibres. A structure outside every class is
  not excluded. Historically, dials like these were fixed by a consistency condition of a new theory (anomaly
  cancellation fixing gauge content, modular invariance fixing groups), not by recombining old mechanisms.
- **The specification is the durable output of the search.** It is written down in SPEC J3 and §4, BIG
  §`sup:sub:conditions` and the DT BRIEF's T1–T6. Its core:
  1. force a right-handed pure spinor, or the invariant signs, without supersymmetry;
  2. supply a T3R-odd, up-quark-favouring splitting above the one-loop spread, at a stable D5;
  3. supply mixed-sign channel weights for (iv) and the ordering.
  Each requirement must be met by a consistency condition, not by a new declared item.

## 4. What remains open (open items only)

1. **The su(16)/Q9 Gildener–Weinberg race** (`combination_round_2026-11-14/` §1, S1;
   `vacuum_su16_gw_race_2026-10/`, run 1 incomplete).
   - It is the one count-neutral trade found. It would put (i), (ii) and the m_R tuning in one sector, in exchange for
     the Q9 sign, a compact L-R sign and B3.
   - Prior about 3 %, cost 1–2 days. The count rule was fixed in advance: a pass is net 0 or +1, never a fall.
   - What a pass would show: a single sector above the bundle can carry three inputs together. That is the author's
     "structures above the bundle that combine" in its simplest form.
   - It also answers whether a T3R-odd split beats BNL's one-loop spread.
2. **Test BNL on the composite cone** (S2). This decides whether the cone escapes the (ii) obstruction, which the
   sandwich lemma does not cover. The count is +2 even on a pass, so it is informative only.
3. **A θ̄ check at the benchmark:** an engine run of the CP-odd running, with the parity partners added. It is not a
   count route. It decides whether the benchmark has a real strong-CP problem beyond the declared θ̄.
4. **Door 0: a framework not yet named** (the author's thesis: tied to gravity's emergence).
   - The sharpest question the record can now pose to it: what, other than supersymmetry, could force the vacuum to be
     the square of a right-handed pure spinor?
   - EMJ adds a constraint any answer must meet [I]. Left on the geometric fibre, such a datum picks a spatial axis.
     Left on a separate fibre, it is declared unless the framework's consistency forces it there.
   - The specification and BP §9.2's N1–N8 are the entry test, so a candidate can be screened in hours.

*Premise questions (not suppliers):* cone admissibility, one-step breaking, naturalness as a screen. Strict K2 stays,
at the author's decision (14 Nov).

**Update, 15 Nov later the same day** (the author: "do both", for items 1 and 4):
- **Item 1 was run: Q9GW-FAIL-B** (refereed; `q9_gw_2026-11-15/NOTE.md`).
  - The race is complete. D5 goes flat first across κ in [1.018125, 1.056875], and m_R (the W_R mass) is reached at
    κ ≈ 1.046 under perturbative control.
  - But a tuned light doublet is 11–340 times deeper than D5 wherever the up-type doublet is the lighter one. This is
    generic for a tree-sized positive portal in the GW reading.
  - The one count-neutral trade is closed, and no count-neutral trade is left open.
- **Item 4 was scoped: Scoping D0P, 0 of 31** (unrefereed; `door0_pure_spinor_2026-11-15/NOTE.md`).
  - A new carrier-level obstruction: any nilpotency route to the pure-spinor cone needs 6D (1,0) super-translations,
    which strict K2 excludes.
  - Charge-monitoring decoherence favours E and the sextet in the construction's readings.
  - Door 0 stays open. A framework would need a Krein-negative structure, a mechanism outside the classes
    characterised, or a reopened K2.
- **Still open:** items 2 and 3 (BNL on the composite cone; the θ̄ check), and door 0.

## 5. Options [I]

- **A. Run the Q9 race** (§4, item 1). It is the only record-motivated computation not yet run that touches three
  inputs at once. A pass would be the first evidence for the "one sector" picture. Even at net 0, the trade is
  testable (L3).
- **B. Keep door 0 as the standing line,** with the specification as its acceptance test. New ideas can be screened in
  hours. Target the pure-spinor question first.
- **C. The θ̄ check** (§4, item 3). It is a risk check for the papers rather than progress on the count.
- **D. Treat the specification as a stated result in the papers.** BIG now carries it in §`sup:sub:conditions`. This
  goes alongside A–C, not instead of them.
