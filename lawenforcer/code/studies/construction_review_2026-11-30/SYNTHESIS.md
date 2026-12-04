# Whole-construction review: synthesis (30 Nov 2026)

*At the author's request ("review the construction in its entirety, and figure out where we might have taken a wrong
turn, or where something might work differently than we thought"). Five independent reviews, each with its own lens
on the decision tree of BIG Part 0 (big.tex l.444–620): REVIEW_L1_foundations (nodes A–C), REVIEW_L2_type_finite
(D–E and the NCG framework), REVIEW_L3_decisions_dynamics (F–I, author decisions), REVIEW_L4_history (phase
transitions), REVIEW_L5_outside (unanchored outside view). Main session synthesis; the key claims marked [checked]
were verified at source by the main session. Unrefereed.*

## 1. Short answer

**No mathematical error was found anywhere in the chain.** All five reviewers re-derived or spot-checked the core
(inertia (6,4) at λ = −½, condition (P), the conformal-sign/chirality link, the branching to (4,2,1)⊕(4̄,1,2), the
unitarity argument, KO classes, R = −9, the lock, the vacuum-as-one-condition theorem), and every closure they examined
holds *in its own setting*.

**The wrong turn, if there is one, is a framing choice, and four of five reviews independently name the same one:**
the construction uses the space of metrics as a **selection rule for the type of a separate gauge bundle** (premise
K1; Cor. cor:separate, big.tex l.2883–2890; S8's premise (A2)). Once the physical Pati–Salam bundle and its fermions
are separate from the fibre, nothing metric-specific can couple to them, so the later outcomes — no geometric gauge
fields, no vacuum selection, no numbers, no families — were structurally expected rather than independent failures.
The September design report already predicted this in one line: "What it does not predict: N_gen, any mass, any mixing,
any scale" (design_report.md:112; L4).

## 2. The central finding: the separation step (K1 / A2)

- **A tension inside the selection** [checked]. The Pati–Salam type is selected by a theorem that *needs* the Lorentz
  group to act on the internal space (premise (N0); big.tex l.1056–1090). Without (N0) the same theorem's only further
  case is a Lorentz-trivial bundle with a positive form: **ten scalars, ordinary SO(10)** (big.tex l.1085–1086). The
  physical reading then removes the Lorentz action (cor:separate: otherwise "the graviton would carry colour"). So
  the physical bundle inherits the type (6,4) → Pati–Salam from an object it is declared separate from. Read with its
  own machinery, the separated reading returns SO(10) (L1 #1).
- **Under the geometric rotations the 16 has integer spin** [checked numerically: the DeWitt (6,4) split carries
  rotation spins 2⊕0 and 1⊕0; BIG l.1834–1838 says so]. The 16 becomes a fermion generation only after the Lorentz
  action is discarded (L5).
- **BRST** [checked, S8 rem:osp l.724–745]. The (6,4) is a (4,4) block of gauge-paired directions plus the two graviton
  polarisations; the BRST cohomology of the spinor module is one line per half-spin module, so the 16 is not in the
  physical sector of the graviton field space. S8 records the referee objection as "not answered; confirmed in its
  sharpest form"; BIG never mentions it (L1 #2).
- **Gap in BIG's presentation**: the identification of the physical fermions with the fibre's half-spinor is a premise
  ((A2), called "the main missing step" in S8 l.2601–2611) but BIG's tree has no node for it and grades D2 "T" (L1 #1).

**Reading.** This is not an error: the record states each piece. But it is the step on which everything after it
depends, and the record presents it as a technical corollary rather than as the programme's central premise. The
honest summary of what the geometry does is: *if* the internal space is a Lorentz-covariant natural bundle with
positive gravitons, its type is (6,4) and its chiral content is one Pati–Salam 16 — and *then* a separate bundle of
that type is posited. The "two bits" estimate (L5: PS rather than SO(10)/SO(9)/SO(7)×SO(3), and chirality) is a fair
measure of what the geometry supplies.

## 3. Places where something works differently than the record presents it

These change no theorem; they change what the closures are conditional on.

1. **Uncounted choices carry the closing** (L3). Strict K2 (decided 16 Oct, kept 9 and 12 Nov), exact parity and
   one-step breaking are not in the ledger but do most of the closing (BIG l.5053 admits "largely by premises and
   screens"). Reversing strict K2 reopens Higgs parity, whose M_t–M_h–α_s relation agrees with data (172.55–172.79 vs
   172.57 ± 0.29) — but [checked] this is the **published, generic Hall–Harigaya relation** (higgs_parity_scoping NOTE
   l.25, l.36–40), not a prediction of the metric. What reversing K2 buys is known physics to inherit, not new physics.
2. **One-step breaking was never relaxed for the spectral relations** (L3 W2). The spectral-action top-mass exclusion
   (node J1, grade E) was run only at one step; the obstruction audit lists the two-step sum rule as NOT CHECKED. At the
   two-step corner where the couplings meet (Λ = M_C ≈ 2.3e15 GeV, m_R ≈ 3e10 GeV) the reviewer reports a coincidence
   with λ_SM = 0. **The only test found that could turn one of the construction's own excluded numbers into a
   survivor** (about one day; existing two-loop engine).
3. **The vacuum datum's "orientation half" is a spectral-action artefact** (L2 #1). On the conventional arena (an
   elementary (10,1,3) without the sextet) rank one implies the D5 product and the datum is Li's sign; the 8/7 window
   (node H3) holds only on top of the spectral coefficient. The reviewer's minimisation (scratchpad, not in the record)
   supports this. Inputs (ii)–(iv) are likewise defined against the spectral potential; against a generic LR–PS
   baseline they are ordinary coupling regions (L2 #2). The September design report recommended this re-basing.
4. **"Reconstructed from the fibre" overstates E2–E5** (L2 #3): wherever the fibre's own NCG data differed from the
   standard triple (carrier, Krein form χ₋, Clifford generators), the standard triple won. KO-six follows on the
   Chamseddine–Connes bimodule from the Majorana mass and doubling alone.
5. **Rule R5 is lopsided** (L3 W4): unweighted, its comparator absorbs the construction's own readings (so its second
   clause can never be met), and alternatives are charged for premises the main branch gets free.

## 4. History (L4)

Every large drop at every transition was justified, mostly by real errors (circular "flat, hence rank three"; the
false flat fibre; the strong-CP closure; the β-coefficient slip). Nothing dropped would lower the count if restored.
The weakness is in **recorded reasons**: several kills cite the wrong argument (Fact 3 for K3/ADE; Gate 690 for Y14;
a stale "~460σ" in LOGICAL_CHAIN l.256, l.1605) though the kills hold on other grounds. Two cheap re-examinations:
the density-weighted DeWitt form (the one λ = −½ is now justified by) flips the fibre curvature to R = +9/√|det q|
(half a day; likely no verdict moves); and the gauged Z₃ adopted 11 Nov gives 3 | N_gen through its anomaly, which
the 25 Oct audit's reason for closing that strand no longer covers (record work, 1–2 h; circular, as the record says,
but should be linked).

## 5. Ranked next steps

**A. Record and paper corrections (about a day, no new physics).**
- BIG's tree: add a P-graded node for (A2), the identification of the physical fermions with the fibre's half-spinor;
  re-grade D2 "T given (A2)"; port S8's BRST remark; qualify H3 ("on the spectral coefficient"); add the decuplet-only
  arena to H2 and tab:arenas; mark the ledger's baseline (L1, L2).
- Fix the misattributed kills and the stale LOGICAL_CHAIN lines (L4).
- Re-grade the verdict table under a uniform R5 and write the ledger against both baselines (L2, L3; half a day).

**B. The cheapest tests that could change something.**
1. The spectral relations at the two-step corner (L3 W2; ~1 day). Pre-register; the only candidate to revive a number.
2. K2′ + two-step run jointly through the 33-row door table (L3 W5; ~1 day, record-only): if more than about three doors
   reopen, the 29 Oct closure should be labelled "closed under strict K2 and one-step breaking".
3. The decuplet-only arena computation, archived properly (L2 #1; hours).

**C. Strategy.**
- **Publish the robust core on its own** (L5): the kinematic selection (condition (P) ⇔ Feynman–de Donder minimality;
  the conformal-sign ⇔ chirality link; Pati–Salam rather than SO(10); the reflection argument det Sym²A = (det A)⁵),
  with the separation premise stated up front, plus the lock theorem and the real-mass-shell classification for the
  NCG community. These are the results an outside reader will credit.
- **The deep open problem is the separation itself.** Metric-specific physics can only come from a mechanism that
  relates the physical bundle to the fibre. The record's routes all fail in their settings (soldering: integer spin;
  S5: no natural compact connection; BRST: the 16 is unphysical in the graviton sector; G2's KK/composite/lens routes).
  The one radical reading not obviously closed (L5): the fibre GL(4)/SO(1,3) as the vacuum manifold of metric-affine
  gauge gravity, with families from Ne'eman–Šijački world-spinor towers (door H8; L2 notes H8 leaves masses free).
  About two weeks of scoping; low prior; it is where the programme's starting object would do real work.
- **Do not reopen the vacuum search** under the present framing (L5, L3): its outcome follows from the separation.

## 6. What the reviews found solid

G1 (no natural gauge field), H1 (the vacuum as one condition) and the exchange-window theorem, the global-form screen,
the three-coupling lemma, E1 and Thm mt:datum, KO signs, D1–D3, the inertia table, (P), the chirality lemma, the
curved-fibre / Y14 closures (with an added general argument: neither fibre has a discrete series, so no family number
from fibre Dirac zero modes — rank criteria to be checked at source), and the honesty of the grading (A = "stopped,
not exhausted").
