# Higgs Parity on the two-step line: scoping (HP) and numbers test (HPN)

12 November 2026. Main session, two readers (literature L, record R), one frozen numbers test.
Asked by the author on 12 Nov: "do both the scoping and the numbers run".

**Status: exploratory and unrefereed. Closed by the author's decision of 12 Nov (§0). Four record files were changed
afterwards, by dated additions only: SPEC records the decision, and the by-products of §9 were applied at the
author's instruction. Nothing is committed.** *14 Nov (record update): committed since, in 4d9e5e2 (12 Nov).*

Tags: [R] the record, with file and line; [L] the literature as read by reader L; [C] computed here; [I] my
inference; [A] argued. "Checked" means I opened the line myself after the reader quoted it. Aliases: SPEC =
`../dynamics_blueprint_2026-10/SPEC.md`; CKB = `../cone_k2_scoping_2026-11-09/B_REPORT.txt`; BAUL =
`../../RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md`; TJ = `../../RESULTS_2026-09-24_adjoint_parity_tests.md`;
JP = `../joint_package_k2_2026-10-15/NOTE.md`; OA = `../obstruction_audit_2026-10-28/NOTE.md`; LL =
`working/L_literature.txt`; RR = `working/R_record.txt`.

## 0. Verdict

- **HP-CLOSED.** The closure is K2's fermion half, which the author kept on 12 Nov.
  - *The decision.* The note as first written left one call to the author (§1.3, §8). Asked on 12 Nov "Should the
    9 Nov exception in K2 be extended to fermions with c = +1?", the author answered "No, keep K2". It is recorded in
    SPEC §0 and under K2′, marked *12 Nov*.
  - Had the exception been extended, the word would have been HP-RAISES-COUNT, with generic predictions (§4, §5).
- **In neither branch does the count of declared inputs fall.** HP-LOWERS-COUNT is not reached.
- **The numbers test is HPN-AGREE** (§6). The agreement is real, it is published, and it is not the bundle's.

The argument in five steps:

1. A Higgs doublet that is not in a bidoublet has odd SU(4) quadrality [I, one line, §1.1]. Every fermion that can
   then mediate a quark or lepton mass has c = +1 [I, one line, §1.2; L: every published version].
2. SPEC lists a fermion with c = +1 as a falsifier of strict K2, at any mass (SPEC l.190–191, checked). The 9 Nov
   exception was argued for a scalar only.
3. Without such fermions the masses can only come through the menu's own (1,2,2) and (15,2,2). The light Higgs then
   has a bidoublet share. The mechanism tolerates at most 10 % [L], and at that share the top Yukawa of the bidoublet
   is non-perturbative below the SU(4) scale [R + I]. So the mechanism's one relation is lost.
4. With such fermions admitted, the proposal is the Hall–Harigaya model. Its content is the record's own generic
   comparator (CKB l.360–364, checked). Two signs of the list lose their object and θ̄ may; three to five declared
   items of content come in. Net 0 to +4.
5. The relation among M_t, M_h and α_s holds: 172.55 to 172.79 GeV predicted against 172.57 ± 0.29 measured, with no
   fitted parameter. A generic left–right model with doublet Higgs fields gives the same.

Priors stated in `BRIEF.txt` before any reading: CLOSED 20 %, RAISES-COUNT 30 %, LOWERS-COUNT (GENERIC) 30 %,
(SPECIFIC) 2 %, UNDECIDED 18 %. I had 32 % on a falling count. That was wrong in direction.

## 1. S1, admissibility

### 1.1 The scalar

- **The Higgs doublet must have odd quadrality if it is not in a bidoublet** [I].
  - Y = T₃R + (B−L)/2. The Standard Model doublet has Y = ½.
  - With half-integer T₃R, B−L is even and c = exp(3πi(B−L)) = +1. The field is a doublet of SU(2)_L and sits in an
    even-dimensional SU(2)_R multiplet: a bidoublet type, such as (1,2,2) or (15,2,2).
  - With integer T₃R, B−L is odd, so c = −1. The mechanism needs T₃R = 0: any other field with a vacuum value at
    v′ that breaks its accidental symmetry spoils it [L: arXiv:1803.08119 Eq. (49)–(51); LL l.42–47].
  - The literature agrees: "they cannot live in a 10, since this contains a (1,2,2)" [L: arXiv:1803.08119; LL l.137–138].
- **X_R (4̄,1,2) is admissible since 9 Nov**, on the author's decision, if its discrete ℤ₂ confines or is Higgsed
  together with Pati–Salam (SPEC l.103–105, l.184–189, checked).
  - The basis is argued, not proved, with Fradkin–Shenker cited from memory [R: RR R1.2].
  - The decision carries two riders: "It reopens nothing: it is the declared cone again", and "its local physics is
    the product form's (scoping B: RAISES-COUNT)" (SPEC l.187–189, checked).
- **X_L (4,2,1) is covered by the general clause and was never examined** [R: RR R1.2]. The 9 Nov sentences name only
  the (4̄,1,2).
- **The Standard Model Higgs inside X_L: no record sentence** [R: RR R1.3].
  - [I] The state-form argument does cover it. With one ℤ₂ τ acting on X_L and X_R alike, every τ-invariant state
    made of X_L, X_R, the 16s and gauge fields obeys (−1)^{2s}·c = +1. That is the referee's one-line theorem for X_R
    (`REFEREE_A.txt` l.127–128, as quoted in RR R1.4), unchanged.
  - The light Higgs is then the τ-invariant composite X_R X_L† along the vacuum direction. Its quantum numbers are
    the bidoublet's (JP l.224: N = X_R X_L†, "(1⊕15,2,2)").
  - A restored phase has no particle description for single X quanta (JP l.261–264, checked). So "no restoration"
    is needed for the Higgs itself, not only against defects.

### 1.2 The mediators

- **Every fermion mediator has c = +1** [I, one line].
  - The mass operators are (16-fermion)(16-fermion) X_L† X_R and their relatives. X has no renormalisable Yukawa
    coupling: "c = −1 on X, +1 on fermion bilinears; THEOREM" (CKB l.341, checked).
  - A fermion that couples linearly to (16-fermion) × X has c = (−1)(−1) = +1.
  - [L] Every mediator in every published version has even quadrality: singlets U, D, E, S; fermion bidoublets;
    (6,2,2), (6,1,1); (15,1,1) and (10,1,1); the 10, 45 and 54 of SO(10) (LL L3, l.1158–1170).
- **SPEC excludes them, unqualified** (checked):
  - l.115: "K2f, every fermion has c = −1";
  - l.190–191: "a superpartner, a gravitino, or any other fermion with c = +1 (for example a Pati–Salam-singlet
    fermion), at any mass, falsifies strict K2".
  - Scoping B already counted the same thing for the Majorana side: a completion by gauge-singlet fermions is "the
    states strict K2 forbids" (CKB l.341–346, checked).
- **The only other tree-level completion is the menu's own Dirac field** [I].
  - A boson that couples to the Dirac bilinear of two 16s is a (1⊕15,2,2): Φ and Σ. They are c-even and admissible.
    For the Majorana bilinear it is the (10,1,3), again the menu's.
  - They reach X through the trilinear μ_Φ X_L†ΦX_R, which the record has (TJ l.299–300, checked).
  - Integrating Φ out gives the Higgs-Parity operator. Equivalently the light Higgs has a bidoublet share. That is the
    record's doublet content (BAU-L, M-J, S-ν), read at the end where the share is small.
- **That end fails by the mechanism's own condition** [L + R + I].
  - [L] Hall and Harigaya, appendix A, Eq. (51): "Requiring λ_SM(v′) ≲ 1e-2 implies that the light SM Higgs contains
    no more than 10% of φ" (LL l.44–47). They take the mediators to be fermions because "extra scalars near v′
    require further fine-tuning" (LL l.55–56).
  - [R] The bidoublet's top Yukawa is y_t^PS = y_t^SM/cos θ, with cos²θ the bidoublet share (BAUL l.353–354, checked).
  - [C] y_t^SM = 0.521 at 3.4e10 GeV (`numbers/hpn_followup_run1_output.txt`, F0). At a share of 10 % the bidoublet's
    Yukawa is 1.65.
  - [R] BAU-L's indicative running: from 4.5e13 GeV the coupling reaches 4π below the reduced Planck mass for
    y_t^PS ≳ 1.2–1.5 (BAUL l.361–363, checked).
  - [C, one loop, indicative: `numbers/hpn_note_yukawa_pole.py`, with BAU-L's two Yukawa coefficients 9/2 and 7]
    From 1.65 at 3.4e10 GeV the coupling reaches √(4π) between 1.6e12 and 2.7e13 GeV. That is three decades below
    the SU(4) scale of 3e16 GeV. A share of 25 % is safe up to about 5e16 GeV or beyond.
  - The relation of §6 needs the boundary value to 0.002, five times tighter than 1e-2 [C: slope −0.0064 per GeV].
    Scaling their bound linearly, the share must be 2 %, and the Yukawa 3.7, above √(4π). I have not rederived
    their Eq. (51).
  - So with the menu's bosons alone, either the top Yukawa is non-perturbative or the relation is lost. With an
    X_L share of 13–51 %, that is a bidoublet share of 49–87 %, the model is BAU-L's, and M-J tests an X_L share
    of at least 13 %. The record has both (M-J's run 2 belongs to another session and has no label yet; RR R3.5).
- **Hence HP-CLOSED as SPEC stands.** What closes it is one unqualified sentence of SPEC and K2f.

### 1.3 The extension that would admit the mediators (the author's call)

- [I, one line, unrefereed] Give the mediators τ = −1. Then every field has (−1)^{2s} = c·τ: X (boson, c−, τ−),
  mediators (fermion, c+, τ−), the 16s (fermion, c−, τ+), gauge fields (boson, c+, τ+). So every τ-invariant state
  has (−1)^{2s}·c = +1. The argument is the one the 9 Nov decision rests on, with the same phase statement: τ is
  Higgsed together with Pati–Salam by ⟨X_R⟩.
- This is K2′ with h = τ, "recorded and not adopted" (SPEC l.177–183, checked).
- The record has not decided it. The nearest case says "The argument for it is missing" and "That is the author's
  call" (`../dm_job_scoping_2026-11-11/NOTE.md` l.593–602, checked; there for a continuous hidden group).
- What the extension costs, in the record's words:
  - the falsifier keeps no content for a τ-odd fermion. A Pati–Salam-singlet fermion would falsify nothing once
    declared τ-odd. Scoping B: "The programme's only falsifier" and "The natural Majorana completion, singlet
    fermions N, is exactly such a state" (CKB l.307–309, as quoted in RR R1.4);
  - K3 and H16: "No fermions are added". Whether added fermions are admissible content is already listed as the
    author's (`../qg_s_scoping_2026-11-11/SCOPING_REPORT.txt` l.41–43, as quoted in RR R6.2);
  - the papers' main theorem names (4,2,1) and (4̄,1,2) scalars as inadmissible (restatement l.1595–1596, as quoted
    in RR R12.7). The papers were not changed for the 9 Nov decision. This proposal would make that exception
    load-bearing.

## 2. S2, the record

Against, strongest first:

1. **The mediators** (§1.2). On record the only source of quark masses is the bidoublet, and BAU-L treats a pure-X_L
   Higgs as the edge of its chart (BAUL l.356–360, checked).
2. **The count.** Scoping B, refereed: the product form is "RAISES-COUNT ... net +2 to +5" and "NET-ZERO on (i)"
   (CKB l.499–501, checked). It kept the bidoublet throughout and never evaluated a sector without one [R: RR R2.3].
   So it does not decide this proposal, but its items carry over.
3. **Genericity.** "Under K2′ the candidate's content is that comparator. So every product-form result fails S4 by
   construction" (CKB l.362–364, checked).
4. **The coincidence is not two equal numbers** [R: RR R12.3, R4.1].
   - Higgs side: 3.16e10 GeV at two loops, 4.5e10 at three, 1.3e10–9e10 over one standard deviation of M_t.
   - Gauge side: 3.24e10 GeV at two loops and 1.39e10 at one loop, computed for the triplet content with a bidoublet.
     The record has no line for doublets without a bidoublet. §6 supplies it.
5. **Old idea E6** (25 Oct audit, an unrefereed agent report, checked at l.244–270): "λ(Λ) = 0 → m_H" is "DEAD (generic
   SM near-criticality; no bundle content left)". It already has "λ_SM = 0 at μ = 3.2e10 GeV".
6. **Every m_R-dependent pass sits at or near 4.5e13 GeV** [R: RR R8.1]: Test LR's FIT, Tests M, T4, M-Σ, BAU, BAU-S,
   BAU-D, BAU-L, S-ν, GL-W/NR/NT/JN, the proton estimate, the monopole mass and Gμ. None was run near 3e10 GeV.
   - With M_νD = M_u a right-handed mass of 2.5e10 GeV gives 0.19 keV: "That is dead"
     (`../kk_repair_2026-09-27/SYNTHESIS.md` l.134–135, as quoted in RR R4.4). T0 is not forced [R: RR R6.4].
7. **History.** Walls, monopoles and "no restoration" move with the scale. Reheating must stay below 3e10–9e10 GeV.
   Gauging parity is "a proposal; the author has not adopted it" [R: RR R9.4].
8. **Policy.** The 7 Oct decision closed completion tests whose outcome bears on generic left–right Pati–Salam models.
   The 29 Oct decision closed the search. The author asked for this scoping, so it was done.

For:

1. **The corrected J2 admits the two-step line** (SPEC l.271–291, checked). One step against two is premise
   question (b), open and the author's [R: RR R4.3].
2. **The three-coupling value of m_R has a structural reason.** GAP5 (refereed; REPORT l.16–21, checked) uses "the
   one-loop invariant 3aL − 2a3 − at" of the triplet content: where it vanishes, m_R is "the record's
   three-coupling value", whatever the matching scale.
   - [I] The reason is 3b_L − 2b_3 − b_{B−L} = 0. Any content with that property has the same m_R at one loop.
   - [C] The doublet content without a bidoublet has it: b = (−7, −19/6, −19/6, 9/2). The bidoublet alone adds
     +1 and the triplet pair −1, which is why the record's triplet content has it and the record's doublet content
     with a bidoublet does not (reader R's arithmetic, RR R12.4, confirmed).
   - [C] In Standard Model terms: m_R is where the measured couplings satisfy 5/α₁ − 9/α₂ + 4/α₃ = 0 (α₁ in the
     SU(5) normalisation). That is 1.386e10 GeV at one loop, for both contents, equal to GAP5's control value.
3. **θ̄.** The record's regeneration mechanism needs a bidoublet coupled to quarks, the (15,2,2) or a second Yukawa
   matrix, and a complex Majorana coupling on the triplet [R: RR R7.1]. None is in the proposal. The θ̄ scoping names
   the two bidoublet-free models as "the models that work", at abstract level, and never scoped them [R: RR R7.5].
4. **The vacuum line is healthy with the bidoublet heavy** and fails when one of its doublets is tuned light
   (SPEC l.313–321, as quoted in RR R6.3). A light doublet that is not in the bidoublet was never tried there.

Not found in the record: any link between λ_SM = 0 and a gauge-coupling scale; "universal seesaw" as a mechanism;
leptogenesis with W_R below 9.5e12 GeV; sterile-neutrino dark matter in left–right models [R: RR closing list (c)].

## 3. S3, the literature

Reader L read the four core papers, the 2023 follow-up and de Vries–Draper–Patel in full, and five more in the
parts that matter (LL header). I confirmed on the arXiv listing pages that arXiv:2506.20708, 2512.25028 and
2610.39697 exist with the titles, authors and dates L gives. The formulas below are L's transcription.

- **Mechanism** [L: LL L1]. V = −m²(|H|²+|H′|²) + (λ/2)(|H|²+|H′|²)² + λ′|H|²|H′|². The hierarchy v ≪ v′ needs
  λ′ → 0. The quartic then has an accidental SU(4), the light doublet is its Goldstone boson, and λ_SM(v′) = 0 at
  tree level. The realistic vacuum exists only at λ′ ≈ 0 and is selected at one loop.
- **The boundary value at one loop** [L: arXiv:2506.20708 Eq. (16)], in MS-bar at μ = ⟨H_R⟩:
  λ = (3y_t⁴/8π²) ln(y_t/e) + (3g⁴/64π²) ln(e^{2/3}√2/g) + (3(g²+g′²)²/256π²) ln(2e^{4/3}(g⁴−g′⁴)/(g⁴(g²+g′²))).
  [C] It is −0.0032 at 3.4e10 GeV. The older papers print e and e² for e^{2/3} and e^{4/3}.
- **Versions** [L: LL L7]. The authors' preferred chain is SO(10) × CP → 3221 × P → SM. SU(4) breaks near the
  unified scale through the (15,1,1) direction of a 45. The Higgs doublets sit in a scalar 16. Their coloured
  partners are "assumed to acquire a mass of order the unification scale" by a tuning "as in the standard
  doublet-triplet splitting". No paper runs a chain 422 → 3221 → 321 with separate scales, which is the proposal's.
- **What they predict** [L]. v_R = 1e10–1e13 GeV; α_s(M_Z) = 0.1175 + 0.0008 (m_t − 172.6 GeV)/0.29 GeV
  (arXiv:2506.20708 Eq. (2)). [C] The record's engine reproduces this to 2e-5 (§6).
- **Costs the papers state or others found** [L: LL L9]:
  1. θ̄ at two loops. Banno, Hisano, Kitahara, Osamura (arXiv:2610.39697, v1 of 29 Oct 2026, unrefereed): with the
     top partner at v′ and hierarchical mediator masses, |θ̄| is typically 1e-5 to 1e-6. Escape needs mediator masses
     degenerate to 1 % (up) and 0.01 % (down), or aligned mixings. Not yet answered in print.
  2. The top mediator must sit at v_R. That alone moves the predicted scale by up to a factor 4.
  3. Parity must be exact and gauged. Its walls are then exactly stable: the inflation scale and the maximum
     temperature lie below v_R.
  4. Gravity: the operator (|H|²−|H′|²)GG̃/M_Pl² needs v_R ≲ 1e12–1e13 GeV. That holds at 3e10–9e10 GeV.
  5. With the coloured partners at v_R instead (Babu–Biswas, arXiv:2512.25028) there is a one-loop θ̄, and SU(4) is
     broken at v_R ≈ 5e13 GeV, where the quartic condition fails unless thresholds move it by a factor 10–100.
  6. Leptogenesis is natural for v_R ≳ 1e12 GeV. Lower needs non-thermal production (≳ 1e11 GeV) or right-handed
     neutrinos degenerate to 1e-6.
  7. Dark matter: "the simplest theories ... do not include an exotic dark matter candidate". The keV right-handed
     neutrino is long-lived, not stable, and needs y ≲ 3e-13 and M_1/M_{2,3} ≈ 1e-12.
  8. With flavour and leptogenesis fitted, the authors prefer v_R = (4–10)e12 GeV, where "we expect α_s to increase
     and m_t to decrease relative to the current central values".
- **Reliability** [L: LL L1 items 9–10]. Several printed coefficients disagree between the papers. None should be
  copied without rederivation.

## 4. S4, the count

**As SPEC stands.** The proposal reduces to the record's doublet content with a bidoublet. Scoping B's count
applies: +2 to +5, and the relation and the θ̄ argument are gone. Nothing new.

**With the extension of §1.3, two steps, and SU(4) broken by a (15,1,1).** In the units of the crux table:

| entry | under the proposal | change |
|---|---|---|
| (i) the Majorana vacuum | the charge half is automatic, since a doublet has one orbit; the colour half becomes the adjoint's orbit and the sign that makes the lepton-like doublet the light one | 0 to +1 |
| (ii) the doublet splitting | no object: one doublet on each side | −1 |
| (iii) | no object; it followed from (vi) | 0 |
| (iv) the (15,2,2) above the (1,2,2) | no object | −1 |
| (v) two tunings | two tunings: the doublets' mass against M_C, and λ′ → 0 | 0 |
| (vi) families and Yukawa matrices | families unchanged; the matrices become mediator couplings and masses | 0 |
| (vii) the reading | unchanged | 0 |
| θ̄ | zero at tree level and one loop; at two loops a declared degeneracy or alignment, unless the 2026 preprint is wrong | −1 to 0 |

- Table net: −3 to −1.
- For (i): the adjoint's orbit is SU(3) × U(1) over 92 % of a declared box, which the record reads as "a W1-type
  premise again"; the ordering adjoint ≫ X "was not in this scan"; the alignment needs "one relative sign"
  (TJ l.237–247, l.632–645, l.685–690, as quoted in RR R5.1). With the Wilson line W_B instead, the sector is
  declared and costs 4–11 items (JP l.525–526, as quoted in RR R5.2).
- Added, counted as the record counts fields, sectors and premises (`REFEREE_B.txt` l.184–190, as quoted in RR R2.2):
  - +1, X_L and X_R, fields outside the menu;
  - +1, the (15,1,1) and its potential, a declared extension with free couplings;
  - +1 to +2, three families of c-even fermions, of at least two types;
  - 0 to +1, the premise that the three couplings meet at M_C. Without it v_R is fixed by λ = 0 alone and there is
    no relation.
- Beside the table, as readings: the gauged ℤ₂ on X and the mediators; gauged parity; two steps instead of one.
- **Net 0 to +4.** The count does not fall. The corner with net 0 needs θ̄ removed outright, (i) restated at no
  cost, one mediator item, and the unification premise not counted.
- Against scoping B's product form (+2 to +5) the proposal is better by two signs and perhaps θ̄, and worse by the
  SU(4) breaker and the mediators.
- Lost: the falsifier for τ-odd fermions; the forced triplet; every m_R-dependent pass until redone; the gauge-loop
  line, which is the decuplet's; the texture T0. And [I] the Higgs is no longer a field of the menu: the proposal
  keeps the group, parity and the 16, and replaces the construction's Dirac sector.

The claimed gains of `BRIEF.txt` §2, one by one:

| claimed | found |
|---|---|
| (ii), (iii), (iv) stop being declared | (ii) and (iv) lose their object, paid for with content |
| θ̄ stops being declared | at tree level and one loop yes; at two loops contested |
| no vacuum-direction choice at the left–right step | true for the charge half; the colour half moves to the SU(4) breaker |
| one relation among M_t, M_h, α_s | yes, HPN-AGREE; generic |
| dark matter inside the 16 | no: not stable, and it needs two declared hierarchies |
| leptogenesis | not at the relation's scale without degenerate right-handed neutrinos |

## 5. S5, genericity

- The proposal is the published Hall–Harigaya left–right model with the record's name for the SU(4) step.
- Its Higgs content is the record's practical S4 comparator, so nothing it yields can be labelled the bundle's.
- What it takes from the fibre is the Pati–Salam group, exact parity and g_L = g_R. That is the list of the 7 Oct
  decision.
- The bundle does fit the model in two places, and neither makes the result specific: its parity is a reflection
  joined to the left–right exchange, which is the parity the mechanism needs; and equal couplings at the cutoff are
  the premise that the three couplings meet. A generic model declares both.
- So HP-LOWERS-COUNT (SPECIFIC) is excluded in every branch.

## 6. S6, numbers

Test HPN: `numbers/HPN_PROTOCOL.txt`, frozen prefix sha256 3dd3fd57…cca1d8 at 2026-11-12T00:17:24Z, run 14 s later,
no deviation. Controls K1–K5 all pass. Unrefereed.

- **Question.** Take the doublet content with no bidoublet. Fix v_R and M_C by g₃ = g_{B−L} = g_L = g_R at M_C. Is
  λ_SM(v_R) = 0 at the measured top mass?
- **Result** [C]. M_t(pred) = 172.547 GeV against 172.57 ± 0.29. The registered variants move it by at most
  0.348 GeV. Bound 0.928 GeV. **HPN-AGREE.**
  - v_R = 3.42e10 GeV and M_C = 3.03e16 GeV at two loops; 1.39e10 and 9.4e16 at one loop.
  - The one-step scale fails the same condition: 171.23 GeV at 4.518e13 GeV, 1.34 GeV low.
- **Follow-up, unregistered** [C] (`numbers/hpn_followup_threshold.py`; protocol R7). The frozen test used a
  tree-level zero because the closed formula was not in hand. With the papers' one-loop value and conventions:
  - M_t(pred) = 172.79 GeV; read the other way, α_s(M_Z) = 0.11744 at the measured top mass;
  - the 2025 paper's own Eq. (2) gives 0.11742. The record's engine reproduces the published relation;
  - the registered variant for the boundary value (−0.001) understated it by a factor of three. The largest single
    shift is +0.53 GeV, above the registered 0.348. The word does not change.
- **Not included**: the mediators, in the running and in the boundary value. [L] The top mediator alone moves the
  scale down by up to a factor 4, about −0.4 GeV in M_t.
- **How much it is worth** [I, crude]. The prediction is 172.4–172.8 GeV with about ±0.5 GeV of theory and
  parametric spread. The scale where λ_SM vanishes runs from 1e6 GeV to the Planck mass over 6 to 9 GeV of top
  mass (one decade per 0.5–0.7 GeV). So by this measure the agreement had a chance of roughly one in six to one in
  nine. It is weak evidence. It uses no fitted parameter, which Test M's 173.53 GeV did.
- **Which record numbers would move**: all of §2 item 6. At v_R ≈ 3e10–9e10 GeV, reheating must stay below v_R and
  the right-handed masses lie at or below it.

## 7. S7, what would change the verdict

- **From HP-CLOSED to HP-RAISES-COUNT**: the author extends the 9 Nov state form to τ-odd fermions with c = +1 and
  admits added fermions against K3 and H16. Nothing else is needed for admissibility. *12 Nov: the author decided
  against the extension.*
- **The admissible analogue is already in the record, and it is not clean** [I + R]. Added after the decision.
  - The mechanism's condition λ′ = 0 says that the quartic of the pair (H, H′) depends on |H|² + |H′|² alone. That
    is a shape-blind quartic: premise B1 for two fields, with a mass term.
  - The gauge-loop line holds the same fact for the record's own content, where the Higgs is the menu's bidoublet
    and needs no mediator. Its control for an exact O(n) quartic is "Lam_eff = 0 with a tree radial mass"
    (`../gl_mechanisms_2026-11-06/scope/SCOPING_GLI_GLO.txt` l.113–115, checked).
  - Test GL-T, refereed, is that reading with B3 dropped: "one common shape-neutral mass term". Its verdict is
    UNCONTROLLED: "the exchange K²/(4B_rad) = 0.049–0.061 still beats Λ_h = 0.034–0.042 at every window solution",
    and the window exists only through a one-loop correction of "four to six window widths in λ"
    (`../gl_mechanisms_2026-11-06/NOTE.md` §7.1, checked).
  - So in the record's content the boundary value is a small difference of large terms, where the two-field
    mechanism has −0.003, computed. Moving that benchmark to the three-coupling point would change its target from
    −0.0086 to 0, not its structure. That is an expectation, not a result: below M_C the arena has 20 real scalars
    instead of 128 or more, and the gauge-loop notes have no two-step run (grep, 12 Nov). I do not propose one. *12 Nov, later: run at the author's request (`../gl_two_step_scoping_2026-11-12/NOTE.md`; refereed once, `DISPOSITIONS_TS.txt` takes precedence): TS-RAISES-COUNT. With the boundary below M_C and a run longer than about half an e-fold the scale failure is lost on the 20 scalars; the light Higgs and sign (ii) are not; the net count rises by at least 3.*
  - [C] The relation of §6 holds for the record's triplet content as well (172.563 GeV, protocol R5). In that
    content nothing makes λ_SM(m_R) vanish.
- **From HP-RAISES-COUNT to a falling count**: I found no route. It would need the SU(4) breaker and the mediators to
  come at no declared cost, which means deriving them from the construction. The menu does not contain them.
- **A source of the top Yukawa with no c-even fermion and no bidoublet share**: none exists at tree level (§1.2).
  [L] "There is no version without mediators."
- If the branch is opened anyway, the first three computations are generic and each can kill it:
  1. the two-loop θ̄ for the mediator set actually chosen (the 2026 preprint treats singlet quarks only);
  2. the chain 422 → 3221 → 321 with the adjoint above X, which neither the record nor the literature has run;
  3. baryogenesis at v_R below 1e11 GeV.
  I do not recommend them: under the 7 Oct screen none bears on the bundle.

## 8. For the author

1. **Extend the 9 Nov decision to fermions, or not.** If not, this line is closed. If yes, the strict reading keeps
   its name but its falsifier no longer excludes a singlet fermion, and the branch is the published model.
   *Answered on 12 Nov: not extended. The line is closed.* The neighbouring case of a confining continuous hidden
   group (`../dm_job_scoping_2026-11-11/NOTE.md` §3.8) was not asked and stays open there.
2. **Premise (b), one step or two.** Still open. This scoping adds one fact to it and needs no decision: the
   three-coupling value of m_R is a property of the measured couplings alone at one loop, and it coincides within
   errors with the scale where λ_SM vanishes.
3. **Whether to referee** this note and Test HPN. Until then both are unrefereed.

## 9. By-products for the record (applied on 12 Nov)

Applied on 12 Nov after the decision: two dated notes in SPEC (§0 and K2′, 11 lines) that record it.

*Applied on 12 Nov, later, when the author answered "Apply them".* Each is a dated addition marked unrefereed; no
existing sentence was removed and no verdict changed.
- Items 1 and 2: a dated note in SPEC J2 (10 lines) and one in `../obstruction_audit_2026-10-28/NOTE.md` §2, after
  the sentence on PA l.117–119 (15 lines). The supporting check is saved as `numbers/hpn_note_invariant.py` with its
  output.
- Item 3: a bracketed qualifier after the sentence in
  `../old_ideas_audit_2026-10-25/working/kill_audit_K3_ew_cc_cosmo.txt`, entry E6 (7 lines).
- Item 4: a bracketed correction in `../qg_s_scoping_2026-11-11/SCOPING_REPORT.txt`, item (a) of the fermion
  choices (7 lines). The group theory was rechecked first: the scalars that could couple a (4,1,1) fermion to the
  16 are of the types (1 or 15, 1, 2), (1 or 15, 2, 1), (6 or 10, 2, 1) and (6 or 10, 1, 2), all c-even.
- Not touched: `START_HERE.md` and the files of the frozen tests. START_HERE carries another session's uncommitted
  edits, so this scoping is not yet listed there.

The four items as proposed:

- **OA §2 and SPEC J2**: one sentence that the three-coupling value is content-independent at one loop for every
  content with 3b_L − 2b_3 − b_{B−L} = 0, that it is the zero of 5/α₁ − 9/α₂ + 4/α₃ (1.39e10 GeV at one loop), and
  that the doublet content without a bidoublet has v_R = 3.42e10 GeV, M_C = 3.0e16 GeV at two loops.
- **The record now links its two "3.2e10 GeV"**: the link is Hall and Harigaya's (JHEP 10 (2018) 130), and its
  class is generic.
- **E6's sentence** "It is also not a natural condition in LR models" holds for a bidoublet Higgs. For Higgs
  doublets that are parity partners it is the tree-level condition. A qualifier, no change of verdict.
- **`../qg_s_scoping_2026-11-11/SCOPING_REPORT.txt` l.214–223**: the clause "or a (4bar,1,2)" for a Yukawa coupling
  of a (4,1,1) fermion to the 16 does not look right: the scalar needed has even quadrality (reader R's flag, RR
  R6.2; I agree by the same count). That scoping is unrefereed.

## 10. Limits

- Unrefereed throughout. The readers were each one agent; I checked the decisive lines, not all of them.
- I did not rederive Hall and Harigaya's 10 % bound, and my tightening of it to the relation's precision assumes a
  linear dependence on the share.
- The Landau-pole statements are one-loop and indicative.
- §1.3's argument is mine and inherits the status of the 9 Nov argument: argued, with Fradkin–Shenker cited from
  memory in the record.
- The θ̄ entry of the count rests on a two-week-old preprint that treats singlet quark mediators only.
- HPN has no mediators, no two-loop Pati–Salam phase above M_C, and thresholds only as offsets.
- Not opened by either reader: Babu–Mohapatra 1990 in full; parts of five papers; numbers that exist only in
  figures; the record's BAU-S and BAU-D results files, NG-V5 and door H22 (LL Part C; RR closing list).

## 11. Files

- `BRIEF.txt`: the proposal, the screens, the verdict words and the priors, written before any reading.
- `working/BRIEF_L.txt`, `working/L_literature.txt`: reader L, 1372 lines.
- `working/BRIEF_R.txt`, `working/R_record.txt`: reader R, 1755 lines.
- `numbers/HPN_PROTOCOL.txt`, `HPN_FREEZE_WITNESS.txt`, `hpn.py`, `hpn_controls_run1_output.txt`,
  `hpn_run1_output.txt`, `hpn_run.json`: the frozen test.
- `numbers/hpn_followup_threshold.py`, `hpn_followup_run1_output.txt`, `hpn_followup_run1_console.txt`: the
  unregistered follow-up.
- `numbers/hpn_note_yukawa_pole.py`, `hpn_note_yukawa_pole_output.txt`: the indicative estimate of §1.2.
- `numbers/hpn_note_invariant.py`, `hpn_note_invariant_output.txt`: the one-loop invariant and its zero (§2).
