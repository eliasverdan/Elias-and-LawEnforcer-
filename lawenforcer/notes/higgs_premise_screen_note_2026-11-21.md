# Higgs premise screen (HP): minimal premises for the light Higgs (21 November 2026)

*Author, 21 Nov: "what other simple basic premises could help for the higgs? the basic instinct is correct i think -
minimal topological, scale or energy premises similar to the no shape preference premise." Offered a frozen screen
like the 16 Nov premise inventory: "Yes, run the screen".*

- *Files:*
  - *`BRIEF_HP.txt`: frozen 17:13:52Z (witness `working/FREEZE_WITNESS_HP.txt`, prefix sha256 4499433c…dca8). It holds
    my 20 candidates, the target and my predictions.*
  - *`working/SCREEN_HP.txt`: the screening agent's report (785 lines). The agent added six premises, A1–A6.*
  - *`working/S/hp_numbers.py` and its output: arithmetic on GL-HS's and Test HSM's stored records.*
- *Method:*
  - *The candidate list is mine and not blind to the record. An agent that did not write it did the screening.*
  - *Record-only: no engine was run.*
  - *Not refereed, as with the 16 Nov inventory. I spot-checked five pointers (section 4).*
- *Tags: [R] record, [A] short argument, [I] inference.*

## 0. Short answer

**None of the 26 premises is a candidate.**

| class | count | premises |
|---|---|---|
| already tested | 12 | among H2, H4, H6, H7, H8, H11, H12, H13, H14, H17, H20 and A3 |
| conflicts with the gauge-loop premises or the data | — | among H4, H5, H6, H9, H13, H15 and H19 |
| restate an input | 2 | H1 in its unprotected form, A6 |
| cannot be formulated | 5 | H3, H16, H17, H18, A1 |
| misaimed (cannot move the Higgs by the factor needed) | — | H2, H5, H9, H10, H11, H18 and A4 |
| covered by GL-HS's and Test HSM's composition scans | 3 | H19, H20, A2 |

Many premises carry two labels, so the rows overlap.

**Why nothing survives** (the screen's §0.6, checked) [R, A]:

- **The observed Higgs needs a relation, not a limit.**
  - The light quartic is a difference: Λ_h, a tree coupling, minus K²/4B, a tree coupling squared over a loop-sized
    stiffness.
  - The window ±3 GeV fixes that difference to a width of about 25 % of Λ_h. So it needs K² ≈ 4BΛ_h (plus a small
    offset) to about ±12 %.
  - Sending any one lever to an extreme overshoots. A portal of zero gives 4Λ_h at m_R, i.e. M_h of about 144–150
    GeV.
- **The record's only tie of that kind is the Goldstone relation with a tree-level radial mass.** GL-O's control
  shows the light quartic vanishing there. "No scale" (B3) forbids the tree radial mass.
- **Dropping "no scale" does not rescue it.** That is H6, one shape-blind mass at the start, run as Test GL-T. GL-T
  does reach 122.3–127.4 GeV, but:
  - the tree-level tie fails there too, because the portal grows with the stiffness;
  - the window is reached only through a one-loop correction 4–6 window widths in size;
  - it sits near the Landau pole, with the singlet-channel amplitude at 0.8–0.97.
  The refereed verdict is UNCONTROLLED.
- **The protected forms of the tie are unavailable.** Higgs Parity is closed by the author's K2 decision of 12 Nov.
  Custodial Naturalness needs equal gauge charges, and the carrier's are 2.04 against 0.44.
- **No combination works.** No set of two or three premises compatible with B1–B3, parity and strict K2 moves a lever
  by the factor needed, which is 2–4.

**In the author's terms** [I]: the two no-preference premises that make the vacuum work are the ones that forbid a
predicted light Higgs.

- "No preferred shape" makes the doublet's portal to the scalon tree-sized.
- "No scale" makes the scalon's stiffness only loop-sized.
- A 125 GeV Higgs needs the two tied together, and only a symmetry or a tree-level scale could tie them.

This is the Higgs-sector face of the gauge-origin re-screen's finding (16 Nov) that B1 and B3 pull apart.

## 1. The classes, per premise (SCREEN_HP's §1–8; its own grades)

| | Premise | Class (the screen's) |
|---|---|---|
| H1 | accidental symmetry, pseudo-Goldstone doublet | RESTATEMENT of B1 if only the quartic has it; CONFLICTS if protected (PS charges, strict K2, B3) |
| H2 | no preferred flat direction | ALREADY-TESTED (PHI0-NOWHERE; GL-O s.1.8; GL-HS D4; GL-HR L0); MISAIMED (K = 0 gives 144–150 GeV) |
| H3 | a discrete symmetry forbids the portal | NOT-FORMULABLE: no linear symmetry forbids a norm × norm portal; declared, it is H2 |
| H4 | composite pseudo-Goldstone Higgs | CONFLICTS (B1, B2); ALREADY-TESTED at scoping grade (boundary sector) |
| H5 | the whole scalar menu | CONFLICTS (B2); MISAIMED: the sextets raise B by 2–10 %, and tripling B needs m²/v² ≈ 0.67 |
| H6 | one shape-blind mass instead of none | CONFLICTS (B3); ALREADY-TESTED: GL-T, UNCONTROLLED (refereed) |
| H7 | two strong sectors, no preference between them | ALREADY-TESTED (GL-HS's boundaries, a refereed THEOREM; GL-HR L1) |
| H8 | every coupling at its pole at the start | ALREADY-TESTED (GL-Z lock; y > 0.85 fails S1; the large-s strip; X153) |
| H9 | gauge-fixed Higgs quartic | CONFLICTS (strict K2 or B1); MISAIMED (D-term gives Λ_h 0.018, 6D 0.037; 0.043–0.085 is needed) |
| H10 | no preferred vacuum (MPP) | MISAIMED: degeneracy forces λ_tree(m_R) = 2Λ_h = K²/B > 0 |
| H11 | edge of stability | ALREADY-TESTED as a relation (E6: 127.8 GeV; HPN: M_t 171.23; both unrefereed); MISAIMED, since it names the target |
| H12 | absolute stability | ALREADY-TESTED: excluded by M_h and M_t (DISPOSITIONS_SO R4 with the GLJN theorem) |
| H13 | Planck-zero | CONFLICTS (B1's strong start); ALREADY-TESTED (C1 DEAD; Test M NOT ROBUST; Test MPP unrefereed) |
| H14 | one transmutation for both scales | ALREADY-TESTED (16 Nov P10) |
| H15 | zero vacuum energy | CONFLICTS (B3 with a GW vacuum: it needs B → 0, the wrong way); MISAIMED if the cosmological constant is declared |
| H16 | index zero modes | NOT-FORMULABLE: no index protects a scalar mass |
| H17 | Higgs as a holonomy of the bundle's connection | ALREADY-TESTED (KK: no geometric Higgs; hybrid KK OBSTRUCTED; DISPOSITIONS_FH: do not re-offer); NOT-FORMULABLE |
| H18 | no topological defects | NOT-FORMULABLE (every carrier has monopoles and Z₂ strings; the doublet plays no part); MISAIMED |
| H19 | democratic Higgs | CONFLICTS with data (m_t/m_b = 1 against 72.6 at m_R); COVERED |
| H20 | pure-bidoublet Higgs, radiative b/τ | ALREADY-TESTED (the (15,2,2) is needed for b/τ); COVERED; a radiative split is about two orders too small |
| A1 | equal gauge charges (Custodial Naturalness) | NOT-FORMULABLE |
| A2 | tan β = 1 | COVERED |
| A3 | no PQ at the start | CONFLICTS (B1); ALREADY-TESTED (GL-HE, GL-EB) |
| A4 | the doublet at the stability edge | MISAIMED |
| A5 | asymptotic freedom | CONFLICTS (SEL F2) |
| A6 | metastability | RESTATEMENT |

## 2. Corrections to my brief's target (the screen's §0, from the stored records) [R, A]

- **K and B.** Over GL-HS and HSM, K is 0.040–0.052 and B is 0.0081–0.0093. My ranges were GL-HS's alone.
- **The factor needed.** It is 2.1–3.8 per solution, not a flat 3, because dl_1loop runs from −0.014 to +0.012.
- **A missing term.** The matching formula omits dK1, the one-loop scalon–h² term. In the GW reading it raises K by
  5–24 %, so the factor needed is larger still.
- **The composition claim.** "Every self-consistent composition" holds only within Test HSM's stated limits.
- **Everything else reproduces.** The matching identity holds exactly in all 63 stored records.

## 3. Predictions (BRIEF_HP s.5, scored as written)

| | Prediction | Outcome |
|---|---|---|
| Q1 | no CANDIDATE (60 %) | held |
| Q2 | a survivor, if any, in L1 and clashing with B3 | vacuous: there is none. L1's protected form does clash with B3 and K2 |
| Q3 | at least 10 of 20 ALREADY-TESTED or COVERED (80 %) | held: 12 |
| Q4 | MPP's two-line estimate holds (75 %) | held in substance: K²/B is 0.19–0.29 if Λ_h adjusts, 2Λ_h is 0.034–0.046 if K or B adjusts, and both are above the window |
| Q5 | H19 and H20 COVERED or ALREADY-TESTED (90 %) | held |

## 4. Spot checks (mine, at the source)

- **GLO l.115-116.** The O(n) pseudo-Goldstone control: "Lam_eff = 0 with a tree radial mass", to 1e-15. GLO l.86-87:
  in the GW vacuum the radial stiffness is "replaced by the loop-sized B, hence the near-singularity". As reported.
- **GLO l.78 and l.134-137.** Reading T4 gives M_h 144.07–145.25 GeV, and "147 GeV at 10 % of the norm". As reported.
- **GL NOTE l.687-688 (GL-T).** It reaches 125 GeV "only near the Landau pole, where the singlet-channel amplitude is
  0.8–0.97, and only through a one-loop correction four to six window widths in size: UNCONTROLLED".
- **GL-T's refereed MUST 1** (memory of 7–8 Nov): "K grows with B_rad", and the window exists only through the
  one-loop cubic. As reported.
- **TS NOTE l.129, l.312 and DISPOSITIONS_TS S6.** Custodial Naturalness is "for a singlet; analogy not computed". The
  charges 2.04 and 0.44 were not re-checked.

## 5. What is left [I]

- **Within the gauge-loop premises and strict K2, the record now has no route to a predicted light Higgs.** It is
  accommodated by declared inputs or not at all. Those inputs are the doublet tuning, PQ-charged couplings, or a mixing
  beyond its first-order cap.
- **What would be needed** is a mechanism that ties the doublet's portal to the scalon's stiffness within the
  carrier's charges.
  - The screen found none on the record.
  - The published ones need doublets outside strict K2 (Higgs Parity, closed by the author) or equal gauge charges
    (Custodial Naturalness).
- This is a negative result for the premise route in the Higgs sector. It does not close the search: it says the
  missing ingredient is not a further "no preference" statement about couplings at the start.

## 6. Limits

- Not refereed.
- The screen's short arguments [A] were not re-derived, apart from the spot checks.
- Its literature items [L] are from memory.
- It read many files at their cited lines rather than in full; its grep counts and file list are in SCREEN_HP's
  header.

## 7. Record lines applied

- `../premise_inventory_2026-11-16/NOTE.md`: Rider 3 (dated), pointing here.
- Memory.

## Rider, 22 Nov 2026 (creative round HC; appended, the lines above are unchanged)

- The author asked for an abstract or oblique search for the tie this screen found missing. It was run as
  `../higgs_creative_round_2026-11-22/` (refereed once; `DISPOSITIONS_HC.txt` takes precedence).
- Twenty ideas were screened: four seeds plus sixteen from a record-blind generator. None makes the tie, and none lowers
  the count.
- The degenerate-vacuum seed (the plane of D5 and the Higgs flat at the vacuum's scale) needs 14 conditions on the
  quartic couplings. It also forces a second massless doublet.
- Tuning the doublet through its portal leaves the scalon a slope 3-20 times below the window (144.5-145.8 GeV).

## Rider 2, 22 Nov 2026 (audit HA; appended, the lines above are unchanged)

- The screen's structural reading (the window needs K^2 ~ 4B Lam_h, i.e. B up by 2.1-3.8) used one-loop B at mu_m.
- `../higgs_matching_audit_2026-11-22/` (refereed once; `DISPOSITIONS_HA.txt` takes precedence) finds B scale-unstable
  at one loop at these points: it moves 1.7-2.0x over [mu_m, 4 mu_m], and the light quartic by 0.12-0.15.
- "No shape and no scale forbid a predicted light Higgs" is therefore not established at one loop. Settling it needs a
  controlled B (RG-improved, two-loop or large-N).

## Rider 3, 22 Nov 2026 (computation CB; appended, the lines above are unchanged)

- The two-loop option has been run. `../scalon_stiffness_two_loop_2026-11-22/` (refereed once, MAJOR REVISION;
  `DISPOSITIONS_CB.txt` takes precedence): B-UNCONTROLLED.
  - V2 is 4-9 % of V1 at mu_m and 34-41 % at 4 mu_m, where the D5 vacuum disappears.
  - V2 lowers B at mu_m by 6-16 %, the wrong direction for the screen's "B up by 2.1-3.8".
- Every two-loop lambda computed lies 0.10-0.29 below the window.
- The reading stays not established. What remains is a treatment beyond fixed order (RG improvement with a
  field-dependent scale, or large N).
