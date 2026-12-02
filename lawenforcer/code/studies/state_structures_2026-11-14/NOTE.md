# State-setting structures: a speculative inventory with quick elimination (14 November 2026)

*The author asked on 14 Nov, after Test BNL:*

> *"I then want to think about what outside theory or geometric structure options remain. my thinking is that there
> probably exists some kind of state setting structure that then forces some of the inputs were missing. we can
> inventory this in a highly speculative way, test what might not work quickly and eliminate candidates. if we find
> some interesting ones, we'd then test them, and see what we get."*

- *Files (this folder):*
  - *`BRIEF.txt`: a scoping round, not frozen.*
  - *`working/G_INVENTORY.txt`: 50 candidates from Agent G, who read only the brief; checks in `working/G/`.*
  - *`working/K_LEDGER.txt`, compiled by Agent K from the record:*
    - *211 closed state- and selection-type ideas in 15 categories;*
    - *42 screen items, each with its exact scope;*
    - *25 open items;*
    - *178 keywords grepped across the record.*
  - *`working/Q_SCREEN_A.txt` (Agent QA: G's top ten and sections A, H, M; 21 items) and `working/Q_SCREEN_B.txt`
    (Agent QB: sections B, C, E, F, G; 29 items); checks in `working/Q/`.*
- *Refereed on 14 Nov by two independent referees (`working/REFEREE_A.txt`, `working/REFEREE_B.txt`, each with its own
  code). MUST: 5. SHOULD: 10. All accepted (`DISPOSITIONS.txt`, which takes precedence). No classification changed.
  The text below is the corrected version. Record lines applied: §3.*
- *Tags: [R] record; [C] computed here; [I] inference.*

## 0. Short answer

- **None of the 50 candidates survives.**
  - 38 are CLOSED-BY-RECORD, 7 KILLED-QUICK, 4 RELOCATES and 1 is a REFORMULATION.
  - The count of declared inputs does not change.
- **How they fail.** QB's summary covers QA's items too. Almost every candidate does one of three things:
  1. It acts through a PS- or U(8)-invariant functional, which is blind to the orbit or points away from D5 (the lock,
     Fact 1, Theorem T).
  2. It is a non-energetic rule. By the record's dichotomy (D) such a rule can only choose among local minima, and
     Min(V_eff) contains neither D5 nor, at one loop in the declared content, the top-doublet vacuum (Test BNL).
  3. It needs a declared datum: a flag, a second majorant, a flux, an axion or a discrete symmetry.
- **The frontrunner, the DeWitt spurion (H6), RELOCATES** [C, QA, `working/Q/q_h6_parity.py`].
  - The idea: the traceless part of the DeWitt metric relative to the majorant is a 54 of SO(10), canonical once
    Pati–Salam is chosen. At first order it splits the 10 and not the 126.
  - In the record's declared content, with both Majorana blocks and exact left–right parity, the two sextets get +32a
    and 0. The 126's sextet stays degenerate with the decuplets, so the decuplet-over-sextet ordering is not obtained
    (confirmed by referee A with its own construction).
  - The (iv) half becomes the sign of a, which is declared. The one version that fixes the sign is P3 C5, which the
    record already marks DEAD.
  - D5 against the entangled and spread states is untouched.
- **Michel's rule for the fibre group Spin(6,4) (M2)** is the record's I2-03, a REFORMULATION.
  - D5 has stabiliser SU(3,2) and is critical for every Spin(6,4)-invariant function. But critical is not minimal.
  - The only bounded Spin(6,4)-invariant quartics on the 126 are λQ₂², and they cannot tell the orbits apart.
  - The physical potential is invariant only under Pati–Salam.
- **Geometric parity (C4)** is CLOSED-BY-RECORD (QB).
  - Naturality forces parity-covariant kinematics. It forces parity-invariant couplings only in the identified reading,
    which the record excludes.
  - Exact parity is not counted as an input, so forcing it lowers nothing.
  - θ̄ stays open: 13 parity-even CP-odd couplings survive (two of them are the bidoublet–(15,2,2) admixture phases),
    and so does the partner phase (referee B, F5).
- **Modular and KMS states (B5)** are now closed by an ARGUED closure in six branches (QB's five, plus the record's own
  clause kept as branch (f); referee B, F4 and F7). Branch (d) is computed in `working/Q/krein_modular_check.py` and was
  reproduced by referee B. The record's earlier closure (state-principle scoping, row 16) was an unrefereed argument that
  did not cover weighting between orbits.
  - The fibre's (6,4) Krein form on the 16 is unique: it is the SO(4) chirality. On the Majorana block it is
    U(8)-invariant and even in T3R.
  - The relative modular flow of two majorants mixes the left and right sectors. D5 and E alone have the maximal number
    of fixed boost directions, 12 each: an exact tie. (Corrected, F1: the invariant states are not "the rank-one
    states"; degenerate pairs fix rank 2–4 states, other rank-one states have only 8, and a generic pair fixes nothing.)
  - Branch (b) rests on the dichotomy (D) and the Gibbs-state argument (F3). Branch (f): a modular generator that is not
    PS-invariant is a declared datum.
- **By-product (QA; refereed by referee A, with scope).** A sharper form of the record's Casimir anti-correlation.
  - Statement (referee A's monotone form). Any mass rule non-decreasing in each so(10) channel Casimir (su(4), su(2)_L,
    su(2)_R and the boost channel) gets the decuplet-over-sextet ordering wrong. Any rule non-increasing in each gets
    (iv) wrong. The proof is by componentwise dominance of the channel vectors.
  - Scope (M2): channels T_a in so(10) = so(6,4); the one-family symmetric menu Sym²(16), or the family-symmetric part
    at three families (the 120 ⊗ Λ²(C³) datum has one-signed loopholes); the same weights on both blocks; degenerate
    bare masses. "Healthy mediators, one scheme, hence one sign" is a hypothesis (S2).
    *16 Nov: the 120 loophole was screened (`../loophole_120_screen_2026-11-16/NOTE.md`, refereed once). It lies only
    in the non-positive orthant and needs a nonzero boost-channel weight; no count change. Also from 16 Nov
    (`standalone_papers/S7_specification/DISPOSITIONS_S7_2026-11-16.txt`, M7): with right-handed Majorana fields
    only, the non-decreasing half holds for linear rules and can fail for a non-linear rule applied as an operator
    (f = C_p² gives decuplet 144, sextet 208).*
  - Getting both right needs mixed-sign channel weights with a negative-norm compact-channel mediator (su(2)_R against
    su(4), or all compact channels against a dominant boost channel), or channels outside so(10) such as a positive
    (15,1,3), which needs a declared mediator (M1). Weights (−1, −1, −1, +1.2) on (su(4), su(2)_L, su(2)_R, boost)
    also work, with su(4) and su(2) of the same sign, so "opposite signs for su(4) and su(2)" is not necessary.
  - The DeWitt form gives every compact channel positive norm and the boost channel negative norm: the anti-correlated
    pattern. Getting both from one sign would not merge two ledger entries anyway.

**What a state-setting structure would have to supply** [I, from G's O3–O4, the record and BNL]:
- **For (i)** (rewritten at the orbit level after referee A, M3): a selection of the D5 orbit against E, the spread
  state and the sextet.
  - By SPEC NG-V4 this needs no non-invariant datum: PS-invariant signs suffice (η_eff and Li's sign, with the
    decuplet-over-sextet ordering). But no positive PS- or U(8)-invariant functional of the finite data supplies them
    (the lock, Fact 1, Theorem T), and the invariant forms of the orbit (thm:commutant, X123) are restatements.
  - A point datum also selects the orbit: a line in C⁴ and a line in C²_R; equivalently, a majorant-commuting orthogonal
    complex structure J₆ + J₄ on the fibre's tangent space, of the right-handed orientation class; equivalently, a
    right-handed pure spinor. Such a datum breaks PS by hand. The fibre supplies none, and a chosen one relocates (i).
  - Only a structure that FORCES such a datum, or the invariant signs, would lower the count.
- **For (ii):** a splitting odd in T3R on the box-null doublets, favouring quark-up couplings over lepton couplings,
  larger than the one-loop f₁₅ spread, at a stable D5. A state rule cannot give it, because the top-doublet vacuum is
  not a minimum at one loop.
- **For (iv) together with the decuplet-over-sextet ordering:** mixed-sign so(10) channel weights with a negative-norm
  compact-channel mediator, or channels outside so(10) with declared mediators (scoped by-product above). Neither
  healthy one-sign mediators nor the DeWitt form supply them.

**Open items the record still keeps** (K's part C, state-type):
- None of them derives an input from the bundle.
- Of the internal items, the nearest to (i) is the lock at three families "in the weak sense of preference" (BIG
  Rem. `rem:lockscope`). It is closed for (i) only by inference, and it is an action-type question.
- Seam O17 (non-compact Michel or GIT on the full 16 and 126) would only characterise, in QA's view.
- The gauge-loop self-consistency fixed point would fix a scale, not the vacuum.
- Holography, emergence and door 0 are open but derive nothing from the bundle (OPEN-GENERIC).

## 1. What was done

1. **The brief.** It states the problem for an agent who has not read the record, the ten-item screen S1–S10 and the
   classification. It was written before any agent ran.
2. **G, the generator.** Record-blind. It proposed 50 candidates in eight families: geometry of the bundle and its fibre,
   quantum states, global and anomaly constraints, stability and moduli, index theory, cosmology, information, other.
   It ran three small checks: `checks.py`, `spin64_stab.py`, `gmo_spurion.py`.
3. **K, the kill ledger.** It was compiled from the record.
   - K found two central folders outside the brief's list: `state_rule_scoping_2026-11-03` (the dichotomy (D)) and
     `state_principle_scoping_2026-11-07` (21 classes of state principle).
   - The second sets three conditions on a working principle. It must be built from Pati–Salam data rather than U(8)
     data. It must not be an energy. It must not merely restate the maximum of the moment map.
4. **QA and QB, the screeners.** Each classified its items against the ledger with pointers, and made one bounded kill
   attempt on anything that survived. Only H6 reached a kill attempt, and it ended as RELOCATES.

## 2. Results by family

| Family (G's section) | Items | Outcome |
|---|---|---|
| A, geometry of the bundle and fibre | 7 | A1, A2, A3, A5 closed by record; A4 killed (signed Casimir, tie at κ = 1, channel-weighted anti-correlation); A6 relocates (a declared discrete group); A7 reformulation (rank-one states, D5 tied with E) |
| B, quantum states | 8 | B1 killed (the density does not persist); B5, B7 killed; the rest closed by record |
| C, global and anomaly | 8 | C4 closed by record; C7 (axion) relocates; the rest closed by record |
| M, stability and moduli | 7 | M5 killed; M1–M4, M6, M7 closed by record (M2 = I2-03 reformulation in the record) |
| E, index theory | 4 | closed by record |
| F, cosmology | 6 | F3 killed; F6 (relaxion) relocates; the rest closed by record |
| G, information | 4 | G3 killed; the rest closed by record |
| H, other | 6 | H1–H5 closed by record (H1 = the su(16) exchange: ordering right, depth fails; H13 model-building); H6 relocates |

## 3. Record lines (refereed, then applied 14 Nov at the author's instruction, "referee and record the closures")

**Applied** (by hand; dated notes; nothing in the papers was changed):
1. `../state_principle_scoping_2026-11-07/SCOPING_REPORT.txt`, row 16 (modular/KMS): a dated note pointing to the
   argued six-branch closure (B5 with F1, F3, F4, F7), replacing the unrefereed argument as the record's reason.
2. `../dynamics_blueprint_2026-10/SPEC.md`, J3: a dated block with the orbit-level requirement for (i) (referee A, M3),
   the scoped anti-correlation for (iv) with the decuplet-over-sextet ordering (M1, M2, S1, S3), and the inventory's
   result.
3. `../theta_bar_scoping_2026-11-11/`: a dated note on the Coleman wormhole measure (C7, corrected by F2): RELOCATES at
   best; Preskill–Trivedi–Wise give θ ≈ π, which is excluded; no count change.

**Not applied:** the monotone anti-correlation in BIG's (iv) paragraph. It is a paper change; the author decides.
The original proposals before the referees: (1) row 16; (2) BIG's (iv) paragraph and SPEC; (3) SPEC J3; (4) C7 as
KILLED-QUICK. Item (4) is now RELOCATES at best (F2).
