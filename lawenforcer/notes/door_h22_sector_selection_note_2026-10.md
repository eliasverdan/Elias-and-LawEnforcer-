# Door H22†: can a principle select the W_B sector without minimising an energy? (scoping, 14 October 2026)

*Written at the request of the session that built the dynamics blueprint (`../dynamics_blueprint_2026-10/`), towards the
author's 14 Oct goal of a new dynamics framework. Door H22† is the framework's first door. It was chosen because a
selection principle, unlike an energy minimum, might evade the Schur-convexity trap.*

*This is an exploratory scoping.*
- *Two kill tests were written to `working/KILL_TESTS.txt` before any script existed, and run.*
- *An independent referee then read the note against the record (`working/referee.txt`: 2 MUST-FIX, 8 SHOULD-FIX, 18
  MINOR). Every finding was checked here, several by new computations that are labelled post hoc (§8). This version
  applies the dispositions.*
- *No test is frozen, because no candidate survives as OPEN.*
- *Nothing here edits a paper, canon/, START_HERE.md, PAPERS.md or an existing note, and nothing is committed.*
- *The wording stays at the record's level: the statements concern the principles and constructions screened, not
  nature.*

Labels:
- **[R]** the record, cited by file and section or by restatement label;
- **[L]** literature, from memory unless a record entry checked it;
- **[I]** an inference made here;
- **[C]** computed here, in `working/`;
- **[C, referee]** computed by the referee, in its own scratch scripts, outside the repo.

Aliases (paths from `spectral_route_2026-09/`):
- **BP** = `notes/dynamics_blueprint_2026-10/NOTE.md`, with SPEC its `SPEC.md`;
- **TOP** = `notes/topology_2026-09-25/TOPOLOGY_AND_BEYOND.md`;
- **TS** = `RESULTS_2026-09-30_testS_superselected_D5.md`;
- **TSN** = `RESULTS_2026-10-13_testS-nu_link_consistent_W_B.md`;
- **S2** and **S5** = `notes/outside_dynamics_2026-09-30/S2_topological_vacuum.txt` and `S5_purity_principle.txt`;
- **ODS** = `notes/outside_dynamics_2026-09-30/SCOPING.md`;
- **TG** = `RESULTS_2026-09-24_qg_structure_tests.md`;
- **ST** = `notes/signature_transition_2026-10-13/NOTE.md`;
- **KKR** = `notes/kk_repair_2026-09-27/SYNTHESIS.md`;
- **TCS** = `notes/topology_cosmology_2026-09-29/SCOPING.md`;
- **K2N** = `notes/k2_uv_screen_2026-10-11/NOTE.md`;
- **GBM** = `notes/gauge_bundle_mechanisms_2026-10-14/NOTE.md`;
- **BS** = `notes/brainstorm_dynamics_2026-09-28/BRAINSTORM.md`;
- **COS** = `notes/cosmology_2026-10-10/BRAINSTORM.md`;
- **RS** = `../restatement_paper/restatement.tex`, cited by label.

## 0. In brief

1. **No candidate survives as OPEN.** Door H22† is closed for the content in which W_B holds D5, with one sub-case left
   UNCLEAR.
   - Every principle found that prefers W_B fails in one of five ways:
     - it uses the existence of the Standard Model, the circularity named in RS `rem:principles`;
     - it declares the sector, or a geometry equivalent to it;
     - it restates the one-bit datum;
     - it picks W_B only in a content where W_B does not hold D5;
     - or, in the one sub-case, it rests on a filter for which the construction gives no reason.
   - Every principle that does none of these either is a function of the sector's vacuum energy (H22† itself, not a
     way past it) or selects against W_B.

   | class | verdict |
   |---|---|
   | (a) no-boundary and tunnelling weights; sums over spin–G_F structures | **CLOSED.** An energy weight. With the cone content it never picks W_B (R1). Spin structures do not reach the ℤ₃. |
   | (b) Coleman α-parameters, wormholes, multiple-point principle | **CLOSED.** An energy weight. The α's tune local couplings, not a global discrete datum. |
   | (c) initial conditions and history | **CLOSED.** A Haar quench selects against W_B on G and on G_PS [C]. The sector as an initial condition is the record's declared alternative. |
   | (d) counting and entropy | **CLOSED** for the D5-holding content (R1). A count of the fewest massless states picks W_B only on the unconstrained linear Majorana arena, where W_B does not hold D5 (S-lin). |
   | (e) anomalies, cobordism, smooth quotients, Chern–Simons integrality | **CLOSED-BY-RECORD** for the filters. The smooth quotient of S(V₊) is the record's N3, a relocated input. CS integrality is a new filter: it keeps exactly {A-I-I, B-I-I} [C]. |
   | (f) anthropic, uniqueness, symmetry, stability, other | Anthropic: **CLOSED** (circular). Vacuum uniqueness fixes only the SU(4) class B: **REFORMULATION** of the colour half, with B-I-I then needing the SM. The rest select against W_B or are blind to it. |
   | (g) CS integrality plus a Haar quench (post hoc) | **UNCLEAR.** Relaxing to the nearest CS-integral class gives P(B-I-I) ≈ 0.95. But the filter has no reason in the construction, and for ℤ₃ sectors it coincides with SM-compatibility. Its kill test is stated in §6 and has not been run. |

2. **Two structural results.**
   - **(R1) The interpolation identity** [I; checked exactly in `working/h22_twist_identity.py`; reproduced
     independently by the referee from representation matrices].
     - The setting is an internal space with π₁ = ℤ₃. Test S's bulk fields are the gauge fields, the (4̄,1,2) and the
       (4,2,1); add the (1,2,2), the (15,2,2) and a bulk 16.
     - For each of these fields, the W_B sector twists exactly ¾ as many components as the sector D = (ω,ω,ω̄,ω̄).
     - So every one-loop functional in the flat holonomy background takes at W_B the value ¼F(trivial) + ¾F(D).
     - No weight that is monotone in such a functional selects W_B. Linear programs over all 16 sectors confirm that
       no linear weight does either, even with a free coefficient for each field.
     - The same holds for the strict-K2 cone read as a constrained rank-one field: its zero-mode variety follows the
       characters of the 4̄ (§2.4).
   - **(R2) Trap 2 acts across sectors, at tree level** [I, from R].
     - The trivial sector's zero-mode arena contains W_B's, and D5 is a saddle there. So at tree level the trivial
       sector's spread vacuum lies strictly below W_B's D5.
     - Tree level and one loop together do not close the energetic route (item 3).
3. **The energetic route is not closed by structure** [C, post hoc]. This concerns NG-V5†; it is not part of this door.
   - Add the tree-level condensate energy, ranked by the largest Schmidt rank in each sector's arena, to one-loop terms
     that are linear in the twist counts. Over all 16 sectors, windows then exist in which W_B is the strict global
     minimum.
     - With one coefficient per spin they exist only if the spread vacuum is less than 1.4 times as deep as D5. The
       toy a₄ potential gives 2, so the toy has no window.
     - With coefficients that differ between fields (X_R and X_L have different masses in Test S) they exist at every
       ratio tested.
   - The record's computed sector energies (TOP §4) leave out the condensate. So whether energetics can select W_B is
     an open, quantitative question.
   - It is UNTESTED, and it is the main follow-up (§6).
4. **The best candidate, and its kill test** [C].
   - The candidate is the maximum-entropy holonomy (MEH): the holonomy starts Haar-random and relaxes to the nearest
     ℤ₃ class.
   - MEH is the one class that is neither energetic, circular nor declared, and that gives a definite answer.
   - The kill test was written before computing, and it fires:
     - on G = SU(4) × SU(2)²: C-ω-ω is most probable, at P = 0.474, and W_B is 12th of 16, at P = 0.0031;
     - on the faithful group G_PS (post hoc): C-ω-ω at 0.606, and W_B at 0.0003, still 12th.
5. **Recommendation for the blueprint** (not edited here; the places to change are listed in §6).
   - **H22†** moves from UNTESTED to **MODEL-BUILDING**: the sector holds D5 only as a declared initial condition.
     One sub-case, (g), is UNCLEAR.
   - **NG-V5†:** the flat-connection energies are exact for the cone content (R1). With the condensate included it is
     not decided (item 3), so its status is UNTESTED.

### Status after the follow-ups (15 Oct)

*Added 15 Oct. Both follow-ups of §6 have run, each refereed:*
- *Follow-up 2, sub-case (g): **CLOSED** for K = L(3,1) (`../door_h22_g_cs_parity_2026-10-15/NOTE.md`). So item 1's
  UNCLEAR sub-case is closed, and the door has no UNCLEAR case for the content screened. The S⁵/ℤ₃ variant is untested.*
- *Follow-up 1, the energetic route (NG-V5†): **NO WINDOW** (`../ng_v5_sector_energetics_2026-10-15/NOTE.md`). Item 3's
  open question is answered for Test S's content: tree level plus one loop never makes W_B the global minimum at the
  carriers, because the cone's depth ratio is exactly 4.*
- *§6's recommended edits to the blueprint and SPEC were applied on 15 Oct (`../dynamics_blueprint_2026-10/NOTE.md` §8).*

## 1. The setting and the standard of selection

### 1.1 The sectors [R + C]

- K = L(3,1) = S³/ℤ₃, round, as in Test S. Since b₁ = 0 and the Ricci curvature is positive, every flat connection is
  rigid: there is no Wilson-line modulus (TS §0.1; S2 C1).
- G = SU(4) × SU(2)_L × SU(2)_R.
  - Classes of odd order biject with those of G_PS = G/⟨(−1,−1,−1)⟩ (RS, before `prop:spinps`), and they do not see
    the spin–PS gluing.
  - Weights such as Haar basins do see the quotient (§4).
  - L(3,1) has a unique spin structure, since H¹(L(3,1); ℤ₂) = 0.
- The classes of elements of order dividing 3 [C, block P]:
  - SU(4) has five: A = (1,1,1,1), B = W_B = (ω,ω,ω,1), B⁻¹, C = (1,1,ω,ω̄), D = (ω,ω,ω̄,ω̄);
  - each SU(2) has two: I and (ω,ω̄);
  - that gives 20 classes.
- **B and B⁻¹ are physically equivalent** [I; confirmed by the referee].
  - Complex conjugation of both coordinates of C² ⊃ S³ has determinant +1 on ℝ⁴ and inverts the deck generator.
  - So it carries the W_B sector to the W_B⁻¹ sector. That leaves **16 sectors**.
- In the record's names:
  - A-I-I is the trivial sector;
  - B-I-I is the W_B sector;
  - D-ω-ω is TOP §4's maximal twist.
- **The record's projection facts are reproduced** [C, block P].
  - Two sectors keep SU(3) × SU(2)_L and a (1,2,2) zero mode: A-I-I and B-I-I. Of these two, only B-I-I leaves purely
    leptonic (4̄,1,2) zero modes (TOP §3; RS `prop:chargebit`).
  - B is the only SU(4) class with no (6,1,1) zero mode. It acts freely on V₊ = ℝ⁶ (KKR l.62).
  - B-I-I is the only sector that is free on V₊ and trivial on V₋.

### 1.2 What the record says about the sector [R]

- **Energies.** All flat connections have zero classical energy.
  - The one-loop energy picks the trivial or the maximally twisted sector, never W_B. This is TOP §4, for the
    monolith's contents on S³/T* and L(3,1), in both statistics orientations, computed at X = 0 without the
    condensate.
  - BP NG-V5† records it as COMPUTED for those spaces and as a PATTERN beyond them.
- **Not topological.**
  - SU(4) bundles over L(3,1) are trivial (TOP §4). G_PS bundles are trivial too [I]: H²(L(3,1); ℤ₂) = 0.
  - A bounce connects the sectors. Its action has not been computed (TS R7).
- **Holding D5.** Test S-nu gave OVERLAP (TSN).
  - Some spectra make the baryon asymmetry at their own link W_R mass, 1.0–2.4 × 10¹³ GeV, and the W_B sector holds
    D5 for them metastably.
  - RS `rem:principles` calls the sector "a declared alternative (label OVERLAP)", and RS's Conclusion says it "holds
    it as a metastable choice of sector". BP §2.7 paraphrases this as "a choice of sector, not a selection".
- **The input count.** Option 2 "changes the vacuum input from an assumption into a topological initial condition: a
  different type of input, not fewer inputs" (ODS §0 item 1).
- **Strict K2 and the carrier.** SPEC adopts strict K2. TCS Prop. S3 says:
  - an elementary (4̄,1,2) X is not a field of the G_F theory: it needs the product form;
  - "the cone itself is admissible as a constrained (10,1,3) ⊕ (6,1,1) field S of rank one. What is excluded is making
    its square root X the dynamical field".
  - TCS says "this does not change Test S's local question" of the elementary X in the product form.
  - [I] Carrying that to the constrained S is an inference here. Around a condensed vacuum, the tangent fluctuations
    of S are those of X. Test S's own threshold bookkeeping treats X as free complex scalars, and the precursors move
    t_K only from 0.632998 to 0.632944 (TS §1.4).
  - So the premise of this door stands under strict K2, with the cone read as a constrained field. Which content a
    sector weight then sees matters (§2.4, §3.4).
- **Already examined, and not selecting** (BP §2.7):
  - the no-boundary state: TG CONDITIONAL;
  - anomalies and cobordism: a filter (TOP §6.4);
  - swampland arguments: CLOSED-NEW as a selector (GBM B1);
  - decoherence (BS §4.4).
- **A retired claim.** The monolith said that the "physical signature change" selects the Hartle–Hawking branch
  (`rem:cc-HH-magnitude` (b), monolith l.18266ff).
  - TG shows the construction does not choose between the Euclidean-first and the causal Lorentzian definitions.
  - ST §1 P6 reads, of "Hartle–Hawking is derived": "Already retired in the record; confirmed here".
- **A parallel test.** Test S-nu-T (the tail rule) was frozen at 20:15 on 14 Oct and was still running when this
  note was written.
  - Nothing here depends on its outcome.
  - If it removed the OVERLAP, the door would lose its working ingredient.

### 1.3 The standard

A principle **selects** W_B when it meets all five conditions:
- **(S-i)** P(B-I-I) > P(s) for every other sector, or the principle outputs B-I-I deterministically;
- **(S-ii)** its weight is not a function of the sector's vacuum energy (otherwise it is H22†, the hypothesis the door
  drops);
- **(S-iii)** it does not use the existence of the Standard Model, which is the photon and SM-algebra circularity of RS
  `rem:principles`;
- **(S-iv)** it does not declare the sector or an equivalent datum, since otherwise the input count does not fall;
- **(S-v)** it selects W_B in a content in which W_B holds D5: the cone, read either way (§1.2). This condition was
  added after the referee (F1).

A principle meeting all five that uses something specific to the bundle would be OPEN-SPECIFIC. One meeting all five
generically would be OPEN-GENERIC.

## 2. The screen, class by class

### 2.1 (a) No-boundary and tunnelling weights; sums over spin–G_F structures

- **What it selects.** Sector s is weighted by exp(±24π²M̄⁴/V_s), with V_s = Λ_bare + C_s and C_s the sector's vacuum
  energy (the contour note; TG).
  - The no-boundary sign (+) prefers the smallest positive V_s.
  - The tunnelling sign (−) prefers the largest.
- **Why it cannot prefer W_B.**
  - **It is an energy weight.** The weight is monotone in V_s, so H22† is kept, not dropped.
  - **The identity rules it out at one loop with the cone content.** For one-loop C_s, (R1) holds (§3.1), so W_B is
    never the extremum.
    - This survives a sector-dependent Planck mass [C, block H]. The no-boundary exponent along the segment from the
      trivial sector to D is (a+bu)²/(c+du), whose second derivative is 2(bc−ad)²/(c+du)³ ≥ 0.
    - So the exponent is convex wherever V > 0, and its maximum over {A, B, D} is at an end.
  - **With the condensate included** the weight follows the full vacuum energy, which is the open question of §3.4.
    Either way it remains an energy weight.
  - **The one way the no-boundary weight picks W_B is a tuning.** It requires V_WB → 0⁺, with every sector of lower
    C_s in anti-de Sitter.
    - That needs Λ_bare = V_obs − C_WB: the cosmological-constant tuning, with the sector encoded in which C_s the
      bare constant cancels.
    - That is the same information as declaring the sector. It is also Trap 3: one object, Λ_bare, doing two jobs,
      with no checkable relation.
  - **The tunnelling weight needs a tuning too.** Its exponent is concave along the segment, with a stationary point
    at u* = (ad − 2bc)/(bd) [C, block H].
    - For u* to fall in [0,1], the sector variation of M̄² must be tuned against that of V. At one loop
      a/b ~ 16π²M̄²/(N·M_KK²) ≈ 10⁹–10¹², for N ~ 10–100 twisted fields and M_KK = 10¹³–10¹⁴ GeV [I; arithmetic
      corrected after the referee].
    - When δM̄² ≪ M̄², the weight is monotone in V.
  - **The construction does not say which weight applies** (TG CONDITIONAL; ST §1 P6).
- **Spin–G_F structures** [I].
  - On K there is one spin structure, and the ℤ₂ of the gluing does not meet the ℤ₃.
  - On the four-dimensional cap, G_F admits non-spin caps carrying a Pati–Salam flux (RS `prop:spinps-exist`). Those
    caps concern the four-dimensional topology, not the holonomy on K.
  - By Bishop–Gromov they have less volume than the round four-sphere at fixed Λ. So under the no-boundary sign they
    are subdominant; the tunnelling sign reverses that. Either way they are blind to the sector on K.
- **Hypotheses dropped:** none (H22† is kept).
- **Verdict: CLOSED.**

### 2.2 (b) Coleman α-parameters, wormholes, the multiple-point principle

- **What it selects.** Wormholes turn the couplings of local operators into dynamical parameters α. Their distribution
  carries exp(exp(24π²M̄⁴/V)) and peaks at V → 0⁺ [L: Coleman, Nucl. Phys. B 310 (1988) 643, as cited in the contour
  note]. In Froggatt and Nielsen's reading it peaks at degenerate vacua.
- **Why it cannot prefer W_B.**
  - **It is a functional of V**, so it is energetic.
  - **The α's cannot reach the sector.** The holonomy sector is a global discrete datum, not the coefficient of a local
    operator. The α's can tune Λ_bare and the couplings inside a sector, but they have no handle on the sector itself.
    - With one shared α_Λ, every sector produces its own divergent peak, at α_Λ = −C_s.
    - The relative weight of divergent peaks is undefined without a regulator. Any regulator that ranks them uses the
      other sectors' V, which is energetic again.
    - The sector realised is whichever one the α-state tunes to V ≈ 0⁺: the tuning of §2.1.
  - **MPP on sectors** would make the sector energies degenerate, which selects none of them. MPP on the shape itself
    is DEAD (S5 D2, citing the Majorana-mechanisms synthesis).
  - **Baby universes** [L, from memory, not re-read]. McNamara and Vafa (arXiv:2004.06738) argue that the
    baby-universe Hilbert space is one-dimensional in quantum gravity, which leaves no α-parameters.
  - **Wormholes in this content were not examined.** Einstein–Yang–Mills Euclidean wormholes exist in the literature
    [L, the referee's memory, not re-read: Hosoya–Ogura, Phys. Lett. B 225 (1989) 117; Rey, Nucl. Phys. B 336 (1990)
    146]. Gauge-neutral bosons such as axions and form fields are admissible under strict K2, but absent from the
    content. The verdict does not rest on the absence of wormholes.
- **Hypotheses dropped:** none (H22† is kept).
- **Verdict: CLOSED.**

### 2.3 (c) Initial conditions and cosmological history

- **(c1) Nucleation from nothing.** This is (a). **CLOSED.**
- **(c2) Thermal history.**
  - Above the compactification scale, the free energy in the flat background is a one-loop functional, so (R1)
    applies.
  - Below the condensation scale the tree level adds (R2) and the open window of §3.4.
  - The selection is by free energy, an energy. **CLOSED** (H22† kept).
  - The referee noted (M12) that "the trivial sector has the most light states" is not a clean pairing on L(3,1). The
    twisted scalar tower starts at 3/R², below the first massive untwisted level at 8/R². So no claim is made here
    about which sector the thermal free energy prefers.
- **(c3) Fluctuations during inflation** [I].
  - With H_inf above the compactification scale, the sectors are populated with Hawking–Moss-type weights, which are
    energetic.
  - With H_inf below it, the sector is frozen from before inflation, which is an initial condition.
  - **CLOSED**, or declared.
- **(c4) A quench from a disordered state (MEH).** This is the best candidate (§4). **CLOSED:** it selects against W_B
  [C].
- **(c5) Kibble-type domain formation** [I]. Domains form at random with the basin weights of (c4), and an energetic
  bias then drives the walls. **CLOSED.**
- **(c6) The sector as an initial condition.** This is the record's own reading:
  - "a declared alternative" (RS `rem:principles`);
  - "a topological initial condition: a different type of input, not fewer inputs" (ODS §0 item 1).
  - It fails (S-iv). **DECLARED (MODEL-BUILDING).**
- **Hypotheses dropped:** only (c4) drops H22†.

### 2.4 (d) Counting and entropy

- **Counts that are one-loop quantities.** These are the zero-mode counts, the dimension of the unbroken group and the
  number of light states.
  - They are linear in the twist counts. So with the cone content (R1) applies, and W_B is never their extremum.
  - The maximum is always A-I-I [C, post hoc block Z]. The minimum depends on the content and the weighting:
    - C-ω-ω (per component) or D-I-I (real degrees of freedom) for the cone;
    - A-I-ω and A-ω-I with the (1,2,2) and (15,2,2) added.
- **The fewest massless states** (referee F1; checked post hoc, block Z). This is the content form of "maximal
  breaking". It is not an energy, it uses no SM datum, and it declares no sector.
  - **The minimal linear Majorana arena** (case E1): gauge fields with (10,1,3), (10̄,3,1) and (6,1,1), dimension 87.
    The total number of zero modes is uniquely smallest at B-I-I:
    - per component, 21 against 26 for the next sector;
    - in real degrees of freedom, 27 against 39.
  - **With the (1,2,2) added** (E2): 25 against 26 per component, and 35 against 39 in real degrees of freedom.
  - **With the (15,2,2)** (E3, and the full menu) the minimum moves to B-I-ω and B-ω-I.
  - **For the cone plus a bulk (10,1,3)** (E4) it moves to B-ω-I and C-ω-ω per component, and is shared by B-I-I and
    B-ω-I in real degrees of freedom.
  - So this count picks W_B on the unconstrained linear arena, which is admissible under strict K2. **There W_B does
    not hold D5:** S-lin is CONE-NECESSARY, with spectrum [−2, −2, 0, 0, 0, 4] c₂ (TS results). It fails (S-v).
  - **The strict-K2 cone read as a constrained rank-one field** [I + C, block Z].
    - A constant S = xxᵀ is invariant under the holonomy g if and only if gx = ±x. For g of odd order that means
      gx = x.
    - So the cone's zero-mode variety in sector s is (4̄⊗2)^g/{±1}, of complex dimension 8 − t_{X_R}(s). The count
      follows the characters of the 4̄, (R1) applies, and W_B is not the extremum.
    - The referee had proposed an UNCLEAR sub-case here. For counting it closes. What stays undefined at the cone's tip
      is the one-loop content (§3.4), which is energetic.
  - **The direction is also free.** The thermodynamically motivated direction, the most states, picks A-I-I. Nothing
    in the record motivates "the fewest states".
- **Counts of states below a cutoff** [I]. These are equal at leading order (the Weyl law) in every sector. The
  sector-dependent subleading terms are heat-kernel wrapping terms, which are one-loop functionals again.
- **De Sitter entropy.** S_dS = 24π²M̄⁴/V_s is the no-boundary exponent, which is (a).
- **Topological entropy** [I].
  - Gauged (−1)^F (the ℤ₂ = ⟨c⟩ of RS `cor:spinps-strings`) is unbroken in every admissible vacuum.
  - The trivial sector's vacuum is the spread one (R2), whose other discrete remnants were not checked.
- **Basin entropy.** This is (c4).
- **Hypotheses dropped:** the counting versions drop H22†.
- **Verdict: CLOSED** for the D5-holding content. The maximal-breaking count selects W_B only where W_B does not hold
  D5.

### 2.5 (e) Consistency: anomalies, cobordism, smooth quotients, Chern–Simons integrality

- **Anomalies and Dai–Freed.**
  - With one 16 per family the G_F theory is anomaly-free (TOP §6.4; GBM B2).
  - Test S's bulk is bosonic, and its families sit untwisted on a brane.
  - So every sector is consistent. The filter removes nothing (BP §2.7; BS §4.4) [R].
- **Cobordism** [I; confirmed by the referee].
  - B(SU(4) × SU(2)²) is 3-connected, so Ω₃^Spin(BG) = Ω₃^Spin = 0.
  - The G_PS and G_F structures lift, since H¹ and H² of L(3,1) with ℤ₂ coefficients vanish.
  - So every pair (L(3,1), bundle) is null-bordant. This is a null-bordism of bundles, not of flat connections.
  - The cobordism conjecture [L: McNamara–Vafa, arXiv:1909.10355, read in GBM B1] therefore asks for nothing here. It
    predicts walls between the sectors, consistent with "not topological".
- **Chern–Simons integrality** (referee F8; checked post hoc, block CS). This is a new filter.
  - The Chern–Simons invariants of the flat connections on L(3,1) are lift-independent (mod 1):
    - SU(4): A 0, B 0, B⁻¹ 0, C 2/3, D 1/3;
    - SU(2): I 0, ω 2/3.
  - **Integrality in every factor holds for exactly A-I-I and B-I-I.** Total integrality, with equal levels, also
    admits C-ω-ω, D-I-ω and D-ω-I.
  - Equivalently [C, referee], the minimal reducible extension over the disk bundle of Euler number −3 has
    instanton number 0 (A), 1 (B), 1/3 (C) and 2/3 (D) for SU(4), and 1/3 for SU(2) ω.
  - It is topological, non-energetic and SM-free in form. It keeps exactly the two SM-compatible sectors, which for
    ℤ₃ sectors coincide [C]. It does not separate A from B.
  - Chern–Simons invariants and η-phases enter path integrals as phases, so they act only through a declared
    topological term. The monolith's η and Dai–Freed L↔R bit was an "INPUT, certified irreducible" (TOP §1 table) [R].
  - Combined with a Haar quench it gives (g), §2.7.
- **Smooth quotients** [R + C].
  - An order-3 element of SO(6) acts freely on S⁵ exactly when it has no eigenvalue 1, and all such generate conjugate
    subgroups. In SU(4) that is the class B (block P; KKR l.62).
  - So the principle "the internal space is a smooth ℤ₃ quotient of the positive sphere S(V₊), with its tautological
    flat bundle" selects W_B, without energy and using the fibre.
  - But the record already has it as N3 = (S⁵/ℤ₃ × S³)/ℤ₂: "A declared bit … N is canonical in R^{6,4}; N3 is not.
    The Z3 *is* the vacuum-shape bit D5, entered as topology" (KKR l.100).
    - With isometry gauge fields it falls under NG-G5†: the control identity fails.
    - With elementary gauge fields it needs two declared identifications: of the internal space with S(V₊), and of the
      gauge bundle with the deck group.
  - [I] Freeness together with SM-compatibility forces even the order. Among free cyclic actions on S(V₊) that commute
    with SU(3) and leave a leptonic (4̄,1,2) zero mode, only W_B^{±1} (order 3) remain; compare KKR row 11, "n not
    dividing 3 kills ν^cν^c". But SM-compatibility is exactly (S-iii).
  - Test S's S⁵/ℤ₃ variant reached σ_max = 1.383 under the link L1 (label A; MARGINAL; TS recorded extras). σ scales as
    t_K⁻², so that is ×1.25 the L(3,1) value: this geometry would hold D5 at least as well [R + I].
- **Verdict: CLOSED-BY-RECORD** for the filters and the smooth quotient. CS integrality is a filter keeping
  {A-I-I, B-I-I}.

### 2.6 (f) Other principles

- **(f1) Anthropic or Bayesian selection.** **CLOSED (circular).**
  - In the cone reading on L(3,1), W_B is the unique ℤ₃ sector whose stable vacuum is the SM orbit (TOP §3; TSN;
    [C, block P]).
  - The trivial sector's minimum breaks colour, since the shape tachyons are colour triplets. C and D break colour
    through the holonomy.
  - So "observers need the Standard Model" selects W_B. But that is the photon condition of RS `rem:principles`
    applied to sectors, so it fails (S-iii). It also needs a multiverse that populates the sectors at energetic
    rates.
- **(f2) Vacuum uniqueness:** "the sector in which no vacuum orbit is left to choose". **REFORMULATION** of D5's colour
  half; it is completed only by (S-iii).
  - On the X_R arena, all four B sectors have a single vacuum orbit at each radius: B-I-I and B-ω-I on C², B-I-ω and
    B-ω-ω on a colour triplet (referee F2; checked post hoc, block O).
  - A-I-I, A-ω-I, the four C sectors, D-I-ω and D-ω-ω have families of orbits. A-I-ω, A-ω-ω, D-I-I and D-ω-I have
    no X_R condensate.
  - So uniqueness fixes the SU(4) class B, which is D5's colour half: the record's relocated bit.
  - Picking B-I-I among the four needs an unbroken SU(2)_L and an uncoloured condensate, which is (S-iii).
  - With X_L included, no sector has a single orbit; X_L's mass is declared outside the cone (TS §0.3). Extended to the
    bidoublet, uniqueness fails in every sector with a full Higgs zero mode.
- **(f3) Symmetry principles.** **CLOSED** for the D5-holding content.
  - Maximal isotropy, measured by the unbroken gauge group, picks the trivial sector [I/C]. RS `rem:principles`
    applies Michel's principle to vacuum orbits, not to sectors.
  - Maximal breaking measured by gauge content picks C-ω-ω. Measured by all massless content, it is the (d) count:
    W_B on the linear arena only.
- **(f4) Stability or longevity.** **CLOSED.**
  - At tree level the trivial sector's spread vacuum is the true vacuum of the pair A, B (R2), and a dominant-vacuum
    measure favours it.
  - With one loop added the energetic ordering is the open question of §3.4. Either way this is energetic.
  - Topology-changing decay, the bubble of nothing [I, referee M15], is negligible: a gauge cost of about 8π²k/g² ~ 10²
    against a gravitational action of about M̄²R² ~ 10¹⁰. If anything it shortens the trivial sector's life, since only
    that sector caps off flatly on a simply connected filling.
- **(f5) A regular birth of the internal space** [I, not computed]. **CLOSED (selects against, as an inference).**
  - Consider fillings in which the deck generator is null-homotopic, for example the simply connected disk bundle of
    Euler number −3 over S², or the A₂ plumbing for the other orientation [L, standard]. On these only the trivial
    sector extends flatly.
  - W_B needs a non-flat cap. Its minimal reducible extension has integer instanton number k = 1 [C, referee], so it
    needs no fractional instanton.
  - If anything, this favours the trivial sector.
- **(f6) Decoherence, and the superselection structure of the observable algebra.** **CLOSED** [I].
  - BS §4.4 says decoherence "favours coherent (pure) states but cannot stabilise a saddle".
  - That these explain why the sector is definite, and not which one it is, is an inference here.
- **(f7) Tying the holonomy to the observer's complex structure.** **CLOSED-BY-RECORD.**
  - W_B is an order-3 element of the circle generated by J₊. Its SO(6) image is a rotation by 4π/3 in three planes,
    whose centraliser u(3) has centre J₊ (TS §2.4, P_U card item (iii)).
  - The observer as a physical field is excluded (RS `rem:observers`). As a label it adds nothing.

### 2.7 (g) A post hoc pair: Chern–Simons integrality plus a Haar quench [C]

- **The pair.** The filter of §2.5 (integral CS in every factor) keeps {A-I-I, B-I-I}. MEH's basins (§4) then strongly
  favour B, because the trivial class is the most singular point of the Weyl density (r¹²).
- **Numbers** (`h22_post_referee_meh_gps.py`):
  - relaxing directly to the nearest CS-integral class gives P(B-I-I) = 0.949 on G and 0.956 on G_PS (N = 4 × 10⁵);
  - relaxing first and filtering afterwards gives a conditional of 1.000.
- **Against the standard.**
  - (S-ii) holds: neither ingredient is an energy.
  - (S-v) holds: the selection is of the cone sector.
  - (S-iii): neither ingredient names the Standard Model. But for ℤ₃ sectors the filter keeps exactly the
    SM-compatible pair. Adopted because it does so, it is circular.
  - (S-iv): two principles are declared to fix one datum. Neither has a reason in the declared setting:
    - Test S's bulk carries no Chern–Simons term;
    - the Haar quench is a toy initial state.
- **What could make it OPEN-GENERIC.** An independent reason for the filter [I, unexamined].
  - The one candidate in sight: a seven-dimensional Chern–Simons term, induced by bulk fermions or declared, would give
    each sector a four-dimensional θ-term.
  - Exact left–right parity (𝒦3) forbids fractional θ.
  - Together they would forbid exactly the sectors with fractional CS.
- **Status: UNCLEAR.** The kill test is in §6. It is generic: it uses only G, π₁ and a topological term, nothing of the
  fibre.

## 3. Structural results

### 3.1 The interpolation identity (R1) [I + C]

**Statement.** Let K have π₁(K) = ℤ₃ = ⟨γ⟩ (L(3,1) or S⁵/ℤ₃), and let a flat G-connection have holonomy g = ρ(γ). Let the
content consist of fields in SU(4) representations 1, 4, 4̄ and 15, with any SU(2)_L × SU(2)_R content and trivial
SU(2) holonomies. Then for every field f:

  t_f(W_B) = ¾ t_f(D), where t_f(g) = dim R_f − dim R_f^g counts the twisted components and D = (ω,ω,ω̄,ω̄).

So for every one-loop functional F of the kind below, F(W_B) = ¼F(A) + ¾F(D).

**Proof.**
- Each component of a field carries a character χ ∈ {1, ω, ω̄} of g.
- The spectrum of a G-covariant Laplace-type operator on K, in the flat background, depends only on χ, and χ and χ̄
  give the same spectrum by complex conjugation.
- For Dirac operators on the spin bundle of L(3,1) or S⁵/ℤ₃, the quaternionic structure (Spin(3) = Sp(1),
  Spin(5) = Sp(2)) is antilinear, commutes with D and intertwines D_ω with D_ω̄. So the moduli of the spectra agree,
  and the η-invariants too (referee M7).
- So any functional that sums a spectral function over components, F(g) = Σ_f Σ_components φ_f(χ), equals
  F(1) + Σ_f t_f(g) Δ_f, with Δ_f = φ_f(ω) − φ_f(1). The values Δ_f may differ from field to field.
- For the 4: W_B twists 3 of 4 components, and D twists 4 of 4.
- For the 15: the centralisers have dimensions 9 and 7, so W_B twists 6 of 15 and D twists 8.
- The 1 is twisted by neither. So t(W_B) = ¾ t(D) for each of these representations.
- An SU(2) factor with trivial holonomy multiplies both counts by its dimension. ∎

**Checked** [C, `h22_twist_identity.py` run 1, block T; and C, referee, from explicit representation matrices]. The
ratio is exactly 3/4 for every field:
- the gauge fields (15,1,1), (1,3,1) and (1,1,3);
- X_R (4̄,1,2) and X_L (4,2,1), each 6 : 8;
- the (1,2,2), 0 : 0;
- the (15,2,2), 24 : 32;
- a bulk 16, each half 6 : 8.

It fails, as it should, for the 6 (6 : 2), the 10 (9 : 6) and the (10,1,3) (27 : 18).

**Linear programs** [C, block L].
- For the cone content, with or without the (1,2,2), the (15,2,2) and a bulk 16, no linear weight makes B-I-I the
  strict unique maximiser or minimiser over the 16 sectors (infeasible, status 2).
- That holds with one coefficient per field, and with one per spin.

**What it covers.**
- Every weight that is a monotone function of one such functional:
  - the Casimir (Hosotani) energy in either statistics orientation, at X = 0;
  - the no-boundary, tunnelling and Coleman weights built from it;
  - the thermal free energy in the flat background;
  - the induced Planck mass, which governs the no-boundary weight when the vacuum energy is sequestered (unimodular or
    Henneaux–Teitelboim gravity, both allowed by COS §2.5);
  - ζ-determinants and analytic torsion;
  - zero-mode counts and the dimension of the unbroken group.
- The maximum of any function convex along the segment A → D, and the minimum of any concave one (referee M5).
- The group-volume factor vol(H) of the zero-mode measure is not linear. With the trace metric, in units of vol(T):
  A 5127, B 124, C 6.3, D 39.5 [C, referee]. Even so B is not its extremum, and the smallest volume is C's.

**What it does not cover.**
- Terms that depend on the condensate, which make the open question of §3.4, and two-loop terms.
- Non-monotone functions of several such functionals. These can peak at B on open regions of their parameters, not
  only after a tuning (referee M6). Whether physical parameters lie there is a quantitative, energetic question.
- Weights that see the eigenvalue geometry rather than the characters, such as the Haar basins of §4.
- Content in the 6, the 10 or larger representations (§2.4, §3.4).

### 3.2 Trap 2 across sectors, at tree level (R2) [I, from R]

- **The zero-mode arenas are nested.** The trivial sector keeps every component of the carrier. W_B keeps the lepton
  row X = e₄⊗b (TOP §3).
- **The tree-level potential is the same on both.** The constant modes on K see the same local potential in every
  sector, so V_cl(A) = min over the full arena and V_cl(B) = min over the lepton row.
- **The inequality is strict.** At D5 the full arena has six colour-triplet shape modes at −2c₂
  (`RESULTS_2026-09-27_physical_hierarchy_hessian.md`; TS §0.1). So V_cl(A) < V(D5) = V_cl(B).
  - In the toy a₄ potential c₄ Tr H² − c₂ Tr H with equal Schmidt weights, the spread minimum is twice as deep as the
    rank-one minimum.
- **Reading.** Trap 2 applies between sectors as it does within one: the sector whose arena admits spreading has the
  lower tree-level energy. "W_B is a metastable false vacuum chosen by history" (S2 C1(c)) holds already at tree level.
- **Scope** (referee F3).
  - This is a tree-level statement. The tree-level values are not linear in the twist counts: in the toy, A, B and D
    sit at −2v, −v and 0, so B lies below the interpolation from A to D.
  - So one-loop terms can reorder the sectors (§3.4).
  - The decay W_B + D5 → trivial + spread needs both the holonomy to unwind and the condensate to rotate. Its bounce is
    TS R7, still uncomputed.

### 3.3 Where W_B is extremal, and what a selector would have to see [C]

**Twist counts for the SU(4) representations** [C, block T]:

| representation | A | B = W_B | C | D |
|---|---|---|---|---|
| 4, 4̄ | 0 | 3 | 2 | 4 |
| 15 | 0 | 6 | 10 | 8 |
| 6 = V₊ | 0 | **6 (free)** | 4 | 2 |
| 10 | 0 | **9** | 6 | 6 |

- W_B is the maximal twist exactly where it acts freely or almost freely: on the 6, which is the fibre's positive
  subspace V₊, and on the 10.
  - V₊ is spanned by the five traceless spatial modes and the lapse-like mode (TG §0, from Reading A Prop. 2.1); the
    inertia (6,4) is RS `prop:inertia`.
  - In the 4 the maximal twist is D, and in the 15 it is C.
- **What follows** (rephrased after referee F9). A selector that is monotone in a one-loop functional of the cone
  content cannot pick W_B (R1). The selectors found outside that class do one of these:
  - fix the SU(4) class only: vacuum uniqueness (f2), and the smooth S(V₊)-quotient (N3);
  - keep the pair {A-I-I, B-I-I}: CS integrality (§2.5);
  - pick W_B only on the linear arena: the maximal-breaking count (§2.4);
  - pick it only with an unmotivated filter: the pair (g);
  - or select against it: MEH (§4).

### 3.4 The energetic question: Majorana-menu content, and tree level plus one loop (NG-V5†) [C + I]

This concerns NG-V5†; it is not part of this door.

- **Majorana-menu content** [C, block L, `h22_twist_identity_extra.py`; region corrected after referee F4].
  - Strict K2 forces every *elementary* PS → SM Higgs to be the (10,1,3) or larger (K2N-G2). The constrained cone is
    the admissible alternative (TCS Prop. S3).
  - With (10,1,3) + (10̄,3,1) + (6,1,1) + gauge fields in the bulk (E1), B-I-I is the strict unique maximum of
    Δ_V t_V + Δ_S t_S exactly when Δ_S > 0 and −10 < Δ_V/Δ_S < 2 (post hoc block R, an angular scan). It is the
    minimum for Δ_S < 0, with the same window.
    - The upper edge comes from C-ω-ω, and the lower edge from the A-type sectors.
    - So a scalar-dominated one-loop weight picks W_B there for either sign of the vector coefficient.
  - Separation persists with the (1,2,2) added (E2) and for the cone plus a bulk (10,1,3) (E4). With the (15,2,2) (E3,
    the full menu) it needs field-dependent coefficients.
  - **But on the linear arena W_B does not hold D5 by itself** (S-lin).
- **The cone content, tree level plus one loop** [C, post hoc: `h22_post_referee_checks.py` block T,
  `h22_post_referee_lp_variants.py`, `h22_post_referee_meh_gps.py` block S]. This extends referee F3.
  - Let V(s) = V_{r(s)} + Σ_f Δ_f t_f(s).
    - r(s) is the largest Schmidt rank in the sector's X_R arena: 2 for A-I-I, A-ω-I, the four C sectors, D-I-ω and
      D-ω-ω; 1 for the four B sectors; 0 for the rest.
    - The tree values satisfy 0 = V₀ > V₁ > V₂.
    - The one-loop terms are linear in the twist counts.
  - Then an LP over all 16 sectors finds windows in which B-I-I is the strict unique global minimum:
    - with a free coefficient per field: at every tree ratio tested (V₂/V₁ free, 1.5 and 2);
    - with one gauge coefficient and separate X_R and X_L coefficients: at every ratio tested. Their masses differ in
      Test S: X_L is massive outside the cone (TS §0.3);
    - with one coefficient per spin: only when V₂/V₁ < 1.4. The toy a₄ ratio is 2, so the toy has no window.
  - Every window needs coefficients of both signs [I, from dominance].
    - If all coefficients are ≥ 0, A-I-I wins: it has no twists and the deepest tree value.
    - If all are ≤ 0, C-ω-ω wins: it twists at least as much as B-I-I in every field and admits the spread vacuum.
    - The witnesses found have twisting of the gauge fields raising the energy, and twisting of X_R lowering it.
- **Reading** [I].
  - (R1) and (R2) do not combine into a closure: the energetic route to W_B is not excluded by the twist and rank
    structure.
  - Deciding it needs the actual sector energies: the tree-level depths of the record's cone potential, and the
    one-loop spectra of each field at each sector's vacuum, including vev-shifted gauge masses.
  - The referee's scaling suggests the one-loop splitting is not small where W_B holds D5: the ratio to the tree gap
    grows as σ². If it dominates, (R1) governs and W_B is not the minimum. A window needs comparability.
  - The record's NG-V5† computations (TOP §4) used flat connections at X = 0, without the condensate.
  - **Status: UNTESTED**, for NG-V5†. It is the main follow-up (§6). In the strict-K2 cone, the one-loop content at the
    tip of the constrained field is not defined by the record. Around a condensed vacuum it is that of x.

## 4. The best candidate: maximum-entropy holonomy (MEH)

### 4.1 Why it is the best

It is the one class that meets (S-ii)–(S-v) and gives a definite output:
- it is not a function of energy: every flat connection has zero classical energy, and MEH ignores the one-loop
  splitting;
- it does not use the Standard Model;
- it declares nothing beyond an initial state;
- it acts in the cone setting.

Two caveats (referee M16):
- The literal maximum-entropy prior on the discrete set of sectors is uniform, and selects nothing. The Haar-basin
  version used here is a dynamical choice: a strong-coupling start that relaxes.
- BS §4.4's dropped "maximum-entropy potential" is a different object.

MEH is generic, since it uses only G and π₁.

### 4.2 Toy model and kill test

Stated in `working/KILL_TESTS.txt` (T2) before the script existed.

- **The toy.**
  - The holonomy around γ starts Haar-distributed on G = SU(4) × SU(2)², the simply connected cover, as
    pre-registered.
  - It relaxes to the nearest class of order dividing 3, with no energy discrimination between sectors.
  - The primary metric is the bi-invariant (Killing) metric: G/Ad G is isometric to T/W.
  - The variant is the chordal metric, using Hoffman–Wielandt.
- **The decisive quantity.** P(s), the Haar measure of each sector's basin. On G it factorises over the three simple
  factors.
- **Survival criterion.** P(B-I-I) > P(s) for every s ≠ B-I-I, in both metrics. Otherwise MEH is CLOSED.
- **Prediction, written before computing.**
  - P₂(I) = 1/3 − √3/(4π) ≈ 0.196. So on G, P(B-ω-ω)/P(B-I-I) ≈ 16.9 whatever the SU(4) factor is.
  - Expected for SU(4): P₄(C) > P₄(D) > P₄(B) > P₄(A).

### 4.3 Result [C, `working/h22_haar_quench.py` run 2; post hoc G_PS check]

**On G (run 2)**, with two estimators that agree within errors:
- rejection Monte Carlo: 1,687,250 accepted of 1.8 × 10⁷ draws, an acceptance of 0.0937 against 24/256;
- four randomly shifted grids with N = 100.

| | A | B | B⁻¹ | C | D |
|---|---|---|---|---|---|
| P₄ (Killing, MC) | 0.00007 | 0.04046 | 0.04049 | 0.73161 | 0.18737 |
| P₄ (Killing, shifted grids) | 0.00008 | 0.04033 | 0.04033 | 0.73174 | 0.18752 |

- P₂(I) = 0.195501 (MC 0.195879).
- The Killing and chordal assignments agree on every sample.
- **Ranking:**
  - C-ω-ω 0.474;
  - D-ω-ω 0.121;
  - C-I-ω and C-ω-I 0.115 each;
  - B-ω-ω 0.052;
  - …;
  - **B-I-I 0.0031, 12th of 16**;
  - A-I-I below 10⁻⁵.
- P(B-ω-ω)/P(B-I-I) = 16.934. **The kill fires. MEH selects against W_B: CLOSED.**

**On the faithful G_PS** (post hoc, referee F5; `h22_post_referee_meh_gps.py`, trace metric, equal couplings,
N = 4 × 10⁵, both lifts):
- C-ω-ω 0.606, D-ω-ω 0.117, C-ω-I 0.092;
- **B-I-I 0.00029, 12th**;
- the referee's independent G_PS runs give 0.00026, 0.00038 (Killing weights 8:4:4) and 0.00026 (chordal).
- The kill fires harder on the faithful group. The ratio 16.9 holds only on the direct product.

**Robustness of the SU(2) factor** (corrected after referee F6).
- An I-basin [0, θ_b] has P₂(I) = (θ_b − sin θ_b cos θ_b)/π.
- Any class-function threshold map whose ω-basin contains [π/2, π] gives P₂(ω) > ½, and so P(B-ω-ω) > P(B-I-I) on G.
  The nearest-class map's ω-basin is [π/3, π].

**Recorded.**
- Conditioning on {A-I-I, B-I-I} gives P(B-I-I | {A-I-I, B-I-I}) ≈ 1.000 on G and on G_PS. Conditioned on
  SM-compatibility this is circular. Conditioned on CS integrality it is the pair (g).
- In the SM's own group the colour-centre sector is a central translate of the trivial one. Its MEH basin equals the
  trivial one's (1/3 each among {1, ω1, ω̄1}) (referee M17).

**Run 1 was superseded** (its log is kept as `h22_haar_quench_run1_output.txt`).
- Its self-test reported FAIL because the brute-force box {−3,…,3}⁴ was too small. On 16 of 3000 points the fast A₃
  routine had found a closer lattice point outside that box. Against a local brute force the routine is exact.
- Its unshifted midpoint grid put 2.43 % of its points (3.1 % of the Haar weight) exactly on basin boundaries
  (`h22_haar_quench_run1_diagnosis.py`, every 7th slice; no θ → −θ violations). The ties were broken towards the lower
  class index. That shifted the grid column by up to 0.006 absolute, and by up to 2.9 % relative on the smaller
  classes.
- The Monte Carlo column, the SU(2) factor and every label were the same in run 1.
- Run 1's code was edited in place for run 2. The docstring records the change, and run 1 is not reproducible from the
  present script.

## 5. Screens by candidate

Trap 1, giving dynamics to anything carrying the (6,4) form, applies to no candidate: none gives such dynamics. The
smooth quotient uses V₊, where the form is positive. S1, the neutrality of the graviton, holds for every candidate.

| candidate | drops H22†? | Trap 2 | Trap 3 | Habit A (Q4) | input count (R5) | genericity (S4) | strict K2 | verdict |
|---|---|---|---|---|---|---|---|---|
| (a) no-boundary / tunnelling | no | across sectors at tree level (R2) | the Λ-tuning version | exact (R1) | no fall | generic | neutral | CLOSED |
| (b) Coleman / wormholes / MPP | no | as (a) | Λ ↔ sector | — | no fall | generic | neutral | CLOSED |
| (c2) thermal history | no | as (a) | — | — | — | generic | neutral | CLOSED |
| (c4) MEH | **yes** | — | — | two estimators, two metrics, G and G_PS | would replace the sector with an initial state | generic | neutral | CLOSED (computed) |
| (c6) declared initial condition | — | — | — | — | no fall: a different type of input | generic | neutral | DECLARED (MODEL-BUILDING) |
| (d) counting, cone | yes | — | — | exact | — | generic | admissible (constrained cone) | CLOSED |
| (d) fewest states, linear arena | yes | — | — | exact | — | generic | admissible | fails (S-v) |
| (e) anomalies / cobordism | — | — | — | — | — | generic | consistent | CLOSED-BY-RECORD |
| (e) CS integrality | yes | — | — | exact | a filter | generic | neutral | keeps {A-I-I, B-I-I} |
| (e) smooth quotient of S(V₊) | yes | — | — | exact | relocated (N3) | uses V₊; generic as the 6 of SU(4) | neutral | CLOSED-BY-RECORD |
| (f1) anthropic | yes | — | — | — | replaced by a circular input | generic | neutral | CLOSED (circular) |
| (f2) vacuum uniqueness | yes | — | — | computed (block O) | same count | specific to the cone | neutral | REFORMULATION (colour half) |
| (f3)–(f7) | mixed | (f4) at tree level | — | — | — | generic | neutral | CLOSED |
| (g) CS + Haar quench | yes | — | — | G and G_PS | two declared principles for one datum | generic | neutral | UNCLEAR |

The SM calibration (Q5, R4) is degenerate here (referee M17). In G_SM, W_B is the colour-centre element ω·1₃ [I]. No
principle screened selects the SM's own colour-centre sector either: MEH ties it with the trivial one, and G_SM has no
D-analogue for R1. Nothing here distinguishes the bundle from a generic PS model on K.

## 6. What this changes, and the follow-ups

- **For the blueprint** (to apply in a later turn, if wanted; BP is not edited here; locations completed after referee
  M18):
  - **The H22† row** in BP §3.1 moves from UNTESTED to MODEL-BUILDING. Suggested cell: "screened 14 Oct over seven
    classes (this note): the sector holds D5 only as a declared initial condition; one sub-case UNCLEAR, a CS-integrality
    filter with a Haar quench, the filter unmotivated".
  - **The counts** become UNTESTED 5 and MODEL-BUILDING 8. BP §0 item 3 then reads "8 … model building" and "6 …
    untested or unclear", and drops the "(H22†; untested)" tag.
  - **BP §2.7**, the H22† door: "Status: UNTESTED as a principle" becomes "MODEL-BUILDING; screened (this note)".
  - **BP §3.2 item 7:** "screened 14 Oct: no principle found; one UNCLEAR pair; the ingredient stays a declared sector".
  - **BP §4.** The caveat "the energies tested never pick W_B" should cite (R1): for the cone content no one-loop
    functional at X = 0 picks it, in either orientation. The closing "but not a principle that weights them (§3.2
    item 7)" should cite this note.
  - **BP §5 item 4, second bullet:** "unsupplied by every class screened; see §3.3 for what a selector would have to
    do".
  - **NG-V5† (BP §1.4):** "the flat-connection energies never pick W_B: exact at one loop for the cone content (R1);
    with the condensate's tree-level energy the ordering is not decided by structure (§3.4): UNTESTED".
  - **SPEC §4,** the J3 row: "(untested)" becomes "(declared sector; screened 14 Oct; one UNCLEAR sub-case)".
- **For the record's reading of W_B.** At tree level, W_B is a false vacuum relative to the trivial sector (R2). With
  one loop added, the ordering is open (§3.4).
- **For a new framework** [I]. To select the W_B sector without declaring it, a framework needs a sector weight with
  four properties:
  - it is not a functional of the energy;
  - it does not use the Standard Model;
  - it acts in the cone content;
  - it reaches beyond the monotone one-loop class (R1).

  The only one in sight is the pair (g), and it needs a reason for the CS filter. Otherwise the sector stays a declared
  initial condition.
- **Follow-up 1, energetic (NG-V5†, not this door; the more consequential).** Compute tree level plus one loop over
  the 16 sectors on L(3,1), with Test S's content, at the S-nu carriers' parameters.
  - The tree level is the depths of the record's cone potential over each sector's arena: is V₂/V₁ below 1.4?
  - The one loop is the per-weight spectra of each field at each sector's vacuum, including vev-shifted gauge masses,
    in both statistics orientations.
  - The record's machinery has most of this: Test S's zeta data for twisted towers, the Hessian model and the scale
    chain.
  - A W_B global minimum would contradict NG-V5†'s pattern. It would select the D5-holding sector energetically,
    through the twisted towers' Casimir energy beating Trap 2's tree-level preference.
- **Follow-up 2: the kill test for (g),** stated here before any analysis.
  - Derive the four-dimensional θ-terms that a seven-dimensional Chern–Simons term (per factor, generic levels) induces
    on M⁴ × L(3,1) in each sector.
  - The pair survives only if two things hold:
    - (i) the induced θ of a factor is fractional exactly when that factor's CS(ρ) is fractional;
    - (ii) exact left–right parity (𝒦3) forbids the fractional values.
  - It dies if either fails, or if the construction's content cannot induce such a term. Test S's bulk is bosonic and
    its families sit on a brane, so a term would itself be declared, unless bulk families are used.
  - If it survives, (g) is OPEN-GENERIC and would need a frozen test of the Haar-quench part on G_PS.

## 7. Limits

- **Not frozen.** Nothing here is pre-registered under the programme's freeze rules. The two kill tests were written
  to a file before computing, without a hash. Everything computed after the referee is post hoc.
- **Analytic, not proved.** The verdicts for (a)–(g) are analytic arguments with record citations. Computed: (R1),
  the projection facts, the zero-mode counts, the orbit check, the CS values, the LPs and MEH.
- **One-loop scope.** (R1) holds for one-loop functionals in the flat holonomy background. It does not cover terms that
  depend on the condensate (§3.4), two-loop terms, or contents with 6, 10 or larger representations.
- **The §3.4 LPs are structural.** Their tree values are ranked by Schmidt rank, and their one-loop terms are linear in
  the twist counts. They show that windows are possible, not that the physical parameters lie in one.
- **A toy.** MEH is a toy. Its relaxation map (to the nearest class) stands in for Yang–Mills gradient flow on K from
  a strong-coupling start. The SU(2) kill is robust for threshold maps whose ω-basin contains [π/2, π].
- **Inferences.** These are [I], checked only by this note and its referee: (f5), the Bishop–Gromov remark, the
  cobordism computation, the constrained-cone zero-mode variety, and the motivation proposed for (g).
- **Literature from memory.** McNamara–Vafa 2004.06738, Coleman 1988, and the Einstein–Yang–Mills wormholes were not
  re-read.
- **Strict K2.** The status of the cone carrier under strict K2 is the record's (TCS Prop. S3). Its use for the
  constrained S is [I].
- **Not rerun.** No result of Tests S or S-nu was rerun. The S⁵/ℤ₃ scaling (×1.25) is arithmetic on TS's recorded
  variant.

## 8. Referee and dispositions

One independent referee, a fresh subagent, read the note, the working files and the cited record on 14 Oct, and wrote
`working/referee.txt`. It re-ran the group theory from explicit representation matrices, the LPs and MEH, including on
G_PS, in its own scratch scripts. Every finding was checked here before it was applied.

| # | finding | disposition |
|---|---|---|
| F1 | a non-energetic count (fewest massless states) picks W_B for the strict-K2 Majorana-menu content | **Accepted**, with one refinement. Checked post hoc (block Z): the minimum is uniquely B-I-I for E1 and E2, in both weightings. Added to (d) and (f3), and (S-v) added to §1.3: on that content W_B does not hold D5 (S-lin). The referee's UNCLEAR sub-case, counting on the constrained cone, closes: the cone's zero-mode variety is (4̄⊗2)^g/{±1}, which follows the 4̄ (§2.4). The one-loop content at the tip stays undefined; that is energetic (§3.4). §0, §3.3 and §6 rephrased. |
| F2 | vacuum uniqueness does not select W_B: all four B sectors have a single orbit | **Accepted.** Checked post hoc (block O). (f2) is now "fixes the SU(4) class; REFORMULATION of the colour half, completed only by (S-iii)", in §0, §2.6 and §5. The §1.1 wording is fixed, and the X_R-only arena is stated. |
| F3 | R2 is tree level; the energetic conclusions overreach | **Accepted, and extended.** "At tree level" is kept throughout. A post hoc LP over all 16 sectors (not only {A,B,D}) shows windows where tree level plus one loop makes W_B the global minimum. With one coefficient per spin they need V₂/V₁ < 1.4; the toy gives 2. With field-dependent coefficients they exist at every ratio tested (§3.4). NG-V5† is marked UNTESTED, and this is the main follow-up. |
| F4 | the §3.4 region for E1 is wrong | **Accepted**, and confirmed by an angular scan: Δ_S > 0 and −10 < Δ_V/Δ_S < 2 for the maximum, mirrored for the minimum. |
| F5 | MEH on the non-faithful group | **Accepted.** The pre-registered toy is on the simply connected cover. The G_PS result was added post hoc (P(B-I-I) = 0.00029, 12th; the referee's 0.00026 and 0.00038). The 16.9 ratio is now restricted to the direct product. |
| F6 | the §7 robustness sentence is false | **Accepted.** Replaced by the threshold statement (ω-basin ⊇ [π/2, π]). |
| F7 | the wormhole claim is wrong | **Accepted.** Weakened to "not examined; Einstein–Yang–Mills wormholes exist [L]". Gauge-neutral bosons are admissible under strict K2. The (b) verdict rests on the α's not reaching a discrete datum, and on energetics. |
| F8 | a missed filter: CS integrality | **Accepted**, values checked post hoc (block CS). Added to (e). Its combination with MEH is the new UNCLEAR pair (g), with numbers on G and G_PS and a kill test (§6). The referee had judged the filter not to change the verdict; the pair is this note's addition. |
| F9 | "a selector would have to see V₊ or the 10" over-generalises R1 | **Accepted.** §3.3 and §6 rephrased. |
| F10 | the strict-K2 position | **Accepted.** §3.4 now reads "every *elementary* Higgs" (K2N-G2). §1.2's carry-over to the constrained S is marked [I], with TS §1.4 cited. |
| M1 (a)–(g) | citation precision | **Accepted, all seven:** the RS quotes and BP's paraphrase; ODS "type"; σ_max under L1 (label A); the free-ℤ₃ statement cited as the elementary fact plus KKR l.62; ST §1 P6 and its wording; the Michel row as [I/C]; (f6) as [I]. |
| M2 | a/b arithmetic | **Accepted:** 10⁹–10¹². |
| M3 | run-1 description | **Accepted.** The magnitudes are stated (0.006 absolute, 2.9 % relative), the diagnosis is saved (`h22_haar_quench_run1_diagnosis.py`: 2.43 % of points, 3.1 % of the weight) and the non-reproducibility is noted. |
| M4 | vol(H) is not linear | **Accepted;** stated in §3.1, with the referee's values. |
| M5 | convex functions: only the maximum is at an end | **Accepted.** |
| M6 | non-convex functions peak at B on open sets, not only after a tuning | **Accepted;** §3.1 reworded. |
| M7 | χ ↔ χ̄ for spinors | **Accepted:** the quaternionic structure is in the proof. |
| M8 | SU(4) charge conjugation is not a symmetry of the content | **Accepted;** the clause is removed. |
| M9 | the cobordism statement | **Accepted:** stated for BG, and as a null-bordism of bundles. |
| M10 | the (f5) qualifier | **Accepted,** with the referee's k values. |
| M11 | Bishop–Gromov sign | **Accepted.** |
| M12 | the thermal heuristic | **Accepted;** the claim is dropped, and (c2) closes on R1 and energetics. |
| M13 | (d) details | **Accepted:** the minima by content, and the topological-remnant caveat. |
| M14 | "every peak diverges equally" | **Accepted;** reworded. |
| M15 | longevity: bubble of nothing | **Accepted;** added to (f4). |
| M16 | MEH as maximum entropy | **Accepted;** §4.1 caveats. |
| M17 | SM calibration | **Accepted;** reworded in §5 and §4.3. |
| M18 | blueprint propagation | **Accepted;** all locations listed in §6. |
| end note | the BP row recommendation | **Accepted in form** (MODEL-BUILDING plus one UNCLEAR sub-case). **Changed in content:** the UNCLEAR sub-case is the pair (g), not counting on the constrained cone (F1 refinement). |

## Sources

- Record files, by alias above.
- The restatement labels used:
  - `rem:principles`, `prop:chargebit`, `prop:orbifold-lift`, `rem:elementary`;
  - `cor:onebit`, `ass:vacuum`, `thm:commutant`;
  - `prop:spinps`, `prop:spinps-exist`, `prop:spinps-fields`, `cor:spinps-strings`;
  - `rem:observers`, `prop:inertia`;
  - the Conclusion (l.2376).
- Monolith: `paper/sm_from_lorentzian_metrics_standalone_clean.tex`, `rem:cc-HH-magnitude` (l.18266), as a retired
  claim.
- Computations, all in `working/`:
  - **Pre-registered:** `KILL_TESTS.txt`; `h22_twist_identity.py` with `h22_twist_identity_output.txt` (run 1, T1);
    `h22_haar_quench.py` with `h22_haar_quench_run1_output.txt` (superseded) and `h22_haar_quench_run2_output.txt` (T2).
  - **Post hoc, before the referee:** `h22_twist_identity_extra.py` with its output.
  - **Post hoc, after the referee:** `h22_post_referee_checks.py` (blocks Z, O, CS, T, R),
    `h22_post_referee_lp_variants.py`, `h22_post_referee_meh_gps.py` (blocks S, G, F),
    `h22_haar_quench_run1_diagnosis.py`, each with its output.
  - **Referee:** `referee.txt`.
- Runtime: the Codex CPython 3.12.14, with numpy 2.5.3, scipy 1.18.1 and sympy 1.14.0 from `scripts/_deps`.
