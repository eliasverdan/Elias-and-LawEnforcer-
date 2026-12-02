# The outer-theory specification: K1–K4, J1–J9, R1–R6 (reconstructed 14 October 2026; R6 added 16 October)

*The companion to `NOTE.md` (the no-go and its doors). It records in the repo the specification that a theory outside
the bundle must meet, with the bundle as its kinematic layer. Read-only synthesis; nothing computed. Nothing here edits
a paper, canon/, START_HERE.md or PAPERS.md. First committed in 2f035ec (15 Oct).*

## 0. Provenance, and what is reconstructed

- **Where it came from.** The specification was worked out in chat on 11 Oct 2026, after the author decided that the
  dynamics must come from a theory outside the bundle. It was never written to a repo file.
- **The erratum this file answers.** START_HERE.md (l.281–283 as of 14 Oct) says the requirements were "recorded in
  the screen note's §0: K1–K4 kept, J1–J9 to supply, R1–R5 rules". They were not. The screen note
  (`../k2_uv_screen_2026-10-11/NOTE.md` §0) records only:
  - K2 and its split into K2f and K2b;
  - the weaker K2′;
  - the criterion "no gauge-neutral fermion at any mass";
  - J2, as the screen's question Q2;
  - a paragraph "what would change the outer-theory spec".

  The gap was flagged as an erratum in `../dynamics_options_2026-10-13/OPTIONS.md` §5 and in its
  `working/C_gauge_bundle.txt` §2, which also gives a reconstruction. This file is the record the START_HERE line
  should point to. START_HERE itself is not edited here.
- **Marks on every item.**
  - **[V]** The wording is verbatim, or nearly so, in the repo file cited.
  - **[Rc]** Reconstructed. The content is in the repo files cited; the 11 Oct numbering and short titles are known
    only from `C_gauge_bundle.txt` §2, which reconstructed them from a chat-only memory note.
  - **[I]** Sharpened or added here.
  - **[R]** and **[L]**, as in `NOTE.md`: the record (file and section, or a restatement label) and the literature as
    checked by the record entry cited. *(16 Oct: stated here; they were used from the start.)*
- **Decision applied: strict K2 (kept by the author on 16 Oct).**
  - The 14 Oct survey recommends adopting strict K2 as the programme's statement of the global form
    (`../gauge_bundle_mechanisms_2026-10-14/NOTE.md` §0 item 3, §4 item 1).
  - This specification adopts it on the instruction of the session that commissioned this file, which is working
    towards the author's 14 Oct goal of a new dynamics framework.
  - OPT §4 calls the choice between strict K2 and K2′ the author's, and GBM §4 lists its items as not yet applied.
    The author's own decision is not recorded. If the author chooses K2′, the strict-K2 consequences in §1 and the
    strict-K2 sentence in §4 change; nothing else does.
  - *15 Oct: asked directly, the author chose to leave the choice open. 16 Oct: the author decided to keep strict
    K2, so it is no longer provisional.*
  - K2′ is recorded in §1 as "gauged matter parity, generic (Martin 1992)". It does not count as carrying the bundle's
    global form.
- **16 Oct: the λ line folded in.** The 15–16 Oct results on λ (the gauge-metric paper's fourth version and the
  follow-up notes beside it) change K1, K4 and J9, add rule R6 to §3, and add one line each to §5 and §6. Each change
  is marked *16 Oct*. Nothing else here changed, and nothing new was computed.
- **29 Oct: the search closed.** The author closed the search for the dynamics (`NOTE.md` §9). This specification
  stays as the entry test for a framework not yet named, together with the necessary-conditions note's N1–N8 as the
  obstruction audit corrected them (`NOTE.md` §9.2; N1–N8 come from an unrefereed note). K2 gains a dated note on
  the heterotic gate; nothing else in this file changed.
- **9 Nov: the discrete-ℤ₂ rule qualified (the author's decision).** The cone and K2 scopings and their referee reads
  (`../cone_k2_scoping_2026-11-09/`: A §2.5 and M4, `REFEREE_A.txt` item 2, `SYNTHESIS.md` §2) found that K2's group
  form and its state form part company for a field whose discrete ℤ₂ confines. Asked on 9 Nov, the author decided
  that SPEC should say such a field is allowed under strict K2, so the state form is the operative one. The change is
  marked *9 Nov* in K2 and K2′. No count moves, and nothing else in this file changed.

Aliases as in `NOTE.md`. Also: DIP = `SR/RESULTS_2026-09-28_declared_input_predictions.md`; COS =
`SR/notes/cosmology_2026-10-10/BRAINSTORM.md`; FLS = `SR/notes/flavour_scoping_2026-10-10/NOTE.md`.
*16 Oct:* GMv4 = `gauge_metric_paper/gauge_metric.tex`, fourth version (refereed: `REFEREE_2026-10-15_v4.txt`);
EXT = `gauge_metric_paper/extension_2026-10-15/REPORT.md` (directions A–F; exploratory, unrefereed); LPL =
`gauge_metric_paper/lms_positive_lambda_2026-10-15/NOTE.md`; LMR =
`gauge_metric_paper/lms_microcanonical_representative_2026-10-15/NOTE.md` (the final de Sitter verdict, which revises
the caps and constraint notes beside it); MW = `gauge_metric_paper/matter_window_2026-10-15/NOTE.md`. LPL, LMR and MW
are exploratory and unrefereed.

## 1. Kept from the bundle: K1–K4

The outer theory must keep these. They are the kinematic layer 𝒦 of `NOTE.md` §1.1, regrouped as the 11 Oct spec
grouped them.

**K1. The Pati–Salam type and left–right parity, as an elementary compact connection on a separate bundle.** [Rc]
- Content [R]:
  - the type: the compact part of so(6,4) is su(4) ⊕ su(2)_L ⊕ su(2)_R exactly for a Lorentzian base and λ < −¼
    (RS `mt:type`, `prop:compact`);
  - only the compact part can be gauged (`prop:unitary`);
  - the bundle is separate from the fibre (`prop:centraliser`, `cor:separate`), and its connection is elementary,
    with declared kinetic terms (`rem:elementary`);
  - spacetime parity acts on the fibre as left–right parity (`prop:parity`).
- What the outer theory supplies: the connection's dynamics and couplings (J1).
- [I] (as in `C_gauge_bundle.txt` §2): K1 already makes the connection elementary. The outer theory is asked for
  numbers, not for the bundle.
- The no-go's parts NG-G1–NG-G6 (`NOTE.md` §1.4) are why K1 says "elementary".
- *16 Oct: the structural reason for the fourth negative direction.*
  - [R] Under full diffeomorphism invariance the gauge planes N_k are n-dimensional, and (P) fixes G_{−1/2}: among
    arbitrary bilinear forms the solutions form a line (`thm:gauge`; EXT D5′). A totally null n-plane needs n
    negative directions, and the traceless sector supplies only the n − 1 shifts, so the conformal mode is the n-th:
    the fourth, for n = 4 (`cor:conformalsign`; GMv4 Cor 5.1, Rem 5.2).
  - [R] For TDiff (unimodular gravity) the gauge planes are {k⊙ξ : ⟨k,ξ⟩ = 0}, null for every G_λ, so (P) is vacuous:
    on V₀ the solutions among arbitrary forms span 26 dimensions in signature (1,3). Adding the Weyl direction g
    (WTDiff) forces λ = −1/n, the degenerate DeWitt metric with g in its radical. Diff × Weyl has no solution (EXT
    D5, D5′; exact).
  - [R] The traceless sector V₀ of a Lorentzian base has inertia (6,3) (`prop:inertia`, proof), and so(6,3) has
    compact type su(4) ⊕ su(2), under which the 16 is vector-like, (4,2) ⊕ (4̄,2) (`rem:volume`).
  - [I] So the fourth negative direction needs full diffeomorphism invariance, and with it so does what K1 reads off
    the fourth direction: the second su(2) factor, left–right parity and the chirality of the family. A TDiff or
    WTDiff formulation leaves a (6,3)-type field-space metric, (6,3) on V₀ or (6,3) plus a null line. An outer theory
    whose gravity is unimodular or Weyl-transverse loses the gauge reason for λ < −¼, and must declare the sign.
  - [I] This qualifies `rem:volume`'s "the fibre of the metric bundle is the full space of metrics in every
    formulation of gravity, unimodular ones included" without contradicting it: the fibre is the full space, but only
    full diffeomorphism invariance forces, through (P), the sign of its conformal direction.

**K2 (strict). The spin–Pati–Salam global form, on the whole theory.** [V: `k2_uv_screen` NOTE §0]
- **Statement.** "The symmetry group of the whole theory is G_F = (Spin(1,3) × G_PS)/⟨(−1, c)⟩, with
  c = exp(3πi(B−L)). Equivalently, every state, at every mass, obeys (−1)^{2s}·c = +1."
  - *9 Nov: the two forms agree for every field whose quanta are states. They part company for an elementary field
    whose discrete ℤ₂ gauge group confines it, or is Higgsed together with Pati–Salam: the group is then the product
    form, but no state has (−1)^{2s}·c = −1. The state form is the operative one (the author's decision; K2′ below).*
- **Split** [V]: K2f, every fermion has c = −1; K2b, every boson has c = +1.
- **Criterion** [V]: no boson and fermion anywhere in the spectrum, at any mass, may share a central character. The
  graviton is a gauge-neutral boson, so there is no gauge-neutral fermion at any mass: "no gravitino, modulino,
  dilatino or sterile singlet, massive ones included".
- **Origin** [R]: `prop:spinps` proves it for the construction's fermions, the Cl(7,7) Majorana–Weyl module. The
  construction's own bosons satisfy it too: the NCG menu complies, and an elementary (4̄,1,2) would force the product
  form, an extra input (K2N §0, citing the 29 Sep topology/cosmology scoping §3.2 and COS D1). Its extension to every
  state of the outer theory, at every mass, is the specification's requirement. *9 Nov: an elementary (4̄,1,2) whose
  discrete ℤ₂ confines does not force the product form on the states (K2′).*
- **Consequences under strict K2** [R]:
  - No N = 1 supersymmetry with Pati–Salam-neutral supercharges: every superpartner and the gravitino are
    inadmissible (COS §0 item 3; K2N §8).
  - No type II/I brane construction, supersymmetric or not, since the closed-string gravitino is gauge-neutral and
    NS bosons share Chan–Paton bifundamentals with R fermions (K2N §6). Brane supersymmetry breaking is excluded too.
  - No elementary (4̄,1,2) or (4,1,2) boson at any mass (`prop:spinps-fields`; K2N-G1). *9 Nov: as a state. A field
    whose discrete ℤ₂ confines has no such states and is admissible (K2′).*
  - Every elementary PS → SM Higgs is the (10,1,3) or larger, so the triplet content is forced (K2N-G2). This is prior
    art and must be cited: Martin, hep-ph/9207218, every order parameter has even SU(4) quadrality (GBM §0 item 4).
    *9 Nov: the one exception is a breaking field (4̄,1,2) whose discrete ℤ₂ confines. Its order parameter,
    S = XXᵀ in (10,1,3) + (6,1,1), still has even quadrality, but it is the declared C2 cone (K2′).*
  - At Kac–Moody level one there is no admissible elementary breaking. The (10,1,3) is massless only at equal levels
    k ≥ 4; the smallest unequal choice is (3,4) (K2N-G3).
    *16 Oct result, propagated 20 Oct: with left–right parity, strict K2 makes every level odd, so equal level 4 and
    (3,4) are excluded; see the k ≥ 4 item below.*
  - No single open string carries an admissible breaking boson (K2N-G4).
  - ℤ₂ strings form at the Pati–Salam breaking (`cor:spinps-strings`).
  - No neutralino and no matter-parity dark matter; dark matter is a declared input (COS §0 item 3).
- **What strict K2 leaves** [R]:
  - Four-dimensional field theory, non-supersymmetric Pati–Salam or SO(10) with tensor-only Higgs fields: it CARRIES
    K2 and SURVIVES, but supplies no numbers (K2N §8).
  - No known string class:
    - the non-supersymmetric heterotic strings (10D; smooth Calabi–Yau; the S̃ class of FMP) and tachyon-free type 0′
      carry only K2′ (K2N §3–§6);
    - type 0B Ω-type orientifolds carry strict K2 at Chan–Paton level, but keep the closed tachyon and have no J2, so
      they are CLOSED (K2N §6);
    - in Florakis–Rizos–Violaris-Gountonis Model 2 no central element satisfies even K2′ (GBM §3);
    - higher-level heterotic Pati–Salam (k ≥ 4) would allow the (10,1,3), but nothing has been built, and its K2
      status is unknown: OPEN but EMPTY (K2N §8; GBM §5, where it is "the only one that could reopen the UV route").
      - *16 Oct result, propagated 20 Oct* (`../heterotic_level4_count_2026-10/NOTE.md` §0, §3–§5, §8 items 1–2;
        refereed; the referee's F13 reversed the first draft's CLOSED): K2 status settled (even k₄ excluded by
        theorem); OPEN only through diagonal breaking at odd total levels, a thin window on weights; EMPTY (nothing
        built), so the next line stands. Strict K2 forces the total SU(4) level k₄ odd in every construction (level
        matching), with kL + kR ≡ 2 (mod 4) from the G_PS quotient, and with left–right parity all levels odd; at
        level one it forces SO(10)₁ with a tachyon in its 10. At odd levels, orbifold-point realisations in the
        families checked give h(10,1,3) ≥ 9/8. Breaking products to the diagonal Pati–Salam with c-even
        bifundamentals keeps strict K2 and reaches h(10,1,3) ≥ 23/24 at (5; 5, 5), with parent central charge 19 of 22.
      - *29 Oct (`../heterotic_gate_2026-10-28/NOTE.md`, refereed twice; `NOTE.md` §9.1 item 3): the first gate, at
        (5;5,5) for (−1)^F c orbifolds of a supersymmetric parent. Tree level is CLOSED; at one loop D5 is
        anti-selected in the generic case (argued, not computed). The class as a whole is reduced to model building
        with declared conditions (its §5).*
      - *3 Nov (`../heterotic_higher_levels_2026-11-03/REPORT.txt`, Test HG-L; refereed, accept with corrections, all
        applied): HGL-DEAD at tree-level matching with g_s ≤ 1.5. The level sets beyond k4 ≤ 5 where the Kostant
        channels that would select D5 at tree level are allowed (k4 ≥ 9, k ≥ 5) fail the matching whenever the
        Pati–Salam currents are present at the string scale (g_s ≥ 1.518 in the window). They also fail c ≤ 22 in
        every free-field fixed-algebra realisation, which is where a diagonal-breaking phase below the string scale
        would come from. The next line stands.*
  - So strict K2, together with J2 and a stable vacuum, leaves no known string class [R: `C_gauge_bundle.txt` §4].
    *28 Oct: still true with J2's weaker form (J2's 28 Oct note), since its twisted-sector variant is uncounted and
    unbuilt.* *3 Nov: the variant is now counted: GAP5-DEAD under strict K2 at tree-level matching, conditional
    on that test's condition (R) and g_s ≤ 1.5 (`../gap5_twisted_g3221_2026-11-03/REPORT.txt`).*
  - The gravity-selected SO(10) completions (the soldered SO(10), the (11,3) cousin) carry K2 automatically [I in
    `C_gauge_bundle.txt` §3 E]. They give up the separated reading; Hyper-K decides them.
- **K2′, recorded and not adopted.**
  - [V: K2N §0] "(−1)^F = c·h, with h central in the rest of the gauge group (hidden, horizontal or Kaluza–Klein)."
  - [R: GBM §3; `C_gauge_bundle.txt` §3 A1] In supersymmetry R_p = (−1)^F·P_M, and P_M = c on every Pati–Salam-charged
    state, so K2′ holds iff R_p lies in a gauged R-symmetry, or a Kaluza–Klein or winding U(1), outside Pati–Salam. As
    a constraint on content it is Martin's gauged matter parity, which generic supersymmetric GUTs satisfy. It fails
    the genericity screen.
  - [R: K2N §0; GBM §3] With a discrete ℤ₂ h the group is the product form, so that is no escape.
  - *9 Nov (the author's decision): this holds when h is flat or deconfined, so that the c-odd quanta are states. The
    tipped rank-one cone is X with a ℤ₂ at infinite coupling, and by Fradkin–Shenker (charge-1 matter [L]) a ℤ₂ that
    confines, or is Higgsed together with Pati–Salam, at any coupling shares its phase. No state then has
    (−1)^{2s}·c = −1, so an elementary (4̄,1,2) with such a ℤ₂ is admissible under strict K2. It reopens nothing: it is
    the declared cone again (scoping A: ADMISSIBLE-NOT-REALISED), and its local physics is the product form's (scoping
    B: RAISES-COUNT) [R: `../cone_k2_scoping_2026-11-09/` A §2.5 and M4; `REFEREE_A.txt` item 2].*
- **Falsifiers** [R: `C_gauge_bundle.txt` §3 end; COS §0]: a superpartner, a gravitino, or any other fermion with
  c = +1 (for example a Pati–Salam-singlet fermion), at any mass, falsifies strict K2.
- **The filter at work** [I, 16 Oct: `../door0_cfs_2026-10-16/NOTE.md`]: causal fermion systems realise G_F natively
  for a full-16 vacuum, yet their only mechanism for observed chirality leaves a gauge-neutral ν_R, which strict K2
  forbids.

**K3. The matter: one 16 per family and its menu.** [Rc]
- One generation is a half-spin module of Cl(6,4), (4,2,1) ⊕ (4̄,1,2), with the observed hypercharges
  (`prop:sixteen`, `prop:hypercharge`) [R].
- The finite algebra of the spectral Pati–Salam model has KO dimension six, under the premises of
  `thm:reconstruction` [R].
- The Dirac menu per family is Sym²(16) = 10 ⊕ 126, with no 120. That rule is one-family. At N_f = 3 the finite datum
  gives (10 ⊕ 126) ⊗ Sym²(ℂ³) ⊕ 120 ⊗ Λ²(ℂ³), so the Dirac Yukawa matrices are general complex (MR §1.2 correction;
  FLS) [R].
- The menu bosons (1,2,2), (15,2,2), (10,1,3), (10̄,3,1) and (6,1,1) are admissible under K2, and so are the
  declared extensions (15,1,1) and (1,1,3) (K2N-G1; `prop:spinps-fields`) [R].
- The Lorentzian composition (J₋, γ_F) has Majorana–Weyl fermions (`prop:lorentzian`) [R].

**K4. λ = −½.** [Rc]
- The DeWitt form G₋½ is, up to scale, the unique form on V that gives the pure-gauge planes of light-like waves zero
  norm and the graviton polarisations positive norm (`thm:gauge`; `cor:conformalsign`) [R].
- The type selection uses only λ < −¼ (`mt:type`) [R].
- How fixed it can be made [R]:
  - Test DH (`SR/RESULTS_2026-10-12_testDH_dirac_hkt_lambda.md`, EXIT F): the ADM/HKT supermetric is reached only at
    −½, but the choice is relocated into the premise, not removed;
  - Test VH (`SR/RESULTS_2026-10-12_testVH_volume_hessian.md`, EXIT V): the volume-Hessian route depends on the field
    variables (g gives −½, g⁻¹ +½, frames −1).
- The same −½ is the level-zero gravity line of every very-extended Kac–Moody algebra (EHTW 2003; KE Q1) [R, L].
- *16 Oct: what K4 is.*
  - [R] A consequence of the closure premise, "low-energy gravity is GR, and the fibre metric is its kinetic form in
    the minimal gauge":
    - in the de Donder family the Einstein–Hilbert symbol is ⟨k,k⟩ times a fibre metric only in the harmonic gauge
      with the Feynman weight, and that metric is G_{−1/2} (GMv4 Prop 4.2);
    - conversely, gauge invariance and minimality in the (P) gauge force the Fierz–Pauli symbol, the Feynman weight
      and G_{−1/2}, with no Lorentz covariance, locality or symmetry of the symbol assumed (GMv4 Thm 4.4; EXT A,
      Theorem A);
    - among the nondegenerate G_λ only −½ closes in its own orthogonal gauge (de Donder with β = −λ) with a local
      weight; with k-dependent weights every λ ≠ −1 closes, non-locally (GMv4 Prop 4.6; EXT A2).
  - [R] Unobservable: no gauge-independent on-shell quantity depends on the value of λ, for a fixed contour
    prescription (EXT F; GMv4 §10).
    - At one loop λ enters only through local terms. They renormalise Λ, G_N and the curvature-squared couplings,
      and vanish in dimensional regularisation.
    - In the Vilkovisky–DeWitt action the correction is proportional to the equations of motion.
    - The off-shell selections of −½ (Vilkovisky's prescription, Falls's BRST measure, the Knopki–Kuntz fixed point)
      are forms of the closure.
  - [R] What has operational content is the sign:
    - the sign of 1 + nλ, in the Knopki–Kuntz phase and in the phase of the sphere partition function (the conformal
      Killing modes);
    - the window −1 < λ < −1/n (ρ > 0) for the Liu–Marolf–Santos contour rule. Agreement with thermodynamics needs
      it at the level of the symbol; that it suffices rests on LMS's numerics, for Λ ≤ 0 (GMv4 Thm 6.3, Cor 6.4,
      Rem 6.5, §10). For Λ > 0 see J9.
  - [R] The window survives the programme's matter at the level of the symbol. A Maxwell field leaves it unchanged
    (the window is LMS's premise), and the programme's scalars move it by nothing measurable (K₀ − 1 ≤ 3 × 10⁻⁶). Only
    a field-space metric with strong trace–scalar mixing moves its upper end (MW summary, M1–M3).
  - [I] So K4 is neither a separate job for the outer theory nor a kill condition. Any outer theory whose low-energy
    gravity is GR, quantised in the minimal gauge, has λ = −½ automatically, and no observation tests the value.
    What the kinematic layer uses is the sign λ < −¼ (`mt:type`), which full diffeomorphism invariance supplies
    through (P) (K1, 16 Oct).
  - [I] Rule R6 (§3) records the one place where the closure premise constrains ultraviolet dynamics.

## 2. Jobs for the outer theory: J1–J9

The 11 Oct short titles are [Rc]. Each job lists what the record holds, which declared input of RS's Conclusion it
would replace (inputs (i)–(vii)), and which part of the no-go stands in its way (`NOTE.md` §1.4).

**J1. Couplings and content.** [Rc]
- Predecessor [V: BS §3 J1]: "Gauge fields with healthy kinetic terms and g ≈ 0.5 near 10¹⁵–10¹⁷ GeV, which do not
  charge the graviton and are UV-controlled."
- The record holds [R]: with g_L = g_R, the SM data put g₄ = g_L = g_R at Λ ≈ 1.345 × 10¹⁵ GeV and m_R ≈
  4.52 × 10¹³ GeV (Test LR, LR.3). Isometry gauge fields fail at g ≈ 0.5 (the control identity).
  *28 Oct: these are the one-step values (J2's 28 Oct note).*
- Would replace the declared kinetic terms of input (vii). The separate bundle itself is kept (K1).
- In the way: NG-G1–NG-G6. Open doors: the separated reading (declare), H11† (elementary higher-dimensional or string
  gauge fields), door 0.

**J2. An admissible PS → SM breaking, with a four-dimensional Pati–Salam phase down to m_R.** [V: K2N §0, Q2]
- Wording [V]: "an admissible PS → SM breaking with a 4D PS phase down to ~m_R ≈ 4.5e13 GeV".
- The 11 Oct title [Rc]: "PS → SM breaking without an elementary (4̄,1,2)".
- Under strict K2 the breaking Higgs is the (10,1,3) or larger (K1 consequences above) [R].
- Status [R]: available in four-dimensional field theory; unavailable in every known K2-carrying string class (K2N §8
  item 2).
- *28 Oct (obstruction audit, `../obstruction_audit_2026-10-28/NOTE.md` §2, refereed): the wording above is the
  one-step point of a line.*
  - *Test LR assumes the PS phase starts at m_R. K1 and the data fix one combination of m_R and the SU(4)-breaking
    scale M_C, not both.*
  - *With strict K2's minimal G_3221 content (bidoublet + Δ_L(1,3,1)₂ + Δ_R(1,1,3)₂), the record's two-loop engine
    (`../kk_repair_2026-09-27/working/quotient_running.py`) gives m_R from 4.5 × 10¹³ GeV (M_C = m_R) down to
    1.7 × 10⁶ GeV (M_C = 5 × 10¹⁷ GeV).*
  - *What K1, the data and strict K2 require is an admissible SU(2)_R × U(1)_{B−L} → U(1)_Y breaking at m_R, by a
    carrier whose SM-singlet component has T₃R = t, a nonzero integer, and B−L = −2t (minimally isospin 1 and
    B−L = ∓2; K2N-G2). LR parity (g_L = g_R) must hold above m_R, and SU(4) must break at some M_C ≥ m_R on the data
    line.*
  - *The one-step chain M_C = m_R = 4.5 × 10¹³ GeV is the menu-minimal point: within Sym²(16) only the (10,1,3) breaks
    SU(4) → SU(3).*
  - *Along the line the SM data and g_L = g_R are kept. A g₄ = g_L = g_R point above M_C exists only for
    m_R ≳ 10¹⁰ GeV, with the strict-K2 PS content. At the string-scale end 1/α₃ − 1/α_L ≈ +10 % at M_C.*
  - *The one string variant this opens is SU(4) broken by an orbifold twist at M_s, with the triplets in twisted
    sectors. It lies outside HLC's premise P2 and is uncounted. Its cost: m_R ≈ 2 × 10⁶–10⁷ GeV, a seesaw Yukawa
    y_ν ≈ 5 × 10⁻⁵, and ~10 % thresholds.*
  - *3 Nov (`../gap5_twisted_g3221_2026-11-03/REPORT.txt`, refereed): counted, GAP5-DEAD under strict K2. That cost
    belongs to kt = k3, where no reading survives at g_s ≤ 1.5. Without the test's condition (R) the survivors sit
    at m_R 10⁴–10⁶ GeV, with no threshold needed.*

**J3. The vacuum bit D5 and a light up-type doublet.** [Rc]
- Predecessors [V: BS §3]:
  - "J2. A bosonic sector, not induced by the fermions, that orients the Majorana condensate (D5) and makes the
    up-type doublet light. Or a superselection that removes the wrong orientations from the field space."
  - "J3. A point in G/K. Something physical (a vev, a topological sector, an initial condition) has to pick the
    vacuum, because the geometry cannot."
- [I] A point on a gauge orbit needs no selection. What must be picked is the orbit: product lines against entangled
  lines (`thm:commutant`). A Pati–Salam-invariant potential with the right signs can pick it, so no non-invariant
  datum is needed (A2W F4; `NOTE.md` §1.2 and NG-V4). The geometry cannot pick it, since a functional of the fibre's
  geometry alone supplies no majorant, complex structure or Majorana line (NG-V4).
- The record holds [R]:
  - the datum is one condition, technically natural (`ass:vacuum`, `cor:onebit`);
  - the spectral action answers it the wrong way (`thm:lock`);
  - the W_B sector holds it metastably, as a declared alternative (Test S-nu, OVERLAP; `rem:principles`).
    *28 Oct (obstruction audit §0 item 5(a)): computed with an elementary bulk X_R and X_L. Under strict K2 it holds
    only if the constrained cone S = XXᵀ is an admissible arena, which TCS Prop. S3 and RS affirm and NAS §1 denies.*
- Replaces inputs (i), (ii) and (iv), and (iii) for one family.
- [C] *Added 21 Oct, from the 18–21 Oct vacuum line (START_HERE, "Where the vacuum line stands").*
  - The declared su(8)-current exchange supplies the orbit half in a band of its coupling: on the Majorana arena,
    and as a Gildener–Weinberg vacuum when the bidoublet is held at zero.
  - It does not supply the light up-type doublet. At D5 the up-type doublet stays the heavier one in the whole
    window, even with the exchange on the whole right-handed density. A declared mass that makes it light
    destabilises D5, at tree level for any φ quartic and in the GW case
    (`notes/vacuum_gw_fulldensity_2026-10/NOTE.md` §6).
  - On the whole Weyl density (the su(16) exchange, with the compact sign for its L–R block) the up-type doublet is
    the lighter one for κ > 1. But a mass-tuned light up-type doublet's vacuum is then deeper than D5 in the whole
    window (tree level; `notes/vacuum_su16_exchange_2026-10/NOTE.md` §5).
  - So in this class J3's two halves are two declared inputs: the orbit's sign, and a light up-type doublet at a
    stable D5. A candidate must make the up-type doublet light at D5 while D5 stays stable (k_u² < 16Qd).
- In the way: NG-V1–NG-V5. Open doors:
  - H13: a reason for the orbit-selecting sign, from a bosonic term the fermions do not induce (RS open problem (b));
  - H22†: a non-energetic selection of a sector;
  - H21's door leads into these two, and into H0b.

**J4. Magnitudes.** [Rc]
- The 11 Oct title [Rc]: "the sum rule, the λ_s squeeze, the boundary scale 10^15.3–10^17.8 GeV".
- Predecessor [V: BS §3 J4]: "Magnitudes. Either boundary data at a scale in 10^16.12–10^17.77 GeV, with n on the
  fitted curve to about 0.7 %, or honest inputs."
- The record holds [R]:
  - the sum rule 3y_t² + y_ν² = 4g² is excluded three times;
  - the λ_s squeeze (QGB §1);
  - the (k_tr, n) window 10^16.12–10^17.77 GeV and the M-Σ window 10^15.25–10^17.2 GeV.
  - [I] The 11 Oct range is the union of those two windows, rounded.
- Replaces input (v), the two tunings of f₂Λ².
- In the way: NG-M1 and NG-M2† (H23, H24†).

**J5. Flavour.** [Rc]
- The record holds [R]:
  - the flavour route is closed: about 66 parameters against 22 observables, and no tie to Y₁₂₆ (FLS);
  - Test Y is PASS-BROAD: the full menu fits all 18 observables and predicts nothing
    (`SR/RESULTS_2026-10-11_testY_declared_yukawa.md`).
- Replaces input (vi), and RS open problem (c), the family number and flavour.
- The no-go does not cover it: the record never had a dynamical route to flavour [I].

**J6. The type-II term and the baryon asymmetry.** [Rc]
- The record holds [R]:
  - leptogenesis passes with the type-II term in the triplet content (Test BAU), and in the doublet content (Test
    BAU-L);
  - the Σm_ν floor depends on δ (Test BAU-D).
- Under strict K2 the triplet content is forced (K2N-G2), which fits Test BAU's pass [R: K2N §8 item 3].
- [R: ODS §0 item 3] The best cosmological result and both remaining dynamics routes used incompatible field
  contents on 30 Sep.

**J7. Baryon number.** [Rc]
- The record holds [R]:
  - reading N has exact baryon number, so no proton decay in any channel. It is DIP's one qualifying prediction, and
    it is shared with the spectral Pati–Salam model. RS adds the caveat that "even that rests on a threshold fixed
    after its margin had been seen" (Conclusion, "What it predicts"; `app:completions`);
  - the healthy SO(10)-type completions survive only with two light extra multiplets, (15,1,1) and (20′,1,1) at
    m_R, at τ(p → e⁺π⁰) ≈ 5 × 10³⁴ yr (MARGINAL; `C_gauge_bundle.txt` §1 row 14, §3 E), and the soldering's Check L
    found no reason for those extras to be light (SOL §6);
  - Hyper-K decides between reading N and those completions (COS §0 item 4).

**J8. Strong CP.** [Rc]
- The record holds [R]: the left–right parity solution fails at tree level. The bidoublet's parity-allowed complex
  mixing with Σ gives θ̄ = O(1), so θ̄ is declared (RS open problem (d)).

**J9. Cosmology.** [Rc]
- The record holds [R] (COS §0):
  - no spectral scalar is the inflaton;
  - dark matter is declared, with no R-odd candidate under K2;
  - Λ is outside the construction.
- Monopoles and ℤ₂ strings require Pati–Salam breaking before the end of inflation (RS after `cor:spinps-strings`)
  [R].
- The shape modes, of order m_R², cannot be frozen by inflation (ASA-A11) [R: an ASA inference, unrefereed].
- *16 Oct: Λ > 0 gives no handle on λ.*
  - [R] On Sⁿ the Liu–Marolf–Santos rule, applied verbatim, converges for no α = 2λ: the volume mode has negative
    DeWitt norm and positive action. With that mode on its real contour and the conformal Killing vectors treated as
    gauge (Ivo–Maldacena–Sun's procedure I), it converges exactly for α ∈ (−(n+3)/(n+1), −2/n), an interval that
    contains α = −1, with Polchinski's phase i^(n+2) at every α (LPL §3). The conformal Killing gauge modes have
    negative norm throughout the window (GMv4 Rem 6.5; EXT E5).
  - [R] In de Sitter cavities the rule reproduces the black-hole transition for every α tested, and fails on the
    cosmological side (the second transition and the cosmological caps) for every α in the window (LPL §4).
  - [R] The final verdict is Laplace-last, the inverse Laplace transform of LMS's canonical Z(β), which needs no
    representative (LMR verdict and §8).
    - Every black hole has index 0 at every α in the window.
    - Every de Sitter cap has index −1 against 0 from thermodynamics, so the canonical cap mismatch (0 against 1)
      survives in the microcanonical ensemble.
    - The caps note's "ensemble effect" and the α = −1 statements hold only when the period is integrated before the
      rotation (T-first).
    - LMS's rule is established only at fixed period (LMR, addendum of 16 Oct).
  - [I] So Euclidean de Sitter consistency does not constrain λ. Black-hole horizons agree at every α in the window,
    cosmological horizons at none, and the Sⁿ phase is the same at every α. The contour reading of the sign (K4,
    16 Oct) holds for Λ ≤ 0 only. "Λ is outside the construction" stands, and Λ > 0 adds no constraint on λ.
- *20 Oct: an outer R6 scalaron as the inflaton.*
  - [R] A declared R + R² + C² sector of R6's G_μνR^μν type, with a fundamental Einstein–Hilbert term and a fakeon
    spin two, gives r = 8/N² and n_T = −1/N² if its scalaron inflates (`../qg_bundle_scoping_2026-10/NOTE.md` §0
    item 4 and §8, route QG-I). It is not a spectral scalar, so "no spectral scalar is the inflaton" stands.
  - [R] Test QG-I (`../test_qg_i_2026-10/NOTE.md` §0, §5 and §9 U5; frozen, refereed) returns NEEDS-D5-EXTENSION. The
    scalaron is OPEN only with a PS curvature coupling away from the spectral conformal value (a declared input), PS
    broken during inflation by Hubble-induced terms (the D5-during-inflation computation, not done), and a
    leptogenesis history below 5 × 10¹⁰ GeV (not done). At the conformal value D5 does not survive inflation: with the
    PS sector on the fundamental metric, the frame the verdict rests on, its conformal mass is 76–82 times the GW
    tolerance at the pivot exit.

## 3. Rules for screening a candidate: R1–R6

The 11 Oct titles [Rc]: "R1–R3 Traps 1–3; R4 the SM calibration; R5 the input count". The questions are BS §3's
six-question screen [V]; the numbering maps Q1–Q3 to R1–R3, Q5 to R4 and Q6 to R5. R6 was added on 16 Oct [I].

- **R1 (Trap 1, indefiniteness).** [V: BS Q1] "Does it give dynamics to anything carrying the (6,4) form without a
  majorant? Then expect ghosts (Trap 1). If it uses a majorant, is the majorant gauge or physical?"
  - Trap 1 dates from 28 Sep (BS §2.1). It has since become a theorem in two forms: for finite multiplets (MR §2.2,
    8 Oct; `NOTE.md` NG-G3) and, for connections, the Lorentzian naturality theorem (LN, 12 Oct; NG-G1).
  - Refinement [R: SOL §4]: the indefinite form may fix a sector, but it may not appear in a kinetic term.
  - *16 Oct result, propagated 20 Oct* [R: `../door_h8_unitary_reps_2026-10/NOTE.md` §5.1, §6; refereed]:
    infinitely many fields evade Trap 1's ghosts, but not the tuning for scalars. In every unitary representation
    the lowest rung's mass is a free K-invariant parameter, so door H8's scalar sub-door is CLOSED (theorem); the
    fermion sub-door is OPEN-GENERIC.
    *28 Oct (obstruction audit §0 item 5(c)): the scalar closure rests on a naturalness criterion that the record
    does not apply to the separated reading (H8N l.484–488). If it is dropped, the sub-door is OPEN-GENERIC; that is the
    author's call.*
- **R2 (Trap 2, Pauli democracy).** [V: BS Q2] "Is any vacuum-shape preference computed from a functional induced by
  the fermions (a trace of a positive function of D, a fermion loop, a fermion box in the running)? Then expect the
  spread vacuum unless there is a ghost (Trap 2)."
  - Now backed by `thm:lock`, the f₀ lock, KS-G4 and the partner-slope lemma, which is unrefereed (`NOTE.md`
    NG-V1).
    *28 Oct: the lemma was refereed on 25 Oct (`../partner_slope_lemma_2026-10-25/NOTE.md`). It holds exactly for one
    sector, and fails on the cone for an added sector whose (10,1,3) Yukawa differs from the 16's.*
- **R3 (Trap 3, one object with two jobs).** [V: BS Q3] "Which relation among independently measured parameters does
  it imply? Check that relation against data before building (Trap 3)."
- **R4 (the calibration).** [V: BS Q5] "What does the SM alone give under the same condition?"
- **R5 (the input count).** [V: BS Q6] "Does the net count of declared inputs go down? If not, what does it predict
  that generic PS does not? (Habit B)"
  - *28 Oct (obstruction audit §4 item 2): both clauses decide. The loop's checklist (C3) and BP's MODEL-BUILDING
    definition use only the first. So a candidate that keeps the count but predicts something generic PS does not
    would be filed MODEL-BUILDING without being judged on its prediction.*
  - *No instance is known. Five loop ideas stopped at C3 alone: LEDGER I1-10, I1-12, I2-03, I2-04 and I2-05.*
  - *2 Nov (OA gap sweep, `../oa_gap_sweep_2026-11-02/REPORT.txt` Part 3): the five were re-screened on the second
    clause under written rules (P1 observable, P2 robust, P3 new; comparators product-form and triplet-content
    LR-PS): all CLAUSE2-NONE, grades unchanged. Still no instance.*
- **R6 (the closure in the ultraviolet; 16 Oct).** [I: the rule is added here; its content is R: EXT D, Theorem D and
  D6–D6″] "If the candidate has genuine ultraviolet curvature-squared terms, are they of Gauss–Bonnet type, of the
  G_μνR^μν type (m₀ = m₂), or one form factor in BGKM's sense? If not, G_{−1/2} is not its minimal-gauge metric, and
  K4's reading (GR with the minimal gauge) fails where those terms dominate."
  - [R] For a covariant gauge-invariant symbol with spin-2 and spin-0 coefficients A and B, the minimal gauge's fibre
    metric is G_λ with (1+nλ)/(1+λ) = B/A, at every derivative order. So G_{−1/2} is the minimal-gauge metric iff
    B/A = 2 − n, Einstein's ratio (EXT D6, D6″; the formula is known: Avramidi, de Berredo-Peixoto–Shapiro).
    - For a·Ric² + b·R² that is b = −a/2: the combination R_μνR^μν − ½R² = G_μνR^μν, whose symbol is k² times
      Fierz–Pauli. With the Einstein–Hilbert term the massive spin-2 and spin-0 poles then coincide, m₀ = m₂
      (degenerate Stelle gravity).
    - At every derivative order it is BGKM's ghost-free condition a(□) = c(□): GR's quadratic action dressed by a
      single form factor.
    - A standalone R² term (Starobinsky) gives G_{−1}; a standalone Weyl² term gives G_{−1/n}.
  - [I] A Gauss–Bonnet term is topological in four dimensions and has no quadratic part around flat space in any
    dimension, so it leaves A and B unchanged. Its effect on curved backgrounds for n ≥ 5 is not checked.
  - [R] The spectral action fails the rule: its a₄ curvature terms are Weyl² plus Gauss–Bonnet, with no R² (Gate
    SC249, `gates/200-299/SPINOR_A4_STAROBINSKY_ASSEMBLY_v94.md` §3, cited in EXT D6), so its minimal-gauge metric is
    G_{−1/n}, not G_{−1/2}.
  - [I] Weyl² has no spin-0 part (B = 0), so its minimal-gauge metric is the degenerate G_{−1/n}, the WTDiff value of
    K1's 16 Oct item. Where a pure Weyl² term dominates the quadratic action, the conformal direction is null, not
    the fourth negative direction.
  - [R] Scope (EXT D6, caveat). In low-energy effective field theory, Ric² and R² can be removed by field
    redefinitions g → g + a·Ric + b·R·g, and Riem² reduces to the Gauss–Bonnet term in four dimensions. So the rule
    has no low-energy content, consistent with K4's unobservability. It bites only when the higher-derivative sector
    is treated as exact (Stelle- or agravity-type ultraviolet theories, infinite-derivative gravity), and then it is
    a statement about the massive spectrum: m₀ = m₂, or no extra poles with a single form factor. A derivative field
    redefinition also makes the field-space metric non-ultralocal, so (P) is tied to the chosen variables (as in
    GMv4 Prop 7.4). The rule is conditional on the closure premise.

**Companion screens in the record**, not numbered in the 11 Oct spec, kept here:
- **Habit A** [V: BS Q4]: "Does the key minimum or number come from a truncation or a single numerical path?"
- **Genericity** [V: START_HERE, the 7 Oct strategy decision]: "would a generic left–right-symmetric Pati–Salam model
  with the same declared inputs give the same answer? If so, the test is not about the metric bundle." This is S4 of
  the 14 Oct brief.
  - *28 Oct (obstruction audit §0 item 6): the comparator is not stated. Read literally ("the same declared inputs"),
    it includes strict K2's content and makes every QFT outcome generic. In practice the record compares against the
    product-form (doublet) content (`../framework_design_2026-10-26/NOTE.md` l.407–408).*
- **The 14 Oct screens S1–S5** [V: `../gauge_bundle_mechanisms_2026-10-14/working/BRIEF.txt`]:
  - S1 graviton neutrality;
  - S2 the global form;
  - S3 the three traps;
  - S4 genericity;
  - S5 what the candidate supplies, and what it costs in new inputs.
- **Check the record first**: grep the notes, the restatement and the gauge-metric paper before proposing a route (14
  Oct brief, rules).
- **Name the door** [I, new here]: for each target (Tg, Tv, Tm), name the hypothesis of `NOTE.md` §1.3 that the
  candidate drops, and read its status in `NOTE.md` §3.1. One dropped hypothesis passes one part of the no-go, not a
  whole route (`NOTE.md` §1.4, corollary (iii)).
- *28 Oct (obstruction audit §0 item 5(c)): naturalness is used as a closer (door H8 for scalars, through `NOTE.md`
  §3.2 item 5; the soldering's Check L), but it is listed neither among these screens nor among the targets. Whether
  it is a screen is the author's call. If it is, it belongs here; if not, H8's scalar sub-door is OPEN-GENERIC.*

## 4. The specification against the no-go

| job | what stands in the way (`NOTE.md` §1.4) | doors still open (`NOTE.md` §3) |
|---|---|---|
| J1 couplings and content | NG-G1–NG-G6 | the separated reading (declare); H11† elementary or string gauge fields (model building; no known string class under strict K2 with J2 and a vacuum); door 0 |
| J2 breaking with a 4D PS phase | K2, with K2N-G2–G4 | four-dimensional field theory with the (10,1,3) (no numbers) |
| J3 the D5 orbit and a light up doublet | NG-V1–NG-V5 | H13, a reason for the orbit-selecting sign (declared so far); H22†, a selection of a sector that is not an energy (untested on 14 Oct; screened 14–15 Oct: none found, and energetics never selects W_B, so the sector stays declared; NOTE §8); the declared su(8)-current exchange: the orbit half in a band, the light up doublet fails by mass tuning (21 Oct, `notes/vacuum_gw_fulldensity_2026-10/`); su(16) on M†M: ordering right, depth fails (21 Oct, `notes/vacuum_su16_exchange_2026-10/`) |
| J4 magnitudes | NG-M1, NG-M2† | H23 separate normalisations or criticality (model building) |
| J5–J9 | outside the no-go | each is a declared input in RS's Conclusion; no dynamical route is recorded |

**Under strict K2 [R: `C_gauge_bundle.txt` §4, overall; GBM §0].** No known string class qualifies. The only known
class that keeps K1–K4 and supplies J2 is four-dimensional field theory, which supplies none of the numbers in J1,
J3 and J4. [I] So the specification is not met by any existing framework. That is the starting point for the new
framework, not a verdict on it.

## 5. Differences from the earlier versions

- **From BS §3 (28 Sep), J1–J5:**
  - BS J1 is J1 here.
  - BS J2 (a bosonic sector that orients D5 and makes the up doublet light) and BS J3 (a point in G/K) merge into J3.
  - BS J4 is J4.
  - BS J5 ("keep what the fibre gives: the PS type, the 16, KO-6, left–right parity, λ = −1/2") became K1, K3 and K4.
  - New since 28 Sep: K2 (the global form), J2 (the admissible breaking), and J5–J9 (the open inputs).
- **From the 11 Oct chat version:**
  - The screen graded K2 and K2′ separately (CARRIES against CARRIES-H). Here strict K2 is adopted, so the
    CARRIES-H string classes no longer meet the specification.
  - The 11 Oct J4 range, 10^15.3–10^17.8 GeV, is wider than BS's 10^16.12–10^17.77 GeV because it includes M-Σ's
    window.
- **Numbering beyond K2 and J2** follows `C_gauge_bundle.txt` §2, which took it from a chat-only memory note. If the
  author remembers a different order, the content above stands and only the labels move.
- **From the 14 Oct version (16 Oct)** [I]:
  - K1 gains its structural reason: full diffeomorphism invariance forces the fourth negative direction, and TDiff
    and WTDiff leave a (6,3)-type field-space metric.
  - K4 is recorded as a consequence of the closure premise, unobservable on shell; the sign and the window are what
    carry content.
  - J9 records that Λ > 0 gives no handle on λ.
  - R6 is new. It is the first rule that screens a candidate's ultraviolet dynamics through the closure premise.
- **From the 16 Oct version (20 Oct)** [R]: J9 gains one item, an outer R6 scalaron as the inflaton, OPEN only with
  Test QG-I's three conditions (`../test_qg_i_2026-10/NOTE.md` §9 U5). Nothing else changed.
- **From the 16 Oct version, a second 20 Oct turn** [R]: K2 records the 16 Oct higher-level heterotic count
  (`../heterotic_level4_count_2026-10/NOTE.md`): even levels excluded by theorem, OPEN only through diagonal
  breaking, EMPTY. The bullet above covers the first 20 Oct turn (J9) only.
- **From the 16 Oct version, a third 20 Oct turn** [R]: R1 gains one line from door H8
  (`../door_h8_unitary_reps_2026-10/NOTE.md` §5.1, §7): infinitely many fields evade Trap 1's ghosts, but not the
  tuning for scalars.

## 6. Kill conditions inherited by any theory that meets the specification [R]

- Strict K2: a superpartner, a gravitino, or a gauge-neutral fermion at any mass.
- Baryon number: proton decay at Hyper-K's reach would exclude reading N; its absence would exclude the SO(10)-type
  completions with their two light extras (J7).
- Every relation among measured quantities that a candidate implies (R3).
- Not a kill condition: the leptogenesis texture's Σm_ν floor (64.1 meV) holds only at best-fit angles; with free
  angles there is no robust floor (COS §0 item 4).
- *16 Oct.* Not a kill condition either: the value of λ. No gauge-independent on-shell quantity depends on it (K4,
  16 Oct; EXT F; GMv4 §10).

## Sources

`../k2_uv_screen_2026-10-11/NOTE.md` §0–§8; `../dynamics_options_2026-10-13/OPTIONS.md` §3, §5 and
`working/C_gauge_bundle.txt` §2–§4; `../gauge_bundle_mechanisms_2026-10-14/NOTE.md` and `working/BRIEF.txt`;
`../brainstorm_dynamics_2026-09-28/BRAINSTORM.md` §3; `../minimal_rep_2026-10/NOTE.md` §1;
`../flavour_scoping_2026-10-10/NOTE.md`; `../cosmology_2026-10-10/BRAINSTORM.md` §0;
`../outside_dynamics_2026-09-30/SCOPING.md` §0; `../qg_boundary_scoping_2026-10-10/NOTE.md` §1;
`../missing_ingredients_2026-09-22/working/A2_walls.md` F4; `restatement_paper/restatement.tex` (labels cited,
Conclusion inputs (i)–(vii) and open problems (a)–(d)); START_HERE.md (the 7 Oct strategy block, l.281–283, the
12–13 Oct blocks).

*16 Oct:* `gauge_metric_paper/gauge_metric.tex` (fourth version; Props 3.6, 4.2, 4.6, Thm 4.4, Cor 5.1, Thm 6.3,
Cor 6.4, Rem 6.5, §10) and `REFEREE_2026-10-15_v4.txt`; `gauge_metric_paper/extension_2026-10-15/REPORT.md` (A, D5,
D6, E5, F) and its log `gm_extension_checks_log.txt`; `gauge_metric_paper/lms_positive_lambda_2026-10-15/NOTE.md`;
`gauge_metric_paper/lms_microcanonical_representative_2026-10-15/NOTE.md`, with the caps and constraint notes it
revises; `gauge_metric_paper/matter_window_2026-10-15/NOTE.md`; `gates/200-299/SPINOR_A4_STAROBINSKY_ASSEMBLY_v94.md`
(Gate SC249); `restatement_paper/restatement.tex` (`prop:inertia`, `cor:conformalsign`, `rem:volume`).

*20 Oct:* `../qg_bundle_scoping_2026-10/NOTE.md` (§0 item 4, §7 U5, §8 route QG-I); `../test_qg_i_2026-10/NOTE.md`
(§0, §4a, §5, §9 U5) and its `working/referee.txt`.

*20 Oct, K2:* `../heterotic_level4_count_2026-10/NOTE.md` (§0, §3–§5, §8 items 1–2, §10) and its
`working/referee.txt`.

*20 Oct, R1:* `../door_h8_unitary_reps_2026-10/NOTE.md` (§5.1, §6, §7) and its `working/referee.txt`.
