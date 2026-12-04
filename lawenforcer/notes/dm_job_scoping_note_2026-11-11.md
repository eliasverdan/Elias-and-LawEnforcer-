# Dark matter as the "job of its own": scoping DMJ (11 November 2026)

*Exploratory scoping at the author's request ("Yes, scope it", 11 Nov). It follows the main session's answer to "same
with dark matter, its declared, and nothing seems to supply it, but perhaps it has bearing on the inputs we currently
have to put in by hand?". The brief (`BRIEF.txt`) fixed the screens and verdict classes before anything was computed.
Not a frozen test. Refereed on 11 Nov by two independent reads (`working/referee_dmj_A.txt`, physics with its own
code; `working/referee_dmj_B.txt`, record, literature and logic). Their dispositions are in
`working/DISPOSITIONS_DMJ.txt`, which takes precedence; the corrections are applied below. Not committed. Nothing
outside this folder was edited.* *14 Nov (record update): committed since, in 9a763e6 (11 Nov).*

Tags: **[R]** the record (file:line in `working/R_record.txt`); **[C]** computed here (`working/structure_checks.py`,
log `working/structure_checks_log.txt`; `working/l0_scan.py`, log `working/l0_scan_log.txt`; `working/hand_checks.py`,
log `working/hand_checks_log.txt`); **[A]** argued here; **[L]** literature (`working/L_literature.txt`, with its
"checked" status); **[I]** inference.

## 0. Bottom line

**DMJ-NO-MERGE.** No dark-matter sector found merges dark matter with any declared input. The brief's prior was about
5 %.

The record had touched the idea twice, in unrefereed passing remarks: GL NOTE l.228–232, whose brainstorm also says
dark matter does not attack "the scale, B1, or the signs", and the old-ideas survey's item 9 (§2). This is the first
screen of it. The reasons are sharper than the brief expected:

1. **What dark matter's job fixes (DJ1, [A]).** The job is a stable, colourless, neutral relic with the observed
   abundance, made after Pati–Salam broke (PS broken before the end of inflation, T_RH < m_R).
   - It requires some such sector (J9's one item), but it does not single out this one. An axion or a scalar with a
     declared Z₂ does the same job (old-ideas `C_literature.txt` l.62–63).
   - Given the sector and D5, it confines the portals to an open cone (new here; conditional on D5, see item 9).
     - The cone is a set of linear inequalities at the D5 weights.
     - For the decuplet's moment-map portals it excludes 3 of the 8 sign patterns. It does not fix the signs.
   - With a declared inflation sector it fixes the lightest odd mass.
   - It is blind to a common rescaling of the portals, which is what the vacuum depends on.
   - So T3 holds at most for that cone, given D5. It never holds for the sector's presence, its stabiliser or the
     portal sizes that would carry the vacuum.
2. **Dark sectors without Pati–Salam charge are blind or declared (DJ2, [C] + [A]).**
   - On the decuplet carrier the only Pati–Salam-invariant Hermitian form is the norm (commutant dimension 1, checked),
     so renormalisable portals see tr G alone.
   - On the linear field the second form, the sextet norm, enters with a declared sign. That is relocation.
3. **Pati–Salam-charged inert multiplets with moment-map portals fall in the crux's exchange-window class (DJ3,
   [C]).** This is the "bidoublet-like sector with a job of its own" that the outside search left open.
   - For an inert decuplet, tr_S M² = 30λ₀²(tr G)² + 9λ_A²|G₍₁₅,₁₎|² + 40λ_B²|G₍₁,₃₎|² + 1.5λ_AB²|G₍₁₅,₃₎|²
     holds exactly. Its small-field (second-order) one-loop term is therefore a W(G) of Theorem `dat:thm:window`,
     with c's proportional to squared portals.
   - The moment-map portal spans 4 of the 9 Pati–Salam-invariant Hermitian structures on the decuplet carrier, and 4
     of 13 on the linear field. The others put tr_S M² outside W(G), in the class of crux Rem. `dat:rem:window`
     (referee A).
   - The class is the record's boson channel (CHANNEL_SCREEN C1–C3), with two computed instances:
     - BT's bidoublet (c₃);
     - the fibre-modes report's (6,2,2) modulus (c₁₃ only, so no window).

     New here are the decuplet identity and its lightest-state table, not the mechanism.
4. **Which multiplets can hold the dark matter (DJ4, [C]).**
   - With moment-map portals, among multiplets that carry a colour channel (c₁ or c₁₃), only symmetric powers of the 4
     can have a colourless, neutral lightest state: (10,1,3), (10,2,2), (35,1,5), and (10,3,1) with the colour portal
     alone.
   - (1,2,2) and (1,3,3) can too, for either sign, but they carry c₃ alone, which fails window condition (iii).
   - For the symmetric powers the portals then lie in a cone set by D5. All-negative portals always qualify. A dominant
     λ_AB < 0 also allows λ_A > 0 or λ_B > 0.
   - For the decuplet the dark matter is the stabiliser-odd twin of the ν_Rν_R condensate, its only colourless neutral
     component.
   - With moment-map portals the adjoint, the sextet and the SU(2)_R-only multiplets ((1,1,3), (1,1,5)) cannot hold
     it. With the general renormalisable portal the adjoint can (through a d-type coupling), and so can the SU(2)_R-only
     multiplets (through a (1,5) coupling); the sextet cannot (referee A; checked).
5. **Size (T2, [C]).** One loop, in the mass-independent reading (the spectral action as an MS-bar boundary condition at
   Λ); b = 0.4365, Λ/w = 10–12.
   - At fixed norm, D5 wins once the portal scale reaches s = 2.25–2.90. The largest single portal is then 4.7–4.8.
   - **A light dark-matter state needs a declared double trace.** For m_X ≲ 0.7 w there is no vacuum at w without one
     at Λ/w = 10–12, in the all-negative octant (here) or in the full dark-matter cone (referee A's search). The light
     mode's log drives the radial curvature negative.
   - **A heavier one does not.** For m_X ≈ w–1.4 w, with λ_A or λ_B positive, γ = 0 vacua exist. They are windows
     0.25–5 % wide, checked as the global minimum over all H by referee A; two re-checked here.
   - A declared double trace opens narrow windows for the light state, with the norm portal near zero:
     - γ = b/2: one or two grid points, for one pattern;
     - γ = b: s ∈ [2.25, 3.30], for two patterns;
     - γ = 2b: up to 4.15.
   - There the one-loop expansion parameter λ²I/16π² is 0.3–1, and about 1 in the γ = 0 corner. The result is not
     under perturbative control, and where a double trace is needed it is declared: the spectral action has none [R].
   - **The dark matter must not condense.** At the light-state windows it turns tachyonic 0.5–0.8 % above w. Tree-level
     boundedness then needs an S self-quartic λ_S ≥ E_X²/(4(b+γ)) ≈ 2–7, which is strongly coupled; at the γ = 0
     points it is 0.4–5.2. Without it the stabiliser breaks.
   - Under a momentum cutoff the gauge Λ² term would tilt η toward E by about 2–3 b at these Λ/w. The η margins at the
     first winning points are 0.8–4.9 b, so one pattern would fail there (§3.5).
6. **The other classes (DJ5–DJ9).**
   - A tree-exchange mediator cannot be the dark matter (tadpole).
   - Hidden gauge groups are blind, relocate the bit, or fall in the record's rows 4 and 11 and the H10 lemma.
   - Confining dark sectors have accidental stability but no vacuum role.
     - Under SPEC's group statement of strict K2 (l.101) their constituents are Pati–Salam-charged.
     - For Pati–Salam-neutral constituents confined by a continuous hidden group, SPEC files the case under K2′, and
       its 9 Nov state-form argument is made for a ℤ₂ only (§3.8).
   - The QCD axion merges θ̄ with dark matter but adds at least as many items, and is generic. The literature's
     Pati–Salam axion sits at the record's one-step scale; asked to align the vacuum, it relocates the bit.
   - A keV ν_R needs T0 dropped and f₁ ≈ 10⁻²⁰–10⁻¹⁹.
7. **Production (DJ10, [L]).** Take the record's reheating temperatures (T_RH ≥ 5×10⁸ GeV) and a CMB-normalised
   large-field or plateau inflaton that reheats directly.
   - Gravitational production alone then overcloses for any absolutely stable conformally coupled scalar or fermion
     between a few ×10¹⁰ GeV and about 2 m_φ, and for any light minimally coupled scalar. Lighter conformal scalars and
     fermions are underproduced (Ωh² ∝ m², Kolb–Long Eq. 84).
   - A relic at the inert decuplet's natural mass then works only in an exponentially tuned window, m_X ≈ 4–9 H_e and
     2.2–3.6 m_φ. That window is 3.3–6×10¹³ GeV for T-model or chaotic inflation. In Starobinsky inflation a relic at
     3–5×10¹³ GeV overcloses.
   - It points to r ~ 5×10⁻⁴–1.5×10⁻²: a data hook, generic, and tied to a declared inflation sector the record does
     not have. The γ = 0 corner's m_X ≈ w ≈ 1.0–1.2×10¹⁴ GeV sits at the upper edge of the Starobinsky window.
   - GL-NT's own history is not of this kind. Its inflaton has m_φ ≈ 10¹¹ GeV and small field, and a relic at
     3–5×10¹³ GeV is not made gravitationally there.
   - Pre-inflationary axion dark matter at f_a ~ m_R needs r ≲ 10⁻¹³ instead.
8. **Count (R5, [A]).**
   - The best case is the inert decuplet in the spectral reading, granting the one loop.
   - In JP's units it removes at most two items: (i) and "dark matter". In the crux table's units, where dark matter
     is not an entry, it removes (i) only.
   - It adds at least five:
     - a stabiliser. In practice it is a gauged discrete symmetry, since at 3×10¹³ GeV it must hold through about
       dimension 10;
     - the inert content, with its parity image and their cross portals;
     - a portal region in the dark-matter cone;
     - a strongly coupled S self-quartic (λ_S ≳ 2–7 at tree level), without which the stabiliser breaks;
     - a mass scale (m_S², a declared scale set by non-condensation).

     A sixth is a declared double trace, which the γ = 0 corner with a heavier dark-matter state avoids. The abundance
     tuning adds one more; it also depends on the declared curvature coupling ξ_S.
   - Verdict: **RAISES-COUNT, net +3 to +5 in JP's units (+4 to +6 in the table's)**, and generic to every
     left–right-symmetric Pati–Salam model (S4).
     - +3 to +4 in the γ = 0 corner; +4 to +5 with a declared double trace.
     - One less if the S quartic's bound and the portal region are counted as one declared region.
9. **Circularity (S10, [A]).**
   - "The dark matter is neutral" presupposes an unbroken U(1)_em, that is D5 in form (d) of crux Theorem
     `mt:datum`.
   - Selecting D5 by asking for neutral dark matter is the circularity RS `rem:principles` names for the photon:
     "equivalent, but circular". The closed register has the same item as X113, and the anthropic case as X100.
   - It is also why the portal cone of item 1 is set only given D5.

What the scoping adds is listed in §6:
- a constraint on any outside theory's dark matter that is to supply all three window conditions by itself:
  - symmetric powers, with moment-map portals;
  - portal values in a cone;
  - strong portals;
  - a declared double trace, or a dark-matter state near w;
  - a strongly coupled S self-quartic;
- the record's falsifier extended to the left–right dark-matter literature. The SO(10) and Pati–Salam matter-parity
  catalogue was already in COS10 §4.1 and C_literature D1.
  - Every exactly stable candidate there is R-odd.
  - Composite dark matter from odd-quadrality constituents is the one literature class left, besides the record's own
    unasked H8 tower relic;
- a production constraint on stable heavy states, conditional on a declared large-field inflaton.

## 1. The question and the count rule

- **The question.** Can the dark-matter sector be a sector whose presence and couplings are forced by its own job
  (T3) and which also supplies a declared input, so that two declared items merge (R5 clause 1)? The record declares
  this sector (SPEC J9) and counts it as one item (JP §7: "The cosmological sectors count one each") [R]. The
  alternative is that it predicts something a generic left–right-symmetric Pati–Salam model does not (R5 clause 2).
- **Targets.**
  - The primary target is input (i), both signs: rank one over the spread, and D5 over E.
  - The secondary targets are every other entry of crux Table `led:tab:inputs`, premises B1–B3, the scale problem
    (ODB L4), the type-II problem (L2, GL-NR) and the other cosmological sectors.
- **The target for route (b)** [R: ODB §8.1, OS §1]:
  - T1: concave in a quantity that D5 maximises;
  - T2: beats the fermion trace b;
  - T3: present and coupled for a job of its own;
  - T4: strict K2 in its state form, K1–K4, and the kill conditions.
- **On T3.** OS l.80–81 defines T3 as "forced by something other than vacuum selection: a symmetry, consistency, UV
  completeness, or another of J1–J9". So dark matter (J9) is admitted by the definition. It was never instantiated:
  no record item uses dark matter as a sector's job [R, Q1].
- **The count rule (JP §7) [R].** One item per separate declaration: a reading, a discrete choice, a sign, a tuning, a
  declared scale or an idealisation. Continuous fits are counted apart. "A parameter fixed by observation is still an
  input" (ODB l.61–63, from the 1 Nov input-routes check, which is chat only).
- **Two sets of units [R].** Dark matter is not an entry of crux Table `led:tab:inputs` (it is J9), while JP's package
  count includes it as one item (R_record Q5). So a merge reads differently in the two:
  - in JP's units, dark matter plus (i) becomes one sector;
  - in the table's units, (i) leaves the table only if it is fixed, and nothing is added only if the sector's
    presence and couplings are all fixed by dark matter's job.

  The counts below give both.

## 2. What the record already has [R]

From `working/R_record.txt` (sub-agent R's search; quotes and line numbers there).

**The combination is not in the record and was never tested** (R_record Q1).
- T3 admits "another of J1–J9" (OS l.80–81; ODB l.325 paraphrases it), and J9 includes dark matter. No OS row, CP row
  or ODB item instantiates it.
- The closest items:
  - GL NOTE l.228–229 (6 Nov brainstorm, unrefereed): the strong sector that would supply B1 has stable bound states
    that "could be dark matter. That is model building, and their stability needs a symmetry the strict reading
    allows." The same note's l.231–232: "None of dark energy, the cosmological constant or dark matter attacks the open
    problems: the scale, B1, or the signs."
  - old-ideas audit `working/B_recent_record.txt` l.418–419 and item 9, l.587–593 (unrefereed): a strict-K2 check of a
    PQ carrier "would serve dark matter and strong CP together; the record names the need, never the check". Graded
    "Generic under S4".
  - The frontier survey's best candidate, a hidden confining sector with hyperquarks in the PS 16 (FS l.58–63,
    l.372–374).
    - As it stands it fails the survey's own R5 (Lemma FU: window, ordering and depth cannot all hold).
    - With χ₋ suppressed it fails R2 (no principle suppresses χ₋).
    - In both forms the input count rises (the survey's R6). The survey's R1–R6 are its brief's labels, not SPEC's.
    - The survey does not discuss the sector's stable states.
  - "One sector, two jobs" was tried for other jobs and failed:
    - one confining hidden sector for inflation and Λ_b ("closest to one sector", excluded or model building;
      `gl_mechanisms_2026-11-06/scope/SCOPING_GLI_GLO.txt` l.155);
    - the dilaton as the reheating field ("EXCLUDED by an estimate", QG-S l.34–36, unrefereed);
    - the scalon, the heavy D5 scalars or a PQ field as the reheating field (FAIL, or NO SUCH FIELD; RHF, refereed);
    - a boson multiplet doing double duty (refuted, CP row 7).

The related closures:

- **Cosmology as a selector: CLOSED.**
  - COS10 l.15–17: "No cosmological ingredient supplies the missing vacuum dynamics."
  - Trap 2, l.493–497: every cosmological effect on the internal fields is shape-blind.
  - OS row 14: CLOSED.
  - Closed register X92 lists dark matter "as vacuum dynamics" among the cosmological ingredients.
- **DMJ is outside X92.** X92 concerns cosmological effects acting on the condensate. DMJ asks about a particle sector
  with portals, whose existence dark matter would justify.
- **No dark matter in the content.**
  - Spin–PS gives R = +1 on every admissible field (COS10 l.37–41, §4.1).
  - TCS l.118: "the only exact Z2 is (−1)^F, so no new particle is stable".
  - SPEC l.141: "No neutralino and no matter-parity dark matter; dark matter is a declared input". J9 l.373: "dark
    matter is declared, with no R-odd candidate under K2".
  - COS10 §4.3 lists the dead candidates: spectral-action gravitational DM, mimetic dust, PS monopoles, Z₂ strings, the
    "inert O(6,4) minimal-rep tower" (coloured above level 0) and a Majoron.
- **What dark matter can still be: declared and PS-generic** (COS10 §4.2):
  - an axion with a second high-scale PQ-charged field, with axion DM at the PS scale forcing r ≲ 10⁻¹² ("from memory",
    COS10 l.544–545). The second-field statement is TR's (`topology_2026-09-25/TOPOLOGY_AND_BEYOND.md` l.352–353,
    l.400–401). COS10 l.350 and TCS l.113 attribute it to DIP B5, which says only that θ̄ is declared (DIP l.1360);
  - a keV N₁, which requires dropping T0;
  - primordial black holes, which need a declared inflaton with features;
  - a hidden sector whose fermions carry odd SU(4) quadrality ("a truly hidden sector can only be bosonic",
    old-ideas `C_literature.txt` l.391–392, unrefereed).
- The old-ideas literature survey adds (unrefereed): "strict K2 also kills minimal-DM-type accidental stability", and
  particle dark matter under strict K2 is "a declared input (axion with a second PQ field, keV N1 without texture T0,
  or a scalar with a declared Z2)" (C_literature l.57–63, s.4.5). A stabiliser-odd scalar as dark matter is thus
  already a recorded option. Its use as a route-(b) sector is not.
- The record also names door H8's fermion towers as a possible relic. It was never asked, and is graded generic under
  S4 with Landau-pole costs (old-ideas `B_recent_record.txt` l.411–415, l.615; unrefereed).
- The record's only computation of a gravitationally produced relic is the monolith's superheavy ρ₃ dark matter. It is
  dead (TCS l.72, l.81–84; K2 kill audit D1).
- **The falsifier.** COS10 l.343–344: "An observed superpartner, or a stable R-odd relic, would falsify the G_F form,
  though not PS." Under K2′ the falsifiers are lost (PA l.30–32, row 13).
- **Matter-parity dark matter does not reopen** even with the order parameter X: it needs a further declared Z₂
  (cone/K2 B l.317–321, SYNTHESIS l.98–99, correcting PA row 12).
- **Hidden sectors and portals.**
  - OS row 10 (a hidden unitary sector through a PS-adjoint portal): MODEL BUILDING, because "the portal is declared".
  - Row 11 (a second connection): OPEN-GENERIC.
  - Row 4 (larger groups on the condensate): CLOSED or relocates.
  - Row 17 (a strong sector binding the decuplet): MODEL BUILDING.
  - Relocation (ODB §8.2): "Aligning fields relocate the input; they do not remove it." ODB says this is "an inference
    from the cases, not a theorem" (l.343).
- **The bidoublet** is the record's one principled first-moment boson with a job (electroweak breaking). Its sign holds
  for every positive regulator, but it is 1–7 % of b (crux Prop. `sign:bidoublet`, OS row 18). A loop of an operator
  affine in the data is concave for positive regulators, and in MS-bar below the matching scale (OS referee [21], BT).
  - BT (`bidoublet_tilt_2026-10/NOTE.md` l.82–89, refereed) maps the bidoublet's loop onto the window coefficients:
    δc₃ = L/16π² and δγ = −L/128π².
  - The record has one more such one-loop map, for the majorant modulus p = (6,2,2). It gives c₁₃ only, so η_eff < 0
    and there is no window (`boson_channel_tests_2026-10-31/fibre_modes/REPORT.txt` l.36–45, unrefereed).
  - The boson-channel screen states the class (`boson_channel_tests_2026-10-31/CHANNEL_SCREEN.txt` C1–C6,
    unrefereed): a boson whose quadratic operator depends on H through first moments of G, held to the window, health,
    depth and input conditions.
  - The anti-selection audit, as corrected by its DISPOSITIONS M1 (which withdraws the REPORT's "exceptions lemma"),
    finds every right-signed case boson-signed: concave in a quantity that D5 maximises.
    - First-moment u(8)-channel couplings give both the Li sign and η.
    - The vector second-moment trace gives the Li sign but the wrong η.
    - The REPORT adds that the sign is principled, while the boson's "PRESENCE ... and MAGNITUDE are not" (REPORT
      l.181–182).
  - DJ1 below says what dark matter can add to that: neither presence nor magnitude for a particular sector, only a
    cone of portal values, given D5.
- **B1 cannot come from a sector coupled through the norm.** Such a sector, with a positive measure, induces a square of
  the wrong sign (B1 scoping 3.0, a theorem, unrefereed; ODB §4). "The spectral action has no double trace." Under
  strict K2 "a PS-neutral hidden sector is bosonic, and the theorem closes it" (B1S l.237–238).
- **Early-universe selection.** The bit is realised at the PS breaking, before the end of inflation, so its relics are
  those of the declared vacuum; the "distinct relic" sub-question is CLOSED, argued (EU I3).
- **No light gauge singlet with unsuppressed dimension-five couplings.** The benchmark's content has only even-dimension
  operators, and a gauge singlet brings S × (dimension four)/M̄ terms (QGEFT l.196–207, l.344–348, refereed).

## 3. The screen

### 3.1 DJ1: what dark matter's job fixes [A]

Take a dark sector S with stabiliser Z, odd states split by portals P = (λ₀, λ_A, λ_B, λ_AB), and bare mass m_S². The
record's history has PS broken before the end of inflation (SPEC J9 l.375) and T_RH < m_R (TCS l.107; DIP B9).

Dark matter's job does not single out S. An axion or a scalar with a declared Z₂ does the same job (C_literature
l.62–63). So S's presence and its stabiliser are a choice among dark-matter sectors, and they are declared. Given S,
the job constrains four things:

- (a) **which odd state is lightest.** M(D5) is linear in P (§3.4), so this is set by the direction of P: a cone of
  linear inequalities, not a sign pattern;
- (b) **that this state is colourless and neutral.** The same applies;
- (c) **its stability.** That is Z;
- (d) **its abundance.** The history allows only non-thermal production (§3.11). The abundance is then a function of:
  - the lightest odd mass m_X;
  - the declared inflation sector (H_e, m_φ, T_RH);
  - through cascades, the masses of the heavier odd states that are produced.

Rescale P → sP, with m_S² shifted to keep m_X fixed. Then (a)–(c) and m_X are unchanged at tree level. Three things
move:
- **The heavier odd masses.** At the points of §3.5 the next odd level sits 0.35–1.0 s w² above the lightest (by the
  weight formula of §3.4; `working/hand_checks_log.txt`). So the heavier states lie at about w ≈ 1.2×10¹⁴ GeV or more,
  far above 2 m_φ ≈ 3×10¹³ GeV, where gravitational production is exponentially suppressed [L1].
- **The dark matter's coupling to the bath through the condensate's radial mode.** The radial mode h has the trilinear
  2wE_k h|S_k|², proportional to s, and couples to the bidoublet through the declared condensate–bidoublet quartic α.
  Integrating h out gives an induced dark-matter–Higgs portal of about −4E_X α w²/m_h², proportional to s [referee A].
- **At the window couplings, the one-loop odd spectrum.** Portal loops shift it by terms of order s².

Each enters Ω only together with other declared or fitted numbers (α, T_RH, the inflaton, the radial amplitude), and a
parameter fixed by observation is still an input. The vacuum depends on s at leading order (§3.5).

So dark matter's job leaves the portal scale free. T3 holds at most for the cone of portal directions, and only given
D5: (a) and (b) are evaluated at D5, and neutrality presupposes form (d) of `mt:datum` (S10). It never holds for the
sector's presence, its stabiliser or the size that carries the vacuum.

Two exits could tie the abundance to the portal sizes:
- **A thermal history above m_R**, in which portal-mediated annihilation could fix sizes. The monopoles exclude it [R].
- **A production channel through the condensate's own modes.**
  - RHF (refereed) has the scalon oscillating after inflation, with an energy share of at most about 10⁻⁹ at C1 and
    prompt decay, mostly to doublet pairs and N₃N₃. It cannot dominate [R].
  - That does not close a dark-matter channel: the relic needs only about 10⁻¹⁸ of the energy at the end of inflation
    [referee B's arithmetic].
  - If 2m_X lies below the radial mode's mass, decays of the displaced radial mode into odd pairs depend on the portal
    combination at the dark-matter weight and on a declared amplitude. They can overproduce, or else they bound
    m_X > m_r/2.
  - Either way they fix at most one combination of the portals with history data. The window needs three sizes and γ.
    Not computed.

### 3.2 DJ2: dark sectors without Pati–Salam charge [C] + [A]

- **Schur counts** [C, P1]. The Pati–Salam-invariant Hermitian forms are:
  - on Sym²(C⁸): dimension 2, namely ‖P₁₀H‖² and ‖P₆H‖²;
  - on the decuplet (10,1,3): dimension 1, the norm.

  U(8) leaves only the norm. A renormalisable Hermitian portal from a PS-neutral sector is a scalar times one of these
  forms. The one holomorphic invariant, ε(P₆H, P₆H), vanishes on rank one (the Plücker relation for the minors of a
  4×2 matrix). So it cannot tell D5 from E, though on the linear field it does see the rank [referee A].
- **On the decuplet carrier** (premise B2, the gauge-loop line) it sees the norm only: blind to both signs at fixed
  norm. Its exchange adds only to d(tr G)², which enters only the boundedness condition (iv), and with the wrong sign
  (B1 scoping theorem) [R].
- **On the linear field** a portal to ‖P₆H‖² is a sextet mass of declared sign.
  - On the rank-one orbit, where ‖P₆H‖² = δ, exchange through it gives −δ², which favours E. Exchange through
    ‖P₁₀H‖² = 1 − δ favours D5. Neither sees the rank, since 1₈ lies wholly in the decuplet.
  - The orientation becomes the declared ratio of two portals: relocation [A].
- **Higher-dimension couplings to the shape quartics** are suppressed by (w/M_D)^k. With M_D ~ w they are a strong
  sector at m_R with declared couplings, which is model building (OS row 17) [R].
- **Verdict:** BLIND (decuplet) or MODEL-BUILDING (linear field).
- **What the record has.** The record's entries for Pati–Salam-neutral sectors are:
  - B1S 3.2: CLOSED under strict K2, MODEL-BUILDING under K2′;
  - C_literature D3.

  OS row 10 is the adjoint-portal case, class DJ7 here.

### 3.3 DJ3: inert multiplets are exchange windows [C]

For the inert decuplet S = (10,1,3), odd under Z, take the moment-map portal: S†S coupled to the components of
G = HH† through ρ(T_a) and ρ(R_i).
- It spans 4 of the 9 Pati–Salam-invariant Hermitian structures S†S(HH†) on the decuplet carrier, and 4 of 13 on the
  linear field.
- A ℤ₂ stabiliser also allows 5 (7) holomorphic S S H* H* structures, not considered here.
- The counts are referee A's, by characters. The main session reproduces them by the multiplicity count
  Σ_R m_R(S⊗S̄) m_R(H⊗H̄):
  - on the decuplet carrier, (1+15+84)⊗(1+3+5) gives 9 irreducibles, each once;
  - on the linear field, (1,1) and (15,1) occur twice in H⊗H̄ and (15,3) three times, which gives 13.

The portal is
M(H) = λ₀ tr G + λ_A Σ_a tr(G T_a) ρ(T_a) + λ_B Σ_i tr(G R_i) ρ(R_i) + λ_AB Σ_{a,i} tr(G T_a R_i) ρ(T_a)ρ(R_i),
and on random H the identity
tr_S M² = 30λ₀²(tr G)² + 9λ_A²|G₍₁₅,₁₎|² + 40λ_B²|G₍₁,₃₎|² + 1.5λ_AB²|G₍₁₅,₃₎|²
holds to 10⁻¹⁵ (P3), with the crux's Hilbert–Schmidt channel norms (P2 reproduces the crux identity for
Q(ρ) − Q(D5) on E, the S-invertible decuplet and the rank-two colour point to 10⁻⁶ or better).

So the small-field (second-order) one-loop term, −(2L/64π²) tr_S M², is a W(G) of Theorem `dat:thm:window`, with
c₁ = 9Kλ_A², c₃ = 40Kλ_B², c₁₃ = 1.5Kλ_AB², d = 30Kλ₀² and K = L/32π².
- Here L = ln(Λ²/m_S²) > 0, for m_S below the MS-bar scale μ = Λ at which the spectral boundary condition is imposed.
- At the windows the lightest mode has |E_X| ≈ m_S² (ratio 0.98–0.99), so the series fails for it. The third order is
  not sign-definite. Only the exact potential of §3.5 is used there [referee A].

Consequences:

- **Signs come by squares.** But η_eff = c₁ + c₃/2 − 3c₁₃/2 can still turn negative if the mixed portal dominates.
- **Corollary `dat:cor:window` applies.** At γ = 0 all three channels are needed. In the overall coupling scale
  λ_max/λ_min ≤ 8/7, so the window is at most 1/7 wide. A declared double trace widens it.
- This is the bidoublet's mechanism (Prop. `sign:bidoublet`) with free couplings. So the sign is principled and the
  size is declared.
- **The class is the record's boson channel** (`boson_channel_tests_2026-10-31/CHANNEL_SCREEN.txt` C1–C3, unrefereed).
  It has two computed instances [R]:
  - BT l.82–89 (refereed): a (1,1,3) current δc₃ = L/16π² and a negative double trace δγ = −L/128π², from the
    bidoublet;
  - the fibre-modes report (l.36–45, unrefereed): the majorant modulus (6,2,2), with Tr_p(δM²)² = 768|G₁|² +
    256|G₍₁₅,₁,₃₎|² by the same Schur argument. That gives c₁₃ only, so no window.

  The decuplet identity above, for the moment-map portals of an inert multiplet, is new. The mechanism and the mapping
  are not. (R_record's "items not found" missed both instances.)
- The other Pati–Salam-invariant structures put tr_S M² outside W(G), in the class of crux Rem. `dat:rem:window`
  ("couplings to other invariant bilinears of H").

### 3.4 DJ4: which multiplets can hold the dark matter [C]

At D5 (w = 1) M is diagonal on weights. Its eigenvalues are
E(b, t) = λ₀ − (3/8)λ_A b + (1/2)λ_B t − (3/16)λ_AB b t,
with b = B − L and t = T_3R of the component, to 10⁻¹⁶ (P4). For the moment-map portal the splitting is linear in
B − L and T_3R, so the lightest odd state has an extreme weight.

The dark-matter condition is an open cone, not a sign pattern [C; referee A; main check]. For (10,1,3) the (ℓℓ,
T_3R = +1) state is the unique lightest iff
- 4λ_B + 3λ_AB < 0,
- 2λ_A + λ_AB < 0,
- 4λ_A + 4λ_B + 3λ_AB < 0,
- λ_A + 2λ_B + λ_AB < 0,
- 8λ_A + 4λ_B + 3λ_AB < 0,
- 4λ_A + 4λ_B + λ_AB < 0.

λ₀ drops out. The inequalities agree with the direct test on 20000 random triples (`working/main_check_refA_log.txt`).
With log-uniform magnitudes, the fractions in the cone are:
- (−,−,−): 100 %;
- (−,−,+): 40 %; (−,+,−): 42 %; (+,−,−): 38 %; (+,+,−): 15 %;
- the other three patterns: 0.

An example with λ_A, λ_B > 0 is (+0.2, +0.2, −2), with levels −0.5 (ℓℓ, t = +1), −0.4 and −0.1. P4's "always-OK"
column required a pattern to work at all magnitudes; its "partly-OK" counts were these cone patterns.

| multiplet (even quadrality) | shape channels it carries | a colourless, neutral lightest state? (moment-map portal) |
|---|---|---|
| (10,1,3), (35,1,5) | c₁, c₃, c₁₃ | yes, on an open cone (inequalities above for (10,1,3)); all-negative portals always qualify, four other sign patterns on part of their range |
| (10,2,2) | c₁, c₃, c₁₃ | yes, on a cone of the same kind; the block is a Y = −1/2 doublet, so electroweak splitting decides |
| (10,3,1) | c₁ only | yes, iff λ_A < 0 (an SU(2)_L triplet with Y = −1; electroweak splitting decides) |
| (1,2,2), (1,3,3) | c₃ only | yes, for either sign; c₃ alone fails condition (iii) of the window theorem |
| (1,1,3), (1,1,5) | c₃ | no: the neutral member is never lightest when λ_B ≠ 0 |
| (6,·,·), (15,·,·), (20′,1,1), (10,1,1), (35,1,3) | various | no: the extreme weights are coloured or charged |

**Beyond the moment-map portal** [referee A; checked in `working/main_check_refA_log.txt`]:
- An inert (15,1,1) with the d-type G-channel portal λ_d Σ_a tr(G T_a){T_a, S}, at λ_d = −1, has levels −0.5 (×1, the
  colour-singlet B − L direction, a Standard Model singlet), −0.25 (×6, leptoquarks) and +0.25 (×8, the octet). Its
  tr_S M² = 3λ_d²|G₁₅|² lies in the window class, with c₁ only.
- A (1,1,3) with a (1,5) portal, the quadrupole of the condensate's weak state, has masses ∝ (3T₃² − 2). Its neutral
  member is lightest for one sign.

So the adjoint and the SU(2)_R-only rows say "no" only for the moment-map portal.

- **Why [A], for the moment-map portal.**
  - Among even-quadrality SU(4) representations, only the symmetric powers Sym^{2m}(4) have a colour-singlet extreme in
    B − L (the ℓ^{2m} state). Referee A confirms this by highest weights: the extreme SU(3) component of (a₁,a₂,a₃)
    has labels (a₂,a₃).
  - Electric neutrality then needs T_3R = m at that extreme.
- **The minimal case is the inert decuplet.** Its dark matter is the (ℓℓ, T_3R = +1) member: the stabiliser-odd twin
  of the ν_Rν_R condensate, a Standard Model singlet with B − L = −2, and its only colourless neutral component. For the
  others the dark matter is:
  - for (10,2,2), an ℓℓ state with T_3L = T_3R = 1/2;
  - for (35,1,5), an ℓ⁴ state;
  - for (10,3,1), a Δ_L-like state.
- **The record's dead "inert O(6,4) minimal-rep tower"** (COS10 §4.3) fails on colour too: its heavy rungs are coloured
  above level 0.
- **No precedent in the literature.** No paper was found with a superheavy inert scalar in a left–right or Pati–Salam
  model [L9]. The left–right inert candidates in the literature (inert doublets, the 7-plet) are at or below the TeV
  scale, and are R-odd or stable only at dimension four.
- **The stabiliser's quality** [referee B's arithmetic; A].
  - For m_X ≈ 3–6×10¹³ GeV the stabiliser must be exact through about dimension 10. Planck-suppressed lifetimes at that
    mass are about 10⁻¹⁷ s at dimension 6, 10³ s at dimension 8 and 5×10²² s at dimension 10.
  - The decuplet carries Δ_R's charges, so the benchmark's even-dimension rule extends to it (QGEFT l.193–206).
  - In practice the stabiliser is a gauged discrete symmetry. That is a more specific declaration than "a stabiliser",
    and strict K2's state form allows it.

### 3.5 Size (T2) [C]

- **Setting.** The exact one-loop Coleman–Weinberg potential of the inert decuplet, against the spectral b tr G²
  (b = 0.4365), at Λ/w = 10 and 12.
  - The reading is the mass-independent one, the spectral action as an MS-bar boundary condition at μ = Λ. This is the
    crux's standard use (Rem. `sign:loops`).
  - Λ/w = 10–12 is the crux's unification point: Λ = 1.2×10¹⁵ GeV (crux l.3073–3074) and w ≈ 1.0–1.2×10¹⁴ GeV from
    M_WR = g_R w/√2 (l.3249).
  - The record's other reference point, Test M's scales, gives Λ/w = 6.6 (w = M_N) or 22 (w = m_R)
    (`rankone_orientation_2026-10/NOTE.md` l.137–139). T2's thresholds move with ln(Λ²/m_S²).
- **The comparison.** The test configurations (D5, E, S8, the S-invertible decuplet, the rank-two colour point) at
  fixed tr G. At each first winning point of P5, 300 random H are also checked; none beats D5.
- **DM signs.** All portals negative: one octant of the dark-matter cone of §3.4 (the referee search below covers the
  rest). m_S² is set so that the lightest odd state at D5 has mass² 0.05 or 0.5 w² (it must not condense). P6 and
  `l0_scan` use 0.05 only.
- **Cross portals.** T2's numbers are for zero cross portals to the parity image.

Results (P5, P6, `l0_scan`):

- **Fixed norm (P5).** D5 beats every rival once the portal scale reaches s = 2.25–2.90 (pattern- and Λ-dependent).
  - Example: (|λ_A|, |λ_B|, |λ_AB|) = (2.35, 1.18, 4.7) or (2.75, 2.75, 2.75).
  - m_S² is then 3–5 w², forced by non-condensation. The margins over the rank-two colour point are thin (+0.002 to
    +0.02 in units of w⁴).
- **Radial direction (P6).**
  - The S loop's curvature along D5 is negative, since boson loops below the cutoff lower the effective quartic.
  - With γ = 0 the window in s is empty for all three patterns at both Λ/w, at DM floor 0.05 (the only floor scanned
    in P6 and `l0_scan`). With γ = b/2 it holds one or two grid points (one pattern).
  - With γ = b it is s ∈ [2.25, 2.75] or [2.75, 3.30] (two patterns; the uniform pattern needs γ = 2b, [2.60, 3.20]).
- **The norm portal (`l0_scan`).**
  - At γ = 0 the window is empty for every λ₀ in [−2, 2].
  - At γ = b it exists only for λ₀ ∈ [−0.5, 0] (pattern (1, 0.5, 2)), and is empty for the uniform pattern.
- **Control.** At s = 2.75 the one-loop expansion parameter λ²I/16π² is 0.43 (colour), 0.96 (weak) and 0.29 (mixed).
  The window lies where one loop is not trustworthy.
- **Sign.** The exact potential is not even in the portals. With all portals positive (not DM-compatible) the windows
  are of the same kind, and the uniform pattern stays empty at γ = b.

**Referee A's searches beyond the octant** [C, referee A; X1 and X2 re-checked in `working/main_check_refA_log.txt`]:
- **The floor controls the radial term.** The dark-matter mode contributes −(1/16π²)E_X² ln(Λ²/(floor·w²)) to the
  radial curvature: −0.81 at floor 0.05 and −0.43 at floor 2, against 2b = 0.873. So the γ = 0 result above is a
  statement about a light dark-matter state.
- **The full cone has γ = 0 vacua** under an extended criterion: eleven rival shapes, every rival's ray at any norm,
  and the D5 ray up to the S-condensation edge. Each point was verified by minimising V over all H at any norm.
  - X1: Λ/w = 10, m_X = w; λ = (0.017, −2.280, +1.201, −5.086); m_S² = 4.00 w²; window 0.25 % wide.
  - X2: Λ/w = 10, m_X = 1.41 w; λ = (−0.006, +2.356, −1.223, −5.199); m_S² = 2.80 w²; window 4.9 % wide.
  - S3: Λ/w = 12, m_X = w; window 0.65 % wide.

  All have mixed-channel λ²I/16π² ≈ 0.9–1.0.
- **Re-check here.** At X1 and X2 the radial curvature is positive (+0.026, +0.076). D5 beats E, S8, the
  S-invertible decuplet, the rank-two colour point and (1₄⊗uu^T)/2 at fixed norm, the X1 margins being thin (+0.002).
  None of 3000 random H beats it. The D5 ray has its minimum at u ≈ 1 up to the S-condensation edge.
- **Light dark matter.** No γ = 0 vacuum was found for m_X ≤ 0.7 w at Λ/w = 10–12 anywhere in the cone.
- **Larger Λ/w.** Near Test M's Λ/w = 22 (at 20), γ = 0 windows under the note's criterion plus the D5-ray condition
  appear from floor 0.2. These are not globally verified.
- **Global checks of this note's windows.** At five points (all-negative octant, γ > 0), fixed-norm global
  optimisation over all H confirms D5, and variable-norm global minimisation confirms four of them.
- **Outside that octant the four-rival test passes false vacua.** In some cases V is lower near the S edge; in others
  the S-invertible and rank-two-colour rays are deeper at u ≈ 3.5; and (1₄⊗uu^T)/2, which is not among the rivals, beats
  D5 at one cone point.

**Condensation of the dark matter** [C; referee A; checked].
- With m_S² fixed by the floor, the lightest odd mode turns tachyonic at u_max = 1 + floor/|E_X|. At the windows above
  that is 0.5–0.8 % above w in the field.
- Beyond it S ≠ 0, the stabiliser breaks and the dark matter decays.
- At the windows' upper ends V is already lower at that edge than at u = 1.
- Tree-level boundedness in the plane of H along D5 and S along the dark-matter state needs λ_S ≥ E_X²/(4(b+γ)):
  - 2.9–6.6 at the windows above;
  - 5.2 (X1) and 0.4 (X2) at the γ = 0 points;
  - more with the one-loop curvature.

  For a 30-component complex scalar these sit near perturbative unitarity. It is one more strongly coupled declared
  coupling.

So T2 is reached, if at all, at strong coupling in every case:
- for a light dark-matter state, with a declared double trace of b/2 to 2b and a portal region of relative width about
  2–40 % (wider for larger γ);
- for a dark-matter state at w–1.4 w, without one, in windows of 0.25–5 %;
- and in both, with a strongly coupled S self-quartic.

**The reading** [A, from the record's numbers].
- Under a positive momentum cutoff the gauge Λ² term tilts η toward E (crux Rem. `sign:loops`): by 0.95 b at Λ/w = 6.6
  and by 10.6 b at Λ/w = 22. That is (Λ/w)² scaling, which reproduces both points to 1 %.
- At Λ/w = 10–12 the tilt is about 2.2–3.1 b.
- The η margins at P5's first winning points, η_eff = 4[V(E) − V(D5)]/w⁴ in the crux's convention, are 4.85–4.89 b
  (uniform), 0.80–0.81 b (1, 0.5, 2) and 4.09–4.11 b (1, 0.7, 0).
- So pattern (1, 0.5, 2) would not survive the cutoff reading, and the others would at fixed norm.
- The radial condition in that reading is not computed. The frontier survey asks η_eff > 0.86 b for robustness (its
  §6 S3).

**Not tested.**
- The boson-channel screen's C4 (health) and C5 (depth with a light top doublet; CHANNEL_SCREEN.txt, after SU16's
  uniform-class result). T2 here is at φ = 0, with no light doublet.
- Exact parity requires the (10̄,3,1) image. Its cross portals through the colour channel add to c₁ and could make an
  image state the lightest. They are not analysed.

**The gauge-loop reading** [A, not computed with the GL engine]:
- There B1 supplies the double trace and the gauge loops already supply the direction (ODB L6), so the inert decuplet
  is redundant.
- Under B1 its portals start shape-blind, and its shape portals come only from gauge loops (small).
- It adds bosons coupled to the condensate. In a one-coupling caricature of the flow from the λ_N pole,
  dλ/dt = (aλ² + B)/16π², the hierarchy is ln(Λ_b/μ_GW) = 8π³/√(aB), and every added scalar or vector raises B.
- That shortens Λ_b/M_WR, which is already at its maximum of 29–34. Type II needs 350–740 (ODB §8.5). Wrong
  direction.
- Under classical scale invariance (B3; ODB L3) the declared mass m_S² = 3–5 w² that non-condensation needs is not
  available. A declared mass of that kind "destabilises D5 through any norm-type portal" (L3). That strengthens the
  verdict.

### 3.6 DJ5: a tree-exchange mediator cannot be the dark matter [A]

The window theorem's mediators couple linearly to G₍₁₅,₁₎, G₍₁,₃₎ or G₍₁₅,₃₎. At D5 these are nonzero along the broken
Cartan direction, a Standard Model singlet (P2: |G₁₅|² = 0.375, |G₃|² = 0.125, |G₁₅₃|² = 0.375). The mediator's
singlet component therefore has a tadpole: it acquires a vev and mixes with the condensate's modes. A linear coupling
also forbids any Z under which the mediator is odd. It decays.

### 3.7 DJ6: hidden gauge structure [A] + [R]

A hidden group G_h whose vectors get mass from the condensate needs H to carry G_h charge. There are four cases:

- **(a) G_h commutes with PS and the 16 is G_h-neutral.** Then the Majorana Yukawa forces H to be G_h-neutral: no
  vector mass from H. This is class DJ2.
- **(b) The 16 carries G_h charge.**
  - Through more than so(6,4) + gl(1), the H10 lemma makes G_h blind to η (ODB §8.4) [R].
  - Through a phase (gl(1)) the vector mass is q²‖H‖², the norm. Blind.
- **(c) The Majorana mass comes from an operator with several G_h-charged fields.** D5 then becomes their orientation:
  relocation (ODB §8.2) [R].
- **(d) G_h does not commute with PS.** That enlarges the group acting on the condensate: OS row 4 (closed or
  relocates) or row 11 (OPEN-GENERIC, declared portal) [R].

A stable hidden vector can be dark matter in case (a), where it is blind. It can also be dark matter in case (c), with a
declared remnant or custodial symmetry, where the bit is relocated (referee A).

### 3.8 DJ7: confining dark sectors [R] + [A] + [L]

- **Constituents.** Under SPEC's group statement of strict K2 ("The symmetry group of the whole theory is G_F", l.101)
  a dark fermion has odd quadrality. So dark-quark constituents sit in 4-type Pati–Salam representations and carry
  colour (COS10 l.359) [R]. With such hyperquarks every meson and baryon obeys (−1)^{2s}c = +1 for any N_h (FS
  l.372–374) [R].
- **An open point.**
  - SPEC files Pati–Salam-neutral fermions confined by a hidden group under K2′, recorded and not adopted (l.178:
    "(−1)^F = c·h, with h central in the rest of the gauge group (hidden, horizontal or Kaluza–Klein)").
  - The 9 Nov text says the exclusion "holds when h is flat or deconfined" (l.184), and argues its exception for a ℤ₂
    only, through Fradkin–Shenker (l.185–187) [R].
  - The literal state form (l.101–102: "every state, at every mass, obeys (−1)^{2s}·c = +1") would admit a confining
    continuous h whose states all obey the rule, for example an even-N_h group whose baryons are bosons. The argument
    for it is missing. B1S 3.2 and C_literature D3 predate the decision.
  - That is the author's call. If such sectors are admitted they are Pati–Salam-neutral, and they fall under DJ2
    (blind).
- **Stability** [L5].
  - A dark baryon is accidentally stable through techni-baryon number, with no declared stabiliser: Antipin, Redi,
    Strumia and Vigiani, arXiv:1503.08749 (JHEP 07 (2015) 039). The superheavy version, made during reheating with
    T_RH below its mass, is GUTzilla dark matter at 10⁸–10¹² GeV: Harigaya, Lin and Lou, arXiv:1606.00923 (JHEP 09
    (2016) 014).
  - The literature requires coloured techni-hadrons to decay, and the lightest techni-baryon to be colourless and
    neutral. Y = 0 is required at ARSV's TeV-scale masses. GUTzilla's superheavy dark matter is the neutral member of a
    Y = 1/2 doublet.
  - With constituents in 4-type Pati–Salam representations, that baryon is built from the ν_R-like components. The
    same direction appears in DJ4.
  - An odd-quadrality fermion has 3(B − L) odd, so every bound state has R = +1 (sub-agent L's arithmetic). Composite
    dark matter of this kind is the one literature class that the strict global form does not remove [L5].
- **The (4,1,1) case.** A dark quark in the (4,1,1) has members of charge 1/6 and −1/2, so the lightest is a stable
  half-integer-charged state. The record already notes this, for the dilaton route (QG-S l.30–33, unrefereed) [R].
  Such a relic must be essentially absent [L8]:
  - bulk matter limits it to below 4.7×10⁻²² per nucleon: Halyo et al., hep-ex/9910064 (PRL 84 (2000) 2576);
  - a thermal fractionally charged relic is excluded: Langacker and Steigman, arXiv:1107.3131;
  - the galactic window that evades terrestrial limits ends near 2–5×10¹⁰ GeV for charges 1/6–1/2, below
    3×10¹³ GeV: Chuzhoy and Kolb, arXiv:0809.0436.

  So the state must be non-thermal and diluted.
- **No vacuum role.**
  - The coupling to the condensate is a declared Yukawa, whose fermion loops push toward the spread (crux
    `sec:sign`), or a Pati–Salam gauge interaction (small).
  - If the dark force binds the decuplet itself, this is the composite-decuplet route: GL-Z closed at one loop; X6
    (alignment of the wrong sign); X7 (if PS gauge forces decide the channel) [R].
- **The frontier survey's best candidate** is a sector of this kind: hyperquarks in the PS 16 with SU(16)_V flavour
  [R].
  - Its hyperbaryons would be accidentally stable, a dark-matter candidate the survey did not discuss.
  - Dark matter would not single the sector out (DJ1).
  - Nor would it supply the lever the survey found missing: no principle suppresses χ₋ (the survey's R2), and window,
    ordering and depth cannot all hold (its R5, Lemma FU). That is DJ1 in a concrete case [A].

Verdict: dark matter possible as model building; no vacuum role.

### 3.9 DJ8: the QCD axion [R] + [L] + [A]

- **The record** [R]:
  - DIP B5 (l.1360): θ̄ is declared (NOT-A-PREDICTION).
  - TR l.344–353 and l.400–401:
    - the Pati–Salam axion literature puts PQ charge on the Majorana multiplet, with f_a ~ m_R;
    - with only the ν_R condensate and two doublets "the physical axion is (0, v_d, v_u) whatever the PQ charges are",
      and the Z′ eats the condensate's phase;
    - so an invisible axion "needs one more high-scale field".
  - COS10 §4.2: axion dark matter at the PS scale forces r ≲ 10⁻¹², flagged "from memory". It checks out in order of
    magnitude [L7]. Planck 2013 (arXiv:1303.5082, Eq. 76) gives H_inf ≤ 0.87×10⁷ GeV (f_a/10¹¹ GeV)^0.408, so
    r < 2–4×10⁻¹³ at f_a ≈ 4.5×10¹³ GeV (sub-agent L's arithmetic). Any r LiteBIRD can see would exclude
    pre-inflationary misalignment axions as all of the dark matter.
  - Named but never run: "A strict-K2 PQ field for an invisible axion" (old-ideas `B_recent_record.txt` item 9,
    l.587–593). It would list the K2-admissible PQ carriers, N_DW and the B9 history, and is graded "a day" and
    "Generic under S4". The KSVZ remarks below are a first pass at it, argued only.
  - RHF: no PQ field in the content (charges Δ_R 0, Δ_L 2, Φ 1, Σ 1; PQ broken explicitly by quartics).
  - QGEFT l.242–243: "There is no PQ field and no axion ... So there is no axion-quality problem to have". An outside
    axion brings the quality problem back.
  - door_h22 NOTE l.255: axions are "admissible under strict K2, but absent from the content".
  - Crux: (vi) implies (iii). With three families the Yukawa structure breaks the bidoublet's phase at order one.
  - GL-HE and GL-JN: the benchmark's Higgs mass needs four explicit PQ-breaking quartics (four under the frozen count,
    two effective; RHF l.119–123).
- **DFSZ-type** [R]. An axion built on the bidoublet's phase is excluded in each of two settings, by different causes:
  - in the spectral model, by the three-family Yukawas (crux l.3391–3392);
  - in the gauge-loop benchmark, whose Yukawas preserve PQ (RHF l.115–116), by the explicit PQ-breaking quartics that
    its Higgs mass needs.
- **KSVZ-type** [A, model-building detail, with L6]. Under strict K2 the heavy PQ quarks sit in 4-type Pati–Salam
  multiplets.
  - A parity-even (4,1,1) brings a stable colourless Q = −1/2 member. Stable fractionally charged hadrons are allowed
    only at n/n_b ≲ 10⁻²⁰, so the quark must never be thermal: Di Luzio, Mescia and Nardi, arXiv:1610.07593 and
    1705.05370 [L6, L8].
  - The parity pair (4,2,1) + (4,1,2) has integer charges, but with equal PQ charges it has domain-wall number 4. In
    the post-inflationary case that is the domain-wall problem.
  - The PQ solution's quality is "extremely sensitive" to PQ-violating operators below dimension 10: Holman et al.,
    hep-ph/9203206; Kamionkowski and March-Russell, hep-th/9202003 [L6].
- **The Pati–Salam axion in the literature** [L6] + [R] + [A].
  - Di Luzio's Pati–Salam axion (arXiv:2005.00012, JHEP 07 (2020) 071) carries PQ on a complex (15,1,1) adjoint that
    breaks PS to LR, with f_a ≈ v_S/6.
  - The lowest PS scale it allows, 4.7×10¹³ GeV with M_PS = M_LR, is the record's one-step scale. That is the generic
    one-step matching of crux `decl:rem:scale`, not a coincidence.
  - The adjoint would be TR's second high-scale field. If it were also asked to align the condensate, it is the
    record's adjoint aligner (OS §3.1; ODB §8.2).
    - The bit then moves into the adjoint's orientation, which gauge loops set over 92 % of its tree-level box: a
      W1-type premise.
    - An adjoint fixes only the colour marginal, so a (1,1,3) is needed as well. The record's adjoint-plus-triplet
      test needed about eight windowed UV inputs (CC-H).
  - At M_PS = 4.7×10¹³ GeV its axion has m_a ≈ 3.4×10⁻⁷ eV, so f_a ≈ 1.7×10¹³ GeV. As the dark matter it needs
    r ≲ 10⁻¹³ (8×10⁻¹⁴ to 1.6×10⁻¹³ by Planck 2013 Eq. 76 or Di Luzio's form; referee B's arithmetic). The PQ
    symmetry is imposed by hand.
  - So it merges θ̄ and dark matter at the record's scale and relocates (i). It does not remove an input.
- **Count** [A].
  - Removes θ̄ and dark matter: 2.
  - Adds the PQ symmetry (with its quality problem), the PQ field with the heavy quarks, and f_a (fixed by Ω only
    together with an initial angle or a string network).
  - Net ≥ 0, and generic (DIP B5). Not route (b): the axion is blind to the Majorana condensate.

### 3.10 DJ9: a light right-handed neutrino [R]

- The vacuum condition holds for every nonzero Majorana coupling matrix F (crux `decl:sub:neutrinos`), so a keV N₁ is
  allowed by (i). But it needs f₁ ≈ 10⁻²⁰–10⁻¹⁹ for M_N₁ = 1–10 keV (M_N₁ = f₁w, w ≈ 1.2×10¹⁴ GeV; crux l.3248–3249):
  a declared hierarchy.
- It also needs a small Dirac coupling, which drops T0 (M_D = M_u). In T0 the light data fix M_N₁ ∈ [2.2×10³,
  5.9×10⁶] GeV (COS10 l.356–357).
- Its production would need a declared mechanism, since the W_R interactions are decoupled at T_RH < m_R.
- The CPT-symmetric universe's ν_R dark matter needs a Z₂ acting on one ν_R, which is not Pati–Salam-covariant
  (`time_direction_scoping_2026-10-12/NOTE.md` l.90–91; closed register X90) [R].
- Count rises; generic.

### 3.11 DJ10: production, and the inflation scale [L]

- **The condition.** Everything in this section assumes a CMB-normalised large-field or plateau inflaton that reheats
  directly, with the record's reheating temperatures (T_RH ≥ 5×10⁸ GeV). The record declares no such inflaton; GL-NT's
  history is different (below).
- **Gravitational production cannot be switched off.** It is unavoidable for any stable state [L1, Kolb–Long
  arXiv:2312.09042; Chung–Kolb–Long arXiv:1812.00211; Ema–Nakayama–Tang arXiv:1804.07471, 1903.10973;
  Kuzmin–Tkachev hep-ph/9809547; Chung–Kolb–Riotto hep-ph/9802238].
  - **Overclosure.** It overcloses for any absolutely stable conformally coupled scalar or fermion between a few
    ×10¹⁰ GeV and about 2 m_φ (or a few H_e), and for any light minimally coupled scalar.
    - At m = H_e the overproduction is 10⁴–10⁶. That is sub-agent L's estimate from Kolb–Long Eq. 83; my check at
      m = H_e = 10¹³ GeV and T_RH = 10⁹ GeV, with N = (m/H_e)/16π², gives 6×10⁴.
    - Lighter conformal scalars and fermions are underproduced: Ωh²/0.1 ≈ 7 (m/10¹¹ GeV)² (T_RH/10⁹ GeV), Kolb–Long
      Eq. 84, so 0.12 is reached at m ≈ 2–6×10¹⁰ GeV.
  - The observed abundance at m_X ~ 3–5×10¹³ GeV needs the heavy tail: m_X > m_φ, m_X ≈ 4–9 H_e and 2.2–3.6 m_φ, with
    exponential sensitivity (one unit of m_X/m_φ is a factor of about 535). These are sub-agent L's transfers of
    Kuzmin–Tkachev's m²φ² results; their fit and text differ by about 10², hence the range.
  - The window depends on the inflation model:
    - with m_φ ≈ 1.5–1.7×10¹³ GeV (T-model or chaotic normalisation) it falls at m_X ≈ 3.3–6×10¹³ GeV;
    - in Starobinsky inflation (m_φ ≈ 3×10¹³ GeV) it falls at 6.6×10¹³–1.1×10¹⁴ GeV, and a stable state at
      3–5×10¹³ GeV overcloses.
  - Conformally coupled scalars and fermions avoid the isocurvature bound (blue spectra). A minimally coupled scalar
    needs m ≳ 1.2–1.7 m_φ [L1].
  - **Thermal production during reheating** can reach masses up to about 2×10³ T_RH (Chung–Kolb–Riotto,
    hep-ph/9809453).
    - A state near 3×10¹³ GeV at T_RH ≈ 5×10⁹ GeV is only a factor of about 3 above that; at T_RH ≈ 5×10⁹ GeV,
      m_X/T_RH ≈ 6000.
    - For the inert decuplet's dark matter (B − L = −2, T_3R = +1) the bath couples through a declared Higgs portal
      and through Z′ and W_R exchange with fixed gauge couplings (the NETDM type, L9).
    - Through the radial mode the Higgs-portal channel also carries an induced coupling proportional to s (§3.1).
      That ties s to declared numbers; it does not fix it, so DJ1 stands. Not computed.
- **Mass of the inert decuplet's dark matter.**
  - It is a declared fraction of w: 0.22–0.7 w in §3.5's scans, and 0.22 w in the radial scans.
  - Heavier states change the γ = 0 result: at m_X ≈ w–1.4 w, γ = 0 vacua exist (§3.5).
  - A light one is a tuning of m_S² against the portal splitting.
  - The abundance also depends on the declared curvature coupling ξ_S, conformal or minimal (Kolb–Long Eq. 84;
    Ling–Long).
- **GL-NT's history is not of this kind.**
  - Its inflaton has "m_φ just above 2M_2 (about 10¹¹ GeV)" and must be "a small-field inflaton" (GL NOTE
    l.834–835, l.844–845) [R].
  - If that field ends inflation, then H_e ≲ m_φ there [I], and a relic at 3–5×10¹³ GeV is not produced
    gravitationally.
  - If it is a separate field that dominates later, its decay dilutes any relic made at the end of inflation, and
    Kolb–Long Eq. 83 does not apply as used.
  - The windows and the r hook above are therefore conditional on a declared inflation sector the record does not
    have.
- **r.**
  - H_e ≈ 0.35–1.2×10¹³ GeV, with H_CMB ≈ 1.5–2.5 H_e in plateau models, gives r ~ 5×10⁻⁴–1.5×10⁻² [L2; referee A's
    arithmetic]. The current
    bound is r < 0.032–0.036 at 95 % CL (BICEP/Keck 2021; Tristram et al. 2022; Balkenhol et al.), so
    H_CMB < 4.4–4.7×10¹³ GeV. LiteBIRD targets δr ≈ 0.001.
  - This is a relation between declared numbers (the inflaton) and the relic mass. It is generic to any model with
    such a relic, and tuned.
- **The record's own bound on H.** D5's survival in GL-NT's history needs H_inf below 0.9–1.4×10¹³ GeV at ξ = 1/6
  (GL NOTE l.844), and RHF has H < 9.6×10¹² GeV at C1 [R]. My arithmetic: if that H is the CMB-scale value,
  r ≲ 1–3×10⁻³. The heavy-tail window (H_e ≈ 0.35–1.2×10¹³ GeV) overlaps it numerically. That bound is GL-NT's, while
  the window assumes a different inflaton.
- **Two consequences.**
  - The record's content has no new stable particle (TCS l.118: "no new particle is stable"). Its stable light states,
    such as the lightest neutrino, lie far below the overclosing range. So the record is untouched [R].
  - Any outside theory that adds a stable heavy state inherits this constraint, given its own inflation sector [I].

## 4. Every declared input against a dark sector

| input | can a dark sector bear on it? | verdict |
|---|---|---|
| (i), rank one over spread (κ) and D5 over E (η) | only class DJ3–4 (inert multiplets; Sym^{2m}(4) with moment-map portals), with declared portal sizes in the dark-matter cone, a declared double trace or a dark-matter state near w, and a strongly coupled S self-quartic, all at strong coupling | MODEL-BUILDING, count rises |
| (ii) the doublet splitting | an SU(2)_R-charged odd multiplet splits the doublets through the product of two portal signs (to Δ and to φ); DM fixes neither sign, since the cone allows λ_B of either sign, and the loop must beat the seesaw box (ODB L5) | declared (relocation) |
| (iii) | implied by (vi) | not applicable |
| (iv) the (15,2,2) above the (1,2,2) | portals to the two norms with declared signs; Casimir-monotone gauge parts unchanged | declared |
| (v) the two f₂Λ² tunings | no; a light dark-matter state at ≪ w adds a tuning | no; +1 if light |
| (vi) families and Yukawas | no | — |
| (vii) the reading | no | — |
| θ̄ | the axion (DJ8): generic, net ≥ 0 | no merge |
| B1, the shape-blind start | a norm-coupled sector gives the wrong-sign square (B1 scoping, theorem) | closed [R] |
| B3, classical scale invariance | no; a light odd state needs a declared mass | — |
| the scale (L4) | a dark confinement scale as Λ_b is the composite decuplet (GL-Z, X6, X7) | closed / MB [R] |
| type II (L2, GL-NR) | added bosons shorten Λ_b/M_WR (§3.5) | worse [A] |
| the inflaton | a superheavy relic ties m_X to H_e and m_φ (§3.11) | data hook, no input removed |
| Λ | — | — |

## 5. The screens per class (S1–S10 of the brief)

| class | S1 blind | S2 sign | S3 size | S4 job | S5 K2 | S6 DM viable | S7 relocation | S8 count | S9 generic | S10 circular | verdict (BRIEF §6) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| A PS-neutral (DJ2) | yes (decuplet) / sextet sign (linear) | — / declared | — | not this sector | ok (bosonic; see §3.8 for confined fermions) | yes | yes (linear) | ≥ 0 | yes | — | BLIND / MODEL-BUILDING |
| B inert multiplet (DJ3–4) | no | by squares (moment-map portal) | strong coupling, plus declared γ or m_X ≈ w, plus strongly coupled λ_S | a cone of portal directions, given D5; not presence, not sizes | ok (even quadrality) | with moment-map portals Sym^{2m}(4), or (1,2,2), (1,3,3) with c₃ only; more with general portals | yes, non-condensing branch (sizes declared) | +3 to +5 (JP); +4 to +6 (table) | yes | neutrality presupposes D5 | RAISES-COUNT (model building) |
| C tree mediator (DJ5) | no | yes | — | — | ok | no (tadpole) | — | — | — | — | not dark matter (argued) |
| D hidden gauge (DJ6) | yes or H10 | — | — | not this sector | ok | blind case only | yes (c) | ≥ 0 | yes | — | BLIND / CLOSED-BY-RECORD (row 4, H10) / OPEN-GENERIC (row 11) |
| E confining (DJ7) | through declared Yukawas | spread (fermions) | — | not this sector | constituents in 4-type reps; PS-neutral case under K2′ | yes (accidental) | composite = X6/X7 | ≥ 0 | yes | — | MODEL-BUILDING |
| F axion (DJ8) | blind to H | — | — | θ̄ + DM | KSVZ quarks in 4-type reps | yes | — | ≥ 0 | yes | — | CONSERVED or RAISES-COUNT (generic) |
| G keV ν_R (DJ9) | — | — | — | — | ok | needs T0 dropped | — | rises | yes | — | RAISES-COUNT |

The brief's classes H (production) and I (data hooks) get no verdict class: they move no input (§3.11, §6).

## 6. What the scoping adds

1. **A constraint on any outside theory's dark matter that is to touch the vacuum** [C] + [A].
   - With moment-map portals, if it is to supply all three window conditions by itself, it must be a stabiliser-odd
     symmetric-power multiplet, minimally the inert decuplet. Its portals must lie in the dark-matter cone of D5.
   - With the general renormalisable portal an adjoint or an SU(2)_R multiplet can also hold the dark matter.
   - A (1,3,3) or (1,2,2) dark matter could supply c₃ beside another source of c₁ and c₁₃.
   - Its portals must be strong at one loop (λ²I/16π² ≈ 0.3–1). It needs either a declared positive double trace of
     b/2 to 2b, or a dark-matter state near w (w–1.4 w), and in both cases a strongly coupled S self-quartic.
   - For the decuplet the dark matter is then the twin of the ν_R condensate, its only colourless neutral component.
   - This fails T2 under control, and T3 for the presence and the sizes.
2. **The record's falsifier, for left–right dark matter** [R] + [L3].
   - The old-ideas survey already found the FHHT catalogue R-odd and minimal-DM-type stability killed by strict K2
     (C_literature D1, D2, s.4.5, unrefereed) [R].
   - L3 adds the left–right candidates. Every exactly stable left–right dark-matter candidate found is R-odd: the
     Heeck–Patra and Garcia-Cely–Heeck fermion triplets, quintuplets, bi-doublets and bi-triplets with B − L = 0, and
     the inert scalar doublets with B − L = −1. Their stability is the statement that the Z₂ of B − L differs from
     (−1)^F on them.
   - The same holds for the SO(10) and Pati–Salam matter-parity candidates [L4, L9]: scalar 16s, fermions in
     10/45/54/126/210, and Senjanović and Zantedeschi's (4,2,1) inert doublet (arXiv:2504.01893). This part was already
     in the record (COS10 §4.1 l.333–335: "Both are inadmissible"; C_literature D1).
   - Strict K2 excludes them all. A discovery of any of them would exclude the strict reading (COS10 l.343–344), not
     Pati–Salam.
   - The R-even real 7-plet is stable only at dimension four. At a superheavy mass a Planck-suppressed decay removes it.
   - The one literature class the global form leaves is composite dark matter from odd-quadrality constituents,
     stabilised by accidental hidden-baryon number (§3.8, [L5]). The record's own H8 tower relic, never asked, is the
     other accidental-symmetry candidate (§2).
3. **A production constraint** [L], §3.11, conditional on a declared large-field or plateau inflaton that reheats
   directly.
   - Any absolutely stable conformal scalar or fermion an outside theory adds between a few ×10¹⁰ GeV and about 2 m_φ
     overcloses.
   - One in the heavy tail ties the inflation scale to its mass.

## 7. What would change the verdict

- A principle that fixes the portal sizes of a Pati–Salam-charged odd multiplet.
  - Supersymmetry, the usual one, is excluded by K2 [R].
  - Gauge–Higgs unification is U(8)-blind (order-parameter check) [R].
  - An extra-dimensional origin of the multiplet is the closed coset-reduction line (O14; N3 model building) [R].
- A production history in which the abundance depends on the portal sizes, for example decays of the condensate's own
  modes. The record has none (RHF) [R].
- A double trace from a principle. The B1 scoping found none [R].
- A dark-matter discovery that pins a Pati–Salam-charged odd multiplet.
- Not a change of verdict, but a change of what dark matter can be: if the author extends the 9 Nov state form of K2
  to Pati–Salam-neutral fermions confined into states that obey the rule (§3.8), generic hidden-sector dark matter
  opens. It stays blind to the vacuum (DJ2).

## 8. Recommendation

- No test is frozen. Every class reaches a verdict on paper, and the one quantitative question (T2 for the inert
  decuplet) is answered at one loop. The answer is strong coupling, plus a declared double trace or a dark-matter state
  near w, plus a strongly coupled S self-quartic.
- Record only. Two one-line pointers could be added, on the author's call (not applied):
  - OS row 10 (or §3.1);
  - ODB §8.1, after T3: "dark matter as T3: scoped 11 Nov (DMJ-NO-MERGE; `../dm_job_scoping_2026-11-11/NOTE.md`)".
- A referee read is optional. The parts most worth checking are DJ1's invariance argument, the representation table
  of §3.4, and §3.5's radial result.
- If the author wants the θ̄ + dark-matter route pursued anyway, the check to run is the one the old-ideas survey
  named: a strict-K2 PQ carrier, with its representation, N_DW and the B9 history. It is generic under S4 and would not
  lower the count (§3.9). Not recommended.

## 9. Files and caveats

- **Files.**
  - `BRIEF.txt` (screens fixed before computing).
  - `working/R_record.txt` (sub-agent R).
  - `working/L_literature.txt` (sub-agent L).
  - `working/structure_checks.py` with `structure_checks_log.txt` (P1–P6), and `working/l0_scan.py` with
    `l0_scan_log.txt`.
  - `working/hand_checks.py` with `hand_checks_log.txt` (the main session's independent checks of the level gaps, the
    sextet content of 1₈ and the dark-matter blocks).
  - Referee reads:
    - `working/BRIEF_REFEREE_DMJ.txt`;
    - `working/referee_dmj_A.txt`, with its code in `working/referee_A/`;
    - `working/referee_dmj_B.txt`;
    - `working/DISPOSITIONS_DMJ.txt`, which takes precedence;
    - `working/main_check_refA.py` with `main_check_refA_log.txt` (the main session's re-check of referee A's MUST
      items).
- **Caveats on the computations.**
  - One loop, no running, no two-loop terms.
  - The gauge-loop tilt (0.06–0.17 b on η, mass-independent reading) is not included. It helps η, not the rank.
  - The rank comparison uses the five test configurations at fixed norm, with 300 random H at P5's first winning
    points only.
    - Referee A's global minimisation over all H confirms D5 at five window points, and variable-norm minimisation at
      four.
    - Outside the all-negative octant the five configurations are not enough. (1₄⊗uu^T)/2 and rival rays at larger
      norm beat D5 at points that pass them.
  - P4's weight list gave the 20′ a spurious colour singlet at B − L = 0 (referee A). The 20′ has none, and the
    table's verdict for it is unchanged.
  - The portal-scale grid step is 0.05, about 2 %.
  - The lightest-state analysis uses the tree-level portal splitting only. Gauge and electroweak radiative splittings,
    of order αM, are smaller than λw² for the portals that matter.
  - Λ/w = 10–12 is the record's unification point.
- **Not computed.**
  - §3.5's gauge-loop statement and DJ8's domain-wall number are argued only.
  - §3.11's numbers are sub-agent L's estimates from quoted formulas, with model dependence at the factor-1.5 level in
    m_X. No paper tabulates the Ωh² = 0.12 mass for the T-model or Starobinsky at T_RH = 10⁹ GeV.
  - Thermal production during reheating of a state near 3×10¹³ GeV is not computed.
- **Literature not verified** (L, "not verified"): Kolb–Long's Rev. Mod. Phys. volume and page; some journal
  references; the Simons Observatory forecasts.
