# Outside search for route (b) (9 November 2026)

*Fork of the main session. The author chose "Outside search" after the min–max scoping
(`../minmax_scoping_2026-11-09/NOTE.md`), which closed route (a).

This note screens outside frameworks against route (b) of the creative pass (`../creative_pass_2026-11-09/NOTE.md`
§2): a boson sector concave in a quantity D5 maximises, present for a job of its own. The quantity can be first-moment
(the colour and weak marginals) or second-moment (such as the vector mass matrix).

Tags: [R] the record; [A] argued here; [L] literature (web items in §6). Not pre-registered, not committed. *14 Nov (record update): committed since, in ffc152a (11 Nov).* Nothing was
computed here; the referee's scripts are cited as such.

**Refereed 9 Nov** (`working/referee_cp_os.txt`, items 15–36): 5 MUST-FIX, 8 SHOULD-FIX, 9 MINOR, all accepted and
applied (§7).
- "No outside framework passes" and "no test recommended" stand.
- Point 1 is weakened.
- Point 2 stands on a corrected argument.
- Point 3's "sign for free" reading is withdrawn.*

## 0. In brief

- **Verdict: no outside framework passes.** Each class screened falls into one of these (§2):
  - closed in the record already;
  - model building, because its coupling to the condensate has to be declared;
  - excluded by strict K2;
  - untested (H10, scoped separately);
  - open only generically;
  - a reformulation.
- **Three structural points** sharpen what door 0 would have to be (§3).
  1. **Relocation** [A]. A second field that aligns the condensate usually gets its result in one of two ways.
     - If it does not condense, its coupling or its mass is declared.
     - If it condenses, the bit moves into its own orientation, unless that orientation is unique or is itself set by
       gauge loops.
     - The record's bosons with fixed couplings and no orientation of their own are the gauge fields and, in the
       spectral reading, the bidoublet. The bidoublet's sign is principled, but its size is 1–7 % of b.
     - So a principled route (b) needs gauge structure, or a bidoublet-like sector with a job of its own and enough
       strength. The record has neither at the size needed.
  2. **The gauge-loop window is boxed in** [R + A].
     - GL-NR's type-II failure needs the shape-blind boundary 12 to 22 times higher at the same M_WR: a hierarchy of
       about 350–740.
     - In the GL window the start is already at the norm coupling's one-loop Landau pole, which gives the largest
       hierarchy the content allows, Λ_b/M_WR ≈ 30. *13 Nov (Check LN, `../upstream_frameworks_check_2026-11-13/NOTE.md` §8; refereed once): reproduced at one loop (28.85–33.74). Computed corrections at a stand-in bare coupling 10⁴ are at most +15 % of ln(Λ_b/M_WR), against the +66 % needed, but the first 1/n piece grows with the logarithm of the bare coupling and is not bounded there. Time gained at strong coupling feeds through with a factor 0.5–0.9, so readmission needs several e-folds of slow running. REACH-UNCERTAIN.*
     - So no UV completion can readmit the window just by raising the boundary. It must change the content, or untie
       the type-II boundary from Λ_b.
     - Its D5 direction does not depend on the reading on the decuplet carrier, that is, given B2.
  3. **Strict K2 forbids the supersymmetric radiative route** [L + A].
     - In supersymmetric left–right models with triplets, the global minimum can be charge-conserving once the
       heavy-neutrino Majorana Yukawa enters the effective potential, if the soft slepton mass squared is negative
       (Babu–Mohapatra 2008).
     - The effect needs the sleptons, which strict K2 forbids as c-odd scalars, and its sign is a declared
       soft-breaking sign.
- **What is left.** Door 0 would most plausibly be new gauge structure acting on the condensate, or a bidoublet-like
  sector with a job of its own that beats b, with numbers that work.
  - The record's one untested door of the gauge kind was H10 (scoped separately, `../h10_scoping_2026-11-09/NOTE.md`).
  - Compositeness (a strong sector binding the decuplet) is open only as model building.
  - No test is recommended (§4).

## 1. The target [from the creative pass §2 and the min–max scoping §5]

A sector B is a route-(b) candidate if:

- **T1, sign.** B is unitary: positive norm, and propagating. Its contribution is concave in a quantity that D5
  maximises (AS audit §4 with its DISPOSITIONS.txt, M1). Two kinds are known.
  - **First-moment.** A Lorentz-scalar B coupled linearly to first-moment data (the moment map or the marginals).
    - Tree exchange, or a loop of an operator affine in that data, gives a concave term.
    - In the static limit, the sign of that term is fixed by Källén–Lehmann positivity [A].
    - The fix holds up to a local counterterm when the portal operator has dimension ≥ 2. That counterterm's sign
      depends on the scheme (referee r3: MS-bar can give χ < 0 for μ below the mass).
    - For a loop of an operator affine in the data, concavity holds for positive regulators and, in MS-bar, below the
      matching scale (BT l.33).
    - A vector coupled to a charge density gives the convex Coulomb/D-term sign instead.
  - **Second-moment.** A coupling through a mass matrix, as for the gauge fields, whose mass matrix is N_ab.
    - The vector quartic −tr M_V⁴ log has D5 at its minimum (P1 l.141), while tr M_V² leans to E.
    - This is how W1's running selects D5: through tr m_V⁴, 33/64 w⁴ at D5 against 15/64 w⁴ at E (crux
      l.2666-2668).
  - An auxiliary or negative-norm B gives the D-term sign instead (min–max scoping §2 corollary).
- **T2, size.** B's concave curvature beats the fermion trace b in the reading used. The record's forms of this
  condition are the window inequalities, for example c_A + c_T ≥ 2b. The sign should not depend on the regulator, as
  the bidoublet's does not (BT §0).
- **T3, its own job.** B's presence and coupling are forced by something other than vacuum selection: a symmetry,
  consistency, UV completeness, or another of J1–J9. Otherwise B adds inputs (R5 clause 1).
- **T4, constraints.** B respects strict K2 on every state at every mass (so every boson state is c-even) and K1–K4,
  and survives the kill conditions (ODB §7).
  - The author made the state form operative on 9 Nov (cone/K2 scoping, applied by the main session).
  - A c-odd field whose discrete Z₂ confines is therefore admissible. It changes no count: it is the declared cone
    again (scoping A).

## 2. The screen

| # | class | T1 | T3 | record status | grade |
|---|---|---|---|---|---|
| 1 | N = 1 SUSY, PS-neutral supercharges | D-terms anti-D5. F-terms select D5's orbit only through fields coupling to ΔΔ in the (20′,1,5), (35,1,1) or (45,1,3) (crux l.2644-2648, l.2888-2897, l.3629-3634) [R]. "None realisable" is crux l.2894's statement for heterotic orbifolds at (5;5,5); in field-theory N = 1 those fields can be declared. | forced partners: yes | excluded (SPEC K2) [R] | CLOSED by K2 |
| 2 | extended SUSY with PS-charged supercharges | — | — | odd quadrality needs N ≥ 4, with SU(4) inside the R-symmetry; non-chiral [A] | CLOSED |
| 3 | gauge–Higgs unification, coset reduction (adjoint scalars from extra components) | Tree potential D-term-like, anti-rank-one (RS rem:momentpolytope; BP l.1266-1267) [R]. No light-carrier exchange in CSDR: at the vacua the currents carry O(1) vevs and the carrier is heavy (`csdr_o14_2026-10/NOTE.md` §0; referee l.136–142) [R]. | yes | O14, Y¹⁴ closed [R] | CLOSED on N; N3 MODEL BUILDING |
| 4 | larger gauge groups acting on the condensate (SO(10), SU(16), Sp(16)/U(8), a gauged U(8)) | as gauge loops | yes | SO(10) line recorded only; Sp(16)/U(8) blind (FS §2.8; CR §3.9) [R]. A gauged U(8) makes η pure gauge, but its own breaking to the SM relocates the bit [A]. | CLOSED, or relocates |
| 5 | gauge–Yukawa asymptotic safety | at the fixed point the shape is fixed | yes (UV completeness) | Fixed-order branch: SPS-F DEAD with residue (`safe_ps_full_2026-11-02/REPORT.txt` §0). Large-N_F branch: untested (SPS-F §0). MSW as published fails strict K2 five times, one scalar and four fermion fields (FD §9.5 item 2); leading-order large-N_F fixed points may not be robust (FD §9.5, arXiv:2507.16504) [R]. | fixed order CLOSED; large N_F UNTESTED |
| 6 | asymptotic-safety gravity boundary conditions (quartics zero at the reduced Planck mass) | shape-blind start (= B1 there) | yes | W1's content selects D5 from such a start (crux l.2713–2716), but no GW scale lands in the band above 3×10¹⁶ GeV: right property, scale wrong by 10–100 (GL NOTE §2.1(a)); with Σ the window is 1.5–2.5×10¹⁵ GeV. VA's Planck-zero misalignment is on the (4,1,2) carrier, which strict K2 excludes [R]. | CLOSED for this content |
| 7 | total asymptotic freedom | fixed flows can fix signs | yes | fails with strict K2's fields (crux l.264-266; NC §2.1) [R] | CLOSED |
| 8 | strings: heterotic, type 0′, type II/I | — | yes | heterotic tree closed, one loop anti-D5, higher levels HGL-DEAD; type 0′ carries only K2′; type II/I killed by the K2 screen [R] | CLOSED (type II/I; heterotic tree; HGL); heterotic one loop MODEL BUILDING (crux l.268) |
| 9 | holography, matrix models, causal fermion systems | — | — | QG boundary closed; IKKT closed; door 0 CFS closed [R] | CLOSED (IKKT, CFS, QG boundary); holography OPEN-GENERIC (H12†) |
| 10 | a hidden unitary sector (a CFT or a strong sector) coupled through a PS-adjoint scalar operator | yes for tree exchange or a portal of dimension < 2; otherwise only up to a scheme-dependent counterterm [A] | no: the portal is declared | The record's E4/E5 (declared ferromagnetic exchange). Under K2 its fermions carry odd quadrality; if PS gauge forces decide the channel, its condensates follow the sextet (X7) [R]. | MODEL BUILDING |
| 11 | a second connection or deconstruction (a link field breaking PS × PS) | its adjoint modes couple to μ(H) only through a declared portal [A] | partly | H3's independent connection: open only generically (BP l.1343) [R] | OPEN-GENERIC |
| 12 | towers from the fibre's unitary representations | — | yes | H8: scalars closed on naturalness (the author's call); fermions OPEN-GENERIC [R] | as recorded |
| 13 | Kac–Moody hidden symmetries beyond E10 | unknown | yes | H10: untested, low prior; K(E9) loses the (6,4) (ODB §6) [R]. Scoped separately the same day. | UNTESTED here |
| 14 | cosmological or non-equilibrium selection | — | — | No inflaton (topology/cosmology scoping); shape-blind Hubble masses (X92); cosmology "cannot supply B1" (GL NOTE §2.1(c)); a saddle cannot be rescued with fixed couplings (ODB §5) [R]. | CLOSED |
| 15 | consistency constraints: anomaly matching, positivity bounds, swampland criteria | — | — | Every vacuum of one consistent UV theory passes them equally [A]. New relative to FD §9.2 row 12's "UNTESTED, low" for positivity bounds. | CLOSED as selectors |
| 16 | modular or discrete symmetries | make D5 a fixed point, hence critical; not a minimum [A] | — | like Michel (min–max M7) | REFORMULATION |
| 17 | a strongly coupled sector binding the decuplet (compositeness) | — | — | GL NOTE §2.1(b): model building; W5's majorant sector gets strong too early (W6); a composite decuplet is closed at one loop (GL-Z) [R] | MODEL BUILDING |
| 18 | the bidoublet (inside comparator) | yes: operator affine in ρ_B, D5 sign for every positive regulator (crux Prop. sign:bidoublet; BT §0; AS E1) | yes: electroweak breaking | fails T2: 1–7 % of b; needs a declared mass, the spectral one being tachyonic (crux l.2700-2701) [R] | fails on size |
| 19 | non-perturbative PS gauge dynamics at weak coupling | — | yes | exponentially small (`dynamics_last_round_2026-10-27/NOTE.md` l.174) [R] | CLOSED |

## 3. The three structural points

### 3.1 Relocation [A, assembling R]

- **A non-condensing aligner declares its coupling or its mass.**
  - Test J's heavy (1,1,3) exchange: "The count does not drop, but the input is no longer a sign" (TJ l.805-806) [R].
  - The su(8) current exchange (I5) and the record's declared ferromagnetic exchange (AS audit E4, E5) [R].
  - Any portal to a hidden sector (§2 item 10).
- **A condensing aligner usually relocates the bit.**
  - An adjoint vev acts on the condensate as a Zeeman field, −⟨Σ⟩·μ(H). That selects the face of the moment
    polytope in ⟨Σ⟩'s direction: D5's orbit when ⟨Σ⟩ has both a B−L and a T_3R part.
  - The sign between its two quartic invariants decides the adjoint's own orientation. In the record, gauge loops
    select SU(3) × U(1) over 92 % of the tree-level box (TJ l.798–799), so the datum moves to a W1-type boundary
    premise.
  - A real (1,1,3) has one quartic invariant, so it brings no orientation datum, only its presence, portal and scale.
    It fixes η on the rank-one orbit, not κ.
  - The record's adjoint-plus-triplet mechanism, frozen test CC-H, needs about eight windowed UV inputs and a Z₂ on
    the adjoint and triplet (`majorana_mechanisms_2026-09-27/SYNTHESIS.md` l.88-116) [R].
  - The purity scoping lists adjoint vevs among the one-body J sources it exhausts, along with gauge chemical
    potentials, which Gauss's law forbids (`outside_dynamics_2026-09-30/S5_purity_principle.txt` l.160-164) [R].
- **Fixed couplings and no orientation.**
  - The gauge field: gauge invariance fixes its coupling to the condensate, and it has no vev to align. It couples to
    the static condensate through its second-moment mass matrix, not linearly, so it is a route-(b) boson in the
    corrected sense of T1.
  - The bidoublet, in the spectral reading: its coupling is fixed by the a₄ term and its sign is principled, but it
    fails T2 (§2 row 18).
  - Gravity and the Gildener–Weinberg dilaton also have fixed couplings and no internal orientation. They fail T1
    because their sources are shape-blind (X92; GL NOTE §2.1(a)), not because they relocate the bit.
- **So** gauge structure acting on the condensate is one principled form of route (b); the bidoublet is the record's
  other, and it fails T2. This extends the cone/K2 synthesis's "the count is conserved" (an inference from the cases,
  not a theorem) from arenas to aligning mechanisms.

### 3.2 The gauge-loop window is boxed in [R + A]

- **The failure.** Under B1, GL-NR's type-II coefficient starts at Λ_b ≈ 30 M_WR. Readmitting the window would need
  that boundary 12 to 22 times higher (`gl_mechanisms_2026-11-06/NOTE.md` §7.6) [R]. The triplet floor fails
  separately, by a factor of 4.5 or more.
- **Why raising the boundary cannot fix it.**
  - The GL window is already the strong-coupling limit: there Λ_b is the one-loop Landau pole of λ_N (crux
    l.2739–2741; GL-W, content B2 + Σ).
  - That limit gives the largest Λ_b/M_WR the content allows at one loop, 29–34 (GL-W W-A). *13 Nov: Check LN, see the 13 Nov note at the first statement of this point (§0).* At smaller λ_N the band is
    met at lower Λ_b (`gl_mechanisms_2026-11-06/glw/GLW_REPORT.txt` l.237–238).
  - Readmission needs the type-II boundary, which B1 ties to Λ_b, 12–22 times higher at the same M_WR: a hierarchy of
    about 350–740 [A; referee r3].
  - So no UV completion that only supplies B1 higher up can readmit the window at one loop. It must change the content
    or untie the type-II boundary from Λ_b.
  - For comparison, B2 alone reaches 163–201 (GLW_REPORT l.23). W1's pole, 0.6–0.9 e-folds above Λ_b at λ_N = 0.6–1,
    refers to B2 at 10¹⁶ GeV.
- **The sign is definite only on the decuplet carrier.**
  - On W1's carrier (no sextet) the direction does not depend on the reading (W1 Step 10, REPORT l.250-258; crux
    l.2716–2719).
  - On the linear arena, with the sextet, the gauge tilt on the rank-one orbit gives D5 in the mass-independent reading
    and E under a positive momentum cutoff (RO l.92–97; BT §0), through E's sextet part.
  - So the sign does not depend on the reading given premise B2; with the sextet the running was not computed.

### 3.3 Strict K2 forbids the supersymmetric radiative route [L + A]

- In the minimal supersymmetric left–right model with triplets, the tree-level minimum breaks charge unless R-parity
  breaks (Kuchimanchi–Mohapatra 1993; already in the crux paper, l.2646-2647 and l.3629-3634) [R].
- Babu and Mohapatra (Phys. Lett. B 668 (2008) 404, arXiv:0807.0481) report that the global minimum "can lie in the
  charge and R-parity conserving domain" once the heavy Majorana neutrino Yukawa couplings are included in the
  effective potential [L; read in full, §4, eqs. (16)–(24)].
- The selection comes from the slepton and lepton loops of that Yukawa.
  - The loop contributions "vanish in the SUSY limit" (their p. 9).
  - They are proportional to the soft slepton mass m²_{L^c} (their eqs. (22)–(23)).
  - They make the charge-conserving vacuum the lower one only for m²_{L^c} < 0: "we would need m²_{L^c} to be negative"
    (their §4).
  - So the sleptons are forced partners, but the sign is a declared soft-breaking sign. The record already says this
    for D-flat directions (P1 l.145–146).
- Strict K2 forbids those partners, because they are c-odd scalars. In the state form they would be physical,
  unconfined states, so they are still excluded. So under strict K2 this route is absent. With supersymmetry it would
  trade (i) for the sign of a soft mass, not remove it [L + A].
- The crux paper already notes that "The strict reading removes all superpartners, and only Delta has the Majorana
  Yukawa coupling" (rig:rem:hgloop, l.2899-2900). New here: the Babu–Mohapatra citation and its soft-mass condition.
- Other supersymmetric fixes exist: a sneutrino vev, non-renormalisable operators, or extra B−L = 0 triplets
  (Aulakh–Benakli–Senjanović, which Babu–Mohapatra call non-minimal). Babu–Mohapatra's is one radiative route. The
  record's non-supersymmetric counterpart of the extra triplet is Test J (TJ l.800).

## 4. What door 0 would have to be, and why no test is recommended

- **Door 0 would most plausibly be new gauge structure acting on the Majorana condensate, or a bidoublet-like sector
  with a job of its own that beats b** (§3.1), with these properties:
  - a D5 sign independent of the reading where the shape is fixed, without premise B2 (W1 has it given B2; §3.2);
  - a shape-fixing boundary that the couplings can actually reach;
  - a triplet below about 0.3 M_WR, or leptogenesis that does not use the type-II window;
  - a light up-type doublet at a stable D5, with the signs (ii) and (iv) right (ODB §7 item 6; crux l.2754–2756);
  - strict K2 throughout.

  In practice that means a change of content below the boundary, not just a UV completion above it.
- **In the record's door terms:**
  - H13 (where the gauge loops sit) is model building.
  - H10 (Kac–Moody beyond E10) was the one untested door that could supply gauge structure of this kind. It is scoped
    separately (`../h10_scoping_2026-11-09/NOTE.md`).
  - A strong sector binding the decuplet (§2 row 17) is the record's own instance of new gauge structure acting on the
    condensate, open as model building.
- **No test is recommended**, because nothing passes T1–T4 together on paper. The gauge fields and the bidoublet pass
  T3 and fail on the numbers.

## 5. Limits

- The screen is on paper. The relocation statement is an argument that assembles record results; it is not a
  theorem.
- The Landau-pole argument is one-loop. It takes GL-W's window at the strong-coupling limit and GL-NR's readmission
  factor from the record.
- Babu–Mohapatra was read in full by the referee (§4, eqs. (16)–(24)). The main session checked the two quoted
  statements on p. 9 of the PDF.

## 6. Literature checked on the web this session

- Babu, Mohapatra, "Minimal Supersymmetric Left-Right Model with Automatic R Parity", PLB 668 (2008) 404,
  <https://arxiv.org/abs/0807.0481> (read in full by the referee; §4 checked here).
- Kuchimanchi, Mohapatra, "No parity violation without R parity violation", PRD 48 (1993) 4352, hep-ph/9306290.
- Molinaro, Sannino, Wang, "Safe Pati-Salam", PRD 98 (2018) 115007, <https://arxiv.org/pdf/1807.03669> (search
  summary; the record's FD §9.5 read it in full).
- Huang, Sannino, Wang, "Gravitational Waves from Pati-Salam Dynamics", PRD 102 (2020) 095025,
  <https://arxiv.org/pdf/2004.02332>. A (4,1,2) breaking scalar with Coleman–Weinberg breaking, a vector-like
  (10,1,1) and a singlet N_L. The breaker fails strict K2.
- A search for a non-supersymmetric radiative selection of the charge-conserving triplet vacuum found none in the
  literature (search summary, 9 Nov). The record's W1 is itself one: "generic to left-right-symmetric Pati-Salam models
  with this carrier" (W1 l.13-15).

## 7. Referee dispositions (9 Nov)

All 22 items of `working/referee_cp_os.txt` that concern this note (items 15–36) were accepted and applied. The
main-session checks were done against the cited files and the Babu–Mohapatra PDF.

- **MUST-FIX.**
  - [15] T1 rested on the retracted "exceptions lemma" (AS DISPOSITIONS.txt l.6–15). The gauge field couples through
    its second-moment mass matrix; T1 now includes that case.
  - [16] "Only gauge structure" has a record counter-example in the bidoublet; point 1 is weakened.
  - [17] The reading-dependence clause contradicted W1 Step 10 and crux l.2716–2719 (both confirmed).
  - [18] The Landau-pole box compared W1's B2 numbers with the GL-W window. The argument was rebuilt on GL-W's
    strong-coupling limit (GLW_REPORT l.20-26 and crux l.2739-2741 confirmed).
  - [19] Babu–Mohapatra's selection vanishes in the SUSY limit and needs m²_{L^c} < 0. Confirmed on p. 9 of the PDF.
- **SHOULD-FIX.**
  - [20] Relocation refined.
  - [21] T1's Källén–Lehmann qualifications.
  - [22] Rows 8 and 9 grades.
  - [23] Row 5.
  - [24] Row 6.
  - [25] Row 3.
  - [26] Rows 17–19 added.
  - [27] §4 adds the light doublet and the signs (ii), (iv).
- **MINOR.**
  - [28] Row 1 scope.
  - [29] Row 14 citations.
  - [30] Row 11 grade.
  - [31] Row 10 qualifier.
  - [32] §0 categories.
  - [33] §4 wording.
  - [34] 2004.02332 content.
  - [35] W1 as a non-SUSY radiative selection.
  - [36] §3.3 title.
