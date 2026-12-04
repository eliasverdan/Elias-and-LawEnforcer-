# One more creative round: rigidity without supersymmetry, with SO(10) in mind (29 October 2026)

*Exploratory and refereed. Written for the coordinating session, at the author's request (verbatim): "if nothing in
known physics meets that last condition we need to think about and identify what it could be, including new
frameworks. lets try one more creative round, with this so(10) idea in mind that could perhaps do this. some things
that we could perhaps build on: we previously had so(10) change to PS at the metric cone boundary via signature
transition, we also have wick rotations and contours at singularities etc. we could also think about what kind of
structure could contain so(10) and then transition into x4+metric etc." "That last condition" is rigidity without
supersymmetry: a structure that fixes couplings rather than allowing them.*
- *Cheap checks: `working/cr_checks.py`, output `working/cr_checks_output.txt` (47/47 pass), and
  `working/cr_yukawa_144.py` with its output. Store Python 3.11.9, numpy 2.3.3, scipy 1.16.2, run with `python -B`.
  The scripts are self-contained and import nothing from the record's scripts. They are not pre-registered; every
  number in them is group theory or one-loop arithmetic on recorded inputs.*
- *Refereed 29 Oct (`working/referee.txt`: 3 MUST-FIX, 7 SHOULD-FIX, 10 MINOR, all accepted; checks in
  `working/referee_checks/`, 43/43, 18/18 and 12/12, cited as [C: referee rc1 …]).*
  - *§0 is rewritten to state the corrected findings. The other sections keep their first text, with dated notes
    ("29 Oct, post-referee (item): …") wherever a passage changes in substance. Plain errors of fact (a citation, a
    number) are corrected in place and listed in the dispositions.*
  - *Post-referee, labelled checks: `working/cr_postref.py`, output `working/cr_postref_output.txt` (8/8); and a
    labelled post-referee part at the end of `working/cr_yukawa_144.py` (the Sym²/Λ² split of the 144), whose
    regenerated output only adds lines. `cr_checks.py` and its output are unchanged.*
  - *The dispositions are in §8.*
- *Nothing here edits an existing file, and nothing is committed.*
- *30 Oct: committed at the author's request, with the SO(10) line's closure (START_HERE). Of §7's proposed lines,
  the SO10S and SNS ones went in as dated cross-notes in those notes and the TGT one as a dated note in TGT, with
  the sharpened target (§5) at TGT's H13. The FD §8.4 line is not applied.*
- *Standing constraints, all kept: strict K2 (SPEC §0, l.30–39); K2′ is not re-proposed; no λ, window or contour test
  is proposed (the line closed on 16 Oct); the contour results are used only as structure to build on; no new search
  for the vacuum dynamics inside known frameworks is proposed (BP §9). The round asks what a new structure would
  have to be, and checks every candidate against the record first.*
- *Mid-task input from the coordinator (the SO10S referee's S1 and M3, refereed but not applied there): evaluated in
  §3.4, with the answer in §0 item 3.*
- *Tags: [C] computed here (`working/`); [A] short algebra done here; [R] the record (file and line); [L] literature,
  checked as marked; [I] inference.*
- *Everything is about the constructions tested. Nothing here is a claim about nature.*
- *Aliases (paths from this folder):*
  - *SPEC = `../dynamics_blueprint_2026-10/SPEC.md`; BP = `../dynamics_blueprint_2026-10/NOTE.md`;*
  - *FD = `../framework_design_2026-10-26/NOTE.md`; NNC = `../no_new_constants_2026-10-29/NOTE.md`;*
  - *SOL = `../soldering_2026-10/NOTE.md`; SNS = `../soldering_numbers_scoping_2026-10-29/NOTE.md` (19:50 version),
    with its referee `../soldering_numbers_scoping_2026-10-29/working/referee.txt` (SNS-R);*
  - *SO10S = `../so10_sign_check_2026-10-29/NOTE.md` (20:33 version), with its referee
    `../so10_sign_check_2026-10-29/working/referee.txt` (SO10S-R);*
  - *PDA = `../proton_decay_audit_2026-10-29/NOTE.md`; 14D = `../fourteen_directions_2026-10/NOTE.md`;*
  - *ST = `../signature_transition_2026-10-13/NOTE.md`; CC = `../covariant_contours_2026-10-15/NOTE.md`;*
  - *RO = `../rankone_orientation_2026-10/NOTE.md`; NC = `../necessary_conditions_2026-10-28/NOTE.md`;*
  - *H9N = `../door_h9_redundancy_2026-10-15/NOTE.md`; JE = `../joint_emergence_scoping_2026-10-29/NOTE.md`;*
  - *TGT = `../vacuum_bit_loop_2026-10/TARGET.md`; CGB = `../dynamics_options_2026-10-13/working/C_gauge_bundle.txt`;*
  - *GBM = `../gauge_bundle_mechanisms_2026-10-14/NOTE.md`; P3 = `../missing_ingredients_2026-09-22/working/P3_structure.md`.*
  - *29 Oct, post-referee (m6): O14 = `../csdr_o14_2026-10/NOTE.md` (used in §3.9 without an alias); PVS =
    `../positivity_vacuum_scoping_2026-10-29/NOTE.md` (another session's, unrefereed and uncommitted).* *14 Nov (record update): PVS was committed on 4 Nov (11c6035); no referee read of it was found, so it is still unrefereed.*

## 0. Short answer

*Rewritten on 29 Oct after the referee (§8). The rest of the note keeps its first text, with dated notes. What changed:
the 1728 lever is regraded (M1); the 144 box is not sign-fixed (M2); the near-M_X numbers are scheme-dependent finite
parts (M3); the coordinator's premise is stable only for short logs (S1); blind data and the 54's own quartic (S2);
shortlist item 2 is answered by the record (S3); seed 2's ghost argument (S4); the screen (S5); the priors, the ranking
and the first test (S6); seed 3's sources (S7).*

**1. The frame: SO(10) containment cannot by itself be the rigid structure** [R, I].
- With sign(Φ) dressings, which the soldered sector admits at dimension ≤ 4, SO(10) imposes nothing beyond PS × D
  (SO10S §4; SO10S-R M1–M2).
- With renormalisable, analytic couplings, the SO(10) relations at M₅₄ still leave the bit FREE (SO10S §0, the frozen
  grade), and the same premise returns the excluded proton-decay matching (SNS §0 item 2; PDA §0 item 7).
- So a structure that sets the bit has to fix the SO(10)-phase couplings themselves, in the ultraviolet, and survive
  the matching at M₅₄. This round looks for one.

**2. The main new result: the dimension-two channel of the bit, and the sign-fixed effects on it** [C, A].
- In the soldered SO(10) the bit has two channels: the quartic η_eff, and the sextet–decuplet mass splitting
  m²_S − m²_Δ = 4g₄(a + b)², set by the 770-channel coupling g₄ (SO10S l.43). For a carrier light compared with the 54
  scale the second dominates the combined tilt τ (SO10S l.60–64; SO10S-R M3).
- **One parameter.** Every PS-invariant Φ̃²|Σ|² effect is a universal shift plus one number times C_X, so the 770
  channel is a single parameter, and the (15,2,2) always sits a quarter of the way from the decuplets to the sextet
  [C: B1–B3, H2; referee rc2 §3].
- Every sign-fixed effect found on that channel, except one that needs a declared multiplet near the Planck scale,
  keeps the decuplets from being the lightest 126 blocks:
  - **X-vector loops.** The X-Casimir is C_X = 10, 7, 6 on the sextet, the (15,2,2) and the decuplets (T(10) = 1), and
    exactly C_X = 7 + ¼H₃(sign Φ₀) [C: B1–B3]. One loop therefore generates the 770 coupling from SO(10)-universal
    data at a boundary μ₀: g₄ = (3g⁴/16π²)(ln(M_X²/μ₀²) − ⅓) in MS-bar, Landau gauge [A; C: D1]. The referee rederived
    it with the full mass matrix in MS-bar, DR-bar and a momentum cutoff [C: referee rc1 (b)].
    - Its sign is anti-D5 (a lighter sextet) for every boundary above about 1.6 M_X in any scheme. Nearer M_X it is a
      scheme-dependent finite part: the sign flips at 0.85 M_X in MS-bar, 0.61 M_X in DR-bar and 1.0 M_X with a
      cutoff [C: `working/cr_postref.py` P2; referee rc1 (b)].
    - The leading-log coefficient is scheme-independent because it is a one-loop β-function coefficient. RG
      improvement keeps the sign and enlarges |g₄| by ×1.25 to ×2.0 [C: referee rc1 (d)].
  - **Decuplet isolation, a Schur fact.** The 126̄ = (6,1,1) + (10̄,3,1) + (10,1,3) + (15,2,2) contains neither
    decuplet of the 126, and no PS singlet pairs the decuplets holomorphically. So every PS-singlet 126 → 126̄ map and
    every holomorphic bilinear annihilates both decuplets. The contraction map, with 126̄ part (k − 3)(a + b), is one
    instance [A; C: C1–C2; referee rc2 §4].
    - The holomorphic 54-channel mass (SO10S-R m3) therefore touches only the sextet and the (15,2,2). It splits each
      real pair by ±|B| and lowers its lower component. It needs the U(1)_Σ-breaking κ couplings, which are zero under
      blind data and are not regenerated by gauge loops.
    - A heavy 126̄ partner likewise lowers only the sextet and the (15,2,2).
  - **Heavy partners in general.** 54 ⊗ 126 = 126̄ + 1728 + 4950 [C: H1]. Tree exchange of a healthy heavy multiplet
    lowers each block by the share it takes, and the shares are affine in C_X: (C_X − 6)/36, (12 − C_X)/21 and
    (150 + 5C_X)/252 [C: H2; referee rc2 §3]. The 126̄ and the 4950 favour a lighter sextet. Only the 1728 favours D5,
    as an equivalent g₄(1728) = (12/5)/21 · |y|²/M² = 0.114 |y|²/M².
- **The 1728, regraded** (M1) [C; A; I].
  - At M_X its T = 672 puts SO(10) at a Landau pole within ln(μ/M_X) ≈ 1.1 (complex) to 2.3 (real): KILLED there.
  - The pole sits at e^(1.1 to 2.3) × M_1728, not near M_X. A complex 1728 above 0.24 M̄_Pl keeps SO(10) perturbative
    up to M̄_Pl (1/α(M̄_Pl) = 26.1 at M_1728 = M̄_Pl/2) [C: referee rc2 §6]. With |y| ≳ 0.5 M at leading log (0.35–0.45 M
    with the gauge-only RG improvement) it beats the X threshold from a blind boundary at M̄_Pl [C: cr_postref P5].
  - It is sign-fixed only for a complex 1728 charged under U(1)_Σ, a declared symmetry, which forbids χ†(ΦΣ̄)_1728.
    A real 1728, or both couplings, adds a holomorphic ΣΣ mass on the sextet and the (15,2,2) (none on the
    decuplets, by Schur), which lowers their lowest components.
  - Grade: **MODEL-BUILDING (sign-fixed D5)** for a complex, U(1)_Σ-charged 1728 at M ≳ 0.24–0.5 M̄_Pl with
    |y| ≳ 0.5 M. Checked first against the record: strict K2 holds (a boson in a Spin(10) tensor); R5 fails on both
    clauses (multiplet, mass, coupling and U(1)_Σ declared; nothing observable follows); N4's "the Li sign and the
    light doublet stay declared" holds, since the 1728 adds no Σ⁴ term at tree level (§3.8).
- **Reading** [I]. In the constructions tested, with SO(10) perturbative and all fields healthy, D5's dimension-two
  sign needs a declared tree-level g₄ above a positive one-loop threshold. Of the sign-fixed effects found, only a
  declared heavy complex 1728 supplies it.

**3. The coordinator's candidate: a universal 126 quartic above M₅₄, then SO(10) gauge running** [C, A, R].
- **The quartic channel.** It works, as SO10S-R S1 found: Δη_eff = +24c at ζ = 1, with c = (3g⁴/32π²) ln(Λ/M₅₄).
  The same shift fixes the Li-sign coefficient inside Δ that SO10S-R S4 names: (4/9)(ΔA + ΔB) = +32c, the D5 side
  [C: referee rc1 (g); cr_postref P6].
- **The dimension-two channel decides.** The same one-loop gauge running generates the 770 coupling with the anti-D5
  sign (item 2).
  - At the radial minimum μ² = 2F Q₂, so sign(τ) = sign(η_eff + ½(m²_S − m²_Δ)/Q₂), with no F. At a fixed carrier vev
    Q₂ = (m_R/g)² the dimension-two term is about ×300 the quartic one (−304 to −319 for boundaries from 10 M_X to
    M̄_Pl) [C: referee rc1 (e)].
  - In this note's normalisation (F(D5) = 1, μ = m_R) τ ≈ −113 at 10 M_X and −350 at M̄_Pl, against +0.06 to +0.19
    from S1 [C: D, table in §3.4]. F(D5) = 1 lies outside SO10S-R S2's unitarity bound, so only the signs and the
    F-free ratio carry over.
- So, for every universal-blind boundary above about 1.6 M_X, the post-hoc "natural condition that does fix the sign"
  in SO10S §0 (l.65–76: "A universal UV quartic plus gauge running would give D5") gives the opposite sign once the
  running is applied to the 770 coupling as well: **KILLED by sign**.
- **The premise is consistent only for short logs** (S1) [C: referee rc1 (f)].
  - G(D5) = 45 Q₂² is the largest value of G/Q₂² (random 126 directions give 17–19), so the running that favours D5
    lowers the D5 quartic most: F(D5) = λ_UV − 45c.
  - With SO10S-R S2's unitarity bound λ_UV ≤ 8π/254 = 0.099, F(D5) < 0 at matching for Λ > 7.7 M₅₄ at leading log, and
    for Λ > 12.5 M₅₄ resummed (F falls toward the infrared at every F). Here M₅₄ = M_X.
  - So the 10¹⁷ GeV and M̄_Pl rows of §3.4 describe no stable carrier: there the premise fails on stability before the
    sign question, which strengthens the grade.
- **Near M_X the sign is undetermined at one loop** (M3). Within a factor of about 1.6 of M_X the threshold is a
  scheme-dependent finite part. At μ₀ = M_X, g₄ = −7.2 × 10⁻⁴ in MS-bar, −2.2 × 10⁻³ in DR-bar and 0 with a cutoff,
  so τ's dimension-two entry is −7.6, −22.9 and 0 [C: cr_postref P2]. The MPP form of seed 4, with the boundary at
  M₅₄, lies in that window: **UNDETERMINED** at one loop. It needs a physical renormalisation condition, and M₅₄/M_X
  matters (for M₅₄ < 0.85 M_X its MS-bar sign is D5).
- **With a free tree-level g₄** the bit is sign(g₄(Λ) − g₄^crit), with g₄^crit = (3g⁴/16π²)(2 ln(Λ/M_X) + ⅓) > 0 in
  MS-bar at leading log (0.033 at M̄_Pl; about 0.066 with RG improvement): FREE.
- **The natural sources of universal UV data** fix g₄ = 0, or every quartic, and never g₄ > g₄^crit.
  - Gravity-blind data set g₄ = 0, which gives anti-D5 above about 1.6 M_X, subject to S1.
  - A flat (asymptotic-safety) boundary destroys the soldered vacuum (the 54's quartic runs to c₄ < 0) and misses the
    scales (§3.4).
  - The record does not decide whether blindness also covers the 54's own tr Φ⁴ (S2). If it does, gravity-blind data
    lose the soldered vacuum exactly as the flat boundary does: c₄ < 0 at M_X for every l₁ tested
    [C: cr_postref P4]. If it does not, the exemption belongs to the 54's own sector (its inertia is kinematic, SOL
    L2), and it does not reach g₄, which multiplies a non-norm structure of the carrier (§3.4).
- **Compared with the record's PS-level tilt** (RO; BP §9.1 item 2).
  - S1 is the SO(10)-phase analogue of RO's POSITIVE mass-independent tilt (quartic).
  - RO's negative cutoff value is carried by the PS-level Λ² Casimir term (RO l.90–91), ∝ C₂^PS(b)Λ², which lifts the
    decuplets (C₂^PS = 13 against 5 for the sextet).
  - The identity C₂^PS + C_X = C₂^SO(10) on every block (trivial: the generators split into PS + X) makes a cutoff's Λ²
    term universal above M_X, and the same block dependence reappears as the X threshold, −C_X(b)M_X² ln(Λ²/M_X²),
    which lowers the sextet [C: B1].
  - So, for completion boundaries above M_X, the completion turns RO's reading-dependent mass-channel sign into an
    anti-D5 sign in both readings. RO's own U(8)-symmetric boundary, 22 m_R = 0.74 M_X (RO l.50–51), lies below M_X.
    Read as an SO(10)-universal boundary it gives D5 in MS-bar (g₄ = +6 × 10⁻⁴) and anti-D5 in DR-bar
    [C: cr_postref P3; referee M3].
- **New to the record:** the dimension-two threshold and the isolation lemma (a Schur fact). S1, M3 and m3 are the
  SO10S referee's. The premise's stability bound and the 1728's placement come from this round's referee.

**4. The six seeds** (§3.1–§3.6).

| seed | grade | decisive reason |
|---|---|---|
| 1 gauge–Yukawa asymptotic safety in the SO(10) phase | **CLOSED** for the soldered content; residue MODEL-BUILDING | at a gauge fixed point β_g = 0, so the 54's ratio equations are the b₀ = 0 case of SNS-R r5. That case has no real root and excludes portals: min_r max_x β̂ = +2.27 [R; C: E1; referee rc3 (a)]. Premises: one loop, an elementary 54 with r5's two quartics, no 54 Yukawa. A 54 Yukawa needs a 144, i.e. new spinorial fermions. BP §9.3's PS-level item, with the full (10,1,3), is untouched |
| 2 one graviGUT coupling | **CLOSED** (record + algebra) | MacDowell–Mansouri's single coupling is 1/(GΛ), which would give g ~ 10⁻⁶⁰ [A; L; C: cr_postref P1]; the Yang–Mills form gives the 33 non-compact generators of so(3,11) the ghost sign (its Killing form is indefinite) and has a Riem² term that fails R6; K1 fails; graviweak forms predict charged spin two (H7; Test FPS) [R]. A GR-type redundancy escape for (3,11) is not excluded by the record: H9N's theorem needs q even |
| 3 analytic matching across the signature transition | **CLOSED** [R, A, C] | SO(10) at θ = 0 belongs to the pencil and tetrad contours, while the geometric Euclidean slice is SO(9) at λ = −½; the pencil diverges past π/3; the convergent tetrad contour has stabiliser SO(10) at every θ (ST l.51–53), so the continued Φ never reaches PS [I]. θ = (−1)^{2j_L}, so the unitary trick cannot reach the arena at tree level [C: A2] |
| 4 a boundary condition plus running | **KILLED by sign** under blind data for boundaries above about 1.6 M_X; **UNDETERMINED** at one loop nearer M_X, including the MPP form at M₅₄; FREE with a declared g₄ | item 3. With a unitary universal quartic the premise is consistent only for Λ ≲ 8–12 M₅₄ |
| 5 discrete or topological rigidity | **CLOSED** [A, R] | Gr(6,10) is an equal-rank symmetric space, so its odd real cohomology vanishes and there is no 4D Wess–Zumino term; SO(10) and PS are anomaly-free on the 16; topology projects, never selects |
| 6 pre-geometric condensation | **CLOSED-BY-RECORD / MODEL-BUILDING** | JE §5a (K-b); BF/MacDowell–Mansouri (GBM A4); a condensate's effective potential is a fermion functional, so R2 (Trap 2) applies |

**5. Ideas added here** (§3.7–§3.13): a heavy SO(10) adjoint (45) exchange, sign-fixed in the quartic channel but moot
while the dimension-two channel decides (MODEL-BUILDING); the heavy 1728 (item 2: KILLED at M_X, MODEL-BUILDING near
the Planck scale); the Sp(32)/U(16) gauge–Higgs theory, whose coset is exactly the menu Sym²(16) = 10 ⊕ 126, but whose
tree potential is U(16)-blind and which no orbifold reduces to Spin(10) (KILLED [A]); Konstein–Vasiliev higher-spin
rigidity with internal factors (rigid only unbroken on AdS₄; MODEL-BUILDING); the gauged Gr(6,10) sigma model for the
matching, whose own Goldstone running gives c′ < 0, the excluded side ([C: F1]; a non-perturbative fixed point is
untested); the σ-composite 126, which can never be D5 [A]; and E8 containment (CLOSED by Distler–Garibaldi [L]).
Post-referee additions (m10), low prior: a heavy 770 scalar exchanged in the t-channel is sign-free, being a product
of two couplings (§5 item 2); SU(10)/SO(10), whose tangent space is exactly the 54, is a possible origin of the soldered
54 but cannot fix g₄ (§3.9).

**6. Shortlist** (§6; revised after M1, M2, S3 and S6). Ranked by how directly each would give a sign-fixed D5
source, with §6's item numbers. **No shortlist item can lower the input count for the bit** [I].
1. **Item 4 (new): a declared complex 1728 just below M̄_Pl.** The cleaner sign-fixed lever (item 2), already graded
   MODEL-BUILDING; nothing to run. Priors: a sign-fixed D5 lever, given the declared content, holds [C]; a lower input
   count, 0.
2. **Item 1: the fermion-box lever (144 ⊕ 144̄) on the 770 channel.** Not sign-fixed (M2). The pair has four 126
   Yukawas, ψψΣ, ψψΣ*, ψ′ψ′Σ and ψ′ψ′Σ*, since Sym²(144) holds both the 126 and the 126̄ [C: `working/cr_yukawa_144.py`,
   post-referee part]. Any symmetry that admits the Dirac mass and one coupling of an allowed pair admits the other.
   So the sign is set by group theory, mass ratios and the rephasing invariants Re(y₂y₃M₀*²) and Re(y₁y₄M₀*²), and is
   fixed only if one coupling of each allowed pair is tuned to zero. R2 (a fermion box in the running, Trap 2's named
   case) is the controlling prior. Priors: a sign-fixed D5 result, about 1 % (FREE generically; with a tuned selection
   rule the sign is a group-theory number, at roughly even odds); a lower input count, about 0 (a pass is
   MODEL-BUILDING, FD O-iii).
3. **Item 2: the Li sign inside Δ (answered, S3).** Under universality plus gauge running, the coefficient SO10S-R S4
   names is +32c, the D5 side (item 3 above). What remains are the other rank-raising directions inside Δ: an X2-type
   Hessian check on the Δ orbit. Its premise, a heavy sextet, needs a declared g₄ > g₄^crit, since blind data give a
   light sextet. Priors: D5 on the remaining directions, about even [I]; a lower input count, 0 (at most it pins the
   bit to the declared sign of g₄).
4. **Item 3: a non-perturbative ultraviolet fixed point of the gauged Gr(6,10) sigma model** for the matching data
   (c′, f_X, κ). Literature first. Priors: a controlled fixed point with c′ > 0, about 1 % (Habit A); for the bit,
   none, since it bears on the matching data only.

**First test** (re-chosen after M2 and S6; specified in §6, not run): item 1's step 2(i), the 770 projection of the
box's interference term. If it is nonzero, the lever is FREE and item 1 closes as MODEL-BUILDING; only if it vanishes
does step 2(ii), the |y|² part, follow. It is decisive in the closing direction and costs about a day. No test in this
round could meet FD T2.

## 1. What the record fixes for this round

**The target** (the coordinator's statement, checked against the record).
- (a) Set the vacuum bit, the sign of η_eff (BP §9.1 item 1, l.1230: "it is the sign of a coupling, η_eff"). In SO(10)
  couplings, at the record's identification ζ = 1, η_eff = λ₁₀₅₀ − λ₂₇₇₂ + Δη_thr, with
  Δη_thr = (16ζ²/21) g₄(4g₁ + 16g₂ − 2g₃ + 5g₄) for the reference potential (SO10S l.28–45). The general closed form
  is (1/9)|2+ζ|²(λ₁₀₅₀ − λ₂₇₇₂) + (4/9)|1−ζ|²(λ₄₁₂₅ − λ₂₇₇₂) + Δη_thr (SO10S-R summary item 2).
- **The bit's second channel** [R]. RA's η is a mass-dimension-two coefficient, η‖S‖² (TGT l.70: "η > 0 in η‖S‖², a
  heavier sextet"). In the soldered SO(10) it is m²_S − m²_Δ = 4g₄(a + b)² (SO10S l.43, l.229). The combined tilt is
  τ = η_eff/F(D5) + 2ζ²c_S(m²_S − m²_Δ)/μ², with μ² the carrier's tachyonic mass at matching, and "once g₄ ≠ 0 the
  quadratic term dominates for a carrier light compared with the 54 scale" (SO10S l.60–64; SO10S-R M3).
  - Even with a heavy sextet, D5 against the other orbits inside Δ is a separate quartic condition of free sign
    (SO10S-R S4; SO10S §3.4 post-referee note).
- (b) Fix the matching data: c′, f_X, the X–fermion coupling κ and the scales (SNS §0 item 1; PDA §7). Every
  predictive premise found returns the excluded τ_p; every viable version predicts nothing observable (SNS §0 item 2).
- (c) Pass the entry test: SPEC (K1–K4, J1–J9, R1–R6) with strict K2; BP §9.2's N1–N8 as corrected; FD's axioms
  (FD l.56–71) and its rigidity target T1–T4 (FD l.357–367).

**Rigidity sources already surveyed** [R: FD §9.2, l.371–386]. Of fourteen, two were UNTESTED: row 6, gauge–Yukawa
asymptotic safety, and row 12, bootstrap and positivity bounds ("UNTESTED, low"). FD's own summary (l.40–41) names only
row 6. Test SPS-0 (FD §9.6) then found no gauge fixed point with the bundle's charged scalar, and "no known
non-supersymmetric source compatible with strict K2 makes the bit an output" (FD l.598).
- *29 Oct, post-referee (S5).*
  - *FD row 12 is not screened as a seed here. It bears at most on c′ and f_X, which are derivative operators (the bit
    is the sign of a non-derivative coupling, FD l.384), and its prior is low.*
  - *Another session's unrefereed, uncommitted paper screen of that row is in the working tree at PVS
    (`../positivity_vacuum_scoping_2026-10-29/NOTE.md`), with the verdict "CLOSED on paper as a vacuum selector [I]"
    (PVS §3). This round does not rely on it.*
  - *BP §9.3 lists "gauge–Yukawa asymptotic safety with the full (10,1,3)" among OA's untested gaps (BP l.1340). Seed 1
    (§3.1) closes only the SO(10)-phase version with an elementary 54; the PS-level item is untouched.*

**The building blocks, as the record has them.**
- **The signature transition** [R: ST §3.3 table, l.190–196]. Along the pencil contour the stabiliser is so(10) at
  θ = 0, so(6) ⊕ so(4) in the interior and so(6,4) at θ = π. On the geometric slice it is so(9,1), so(5) ⊕ so(3) and
  so(6,4); on the tetrad contour it is 45-dimensional throughout. The pencil diverges for θ > π/3 once momenta enter, in
  every covariant gauge scanned (ST l.40–50). The geometric (6,4) slice is never a limit of convergent contours
  (ST l.43–44; ST §4.3). The per-k physical quotient is (6,0) at every θ (CC §0, KO table).
- **Wick rotation.** For a Euclidean base at λ = −½ the DeWitt fibre is (9,1) (ST §6, "The restatement already says
  (9,1)/so(9) for a Euclidean base"). It is definite only for λ > −¼ (design report Fact 4, corrected 25 Oct), or with
  the conformal mode rotated, which is the contour (GHP) prescription.
- **The soldered SO(10)** [R: SOL L1–L7]. Φ = σG⁻¹σᵀ in 1 + 54, confined to inertia (6,4), forces PS × D. Do not
  re-propose a σ kinetic term, the GL-invariant Φ kinetic term, or T as a Higgs without a scale (SOL l.445–448).
- **Positivity** [R: NNC §8, Theorem 2, l.322–336]. Only Sym² with (6,4), or a Lorentz-trivial definite bundle
  (ordinary SO(10) on ℝ¹⁰), passes.
- **Containing structures** [R]. GraviGUTs (CGB row 14, l.68–71; design report §4D, l.82–90); the (7,7) total space
  (14D §A, l.10–26); IKKT, content match CLOSED and branes OPEN-GENERIC (CGB row 16, l.75).

## 2. The cheap checks (`working/cr_checks.py`)

| part | what it checks | result |
|---|---|---|
| A0–A1 | the 126 on Λ⁵ℂ¹⁰; its blocks by k = \|I ∩ {0..5}\|: sextet k ∈ {1,5}, (15,2,2) k ∈ {2,4}, decuplets k = 3; Casimir 25 (L-normalisation) | PASS |
| A2 | θ = diag(1₆, −1₄) per block: +1, −1, +1; j_L = 0, ½, {0, 1}; so θ = (−1)^{2j_L}. D5 is an SU(2)_R triplet | PASS |
| B1 | C_X = −Σ_X L_X² over the 24 generators L_ab, a ≤ 5 < b: 20, 14, 12 (L) = 10, 7, 6 (T(10) = 1); Σ dim·C_X = 1680 | PASS |
| B2 | control: H₃(Φ₀) splits sextet from decuplets by 4(a + b)², at three (a, b) (SO10S l.43) | PASS |
| B3 | C_X(T) = 7 + ¼H₃(sign Φ₀), with H₃(sign Φ₀) = (12, 0, −4) per unit norm on (sextet, (15,2,2), decuplets), i.e. twice SNS-R's (+6, 0, −2) | PASS |
| C1 | the traceless Φ₀ under the contraction map: 126 part 0, 126̄ part (k − 3)(a + b) | PASS |
| C2 | the holomorphic 54 channel ⟨Σ, D_Φ Σ⟩_sym per block: 2\|k − 3\|(a + b); zero on the decuplets | PASS |
| D | the X-vector threshold as an equivalent g₄; the combined tilt τ against S1's shift | table in §3.4 |
| E1 | the 54's one-loop ratio equations at b₀ = 0 (SNS-R r5's polynomials), minimised independently: min_r max_x β̂ = +2.2709 at r = (0.355, 0.628) | PASS (record: +2.2709) |
| F1 | c′ from the Goldstones above M_X | −0.0022 (Λ = 4πM_X/g) and −0.0053 (Λ = M̄_Pl), against the +0.018…+0.031 needed |
| G | the MacDowell–Mansouri single-coupling relation | 1/g² ~ 10¹²⁰ with the reduced Planck mass (corrected; the script's line, 2.6 × 10¹²¹, used Λ/M_Pl² with the non-reduced M_Pl: `cr_postref.py` P1) |
| H1–H2 | 54 ⊗ 126 by Brauer–Klimyk, and the share each irrep takes of Φ̃₀ ⊗ Σ_b per block | 126̄ + 1728 + 4950; shares in §3.4 |

**The one-loop formula behind D** [A]. In Landau gauge, MS-bar, the vector term is
V = (3/64π²) Σ m⁴(ln m²/μ₀² − 5/6), with M²_AB = g²Σ†{T_A, T_B}Σ added to the 54's M_X² on the 24 X generators. To
first order in Σ only the X diagonal enters, so
δm²_b = (3g²/16π²) M_X² (ln(M_X²/μ₀²) − ⅓) C_X(b). With C_X = 7 + ¼H₃(sign Φ₀) and M_X = g(a + b), this is a universal
shift plus g₄^eq H₃(Φ₀), with g₄^eq = (3g⁴/16π²)(ln(M_X²/μ₀²) − ⅓), at any a, b. μ₀ is the scale at which the
126–54 couplings are SO(10)-universal (g₄(μ₀) = 0). Under a momentum cutoff Λ the X-mass-dependent part of a vector
loop is −M_X² ln(Λ²/M_X²) per X generator, and the Λ² part is universal (∝ C₂(126)). So the block dependence, and its
sign at leading log, are the same in both readings.
- *29 Oct, post-referee (M3, m9).*
  - *The referee rederived δm²_b by exact diagonalisation of the full mass matrix and finite differences, in MS-bar,
    DR-bar and a cutoff, at a ≠ b, with a mixed-block control [C: referee rc1 (b), 24 block checks].*
  - *The finite part is scheme-dependent: ln(M_X²/μ₀²) − ⅓ in MS-bar, − 1 in DR-bar and + 0 with a cutoff. The sign
    flips at μ₀ = 0.846, 0.607 and 1.0 M_X, so within a factor of about 1.6 of M_X the sign is a finite part. Above
    about 1.6 M_X the log exceeds the spread of the scheme constants and decides in any scheme [C: cr_postref P2].*
  - *Two facts, not one. The leading-log coefficient is scheme-independent because it is a one-loop β-function
    coefficient. The Casimir identity C₂^PS + C_X = C₂^SO(10) (trivial: the generators split into PS + X) is what
    makes a cutoff's Λ² term universal above M_X.*
- *29 Oct, post-referee: new labelled checks.* *`working/cr_postref.py` (8/8): P1 MacDowell–Mansouri with the reduced
  Planck mass (m2); P2 the three schemes (M3); P3 RO's boundary (M3); P4 blind data on the 54's own quartics (S2); P5
  the 1728's needed coupling (M1, m1); P6 the Li sign inside Δ under S1 (S3). `working/cr_yukawa_144.py` gains a
  post-referee part, the Sym²/Λ² split of 144 ⊗ 144 (m4, M2).*

## 3. The ideas

Each entry gives what it would fix, the mechanism, the record that bears on it, the screen, a cheap first kill test
(with its outcome where run here), a prior, whether it is new, and a grade. The screen is collected in §4.

### 3.1 Seed 1: gauge–Yukawa asymptotic safety in the SO(10) phase

- **What it would fix.** Every coupling of the SO(10) phase as a function of g at an interacting UV fixed point,
  including λ₁₀₅₀ − λ₂₇₇₂ and g₄, so (a) at M₅₄; and through the fixed-point values of the X sector, (b).
- **Mechanism.** Litim–Sannino type: lose asymptotic freedom (b₀ < 0) with extra fermions; Yukawa couplings to
  gauge-singlet scalars balance the two-loop gauge term [L: Litim–Sannino, arXiv:1406.2337, as FD §9.5 read it; the
  conditions are Bond–Litim's, arXiv:1608.00519, Eur. Phys. J. C 77 (2017) 429, abstract checked].
- **Fermion content and strict K2** [A].
  - Strict K2 requires c = −1 on every fermion (K2f, SPEC l.97–98, stated for G_PS). In Spin(10) terms that allows
    fermions only in spinorial representations: 16, 16̄, 144, 560, … [I; cf. SO10S §6]. Tensor fermions (10, 45, 54)
    and gauge singlets are excluded.
  - Losing asymptotic freedom with the soldered content (b₀ = 34/3 for the full soldered content; SNS l.93,
    l.129–137) takes five vector-like 16 ⊕ 16̄ pairs (b₀ = −2). A gauge-singlet Yukawa source does exist for
    vector-like pairs, a singlet matrix H_ij ψ_iψ̄_j (16 ⊗ 16̄ ∋ 1), and it is strict-K2-compatible. SNS-R S6's
    "16 × 16 holds no gauge-singlet Yukawa source" holds for chiral 16s only.
- **First kill test: run here, and it fires** [R; C: E1; A].
  - At any interacting gauge fixed point β_g = 0. The 54's quartic ratios r = λ/g² then obey β̂(r) = 0, which is the
    b₀ = 0 case of SNS-R r5's equations F_i = β̂_i + 2b₀r_i.
  - r5 has, at b₀ = 0, no real root, and min_r max_x (F₁ + xF₂) = +2.2709 > 0, so no fixed point "for ANY portals"
    (`../soldering_numbers_scoping_2026-10-29/working/referee_checks/r5_taf54_truncated_output.txt` l.26).
    Recomputed independently here: +2.2709 at r = (0.355, 0.628).
  - Portals add positive-semidefinite terms, and the 54 has no Yukawa coupling to the 16s (16 ⊗ 16 = 10 + 120 + 126,
    16 ⊗ 16̄ = 1 + 45 + 210; SNS-R l.66–67).
  - So at one loop in the quartic betas, **no perturbative interacting UV fixed point of the SO(10) phase exists with
    the elementary soldered 54**, whatever the gauge fixed point and the fermion content. The SNS reading of r5
    covered asymptotic freedom; the b₀ = 0 entry covers asymptotic safety too [I].
  - Limit: the margin is +2.27 against λ² coefficients of order 100. Two-loop quartic terms, suppressed by α*, could
    matter only at a fixed point that is not weakly coupled.
- **Residue.**
  - (i) A 54 Yukawa needs new spinorial fermions, the 144 first (T(144) = 34, SNS-R l.77–78; the soldered content
    plus one Weyl 144 gives b₀ = −34/3, SNS §0 item 4).
  - (ii) The non-linear Gr(6,10) sector, with no elementary 54 (§3.11).
  - (iii) The gauge fixed point itself is doubtful. The 126 (T = 35) dominates the two-loop scalar term, and SPS-0
    found no gauge fixed point with a gauge-charged Yukawa source (FD l.559–568).
- **Screen.** K2: passes for spinorial extras. R1: passes. R2: the 126 part runs through fermion boxes (Trap 2's
  named case; SNS-R S2(b)). R5: clause 1 could pass only through (i). S4: generic SO(10) model building. N8 ("no
  supersymmetric or asymptotically free rigidity") is extended here to asymptotic safety in the SO(10) phase, for the
  soldered content.
- **Prior** for a surviving number: under 1 %. **New:** yes, the b₀ = 0 reading of r5 as a no-go at every gauge
  fixed point. **Grade: CLOSED** for the soldered content [R + C]; residue MODEL-BUILDING.
- *29 Oct, post-referee (S5).* *The referee confirmed the no-go at one loop: r5 at b₀ = 0 has no real common root (the
  resultant's roots are complex), its minimax is +2.2709, and the dual-cone portal argument holds on [1/10, 73/90]
  [C: referee rc3 (a)]. Its premises are one-loop quartic betas, an elementary 54 with r5's two quartics, and no 54
  Yukawa. It is the SO(10)-phase version only: BP §9.3's "gauge–Yukawa asymptotic safety with the full (10,1,3)"
  (BP l.1340), at PS level, is untouched.*

### 3.2 Seed 2: one graviGUT coupling

- **What it would fix.** A relation between M_Pl and M_U, or α_U, from a single coupling of Spin(3,11) ⊃ Spin(3,1) ×
  Spin(10) with the soldered copy.
- **Record** [R].
  - GraviGUTs are "not the fibre; 'dead/empty' as soldering"; graviweak versions predict charged spin two (CGB row 14,
    l.68–71; BP l.511).
  - BF, Cartan and MacDowell–Mansouri are CLOSED-BY-RECORD (GBM A4, l.59). In P3 a Stelle–West compensator, with a
    MacDowell–Mansouri-like kinetic choice, makes the coset vectors auxiliary; "consistent but empty" is P3's verdict
    on gauged SO(6,4) with that compensator (P3 l.46–52, l.118–150).
  - The non-compact generators: a Yang–Mills term for a non-compact group is indefinite on them, which is Trap 1 as a
    theorem (BP NG-G3, l.262–266, with the Yang–Mills sentence at l.265–266; "Trap 1 as a theorem" heads BP §2.3,
    l.534), and door H9 shows the norm sign cannot be removed by a redundancy, for vector multiplets too (H9N §0
    item 1).
  - *29 Oct, post-referee (S4): those two results are stated for so(6,4), not so(3,11).*
    - *H9N's theorem needs q even, so that θ lies in K (H9N l.22). It names the uncovered case, "neither θ nor −θ in
      K, that is, p and q both odd" (H9N l.33–34), which is how GR escapes. so(3,11) has p = 3 and q = 11, both odd:
      exactly that case. BP NG-G3 is stated for so(6,4) (BP l.265–266).*
    - *So the ghost point is stated here generically: the Killing form of so(3,11) is indefinite on its 33 non-compact
      generators [A]. A GR-type redundancy escape for (3,11) is not excluded by the record.*
    - *The grade stands on the MacDowell–Mansouri relation, R6 and K1.*
  - Coleman–Mandula is H7's content (FD §8.3). H7's massive σ branch is CLOSED (Test FPS; FD l.311).
- **New checks** [A, L].
  - **MacDowell–Mansouri form.** Its single coefficient is −3/(2GΛ) [L: Wise, arXiv:gr-qc/0611154, Class. Quantum
    Grav. 27 (2010) 155010, the MacDowell–Mansouri section read on ar5iv; MacDowell–Mansouri, Phys. Rev. Lett. 38
    (1977) 739, as P3 l.147 cites it]. Read as one coupling for the gravitational and internal curvature-squared terms,
    1/g² ~ (3/4)M̄_Pl²/Λ ~ 10¹²⁰, so g ~ 10⁻⁶⁰ [C: cr_postref P1; referee rc3 (b). Corrected: the first text had
    3 × 10¹²¹ and 10⁻⁶¹, from Λ/M_Pl² with the non-reduced M_Pl]. One coupling is therefore excluded. Two couplings are
    not a unification.
  - **Yang–Mills form.** tr(F ∧ ⋆F) for the full connection gives the Lorentz block a Riem² term. Modulo Gauss–Bonnet,
    Riem² = 4Ric² − R², so b/a = −¼, not R6's −½ (SPEC l.404–416). R6 fails wherever the term matters, and the Killing
    form of so(3,11) is indefinite on its 33 non-compact generators, so a Yang–Mills term gives them the ghost sign
    [A].
- **Screen.** K1 fails as worded (an SO(10) completion gives up the separated reading); R1 fails in Yang–Mills form;
  R6 fails; R3's relation is excluded in MacDowell–Mansouri form.
- **Cheap kill test:** the two lines above, done. **Prior:** under 1 %. **New:** the 10⁻⁶⁰ relation and the R6 failure
  of the Yang–Mills form are new as statements. **Grade: CLOSED** [R + A].

### 3.3 Seed 3: analytic matching across the signature transition

- **What it would fix.** c′ and f_X (the SO(10)-universal kinetic term continued to the Lorentzian side), or η_eff's
  sign through cross-irrep effects.
- **Three findings** [R, A, C].
  1. **The SO(10) end is a contour representative, not a background** [R]. On a classical Euclidean background at
     λ = −½ the soldered sector has inertia (9,1), so SO(9) (ST §6; restatement). SO(10) at θ = 0 belongs to the pencil
     and tetrad contours (ST l.190–196), i.e. to the conformal-mode rotation of the fluctuation integral. The pencil,
     the only representative running from so(10) to so(6) ⊕ so(4), diverges past π/3 once momenta enter, in every
     covariant gauge scanned (ST §6, l.517–518; the divergence is in the shift and trace sectors only, ST l.40–42; the
     gauge caveat is l.47–50). The convergent tetrad contour has stabiliser SO(10) at every θ (ST l.51–53 and the
     l.196 table) and keeps F_θ = e^{iθ/2}E (ST l.220); it converges on [0, π) and ends on V₊ ⊕ iV₋ (ST l.353, l.360).
     So the continued Φ stays proportional to 1 and never reaches PS [I: ST never mentions Φ; this step is the note's
     inference]. No convergent path connects a Euclidean SO(10) phase to the Lorentzian PS sector [I].
  2. **On the pencil the continuation of Φ is a global phase** [A]. F_π = iL (ST l.118), so Φ_π = −iΦ_L. Any analytic
     SO(10)-invariant function f(Φ) continues to f(−ia)P₊ + f(ib)P₋, the tensor structures already present at the
     Lorentzian end. Reality of the continued action then forces f₆ = f₄, i.e. c′ = 0, only at a = b (the majorant
     condition Φ² ∝ 1, SNS-R S4). That is SNS's P-tr branch, which returns the excluded matching (SNS §0 item 2). The
     Goldstones' own running then makes c′ negative (§3.11). f_X stays free for sums of terms.
     - *29 Oct, post-referee (S7): the reality sentence above assumes f even and real-analytic (for odd f the
       continued term is imaginary), and it reads backwards. What is shown: for real-analytic even f, f₆ = f(ia) and
       f₄ = f(ib) are both real, and c′ = 0 (f₆ = f₄) holds at a = b, which is the P-tr branch (and only there when
       f(ix) is monotone in x). The consequences drawn in this item are unchanged.*
  3. **The unitary trick cannot touch the arena at tree level** [C: A2; A on R]. θ = diag(1₆, −1₄) acts on SO(10)
     tensor representations as (−1)^{2j_L}. That is H9N's statement that θ is the SU(2) centre on bosons (H9N §0
     item 1). The arena, (10̄,1,3) ⊕ (6,1,1), has j_L = 0. So every field it sources at tree level, including the 54's
     singlets, (20′,1,1) and (1,3,3), is θ-even, and the θ-odd fields (the X vectors, the (15,2,2), the bidoublet) are
     never sourced linearly. This confirms the coordinator's check for the cross-irrep effects: η_eff on the arena is
     unchanged by the continuation. A change can enter only through loops of θ-odd fields with flipped norms, which is
     Trap 1 (R1) and door H9.
- **A constructive variant: "SO(10) is the isometry group of the rotated Euclidean fibre".** If σ is an isometry onto
  the GHP-rotated Euclidean form, the Lorentzian Φ is an involution of inertia (6,4), Φ² = 1 [A]. This is SNS-R S4's
  majorant normalisation, now derived, and with item 2 it gives c′ = 0. But by item 1 the same rotation continued along
  the convergent contour gives no PS at all. The variant is internally inconsistent unless the pencil is declared
  physical.
- **Screen.** It uses the closed contour line only as structure. R1 is at stake in any norm flip; the variant fails
  K1 (separated reading) and returns J7's excluded branch.
- **Cheap kill test:** the three findings, done. **Prior:** under 1 %. **New:** findings 2 and 3 as stated, and the
  inconsistency of the variant. **Grade: CLOSED** [R + A + C].

### 3.4 Seed 4, with the coordinator's candidate: a boundary condition plus running

**The candidate** (the coordinator, from SO10S-R S1 and M3). Something above M₅₄ makes the 126 quartic universal (a
single invariant); one-loop SO(10) gauge loops then add G = 1750K₁ + 160K₂₁₀ + 40K₇₇₀ to the quartic betas, which
shifts η_eff toward D5 at ζ = 1, √2 and 2 (SO10S-R S1, l.92–111; SO10S l.65–76). The MPP form of the seed, η_eff = 0
at the matching scale plus running, is the same structure with the boundary at M₅₄.
- *29 Oct, post-referee (M3): not the same grade. A boundary at M₅₄ lies inside the window where the X threshold is a
  scheme-dependent finite part (below), and a boundary condition "g₄(μ₀) = 0" is itself scheme-dependent at the order
  of the effect. If M₅₄ < 0.85 M_X (lighter 54 remnants), its MS-bar sign is D5. So the MPP-at-M₅₄ variant is
  UNDETERMINED at one loop: it needs a physical renormalisation condition, and M₅₄/M_X matters.*

**What decides it: the dimension-two channel** [A; C: D].
- The same gauge loops that produce S1's G also produce the 126–54 cross term Tr[M_V²(Φ) M_V²(Σ)]. Its 770 part is the
  coupling g₄ (§2). With g₄ = 0 at the boundary, it is generated with the anti-D5 sign.
- Numbers with the inputs of 14D's "K2" row (1/α_U = 37.3, M_X = 1.35 × 10¹⁵ GeV, m_R = 4.518 × 10¹³ GeV; 14D B2,
  l.147). That "K2" is a content label, the full Sym²(16) menu with parity (14D l.67), not SPEC's strict K2, and the
  row is EXCLUDED by τ_p (1.4 × 10³² yr), so the numbers are illustrations. All entries are MS-bar, Landau gauge, at
  leading log:

| boundary μ₀ | g₄^eq | (m²_S − m²_Δ)/M_X² | (m²₍₁₅,₂,₂₎ − m²_Δ)/M_X² | (m²_S − m²_Δ)/m_R² | S1: 24c | dimension-two term of τ | τ |
|---|---|---|---|---|---|---|---|
| 0.5 M_X | +2.3 × 10⁻³ | +0.027 | +0.0067 | +24 | — | — | — |
| M_X | −7.2 × 10⁻⁴ | −0.0085 | −0.0021 | −7.6 | 0 | −7.6 | −7.6 |
| 10 M_X | −1.1 × 10⁻² | −0.13 | −0.032 | −113 | +0.060 | −113 | −113 |
| 10¹⁷ GeV | −1.9 × 10⁻² | −0.23 | −0.057 | −204 | +0.111 | −204 | −204 |
| M̄_Pl | −3.3 × 10⁻² | −0.39 | −0.098 | −350 | +0.194 | −350 | −350 |

  - τ in the SO10S-R M3 form at ζ = 1, with F(D5) ≈ 1 and μ = m_R. The ratio of its two terms,
    σ′(m²_S − m²_Δ)/(Q₂η_eff), is independent of F. At the three boundaries above M_X it is about −300 for
    Q₂ = (m_R/g)², and about −1800 in the table's normalisation, so the conclusion does not depend on how the carrier's
    vev is normalised [A].
    - *29 Oct, post-referee (m5): lead with the F-free sign. At the radial minimum μ² = 2F Q₂, so
      sign(τ) = sign(η_eff + ½(m²_S − m²_Δ)/Q₂), with no F. The ratio of the two terms is −304 to −319 at
      Q₂ = (m_R/g)² (−903 to −947 at Q₂ = m_R², and −1806 to −1895 in the table's normalisation) [C: referee rc1 (e)]:
      about ×300 at a fixed carrier vev. F(D5) ≈ 1 lies outside SO10S-R S2's unitarity bound (λ ≤ 0.099), so the τ
      column holds in this normalisation only; its signs and the ratio do not depend on it.*
  - The sign flips only for a boundary below 0.846 M_X, i.e. without any SO(10)-phase running.
    - *29 Oct, post-referee (M3): 0.846 M_X is the MS-bar crossover. With the full mass matrix the splitting at a
      boundary equal to M_X is −1.15 × 10⁻² (MS-bar), −3.45 × 10⁻² (DR-bar) and 0 (cutoff), in units of the vev, and
      the crossover is 0.846, 0.607 and 1.0 M_X [C: referee rc1 (b); cr_postref P2]. So the μ₀ = M_X row
      (g₄ = −7.2 × 10⁻⁴, τ = −7.6) is MS-bar only: DR-bar gives −2.2 × 10⁻³ and −22.9, a cutoff gives 0 and 0. The
      leading log, and so the sign, is scheme-independent for boundaries above about 1.6 M_X; within a factor ~1.6 of
      M_X it is a scheme-dependent finite part.*
    - *29 Oct, post-referee (m1): RG improvement. Solving 16π² dg₄/dt = 6g⁴ − 135g²g₄ with running g (b = −34/3)
      gives, before the finite part, g₄ = −0.0124 at μ₀ = 10 M_X (leading log −0.0099), −0.0279 at 10¹⁷ GeV (−0.0186)
      and −0.0654 at M̄_Pl (−0.0323) [C: referee rc1 (d); the M̄_Pl value reproduced in cr_postref P5]. The sign is
      robust beyond leading log: under blind data the only one-loop inhomogeneous term in β_g₄ is the gauge one, since
      the scalar terms are homogeneous in g₄ and singlet portals feed only the singlet (Schur). The upper D5 threshold
      is then about 0.066, not 0.033.*
    - *29 Oct, post-referee (m9): in the μ₀ = M_X row the dimension-two finite part is kept while the quartic
      channel's own X threshold is dropped (S1 = 0). Given the dominance this is immaterial.*
- *29 Oct, post-referee (S1): the premise is not a consistent vacuum for long logs [C: referee rc1 (f)].*
  - *G(D5) = 45 Q₂² exactly, so S1's +24c = 45 × (8/15)c checks. It is the largest value of G/Q₂²: 200 random 126
    directions give 17–19. So the same running that favours D5 lowers the D5 quartic most: F(D5) = λ_UV − 45c.*
  - *SO10S-R S2's singlet-channel bound gives λ_UV ≤ 8π/254 = 0.099. Then F(D5) < 0 at M_X for Λ > 7.7 M_X at leading
    log. Resummed with the U(126) λ² term (520) and the anomalous dimension (−150g²), the bound is Λ > 12.5 M_X; the
    discriminant is negative, so F falls toward the infrared at every F.*
  - *Resummed F(D5) at M_X: +0.0086 for Λ = 10 M_X, −0.094 at 10¹⁷ GeV and −1.0 at M̄_Pl. Even the note's non-unitary
    λ_UV = 1 gives −0.11 at M̄_Pl.*
  - *So the 10¹⁷ GeV and M̄_Pl rows have no stable carrier quartic at matching: the premise fails on stability before
    the sign question. That strengthens the grade. With a unitary universal quartic the premise is consistent only for
    Λ ≲ 8–12 M₅₄ (here M₅₄ = M_X), and those rows, and "in the quartic channel it works" (§0 item 3 as first
    written), carry that qualifier.*
- **The threshold term** (SO10S-R M3's other piece). With g₁ = g₂ = 0 and g₄ = g₄^eq(M̄_Pl), Δη_thr runs from −0.046 to
  +0.055 as the norm portal g₃ runs over [−1, 1], against S1's +0.194 [C: D]. Its sign follows g₃, which is free. It
  competes with S1 only in the quartic channel, which τ does not weigh.

**Answers to the coordinator's five questions.**
1. **What could make the UV boundary natural?**
   - (α) Gravity-blind Planck data: gravitational effects see the norm only (BP §9.1 item 1; NC N5). They give a
     universal 126 quartic, but by the same token no joint 126–54 invariant: g₄(M̄_Pl) = 0, while the norm products g₁,
     g₂, g₃ are free. That is the table's last row: anti-D5.
     - *29 Oct, post-referee (S2): does blindness cover the 54's own self-couplings? The record states it for the
       carrier's orbit ("De Sitter and gravitational effects see the norm only", BP l.1244–1245; NC N5, l.53) and does
       not say whether it covers the 54's non-norm quartic l₂ tr Φ⁴. The record cannot decide it, so both cases:*
       - *If it does, l₂ vanishes at M̄_Pl and its +60g⁴ term (r5 output l.6–7) drives it negative at once. Run at one
         loop to M_X, l₂ = c₄ is −0.52 to −0.78 there for l₁(M̄_Pl) from 1 down to 0, and negative at every scale on
         the way [C: cr_postref P4]. SOL L3 (c₄ < 0: "no interior local minimum", SOL l.211) then removes the soldered
         vacuum, exactly as in (β). So (α) is killed by the vacuum too, and with S1 the "anti-D5" of the last row is
         never reached.*
       - *If it does not, the reason would be that the 54's sector is kinematic: its inertia (6,4) is Sylvester's (SOL
         L2), so its potential belongs to the soldering rather than to data that gravity sees [I]. That exemption
         attaches to the 54's own couplings. It does not protect g₄, which multiplies (Φ̃Φ̃)₇₇₀(Σ̄Σ)₇₇₀, a non-norm
         structure of the carrier, and that is what blindness sets to zero. (α) then stands as graded, with S1's
         qualifier on the last row.*
   - (β) A flat asymptotic-safety boundary, with every quartic zero. This also fixes g₃ (generated), but it kills the
     soldered vacuum: r5's 16π²β_{l₂} contains +60g⁴, so l₂ (the trΦ⁴ coupling) runs negative and L3 leaves no
     interior minimum (SOL l.210–212) without SOL §3.3's barrier. Radiative breaking then happens just below the
     boundary, which misses m_R by 1.9 × 10⁵ (QGB §4, as SNS §1 quotes it, l.211) [R; A].
   - (γ) A larger accidental symmetry. No Hermitian symmetric space has isotropy SO(10) × U(1) and tangent space 126
     (it would need a simple group of dimension 298, and there is none), so gauge–Higgs cannot supply a U(126). The
     Sp(32)/U(16) coset is the whole menu 10 ⊕ 126 and is U(16)-blind (§3.9) [A].
   - (δ) A pre-geometric or graviGUT phase. No record construction supplies a 126 quartic (§3.2, §3.6 here).
   - So no natural source of universal data fixes g₄ > 0. The natural ones fix g₄ = 0, and then the sign is anti-D5.
     - *29 Oct, post-referee (M3, S1): for boundaries above about 1.6 M_X; nearer M_X the sign is a finite part. With a
       unitary universal quartic, a boundary beyond about 8–12 M₅₄ leaves no stable carrier (S1 above).*
2. **Could the 54–126 couplings be fixed in the UV too?** Only g₄ = 0 (blind data), or every coupling zero (flat
   data), and the second destroys the soldered vacuum. Gauge loops see only the traceless part Φ̃ of Φ, so they
   generate no cubic g₁, and g₂, g₃, g₄ only in the combination that depends on Φ̃ [A]. Under blind data the free norm
   portals at Λ therefore keep the threshold sign free (through g₃), while the dimension-two sign is fixed, and
   anti-D5.
3. **The net sign as a function of L = ln(Λ/M₅₄):** τ(L) ≈ 24c(L)/F + Δη_thr(L; g₃)/F
   − (3g²/4π²)(2L + ⅓)(M_X/m_R)²·(normalisation of order 1), with g₄(Λ) = 0. For a light carrier it is dominated by
   the last term except where 2L + ⅓ is close to zero, and it is negative for every L > −⅙. With a tree-level g₄(Λ) the
   bit is
   sign(g₄(Λ) − (3g⁴/16π²)(2L + ⅓)): FREE, with a positive threshold of 7 × 10⁻⁴ (L = 0) to 3.3 × 10⁻² (Λ = M̄_Pl).
   - *29 Oct, post-referee (M3, m1): these are MS-bar, Landau gauge, leading log. "Negative for every L > −⅙" is the
     MS-bar crossover (0.846 M_X). The L = 0 end, 7.2 × 10⁻⁴, is a scheme-dependent finite part (2.2 × 10⁻³ in DR-bar,
     0 with a cutoff) [C: cr_postref P2]. With RG improvement the M̄_Pl end is about 0.066 [C: referee rc1 (d)].*
4. **Against the record's PS-level tilt** (RO §0; BP §9.1 item 2).
   - S1 is the SO(10)-phase analogue of RO's POSITIVE mass-independent tilt, quartic and small (RO l.29–51). With a
     long SO(10)-phase log its leading term should keep that sign in both readings [I].
   - RO's −0.377 under a positive momentum cutoff is carried by the PS-level Λ² gauge term, −0.414 at Test M (RO
     l.90–91; "the orbit tilts to E (the Λ² Casimir term)", RO l.356). That term is ∝ C₂^PS(b)Λ² and lifts the
     decuplets, whose PS Casimir is the largest (13, against 5 for the sextet and 11 for the (15,2,2), L-normalised)
     [C: B1].
   - In an SO(10) completion C₂^PS(b) + C_X(b) = C₂^SO(10) = 25 on every block [C: B1]. Above M_X the Λ² term is
     therefore universal, and the same block dependence reappears as the X threshold −C_X(b)M_X² ln(Λ²/M_X²) (§2),
     which lowers the sextet. So the completion makes the mass channel anti-D5 in the mass-independent reading too.
     RO's POSITIVE mass-independent value would correspond to an SO(10)-universal boundary at or below about 0.85 M_X
     [I]. RO's U(8)-symmetric boundary sits at Λ = 22 m_R (RO l.51), below M_X ≈ 30 m_R for 14D's K2 row.
     - *29 Oct, post-referee (M3): this bullet holds only for completion boundaries above M_X. RO's own boundary,
       22 m_R = 0.74 M_X (RO l.50–51), lies in the scheme-dependent window. Read as an SO(10)-universal boundary it
       gives the D5 sign in MS-bar (g₄ = +6.0 × 10⁻⁴; the referee's +5.8 × 10⁻⁴ rounds 22 m_R to 0.74 M_X) and anti-D5
       in DR-bar (−8.4 × 10⁻⁴) [C: cr_postref P3]. "About 0.85 M_X" above is the MS-bar crossover.*
   - RO's PS-level decuplet–sextet split in the mass-independent reading is a field rescaling that cancels at the vacuum
     (RO l.54–60). The X threshold is an additive M_X² term and does not cancel.
   - The record's TGT l.81 lists "a scheme-dependent sextet–decuplet mass split" as not a source. That concerns the
     PS-level split; the X threshold's leading log does not depend on the scheme.
     - *29 Oct, post-referee (M3): for a universality boundary well above M_X. Within a factor ~1.6 of M_X the X
       threshold is itself a scheme-dependent finite part.*
5. **New to the record?** The dimension-two X threshold, the identity C_X = 7 + ¼H₃(sign Φ₀) and the isolation lemma
   are new [C, A]. SO10S §6 lists "one-loop matching at M₅₄" as not covered, and the post-hoc S1 statement leaves the
   770 coupling's running out. S1, M3 and m3 (the sextet's holomorphic mass) are the SO10S referee's.

**Is it allowed under FD's axioms?** [R: FD l.66–71; I] A boundary condition that fixes a coupling's value is of the
rigidity type that axiom 4 admits ("by fixing couplings rigidly"). The strict multiple-point form, exact degeneracy of
D5 and E, would not select at all: it leaves the two vacua degenerate and hands the choice to history (the record's
Test M uses MPP for the top, not for an orbit; FD §9.2 row 5). So the admissible form is the one graded here, blind or
universal data at a UV scale plus running, and it fixes a value with the anti-D5 sign.

**Grade.** The coordinator's candidate and seed 4: **KILLED by sign** under universal-blind data (anti-D5 at leading
log for every boundary above 0.85 M_X); **FREE** with a declared tree-level g₄. **Prior** that a natural UV structure
fixes g₄ above the threshold: about 1 %. **Proposed record line** in §7.
- *29 Oct, post-referee (M3, S1, S2): the grade, restated.*
  - ***KILLED by sign** under universal-blind data for boundaries above about 1.6 M_X in any scheme (the crossover is
    0.85 M_X in MS-bar, 0.61 M_X in DR-bar and 1.0 M_X with a cutoff).*
  - ***UNDETERMINED** at one loop within a factor ~1.6 of M_X, which includes the MPP form at M₅₄: it needs a physical
    renormalisation condition, and M₅₄/M_X matters.*
  - ***FREE** with a declared tree-level g₄.*
  - *With a unitary universal quartic the premise is consistent only for Λ ≲ 8–12 M₅₄; beyond that the D5 quartic turns
    negative at matching. If blindness also covers the 54's own tr Φ⁴, the soldered vacuum is lost as well.*
  - *The prior is unchanged.*

### 3.5 Seed 5: discrete or topological rigidity

- **What it would fix.** A quantised level fixing a coupling, or anomaly matching fixing content across SO(10) → PS.
- **Wess–Zumino levels on Gr(6,10)** [A]. A 4D Wess–Zumino term on G/H needs a closed invariant 5-form, i.e.
  H⁵(G/H; ℝ) ≠ 0. Gr̃(6,10) = SO(10)/(SO(6) × SO(4)) has rank H = 3 + 2 = 5 = rank G, and for an equal-rank symmetric
  space the real cohomology lies in even degrees. So there is no Wess–Zumino term, and no level. The θ-like terms
  available (from H⁴, e.g. p₁ of the tautological bundle, or Tr F sign Φ F̃) are topological and do not enter η_eff,
  g₄ or c′.
- **Anomaly matching** [A; R]. SO(10) and PS have no perturbative gauge anomaly on the 16; each family has four SU(2)_L
  doublets, so no Witten anomaly; the record's Test B7.1 (gauged parity) passes, "B7.1-OK", and the result is "generic
  to any so(10)-embeddable LR-PS model" (`../counting_route_2026-10-27/NOTE.md` l.331–334). With nothing to match,
  matching fixes nothing.
- **Record.** "Topology projects, never selects": FD §9.2 row 10 reads "a filter, not a selector" and row 11
  "topology projects and never selects" (l.382–383); `../topology_2026-09-25/TOPOLOGY_AND_BEYOND.md` l.381 has
  "topology projects, it does not select". Defects of the first breaking step are absent (SOL L7, l.252–258).
- **Screen.** Filters only (FD axiom 4: "not by consistency"). **Cheap kill test:** done. **Prior:** about 0. **New:**
  the equal-rank argument as stated. **Grade: CLOSED** [A + R].

### 3.6 Seed 6: pre-geometric condensation

- **What it would fix.** Gravity and the (6,4) split from one condensate of a single-coupling theory (BF/Plebański or
  four-fermion), with η_eff's sign set by Fierz coefficients of one operator.
- **Record** [R].
  - Joint emergence: spinor gravity is MODEL-BUILDING (K-b). "No paper read computes, or even poses, the orientation of
    an internal condensate" (JE l.121–127).
  - BF, Cartan and MacDowell–Mansouri: CLOSED-BY-RECORD (GBM l.59). Sakharov and NJL induction: DEAD inside the
    construction, MARGINAL as extensions (CGB row 18). Composite PS vectors: DEAD (Test HLS). Compositeness overshoots
    in every instance tested (JE l.75–76).
- **Why a single coupling does not help** [I]. Fierz rearrangement of one four-fermion operator fixes the channel
  strengths. But the orbit is then chosen by the condensate's effective potential, which is a fermion functional
  (Tr log of 1 + M†M/k²). That is R2's named case (Trap 2), expected to prefer the spread, and on the strict-K2 linear
  arena such functionals are U(8)-blind (BP l.1234–1236).
- **Screen.** R2 fails; S4 generic; K2 needs no gauge-neutral constituent fermion. **Cheap kill test:** the R2
  argument. **Prior:** under 1 %. **New:** no. **Grade: CLOSED-BY-RECORD / MODEL-BUILDING.**

### 3.7 Added: a heavy SO(10) adjoint scalar exchange

- **What it would fix.** The quartic-channel sign, through a structure whose sign is fixed by health.
- **Mechanism** [A; R].
  - Tree exchange of a healthy heavy scalar is attractive: integrating out a 45 with cubic coupling μ₃·45·(Σ̄Σ)₄₅
    adds −(μ₃²/2M₄₅²)K₄₅ for either sign of μ₃.
  - Per unit K₄₅, η_eff = −6/35 (SO10S, channel values), so the contribution is +(3/35)μ₃²/M₄₅² > 0.
  - In PS terms the 45 holds (15,1,1) + (1,1,3) but no (15,1,3), the one piece with the opposite sign in
    η_eff = c₁ + c₃/2 − (3/2)c₁₃ (`../vacuum_bit_loop_2026-10/iterations/ITER_04.md` l.420–426, as the SO10S protocol
    §0.2 and the kappa note §0 quote it). So the sign holds for any splitting of the 45 by the 54.
  - The 45 does not generate g₄ at tree level: 45 ⊂ Λ²(54), so a 45·Φ·Φ coupling vanishes for a single Φ.
- **Record.** "Sign-free but declared": heavy (1,1,3) or (15,1,1) exchange gives the Li sign automatically (TGT l.82–83;
  Test J). The kappa note: with the (15,1,3) absent the pattern is +3/2, and the γ = 0 window then needs a declared
  double trace (`../kappa_group_theory_2026-10-29/NOTE.md` §2, l.43 and l.48–49; its §0, l.16, quotes the η_eff
  formula used above). The minimal non-supersymmetric SO(10) uses a 45 [L: Bertolini–Di Luzio–Malinský,
  arXiv:0912.1796, Phys. Rev. D 81 (2010) 035015, abstract checked]. The soldering supplies no linear 45 image (SNS §0
  item 5.3).
- **Why it does not decide** [A]. It acts in the quartic channel only, and §3.4 shows that the dimension-two channel
  decides τ. It also leaves the Li sign inside Δ declared (SO10S-R S4).
- **Screen.** K2: passes (a boson with c = +1). R5: no reduction (μ₃ and M₄₅ declared). S4: generic. N3: passes.
  N4: the Li sign stays declared.
- **Cheap kill test:** the τ dominance above. It is also part of shortlist item 2. **Prior:** about 2 %. **New:** the
  SO(10) statement (no (15,1,3) in the 45, so positive for any splitting). **Grade: MODEL-BUILDING.**

### 3.8 Added: the 770-channel lever, a heavy partner coupled to Φ·Σ

- **What it would fix.** The dimension-two sign, with g₄ > 0 induced in a sign-fixed way.
- **Mechanism** [A; C: H].
  - A healthy heavy multiplet χ_R coupled linearly to (Φ ⊗ Σ)_R gives, at tree level, −|y|²‖P_R(Φ₀ ⊗ Σ)‖²/M_R². It
    lowers each 126 block by the share P_R takes of Φ̃₀ ⊗ Σ_b.
  - 54 ⊗ 126 = 126̄ + 1728 + 4950 [C: H1]. The shares on (sextet, (15,2,2), decuplets) are:

    | R | T(R) | sextet | (15,2,2) | decuplets | effect |
    |---|---|---|---|---|---|
    | 126̄ | 35 | 0.111 | 0.028 | 0 | lowers the sextet: anti-D5 |
    | 1728 | 672 | 0.095 | 0.238 | 0.286 | lowers the decuplets most: D5 |
    | 4950 | 2695 | 0.794 | 0.734 | 0.714 | lowers the sextet most: anti-D5 |

  - The 126̄ shares follow (k − 3)², as the isolation lemma says. By completeness some other channel had to favour the
    decuplets; it is the 1728.
  - *29 Oct, post-referee (m3): every share is affine in C_X: 126̄ (C_X − 6)/36, 1728 (12 − C_X)/21 and 4950
    (150 + 5C_X)/252 [C: referee rc2 §3]. So every Φ̃²|Σ|² effect is a universal shift plus one number times C_X, the
    "770 channel" is one parameter, and the (15,2,2) always sits a quarter of the way. The isolation lemma is a Schur
    fact, true for every PS-singlet 126 → 126̄ map (§0 item 2).*
- **The kill** [C; A]. A 1728 scalar at M_X raises SO(10)'s b by T/6 = 112 (real; the 1728 is self-conjugate) or 224
  (complex). That puts the Landau pole at ln(μ/M_X) ≈ 2.3 or 1.1. A fermionic 1728 is a tensor representation, which
  strict K2 forbids. So the one sign-fixed tree-level D5 lever leaves perturbation theory within a factor of 3 to 10 of
  M_X.
- *29 Oct, post-referee (M1): the kill assumes M_1728 = M_X, and the grade is revised.*
  - *Placement. The pole sits at e^(1.1 to 2.3) × M_1728, not near M_X. A complex 1728 keeps SO(10) below its one-loop
    pole up to M̄_Pl for M_1728 > 5.85 × 10¹⁷ GeV = 0.24 M̄_Pl (a real one for M_1728 > 1.41 × 10¹⁷ GeV =
    0.058 M̄_Pl). At M_1728 = M̄_Pl/2, 1/α(M̄_Pl) = 26.1 (complex); at M̄_Pl/10, 9.8 (real) [C: referee rc2 §6;
    cr_postref P5].*
  - *Size. Its tree exchange is exactly a g₄-type term, since the 1728 shares are (12 − C_X)/21 on every block:
    g₄(1728) = (12/5)/21 · |y|²/M² = 0.114 |y|²/M² in SO10S's normalisation [C: referee rc2 §3]. Against the X
    threshold from a blind boundary at M̄_Pl it needs |y| > 0.54 M at leading log. With m1's gauge-only RG
    improvement, whose anomalous dimension enhances the tree-level piece about ×5 on the way down to M_X, it needs
    |y| > 0.35 M at M_1728 = M̄_Pl/2 and 0.45 M at 0.35 M̄_Pl [C: cr_postref P5; the 1728's own loops above M are not
    included]. A perturbative cubic coupling suffices.*
  - *Sign. It is sign-fixed only for a complex 1728 χ charged under U(1)_Σ (Σ → e^{iα}Σ, χ → e^{iα}χ), which forbids
    χ†(ΦΣ̄)_1728. The 1728 is self-conjugate, so that coupling is otherwise allowed. A real 1728, or both couplings,
    adds a holomorphic ΣΣ mass on the sextet and the (15,2,2) (none on the decuplets, by Schur), which lowers their
    lowest components.*
  - *U(1)_Σ is a declared symmetry. Nothing in the record imposes it: SO10S's potential has U(1)_Σ-breaking κ couplings
    (κ₁, κ₂, κ₃ and κ I₄; SO10S §2), which blind data set to zero but nothing forbids. Whether the Yukawa sector
    respects it is not examined here.*
  - *Checked against the record before grading [R; I].*
    - *Strict K2 (SPEC l.95–101): a scalar in a Spin(10) tensor has c = +1, so K2b holds; a fermionic 1728 stays
      excluded.*
    - *R5 (SPEC l.398–403): both clauses fail. The multiplet, its mass, its coupling and U(1)_Σ are declared, so the
      count goes up; a multiplet near M̄_Pl predicts nothing that generic PS does not.*
    - *N4 (BP l.1300–1304): its first two clauses concern fermion-induced functionals in `thm:lock`'s class and
      functionals of spec D_F; a tree-level bosonic exchange is neither. Its last clause, "the Li sign and the light
      doublet stay declared", holds here: the 1728 adds no Σ⁴ term at tree level, so the Li sign inside Δ and the
      carrier's quartic stability (§3.4, S1) still need their own source, and the light doublet is not touched.*
  - ***Revised grade: KILLED at M_X; MODEL-BUILDING (sign-fixed D5) for a complex, U(1)_Σ-charged 1728 at
    M ≳ 0.24–0.5 M̄_Pl with |y| ≳ 0.5 M.***
- **Record.** None: the isolation lemma and the channel table are new. The holomorphic sextet mass is SO10S-R m3.
- **Screen.** K2: passes for a boson. R1: passes. R5: the 1728 is declared. S4: generic. Control: lost (Landau pole).
- **Prior:** under 1 % as a perturbative mechanism. **New:** yes. **Grade: KILLED** as a perturbative lever [C]. A
  strongly coupled sector supplying 1728-type states is MODEL-BUILDING.
- *29 Oct, post-referee (M1): control is lost only for M_1728 near M_X; it is kept up to M̄_Pl for a complex 1728 above
  0.24 M̄_Pl. The grade is the revised one above: KILLED at M_X, MODEL-BUILDING (sign-fixed D5) near the Planck scale.
  The full screen row is in §4.*

### 3.9 Added: Sp(32)/U(16) gauge–Higgs, the menu as a coset

- **What it would fix.** The 126 and 10 potential through higher-dimensional gauge symmetry: tree quartic ∝ g²,
  one-loop potential finite.
- **Mechanism** [A]. sp(32) = Sym²(ℂ³²) = u(16) ⊕ Sym²(16) ⊕ Sym²(16̄), and under Spin(10) ⊂ SU(16), Sym²(16) = 10 ⊕ 126:
  the whole Dirac menu per family (SPEC K3, l.167) is the coset. This is the SO(10) lift of NC §2.3's Sp(16)/U(8).
- **Two kills** [A].
  - (sp(32), u(16)) is a symmetric pair, so [A₅, A₆] ∈ u(16) and the tree potential is a U(16) moment map, blind to the
    bit, as NC §2.3 found for Sp(16) (NC l.128–131).
  - Spin(10) cannot be the unbroken group. Its centraliser in Sp(32) is a U(1) (16 and 16̄ are inequivalent), and the
    centraliser of that U(1) is U(16). Orbifold or Wilson-line breaking by inner automorphisms (Sp(32) has no outer
    ones) leaves the centraliser of the twist group, which contains U(16). Breaking U(16) → Spin(10) needs a declared
    4D Higgs. The same holds for NC's "orbifold down to U(8) and then PS".
- **Record.** X79, gauge–Higgs grand unification: "nothing new"; X26, the Hosotani one-loop energies, "dead" on the
  holonomy sectors (O14 l.112–114).
- **Prior:** about 0. **New:** the coset identification and the centraliser argument. **Grade: KILLED** [A].
- *29 Oct, post-referee (m10(b)): a related coset, for completeness. su(10) = so(10) ⊕ 54, so SU(10)/SO(10) has
  tangent space exactly the 54 (compare GL(10)/O(6,4), the inertia-(6,4) cone). It is a gauge–Higgs or sigma-model
  origin for the soldered 54. It cannot fix g₄: the 126 lies outside su(10), and a universal kinetic term returns
  c′ = 0 (P-tr) [A; referee m10]. Low prior; not screened further.*

### 3.10 Added: higher-spin rigidity with an internal factor

- **What it would fix.** All couplings: higher-spin symmetry fixes interactions with no supersymmetry, and it evades
  Coleman–Mandula and Weinberg–Witten on AdS₄.
- **Mechanism** [L, secondary; I]. Konstein–Vasiliev's higher-spin algebras admit matrix (Chan–Paton) factors,
  u(m) ⊕ u(n), o or usp, and are supersymmetric only for m = n [L: Konstein–Vasiliev, Nucl. Phys. B 331 (1990) 475,
  as summarised in arXiv:1208.6019 and 1207.4485; snippets only]. The spin-two fields then sit in the adjoint of the
  matrix factor, so the theory has massless internally charged spin two: a candidate for H7's non-local row, which FD
  §8.4 lists "UNTESTED, with no candidate".
- **Strict K2** [I]. hu(16, n|4) with Spin(10) ⊂ SU(16) puts the fermions in (16, n̄), spinorial, and the bosons in the
  adjoints, tensorial. So K2 can hold, which corrects a quick kill drafted here.
- **Why it gives no numbers here** [I]. The internal gauge algebra is the whole u(16) ⊕ u(n), so the 10 and 126 are not
  separated. The rigidity holds only in the unbroken phase on AdS₄. Breaking higher-spin symmetry to reach a
  flat-space or de Sitter low-energy theory is where couplings become free, as in the tension of string theory.
- **Screen.** K1 fails (no separated PS bundle); J9 (Λ > 0) fails for unbroken AdS₄; R5: nothing fixed survives the
  breaking.
- **Prior:** about 0. **New:** yes (no "higher-spin" or "Vasiliev" in the record). **Grade: MODEL-BUILDING / CLOSED as
  a source of numbers.** It does give H7's non-local row a named candidate.

### 3.11 Added: the gauged Gr(6,10) sigma model and the matching data

- **What it would fix.** (b): c′, f_X and κ, which are exactly the gauged Gr(6,10) sigma model's dimension-four
  operators (SNS-R M4), at an ultraviolet fixed point.
- **Perturbative check: the sign is wrong** [C: F1; A].
  - With the 54 non-linear (Φ² = c², SNS-R S4), only the eaten (6,2,2) of the 54 runs above M_X. A real (6,2,2) adds
    2/3 to b₄ and 1 to b_L; the complete 54 adds 2 to each.
  - Running down from equal couplings at Λ gives 1/α₄ − 1/α_L = −(1/3)L/2π at M_X, so c′ = −0.0022 (Λ = 4πM_X/g) to
    −0.0053 (Λ = M̄_Pl).
  - The audit needs c′ = +0.018 to +0.031 (PDA §0 item 4). So any premise that sets c′ = 0 high up (P-tr, Euclidean
    analyticity, a Grassmannian ultraviolet) is pushed further onto the excluded side by the sector's own running.
- **Literature** [L: Fabbrichesi–Percacci–Tonero–Zanusso, arXiv:1010.0912, Phys. Rev. D 83 (2011) 025016, abstract
  checked]. The gauged SU(N) sigma model has a Gaussian gauge fixed point and a non-Gaussian fixed point for the
  Goldstone coupling, in a two-derivative truncation. The dimension-four X-sector operators are not covered.
- **Screen.** Habit A (a truncation-dependent fixed point); K1 fails as worded; R5 could pass only non-perturbatively.
- **Cheap kill test:** the one-loop sign, done; the non-perturbative question is shortlist item 3. **Prior:** about 1 %.
  **New:** yes. **Grade: OPEN, low** (non-perturbative only).

### 3.12 Added: the σ-composite 126 as the D5 direction

- **What it would fix.** D5 as a forced value: SNS §2 B′ found that Lorentz-invariant 5-forms on V give a 126 ⊕ 126̄
  composite of σ, and left open "whether the forced 210 or 126 values can preserve colour, or land on the SM".
- **Kill** [A]. D5 is the 126-image of a pure spinor, i.e. of an orthogonal complex structure J on E. If
  Λ⁵σ(ω₅) were pure, σ would pull J back to a complex structure on V invariant under the Lorentz group, since ω₅ is.
  But V = (0,0) ⊕ (1,1) under the Lorentz group, whose commutant is ℝ ⊕ ℝ, so no J with J² = −1 exists. This is the
  record's "no Lorentz-covariant (canonical) spacetime datum gives J" (`../../RESULTS_2026-09-16_tests.md` l.96, l.129,
  as `../../INDEX.md` l.26 lists it) for this composite.
- **Prior:** 0. **New:** the argument for this composite. **Grade: CLOSED** [A].

### 3.13 Added: a larger containing group (E8)

- **What it would fix.** One structure containing Lorentz × SO(10), as in the author's third building block.
- **Kill** [L]. No real form of E8 contains a "Theory of Everything" subgroup with the required chiral content
  [L: Distler–Garibaldi, Commun. Math. Phys. 298 (2010) 419, arXiv:0905.2658, abstract checked]. Spin(3,11) and
  Spin(7,7) are §3.2 and 14D §A.
- **Grade: CLOSED** [L].

## 4. Screen

Columns: strict K2 (SPEC l.95–161); K1, the separated reading; R1 Trap 1; R2 Trap 2; R5 the input count (both clauses,
SPEC l.398–403); R6 (SPEC l.404–431); S4 genericity; N1–N8 (BP §9.2); FD axioms 1–5 (FD l.56–71).

*29 Oct, post-referee (m7): K1 fails as worded for every SO(10)-phase idea, as SNS already records (SNS l.625, l.734),
so the K1 column carries no information inside this round.*

| idea | K2 | K1 | R1 | R2 | R5 | R6 | S4 | N1–N8 | FD axioms | grade |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 GY-AS, SO(10) phase | spinorial extras only | fails | passes | fails (126 boxes) | only via 144 | — | generic | N8 extended | 2 ok, 4 ok (rigidity), 5 no | CLOSED; residue MB |
| 2 graviGUT coupling | passes | fails | fails (YM form) | — | MM relation excluded | fails (YM form) | — | — | 1 fails (K1) | CLOSED |
| 3 continuation | passes | fails | at stake | — | returns the excluded branch | — | — | N3 unchanged | 3 ok in spirit | CLOSED |
| 4 boundary + running | passes | fails | passes | passes (gauge loops) | sign anti-D5, or FREE | — | generic SO(10) | N4: the sign is a reading-independent anti here | 4: fixes a value, the wrong one | KILLED / FREE |
| 5 topology | passes | — | — | — | nothing fixed | — | — | — | 4 fails (filter) | CLOSED |
| 6 condensation | needs charged constituents | — | — | fails | no | — | generic | N5 | 2 conflict | CLOSED / MB |
| 7 heavy 45 | passes | fails | passes | passes | no (declared) | — | generic | N3 passes, N4 declared | 5 no | MB |
| 8 1728 lever | passes (boson) | fails | passes | passes | no | — | generic | — | control lost | KILLED |
| 9 Sp(32) GHU | passes (32 fermions) | fails | passes | — | — | — | — | N5 (blind) | — | KILLED |
| 10 higher spin | can pass | fails | evaded on AdS | — | lost in breaking | — | — | — | J9 fails | MB / CLOSED |
| 11 Gr(6,10) AS | passes | fails | passes | — | wrong sign at one loop | — | semi-specific | — | Habit A | OPEN, low |
| 12 σ-composite 126 | — | — | — | — | — | — | — | — | — | CLOSED |
| 13 E8 | — | — | — | — | — | — | — | — | — | CLOSED |

*29 Oct, post-referee: rows revised, the table above kept as first written.*
- *Row 2 (S4): its R1 entry rests on the indefinite Killing form of so(3,11), not on H9N, whose theorem needs q even;
  a GR-type redundancy escape for (3,11) is not excluded by the record. The grade stands on MacDowell–Mansouri, R6
  and K1.*
- *Row 4 (M3, S1, S2): KILLED by sign for boundaries above about 1.6 M_X; UNDETERMINED at one loop nearer M_X and in
  the MPP form at M₅₄; FREE with a declared g₄. With a unitary universal quartic the premise is stable only for
  Λ ≲ 8–12 M₅₄. Its N4 entry ("a reading-independent anti") holds for completion boundaries above M_X.*
- *Row 8 (M1): KILLED at M_X; MODEL-BUILDING (sign-fixed D5) for a complex, U(1)_Σ-charged 1728 at M ≳ 0.24–0.5 M̄_Pl
  with |y| ≳ 0.5 M. Control is lost only near M_X. Its full row is the last column below.*

*29 Oct, post-referee (S5): full rows for the shortlist (§6 items 1–3, and item 4, the 1728). The criteria are SPEC's
K1–K4, J1–J9, R1–R6 (R5 with both clauses), BP §9.2's N1–N8, FD's rigidity target T1–T4 (FD l.357–365) and FD's
axioms 1–5 (FD l.56–71). For item 1, R2 (SPEC l.388–391) and N4 (BP l.1300–1304) are the controlling entries [R; I].*

| criterion | item 1: 144 ⊕ 144̄ box | item 2: Li sign inside Δ | item 3: Gr(6,10) UV fixed point | item 4: complex 1728 near M̄_Pl |
|---|---|---|---|---|
| K1 (separated reading) | fails as worded (SO(10) phase) | fails as worded | fails as worded | fails as worded |
| K2 (strict) | passes: the 144 is spinorial, c = −1 [I: SO10S §6's Spin(10) reading of K2] | passes (no new fields) | passes (bosons only) | passes: a scalar in a Spin(10) tensor, c = +1; a fermionic 1728 stays excluded |
| K3 (one 16 per family, the menu) | chiral content unchanged (a vector-like pair); adds declared heavy fermions and Yukawas outside the menu | unchanged | unchanged | unchanged; adds a declared boson outside the menu |
| K4 (λ = −½) | untouched | untouched | untouched | untouched |
| J1–J9 | aims at J3 (the bit) | aims at J3 | aims at J7 (τ_p) through the matching data | aims at J3 |
| R1 (Trap 1) | passes (healthy fermions) | passes | passes (compact coset) | passes (healthy scalar) |
| R2 (Trap 2) | **fails, controlling**: "a fermion box in the running … expect the spread vacuum" | passes (gauge loops) | passes (bosonic) | passes (tree-level bosonic exchange) |
| R3 (relation implied) | none | none | c′ > 0 against τ_p (PDA §0 item 4) | none |
| R4 (SM calibration) | no SM analogue | the PS analogue is RO's POSITIVE mass-independent tilt | no SM analogue | no SM analogue |
| R5, clause 1 (count down?) | fails: the multiplet, M₀, y_Φ, y₁–y₄ and a selection rule are declared | fails: needs a declared g₄ > g₄^crit and the declared universal premise | could pass only non-perturbatively (c′, f_X, κ fixed) | fails: the multiplet, M, y and U(1)_Σ are declared |
| R5, clause 2 (beyond generic PS?) | nothing | nothing | τ_p, if c′ were fixed | nothing (a multiplet near M̄_Pl) |
| R6 | no curvature-squared terms | none | none | none |
| N1–N3 | consistent: the bit is a coupling's sign (g₄'s) | consistent | do not bear (matching data) | consistent |
| N4 | **controlling**: the box is a fermion-induced functional, and N4's first clause (no Li sign from such a functional without a ghost, `thm:lock`) is the record's form of Trap 2; whether the box lies inside `thm:lock`'s stated class is not checked here [I]; the Li sign and the light doublet stay declared | consistent with its bosonic-loop clause; the light doublet stays declared | does not bear | does not bear on a tree-level bosonic exchange; the Li sign and the light doublet stay declared |
| N5 | passes (the 54 Yukawa sees the orbit) | passes | does not bear | passes |
| N6–N8 | do not bear; no supersymmetric or AF rigidity used | do not bear | do not bear | do not bear |
| T1 (one scale, no free parameter) | fails (M₀ and the Yukawas) | fails (λ_UV, Λ, the declared g₄) | could pass at a fixed point | fails (M, y) |
| T2 (fixes what generic LR-PS leaves free) | fails: a pass makes the sign a content and phase choice | fails: at most pins the bit to the declared sign of g₄ | only through c′, never the bit | fails: the sign follows the declared content |
| T3 (strict K2) | passes | passes | passes | passes |
| T4 (axioms 1–5) | fails (axioms 3–5) | fails (axiom 5) | Habit A; axiom 5 only through c′ | fails (axioms 3–5) |
| FD axioms 1–5 | 1 except K1; 2 ok (declared QFT); 3 no (local); 4 no (not rigid); 5 no | 1 except K1; 4 a boundary value, of the wrong sign unless g₄ is declared; 5 no | 1 except K1; 3–4 a Planck-scale fixed point would qualify; 5 only through c′ | 1 except K1; 3 no; 4 no; 5 no |
| grade | MODEL-BUILDING expected (FREE generically, M2) | answered for the named coefficient (+32c); remainder open, low | OPEN, low (literature) | MODEL-BUILDING (sign-fixed D5) |

## 5. What "it" would have to be [I]

The round sharpens the target in four ways. Each is a statement about the constructions tested.
1. **The bit lives in the 770 channel.** For a light carrier the dimension-two splitting decides, so a rigid structure
   must fix sign(g₄) at M₅₄ above a positive threshold (7 × 10⁻⁴ to 3.3 × 10⁻²), and separately the Li sign inside Δ.
   Fixing the 126 quartic alone, which SO10S-R S1 does, is not enough.
   - *29 Oct, post-referee (M3, m1, S3): the threshold is MS-bar at leading log. Its L = 0 end is a scheme-dependent
     finite part (2.2 × 10⁻³ in DR-bar, 0 with a cutoff), and with RG improvement the M̄_Pl end is about 0.066. Under
     the universal premise the Li-sign coefficient inside Δ that SO10S-R S4 names is fixed, +32c on the D5 side; what
     remains there is an X2-type Hessian check on the Δ orbit (§6 item 2).*
2. **The sign-fixed effects are almost exhausted, and they point the wrong way.**
   - Tree exchange of healthy fields: 126̄ and 4950 anti-D5; 1728 D5, but with a Landau pole.
   - Gauge loops: D5 in the quartic channel, anti-D5 in the mass channel, and the mass channel wins.
   - The holomorphic 54 channel: anti-D5.
   - Scalar loops: sign-free (products of portal couplings).
   - What is left is fermion boxes (|y|⁴, sign fixed by group theory and not computed), with Trap 2's prior against.
   - *29 Oct, post-referee.*
     - *(M1) The 1728's Landau pole kills it at M_X only. A declared complex, U(1)_Σ-charged 1728 at M ≳ 0.24–0.5 M̄_Pl
       keeps SO(10) perturbative and is a sign-fixed D5 lever: MODEL-BUILDING (§3.8).*
     - *(M2) The fermion boxes are not sign-fixed. A vector-like 144 ⊕ 144̄ has four 126 Yukawas, and the rephasing
       invariants Re(y₂y₃M₀*²) and Re(y₁y₄M₀*²) enter the one-loop Σ̄Σ term with no fixed sign (§6 item 1). FREE
       generically, with R2 against.*
     - *(m10(a)) One more sign-free case: a heavy 770 scalar exchanged in the t-channel, (ΦΦ)₇₇₀(Σ̄Σ)₇₇₀. Its sign is
       the product of its two couplings.*
     - *(M3) "Gauge loops: anti-D5 in the mass channel" holds for boundaries above about 1.6 M_X.*
3. **The matching runs the wrong way too.** The soldered sector's own Goldstone running drives c′ negative, so a
   structure that also wants τ_p viable must supply c′ ≈ +0.02–0.03, or the light extras, from outside the sector
   (PDA §7).
4. **So a new framework would have to supply, under strict K2:**
   - (i) a D5-favouring, sign-fixed source for the 770 channel that keeps SO(10) perturbative, or a non-perturbative
     sector that provides one (1728-type states, for instance);
   - (ii) a reason for the Li sign inside Δ;
   - (iii) a positive c′, or the split spectrum, for proton decay.

   Rigidity in the FD sense (T1–T2, FD l.357–365) would mean (i)–(iii) follow from a structure with no continuous free
   parameter beyond one scale. None of the thirteen ideas here supplies more than one of the three, and none supplies
   (i) perturbatively.
   - *29 Oct, post-referee (M1): a declared complex 1728 just below M̄_Pl supplies (i) perturbatively, at the price of
     a declared multiplet, mass, coupling and U(1)_Σ (MODEL-BUILDING). So (i) asks for such a source without a
     declared multiplet near the Planck scale, and none of the ideas here supplies that.*

## 6. Ranked shortlist, and the first test

All three are open in the record. None has a prior above a few per cent for lowering the input count.

*29 Oct, post-referee (S6): no shortlist item can lower the input count for the bit. Item 4 (the 1728) is added, both
priors are given for each item, and the ranking and the first test are revised at the end of this section.*

**1. The fermion-box lever on the 770 channel.**
- **The question.** Does a vector-like 144 ⊕ 144̄ with Yukawa couplings to the 54 and to the 126 generate, at one loop,
  a decuplet–sextet split of the D5 sign at the soldered vacuum? And can it beat the X threshold of §3.4 with
  perturbative Yukawas?
- **Why it is the one lever left.** Fermion-box contributions are −Tr(M_F†M_F)² ln, so their sign is fixed by |y|⁴ and
  group theory, not by a coupling's sign. The 144 is spinorial, so strict K2 holds. Each Weyl 144 raises SO(10)'s b
  (matter-adds convention, −11.3 for the soldered content) by (2/3) × 34. One Weyl 144 at M_X puts the Landau pole at
  ln(μ/M_X) ≈ 21, far beyond M̄_Pl. A vector-like pair puts it at ln ≈ 6.9, about 10³ M_X ≈ 1.3 × 10¹⁸ GeV, just below
  M̄_Pl, unless the pair is heavier than M_X [A]. It is also the field seed 1's residue (i) needs.
  - *29 Oct, post-referee (M1, M2): neither "the one lever left" nor "fixed by |y|⁴" holds.*
    - *A declared complex 1728 just below M̄_Pl is a cleaner sign-fixed lever (§3.8, item 4 below).*
    - *The box's sign is set by group theory, mass ratios and the rephasing invariants Re(y₂y₃M₀*²) and Re(y₁y₄M₀*²),
      and is sign-fixed only if one coupling of each allowed pair is tuned to zero. Give ψ (144) charge a, ψ′ (144̄)
      charge −a (so that M₀ψψ′ is allowed) and Σ charge c. If ψψΣ* is allowed (c = 2a), then ψ′ψ′Σ has charge
      −2a + c = 0 and is allowed by the same symmetry, abelian or ℤ_n. y₂y₃M₀*² is invariant under every rephasing of
      ψ, ψ′ and Σ, so its phase is physical. The one-loop Σ̄Σ term has a piece linear in Re(y₂y₃M₀*² …), from two
      Dirac-type insertions, and through m_i = M₀ + y_Φφ̃_i it reaches the 770 channel at O(y_Φ²) with no fixed sign,
      unless group theory kills it [A; referee M2].*
    - *Allowing the other pair as well breaks U(1)_Σ, and the loop then also makes holomorphic masses on the sextet
      and the (15,2,2) (anti-D5 for their lightest components). The 16·144·Φ and 16·144̄·(126, 10) couplings add more
      interference.*
    - *So the box is FREE generically, and SPEC R2 names exactly this case: "a fermion box in the running … expect the
      spread vacuum" (SPEC l.388–391). R2 is the controlling prior.*
- **First test** (about a day).
  1. Which Yukawas exist. **Done here** [C: `working/cr_yukawa_144.py`, output alongside]:
     - 16 ⊗ 144 = 45 + 54 + 210 + 945 + 1050;
     - 16̄ ⊗ 144 = 10 + 120 + 126 + 320 + 1728;
     - 144 ⊗ 144 contains the 10, the 126 and the 126̄;
     - 144 ⊗ 144̄ contains the 1, the 54 and the 770;
     - controls: 16 ⊗ 16 = 10 + 120 + 126, 16 ⊗ 16̄ = 1 + 45 + 210, 10 ⊗ 16 = 16̄ + 144.

     So a vector-like 144 ⊕ 144̄ admits a Dirac mass, a 54 Yukawa (144·144̄·Φ, which splits its PS components at the
     soldered vacuum) and 126 Yukawas (144·144·Σ̄ and 144̄·144̄·Σ). The box is well posed without any 1728. The 54 also
     mixes the families with the 144 (16·144·Φ), which the test must keep.
     - *29 Oct, post-referee (m4, M2): a ψψ Yukawa needs the symmetric square, and the list above has two of the four
       126 Yukawas. The post-referee part of `working/cr_yukawa_144.py` gives Sym²(144) = 10 + 126 + 126̄ + 210′ + 320 +
       1728 + 2970 + 4950 (10440; the 210′ is the symmetric traceless (3,0,0,0,0), not Λ⁴) and Λ²(144) = 2·120 + 320 +
       1728 + 3696 + 4312 (10296), in agreement with the referee (rc2 §5). So the 126 and the 126̄ each occur once in Sym²(144), and neither in Λ²(144), and the 54 in neither.
       The four 126 Yukawas are y₁ψψΣ, y₂ψψΣ*, y₃ψ′ψ′Σ and y₄ψ′ψ′Σ*; the 54 couples only as y_Φψψ′Φ, and the Dirac mass
       is M₀ψψ′. The note's pair (144·144·Σ̄ and 144̄·144̄·Σ) is exactly the pair (y₂, y₃) that one symmetry allows
       together.*
  2. The one-loop fermion-box cross term at Φ₀, projected onto the PS blocks of the 126, as the X threshold was here.
     - *29 Oct, post-referee (M2, S6): step 2 is rewritten as two steps, in this order (the specification is at the end
       of this section).*
       - *(i) The 770 projection of the interference term, the part of the one-loop Σ̄Σ term linear in Re(y₂y₃M₀*²) or
         Re(y₁y₄M₀*²). If it is nonzero, the lever is FREE and the item closes as MODEL-BUILDING.*
       - *(ii) Only then, the |y|² part, with one coupling of each allowed pair tuned to zero, against the X threshold.*
- **Kill** if the split has the anti-D5 sign for every Yukawa structure, or if beating 7 × 10⁻⁴ … 3.3 × 10⁻² needs
  |y| > 4π.
  - *29 Oct, post-referee (M2): that condition will not fire, and a "pass" would only show that the sign is a phase or
    coupling choice. The decision is step (i)'s: a nonzero 770 projection of the interference term closes the item as
    MODEL-BUILDING (FREE). The |y| > 4π clause stays for step (ii), with the threshold up to about 0.066 (m1).*
- **Record that bears on it:** R2 (Trap 2's expectation); SNS §0 item 4 (i); §3.4 here.
  - *29 Oct, post-referee (S5): R2 (SPEC l.388–391) and N4 (BP l.1300–1304) are the controlling entries; the full row
    is in §4.*
- **Prior:** about 2 %. A pass would still be MODEL-BUILDING: the bit would become a content choice (a 144), in FD's
  O-iii sense.
  - *29 Oct, post-referee (S6): the 2 % mixed two events. The computation returning a sign-fixed D5 lever: about 1 %,
    since after M2 it will generically return FREE (with a tuned selection rule the sign is a group-theory number, at
    roughly even odds). A lower input count: about 0, since a pass is MODEL-BUILDING (O-iii).*

**2. The Li sign inside Δ under universality plus gauge running.**
- **The question.** With the sextet heavy, is D5 against the other orbits inside the decuplet fixed by S1's gauge shift
  −cG? The relevant entangling coefficient is (4/9)(λ₁₀₅₀ + λ₄₁₂₅ − 2λ₂₇₇₂) in the ζ → 0 limit (SO10S-R S4).
- **Why.** If it is fixed, the bit is reduced to the single declared sign of g₄. That lowers no input, but it pins the
  bit to one coupling.
- **First test** (half a day, with SO10S's construction): the projections of G and of a heavy-45 exchange onto that
  coefficient.
- **Prior:** about 40 % for a D5 sign; about 0 for a lower input count on its own.
- *29 Oct, post-referee (S3): answered by the record.*
  - *SO10S's refereed closed form is η(ζ) = (1/9)|2+ζ|²A + (4/9)|1−ζ|²B, with A = λ₁₀₅₀ − λ₂₇₇₂ and
    B = λ₄₁₂₅ − λ₂₇₇₂. S1's values +24c, (80 − 32√2)c and +64c fix ΔA = 24c and ΔB = 48c exactly, and all three are
    reproduced. The ζ → 0 coefficient named above, (4/9)(ΔA + ΔB), is +32c: the D5 side [C: referee rc1 (g);
    cr_postref P6].*
  - *What remains: the other rank-raising directions inside Δ, an X2-type Hessian check on the Δ orbit (with SO10S's
    construction, about half a day).*
  - *Its premise, a heavy sextet, needs a declared g₄ > g₄^crit, since blind data give a light sextet (§3.4). With a
    unitary universal quartic the premise also holds only for Λ ≲ 8–12 M₅₄ (S1).*
  - *Priors: D5 on the remaining directions, about even [I]; a lower input count, 0 (at most it pins the bit to the
    declared sign of g₄).*

**3. A non-perturbative ultraviolet fixed point of the gauged Gr(6,10) sigma model.**
- **The question.** Does an ultraviolet fixed point fix c′, f_X and κ, with c′ > 0?
- **First test:** literature only. Do functional-RG studies of gauged Grassmannian or chiral sigma models include
  dimension-four gauge–Goldstone operators, and with which signs? Kill if no study goes beyond two derivatives, or if
  the fixed-point c′ has the sign of the one-loop running (§3.11).
- **Prior:** about 1 %. Habit A applies.
- *29 Oct, post-referee (S6): both priors. A controlled fixed point with c′ > 0: about 1 % (Habit A; the referee
  rates this fair). For the bit, none: the item bears on the matching data (c′, f_X, κ) only, so it cannot lower the
  input count for the bit.*

**First test to run: item 1, step 2**, the fermion-box cross term. Step 1 is done here and found the needed Yukawas
without any 1728 (§6 item 1), so the test is well posed.

*29 Oct, post-referee (M1, M2, S3, S6): the revised shortlist, ranking and first test.*

**4. (New, from M1.) A declared complex 1728 just below M̄_Pl.**
- *The lever of §3.8, revised: a complex, U(1)_Σ-charged 1728 at M ≳ 0.24–0.5 M̄_Pl with |y| ≳ 0.5 M (0.35–0.45 M with
  the gauge-only RG improvement) gives g₄(1728) = 0.114 |y|²/M² > 0, the D5 sign, at tree level, with SO(10)
  perturbative up to M̄_Pl. It is the cleaner sign-fixed lever.*
- *Nothing to run: it is MODEL-BUILDING by R5 (a declared multiplet, mass, coupling and symmetry). It does not touch the
  Li sign inside Δ or the carrier's quartic stability (S1).*
- *Priors: a sign-fixed D5 lever, given the declared content, holds [C]; a lower input count, 0.*

**The plain statement** [I]. *No shortlist item can lower the input count for the bit. Items 1 and 4 add declared
content (MODEL-BUILDING, FD O-iii); item 2 at most pins the bit to the declared sign of g₄; item 3 bears on the
matching data only.*

**Revised ranking**, by how directly each item would give a sign-fixed D5 source:
1. *item 4, the complex 1728 near M̄_Pl (sign-fixed given declared content; nothing to run);*
2. *item 1, the 144 ⊕ 144̄ box (FREE expected; its step (i) is the first test);*
3. *item 2's remainder, the X2-type Hessian check inside Δ (premise: a declared g₄ > g₄^crit);*
4. *item 3, the Gr(6,10) fixed point (literature first; matching data only).*

**First test, re-chosen: item 1's step 2(i), the 770 projection of the box's interference term.** *Specified here, not
run.*
- *Why this one [I]. It is decisive in the closing direction: a nonzero result makes the lever FREE and closes item 1 as
  MODEL-BUILDING, which is the expected outcome (about 90 %). It is cheap, about a day. No outcome lowers the input
  count, and no test in this round could meet FD T2 (FD l.359–361). Item 4 needs no test.*
- *Content. ψ ∈ 144 and ψ′ ∈ 144̄ (Weyl), with M₀ψψ′, y_Φψψ′Φ and the four 126 Yukawas y₁ψψΣ, y₂ψψΣ*, y₃ψ′ψ′Σ,
  y₄ψ′ψ′Σ*. The 16·144·Φ and 16·144̄·(126, 10) mixings are set to zero for (i); they only add interference.*
- *Vacuum. At Φ₀ = diag(a 1₆, −b 1₄) the traceless part splits the 144's PS components: Dirac masses
  m_i = M₀ + y_Φφ̃_i, with φ̃_i read off the 54 in 144 ⊗ 144̄.*
- *Quantity. The one-loop (MS-bar) fermion term, ∝ −Tr[(𝓜†𝓜)²(ln(𝓜†𝓜/μ²) − 3/2)], with 𝓜 the Majorana-type mass
  matrix of (ψ, ψ′): diagonal blocks y₁Σ + y₂Σ* and y₃Σ + y₄Σ*, off-diagonal blocks m. Expand to second order in
  Σ and keep the part linear in Re(y₂y₃m*²) and Re(y₁y₄m*²) (two Dirac-type insertions). Expand that to O(y_Φ²) and
  project onto the PS blocks of the 126: by m3 it is a universal shift plus one number times C_X per invariant, so
  the result is two numbers, the sextet–decuplet splitting per unit Re(y₂y₃M₀*²) and per unit Re(y₁y₄M₀*²).*
- *Controls. The decuplet annihilation and the affine-in-C_X structure must come out; the 144's Sym² content and the
  Clebsch tensors are checked against `cr_yukawa_144.py`'s post-referee part; the |y|² part's sign at y₃ = y₄ = 0 is
  reported but not used in (i).*
- *Decision. Either number nonzero: FREE, item 1 closes as MODEL-BUILDING. Both zero by group theory: step (ii), the
  |y|² part with one coupling of each pair tuned to zero, against the X threshold (7 × 10⁻⁴ to about 0.066), with the
  |y| > 4π kill.*

## 7. Limits, and proposed record lines (not applied)

**Limits.**
- One loop throughout §3.4, leading log plus the MS-bar finite part; the carrier's own running below M₅₄ is not added.
  The table uses the K2 numbers (α_U, M_X = M_U) as illustrations. τ's normalisation constant is quoted two ways
  (§3.4) and does not change the sign.
  - *29 Oct, post-referee.*
    - *(m1) Beyond leading log: RG improvement (running g, the gauge anomalous dimension) keeps the sign and enlarges
      |g₄| by ×1.25 to ×2.0. Under blind data the only one-loop inhomogeneous term in β_g₄ is the gauge one. The upper
      D5 threshold is then about 0.066, not 0.033 [C: referee rc1 (d)].*
    - *(M3) The finite part is scheme-dependent: within a factor ~1.6 of M_X the sign is a finite part, and the
      μ₀ = M_X numbers (τ = −7.6, the 7 × 10⁻⁴ threshold) are MS-bar only.*
    - *(m6) "The K2 numbers" are 14D's K2 row, a content label EXCLUDED by τ_p, not strict K2.*
    - *(m5) The F-free sign and the ×300 ratio at a fixed carrier vev are the normalisation-independent statements.*
    - *(S1) The stability bound (Λ ≲ 8–12 M₅₄ with a unitary universal quartic) is the referee's one-loop estimate,
      resummed with the U(126) λ² term and the gauge anomalous dimension only.*
- The decuplet-isolation lemma is for the contraction map. The holomorphic channel and 126̄ partners use it. The 1728
  and 4950 shares are computed separately (H2).
  - *29 Oct, post-referee (m3): this limit is withdrawn. The lemma is a Schur fact, true for every PS-singlet
    126 → 126̄ map and every holomorphic bilinear, and every channel's share is affine in C_X (§0 item 2).*
- *29 Oct, post-referee: further limits of the post-referee checks.*
  - *The 1728's RG-improved coupling bound (cr_postref P5) keeps only the gauge terms of β_g₄; the 1728's own loops
    above its mass are not included.*
  - *The blind-54 case (cr_postref P4) uses r5's one-loop betas for an elementary 54 with two quartics, without
    portals; portals add positive-semidefinite terms and would push c₄ further down.*
  - *The 144 box's first test is specified (§6), not run.*
- Δη_thr uses SO10S's reference potential at a = b = 1, which violates the singlet-channel unitarity bound (SO10S-R S2).
  Rescaling changes its size relative to S1, not the conclusion, since τ does not weigh it.
- The r5 polynomials are SNS-R's. They are re-minimised here, not re-derived.
- [L] items are checked from abstracts, ar5iv text or secondary summaries, as marked. Konstein–Vasiliev's internal
  algebras are from secondary sources only.
- The seed-3 findings rest on ST and CC as recorded. Nothing in the contour line is recomputed or re-proposed.

**Proposed record lines** (for the author; none applied).
- **SO10S §0, after "A natural condition that does fix the sign"** (dated): "The same one-loop gauge running generates
  the 770 coupling, g₄ = (3g⁴/16π²)(ln(M_X²/Λ²) − ⅓) from g₄(Λ) = 0, with the anti-D5 sign for every Λ above 0.85 M_X.
  For a carrier light compared with the 54 scale the dimension-two term then dominates τ, by two to three orders of
  magnitude, so universal-blind UV data give anti-D5 (`../creative_round_so10_2026-10-29/NOTE.md` §3.4)."
  - *29 Oct, post-referee (M3, S1, m5): the line above overclaims near M_X, overstates the dominance, and omits the
    premise's stability. Superseded by: "The same one-loop gauge running generates the 770 coupling,
    g₄ = (3g⁴/16π²)(ln(M_X²/Λ²) − ⅓) in MS-bar from g₄(Λ) = 0, with the anti-D5 sign for every Λ above about 1.6 M_X
    in any scheme (the crossover is 0.85 M_X in MS-bar, 0.61 M_X in DR-bar and 1.0 M_X with a cutoff; nearer M_X the
    sign is a scheme-dependent finite part). For a carrier light compared with the 54 scale the dimension-two term
    then dominates τ, by about ×300 at a fixed carrier vev, so universal-blind UV data give anti-D5. With a unitary
    universal quartic the premise is consistent only for Λ ≲ 8–12 M₅₄; beyond that the D5 quartic turns negative at
    matching (`../creative_round_so10_2026-10-29/NOTE.md` §3.4)."*
- **SNS §0 item 4 (iii) and §4 item 2** (dated): "At any interacting gauge fixed point β_g = 0, so the 54's ratio
  equations are r5's b₀ = 0 case, which has no real root for any portals (+2.27). Gauge–Yukawa asymptotic safety in the
  SO(10) phase therefore needs a 54 Yukawa, i.e. a 144 (`../creative_round_so10_2026-10-29/NOTE.md` §3.1)."
  - *29 Oct, post-referee (S5): the line above should say what it does not touch. Superseded by: "At any interacting
    gauge fixed point β_g = 0, so the 54's ratio equations are r5's b₀ = 0 case, which has no real root for any portals
    (+2.27). Gauge–Yukawa asymptotic safety in the SO(10) phase, with an elementary 54 at one loop, therefore needs a 54
    Yukawa, i.e. a 144. BP §9.3's PS-level item, with the full (10,1,3), is not touched
    (`../creative_round_so10_2026-10-29/NOTE.md` §3.1)."*
- **FD §8.4, H7's non-local row** (dated): "Candidate named: Konstein–Vasiliev higher-spin theories with matrix factors
  carry massless internally charged spin two on AdS₄; rigid only unbroken (`../creative_round_so10_2026-10-29/NOTE.md`
  §3.10)."
- **TGT, "Not a source"** (dated): "The X-vector threshold at SO(10) → PS is not scheme-dependent at leading log; it
  favours a lighter sextet (C_X: 10 against 6)."
  - *29 Oct, post-referee (M3): the line above holds only for boundaries well above M_X. Superseded by: "The X-vector
    threshold at SO(10) → PS is not scheme-dependent at leading log for a universality boundary well above M_X; within a
    factor ~1.6 of M_X it is a scheme-dependent finite part. At leading log it favours a lighter sextet (C_X: 10 against
    6) (`../creative_round_so10_2026-10-29/NOTE.md` §3.4)."*
- *29 Oct, post-referee: all four lines stay proposals; none is applied. The FD §8.4 line is unchanged.*

## 8. Dispositions (29 Oct)

*One independent referee read this note (20:51 version) and its scripts, reran them unmodified (byte-identical
outputs) and wrote its own code: `working/referee.txt`, `working/referee_checks/` (43/43, 18/18, 12/12). Every item is
accepted and none is rejected. One is applied with a modification (S6, the input-count sentence), and one citation
item is partly confirmed rather than changed (m6, the kappa note's §0). Corrections of plain fact were made in place
and are listed here.*

| item | finding | disposition |
|---|---|---|
| M1 | The 1728 "kill" assumes M_1728 = M_X. A complex 1728 above 0.24 M̄_Pl stays perturbative, and its tree exchange is a sign-fixed D5 g₄ (0.114 \|y\|²/M², \|y\| ≳ 0.5 M) if U(1)_Σ forbids χ†(ΦΣ̄)_1728 | Accepted. Checked first against strict K2 (passes), R5 (fails both clauses) and N4 (its clauses do not bear on a tree-level boson; its "stay declared" holds). Regraded: KILLED at M_X; MODEL-BUILDING (sign-fixed D5) for a complex, U(1)_Σ-charged 1728 at M ≳ 0.24–0.5 M̄_Pl with \|y\| ≳ 0.5 M; U(1)_Σ stated as a declared symmetry. Added: the gauge-only RG-improved bound, \|y\| > 0.35–0.45 M (cr_postref P5). §0 items 2, 5, 6; §3.8; §4; §5 items 2, 4; §6 ("the one lever left" dropped; new item 4) |
| M2 | The 144 box is not sign-fixed: four 126 Yukawas and the rephasing-invariant interference Re(y₂y₃M₀*²), Re(y₁y₄M₀*²); FREE generically; R2 names the case | Accepted. The four Yukawas listed; a labelled post-referee part of `cr_yukawa_144.py` gives Sym²/Λ² (its earlier output unchanged); step 2 rewritten as (i) the 770 projection of the interference term (nonzero: FREE, MODEL-BUILDING), (ii) only then the \|y\|² part; R2 stated as the controlling prior. §0 items 2, 6; §5 item 2; §6 item 1 |
| M3 | The near-M_X statements are scheme-dependent finite parts | Accepted. "Above 0.85 M_X" replaced by "above about 1.6 M_X in any scheme (MS-bar 0.85, DR-bar 0.61, cutoff 1.0 M_X)"; τ = −7.6 and 7 × 10⁻⁴ labelled MS-bar (DR-bar −22.9 and 2.2 × 10⁻³; cutoff 0); the MPP form at M₅₄ regraded UNDETERMINED at one loop; the RO sentence restricted to boundaries above M_X (RO's 22 m_R = 0.74 M_X: D5 in MS-bar, +6.0 × 10⁻⁴; anti-D5 in DR-bar); the §7 SO10S and TGT lines superseded with the qualifiers. cr_postref P2–P3. §0, §2, §3.4, §5 item 1, §7 |
| S1 | With a unitary universal quartic F(D5) < 0 at matching for Λ ≳ 8–12 M_X, so the 10¹⁷ GeV and M̄_Pl rows describe no stable carrier | Accepted. Dated bullet in §3.4; qualifier on those rows and on "in the quartic channel it works"; appended to the superseding SO10S line (§7). §0 item 3 |
| S2 | Blindness applied to the 54's own tr Φ⁴ would kill the soldered vacuum, as (β) does | Accepted. The record states blindness for the carrier's orbit and cannot decide the 54's self-couplings, so both cases are given. If it covers them: c₄ < 0 at M_X for every l₁ tested (cr_postref P4), (α) dies with the vacuum. If not: the exemption is the 54 sector's (SOL L2) and does not reach g₄. §0 item 3; §3.4 (α) |
| S3 | Shortlist item 2 is answered by SO10S's closed form: (4/9)(ΔA + ΔB) = +32c, the D5 side | Accepted. The prior replaced by the result (reproduced, cr_postref P6); the remainder named, an X2-type Hessian check on the Δ orbit; its heavy-sextet premise needs a declared g₄ > g₄^crit. §0 items 3, 6; §5 item 1; §6 item 2 |
| S4 | H9N needs q even; so(3,11) has p, q both odd; NG-G3 is for so(6,4) | Accepted. CLOSED kept on MacDowell–Mansouri, R6 and K1; the ghost point stated generically (indefinite Killing form on the 33 non-compact generators); a GR-type escape for (3,11) flagged as not excluded by the record; "(H9N)" dropped from §3.2's Yang–Mills line (in place) and from the §0 table. §4 row 2 |
| S5 | The screen omits K3, K4, J, R3, R4, T1–T4 and most N entries; R2 and N4 control item 1; §1's "the one untested" is wrong; FD row 12 unscreened; BP §9.3's PS-level item | Accepted. Full rows for §6 items 1–4 in §4; §1 corrected in place (rows 6 and 12 were UNTESTED); FD row 12: the referee's line, and a line on PVS (another session's unrefereed, uncommitted screen, "CLOSED on paper as a vacuum selector [I]"; not relied on); BP §9.3's PS-level item stated untouched (§1, §3.1, the superseding SNS line) |
| S6 | The priors conflate two events; item 2 is answered; the complex 1728 is the cleaner lever; re-choose the first test or say none can meet T2 | Accepted, with one modification. Both priors for each item; the 1728 added as item 4 and ranked first; the first test re-chosen and specified (item 1's step 2(i), about a day; not run), and stated as unable to meet FD T2. Modified: "no shortlist item can lower the input count" is stated for the bit, since item 3 (the Gr(6,10) fixed point) bears on the matching data, where the referee itself rates its 1 % prior fair. §0 item 6; §6 |
| S7 | Seed 3's central finding is mis-sourced; finding 2's argument reads backwards | Accepted. Corrected in place: ST l.51–53, l.196 and l.220 for the tetrad contour's SO(10) (l.353 and l.360 for its convergence and end), the Φ step tagged [I], and the "momenta … every covariant gauge" wording sourced to ST §6, l.517–518, with the shift-and-trace scope (l.40–42). Finding 2 restated in a dated note. §3.3; §0 table |
| m1 | RG improvement against the leading log | Accepted. §3.4 note and §7 Limits; the sign is robust; the upper threshold is about 0.066 |
| m2 | The MacDowell–Mansouri number used the non-reduced M_Pl | Accepted. Corrected in place (§2 row G, §3.2, §0 table): 1/g² ~ 10¹²⁰, g ~ 10⁻⁶⁰ (cr_postref P1); `cr_checks.py` part G's printed line is kept as run |
| m3 | The isolation lemma is a Schur fact; every share is affine in C_X | Accepted. §0 item 2; §3.8 note; the "contraction map only" limit withdrawn (§7) |
| m4 | The 144's symmetric square | Accepted. Post-referee part of `cr_yukawa_144.py`: Sym²(144) = 10 + 126 + 126̄ + 210′ + 320 + 1728 + 2970 + 4950, Λ²(144) = 2·120 + 320 + 1728 + 3696 + 4312 (the 210′ is (3,0,0,0,0)); §6 item 1 |
| m5 | τ's normalisation | Accepted. The F-free sign and the ×300 ratio lead (§0 item 3, §3.4 note); "two to three orders of magnitude" replaced in §0 and in the superseding SO10S line |
| m6 | Thirteen citations | Accepted; each checked against its file and corrected in place. JE §2 dropped (§3.4 (δ)); `../../INDEX.md` and the "Lorentz-covariant (canonical)" qualifier with RESULTS l.96, l.129 (§3.12); T(144) = 34 cited to SNS-R l.77–78, and "the soldered content plus one Weyl 144" (§3.1); b₀ = 34/3 as the full soldered content's, SNS l.93, l.129–137 (§3.1); the kappa note's +3/2 and double trace at its §2, l.43 and l.48–49 (§3.7), while its §0 (l.16) does quote the η_eff formula, so §3.7's other citation stands; CGB row 18's "DEAD inside the construction, MARGINAL as extensions" (§3.6); P3's Stelle–West compensator, with MacDowell–Mansouri only as the kinetic choice and "consistent but empty" as the verdict on gauged SO(6,4) (§3.2); BP l.265–266 and l.534 (§3.2); FD rows 10 and 11 in their own words (§3.5); O14's Hosotani item is X26, and the O14 alias added (§3.9, header); SPEC l.97–98 as K2f for G_PS, the Spin(10) list tagged [I] (§3.1); SPEC l.167's "Dirac menu", per family (§3.9); 14D's "K2" as a content label, its row EXCLUDED by τ_p (1.4 × 10³²) (§3.4, §7) |
| m7 | The K1 column carries no information | Accepted. One line above the §4 table |
| m8 | The holomorphic channel lowers only the lower component and needs U(1)_Σ-breaking κ couplings | Accepted. Reworded in §0 item 2, with its absence under blind data |
| m9 | Like for like at μ₀ = M_X; the "because" conflates two facts | Accepted. One clause each (§2 note, §3.4 note, §0 item 3) |
| m10 | Two unmentioned ideas: a heavy 770 scalar in the t-channel; SU(10)/SO(10) | Accepted. One line each (§5 item 2; §3.9), listed in §0 item 5 |

## 9. Files

- `NOTE.md` (this file).
- `working/cr_checks.py`: parts A–H. Self-contained; run with `python -B`. Unchanged after the referee.
- `working/cr_checks_output.txt`: the run recorded here (47/47 pass). Unchanged.
- `working/cr_yukawa_144.py`, with `working/cr_yukawa_144_output.txt`: the Yukawa content of the 16 and the 144 by
  Brauer–Klimyk (step 1 of shortlist item 1). Self-contained; run with `python -B`.
  - *29 Oct, post-referee: a labelled post-referee part at the end (the Sym²/Λ² split of 144 ⊗ 144; m4, M2). The
    script (sha256 7cf9408e…) was rerun and its output regenerated (79b7d947…); the first 828 bytes, the whole earlier
    output, are byte-identical, so the earlier lines are unchanged and the new ones only follow them.*
- *29 Oct, post-referee:* `working/cr_postref.py` (1f59435f…), with `working/cr_postref_output.txt` (beec3d00…): the
  labelled post-referee checks P1–P6 (8/8). Self-contained, ASCII; run with `python -B`.
- *29 Oct:* `working/referee.txt` (c920cfeb…): the referee's report, 3 MUST-FIX, 7 SHOULD-FIX, 10 MINOR. Read-only here.
- *29 Oct:* `working/referee_checks/`: the referee's own code and outputs, read-only here and not imported by the note's
  scripts.
  - `rc_core.py`: its construction (Λ⁵ as a Fock sector, a Krylov-built 126, Casimir-identified PS blocks).
  - `rc1_x_threshold.py`, `rc1_x_threshold_output.txt`, `rc1_console.txt` (43/43): the X threshold in three schemes,
    RG improvement, τ, G(D5), the premise's stability, the Li sign under S1.
  - `rc2_group_theory.py`, `rc2_group_theory_output.txt`, `rc2_console.txt` (18/18): weights, 54 ⊗ 126, shares,
    Schur, Sym²/Λ²(144), Landau poles.
  - `rc3_seeds.py`, `rc3_seeds_output.txt`, `rc3_console.txt` (12/12): r5, MacDowell–Mansouri, θ against j_L, the
    Gr(6,10) Poincaré polynomial, c′, identities.
  - `rerun_cr_checks_output.txt` and `rerun_cr_yukawa_144_output.txt`: the note's scripts rerun unmodified
    (byte-identical to the recorded outputs as they then stood).
