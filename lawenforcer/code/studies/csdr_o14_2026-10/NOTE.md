# Seed O14: coset-space dimensional reduction over N or N3 (28 October 2026)

*The brief (from the parent session, 28 Oct): run seed O14 of the vacuum-bit loop as one pre-registered, refereed
check. Does any embedding of N's isotropy group into a higher-dimensional gauge group supply the scalar currents a
γ = 0 D5 window needs, including a scalar (1,1,3), with the coupling ratios fixed, and fix the sign of η_eff? Kill
conditions: ITER_05 §8's own, then the vacuum line's light-doublet screen.*
- *Frozen before any check was written: `working/O14_FROZEN.txt`, prefix sha256 8578f4d0…dfc3 (witness 20:11:15 on
  28 Oct, in `working/freeze_witness.txt` and the session scratchpad).*
  - *Addendum 1 (N's ℤ₂) was appended at 20:16, before any check was written or run. Its header time "20:40" is wrong,
    and no hash witnessed it (post-referee note N7). Its parity was reversed (N4, §4.3).*
  - *Post-run notes N1–N3 and post-referee notes N4–N8 follow. Nothing above the marker line was edited.*
- *Script: `working/o14_csdr.py`, with `o14_common.py` and `o14_big.py`. Each checks the frozen prefix on import.*
  - *Run 3 is the run of record: 53 PASS, 0 FAIL, 35 s (`working/o14_csdr_run3_output.txt`; JSON
    `o14_csdr_part1.json` and `o14_csdr_part2.json`).*
  - *Run 1 stopped at import (`-I` hides this interpreter's numpy). Run 2 crashed on a vector-length bug in a helper.
    Both logs are kept under names that say so, and the two-line fix is in `dev_fix_after_run2.diff` (N2).*
  - *One post-hoc script (`posthoc_m4_quartic.py`, after run 3) gives exact coefficients used in §4.4.*
- *An independent referee read the note against the record and recomputed every decisive number by other methods
  (`working/referee.txt`; scripts in `working/referee_checks/`). It found 1 MUST-FIX, 5 SHOULD-FIX and 12 MINOR
  items, all accepted (§9). The MUST-FIX reversed Addendum 1's parity. The verdict stands, for a corrected reason.*
- *Committed 29 Oct, together with the closure turn (`../dynamics_blueprint_2026-10/NOTE.md` §9).*
- *Tags: [R] record, [C] computed here (run 3), [C, ref] computed by the referee, [A] short algebra, [L] literature from
  memory, [I] inference.*
- *Aliases (paths from `notes/`):*
  - *VBL = `vacuum_bit_loop_2026-10/`, with its register `working/B_closed_register.txt` (X- and O-numbers);*
  - *BS = `brainstorm_dynamics_2026-09-28/BRAINSTORM.md`; MR = `minimal_rep_2026-10/NOTE.md`;*
  - *BP = `dynamics_blueprint_2026-10/NOTE.md`; NC = `necessary_conditions_2026-10-28/NOTE.md`;*
  - *OA = `obstruction_audit_2026-10-28/NOTE.md`; SU16 = `vacuum_su16_exchange_2026-10/NOTE.md`;*
  - *KKR = `kk_repair_2026-09-27/SYNTHESIS.md`;*
  - *NDK = `../RESULTS_2026-09-27_null_direction_kk.md`; KS = `../RESULTS_2026-10-16_testKS_null_direction_signature.md`.*

## 0. Result

**Verdict: O14 on N is CLOSED-NEW at C2″. No embedding examined puts the vacuum on the D5 orbit.**
- On S⁵ × S³ the vacua are degenerate and blind to the bit ("equivalent").
- On N itself, the twist the record's family needs removes the Majorana carrier ("insufficient"). A trivial twist
  repeats S⁵ × S³.
- N3 relocates the colour half into its ℤ₃ (X68–X69), so N3 is MODEL-BUILDING.
- X167's grade for CSDR as an origin of gauge fields is unchanged.
- **Scope.**
  - General for the exceptional groups, and for classical embeddings in which Pati–Salam acts only through fundamental
    multiplicity spaces: neither has a carrier.
  - Computed for the two small classical carriers, M1 and M2.
  - Inferred [I] for larger classical carriers.

- **Kill 1 fires under the frozen reading, not literally.**
  - *Literally it does not fire.* A (1,1,3) scalar exists (M1, M2; on N it survives the family's twist, §4.3), and
    every coupling ratio is fixed by structure constants.
  - *Frozen reading* (protocol §0). A "current" is a scalar coupled linearly to a bilinear of the carrier. N's
    full-isometry presentation is a product of symmetric spaces, so V has no cubic term at φ = 0 (NO-EXCHANGE, as
    frozen) [A; C].
  - φ = 0 is not a vacuum. At the vacua the currents carry O(1) vevs and every non-Goldstone scalar is heavy, the
    carrier included (§4.1). So ITER_05's exchange picture (a light carrier with heavy, vev-less currents) has no CSDR
    counterpart, and the orbit is decided by the full quartic.
  - *The full quartic.* It is a sum of squares that vanishes exactly on Lie homomorphisms extending the embedding, and
    every extension is exactly degenerate. No embedding examined has D5 alone in its vacuum set.
- **What each class gives** [A; C; C, ref]:

| class | label | why |
|---|---|---|
| exceptional G | NO-CARRIER | G2, F4, E6, E7 fail by dimension. E8 fails by dimension (S⁵) and by the sl₂ bound (S³): at most 55 triplets, where 61 are needed |
| classical G, Pati–Salam acting only through fundamental multiplicity spaces | NO-CARRIER | (10,1,3) needs three fundamental slots and a bilinear has two (theorem A4, check C-1) |
| the small classical carriers M1, M2 on S⁵ × S³ | DEGENERATE, BLIND | the 4D gauge group is larger than Pati–Salam on the carrier (so(16) in M1, s(u(4) + u(12)) in M2); D5 shares a gauge orbit with E-type and charge-breaking points; every extension class is a V = 0 vacuum |
| the same on N | NO-CARRIER with the family's twist; as on S⁵ × S³ with a trivial twist | on N the scalars are the Ad-even part, and the family's twist makes the carrier odd |
| bundle-canonical (Spin(10), the natural embedding; M4) | NO-CARRIER, DEGENERATE | the 4D gauge group is SO(2), so there is no Pati–Salam; three V = 0 classes |
| group-manifold S³ = SU(2)/1 (M5) | DEGENERATE | cubic terms appear, but φ = 0 and every su(2) embedding are V = 0 vacua |
| N3's charge half (M3, the SO(6)-symmetric subfamily; toy) | UNIQUE, charge-conserving | the isometric vacuum of Hom(R², R³) is the isotropic, charge-conserving triplet orbit; the embedding is declared |

- **Also fails.**
  - C3: the embedding is the input. Where CSDR fixes anything (M3's charge half), the declared embedding fixes it, as
    NC §3's [I] expected.
  - C8: healthy CSDR scalars need the declared Riemannian metric on N. In N's natural (5,3) class one sphere's scalars
    are ghosts (KS's per-leg rule [A]), and the potential is unbounded below for every a/b (A6; M4).
- **Kill 2 is not reached.**
  - At a CSDR vacuum every non-Goldstone scalar is heavy, at about 1/R (A3). A light up-type doublet would therefore
    need a declared mass, tuned.
  - The depth result is proved only in the uniform exchange class, so for a CSDR quartic it would have to be rerun
    (§6).
  - On N, the family's twist also removes the bidoublet (§4.3).

## 1. The question

- **The seed** (VBL ITER_05 §8, l.422; LEDGER l.56). "CSDR over N or N3: does an embedding supply scalar currents,
  including the (1,1,3) that any γ = 0 window needs (§4), and fix the sign of η_eff with them?" Kill: "no embedding
  gives a scalar (1,1,3) at γ = 0, or the ratio of the couplings stays free".
- **Its origin** (BS §4.2(e), l.379–390).
  - In CSDR (Forgács–Manton 1980; Kapetanakis–Zoupanos 1992 [L]) the Higgs fields are the internal components of a
    higher-dimensional gauge field, and the tree F² potential is fixed by structure constants.
  - "Test. CSDR of a compact group over N or N3: does any embedding put the vacuum on the pure (D5) orbit
    automatically?"
  - BS's own caveats: the group is imported, and "the commutator-squared part is D-term-like (antiferromagnetic), so
    the orientation must come from the linear structure-constant term".
- **How the kill conditions were read** (protocol §0).
  - A CSDR scalar counts as a current only if it couples linearly to a bilinear of the carrier: the class that
    ITER_05 §4's LP certificates cover.
  - "Fixes the sign" means the vacuum set, evaluated on D5 and its competitors (SCREENS C2″), contains D5 and no
    competitor.
- **Kill 2** (the brief): a light up-type doublet at a stable D5 (START_HERE l.755–790; SPEC J3, l.248–283).
  - Depth closed the uniform exchange class.
  - SU16 §5 records the one escape: an L–R-block coupling 9–80 % above the uniform one, with the compact sign.

## 2. Record check

- **CSDR is graded, and its D5 question is open** [R].
  - X167 (register l.398): "Coset-space dimensional reduction over N or N3 (orientation as embedding choice) =>
    MODEL-BUILDING (door H11†); 'accommodates'". It needs α₃/α₂ = 1.12, and simple embedding indices miss by about
    12 % (MR §1.6, l.89–92; BP l.634). It records "[I] the D5-orbit question is not found run".
  - O14 (register l.446; CLOSED.md l.127) is "proposed, not run". So C0 passes: UNTESTED, with a stated decider.
  - ITER_01 l.178–190 set O14's kill conditions: no embedding gives D5; or D5 only from the choice of embedding; or
    health only with a declared metric on N (C8). ITER_05 §8 sharpened them to the (1,1,3) question.
- **Neighbours** [R].
  - X79, gauge–Higgs grand unification (Hosotani; warped SO(11)): "nothing new". It left the ν_R direction "chosen
    'without loss of generality'".
  - X26: the Hosotani one-loop energy over holonomy sectors, "dead" on S¹, S³/T* and L(3,1).
  - NC §2.3: gauge–Higgs unification through Sp(16) ⊃ U(8) is a symmetric pair, so its tree potential is a U(8) moment
    map, blind to the bit. NC §2.2: bulk |Ψ|² terms on N are U(8)-blind.
- **The (1,1,3) and the window** [R].
  - ITER_05 §4: without a (1,1,3) coupled to bilinears of H there is no γ = 0 window, for any couplings (the
    referee's LP certificates).
  - I5-02 closed the record's KK content on N, {g, C2, C3, C4}, which has no scalar (1,1,3) (ITER_05 §3.3, citing
    MMS l.51). It left O14 open because CSDR "imports a higher-dimensional gauge group, whose internal components
    could supply scalar currents" (ITER_05 l.362–365).
- **N and N3** [R].
  - N = (S⁵ × S³)/ℤ₂, with isometry SO(6) × SO(4) (NDK l.17–25).
  - The quotient keeps one chiral 16 only with a twist, "i on the 4 of SU(4), −1 on SU(2)_R", and ω = Γ_(6)Γ_(4) is
    the product of central elements of Spin(6) and Spin(4) (NDK l.221–224). The metric cannot supply the (10,1,3)
    (NDK l.230–237).
  - In N's natural (5,3) class one sphere's gauge fields are ghosts. Healthy fields need "a Riemannian Pati-Salam-
    invariant metric on N, which is neither in G's class nor Lorentz-invariant" (KS l.390–393). KS's per-leg sign
    rule is at l.277–280.
  - N3 = (S⁵/ℤ₃ × S³)/ℤ₂, the free quotient by W_B (KKR l.62–65). "The Z3 *is* the vacuum-shape bit D5, entered as
    topology" (KKR l.100), and "The charge bit survives" (KKR l.250).
  - X68 grades N3 "partial repair; 'a declared topological bit equivalent to D5'". X69 is CLOSED-BY-RECORD ("it is
    N3, a relocated input").
- **What the record expects** [R]. NC l.173: "[I] The CSDR vacuum is fixed by how the isometry group embeds in the
  higher-dimensional gauge group, so the bit most likely becomes a choice of embedding."
- **OA's corrections** [R]. OA §0 item 4:
  - NC's N4 concerns the Li sign, not η_eff.
  - The depth obstruction is proved only in the uniform exchange class (SU16 l.64–69). On the strict-K2 linear arena
    a (1,1,3)-only exchange "fails before depth arises".

  This note uses depth only in the class where it is proved.
- **Not in the record** [R]. The record has no CSDR computation over N or N3, no embedding scan, and no CSDR
  potential on the Majorana arena.
  - The grep (CSDR, coset-space, Forgács, Manton, Kapetanakis, Zoupanos, Harnad over `notes/`, the RESULTS files and
    the papers) returns 28 files.
  - The substantive hits are quoted above. The rest are passing mentions (for example C_gauge_bundle.txt row 8,
    "accommodates") or false positives (Alexander–Manton in `constraint_sector_2026-10-27/`).

## 3. The protocol, in brief

- **Setting** (protocol §1).
  - S = Spin(6) × Spin(4) and R = Spin(5) × Spin(3).
  - For an embedding ρ: R → G, the 4D gauge group is H = C_G(ρ(R)) and the scalars are X = Hom_R(T, g), with
    T = (5,1) + (1,3).
  - V = Σ_{A<B} w_AB |F_AB|², with F_ab = ρ([P_a,P_b]) + f_ab^c φ_c − [φ_a, φ_b].
  - The weights per unordered pair are a⁻⁴ : b⁻⁴ : a⁻²b⁻² (same S⁵, same S³, mixed), the Yang–Mills ratio on a
    Riemannian N. Protocol §1's "2a⁻²b⁻²" misstated this (N8); no zero set depends on it.
- **Claims made before computing** (protocol §2, A1–A11). The general ones:
  - A1: no cubic term at φ = 0 on the symmetric presentation;
  - A2: V ≥ 0, and V = 0 exactly on extensions of ρ to a Lie homomorphism of s, all degenerate;
  - A3: at V = 0 the Hessian's kernel is exactly the Goldstone directions (Whitehead's lemma);
  - A4: a classical G needs a non-fundamental multiplicity space to carry (10,1,3);
  - A5: exceptional G is excluded by dimension, together with the E8 sl₂ bound.
- **The scan** (protocol §3–4).
  - Exceptional groups: A5, with check E8-1.
  - Classical groups: A4, check C-1, and the carriers M1 and M2.
  - N3's charge half: M3. The bundle-canonical embedding: M4. The group-manifold presentation of S³: M5.
  - By Addendum 1: M1 and M2 on N with the family's twist, corrected in §4.3.
- **Decision rule** (protocol §5). The labels are NO-CARRIER, NO-EXCHANGE, BLIND, DEGENERATE, AGAINST and UNIQUE-D5.
  Kill 1 fires on N if nothing is UNIQUE-D5 and the symmetric presentation is NO-EXCHANGE.

## 4. Results

### 4.1 General results [A; C; C, ref]

- **No trilinears at φ = 0 (A1).**
  - so(6)/so(5) and so(4)/so(3) are symmetric (max |f_ab^c| = 1.6 × 10⁻¹⁶ and 0), and the two factors commute.
    Controls: SU(3)/SU(2) and SU(2)/1 give 1.22 and 1.41.
  - In M1, M2 and M3 the cubic coefficient of V at φ = 0, fitted along random directions, is zero to 10⁻⁹.
  - At the vacua cubic couplings do appear. In M1 the current × carrier² coupling is −396 at the D5-type vacuum and
    −539 at Σ = 1 [C, ref].
  - So A1 is a statement about the unstable point φ = 0. It is what the frozen NO-EXCHANGE label means, and it is
    not a claim that the vacua have no exchange.
- **Vacua are extensions, all degenerate (A2).**
  - F_AB = 0 says exactly that φ extends ρ to a homomorphism of s. Verified at constructed extensions in every model
    (V ≤ 10⁻²⁸) and by multistart minimisation (§4.2).
  - The textbook control (G = SO(7), 7 = 5 + 1 + 1) gives exactly the Mexican hat V = 20(|z|² − 1)² (C0b).
- **Rigidity (A3).**
  - At four vacua the kernel of the Jacobian of F equals dim H − dim K: M1's D5-type vacuum (15), M1's carrier slice
    at the spread point (36), M2's D5-type vacuum (89) and M3's vacuum (3).
  - Every other scalar is massive, at m² ~ 1/R². A3 says nothing about minima with V > 0.
- **Classical groups (A4, C-1).**
  - For classical G the scalars are bilinears of multiplicity spaces, and H acts on each multiplicity space through
    its full U, O or Sp group.
  - The (10,1,3) weight (±2ε_i of SU(4); 0 of SU(2)_L; 2T₃ = ±2 of SU(2)_R) occurs in no bilinear of the
    fundamental list: C⁴, C⁴*, C² for either SU(2), R⁶, R³ for either SU(2), R⁴ = (1,2,2), C¹.
  - Controls: it does occur in (4,1,1) ⊗ (4,1,3), Sym²(4,1,2), (6,1,1) ⊗ (15,1,3) and (1,1,1) ⊗ (10,1,3).
  - The referee confirmed this by exact multiplicities over all 99 bilinears [C, ref].
  - A4 holds factor by factor. An irreducible (10,1,3) sits in one simple factor's scalars, and Pati–Salam acts there
    through its projection, so diagonal or multi-factor embeddings do not evade it [A, ref].
  - So any classical carrier comes with a 4D gauge group strictly larger than Pati–Salam on the carrier.
- **Exceptional groups (A5, E8-1).**
  - A simple factor carrying (10,1,3) + conj needs dim ≥ 201 (S³) or 328 (S⁵), which leaves only E8, and only for S³.
  - E8's roots were generated (240). Over all 3⁸ labellings in {0,1,2}, a superset of sl₂ characteristics
    (Dynkin–Kostant), at most 55 triplets occur: at (0,0,0,0,0,0,0,2), with a centraliser of dimension 78. The
    carrier needs 61.
  - The referee identified the maximum as the principal sl₂ of an A2 (h = 2θ), with 55 = 27 + 27 + 1 [C, ref].
  - Strict K2 also excludes G2, F4 and E8 (no centre) and E6 (centre ℤ₃) as the whole G, since c must be a central
    element of order 2.

### 4.2 The models [C; C, ref]

| model | G, embedding | H, scalars | vacuum set (multistart and constructed) | D5 | label |
|---|---|---|---|---|---|
| M1 | Sp(32) ⊃ Sp(2) ⊗ O(16), ρ = su(2) ⊗ 1, S³ only; R¹⁶ = C⁸ = (4,1,2) | so(16) (120); Sym²(R¹⁶) = 136 = carrier (10,1,3) + (6,1,1) (72) + u(8) currents (1,1,1) + (15,1,1) + (1,1,3) + (15,1,3) (64) | V = (3/2) Tr((Σ² − 1)²) exactly; every Σ with Σ² = 1 is a vacuum; the 30 starts land on signatures (7,9), (8,8), (9,7), and in the referee's run also (10,6), all at V = 0 | Σ_D = 1 − 2ee^T (H-part −v_D v_D^T, Schmidt (1, 0)) is a vacuum, and so is its entangled twin (Schmidt (0.71, 0.71)); a rotation in SO(16) = H maps one to the other; K = so(15) | DEGENERATE, BLIND |
| M1, carrier slice | currents held at zero | — | V = 3 Tr((HH† − 1)²); V_min over scale is 21 for D5 and E, 18 for the S-invertible decuplet and the rank-two colour T, 12 for the real sextet [C, ref], and 0 at the spread point (H = 1) | above its competitors | AGAINST on the slice only |
| M2 | SU(40) on 1 ⊗ C⁴ + 3 ⊗ C¹², C⁴ = (4,1,1), C¹² = (4̄,1,3); S³ only | s(u(4) + u(12)) (159); B ∈ Hom(C¹², C⁴) = (10,1,3) + (6,1,3) (96), Y ∈ u(12) ⊃ (1,1,3) (144) | every class (k pairings, k = 0…4) is a V = 0 vacuum, with unbroken dimensions 87, 70, 57, 50, 47; the 16 starts land on rank 3 and rank 4, all at V = 0 | the D5-type, charge-breaking (m = 0) and (6,1,3)-admixed rank-one vacua all have V = 0 and lie in one H orbit | DEGENERATE, BLIND |
| M3 | SO(13) on 5 ⊗ R² + R³, S⁵ only | so(2) + so(3); one complex triplet z = x + iy | all 30 starts: V = 0 at the isometry, with z isotropic (z·z = 0); K = so(2) | the charge-conserving orbit is selected; the real (m = 0, ν_R e_R) direction has V_min = 20 | UNIQUE (charge half; toy) |
| M4 | Spin(10), the natural R ⊂ S ⊂ Spin(10), both spheres | so(2); S⁵ scalars z ∈ R², S³ scalars y ∈ R² and w (the so(3)-adjoint direction, missing from the run) | Riemannian, with w (referee): three classes, z ⊥ y with \|y\| = 1, and y = 0 with w = ±1, all at V = 0; natural (5,3) class: §4.4 | no Pati–Salam | NO-CARRIER, DEGENERATE |
| M5 | SU(3) over S³ = SU(2)/1 | su(3); three copies of su(3) | cubic terms present (ratio 0.62); φ = 0, the 2 + 1 embedding and the principal embedding are all V = 0 vacua (unbroken 8, 1, 0) | — | DEGENERATE |

- **Completeness of the scalar spaces.**
  - C0b, M3, M1 and M2: each dimension (2, 6, 136, 240) equals the multiplicity of T in g, from the Casimir of
    ad ρ(r) on g. Equivariance holds to 10⁻¹².
  - M5: complete by construction (R = 1).
  - M4: run 3's space was incomplete. Hom_R((1,3), so(10)) has dimension 3: besides the two singlet directions there
    is the so(3)-adjoint direction w. The referee's 40 starts with w included land on z ⊥ y (27 starts) and on y = 0
    with w = +1 (8) or w = −1 (5), all at V = 0 [C, ref]. Run 3's "one class" is therefore withdrawn (N6). The label
    NO-CARRIER is unaffected.
- **M2's carrier is an analogue, not the record's arena.** It is (10,1,3) + (6,1,3), not (10,1,3) + (6,1,1). Its
  D5-type, charge-breaking and (6,1,3)-admixed points are analogues of the C2″ competitors; E, the S-invertible
  decuplet and T are not defined on it.
- **Strict K2.** It holds for the bosons of M1 and M2: c acts as −1 on the whole module (C⁸, C⁴ and C¹² all have odd
  4-ality), so c is central and +1 on g [A; C, ref].

### 4.3 N's ℤ₂ (Addendum 1, corrected after the referee) [A; C, ref]

- **The rule.**
  - The antipodal element (−1₆, −1₄) is central in SO(6) × SO(4), and its lifts ±ω are central in Spin(6) × Spin(4)
    (NDK l.221–224). It acts trivially on N, so its isotropy action on T is +1.
  - Wang's theorem for invariant connections then makes the CSDR scalars on N the **Ad ρ(z̃)-even** part of
    Hom_R(T, g), with H_N = C_H(ρ(z̃)).
  - Addendum 1 had "−1 on T, so odd". That is the ambient picture, comparing T_x with T_{−x}, not the isotropy
    action. The referee's checks confirm the correction (r1): ω commutes with all 21 generators of spin(6) + spin(4);
    Ad ω = +1 on the coset generators; and an explicit S-invariant connection descends exactly on its J-even part.
  - **Z-1 survives** [A]. ρ(z̃) commutes with Pati–Salam, so by Schur it acts by scalars on Pati–Salam-isotypic parts.
    On N, Pati–Salam therefore still acts on a carrier-bearing multiplicity space through a group larger than itself.
- **With the family's twist** (NDK T2: i on the 4, −1 on SU(2)_R doublets):
  - **M1, ρ(z̃) = J** (i on C⁸). The Ad J-even part is the 64 u(8) currents, with the (1,1,3), (15,1,1) and (15,1,3)
    among them. The odd part is the 72 carrier components. On N the carrier is removed and the currents survive:
    **NO-CARRIER**.
  - **M2, ρ(z̃) = diag(i on C⁴, −i on the triplet block).** Y (144, including the (1,1,3)) is even; B (96, the carrier)
    is odd and is removed: **NO-CARRIER**.
  - **In general** [A]. A twist acting on the scalars as z_PS = (i on the 4, −1 on SU(2)_R doublets) gives:
    - −1 on every boson of 4-ality 2 with integer SU(2)_R spin, so on (10,1,3), (6,1,1) and (6,1,3);
    - −1 on the bidoublet (1,2,2);
    - +1 on the adjoints and on (6,2,2).

    So under the even rule, no CSDR model whose twist acts on the scalars as z_PS has a Majorana carrier or a Higgs
    bidoublet on N. Its currents survive.
- **Consistency of the twists** [A, ref].
  - The order-4 twists need ρ(z̃)² = ρ(−1 ∈ Spin(5)) = c, i.e. an S⁵ sector in which Spin(5) acts through spinors.
    That sector is not built. It would add S⁵ scalars and mixed |[φ_a, φ_α]|² terms; the S³ potential computed here
    does not depend on it, but the vacuum would.
  - With order-2 twists that commute with Pati–Salam:
    - M1's twist is ±1, since Pati–Salam's commutant on C⁸ is {a + bJ}. Every scalar is even, and M1 on N equals M1 on
      S⁵ × S³: DEGENERATE, BLIND.
    - M2's twist is diag(±1, ±1). Equal signs repeat S⁵ × S³; opposite signs keep Y only (NO-CARRIER).
  - Every twist choice fails, as "insufficient" or as "equivalent".
- **What run 3's M1-Z2 and M2-Z2 computed.** They computed the carrier with the currents absent:
  - M1's slice: a unique spread vacuum, q = 1/8 and K = o(8), with V_min(D5) = 21;
  - M2's: V_min = 48 at a rank-4 isometry, against 66 for the D5-type B.

  The numbers stand (the referee reproduced them), but these are carrier-only slices, not N's vacua. They show how
  the carrier behaves when the currents are absent: it anti-aligns.

### 4.4 N's natural (5,3) class [C; post hoc exact; C, ref]

- **The potential.** The mixed term of V changes sign; the same-sphere terms keep theirs. In M4, along z ∥ y the
  quartic is exactly 20|z|⁴/a⁴ + 6|y|⁴/b⁴ − 30|z|²|y|²/(a²b²) (`posthoc_m4_quartic_output.txt`, with |z| = |y|; the
  referee's r6 with |z| and |y| free).
  - Since 30² > 4 × 20 × 6, this form is indefinite for every a/b. At |z|²/|y|² = (3/4)(a/b)² it equals
    −5.25 |y|⁴/b⁴.
  - So V is unbounded below for every a/b: the referee showed it explicitly from a/b = 0.3 to 10 (r6b).
  - Frozen claim A6 holds in full. The band 0.890 < a/b < 2.051 that post-run note N3 reported is only the |z| = |y|
    slice; N5 corrects it.
- **The ghosts** [A]. The kinetic term of A_m carries g^{mm}, so in this class one sphere's scalars are ghosts, by
  KS's per-leg rule (KS l.277–280). This does not depend on a/b.
- So healthy CSDR needs the declared Riemannian metric, as ITER_01's third kill condition anticipated.

### 4.5 N3 and the charge half [C; R; A]

- **Colour.** On N3 the ℤ₃ = W_B supplies the colour half, and it needs the complex structure J on R⁶: the colour
  half is entered as topology (KKR l.100). For colour, N3 is CLOSED-BY-RECORD (X69: "it is N3, a relocated input";
  X68: "partial repair; a declared topological bit equivalent to D5").
- **Charge** (M3). The colour-blind carrier (1,1,3) is R³ ⊗ C: a bilinear of fundamental multiplicity spaces, which
  the colour carrier can never be (A4).
  - Its CSDR vacuum is the isometric (polystable) orbit of Hom(R², R³), and that orbit is exactly the isotropic,
    charge-conserving triplet (rank one in Sym²C²_R).
  - So within M3's family CSDR selects the charge half uniquely, with no tuning: here the polystable orbit and the
    aligned one coincide. *12 Nov: outside M3's family, see the note under "What M3 covers" (RR3).*
  - The ℤ₂ is compatible with ρ(z̃) = +1 on R², which keeps z (even). The twist −1 would remove it [C, ref, r3].
- **What M3 covers.**
  - SO(6)-symmetric fields descend to S⁵/ℤ₃, since W_B lies in S, so M3 is a consistent subfamily of CSDR on N3.
  - N3's natural presentation, U(3)/U(2) with the ℤ₃, is non-symmetric. It has cubic terms (A1 does not apply) and
    more scalars. It was not computed. *12 Nov (RR3, `../residue_rundown_2026-11-12/NOTE.md` §3; refereed once): computed in the toy. 34 scalars, a 4D group of dimension 14, cubic terms present. With the untwisted ℤ₃ the vacuum set is one orbit and contains charge-breaking points: BLIND (charge half; toy). UNIQUE (charge half; toy) returns for 4 of the 26 nontrivial twists that commute with toy Pati–Salam; 4 others select the charge-breaking orbit.*
- **Why N3 is still MODEL-BUILDING.**
  - The colour half is the ℤ₃'s (X68–X69).
  - The embedding 13 = 5 ⊗ R² + R³ is declared.
  - It identifies the physical SU(2)_R and U(1)_{B−L} with the CSDR group H, not with N3's isometries (CSDR scalars
    are neutral under the isometry gauge fields).
  - The toy has no fermions and no colour.
  - The record already has the charge half sign-free, from a declared heavy (1,1,3) (X11; TARGET §2).

## 5. Screening and verdict

| screen | outcome |
|---|---|
| C0 | PASS. O14 is "proposed, not run" (register l.446; CLOSED.md l.127). X167 grades CSDR MODEL-BUILDING ("orientation as embedding choice") and records the D5-orbit question as not run. Neighbours X79, X26 and NC §2.3 do not cover it |
| C1 | PASS. The target is Tv; the doors are H11† (MODEL-BUILDING) and H13 (a bosonic term the fermions do not induce); no theorem part is dropped |
| C2 | PASS. Tree-level and bosonic; not an energy over sectors |
| C2′ | PASS as a non-starter screen: a rigid potential on the linear arena. Its "light up doublet" item is deferred to kill 2 (§6); "families on one product line" is not addressed (one family) |
| C2″ | **FAIL.** On S⁵ × S³: equivalent (degenerate extension classes; D5 shares an H orbit with E-type and charge-breaking points; M1, M2, M5). On N: insufficient (the family's twist removes the carrier) or equivalent (a trivial twist repeats S⁵ × S³). Insufficient also for the exceptional groups, the fundamental classical embeddings and M4 |
| also fails | C3: the embedding is the input, and where CSDR fixes anything (M3's charge half) the embedding fixes it. C8: health needs the declared Riemannian metric; in the natural class there are ghosts and V is unbounded below for every a/b |

- **Verdict.**
  - O14 on N: **CLOSED-NEW** (first FAIL C2″; also fails C3 and C8). Under the frozen reading no embedding supplies
    ITER_05's scalar currents, and no embedding examined fixes the orbit.
  - N3: colour CLOSED-BY-RECORD (X69); charge MODEL-BUILDING (M3's subfamily); overall **MODEL-BUILDING**.
  - X167 (CSDR as an origin of gauge fields; coupling accommodation) is unchanged: MODEL-BUILDING.
- **Robustness.**
  - BLIND is exact to all orders: D5 and its competitors are gauge-equivalent under H in M1 and M2.
  - DEGENERATE is a tree-level statement; generic loop corrections split the classes. But every class that contains
    a D5-type point is BLIND, so a loop-level choice of class cannot fix the bit in M1 or M2. *12 Nov (RR3) [I]: this does not carry over to M1 over N3 with the declared W_B twist. There one of the degenerate classes (Σ = 1 on the C⁶ block, signature (3,1) or (1,3) on R⁴) is D5-type throughout, so the bit is the choice among degenerate classes; no loop splitting was computed.*
  - NO-CARRIER on N does not depend on the potential at all.
- **Scope** [I].
  - Classical carriers were computed in their two small forms: M1, the Sym² of an 8-dimensional multiplicity space;
    and M2, a bifundamental with a 12-dimensional one.
  - The form between them, (10,1,1) ⊗ R³ with U(10) × O(3), was not computed. Nor were the larger ones, for example
    C¹ ⊗ (10,1,3) with U(30) and R⁶ ⊗ (15,1,3) with O(6) × O(45).
  - By A4 each carries a gauge group larger than Pati–Salam on the carrier. That their vacua behave like M1's and
    M2's is inferred, not computed. *12 Nov (RR3): the form (10,1,1) ⊗ R³ was computed in two realisations, SO(29) and SU(19) (U(10) × O(3) itself is not a centraliser in a classical G): DEGENERATE and BLIND on S⁵ × S³, NO-CARRIER on N with the family's twist, as inferred. The larger carriers stay inferred.*
  - General results: A1 (at φ = 0), A2, A3 (at V = 0), A4, A5 and the even rule on N.

## 6. Kill 2

- **Not reached** on N: nothing passed kill 1.
- **For the record, the obstacles** [A].
  - At any V = 0 CSDR vacuum every non-Goldstone scalar has m² ~ 1/R² (A3, verified at four vacua). A light up-type
    doublet therefore needs a declared mass tuned against 1/R²: the mass-tuning class.
  - The depth result k_u² ≥ 16Qd is proved only in the uniform exchange class (SU16 l.64–69; OA §0 item 4). A CSDR
    quartic is not in that class, so the depth test would have to be rerun.
  - No model here carries a bidoublet. On N, a twist acting as z_PS removes it (§4.3).

## 7. Lessons

1. **On a symmetric internal space, CSDR is a moment-map problem.** V is a sum of squares, zero exactly on Lie
   homomorphisms that extend the embedding, and all extensions are degenerate. The vacua are polystable in the full
   scalar space, while the carrier's own component can be rank one or zero (M1's Σ_D and Σ = ±1; M2's k = 0).
   - BS §4.2(e)'s hoped-for orientation from "the linear structure-constant term" is absent on N, where f_ab^c = 0.
   - Where a presentation has that term (S³ = SU(2)/1), φ = 0 and every su(2) embedding are degenerate vacua.
2. **The colour half cannot be carried with Pati–Salam as the only gauge symmetry on the carrier.** This is A4, a
   theorem per simple factor: it needs Sym²C⁴ ⊗ (SU(2)_R triplet), and classical adjoints are bilinear.
   - In M1 and M2 the resulting larger gauge group makes D5 gauge-equivalent to its competitors. This is NC §2.3's
     Sp(16) blindness in CSDR form.
   - Beyond M1 and M2 the orbit statement is inferred [I].
3. **The charge half behaves differently.** (1,1,3) = R³ ⊗ C is a fundamental bilinear, and in M3's family its
   polystable orbit is the charge-conserving one. *12 Nov: in M3's family only; untwisted, N3's own presentation is blind on the charge half (RR3, §4.5).*
   - The colour carrier is blind and degenerate when the currents are free (M1, M2). It anti-aligns, to the spread
     point, only on the slice where the currents are absent.
   - This matches the record's split: the charge half is sign-free under a heavy (1,1,3), and colour needs declared
     structure (TARGET §2).
4. **N's ℤ₂ acts trivially on N, so the scalars on N are the Ad-even part.** A twist acting as z_PS — the family's
   twist of NDK T2 — removes the Majorana carrier and the bidoublet and keeps the adjoint currents, the (1,1,3)
   included. So on N, CSDR can supply ITER_05's current channels but not the field they act on. This is [A] and
   conditional on the twist acting as z_PS on the scalars; it is shown in M1 and M2.
5. **Hygiene.**
   - Addendum 1 was added after the freeze but before any check. Its parity was wrong, its time was misstated, and no
     hash witnessed it. Future addenda should be hashed before any coding.
   - A6 held in full. The post-run note that said otherwise had fixed |z| = |y|.
   - M4's scalar space was incomplete: a missing direction hid a degeneracy.
   - Run 1 stopped on the interpreter flag and run 2 crashed on a helper bug; both logs are kept.
   - The referee's MUST-FIX did not change the verdict, but it reversed what the note said happens on N.

## 8. For the record (not applied; the brief says to edit no other file)

*29 Oct: all of the lines below were applied in the closure turn (BP §9.4).*

- **A ledger row** for `VBL/LEDGER.md`:

| ID | iter. | idea (≤ 15 words) | door | output sought | first FAIL | also fails | verdict |
|---|---|---|---|---|---|---|---|
| O14 | 28 Oct | CSDR over N or N3: an imported group's internal components carry the carrier and currents | H11† (and H13) | η_eff sign; the D5 orbit | C2″ (S⁵ × S³: equivalent, with degenerate extensions and D5 blind under the enlarged H; N: insufficient, since the family's twist removes the carrier, or equivalent) | C3 (the embedding is declared; M3); C8 (a declared Riemannian metric; in the natural class, ghosts and V unbounded below for every a/b) | CLOSED-NEW (N); N3 MODEL-BUILDING (colour by X69; charge by a declared embedding, SO(6)-symmetric subfamily) |

- **CLOSED.md and the register.**
  - O14's row: "run 28 Oct, CLOSED-NEW (`../csdr_o14_2026-10/NOTE.md`)".
  - A dated note under X167: "the D5-orbit question was run (28 Oct): no embedding examined fixes the orbit; on
    S⁵ × S³ the vacua are degenerate and D5 is gauge-equivalent to its competitors; on N the family's twist removes
    the carrier".
- **LEDGER's seeds table.** Retire O14.

## 9. Referee and dispositions

The referee's report is `working/referee.txt` (28 Oct); its scripts r1–r8 and r6b, with logs, are in
`working/referee_checks/`.
- It read the note, the frozen file, the scripts and logs, and every record file in the brief.
- It recomputed every decisive number by other methods, with no import of this note's modules.
- It found 1 MUST-FIX, 5 SHOULD-FIX and 12 MINOR items. All are accepted.
- Two of its own runs had bugs (a tolerance artefact; a fit that collapsed to the trivial homomorphism). Both logs are
  kept under names that say so.

| item | disposition |
|---|---|
| M1, Addendum 1's ℤ₂ parity is reversed | Accepted, and checked independently: the antipodal element is central in S and acts trivially on N. Post-referee note N4. §4.3 rewritten (even rule; NO-CARRIER with the family's twist, S⁵ × S³ with a trivial one; z_PS fact; consistency of the twists). §0, the C2″ cell, lesson 4, §4.5's ℤ₂ sentence, the ledger row and the X167 note corrected. M1-Z2 and M2-Z2 kept as carrier-only slices |
| S1, "no tree exchange" holds only at φ = 0 | Accepted. A1 is stated at φ = 0, with the referee's vacuum couplings (−396, −539). §0 says kill 1 fires under the frozen reading, not literally. §0 and §4.1 add that at the vacua the currents carry O(1) vevs and the carrier is heavy |
| S2, M4's scalar space was incomplete | Accepted. The w direction was added from the referee's r6. M4 is NO-CARRIER and DEGENERATE. The completeness bullet was corrected (N6) |
| S3, A6 holds in full | Accepted. §0, §4.4, the C8 cell, lesson 5 and the ledger row now say "every a/b". Post-run note N3 is corrected by N5 |
| S4, the §0 headline and lesson 2 outrun the scope | Accepted. §0 says "no embedding examined" with an explicit scope. Lesson 2 keeps A4 as the theorem and tags the orbit statement [I] beyond M1 and M2 |
| S5, M3 is a subfamily of CSDR on N3 | Accepted. §4.5 states it, names the uncomputed U(3)/U(2) truncation, and corrects the ℤ₂ sentence (τ = +1 keeps z) |
| m1, Addendum 1's timestamp | Accepted. The header and N7 give 20:16 from the 20:26 directory listing and the scripts' creation times; no hash witnessed the Addendum |
| m2, the weight convention | Accepted. §3 states a⁻⁴ : b⁻⁴ : a⁻²b⁻² per unordered pair (N8) |
| m3, C0's neighbours and wording | Accepted. X79 and X26 cited. X167 described as it reads. The grep sentence rephrased |
| m4, N3's colour label | Accepted. X69 is cited for CLOSED-BY-RECORD, and X68's own grade is quoted |
| m5, §0 against §6 on depth | Accepted. §0 now matches §6: depth is proved only in the uniform class, and would have to be rerun |
| m6, "two minimal forms" | Accepted. Now "two small forms", with (10,1,1) ⊗ R³ named as the uncomputed one between them |
| m7, the C-1 notation | Accepted. Weights are given as 2T₃ = ±2 |
| m8, lesson 1's "polystable" | Accepted. Polystable in the full scalar space; the carrier component can be rank one or zero |
| m9, M2's carrier is not the record's arena | Accepted. Stated in §4.2 |
| m10, the C8 citation | Accepted. The CSDR-scalar ghost statement is tagged [A], with KS's per-leg rule cited |
| m11, lesson 3's "anti-aligning" | Accepted. Blind and degenerate with the currents free; anti-aligned only on the current-free slice |
| m12, the C2′ cell, and loop robustness | Accepted. The C2′ cell names what is deferred. §5 adds that BLIND is exact and DEGENERATE is tree-level |

## 10. Files

All in `working/`.
- `O14_FROZEN.txt`: the protocol, Addendum 1, post-run notes N1–N3 and post-referee notes N4–N8.
- `freeze_witness.txt`.
- `o14_common.py`, `o14_csdr.py`, `o14_big.py`: the check.
- Run 3, the run of record: `o14_csdr_run3_output.txt`, `o14_csdr_part1.json`, `o14_csdr_part2.json`.
- Earlier runs: `o14_csdr_run1_output_STOPPED_no_numpy_under_-I.txt` and
  `o14_csdr_run2_output_CRASH_realvec_mixed_dtype.txt`, with `dev_o14_common_at_run2.py` and
  `dev_fix_after_run2.diff`.
- `posthoc_m4_quartic.py` and its output (post hoc).
- `referee.txt` and `referee_checks/`: the referee's report, scripts and logs.
