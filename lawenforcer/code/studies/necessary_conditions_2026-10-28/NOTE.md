# What the dynamics needs, and one more round of candidates (28 October 2026)

*The author's request (28 Oct): "ok, it seems that we are still super stuck. none of our ideas seem to have worked so
far, no matter how speculative we are. Lets have another think about what might be necessary and see if we can think
of any novel ideas or frameworks that might be applicable."*
- *Exploratory, not pre-registered, unrefereed; committed 5dfe441 (28 Oct). Two scoping computations are in `working/`.*
- *Every idea below was checked against the record before it was assessed: a grep of `notes/` and the RESULTS files,
  and the closed register `../vacuum_bit_loop_2026-10/working/B_closed_register.txt`.*
- *Aliases:*
  - *LR = `../dynamics_last_round_2026-10-27/NOTE.md`; SS = `../superspace_scoping_2026-10-27/NOTE.md`;*
  - *FD = `../framework_design_2026-10-26/NOTE.md`; DN = `../door_h22_sector_selection_2026-10/NOTE.md`;*
  - *VBL = `../vacuum_bit_loop_2026-10/CLOSED.md` (X- and O-numbers from its register);*
  - *BS = `../brainstorm_dynamics_2026-09-28/BRAINSTORM.md`; COS = `../cosmology_2026-10-10/BRAINSTORM.md`;*
  - *MI = `../missing_ingredients_2026-09-22/SYNTHESIS.md`; TJ = `../../RESULTS_2026-09-24_adjoint_parity_tests.md`;*
  - *VLU = `../vacuum_line_record_update_2026-10-21/DRAFT.md`; HLC = `../heterotic_level4_count_2026-10/NOTE.md`;*
  - *GBM = `../gauge_bundle_mechanisms_2026-10-14/NOTE.md`; K2N = `../k2_uv_screen_2026-10-11/NOTE.md`;*
  - *SPEC and BP = `../dynamics_blueprint_2026-10/SPEC.md` and `NOTE.md`; NAS = `../nonadditive_spectral_2026-10/NOTE.md`.*
- *Tags: [R] record; [C] computed here; [A] short argument here; [L] literature, from memory unless stated; [I]
  inference.*

## 0. Bottom line

- **No candidate survives.** Eleven ideas were screened. Five are new to the record and close here, two of them by
  computation. Six were already in the record.
- **What the round adds is a sharper statement of what is necessary** (§1).
  - The SM vacuum is the carrier's most aligned orbit: a product, highest-weight state.
  - Almost every dynamics we know is either blind to the orbit or prefers the democratic (entangled) one.
  - What gives the right sign is attractive ("ferromagnetic") exchange in the adjoint channel. A heavy (1,1,3) does it
    automatically (TJ), but only when declared, and the result then loses on depth to the tuned light doublet (VLU).
    *2 Nov (OA gap sweep, `../oa_gap_sweep_2026-11-02/REPORT.txt` Part 2): on the linear arena a (1,1,3) alone fails
    first on the colour window (ITER_04 l.318–327; ITER_05 window (iii)). With LR parity kept it loses to the light
    doublet on every arena in the strongest form: the potential is unbounded along that doublet wherever it is the
    lighter (d_u = (4 − 2c₃)/32 < 0). On the cone (premise (a); C2 or C3) without the triplet's parity partner it
    gives D5 as the tuned global minimum with the top doublet light, for 2b < c₃ < 4b: MODEL-BUILDING. Depth itself
    binds only with a declared double trace s (everywhere for s ≤ 1/2, above c₃ = y(s) otherwise).*
  - So the missing piece is a *rigid* source of that ferromagnetic physics: fixed by structure rather than declared,
    non-supersymmetric (strict K2), and strong enough to win on depth. *2 Nov: for a heavy (1,1,3) the binding
    condition under LR parity is boundedness, not depth (note above).*
- **Known physics has one candidate:** odd-level heterotic strings at (5;5,5), unbuilt (HLC). §3 names a first check,
  days rather than months, that could close it before any model is built.
- **New closures this round:**
  - total asymptotic freedom: strict K2's triplet carrier makes both SU(2) factors lose asymptotic freedom, b = −11/3
    [C];
  - a bulk self-interaction on the KK space N: Killing spinors on S⁵ × S³ are pointwise orthonormal, so any term in
    |Ψ|² is blind to the orbit [C];
  - gauge–Higgs unification through Sp(16) ⊃ U(8): the Majorana arena is exactly its coset, and the tree potential is
    a U(8) moment map, again blind [A];
  - supersymmetry with PS-charged supercharges: strict K2's wording allows it, but in four dimensions it means N = 4 or
    N = 8, which can neither gauge PS nor be chiral [A + R];
  - history mechanisms: moduli trapping, relaxation, cosmological natural selection [A + R]. *2 Nov: relaxation is
    MODEL-BUILDING, not closed (EU I2; OA gap sweep Part 4).*

## 1. What is necessary

| # | requirement | why | source |
|---|---|---|---|
| N1 | an internal carrier field for the SM data | J₊ ⊕ J₋ and ℓ are antisymmetric or spinorial. Spacetime and the fibre supply symmetric or Lorentz-covariant data, and no such datum gives J | [R] NG-G1; SS L-B; RESULTS_2026-09-16 Test 3 |
| N2 | with one carrier, a vacuum bit is unavoidable | the PS irreps that act transitively on their unit sphere are (4,1,1), (6,1,1), (1,2,2) and the SU(2) doublets and triplets; none has the SM as a stabiliser. Every carrier that can break to the SM therefore has a competing special orbit | [A], from the Montgomery–Samelson–Borel list [L]; [R] NAS §1–2 |
| N3 | the bit is set by a coupling, not a frame | it is the sign of η_eff; frames, observers, measures and relational principles act within orbits | [R] LR §2.3 |
| N4 | the sign cannot come from unitary, loop-induced dynamics | the lock: rank-one preference in the induced class needs a Euclidean-negative gauge form factor, which reflection positivity forbids ([I] that gloss is ours); fermion traces are Schur-convex | [R] MI (lock theorem); BP H0a |
| N5 | it cannot come from orbit-blind or democratic structure | D-terms and moment maps prefer the polystable (entangled) orbit (Kempf–Ness); thermal, de Sitter and gravitational effects see the norm only; §2.2 and §2.3 add two more U(8)-blind cases | [R] BS Trap 2; VBL ITER_02; COS §7 |
| N6 | history cannot rescue a saddle | a shape mode at the PS scale has m ~ √\|η\| v_R; for \|η\| ≳ 10⁻²⁰ a saddle decays within ~10⁻²⁷ s, so history selects only among local minima | [A]; [R] X85; DN (c) |
| N7 | a sector weight must be non-linear in one-loop data, or non-energetic and see V₊ or the 10 | the ¼/¾ interpolation identity | [R] DN (R1), §3.3; FD §6 |
| N8 | no supersymmetric or asymptotically free rigidity | strict K2 excludes PS-neutral supercharges, and its triplet carrier makes SU(2)_L and SU(2)_R non-AF | [R] SPEC K2; [C] §2.1. *3 Nov: nor asymptotically safe at fixed order (Test SPS-F, `../safe_ps_full_2026-11-02/REPORT.txt`).* |

**The shape that is left** [I].
- The one structure that gives the right sign is attractive (even-spin) exchange in the adjoint channel. A heavy
  (1,1,3) aligns the condensate whatever the sign of its coupling, because the induced term is a square: ΔV = −c_T(q −
  t²/2) with c_T = μ²/4m² ≥ 0 (TJ, "sign-free"). The (15,1,1) alone does not.
- So the sign is not the deep problem. What is missing is:
  - a reason for that ferromagnetic physics to exist: TJ declares it, and the 272-dimensional menu has no (1,1,3);
  - enough strength to beat the tuned top-doublet configuration, which is where the exchange route ended (VLU); *2 Nov:
    for a (1,1,3) alone, see the 2 Nov note on the heavy (1,1,3) above (OA gap sweep Part 2).*
  - rigidity without supersymmetry, under strict K2.
- In known physics only string couplings meet the third condition (FD §9.3), and under strict K2 only at odd levels
  (HLC).

## 2. Candidates this round

| # | idea | verdict | where |
|---|---|---|---|
| 1 | total asymptotic freedom (UV fixed flows fix quartic ratios) | **CLOSED [C]**: both SU(2)s lose asymptotic freedom | §2.1 |
| 2 | KK on N with a stable bulk self-interaction | **CLOSED [C]**: U(8)-blind on the lowest modes | §2.2 |
| 3 | gauge–Higgs unification through Sp(16) ⊃ U(8) | **CLOSED [A]**: the potential is a U(8) moment map | §2.3 |
| 4 | supersymmetry with PS-charged supercharges | **CLOSED [A + R]**: N = 4 or 8 only; no PS gauging, no chirality | §2.4 |
| 5 | moduli trapping at the enhanced-symmetry orbit; relaxation of η; cosmological natural selection | **CLOSED [A + R]**: history class and N6; natural selection uses the SM's existence. *2 Nov: relaxation of η is MODEL-BUILDING (scoped, EU I2, 31 Oct); N6 assumes fixed couplings (OA §0 item 3).* | §2.5 |
| 6 | Festina Lente or weak gravity as a vacuum filter | in the record: OPEN-GENERIC, "uniform in the gauge group" | GBM B7.2 |
| 7 | twistor-space anomaly cancellation as a selector | in the record: three-family PS fails it; "a curiosity, not physics" | `../double_copy_scoping_2026-10/NOTE.md` l.363, l.386 |
| 8 | helium-3 A/B phases, spinor condensates, Stoner or Hund alignment | in the record: the physics is the exchange sign | VBL ITER_04 and `working/F_record_check_iter04.txt`; TJ |
| 9 | positivity and causality bounds | in the record: UNTESTED, low; they bound derivative operators, and the bit is a non-derivative quartic | FD §9.2 row 12 |
| 10 | Lee–Wick or fakeon partners as the "gauge ghost" the lock asks for | in the record: CLOSED; the lock needs Euclidean π < 0, and these poles are timelike | BP H0a; BS l.426 |
| 11 | maximal unbroken symmetry (Michel) | in the record: anti-selects D5 | LR §2.5; `../missing_ingredients_2026-09-22/ADDENDUM_2026-09-23b_D5.md` |

### 2.1 Total asymptotic freedom [C: `working/taf_b_coefficients.py`]

- In a totally asymptotically free (TAF) theory every coupling runs to zero in the ultraviolet. Quartic and Yukawa
  couplings must then lie on fixed flows λ/g² → const, and the UV-attractive conditions fix ratios, quartic signs
  included [L: Giudice–Isidori–Salvio–Strumia; Holdom–Ren–Zhang]. The record never names TAF (grep: 0 hits); its
  reduction-of-couplings row covers only the top (FD §9.2 row 7).
- One-loop b, three families (b > 0 is asymptotically free):

| content | b_SU(4) | b_SU(2)L | b_SU(2)R |
|---|---|---|---|
| strict K2: (10,1,3) + (10̄,3,1) + (1,2,2) | 14/3 | **−11/3** | **−11/3** |
| strict K2 without the left–right partner | 23/3 | 3 | **−11/3** |
| strict K2 + (15,2,2) | −2/3 | −26/3 | −26/3 |
| product form (4̄,1,2) + (4,2,1) + (1,2,2), excluded by K2 | 10 | 7/3 | 7/3 |

- **Reading.** The triplet carrier contributes T = 20 to each SU(2) (ten triplets), which outweighs the gauge term. So
  TAF is impossible with strict K2's content, while the excluded product form would allow it.
- The Landau pole is far beyond the Planck scale (about 10⁵¹ GeV for g_R(m_R) = 0.5), so nothing goes wrong physically.
  Only TAF as a source of rigidity is lost. Restoring asymptotic freedom through gravity is gravitational asymptotic
  safety (FD §9.2 row 5, CLOSED or generic).
- *3 Nov: weakly coupled asymptotic safety is another possible UV completion. At fixed order it fails for this content
  too (Test SPS-F, `../safe_ps_full_2026-11-02/REPORT.txt`; class K, with a residue of three UNDECIDED mixtures). No
  fixed point found lets both SU(2)s satisfy their UV conditions. Strong coupling and the large-N_F branch are
  untested.* *10 Nov: the large-N_F branch is CLOSED (literature), refereed: its fixed point is not established, and
  granted it would be model building (`../large_nf_scoping_2026-11-10/`).*

### 2.2 A bulk self-interaction on N [C: `working/killing_spinor_gram.py`]

- The record realises the finite family as Killing spinors on N = (S⁵ × S³)/ℤ₂ (RESULTS_2026-09-27_hybrid_kk_finite.md
  l.38–43). A local bulk interaction with a fixed (stable) sign looked like a way to fix η by geometry: one bulk
  coupling, with every 4D quartic given by overlap integrals.
- **It fails, because Killing spinors are pointwise orthonormal.**
  - (1 − s i u·γ)(1 + s i u·γ) = 1 + |u|², so ψ_s(u; ψ₀)†ψ_s(u; ψ₀′) = ψ₀†ψ₀′ at every point. Check G1: residual
    4 × 10⁻¹⁶ over 800 points, both spheres, both signs.
  - So for Ψ = Σ c_ij ψ⁽⁵⁾_i ⊗ ψ⁽³⁾_j, |Ψ|² = ‖c‖² everywhere, for product and entangled c alike (G2). The same holds
    for the bilinears that carry the (10,1,3).
  - Any bulk term built from |Ψ|² therefore induces a U(8)-invariant potential, which is blind to the bit. This gives a
    geometric origin for the record's accidental U(8) (MI; NAS).
- Clifford-structured (current–current) bulk terms do see the orbit, since ψ†γ_aψ varies over S⁵ (G3). But they are
  gauge-like: their sign is the bulk coupling's, which is declared, and the repulsive sign prefers the entangled orbit
  (Kempf–Ness).

### 2.3 Gauge–Higgs unification through Sp(16) [A]

- Take U(8) ⊂ Sp(16) acting on ℂ¹⁶ = ℂ⁸ ⊕ ℂ⁸*. Then adj sp(16) = Sym²(ℂ¹⁶) = u(8) ⊕ Sym²(8) ⊕ Sym²(8̄), with
  136 = 64 + 36 + 36.
- With 8 = (4̄,1,2), Sym²(8) = (10̄,1,3) ⊕ (6,1,1). So the record's linear Majorana arena is exactly the coset part of
  Sp(16)/U(8). The record does not have this (grep "Sp(16)": 0 hits).
- Extra-dimensional components of an Sp(16) gauge field would therefore carry the arena, with a tree potential
  F₅₆² ∝ |[A₅, A₆]|².
- **It fails.** (sp(16), u(8)) is a symmetric pair, so [A₅, A₆] ∈ u(8) and the potential is U(8)-invariant. It is blind
  to the bit, as in §2.2. It would also need two extra dimensions and an orbifold down to U(8) and then PS, which is
  model-building.

### 2.4 Supersymmetry with PS-charged supercharges [A + R]

- Strict K2 is (−1)^{2s} c = +1 on every state, with c = exp(3πi(B−L)). The record words its exclusion for
  PS-neutral supercharges (K2N l.33; SPEC l.103). A supercharge with c = −1 flips c and statistics together, so it
  keeps K2.
- In four dimensions, c = −1 on the supercharges puts them in a non-trivial c-odd PS representation. The
  supersymmetry is then extended, and only two cases exist:
  - **N = 4, with the colour SU(4) as R-symmetry** (Q in the 4). The N = 4 multiplets obey K2. The record already has
    this structure: the majorant coset is the scalar manifold of N = 4 supergravity with four vector multiplets, and
    any gauging has dimension ≤ 10 < 21 (GBM l.57, l.69).
  - **N = 8, with 8 = (4,2,1) of SU(4) × SU(2)_L ⊂ SU(8).** The whole multiplet obeys K2, since c = (−1)^k on Λ^k(8).
    But PS has rank 5 and SO(8) rank 4, so the supergravity's gauge group cannot contain PS (Gell-Mann's obstruction).
- In both cases, matter in N ≥ 2 multiplets is non-chiral.
- **CLOSED.** The only gain is a wording precision: SPEC's falsifier "a gravitino" means a PS-neutral gravitino.

### 2.5 History mechanisms [A + R]

- Three mechanisms:
  - **moduli trapping:** particle production traps a rolling field at an enhanced-symmetry point, and D5 is the orbit
    with the largest unbroken group;
  - **relaxation:** a field scans η and stops at D5; *2 Nov: N6 assumes fixed couplings, which a relaxion changes
    (OA §0 item 3). Scoped on 31 Oct as MODEL-BUILDING: the stop's sign is a declared convexity, at least three new
    inputs, nothing observable (`../early_universe_selection_2026-10-31/REPORT.txt` l.41–59).*
  - **cosmological natural selection:** black-hole production acts as fitness.
- All three are DN class (c), "initial conditions and history". Natural selection is also class (f1), because its
  fitness uses the existence of the SM.
- N6 rules out any history mechanism at a saddle. Where D5 is metastable (the W_B sector, Test S-nu), history becomes
  the declared sector of FD §5.

## 3. What is left, and a first check for the last class

- **Odd-level heterotic strings, (5;5,5)** (HLC §0, §6). This is the only source the record knows that is rigid,
  non-supersymmetric and compatible with strict K2. Building one is months of work.
  - **A first gate, days rather than months** [I]. Ask how a massless (10,1,3) gets its tree-level quartic.
    - Suppose the quartic is supersymmetric in form: D-terms, plus F-terms from cubic couplings. The field-theory
      analogue is then the minimal supersymmetric left–right model with triplets. Its D- and F-flat vacuum breaks
      electric charge (Kuchimanchi–Mohapatra, PRD 48 (1993) 4352; MI l.233) unless an extra triplet or adjoint is
      added (Aulakh–Benakli–Senjanović; the analogue of TJ). The string would then hand back the same bit.
    - At (5;5,5) the (10,1,3) comes from a twisted sector (HLC §6 item 3), so its quartic is not simply inherited from
      a supersymmetric parent. Settling how it is fixed is a question of literature and algebra.
- **Record seams that come with a computation** (VBL, "Left open by the record"):
  - O14, CSDR over N. [I] The CSDR vacuum is fixed by how the isometry group embeds in the higher-dimensional gauge
    group, so the bit most likely becomes a choice of embedding.
  - O3, two-loop sector energies. They escape the ¼/¾ identity, but they are energetic, and the prior is low.
  - O1, O5 and O17.
- **Untested doors:** H4; H7 (model-building, FD §8); the H10 algebras beyond E10 and T₂,₄,₆; H17, which reduces to H13
  (LR §2.4). *3 Nov: H4 and H7 are graded (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`): H4 CLOSED (data), given 𝒦; H7 split into H7a, CLOSED (theorem), given 𝒦, and H7b, MODEL-BUILDING.*
- **Emergence** stays OPEN-GENERIC.

## 4. Files

- `NOTE.md` (this file).
- `working/taf_b_coefficients.py` and `taf_b_coefficients_output.txt` (§2.1).
- `working/killing_spinor_gram.py` and `killing_spinor_gram_output.txt` (§2.2).
- Unrefereed; committed 5dfe441 (28 Oct).
