# The su(16) exchange on the whole Weyl density: a tree-level check of the two signs

*21 Oct 2026. Brief (the parent session, relaying the author's approval, "lets check your hunch quickly now"): does an
exchange on all 16 fermions supply both signs, or do the two signs pull apart? The object is the su(16)-adjoint
(uniform, traceless) exchange on the whole Weyl density M†M, the vacuum-bit loop's I5-01b mode (b), added to the
record's spectral quartic. Tree level only, frozen first, in a new folder.*

**Status: frozen before the run, run once (112 s), refereed in two passes. The first pass found 1 MUST-FIX,
7 SHOULD-FIX and 12 MINOR items, the second 0, 1 and 7; all are accepted and applied (§8), and every frozen label
stands. Uncommitted, by the author's instruction (N1). Written up for the record at the author's two requests of
21 Oct, in this order: "Yes: referee the su(16) check and write it up for the record. Nothing committed."; then,
relayed by the parent session, "Have the session referee the su(16) check, then draft a record addendum for my review:
qualify the 'independent sign' line and restate the obstruction as depth. Nothing committed." The parent session
drafts that addendum; §7 gives the wording the referee supports. No record file is touched.**

- **Files** (all in `working/`).
  - `SU16_FROZEN.txt`: the frozen protocol. The prefix's sha256 is 5d2854b6…59bc; witness 16:28:05 on 21 Oct, in the
    session scratchpad (`vacuum_su16_exchange_FREEZE_WITNESS.txt`). Post-run notes N1 (after the run) and N2 (after
    the referee) are below the prefix.
  - `su16_check.py`: the check. It imports the full-density test's `tv_check.py`, `fd_common.py` and
    `fd23_common.py` and, through them, `bd_common.py`, `gw_common.py`, `e2e_common.py` and `ro_common.py`, all
    unchanged; each verifies its own frozen prefix on import.
  - `dev/`: the pre-freeze tests (`su16_unit.py` and its run 1 output), the code at the freeze
    (`su16_check_at_freeze.py`), the freeze hashes (`freeze_file_hashes_SU16.txt`), and the table printer before the
    referee's m3 fix, with its output and the diff.
  - Run 1: `su16_check_run1_output.txt` and `su16_check_run1.json`.
  - `su16_note_tables.py`: this NOTE's tables, printed from run 1's JSON, plus two facts used in §2 and §3.6 (Tr M†M
    as a quadratic form, and the unbroken algebras). It was written after run 1 and is in no freeze hash file. Output:
    `su16_note_tables_output.txt`. Its first attempt failed on the record's numpy import-order guard and is kept as
    `su16_note_tables_run1_FAILED_numpy_import_order_output.txt`.
  - **Referee:** `referee.txt`, with its own matrices-only potential (`rcommon.py`) and checks r1–r9 in
    `referee_checks/`. Runs stopped or partly spoiled by a referee bug are kept and say so in their names.
- **Tags:** [R] record, [C] computed here, [C, ref] computed by the referee, [A] derived, [I] inference.

## 0. Result

**Main result: depth.** The exchange on the whole Weyl density orders the doublets together with the shape. But a light
up-type (top's) doublet's own vacuum is deeper than D5 throughout the window (DOUBLET-DEEPER), so at tree level, with
declared tree masses, the exchange cannot host a light top doublet at a stable D5 [C; A; C, ref]. It gives D5 no
orientation on the φ = 0 arena.
- **The object** [R; A]. V₄ = b[(1 − κ) Tr(M†M)² + (κ/16)(Tr M†M)²], with M = x·Y0 the 16 × 16 Weyl mass matrix
  (Majorana and Dirac blocks, L and R^c included) and b = 1/(8g²). That is the record's spectral quartic b Tr(M†M)²
  plus κ times W16 = −b[Tr(M†M)² − (Tr M†M)²/16], the exchange of the su(16)-adjoint (traceless) projection of the
  whole density, with no singlet: I5-01b's mode (b) [C, ref]. The exchange is declared, with the healthy (compact)
  sign for every component. Tree level at μ₀, one family, Pot80's normalisation.
- **The depth ratio.** With the tree H mass that puts D5 at ρ*, and a common bidoublet mass m_φ² Tr Φ†Φ tuned to make
  the up-type doublet massless at D5, the doublet's own vacuum is deeper than D5's by
  k_u²/(16Qd) = 2(4 − 3κ)²/((16 − 15κ)(4 − 2κ)): 1.118, 1.288, 1.552, 3.042 and 7.153 at κ = 1.01, 1.02, 1.03, 1.05
  and 1.06.
  - The excess, 4(κ − 1)(8 − 3κ)/((16 − 15κ)(4 − 2κ)), is positive on the whole window 1 < κ < 16/15.
  - The two tie exactly at κ = 1, where the quartic is the pure double trace (b/16)(Tr M†M)² = (g²/8)|x|⁴, which
    cannot tell the two condensates (or any two directions) apart.
  - It diverges at 16/15, where D5's quartic vanishes while the top portal and the doublet's quartic stay O(g²).
- **What happens to D5** [A; C, ref]. Tuned massless, D5 is a radial saddle: its exact effective quartic along the
  valley toward the doublet is d_eff = d − k_u²/(16Q) < 0. Merely light, it is at best metastable. With the sign that
  electroweak breaking at D5 needs, there is no vacuum with D5 and a small doublet vev.
- **The deepest state on the 80 fields** (κ = 1.01, 1.03, 1.06; this check's multi-start and the referee's own) is the
  doublet-only vacuum: H = 0 and a rank-one Φ, with su(4) ⊕ u(1) unbroken. Colour and B − L stay unbroken, and the
  electroweak doublet condenses at the PS scale.
- **Beyond this exchange** [A; C, ref].
  - For the whole family V₄ = α Tr(M†M)² + β (Tr M†M)², the functional family of SYNTHESIS's one-sign compression Q9,
    the tuned ratio is (α + 4β)²/((α + β)(2α + 16β)) > 1 wherever α < 0 < α + β. This is exact: the family is this
    slice up to scale.
  - In the uniform exchange class, one coupling per u(N) adjoint of a block density (M†M, J, J_L or HH†, with or
    without singlets), which contains the record's three exchanges, the tuned ratio is at least 1 wherever rank one is
    favoured. It equals 1 only at su(16)'s lower edge.
  - Outside that class the obstruction can be lifted. An exchange on the L–R block of M†M with its own, larger
    coupling lowers the top portal alone, and passes the tree-level test with declared masses. That is one more
    declared coupling, of the opposite sign to the bundle's SO(6,4) sign for that block (§5).

**The frozen labels (rule E8): ORDERING RIGHT-IN-WINDOW; RADIAL MARGINAL at κ = 1.000 and DOUBLET-DEEPER at 1.01, 1.02,
1.03, 1.05 and 1.06; HUNCH CONFIRMED** [C; C, ref]. Every number was derived in closed form before the run; the run
reproduces each to 2 × 10⁻¹³ or better, and the referee reproduces the run to 8 × 10⁻¹⁴ from the record's matrices.
- **What HUNCH CONFIRMED means.** E8's rule requires two things:
  - (i) ORDERING RIGHT-IN-WINDOW: the up-type doublet is the lighter one at D5 at every grid κ inside (1, 16/15);
  - (ii) DOUBLET-DEEPER at every one of them: a common bidoublet mass that makes that doublet light gives it a vacuum
    deeper than D5.
- The brief's hunch named (i) and the orientation. The orientation half is E2's separate result, not tested by E8:
  η_eff = 0 exactly on the φ = 0 arena, as I5-01b found. So the author's reading, "the exchange on all 16 fixes the
  ordering, and there is no tree-level orientation", is borne out (E3, E2). The main result is (ii).
- **The ordering comes from the L–R block** [C, ref]. Per unit κ, 8b·k_u gets −2 from Tr J², −2 from the L–R block and
  +1 from the double trace. That block is the θ-odd part of End(16). With the bundle's SO(6,4)-invariant kinetic terms
  its components are ghosts (ITER_05, I5-01a), and with that sign 8b·k_u = 4 + κ: the ordering never flips. So (i)
  holds for the declared compact exchange, not for the bundle's own sign.

## 1. What was frozen

`SU16_FROZEN.txt`, frozen at 16:28:05 on 21 Oct, before any verdict-deciding computation:
- E1, the model; E2, the window and η_eff on an eight-point κ grid (0.99–1.07); E3, the portals, the flip and the
  lighter doublet; E4, the bidoublet's quartic along each doublet, on the unitary direction and its minimum; E5, the
  tuned radial check (tree H mass, common bidoublet mass, the ratio k²/(16Qd) and its labels); E6, the SU(2)_R orbit
  under the tuning; E7, the 80-field tree multi-start at three κ; E8, the labels.
- Checks KS1 (the tensor against W16 from the matrices), KS3 (the φ = 0 closed form), KS4 (SU(2)_R invariance of the
  tuned tree potential) and KS5 (the odd-φ blocks vanish). The numbering skips KS2: no check of that name exists in
  the code or in any log (N2(d)).
- The parent's expectations, recorded as expectations only, and this session's derivation of each; the pre-freeze
  tests (`dev/su16_unit.py`, run 1, all pass); scope (tree level only, no GW run).
- **What the record already had** [R]. ITER_05's I5-01b: at the uniform point the exchange on the Majorana arena is
  −c(q − t²/16), so η_eff = 0 and D5 ties with every rank-one point (mode (b)); with the u(1) singlet there is no
  window (mode (d)). Its arena is H alone, where the θ-odd components have zero overlap; nothing on the bidoublet was
  computed there.

## 2. The model

- **The tensor** [C]. λ(κ) = λ_spec + κ λ_X16, with λ_X16 built from the blocks S_AB = (Y_A†Y_B + Y_B†Y_A)/2 of M†M:
  the full trace form with weight −b and the square of t16_AB = Re Tr S_AB with weight b/16. KS1 matches W16 from the
  matrices at 10 random points to 6.5 × 10⁻¹⁶; KS3 matches the φ = 0 closed form to 5.4 × 10⁻¹⁶; the odd-φ blocks
  vanish exactly (KS5). The referee's own potential matches λ_spec + κ λ_X16 to 6.1 × 10⁻¹⁶ [C, ref].
- **The projection** [A; C, ref]. W16 = −b|P − (Tr P/16) 1₁₆|² = −2b Σₐ (Tr TᵃP)² over the 255 generators of su(16)
  (Tr TᵃTᵇ = δᵃᵇ/2), with P = M†M. That is the exchange of the traceless projection of the whole density with no
  u(1) singlet; with the singlet at the same coupling it becomes −b Tr P², mode (d). On the Majorana arena,
  κW16 = −c(q − t²/16) with c = κb in ITER_05's normalisation (spectral quartic b q). So the su(16) window is
  b < c < 16b/15, against ITER_04's su(8) window b < c < 8b/7. In Pot80's H coordinates the term reads
  −(κ/b)(S − T²/16).
- **Tr M†M is a multiple of |x|²** [C; C, ref]. t16 = 4g² × 1 to 4 × 10⁻¹⁶ on all 80 coordinates. So at κ = 1 the
  quartic is (b/16)(4g²)²|x|⁴ = (g²/8)|x|⁴, invariant under O(80): every direction ties there. That is why κ = 1 is
  DEGENERATE in the window scan and MARGINAL in the radial check.
- **The normalisation against D_E** [C, ref]. The record's D_E gives Tr D_E² = 2 Tr M†M and Tr D_E⁴ = 2 Tr(M†M)²
  (five random points, to 13 digits).
- **Its place among the record's exchanges** [R; C, ref]. Per unit κ, the portals at D5 split by piece of the density
  (8b·k_u, 8b·k_d):

  | piece | 8b k_u | 8b k_d |
  |---|---|---|
  | −b Tr J² (the right-handed block) | −2 | 0 |
  | −b · 2 Tr(OO†) (the L–R block, θ-odd) | −2 | 0 |
  | −b Tr J_L² (the left-handed block) | 0 | 0 |
  | +(b/16)(Tr M†M)² (the double trace) | +1 | +1 |
  | **W16, the sum** | **−3** | **+1** |

  - The su(8) exchange of the e2e, GW and bidoublet tests acts on HH† alone, and leaves k_u = 4/(8b), k_d = 0.
  - The full-density test's exchange acts on J = (D_F²)_RR: the first row plus its own double trace, so
    k_u = (4 − κ)/(8b), and the flip is at κ = 2, outside its window.
  - The su(16) exchange adds the L–R block, so k_u = (4 − 3κ)/(8b) and the flip moves to κ = 1, the window's lower
    edge. Per unit κ it removes the whole cross term 4 = 2 + 2 (inside the window the single-trace cross term is
    4(1 − κ) < 0, and the double trace adds κ).
  - With the bundle's SO(6,4)-invariant kinetic terms the L–R block's components ((6,2,2) in Λ²; (6,2,2), (10,2,2)
    and (10̄,2,2) in Λ⁴) have negative norm and are ghosts (ITER_05 I5-01a; C8). Their exchange then enters with the
    opposite sign, 8b·k_u = 4 + κ, and the ordering never flips. The tuned up-type ratio is then 30 to 270 at
    κ = 1.01–1.06, diverging at 16/15 (referee r9). ITER_05's C5 pattern recurs here, now for the ordering.

## 3. Results [C; A]

### 3.1 The window and η_eff (E2)

| κ | R(D5) | R(spread) | label |
|---|---|---|---|
| 0.99 | 4.116484e-2 | 3.615347e-2 | NOT-RANK-ONE |
| 1.00 | 3.579551e-2 | 3.579551e-2 | DEGENERATE |
| 1.01 | 3.042619e-2 | 3.543756e-2 | RANK-ONE |
| 1.03 | 1.968753e-2 | 3.472165e-2 | RANK-ONE |
| 1.05 | 8.948879e-3 | 3.400574e-2 | RANK-ONE |
| 1.06 | 3.579551e-3 | 3.364778e-2 | RANK-ONE |
| 1.065 | 8.948879e-4 | 3.346881e-2 | RANK-ONE |
| 1.07 | −1.789776e-3 | 3.328983e-2 | UNBOUNDED |

- R = V₄/|x|⁴. R(D5) = (1 − 15κ/16)/(4b) and R(spread) = (2 − κ)/(64b), each to 7 × 10⁻¹⁷.
- **E2's sphere minimum is the H-sphere minimum** (m4). V₄ is even in φ, so a descent from bd_common's 54 φ = 0
  directions, D5, E and the spread point never leaves φ = 0. It equals R(D5) in the window, with singular values
  [1, 0, 0, 0] (rank one).
- **The window holds on all 80 fields** [A; C, ref]. For κ ≥ 1, V₄ ≥ b(1 − 15κ/16)(Tr M†M)² = R(D5)|x|⁴, since
  Tr P² ≤ (Tr P)² and Tr P = 4g²|x|². Equality holds only for rank-one M, that is rank-one H at φ = 0, so R(D5) is the
  exact 80-sphere minimum in the window. At κ = 0.99 the 80-sphere minimum is the unitary bidoublet direction,
  g²/8 = 0.0357955, below R(spread). No label changes.
- **η_eff_tree = R(D5) − R(E)** is below 8 × 10⁻¹⁷ in size at every κ. The φ = 0 quartic depends on S and T alone, so
  it is U(8)-invariant and this is exact: no orientation on the φ = 0 arena, here as in I5-01b.
- **An up-type vev would tilt it slightly** [A; C, ref] (m10). For κ > 1 the up portal is lowest on R-product points
  (§3.5), so a small up-type vev favours D5's orbit over E by O(v²ρ*²), with D5's sign. That is moot here, since the
  tuned doublet's vacuum is deeper than D5. It does fix the orientation in the L–R example of §5, and it is
  negligible against the loop-level tilts.

### 3.2 The portals and the ordering (E3)

- **8b·k_u = 4 − 3κ and 8b·k_d = κ** to 10⁻¹⁵, with zero up–down mixing at D5. κ_flip = 1.0 from the affine form.
- **The up-type doublet is the lighter one at every grid κ inside (1, 16/15)**: ORDERING RIGHT-IN-WINDOW. At κ = 1.000
  the two are equal.
- The splitting is small near the lower edge: k_d/k_u = κ/(4 − 3κ) is 1.04 at κ = 1.01, 1.13 at 1.03 and 1.29 at 1.06.
- The flip is carried by the L–R block (§2), and holds only for the healthy sign of that block's components.

### 3.3 The bidoublet's own quartic (E4)

- d_u = d_d = (g²/16)(4 − 2κ) exactly, and g²/8 = 0.0357955 on the unitary direction at every κ. E4's d_u and d_d are
  single coordinates; the quartic is constant over each doublet, to 3.5 × 10⁻¹⁷ on random doublet directions
  [C, ref].
- For κ > 1 the minimum on the φ sphere is a single doublet (Φ's singular values [1, 0]): a rank-one bidoublet, the
  m_t ≠ 0, m_b = 0 direction. At κ = 1 the φ sphere is degenerate (§2).

### 3.4 The tuned radial check (E5)

The tree H mass is mH² = −2Qρ*², with ρ* = r_w = 0.100057, so D5 sits at ρ*. The common bidoublet mass is
m_φ² = −k_u ρ*², which makes the up-type doublet massless at D5. Then D5's depth is −Qρ*⁴, the doublet-only vacuum's
is −k_u²ρ*⁴/(16d), and their ratio is k_u²/(16Qd) (Q = V₄ at D5's unit-T point).

| κ | 8b k_u | 8b k_d | d (one doublet) | Q | ratio | d_eff | V(D5) | V(doublet) | radial |
|---|---|---|---|---|---|---|---|---|---|
| 1.000 | 1.00 | 1.00 | 0.0357955 | 0.143182 | 1.000000 | 0 | −1.43508e-5 | −1.43508e-5 | MARGINAL |
| 1.01 | 0.97 | 1.01 | 0.0354376 | 0.121705 | 1.118122 | −4.19e-3 | −1.21982e-5 | −1.36391e-5 | DOUBLET-DEEPER |
| 1.02 | 0.94 | 1.02 | 0.0350796 | 0.100227 | 1.288047 | −1.01e-2 | −1.00456e-5 | −1.29392e-5 | DOUBLET-DEEPER |
| 1.03 | 0.91 | 1.03 | 0.0347217 | 0.0787501 | 1.552202 | −1.92e-2 | −7.89296e-6 | −1.22515e-5 | DOUBLET-DEEPER |
| 1.05 | 0.85 | 1.05 | 0.0340057 | 0.0357955 | 3.042105 | −6.94e-2 | −3.58771e-6 | −1.09142e-5 | DOUBLET-DEEPER |
| 1.06 | 0.82 | 1.06 | 0.0336478 | 0.0143182 | 7.153191 | −0.207 | −1.43508e-6 | −1.02654e-5 | DOUBLET-DEEPER |

- **The closed form** [A; C; C, ref]: ratio = 2(4 − 3κ)²/((16 − 15κ)(4 − 2κ)), matched to 2 × 10⁻¹³ here and to
  10 digits by the referee. Its excess, 4(κ − 1)(8 − 3κ)/((16 − 15κ)(4 − 2κ)), increases across the window. It
  vanishes only at κ = 1, where everything ties (§2), and diverges at 16/15, where D5's quartic Q = (16 − 15κ)/(16b)
  vanishes while k_u and d stay finite.
- **The valley is exact at tree level** [A; C, ref] (S3). Only the radial mode couples to φ_u² at D5. The rank-raising
  modes do not move H†H at first order, and the flat orbit directions have zero coupling (§3.5). So d_eff is the light
  doublet's full effective quartic: the full Schur complement over the 72 H modes equals k_u²/(16Q) to 2 × 10⁻¹³, and
  minimising V over all of H at fixed φ reproduces d_eff to 7 digits. The tuned D5's 80 × 80 Hessian has no negative
  mode and 19 zero modes (15 in H, the flat rank-one orbit; 4 in φ_u). D5 falls along the valley at quartic order.
- **With the tuning, D5 is the plane's only interior stationary point** for any det ≠ 0 [A; C, ref] (m11): the tuned
  2 × 2 system reduces to (R − ρ*², P) = 0. The heavy planes' mixed points are genuine saddles (det < 0).
- **Light rather than massless does not rescue D5** [A; C, ref] (M1). Let ε be the up-type doublet's mass² at D5.
  The valley is then V(D5) + (ε/2)φ² + d_eff φ⁴.
  - For ε > 0, D5 is a metastable minimum behind a barrier ε²/(16|d_eff|): 2.8 × 10⁻⁸ |V(D5)| at κ = 1.03 for
    ε = 10⁻⁴ k_u ρ*², and 2.8 × 10⁻⁴ |V(D5)| for ε = 10⁻² k_u ρ*².
  - The doublet's vacuum stays deeper, by (1 − ε/(k_u ρ*²))² times the massless ratio (1.551892 and 1.5213 there,
    against 1.552202).
  - For ε < 0, the sign electroweak breaking at D5 needs, there is no stationary point with a small doublet vev; the
    field runs to the doublet-only vacuum (the referee's 80-field run at κ = 1.03).
  - So in this class no vacuum has D5 together with a light, slightly broken up-type doublet.
- **The whole family** [A; C, ref] (m6, S6). For V₄ = α Tr(M†M)² + β (Tr M†M)²:
  - 8b²k_u = 4α + 16β and 8b²k_d = 16β;
  - d(one doublet) = g⁴(2α + 16β) and d(unitary) = g⁴(α + 16β);
  - Q = (α + β)/b².

  So rank one, k_u < k_d and the single-doublet minimum all turn on the one sign α < 0, and boundedness on rank one is
  α + β > 0. On that region the tuned ratio is (α + 4β)²/((α + β)(2α + 16β)) = 1 − α(α + 10β)/((α + β)(2α + 16β)),
  above 1 throughout.
  - The statement is exact, not only by linearity. Each ray α < 0 < α + β meets the su(16) slice
    (α, β) = (b(1 − κ), bκ/16) exactly once, and with the tuned masses scaled alike the whole tuned potential is
    homogeneous, V(sα, sβ) = sV. The referee checked the formulas at nine off-slice points (to 6.5 × 10⁻¹⁶), and an
    80-field run at three times the κ = 1.03 point gives exactly three times the global V.
  - SYNTHESIS's Q9, −c₁ Tr D_F⁴ + c₂(Tr D_F²)², is this family with α = −2c₁ and β = 4c₂ (the record's D_E, §2). Its
    condition c₂ > c₁ > 0 is β > 2|α|, κ < 32/31 on the slice, inside the region above.
  - The formulas reproduce the record's own Q9 numbers exactly: P2's (16-dimensional trace, c₂/c₁ = 3/2:
    k_u/k_d = 5/6, d_one/d_unitary = 22/23 = 5.5/5.75) and P4 R1-5's (32-dimensional, the same ratio: 11/12 = 22/24
    and 46/47 = 23.0/23.5).

### 3.5 The orbits under the tuning (E6)

- The tree H mass (∝ Tr HH†) and the common bidoublet mass (∝ Tr Φ†Φ) are SU(2)_L × SU(2)_R-invariant, so the tuned
  tree potential is too (KS4: 3.8 × 10⁻¹⁵ under the three SU(2)_R generators).
- **D5's SU(2)_R orbit** (E6). At D5 rotated by π/2 and π, V − V(D5) is below 10⁻¹⁴ relative, and the φ mass spectrum
  is D5's: four zero modes (the tuned up-type doublet) and four at (k_d − k_u)ρ*² = (κ − 1)ρ*²/(2b), from
  1.1 × 10⁻⁴ at κ = 1.01 to 6.9 × 10⁻⁴ at 1.06. **ORBIT-STABLE at 1.01–1.06.**
- **The whole rank-one orbit** [A; C, ref] (S4). With η_eff = 0 the flat directions at D5 are the whole rank-one U(8)
  orbit: 15 directions, 9 of them Goldstones and 6 accidental. Along it the lowest φ portal is
  [4(1 − κ) r + κ]/(8b) ≥ k_u, with r the R marginal's top weight, and equality only on R-product points (r = 1).
  E has r = 1/2 and portal (2 − κ)/(8b) on all eight φ. So the orbit adds no instability under the common mass.
- At κ = 1.000 the frozen rule prints "False" (N1(b)). All eight φ masses vanish there (|eigenvalues| < 10⁻¹⁸), so the
  rule's relative tolerance collapses to 4 × 10⁻²⁸ and rounding trips it. The orbit is flat and every φ direction is
  massless: degenerate, not unstable. The orbit does not enter E8.

### 3.6 The 80-field tree multi-start (E7)

| κ | starts | global V | D5 V | ratio | global minimum | label |
|---|---|---|---|---|---|---|
| 1.01 | 187 | −1.36391e-5 | −1.21982e-5 | 1.118 | H = 0, rank-one Φ, abs(φ) = 0.1401 | GLOBAL-IS-DOUBLET |
| 1.03 | 187 | −1.22515e-5 | −7.89296e-6 | 1.552 | H = 0, rank-one Φ, abs(φ) = 0.1371 | GLOBAL-IS-DOUBLET |
| 1.06 | 187 | −1.02654e-5 | −1.43508e-6 | 7.153 | H = 0, rank-one Φ, abs(φ) = 0.1322 | GLOBAL-IS-DOUBLET |

- The starts are the full-density test's arena set around D5 (far starts out to 80 ρ* included), the doublet-only
  points along φ_u and φ_d, D5 and its rotations, E at D5's radius, and the plane's mixed point where it exists.
- All 12 polished endpoints at each κ reach the doublet-only depth, and none is deeper than the planes.
- **The referee's own search agrees** [C, ref]. Its own potential, 128 starts per κ (far starts at 10, 30 and 80 ρ*
  included) and per-start L-BFGS-B find the doublet-only depth to 10⁻⁹ from 103, 105 and 100 starts, and nothing
  deeper.
- **The global vacuum is the wrong one** [C; C, ref]. Its H share is at most 2.3 × 10⁻¹⁵, and Φ has rank one. At the
  plane's point √P·E_U (Re Φ₀₀; `su16_note_tables_output.txt`, FACT 2) its unbroken algebra is su(4) ⊕ u(1),
  dimension 16, with the u(1) diagonal in su(2)_L ⊕ su(2)_R; D5's is su(3) ⊕ su(2)_L ⊕ u(1), dimension 12. The
  referee confirms dimension 16 at its own minimisers.
  - So colour and B − L stay unbroken, there is no Majorana condensate, and the electroweak doublet condenses at the
    PS scale (abs(φ) ≈ 0.93–0.99 √2ρ*).
  - Electric charge is conserved. The unbroken u(1) is conjugate to T3L + T3R, and B − L lies in the unbroken su(4).
    The referee finds Q_EM x = 0 at the plane point, and after an SU(2)_L alignment at its own minimisers.

## 4. Run history and post-run notes [C]

- **Pre-freeze:** `dev/su16_unit.py`, run 1, all pass: U1 the tensor on a random Y (8.3 × 10⁻¹⁶); U2 the φ = 0 closed
  form at κ = 0, the record's model (5.2 × 10⁻¹⁶); U3 SU(2)_R invariance of the record's tree potential with invariant
  masses (6.8 × 10⁻¹⁵); U4 the Weyl rotation by π maps D5 to the R-down orientation.
- **The freeze:** 16:28:05 on 21 Oct, with the prefix's hash pinned in `su16_check.py`, the code archived in `dev/`
  and the witness in the scratchpad.
- **Run 1:** one process, exit 0, 112 s (16:30:33–16:32:26). `su16_check.py` is byte-identical to its frozen copy.
  Checks: KS1 6.5 × 10⁻¹⁶, KS3 5.4 × 10⁻¹⁶, KS4 3.8 × 10⁻¹⁵, KS5 0.
- **N1** (after run 1): nothing is committed, by the author's instruction. Three readings of the output against the
  frozen rules, none changing a label:
  - (a) KS5 is coded relative to max|λ|; its value is exactly 0;
  - (b) the κ = 1.000 orbit "False" (§3.5);
  - (c) the light plane at κ = 1.02 lists a "mixed" point at D5's R with P = 1.3 × 10⁻¹⁷, rounding of a 2 × 2 solve
    whose only solution with this tuning is D5. It is a saddle, excluded from the minima, and no label uses it. The
    heavy planes use the light doublet's d, which equals the heavy one's exactly.
- **After N1:** `su16_note_tables.py` was written for this NOTE (files list).
- **The referee** (`referee.txt`; §8): every label stands and N1 is accurate. It found 1 MUST-FIX, 7 SHOULD-FIX and
  12 MINOR items, all applied here, in N2 and in the table printer.
- **N2** (after the referee) records the readings that bear on the frozen text: E2's sphere minimum is the H-sphere
  minimum; the code's tolerances (m5); "κ > 1" for the single-doublet minimum (m2); the missing KS2 (m7); the S2
  scope; and M1. It also records the printer's m3 fix. The earlier printer, its output and the diff are in `dev/`.
- **The second pass** (`referee.txt`, SECOND PASS; check r10): the dispositions are applied correctly and N2 is
  accurate. It found 0 MUST-FIX, 1 SHOULD-FIX and 7 MINOR items, all applied here and in N3. N3 corrects N2's "all
  are applied in NOTE.md" (SP-m7).

## 5. What it means [I]

- **The hunch, as the parent put it:** the exchange on the whole density fixes the doublet ordering but loses the
  orientation, so no single exchange gives both signs. The check bears out both halves at tree level:
  - the ordering flips with the shape at κ = 1, so inside the window the up-type doublet is the lighter one at D5. It
    flips through the exchange's L–R block, so only for the declared compact exchange; with the bundle's
    SO(6,4)-invariant kinetic terms it does not flip (§2);
  - there is no orientation on the φ = 0 arena (η_eff = 0), as I5-01b found.
- **But the ordering cannot be used** (E8's "pull apart"). The same coupling that orders the doublets makes a light
  up-type doublet's own vacuum deeper than D5 throughout the window. Tuned massless, D5 is a radial saddle; merely
  light, it is at best metastable. The deepest state on the 80 fields is a pure bidoublet condensate, with
  Pati–Salam's colour and B − L unbroken.
- **Claim (a), in the wording the referee supports** [C; A; C, ref]: "With the su(16)-adjoint exchange on the whole
  Weyl density M†M (one coupling, no singlet, a declared compact multiplet; tree level at μ₀, one family), one
  coupling κ supplies both the rank-one sign of the Majorana quartic and the doublet ordering. Both flip at κ = 1, so
  in the window 1 < κ < 16/15 the up-type (top's) doublet is the lighter one at D5. But in the mass-tuning class (a
  tree H mass ∝ Tr HH† and a common bidoublet mass tuned to make the up-type doublet light at D5), the light top
  doublet's own vacuum is deeper than D5 throughout the window, by 2(4 − 3κ)²/((16 − 15κ)(4 − 2κ)) > 1. Tuned
  massless, D5 is a radial saddle; merely light, it is at best metastable. The two tie exactly at κ = 1, where the
  quartic is the pure double trace (b/16)(Tr M†M)² = (g²/8)|x|⁴, which cannot tell the two condensates (or any two
  directions) apart. The exchange gives no orientation on the φ = 0 arena (η_eff = 0). The ordering flip is carried
  by its L–R (θ-odd) block; with the bundle's SO(6,4)-invariant kinetic terms those components are ghosts, and the
  ordering does not flip."
- **Claim (b), in the wording the referee supports** [C, ref]: "In the uniform exchange class (one
  coupling per u(N) adjoint of a block density M†M, J, J_L or HH†, with or without singlets), which contains the
  record's three exchanges, and in SYNTHESIS's Q9 family, a mass-tuned light top doublet's vacuum is at least as deep
  as D5 wherever rank one is favoured. The ratio is 4/(8 − 7κ), (4 − κ)/(8 − 7κ) and 2(4 − 3κ)²/((16 − 15κ)(4 − 2κ))
  for the three, and equals 1 only at su(16)'s lower edge. Across each window D5's quartic falls from the double trace
  alone (8g²/N at the lower edge) to zero, while the top portal and the doublet's quartic stay O(g²). The su(16)
  exchange gets the ordering right and still fails, so in this class the obstruction is depth, not only the ordering
  sign. It is a property of the uniform coupling, not of exchanges as such: an exchange on the L–R block with its own,
  larger coupling lowers the top portal and passes the tree-level test with declared masses. That is one more declared
  coupling, and the opposite of the bundle's SO(6,4) sign for that block."
  - The class result rests on the Q9 family's theorem (§3.4) and on the referee's scan of the class: 400 000 samples,
    10 993 of them with rank one favoured, bounded on rank one and d > 0, 539 of those with k_u < k_d. After
    refinement the minimum tuned ratio is 1.000000000, only at su(16)'s κ = 1 with the other couplings zero.
  - **The L–R example** [C, ref]. Add an exchange on the L–R block with extra coupling c (in units where W16's own
    L–R coupling is κ). The tuned ratio becomes 2(4 − 3κ − 2c)²/((16 − 15κ)(4 − 2κ)), below 1 for c in
    (0.0898, 0.8202) at κ = 1.03, a coupling about 9–80% above the rest; 9–17% if D5 is also to stay the quartic's
    80-sphere minimum.
    - With the top doublet tuned massless, D5's rank-one orbit is the global minimum (c = 0.10, 0.15 and 0.30).
    - With it slightly tachyonic at D5 (ε = −10⁻³ k_u ρ*²), the global minimum is D5 plus a small up-type vev
      (0.16, 0.064 and 0.028 ρ* at c = 0.10, 0.15, 0.30), R-product at all three and gauge-equivalent to the
      constructed point where checked (0.10), with SU(3) × U(1)_EM unbroken (dimension 9) and only the 12 Goldstones
      as zero modes.
    - That repair is a declared PS-only choice (ITER_05's C3, "the tie is lost"), against the bundle's sign for that
      block. It is model building, not a derivation.
- **The record's one-sign compression, read at tree level** [I; C, ref] (S6). SYNTHESIS's Q9 claimed that one flipped
  sign does three jobs. This check confirms all three at tree level on the linear 80-field arena, for the whole Q9
  family:
  - rank one: the whole rank-one orbit, with the orientation free (η_eff = 0), as P2's note (1) says of the linear
    arena;
  - an up doublet lighter than the down doublet;
  - a rank-one bidoublet.

  It adds that with tree masses tuned to make the up-type doublet light at D5, the family's deepest state is that
  doublet's, not D5: (α + 4β)²/((α + β)(2α + 16β)) > 1 on the whole bounded region, which contains Q9's c₂ > c₁ > 0.
  Without that tuning (a heavy bidoublet, say) the vacuum is D5's rank-one orbit. Q9's positive finding was
  radiative (its one-loop flow breaks PS along the SM direction); that version is not tested here. Any exchange
  realisation of Q9's sign carries the S2 qualifier.
- **Against the full-density test** [R; I]. There the exchange on J left the up-type doublet heavier in the whole
  window. That test put its tuned mass on the up-type coordinates alone (`tv_check.py`, M2 = mH²·PH + μ²·PU), and D5
  became a saddle along its radial valley and its SU(2)_R orbit. A common mass tuned to that doublet would have made
  the down-type doublet tachyonic; that this was the motive is an inference (TV_FROZEN and S23_FROZEN only declare
  M(μ₀) = m_u² P_u). Here the ordering is right and a common mass suffices, so the orbit saddle goes, but the radial
  saddle remains.
- **What would change it** [A; C, ref] (S5). Within the mass-tuning class, D5 needs k_u² < 16Qd: the light doublet's
  quartic raised past k_u²/(16Q), or the top portal lowered.
  - A declared δ (Tr Φ†Φ)² with δ > −d_eff (4.2 × 10⁻³, or 12% of d, at κ = 1.01; 1.9 × 10⁻² (55%) at 1.03; 0.21
    (6×) at 1.06) is necessary and sufficient for D5's local stability at tree level, given the exact valley (§3.4)
    and the stable orbit (§3.5).
  - With δ = 1.05 and 1.5 × (−d_eff) at κ = 1.03, the referee's 80-field search finds D5's rank-one orbit global,
    degenerate at tree level with every rank-one point, E included.
  - Lowering the top portal is the L–R example above.
  - Either way it is one more declared input.
- **Model building throughout.** The exchange (with its compact sign), the tree H mass and the bidoublet mass are
  declared. Nothing here derives D5 or a light doublet from the bundle.

## 6. Scope and limits

- **Tree level at μ₀,** one family. No running, no loops, no GW run (the brief's scope). η_eff beyond tree level was
  not computed.
- **The exchange is declared** with the healthy (compact) sign for every component of the su(16) adjoint. With the
  bundle's SO(6,4)-invariant kinetic terms the L–R components are ghosts and the ordering result does not hold (§2).
- **The mass-tuning class:** a tree H mass ∝ Tr HH† and a common bidoublet mass ∝ Tr Φ†Φ, both SU(2)_L × SU(2)_R
  invariant. An SU(2)_R-breaking term, or a radiative (no-tree-mass) version, is outside the check.
- **The grids are discrete:** the window and the labels are read at the grid points; the closed forms cover the
  interval. The multi-starts run at three κ with finite start sets, far starts included, here and in the referee's
  own search.
- **The family statement** (§3.4) is exact by homogeneity and was checked at nine off-slice points by the referee. The
  uniform-class statement rests on the referee's sampled scan with refinement. Beyond that class claim (b) does not
  hold (the L–R example).

## 7. Record updates (none applied here)

The author asked for a record addendum "for my review: qualify the 'independent sign' line and restate the obstruction
as depth". The parent session drafts it. The referee checked the proposed lines against START_HERE, SPEC J3 and the
LEDGER (S7) and supports this wording (`referee.txt`, OVERALL ASSESSMENT, "Sec. 7"):
- **The full-density test's NOTE §6** (a dated pointer): "On the whole Weyl density M†M (the su(16)-adjoint exchange,
  notes/vacuum_su16_exchange_2026-10/, refereed), the ordering flips with the shape at κ = 1, through the exchange's
  L–R block. Inside its window 1 < κ < 16/15 the up-type doublet is the lighter one at D5, so a common bidoublet mass
  tunes it light without the SU(2)_R-orbit saddle found here. The radial obstruction remains: the tuned doublet's own
  vacuum is deeper than D5 throughout that window (tree level, μ₀), and the exchange gives no orientation on the
  φ = 0 arena."
- **The vacuum-bit loop's LEDGER** (under "Taken up outside the loop"): "I5-01b mode (b) on the 80 fields (the su(16)
  exchange on the whole Weyl density; tree level, refereed): the doublet ordering flips with the shape at κ = 1
  (through the L–R block, healthy only with compact kinetic terms), and the bidoublet's minimal direction is rank one.
  But η_eff = 0 on the φ = 0 arena, and a mass-tuned light up-type doublet's vacuum is deeper than D5 in the whole
  window 1 < κ < 16/15. It fails TARGET sec. 4's light up-type doublet in the mass-tuning class. MODEL-BUILDING."
- **START_HERE, the vacuum line.**
  - After l.736 add: "On the whole Weyl density (the su(16) exchange, declared with the healthy sign for its L–R
    block) it does reverse it, at κ = 1 together with the shape. But a mass-tuned light top doublet's vacuum is then
    deeper than D5 throughout the window (tree level; notes/vacuum_su16_exchange_2026-10/)."
  - l.738 becomes: "What could supply (ii) here is a declared term that makes the up-type doublet the lighter one at
    D5 and keeps D5 stable once it is tuned light (k_u² < 16Qd at D5), or one that breaks SU(2)_R in the H sector.
    The su(16) exchange does the first but not the second."
  - The screen (l.746–748): "it must make the up-type doublet light at D5 while D5 stays stable: with an
    SU(2)_R-invariant H sector, the up-type doublet the lighter one at D5 and k_u² < 16Qd (the full-density and
    su(16) tests), using something other than a positive fermion-induced functional."
- **START_HERE, the 21 Oct note on Q9** (l.948–957), add: "On the whole Weyl density (the su(16) exchange, whose
  quartic is Q9's functional up to scale) the ordering does flip with the shape, as Q9 says, through the exchange's
  L–R block (healthy only with compact kinetic terms). But at tree level, with masses tuned to make the up-type
  doublet light at D5, that doublet's vacuum is deeper than D5 in the whole window. So in every realisation the
  record has computed, (ii) stays an independent requirement."
- **SPEC J3.**
  - l.246, add: "On the whole Weyl density (su(16), with the compact sign for its L–R block) it is the lighter one
    for κ > 1, but a mass-tuned light up-type doublet's vacuum is then deeper than D5 in the whole window (tree
    level)."
  - l.249–250 become: "So in this class J3's two halves are two declared inputs: the orbit's sign, and a light up-type
    doublet at a stable D5. A candidate must make the up-type doublet light at D5 while D5 stays stable."
  - The J3 row (l.413), add: "; su(16) on M†M: ordering right, depth fails (21 Oct,
    notes/vacuum_su16_exchange_2026-10/)".
- **SYNTHESIS Q9** (a dated note): "Q9's functional is α Tr(M†M)² + β (Tr M†M)² with α = −2c₁, β = 4c₂ (the
  record's D_E), which is the su(16)-adjoint exchange's quartic up to scale (an exchange gives it only with healthy,
  compact L–R components; with SO(6,4)-invariant kinetic terms they are ghosts and the doublet ordering does not
  flip). At tree level on the linear 80-field arena
  it does Q9's three jobs: rank one (the whole rank-one orbit; the orientation stays free), an up doublet lighter than
  the down one, and a rank-one bidoublet. But with tree masses tuned to make the up doublet light at D5, that
  doublet's own vacuum is deeper than D5 on the whole bounded Li region: (α + 4β)²/((α + β)(2α + 16β)) > 1 for
  α < 0 < α + β. Q9's c₂ > c₁ is β > 2|α|. The radiative version was not tested (notes/vacuum_su16_exchange_2026-10/,
  refereed)."
  - Optionally: a traceless-adjoint exchange of healthy heavy fields gives Q9's sign pattern, a negative single trace
    with a positive double trace (TJ D1's "the exchange of an adjoint has the Li sign automatically"). That narrows
    P4 R2-Q9's attack 3, which assumed a singlet coupling to Tr D_F².

## 8. Referee and dispositions

The referee's report is `working/referee.txt` (21 Oct), with its own potential (`rcommon.py`) and checks r1–r9 in
`working/referee_checks/`. Runs stopped or partly spoiled by a referee bug are kept and say so in their names.
- **Protocol:** compliant. The prefix, pin, witness and freeze file agree, the code equals its frozen copy, the
  pre-freeze tests ran before the freeze, and N1 is accurate. Git status showed only this folder, untracked.
- **Every frozen label stands**, with every deciding number reproduced from the record's matrices to 8 × 10⁻¹⁴.
- **The author's questions:** the projection is confirmed (§2); claims (a) and (b) are answered in §5, in the
  referee's wording; the label is spelled out in §0.
- **Counts:** the first pass found 1 MUST-FIX, 7 SHOULD-FIX and 12 MINOR items; the second pass (`referee.txt`, SECOND
  PASS, after the rewrite) found 0, 1 and 7. All are accepted and applied.

| item | disposition |
|---|---|
| M1, a light (not massless) doublet leaves D5 metastable, not a saddle | Accepted. §3.4's bullet replaced by the referee's analysis (barrier ε²/(16 abs(d_eff)), no small-vev vacuum for ε < 0); §0 and §5 say "tuned massless, a radial saddle; merely light, at best metastable". N2(f). |
| S1, spell out HUNCH CONFIRMED; lead with depth; keep the brief's two signs apart from E8's pair | Accepted. §0 leads with the depth result and spells out the label in the referee's wording; §5 drops "in E8's sense". |
| S2, the ordering flip is carried by the L–R (θ-odd) block, ghosts with SO(6,4) kinetic terms | Accepted. The portal table and the ghost-sign variant in §2; the qualifier in §0, §3.2, §5 and §6, and in the §7 lines for the full-density NOTE, the LEDGER, START_HERE (after l.736 and the Q9 note), SPEC J3 l.246 and SYNTHESIS (the last four after SP-S1); N2(e). |
| S3, the radial valley is exact | Accepted (§3.4): the Schur complement, the H-minimised valley and the Hessian (0 negative, 19 zero modes). |
| S4, the whole rank-one orbit is stable under the tuning | Accepted (§3.5): the lowest portal [4(1 − κ)r + κ]/(8b) ≥ k_u, equality on R-product points. |
| S5, the rescue is necessary and sufficient locally, has a global test, and has a second route | Accepted (§5): δ > −d_eff; the referee's 80-field result at κ = 1.03 (D5's orbit global, degenerate with E); the L–R route. |
| S6, scope the Q9 paragraph | Accepted (§3.4, §5): rank one means the orbit; "tuned to make the up-type doublet light"; c₂ > c₁ is β > 2 abs(α); P2's and P4's numbers cited. |
| S7, the proposed record lines leave record sentences inaccurate; the screen must ask for a light doublet | Accepted. §7 now carries the referee's wording for every line, including START_HERE l.738 and the screen. Not applied: the parent session drafts the addendum. |
| m1, the H share "below 2 × 10⁻¹⁵" | Accepted (§3.6): at most 2.3 × 10⁻¹⁵. |
| m2, "κ ≥ 1" for the single-doublet minimum | Accepted: "κ > 1" in §3.3 (the §0 bullet was removed in the rewrite); N2(c) for the frozen expectation. |
| m3, the printer's FACT 1 constant | Accepted: relabelled 4g²; the earlier script, output and diff are in `dev/`. |
| m4, E2's sphere minimum is the H-sphere minimum; the 80-field bound | Accepted (§3.1; N2(a)). |
| m5, code readings not in N1 | Accepted (N2(b); §3.3 for d). |
| m6, the family statement is exact by homogeneity | Accepted (§3.4, §6). |
| m7, no KS2 | Accepted: a numbering gap, with no check of that name in the code or any log (§1; N2(d)). |
| m8, FACT 2 is at the plane point | Accepted (§3.6), with the referee's confirmation at its own minimisers. |
| m9, "removes the whole cross term" is per unit κ | Accepted (§2). |
| m10, "no orientation" is a φ = 0 statement; the up-vev tilt | Accepted (§0, §3.1, §5). |
| m11, D5 the plane's only interior stationary point with the tuning | Accepted (§3.4). |
| m12, the full-density test's motive is an inference | Accepted (§5): stated as an inference, with what the frozen texts declare. |

**Second pass** (after the rewrite of this NOTE and N2; check r10). The dispositions above are applied correctly, N2 is
accurate, and every number taken from the referee's checks is quoted correctly. The referee also closed a gap in its
own logs. r8 printed unbroken dimension 4 for the L–R example at c = 0.10 and 0.15, a tolerance artefact. After
polishing, the minimiser has dimension 9 and equals the constructed D5 + vev point up to gauge.

| item | disposition |
|---|---|
| SP-S1, three §7 lines lacked the S2 qualifier | Accepted. START_HERE (after l.736 and the Q9 note), SPEC J3 l.246 and SYNTHESIS now carry it, in the referee's wording; the S2 row lists the lines. The parent's addendum draft should carry it too. |
| SP-m1, the §0 lead needs its scope | Accepted: "at tree level, with declared tree masses". |
| SP-m2, "30 to 270 in the window" | Accepted (§2): "at κ = 1.01–1.06, diverging at 16/15". |
| SP-m3, claim (b)'s tag | Accepted (§5): [C, ref]. |
| SP-m4, the L–R example's R-product statement | Accepted (§5): R-product at all three couplings, and gauge-equivalent to the constructed point where checked. |
| SP-m5, the m2 row cited §0 | Accepted (the m2 row). |
| SP-m6, the status line's author request | Accepted: both requests are quoted, in their order. |
| SP-m7, N2's "all are applied in NOTE.md" | Accepted: N3 corrects it to "in NOTE.md, N2 and the table printer". |
