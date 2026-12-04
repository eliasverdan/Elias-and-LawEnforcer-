# Three-family NLL vacuum band for the declared su(8)-adjoint exchange

**Status (19 Oct 2026): complete and refereed in three passes, with no open MUST-FIX or SHOULD-FIX (§12);
uncommitted.**

*19 Oct 2026. Brief (from the session that started this one): "Compute, as a frozen test, the next-to-leading-log (NLL)
vacuum band for the declared su(8)-adjoint exchange at one coupling, now with the record's THREE-family Majorana and
Dirac structure instead of one family ... does a proper three-family treatment put the reference coupling κ_ref = 1.07
inside the band, and how wide is the band? ... Report the dependence on the family Yukawa hierarchy."*

- **Files** (all in `working/`).
  - **Frozen protocol:** `E3F_FROZEN.txt`.
    - The frozen prefix is the first 20646 bytes, sha256 `832f9955…1014`. This session could not commit, so the hash and
      time were written to the side-session notes folder before any run (`vacuum_e2e_3fam_FREEZE_WITNESS.txt`).
    - Below the prefix are the dated post-run notes N1–N16 and the reported additions A1–A7, each with its reason.
  - **Code:**
    - `e3f_common.py`: the three-family model, the NLL potentials and the exact ray evaluation;
    - `e3f_engine.py` (engine stages), `e3f_bands.py` (ray bands), `e3f_multistart.py` (D7), `e3f_q1.py` (Q1f–Q1i);
    - `e3f_driver*.py` and `e3f_stop_phaseE.ps1` (queues), `e3f_np_check.py` (N4), `e3f_deps.py`;
    - `e3f_budget.py` (A1), `e3f_a2_bau_textures.py` (A2), `e3f_a3_reduction.py` (A3), `e3f_a4_map.py` (A4),
      `e3f_q5_t0.py` (Q5), `e3f_slopes.py`, `e3f_summary.py` (labels and A5(a)).
  - **Runs:** `*_output.txt` and `*.json`. Failed or stopped runs are kept with FAILED or STOPPED in the name; script
    diffs after cited runs are in `dev/`.
  - **Engine:** the record's `notes/rankone_orientation_2026-10/working/ro_common.py` and the one-family test's
    `notes/vacuum_e2e_2026-10/working/e2e_common.py`, imported unchanged.
  - **Referee:** `working/referee.txt` (three passes) and its own checks in `working/referee_checks/` (r0–r14, r14b).
- **Tags:** [R] record, [C] computed here, [C, ref] computed by this test's referee, [A] derived, [I] inference.
  The one-family test's referee checks are cited as "one-family r3, r6, r7"; this referee's as "the referee's r0–r14".

## 0. Result

**Labels (the frozen rule, N1 and N2): the record texture is OUTSIDE; the class is HIERARCHY-DEPENDENT.** Of the 14
record-class textures, 8 admit κ_ref in both treatments (P-U, A(1), A(0.5), A(0.375), B(0), B(0.5), T2(0), T2(0.023)),
2 are TREATMENT-DEPENDENT (A(0.3125) and A(0.296875): inside at N1, outside at N2), and 4 exclude it (P-H, A(0.1),
A(0.25), A(0.28125)). The labels are `e3f_summary_run4`'s.
- Every admission is multi-start confirmed in both treatments (N1 55 of 55 tasks, N2 14 of 14).
- Where few starts reach D5's orbit, the referee's basin-free searches find no competitor (r6 and r12 at N1, r11 at
  N2).
- The two TREATMENT-DEPENDENT labels rest on where N2 puts the D5 point (below; §10).

- **Three families enter as shapes, not as a number** [R; A]. The canonical Majorana Yukawa has Tr(Y_M†Y_M) = 8g²
  summed over families, with the three-family-normalised g.
  - At N1, family content enters only through the Majorana hierarchy ρ_M = Σf̂⁴, the Dirac–Majorana overlap
    c = tr(F̂†F̂ D̂†D̂) and the Majorana spectrum f̂. N2 also depends on the Dirac shape beyond c.
  - With one dominant family the model *is* the one-family test. The one-family referee's ×3 illustration
    (Tr = 24g², tree fixed) is not a record texture.
- **The record texture excludes κ_ref** [C]. P-H is one dominant family; DIP's data-fixed type-I texture T0 equals it to
  10⁻⁵.
  - N1 band [1.0144, 1.0616] (width 0.047). N2 band: lower edge in (1.0085, 1.0105], upper edge in [1.0645, 1.0665)
    (width about 0.055; direct flows, N9).
  - At κ_ref the symmetric point lies below D5 in both treatments. These are the one-family numbers: the one-family
    referee's r6 (N1) and r7 (N2) are reproduced to ≤ 3.5 × 10⁻¹⁰ and ≤ 3.5 × 10⁻¹⁴.
  - κ_ref lies above the band by 0.008 at N1 and by 0.0035–0.0055 at N2. The N2 margin is inside the two-loop
    yardstick (0.006).
  - With the run heavy neutrino placed at w (A7), P-H's N2 upper edge moves to [1.0665, 1.07), and it still excludes.
- **The hierarchy map in the frozen reading** [C]. The frozen κ = c_X/b₃ (F3; c_X the exchange coefficient, b₃ the
  texture's own spectral one) puts κ_ref = 1.07 at the same place in every texture's tree window 1 < κ < 8/7.
  - Two kinds of texture: *aligned* ones have the Dirac coupling on the heaviest heavy state (c = f̂_max²: path A,
    A(1), and P-U, which is N1-equivalent to A(1)); *misaligned* ones have c < f̂_max² (B, T2).
  - In both treatments κ_ref is inside for every misaligned texture, and for the aligned ones that are spread far
    enough: path A from s = 0.375 (ρ_M ≤ 0.63) on, A(1) and P-U.
  - On path A the edge s* lies in (0.28125, 0.296875] at N1 and in (0.3125, 0.375] at N2 (unbisected).
  - That N2 shift depends on a convention (the referee's M3). The frozen N2 keeps the one-family r7's D5 scale, which
    puts the heaviest run heavy neutrino at 0.92–1.00 w; at N1 it sits at w. With the run heavy neutrino at w (A7,
    ray criteria; the referee's r14 agrees), A(0.25)–A(0.3125) admit at N2 as well, s* ∈ (0.1, 0.25], and the shift
    reverses.
  - In these units the widest N1 band is P-U's, [1.0006, 1.0869] (0.086); at N2 it is [0.9984, 1.0825] (0.084).
  - The ray-criteria maps (A3, A4; N1, reported) agree. With one heavy state, κ_ref is inside iff c < 0.648. Of Test
    BAU's 31 strict leptogenesis passes, 13 admit, all of them spread (ρ_M ≤ 0.87), and all 13 are multi-start
    confirmed.
- **Two readings narrow the map** (A5; the referee's M1 and M2) [C; C, ref].
  - *At a fixed declared coupling* a texture sits at κ_eff = 1.07/ρ_M of its own window. Every texture with ρ_M < 1
    then excludes κ_ref; only B(0) and A4's single-heavy-state line survive, and none of the BAU textures. Widths
    become (κ width) × ρ_M, so P-U's band (0.029) is then the narrowest.
  - *With Q8's D5 scale* every texture gets the W_R masses of P-H; F5 instead puts the heaviest ν_R at w.
    - The aligned spread admissions then shrink to ≤ 0.002 at N1: A(0.375) sits at its edge, and A(0.3125) and
      A(0.296875) drop out. At N2 none is left.
    - The misaligned spread textures B(0.5) and T2(0.023) keep 0.012 and 0.010.
  - Under F5, the aligned flat spectra's extra room comes mostly from the D5-vector threshold (F5 puts the heaviest
    D5 vector at 1.37 w in P-U), not from a weaker H self-coupling.
- **What survives both treatments and all three D5 points is misalignment** (B, T2). **What survives every reading,
  including a fixed coupling, is one heavy state misaligned with the top family** (B(0)).
  - B(0) admits by 0.0047 at N1 and by at least 0.0065 at N2. Its N2 upper edge is in [1.0765, 1.0805) under both N2
    D5-point conventions (A6, A7).
  - Its tuned m₀² turns positive at κ ≈ 1.0715 at the frozen N2 point (≈ 1.0729 at the run-scale point). So only about
    0.0015 (0.003) of that N2 margin is free of a bidoublet tachyon (§10).
  - Against the two-loop yardstick, B(0)'s and T2(0)'s N1 margins (0.0047, 0.0041) are inside it, and B(0)'s N2
    margin is at it (≥ 0.0065 against 0.0064). B(0.5)'s and T2(0.023)'s N1 margins (0.016, 0.013) exceed it.
  - At κ_ref the tuned m₀² is negative in B(0), B(0.5) and T2(0.023) in every N2 convention, so the bidoublet is not
    tachyonic there. Every path-A admission with s < 1 has m₀² > 0 at N2 (§10).
  - The matching configuration (M1, M2, W) moves the band as much as the texture does.

## 1. The record's three-family structure [R; A]

- **One family matrix, fixed norm.**
  - The Majorana block is H ⊗ F with one 3 × 3 family matrix F, and its fluctuations carry the same F (DIP inventory
    1.19; RS rem:families).
  - With the three-family-normalised g (RS l.1690: g² = π²/2f₀), the canonical Majorana Yukawa has
    **Tr(Y_M†Y_M) = 8g²** (audit Stage C, `RESULTS_2026-09-22_independent_audit.md` l.90-96).
  - λ_H = 8g²ρ_M, with ρ_M = Tr(F†F)²/(Tr F†F)² ∈ [1/3, 1].
  - "y_M² = 8g² for one dominant family", the one-family test's value, is the case ρ_M = 1. Stage D called it "the
    seesaw-realistic hierarchical case".
- **The Dirac side has the same normalisation.**
  - Every canonical scalar carries the Yukawa weight Re tr(Y^A†Y^B) = 4g²δ_AB. This is the CCM sum rule Y₂ = 4g², whose
    coefficient a = Tr(Y_ν†Y_ν + Y_e†Y_e + 3(Y_u†Y_u + Y_d†Y_d)) is a trace over generations (Chamseddine–Connes–Marcolli
    2007; the record's inventory l.280 marks it "from memory"). For one family yD = g.
  - The record's three-family Dirac fluctuations are Y₊⊗ℍ + Y₋⊗iℍ (RS l.1927-1940).
  - With y_t ≫ y_b, y_c, the normalised shapes Ŷ_± both equal the third-family projector up to O(10⁻³); the norms differ
    at O(y_b/y_t). So one Dirac family matrix D̂ is used; Y₊ ≠ Y₋ is outside this test (§10).
- **Consequence.** Family content enters N1 only through the shapes of F̂ and D̂ (ρ_M, c and f̂; §6).
  - With one dominant family the three-family model is the one-family model exactly: families 1 and 2 carry no Yukawa
    coupling and already enter the gauge running there.
  - The one-family referee's illustration (fermion supertrace and Yukawa legs ×3, tree fixed) has Tr(Y_M†Y_M) = 24g² with
    λ = 8g², so it is not a record texture.
- **The texture is free in the record.** D5 fixes the gauge direction of the Majorana condensate (all families on one
  product line), not F (DIP l.28-29: "The three heavy Majorana masses are free"). Only DIP's conditional card T0 fixes F
  from light data.

## 2. What was frozen (E3F_FROZEN.txt)

- **The model** [R; A].
  - The one-family test's model (72 real H fields, the complex bidoublet at φ = 0, SU(4) × SU(2)_R vectors), now with
    three families of 16 Weyl fermions: the H_A coupling √8 g (H_A ⊗ F̂), the φ_A coupling (g/√2)(1₄ ⊗ Cb_A) ⊗ D̂,
    ‖F̂‖ = ‖D̂‖ = 1.
  - The spectral quartic λ_spec = three_channels(fermion_tensor(Y))/g² with the 48-fermion Y; its H block is
    8g²ρ_M S.
  - The declared exchange is at κ = c_X/b₃, with c_X the exchange coefficient and b₃ the texture's own spectral
    coefficient (F3). So the tree window stays 1 < κ < 8/7, and κ_ref = 1.07 sits at the same place in every
    texture's window.
  - The cost of that reading: it rescales the declared coupling with the texture, c_X = 1.07 × 8g²ρ_M. F3 rejected the
    alternative (κ measured against the one-family coefficient) because it leaves the tree window for ρ_M < 0.936. It
    is reported here as the fixed-coupling reading, A5(a) (§5).
  - The D5 point sits at the heaviest heavy-neutrino mass w at N1 (r_w = w/ŷ_max, F5).
  - N2 keeps the one-family r7's r_w with the matching-scale ŷ_max (F6, through Q1i), while its fermion loop uses the
    run ŷ(w). So at N2 the heaviest heavy neutrino at D5 sits at max ŷ(w)/max ŷ(μ₀) of w: 0.925 (P-H), 0.928 (B(0)),
    0.930 (T2(0)), 0.935–0.946 (path A, s = 0.25–0.375), 0.957 (A(0.5)), 0.998–1.0 (P-U, A(1)). The run-scale reading
    (A7) puts it at w (§8, §10).
- **The two NLL treatments** are the one-family referee's, extended.
  - N1 (one-family r6): one RG step (renormalised fields) + V₁(w), with LL block masses for the H blocks and m_φ² = 0.
  - N2 (one-family r7): resummed RK4 flow (λ, Y, g and the block masses) + V₁(w) with every coupling run, now on the
    whole arena. N2's tensors are interpolated in κ through five flow nodes, and κ_ref is a node.
- **D7** as before (D5 a vacuum; 54 starts, none ending below V_D5 off D5's orbit). The ray criteria RC are: D5 tuned
  and a radial vacuum; V_D5 below the symmetric point and below the minimum along seven named rays. They give the ray
  band on a κ grid bisected to 5 × 10⁻⁴, and multi-starts confirm D7 at κ_ref and just inside each edge.
- **The textures.**

  | texture | F̂ (Majorana) | D̂ (Dirac) | ρ_M | c |
  |---|---|---|---|---|
  | P-H, the record's (one dominant family) | e₃e₃ᵀ | e₃e₃ᵀ | 1 | 1 |
  | P-U, family-universal | 1/√3 | 1/√3 | 1/3 | 1/3 |
  | A(s), s = 0.1, 0.25, 0.5, 1 | diag(s, s, 1)/norm | e₃e₃ᵀ | 0.961, 0.796, 0.500, 1/3 | 0.980, 0.889, 0.667, 1/3 |
  | B(s), s = 0, 0.5 | diag(s, s, 1)/norm | 1/√3 | 1, 0.5 | 1/3 |
  | T2(m₁), m₁ = 0, 0.023 eV (DIP card T2) | ∝ U* diag(m) U† | e₃e₃ᵀ | 0.944, 0.568 | 0.511, 0.444 |
  | X3, not a record texture (the one-family referee's ×3) | 1 (Tr Y_M†Y_M = 24g²) | 1 | — | — |

  - c = tr(F̂†F̂ D̂†D̂) is the Dirac–Majorana overlap.
  - The universal Dirac shape 1/√3 (P-U, B(s)) is not SM-compatible. By A3, these textures are N1-equivalent to
    D̂ = e₃e₃ᵀ with a rotated F̂ (heavy states misaligned with the top family), and that is how they are read. At N2
    they are not equivalent (S4: A(1) and P-U differ there).
- **The rule.** A texture admits κ_ref if D7(1.07) holds in every treatment computed for it, and excludes it if D7
  fails in all.
  - The record-texture label (P-H): INSIDE, OUTSIDE or TREATMENT-DEPENDENT. The protocol states in advance that P-H
    coincides with the one-family model, so OUTSIDE is expected and not new.
  - The hierarchy label (the record class: P-H, P-U, A, B, T2 and the four path-A bisection textures, 14 in all):
    OUTSIDE-FOR-THE-CLASS, HIERARCHY-DEPENDENT or TREATMENT-LIMITED.

## 3. Validation (Q1) [C]

- **Order.** The N1 citations rest on Q1a–h and Q1k; Q1i–j gate only N2.
- **Engine stage: 97 of 97 checks** (engine n1 run 1: 69; the path-A bisection runs 2, 3, 4 and 6: 7 each; the FAILED
  run 5 was also 7 of 7).
  - Every texture's Yukawa tensor is gauge invariant (≤ 10⁻¹⁵), and Re tr(Y^A†Y^B) = 4g²δ_AB holds for all 80 fields
    (≤ 7 × 10⁻¹⁶).
  - The gauge b of the 48-fermion engine equals the one-family engine's (7.33, 3.00, −3.67).
  - quartic(λ_spec) = tr((M†M)²)/(8g²) at random points with H and φ (≤ 6 × 10⁻¹⁶). The H block is 8g²ρ_M S at tensor
    level (≤ 9 × 10⁻¹⁵).
  - P-H against the one-family engine: λ_spec 2 × 10⁻¹⁶; β_λ(λ₀(1.07)) 2 × 10⁻¹⁶; β_g exact and the mass-β matrix to
    8.9 × 10⁻¹⁶; β_Y's family-3 block equal and the other families' blocks zero.
  - β is quadratic in κ (direct β at 0.5 against P + κQ + κ²R: 2–5 × 10⁻¹⁵).
- **Pieces, gradients and rays (q1 n1 run 2).**
  - For P-H, the fermion, bidoublet and wall pieces equal e2e_common's (≤ 2 × 10⁻¹⁵), and its portal masses equal
    eig(B_c)/(2b) ×4 (6 × 10⁻¹⁶).
  - Analytic gradients of every piece equal central differences (≤ 2 × 10⁻¹⁰) for P-U and T2(0), in N1 and with N2's
    running inputs.
  - The exact ray evaluation equals the full-arena potential (≤ 6 × 10⁻¹⁵).
- **Q1h: N1 for P-H reproduces the one-family referee's r6** at κ = 1.06 and 1.07: m₀² to all printed digits, d²V/dr² to
  3.5 × 10⁻¹⁰, V_D5 to 1.5 × 10⁻¹⁴.
- **Q1i (N2): 4 of 4.** P-H with n_RK4 = 4 at 1.07 reproduces the one-family referee's r7: Q_D5, Q_C4, u, g(w),
  y_M(w), m₀², d²V/dr² and V_D5 to ≤ 3.5 × 10⁻¹⁴, and V_C4 on its ray to 1.3 × 10⁻¹⁴. n_RK4 = 2 against 4 at 1.07:
  |ΔQ_D5| = 1.5 × 10⁻⁶ (P-H) and 1.2 × 10⁻⁸ (P-U), against the frozen 10⁻⁴. The run Majorana Yukawa still factorises
  as H ⊗ F̂(w) in every flow (residual ≤ 2.2 × 10⁻¹⁶, F6).
- **Q1j (κ interpolation):** P-U passes (3 × 10⁻⁸ at 1.05 and 1.09). P-H fails (3.6 × 10⁻⁶ and 3.1 × 10⁻⁶ against the
  frozen 10⁻⁶; its running is the strongest). So P-H's interpolated N2 edges are not cited, and its N2 edges come from
  direct flows bracketing them (N9). E3F's rule makes a failed Q1 a VALIDATION-FAILED verdict until it is
  investigated; N9 is that investigation, and its remedy keeps the failed interpolation out of every cited number. On
  the four direct flows the interpolation turned out to agree to 4 digits in V_D5 − V(0) (§4). Every κ_ref decision
  uses the direct flow at the node 1.07.
- **Independent cross-check (A1).** The one-loop RG identity (the one-family referee's r3, no engine) reproduces the
  engine's one-step Q_D5 and Q_C4 at κ_ref for all 11 textures to ≤ 5 × 10⁻¹⁴. The referee's r9 extends it to the
  spread and sextet rays (9 × 10⁻¹⁵).
- **Search (Q1k).** Wherever D7 holds, the minimisers on D5's orbit agree with V_D5 to ≤ 3.1 × 10⁻¹³ |V_D5|.

## 4. The record texture, P-H (Q2) [C]

- **N1:** ray band [1.0144, 1.0616] (width 0.047; edges to ±5 × 10⁻⁴). Below it the colour-rank-4 decuplet C4 wins;
  above it the symmetric point. At κ_ref, D5 is not even a radial vacuum (d²V/dr² = −7.6 × 10⁻⁴) and the symmetric point
  lies lower. These are the one-family r6 numbers (Q1h). Multi-starts confirm D7 just inside both edges (1.0174 and
  1.0586).
- **N2** (direct flows at the edges, N9): lower edge in (1.0085, 1.0105], upper edge in [1.0645, 1.0665).
  - Below, T_colour2 and C4 win; above, the symmetric point.
  - The interpolated band [1.0097, 1.0653] lies inside both brackets. On the four direct flows the interpolated RC
    agrees, and V_D5 − V(0) agrees to 4 digits. So Q1j's 3.6 × 10⁻⁶ miss does not move the edges.
  - Width about 0.055 (0.054–0.058); κ_ref lies 0.0035–0.0055 above the band.
  - At κ_ref (the node; Q1i: the one-family r7 numbers), D5 is a radial vacuum (d²V/dr² = +1.9 × 10⁻⁴) but the
    symmetric point lies lower (V_D5 − V(0) = +1.0 × 10⁻⁶, with V_D5 = +7.7 × 10⁻⁷).
  - The resummation moves both edges outward, and the upper one up by about 0.004, as in the one-family r7
    (upper edge ≈ 1.065).
- **LL only** (one step, no V₁(w)): [1.0105, 1.0793], the one-family r3 identity edges to all digits.
- **The record's data-fixed texture is P-H** (Q5). DIP's card T0 (type I, M_D = M_u, F from light data) gives
  ρ_M = 1 − 2 × 10⁻¹¹ and c = 1 − 2 × 10⁻⁵ at m₁ = 2.86 and 10 meV (heavy ratios M₂/M₃ ≈ 3–6 × 10⁻⁶; the referee's r8
  agrees in three rotation conventions). Its band is P-H's.

## 5. The hierarchy map (Q3) [C]

**(a) The frozen reading (F3): κ at the same place in each texture's window.**

| texture | ρ_M | c | N1 ray band | width | below / above | LL-only edges (Q_D5 = Q_C4 / Q_D5 = 0) | D7(1.07), N1 | D7(1.07), N2 (frozen D5 point) |
|---|---|---|---|---|---|---|---|---|
| P-H | 1 | 1 | [1.0144, 1.0616] | 0.047 | C4 / symmetric point | [1.0105, 1.0793] | no | no |
| A(0.1) | 0.961 | 0.980 | [1.0138, 1.0628] | 0.049 | C4 / symmetric point | [1.0099, 1.0807] | no | no |
| A(0.25) | 0.796 | 0.889 | [1.0106, 1.0681] | 0.058 | C4 / symmetric point | [1.0070, 1.0859] | no | no |
| A(0.28125) | 0.755 | 0.863 | [1.0097, 1.0694] | 0.060 | C4 / symmetric point | [1.0060, 1.0869] | no | no |
| A(0.296875) | 0.734 | 0.850 | [1.0094, 1.0700] | 0.061 | C4 / symmetric point | [1.0055, 1.0874] | yes (edge at 1.0700) | **no** |
| A(0.3125) | 0.713 | 0.837 | [1.0088, 1.0703] | 0.062 | C4 / symmetric point | [1.0050, 1.0878] | yes | **no** |
| A(0.375) | 0.633 | 0.780 | [1.0066, 1.0725] | 0.066 | C4 / symmetric point | [1.0026, 1.0891] | yes | yes |
| A(0.5) | 0.500 | 0.667 | [1.0019, 1.0756] | 0.074 | spread / symmetric point | [0.9971, 1.0891] | yes | yes |
| A(1) | 1/3 | 1/3 | [1.0006, 1.0869] | 0.086 | spread / symmetric point | [0.9840, 1.0857] | yes | yes |
| P-U | 1/3 | 1/3 | [1.0006, 1.0869] | 0.086 | spread / symmetric point | [0.9840, 1.0857] | yes | yes |
| B(0) | 1 | 1/3 | [1.0181, 1.0747] | 0.057 | spread / symmetric point | [1.0105, 1.0909] | yes | yes |
| B(0.5) | 0.5 | 1/3 | [1.0078, 1.0856] | 0.078 | spread / symmetric point | [0.9971, 1.0977] | yes | yes |
| T2(0) | 0.944 | 0.511 | [1.0159, 1.0741] | 0.058 | spread / symmetric point | [1.0097, 1.0908] | yes | yes |
| T2(0.023) | 0.568 | 0.444 | [1.0084, 1.0828] | 0.074 | spread / symmetric point | [1.0002, 1.0970] | yes | yes |
| X3 (not a record texture) | — | — | [1.0797, 1.1138] | 0.034 | C4 / D5 not a vacuum | [1.0615, 1.1284] | no | — |

- **N2 bands.**
  - Full bands: P-U [0.9984, 1.0825] (width 0.084; interpolated, Q1j passes; spread below, the symmetric point above),
    and P-H by direct flows at its edges (§4).
  - B(0)'s upper edge from two direct flows (A6): RC holds at 1.0765 and fails at 1.0805 (the symmetric point below
    D5), so the edge is in [1.0765, 1.0805). V_D5 − V(0) is −1.49 × 10⁻⁶, −1.49 × 10⁻⁷ and +7.33 × 10⁻⁷ at 1.07,
    1.0765 and 1.0805; linear between the last two, it crosses zero near 1.0772 [A]. At N1 the edge was 1.0747, so the
    resummation raises it by about 0.002–0.006, as for P-H. Above κ ≈ 1.0715 the tuned m₀² is positive, so most of
    this margin has a tachyonic bidoublet (§10).
  - The other N2 verdicts are at κ_ref only (Q3's frozen minimum). The full N2 bands of B(0) and T2(0) were not run
    (N9, N12).
- **Multi-start confirmation.** 55 of 55 N1 tasks hold D7: at κ_lo + 0.003, at κ_hi − 0.003 and at the midpoint of
  every band, and at κ_ref wherever the ray criteria hold there. So the D7 band equals the ray band for every texture.
  At N2, 14 of 14 tasks hold D7: the 8 κ_ref admissions, P-U's band (κ_lo + 0.003, midpoint, κ_hi − 0.003), and three
  points inside P-H's band. Those three ran on the failed interpolation (Q1j), so they confirm an uncited band; on the
  direct flows its RC and V_D5 − V(0) agree with the interpolation (§4).
  - Near the upper edges most starts fall into the symmetric point's basin. In 13 of the 15 κ_hi − 0.003 tasks, and at
    κ_ref for A(0.5), A(0.375), A(0.3125) and A(0.296875), only 1 of 54 starts reaches D5's orbit; the rest end
    0.1–1.0 |V_D5| higher. Those four κ_ref decisions fix the critical s on path A. At N2, A(0.5) and A(0.375) again
    have 1 of 54 starts on D5's orbit at κ_ref.
  - The referee's fixed-T sphere search removes that basin [C, ref r6]. For those four textures at κ_ref, and for P-U
    at 1.0839, all 16 starts on every sphere (r = 0.5–1.6 r_w) end on D5's orbit, and the D5 ray value is ≥ V_D5 on
    each sphere. So there is no competitor that the rays miss. At N2 the referee's r11 does the same for A(0.5),
    A(0.375) and T2(0) at κ_ref, with the same result.
- **"spread"** is the maximally spread state H ∝ 1₈; it replaces C4 as the lower competitor once the families are
  spread or misaligned.
- **A(1) and P-U have identical N1 bands:** with F̂ ∝ 1 the Dirac shape enters N1 only through c (A3). At N2 they
  differ (Q_D5(1.07) = +0.00914 against +0.00904), because the flow sees the Dirac shape itself.
- **The critical s on path A** (Q3): s* ∈ (0.28125, 0.296875], that is ρ_M* ∈ [0.734, 0.755) and c* ∈ [0.850, 0.863).
  At s = 0.296875 the upper edge is at 1.0700 itself and D7 holds at κ_ref (V_D5 − V(0) = −5 × 10⁻⁹, 10% of |V_D5|); at
  0.28125 the symmetric point is below D5 at κ_ref.
  - At N2 (the κ_ref nodes) A(0.3125) and A(0.296875) exclude too (V_D5 − V(0) = +4.2 × 10⁻⁸ and +1.1 × 10⁻⁷) and
    A(0.375) admits, so s* ∈ (0.3125, 0.375], that is ρ_M* ∈ [0.633, 0.713) and c* ∈ [0.780, 0.837). This bracket
    is not bisected (Q3's bisection is N1 only).
  - That N2 bracket holds at the frozen N2 D5 point (0.94–0.95 w on this stretch of path A; §2). With the run heavy
    neutrino at w (A7), A(0.25)–A(0.3125) admit at N2 and s* ∈ (0.1, 0.25] (unbisected); see §8.
- **Bands below the tree window.** Some of P-U's edges lie at or below κ = 1 (N1 lower edge 1.0006; 0.9975 at M2 and
  0.9953 at W). Below 1 the tree single trace (1 − κ)S is ≥ 0 and prefers spread states, so there the loop terms
  outweigh the tree's rank selection.
- **LL-only column.** It uses the D5–C4 crossing for the lower edge (Q7). With all eight rays the LL lower edges of the
  textures whose lower competitor is "spread" start higher [C, ref r3]: P-U 0.9912, B(0) 1.0130, T2(0) 1.0112, A(0.5)
  0.9974. The upper LL edges agree.

**(b) The fixed-coupling reading (A5(a); read off the same bands).** With the exchange coefficient held at its
one-family value, a texture sits at κ_eff = 1.07/ρ_M of its own window, and its band in fixed-coupling units is the
κ band × ρ_M (κ_ref = 1.07 in those units).

| texture | ρ_M | κ_eff | κ_eff in the N1 band? | N1 band × ρ_M | width × ρ_M |
|---|---|---|---|---|---|
| P-H | 1 | 1.070 | no (by 0.0084) | [1.0144, 1.0616] | 0.047 |
| B(0) | 1 | 1.070 | **yes (by 0.0047)** | [1.0181, 1.0747] | 0.057 |
| A(0.1) | 0.961 | 1.113 | no (by 0.050) | [0.975, 1.022] | 0.047 |
| T2(0) | 0.944 | 1.134 | no (by 0.060) | [0.959, 1.014] | 0.055 |
| A(0.25) … A(0.375) | 0.80–0.63 | 1.34–1.69 | no (above 8/7) | e.g. A(0.25) [0.805, 0.851] | 0.042–0.046 |
| A(0.5), B(0.5) | 0.5 | 2.14 | no (above 8/7) | [0.501, 0.538], [0.504, 0.543] | 0.037, 0.039 |
| T2(0.023) | 0.568 | 1.884 | no (above 8/7) | [0.573, 0.615] | 0.042 |
| P-U, A(1) | 1/3 | 3.21 | no (above 8/7) | [0.334, 0.362] | 0.029 |

- Only one dominant heavy state survives: B(0), and A4's x = 0 line for c < 0.648 (the x = 0 grid admits at c = 0.2–0.6
  and not at 0.7–1.0). A spectrum a fraction of a percent off that line needs a much smaller overlap. At ρ_M = 0.995
  (M₂/M₃ = 0.05), κ_eff = 1.0754; the x = 0 grid, used as a proxy (no x = 0.05 grid was run), has upper edges 1.0759
  at c = 0.2 and 1.0750 at c = 0.3, so c ≲ 0.25 is needed.
- The N2 reading changes nothing here: for ρ_M = 1, κ_eff = κ_ref; for the rest the N1 margins (≥ 0.05) exceed every
  N1–N2 edge shift seen (≤ 0.006).
- P-U's band in these units, [0.334, 0.362], does not overlap P-H's.

## 6. Why the band moves (A1, A3) [C; C, ref; A]

- **The exact reduction (A3).** With Y₊ = Y₋, every N1 quantity depends on a texture only through ρ_M, c and the
  Majorana spectrum f̂:
  - λ_spec's H block is ρ_M times the one-family one; its portal is c times the one-family one;
  - β's H block is ρ_M²A(κ) + c²B + V + ρ_M C(κ), and the N1 mass factors depend on ρ_M only;
  - f̂ enters only the V₁ fermion loop and r_w (hence the D5 scale).
  The reduction, solved from four engine textures, reproduces all ten other engine textures to ≤ 3 × 10⁻¹⁵ (the
  referee's r4: three textures it never saw, to 5 × 10⁻¹⁵).
- **Leading log** (A1; 16π² dQ_D5/dt at κ_ref per unit Q_tree, by piece; the RG identity reproduces the engine to
  5 × 10⁻¹⁴). The flow runs down from μ₀ to w (t < 0), so a smaller total keeps more of the tree quartic at w and raises
  the upper edge.

  | texture | H self | bidoublet | vector | fermion | Yukawa legs | gauge legs | total | LL upper edge |
  |---|---|---|---|---|---|---|---|---|
  | P-H | +79.0 | +18.0 | +27.8 | −35.9 | +4.6 | −22.3 | 71.1 | 1.0793 |
  | T2(0) | +74.6 | +5.0 | +29.4 | −35.9 | +4.6 | −22.3 | 55.3 | 1.0908 |
  | B(0) | +79.0 | +2.0 | +27.8 | −35.9 | +4.6 | −22.3 | 55.1 | 1.0909 |
  | A(0.5) | +39.5 | +16.0 | +55.6 | −35.9 | +4.6 | −22.3 | 57.4 | 1.0891 |
  | P-U | +26.3 | +6.0 | +83.4 | −35.9 | +4.6 | −22.3 | 62.0 | 1.0857 |
  | X3 | +79.0 | +18.0 | +27.8 | −107.8 | +13.7 | −22.3 | 8.4 | 1.1284 |

  - Per unit tree quartic, the H self-coupling scales as ρ_M, the bidoublet (the portal squared) as c²/ρ_M, and the
    vector box as 1/ρ_M; the fermion box and the legs do not change.
  - **Spreading is nearly neutral at LL.** From P-H to P-U the H self-coupling's drop (−52.7) is more than cancelled by
    the vector box (+55.6). The net change, 71.1 → 62.0, is the smaller portal (−12.0). B(0), with the portal alone
    reduced (18.0 → 2.0), gains almost twice as much. So at LL the overlap c moves the edge (+0.012 for B(0), +0.006
    for P-U).
- **The threshold V₁(w)** [C, ref r3]. The shift of the N1 upper edge caused by each piece of V₁(w), from removing that
  piece (the referee's own potential; the pieces add to the total within 0.001):

  | texture | LL edge | N1 edge | H loop | vectors | fermions | bidoublet |
  |---|---|---|---|---|---|---|
  | P-H | 1.0793 | 1.0616 | −0.0133 | −0.0034 | +0.0030 | −0.0040 |
  | B(0) | 1.0909 | 1.0748 | −0.0144 | −0.0032 | +0.0028 | −0.0009 |
  | T2(0) | 1.0908 | 1.0741 | −0.0145 | −0.0032 | +0.0030 | −0.0016 |
  | A(0.5) | 1.0891 | 1.0757 | −0.0112 | −0.0025 | +0.0042 | −0.0034 |
  | P-U | 1.0856 | 1.0870 | −0.0071 | +0.0078 | +0.0032 | −0.0013 |

  - The H loop lowers the edge in every texture; in P-U by 0.53 of P-H's amount, not by ρ_M = 1/3.
  - The vector piece changes sign. At F5's D5 scale the heaviest D5 vector has mass 0.79 w/f̂_max: 0.79 w in P-H,
    0.97 w in A(0.5), 1.37 w in P-U. In P-U it lies above the loop scale w, so its log is positive and it deepens D5.
  - Of P-U's N1 advantage over P-H (+0.025 in the upper edge), about 0.011 is this vector piece, 0.006 the LL portal
    effect, 0.006 the weaker H loop and 0.003 the bidoublet threshold.
  - So the gauge sector is not a bystander: the vector box's weight relative to the tree grows as 1/ρ_M, and at F5's D5
    scale the vector threshold is the largest texture-dependent N1 piece for flat spectra. That piece belongs to the
    D5-scale convention, not to the texture (§8).
- **The one-family referee's ×3 (X3) is a different mechanism.** The tripled fermion box (−107.8 per unit) cancels
  the H self-coupling at LL, which is what moved the one-family r3(5) band to [1.061, 1.128] (reproduced exactly). With
  V₁(w) the X3 band is [1.080, 1.114], and κ_ref lies below it (C4 wins).

## 7. Where the record's own textures sit (Q5, A2, A3, A4) [C; R]

- **The critical curve** (A4; N1 ray criteria at κ_ref, reported). c* is bisected to 2 × 10⁻³.

  | Majorana spectrum | ρ_M | κ_ref inside the N1 band iff |
  |---|---|---|
  | one heavy state (M₂ = M₁ = 0) | 1 | c < 0.648 |
  | M₂/M₃ = 0.05, 0.1 | 0.995, 0.980 | c < 0.654, 0.674 |
  | M₂/M₃ = 0.2, 0.3 | 0.926, 0.849 | c < 0.735, 0.802 |
  | M₂/M₃ ≥ 0.45 | ≤ 0.72 | every allowed c (RC at both ends; the x = 0.45 and x = 1 grids show it directly) |
  | path A spectra s = 0.1, 0.25 | 0.961, 0.796 | c < 0.697, 0.830 |
  | path A spectra s ≥ 0.5 | ≤ 0.5 | every allowed c (RC at both ends of the range) |

  - c ranges over [f̂_min², f̂_max²] for a given spectrum (c = f̂_max² when the Dirac coupling sits on the heaviest
    state). "Every allowed c" is inferred from RC at the two ends, which assumes a single crossing. For x = 0.45 and
    x = 1 the completed grids are monotone and above 1.07 throughout, so for those spectra it is shown directly.
  - The upper edge on the (x, c) grid falls steadily with c: at x = 0 from 1.0759 (c = 0.2) to 1.0616 (c = 1), at
    x = 0.2 from 1.0784 (c = 0.19) to 1.0641 (c = 0.96), at x = 0.45 from 1.0850 (c = 0.17) to 1.0709 (c = 0.83), and
    at x = 1 from 1.0928 (c = 0.10) to 1.0853 (c = 0.50). So a second heavy state raises the edge and a larger overlap
    lowers it. The lower edge moves less (1.0191 → 1.0144 at x = 0).
  - In the fixed-coupling reading only the x = 0 line survives (§5(b)).
- **The record's textures.**
  - T0 (type I with M_D = M_u, data-fixed): ρ_M = 1, c = 1 − 2 × 10⁻⁵: outside.
  - T2 (type-II dominance, NO): T2(0) (ρ_M 0.944, c 0.511) and T2(0.023) (0.568, 0.444): inside in F3's reading, outside
    at a fixed coupling. T2's premise, negligible type I, fails at these scales with the colour-universal Dirac Yukawa
    (Test BAU l.33-34).
  - Test BAU's leptogenesis card T0-P(real) (mixed type I + II, the record's decisive card; A2): its 31 strict passes
    have ρ_M ∈ [0.63, 1.00] and c ∈ [0.38, 0.97] (H1: 7, ρ_M median 0.99, c median 0.84; H2: 24, medians 0.89 and 0.80;
    the referee's r5 reproduces three of them directly).
  - A3 (N1 ray criteria, then multi-starts at κ_ref where they hold): 13 of the 31 admit κ_ref in F3's reading.
    - The multi-starts confirm all 13 (`e3f_multistart_run6`). As on path A, 9 of them have only 1–2 of 54 starts on
      D5's orbit, the rest ending in the symmetric point's basin. The referee's basin-free search on the three weakest
      (H2-13, H2-9, H2-10) finds no competitor [C, ref r12].
    - All 13 are spread spectra, with ρ_M ∈ [0.63, 0.87] and c ∈ [0.38, 0.75] (M₂/M₃ = 0.28–0.57).
    - The 18 that exclude are the 15 hierarchical ones (ρ_M ≥ 0.99, M₂/M₃ ≤ 0.07; upper edges 1.0625–1.0660; D5 not
      even a radial vacuum at κ_ref), and three intermediate ones: ρ_M 0.906 and 0.913 with c ≈ 0.80, and ρ_M 0.859
      with c = 0.847 (upper edges 1.0684–1.0688).
    - So the leptogenesis textures split as A4's critical curve says: spread spectra (M₂/M₃ ≳ 0.28) with moderate
      overlap admit, and hierarchical ones do not. H1, the sharper hierarchy prior, has 2 of 7 inside; H2 has 11 of 24.
    - At a fixed coupling none admits. Those with ρ_M ≥ 0.99 sit at κ_eff ≥ 1.0705, above their upper edges by
      ≥ 0.0069; the others sit at κ_eff ≥ 1.17, above the upper edges by ≥ 0.1.
    - With Q8's D5 scale all 13 still pass the ray criteria at κ_ref, their upper edges falling by 0.0007–0.0027
      (their f̂_max is 0.87–0.96, so r_w barely changes) [C, ref r13].
    - None has an N2 verdict. Their margins are 0.0013–0.0141; all but H1-2 (0.014) lie inside a two-loop yardstick of
      about 0.0064/ρ_M (0.0074–0.0102 for their ρ_M, by `e3f_slopes`' scaling).

## 8. Configurations and variants (Q4, Q6, Q8, A5(b), A7; reported) [C; C, ref]

- **The matching scale matters as much as the texture** (N1 ray bands; t = ln(w/μ₀)).

  | configuration | t | P-H | P-U |
  |---|---|---|---|
  | R (μ₀ = Λ, w = M_N) | −1.89 | [1.0144, 1.0616] | [1.0006, 1.0869] |
  | M1 (μ₀ = Λ/2) | −1.19 | [1.0109, 1.0769] | [1.0041, 1.1050] |
  | M2 (μ₀ = 2Λ) | −2.58 | [1.0172, 1.0469] | [0.9975, 1.0709] |
  | W (w = m_R) | −3.09 | [1.0194, 1.0363] | [0.9953, 1.0600] |

  - At M1 even the record texture contains κ_ref (the one-family test's M1 island was also the widest). At M2 and W the
    bands shrink and move down; P-U still contains κ_ref at M2, barely, and not at W.
- **The D5 point** (Q8 for P-U; the referee's r7 for the rest; A5(b) and A7 at N2). F5 puts the heaviest ν_R at w
  (r_w = w/ŷ_max); Q8's alternative r_w = w/(√8 g) gives every texture the D5 vector (W_R) masses of P-H; the
  run-scale point (A7, N2 only) puts the heaviest run ν_R at w (r_w = w/max ŷ(w)).

  | texture | N1 upper edge, F5 | N1 upper edge, Q8 scale [C, ref r7] | κ_ref at N1, Q8 scale | κ_ref at N2: F5 / Q8 / run-scale (A7) |
  |---|---|---|---|---|
  | P-U (= A(1) at N1) | 1.0869 | 1.0716 (own Q8 run: [0.9981, 1.0716]) | inside by 0.0016 | inside / **outside** / inside |
  | A(1) | 1.0869 | (as P-U) | (as P-U) | inside / **outside** / inside |
  | A(0.5) | 1.0756 | 1.0708 | inside by 0.0008 | inside / **outside** / inside |
  | A(0.375) | 1.0725 | 1.0700 | inside (edge at 1.0700) | inside / **outside** / inside |
  | A(0.3125) | 1.0703 | 1.0688 | outside | outside / outside / **inside** |
  | A(0.296875) | 1.0700 | 1.0683 | outside | outside / outside / **inside** |
  | A(0.28125) | 1.0694 | not computed | (outside at F5) | outside / outside / **inside** |
  | A(0.25) | 1.0681 | not computed | (outside at F5) | outside / outside / **inside** |
  | A(0.1) | 1.0628 | not computed | (outside at F5) | outside / outside / outside |
  | P-H | 1.0616 | unchanged (f̂_max = 1) | outside | outside / outside / outside |
  | B(0.5) | 1.0856 | 1.0816 | inside | inside / inside / inside |
  | T2(0.023) | 1.0828 | 1.0798 | inside | inside / inside / inside |
  | T2(0) | 1.0741 | 1.0737 | inside | inside / inside / inside |
  | B(0) | 1.0747 | unchanged (f̂_max = 1) | inside | inside / inside / inside |

  - The N2 columns are ray criteria at the κ_ref node: A5(b) in `e3f_bands_N2_R_alt_kref_run1` and A7 in
    `e3f_bands_N2_R_kref_runscale_run1`. The flows do not depend on r_w.
    - For P-H and B(0) the Q8 scale is F5's, and the run reproduces the frozen numbers exactly.
    - The run-scale values agree with the referee's r14 to its printed digits; for example, V_D5 − V(0) for A(0.25)
      is −3.76 × 10⁻⁸ against −3.8 × 10⁻⁸.
  - Three D5 points are in play:
    - F5's: the heaviest matching-scale ν_R at w; at N2 the run one sits at 0.92–1.00 w;
    - Q8's: the W_R masses of P-H;
    - the run-scale one: the heaviest run ν_R at w.
  - Path A's admissions move with the D5 point. Under Q8's scale at N2 none is left, not even the fully spread A(1)
    and P-U. Under the run-scale point at N2 every path-A texture from s = 0.25 on admits.
  - The misaligned textures (B(0), B(0.5), T2(0), T2(0.023)) admit under all three points, and P-H and A(0.1) exclude
    under all three.
  - Under the run-scale point P-H's N2 upper edge is in [1.0665, 1.07) (`e3f_bands_N2_R_direct_runscale_run1`).
    B(0)'s stays in [1.0765, 1.0805) (run 2), with V_D5 − V(0) = −5.9 × 10⁻⁷ at 1.0765 against −1.5 × 10⁻⁷ at F5's
    point.
  - Under Q8's scale the critical s* on path A moves to (0.3125, 0.375] at N1.
  - The record's three-family tree relation Σᵢ(M_i/M_WR)² = 16 (inventory l.270-272, marked "to be checked") ties the
    D5 scale to M_WR. If M_WR is held at its data value m_R, Q8's convention is the relevant one; F5 instead puts the
    flat textures' W_R at √3 m_R.
- **X3** (Q6): the LL-only edges [1.0615, 1.1284] reproduce the one-family r3(5) to all digits. With V₁(w) the band is
  [1.0797, 1.1138], so κ_ref lies below it. The ×3 illustration's "κ_ref inside" was a leading-log statement in a
  non-record normalisation.

## 9. What it means [I]

- **Three families do not by themselves put κ_ref inside.**
  - In the record's normalisation the family number is not a multiplier: Tr Y_M†Y_M is fixed.
  - The record's data-fixed texture (T0: type I with M_D = M_u) is the one-dominant-family limit, and its band is the
    one-family band, in both treatments.
  - The ×3 illustration that suggested otherwise used a non-record normalisation. With the threshold V₁(w) included,
    κ_ref lies below even the X3 band.
- **The map depends on how the declared coupling and the D5 point are carried across textures.**
  - The frozen reading compares textures at a fixed place in their own windows, with the D5 point at the heaviest ν_R.
    There, spreading the heavy-neutrino Yukawa over families or misaligning it from the top family admits κ_ref for
    most of the record class, in both treatments.
  - The aligned spread admissions rest on those conventions.
    - At LL spreading is nearly neutral, and the overlap c moves the edge.
    - At N1 the flat textures' extra room is mostly the vector threshold at F5's D5 scale.
    - A fixed coupling or Q8's D5 scale removes them; with Q8's scale at N2 none is left.
    - With the run heavy neutrino at w (A7) they extend at N2 down to s = 0.25.
  - Where the path-A edge sits, and whether the resummation narrows or widens the path-A admissions, is therefore a
    convention, not a result.
- **What is robust is misalignment.**
  - A heavy-neutrino Yukawa misaligned with the top family (B, T2) admits κ_ref in both treatments and under all three
    D5 points.
  - One heavy state so misaligned (B(0); A4: c < 0.65) admits in every reading: by 0.0047 at N1 and by at least
    0.0065 at N2, which is inside or at the two-loop yardstick. About 0.0015 of the N2 margin (0.003 at the run-scale
    D5 point) is free of a bidoublet tachyon.
- **The record leaves that texture free, and its own textures fall on both sides.**
  - DIP: the heavy masses are free. The one card that fixes them, T0, is aligned (c = 1 − 2 × 10⁻⁵) and is the excluded
    corner.
  - Test BAU's passing leptogenesis textures (A3, N1) admit κ_ref in F3's reading when they are spread (ρ_M ≤ 0.87,
    c ≤ 0.75) and not when they are hierarchical. They survive Q8's D5 scale at N1 [C, ref r13] and fail the
    fixed-coupling reading. None has an N2 verdict, and all but one admit by less than the two-loop yardstick.
- **For the vacuum datum.**
  - At κ_ref the end-to-end mechanism needs two inputs: the exchange coupling (a band about 0.05 wide) and a Majorana
    family texture below the critical curve. In the robust reading that texture is one dominant heavy state
    misaligned with the top family (c ≲ 0.65).
  - That is a statement about the neutrino-flavour texture, which the record does not fix. The one texture the record
    does fix (T0) is aligned and excluded.
  - So the vacuum datum is still not reduced to a principled input, and the margins that decide it are within the
    two-loop yardstick.

## 10. Scope and limits

- **Family content.** The record class is 14 textures (ten frozen plus the four path-A bisection textures); X3 is not in
  it. The maps A3–A4 use the ray criteria (necessary for D7). The frozen textures' 69 multi-starts (55 N1, 14 N2), A3's
  13 and the referee's basin-free searches found no competitor that the rays miss: r6 and r12 at N1, r11 at N2, on
  every κ_ref decision with 1–2 of 54 starts on D5's orbit except six of A3's nine.
- **The κ reading** (M1). F3 rescales the declared coupling with the texture (c_X = 1.07 × 8g²ρ_M). At a fixed coupling
  (κ_eff = 1.07/ρ_M) only B(0) and A4's x = 0 line admit, and the widths scale by ρ_M (§5(b)). The brief posed the
  question with the one-family κ_ref, so both readings are reported; the label HIERARCHY-DEPENDENT survives through B(0).
- **The D5-scale convention** (M2). F5 versus Q8's scale moves the spread admissions by about their own margins: P-U
  0.017 → 0.0016, A(0.5) 0.0056 → 0.0008; A(0.3125) and A(0.296875) flip at N1, and at N2 neither P-U nor any path-A
  texture admits at Q8's scale (§8).
- **N2's D5 point** (the referee's M3). The frozen N2 keeps the one-family r7's r_w = w/ŷ_max with the matching-scale
  ŷ (F6, tied to r7 through Q1i). Its fermion loop uses the run ŷ(w), so the heaviest heavy neutrino at D5 sits at
  0.92–1.00 w (§2), while at N1 it sits at w. The N1 → N2 comparison therefore also moves the D5 point, by up to 7.5%.
  - The frozen labels stand. But the two TREATMENT-DEPENDENT labels, and the N1 → N2 movement of the path-A edge, are
    conditional on this convention.
  - With the run heavy neutrino at w (A7; ray criteria only; the referee's r14 agrees), A(0.296875) and A(0.3125)
    admit at N2. A(0.25) and A(0.28125) would then be TREATMENT-DEPENDENT, and s* ∈ (0.1, 0.25] at N2.
  - P-H still excludes (N2 upper edge in [1.0665, 1.07)), and B(0)'s edge stays in [1.0765, 1.0805).
- **One loop; two loops not computed.** The yardstick is the one-family referee's estimate of the two-loop shift in the
  D5 quartic, δQ_D5 ≈ 0.015, turned into an edge shift with each texture's slope dQ_D5/dκ of the one-step LL quartic
  (`e3f_slopes_run1_output.txt`). The N1 edge is set by V_D5 = V(0), not by Q_D5, so this is an order-of-magnitude
  yardstick.

  | texture | margin of κ_ref, N1 | margin, N2 (where an edge was computed) | yardstick | robust? |
  |---|---|---|---|---|
  | P-H | −0.0084 | −0.0035 to −0.0055 | 0.0064 | at N1 yes (outside); at N2 no |
  | A(0.1) | −0.0072 | | 0.0067 | at N1 yes (outside, barely) |
  | A(0.25) | −0.0019 | | 0.0080 | no |
  | path A, s = 0.28125–0.375 | −0.0006 to +0.0025 | | ≈ 0.009–0.010 | no |
  | A(0.5) | +0.0056 | | 0.0126 | no |
  | P-U, A(1) | +0.0169 | +0.0125 (P-U) | 0.0188 | no |
  | B(0) | +0.0047 | ≥ +0.0065 (edge in [1.0765, 1.0805)) | 0.0064 | at N1 no; at N2 marginal |
  | T2(0) | +0.0041 | | 0.0068 | no |
  | B(0.5) | +0.0156 | | 0.0126 | yes (inside) |
  | T2(0.023) | +0.0128 | | 0.0111 | yes (inside) |

  The yardstick uses the N1 slopes in both columns. With the run-scale D5 point (A7), P-H's N2 margin is 0 to
  −0.0035 and B(0)'s is still ≥ 0.0065.

  The H self-coupling's two-loop terms scale as λ_S³ ∝ ρ_M³, so the yardstick overstates them for flat spectra; the
  gauge terms do not scale.
- **Y₊ = Y₋.** The Dirac fluctuations Y₊⊗ℍ + Y₋⊗iℍ are treated at Y₊ = Y₋. RS l.1936-1938 says the Peccei–Quinn phase
  is "violated at order one, with residuals of 0.76-0.92"; those residuals are for random O(1) Hermitian Yukawas
  (dip_common.py l.2090-2105), not for the SM hierarchy. For the SM hierarchy ‖Ŷ₊ − Ŷ₋‖ ≈ 1.5 × 10⁻³ and |c₊ − c₋|
  ≤ 2.3 × 10⁻⁴ for a rank-one F [C, ref r8, with assumed down-type masses at m_R], far below the margins here.
  Y₊ ≠ Y₋ also splits the bidoublet's block masses; it is outside. The (15,2,2) Dirac parts are outside, as in the
  one-family model.
- **The bidoublet in the resummed flow** (the one-family m11). N2 runs the bidoublet's mass from zero at μ₀ to u_φ m₀² at
  w, with u_φ < 0 in every texture: from −0.34 (P-H, A(0.1)) to −0.12 (B(0)). Where the tuned m₀² is positive, the
  four φ components without a portal mass are tachyonic at D5; V₁ takes their real part (log|m²|), as in the one-family
  test. φ = 0 is held fixed, so this is outside the arena, but it qualifies the admissions:
  - m₀² < 0 at N2 κ_ref (no tachyon): B(0), B(0.5), T2(0.023), A(1) and P-U, under every D5 point at which they
    admit; T2(0) too at the run-scale point (−1.1 × 10⁻⁴).
  - m₀² > 0 (tachyonic φ components): A(0.5) (u_φ m₀² = −6.0 × 10⁻⁵) and A(0.375) (−9.8 × 10⁻⁵) at F5's scale, and
    T2(0), barely (−1.6 × 10⁻⁶ at F5's scale, −5.4 × 10⁻⁶ at Q8's; its |m₀²| is an order of magnitude below the
    other admitting textures'). At the run-scale point every path-A admission with s < 1 has m₀² > 0.
  - B(0)'s N2 margin: its tuned m₀² is −1.22 × 10⁻⁴ at 1.07, +4.11 × 10⁻⁴ at 1.0765 and +7.41 × 10⁻⁴ at 1.0805, nearly
    linear, crossing zero at κ ≈ 1.0715. So of its N2 margin (≥ 0.0065) only about 0.0015 is tachyon-free. At the
    run-scale point (A7: −2.68 × 10⁻⁴ at 1.07, +3.41 × 10⁻⁴ at 1.0765) the onset is at κ ≈ 1.0729, so about 0.003
    is tachyon-free there.
  - The bidoublet carries the Higgs. A negative mass² at w means a bidoublet vev near w unless the declared bidoublet
    mass is retuned, which is the hierarchy tuning already outside the arena.
  - The effect on the ray margins is small [A, ref S10]. Letting φ condense along its no-portal directions (tree φ⁴
    coupling g²ρ_D, ρ_D = 1/3 for B(0) and 1 for the A textures) deepens D5 by μ⁴/4λ and the symmetric point by twice
    that. This shifts V_D5 − V(0) by about +6 × 10⁻⁹ for B(0) at 1.0765 and +8 × 10⁻⁹ for A(0.375) at κ_ref, about 4%
    of their margins (0.5% for A(0.5)).
- **Mediator thresholds.** As in the one-family test, the declared su(8)-adjoint mediators are integrated out at μ₀;
  their mixed gauge–mediator loops (PS-invariant, not U(8)-invariant, O(g²κ/16π²)) are not included. Family content does
  not change that limit.
- **N2 coverage.** Full N2 bands for P-U (interpolated; Q1j passes) and P-H (direct edge flows, N9); B(0)'s upper
  edge from two direct flows (A6). κ_ref-only N2 for the other record-class textures, Q3's frozen minimum. The
  alternative D5 points (A5(b), A7) are ray criteria at κ_ref and on the existing direct flows, with no multi-starts.
  The full N2 bands of B(0) and T2(0) (driver 3's Phase E) were not run (N9, N12). A3 and A4 are N1 only.
- **The model** otherwise as the one-family test: the colour-universal complex bidoublet at φ = 0, constant fields, flat
  space, a single scale μ = w in V₁ over the whole arena.

## 11. Runs, deviations and bugs

| item | what happened | disposition |
|---|---|---|
| N1 | bands runs 1–5 and q1 n1 run 1 gave the N1 bidoublet the LL mass u_φ m₀² (F6 fixes m_φ² = 0); Q1h failed (m₀² 0.9%, V_D5 5% off the one-family r6) | fixed; runs kept as *_FAILED_N1_bidoublet_mass*; Q1h then exact |
| N2 | e3f_common and e3f_bands gained helper code between runs | diffs in dev/; no effect on results |
| N3, N5 | the N2 queue was reordered within Q3 (κ_ref-only N2 first; full bands of B(0), T2(0) last) | recorded |
| N4 | runs up to q1 n1 run 2 used numpy 2.3.5 (site-packages) instead of _deps 2.5.3 | e3f_deps.py; equivalence check: tensors ≤ 10⁻¹⁶, rays ≤ 3.5 × 10⁻¹², one N2 flow bit-identical; the referee's r4 adds a cross-version check (10⁻¹⁵) |
| N6 | an empty scratch folder vanished (engine n1 run 5) | marker file in each folder; step re-run |
| N7 | a run-id parser failed on the *_FAILED_* names (bands runs 11, W run 1, alt run 1) | fixed; re-run |
| N8 | driver 2 stopped while its first N2 job ran; driver 3 runs two engines at a time; a duplicate P-U flow (n2 run 4) was stopped | run 4 kept as STOPPED_duplicate_of_run5 |
| N9 | Q1j fails for P-H's κ interpolation (3.6 × 10⁻⁶ against 10⁻⁶) | P-H's interpolated N2 edges not cited; direct edge flows instead (driver 4); Phase E pre-empted |
| N10 | e3f_q1.py's Q1g dV/dr diagnostic was rescaled after q1 n1 run 2 (referee m7) | diff in dev/; no Q1 criterion changed |
| N11 | protocol_sha() prints the hash of the grown file, not of the frozen prefix (referee m8) | the prefix is unchanged at every note |
| N12 | driver 3 was stopped after it launched the N2 multi-starts, so Phase E never started | e3f_stop_phaseE.ps1 and its log |
| N13 | the alt-scale κ_ref-only band run would have rewritten the multi-start input files of the frozen run | e3f_bands.py writes none for --alt-scale; diff in dev/ |
| N14 | the A3 multi-starts (run 5) lost a pool worker to a Windows handle error (WinError 6); 12 of 13 tasks errored | kept as run5_FAILED_broken_pool; re-run as run 6 |
| N15 | e3f_summary.py gained the direct-flow rows, point verdicts and the A3 D7 line between its interim runs 1–2 | diffs in dev/; reading only |
| N16 | the hand-typed clock labels of A6, A7 and N14 postdate the file times (referee m25) | corrected from file times; every note precedes its runs |
| A5, A6 | additions after the referee's first pass: the fixed-coupling reading and N2 at Q8's D5 scale; B(0)'s N2 edge | registered before their runs (A5(a) reads existing files) |
| A7 | addition after the second pass (M3): N2 with the run heavy neutrino at w | registered before its runs; `e3f_bands.py --run-scale`, diff in dev/ |
| A2 run 1 | "strict" not taken as a subset of "passing" | fixed; run 2 matches bau_run's counts |
| A3 basis run 1 | relative check on near-zero contractions | rescaled; the reduction holds to 3 × 10⁻¹⁵ |

## 12. Referee and dispositions

**Third pass** (a dispositions check; `working/referee.txt`, THIRD PASS): no open MUST-FIX or SHOULD-FIX, and 3
MINOR items, all applied.
- It confirms M3, S9, S10, S11 and m19–m24 as disposed of.
- A7 matches its r14 on all 14 textures and r14b on all six direct flows. The `--run-scale` diff changes only r_w.
- m25: the hand-typed clock labels of A6, A7 and N14 postdate the file times. Corrected in N16; every note precedes
  its runs.
- m26: B(0)'s tachyon onset is κ ≈ 1.0729 at the run-scale point. Added in §0, §5, §9 and §10.
- m27: r12 is now cited in §0.

**Second pass** (after all runs; `working/referee.txt`, SECOND PASS; checks r10–r14 and r14b): 1 MUST-FIX, 3
SHOULD-FIX, 6 MINOR.
- It found N2 run as frozen, with the labels following from the rule.
- Its own N2 potential reproduces all 34 N2 ray-criteria points to ≤ 1.6 × 10⁻⁹, with identical verdicts.
- P-H's exclusion and B(0)'s admission survive every variant it tried.

| item | the point | disposition |
|---|---|---|
| M3 | N2's D5 point is at 0.92–1.00 w, not w; with the run heavy neutrino at w, four path-A verdicts flip to admitted and the N1 → N2 movement of s* reverses | accepted: disclosed in §2 and §10; §0 and §5 qualify s* and the two TREATMENT-DEPENDENT labels; the run-scale reading rerun with the test's own code as A7 (§8), agreeing with r14 and r14b |
| S9 | the §0 heading "what survives every reading is misalignment" overclaims | accepted: the §0 heading is split (both treatments and all three D5 points: B, T2; every reading: B(0)) |
| S10 | B(0)'s N2 margin is mostly tachyonic (m₀² > 0 above κ ≈ 1.0715); the tachyon item should say what it means | accepted: §0, §9, §10 (the onset, the Higgs-mass reading, the referee's estimate of about 4%) |
| S11 | the BAU admissions survive Q8's scale at N1; only the fixed coupling removes them | accepted: §7 and §9 |
| m19–m24 | Q1j against the VALIDATION-FAILED rule; the three P-H multi-start tasks on the failed interpolation; the unbisected N2 bracket; "spread" defined (aligned against misaligned); r11 and r12 next to the multi-start counts; §2's D5 point holds at N1 only; A4's completed grids | accepted: §3, §5, §0, §10, §2, §7 |

**First pass** (N1 and the additions A1–A4; 2 MUST-FIX, 5 SHOULD-FIX, 18 MINOR). It found the N1 half computed
correctly and run as frozen, and reproduced every number it checked. Its items and their dispositions:

| item | the point | disposition |
|---|---|---|
| M1 | the hierarchy map holds in each texture's own window units; at a fixed coupling only B(0) and A4's x = 0 line admit, and P-U's band is the narrowest | accepted: A5(a) added; §0, §2, §5(b), §9, §10 |
| M2 | the mechanism: at LL the portal moves the edge; at N1 the flat textures' widening is the vector threshold at F5's D5 scale; "the gauge loops are unchanged" is wrong | accepted: §6 rewritten with the per-unit budget and r3's decomposition; D5-scale sensitivity in §8 and §10 (r7; A5(b) at N2) |
| S1 | multi-start confirmation rests on 1 of 54 starts at the decisive κ_ref points; A3/A4 are ray criteria | accepted: §0, §5, §9 separate them; r6 cited |
| S2 | the two-loop margins in §10 did not match the slopes | accepted: §10 table |
| S3 | missing scope items: the D5 scale and the κ reading | accepted: §10 |
| S4 | "only through ρ_M and c" is an N1 statement and omits f̂ | accepted: §0, §1, §6 |
| S5 | the universal Dirac shape is not SM-compatible; the record's PQ sentence | accepted: §2, §10 |
| m1–m18 | counts and bounds (97/97, 7 × 10⁻¹⁶, 3.1 × 10⁻¹³, 8.9 × 10⁻¹⁶, Q1h precision, 55/55, 14 textures, ρ_M* bracket); N10, N11; Q1 order; provisional labels; CCM citation; A4's single crossing; Y₊ − Y₋ orders; the LL lower edges; bands below the tree window; X3 phrasing | accepted, all in place (§3, §5, §7, §8, §9, §11) |
