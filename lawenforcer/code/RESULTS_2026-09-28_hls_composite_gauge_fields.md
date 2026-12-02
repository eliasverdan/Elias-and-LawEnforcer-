# Test HLS: can the Pati–Salam gauge fields be composites of the observer majorant? — frozen protocol (28 September 2026)

*Written at the author's request ("let's do 4"). This is candidate C of the 27 Sep force-field brainstorm, scoped the
same day (`notes/hls_scoping_2026-09-28/`: `theory.txt`, `loopholes.txt`, `design.txt`). Frozen before the run.
Everything above the marker line is frozen. Results are appended below it; deviations are recorded there, and the
verdict under the frozen rules comes first.*

## 0. Purpose, rules and inputs

### 0.1 The question

- **The majorant.** An observer's positive-definite majorant M on the DeWitt fibre V = ℝ^{6,4} has stabiliser
  S(O(6) × O(4)). Its identity component is locally Pati–Salam: so(6) ⊕ so(4) = su(4) ⊕ su(2) ⊕ su(2). The space of
  majorants is SO(6,4)/S(O(6) × O(4)), of dimension 24, with tangent space (6,2,2).
- **Candidate C** makes the 21 PS vectors the composite connection V = [g⁻¹dg]_h of the majorant sigma model
  (M = g gᵀ, g ∈ SO(6,4)), in the sense of hidden local symmetry (Bando–Kugo–Yamawaki). The PS kinetic terms would
  then be induced by loops.
- **Two claims, decided separately:**
  - **C-HLS** (kinematic): the PS vectors are the majorant's composite connection, tied to it by the HLS term
    a_i (f²/4)⟨α_h,i − V_i⟩², and compatible with a massless gluon and photon.
  - **C-IND** (dynamical): whatever V is, its kinetic term is induced. That is the compositeness condition
    1/g_i²(Λ_c) = 0 at a common Λ_c ≤ M̄_Pl, reproducing the PS couplings at m_R.

### 0.2 Rules

1. **Freezing.** The sha256 of the prefix up to and including the marker is checked by `scripts/hls_run.py`; the hash
   must be set.
2. **Files.** Script `scripts/hls_run.py`; log `results/hls_run_runN_output.txt`; record `results/hls_run.json` (with
   a per-run copy `results/hls_run_runN.json`).
3. **Imported code, unchanged:** `scripts/pt_engine.py`, sha256
   `726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777`, for `ps_gauge_coeffs`, `ps_rhs`, `sm_rhs`,
   `buttazzo_couplings`, `integrate` and the representation tables.
4. **Frozen input:** Test M's central solution `results/mp_run.json`, sha256
   `057586de1be43d50175088250b166cc6a07283cc9ac82d6dc015781d90d8991d`:
   - m_R = 4.4310 × 10¹³ GeV;
   - the PS couplings at m_R (the matching scale): g₄ = 0.56825, g_L = g_R = 0.54086;
   - y_t, y_ν and f at m_R and at k_tr = M̄_Pl = 2.435 × 10¹⁸ GeV.
5. **Runtime.** Codex CPython 3.12, numpy, scipy.
6. **Pre-freeze review.** One referee (`notes/hls_scoping_2026-09-28/referee_prefreeze.txt`) found one blocker, an
   overflow in E2's extrapolation, and several should-fix items. All were applied before freezing.

## 1. Part K: kinematics

- **K1. The algebra.**
  - Build so(6,4) on ℝ¹⁰ with η = diag(1⁶, −1⁴).
  - Cartan involution θ(X) = −Xᵀ; h = the antisymmetric part (dim 21), k = the symmetric part (dim 24).
  - Certify:
    - [h,h] ⊂ h, [h,k] ⊂ k, [k,k] ⊂ h;
    - the Killing form B = 8 tr(XY) is negative-definite on h and positive-definite on k (inertia (24+, 21−));
    - k is one irreducible h-module (its commutant has dimension 1), namely (6,2,2).
  - Embed the programme's generators in h:
    - colour su(3) ⊂ u(3) ⊂ so(6), from the complex structure J₆ on ℝ⁶;
    - B−L ∝ J₆;
    - T_L3 and T_R3 from the self-dual and anti-self-dual split of so(4);
    - Y = T_R3 + (B−L)/2 and Q = T_L3 + Y.
- **K2. Identities** on g(x) = Π_j exp(x_j A_j), with random A_j ∈ so(6,4) and analytic derivatives:
  - (i) tr((M⁻¹∂M)²) = 4 tr(α_k²);
  - (ii) the composite field strength F(α_h) = dα_h + α_h ∧ α_h equals −[α_k ∧ α_k]_h.
- **K3. The unbroken algebra.** The vacuum carries:
  - the programme's Δ_R vev δ⁰:
    - the unique (required) vector in the (10,1,3) that is annihilated by su(3) and by Y;
    - the (10,1,3) is a Hodge eigenspace of Λ³ℝ⁶ tensored with the su(2)_L-trivial Hodge eigenspace of Λ²ℝ⁴;
  - the electroweak vev, the (1,2,2) = ℝ⁴ vector, along the Q-neutral direction;
  - the HLS mass term on each factor i with a_i > 0.

  Compute the unbroken subalgebra (the common stabiliser, in the generator basis) for all 8 sign patterns of
  a = (a₄, a_L, a_R) ∈ {0, +}³. Report its dimension and whether it contains su(3) and Q. Certify that at a = 0 the
  Δ_R vev alone leaves su(3) ⊕ su(2)_L ⊕ u(1)_Y (dim 12), and with the EW vev su(3) ⊕ u(1)_em (dim 9).
- **K4. Spinor dressing.**
  - The 32 × 32 Cl(6,4) gammas and the chirality. The spin lift Σ(X) = ¼ X_ab Γ^{ab}, with indices lowered by η, is a
    homomorphism on all 45 generators.
  - The chiral 16 restricted to Spin(6) × Spin(4) is (4,2,1) + (4̄,1,2). Certify it by the Casimirs: SU(4) 15/8 on
    all 16 states; SU(2)_L 3/4 on 8 states and 0 on 8; SU(2)_R the complement.
  - The group-level lift holds: S(A) γ^c S(A)⁻¹ equals the vector action of exp(A) on the upper-index gammas, for
    one fixed convention.
  - S(h) is unitary and commutes with the chirality for h ∈ H, while S(boost) is not unitary.
  - Recorded as identities: the dressed spinor ψ̃ = S(g)⁻¹Ψ is invariant under G_global and transforms under
    H_local.
  - The normalisation ⟨X, Y⟩ = −tr₁₀(XY)/2 on h equals the engine's convention (T(4) = T(2) = ½), i.e. embedding
    index 1, for SU(4) and both SU(2)s.
- **K5. What couples to V at a_i = 0.** α_k contains no V, so the 24 Goldstones are V-neutral when a_i = 0. They
  count as V's constituents only on the a > 0 branch.
- **K6. Weinberg–Witten, recorded (not decision-bearing).**
  - In unitary gauge the unbroken global symmetry is H_diag.
  - V transforms in its adjoint; certify that the structure constants are non-zero.
  - So V quanta carry a gauge-invariant, Lorentz-covariant conserved charge, and Weinberg–Witten forbids massless
    composite V in the ordered phase.
- **Controls:**
  - **CK1.** The compact dual SO(10)/SO(6) × SO(4) through the same code:
    - K2(ii) is satisfied (it is the Maurer–Cartan equation in both cases);
    - the Killing inertia is (0+, 45−);
    - the unbroken-algebra table is equal to the non-compact one, structurally, since h is the same;
    - its K2(i) is not meaningful (M = ggᵀ = 1 for orthogonal g) and is recorded only.
  - **CK2.** A rotated vacuum M₁ = g₁g₁ᵀ gives the same unbroken dimensions for the HLS and EW part (G-covariance).
    Δ_R is not a G-representation object, so it is omitted here.
  - **CK3.** The Casimir values match pt_engine's SU4R and SU2R tables.
- **K labels:**
  - **K-CLOSED:** every pattern with a ≠ 0 loses su(3) or Q from the unbroken algebra; K1–K4 hold; the controls pass.
  - **K-OPEN:** some pattern with a ≠ 0 keeps both.
  - **K-BROKEN:** a check or control fails.
  - **INCONCLUSIVE:** no δ⁰ is found.
  - Note: Q has a component in all three factors, so K-OPEN is analytically unreachable for a sign pattern. Tuning a
    tiny a > 0 is not scanned.

## 2. Part D: the compositeness criterion

- **Contents.** The one-loop b are from `ps_gauge_coeffs`, with the fermions of pt_engine (three families of 16):

  | content | scalars | one-loop b (expected) |
  |---|---|---|
  | LRT | Test M's | (−10, −2, −2) |
  | LD | Φ, Δ_R, Δ_L, T_R, T_L | (−14/3, 4, 4) |
  | composite | Φ, X_R | (−31/3, −3, −7/3) |

  Each content is run twice:
  - (0) as it is;
  - (+G) with the 24 Goldstones added as a real (6,2,2). This counts only on the a > 0 branch, so it is a
    generous bound.
- **E1, the bubble / large-N estimator** (one loop, constituent loops only).
  - b^m_i = b_i + (11/3) C_A,i.
  - Λ_c,i = m_R exp(8π²/(g_i²(m_R) b^m_i)) if b^m_i > 0; otherwise there is no pole.
  - The control ratio κ_i = (11/3) C_A,i / b^m_i.
- **E2, full two-loop running** (a Bardeen–Hill–Lindner-type Landau pole).
  - Integrate the couplings upward from m_R with the engine's ps_rhs: two-loop gauge rows, with Yukawa traces.
    - The Yukawas start from Test M's values at m_R and are re-run under each content's gauge running up to k_tr.
      Above k_tr they are frozen.
    - The quartics are frozen throughout.
  - Stop at the first |g_i| = 100, i.e. x_i = 1/g_i² ≤ 10⁻⁴ (that factor's pole), or at the ceiling 10⁴⁵ GeV.
  - Each other factor's pole is extrapolated at one loop from that point: Δt_j = 8π² x_j / b_j if b_j > 0, with an
    infinite scale if Δt_j exceeds 700 e-folds; otherwise none.
  - Running above M̄_Pl is formal.
  - **E2 numerically undecided:** a frozen row's label changes when the pole threshold moves from |g| = 100 to
    |g| = 30.
- **Labels, per content and dressing:**
  - **D-PASS:** both E1 and E2 give every Λ_c,i ≤ M̄_Pl, with |ln(Λ_c,i/Λ_c,j)| ≤ 1 for every pair within each
    estimator (E1 and E2 need not agree with each other), and κ₄ ≤ 0.5.
    **D-PASS-SHARP** if moreover every Λ_c lies in [10^16.12, 10^17.77] GeV.
  - **D-UNCONTROLLED:** E1 meets the scale and commonality conditions, but E2 fails or κ₄ > 0.5.
  - **D-FAIL:** E1 fails (some Λ_c,i > M̄_Pl, no pole, or not common).
  - **Edge flag:** raised if the label changes when M̄_Pl is replaced by M̄_Pl·e or M̄_Pl/e.
- **Controls:**
  - **CD1.** E1() itself, with constituent b^m = N/3, reproduces Yamawaki's large-N CP^{N−1} induced coupling,
    1/g² = N/(3(4π)²) ln(Λ²/μ²), at the m_R couplings (N = 10).
  - **CD2.** `ps_gauge_coeffs` reproduces the three b vectors above to 10⁻¹².
  - **CD3.** The same pole finder on SM-only content (engine `sm_rhs`, two loops, from Buttazzo's couplings at M_t):
    SU(3) has no pole, and the U(1)_Y pole lies between 10³⁹ and 10⁴² GeV.
  - **CD4.** The couplings read from `mp_run.json` agree with (0.57, 0.54, 0.54) to 1 %.
  - **CD5.** LRT run upward from Test M's m_R couplings reproduces `mp_run.json`'s couplings at k_tr, to 10⁻⁶.
  - **CD3** also requires that SU(3) has no pole: g₃ stays below 10.

## 3. Part H: the minimal hidden sector

- **H1.** For each content, and for N = 0 … 40 vectorlike 16 + 16̄ pairs at m_R, three smallest N:
  - N_E1: D-UNCONTROLLED or better;
  - N_E2: E2 alone meets the scale and commonality conditions;
  - N_pass: D-PASS.

  Every row is recorded.
- **H2. A menu scan.** Add k₁…k₅ copies of the programme's menu multiplets:
  - (1,2,2) complex;
  - (6,1,1) complex;
  - (1,3,1) + (1,1,3) real;
  - (10,1,3) + (10,3,1) complex;
  - (15,1,1) real.

  Scan every combination with Σk ≤ 12, per content. Record:
  - the cheapest D-PASS set (fewest multiplets);
  - the look-elsewhere fraction, i.e. the share of combinations with Σk ≤ (that minimum + 2) that pass.
- **Supply check.** The construction's own fields (three families, the 24 Goldstones, one Δ_R and one Δ_L, one
  bidoublet) contain no vectorlike states, so any passing set is an extension.

## 4. Part L: loopholes

- **L1. Three covariant carrier pairs:** LD with three copies of (Δ_R, Δ_L).
  - Scored with the D rules, with the label capped at EXTENSION-ONLY.
  - It was found post hoc in the scoping, which the look-elsewhere flag records.
- **L2. Factor-selective HLS** (for example only W_R composite) is decided by K3's pattern table.
- **L3. The CM-reduction threshold** (recorded).
  - If geometry supplies a bare kinetic term (G gauged, as in the CM test), the composite V adds
    Δ(1/g_i²) = (b_c,i/8π²) ln(M̄_Pl/m_R), with b_c = (2/3, 1, 1) from the Goldstones.
  - Report it against 1/g_i²(m_R).

## 5. Overall labels

- **C-HLS:** CLOSED if K-CLOSED; OPEN if K-OPEN.
- **C-IND:**
  - SUPPLIED if any content in dressing (0) is D-PASS;
  - EXTENSION-ONLY if D-PASS or D-UNCONTROLLED is reached only with H or L1;
  - NOT-SUPPLIED otherwise.

| overall | rule |
|---|---|
| **DEAD** | C-HLS CLOSED and C-IND not SUPPLIED. Report N_min (E1 and E2). |
| **ALIVE-INDUCED** | C-HLS CLOSED, C-IND SUPPLIED |
| **EXTENSION-ONLY** | C-HLS OPEN, C-IND EXTENSION-ONLY |
| **ALIVE** | C-HLS OPEN, C-IND SUPPLIED |
| **KINEMATIC-ONLY** | C-HLS OPEN, C-IND NOT-SUPPLIED |
| **BROKEN** | any control fails |
| **INCONCLUSIVE** | no δ⁰ found in K3, or a frozen D row is E2-numerically undecided (§2) |

## 6. Known in advance (blindness)

- **K2 and K3's structure are textbook** (Bando–Kugo–Yamawaki; Harada–Yamawaki), and both scoping reports predict
  K-CLOSED.
- **E1 is precomputed** in `design.txt`: no content passes. Every SU(4) b is negative, so E2 has no SU(4) pole.
- **The pre-freeze referee ran Part K, CD2, CD3, E1 and E2 on the six frozen rows, and E1 on L1**, without running
  main() or looking at H1/H2 pole values. It reports K-CLOSED and D-FAIL for all six rows.
  - LD's SU(2) E2 poles are at 10^33.7 GeV.
  - L1's E1 scales are (18.473, 18.399, 18.399) against 18.386, i.e. D-FAIL with the edge flag.
  - So the overall label DEAD is determined before the run. The run adds the H1 and H2 numbers and records the
    rest.
- **Genuinely new:**
  - the E2 values of N_min;
  - the H2 scan;
  - K4's normalisation match and K6;
  - L3 on the engine's inputs.
- **L1 is post hoc.**

## 7. Priors

| outcome | prior |
|---|---|
| K-CLOSED | 99.9 % (analytically forced for sign patterns) |
| D-FAIL for all frozen contents | 99.9 % (seen pre-freeze) |
| overall DEAD | 99 % |
| ALIVE-INDUCED | 1 % |
| EXTENSION-ONLY or ALIVE | 1 % |
| BROKEN / INCONCLUSIVE | 2 % |

## 8. What the outcomes mean

- **DEAD (expected).**
  - The force fields cannot come from the majorant's own dynamics, and the programme's matter cannot induce them:
    they must be elementary.
  - The a = 0 remnant is exactly the separated reading: observer data are gauge labels, not suppliers of
    dynamics.
  - The remaining sources:
    - the CM route (G gauged, conditional on the majorant repair), with candidate C reduced to the L3 threshold;
    - Kaluza–Klein (kinematic only; no stable vacuum);
    - the spectral action's f₀ term, taken as a bare input.
  - N_min records the price of any future "induced PS" model.
- **ALIVE-INDUCED.** PS kinetic terms would be matter-induced at a scale near M̄_Pl. This needs an independent audit.
- **EXTENSION-ONLY.** C survives only with declared hidden multiplets: a model-building requirement, not a
  derivation.
- **ALIVE.** It would contradict the HLS mass identity. Treat it as a probable bug: audit before recording.

(Results follow below; nothing above this line was edited after the run.)


## Results (28 September 2026)

**Verdict under the frozen rules: DEAD** (C-HLS CLOSED; C-IND EXTENSION-ONLY). Every control passes.
- **C-HLS is closed.** The majorant's composite PS connection cannot give a massless gluon and photon once it is
  tied to the majorant: any a ≠ 0 removes Q, or su(3) as well.
- **C-IND needs a hidden sector.** None of the programme's contents induces the PS kinetic terms below M̄_Pl. Doing so
  would need at least 13 vectorlike 16 + 16̄ pairs, or 7 extra (10,1,3) + (10,3,1) pairs, and the construction
  supplies neither.
- **Not new.** This outcome was determined before the run (§6). The new numbers are H1 (the N_min under E2), H2 and
  L3.

### Files, hashes, run

- **Protocol prefix** `3c3749053efe37f75155eb6038210a8db72b70e0181a24d169f6c3f16de17f1c` (PASS). pt_engine
  `726a5fa3…7777` (PASS), `mp_run.json` `057586de…991d` (PASS).
- **Script** `scripts/hls_run.py`; **log** `results/hls_run_run1_output.txt`; **records** `results/hls_run.json` and
  `results/hls_run_run1.json`. Run 1, 1322 s.
- **Deviation disclosure.** To confirm the overflow fix before freezing, one H1 row (composite, N = 4) was evaluated:
  D-FAIL, with E2 = (∞, 27.7, 25.8). No other H1 or H2 value was seen before the run.

### Part K (K-CLOSED)

- **K1.** dim h = 21, dim k = 24.
  - The brackets close to 3 × 10⁻¹⁶, and the Killing form equals 8 tr to 7 × 10⁻¹⁵ with inertia (24+, 21−).
  - k is irreducible (commutant dimension 1), with Casimirs 5/2 (SU(4)) and 3/4 (SU(2)): it is the (6,2,2).
- **K2.** tr((M⁻¹∂M)²) = 4 tr(α_k²) holds to 3 × 10⁻¹⁵. The composite field strength equals −[α_k, α_k]_h to
  7 × 10⁻¹⁵ (and to 4 × 10⁻¹⁵ for the compact dual).
- **K3.**
  - δ⁰ is unique.
  - Δ_R alone leaves dimension 12 (su(3) + su(2)_L + u(1)_Y); with the EW vev, dimension 9 (su(3) + u(1)_em).
  - The pattern table:

    | a = (a₄, a_L, a_R) | unbroken dim | su(3) | Q |
    |---|---|---|---|
    | 000 | 9 | yes | yes |
    | 00+, 0+0, 0++ | 8 | yes | no (the photon is massive) |
    | +00, +0+, ++0, +++ | 0 | no | no |

- **K4.**
  - The spin lift is a homomorphism (exact).
  - It intertwines the vector action at the algebra level (exact) and the group level (1 × 10⁻¹⁵).
  - S(h) is unitary (4 × 10⁻¹⁶) and commutes with the chirality; S(boost) is not unitary (deviation 4.7).
  - The 16 is (4,2,1) + (4̄,1,2): SU(4) Casimir 15/8 on all 16 states; SU(2)_L and SU(2)_R 3/4 on complementary
    halves.
  - The engine normalisation is ½, for all generators.
- **K5.** The Goldstones are V-neutral at a = 0.
- **K6.** The structure constants are non-zero. So V carries H_diag charge, and Weinberg–Witten applies to massless
  composite V in the ordered phase.
- **Controls:** CK1 (the compact dual; inertia (0+, 45−)), CK2 (the rotated vacuum) and CK3 (the Casimirs equal the
  engine tables) all pass.

### Part D (every frozen row D-FAIL)

- **Controls:**
  - CD1: E1() reproduces Yamawaki's large-N formula to 1.4 × 10⁻¹⁴.
  - CD2: the b vectors are exact.
  - CD3: the SM U(1)_Y pole is at 10^40.77 GeV, and SU(3) has no pole (g₃ = 0.34 at the end).
  - CD4: the m_R couplings are (0.56825, 0.54086, 0.54086).
  - CD5: LRT reproduces Test M's k_tr couplings to 1.5 × 10⁻¹⁴.

| content | b | b^m | κ | E1 log₁₀ Λ_c | E2 log₁₀ Λ_c | label |
|---|---|---|---|---|---|---|
| LRT (0) | (−10, −2, −2) | (4.67, 5.33, 5.33) | (3.14, 1.38, 1.38) | (36.4, 35.6, 35.6) | none | D-FAIL |
| LRT (+G) | (−9.33, −1, −1) | (5.33, 6.33, 6.33) | | (33.6, 32.2, 32.2) | none | D-FAIL |
| LD (0) | (−4.67, 4, 4) | (10, 11.3, 11.3) | (1.47, 0.65, 0.65) | (24.3, 24.0, 24.0) | (none, 33.7, 33.7) | D-FAIL |
| LD (+G) | (−4, 5, 5) | (10.7, 12.3, 12.3) | | (23.6, 23.2, 23.2) | (none, 30.1, 30.1) | D-FAIL |
| composite (0) | (−10.33, −3, −2.33) | (4.33, 4.33, 5) | | (38.2, 40.7, 37.1) | none | D-FAIL |
| composite (+G) | (−9.67, −2, −1.33) | (5, 5.33, 6) | | (34.9, 35.6, 33.2) | none | D-FAIL |

- In every content the SU(4) factor is asymptotically free (b₄ < 0), so E2 finds no SU(4) pole.
- Even counting constituent loops only (E1), the induced scale lies 5–22 decades above M̄_Pl = 10^18.39 GeV.
- No row is E2-numerically undecided.

### Part H (the minimal hidden sector)

- **H1.** Vectorlike 16 + 16̄ pairs at m_R:

  | content | N_E1 | N_E2 | N_pass |
  |---|---|---|---|
  | LRT | 8 | 15 | 15 |
  | LD | 6 | 13 | 13 |
  | composite | 8 | 15 | 15 |

- **H2.** The menu scan (6188 combinations per content, Σk ≤ 12). In each content the cheapest D-PASS set is copies
  of the (10,1,3) + (10,3,1) pair:
  - 8 for LRT, 7 for LD, 8 for composite;
  - 196, 356 and 156 passing combinations in total;
  - look-elsewhere fractions 1.0 %, 1.4 % and 0.8 %.
- **Supply.** The construction has no vectorlike states and one (Δ_R, Δ_L) pair, so every passing set is an
  extension.

### Part L

- **L1** (three carrier pairs, post hoc).
  - E1 gives (18.473, 18.399, 18.399) against 18.386: just above M̄_Pl, by 0.09 and 0.01 decades.
  - E2 gives (24.3, 18.5, 18.5).
  - So D-FAIL, with the edge flag set.
- **L2** is closed by K3's table: every a ≠ 0 pattern loses the photon.
- **L3.** If geometry supplies a bare kinetic term (the CM route), the composite part adds Δ(1/g²) = 0.092 (SU(4))
  and 0.138 (SU(2)). That is 3.0 % and 4.0 % of 1/g²(m_R), a non-universal threshold of about 1 %.

### What it means

1. **The force fields cannot be composites of the observer majorant.**
   - In the phase where the majorant has a value, which is the one that gives Pati–Salam, the hidden-local-symmetry
     vectors are massive, or they break the photon.
   - The programme's matter is far too weak to induce them: its SU(4) is asymptotically free.
2. **The a = 0 remnant is the separated reading.** The majorant is a gauge label and supplies no dynamics.
3. **What remains:**
   - the Pati–Salam gauge fields as **elementary** fields with declared kinetic terms (the spectral action's f₀
     term, or the division of labour);
   - the CM route, where this test adds only a 3–4 % threshold;
   - Kaluza–Klein, which is kinematic only (no stable vacuum, Test FVS).
4. **The price of an "induced PS" model** is at least 13 vectorlike 16 + 16̄ pairs, or 7 extra (10,1,3) + (10,3,1)
   pairs, near m_R.
