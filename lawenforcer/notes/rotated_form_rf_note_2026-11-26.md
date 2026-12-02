# Scoping RF: the rotated-form principle (26 November 2026)

Brief frozen in `BRIEF_RF.txt` (2026-11-26T21:46Z, before any computation). Scripts and outputs in `working/`
(`rf_build.py`, `rf_bound.py`, `rf_bench.py`, each with `*_output.txt`). Unrefereed, single agent.
Labels: [C] computed here, [R] record file:line, [H] argument/hypothesis, [E] estimate, [L] literature (not fetched).

## 0. Short answer

- **The idea carries content, but it is not the content the benchmark needs.** "Bounded on the real Lorentzian fibre,
  then rotated to the tetrad slice" kills every shape term that the compact symmetry alone allows, *within whatever
  group G_L one takes*. Which weights it then fixes depends entirely on G_L:
  - **G_L = Spin(6,4) on 10 ⊕ 126 (= Sym²(16) acted on by Spin(6,4); RF-a = RF-b).** Fixes the 126 part: one norm
    for Δ_R, Δ_L, the 126's sextet and Σ, so **pS = λ_N and the A–S portal = 1** [C, from S3-a]. Leaves **pF free**
    (two irreducible pieces, two quartic constants and two kinetic constants), the F–A and F–S portals free inside
    |s| ≤ 1 (and forced equal), and a free Φ-shape term b|HᵀηH|² ≥ 0 (|det Φ|-type) that B1 sets to zero [C].
    This is Check ST's tie, already run and counted (count stays 7) [R].
  - **G_L = U(8,8) on Sym²(16) (RF-b′; U(8,8) is the group of the only Spin(6,4)-invariant structure on the 16).**
    Of the two U(8,8) quartics only λ(Tr X)² is bounded [C, exact]. Its image is λ(Tr SS†)², the unweighted norm on
    the whole 136: **pF = pS = λ_N, all three portals 1, both sextets in, no PQ- or U(1)_X-charged term** [C + R].
    This converts the record's U(16) result "norm-only is still a choice" (r free) into r = 0 [new]. At r = 0 the
    record's U16 run has D5 first with margin and M_WR in band for Λ_b just under 2e15 GeV [R], but **pF = 1 is far
    outside the light-Higgs tolerance 0.2–0.42** [R], and the four PQ-charged boundary couplings are forbidden.
- **Benchmark:** RF-a's value pS = 1 lands inside (0.7–1.43); stage-1 check with the sextet at Λ_b = 1.375e15
  (§3.1): D5 + mirror non-tachyonic, (iv) +0.037, M_WR 1.24 m_R in band; the fit is not re-closed (no Higgs mass). RF-b′'s pF = 1 lands outside;
  every Spin(6,4) form of RF forbids the PQ-charged couplings b85, b86 (by boundedness) and b93 (by invariance) that
  the light Higgs uses.
- **R5:** RF-a net 0 by the record's rule (a number swapped for a condition, as in Check ST). With "V_L is the square
  of one invariant form" added (RF-sq-w) it also fixes the portals, and if the record accepts it *in place of* B1 the
  count would be 6, conditional on a run with the 10's sextet added and pF re-tuned (§4). RF-b′ is not applicable to
  the benchmark (it cannot hold the light Higgs); for the gauge-loop setting alone it is a premise swap, B1 → (RF +
  U(8,8)), net 0. A strengthening (origin = global minimum of V_L on the real fibre) also gives B3 (§5).
- **Physical status:** a postulate. Every derivation route the brief lists is closed in the record or does not reach
  the fibre (§1.3).

## 1. Statement

### 1.1 Candidate and variants
P-RF: *the boundary potential V_b is the holomorphic image, on the tetrad slice V₊ ⊕ iV₋, of a potential V_L that is
invariant under a group G_L of the real Lorentzian fibre and bounded below there; the kinetic term is the image of the
same G_L-invariant form.* "Holomorphic image" = continue each invariant in (φ, φ̄) with both rotated by the same phase
(CQ's convention [R: contour_quartic_check NOTE l.12-14]); on Sym²(16) this is S̄ → h̄ S̄ h (equivalent, up to a
complexified-group transformation, to S → USUᵀ, U = diag(1, i) on the (8,8) blocks) [C: D·MB = 1 below].

| Variant | G_L, content | Bounded V_L (this note) | Image (compact slice) |
|---|---|---|---|
| RF-126 | Spin(6,4), 126 | λQ126² (S3-a) [R] | λN126²: one norm on Δ_R, Δ_L, sextet, Σ |
| RF-a | Spin(6,4) × U(1)₁₀ × U(1)₁₂₆, 10_C ⊕ 126 | aQ10² + b\|P10\|² + λQ126² + cQ10Q126, a, b, λ ≥ 0, c² ≤ 4aλ [C] | same forms with Q → N, P10 unchanged |
| RF-a′ | as RF-a without U(1)₁₀ | adds 2Re(e Q126P10) + 2Re(e′ Q10P10), bounded jointly with b [C] | adds Re(e N126 P10): a Δ†Δ det Φ term |
| RF-b | Sym²(16), S → gSgᵀ, g ∈ Spin(6,4) | identical to RF-a (Sym²(16) = 10 ⊕ 126) [C] | identical |
| RF-b′ | Sym²(16), U(8,8) | λ(Tr X)², X = S h̄ S† h [C] | λ(Tr SS†)² = λ(Σ\|z\|²)² |
| RF-sq | Spin(6,4), V_L = λ(kinetic form)² | by assumption | equal weights after canonical normalisation: B1 unweighted, restated |

Scope: P-RF constrains quartics. Plain boundedness allows mass terms (λQ² + m²Q is bounded below, image m²N): B3 is
not implied. Phase invariance is assumed as in S3-a; §2.4 shows what dropping U(1)₁₀ adds.

### 1.2 What would make it a consequence
The only reading that makes the two conditions one statement: *the boundary theory is a holomorphic function on the
complexified field space and must be stable on every real form the geometry supplies* — the Lorentzian fibre (where
the metric values live) and the tetrad slice (where the kinetic form is positive). Here Lorentzian stability implies
compact stability (every bounded V_L maps to a positive form-polynomial on the slice, §2.5), so the content is the
Lorentzian condition alone. No mechanism in the record supplies such a principle [H].

### 1.3 The routes in the brief, against the record
| Route | Record status | Bearing on P-RF |
|---|---|---|
| Euclidean / pre-Lorentzian phase handing data down | Euclidean-first base, no-boundary, signature change CLOSED (PS type and chirality lost) [R: emergent_metric_scoping NOTE l.24-25, citing time_direction l.65-67]; "born fair" coupling OPEN-GENERIC [R: same, l.6-12] | A Euclidean phase would hand down a compact-bounded potential: an open cone (CQ). P-RF needs the opposite datum, stability on the Lorentzian fibre. Not supplied. |
| Osterwalder–Schrader / reflection positivity | CLOSED as a source of the positive norm: continues the base's time translation, not the field contour [R: start_origin_round NOTE l.25] | Does not act on the fibre. Not supplied. |
| Krein / majorant (door H9) | H9 CLOSED (theorem) as a gauge removal of negative norms [R: door_h9 NOTE l.56, l.243] | For a single Krein form P-RF's output is "V = λ(majorant)²". That names B1 in Krein language; it does not choose the weights between Krein spaces (RF-a) — only U(8,8) makes the space single. Restatement. |
| Signature transition | Tetrad slice = endpoint of the convergent family; convergent in Feynman–de Donder gauge only; the geometric (6,4) slice is never a limit; real structure axiom-dependent [R: signature_transition NOTE l.44, l.47-49, l.60] | P-RF imposes a condition on a slice the record shows is not reached by a convergent contour. CQ: convergence itself gives only compact boundedness [R: CQ NOTE l.23-31]. Not supplied. |

## 2. Computation [C] (`working/rf_build.py`, `rf_bound.py`)

### 2.1 Construction
- Cl(6,4) from Euclidean Cl(10) (e_a = Γ_a, iΓ_a), chiral 16, 45 generators (15+6 compact anti-Hermitian, 24
  noncompact Hermitian). The 16 carries exactly one invariant Hermitian form, h, of signature (8,8): + on the
  (4,2,1) block (L), − on (4̄,1,2) (R). Compact generators block-diagonal, noncompact off-diagonal.
- Sym²(16), S → gSgᵀ, 136 complex. Casimir eigenvalues 2.25 (×10) and 6.25 (×126): Sym²(16) = 10 ⊕ 126 as
  Spin(6,4) modules; the projectors are orthogonal in the U(16) norm. Weight spectra: 10 self-dual, 126 not (so the
  126 has no holomorphic quadratic invariant), 16 not.
- Invariant Hermitian forms: B_h(S) = Tr(S h̄ S† h) is invariant (9.8e-16) and splits exactly as B_h = Q10 + Q126
  (Schur), Q10 of signature (6,4), Q126 of (66,60). Krein signs by PS block: + on LL and RR (Δ_L, Δ_R, both sextets),
  − on LR (Φ, Σ), as in the record [R: door_h9 NOTE s.3].
- One invariant symmetric bilinear form, on the 10: P10 = HᵀηH.
- The 10 has 4 of its 10 dimensions in LR (Φ) and its sextet split 3 + 3 between LL and RR: the 10's (and the 126's)
  sextet is a ±-mixture of the record's two sextets X_R (in S_RR) and X_L (in S_LL); P10 has LL–RR entries of 0.185.
- All invariants checked under random finite Spin(6,4) elements (noncompact included): relative changes ≤ 6e-11.
  Tr X and Tr X² are also U(8,8)-invariant (≤ 6e-12); Q10 alone is not (changes by O(10²)).

### 2.2 U(8,8): only (Tr X)² is bounded
- Quartic U(8,8)-invariants on Sym²(16): (Tr X)² and Tr X², X = S h̄ S† h (Sym²(Sym² C¹⁶) = S₍₄₎ ⊕ S₍₂,₂₎, two
  pieces; the record's U(16) count [R: u16_start_test REPORT_U16 l.69; composite_start_scoping NOTE l.12]).
- On {Tr X = 0}: disjoint LL + LR configuration gives Tr X² = +6; the configuration S_LL = E₁₁, S_RR = −E₁₁,
  S_LR = E₁₁ gives Tr X² = −8 [C]. So Tr X² takes both signs on the null cone of Tr X and λ(Tr X)² + μ Tr X² is
  unbounded for every μ ≠ 0: exact.
- Multistart (8 starts, analytic gradients, unit sphere): min of (Tr X)² + r Tr X² = −2.5e-2, −1.9e-2, −2.5e-3,
  −1.9e-3 for r = +0.05, −0.05, +0.005, −0.005 [C].
- Compact image: D·MB = identity, i.e. (Tr X)² → (Tr SS†)², and Tr X² → Tr(SS†)² (the U16 test's single trace).
  **So RF-b′ sets the U16 test's r to 0.** On the compact side r ∈ (−1, ∞) is allowed [R: REPORT_U16 l.69-71].

### 2.3 Spin(6,4) on 10 ⊕ 126 (RF-a, RF-b)
- Phase-invariant quartic invariants: 10 alone 2 (Q10², |P10|²; Sym²10 = 1 + 54), 126 alone 4 [R: CQ NOTE l.22],
  mixed 2 (Q10Q126 and J10·J126, the 45-current product; 10 ⊗ 126 = 210 + 1050 and Sym²10 = 1 + 54 by the Casimir,
  `working/rf_extra.py` [C]).
- Restriction to H = 0 forces the 126 part to λQ126² (S3-a [R: DISPOSITIONS_FG_SX l.19-20]); restriction to φ = 0
  gives a, b ≥ 0. The mixed cone by LP (1600 points: random, Krein-null, P10-null, near-joint-null, rescaled
  10:126 ratios): at a = λ = ½, c ∈ [−1.0004, 1.0001] (b = 0) and [−1.0008, 1.0002] (b = 1), i.e. c² ≤ 4aλ;
  **d (J·J) = 0 exactly** in both; min b = 0 [C]. On 400 near-joint-null points J10·J126 ranges −1.2e-2 … +1.2e-2.
- Multistart: (Q10+Q126)² ± 0.05 J·J → min −4.4e-3 (unbounded); Q10² + Q126² + 2.04 Q10Q126 → −1.0e-2;
  (Q10+Q126)² → +6e-15; (Q10−Q126)² + |P10|² → +1e-9; 0.3Q10² + Q126² + 2√0.3 Q10Q126 → +1e-12 [C].
  The last is the benchmark-like pF = 0.3 perfect square: **bounded, so allowed. Boundedness does not fix pF.**

### 2.4 Without U(1)₁₀ (RF-a′)
- One more invariant of type 126̄·126·10·10: Q126·P10 (unique: Sym²10 ∩ 126⊗126̄ = {1}). LP at a = λ = ½, b = 1:
  coefficient of Re(Q126 P10) within [−1.44, 1.54], consistent with the exact |e|² ≤ λb (±1.414) [C]. Likewise
  Q10·P10. In PS language Re[e(|Δ_R|² + |Δ_L|² + |T126|² + |Σ|²) det Φ]: a b84-type term, but tied across Δ_R,
  Δ_L, Σ and the sextet, and only with b > 0.
- Type 126̄·126·126·10 (Δ†ΔΦΣ, the record's b85, b86): one invariant exists (210 channel), but it is linear in H:
  scaling H → εH on the 126 null cone leaves it O(ε) against O(ε²–ε⁴) bounded terms, so boundedness kills it unless it
  vanishes on the whole null cone, which would make it Q126 × (an invariant linear in H and in the 126), and none
  exists [H].
- Type 126̄·126³ (Δ†ΔΣΣ, b93): no invariant at all (126⊗126̄ and Sym²126 share no irreducible) [L/standard].
- The record's PQ-charged boundary couplings are basis_191 entries 84 (R R̃ P P), 85, 86 (R R̃ P S), 93 (R R̃ S S)
  [C: read from gl_mechanisms/glhe/basis_191.pkl, 0-based; identification with b84…b93 assumed].

### 2.5 Images and what is fixed
- Under S̄ → h̄S̄h: MB → identity; Q10 → N10 = P10 projector, Q126 → N126 = P126 projector (both PSD, invariant under
  the compact generators k + ip to 2e-15); holomorphic P10 unchanged; Tr X² → Tr(SS†)² [C].
- In the record's canonical fields each PS block has weight 1 in Tr SS† [R: REPORT_U16 l.59-65, referee l.8-11].
  N10 = F + |T10|², N126 = A + |T126|² + S with T10, T126 the ±-mixtures of X_L, X_R.

| Benchmark item | RF-a (= RF-b) | RF-b′ (U(8,8)) |
|---|---|---|
| pS/λ_N | **1** (fixed) | **1** |
| A–S portal sAS | **1** | **1** |
| pF/λ_N | free (a/λ, and Z10/Z126) | **1** |
| F–A, F–S portals | free, equal, \|s\| ≤ 1 | **1** |
| sextet weights | 126's sextet at λ_N; the 10's sextet T10 at pF with Φ's portal | both at λ_N |
| Φ shape term \|HᵀηH\|² (det Φ-type) | free, b ≥ 0 (B1: 0) | forbidden |
| PQ-, U(1)_X-charged terms at Λ_b | none forced: Q's are PS-diagonal, so a charge per PS piece (T10 with Φ) keeps them neutral [H]; but in the X_L/X_R basis (physical only if the sextets get Sym²(16)-type Yukawas) a ≠ λ gives the PQ-charged bilinear ⟨X_L, X_R⟩. b84-type only without U(1)₁₀; b85/86/93 forbidden | all forbidden (PQ, U(1)_X are the block phases, inside U(8,8)) |
| Kinetic signs | positive on the slice (majorant) | positive |

## 3. Benchmark comparison

Predictions (brief P5): pS = 1 inside (0.95); pF = 1 outside (0.95). Both hold:
- RF-a/RF-b: pS = 1 ∈ 0.7–1.43 (flags) and 0.84–1.4 (margins) [R: status_summary NOTE l.96]. Already run at K1
  without the sextet as Check ST T1: flags hold, M_h 127.40 GeV, M_WR 1.249 m_R, K1's margins lost; a tie benchmark
  with K1's Higgs mass needs pF raised by about 13–16 % [R: sigma_tie_st NOTE l.33-39]. A2 portal 1 = K1's value.
  pF and the F portals are not fixed, so nothing else is tested.
- RF-b′/RF-sq: pF = 1 against 0.2–0.42 (flags) / 0.28–0.33 (margins) [R: status_summary l.95]: **outside by a factor
  2.4–3.3**. Also q = pS/pF = 1 against K1's 3. Portals 1 = K1. In addition RF-b′ forbids the PQ-charged couplings, so
  the benchmark's Higgs lever (E via b84–b93) is gone. Not run: the decisive run would be the GL-JN4 chain on the
  full Sym²(16) content at equal weights with PQ broken by something RF allows; the record has no such source, and its
  own tolerance table already puts pF = 1 outside the flags. The gauge-loop part alone is the U16 run at r = 0:
  D5 first, tangent Hessian 0.054–0.056, M_WR 4.74e14 (Λ_b 1e16) and 8.35e13 = 1.85 m_R (Λ_b 2e15), so in band for
  Λ_b a little under 2e15 [R: REPORT_U16 l.81-82, l.91, l.100; E: M_WR ∝ Λ_b^1.065, DISPOSITIONS_BS item 4].

**Stage-1 check at pS = 1 with the sextet** (`working/rf_bench.py`, bsx engine, stored fit, K1 couplings, no re-fit,
no ORDER): §3.1.

### 3.1 Stage-1 check at pS = 1
Prediction, written 22:00Z before the run's output: Λ_b = 1.375e15 → M_WR/m_R ≈ 1.25 (Check ST's tie ratio
1.249/1.144 applied to BS(b)'s 1.1445); D5 a local minimum, no tachyon, (iv) positive; at 1.5e15 ≈ 1.37.
Result [C] (`working/rf_bench_output.txt`, `rf_bench_results.json`; controls reproduce BS1(b) M_WR 1.14447908 and
BS1(a) 1.25555513 to all printed digits):

| Λ_b (GeV) | pS | M_WR/m_R | D5 Hessian (neg / lowest) | mirror neg | (iv) tree / CW | lowest masses (M/M_WR) R, L, P, S, X | fit residual RG (no re-fit) |
|---|---|---|---|---|---|---|---|
| 1.375e15 | 0.9 (K1/BS H_b) | 1.1445 | 0 / 0.0356 | 0 | +0.0331 / +0.0328 | 0.642, 0.718, 0.493, 0.685, 0.820 | −1.2e-2 |
| 1.375e15 | **1.0 (RF tie)** | **1.2415** | 0 / 0.0356 | 0 | **+0.0368 / +0.0356** | 0.632, 0.707, 0.493, 0.703, 0.810 | −5.0e-2 (dy −6.2 %) |
| 1.5e15 | 0.9 | 1.2556 | 0 / 0.0357 | 0 | +0.0331 / +0.0329 | 0.641, 0.718, 0.493, 0.685, 0.819 | +2.8e-3 |
| 1.5e15 | **1.0** | **1.3618** | 0 / 0.0357 | 0 | +0.0368 / +0.0356 | 0.631, 0.707, 0.493, 0.702, 0.809 | −3.7e-2 |

Reading: at the tie D5 stays a non-tachyonic local minimum with its mirror, (iv) keeps (and slightly increases) its
sign, no block goes tachyonic, M_WR rises 8.5 % and stays in the band 0.6–1.7 (predictions 1.25 and 1.37: held, 1.24 and 1.36). The
third-family fit does not close at K1's un-refitted couplings (top residual −6 %), so the Higgs mass is not a result
here; Check ST's re-fit at the tie (no sextet) gave 127.40 GeV and needs pF up by about 13–16 % for 125 GeV
[R: sigma_tie_st l.36-39]. Not run: ORDER (global multistart), the re-fit (stage 2), T10.

## 4. R5 accounting

| | Removes | Costs | Net |
|---|---|---|---|
| RF-a / RF-b | q (pS); the A–S portal (but the three portals are one item and F-portals stay) | the principle; Spin(6,4) completeness of the 10 (T10, a second sextet, at pF) or else Φ outside any Spin(6,4) piece (then B1 is still needed for Φ) | 0 (Check ST's own accounting: "swaps a number for a condition" [R: sigma_tie_st NOTE l.60-61]) |
| RF-sq-w (RF-a + "V_L is the square of one invariant Hermitian form") | q; the portal item (all three = +1 for one sign choice) | the principle in place of B1; T10 at Φ's weight | −1 at best, conditional (below) |
| RF-b′ (benchmark) | pF, q, portals (3 hard items), B1's form | the principle + U(8,8); second sextet; the light Higgs (pF outside, PQ couplings forbidden) | not applicable: the benchmark fails under it |
| RF-b′ (gauge-loop setting only) | B1 (form and weights on all of Sym²(16)); B2 (sextet exclusion; already droppable [R: start_origin_round NOTE l.36]); fermion number and parity of the start | P-RF + U(8,8) | 0 (premise swap) |
| RF-b′+ (origin = global min on the real fibre, §5) | as above + B3 | one strengthened principle | −1 only if the bundle is accepted as one premise; not a light-Higgs benchmark |

**The best case, stated adversarially.** On the record's own fields, RF-sq-w gives V_b = (√λ_N N126 + √pF N10)²:
B1's form with q fixed (pS = λ_N) and the portals fixed at +1 by "square of one form". That is B1 + the tie, plus
the 10's sextet T10 at Φ's weight. The fixed values are what B1 + tie already declare, so the content is that the tie
is *explained* by Schur on the Spin(6,4) pieces, and the positive compact norm on the 126 (which Test FG called "not
group-derived" [R: DISPOSITIONS_FG_SX l.27]) is now the rotated image of the unique bounded quartic. CQ had already
noted that this needs the Lorentzian-boundedness condition [R: CQ NOTE l.27-30]. A count of 6 instead of 7 needs three
things, none of which this note settles: (1) the record accepts P-RF + Spin(6,4) as the statement of the start in place
of B1, not as an addition (Check ST counted the bare tie as a swap); (2) "square of one form" is accepted as part of
the principle (boundedness alone leaves the portals in [−1, 1], with portal = 1 needed to under 1 % [R: status_summary
NOTE l.97; gl_mechanisms NOTE l.583]); (3) the benchmark survives the tie with T10 added: Check ST found a tie benchmark needs pF ≈ 0.34-0.35
(still inside the flags, outside K1's margins estimate) [R: sigma_tie_st l.39]; T10 and the sextet re-set of Λ_b not
run. The run that decides it: BS stages 1-2 with content R, L, P, S, T126, T10, start (√λ_N N126 + √pF N10)², pF
re-tuned, Λ_b re-set, ORDER. Even then the PQ-charged couplings b85, b86, b93 must stay declared outside the principle,
so P-RF holds only for the PQ-neutral start.

## 5. Beyond the quartic
- **B3.** Plain P-RF allows masses. The strengthening "V_L ≥ V_L(0) on the real fibre" kills every invariant mass
  term, because every invariant quadratic (m₁²Q10 + m₂²Q126, or m² Tr X) is indefinite [C: signatures (6,4), (66,60);
  Tr X has the (8,8)-induced signature, + on LL, RR and − on LR]; it also kills cubics. Caveat [H]: on the Lorentzian side the sign of V is not the energy of Krein-negative
  modes (with kinetic form Q a mass m²Q is mode-by-mode healthy), so this criterion, like P-RF's own boundedness, is a
  potential-only condition whose physical meaning there is unclear.
- **Input (iv)** (sign of (15,2,2) above (1,2,2)): nothing. Φ and Σ share the LR block, both Krein-negative; under
  U(8,8) they are rotated into each other and degenerate at Λ_b; the split comes from loops as in the record [C, H].
- **Krein-negative blocks:** P-RF supplies positive kinetic terms for Φ and Σ on the slice (the majorant), as CQ
  already noted [R: CQ NOTE l.44-46]. Nothing new.
- **Λ_b:** none (no scale in the principle or the slice).
- **PQ and fermion number:** under U(8,8) the commutant of PS is U(1)_L × U(1)_R (block phases), which are the
  record's PQ and U(1)_X [R: REPORT_U16 l.55-56]. RF-b′ therefore conserves both at Λ_b — consistent with the
  fermion-number premise, inconsistent with the benchmark's PQ breaking at Λ_b.
- **Yukawas (aside, [H]):** if the same U(8,8) logic were applied to ψᵀ(hS̄h)ψ there would be one Yukawa matrix for
  f, y, s (Majorana, Φ and Σ couplings equal per family); the benchmark's f₃ 0.40, y 0.53, s 0.006 contradict it.
  P-RF is a statement about the potential only.

## 6. Predictions scored (BRIEF_RF s.3)
P1 held; P2 held (J·J killed; free |P10|² term); P3 held; P4 held (exact); P5 held; P6 held (no fall, except the
argued RF-b′+ bundle in the setting without the light Higgs); P7 held (with the B3 strengthening as an addition).

## 7. Not done / limits
- No referee. The LP is an outer approximation on 1600 points; the U(8,8) statement is exact; the 210-channel kill
  is an argument, not computed; the 126̄·126³ absence and the 10⊗126 decomposition are standard tables, not fetched.
- Non-phase-invariant Spin(6,4) quartics of other charge types (e.g. the 54 channel (HH)(φφ)) not enumerated; the
  averaging argument (phase-average of a bounded V is bounded; charged parts must vanish on its zero set) was not
  carried through numerically.
- Real-10 variant (Φ a single real bidoublet): only Q10², no b term; not relevant to the complex Φ of the benchmark.
- No ORDER and no re-fit in the stage-1 check; the GL-JN4 chain at equal weights not run.
