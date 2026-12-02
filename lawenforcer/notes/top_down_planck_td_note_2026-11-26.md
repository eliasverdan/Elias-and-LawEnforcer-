# Scoping TD: working down from the Planck scale (26 November 2026)

*Unrefereed scoping, single agent. Brief frozen before any computation: `BRIEF_TD.txt`. Scripts and outputs in
`working/` (py -3.11, one thread). Nothing in the record was edited; nothing committed. Labels: [C] computed here,
[R] record file (DISPOSITIONS take precedence), [H] hypothesis, [E] estimate, [A] short argument, [L] literature from
memory (not fetched). N = spectral_route_2026-09/notes.*

## 0. Short answer

- **The gap, top-down** [C, `td_gap_output.txt`]: M̄_Pl = 2.435e18 GeV sits 1771 × (7.5 e-folds, 3.25 decades) above
  Λ_b = 1.375e15 (benchmark H_b). Between them, in the model's own numbers: the gauge couplings are weak and smooth
  (1/α ≈ 37.5 at their meeting point, ≈ 27 (SU(2)) and ≈ 36 (SU(4)) at M̄_Pl); gravity's coupling G E² rises from
  1.3e-8 at Λ_b; and the scalar sector, with λ_N = 1 at Λ_b, hits its one-loop pole 0.30 e-fold above Λ_b
  (1.85e15). Nothing the record contains describes 1.85e15 to 2.4e18.
- **The coincidence "Λ_b ≈ meeting point ≈ pole" is real but not forced.** With the benchmark's content (Σ complex +
  one sextet) the PS couplings meet at 1.16e15 (2 loops) / 1.23e15 (1 loop) = 0.84-0.90 Λ_b; the pole is at
  1.34 Λ_b. All three lie within 0.47 e-fold. This is the record's own no-preference statement (Tests MP, MP-SC,
  Scoping NP2), already graded NO-GO for a test because the pole's scheme is free by O(1) e-fold [R]. Λ_b itself is
  fixed bottom-up by the M_WR band (declared); the pole's position follows from λ_N (a hard item). Not re-offered.
- **Induced gravity from the model's own content** [C]: N_eff = N_0(1-6ξ) + N_W - 4N_V = 92 (triplets + bidoublet),
  212 (+Σ), 224 (+Σ + sextet) at ξ = 0, so M̄_Pl is induced with a cutoff M_* = 5.0-7.8e18 GeV = 2-3 M̄_Pl. The side
  session's estimate is reproduced. **With ξ = 1/6 for every scalar (the spectral action's coupling) N_eff = 48 - 84 =
  -36 whatever the scalar content: the induced Newton constant has the wrong sign.** Inducing M̄_Pl at Λ_b would need
  N_eff = 3.0e9 (1.3e7 × the content).
- **The five readings:**

| | Reading | Grade | Why (short) |
|---|---|---|---|
| (a) | compact SO(10) takes over above Λ_b | CLOSED | gauged: unification at 1.16-1.43e15 is excluded by proton decay by 160-1000 in lifetime against the record's M_* = 5.1-6.5e15 [E from R], and the adopted Z_3 ⊂ U(1)_X does not commute with SO(10) [A]; ungauged: a symmetry of the boundary data that fixes pS = λ_N (Check ST's tie, already counted) and nothing else (Checks CQ, FG, U16) [R] |
| (b) | the scalar Landau pole makes B1 generic | CLOSED | [C] near B1, 32 rank-4 shape directions shrink relative to the norm running up (∝ λ^-0.912, confirmed to 3 %), but **4 rank-2 directions grow** (∝ λ^+0.059: two norm fractions, two PQ-charged Φ bilinears × N); absolute shapes grow as λ^+0.088, so the pole does not wash them out (record: GL-EB A1, GL-HS); generic starts at m_R keep relative shapes 0.01-0.24 at λ_N = 10-30; the norm-fraction flow has no interior UV attractor |
| (c) | M̄_Pl is where this content induces gravity | OPEN-GENERIC (numerically coherent at ξ ≈ 0), no count change | needs ξ ≲ 0.14 (fails at 1/6); the coefficient is regulator-dependent, so M_*/M̄_Pl is not predicted; a perturbative scalar sector up to M_* needs λ_N(Λ_b) ≲ 0.036 (n = 260), outside the benchmark's 0.3-3; with λ_N ~ 1 the content ends at 1.85e15 and the species above it are unknown |
| (d) | a pre-Lorentzian era hands down PS-invariant data | CLOSED as a Planck-scale mechanism; OPEN-GENERIC only at ≈ Λ_b | running down from a strong-coupling hand-over the rank-4 shapes grow relative as λ^+0.91 and gauge loops add ~1e-3 per e-fold, so the hand-over must sit within ~1 e-fold of Λ_b, 7 e-folds below M̄_Pl, where G E² ~ 1e-8 [C+R]; the record already says the start must be set near 1e15-1e16 (start-origin round, GL-C) |
| (e) | anything else | nothing open | gauge-sector unification at M̄_Pl does not happen; scalar asymptotic safety, O(N) fixed points, compositeness, AS boundary conditions, Planck operators are closed or model-building in the record |

- **Synthesis:** working down from M̄_Pl, the first scale the model itself defines is Λ_b, and it is defined from below:
  it is where the elementary scalar sector's perturbative description ends, which happens to lie within half an
  e-fold of where the gauge couplings meet. Every number the construction still declares sits within ~1 e-fold of
  Λ_b. A Planck-scale principle could only act through a stage at ~1e15-1e16 that the record does not have.
- **R5:** no reading lowers the count. Predictions P1-P8 held (P4 with two more rank-2 directions than predicted;
  P5's link to B1T is a hypothesis; its "absolute" half was already in the record).

## 1. The gap in the model's own numbers (task 1) [C unless marked]

Script `working/td_gap.py`, output `td_gap_output.txt`. Control: the record's meeting points 1.0755831e15 (1L) and
1.0033e15 (2L) for the Σ content are reproduced to all digits (record: meeting_point_run/referee_mp/ref_meet).

| Scale | GeV | / Λ_b | source |
|---|---|---|---|
| m_R | 4.518e13 | 0.033 | [R] W1 |
| M_WR = 1.144 m_R | 5.17e13 | 0.038 | [R] DISPOSITIONS_BS (H_b) |
| PS couplings meet, Σ + one sextet, 2L / 1L | 1.157e15 / 1.235e15 | 0.84 / 0.90 | [C] |
| same, Σ only (record) | 1.003e15 / 1.076e15 | 0.73 / 0.78 | [C] = [R] |
| same, two sextets (126 + 10 complete) | 1.352e15 / 1.435e15 | 0.98 / 1.04 | [C] |
| Λ_b (H_b, adopted) | 1.375e15 | 1 | [R] |
| one-loop pole of λ_N (λ_N = 1 at Λ_b, n = 248-260, or weighted square N_w = 242) | 1.85-1.89e15 | 1.34-1.37 | [C]; record 2.0e15 for point A at 1.5e15 (QG-S) |
| M_* (proton decay, record) | 5.1-6.5e15 | 3.7-4.7 | [R] proton-decay audit |
| species scale, 386 states | 1.24e17 | 90 | [R] QG EFT statement |
| M̄_Pl | 2.435e18 | 1771 | |
| induced-gravity cutoff, ξ = 0, N_eff 224 / 92 | 5.0e18 / 7.8e18 | 3640 / 5680 | [C] |

- **Precision of the coincidence.** Meeting point to Λ_b: 0.84-0.90 with one sextet (0.17-0.11 e-fold below); 0.98-1.04
  with the SO(10)-complete content of BS2 (two sextets), where the scalars no longer split b_4 - b_L and the meeting
  point is pure PS gauge running from m_R; BS2's own Λ_b is an unrun estimate, 1.25-1.27e15 (DISPOSITIONS_BS item 6),
  giving 1.06-1.15. Pole to Λ_b: 1.34 at λ_N = 1, 3.7 at λ_N = 0.3, 1.10 at λ_N = 3.
- **Forced or chosen?** [A] Λ_b = M_WR × R(λ_N) with M_WR fixed by gauge data and exact parity, R(1) = 26.6 here
  (record: 27-29 with Σ, GL-S); the meeting point = m_R × exp(2π Δα⁻¹/Δb), fixed by gauge data and content. No
  relation ties R(λ_N) to Δα⁻¹/Δb; λ_N = 1 is a hard item (0.3-3). In the strong reading (λ_N → ∞ at Λ_b) the pole is
  Λ_b by construction. So the three coincide only through the choice λ_N ~ 1 and only to 0.47 e-fold, less than the
  pole's own scheme ambiguity (NP2: +0.75 to -1 e-fold). Already on the record as the no-preference premise; NP2 NO-GO
  for a test; Check SO: no second observable. Not re-offered.
- **The gauge sector above Λ_b** [C, by hand from the table's b]: one-loop 1/α_L = 37.5 - (8.67/2π) ln(μ/M_U),
  1/α_4 = 37.5 - (1/2π) ln(μ/M_U): about 26.9 and 36.3 at M̄_Pl. No Landau pole and no second meeting below M̄_Pl.

## 2. The readings (task 2)

### (a) Compact SO(10) above Λ_b — CLOSED

What the record's SO(10) closure excludes [R: creative_round_so10_2026-10-29, so10_sign_check_2026-10-29,
proton_decay_audit_2026-10-29, so10_transition_connection_2026-11-21 (DISPOSITIONS_STC)]:
1. an SO(10) gauge stage *below* the universality boundary: SO(10) gauge loops from universal data above ~1.6 M_X make
   the sextet lightest (anti-D5) through the X-vector threshold; nearer M_X the sign is scheme-dependent;
2. gauge unification at M_U < M_* = 5.1-6.5e15 (g_4 = g_L = g_R at M_U): excluded by p → e⁺π⁰;
3. the definite SO(10) phase / V₊ ⊕ iV₋ transition as the origin of a separate PS connection (DO NOT RE-OFFER, STC).

Does the compact-slice reading (Check CQ: the convergent tetrad slice has stabiliser SO(10)) escape?
- *Gauged* (SO(10) the gauge group above M_X ≈ meeting point): no. M_X = 1.16-1.43e15 for the one- and two-sextet
  contents (1.00-1.08e15 with Σ only), so τ_p is short by (M_*/M_X)⁴ = 160-1000 (up to ~1800 with Σ only) [E: record's M_* with its α_U ≈ 1/38; here 1/α_U = 37.3-37.8]. Independently,
  the benchmark's adopted Z_3 = exp(2πiX/3) (fermion-number fix, adopted 11 Nov) acts as X = +1 on (4,2,1) and -1 on
  (4̄,1,2); the SO(10) vectors (6,2,2) connect the two, carry X = ±2, and so do not commute with it [A; the record
  argued the same for gauged Spin(7,7) boosts]. And SO(10) breaking at M_X needs a 45/54/210 sector: new content (MB).
  Escape (1) is only formal: with Λ_b ≤ M_X there is no SO(10) stage below the boundary, but then B1 is set in the PS
  phase anyway.
- *Ungauged* (SO(10) a symmetry of the boundary potential, PS gauged throughout): on the 126 + 10 it fixes the Σ and
  sextet weights equal to the decuplets' (pS = λ_N: Check ST's tie, already counted; sextet: harmless by Test BS) and
  leaves four 126 quartics (54, 1050, 2772, 4125), the 10's weight and the 10-126 portals free (Check CQ §2, §4;
  fibre-group start; U(16) start; queued SO(10) four-term scan dropped) [R]. It does not supply B1, pF or the portals.
  The rotated-form variant is the parallel agent's (rotated_form_rf_2026-11-26); not duplicated here.
- Deciding computation: none needed for the gauged reading (arithmetic above). For the ungauged one, RF's result.

### (b) The scalar Landau pole as a physical scale — CLOSED

Scripts `td_norm_sector.py`, `td_runup.py`, `td_basin.py`, `td_linear2.py` (outputs `*_output.txt`). Engine: the
vacuum-selection audit's 37-invariant engine (128 content: Δ_R, Δ_L, Φ; gauge and Yukawa one loop), read-only.

1. **Linearisation at the norm-only point** [C]. The 37-coupling scalar flow at cN has eigenvalues 544 (×1), 288 (×4),
   24 (×32) (record: 544/288/24 on the 13-dim subspace). The relative deviation from the ray scales as
   λ^((e-272)/272): **rank-4 (32 directions) λ^-0.912, rank-2 (4 directions) λ^+0.059.** Of the four rank-2
   directions two are block-norm fractions (Δ_R vs Δ_L vs Φ weights) and two are Φ-internal bilinears times the norm,
   N·tr(Φ̃†Φ) + h.c. (PQ-charged, X-neutral) [C: multiplicity 4 against 2 block-norm fractions; A: the symmetric
   PS-commutant on the complex bidoublet's real 8 is 3-dimensional, on each triplet 1-dimensional]. (A per-vector
   "fraction outside the block-norm sector" printed in td_linear_output.txt is not reliable: numpy's eigenvectors are
   ill-conditioned on the degenerate spaces.)
   For 248 / 260 scalars the norm-sector exponents are -0.953 / -0.955 (rank-4) and +0.031 / +0.030 (rank-2) [C].
2. **Numerical check** (exact spectral projectors, scalar-only, λ_N 0.2 → 30) [C]: rank-4 relative component ×0.0101
   (predicted 0.0104) for σ = 1e-3 to 0.3; rank-2 ×1.34 (predicted 1.343). With gauge and Yukawa from m_R the rank-4
   relative part at λ_N = 30 tends to a start-independent gauge floor (≈ 0.011 in coefficient norm) and the rank-2
   part to ≈ 0.17 (different gauge anomalous dimensions of Δ and Φ drive the norm fractions).
3. **So the norm-only ray is a saddle running up as well as running down** (IRU: no stable ray running down). Running up
   it attracts the shapes (relatively) and repels the norm fractions and the PQ-charged Φ portals.
4. **Absolute shapes are not washed out** [C, R]. The rank-4 couplings themselves grow as λ^+0.088 (0.047 for 248:
   the record's GL-EB A1, "the pole does not wash out shape couplings in absolute terms"; GL-HS: absolute shapes of
   order 1e-2 or less at the pole). The D5 outcome depends on the absolute shape at Λ_b: B1T's tolerance obeys
   λ_N ε_min = 2.3-5.6e-3 from λ_N = 0.1 to 1e4 (exponent 0.077), and [H] this is the same exponent: shapes carried
   from Λ_b to M_WR keep their absolute size up to λ^0.088, so the relative tolerance falls as λ_N^-0.912 (B1T:
   -0.92). "Relative shape → 0 at the pole" holds for every trajectory near B1 and says nothing about the absolute
   size; B1 in the strong reading is the declaration that the asymptotic shape coefficients vanish, one condition per
   rank-4 direction — B1 restated (K3).
5. **Generic starts** [C, `td_runup`]: 16 random starts at m_R (λ_N 0.05, 0.2; relative shape 0.1, 0.5; with and without
   norm-fraction parts), run up with gauge and Yukawa: relative shape at λ_N = 10-30 is 0.01-0.24, local
   d ln r / d ln λ_N from -0.25 to +0.37. No approach to B1. (td_basin: random non-norm directions contain rank-2
   parts, which do not shrink; td_linear.py's eigen-space ratios of 1.000 were a Monte-Carlo-metric leakage artefact,
   superseded by td_linear2.py.)
6. **Norm sector at finite N** [C, td_norm_sector]: at leading order in 1/N, λ⁻¹(t) = λ₀⁻¹ - 8Dt, so any λ_ij reaches the
   pole along a rank-one matrix, a weighted perfect square (the form of B1 with per-multiplet weights): second/first
   eigenvalue 3e-2 → 1e-3-1e-4 between max λ = 0.1 and 10 in five random starts. The weights are those of the null
   vector, set by the start (w² ratios 0.19-3.7 in the starts), and drift slowly. There is no interior UV-attracting
   ray: 25 / 137 / 533 fixed rays (128 / 248 / 260 content), the UV-attractive ones unbounded; the bounded projective
   flow ends on boundary rays with one block's coupling vanishing relative to another. So the pole cannot fix pF, pS
   or the portals.
- Single deciding computation: none left; the linear statement is exact and the record already had its absolute half.

### (c) Induced gravity at M_* ~ 5-8e18 — OPEN-GENERIC, no count change

- Numbers [C]: M̄² = Λ² N_eff/(96π²); the content gives M̄/Λ = 0.31 (92), 0.47 (212), 0.49 (224), so M̄_Pl is
  induced at M_* = 2.0-3.2 M̄_Pl. The record's "0.9-2.6e6 species" is the species-scale count at Λ_b, not this
  (DISPOSITIONS_PL P3, P11); the induced-gravity count at Λ_b is 3.0e9, at 1e16 5.6e7.
- Against it: (i) at ξ = 1/6 N_eff = -36 (vectors outweigh fermions), so the spectral action's conformal coupling
  forbids it; it needs ξ < (1 - 36/N_0)/6 ≈ 0.14; (ii) the Λ² coefficient is regulator-dependent and the graviton loop
  is omitted, so M_*/M̄_Pl is a convention, not a prediction [L]; (iii) the content must be weakly coupled up to M_*:
  the norm coupling's pole stays above M_* only if λ_N(Λ_b) ≲ 0.036 (n = 260; 0.067 for n = 128) [C], outside the
  benchmark's 0.3-3 (and near the audit's λ_N ≥ 0.03 limit for D5 as the vacuum); (iv) a start at the pole at M_*
  would give Λ/M_WR at GL-C's asymptote (~130-200 B2), i.e. M_WR ~ 3e16 ≫ m_R [R].
- Between M_* and Λ_b this reading needs a weakly coupled, shape-blind scalar sector over 8.2 e-folds, while gauge loops
  generate shapes at ~1e-3 per e-fold (emergent-metric note's estimate; B1T face 2.9e-3) [E]: B1 would fail by the time
  the flow reaches Λ_b unless it is set again near Λ_b.
- R5: trades G_N (not a counted item) for a regulator-dependent cutoff; no declared item moves. The record's row 1
  ("Sakharov", CLOSED / MB) stands; this fills its missing species count.
- Deciding computation (cheap, not done): whether a λ_N ≈ 0.03-0.04 boundary can keep D5 first with M_WR in band
  (vacuum audit's grid has λ_N = 0.03); even a yes leaves the count unchanged.

### (d) A pre-Lorentzian era handing down PS-invariant data — CLOSED as pre-Planck; OPEN-GENERIC at ≈ Λ_b

- Record: signature transition never a limit; Euclidean-first CLOSED (time direction, EMJ, G13); STC DO NOT RE-OFFER;
  emergent-metric note: B1 not forbidden by the transition lemma (PS-invariant), OPEN-GENERIC, Test IRS proposed [R].
- What this scoping adds [C + A]: running down from a hand-over at coupling λ_e, rank-4 shapes grow relative to the
  norm as (λ_e/λ)^0.91 and gauge loops add ~1e-3 per e-fold; rank-2 deviations shrink only as λ^0.06. A hand-over in a
  strongly coupled era makes the precision demand worse, not better. The era must end within ~1 e-fold of Λ_b, at
  ~1e15-1e16, where G E² ~ 1e-8: it cannot be gravitational/pre-Planckian. This is the record's "the start must be set
  near 1e16 GeV, not at the Planck scale" (start-origin round; GL-C), now with the transport exponents.
- Test IRS would size the precision. Two amendments if it is run: use the full content (Σ, sextet), and draw the 4
  rank-2 directions and the 32 rank-4 directions separately: B1T's nearest face is the bidoublet's (a rank-2-heavy
  direction), and only rank-4 deviations are diluted by a strong-coupling hand-over.

### (e) Anything else — nothing open

- PS gauge couplings are not asymptotically free above m_R (b = -1, -8.67, -8.67 in the record's sign): no dimensional
  transmutation from M̄_Pl inside the model; a hidden AF sector would be new content (MB).
- Gauge unification at M̄_Pl does not occur (1/α ≈ 27 vs 36 there).
- Already closed or MB in the record: AS boundary conditions (Tests P, P′, Q; M-Σ MB), scalar O(N) UV fixed point
  (b1 scoping), gauge-Yukawa AS (creative round), compositeness of the scalars (composite-start scoping, today),
  Planck-suppressed operators (QG EFT statement: 1e-8), species saturation (deeper theories A8), large N_F.
- "A physical definition of the boundary that fixes the scheme constants" stays the one item NP2 lists as beyond the
  record; nothing here supplies it.

## 3. Synthesis (task 3)

**Plain language.** Coming down from the Planck mass, nothing in the model happens for three decades: the gauge forces
are weak and smooth, gravity fades as (E/M̄_Pl)², and if the model's ~250 scalars and 48 fermions were the whole
story with minimal coupling, their loops alone would make a Planck mass of the right size with a cutoff two to three
times above it. Then, at about 2e15 GeV, the scalar sector of the working model stops making sense as weakly coupled
fields: its overall quartic runs into a pole just above Λ_b. Just below that the gauge couplings meet. The vacuum,
the right-handed scale and the Higgs are all decided in the half-decade below. So "what the scale means", read top-down,
is the top of the scalar sector's perturbative life, and its value is inherited from below (the measured couplings and
exact parity fix m_R; λ_N fixes the ratio). The gap is not a desert that a Planck-scale principle could cross: every
declared number sits within ~1 e-fold of Λ_b, and the flow between Λ_b and M̄_Pl does not carry a Planck-scale
"fair start" down intact (rank-2 directions repelled, absolute shapes kept, gauge loops adding shape).

**Readings that survive** (neither lowers the count):
1. Λ_b is a UV-completion scale of the scalar sector (strong reading), with the completion unknown; the record's
   attempts at the completion are MB or closed.
2. A small-λ_N variant in which the content stays perturbative to M_* and induces M̄_Pl (ξ ≈ 0); incompatible with the
   benchmark's λ_N band as it stands.

**Next computations, judged by R5** (the count must fall): none on the record qualifies. The two worth doing, for
information only:
- Test IRS with the amendments in (d): gives the precision σ_50 an emergence at Λ_b would have to meet. Outcome that would
  matter: σ_50 ≳ 0.1 in the rank-4 directions *and* the rank-2 directions fixed by a symmetry, i.e. B1 reduced to
  "pF and the PQ portals", which ties to the existing hard items. Expected: σ_50 ~ 1e-2 (emergent note), no fall.
- The small-λ_N check in (c) (λ_N ≈ 0.03-0.04 at a re-set Λ_b, D5 order and M_WR band): decides whether reading 2
  exists at all. It cannot lower the count.

**What to stop doing.** Searching for a Planck-scale or pre-Planck origin of B1, B3 or the weights (the transport
argument and GL-C's asymptote place any origin within ~1 e-fold of Λ_b); re-offering the meeting-point/pole
coincidence (MP, MP-SC, NP2, SO); gauged SO(10) between Λ_b and M̄_Pl (proton decay, Z_3); "the pole makes B1
generic" (this note, GL-EB A1, GL-HS, B3 scoping's analogous statement for masses).

## 4. Predictions (BRIEF_TD) scored

| | Prediction | Outcome |
|---|---|---|
| P1 | N_eff 92; -36 at ξ = 1/6 (90 %) | held |
| P2 | meeting moves up with the sextet, ~1.2e15 / ~1.4e15, 2L ~7 % lower; within 10-20 % of Λ_b (70 %) | held: 1.23 / 1.43e15, 2L -6 %; 0.84-0.90 Λ_b |
| P3 | pole ~0.3 e-fold above; coincidence from λ_N ~ 1 (75 %) | held: 0.295-0.315 e-fold |
| P4 | rank-4 λ^-0.91, rank-2 grows weakly; weighted square attractive only at large N (65 %) | held; four rank-2 directions, not two (two are Φ-internal PQ-charged) |
| P5 | absolute shapes ~RG-invariant; B1T's scaling is this exponent; K3 (60 %) | held; the absolute half was already in the record (GL-EB A1); the B1T link is [H] |
| P6 | SO(10): CLOSED as a source of numbers (70 %) | held, with two kills for the gauged form (proton decay, Z_3) |
| P7 | (d) CLOSED / OPEN-GENERIC, IRS the only computation (80 %) | held |
| P8 | no reading lowers the count (85 %) | held |

## 5. Limits

- Unrefereed. The (b) engine is the 128-scalar content (no Σ, no sextet); for 248/260 only the norm sector was run
  (exponents -0.953/-0.955, +0.031/+0.030). The rank-2 count for 248/260 beyond the block norms (Σ-internal
  invariant bilinears) was not enumerated.
- Shape sizes in td_runup/td_basin use a Monte-Carlo sphere metric (6000 points); td_linear2 uses exact projectors;
  "relative" components are in coefficient-space norms, not the record's gradient-flow metric M.
- Proton-decay factor uses the record's M_* (soldered-SO(10) audit, same g_4 = g_L = g_R assumption), not a new rate;
  the Z_3 statement is an argument, not a computation.
- Induced gravity: cutoff regulator, graviton and ghost loop omitted, boosts not considered, Dirac/Weyl counting
  standard [L]; no claim beyond the coefficient.
- Meeting points at two loops are pure gauge (the record's Yukawa shift is 2e-8); thresholds at m_R as in W1's matching.
- Not done: Test IRS; the small-λ_N check; Λ_b/M_WR at saturation with Σ; anything the RF agent covers.
