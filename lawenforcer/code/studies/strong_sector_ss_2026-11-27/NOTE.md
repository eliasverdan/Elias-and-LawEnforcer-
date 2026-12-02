# Scoping SS: a strong sector between M̄_Pl and Λ_b (27 November 2026)

*Unrefereed scoping, single agent. Brief frozen before any computation: `BRIEF_SS.txt`. Scripts and outputs in
`working/` (py -3.11, one thread; each runs in seconds). Nothing in the record was edited; nothing committed.
Labels: [C] computed here, [R] record file (DISPOSITIONS take precedence), [A] short argument, [E] estimate,
[H] hypothesis, [L] literature from memory, not fetched. N = spectral_route_2026-09/notes.*

## 0. Short answer

- **The exponential hierarchy is cheap; the form is not.** An asymptotically free hypercolour SO(N_hc) with Weyl
  hyperquarks in (vector, 16) meets (S1) and (S2) exactly and (S5) partly: AF for N_hc ≥ 5; PS-, hypercolour- and
  Witten-anomaly free; K2-admissible (hyperquarks c = −1 fermions, hypergluons neutral bosons, every state c-even);
  its hypercolour-singlet Lorentz-scalar bilinears δ_ab ψ^a_i ψ^b_j are exactly Sym²(16) = 10 + 126; and with
  α_hc(M̄_Pl) equal to a PS coupling there, Λ_hc ≈ Λ_b comes out for N_hc ≈ 11-12 [C, `ss_c1`]. The adopted gauged
  ℤ₃ ⊂ U(1)_X is anomaly-free only for **N_hc ≡ 0 (mod 3)** [C, `ss_c4`].
- **It fails (S3) structurally, by a sign** [C + A, `ss_c3`]. Fermion-bilinear compositeness induces
  V = u (tr SS†)² + v tr(SS†)² with u = 0 at leading order and **v > 0** (convexity of the fermion determinant).
  On the unit sphere u(tr SS†)² is constant, so direction selection is set by v alone, and tr(SS†)² is *minimal at
  maximal rank and maximal on the rank-one orbit that contains D5*. The one-loop scalar flow on Sym²(16) is
  16π² β_u = 2240u² + 544uv + 24v², 16π² β_v = 96uv + 296v²: **v = 0 is an invariant plane, so the sign of v never
  changes**, and running down from a compositeness start the maximal-rank direction goes flat first, within
  0.01-1.3 e-folds, while the rank-one quartic is still O(1). The record's U16 test puts D5 first only for single-trace
  coefficients ≲ 0.07 λ (S8_R, colour broken, beyond) [R]; a composite start sits at v/u → ∞. The "double trace
  dominates" question is moot: the double trace is invisible to direction selection on the sphere.
- **The confining phase breaks G_SM** [A + C]. With N_f = 16 Weyl vectors the two-loop/ladder estimate puts
  N_hc ≥ 6 in the chirally broken phase (N_hc = 5 is weakly conformal, no scale) [C]. The condensate is a full-rank
  symmetric matrix on the 16, and Sym²(16) has exactly one G_SM-invariant direction (ν^c ν^c, rank one) [C], so
  every such vacuum breaks G_SM at Λ_hc (Lemma A of DISPOSITIONS_CB in another dress).
- **B3 and the doublet** [E, `ss_c4`]. Even tuned near-critical (NJL/top-colour form), PS gauge exchange splits the
  channel strengths: relative to Δ (the least attractive, repulsive under PS) the Φ channel is +6.4 %, the sextet
  +5.1 %, Σ +1.3 % of the critical strength. Tuning Δ light leaves Φ and the sextet supercritical by ~1000× the
  record's B3 tolerance: four tunings instead of the record's three conditions. So Φ "departs" — in the wrong
  direction (it condenses first), not by a weight of 0.3.
- **Grades:** (a1) SO(N_hc) × 16: CLOSED as a source of (S3) and of a G_SM-preserving start; MODEL-BUILDING at best
  as a hierarchy generator, net ≥ +2. (a2) Sp: CLOSED (Λ²(16), no D5). (a3) SU with (N,16)+(N̄,16): CLOSED (same
  sign and phase arguments, plus 120 extra). (a1′) SO(N)_A × SO(N)_B (the doublet not composite): CLOSED by the same
  sign. (a4) scalar hyperquarks: MODEL-BUILDING (B1/B3 relocated to the constituents; K2 status of a confined
  continuous group "not asked"). (b) vector-like large N: CLOSED. (c) chiral/tumbling/s-confinement: CLOSED.
  (d) Krein: CLOSED. (e) a PS-neutral pure Yang–Mills hierarchy generator: CLOSED (dimension-6 portal, concavity).
- **R5:** no class lowers the count. Best candidate (a1) trades Λ_b for g_hc(M̄_Pl) (a swap), removes λ_N, but adds
  the group, N_hc, 16 N_hc hyperquarks, an ETC link for the Yukawas (W5, airtight [R]) and per-channel tunings, and
  it gives the wrong vacuum.

## 1. What the record already had (read first; not re-offered)

- 16-type constituents with ordinary Yukawas give the U(16) single trace (spectral shape) [R: b1_origin
  SCOPING_REPORT l.303-304]; one constituent species → Sym²(16), sextets tied to decuplets by Fermi statistics
  [R: boundary_sector REPORT l.340-347]; large-N meson potential single-trace-led [R: composite_start NOTE l.18].
- Hypercolour with a PS-neutral or R_φ*-type *partner* (norm-only route) needs 1488-2852 Weyl fermions for AF
  [R: DISPOSITIONS_BS M2]. **This does not apply to (a1)**: when the constituents are the 16 itself, AF costs
  16 N_hc Weyl fermions (80-192 for N_hc = 5-12) [C]. That is the one new opening this scoping tested; it closes on
  the form, not on the count of fields.
- Composite scalar mass = binding scale, B3 tuned ~1e-4; Goldstone quartic short by 60-330 [R: BS REPORT s.4.2;
  DISPOSITIONS_BS S4 (tolerance 5.0-6.9e-5 Λ_b²)].
- Hypercolour box for the PS → SM breaking FAILS; W5 airtight (hypercolour-singlet families get no Majorana coupling
  without an ETC link); DO NOT RE-OFFER hypercolour with hypercolour-singlet families as the source of the Majorana
  order parameter [R: DISPOSITIONS_CB].
- U16 test: D5 first for −0.5 ≤ r ≤ ~0.07 at λ = 1, Λ_b = 1e16 (r ≤ ~0.02 inside the engine at 2e15); S8_R
  (Δ_R ∝ 1₈, colour → SO(4)) or a nearby point first beyond; for r < 0 M_WR = 10-150 m_R [R: REPORT_U16 + referee].
- RF: U(8,8) keeps only (Tr X)²; Tr X² unbounded on the real fibre [R: DISPOSITIONS_RF_TD].

## 2. Class (a): hypercolour with 16-type constituents

### 2.1 Content and anomalies [A, C]
| | Hypercolour, hyperquarks | Singlet Lorentz-scalar bilinear | PS content | Verdict on (S2) |
|---|---|---|---|---|
| a1 | SO(N_hc), ψ ∈ (vec, 16) | δ_ab ψ^a_i ψ^b_j, flavour-symmetric | Sym²(16) = (10,3,1)+(10̄,1,3)+2(6,1,1)+(1,2,2)+(15,2,2) = 10 + 126 | exact |
| a2 | Sp(2N_hc), ψ ∈ (fund, 16) | Ω_ab ψψ, flavour-antisymmetric | Λ²(16) = (6,3,1)+(6,1,3)+(10,1,1)+(10̄,1,1)+(1,2,2)+(15,2,2) | no (10,1,3), no D5 (ν^cν^c is symmetric): CLOSED |
| a3 | SU(N_hc), ψ ∈ (N,16), χ ∈ (N̄,16) | ψχ | 16 ⊗ 16 = 136 + 120 | extra 120 (and χ ∈ 16̄ would give 1 + 255, no Δ) |

For (a1): SO(N) vectors are real (no cubic anomaly); hyperquarks are N_hc complete 16s (PS-anomaly free); 4N_hc
SU(2)_L doublets (no Witten anomaly); π₄(SO(N)) = 0 for N ≥ 6 and the SO(5) case involves spinors, not vectors [L].
ℤ₃ = exp(2πiX/3) (X = +1 on (4,2,1), −1 on (4̄,1,2), as for the families, so the composites carry the record's
charges S_LL: +2, S_RR: −2, S_LR: 0): ℤ₃–SU(2)_L² and ℤ₃–SU(2)_R² anomalies are 4N_hc mod 3 → **N_hc ∈ 3ℤ**;
ℤ₃–SU(4)², ℤ₃–SO(N_hc)², ℤ₃–grav, ℤ₃³ vanish [C, `ss_c4_channels_output.txt`]. Strict K2: hyperquarks are c = −1
fermions (K2f), hypergluons PS-neutral bosons; mesons ψψ and baryons ε ψ^N have (−1)^{2s} c = +1 [A]. No gauge-neutral
fermion. J1: SO(N_hc) AF; PS has no pole below M̄_Pl for N_hc ≤ 12 (1/α_L(M̄_Pl) ≥ 22) [C].

### 2.2 The hierarchy (S1) [C, `ss_c1_running_output.txt`]
b0 = (11/3)(N−2) − 32/3, T(vec) = 1 (= standard SU(2), SU(4), SO(10) normalisation); ln(M̄_Pl/Λ_b) = 7.48.

| N_hc | b0 | phase (2-loop BZ + ladder αC_F vs π/3) | ℤ₃ | 1/α_hc(M̄_Pl) for Λ_hc = Λ_b, 1-loop / 2-loop | 1/α_4, 1/α_L at M̄_Pl (hyperquarks above Λ_hc) | Λ_hc if α_hc(M̄_Pl) = α_L / α_4 |
|---|---|---|---|---|---|---|
| 5 | 0.33 | conformal, α* = 0.034 (no scale) | ✗ | — | 42.3, 33.5 | — |
| 6 | 4.0 | χSB, marginal (1.12 vs 1.05) | ✓ | 4.8 / 3.2 | 40.7, 31.9 | 4e6, — GeV |
| 9 | 15.0 | χSB | ✓ | 17.9 / 19.6-22.2 | 35.9, 27.2 | 1.2e14, 1.3e12 |
| 11 | 22.3 | χSB | ✗ | 26.6 / 30-33 | — | 2.2e15, 3.2e14 |
| 12 | 26.0 | χSB | ✓ | 31.0 / 35.6-38.5 | 31.2, 22.4 | 5.5e15, **1.3e15** |
| 15 | 37.0 | χSB | ✓ | 44.0 / 51-55 | 26.4, 17.7 | 3.0e16, 1.5e16 |

- So (S1) holds with natural numbers: Λ_hc ~ 1e15 needs 1/α_hc(M̄_Pl) ≈ 18-38 for N_hc = 9-12, the same size as the
  PS couplings there (22-36). With α_hc = α_4 at M̄_Pl, N_hc = 12 (ℤ₃-allowed) gives Λ_hc = 1.3e15 at one loop.
- It is not a prediction: a 10 % change of α_hc(M̄_Pl) moves Λ_hc by 0.75 e-fold for every N_hc; two loops move the
  required 1/α by 10-25 %; neighbouring N_hc move Λ_hc by a factor 2-10; α_4 ≠ α_L at M̄_Pl, so "equal to a PS
  coupling" is a choice of one of two. Λ_b → g_hc(M̄_Pl) is a swap (R5: 0), with N_hc a new discrete item.
- PS running: the hyperquarks sit above Λ_hc ≈ Λ_b > meeting point (1.16-1.43e15), replacing the elementary scalars;
  the meeting point and the window below Λ_b are unchanged. Above, b4 = −32/3 + 4N_hc/3, bL = −10/3 + 4N_hc/3.

### 2.3 The phase: chiral symmetry breaking breaks G_SM [C + A]
- N_f = 16 Weyl vectors: N_hc = 5 is inside the conformal window at weak coupling (no confinement, no scale, no
  particles); N_hc ≥ 6 is chirally broken by the ladder criterion (N_hc = 6 marginal) [C; the criterion is an estimate
  [L]]. Every ℤ₃-allowed N_hc (6, 9, 12, …) is in or at the broken phase.
- Expected pattern SU(16) → SO(16) [L: real-representation pattern], condensate ⟨ψ_i ψ_j⟩ ∝ Λ_hc³ U_ij with U
  symmetric unitary (full rank); PS gauge loops only orient U.
- The G_SM content of Sym²(16) has one singlet, ν^c ν^c (rank one) [C]; no PS singlet at all. **So no full-rank
  condensate preserves G_SM**: the W and Z get masses ~ g f, f ~ √N_hc Λ_hc/4π ~ 1e14 GeV. Dead, independently of
  the potential. (The MAC ordering inside the vacuum manifold agrees with DISPOSITIONS_CB R3 / cf_leads: bidoublet or
  sextet orientations, never Δ_R.)
- Confinement *without* χSB would need massless composite fermions matching SU(16)³ = N_hc (and the U(1)_X–SU(2)²
  anomaly 2N_hc in the range M_WR < μ < Λ_hc) [A]: extra light PS-charged fermions that the benchmark does not have.

### 2.4 The potential (S3): the sign of the single trace [C, `ss_c3_u16flow_output.txt`]
1. **Boundary condition.** Hyperquark loop with Majorana-type mass M = S (one coupling, U(16) flavour-blind):
   −N_hc Tr log(k² + SS†) → the quartic is +N_hc c_Λ tr(SS†)² (Σ m⁴ = tr(SS†)², checked) with c_Λ > 0 (log term
   of a fermion determinant; B1S C4 "right sign"). The kinetic and mass terms are tr ∂S∂S†, tr SS†: every PS block
   at weight 1, i.e. pF = pS = λ_N (benchmark pF 0.2-0.42 [R: RF §3]). The double trace (tr SS†)² needs two
   hyperquark loops joined by hypergluons: O(1/N_hc), sign not fixed.
2. **Selection on the sphere** [A, exact]. For V = u N² + v T₂ with N = tr SS† = Σh, T₂ = Σh² (h the eigenvalues of
   SS†), u N² is constant on N = 1; T₂/N² ∈ [1/16, 1], minimal (1/16) at maximal rank (S symmetric unitary: Φ_diag,
   identity-type, S8-type) and maximal (1) on the rank-one orbit, which contains D5. **A positive single trace makes
   the D5 orbit the tree maximum.**
3. **Flow** [C]. One loop, scalar loops only, from 16π² dV/dt = ½ Tr[(V'')²] on the 272 real coordinates (control:
   O(272) gives 8(n+8) = 2240 exactly): 16π² β_u = 2240u² + 544uv + 24v², 16π² β_v = 96uv + 296v² (fits exact to
   1e-15). β_v has no u² term: v = 0 is invariant, sign(v) is preserved. Fixed rays: only r = v/u = 0 (norm-only);
   the pure single trace is not a fixed ray (it generates u < 0 running down).
4. **First flat direction from a composite start** [C]: v₀ = 3, 10, 100 and u₀/v₀ = 0, 0.1, 0.25 → maximal rank goes
   flat after 0.30-1.30, 0.09-0.39, 0.01-0.04 e-folds, with the rank-one quartic still +0.34 to +35. The U16 test's
   gauge-loop selection rescues D5 only for single-trace coefficients ≲ 0.07 λ [R]; here the single trace is the
   whole quartic. Gauge loops act at ~1e-3 per e-fold [R: TD (d)] against an O(v) tree splitting.
5. Conclusion: **any flavour-blind binding of 16-type fermion constituents anti-selects D5** and breaks colour or
   SU(2)_L at ~Λ_hc. The two kills are one lemma seen twice: the maximal-rank flat direction is a symmetric unitary
   S, and by 2.3 no full-rank symmetric S is G_SM-invariant, so whichever PS orbit inside it the gauge loops pick,
   G_SM is broken (PS corrections to the loop are O(α_PS) ~ few %, against the 15/16 of v they would need). This is the record's "single trace generic" (composite_start) made quantitative: it is not a
   matter of the size of the double trace but of the sign of the single trace, fixed by Fermi statistics.

### 2.5 B3 and the channel splitting [E, `ss_c4_channels_output.txt`]
One-PS-boson exchange on top of hypercolour at criticality (α ΔC ≈ 2π/3), α_PS = 1/37.5: δ(Δ_R) = −0.016
(repulsive: −¾ g4², −½ g_R²), δ(Σ) = −0.003, δ(sextet) = +0.035, δ(Φ) = +0.048 (15/4 g4², the SU(4)-singlet pair).
Relative to Δ tuned critical: Φ +0.064, sextet +0.051, Σ +0.013 → m² ~ −(5-6 %) Λ² against the tolerance
5.0-6.9e-5 Λ_b²: ~1000× [E; NJL relation m² ∝ (G_c/G − 1)Λ² with an O(1) factor]. Four separate tunings (Δ, Φ, Σ,
sextet), and the untuned outcome is Φ or the sextet condensing at Λ_hc. Separately the Yukawas f ≈ 0.4, y ≈ 0.53 of
the composite S to the hypercolour-singlet families need an ETC four-fermion link at ~Λ_hc (W5 [R]); the natural
form is SO(N_hc + 3) ⊃ SO(N_hc) × SO(3)_family with (vec, 16) holding hyperquarks and families together [H], an ETC
breaking sector the record does not have (CB "extended-hypercolour models (large)", OPEN thin).

### 2.6 Variants
- **(a1′) SO(N)_A × SO(N)_B**, (4,2,1) in (vec,1), (4̄,1,2) in (1,vec), parity A ↔ B. Composites: Sym²(4,2,1) and
  Sym²(4̄,1,2) only; ψ_Lψ_R is not a singlet, so **Φ and Σ are not composite** — the doublet departs structurally
  (task 3's wish). But each block's U(8) single trace is again positive: on Sym²(8) the maximal-rank point is exactly
  S8_R (Δ_R ∝ 1₈), the U16 competitor; D5 is the maximum of tr(S_RS_R†)². CLOSED by 2.4; Φ elementary keeps B1/B3
  for Φ and the portals declared; and with Φ elementary it is no longer "the scalars from one sector".
- **(a4) scalar hyperquarks** φ ∈ (vec,16): bosons with c = −1 are inadmissible as states; confined in a continuous
  group their status is "not asked" [R: SPEC K2′ 12 Nov]. Their induced single trace is negative (bosonic log has the
  opposite sign: rank one favoured), but the induced double trace is concave too (B1S §3.0), so the potential needs the
  constituents' own quartics and masses: B1, B3 relocated one level down, with O(N_hc·16) shape terms. MODEL-BUILDING,
  net ≥ +1.
- **Hypercolour condensate as the PS breaking itself** (technicolour reading): DO NOT RE-OFFER per DISPOSITIONS_CB;
  here also excluded by 2.3 (full rank) and by MAC (Δ_R channel PS-repulsive).

## 3. Class (b): vector-like large N — CLOSED
- Pure scalar O(N)/U(N) vector models are not AF in d = 4 (trivial; no UV fixed point) [R: B1S §3.3]. Gross–Neveu /
  NJL: the four-fermion coupling has dimension −2 in d = 4; the large-N UV fixed point of 2 < d < 4 becomes the
  Gross–Neveu–Yukawa theory at d = 4, which is IR-free (Landau pole) [L]. No AF vector model in d = 4.
- An elementary vector whose singlet is S: S = φ·φ is a *singlet* bilinear; its large-N effective action is
  N × (flavour single trace) from one loop over the vector index, so again tr F(SS†); norm-only on the 136 needs the
  136 itself as the elementary O(272) vector = B1 restated [R: composite_start (d)]. A heavy flavour-singlet auxiliary
  field coupled to tr SS† gives −(tr SS†)² (concavity theorem, wrong sign) [R: B1S §3.0].

## 4. Class (c): chiral gauge theories, tumbling, s-confinement — CLOSED
- s-confinement with exact low-energy mesons in Sym² of the flavour (e.g. supersymmetric SO(N) with vectors) needs
  N = 1 supersymmetry: excluded by strict K2 (every superpartner inadmissible) [R: SPEC K2 consequences]. Its
  low-energy potential would anyway be a superpotential in det-type invariants plus an uncalculable Kähler term, not
  a featureless quartic [L].
- Non-supersymmetric chiral theories (Bars–Yankielowicz, Georgi–Glashow types) that may confine without χSB do so
  with massless composite **fermions** matching anomalies [L]; massless composite scalars arise only as Goldstone
  bosons, whose quartic is derivative/short by 60-330 [R: BS §4.2]. Tumbling (MAC) condensates: as 2.3 and CB.
- No linear symmetry forbids a Hermitian scalar mass [R: B3S A5], so no non-SUSY composite Sym²(16) scalar is light
  without tuning.

## 5. Class (d): the Krein angle — CLOSED [C + A, `ss_c5_krein_output.txt`]
- Euclidean hyperquarks with an indefinite kinetic metric h (signature (8,8)) and Majorana-type mass S: the
  redefinition ψ̄ → ψ̄h (ψ, ψ̄ independent; constant Jacobian) gives det(k² + X) with X = S h S† h. Toy check at fixed
  momentum on the full 128 × 128 Grassmann form (16 flavours, two-component spinors): det A = det(k² + S h S̄ h)² to
  1e-14 for h = diag(1₈, −1₈) (and S S̄ alone fails by e^8-e^25); on random S, Tr X² takes both signs (49 % negative,
  also on Tr X ≈ 0), as RF found. The one-loop
  potential is Tr F(X): a **single** trace in X, whose quartic is Tr X², the U(8,8) single trace that RF shows is
  unbounded on the real fibre [R]. On the compact slice X → SS† and it is the U(16) single trace of 2.4. The metric
  cannot cancel the single trace: the sign of a fermion loop comes from statistics, not from the norm.
- Wrong-statistics (commuting-spinor) constituents for the Krein-negative half would turn Tr into a supertrace; still
  a single (super)trace (U(8|8) has two quartic invariants on Sym², (Str X)² and Str X²), and such fields are ghosts
  and c = −1 bosons (K2). Not pursued further.
- The double trace needs two loops linked by a flavour-singlet exchange (1/N_hc, sign unfixed). No mechanism makes it
  the leading term, and by 2.4(2) it would not select directions anyway.

## 6. Class (e), added: a PS-neutral hierarchy generator — CLOSED
- A pure hidden Yang–Mills (bosons only, so strict K2 allows it) is AF and natural at M̄_Pl and confines at any
  chosen scale; but it couples to the scalars only through dimension-6 operators (tr SS† tr F_h²/M̄_Pl², effects
  ~(Λ/M̄_Pl)² ~ 3e-7), and any sector coupled through the norm induces the norm-squared with the wrong sign
  [R: B1S §3.0]. It can mark a scale; it cannot set B1, B3 or λ_N.

## 7. The doublet (task 3)
- In (a1), Φ and Σ come from the LR channel (4,2,1) ⊗ (4̄,1,2), the Δ's and sextets from LL/RR. Flavour-blind
  hypercolour treats them alike (pF = 1, U(16)); PS exchange distinguishes them by a few per cent, and in the
  direction that makes Φ (and the sextet) *more* bound (2.5): Φ departs by condensing first, not by having weight 0.3.
- The 10 vs 126 split plays no role: U(16) does not see it; only Spin(6,4)-only structures (RF) would, and a
  hypercolour sector has U(16), not Spin(6,4), as its flavour symmetry.
- (a1′) makes Φ non-composite (a structural reason for the doublet to differ), but fails 2.4 in each block.

## 8. Grades and R5

| Class | Grade | Kill / reason | R5 (removes / adds) |
|---|---|---|---|
| (a1) SO(N_hc), (vec,16) | CLOSED for S3 and for a G_SM-preserving start; MODEL-BUILDING as a hierarchy generator only | sign of the single trace (2.4) [C+A]; χSB full rank breaks G_SM (2.3) [C+A]; four tunings (2.5) [E]; Yukawas need ETC [R] | removes λ_N; Λ_b → g_hc(M̄_Pl) (swap) / adds SO(N_hc), N_hc, 16N_hc hyperquarks, ETC link, tunings: net ≥ +2 |
| (a1′) SO(N)_A × SO(N)_B | CLOSED | same sign per block; Φ elementary | net ≥ +2 |
| (a2) Sp(2N_hc) | CLOSED | Λ²(16): no (10,1,3), no D5 [A] | — |
| (a3) SU(N_hc), (N,16)+(N̄,16) | CLOSED | +120; same sign and phase arguments | — |
| (a4) scalar hyperquarks | MODEL-BUILDING | B1/B3 relocated to constituents; K2 "not asked" | net ≥ +1 |
| (b) vector-like large N | CLOSED | no AF vector model in d = 4; single trace; concavity [R+L] | — |
| (c) chiral / tumbling / s-confinement | CLOSED | SUSY vs strict K2; composite fermions not scalars; Goldstone quartic [R+L] | — |
| (d) Krein | CLOSED | loop = Tr F(S h S† h): single trace, the unbounded one [C toy + A] | — |
| (e) hidden PS-neutral YM | CLOSED | dimension-6 portal, concavity [R] | — |

## 9. Synthesis (task 4)

**Plain language.** Getting from the Planck mass down to ~1e15 GeV with a new force is easy: a hypercolour SO(N)
with about a dozen colours, whose "quarks" are copies of one family, starts with a coupling like the Pati–Salam ones
at the Planck mass and becomes strong near 1e15 GeV, and its two-quark bound states are exactly the model's scalars.
But the bound states come with the wrong potential. A fermion loop always adds a positive single trace, and a
positive single trace prefers the scalar matrix to be as "spread out" as possible (maximal rank), which breaks colour
or the electroweak group at 1e15 GeV; the direction the model needs (one right-handed neutrino pair, rank one) is the
worst direction for it. The loop corrections of the scalars cannot change the sign, and the gauge forces are far too
weak to overturn it. Independently, a confining sector of this kind breaks its own flavour symmetry with a condensate
that cannot respect the Standard-Model group. So the exponential hierarchy can be supplied, but not by a sector whose
bound states are the model's scalars.

**Best candidate:** none open. If one is named, SO(N_hc) with N_hc ∈ {9, 12} (ℤ₃-allowed, Λ_hc ≈ 1e15 for
α_hc(M̄_Pl) ≈ α_PS(M̄_Pl)) as a pure hierarchy generator, with the scalars *not* its mesons — and then it does nothing
for B1/B3 (portals are the concavity theorem's or Planck-suppressed). The decisive computation for (a1) as a source
of the start has been done here (sign + flow + U16's r window): no further computation is needed to close it.
**Honest prior** that any strong sector of the brief's type delivers (S3) while preserving G_SM: < 3 %.

**What would have to change** for a strong sector to work: binding that is not flavour-blind in the U(16) sense *and*
gives a non-positive single trace on Sym²(16) — i.e. bosonic constituents (a4: relocates B1/B3) or a negative-norm/
wrong-statistics sector (ghosts, K2). Neither lowers the count.

## 10. Predictions (BRIEF_SS) scored
| | Prediction | Outcome |
|---|---|---|
| P1 | AF N_hc ≥ 4, 1/α ~ 10-40 at M̄_Pl (85 %) | held with correction: AF from N_hc ≥ 5 (my hand b0 was wrong; script right); 1/α 18-38 for N_hc 9-12 |
| P2 | Sp no D5; SU extra content (90 %) | held |
| P3 | one G_SM singlet; full-rank condensate breaks G_SM (90 %) | held |
| P4 | r ≫ 0.07 at λ ~ 1, S8_R first (75 %) | held in substance, sharper than predicted: sign(v) RG-invariant, maximal rank first within ≤ 1.3 e-fold; the "r at λ ~ 1" framing was wrong (u turns negative; r is not the right variable, v is) |
| P5 | Φ most attractive, Δ least; extra tunings (70 %) | held: +6.4 % vs Δ, ~1000× tolerance |
| P6 | (b) CLOSED (90 %) | held |
| P7 | (c) CLOSED (85 %) | held |
| P8 | (d) CLOSED (85 %) | held |
| P9 | ℤ₃ congruence on N_hc (60 %) | held: N_hc ≡ 0 mod 3 |
| P10 | no class lowers the count (85 %) | held |

## 11. Limits / not done
- Unrefereed. Conformal-window edge by two-loop BZ + ladder only [L-level estimate]; the χSB pattern SU(16) → SO(16)
  is the standard expectation for real representations, not computed.
- The flow (2.4) is scalar-only one loop; gauge and Yukawa terms omitted (they are ~1e-3 per e-fold against an O(1)
  tree splitting). The compositeness boundary is the leading bubble result; 1/N_hc double-trace terms are irrelevant
  to direction selection on the sphere (exact) but shift the scale.
- Channel splitting (2.5) by one-gauge-boson exchange at frozen α_PS = 1/37.5 and the MAC criticality 2π/3; the NJL
  O(1) factor not computed.
- Krein (d): the determinant identity is checked at fixed momentum (no loop integral, no regulator); the statement
  "the loop is a single trace" follows from it exactly, the sign/size of the 1/N_hc double trace is not computed.
- Not fetched: any literature (Peskin vacuum alignment, Bars–Yankielowicz, conformal-window papers). Not checked:
  SO(5) global anomalies beyond the vector statement; baryon spectrum; the ETC SO(N_hc + 3) idea beyond one line.
