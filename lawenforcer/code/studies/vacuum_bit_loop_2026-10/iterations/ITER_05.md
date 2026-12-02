# Iteration 5 (17 October 2026)

*Exploratory. S5-b's decisive computation was pre-registered (`working/S5b_FROZEN.txt`) before it was run.*
- *The author's brief: "S5-b first (does the bundle supply a (15,1,3) at the currents' strength, and fix the sign of
  η_eff?), then S5-a′ if S5-b finds a source."*
- *Record check: `working/H_record_check_iter05.txt`.*
- *Script: `working/s5b_sources.py`.*
  - *Run 2 passes 20/20.*
  - *Run 1 passed 15/16 (log `s5b_sources_run1_output_marginal_point.txt`). Its one failure: the window test counted
    the exact edge s = 1/2 as a zero-width window, because in floating point ρw came out just below 1.*
  - *The test was made strict. That brings the code into line with the frozen definition. The exact diff is logged in
    the frozen file, and nothing else in the protocol changed.*
  - *Checks B4–B6 of run 2 test closed forms read off run 1. They are post hoc and play no part in the decision rule.*
- *An independent referee recomputed every number by other methods (`working/referee_iter05.txt`, with scripts in
  `working/referee_iter05_checks/`). It found 2 MUST-FIX, 6 SHOULD-FIX and 10 MINOR items, all accepted (§9).*
  - *It proved the windows exactly (§4).*
  - *It showed by LP certificates that the KK closure at γ = 0 holds for general couplings, not only for the ones the
    draft's argument covered.*
- *Tags: [R] record, [C] computed here, [C, ref] computed by the referee, [A] short algebra, [I] inference.*
- *Paths are relative to the loop folder.*

## 0. Result

- **S5-b finds no source, so S5-a′ is not run** (the brief's condition). There is no OPEN-SPECIFIC. The three cards
  give one REFORMULATION and two CLOSED-NEW.
- **Where the (15,1,3) lives** [A; C; R].
  - It sits in the fibre's 4-forms, Λ⁴V = 210, as Λ²V₆ ⊗ Λ²₊V₄: the product of the two current algebras.
  - Equivalently, it sits in the even Clifford algebra End(16) = 1 + 45 + 210.
  - The record has no (15,1,3) field. Its one computed (15,1,3) exchange, on the X arena, anti-aligns.
- **I5-01a, one coupling per Clifford grade: REFORMULATION.**
  - η_eff = c₄₅ − c₂₁₀ [C]. D5 is selected if and only if the fibre algebra's currents couple more strongly than the
    210.
  - The ratio is free. The (6,4) signature contributes no sign, the record's finite algebra is not this organisation,
    and nothing in the record ties the couplings.
  - The bit becomes the sign of a coupling difference, consistent with the record's own free sign near U(8)
    (PP l.186).
- **I5-01b, the uniform (u(16)) point: CLOSED-NEW.** Without the singlet η_eff = 0, so D5 is degenerate with every
  rank-one point. With it there is no window at all.
- **The windows are proved exactly** [A; C, ref]. For heavy fields coupled to the pieces of HH†, D5 is the strict
  global minimum at fixed norm if and only if three linear conditions hold: against E, the S-invertible decuplet and
  the rank-two colour T. Boundedness adds a fourth.
  - Free currents: D5 for 2/3 < c₁₃/c_curr < 1. Clifford-graded: D5 for 1/2 < c₂₁₀/c₄₅ < 1.
  - With the opposite tilt the minimum is the entangled point E, for every ratio above 1.
  - No such coupling gives a D5 window wider than 1/7.
  - All three currents are indispensable at γ = 0: c₁ > 4b/5, c₃ > 2b/3 and c₁₃ > 2b/3.
- **I5-02, KK on N: CLOSED-NEW at γ = 0.**
  - The record's KK content has a (15,1,3) + (15,3,1) pair and a C4 (15,1,1), but no scalar (1,1,3) (MMS l.51).
  - Without a (1,1,3) no γ = 0 window exists for any couplings [C, ref, LP certificates]. In part of the coupling
    space the content selects E instead.
  - Its one-leg-each modes are ghosts in N's natural class.
- **Next.** The su(8)-current line gives nothing at the structures examined. Those are the fibre's forms, its Clifford
  module, the Cartan datum and the record's KK content; the finite triple has none of the three fields.
  - The H8 K-type towers were not examined as a tie source.
  - O14 (CSDR) stays open as model-building, now sharpened.
  - S5-a′ would build a declared model.

## 1. The question

- **The seed** (ITER_04 §6). Does the bundle supply a (15,1,3) that couples as strongly as the fibre-algebra currents,
  and a reason for the sign of η_eff? Kill condition: "no natural source, or the sign of η_eff stays free".
- **Why it matters** (ITER_04 §3). Three heavy bosons coupled to the su(8)-adjoint parts of G = HH† give a tree-level
  window at γ = 0:
  - the (15,1,1) and (1,1,3), which carry the representations of the fibre-algebra currents (TJ J.3, EXTENSION, with
    free couplings);
  - a (15,1,3), which sits in the 210.

  With couplings c₁, c₃ and c₁₃ on |G_(15,1)|², |G_(1,3)|² and |G_(15,3)|², the rank-one orbit splits by the sign of
  η_eff = c₁ + c₃/2 − (3/2)c₁₃. D5 is selected for η_eff > 0, and the maximally entangled point E for η_eff < 0.
  - A bundle source that fixed the couplings, with η_eff > 0 inside a window, would supply the bit.
  - "Coupled to the pieces of HH†" (su(8)-aligned) is the ITER_04 setting. A heavy field could also couple to other
    PS-invariant bilinears of H: §4 treats both.
- **The frozen decision rule** (`working/S5b_FROZEN.txt`).
  - PASS iff some structure ties c₁₃ to the currents' couplings with no free ratio, the tie gives η_eff > 0, and the
    tied couplings admit a window at γ = 0.
  - FAIL modes:
    - (a) no tie, so the sign of η_eff is a free coupling choice: C3, REFORMULATION;
    - (b) a tie at the uniform point, η_eff = 0: C2″ "equivalent", CLOSED-NEW;
    - (c) a tie with η_eff < 0: C2″ "selects against";
    - (d) a tie outside every window: the magnitude fails.
  - If S5-b fails, S5-a′ is not run.

## 2. Record check

*From `working/H_record_check_iter05.txt` (about 55 record files read; quotes and line numbers there). The referee
checked every quote used here at its source.*

- **No (15,1,3) field anywhere** [R, H §1]. The record's (15,1,3)s are of four kinds:
  - an X-arena exchange channel that anti-aligns: "(15,1,3) against, not in menu" (S5 l.115);
  - a pp channel of the 13 declared H quartics (RA sec9 l.315-319);
  - a menu absence: "no (15,1,1), no (1,1,3)/(1,3,1) real triplets, no (15,1,3)" (DIPL l.160-161);
  - a K-type of SO₀(6,4) (H8).

  RS prop:spinps-fields and SPEC K3 name only two declared extensions, the (15,1,1) and the (1,1,3). The (15,1,3) has
  c = +1, so it is admissible under strict K2, but it is neither listed nor discussed [I].
  - The finite triple's Dirac menu, (1,2,2) + (15,2,2) + (6,1,1) + (10,1,3) + (10,3,1), contains none of the three
    su(8) pieces (TJ l.700-702).
- **The 210** [R, H §2]. The record treats it as an outside Higgs: "only a field added from outside (a 45 or a 210) can
  supply it" (SOL l.484-486). It also appears as an E10 rhyme (BS l.542-544). It was never used to break SO(6,4) to PS;
  only the 54′ was, and that route is DEAD (P3 l.154-191).
- **Nothing fixes the relative couplings** [R, H §3].
  - The currents' couplings "cannot be SO(6,4)-invariant and are therefore free" (TJ l.386-387, l.707-709).
  - With the Cartan datum, the invariant forms split "independently per simple factor" (P3 l.133-136).
  - "no symmetry of the setting fixes" a K-type's mass (H8 l.440-442).
  - The one uniform weighting is the spectral action's accidental U(8) (P2 l.11-13). It weights the three su(8)
    channels equally, so it gives η_eff = 0 [I].
  - LR parity relates only L to R (TJ l.281-282).
- **The record treats the sign near U(8) as one free bit** [R, H §6]. "In a nearly U(8)-symmetric regime ... the
  choice between D5 and maximally-entangled-plus-small-rank-4 is again the sign of the first-order shape function"
  (PP l.186).
  - RA appA l.501-504 checks it: a split of ±0.05 near U(8) gives commutant 24 or the maximally entangled line.
  - No geometric term supplies η (RA sec9 l.172-175), and the gauge-loop split falls twelve times short (P2 l.39-43).
- **End(16)** [R, H §4]. The finite algebra is not the full even Clifford algebra (RA sec3_triple l.14-18). The record
  states 16 ⊗ 16̄ = 1 + 45 + 210 only in passing (hls_scoping theory.txt l.86-88). X20's Fierz bound lives in the Cl(8)
  of N on the X precursor, not on the 16 (MMS l.14; MMR l.83, l.116).
- **KK on N** [R, H §5]: as summarised in §3.3.

## 3. Where the bundle carries a (15,1,3)

### 3.1 The fibre's tensors [A; C]

- **Which tensors contain it** [A]. Decompose Λᵏ of the fibre vector V = V₆ ⊕ V₄ under PS:
  - Λ²V = 45 = (15,1,1) + (1,3,1) + (1,1,3) + (6,2,2);
  - Λ³V = 120 = (10,1,1) + (10̄,1,1) + (6,3,1) + (6,1,3) + (15,2,2) + (1,2,2);
  - Λ⁴V = 210 = (1,1,1) + (15,1,1) + (15,3,1) + (15,1,3) + (6,2,2) + (10,2,2) + (10̄,2,2);
  - Λ⁵V = 126 + 126̄ = 2 (6,1,1) + 2 (15,2,2) + (10,3,1) + (10,1,3) + (10̄,3,1) + (10̄,1,3).

  Among the forms, only Λ⁴V (≅ Λ⁶V) carries the (15,1,3). It is Λ²V₆ ⊗ Λ²₊V₄: the product of the two current algebras.
- **Which components can couple to G** [A; C, ref]. Take X = 0_L ⊕ G with G on the right half R of the 16, and the (6,4)
  Clifford matrices Γ′_i = iΓ_i on V₄.
  - Only θ-even elements overlap X, those with an even number of V₄ indices: (15,1,1) and (1,1,3) in Λ², and (1,1,1),
    (15,1,1) and (15,1,3) in Λ⁴. A θ-odd element anticommutes with the SO(4) chirality, so it maps L to R and has zero
    overlap.
  - The (6,4)-induced norm is (−1)^(number of V₄ indices), so it is +1 on every θ-even element.
  - `s5b_sources` A8 is a bookkeeping check of this (its sign is put in by hand). The non-trivial parts were computed
    by the referee [C, ref]:
    - the reversal form is invariant under the so(6,4) boosts;
    - its negative part is (6,2,2) in Λ² (24 components), and (6,2,2) + (10,2,2) + (10̄,2,2) in Λ⁴ (104 components).
  - So the (6,4) signature puts no relative sign between the channels. The exchange is the same as for compact SO(10),
    the C5 pattern of ITER_01 lessons 1–2.
- **The bundle's one canonical 210 element is a singlet** [R; I]. In Clifford form the Cartan datum is the volume
  element of V₋, χ₋ = Γ₆Γ₇Γ₈Γ₉ (FWR l.31; FST l.7). On one family χ₋ is +1 on (4,2,1) and −1 on (4̄,1,2), so it is the
  210's PS singlet [I, record check 2.2(b)]. The right-handed projector is (1 − χ₋)/2.
  - It separates the halves, and it is odd under the fibre's LR parity (P3 l.273) [I].
  - It carries no (15,1,3), so it is a background and supplies no field to exchange.

### 3.2 The even Clifford algebra [C; C, ref]

- **The decomposition** (`s5b_sources` A0–A6, explicit Cl(10) matrices). End(16) = Λ⁰ ⊕ Λ² ⊕ Λ⁴ = 1 + 45 + 210, with
  the three pieces mutually orthogonal. The PS pieces of G are built from the actual so(6) and su(2)_R generators
  restricted to R. Their shares of |X|² are:

| piece of G | in the 1 | in the 45 | in the 210 |
|---|---|---|---|
| (1,1), the trace | 1/2 | 0 | 1/2 |
| (15,1) | 0 | 1/2 | 1/2 |
| (1,3) | 0 | 1 | 0 |
| (15,3) | 0 | 0 | 1 |

  - The (15,1) splits evenly because the 45's su(4) generators act on both halves of the 16; the 210 holds the
    difference of the two halves.
  - The referee confirmed the table by another construction [C, ref]. It built the 16 as a fermionic Fock space,
    found 1 + 45 + 210 from the so(10) Casimir of the adjoint action (eigenvalues 0, 16, 24), and repeated the check in
    a random U(32) frame.
- **One coupling per Clifford grade** (family F1) [C, A7]. Coupling heavy fields to P₄₅X and P₂₁₀X with c₄₅ and c₂₁₀
  gives c₁ = (c₄₅ + c₂₁₀)/2, c₃ = c₄₅, c₁₃ = c₂₁₀, and a singlet term c₂₁₀ t²/16.
  - On rank-one G = hh†: |P₄₅X|² = 5/16 − δ, |P₂₁₀X|² = 10/16 + δ, |P₁X|² = 1/16.
  - Hence η_eff = c₄₅ − c₂₁₀. D5 is selected if and only if the fibre-algebra currents couple more strongly than the
    210.
  - F1 is the SO(10) Clebsch structure: the unique 45 and 210 of 126 ⊗ 126̄, restricted to the arena [A, referee M1].
    *30 Oct (Test SO10S, `../../so10_sign_check_2026-10-29/NOTE.md` §5, refereed): false for the 210. F1 is the
    Spin(10)-covariant End(16) structure of H ∈ Sym²(16) = 10 ⊕ 126, the 10 part included. On the 126 arena it is not
    the 126 ⊗ 126̄ Clebsch structure: there the 210 channel is blind at first order at ζ = 1.*
- **The uniform point.**
  - With c₄₅ = c₂₁₀ and no singlet, the exchange is −c(q − t²/16) [A]. That is U(16)-type: η_eff = 0, and D5 is
    degenerate with every rank-one point.
  - With the u(1) singlet at the same coupling it is −c q exactly [A]: a single trace with no double trace, so V is
    unbounded as soon as rank one is favoured. There is no window at γ = 0.
- **This organisation is not the record's** [R]. The record's finite algebra "is the direct sum of the two block-even
  Clifford algebras, not the full even Clifford algebra of the ten-dimensional fibre", and "taking their direct sum is
  a framework input" (RA sec3_triple l.14-18). Grading the heavy fields by the full End(16) is therefore a choice made
  here. Even so, it leaves the sign free.

### 3.3 KK on N [A; R]

- **Scalar harmonics cannot carry it** [A].
  - Scalar harmonics on S⁵ carry the SO(6) representations [k,0,0] (SU(4) labels [0,k,0]: 1, 6, 20′, 50, …), and
    those on S³ the SO(4) representations (k/2, k/2). Neither contains the 15 or the (1,3): "neither 15 nor (1,3) occurs
    among functions on S⁵ or S³" (MMR l.83, fact 3).
  - So a 4D scalar in these channels needs a bulk tensor with legs along Killing vectors: the 15 on S⁵, and
    (3,1) + (1,3) on S³.
- **The record's bulk content** is twelve-dimensional gravity with form fields, {g, C2, C3, C4}, on N (RS l.1378-1380;
  MMS l.51). On N the metric, C4 and C2 are ℤ₂-even and C3 is odd (KKT l.75).
  - **(15,1,3) + (15,3,1): present.** The metric's mixed vector₅ × vector₃ scalars ("S-TT′", FVS l.113) are, at the
    Killing level, Killing(S⁵) × Killing(S³) = (15,3,1) + (15,1,3) [R formula; I identification, record check 5.2;
    confirmed A, referee m3].
    - They are KKV l.183's "off-diagonal (15,1,3) modes".
    - The lightest pair lies at m²a² = 4.385, about 2.1/a ~ 10¹⁸ GeV (FVS l.281).
    - That is in the Riemannian two-flux vacuum, which FVS itself labels UNSTABLE (l.288-290).
  - **(1,1,3): absent** [R; A]. "The fields {g, C2, C3, C4} contain no physical (1,1,3) scalar" (MMS l.51, a one-line
    by-product). The referee supplies the argument [A, referee m4]:
    - the (1,1,3) modes of {g, C2, C4} are the Killing gauge vector, a massive vector (C2 along the S³ Killing forms)
      and a massive 3-form (C4 along them);
    - none gives a |G_(1,3)|² term by tree exchange at zero momentum;
    - no 0-form (1,1,3) exists, since on S⁵ only degree 0 and 5 are SO(6)-invariant, and the (1,3) 2-form on S³ is
      exact.
  - **(15,1,1): a scalar, from C4** [A, confirmed by the referee; not in the record, and the record check's inference of
    none is corrected]. C4 along K^A ∧ vol(S³) is coclosed and not closed (d of it is dK^A ∧ vol(S³) ≠ 0), so it is
    not pure gauge.
    - Its Hodge eigenvalue is the record's co-exact vector eigenvalue μ5v = (j+1)(j+3) = 8 at j = 1 (FVS l.108-109),
      so m² = 8/a².
    - It is ℤ₂-even, and it is one of FVS's decoupled forms (l.117).
- **Health** [R; I]. The KK theory on N is healthy only with "a Riemannian Pati-Salam-invariant metric on N, which is
  neither in G's class nor Lorentz-invariant" (KS l.390-393). Test KS does not treat mixed modes.
  - KS l.277-280 states a per-leg sign rule for the admixed flux form. Extending it [I, confirmed A by the referee]: a
    mode with p₅ legs on S⁵ and p₃ on S³ carries the relative sign c^p (−1)^p₅.
  - So one-leg-each modes are ghosts in N's natural class for both values of c, while two legs on each sphere keep the
    healthy sign.
- **Couplings to H: not in the record** [R]. The record check found none. "The Majorana carrier is never a light mode
  of the geometry" (X157; RS l.1394).
- **What survives at the record's level.** The (15,1,3) pair, a C4 (15,1,1), and no scalar (1,1,3). §4 shows that no
  γ = 0 window can then exist, for any couplings.

## 4. Strength, magnitude and sign [C; A; C, ref]

- **The families** (frozen).
  - F2, the record's reading: free currents with one coupling c and a (15,1,3) at ratio r. c₁ = c₃ = c, c₁₃ = rc,
    η_eff = (3/2)c(1 − r).
  - F1, the Clifford-graded reading, with s = c₂₁₀/c₄₅ (§3.2). η_eff = c(1 − s).
- **The frozen computation** (`s5b_sources` B0–B3). Write W = c w(H). The window in c (units b = 2c₄) is
  b ρ < c < b/w(ref), with ρ = sup (1 − q)/(w(ref) − w(H)) on |H| = 1.
  - ref = D5 for η_eff > 0, and E for η_eff < 0.
  - ρ was found by multi-start maximisation, then confirmed by direct global minimisation (40 starts) at each window's
    midpoint, at 0.98 c_low and at 1.02 c_high.
- **The theorem** [A; C, ref, referee S1]. This holds for su(8)-aligned couplings, that is heavy fields coupled to the
  pieces of HH†.
  - **Reduction.** V depends on H only through G = HH†. By Takagi's factorisation every positive semi-definite G
    arises. Write G = tρ, with ρ a density matrix.
  - The fixed-norm quartic Q(ρ) is then linear in the purities q = tr ρ², p_A = tr ρ_A² and p_B = tr ρ_B², because
    |G_(15,1)|² = (p_A − 1/4)/2 and |G_(1,3)|² = (p_B − 1/2)/4.
  - **Ray decomposition.** For every ρ, (q, p_A, p_B) − (1, 1, 1) = a r_E + b′ r_S + c′ r_T, with
    r_E = (0, −1, −1), r_S = (−1, 0, −1) and r_T = (−1, −1, 0).
    - The coefficients are a = 2 tr[(ρ⊗ρ)P_A⁻P_B⁻], b′ = 2 tr[(ρ⊗ρ)P_A⁺P_B⁻] and c′ = 2 tr[(ρ⊗ρ)P_A⁻P_B⁺], all ≥ 0.
      Here P^± are the symmetric and antisymmetric projectors on two copies.
    - The three rays are realised alone by E, the S-invertible decuplet and the rank-two colour T.
  - Hence Q(ρ) − Q(D5) = a(2c₁ + c₃ − 3c₁₃)/4 + b′((c₃ + 3c₁₃)/4 − b) + c′((c₁ + c₁₃)/2 − b). So D5 is the strict
    global minimum at fixed norm if and only if:
    - (i) 2c₁ + c₃ > 3c₁₃ (against E; this is η_eff > 0);
    - (ii) c₃ + 3c₁₃ > 4b (against the S-invertible decuplet);
    - (iii) c₁ + c₁₃ > 2b (against the rank-two colour T).
  - V is bounded if and only if, in addition, (iv) 3c₁ + c₃ + 3c₁₃ + 8d < 8(b + γ).
  - The referee confirmed (i)–(iv) on 451 random couplings: 60 inside and 4 × 30 just across each condition.
- **The windows** (γ = 0). Every entry agrees with the frozen computation's run-2 log and with the referee's
  density-matrix minimisation on a dense grid at 0.997 and 1.003 of each edge.

| family | D5 window (η_eff > 0) | its width | binding comparison | E window (η_eff < 0) | its width |
|---|---|---|---|---|---|
| F2 (free currents, ratio r) | 2/3 < r < 1 | (3r − 2)/(4 + 3r), at most 1/7 | (ii): the S-invertible decuplet | every r > 1 | 1/(1 + 6r) |
| F1 (Clifford-graded, ratio s) | 1/2 < s < 1 | (2s − 1)/(5 + 10s), at most 1/15 | (ii) and (iii) tie: the S-invertible decuplet and the rank-two colour T | every s > 1 | 1/(1 + 14s) |

- **The closed forms.**
  - D5 side: c_low = 4b/(1 + 3x) in both families. c_high = 8b/(4 + 3r) in F2 and 16b/(5 + 10s) in F1.
  - In F2, (iii) gives the weaker bound 2b/(1 + r).
  - In F1 the two competitors tie at every s, because F1 is SO(10)-covariant and they are Spin(10)-conjugate in
    End(16) [A, referee M1]. Both have shares (1, 3, 4)/16 and q = 1/2.
  - E side: the E windows are (4b/(1 + 3r), 8b/(1 + 6r)) and (8b/(1 + 7s), 16b/(1 + 14s)) for every r, s > 1. The
    binding competitor is the entangled decuplet H = (v₁v₁ᵀ + v₂v₂ᵀ)/√2: v₁ and v₂ orthogonal, maximally entangled,
    with maximally mixed marginals.
    - The referee bounded every state's purities to a four-ray cone from E [A, referee S1].
    - It confirmed the windows to r, s = 20.
  - The (15,1,3) alone (r → ∞) is exactly marginal: E's entangled decuplet needs c₁₃ > 4b/3, and boundedness at E
    needs c₁₃ < 4b/3.
- **Just outside the D5 windows** [C; C, ref].
  - Just below c_low, the global minimum in F2 is the S-invertible decuplet (the spread at r = 0.98).
  - In F1 it is the colour-rank-4 decuplet I₄ ⊗ uuᵀ (the spread at s = 0.98).
  - Just above c_high, V is unbounded.
- **Consequences for su(8)-aligned couplings** [A; C, ref].
  - **All three currents are indispensable at γ = 0.** Conditions (i)–(iv) force c₁ > 4b/5, c₃ > 2b/3 and
    c₁₃ > 2b/3, and c₁ < 4b/3. The infimum of c₃ is attained at (4/3, 2/3, 10/9) b.
  - **The width cap is general.** The window in an overall coupling scale has width + 1 =
    min(2(c₃ + 3c₁₃), 4(c₁ + c₁₃)) / (3c₁ + c₃ + 3c₁₃ + 8d) ≤ 8/7. Equality holds only at c₁ = c₃ = c₁₃, d = 0, the
    degenerate U(8) point.
    - So at γ = 0 no su(8)-aligned coupling gives a D5 window wider than 1/7 [A; the referee's best of 2 × 10⁵ random
      couplings is 0.14235].
  - **The fibre-algebra currents alone** (r = 0 or s = 0) give the right sign at every coupling, but no window at γ = 0.
    - F2 gives ρw = 2.
    - F1 at s = 0, the adjoint with one coupling, gives ρw = 5/4. That needs γ > c₄/2, the referee's LP optimum for
      Test J's pair (ITER_04 §3).
  - **The HH† copy of the (15,1,3) pulls toward E.** On the rank-one orbit |G_(15,3)|² = 3/8 + 3δ/2, so it favours
    entanglement.
- **General couplings** [C, ref, referee M2]. A heavy field may couple to any PS-invariant bilinear of H = Δ + S, not
  only to HH†'s pieces. The (15,1,1) has two copies (ΔΔ† and SS†), the (15,1,3) three (ΔΔ† and two Hermitian Δ–S cross
  terms), and the singlet two (|Δ|² and |S|²). The theorem above does not cover this case. The referee's results:
  - **Without a (1,1,3) there is no γ = 0 window, for any copies.** The test is cutting-plane LPs, every cut a necessary
    condition. Their lower bounds on W(D5) are 1.000 for general copies of the (15,1,1) and (15,1,3), with or without
    the singlets, and 1.000 with every other pp and ph channel of the arena added. A window needs W(D5) < 1.
    - The margin is thin: the bound sits exactly at the boundedness edge.
    - Control: with the (1,1,3) the bound is 0.875, the U(8) value.
  - **The (15,1,3) need not pull toward E.** Some (15,1,3) copies align D5 in sign (ITER_04's atlas).
  - **With a small declared double trace the (1,1,3) can be dropped.** A window with no (1,1,3) was verified for every
    γ > 0.20 c₄, using general copies (PSD couplings, exact Hessian, 268-start global minimisation, an independent
    check). The LP puts the least γ for those families at 0.083 c₄ or more.
    - So "c₃ > 2b/3" and "γ > c₄/2 without a (1,1,3)" are su(8)-aligned results.
    - For general copies the least c₃ is undecided: the best verified window has c₃ = 0.715 b.

## 5. Screening and verdict

S5-b's candidate sources give three cards. The fibre's 4-forms and the Clifford algebra are one structure (§3.1–3.2),
examined with a free ratio (I5-01a) and at its uniform point (I5-01b). KK on N is the third.

### I5-01a: one coupling per Clifford grade (Λ²V and Λ⁴V acting on the 16), ratio free

- **Record** [R, §2]. No record item grades the heavy fields by End(16). The result is consistent with the record's
  generic statement that near U(8) the bit is "the sign of the first-order shape function" (PP l.186).
  - PP l.186 does not address a Clifford-graded exchange.
  - PP's competitor is "maximally-entangled-plus-small-rank-4". Here the E-side minimum is exactly rank one.
- **Door.** H13: a bosonic tree-level term that the fermions do not induce. A coupling difference between the 45 and
  the 210 breaks U(8), so it also drops H17's clause "every interaction apart from the gauge couplings is
  U(8)-invariant" (as for O13).
- **C2′.** It meets the arena's two signs: the exchange supplies κ (rank one), and η_eff is RA's η.
- **C2″** [C; A]. The sign of c₄₅ − c₂₁₀ decides between D5 and E, and both sides have windows (§4).
- **C3: FAIL (frozen mode (a)).** The grading fixes c₁ : c₃ : c₁₃ only up to the free ratio s = c₂₁₀/c₄₅, and the bit
  is the side of 1 on which s lies.
  - The bit is re-declared as an inequality between couplings: the fibre-algebra currents must couple more strongly
    than their Clifford complement, by less than a factor 2 (1/2 < s < 1).
  - In the record's free reading, F2, the same statement is 2/3 < r < 1.
- **Also fails.** One coupling per grade needs covariant 45 and 210 multiplets, and each choice of kinetic term fails
  somewhere:
  - with SO(6,4)-invariant kinetic terms, the θ-odd components ((6,2,2), (10,2,2), (10̄,2,2)) have negative norm and
    are ghosts (C8; NG-G3);
  - with SO(10)-invariant ones, the multiplets are healthy, but SO(10) is not a symmetry of the bundle. F1 is exactly
    the SO(10) Clebsch structure, so that is C5 ("Compact SO(10) can select D5; the (6,4) signature forbids it", from
    iteration 3's S3-a);
    *30 Oct (Test SO10S and the creative round, refereed): F1 is still Spin(10)-covariant (the 30 Oct note at "F1
    is the SO(10) Clebsch structure" above), so the C5 grade stands. But compact SO(10) only admits D5 here:
    imposed on the 126's own quartic at the 54 scale it leaves the sign FREE, and from universal data at a boundary
    above about 1.6 M_X its gauge running gives the anti-D5 sign (`../../creative_round_so10_2026-10-29/NOTE.md`
    §3.4).*
  - with PS-invariant ones, the components are independent and the tie is lost, as TJ J.3 says of the adjoint (C3).

  It also fails C5 on its own, since the (6,4) sign does not enter (§3.1).
- **Verdict: REFORMULATION.** The bit becomes sign(c₄₅ − c₂₁₀), with 1/2 < c₂₁₀/c₄₅ < 1 for a window.
  - If the F1 window were built, it would be O13's MODEL-BUILDING window with the Clifford ratio declared.

### I5-01b: the uniform Clifford (u(16)-type) point

- **The tie.** One coupling for all of End(16), the seed's "larger current algebra on the 16".
- **Without the u(1) singlet: C2″ FAIL "equivalent" (frozen mode (b)).** The exchange is −c(q − t²/16), so η_eff = 0
  and D5 ties with every rank-one point.
- **With the singlet: frozen mode (d).** The exchange is −c q, there is no double trace, and there is no window at
  γ = 0.
- **Verdict: CLOSED-NEW.**

### I5-02: KK modes on N

- **Record** [R, §3.3]. The KK reduction on N is "twelve-dimensional gravity, with form fields" (RS l.1378-1380), and
  its fields {g, C2, C3, C4} "contain no physical (1,1,3) scalar" (MMS l.51).
  - Its mixed vector₅ × vector₃ scalars include a (15,1,3) + (15,3,1) pair (FVS l.113), and C4 gives a (15,1,1) (§3.3).
  - Their couplings to the Majorana carrier are not computed.
- **Door.** H11† (the KK route; X167) and H13.
- **C2″: FAIL** [C, ref; A].
  - **Insufficient for D5.** Without a scalar (1,1,3), no γ = 0 window exists for any copies of the (15,1,1), the
    (15,1,3) and the singlets, nor with every other channel of the arena (§4, general couplings).
  - **In part of the coupling space it selects against D5.** With su(8)-aligned couplings and c₃ = 0, γ = 0 windows
    with E as the bounded minimum exist; one example is (c₁, c₁₃) = (1.0, 1.05) b.
- **Against the frozen modes.** This lies outside them, since the KK content has no tie to test. The outcome is
  stronger than mode (d): no coupling choice gives a γ = 0 D5 window.
- **Also fails: C8** [I, confirmed A]. One-leg-each modes are ghosts in N's natural class, and health needs the declared
  Riemannian metric (KS l.390-393).
- **Verdict: CLOSED-NEW, at γ = 0 and at the record's KK content.**
  - O14 (CSDR, X167) stays separate. It imports a higher-dimensional gauge group, whose internal components could
    supply scalar currents.
  - So it remains model-building. At γ = 0 it needs a scalar (1,1,3), for any couplings. With a declared double trace
    of order 0.1–0.2 c₄ it could do without one.

### The decision (the frozen rule)

- **Q1.** The representation is present: in Λ⁴V, in End(16), and among the KK modes on N.
- **Q2.** No structure ties c₁₃ to the currents' couplings without a free ratio, except the uniform Clifford point,
  where η_eff = 0.
- **Q3–Q4.** Windows exist on both sides of η_eff = 0, in both families.
- **The KK branch.** No coupling choice gives a γ = 0 D5 window.
- **So S5-b fails.**
  - The Clifford source fails in modes (a), (b) and (d).
  - The KK branch fails outside the frozen modes, more strongly than (d).
  - It finds no source that fixes the sign of η_eff. Following the brief, S5-a′ is not run.

## 6. The cards, with verdicts

| ID | idea | door / lever | first FAIL | also fails | verdict |
|---|---|---|---|---|---|
| I5-01a | S5-b through the fibre's 4-forms and End(16) = 1 + 45 + 210, one coupling per Clifford grade, ratio free | H13 (and H17's U(8) clause) / the fibre's Clifford module | C3 (mode (a): η_eff = c₄₅ − c₂₁₀, the ratio free) | C5; C8 with SO(6,4) kinetic terms (with SO(10) ones C5, with PS ones C3) | REFORMULATION |
| I5-01b | S5-b through the uniform (u(16)-type) Clifford currents | H13 / the fibre's Clifford module | C2″ (mode (b): equivalent, η_eff = 0; with the singlet, mode (d): no window) | C5 | CLOSED-NEW |
| I5-02 | S5-b through the record's KK modes on N ({g, C2, C3, C4}) | H11† (and H13) / N's isometries | C2″ (no γ = 0 D5 window for any couplings without a scalar (1,1,3); E windows in part of the space) | C8 (one-leg-each modes are ghosts in N's natural class; Test KS) | CLOSED-NEW (at γ = 0 and the record's KK content) |

## 7. Lessons

1. **The bit can be written as an inequality between the fibre algebra's currents and their Clifford complement.**
   - With one coupling per Clifford grade, D5 is selected if and only if the 45 couples more strongly than the 210, by
     less than a factor 2.
   - With free currents, the (15,1,3) must lie between 2/3 and 1 of the currents' coupling.
   - Every organisation examined leaves that inequality free. The uniform Clifford point is exactly degenerate.
2. **The fibre algebra's own currents carry the right sign but not the magnitude.**
   - Alone, (15,1,1) + (1,1,3) favour D5 at every coupling, but need a declared double trace (γ > c₄/2 at best).
   - The HH† copy of the (15,1,3) supplies the missing magnitude and pulls toward the entangled orbit.
   - So the window needs all three, with the complement subdominant: a declared balance.
3. **For su(8)-aligned couplings the vacuum problem is solved exactly** (the referee's theorem).
   - D5 wins if and only if it beats three competitors: E, the S-invertible decuplet and the rank-two colour T.
   - Every coupling has to be large: c₁ > 4b/5, c₃ > 2b/3 and c₁₃ > 2b/3.
   - No window is wider than 1/7.
   - In F2 the charge half binds. In F1, SO(10) covariance makes the charge and colour competitors tie.
   - For general couplings the (1,1,3) stays indispensable at γ = 0, by the referee's LP certificates. That closes the
     record's KK content on N.
4. **The (6,4) signature does not enter.** Every component that couples to G is θ-even with positive (6,4) norm. This
   is the same pattern as ITER_01 lessons 1–2 (the fibre's signs do not split the 126).
5. **Hygiene.**
   - The decisive computation was frozen before it was run.
   - Run 1's one failure, a zero-width window at the exact edge, is kept with its log. The script was edited after
     run 1, and the diff is recorded in the frozen file.
   - Closed forms read off run 1 were checked in run 2 and labelled post hoc.
   - Two conclusions were again read off partial evidence, as in iteration 4:
     - a "binding competitor" found in one family was asserted for the other (M1);
     - necessary conditions proved for su(8)-aligned couplings were asserted for general ones (M2).

     The referee's proof and LP certificates fixed both.

## 8. Seeds for iteration 6

| seed | question | cost | kill condition |
|---|---|---|---|
| O14 (standing, sharpened) | CSDR over N or N3: does an embedding supply scalar currents, including the (1,1,3) that any γ = 0 window needs (§4), and fix the sign of η_eff with them? | days | no embedding gives a scalar (1,1,3) at γ = 0, or the ratio of the couplings stays free |
| S5-a′ (unchanged, not run) | The su(8)-current window beyond tree level, now with exact windows (§4) | a day | no window survives the full tree level, or its width is below a few per cent |

- **Retired:** S5-b, answered here. No bundle structure examined fixes the sign of η_eff.
- **S5-a′** builds a declared model in either case. At γ = 0 no su(8)-aligned coupling gives a D5 window wider than
  1/7, so its tuning is at least that tight. Run it only if the author wants that model built.
- **Scope of "no source"** [I]. The examined structures are the fibre's forms, its Clifford module, the Cartan datum,
  and the record's KK content at γ = 0 for any couplings. The finite triple has none of the three fields.
  - The H8 K-type towers were not examined as a tie source. The nearest precedent, I2-04 (H8 towers' SO(6,4)-fixed
    Clebsches), was MODEL-BUILDING at C3, and H8 l.440-442 says no symmetry fixes a K-type's mass.
  - A further iteration on this line would need fresh cards, or O14's imported group.
- **For a later record turn** (not propagated here):
  - iteration 4's note that TJ D2's CONE-NO-GO is specific to the two current channels;
  - the realisation of PP l.186's free sign by the su(8)-current exchange (η_eff), and the referee's theorem (i)–(iv);
  - the C4 (15,1,1) scalar on N (§3.3).

## 9. Referee and dispositions

Referee: `working/referee_iter05.txt` (17 Oct). Scripts and logs are in `working/referee_iter05_checks/`.
- It recomputed every number by other methods: a fermionic Fock construction of End(16) with adjoint Casimirs,
  density-matrix minimisation on dense grids, a proof of the windows, and cutting-plane LPs for general couplings.
- It found 2 MUST-FIX, 6 SHOULD-FIX and 10 MINOR items. All were accepted.
- The verdicts stand. The KK closure is stronger than the draft showed.

| item | disposition |
|---|---|
| M1, F1's binding competitor | Accepted. In F1 the S-invertible decuplet and the rank-two colour T tie (Spin(10)-conjugate); below the window the colour-rank-4 decuplet wins. Condition (iii) added, with the infima c₁ > 4b/5 and c₁₃ > 2b/3. Lesson 3 rewritten (§4, §7). |
| M2, the scope of the necessary conditions | Accepted. They are scoped to su(8)-aligned couplings. I5-02's C2″ now cites the referee's LP certificates for general copies. "γ > c₄/2 instead", "the pair pulls toward E" and "c₃ > 2b/3" are scoped, with the verified γ > 0.20 c₄ window. O14's kill condition reworded (§4, §5, §8). |
| S1, the proof | Accepted. The theorem (i)–(iv) is stated with the ray decomposition, and the E windows hold for every r, s > 1. The "only 1.02–1.1 tested" and "large-r limit not tested" caveats are dropped; the large-r limit is exactly marginal (§4). |
| S2, I5-01's bookkeeping | Accepted. Split into I5-01a (mode (a), REFORMULATION) and I5-01b (mode (b), or (d) with the singlet; CLOSED-NEW). The decision now reads "modes (a), (b) and (d)". The line that a built F1 window is O13's MODEL-BUILDING window was added. |
| S3, I5-02 and mode (d) | Accepted. "Outside the frozen modes, stronger than (d)". C2″ is "insufficient for D5; selects against in part of the coupling space". |
| S4, the exhaustion claim | Accepted. Scoped to the structures examined; the H8 K-type towers are named as not examined, with I2-04's precedent; TJ l.700-702 cited (§0, §2, §8). |
| S5, I5-01's C8 entry | Accepted. The three kinetic-term options are listed: SO(6,4) (C8), SO(10) (C5), PS (C3). |
| S6, the general width cap | Accepted. Stated for every su(8)-aligned coupling (§4, §8). |
| m1 | Accepted. SO(6) [k,0,0] = SU(4) [0,k,0]. |
| m2 | Accepted. FVS's μ5v = 8 cited for the C4 (15,1,1); the record check's inference is noted as corrected. |
| m3 | Accepted. FVS's own UNSTABLE label for the two-flux vacuum added. |
| m4 | Accepted. The referee's argument for the absent (1,1,3) added beside MMS l.51. |
| m5 | Accepted. RS l.1389-1390 (the fermion family) replaced by the record check's "not found" and X157. |
| m6 | Accepted. A8 is called a bookkeeping check; the referee's invariance and negative-part computations are cited. |
| m7 | Accepted. "Consistent with PP l.186"; PP's competitor differs (rank one here). |
| m8 | Accepted. The E-window column now reads "every r > 1", "every s > 1". |
| m9 | Accepted. The relative sign c^p (−1)^p₅ is stated; the extension is tagged [I]. |
| m10 | Accepted. The diff of the run-1 edit is recorded in the frozen file; the header says the strict test brings the code into line with the frozen definition. |
