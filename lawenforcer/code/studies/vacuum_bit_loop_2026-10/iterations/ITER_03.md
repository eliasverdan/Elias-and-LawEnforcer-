# Iteration 3 (17 October 2026)

*Exploratory, not pre-registered.*
- *The author's brief: "S3-d (flipped orientation with bulk (10bar,3,1)) first, then S3-a and S3-b". S3-b was run
  before S3-a because its first step is short.*
- *All three items are seeds from ITER_02 §5. No fresh cards were proposed this iteration.*
- *Scoping scripts in `working/` (run logs kept, failures included):*
  - *`s3d_flipped_10bar.py`: NGE's machinery unchanged, plus one bulk field. Run 2 passes 4/4; run 1 failed on an
    import (the record's `_deps` numpy needs Python 3.12).*
  - *`s3b_spinor_twist.py`: Hurwitz zeta functions plus a regulated difference. Run 3 passes 15/15.*
    - *Run 1 failed on the import order.*
    - *Run 2 passed 14/15: F2 missed its 1e-12 tolerance by 2.3e-12, a Richardson residual. Run 3 uses larger
      cutoffs.*
  - *`s3b_fermion_rungs.py`: exact tableau counts and an LP. Run 2 passes 6/6; run 1 crashed in the tableau routine.*
  - *`s3b_fermion_scan.py`: NGE's sector table plus fermion content. Run 1 passed 3/3; run 2 adds the illustrative
    low-rung control and passes 4/4.*
  - *`s3b_index_ktypes.py`: the Dirac-index K-types of the 16. Run 1 passes 4/4.*
  - *`s3b_p_fixed_vectors.py`: holonomy-fixed vectors in p and V₊ (added for referee M4). Run 1 passes.*
  - *`s3a_quartics.py` and `s3a_projectors.py`: exact algebra, numerical invariants, an LP certificate and a
    semidefinite dual certificate. Their runs are listed in §3.*
- *An independent referee recomputed every number by other methods (`working/referee_iter03.txt`, with scripts in
  `working/referee_iter03_checks/`). It found 4 MUST-FIX, 9 SHOULD-FIX and 11 MINOR items, all accepted (§7).*
- *Tags: [R] record, [C] computed here, [C, ref] computed by the referee, [A] short algebra, [I] inference.*
- *Paths are relative to the loop folder.*

## 0. Result

- **No OPEN-SPECIFIC.** The three seeds give one MODEL-BUILDING and two CLOSED-NEW.
- **S3-d, the flipped orientation with bulk 10s: CLOSED-NEW, on the computed orientation.**
  - In the standard orientation, which is the computed sign for these strict-K2 bosons, A-I-I is the minimum in every
    case. That holds for the lone (10̄,3,1), the LR-complete pair (10,1,3) + (10̄,3,1), and DN's trio.
  - **In the flip** (bookkeeping, not a content):
    - the lone (10̄,3,1) never gives a B-I-I minimum;
    - the LR-complete pair does, for light fields: 182 of 248 cases at a = 0 [C, ref]. This reproduces DN §3.4's
      window E1 at NGE's carriers.
- **S3-b, bulk fermions: MODEL-BUILDING. Two results are new to the record, both at one loop in NGE's functional.**
  1. **The spin-½ twist coefficient is negative** at every mass checked (−0.0027 R⁻⁴ per degree of freedom when
     massless): twisting lowers a fermion tower's energy in NGE's functional. The monolith's lens kernel (e_s = 1/18)
     belongs to a different functional, in which twisted fermions raise the energy. Which functional governs the
     sectors is the record's X28 question, not settled here.
  2. **One massless bulk multiplet of a B-unique K-type** makes W_B the global minimum at NGE's carriers, with their
     couplings and radius held fixed.
     - The B-unique K-types are SU(4)'s 36, or the 84-dimensional [0,1,3] and [3,1,0], with both SU(2)s non-trivial.
       This realises the window that NGE §0 item 6 and its referee's F1 anticipated.
  - **The caveats.**
    - **Perturbativity.** Such a multiplet drives g_R to a one-loop Landau pole at about 1.6–2.5/R [C, ref; estimate].
      So the window is outside perturbative control.
    - **Declared content.** Illustrative low rungs of H8's family towers point to D-I-I.
    - **Which index reading.** The unsigned Dirac-index K-types point to B-I-ω. Their positive half points to W_B, but
      only by a declared reading.
- **S3-a, the fibre group's potential on the 126: CLOSED-NEW.**
  - **Boundedness.** Every bounded SO(6,4)-invariant quartic on the 126 is λQ₂². So every bounded renormalisable
    potential of the 126 alone is a function of Q₂, shape-blind on the whole 126.
  - **Saddle.** For every quartic whose (2,2) part sees orbits, D5 is a saddle of F/Q₂². This rests on a numerical dual
    certificate with margin 0.80.
  - **Control.** In compact SO(10) the same structure can select D5. The (6,4) signature is what forbids it.
  - **The cone point.** The entangled cone point's orbit is closed, with stabiliser so(4,3) (spin(4,3) acting on
    8 + 1 + 1).
  - **The maximum.** D5's su(3,2), of dimension 24, is the unique closed-orbit maximum.

## 1. S3-d: the flipped orientation with bulk 10s

**Set-up** [R].
- NGE's flipped orientation (s_or = −1) is "a bookkeeping device kept for comparison with TOP §4, not a content"
  (NGE §4, l.459). The record treats the orientation as an input (X28).
- In the flip, B-ω-I lies below B-I-I exactly, for NGE's content (NGE §0 item 2; X31).
- A bulk (10̄,3,1) twists 27 of its 30 complex components in B-I-I, but 20 in B-ω-I (ITER_02 I2-07). So in the flip
  it tilts that pair toward B-I-I.
- **Content added** on top of NGE's primary content (T1, X_L portal, κ_L ∈ {1, 2}, bidoublet off or massless): bulk
  10s with a fixed bulk mass a = m²R² ∈ {0, 0.25, 1, 4, 16}. Their condensate-dependent masses are not computed.
- **The cases.** 62 of NGE's 66 carriers (σ ≥ σ_hi; TSN and TST z_tail = 2), × κ_L × bidoublet, make 248 cases per
  orientation and mass. Adding the 4 TST z_tail = 1 carriers changes nothing [C, ref].

**Computed.**
- **The lone (10̄,3,1)** [C; reproduced by the referee].
  - Twisted complex components: 0 in A-I-I and A-I-ω; 27 in B-I-I and B-I-ω; 18 in C-I-I, C-I-ω, D-I-I and D-I-ω; 20
    in the eight sectors with an ω holonomy in SU(2)_L.
  - **Flipped orientation.** B-I-I is the minimum in none of the 248 cases, at any of the five masses.
    - A light field does reverse the pair: E(B-I-I) < E(B-ω-I) in every case at a = 0 and 0.25.
    - The minimum is C-ω-ω or B-I-ω. B-I-I's smallest margin is +2.83 |V₁| at a = 0 and +3.68 |V₁| at a = 16.
  - **Standard orientation.** A-I-I in every case, with margins from +4.67 |V₁| (a = 16) to +7.96 |V₁| (a = 0).
- **The LR-complete pair** (10,1,3) + (10̄,3,1), which the record's left–right parity requires (H8 NOTE l.138; I2-01)
  [C, ref].
  - The (10̄,3,1) is an SU(2)_R singlet, so it cannot separate B-I-I from B-I-ω. Its partner can: 27 against 20.
  - **Flipped orientation.** B-I-I is the global minimum in 182, 163, 56, 0 and 0 of the 248 cases at a = 0, 0.25, 1,
    4 and 16. Otherwise the minimum is C-ω-ω.
    - With all 66 carriers the count is 197 of 264 at a = 0.
    - DN's trio, which adds a (6,1,1), gives 188, 182, 68, 0 and 0.
    - This reproduces DN §3.4's window E1 at the carriers, condensate included: B-I-I "is the minimum for Δ_S < 0" with
      −10 < Δ_V/Δ_S < 2. The flip has Δ_V/Δ_S = 1.911.
  - **Standard orientation.** A-I-I in all 248 cases, for the pair and for the trio, with smallest margins from +11.30
    down to +4.72 |V₁|.

**Verdict: CLOSED-NEW.**
- **First FAIL: C2.** In the standard orientation, the computed sign for these strict-K2 bosons, A-I-I is the
  minimum. That holds for the lone field, the pair and the trio.
- **Also fails: C3.** The flip is an input (X28), not a content (NGE l.459). Within it, the pair gives B-I-I minima
  for a ≤ 1.
- **If the pair condenses.** A bulk (10,1,3) is the linear arena's field. If it condenses, it meets S-lin (C2′, S-v)
  as I2-07 did; as a massive spectator it does not.
- **The seed's kill condition**, "B-ω-I stays lower", is not met for light fields. The seed's aim, a B-I-I minimum in
  a content, fails in the computed orientation.

## 2. S3-b: bulk fermions and W_B

### 2.1 The spin-½ twist coefficient on L(3,1) [C]

- **Method.**
  - NGE's functional, the 4D vacuum energy of a KK tower: E = −ζ′(−2)/(64π²R⁴) per real degree of freedom, with
    ζ(−2) = 0 in total dimension 7. Fermions enter with (−1)^F.
  - The Dirac spectrum on S³ is ±(n + 3/2), each with degeneracy (n+1)(n+2).
  - L(3,1) has a single spin structure (H¹(L; ℤ₂) = 0). The deck generator acts on one SU(2) label only.
  - Multiplicities were computed twice, by a trace formula and by weights, and agree.
  - Two methods: Hurwitz zeta functions (exact, massless), and a Gaussian-regulated difference with Richardson
    extrapolation (any mass).
- **Controls.**
  - NGE's Δ_S(a) is reproduced to 1e-9 at five masses.
  - NGE's individual scalar energies at a = 1 are reproduced to 1e-9.
  - The two methods agree to 1e-12 on the massless Dirac difference.
  - The referee's heat-kernel image sum reproduces Δ_F(a) at all five masses to within 5e-13 [C, ref].
- **Result.** Per real on-shell degree of freedom, in units of R⁻⁴:

  | a = m²R² | Δ_S (real scalar, NGE) | Δ_F (7D Dirac fermion) | Δ_F/Δ_S |
  |---|---|---|---|
  | 0 | +0.012995 | −0.002711 | −0.209 |
  | 0.25 | +0.011332 | −0.002486 | −0.219 |
  | 1 | +0.008039 | −0.001939 | −0.241 |
  | 4 | +0.002833 | −0.000813 | −0.287 |
  | 16 | +0.000174 | −0.0000608 | −0.349 |

  Δ_F/Δ_S tends to −cos(π/3) = −½ as a grows (−0.472 at a = 1024) [C, ref].
- **In NGE's functional, twisting lowers a spin-½ tower's energy on L(3,1),** the opposite of the bosons. So I2-07's
  assumed fermion sign holds in NGE's functional.
  - A 7D Dirac fermion has 8 real degrees of freedom per complex internal component. So per component it shifts the
    energy by 8Δ_F, about −0.83 times a complex scalar's 2Δ_S at a = 0.
- **The record's other kernel** [R].
  - The monolith has an exact per-weight spinor Casimir on L(3,1): "e_s = 1/18, e_v = −4/9 (script 232, re-run). In
    both cases the sector energy is a positive combination of the numbers of twisted fermion and gauge weights" (TOP §4,
    `topology_2026-09-25/TOPOLOGY_AND_BEYOND.md` l.253–258).
  - That is a different functional, half the sum of ω on R × S³/Z₃ (NGE §1.3). There twisted fermions raise the energy,
    as gauge weights do.
  - Which functional governs the sectors is the record's orientation question (X28; ITER_02 referee M6(b)). This
    iteration does not settle it.
- **No zero modes.** Even with zero bulk mass, a 7D Dirac fermion on the round L(3,1) has no 4D zero modes, since
  |μ| ≥ 3/(2R). This differs from periodic fermions on S¹, where the record's 25 Sep Hosotani check found "extra light
  leptons" (`topology_2026-09-25/working/topo_hosotani_z3_run1_output.txt`).

### 2.2 Which fermionic K-types favour W_B [C]

- **The K-types.** Under strict K2 the fermionic K-types have odd SU(4) quadrality and odd 2j_L + 2j_R (H8 NOTE
  §3.1).
  - 288 were enumerated: SU(4) labels with a₁ + a₂ + a₃ ≤ 4, and 2j ≤ 5.
  - Twist counts come from semistandard tableaux. The referee recovered them from Weyl characters [C, ref].
  - Controls: ITER_02's t(A..D) for the 6, 10, 20′, 36 and 60; S3-d's (10̄,3,1) row; NGE's X_L counts.
- **K-types with a doublet.** Every K-type with an SU(2) doublet is fully twisted in A-ω-I or A-I-ω: all 96 such
  K-types, checked by the referee. So light fermions carrying a doublet lower one of those sectors at least as much as
  they lower W_B.
  - The script's check K5 has a vacuous first clause. Its second clause does the check.
- **B-unique K-types.** Sixteen have B-I-I as their unique twist maximum.
  - Their SU(4) parts are the 36, the 36̄, and the 84-dimensional [0,1,3] and [3,1,0]. Those last two are distinct
    from the 84 = [2,0,2], and are called 84′ below.
  - Their SU(2) spins are (1, 3/2), (3/2, 1), (1, 5/2) or (5/2, 1). None carries a doublet.
  - The smallest are (36,3,4) and (36,4,3), of dimension 432.
  - **A larger range** (a₁ + a₂ + a₃ ≤ 6, 2j ≤ 9) has 292 B-unique fermionic K-types [C, ref]. All have both SU(2)
    dimensions ≥ 3, and none has a doublet.
    - The same range has 49 bosonic B-unique K-types, such as (6,3,3). They matter only in the flip.
- **The LP over all 288** adds nothing beyond the existence of one B-unique K-type, which already gives a positive
  direction.

### 2.3 How much content W_B needs at the carriers [C]

- **Base table.** NGE's sector table, standard orientation and unchanged, over the 248 cases (62 of the 66 carriers).
  A-I-I is the minimum in every case.
- **One B-unique K-type added.** n massless 7D Dirac multiplets of a single B-unique K-type, at one loop in NGE's
  functional, with the carriers' couplings and radius held fixed:
  - **One multiplet suffices** in this sense. With n = 1, B-I-I is the global minimum in all 248 cases for 14 of the
    16 K-types. For (36,3,4) and its conjugate it is the minimum in 243 of the 248.
  - **The multiplets needed, worst case:** n_min = 0.22–1.09 at a = 0, and 9.7–48.5 at a = 16 (bulk mass 4/R).
  - **The hardest competitor** is A-ω-I or A-I-ω.
  - **LR-parity pairs are B-unique too** [C, ref]. One multiplet each gives 248 of 248, with worst-case n_min 0.40 for
    (36,3,4) + (36̄,4,3) and 0.36 for (36,3,6) + (36̄,6,3).
  - **At one carrier, by hand** [C, ref]. At the closest carrier, 8Δ_F(2σ/3)² = −0.10303 |V₁| per twisted component.
    There one (36,3,6) puts B-I-I at −51.686 |V₁|, against −50.072 for A-ω-I.
- **Perturbativity** [C, ref; estimate].
  - In B-I-I, SU(2)_R is unbroken. At the first KK level (|μ| = 1.5/R), one multiplet adds an SU(2)_R index of:

    | K-type | index | b_R = (4/3) × index |
    |---|---|---|
    | (36,3,4) | 675 | 900 |
    | (36,4,3) | 360 | 480 |
    | (36,3,6) | 2362.5 | 3150 |
    | (84′,3,6) | 5355 | 7140 |

    Against these, 1/α_R = 4π/g_R² = 42.3 at g_R = 0.545.
  - **The Landau pole.** The one-loop pole of g_R lies at about 2.0, 2.5, 1.6 and 1.6 /R respectively, below the
    second level at 2.5/R. The loop parameter is of order 1 per level, and at a = 16 the 10–50 copies needed make it
    worse.
  - **The dropped energy.** The sector-independent part dropped is not small. For (36,3,4), the multiplet's total
    one-loop energy is −0.75 R⁻⁴ in B-I-I and +6.28 R⁻⁴ in A-I-I, against about −0.69 R⁻⁴ for NGE's whole content in
    A-I-I. So the radion potential would be the multiplet's.
  - H8 NOTE l.549–552 already notes, for towers, that charged states "hit a Landau pole near" the tower scale [R].
  - **So the window is a one-loop statement in a regime the content itself makes non-perturbative.**
- **Illustrative low-rung content.** This is a declaration, not H8's natural content: H8 leaves every rung mass free
  (NOTE l.543–544).
  - **Content:** the family towers' rungs through level 2 (h8_candidates.py, run 3), with the parity partners, all
    massless.
    - Level 0: (4,2,1).
    - Level 1: (20,1,2), (20,3,2).
    - Level 2: (36,2,1), (36,2,3), (60,2,1), (36,4,1), (60,2,3), (60,4,3).
  - **Where it points.** The most-twisted sector is D-I-I: 2608 components against W_B's 2532 for the parity pair. With
    n = 1, 3, 10 or 100 copies, B-I-I is never the minimum (0 of 992 case–copy pairs).
  - **Why.**
    - Most level-2 36 and 60 rungs carry doublets, or tie with another sector.
    - (60,4,3) has no doublet, and its maximum is D-I-I alone (528, against 504 in B-I-I).
    - No B-unique K-type is among the first q's six level-2 rungs. The second q's list is truncated in the H8 log.
- **The Dirac-index K-types** [C] (`s3b_index_ktypes.py`, run 1, 4/4).
  - **The observation.** Eight of the sixteen B-unique K-types have γ + ρ_c in the Weyl orbit of ρ + ϖ₁₆ or ρ + ϖ₁₆̄.
    These are four of the twenty K-types in H8's computed list for I(16), and four of I(16̄)'s twenty (H8
    Proposition 4; `h8_dirac_run1_output.txt` S2).
  - **What kind of K-type they are.** K-types of X ⊗ S: the zero modes of Parthasarathy's D, the canonical mass rule H8
    names, in towers with the 16's infinitesimal character.
    - They are not K-types of the towers X themselves [I]. For a good-range A_q(λ), γ = μ₀ + ρ(l∩p) − ρ(u∩p) lies
      outside μ₀ + ℕ·Δ(u∩p).
  - **The reading matters (referee M4).** I(16) is a signed sum: 12 K-types with sign + and 8 with sign −. All four
    B-unique index K-types of the 16 carry +.
    - **Unsigned** (all 20 with unit weight, as the draft had it): the twist maximum is B-I-ω and B-ω-I, with W_B tenth
      (7428 against 7644). One massless multiplet of each gives a B-I-ω minimum in all 248 cases, for the 16 alone and
      for the vector-like 16 ⊕ 16̄. This is the natural reading for bulk Dirac content: all 20 are zero modes of D, in
      H_D⁺ and H_D⁻ alike, and a 7D Dirac field is vector-like.
    - **The positive half alone**: B-I-I is the unique twist maximum (4200 against 3822). One multiplet each gives a
      B-I-I minimum in 248 of 248 cases, and also for n = 3 and 10 [C, ref].
    - **Signed**: the count is 972 in B-I-I and ≤ 0 in every other sector [C, ref].
      - By [A] (`s3b_p_fixed_vectors.py`), it can be non-zero only where the holonomy fixes no vector of p = (6,2,2):
        A-I-ω, A-ω-I and B-I-I.
      - Adding X69's condition (no fixed vector of V₊) leaves B-I-I alone. As a sector rule, that is the record's X69
        plus trivial SU(2) holonomies. It is CLOSED-BY-RECORD territory, not a new rule.
  - Either reading is declared content, with K-types up to dimension 1400. The perturbativity estimate applies to it
    as well.

### 2.4 Verdict: MODEL-BUILDING

- **First FAIL: C2.** It is energy-based and fails DN (S-ii), which the NG-V5† framing waives, as for I2-07.
- **Also fails: C3.** The K-type that is light, and how many copies, are declared.
  - H8 leaves every rung mass free. Its canonical Parthasarathy-D choice makes the index K-types massless, and those
    point to B-I-ω in the unsigned reading.
  - The content is chosen because it gives W_B.
- **Also fails: C5.** The mechanism is generic Pati–Salam on L(3,1). The bundle supplies the statistics, through
  strict K2, but not the content.
- **Also fails: C11.** The minimum rests on one loop in a regime the content makes non-perturbative (§2.3).
- **Unchecked.**
  - The running that fixes g_R, g₄ and ρ, and the radion potential behind σ. Both are dominated by the multiplet.
  - Left–right parity, if the content is a single K-type and not a parity pair.
  - The odd-dimensional parity anomaly of a single 7D Dirac fermion in a complex representation. Its regularisation
    shifts 7D Chern–Simons levels and adds sector-dependent η-invariant phases. That is the object behind DN §2.5's
    CS-integrality filter (X107, X108) [I].
- **What is new.** Partly anticipated: NGE §0 item 6 and its referee's F1 (i) listed bulk fields in the 6 or 10 "with
  the sign that makes twisting lower the energy" as a window opener. ITER_02 already had the 36 and 60 as R1-violating
  fermions. The new parts:
  1. The first spinor coefficient in NGE's KK functional, distinct from the monolith's e_s in its own functional.
  2. The fermionic B-unique classification: both SU(2)s non-trivial, no doublet.
     - Four of these K-types appear in H8's I(16) list, but none had been considered as bulk content in sector
       energetics.
  3. The one-multiplet size at the carriers, subject to the perturbativity caveat. It qualifies NGE §0 item 9 (X32),
     "The blueprint should not point to bulk fermions as the way past it": that sentence concerns R1-obeying fermions
     such as bulk 16s.
- **The kill condition** was "the fermion sign is the bosonic one, or no such light rungs".
  - The sign is not the bosonic one, in NGE's functional.
  - Light B-unique rungs exist only by declaration, and in a non-perturbative regime. So the second clause is met in
    its natural reading.

## 3. S3-a: bounded quartics on the 126, and the entangled cone point

**Set-up** [R].
- **What ITER_02 left open:** "a bounded, orbit-selecting SO(6,4) quartic on the 126" (§3), and the entangled cone
  point's stabiliser (I2-03; referee S5).
- **The record's analogues.**
  - **The 54′** (P3 C2, `P3_structure.md` l.58–66; X149): every renormalisable SO(6,4)-invariant potential "is
    unbounded below unless c = l2 = 0". In compact SO(10) the 54 does have a PS minimum, but its window "needs l2 > 0,
    exactly the sign that makes the 54′ unbounded".
  - **The adjoint 45** (TJ J.3(b), `RESULTS_2026-09-24_adjoint_parity_tests.md` l.704–708): on the null cone, tr Ω⁴
    takes both signs, so "an SO(6,4)-invariant quartic potential with a tr Ω⁴ term is unbounded".
- **For the 126**, the record "never writes or bounds an SO(6,4)- or Spin(10)-invariant potential on the whole 126"
  (E Q4 (c)).
- **Construction here.** The 126 is the Hodge-star eigenspace that contains D5. Q₂ has signature (66, 60) on it.

**Computed** [C; every number below recomputed independently by the referee].
- **Scripts.**
  - `s3a_quartics.py`, run 4, passes 17/17.
    - Run 1 used the conjugate basis and an incomplete set of contractions.
    - Run 2 was stopped for speed, after its Casimir count.
    - Run 3 failed K2: the eigenvalues were not divided by C(10).
  - `s3a_projectors.py`, run 3, passes 15/15, compact-SO(10) controls included.
    - Run 1 was stopped for speed.
    - Run 2 passed 13/13; run 3 adds the dual certificate.
- **The invariants.** Sym²(126) = 54 ⊕ 1050 ⊕ 2772 ⊕ 4125. The four Casimir eigenvalues are in the ratios
  20 : 36 : 60 : 48 to C(10) = 9, and the dimensions add up to 8001.
  - So there are exactly four independent Hermitian quartics, J_R = ⟨Δ², P_R Δ²⟩_η, with Σ_R J_R = Q₂².
  - The nine contraction invariants of run 1 lie in their span, to 1e-13.
    - They see the 1050 and the 4125 only in the combination 2J₁₀₅₀ + J₄₁₂₅. That is run 1's missing dimension.
  - There are no cubic invariants: 126 ⊗ 126 contains neither the 126 nor the 126̄ [A].
  - There are no (3,1) quartics either. Sym²(126) and 126 ⊗ 126̄ = 1 + 45 + 210 + 770 + 5940 + 8910 share no
    irreducible [A].
  - D5 is pure: J₅₄ = J₁₀₅₀ = J₄₁₂₅ = 0 there, and J₂₇₇₂ = Q₂².
- **Boundedness.**
  - **The certificate.** On the null quadric {Q₂ = 0}, any (2,2) quartic equals its D5-vanishing part
    G = μ·(J₅₄, J₁₀₅₀, J₄₁₂₅).
    - Four null-quadric points have J-vectors with 0 as a strictly positive combination (rank 3; weights 0.284, 0.621,
      0.0077, 0.087). So no G ≠ 0 is ≥ 0 there.
    - The referee's own null-quadric sample gives a certificate too, with smallest weight 0.106.
    - The fractions with J_R < 0 depend on the sample: 29 %, 75 % and 52 % for the 54, the 1050 and the 4125 in the
      script's sample, against 18 %, 55 % and 45 % in the referee's.
  - **Holomorphic quartics** (type (4,0) and its conjugate).
    - They average to zero over the phase Δ → e^{iφ}Δ. So boundedness first needs G ≥ 0 on the null quadric, hence
      G = 0.
    - Their coefficients must then vanish too, because such a quartic cannot vanish on the null quadric [A]. Through
      any null point z = z₊ + z₋ with both η-blocks non-zero, the complex line t ↦ t z₊ + z₋ meets the quadric in the
      circle |t| = 1. A holomorphic polynomial vanishing on that circle vanishes on the whole line, and such lines fill
      an open set.
    - The record has an analogous null-cone lemma (restatement.tex l.391–411; gauge_metric.tex l.419–420).
  - **Result.** Every bounded SO(6,4)-invariant quartic on the 126 is λQ₂². So every bounded renormalisable invariant
    potential of the 126 alone is a function of Q₂: shape-blind on the whole 126, not just on the arena.
- **The Hessian at D5.**
  - **The (2,2) part.** For G ≠ 0, G(D5 + tx) = t² Σ_R μ_R h_R(x) + O(t³).
    - Each h_R is indefinite. Negative/zero/positive eigenvalue counts: 6/111/9 for the 54, 32/61/33 for the 1050,
      52/16/58 for the 4125.
    - No combination is positive semidefinite. The certificate is numerical, with margin 0.80: a positive-definite
      Z = 1 + Σ α_R h_R, with α = (−0.0719, 0.0056, −0.0019) and λ_min(Z) = 0.80, has tr(Z h_R) = 0 for all three R,
      to 1e-16.
    - Any positive-semidefinite combination would then have tr(Z·) = 0, and so would vanish.
    - The grid value of λ_min that run 2 printed was normalised by the largest matrix entry, which is basis-dependent
      (−0.044 in this basis, −0.156 in the referee's). It is not quoted further; the dual certificate is the evidence.
  - **The holomorphic part.** Every holomorphic quartic vanishes to second order at D5 [A, ref].
    - Under the centre U(1)_X of u(3,2), D5 has charge −10. The 126's charges run over {−10, −6, −2, 2, 6}, so
      f(D5, D5, x, x) needs q + q′ = 20, beyond the maximum of 12.
    - Numerically, I₄/Q₂² is 0 at D5, at the S-invertible decuplet and at the entangled point, and 2.5 at the real
      sextet. At D5 + tx the t² coefficient is ≤ 4e-14 [C, ref].
    - So holomorphic-only quartics enter at third order, which also excludes a minimum. They are unbounded in any case.
  - **So D5 is a saddle of F/Q₂²** for every quartic with G ≠ 0.
- **The control: compact SO(10).** The same code with η = 1:
  - every h_R is positive semidefinite;
  - a positive-semidefinite combination exists, and no dual certificate does (λ_min(Z) = −0.089);
  - the sampled J_R are all ≥ 0.

  So in SO(10), D5 (the SU(5) singlet) is selected when λ₂₇₇₂ < min(λ₅₄, λ₁₀₅₀, λ₄₁₂₅). That condition is sufficient,
  not shown to be necessary.
  - For the 54 it is not even locally necessary. In SO(10), h₅₄ vanishes on the 11-dimensional common kernel of h₁₀₅₀
    and h₄₁₂₅ [C, ref].

  The (6,4) signature is what forbids the selection.
- **The representatives.** All four orbits are closed (the noncompact moment map vanishes). J_R is quoted as J_R/Q₂².

  | representative | so(6,4) stabiliser | PS | Q₂ | J₅₄ | J₁₀₅₀ | J₄₁₂₅ | J₂₇₇₂ |
  |---|---|---|---|---|---|---|---|
  | D5 | 24, su(3,2) | 12 | 32 | 0 | 0 | 0 | 1 |
  | entangled cone point | 21, so(4,3) | 9 | 3.5 | 0.0286 | 0.2857 | 0 | 0.6857 |
  | decuplet, S invertible | 12 | 12 | 16 | 0 | 0 | 0.3333 | 0.6667 |
  | real sextet | 20, so(5) ⊕ so(1,4) | 16 | 2 | 0.0714 | 0 | 0.5952 | 0.3333 |

- **The entangled cone point.** Here w = c₁⊗u₁ + c₂⊗u₂ is maximally entangled; this is the record's "rank-one entangled
  w w^T" of s6, with PS stabiliser 9.
  - Its orbit is closed, and its so(6,4) stabiliser has dimension 21 [C].
  - **It is so(4,3)** [C, ref]. Its Killing form has signature (+12, −9), [h,h] = h, and the commutant of ad h on h_C
    is 1-dimensional, so it is absolutely simple with a 9-dimensional maximal compact: B3 split or C3 split.
    - On R¹⁰ it has two fixed vectors and a 5-dimensional commutant, so 10 = 8 + 1 + 1.
    - sp(6,R) has no 8-dimensional irreducible, so h = so(4,3), acting on the 8 by its spinor representation:
      spin(4,3) ⊂ so(4,4) ⊂ so(6,4).
  - **The compact analogue is spin(7)** (on 8 + 1 + 1) [C, ref].
  - **Control:** the same test gives D5 dimension 24 and Killing signature (+12, −12), simple: su(3,2).
- **D5 is the closed-orbit maximum** [A].
  - Closed-orbit stabilisers are reductive.
  - The reductive subalgebras of so(10,C) of dimension above 24 lie in so(9), so(8) ⊕ so(2) or gl(5), following
    Dynkin's maximal subalgebras of D5. None of them fixes a vector of 126 ⊕ 126̄.
  - Among the real forms of sl(5,C), only su(3,2) embeds in so(6,4).
  - So D5's orbit is the only closed orbit with a 24-dimensional stabiliser, up to positive scaling. (Q₂ changes with
    scale, so rD5 lies on a different orbit.)
  - The order is D5 24 > entangled 21 > real sextet 20 > S-invertible decuplet 12.
- **Beyond degree 4** [I].
  - In principle, sums of squares of invariant differences select a finite union of closed orbits. For a real
    non-compact group, invariants separate closed orbits only up to finitely many (Richardson–Slodowy) [L]. But they
    do so only through a declared potential with many terms.
  - The lowest candidates leave vacuum sets of codimension at most 4, containing far more than D5's orbit: |I₄|² at
    degree 8, or the squares of the J_R. The indefinite forms let J_R vanish off the pure locus.

**Verdict: CLOSED-NEW.**
- **First FAIL: C2″, insufficient.**
  - The bounded quartics are functions of Q₂, so they give D5 and every competitor the same F/Q₂².
  - The unbounded ones make D5 a saddle.
- **Also fails: C3.** An SO(6,4)-symmetric potential is unprotected once only PS is gauged (H9N §5(c), as for I2-03).
- **The kill condition is met:** there is no orbit-selecting bounded quartic. The other clause holds: D5 is the
  closed-orbit maximum.
- **What it adds.** P3 C2 (the 54′) and TJ J.3(b) (the 45) now have a counterpart for the 126, in sharper form.
  - **What is new:** the classification of bounded quartics on the 126 alone (only λQ₂²), and the D5 saddle.
  - **What it means.** The fibre group's isotropy favours D5 among closed orbits (I2-03), but no bounded renormalisable
    SO(6,4)-invariant potential of the 126 can realise that preference. The signature the record uses to derive the
    kinematics is what forbids it. Compact SO(10), which lacks that signature, allows the selection.
  - **Not examined:** multi-field invariant potentials, such as the 126 with the 45, 54′ or 210.

## 4. The cards

| ID | idea | door / lever | first FAIL | also fails | verdict |
|---|---|---|---|---|---|
| I3-01 | S3-d: flipped orientation plus bulk 10s (lone, LR pair, DN's trio) | H22† (NG-V5†) / W_B | C2 (A-I-I in the computed orientation, every content) | C3 (the flip is an input, X28; in it the LR pair gives B-I-I minima for a ≤ 1) | CLOSED-NEW |
| I3-02 | S3-b: bulk genuine fermions in a B-unique K-type | H22† (NG-V5†) / strict K2's statistics | C2 (energy-based; S-ii, waived by the NG-V5† framing) | C3 (light content declared; H8 masses free), C5, C11 (non-perturbative content) | MODEL-BUILDING |
| I3-03 | S3-a: a bounded SO(6,4) quartic on the 126 selecting D5 | H13 / fibre group | C2″ (insufficient: bounded quartics are λQ₂²; others make D5 a saddle) | C3 (unprotected; H9N §5(c)) | CLOSED-NEW |

## 5. Lessons

1. **A renormalisable SO(6,4)-invariant potential of the 126 alone cannot select an orbit.**
   - The indefinite invariant form makes every orbit-sensitive quartic unbounded below on the null quadric. The same
     pattern holds for the 54′ (P3 C2) and the adjoint 45 (TJ J.3(b)).
   - The (6,4) signature the record uses to derive the kinematics is what forbids this simplest dynamic use of the
     group.
   - Multi-field potentials were not examined.
2. **Sector energetics can select W_B, in NGE's functional and its computed orientation,** but only with declared
   content: genuine fermions in R1-violating K-types with both SU(2)s non-trivial.
   - That content makes the theory non-perturbative within the first KK interval.
   - The record's own candidates for light content point elsewhere:
     - illustrative low rungs of H8's family towers point to D-I-I;
     - the unsigned index K-types point to B-I-ω;
     - only their positive half points to W_B, and then by a declared reading.
3. **The flipped orientation does help, but only as bookkeeping.** With LR-complete light bulk 10s it reproduces DN
   §3.4's window at the carriers. Under strict K2 those 10s are bosons, and their computed sign is the standard one,
   where A-I-I wins.
4. **Which one-loop functional governs the sectors is the record's open input (X28).**
   - NGE's KK functional gives fermions and bosons opposite twist signs.
   - The monolith's lens functional gives them the same sign.
5. **Hygiene.**
   - Four scripts failed on first runs: two imports, the tableau routine, the basis sign.
   - Two checks were mislabelled: highest weights, and a normalisation.
   - Every run log is kept.
   - A dual certificate replaced a grid bound wherever a claim of absence rests on optimisation.
   - The referee's other-method recomputations confirmed every number. Its corrections were to conclusions: reading,
     scope, perturbativity and the record's other kernel.

## 6. Seeds for iteration 4

| seed | question | cost | kill condition |
|---|---|---|---|
| O13 | the exchange-sign atlas | about a day | unchanged |
| O14 | CSDR over N; KK content beyond C₃ (C₅, 126-valued harmonics) | days | weaker after E Q3 for C₃ |

- **Retired:** S3-a, S3-b and S3-d, all answered here.
- **Not recommended: S4-a**, making I3-02 self-consistent at the carriers (running, radion, condensate-dependent
  masses, LR parity, the parity anomaly).
  - Its first kill condition would be perturbativity up to a few /R, and on the referee's estimate it fails there.
  - It would in any case complete a declared-content model, not derive the bit.
- **The flip's LR-complete window** (§1) is recorded as an observation, not a seed, since the flip is not a content.
- **Iteration 4 would need fresh cards.** The standing record seeds are O13 and O14.

## 7. Referee and dispositions

Referee: `working/referee_iter03.txt` (17 Oct). Scripts and logs are in `working/referee_iter03_checks/`. It found 4
MUST-FIX, 9 SHOULD-FIX and 11 MINOR items, and recomputed every number by other methods: heat-kernel images, Weyl
characters, an independent construction of the 126, and the stabiliser algebras. All items were accepted.

| item | disposition |
|---|---|
| M1, S3-d parity-incomplete | Accepted. The LR-complete pair and DN's trio added (§1). The verdict rests on the computed orientation (A-I-I for every content); the flip's window recorded (182/248 at a = 0); lesson 3 rewritten. |
| M2, perturbativity | Accepted. "At one loop in NGE's functional, couplings and radius held fixed" throughout. The Landau-pole estimate and the dropped sector-independent energy added (§2.3). C11 added to I3-02. S4-a not recommended. |
| M3, the record's spinor kernel | Accepted. The monolith's e_s = 1/18 (TOP §4, script 232) quoted, in its own functional, where twisted fermions raise the energy. The claims are scoped to NGE's functional; the X28 question is stated as open (§2.1, lesson 4). |
| M4, the index reading | Accepted. The unsigned, positive-half and signed readings are all reported, with why the unsigned one is natural for Dirac content. Added: the signed count's support (p-fixed vectors, `s3b_p_fixed_vectors.py`) reduces to X69 plus trivial SU(2) holonomies. |
| S1, holomorphic terms | Accepted. The (3,1) clause replaced by the representation-theory reason; the (4,0) argument stated via circles on lines, with the record's null-cone lemma cited; holomorphic quartics' second-order vanishing at D5 added; "numerical dual certificate, margin 0.80". |
| S2, compact control | Accepted. "Sufficient", with the 54's local counterexample. |
| S3, scope and precedent | Accepted. "On the 126 alone"; TJ J.3(b) cited beside P3 C2; the new parts and the unexamined multi-field case stated. |
| S4, the entangled point | Accepted. so(4,3) and spin(7) are now computed statements, with the referee's evidence. |
| S5, novelty wording | Accepted. The anticipations (NGE §0 item 6, F1 (i), ITER_02's table, H8's I(16) list) are cited, and the new parts listed. |
| S6, consistency of the bulk content | Accepted. LR parity and the parity anomaly added to "Unchecked"; the parity-pair numbers quoted. |
| S7, "natural H8 content" | Accepted. Renamed "illustrative low-rung content"; the (60,4,3) "why" corrected; Parthasarathy's D linked to the index K-types. |
| S8, 62 of 66 carriers | Accepted. Stated, with the referee's 66-carrier checks. |
| S9, seeds | Accepted. S4-a not recommended; the flip's window recorded in §1, not as a seed. |
| m1 | Accepted. The basis-dependent grid number is not quoted further; the dual certificate is the evidence. |
| m2 | Accepted. Sample dependence stated, with both samples. |
| m3 | Accepted. The larger range (292 fermionic B-unique, none with a doublet; 49 bosonic) added. |
| m4 | Accepted. 84′ defined. |
| m5 | Accepted. K5's vacuous clause noted (§2.2); the check holds through its second clause. The script is not edited after the run. |
| m6 | Accepted. Tagged [I], with the referee's reason. |
| m7 | Accepted. Dynkin cited; "up to positive scaling". |
| m8 | Accepted. "A finite union of closed orbits". |
| m9 | Accepted. s3b_fermion_scan run 1 named. |
| m10 | Done with this iteration's ledger and README update. |
| m11 | Accepted. The LP's redundancy stated. |
