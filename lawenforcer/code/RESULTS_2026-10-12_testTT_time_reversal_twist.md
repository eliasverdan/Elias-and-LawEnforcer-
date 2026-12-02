# Test TT: the time-reversal twist. Does the time direction's discrete footprint add anything beyond parity? Frozen protocol (12 October 2026)

*Written at the author's request of 12 Oct 2026 ("do the scoping note first, then the T-twist check"). Scoping note:
`notes/time_direction_scoping_2026-10-12/NOTE.md`.*
- *The author's instruction is taken as the approval to freeze and run.*
- *Refereed before the freeze (12 Oct; `notes/test_tt_2026-10-12/referee_2026-10-12.txt`). Must-fix M1–M6 and
  should-fix S1–S6 were adopted in the text marked "referee"; S7–S9 concern the scoping note. The script was revised to
  match (dry runs 2 and 3).*
- *Everything above the marker line at the end is frozen. Results are appended below it. Deviations are recorded
  there as deviations, and the verdict under the frozen rules is always reported first.*

## 0. Purpose, rules and inputs

### 0.1 The question

The naturality theorem of 12 Oct (`notes/lorentzian_naturality_2026-10-12/NOTE.md`, Lemma 1) leaves the Lorentz group
one way to reach a compact internal group: through its four components {1, P, T, PT}.

What the record already has [R: `notes/missing_ingredients_2026-09-22/working/P3_structure.md` F7,
`working/stage2/p3_parity_lr.py`; Test LR in `RESULTS_2026-09-24_adjoint_parity_tests.md`; DIP §D3]:
- On the fibre V = Sym²T*, PT = −1 acts trivially. P and T have the same image τ: +1 on V₊, and (−,−,−,+) on V₋
  (shifts, conformal).
- The Pin lift P̂ = γ₆γ₇γ₈ commutes with SU(4) and swaps SU(2)_L and SU(2)_R. On the total space Cl(7,7) it maps
  (2,16) to (2̄,16̄): the left–right parity of the LR model.
- The 22 Sep check also found that a linear lift of T commutes with the total chirality.
- Parity can be an exact symmetry broken spontaneously. It does not solve strong CP: the complex Φ–Σ mixing through
  ⟨Δ_R⟩ is parity-allowed, so θ̄ = O(1) at tree level.

What is not in the record:
1. **Antiunitarity** (referee M6). Physical time reversal is antiunitary on Fock space.
   - On the Majorana–Weyl field, the geometric time reflection acts by the real-linear map ψ(x) ↦ T_lin ψ(T_n x).
     T_lin commutes with J and with γ_tot, and on J-real spinors T_lin = T_lin∘J.
   - The antiunitary implementation of this map acts on one-particle states by 𝒯 := T_lin∘J: in a Majorana basis
     J = K, and an antiunitary T with TψT⁻¹ = Mψ acts on wavefunctions by M⁻¹K. So there is one geometric T, not a
     choice.
   - An antiunitary symmetry is charge-preserving ("T") if it commutes with the Hermitian charges, and
     charge-conjugating ("CT") if it anticommutes with them (Witten, RMP 88 (2016) 035001, §4.7; CRT in §1.2 fn. 1
     and §2.1.1 fn. 6). Read with anti-Hermitian generators, the criterion inverts.
   - What does 𝒯 do to the internal quantum numbers?
2. **Which T.** Is the geometric T the charge-preserving T of particle physics?
3. **Consequences.** Does the geometric T act differently from P on the D5 datum, on θ̄, or on what the cosmological
   arrow of time can select?

**Hand derivation, made before this protocol.** Let T_lin = γ₀·γ₁₀γ₁₁γ₁₂ (total-space indices), P_lin =
γ₁γ₂γ₃·γ₁₀γ₁₁γ₁₂ and Θ_lin = γ₀γ₁γ₂γ₃.
- Then P_lin·T_lin = Θ_lin.
- So with 𝒯 := T_lin∘J and Θ := Θ_lin∘J (the CPT operator), 𝒫𝒯 = Θ.
- By the CPT theorem, a Lagrangian is then 𝒯-invariant iff it is 𝒫-invariant.

A scratch prototype (not a record) confirmed these identities before the protocol was written. **Blindness is not
claimed.** The test certifies the identities exactly in the record's own bases, and records their consequences. The
referee showed that the main identities are forced by counting gamma parities (section 3, Reachability): the run
certifies bookkeeping, not an empirical finding.

### 0.2 Premises (declared; not tested)

- **P-KIN.** The Lorentz group acts on the internal fibre through ρ: O(1,3) → O(V, G₋½), ρ(A)h = AᵀhA (the kinematic
  identification; a right action, ρ(AB) = ρ(B)ρ(A), which is harmless for every statement here: referee S6).
  - In the separated reading (restatement cor:separate), this is a *choice* of internal realisation of P and T: the
    one the time direction itself suggests.
  - The test screens this choice and no other.
- **P-MW.** The fermions are the Majorana–Weyl content of the total-space Clifford module of Cl(7,7) = Cl(1,3) ⊗̂
  Cl(6,4) on ℂ¹²⁸ [R: F7; Reading A's Majorana–Weyl repair]. The real structure J may be of either class (ε = ±1
  below). C_R = γ_tot·C_I, so the two classes agree on the Weyl content (referee N1).
- **P-CPT.** The CPT theorem: every local, Lorentz-invariant, Hermitian Lagrangian on that content is invariant under
  Θ = Θ_lin∘J.
- **P-LAB.** The record's labels, in the fibre basis of `scripts/fst_check2.py`:
  - χ₊ = +1 on the 4 and −1 on the 4̄; χ₋ = +1 on 2_L and −1 on 2_R; γ_F = χ₊χ₋.
  - So (4,2,1) = {χ₊ = +1, χ₋ = +1} and (4̄,1,2) = {χ₊ = −1, χ₋ = −1} in the 16.
  - The shifts are fibre directions 6, 7, 8, and the conformal direction is 9 (the record's adapted basis and Test LR's
    P̂).
  - The labels enter the statements only symmetrically.

### 0.3 Rules

1. **Freezing.** As in Tests DH and VH:
   - the sha256 of the bytes up to and including the marker text;
   - the file is LF and is never re-saved;
   - results are appended in binary mode.
2. **Script.** `scripts/tt_check.py`.
   - It refuses a real run until EXPECTED_SHA is set; that guard runs before any file is opened. The prefix-hash check
     runs after the run's log is created, as in `dh_check.py`, so a wrong prefix leaves an ABORT log and uses up a run
     number (referee S5).
   - Cards TT0–TT4 and TT7 are exact:
     - Clifford elements are signed-permutation-times-phase (monomial) matrices over ℤ[i], multiplied exactly;
     - the bosonic card TT1 uses Fraction.
   - TT5 and TT5b are numerical. TT5 uses the record's own method (an SVD rank at the record's tolerance 1e-8, as in
     `scripts/fst_check3.py`). The record's definitions (`fst_check.py`, `fst_check2.py`, `fst_check3.py`) are
     re-implemented verbatim, not imported (importing writes `fst_state.npy`).
   - Interpreter: the Codex 3.12 runtime with its numpy.
3. **Records.**
   - `results/tt_check_runN_output.txt` and `.json`.
   - Dry runs (TT_DRY=1) write to `notes/test_tt_2026-10-12/dry/`.
   - A crash counts as INVALID, and its log is kept.

## 1. Objects

- **Bosonic (TT1).**
  - η = diag(1,−1,−1,−1), and V = Sym²ℝ⁴ in the coordinates h_ab (a ≤ b).
  - G₋½(h,k) = tr(η⁻¹hη⁻¹k) − ½ tr(η⁻¹h) tr(η⁻¹k).
  - T_n = diag(−1,1,1,1), P = diag(1,−1,−1,−1), τ = ρ(T_n).
  - Trace reversal t(h) = h − ½ tr(η⁻¹h) η. The record's observer polarisation is R = τ∘t, written "R = τ∘T" in
    `notes/cosmology_2026-10-10/BRAINSTORM.md`, where T means trace reversal.
  - Samples:
    - the rotation in the (1,2) plane with (cos, sin) = (3/5, 4/5);
    - the Cayley rotation (1 − S)⁻¹(1 + S) of the spatial antisymmetric S with S₁₂ = 1/2, S₁₃ = −1/3, S₂₃ = 1/5;
    - the boost in the (0,1) plane with (cosh, sinh) = (5/4, 3/4);
    - −1.
  - The so(1,3) generators: three rotations and three boosts (the X with Xᵀη + ηX = 0), with dρ(X)h = Xᵀh + hX.
- **Fermionic (TT2–TT4, TT7).**
  - Fibre: the record's Γ₀…Γ₉ on ℂ³² (`fst_check2.py`: g6 ⊗ 1₄, then χ₆ ⊗ g4).
  - Base: the record's Jordan–Wigner Cl(1,3) with signature (+,−,−,−) on ℂ⁴ (`p3_parity_lr.py`), with chirality γ_b.
  - Total space: G₀…G₃ = gb ⊗ 1₃₂ and G₄₊ₐ = γ_b ⊗ Γ_a, giving Cl(7,7) on ℂ¹²⁸.
  - Gradings: γ_base = γ_b ⊗ 1, γ_F = 1 ⊗ (χ₊χ₋), and the total chirality γ_tot (the normalised product of all 14
    gammas).
  - Real structures J = C∘conj, two classes:
    - C_I, the product of the imaginary gammas (ε = +1);
    - C_R, the product of the real gammas (ε = −1);
    - both satisfying C conj(G_a) C⁻¹ = ε G_a for all a.
  - The su(4) Cartan: H_k = G₄₊₂ₖG₅₊₂ₖ (k = 0, 1, 2), diagonal in this basis.
  - ω = G₄G₅G₆G₇G₈G₉, the V₊ volume element: central in Spin(6), and equal to exp(3πi(B−L)/2) up to sign.
- **Finite (TT5).**
  - The record's A_F = Cl⁰(V₊) ⊕ Cl⁰(V₋) in the CC representation, with the finite real structure (the record's
    rs[+1]).
  - The Majorana lines l_Segre and l_rank2, the Dirac block D_dir (seed 1), and the first-order equalizer, all exactly
    as in `fst_check3.py`.
  - P̂ = Γ₆Γ₇Γ₈, and U_T D U_T⁻¹ := P̂ C conj(D) C⁻¹ P̂⁻¹ with the record's C = rs[+1].
  - Which J (referee M4).
    - rs[+1] is the fibre factor of the total class C_R. The class C_I has the fibre factor rs[−1] = iγ_F·rs[+1].
    - With rs[+1], U_T D U_T⁻¹ is the internal part of 𝒯 acting on the Yukawa term γ_b ⊗ D. In the C_I class it is
      −P̂DP̂⁻¹ for the (γ_F-odd) record operators. Equalizer dimensions and commutants do not see this sign.
    - For J-real D, U_T D U_T⁻¹ = P̂DP̂⁻¹ identically, so TT5 is a control of the record's construction, not a test.

## 2. Checks

| check | content | pass condition |
|---|---|---|
| TT0 | integrity: prefix, runtime; the Clifford relations of Cl(6,4), Cl(1,3) and Cl(7,7) exactly; γ_b, χ₊, χ₋, γ_F diagonal with square 1; γ_tot² = 1 with a real normalisation; for both J classes: uniform ε, J² = +1, J commutes with γ_tot and anticommutes with γ_base and with γ_F | all exact |
| TT1 | bosonic footprint (exact, n = 4): (a) G₋½ has inertia (6,4); (b) ρ(−1) = 1 and ρ(P) = ρ(T_n) [record control]; (c) R² = 1, R ∈ O(G₋½), and G₋½(h, Rh) = Σ_ab h_ab² on the whole unit basis (the record's Frobenius statement); the −1 eigenspace of R is spanned by the shifts h₀ᵢ and η; (d) ρ(A) commutes with R for A ∈ {both rotations, P, T_n, −1}, with (det on V₊, det on V₋) = (1,1) for the rotations and −1, and (1,−1) for P and T_n; (e) the boost does not commute with R; (f) R dρ(X) R = dρ(T_nXT_n) for all six generators: the rotations commute with R, so ρ(so(3)) ⊂ so(6)⊕so(4), and the boosts anticommute, so ρ(boosts) lie in the non-compact (6,4) block | all exact |
| TT2 | the geometric time reversal 𝒯 = T_lin∘J, for both J classes (exact): (a) 𝒯 commutes with γ_tot and with J; (b) 𝒯 commutes with γ_base and γ_F, and maps every basis vector of {γ_base = +1, χ₊ = +1, χ₋ = +1} into {γ_base = +1, χ₊ = −1, χ₋ = −1}, with the Hermitian su(4) charges q_k = −iH_k reversed on the whole module (equivalently, 𝒯 commutes with H_k); (c) P_lin·T_lin = ±Θ_lin (the hand derivation gives +; the sign is a convention of the lifts and is recorded); (d) Θ maps that set into {γ_base = −1, χ₊ = −1, χ₋ = +1} (CPT: conjugate representation, opposite chirality, no left–right swap), and P_lin maps it into {γ_base = −1, χ₊ = +1, χ₋ = −1} (the left–right parity of 22 Sep) | all exact |
| TT3 | which antiunitary time reversals exist (exact, both J classes): for L = G₀·Φ with Φ ∈ {1, F = G₁₀G₁₁G₁₂, G₄₊ₖ (k = 0…5), G₄₊ₖF}, record whether L∘J commutes with γ_tot and γ_base, and where it sends {γ_base = +1, χ₊ = +1, χ₋ = +1}. Expected: Φ = 1 and Φ = G₄₊ₖF leave the Majorana–Weyl content; Φ = F gives 𝒯, which reverses all three Hermitian Cartan charges q_k (charge-conjugating); Φ = G₄₊ₖ gives a representation-preserving T ((4,2,1) → (4,2,1)), charge-preserving only up to an SU(4) Weyl element: it keeps the q_k of the plane containing k and reverses the other two, so G₀G₄∘J exchanges the lepton with one colour (referee M3). An exactly charge-preserving representative of the same class (det −1 on V₊) is G₀G₄G₆G₈∘J, with one V₊ reflection per Cartan plane: it keeps the Majorana–Weyl content, γ_base and every q_k. Of these fibre factors only 1 and F lift elements of ρ(O(1)×O(3)) (TT1(d)); a factor with an odd number of V₊ gammas lifts an element with det −1 on V₊, which TT1 excludes | the expected pattern holds, F reverses every q_k, and G₀G₄G₆G₈∘J keeps every q_k |
| TT4 | Kramers signs of the chosen representatives (exact, both J classes; not gauge-invariant, referee S2): 𝒯² = −1; ω² = −1; 𝒯ω = ω𝒯 and (𝒯ω)² = +1; for the representation-preserving 𝒯₄ = G₀G₄∘J: 𝒯₄² = −1, 𝒯₄ω = −ω𝒯₄ and (𝒯₄ω)² = −1; (G₀G₄G₆G₈∘J)² is recorded | recorded (informative) |
| TT5 | D5 and the left–right bit (numerical, the record's method; a control of the record's construction, not a test: see section 1, Finite): the equalizer dimension of D_Segre and D_rank2 is (24, 13) [record control]; the same for P̂DP̂⁻¹ and for U_T D U_T⁻¹; max\|U_T D U_T⁻¹ − P̂DP̂⁻¹\| < 1e-12 for D_Segre, D_rank2 and D_dir; D_Segre commutes with su(2)_L and its U_T-image commutes with su(2)_R (residuals < 1e-10) | all hold |
| TT5b | which J (numerical; referee M4): rs[−1] = ±iγ_F·rs[+1] and (J_F⁻)² = −1; with rs[−1], U_T D U_T⁻¹ = −P̂DP̂⁻¹ for the three record operators; and, for both total J classes, the signs σ_T, σ_P, σ_Θ of the Yukawa term γ_b ⊗ D under 𝒯, P_lin and Θ, relative to γ_b ⊗ P̂DP̂⁻¹ (for 𝒯 and P_lin) or to γ_b ⊗ D (for Θ), with σ_T = σ_Θσ_P | recorded (informative) |
| TT6 | strong CP [derived, not computed]: if TT2(c) passes, 𝒯 acts on every Lagrangian as 𝒫⁻¹Θ, and its internal part acts on J-real Dirac operators as ±P̂(·)P̂⁻¹; the sign is fixed by the J class, and the invariance signs obey σ_T = σ_Θσ_P (TT5b). The conclusion rests on TT2(c) and the CPT theorem alone. So DIP's reality rule (§D3: an operator containing Δ_R maps to one containing Δ_L, so c_L = c_R* and c_R may be complex) holds for 𝒯, and DIP's strong-CP result carries over (B5: A10 NOT FORCED; S3(d) FAILS under V-PQ; §D3: θ̄ generically O(1) at tree level) (referee M4, S3) | TT2(c) passes |
| TT7 | the arrow of time (exact): the signs under (𝒫, 𝒯, Θ) of (i) Q_{B−L} ∝ i(H₀ + H₁ + H₂), the u(1) of U(3) ⊂ SO(6), as a Hermitian charge; (ii) the left–right label χ₋; (iii) γ_F. Expected (+,−,−), (−,−,+), (−,+,−). An expanding FRW background is invariant under 𝒫 and not under 𝒯 or Θ [asserted, standard]. If the Lagrangian and the initial state are 𝒫-invariant, Curie's principle lets the background bias only 𝒫-even quantities. The arrow (the sign of H, 𝒯-odd) is needed only for 𝒫-even, 𝒯-odd quantities such as the B−L density, which also needs C and CP violation; 𝒫 allows that. The background cannot bias the left–right label (𝒫-odd). D5's two shapes are each 𝒫- and 𝒯-even (TT5), so the sign of H cannot choose between them. The 𝒯-even features of the background (H², R, temperature) are not constrained by this argument (referee M5) | recorded (informative) |

**Completeness** (referee S1; proven).
- det|V± ∘ ρ is a continuous homomorphism on O(1)×O(3). Its four components are represented by 1, P, T_n and −1, so
  TT1(d)'s samples decide it (the rotation samples are redundant).
- ρ(A) commutes with R iff A ∈ O(1)×O(3). Since R = τ∘t and t commutes with ρ, the condition is T_nAT_n = ±A, and
  T_nAT_n = −A is impossible for a Lorentz A.
- Hence no element of ρ(O(1,3)) that preserves the Pati–Salam splitting has a lift with an odd number of V₊ gammas.
- TT3's fibre factors 1, F, G₄₊ₖ and G₄₊ₖF represent the four components of O(6)×O(4) = Stab(R). So the enumeration
  is complete modulo Spin(6)×Spin(4) and signs, for internal factors in Pin(6)×Pin(4); factors outside Pin(6)×Pin(4)
  do not normalise Pati–Salam.

## 3. Decision rules

- **Order** (referee M2). Exits are evaluated in this order, and the first that applies is the verdict: INVALID, EXIT O,
  EXIT S, EXIT D, EXIT N, EXIT X.
- **INVALID** if TT0 fails, or if a record control fails: TT1(b), or TT5's (24, 13) for the original lines.
- **EXIT N: NOTHING NEW. THE GEOMETRIC TIME REVERSAL IS PARITY TIMES CPT.** This exit applies if TT1(a) and (c)–(f), TT2,
  TT3 and TT5 all pass. Reading:
  - Imposing the geometric T is the same as imposing the left–right parity, given CPT.
  - The geometric T is charge-conjugating ("CT" in particle-physics language). The charge-preserving T of the
    Standard Model is not geometric: it needs a reflection of V₊ (det −1 on V₊), such as G₀G₄G₆G₈∘J.
  - T does not see D5, and it flips the left–right bit exactly as P does.
  - Strong CP stays as in DIP.
  - If the geometric parity is imposed, the arrow of time can bias a 𝒫-even, 𝒯-odd charge (B−L type) and never the
    left–right bit. It cannot choose D5, but this argument does not exclude the 𝒯-even features of the expansion.
- **EXIT S: THE GEOMETRIC T IS A GENERALISED PARITY.** This exit applies if TT2(c) fails with P_lin·T_lin = U₀Θ_lin for
  an internal U₀ ∉ {±1}. (Unreachable: see Reachability.)
- **EXIT D: T SEES D5.** This exit applies if the TT5 dimensions differ between the P̂- and U_T-images. (Unreachable: see
  Reachability.)
- **EXIT O: OBSTRUCTED.** This exit applies if TT2(a) or (b) fails for both J classes: the geometric time reflection
  cannot act on the Majorana–Weyl content. (Unreachable: see
  Reachability.)
- **EXIT X: FAILS AS STATED.** Any failure not covered above: TT1(a) or (c)–(f); any part of TT2 when EXIT O and EXIT S
  do not apply; TT3; the TT5 residuals.
- **Reachability** (referee M1). EXIT S, EXIT D and EXIT O cannot occur unless the arithmetic or the labels are wrong.
  - F² = +1 makes P_lin·T_lin·Θ_lin⁻¹ = ±1 identically.
  - TT2(a)–(b) follow from TT0 by counting gamma parities.
  - For J_F-real D, which includes every record operator, U_T D U_T⁻¹ = P̂DP̂⁻¹ as matrices. P̂ normalises π_CC(A_F)
    and commutes with J_F, so no equalizer dimension can change.

  These exits are kept only as guards against coding errors. The run certifies the bookkeeping (lifts, labels, signs
  and record controls); EXIT N is not an empirical finding.
- **Rails.**
  - Never write that the time direction sources the gauge fields or the vacuum, or that T selects D5.
  - The test concerns only the geometric realisation of P and T (P-KIN).
  - The separated reading and Corollary F of the naturality note stand.
  - The ledger count under Gates 588/603 is unchanged.

## 4. Stated priors

- EXIT N about 99 %; EXIT X or INVALID about 1 % (a coding or labelling error); EXIT S, D or O 0 % (see
  Reachability) (referee M1).

## 5. Implementation

- **`scripts/tt_check.py`:**
  - guard and records;
  - monomial ℤ[i] Clifford arithmetic and Fraction linear algebra;
  - the record's finite objects re-implemented;
  - TT0, TT1, TT2, TT3, TT4, TT7, TT5 and TT5b in that order, then TT6 (derived);
  - decision.

(Results follow below; nothing above this line was edited after the run.)


## Freeze record (appended 12 October 2026, at freezing)

- **Prefix sha256** (up to and including the marker text): `ca77fdb41250f0ae76fe517c3d604375319fe95931b027a467ffbd4dd26ed776`.
- **Approval.** Frozen on the author's instruction ("do the scoping note first, then the T-twist check", 12 Oct).
  Refereed before the freeze; the report and its disposition are in `notes/test_tt_2026-10-12/referee_2026-10-12.txt`.
- **Start-up check.** `scripts/tt_check.py` (EXPECTED_SHA) refuses a real run on any other prefix.
- **Interpreter:** the Codex 3.12 runtime with its numpy.


## Results: Test TT (run 1, 12 October 2026)

- **Script:** `scripts/tt_check.py` (sha256 dce626cb...). The prefix check passed (ca77fdb4... = EXPECTED_SHA). Codex 3.12.14
  runtime with numpy 2.3.5.
- **Records:** `results/tt_check_run1.json`, `results/tt_check_run1_output.txt`.
- **Checks:** TT0, TT1b, TT1, TT2, TT3, TT5ctrl and TT5 PASS. TT4 and TT7 are recorded and came out as expected; TT5b is
  recorded; TT6 holds. No failure line.

**VERDICT: EXIT N. NOTHING NEW: THE GEOMETRIC TIME REVERSAL IS PARITY TIMES CPT.**

What the run certifies, exactly in the record's bases and for both real-structure classes:

| question (section 0.1) | answer | card |
|---|---|---|
| 1. what the antiunitary geometric T does | It keeps both chiralities and the Majorana–Weyl content. It sends (4,2,1)_L to (4̄,1,2)_L and reverses every Hermitian su(4) charge: it is charge-conjugating ("CT") | TT2(a), (b) |
| 2. which T | Not the Standard Model's charge-preserving T. That T needs a reflection of V₊ (det −1 on V₊; G₀G₄G₆G₈∘J is an exact representative), and no element of ρ(O(1,3)) that preserves the Pati–Salam splitting has one. Among the geometric lifts, the only antiunitary time reversal compatible with the Majorana–Weyl content is 𝒯 | TT1(d), TT3 |
| 3a. its relation to parity | P_lin·T_lin = +Θ_lin, so 𝒫𝒯 = Θ. Given the CPT theorem, a Lagrangian is invariant under the geometric T iff it is invariant under the geometric (left–right) parity | TT2(c) |
| 3b. D5 and the left–right bit | The equalizer dimensions 24 (Segre) and 13 (rank two) are unchanged under P̂ and under the internal part of 𝒯; the left–right bit flips exactly as under P | TT5 (a control) |
| 3c. strong CP | As in DIP: B5 A10 NOT FORCED; S3(d) FAILS under V-PQ; θ̄ generically O(1) at tree level. The reality rule of §D3 holds for 𝒯 as for P | TT6 (derived) |
| 3d. the arrow of time | With the geometric parity imposed, the sign of H can bias only a 𝒫-even, 𝒯-odd charge such as the B−L density, which also needs C and CP violation. It can never bias the left–right label, and it cannot choose between D5's two shapes. The 𝒯-even features of the expansion are not constrained by this argument | TT7 |
| Kramers signs | 𝒯² = −1, but composing with ω = exp(3πi(B−L)/2) in the centre of SU(4) gives +1. The sign is not a gauge-invariant datum under spin-PS | TT4 |
| which J | rs[−1] = ±iγ_F·rs[+1]. The Yukawa-term signs (σ_T, σ_P, σ_Θ) are (+,−,−) for C_R and (−,−,+) for C_I, with σ_T = σ_Θσ_P in both | TT5b |

Reading, under the frozen rails:
- **The time direction's discrete footprint is exhausted by the left–right parity already in the record** (22 Sep F7;
  Test LR). By CPT, the geometric time reversal is that parity. It adds no internal symmetry, no selection of D5 and no
  strong-CP mechanism.
- **The time reversal of low-energy physics is not the fibre's time reflection.** The charge-preserving T, conserved
  apart from the CKM phase, needs a reflection of V₊ that the Lorentz group never supplies. The fibre's T is a
  charge-conjugating CT, and CPT turns it into the left–right parity, which the Majorana vacuum breaks at m_R.
- **Reachability** (section 3). The run certifies bookkeeping (lifts, labels, signs and the record's controls); EXIT N
  is not an empirical finding.
- Nothing here says that the time direction sources the gauge fields or the vacuum. The test concerns only the
  geometric realisation of P and T (P-KIN). The separated reading stands, and the ledger count under Gates 588/603 is
  unchanged.

Deviations: none in the run. Before the freeze, the script was revised to adopt the referee's report (dry runs 2 and 3;
disposition in `notes/test_tt_2026-10-12/referee_2026-10-12.txt`). Dry run 1 predates the referee.
