# Kaluza–Klein on the fibre's space of null directions: first tests — frozen protocol (27 September 2026)

*Written for candidate A of the 27 Sep discussion "what could supply the force fields" ("do the next steps"). Frozen
at creation, before any computation of this protocol. Everything above the marker line at the end is frozen. Results
are appended below it.*

## 0. Purpose, rules and inputs

### 0.1 The candidate and the question

- **The blocker.** The metric bundle supplies the representations: the Pati–Salam type and one 16. It supplies no
  gauge field. Every route inside Met(X) has closed:
  - the fibre's isometries are gl(4);
  - natural connections have Lorentz holonomy;
  - anything acting on the fibre V itself charges the graviton;
  - the enlarged tangent group needs a majorant and then adds nothing.
- **Candidate A.** The null directions of the DeWitt form G on V ≅ ℝ^{6,4} form the 8-dimensional space
  N = (S⁵ × S³)/ℤ₂, the projectivised null cone.
  - Its conformal group is the frame group SO(6,4).
  - With the observer's majorant, which Q1 and the CM test require anyway, the unit null section is the round
    product S⁵(ρ) × S³(ρ) with equal radii, and its isometry group is exactly SO(6) × SO(4), Pati–Salam.
  - Taken as the internal space of a Kaluza–Klein theory on X × N (in the separated reading, an abstract copy of N),
    the Pati–Salam gauge fields become components of a 12-dimensional metric.
  - The 4D graviton is neutral, as in any Kaluza–Klein theory, and g_L = g_R is automatic, since both SU(2)s act on
    S³.
- **The three questions**, each checkable in an afternoon:
  - T1 (gauge couplings): do the observed couplings fit the Kaluza–Klein relations with a natural radius choice?
  - T2 (fermions): does the projective quotient leave exactly one chiral 16?
  - T3 (Higgs): does the internal metric supply the Pati–Salam Higgs representations?

### 0.2 Rules

1. **Freezing.** The sha256 of the prefix up to and including the marker line is checked by `scripts/ndk_run.py` at
   start-up.
2. **Files.** Script `scripts/ndk_run.py`; logs `results/ndk_run_runN_output.txt`, one per run, with failed runs
   kept; record `results/ndk_run.json`.
3. **Engine.** For T1 only: `pt_engine.py`, `pl_common.py`, `jl_common.py` and `mp_common.py` are imported unchanged,
   with their hashes checked (726a5fa3…, d3e794ce…, 125ebbf0…, 9b357228…). The run-time substitutions are Test M's.
   No `startup()` of theirs is called.
4. **Runtime.** Codex CPython 3.12 with `scripts/_deps`, `PYTHONIOENCODING=utf-8`.
5. **Numerics.** Eigenvalues within 10⁻⁹ (relative) of each other count as equal. Root finding by brentq to 10⁻¹⁰
   in ln μ.

### 0.3 Pre-registered analytic claims (by hand, before any computation)

- **(a) The Kaluza–Klein couplings.**
  - The standard reduction gives the gauge kinetic matrix 1/g²_ab = ⟨g(K_a, K_b)⟩/(2κ₄²). Here ⟨·⟩ is the
    internal-volume average, K_a are the Killing vectors, and κ₄² = 1/M̄_Pl². For the circle this is e² = 16πG/R².
  - On the unit Sⁿ, the rotation generators K_ij = y_i∂_j − y_j∂_i have ⟨ĝ(K_ij, K_kl)⟩ = 2δ_ik δ_jl/(n+1)
    (i < j, k < l).
  - The trace ratio T_vec/T_fund is 2 on su(4) ≅ so(6) and on each su(2) of so(4) (as in the CM test). So the
    canonically normalised couplings are g² = 2(n+1)/(M̄_Pl² R²):
    - g₄² = 12/(M̄_Pl R₅)²;
    - g_L² = g_R² = 8/(M̄_Pl R₃)².
- **(b) Two natural radius choices.**
  - **(E) Equal radii, the unit null section.** r ≡ g₄²/g_L² = 3/2 at μ = 1/R.
  - **(Ein) The Einstein product.** The round S⁵ × S³ is Einstein iff 4/R₅² = 2/R₃², i.e. R₅ = √2 R₃. Then
    r = 3/4, with μ = 1/R₅.
  - Each is self-consistent at the scale μ_* where the Kaluza–Klein relation for g_L holds:
    - (E): g_L(μ_*) = √8 μ_*/M̄_Pl;
    - (Ein): g_L(μ_*) = 4μ_*/M̄_Pl.
  - The observed r(μ_*) is then a zero-parameter test. The running is Test M's: content LRT, m_R at the left–right
    point fixed by the Standard Model couplings.
- **(c) The fermions.**
  - The constant spinors of the ambient ℝ¹⁰ (with the majorant) restricted to S⁵ × S³ give the 32 of Spin(10). Under
    Spin(6) × Spin(4) this is (4,2,1) ⊕ (4̄,1,2) ⊕ (4,1,2) ⊕ (4̄,2,1).
  - The quotient map h → −h is −1 ∈ SO(10), whose lifts ±ω (ω = Γ₁⋯Γ₁₀) satisfy ω² = −1. So the ℤ₂ lifts to a ℤ₄ on
    spinors, and N is not spin.
  - With a Spin^c twist by a phase ∓i, the invariant modes are one eigenspace of ω, ω = ±i: exactly one chiral 16,
    either (4,2,1) ⊕ (4̄,1,2) or its conjugate.
  - ω equals the product of the central elements of Spin(6) and Spin(4), so the twist can be read as a Pati–Salam
    central element.
  - Caveat, not tested: these modes are not zero modes of the internal Dirac operator. Their mass is of the
    Kaluza–Klein scale, and masslessness needs extra structure such as flux.
- **(d) The Higgs.** 4D scalars from the internal metric in Pati–Salam representation (ρ₆, ρ₄) occur, by Frobenius
  reciprocity, only if ρ₆|SO(5) contains the SO(5) type of the metric component (1, 5 or 14) and ρ₄|SO(3) the SO(3)
  type (1, 3 or 5).
  - The bidoublet (1,2,2): 4|SO(3) = 1 ⊕ 3. It appears, through the S⁵ breathing mode modulated by the first S³
    harmonic, which no diffeomorphism removes.
  - The Majorana Higgs (10,1,3): the 10 of SU(4), the self-dual 3-forms on ℝ⁶, restricts to SO(5) as its adjoint
    (2-forms). That contains none of 1, 5, 14, so it does not appear. It would need a 12D form field.

### 0.4 Tests

- **C0, the controls.**
  - Hashes.
  - The Test M central solution reproduces n\* = 1.5583386, M_t = 173.52766 GeV and the recorded couplings at k_tr,
    (g₄, g_L) = (0.471958, 0.521331), to 10⁻⁵.
  - g_L = g_R along the trajectory, to 10⁻⁹.
- **T1, the gauge couplings.**
  - (i) Verify ⟨ĝ(K_ij, K_kl)⟩ = 2δδ/(n+1) on S⁵ and S³ by exact moment integration: ⟨y_i y_j⟩ = δ_ij/(n+1),
    ⟨y_i y_j y_k y_l⟩ from the isotropic formula. Confirm with a 10⁶-point quasi-random check to 10⁻³.
  - (ii) Verify T_vec/T_fund = 2 on su(4), su(2)_L and su(2)_R (spinor traces, as in `cmk_run.py`).
  - (iii) On the Test M central trajectory, solve g_L(μ) = c μ/M̄_Pl for c = √8 (E) and c = 4 (Ein), and evaluate
    r(μ_*) = g₄²/g_L².
  - Labels per choice:
    - **PASS** if |r(μ_*)/r_c − 1| ≤ 0.10;
    - **FAIL** if it exceeds 0.25;
    - **INCONCLUSIVE** otherwise.
  - The 10 % band is about 5 units of α₄⁻¹, generous for one-loop thresholds at m_R and at the Kaluza–Klein scale.
    25 % is about 13 units.
  - Recorded:
    - the free-ratio solution μ₅ from g₄(μ₅) = √12 μ₅/M̄_Pl and μ₃ from g_L(μ₃) = √8 μ₃/M̄_Pl, with
      R₅/R₃ = μ₃/μ₅;
    - whether μ₅ and μ₃ lie in the (k_tr, n) map's window W_exp = [10^16.12, 10^17.77] GeV;
    - variants: the composite content (Test M's sibling, with |g_L − g_R|/g_L at μ_* recorded) and one-loop Pati–Salam
      gauge running (Test M's W2).
- **T2, the fermions.** In the Cl(10) module (32, with the majorant):
  - (i) ω² = −1, and its ±i eigenspaces are 16-dimensional and are the Spin(10) chiral halves;
  - (ii) on the ω = +i space the joint (Γ_(6), Γ_(4)) multiplicities are 8 + 8 in one correlated pair, that is
    (4,2,1) ⊕ (4̄,1,2), and on ω = −i the anti-correlated pair;
  - (iii) no lift of −1 ∈ SO(10) to Spin(10) squares to +1: the lifts are ±ω (checked by solving for Spin(10)
    elements that implement −1 on the vector representation);
  - (iv) with the twist phase ε, the ε-twisted invariant modes {ψ: εωψ = ψ} form exactly one 16 for ε = ∓i and are
    empty for ε = ±1;
  - (v) recorded: ω = ω₆ω₄, with ω₆ and ω₄ central in Spin(6) and Spin(4).
  - **PASS** if (i)–(iv) hold.
- **T3, the Higgs representations.** Exact Lie-algebra branching:
  - (i) the so(5) Casimir spectrum on the self-dual 3-forms of ℝ⁶ (the 10 of su(4)): one eigenvalue, equal to that
    of the so(5) adjoint, and different from those of 1, 5 and 14;
  - (ii) the so(3) content of the so(4) vector: 1 ⊕ 3;
  - (iii) the so(3) content of the self-dual 2-forms on ℝ⁴, the (1,3) of so(4): 3.
  - Recorded labels: bidoublet from the internal metric YES/NO; (10,1,3) from the internal metric YES/NO.

### 0.5 Overall label

- **ALIVE:** T2 passes and at least one natural radius choice passes T1.
- **WEAKENED:** T2 passes, no natural choice passes, and the free ratio is of order one (R₅/R₃ ∈ [½, 2]). The gauge
  fields then have a Kaluza–Klein home, but there is no coupling prediction.
- **DEAD:** T2 fails, or both natural choices fail and the free ratio lies outside [½, 2].
- **INCONCLUSIVE:** a control fails.
- T3 is reported with the label and does not change it.

### 0.6 Stated priors (before any computation)

| item | prior |
|---|---|
| T1 (E) FAIL: r(μ_*) ≈ 0.85 against 1.5 | 90 % |
| T1 (Ein): r ≈ 0.85 against 0.75, i.e. INCONCLUSIVE / PASS / FAIL | 60 / 15 / 25 % |
| free ratio R₅/R₃ ≈ 1.3, both scales in W_exp | 80 % |
| T2 PASS | 90 % |
| T3: bidoublet YES, (10,1,3) NO | 85 % |
| overall ALIVE / WEAKENED / DEAD / INCONCLUSIVE | 15 / 60 / 20 / 5 % |

### 0.7 What each outcome means (stated in advance)

- **ALIVE.** A natural internal geometry, the fibre's null directions, supplies the Pati–Salam gauge fields and fixes
  their coupling ratio. Its compactification scale lies where the Planck-boundary route needs its transition scale.
  The next steps are the fermion masses (flux) and the stabilisation.
- **WEAKENED.** The gauge fields have a geometric home with the right group and a compactification scale in the
  map's window. But the radius ratio is a free parameter, as couplings are anyway.
  - It is worth pursuing only if stabilisation fixes that ratio, or if the Higgs and boundary-condition links (λ = 0
    at the compactification scale) turn out to be predictive.
  - The Majorana Higgs would need a form field.
- **DEAD.** The null-direction Kaluza–Klein space does not supply the fields in a consistent way. The next candidates
  are B, a principled finite space for Connes' inner fluctuations, or C, composite fields from the observer's
  majorant.

(Results follow below; nothing above this line was edited after the run.)

## Results (27 September 2026)

**Overall label under the frozen rules: WEAKENED.**
- **T2 passes.** The twisted projective quotient leaves exactly one chiral 16.
- **No natural radius choice passes T1.** Equal radii FAIL (43 %). The Einstein product is INCONCLUSIVE (14 %).
- **The free radius ratio is of order one.** R₅/R₃ = 1.32, and both compactification scales lie in the map's window.
- **T3.** The bidoublet can come from the internal metric; the Majorana (10,1,3) cannot.

### Files, hashes, run

- **Protocol prefix** `56160255…a517`, checked at start-up (PASS).
- **Engines.** `pt_engine`, `pl_common`, `jl_common` and `mp_common` all hash-match (PASS).
- **Script** `scripts/ndk_run.py` (`3368cb67…24fd`).
- **Log** `results/ndk_run_run1_output.txt`; **record** `results/ndk_run.json`. Run 1 is the only run. It took
  220 s.
- **Deviation (runtime).** `ndk_run.py` imports numpy before the engine puts `scripts/_deps` on the path. It therefore
  ran with the Codex runtime's numpy 2.3.5, and the engine's scipy came from `_deps`. The Test M control reproduces
  bit for bit (C0), so the engine results are unaffected.

### C0: controls

- **Test M's central fit is reproduced at n\* = 1.5583386.** M_t = 173.527657 GeV and M_h = 125.20000 GeV. At k_tr,
  (g₄, g_L, g_R) = (0.471958, 0.521331, 0.521331). → PASS.
- **g_L = g_R holds exactly along the trajectory** (max |g_L − g_R| = 0 on [m_R, k_tr]), as parity requires. → PASS.

### T1: the gauge couplings

- **(i) Sphere averages.** ⟨ĝ(K_ij, K_kl)⟩ = 2δδ/(n+1) holds exactly on S⁵ and S³. A 10⁶-point check agrees to
  4.6 × 10⁻⁴ and 2.5 × 10⁻⁴ → PASS.
- **(ii) Trace ratio.** T_vec/T_fund = 2.000000000000 on su(4), su(2)_L and su(2)_R → PASS.
- **Hence the Kaluza–Klein relations of 0.3(a):** g₄² = 12/(M̄_Pl R₅)² and g_L² = g_R² = 8/(M̄_Pl R₃)².
- **(iii) The two natural radius choices**, on Test M's LRT running:

| choice | μ_\* (GeV) | g₄(μ_\*) | g_L = g_R | r = g₄²/g_L² | Kaluza–Klein value | deviation | label |
|---|---|---|---|---|---|---|---|
| (E) equal radii, the unit null section | 4.51 × 10¹⁷ (10^17.654) | 0.48367 | 0.52423 | **0.8513** | 1.50 | 43.2 % | **FAIL** |
| (Ein) Einstein product, R₅ = √2 R₃ | 3.19 × 10¹⁷ (10^17.504) | 0.48618 | 0.52482 | **0.8582** | 0.75 | 14.4 % | **INCONCLUSIVE** |

- **Recorded: the free ratio.**
  - 1/R₅ = 3.41 × 10¹⁷ GeV (10^17.533), from g₄(μ₅) = √12 μ₅/M̄_Pl.
  - 1/R₃ = 4.51 × 10¹⁷ GeV (10^17.654), from g_L(μ₃) = √8 μ₃/M̄_Pl.
  - R₅/R₃ = 1.322, against √2 = 1.414 for the Einstein product.
  - **Both scales lie inside the (k_tr, n) map's window W_exp = [10^16.12, 10^17.77] GeV**, in its upper part.
- **What the Einstein product would need.** Closing its gap takes about 7.7 units of α₄⁻¹ (g₄² 0.2066 against 0.2364
  at μ_\*). That is larger than typical one-loop thresholds, but a Kaluza–Klein tower could supply it. The label is
  INCONCLUSIVE as pre-registered.
- **Recorded variants:**
  - **Composite content** (Test M's sibling): r = 0.8706 (E, FAIL) and 0.8768 (Ein, INCONCLUSIVE). Here
    |g_L − g_R|/g_L = 0.7 % at μ_\*, so without parity partners g_L = g_R holds only approximately.
  - **One-loop Pati–Salam gauge running** (W2): r = 0.8562 (E, FAIL) and 0.8630 (Ein, INCONCLUSIVE).
  - The labels do not depend on the content or the loop order.

### T2: the fermions (PASS)

- **(i)** ω² = −1 exactly. The ±i eigenspaces of ω are 16-dimensional: the Spin(10) chiral halves.
- **(ii)** On ω = +i the joint (Γ_(6), Γ_(4)) multiplicities are (+i, +1): 8 and (−i, −1): 8. That is the correlated
  pair (4,2,1) ⊕ (4̄,1,2), one Pati–Salam family. On ω = −i the anti-correlated pair (4,1,2) ⊕ (4̄,2,1) appears.
- **(iii)** The Clifford elements implementing −1 on the vector representation form a line, spanned by ω (residual
  1.9 × 10⁻¹⁶). So the Spin(10) lifts are ±ω, of square −1. The ℤ₂ does not lift to an involution on spinors, and
  N = (S⁵ × S³)/ℤ₂ is not spin.
- **(iv)** The ε-twisted invariant modes {εωψ = ψ} are empty for ε = ±1 and form exactly one 16 for ε = ±i. ε = −i
  gives the ω = +i family.
- **(v) Recorded.** ω = Γ_(6)Γ_(4) exactly, with Γ_(6) central in Spin(6) and Γ_(4) central in Spin(4). So the twist
  is a Pati–Salam central element: i on the 4 of SU(4), −1 on SU(2)_R.
- **Caveat (0.3(c), not tested).** These are ambient-constant (Killing-type) modes, not zero modes of the internal
  Dirac operator. Their masses are of the Kaluza–Klein scale unless a flux or twist cancels them.

### T3: the Higgs representations (PASS)

- **(i)** On the self-dual 3-forms of ℝ⁶ (the 10 of su(4)), the so(5) Casimir has the single eigenvalue 6.0, the
  adjoint's. The reference values are 0 (1), 4 (5), 6 (10) and 10 (14), and the invariance residual is 2 × 10⁻¹⁶. So
  the 10 contains none of the metric's SO(5) types.
- **(ii)** The so(4) vector restricts to so(3) as 1 ⊕ 3.
- **(iii)** The self-dual 2-forms restrict to so(3) as 3.
- **Recorded labels.**
  - The bidoublet (1,2,2) from the internal metric: **YES**, via the S⁵ breathing mode on the first S³ harmonic.
  - The (10,1,3) from the internal metric: **NO**.

### What it means

1. **The null-direction space is a consistent home for the force fields.**
   - The compact internal space built from the DeWitt form and the observer's majorant, S⁵ × S³, carries exactly the
     Pati–Salam gauge fields as Kaluza–Klein components of a 12-dimensional metric.
   - The graviton is neutral, and g_L = g_R is automatic.
   - With the twisted projective quotient, it also carries exactly one chiral family. The twist is a Pati–Salam
     central element, and the untwisted quotient has no spinors at all.
   - This is the first construction in the programme where the force fields have a geometric origin that does not
     charge the graviton.
2. **It does not fix the couplings.**
   - The natural "unit null section" (equal radii) predicts g₄²/g_L² = 3/2 at the compactification scale; the data
     give 0.85, so it is excluded.
   - The Einstein product predicts 3/4 and is 14 % off, which would need a large threshold correction.
   - The observed couplings require R₅/R₃ = 1.32: an order-one free parameter, like the couplings themselves.
3. **The compactification scale lands where the top mass needs it.**
   - The observed couplings put 1/R₅ = 3.4 × 10¹⁷ and 1/R₃ = 4.5 × 10¹⁷ GeV. Both are inside the window
     10^16.12–10^17.77 GeV that the (k_tr, n) map requires for the Planck-boundary route's transition scale.
   - This is generic to any Kaluza–Klein origin with g ≈ 0.5, so it is a consistency, not evidence.
   - It does suggest a physical reading of k_tr: the scale where the internal space opens up. If λ = 0 there followed
     from the higher-dimensional structure, as in gauge–Higgs unification, that would supply half of Test M's
     boundary condition.
4. **What is still missing:**
   - the fermions are massive Kaluza–Klein modes, not zero modes: the classic chirality and mass problem;
   - the radii need stabilising, for example by fluxes, which may also fix R₅/R₃;
   - the Majorana Higgs (10,1,3) cannot come from the metric and needs a 12-dimensional form field;
   - the bidoublet's tree-level mass and potential are not computed.

### Priors against outcomes

| item | prior | outcome |
|---|---|---|
| T1 (E) FAIL | 90 % | **FAIL** (r = 0.851 against 1.5) |
| T1 (Ein): INCONCLUSIVE / PASS / FAIL | 60 / 15 / 25 % | **INCONCLUSIVE** (0.858 against 0.75) |
| free ratio ≈ 1.3, both scales in W_exp | 80 % | yes (1.322; 10^17.53 and 10^17.65) |
| T2 PASS | 90 % | **PASS** |
| T3: bidoublet YES, (10,1,3) NO | 85 % | yes |
| overall ALIVE / WEAKENED / DEAD / INCONCLUSIVE | 15 / 60 / 20 / 5 % | **WEAKENED** |
