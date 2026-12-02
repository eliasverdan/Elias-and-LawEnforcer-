# Tests J (an adjoint carrier of the complex structure) and LR (left–right parity): frozen protocol (24 September 2026)

*Written at the author's request on 24 September 2026 ("lets do the suggested tests of 1 & 2") and frozen at
creation. Everything above the marker line at the end of this protocol is frozen. Results are appended below it;
deviations from the protocol are recorded there as deviations, and the verdict under the frozen rules is always
reported first.*

## 0. Purpose, rules and inputs

### 0.1 Where this comes from

- **Test U** (`RESULTS_2026-09-24_qg_structure_tests.md`) reduced the vacuum input to a state principle:
  - P_U: the heavy state is a pure quasi-free state for a complex structure J = J₊ ⊕ J₋;
  - it found no source of J in the separated reading.
- **The 24 Sep discussion of the connection** made two points.
  - *Separation is forced for a Lorentz-invariant vacuum.* The centraliser of the Lorentz image in so(6,4) is zero.
    No complex structure on V commutes even with rotations:
    - V₊ = 5 + 1 and V₋ = 3 + 1 under rotations;
    - the real commutant on the 5 and on the 3 is ℝ.

    So a J drawn from spacetime data selects an axis, and a Lorentz-invariant vacuum needs J from an internal field.
  - *Two candidates.*
    - (1) An adjoint scalar sector (15,1,1) ⊕ (1,1,3), whose vacuum value carries J. J's colour part lies along B−L
      and its weak part along T3R.
    - (2) Parity, the one fibre–internal link that survives separation. Sources: the restatement's prop:parity, and
      `notes/missing_ingredients_2026-09-22/working/P3_structure.md` F5 and F7.
- **The request.** The author asked for both. This protocol runs (1) as **test J** and folds (2) in as **test LR**.

### 0.2 What is already established and not re-tested

- **The lock theorem** (`RESULTS_2026-09-24_predictive_tests.md`, B). No healthy fermion-induced spectral functional
  selects the Standard-Model (SM) vacuum.
- **VA** (`RESULTS_2026-09-24_planck_scale_tests.md`). With Planck-zero boundary data the linear precursor's quartic is
  misaligned. Along Q (the bounded case):
  - α(m_R) = −0.036282;
  - β_X(m_R) = +0.139140.
- **The Li regime** (`notes/missing_ingredients_2026-09-22/SYNTHESIS.md` §2.2). The SM shape needs a negative
  purity-type coefficient with a dominant double trace. The same note says that integrating out a heavy *singlet*
  gives a negative double trace.
- **Literature** (abstracts seen on 24 Sep; bodies not read).
  - In supersymmetric left–right models, the charge-breaking vacuum (Kuchimanchi–Mohapatra, PRD 48 (1993) 4352) is
    cured by B−L-neutral triplets (1,1,3):
    - Aulakh–Benakli–Senjanović, PRL 79 (1997) 2188, hep-ph/9703434;
    - Aulakh–Melfo–Senjanović, PRD 57 (1998) 4174.
  - The minimal supersymmetric Pati–Salam model uses (15,1,1) and (1,1,3) (Melfo–Senjanović, PRD 68 (2003) 035013,
    hep-ph/0302216).
  - Test J asks the analogous question without supersymmetry, for the construction's own heavy field and lock.

### 0.3 Rules

1. **Freezing.** Nothing above the marker changes after freezing (sha256 of the prefix up to and including the marker
   line).
2. **Files.**
   - Scripts: `scripts/jl_*.py`, each checking this protocol's frozen-prefix hash at start-up.
   - Logs: `results/jl_*_runN_output.txt`, one per run; failed runs are kept.
   - Records: `results/jl_*.json`.
3. **Imported code.**
   - `scripts/pt_engine.py`, the committed 24 Sep engine (sha256 `726a5fa3…7777`), is imported unchanged, and its
     own start-up check is not called.
   - From `scripts/pl_common.py`, the VA machinery is imported unchanged and its `startup()` is not called:
     `gauge_box`, `casimir_matrix`, `lam2`, `project`, `t4_from_forms`, `gens_412`, `invariant_tensors_412`,
     `sm_doublet_box`, `va_coefficients`.
   - The finite-geometry objects of `scripts/fst_check2.py`, `fst_check3.py` and `cl_onefamily.py` are imported
     unchanged.
4. **Variants.** A variant that is not in §6 may be reported, but it cannot change a verdict.
5. **Reporting.** Every verdict states the numbers it rests on.

### 0.4 Inputs

- **A's central point** (n* = 1.9785): its gauge fit and PS couplings at m_R, recomputed by control K-J6.
  - Reference: m_R = 3.821 × 10¹³ GeV, Λ = 1.222 × 10¹⁵ GeV, g = 0.5313, M_t = 181.74 GeV.
- **λ_s(m_R) at A's central point:** the engine's tracked quartic of the ν_R-line mode, recomputed by K-J6.
- **The VA-Q lock:** (α, β) = (−0.036282190629557357, +0.13914007923961502), read from `results/pl_VA_run.json`
  (Q/full).
- **Other inputs:** M̄_Pl = 2.435 × 10¹⁸ GeV, and the PDG inputs of the 24 Sep protocol.

## 1. Model

### 1.1 Fields and conventions

- **Gauge group and fermions.** SU(4) × SU(2)_L × SU(2)_R, with three families of 16.
- **Heavy field.** The linear precursor X ∈ M_{4×2}(ℂ) ≅ (4,1,2) of A.1 and VA, transforming as X ↦ U X W_R†.
  - Invariants: t = tr X†X, q = tr (X†X)², δ = det(X†X)/t² ∈ [0, 1/4].
  - δ = 0 (rank one) is the ν_R line up to gauge.
  - δ = 1/4 is the maximally entangled, colour-breaking orientation.
- **New in J.**
  - A ∈ (15,1,1): a Hermitian traceless 4×4 matrix (15 real fields), A ↦ U A U†.
  - T ∈ (1,1,3): a Hermitian traceless 2×2 matrix, T ↦ W_R T W_R†.
  - Kinetic terms tr(∂A)² and tr(∂T)², so that m_A² and m_T² below are physical masses at A = T = 0.
- **New in LR.**
  - X_L ∈ (4,2,1), with the same SU(4) weights as X_R ≡ X (D6).
  - T_L ∈ (1,3,1).
  - Parity P: X_L ↔ X_R, T_L ↔ T_R, A ↦ A.
- **Declared symmetry: the Majorana number U(1)_X**, X ↦ e^{iθ}X (X_L and X_R carry the same charge).
  - It holds for the spectral potential, which depends on the Majorana field only through H†H-type traces.
  - It forbids the holomorphic Pfaffian invariant Pf(X ε Xᵀ) and its left–right analogues.

### 1.2 The potential of test J

All renormalisable invariants allowed by PS × U(1)_X; m_X² = −1 sets the unit of mass.

```
V_J = m_X² t + α t² + β q
    + m_A² trA² + a₃ trA³ + λ_A1 (trA²)² + λ_A2 trA⁴ + m_T² trT² + λ_T (trT²)²
    + μ_A tr(X†AX) + μ_T tr(T X†X)
    + κ_A t trA² + κ'_A tr(X†A²X) + κ_T t trT² + κ_AT trA² trT² + κ_ATX tr(X†A X T)
```

By SU(4) and SU(2)_R rotations, A and T are taken diagonal without loss of generality; X is general. That leaves 20
real variables.

### 1.3 The locks

The lock is the X quartic: the wrong-sign shape that any source must overcome.

| lock | status | definition | λ₀ ≡ α + β |
|---|---|---|---|
| **L1**, the Planck-run lock | primary | (α, β) = the VA-Q values of §0.4 | 0.102858 |
| **L2**, the spectral-strength lock | primary | α = −λ₀/2, β = 3λ₀/2: the product-to-spread energy ratio of the spectral single trace on the cone, v(0)/v(1/4) = 4 | λ_s(m_R) of A's central point |
| **L2′**, the slope-matched lock | variant, reported | α = −λ₀, β = 2λ₀: marginally bounded in the spread direction | as L2 |

### 1.4 The cone arena (secondary)

- **Fields.**
  - H = composite(X), with H_{(Ia),(Jb)} = X_{Ja} X_{Ib}, as in `scripts/coupled_running.py`.
  - Colour bilinear C = tr_{SU(2)}(HH†), a 4×4 matrix.
  - Weak bilinear B = tr_{colour}(HH†), a 2×2 matrix.
- **Potential.**

  ```
  V_cone = −tr H†H + b tr((H†H)²) + γ (tr H†H)² + [the adjoint sector of 1.2] + 2μ_A tr(A C) + 2μ_T tr(T B)
  ```

  - b = 1 is the spectral single trace, in units.
  - γ is the double trace, which the a₄ spectral action sets to zero.

### 1.5 The potential of test LR (P-symmetric)

```
V_LR = Σ_{s=L,R} [ m_X² t_s + α t_s² + β q_s + m_T² trT_s² + λ_T (trT_s²)²
                   + μ_A tr(X_s†AX_s) + μ_T tr(T_s X_s†X_s) + κ_A t_s trA² + κ'_A tr(X_s†A²X_s)
                   + κ_T t_s trT_s² + κ_AT trA² trT_s² + κ_ATX tr(X_s†A X_s T_s) ]
     + ρ t_L t_R + ρ' tr(X_L X_L† X_R X_R†) + ρ'' [det(X_L†X_R) + c.c.]
     + λ_TT trT_L² trT_R² + κ_T× (t_L trT_R² + t_R trT_L²)
     + m_A² trA² + a₃ trA³ + λ_A1 (trA²)² + λ_A2 trA⁴
```

That gives 37 real variables.

### 1.6 Vacuum classification

At a numerical minimum:
- **Rank and size of X.** X is rank one if s₂/s₁ < 10⁻⁵ (its singular values), and zero if |X|² < 10⁻¹⁰ max(1, t_max).
- **Stabiliser.** d is the dimension of the stabiliser of all vacuum values in su(4) ⊕ su(2)_L ⊕ su(2)_R
  (dimension 21), from the rank of the linearised action.
- **SM, test J:** X ≠ 0, X rank one, and d = 12.
- **SM, test LR:**
  - exactly one of X_L, X_R is nonzero, and it is rank one;
  - the triplet of the other side is zero;
  - d = 12.

  The L-side case is the mirror naming and counts as SM.
- **Otherwise,** with d recorded:
  - SPREAD: X has rank two;
  - ANTI: X rank one with d < 12;
  - TWO-SIDED (LR): both X nonzero;
  - NONE: X = 0.

### 1.7 Minimisation

- **Method.** L-BFGS-B with analytic gradients (checked in K-J2), 16 starts per point unless stated otherwise.
- **Starts.**
  - Seeds in the SM, anti-aligned, spread, two-sided (LR) and trivial configurations, each with its linear-response
    adjoints.
  - Random starts.
- **The vacuum** is the lowest local minimum found.
- **Ambiguity.** The energy gap between the best SM candidate and the best non-SM candidate is recorded. A point is
  AMBIGUOUS if |gap| < 10⁻⁹ |V|.

## 2. Derivations made while drafting (analytic expectations that the tests check)

### D1. Heavy-adjoint exchange, linear arena

Take m_A², m_T² > 0 and |X|² small compared with the adjoint scales.
- **Induced vacuum values.** To leading order, A* = −μ_A (XX†)₀/(2m_A²) and T* = −μ_T (X†X)₀/(2m_T²), where the
  subscript 0 denotes the traceless part.
- **Effective quartic.**

  ```
  ΔV = −c_A (q − t²/4) − c_T (q − t²/2) + O(X⁶),   c_A = μ_A²/(4m_A²),   c_T = μ_T²/(4m_T²)
  ```

  So (α, β) → (α + c_A/4 + c_T/2, β − c_A − c_T).
  - The exchange of an adjoint has the Li sign automatically: a negative purity coefficient and a positive double
    trace.
  - A singlet gives only a negative double trace.
- **Conditions.**
  - The SM shape is the fixed-norm minimum iff c_A + c_T > β.
  - The effective theory is bounded along the SM line iff (3/4)c_A + (1/2)c_T < α + β.
- **Windows.**
  - c_T alone: c_T ∈ (β, 2(α + β)).
  - c_A alone: c_A ∈ (β, (4/3)(α + β)), which is empty iff α ≤ −β/4.
  - L1: c_T ∈ (0.13914, 0.20572). c_A alone is empty (α = −0.03628 < −β/4 = −0.03479).
  - L2: c_T ∈ (1.5λ₀, 2λ₀). c_A alone is empty.
  - L2′: empty (marginal).

  So the SU(2)_R triplet carries the effect, and the colour adjoint alone cannot.
- **No discrete sign.** The exchange depends on μ² only.
  - (A, μ_A, a₃, κ_ATX) → (−A, −μ_A, −a₃, −κ_ATX) is an exact symmetry of the family.
  - So is (T, μ_T, κ_ATX) → (−T, −μ_T, −κ_ATX).
  - At a₃ = κ_ATX = 0 the classification is therefore exactly independent of the signs of μ_A and μ_T.
- **Beyond the effective-theory boundedness edge.** The full theory stays bounded through the adjoints' own quartics.
  Which vacuum it has there is not decided by D1; that is part of what J.2 tests.

### D2. The cone

- **Identities** (checked in K-J5). On the cone:
  - tr H†H = z², where z ≡ t;
  - tr (H†H)² = z⁴(1 − 2δ)²;
  - tr C² = tr B² = z⁴(1 − 2δ);
  - tr C = tr B = z².
- **Heavy exchange.**

  ```
  ΔV = −(μ_A²/m_A²)|C₀|² − (μ_T²/m_T²)|B₀|² = −z⁴ [c_A (3/4 − 2δ) + c_T (1/2 − 2δ)],   c ≡ μ²/m²  (cone normalisation)
  ```

- **Shape function.** v(δ) = b(1 − 2δ)² + γ − c_A(3/4 − 2δ) − c_T(1/2 − 2δ).
  - δ = 0 is the fixed-norm minimum on [0, 1/4] iff c_A + c_T ≥ 2b.
  - The effective theory is bounded along it iff v(0) = b + γ − (3/4)c_A − (1/2)c_T > 0.
- **No-go at γ = 0.** The two conditions are incompatible, since then v(0) ≤ −c_A/4 ≤ 0. This is the cone's
  effective-theory no-go.
- **With γ > 0.** The window is 2b ≤ c_T < 2(b + γ) (at c_A = 0), of width 2γ.

### D3. The light-adjoint regime

- **Set-up.** m_A² < 0, and A condenses on its own on the (3,1) orbit, A = v diag(1,1,1,−3)/√12.
- **Splitting.** The portal splits the colour components of X by 4μ_A v/√12. The lepton direction is lighter iff
  μ_A v > 0.
- **Sign.**
  - With a₃ = 0 the sign of v is free, and the joint minimum takes the lepton-aligned sign: the gain is 3|μ_A v|/√12
    against |μ_A v|/√12.
  - With a₃ ≠ 0 the sign of v is set by a₃ (sign v = sign a₃). Alignment then needs μ_A a₃ > 0, unless the portal
    gain exceeds the cubic cost of flipping A.
- **Other orbit.** On the (2,2) orbit the portal splits colour 2 + 2, and colour breaks.
- **What this regime needs.** The (3,1) orbit (J.1) and, for a₃ ≠ 0, one relative sign. The triplet needs no sign,
  since tr T³ = 0.

### D4. The adjoint orbit at tree level

V_A = m² trA² + a₃ trA³ + λ₁(trA²)² + λ₂ trA⁴, with m² < 0.
- **The two orbits.**
  - On A = v diag(1,1,1,−3)/√12: trA² = v², trA³ = −v³/√3, trA⁴ = 7v⁴/12.
  - On A = w diag(1,1,−1,−1)/2: trA² = w², trA³ = 0, trA⁴ = w⁴/4.
- **a₃ = 0.** The (3,1) orbit is the minimum iff λ₂ < 0 (Li 1974).
- **a₃ ≠ 0** extends the (3,1) region into λ₂ > 0.
- **One loop.** The gauge contribution to β along a direction φ is proportional to Tr M_V(φ)⁴. At equal norm this is
  larger on the (3,1) orbit:
  - (3,1): six vectors with mass² 16v²/12, so ΣM⁴ = 32v⁴/3;
  - (2,2): eight vectors with mass² v², so ΣM⁴ = 8v⁴.

  Expected: the trA⁴ component c₂ of the gauge box is positive, so gauge loops lean toward the (3,1) orbit when
  running down from a neutral ultraviolet value.

### D5. A connection component as the source (gauge–Higgs)

- **Portal.** If A_y and T_y are extra-dimensional components of the PS connection, then |D_y X|² is positive
  semidefinite and quadratic in them. There is no cubic portal.
- **Costs.** For a Wilson line in the Cartan, W = w₁(B−L) + w₂ T3R, the one-body cost of the component (i, α) is
  proportional to (w₁ (B−L)_i + w₂ (T3R)_α)².
  - It vanishes on ν_R iff w₂ = 2w₁, i.e. W ∝ Y.
  - For W ∝ B−L, quarks are cheaper (1/9 against 1), so the condensate anti-aligns.
  - For W ∝ T3R, the cost is uniform (1/4), so it is blind.
- **Reading.** A connection component supplies the SM alignment iff it points along hypercharge. That direction is
  itself a vacuum datum of the Wilson-line potential.

### D6. Parity

- **Facts** (P3 F5, verified): the Pin lift P commutes with spin(6) and swaps su(2)_L and su(2)_R.
- **Consequences.**
  - Ad_P = id on su(4): tr A³ and the B−L direction are P-even, and the (15,1,1) portal has the same sign on X_L and
    X_R.
  - X_L ∈ (4,2,1) with the same SU(4) weights as X_R.
  - T_R ↔ T_L.
- **Heavy exchange in LR.**

  ```
  −c_A |(X_L X_L†)₀ + (X_R X_R†)₀|² − c_T (|(X_L†X_L)₀|² + |(X_R†X_R)₀|²)
  ```

- **One-sided against two-sided** (for product states). One-sided wins iff:
  - ρ + ρ' > 2(α + β) − c_T for parallel colour vectors (c_A cancels);
  - ρ > 2(α + β) − 2c_A − c_T for orthogonal colour vectors.
- **Light triplets.** For m_T² < 0 the triplet T_L also condenses (SU(2)_L breaks at m_R), unless
  κ_T× t_R > |m_T²|. So parity favours the heavy-triplet (exchange) regime of D1.

### D7. Type II in the parity completion (recorded consequence)

- **The trilinear.** μ_Φ (X_L† Φ X_R + h.c.) is allowed by PS × U(1)_X × P. It is forbidden only by an extension of
  the bidoublet's Peccei–Quinn charges to X, which the construction does not fix.
- **Induced vacuum value.** With it, X_L acquires w_L ≈ 2μ_Φ v/(κ_L w), where κ_L w²/2 is the mass² of X_L's ν_L
  component and w = 2m_R/g_R.
- **Two readings of the left-handed Majorana mass.**
  - **R1, composite** (H = X∘X, Reading A Prop. 3.4). M_L = M_N (w_L/w)², so

    ```
    m_II/m_I = 8 f² ξ²/(κ_L² y_ν²),   ξ ≡ μ_Φ/w
    ```

    This is O(1) for a natural ξ, with a free relative phase. The lower bound m_ν3 ≥ 0.0707 eV of A (hence
    Σm_ν ≥ 0.17 eV) then stops being a bound.
  - **R2, A's reduced coupling** (M_N = f w, P-image M_L = f w_L). m_II ~ f μ_Φ v/(κ_L w), so ξ ≲ 10⁻¹² is needed: a
    new tuning.

## 3. Test J

### J.1 The adjoint's orbit

- **(i) Tree level (recorded).**
  - Box B_A: m² = −1; a₃ ~ U[−1, 1]; λ₁ ~ U[0.05, 1]; λ₂ ~ U[−0.5, 0.5]; bounded points only (λ₁ + λ₂/4 > 0 and
    λ₁ + 7λ₂/12 > 0); N = 4000.
  - The global minimum of V_A is found over the Weyl chamber of traceless diagonal A.
  - Report the fraction on the (3,1) orbit, and check the analytic boundary of D4 at a₃ = 0.
- **(ii) One loop (decisive for the J.1 label).**
  - Compute 16π²β for (λ₁, λ₂) from the general formula on explicit real generators of the adjoint.
  - Read off the gauge-box coefficients (c₁, c₂) of g₄⁴.
  - Run (λ₁, λ₂) at one loop (gauge box, Casimir legs, scalar loop) from zero at Λ, and separately from zero at
    M̄_Pl, down to m_R.
    - Use A's g₄(m_R) and one-loop g₄ running with the J content, b₄ = −29/3.
    - Above Λ the same one-loop running is extrapolated (declared).
- **Labels.**
  - **SELECTS** if c₂ > 0; **ANTI** if c₂ < 0.
  - **SIZE** = |λ₂(m_R)| from the zero-at-Λ run. **SMALL** if SIZE < 0.01.

### J.2 Alignment of the heavy condensate

- **(a) Linear arena, heavy-adjoint scan (decisive).**
  - For each of L1 and L2: m_A² = m_T² = M².
  - Grid: c_A, c_T ∈ {0, 0.2, …, 3.0} λ₀ (16 × 16), with μ = 2M√c ≥ 0.
  - Other couplings: λ_A1 = λ_T = 0.5; λ_A2 = a₃ = 0; all quartic portals zero.
  - M² ∈ {4, 16, 64, 256}; the decisive value is M² = 64.
  - Outcome: **WINDOW(L)** iff at M² = 64 the non-ambiguous SM points are nonempty and include at least two adjacent
    grid points. **NO-WINDOW(L)** otherwise.
  - Also reported:
    - the agreement with D1 inside the region where the effective theory is bounded;
    - whether SM persists beyond D1's boundedness edge (the "upper edge");
    - a sign check at a₃ = ±0.5 on a 6 × 6 subgrid.
- **(b) Cone arena, heavy-adjoint scan (decisive for the cone statement).**
  - V_cone with b = 1, M² ∈ {16, 64} and γ ∈ {0, 0.1}.
  - Grid: c_A, c_T ∈ {0, 0.25, …, 4.0} (17 × 17), with μ = M√c; λ_A1 = λ_T = 0.5; a₃ = 0; 12 starts.
  - Outcome at γ = 0 and M² = 64:
    - **CONE-NO-GO** iff there is no non-ambiguous SM point;
    - **SATURATION-WINDOW** iff SM points exist. The ratio |A|√λ_A1/M is then recorded, to show whether the adjoint
      vacuum values are saturated rather than linear-response.
  - At γ = 0.1, the window is reported against D2.
- **(c) Light-adjoint scan (recorded).**
  - L1 and L2; m_A² = −1, λ_A1 = 0.5.
  - λ_A2 ∈ {−0.2, +0.2}; a₃ ∈ {−0.5, 0, +0.5}.
  - The triplet is decoupled: m_T² = 16, μ_T = 0.
  - μ_A ∈ {−2, −1.6, …, 2}.
  - Classify, and compare with D3.
- **(d) Random box (recorded; the fractions depend on the box).**
  - N = 300 per lock, 16 starts.
  - m_A², m_T² ~ U[−1, 16]; a₃ ~ U[−1, 1]; λ_A1, λ_T ~ U[0.1, 1]; λ_A2 ~ U[−0.3, 0.3].
  - μ_s = u · 2√(3λ₀(1 + |m_s²|)), with u ~ U[−1, 1].
  - κ_A, κ'_A, κ_T, κ_ATX ~ U[−0.2, 0.2] λ₀; κ_AT ~ U[−0.1, 0.1].
  - Points whose quartic is not positive on the unit sphere are excluded and counted. The check is 16 local
    minimisations of V₄/|u|⁴.
  - Report the fractions SM, SPREAD, ANTI, NONE and AMBIGUOUS.

### J.3 Origin of the adjoint (structural)

- **(a) The Dirac menu.**
  - Decompose the construction's finite menu (reading-A menu W66, 272 real dimensions) and its Euclidean counterpart
    by the three PS Casimirs acting by commutator.
  - Calibrate the Casimirs on the 16.
  - Confirm the table of `notes/step2_result.md` §3, and the absence of (15,1,1), (1,1,3) and (1,3,1).
- **(b) The fibre-algebra adjoint.**
  - Verify that so(6,4) decomposes as (15,1,1) + (1,3,1) + (1,1,3) + (6,2,2), and its Killing-form signature (21
    compact, 24 non-compact).
  - Exhibit null directions of tr Ω² on which tr Ω⁴ has both signs. That makes any SO(6,4)-invariant quartic
    potential with a trΩ⁴ term unbounded, and the rest flat along null directions.
- **(c) The gauge–Higgs portal.** Verify D5 numerically.
- **Labels.**
  - **IN-CONSTRUCTION:** a (15,1,1) or (1,1,3) scalar arises from the construction's own data with fixed couplings.
  - **EXTENSION:** (a) finds no adjoint, but (b) shows the multiplet is the compact part of the fibre-algebra
    adjoint, whose couplings cannot be SO(6,4)-invariant and are therefore free.
  - **INPUT:** otherwise.

### J.4 Running fits

- **Pipeline.** A's pipeline with the J content: A and T at m_R as real multiplets, i.e. ('15','1','1',½) and
  ('1','1','3',½) in the engine's complex-multiplet bookkeeping.
  - Spectral boundary relations at Λ.
  - A two-loop gauge fit.
  - n* fitted to M_h = 125.20 GeV: a coarse scan n ∈ {1.0, 1.5, 2.0, 2.5, 3.0}, then brentq in the bracketing
    interval. If no root, report at n = 1.9785.
  - Predictions M_t and m_ν3^min.
- **Engine rebinding** (this process only). E.CONTENTS['composite'] is replaced by a copy with the new scalar list and
  recomputed (b, bab). It is restored afterwards. This keeps the composite heavy spectrum and the tracked-coupling
  coefficients unchanged, and K-J6 checks that the swap is exact when the list is unchanged.
- **Label.** **COMPATIBLE** iff the gauge fit exists with m_R < Λ < M̄_Pl and m_ν3^min ≤ 0.20 eV (A-N's rule);
  otherwise **INCOMPATIBLE**. M_t is reported, with A-T's rule applied as a secondary, recorded reading.

## 4. Test LR

### LR.1 Structure

In the basis of `fst_check2`, with P = Γ₆Γ₇Γ₈ (a parity up to an SO(4) rotation):
- **(a)** P commutes with spin(6) and maps su(2)_L onto su(2)_R (tolerance 10⁻¹⁰).
- **(b)** P maps the menus W66 and W_E onto themselves (relative residual below 10⁻¹⁰).
- **(c)** The ν_R Majorana line D_maj:
  - commutes with su(2)_L;
  - P D_maj P⁻¹ lies in the menu and commutes with su(2)_R (the left-handed block);
  - D_maj ≠ ±P D_maj P⁻¹.
- **HOLDS** iff (a)–(c) all hold.

### LR.2 Spontaneous parity breaking

- **Scan.** L1 and L2, at the midpoint of D1's c_T window (L1: c_T = 0.17243; L2: c_T = 1.75λ₀), c_A = 0, M² = 64,
  λ_T = 0.5.
  - ρ/λ₀ ∈ {−1, −0.5, 0, …, 4}; ρ'/λ₀ ∈ {−1, 0, 1}; ρ''/λ₀ ∈ {−0.5, 0, 0.5}.
  - λ_TT = κ_T× = 0; 16 starts.
- **Label.** **ONE-SIDED(L)** iff there are non-ambiguous one-sided SM points. The ρ threshold is compared with D6.
- **Light-triplet check (recorded).** m_T² = −1, μ_T = 0.5, ρ = 3λ₀, κ_T× ∈ {0, 0.1, 1}. Record whether T_L = 0.

### LR.3 Running fit

- **Contents.**
  - **LR:** the J content plus X_L ('4','2','1',1) and T_L ('1','3','1',½).
  - **LR0:** X_L only.
- **Pipeline.** As J.4. With these contents, g_L = g_R holds exactly throughout the PS phase.
- **Label.** **FIT** iff the gauge fit for LR exists with m_R < Λ < M̄_Pl.

### LR.4 Recorded consequences (not decisive)

- **(i)** D7's ratio m_II/m_I, in both readings, at A's central values, with κ_L = 1 and ξ ∈ {10⁻³, 10⁻², 0.1, 1}.
- **(ii)** Strong CP. P sets θ_QCD = 0. With P-Hermitian Yukawas, θ̄ = 0 at tree level iff the bidoublet vacuum values
  are relatively real, which needs the declared Peccei–Quinn-breaking m₁₂² to be real (P implies this) and no
  spontaneous CP phase. Literature, from memory and not re-read: Babu–Mohapatra PRD 41 (1990) 1286;
  Maiezza–Nemevšek PRD 90 (2014) 095002.
- **(iii)** Domain walls. P breaks at m_R, so the walls must be inflated away (P broken before inflation ends, with
  T_RH < m_R) or removed by a small explicit breaking. Literature, from memory: Kibble–Lazarides–Shafi PRD 26 (1982)
  435.

## 5. Controls (all must pass before a verdict counts)

- **K-J0.** The frozen-prefix hash, and the engine sha256 726a5fa3….
- **K-J1.** The beta-function machinery reproduces:
  - (a) VA's (4,1,2) gauge boxes on the ν_R line: 99/32, 9/8, 9/8;
  - (b) the O(3) scalar loop 16π²β = 22λ_T² for the triplet;
  - (c) the SM doublet box (3/8)(2g⁴ + (g² + g′²)²).
- **K-J2.** The analytic gradients of V_J, V_LR and V_cone match central finite differences (relative 10⁻⁶) at random
  points.
- **K-J3.** At M² = 10⁴ and small X, minimising over (A, T) reproduces D1's ΔV (linear) and D2's (cone) to
  relative 10⁻³.
- **K-J4.** Stabiliser dimensions:
  - 12 for the SM configuration;
  - 13 for the line (X = 0, A on the (3,1) orbit, T ≠ 0);
  - the spread configuration's value is recorded.
- **K-J5.** The cone identities of D2 hold to 10⁻¹² on random X.
- **K-J6.** The engine and the swap:
  - the original content reproduces A's central point (m_R, Λ, g, n*, M_t) to relative 10⁻⁴;
  - the content swap with the scalar list unchanged is exact;
  - g₄(m_R) and λ_s(m_R) are recorded.
- **K-J7.** The minimiser:
  - (a) the decoupled X with L1 gives the spread vacuum at V = −1/(4(α + β/2)) to 10⁻⁸;
  - (b) A alone reproduces D4's orbit at a₃ = 0 on a grid.
- **K-LR1.** P3's parity facts are reproduced in the `fst_check2` basis. This is LR.1(a).

## 6. Variation set

- **J.2(a):**
  - M² ∈ {16, 256}, as the convergence record;
  - 32 starts on a 6 × 6 subgrid;
  - β at ±20 % (lock variants).
- **J.4 and LR.3:**
  - PS gauge running at one loop (A's V1);
  - matching at m_R/3 and 3m_R (A's V2).

  These are reported with the central fits and do not enter the labels.

## 7. Decision rules

- **J.1:** SELECTS or ANTI; SMALL or not.
- **J.2:**
  - WINDOW or NO-WINDOW for L1 and for L2;
  - CONE-NO-GO or SATURATION-WINDOW;
  - SIGN-FREE, which is exact by D1 at a₃ = κ_ATX = 0, with the subgrid check recorded.
- **J.3:** IN-CONSTRUCTION, EXTENSION or INPUT.
- **J.4:** COMPATIBLE or INCOMPATIBLE.
- **J verdict.**
  - **SUPPLIES:** WINDOW(L1) and WINDOW(L2), J.3 = IN-CONSTRUCTION, and J.4 COMPATIBLE.
  - **MODEL-BUILDING (both locks):** WINDOW(L1) and WINDOW(L2), J.4 COMPATIBLE, and J.3 ≠ IN-CONSTRUCTION.
  - **MODEL-BUILDING (Planck-run lock only):** WINDOW(L1), NO-WINDOW(L2), J.4 COMPATIBLE.
  - **FAILS:** NO-WINDOW(L1), or J.4 INCOMPATIBLE.
  - The cone outcome qualifies the verdict: it says whether the construction's own spectral arena admits the
    mechanism.
- **LR verdict.**
  - **CONSISTENT** iff LR.1 HOLDS, LR.2 is ONE-SIDED(L1), and LR.3 is FIT.
  - **OBSTRUCTED** otherwise, with the failing item named.

## 8. Stated priors (before any test computation)

| item | prior |
|---|---|
| J.1 SELECTS | 85 % |
| J.1 SMALL | 90 % |
| J.2 WINDOW(L1) | 85 % |
| J.2 WINDOW(L2) | 70 % |
| no upper edge in the full theory (L1) | 50 % |
| cone: CONE-NO-GO | 55 % (SATURATION-WINDOW 45 %) |
| J.3 | EXTENSION 80 %, INPUT 17 %, IN-CONSTRUCTION 3 % |
| J.4 COMPATIBLE | 75 % |
| J verdict | MODEL-BUILDING 70 %, FAILS 27 %, SUPPLIES 3 % |
| LR.1 HOLDS | 90 % |
| LR.2 ONE-SIDED(L1) | 90 % |
| LR.3 FIT | 85 % |
| LR verdict: CONSISTENT | 75 % |

## 9. What the outcomes mean

- **J = MODEL-BUILDING.**
  - An added adjoint sector, in practice the (1,1,3) triplet, makes the SM vacuum the global minimum whenever its
    exchange strength exceeds the lock, with no discrete sign.
  - The vacuum-shape bit becomes a field-content choice, like the triplets of the supersymmetric left–right
    literature. It is not derived from the construction.
  - The input count does not drop: the sign is replaced by a multiplet and a magnitude condition.
- **J = FAILS.** The adjoint route does not work in the construction's arena at the Planck-run lock.
- **Cone.**
  - CONE-NO-GO: in the spectral arena itself the mechanism also needs an independent positive double trace, which the
    a₄ action does not supply.
  - SATURATION-WINDOW: the effective-theory no-go is an artefact of treating the adjoint as heavy.
- **LR = CONSISTENT.** Parity can be adopted as an exact symmetry of the internal theory at no cost in charged
  gravitons.
  - U's left–right residue becomes spontaneous parity breaking.
  - LR.4 lists its consequences: the Σm_ν bound depends on the composite reading, strong CP, and domain walls.
- **LR = OBSTRUCTED.** Parity must be broken explicitly by the input.

(Results follow below; nothing above this line was edited after the run.)


## Results (appended 24 September 2026, after the runs)

### Files and hashes

- **Scripts:** `scripts/jl_common.py`, `jl_controls.py`, `jl_J_run.py`, `jl_LR_run.py`, `jl_fits.py`, and the supplementary
  `jl_supp_maps.py`. Every script checks the frozen prefix hash (`4efe6ac1…4477`) and the engine hash (`726a5fa3…`) at
  start-up, and both checks pass.
- **Logs** in `results/`:
  - `jl_controls_run1_output.txt` (aborted) and `jl_controls_run2_output.txt` (complete);
  - `jl_J_run_run1_output.txt` (aborted) and `jl_J_run_run2_output.txt` (complete);
  - `jl_LR_run_run1_output.txt`, `jl_fits_run1_output.txt`, `jl_supp_maps_run1_output.txt`.
- **Records:** `results/jl_controls.json`, `jl_J_run.json`, `jl_LR_run.json`, `jl_fits.json`, `jl_supp_maps.json`.
- **Output noise.** Lines prefixed `##` or printed by `fst_check2/3` in the logs are those modules' own import-time
  output.

### Verdicts under the frozen rules

| item | label | numbers it rests on |
|---|---|---|
| controls | all 9 **PASS** (run 2) | see below |
| J.1 | **SELECTS**, not SMALL | gauge box (c₁, c₂) = (9, 12) exactly; λ₂(m_R) = −0.0287 from zero at Λ |
| J.2(a), L1 | **WINDOW** | 216 of 256 grid points SM at M² = 64, none ambiguous |
| J.2(a), L2 | **WINDOW** | 177 of 256 SM at M² = 64 (one more is ambiguous) |
| J.2(b), cone | **CONE-NO-GO** | 0 of 289 SM at γ = 0, both for M² = 16 and 64 |
| sign-freeness | exact at a₃ = κ_ATX = 0 (D1) | with a₃ = ±0.5 and both signs of μ_A: 0 of 36 subgrid points change class for L1, 1 of 36 for L2 |
| J.3 | **EXTENSION** | no adjoint in either 272-dimensional menu; so(6,4) Killing form (+24, −21); tr Ω⁴ takes both signs on the null cone |
| J.4 | **COMPATIBLE** | m_R = 3.41 × 10¹³ GeV < Λ = 1.70 × 10¹⁵ GeV < M̄_Pl; m_ν3^min = 0.080 eV ≤ 0.20 eV |
| **J** | **MODEL-BUILDING (both locks)**, qualified by CONE-NO-GO | — |
| LR.1 | **HOLDS** | all residuals ≤ 2 × 10⁻¹⁴ |
| LR.2 | **ONE-SIDED** for L1 and L2 | 66 of 99 scan points each; D6 agreement 1.000 on all bounded points |
| LR.3 | **FIT** | m_R = 4.518 × 10¹³ GeV, Λ = 1.345 × 10¹⁵ GeV, g = 0.5345; g_L = g_R exactly at m_R |
| **LR** | **CONSISTENT** | — |

### Deviations and implementation choices

1. **Control run 1 (kept) had two problems. Both are fixed in run 2.**
   - *An orbit-label bug in K-J7(b).* The run-1 orbit test could not tell (3,1) from (2,2), since both have two small
     sorted eigenvalue gaps. The energies matched D4 exactly. It was replaced by `jl_common.orbit_of`.
   - *The run aborted at K-LR1.* Importing `cl_onefamily.py` raised MemoryError in its module-level bidoublet
     computation (line 61: a full-matrices SVD of a 30720 × 272 matrix), which neither LR.1 nor J.3 uses.
     - **DEVIATION from rule 3:** `cl_onefamily` is not imported.
     - The helpers used are re-implemented verbatim in `jl_common` (`_CLHelpers`, `finite_objects`): its lines 13–18,
       28–37, 40, 47–50, 54, 60 and 75.
     - `fst_check2` and `fst_check3` are imported unchanged.
   - Run 2 passes every control.
2. **J run 1 (kept)** aborted after J.1(i) on a console-encoding error in a print statement (the character ⊃). The
   character was replaced by "contains", and run 2 used PYTHONIOENCODING=utf-8. J.1(i) is identical in both runs.
3. **Implementation choices the protocol did not fix:**
   - the stabiliser rank counts singular values above 10⁻⁵ of the largest;
   - once s₂/s₁ < 10⁻⁵, the rank-one part of X enters the stabiliser;
   - every start is polished by a second L-BFGS-B pass;
   - LR.2 applies the random-box boundedness check (16 minimisations of V₄/|u|⁴) and records failing points as
     UNBOUNDED.
4. **A supplementary check, not pre-registered** (`jl_supp_maps.py`; it cannot change a verdict). It re-runs the four
   β ± 20 % maps of J.2(a), and records the triplet's saturation measure s_T = 2λ_T τ²/M² at the SM points. It was
   written after the L2 β − 20 % variant gave far fewer SM points (50) than the central map (177). Its central maps
   reproduce run 2 (216 for L1; 178 for L2, where the one ambiguous run-2 point resolves to SM with other random
   starts).

### Controls (run 2)

- **K-J0.** Frozen prefix and engine hashes: PASS.
- **K-J1.** PASS.
  - (a) The (4,1,2) boxes on the ν_R line are exactly 99/32, 9/8 and 9/8, with Casimirs 15/8 and 3/4.
  - (b) The O(3) triplet scalar loop is 22.000; C₂(adjoint) = 2 for SU(2) and 4 for SU(4).
  - (c) The SM doublet box agrees to 6 × 10⁻¹⁷.
  - The SU(4) adjoint's own coefficients are:
    - gauge box (c₁, c₂) = (9, 12);
    - scalar loop: 11 → (46, 0), 12 → (29, 24), 22 → (7.125, 7).
- **K-J2.** Analytic gradients of V_J, V_LR and V_cone agree with finite differences to 1.2 × 10⁻⁹: PASS.
- **K-J3.** At M² = 10⁴, the heavy exchange reproduces D1 and D2 to 2 × 10⁻⁹ on four X shapes: PASS.
- **K-J4.** Stabiliser dimensions: SM 12, line 13, spread 9, anti-aligned 8; LR one-sided (either side) 12. PASS.
- **K-J5.** The cone identities of D2 hold to 9 × 10⁻¹⁵ on 20 random X: PASS.
- **K-J6.** PASS.
  - A's central point is re-fitted to 2.5 × 10⁻¹¹ (n* = 1.9785371, M_t = 181.7402 GeV), and the content swap with an
    unchanged list is exact.
  - At m_R: g₄ = 0.569450, g_L = 0.541271, g_R = 0.538813, **λ_s(m_R) = 1.297978**. That is L2's λ₀; L2 is
    (α, β) = (−0.648989, 1.946967).
  - One-loop b = (b₄, b_L, b_R):
    - composite (−31/3, −3, −7/3);
    - J (−29/3, −3, −2);
    - LR (−28/3, −2, −2).
- **K-J7.** PASS.
  - (a) The decoupled X with L1 gives the spread vacuum at V = −7.510247960847, exactly as expected.
  - (b) The orbit of A alone agrees with D4 at λ₂ = ±0.2 and ±0.4.
- **K-LR1.** In the `fst_check2` basis, [P, spin(6)] = 0 and P swaps su(2)_L and su(2)_R exactly: PASS.

### J.1 The adjoint's orbit: SELECTS, not SMALL

- **(i) Tree level (recorded).** 3813 of 4000 points are bounded. The global minimum lies on the (3,1) orbit at
  **3496 of them (91.7 %)**, and on (2,2) at 317. At a₃ = 0 the D4 boundary (λ₂ < 0 ⟺ (3,1)) is reproduced at all 18
  test points. So the cubic makes SU(3) × U(1) the generic tree-level vacuum, not just the λ₂ < 0 half.
- **(ii) One loop.** The gauge box is 16π²β_λ1 ⊃ 9g⁴ and 16π²β_λ2 ⊃ 12g⁴, i.e. 16g⁴ along the (3,1) orbit against
  12g⁴ along (2,2).

  | ultraviolet start | g₄ there | λ₁(m_R) | λ₂(m_R) | favoured orbit |
  |---|---|---|---|---|
  | zero at Λ | 0.5339 | −0.0218 | −0.0287 | (3,1) |
  | zero at M̄_Pl | 0.4747 | −0.0842 | −0.1021 | (3,1) |

  - Gauge loops alone drive the adjoint toward SU(3) × U(1) (SELECTS). The effect is not small (SIZE = 0.029 > 0.01).
  - Both quartics come out negative. So a neutral ultraviolet start ends in a radiative instability along the (3,1)
    orbit, a Coleman–Weinberg-type breaking in the right direction.

### J.2 Alignment of the heavy condensate

- **(a) Linear arena, heavy-adjoint scan (decisive): WINDOW for L1 and for L2.**

  | lock | M² | SM points (of 256) | agreement with D1 where the EFT is bounded (40 points) | SM beyond D1's boundedness edge |
  |---|---|---|---|---|
  | L1 | 4 | 129 | 0.700 | 129 of 216 |
  | L1 | 16 | 197 | 0.850 | 191 of 216 |
  | L1 | **64** | **216** | 0.975 | 205 of 216 |
  | L1 | 256 | 219 | 1.000 | 207 of 216 |
  | L2 | 4 | 136 | 0.900 | 134 of 216 |
  | L2 | 16 | 170 | 1.000 | 164 of 216 |
  | L2 | **64** | **177** (+1 ambiguous) | 1.000 | 171 of 216 |
  | L2 | 256 | 180 | 1.000 | 174 of 216 |

  - **Lower edge.** It follows D1: the SM vacuum appears once c_A + c_T > β.
    - For L1 at c_A = 0, the SM appears from c_T = 1.4λ₀ (D1: β/λ₀ = 1.353).
    - For L2 it appears from c_T = 1.6λ₀ (D1: 1.5).
    - Convergence to D1 is monotone in M².
  - **No upper edge in c_T.** For both central locks there is none within the grid: the SM persists far beyond D1's
    effective-theory boundedness edge. Once the effective quartic along the SM line turns negative, the condensate
    grows until the adjoints' own quartics saturate it. The triplet saturation measure s_T at the SM points reaches
    1.26 (median 0.41, L1) and 1.25 (median 0.50, L2).
  - **The (15,1,1) alone never aligns.** The c_T = 0 column is spread for every c_A up to 3λ₀, for both locks. Combined
    with the triplet, it lowers the triplet threshold: for L1 at c_A ≥ 1.6λ₀, c_T = 0.2λ₀ suffices.
  - **A strong colour adjoint can hurt** (supplementary maps).
    - For L2 with β − 20 %, the total quartic α + β = 0.909 is weaker. There every point with c_A ≥ 1.4λ₀ is spread,
      and the SM count falls to 50. The c_A = 0 row still turns SM once c_T exceeds β.
    - The other three variants keep large windows: L1 β + 20 %: 210; L1 β − 20 %: 191; L2 β + 20 %: 188.
  - **Starts and signs.**
    - 32 starts on the 6 × 6 subgrid change no class, and the energies agree to 3 × 10⁻¹⁵.
    - The sign check (a₃ = ±0.5, μ_A = ±) changes the class at 0 of 36 subgrid points for L1 and 1 of 36 for L2.
- **(b) Cone arena: CONE-NO-GO.**
  - At γ = 0 all 289 grid points have the spread vacuum, for M² = 16 and 64. The full theory, including saturation,
    confirms D2's no-go.
  - At γ = 0.1b a window opens:
    - 17 points (M² = 16) and 22 points (M² = 64), all with c_A ≤ 0.5 and c_T ≥ 2.0–2.25;
    - it extends to c_T = 4, beyond D2's effective-theory cells, again by saturation (|A|√λ_A1/M up to 0.53).
- **(c) Light-adjoint scan (recorded): all 132 points are spread.**
  - Here m_A² = m_X² and the triplet is decoupled.
  - At comparable scales, the colour adjoint's vacuum is dragged into the condensate's own colour-breaking shape (the
    (2,2) or a generic orbit), for both signs of λ₂ and a₃ and all |μ_A| ≤ 2.
  - D3's colour splitting would need the adjoint's vacuum scale to dominate the condensate's (two-step breaking). That
    ordering was not in this scan.
- **(d) Random box (recorded).**
  - L1: SM 102, spread 194, unbounded 4, i.e. 34.5 % SM among bounded points.
  - L2: SM 107, spread 188, none 1, unbounded 4, i.e. 36.1 %.

### J.3 Origin of the adjoint: EXTENSION

- **(a) The Dirac menu.** Calibrated on the 16, both 272-dimensional menus (reading-A W66 and the Euclidean W_E)
  decompose as

  (1,2,2) 8 + (15,2,2) 120 + (6,1,1) 24 + (10,1,3) 60 + (10,3,1) 60,

  exactly the table of `notes/step2_result.md` §3. There is no (15,1,1), (1,1,3) or (1,3,1). The Casimirs commute to
  2 × 10⁻¹⁴.
- **(b) The fibre-algebra adjoint.**
  - so(6,4) has dimension 45. Its compact part is 21 = 15 + 3 + 3 and its non-compact part 24 = (6,2,2). The
    Killing-form signature is (+24, −21).
  - On the null cone of tr Ω², tr Ω⁴/|Ω|⁴ takes values in [−0.120, +0.141] (20 000 points). So an SO(6,4)-invariant
    quartic potential with a tr Ω⁴ term is unbounded, and the rest is flat along null directions: the multiplet's
    couplings must be free.
- **(c) The gauge–Higgs portal** (D5 confirmed).
  - W ∝ Y: the unique zero-cost component is the lepton component with Y = 0.
  - W ∝ B−L: quarks are cheapest (1/9 against 1), so the condensate anti-aligns.
  - W ∝ T3R: the cost is uniform (1/4), so it is blind.

### J.4 Running fits: COMPATIBLE

| content | variant | n* | M_t (GeV) | m_R (GeV) | Λ (GeV) | g | m_ν3^min (eV) |
|---|---|---|---|---|---|---|---|
| J | central | 1.98561 | 182.120 | 3.408 × 10¹³ | 1.700 × 10¹⁵ | 0.53042 | 0.0801 |
| J | V1 (PS gauge one loop) | 1.98638 | 182.147 | 3.451 × 10¹³ | 1.813 × 10¹⁵ | 0.53002 | 0.0791 |
| J | V2a (matching m_R/3) | 1.98561 | 182.120 | 1.022 × 10¹⁴ | 1.700 × 10¹⁵ | 0.53042 | 0.0255 |
| J | V2b (matching 3m_R) | 1.98561 | 182.120 | 1.136 × 10¹³ | 1.700 × 10¹⁵ | 0.53042 | 0.2510 |

- **Adding the adjoints** moves Λ up by 39 % and m_R down by 11 % relative to A. The fit stays perturbative and
  PS-bounded.
- **Secondary A-T reading:** M_t = 182.12 GeV, 9.55 GeV off against an allowance of 0.61 GeV (FAIL, as in A). The
  adjoints do not touch the sum-rule failure.

### LR.1 Structure: HOLDS

- **(a)** P = Γ₆Γ₇Γ₈ is unitary, commutes with spin(6) (residual 0), and swaps su(2)_L and su(2)_R (residual 0). It
  commutes with the real structure: PJ = +JP.
- **(b)** P maps W66 and W_E into themselves (worst relative residuals 1.6 × 10⁻¹⁴ and 1.6 × 10⁻¹⁴).
- **(c)** The ν_R Majorana line D_maj:
  - commutes with su(2)_L (4 × 10⁻¹⁶), but not with su(2)_R;
  - P D_maj P⁻¹ lies in W66 (2 × 10⁻¹⁵) and commutes with su(2)_R (4 × 10⁻¹⁶);
  - |D ∓ PDP⁻¹|/|D| = √2 for both signs, so the image is orthogonal to D.
- **Reading.** The parity of the fibre is an automorphism of the construction's finite menu. It carries the right-handed
  Majorana term onto a left-handed one inside the same menu.

### LR.2 Spontaneous parity breaking: ONE-SIDED for L1 and L2

- **Scan points.**
  - L1: c_T = 0.172428.
  - L2: c_T = 2.271462.
  - c_A = 0, M² = 64 in both.
- **Result for both locks.**
  - 66 of 99 points have a one-sided SM vacuum.
  - The remaining points are two-sided (T) near threshold or UNBOUNDED at very negative ρ.
  - On every bounded point, the classification agrees with D6's thresholds ρ/λ₀ > 0.3236 (L1) and 0.2500 (L2), with
    ρ + ρ′ above the same value.
  - ρ″ (the det term) only moves the unbounded boundary.
- **Light-triplet check (recorded).** With m_T² = −1 and μ_T = 0.5:
  - the empty side's triplet condenses (|τ| ≈ 0.66–0.85) at κ_T× = 0 for both locks, and at κ_T× = 0.1 for L2;
  - it is zero at κ_T× = 0.1 for L1, where t_s is large, and at κ_T× = 1 for both;
  - that is exactly D6's condition κ_T× t_s > |m_T²|;
  - in all six cases the X vacuum is spread, because the small portal μ_T = 0.5 is below the alignment threshold.

  This confirms D6: parity favours the heavy-triplet exchange regime.

### LR.3 Running fit: FIT

| content | n* | M_t (GeV) | m_R (GeV) | Λ (GeV) | g | m_ν3^min (eV) |
|---|---|---|---|---|---|---|
| LR (X_L, T_L + J content) | 1.99757 | 182.190 | 4.518 × 10¹³ | 1.345 × 10¹⁵ | 0.53447 | 0.0604 |
| LR0 (X_L only) | 1.98835 | 181.861 | 4.518 × 10¹³ | 1.138 × 10¹⁵ | 0.53368 | 0.0599 |

- **m_R is fixed by SM data alone.** With b_L = b_R, g_L = g_R holds exactly throughout the PS phase: 0.540744 at
  m_R. So m_R is fixed by the SM couplings, identically for LR and LR0. It is also the Planck record's S3 value
  (4.52 × 10¹³ GeV).
- **Variants:** V1 gives M_t 182.21 GeV; V2a and V2b change only m_R and m_ν3 (0.019 and 0.189 eV).

### LR.4 Recorded consequences

- **(i) Type II, at A's central values.** M_N = 1.4845 × 10¹⁴ GeV, y_ν(M_N) = 0.68958, w = 2m_R/g_R =
  1.418 × 10¹⁴ GeV, f = M_N/w = 1.0466, κ_L = 1.

  | ξ = μ_Φ/w | m_II/m_I, R1 (composite) | m_II/m_I, R2 (reduced) |
  |---|---|---|
  | 10⁻³ | 1.8 × 10⁻⁵ | 5.3 × 10⁹ |
  | 10⁻² | 1.8 × 10⁻³ | 5.3 × 10¹⁰ |
  | 0.1 | 0.184 | 5.3 × 10¹¹ |
  | 1 | 18.4 | 5.3 × 10¹² |

  - m_II = m_I at ξ = 0.233 (R1) and at ξ = 1.9 × 10⁻¹³ (R2).
  - In the composite reading, a natural trilinear gives type II of the same order as type I, with a free phase. The
    lower bound m_ν3 ≥ 0.0707 eV (hence Σm_ν ≥ 0.17 eV) then stops being a bound.
  - In A's reduced reading, parity needs a 10⁻¹³ tuning.
- **(ii) Strong CP and (iii) domain walls:** as in the protocol. No computation.

### Combined reading (24 September 2026)

- **J.** An added adjoint sector can supply the missing vacuum shape, but it is not derived.
  - *What works.* The SU(2)_R triplet (1,1,3) carries the effect. Its tree-level exchange gives the condensate the Li
    sign automatically, with no sign choice. The SM vacuum is then the global minimum whenever its strength exceeds
    the lock (c_T > β). In the full theory there is no upper edge, and it holds at the construction's spectral
    strength (L2) as well as at the Planck-run lock (L1).
  - *What doesn't.* The colour adjoint (15,1,1) does not work alone, and can hurt when strong. But its own vacuum is
    SU(3) × U(1) over 92 % of its tree-level box, and gauge loops select that orbit radiatively.
  - *Status.* This is the non-supersymmetric counterpart of the Aulakh–Benakli–Senjanović triplet. The construction
    does not produce these fields: they are absent from its finite menu, and the fibre algebra's adjoint cannot carry
    an invariant potential. So they are an extension with free couplings.
  - *The spectral arena itself.* In the cone arena, the mechanism also needs an independent positive double trace
    (CONE-NO-GO at γ = 0).
  - *The input count.* The vacuum-shape bit becomes a field-content choice plus a magnitude condition. The count does
    not drop, but the input is no longer a sign.
- **LR.** Parity can be adopted as an exact symmetry of the internal theory.
  - It is the fibre's own Pin parity: it commutes with colour, swaps SU(2)_L and SU(2)_R, and maps the finite menu onto
    itself.
  - The one-sided vacuum is generic.
  - The fit is healthy: g_L = g_R, with m_R = 4.5 × 10¹³ GeV fixed by SM data.
  - U's left–right residue becomes spontaneous parity breaking.
  - In the composite reading, parity also removes the Σm_ν tension of test A at no tuning.
- **Unchanged.** The top-mass failure of the spectral boundary relations (M_t ≈ 182 GeV) is untouched by either
  addition.

### Stated priors against outcomes

| item | stated prior | outcome |
|---|---|---|
| J.1 SELECTS | 85 % | SELECTS |
| J.1 SMALL | 90 % | **not small** (0.029) |
| J.2 WINDOW(L1) | 85 % | WINDOW |
| J.2 WINDOW(L2) | 70 % | WINDOW |
| no upper edge (L1) | 50 % | none within the grid |
| cone: CONE-NO-GO | 55 % | CONE-NO-GO |
| J.3 EXTENSION | 80 % | EXTENSION |
| J.4 COMPATIBLE | 75 % | COMPATIBLE |
| J verdict: MODEL-BUILDING | 70 % | MODEL-BUILDING (both locks) |
| LR.1 HOLDS | 90 % | HOLDS |
| LR.2 ONE-SIDED(L1) | 90 % | ONE-SIDED |
| LR.3 FIT | 85 % | FIT |
| LR verdict: CONSISTENT | 75 % | CONSISTENT |

## Erratum (30 October 2026, spectral-action audit; not part of the frozen protocol or of the run)

Source: `notes/spectral_action_audit_2026-10-30/NOTE.md` §3 (finding P-1), confirmed by a verifier.
No verdict, label or grade changes. Appended below everything else; the bytes above are unchanged.

- **The top-mass read-out (P-1).** These runs used `scripts/pt_engine.py`, which reads the couplings at the fixed
  scale 172.57 GeV; the NNLO pole-mass fit it inverts is defined at μ = M_t. Read at μ = M_t, with n* refitted, each
  M_t moves down by about 0.4 GeV. The values below are linear estimates from the runs' own n-scans
  (`notes/spectral_action_audit_2026-10-30/working/V1/V1_report.txt`, item 1):
  - J central (l.719): ≈181.7 GeV, not 182.120. J.4's secondary A-T reading (l.726) misses by ≈9.1 GeV, not 9.55:
    FAIL stands. The J variants (l.720–722) move by the same amount.
  - LR (l.765): ≈181.8 GeV, not 182.190. LR0 (l.766): ≈181.45 GeV, not 181.861.
  - No verdict changes; none of these digits is printed in a paper.
