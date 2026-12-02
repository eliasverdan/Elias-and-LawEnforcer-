# The Majorana Hessian at the physical hierarchy (the CCvS tension) — frozen protocol (27 September 2026)

*Written at the author's request ("do the computations in order"; the first is item 2's check). It precedes any
computation for this protocol. Everything above the marker line at the end is frozen. Results are appended below it.
Deviations are recorded there, and the verdict under the frozen rules is always reported first.*

*Amended once before any computation or code. The first freeze (prefix `bfd2cced…c9bfd`) asked finite differences for
a precision they cannot reach at ε = 10⁻⁶. It also described the X-block modes as if (F, S) were symmetric. Rule 4,
H1 and H2 were corrected and the protocol re-frozen. No script existed and nothing had been run.*

## 0. Purpose, rules and inputs

### 0.1 The question

- **Item 2 of the 27 Sep strategy.** Can the vacuum shape D5 be treated as kinematics, i.e. as a choice of background,
  the way a spacetime topology is? That requires the D5 vacuum to be *stable* under the fluctuations the theory
  allows. If it is a saddle, D5 has to restrict the fluctuation space (a hard constraint), or be superselected.
- **The open tension (F-T).** `notes/missing_ingredients_2026-09-22/working/R4_referee.md` headline 6 and §7:
  - CCvS (arXiv:1304.8050, local text `working/stage4/lit/ccvs_1304.8050.txt` l.2067–2115) state that the SM vev is a
    local minimum, with a non-negative Hessian in the Δ directions. This is at hand-picked Yukawas (k_ν = k_e = 1,
    k_νR = k_u = k_d = 2) with the Dirac vev comparable to the Majorana vev.
  - The lock theorem makes rank one a fixed-norm *maximum*.
  - The referee's missing computation: "CCvS's Δ-Hessian at the physical hierarchy v/w ~ 10⁻¹²".
- **Q.** On the corpus's own general-seed fluctuation space, is the SM (D5) vacuum a local minimum of the spectral
  potential at the physical hierarchy, or a saddle? Does the same model reproduce CCvS's non-negative Δ-Hessian at
  their point?

### 0.2 The model (the corpus's, unchanged in content)

- **Field space.** The general charge-preserving seed of `scripts/vacuum_general_seed.py`, for one family: a bidoublet F
  (complex 2×2, 8 real), a colour matrix S (Hermitian 4×4, 16 real) and the precursor X (complex 4×2, 16 real). That
  is 40 real coordinates, the rank the corpus certified (`generic_total_real_coordinate_rank` = 24 + 16).
- **Dirac block.** B = 1₄ ⊗ (y_u F + y_d F̃) + S ⊗ ((y_ν − y_u) F + (y_e − y_d) F̃), with F̃ = −QB₂ F̄ QB₂ and
  QB₂ = [[0,1],[−1,0]]. Index order: colour ⊗ weak, with lepton = colour index 3.
- **Majorana block.** H = composite(X), H_(Ia,Jb) = X_(J,a) X_(I,b).
- **Traces** (certified identities A3_general_trace2/4, with K = B†B and HH = HH†):
  - Tr D² = 4 tr K + 2‖H‖²;
  - Tr D⁴ = 4 tr K² + 8 tr(K·HH) + 2 tr(HH²).
- **Potential.** V = c₄ Tr D⁴ − c₂ Tr D², plus, where stated, the declared Dirac-sector tuning term δ·4 tr K. That is the
  second f₂Λ² tuning the corpus lists as an input. It is needed because at any stationary point of the untuned
  potential every non-zero Dirac mass sits at the Majorana scale.
- **Kinetic metric.** G(dq, dq) = Tr(dD)² = 4‖dB‖² + 2‖dH‖². This is the corpus's convention K = ½Tr(D_μD)² =
  ½G_AB D_μq^A D_μq^B.
- **Mass-squared values** are the generalized eigenvalues of (Hess V, G). Gauge directions are the tangent vectors of
  the SU(4) × SU(2)_L × SU(2)_R orbit (F → U_L F U_R†, S → U₄ S U₄†, X → U₄ X U_Rᵀ).
- **The Δ block** is the 16-dimensional X block: CCvS's Δ is our precursor X, with k_νR absorbed.

### 0.3 Pre-registered analytic claims (derived by hand before any computation)

- **(a) Aligned vacua.** Take F = v Pu (so F̃ = v Pd), S = s E₃₃ and X = r e₃ ⊗ e₀.
  - The Dirac masses on the right-handed states are diagonal:
    - m(q_R^u) = y_u v and m(q_R^d) = y_d v per colour;
    - m(ν_R) = (y_u + s(y_ν − y_u)) v;
    - m(e_R) = (y_d + s(y_e − y_d)) v.
  - HH = (XX†)_colour ⊗ (XᵀX̄)_isospin as a tensor product. At the vacuum it is r⁴ on the ν_R line.
  - At the CCvS point below, s = 2 makes the whole lepton Dirac block vanish for every F. So the Σ direction that
    restores lepton masses is expected to be tachyonic in the full 40-dimensional Hessian (V ≈ δ⁴/2 − 2δ² along
    s = 2 − δ). CCvS's claim concerns only the Δ block. This expectation is recorded, not verdict-bearing.
- **(b) The six shape directions.** These are X = r e₃⊗e₀ + ε e_j⊗e₁ with j = 0, 1, 2 and complex ε (six real
  directions). At an X-stationary aligned vacuum their mass-squared is
  m²_shape = −2c₂ + 4c₄ (m(e_R)² + m(u_R)²).
  - The first term is the pure Majorana tachyon (corpus A2).
  - The second is the portal 8c₄ tr(K·HH), because the variation puts weight r²|ε|² on e_R and on u_R^j.
- **(c) The CCvS point** is c₂ = 2, c₄ = 1, (y_ν, y_e, y_u, y_d) = (1, 1, 2, 2), v = 1/2, s = 2, r = 1. This matches
  their φ = 1/2, Σ = 2 and k_νR Δ² = 2·(1/√2)² = 1. The point:
  - is stationary in all 40 directions;
  - has massless leptons: m(ν_R) = m(e_R) = 0, while m(u_R) = 1 = r²;
  - so m²_shape = −4 + 4·(0 + 1) = 0. The six shape directions are *exactly marginal*, and CCvS's "non-negative" holds
    as equality.
- **(d) The physical hierarchy.** With the tuning term, any Dirac masses m_D ≤ ε·r² are possible. Then
  m²_shape = −2c₂ + O(ε² c₂).
  - The physical ε is (m_t/M_R) ~ 2 × 10⁻¹², so the correction is ~ 10⁻²³ relative.
  - That gives six tachyons at the physical hierarchy, hence a saddle.
  - The crossover to stability is m(e_R)² + m(u_R)² ≥ c₂/(2c₄) = r⁴: a Dirac mass at least the Majorana scale.

### 0.4 Rules

1. **Freezing.** Nothing above the marker changes after freezing (sha256 of the prefix up to and including the marker
   text). `scripts/phh_common.py` checks it at start-up.
2. **Files.**
   - Scripts: `scripts/phh_common.py`, `scripts/phh_run.py`.
   - Logs: `results/phh_run_runN_output.txt`, one per run, with failed runs kept.
   - Record: `results/phh_run.json`.
3. **Runtime.** CPython 3.12 (`…\codex-primary-runtime\dependencies\python\python.exe`) with `scripts/_deps`, and
   `PYTHONIOENCODING=utf-8`. numpy only. No corpus engine is imported: the model is re-implemented in numpy and tied to
   the corpus's certified numbers by the controls.
4. **Numerics.**
   - V is a polynomial of degree ≤ 8 in the coordinates, so V(q + t·d) is a degree-8 polynomial in t. Gradients and
     Hessians are taken exactly by fitting it through 11 equispaced points on [−τ, τ] (τ = 0.5), with mixed entries by
     polarisation.
   - Central finite differences with Richardson extrapolation (h = 10⁻³, 5 × 10⁻⁴) are a cross-check at ε ≥ 10⁻³,
     agreeing to 10⁻⁶ relative.
   - Metrics come from exact linearisations.
   - Eigenvalues within 10⁻⁶·c₂ of zero count as zero. Comparisons with an analytic value carry a numerical floor of
     10⁻⁹·c₂.
5. **Crash protection.** Each control and test runs in its own guarded block. A crash makes only that part
   INCONCLUSIVE.
6. **Reporting.** Every verdict states the numbers it rests on.

### 0.5 Controls (all must pass before the verdict counts)

- **K1 (traces).** For the corpus's three-family sample (F, S, X, Y_u, Y_d, Y_n, Y_e, R of `vacuum_general_seed.py`
  l.58–62, with H = composite(X) ⊗ R), the numpy traces equal the certified Tr D² = 46368 and Tr D⁴ = 63195696 to
  10⁻⁹ relative.
- **K2 (the universal seed's Hessian).** Take equal Yukawas, a quaternionic φ = F + F̃ (4 real) and X (16 real), at
  c₂ = 2, c₄ = 1.
  - The generalized spectrum at the PS rank-one saddle must be {−7/2:4, −4:6, 0:9, 8:1}.
  - At the equal rank-two point it must be {−2:4, 0:12, 8:4}.
  - These are the certified values of `results/correlated_vacuum_run3_output.txt`.
- **K3 (general-seed pure-Majorana shape mass).** With F = 0 and X = r e₃⊗e₀ X-stationary, the six shape eigenvalues
  equal −2c₂ (corpus A2).
- **K4 (gauge zero modes).** At every stationary point used, the gauge tangent vectors are null directions of Hess V
  (to 10⁻⁶ relative). At the CCvS point their span has dimension 12.

### 0.6 Tests

- **The shape eigenvalues.**
  - At an aligned configuration they are the generalized eigenvalues of the X-block problem restricted to the
    six-dimensional shape subspace of 0.3(b). That subspace is a separate charge sector (a colour triplet, R-isospin
    down), so it does not mix with the rest.
  - At a random (F, S) they are the cluster of X-block eigenvalues within 10ε²c₂ + 10⁻⁹c₂ of −2c₂.
  - The other X-block modes (radial, phase, SU(2)_R and colour rotations of the condensate at fixed (F, S)) are
    reported. At non-symmetric (F, S), the colour and SU(2)_R rotations are not zero modes of the X block.
- **H1 (CCvS control).**
  - At the point of 0.3(c): the gradient vanishes (40 directions, 10⁻⁸).
  - REPRODUCED if the six shape eigenvalues are ≥ −10⁻⁶·c₂. Expected: all six equal 0 (marginal).
  - Recorded:
    - whether the full X-block (Δ-block) spectrum at fixed (F, S) is non-negative, which is CCvS's literal claim;
    - the full 40-dimensional spectrum.
- **H2 (physical hierarchy).**
  - The tuned potential at ε ∈ {10⁻¹, 10⁻², 10⁻³, 10⁻⁶}, with ε = max Dirac mass / r².
  - Configurations:
    - (i) the aligned benchmark with the CCvS Yukawa pattern scaled;
    - (ii) three random (F, S) with Dirac singular values ≤ ε r², with X at its conditional stationary point (Newton in
      the X block, starting from r e₃⊗e₀).
  - SADDLE if exactly six shape eigenvalues satisfy |m² + 2c₂| ≤ 10ε²c₂ + 10⁻⁹c₂ at every ε ≤ 10⁻². The formula then
    extrapolates to the physical ε.
  - Recorded: any other X-block eigenvalue below −10⁻⁶c₂. These are O(ε²) alignment modes of the condensate relative
    to the Dirac structure, not part of the D5 question.
- **H3 (crossover).**
  - Along the aligned family (CCvS Yukawa pattern, s = 2, v scanned with the tuning), the shape eigenvalue equals
    −2c₂ + 4c₄(m(e_R)² + m(u_R)²) to 10⁻⁶ relative at five values of v.
  - It crosses zero where m(u_R)² + m(e_R)² = r⁴.

### 0.7 Verdicts

- **SADDLE AT THE PHYSICAL HIERARCHY.** K1–K4 pass, H1 reproduces CCvS, and H2 gives six tachyons consistent with
  −2c₂ + O(ε²).
- **MINIMUM AT THE PHYSICAL HIERARCHY.** H2 finds no negative X-block eigenvalue at ε ≤ 10⁻⁶.
- **CCvS NOT REPRODUCED.** H1 finds a shape eigenvalue below −10⁻⁶ c₂ at their point. H2 is still reported.
- **INCONCLUSIVE.** A control fails.

### 0.8 Stated priors (before any computation)

| item | prior |
|---|---|
| K1–K4 pass | 90 % |
| H1: shape eigenvalues exactly 0 at the CCvS point | 80 % |
| H3: formula confirmed | 90 % |
| Verdict SADDLE / MINIMUM / CCvS NOT REPRODUCED / INCONCLUSIVE | 85 / 2 / 5 / 8 % |

### 0.9 What the outcomes mean

- **SADDLE.**
  - D5 cannot be a background-only choice at the physical hierarchy. Treating the vacuum shape as kinematics means
    restricting the Majorana field to the D5 orbit (a hard constraint on field space), or superselecting it.
  - F-T is resolved as a regime difference. CCvS's minimum needs Dirac masses at the Majorana scale, and at their
    example point it is marginal, with massless leptons.
- **MINIMUM.** D5 can be a background choice. The lock theorem's preference would then be only global, not local.
- **CCvS NOT REPRODUCED.** Either the model differs from theirs, or their claim fails in this model. Report which
  eigenvalues fail, and do not interpret further.

(Results follow below; nothing above this line was edited after the run.)

## Results (27 September 2026)

**Verdict under the frozen rules: SADDLE AT THE PHYSICAL HIERARCHY.** All four controls pass. CCvS's point is
reproduced: the six shape eigenvalues are exactly 0 there. At every ε ≤ 10⁻² the six shape eigenvalues sit at
−2c₂ + O(ε²), for the aligned benchmark and for three random Dirac configurations.

### Files, hashes, runs

- **Protocol prefix.** `638e6504…a082c9`, checked at start-up by both runs (PASS).
- **Code.** `scripts/phh_common.py` `31c2592e…21eb3` (unchanged between runs) and `scripts/phh_run.py`:
  - run 1: `5305c7ef…8cd02`;
  - run 2: `34deaea3…564a`.
- **Logs.** `results/phh_run_run1_output.txt` and `results/phh_run_run2_output.txt`.
- **Record.** `results/phh_run.json` is run 2's (`a04ddbee…f928`).
- **Runtime.** Codex CPython 3.12.14, numpy 2.5.3.

### Deviations (implementation only; the frozen rules did not change)

1. **Run 1's X-block Newton did not converge for the random configurations.**
   - It took at most 25 full Newton steps, with no step control. In eight of the nine random solves at ε ≥ 10⁻³,
     |grad_X| ended between 1.5 × 10⁻⁴ and 0.12.
   - The cause: the condensate's alignment modes relative to a generic Dirac structure have curvature O(ε²), so the
     full Newton step overshoots.
   - Run 2 uses a trust-region step (norm ≤ 0.05), up to 400 steps, and stops at |grad_X| < 10⁻¹¹. Every random
     solve converged, with |grad_X| ≤ 1.0 × 10⁻¹¹ in 0–196 steps.
   - Run 1's verdict was already SADDLE. Its shape clusters differ from run 2's only at O(ε²).
   - Run 2 is the record.
2. **Choices the protocol left open, disclosed.**
   - **The random configurations (H2 ii)** use generic Yukawas (y_u, y_d, y_ν, y_e) = (1.3, 0.7, 0.9, 1.1), so that no
     accidental quark–lepton symmetry is present.
     - F and S are Gaussian. F is then scaled so that the largest Dirac singular value ‖B‖₂ equals ε (with r = 1).
     - X starts at e₃⊗e₀.
     - The tuning term δ is not included for them. It depends on B only, so it does not enter the X-block
       Hessian at fixed (F, S), which is what H2 tests.
   - **The aligned benchmark (H2 i)** is the CCvS pattern with v = ε/2 and s = 2, so that m(u_R) = ε, m(e_R) = 0, and
     δ = c₂ − 8c₄v².
3. **The 40-dimensional spectrum at the CCvS point** is taken on the range of the kinetic metric G.
   - G has five null coordinates there:
     - the four anti-quaternionic directions of F (y_u = y_d, and the lepton block vanishes at s = 2, so B sees only
       F + F̃);
     - one F·(2 − S) redundancy.
   - The Hessian is also null on them (residual 7.4 × 10⁻¹²), so they are redundant coordinates, not modes.

### Controls

| control | result |
|---|---|
| K1 traces | Tr D² = 46368.000000 and Tr D⁴ = 63195696.000000 (certified 46368, 63195696) → **PASS** |
| K2 universal seed | PS rank one: {−4:6, −7/2:4, 0:9, 8:1}; equal rank two: {−2:4, 0:12, 8:4}, both equal to the certified spectra (\|grad\| ≤ 3.6 × 10⁻¹⁴) → **PASS** |
| K3 pure-Majorana shape mass | six eigenvalues −4.000 at (c₂, c₄) = (2, 1) and −6.000 at (3, 0.7), i.e. −2c₂ → **PASS** |
| K4 gauge | V changes by −8.9 × 10⁻¹⁶ under a finite SU(4) × SU(2)_L × SU(2)_R rotation; at the CCvS point the gauge span has rank 12, and the gauge vectors are Hessian-null to 2.8 × 10⁻¹⁵ → **PASS** |

### H1, the CCvS control: REPRODUCED

- **Stationarity.** The point is stationary in all 40 directions: max |grad| = 4.9 × 10⁻¹⁴.
- **Dirac masses** on the R states: 1 on the six quark states and 0 on ν_R and e_R, as 0.3(c) predicted (massless
  leptons).
- **The six shape eigenvalues are 0** to 5.7 × 10⁻¹³. That is exactly marginal, as pre-registered.
- **The full X-block (Δ-block) spectrum** at fixed (F, S) is {0:9, 4:6, 8:1}. It is non-negative, which is CCvS's
  literal claim.
- **The full 40-dimensional spectrum** (on the 35-dimensional range of G) is {−2:1, 0:18, 5:6, 8:10}.
  - The one negative mode is the Σ direction s = 2 − δ, with V'' = −4.000000 and metric 2.000000, so m² = −2.
  - This is the tachyon recorded in 0.3(a): moving Σ off 2 restores the lepton Dirac masses and lowers V.
  - So CCvS's point is a minimum only of the Δ block. It is a saddle of the full potential through Σ (recorded, not
    verdict-bearing).

### H2, the physical hierarchy: SADDLE condition met

| configuration | ε = 10⁻¹ | 10⁻² | 10⁻³ | 10⁻⁶ |
|---|---|---|---|---|
| aligned (prediction −4 + 4ε²) | 6 × −3.96 | 6 × −3.9996 | 6 × −3.999996 | 6 × −4.000000 |
| random #0 | −3.991, −3.977, −3.974 (pairs) | −3.99991, −3.99977, −3.99974 | −3.9999991, …, −3.9999974 | 6 × −4.000000 |
| random #1 | −3.991, −3.987, −3.955 | −3.99991, −3.99987, −3.99955 | −3.9999992, …, −3.9999955 | 6 × −4.000000 |
| random #2 | −3.974, −3.969, −3.939 | −3.99974, −3.99969, −3.99939 | −3.9999974, …, −3.9999939 | 6 × −4.000000 |

- **The count.** Exactly six eigenvalues lie within 10ε²c₂ + 10⁻⁹c₂ of −2c₂ in every row at every ε ≤ 10⁻². At an
  aligned point they match −2c₂ + 4c₄ m(u_R)² to 10⁻¹².
- **No other negative X-block eigenvalue** occurs. The recorded O(ε²) alignment modes all lie at or above
  −10⁻⁶ c₂.
- **The FD Richardson cross-check** of the X-block Hessian at ε = 0.1 agrees to 2.2 × 10⁻¹¹ relative.
- **Extrapolation.** At the physical ε ~ 2 × 10⁻¹², the six shape modes are tachyons with m² = −2c₂(1 − O(10⁻²³)).

### H3, the crossover: formula confirmed

| v | 0.10 | 0.30 | 0.50 | 0.60 | 0.80 |
|---|---|---|---|---|---|
| shape eigenvalue (6-fold) | −3.84 | −2.56 | 0.00 | +1.76 | +6.24 |
| −2c₂ + 4c₄(2v)² | −3.84 | −2.56 | 0.00 | +1.76 | +6.24 |

- The two rows agree to 10⁻⁹, with |grad| ≤ 7.3 × 10⁻¹³ at every point.
- The eigenvalue crosses zero at m(u_R) = 2v = 1 = r², the CCvS point.

### What it means

- **Item 2 of the strategy: D5 cannot be a background-only choice at the physical hierarchy.**
  - At the SM hierarchy the D5 vacuum is a saddle of the spectral potential, with six Majorana-shape tachyons at
    −2c₂. That is the full pure-Majorana tachyon: the Dirac sector's stabilising portal is suppressed by (m_D/M_R)²
    ~ 10⁻²³.
  - So the topology analogy, "D5 is a background, like a topology", fails as stated. Treating the vacuum shape as
    kinematics means one of two things:
    - restricting the Majorana field to the D5 orbit, a hard constraint on field space, which is option (a) in its
      strong form;
    - superselecting it, which is item 2.2's test: the shape modes lifted by a holonomy sector.
- **The tension F-T is resolved as a regime difference, not a contradiction.**
  - CCvS's non-negative Δ-Hessian holds only where the Dirac masses reach the Majorana scale:
    m(e_R)² + m(u_R)² ≥ c₂/2c₄ = r⁴.
  - At their example point it holds with equality: the six shape modes are exactly marginal and the leptons are
    massless.
  - At that same point the full potential has a tachyonic Σ direction. So "the SM vev is a local minimum" is true
    there only for the Δ block at fixed Σ.
  - The lock theorem's fixed-norm maximum and CCvS's statement are therefore compatible. They describe different
    regimes.
- **Consistency with the corpus.** This is the one-family, general-seed analogue of `prop:spectral-saddle`, whose 56
  negative directions come from the Majorana-only truncation. Adding the Dirac sector at the physical hierarchy does
  not lift them.

### Priors against outcomes

| item | prior | outcome |
|---|---|---|
| K1–K4 pass | 90 % | all pass |
| H1: shape eigenvalues exactly 0 at the CCvS point | 80 % | yes (5.7 × 10⁻¹³) |
| H3: formula confirmed | 90 % | yes (10⁻⁹) |
| Verdict SADDLE / MINIMUM / CCvS NOT REPRODUCED / INCONCLUSIVE | 85 / 2 / 5 / 8 % | **SADDLE** |
