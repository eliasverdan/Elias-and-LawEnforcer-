# Lorentzian spectral action: reading A's Lorentzian mass shell (Job 1) and the Lorentzian lock (Job 2) — frozen protocol (26 September 2026)

*Written at the author's request ("write the protocol and run both jobs"), after the scoping review in
`notes/lorentzian_spectral_action_2026-09-26/` (its README and three working reports) and before any computation
for either job. Everything above the marker line at the end of this protocol is frozen. Results are appended below
it. Deviations are recorded there as deviations, and the verdict under the frozen rules is always reported first.*

## 0. Purpose, rules and inputs

### 0.1 The questions

- **Job 1 (U0 of the review): is reading A's Lorentzian fermion content healthy?**
  - The adopted reading A (the (6,6) reading: J_F = J₊, β_F = χ₋) composes with spacetime as
    D = D_M ⊗ 1 + χ_M ⊗ D_L (`paper_reading_A/sec4_lorentzian.tex`, §"Composition with spacetime").
  - Its fermionic action is the unrestricted Weyl Grassmann J-bilinear on the positive-total-chirality space
    (thm:fermionic).
  - No mass shell of that action was ever computed. The records flag this check and never run it
    (`notes/missing_ingredients_2026-09-22/working/K_krein_graph.md` l.271-278). A toy in the review suggests the
    ν_R pole is tachyonic.
  - The question: for the literal product and the adopted action, are all mass shells at physical (timelike)
    momenta, with the masses of the Euclidean partner D_E = χ₋ D_L?
- **Job 2 (L1 of the review): does the gauge-kinetic lock hold for a Lorentzian spectral action?**
  - Take the Feynman-regularised Lorentzian spectral action of the Dang–Wrochna class (arXiv:2012.00712).
  - The finite masses are the physical ones, on the positive axis.
  - The question: can it prefer the rank-one (Standard-Model) Majorana spectrum without a negative gauge form
    factor below the Majorana scale? This is thm:lock (`paper_reading_A/sec7_spectral.tex`) with its last listed
    exclusion, "the Lorentzian or Krein setting", removed.
  - Recorded alongside: the same question for the literal Krein square of Job 1's product. There the Majorana arena
    is sampled at negative argument.

### 0.2 Rules

1. **Freezing.** Nothing above the marker changes after freezing (sha256 of the prefix up to and including the marker
   line). Scripts `scripts/lsa_*.py` check this hash at start-up through `scripts/lsa_common.py`.
2. **Files.**
   - Logs `results/lsa_*_runN_output.txt`, one per run, failed runs kept.
   - Records `results/lsa_*.json`.
3. **Imported code, unchanged, hashes recorded, no `startup()` called:**
   - `scripts/jl_common.py` (`125ebbf0…`, through `scripts/dt_fin.py`, which calls `finite_objects()`);
   - `scripts/fst_check.py`, whose function `hermitian_gammas` is extracted by AST and executed in isolation, as
     `core_actions_II.py` does.
4. **Variants.** A variant outside §3 and §6 may be reported, but it cannot change a verdict.
5. **Reporting.** Every verdict states the numbers it rests on.
6. **Runtime.** CPython 3.12 (`…\codex-primary-runtime\dependencies\python\python.exe`) with `scripts/_deps`, and
   `PYTHONIOENCODING=utf-8`.

### 0.3 Conventions (copied from the paper, not re-chosen)

- **Spacetime.**
  - Cl(1,3) on C⁴, with γ⁰ Hermitian and γⁱ = i·(Hermitian). Take `hermitian_gammas(4)` = (h₀, h₁, h₂, h₃) and set
    γ⁰ = h₀, γⁱ = i hᵢ.
  - χ_M = −i γ⁰γ¹γ²γ³.
  - The West-coast pair: β_M = −γ⁰ and J_M = C_M K with C_M = iγ² (as `core_actions_II.py`).
  - η = diag(+,−,−,−), and D_M = iγ^μ∂_μ acts on e^{−ip·x} as p̸ = γ^μp_μ.
- **Finite (reading A).**
  - From `dt_fin.py`: J_F = C K (the J₊ matrix C), γ_F = χ, and β_F = χ₋.
  - D_L is Krein-self-adjoint with respect to χ₋, J₊-real and odd.
  - The Dirac blocks are y·`dirac(T,s,t)`; the Majorana ν_R line is f·`D_MAJ`.
  - D_E = χ₋ D_L is the Hermitian partner (prop:wick).
- **Total.**
  - χ = χ_M ⊗ γ_F, J = J_M ⊗ J_Fγ_F (matrix C_M ⊗ C·conj(γ_F)), β = β_M ⊗ β_Fγ_F.
  - D(p) = p̸ ⊗ 1 + χ_M ⊗ D_L.
  - H₊ = {χΨ = Ψ} (64 complex dimensions); B₊ is an isometry onto H₊.
  - The J-bilinear's momentum-space matrix is K(p) = B₊ᵀ (C_tot^† β) D(p) B₊ (thm:fermionic: M₀ and M₁^μ).

## 1. Job 1: the mass shells of the adopted Lorentzian fermion action

### 1.1 What is computed

- **The shells.** A mass shell is a momentum p at which K(p) is singular. K₁ = the kinetic matrix of γ⁰ has rank 64
  (thm:fermionic, A.19), so at rest, p = (E, 0, 0, 0), the shells are the generalised eigenvalues E of the pencil
  K(E) = K₀ + E K₁, i.e. E ∈ eig(−K₁⁻¹K₀).
  - Cross-check: the same values must be −eig(T), with T = B₊^† (γ⁰χ_M ⊗ D_L) B₊, which maps H₊ to itself.
  - Real E is a physical shell with mass |E|. Imaginary E is a tachyonic shell, p² = E² < 0. Other complex E is an
    unstable complex shell.
- **The spacelike cross-check.** At p = (0, k, 0, 0) the real roots k are spacelike shells. There must be exactly as
  many as there are imaginary E.
- **The Euclidean comparison.** Take the eigenvalues of D_E² on the γ_F = ±1 sectors, with the spinor multiplicity.
  The action is *healthy* iff the multiset {E²} equals that multiset to 10⁻⁸ relative.
- **The parameter points** (y_u, y_d, f in units of the finite scale):
  - central: y_u = 1, y_d = 0.37, f = 0.7;
  - hierarchies: f ∈ {0.05, 0.5, 2, 20} at y_u = 1, y_d = 0.37, which covers M_R < 2m_D, M_R ≈ 2m_D and M_R ≫ m_D;
  - the (15,2,2)_{B−L} admixture r = −0.058 (Test M's n* branch) on both Dirac blocks at the central y, f.

### 1.2 Controls (all must pass before the verdict counts)

- **K1-0.** The prefix hash is unchanged. The hashes of `jl_common.py`, `dt_fin.py` and `fst_check.py` are
  recorded.
- **K1-1, the construction.** It must reproduce the paper's checks (thm:physical, thm:fermionic, A.19):
  - the total signs (ε, ε″, κ, κ″) = (−1, 1, −1, −1);
  - the particle kinetic inertia (0, 32);
  - M₀ antisymmetric and M₁^μ symmetric;
  - kinetic rank 64 and ν_R Majorana-block rank 4;
  - χ_M ⊗ D_L Krein-self-adjoint and J-commuting, and iγ^μ ⊗ 1 Krein-anti-self-adjoint and J-commuting.

  All to 10⁻¹².
- **K1-2, the known answers.**
  - (a) At D_L = 0 every E is 0.
  - (b) At f = 0 (Dirac only) the multiset {E²} equals the eigenvalues of D_E², to 10⁻¹⁰, with every E real.
  - (c) The review's toy: one ν_R pair with a Hermitian Majorana entry gives a tachyonic E = ±i|M|; with an
    anti-Hermitian entry it gives the physical E = ±|M|.
- **K1-3, Lorentz covariance (at the central point).** For each shell E found at rest, take three real boosts Λ(η)
  of p₀ = (E, 0, 0, 0),
  with rapidities η ∈ {0.3, 1, 2} along x, y and z. For complex E the boosted momentum is complex and its p² is still
  E². At each, the smallest singular value of D(Λp₀)B₊ must be below 10⁻⁹ times the largest.

### 1.3 Decision rules (central point and the hierarchy points of §1.1)

- **HEALTHY:** at every point, every E is real and {E²} = eig(D_E²) as multisets (10⁻⁸ relative).
- **TACHYONIC-ν:** at every point, the charged-lepton and quark shells are healthy (real E, masses equal to D_E's).
  Every non-real E lies in the neutrino sector, and at least one point has non-real E.
- **UNHEALTHY-OTHER:** any other failure of HEALTHY, for example a non-real E outside the neutrino sector.
- **INCONCLUSIVE:** a control fails.

### 1.4 Recorded, not in the verdict

- **R1-1, alternative encodings.** For each encoding: its shells, and whether it is Krein-self-adjoint, J-commuting
  and odd, and whether its Majorana term survives in the Grassmann J-bilinear.
  - (i) iχ_M ⊗ D_E (a Barrett-type γ_M² = −1 with the Hermitian partner);
  - (ii) χ_M ⊗ D_E;
  - (iii) χ_M ⊗ (D_Dir + i·D_Maj) (an i on the Majorana block only);
  - (iv) the (2,2) reading (J_F = γ_F J₊).
- **R1-2, the finite a₄ cross term.** The coefficient of the Dirac–Majorana cross term in Tr D_L⁴ against Tr D_E⁴, at
  the central point, i.e. the sign of the Higgs–singlet portal that a literal Krein-square action would carry.

## 2. Job 2: the Lorentzian lock

### 2.1 The admissible class and the Lorentzian density

- **The class 𝒜.**
  - f(x) = ∫₀^∞ φ(t) e^{−itx} dt, with φ smooth on (0, ∞) and exponentially decaying, and with enough vanishing at
    t → 0⁺ that the moments below converge. Such f is holomorphic in {Im x < 0}, the Feynman side of the real axis.
  - This is the one-sided (Fourier–Laplace) cutoff class of Dang–Wrochna (their admissible f have transforms
    supported on a half-line). Such f is necessarily complex-valued on ℝ.
- **Two families are scanned.**
  - R: rational, φ = Σ_k w_k t^{n_k} e^{−a_k t} with n_k ∈ {2, 3, 4}, Re a_k ∈ [0.3, 3], Im a_k ∈ [−2, 2], and complex
    w_k. Then f(x) = Σ_k w_k n_k!/(a_k + ix)^{n_k+1}.
  - S: Schwartz, with an extra factor e^{−b_k/t}, b_k ∈ [0.01, 0.3], evaluated by quadrature.
- **The Lorentzian constant-mass density, per unit four-volume and per Dirac-type mode.** In the Feynman /
  proper-time (Schwinger) definition,
  ρ_L[f](x) = (−i/16π²) ∫₀^∞ φ(t) t^{−2} e^{−itx} dt.
  It comes from ∫d⁴p f(−p² + x − i0) with the Fresnel identity ∫d⁴p e^{itp²} = −iπ²/t².
- **The Euclidean density of the same f.** ρ_E[f](x) = F_f(x)/16π², with F_f(x) = ∫_x^∞ (v − x) f(v) dv, as in the
  paper's eq:exact-density.

### 2.2 The claims to be checked

- **Lemma W.** For f ∈ 𝒜 and every real x, ρ_L[f](x) = i ρ_E[f](x), and ρ_L'' = (i/16π²) f. The same proper-time
  argument gives the Lorentzian gauge form factor at Euclidean momenta: π_L = i π_f, with the paper's
  π_f(q) = 4∫₀¹ ξ(1−ξ) f(ξ(1−ξ)q) dξ.
- **Corollary (the Lorentzian lock).**
  - The action's real part is not fixed by the literature. Take every real-linear rule S_θ = Re(e^{iθ} S_L), for
    θ ∈ [0, 2π).
  - For each θ, the rank-one-minus-spread difference is thm:lock's ∫₀^M g_θ(u) K(u) du, and the form factor is
    π_{g_θ}, where g_θ = Re(i e^{iθ} f) is real on [0, ∞).
  - So thm:lock, which holds for f of either sign, applies verbatim. A rank-one preference in the physical encoding
    requires π_{g_θ} < 0 at some Euclidean q ≤ 4M.

### 2.3 Numerical checks

- **N0, the Fresnel factor.** ∫dp₀ e^{itp₀²} · ∫d³p e^{−it|p|²} = −iπ²/t², checked with a Gaussian convergence
  factor removed by extrapolation, to 10⁻⁶ relative at t ∈ {0.5, 1, 2}.
- **N1, the Euclidean side of Lemma W.** F_f is computed two ways and compared, for 20 members of each family and
  x ∈ [−3, 3]:
  - (A) the v-integral of f, with f from its closed form (R) or quadrature (S);
  - (B) the proper-time integral F_f(x) = −∫₀^∞ φ(t) t^{−2} e^{−itx} dt.

  Agreement is required to 10⁻⁷ relative. The second derivative is also compared: F_f'' = f to 10⁻⁶.
- **N2, the lock scan (the verdict).** Scan:
  - 400 members of R and 100 of S;
  - θ ∈ {kπ/4 : k = 0, …, 7};
  - M ∈ {3 × 10⁻⁴, 10⁻², 0.3, 1, 3};
  - spreads m′ with Σm′ = M: equal k-spreads (k = 2, 3, 4, 8), the cone points (x², y², xy, xy) normalised, with
    y/x ∈ {0.5, 1}, and three fixed Dirichlet spreads of length 8 (seeded).

  For each case:
  - ΔV = ∫₀^M g_θ(u) K(u) du, with K(u) = (M − u) − Σ_j (m′_j − u)₊;
  - min π_{g_θ}(q) on q ∈ [0, 4M], on a 400-point grid, with π by 200-point Gauss–Legendre in ξ.

  A case is *rank-one preferred* if ΔV < −10⁻¹² · scale. It is a *counterexample* if it is rank-one preferred and
  min π_{g_θ} ≥ 0 on the window.
- **N2b, the identity.** Reproduce thm:lock's identity for the equal k-spreads, for 50 cases (random members of R, θ
  and M).
  - Compute μ from the paper's Abel inversion: R = 2K/u, g(s) = −(1/π)∫_s^M R′(u)(u − s)^{−1/2} du and
    μ = s^{3/2} g, by adaptive quadrature. Check ΔV = ∫₀^M μ(s) π_{g_θ}(4s) ds to 10⁻⁶ relative.
  - As a secondary check, a non-negative least-squares μ on a 200-point s-grid (as A.25 does) must represent K to
    10⁻³ relative. Grid discretisation limits this check, so it is not held to 10⁻⁶.

### 2.4 Decision rules (Job 2)

- **LOCK HOLDS (Lorentzian):** N0, N1 and N2b pass, and N2 finds zero counterexamples.
- **LOCK BROKEN:** N2 finds a counterexample. It is then re-checked at higher resolution before it is reported.
- **INCONCLUSIVE:** N0, N1 or N2b fails.

### 2.5 Recorded, not in the verdict

- **N3, the reflected arena (the literal Krein square).** Repeat N2 with the Majorana arena at negative argument:
  ΔV^refl = ∫₀^M g_θ(−u) K(u) du, with the same form-factor window on [0, 4M].
  - Report the number of rank-one-preferred cases with a healthy form factor ("the gap").
  - Read it together with Job 1: this is the arena of the literal product.

## 3. Variation set

- **Job 1:** the four hierarchy points and the admixture point of §1.1 (all enter the verdict).
- **Job 2:** the two families, eight θ and five M of §2.3 (all enter the verdict).
- **Nothing else changes a verdict.**

## 4. Stated priors (before any computation)

| item | prior |
|---|---|
| Job 1 controls pass | 90 % |
| Job 1: TACHYONIC-ν / HEALTHY / UNHEALTHY-OTHER / INCONCLUSIVE | 85 / 7 / 4 / 4 % |
| R1-1: no encoding in (i)–(iv) is simultaneously Krein-self-adjoint, J-commuting and odd, and gives a physical, surviving Majorana term | 70 % |
| R1-2: the Tr D_L⁴ cross term has the opposite sign to Tr D_E⁴ | 90 % |
| Job 2: LOCK HOLDS / LOCK BROKEN / INCONCLUSIVE | 95 / 2 / 3 % |
| N3: the gap is realised (some rank-one-preferred case with a healthy form factor) | 85 % |

**Drafting expectations** (not computed):
- In reading A, the Dirac blocks anticommute with χ₋ and the Majorana block commutes with it.
  - The review's exploratory check found this, and it is why D_L² = −D_E² on the Dirac blocks and +D_E² on the
    Majorana block.
  - The central point should then give real E for quarks and charged leptons, and non-real E for both neutrino mass
    eigenstates (M_R > 2m_D) or a complex pair (M_R < 2m_D).
- Job 2 should reproduce thm:lock through Lemma W, and N3 should show that the only Lorentzian loophole lives in the
  arena of the literal (tachyonic) product.

## 5. What the outcomes mean

- **Job 1 TACHYONIC-ν.** Reading A's literal Lorentzian product with its adopted action has a tachyonic neutrino
  sector. The construction's Lorentzian claim needs a repair: a different product rule, a different finite Krein
  datum, or a different action. R1-1 records which candidates are available. The Euclidean formulation (D_E) is not
  affected.
- **Job 2 LOCK HOLDS.** In every healthy Lorentzian encoding, the Feynman spectral action of the Dang–Wrochna class
  inherits the lock.
  - The Lorentzian/Krein exclusion in thm:lock's scope can then be removed for this class.
  - The one loophole (N3) exists only in an arena whose physical content is tachyonic (Job 1).
  - Neither job supplies the vacuum orientation.
- **Job 1 HEALTHY or Job 2 LOCK BROKEN.** Either outcome contradicts the review's structural argument. It would be
  re-examined line by line before any interpretation.

## 6. Hierarchy points and admixture (verdict-relevant variants; §1.1)

These are listed in §1.1 and repeated here for the verdict bookkeeping:
- f ∈ {0.05, 0.5, 0.7 (central), 2, 20};
- r = −0.058 at the central y, f.

(Results follow below; nothing above this line was edited after the run.)

## Results (appended 26 September 2026, after the runs)

### Files, hashes and deviations

- **Scripts** (sha256 as logged; the files on disk still match):
  - `scripts/lsa_common.py` (`46cf49af…`): start-up (it checks the prefix `2dd5b8b0…713c`; every run logged PASS);
  - `scripts/lsa_job1_mass_shell.py` (`c0d17e15…`, Job 1);
  - `scripts/lsa_job2_lorentzian_lock.py` (Job 2; run 1 `69844279…`, run 2 `929840ef…`, run 3 `b0fd81c7…`);
  - `scripts/lsa_job2_diag_n1.py` (`12968f7d…`): the recorded N1 diagnostic, written and run after the verdict. It
    cannot change the verdict.
- **Logs:**
  - `results/lsa_job1_run1_output.txt`;
  - `results/lsa_job2_run1_output.txt` (run 1, which crashed in N1; kept);
  - `results/lsa_job2_run2_output.txt` (run 2, stopped in N1; kept);
  - `results/lsa_job2_run3_output.txt` (run 3, the result);
  - `results/lsa_job2_diag_n1_run1_output.txt` (the diagnostic).
- **Records:**
  - `results/lsa_job1.json`: controls, every shell at every point, the encodings and the cross term;
  - `results/lsa_job2.json`: N0, the N1 rows, the scan counts by M, the counterexample re-check (empty), the N3
    examples and the N2b rows;
  - `results/lsa_job2_diag_n1.json`: the diagnostic, every row.
- **Hashes.** Job 1 checks `jl_common.py` against its committed hash (`125ebbf0…`, PASS) and records `dt_fin.py`
  (`53dc6814…`) and `fst_check.py` (`ed164ab5…`). From `fst_check.py`, only `hermitian_gammas` is executed, extracted
  by AST. No engine `startup()` is called.
- **Runtime:** CPython 3.12.14, numpy 2.5.3, scipy 1.18.1 (the Codex runtime of §0.2).
- **Deviation 1 (Job 2, implementation; fixed in run 2).**
  - Run 1 stopped in N1: the Fourier-weight quadrature evaluates the proper-time integrand at t = 0, where the
    Schwartz family's e^{−b/t} divided by zero.
  - Run 2 guards t = 0 and passes |ω| with the sign of the sine part made explicit.
  - N0 had already passed in run 1, with identical numbers. Nothing else changed.
- **Deviation 2 (Job 2, N1, the Schwartz-family route (A); run 3).**
  - Run 2 computed the S-family v-integral by nested adaptive quadrature: an outer integral over v ∈ [x, ∞) of an
    inner Fourier-weight integral for f(v).
  - That integral decays only like exp(−√(2bv)) and oscillates, so the outer routine hit its subdivision limit and
    the run was stopped after about 15 minutes in N1.
  - Run 3 computes the same quadrature another way. f is evaluated on the shifted grid v_k = x + k·Δv by the
    trapezoid rule in t with one FFT (2²¹ points, Δt = 10⁻³, Δv = 3.0 × 10⁻³). This is spectrally accurate, because
    φ is smooth and flat at both ends. Simpson's rule in v then runs over [x, x + 3000]; the tail is below 10⁻¹⁰ for
    b ≥ 0.2.
  - A pre-run scratch test on one member (not a protocol run) agreed with route (B) to ≤ 5 × 10⁻⁹.
  - The R family's route (A) is unchanged (adaptive quadrature of the closed form). Everything else is identical
    across runs 1–3; N0's numbers repeat exactly.
- **Implementation choice (Job 2, N1).**
  - The v-integral converges fast enough only for b not too small.
  - N1's twenty S members are drawn with b ∈ [0.2, 0.3], inside the family's range, at five x-points each.
  - The identity checked (Lemma W's Euclidean side) does not depend on b. The scan (N2, N3) uses the full range
    b ∈ [0.01, 0.3].

### Job 1: the mass shells — verdict **TACHYONIC-ν**

**Controls (all pass).**
- **K1-1: the construction reproduces the paper exactly.**
  - total signs (−1, 1, −1, −1);
  - particle kinetic inertia (0, 32);
  - |M₀ᵀ + M₀| = 8 × 10⁻¹⁶ and M₁^μ exactly symmetric;
  - kinetic rank 64 and ν_R Majorana rank 4;
  - χ_M ⊗ D_L Krein-self-adjoint and J-commuting (≤ 8 × 10⁻¹⁶);
  - iγ^μ ⊗ 1 Krein-anti-self-adjoint and J-commuting (0);
  - oddness 3 × 10⁻¹⁶.
- **K1-2: the known answers.**
  - D_L = 0 gives E = 0.
  - The Dirac-only case gives E² = eig(D_E²) to 6 × 10⁻¹⁷, with every E real.
  - The toy ν pair: a Hermitian Majorana entry 0.8 gives E = ±0.8i, and an anti-Hermitian one gives E = ±0.8.
- **K1-3: covariance.** Across the 64 central shells × 9 boosts, D(Λp₀)B₊ is singular to 8 × 10⁻¹⁶ relative.

**The shells** (64 at each point; the pencil of the J-bilinear and −eig(T) agree to ≤ 4 × 10⁻¹⁴, and to 3 × 10⁻⁹ at
the exceptional point):

| point | real / imaginary / complex | spacelike roots | outside the ν sector | the ν sector: Lorentzian E² against Euclidean masses² |
|---|---|---|---|---|
| central (y_u 1, y_d 0.37, f 0.7) | 56 / 8 / 0 | 8 | all real; {E²} = D_E² to 3 × 10⁻¹⁶ | E² = −0.3540, −0.0110 (each ×4), against +0.6086, +0.0064 |
| f = 0.05 (M_R < 2m_D) | 56 / 0 / 8 | 0 | healthy (2 × 10⁻¹⁶) | E² = 0.06125 ± 0.0124i (complex), against 0.0763, 0.0512 |
| f = 0.5 (M_R = 2m_D, exceptional point) | 56 / 4 / 4 | 2 | healthy (4 × 10⁻¹⁶) | E² = −0.0625 (degenerate), against 0.3643, 0.0107 |
| f = 2 | 56 / 8 / 0 | 8 | healthy (3 × 10⁻¹⁶) | E² = −3.874, −0.00101, against +4.124, +0.00095 |
| f = 20 | 56 / 8 / 0 | 8 | healthy (6 × 10⁻¹⁶) | E² = −399.87, −1.0 × 10⁻⁵, against +400.12, +1.0 × 10⁻⁵ |
| admixture r = −0.058 | 56 / 8 / 0 | 8 | healthy (7 × 10⁻¹⁶) | E² = −0.2923, −0.0254, against +0.6509, +0.0114 |

- **Every quark and charged-lepton shell is physical**, with exactly the Euclidean masses.
- **Every neutrino shell is non-real at every point.**
  - For M_R > 2m_D, both the light and the heavy neutrino are tachyonic, with E² = −((M_R ± √(M_R² − 4m_D²))/2)².
    That is minus the Euclidean seesaw formula with m_D² → −m_D². Here M_R = f and m_D = 0.25 in the run's units: at
    the central point, E² = −0.354 and −0.011.
  - For M_R < 2m_D the pair is complex. At M_R = 2m_D (f = 0.5) the two collide at E² = −(M_R/2)² = −0.0625.
  - In the seesaw limit (f = 20) the magnitudes approach the Euclidean ones, with the opposite sign of p².
- **The spacelike cross-check of §1.1** (not a decision rule):
  - It holds at the five non-exceptional points: 8 spacelike roots against 8 imaginary E where the pair is
    tachyonic, and 0 against 0 at f = 0.05.
  - At the exceptional point it gives 2 spacelike roots against 4 imaginary E. The degenerate root E² = −0.0625 is
    defective there, and numerical splitting (2.6 × 10⁻⁹) turns it into 4 imaginary and 4 slightly complex values.
    The verdict is unaffected. At this point too, all 8 non-real E lie in the ν sector, and the other 56 shells match
    D_E² (4 × 10⁻¹⁶).
- **Verdict under the frozen rules: TACHYONIC-ν.**

**Why** (the structural fact, now computed):
- In reading A every Dirac block anticommutes with χ₋ (D_L² = −D_E² there) and the ν_R Majorana block commutes with
  it (D_L² = +D_E²).
- The uniform product χ_M ⊗ D_L then gives D(p)² = p² + D_L². The Dirac masses land on the physical side and the
  Majorana mass on the tachyonic side.
- The adopted fermionic action retains the whole operator (K1-1: kinetic rank 64, Majorana rank 4), so the Weyl
  projection and the Grassmann bilinear do not remove this.

**Recorded R1-1, the alternative encodings (central point).**

| encoding | Krein-s.a. | J-commuting | odd | shells real | Majorana term survives |
|---|---|---|---|---|---|
| adopted χ_M ⊗ D_L | yes | yes | yes | 56/64 | yes |
| (i) iχ_M ⊗ D_E (Barrett-type) | no (mixed) | no: *anti*-commutes (8 × 10⁻¹⁶) | yes | 64/64 | yes |
| (ii) χ_M ⊗ D_E | no (mixed) | yes | yes | 0/64 | yes |
| (iii) χ_M ⊗ (D_Dir + i D_Maj) | no | no | yes | 64/64 | yes |
| (iv) the (2,2) reading (Dirac bidoublet χ₊Γ₆) | yes | yes | yes | 64/64 | no Majorana sector |

- No encoding tested has every property: Krein-self-adjoint, J-commuting, odd, healthy shells and a surviving
  Majorana term.
- Each healthy one gives up an axiom ((i), (iii)) or the Majorana sector ((iv)).
- The Barrett-type encoding (i) is healthy and anticommutes with this total J. So it would need a different total
  real structure, i.e. another choice among the product rules of `sec4_lorentzian.tex`, or Barrett's own
  conventions. That is not tested here.

**Recorded R1-2, the finite a₄ cross term.** The Dirac–Majorana mixed part of Tr D⁴ is −0.245 for D_L against +0.245
for D_E (and for Tr(D_E^† D_E)²). The sign is opposite, so a literal Krein-square action would carry the flipped
Higgs–singlet portal (the up-type doublet lighter), in the same operator whose neutrino sector is tachyonic.

### Job 2: the Lorentzian lock — verdict under the frozen rules **INCONCLUSIVE**

| check | result | rule |
|---|---|---|
| N0, the Fresnel factor | ∫dp₀e^{itp₀²}·∫d³p e^{−it\|p\|²} = −iπ²/t², extrapolated to relative 9 × 10⁻¹¹, 4 × 10⁻¹¹, 6 × 10⁻¹¹ at t = 0.5, 1, 2; the δ = 0 evaluation agrees | 10⁻⁶: **PASS** |
| N1, the Euclidean side of Lemma W | F_f by the v-integral (A) and by proper time (B): largest relative difference **6.0 × 10⁻⁹** over 180 R and 100 S evaluations, x ∈ [−3, 3] | 10⁻⁷: pass |
| N1, the second-derivative sub-check | Richardson finite differences of F_B (h = 0.02) against f: largest relative error **1.1 × 10⁻⁴** | 10⁻⁶: **fails**, so N1 fails as frozen |
| N2b, the lock identity | the identity ΔV = ∫μ π_g(4s) ds with the analytic Abel weight holds to **1.8 × 10⁻¹⁴** (50 cases); the NNLS representation of K reaches 4.5 × 10⁻⁴ | 10⁻⁶ and 10⁻³: **PASS** |
| N2, the scan | 180 000 cases (500 cutoffs × 8 θ × 5 M × 9 spreads); **90 000 rank-one preferred, 0 counterexamples**, and 0 confirmed at high resolution; zero at every M | zero counterexamples required |

**The verdict.** Under §2.4 a failed N0, N1 or N2b makes Job 2 INCONCLUSIVE, whatever N2 finds. Job 2 is therefore
**INCONCLUSIVE** under the frozen rules.

**Why the sub-check failed (recorded diagnostic, `scripts/lsa_job2_diag_n1.py`, log
`results/lsa_job2_diag_n1_run1_output.txt`; it cannot change the verdict).**
- **The finite-difference errors do not fall like h⁴, the pattern of truncation. The worst case grows as h
  shrinks.** Largest relative error over N1's rows, by step h:

  | h | 0.04 | 0.02 (the run) | 0.01 | 0.005 | 0.0025 |
  |---|---|---|---|---|---|
  | largest relative error | 7.9 × 10⁻⁵ | 1.1 × 10⁻⁴ | 8.1 × 10⁻⁴ | 1.6 × 10⁻³ | 6.4 × 10⁻³ |

- **One row shows the mechanism cleanly.** It grows by exactly 4 per halving of h: 2.5 × 10⁻⁵, 10⁻⁴, 4 × 10⁻⁴,
  1.6 × 10⁻³, 6.4 × 10⁻³. That is 1/h² growth, the signature of a fixed error of a few × 10⁻⁹ in one F_B evaluation.
  That is the same order as the level at which routes (A) and (B) agree, 6 × 10⁻⁹.
- **Other rows jump by orders of magnitude between neighbouring steps.** One S row goes 6 × 10⁻⁹, 1.1 × 10⁻⁴,
  2.8 × 10⁻⁵, 4 × 10⁻¹⁰ across h = 0.04, 0.02, 0.01, 0.005. The adaptive routine's noise differs from point to point.
- **No step reaches the frozen tolerance.** Even taking the best h for each row separately, the worst row is still
  2.5 × 10⁻⁵.
- **The property the sub-check tests does hold.** The analytic proper-time second derivative ∫φ(t)e^{−itx}dt equals
  f computed independently (closed form for R, the shifted-grid FFT for S) to **1.9 × 10⁻⁸** at every N1 point.
- **So the tolerance was mis-set.** A second difference of quadrature values at the 10⁻⁹ level cannot reach 10⁻⁶ at
  these steps. The miss is not a failure of Lemma W. Because this diagnostic was run after the verdict, it is
  reported, not used.

**The lock scan (N2) and the reflected arena (N3).**
- **N2, the scan.** For every θ, exactly half the cases prefer rank one: θ → θ + π flips g_θ, so of each pair one
  prefers rank one and the other spread.
  - The preferences are spread evenly over M: 18 000 at each of 3 × 10⁻⁴, 10⁻², 0.3, 1 and 3.
  - In every one of the 90 000 rank-one-preferred cases, π_{g_θ} is negative somewhere on [0, 4M], as thm:lock
    requires.
  - No admissible Lorentzian cutoff and no real-part rule escapes, including cutoffs near the Majorana scale
    (M ~ 1).
- **N3, the reflected arena (recorded).** This is the literal Krein square, where the Majorana spectrum samples the
  cutoff at negative argument. 90 000 cases prefer rank one there, and **7 715** of them have a healthy form factor on
  [0, 4M]. So the gap is real.

  | M | 3 × 10⁻⁴ | 10⁻² | 0.3 | 1 | 3 |
  |---|---|---|---|---|---|
  | gap cases | **0** | 46 | 1 469 | 3 626 | 2 574 |

  - It is empty at the physical scale M = (m_R/Λ)² ≈ 3 × 10⁻⁴. There the cutoff hardly varies over [−M, M], so the
    reflected arena behaves like the unreflected one.
  - It first appears at M = 10⁻² (m_R ≈ Λ/10, 46 cases) and grows as the Majorana mass approaches the cutoff.
  - Example: an R member with φ = w t⁴ e^{−at}, a = 1.19 + 0.25i, at M = 0.3 and θ = 3π/2 prefers rank one with
    π_min = +3.96.

**Reading (not a verdict).**
- Every check of Job 2 passes except N1's finite-difference sub-check:
  - the Fresnel factor;
  - the two-route Euclidean side of Lemma W (6 × 10⁻⁹);
  - the lock identity (2 × 10⁻¹⁴);
  - the scan, with zero counterexamples.
- The sub-check's frozen 10⁻⁶ tolerance could not be reached by a Richardson second difference with this
  quadrature's noise, at any step. The property it tests holds to 1.9 × 10⁻⁸ (the diagnostic).
- Read that way, the Feynman spectral action of the Dang–Wrochna class inherits the lock in every healthy encoding.
- The only arena where it can prefer the rank-one orientation with a healthy gauge form factor is the reflected one
  (N3). That is the literal Krein square of Job 1's product, whose neutrino sector is tachyonic.
- Turning the label into LOCK HOLDS needs a new frozen protocol that pre-registers the second-derivative check
  analytically, or at a reachable tolerance. No such rerun was made here.

### What the two jobs mean

§5 pre-registered a meaning for Job 1 TACHYONIC-ν. It pre-registered none for Job 2 INCONCLUSIVE, so the Job 2 part
below is a reading, not a verdict.

- **Reading A's literal Lorentzian product has a tachyonic neutrino sector (Job 1, the pre-registered meaning).**
  - This is a new finding about the construction, independent of any bosonic action.
  - The adopted (6,6) reading was chosen because it keeps the ν_R Majorana mass.
  - Composed with spacetime as the paper composes it, and with the paper's adopted fermionic action, that Majorana
    mass sits on the wrong side of the Lorentzian mass shell.
  - It drags the whole neutrino sector with it: every neutrino shell is non-real at every hierarchy tested. They are
    tachyonic for M_R > 2m_D, light and heavy states alike, and form a complex pair below that.
  - Quarks and charged leptons come out exactly physical.
  - The construction's Lorentzian claim therefore needs a repair.
    - None of the four alternative encodings keeps the axioms, healthy shells and a surviving Majorana term together
      (R1-1).
    - So the repair must be a real change: a product rule that treats the χ₋-even and χ₋-odd parts of D_F
      differently, a different total real structure (the Barrett-type encoding is healthy but anticommutes with this
      J), or a different finite Krein datum.
  - The Euclidean formulation (D_E) is healthy and unaffected. Every Euclidean dynamics result in the records stands.
- **The Lorentzian spectral action does not open the vacuum orientation (Job 2, reading).**
  - Consider any healthy encoding, one where the finite masses sit on the positive axis. There, the Feynman spectral
    action of the one-sided (Dang–Wrochna) cutoff class reduces to thm:lock with a real cutoff, for every real-part
    rule.
  - In the scan, no admissible cutoff prefers the rank-one orientation without a negative gauge form factor below
    2m_R: 0 of 90 000.
  - Under the formal label, the Lorentzian/Krein exclusion in thm:lock's scope is *not* yet lifted. Lifting it needs
    LOCK HOLDS under a protocol whose second-derivative check is reachable.
- **The one Lorentzian loophole lives in the unphysical operator.**
  - The gap of N3 exists only in the literal Krein square, where the Majorana arena is sampled at negative argument.
  - That is exactly the operator whose neutrino sector Job 1 finds tachyonic.
  - Even there the gap is empty at the physical hierarchy (M ≈ 3 × 10⁻⁴). It appears only once m_R is within about an
    order of magnitude of the cutoff (M ≥ 10⁻²).
  - The same operator flips the sign of the Higgs–singlet portal (R1-2). That flip would make the up-type doublet
    lighter, the direction the Higgs-mass fits wanted, but it comes with tachyonic neutrinos.
- **Net.**
  - The Lorentzian spectral action is not a route to the vacuum orientation (as §5 anticipated, neither job supplies
    it).
  - The attempt did find a genuine consistency problem in reading A's Lorentzian finite geometry. It is worth fixing
    on its own terms, because the construction's kinematic claims rest on reading A.

### Stated priors against outcomes

| item | prior | outcome |
|---|---|---|
| Job 1 controls pass | 90 % | yes |
| Job 1: TACHYONIC-ν / HEALTHY / UNHEALTHY-OTHER / INCONCLUSIVE | 85 / 7 / 4 / 4 % | **TACHYONIC-ν** |
| R1-1: no encoding with all the properties | 70 % | yes: every healthy encoding gives up an axiom or the Majorana term |
| R1-2: opposite sign of the Tr D⁴ cross term | 90 % | yes (−0.245 against +0.245) |
| Job 2: LOCK HOLDS / LOCK BROKEN / INCONCLUSIVE | 95 / 2 / 3 % | **INCONCLUSIVE**, from one sub-check's tolerance; the scan found 0 counterexamples |
| N3: the gap is realised | 85 % | yes: 7 715 cases, none at the physical M |

The drafting expectations of §4 were met as written: the χ₋ (anti)commutation pattern, real quark and charged-lepton
shells, non-real neutrino shells at every point, and the only Lorentzian loophole in the literal product's arena.
