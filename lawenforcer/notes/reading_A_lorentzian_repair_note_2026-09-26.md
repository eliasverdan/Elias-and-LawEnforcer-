# Reading A's Lorentzian repair: the finite Krein form and real structure (γ_F, J₋) — frozen protocol (26 September 2026)

*Written at the author's request ("let's try the reading A repair"). It follows Job 1 of
`RESULTS_2026-09-26_lorentzian_spectral_action.md` (TACHYONIC-ν) and precedes any computation for this protocol.
Everything above the marker line at the end is frozen. Results are appended below it. Deviations are recorded there,
and the verdict under the frozen rules is always reported first.*

## 0. Purpose, rules and inputs

### 0.1 The problem

- Job 1 used the paper's product rule (`paper_reading_A/sec4_lorentzian.tex`, sec:composition):
  - χ = χ_M ⊗ γ_F, J = J_M ⊗ J_Fγ_F, β = β_M ⊗ β_Fγ_F;
  - D = D_M ⊗ 1 + χ_M ⊗ D_F;
  - reading A's finite datum (J_F, β_F) = (J₊, χ₋), with D_F = D_L.

  With these, every neutrino shell is non-real.
- **The mechanism.** A finite operator in the menu is Krein-self-adjoint for χ₋.
  - It is therefore anti-Hermitian where it anticommutes with χ₋ (the Dirac blocks), and Hermitian where it
    commutes with χ₋. The ν_R Majorana block commutes with χ₋, because the (10,1,3) has even V₋-degree.
  - A Hermitian finite block makes the rest-frame Hamiltonian T = −B₊†(γ⁰χ_M ⊗ D_F)B₊ anti-Hermitian on that
    block, so its shells are imaginary.
  - In the product, the effective finite trace form is β_Fγ_F = ±χ₊ (the particle/antiparticle grading). That is
    the same form that makes Σ a ghost in the Connes–Lott–Elsner action (`notes/missing_ingredients_2026-09-22/working/P1_ncg.md`
    §3, finding 3.2).
- **Options already in the records, and their costs.**
  - η_F = β_F = γ_F *with J₊* (Besnard–Brouder) is healthy, but its menu is of Λ²(16) type (m_F = 2), so the
    fermionic Majorana mass is lost (P1_ncg.md finding 3.3; review `notes/lorentzian_spectral_action_2026-09-26/working/B_phase4_records.txt` §4).
  - Using D_E directly under Besnard–Brouder conventions was described as "dropping the finite Wick rotation"
    (P1_ncg.md l.244–250).
  - The combination tested here, β_F = γ_F *with J₋ = γ_FJ₊*, does not appear in the records.

### 0.2 The proposal and its pre-registered analytic claims

The **repaired datum** is (J_F, β_F) = (J₋, γ_F), composed by the paper's own product rule, with D_F = χ₊D_L. Here χ₊
is the colour-block chirality, which is the East-coast fundamental symmetry β₋ of Cl(6,4) in sec4 l.27–29.

The following claims were derived by hand before any computation. §1–§3 test them.

- **(a) Every menu element is healthy for β_F = γ_F, and only for γ_F.**
  - An odd, γ_F-Krein-self-adjoint operator is anti-Hermitian. So T is Hermitian and every shell is real, for
    *every* element of the menu.
  - The menu is closed under D ↦ D†, so it splits into Hermitian and anti-Hermitian parts. Every shell of every
    element is real iff the Hermitian part is zero, i.e. iff β_F anticommutes with every menu element.
  - Among β_F ∈ {1, γ_F, χ₊, χ₋}, only γ_F anticommutes with every odd operator.
- **(b) With β_F = γ_F, only J₋ keeps the Majorana menu.**
  - J₋ has ε = −1 and anticommutes with γ_F, so κ_F = +1 and m_F = 6: the menu is of Sym²(16) type (thm:menu) and
    contains the ν_R Majorana line.
  - J₊ gives κ_F = −1 and m_F = 2.
  - The finite signs of (J₋, γ_F) are (ε, ε″, κ, κ″) = (−1, −1, +1, −1), (m,n) = (6,2). These are the signs of the
    paper's "North" reading (J₋, χ₊), with a different fundamental symmetry.
- **(c) Reading A's physics maps over with the Euclidean partner as its Hermitian partner.**
  - The menu of (J₋, γ_F) equals χ₊·𝒟_L = i·𝒟_E = γ_F·𝒟_E. Here 𝒟_L is reading A's menu and 𝒟_E the Euclidean
    menu (Hermitian, J₊-real, odd).
  - So D_F = χ₊D_L belongs to it, and its Hermitian partner through the new fundamental symmetry is γ_FD_F = s·D_E,
    where s = ±1 is defined by γ_F = s·χ₊χ₋.
  - The same menu contains iD_E. With V = exp(iπγ_F/4), V(iD_E)V† = −s·χ₊D_L. V commutes with J₋, γ_F, χ₊, χ₋ and
    π(A_F), so it is a symmetry of the datum.
- **(d) The product has the right signs and forms.**
  - J = J_M ⊗ J₋γ_F = −J_M ⊗ J₊ and β = β_M ⊗ 1.
  - Total signs are (+1, +1, −1, −1), (m,n) = (2,0). So:
    - J² = +1 and Jχ = χJ, which gives a Majorana–Weyl subspace;
    - κ_tot = −1, so the Grassmann J-bilinear keeps the mass and kinetic terms (thm:fermionic(a));
    - s_tot = ε_tot κ_tot = −1, so the Grassmann reconstruction of thm:fermionic(b) keeps the kinetic and Dirac
      terms, and the Majorana cross term survives.
  - The kinetic metric is β(γ⁰ ⊗ 1) = −1 on all of H₊, particles and antiparticles alike.
  - J_F = J₋ is the Clifford-compatible real structure of thm:physical(c).
- **(e) The Krein form is not uniform over Cl(7,7).** The V₊ generators χ_M ⊗ Γ_a become Krein-anti-self-adjoint.
  The form is invariant under Spin⁺(1,3) × Spin(6) × Spin(4).
- **(f) The finite structure is unchanged.**
  - π(A_F) commutes with χ₊, χ₋ and γ_F, and J₋bJ₋⁻¹ = J₊bJ₊⁻¹ for even b.
  - So order zero, the first-order equalizers and Ω¹ are those of reading A, with Ω¹(χ₊D_L) = χ₊Ω¹(D_L).
- **(g) The Barrett-type encoding is the same product.** Barrett's iχ_M ⊗ D_E (Job 1, R1-1 (i)) is the paper's product
  rule with (J₋, γ_F) and D_F = iD_E. It is healthy; it failed only the *adopted* J and β.
- **(h) No-go for the adopted datum.** With the adopted (J, β), take any Lorentz-invariant mass term
  1 ⊗ Y₁ + χ_M ⊗ Y₂ on the Majorana-type directions (those anticommuting with χ₊). Its T is anti-Hermitian, so every
  such shell is imaginary. The repair therefore has to change (J_F, β_F); no choice of D_F can do it.

### 0.3 The questions

- **Q1 (classification).** Take the eight finite data J_F ∈ {J₊, J₋}, β_F ∈ {1, γ_F, χ₊, χ₋}, composed with the
  West-coast base by the paper's product rule. Which of them have all four properties P1–P4 of §1.2? Claim (a)–(d):
  exactly (J₋, γ_F).
- **Q2 (the repaired reading).** Does (J₋, γ_F, D_F = χ₊D_L) pass every check of §2 at the six points of Job 1?

### 0.4 Rules

1. **Freezing.** Nothing above the marker changes after freezing (sha256 of the prefix up to and including the marker
   line). Scripts `scripts/rar_*.py` check this hash at start-up through `scripts/rar_common.py`.
2. **Files.** Logs `results/rar_*_runN_output.txt`, one per run, failed runs kept. Records `results/rar_*.json`.
3. **Imported code, unchanged, hashes recorded, no `startup()` called:**
   - `scripts/jl_common.py` (`125ebbf0…`, through `scripts/dt_fin.py`);
   - `scripts/fst_check.py` (`hermitian_gammas` by AST);
   - `scripts/fst_check2.py`, `scripts/fst_check3.py` (as loaded by `jl_common.finite_objects()`; their `piA` (the 40
     algebra operators), `span_basis`, `majorana_on`, `l_segre` and `l_rank2` are used).
4. **Variants.** A variant outside §4 may be reported, but it cannot change a verdict.
5. **Reporting.** Every verdict states the numbers it rests on.
6. **Runtime.** CPython 3.12 (`…\codex-primary-runtime\dependencies\python\python.exe`) with `scripts/_deps`, and
   `PYTHONIOENCODING=utf-8`.
7. **Crash protection.** Each part (Q1, Q2, each recorded item) runs in its own guarded block. A crash in one part is
   logged and makes only that part INCONCLUSIVE.

### 0.5 Conventions

- **Base and product.** As `RESULTS_2026-09-26_lorentzian_spectral_action.md` §0.3, unchanged:
  - γ⁰ = h₀, γⁱ = i hᵢ;
  - χ_M = −iγ⁰γ¹γ²γ³, β_M = −γ⁰, J_M = C_M K with C_M = iγ²;
  - the product formulas of §0.1;
  - H₊ = {χΨ = Ψ} (64 complex dimensions), with isometry B₊;
  - K(p) = B₊ᵀ(C_tot†β)D(p)B₊.
- **Finite objects.** From `dt_fin.py`:
  - J₊ = C K (matrix `Cm`), γ_F = `chi`, χ₋ = `beta`, χ₊ = `F['F2'].chi_p`;
  - D_L = y_u·dirac(col,0,0) + y_d·dirac(col,1,1) + f·D_MAJ, as `lsa_job1_mass_shell.py`;
  - D_E = χ₋D_L.
- **J₋ and the menu.**
  - J₋ := γ_FJ₊, with matrix γ_F·C. J_F's matrix in the product is C_F·conj(γ_F).
  - Menu(J_F, β_F) = the real space of odd operators D with β_FD†β_F = D and J_FD = DJ_F. It is computed by
    `jl_common._CLHelpers.menu_general(C_F, β_F)`, as the paper's `W66` is.
- **Signs.** By eq:bbbsigns, with the (m,n) table of sec4 l.13–16, computed as `total_signs` in Job 1.
- **Recorded, not assumed.** s (γ_F = s·χ₊χ₋) and the sign relating V(iD_E)V† to χ₊D_L are computed and recorded.
- **Particles.** The particle Weyl space is the χ₊ = +1 part of H₊, as in Job 1's K1-1.

## 1. Q1: classification of the eight finite data

### 1.1 What is computed for each datum (J_F, β_F)

- **Signs.** The finite signs and (m,n); the total signs and (m,n) of the product; J_tot² and whether J_tot commutes
  with χ (the Majorana–Weyl condition).
- **The menu.** Its real dimension; closure under † (span residual of every w†, which must be < 10⁻¹⁰); the real
  dimension of its Hermitian part; and the real dimension of its colour-odd part (anticommuting with χ₊).
- **The image of reading A.** For X ∈ G = {1, χ₊, χ₋, γ_F} × {1, i}: whether X·D_L (central point), X·D_Dir and
  X·D_MAJ lie in the menu (span residual < 10⁻¹⁰).

### 1.2 The four properties

- **P1: every menu element has physical shells.** The Hermitian part of the menu is zero (dimension 0, given
  closure).
  - When P1 fails, a Hermitian menu element is exhibited and its shells (−eig T) are counted; they must be
    imaginary.
  - When P1 holds, 20 seeded random menu elements (seed 20260926) must each have 64 real shells.
- **P2: the menu carries a surviving ν_R Majorana mass.** Some X·D_MAJ (X ∈ G) lies in the menu, and its term in the
  Grassmann J-bilinear survives: the antisymmetric part of B₊ᵀ(C_tot†β)(χ_M ⊗ X·D_MAJ)B₊ has norm > 10⁻⁸.
- **P3: the particle kinetic metric is definite.** B_part†β(γ⁰ ⊗ 1)B_part on the particle Weyl space has all
  eigenvalues of one sign. The same form on all of H₊ is recorded.
- **P4: the Grassmann J-bilinear keeps the kinetic and Dirac terms.**
  - M₀ = B₊ᵀ(C_tot†β)(χ_M ⊗ D)B₊ must be antisymmetric for a random menu element D, and M₁ = B₊ᵀ(C_tot†β)(γ⁰ ⊗ 1)B₊
    symmetric, both to 10⁻¹².
  - The kinetic rank must be 64.
  - The Dirac-type (χ₊-even) part of the menu must have a nonzero antisymmetric M₀.

### 1.3 Controls (all must pass before the Q1 verdict counts)

- **C-0.** The prefix hash is unchanged; the imported hashes are recorded; `jl_common.py` matches `125ebbf0…`.
- **C-1, the paper's table.** The four uniform readings reproduce tab:readings: the finite signs and (m,n) for
  (J₊,χ₊), (J₊,χ₋), (J₋,χ₊), (J₋,χ₋) are (2,6), (6,6), (6,2), (2,2). They also reproduce thm:physical(a): the total
  signs (−1,1,1,−1), (−1,1,−1,−1), (1,1,−1,−1), (1,1,1,−1).
- **C-2, the menu rule.** The menu dimension is 272 for the two κ_F = +1 uniform readings and 240 for the two
  κ_F = −1 readings (thm:menu).
- **C-3, Job 1 reproduced.** For (J₊, χ₋) with D_F = D_L:
  - the total signs are (−1, 1, −1, −1);
  - the particle kinetic inertia is (0, 32);
  - the kinetic rank is 64 and the Majorana rank 4;
  - the central shells split 56 real / 8 imaginary / 0 complex, with neutrino E² = −0.353964 and −0.011036 to 10⁻⁶.

### 1.4 Decision rule (Q1)

- **UNIQUE REPAIR:** exactly one datum has P1 ∧ P2 ∧ P3 ∧ P4, and it is (J₋, γ_F). If exactly one datum passes and it
  is a different one, the label is UNIQUE (OTHER), to be re-examined before any interpretation.
- **MULTIPLE:** two or more data pass.
- **NONE:** no datum passes.
- **INCONCLUSIVE:** a control fails.

## 2. Q2: the repaired reading (J₋, γ_F), D_F = χ₊D_L

### 2.1 Checks

The six points are those of Job 1: central (y_u 1, y_d 0.37, f 0.7); f = 0.05, 0.5, 2, 20; and the admixture
r = −0.058.

- **A. Finite axioms (central point, 10⁻¹²).**
  - D_F is odd, γ_F-Krein-self-adjoint and J₋-real, and lies in the menu of (J₋, γ_F) (span residual < 10⁻¹⁰).
  - γ_F·D_F = s·D_E.
- **B. Total axioms (central point, 10⁻¹²).**
  - The total signs are (+1, +1, −1, −1).
  - χ_M ⊗ D_F is odd, β-self-adjoint and J-commuting; iγ^μ ⊗ 1 is odd, β-anti-self-adjoint and J-commuting.
- **C. Shells, at each of the six points.**
  - All 64 values of E are real (|Im E| < 10⁻⁹·scale).
  - The multiset {E²} equals eig(D_E²), with the spinor multiplicity of Job 1, to 10⁻⁸ relative.
  - The pencil of the J-bilinear agrees with −eig(T) to 10⁻⁸ relative.
  - There are no real spacelike roots k at p = (0, k, 0, 0).
- **D. Covariance (central point).** As Job 1's K1-3: the smallest over largest singular value of D(Λp₀)B₊ is below
  10⁻⁹ for every shell and nine boosts.
- **E. The Grassmann J-bilinear (central point).**
  - M₀ is antisymmetric and M₁^μ symmetric (10⁻¹²).
  - The kinetic rank is 64 and the ν_R Majorana-block rank is 4.
  - The particle kinetic inertia is definite, (0, 32) or (32, 0). The inertia on all of H₊ is recorded.
- **F. Majorana–Weyl (central point).**
  - J_tot² = +1 on H₊, and H_MW = {Ψ ∈ H₊ : JΨ = Ψ} has real dimension 64.
  - In a real basis e_i of H_MW:
    - A₀ = [e_i†β(χ_M ⊗ D_F)e_j] is imaginary and antisymmetric;
    - A₁ = [e_i†β(γ⁰ ⊗ 1)e_j] is real and symmetric, with rank 64;
    - both to 10⁻¹²;
    - the part of A₀ from χ₊D_MAJ is nonzero (> 10⁻⁸).
- **G. Order zero and order one.**
  - [π(a), J₋π(b)J₋⁻¹] = 0 for 6 seeded random pairs (10⁻¹²).
  - The first-order equalizer dimensions {a : [[D, π(a)], J₋π(b)J₋⁻¹] = 0 ∀b} for D = χ₊χ₋·majorana_on(l_segre),
    χ₊χ₋·majorana_on(l_rank2), χ₊·D_Dir (central) and χ₊·D_L (central) must equal those of the reading-A counterparts
    (χ₋·majorana_on(·), D_Dir, D_L with J₊) computed in the same run. The paper's values are 24 and 13 for the two
    Majorana lines and 40 for the Dirac block.
- **H. Fluctuations.** Ω¹(χ₊D_L) = χ₊·Ω¹(D_L) as complex spans, for the central D_L: equal dimension and subspace
  residual < 10⁻¹⁰. The dimensions of the Dirac-only and Majorana-only parts are recorded.

### 2.2 Controls (all must pass before the Q2 verdict counts)

- **K2-0.** C-0 and C-3 of §1.3.
- **K2-1, known answers.**
  - With D_F = 0, every E is 0.
  - With f = 0 (Dirac only), the repaired shells equal eig(D_E²) with every E real.
  - Job 1's toy ν pair: a Hermitian Majorana entry gives E = ±0.8i, and an anti-Hermitian one E = ±0.8.
- **K2-2, s.** γ_F = s·χ₊χ₋ holds to 10⁻¹² with s = +1 or −1.

### 2.3 Decision rules (Q2)

- **REPAIR HEALTHY:** A–H all pass, with C at all six points.
- **REPAIR DEFECTIVE:** any of A–H fails; the failing items are listed.
- **INCONCLUSIVE:** a control fails.

## 3. Recorded, not in either verdict

- **R-NG, the no-go for the adopted datum (claim (h)).**
  - Compute the allowed Lorentz-invariant mass terms 1 ⊗ Y₁ + χ_M ⊗ Y₂ for the adopted J and β. These are
    S₁ = {Y₁ odd, (χ₋γ_F)-Krein-self-adjoint, C′-real} and S₂ = {Y₂ odd, (χ₋γ_F)-Krein-anti-self-adjoint, C′-anti-real},
    with C′ = C·conj(γ_F).
  - Record their dimensions and those of their χ₊-odd (Majorana-type) and χ₊-even parts.
  - For every basis element, record whether T = B₊†(γ⁰X)B₊ is Hermitian or anti-Hermitian.
  - Claim: T is anti-Hermitian on every Majorana-type element and Hermitian on every Dirac-type element.
- **R-EQ, equivalences.**
  - (i) Barrett's operator D_M ⊗ 1 + iχ_M ⊗ D_E equals the paper's product with D_F = iD_E ∈ Menu(J₋, γ_F).
  - (ii) V(iD_E)V† = ±χ₊D_L, with V = exp(iπγ_F/4); record the sign. V commutes with J₋, γ_F and π(A_F).
  - (iii) The twisted-kinetic form D_M ⊗ χ₊ + χ_M ⊗ D_L satisfies
    (β_M ⊗ χ₋γ_F)(D_M ⊗ χ₊ + χ_M ⊗ D_L) = s·(β_M ⊗ 1)(D_M ⊗ 1 + χ_M ⊗ χ₊D_L). This is the repaired product written
    with the adopted Krein form.
- **R-VEC, the fibre vectors.** For v ∈ V₋, record whether Γ(v) lies in the menu of (J₊, χ₋) and of (J₋, γ_F), and
  whether χ₊Γ(v) lies in the menu of (J₋, γ_F).
- **R-RECON, the reconstruction of thm:fermionic(b).** For the adopted and the repaired data, with B the particle
  Weyl embedding and Q = C_tot·conj(B), record:
  - H = B†β(χ_M ⊗ D_Dir)B against H_a = Q†β(χ_M ⊗ D_Dir)Q: the relation H_aᵀ = s_tot·H;
  - the kinetic analogue with β(iγ⁰ ⊗ 1): H_aᵀ = −s_tot·H;
  - the antisymmetry of the Majorana cross block Q†β(χ_M ⊗ D_Maj)B.
- **R-A4.** The Dirac–Majorana mixed part of Tr D_F⁴ for the repaired D_F, against Job 1's +0.245 (Euclidean) and
  −0.245 (literal).

## 4. Variation set

- **Q1:** the eight finite data of §1 (all enter the verdict). The sign of β_F is immaterial and not varied.
- **Q2:** the six points of §2.1 (all enter the verdict).
- **Nothing else changes a verdict.** In particular the alternative representative iD_E (R-EQ) is recorded, not
  verdict-bearing.

## 5. Stated priors (before any computation)

| item | prior |
|---|---|
| Controls C-0–C-3 and K2-0–K2-2 pass | 90 % |
| Q1: UNIQUE REPAIR (J₋, γ_F) / UNIQUE (OTHER) / MULTIPLE / NONE / INCONCLUSIVE | 82 / 2 / 5 / 5 / 6 % |
| Q2: REPAIR HEALTHY / DEFECTIVE / INCONCLUSIVE | 85 / 9 / 6 % |
| G: equalizers equal reading A's (24, 13, 40) | 95 % |
| R-NG: every Majorana-type T anti-Hermitian, every Dirac-type T Hermitian | 95 % |
| R-EQ (i)–(iii) hold | 90 % |
| R-RECON: s_tot = −1 for the repaired datum (Grassmann factor 1 − s = 2), +1 for the adopted | 90 % |
| R-A4: the repaired cross term equals the Euclidean +0.245 | 90 % |

## 6. What the outcomes mean

- **Q1 UNIQUE REPAIR and Q2 REPAIR HEALTHY.**
  - Reading A's Lorentzian formulation is repaired by one change of finite datum, (J₊, χ₋) → (J₋, γ_F), with the
    product rule unchanged and D_F = χ₊D_L.
  - Unchanged:
    - the finite algebra;
    - the Sym²(16) menu type (the ν_R Majorana line);
    - order zero and order one;
    - the fluctuation space;
    - D_E, the Hermitian partner through the new fundamental symmetry, and through the observer's χ₋.
  - Gained:
    - physical shells for every menu element, with the Euclidean masses;
    - Majorana–Weyl spinors (J² = +1);
    - the Grassmann reconstruction of thm:fermionic(b);
    - a definite kinetic metric on all states;
    - the Clifford-compatible J of thm:physical(c).
  - Given up:
    - a Krein form uniform over Cl(7,7) (it keeps Spin⁺(1,3) × Spin(6) × Spin(4));
    - the literal statement that D_F is Clifford multiplication by the fibre vectors. The bidoublet of D_F is
      χ₊Γ(v), which acts on particles exactly as Γ(v) does.
  - The paper items this touches are sec:composition, thm:physical(b)–(c), thm:fermionic, sec:adopted (ass:A's
    rationale) and prop:wick. So are the CLE statements: with β_eff = 1 the Σ ghost goes, and the 22 Sep panel's
    finding applies, namely that Connes–Lott is exactly degenerate on the Pati–Salam first-order space. Also
    touched are the kinetic-sign complementarity of sec7c_join and the restatement's input "the choice of finite
    Krein form in the Lorentzian formulation". Each needs re-reading; none is decided here.
  - The Euclidean dynamics are unaffected.
  - With the finite masses on the positive axis, Job 2's reading (the lock holds, with no loophole) applies to the
    repaired product.
- **Q1 MULTIPLE or UNIQUE (OTHER).** Claims (a)–(b) are wrong somewhere. The passing data are listed and
  re-examined before any interpretation.
- **Q1 NONE or Q2 REPAIR DEFECTIVE.** The failing property or check is identified. The Lorentzian claim stays
  unrepaired within the paper's candidate data, and the paper restricts its claims to the Euclidean formulation.

(Results follow below; nothing above this line was edited after the run.)

## Results (appended 26 September 2026, after the run)

### Files, hashes and deviations

- **Scripts** (sha256 as logged; the files on disk still match):
  - `scripts/rar_common.py` (`b652ebf8…`): start-up; it checks the prefix `8af4bec5…3e73`, and the run logged PASS;
  - `scripts/rar_repair.py` (`4ce45c5d…`): Q1, Q2 and the recorded items, each in its own guarded block.
- **Log:** `results/rar_repair_run1_output.txt` (one run, 124 s, no crashes).
- **Record:** `results/rar_repair.json`.
- **Imported, unchanged:**
  - `jl_common.py` (`125ebbf0…`, PASS);
  - `dt_fin.py` (`53dc6814…`);
  - `fst_check.py` (`ed164ab5…`; only `hermitian_gammas`, by AST);
  - `fst_check2.py` (`6b63e0f9…`) and `fst_check3.py` (`23f862de…`), as loaded by `finite_objects()`.

  No engine `startup()` is called.
- **Runtime:** CPython 3.12.14, numpy 2.5.3, scipy 1.18.1.
- **Deviations:** none. Everything ran as frozen, in one run.

### Controls (all pass)

| control | result |
|---|---|
| C-0 | prefix hash PASS; `jl_common.py` PASS; spacetime Clifford checks True; `menu_general`'s "odd" is γ_F-odd (P16 is a γ_F eigenprojector) |
| C-1, tab:readings and thm:physical(a) | (J₊,χ₊), (J₊,χ₋), (J₋,χ₊), (J₋,χ₋) give finite (m,n) = (2,6), (6,6), (6,2), (2,2) and total signs (−1,1,1,−1), (−1,1,−1,−1), (1,1,−1,−1), (1,1,1,−1): all as the paper |
| C-2, thm:menu | menu dimensions 272, 272, 240, 240 for (J₊,χ₋), (J₋,χ₊), (J₊,χ₊), (J₋,χ₋): all as the paper |
| C-3, Job 1 reproduced | total signs (−1,1,−1,−1); particle inertia (0,32); kinetic rank 64; Majorana rank 4; central shells 56 / 8 / 0; ν E² = −0.353964, −0.011036 |
| K2-1 | D_F = 0 gives E = 0; the repaired Dirac-only shells equal eig(D_E²) to 5.6 × 10⁻¹⁷, all real; the toy gives ±0.8i (Hermitian entry) and ±0.8 (anti-Hermitian entry) |
| K2-2 | γ_F = s·χ₊χ₋ with **s = +1**, exactly (residual 0) |

### Q1: the eight finite data — verdict **UNIQUE REPAIR**

Only (J₋, γ_F) has all four properties.

| datum (J_F, β_F) | finite (m,n) | total (m,n); J² | menu dim | Hermitian part | colour-odd | images of D_L in the menu | P1 all shells physical | P2 Majorana | P3 particle metric definite (inertia on particles; on H₊) | P4 bilinear keeps kinetic and Dirac |
|---|---|---|---|---|---|---|---|---|---|---|
| (J₊, 1) | (6,6) | (2,4); −1 | 272 | 272 | 144 | χ₋, iχ₊ | no: a Hermitian element gives 0/64 real | yes | no (16,16; 32,32) | yes |
| (J₊, γ_F) | (2,6) | (6,4); −1 | 240 | **0** | 112 | none | **yes** (20 random: \|Im E\| ≤ 5 × 10⁻¹⁶) | no | yes (0,32; 0,64) | no: M₀ symmetric |
| (J₊, χ₊) | (2,6) | (6,4); −1 | 240 | 128 | 112 | none | no | no | no (16,16; 32,32) | no |
| **(J₊, χ₋) adopted** | (6,6) | (2,4); −1 | 272 | **144** | 144 | 1, iγ_F | **no**: a Hermitian element gives 0/64 real | yes | yes (0,32; **32,32**) | yes |
| (J₋, 1) | (2,2) | (6,0); +1 | 240 | 240 | 112 | none | no | no | no (16,16; 32,32) | no |
| **(J₋, γ_F)** | **(6,2)** | **(2,0); +1** | **272** | **0** | 144 | **χ₊, iχ₋** | **yes** (20 random: \|Im E\| ≤ 4 × 10⁻¹⁶) | **yes** (survival 2.00) | **yes (0,32; 0,64)** | **yes** (M₀ antisymmetric to 1.5 × 10⁻¹⁴, kinetic rank 64, Dirac survival 15.7) |
| (J₋, χ₊) North | (6,2) | (2,0); +1 | 272 | 128 | 144 | γ_F, i | no | yes | no (16,16; 32,32) | yes |
| (J₋, χ₋) (2,2) | (2,2) | (6,0); +1 | 240 | 112 | 112 | none | no | no | yes (0,32; 32,32) | no |

Closure of every menu under † holds to ≤ 2.5 × 10⁻¹⁴.

- **Claims (a)–(b) hold exactly.**
  - P1 holds precisely for β_F = γ_F (Hermitian part 0).
  - With γ_F, J₋ gives the 272-dimensional Sym²-type menu and J₊ the 240-dimensional Λ²-type menu.
- **Reading A's tachyonic sector is its whole Majorana-type sector.**
  - The Hermitian part of the adopted menu has dimension 144, which equals its colour-odd (particle ↔ antiparticle)
    part.
  - So every Majorana-type direction of reading A's menu is tachyonic in the literal product, and every Dirac-type
    direction (128) is healthy.
- **The North reading (J₋, χ₊) is the mirror image.** Its Hermitian part (128) is the Dirac-type part, so its Dirac
  masses are tachyonic.
- **The adopted datum's kinetic metric is definite on particles only.** On all of H₊ it is (32, 32): the antiparticle
  components carry the opposite kinetic sign. The repaired datum is definite on all 64.

### Q2: the repaired reading (J₋, γ_F), D_F = χ₊D_L — verdict **REPAIR HEALTHY**

| check | result | rule |
|---|---|---|
| A, finite axioms | odd 2.9 × 10⁻¹⁶; γ_F-Krein-self-adjoint 7.8 × 10⁻¹⁶; J₋-real 7.7 × 10⁻¹⁶; in the (J₋, γ_F) menu 2.0 × 10⁻¹⁵; **γ_F·D_F = s·D_E exactly (0)** | PASS |
| B, total axioms | signs **(+1, +1, −1, −1), (m,n) = (2,0)**; χ_M ⊗ D_F odd, β-self-adjoint and J-commuting (≤ 7.8 × 10⁻¹⁶); iγ^μ ⊗ 1 β-anti-self-adjoint, J-commuting and odd (0) | PASS |
| C, shells at the six points | every point 64 / 0 / 0 (all real); {E²} = eig(D_E²) to ≤ 2.3 × 10⁻¹³ (f = 20, scale 400) and ≤ 9 × 10⁻¹⁵ elsewhere; pencil against −eig(T) ≤ 4.3 × 10⁻¹⁴; no real spacelike roots | PASS |
| D, covariance | 1.7 × 10⁻¹⁵ over 64 shells × 9 boosts | PASS |
| E, the J-bilinear | M₀ antisymmetric (7.7 × 10⁻¹⁶), M₁ symmetric (0); kinetic rank 64; Majorana rank 4; particle inertia (0, 32); on H₊ (0, 64) | PASS |
| F, Majorana–Weyl | J² = +1, J preserves H₊ (0), real dimension 64; A₀ imaginary and antisymmetric (≤ 7.5 × 10⁻¹⁶); A₁ real and symmetric (≤ 3.7 × 10⁻¹⁵), rank 64; Majorana part of A₀ = 2.000 | PASS |
| G, order zero and one | order zero with J₋: 5 × 10⁻¹⁸; equalizers: reading A (24, 13, 40, 24), repaired (24, 13, 40, 24) for (Segre, rank-2, Dirac, full) | PASS |
| H, fluctuations | Ω¹ dimensions (full, Dirac, Majorana) = (24, 8, 16) for both; χ₊Ω¹(D_L) ⊂ Ω¹(χ₊D_L) to 1.8 × 10⁻¹⁵ | PASS |

**The neutrino sector, repaired against literal (Lorentzian E², at rest):**

| point | repaired (= Euclidean masses²) | literal (Job 1) |
|---|---|---|
| central, f = 0.7 | 0.006419, 0.608581 | −0.353964, −0.011036 |
| f = 0.05 | 0.051188, 0.076312 | 0.06125 ± 0.012437i |
| f = 0.5 | 0.010723, 0.364277 | −0.0625 (degenerate) |
| f = 2 | 0.000947, 4.124053 | −3.873992, −0.001008 |
| f = 20 | 1.0 × 10⁻⁵, 400.12499 | −399.87499, −1.0 × 10⁻⁵ |
| r = −0.058 | 0.011401, 0.650884 | −0.292332, −0.025384 |

The repaired shells are the Euclidean seesaw exactly: E² = ((√(M_R² + 4m_D²) ± M_R)/2)², with M_R = f and m_D = 0.25.
At f = 20 the light E² is 1.0 × 10⁻⁵ ≈ (m_D²/M_R)², the seesaw value.

### Recorded items

- **R-NG, the no-go for the adopted datum (claim (h)): confirmed.**
  - The allowed Lorentz-invariant mass terms are S₁ (the 1 ⊗ Y₁ channel) and S₂ (the χ_M ⊗ Y₂ channel), each of real
    dimension 272.
  - In both, the Dirac-type part (dimension 128) has Hermitian T, to ≤ 1.4 × 10⁻¹⁴.
  - The Majorana-type part (dimension 144) has anti-Hermitian T, to ≤ 1.3 × 10⁻¹⁴.
  - So with the adopted J and β, no Lorentz-invariant mass term gives a physical ν_R Majorana shell. The repair had to
    change (J_F, β_F).
- **R-EQ, equivalences: all hold.**
  - (i) iD_E lies in the (J₋, γ_F) menu (1.9 × 10⁻¹⁵), and iχ_M ⊗ D_E = χ_M ⊗ (iD_E) exactly. Barrett's encoding *is*
    the paper's product with the repaired datum.
  - (ii) V(iD_E)V† = **−χ₊D_L** (= −s·χ₊D_L with s = +1, as claimed), to 2 × 10⁻¹⁶. V is unitary and commutes with J₋,
    γ_F, χ±, and all 40 algebra operators (0).
  - (iii) The twisted-kinetic identity holds exactly (0). The repaired product is the same thing as the literal mass
    term χ_M ⊗ D_L with the kinetic term twisted by χ₊, written with the adopted Krein form.
- **R-VEC, the fibre vectors.** A V₋ generator Γ(v) lies in reading A's menu (1.6 × 10⁻¹⁵). It lies entirely outside
  the repaired menu (residual 1.00). χ₊Γ(v) lies inside it (1.7 × 10⁻¹⁵).
- **R-RECON, thm:fermionic(b).** Both data satisfy the three matrix relations exactly. The sign s_tot decides:
  - Adopted: s_tot = +1, so the Grassmann reconstruction factor 1 − s = **0**. It cancels the kinetic and Dirac
    terms, as the paper's theorem says.
  - Repaired: s_tot = −1, so the Grassmann factor is **2**. The kinetic and Dirac terms are kept.
  - In both, the Majorana cross block is antisymmetric (5.6 × 10⁻¹⁶, norm 0.99), so it survives with Grassmann
    coefficients.
- **R-A4.** The Dirac–Majorana mixed part of Tr D⁴ is **+0.245** for the repaired D_F, equal to the Euclidean
  +0.245. The literal operator gives −0.245.

### What the repair means (§6, the pre-registered case "UNIQUE REPAIR and REPAIR HEALTHY")

- **One change of finite datum repairs reading A's Lorentzian formulation.**
  - The finite real structure and Krein form go from (J₊, χ₋) to (J₋, γ_F). The product rule is the paper's, unchanged.
  - The finite operator in the product becomes D_F = χ₊D_L. Equivalently, up to the datum symmetry V, it is iD_E,
    which is Barrett's encoding.
  - Within the paper's candidate data, the repair is unique.
- **What stays the same:**
  - the finite algebra, order zero and the first-order equalizers (24, 13, 40);
  - the fluctuation space (24 = 8 + 16);
  - the Sym²(16) menu type with its ν_R Majorana line;
  - the Euclidean operator D_E, which is now the Hermitian partner through both fundamental symmetries:
    D_E = χ₋D_L = s·γ_FD_F.

  So every Euclidean result, and the finite Wick rotation of prop:wick, stands.
- **What is gained:**
  - physical shells for every element of the menu, with the Euclidean masses and the Euclidean seesaw;
  - Majorana–Weyl spinors (J² = +1, Jχ = χJ), so the fermions need no doubling;
  - a kinetic metric definite on all of H₊;
  - the Grassmann reconstruction of thm:fermionic(b), which now keeps every term (s_tot = −1);
  - the Clifford-compatible real structure J_F = J₋ of thm:physical(c);
  - the Euclidean sign of the Dirac–Majorana a₄ cross term.
- **A plain-language form of the repair (analytic, from the definitions; not a check).**
  - On the Weyl space H₊, χ_M ⊗ X acts as −1 ⊗ γ_FX for odd X.
  - So the repaired product acts as p̸ ⊗ 1 − s·(1 ⊗ D_E): the textbook Lorentzian Dirac operator with the Hermitian
    (Euclidean) mass matrix.
  - The literal product acts as p̸ ⊗ 1 − s·(1 ⊗ χ₊D_E), whose Majorana block is anti-Hermitian. That wrong phase on
    the Majorana block is Job 1's tachyon.
- **What is given up:**
  - **The Krein form is no longer uniform over the fourteen generators of Cl(7,7).** β = β_M ⊗ 1 is invariant under
    Spin⁺(1,3) × Spin(6) × Spin(4), not under the fibre boosts. In the separated reading the fibre boosts are not
    symmetries of the fermions, so this may cost nothing physical. That is an argument, not a result of this protocol.
  - **The literal statement that D_F is Clifford multiplication by the fibre vectors.** The bidoublet of D_F is χ₊Γ(v),
    not Γ(v) (R-VEC). Since χ₊ = +1 on particles and commutes with Γ(v), it acts on the particle sector exactly as
    Γ(v).
    - This is the same distinction that sec:adopted used to reject the (2,2) reading. The paper's rationale for
      assumption ass:A therefore needs restating for the repaired datum: the identification holds for D_L and on the
      particle sector, not for D_F on all of H.
- **Paper items touched (each needs re-reading; none is decided here):**
  - sec:composition, thm:physical(b)–(c), thm:fermionic(a)–(b), sec:adopted (ass:A) and prop:wick;
  - the CLE statements. With β_eff = 1 the Σ ghost goes, and the 22 Sep panel's finding applies: Connes–Lott is
    exactly degenerate on the Pati–Salam first-order space;
  - the CLE kinetic-sign complementarity of sec7c_join;
  - the restatement's input "the choice of finite Krein form in the Lorentzian formulation".
- **Consequence for Job 2.** The finite masses of the repaired product sit on the positive axis. Job 2's reading
  therefore applies to it: the lock holds, and the reflected-arena loophole does not arise. The vacuum orientation is
  still not supplied.

### Stated priors against outcomes

| item | prior | outcome |
|---|---|---|
| Controls C-0–C-3 and K2-0–K2-2 pass | 90 % | yes |
| Q1: UNIQUE REPAIR / UNIQUE (OTHER) / MULTIPLE / NONE / INCONCLUSIVE | 82 / 2 / 5 / 5 / 6 % | **UNIQUE REPAIR** |
| Q2: REPAIR HEALTHY / DEFECTIVE / INCONCLUSIVE | 85 / 9 / 6 % | **REPAIR HEALTHY** |
| G: equalizers equal reading A's (24, 13, 40) | 95 % | yes |
| R-NG | 95 % | yes |
| R-EQ (i)–(iii) | 90 % | yes |
| R-RECON (s_tot = −1 repaired, +1 adopted) | 90 % | yes |
| R-A4 (+0.245) | 90 % | yes |

## Erratum (30 October 2026, spectral-action audit; not part of the frozen protocol or of the run)

Source: `notes/spectral_action_audit_2026-10-30/NOTE.md` §3 (K-1 and K-2, conventions), each confirmed by a verifier.
No verdict, label or grade changes. Appended below everything else; the bytes above are unchanged.

- **Two items of "What is gained" (K-1, K-2).**
  - l.440: the Majorana–Weyl restriction is not needed to avoid the doubling. The Pfaffian of the same J-bilinear
    already removes it (Connes 2006; Chamseddine–Connes–Marcolli, eq. (1.4)). The restriction is the prescription
    adopted here, not the only cure; the finite-geometry paper now says so (§4 and §6).
  - l.444: the repaired operator squares to minus the Euclidean one, D_F² = −D_E². R-A4 compares only Tr D⁴, which
    equals Tr D_E⁴, so "the Euclidean sign of the a₄ cross term" is a statement about Tr D_F⁴, not about Tr f(D_F²),
    which nothing here evaluates. Every later spectral-action computation uses D_E.
