# Test T1: an independent check of the topology review's three general results — frozen protocol (25 September 2026)

*Written for `FOLLOW_ON_PROMPT_2026-09-25_dynamics_tests.md` (T1) and frozen at creation, before any T1 computation.
Everything above the marker line at the end of this protocol is frozen. Results are appended below it; deviations
are recorded there as deviations, and the verdict under the frozen rules is always reported first.*

## 0. Purpose, rules and inputs

### 0.1 What is checked

The topology review (`notes/topology_2026-09-25/TOPOLOGY_AND_BEYOND.md`, exploratory, not pre-registered) states three
general results about spectral Pati–Salam (PS) models and asks for an independent check before they are written up
(its §7 item 1):

- **(a) The class-weighted lock** (review §2). On a flat-connection background with any holonomy, a constant finite
  Dirac operator commutes with the holonomy, and for completely monotone (CM) cutoffs the spectral action is a
  positively weighted sum of single traces, one per holonomy class; rank one is the fixed-norm maximum inside every
  class.
- **(b) The charge-bit no-go** (review §3). No holonomy (any π₁, abelian or not) and no flux that keeps
  SU(3) × SU(2)_L unbroken and a (1,2,2) zero mode separates ν_Rν_R from ν_Re_R and e_Re_R. Folded in, from the same
  enumeration: W_B = exp(2πi(B−L)) = exp(4πiY) is, up to conjugation and the centre, the unique holonomy that keeps
  SU(3) × SU(2)_L and a Higgs zero mode and leaves only leptonic components of the (4,1,2) precursor X.
- **(c) The spectral-triple orbifold lift** (review §3). With an orbifold parity implemented canonically on the
  finite spectral triple, U = u J u J⁻¹ for an inner involution u of A_F = H_R ⊕ H_L ⊕ M₄(ℂ):
  - every SU(2)_R-breaking parity with SU(2)_L unbroken gives all Higgs components the phases ±i, so no Higgs zero
    mode survives;
  - keeping the Higgs forces u_R = ±1, and then ν_Rν_R, ν_Re_R and e_Re_R share one parity;
  - the colour–lepton parity keeps the Higgs and removes the leptoquark, gives qq and ℓℓ Majorana components the same
    parity, and the central (fermion-number) freedom toggles which Majorana sector survives, uniformly.

### 0.2 Independence

- The derivations below are written for this protocol. The review's scripts `topo_projection_scan.py` and
  `topo_ncg_orbifold_lift.py` are **not read or imported** before the T1 results are appended. Their committed logs are
  compared at the end (§6), and that comparison cannot change a verdict.
- The finite geometry is the programme's own reading-A geometry, obtained through `scripts/jl_common.py`
  (`finite_objects()`, which imports `fst_check2` and `fst_check3` unchanged and re-implements the `cl_onefamily`
  helpers verbatim, because importing `cl_onefamily` raises MemoryError). `jl_common` is imported unchanged and its
  `startup()` is not called.

### 0.3 Rules

1. **Freezing.** Nothing above the marker changes after freezing (sha256 of the prefix up to and including the marker
   line).
2. **Files.** Scripts `scripts/dt1_*.py`, each checking this protocol's frozen-prefix hash at start-up; logs
   `results/dt1_*_runN_output.txt`, one per run, failed runs kept; records `results/dt1_*.json`.
3. **Imported code.** `scripts/jl_common.py` unchanged (sha256 recorded at start-up), for `finite_objects()` only.
4. **Variants.** A variant not listed here may be reported, but it cannot change a verdict.
5. **Reporting.** Every verdict states the numbers it rests on.
6. **Runtime.** CPython 3.12 at `<home>\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe`
   with `scripts/_deps`; `PYTHONIOENCODING=utf-8`.

### 0.4 Conventions (stated once)

- H_F = ℂ³² (one family, 16 ⊕ 16̄), J = C∘(complex conjugation) with J² = +1, grading γ_F = χ, Krein form β = χ₋
  (reading A), representation π_CC of A_F = Cl⁰(V₊) ⊕ Cl⁰(V₋) = M₄(ℂ) ⊕ (ℍ ⊕ ℍ), all from `finite_objects()`.
- Gauge generators on H_F: the spin(6) ⊕ spin(4) bivectors of `finite_objects()` (`so6`, `suL`, `suR`), anti-Hermitian.
  B−L, T3L and T3R are the elements of these algebras acting on the colour basis e₄ and on the 2_L, 2_R bases as
  (i/2)diag(1/3,1/3,1/3,−1), (i/2)σ₃ and (i/2)σ₃ (fitted as in `cl_onefamily`, re-implemented here). A torus element
  is U_h = exp(2π Σ θ_a X_a) with X_a these anti-Hermitian generators, so exp(2πiθ(B−L)) = exp(4πθ·T_BL).
- The Dirac + Majorana arena is W66 (272 real dimensions: all odd, β-self-adjoint, J-real operators). Its named
  components are identified by projection onto explicit matrix units built from the flavour states
  ν, e, u, d (L and R) of `cl_onefamily`'s construction: the Higgs (1,2,2) up and down columns, the (15,2,2) colour
  octet, singlet and leptoquark parts, and the Majorana (10,1,3) leptonic triplet ν_Rν_R, ν_Re_R, e_Re_R, its quark
  and quark–lepton parts, and the (6,1,1).

## 1. T1(a): the class-weighted lock

### 1.1 The statement to prove (Proposition A)

Let (M, g) be a Riemannian spin four-manifold, compact or of bounded geometry, E_F → M the flat bundle with fibre H_F
associated with a flat PS connection A of holonomy ρ: π₁(M) → PS (any group; any spin structure). Let
D = D_{M,A} ⊗ 1 + γ₅ ⊗ D_F with D_F a constant finite Dirac operator. Then:
1. {D_{M,A} ⊗ 1, γ₅ ⊗ D_F} = −iγ₅γ^μ ⊗ ∇^A_μ D_F (up to the sign convention of D_M), so D² = D²_{M,A} ⊗ 1 + 1 ⊗ D_F²
   iff D_F is parallel, i.e. iff [ρ(γ), D_F] = 0 for all γ ∈ π₁(M).
2. Let H_F = ⊕_c V_c ⊗ K_c be the isotypic decomposition under the closure of ρ(π₁). Then D_F² = ⊕_c 1_{V_c} ⊗ B_c and
   Tr e^{−tD²} = Σ_c τ_c(t) Tr_{K_c} e^{−tB_c}, with τ_c(t) = Tr e^{−tD²_{M,ρ_c}} > 0 (per unit volume when M is not
   compact).
3. For CM f(u) = ∫e^{−su}dν(s), ν ≥ 0: Tr f(D²/Λ²) = Σ_c Σ_j Φ_c(b_{c,j}) with Φ_c(b) = ∫dν(s) τ_c(s/Λ²) e^{−sb/Λ²},
   convex and non-increasing; the functional is Schur-convex in each class's spectrum separately, and at fixed class
   norm the rank-one spectrum of that class is its maximum.

The proof is written out in the results. A step that fails, or needs a hypothesis not in the review, makes (a)
CORRECTED.

### 1.2 Numerical spot-check on S¹_L × ℝ³ (independent code, `dt1_lock.py`)

- **Holonomies** (torus elements acting on H_F, built from the generators of §0.4; the commuting Majorana components
  and the classes are computed, not assumed):
  - H0: trivial (control);
  - H1: W_B = exp(2πi(B−L));
  - H2: exp(iπ(B−L)) (the lepton class twisted by ½);
  - H3: exp(2πiθ(B−L)) with θ = (√5 − 1)/4 (a generic B−L angle);
  - H4: the torus element exp(2πi(T3R/2 − (B−L)/4)) up to the sign conventions fixed in the script, chosen so that
    ν_R and e_R carry phases +1 and −1: both diagonal Majorana entries are allowed and they lie in different classes.
- **Spin structures:** periodic and antiperiodic along S¹.
- **Class weights:** τ_c(s) = 4(4πs)^{−3/2} Σ_n e^{−s k_{c,n}²}, k_{c,n} = 2π(n + θ_c + ε/2)/L (ε = 0, 1 the spin
  structure), evaluated by the direct sum and by the Poisson form.
- **Cutoffs** (Λ = 1):
  - CM: f = e^{−u}; f = (1+u)^{−3}.
  - Non-CM, healthy (f ≥ 0, so π_f ≥ 0): f = (1−u)₊²; f = e^{−u}(1 + 0.9 cos 4u).
  - For the non-CM cutoffs Φ_c(b) = Σ_n G(k_{c,n}² + b), G(x) = (2/π²)∫₀^∞ q² f(q² + x) dq.
- **Grid:** LΛ ∈ {1, 2, 3, 5, 10, 30}; class norm S ∈ {10⁻³, 10⁻², 0.1, 0.3, 1}.
- **Comparisons.**
  - *Within one class:* rank one against the equal-Takagi-value spread of the same class norm, in every class that
    admits at least two right-handed Majorana states: one family (r = 2) and three identical families (r = 6).
    D_in ≡ V(rank one) − V(spread); the lock says D_in ≥ 0.
  - *Across classes* (H4, and H2 against H0 as the class-weight change): rank one in class a, rank one in class b,
    and the spread over a and b at equal total norm.
- **Direct-operator control** (N2). For fixed transverse momentum, the operator
  D = σ₁ ⊗ 2π(n + Θ)/L + σ₂ ⊗ p + σ₃ ⊗ D_F on (modes |n| ≤ 40) ⊗ ℂ² ⊗ ℂ³², with Θ the holonomy angle matrix, is built
  and diagonalised. For a D_F commuting with the holonomy, Tr f(D²) must equal the class formula to 10⁻¹⁰ relative;
  for a D_F that does not commute, the cross term ‖{σ₁ ⊗ K, σ₃ ⊗ D_F}‖ must be nonzero and the class formula must
  fail.

### 1.3 Decision rule for (a)

- **CONFIRMED** iff all of:
  - (P) the proof of Proposition A is complete with the review's hypotheses;
  - (N1) for both CM cutoffs, D_in ≥ −10⁻¹²·|V| at every grid point, holonomy, spin structure and r;
  - (N2) the direct-operator control passes.
- **CORRECTED** iff (N1) and (N2) pass but the proof needs a hypothesis that the review does not state, or the
  review's scope statement is wrong in a way that matters (for example a class structure it misdescribes).
- **REFUTED** iff (N1) fails at some point and the failure survives a resolution check (the n-sum and the momentum
  quadrature refined by a factor 2).
- **Recorded, not decisive:** the non-CM within-class results (the review, after test B, says flips occur only at the
  cutoff scale; record the (LΛ, S) cells with D_in < 0) and the across-class comparisons (the review says a holonomy
  can make one class cheaper, "orientation imprinting"; record the signs).

## 2. T1(b): the charge-bit no-go and the W_B uniqueness

### 2.1 The statements to prove (Proposition B)

- **(B1) Holonomies, any π₁.** Let ρ(π₁) centralise SU(3) × SU(2)_L in PS, and let the (1,2,2) have a nonzero
  ρ-invariant vector. Then ρ acts on the right-handed lepton doublet (ν_R, e_R) by a scalar, so ν_Rν_R, ν_Re_R and
  e_Re_R carry one common character.
  - Abelian torus route: the weight condition.
  - Non-abelian route: the SU(2)_R part of every ρ(γ) must fix a vector of ℂ² up to the SU(2)_L-centre sign; an
    element of SU(2) with an eigenvalue ±1 is ±1.
- **(B2) Fluxes.** Let a constant abelian field strength along Q ∈ Lie(PS) on an internal surface leave
  SU(3) × SU(2)_L unbroken and admit a massless (1,2,2) mode (a component of zero Q-charge). Then Q has no SU(2)_R
  component, and the three leptonic Majorana components carry one Q-charge.
- **(B3) W_B uniqueness.** Up to conjugation and the centre, the only torus holonomy that centralises
  SU(3) × SU(2)_L, keeps a (1,2,2) zero mode and leaves only leptonic components of X ∈ (4,1,2) invariant is
  exp(2πi(B−L)) (order 3).

### 2.2 Own scan (`dt1_charge_bit.py`)

- **Abelian.** All elements of the maximal torus of SU(4) × SU(2)_L × SU(2)_R of order N ≤ 12, as exponent vectors
  (a₁…a₄; b; c)/N with Σa ≡ 0 mod N, reduced by the Weyl group of each factor. For each: does it centralise
  SU(3) × SU(2)_L (three equal SU(4) exponents; b ∈ {0, N/2}); does the (1,2,2) have an invariant component; the phases
  of the three leptonic Majorana components; which X components are invariant.
  - The weight bookkeeping is cross-checked on H_F: for every surviving class, the torus element is exponentiated in
    the finite geometry and its action on the named W66 components is computed directly.
- **Non-abelian.** Images generated by two elements (g₁, g₂), each a centraliser element of SU(3) × SU(2)_L: a torus
  element of U(1)_{B−L} × Z(SU(4)), a sign in SU(2)_L, and an SU(2)_R part drawn from the binary tetrahedral,
  octahedral and icosahedral groups and from random SU(2) elements (500 pairs per family). Record whether a Higgs zero
  mode exists (a common fixed vector), and if so the leptonic Majorana characters.
- **Fluxes.** Q = a(B−L) + b T3R + c T3L on the grid a, b, c ∈ {−2, −3/2, …, 2}: which keep SU(3) × SU(2)_L (c = 0),
  which leave a Higgs component of zero charge, and the charges of the three leptonic Majorana components.

### 2.3 Decision rule for (b)

- **CONFIRMED** iff the proofs of (B1)–(B3) are complete, the scans find no class, image or flux with a Higgs zero
  mode and SU(3) × SU(2)_L unbroken that separates ν_Rν_R from the other two leptonic components, and the colour
  projectors found by the abelian scan are exactly W_B up to conjugation and the centre.
- **CORRECTED** iff the no-go holds but a stated detail is wrong (a count, the order of W_B, the identification
  exp(2πi(B−L)) = exp(4πiY), or the uniqueness up to conjugation and the centre).
- **REFUTED** iff a separating holonomy or flux is found and confirmed on H_F.

## 3. T1(c): the spectral-triple orbifold lift (`dt1_orbifold.py`)

### 3.1 Inner involutions

u = (u_R, u_L, u₄) ∈ H_R ⊕ H_L ⊕ M₄(ℂ) unitary with u² central in A_F, so that Ad(u) is an involution of A_F:
- u₄ ∈ {1, CL, P₂₂} with CL = diag(1,1,1,−1) (colour–lepton parity) and P₂₂ = diag(1,1,−1,−1) in the colour basis,
  each multiplied by the central phase e^{iφ}, φ ∈ {0, π/4, π/2, 0.3}; the element of Cl⁰(V₊) ≅ M₄(ℂ) acting on the
  4̄-sector as required is found by solving on the real basis of Cl⁰(V₊).
- u_L ∈ {+1, −1, the unit imaginary quaternion along T3L}.
- u_R ∈ {+1, −1, the unit imaginary quaternions along T3R and along T1R, and a generic unit imaginary quaternion}.
- The canonical implementation U = π(u) J π(u) J⁻¹.

### 3.2 What is computed

For each u: the map Ad(U) on W66 (a real 272 × 272 matrix); its eigenvalues; and, for each named component of §0.4,
its eigenvalue (or the eigenvalues of the block it spans). Controls: U unitary, [U, J] = 0, [U, β] = 0, [U, γ_F] = 0,
Ad(U) maps W66 to itself (relative residual below 10⁻¹²).

### 3.3 The spinor convention (stated before computing)

On S¹/Z₂ × M⁴ × F the product Dirac operator for an odd-dimensional base is D = D₅ ⊗ γ_F + 1 ⊗ D_F, and a
reflection y → −y acts on five-dimensional spinors by Γ^y, which anticommutes with D₅ ⊗ 1. Two parities are
available: P_O = R ⊗ Γ^y ⊗ U, which leaves invariant the components with U D_F U⁻¹ = −D_F, and
P_E = R ⊗ Γ^y ⊗ U γ_F, which leaves invariant those with U D_F U⁻¹ = +D_F. **This protocol adopts P_E**, because with
the trivial involution (u = 1) it is the only one of the two that reproduces the four-dimensional almost-commutative
model on the fixed branes: the zero modes satisfy Γ^y ⊗ γ_F = 1, the chirality condition γ₅ ⊗ γ_F = 1, and all of
D_F survives; P_O with u = 1 projects out all of D_F. Results are also reported in P_O; a claim counts as convention
independent only if it holds in both.

### 3.4 Claims checked and decision rule for (c)

- (c1) For every u with u_L = ±1 and u_R a unit imaginary quaternion, and every central phase: every Higgs (1,2,2)
  component has Ad(U) eigenvalue ±i (so no zero mode in either convention).
- (c2) Among the enumerated involutions with u_L = ±1, a Higgs zero mode exists (in P_E) only for u_R = ±1, and then
  the three leptonic Majorana components ν_Rν_R, ν_Re_R, e_Re_R have one common eigenvalue.
- (c3) For u₄ = CL (u_R, u_L = ±1): the Higgs (1,2,2) survives in P_E; the (15,2,2) leptoquark components are removed;
  the qq and ℓℓ Majorana components share one eigenvalue and the qℓ components the opposite one; changing the central
  phase φ by π/2 exchanges which of the two Majorana sectors survives, uniformly.
- **CONFIRMED** iff (c1)–(c3) hold in P_E and (c1), and the "one common eigenvalue" parts of (c2) and (c3), hold in
  both conventions.
- **CORRECTED** iff the substance holds (no canonical parity keeps the Higgs and isolates ν_Rν_R) but a stated detail
  fails or depends on the convention.
- **REFUTED** iff some enumerated canonical parity keeps a Higgs zero mode (in P_E) and leaves ν_Rν_R as the only
  invariant leptonic Majorana component.

## 4. Controls (all must pass before a verdict counts)

- **K0.** The frozen-prefix hash; the sha256 of `jl_common.py` recorded.
- **K1.** J² = +1, Jγ_F = −γ_F J, and the generators: B−L, T3L, T3R, and Q = T3L + T3R + (B−L)/2 act on the 16 with the
  expected charges of ν_L, e_L, u_L, d_L, ν_R, e_R, u_R, d_R (to 10⁻¹²).
- **K2.** The reading-A Majorana line D_maj of `finite_objects()` commutes with SU(3) × SU(2)_L × U(1)_Y and not with the
  broken generators; its stabiliser dimension is 12.
- **K3.** The class weights: Poisson and direct sums agree to 10⁻¹².
- **K4.** For each torus element used in (a) and (b), the Majorana components that commute with it, computed on H_F,
  agree with the weight bookkeeping.

## 5. Stated priors (before any T1 computation)

| item | CONFIRMED | CORRECTED | REFUTED |
|---|---|---|---|
| (a) class-weighted lock | 85 % | 12 % | 3 % |
| (b) charge-bit no-go and W_B uniqueness | 80 % | 17 % | 3 % |
| (c) orbifold lift | 65 % | 30 % | 5 % |
| controls pass | 90 % | | |

Drafting expectations (not computed): (a) is an elementary argument once the cross term is written out, and on
S¹ × ℝ³ the lock should hold within classes for any decreasing cutoff; the generic B−L angle forbids every Majorana
entry, so its within-class comparison is vacuous. (c) is the item most exposed to a convention choice.

## 6. After the verdicts (cannot change them)

- Comparison with the review's committed logs (`working/topo_projection_scan_run1_output.txt`,
  `working/topo_ncg_orbifold_lift_run1_output.txt`): class counts and the orbifold table.
- A proposition–proof write-up for the restatement paper, including the correction of `restatement.tex`
  l.1734–1735 (the summary sentence that states the curved-background lock without its hypothesis), as LaTeX-ready text.

(Results follow below; nothing above this line was edited after the run.)


## Results (appended 25 September 2026, after the runs)

### Files, hashes and deviations

- **Script:** `scripts/dt1_run.py`, with the start-up module `scripts/dt_common.py`.
- **Logs:** `results/dt1_run_run1_output.txt` (run 1, kept) and `results/dt1_run_run2_output.txt` (run 2).
- **Record:** `results/dt1_run.json` (run 2).
- **Hashes:** both runs check the frozen prefix (`af605a2b…0251`) and record `jl_common.py` as `125ebbf0…` (unchanged).
- **Deviation 1 (implementation, fixed in run 2).**
  - The protocol's N2 uses "Θ the holonomy angle matrix". Run 1 used instead the PS generator from which each holonomy
    was built (for W_B, Θ = B−L).
  - With that Θ, some tested configurations commute with the holonomy but carry an integer charge under Θ; the ν_R
    Majorana line under W_B has charge 2. In the gauge A_y = 2πΘ/L they are not covariantly constant, and the direct
    trace missed the class formula by 2–7 %.
  - Run 1's pass/fail line compared against [Θ, D_F] instead of [U, D_F], so it printed PASS for the wrong reason.
  - Run 2 uses the angle matrix Σ_c θ_c P_c of the holonomy (principal angles on its eigenspaces), as the protocol
    says, and adds a recorded diagnostic N2′ in the PS-generator gauge (below). Every other number of run 2 is
    identical to run 1.
- **Deviation 2 (bookkeeping).** `dt_common.py` gained the entries of later protocols during the session; the T1 code
  path did not change.
- **Order of work:** the review's scripts were not opened. Their committed logs were read after the verdicts, for §6.

### Verdicts under the frozen rules

| item | verdict | numbers it rests on |
|---|---|---|
| controls | all **PASS** (K1, K2, K3, K4a, K4b, the SU(2)_R element check, the orbifold controls) | charges to 1 × 10⁻¹⁶; D_maj stabiliser 12; Poisson against direct weights 5 × 10⁻¹⁴; weight bookkeeping against H_F agrees at every holonomy and at 144 torus classes; orbifold residuals ≤ 1 × 10⁻¹⁵ |
| **(a) class-weighted lock** | **CORRECTED** (the result stands; the proof's first step is misstated) | N1: all 720 completely monotone within-class comparisons have D_in ≥ 0 (smallest D_in/\|V\| = +3.6 × 10⁻¹²). N2 (run 2): the direct trace equals the class formula to ≤ 4 × 10⁻¹⁶ in the 6 commuting cases and misses it by ≥ 4.8 × 10⁻³ in the 4 non-commuting ones. N2′: see (a) below |
| **(b) charge bit and W_B** | **CONFIRMED** | 2016 SU(4)-breaking torus classes, 84 with a Higgs zero mode, 0 separating ν_Rν_R, 0 splitting the three leptonic phases; 4 colour projectors, all equal to W_B^{±1} on H_F; 52 non-abelian image pairs with a Higgs zero mode, all with central SU(2)_R parts, leptonic fixed dimensions only 0 or 6; 9 flux vectors keep SU(3) × SU(2)_L and a neutral Higgs component, 0 split the leptonic charges |
| **(c) orbifold lift** | **CONFIRMED** | (c1) Higgs eigenvalues ±i in all 108 cases; (c2) a Higgs zero mode only for u_R = ±1, then one common leptonic eigenvalue in both conventions; (c3) CL keeps the Higgs, removes the leptoquark, qq and ℓℓ share the eigenvalue, qℓ the opposite, and φ → φ + π/2 flips all of them; refutation search 0 cases |

The script labels (a) CONFIRMED on its numerical rule. The label above is CORRECTED because of the proof, as follows.

### (a) The class-weighted lock

**What is wrong in the review's argument, and the fix.**
- The review's Step 1 writes the cross term as γ^μγ_M ⊗ [A_μ, D_F] and says it vanishes "iff D_F is covariantly
  constant, i.e. iff D_F commutes with ρ(π₁(M))". The first equivalence holds for a D_F that is constant in a gauge
  with constant A_μ. The second does not follow: in such a gauge [A_μ, D_F] = 0 is sufficient but not necessary for
  commuting with the holonomy.
- The failure is not academic. It bites exactly on the broken-direction holonomies that the review is about.
  - Under W_B = exp(2πi(B−L)) written with A_y = 2π(B−L)/L, the ν_R Majorana line commutes with W_B but not with A_y.
  - N2′ measures the difference. The constant D_F in that gauge misses the class formula by 0.5–5 % (at LΛ = 1.5
    and 4, for the three commuting configurations tested). The covariantly constant configuration in the same gauge,
    D_F(y) = e^{−iA_y y} D_F e^{iA_y y}, whose Fourier entries are shifted by integer charges, agrees with it to
    ≤ 7 × 10⁻¹⁴.
- **The correct statement.**
  - The cross term is iγ^μγ₅ ⊗ ∇^A_μ D_F, and it vanishes iff D_F is parallel.
  - A parallel section is fixed by its value at a base point, which must commute with the holonomy group; conversely
    every holonomy-invariant value extends uniquely.
  - In the gauge A = 0 on the universal cover (twisted boundary conditions) a parallel D_F is constant.
  - The rest of the review's argument then goes through: the isotypic decomposition, positive twisted heat traces,
    and the class-by-class Schur convexity for completely monotone cutoffs.
- `notes/dynamics_tests_2026-09-25/T1_restatement_insert.tex` gives the corrected Proposition and proof, with the
  caveat as a remark.

**Numerics (S¹_L × ℝ³, run 2).**
- **Holonomy arenas.** The Majorana components that commute with each holonomy were computed on H_F:
  - H0 (trivial): 72;
  - H1 (W_B) and H2 (exp(iπ(B−L))): 6, the right- and left-handed leptonic triplets;
  - H3 (a generic B−L angle): 0, so every Majorana entry is forbidden and the within-class comparison is vacuous;
  - H4: 2, ν_Rν_R and e_Re_R, in different classes (holonomy phases +1 and −1).
- **Within one class.**
  - Completely monotone cutoffs lock at every point of the grid: LΛ ∈ {1, …, 30}, S ∈ {10⁻³, …, 1}, both spin
    structures, one family and three families.
  - The positive non-increasing cutoff (1 − u)₊² never flips. A short argument explains why: on S¹ × ℝ³ the
    per-mode function has G″(x) = −(1/π²)∫f′(q² + x)dq ≥ 0 for every non-increasing f. So on these backgrounds the
    lock needs only a non-increasing cutoff, not a completely monotone one.
  - The positive non-monotone cutoff e^{−u}(1 + 0.9cos 4u) flips in 48 of 360 rows, all with LΛ ≤ 5. That is the
    cutoff scale, as test B found on curved backgrounds.
- **Across classes (H4).**
  - With the periodic spin structure, the rank-one ν_R condensate, in the untwisted class, beats both the spread and
    the rank-one e_R condensate in 73 of the 120 periodic rows of the cutoff–L–S grid (2 more with the antiperiodic
    one), up to LΛ = 10.
  - With the antiperiodic spin structure the e_R class becomes the untwisted one and the preference swaps.
  - So a holonomy can imprint an orientation across classes, set by the class weights τ_c and not by any charge. By
    (b), such a holonomy has no Higgs zero mode.
- **Scope, unchanged from the review:** non-flat broken-direction backgrounds beyond quadratic order, non-parallel
  (twisted-profile) condensates and Lorentzian/Krein signature remain outside.

### (b) The charge-bit no-go and W_B

- **The proofs.**
  - (B1) The centraliser of SU(3) × SU(2)_L is U(1)_{B−L}·Z(SU(4)) × Z(SU(2)_L) × SU(2)_R. An invariant Higgs vector
    forces every SU(2)_R part to have an eigenvalue ±1, hence to be ±1. The lepton doublet then carries one scalar,
    and the three bilinears carry its square.
  - (B2) A massless charged scalar is impossible in a flux (its lowest Landau level sits at |qF|). With SU(2)_L
    unbroken, Q = a(B−L) + bT3R; the Higgs charges ±b/2 force b = 0, and the three bilinears have one charge.
  - (B3) Solving the torus conditions gives α ∈ {1/3, 2/3} with b = c = 0, or α ∈ {1/6, 5/6} with b = c = 1/2.
  - All three are written out in the insert.
- **The scan.** Torus elements with denominators ≤ 12 (c up to its Weyl sign) give:
  - 2208 classes commuting with SU(3) × SU(2)_L;
  - 2016 of them breaking SU(4);
  - 84 of those with a Higgs zero mode;
  - 0 separations and 0 splits.
  - The 4 projector classes are (α, b, c) = (1/3, 0, 0), (2/3, 0, 0), (1/6, ½, ½) and (5/6, ½, ½). On H_F they
    act exactly as W_B or W_B⁻¹; the last two differ from the first two by (−1, −1, −1), which acts trivially.
- **Non-abelian images.** 2000 generator pairs were drawn from the binary tetrahedral, octahedral and icosahedral
  groups and from random elements of SU(2)_R, with a U(1)_{B−L}-and-centre colour part and an SU(2)_L sign.
  - 52 have a common Higgs fixed vector (12, 16, 9 and 15 in the four families), and all 52 have central SU(2)_R
    parts.
  - The fixed space of the leptonic Majorana triplet is always 0- or 6-dimensional (all three components or none).
- **Fluxes.** On the grid of 729 charge vectors, 81 keep SU(3) × SU(2)_L and 9 leave a neutral Higgs component, all
  with b = 0. None splits the three leptonic charges.

### (c) The spectral-triple orbifold lift

- **The convention (§3.3).** P_E = R ⊗ Γ^y ⊗ Uγ_F, so zero modes have U D_F U⁻¹ = +D_F. It is the only one of the two
  conventions in which the trivial involution u = 1 keeps the four-dimensional almost-commutative model: the brane
  zero modes satisfy Γ^y ⊗ γ_F = 1 and keep all of D_F. P_O is reported alongside.
- **Controls.** Across the 270 involutions (3 colour parts × 6 central phases × 3 u_L × 5 u_R), U is unitary and
  commutes with J, β and γ_F, and Ad U maps W66 into itself, all to ≤ 1 × 10⁻¹⁵. The M₄(ℂ) element realising each
  colour part is found to 4 × 10⁻¹⁶.
- **The three claims hold as the review states them:**
  - (c1) holds for all 108 cases with u_L = ±1 and u_R imaginary. The central phase of u₄ drops out of the (1,2,2)
    because the Higgs is a colour singlet.
  - (c2) holds in both conventions.
  - (c3) holds for every central phase, including the toggle.
- **Nine outside cases.** Nine involutions keep a Higgs zero mode and exactly one invariant leptonic Majorana
  component. All nine have u_L = iσ₃, which breaks SU(2)_L and so lies outside the claims. The surviving component
  is ν_Re_R (charged) or a mixture, never ν_Rν_R alone.

### §6 Comparison with the review's committed logs (after the verdicts; cannot change them)

- **The four W_B projector classes are identical** (α = 1/3, 2/3 at b = c = 0; 1/6, 5/6 at b = c = 1/2).
- **The class counts differ only by enumeration convention.** The review counts 488 SU(4)-breaking Weyl classes, 62
  with a Higgs zero mode; this scan counts 2016 and 84, because it reduces only c by its Weyl sign. Both find no
  separation.
- **The canonical orbifold table agrees entry by entry** (the review's `topo_ncg_orbifold_lift` log), for:
  - CL alone at φ = 0, π/2 and π/4;
  - the R parity for all signs;
  - the SU(2)_L-breaking pair u_R = u_L = i, whose Higgs zero modes are the two diagonal components.

### The write-up for the restatement paper

`notes/dynamics_tests_2026-09-25/T1_restatement_insert.tex` (LaTeX, not yet inserted). It contains:
- Proposition prop:classlock (the class-weighted lock, stated with parallel D_F), with its proof;
- Remark rem:gauge-caveat (why "[A_μ, D_F] = 0" is the wrong condition, with the N2′ numbers);
- a remark on other cutoffs and imprinting (non-increasing cutoffs suffice on S¹ × ℝ³);
- Proposition prop:chargebit (holonomies of any π₁, fluxes, and the uniqueness of W_B), with its proof;
- Proposition prop:orbifold-lift (canonical parities), with its proof;
- the replacement for `restatement.tex` l.1733–1735, and the matching one-line change to Remark rem:lockscope and to
  open problem (b).

### Stated priors against outcomes

| item | prior | outcome |
|---|---|---|
| (a) CONFIRMED / CORRECTED / REFUTED | 85 / 12 / 3 % | CORRECTED (proof step; result stands) |
| (b) CONFIRMED / CORRECTED / REFUTED | 80 / 17 / 3 % | CONFIRMED |
| (c) CONFIRMED / CORRECTED / REFUTED | 65 / 30 / 5 % | CONFIRMED |
| controls pass | 90 % | PASS (run 2) |
