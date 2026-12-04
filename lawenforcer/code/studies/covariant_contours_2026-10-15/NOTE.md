# Gauge-covariant (per-k) contours along the signature transition (15 October 2026)

*Exploratory, not pre-registered. Requested by the session that started this one, as a follow-up to the 13 Oct
signature-transition study (`../signature_transition_2026-10-13/NOTE.md`) using sections B and C of the 15 Oct
extension report (`gauge_metric_paper/extension_2026-10-15/REPORT.md`). Revised the same day after an independent
referee round (`working/referee_report.txt`; dispositions in §9). No paper or canon file was edited. Nothing is
committed.*

*Files: scripts in `checks/` (CC01–CC05, shared helpers `cc_common.py`); logs and JSON records in `checks/out/`
(the highest run number is final). The scripts import the 13 Oct `st_common.py` read-only, for its slices.*

*Interpreter: the Store Python 3.11.9 (numpy 2.3.3, scipy 1.16.2, sympy 1.14).*

## 0. Answers in brief

Three objects need to be kept apart:
- **the physical quotient** V/N_k (6 dimensions: 2 propagating polarisations and 4 constrained modes), on which
  the gauge-invariant action lives;
- **the gauge orbit** N_k (4 dimensions), on which that action vanishes;
- **the full fibre** V (10 dimensions).

What is said about the quotient is free of the two gauge conventions. For spacelike k its end plane still depends
on the transport and on the path's time direction (§1, §4.4). Statements about the full fibre also depend on two
choices the action does not make: the lift β of the quotient into V, and the real form of the gauge orbit (§4.5,
referee M2).

**Item (1). The physical factor of the per-k contour converges at every θ in [0, π), in every non-degenerate
covariant gauge. Whether the full Gaussian converges depends on how the gauge orbit is treated.**
- *The construction* (§1).
  - For each wave covector k, the gauge directions are the real diffeomorphisms k⊙(gξ) with ξ^μ real.
  - The k-transverse trace of the G-orthogonal slice is rotated by i. This is the LMS rule at θ = 0.
  - It is carried along g_θ by a natural frame of g_θ restricted to ker k.
- *The physical factor.* On the six physical directions S = ½√g c(k)·1 exactly, where c(k) = g^{ab}k_ak_b: all six
  modes share one phase (CC01.a–b, CC02.a).
  - For real k, Re S = ½cos(θ/2)|k|²_E > 0 at every θ < π.
  - For complex k it converges iff Re(√g c(k)) > 0 (CC02.d1).
  - At θ = π it converges exactly for the Feynman sign Im c(k) < 0 (CC02.d2).
  - It does not depend on the gauge (α, β), β ≠ 1 (CC01.c3).
- *Faddeev–Popov reduction (the LMS setting).* Divide out the real gauge orbit; no δ-function is needed (CC03.f).
  The reduced integral is then the physical factor, which converges at every θ in every gauge with β ≠ 1, and it
  does not depend on β.
- *Averaged gauges, compared like for like with ST06.h.*
  - With the real orbit kept real, the full per-k plane diverges past θ = π/3 in every covariant gauge, Feynman–de
    Donder included (CC03.b). At θ = 2, in (1, ½), (0.5, ½), (2, ½) and (1, 0), its worst eigenvalues are −0.990,
    −1.980, −0.495 and −0.990, against the tetrad's +0.270, −0.048, −0.024 and −0.459 (CC02.c1–c2). In that setting
    it is worse than the tetrad contour.
  - With the gauge block on its own per-k contour (complexified gauge parameters), the full plane converges in every
    averaged gauge tested: +0.2702 in all four (CC02.c3).
  - So "keep the real orbit real" works only with the orbit divided out. What is gauge independent is the physical
    factor.
- *β = 1 is a degenerate gauge.* No real 10-plane converges there at any θ (CC03.d). Drop (1, 1) from the 13 Oct
  gauge caveat. Whether an *ultralocal* contour exists in the non-Feynman averaged gauges remains open (13 Oct
  referee's search, suggestive).
- *The window survives the transport.* The transported LMS rule converges at every θ iff −1 < λ < −1/4 (CC02.e).
  The isotropy ρ = 1 holds iff λ = −½, independently of θ (CC01.e).
- Where both converge (Feynman gauge, θ < π/3), the per-k plane and the tetrad plane give the same Gaussian
  (CC03.e). Contours are defined up to deformation.

**Item (2). The Lorentzian end is neither the observer/tetrad slice nor the geometric slice.**
- *What it is, on the physical quotient (free of the gauge conventions).*
  - For timelike k the k-transverse traceless modes stay real and only the k-transverse trace (the gauge-invariant
    conformal mode) is rotated. This is the covariant (Mazur–Mottola) form of the Gibbons–Hawking–Perry rotation.
  - For spacelike k the two shears of ker k through its timelike direction are rotated as well.
  - On it S = (i/2)c(k)·1: all six physical modes carry one Feynman phase (CC04.d).
- *Not the geometric slice.* The geometric quotient mixes both phases. Under the Feynman iε its wrong-phase modes
  diverge, 1 for timelike k and 3 for spacelike k (CC04.d). Per-k convergence at real k alone would not exclude it
  as a boundary limit; the iε prescription does (§4.2).
- *Not V₊ ⊕ iV₋, even modulo gauge.* V₊ ⊕ iV₋ meets the complex gauge plane in at most 3 real dimensions, for every
  real k and every observer (proved, CC04.c3). So it does not descend to a contour of the physical quotient.
- *Observer dependence.*
  - For timelike k the end is canonical: it is the unique SO(3)-invariant real-positive plane.
  - For spacelike k it depends on the time direction n that the path rotates, through ker k ∩ n^⊥ only (CC04.f).
  - It must depend on it: no plane invariant under the little group SO(1,2) of a spacelike k is Feynman-convergent
    (CC04.e, proved).
- *Full fibre (conventions β = ½, ξ^μ real).* Re F = 0 and F/i has inertia (7,3) (timelike k) or (9,1) (spacelike
  k) (CC04.a2). These change with the conventions:
  - for β ≠ ½, Re F ≠ 0 (CC04.h1);
  - with tetrad-real gauge parameters the end is (6,4) or (10,0) (CC04.h2).
- **KO class** ((q − p) mod 8 of the real form on the plane, ST04's Clifford construction; this is signature
  arithmetic, not the KO dimension of any spectral triple):

  | where | physical quotient | full fibre, ξ^μ real, β = ½ | full fibre, tetrad-real orbit, β = ½ |
  |---|---|---|---|
  | Euclidean end | (6,0): 2 | (10,0): 6 | (10,0): 6 |
  | interior | (6,0): 2, real structure at every θ | no twisted real structure | – |
  | Lorentzian end, timelike k | (6,0): 2 | (7,3): 4 | (6,4): 6 |
  | Lorentzian end, spacelike k | (6,0): 2 | (9,1): 0 | (10,0): 6 |

  The only convention-free entry is the 6-dimensional quotient, and it is not comparable with the 10-dimensional
  13 Oct labels. On the full fibre the label is set by the convention for the divided-out orbit: KO 6, the 13 Oct
  value, under the tetrad-real form. **So the gauge-covariant contour neither confirms nor refutes the 13 Oct "KO 6
  at the Lorentzian end".**

**Item (3). The 18 Sep reading does not survive. In its place there is a convention-free theorem.**
- **Theorem (CC05.e).** Let τ′ be a polarisation of (V, G_η) that preserves the gauge plane N_k and induces the
  per-k Euclideanisation J_k on V/N_k. Then τ′ is not an observer polarisation.
  - *Proof.* Every observer polarisation flips η. But η = c_k − (2/c)kk, where c_k is the lifted trace (J_k c_k =
    −c_k) and kk is a gauge direction with G_η(kk,kk) = c²/2 > 0. If τ′ flipped η it would flip kk, a G-positive
    vector. ∎
  - The proof does not depend on β, on the real form of the orbit or on the transport. Measured margin:
    ‖τ′η + η‖ ≥ 3.87 against the analytic bound 2 (1600 random completions).
- **Consequences.**
  - With the real orbit kept real, the end plane is not a polarisation plane at all (lemma, CC04.c2).
  - With another real form it can be one (spacelike k, tetrad-real), but never an observer one (CC04.h2).
  - At θ = 0 the per-k plane is a Q4 datum (δ, flip of c_k). Under Q1's own map it is not a polarisation:
    ‖R_k² − 1‖ ∈ [3.9, 13.2] (CC05.b–c). This is consistent with Q4's rigidity theorem, which stands as stated.
- **Reading.** Calling the observer polarisation *the* Euclideanisation depends on two choices:
  - *the representative.* Contours are defined up to deformation; per k, the ultralocal and per-k planes give the
    same Gaussian where both converge;
  - *the framework.* In averaged-gauge Feynman–de Donder, V₊ ⊕ iV₋ is a legitimate convergent end. In the
    gauge-covariant FP form, no fibre polarisation is defined, and no completion of the per-k one is an observer
    polarisation.
- **Partly not new.** 13 Oct already showed that convergence does not select the Lorentzian end plane (ST05.g,
  ST06.d2–d4). That undercut Q4.5's "forced by convergence" within ultralocal contours.
- **What survives.**
  - A time direction is still needed, at spacelike momenta (the little-group obstruction). Timelike momenta supply
    their own rest frame.
  - The kinematic statement (an observer's polarisation has stabiliser so(6) ⊕ so(4)) is linear algebra and is
    untouched.

**Screen (7 Oct).** Nothing here is bundle-specific. Every statement concerns the quadratic gravitational
contour of any metric theory with the Einstein–Hilbert symbol.

## 1. The construction

Conventions are those of the 13 Oct study, so numbers compare directly:
- the path g_θ = diag(e^{iθ}, 1, 1, 1), with √det g_θ = e^{iθ/2};
- G_λ(h,k) = tr(g⁻¹hg⁻¹k) + λ tr(g⁻¹h) tr(g⁻¹k), with λ = −½ unless stated;
- Q_k is the Fierz–Pauli symbol (ST06's `fp_symbol`; the paper's Q_k);
- v_β(h) = hg⁻¹k − βk tr(g⁻¹h) is the gauge-fixing functional;
- S_{α,β} = −√g [Q_k − (1/α) v·g⁻¹·v] is the averaged-gauge action symbol, with (1, ½) = Feynman–de Donder.

A real 10-plane Γ converges for the mode pair (k, −k) iff Re S|Γ is positive definite (13 Oct referee, §1.1).
- Here Γ depends on k, and Γ_{−k} = Γ_k (CC01.f).
- In terms of h = a cos kx + b sin kx, a real diffeomorphism acts as (a, b) → (a + k⊙gξ_b, b − k⊙gξ_a). So the
  field contour is invariant under linearised real diffeomorphisms.

**The per-k plane.**

  Γ_k(θ) = N_k^ℝ ⊕ lift_β(C_k(θ)),

where:
- N_k^ℝ = {k⊙(g_θξ) : ξ ∈ ℝ⁴} are the real diffeomorphisms (δh_ab = k_aξ_b + k_bξ_a with ξ_b = g_bcξ^c);
- C_k(θ) = {AσA : σ real symmetric traceless} ⊕ iℝγ ⊂ Sym²(ker k). Here P is a δ-orthonormal real basis of
  ker k, δ is the path's Euclidean start, γ = PᵀgP, and A is the principal (symmetric) square root of γ;
- lift_β(s) is the unique h with h|_{ker k} = s and v_β(h) = 0. It exists for β ≠ 1 and c(k) ≠ 0.

Properties of the construction:
- At θ = 0 this is the LMS rule: gauge directions real, k-transverse traceless modes real, k-transverse trace
  rotated.
- It does not depend on the choice of P (CC01.f).
- It is continuous in θ (CC01.g). The fast rotation sits at θ → π for nearly null k.
- C_k is the same 6-plane for every λ in the window.

**Why the physical factor is so simple.**
1. On V/N_k, Q_k = −½c(k)·ADM_γ(s,s), with s = h|_{ker k}, for complex g as well. This is Theorem B(3) of the
   15 Oct report, continued as a polynomial identity (CC01.a).
2. ADM_γ(AσA) = tr σ² − (tr σ)², which equals tr σ₀² + 6t² on σ = σ₀ + it·1 (CC01.b).

So S = ½√g c(k) × (identity) on the lifted C_k. The gauge-fixing term vanishes there because v_β = 0 on the lift,
and there are no cross terms with N_k^ℂ, by gauge invariance (CC01.c).

**Faddeev–Popov reduction without a δ-function** (referee S1). On the real orbit v_β is complex-valued, so δ(v_β)
is not an ordinary δ-function. None is needed:
- Γ_k is invariant under real gauge translations, and the gauge-invariant action vanishes on N_k^ℝ and pairs it
  with nothing.
- So the Gaussian over Γ_k is Vol(orbit) × det B × (physical Gaussian).
- det B, the holomorphic volume of the per-k basis, does not depend on β: lifts differ by N_k^ℂ-valued column
  operations (CC03.f).
- The FP determinant det L = 2(1−β)c(k)⁴ is the BRST-equivalent normalisation. It vanishes at β = 1.

**What depends on what.**
- *The transport.* The frame transport is a natural choice, not the only single-phase one: any continuous SO(3,ℂ)
  rotation of σ also keeps one phase (referee S8). Depending on it: the explicit spacelike-k end plane and the
  quoted distances.
- *The lift β and the real form of the orbit* (referee M2). Depending on them: every full-fibre statement, namely
  Re F = 0 at the end, F/i inertia, KO on the full fibre, τ_k and its commutant, and "the rotated direction is
  c_k". Not depending on them: the physical quotient (S, R_k|C, J_k), its KO, the Feynman condition, and the
  theorem of item (3).
- *Neither.* The lemma (no plane containing the real gauge orbit is a polarisation plane), the "not even modulo
  gauge" bound, the little-group obstruction and the gauge-sector theorems of §3.2–3.3.

**Calibration.** Per-k convergence by itself is cheap. For each k, any non-degenerate complex quadratic form has
convergent real planes. The content here is narrower:
- the rule-defined, gauge-compatible plane converges with one phase along the whole path;
- what its Lorentzian end is;
- what that does to the 18 Sep reading.

## 2. Verification suite

Tiers: **P** proved (exact or analytic; a sampled check cites its analytic argument), **V** verified numerically
within the stated tolerance.

| script | content | checks | tier |
|---|---|---|---|
| CC01 | identities: complex Theorem B(3); ADM on the frame contour (sympy); lift, cross terms, gauge independence; ghost symbol and β = 1; ρ(λ) on complex g; canonicity; continuity | 9/9 | P/V |
| CC02 | item (1), physical factor along the path; the 13 Oct scan (FP-reduced); like-for-like comparison with ST06.h (tetrad, real-orbit per-k plane, gauge block on its own contour); complex k; the λ window | 9/9 | P/V |
| CC03 | item (1), gauge sector: real-orbit Gaussian in averaged gauges (π/3); tetrad-real gauge parameters (π/2); β = 1 degeneracy; same Gaussian as the tetrad; FP reduction without δ | 7/7 | P/V |
| CC04 | item (2): limit; quotient end; not geometric; not observer (lemma, and the "modulo gauge" bound proved); Feynman phase; little-group obstruction; path dependence; KO; convention dependence of the full-fibre end (β, real form) | 14/14 | P/V |
| CC05 | item (3): Q1 control; the per-k Q4 datum; Q1's map; τ_k (conventions tagged); the completion theorem; quotient stabilisers | 6/6 | P/V |

**Suite totals: 45/45 checks pass.** Final runs: CC01 run 4, CC02 run 3, CC03 run 3, CC04 run 7, CC05 run 5, all on the final `cc_common.py`.

Earlier runs are kept in `checks/out/`. Each failure was a check-logic or numerical-conditioning error; none
changed a result.
- **CC01 run 1** had two:
  - (d) used the vector g⁻¹k as the β = 1 null direction. The ghost acts on covectors, so it is x = k, i.e.
    ξ = k^♯.
  - (g) used an absolute step threshold. It was replaced by refinement scaling.
- **CC03 run 1** had one: the singular-lift test relied on `np.linalg.solve` raising, which it does not for a
  numerically singular matrix. It was replaced by the singular-value ratio.
- **CC04 runs 1–4** had four:
  - the observer sampler produced non-timelike vectors;
  - the boost generator had the wrong sign;
  - the traceless basis came from a rank-deficient QR, and the angle grid missed π/2;
  - the path check lifted with β = ½ while scoring with β = 0.
- **CC05** had three errors across runs 1 and 4:
  - run 1: an arccos round-off tolerance;
  - run 1: unbounded rapidities in the observer search;
  - run 4: 4 of 1600 random completions came from ill-conditioned boosts (condition number ~1e10). The boost scale
    was capped.

The referee round added CC02.c1–c3, CC03.f, CC04.c3 (now proved), CC04.f (boost-plane case), CC04.h1–h2 and the
CC05.e theorem. CC05.e replaces a Nelder–Mead distance that bounded only one completion.

Angles are principal angles in ℝ²⁰, with unweighted upper-triangle coordinates. Only zero against nonzero is
metric-independent; so are the π/2 counts for conjugation-split planes.

## 3. Item (1): convergence along the path

### 3.1 The physical factor (CC01, CC02)
- **Real k (P).** S = ½√g c(k)·1 on the lifted C_k.
  - The phase is θ/2 + arg c(k) ∈ [−θ/2, θ/2]: the contour is central, like the tetrad contour (ST06.c3).
  - The margin is ½cos(θ/2)|k|²_E, uniform over the six modes.
  - CC02.a checks this on 120 θ × 60 momenta to 1.7e-11. This is a code check of the CC01 identities, not
    independent evidence.
- **Gauge independence (P).** The physical factor is the same matrix in every (α, β), β ≠ 1 (CC01.c3). The 4000-case
  scan of the 13 Oct gauges (CC02.b) re-verifies this.
- **Like for like with ST06.h (V, CC02.c)**, at θ = 2 on its 300 momenta. The columns are: the ultralocal tetrad and
  the per-k plane with the real orbit (both the full averaged-gauge Gaussian), the per-k plane with the gauge block
  on its own contour, and the FP-reduced physical factor.

  | gauge (α, β) | tetrad (full) | per-k, real orbit (full) | per-k, own gauge contour (full) | FP-reduced physical factor |
  |---|---|---|---|---|
  | (1, ½) | +0.270 | −0.990 | +0.2702 | +0.2702 |
  | (0.5, ½) | −0.048 | −1.980 | +0.2702 | +0.2702 |
  | (2, ½) | −0.024 | −0.495 | +0.2702 | +0.2702 |
  | (1, 0) | −0.459 | −0.990 | +0.2702 | +0.2702 |
  | (1, 1) | −1.177 | degenerate (§3.3) | – | – |

- **Complex k (P).** It converges iff Re(√g c(k)) > 0 (CC02.d1).
  - The criterion does not depend on the basis. For complex k the plane uses a complex-orthonormal basis of ker k,
    which is not canonical under O(3,ℂ).
  - Frame momenta k₀ = e^{iθ/2}κ₀ always converge.
  - At θ = π the condition is Im c(k) < 0, the Feynman sign (CC02.d2).
  - At complex null k (c = 0) the construction degenerates (ghost symbol zero, gauge plane G-isotropic).
- **The window (P).** The LMS rule (rotate the G_λ-negative part of the λ-slice, β = −λ), applied at θ = 0 and
  transported (CC02.e):
  - inside (−1, −1/4) it rotates exactly the k-transverse trace and converges at every θ;
  - outside it rotates nothing on the slice, and the conformal mode diverges at every θ.

  ρ(λ) is unchanged on complex g (CC01.e). It affects the LMS operator's spectrum, not the convergence of e^{−S}.

### 3.2 The gauge orbit (CC03)
- **The symbol (P).** On n = k⊙(gξ) with ξ real,

  S(n,n) = (√g/α)[c² ξgξ + c(1−2β)(3−2β)(k·ξ)²]

  (CC03.a). It is quartic in k: the square of the ghost symbol.
- **Theorem (P): π/3 for every averaged gauge.**
  - For ξ ∈ ker k only c²ξgξ survives.
  - Take k nearly temporal with ξ spatial, and k spatial with ξ temporal. Convergence needs [−ψ − 3θ/2,
    −ψ + 3θ/2] inside (−π/2, π/2), with ψ = arg α. So θ < π/3, for every α ∈ ℂ* and every β.
  - In Feynman gauge θ < π/3 is also sufficient: the threshold is 1.0472 (CC03.b1).
  - The scan diverges at π/3 + 0.02 for 73 phases of α and six values of β (CC03.b2).
  - π/3 is also the pencil's threshold (ST06.b1).
- **Tetrad-real gauge parameters (P for the obstruction, V for the threshold).** Take ξ = (e^{−iθ/2}ξ′₀, ξ⃗′) with
  ξ′ real.
  - Spatial ξ′ with k⃗·ξ⃗′ = 0 still sees only c(k)²|ξ′|². Its phase spreads over 2θ, so no α converges for θ ≥ π/2.
  - The best threshold over the phases of α is 1.547 (CC03.c).
  - This is the Weyl²-type obstruction of ST06.f, here on the gauge orbit.
- **The gauge block on its own per-k contour (V, CC02.c3).**
  - The two blocks decouple for complex gauge parameters too. So any real 4-plane T in N_k^ℂ with TᵀST = 1 (bilinear
    Cholesky) gives a convergent full plane in every averaged gauge.
  - What needs the orbit divided out is only "keep the real orbit real".

### 3.3 β = 1 (CC03.d)
- **The degeneracy (P).** S_{α,1}(k) annihilates k⊙k for every θ and α (complex rank 9). The ghost symbol at
  β = 1 kills x = k, the gradient diffeomorphisms (CC01.d).
- **Rank lemma (P).** Write S = Σ_{j≤9} ℓ_j². On any real 10-plane the real parts of the ℓ_j have a common kernel,
  on which Re S ≤ 0. So no real 10-plane converges, at any θ, θ = 0 included.
- **Measured.**
  - The tetrad contour at θ = 0 in gauge (1, 1) has worst eigenvalue −1.50.
  - The best of 300 random planes reaches −0.93.
  - The lift map is singular at β = 1 (smallest/largest singular value ≤ 8e-17).
- The 13 Oct entries for (1, 1) record this degeneracy; they say nothing about contours.

### 3.4 One integral, two contours (CC03.e)
- In Feynman gauge for θ < π/3 the full per-k plane converges, so it and the tetrad plane lie in the same
  contractible set of convergent planes for that k.
- Their Gaussians with respect to the holomorphic volume form agree up to orientation (ratio −1 in 120 cases).

## 4. Item (2): the Lorentzian end

### 4.1 The physical end (free of the gauge conventions)
- C_k(θ) → C_k(π) continuously (CC04.a1). On it R_k|C = 1 at every θ (CC04.g2).
- At θ = π (CC04.b):
  - timelike k: the real k-transverse traceless modes and the rotated trace;
  - spacelike k: also the two rotated shears s(û, e⊥), with û the timelike direction of ker k.

### 4.2 One Feynman phase (CC04.d)
- On the physical quotient S = (i/2)c(k)·1. The phase is +π/2 for spacelike k and −π/2 for timelike k, the same for
  all six modes.
- The geometric quotient's S/i has inertia (5,1) or (3,3). Under c → c − iε its wrong-phase modes diverge: 1 or 3.
  The per-k plane converges, also with k₀ rotated by +0.05 rad.
- This is the per-k analogue of the 13 Oct "F/i ≥ 0", with one more input. Per-k convergence at real k only gives
  Re(ic(k)R_k|C) ≥ 0 in the limit, which the real geometric quotient satisfies with equality. What excludes it is
  the Feynman condition (convergence for c − iε), which forces Re(R_k|C) > 0. Unlike the ultralocal endpoint
  theorem, the per-k statement uses the iε prescription.

### 4.3 Not the observer slice, even modulo gauge (CC04.c)
- **Lemma (P).** G_η is positive definite on every V₊ ⊕ iV₋ and indefinite on N_k^ℝ. So no observer plane contains
  the real gauge orbit (CC04.c2).
- **The bound (P).**
  - For real k, N_k^ℂ ∩ (V₊ ⊕ iV₋) = (N_k^ℝ ∩ V₊) ⊕ i(N_k^ℝ ∩ V₋).
  - Dimension 4 would make N_k^ℝ invariant under R_n. But R_n = θ_n ∘ T, with T the trace reversal, and
    T(k⊙x) = k⊙x − ⟨k,x⟩η, where η has rank 4. So R_n never preserves N_k^ℝ, and the dimension is at most 3.
  - Measured: 3 for k along or orthogonal to the observer, 0 for generic k. The identity R_n = θ_n ∘ T and the
    dimension split are checked for 7 observers (CC04.c3).
- So V₊ ⊕ iV₋ does not descend to a contour of the physical quotient. The per-k plane and V₊ ⊕ iV₋ are different
  kinds of object.

### 4.4 Observer dependence and the little-group obstruction (CC04.e–f)
- **Theorem (P).** For spacelike k, Sym²(ker k) = ℝγ ⊕ Sym²₀, and Sym²₀ is the absolutely irreducible spin-2
  representation of sl(2,ℝ).
  - The invariant real 6-planes are e^{ia}ℝγ ⊕ e^{ib}Sym²₀,ℝ.
  - On the second summand R_k is e^{2ib} × (an inertia (3,2) form), never positive.
  - So no SO(1,2)-invariant plane is Feynman-convergent. A 60 × 60 grid agrees, and the per-k plane is moved by a
    little-group boost (CC04.e).
- For timelike k the SO(3)-invariant plane with R_k|C real positive is unique and is the LMS plane.
- **The path's time direction** (CC04.f).
  - For spacelike k the end plane depends on n only through the spacelike 2-plane ker k ∩ n^⊥.
  - A boosted path ends on the same plane for every timelike k and for spacelike k in the boost plane (angle 3e-8).
    For generic spacelike k it ends on a different plane (angle ≥ 0.135 in the cases tested).
- **Reading.** At spacelike momenta a time direction is unavoidable. It is the one structure an observer still
  supplies.

### 4.5 The full fibre: conventions (CC04.a2, b, g2, h)
These statements hold for the conventions β = ½ and ξ^μ real:
- Re F = 0 at θ = π and F/i = G_η|Γ, with inertia (7,3) or (9,1). The gauge orbit carries (1,3) or (3,1).
- The principal angles to Sym²(ℝ⁴) are 0 (×9) and π/2 (×1) for timelike k, and 0 (×7) and π/2 (×3) for spacelike k.
- The rotated trace is c_k = η + 2kk/⟨k,k⟩, the de Donder lift.
- The Euclidean end is (10,0).

They are not properties of the contour as such:
- **The lift β** (CC04.h1). For β ∈ {0, ¼, ¾} the physical factor is unchanged, but:
  - |Re F|/|F| = 0.51–1.00 at θ = π;
  - τ_k is not G_η-self-adjoint;
  - at θ = 0 with β = ¾, Re F has eigenvalue −2.

  The reason: lift_β(γ) = η + a_β kk, with a_β = (4β − 1)/((1 − β)c).
- **The real form of the orbit** (CC04.h2). With tetrad-real gauge parameters the same plane ends with F/i of
  inertia (6,4) (timelike k) or (10,0) (spacelike k).
  - For spacelike k it is then a Krein polarisation plane.
  - It is not an observer one: η lies 0.43–0.51 off its V₋.

### 4.6 KO (CC04.g)
- The Clifford-module classes are checked explicitly: (10,0) 6, (6,4) 6, (9,1) 0, (7,3) 4, (6,0) 2, (5,1) 4,
  (3,3) 0.
- What they mean here (referee S6):
  - they are (q − p) mod 8 of a per-mode real form, which is signature arithmetic, not the KO dimension of a
    spectral triple;
  - the quotient's 2 belongs to a 6-dimensional form;
  - the full-fibre labels are convention-dependent (§4.5).
- On the full fibre in the interior there is no twisted real structure: the gauge block's phases θ/2 + arg c +
  {0, θ} do not match the physical θ/2 (CC04.g3). The physical part has one at every θ.

## 5. Item (3): the 18 Sep Euclideanisation result (CC05)

- **Control (P).** In Q4's conventions, the trace flip gives R_phys = R_{e₀}: eigenvalues ±1 (6/4), stabiliser
  dimension 21 (CC05.a).
- **The per-k Euclidean datum (P).**
  - Γ_k(0) = (c_k)^⊥ ⊕ iℝc_k, with c_k = δ + 2kk/|k|² and G_δ(c_k, c_k) < 0.
  - Against the ultralocal GHP plane the principal angles are 0 (×8), 0.60–0.67 and 0.41–0.48, inside span(kk, c_k).
  - δ = c_k − k⊙(k/|k|²): the trace is the gauge-invariant conformal mode minus the longitudinal gauge direction,
    as in the 15 Oct report's C7 (CC05.b).
- **Q1's map (V).** For 200 random Euclidean k, ‖R_k² − 1‖ ∈ [3.90, 13.24]. For k = e₀, Q4.2's φ′ ≠ 0 case, it is
  11.2 (CC05.c). Q4's rigidity predicts this.
- **KSW transport (conventions β = ½, ξ^μ real; P).** τ_k is G_η-self-adjoint, with G_η(τ_k·,·) of inertia (7,3)
  or (9,1), and commutant so(6,3) or so(6,1) ⊕ so(3) (CC05.d). By CC04.h this is convention-dependent.
- **The completion theorem (P, CC05.e).** It is stated and proved in §0, item (3). Checked as follows:
  - the identity η = c_k − (2/c)kk to 9e-15;
  - G_η(kk,kk) = c²/2 to 2e-16;
  - every one of 20 random observers' V₋ contains η;
  - 1600 random completions (random boosts of the gauge block, each a polarisation) keep ‖τ′η + η‖ ≥ 3.87,
    against the analytic bound 2√(2/‖G‖) = 2.
- **The quotient polarisation (P).** J_k is a polarisation of the 6-dimensional quotient. Its stabiliser, so(5) or
  so(3) ⊕ so(3), is the maximal compact subalgebra of so(R_k), automatic for any polarisation there (CC05.f).
  There is no so(6,4) object to compare with Pati–Salam.

**Verdict.** The headline is in §0, item (3). Q1's identity R_phys = R_n and Q4's rigidity theorem stand as
stated: they concern the trace flip and Q4's class (δ′, single flip). The physical reading, "the Euclideanisation
of the quadratic action is the observer polarisation, so the Cartan datum is forced by convergence", does not
survive gauge covariance:
- the gauge-covariant contour defines a polarisation only of the physical quotient, per momentum;
- no completion of it to the fibre is an observer polarisation.

The observer's residual role is the time direction needed at spacelike momenta.

## 6. Record items this updates (no edits made)

| # | record item | where | update |
|---|---|---|---|
| 1 | 13 Oct "Remains": momentum-dependent (non-local) contours | `../signature_transition_2026-10-13/NOTE.md` §4.1, §4.3 | Answered. The per-k contour's physical factor converges at every θ in every gauge with β ≠ 1. With the real orbit divided out (FP) it is the whole integral. In averaged gauges the gauge block needs its own per-k contour (§3). |
| 2 | Gauge caveat: tetrad convergence is Feynman-gauge only; no local contour found in some gauges | same, §0.3(a), §4.3; ST06.h1 | (1, 1) is degenerate: no contour converges there, so drop it. In averaged gauges the tetrad fails off Feynman gauge, and the real-orbit per-k plane fails in every gauge past π/3. The gauge-invariant physical factor converges in every FP-reduced gauge with β ≠ 1. Whether an ultralocal contour exists in the non-Feynman averaged gauges is still open. |
| 3 | "Every non-degenerate limit of a convergent Feynman-gauge family is (10,0): KO 6, as the geometric (6,4)" | same, §0.4, §3.4, §4.3 | Scope: ultralocal Feynman-gauge contours. For the gauge-covariant contour the full-fibre KO is set by the convention for the divided-out orbit: 4/0 with the real orbit, 6/6 with tetrad-real parameters. The convention-free quotient label (6,0) is not comparable (§4.6). |
| 4 | "The momentum-convergent contour (Feynman gauge) is the record's Q1 Euclideanisation, V₊ ⊕ iV₋" | same, §6 item 1 | Add: the gauge-covariant contour is a different, momentum-dependent plane and is not V₊ ⊕ iV₋, even modulo gauge (§4.3). |
| 5 | Q4.5: "the Cartan datum is forced, up to the choice of observer, by the convergence of the gravitational path integral at quadratic order" | `RESULTS_2026-09-18_euclideanisation_uniqueness.md` | Holds for Q4's class (δ′, single flip). Within that class, 13 Oct (ST05.g, ST06.d2–d4) already showed convergence does not select the end plane. With gauge-covariant contours no completion is an observer polarisation (§5). |
| 6 | Q1: R_phys = R_n | `RESULTS_2026-09-18_qg_tests.md` | Scope: the ultralocal GHP flip of the trace (de Donder factorisation). The trace is the gauge-invariant conformal mode minus the longitudinal gauge direction. |
| 7 | "Observer polarisation, which Euclideanises the fibre … read as a statement about the gravitational contour" | `START_HERE.md` l.539–541 | Needs "ultralocal (Q4-class) contour". Gauge-covariant contours give no fibre polarisation (§5). |
| 8 | prop:euclid, "a physical name"; intro l.41–45; App. A.10–A.11 | `paper_reading_A/sec2_fibre.tex`, `sec1_intro.tex`, `appA_numerics.tex` | Correct as stated, since the Euclideanisation is defined there as the trace flip. The "physical name" sentence needs the same scope. |
| 9 | Observer item ("the observer's Euclideanisation is a polarisation"); l.797; l.1168 | `restatement_paper/restatement.tex` l.617 | Same scope, if it is read as the physical Euclideanisation. Flagged only: another session edits this file. |
| 10 | C(c): "the contour that keeps every real gauge direction real is momentum-dependent; wave by wave it is LMS" | `gauge_metric_paper/extension_2026-10-15/REPORT.md` | Extended along the KSW path: the physical factor converges at every θ. Keeping the real orbit real needs the orbit divided out (averaged gauges fail past π/3). C7 (the pointwise GHP plane holds n−1 of n real gauge directions) is the θ = 0 form of §5's δ = c_k − k⊙(k/|k|²). |
| 11 | F: "the sign of 1 + nλ matters only through contour and phase prescriptions" | same | Confirmed along the whole path: the transported rule converges iff λ ∈ (−1, −1/4). |

## 7. Not done, and open items
- **Ultralocal contours in non-Feynman averaged gauges.** Whether any exists is still open. The 13 Oct referee's
  search found none at θ = 2; that is suggestive, not a proof.
- **Curved backgrounds.** The natural extension replaces k by eigenmodes of Δ_L (REPORT E2: the closure holds for
  the full operator on Einstein backgrounds). On S⁴ the conformal-Killing modes put a negative direction in the
  gauge block (REPORT E5), so the per-mode contour needs a separate rule at ℓ = 1. A linked session is testing the
  LMS window on de Sitter; its result bears on this.
- **Higher derivatives.** A per-k rotation can absorb any per-k phase. The 13 Oct single-field Weyl² obstruction
  (ST06.f) is therefore specific to local contours. Not checked here.
- **Beyond Gaussian order.** Nothing here concerns the interacting contour, Picard–Lefschetz thimbles, an
  operator-level real structure or the heat-kernel trace (ST06.g is unaffected).
- **An observer-free choice at spacelike k** is excluded (§4.4).

## 8. Files
- `checks/cc_common.py`: the per-k contour, lift and lift matrix, frame, gauge directions, bilinear Cholesky,
  time reflection, principal angles, SVD ranks, and the general even-dimensional KO routine (ST04's method).
- `checks/CC01_identities.py` … `checks/CC05_euclideanisation.py`.
- Logs: `checks/out/CCnn_runK_output.txt` (the highest K is final). Records: `checks/out/CCnn_*.json`.
- `working/referee_report.txt`: the referee round.

## 9. Referee round (15 Oct): dispositions

| item | finding | disposition |
|---|---|---|
| M1 | the per-k physical factor was compared with full averaged-gauge Gaussians | Accepted. CC02.c1–c3 add the like-for-like columns: real-orbit per-k plane −0.990/−1.980/−0.495/−0.990; own gauge contour +0.2702. Headline, §3 and record items 1–2 rewritten; "every FP-reduced gauge, β ≠ 1". |
| M2 | full-fibre end-plane claims rest on the lift β and the real form of the orbit | Accepted. CC04.h1–h2 show both dependences: tetrad-real gives (6,4)/(10,0), KO 6, and a non-observer polarisation plane for spacelike k. Items (2) and (3) recast on the physical quotient; full-fibre statements tagged; §1 lists the dependences; KO table rebuilt. |
| S1 | δ(v_β) ill-defined on the real orbit | Accepted. FP reduction restated as orbit-volume division; β-independent holomorphic Jacobian checked (CC03.f). |
| S2 | "needs the real orbit divided out" too strong | Accepted. The gauge block on its own per-k contour converges in every averaged gauge (CC02.c3). Only "keep the real orbit real" needs the division. |
| S3 | item-(3) verdict outran the evidence; partly in 13 Oct | Accepted. 13 Oct ST05.g/ST06.d2–d4 cited; record item 5 reworded to Q4's class; homology and framework dependence stated; "Feynman-gauge only along the path; at θ = 0 the pointwise GHP plane converges in an open set of gauges (REPORT C8)". |
| S4 | completions not unique; 0.43 rad bounded one choice | Accepted. Replaced by the analytic theorem (η = c_k − (2/c)kk, G(kk,kk) = c²/2 > 0), checked on 1600 random completions with a uniform bound (CC05.e). |
| S5 | "Pati–Salam is not its stabiliser" compares unlike objects | Accepted. Quotient stabilisers labelled automatic; the comparison is dropped. |
| S6 | KO labels are signature arithmetic | Accepted. Stated in §0 and §4.6. |
| S7 | two sampled statements stated as universal | Accepted. The path dependence is stated through ker k ∩ n^⊥, with the boost-plane case added (CC04.f); the "at most 3" bound is proved (CC04.c3). |
| S8 | the single-phase transport is not unique | Accepted. "A natural one"; the SO(3,ℂ) freedom is noted. |
| m1 | unpivoted QR ranks | `real_rank` now uses SVD. |
| m2 | principal-angle metric | Stated (§2). |
| m3 | ComplexWarning in CC05 | Fixed (`.real`). |
| m4 | CC04.g2 lacked an Im check | Added. |
| m5 | complex-k basis not canonical | Stated (§3.1). |
| m6 | "six physical directions" | 2 propagating + 4 constrained (§0). |
| m7 | CC02.a–b re-verify CC01 with the same code | Stated (§3.1). |
| m8 | little-group statement should cite the Schur argument as P | Done (§4.4). |
| m9 | c_k and the Euclidean (10,0) are β = ½ statements | Tagged (§4.5). |
