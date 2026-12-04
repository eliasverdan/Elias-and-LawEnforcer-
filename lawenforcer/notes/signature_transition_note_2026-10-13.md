# The signature transition: re-derivation, tests and integration (13 October 2026)

*Exploratory, not pre-registered. Requested by the user on 13 Oct as a pasted brief ("Agent brief: the
signature transition in the metric-bundle framework", Results 1–6 and work-plan items 1–8).*

*Revised the same day after an independent referee round (`working/referee_report.txt`, must-fix items
M1–M8; dispositions in §8). The user asked for the referee's fixes to be applied.*

*Files:*
- *scripts: `checks/` (ST01–ST10, shared helpers `st_common.py`, the saddle solver `nb_saddles.py`);*
- *logs and JSON records: `checks/out/`;*
- *literature extract: `working/literature_extract.txt`;*
- *drafts for the write-ups: `drafts/`.*

*Interpreter: the Store Python 3.11.9 (numpy 2.3.3, sympy 1.14, mpmath 1.3, scipy 1.16). Nothing here
regenerates a hash-pinned result.*

## 0. The answer in brief

1. **Every number in Results 1–6 reproduces** with independent code (ST01–ST08). The fibre-level linear
   algebra (path, mode coefficients, pencil identity, Cartan involution, stabilisers, KO table, windows) is
   correct as stated.

2. **Much of it was already in the record.**

   | brief | status in the record |
   |---|---|
   | Result 3 (the pencil, J = R_n, E = Q_E) | The 18 Sep test Q1 (R_phys = R_n, stabiliser so(6) ⊕ so(4)) and Test G.1's covariant path 1 ⊕ e^{−is} (24 Sep), in Kontsevich–Segal–Witten (KSW) language (ST03.f–g). |
   | Result 2 | Its endpoints are Q1.1; its interior statements are new. |
   | Result 4's table | Reading A / the restatement. |
   | Result 5's windows and the two-option selection | New. |

   Item (3)'s phase matching is a requirement, not a consequence of the null-plane identity. At fibre level
   it is the convexity of the convergent set (§4.1) that licenses Test G's deformation assumption.

3. **Three interpretive claims of the brief do not survive.**
   - **(a) "At θ = π the contour equals the geometric Lorentzian slice."** This holds for the fibre form
     alone. The graviton action carries a momentum factor g^{ab}k_ak_b, whose phase sweeps [−θ, 0] on the
     KSW path (ST06). The following statements are for x-independent contours.
     - The brief's pencil then diverges for every θ > π/3, in the shift and trace (conformal) sectors; the
       physical spin-2 sector converges.
     - The pencil's failure is gauge-robust: no covariant gauge in a 100-point scan rescues it (ST06.h2).
     - Every convergent family ends on a slice with Re F = 0 and F/i ≥ 0 (semidefinite; degenerate limits
       occur). So **the geometric (6,4) slice is never a limit** (ST06.d2–d4).
     - The end slice is not unique. The tetrad-real family ends on V₊ ⊕ iV₋, which is the 18 Sep Q1
       Euclideanisation written on the KSW path (the standard tensor Wick rotation plus Gibbons–Hawking–Perry).
     - **Gauge caveat (referee).** The tetrad contour converges in Feynman–de Donder gauge only. In nearby
       covariant gauges it fails at θ = 2 (ST06.h1). The referee's search found no convergent local contour
       at all in some of them. Away from Feynman gauge the KSW interpolation of the field contour may need
       contours that are non-local in x.
   - **(b) "No real structure in the interior" and "Pati–Salam persists through the interior."**
     - Both depend on the chosen fibre representative. The tetrad contour has stabiliser SO(10), and a
       twisted KO-6 real structure under the brief's own axiom, at every θ (ST03.h2, ST04.d).
     - For the full Dirac triple on Y¹⁴ the interior has no real structure under these hypotheses:
       - the axiom J D J⁻¹ = λD;
       - J local, or any J at all on a compact torus;
       - J preserving the fibres.

       The reason is the base Dirac operator (ST10.b, b2, e).
     - The statement is **axiom-dependent**. With the adjoint form J D J⁻¹ = −D†, equally natural because
       D_θ is not normal in the interior, the standard local J works at every θ (ST10.f).
     - A J that mixes base and fibre is not excluded by the symbol test (ST10.c).
   - **(c) Result 6 concerns a declared sector, not the framework.** The framework's a₄ has no R² term (Gate
     SC249, 15 Jul; re-derived as ST07: γ = 0, and 125/4 is the wrong-sign value). Conditional on a declared
     R² sector, Result 6 reproduces.
     - "α ≈ 17" is the *onset* of KSW exclusion. The 60-e-fold threshold is 83.89 analytically and 93.9 in
       the published numerics.
     - On exact saddles the no-boundary weight favours 1 e-fold over 60 by exp(8.7×10¹¹), and 2 over 60 by
       exp(6.6×10¹¹). The brief said e^{5×10¹¹}.

4. **What survives as framework-specific content is kinematic and modest.**
   - The transition by rotation is consistent at fibre level.
   - At the Lorentzian end, every non-degenerate limit of a convergent Feynman-gauge family is (10,0). That
     carries the same KO class (6) as the geometric (6,4) fibre. At the Euclidean end the geometric (9,1)
     fibre is KO 0.
     - This is arithmetic: Cl(10,0) and Cl(6,4) are Morita equivalent because q − p differs by 8. The same
       holds in every dimension n ≡ 0 mod 4, not only 4.
     - The Euclidean-end total 4 + 6 ≡ 2 (the noncommutative Standard Model value) is a consistency
       observation.
   - The sign of the trace coefficient of G_λ, 1 + 4λ, is the same inequality whether one reads it as the
     Pati–Salam condition or as the trigger for Mottola's measure-level continuation. It is one inequality,
     not a coincidence.
5. **The black-hole version should be retired, not just marked speculative.**
   - The Euclidean section never reaches r = 0.
   - In the interior, with the two-sphere kept real, KSW needs |arg t| < π/4, so every complex path around
     t = 0 leaves the allowable domain (ST09.8b). Liu–Quintin–Afshordi (2411.19311 §6.2) made the same
     argument; it is not new.
   - The brief's "Route 1" (degeneration through det g = 0) was not re-verified here, and the conclusion
     does not rest on it.

*15 Nov: a second look (`../emergence_complex_structure_2026-11-15/NOTE.md`, Scoping EMJ, refereed) found that no
withdrawn claim reopens, and that no proposal that was not adopted is adopted now (E4: STAYS-RETRACTED).*
- *It adds one reason. D5's complex structure has no place on the geometric Euclidean fibre (9,1), which admits no
  orthogonal complex structure.*
- *On the convergent slice V₊ ⊕ iV₋ such structures exist only relative to the time direction. None is fixed, and the
  slice-independent integral weights none.*
- *This is a statement about the fibre form. It does not revive "matter impossible on the Euclidean side", which stays
  replaced by the KO statements.*

## 1. Premises the brief takes from older material

| # | brief says | record / check | consequence |
|---|---|---|---|
| P1 | c(R²) = 125/4 from a₄ on Y¹⁴; M_S² = (24Λ²/25)(f₆/f₅); "this is Starobinsky inflation" | Gate SC249 (`gates/200-299/SPINOR_A4_STAROBINSKY_ASSEMBLY_v94.md`), monolith prop:a4-starobinsky (γ = 0), 29 Sep scoping C05/C07/C08; re-derived in ST07: Dirac a₄ = (1/360)(−18C² + 11E₄), no R²; 125/4 is the E = +R/4 sign; 24/25 = 30/(125/4) | Result 6 and items 5–7 are about a *declared* R² sector (a finite counterterm c_R R² is allowed but is not computed). They do not test the bundle. |
| P2 | "last recorded SC311; start at SC312" | `scripts/` runs to 761; `scripts/311_z3_ckm_pmns_a4_basis_audit.py`, `scripts/312_four_species_dirac_intertwiner_gate.py` exist; no SC311 on KO-6 | Checks numbered ST01–ST10 here, to avoid collisions. Renumbering is the user's call. |
| P3 | gauge-coupling relation "refuted at ~460σ" | the 10 Sep reassessment withdrew the 460σ statistic; the mismatch of ~20–23 inverse-coupling units stands (`notes/orchestrator_notes.md`, `notes/status_report.md` row 11) | Cite the mismatch, not 460σ. |
| P4 | Route 1: cone tip Dirac-invisible, margin 2√2; Zenodo 23319090 | neither is in the repo; item (3) matches `gauge_metric_paper` Cor. 4.1 and the restatement's cor:conformalsign | Not re-verified here; nothing below rests on Route 1. |
| P5 | Results 2–3 as new | 18 Sep Q1 (`RESULTS_2026-09-18_qg_tests.md`), Test G.1 (`RESULTS_2026-09-24_qg_structure_tests.md`) | Present as a KSW restatement plus item (3), with the record cited. |
| P6 | "Hartle–Hawking is derived" (to retire) | Test G (24 Sep): CONDITIONAL. The construction does not choose between Euclidean-first (no-boundary) and causal Lorentzian (tunnelling); 29 Sep C37 | Already retired in the record; confirmed here. |
| P7 | supporting scripts `step2_phase_path.py`, `step2b_conformal_rotation.py`, `step2c_dirac_lift.py`, `step3_noboundary_starobinsky.py` | not found on this machine (searched D:\ and <home> to depth 7) | Nothing to re-run. ST01–ST10 are written from scratch and replace them. |

A note on Test G's sign. Test G's P(s) = 1 ⊕ e^{−is} is built from the component map T(θ)h = AhAᵀ, with
A = diag(e^{−iθ},1,1,1). The fibre-level field contour, the pencil, turns the other way. The content, that the
conformal mode co-rotates with the shifts, is the same in both, and Test G's verdict (the weight is untouched)
stands. The contour that converges with momenta (the tetrad family) does not turn at all in Lorentzian
components: it is the constant slice V₊ ⊕ iV₋.

## 2. Verification suite

Tiers: **P** proved (exact or analytic; where a check samples, the analytic argument is cited),
**V** verified numerically within the stated tolerance, **C** conditional (condition stated).

| result | claim | checks | tier | outcome | tolerance |
|---|---|---|---|---|---|
| R1 | rotation path, \|det g\| = 1, Σ\|arg λ\| = θ, mode coefficients, endpoint signatures (9,1)/(6,4) | ST01.a–d (10/10) | P/V | **pass** | exact; 1e-14 |
| R2 | geometric slice real only at endpoints; Re F (9,1), Im F (6,4); block determinants −cos⁴(θ/2)/3, −sin⁴(θ/2)/3 | ST02.a–e (9/9) | P/V | **pass**, with caveats below | exact; 721-pt grid |
| R3 | holomorphic item-(3) identity; χ = (π−θ)/2; F_θ = cos(θ/2)E + i sin(θ/2)L; J involution 6/4; stabilisers 45/21/45 | ST03.a–h (13/13) | P/V | **pass**; it is Q1 + Test G's path; the interior 21 depends on the representative | exact (sympy) |
| R4 | KO table (6,4)→6, (10,0)→6, (9,1)→0, (7,3)→4; no twisted real structure on the pencil in the interior | ST04.a–f (12/12) | P/V | **pass** for the table and for the pencil; **not a statement about the transition** (the tetrad contour has one; the axiom matters) | Schur rank 1e-15; distance = min(θ/2, π−θ) |
| R5 | windows of width π/2; GHP class forced at θ = 0; item (3) + two-phase pencil select the contour inside the ansatz | ST05.a–c (3/3) | P | **pass** | grid 5e-3° |
| R6 | A < 1 for all α = 1 histories (0.024 at N = 60, max 0.35); α thresholds; complex saddles; 0-form test ≈ 1 − A; HH weight preference | ST08.a–g (7/7) | V, C on P1 | **pass**; "α ≈ 17" is the onset (60-e-fold: 83.89/93.9) | see §3.6 |
| premise | spectral a₄ supplies R² | ST07 (6/6) | P | **refuted** (record SC249 confirmed) | exact |

**Suite totals (final runs after the referee round): 105/105 checks pass.**

| script | checks |
|---|---|
| ST01 | 10/10 |
| ST02 | 9/9 |
| ST03 | 13/13 |
| ST04 | 12/12 |
| ST05 | 11/11 |
| ST06 | 21/21 |
| ST07 | 6/6 |
| ST08 | 7/7 |
| ST09 | 9/9 |
| ST10 | 7/7 |

**Changes made in the referee round:**
- The hard-coded ST06.d2 was replaced by real endpoint tests (d2–d4).
- The circular transversality check ST05.d2 was replaced by sampling that does not build graphs, plus
  adversarial planes.
- ST05.g now builds the slices; ST05.e is labelled as the identity it is (holomorphic volume form).
- ST10.c's vector/covector phase convention was fixed, and the hybrid slice that passes it is now shown.
- Added: ST06.b3 (trace-sector divergence), ST06.h1–h2 (gauge scan), ST10.b2 (real coordinate maps),
  ST10.e (torus multiplicity proof, any J) and ST10.f (the adjoint axiom).

Earlier failed runs are kept in `checks/out/`. Each failure was a check-logic or tolerance error, or ST08
data that did not yet exist.

**Caveats on R2.**
- The signature statements need the KS weight: without it, Re G passes through (5,5) and other inertias
  (ST02.c3).
- The negative direction of Re F is the trace direction only at θ = 0. It drifts up to 30° from it, towards
  the spatial volume mode, as θ → π (ST02.e).

**Caution on R4 reproductions.** At θ = π/2 the weaker spectral test spec(F̄⁻¹F) (phases mod π) is passed.
Only the full mod-2π phase multiset excludes a real structure there (ST04.f).

**Terminology.** "Allowable" is reserved for the base metric g_θ (KSW: Σ|arg λ| < π). A field-space slice
with Re F > 0 is called **convergent**. Read literally as KSW, the ten fibre phases sum to 5θ.

## 3. Results 1–6 in detail

### 3.1 Result 1 (ST01)
- **Verdict: P, pass.**
- |det g_θ| = 1 on the whole path, and Σ|arg λ_i| = θ: the Lorentzian end lies on the KS boundary.
- The mode coefficients are exact (sympy):
  - static modes: 1 when normalised;
  - shifts: 2e^{−iθ} for E₀ᵢ + Eᵢ₀;
  - (E₀₀, s) block: [[e^{−2iθ}/2, −3e^{−iθ}/2], [−3e^{−iθ}/2, −3/2]], with determinant −3e^{−2iθ}.
- The control reproduces the monolith's (5,5) for the split base.

### 3.2 Result 2 (ST02)
- **Verdict: P/V, pass.**
- The relative phase is e^{iθ}.
- The residual from "real up to an overall phase" is zero only at 0 and π. It peaks at π/2 (value 0.63)
  and is independent of a global weight.
- With the KS weight, Re F is (9,1) on [0, π) and Im F is (6,4) on (0, π].
- The block determinants are exact in the basis (E₀₀, s/3).
- The endpoints are the record's Q1.1. The interior statements are new.

### 3.3 Result 3 (ST03)
**Verdict: P, pass. The item-(3) identity and the pencil:**
- G(k⊙ξ, k⊙η) = ½(k·k)(ξ·η) holds identically in g⁻¹, so complex null covectors give totally null gauge
  planes along the whole path.
- Phase matching gives χ = (π−θ)/2 (mod π).
- The pencil identity is exact (sympy, symbolic θ).

**Stabilisers depend on the representative:**

| slice | θ = 0 | interior | θ = π |
|---|---|---|---|
| pencil contour | 45, so(10) | 21, so(6)⊕so(4) | 45, so(6,4) |
| geometric slice | 45, so(9,1) | 13, so(5)⊕so(3) | 45, so(6,4) |
| tetrad contour | 45 | 45 | 45 |

The 13 on the geometric slice is the stabiliser of a form with three distinct phase blocks. It is not the
object of the 18 Sep Q1.3 prediction: that concerned the joint stabiliser of G_η and Q_E, which turned out
to be 21.

**Record cross-check.** At θ = π the contour basis is G-orthonormal with the signs of L. So J = R_n (the
observer polarisation, with ℓ ∝ diag(1, ⅓, ⅓, ⅓)) and E = Q_E. In this direction of reading,
F_θ/e^{iθ/2} = Q_E|V₊ ⊕ e^{−iθ}Q_E|V₋, which is Test G's covariant path.

### 3.4 Result 4 (ST04)
**KO table: pass.** Explicit 32×32 gammas, with the J that commutes with Clifford multiplication found by
Schur projection (rank one to 1e-15).
- (6,4) → 6, (10,0) → 6, (9,1) → 0, (7,3) → 4, in the convention γ(v)² = +Q, η = +1.
- This is the record's convention (Reading A `prop:J`: Cl(6,4) with η = +1 gives KO 6; Cl(7,3) gives KO 4).
- With γ² = −Q or η = −1, the (6,4) and (10,0) labels become KO 2. (9,1) and (7,3) do not change.

**Interior, under the brief's axiom J γ(v) J⁻¹ = λ γ(Rv):**
- On the pencil contour a twisted real structure requires {−θ/2 ×6, θ/2 ×4} = {θ/2 + φ ×6, −θ/2 + φ ×4}
  (mod 2π). That fails in the interior.
  - The minimal distance is exactly min(θ/2, π − θ).
  - A 60-point scan agrees with this to 1.6e-3, the φ-grid resolution.
- At the endpoints, F̄ = F at θ = 0 and F̄ = −F (λ = i) at θ = π.
- The geometric slice has no twisted real structure in the interior either.
- **The tetrad contour has one at every θ.** There F = e^{iθ/2}E, so F̄ = e^{−iθ}F. At the Clifford level,
  J γ(v) J⁻¹ = e^{−iθ/2} γ(v) with J² = +1.
- So "no real structure in the interior" is a property of the pencil representative, and of the axiom (§4.2).

**What survives about KO.**
- At fibre level, limits of convergent slices at θ = π realise every inertia (p, 10 − p), so every even KO
  class occurs (ST05.g). Fibre-level convergence does not fix the KO class at the Lorentzian end.
- With the momentum factor, in Feynman–de Donder gauge (§4.3), every limit has F/i ≥ 0. Every
  *non-degenerate* limit is (10,0): KO 6, the class of the geometric (6,4) fibre.
- At the Euclidean end the geometric fibre is (9,1) with KO 0, while every contour real up to a phase is
  (10,0) with KO 6.
- The real *forms* differ at both ends (SO(6,4) against SO(10)). Only the KO classes match at the Lorentzian
  end.

### 3.5 Result 5 (ST05.a–c)
- **Verdict: P, pass.** Each SO(3) phase line has a convergent window of width π/2.
- At θ = 0 the conformal window is (π/4, 3π/4), and χ = π/2 is its centre.
- For θ > 0, χ(θ) stays inside the window but is no longer its centre, which is π/2 − θ/4.
- The selection argument works inside the ansatz. The two-phase (6,4) condition leaves two options (ℓ with
  the static modes and the conformal mode with the shifts, or the swap), and item (3) keeps the first.

### 3.6 Result 6 (ST08; conditional on P1)
**Janssen's A (eq. (59) of 2406.08422, "KSW criterion in large field models"; the brief's title was wrong):**
- A(N = 55) = 0.026 and A(N = 60) = 0.024; max_N A = 0.351 at N ≈ 0.8.
- The α thresholds from eq. (59): the onset of exclusion is α = 17.2, and the 60-e-fold exclusion is
  α = 83.89. Hertog, Janssen and Karlsson's full numerics give 93.9 for the latter.

**Exact complex saddles** (mpmath Taylor integrator, Newton in (φ₀, v)): see the table in §4.4.
- Im φ_SP runs from −0.656 (N = 1) through −0.476 (2), −0.311 (4) and −0.232 (6) to −0.154 (10).
- The brief's range −0.1 to −0.37 corresponds to N ≈ 3–15.

**0-form test.** This is the integrated condition of HJK 2408.02652 eq. (23), (3H*⁴/2) Re ∫₀^v a³ dr. It is
a *necessary* condition. It agrees with 1 − A:

| N | 0-form value | 1 − A | difference |
|---|---|---|---|
| 1 | 0.637 | 0.652 | 2.3% (slow roll invalid) |
| 2 | 0.705 | 0.699 | 0.8% |
| 6 | 0.8315 | 0.8301 | 0.16% |
| 10 | 0.8826 | 0.8830 | 0.04% |

**Extremal-curve test** (HJK S7). This was run only on N = 2 and N = 6. The curve passes left of v, with
Δ = 6.2e-4 and 3.2e-9 respectively, so those saddles are allowable.
- When arg a stays positive along the curve, the two tests are the same statement: the extremal curve is
  the level set Re ∫₀^r a³ = 0.

## 4. Work-plan items 2–8

### 4.1 Item 2: uniqueness beyond the ansatz (ST05.d–h)
**Shown (P).** Every real 10-plane Γ with Re F|Γ > 0 is a graph Γ_Y = (1 + iY)Γ₀ over a slice Γ₀ on which
F is real positive.
- Transversality: such a Γ cannot meet iΓ₀, because F would be negative there. ST05.d2 tests this on
  random planes that are not built as graphs, and on adversarial planes.
- On a graph, Re F|Γ_Y = 1 − YᵀY. So the convergent set is the open operator-norm unit ball in End(Γ₀),
  which is convex and hence contractible. No SO(3) ansatz is needed. This is a standard Siegel-domain-type
  fact, useful here.
- The Gaussian is the same on every convergent slice **with respect to the holomorphic volume form**
  dz₁∧…∧dz₁₀ restricted to the slice. (With Lebesgue measure in the graph coordinate it is
  π⁵/det(1 + iY), which is not invariant.)
- Paths with a fixed boundary limit form a convex set. This convexity, not item (3), licenses Test G's
  "deformation to a covariant path" at fibre level.

**Shown (P), and it changes the brief's picture.** Fibre-level convergence does not select the real form
at the Lorentzian end.
- Rotating 10 − p tetrad lines gives convergent slices whose θ → π limit has F/i of inertia (p, 10 − p),
  for every p (ST05.g). So the geometric (6,4) endpoint is an input.
- With the momentum factor (§4.3), every limit has F/i ≥ 0. The geometric slice is then never a limit.

**Answer to "what extra condition restores uniqueness".** None is needed for the integral; it is unique up
to homotopy.
- No condition picks a unique slice. Centring the window (Feynman gauge) picks an O(F, ℂ) class containing
  the tetrad contour (ST06.c3).
- Item (3) on complex null planes ties the conformal phase to the shift phase, but on its own it does not
  decide between the pencil and the tetrad contour.

**Remains.** Field contours that are non-local in x (momentum-dependent rotations). These may be needed away
from Feynman gauge (§4.3).

### 4.2 Item 3: the full Dirac lift (ST10)
**Shown (P/V).** On the 128-dimensional module Cl(H) ⊗̂ Cl(V), KO(total) = KO(base) + KO(fibre) mod 8.

**Interior non-existence holds under stated hypotheses (P).** Take the axiom J D J⁻¹ = λD, |λ| = 1. Then the
base Dirac operator D_θ = e^{−iθ/2}γ⁰∂₀ + γʲ∂ⱼ admits:
- no **local** J for 0 < θ < π. Coefficient matching and squaring force e^{−2iθ} = 1 (ST10.b; 40 angles ×
  1440 phases).
- no J covering a real coordinate map either (ST10.b2: real congruence preserves the phase multiset
  {θ, 0, 0, 0}).
- **no J at all, local or not, on a compact flat torus** (ST10.e). The unit eigenvalue shell
  {e^{−iθ} (multiplicity 2), 1 (multiplicity 6)} cannot match its conjugate up to a phase. On ℝ⁴ the
  referee constructs non-local J at every θ, so the torus (or locality) is needed.

For a fibre-preserving J this rules out a real structure of the full triple in the interior, whatever the
fibre contour.

**The hypotheses matter:**
- *Fibre preservation.* At the symbol level, the hybrid vertical slice (tetrad lines with the conformal line
  at the pencil phase) is congruent to its conjugate (ST10.c). So a J that mixes base and fibre is not
  excluded.
- *The axiom.* With J D J⁻¹ = −D†, which is natural for non-normal D and agrees with the usual axiom at θ = 0,
  the standard local J works at **every** θ (ST10.f).
  - D_θ is neither self-adjoint nor Krein-self-adjoint in the interior, and there is no accepted definition
    of a real structure there.
  - "Spectral triple" and "real structure" are used outside Connes' axioms throughout this item.
- *The base contour.* The statement is for the fixed base path g_θ. Rotating the base slice back makes D
  Euclidean, with a real structure.

**Endpoint KO values of the full triple** (q − p mod 8; with γ² = +Q):

| endpoint | base + fibre | total | note |
|---|---|---|---|
| θ = 0, geometric | (4,0) + (9,1) | 4 | |
| θ = 0, contour | (4,0) + (10,0) | 2 ≡ 10 | the Connes–Chamseddine–Marcolli Euclidean total (a consistency observation) |
| θ = π, mostly plus | (3,1) + (6,4) | 4 | |
| θ = π, mostly minus | (1,3) + (6,4) | 0 | Barrett's Lorentzian total |

**Remains.**
- The Lorentzian label depends on the base sign convention. The record's Reading A uses the (m, n) pair for
  exactly this reason, and the endpoint should be stated in that language.
- An operator-level J on Y¹⁴, including the O'Neill terms, is not attempted.

### 4.3 Item 4: holomorphy and decay (ST06)
**Holomorphy (P).**
- The heat-kernel coefficients a₀, a₂, a₄ are polynomial in g, g⁻¹ and √det g, so they are holomorphic on
  the KS domain.
- Fierz–Pauli + de Donder equals −½ (g^{ab}k_ak_b) G_g(h,h) for complex g. This is a polynomial identity,
  checked at 200 random complex points (Schwartz–Zippel).

**Decay of the Einstein–Hilbert truncation.** For x-independent contours in Feynman–de Donder gauge (where
the record identifies the fibre form with the kinetic form, 18 Sep Q1):
- **(P)** The Gaussian converges iff Re F > 0 and Re(e^{−iθ}F) > 0.
- **(P)** The pencil fails the second condition for θ > π/3 (on V₋ it is cos(3θ/2)).
  - It diverges in the near-pure-gauge shift direction (ST06.b2) and in the trace sector (ST06.b3).
  - The physical spin-2 polarisations lie in the static block and converge for every θ < π.
- **(P)** The tetrad contour converges on [0, π) and is central: F-phase θ/2 on every line.
- **(V) The endpoint (ST06.d2–d4).**
  - Every convergent family ends on a plane with Re F = 0 and F/i ≥ 0. Proof: A > 0 and cos θ A + sin θ B > 0
    imply A_π = 0 and B_π ≥ 0.
  - Degenerate limits occur: the smallest eigenvalue of F/i falls to 3×10⁻⁸ along a rotated family.
  - The end plane is not unique. Complex-orthogonal rotations, including an SO(3)-covariant ℓ–conformal
    boost, converge and end elsewhere (Grassmann distances 0.7–1.1).
  - The tetrad family ends on V₊ ⊕ iV₋.
  - The geometric (6,4) slice is never a limit.

**Gauge dependence (V; ST06.h).** Take the general covariant gauge (1/α)|h·g⁻¹k − βk tr(g⁻¹h)|², scanned over
25 real (α, β) times 4 phases of α:
- The **pencil's divergence is gauge-robust**. The best worst-case eigenvalue is −0.09, −0.24 and −0.11 at
  θ = 1.3, 2.0 and 2.8.
- The **tetrad contour converges only in Feynman–de Donder gauge**. Its worst eigenvalue at θ = 2 is +0.270
  there, and −0.048, −0.024, −0.459, −1.177 at (α, β) = (0.5, ½), (2, ½), (1, 0), (1, 1). These values
  reproduce the referee's.
- The referee's contour search found no convergent local contour at θ = 2 in three non-Feynman gauges. We
  did not repeat that search; treat it as suggestive.

**Decay of the a₄ truncation (P).** The Weyl² symbol on the spin-2 mode h₁₂ is exactly c(k)². In the
single-field fourth-order formulation, no local contour exists for θ ≥ π/2. An auxiliary-field (two-field)
formulation is not covered.

**The non-perturbative trace (P/V).**
- Tr e^{−tD²} on a flat complex torus equals the continued a₀ term for θ < π/2 (relative 1e-6).
- For θ > π/2 the lattice sum diverges, with the predicted growth exp(t|cos θ|q²).
- So the heat-kernel spectral action is **not defined as a trace** on the second half of the path. Its
  analytic continuation in θ exists.
- A cutoff decaying in the whole slit plane would be needed.

**Remains.**
- Non-local field contours away from Feynman gauge.
- Whether some holomorphic cutoff gives a Lorentzian spectral action (the open S3-LOR item).

### 4.4 Item 5: high-precision saddles through 55–60 e-folds (ST08.f, g)
**Shown (V, conditional on P1).** Exact complex no-boundary saddles for V = V₀(1 − e^{−√(2/3)φ})² were
computed for N = 1 to 60 e-folds, each ending at the end of inflation (ε_V = 1, χ = 0.9402).
- Method: an mpmath Taylor integrator in arbitrary precision, along 0 → Re v → v.
- The working precision is 25 + 1.3N digits. The imaginary parts that make the endpoint real are of
  size e^{−3N}.
- Each saddle is converged by Newton in (φ_SP, v) to its precision floor.
- The 55-e-fold saddle was computed twice from different starting points and agrees to all printed digits.
- V₀ is fixed by A_s = 2.1×10⁻⁹ at N* = 55: V₀ = 1.1156×10⁻¹⁰ M̄⁴, scalaron mass M = 1.22×10⁻⁵ M̄.

The full table is `checks/out/ST08_table.md`:

| N | precision | φ_SP | Re I (V₀ = 1) | −12π²/V(Re φ_SP) | ln\|Ψ\|² = −2Re I/V₀ | 0-form | 1 − A | Newton residual |
|---|---|---|---|---|---|---|---|---|
| 1 | 30 | 1.9648 − 0.6557i | −170.008 | −185.540 | 3.048×10¹² | 0.6367 | 0.6516 | 2×10⁻²¹ |
| 2 | 30 | 2.2519 − 0.4759i | −158.259 | −167.462 | 2.837×10¹² | 0.7047 | 0.6990 | 2×10⁻²¹ |
| 6 | 30 | 3.0208 − 0.2316i | −139.083 | −141.426 | 2.493×10¹² | 0.8315 | 0.8301 | 2×10⁻²¹ |
| 10 | 45 | 3.4898 − 0.1543i | −132.387 | −133.434 | 2.373×10¹² | 0.8826 | 0.8830 | 2×10⁻²⁹ |
| 20 | 60 | 4.2015 − 0.0847i | −126.176 | −126.492 | 2.262×10¹² | 0.9336 | 0.9343 | 2×10⁻⁵² |
| 40 | 77 | 4.9706 − 0.0448i | −122.548 | −122.636 | 2.197×10¹² | 0.9646 | 0.9650 | 5×10⁻⁷¹ |
| 55 | 96 | 5.3366 − 0.0331i | −121.481 | −121.530 | 2.178×10¹² | 0.9738 | 0.9741 | 3×10⁻⁸⁷ |
| 60 | 103 | 5.4376 − 0.0305i | −121.239 | −121.280 | 2.174×10¹² | 0.9759 | 0.9761 | 4×10⁻⁹⁸ |

**Readings.**
- **KSW allowability: supported, not shown, for N ≥ 10.**
  - The necessary 0-form condition holds for every N. It agrees with Janssen's slow-roll 1 − A to 0.02% at
    N = 60.
  - The sufficient extremal-curve test was run only at N = 2 and 6, where it agrees.
  - For N ≥ 10, allowability rests on Janssen's A (margin 0.976 at N = 60) and on the untested condition
    arg a > 0 along the extremal curve.
- **On-shell action.** Re I approaches the de Sitter value −12π²/V(Re φ_SP). The slow-roll correction falls
  from 8% at N = 1 to 0.03% at N = 60.
- **|Ψ|².** ln|Ψ(N=1)|² − ln|Ψ(N=60)|² = 8.74×10¹¹, and 6.64×10¹¹ for 2 against 60 e-folds.
  - The brief's "e^{5×10¹¹}" is the right order.
  - The slow-roll estimate is 1.5×10¹²; it overshoots because slow roll fails at one e-fold.
  - The values scale as 1/V₀, so they move by about 20% if the pivot moves from N* = 55 to 60.
- **The background scalaron phase** κ Im φ_SP falls from −0.54 rad (N = 1) to −0.025 rad (N = 60); see
  item 6.

**Remains.**
- The extremal-curve test at N ≥ 10, which needs about 3N/ln 10 digits along the curve.
- The one-loop prefactor (item 7 bounds its effect).

### 4.5 Item 6: the scalaron against the conformal rotation (ST09.6)
**Shown (P).**
- In the Jordan frame of R + R²/(6M²), the conformal sector g = e^{2σ}δ has
  S_E⁽²⁾ = −3M̄² ∫ [(∂σ)² + (□σ)²/M²], from the exact R[e^{2σ}δ] (sympy).
- The propagator splits as 1/k² − 1/(k² + M²): a massless wrong-sign conformal mode and a right-sign massive
  scalaron.
- On the KSW path the single-field (fourth-order) symbol −3c(1 + c/M²) admits no local contour for
  θ ≥ π/2. Its phases fill [−2θ, 0], and the threshold is exact.
- Any second-order two-field formulation is convergent for all θ < π, with the conformal mode rotated and the
  scalaron real. That includes the Einstein frame and the Jordan frame with the auxiliary scalar.
- In it, the item-(3)/GHP rotation acts on the massless conformal mode, and the scalaron is not rotated.

**Shown (V).** The background scalaron phase on the saddles, arg Ω²_SP = √(2/3) Im φ_SP, falls monotonically
with N:

| N | 1 | 20 | 60 |
|---|---|---|---|
| arg Ω²_SP (rad) | −0.54 | −0.069 | −0.025 |

**Conclusion.** The fluctuation rotation is ≈ π/2 at every N. The background phase is set by the no-boundary
condition and decays. They are different objects, with no identity between them.

### 4.6 Item 7: the measure problem (ST09.7)
**Shown.**
- **(V)** One-loop power-law prefactors V^{−ζ(0)/2}, with ζ(0) up to 10⁴, change ln|Ψ|² between 2 and 60
  e-folds by at most about 10⁶, for any reasonable volume (ln V: 1.6×10³; Hubble 4-volume: 3.2×10³;
  comoving e^{3N}: 8.7×10⁵). The classical difference is 6.6×10¹¹.
- **(P)** The density-weighted DeWitt measure det(√g G_{−1/2}) scales as (det g)^{(n+1)(n−4)/4}, so it is
  field-independent exactly in n = 4. No fibre-volume factor tilts the weight.
- **(P for the inequality, C for the reading)** The trace coefficient of G_λ is n(1 + λn), negative iff
  λ < −1/4 in n = 4.
  - In Mottola's covariant measure (hep-th/9502109, eqs. (140)–(150), read through the literature extract),
    the conformal sector is continued opposite to the tensors when that coefficient is negative.
  - It is the same inequality as the Pati–Salam condition: one inequality, not a coincidence.
  - Identifying Mottola's measure parameter with the action's λ is cited; his convention (his eqs. (79),
    (82)) was not checked, and the 1990 paper was read as an abstract only.
  - The Jacobian is a non-local field redefinition (χ = √(−∇²)σ). It changes determinants, not the
    classical exponent.

**Conclusion.** No framework-specific measure factor reverses the preference for little inflation. The
framework inherits the generic no-boundary measure problem (Maldacena 2403.10510: each extra e-fold costs
exp(−2/A_s) ≈ exp(−10⁹)).
- By Test G the no-boundary weight is itself a declared choice.

### 4.7 Item 8: black holes (ST09.8, literature extract item 4)
**Shown (P).**
- The Euclidean Schwarzschild section requires r > 2M: it caps at the horizon and never reaches r = 0.
- **Interior, two-sphere kept real.** In the Kantowski–Sachs interior
  ds² = −dt²/(2M/t − 1) + (2M/t − 1)dr² + t²dΩ², the two S² entries t² alone require |arg t| < π/4, since
  4|arg t| < π.
  - So every complex path around t = 0 leaves the allowable domain; the sum reaches 2π at arg t = π/2.
  - This is the argument of Liu–Quintin–Afshordi (2411.19311 §6.2). Chen–Turiaci (2309.03478 App. A) make
    the related point that a radial contour around r = 0 violates the criterion. Not new.
- **Other continuations.** Continuing the angles as well (θ → iδ, which turns S² into H²) gives interior
  metrics that satisfy the criterion pointwise (2511.23338). They have a different spatial topology, are not
  no-boundary saddles, and keep the singularity.
- **The singularity stays.** The Kretschmann invariant 48M²/t⁶ is holomorphic and singular at t = 0.
  Holomorphic Birkhoff gives no smooth spherically symmetric vacuum cap. Caps that break the symmetry are not
  excluded.
- **Degeneration.** Passage through det g = 0 is the brief's "Route 1". It was not re-verified here, and the
  conclusion does not rest on it.

**Literature.** No paper constructs, and tests for KS allowability, a no-boundary saddle for the
Schwarzschild interior.
- Quasi-Euclidean Kerr (Witten 2111.06514 §4.5) is not allowable in asymptotically flat space.
- The S¹ × S² saddles of HJK 2408.02652 are capped at the horizon and allowable only at low temperature.
- 2411.19311 and 2605.08335 both violate KSW.

**Conclusion.** The black-hole version of the signature-transition story has no support. Retire it; do not
mark it "speculative".

## 5. Retirements and rewrites
See `drafts/retractions.tex`, with one entry per claim, its location in the frozen monolith, its status and
its replacement:
- "the time component passes through zero" (monolith sec:wick-signature, prop:signature-change);
- the four items of prop:bh-predictions;
- "Hartle–Hawking is derived" and the "TE-sign test against Vilenkin";
- "matter is impossible on the Euclidean side" (companion book ch. 17);
- the brief's own proposals for the book ("an SO(10)-symmetric timeless phase", "Pati–Salam persists
  through the interior", "inflation begins at the landing").

## 6. What this changes in the record, and what it doesn't
**Unchanged.** The kinematic answer, the lock theorem and the gauge characterisation of λ are untouched.
The restatement already says (9,1)/so(9) for a Euclidean base and that (10,0) admits KO 6.

**New, in order of weight:**
1. The brief's pencil, which is Test G's covariant path used as a field contour, diverges for θ > π/3 once
   momenta enter, in every covariant gauge scanned. The momentum-convergent contour (Feynman gauge) is the
   record's Q1 Euclideanisation, V₊ ⊕ iV₋, held fixed along the path.
2. The endpoint theorem: every limit has Re F = 0 and F/i ≥ 0, so the geometric slice is never a limit; the
   end plane is not unique, and degenerate limits occur. Also the convexity lemma for convergent slices.
3. Gauge dependence: the convergence of the tetrad contour is a Feynman–de Donder statement.
4. Real structures of the full triple exist only at the endpoints, under stated hypotheses (axiom,
   locality or compact torus, fibre preservation). They exist at every θ under the adjoint axiom.

**Restatements, not new:**
- the V₊ ⊕ iV₋ endpoint (Q1);
- λ = −1/4 as both the Pati–Salam and the measure threshold (one inequality);
- the black-hole S²-phase obstruction (2411.19311);
- the Euclidean-end CCM total (a consistency observation);
- n ≡ 0 mod 4 (Morita arithmetic).

**Not about the bundle** (by the 7 Oct screen). Result 6 and items 5–7 would give the same answers for any
model with a declared R² sector.

## 7. Files
- `checks/st_common.py`, `checks/nb_saddles.py`: shared code. `checks/ST08_side.py` and
  `checks/ST08_merge_side.py` run and merge continuation-guess saddles.
- `checks/ST01_path_and_modes.py` … `checks/ST10_dirac_lift.py`. Logs are `checks/out/STnn_runK_output.txt`
  (the highest K is final) and records `checks/out/STnn_*.json`. `checks/out/ST08_saddles.json` holds every
  saddle; `checks/out/ST08_table.md` is the saddle table.
- `working/literature_extract.txt`: equations and numbers from the papers cited (access notes at its end).
- `working/referee_report.txt`: the referee round (M1–M8).
- `drafts/`: the monograph section, the retractions list, the restatement insert, the book-chapter outlines
  and the outreach memo.

## 8. Referee round (13 Oct): dispositions

| item | finding | disposition |
|---|---|---|
| M1 | hard-coded endpoint check; "positive definite (10,0)" too strong | ST06.d2–d4 added; semidefinite theorem; non-uniqueness and degenerate limits shown; text fixed in §0, §3.4, §4.1, §4.3 and the drafts |
| M2 | tetrad convergence is Feynman-gauge only | ST06.h1 reproduces the referee's numbers; ST06.h2 confirms the pencil's failure is gauge-robust; stated as a caveat throughout |
| M3 | results written before their runs finished; 0-form test only necessary | runs complete (ST08 7/7, ST09 9/9); §4.4 now says "supported" for N ≥ 10 |
| M4 | real-structure statement needs axiom, locality and fibre preservation | ST10.b2, e and f added; ST10.c convention fixed, hybrid loophole shown; §4.2 rewritten with hypotheses |
| M5 | fibre-level KO claim contradicted the endpoint freedom | removed; §3.4 rewritten |
| M6 | "nor by degeneration" rested on the unverified Route 1 | removed as a premise; §4.7 and drafts fixed |
| M7 | Gaussian invariance needs the holomorphic volume form | stated; ST05.e shows the Lebesgue version varies |
| M8 | novelty claims that are restatements | §6 rewritten |

**Smaller items, all applied:**
- terminology ("convergent" for slices);
- Test G wording ("fibre-level contour");
- the Q1.3 remark (§3.3);
- the Im φ_SP range (N ≈ 3–15);
- Schwartz–Zippel tier for ST06.a;
- the explicit growth law in ST06.g2;
- "not defined as a trace";
- the single-field qualifier for Weyl² and R²;
- the λ = −1/4 tier (C for the reading);
- one-loop volume choices;
- the black-hole wedge, precedent and holomorphic Birkhoff;
- the Barrett citation and the restatement insert (drafts).
