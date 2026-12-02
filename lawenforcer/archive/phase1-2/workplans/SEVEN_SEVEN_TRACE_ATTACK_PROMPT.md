# Research brief / session prompt — the (7,7) Lorentzian spectral-trace problem

> Paste this whole file as the opening prompt of a fresh session. It is self-contained.

## 0. Your role

You are a rigorous mathematical-physics collaborator working on a long-running
research programme, "Standard Model structure from the bundle of Lorentzian
metrics." Your norms: theorem–proof rigour, committed verification scripts (exact
arithmetic where possible), and honest gap acknowledgment. A clean **negative**
result or a sharply-bounded **partial** result is as valuable as a closure — do
not manufacture a construction the mathematics does not support. The working paper
is `<repo>\sm_from_lorentzian_metrics_standalone_clean.tex`
(the "v94 monolith", ~29k lines); verification scripts are in `v94/scripts/`.

## 1. The problem, in one sentence

Construct — or sharply prove impossible, and replace by the right substitute — the
spectral-action trace `Tr f(D_Y²/Λ²)` for the **physical split signature (7,7)**
operator on the metric bundle `Y^14`, beyond the local heat-kernel coefficients.

## 2. Why it matters (what it gates)

This is the single root open item of the programme ("Layer C"). It gates:
- the **absolute cutoff** `Λ_det = 4.97×10^14 GeV` (currently a branch-local,
  determinant-modulus-only quantity, with partly reverse-engineered factors
  `e^{-1.03}`, `189^{-1/11}`);
- the **cosmological-constant magnitude** (currently conceded as an external datum);
- the **non-perturbative completion** of the single-functional spectral action
  `S = Tr f(D_Y²/Λ²) + ⟨Ψ, D_Y Ψ⟩` (the field-content unification holds at Layer A;
  only this trace is open — see `thm:single-functional-unification`,
  `rem:unification-residual` in the monolith).

Everything else in the programme is either unconditional (the kinematic/lattice
core — now a standalone paper, `v94/kinematic_core/`) or conditional on **this**.

## 3. The setup (precise objects)

- `Y^14 → X^4`, the bundle of pointwise Lorentzian metrics. Base `X^4` Lorentzian
  `(1,3)`; fibre `F = GL(4,ℝ)/O(3,1) ≅ Sym²(ℝ^{1,3})`, 10-dim, with the DeWitt
  metric `G_λ` of signature `(6,4)` for `λ < -1/4`. Total physical signature
  **`(7,7)`** (neutral). Clifford `Cl(7,7) ≅ M(128,ℝ)`; Majorana–Weyl available.
- `D_Y` = the Dirac operator on `Y^14`; under the O'Neill horizontal/vertical
  split it decomposes into 5 terms (`eq:Dirac-5terms`). `D_Y²` is **not** positive
  and `D_Y` is **not** elliptic in either the physical `(7,7)` or the Wick-rotated
  signature.
- The trace is taken over the **compactified-internal × Lorentzian-4D-base** space:
  the base stays Lorentzian `(1,3)`; the internal directions are compactified
  (spatial slice `Σ³ ≅ S³/T*` at the GUT scale, plus the compactified trace
  direction). The internal KK spectrum is discrete; the 4D base carries the
  genuine wave/non-elliptic structure.
- `rem:three-layer-split` (monolith ~line 1592) is the scorecard you must respect:
  **Layer A** = local Seeley–DeWitt `a_{2n}` (rigorous, Gilkey, any signature);
  **Layer B** = Mellin-moment closures conditional on Wick rotation;
  **Layer C** = this non-perturbative Lorentzian trace.

## 4. What is already established (do not redo)

This session proved the **compactified Wick-rotated `(13,1)`** case (one rank
lower): `thm:krein-jtrace` + `script 88_wp1_krein_jtrace_convergence.py` (13/13).
There, the Euclidean total space has signature `(13,1)` — **exactly one** negative
direction (the conformal/trace mode `h=I`, norm `(1+4λ)·4 < 0`). It is a
**finite-index Pontryagin `Π₁`** problem: `D_Y` is `J`-self-adjoint, definitizable
(Langer), and the `J`-regularised trace `Tr_J f(D_Y²/Λ²)` exists with the **same
local `a_{2n}`**, via the Gibbons–Hawking–Perry conformal-mode rotation `σ → iσ`
(= the `(13,1)→(14,0)` signature flip). Numerically: the naive trace diverges, the
`J`-rotated trace converges and reproduces `a_0, a_2, a_4`.

**Why `(7,7)` is harder than `(13,1)`:** seven negative directions (3 base-spatial
+ 4 fibre), not one; if the fibre is left non-compact (`GL(4,ℝ)/O(3,1)`) the
Plancherel density `~|λ|^9` is **unbounded** and the negative index is **infinite**
(genuine Krein, not finite Pontryagin), so the operator is **not definitizable** —
Langer's theory does not apply. The van den Dungen–Rennie Wick bijection
(indefinite Kasparov module → pair of definite ones) requires a **weak
anti-commutation (Kaad–Lesch)** hypothesis that **fails for the generic Lorentzian
Dirac operator** (it holds only under a "parallel-time" condition `∇e_0 = 0`).

## 5. The key reframe (read this before choosing an avenue)

**The absolute `(7,7)` trace almost certainly does not exist** — and that is fine,
because the programme never needs it. Its actual mechanism is the **relative /
subtracted determinant**: `def:relative-det-heat-trace-criterion` and
`thm:lorentzian-causal-relative-determinant-measure` (monolith ~lines 4250+) trace
over **differences** `K_j(t) = Tr(e^{-t D_j²} - e^{-t D_0²})` against a fixed
reference operator `D_0` with the same principal/APS boundary symbol. The relative
trace can be finite (trace-class differences) even when each absolute trace
diverges, because the subtraction cancels the unbounded-density and the
local-coefficient pieces. **The real target is therefore the relative trace, not
the absolute one.** Making `def:relative-det-heat-trace-criterion` /
`thm:lorentzian-causal-relative-determinant-measure` genuinely rigorous (compact
resolvent of the *difference*, trace-class estimates, scheme/contour control) is
the highest-value deliverable.

## 6. Candidate attack avenues (ranked)

**A1 — Factorise: standard base Wick rotation ⊗ WP-1 internal Krein (most promising).**
The compactified trace is over `(Lorentzian 4D base) × (compact internal)`. The 4D
Lorentzian base carries the *only* genuinely non-elliptic part (the d'Alembertian
on `ℝ^{1,3}`), which is the **standard QFT Wick rotation** `t → -iτ` — well
understood. The compact internal is the WP-1 `(13,1)`-type case (discrete KK,
single/finite conformal negative direction). Attempt: write
`Tr f(D_Y²/Λ²) = Tr_base ⊗ Tr_internal`, Wick-rotate the base by the standard
prescription, apply `thm:krein-jtrace` to the internal, and **control the
cross-terms** (the horizontal–vertical `A`/`T`-tensor couplings that break exact
factorisation). If the cross-terms are local (Layer-A) or finite-rank, this could
upgrade the `(7,7)` compactified trace to Layer B. This directly reuses WP-1 and is
the cleanest concrete route. *Decisive sub-question:* are the base spatial negative
directions (3 of the 7) genuinely tamed by the base Wick rotation, leaving only the
internal conformal mode for the Krein rotation?

**A2 — Rigorous relative/causal determinant (highest value if A1 stalls).**
Prove `def:relative-det-heat-trace-criterion`: that for the determinant-active
APS/Feynman class, `Tr(e^{-tD_j²} - e^{-tD_0²})` is trace-class with controlled
`t→0` and `t→∞` behaviour, the relative `ζ`-determinant `det_{ζ,rel}` is
well-defined and gauge/diffeo-invariant, and the modulus `|Sdet_rel|` is
scheme-stable. Tools: Grubb–Seeley weakly-parametric resolvent expansions; the
relative-trace formalism. This is what actually underwrites `Λ_det`; making it
rigorous (and checking whether the factors `e^{-1.03}`, `189^{-1/11}` are
target-independent — they are currently partly fixed by `eq:missing-determinant-action`
to hit `Λ_det`) is the load-bearing prize. *Also* settle whether the absolute
trace's non-existence is a true theorem (sharpen WP-1's negative result to `(7,7)`).

**A3 — Wick-rotation theorem for the specific `D_Y` (static/Killing structure).**
Hack–Moretti's continuation of the full object (not just coefficients) needs a
**static** structure: a global timelike Killing field + a positive compact
Euclidean section. The base foliation `X^4 ≅ ℝ_t × Σ³` is an *input* of the
construction — check whether it supplies a complete timelike Killing field
(parallel `∇e_0 = 0`, which is exactly the Kaad–Lesch condition that makes the
van den Dungen–Rennie Wick bijection apply!). If the metric-bundle's natural time
direction is parallel, the `(7,7)` Wick rotation becomes a *theorem*, not an
assumption. *This is the cleanest possible positive result — check it first, it may
be cheap.*

**A4 — Kontsevich–Segal allowable-metric deformation.**
Place the `(7,7)` metric in the KS allowable complex domain (eigenvalue phases in
the convergence wedge), define the trace there, continue to the Lorentzian
boundary. Determine whether neutral `(7,7)` split signature is KS-allowable or on
the boundary, and whether the convergence criterion `Σ|arg λ_i| < π` is met by the
DeWitt-metric eigenvalue structure. (KS 2021, arXiv:2105.10161; Witten
arXiv:2111.06514.)

**A5 — Strohmaier `Δ_J`-modulus / noncommutative integral.**
Strohmaier's rigorous object on a Krein space is the Dixmier trace
`Tr_ω(f Δ_J^{-n})` built from the *positive* `J`-modulus
`Δ_J = ((D*D + DD*)/2 + 1)^{1/2}`. It yields the **volume/integral and the signature
read-off**, but **not** a curvature/`Λ`-functional, and the action term needs his
open "averaging-over-`J`" prescription. Determine exactly what `Δ_J` gives for
`D_Y` and whether it suffices for the relative determinant (it may give the volume
normalisation A2 needs). (Strohmaier 2006, arXiv:math-ph/0110001.)

**A6 — Honest negative + Krein-regularised partial (the disciplined fallback).**
If A1–A5 stall: prove the absolute `(7,7)` trace does not exist (no positive `D²`,
infinite negative index, no trace-class heat semigroup); construct the
`J`-regularised / relative trace that *does* exist; and produce the **rescue
ledger** — which Layer-C claims it firms up (the relative-determinant cutoff `Λ_det`
foundation) versus which stay permanently open (the absolute CC magnitude, the
non-perturbative remainder `Δ(t)`, the `ℤ_3` fractional-instanton term). Pre-commit
to this wording so no claim is hostage to an open problem.

## 7. Deliverable and success criteria

Produce, in order of preference:
1. **A2/A3 positive:** a rigorous relative/causal determinant on the `(7,7)`
   determinant-active class (and/or a Wick-rotation theorem from a parallel-time
   Killing field), with stated hypotheses and a verification script. This would
   move `Λ_det` from Layer C to Layer B and firm the unified-functional completion.
2. **A1 partial:** a Layer-B factorised trace for the compactified case
   (base Wick × internal Krein), with the cross-terms controlled.
3. **A6 negative + partial:** the sharp impossibility theorem for the absolute
   trace plus the relative-trace construction and the rescue ledger.

For any outcome: state hypotheses precisely, verify every finite computation with a
committed script, and classify each downstream claim's resulting layer.

## 8. Verified literature (real, checked this session — cite these, not internal notes)

- van den Dungen, *Krein spectral triples and the fermionic action*, MPAG **19** (2016) 4, arXiv:1505.01939.
- van den Dungen & Rennie, *Indefinite Kasparov modules and pseudo-Riemannian manifolds*, Ann. H. Poincaré **17** (2016) 3255, arXiv:1503.06916; **Addendum** AHP **20** (2019), arXiv:1807.11856 (the weak-anticommutation / Wick-bijection hypothesis).
- Strohmaier, *On noncommutative and pseudo-Riemannian geometry*, JGP **56** (2006) 175, arXiv:math-ph/0110001 (the `Δ_J` Dixmier trace).
- Bizi, Brouder & Besnard, *J. Math. Phys.* **59** (2018) 062303, arXiv:1611.07062; Besnard (2019).
- Kontsevich & Segal, *Wick rotation and the positivity of energy in QFT*, QJM **72** (2021) 673, arXiv:2105.10161; Witten, arXiv:2111.06514.
- Moretti, CMP **212** (2000) 165, arXiv:gr-qc/9908068 (local Wick rotation of Seeley–DeWitt coefficients); Hack & Moretti, J. Phys. A **45** (2012) 374019.
- Langer, LNM **948** (1982) 1 (definitizable operators in Krein spaces); Langer, Najman & Tretter, CMP **267** (2006) 159 (Klein–Gordon in Pontryagin spaces).
- Grubb & Seeley, *Invent. Math.* **121** (1995) 481 (weakly-parametric resolvent expansions).
- Gilkey (1995); Chamseddine–Connes spectral action.

**Caveat:** the programme's own companion notes (`CosmoConstNote`, `CutoffSpectralNote`,
authored "Claude and Anonymous collaborator") assert parts of this; they are
unrefereed and not reproduced in the standalone paper (see the internal-note
dependency ledger, monolith Appendix). Treat their claims as conjectural and
re-derive independently.

## 9. Files to read first

- `v94/sm_from_lorentzian_metrics_standalone_clean.tex`:
  `prop:euclidean-sector`, `thm:krein-jtrace`, `def:krein-structure`, `rem:krein-scope`
  (the `(13,1)` result and its scope); `rem:three-layer-split`, `rem:indef-sig-scope`,
  `rem:cutoff-nogo` (the layer scorecard and the non-compact no-go);
  `def:relative-det-heat-trace-criterion`, `thm:lorentzian-causal-relative-determinant-measure`,
  `def:global-SA-det-moduli`, `sec:conditional-lambda-det-audit` (the relative-determinant
  machinery = the real target); `thm:single-functional-unification`,
  `rem:unification-residual` (what this trace would complete).
- `v94/scripts/88_wp1_krein_jtrace_convergence.py` (the `(13,1)` construction to generalise).
- `v94/PROGRAMME_STOCKTAKE.md`, `v94/WP1_KREIN_TRACE_SUMMARY.md` (current status).

## 10. The one-line strategic judgment

Do **not** chase the absolute `(7,7)` trace (it almost certainly does not exist).
Check **A3** first (is the metric-bundle time direction parallel? — if so the Wick
rotation is a theorem, cheaply). Then invest in **A1** (factorise base-Wick ⊗
internal-Krein, reusing WP-1) and **A2** (rigorous relative determinant — the load
bearing escape that actually underwrites `Λ_det`). Keep **A6** (sharp negative +
relative partial) as the pre-committed honest fallback. Success = `Λ_det`'s
foundation moves from Layer C to Layer B, *or* a clean theorem that it cannot, with
the relative-determinant substitute made rigorous either way.
