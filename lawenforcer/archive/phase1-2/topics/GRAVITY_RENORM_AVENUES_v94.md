# Memo: Avenues for the Gravity Renormalization Problem in the Metric-Bundle Programme

**To:** Programme author
**From:** Synthesis lead
**Re:** What "gravity renormalization" actually is here, and where the surviving leverage is
**Date:** 2026-06-29

---

> **Correction 2026-09-07:** C4-C6 and C10-C11 of the [construction supplement](../canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md) supersede the old truncation and closure reasoning. This dated memo is historical; the local conformal coefficient is not a full quantum unitarity or all-order gravity theorem.

## 1. The problem, precisely

In this framework "gravity renormalization" is **not** the textbook EFT question. It decomposes into seven sub-problems with very different statuses:

- **[G1] Perturbative non-renormalizability is CONCEDED, not open.** The EH sector inherits Goroff–Sagnetti R³ non-renormalizability; the programme's stance is "spectral finiteness, not UV completion, no new dof." The real question is whether that stance is honest or hollow — and the dossier shows it is *mostly* defensible but currently *over-described* in asymptotic-safety-adjacent language it does not earn.
- **[G2] Exact three-term truncation is withdrawn.** Divergent unregularized moments invalidate that termwise expansion; they do not prove structural absence. Use admissible profiles, normalized heat weights fhat_k=f_k/Gamma(k), and a justified asymptotic remainder. A local Weyl² term requires its own pole/sign analysis, and a finite polynomial truncation alone does not determine the exact propagator.
- **[G3] The Krein/J-trace exists but is only a trace, not a Lorentzian spectral action.** Handled at Layer B; the a₂ₙ are supplied by Gilkey, not derived anew. Not the frontier.
- **[G4] The (7,7)→(13,1) bridge is vacuum/compactified/ultrastatic-only.** Layer B, frozen-slice. Partially extendable.
- **[G5] The absolute non-compact (7,7) trace is THE OPEN FRONTIER.** GL(4,ℝ)/O(3,1), |λ|⁹ Plancherel density, infinite negative index, ~Λ¹⁰ divergence, vdR Wick bijection fails. No construction known.
- **[G6] The relative determinant S_det_rel is the load-bearing escape** — built from trace-class differences, never needs an absolute trace. Largely proven on the compact APS sublevel; the open edge is the genuine non-compact case.
- **[G7] The complete (7,7) anomaly analysis is deferred.** Leading checks (Tr γ₁₅=0, Tr_R Tᵃ=0) done; the mixed/global eta-descent term is uncomputed.

**Frontier vs. handled:** The true open frontier is **G5** (absolute non-compact trace) with **G6** (does the relative escape extend off the compact vacuum?) as its tractable shadow. **G2's ghost-labelling** and **G7's eta-descent** are concrete, currently-undone computations. **G1/G3/G4** are conceded-or-handled and the productive work there is *honesty/scope tightening*, not resolution.

---

## 2. Ranked avenues (merged across lenses, best first)

The dossier's 32 avenues collapse to a handful of distinct ideas once duplicates are merged. I rank by **promise × tractability × fit**, and I am explicit about RESOLVE vs PARTIALLY-REDUCE vs REFRAME.

### #1 — Trace-class of the heat-trace DIFFERENCE on the genuine non-compact (7,7)
*(merges: RD-noncompact-traceclass; overlaps RD-CC-complement-finiteness, KR-relative-primary)* — **superseded by SC156 and corrected decisively by SC234**

**SC234 correction (2026-07-14).**  This proposed avenue conflated cancellation
of a signed heat density per unit fibre volume with ordinary trace norm.  The
actual perturbation is fibre-constant and non-decaying, hence its transformed
resolvent/heat difference is a nonzero decomposable multiplier and is not
ordinarily compact on the nonatomic Plancherel space.  Vanishing Clifford or
mass supertraces cancels coefficients but does not imply Schatten membership.
Only the channel-diagonal/normalized-Weyl affiliated subsector has the formal
semifinite thresholds `p>3`, `p>13/3` and resolvent-power thresholds `m=5`,
`m=7`.  SC235 subsequently proves that generic local gauge and matter sources
do not preserve this subsector; only the source-free diagonal vacuum does.
SC236 further shows that the canonical nontracial Plancherel weight retains
these integrability thresholds but fails ordinary local gauge/BRST covariance.
A modular rescue would require a new twisted gauge theory rather than a trace
extension of the existing action.
The bullets below are retained as the superseded research proposal.

- **Target:** G5 (the frontier), G6, G1.
- **Mechanism:** The existing relative-determinant proofs (`lem:relative-zeta-regularity-explicit`) all begin "each heat operator on the *compact APS* problem is trace class" — they never touch the non-compact |λ|⁹ object. The move: prove Θ_rel(t)=Str′(e^{−tL_W}−P e^{−tL_0}P⁻¹) is trace-class *directly on the non-compact (7,7)*, because L_W−L_0 is a lower-order endomorphism sharing the principal symbol and the same |λ|⁹ leading density, so the divergent measure factors cancel pointwise in the difference.
- **Buys:** PARTIALLY-REDUCES the sharpest piece — promotes Λ_det/R₃ from Layer C to Layer B *off the vacuum*, not just at the frozen slice. Does **not** deliver a Lorentzian spectral action and does not touch Δ(t)/Z₃-instanton/CC.
- **Dominant no-go:** The off-vacuum perturbation (prop:coupled-nogo) contains a **first-order** Clifford term Σc^a(γ_F)_a, O(λ¹). The order-2 principal symbol cancels; the order-1 piece survives unless its Clifford trace vanishes by parity. If str_F[(γ_F)_a]≠0 in the relevant block, a |λ|⁸ tail survives and the difference is NOT trace-class. This is genuinely unknown — which is exactly why it is worth doing. The ~Λ¹⁰ divergence is *evaded by subtraction*, not renamed.
- **Concrete next step.**
  - **Theorem:** On GL(4,ℝ)/O(3,1) with ρ(λ)~|λ|⁹, write L_W−L₀ = M₀ + M₁ (M₀ const endomorphism, M₁ = Σc^a(γ_F)_a first-order). Then Θ_rel(t)=c₀+O(t^δ) is trace-class for all t>0 **iff** the symmetrised Clifford trace str_F[(γ_F)_a] = 0 (expected from Cl(6,4) γ-tracelessness); the M₀ piece cancels as in script 105 Model B.
  - **Script:** (1) sympy — expand the Duhamel difference in the |λ|→∞ symbol expansion, confirm order-2 and order-0 coefficients (|λ|⁹,|λ|⁸,|λ|⁷) cancel/are integrable, and **explicitly evaluate the order-1 cross-term Clifford trace** (the make-or-break step, absent from script 105). (2) numeric — integrate ∫|λ|⁹[e^{−t(λ²+m_W)}−e^{−t(λ²+m₀)}]dλ, sweep t over 6 decades, confirm absolute~t⁻⁵ diverges but difference→finite c₀; then inject a synthetic order-1 odd term and show a nonzero Clifford trace WOULD reintroduce a |λ|⁸ tail (proving the parity cancellation is load-bearing). (3) KK-truncation cross-check against script 105's discrete limit.

### #2 — Recompute/relabel the a₄ Weyl² coefficient: the truncation is Stelle, not Starobinsky
*(merges: HD-weyl-coeff-recompute, MM-Weyl-coeff-ghost-check, NS-a4weyl)* — priorities 3–4/10, **survives as an honesty pass**

- **Target:** G2, G1.
- **Mechanism:** The a₄ Gilkey invariant's Weyl² channel is fed only by the sign-definite |Riem|² and Ω² terms, so c_{C²}=0 is *impossible*; the paper's own `lem:grav-quadratic-positivity` already gives c_{C²}=2 (bare)/47/16 (augmented). A nonzero positive Weyl² coefficient is exactly the Stelle massive spin-2 ghost.
- **Buys:** REFRAME + bug-fix. It does **not** resolve anything — it *confirms* a ghost is present. The value is honesty: `prop:ghost-free` is mislabelled (c_{C²}>0 is ghost-FULL, non-tachyonic, not ghost-free), and the ledger row "Ghost-freedom (c_{C²}>0) Derived" overclaims.
- **Dominant no-go:** Stelle/Ostrogradsky — not evaded, *re-derived*. The honest mitigation is "ghost mass above cutoff," and **here lurks a real arithmetic error** (see #3).
- **Concrete next step.**
  - **Theorem:** On Y¹⁴ with G_{λ=−1/2}, R_F=−36, the d=4 Weyl² coefficient of a₄ is c_{C²}=47/5760 per component (>0), the |W_X|² channel receiving only sign-definite contributions; hence the quadratic-gravity truncation is Stelle-type, and `prop:ghost-free`'s title/ledger row must be restated as "massive spin-2 ghost present; non-tachyonic; unitarity open (Stelle/Krein)."
  - **Script:** sympy Gilkey a₄ on base⁴ × SL(4,ℝ)/SO(4): build the universal a₄ integrand, O'Neill-reduce, project onto {R², |E|², |W|²}, exhibit each |W|² contribution as a square (proving non-cancellation), cross-check 2 and 47/16 against scripts 93/94.

### #3 — Dimensional/scaling audit of the ghost mass m_ghost
*(merges: HD-ghost-mass-dimensional-audit, IG-ghost-above-cutoff)* — priority 6/10 (highest single-item), **survives — a confirmed bug**

- **Target:** G1, G2.
- **Mechanism:** `eq:ghost-mass` claims m_ghost²~10 Λ⁴ via "a₂ weights Λ¹⁰, a₄ weights Λ⁶." But the body everywhere else (eq:MS-formula, prop:starobinsky) weights a₂ by f₆Λ¹², a₄ by f₅Λ¹⁰ — ratio **Λ²**, not Λ⁴. The ghost mass and the Starobinsky mass are the **same** EH/curvature-squared ratio and must scale identically. The referee verified: m_ghost² = (a₂^EH/2c_{C²})(f₆/f₅)Λ² ≈ 10.2·(f₆/f₅)·Λ², giving **m_ghost/Λ ≈ O(1)** (≈2.9 at f₆/f₅=0.84, ≈0.7 at the inflation value) — **not** ≫Λ.
- **Buys:** RESOLVE (an internal inconsistency) — decisively. The conclusion "ghost ≫ Λ, does not constrain Λ from above" is **false as written**: the ghost sits *at* the cutoff, where the truncation is least controlled. This is the highest-value bankable item: a clean honesty win that also restores internal consistency with prop:starobinsky.
- **Dominant no-go:** none — it is a dimensional-analysis correction. Kallen–Lehmann positivity is violated by a negative-residue pole at *any* finite mass, so the "heavy ghost decouples" EFT argument is in any case incompatible with the UV-finiteness framing.
- **Concrete next step.**
  - **Theorem:** m_ghost² = C_EH/(2C_W) = (a₂^EH/2c_{C²})(f₆/f₅)Λ², dimension Λ², m_ghost/Λ=O(1); and the residue at the massive pole is negative (ghost) regardless of whether m_ghost exceeds Λ.
  - **Script:** ~30-line sympy — assemble C_EH=f₆Λ¹²a₂^EH·Vol(F)/(4π)⁷ and C_W=f₅Λ¹⁰c_{C²}·…, partial-fraction the spin-2 propagator, read off m_ghost²=C_EH/(2C_W), assert the Λ-power is 2, substitute a₂^EH=1/6, c_{C²}=0.00816, f₆/f₅∈{5/6, 0.844, 0.048}, print m_ghost/Λ; confirm the same ratio reproduces M_S²=(8/25)(f₆/f₅)Λ². Then **fix eq:ghost-mass and the ledger row in the monolith.**

### #4 — The (7,7) anomaly as a relative eta-descent / BRST-closure check
*(merges: RD-BRST-observable, IG-relative-a2-WW anomaly half, CC-fermion-det-finiteness anomaly half)* — priority 5/10, **survives (anomaly half only)**

- **Target:** G7 (and, honestly, only G7).
- **Mechanism:** The relative determinant is already defined on the BV/BRST quotient, so log S_det_rel is BRST-closed *by construction*. The substantive, undone piece is the **relative eta-invariant / mod-2 spectral-flow descent** between D_W and D_ref in the H/V-split (7,7) Majorana-Weyl sector — the one term not captured by Tr γ₁₅=0 and Tr_R Tᵃ=0. Its BRST-variation vanishing ⇔ no (7,7) global anomaly.
- **Buys:** PARTIALLY-REDUCES G7 — converts "complete analysis remains to be performed" into one falsifiable eta computation. A clean negative (surviving global anomaly, Δη=π) would be a genuine obstruction result worth publishing.
- **Dominant no-go:** The Faddeev–Popov/diffeo half is near-tautological (already built into the quotient) — drop it. The real risk is a genuine mod-2 eta anomaly, which is the point of the test. Tr γ₁₅=0 (real rep) kills the perturbative anomaly but says nothing about the global one.
- **Concrete next step.**
  - **Theorem:** On the S³/T* × base-zero-mode truncation, s(log S_{F,rel}) reduces to a single relative-eta term Δη(D_W,D_ref); Δη=0 (BRST-closed, descends to cohomology) **or** Δη=π (a (7,7) global anomaly obstructing Z_grav).
  - **Script:** reuse the **script-114 eta machinery** (gapped S³/T*, |λ|≥3/2 ⇒ boundary kernel h=0, relative eta well-defined). Build γ₁₅ on Cl(7,7)≅M(128,ℝ); over 3×16+2×45 compute Tr γ₁₅ on the full module (=0, sanity) and on the relative projector P_W−P₀; compute η_W−η₀ for the deck-Z₃ holonomy and check whether ρ_{Z3}=−2/3 (script 114) combines with the H/V mixed term to 0 or π. Falsifier explicit either way.

### #5 — Continuum Kontsevich–Segal allowability of the bridge contour
*(KS-global-contour)* — priority 4/10, **survives as a bridge-strengthening only**

- **Target:** G4 (strengthen), G5 (does NOT resolve).
- **Mechanism:** The paper invokes KS-allowability only for the single conformal-mode GHP rotation. Extend the certificate to the *entire* |λ|⁹ negative continuum: rotate λ→e^{iθ}λ and show the whole family is KS-allowable on an explicit wedge θ∈(π/4, π/2].
- **Buys:** REFRAME + modest strengthening. The referee's numerical test is decisive and sobering: the convergent endpoint θ=π/2 reproduces the **Euclidean** value the paper already owns (the integral equals 12.0, the definite moment). So it upgrades the bridge from "frozen single-mode" to "continuum contour" but does **not** define the absolute Lorentzian (7,7) trace — that is circular.
- **Dominant no-go:** Evades the per-mode SIGN problem; does **not** evade the infinite-INDEX (non-definitizability) or the vdR fermionic bijection failure. Sell it honestly as a Layer-B bridge result, never as a G5 resolution.
- **Concrete next step.**
  - **Theorem (the survivable part):** the |λ|⁹ negative continuum lies in a single KS-allowable family with wedge (π/4, π/2], endpoint reproducing the seven-seven vacuum J-trace.
  - **Script:** scan θ, confirm trace-norm ratio under domain-doubling →1 on the wedge and ~2¹⁰ outside, match the endpoint to script 103's compactified value to 1e-10. (The decisive *kill*-test for the headline — does D_Y(θ) stay definitizable with finite negative index — is expected to FAIL; run it only to certify "not via this route.")

---

## 3. Most promising single line of attack

**Pair #3 (ghost-mass audit) as the immediate win, then #1 (non-compact trace-class difference) as the substantive frontier push.**

**Why #3 first:** it is the highest referee priority (6/10), it is a ~30-line sympy script, the outcome is essentially known, and it is *decisive* — it forces a correction to `eq:ghost-mass` and the ledger that the author would want regardless. It also exposes that the "ghost safely above the cutoff" defence fails (ghost sits *at* Λ), which sharpens the honest status of G1/G2 and feeds directly into the Stelle-labelling fix (#2). Low cost, certain payoff, exactly the author's theorem-proof + verify-script idiom.

**Why #1 is the real frontier bet:** it is the only avenue that targets G5 — the genuinely open piece — with a concrete, *currently-unknown* outcome rather than a foregone conclusion. The whole question reduces to one computable object: **does str_F[(γ_F)_a] vanish on the relevant block?** If yes, the relative determinant extends off the compact vacuum and Λ_det/R₃ are promoted from Layer C to Layer B in the non-compact case — a real reduction of the sharpest wall. If no, you get a clean negative ("the difference is not trace-class off-vacuum, |λ|⁸ tail survives"), which is itself a publishable sharpening of why G5 is hard.

**First script to write (today):** the #3 ghost-mass sympy script above — it is self-contained and reuses f₆/f₅ from script 83.

**First lemma to attempt (the frontier):** the **order-1 Clifford-trace parity lemma** of #1 — expand the Duhamel difference in the |λ|→∞ symbol expansion and evaluate str_F[(γ_F)_a] for the prop:coupled-nogo perturbation. This single trace decides whether avenue #1 lives or dies, and nothing in the repo currently computes it.

---

## 4. Honest dead-ends and reframes-only

| Avenue | Verdict | One-line reason |
|---|---|---|
| **AS-crossover** (Λ_det as RG fixed point) | DEAD (2/10) | Equivocates two different "fixed points": Λ_det is a contraction-map root, not an RG β-zero; the only computed β (SU(4), cor:no-bz) runs to strong coupling — *disconfirms* AS. |
| **AS-critical-surface** (3 moments = Reuter critical surface) | REFRAME-only (3/10) | The two "3"s are unrelated (Mellin integrability vs FRG Jacobian eigenvalues); proposed θ_k=2(k−9/2) test is tautological. Keep only as a consistency curiosity. |
| **AS-matter-bound** (scalar-free wedge) | DEAD premise (3/10) | Framework is NOT scalar-free: prop:coset-SM has 24 coset scalars. "N_s=0 protects the FP" is false. |
| **AS-r2-coefficient** (match FRG R² coupling) | REFRAME-only (4/10) | Sign match is guaranteed (non-discriminating); magnitude match is scheme-fragile. Salvage = internal RG-stability of c(R²), not the FRG match. |
| **HD-fakeon-krein** (J = Anselmi fakeon projector) | DEAD (3/10) | J is rank-one on the spin-0 conformal mode; the Stelle ghost is spin-2-TT. Schur block-diagonality (script 88) *forbids* J from reaching it. Record as a negative result. |
| **HD-no-a6-truncation / CC-entire-kernel** (entire ghost-free form factor) | DEAD headline (3/10) | f_{k≤4} coefficients are literally +∞ (Beta-function pole), not finite-but-growing — no entire function has them as an asymptotic series. The continuum gives a branch cut, not an entire propagator. |
| **KR-pikappa-partial** (finite κ>1 interpolation) | DEAD (2/10) | κ is a step function {1, ∞}: any decompactified negative-norm direction gives a continuum ⇒ infinite index immediately. No finite κ>1 plateau exists. The Langer general-κ point is already in proof L3. |
| **KR-parallel-time** (prove ∇e₀=0) | DEAD headline (3/10) | ∇e₀=0 is automatic for *any* ultrastatic product — trivial and already conceded. Salvage = the *different*, harder question of whether the action variationally forces a static (not merely foliated) background. |
| **MM-Crane-Yetter-cutoff** | DEAD (2/10) | Wrong gauge group (SO(5) TQFT can't produce SO(10) arithmetic 189, 1/11); CY is topological (no local a₂/a₄ content); finiteness is of the wrong theory. |
| **MM-Euler-backbone-defines-measure** (S_det_rel = inter-sector ratio) | DEAD headline (3/10) | D_ref is the Hadamard reference, NOT the k=0 saddle; the Euler weight is metric-blind and cannot supply D_CW. Salvage = a compatibility lemma only. |
| **NS-dsflow** (spectral-dimension flow to UV value) | REFRAME-only (3/10) | d=9 is a rigid algebraic Plancherel exponent (d−r), not a runnable d_s; tanh factors correct the coefficient, not the boundary. Outcome (no UV softening) is forced. |
| **NS-neutral-degree** (λ→−λ partial cancellation in a₆) | DEAD (3/10) | Factorization error: the divergence is in the scalar moment f₄, not in Str a₆; the radial measure is already sign-integrated. Salvage = an anomaly probe (→ #4), not a renorm cure. |
| **NS-index-topological** (R³ is topological/eta) | DEAD headline (3/10) | R³ is the background-dependent a₆ local invariant, not a topological density; it does not cancel in the difference. Conflates a₆ (Mellin-truncated) with the CC (absolute constant). |
| **resurgence-tail** (Borel-sum the divergent moments) | DEAD for G2 (3/10) | Can't Borel-transform a series whose n≥3 coefficients are +∞. Salvage = Borel structure of the *fixed-background a₂ₙ* as a G5 instanton diagnostic only. |
| **MM-conformal-constraint** (conformal mode first-class) | PARTIALLY survives (4/10) | Likely SECOND-class (eaten by simplicity Lagrange multiplier), not first-class. Real deliverable = the first/second-class verdict, upgrading H2 from numerics to a constraint theorem. Modest. |
| **IG-redundant-pathintegral / IG-GN-prediction** | REFRAME-only (3–4/10) | Headlines already in rem:Newton-from-spectral. Salvage in each = a narrow consistency theorem (conformal-mode quadratic-form coincidence; forward V_geo without smuggling M_F). |
| **RD-canonical-Dref** (D_ref unique across saddles) | PARTIALLY (4/10) | Same-sector reference-independence is true and clean; cross-saddle (flat vs cone) is blocked by an eta/spectral-flow sector mismatch — that integer Δ(sf_unp) is the actual open question. |

**General pattern:** every asymptotic-safety-lens avenue either equivocates on "fixed point" or imports a fragile/scheme-dependent benchmark. Every avenue that claims to *resolve* G5 (entire form factor, Crane-Yetter, KS-defines-absolute-trace, fermion-det finiteness, partial Pi_κ) collides with the same wall — infinite negative index / non-definitizability — and renames rather than removes it.

---

## 5. Bottom line

The gravity renormalization problem here is **partially tameable, not fully resolvable, and the framework is more honest than its current prose admits.** G1 is correctly conceded; G2's truncation is real but is a **Stelle (ghostful) curvature-squared theory**, not the pure-Starobinsky theory the labelling implies — and the ghost mass is **O(Λ), not ≫Λ** (a confirmed arithmetic error in `eq:ghost-mass`). The genuinely open frontier is the absolute non-compact (7,7) trace (G5), and the *only* avenue that attacks it without renaming it is the relative-determinant-difference trace-class argument (#1), which the framework's own subtraction philosophy already endorses; whether it works hinges on a single uncomputed Clifford-trace parity.

**Single highest-value next experiment:** write the ~30-line ghost-mass sympy audit (#3) — it is certain, decisive, and forces a real correction — and in the same sitting attempt the order-1 Clifford-trace lemma str_F[(γ_F)_a]=0 (#1), because that one number determines whether the sharpest open wall can be reduced from Layer C to Layer B or is certified irreducible.
