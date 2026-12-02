# The modular/crossed-product CC scoping gate (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 570 — 2026-08-11**
**Certificate:** `scripts/570_modular_cc_scoping.py`
**Commission:** speculation 3 of the 2026-08-11 frontier menu (the handoff's
secondary thread), user-directed this session: *"scoping gate on the
committed modular machinery: does the GNS state's modular flow render the
physical weight's algebra type-II under the crossed product, and what
residual scale survives?"* — the CLPW-style hope that the σ/ℓ_cc boundary
datum is the ONE free trace-normalization of a canonical type-II structure.
**Consumes:** SC271 (`MODULAR_STANDARD_FORM_CORE_GATE_v94.md`: the derived
modular data, the continuous core, the trilemma, the §8 P_geom spec),
sc.226/228/230/234/235/236 as recorded in
`RESEARCH_PROMPT_modular_obstruction.md` (the four-channel Plancherel weight
`Φ_h`, `σ_t(E_ab) = (ρ_a/ρ_b)^{it}E_ab`, the Weyl-wall structure, the
finite crossed product `N_grp`), the CC no-gos (consumed, NOT reopened),
the standing rules.

## 0. THE PRIOR REVERSAL, disclosed up front (the 560 register-against-self idiom)

In conversation this session I estimated ~60% for a positive structure
theorem ("the core is type II_∞ with trace freedom of exactly one scale =
the CC datum's algebraic home"). The registration-time hand scout, after
re-reading SC271 and sc.226–236, **REVERSES that prior**: the committed
weight's modular flow is *manifestly inner* (`σ_t = Ad(h^{it})` with `h`
the fiber-diagonal density, affiliated to the algebra and a.e. invertible),
and an inner flow forecloses the entire CLPW chain — the crossed product of
any algebra by an inner flow collapses to a tensor product with an ABELIAN
factor, the algebra is semifinite by its own weight (type III needs every
weight's flow outer), and the committed fibers are `M₄` (finite), so not
even a type-II/III *subobject* can exist (a polynomial-identity wall). The
gate tests the reversal. New scout: **~90% structurally closed**, ~3%
prize-reversal, ~7% machinery.

## 1. The scouted shape: the CLPW chain fails at every link

CLPW: [type III observable algebra] → [⋊ modular flow] → [type II, trace
unique up to ONE scale, entropies finite]. On the committed structure:

- **Link 0 (premise).** Type III ⟺ NO weight has inner modular flow
  (Connes). The committed `Φ_h` flow is inner (`u_t = h^{it} ∈ M`), so the
  committed algebra sits on the semifinite side by its own physical weight.
  (Innerness survives the Weyl walls: the analyticity failure of sc.236 is
  about `σ_{−i}` on transitions — `h^{−1}` unbounded — not about real-`t`
  unitaries; `h > 0` a.e. suffices for `h^{it} ∈ U(M)`.)
- **Link 1 (the crossing).** For an inner flow the crossed product
  TRIVIALIZES: the dressing `W = ⊕_s h^{is}` maps `π(x) ↦ x⊗1` and the
  dressed translations to `h^{it}·(1⊗λ_t)`; since `h^{it} ∈ M`, the core
  equals `M ⊗̄ L(ℝ)` — a tensor product with an ABELIAN second factor, not
  a fused type-II object. (This is WHY SC271's core trace saw the "infinite
  dual-flow degeneracy": the dual direction is a spectator.)
- **Link 2 (the scale).** The core `≅ L^∞(𝔞*×ℝ̂)⊗M₄` has normal semifinite
  traces = integration against an ARBITRARY positive density over the
  center — an infinite-dimensional family, not a one-parameter ray. The
  one-scale phenomenon needs a FACTOR; the committed center (the physical
  Plancherel parameter λ) forbids it and cannot be removed without changing
  the theory.
- **The carrier wall.** `M` is fibered in `M₄` ⟹ satisfies the standard
  polynomial identity `S₈ ≡ 0` (Amitsur–Levitzki). Every vN subalgebra
  inherits the identity; every type II/III algebra contains unital `M_{2^k}`
  for all `k` (halving) and violates it. ⟹ **no subobject of the committed
  algebra can carry the CLPW mechanism at all.**

## 2. Frozen computations

- **T1 — committed-density regression.** The SC226/271 channel densities
  `ρ_a(λ) = Π_{i<j} r(λ_i−λ_j; coth if a ∈ {i,j} else tanh)` reproduced:
  wall limits (`r_coth(0) = 1/π`, `r_tanh ~ πu²/4`), the
  `u²·ρ_inc/ρ_noninc → const ≠ 0` wall ratio (271 B2), off-wall positivity.
- **T2 — modular data + KMS, EXACT.** Rational multi-fiber model
  (fiber-diagonal `h`, distinct positive rationals per fiber, including
  271's sample `diag(2,3,5,7)`): `Δ = L_h R_{h^{-1}}` eigenvalues `h_a/h_b`
  on `E_ab` (exact); the KMS identity `Φ_h(xy) = Φ_h(y · h x h^{−1})` for
  random rational fields (EXACT Fraction arithmetic); `Φ_h` NOT tracial
  (witness) — the weight/trace contrast that started the arc.
- **T3 — INNERNESS.** `u_t = h^{it}` is a fiberwise-diagonal unitary field
  = element of `M` (structural; verified numerically:
  `u_t E_ab u_t^* = (h_a/h_b)^{it}E_ab` at several `t`, multi-fiber, tight
  tolerance); the Connes cocycle `[DΦ_h : Dτ₀]_t = h^{it}` lies in `M`.
  [ASSERT, named — Connes/Takesaki: an algebra admitting an n.f.s. weight
  with inner flow is semifinite; type III ⟺ no such weight.]
- **T4 — THE PI-WALL.** `S₈ ≡ 0` on the committed model: exact integer
  evaluation of the standard polynomial on random 8-tuples of multi-fiber
  `M₄`-fields (several draws; int64-exact bounds checked). Implementation
  self-test: `S₂(a,b) = ab−ba`; `S₄ ≡ 0` on `M₂`, `S₄ ≠ 0` on `M₃`
  (Amitsur–Levitzki at `n = 2`). SHARPNESS: `S₈ ≠ 0` on `M₅` AND on
  `M₈ = M₄⊗M₂` (the halving argument's first doubling concretely violates
  the identity). [ASSERT, named — halving: a type II/III algebra has no
  abelian projections ⟹ contains unital `M_{2^k}` for all `k`.]
  ⟹ no type II/III subalgebra exists anywhere in `M`.
- **T5 — the core trivialized, EXACT.** `ℤ_N`-time model (`N = 6`) of the
  crossed product: `π(x) = ⊕_s σ_{−s}(x)`, `λ_t` = cyclic shift; dressing
  `W = ⊕_s h^s`: verify EXACTLY (Fractions, all blocks, random fields):
  `Wπ(x)W^* = x⊗1`; `Wλ_tW^* = h^t·(1⊗shift_t)`;
  `(h^{−t}⊗1)·Wλ_tW^* = 1⊗shift_t` ⟹ the dressed core is generated by
  `M⊗1` and `1⊗shift` — a tensor product with an abelian factor. [Model
  grade, disclosed: `ℤ_N` stands in for `ℝ`; the identities are `t`-local
  and hold verbatim in the continuum — the 557-T2 exhibit grade.]
- **T6 — the trace-freedom census.** On the trivialized core: `τ_w(x) =
  Σ_fibers w·tr x` is tracial for BOTH `w ≡ 1` and a non-constant `w`
  (exact traciality on random pairs), and the two are NOT proportional
  (two evaluation elements, different ratios) ⟹ the trace family is a
  positive DENSITY (infinite-dimensional), not one scale. CONTRAST ANCHOR:
  on a single `M₄` factor-fiber the tracial-functional space has dimension
  EXACTLY 1 (solve the linear system exactly) — the committed CENTER is
  what breaks uniqueness, and the center is the physical λ.
- **T7 — adjudication + revival condition.** Assemble: premise absent (T3)
  + crossing collapses (T5) + uniqueness fails (T6) + no carrier (T4) ⟹
  **speculation 3 CLOSES NEGATIVE at the committed-algebra level; the
  "residual scale" question is structurally ill-posed there.** The revival
  condition is NAMED and new-structure-gated: committing a LOCAL boundary
  net with type-III algebras (half-sided modular inclusion) — the corpus
  commits none (SC271 §8; the external-literature review found no
  committed-geometry operator). `σ/ℓ_cc` remains the boundary datum; the
  CC no-gos are consumed, not reopened.
- **T8 — what survives, sharpened.** SC271's core stays valuable as
  covariance machinery (untouched). SC271 §8's `P_geom` spec is SHARPENED:
  even given a `P_geom` satisfying all six conditions, the type-I/PI wall
  means no CLPW scale arises — `P_geom` addresses Breuer–Fredholmness, not
  type. Recorded as a proposal-grade addition to the modular ledger (no
  monolith edit).

## 3. Pre-registered kills

- **K1 (voids).** T1/T2 regressions fail (densities, KMS, Δ-eigenvalues).
- **K2 (PRIZE-REVERSAL → Exit P).** Innerness FAILS on committed structure
  (some obstruction to `u_t ∈ M`), or the trivialization fails on the
  model — either would reopen the type-III possibility. Mandatory
  in-session adversarial follow-up before any claim.
- **K3 (machinery alarm).** `S₈ ≠ 0` on the committed `M₄`-model
  (contradicts Amitsur–Levitzki ⟹ the implementation or model is wrong).
- **K4 (vacuity guard).** The sharpness legs fail (`S₈` vanishes on `M₅`
  or on `M₄⊗M₂`; or the `M₄` tracial space has dim ≠ 1) — the walls would
  be empty statements.
- **K5 (verbatim).** No CC-magnitude claim anywhere; no monolith edit; the
  named asserts (Connes semifinite⟺inner-weight; halving; the `ℤ_N`
  continuum grade) tallied separately; nothing imported at the level the
  verdict rests on beyond those named textbook items.

## 4. Declared exits

- **Exit C — STRUCTURALLY CLOSED (the reversed scout, ~90%).**
- **Exit P — PRIZE-REVERSAL (K2, ~3%):** adversarial follow-up mandatory.
- **Exit 3 — MACHINERY (~7%).**

## 5. What this gate does NOT do

- It does not touch the CC magnitude no-gos, the σ datum's ledger row, the
  monolith, or any prediction row.
- It does not exclude a FUTURE committed local net — it closes the
  committed-structure route and names the price of revival (a new
  commitment with its own gate, the 558→560 anchor rule).
- It does not diminish SC271: the core's covariance role and the P_geom
  spec stand; T8 sharpens, not retracts.

*(Everything above this line was written before the script was run.)*

---

## 6. Results (2026-08-11; script 570, **18/18 computed + 3 asserted, first run**)

**VERDICT: EXIT C — STRUCTURALLY CLOSED. The registration-time reversal of
the conversational prior held completely.** The CLPW chain fails at every
link on the committed structure:

- **Link 0 absent (T3):** `u_t = h^{it}` is a fiber-diagonal unitary field
  IN `M` reproducing the committed flow `(ρ_a/ρ_b)^{it}E_ab` — the flow is
  INNER, robust at the Weyl walls (the sc.236 analyticity failure concerns
  `h^{−1}`/`σ_{−i}`, not real-`t` unitaries) ⟹ the algebra is semifinite by
  its own physical weight; type III never had a foothold.
- **The crossing collapses (T5):** the dressing `W = ⊕ h^{s}` maps `π(x)`
  to the CONSTANT field and the translations to `h^{t}·(1⊗shift)`; since
  `h^{it} ∈ M`, the core is `M ⊗̄ L(ℝ)` — a tensor product with an abelian
  spectator (verified EXACTLY on the window model, all blocks). SC271's
  "infinite dual-flow degeneracy" is this spectator seen through the core
  trace.
- **No one-scale trace (T6):** two exactly-tracial, non-proportional
  `τ_w` exhibited ⟹ the trace family is a positive density over the
  PHYSICAL center (the Plancherel λ). Contrast anchor: on a single `M₄`
  factor the tracial space has dimension exactly 1 (rank 15/16, exact) —
  one-scale uniqueness is a factor phenomenon and the committed center
  forbids it.
- **No carrier anywhere (T4):** `S₈ ≡ 0` exactly on the committed
  `M₄`-fiber model (self-tests: `S₄ ≡ 0` on `M₂`, `≠ 0` on `M₃`);
  sharpness: `S₈ ≠ 0` on `M₅` AND on `M₈ = M₄⊗M₂` ⟹ with the halving
  argument (named assert), **no type II/III subalgebra exists anywhere in
  the committed algebra**.

**Consequences.** Speculation 3 CLOSES NEGATIVE at the committed-algebra
level; the "residual scale" question is structurally ill-posed there; the
`σ/ℓ_cc` datum finds NO algebraic home in the committed modular structure.
The revival condition is named and new-structure-gated: a committed LOCAL
boundary net with type-III algebras. SC271 is sharpened, not diminished:
even a `P_geom` meeting all six §8 conditions addresses Breuer–Fredholmness,
not type — no CLPW scale can arise from that route either. CC no-gos
untouched; no monolith edit; no ledger-row change.

Next free script: 571.
