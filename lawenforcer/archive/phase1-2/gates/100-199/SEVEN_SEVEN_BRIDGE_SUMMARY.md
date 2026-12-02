# (7,7)→(13,1) bridge at the vacuum — the operator-level link WP-1 was missing

**Date:** 2026-06-25
**Status:** delivered as a *conditional (Layer-B) theorem*. Paper compiles clean
(353 pp, 0 undefined refs/cites). Script 103: **19/19 PASS** (exact arithmetic
for the signature/orthogonality parts).

## The gap this closes
WP-1 (`thm:krein-jtrace`, script 88) built the J-regularised trace on the
**Wick-rotated** compactified **(13,1)** sector, and `rem:krein-scope`(1) stated
flatly that it "does **not** extend to the physical split (7,7)." That left the
load-bearing step — *how do you get from the physical (7,7) to the (13,1) starting
point thm:krein-jtrace assumes?* — as the open Layer-C gap. This is exactly
attack avenues **A1 (factorise base-Wick ⊗ internal-Krein)** and **A3
(parallel-time / Kaad–Lesch)** from the brief.

## The two exact structural facts (the new content)

**1. Shift-mode slaving (`lem:shift-mode-slaving`).** The 7 negative directions of
(7,7) are *not* seven independent obstructions. Decompose the fibre
Sym²(ℝ⁴) = 𝒟(diagonal,4) ⊕ 𝒮(shift h₀ᵢ,3) ⊕ 𝒫(spatial h_ij,3). Exactly:
- 𝒫 positive definite in **either** base signature;
- 𝒟 has signature (3,1) in **either** base signature — the one negative being the
  conformal mode h∝η, norm 4(1+4λ)<0, **slaved to λ, not to the base**;
- 𝒮 has norm 2·η⁰⁰ηⁱⁱ per mode → **negative** (Lorentzian) / **positive**
  (Euclidean): the shift modes are **slaved to the base signature**.

So the base Wick rotation η_L→η_E flips **precisely** the 3 shift modes,
(6,4)→(9,1). Combined with the 3 base-spatial directions (□→Δ), **one** base Wick
rotation removes **6 of the 7** negative directions; only the conformal mode is
left — the exact input thm:krein-jtrace already handles. **(7,7) →baseWick→ (13,1)
→GHP→ (14,0).**

**2. Exact vacuum factorisation (`lem:vacuum-factorisation`).** At the Pati–Salam
vacuum (ε=I) terms (c)–(e) of `eq:Dirac-5terms` vanish and {γ^μ,γ₅}=0 kills the
(a)–(b) cross term, so **D_Y² = D_X²⊗1 + 1⊗D_F² exactly** (sharpens
`prop:coupled-nogo`). Hence Tr e^{−tD_Y²} = (Tr_X)(Tr_F) and the Seeley–DeWitt
coefficients multiply (Cauchy product). This is the operator shadow of
`Cl(7,7) ≅ Cl(1,3) ⊗̂ Cl(6,4)` (`eq:gamma-decomp`).

## Result delivered — `thm:seven-seven-vacuum-jtrace`
Under (V) vacuum ε=I, (C) compactified internal directions, (S) ultrastatic base
∇e₀=0 (the van den Dungen–Rennie weak-anticommutation / Kaad–Lesch condition):
the compactified physical (7,7) vacuum trace exists as a J-trace and **factorises**
`Tr_J f(D_Y²/Λ²) = Tr_X^E f · Tr_{J,F} f`, with the **same local a₂ₙ** as the
definite case. (S) lifts the base Wick rotation from the coefficients to the value
(Kasparov module, vdD–Rennie) within the static idealisation. The two rotations
(base-Wick on 𝒮∪base, GHP on the conformal mode) act on **orthogonal sectors** and
commute (script 103 Part 4), so the composition is well-defined.

## Numerical/symbolic verification — `scripts/103_seven_seven_vacuum_factorization.py` (19/19)
- **Part 1 (exact):** DeWitt signature (6,4)_L / (9,1)_E; block signatures
  𝒮:(0,3)↔(3,0), 𝒟:(3,1) both, 𝒫:(3,0) both; blocks G-orthogonal; conformal norm
  4(1+4λ) base-independent; threshold λ<−1/4 symbolic.
- **Part 2 (exact γ-algebra + numeric):** {γ^μ,γ₅}=0; D_Y²=p²·1⊗1+1⊗M² with no
  cross term; heat trace factorises for all t.
- **Part 3:** compact negative index finite (rank-1/level); non-compact diverges as
  Λ^{10} (density |λ|^9, dim GL(4)/O(3,1)=10) — the *absolute* (7,7) no-go intact.
- **Part 4 (exact):** conformal eigenvector ∝ η, supported on 𝒟, orthogonal to 𝒮;
  [P_shift, P_conf]=0 and P_shift P_conf=0.

## Honest scope (`rem:seven-seven-bridge-scope`)
- **Absolute non-compact (7,7) untouched.** Drop (C) → |λ|^9 density, negative index
  ~Λ^{10}, not definitizable. `rem:krein-scope`(1) stands verbatim. This bridge is
  about the **compactified vacuum** object the physical trace actually uses.
- **(S) is a frozen-GUT-slice idealisation, not cosmology.** Globally there is
  **no** Euclidean Killing ∂_t (no-boundary regime; predictions table). (S) sharpens
  the standard Wick caveat to the checkable condition ∇e₀=0; it does not remove it,
  so the result is **Layer B**, not Layer A.
- **Off the vacuum** terms (c)–(e) are nonzero but constant-coefficient/finite-rank
  (prop:coupled-nogo), perturbative, no fibre potential/bound states
  (prop:flat-potential) — the factorised trace is the correct background.
- **Not** a first-principles Lorentzian spectral *action*; the a₂ₙ are Layer-A Gilkey.

## Scorecard move (narrow, like WP-1's)
Moves the (7,7)→(13,1) reduction itself from "open" to a **Layer-B theorem at the
vacuum**, so the WP-1 Λ_det/R₃ KK-spectral-sum foundation is now reached **from the
physical signature** (at the vacuum) rather than assuming the Euclideanised starting
point. **Does NOT** close: the absolute non-compact trace; the CC magnitude (Layer
C, tied to the absolute object + relative-det normalisation, not the vacuum KK sum);
the Δ(t) remainder; the ℤ₃ fractional-instanton term. The real cutoff escape remains
the relative/subtracted determinant (`sec:conditional-lambda-det-audit`).

## Residual risks (for a referee)
- (S) ∇e₀=0 is an input (the frozen slice), same status as WP-1's static caveat.
- The vdD–Rennie value-level lift is invoked, not re-proved here; the bridge's *new*
  rigour is the signature reduction + exact vacuum factorisation, which are
  unconditional given (V),(C). The continuation of the *value* keeps the standard
  Layer-B Wick conditionality.
- Off-vacuum control is argued (constant-coefficient perturbation), not a full
  operator-norm bound on the (c)–(e) contributions to the J-trace — a natural
  follow-up (A1 cross-term estimate).
