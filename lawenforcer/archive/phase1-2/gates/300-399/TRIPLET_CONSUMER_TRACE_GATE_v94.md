# The consumer trace: family-twisted η has exactly three committed consumers — the triplet fails all three (v94)

**Gate 384 - 2026-07-30**
**Certificate:** `scripts/384_family_eta_consumer_trace.py` (19/19; exact rationals + Q(ω) + text-state)
**Follows:** gates 382 (T8 localisation) and 383 (Δη = 1)
**Addresses:** `rem:three-dim-irrep-residual` / audit avenue **A5** — the "name the committed consumer" step
**Paper edit:** status bracket added to `rem:three-dim-irrep-residual` (verified by check C9); rebuild follows

---

## The trace

Family-twisted boundary η/index data are consumed at **exactly three
committed sites**, each now located, quoted, and re-derived ab initio:

| # | committed site | consumed identity | ab-initio status |
|---|---|---|---|
| K1 | `rem:two-form-traps` (SC336/two-form chain): three *different* spin^c problems (by `eq:cover-obstruction` no threefold cover of W exists), each with its own bulk **B_a = 1 + η_a/2** | B₀ − B₁ = 2/3 = (η₀−η₁)/2 | η₀−η₁ = 4/3 **exact** (167/144 + 25/144); B₀ = 455/288, B₁ = B₂ = 263/288, ΣB_a = 109/32 |
| K2 | `lem:exact-eta-ledger` + the spin^c/torsion-line apparatus: 𝔰_v = 𝔰₀ ⊗ L_v because **H²(S³/T\*;ℤ) ≅ ℤ₃ has odd order** — the cap problems are enumerated by a *geometric* torsor | ρ(χ_k, χ₀) = −4/3 (vanishing integer part); deck-equivariant η_g(S³/Q₈) = 4/3; covering identity Ση(χ_k) = η(S³/Q₈, **1**) = 13/16 | all three **exact**, including the ω-part cancellation |
| K3 | the \|V_us\| magnitude chain: Galois degeneracy **η(χ₁) = η(χ₂)** ⟹ the gravitational-instanton overlap cancels in the inter-generation ratio ⟹ the calibration-free relation tan θ_d^{12} = 3√(m_e/m_μ) (empirically successful at the ~15% GJ level) | η(χ₁) = η(χ₂) | **identical, exactly** (conjugate characters, real defect) |

Classified **out** as consumers: `rem:vcw-exact-status` (uses the ledger only
"re-derived here as the validation anchor" — Wilson-side machinery), and the
CC/no-boundary chain (consumes the *untwisted* η(D, S³/T\*) = −29/432 —
family-blind).

A pleasant retro-certification: every consumed identity in the committed
text — including the D1-repair number B₀−B₁ = 2/3 and the full
`lem:exact-eta-ledger` — is now re-derived from first principles by the
gate-383/384 machinery.

## What the triplet does to this structure

1. **Integrality (B1/B2).** On the committed per-sector bulks,
   ΣB_a − η_reg/2 = **3** (the committed total index). Substituting the
   triplet's boundary spectrum: ΣB_a − η_trip/2 = 109/32 + 3/32 = **7/2** —
   fails integrality by exactly Δη/2 = 1/2. (Framed trap-aware, per
   `rem:two-form-traps`'s own lesson: this certifies the triplet *cannot
   ride the committed three-sector structure*; it is not by itself a
   free-standing no-go, because a triplet would come with a different bulk
   apparatus — which the committed chain does not contain.)
2. **Spin^c-torsor non-membership (B3).** The committed cap problems are
   enumerated by the geometric torsor H² = ℤ₃ (𝔰_v = 𝔰₀ ⊗ L_v). The
   triplet is not pulled back from the deck quotient (kernel {±1} ⊉ Q₈),
   so it is not an element of the torsor: a triplet family needs a rank-3
   cap apparatus that does not exist in the committed chain.
3. **Severed flavour consumer (A7/K3).** A triplet family has no
   per-character sectors, hence no Galois-degeneracy pair — the committed
   derivation of the calibration-free GST relation (an empirical success)
   loses its premise.

## Adjudication (the honest claim level)

Every family-twist consumer is **family-sector internal**
(character-adjacent), so consumer tracing alone cannot deliver a strictly
character-branch-independent exclusion — that was the finding, and it is
itself informative. What stands, certified:

> **The exclusion of the A4-triplet family is committed-sector-conditional:**
> a triplet family coefficient requires abandoning the committed
> cap/spin^c index apparatus and its downstream flavour consumers
> altogether. Within the committed architecture it is excluded three ways
> (integrality, torsor non-membership, severed consumers).

For a strict independent exclusion, two routes remain, **each sufficient
alone** (they are no longer both necessary):

- a committed **non-family** consumer of the family-twisted boundary
  spectrum (candidate for construction: the wall-anomaly arithmetic of the
  SC238/239 machinery evaluated under family-twist substitution);
- the **cover-pushforward identification** (`rem:cover-route-scope`,
  audit avenue A9).

`rem:three-dim-irrep-residual` now carries a status bracket recording all
of this (gate check C9); the input ledger is unchanged — the residual
remains a residual, sharpened from "open" to committed-sector-conditional.

## A5 arc summary (gates 382–384)

| gate | result |
|---|---|
| 382 (19/19) | substrate exact; fork = 4×[order-4 class] only; survivor list {regular, triplet} complete |
| 383 (14/14) | **Δη = 1 exactly** (double ledger anchor); fork spectrally visible; A5≡A9 collapse branch refuted |
| 384 (19/19) | three consumers found + certified; triplet fails all three; exclusion committed-sector-conditional; two sufficient routes to strictness named |
