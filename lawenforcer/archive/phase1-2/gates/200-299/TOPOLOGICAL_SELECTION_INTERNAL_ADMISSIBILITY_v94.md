# Topological selection revisited: internal admissibility, v+c fusion, pump rigidity

**v94, 2026-07-14.** New committed script: **221** (43/43; the number 220 was taken by the
concurrent DtN-mismatch session minutes earlier). Follows the FRONTIER arc
(`FRONTIER_AVENUE_A/B/phase2b`, sc.153–155) and uses the new (7,7) machinery (sc.199–218).

> **PART 2 (same day, sc.230):** §6 item 2 executed — outcome in
> `TOPOLOGICAL_SELECTION_NGEN_INTERNAL_v94.md`. Transparency is universal (probe negative),
> but the internal lattice scan (parity + glue + Kronheimer + premise (b)) forces E₈/E₆
> uniquely ⟹ **n_gen = 3 derived without the generation-count input**.

> **One-line verdict.** Full forcing of the K3/Z₃ discrete structure remains blocked — the
> certified walls (sc.118/149/150/155) stand — but the post-no-go machinery yields three
> model-level results that reshape the selection problem: **(1)** the even-abelianization
> half of the Wolf elimination is now **internal** (Lorentzian definability, no SM-commutant
> input), with T* the unique non-abelian survivor and its Wilson quotient **forced** to be
> Z₃; **(2)** deck shift and gauge-centre shift are **spectrally fused** (v+c) on every
> physical boundary probe — the positive complement to the sc.155 distinctness no-go;
> **(3)** the factor |Z₃| in the generation count 3 = |Z₃|×1 is **pump-rigid** (spectral,
> completion-free), isolating the residual lattice atom to a single per-sector integer.

---

## 1. What "prove K3/Z₃ forced" decomposes into (status map)

| Face | Current status | Changed today? |
|---|---|---|
| (a) Deck group Γ = T* among space forms | forced by observed SM commutant + Hosotani + SU(5) (`app:topo-selection`) | **Partly internalized** (§2): even-\|Ab\| groups now killed by definability alone |
| (b) K3-type, σ=−16, index 3 | theorems downstream of the I3 lattice (sc.151/152) | no |
| (c) Deck Z₃ vs gauge-centre Z₃ | distinct subgroups of E₆ (sc.155 no-go); physical identification = I3 | **Complemented** (§3): fused at spectrum level |
| (d) Count 3 = one mode per deck sector | sector-triple lattice identities (thm:regular-z3-k3) | **Sharpened** (§4): \|Z₃\| factor pump-rigid |
| (e) Enhancement dictionary (colour masslessness ⟺ collapsed A₂ cycles) | the irreducible wall (sc.118/153) | **no — untouched** |
| (f) Completion selection (enhanced vs smooth) | non-dynamical (rem:no-rolling-modulus); nucleation = Layer-C | no |

## 2. Internal admissibility selector (T1–T11)

The manuscript's own mechanism for a definable causal determinant along Wick paths is
**conjugate-sector crossing pairing** (`prop:E6-eta-spectral-flow-pairing`, sc.218: exact
APS at both endpoints ⟺ sf = 0; the E₆ family passes because non-trivial deck sectors
occur in conjugate pairs and the trivial sector is gapped). Script 221 turns this into a
**selector on the topology**:

- A real non-trivial deck character is its own conjugate: the cross-sector mechanism is
  unavailable, and a real sector of odd multiplicity with sector-preserving anticommuting
  C (C²=+1) is **permanently pinned** (imaginary-antisymmetric odd-dimensional block has
  det ≡ 0) — exact-APS endpoint invertibility fails structurally (T6/T7).
- Hence the **structural (path-independent) definability certificate exists iff every
  non-trivial Wilson/deck character is complex ⟺ |Γ^ab| is odd**.
- Applied to the complete finite-subgroup-of-SU(2) list (ADE; Γ⊂SU(2) is itself derived,
  `thm:bubble-bps-hyperkahler`), with abelianizations computed by exact Smith normal form
  from the ⟨p,q,r⟩ presentations **and** cross-checked by explicit quaternion construction
  (Q8, T* rational; O* over ℚ(√2); commutator subgroups by brute force):

  | Γ | Γ^ab | internal verdict |
  |---|---|---|
  | Z_n, n odd ≥ 3 | Z_n | **survives** |
  | Z_n, n even | Z_n (has order-2 char) | killed |
  | D*₄ₙ | Z₂×Z₂ (n even) / Z₄ (n odd) | killed |
  | O* | Z₂ | killed |
  | I* | 1 | no Wilson sector (killed by premise (b)) |
  | **T\*** | **Z₃** | **survives — unique non-abelian** |

**Comparison with `cor:wolf-elimination`:** the observational route (SM commutant,
`thm:ab-obstruction`) kills {Z₂, Z₄, D*, O*, I*}; the internal route kills the same list
**without any SM input**, and is strictly sharper on even-n-with-odd-factor lens spaces
(Z₆, Z₁₀, Z₁₂, Z₁₄ — observationally kept-then-factored-through-Z₃, internally
uncertified). T* is the unique non-abelian survivor and its Wilson quotient is **forced**:
Ab(T*) = Z₃, the minimal admissible group.

**Honest scope:** the selector is necessary, not sufficient — odd lens spaces Z₅, Z₇, …
survive internally and are eliminated only by the Hosotani-stability/SU(5) steps of
`app:topo-selection`, which remain anchored to the observed SM Wilson line. And the
certificate criterion inherits sc.217/218's caveat: the full 13D tangential blocks are
unwritten, so this is model-level/conditional.

## 3. v+c spectral fusion (T12–T18)

`prop:character-confinement` states the Wilson twist multiplies the gauge-charge-c
component of every boundary mode by ω^(v+c). Script 221 verifies this at **full
multiplicity level** on the exact S³/T* tower (sc.210 machinery, Chebyshev characters,
exact rationals): all nine (deck twist v, gauge charge c) towers collapse to the three
fused towers m₍ᵥ₊c₎ mod 3; the s=0 tower reproduces the committed degeneracies
(2,0,0,0,0,6,8) of `thm:y14-schur-heat-kernel`; covering identity Σₛ mₛ = m_Q8; conjugate
sectors have equal towers.

**Reading.** This is the positive complement to the sc.155 no-go: the two Z₃'s are
genuinely distinct subgroups of the (ungauged, cohomology-only) E₆ — but **no physical
boundary spectral probe can separate them**: deck shift and gauge-centre shift are the
same operation on the physical spectrum, as a theorem. I3 is thereby reframed: it does not
identify two independently observable objects (which would demand a forcing mechanism);
it fixes the bookkeeping of a pair that physics only ever sees fused.

## 4. Deck-pump rigidity (T19–T24)

Gap census on the fused towers: trivial sector gap 3/2; twisted sectors start at level
k=3, gap **9/2**. A deck-interpolation family D_t = D + (t/3)c(κ) has model perturbation
norm ≤ 1/3 < 3/2, so no eigenvalue path reaches zero (Weyl bound + numeric witness):
**sf = 0** along any deck-twist interpolation. By the endpoint-defect identity (sc.218,
sf = δ₀ − δ₁), the three deck-sector APS problems carry **equal index**. Hence in

  ind_K3 = 3 = |Z₃| × 1,

the **|Z₃| factor is pump-rigid** — a spectral, completion-free statement — and the
residual lattice atom is the *single* per-sector integer 1 (the u² = −2 mixed-root norm of
`thm:regular-z3-k3`). Cross-check: per-sector cap APS-transparency (2v)²/8 = −2/3,
−ρ/2 = +2/3, sum 0 mod ℤ (sc.189 anchors).

## 5. The honest floor after this session

Unchanged and still irreducible:
1. **The enhancement-dictionary face of I3** — physical colour boson = cohomology (−2)
   mode (the masslessness equation). This is the sc.118/153 wall; nothing here touches it.
2. **The per-sector integer 1** — the u²=−2 root-norm selection (lattice atom).
3. **The observational step** — among internally admissible topologies, the Hosotani/SU(5)
   selection of Z₃-physics uses the observed SM Wilson line.
4. **Layer-C** — completion nucleation/measure (rem:no-rolling-modulus caveat) and the 13D
   tangential promotion (WP-7.7A remainder).

What moved: the selection problem now has a **two-stage structure** — an internal
Lorentzian-definability stage (odd-|Ab|: kills half the classification with no observed
input, forces Z₃ as T*'s Wilson quotient) followed by a sharply-named observational stage.
And the I3 bridge, while still an input, is tighter on both sides: its two Z₃'s are
spectrally inseparable (§3) and the Z₃-ness of the generation count is completion-free (§4).

## 6. Suggested next steps

1. **Write the conformal/fibre-spin tangential blocks** (already sc.218's remaining item).
   This would simultaneously (i) settle the full-bundle endpoint test and (ii) promote the
   §2 selector from model-level to operator-level — one computation, two payoffs.
2. **Probe the odd-lens elimination internally:** the A-type caps of Z₅, Z₇, … differ from
   E₆ in cap-index transparency and residual-gauge content (sc.100/148 currently reach this
   via disc(cap)=3 = observed generations). Check whether cap APS-transparency (the exact
   −2/3 + 2/3 = 0 cancellation, which IS internal) fails for A-type caps — if it does, the
   lens branch dies internally and Γ = T* is forced modulo only the SM-target step.
3. **Manuscript remark (author's call, NOT applied):** a remark after
   `rem:bridge-irreducible` recording (a) the internal admissibility selector and its
   relation to `cor:wolf-elimination`, (b) the v+c fusion reading of the two-Z₃ residual,
   (c) pump rigidity of the |Z₃| factor. Draft available on request; consistent with the
   FRONTIER precedent, no bridge-related prose was edited unilaterally.

## 7. Scripts

- `scripts/221_internal_admissibility_topology_selector.py` (43/43) — SNF abelianizations
  of the full ADE list + quaternion cross-checks (Q8/T*/O*); character-reality census;
  selector + comparison with cor:wolf-elimination; three sector-class operator witnesses;
  exact S³/T* fused towers (v+c); committed-degeneracy reproduction; gap census; pump
  rigidity; honesty guards.
- Builds on: 218 (endpoint-defect identity), 210 (counting law), 189 (η anchors), 155
  (no-go respected), 152/151 (completion/index reduction), 148 (locus uniqueness), 88
  (η-ledger), `prop:character-confinement`, `prop:E6-eta-spectral-flow-pairing`,
  `thm:bubble-bps-hyperkahler`, `app:topo-selection`.
