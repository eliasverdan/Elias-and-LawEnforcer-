# n_gen = 3 derived internally: transparency universality + the internal lattice scan

**v94, 2026-07-14 (part 2; same-day follow-up to
`TOPOLOGICAL_SELECTION_INTERNAL_ADMISSIBILITY_v94.md`).** New committed script: **230**
(38/38). Numbering: the 22x block belongs to the parallel (7,7) signature session; this
topology lane uses 230+.

> **One-line verdict.** The transparency probe returns an honest negative — cap
> APS-transparency is *universal* (it is the boundary-defect = discriminant-form identity,
> valid for every ADE cap) and selects nothing — but the redirected attack lands a stronger
> result: re-running the sc.148 total-singularity scan with the **internal parity selector
> (sc.221) in place of the observational disc(cap) = 3 (= the generation count)** still
> yields the unique survivor **G = E₈, cap = E₆**. Hence disc(E₆) = 3, deck = Z₃, boundary
> = S³/T*, and **n_gen = 3 is derived rather than input** on this route. The observational
> core of the selection chain shrinks from {SU(3) + 3 generations + SM breaking +
> unification} to **{SU(3) geometrised + ≥ 1 chiral generation}**.

---

## 1. Part A — cap transparency is universal (the honest negative)

The sc.221 report (§6, item 2) hoped A-type caps would *fail* APS transparency, killing
the lens branch spectrally. They do not. Exactly (script 230, T1–T9):

- Lens Dirac η closed form: η(χ_k) on L(p,1) = (p²−1)/(6p) − k(p−k)/p (numerically
  witnessed against the defect sum for p ≤ 13; exact at p = 3).
- Reduced defect ρ_k = −k(p−k)/p **equals the minimal glue-vector norm**
  w_k² = −(C⁻¹)_{kk} of the A_{p−1} cap, for every sector and every p.
- T*/E₆ anchor: the full deck ledger recomputed exactly (η = 167/144, −25/144, −25/144),
  ρ = −4/3 = the E₆ 27-weight norm (C⁻¹)₁₁ = 4/3.

So the per-sector transparency sum v_k²/2 − ρ_k/2 = 0 **identically across the verified
family — every A_{p−1} cap (p ≤ 13, the whole lens branch of interest) and E₆/T***:
`lem:E6-APS-transparency` is the T*/E₆ instance of the boundary-defect = discriminant-form
identity. (D-type caps are killed upstream by K1/parity and are not claimed.) Transparency
certifies consistent sector bookkeeping on both branches it was hoped to separate — and
therefore discriminates nothing. The selection burden falls entirely on the lattice
conditions (Parts B/C).

## 2. Part B — inside E₈ the cap is E₆, parameter-free

- E₈ contains exactly **1120** root-generated A₂ subsystems, and **every one** has exactly
  72 orthogonal roots (T11/T12: complement constancy — no placement dependence).
- The complement's simple system has Gram determinant 3 = disc(E₆); since the saturated
  complement of A₂ in unimodular E₈ must have disc 3, the complement lattice **is** the E₆
  root lattice — no overlattice, no deficit (T13/T14).
- Corollary: the abstract rank-6 candidate A₂³ (disc 27; passes glue 3·27 = 9² and parity)
  is an index-3 *sublattice* of E₆ and never occurs as a complement — excluded by
  saturation, not by fiat (T15).

Given colour geometrised as a root A₂ in the E₈(−1) summand, **cap = E₆ needs no disc-3
input, no energetics, and no placement choice.**

## 3. Part C — the internal total-singularity scan

sc.148's enumeration re-run over every simple ADE total G (rank ≤ 8, the E₈-summand
bound), with explicit root systems and complement-constancy verified inside each G, under:

| | condition | status |
|---|---|---|
| K1 | cap is pure ADE (no rank-1 leftover) — Kronheimer: non-ADE summands admit no crepant ALE cap | internal |
| K2 | glue integrality: [G : A₂⊕cap]² = 3·disc(cap)/disc(G) a perfect integer square (Nikulin) | internal |
| K3 | **disc(cap) = \|Ab(Γ_cap)\| odd** — the sc.221 definability selector | internal (conditional) |
| K4 | single cap block = connected boundary link S³/Γ | premise (b), existing input |

Scan result (T16–T25):

| G | cap | disc | glue² | killed by |
|---|---|---|---|---|
| A₂ | none (degenerate) | — | — | ≥ 1 generation (no glue classes ⟹ zero index; sc.95) |
| A₃–A₈ | A_{n−3} ⊕ ℤ | — | — | **K1** (non-root rank-1 leftover) |
| D₄–D₈ | D_{n−3} ⊕ ℤ | — | — | **K1** |
| E₆ | A₂+A₂ | 9 | 9 | **K4** (disconnected link; parity passes!) |
| E₇ | A₅ | 6 | **9 (integral!)** | **K3 parity ALONE** |
| **E₈** | **E₆** | **3** | 9 | **survives all** |

The provenance is non-redundant: each condition does irreplaceable work, and — the key
point — **E₇ was previously eliminated by disc ≠ 3, i.e. by the generation count; it is
now eliminated by the internal selector**. The count has been removed from the inputs of
this route.

Rank-6 cross-check (T26): the would-be caps of odd-lens spatial links have no admissible
placement inside E₈ — A₆ (3·7 = 21) and A₄+A₂ (45) fail glue integrality; A₅+A₁,
A₂+4A₁, D₄+A₂ pass glue but carry even disc (parity kill). **Within the E₈-summand
architecture the lens branch dies internally**; the Hosotani/SU(5) appendix remains the
general-spatial-topology argument outside that architecture, now corroborated.

## 4. Part D — consequence: n_gen = 3 derived; the new input ledger

Chain: cap = E₆ forced (Parts B/C) ⟹ disc(E₆) = 3 = |Ab(T*)| = |Z₃| (McKay; SNF
recomputation) ⟹ boundary S³/T*, deck Z₃ ⟹ sector triple (`thm:regular-z3-k3`) ⟹
**n_gen = 3 = disc(E₆)**, with no generation-count input and no Hosotani/SU(5) step.

Three concordant routes now reach E₆/Z₃:
(i) Step-22 Hosotani/SU(5) — observational dynamics;
(ii) sc.148 disc-3 — observational count;
(iii) **this internal route — parity + glue + Kronheimer + premise (b).**

**Honest caveats (T36–T38):**
1. The masslessness/geometrisation face of I3 (colour boson = cohomology (−2) mode) is
   untouched — the scan runs *inside* the architecture that face defines; the sc.118/153
   wall stands. "Colour SU(3) geometrised" remains the observational core.
2. K3 (parity) inherits sc.221's conditional status: the 13D tangential blocks are
   unwritten, and per the parallel session's sc.224 correction the sc.216–223 endpoint
   machinery lives on the compact-quotient/compact-resolvent branch. Note the boundary
   towers the selector actually runs on (S³/Γ) are compact — exactly that branch — but the
   full-bundle promotion is pending there. Routes (i)/(ii) stand as non-conditional
   corroboration of the same endpoint.
3. The ≥ 1-generation atom (kills A₂-total/no-glue mixing, sc.95) is the weakest
   observational input in the chain and is named explicitly.
4. K4 is invoked **only** as connectedness of the boundary link (premise (b)) — a
   deliberate reduction of sc.100/148's "zero residual gauge / single block" condition to
   an existing premise. The internal extension of the sc.100 masslessness audit to
   multi-block caps remains an open sub-item (moot for the scan: E₆-total is its only
   client).

## 5. Proposed manuscript propagation (NOT applied — .tex shared with the parallel session)

1. A remark near `rem:bridge-irreducible` / the sc.148 material recording route (iii) and
   the shrunken input ledger (count removed from the selection chain).
2. A note in `app:topo-selection` that the E₇ and even-lens eliminations now have an
   internal (definability) route, and that transparency universality (Part A) is the
   general form of `lem:E6-APS-transparency`.
3. Optionally: upgrade the "three chiral generations as input" honesty language (e.g. the
   Layer-3(c) discussion in `ADE_INPUT_DECOMPOSITION.md`) to "≥ 1 chiral generation as
   input; the count 3 derived by three concordant routes".

## 6. Scripts

- `scripts/230_internal_lattice_selection_ngen.py` (38/38) — lens η closed form + exact
  ρ_k = w_k² transparency universality (p ≤ 13 + T* exact requote); E₈ 240-root system,
  1120 A₂ subsystems, complement constancy + saturation; full explicit-root-system scan of
  13 totals with kill provenance; n_gen chain + guards.
- Builds on: 221 (parity selector), 218 (endpoint identity), 148 (scan design), 100/95
  (cap conditions), 91–96 (sector triple), 88/189 (η anchors), `thm:regular-z3-k3`,
  `thm:colour-period-root-summand`, `app:topo-selection`.
