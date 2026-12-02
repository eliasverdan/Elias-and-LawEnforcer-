> # ⚠ PARTLY STALE — §4 SUPERSEDED 2026-08-09 (gates 522, 528)
>
> **The enumeration in §1 stands. The input ledger in §4 does not.**
>
> §4 lists "the geometrisation identification (some unbroken factor is realized
> as collapsed (−2)-cycles — I3's masslessness face)" as **the one irreducible
> identification**. That entry is gone. The RA decision of 2026-07-26 made the
> carrier `G_geom` **unavailable and not adopted**
> (`rem:E6-not-E8-contraction`, `rem:bridge-irreducible`): collapsing the colour
> `A₂` alongside the cap `E₆` forces the full `E₈` contraction, link `S³/2I`
> with `H₁ = 0`, destroying the `S³/T*` boundary. **Colour is realised in the
> fibre/Wilson sector.** There is no geometrisation input to be irreducible.
>
> The monolith records this at `rem:internal-selection-arc`(iii) in the paper's
> own words: calling the enumerated `A₂` the geometrised physical `SU(3)`
> *"would require the carrier `G_geom`, which this paper does not assume; the
> enumeration itself is unaffected."*
>
> **What stands, and it is the valuable part:** the exhaustive scan of all
> 1,196,350 root subsystems, the 1,120 pure-`A₂` survivors each with complement
> `E₆`, complement constancy, the forced deck `Z₃`, the forced boundary
> `S³/T*`, and the `A₄`/`Z₅` near-miss killed by the Layer-A fibre bound. Gate
> 528 confirms the `E₆` cap follows colour-free from {Kronheimer, Nikulin glue,
> parity, premise (b)} — so the conclusion survives the removal of the
> identification that §4 thought it needed.

# The colour bootstrap: SU(3), E₆, Z₃, S³/T* as the unique fixed point

**v94, 2026-07-14 (part 3 of the topological-selection arc; follows
`TOPOLOGICAL_SELECTION_INTERNAL_ADMISSIBILITY_v94.md` (sc.221) and
`TOPOLOGICAL_SELECTION_NGEN_INTERNAL_v94.md` (sc.230)).** New committed script: **231**
(30/30). Topology lane = 230+ block; 22x = parallel (7,7) session.

> **UPGRADE (same day, sc.232, 32/32 — see `TOPOLOGICAL_SELECTION_R_DERIVATION_v94.md`):**
> the r > 4/3 conditional in §3/§4 below is RESOLVED, not by clearing it (the committed
> towers give r = 25/106 < 4/3 — within the lens proxy the SM is *not* the energetic
> minimum) but by dissolving it: on the actual S³/T* the functional is **parameter-free**
> (T*-equivariant kernels e_s = 7/9, e_v = −2/9) and the SM Wilson class is the **strict
> global minimum among non-trivial sectors** (527 vs 536 next). The fixed-point loop's
> dynamical leg closes without any r threshold; the Layer-B r-datum row in §4's input
> ledger is retired and replaced by the committed-orientation dependence (anchored by the
> verified D_CW < 1 chain).

> **One-line verdict.** An exhaustive enumeration of **1,196,350** root subsystems — every
> placement, every Weyl orbit, of every type gaugeable in the derived Pati–Salam fibre
> K = SU(4)×SU(2)_L×SU(2)_R — shows that **exactly 1120 satisfy the architecture's
> consistency conditions, and they are precisely the pure-A₂ (SU(3)) placements, all with
> cap E₆.** Combined with the Hosotani leg recomputed exactly (r* = 4/3; n₁₆ band {2,3}
> containing the *derived* n₁₆ = 3), the discrete sector
> {colour = SU(3), cap = E₆, deck = Z₃, boundary = S³/T*, n_gen = 3, SM Wilson line}
> is the **unique fixed point** of {architecture + premise (b) + ≥ 1 chiral generation +
> internal selectors + Hosotani dynamics}. **Colour itself moves from input to output.**

---

## 1. The scan (T1–T15)

The gaugeable type list is *derived*, not chosen: sub-root-systems of K's root system
A₃⊕A₁⊕A₁ give exactly ten types (T2/T3). For each, **all** subsystems of E₈ were
enumerated (brute force = all orbits included) and their orthogonal complements analysed:

| placed factor | # subsystems | complement (all orbits) | verdict |
|---|---|---|---|
| A₁ | 120 | E₇ (126 roots) | even disc 2 |
| 2A₁ | 3,780 | D₆ (60) | even 4 |
| 3A₁ | 37,800 | D₄+A₁ (26) | even, multi-block |
| 4A₁ | 122,850 | 4A₁ (8) / D₄ (24) — two orbits | even both |
| **A₂** | **1,120** | **E₆ (72) — every orbit** | **odd 3, single, no leftover ✓** |
| A₂+A₁ | 40,320 | A₅ (30) | even 6 |
| A₂+2A₁ | 302,400 | A₃ + ℤ (12) | leftover |
| A₃ | 7,560 | D₅ (40) | even 4 |
| A₃+A₁ | 151,200 | A₃+A₁ (14) | even, multi |
| A₃+2A₁ | 529,200 | 2A₁+ℤ (4) / A₃ (12) — two orbits | leftover / even |

**Total: 1,196,350 placements; 1,120 candidates; all of them A₂ → E₆.** The verdict logic
is airtight against count collisions (the (6,42) A₆-vs-D₅+A₁ ambiguity is resolved by full
component analysis whenever a candidate signature fires).

## 2. Consequences (T16–T20)

- **Deck forced:** the achievable {single-block, odd-disc, no-leftover} cap disc set is
  {3} ⟹ deck = Z₃. No rival deck order is *realizable at all*, for any vacuum, on any
  topology — this subsumes the topology-elimination burden previously carried by the
  Hosotani/SU(5) scan.
- **Boundary forced:** no gaugeable placement has cap A₂ (an N = 6 complement never occurs,
  automatically: gaugeable rank ≤ 5 ⟹ complement rank ≥ 3), so the cap is E₆ and the
  boundary is **S³/T***, not the lens L(3,1). The lens-vs-T* residue closes.
- **The A₄ near-miss (T18):** an A₄ chain in E₈ has complement A₄ — disc 5, odd, single
  block, no leftover. A Z₅ deck **would** be admissible if SU(5) were gaugeable. It is
  excluded exactly because A₄ is not a sub-root-system of A₃⊕A₁⊕A₁: **the Layer-A
  Pati–Salam kinematic core is load-bearing for the deck selection.** (This is the
  sharpest internal answer to "why 3 and not 5".)
- **Colour is an output:** given that *some* unbroken sub-factor of K is geometrised (the
  architecture premise) and ≥ 1 chiral generation exists (glue classes must exist), the
  geometrised factor must be SU(3) — and the vacuum must retain an unbroken SU(3) to
  supply it. With sc.230: disc(E₆) = 3 ⟹ n_gen = 3.

## 3. The Hosotani fixed-point leg (T21–T26)

Recomputed from scratch in exact ℚ(ω) arithmetic (no floats): the 20 flat configurations
of `app:topo-selection` on L(3,1); the SM Wilson line's commutant structure; the exact
LR-mirror **and** charge-conjugate degeneracies (`thm:LR-exact`). With the **derived**
field content n₁₆ = 3 (sc.230/121), n₄₅ = 2:

- SM is the strict global minimum among non-trivial configs (modulo the exact
  degeneracies) precisely for **r > r\* = 4/3** — the appendix's r_min "1.33" is exactly
  4/3, and the window has no upper bound.
- The appendix's working band is reproduced exactly: stabilisation holds for
  n₁₆ ∈ {2,3} and fails for {1,4,5,6}. **The derived n₁₆ = 3 lies inside the band.**

So the loop closes: topology (T*) ⟹ deck Z₃ ⟹ cap E₆ ⟹ n₁₆ = 3 ⟹ the SM Wilson line is
Hosotani-stable on that topology ⟹ unbroken SU(3) ⟹ the geometrised A₂ the scan demands.
Every arrow is now theorem, exhaustive scan, or exact computation — given the inputs below.

## 4. The final input ledger for the discrete sector

| Input | Status |
|---|---|
| Kinematic core (metric bundle → PS fibre K, chiral 16) | Layer-A theorem |
| Premise (b): 4d-ness + finite Wilson group + connected link | existing benign premise |
| **The geometrisation identification** (some unbroken factor is realized as collapsed (−2)-cycles — I3's masslessness face) | **the one irreducible identification** (sc.118/153 wall, untouched) |
| ≥ 1 chiral generation exists | weakest observational atom |
| r > 4/3 (heat-kernel ratio) | Layer-B datum (appendix status, not derived here) |
| Parity selector (sc.221) | internal, conditional on 13D blocks / compact-resolvent branch |

**Outputs (all of these were inputs or observational anchors at some earlier stage):**
colour = SU(3); cap = E₆; deck = Z₃; boundary = S³/T*; K3-type completion, σ = −16,
index 3 (sc.151/152); n_gen = 3; SM Wilson breaking pattern. The observed SU(3) and the
observed generation count are now **cross-checks**.

This is the answer to "are K3/Z₃ forced": **forced as the unique fixed point of the
theory's own consistency and dynamics, given its single realization identification.**
What remains is not a selection freedom — it is one axiom-shaped identification plus one
Layer-B threshold, each sharply named.

## 5. Honesty notes (T27–T30)

1. The trivial (unbroken PS) vacuum is outside the scan by premise (b); the manuscript's
   `rem:trivial-vacuum` remains the standing treatment.
2. r > 4/3 is not derived here; what is new is that the *field content* entering the
   stability condition is derived. (Deriving r from the committed heat-kernel coefficients
   would fully close the dynamical leg — candidate follow-up.)
3. The parity leg is conditional (sc.221 caveats, incl. the sc.224 compact-resolvent
   note); the Kronheimer/glue/connectedness legs and the entire lattice scan are
   unconditional; the Hosotani leg is exact given r > 4/3.
4. Nothing here contradicts sc.155 (subgroup distinctness) or revives the retracted
   single-problem refinement; the scan forces the *type* of the geometrised factor, given
   that geometrisation occurs.

## 6. Proposed manuscript propagation (NOT applied — .tex shared with the parallel session)

1. A "colour bootstrap" remark (likely after `rem:bridge-irreducible` or in
   `app:topo-selection`): the exhaustive-placement theorem + the fixed-point closure +
   the new input ledger (§4).
2. `app:topo-selection` upgrade note: r_min = 4/3 exact; the n₁₆ ∈ {2,3} band now closed
   by the derived n₁₆ = 3; the topology-elimination burden of the lens scan largely
   subsumed by the placement theorem.
3. Abstract/scope-paragraph candidate sentence: "the colour group, the generation number,
   and the compactification topology are outputs of a single fixed-point condition; the
   observed SU(3) and n_gen = 3 function as cross-checks."

## 7. Scripts

- `scripts/231_colour_bootstrap_fixed_point.py` (30/30) — E₈ machinery with bitmask
  orthogonality; gaugeable types derived from K; exhaustive 1.2M-subsystem scan with
  two-tier verdict; A₄ near-miss; exact ℚ(ω) Hosotani scan (20 configs, r* = 4/3, n₁₆
  band); guards.
- Builds on: 230 (internal scan, n_gen), 221 (parity selector), 148 (placement
  uniqueness), 121 (count chain), 117 (Wilson canonicity), `app:topo-selection`
  (Hosotani apparatus), `thm:LR-exact`, `rem:trivial-vacuum`, sc.95 (no-glue kill).
