# Frontier Phase 1 — Avenue A: the bubble as the shared construction behind the colour bridge

**v94, 2026-06-29.** First push on the programme's last irreducible discrete input — the I3 "two
geometries" bridge (sc.118). New committed script: **153** (17/17). Companion to
`COMPLETION_EXISTENCE_DERIVATION_v94.md` (which derived the completion's *existence*); this attacks
the *identification* that the completion's index counts the physical (fibre-gauge) generations.

> **One-line verdict.** Avenue A is a **reframing + tightening success, not a derivation.** It shows
> the fibre-gauge colour `A₂` and the cohomological `A₂⊂E₈` are a *single* object — the spectral-action
> bubble's exceptional `(−2)`-cycles, read gauge-theoretically vs cohomologically — and it *corrects*
> sc.118: only the rank-2 `A₂` is gauged (it fits in `K`), while `E₆`/`E₈` are cohomology-only, so the
> bridge is the placement of one shared rank-2 object, not the forced coincidence of two rank-8 groups.
> The entire irreducible residual collapses to **one sentence**: *"the enhanced fibre gauge is colour,
> placed in the `E₈` block."* That sentence is Phase 2's target — and it is the part the determinant
> no-go (sc.101/149) blocks from dynamical derivation.

---

## 1. The target

The bridge (I3, sc.118): the colour `SU(3)` of the fibre structure group `K = SU(4)×SU(2)²` (DeWitt
automorphisms of `Sym²(T*X)`, rank 5) is identified with the `A₂⊂E₈` of the K3 cohomology
(`Λ_K3 = E₈(−1)²⊕3H`, rank 22). sc.118 called this an "identification, not a shared construction,"
obstructed by `rank E₆=6, E₈=8 > 5`. Avenue A asks: is there a *shared geometric construction* making
the two `A₂`s one object?

## 2. What script 153 establishes

**(A) One matrix, three readings.** The `A₂` Cartan `[[2,−1],[−1,2]]` is simultaneously:
- `su(3)` Cartan — the **gauge** reading;
- `−`(ALE bubble exceptional intersection form) — the **geometry** reading (two `(−2)`-curves, a chain;
  det 3 = `|ℤ₃|`, McKay `A₂↔ℤ₃`);
- `−`(`Λ_K3` `A₂`-sublattice Gram) — the **cohomology** reading (sc.95/96).

The bubble's `(−2)`-cycles are the single object; the six `(−2)`-classes form the six `A₂` roots.

**(B) Gauge reading via the programme's own mechanism.** The K3 masslessness criterion
(`thm:colour-period-root-summand`): a `(−2)` class `⊥ Σ` is a *massless* fibre-Pati-Salam `W`-boson
(`W`-mass `∝ C·Σ`). With `Σ ⊥ A₂`, the six root cycles give six massless `W`-bosons; `+2` Cartan `=
8 = dim su(3)`. The enhanced gauge `su(3) ⊂ su(4) ⊂ K` (dims `8 ⊂ 15 ⊂ 21`, ranks `2 ⊂ 3 ⊂ 5`).

**(C) The sc.118 obstruction corrected.** Only the rank-2 `A₂` is *gauged* (it fits in `K`, rank
`2 ≤ 5`); `E₆` (rank 6) and `E₈` (rank 8) do **not** fit in `K` and are never claimed to — they are
cohomology-only index data. So the "two geometries" overlap *exactly* in the gauged `A₂`. sc.118's
rank obstruction applies to gauging `E₆`/`E₈` (which the programme never does), not to the `A₂`
identification. **The bridge is the placement of one shared rank-2 object, not a rank-8 coincidence.**

**(D) The shared carrier.** The bubble carries both readings because it is simultaneously (i) a
physical saddle of the metric-bundle spectral action — whose only gauge sector is the fibre `K`, so
enhancement on its collapsed cycles is a `K`-gauge enhancement — and (ii) the ADE cap of the spin^c
index completion (`X̄ = W ∪_M P`, `M=S³/T*`), so its cycles are `H²(K3)` classes.

## 3. What Avenue A does *not* do (the honest limit)

- **It does not derive the masslessness equation itself.** That the *physical* colour gauge boson *is*
  a cohomology `(−2)` root mode is the programme's mechanism (`thm:colour-period-root-summand`), the
  place the bridge lives. Avenue A clarifies its geometric locus (the bubble) and verifies algebraic
  consistency (one matrix, three readings) — it does not derive the equation from the fibre side.
- **It does not select *which* `A₂ ⊂ K` is enhanced (= colour).** That remains the observed-spectrum
  input (sc.148).
- **It does not overturn the determinant no-go.** The saddle does not dynamically prefer the
  enhancement (sc.101/149); enhancement is selected by the chiral-matter requirement, not energetics.

## 4. Net and the Phase 2 target

Avenue A converts the bridge from sc.118's "coincidental isomorphism of two whole geometries"
(obstructed, imposed) into "the placement of a single shared rank-2 object — the bubble's `(−2)`-cycles
— that legitimately lives in both the gauge group `K` and the cohomology `Λ_K3`." The irreducible
residual is sharpened to exactly one sentence:

> **"The enhanced fibre-gauge `A₂ ⊂ K` is colour, placed in the `E₈` block (no-mixing)."**

This is the Phase 2 target. Two routes (mutually exclusive outcomes):
- **(B) non-energetic selection** — does matter-consistency (the fibre `16` and the cohomological
  `27→16` being the *same* matter; uniqueness of `PS ⊂ E₆ ⊂ E₈`) *force* the enhanced rank-2 to be
  colour, without invoking the observed spectrum? (Energetics already fails — sc.101/149.)
- **(C) no-go certification** — prove that *no* principle within the metric-bundle axioms selects which
  rank-2 subgroup enhances, certifying the residual as irreducibly the observed-spectrum input.

Given the determinant no-go, the realistic outcome is (C) with (B) as the upside. Either way, the
bridge is now reduced to a single, sharply-stated proposition.

## 5. Scripts

- `scripts/153_bubble_bridge_shared_construction.py` (17/17) — one-matrix-three-readings; gauge
  reading via the masslessness criterion; sc.118 obstruction corrected (only `A₂` gauged); honest
  residual.
- Builds on: `95/96/99` (lattice `A₂⊂E₈`, no-mixing), `118` (rank obstruction), `148` (which-gauge
  uniqueness given the spectrum), `101/149` (determinant no-go), `152` (completion existence).
