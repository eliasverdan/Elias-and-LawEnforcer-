# The compact spin^c index completion: existence is a theorem, not an input

**v94, 2026-06-29.** Resolves the residual left open by the K3-index reduction
(`K3_INDEX_IMPORT_REDUCTION_v94.md`): *"the existence of the compact spin^c completion (the
'two geometries' bridge) is still an input."* New committed script: **152** (15/15).

> **One-line verdict.** The *existence* of the compact spin^c index completion is a **theorem**
> (`Ω^{spin^c}_3 = 0` + Kronheimer's explicit `E₆` ALE filling), not an input — and a completion is
> *forced* by the requirement of an integer generation count. Its K3-type-ness (`σ=−16`) and index
> (`=3`) are downstream of I3 + standard index theory. The only piece that remains an input is the
> **identification** that this completion's cohomological index *counts the physical generations* —
> the I3 "two geometries" bridge (sc.118), already uniqueness-reduced to the observed spectrum
> (sc.148). **Net: "completion existence" is struck as a separate input; the discrete sector rests on
> exactly one structural identification (I3).**

---

## 1. The residual, split into three claims

The K3-index reduction (sc.151) showed the generation count `3 = (c₁²−σ)/8` is standard index theory
applied to the I3 lattice, leaving one residual: *does a compact spin^c index completion
`X̄ = W ∪_M P_{E₆}` (boundary `M = S³/T*`) actually exist, or is its existence assumed?* This splits
into three logically distinct claims, only one of which is a genuine input:

| Claim | Status |
|---|---|
| **(1)** a compact spin^c filling of `S³/T*` exists | **THEOREM** (`Ω^{spin^c}_3=0`; Kronheimer `E₆` ALE witness) |
| **(2)** the filling is K3-type (`σ=−16`) | **DERIVED** (I3 lattice; Enriques–Kodaira; saddle ALE) |
| **(3)** the completion's index *counts the physical generations* | **INPUT** = the I3 bridge (sc.118), uniqueness-reduced (sc.148) |

---

## 2. Existence is a theorem (script 152, parts A–C)

**(a) Bordism-triviality — `Ω^{spin^c}_3 = 0`.** The third spin^c bordism group vanishes
(`Ω^{spin^c}_* : ℤ, 0, ℤ, 0, ℤ², …`). Hence *every* closed oriented 3-manifold bounds a compact
spin^c 4-manifold. `S³/T*` is no exception: a completion **exists unconditionally**, as a matter of
topology — no input required.

**(b) Explicit witness — Kronheimer.** Constructively, the minimal resolution of `ℂ²/T*` is an ALE
hyper-Kähler 4-manifold `P_{E₆}` with boundary `S³/T*`. Hyper-Kähler ⇒ a parallel spinor ⇒ spin ⇒
spin^c, so `P_{E₆}` is an explicit spin^c filling. Its invariants check out (script 152A): the `E₆`
Cartan is positive definite (so the cap `−E₆` is negative definite, `σ=−6`, `b₂⁺=0`), `det = 3`, so
`H₁(∂) = ℤ₃`, matching `|T*^{ab}| = |T*/Q₈| = 3` (McKay; sc.113) — the boundary is `S³/T*`.

**(c) A completion is forced by integrality.** A closed spin^c 4-manifold has an integer index
(Atiyah–Singer). On the *open* Wilson complement `W`, the bulk index density depends on `c₁²|_W`, which
the boundary does **not** fix (`prop:primitive-boundary-not-square`), and the boundary `ρ`-invariant
contributes a fractional defect (`−ρ/2 = +2/3` per nontrivial sector, `ρ=−4/3`, sc.88). A well-defined
integer generation count therefore *requires* closing the boundary with a spin^c cap, and the `E₆` cap
cancels the fraction exactly (`c₁²|_cap/8 = −2/3`, cap-transparency, sc.89): `−2/3 + 2/3 = 0`. So a
completion is **both forced** (for an integer count) **and guaranteed to exist** (bordism).

---

## 3. K3-type and index = 3 are downstream (part D)

Given a completion, its being K3 is not a further input: `H²(X̄) = Λ_K3` is the I3 lattice (sc.151), and
a compact, simply-connected, Ricci-flat Kähler surface is K3 (Enriques–Kodaira — tori have `π₁=ℤ⁴`,
Enriques `π₁=ℤ₂`, bi-elliptic infinite `π₁`); the saddle bubbles are Ricci-flat hyper-Kähler ALE
(Kronheimer/BKN). Then `σ(K3) = −16` and the spin^c index `(c₁²−σ)/8 = (8+16)/8 = 3` (sc.151).

---

## 4. What genuinely remains: the I3 identification

The one input that survives is claim (3): that the *cohomological* index of the completion **counts the
physical generations** — i.e., that the fibre-gauge chiral content of the metric-bundle theory is
enumerated by the spin^c index of the K3-type internal completion. This is the I3 "two geometries"
bridge: gauge arises from the fibre structure group `K` (rank 5), the completion's `E₈/3H` lattice from
its `H²` (rank 22); a rank obstruction makes them necessarily distinct objects, so the identification
is not a shared construction (sc.118). It is **not derived from nothing** — closing it would require an
F-theory-style architecture where gauge arises *from* the internal ADE singularities, a different
theory. But it is **uniqueness-reduced** to the observed `SU(3)` + 3 chiral generations (sc.148): I3 is
the unique placement consistent with the observed spectrum, equivalently it *is* the chiral-matter
input.

---

## 5. Final status

| Object | Status |
|---|---|
| existence of the compact spin^c completion | **THEOREM** (was: input) — `Ω^{spin^c}_3=0` + Kronheimer |
| completion forced for integer generation count | DERIVED — integrality + boundary `ρ`, cap-transparency (sc.89) |
| K3-type, `σ=−16`, index `=3` | DERIVED — I3 lattice + Enriques–Kodaira + standard index theory (sc.151) |
| index *counts the physical generations* | INPUT — the single I3 bridge (sc.118), reduced to the spectrum (sc.148) |

**Net.** "The completion exists" is no longer a separate assumption — it is a topological theorem, and
a completion is forced by an integer generation count. Combined with the I3 result (sc.148) and the
K3-index reduction (sc.151), the **discrete sector of the programme now rests on exactly one structural
identification** (I3 = the observed `SU(3)` + 3 generations geometrised as colour `A₂⊂E₈`); the entire
remainder — topology, Wilson line, generation count, the completion's existence, its K3-type-ness,
`σ=−16`, and the index `=3` — is theorem or derivation. This is the honest floor: a from-nothing
derivation of the bridge itself is blocked by the "two geometries" rank obstruction (sc.118) and would
require a different architecture.

---

## 6. Feedback into the paper (recommended edits)

1. **Honest-scope §(ii) (the K3-index input).** Replace "the genuinely imported content reduces to the
   existence of a compact spin^c completion" with: *the existence is a theorem* (`Ω^{spin^c}_3=0`;
   Kronheimer `E₆` ALE), forced by integer-generation-count; the only residual is the I3 identification
   (the completion's index counts the physical generations), uniqueness-reduced to the spectrum (sc.152).
2. **`K3_INDEX_IMPORT_REDUCTION_v94.md` §4–5.** Update the residual: existence is now derived (sc.152),
   not "still an input."
3. **`ADE_INPUT_DECOMPOSITION.md` Update 4 / final floor.** Note that completion-existence is a theorem
   (bordism + Kronheimer); the floor is the single I3 bridge.
4. **Zenodo / README honest-scope.** Replace "what remains an input is only the existence of that compact
   completion" with: the existence is a theorem; the single residual is the I3 identification.
5. **Stocktake I5 / Tier-2.** Strike "existence of a compact spin^c completion" as an input; it is a
   theorem (sc.152). The discrete sector rests on the single I3 identification.

---

## 7. Scripts (committed, passing)

- `scripts/152_completion_existence_derivation.py` (15/15) — `Ω^{spin^c}_3=0`; explicit `E₆` ALE
  filling of `S³/T*`; integrality-forcing; K3-type/index downstream; reduction ledger.
- Builds on: `88` (`ρ`-ledger), `89` (cap-transparency), `113` (`T*/Q₈=ℤ₃`), `148` (I3 uniqueness),
  `151` (K3-index reduction).
