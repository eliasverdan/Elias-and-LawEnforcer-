# WP-5 — A2-embedding classification (Lemma B closed; Lemma A sharpened)

**Date:** 2026-06-24
**Status:** Lemma B (the classification) is **CLOSED** via Nikulin's primitive-embedding
theorem. Lemma A (no-mixing forced by the saddle) is **sharpened** from a lattice
question to a purely geometric one — not closed (and the synthesis rated it "may not be
closable"). Paper compiles clean (346 pp, 0 undefined refs/cites/errors).

## The result (Lemma B)
**The primitive colour-A2(−1) embedding into the K3 lattice `Λ_K3 = E8(−1)²⊕3H` is
UNIQUE up to isometry** (Nikulin Thm 1.14.4). Verified in
`scripts/96_a2_embedding_uniqueness.py` (14/14 PASS):
- Conditions: `l1>n1` (3>0), `l2>n2` (19>2), `l1+l2−n1−n2 ≥ ℓ(A_S)+2` (20≥3). ✓
- Complement `T = A2⊥` forced: signature **(3,17)**, discriminant **Z₃** (the Wilson
  group), contains **E6** — all embedding-independent.
- Unique in genus by Cor 1.13.3 (rank 20 ≥ 2+ℓ).

## Why this matters — refutes the audit's GEN3/WILSON objection
The audit (P04) and the paper's own `rem:root-summand-hypothesis` worried that "a
different primitive A2 embedding class" might have a non-E6 complement (the program's
`04_lattice_A2_counterexample.py` exhibits an A2 in `2H` with a non-E6 *local*
complement). **Nikulin uniqueness shows there is no such alternative class:** the `2H`
embedding and the `E8`-block embedding are ISOMETRIC — script 96 verifies both have full
complements of signature (3,17), same genus. The `04` "counterexample" computed a *local*
(in-sublattice) complement, not the full `Λ_K3` one. So:
- "primitive A2 need not have E6 complement" → **false at the isometry level**; every
  primitive A2 has the unique complement `T`, which carries E6.
- the Wilson Z₃ (= disc `T`) is forced, embedding-independently.

Recorded by rewriting `rem:root-summand-hypothesis` in the paper (now references
script 96 and Nikulin 1.14.4).

## The honest residual (Lemma A — NOT closed)
Uniqueness is up to `Aut(Λ_K3)`, which does **not** fix the fibration's period three-plane
`Σ` or the base `3H`. So the **no-mixing clause** is sharpened, not eliminated: it is the
*geometric* statement that, for the **fixed** `Σ` and `3H`, the unique `A2` and its cap
`E6` arise from **one local `E8` singularity** (route (a)/(b) of `rem:colour-period-sources`).
Script 95 (WP-2 step) already showed this isn't forced by SU(3)-masslessness alone; WP-5
shows it isn't a lattice-embedding ambiguity either. It is a **stable-saddle/geometry
datum** — closing it requires showing the determinant-active saddle produces an `E8`
singularity that splits as `A2+E6` relative to the fibration, which is genuine dynamics,
not lattice theory. This is the irreducible GEN3 input.

## GEN3 ledger after WP-2 + WP-5
| Piece | Status |
|---|---|
| Lattice arithmetic (81+81, Nikulin gluing, index→3) | ✅ verified (scripts 91, 93) |
| Action-minimisation / index-2 exclusion | ✅ verified, period-independent (scripts 92, 94) |
| BPS/ADE coherence, gravitational positivity | ✅ verified (scripts 93, 94) |
| **A2 embedding uniqueness + E6/Z₃ forced** | ✅ **closed (script 96, Nikulin)** |
| Period condition — cap half (`Σ⊥E6`) | stable-saddle orbifold-limit input |
| Period condition — colour half / no-mixing | **geometric input** (Lemma A), sharply isolated |
| Wilson `r>4/3` selecting n₁₆=3 over 4 | dynamical input (`prop:hosotani-closure`) |

**Net:** three generations is now reduced to **one geometric lemma** (no-mixing = the
`A2`+`E6` share one `E8` singularity for the fixed fibration) plus the Wilson-stability
step. Everything lattice-theoretic and arithmetic is verified; the integrity gaps
(phantom scripts 91–94) are closed. Do NOT claim three generations derived; the no-mixing
geometric datum remains open.

## Lemma A — sharpened (reduced, NOT closed): script 99
`scripts/99_lemma_a_e8_singularity.py` (12/12 PASS) establishes the decisive equivalence:

> **no-mixing ⟺ the colour A2 and cap E6 form a single E8 local singularity.**

- No-mixing: `A2⊕E6` saturates to `E8` (disc 1, index-3 glue realised by the 162 mixed
  roots) → E8 singularity → the `S³/T*` boundary + `Z₃` Wilson come from this gluing.
- Mixing: `A2` (in 3H) ⊥ `E6` (block) → orthogonal `A2⊕E6`, disc 9, **no glue** (the A2
  weight `(−2/3,1/3,−1/3,1/3)` is non-integral in 2H) → **no E8 singularity**, no combined
  `S³/T*`/`Z₃`.

So **Lemma A is not an independent hypothesis** — it is equivalent to requiring the gauge
enhancement to be an `E8` singularity, the foundational input the three-generation
construction already uses. Combined with Lemma B (unique embedding), the no-mixing residual
is reduced to **one dynamical selection question**:

> **Does the determinant-active stable saddle drive the K3 to the `E8`-enhanced
> (high-codimension) locus, vs a generic / lower-ADE K3?**

This is **genuinely open** — it needs the full Lorentzian spectral-action saddle, itself only
Layer-B/conditional (WP-1). **Three generations remains contingent on this single selection.**
Recorded in the paper's `rem:colour-period-sources` (cites scripts 95/96/99).

**Net GEN3 after WP-2/5/Lemma-A:** every lattice/arithmetic/coherence/embedding fact is
verified (scripts 91–96, 99); the entire three-generation claim is now reduced to ONE sharp,
well-isolated dynamical input (the saddle selecting `E8` enhancement). That is the honest
floor — do not claim three generations derived.

## Next candidates
- The `E8`-enhancement selection (saddle dynamics) — the one remaining GEN3 input; hard,
  entangled with the spectral-action saddle (WP-1 Layer-B).
- The kinematic-core split (Phase-A publishable weak claim).
- WP-9 terminal-sector downgrades (flavour / neutrino / inflation honesty relabelling).
