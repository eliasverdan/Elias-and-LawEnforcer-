# Frontier Phase 2b (force attempt) — the Z₃-centre identification is NOT forced (clean no-go)

**v94, 2026-06-29.** Third and final push on the I3 bridge. New committed script: **155** (13/13).
Follows Phase 1 (`FRONTIER_AVENUE_A_bubble_bridge_v94.md`) and Phase 2 (`FRONTIER_AVENUE_B_matter_consistency_v94.md`).

> **One-line verdict.** The attempt to *force* the last residual — that the colour Wilson
> `Z₃ = Z(SU(3)_C)` coincides with the generation/deck `Z₃ = Z(E₆) = T*/Q₈` via the trinification
> diagonal — **fails, for a structural reason**: `Z(SU(3)_C)` is provably **not** the centre of `E₆`
> (it acts non-trivially on the adjoint `78`), so the gauge colour-`Z₃` and the deck `Z₃` are *distinct
> subgroups* of `E₆` that act differently on matter. The abstract isomorphism `Z₃ ≅ Z₃` is forced
> (Lie + Nikulin + McKay), but an abstract isomorphism does not force the gauge centre to *be* the
> geometric boundary deck. So **Phase 2b-force converts into the clean no-go (Avenue C): the last
> residual is certified irreducible** — the I3 "two geometries" input in its sharpest form.

---

## 1. The forcing target and the test

After Phase 2, the entire bridge residual was the single proposition: *the colour Wilson
`Z₃ = Z(SU(3)_C) ⊂ E₆` is the same `Z₃` as the generation/deck `Z₃ = Z(E₆) = T*/Q₈`.* Phase 2b's hope:
`Z(E₆) = Z₃` is the trinification diagonal — a tightly constrained object — so maybe the coincidence is
forced. Tested by explicit trinification rep theory, `E₆ ⊃ (SU(3)_C × SU(3)_L × SU(3)_R)/Z₃`.

## 2. The computation (script 155)

- **`Z(SU(3)_C)` is non-central in `E₆`.** The adjoint `78 = (8,1,1)+(1,8,1)+(1,1,8)+(3,3,3)+
  (\overline 3,\overline 3,\overline 3)`. The colour-centre generator `z_C=(ω,1,1)` acts on `(3,3,3)`
  by `ω` — *non-trivially on the adjoint*. A central element must act trivially on the adjoint, so
  `z_C ∉ Z(E₆)`.
- **`Z(E₆)` is the trinification diagonal.** Searching `(Z₃)³` (mod the diagonal): the `E₆`-central
  classes are `{(0,0,0),(0,1,2),(0,2,1)}` — order 3. The non-trivial generator `z_E=(0,1,2)` acts
  trivially on `78` and by the scalar `ω²` on the irreducible `27`. This is `Z(E₆) = disc(E₆) = T*/Q₈`
  — the deck/generation `Z₃`.
- **Hence `Z(SU(3)_C) ≠ Z(E₆)`.** The colour centre `(ω,1,1)` is not among the `E₆`-central classes.
  The gauge colour-`Z₃` and the deck `Z₃` are *distinct subgroups* of `E₆`.
- **Distinct actions (programme's own `prop:character-confinement`).** The Wilson `Z₃` acts
  *identically* on all three generations (and by colour-triality within a generation); the deck `Z₃`
  *distinguishes* the three generations (three characters `χ₀,χ₁,χ₂`, `thm:regular-z3-k3`).

## 3. Why this is a no-go, not a failed search

The abstract chain `Z(SU(3)) = A₂*/A₂ = A_{A₂} ≅ A_{E₆} = T*/Q₈ ≅ Z₃` *is* forced (Lie theory for the
centre; Nikulin for the `A₂⊕E₆→E₈` glue; McKay for `E₆↔T*`). But this identifies *abstract* `Z₃`
groups. An abstract `Z₃ ≅ Z₃` isomorphism does not force the **gauge** colour-centre to *be* the
**geometric** boundary deck — and Part 2 shows they are genuinely different objects (different
subgroups, different actions). Forcing the physical identification would require a construction tying
the fibre gauge `SU(3)_C` to the boundary `S³/T*` deck — exactly the "two geometries" bridge (gauge
from the fibre, deck from the index completion). The rank obstruction (sc.118) shows that construction
does not exist within the metric-bundle architecture. So the failure is *structural*: the same wall as
sc.118, now reached from the rep-theory side.

## 4. Frontier verdict (Phases 1 → 2 → 2b)

The three-phase push has **maximally reduced and then certified** the last discrete input:

| Phase | Result |
|---|---|
| 1 (Avenue A, sc.153) | bridge = placement of *one* shared rank-2 object (bubble `(−2)`-cycles); sc.118 rank-obstruction corrected (only `A₂` is gauged). |
| 2 (Avenue B, sc.154) | `E₈ ⊃ E₆ × SU(3)_family` with colour in `E₆` **forced** by the fibre `16` + index `3` (partial WIN-A); residual reframed to one `Z₃`-centre identification. |
| 2b (force, sc.155) | the `Z₃`-centre identification is **not forced** — gauge colour-`Z₃` ≠ deck `Z₃` as objects/actions; **certified irreducible (Avenue C).** |

**The honest floor.** The discrete sector rests on a single irreducible identification — the **gauge
colour-centre `Z₃` with the geometric boundary-deck `Z₃`** — equivalently the I3 "two geometries"
input, now in its sharpest possible form. It is **not derivable within the metric-bundle
architecture** (WIN-A is blocked, structurally, by sc.118 / the gauge-from-fibre vs deck-from-completion
split). Deriving it would require a different architecture in which the gauge group arises *from* the
internal ADE singularities (the F-theory/heterotic route) — a different theory.

This is the realistic outcome the strategic analysis anticipated: a maximal reduction + a clean no-go.
The bridge is one sharply-characterised `Z₃` identification, certified irreducible; everything around it
(the `E₆×SU(3)_family` structure, the completion, the index, the generation count) is theorem or
derivation.

## 5. Reinforced framing flag (Avenue B)

Phase 2b sharpens the Avenue-B flag: `Z(SU(3)_C)` is demonstrably *not* `Z(E₆)`. So the programme's
"colour `A₂` = the `SU(3)` factor / colour Wilson = deck `Z₃`" is an identification of *abstract* `Z₃`
groups (correct, lattice-forced), **not** an equality of the gauge colour-centre with the `E₆`/deck
centre (which Part 2 refutes). The prose should distinguish: (i) the forced abstract isomorphism
`A_{A₂} ≅ A_{E₆} ≅ T*/Q₈`; (ii) the physical roles — the colour-centre Wilson breaks Pati-Salam and
acts identically on generations, while the deck distinguishes them. (Author's call; not edited here.)

## 6. Scripts

- `scripts/155_phase2b_z3_centre_forcing.py` (13/13) — trinification rep theory; `Z(SU(3)_C)` non-central
  in `E₆`; `Z(E₆)` = the deck `Z₃`; distinct subgroups/actions; no-go.
- Builds on: `154` (Avenue B), `153` (Avenue A), `118` (two geometries), `117` (Wilson `Z₃`),
  `148` (`A₂⊕E₆→E₈`), prop:character-confinement / thm:regular-z3-k3 (programme).
