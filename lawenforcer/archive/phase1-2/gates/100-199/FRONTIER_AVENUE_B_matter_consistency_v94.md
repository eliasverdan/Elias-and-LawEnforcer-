# Frontier Phase 2 (Avenue B) — matter-consistency: a partial forcing + a framing flag

**v94, 2026-06-29.** Second push on the last discrete input (the I3 bridge). New committed script:
**154** (20/20). Follows `FRONTIER_AVENUE_A_bubble_bridge_v94.md` (Phase 1).

> **One-line verdict.** Avenue B does **not** force "the enhanced gauge is colour" — that framing
> conflates colour with family. Read correctly, the `SU(3)` factor of `E₈⊃E₆×SU(3)` is the **family**
> group and colour sits **inside `E₆`**. The upside: with that reading, **`E₈ ⊃ E₆ × SU(3)_family`
> with colour in `E₆` is forced by the fibre `16` + the index `3`, with no observed-colour input** — a
> genuine partial WIN-A. The residual is reframed to a single sharp question: is the colour Wilson `Z₃`
> forced to coincide with the generation/deck `Z₃` (the trinification diagonal)? **Flag:** the
> programme's "colour `A₂` = the `SU(3)` factor" reads, literally, as a claim the factor's gauge bosons
> are gluons — which the matter rep theory does not support (gluons are in `E₆`). Most likely imprecise
> prose for a centre-level identification; worth examining.

---

## 1. The test

Avenue B asks whether requiring *"the fibre `16` and the cohomological `27→16` are the same matter"*
forces the colour placement without invoking the observed spectrum. The decisive sub-question: in
`E₈ ⊃ (E₆×SU(3))/ℤ₃`, is the `SU(3)` factor colour or family? Tested neutrally against the requirement
of three SM `16`s.

## 2. Reading (I) `SU(3)` factor = colour — FAILS (script 154 B)

If the factor is colour-gauge, the matter `(27,3)` has the `27` as a colour-singlet and the `3` as a
colour triplet ⇒ **zero colour singlets** and **one generation**. But the SM `16` contains colour-
singlet leptons (`(1,2,1)+(1,1,2)`, dim 4) and we need **three** generations. Contradiction.

## 3. Reading (II) `SU(3)` factor = family — WORKS (script 154 C)

`(27,3) =` three families of `27`; each `27 ⊃ 16+10+1` of `SO(10)`; colour `SU(3)_C ⊂ SU(4) ⊂ SO(10)
⊂ E₆` (Pati-Salam, equivalently one factor of the `E₆ ⊃ (SU(3)_C×SU(3)_L×SU(3)_R)/ℤ₃` trinification).
Each `16⊂27` then has quarks-as-triplets and leptons-as-singlets. Reproduces three SM generations.
`Z(E₆)=ℤ₃` is the diagonal of the three trinification centres.

## 4. The partial WIN-A: structure forced by the matter (script 154 D)

Using only the **fibre `16` of `Spin(10)` (unconditional)** + **three generations (index, derived,
sc.152)** + minimality:
- `16 ⊃ SO(10)` ⟹ the minimal exceptional with `27⊃16` is `E₆` (sc.150);
- `E₆` cap ⟹ its complement in `E₈` is `A₂` (sc.148: `A₂⊕E₆ → ` unique even unimodular `E₈`);
- colour `SU(3)_C ⊂ SU(4) ⊂ SO(10) ⊂ E₆` (Pati-Salam, kinematic + `16⊂27`).

⇒ **`E₈ ⊃ E₆ × SU(3)_family` with colour inside `E₆` is forced by the matter**, not by an observed-
colour postulate. This is strictly more than Phase 1 delivered.

## 5. The reframed residual (script 154 E)

The one thing not forced: the **`Z₃`-centre identification** — that the colour Wilson line
`Z(SU(3)_C) ⊂ E₆` is the *same* `ℤ₃` as the generation/deck group `T*/Q₈ = Z(E₆)`. This is the
trinification diagonal `Z(E₆)=ℤ₃`. The entire bridge residual is now this single, well-posed question:
**is the Wilson-colour `ℤ₃` forced to coincide with the deck/family `ℤ₃`?** That is the Phase-2b target
(forcing) or no-go (certification).

## 6. The framing flag (for the author's judgment)

The matter rep theory shows the `(1,8)` of the `SU(3)` factor are **family** gauge bosons, not gluons;
the gluons live in `E₆`. So "colour `A₂` = the `SU(3)` factor of `E₈⊃E₆×SU(3)`," read as a full-group
identity, is not supported. The programme is most likely **consistent** — it puts the physical matter
as `3×16` under the fibre `SU(4)` (colour correct) and uses the `A₂` factor as the cohomological/index
carrier whose `ℤ₃` *centre* equals the colour Wilson `ℤ₃` (`cor:z3-boundary-discriminant`). So the
identification is **centre-level / cohomological**, not full-group. Recommended (author's call, not done
here): sharpen the colour-placement prose (`thm:colour-period-root-summand`, `rem:colour-period-sources`,
`scripts/117/118` summaries) to state the `A₂` factor as the family/index carrier whose `ℤ₃` centre is
the colour Wilson group, with colour `SU(3)_C` realised in `SU(4) ⊂ Spin(10) ⊂ E₆` — distinguishing the
(correct) centre-level identification from the (unsupported) "the factor is the colour gauge group."

## 7. Net and next step

Avenue B is a partial success with a twist: it forces `E₆ × SU(3)_family` (colour in `E₆`) from the
matter, and sharpens the bridge residual to one question — the `Z₃`-centre (Wilson = deck/family)
identification. **Phase 2b:** attempt to force that identification (is the colour Wilson `ℤ₃`
*necessarily* the deck `ℤ₃`?), in parallel with the no-go certification (Avenue C) if it resists. The
trinification diagonal `Z(E₆)=ℤ₃` is the structure to exploit or to certify as the irreducible floor.

## 8. Scripts

- `scripts/154_avenueB_matter_consistency.py` (20/20) — reading (I) fails, (II) works; the forcing
  chain; the reframed `Z₃`-centre residual; the framing flag.
- Builds on: `148` (`A₂⊕E₆→E₈` uniqueness), `150` (`E₆` anomaly-safe, `27→16`), `152` (index 3),
  `153` (Phase 1), `117` (Wilson `Z₃`), `118` (two geometries).
