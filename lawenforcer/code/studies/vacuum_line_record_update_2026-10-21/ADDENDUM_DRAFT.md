# Draft record addendum: the su(16) check, 21 Oct

*Drafted 21 Oct 2026 at the author's request, for review. **Applied the same day at the author's request: A1-A10
with the "requirement" wording and A8's optional sentence, committed together with the su(16) folder. A8's note
went after Q9's verdict line, below the whole "What it doesn't do" list.***

Brief: "Have the session referee the su(16) check, then draft a record addendum for my review: qualify the 'independent
sign' line and restate the obstruction as depth. Nothing committed."

**The source:** `spectral_route_2026-09/notes/vacuum_su16_exchange_2026-10/NOTE.md`.
- It was frozen (`working/SU16_FROZEN.txt`, 5d2854b6) and run once.
- Refereed in two passes: 1 MUST-FIX, 7 SHOULD-FIX and 12 MINOR items in the first, 0, 1 and 7 in the second, all
  applied; every frozen label stands.
- The wording below follows the lines the referee supports (NOTE §5 and §7), fitted to the record's current text.
  - The NOTE's line numbers are off by one against today's START_HERE, so the anchors below are given as text.
  - The second pass's one SHOULD-FIX (SP-S1) bears on this draft and is folded in (§5).

## 0. What the addendum says

- **The "independent sign" line gets a qualifier.** On the whole Weyl density (the su(16)-adjoint exchange on all 16
  fermions), one κ does reverse the doublet ordering, at κ = 1, together with the rank-one sign.
  - This holds only for a declared compact exchange. With the bundle's SO(6,4)-invariant kinetic terms, the exchange's
    L–R components are ghosts, and the ordering does not flip.
- **The obstruction is restated as depth.**
  - Where it holds: in the uniform exchange class (which contains the record's three exchanges) and in SYNTHESIS's Q9
    family, wherever rank one is favoured.
  - What fails: a mass-tuned light top doublet's own vacuum is at least as deep as D5 (k_u² ≥ 16Qd). The two are equal
    only at su(16)'s κ = 1.
  - Why: D5's quartic falls across each window, while the top portal and the doublet's quartic stay O(g²).
- **Lifting it costs one more declared input:** either an extra bidoublet quartic, or an L–R-block coupling of its own.
  The second has the opposite sign to the bundle's for that block.
- **So (ii) stays an independent requirement** in every realisation the record has computed. It reads better as "a
  light up-type doublet at a stable D5" than as one sign.

## 1. Before applying

- The record files are committed (4291e01). Today the tree is clean apart from the su(16) folder. That folder should go
  in the same commit as this addendum: 49 files, since `__pycache__/` is gitignored.
- Line endings: `START_HERE.md` is CRLF. `SPEC.md`, both context packs, the full-density NOTE, the vacuum-bit
  `LEDGER.md` and `SYNTHESIS.md` are LF.
- **After applying:** regenerate `STATUS.md` with `scripts/tools/build_status.py`, then run
  `scripts/tools/context_pack.py --check`.

## 2. The edits

### A1. `START_HERE.md`: a new entry for the check

Insert it after the full-density entry, before "Where the vacuum line stands". Its anchor is the full-density entry's
last line, `  - Model building throughout. The vacuum-bit loop's `LEDGER.md` carries its line ("Taken up outside the loop").`

```
- **The exchange on the whole Weyl density: a quick tree-level check (21 Oct, frozen, refereed; committed with this
  addendum).** (`spectral_route_2026-09/notes/vacuum_su16_exchange_2026-10/NOTE.md`; frozen protocol
  `working/SU16_FROZEN.txt`, run once; refereed: 1 MUST-FIX, 7 SHOULD-FIX and 12 MINOR, all applied.) The object is
  the vacuum-bit loop's I5-01b mode (b): the su(16)-adjoint exchange on all 16 Weyl fermions, declared with compact
  kinetic terms. The question: can one exchange supply both the rank-one sign and the doublet ordering?
  - **Ordering: RIGHT-IN-WINDOW.**
    - One coupling flips both at κ = 1. So in the window 1 < κ < 16/15 the up-type (top's) doublet is the lighter one
      at D5.
    - κ_ref = 1.07 lies outside the window, and the exchange gives no orientation on the φ = 0 arena (η_eff = 0).
    - The flip runs through the exchange's L–R block. With the bundle's SO(6,4)-invariant kinetic terms those
      components are ghosts, and the ordering does not flip.
  - **Depth: DOUBLET-DEEPER, and MARGINAL at κ = 1.**
    - The tuning: a tree H mass, and a common bidoublet mass that makes the up-type doublet light at D5.
    - Then that doublet's own vacuum is deeper than D5 throughout the window, by 2(4 − 3κ)²/((16 − 15κ)(4 − 2κ)).
      That is 1.12 at κ = 1.01, rising to 7.2 at 1.06.
    - The two tie only at κ = 1, where the quartic is a pure double trace that cannot tell the two condensates apart.
    - Tuned massless, D5 is a radial saddle. The deepest state on the 80 fields is a pure doublet condensate.
  - **Beyond this exchange.**
    - The same holds in the whole uniform exchange class and in Q9's family. The evidence is the referee's scan of the
      class and an exact formula for the family.
    - One more declared input lifts it: an extra bidoublet quartic, or an L–R-block coupling of its own. The latter
      runs against the bundle's sign for that block.
  - Model building throughout.
```

### A2. `START_HERE.md`: the synthesis's (ii) bullet (l.731–738)

(a) Change the bullet's heading `  - **(ii), the doublet splitting, stays an independent sign.**` to:

```
  - **(ii), the doublet splitting, stays an independent requirement.**
```

(b) After `    - The exchange does not reverse that ordering inside its window, even on the whole right-handed density.`
add:

```
    - On the whole Weyl density (the su(16) exchange, declared with the healthy sign for its L–R block) it does
      reverse it, at κ = 1 together with the shape, through that block. With the bundle's SO(6,4) kinetic terms the
      block's components are ghosts and it does not. Even so, a mass-tuned light top doublet's vacuum is then deeper
      than D5 throughout the window (tree level; `notes/vacuum_su16_exchange_2026-10/`).
```

(c) Replace the two lines

```
    - What could supply (ii) here is a declared term that reverses the ordering at D5, or one that breaks SU(2)_R in
      the H sector. Either way that is one more declared input.
```

with:

```
    - What could supply (ii) here is a declared term that makes the up-type doublet the lighter one at D5 and keeps
      D5 stable once that doublet is tuned light (k_u² < 16Qd at D5), or one that breaks SU(2)_R in the H sector.
      The su(16) exchange, with the compact sign for its L–R block, makes the up-type doublet the lighter one but
      does not keep D5 stable. Either way that is one more declared input.
```

### A3. `START_HERE.md`: the obstruction restated as depth (l.742–749)

(a) Replace `    - The doublet half is the harder one.` with:

```
    - The doublet half is the harder one, and its obstruction is depth.
      - In the uniform exchange class and in Q9's family, wherever rank one is favoured, a mass-tuned light top
        doublet's own vacuum is at least as deep as D5 (k_u² ≥ 16Qd, equal only at su(16)'s κ = 1).
      - Across each window D5's quartic falls from the double trace alone to zero, while the top portal and the
        doublet's quartic stay O(g²) (the full-density and su(16) tests).
```

(b) Replace the screen

```
  - **The screen this leaves for any future proposal:** it must make the up-type doublet the lighter one at D5 while
    D5 stays stable, using something other than a positive fermion-induced functional (`SPEC.md` J3, note of
    21 Oct).
```

with:

```
  - **The screen this leaves for any future proposal:** it must make the up-type doublet light at D5 while D5 stays
    stable. With an SU(2)_R-invariant H sector, that means the up-type doublet must be the lighter one at D5 and
    k_u² < 16Qd (the full-density and su(16) tests). It must do this using something other than a positive
    fermion-induced functional (`SPEC.md` J3, notes of 21 Oct).
```

### A4. `START_HERE.md`: the 21 Oct note on Q9 (l.948–957)

Anchor: the note's last line, `    §2, §6).` Add after it, wrapped like that section:

```
    *Later on 21 Oct:* on the whole Weyl density (the su(16) exchange,
    whose quartic is Q9's functional up to scale) the ordering does flip
    with the shape at κ = 1, as Q9 says, through the exchange's L–R
    block (healthy only with compact kinetic terms). But at tree level,
    with masses tuned to make the up-type doublet light at D5, that
    doublet's own vacuum is deeper than D5 in the whole window. So in
    every realisation the record has computed, (ii) stays an independent
    requirement
    (`spectral_route_2026-09/notes/vacuum_su16_exchange_2026-10/NOTE.md`
    §5).
```

### A5. `spectral_route_2026-09/notes/dynamics_blueprint_2026-10/SPEC.md`: J3

(a) After the bullet that ends `    (`notes/vacuum_gw_fulldensity_2026-10/NOTE.md` §6).` (l.248), add:

```
  - On the whole Weyl density (the su(16) exchange, with the compact sign for its L–R block) the up-type doublet is
    the lighter one for κ > 1. But a mass-tuned light up-type doublet's vacuum is then deeper than D5 in the whole window (tree level;
    `notes/vacuum_su16_exchange_2026-10/NOTE.md` §5).
```

(b) Replace

```
  - So in this class J3's two halves are two declared signs. A candidate must make the up-type doublet the lighter
    one at D5 while D5 stays stable.
```

with:

```
  - So in this class J3's two halves are two declared inputs: the orbit's sign, and a light up-type doublet at a
    stable D5. A candidate must make the up-type doublet light at D5 while D5 stays stable (k_u² < 16Qd).
```

(c) The J3 table row (l.413) ends `... the light up doublet fails by mass tuning (21 Oct, `notes/vacuum_gw_fulldensity_2026-10/`) |`.
Change that ending to:

```
... the light up doublet fails by mass tuning (21 Oct, `notes/vacuum_gw_fulldensity_2026-10/`); su(16) on M†M: ordering right, depth fails (21 Oct, `notes/vacuum_su16_exchange_2026-10/`) |
```

### A6. The full-density test's `NOTE.md` §6: a dated pointer

Anchor: §6's last bullet, `- **Model building throughout.** The exchange, its coupling to J, ... from the bundle.`
(l.445–446). Add after it:

```
- *Pointer added 21 Oct:* on the whole Weyl density M†M (the su(16)-adjoint exchange,
  `notes/vacuum_su16_exchange_2026-10/`, refereed), the ordering flips with the shape at κ = 1, through the
  exchange's L–R block (with the compact sign; with SO(6,4)-invariant kinetic terms it does not flip).
  - Inside its window 1 < κ < 16/15 the up-type doublet is the lighter one at D5. So a common bidoublet mass tunes it
    light without the SU(2)_R-orbit saddle found here.
  - The radial obstruction remains: the tuned doublet's own vacuum is deeper than D5 throughout that window (tree
    level, μ₀).
  - The exchange gives no orientation on the φ = 0 arena.
```

### A7. The vacuum-bit loop's `LEDGER.md`: a second line under "Taken up outside the loop"

After the S5-a′ item, which ends `  MODEL-BUILDING.*` (l.67), add:

```
- *I5-01b mode (b) on the 80 fields (the su(16) exchange on the whole Weyl density; tree level, refereed, 21 Oct,
  `notes/vacuum_su16_exchange_2026-10/`): the doublet ordering flips with the shape at κ = 1 (through the L–R block,
  healthy only with compact kinetic terms), and the bidoublet's minimal direction is rank one. But η_eff = 0 on the
  φ = 0 arena, and a mass-tuned light up-type doublet's vacuum is deeper than D5 in the whole window 1 < κ < 16/15.
  It fails TARGET §4's light up-type doublet in the mass-tuning class. MODEL-BUILDING.*
```

### A8. `notes/missing_ingredients_2026-09-22/SYNTHESIS.md`: a dated note on Q9

Anchor: Q9's "What it doesn't do" list, whose last item is `- A positive double trace has no natural UV origin.
Integrating out a healthy heavy field at tree level gives a *negative* double trace.` Add after the list:

```
*Note added 21 Oct (`notes/vacuum_su16_exchange_2026-10/`, refereed).*
- Q9's functional is α Tr(M†M)² + β (Tr M†M)² with α = −2c₁ and β = 4c₂ (the record's D_E). That is the
  su(16)-adjoint exchange's quartic up to scale. An exchange gives it only with healthy, compact L–R components;
  with SO(6,4)-invariant kinetic terms they are ghosts, and the doublet ordering does not flip.
- At tree level on the linear 80-field arena it does Q9's three jobs:
  - rank one, over the whole rank-one orbit, with the orientation left free;
  - an up doublet lighter than the down one;
  - a rank-one bidoublet.
- But with tree masses tuned to make the up doublet light at D5, that doublet's own vacuum is deeper than D5 on the
  whole bounded Li region: (α + 4β)²/((α + β)(2α + 16β)) > 1 for α < 0 < α + β. Q9's c₂ > c₁ is β > 2|α|.
- The radiative version was not tested.
```

Optional, and the referee's own suggestion: one more sentence in that note, which corrects the list item it follows.

```
- A traceless-adjoint exchange of healthy heavy fields does give Q9's sign pattern, a negative single trace with a
  positive double trace (TJ D1's "the exchange of an adjoint has the Li sign automatically"). That narrows P4 R2-Q9's
  attack 3, which assumed a singlet coupling to Tr D_F².
```

### A9. The context packs

(a) `context/spectral_route.md`: after the `vacuum_gw_fulldensity_2026-10/NOTE.md` line (l.232) of the 18–21 Oct block,
add:

```
- `spectral_route_2026-09/notes/vacuum_su16_exchange_2026-10/NOTE.md` — the su(16) exchange on the whole Weyl density (tree level, refereed): one κ flips both the rank-one sign and the doublet ordering at κ = 1 (through the L–R block, healthy only with compact kinetic terms), but a mass-tuned light top doublet's vacuum is deeper than D5 throughout 1 < κ < 16/15, tying at κ = 1. In the uniform exchange class and Q9's family the obstruction is depth
```

(b) `context/current_state.md`: after the `vacuum_gw_fulldensity_2026-10/NOTE.md` line (l.46), add:

```
- `spectral_route_2026-09/notes/vacuum_su16_exchange_2026-10/NOTE.md` — 21 Oct, a quick check: on the whole Weyl density one exchange coupling (with compact kinetic terms for its L–R block) gets the doublet ordering right too, but a light top doublet still has a deeper vacuum than D5. So the obstruction to the Standard Model vacuum in the exchange class is depth, and the doublet requirement stays a separate input
```

### A10. `STATUS.md`

Regenerate it (§1). Don't hand-edit it.

## 3. Not touched, and why

- **The restatement paper:** its `prop:doublet` paragraph already treats the splitting as an input.
- **`PAPERS.md`:** it lists papers, not notes.
- **The bidoublet NOTE:** its §7 already points to the full-density test, and A6 carries the su(16) result there.

## 4. Two points for your judgement

- **Wording of (ii)'s heading.** A2(a) changes "independent sign" to "independent requirement". The su(16) check shows
  one sign can carry the ordering, but not a stable light doublet. If you prefer to keep "sign", A2(b) and A2(c)
  still carry the qualifier.
- **The optional SYNTHESIS sentence (A8).** It corrects a 22–23 Sep claim, "a positive double trace has no natural UV
  origin", using the exchange's traceless projection. It is the referee's suggestion, marked optional.

## 5. The referee's second pass

- **Outcome:** 0 MUST-FIX, 1 SHOULD-FIX and 7 MINOR, all applied in the su(16) NOTE.
- **SP-S1 bears on this draft.** Every line that says the ordering flips on the whole Weyl density must say that it
  flips only through the exchange's L–R block, with the compact sign. That is folded into A2(b), A2(c), A4, A5(a),
  A6, A8 and A9(b).
- **The screen.** SP-S1 also asks the screen to require a *light* up-type doublet at a stable D5, since su(16) passes
  a "lighter one" screen. A3(b) already does.
