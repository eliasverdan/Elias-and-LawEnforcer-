# Draft record update: the vacuum line, 18–21 Oct

*Drafted 21 Oct 2026 at the author's request, for review. **Applied the same day at the author's request: E1–E10,
including E1's optional l.3 date, in the consolidated record commit of 21 Oct (with the other sessions' pending
record edits and the stale "uncommitted" markers cleaned up). O1 and O2 are not applied.***

Brief: "draft a record update for the vacuum line (the exchange route closed for the SM vacuum; the doublet ordering an
independent declared sign) for my review, without applying it."

## 0. What the update says

- **The tests.** The 18–21 Oct tests built out the vacuum-bit loop's furthest seed, the declared su(8)-current exchange.
  The record already has the one-loop tilt, the end-to-end tests and the GW test. Two follow-ups are new:
  - the GW test with the bidoublet in the arena (committed cedea52);
  - the full-density exchange test (committed cd11491).
- **The verdict.** Within the mass-tuning class, the exchange route is closed for the Standard Model vacuum. It can
  orient the Majorana vacuum, in a band of its coupling. It cannot give a light up-type (top) doublet: making that
  doublet light destabilises D5.
- **The bookkeeping,** against the restatement's declared inputs (i)–(vii):
  - (i), the Majorana vacuum, is traded for a declared coupling in a band, not removed;
  - (ii), the doublet splitting, stays an independent sign;
  - (v)'s m_R tuning is replaced by dimensional transmutation only on the bidoublet-free slice;
  - no input is removed.
- **A new screen** for any future proposal: it must make the up-type doublet the lighter one at D5 while D5 stays
  stable, using something other than a positive fermion-induced functional.

## 1. Before applying

- **Other sessions' uncommitted edits.** Five of the files below already carry edits from other sessions (the QG-I and
  door-H8 record propagation). As of 21 Oct the working tree showed:

  | file | uncommitted change |
  |---|---|
  | `START_HERE.md` | +147 lines |
  | `STATUS.md` | 4 lines |
  | `context/current_state.md` | +7 lines |
  | `context/spectral_route.md` | +70 lines |
  | the blueprint's `NOTE.md` and `SPEC.md` | +37 and +40 lines |

  - The anchors below are the current working-tree text, which includes those edits. For example, START_HERE's GW entry
    at l.668–680 is one of them.
  - Git commits whole files, so committing these files would sweep the other sessions' edits into the same commit.
  - Either their edits are committed first (their decision), or this update goes in with them and the commit message
    says so.
- **Line endings.** `START_HERE.md` is CRLF. `SPEC.md` and both context packs are LF.
- **Sources.** Every figure below comes from the three NOTEs, in the referee-scoped wording:
  - `spectral_route_2026-09/notes/vacuum_gw_2026-10/NOTE.md`;
  - `spectral_route_2026-09/notes/vacuum_gw_bidoublet_2026-10/NOTE.md`, §0 and §7;
  - `spectral_route_2026-09/notes/vacuum_gw_fulldensity_2026-10/NOTE.md`, §0, §2, §3 and §6.

## 2. The edits

### E1. `START_HERE.md`: the headings (l.27, l.29)

Change `## Where things stand (20 October 2026)` to `## Where things stand (21 October 2026)`, and
`### Since 27 September (28 Sep – 20 Oct)` to `### Since 27 September (28 Sep – 21 Oct)`.

Optionally, also change l.3's "last brought up to date on **2026-10-07**" to 2026-10-21 (found while drafting, §5).

### E2. `START_HERE.md`: the GW entry (after l.680)

Anchor: the entry's last line, `    The generated Majorana scale depends exponentially on the declared κ, so it is not a test.`

Add after it:

```
  - The two follow-ups below settle it on the full scalar space ("Where the vacuum line stands", below).
```

### E3. `START_HERE.md`: new entry, the bidoublet test (after E2, before the QG-I entry at l.681)

```
- **The Gildener–Weinberg test with the bidoublet in the arena (20 Oct, frozen, refereed; committed cedea52).**
  (`spectral_route_2026-09/notes/vacuum_gw_bidoublet_2026-10/NOTE.md`; frozen protocol `working/BD_FROZEN.txt`, not
  committed before the run, by the author's decision; run 1 in three parts; refereed in two passes.)
  - **Case (a), classical scale invariance for H and φ: PHI0-NOWHERE.** The doublet that D5 leaves massless runs
    tachyonic at once below μ₀ at every κ, so a mixed direction goes flat before D5. The vacuum is D5 plus that
    doublet for κ = 1.010–1.070, with electroweak symmetry broken at |φ| = 2.8–4.5 × 10¹⁴ GeV, and the
    colour-breaking C4 decuplet plus the doublet for κ = 1.000–1.0075. From κ = 1.100 there is no GW vacuum inside the
    EFT.
  - **Case (b), a declared bidoublet mass with H massless at μ₀: RESCUED on [1.07, 1.1019].**
    - The frozen band reached down to 1.010. The diagnostic P1, defined before it was run, found that the frozen starts
      missed a deep mixed valley below 1.07.
    - The mass that makes D5 the vacuum is of order the scale where the full space goes flat (m_φ ≈ 0.3–0.65 μ₁).
    - For κ ≤ 1.07 the H mass that this mass induces outweighs the whole GW depth. So the declared mass, not
      dimensional transmutation, sets the PS scale.
  - Model building throughout.
```

### E4. `START_HERE.md`: new entry, the full-density test (after E3)

```
- **The exchange on the whole right-handed density, and a light top doublet (20–21 Oct, frozen, refereed; committed
  cd11491).** (`spectral_route_2026-09/notes/vacuum_gw_fulldensity_2026-10/NOTE.md`; frozen protocols
  `working/S1_FROZEN.txt`, `working/TV_FROZEN.txt` and `working/S23_FROZEN.txt`, none committed before its run, by the
  author's instruction; refereed: 3 MUST-FIX, 6 SHOULD-FIX and 12 MINOR, all applied.) The idea tested: coupled to the
  Dirac block as well as the Majorana block, the su(8) exchange might order the doublets with the same κ that orients
  D5.
  - **Step 1, the tree-level doublet ratio: FLIP-ABOVE-WINDOW.**
    - The record's spectral quartic is the full trace b Tr(M†M)², whose Dirac–Majorana cross term is 4, not the 2
      the idea assumed.
    - So at D5 the up-type (top's) doublet stays the heavier one in the whole window: k_u/k_d = (4 − κ)/κ, with the
      flip at κ = 2.
    - The bottom's doublet is no longer massless (k_d = κg² per unit T).
  - **The vacuum check, run on the author's redirect: DOUBLET-DEEPER.** In either coupling (Majorana-only or full
    density), a declared mass that makes the top's doublet massless at D5 destabilises D5:
    - at tree level, with an SU(2)_R-invariant H mass, at every κ in the window and for any added bidoublet quartic:
      the doublet's own condensate is 3–1600 times deeper, and D5 is a saddle along its radial valley and along its
      SU(2)_R orbit;
    - in the GW case (κ = 1.00, 1.07, 1.10): the doublet's vacuum is more than 40 times deeper at every scale where
      it has one, and the induced H mass removes D5's GW point.
  - **So the exchange route cannot supply the vacuum-bit loop's light up-type doublet** (`TARGET.md` §4) by tuning
    its mass.
    - Not tested: a declared term that makes the up-type doublet the lighter one at D5, or one that breaks SU(2)_R
      in the H sector.
    - Steps 2–3 (`S23_FROZEN.txt`) were frozen but not run, by the author's decision.
  - **Outside the frozen check: the bottom's doublet passes.** D5 stays global with it tuned light at κ = 1.05 and
    1.07, though not at 1.10. That is the doublet wall's world, with no top mass.
  - Model building throughout. The vacuum-bit loop's `LEDGER.md` carries its line ("Taken up outside the loop").
```

### E5. `START_HERE.md`: new entry, where the vacuum line stands (after E4)

```
- **Where the vacuum line stands (21 Oct; the bookkeeping is an inference from the refereed tests above).** The
  18–21 Oct tests took the vacuum-bit loop's furthest seed, the declared su(8)-current exchange (iteration 4), and
  built it out. Measured against the restatement's declared inputs (its Conclusion, (i)–(vii)):
  - **(i), the Majorana vacuum, is traded, not removed.** A declared exchange coupling in a band makes D5 the vacuum
    of the Majorana arena:
    - narrowly, and below κ_ref, with a tuned mass (the end-to-end tests);
    - robustly, with κ_ref inside, as a Gildener–Weinberg vacuum when the bidoublet is held at zero.
  - **(ii), the doublet splitting, stays an independent sign.**
    - At D5 the spectral action makes the up-type (top's) doublet the heavier one for every positive cutoff function
      (the restatement's `prop:doublet`), just as it disfavours the Majorana shape for every ghost-free cutoff
      (`thm:lock`).
    - The exchange does not reverse that ordering inside its window, even on the whole right-handed density.
    - Implementing (ii) as a declared mass that makes the top's doublet light destabilises D5 (the full-density test).
    - What could supply (ii) here is a declared term that reverses the ordering at D5, or one that breaks SU(2)_R in
      the H sector. Either way that is one more declared input.
  - **(v)'s m_R tuning is replaced by dimensional transmutation only on the bidoublet-free slice.** On the full scalar
    space the Gildener–Weinberg reading needs a declared bidoublet mass. For κ ≤ 1.07 that mass then sets the scale;
    only near the top of the band is the vacuum still mostly generated (the bidoublet test).
  - **So no input is removed, and the exchange route is closed for the Standard Model vacuum** within the
    mass-tuning class.
    - The orientation half of the bit leans the right way under bosonic effects in the mass-independent reading: the
      one-loop tilt, the bidoublet loop and the GW ordering.
    - The doublet half is the harder one.
  - **The screen this leaves for any future proposal:** it must make the up-type doublet the lighter one at D5 while
    D5 stays stable, using something other than a positive fermion-induced functional (`SPEC.md` J3, note of
    21 Oct).
```

### E6. `START_HERE.md`: a dated note under "The fix is a sign, not a functional" (after l.878)

Anchor: the bullet's last sub-item, `  - The paper's own section 9 EFT (`eq:positive-potential`, ... ) already has these signs.` (l.877–878).

Add after it, wrapped like the rest of that section:

```
  - *Note added 21 Oct.* The one-sign compression (`SYNTHESIS.md`'s Q9)
    flips the doublet ordering together with the shape because it acts on
    the whole finite trace. The record's working realisation of the flipped
    sign, the declared su(8)-current exchange, acts on the right-handed
    block only. There the doublet ordering at D5 does not flip inside the
    window; with the exchange on the whole right-handed density it flips
    at κ = 2, outside the window. So in that realisation the Majorana
    orientation and the doublet splitting are two signs
    (`spectral_route_2026-09/notes/vacuum_gw_fulldensity_2026-10/NOTE.md`
    §2, §6).
```

### E7. `spectral_route_2026-09/notes/dynamics_blueprint_2026-10/SPEC.md`: J3

(a) Anchor: J3's last bullet, `- Replaces inputs (i), (ii) and (iv), and (iii) for one family.` (l.241). Add after it:

```
- [C] *Added 21 Oct, from the 18–21 Oct vacuum line (START_HERE, "Where the vacuum line stands").*
  - The declared su(8)-current exchange supplies the orbit half in a band of its coupling: on the Majorana arena,
    and as a Gildener–Weinberg vacuum when the bidoublet is held at zero.
  - It does not supply the light up-type doublet. At D5 the up-type doublet stays the heavier one in the whole
    window, even with the exchange on the whole right-handed density. A declared mass that makes it light
    destabilises D5, at tree level for any φ quartic and in the GW case
    (`notes/vacuum_gw_fulldensity_2026-10/NOTE.md` §6).
  - So in this class J3's two halves are two declared signs. A candidate must make the up-type doublet the lighter
    one at D5 while D5 stays stable.
```

(b) The table row (l.404). Its third cell ends `... so the sector stays declared; NOTE §8) |`. Change that ending to:

```
... so the sector stays declared; NOTE §8); the declared su(8)-current exchange: the orbit half in a band, the light up doublet fails by mass tuning (21 Oct, `notes/vacuum_gw_fulldensity_2026-10/`) |
```

### E8. `context/spectral_route.md`: the vacuum-test block (l.227–230)

(a) Change the heading `## 18–20 Oct: the end-to-end vacuum tests (frozen, refereed)` to
`## 18–21 Oct: the end-to-end vacuum tests and their follow-ups (frozen, refereed)`.

(b) Add after the `vacuum_gw_2026-10/NOTE.md` line (l.230):

```
- `spectral_route_2026-09/notes/vacuum_gw_bidoublet_2026-10/NOTE.md` — the GW test with the bidoublet in the arena (refereed in two passes): case (a) PHI0-NOWHERE, the vacuum is mixed and breaks electroweak symmetry at the PS scale; case (b) RESCUED on [1.07, 1.1019] with a declared bidoublet mass of order μ₁, which then sets the PS scale for κ ≤ 1.07. Code in its `working/bd_common.py`
- `spectral_route_2026-09/notes/vacuum_gw_fulldensity_2026-10/NOTE.md` — the exchange on the whole right-handed density (refereed): FLIP-ABOVE-WINDOW (the spectral cross term is 4, so the up-type doublet stays the heavier one; the flip is at κ = 2) and DOUBLET-DEEPER (a mass that makes the top's doublet light destabilises D5, at tree level for any φ quartic and in the GW case). The exchange route cannot supply a light up-type doublet by mass tuning
```

### E9. `context/current_state.md`: the vacuum entries (l.44–45)

(a) In the `vacuum_gw_2026-10/NOTE.md` line (l.44), change "19–20 Oct, the latest test of the vacuum bit:" to
"19–20 Oct, a test of the vacuum bit:".

(b) Add after the `test_qg_i_2026-10/NOTE.md` line (l.45), the last in "Since 24 Sep":

```
- `spectral_route_2026-09/notes/vacuum_gw_fulldensity_2026-10/NOTE.md` — 20–21 Oct, where the vacuum line ends: the declared exchange cannot give a light top-quark doublet (tuning it light destabilises D5 in every coupling and reading), so the doublet splitting stays an independent declared sign. Its predecessor, the GW test with the bidoublet (`notes/vacuum_gw_bidoublet_2026-10/NOTE.md`), shows that the scale-free sector breaks electroweak symmetry at the PS scale
```

### E10. `STATUS.md`

Don't hand-edit it. After the edits above, regenerate it with `scripts/tools/build_status.py` under CPython 3.12.

## 3. Optional, separate decisions

### O1. The restatement's §doublet (a paper, not the record)

Anchor: `restatement_paper/restatement.tex` l.1939–1940, the sentence "The splitting of the doublets remains an input in
every case." (it is split across the two lines, ending at l.1940). Add after it:

```
A declared heavy exchange that orients the Majorana vacuum does not supply it
either: coupled to the whole right-handed density it reverses the ordering only
at a coupling outside its window, and a mass that makes the up-type doublet light
at the vacuum destabilises it \cite{Notes}.
```

This needs a rebuild, and the restatement was cut to the kinematic answer on 7 Oct. So it is the author's call whether
the paper should say this at all.

### O2. The vacuum-bit loop's `README.md`

Add one status line: "Seed S5-a′ was taken up outside the loop on 18–21 Oct; `LEDGER.md`, 'Taken up outside the loop',
has the verdict."

## 4. Not touched, and why

- **`PAPERS.md`** indexes papers, and the vacuum notes are not papers.
- **The gate `ledger/`** is not involved, since no gate is.
- **Reading A** is not touched either; its §7.6 already treats the doublet splitting as an input.
- **The vacuum-bit LEDGER line and the two NOTE pointers** went in with cd11491 and cedea52.

## 5. Found while drafting

- The bidoublet NOTE gives |φ| = 2.8–4.5 × 10¹⁴ GeV in §0 and ≈ 2.7–4.5 × 10¹⁴ GeV in §7. This draft uses §0's
  figure.
- `START_HERE.md` l.3 still says "last brought up to date on **2026-10-07**", while its "Where things stand" heading
  says 20 Oct. E1 offers the fix.
