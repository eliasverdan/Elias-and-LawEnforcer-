> # PARTLY STALE — the "real divergence" wording is WITHDRAWN
> **Withdrawn:** the "real divergence / author decision" wording, which was an
> error of comparison across conventions. There is no octant divergence and
> there never was one. **Stands:** this gate's prediction, unchanged — it now
> carries no competing first-octant claim.

# Octant divergence adjudication (v94, script 475)

**Registered 2026-08-04, before evaluation, with disclosure.**  Sections 0-4
were written and saved before the code ran.  Section 5 records the result.

## 0. The question, and the disclosure

Gate 473 recorded, as an "internal signal", an apparent conflict:

- prediction **row 3**: `sin^2 theta_23 = 0.4888` (pre-row-correction) or
  `0.475` (with the charged `A_4` row correction) -- **first octant**;
- gate **473**: `sin^2 theta_23 in [0.5168, 0.5723]` from the cap-repaired
  texture under the derived `C1-C4` constraints -- **second octant**.

Gate 473 called this "a real divergence ... adjudication is an author
decision".  **That characterisation was made without checking that the two
numbers are stated in the same convention, and this gate exists to check
exactly that.**

**Disclosure of what is already known before running.**  Reading the
committed record while designing this gate turned up two facts that bear
directly on the answer, and they are stated here rather than presented as
discoveries afterwards:

1. Row 3 is explicitly tagged **"forward, labeling-internal; the standard-
   convention reading is part of the SAME named solar item as row 2"**.
2. The monolith itself (at `rem:solar-flavour-status`, propagated by gate
   402) already documents a **labeling clash**: *"the quoted forward angles
   presuppose `nu_3 = (nu_mu - nu_tau)/sqrt2`; under the standard
   mass-ordering convention forced by the committed spectrum together with
   the pair-as-solar-doublet identification, the same spectrum gives
   `sin^2 theta_23 = 1.000` and `|U_e3|^2 = 0.956`."*

So the answer is strongly anticipated.  This gate's job is therefore
**verification, not discovery**: reproduce both readings numerically from
the committed machinery, exactly, and let the exit follow.  A gate whose
answer is anticipated must still be able to fail -- the anticipation is
falsified if the numbers do not reproduce.

## 1. The two conventions, stated explicitly

Both readings use the same physical light-neutrino matrix.  They differ
only in **which mass eigenstate is called `nu_3`**.

- **Labeling-internal (row 3).**  `nu_3` is declared to be the
  antisymmetric combination of the pseudo-Dirac pair,
  `(nu_mu - nu_tau)/sqrt2`.  Then `U = R_12(theta_l) . R_23(pi/4)` and
  ```
  s13 = sin^2(theta_l)/2 ,      s23 = (cos^2(theta_l)/2)/(1 - s13)
  ```
- **Standard (gate 473, and script 459's map).**  `nu_3` is whichever state
  the mass-squared splittings isolate, exactly as the oscillation
  convention requires: sort by `|mass|`, identify the solar pair as the
  closer-split pair, and read
  `s23 = |U_mu3|^2/(1 - s13)`, `s13 = |U_e3|^2`.

## 2. Tests (declared before evaluation)

- **T1.**  Evaluate the committed script-459 map at the **tree point**
  `(d1,d2,b1,b2) = (0,0,0,0)` in the standard convention.  It must
  reproduce the monolith's own documented standard-convention pair
  `(s23, s13) = (1.000, 0.956)` to 3 decimals.  *This is a regression
  against the monolith text, not a new claim.*
- **T2.**  Evaluate the labeling-internal formulas of section 1 at the
  committed `sin^2 theta_l = 0.044`.  They must reproduce row 3's
  `s23 = 0.4888` and the committed `s13 = 0.0220` to 4 decimals.
- **T3 (the adjudication).**  Compare row 3's value and gate 473's interval
  **in a common convention**.  Specifically: in the standard convention, is
  the tree value on the same side of maximal mixing (`s23 = 0.5`) as gate
  473's interval, or the opposite side?
- **T4.**  Direction of the repair: does turning on the cap-flux entries
  move the standard-convention `s23` from the tree value **towards** the
  physical window or away from it?  Reported with the `s13` behaviour,
  since the tree's `s13 = 0.956` is the more extreme pathology.
- **T5.**  Permutation census of gate 473's hits: which generation
  assignments produce them?  If the hits require a permutation other than
  the tree's, that is itself a relabelling and must be said.

## 3. Exits (declared before evaluation)

- **EXIT A -- CONVENTION ARTIFACT.**  The two numbers are stated in
  different conventions and, evaluated in a common one, do **not** lie on
  opposite sides of maximal.  Reading: there is no octant divergence; gate
  473's "internal signal" wording is wrong and must be corrected in every
  place it was propagated.
- **EXIT B -- GENUINE SUPERSESSION.**  Both are standard-convention, the
  tree value is the unrepaired limit, and the repair moves `s23` across
  maximal.  Reading: row 3's number is superseded as a physical statement.
- **EXIT C -- GENUINE CONTRADICTION.**  Both standard-convention and both
  asserted valid in the same regime.  Reading: a real inconsistency in the
  committed record requiring repair; name the site.
- **EXIT D -- UNDECIDABLE.**  The committed record does not fix one of the
  conventions well enough to compare.

**Correction duty.**  If EXIT A fires, this gate is responsible for listing
every location where gate 473's "real divergence" wording was propagated,
so the correction is complete rather than partial.

## 4. Guard

Nothing here identifies the five-vector, supplies the spatial package, or
upgrades any prediction row.  Resolving a convention clash removes a
spurious obstacle; it does not add physics.  The solar-sector flavour
problem recorded at `rem:solar-flavour-status` is untouched by this gate
and remains open.

## 5. Result (script 475, 9/9 -- **EXIT A, CONVENTION ARTIFACT**)

### 5.1 Both readings reproduce exactly

| test | computed | committed target | status |
|---|---|---|---|
| T1 tree, **standard** convention | `(s23, s13) = (1.000000, 0.956000)` | `(1.000, 0.956)` -- `rem:solar-flavour-status` | exact |
| T2 tree, **labeling-internal** | `(s23, s13) = (0.488753, 0.022000)` | `(0.4888, 0.0220)` -- row 3 + reactor relation | exact |

The same physical matrix, from the same committed `sin^2 theta_l = 0.044`,
gives `0.4888` under `nu_3 := (nu_mu - nu_tau)/sqrt2` and `1.0000` under the
standard mass-ordering assignment.  Both monolith numbers are recovered from
bare machinery, so neither reading is in doubt.

### 5.2 The adjudication

```
STANDARD convention:
  tree (unrepaired)        s23 = 1.0000              -> second octant
  cap-repaired (gate 473)  s23 in [0.5168, 0.5723]   -> second octant

LABELING-INTERNAL convention:
  tree (row 3)             s23 = 0.4888              -> first octant
```

**In the common convention the two lie on the same side of maximal mixing.
There is no octant divergence, and there never was one.**  Row 3's
first-octant value exists *only* in the labeling-internal reading -- exactly
what the row's own tag ("labeling-internal; the standard-convention reading
is part of the SAME named solar item as row 2") and the monolith's
`rem:solar-flavour-status` already say.

Gate 473's "real divergence ... adjudication is an author decision" was
therefore **an error of my own making**: it compared a labeling-internal
number with a standard-convention number without checking the conventions
matched.  The correction is executed in section 5.4.

### 5.3 What survives, and what is tautological

**Survives (non-tautological).**  The unrepaired tree is *not* a viable
point in the standard convention -- `s13 = 0.956` against a window of
`(0.0199, 0.0241)`, the documented pathology.  It is the `(0,0,0,0)` limit
of the very same family gate 473 scans, so the cap repair is doing real
work in that family, not relabelling.  That the `C1-C4`-constrained region
reaches the measured window at all is gate 472's CTRL-G(ii); that `s23` is
localised to 25.2% of the window within it is gate 473's EXIT 2.  Those
stand.

**Tautological, and flagged as such.**  Test T4b ("the repair moves `s23`
into the physical band") is partly circular: the hits were *selected* by
lying inside the window, so their landing there is by construction.  The
honest content of T4 is the contrast -- tree at `1.0000` versus repaired at
`~0.545` -- not evidence that the repair "works" beyond what gates 472/473
already established.  Recorded here so the point is not over-read later.

**T5 permutation census.**  The 48 fine-grid hits come from exactly two
generation assignments, `(0,1,2)` and `(0,2,1)` -- both hold the electron
slot fixed and differ by the `mu <-> tau` swap.  No exotic relabelling is
involved in producing them.

### 5.4 Correction duty (executed)

Gate 473's "real divergence" wording was propagated to five places.  All
five are corrected to state the convention artifact:

1. `CAP_CONSTRAINT_FORWARD_IMAGE_REFINEMENT_v94.md` section 4.3
2. `CURRENT_STATE_LEDGER.md`, the sc.472/473 banner ("INTERNAL SIGNAL")
3. `SCRIPT_NUMBER_LEDGER.md`, row 473
4. memory `project_boundary_programme.md`
5. memory `MEMORY.md` index line

### 5.5 Net effect

One spurious obstacle removed, no physics added.  Gate 473's prediction is
**unchanged and now cleaner**: `sin^2 theta_23 in [0.5168, 0.5723]`,
second octant, with no competing first-octant claim from the committed
record.  `rem:solar-flavour-status` stays OPEN -- the labeling clash it
records is *why* row 3 cannot be quoted in the standard convention, and
resolving that clash is still the open solar-sector problem, untouched
here.
