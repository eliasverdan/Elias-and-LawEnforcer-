# Test HG-L in plain language (3 November 2026)

**Verdict: HGL-DEAD.** Take a weakly coupled heterotic string that obeys strict K2 and left–right symmetry and has its
Pati–Salam gauge symmetry in place at the string scale. None can make the Standard-Model vacuum D5 the unique
tree-level vacuum by the one known mechanism. The known constructions that would form that symmetry only below the
string scale fail for another reason. Input (i), the Majorana vacuum, stays declared.

An independent referee recomputed every number with its own code. It accepted the result with five corrections, and
all five are applied (`REPORT.txt` §9).

## The question

The 28 October heterotic gate found one way the string could choose D5 by itself, at tree level. Three extra massless
fields would have to couple to the (10,1,3) Higgs in exactly the pattern given by Kostant's theorem.

At the levels the record could build (k4 ≤ 5) those fields cannot be massless: they are too heavy for their current
algebra. They become possible only at higher levels, k4 ≥ 9.

This test asked whether a heterotic string could live at those higher levels and still describe our world.

## What it found

The test asked three things.

- **(S) Are the fields allowed at all?** Yes, at k4 ≥ 9 with the SU(2) levels k ≥ 5. The smallest cases are
  (9;11,11), (11;9,9), (15;7,7) and (39;5,5); 2189 level sets up to 99 qualify.
- **(C) Can the gauge group be built with the room a heterotic string has (c ≤ 22)?**
  - With every construction known to work, from level-one pieces by orbifolds and diagonal breaking: no, nowhere.
    The SU(4) factor alone needs at least 23.
  - With embeddings that no orbifold can realise, used as if they could be: only at three sets with k4 = 9. Even
    there the pieces cannot be joined by the Higgs mechanism, and the needed (10,1,3) is not massless in the
    cheapest version.
  - Unknown, interacting constructions are not excluded, but none exists.
- **(G) Do the gauge couplings come out right?** No, in every construction whose Pati–Salam symmetry exists at the
  string scale. This decides it.
  - At these levels the measured couplings force a strong string coupling. Near the string scale, where the matching
    has to happen, g_s ≥ 1.518 in any field content, and at least 1.767 in the gate's own content.
  - The record's cap for a trustworthy weak-coupling calculation is g_s ≤ 1.5.
  - So no qualifying level set matches the data. The test checked this at two loops for every level set up to 99,
    and showed it analytically for all levels.
  - In the gate's own field contents the couplings fail at every level set of this kind, whether or not the Kostant
    fields are allowed there. So the result does not lean on Kostant's mechanism being the only one.
  - Suppose instead the Pati–Salam symmetry formed only below the string scale, out of a product of groups. Then the
    matching would be easier. But the known constructions that give such a product already fail (C), so this matters
    only for constructions nobody has built.

## What it means for input (i)

- The level corner of the string route is closed. A heterotic string cannot reach these level sets at weak coupling
  and still match the Standard Model's couplings, unless it is of a kind nobody has built.
- So the string does not output the vacuum bit this way. Input (i) stays declared, and the input count is unchanged.
- This is a negative result in the record's sense of progress: it removes one of the few known mechanisms that could
  have output an input.

## What it does not cover

- Strong coupling (g_s above about 1.77). There the tree-level relations used here are themselves unreliable.
- Very large string threshold corrections, about 40 % in the SU(2) coupling.
- Unbuilt (interacting) constructions in which the Pati–Salam symmetry forms below the string scale.
- Unequal SU(2)_L and SU(2)_R levels, which break left–right symmetry.
- The constructions the gate already set aside: no supersymmetric parent, or twisted-sector fields. The coupling
  failure still holds in any of them whose Pati–Salam symmetry exists at the string scale.

## Files

- `REPORT.txt`: the full result, with each referee item and what was done with it (§9).
- `PROTOCOL.txt`: what was fixed before the run.
- `RECORD_EDITS_PROPOSED.txt`: the dated notes for the record. On 4 November, at the author's request, the four main
  notes were applied, and so were five of the six optional pointers. The sixth has no drafted text.
- `working/referee.txt`: the referee's report.
