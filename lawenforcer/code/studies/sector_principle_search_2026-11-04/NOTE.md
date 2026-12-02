# Sector-principle search: where it starts (4 November 2026)

*Draft scoping. Not pre-registered, not refereed, nothing in the record edited, nothing committed.*
*Aliases (paths from `notes/`): DN = `door_h22_sector_selection_2026-10/NOTE.md` (+ `working/referee.txt`);
G = `door_h22_g_cs_parity_2026-10-15/NOTE.md`; NG = `ng_v5_sector_energetics_2026-10-15/NOTE.md`;
O5 = `o5_wb_stability_2026-11-03/NOTE.md`; WBU = `wb_uniqueness_2026-11-04/REPORT.txt` (with its referee dispositions);
SR = `state_rule_scoping_2026-11-03/NOTE.md`. Tags: [R] record, [A] argument here, [I] inference.*

## 0. What changed today, and what it does to the question

1. **DN's conditional is discharged** [R: WBU]. DN and SR read "no screened class selects the sector, conditional on
   D5 being the unique minimum in W_B [I]". WBU now gives that minimum: global at the flat connection (Lemma U [A];
   F, S on [N]), strict modulo gauge with dynamical G_422 fields (Lemma GA, quadratic order), stable at one loop
   (margin, [I]). The sector question is now exactly: **which of the 16 flat classes (DN §1.1) is realised.**
2. **The sector is a basin, not a topological label** [A: WBU gap 2]. Every G_422 bundle over L(3,1) is trivial, so
   the 16 flat classes are isolated minima of one Yang–Mills energy on one configuration space, joined by non-flat
   paths. Consequences:
   - DN's (c6) "sector as initial condition" and (f6) "superselection" readings are weaker than stated: the sector is
     metastable (O5: STABLE-PARAMETRIC), not superselected.
   - SR's dichotomy (D) now applies one level up: a non-energetic rule may choose among the 16 basins, since all are
     local minima of the YM energy [A]. That is exactly DN's arena, so nothing reopens automatically.
3. **What is already closed** [R]: energetic selection (NG: tree + one loop, 0 of 6612 variants); (a)–(f) except
   (f2) (REFORMULATION: uniqueness fixes the SU(4) class B, leaving B-I-I, B-ω-I, B-I-ω, B-ω-ω); (g) CS + Haar
   (CLOSED: parity flips CS on chiral L(3,1)); MEH (selects against W_B).

## 1. Open candidates (record checked; only unscreened ones listed)

**P1. "Unique, then most symmetric" (lexicographic pair).** [I, not in DN or its referee as a pair]
- Step 1: vacuum uniqueness (a standard axiom: Wightman's unique vacuum / cluster property) keeps the B class (f2).
- Step 2: among those, maximal unbroken symmetry (Michel). B-ω-I breaks SU(2)_L by holonomy; B-I-ω and B-ω-ω hold a
  colour-triplet condensate. B-I-I keeps the most. So the pair outputs B-I-I.
- Reversed order fails: isotropy first picks A-I-I (f3), whose vacuum is not unique. The order is forced by
  requiring both to hold, not chosen [A — to be checked].
- Standard (DN §1.3): (S-ii) holds (neither is an energy); (S-v) holds. At risk:
  - **(S-iii)**: does "most symmetric among unique" secretly name the SM? It names no group, only an order.
  - **(S-iv)**: two principles for one bit. Both are general axioms, not data about this construction — the input
    count could fall, but only if neither is tailored.
  - **X_L kill**: DN (f2): "with X_L included, no sector has a single orbit". X_L's mass is declared outside the cone.
    If uniqueness needs X_L massive by declaration, step 1 is an input, and P1 is MODEL-BUILDING.
- Kill test (cheap, reuses WBU code): for each of the 16 sectors, (i) strict in-basin uniqueness with WBU's
  standard (Lemma U-type global bound + Hessian kernel = orbit), on X_R and then with X_L at the record's declared
  options; (ii) unbroken group at the vacuum. P1 survives iff the uniqueness set is exactly the B class (or contains
  B-I-I) and B-I-I is its unique most-symmetric member, at every TSN carrier, without a declared X_L mass.

**P2. Uniqueness ∩ CS integrality.** [R pieces; pair not screened] The two filters (f2) {B class} and (e)
{A-I-I, B-I-I} meet in exactly B-I-I. But G removed the only reason for CS integrality, and DN F8 flags the CS
filter as SM-circular for ℤ₃ sectors. Listed for completeness; prior very low unless P1's test also finds an
independent reason for integrality.

**P3. Basin-level quantum measure** [I]. Now that the sectors are basins of one YM energy, a weight could be the
basin's Gaussian width (the YM Hessian determinant at each flat connection — Ray–Singer torsion of L(3,1) twisted by
the class). It is not an energy (S-ii) and is computable exactly (Ray–Singer torsion of lens spaces is known in closed
form). But a one-loop determinant is the one-loop free energy in disguise: risk of being NG's energetic route
re-labelled. Kill: compute the torsion weights for the 16 classes; if B-I-I is not the maximum, CLOSED; if it is,
check it is not just NG's ordering.

## 2. Recommendation

Run P1's kill test first (about an hour of compute; pre-register before computing anything sector by sector). P3
second (closed-form torsion, cheap). P2 only as a by-product. Prior: low for each; a CLOSED P1 would still close the
last REFORMULATION residue in DN (f2).
