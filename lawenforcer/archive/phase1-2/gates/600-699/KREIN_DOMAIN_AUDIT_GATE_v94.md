# Gate 642: the Krein/domain item — input, consequence, and the Π₁-versus-Π_∞ question (v94)

**Planned certificate:** `scripts/642_krein_domain_audit.py`

**Registration frozen on 2026-08-17 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  The
monolith, `FOUNDATION_CONTRACT_v94.md`, `LOGICAL_CHAIN_v94.md`, `ledger/`, the
predictions ledger and the Gate 638--641 notes are read-only inputs.

**A hand scout preceded this registration and is disclosed in §2.**  **What is
registered blind: the adjudication of Obligation 4, and therefore the exit.**

## 1. Question

`S1-SA` names six sub-items.  Gates 638, 639 and 641 removed three (trace
prescription, cutoff moments, phase ledger); Gate 640 confirmed one as a
genuine input.  `Lambda` is fixed by the determinant stack and the operator
inherits `AX-PHYS`.  One remains untested: **the fundamental symmetry, Hilbert
topology and closed domain** — the Krein/polarization package.

Two questions, and the second was not anticipated when this arc began:

> Is the Krein/domain choice an input, and is it consequence-free?
> And is the definitizability leg of `thm:krein-jtrace` stated for the right
> Krein index?

## 2. Disclosed scout

1. **It is an input, and the obstruction is proved.**  `S0-KREIN`: the
   homogeneous pseudo-Riemannian fibre determines no `GL^+(4,R)`-invariant
   positive majorant; an observer/Cartan polarization gives one but breaks
   boosts.  Gate 603 adds that oriented, time-oriented metric data and finite
   jets supply no Lorentz-natural observer.  Gate 604 exhibits a benchmark
   without selecting it.  **This is a canonicity obstruction, not
   nonexistence** — so the expected answer to the first question is "input,
   and it stays".
2. **Consequence-freeness is claimed, and it is the load-bearing claim.**
   `thm:krein-jtrace`(3): the `J`-regularised trace's `Lambda -> infty`
   expansion carries *"the **same** local Seeley--DeWitt coefficients `a_2n` as
   the definite Euclidean case … differing only by a finite-rank,
   exponentially-`Lambda`-suppressed correction with no new positive power of
   `Lambda`."*  Everything local downstream rests on this.
3. **But it is conditional on three declared hypotheses**, of which (H1) is
   *"the negative-norm defect is the single conformal sector (no proliferation
   across Kaluza--Klein levels)"*, and its definitizability leg is qualified
   *"automatic in `Pi_1`"*, citing Langer.
4. **Gate 576 recorded a foundational correction in the other direction.**  Its
   ledger entry states: the DeWitt supermetric on `Sym^2(R^4)` has signature
   `(9,1)` with the negative direction exactly the trace mode (overlap
   `1.000000`), and **`K_- = L^2(M, E_-)` is infinite-rank, hence `Pi_infty`** —
   described there as *"the committed foundational correction"*.

**The tension the scout cannot resolve:** Langer's definitizability results are
for `Pi_kappa` with finite `kappa`.  If the physical Krein space is
`Pi_infty`, the parenthetical "automatic in `Pi_1`" does not cover it.  Note
these may be reconcilable: (H1) plausibly asserts a single conformal
*direction* rather than a finite-dimensional negative subspace, and one
direction carried by an `L^2(M)` of modes is `Pi_infty` while still being "one
sector".  **In that reading (H1) is true and only the `Pi_1` qualifier is
wrong.**  The scout does not know which.

**Not scouted:** whether the monolith records the `Pi_infty` correction at
all, and how the tension adjudicates.

## 3. Obligation 1 — anchors

Quote, not paraphrase: `S0-KREIN`'s obstruction; `thm:krein-jtrace`'s three
hypotheses and three conclusions, including the `Pi_1` qualifier; Gate 576's
`Pi_infty` finding and its "committed foundational correction" wording.
Failure is `EXIT C`.

## 4. Obligation 2 — input status

Confirm the Krein/domain item is a genuine input by the standard of this arc:
a proved obstruction rather than an unattempted derivation.  Report whether the
obstruction is to *canonicity* or to *existence*, and do not conflate them.

## 5. Obligation 3 — consequence

Report what depends on the choice.  `thm:krein-jtrace`(3) claims the local
`a_2n` are unchanged.  State whether that claim is unconditional or rests on
(H1)--(H3), and classify the item as consequence-free, split, or consequential
accordingly.

## 6. Obligation 4 — Π₁ versus Π_∞ (BLIND, and the reason this gate exists)

Determine:

1. whether the monolith records the `Pi_infty` correction anywhere;
2. whether `thm:krein-jtrace`'s "automatic in `Pi_1`" is consistent with a
   `Pi_infty` physical Krein space;
3. if not, whether the theorem's definitizability leg has an independent
   argument valid in `Pi_infty`, or whether the qualifier is simply stale.

Three outcomes, all live:

- **reconciled** — (H1) means one *sector*, the `Pi_1` remark is a side comment
  about an easier case, and definitizability is established independently;
- **stale qualifier** — the physical space is `Pi_infty`, the `Pi_1`
  parenthetical does not apply, and the citation is owed a correction, but the
  conclusion survives on other grounds;
- **gap** — definitizability, and hence conclusions (1)--(3), rest on a `Pi_1`
  claim that the committed content contradicts.

**The certificate must not soften a `gap` finding and must not manufacture
one.**  `thm:krein-jtrace`(3) is what carries every local coefficient in the
programme through the Krein structure; a genuine gap there is a foundational
finding, and an imagined one would be a serious false alarm.

## 7. Obligation 5 — classification and scope of any finding

State the item's classification, and if Obligation 4 returns anything other
than *reconciled*, state precisely which downstream claims inherit the defect
and which do not.

## 8. Scope

No metric, profile or Gate-583 observable.  No edit to the monolith, contract,
chain or predictions ledger.  This gate does not attempt to prove or disprove
definitizability in `Pi_infty`; it audits what the committed record states and
whether the statements are mutually consistent.  Any repair is an author
decision.

## 9. Registered exits

1. **EXIT K — INPUT, CONSEQUENCE-FREE, CONSISTENT:** the item is a genuine
   input whose choice does not reach the local coefficients, and the
   `Pi_1`/`Pi_infty` question reconciles.
2. **EXIT Q — STALE QUALIFIER:** as EXIT K, but the `Pi_1` parenthetical does
   not cover the physical space and is owed a correction; the conclusion
   survives.
3. **EXIT G — DEFINITIZABILITY GAP:** the committed content asserts
   `Pi_infty` while the theorem's definitizability leg rests on `Pi_1`, with no
   independent argument.  A foundational finding.
4. **EXIT H — NOT ADJUDICABLE** from the committed text.
5. **EXIT C — ANCHOR FAILURE.**
6. **EXIT P — PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 10. Audited evaluation record (2026-08-17)

```text
19/19 checks passed
EXIT K -- INPUT, CONSEQUENCE-FREE, CONSISTENT
COMMON_ID=sc642-b876bea3797293df3112
PAYLOAD_SHA256=b876bea3797293df3112f8f787503972c2ecd4464f3fa1eb41ce16a9f7e1703b
```

### 10.1 Input status — genuine, and the obstruction is to canonicity

`S0-KREIN` is a **proved obstruction**, not an unattempted derivation: no
`GL^+(4,R)`-invariant positive majorant exists, and an observer/Cartan
polarization supplies one only by breaking boosts.  The contract's own wording
is exact and this gate endorses it — *"a canonicity obstruction, not
nonexistence"*.  An invariant choice **cannot** exist; a non-invariant one
does.

**The item stays in `AX-SA`.**  It is the second of the six to be confirmed as
a real input, after the boundary conditions.

### 10.2 Consequence — free, but conditionally

`thm:krein-jtrace`(3) is the load-bearing claim: the `J`-regularised trace's
`Lambda -> infty` expansion carries **the same** local Seeley--DeWitt
coefficients as the definite Euclidean case, differing only by a finite-rank,
exponentially-suppressed correction with no new positive power of `Lambda`.
Everything local downstream passes through it.

That claim is **conditional on (H1)--(H3)**, not unconditional, so the item is
consequence-free precisely in the regime those hypotheses describe — and the
regime where they fail is separately registered as `S3-LOR` `[OPEN]`.

### 10.3 The Π₁ / Π_∞ question — reconciled, and the paper got there first

This gate was registered because `thm:krein-jtrace` qualifies its
definitizability leg *"automatic in `Pi_1`"* while Gate 576 recorded
`K_- = L^2(M, E_-)` as infinite-rank, hence `Pi_infty`, calling it *"the
committed foundational correction"*.  Langer's results are for finite `kappa`.

**The concern was legitimate and is already answered in the monolith.**  The
paper states, in terms:

> *"formulation corrected in Remark~`rem:conformal-index-correction`: the
> global index is countably infinite, **not `Pi_1`**, but each mode rotates and
> the rotated trace converges … genuinely `Pi_infty`: the `J`-negative index
> grows as `Lambda^{10}` … **Langer's automatic definitisability holds only for
> finite index**."*

`rem:conformal-index-correction` then pins the exact conflation: the negative
**bundle rank** of the DeWitt metric is one (the conformal line `E_-`,
pointwise), while the negative **Krein index** is infinite.  Those are
different objects and the definition had run them together.  The audit behind
it is scripts 203/204 with two standalone problem notes.

Three things make this a clean reconciliation rather than a patch:

1. the correction is **explicit** and names the superseded claim;
2. it supplies a **replacement argument** — mode-wise rotation with a
   convergent rotated trace — rather than deleting the `Pi_1` shortcut and
   leaving a hole;
3. **`thm:krein-jtrace` cites the correction itself**, so a reader of the
   theorem is not left holding the bare `Pi_1` qualifier.

The `Pi_1` phrase remains in place, but it is superseded at the point of use.
**No finding.**

### 10.4 Disclosed tightening

The first run returned the same exit at 18/18, but two load-bearing booleans
passed through loose disjuncts — `"infinite-rank" in T and "Krein" in T`, both
words appearing anywhere in a 463-page document, and a citation test that only
checked author names were present somewhere.  Given three string-matching
near-misses earlier in this arc, the values were verified by hand before the
exit was accepted.

Both proved genuinely true — `\Pi_\infty` occurs twice in the monolith, and the
correction remark exists with the resolution stated — but the checks were
replaced with precise tests naming the objects, so the record shows *why* the
gate passed rather than merely *that* it did.  An earlier grep of mine had
missed `\Pi_\infty` through a bad pattern, which is what created the apparent
tension in the first place: **the document was right and the search was wrong.**

### 10.5 Classification

**Input; consequence-free in its stated regime; internally consistent.**

`AX-SA` is now fully audited: six sub-items, **three removed** (trace
prescription g.638, cutoff moments g.639, phase ledger g.641), **two confirmed
as genuine inputs** (boundary conditions g.640, Krein/domain g.642), and one
(`Lambda`) fixed by the determinant stack, with the operator inheriting
`AX-PHYS`.

### 10.6 Scope

No monolith, contract, chain or predictions-ledger edit; nothing is owed from
this gate.  It did not attempt to prove or disprove definitizability in
`Pi_infty`, and takes no position on `S3-LOR`, which remains `[OPEN]`.
