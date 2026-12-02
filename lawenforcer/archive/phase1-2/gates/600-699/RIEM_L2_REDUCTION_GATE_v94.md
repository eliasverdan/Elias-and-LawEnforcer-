# Gate 644: the `Riem ∈ L²` reduction — what exactly is missing? (v94)

**Planned certificate:** `scripts/644_riem_l2_reduction.py`

**Registration frozen on 2026-08-17 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  The
monolith, `GAUSS_BONNET_COERCIVITY_GATE_v94.md`,
`COMPACTNESS_CENSUS_GATE_v94.md`, `FOUNDATION_CONTRACT_v94.md`,
`LOGICAL_CHAIN_v94.md` and the predictions ledger are read-only inputs.

**A hand scout preceded this registration and is disclosed in full in §2.**
The reduction and its `lambda`-invariance were computed before the exits were
fixed.  **What is registered blind: Obligations 4 and 5 — whether the
boundedness-below premise is available, and what could bound `int R^2` — and
therefore the exit.**

## 1. Question

Gate 643 closed a seven-candidate census with `EXIT N` and left one question,
precisely stated:

> what supplies `Riem ∈ L²` without using `Ric = 0` or `Riem ∈ L²` upstream of
> `thm:action-to-ade`'s lemma?

This gate attacks it by first asking what is actually missing, rather than
searching for sources of a quantity whose obstruction has not been reduced.

## 2. Disclosed scout

Computed by hand before this registration.

**The 4d identities.**  With `E` the traceless Ricci and `W` the Weyl tensor,

```text
|Rm|^2  = |W|^2 + 2|E|^2 + R^2/6
32 pi^2 chi = int( |W|^2 - 2|E|^2 + R^2/6 )
```

The second is the Gauss--Bonnet theorem, and its coefficient vector
`(1/6, -2, 1)` in the basis `(R^2, |E|^2, |W|^2)` is **exactly the shift vector
Gate 529 used**.  That coincidence is the hinge.

**The reduction.**  Solving Gauss--Bonnet for `|W|^2` and substituting into the
action `a R^2 + b|E|^2 + g|W|^2` eliminates the Weyl term:

```text
S  =  (a - g/6) int R^2  +  (b + 2g) int|E|^2  +  32 pi^2 g chi
```

With the committed `(a,b,g) = (11/24, -11/2, -7/4)`:

```text
coefficient of int R^2   =  +3/4      (POSITIVE)
coefficient of int|E|^2  =  -9
```

**The `lambda`-invariance.**  Replacing `(a,b,g) -> (a,b,g) + lambda(1/6,-2,1)`
and then eliminating gives `a - g/6` and `b + 2g` **unchanged**.  The reduced
form is exactly invariant under the Gauss--Bonnet freedom.

**What the scout claims this means.**  Gate 529 found that no `lambda` makes
the three-term form definite.  The reduction says something stronger and
structural: **the Gauss--Bonnet freedom acts trivially on the physical content**,
so no `lambda` could ever have mattered.  Gate 643 showed GB is the combination
relating `|Rm|^2` to the Ricci sector; this shows it is also pure gauge on the
reduced problem.

**The counting.**  `Riem ∈ L²` needs `int R^2`, `int|E|^2` and `int|W|^2`
bounded.  Gauss--Bonnet supplies the third from the first two.  Finite action
with bounded `chi` supplies **one** bounded combination.  **Two bounds are
needed and one is available: the gap is exactly one inequality.**

**Not scouted, and registered blind:** whether boundedness below of the action
is available in the committed framework, and what if anything could bound
`int R^2`.

## 3. Obligation 1 — anchors

Reproduce exactly: `(a,b,g)`; the Gate-529 shift vector; the two 4d identities;
and the consistency of the shift vector with the Gauss--Bonnet identity.
Failure is `EXIT C`.

## 4. Obligation 2 — the reduction and its invariance

Derive `S = (a - g/6) int R^2 + (b + 2g) int|E|^2 + 32 pi^2 g chi` symbolically
rather than asserting it, report the two coefficients as exact rationals, and
**verify the `lambda`-invariance by direct substitution**.  State whether Gate
529's negative is thereby explained structurally.

## 5. Obligation 3 — the counting

State the count: three quantities needed, one supplied by topology, one
combination supplied by finite action, **one inequality missing**.  This is the
gate's deliverable regardless of Obligations 4 and 5.

## 6. Obligation 4 — is boundedness below available? (BLIND)

If the action is bounded below, then from `(3/4) int R^2 - 9 int|E|^2 >= -C`
one gets `9 int|E|^2 <= (3/4) int R^2 + C`: **`int|E|^2` is controlled by
`int R^2`, and the whole problem collapses to bounding `int R^2` alone.**

Determine whether boundedness below is available in the committed framework, or
whether it is an independent premise.  Note in advance that the positive `+3/4`
coefficient means the *scalar* sector is not where the classical conformal-factor
problem bites; the question is the `-9`.

**If boundedness below is an input, say so.**  Closing the obstruction with it
would then be a **trade** — `D1-ADE` replaced by a stability postulate — not a
derivation.  The certificate must classify it that way and must not present a
trade as a proof.

## 7. Obligation 5 — what could bound `int R^2`? (BLIND)

Census, against the same K4 circularity constraint as Gate 643: the `a_0`
volume term (`Lambda^4 * vol` finite ⟹ bounded volume); the `a_2`
Einstein--Hilbert term (`int R` bounded); the trace of the equations of motion;
conformal/Yamabe-type bounds; any other source the record exhibits.  For each,
report exhibited / K4-clean / whether it actually bounds `int R^2`.

## 8. Obligation 6 — honest classification

State which of these the outcome is, without blurring: a **derivation** of
`Riem ∈ L²`; a **trade** of `D1-ADE` for a more natural premise; or a
**sharpening** that leaves the gap open.  A trade is a legitimate and possibly
valuable result — the programme has just taken one — but it must be labelled.

## 9. Scope

No metric, profile or Gate-583 observable.  No edit to the monolith, contract,
chain or predictions ledger; the ADE trade stands under every outcome.  This
gate does not attempt to prove a compactness theorem.  Any promotion is an
author decision.

## 10. Registered exits

1. **EXIT B — REDUCED TO ONE SCALAR BOUND, SOURCE IDENTIFIED:** the reduction
   holds, boundedness below is available, and a K4-clean source bounds
   `int R^2`.  The route to `Riem ∈ L²` is open and named.
2. **EXIT T — TRADE, NOT DERIVATION:** the reduction holds and closes the
   obstruction, but only on a stability premise that is itself an input.
   `D1-ADE` would be exchanged, not eliminated.
3. **EXIT R — REDUCTION ONLY:** the reduction and its `lambda`-invariance hold
   and sharpen the problem to one missing inequality, but neither boundedness
   below nor an `int R^2` bound is available.
4. **EXIT F — REDUCTION FAILS:** the algebra does not work; the scout is wrong.
5. **EXIT C — ANCHOR FAILURE.**
6. **EXIT P — PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 11. Audited evaluation record (2026-08-17)

Final report, first run, no correction required:

```text
23/23 checks passed
EXIT R -- REDUCTION ONLY
COMMON_ID=sc644-2e90438a1d4e505aa6e7
PAYLOAD_SHA256=2e90438a1d4e505aa6e73ab791c3da94ae9ea776f9c5eb58062a0954fc1ab3c4
```

### 11.1 The reduction, and why Gate 529 never had a chance

Gate 529's shift vector **is** the Gauss--Bonnet coefficient vector
`(1/6, -2, 1)` in the `(R^2, |E|^2, |W|^2)` basis.  Eliminating `|W|^2` gives

```text
S = (3/4) int R^2  -  9 int|E|^2  +  32 pi^2 (-7/4) chi
```

with the `R^2` coefficient **positive**.  And the reduced form is **exactly
`lambda`-invariant**, verified by direct substitution at five values including
both Gate-529 breakpoints `-11/4` and `7/4`.

**This upgrades Gate 529's result from a computed negative to a structural
one.**  Gate 529 found that no `lambda` makes the three-term form definite.
The invariance says the Gauss--Bonnet freedom is **pure gauge on the physical
content**, so no `lambda` could ever have mattered.  Together with Gate 643's
finding that GB is also the combination relating `|Rm|^2` to the Ricci sector,
the same vector now blocks the problem in two independent ways.

### 11.2 The counting — the gate's actual deliverable

`Riem ∈ L²` requires `int R^2`, `int|E|^2` and `int|W|^2` bounded.
Gauss--Bonnet supplies the third from the first two.  Finite action with
bounded `chi` supplies **one combination** of the first two.

**Two bounds needed, one available.  The gap is exactly one inequality.**

That is a materially better-posed problem than the one this arc started with
("control the traceless-Ricci direction of an indefinite three-term form"),
and it survives regardless of Obligations 4 and 5.

### 11.3 Obligation 4 — boundedness below is not available

Not asserted anywhere in the record.  What the record carries instead is an
**indefinite structure with a Krein/GHP treatment** — which is precisely what
one builds when the form is *not* bounded below.  The phrase "conformal factor
problem" appears in the monolith, so this is a known feature rather than an
oversight.

One distinction worth preserving: after the reduction the `R^2` coefficient is
positive, so the *scalar* sector is not the difficulty here.  The `-9` sits on
the traceless Ricci.  That is a different object from the DeWitt trace mode the
Krein structure handles, and the two indefinitenesses should not be conflated.

### 11.4 Obligation 5 — nothing bounds `int R^2`

The survival criterion required a candidate to **bound the target**, stated up
front rather than bolted on — Gate 643's disclosed criterion bug.

| source | exhibited | K4-clean | bounds `int R^2` |
|---|---|---|---|
| `a_0` volume term (`Lambda^4 vol`) | yes | yes | **no** — bounds the volume |
| `a_2` Einstein--Hilbert (`int R`) | yes | yes | **no** — linear; Cauchy--Schwarz gives `int R^2 >= (int R)^2/vol`, a *lower* bound |
| trace of the equations of motion | yes | yes | **no** — no committed conversion to an a priori `L^2` bound |
| conformal / Yamabe-type bound | no | — | **no** — none exhibited |

The `a_2` failure is worth naming precisely: `int R` bounded and volume bounded
give a lower bound on `int R^2`, which is the wrong direction.

### 11.5 Classification — a sharpening, and it is labelled as one

**SHARPENING ONLY.**  The reduction and its invariance hold; the gap is now
exactly one inequality; but neither boundedness below nor an `int R^2` bound is
available, so the obstruction does not close and no trade is on offer either.
`EXIT B` and `EXIT T` both fail to fire, and neither is reported as if it had.

The conditional is recorded even though it does not fire, because it names the
shape of any future closure: **with boundedness below,
`9 int|E|^2 <= (3/4) int R^2 + C`, and the whole problem would collapse to
bounding `int R^2` alone.**

### 11.6 The open question, restated one level deeper

Gate 643 left: *what supplies `Riem ∈ L²`?*  This gate replaces it with a
sharper pair:

1. **Is the reduced action bounded below?**  Currently no, and the Krein
   structure exists because of a related indefiniteness — so this is a real
   structural question, not a gap in the write-up.
2. **What bounds `int R^2`?**  With (1), this alone closes the obstruction.

### 11.7 Scope

The ADE input-trade stands under this outcome and is unaffected.  No
predictions-ledger row promoted, retired, un-parked or rescoped; no monolith,
contract or chain edit.  This gate proved no compactness theorem and claims
none.
