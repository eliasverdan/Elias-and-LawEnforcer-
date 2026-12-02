# Gate 645: is the reduced action bounded below? — and what it turns out to be (v94)

**Planned certificate:** `scripts/645_weyl_functional.py`

**Registration frozen on 2026-08-17 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  The
monolith, `RIEM_L2_REDUCTION_GATE_v94.md`,
`GAUSS_BONNET_COERCIVITY_GATE_v94.md`, `COMPACTNESS_CENSUS_GATE_v94.md`,
`ledger/` and the predictions ledger are read-only inputs.

**A hand scout preceded this registration and is disclosed in full in §2.**
The cancellation and the resulting form were computed before the exits were
fixed.  **What is registered blind: Obligation 4 — whether the record supports
the conformal explanation — and the exit.**

## 1. Question

Gate 644 reduced the obstruction to *one missing inequality* and named the
condition under which it would collapse further: if the reduced action

```text
S = (3/4) int R^2 - 9 int|E|^2 + 32 pi^2 (-7/4) chi
```

were bounded below, then `int|E|^2` would be controlled by `int R^2` and the
whole problem would become "bound `int R^2`".

> Is the reduced action bounded below?

## 2. Disclosed scout

Gate 644 eliminated `|W|^2` using Gauss--Bonnet.  Eliminating `|E|^2` instead
gives something the previous gate did not see.

From `32 pi^2 chi = int((1/6)R^2 - 2|E|^2 + |W|^2)`,

```text
int|E|^2 = (1/2)[ (1/6) int R^2 + int|W|^2 - 32 pi^2 chi ]
```

Substituting into `S = a int R^2 + b int|E|^2 + g int|W|^2`:

```text
coefficient of int R^2   =  a + b/12   =  11/24 - 11/24  =  0     <-- VANISHES
coefficient of int|W|^2  =  b/2 + g    =  -11/4 - 7/4    =  -9/2
topological              =  -16 b      =  +88 pi^2 chi
```

so

```text
S  =  -(9/2) int|W|^2  +  88 pi^2 chi .
```

**The `R^2` term cancels identically**, because `a = -b/12` exactly — the
committed `a` and `b` share the factor 11 and stand in the ratio `1 : -12`.

**Three consequences the scout draws, to be tested here:**

1. **Boundedness below: NO.**  `int|W|^2 >= 0`, so `S <= 88 pi^2 chi`: the
   action is bounded **above**, and unbounded **below** as `int|W|^2` grows.
   Gate 644's conditional therefore never fires.
2. **But finiteness is the hypothesis actually used.**
   `thm:action-to-ade` chains *finite action*, not *bounded below*.  And
   **finite action here means exactly `int|W|^2 < infinity`** — so the Weyl
   half of `Riem ∈ L²` comes free.
3. **The remaining gap is purely scalar.**  Substituting the same relation
   into `|Rm|^2 = |W|^2 + 2|E|^2 + R^2/6` gives

   ```text
   int|Rm|^2 = 2 int|W|^2 + (1/3) int R^2 - 32 pi^2 chi
   ```

   so with `int|W|^2` finite, **`Riem ∈ L²` holds if and only if
   `int R^2 < infinity`.**

**Why the cancellation might be forced rather than accidental.**  In four
dimensions the conformally invariant quadratic curvature functional is exactly
`int|W|^2`, modulo Gauss--Bonnet.  An action that reduces to `int|W|^2` plus
topology is therefore conformally invariant.  Gate 533's surviving correction
records that `gamma = 0` is automatic by Wess--Zumino consistency *"holding
here because the content is conformally coupled"*.  If that is the same fact,
the cancellation is structural.  **This is registered blind: the certificate
must test whether the record supports the identification, not assume it.**

## 3. Obligation 1 — anchors

Reproduce `(a,b,g)`, the Gauss--Bonnet vector, the 4d decomposition, and Gate
644's reduced pair `(3/4, -9)`.  Failure is `EXIT C`.

## 4. Obligation 2 — the cancellation and the Weyl form

Derive symbolically, not by assertion: `a + b/12 = 0`; the coefficient `-9/2`;
the topological term `88 pi^2 chi`.  Report `a = -b/12` exactly and the shared
factor.

**Cross-check, required:** Gate 644's form and this one must be the *same
functional*.  Verify by substituting the Gauss--Bonnet relation into Gate 644's
`(3/4) int R^2 - 9 int|E|^2 + 32 pi^2 (-7/4) chi` and recovering
`-(9/2) int|W|^2 + 88 pi^2 chi` identically.  A mismatch is `EXIT C` — two
eliminations of the same identity cannot disagree.

## 5. Obligation 3 — the question as asked

Answer it directly: is `S` bounded below?  Report that `S <= 88 pi^2 chi` and
that unboundedness below follows from `int|W|^2` being unbounded above, and
state plainly that **Gate 644's conditional does not fire.**

## 6. Obligation 4 — is the cancellation forced? (BLIND)

Test whether the committed record supports the conformal reading: that the
content is conformally coupled, that `gamma = 0` is automatic by Wess--Zumino
consistency, and that a 4d conformally invariant quadratic curvature functional
is `int|W|^2` modulo Gauss--Bonnet.

Three outcomes: **forced** (the record supports it and the cancellation is a
consequence of conformal coupling); **consistent but unproved** (the record
contains the ingredients but no committed statement joins them); **accidental**
(nothing supports it).  Do not upgrade "consistent" to "forced".

## 7. Obligation 5 — the payoff, and its limit

State the two-line consequence:

- finite action `⟹ int|W|^2 < infinity` — **free**;
- `Riem ∈ L² ⟺ int R^2 < infinity` — **the whole remaining gap**.

And state the limit plainly: **this does not close the obstruction.**  It
removes one of the two missing bounds and identifies the other exactly.  No
compactness theorem is proved, `int R^2` is not bounded here, and `D1-ADE`
remains a declared input.

## 8. Scope

No metric, profile or Gate-583 observable.  No edit to the monolith, contract,
chain or predictions ledger; the ADE trade stands under every outcome.  Any
promotion is an author decision.

## 9. Registered exits

1. **EXIT W — THE ACTION IS THE WEYL FUNCTIONAL:** the cancellation is exact,
   the cross-check holds, `S` is bounded above and not below, finite action
   supplies `int|W|^2 < infinity`, and the remaining gap is exactly
   `int R^2 < infinity`.
2. **EXIT B — BOUNDED BELOW:** contrary to the scout, `S` is bounded below and
   Gate 644's conditional fires.
3. **EXIT A — CANCELLATION ACCIDENTAL:** the arithmetic holds but Obligation 4
   finds no support for the conformal reading; the result stands as a numerical
   coincidence of the committed coefficients.
4. **EXIT C — ANCHOR FAILURE**, including any mismatch between the two
   eliminations.
5. **EXIT P — PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 10. Audited evaluation record (2026-08-17)

```text
21/21 checks passed
EXIT W -- THE ACTION IS THE WEYL FUNCTIONAL
COMMON_ID=sc645-5bc8a6b037e2d678a008
PAYLOAD_SHA256=5bc8a6b037e2d678a0080702ef88a681de59f82551a77b79ef4e6f33e7a08a7e
```

### 10.1 The cancellation is exact

```text
a + b/12  =  11/24 - 11/24  =  0          a = -b/12 exactly, ratio 1 : -12
S  =  -(9/2) int|W|^2  +  88 pi^2 chi
```

Both `a` and `b` carry the factor 11, and the `R^2` coefficient vanishes
identically on eliminating `|E|^2`.  **The committed `a_4` gravitational action
is, modulo topology, minus the Weyl functional.**

**Cross-check passed.**  Substituting the same Gauss--Bonnet relation into Gate
644's `(3/4) int R^2 - 9 int|E|^2 + 32 pi^2 (-7/4) chi` recovers
`-(9/2) int|W|^2 + 88 pi^2 chi` identically.  Two eliminations of one identity
agree, as they must.

### 10.2 The question as asked: NO

`int|W|^2 >= 0` and its coefficient is negative, so

```text
S <= 88 pi^2 chi ,       S -> -infinity as int|W|^2 -> infinity .
```

**The reduced action is bounded above and is not bounded below.**  Gate 644's
conditional — which would have collapsed the problem to bounding `int R^2` —
**never fires**, because it was premised on boundedness below.

### 10.3 But finiteness was the right hypothesis all along

`thm:action-to-ade` chains *finite action*, not *bounded below*.  And since `S`
**is** the Weyl functional plus topology,

```text
S finite  <=>  int|W|^2 < infinity .
```

So the Weyl half of `Riem ∈ L²` comes **free** from the hypothesis already in
use.  Substituting the same relation into the decomposition,

```text
int|Rm|^2 = 2 int|W|^2 + (1/3) int R^2 - 32 pi^2 chi ,
```

whence, with `int|W|^2` finite,

> **`Riem ∈ L²`  ⟺  `int R^2 < infinity`.**

The gap that began this arc as "control the traceless-Ricci direction of an
indefinite three-term form" is now **one bound on the scalar curvature**.

### 10.4 What this does not do

It does **not** close the obstruction.  `int R^2` is not bounded here, no
compactness theorem is proved, and `D1-ADE` remains a declared input.  The ADE
trade stands unchanged and was not relied on.

### 10.5 Disclosed correction — Obligation 4, and a circular guard

Run 1 returned Obligation 4 as **FORCED**.  It tested only whether the
*ingredients* of the conformal explanation were present — a "conformally
coupled" statement, `gamma = 0` automatic, Wess--Zumino cited — and the guard
check then re-tested those same three booleans, so it **validated itself
circularly**.

The registration defines "forced" as requiring a committed statement *joining*
conformal coupling to the vanishing of the `R^2` coefficient.  Testing for that
directly:

```text
"Weyl functional"                       occurrences in the monolith:  0
"conformally invariant action"                                        absent
"R^2 coefficient vanishes"                                            absent
```

**No such statement exists.**  The ingredients are on the record; the
identification made here is **new**, not committed.  Obligation 4 is therefore
**CONSISTENT BUT UNPROVED**, and the registration's instruction not to upgrade
"consistent" to "forced" is honoured.

The exit is unaffected — `EXIT W` requires only the exact cancellation — but
the *reason* would have been overstated, which is the part that matters.

### 10.6 The open question, one level deeper again

1. **Why does the `R^2` coefficient vanish?**  The conformal reading is
   plausible and unproved.  If conformal coupling forces it, the Weyl form is
   structural rather than a coincidence of the committed coefficients — worth
   settling, because a structural reason would survive changes to the content.
2. **What bounds `int R^2`?**  Unchanged from Gate 644, and now the *only*
   thing between finite action and `Riem ∈ L²`.

### 10.7 Scope

No monolith, contract, chain or predictions-ledger edit.  No compactness
theorem proved or claimed.  Any promotion is an author decision.
