# Gate 646: does the trace of the field equations bound `∫R²`? (v94)

**Planned certificate:** `scripts/646_trace_equation.py`

**Registration frozen on 2026-08-17 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  The
monolith, `WEYL_FUNCTIONAL_GATE_v94.md`, `RIEM_L2_REDUCTION_GATE_v94.md`,
`COMPACTNESS_CENSUS_GATE_v94.md`, `GAUSS_BONNET_COERCIVITY_GATE_v94.md`,
`ledger/` and the predictions ledger are read-only inputs.

**A hand scout preceded this registration and is disclosed in full in §2.**
**What is registered blind: Obligations 3, 4 and 5 — whether the committed
action supplies the needed terms, whether the configurations are on-shell, and
the circularity verdict — and therefore the exit.**

## 1. Question

Gate 645 left exactly one thing between finite action and `Riem ∈ L²`:

> `Riem ∈ L²`  ⟺  `int R^2 < infinity`.

Gate 643 censused "trace of the equations of motion" as a candidate source and
marked it **not bounding**, with the note that no committed statement converts
it into an a priori `L^2` bound.  **That census ran before Gate 645.**  This
gate asks whether Gate 645's result changes it.

## 2. Disclosed scout

**The mechanism.**  In four dimensions `int|W|^2` is conformally invariant, so
its metric variation — the Bach tensor — is **traceless**.  Gate 645 showed the
committed `a_4` gravitational term *is* `-(9/2) int|W|^2` modulo topology.
**Therefore the `a_4` term contributes nothing to the trace of the field
equations.**

The trace equation is then supplied by the remaining terms alone.  For an
action of the schematic form

```text
S = f_4 Lambda^4 int sqrt(g)  +  f_2 Lambda^2 int sqrt(g) R  +  f_0 (-9/2) int sqrt(g)|W|^2  +  topological
```

the trace of `delta S / delta g` gives, with the Weyl term dropping out,

```text
alpha f_4 Lambda^4  +  beta f_2 Lambda^2 R  =  0        =>   R = const .
```

**An algebraic relation, not a differential one** — precisely because the
quadratic-curvature sector is conformally invariant.  That is what Gate 645
unlocked and what Gate 643 could not have seen.

**The closure the scout proposes.**

1. finite action ⟹ `int|W|^2 < infinity`  (Gate 645);
2. trace equation ⟹ `R = const`;
3. finite action ⟹ `vol < infinity`  (from the `Lambda^4` term, if `f_4 != 0`);
4. hence `int R^2 = R^2 vol < infinity`;
5. hence `int|Rm|^2 = 2 int|W|^2 + (1/3) int R^2 - 32 pi^2 chi < infinity`;
6. hence **`Riem ∈ L²`**.

**Why the scout believes this is not circular.**  It uses the field equations,
finite action and the volume term.  It does **not** use `Ric = 0` or
`Riem ∈ L²`.  `R = const` is far weaker than Ricci-flatness and is *derived*
rather than assumed.  K4 should not fire.

**Not scouted, and registered blind:** whether the committed action actually
carries `a_0` and `a_2` with non-vanishing moments in the relevant
four-dimensional reading; whether the degeneration sequence is on-shell; and
whether a circularity this gate has not anticipated is present.

## 3. Obligation 1 — anchors

Reproduce Gate 645's `S = -(9/2) int|W|^2 + 88 pi^2 chi` and the decomposition
`int|Rm|^2 = 2 int|W|^2 + (1/3) int R^2 - 32 pi^2 chi`; and quote Gate 643's
census entry marking the EOM route not-bounding, with its date relative to Gate
645.  Failure is `EXIT C`.

## 4. Obligation 2 — Bach tracelessness, derived not asserted

Establish that the metric variation of a conformally invariant functional is
traceless, and hence that the `a_4` term drops out of the trace equation.  This
is a mathematical fact and must be argued as one; do not rest it on the
record's mention of "Bach-flat", which describes the *conclusion* class.

## 5. Obligation 3 — does the committed action supply the terms? (BLIND)

Determine whether `a_0` (cosmological) and `a_2` (Einstein--Hilbert) appear in
the committed four-dimensional action with moments that are not asserted to
vanish.  If either is absent or its moment is zero, the trace equation does not
close and the route fails — report that plainly.

## 6. Obligation 4 — are the configurations on-shell? (BLIND)

The trace equation holds only on solutions.  `thm:action-to-ade` speaks of the
*stable isolated saddle class*.  Determine whether the degeneration sequence the
compactness argument runs over is on-shell in the committed setting, or whether
on-shell-ness is an additional premise.  **If it is an additional premise, say
so** — the route would then close only for on-shell sequences, which is a real
restriction and must not be buried.

## 7. Obligation 5 — the circularity verdict (BLIND)

Test the route against K4 exactly as Gate 643 did: does it use `Ric = 0` or
`Riem ∈ L²` upstream of `thm:action-to-ade`'s lemma?

**A specific trap to avoid, named in advance:** the record describes the
relevant saddles as *"Ricci-flat, anti-self-dual hyper-Kähler/Bach-flat"*.
That is a description of the **conclusion class** — the ALE bubbles the
argument is trying to establish.  Using it as a premise would be exactly the
circularity K4 guards.  The trace equation must be applied to a *general*
on-shell configuration in the degeneration sequence, not to the assumed-ALE
limit.  The certificate must check it has not done this.

## 8. Obligation 6 — honest scoping

If the route closes, enumerate every hypothesis it needs: on-shell,
`f_4 != 0`, `f_2 != 0`, the four-dimensional effective-action reading, and any
other.  A closure with four named premises is a real result but is not
unconditional, and must be reported with its premises attached.

## 9. Scope

No metric, profile or Gate-583 observable.  No edit to the monolith, contract,
chain or predictions ledger.  **The ADE trade stands under every outcome** —
even a full closure would be an *upgrade path* (`D1-ADE` `[AX]` → `[THM]`)
requiring separate author action, not an automatic change of status.

## 10. Registered exits

1. **EXIT Z — GAP CLOSED:** the trace equation gives `R = const`, the volume is
   bounded, `int R^2 < infinity` follows, and K4 does not fire.  The upgrade
   path for `D1-ADE` is open, with its premises named.
2. **EXIT H — HYPOTHESES MISSING:** the mechanism is sound but the committed
   record does not supply a needed term, moment or on-shell condition.  Name
   precisely what is missing.
3. **EXIT X — CIRCULAR:** the route requires the conclusion class.
4. **EXIT F — FAILS:** the trace equation does not give `R = const`.
5. **EXIT C — ANCHOR FAILURE.**
6. **EXIT P — PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 11. Audited evaluation record (2026-08-17)

```text
20/20 checks passed
EXIT H -- HYPOTHESES MISSING
COMMON_ID=sc646-d636315733f3c16ba79b
PAYLOAD_SHA256=d636315733f3c16ba79b6c44390b879d84bf05d2111a721707f0d8c65deebcb7
```

### 11.1 Disclosed registration error

**§1 of this registration attributes the "trace of the equations of motion"
census entry to Gate 643.  That is wrong: it is in Gate 644's Obligation-5
census of sources for `int R^2`, not Gate 643's census of sources for
`Riem ∈ L²`.**  The first run failed the anchor on that citation and returned
`EXIT C`.

The substantive point is unaffected — Gate 644 also ran before Gate 645, so the
EOM route was indeed censused as not-bounding before the Weyl form was known —
but the citation was wrong, and the certificate now checks and records the
correct provenance rather than the registered one.

### 11.2 The mechanism is sound

Argued from conformal invariance rather than taken from the record: for
`delta g = 2u g`, invariance of `I` gives
`0 = int (delta I/delta g) 2u g` for every `u`, hence
`g.(delta I/delta g) = 0` pointwise — **the variation of a conformally
invariant functional is traceless.**  For `I = int|W|^2` that variation is the
Bach tensor.

Since Gate 645 showed the committed `a_4` gravitational term **is**
`-(9/2) int|W|^2` modulo topology, it contributes **nothing** to the trace of
the field equations.  The trace equation is then supplied by `a_0` and `a_2`
alone and is **algebraic** in `R`:

```text
alpha f_4 Lambda^4 + beta f_2 Lambda^2 R = 0        =>   R = const
```

That is what Gate 645 unlocked and what the earlier census could not have seen:
before the Weyl identification, the quadratic sector would have contributed a
differential term and the trace equation would not have been algebraic.

### 11.3 It is not circular

The named trap — the record's *"Ricci-flat, anti-self-dual hyper-Kähler/
Bach-flat saddle"* — is a description of the **conclusion class**, the ALE
bubbles the argument exists to establish.  This route does not use it.  It
rests on conformal invariance plus the `a_0`/`a_2` terms and derives
`R = const`, which is far weaker than Ricci-flatness.

**K4 does not fire.**  This is the first candidate in the arc that is both
mechanism-sound and circularity-clean; Gates 643 and 644 found none.

### 11.4 But it does not close — four named premises

| premise | status |
|---|---|
| the four-dimensional effective-action reading | **the committed functional is on `Y^14`**, written `sum_{k<=14} Lambda^{14-k} f_{14-k} a_k`, not as a 4d `a_0/a_2/a_4` action |
| on-shell-ness of the degeneration sequence | an **additional premise**: a minimising or degenerating sequence need not consist of solutions |
| `f_4 != 0` | present, not asserted to vanish |
| `f_2 != 0` | present, not asserted to vanish |

The first two are the real ones.  The committed action is fourteen-dimensional,
so the schematic 4d action this route needs is an **effective reading** rather
than the committed functional as written; and the trace equation holds only on
solutions, while the compactness argument runs over a sequence whose members
are not established to be solutions.

**Neither is fatal, and neither is supplied.**

### 11.5 Where this leaves the question

The arc's position has changed shape again.  `int R^2` now has a **candidate
bound with a sound, non-circular mechanism**, conditional on four premises of
which two are substantive.  That is strictly better than Gate 644's "nothing
bounds `int R^2`", and strictly weaker than a closure.

The two questions worth taking next, in order:

1. **Is the degeneration sequence on-shell?**  If the compactness argument can
   be run over solutions — or if the relevant saddle class already guarantees
   it — premise two disappears.
2. **Does the `Y^14` action reduce to the schematic 4d form with non-vanishing
   `f_4`, `f_2`?**  This is a reduction question the framework may already
   answer elsewhere.

### 11.6 Scope

No monolith, contract, chain or predictions-ledger edit.  No compactness
theorem proved or claimed.  **The ADE trade stands** — and even a completed
closure would be an upgrade path (`D1-ADE` `[AX]` → `[THM]`) requiring separate
author action, not an automatic change of status.
