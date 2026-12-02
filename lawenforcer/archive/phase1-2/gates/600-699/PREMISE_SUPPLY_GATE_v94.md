> # PARTLY STALE — the framing is SUPERSEDED
> **Withdrawn:** this gate's framing of the missing premise as "the matter
> stress tensor is traceless". There is no separate matter action to vary —
> the content sits inside the heat coefficients. **Stands:** the premise-supply
> audit itself and its verdict on Gate 646. **Successor:**
> `A2_TRACE_CONTENT_GATE_v94.md` §10.3.

# Gate 647: are Gate 646's premises supplied? (v94)

**Planned certificate:** `scripts/647_premise_supply.py`

**Registration frozen on 2026-08-17 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  The
monolith, `TRACE_EQUATION_GATE_v94.md`, `WEYL_FUNCTIONAL_GATE_v94.md`,
`D5_MOMENT_LEDGER_AUDIT_GATE_v94.md`, `ledger/` and the predictions ledger are
read-only inputs.

**A hand scout preceded this registration and is disclosed in full in §2.**
**What is registered blind: Obligation 5 — whether conformally coupled matter
disturbs the trace equation — and the final verdict of Obligation 6, and
therefore the exit.**

## 1. Question

Gate 646 found a sound, non-circular mechanism bounding `int R^2`, conditional
on four premises.  Two were substantive: the four-dimensional
effective-action reading, and on-shell-ness of the configurations.

> Are those premises supplied by the committed record?

**A warning to this gate, recorded before it runs.**  If every premise is
supplied, the consequence is that the `Riem ∈ L²` obstruction closes and
`D1-ADE` becomes derivable — the largest result this arc could produce, and
therefore the one most in need of scepticism.  This session has already
produced five self-caught errors, several of which pointed toward the
flattering answer.  **The certificate must test each premise against the
record, not against the desirability of the conclusion.**

## 2. Disclosed scout

**Q1 — on-shell.**  `thm:action-to-ade` reads: *"Every **stable isolated**
spectral-action boundary bubble … is a Ricci-flat Kähler, crepant, ALE
four-manifold of ADE type"*, concluding *"as a theorem in the **stable isolated
saddle class**"*.  Saddles are critical points, hence solutions.  The scout
therefore expects premise (ii) to be **supplied within the theorem's own
scope**, and to have been an artefact of Gate 646 imagining a minimising
sequence where the theorem quantifies over saddles.

**Q2 — the four-dimensional reading.**  The record supplies it explicitly:

- the expansion `S ⊃ f_6 Lambda^12 a_2 + f_5 Lambda^10 a_4 + …`;
- `thm:spectral-EH`, giving the Einstein--Hilbert term from `a_2` with the
  explicit coefficient `f_6 Lambda^12 d_S Vol(F) / (6(4 pi)^7)`;
- `eq:starobinsky-action`, an effective four-dimensional action on `X^4`.

So the moments this route needs are `f_7` (volume/`a_0`), `f_6`
(Einstein--Hilbert/`a_2`) and `f_5` (quadratic/`a_4`) — **not** the `f_4`,
`f_2` of Gate 646's four-dimensional naming, which was wrong.  And those are
exactly the moments Gate 639 established as **computed**:
`f_5 = 2.13955(8)`, `f_6 = 2.7729915(20)`, `f_7 = 9.5457351(30)`, all nonzero.

**An unexpected cross-check.**  `prop:a4-starobinsky` states that in the
effective action *"the Einstein--Hilbert term is present, supplied by `a_2`;
the `R_X^2` term is **not**"*.  That is Gate 645's vanishing `R^2` coefficient,
reached by a different route and **already in the record in different
language**.  Gate 645's identification is therefore less novel than it
appeared, and this gate must say so.

**Not scouted:** whether the matter sector disturbs the trace equation, and
whether any premise fails on inspection.

## 3. Obligation 1 — anchors

Quote Gate 646's four premises and its `EXIT H`; quote `thm:action-to-ade`'s
saddle-class scope; quote the expansion and `thm:spectral-EH`.  Failure is
`EXIT C`.

## 4. Obligation 2 — Q1, on-shell

Determine whether the objects `thm:action-to-ade` quantifies over are critical
points.  If they are, state that Gate 646's premise (ii) was **mis-posed**, not
merely unsupplied, and say why.

## 5. Obligation 3 — Q2, the reduction and the moments

Establish that the four-dimensional effective action exists in the record with
`a_0`, `a_2` and `a_4` slots; identify the correct moment names; and verify
from Gate 639's values that each is **nonzero**.  Record that Gate 646's `f_4`,
`f_2` naming was wrong and correct it.

## 6. Obligation 4 — the cross-check, and a novelty correction

Verify that `prop:a4-starobinsky` independently asserts the absence of a
dynamical `R_X^2` term.  **State plainly that Gate 645's result was, in this
respect, already known to the framework in different language**, and that its
contribution is the identification of the surviving functional as
`-(9/2) int|W|^2 + 88 pi^2 chi`, not the vanishing itself.

## 7. Obligation 5 — matter (BLIND)

The trace equation receives the trace of the matter stress tensor.  Determine
whether the committed matter sector is conformally coupled — in which case its
stress tensor is traceless and the equation is undisturbed — or whether it
contributes a term that must be carried.  Report either way; a nonzero matter
trace does not necessarily break the route, but it changes what `R = const`
becomes.

## 8. Obligation 6 — the verdict (BLIND)

State, premise by premise, whether Gate 646's route closes.  If it does, state
the conclusion in its exact conditional form and enumerate every hypothesis
that remains, including the K3-type compactification and spin-c completion
already assumed upstream.

**Binding:** a closure here bounds `int R^2` and hence gives `Riem ∈ L²`; it
does **not** by itself re-derive ADE-ness, which additionally needs
`thm:finite-action-crepant-ade-closure`'s further hypotheses.  The certificate
must not report "D1-ADE is now a theorem" — only that its analytic step's
missing bound is or is not supplied.

## 9. Scope

No metric, profile or Gate-583 observable.  No edit to the monolith, contract,
chain or predictions ledger.  **The ADE trade stands regardless**; converting
any result here into a status change is an author decision requiring its own
propagation.

## 10. Registered exits

1. **EXIT S — ALL PREMISES SUPPLIED:** on-shell holds in scope, the 4d
   reduction and nonzero moments are in the record, matter does not obstruct,
   and the `int R^2` bound follows in its stated conditional form.
2. **EXIT H — A PREMISE STILL MISSING:** named precisely.
3. **EXIT X — CIRCULAR:** the supply of some premise depends on the conclusion.
4. **EXIT C — ANCHOR FAILURE.**
5. **EXIT P — PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 11. Audited evaluation record (2026-08-17)

```text
21/21 checks passed
EXIT H -- A PREMISE STILL MISSING
COMMON_ID=sc647-3ab2bdfbd359c9aaf3c5
PAYLOAD_SHA256=3ab2bdfbd359c9aaf3c54763f8655a89d097e6ca3f5d62574e918df4371b31e8
```

| premise | verdict |
|---|---|
| on-shell (Q1) | **SUPPLIED** |
| 4d reduction, `a_0`/`a_2`/`a_4` (Q2) | **SUPPLIED** |
| moments nonzero (`f_5`, `f_6`, `f_7`) | **SUPPLIED** |
| matter stress trace vanishes | **MISSING** |

### 11.1 Q1 — the premise was mis-posed, not unsupplied

`thm:action-to-ade` quantifies over *"every **stable isolated** spectral-action
boundary bubble"* and concludes *"as a theorem in the **stable isolated saddle
class**"*.  Saddles are critical points, hence solutions.

**Gate 646's premise (ii) was mis-posed.**  It imagined a minimising sequence,
where the theorem quantifies over saddles.  On-shell-ness holds within the
theorem's own scope and was never a gap.

### 11.2 Q2 — the reduction is in the record, and Gate 646 named the moments wrongly

The four-dimensional effective action is supplied: the expansion
`S ⊃ f_6 Lambda^12 a_2 + f_5 Lambda^10 a_4`, `thm:spectral-EH` giving the
Einstein--Hilbert term from `a_2` with an explicit nonzero coefficient, and
`eq:starobinsky-action` on `X^4`.

**The moments are `f_7` (`a_0`), `f_6` (`a_2`), `f_5` (`a_4`)** — not Gate
646's `f_4`, `f_2`, whose four-dimensional naming was wrong.  And those are
exactly the moments **Gate 639 computed**: `f_5 = 2.13955(8)`,
`f_6 = 2.7729915(20)`, `f_7 = 9.5457351(30)`, all nonzero.

The audit chain closes on itself here: Gate 639's moment computation, done for
an unrelated purpose, is what supplies this premise.

### 11.3 A novelty correction owed to Gate 645

`prop:a4-starobinsky` states that in the effective action *"the
Einstein--Hilbert term is present, supplied by `a_2`; the `R_X^2` term is
**not**"*.

**Gate 645's vanishing `R^2` coefficient was therefore already known to the
framework, in different language.**  Gate 645's actual contribution is the
identification of the surviving functional as `-(9/2) int|W|^2 + 88 pi^2 chi`
— the Weyl form, which does not appear anywhere in the monolith — not the
vanishing itself.  Gate 645's record should be read with that correction.

### 11.4 The premise that is missing

The trace equation receives the trace of the matter stress tensor.  With
`T != 0` it reads `alpha f_7 Lambda^14 + beta f_6 Lambda^12 R = T`, and `R` is
**not** constant.

The monolith contains **one** occurrence of "conformally coupled" and **no**
tracelessness statement for the committed stress tensor.  A conformally coupled
sector does have a traceless stress tensor, so the premise is *plausible* — but
plausibility is not supply.

**This is the single remaining gap between finite action and `Riem ∈ L²`.**

### 11.5 Disclosed correction — the one that would have falsely closed the arc

**Run 3 returned `EXIT S — ALL PREMISES SUPPLIED`.**  It set
`matter_clean = conf_coupled`, i.e. *"does the phrase appear in the monolith"*,
and passed — **while this certificate's very next check said "SUPPORTED BUT NOT
PROVED: a single conformal-coupling statement is not a tracelessness theorem
for the committed stress tensor."**

Boolean and prose disagreed, and the prose was right.  **This is Gate 643's bug
recurring, in the one place where it would have falsely closed the central
question of the entire arc** — reporting that the `Riem ∈ L²` obstruction was
resolved when one premise rested on a single unexamined phrase.

The registration's §1 warning — *"if every premise is supplied … the largest
result this arc could produce, and therefore the one most in need of
scepticism"* — is what caught it.  The check now requires a committed
tracelessness statement; none exists; the premise reads MISSING.

**Eight self-caught errors in this arc, and this is the one that mattered
most.**

### 11.6 Position

Three of four premises are supplied, and one of those (on-shell) was never
really a gap.  The `int R^2` bound — and with it `Riem ∈ L²` — now rests on a
**single unproved statement**: that the committed matter stress tensor is
traceless.

That is a dramatically better position than the arc began in, and it is not a
closure.

### 11.7 Binding and scope

Even a completed closure would bound `int R^2` and give `Riem ∈ L²`; it would
**not** re-derive ADE-ness, which additionally needs
`thm:finite-action-crepant-ade-closure`'s hypotheses — K3-type
compactification, spin-c completion, colour `A_2` primitivity, premise (b).
`D1-ADE` is **not** reported as a theorem here.

No monolith, contract, chain or predictions-ledger edit.  The ADE trade stands
regardless; any status change is an author decision requiring its own
propagation.
