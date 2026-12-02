# Gate 649: is the coset sector forced to `ε = I` on the bubbles? (v94)

**Planned certificate:** `scripts/649_coset_flatness.py`

**Registration frozen on 2026-08-17 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  The
monolith, `A2_TRACE_CONTENT_GATE_v94.md`, `PREMISE_SUPPLY_GATE_v94.md`,
`GAUSS_BONNET_COERCIVITY_GATE_v94.md`, `ledger/` and the predictions ledger are
read-only inputs.

**A hand scout preceded this registration and is disclosed in full in §2.**
**What is registered blind: nothing of the record search — the scout has done
it.  What this gate must do instead is separate RECORD from INFERENCE and mark
the inference leg as judgment, per Gate 643's lesson.**

## 1. Question

Gate 648 reduced the whole `Riem ∈ L²` chain to one link:

> `R = const` if and only if `K = Tr(D_mu eps D^mu eps^{-1})` is constant, and
> `K = 0` if the coset scalars sit at `eps = I` on the bubbles.

> Are they forced there?

## 2. Disclosed scout

**RECORD.**  `app:coset-stability` states:

> *"The 24 coset scalars parametrising `SO(6,4)/(SO(6) x SO(4))` have **no
> tree-level potential**: the scalar curvature of the fibre is constant under
> the transitive `GL(4)`-action, so the O'Neill `R_VV` sector contributes only
> a cosmological constant, not a phi-dependent potential.  **The coset scalars
> are thus Goldstone-like modes of the non-compact coset whose potential is
> entirely radiatively generated.**"*

and elsewhere that `eps = I` is *"stable against coset deformations at one loop
for natural couplings"*, with *"the coset scalars acquire mass at or above the
GUT scale"*.

**INFERENCE, and it is mine, not the record's.**

1. The stabilising potential is **radiative only**, and the induced masses are
   at or above the GUT scale — which is **below** `Lambda_det ~ 7e14 GeV`.  So
   on a bubble at the cutoff the coset scalars are effectively light and
   nothing forces `eps = I`.  `K` is a free function there.
2. `eps = const` remains *a* solution — the flat-direction equation of motion
   is the harmonic-map equation, and constants solve it.  Showing it is the
   *only* finite-energy solution would need a Liouville theorem for
   finite-energy harmonic maps into a non-positively curved target, which
   `SO(6,4)/(SO(6) x SO(4))` is.
3. **Those theorems require curvature control on the domain** — nonnegative
   Ricci or comparable.  That is exactly what this chain is trying to produce.
   **K4 fires again, one level down.**

**A symbol collision found on the way, worth recording for future readers.**
`\varepsilon` denotes two unrelated objects in the monolith: the **coset modes**
of `eq:a2-physical` (the `m`-component of the `so(6,4)` Cartan connection), and
a **Fayet--Iliopoulos scale** `eps = 0.8` in `rem:cap-moduli-caveat`'s
Kronheimer--Nakajima construction, where it is *"a pure scale, fixing the size
of the resolved bubble and nothing else"*.  Reading the second as the first
would falsely close this link.

## 3. Obligation 1 — the record leg, machine-checked

Verify verbatim: the no-tree-level-potential sentence; the Goldstone-like
characterisation; the radiatively-generated clause; the one-loop stability of
`eps = I`; the GUT-scale mass statement.  Failure is `EXIT C`.

## 4. Obligation 2 — the symbol collision

Verify that `\varepsilon` carries both meanings, by exhibiting the
`rem:cap-moduli-caveat` "pure scale" sentence and the Cartan-connection
"coset modes" sentence, and confirm they are different objects.  Record the
count of `\varepsilon` occurrences so the scale of the trap is visible.

## 5. Obligation 3 — the scale comparison

Report `Lambda_det` against "the GUT scale" as the record gives them, and state
whether the radiative coset masses are above or below the bubble scale.  If
below, the coset scalars are light on a bubble and `K` is unconstrained by the
mass term.

## 6. Obligation 4 — the inference leg, marked as judgment

State, **explicitly labelled as inference rather than record**, that:

1. nothing in the committed content forces `eps = I` on a bubble at
   `Lambda_det`;
2. the Liouville route to `eps = const` requires domain curvature control and
   is therefore circular against `thm:action-to-ade`'s ordering.

**This leg is a judgment, not a computation.**  Gate 643's disclosed bug was a
survival criterion that omitted the question being asked; the lesson taken here
is to mark the judgment leg as such rather than dress it as a check.  A reader
who disputes either point disputes the verdict.

## 7. Obligation 5 — the arc's position

Record the chain as it now stands, and state plainly that the obstruction is
**relocated, not removed**, and that the relocation terminates in the same
circularity that closed the original route.

## 8. Scope

No metric, profile or Gate-583 observable.  No edit to the monolith, contract,
chain or predictions ledger.  **The ADE trade stands**, and this gate
strengthens rather than weakens the case for it — a fourth independent
direction of attack terminating without closure.  `D1-ADE` is not a theorem and
nothing here bears on making it one.

## 9. Registered exits

1. **EXIT R — RELOCATED AND CIRCULAR:** the coset sector is tree-flat, `K` is
   unforced on the bubbles, and the natural closure route requires the
   conclusion.  The `Riem ∈ L²` chain does not close.
2. **EXIT F — FORCED:** contrary to the scout, the record does force `eps = I`
   on the bubbles; the chain closes and the missing link is supplied.
3. **EXIT O — OPEN:** neither forced nor demonstrably circular.
4. **EXIT C — ANCHOR FAILURE.**
5. **EXIT P — PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 10. Audited evaluation record (2026-08-17)

Final report, first run, no correction required:

```text
17/17 checks passed
EXIT R -- RELOCATED AND CIRCULAR
COMMON_ID=sc649-d28e51288fbf02390739
PAYLOAD_SHA256=d28e51288fbf023907390a5623b1c64c317797949537dba017bf310ba8863af4
```

### 10.1 The record leg — five statements, all verbatim

`app:coset-stability` supplies: **no tree-level potential**; the coset scalars
are **Goldstone-like modes of the non-compact coset**; the potential is
**entirely radiatively generated**; `eps = I` is **stable at one loop**; the
coset scalars **acquire mass at or above the GUT scale**.

### 10.2 The symbol collision, confirmed and live

`\varepsilon` occurs **188 times** carrying two unrelated meanings:

- the **coset modes** of `eq:a2-physical` — the `m`-component of the
  `so(6,4)`-valued Cartan connection;
- a **Fayet--Iliopoulos scale** in `rem:cap-moduli-caveat`, where
  `zeta = eps * eta` with `eps = 0.8`, described as *"a pure scale, fixing the
  size of the resolved bubble and nothing else"*.

**The trap is live.**  Reading the second as the first would falsely close this
link, since a scale fixing bubble size says nothing about `D_mu eps`.  It was
found only because the scout checked the definition after the sentence looked
too convenient.

### 10.3 A correction to the scout's own scale argument

The scout argued that the radiative coset masses lie *below* `Lambda_det` and
so leave the scalars light on a bubble.  **The record does not support that
comparison.**  It gives the masses only as *"at or above the GUT scale"* — a
**lower bound**, not a value.  Whether they sit above or below
`Lambda_det ~ 7.4e14 GeV` is **not settled by the record either way**.

The conclusion is unaffected, because it rests on tree-level flatness rather
than on the scale comparison — but the scale argument was weaker than the scout
stated and is corrected here.

### 10.4 The inference leg, marked as judgment

Two claims, **inference and not record**, and labelled as such in the
certificate's own output:

1. The tree-level potential is absent and the stabilising potential is
   radiative only, so **nothing in the committed content forces `eps = I` on a
   bubble at the cutoff**.  `K` is a free function there.
2. `eps = const` remains *a* solution — the flat-direction equation of motion
   is the harmonic-map equation.  Showing it is the **only** finite-energy
   solution needs a Liouville theorem, and those require **curvature control on
   the domain** — the conclusion.  **K4 fires again.**

Gate 643's disclosed bug was a criterion that quietly omitted the question
being asked.  The lesson taken here is to mark the judgment leg as judgment
rather than dress it as a check.  **A reader who disputes either claim disputes
the verdict**, and both are stated plainly enough to be disputed.

### 10.5 Position

```text
finite action   =>  int|W|^2 < infinity            (645, free)
trace equation  =>  R = const IFF K constant       (648)
K = 0           <=  eps = I on the bubbles         <-- NOT FORCED
K constant      =>  int R^2 < inf => Riem in L^2   (646/647)
```

**The obstruction is relocated, not removed** — from an indefinite quadratic
form, to a scalar bound, to the coset sector — and the relocation **terminates
in the same circularity that closed the original route**.

The mechanism Gate 646 found is sound and non-circular in itself.  What defeats
it is that its final premise can only be established using the conclusion.

### 10.6 Consequence for the trade

**The ADE input-trade stands, and this strengthens the case for it.**  Four
independent directions have now terminated without closure: Gate 529's
coercivity route; Gates 643/644 showing the Gauss--Bonnet block structural and
then pure gauge; and this chain, the most promising bypass found, ending in
circularity one level down.

Declaring `D1-ADE` is not a concession.  It is the accurate description of a
premise that has resisted attack from four directions.

`D1-ADE` is **not** a theorem and nothing here bears on making it one.  No
monolith, contract, chain or predictions-ledger edit.
