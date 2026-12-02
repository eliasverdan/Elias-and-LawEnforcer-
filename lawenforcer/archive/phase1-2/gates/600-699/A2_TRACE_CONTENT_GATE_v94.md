# Gate 648: what is the trace variation of the committed `a_2` content? (v94)

**Planned certificate:** `scripts/648_a2_trace_content.py`

**Registration frozen on 2026-08-17 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  The
monolith, `PREMISE_SUPPLY_GATE_v94.md`, `TRACE_EQUATION_GATE_v94.md`,
`WEYL_FUNCTIONAL_GATE_v94.md`, `ledger/` and the predictions ledger are
read-only inputs.

**A hand scout preceded this registration and is disclosed in full in §2.**
**What is registered blind: Obligation 4 — whether the record freezes the coset
scalars on the bubbles — and the exit.**

## 1. Question

Gate 647 left one premise missing: that the committed matter stress tensor is
traceless.  Inspecting `thm:spectral-EH` shows the question was framed too
loosely.  There is no separate "matter action" to vary: the whole content sits
inside the heat coefficients.  The precise question is:

> Which terms of the committed `a_2` have nonzero trace variation, and what
> does the trace equation actually give?

## 2. Disclosed scout

`thm:spectral-EH` gives the reduced `a_2` on `X^4`:

```text
a_2 = (Vol_eff(F)/6) int_{X^4} [ R(g) - K_ab F^a F^b
                                 - Tr(D_mu eps D^mu eps^{-1}) - 36 ]
```

Four terms.  Their trace variations, in four dimensions:

| term | conformally invariant? | trace variation |
|---|---|---|
| `R(g)` | no | `-R` (Einstein tensor trace) |
| `K_ab F^a F^b` | **yes** in 4d | **zero** |
| `Tr(D_mu eps D^mu eps^{-1})` | **no** — a minimally coupled kinetic term scales as `e^{2u}` | **nonzero** |
| the constant `-36` | no | constant |

With Gate 645's result that `a_4` is the Weyl functional (traceless variation)
and `a_0` contributing a constant, the trace equation is schematically

```text
A  +  B R  +  C K  =  0 ,        K = the coset-scalar kinetic density
```

so

> **`R = const`  if and only if  `K` is constant** — in particular if the coset
> scalars are frozen, `D_mu eps = 0`, `K = 0`.

**The scout's reading:** Gate 647's "matter stress tensor" was the wrong
object.  The obstruction is specifically the **coset-scalar kinetic term** in
`a_2`, and it is geometric rather than matter — `eps` is the metric-bundle
coset variable.  The gauge term, which one might have expected to be the
problem, drops out by four-dimensional conformal invariance.

**Not scouted:** whether the committed record freezes `eps` on the boundary
bubbles.

## 3. Obligation 1 — anchors

Quote `thm:spectral-EH`'s reduced `a_2` verbatim with all four terms; quote
Gate 647's missing premise; confirm Gate 645's Weyl result.  Failure is
`EXIT C`.

## 4. Obligation 2 — classify the four terms

Establish each term's trace variation by conformal weight, argued not asserted:
under `g -> e^{2u}g` in four dimensions, `sqrt(g) -> e^{4u} sqrt(g)` and
`g^{mu nu} -> e^{-2u} g^{mu nu}`, so a term with `n` inverse metrics scales as
`e^{(4-2n)u}`; it is conformally invariant exactly when `n = 2`.  Apply this to
each of the four terms and report which have `n = 2`.

## 5. Obligation 3 — the trace equation

Assemble the trace equation from `a_0`, `a_2`, `a_4` and state the conclusion
in its exact conditional form: `R = const` iff `K` is constant.  Do not state
`R = const` unconditionally.

## 6. Obligation 4 — are the coset scalars frozen on the bubbles? (BLIND)

Determine whether the committed record fixes `eps` on the boundary bubbles —
by a vacuum condition, a moduli-freezing statement, or the bubble's
construction.  Three outcomes: **frozen** (`D_mu eps = 0`, `K = 0`, the
equation closes); **not frozen** (`K` must be controlled separately); **not
addressed**.

Do not infer freezing from the bubbles being "pure gravity" unless the record
says so.

## 7. Obligation 5 — the honest verdict

State whether the `int R^2` bound closes, and if not, name exactly what must be
controlled — with the correction that Gate 647's framing ("matter stress
tensor") should be replaced by the specific object found here.

## 8. Scope

No metric, profile or Gate-583 observable.  No edit to the monolith, contract,
chain or predictions ledger.  The ADE trade stands regardless.  `D1-ADE` is
**not** to be reported as a theorem under any outcome; even closing `int R^2`
leaves `thm:finite-action-crepant-ade-closure`'s further hypotheses.

## 9. Registered exits

1. **EXIT Z — CLOSES:** the coset scalars are frozen on the bubbles, `K = 0`,
   `R = const`, and `int R^2 < infinity` follows.
2. **EXIT M — GAP MOVED:** the trace equation is established but `K` is not
   controlled; the obstruction is now the coset-scalar kinetic density, named
   precisely.
3. **EXIT F — FAILS:** the term classification does not come out as scouted.
4. **EXIT C — ANCHOR FAILURE.**
5. **EXIT P — PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 10. Audited evaluation record (2026-08-17)

Final report, first run, no correction required:

```text
16/16 checks passed
EXIT M -- GAP MOVED TO THE COSET-SCALAR KINETIC DENSITY
COMMON_ID=sc648-6d5ff8d116b142e24bc6
PAYLOAD_SHA256=6d5ff8d116b142e24bc6e4ae65d539e79b0ca14d9413199d3e24536ccdc92a46
```

### 10.1 The four terms, classified by conformal weight

In four dimensions `sqrt(g) -> e^{4u} sqrt(g)` and `g^{mu nu} -> e^{-2u}
g^{mu nu}`, so a term with `n` inverse metrics scales as `e^{(4-2n)u}` and is
conformally invariant exactly at `n = 2`:

| `a_2` term | `n` | invariant | contributes to the trace? |
|---|---|---|---|
| `R(g)` | 1 | no | **yes** |
| `K_ab F^a F^b` | **2** | **yes** | **no** |
| `Tr(D_mu eps D^mu eps^{-1})` | 1 | no | **yes** |
| the constant `-36` | 0 | no | **yes** |

**The gauge term — the one it would have been natural to worry about — drops
out**, by four-dimensional conformal invariance of Yang--Mills.

### 10.2 The trace equation, stated conditionally

With `a_4` the Weyl functional (traceless variation, Gate 645) and `a_0` a
constant, the trace equation is

```text
A + B R + C K = 0 ,        K = the coset-scalar kinetic density
```

so

> **`R = const` if and only if `K` is constant.**

Stated as a conditional, not as `R = const`.

### 10.3 Gate 647's framing is superseded

The missing premise is **not** "the matter stress tensor is traceless".  There
is no separate matter action to vary — the content sits inside the heat
coefficients.  The object that actually obstructs is the **coset-scalar kinetic
term in `a_2`**, and it is **geometric**, not matter: `eps` is the
metric-bundle coset variable.

That is a more specific and more tractable obstruction than the one Gate 647
named, and it relocates the question from the matter sector to the internal
coset.

### 10.4 The record does not freeze `eps`

No explicit `D_mu eps = 0` or covariantly-constant statement for the coset
scalars on the boundary bubbles.  The word "frozen" occurs, but not of this
object in this setting.  Per the registration, freezing was **not** inferred
from the bubbles being "pure gravity" — the record must say so, and it does
not.

### 10.5 Position

The chain now reads:

```text
finite action  =>  int|W|^2 < infinity                      (Gate 645, free)
trace equation =>  R = const  IFF  K constant               (this gate)
K constant     =>  int R^2 < infinity  =>  Riem in L^2      (Gate 646/647)
```

**Everything is supplied except that `K`, the coset-scalar kinetic density, is
constant on the bubbles.**  That is the whole remaining gap, and it is a
statement about the internal coset on a gravitational bubble — not about
matter, not about curvature, and not about compactness directly.

### 10.6 Scope

`D1-ADE` is **not** a theorem, and nothing here makes it one; closing `K` would
give `Riem ∈ L²`, which still leaves
`thm:finite-action-crepant-ade-closure`'s further hypotheses.  No monolith,
contract, chain or predictions-ledger edit.  The ADE trade stands.
