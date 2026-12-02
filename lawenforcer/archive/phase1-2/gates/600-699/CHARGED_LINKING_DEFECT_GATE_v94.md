# Gate 626: the charged linking defect of the APS problem (v94)

**Planned certificate:** `scripts/626_charged_linking_defect.py`

**Registration frozen on 2026-08-16 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Gates
607--625, their scripts, notes and artifacts are read-only inputs.  No artifact
directory, shared ledger, manuscript source or downstream numerical object may
be changed.

## 1. Question and inherited boundary

Gate 625 closed the last purely algebraic gap and left the Kähler metric as the
sole remaining blocker.  Solving for it is a PDE and is not attempted here.

Before conceding to the PDE there is one more exactly-computable layer.  The
APS index of a Dirac-type operator on the cap has the shape

\[
 \mathrm{ind} \;=\; \int_X \hat A\,\mathrm{ch}(L) \;-\; \frac{\eta+h}{2},
\]

and the index is an **integer**.  For a line bundle the `\hat A` factor is
independent of `L`, so differences between sectors cancel it entirely.  This
gate asks:

> What does integrality of the index force about the **relative boundary
> defect** between the charged and trivial sectors, using only lattice data
> and no metric?

It constructs no metric, connection, operator, mode, profile or overlap
integral, computes no index value and no mode count, and computes no Gate-583
observable.

## 2. Declared structural input

One statement is **imported, not derived here**: for a resolution with
negative-definite exceptional lattice `Q` and boundary the associated spherical
space form, the fractional part of the bulk self-intersection of a class with
degree vector `d` is the boundary **linking form** evaluated on that class,

\[
 \int_X c_1(L)^2 \;\equiv\; d^{\mathsf T} Q^{-1} d \pmod 1 .
\]

This is a topological statement about the boundary, not a metric one; the
linking form is an invariant of `\partial X`.  The gate must state this as
imported in its own output and must not present it as derived.

## 3. Obligation 1 -- exact self-intersections

Compute `d^T Q^{-1} d` and `d^T Q^{-1} d / 2` exactly for the six basis degree
vectors, for the Gate-624 selected pair, and for their sum.  The selected
degree vectors must be **read from Gate 622's own module**, not retyped, and
the discriminant class must be computed with **Gate 623's own function**, not
re-implemented here.

## 4. Obligation 2 -- the class-dependence theorem, derived

Prove, not merely observe, that `d^T Q^{-1} d / 2` modulo one depends only on
the discriminant class of `d`.  The derivation is the expansion

\[
 (d+Qm)^{\mathsf T}Q^{-1}(d+Qm)
  = d^{\mathsf T}Q^{-1}d + 2\,d^{\mathsf T}m + m^{\mathsf T}Qm,
\]

so the half changes by `d^T m + (m^T Q m)/2`.  The first term is an integer;
the second is an integer **because `Q` has even diagonal**, so `m^T Q m` is
even.  The certificate must verify the evenness of `m^T Q m` exhaustively on a
frozen box rather than asserting it, and must confirm the invariance itself on
a frozen box of twists.

## 5. Obligation 3 -- the value table, and a warning about the naive expectation

Report the fractional part per discriminant class.  The certificate must
explicitly test, and report the outcome of, the naive expectation that class
`1` and class `2` give different fractional parts `1/3` and `2/3`.  Because
`d \mapsto d^T Q^{-1} d` is a **quadratic** form it satisfies `q(-d)=q(d)`, so
inverse classes must give the *same* value.  The certificate must verify
`q(-d)=q(d)` exactly and report the naive expectation as refuted if it is.

## 6. Obligation 4 -- the relative-defect corollary

Since `\hat A` does not depend on `L` and both sectors have rank one,

\[
 \mathrm{ind}(L)-\mathrm{ind}(O)
 = \int_X \frac{c_1(L)^2}{2} \;+\; \Big[\tfrac{\eta+h}{2}\Big]_{O}
   - \Big[\tfrac{\eta+h}{2}\Big]_{L},
\]

and both indices are integers.  Therefore the **relative boundary defect
between the charged and trivial sectors is congruent to
`d^T Q^{-1} d / 2` modulo one**, which the table fixes.  The certificate must
derive this congruence rather than quote a defect value, and must state that it
determines the defect only modulo one.

## 7. Obligation 5 -- the honest reading

The certificate must state plainly in its own output that this is a **mod-one
congruence on a relative boundary defect**.  It is not an index, not a mode
count, not an `\eta`-invariant value, and not a profile.  It requires no metric
and it supplies none.  Its use is as an exact constraint that any later APS
computation on this cap must satisfy.

## 8. Registered exits

1. **EXIT A -- LINKING DEFECT FIXED:** the self-intersections, the
   class-dependence theorem, the value table and the relative-defect
   congruence all pass.  Report the congruence per class.
2. **EXIT H -- LINKING DEFECT HARD STOP:** a required row is not derivable.
   Name it.
3. **EXIT C -- EXACT LATTICE FAILURE:** an evenness, invariance, symmetry or
   table entry is false.
4. **EXIT P -- PROVENANCE/SCOPE FAILURE:** preregistration, dependency hashes,
   retained prior exits or read-only scope fails.

No exit constructs a metric, connection, operator, mode, profile or overlap
integral, and none computes or bounds a Gate-583 observable.

Everything above this line was frozen before the certificate was created or
run.

## 9. Audited evaluation record (2026-08-16)

Two complete `--json` runs were byte-identical.  Final report:

```text
15/15 checks passed
EXIT A -- LINKING DEFECT FIXED
FRACTIONAL_PART_BY_CLASS={'0': '0', '1': '1/3', '2': '1/3'}
RELATIVE_DEFECT_CONGRUENCE={'L_1': '1/3', 'L_2': '1/3'}  (mod 1)
COMMON_ID=sc626-81957f79a903bba6e53a
PAYLOAD_SHA256=81957f79a903bba6e53a7647f7fdc72fd61ff14cf3e177c1a2aa701d524a2d27
SERIALIZED_BYTES=3188
```

The canonical invocation is

```text
numerics\venv\Scripts\python.exe -B scripts\626_charged_linking_defect.py
```

As in Gates 619--625 the venv's recorded base interpreter was inaccessible in
the managed runner; an available CPython runtime was used with the project's
`numerics\venv\Lib\site-packages`, with nothing installed or changed.

### 9.1 Disclosed correction

The first complete run returned `14/15` with `EXIT P`.  The failing row was the
evaluator's **own static read-only guard**: a detail string had been assembled
with `str.replace(...)`, and `replace` is on the guard's forbidden-attribute
list.  The guard was doing exactly its job on the certificate that contains it.
The string was rewritten properly --- the classes are now computed once into a
dictionary and formatted --- and no guard was weakened to accommodate it.

### 9.2 What was proved

**The table.**  Exact self-intersections `d^T Q^{-1} d`, their halves, and the
fractional parts, for the six basis vectors, the Gate-624 selected pair read
from Gate 622's own module, and `e_2+e_3`:

```text
class 0 :  e_1  -6   -3    0      e_4  -2   -1    0     e_2+e_3  -4  -2   0
class 1 :  e_2  -4/3 -2/3  1/3    e_5  -10/3 -5/3 1/3   L_1  -4/3 -2/3 1/3
class 2 :  e_3  -4/3 -2/3  1/3    e_6  -10/3 -5/3 1/3   L_2  -4/3 -2/3 1/3
```

**The class-dependence theorem, derived.**  From
`(d+Qm)^T Q^{-1}(d+Qm) = d^T Q^{-1} d + 2 d\cdot m + m^T Q m`, the half changes
by `d\cdot m + (m^T Q m)/2`; the first term is an integer and the second is one
because `Q` has even diagonal.  The evenness step is **confirmed** on 15625
vectors rather than asserted, and the invariance itself on 2187 twists, with
zero failures.

**The naive expectation is refuted.**  One would guess that inverse classes
give different fractional parts `1/3` and `2/3`.  They do not: both give
`1/3`.  The reason is structural --- `d \mapsto d^T Q^{-1} d` is a **quadratic**
form, so `q(-d) = q(d)`, and it therefore cannot separate a class from its
inverse.  The certificate verifies `q(-d)=q(d)` explicitly and reports the
refutation rather than quietly recording the true value.

**The corollary.**  Because `\hat A` is bundle-independent at rank one it
cancels between sectors, and both indices are integers, so the **relative
boundary defect between each charged sector and the trivial one is congruent to
`1/3` modulo one**.  This is fixed by lattice data alone and uses no metric.

### 9.3 The honest reading

This is a **mod-one congruence on a relative boundary defect**.  It is not an
index, not a mode count, not an `\eta`-invariant value, and not a profile.  It
requires no metric and supplies none.  Its use is as an exact constraint that
any later APS computation on this cap must satisfy --- and, because it is
metric-free, a constraint that survives whatever the Kähler metric turns out to
be.

Unchanged and still open: the Kähler metric, and with it the Laplacian, the
Dirac operator, the HYM connection and the `\eta`-invariant itself; harmonic
representatives and charged resolved-core profile shapes; and every Gate-583
observable.
