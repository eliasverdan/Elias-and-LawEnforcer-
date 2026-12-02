# Gate 628: the canonical index on the cap (v94)

**Planned certificate:** `scripts/628_canonical_cap_index.py`

**Registration frozen on 2026-08-16 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Gates
607--627, their scripts, notes and artifacts are read-only inputs.  No artifact
directory, shared ledger, manuscript source or downstream numerical object may
be changed.

## 1. Question and inherited boundary

Gate 627 showed that Gate 626's "the metric-free layer is exhausted" was
premature.  The follow-up census asked what else is canonical, and named a
candidate that had been filed on the wrong side: the **`\hat A` bulk integral**.
The signature theorem with boundary,
`\sigma(X) = \tfrac13\int p_1 - \eta_{\rm sign}(\partial X)`, determines
`\int p_1` from the signature --- which the lattice fixes --- and the eta
invariant of the **round** space form, which is a finite character sum.  If so,
the whole APS index on the cap is canonical.

> Is the index of the twisted Dirac operator on the cap computable with no
> Kähler metric, and what is it?

This gate is written to fail visibly if the recalled normalizations are wrong.
It constructs no metric, connection, operator, mode, profile or overlap
integral, and computes no Gate-583 observable.

## 2. Obligation 1 -- the two defect functions, derived

For `\gamma` a unit quaternion viewed in `SU(2)`, the eigenvalues are
`e^{\pm i\theta}` with `\cos\theta = \mathrm{Re}\,\gamma`, so
`\mathrm{tr}\,\gamma = 2\,\mathrm{Re}\,\gamma`.  Derive from that, not by
quotation:

\[
 \text{Dirac: } \frac1{4\sin^2(\theta/2)} = \frac1{2-\mathrm{tr}\,\gamma},
 \qquad
 \text{signature: } \cot^2(\theta/2)
   = \frac{2+\mathrm{tr}\,\gamma}{2-\mathrm{tr}\,\gamma}.
\]

The certificate must exhibit both as exact identities on the constructed group,
and must note that the Dirac denominator is the same `\det(1-\gamma)` that Gate
627 already used --- so Gate 627's relative sum was the relative Dirac defect.

## 3. Obligation 2 -- the committed-ledger anchor

The normalization must be anchored on **committed data, not on a choice made
here**.  `A5_REALITY_NOGO_GATE_v94.md` records

```text
eta(chi) = (1/12) sum_{g != 1} chi(g)/(2 - tr g)
eta(chi_0) = 167/144 ,  eta(chi_1) = eta(chi_2) = -25/144
class sizes  {1,1,6,4,4,4,4} ,  traces {2,-2,0,-1,1,-1,1}
```

The certificate must reproduce all three eta values exactly from its own group,
and must independently verify the class sizes and trace multiset against its
own conjugacy-class computation.  Those strings must also be present in the
consumed note as provenance needles.  Gate 383's `h = 0` for all flat twists is
consumed, so the APS boundary term is `\eta/2`.

## 4. Obligation 3 -- the signature route

Derive `\sigma = -6` from the intersection lattice (negative definite of rank
six).  Compute `\eta_{\rm sign} = \frac1{|\Gamma|}\sum_{\gamma\ne1}\cot^2(\theta/2)`
exactly.  Then

\[
 \int p_1 = 3\bigl(\sigma + \eta_{\rm sign}\bigr),
 \qquad
 \int \hat A = -\tfrac1{24}\int p_1 .
\]

**The sign of `\eta_{\rm sign}` may not be assumed.**  The certificate must
evaluate *both* signs and let the integrality test of §6 decide which survives,
reporting the discarded branch explicitly.

## 5. Obligation 4 -- the coincidence

Report whether `\int\hat A` equals `\eta(\chi_0)/2`.  These come from two
character sums with different summands --- `\cot^2(\theta/2)` routed through the
signature theorem, versus `1/(2-\mathrm{tr}\,\gamma)` directly --- so agreement
is a real test and disagreement would show a recalled normalization is wrong.

## 6. Obligation 5 -- the indices, with integrality as the discriminator

\[
 \mathrm{ind} = \int_X \tfrac{c_1^2}{2} + \int_X \hat A - \frac{\eta+h}{2},
\]

with `c_1^2/2` taken from **Gate 626's own `self_intersection`** and the
boundary term from §3.  Compute the trivial and charged sectors for both signs
of `\eta_{\rm sign}`.  Only a sign making **both** indices integers may be
adopted; if none does, the gate hard-stops.  Report the surviving values.

## 7. Obligation 6 -- the comparison with Gate 605, stated honestly

The Foundation Contract records `GEN3-NOWALL`: the Gate-604 selected outward
APS wall operator gives **index one per sector**.  If this gate returns a
different number that is **not** automatically a contradiction, because that
operator lives on the **Wilson complement `W`**, not on the cap.  The
certificate must:

1. state the two domains explicitly and refuse to claim either agreement or
   contradiction;
2. record that Gate 340's phrase "cap vanishing does not prove cokernel
   vanishing on `W`" already presupposes a cap-side vanishing, and whether this
   gate corroborates it.

## 8. Obligation 7 -- the honest reading

The certificate must state in its own output that an index is **not a mode
count**: index zero permits kernel and cokernel dimensions `(n,n)` for any `n`.
It is not a profile, and no metric is constructed or implied.

## 9. Registered exits

1. **EXIT A -- CANONICAL CAP INDEX:** the derived defects, the committed-ledger
   anchor, the signature route, the coincidence and the integrality test all
   pass, with exactly one sign surviving.  Report the indices.
2. **EXIT H -- CANONICAL INDEX HARD STOP:** a required row is not derivable.
3. **EXIT C -- EXACT ANCHOR OR INTEGRALITY FAILURE:** the committed eta values
   are not reproduced, the class data disagree, or no sign yields integers.
   This would show a recalled normalization is wrong and must be reported as
   such rather than repaired by adjusting a convention.
4. **EXIT P -- PROVENANCE/SCOPE FAILURE:** preregistration, dependency hashes,
   retained prior exits or read-only scope fails.

No exit constructs a metric, connection, operator, mode, profile or overlap
integral, and none computes or bounds a Gate-583 observable.

Everything above this line was frozen before the certificate was created or
run.

## 10. Audited evaluation record (2026-08-16)

Two complete `--json` runs were byte-identical.  Final report:

```text
16/16 checks passed
EXIT A -- CANONICAL CAP INDEX
INDEX_TRIVIAL=0   INDEX_CHARGED={'L_1': '0', 'L_2': '0'}
COMMON_ID=sc628-83bf76629e5428d87201
PAYLOAD_SHA256=83bf76629e5428d87201733d01ad4c70ad2e1b91453d738a3e9b66d8486559cf
SERIALIZED_BYTES=2784
```

The canonical invocation is

```text
numerics\venv\Scripts\python.exe -B scripts\628_canonical_cap_index.py
```

As in Gates 619--627 the venv's recorded base interpreter was inaccessible in
the managed runner; an available CPython runtime was used with the project's
`numerics\venv\Lib\site-packages`, with nothing installed or changed.

### 10.1 Disclosed correction

The first complete run returned `14/15` and **EXIT C**.  Every mathematical row
passed --- the eta anchor, the class data, the signature route, the integrality
discriminator, the coincidence, both indices --- and the single failure was the
certificate's own symbolic identity check.  A single `sp.simplify` closes the
Dirac form but not the cotangent form, so that check was testing the simplifier
rather than the mathematics.

It was replaced by the derivation in **two exhibited steps**: first the
half-angle identities `\sin^2(\theta/2) = (1-c)/2` and
`\cos^2(\theta/2) = (1+c)/2`, then the algebra in `c = \cos\theta`.  The new
form is stronger, not weaker: it shows the step instead of hoping a simplifier
finds it.  No convention was adjusted and no result changed.

**A second correction, made after the first record was written.**  §3 declares
that Gate 383's `h = 0` for all flat twists is consumed --- it is what licenses
the APS boundary term being `\eta/2` rather than `(\eta+h)/2`, and a nonzero `h`
would change every index in §6.  The certificate **declared that input without
checking it**.  It now verifies the needle in Gate 383's own live ledger entry
(`ledger/300-399.md`), alongside the eta anchors, and carries that file in its
consumed inventory.  The run is `16/16` and the identifiers above are the
post-correction ones; no numerical result changed.

### 10.2 What was proved

**The committed anchor.**  From this gate's own group, the conjugacy-class
sizes `(1,1,4,4,4,4,6)` and trace multiset `(-2,-1,-1,0,1,1,2)` reproduce the
Gate-A5 class data, and

```text
eta(chi_0) = 167/144      eta(chi_1) = eta(chi_2) = -25/144
```

is reproduced exactly.  The normalization is therefore anchored on committed
data, not on a choice made here.

**The sign is derived, not assumed.**  Both `\eta_{\rm sign}` branches were
carried through:

```text
plus   eta_sign =  49/36   int A-hat = 167/288   ind(O) = 0        ind(L) = 0
minus  eta_sign = -49/36   int A-hat = 265/288   ind(O) = 49/144   ind(L) = 49/144
```

Only the `plus` branch yields integers, so integrality selects it.  The
discarded branch is reported rather than silently dropped.

**The coincidence.**  On the surviving branch,
`\int\hat A = 167/288 = \eta(\chi_0)/2`.  These come from two character sums
with different summands --- `\cot^2(\theta/2)` routed through the signature
theorem with `\sigma = -6`, versus `1/(2-\mathrm{tr}\,\gamma)` directly.  Their
agreement is what forces the trivial index to vanish, and it could have failed.

**The indices.**  `\mathrm{ind}(O) = 0` and `\mathrm{ind}(L_1) = \mathrm{ind}(L_2) = 0`,
both exactly.  With `288` denominators throughout, hitting an integer twice is
a genuine test rather than bookkeeping.

So the APS index on the cap **is** canonical: no Kähler metric enters it.  This
confirms the census item that Gate 626 had filed on the wrong side.

### 10.3 The Gate-605 comparison, scoped

The Foundation Contract records `GEN3-NOWALL`: the Gate-604 selected outward
APS wall operator gives **index one per sector**.  This gate returns zero.
That is **not** a contradiction and is **not** agreement: the two live on
different domains --- Gate 605 on the Wilson complement `W`, this gate on the
cap.  The certificate states both domains and refuses to claim either verdict.

It does note that Gate 340's own phrasing, "cap vanishing does not prove
cokernel vanishing on `W`", already presupposes a vanishing on the cap side; a
zero cap index is consistent with that language.  Whether the two indices
compose correctly across `W \cup \text{cap}` is a separate question this gate
does not touch.

### 10.4 The honest reading

An index is **not a mode count**.  Index zero permits kernel and cokernel
dimensions `(n,n)` for any `n`, so nothing here counts charged modes.  It is
not a profile.  No metric is constructed or implied.

Still open: the Kähler metric, and with it harmonic representatives, the actual
kernel dimensions, charged resolved-core profile shapes, and every Gate-583
observable.
