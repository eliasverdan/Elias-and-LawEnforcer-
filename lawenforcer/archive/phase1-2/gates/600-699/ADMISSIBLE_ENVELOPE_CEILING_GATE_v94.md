# Gate 631: the admissible-envelope ceiling (v94)

**Planned certificate:** `scripts/631_admissible_envelope_ceiling.py`

**Registration frozen on 2026-08-16 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Gates
581--583 and 607--630, their scripts, notes and artifacts are read-only inputs.

**No scout preceded this registration.**  Gate 630 was registered with a
disclosed hand scout; this one is written blind, and the numbers below were not
known when the exits were fixed.

## 1. Question

Gate 630 proved a profile-independent ceiling and excluded the committed
primary branch outright.  Every branch that *did* clear the required floor
attained its ceiling at `x \ge 0.887` --- all weight at the cap edge, none in
the core.  Gate 629 fixed the core behaviour as `x^4`.

A maximizer that is a shell at the boundary is not a mode.  So the Gate-630
supremum, taken over *all* non-negative envelopes, is loose:

> How much must the envelope vary across the cap for a branch to reach the
> island, and is that variation plausible?

The gate constructs no metric, no profile, no overlap and no Gate-583
observable.

## 2. The admissibility parameter, declared not derived

Write the concentration limit as

\[
 C \;=\; \frac{\max_x {\rm env}(x)}{\min_x {\rm env}(x)},
\]

the factor by which the envelope may vary across the integration domain.
`C = 1` is a constant envelope --- exactly Gate 582's model `A`.  `C\to\infty`
recovers Gate 630's unconstrained supremum.

`C` is a **declared admissibility parameter, not a derived one**.  The gate
therefore may not choose a value.  Its deliverable is the **whole curve** and,
per branch, the critical `C` at which the island becomes reachable; the reader
supplies the admissibility they believe.

## 3. Obligation 1 -- the constrained supremum, derived

With `a_i = D_{BC}(x_i)x_i^{8}`, `b_i = D_{\rm mix}(x_i)x_i^{4}` and weights
`w_i = {\rm env}(x_i)^2 \in [m, M]` with `M/m = C^2`, the ratio
`\kappa\sum a_i w_i / \sum b_i w_i` is linear-fractional in `w`, so its maximum
over the box is attained at a **vertex**, each `w_i \in \{m, M\}`.  At the
optimum the vertex is a superlevel set of `a_i/b_i`.

Hence the constrained supremum is the maximum over at most `N+1` threshold
sets obtained by sorting the shells by `a_i/b_i`:

\[
 \Lambda(C) \;=\; \max_{k}\;
 \kappa\,\frac{M\sum_{i\ge k}a_i + m\sum_{i<k}a_i}
              {M\sum_{i\ge k}b_i + m\sum_{i<k}b_i}.
\]

Only the ratio `M/m` enters, so the answer is scale-invariant as it must be.
The certificate must derive this rather than assert it, and must evaluate the
maximum over all threshold sets rather than assuming which one wins.

## 4. Obligation 2 -- the two anchors

The curve is pinned at both ends by independently computed values, and both
must be verified:

1. **`C = 1`** must reproduce Gate 582's own recorded model-`A` value of
   `R1_cap` for each class and radius, since model `A` has a constant envelope.
   Agreement to numerical tolerance, with the tolerance stated.
2. **`C \to \infty`** must approach Gate 630's unconstrained ceiling for the
   same class and radius, and may never exceed it.

Failure of either anchor is `EXIT C`: it would mean the constrained machinery
disagrees with the gates it claims to interpolate between.

## 5. Obligation 3 -- the curve and the critical variation

Evaluate `\Lambda(C)` on the frozen ladder

```text
C in {1, 1.5, 2, 3, 5, 10, 30, 100, 1000}
```

for all six branches.  The required floor on `R1_cap` must be recomputed by
this gate from the island band and fork multipliers read from Gates 583 and
581, and must agree with Gate 630's value.

For each branch report the **critical concentration** `C^*`, the least `C` on
the ladder at which `\Lambda(C)` reaches the floor, or that no ladder value
does.  A branch whose unconstrained ceiling already lies below the floor must
show `C^*` undefined at every `C`, which is an internal consistency check
against Gate 630.

## 6. Obligation 4 -- the honest reading

The certificate must state:

1. that `C` is declared, so the ceiling curve is a **family of conditional
   bounds**, not a single derived number;
2. that a large `C^*` is evidence, not proof --- it says the branch survives
   only on a strongly varying envelope, and does not by itself exclude one;
3. that nothing here computes a profile, an overlap, a metric or a Gate-583
   observable, and that **no predictions-ledger row is un-parked or retired**,
   which remains an author decision on the evidence.

Arithmetic note: unlike Gates 626--629, this gate operates on the cached
committed shell data in floating point, as Gates 582, 583 and 630 do.  It must
say so and must not present its outputs as exact rationals.

## 7. Registered exits

1. **EXIT A -- CEILING CURVE COMPUTED:** the constrained supremum is derived,
   both anchors hold, and the curve and critical concentrations are reported
   per branch.
2. **EXIT K -- ALL BRANCHES EXCLUDED ON THE LADDER:** as EXIT A, and in
   addition no branch reaches the floor at any `C` on the frozen ladder.
3. **EXIT H -- CURVE HARD STOP:** a required input or comparison target is not
   derivable.
4. **EXIT C -- ANCHOR FAILURE:** the `C=1` or `C\to\infty` anchor disagrees
   with Gate 582 or Gate 630, or a constrained value exceeds the unconstrained
   ceiling.
5. **EXIT P -- PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 8. Audited evaluation record (2026-08-16)

Final report, first run, no correction required:

```text
12/12 checks passed
EXIT A -- CEILING CURVE COMPUTED
COMMON_ID=sc631-2aac8bfc9e6cfc59b1ce
PAYLOAD_SHA256=2aac8bfc9e6cfc59b1ce3c268dde29db577375b506570fba765a05a62ced9d86
```

### 8.1 Both anchors hold

At `C = 1` the constrained supremum reproduces **Gate 582's own recorded
model-`A` value** for every branch, to `1e-9`: `0.3764`, `0.3310`, `0.3724` for
the Gram class at `R_int = 1.5, 2.0, 3.0`.  At the top of the ladder it
approaches **Gate 630's unconstrained ceiling** for every branch and never
exceeds it.  The curve is therefore pinned at both ends by values computed
independently in two other gates.

### 8.2 The curve

```text
branch          C=1     1.5       2       3       5      10      30     100    1000   critical C
gram|1.5     0.3764  0.4666  0.5298  0.5995  0.6490  0.6741  0.6821  0.6830  0.6831     5
gram|2.0     0.3310  0.4159  0.4643  0.5097  0.5380  0.5512  0.5552  0.5557  0.5557   none
gram|3.0     0.3724  0.4723  0.5331  0.5929  0.6316  0.6500  0.6557  0.6564  0.6564     5
curv|1.5     0.4898  0.6120  0.7089  0.8290  0.9242  0.9759  0.9930  0.9950  0.9952     2
curv|2.0     0.5727  0.8358  1.0282  1.2491  1.4119  1.4961  1.5233  1.5264  1.5267   1.5
curv|3.0     0.5534  0.8419  1.1156  1.5972  2.1413  2.5320  2.6811  2.6993  2.7011   1.5
```

Required floor `0.6191`.  The committed primary never reaches it at any `C`,
which is the internal consistency check against Gate 630.

### 8.3 Observation, computed after the run and outside the certificate

This is **not a gate check** and was not part of the frozen registration; it is
recorded in the Gate-383 idiom as an observation.

Reconstructing Gate 582's own `E_core` envelope from the saved `E_r` gives its
actual concentration on each domain:

```text
r <= 1.5 : C = 221      r <= 2.0 : C = 310      r <= 3.0 : C = 526
```

So the real envelope carries **forty to a hundred times more concentration
budget than the critical `C = 5`** --- and Gate 582's recorded model-`Bp`
values are nonetheless

```text
Bp|gram|1.5 = 0.4998    Bp|gram|2.0 = 0.4608    Bp|gram|3.0 = 0.5074
```

all **below** the floor `0.6191`.

That is the sharper reading of this gate.  The binding constraint is not the
concentration *budget*, which the geometry supplies in abundance; it is *where*
the weight sits.  The ceiling is attained only by a step function switching at
the argmax `x \approx 0.89\text{--}0.96`, and a smoothly varying envelope --- which
is what an actual mode is --- falls roughly twenty percent short even with two
orders of magnitude of budget in hand.

### 8.4 What this does and does not establish

Within the **Gram class**, which Gate 582 declares primary: the `R_int = 2.0`
branch is excluded at every concentration, and the other two are cleared only
by an envelope shape that the measured one does not have, despite ample budget.

The **curvature class** clears at `C = 1.5\text{--}2`.  It is a registered
variant, not the primary channel, and this gate does not exclude it.

`C` is a declared parameter, so these are a family of conditional bounds.  A
large critical `C` is evidence, not proof.  Nothing here computes a profile, an
overlap, a metric or a Gate-583 observable, and **no predictions-ledger row is
un-parked or retired** --- that remains an author decision on the evidence.

Arithmetic: floating point on the cached committed shell data, as in Gates 582,
583 and 630.
