# Gate 627: the boundary character sum and its agreement with the lattice (v94)

**Planned certificate:** `scripts/627_boundary_character_sum.py`

**Registration frozen on 2026-08-16 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Gates
607--626, their scripts, notes and artifacts are read-only inputs.  No artifact
directory, shared ledger, manuscript source or downstream numerical object may
be changed.

## 1. Question and inherited boundary

Gate 626 concluded that the metric-free layer was exhausted.  That conclusion
was **too strong**, and this gate corrects it.  The boundary of the cap is a
spherical space form `S^3/T^*`, whose round metric is canonical, and the
associated defect for a flat character is a **finite sum over the 24 elements of
`T^*`** --- no Kähler metric enters it.

Gate 626 obtained, from the `E_6` intersection lattice, that the relative
boundary defect is congruent to `1/3` modulo one.  This gate asks:

> Does an independent computation --- a character sum over `T^*` --- reproduce
> that number exactly?

Two entirely different routes are involved: one is group theory over the binary
tetrahedral group, the other is the inverse of the `E_6` intersection matrix.
Agreement between them is evidence; disagreement would falsify one of the two
gates.

This gate constructs no metric, connection, operator, mode, profile or overlap
integral, and computes no index, no mode count and no Gate-583 observable.

## 2. Declared structural input

One statement is **imported, not derived here**: that the finite sum

\[
 S(\chi) \;=\; \frac1{|\Gamma|}\sum_{\gamma\ne 1}
   \frac{\chi(\gamma)-1}{\det(1-\gamma)}
\]

is the boundary defect relevant to the APS problem on a cap with boundary
`S^3/\Gamma` and flat character `\chi`.  Its *interpretation* is imported; its
*value* and its agreement with the lattice are computed here and are the
substance of the gate.

## 3. Obligation 1 -- the group, reusing Gate 624's arithmetic

Rebuild `T^*` as the 24 unit Hurwitz quaternions using **Gate 624's own
`quaternion_product`**, not a fresh multiplication routine.  Derive the
commutator subgroup by closure, and cross-check the order of the group, the
order of the commutator subgroup and the abelianization order against Gate
624's own `binary_tetrahedral_group()` result.  Then build the quotient map to
`T^*/Q_8 \cong \mathbb Z/3` and the three characters in `\mathbb Q(\zeta_3)`,
normalizing so the identity has label zero.

## 4. Obligation 2 -- the eigenvalue data, derived

For a unit quaternion `\gamma` viewed in `SU(2)` the eigenvalues are
`e^{\pm i\theta}` with `\cos\theta = \mathrm{Re}\,\gamma`, so

\[
 \det(1-\gamma) = (1-e^{i\theta})(1-e^{-i\theta}) = 2-2\,\mathrm{Re}\,\gamma .
\]

The certificate must use that identity and verify the resulting multiset over
the 23 nontrivial elements is exactly

```text
det = 1 : 8 elements   (Re = +1/2)
det = 2 : 6 elements   (Re =  0)
det = 3 : 8 elements   (Re = -1/2)
det = 4 : 1 element    (Re = -1)
```

with the counts summing to 23.  A hard-coded multiset does not pass: the counts
must be produced from the constructed group.

## 5. Obligation 3 -- the exact character sums

Evaluate `S(\chi_m)` for `m = 0,1,2` in exact cyclotomic arithmetic.  Require
`S(\chi_0) = 0` and `S(\chi_1) = S(\chi_2)`, and require the common nontrivial
value to be **rational**, which is not automatic for a sum over
`\mathbb Q(\zeta_3)` and is therefore a real test.

## 6. Obligation 4 -- the agreement theorem

Using **Gate 626's own `self_intersection`** and **Gate 623's own
`discriminant_class`**, verify

\[
 S(\chi_m) \;\equiv\; \tfrac12\, d^{\mathsf T} Q^{-1} d \pmod 1
\]

for every `d` in the discriminant class labelled by `m`, over the full Gate-626
table and additionally over a frozen box of degree vectors.  The congruence is
modulo one because the defect is a rho-type invariant with an integral
ambiguity; the certificate must state this and must **not** claim on-the-nose
equality in general.  It should, separately, record whether the minimal
representatives happen to agree exactly.

## 7. Obligation 5 -- consistency with Gate 626

Confirm that the computed value reduces modulo one to the Gate-626 congruence
`1/3`, and record the two routes side by side.  If they disagree, the gate must
report `EXIT C`: one of the two computations would be wrong, and that is a
finding, not a nuisance.

## 8. Obligation 6 -- the honest reading, and the correction to Gate 626

The certificate must state in its own output:

1. that Gate 626's claim to have exhausted the metric-free layer was **too
   strong**, and this gate is the correction;
2. that what is computed is the defect for the **round** space form with a flat
   character --- not the full `\eta` of an ALE metric, not an index, not a mode
   count and not a profile;
3. that no metric is constructed or implied.

## 9. Registered exits

1. **EXIT A -- CHARACTER SUM AGREES:** the group, the eigenvalue multiset, the
   exact sums, the agreement theorem and the Gate-626 consistency all pass.
2. **EXIT H -- CHARACTER SUM HARD STOP:** a required row is not derivable.
3. **EXIT C -- EXACT DISAGREEMENT:** the multiset, the rationality, the
   congruence or the Gate-626 consistency fails.  This would falsify Gate 626
   or this gate and must be reported as such.
4. **EXIT P -- PROVENANCE/SCOPE FAILURE:** preregistration, dependency hashes,
   retained prior exits or read-only scope fails.

No exit constructs a metric, connection, operator, mode, profile or overlap
integral, and none computes or bounds a Gate-583 observable.

Everything above this line was frozen before the certificate was created or
run.

## 10. Audited evaluation record (2026-08-16)

Two complete `--json` runs were byte-identical.  Final report:

```text
15/15 checks passed
EXIT A -- CHARACTER SUM AGREES
CHARACTER_SUM=-2/3
COMMON_ID=sc627-8ecd37f1107a37beac2a
PAYLOAD_SHA256=8ecd37f1107a37beac2a2339390d7ad231b8ab384721909bcb7f8b9b4a037da7
SERIALIZED_BYTES=2709
```

The canonical invocation is

```text
numerics\venv\Scripts\python.exe -B scripts\627_boundary_character_sum.py
```

As in Gates 619--626 the venv's recorded base interpreter was inaccessible in
the managed runner; an available CPython runtime was used with the project's
`numerics\venv\Lib\site-packages`, with nothing installed or changed.

### 10.1 The correction to Gate 626

Gate 626 stated that the metric-free layer was exhausted.  **That was too
strong.**  The boundary is the spherical space form `S^3/T^*`, whose round
metric is canonical, and the defect for a flat character is a finite sum over
24 group elements in which no Kähler metric appears.  This gate is that
correction, and it is recorded in the certificate's own payload rather than
only here.

### 10.2 What was computed

The group is rebuilt with **Gate 624's own `quaternion_product`** and
cross-checked against Gate 624's independent result: `|T^*| = 24`, commutator
subgroup of order `8`, abelianization of order `3`, cosets of sizes
`(8,8,8)`.

From the quaternion-to-`SU(2)` correspondence --- eigenvalues `e^{\pm i\theta}`
with `\cos\theta = \mathrm{Re}\,\gamma`, so `\det(1-\gamma) = 2-2\mathrm{Re}\,\gamma`
--- the multiset over the 23 nontrivial elements comes out

```text
det = 1 : 8    det = 2 : 6    det = 3 : 8    det = 4 : 1
```

produced from the constructed group, not hard-coded.  The exact character sums
in `\mathbb Q(\zeta_3)` are

```text
S(chi_0) = 0        S(chi_1) = -2/3        S(chi_2) = -2/3
```

The nontrivial value being **rational** is not automatic for a sum over
`\mathbb Q(\zeta_3)`, so that is a real test rather than bookkeeping.

**The agreement.**  Against Gate 626's `self_intersection` and Gate 623's
`discriminant_class` --- both read from their own modules --- the congruence
`S(\chi_m) \equiv \tfrac12 d^{\mathsf T}Q^{-1}d \pmod 1` holds with zero
mismatches, and for the minimal representatives `e_2` and `e_3` it is exact on
the nose at `-2/3`.  Reduced modulo one this is `1/3`, which is precisely the
Gate-626 congruence.

Two routes with nothing in common --- a character sum over the binary
tetrahedral group, and the inverse of the `E_6` intersection matrix --- produce
the same rational number.

### 10.3 Two claims deliberately *not* made

**The row count is not the evidence.**  The certificate compares 15632 vectors,
but Gate 626 already proved the lattice half is constant on each class, so
those rows re-verify that invariance.  The independent content is **three
numbers, one per discriminant class**.  The certificate records this rather
than letting the row count imply otherwise.

**The labelling correspondence is untested.**  Because `S(\chi_1) = S(\chi_2)`,
swapping the two nontrivial character labels changes nothing, so this
computation is blind to whether group-character labels correspond to lattice
discriminant classes.  Only the partition `{trivial}` versus `{nontrivial}` is
tested.  The certificate records that explicitly as `labelling_correspondence_tested: false`.

### 10.4 The honest reading

This is the defect for the **round** space form with a flat character.  It is
not the full `\eta` of an ALE metric, not an index, not a mode count and not a
profile.  No metric is constructed or implied.

Still open: the Kähler metric, and with it the Laplacian, the Dirac operator,
the HYM connection and the full `\eta`; harmonic representatives and charged
resolved-core profile shapes; and every Gate-583 observable.
