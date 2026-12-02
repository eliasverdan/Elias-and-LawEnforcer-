# Gate 622: the charged coefficient lines realized on the certified tube (v94)

**Planned certificate:** `scripts/622_charged_coefficient_lines_on_tube.py`

**Registration frozen on 2026-08-16 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Gates
607--621, their scripts, notes and artifacts are read-only inputs.  No artifact
directory, shared ledger, manuscript source or downstream numerical object may
be changed.

## 1. Question and inherited boundary

Gate 620 certified an embedded tubular radius; Gate 621 pinned the canonical
holomorphic 2-form and the Ricci-flat volume density on that tube, with no PDE.
A charged resolved-core profile needs two ingredients: a volume, now fixed, and
a **charged line bundle** with a Hermitian metric.  Gate 609 §5 supplies only
the abstract coefficient-line topology --- degree vectors `d_0=0`, `d_1=e_2`,
`d_2=e_3`, two charged classes of order three, inverse in `coker(-Q)`, boundary
characters `a=(0,1,-1)` and spin-c determinant characters `2a=(0,2,1) mod 3`.
Those are lattice statements about an abstract plumbing.

This gate asks whether the charged coefficient lines can be realized as
**actual holomorphic line bundles on the certified tube**, given by explicit
Cech transition data on the Gate-620 certified overlaps, with their degree
vectors and discriminant classes *derived* rather than imported.

It constructs no Hermitian metric, no HYM connection, no Kähler metric, no
operator, no mode, no profile and no overlap integral, and computes no
Gate-583 observable.

## 2. Frozen dependencies, scope and arithmetic

Consume, without mutation, Gate 607's manifest, hashes, resolved atlas and
transition-cocycle artifacts, `scripts/sc491_k3_atlas_helpers.py`, and the
notes and scripts of Gates 608, 609, 612, 614, 616, 619, 620 and 621.  These
prior results must be retained verbatim:

```text
608  18/18 checks passed, EXIT A
609  39/39 PASS, EXIT A -- ABSTRACT BENCHMARK, sc609-f4b3ba672574799d07ba
612  40/40 checks passed, EXIT H, sc612-85996490a880cec4c276
616  26/26 checks passed, EXIT H, sc616-73081716cdb30650e41d
619  13/13 checks passed, EXIT A -- EDGE EXHAUSTION READY, sc619-3d3f7375aaeb99e99df7
620  19/19 checks passed, EXIT A -- EMBEDDED TUBULAR RADIUS, sc620-1d6e0f3dfa2817853fd0
621  16/16 checks passed, EXIT A -- CANONICAL VOLUME PRODUCTIZED ON THE TUBE,
     sc621-b38ebf8267504a021976
```

The evaluator is read only, disables bytecode, passes a syntax-tree mutation
guard, and verifies a before/after inventory of every consumed input.  All
decisions use exact SymPy identities, exact integer lattice arithmetic and
exact rational bounds.  Sampling and floating-point classification are
forbidden.  The tested radius is the Gate-620 certified `r=1/65536`.

## 3. Frozen intersection lattice

Use the Gate-609 curve order `(C_1,...,C_6)`, Euler weight `-2` at every
vertex and edges `{14,15,16,53,62}`, giving

\[
 Q=
 \begin{pmatrix}
 -2&0&0&1&1&1\\ 0&-2&0&0&0&1\\ 0&0&-2&0&1&0\\
 1&0&0&-2&0&0\\ 1&0&1&0&-2&0\\ 1&1&0&0&0&-2
 \end{pmatrix},
 \qquad \det Q=3,
\]

with the Gate-611 marking `D0=C1, E3=C2, E2=C3, Bd=C4, Bu=C5, Bv=C6`.

## 4. Obligation 1 -- explicit cocycles on the certified overlaps

Materialize three line bundles as Cech 1-cochains on the ten-chart tube cover,
assigning to each of the ten Gate-616 intended edges a nowhere-zero
holomorphic transition function:

```text
L_0 : 1 on every edge.
L_1 : (Bv_e)^(-1) on  Bv:e-chart -> B4A:w ;   1 on the other nine edges.
L_2 : (Bu_e)^(-1) on  Bu:e-chart -> B2:t  ;   1 on the other nine edges.
```

Nonvanishing may not be asserted.  It must be taken from the Gate-619 `EXIT A`
principal factor table, whose outer-reciprocal row certifies `|e| >= 2/3` in
both directions on exactly those two edges, and the certificate must verify
that constant is present.

## 5. Obligation 2 -- the cocycle condition, with the nerve derived

Derive the nerve of the ten-chart cover from the Gate-616 edge list: ten
vertices, ten edges and the single registered 2-simplex
`{B4D:v, B4D:u, Bd:c-chart}`.  The certificate must **compute** its Betti
numbers rather than assert them --- connectivity giving `b_0=1`, hence one
independent cycle, killed by the unique triangle, hence `b_1=0` --- so the
2-simplex carries the entire cocycle obligation.  Verify the cocycle
identity `g_AB * g_BC * g_CA = 1` there exactly for all three bundles.

## 6. Obligation 3 -- degree vectors by derived winding

Fix the degree convention by **calibration, not declaration**.  Gate 620
derives the normal frame factors; the final-conic and outer normal cocycles
have factor `sigma*Z^2` and `Z^2`, and the normal bundle of every core is
`O(-2)`.  Requiring the convention to return `-2` there fixes

\[
 \deg \;=\; -\,\mathrm{wind},
 \qquad
 \mathrm{wind}(g)=\frac1{2\pi i}\oint d\log g
\]

taken in the source chart's base coordinate.  The certificate must exhibit
that calibration on all six cores before using it.

Then, for each bundle and each of the six curves, compute the degree by:

1. identifying the arms covering that curve and the edges between them;
2. restricting the transition function to the curve and reading the exact
   exponent of the base coordinate, using the Gate-620 reciprocal base relation
   for the two caps; and
3. for edges not covering the curve, discharging the contribution by the
   Gate-620 intended-edge **cross-curve exclusion** rows, which prove the
   relevant arm pairs empty.

A curve may be given degree zero only when every edge either carries the
transition `1` or has a Gate-620 exclusion row.  The results must be exactly
`d_0=0`, `d_1=e_2`, `d_2=e_3`.

## 7. Obligation 4 -- the discriminant census

By exact integer arithmetic on `-Q`:

1. compute the Smith normal form and confirm `coker(-Q) = Z/3`;
2. compute the order of every basis class `[e_j]`, `j=1..6`;
3. prove `[e_2]+[e_3]=0`, so the two charged classes are inverse;
4. prove `[e_2]` and `[e_3]` are **not** in the image of `-Q`, hence neither
   charged line is a divisor supported on the exceptional locus --- they are
   genuinely new bundles on the tube, not pullbacks;
5. re-derive the Gate-609 boundary characters `a=(0,1,-1)` and the spin-c
   determinant characters `2a=(0,2,1) mod 3` from the actual degree vectors;
6. report the full census of which cores carry a charged class and which
   classes coincide, so that the Gate-609 choice of representatives is exhibited
   as a choice.

## 8. Registered exits

1. **EXIT A -- CHARGED LINES REALIZED ON THE TUBE:** all four obligations pass
   at `r=1/65536`.  Report the three degree vectors, the discriminant census
   and the derived boundary characters.
2. **EXIT H -- CHARGED LINE HARD STOP:** the cochains are materialized but a
   nonvanishing, cocycle, winding or census row is not derivable.  Name the
   first missing row.
3. **EXIT C -- EXACT COCYCLE/DEGREE FAILURE:** a transition, cocycle identity,
   calibration, degree vector or lattice statement is false.
4. **EXIT P -- PROVENANCE/SCOPE FAILURE:** preregistration, dependency hashes,
   retained prior exits or read-only scope fails.

**Declared imported remark, load-bearing for nothing in the exits.**  On a
neighbourhood of a configuration of rational curves resolving a rational
singularity one has `H^1(O)=0`, so the degree vector determines a line bundle
up to isomorphism.  This gate does not prove that and does not need it: its
claims are about the exhibited cocycles and their derived invariants only.

Under every exit the readiness of the Hermitian bundle metric, HYM connection,
K3 Yau metric, conforming Wilson-complement mesh, collar flow, APS operator,
kernel, cokernel, charged resolved-core profiles and overlap integrals remains
**false**, and the Gate-583 wall is untouched.

Everything above this line was frozen before the certificate was created or
run.

## 9. Audited evaluation record (2026-08-16)

Two complete `--json` runs were byte-identical.  Final report:

```text
19/19 checks passed
EXIT A -- CHARGED LINES REALIZED ON THE TUBE
CERTIFIED_RADIUS=1/65536
BOUNDARY_CHARACTERS_a=(0, 1, -1)
FIRST_MISSING_ROW=none
COMMON_ID=sc622-01c00087c13b31d179cf
PAYLOAD_SHA256=01c00087c13b31d179cf6e5ccd0a3b3082a60ccb96ae76defa33f28725f69296
SERIALIZED_BYTES=28447
```

The canonical invocation is

```text
numerics\venv\Scripts\python.exe -B scripts\622_charged_coefficient_lines_on_tube.py
```

As in Gates 619--621 the Microsoft Store base interpreter recorded by that venv
was inaccessible in the managed runner; the audit used an available CPython
runtime with the project's `numerics\venv\Lib\site-packages`, with no package
installed or changed.

### 9.1 Disclosed corrections, made against this gate's own first run

The first complete evaluator returned `17/17` with the same exit.  Two of its
rows were weaker than they read:

1. **The "calibration" was a tautology.**  `calibration_rows` wrote the normal
   frame factor `base**2` by hand and then checked that `-wind(base**2) = -2`.
   That tests nothing.  The corrected version *derives* the five factors: for
   the three final-conic `e/c` siblings from the `Xi` conjugacy identity
   `e*p = sigma*Z^2*W`, re-verified here; for the two outer caps from the actual
   Gate-608 transition, with fibre-multiplicativity re-checked.  The derived
   factors are `-frame_base**2` for `Bd` (where `sigma=-1`) and `frame_base**2`
   for `Bu`, `Bv`, `C2`, `C3` --- all winding `2`, all returning degree `-2`.
2. **The winding sum was used where it is not a degree.**  A single-edge
   winding equals the degree only when the curve is covered by exactly two arms
   across exactly one edge.  `C1` is covered by five arms in four charts, so for
   a general cocycle its degree is a cyclic sum, not this one.  The corrected
   version carries an explicit validity guard and admits a row only under
   "two arms across one edge" or "all transitions trivial"; `C1` passes under
   the second, which is legitimate because all three bundles are trivial on
   every `C1` edge, so the class is zero for any ordering.  All 18 rows are
   justified.  A gate that later needs a nontrivial degree on `C1` must supply
   the cyclic rule; this one does not and says so.

A third item was made honest rather than corrected: the generator of
`coker(-Q) = Z/3` is a choice, and the opposite generator returns `-a`.  The
certificate now records the generator, reports both labellings, and separates
the **generator-independent** content --- the charged-core set, the coincidence
partition, and the fact that the pair is inverse --- from the generator-
dependent sign of `a`.

### 9.2 What was proved

**Obligation 1.**  Thirty cochain rows over three bundles and ten edges, with
exactly two nontrivial transitions.  Their nonvanishing is not asserted: it is
the Gate-619 `EXIT A` outer-reciprocal principal bound `2/3`, whose presence in
that note is a required provenance needle.

**Obligation 2.**  The nerve is computed, not declared: ten vertices, ten
edges, one triangle, `b_0 = 1`, one independent cycle, triangle boundary rank
`1`, hence `b_1 = 0`.  The single 2-simplex therefore carries the whole cocycle
obligation, and all three cocycles close there exactly.

**Obligation 3.**  With the calibrated rule `deg = -wind`, the derived degree
vectors over `(C_1,...,C_6)` are

```text
L_0 = (0,0,0,0,0,0)
L_1 = (0,1,0,0,0,0)   = e_2
L_2 = (0,0,1,0,0,0)   = e_3
```

exactly the Gate-609 registration `d_0=0`, `d_1=e_2`, `d_2=e_3`.  Every
zero-degree row is discharged either by a trivial transition or by a Gate-620
cross-curve exclusion proving the relevant arm pair empty --- in particular the
`C6`/`C2` and `C5`/`C3` pairs on the two charged edges.

**Obligation 4.**  Exact integer lattice arithmetic gives Smith invariants
`(1,1,1,1,1,3)`, so `coker(-Q) = Z/3`.  Both `[e_2]` and `[e_3]` have order
three; `[e_2]+[e_3] = 0`, so they are inverse; `3[e_2]` and `3[e_3]` are in the
image while **neither `[e_2]` nor `[e_3]` is** --- so neither charged line is a
divisor supported on the exceptional locus.  They are genuinely new bundles on
the tube, not pullbacks.  The boundary characters `a = (0,1,-1)` and spin-c
determinant characters `2a = (0,2,1) mod 3` are recovered.

**The census, which is new.**  Four of the six cores carry an order-three
class, not two:

```text
class 0    : e_1, e_4   (D0, Bd)
class +1/3 : e_2, e_5   (E3, Bu)
class -1/3 : e_3, e_6   (E2, Bv)
```

So Gate 609's `d_1=e_2`, `d_2=e_3` is exhibited as a **choice of
representatives**: `e_5` and `e_6` would serve equally, and the partition
`{D0,Bd} / {E3,Bu} / {E2,Bv}` is the generator-independent structure.

### 9.3 Retained boundary

This gate supplies holomorphic and topological data only.  The Hermitian
bundle metric, the HYM connection, the K3 Yau metric, the mesh, the collar
flow, the APS operator, its kernel and cokernel, the charged resolved-core
profile shapes and every overlap integral remain **false**, and the Gate-583
wall is untouched.  Of the two ingredients of a charged profile, Gate 621 fixed
the volume and this gate fixes the bundle; what is still missing is the metric
on each of them.
