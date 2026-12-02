# Gate 623: charged cohomology census on the exceptional configuration (v94)

**Planned certificate:** `scripts/623_charged_cohomology_census.py`

**Registration frozen on 2026-08-16 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Gates
607--622, their scripts, notes and artifacts are read-only inputs.  No artifact
directory, shared ledger, manuscript source or downstream numerical object may
be changed.

## 1. Question and inherited boundary

Gate 622 realized the charged coefficient lines as explicit Cech data on the
Gate-620 certified tube, with derived degree vectors `d_0=0`, `d_1=e_2`,
`d_2=e_3`, and showed that four of the six cores carry an order-three
discriminant class, so the Gate-609 assignment is a choice of representatives.

A charged mode is a cohomology class, not a bundle.  This gate asks the first
question that is decidable without any metric:

> On the exceptional configuration `E`, what are `h^0` and `h^1` of the
> Gate-622 bundles, and how do they vary across representatives of the same
> discriminant class?

The answer is pure exact linear algebra over `Q`.  It constructs no Hermitian
metric, no HYM connection, no Kähler metric, no operator, no harmonic
representative, no profile and no overlap integral, and computes no Gate-583
observable.

## 2. Frozen dependencies, scope and arithmetic

Consume, without mutation, Gate 607's manifest, hashes and resolved atlas,
`scripts/sc491_k3_atlas_helpers.py`, and the notes and scripts of Gates 608,
609, 616, 620, 621 and 622.  These prior results must be retained verbatim:

```text
608  18/18 checks passed, EXIT A
609  39/39 PASS, EXIT A -- ABSTRACT BENCHMARK, sc609-f4b3ba672574799d07ba
616  26/26 checks passed, EXIT H, sc616-73081716cdb30650e41d
620  19/19 checks passed, EXIT A -- EMBEDDED TUBULAR RADIUS, sc620-1d6e0f3dfa2817853fd0
621  16/16 checks passed, EXIT A -- CANONICAL VOLUME PRODUCTIZED ON THE TUBE,
     sc621-b38ebf8267504a021976
622  19/19 checks passed, EXIT A -- CHARGED LINES REALIZED ON THE TUBE,
     sc622-01c00087c13b31d179cf
```

The evaluator is read only, disables bytecode, passes a syntax-tree mutation
guard, and verifies a before/after inventory of every consumed input.  All
arithmetic is exact rational linear algebra and exact integer lattice
arithmetic.  Sampling and floating-point classification are forbidden.

## 3. The nodal curve, from Gate 609

Build `E` from the Gate-609 data: six components `C_1,...,C_6`, each a `P^1`,
and five nodes given by the edge set `{14,15,16,53,62}` with the registered
affine node coordinates

```text
C_1 : C_4 at 0,  C_5 at 1,  C_6 at -1
C_5 : C_1 at 0,  C_3 at infinity
C_6 : C_1 at 0,  C_2 at infinity
C_2 : C_6 at 0
C_3 : C_5 at 0
C_4 : C_1 at 0
```

The certificate must **derive** that the dual graph is a tree --- six vertices,
five edges, connected and acyclic --- and must not assume it.  It must then
obtain `h^0(O_E)=1` and `h^1(O_E)=0` from its own machinery, which is the
computed statement that `p_a(E)=0` and the singularity is rational, and hence
that a line bundle on `E` is determined up to isomorphism by its multidegree.

## 4. Obligation 1 -- the exact normalization sequence

For a multidegree `d = (d_1,...,d_6)` use

\[
 0 \to L \to \bigoplus_i L|_{C_i} \to \bigoplus_{p} \mathbb C_p \to 0,
\]

with `L|_{C_i} = O_{P^1}(d_i)`, giving

\[
 0 \to H^0(L) \to \bigoplus_i H^0(O(d_i))
   \xrightarrow{\ \mathrm{ev}\ } \mathbb C^5
   \to H^1(L) \to \bigoplus_i H^1(O(d_i)) \to 0 .
\]

The certificate must materialize `ev` as an explicit rational matrix: columns
are the binary-form basis `x^k y^{d_i-k}` of each `H^0(O(d_i))` with `d_i>=0`,
rows are the five nodes, and the entry is the evaluation of that basis element
at the node's registered coordinate, with the value at infinity taken as the
leading coefficient.  Then

\[
 h^0 = \#\mathrm{cols} - \mathrm{rank},
 \qquad
 h^1 = (5-\mathrm{rank}) + \sum_i \max(0,-d_i-1).
\]

The rank must be exact over `Q`.  A row passes only if it also satisfies the
independent consistency identity

\[
 h^0-h^1 \;=\; \chi \;=\; \textstyle\sum_i d_i + 1 ,
\]

which uses `chi(O_E)=1` derived in §3.  Any row failing it is an EXIT C.

## 5. Obligation 2 -- the census

Enumerate every multidegree in the frozen box `|d_i| <= 2`, that is `5^6`
rows.  For each, record `(h^0,h^1,chi)`, and its discriminant class in
`coker(-Q) = Z/3` computed by the Gate-622 rule.  Then tabulate, for each of
the three classes:

1. the set of realized `(h^0,h^1)` pairs;
2. whether any representative has `h^1 != 0`, and if so the minimal total
   degree `sum d_i` among those; and
3. the `(h^0,h^1)` of the Gate-622 representatives `L_0`, `L_1`, `L_2` and
   their duals, called out individually.

The box is a declared bound, not a claim of exhaustiveness over `Z^6`, and the
certificate must say so in its own output.

## 6. Obligation 3 -- the second-order term, and the named limitation

Cohomology on `E` is only the first term of the formal neighbourhood.  The
certificate must be explicit that `H^*(\text{tube}, L)` is **not** computed
here.  It must supply the exact second-order Euler characteristic from

\[
 0 \to L|_E \otimes O_E(-E) \to L|_{2E} \to L|_E \to 0,
\]

where `O_E(-E)|_{C_i} = O(-(Q\mathbf 1)_i)`; the certificate must compute
`Q\mathbf 1` itself, obtain the twist multidegree, and report
`chi(L|_{2E}) = chi(L|_E) + chi(L|_E \otimes O_E(-E))` exactly, together with
the long-exact-sequence bounds on `h^0` and `h^1` at second order.  It may not
promote those bounds to values.

## 7. Registered exits

1. **EXIT A -- CENSUS COMPLETE:** the tree, the rationality statement, every
   consistency identity, the full box census and the second-order data all
   pass.  Report the per-class tables and the called-out Gate-622 rows.
2. **EXIT H -- CENSUS HARD STOP:** the machinery is materialized but a required
   row is not derivable.  Name the first missing row.
3. **EXIT C -- EXACT COHOMOLOGY FAILURE:** the graph is not a tree,
   `h^1(O_E) != 0`, or some row violates `h^0-h^1 = chi`.
4. **EXIT P -- PROVENANCE/SCOPE FAILURE:** preregistration, dependency hashes,
   retained prior exits or read-only scope fails.

No exit computes a harmonic representative, a profile shape, an overlap
integral or any Gate-583 observable, and none promotes a statement about
`H^*` of the tube.  A vanishing `h^1` on `E` is a statement about `E` only.

Everything above this line was frozen before the certificate was created or
run.

## 8. Audited evaluation record (2026-08-16)

Two complete `--json` runs were byte-identical.  Final report:

```text
18/18 checks passed
EXIT A -- CENSUS COMPLETE
CENSUS_ROWS=15625  (box |d_i|<=2, declared bound)
COMMON_ID=sc623-2e6c4bb32178caacad62
PAYLOAD_SHA256=2e6c4bb32178caacad62169fb9a633b44a25464ddd356e8fad4a21dc9e927436
SERIALIZED_BYTES=6790
```

The canonical invocation is

```text
numerics\venv\Scripts\python.exe -B scripts\623_charged_cohomology_census.py
```

As in Gates 619--622, the venv's recorded base interpreter was inaccessible in
the managed runner; the audit used an available CPython runtime with the
project's `numerics\venv\Lib\site-packages`, with nothing installed or changed.

### 8.1 Disclosed corrections, made against this gate's own registration

**The registered "independent consistency identity" is not independent.**
Section 4 requires `h^0 - h^1 = chi` and calls it an independent check.  It is
not: substituting the definitions gives
`cols - rank - (5 - rank) - sum max(0,-d_i-1)`, in which the rank cancels, and
the remainder is the identity `max(0,x) - max(0,-x) = x` at `x = d_i+1`.  The
statement therefore holds for *any* rank whatsoever and cannot fail.  It is
retained as bookkeeping and relabelled in the output as "algebraically
automatic, not evidence".

It is replaced by a genuinely independent check: **Serre duality on `E`**,
`h^1(L) = h^0(omega_E - L)`, which runs the same machinery on a *different*
multidegree and compares.  It holds on all 15625 census rows with zero
violations.  Its ingredient `omega_E` is itself derived two independent ways
and required to agree --- from node valences, `-2 + val(C_i)`, giving
`(1,-1,-1,-1,0,0)` with valences `(3,1,1,1,2,2)`; and from adjunction
`omega_E = O_E(E)` with `K_X` trivial, giving `Q*1 = (1,-1,-1,-1,0,0)`.

**An implicit argument was made executable.**  The evaluation matrix compares
two branch values in one fibre, so it depends on the relative trivialization at
each node.  The certificate now records the derivation that a tree admits a
global normalization of those gluings --- root `C1`, spanning tree reaching all
six components, five edges equal to six minus one, hence no cycle condition ---
so the computed rank does not depend on the gluing data.

**A comparison bug was caught by the certificate itself.**  The first run
returned `EXIT C` because the Gate-609 node table lists pairs in its own order
(`(4,2)`, `(5,1)`), which did not match the sorted pairs read off the
intersection matrix.  Normalizing both sides shows the edge sets agree exactly;
the failure was in the comparison, not the data.

### 8.2 What was found

The dual graph is derived to be a tree, and the machinery returns
`h^0(O_E)=1`, `h^1(O_E)=0`, so `p_a(E)=0`, the singularity is rational, and a
multidegree determines the bundle on `E` up to isomorphism.

**The Gate-622 representatives carry no charged cohomology at first order:**

```text
L_0       d=(0,0,0,0,0,0)   h0=1  h1=0   chi=1   class 0
L_1       d=(0,1,0,0,0,0)   h0=2  h1=0   chi=2   class 1
L_2       d=(0,0,1,0,0,0)   h0=2  h1=0   chi=2   class 2
L_1 dual  d=(0,-1,0,0,0,0)  h0=0  h1=0   chi=0   class 2
L_2 dual  d=(0,0,-1,0,0,0)  h0=0  h1=0   chi=0   class 1
```

This is **not** a statement that the charged classes carry no cohomology.  The
census shows `h^1 != 0` is abundant inside every class --- 4235 of 5200 rows in
each charged class, with total degree ranging over `[-11, 8]`.  What the census
shows is that `h^*` is **not a function of the discriminant class**: it varies
across representatives, and the Gate-622 representatives happen to be among
those with `h^1 = 0`.

The sharpest number is the distance to the nearest same-class representative
that does carry `h^1`:

```text
L_1       L1 = 2   at d=(-2,1,0,0,0,0)   h1=1
L_2       L1 = 2   at d=(-2,0,1,0,0,0)   h1=1
L_1 dual  L1 = 1   at d=(-1,-1,0,0,0,0)  h1=1
L_2 dual  L1 = 1   at d=(-1,0,-1,0,0,0)  h1=1
```

In each case the move is a twist on the **central curve `C1 = D0`** only, and
`-2e_1` and `-e_1` lie in the image of `-Q`, so the class is unchanged.

Second-order Euler characteristics on `2E` are exact via the conormal twist
`O_E(-E)` of multidegree `(-1,1,1,1,0,0)`: `chi(L_0|_{2E}) = 4`,
`chi(L_1|_{2E}) = chi(L_2|_{2E}) = 6`, with long-exact-sequence upper bounds
`h^1 <= 0` at that order for all five named bundles.

### 8.3 The newly sharpened open item

Gate 622 showed the discriminant class does not determine the bundle; this gate
shows the class does not determine the cohomology either.  **Nothing in the
committed machinery yet selects the representative**, and the charged-mode
count depends on that selection.  That is a named selection question, not a
result: it is now the first thing a successor must settle, ahead of any metric.

### 8.4 Retained boundary

This is `H^*(E, L|_E)`, the first term of the formal neighbourhood.
`H^*(\text{tube}, L)` is **not** computed here, and a vanishing `h^1` on `E` is
a statement about `E` only.  No harmonic representative, Hermitian metric, HYM
connection, Kähler metric, operator, profile shape or overlap integral is
constructed, and no Gate-583 observable is computed or bounded.
