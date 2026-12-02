# Gate 618: exceptional-stratified tubular embedding (v94)

**Planned certificate:** `scripts/618_exceptional_stratified_tubular_embedding.py`

**Registration frozen on 2026-08-15 before the certificate existed.**  This
gate may modify only this note and the planned certificate.  Gates 607--617,
their scripts and artifacts are read-only inputs.

## 1. Question and inherited blocker

Gate 617 proves the exact equation-aware separation of the `Bu:e` final `C5`
arm from the `Bv:e` final `C6` arm on their rational-transition stratum.  It
also closes every dense rational nonedge test, but correctly reports no
embedded radius.  Gate-608 dense transitions are obtained by composing a
source blowdown with a target rational inverse through common root
coordinates; they need not describe denominator-zero exceptional loci.

This gate asks whether the actual resolution records suffice to stratify those
exceptional loci, exhaust every intended-edge footprint intersection by
registered sibling/attachment domains, and prove pointwise pullback coverage
of the compact Gate-609 source.  Only after those objects are executable may
the transition-reflection theorem and a positive embedded radius be restored.

No exit constructs a global K3 metric, HYM connection, Wilson-complement
mesh, product collar, APS matrix, kernel, charged profile or overlap integral.

## 2. Frozen dependencies and arithmetic

Consume and verify Gate 607's manifest/hashes/resolved atlas/transition
artifact, `scripts/sc491_k3_atlas_helpers.py`, and Gates 608, 609, 611, 612,
614, 616 and 617 with their scripts.  Gate 617 must retain its audited
`22/22` Exit H, common ID `sc617-988b90eb4f0d1e3e8e2e`, exact Bu/Bv
separation lemma, and absence of an embedded radius.

The evaluator is read only, disables bytecode, passes a syntax-tree mutation
guard and verifies before/after inventories.  Exact SymPy identities and
rational outward modulus bounds decide every exit; samples are forbidden.

## 3. Atlas strata and allowed transition sources

The certificate may use only:

1. Gate 607's directed sibling maps together with their explicit
   `overlap_nonzero_denominators` fields;
2. the exact parent-child `edge_forward` substitutions reconstructed by Gate
   608, with inverse-domain denominators derived symbolically from those
   substitutions;
3. compositions of those registered sibling and attachment maps, with every
   intermediate nonzero factor pulled back to the source chart;
4. Gate 608's dense rational map only after the resulting stratum domain has
   independently been certified by items 1--3.

For each transition route serialize its source chart, target chart,
intermediate charts, coordinate expressions, nonzero factors, inverse check
and exact agreement with the dense map on that stratum.

## 4. Frozen intended-edge routes

Stratify the ten registered edges:

```text
B4D:v <-> B4D:u                         central sibling
B4D:v <-> Bd:c-chart                    Bd parent/child attachment
B4D:u <-> Bd:c-chart                    Bd attachment + central sibling
B4D:v <-> Bu:c-chart                    Bu parent/child attachment
B4D:u <-> Bv:c-chart                    Bv parent/child attachment
Bd:c-chart <-> Bd:e-chart               final sibling
Bu:c-chart <-> Bu:e-chart               final sibling
Bv:c-chart <-> Bv:e-chart               final sibling
Bu:e-chart <-> B2:t                     registered resolution-path composition
Bv:e-chart <-> B4A:w                    registered resolution-path composition
```

The first, final-sibling and every earlier sibling step must recover its
artifact `overlap_nonzero_denominators`.  A parent/child inverse must recover
the exceptional coordinate as its nonzero overlap factor.  The two outer
routes must be built through their exact resolution paths, not accepted merely
because the dense maps simplify to `x2=1/e` or `w=1/e`.

## 5. Denominator-zero exceptional ownership

For every route factor `h`, split the proof footprint into `h != 0` and
`h = 0`.  On `h != 0`, verify the route and its inverse exactly.  On `h = 0`,
the certificate must do one of the following with the actual chart equations
and registered resolution data:

1. prove the stratum is absent from one of the two footprint predicates;
2. assign it to a named sibling/attachment chart in the ten-chart cover and
   verify that chart's predicate; or
3. prove it is outside the compact source image.

Required centre ownership includes:

```text
ad=0       -> Bu resolution charts,
ad=-1      -> Bd resolution charts,
au=0       -> Bv resolution charts,
au=-1      -> the same Bd global point,
final sibling pivot=0 -> the appropriate e- or c-chart axis only,
outer reciprocal base e=0 -> the crossing e-chart, not the reciprocal cap.
```

An assertion that a zero denominator is simply “outside the overlap” is not
enough; the resolved point must be excluded or owned explicitly.

## 6. Exhaustive edge intersections

For every intended edge and every pair of arm disjuncts in its two proof
footprints, pull both predicates through the registered stratum route.  Prove
exactly one of:

1. a positive rational predicate contradiction makes the arm pair disjoint;
2. the arm pair lies in the nonzero route domain and both forward and inverse
   maps preserve all defining predicates; or
3. it lies in a registered common exceptional stratum with an explicit source
   equivalence.

The union of these rows must exhaust the full pairwise footprint intersection.
One witness per edge establishes nonemptiness but does not satisfy this
obligation.  The actual Bd 2-simplex must have compatible three-route strata
and its cocycle must remain exact.

## 7. Compact-source pullback coverage

Use Gate 616's 15 arm predicates and Gate 609's abstract plumbing charts.
For every abstract arm serialize:

- its source base/normal bounds and crossing ownership;
- the local map: ordinary implicit graph, registered attachment/sibling map,
  or Xi inverse;
- the target proof arm;
- each target upper/lower predicate pulled back to the source;
- a positive rational containment margin.

The rows must cover both affine caps of all six cores and both arms of all five
crossings.  Gate 609's `2r` raw crossing envelope, the central frame comparison
factor five, Gate 617's local implicit ledgers and Xi boundary-containment
bounds may be used, but a list of scalar constants without armwise pullbacks
does not prove coverage.

## 8. Complete global rerun

Test Gate 617's ladder

\[
 \{2^{-16},2^{-18},2^{-20},2^{-22},2^{-24},2^{-26},2^{-28},2^{-30}\}.
\]

At every candidate rerun:

1. all local branch, Xi and equation-aware separation bounds;
2. all dense nonedge tests plus the exceptional zero-stratum classifications;
3. all exhaustive intended-edge arm-pair rows;
4. the compact-source armwise pullback cover;
5. all exclusions, inverse identities and the Bd triangle.

Only if these pass does equality of target images reflect to an explicit source
transition equivalence.  The resulting continuous injection of the compact
Gate-609 quotient into the Hausdorff resolved K3 is then an embedding.  No
anchor or covering-degree argument is permitted.

## 9. Registered exits

1. **EXIT A -- EXCEPTIONAL-STRATIFIED TUBULAR EMBEDDING:** every registered
   object passes at one or more radii.  Report the largest passing radius.
2. **EXIT H -- EXCEPTIONAL-STRATIFICATION HARD STOP:** a required stratum
   route/domain, exhaustive edge row, or armwise source pullback is missing.
   Name the first missing object.
3. **EXIT C -- EXACT STRATIFIED-ATLAS FAILURE:** a registered sibling,
   attachment, equation, inverse, ownership or cocycle identity is false.
4. **EXIT P -- PROVENANCE/SCOPE FAILURE:** preregistration, dependency hashes
   or read-only scope fails.

Even Exit A promotes only the explicit tubular embedding and radius.  Metric,
HYM, mesh, collar-flow, APS, kernel, profile and overlap readiness remain
false.

Everything above this line was frozen before the certificate was created or
run.

## 10. Audited evaluation record (2026-08-15)

Run with

```text
numerics\venv\Scripts\python.exe -B scripts\618_exceptional_stratified_tubular_embedding.py
```

The final evaluator reports

```text
19/19 checks passed
EXIT H -- EXCEPTIONAL-STRATIFICATION HARD STOP
LARGEST_CERTIFIED_EMBEDDED_RADIUS=none
FIRST_MISSING_BOUND=predicate-derived principal-open/exceptional exhaustion for C3_reciprocal_cap <-> C3_outer_e_cap on B2:t <-> Bu:e-chart
COMMON_ID=sc618-08e36c014464112a174e
PAYLOAD_SHA256=08e36c014464112a174e63ed1152090c16715439328ca77106ee4c3c441dee95
SERIALIZED_BYTES=27161
```

Two independent JSON runs were byte-identical.  The `19/19` count means that
the hard stop was represented and enforced correctly; it does not mean that
the missing embedding obligations passed.

### 10.1 What closes

All ten registered intended-edge routes can be reconstructed from the actual
Gate-607 sibling and parent/child attachment maps.  Every intermediate
principal-open factor is pulled back to the route source.  After reducing a
rational pulled condition into the nonvanishing of both its numerator and its
denominator, all route factors have zero sets supported on the registered
exceptional coordinates.  Each composed route agrees identically with the
corresponding Gate-608 dense rational map wherever those factors are nonzero.
Thus the generic route algebra is no longer the obstruction.

The existing rational-disc predicate test also proves thirteen intended-edge
arm pairs disjoint.  Ten further arm pairs remain possible overlaps.  They are
serialized as unresolved route-domain candidates, not promoted from a scalar
margin table.

### 10.2 Audited hard stop

The earlier trial used one hard-coded positive constant per edge and treated a
named chart label as proof of exceptional ownership.  That is insufficient:
it does not pull both arm predicates through the route, prove each route
factor uniformly nonzero on their common set, or restrict the surface equation
and predicates to the factor-zero stratum.  The final evaluator therefore
withholds both exhaustive intended-edge coverage and exceptional ownership.
The first row in the deterministic ordering is the `C3_reciprocal_cap` versus
`C3_outer_e_cap` pair displayed above.

The subsequent obstruction is also retained.  Gate 609 is an abstract
plumbing quotient, and no consumed artifact serializes, for each of its fifteen
arms, a pointwise source representative, its implicit surface branch, any
active `Xi` inverse, and every target-predicate pullback.  Consequently compact
source coverage, exceptional nonedge completion, transition reflection and a
positive embedded radius all remain false.

### 10.3 Is a new geometric choice needed?

The missing source-to-ambient evaluator appears deterministically
constructible from the frozen data rather than requiring a new normal-bundle
scaling choice.  Gate 612 fixes the ten surface/pivot pairs and identifies the
source fibre with the displayed raw transverse coordinate.  It also specifies
an implicit-graph lift of `Xi_G^{-1}` on the three final e-pieces and the
ordinary implicit-graph lift on the other seven pieces, with unique-branch and
inverse-containment ledgers.

The next finite object is therefore an executable routing table that, for each
of the fifteen Gate-609 arms, serializes:

1. the abstract base/fibre coordinates and their selected ambient chart;
2. the certified unique implicit pivot branch;
3. `Xi_G^{-1}` on the active final pieces;
4. every pulled upper/lower proof predicate and its rational margin; and
5. all source overlap identifications, including factor-zero exceptional
   owners.

Before that table can support an embedding theorem, the ten unresolved
intended-edge rows must receive predicate-derived factor bounds and explicit
equation-aware zero-stratum ownership.  If the frozen transition formulas fail
to glue the resulting routing table, that exact failed equality—not an assumed
freedom—would identify the genuinely new nonlinear tubular datum.

No mesh, metric, HYM, collar-flow, APS, kernel, profile or overlap readiness is
promoted by this result.
