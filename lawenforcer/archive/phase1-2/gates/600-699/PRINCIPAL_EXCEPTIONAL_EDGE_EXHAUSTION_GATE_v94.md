# Gate 619: principal/exceptional intended-edge exhaustion (v94)

**Planned certificate:** `scripts/619_principal_exceptional_edge_exhaustion.py`

**Registration frozen on 2026-08-15 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Gates
607--618, their scripts, notes and artifacts are read-only inputs.

## 1. Question and exact inherited boundary

Gate 618 reconstructs all ten intended-edge routes from registered Gate-607
sibling and parent/child maps, pulls every intermediate principal-open factor
to the route source, and verifies exact agreement with the Gate-608 dense maps
where those factors are nonzero.  It correctly withholds edge exhaustion:
thirteen proof-arm pairs have rational predicate contradictions, but ten
possible overlap pairs still lack predicate-derived factor bounds and their
factor-zero strata lack equation-aware ownership proofs.

This gate asks only whether those intended-edge obligations can be closed.
It does not construct the subsequent fifteen-arm Gate-609 source-to-ambient
evaluator and cannot certify an embedded tubular radius.

## 2. Frozen dependencies, scope and arithmetic

Consume Gate 607's manifest, hashes, resolved atlas and transition artifact,
`scripts/sc491_k3_atlas_helpers.py`, and Gates 608, 609, 611, 612, 614, 616,
617 and 618 with their notes/scripts.  Gate 618 must retain audited Exit H,
common ID `sc618-08e36c014464112a174e`, payload SHA-256
`08e36c014464112a174e63ed1152090c16715439328ca77106ee4c3c441dee95`,
and no certified embedded radius.

The evaluator is read only, disables bytecode, passes a syntax-tree mutation
guard, and verifies inventories before and after the run.  Decisions use exact
SymPy identities and rational complex-disc bounds.  Sampling, floating-point
classification and independent-disc relaxations of a surface equation are
forbidden.

## 3. Frozen radii and footprints

Use Gate 617's ladder

\[
 \{2^{-16},2^{-18},2^{-20},2^{-22},2^{-24},2^{-26},2^{-28},2^{-30}\}
\]

and Gate 616's proof constants

\[
 B=3/2,\qquad C=2/5,\qquad \delta=1/5,
 \qquad N=6r.
\]

Recreate all fifteen proof-arm predicates from Gate 616.  Reconstruct both
directions of every Gate-618 route from registered sibling/attachment steps;
do not infer an exceptional transition from a dense birational map.

## 4. Principal-open bounds

For every intended edge and every ordered pair of its arm disjuncts, express
the common set in one route-source chart by adjoining the pulled target upper
and lower predicates to the source predicates and surface equation.  Each row
must then prove one of:

1. an exact positive rational predicate contradiction, hence disjointness; or
2. a positive lower bound for every reduced numerator and denominator factor
   of the forward route and its inverse, together with exact two-sided route
   identities on that principal open.

The first required row is

```text
B2:t / C3_reciprocal_cap  <->  Bu:e-chart / C3_outer_e_cap.
```

The registered route has `x2=1/Bu_e`.  Pulling the reciprocal-cap predicate
`|x2|<=B` must give `|Bu_e|>=1/B=2/3`; recording the constant `2/3` without
the symbolic identity and the pulled predicate is not a pass.

The other allowed elementary deductions are likewise required to be
executable from the route and arm records:

- central reciprocal: the appropriate bulk lower predicate bounds `ad` or
  `au` away from zero;
- `Bd:c -> B4D:v`: `ad+1=Bd_c`;
- `Bd:c -> B4D:u`: `au=1/(Bd_c-1)` and
  `au+1=Bd_c/(Bd_c-1)`, combined with `|Bd_c|<=C`;
- `Bu:c -> B4D:v` and `Bv:c -> B4D:u`: the parent base equals the child
  exceptional coordinate;
- final c/e siblings: `er=1/cr`, together with the target bounds
  `|eq|<=B` and `|er-sigma*eq^2|<=R_final`, gives
  `|cr|>=1/(B^2+R_final)`;
- outer reciprocal routes: the target reciprocal base equals `1/e`.

Every displayed identity must be recovered from the reconstructed map rather
than accepted as a string constant.

## 5. Factor-zero exceptional ownership

For every forward and inverse route factor `h`, and for every source arm,
restrict the actual source surface equation and every source predicate to each
root stratum `h=0`.  The certificate must decide exactly one of:

1. the source-arm predicates exclude the root with a positive rational
   margin;
2. the restricted set is retained by a named source arm, while the
   predicate-derived principal lower bound proves it is absent from the
   opposite footprint; or
3. a registered same-stage sibling/attachment map identifies it with a named
   exceptional arm, with the restricted equations and predicates agreeing
   exactly.

The row must serialize the factor, root, restricted surface equation, relevant
pulled predicates, owner chart/arm, exclusion identity and margin.  A Boolean
owner label is forbidden.  In particular, exhaust `ad=0,-1`, `au=0,-1`, all
three final sibling pivot-zero axes, and both outer `e=0` crossing axes in both
route directions.

## 6. Exhaustion and compatibility

At each radius require:

1. all thirteen inherited disjoint rows remain exact;
2. all ten possible-overlap rows carry forward and inverse principal-domain
   bounds;
3. every factor-zero source-arm stratum has one certified outcome from section
   5;
4. the ten route inverses compose to the identity on their certified domains;
5. the actual `Bd:c/B4D:v/B4D:u` triangle has identical composite maps,
   compatible factor domains and consistent zero-stratum owners.

Only these executable rows may set intended-edge exhaustion true.

## 7. Registered exits

1. **EXIT A -- EDGE EXHAUSTION READY:** every principal and exceptional row
   passes at one or more radii.  Report the largest passing *edge-exhaustion
   candidate* and set readiness only for the fifteen-arm source-to-ambient
   evaluator.
2. **EXIT H -- EDGE EXHAUSTION HARD STOP:** a predicate implication,
   factor-zero owner or domain/reflection row is not derivable.  Name the first
   missing row and retain no embedded radius.
3. **EXIT C -- EXACT EDGE/STRATUM FAILURE:** a registered equation, map,
   inverse, predicate identity or ownership statement is false.
4. **EXIT P -- PROVENANCE/SCOPE FAILURE:** preregistration, dependency hashes
   or read-only scope fails.

No exit promotes an embedded tubular radius, mesh, K3 metric, HYM connection,
collar flow, APS matrix, kernel, charged profile or overlap integral.

Everything above this line was frozen before the certificate was created or
run.

## 8. Audited evaluation record (2026-08-15)

The read-only certificate was run repeatedly with the project scientific
packages.  Its final report is

```text
13/13 checks passed
EXIT A -- EDGE EXHAUSTION READY
LARGEST_EDGE_EXHAUSTION_CANDIDATE=1/65536
LARGEST_CERTIFIED_EMBEDDED_RADIUS=none
COMMON_ID=sc619-3d3f7375aaeb99e99df7
PAYLOAD_SHA256=3d3f7375aaeb99e99df7a089dd1799c79d5f669c257653acb9dfdebbf741ce38
SERIALIZED_BYTES=1248452
```

The canonical invocation is

```text
numerics\venv\Scripts\python.exe -B scripts\619_principal_exceptional_edge_exhaustion.py
```

The Microsoft Store base interpreter recorded by that venv was inaccessible
inside the managed runner.  The audit therefore used an available CPython
runtime with the project's `numerics\venv\Lib\site-packages`; no package was
installed or changed.  Multiple ordinary/JSON runs produced the same common
ID, payload hash and byte count.

### 8.1 What was proved

At every one of the eight frozen radii the evaluator independently
reconstructed both directions of all ten routes from the registered sibling
and attachment steps.  It recovered the exact dense map, proved the two
compositions equal the identity, pulled the source and target equations and
all predicates both ways, and retained all thirteen inherited disjoint arm
pairs.  Equation compatibility is not obtained by defining a quotient: after
clearing the reconstructed route denominators, exact polynomial division by
the source equation has zero remainder in both directions.  Every cleared
denominator factor is a registered route factor with a positive principal
bound.

For each radius the ten remaining possible-overlap pairs produce twenty-two
directional factor rows.  Their sharp registered lower bounds are:

| Mechanism | Certified lower bound |
|---|---:|
| central `ad`/`au` reciprocal | `1/5` |
| `Bd:c -> B4D:v`, and reverse | `1/5` |
| `Bd:c -> B4D:u`: `Bd_c` | `3/25` |
| `Bd:c -> B4D:u`: `Bd_c-1` | `3/5` |
| `B4D:u -> Bd:c`: `au`, `au+1` | `1/5` each |
| `Bu:c -> B4D:v` and `Bv:c -> B4D:u`, both directions | `1/5` |
| each final c/e sibling at radius `1/65536` | `2048/4611` |
| each outer reciprocal, both directions | `2/3` |

These numbers are consequences of the reconstructed identities, not accepted
labels.  In particular the first frozen row recovers `x2=1/Bu_e` and pulls
`|x2|<=3/2` to obtain `|Bu_e|>=2/3`.  The `Bd` triangle recovers
`ad+1=Bd_c`, `au=1/(Bd_c-1)` and
`au+1=Bd_c/(Bd_c-1)`.  Each final sibling recovers `er=1/cr` (and its
inverse), then derives `1/(B^2+R_final)` from the two target predicates.

At every radius the certificate also evaluates thirty-four forward/inverse
factor-zero source-arm rows.  Nine are excluded pointwise by an actual source
predicate with positive rational margin.  Twenty-five receive a symbolic
whole-stratum owner proof; an origin witness is recorded only as a nonemptiness
check and is not used as ownership evidence.  The owner proof reduces the
entire restricted equation to one of the frozen normal forms

```text
c=0:   q^2-sigma*p=0, so p=sigma*q^2
p_c=0: q^2=0, so q=0 over C
p_e=0: q^2=0, so q=0 over C (Bu/Bv)
Bd er=0: q^2-e-e^20=0, retained identically
e=0:   q^2-p=0, so p=q^2
x2=0:  y^2-t-t^8=0, retained identically
w=0:   baw^2-rw=0, retained identically
```

It then proves every owner predicate on that full set, with an exact or
strict rational margin, recovers Gate 609's plumbing swap from the frozen
evaluator and obtains zero base/fibre parameter residuals where the canonical
owner changes arm.  Finally, every disjunct of the opposite chart is excluded
either by a full-arm predicate contradiction or by the direction's positive
principal factor bound.  Thus a Boolean owner label and a single-point test
cannot pass the gate.  This exhausts `ad=0,-1`, `au=0,-1`, the three c/e pivot
axes, and both outer reciprocal crossing axes in both directions.

Finally, the actual `Bd:c/B4D:v/B4D:u` triangle has zero composite-map and
factor-domain residuals.  Its exceptional labels agree as

```text
Bd_c=0  <-> ad=-1 <-> au=-1 : E_Bd
Bd_c=1  <-> ad=0            : E_Bu
au=0                         : E_Bv
```

### 8.2 Consequence and retained boundary

Gate 618's intended-edge obstruction is closed.  The largest frozen radius,
`1/65536`, is now an **edge-exhaustion candidate** and the next fifteen-arm
source-to-ambient evaluator is ready to be attempted.

This is deliberately not an embedded tubular radius.  Gate 609 still supplies
no serialized pointwise source representative, implicit surface branch and
active inverse for every one of its fifteen arms.  Until that next evaluator
proves compact source coverage, nonedge separation and transition reflection,
the embedded radius, metric, HYM, mesh, collar, APS, kernel, charged profiles
and overlap integrals all remain unpromoted.
