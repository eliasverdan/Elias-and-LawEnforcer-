# Gate 616: ambient-footprint tubular embedding (v94)

**Planned certificate:** `scripts/616_ambient_footprint_tubular_embedding.py`

**Registration frozen on 2026-08-15 before the certificate existed.**  This
gate may modify only this note and the planned certificate.  Gates 607--614
and their scripts/artifacts are read-only inputs.  No artifact directory,
shared ledger, paper source or downstream numerical object may be changed.

## 1. Question and inherited hard stop

Gate 614 verified the ten selected rational charts, all 90 ordered transition
expressions, the actual Bd triple simplex, and local model-to-proof inverse
containment at the provisional dyadic radius `1/65536`.  It correctly did not
promote that number because the compact and proof footprints had not been
specified as complete ambient-coordinate predicates.

This gate supplies that missing finite object and asks whether it is enough to
certify a smooth embedding of the compact Gate-609 plumbing into the resolved
Gate-607 K3.  An embedding may be reported only if every local image lies in
the proof atlas, the complete positive-radius overlap complex is certified,
all unintended pair intersections are excluded, and equality in the target
is reflected by source transition equivalence.  An anchor count, declared
nerve, sampling result or bare appeal to compactness is not a substitute.

No exit constructs a K3 metric, HYM connection, Wilson complement, mesh,
product collar, APS matrix, kernel, charged profile or overlap integral.

## 2. Frozen dependencies and arithmetic

Consume and verify Gate 607's manifest/hashes/atlas/transition artifacts,
`scripts/sc491_k3_atlas_helpers.py`, and the Gate-608, 609, 611, 612 and 614
notes and scripts.  Gate 614 must retain its deterministic `28/28` Exit H,
common ID `sc614-79c46fe2d187f4f30e66`, and local candidate `1/65536`.

All decisions use exact SymPy identities and rational outward complex-disc or
complex-rectangle enclosures.  Deterministic interval subdivision is allowed;
floating-point samples may not decide an exit.  The evaluator is read only,
passes a syntax-tree mutation guard, disables bytecode, and verifies a
before/after inventory of every consumed input.

## 3. Frozen constants and chart coordinates

Use the ten Gate-614 charts and the following constants:

\[
\begin{array}{c|cccc}
 &B&C&\delta&N(r)\\ \hline
\text{compact model}&5/4&1/3&1/4&5r\\
\text{open proof box}&3/2&2/5&1/5&6r.
\end{array}
\]

Here `base`, `normal`, `pivot` mean:

| chart | base | normal | pivot |
|---|---|---|---|
| `B4D:v` | `ad` | `bd` | `v` |
| `B4D:u` | `au` | `bu` | `u` |
| `B4A:w` | `w` | `baw` | `rw` |
| `B2:t` | `x2` | `y2t` | `t` |
| `G:e-chart` | `G_eq` on the final arm; `G_e` on an outer arm | the other displayed coordinate | `G_er` |
| `G:c-chart` | `G_cq` on the final arm; `G_c` on the central arm | the other displayed coordinate | `G_cr` |

The final-conic pivot centres are
`Bd: -q^2`, `Bu: +q^2`, `Bv: +q^2`.  Central, outer and cap pivot centres are
zero.

## 4. Complete membership-predicate grammar

For a level `L` equal to `model` or `proof`, write its constants as
`B_L,C_L,delta_L,N_L`.  Every predicate includes the exact chart equation.
The pivot-error radii are

\[
 R_{\rm final,L}=16N_L,
 \qquad R_{\rm cross,L}=2N_L^2,
 \qquad R_{\rm bulk,L}=32N_L^2.
\]

The complete predicates are finite unions of these closed arms; the proof
versions are interpreted as interiors of the displayed expanded bounds when
they are used for containment.

1. `B4D:v`:
   `|ad|<=B_L`, `|bd|<=N_L`, `|v|<=R_bulk,L`,
   `|ad|>=delta_L`, `|ad+1|>=delta_L`.
2. `B4D:u`:
   `|au|<=B_L`, `|bu|<=N_L`, `|u|<=R_bulk,L`,
   `|au|>=delta_L`, `|au+1|>=delta_L`.
3. `B4A:w`:
   `|w|<=B_L`, `|baw|<=N_L`, `|rw|<=R_cross,L`.
4. `B2:t`:
   `|x2|<=B_L`, `|y2t|<=N_L`, `|t|<=R_cross,L`.
5. `Bd:e-chart`: one final arm
   `|Bd_eq|<=B_L`, `|Bd_e|<=N_L`,
   `|Bd_er+Bd_eq^2|<=R_final,L`.
6. `Bu:e-chart` and `Bv:e-chart`: the union of
   a final arm `|G_eq|<=B_L`, `|G_e|<=N_L`,
   `|G_er-G_eq^2|<=R_final,L`, and an outer arm
   `|G_e|<=B_L`, `|G_eq|<=N_L`, `|G_er|<=R_cross,L`.
7. Every `G:c-chart`: the union of a final arm
   `|G_cq|<=B_L`, `|G_c|<=N_L`,
   `|G_cr-sigma_G G_cq^2|<=R_final,L`, and a central arm
   `|G_c|<=C_L`, `|G_cq|<=N_L`, `|G_cr|<=R_cross,L`.

Gate 608's three lifted excluded ideals remain part of the predicates.  Their
middle-coordinate zero sets are exactly `Bu_c=-1`, `Bd_c=+1`, `Bv_c=-1`.

The evaluator must serialize these predicates as an executable data structure
containing the exact coordinate symbols, disjuncts, centres, upper/lower
modulus tests and pivot-error polynomials.  A prose restatement or scalar
constant table alone does not count.

## 5. Compact cover and actual overlap complex

The predicates must first prove that the model closure lies strictly inside
the corresponding proof union after every reciprocal, attachment and Xi
inverse.  They must cover both affine caps of all six cores and both arms of
each of the five plumbing crossings.

The registered one-skeleton is

```text
B4D:v -- B4D:u
B4D:v -- Bd:c-chart
B4D:u -- Bd:c-chart
B4D:v -- Bu:c-chart
B4D:u -- Bv:c-chart
Bd:c-chart -- Bd:e-chart
Bu:c-chart -- Bu:e-chart
Bv:c-chart -- Bv:e-chart
Bu:e-chart -- B2:t
Bv:e-chart -- B4A:w
```

and it contains the 2-simplex

```text
{B4D:v, B4D:u, Bd:c-chart}.
```

The exact witness `Bd_c=3i/10`, `Bd_cq=Bd_cr=0` must be evaluated by the
new predicate engine, not by a detached hard-coded inequality.  Every edge
must have a nonempty certified overlap and exact bidirectional transition
compatibility.  Every chart pair outside this complex must have an explicit
interval-infeasibility row.

## 6. Separation, inverse and reflection obligations

For each tested radius:

1. rerun the 15 implicit-branch and three nonlinear correction ledgers on the
   proof predicates, including the common `16N` final-conic enclosure;
2. prove Xi inverse containment by boundary exclusion in both base and normal
   directions;
3. evaluate all three lifted exclusions and all ten nonedges of the published
   E6 incidence graph with positive rational margins;
4. pull every proof predicate through the exact Gate-608 transition table and
   certify the complete chart-pair overlap classification by rational interval
   infeasibility, subdividing deterministically if necessary;
5. verify the Bd triangle and every overlap cocycle exactly, and prove that the
   restricted transition relations generate the full overlap groupoid.

If these hold, equality of two local target images forces membership in a
certified overlap and the exact inverse transition identifies the two source
representatives.  The induced map of the compact Gate-609 quotient is then
one-to-one.  A continuous injective map from that compact source to the
Hausdorff resolved K3 is an embedding.  This is the only registered global
argument; no covering-degree or hard-coded preimage count is permitted.

Test the descending ladder

\[
 \{2^{-16},2^{-18},2^{-20},2^{-22},2^{-24},2^{-26},2^{-28},2^{-30}\}.
\]

Gate 614 already rejects `2^-12` and `2^-14` locally, so they remain rejected
inputs rather than being silently retested under a different normalization.

## 7. Registered exits

1. **EXIT A -- AMBIENT-FOOTPRINT TUBULAR EMBEDDING:** at least one ladder
   radius passes every predicate, cover, inverse, separation, overlap-groupoid
   and transition-reflection obligation.  Report the largest passing radius.
2. **EXIT H -- AMBIENT-FOOTPRINT HARD STOP:** the predicate object is
   materialized, but the first unresolved interval set, overlap, exclusion or
   reflection implication prevents an embedded-radius claim.
3. **EXIT C -- EXACT PREDICATE/ATLAS FAILURE:** an exact equation, transition,
   predicate identity, required overlap or cocycle is false.
4. **EXIT P -- PROVENANCE/SCOPE FAILURE:** preregistration, dependency hashes
   or read-only scope fails.

Every exit leaves metric, HYM, mesh, collar-flow, APS, kernel, profile and
overlap-integral readiness false unless a later separately registered gate
constructs them.

Everything above this line was frozen before the certificate was created or
run.

## Evaluation record (2026-08-15)

The preregistered evaluator was created and run read only with

```text
numerics\venv\Scripts\python.exe -B scripts\616_ambient_footprint_tubular_embedding.py
```

Two complete `--json` runs were byte-identical.  The final result is:

```text
26/26 checks passed
EXIT H -- AMBIENT-FOOTPRINT HARD STOP
LARGEST_LOCAL_RADIUS_CANDIDATE=1/65536
LARGEST_CERTIFIED_EMBEDDED_RADIUS=none
FIRST_MISSING_BOUND=equation-aware interval separation for Bu:e-chart:C5_final_e_cap versus Bv:e-chart:C6_final_e_cap
COMMON_ID=sc616-73081716cdb30650e41d
PAYLOAD_SHA256=73081716cdb30650e41dd942b1d04c474b29e92aa63431b6533578f5bef775ef
SERIALIZED_BYTES=359585
```

The principal Gate-614 omission is now repaired as a finite executable object.
The certificate materializes 15 ambient arm predicates across all ten compact
and proof footprints.  Each arm contains its exact chart equation, coordinate
parameterization, rational parameter bounds, upper-modulus tests,
lower-modulus exclusions and pivot-error polynomial.  The compact-to-proof
cover buffers are strict in the fixed frames.  All ten actual overlap edges
have witnesses evaluated by this predicate engine, and the
`Bd:c/B4D:v/B4D:u` witness lies in all three predicates and satisfies the exact
triangle cocycle.  The three lifted exclusions retain positive margins.

The exact rational-disc pullback classifier certifies 34 of the 35 chart pairs
outside the registered overlap complex.  For example, it proves
`B4D:v`--`B4A:w` disjoint because the exact transition contains

\[
 w_{B4A}=\frac1{a_dv},
\]

whose modulus is larger than the `B4A:w` base bound throughout the proof
overbox.  Forward and reverse pullbacks similarly close the other 33 pairs.

The sole unresolved pair is the final `C5` arm in `Bu:e-chart` versus the final
`C6` arm in `Bv:e-chart`.  In the forward direction the exact transition is

\[
 e_v=e_u^2r_u,\qquad
 q_v=\frac{q_u}{e_u^2r_u^2},\qquad
 r_v=\frac1{e_u^3r_u^2}.
\]

The footprint parameterization writes
`r_u=q_u^2+d`, with `d` in the certified pivot-error disc.  Treating `q_u` and
`d` as independent discs is a rigorous over-approximation, but it includes
spurious combinations near their simultaneous zero.  Consequently neither
the forward nor reverse rational-disc enclosure produces a positive violation
of every target-arm predicate.  The exact surface equation couples `d`,
`q_u` and `e_u`; an equation-aware interval Newton/Krawczyk contraction is
needed to remove those spurious combinations.

Because that one target-image intersection is not excluded, the ten published
E6 nonedge theorem, restricted overlap groupoid and transition-reflection
implication are all withheld.  The local `1/65536` value is not an embedded
radius.  No covering-degree or anchor surrogate is used, and metric, HYM,
mesh, collar-flow, APS, kernel, profile and overlap readiness remain false.
