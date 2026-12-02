# Gate 620: fifteen-arm source-to-ambient tubular evaluator (v94)

**Planned certificate:** `scripts/620_fifteen_arm_source_to_ambient.py`

**Registration frozen on 2026-08-16 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Gates
607--619, their scripts, notes and artifacts are read-only inputs.  No artifact
directory, shared ledger, manuscript source or downstream numerical object may
be changed.

## 1. Question and inherited boundary

Gate 619 closed Gate 618's intended-edge obstruction: at every frozen radius it
reconstructs both directions of all ten routes from registered sibling and
attachment steps, retains the thirteen disjoint arm pairs, gives all
twenty-two directional factor rows sharp principal lower bounds, and decides
all thirty-four factor-zero source-arm strata by exclusion or whole-stratum
ownership.  It reports `EXIT A` with `1/65536` promoted to an
*edge-exhaustion candidate*, and explicitly withholds an embedded radius
because Gate 609 remains an abstract plumbing quotient: no consumed artifact
serializes, for each of its fifteen arms, a pointwise source representative,
its implicit surface branch, the active `Xi` inverse, and every target
predicate pullback.

This gate constructs exactly that object and asks whether it closes the four
obligations Gate 618 §10.3 named as jointly sufficient:

1. the fifteen-arm routing table;
2. compact source coverage;
3. exceptional nonedge completion;
4. transition reflection.

If and only if all four pass may a positive **embedded tubular radius** be
reported.  No exit constructs a K3 Yau metric, HYM connection, Wilson
complement, conforming mesh, product collar, APS matrix, kernel, cokernel,
charged profile or overlap integral.

## 2. Frozen dependencies, scope and arithmetic

Consume, without mutation, Gate 607's manifest, hashes, resolved atlas and
transition-cocycle artifacts, `scripts/sc491_k3_atlas_helpers.py`, and the
notes and scripts of Gates 608, 609, 611, 612, 614, 616, 617, 618 and 619.
The following prior results must be retained verbatim in their notes:

```text
608  18/18 checks passed, EXIT A
609  39/39 PASS, EXIT A -- ABSTRACT BENCHMARK, sc609-f4b3ba672574799d07ba
611  32/32 checks passed, EXIT H, sc611-f044f9a7c3fc46f99bc0
612  40/40 checks passed, EXIT H, sc612-85996490a880cec4c276
614  28/28 checks passed, EXIT H, sc614-79c46fe2d187f4f30e66
616  26/26 checks passed, EXIT H, sc616-73081716cdb30650e41d
617  22/22 checks passed, EXIT H, sc617-988b90eb4f0d1e3e8e2e
618  19/19 checks passed, EXIT H, sc618-08e36c014464112a174e
619  13/13 checks passed, EXIT A, sc619-3d3f7375aaeb99e99df7,
     LARGEST_EDGE_EXHAUSTION_CANDIDATE=1/65536
```

The evaluator is read only, disables bytecode, passes a syntax-tree mutation
guard, and verifies a before/after inventory of every consumed input.  All
decisions use exact SymPy identities and exact rational complex-polydisc
majorants and minorants.  Sampling, floating-point classification, covering
degrees, anchor counts and bare appeals to compactness are forbidden.

Radii are taken from the Gate-616/617/619 ladder

\[
 \{2^{-16},2^{-18},2^{-20},2^{-22},2^{-24},2^{-26},2^{-28},2^{-30}\},
\]

with the compact-model and open-proof constants

\[
\begin{array}{c|cccc}
 &B&C&\delta&N(r)\\ \hline
\text{model}&5/4&1/3&1/4&5r\\
\text{proof}&3/2&2/5&1/5&6r,
\end{array}
\qquad
 R_{\rm final}=16N,\quad R_{\rm cross}=2N^2,\quad R_{\rm bulk}=32N^2.
\]

Gate 614's proof envelope `n=6r` (its `rho=8r/3` reparameterization of Gate
612's `n=9rho/4`) is the only implicit-branch envelope permitted.

## 3. Obligation 1 -- the fifteen-arm routing table

Materialize one executable row per Gate-616 arm.  The fifteen rows and their
sources are frozen as

| # | curve | source piece | ambient chart | arm | base | fibre |
|---|---|---|---|---|---|---|
| 1 | C1 | central cap `v` | `B4D:v` | `central_bulk_v` | `ad` | `bd` |
| 2 | C1 | central cap `u` | `B4D:u` | `central_bulk_u` | `au` | `bu` |
| 3 | C1 | crossing with C4 | `Bd:c-chart` | `C1_Bd_crossing_arm` | `Bd_c` | `Bd_cq` |
| 4 | C1 | crossing with C5 | `Bu:c-chart` | `C1_Bu_crossing_arm` | `Bu_c` | `Bu_cq` |
| 5 | C1 | crossing with C6 | `Bv:c-chart` | `C1_Bv_crossing_arm` | `Bv_c` | `Bv_cq` |
| 6 | C2 | reciprocal cap | `B4A:w` | `C2_reciprocal_cap` | `w` | `baw` |
| 7 | C2 | outer cap | `Bv:e-chart` | `C2_outer_e_cap` | `Bv_e` | `Bv_eq` |
| 8 | C3 | reciprocal cap | `B2:t` | `C3_reciprocal_cap` | `x2` | `y2t` |
| 9 | C3 | outer cap | `Bu:e-chart` | `C3_outer_e_cap` | `Bu_e` | `Bu_eq` |
| 10 | C4 | final `e` cap | `Bd:e-chart` | `C4_final_e_cap` | `Bd_eq` | `Bd_e` |
| 11 | C4 | final `c` cap | `Bd:c-chart` | `C4_final_c_cap` | `Bd_cq` | `Bd_c` |
| 12 | C5 | final `e` cap | `Bu:e-chart` | `C5_final_e_cap` | `Bu_eq` | `Bu_e` |
| 13 | C5 | final `c` cap | `Bu:c-chart` | `C5_final_c_cap` | `Bu_cq` | `Bu_c` |
| 14 | C6 | final `e` cap | `Bv:e-chart` | `C6_final_e_cap` | `Bv_eq` | `Bv_e` |
| 15 | C6 | final `c` cap | `Bv:c-chart` | `C6_final_c_cap` | `Bv_cq` | `Bv_c` |

Each row must serialize:

1. the abstract base and fibre symbols and the selected ambient chart;
2. the exact chart equation and the parameterization
   `(base, fibre, pivot) = (Z, W, centre(Z)+D)`;
3. the certified unique implicit pivot branch `D=D(Z,W)` --- an exact
   Rouché ledger on the frozen enclosure, with a strictly positive boundary
   margin and a strictly positive derivative lower bound, so that the
   holomorphic implicit function theorem applies and the arm image is a
   **graph** rather than an independent disc;
4. the active `Xi_G^{-1}` status, which must be `active` exactly on rows 10,
   12 and 14 and `inactive` elsewhere;
5. every pulled proof predicate with its exact rational margin.

A row whose pivot is retained as a free disc parameter, or whose branch
uniqueness is asserted without a Rouché margin, does not pass.  The table must
carry exactly fifteen rows, exactly two rows per curve for `C2,C3,C4,C5,C6`,
and exactly five rows for `C1`.

## 4. Obligation 2 -- compact source coverage

### 4.1 Base coverage

Prove by exact rational case analysis that each core's registered arms cover
its whole base `P^1` at the **model** level:

- `C1`: for every `ad` in `P^1`, one of `|ad|<=C`, `|ad+1|<=C`, `|au|<=C`,
  `(delta<=|ad|, delta<=|ad+1|, |ad|<=B)` or
  `(delta<=|au|, delta<=|au+1|, |au|<=B)` holds, where `au=1/ad`.  The two
  boundary implications
  `|ad|>B and |ad+1|>C  ==>  |au+1|>=delta` and `|ad|>3 ==> |au|<=C`
  must be derived, not asserted.
- `C2,C3,C4,C5,C6`: the two caps are reciprocal in the base, `1/B<B`, so
  `|q|<=B` or `|1/q|<=B` always holds.

### 4.2 Fibre coverage and the frame lemma

Every registered normal frame change must be proved **fibre-multiplicative**:
of the form `(base,fibre) -> (f(base), g(base)*fibre)` with `g` nonvanishing
on the certified overlap.  The five registered changes are

\[
 b_u=b_d/a_d,\quad
 b_d=(a_d+1)q_d,\quad b_d=a_dq_u,\quad b_u=a_uq_v,\quad
 w_c=\sigma q_e^2w_e,\quad
 (x_2,y_{2t})=(e^{-1},e^2q),\quad
 (w,b_{aw})=(e^{-1},e^2q).
\]

Consequently, over each base point the arm fibres are **concentric** discs, so
their union is a disc: the union of the fifteen arms is a disc bundle with a
continuous positive radius function, fibrewise radially diffeomorphic to the
standard Gate-609 bundle.  The Hermitian `O(-2)` norm `(1+|z|^2)|w|` must be
shown frame-independent under the final-conic cocycle, so the Gate-612 raw
envelope `2r` is a legitimate global fibre bound; then `2r<N_model=5r`.

### 4.3 Crossing coverage

Gate 609's rounded plumbing sublevel obeys
`2^{-1/8}min(x,y)<=r_cup<=min(x,y)`, hence
`P_R` is contained in the closed cross `min(x,y)<=2^{1/8}R`.  Using the
frozen rational bound `(9/8)^8>2`, prove
`2^{1/8}*2r <= (9/8)*2r < N_model` and that both crossing arms of each of the
five plumbing edges lie in the same ambient chart with the two axes exchanged,
so the cross is covered by that chart's two arms.

### 4.4 Strict model-in-proof buffers

Every model bound must be strictly interior to the corresponding proof bound
after every reciprocal, attachment and `Xi` inverse, with the Gate-616 scalar
buffers all strictly positive and the Gate-614 `Xi` base/normal boundary
margins strictly positive at the tested radius.

## 5. Obligation 3 -- exceptional nonedge completion

Gate 617 flagged that a rational-disc separator can be void where the dense
transition denominator vanishes.  This gate must remove that caveat by the
**pole-safe form**: for every one of the 35 chart pairs outside the registered
overlap complex, and for every ordered arm pair, produce a separator whose
certified inequality is polynomial after clearing denominators, i.e. either

1. `min|P| > b * max|Q|` for a target upper test with bound `b`, where the
   pulled coordinate is `P/Q`; or
2. `max|P| < b * min|Q|` with `min|Q|>0` for a target lower test with bound
   `b`.

In case 1 a common point with `Q=0` would force `P!=0`, so the pulled
expression has a pole where the target coordinate is regular --- impossible;
in case 2 the denominator is uniformly nonzero.  Either way the exclusion is
valid on the whole footprint including every exceptional stratum, and no
separate stratification is required.  The certificate must additionally verify
that no separator denominator is divisible by the source surface equation, so
that `Q` is not identically zero on the surface.

The `Bu:e-chart`/`Bv:e-chart` final-arm pair is decided by Gate 617's exact
surface reduction

\[
 (R-Q^2)+\frac{1+e^3r+e^{28}r^7}{e^4r^3}=0,
\]

which must be re-derived here modulo the exact chart equation and shown to be
in pole-safe form 1 with the two frozen inequalities

\[
 1-N_p^3U_r-N_p^{28}U_r^7>0,
 \qquad
 1-N_p^3U_r-N_p^{28}U_r^7>16N_p\cdot N_p^4U_r^3 .
\]

## 6. Obligation 4 -- transition reflection and the embedding theorem

For each of the ten registered intended edges, compose the two arm
parameterizations with the exact Gate-608 transition (post-composed with
`Xi_G^{-1}` on the three active rows) and prove that the result is **exactly**
the registered source relation of §4.2 --- a base map together with a
fibre-multiplicative frame factor.  For each of the five plumbing crossings,
prove that the two arms of the containing chart differ exactly by the axis
exchange, so Gate 609's complex swap is the source relation.

Then the reflection implication must be assembled explicitly:

1. within one arm the map is injective because two of the three ambient
   coordinates are the parameters;
2. two arms in the same chart with equal ambient coordinates are related by the
   registered same-chart source relation;
3. two arms in different charts with a common image force the chart pair into
   the registered overlap complex, by §5;
4. on an intended edge, Gate 619's principal bounds and factor-zero ownership
   place the common point in the certified route domain, where the exact route
   identity is the registered source relation.

Hence `Phi` is injective on the compact source; it is an immersion by the
Gate-612 Jacobian margins; a continuous injective immersion from a compact
manifold with boundary into the Hausdorff resolved K3 is an embedding.  No
covering degree, preimage count or anchor may appear anywhere in this chain.

## 7. Registered exits

1. **EXIT A -- EMBEDDED TUBULAR RADIUS:** all four obligations pass at one or
   more ladder radii.  Report the largest as
   `LARGEST_CERTIFIED_EMBEDDED_RADIUS`.  This certifies one embedded disc-bundle
   neighbourhood of the six-curve `E6` configuration in the fixed resolved K3,
   in the registered raw normal coordinates.  It certifies no metric,
   connection, operator, spectrum, mode or integral.
2. **EXIT H -- SOURCE-TO-AMBIENT HARD STOP:** the routing table is materialized
   but the first unresolved coverage, pole-safety, source-relation or
   reflection row prevents the claim.  Name that row and retain no embedded
   radius.
3. **EXIT C -- EXACT ROUTING/RELATION FAILURE:** a registered equation, branch,
   frame factor, source relation or separator identity is false.
4. **EXIT P -- PROVENANCE/SCOPE FAILURE:** preregistration, dependency hashes,
   retained prior exits or read-only scope fails.

Under every exit the readiness of the Wilson-complement mesh, K3 Yau metric,
HYM connection, collar flow, APS operator, kernel, cokernel, charged profile
and overlap integral remains **false**; each requires its own separately
registered gate.

Everything above this line was frozen before the certificate was created or
run.

## 8. Audited evaluation record (2026-08-16)

The read-only certificate was run repeatedly with the project scientific
packages.  Its final report is

```text
19/19 checks passed
EXIT A -- EMBEDDED TUBULAR RADIUS
LARGEST_CERTIFIED_EMBEDDED_RADIUS=1/65536
FIRST_MISSING_ROW=none
COMMON_ID=sc620-1d6e0f3dfa2817853fd0
PAYLOAD_SHA256=1d6e0f3dfa2817853fd02d477c5139f217ca90f06d562120884082f5fbd829db
SERIALIZED_BYTES=115611
```

The canonical invocation is

```text
numerics\venv\Scripts\python.exe -B scripts\620_fifteen_arm_source_to_ambient.py
```

As in Gate 619, the Microsoft Store base interpreter recorded by that venv was
inaccessible inside the managed runner, so the audit used an available CPython
runtime with the project's `numerics\venv\Lib\site-packages`; no package was
installed or changed.  Two complete `--json` runs were byte-identical.

### 8.1 Disclosed correction, made against this gate's own first run

The first complete evaluator returned `15/15` and the same exit.  Auditing it
against §6 of this registration showed that its reflection step 4 was **weaker
than the frozen obligation**: it verified only that the ten intended-edge
*relations* are exact, and never verified that every *arm pair* lying on an
intended edge is either one of those registered relations or empty.  That is
the overlap-groupoid generation obligation, and without it a common image could
in principle be produced by an identification outside the registered set.  Two
further weaknesses were corrected in the same pass: the base-cover case
analysis quoted the three central base maps as prose rather than deriving them
from the Gate-607 attachment records, and the denominator non-degeneracy test
used a gcd degree in one variable instead of an exact divisibility test.  The
strengthened evaluator is the one reported above; it is strictly harder to
pass, and it is what the `19/19` refers to.

### 8.2 What was proved

**Obligation 1.**  All fifteen routing rows are materialized, two per curve for
`C2`--`C6` and five for `C1`, with `Xi` active exactly on the three final `e`
rows.  Each row is a **graph**: its two parameters are literally two of the
three ambient chart coordinates, and the third is the unique root supplied by
an exact Rouché ledger on the Gate-614 proof envelope `n=6r`, with strictly
positive boundary margin and derivative lower bound.  The pivot is therefore a
holomorphic function of the parameters and not a free disc.

**Obligation 2.**  The `C1` base cover is an exact five-case rational analysis
whose three central base maps are read out of the atlas and verified as
`Bu_c=a_d`, `Bd_c=a_d+1`, `Bv_c=a_u`; the split at `|a_d|=4/3` and the two
derived implications close it, and the crossing arms overlap the bulk arms in
the nonempty annulus `1/4<=|.|<=1/3`.  The five remaining cores are covered by
their reciprocal caps because `1/B<B`.  All nine registered normal frame
changes are proved **exactly fibre-multiplicative**, with the derived factors

```text
C1 central cap        1/Z
C1 crossing frames    1/Z  and  1/(Z+1)
final e/c siblings    sigma Z^2 + D   (the raw pivot; O(-2) after Xi)
outer C2, C3          Z^2
```

so arm fibres over a common base point are concentric discs and the union is a
plumbing of disc bundles with continuous positive radius.  The rounded
Gate-609 cross fits with `(9/8)*2r <= 5r` and, after the worst frame
transport, `(5/4)(9/8)*2r <= 5r`.  All eight model-in-proof buffers, including
both `Xi` boundary margins, are strictly positive.

**Obligation 3.**  All 35 chart nonedges are excluded by 77 separators, every
one of them in **pole-safe cleared form**: `min|P| > b*max|Q|`, or
`max|P| < b*min|Q|` with `min|Q|>0`.  In the first form a common point with
`Q=0` would force `P!=0`, hence a pole where the target coordinate is regular,
which is impossible; in the second the denominator is uniformly nonzero.  Every
separator denominator is additionally proved not divisible by the source
surface equation by exact single-divisor division, so `Q` is not identically
zero on the surface.  Gate 617's flagged exceptional-locus caveat is therefore
removed without any stratification.  The `Bu:e`/`Bv:e` final pair is carried by
the re-derived surface reduction, which is itself in pole-safe form.

**Obligation 4.**  The ten intended edges carry exactly the registered source
relations.  Their 23 arm pairs split as **10 same-curve rows**, each proved to
have a base image independent of the fibre parameter and a fibre image exactly
`g(base)*fibre`, and **13 cross-curve rows**, each excluded by a pole-safe
separator with positive rational margin.  The frame factors' nonvanishing is
the Gate-619 `EXIT A` principal-factor table, whose four distinctive constants
`2048/4611`, `3/25`, `3/5` and `2/3` are verified present.  Hence the overlap
groupoid is generated by the registered relations, and the reflection chain
closes: within one arm the map is injective because the parameters are
coordinates; two arms in one chart differ by the registered axis exchange;
different-chart pairs are forced into the overlap complex; and on an edge the
identification is the registered relation.  Immersion follows from the positive
pivot-derivative and `Xi` Jacobian margins.  A continuous injective immersion
from the compact source into the Hausdorff resolved K3 is an embedding.

### 8.3 Consequence and retained boundary

`r=1/65536` is now a **certified embedded tubular radius**: the fifteen model
footprints at that radius embed the Gate-609 `E6` plumbing into the fixed
Gate-607 resolved K3, in the registered raw normal coordinates with model
constants `B=5/4`, `C=1/3`, `delta=1/4`, `N=5r`.  This is the first positive
radius in the 611--620 arc; Gates 611, 612, 614, 616, 617 and 618 all correctly
withheld it.

The number is a radius **in the registered raw coordinates**, not a Riemannian
injectivity radius: no metric has been constructed, so no metric statement is
implied.  The Gate-609 dimensionless `R=2^{-6}` remains an abstract benchmark
identified with the raw envelope `2r` by the Gate-612 declaration.

Everything downstream stays unpromoted and needs its own registered gate: the
conforming Wilson-complement mesh, the K3 Yau metric, the HYM connection, the
collar flow, the APS operator, its kernel and cokernel, the charged
resolved-core profiles and the overlap integrals.  In particular this gate does
**not** touch the Gate-583 wall --- the charged kernels' resolved-core profiles
between the exceptional-cycle scale and the cap edge --- it only supplies the
embedded neighbourhood those profiles would have to live on.
