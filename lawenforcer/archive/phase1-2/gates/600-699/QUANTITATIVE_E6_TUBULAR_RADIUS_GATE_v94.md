# Gate 612: quantitative embedded \(E_6\) tubular radius (v94)

**Planned certificate:** `scripts/612_quantitative_e6_tubular_radius.py`

**Registration frozen on 2026-08-15 before the certificate existed.**  This
gate may modify only this note and the planned certificate above.  It consumes
Gates 607--609 and 611 without mutation and creates no numerical artifact or
shared-ledger entry.

## 1. Question and claim boundary

Gate 611 matched all five embedded crossings and all six normal-bundle
cocycles, but stopped before any positive radius because it had no normalized
nonlinear tubular map on compact footprints.  This gate asks whether that
hard stop can be closed by one finite atlas construction and rigorous
outward-rounded bounds.

The target object is a smooth diffeomorphism

\[
 \Psi_r:P_r^{\rm mod}\longrightarrow U_r\subset X,
\]

where \(P_r^{\rm mod}\) is the radius-\(r\) member of the Gate-609 abstract
plumbing family after the fibre frames below are fixed, and \(X\) is the
resolved Gate-607 K3.  The numerical value of \(r\) is meaningful only in
those frozen frames.  A successful smaller \(r\) does not silently promote
Gate 609's benchmark value \(R=2^{-6}\).

This gate does **not** construct a global K3 metric, a Kahler or Ricci-flat
metric, an HYM connection, a Wilson-complement mesh, an embedded collar flow,
a Dirac or APS matrix, a kernel, a charged profile, or an overlap integral.

## 2. Frozen inputs and provenance

The certificate must consume, read only,

- Gate 607's manifest, hashes, resolved atlas and transition certificate;
- `scripts/sc491_k3_atlas_helpers.py`;
- `TERMINAL_K3_ATLAS_EVALUATOR_GATE_v94.md` and its Gate-608 script;
- `PLUMBING_COLLAR_BENCHMARK_GATE_v94.md` and its Gate-609 script; and
- `EMBEDDED_E6_TUBULAR_MATCH_GATE_v94.md` and its Gate-611 script.

Every Gate-607 source and payload hash must verify.  Gate 608 must retain its
`18/18` Exit A and registered atlas digests, Gate 609 its `39/39` abstract
Exit A, and Gate 611 its `32/32` Exit H with the registered common IDs.  A
syntax-tree mutation guard and before/after inventories enforce read-only
consumption.  Python bytecode emission is disabled.

## 3. Ten-chart tube atlas and fixed frames

Only the following terminal pieces are needed:

```text
B4D:v, B4D:u, B4A:w, B2:t,
Bd:e-chart, Bd:c-chart,
Bu:e-chart, Bu:c-chart,
Bv:e-chart, Bv:c-chart.
```

Their surface-coordinate/pivot pairs are respectively

```text
(ad,bd ; v),       (au,bu ; u),
(w,baw ; rw),      (x2,y2t ; t),
(G_e,G_eq ; G_er), (G_c,G_cq ; G_cr),  G=Bd,Bu,Bv.
```

The source fibre coordinate is the displayed raw transverse coordinate on
the zero section.  On a two-chart \(\mathcal O(-2)\) core the frozen norm is

\[
 \|w\|=(1+|z|^2)|w|,
\]

which is invariant under \(z'=\sigma/z,\ w'=\sigma z^2w\).  At crossings it
is joined to Gate 609's flattened model; the rigorous coordinate envelope is
\(|w|\le2r\).  No post-result rescaling of a passing radius is allowed.

Freeze the compact footprint constants

\[
 B=\frac54,\qquad C=\frac13,\qquad \delta=\frac14.
\]

The two affine caps of every core use \(|z|\le B\), with intended reciprocal
overlap \(B^{-1}\le|z|\le B\).  Crossing arms use base modulus at most \(C\).
The `B4D:v/u` bulk footprints omit the closed \(\delta\)-discs around their
registered centres, so on them

\[
 |a|\ge\delta,\qquad |a+1|\ge\delta.
\]

The crossing arms and bulk overlap on the annulus
\(\delta\le|a-a_*|\le C\).  Retained-domain exclusions from Gate 608 remain
in force.  The certificate must materialize a finite footprint nerve, prove
that it covers all six cores, and distinguish intended chart overlap from
nonadjacent-core separation.

## 4. The only nonlinear correction

The central and two outer long-curve transitions are already exactly linear
in full surface coordinates:

\[
 a_u=a_d^{-1},\quad b_u=b_d/a_d,
\]

\[
 w=e^{-1},\quad b_{aw}=e^2q,
 \qquad
 x_2=e^{-1},\quad y_{2t}=e^2q.
\]

Only the three final-A1 `e`--`c` transitions require correction.  Write their
exact `e`-chart equations as

\[
 F_G(e,q,p)=0,
\]

where \(p=G_{er}\), and put

\[
 \sigma_{Bd}=-1,\qquad \sigma_{Bu}=\sigma_{Bv}=+1,
 \qquad a_G=\frac{p}{\sigma_Gq^2}.
\]

Let the Gate-609 flat step be \(S\), and freeze

\[
 \lambda(q)=
 S\!\left(\frac{|q|^2-(1/2)^2}{(2/3)^2-(1/2)^2}\right).
\]

Thus \(\lambda=0\) for \(|q|\le1/2\) and \(\lambda=1\) for
\(|q|\ge2/3\).  On the transition annulus set

\[
 A_G=1+\lambda(a_G-1),
 \qquad
 \Xi_G(e,q)=(W,Z)=\left(\frac e{A_G},qA_G\right),
\]

and set \(\Xi_G=(e,q)\) identically on the inner region.  No quotient by
\(q^2\) is evaluated where the step is zero.  For `Bu` and `Bv` the exact
regularization \(p=q^2k\) must also be checked at the outer crossing.

Where \(\lambda=1\), Gate 607's exact sibling formulas

\[
 c=ep,\qquad Q=q/p

\]

become identically

\[
 Q=\frac{\sigma_G}{Z},\qquad c=\sigma_G Z^2W.
\]

Where \(\lambda=0\), the map is the identity; consequently the `Bu/Bv`
outer crossings and the already-linear `C2/C3` arm transitions are unchanged.
The desired source-to-K3 map is the implicit-graph lift of
\(\Xi_G^{-1}\) on these three pieces and the ordinary implicit-graph lift on
the other seven pieces.

## 5. Frozen radius ladder

Test, in descending order, exactly

\[
 \mathcal R=\{2^{-6},2^{-8},2^{-10},2^{-12},2^{-14},2^{-16},2^{-18},2^{-20}\}.
\]

Every candidate uses the same frame normalization and footprints.  The
reported radius is the largest member of this preregistered ladder for which
**all** proof obligations below pass.  A failed larger candidate remains in
the report with its first failed inequality.  Passing a smaller value is not
evidence for a larger one.

## 6. Rigorous proof obligations

Floating-point sampling is forbidden as a proof mechanism.  Bounds must use
exact rational endpoints and outward rounding.  Transcendental cutoff input
is limited to the exact facts

\[
 0\le S\le1,\qquad 0\le S'\le2,
\]

with the scaled derivative bound derived rationally from the frozen annulus.

For every candidate radius the certificate must prove:

1. **Implicit branches.**  On every arm/cap/bulk footprint, a scalar complex
   interval-Newton or Rouche--Krawczyk enclosure contains exactly one pivot
   root, and the pivot derivative has a positive lower bound.
2. **Denominators.**  Every reciprocal base, bulk attachment, sibling map,
   \(q^2\) quotient on the active annulus and \(A_G\) has a certified positive
   modulus lower bound.
3. **Local conjugacy.**  The exact linearization identity above holds
   symbolically; the real Jacobian of the homotopy
   \(A_{G,s}=1+s\lambda(a_G-1)\), \(0\le s\le1\), excludes zero on every
   correction footprint; and an outward-rounded interval inverse is unique.
4. **Atlas compatibility.**  Every intended edge in the finite footprint
   nerve commutes exactly with the Gate-608 transition.  Nonedge core
   footprints and the three retained disjoint-centre exclusions have positive
   certified separation.
5. **Global injectivity.**  The compact source has an open buffer on which
   the assembled map is a proper local diffeomorphism.  A registered core
   anchor has one preimage.  The resulting proper-covering degree is one, so
   the assembled map is one-to-one.  A generic sample or an appeal to
   compactness without the quantitative local and footprint certificates is
   not accepted.

All interval inequalities, lower bounds and rejected candidates must be
serialized canonically.  Two complete runs must give the same SHA-256 payload
identifier.

## 7. Registered exits

1. **EXIT A -- POSITIVE EMBEDDED RADIUS:** at least one member of
   \(\mathcal R\) passes every exact and rigorous obligation.  Report the
   largest passing member and whether it is Gate 609's \(2^{-6}\).
2. **EXIT H -- QUANTITATIVE HARD STOP:** the exact conjugacy formulas and
   footprint atlas are valid, but no ladder member receives a complete pivot,
   denominator, inverse, separation and injectivity certificate.  Name the
   first missing bound.
3. **EXIT C -- CONSTRUCTION FAILURE:** an exact transition, regularization,
   footprint-cover or cocycle identity fails.
4. **EXIT P -- PROVENANCE/SCOPE FAILURE:** a dependency, prior result,
   preregistration or read-only check fails.

Every exit keeps global-metric, HYM, mesh, collar-flow, APS, kernel, profile
and overlap readiness false.

Everything above this line was frozen before the certificate was created or
run.

## 8. Evaluation record (post-freeze)

The certificate was run with scientific Python 3.11.  It returned

```text
40/40 checks passed
EXIT H -- QUANTITATIVE HARD STOP
LARGEST_LOCAL_RADIUS_CANDIDATE=1/4096
LARGEST_CERTIFIED_EMBEDDED_RADIUS=none
FIRST_MISSING_BOUND=actual footprint nerve contains an omitted Bd:c/B4D:v/B4D:u 2-simplex
COMMON_ID=sc612-85996490a880cec4c276
PAYLOAD_SHA256=85996490a880cec4c2761d02341c7b1793628f91e814d2319cb0fc723025a498
SERIALIZED_BYTES=219138
```

The local construction made real progress.  All fifteen exact rational
Rouche--Krawczyk pivot ledgers pass at and below the first locally accepted
ladder member \(r=2^{-12}=1/4096\).  The three nonlinear changes \(\Xi_G\)
exactly conjugate the final `e/c` sibling maps, the `Bu/Bv` corrections extend
through \(q=0\), and the fixed-product annulus bound certifies each local
\(\Xi_G\) as one-to-one.  The \(2r\) coordinate envelope also remains inside
the \(9r/4\) proof buffer at this local candidate.

That value is **not** an embedded K3 radius.  An independent adversarial
audit found the exact zero-section point

\[
 Bd_c=\frac{3i}{10},\qquad Bd_{cq}=Bd_{cr}=0,
\]

which lies simultaneously in the frozen `Bd:c-chart`, `B4D:v` and `B4D:u`
footprints.  Hence the intended tree omits a `B4D:u`--`Bd:c-chart` edge and
the resulting triple-overlap 2-simplex.  The neighbouring seam has no open
buffer because

\[
 \frac{\delta}{1-\delta}=\frac13=C.
\]

The audit also showed that the current \(B=5/4\) pivot ledger does not contain
the full inverse image of the model cap under \(\Xi^{-1}\); counting the ten
nonedges of the zero-section incidence graph is not a positive-radius
separation proof; and neither the anchor preimage count nor proper-covering
degree had an executable derivation.  The central five-chart fibre-frame
comparison is likewise not quantitatively bounded.  The certificate records
all of these as hard stops and leaves every global tubular-radius and
downstream readiness flag false.

A repair gate should use distinct compact and proof footprints--for example
\(B_{\rm model}=5/4<B_{\rm proof}=4/3\) and
\(C_{\rm model}=1/3<C_{\rm proof}\)--materialize the actual nerve including
the triple simplex, certify every pairwise positive-radius
nonedge/exclusion relation, prove inverse-image containment, and replace the
anchor/degree assertion with an executable global embedding argument.
