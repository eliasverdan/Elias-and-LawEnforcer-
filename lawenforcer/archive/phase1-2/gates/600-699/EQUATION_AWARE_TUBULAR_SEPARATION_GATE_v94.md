# Gate 617: equation-aware tubular separation (v94)

**Planned certificate:** `scripts/617_equation_aware_tubular_separation.py`

**Registration frozen on 2026-08-15 before the certificate existed.**  This
gate may modify only this note and the planned certificate.  Gates 607--616,
their scripts and their artifacts are read-only inputs.

## 1. Question and exact remaining pair

Gate 616 materialized 15 executable ambient arms across all ten compact and
proof footprints.  It certified all ten intended overlap edges, the actual Bd
triple simplex, the three lifted exclusions and 34 of the 35 chart nonedges.
The sole unresolved pair was

```text
Bu:e-chart / C5_final_e_cap
Bv:e-chart / C6_final_e_cap.
```

The independent pivot-error disc used by Gate 616 is deliberately an
over-approximation.  Near simultaneous zero it forgets the exact relation
between `Bu_e`, `Bu_eq` and `Bu_er`.  This gate may close the pair only by
using the strict-transform surface equation itself; sampling, post-result
shrinking, or another independent-disc relaxation is forbidden.

If the pair closes, the evaluator must rerun the complete 35-chart-nonedge
classification and the overlap-groupoid/transition-reflection proof.  A
positive embedded radius is reported only if every Gate-616 obligation then
passes at that same radius.

No exit constructs a global K3 metric, HYM connection, Wilson-complement
mesh, product collar, APS matrix, kernel, charged profile or overlap integral.

## 2. Frozen dependencies and scope

Consume and hash-verify Gate 607's manifest, hashes, resolved atlas and
transition artifact; `scripts/sc491_k3_atlas_helpers.py`; and Gates 608, 609,
611, 612, 614 and 616 with their scripts.  Gate 616 must retain its
deterministic `26/26` Exit H, common ID
`sc616-73081716cdb30650e41d`, its `34/35` separation result and local candidate
`1/65536`.

The evaluator is read only, disables Python bytecode, passes a syntax-tree
mutation guard and checks before/after inventories.  All exit decisions use
exact SymPy identities and rational outward modulus bounds.

## 3. Registered exact elimination

Write the `Bu:e-chart` coordinates as

\[
 e=\mathrm{Bu\_e},\qquad q=\mathrm{Bu\_eq},\qquad r=\mathrm{Bu\_er}.
\]

Its exact Gate-607 strict-transform equation is

\[
 -e^{28}r^8-e^3r^2-er^2+q^2-r=0,
\]

so on the surface

\[
 q^2=r+er^2+e^3r^2+e^{28}r^8.
\]

The exact Gate-608 transition to `Bv:e-chart` is

\[
 E=e^2r,qquad
 Q=\frac{q}{e^2r^2},qquad
 R=\frac1{e^3r^2}.
\]

The `C6_final_e_cap` target pivot error therefore satisfies, wherever this
rational transition is defined,

\[
\begin{aligned}
 R-Q^2
 &=\frac{er^2-q^2}{e^4r^4}\\
 &=-\frac{1+e^3r+e^{28}r^7}{e^4r^3}.
\end{aligned}
\]

The certificate must verify both equalities symbolically, including reduction
of their difference by the exact surface equation.  It may cancel `r` only on
the transition domain `er != 0`; points with a zero transition denominator do
not lie in a chart overlap.

## 4. Frozen rational separation bound

Use Gate 616's proof constants

\[
 B_p=\frac32,\qquad N_p=6\rho,qquad R_p=16N_p.
\]

On the `C5_final_e_cap`,

\[
 |e|\le N_p,\qquad |q|\le B_p,qquad |r-q^2|\le R_p,
\]

hence

\[
 |r|\le U_r:=B_p^2+R_p.
\]

Use the exact outward bounds

\[
 L_{\rm num}=1-N_p^3U_r-N_p^{28}U_r^7,
 \qquad
 U_{\rm den}=N_p^4U_r^3.
\]

For every tested radius require

\[
 L_{\rm num}>0,qquad U_{\rm den}>0,qquad
 \frac{L_{\rm num}}{U_{\rm den}}>R_p.
\]

The last inequality proves that the image violates the target
`|R-Q^2|<=R_p` predicate, so the two final arms are disjoint.  This is an
equation-aware target-predicate violation, not a metric-distance estimate.

## 5. Complete rerun and global theorem

Test the same descending ladder as Gate 616:

\[
 \{2^{-16},2^{-18},2^{-20},2^{-22},2^{-24},2^{-26},2^{-28},2^{-30}\}.
\]

For each radius the evaluator must:

1. rerun Gate 616's 15 implicit-branch/three-Xi ledger and model/proof
   containment;
2. rebuild all 15 executable arm predicates;
3. rerun every one of the 35 chart-nonedge pullbacks, accepting the registered
   equation-aware certificate only for the sole `Bu:e`/`Bv:e` final-arm pair;
4. verify that no other arm pair is unresolved;
5. re-evaluate all ten overlap witnesses, the Bd triple, all three exclusions
   and all ten published E6 nonedges;
6. verify bidirectional inverse identities on every actual edge and the Bd
   triangle cocycle;
7. certify that the resulting complete overlap relations form the restricted
   transition groupoid and reflect equality of target images back to source
   equivalence.

If all seven items pass, the induced map from the compact Gate-609 quotient to
the Hausdorff resolved K3 is continuous and one-to-one, hence an embedding.
This compact-to-Hausdorff theorem is used only after executable injectivity is
established.  No anchor or covering-degree argument is permitted.

## 6. Registered exits

1. **EXIT A -- EQUATION-AWARE TUBULAR EMBEDDING:** the complete rerun passes
   at one or more ladder radii.  Report the largest passing radius.
2. **EXIT H -- EQUATION-AWARE HARD STOP:** the exact elimination is valid but
   its rational bound or another Gate-616 obligation remains unresolved.  Name
   the first failed inequality or arm pair.
3. **EXIT C -- EXACT ELIMINATION/ATLAS FAILURE:** the surface reduction,
   transition, predicate, required overlap or cocycle identity is false.
4. **EXIT P -- PROVENANCE/SCOPE FAILURE:** preregistration, input hashes or
   read-only scope fails.

Even Exit A promotes only the explicit tubular embedding and its radius.
Metric, HYM, mesh, collar-flow, APS, kernel, profile and overlap-integral
readiness remain false.

Everything above this line was frozen before the certificate was created or
run.

## Evaluation record (2026-08-15)

The preregistered evaluator was created and run read only with

```text
numerics\venv\Scripts\python.exe -B scripts\617_equation_aware_tubular_separation.py
```

The final audited result is:

```text
22/22 checks passed
EXIT H -- EQUATION-AWARE HARD STOP
LARGEST_LOCAL_SEPARATION_CANDIDATE=1/65536
LARGEST_CERTIFIED_EMBEDDED_RADIUS=none
FIRST_MISSING_BOUND=explicit exceptional-locus stratification plus exhaustive intended-edge footprint/domain and compact-source pullback coverage
COMMON_ID=sc617-988b90eb4f0d1e3e8e2e
PAYLOAD_SHA256=988b90eb4f0d1e3e8e2e929d44e2f7679b3d4c095581f4bba140baa2fa70772f
SERIALIZED_BYTES=370700
```

The exact surface reduction passes.  On the `Bu:e` strict transform, the
certificate verifies

\[
 (R-Q^2)+\frac{1+e^3r+e^{28}r^7}{e^4r^3}=0
\]

modulo the exact chart equation on the rational-transition domain.  At every
registered ladder radius the outward rational bounds satisfy

\[
 1-N_p^3U_r-N_p^{28}U_r^7>0,
 \qquad
 \frac{1-N_p^3U_r-N_p^{28}U_r^7}{N_p^4U_r^3}>16N_p.
\]

Thus, on the rational-transition stratum `e*r != 0`, the image of the
`C5_final_e_cap` violates the `C6_final_e_cap` target pivot-error predicate.
This closes Gate 616's independent-disc obstruction without sampling or
treating the pivot error as an independent variable.

The evaluator reruns the finite rational-disc classifier at every ladder
radius.  Its dense rational strata close, including the nonadjacent arm pairs
inside legitimate multi-arm chart edges.  All ten overlap witnesses, the
actual Bd triple, the three lifted exclusions, actual-edge rational inverse
identities and the Bd triangle cocycle also pass.

Those facts do **not** yet prove a global embedding.  Gate 608's dense maps are
constructed as target rational inverse after source blowdown through the
common root coordinates.  They are generic birational maps and can be
undefined on exceptional loci that are contained in the footprints.  The
equation-aware formula above legitimately treats `e*r=0` as outside that
particular rational-transition stratum, but the certificate does not yet prove
that the denominator-zero subsets cannot represent common points through
other resolved sibling or attachment charts.

Likewise, one witness on each intended edge proves only that the edge overlap
is nonempty.  It does not prove that the full pairwise footprint intersection
lies inside the intended rational transition domain, is exhausted by the
registered source overlap relation, or that the six scalar cover inequalities
give pointwise pullback containment of the compact source.  Hence the
restricted overlap groupoid and equality-reflection implication remain
uncertified.

The exact Bu/Bv separation lemma is retained, and `1/65536` is the largest
local/separation candidate.  It is **not** a certified embedded radius.  A
successor must explicitly stratify all denominator-zero exceptional pieces,
classify them using the actual sibling/attachment maps, and prove exhaustive
intended-edge intersection and compact-source pullback coverage.  Metric, HYM,
mesh, collar-flow, APS, kernel, profile and overlap readiness remain false.
