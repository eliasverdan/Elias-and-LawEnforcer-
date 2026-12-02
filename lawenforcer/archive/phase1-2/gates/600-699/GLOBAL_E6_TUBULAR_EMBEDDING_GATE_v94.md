# Gate 614: global \(E_6\) tubular-embedding repair (v94)

**Planned certificate:** `scripts/614_global_e6_tubular_embedding.py`

**Registration frozen on 2026-08-15 before the certificate existed.**  This
gate may modify only this note and the planned certificate.  It consumes
Gates 607--609, 611 and 612 read only and writes no artifact directory or
shared-ledger entry.

## 1. Question and hard boundary

Gate 612 found an exact local nonlinear chart conjugacy and a locally bounded
candidate \(r=2^{-12}\), but correctly refused to call it an embedded radius.
Its compact/proof footprints were identical, its declared tree omitted a real
triple overlap, the inverse image was not contained in its pivot domain, and
the anchor/covering-degree argument was not executable.

This gate asks whether those global defects can be repaired by a finite atlas
quotient certificate.  A positive result must construct a smooth embedding

\[
 \Psi_r:P_r^{\rm mod}\hookrightarrow X
\]

for one preregistered radius in fixed frames.  The proof may not infer global
injectivity from a hard-coded anchor, a declared nerve, numerical samples, or
compactness alone.

No exit supplies a global K3 metric, Kahler/Yau metric, HYM connection,
Wilson-complement mesh, embedded product collar, APS matrix, kernel, charged
profile or overlap integral.

## 2. Frozen dependencies

Consume and verify:

- Gate 607's manifest, hashes, resolved atlas and transition certificate;
- `scripts/sc491_k3_atlas_helpers.py`;
- the Gate-608, Gate-609, Gate-611 and Gate-612 notes and scripts.

Gate 608 must retain its `18/18` Exit A, Gate 609 its `39/39` abstract Exit A,
Gate 611 its `32/32` Exit H, and Gate 612 its deterministic `40/40` Exit H with
common ID `sc612-85996490a880cec4c276`.  Every Gate-607 source/payload hash must
verify.  A syntax-tree mutation guard and before/after inventories enforce
read-only consumption.  Python bytecode is disabled.

## 3. Distinct compact and proof footprints

Retain Gate 612's ten charts, but distinguish the embedded compact model from
the domains on which equations and inverses are proved:

\[
\begin{array}{c|ccc|c}
 &B&C&\delta&\text{raw normal envelope}\\ \hline
\text{model}&5/4&1/3&1/4&5r\\
\text{proof}&3/2&2/5&1/5&6r.
\end{array}
\]

The model closure must lie in the interior of the proof domains after every
reciprocal, attachment and nonlinear coordinate change.  The factor five is
not arbitrary: on the refined central curve

\[
 b_d=a q_u=(a+1)q_d,
 \qquad b_u=a_uq_v,
\]

and every proof overlap denominator is at least \(\delta_{\rm proof}=1/5\).
Together with Gate 609's rounded crossing estimate this gives the common raw
model envelope \(5r\); \(6r\) is the strict proof buffer.  The certificate
must derive these comparisons and may not merely declare them.

Test exactly the descending ladder

\[
 \{2^{-12},2^{-14},2^{-16},2^{-18},2^{-20},2^{-22},2^{-24},2^{-26}\}.
\]

## 4. Actual footprint nerve

The nine Gate-612 intended edges remain.  Add the actual edge

```text
B4D:u -- Bd:c-chart
```

and the 2-simplex

```text
{B4D:v, B4D:u, Bd:c-chart}.
```

The certificate must verify the extra transition from the Gate-608 rational
table and check its triangle cocycle against the two-edge composition exactly.
It must also verify all three central attachments, all three corrected final
sibling maps, both outer transitions and the central reciprocal transition.
The actual nerve is a simplicial complex, not a tree.

For every pair of selected charts, the Gate-608 transition and denominator
ledger must be materialized.  Edge compatibility plus Gate-608 cocycles must
show that the local maps define a morphism of the full transition
pseudogroup; the proof cannot rely only on a hard-coded edge count.

## 5. Nonlinear inverse containment

Use Gate 612's exact correction

\[
 A_G=1+\lambda\left(\frac{p}{\sigma_Gq^2}-1\right),
 \qquad \Xi_G(e,q)=(e/A_G,qA_G),
\]

with the same flat cutoff.  Recompute every scalar pivot and annular
injectivity bound on the **proof** footprint.

For every passing radius require, in exact outward-rounded arithmetic,

\[
 \frac{B_{\rm model}}{\inf|A_G|}<B_{\rm proof},
 \qquad
 5r\,(1+\sup|a_G-1|)<6r,
\]

and a unique interval inverse throughout the resulting proof box.  These are
image-containment conditions in addition to the forward Jacobian test.

## 6. Pairwise separation and exclusions

The ten nonedges of the embedded \(E_6\) incidence graph must receive an
explicit rational separation row.  Use the normalized plumbing points
\(0,1,-1\), reciprocal endpoint charts, and the proof footprint buffers.
Subtract the two proof tube envelopes from the base gap.  No row may be
certified merely because the intersection matrix entry is zero.

The three lifted exclusions have exact middle coordinates

```text
Bu:c  -> -1,
Bd:c  -> +1,
Bv:c  -> -1.
```

Their proof-footprint separation is at least
\(1-C_{\rm proof}=3/5\) on crossing arms and must also dominate the proof
normal envelope on final arms.

## 7. Noncircular global embedding certificate

Do not use Gate 612's anchor/degree argument.  Instead certify an atlas
quotient isomorphism:

1. every local implicit graph and every \(\Xi_G^{-1}\) is uniquely defined and
   one-to-one on the compact model with image in its proof chart;
2. the actual overlap generators and Bd triangle commute exactly;
3. the full selected Gate-608 transition pseudogroup is generated by those
   compatible overlaps, with all denominators bounded on the compact model;
4. the ten pairwise nonedge rows and all lifted exclusions are positively
   separated.

Under these executable conditions, equality of two target chart images is
reflected by the same source transition equivalence.  The induced map of
quotients is therefore one-to-one.  This transition-reflection test, rather
than a covering-degree assertion, is the registered global embedding proof.

If the certificate cannot materialize or prove any one of these four items,
it must name that first object and hard-stop.

## 8. Registered exits

1. **EXIT A -- GLOBAL TUBULAR EMBEDDING:** at least one ladder radius passes
   every local, containment, nerve, separation and transition-reflection
   obligation.  Report the largest passing radius.
2. **EXIT H -- GLOBAL EMBEDDING HARD STOP:** local bounds may pass, but the
   first missing footprint, inverse, separation or quotient-reflection bound
   prevents a positive-radius claim.
3. **EXIT C -- EXACT CONSTRUCTION FAILURE:** an exact equation, transition,
   triangle, frame relation or incidence identity fails.
4. **EXIT P -- PROVENANCE/SCOPE FAILURE:** an input, prior result,
   preregistration or read-only check fails.

Every exit leaves metric, HYM, mesh, collar-flow, APS, kernel, profile and
overlap readiness false.

Everything above this line was frozen before the certificate was created or
run.

## Evaluation record (2026-08-15)

The preregistered evaluator was created and run read only with the repository
scientific-Python environment:

```text
numerics\venv\Scripts\python.exe -B scripts\614_global_e6_tubular_embedding.py
```

Two complete `--json` runs were byte-identical.  The final result is:

```text
28/28 checks passed
EXIT H -- GLOBAL EMBEDDING HARD STOP
LARGEST_LOCAL_RADIUS_CANDIDATE=1/65536
LARGEST_CERTIFIED_EMBEDDED_RADIUS=none
FIRST_MISSING_BOUND=explicit ambient-coordinate membership predicates for all ten compact/proof footprints
COMMON_ID=sc614-79c46fe2d187f4f30e66
PAYLOAD_SHA256=79c46fe2d187f4f30e665289343b9b0e3e630cbd58b8aadea555869b9c084276
SERIALIZED_BYTES=286031
```

The repair succeeded locally and algebraically.  It materialized all 90
ordered transitions among the ten selected charts and their denominator
expressions.  The actual extra `B4D:u -- Bd:c-chart` edge is present, the
`B4D:v/B4D:u/Bd:c-chart` triangle commutes exactly, and the exact
`Bd_c=3i/10` witness lies in that triple overlap.  The model constants are
strictly buffered by the proof constants, including a positive transformed
Du/Bd seam.  Recomputing the wider `B=3/2` final-conic Rouche discs on a common
`16n` enclosure produces a complete 15-branch/three-correction ledger.  The
largest ladder member with local uniqueness, annular injectivity and Xi
inverse-image containment is the provisional local value `1/65536`.

The global conclusion still does not follow.  Gates 607--612 supply rational
chart maps and the scalar constants `B`, `C`, `delta` and a normal envelope,
but they never give, for each of the ten pieces, a complete Boolean list of
ambient-coordinate inequalities defining its compact footprint and its proof
footprint.  Consequently the evaluator can calculate positive rational gaps
between the normalized abstract plumbing centres, but cannot turn those gaps
into certified infeasibility of intersections between the corresponding
target-chart image sets.  For the same reason it cannot determine the domain
of every restricted transition, prove that the displayed simplicial complex
is the complete positive-radius overlap complex, or establish the required
transition-reflection implication on the quotient.

The scalar nonedge rows are therefore serialized only as candidate bounds.
They are not promoted to pairwise target-image separation.  No anchor count or
covering-degree surrogate is used, and the local `1/65536` value is not an
embedded radius.  Metric, HYM, mesh, collar-flow, APS, kernel, charged-profile
and overlap-integral readiness all remain false.
