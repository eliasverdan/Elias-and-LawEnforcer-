# Gate 615: Rees global-descent completion (v94)

**Planned script:** `scripts/615_rees_global_descent_completion.py`

**Registration frozen on 2026-08-15 before the evaluator script existed.**
This gate may create or modify only this note and its planned script.  It reads
all earlier gate data without mutation and creates no data directory,
manuscript edit, metric array, connection, mesh, operator, mode, profile, or
overlap integral.

## 1. Question and audit boundary

Gate 613 produced useful local Rees identities and surface samples, but its
audited result correctly left five global hypotheses unverified.  Gate 615 asks
whether the current exact data suffice to close those hypotheses and the first
nested kernel cancellation, rather than treating graph connectivity or a
nonzero rational expression as global descent.

The five global obligations are, in frozen order:

1. the base closed-immersion certificate;
2. all sequential-centre identifications;
3. principal-open coverage of the iterated Rees construction;
4. holomorphic nowhere-zero overlap units on every declared overlap; and
5. generator-path composition matching all 756 dense transitions.

The local kernel obligation is evaluated before those five.  Any missing exact
input hard-stops at its first use.  No positive auxiliary metric is claimed
unless the kernel obligation and all five global obligations pass.

## 2. Frozen dependencies and read-only scope

The evaluator consumes, read-only:

- `k3_realization_data/sc607_partial_e6_wilson/manifest.json`;
- `k3_realization_data/sc607_partial_e6_wilson/hashes.json`;
- `k3_realization_data/sc607_partial_e6_wilson/resolved_k3_atlas.json`;
- `k3_realization_data/sc607_partial_e6_wilson/transition_cocycle_certificate.json`;
- `TERMINAL_K3_ATLAS_EVALUATOR_GATE_v94.md` and
  `scripts/608_terminal_k3_atlas_evaluator.py`;
- `BENCHMARK_KAHLER_CONNECTION_EVALUATOR_GATE_v94.md` and
  `scripts/610_benchmark_kahler_connection_evaluator.py`; and
- `ITERATED_REES_FS_KAHLER_GATE_v94.md` and
  `scripts/613_iterated_rees_fs_kahler.py`.

All Gate-607 hashes and the common ID must verify.  Gate 608 must retain Exit A,
Gate 610 its final Exit C, and Gate 613 its audited theorem-candidate Exit B.
Python bytecode is disabled.  A syntax-tree write guard and before/after
Gate-607 inventory enforce the read-only boundary.

Fix the blow-up order

```text
B1, B2, B3, B4A, B4D, Bu, Bd, Bv.
```

## 3. Frozen K2/K3 nested kernel-jet obligation

On the central `Us:Z` frame use the registered feature vector

\[
s_0(t,x,y)=(1,t,\ldots,t^7,x,xt,xt^2,xt^3,y,yt)
\]

and its exact Hermitian polynomial kernel

\[
K_0(z,\bar w)=s_0(z)\cdot\overline{s_0(w)}.
\]

Treat barred coordinates as independent symbols.  Use only the registered
centres and substitutions:

```text
p1 = (t,x,y)=(0,0,0)
B1:t  : (t,x1,y1) -> (t,t*x1,t*y1)
p2 = (t,x1,y1)=(0,0,0)
B2:x1 : (v,x1,y2) -> (t,x1,y1)=(v*x1,x1,x1*y2)
p3 = (v,x1,y2)=(0,0,0)
B3:x1 : (w,x1,y3a) -> (v,x1,y2)=(w*x1,x1,x1*y3a)
```

At stages `j=1,2`, form exactly

\[
P_j(z,\bar w)=K_{j-1}(z,\bar w)^2-
 \frac{K_{j-1}(z,\bar p_j)^2K_{j-1}(p_j,\bar w)^2}
      {K_{j-1}(p_j,\bar p_j)^2},
\qquad
K_j=\frac{P_j}{e_z\bar e_w}.
\]

Cancellation must be by exact polynomial division or coefficient extraction;
substituting zero into an uncancelled quotient, floating limits, clipping, and
finite differences are forbidden.  The evaluator must derive, not hard-code:

- the cancelled cross-kernel `K2(z,p3)` and `K2(p3,p3)`;
- the full first mixed matrix
  \(M^{(2)}_{a\bar b}=\partial_a\partial_{\bar b}K_2(p_3,\bar p_3)\)
  in ordered coordinates `(v,x1,y2)`;
- exact stage-3 divisibility after the `B3:x1` substitution; and
- the exceptional restriction and first mixed tangent jet of `K3` on `x1=0`.

Two algebraically independent routes must agree: direct cancelled polynomial
division and coefficient extraction in the exceptional pair.  A digest of the
expanded coefficient table is required.

## 4. Obligation G1: base closed embedding

The four registered local feature lists must be shown to be restrictions of a
single morphism from one explicitly presented projective source.  The
certificate must include:

1. homogeneous source coordinates, grading, defining ideal, and irrelevant
   ideal (or an equivalent exact `Proj` presentation);
2. basepoint-free coverage by the four registered feature frames;
3. exact projective gluing on every base-chart overlap;
4. local coordinate recovery and full tangent rank on every admitted chart;
   and
5. a properness/closed-image argument tied to that explicit source
   presentation.

Affine coordinate recovery alone is not a closed-immersion proof.  If the
current files do not contain enough data to reconstruct the homogeneous source
and its cover without choosing new geometry, the gate exits B and names the
first absent source datum.

## 5. Obligation G2: sequential centres

For each stage in the frozen order, certify that the registered
`centre_in_parent` is one point of the current strict transform, that all of
its defining generators vanish there, and that the three registered children
are the corresponding Rees charts.  Verify the parent equation, substitution,
exceptional factor, strict-transform equation, and projective centre value.

Later disjoint centres must be pulled through all earlier stages in the frozen
order.  `B4A/B4D` and `Bu/Bd/Bv` may not be treated as simultaneous merely
because their final charts are disjoint.  Every sequential lift or
isomorphism-away-from-centre identification must be explicit.

## 6. Obligation G3: principal-open coverage

At each stage record the pulled-back centre ideal, the three Rees homogeneous
generators, every direct child chart, and every complement lift.  Prove by
exact ideal/radical or Groebner calculation that these principal opens cover
the stage and that the terminal refinements cover after all Gate-608 retained
and lifted exclusions.  Merely declaring a new predicate or observing that a
graph is connected does not prove coverage.

## 7. Obligation G4: holomorphic nowhere-zero units

For each global, parent/child, and sibling generator overlap, compute the base
frame factor and every recursive exceptional factor.  On the declared overlap
prove that each denominator is invertible and that the final frame ratio is a
holomorphic nowhere-zero unit.  The proof must use the registered overlap
denominators/exclusions and exact localization or saturation.  A numerator and
denominator that are merely nonzero polynomials do not pass.

Verify reverse-unit products and all generator triple cocycles exactly.

## 8. Obligation G5: all 756 path compositions

Choose a deterministic shortest generator path for every ordered pair of the
28 distinct terminal charts, breaking ties lexicographically.  Compose the
three rational coordinate maps and frame factors along that path.  After
localization by the declared overlap predicates and reduction by the source
hypersurface equation, the result must equal the corresponding Gate-608 dense
transition and direct frame ratio for all 756 ordered pairs.

Record path lengths, exact residuals, localization predicates, and a canonical
digest.  Graph connectivity and table cardinality alone do not pass.

## 9. Registered exits

1. **EXIT A:** the K2/K3 cancellation and all five global obligations pass.
   Only then may the evaluator certify that the registered iterated
   `|2H-E|` morphism supplies a descended positive auxiliary Fubini--Study
   metric.  This remains an auxiliary integral projective metric, not the Yau
   metric and not physically selected.
2. **EXIT B:** an exact datum required by the next frozen obligation is absent
   or cannot be reconstructed without adding new geometry.  Name the first
   missing object, stage, and chart when applicable.
3. **EXIT C:** all required data are present but an exact kernel, centre,
   coverage, unit, cocycle, or path-composition identity fails.  Print the
   first counterexample.
4. **EXIT P:** dependency, hash, preregistration, or read-only scope fails.

Every exit hard-stops before HYM, plumbing, mesh, APS assembly, spectra, modes,
charged profiles, or overlap integrals.

## 10. Evaluation result

Executed on 2026-08-15.  The final bounded evaluator returns process code `0`
with **EXIT A, 29/29 checks passed**.

### Nested kernel result

The alleged Gate-613 blocker is not missing.  Exact polynomial division and
independent exceptional-coefficient extraction agree through stages 1, 2, and
3.  In ordered `B2:x1` coordinates `(v,x1,y2)`, the evaluator derives

\[
 K_2(z,\bar p_3)=K_2(p_3,\bar p_3)=8,
 \qquad
 \left(\partial_a\partial_{\bar b}K_2\right)_{p_3}
   =\operatorname{diag}(12,4,8).
\]

On the `B3:x1` exceptional chart it obtains

\[
 K_3|_{E_{B3}}=64+192w\bar w+128y_{3a}\bar y_{3a},
\]

with exceptional tangent mixed jet `diag(192,128)`.  No value is inserted by
hand and no floating limit or finite difference is used.

### Five global obligations

1. **G1 passes.**  The registered monomial blocks reconstruct the standard
   rational-normal scroll `S(7,3,1)`.  Its Cox bidegrees, irrelevant ideal,
   bihomogeneous K3 equation, six Rabinowitsch frame-cover saturations, and the
   four exact local projective inverses are checked.
2. **G2 passes.**  All eight centres lie on the current strict transforms; all
   24 child factorizations have the three complementary Rees pivots.  Every
   earlier/later stage relation is recorded.  Exceptional directions are
   derived in the same ordered centre-ideal `Proj` basis, so disjoint directions
   are compared in one common homogeneous coordinate space rather than across
   unrelated affine sibling frames.
3. **G3 passes.**  The ten terminal charts with exclusions contain twelve
   three-generator ideals.  They are matched to direct centre ideals or to an
   explicitly registered sibling transport whose denominators are proved
   nonzero on the exceptional stratum.  Distributive principal refinement
   materializes exactly 60 pieces.
4. **G4 passes.**  On every refined branch pair, all 108 generator frame ratios
   are proved holomorphic and nowhere zero from existing predicates, using
   exact factor matching with Rabinowitsch fallback.  Reverse products and all
   216 directed generator triangles pass.
5. **G5 passes.**  Lexicographic shortest paths cover all 756 ordered chart
   pairs.  All 2,268 coordinate residuals vanish.  The evaluator explicitly
   serializes the ordered frame-factor product for every path: its 2,394 pulled
   factors have 2,394 exact endpoint-link cancellations, and all 756 reduced
   products have zero residual against the independently substituted direct
   frame ratio.  Every pulled path-denominator atom is proved invertible on every
   corresponding direct refined overlap.  The maximum path length is 6 and the
   path-domain pass count is 756.

The deterministic evidence digests are:

```text
nested K2/K3 kernel jet     285d89ecfa101bb6c65dddc15723cfa6165e4e2dfbca6641a9528ab5b84e34d6
base closed embedding      ef491c61667f4b78c0b283611bde5de9e7bf9141926f92d7a8afbde980c816a2
sequential centres         5012bb5cc19ddba741f6dd4712f2e09bf2778c8bfcacbfe31fc7bbf0b0bd7a58
principal cover            218222ebe1b8eed7449270538daa99768fd2ebd1486c0af6a68ea6ac478d920e
localized overlap units    82d435404e6180da15d62da1d3a214ad9c75a6176bdbb0f06756706387c1acf6
756 path compositions      3910597b12e775c2799650f03d596c8a0f0eb073ac39d2c7a102e621f1e93f4a
```

Consequently the standard closed-immersion theorem now applies to the
registered iterated `|2H-E|` morphism: it defines a descended positive
auxiliary Fubini--Study Kähler metric on the resolved K3 cover.  This is an
exact auxiliary projective metric result.  Gate 615 does **not** compute a
pointwise eight-stage metric array, identify the Ricci-flat/Yau metric, select
the metric dynamically, or produce an HYM connection, plumbing metric, mesh,
APS operator, spectrum, mode, charged profile, or overlap integral.
