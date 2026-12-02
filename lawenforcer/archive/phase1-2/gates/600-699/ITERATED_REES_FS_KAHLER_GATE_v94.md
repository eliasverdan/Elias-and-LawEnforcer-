# Gate 613: iterated Rees--Fubini--Study Kähler metric (v94)

**Planned script:** `scripts/613_iterated_rees_fs_kahler.py`

**Registration frozen on 2026-08-15 before the evaluator script existed.**
This gate may modify only this note and its planned script.  It creates no data
directory, changes no Gate-607 artifact, and makes no ledger, manuscript,
mesh, operator, or phenomenology edit.  Its runtime product is a deterministic
console certificate.

## 1. Question and strict scope

Gate 608 completed the exact 28-piece rational atlas.  Gate 610 then showed
that its cutoff candidate did not yet descend on that cover, sampled arbitrary
ambient points rather than the K3, and retained a genuine on-surface negative
witness after repair of the sampler.

Can the same resolved surface instead be equipped with one explicit global
auxiliary Kähler metric by iterating projective Rees embeddings, with exact
line-frame descent and a pointwise evaluator that samples the hypersurface and
restricts to its complex tangent plane?

An Exit A supplies an auxiliary integral projective metric only.  It is not the
Ricci-flat/Yau metric in the Gate-607 class \(L\), is not hyperkähler data, is
not selected by an action, and does not supply an HYM connection, plumbing
metric, mesh, APS operator, kernel, charged profile, or overlap integral.

## 2. Frozen dependencies and order

The evaluator consumes, read-only:

- `k3_realization_data/sc607_partial_e6_wilson/manifest.json`;
- `k3_realization_data/sc607_partial_e6_wilson/hashes.json`;
- `k3_realization_data/sc607_partial_e6_wilson/resolved_k3_atlas.json`;
- `k3_realization_data/sc607_partial_e6_wilson/transition_cocycle_certificate.json`;
- `TERMINAL_K3_ATLAS_EVALUATOR_GATE_v94.md` and
  `scripts/608_terminal_k3_atlas_evaluator.py`;
- `BENCHMARK_KAHLER_CONNECTION_EVALUATOR_GATE_v94.md` and
  `scripts/610_benchmark_kahler_connection_evaluator.py`.

All Gate-607 hashes and its common ID must verify.  Gate 608 must contain
`18/18 checks passed` and `EXIT A`; Gate 610 must contain its final `EXIT C`
and must not claim a valid positive metric.  Python bytecode is disabled.  A
syntax-tree mutation guard and a before/after Gate-607 inventory enforce the
read-only boundary.

Fix the sequential blow-up order

```text
B1, B2, B3, B4A, B4D, Bu, Bd, Bv.
```

Blow-ups at disjoint centres commute as varieties.  The displayed order fixes
only one reproducible auxiliary polarization and Hermitian normalization; it
has no physical status.

## 3. Conditional projective recursion

The intended theorem-level construction starts by assuming that the registered
four local feature lists are the restrictions of a single closed scroll
embedding \(\Phi_0:X_0\hookrightarrow\mathbb P^{13}\).  Inductively, assuming
that each registered atlas centre is the required sequential pullback of a
point \(p_j\) and that \(\beta_j:X_j\to X_{j-1}\) is its blow-up, put

\[
 H_j=2\beta_j^*H_{j-1}-E_j.
\]

If \(v_j=\Phi_{j-1}(p_j)\), define \(\Phi_j\) using the complete orthonormal
space of quadratic monomials in the coordinates of \(\Phi_{j-1}\) whose
evaluation at \(v_j\) vanishes, pulled to the blow-up and divided once by the
local exceptional frame.  Equivalently, this is the restriction of the
standard \(|2H-E|\) embedding of
\(\operatorname{Bl}_{v_j}\mathbb P^{N_{j-1}}\).

Under those hypotheses, the Rees algebra gives a closed immersion

\[
 \operatorname{Bl}_{p_j}X_{j-1}
 \hookrightarrow
 \operatorname{Bl}_{v_j}\mathbb P^{N_{j-1}}.
\]

Since \(2H-E\) is very ample on the ambient point blow-up, this theorem-level
argument would make every \(\Phi_j\) a closed immersion and would give the
final smooth surface the globally defined metric

\[
 \omega_{\rm aux}=i\,\partial\bar\partial
       \log\|\Phi_8\|^2=\Phi_8^*\omega_{\rm FS},
\]

which would be positive everywhere by closed immersion, including on
exceptional curves and their crossings.

Gate 613 does **not** executably certify the hypotheses needed to apply that
argument to the registered surface.  In particular, it leaves unverified:

1. the base closed-immersion hypothesis for the four local feature lists;
2. the sequential-centre identification through all eight blow-ups;
3. principal-open coverage after every Rees refinement;
4. the nowhere-zero overlap-unit property on the full declared overlaps; and
5. generator-path composition for all 756 transitions.

Thus \(\Phi_8^*\omega_{\rm FS}\) is a theorem-level candidate auxiliary metric,
not a global positive metric certified by this script.

## 4. Implicit kernel recursion

The feature dimensions grow too rapidly to materialize.  Use the reproducing
kernel

\[
 K_j(x,\bar y)=\langle\Phi_j(x),\Phi_j(y)\rangle.
\]

For a centre \(p_j\), first form

\[
 P_j(x,\bar y)=K_{j-1}(x,\bar y)^2-
 \frac{K_{j-1}(x,\bar p_j)^2K_{j-1}(p_j,\bar y)^2}
      {K_{j-1}(p_j,\bar p_j)^2}.
\]

On child frames \(e_x,e_y\), set

\[
 K_j(x,\bar y)=\frac{P_j(x,\bar y)}{e_x\bar e_y}.
\]

The numerator must be exactly divisible by each exceptional frame after the
registered Rees substitution.  At \(e=0\), values and the first mixed jet are
obtained by exact coefficient extraction (or exact l'Hopital cancellation),
never by assigning zero, clipping an eigenvalue, or replacing the point by an
off-surface point.  Away from \(E\), evaluation may use normalized/logarithmic
kernels to avoid overflow.

The local metric is calculated analytically as

\[
 g_{a\bar b}=\frac{K K_{a\bar b}-K_aK_{\bar b}}{K^2}.
\]

Finite differences are not admitted as the primary metric evaluator.

## 5. Rees frames, domains, and descent

Gate 610's compact-support balls and their absent shrunk-domain predicates are
retired: this construction has no cutoff annulus.  It instead materializes a
finite principal-open Rees refinement.  On every stage and terminal piece the
evaluator must record:

1. the three pulled-back maximal-ideal generators of the centre;
2. either the exceptional generator on a descendant chart or one generator
   declared nonzero on an isomorphic-away-from-centre lift;
3. the corresponding local frame of \(\mathcal O(-E_j)\); and
4. every Gate-608 retained exclusion and every denominator/nonzero predicate.

The three principal opens cover because their generators have no common zero
away from the blown-up centre; the direct child charts cover the centre's
preimage.  Disjoint-centre lifts must be sequentialized explicitly, including
the `B4A/B4D` and `Bu/Bd/Bv` branches.  A generic dense inverse is not a
substitute at an exceptional overlap.

If an old feature frame changes by the nonzero holomorphic unit \(g\), and
exceptional frames obey \(e_A=h e_B\), then the new feature frame changes by

\[
 g_{\rm new}=g^2/h.
\]

The evaluator must prove the base projective factors, every parent/child Rees
factor, every sibling factor, inverse factors, and triple cocycles exactly.
It may then prove descent on all 756 Gate-608 transitions by composition from
this generator graph, provided it also proves that the graph generates every
declared transition.  Otherwise it must certify all 756 frame transitions
directly.  On every admitted overlap,

\[
 K_A=|g_{AB}|^2K_B,
 \qquad i\partial\bar\partial\log K_A
       =i\partial\bar\partial\log K_B.
\]

## 6. On-surface and tangent-restricted probes

Use one deterministic nested sequence with refinements 4 and 16.  A resolution
sample must satisfy its exact chart equation.  Prefer a quadratic fibre
coordinate where available; for a high-degree companion chart, acquire a
point in a quadratic-pivot sibling and transport it by the exact sibling map.
At every accepted point require:

- normalized hypersurface residual at most `2e-11`;
- an IFT pivot derivative at least `1e-9` after normalization;
- every retained exclusion and principal-open predicate;
- finite positive kernel and analytic first mixed jet; and
- a certified \(3\times2\) tangent basis \(T\) with
  \(\|dF\,T\|\le2e-10\).

Positivity is tested only on \(T^\dagger gT\).  The frozen numerical thresholds
are:

- Hermitian defect at most `2e-11`;
- normalized minimum tangent eigenvalue strictly positive and at least
  `1e-12` at the sampled points;
- normalized metric descent defect at most `2e-8`;
- refinement nesting and requested counts exact.

At least one exact exceptional point or exact exceptional limiting jet per
blow-up group must be evaluated.  Near-exceptional points alone do not meet
this obligation.

The Gate-610 negative cutoff witness is replayed as a control whenever its
coordinates can be reconstructed from its deterministic sampler.  Failure to
recover an unpublished witness coordinate is reported, but it cannot defeat
the exact positivity theorem; at minimum the evaluator must certify directly
that the old scalar cutoff has a negative radial Hessian while the new Rees
metric has no cutoff block.

## 7. Registered exits

1. **EXIT A:** provenance, all eight Rees stages, local frame/principal-open
   coverage, exact generator completeness, kernel divisibility and exceptional
   jets, exact descent, and both on-surface tangent refinements pass.
2. **EXIT B:** the conditional construction is registered, but the evaluator
   cannot certify a required global hypothesis or complete a required frame,
   sequential disjoint-centre lift, kernel cancellation, exceptional jet, or
   on-surface sample.  The first failed or unevaluated item must be named.
3. **EXIT C:** a Rees, immersion, exact divisibility, frame-unit, cocycle,
   cover-generation, or metric-descent identity fails.
4. **EXIT N:** exact construction/descent passes but a registered numerical
   surface, tangent, positivity, nesting, or gluing threshold fails.
5. **EXIT P:** dependency hash, Gate status, preregistration, or read-only
   scope fails.

Every exit hard-stops before HYM, plumbing, a mesh, APS assembly, modes,
profiles, spectra, or overlap integrals.

## 8. Evaluation result

Executed on 2026-08-15 with the preregistered evaluator.  The stable result is
**EXIT B, 28/29 checks passed**.  The nonzero process exit is intentional.

The local algebraic part succeeds.  The evaluator reconstructs all 28 terminal
pieces and 756 dense coordinate transitions; materializes all eight formal
`|2H-E|` frame recursions; proves the orthonormal symmetric-square kernel
identity, local exceptional divisibility, and an ambient immersion jet of
determinant `2`; and obtains 108 nonzero rational generator frame ratios.  Its
connected generator graph contains all 48 registered sibling maps.

Those results do not prove that the frame ratios are nowhere-zero units on the
whole declared overlaps, that the Rees principal opens cover, or that chosen
generator paths compose to each of the 756 dense transitions.  Nor does this
script verify the base embedding or the sequential centres.  Consequently

\[
 \omega_{\rm aux}=\Phi_8^*\omega_{\rm FS}
\]

is retained only as a theorem-level candidate conditional on the five
unverified hypotheses in Section 3.  It is not an executable certification of
a descended positive metric.  The relevant deterministic evidence digests
are:

```text
base frame                 41bb4af11c6475e69e80b38fc162397cf1ea7e6490525fd2ac8d9c68fc56e163
eight-stage Rees frames    f20d799e5edfa0bea40e5bef1d47a6f885264e9f659fb4dc8c6807b19239aed4
Gate-608 dense table       b8c7c76c0745f2f62c7b23fa92f0b1c3aa6a5f1dc4757db0236f2a75c781c7e1
generator graph            504b4509ecbf01929649b9996cb2a557e1ee813241dd27971d49b728328b6450
generator frame ratios     b930eb5dffaf275ed6f26561b99b59355f75e1a88f6b690af0d042b2c4417813
surface samples             1c240900598e9036d5e0864f57c6155b8bc033fb30dba427be9b14819c179a49
```

The nested on-surface refinements acquire 112 and 448 points across all 28
charts.  Their maximum normalized equation residual is `2.571e-12`, and their
maximum tangent residual is `6.001e-16`.  The withdrawn Gate-610 cutoff remains
the negative control, with minimum radial Hessian `-677.074`; the formal Rees
candidate has no cutoff or fitted epsilon weight.  These samples validate the
hypersurface/tangent sampler only; they do not evaluate candidate metric
positivity.

The registered numerical completion does **not** succeed.  Its first
unevaluated object is:

```text
B2:x1 at the B3 centre: cancelled K_2(x,p_3) cross-kernel jet and its first mixed derivative
```

Consequently this gate reports no pointwise eight-stage metric array, sampled
metric eigenvalue, or numerical metric-gluing defect.  It also makes no HYM,
plumbing, mesh, APS, spectrum, mode, profile, or overlap claim.
