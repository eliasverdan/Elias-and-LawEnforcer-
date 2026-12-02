# Gate 608: terminal K3 atlas evaluator (v94)

**Planned script:** `scripts/608_terminal_k3_atlas_evaluator.py`

**Registration frozen on 2026-08-15 before the evaluator script existed.**
This gate is a read-only consumer of the Gate-607 certificate.  It may create
no data directory and may modify neither Gate 607 nor any shared ledger.  Its
only runtime output is the console report.  The two files registered for this
gate are this note and the evaluator script.

## 1. Question and scope

Gate 607 fixed a compact Weierstrass K3 and an exact iterated crepant-
resolution presentation.  It deliberately left two atlas bookkeeping jobs
open:

1. lift the exclusions produced by the disjoint final A1 centres into the
   final child charts; and
2. flatten the birational transition generators into a terminal chart table.

Can those jobs be completed deterministically from the hashed Gate-607
artifacts, and can the resulting chart equations, overlaps, and ambient
Jacobian factors be evaluated at two nested sample refinements?

This is an atlas evaluator, not a geometric discretization.  It does **not**
construct or claim a Kahler metric, a Ricci-flat metric, a connection, a
four-dimensional mesh, an APS operator, a kernel, or an overlap integral.

## 2. Frozen inputs and provenance rules

The evaluator must read:

- `k3_realization_data/sc607_partial_e6_wilson/manifest.json`;
- `k3_realization_data/sc607_partial_e6_wilson/hashes.json`;
- `k3_realization_data/sc607_partial_e6_wilson/resolved_k3_atlas.json`;
- `k3_realization_data/sc607_partial_e6_wilson/transition_cocycle_certificate.json`;
- `scripts/sc491_k3_atlas_helpers.py`.

It must verify every Gate-607 source and payload hash before using the atlas,
require one common ID across the consumed artifacts, and reject a Gate-607
status that claims a sampled metric or mesh.  The expected current common ID
is not hard-coded: it is acquired from the verified manifest.

Python bytecode emission is disabled.  The script has no write helper and
must contain no file mutation call.  A before/after read-only inventory check
over the Gate-607 output directory is an additional runtime guard; it is not a
substitute for the absence of write code.

## 3. Terminal chart objects

Use the Gate-607 local equation

\[
F_0(u,x',y')=y'^2-x'^3-u^4x'-u^5-u^{12}.
\]

The compact presentation has four explicit global affine pieces:

1. `Uz:Z` with coordinates \((t,x,y)\) and
   \(y^2-x^3-t^4x-t^7-1=0\);
2. `Us:Z-minus-origin`, the \((u,x',y')\) chart with its central origin
   removed;
3. `Uz:Y`, the \(Y\ne0\) chart with coordinates \((t,\xi,\zeta)\); and
4. `Us:Y`, its \((u,\xi',\zeta')\) counterpart.

On a fixed base patch the projective transition is

\[
x=\xi/\zeta,\qquad y=1/\zeta,
\]

and on the base overlap

\[
u=t^{-1},\quad x'=u^4x,\quad y'=u^6y,
\quad \xi'=u^{-2}\xi,\quad \zeta'=u^{-6}\zeta.
\]

The 24 Gate-607 resolution charts are retained as open terminal pieces: a
piece is its affine strict-transform chart minus every registered later
centre.  For each piece the evaluator must materialize:

- the full path from the central `Us:Z` equation;
- every child-to-parent attachment map along that path;
- its composed map to \((u,x',y')\) and rational inverse on the common dense
  open set;
- its strict-transform equation and recursive central pullback factor; and
- its retained-domain exclusion ideals.

Together with the four global pieces, this gives 28 terminal chart objects.
The phrase "terminal chart" here means a retained open in the final iterated
blow-up cover; it does not mean that every chart is a single maximal affine
open.

## 4. Disjoint-centre exclusions

The only new lifted exclusions occur after the D4 blow-up.  In the
`B4D:v` chart the centres

\[
B_u:(v,a_d,b_d)=(0,0,0),\qquad
B_d:(v,a_d,b_d)=(0,-1,0)
\]

are disjoint.  In the `B4D:u` chart the point
\((u,a_u,b_u)=(0,-1,0)\) is the same global point as \(B_d\), while
\(B_v=(0,0,0)\) is distinct.  Therefore the evaluator must pull back:

- the \(B_d\) ideal into every \(B_u\) child;
- the \(B_u\) ideal into every \(B_d\) child; and
- the duplicate \(B_d\) ideal into every \(B_v\) child.

Empty pullbacks are discarded only after an exact unit-ideal test.  The
expected nonempty pullbacks occur in the three corresponding `c-chart`
pieces.  No numerical distance cut is allowed to replace these algebraic
exclusions.

## 5. Flat transition table

Every chart object has an exact birational forward map to the common
\((u,x',y')\) coordinates and an exact rational inverse on a dense principal
open.  For every ordered pair of distinct terminal pieces \((A,B)\), define

\[
T_{A\to B}=\iota_B\circ m_A,
\]

where \(m_A\) is the forward map and \(\iota_B\) is the rational inverse for
chart \(B\).  The evaluator must materialize all
\(28\cdot27=756\) ordered transition records, including their denominator
factors, and print a deterministic SHA-256 digest of the canonical table.

This table represents dense rational overlaps.  Exceptional-overlap charts
are still governed by the registered sibling maps, which must be recovered by
the same formulas after cancellation.  The evaluator must compare all 48
Gate-607 sibling transition maps with the flattened table exactly.

## 6. Exact certificates

For every chart \(A\), with equation \(F_A\), central factor \(q_A\), and
forward map \(m_A\), require

\[
F_0\circ m_A=q_AF_A.
\]

The composed ambient Jacobian must satisfy

\[
\det Dm_A=\varepsilon_Aq_A,
\qquad \varepsilon_A\in\{+1,-1\}.
\]

Every rational inverse must compose exactly with its forward map on the
common function field.  These are symbolic identities over the rationals;
floating-point sampling cannot promote a failed exact identity.

For each sampled transition require the normalized residuals of

\[
m_B(T_{A\to B})=m_A
\]

and the differentiated chain rule to be below the frozen numerical tolerance
\(5\times10^{-10}\).  Equation and chart-Jacobian residuals use the same
normalization and tolerance.

## 7. Two deterministic refinements

Use one nested, deterministic Halton sequence with complex phases.  The two
refinements are the first 8 and first 32 accepted points for every ordered
chart pair.  A point may be rejected only when:

- an exact rational denominator evaluates below the frozen safety floor;
- it lies numerically on a registered exclusion ideal; or
- an intermediate value is non-finite.

The second refinement contains the first.  Report the maximum normalized
equation, overlap, and Jacobian residual at each level, the number of accepted
samples, and the transition-table digest.  These samples are atlas
consistency probes in ambient complex coordinates, not quadrature nodes and
not a mesh.

## 8. Registered exits

1. **EXIT A:** hashes, 28 terminal objects, lifted exclusions, all 756 dense
   transition records, all exact identities, all 48 sibling-map comparisons,
   and both numerical refinements pass.
2. **EXIT B:** the exact terminal objects pass, but complete table
   materialization is computationally infeasible in the registered runtime;
   the first unevaluated object must be named.
3. **EXIT C:** an exact equation, inverse, transition, sibling-map, exclusion,
   or Jacobian identity fails.
4. **EXIT N:** exact identities pass but either numerical refinement fails its
   tolerance or cannot acquire the registered sample count.
5. **EXIT P:** provenance, common-ID, read-only scope, or input-schema checks
   fail.

The expected exit is not fixed in advance.  An Exit A does not upgrade any
Gate-607 metric, connection, mesh, APS, kernel, or charged-overlap status.

## 9. Evaluation result

**18/18 checks passed.  EXIT A: the terminal rational atlas and both
deterministic refinements passed.**

The evaluator verified the live Gate-607 common ID
`sc607-2e4f1ac9daa0427017f0` and every registered source and payload hash.  It
materialized four global pieces and all 24 retained resolution pieces, with
their complete parent paths, attachment maps, central forward maps, rational
inverses, recursive factors, and retained-domain ideals.  Pulling the disjoint
final centres through the child attachments produced exactly the three
nonempty additional exclusions

```text
Bu:c-chart, Bd:c-chart, Bv:c-chart.
```

All 28 central equation identities, all 28 two-sided function-field inverse
identities, and all 28 ambient Jacobian/factor identities passed exactly.  The
flat table contains all 756 ordered dense rational transitions and recovers
all 48 Gate-607 sibling maps after exact cancellation.  Its deterministic
digests are

```text
terminal objects:
7bee6e88ea8485f6b70a723672cbda75a8ad4f0c669484e523f89a6797e7dd26

dense transition table:
b8c7c76c0745f2f62c7b23fa92f0b1c3aa6a5f1dc4757db0236f2a75c781c7e1
```

The two nested ambient sample refinements gave:

| accepted points per object | chart samples | ordered-overlap samples | equation residual | chart-Jacobian residual | overlap residual | transition-Jacobian residual |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 224 | 6,048 | `7.496e-15` | `5.380e-15` | `1.909e-15` | `9.786e-14` |
| 32 | 896 | 24,192 | `2.191e-14` | `1.082e-14` | `1.909e-15` | `9.786e-14` |

Every value is below the preregistered `5e-10` tolerance.  The Gate-607 input
directory was byte-for-byte unchanged before and after evaluation.

This closes Gate 607's terminal rational-atlas bookkeeping gap.  It does not
provide maximal analytic overlap domains or a geometric discretization; the
samples are consistency probes in ambient complex coordinates.  In
particular, no metric, connection, mesh, APS operator, kernel, or charged
overlap has been constructed or inferred.
