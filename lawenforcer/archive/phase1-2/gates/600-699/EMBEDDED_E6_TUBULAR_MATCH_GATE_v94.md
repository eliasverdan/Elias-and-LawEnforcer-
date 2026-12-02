# Gate 611: embedded E6 tubular-match audit (v94)

**Planned certificate:** `scripts/611_embedded_e6_tubular_match.py`

**Registration frozen on 2026-08-15 before the certificate existed.**  This
gate is a read-only bridge between Gate 608's materialized terminal rational
atlas and Gate 609's abstract E6 plumbing.  Its only files are this note and
the certificate above.  It creates no artifact directory and edits neither
input gate nor any shared ledger.

## 1. Question and typed boundary

Can the six abstract disk-bundle cores and five plumbing points of Gate 609 be
identified with explicit exceptional-curve germs in Gate 608, including their
normal-bundle transition functions?  If so, does the existing data also
certify that Gate 609's dimensionless radius

\[
R=2^{-6}
\]

embeds as one tubular radius in the fixed resolved K3?

Three objects must be kept distinct:

\[
\text{embedded crossing germs}
\quad\neq\quad
\text{linearized normal bundle}
\quad\neq\quad
\text{quantitative disk-bundle embedding}.
\]

The first two can pass while the third remains unavailable.  This gate does
not construct a K3 metric, HYM connection, mesh, boundary operator, APS or
Calderon projector, kernel, charged profile, or overlap.

## 2. Frozen inputs

The certificate must consume, without mutation:

- Gate 607's manifest, hashes, resolved-atlas and transition-cocycle JSON;
- `scripts/sc491_k3_atlas_helpers.py`;
- `TERMINAL_K3_ATLAS_EVALUATOR_GATE_v94.md` and
  `scripts/608_terminal_k3_atlas_evaluator.py`;
- `PLUMBING_COLLAR_BENCHMARK_GATE_v94.md` and
  `scripts/609_plumbing_collar_benchmark.py`.

Every Gate-607 source and payload hash must verify.  The certificate must see
Gate 608's `18/18` Exit A and both registered table digests, and Gate 609's
`39/39` abstract-benchmark Exit A with common ID
`sc609-f4b3ba672574799d07ba`.  Those prior exits are inputs, not evidence for
an embedded radius.

Python bytecode is disabled.  The certificate has no write path and must pass
a static mutation-call audit plus a before/after inventory check on every
consumed input.

## 3. Published curves and exact crossing charts

Use Gate 607's marking

```text
D0=C1, E3=C2, E2=C3, Bd=C4, Bu=C5, Bv=C6.
```

The five Gate-609 plumbing edges must be realized in these terminal charts:

| edge | terminal chart | surface coordinates | first axis | second axis |
|---|---|---|---|---|
| C1-C4 | `Bd:c-chart` | `(Bd_c,Bd_cq)` | `Bd_cq=0` | `Bd_c=0` |
| C1-C5 | `Bu:c-chart` | `(Bu_c,Bu_cq)` | `Bu_cq=0` | `Bu_c=0` |
| C1-C6 | `Bv:c-chart` | `(Bv_c,Bv_cq)` | `Bv_cq=0` | `Bv_c=0` |
| C5-C3 | `Bu:e-chart` | `(Bu_e,Bu_eq)` | `Bu_e=0` | `Bu_eq=0` |
| C6-C2 | `Bv:e-chart` | `(Bv_e,Bv_eq)` | `Bv_e=0` | `Bv_eq=0` |

The third ambient coordinate is eliminated by the implicit-function pivot.
For `Bu` and `Bv` the pivot derivative is `-1`; for `Bd` it is `+1`.
Consequently every displayed pair is an exact smooth coordinate germ and the
two curve axes meet transversely at the origin.  After harmless constant unit
rescalings, Gate 609's complex swap `(z,w)->(w,z)` is the local plumbing map.

## 4. Gate-609 point normalization inside the atlas

On the central curve use the rational base coordinate

\[
z_1=\frac{a_d+1}{1-a_d}.
\]

It sends

\[
a_d=-1\mapsto0\quad(C_4),\qquad
a_d=0\mapsto1\quad(C_5),\qquad
a_d=\infty\mapsto-1\quad(C_6),
\]

exactly matching Gate 609.  In the `B4D:u` chart this is

\[
z_1=\frac{1+a_u}{a_u-1}.
\]

For `Bu` and `Bv`, the exceptional-conic parameters on the c- and e-charts
obey (q_c=q_e^{-1}).  Hence their central-curve intersection is (q_c=0)
and their outer intersection is (q_e=0), i.e. (q_c=\infty), exactly the
Gate-609 (0,\infty) convention on (C_5,C_6).  The `Bd` c-chart gives the
registered point (0) on (C_4).  The `Bv:e` and `Bu:e` base coordinates put
the registered points at (0) on (C_2,C_3).

## 5. Exact normal-bundle cocycles

### 5.1 Final A1 curves C4, C5 and C6

Let ((q_e,w_e)) be the e-chart base/normal coordinates and
\((q_c,w_c)\) their c-chart counterparts.  Restricting the exact sibling
transition to the exceptional conic gives

\[
q_c=\frac{\sigma}{q_e},\qquad
w_c=\sigma q_e^2 w_e,
\]

with \(\sigma=-1\) for `Bd` and \(\sigma=+1\) for `Bu,Bv`.
Thus each normal bundle is explicitly \(\mathcal O_{\mathbb P^1}(-2)\).

### 5.2 Outer E3 and E2 curves C2 and C3

Composing the exact Gate-607 attachment and sibling maps must give

\[
C_2:\qquad
w_{B4A}=e^{-1},\qquad b_{aw}=e^2q,
\]

from `Bv:e-chart` to `B4A:w`, and

\[
C_3:\qquad
x_2=e^{-1},\qquad y_{2t}=e^2q,
\]

from `Bu:e-chart` to `B2:t`.  These are again the standard degree-minus-two
normal transitions.

### 5.3 Central curve C1

On the punctured `B4D:v` and `B4D:u` pieces use normal equations `b_d` and
`b_u`.  The exact transitions are

\[
a_u=a_d^{-1},\qquad b_u=b_d/a_d.
\]

The reduced curve ideals in the ambient chart rings are `(v,b_d)` and
`(u,b_u)`.  On the smooth strict transform the surface equation eliminates
`v` or `u` to second order, so the genuine local normal equations are `b_d`
and `b_u`, not `v` and `u`.

Near the three resolved points the c-chart normal equations `q_u,q_d,q_v`
satisfy

\[
b_d=a_dq_u,\qquad
b_d=(a_d+1)q_d,\qquad
b_u=a_uq_v.
\]

The first two simple factors give total normal degree (-2); at infinity the
last formula cancels the (b_u=b_d/a_d) frame change.  This is an explicit
multi-chart cocycle for (N_{C_1/X}\cong\mathcal O(-2)).

## 6. The first unavailable object

The preceding data are exact curve germs and first-order normal cocycles.
They do **not** provide a map

\[
\Psi:D_R(N_{E_6/X})\longrightarrow X
\]

on any frozen (R>0).  The first missing object is an atlas-compatible
**nonlinear tubular conjugacy with fixed fibre normalization and compact chart
footprints**.  In particular, neither Gate 608 nor Gate 609 supplies:

1. nonlinear coordinate changes conjugating all terminal surface transitions
   to the linear normal/plumbing cocycle on a disk subbundle;
2. a fixed comparison between Gate 609's Hermitian fibre norm and the raw
   Gate-608 transverse coordinates;
3. compact source footprints covering all six cores; or
4. certified positive lower bounds for every rational denominator,
   implicit-function pivot, nonadjacent-core separation and injectivity on
   those footprints.

Without those data, (R=1/64) is an abstract, dimensionless benchmark and
cannot be promoted to an embedded K3 radius.  Compactness proves that some
smooth tubular radius exists after auxiliary choices; it does not compute or
canonically select one.  A zero radius, a formal power series, or generic
sample points are forbidden substitutes.

## 7. Registered tests and exits

The certificate must test:

- input hashes, result ledgers and read-only scope;
- equality of the Gate-609 graph with the published embedded subgraph;
- all five crossing pivots, axes and transversality identities;
- the central Mobius point normalization;
- the three final-conic and two outer-arm degree-minus-two transitions;
- the central multi-chart normal cocycle and degree;
- false status for nonlinear tubular conjugacy, fibre normalization, compact
  footprints, denominator/injectivity bounds and embedded radius.

Registered exits:

1. **EXIT A -- EMBEDDED RADIUS:** all algebraic tests pass and a normalized
   nonlinear tubular map with one certified positive radius is supplied.
2. **EXIT H -- QUANTITATIVE TUBULAR HARD STOP:** the embedded crossing germs
   and all six normal cocycles pass, but the first missing nonlinear/domain
   datum above prevents any positive embedded-radius claim.
3. **EXIT C -- ALGEBRAIC MATCH FAILURE:** a curve marking, crossing, point or
   normal-cocycle identity fails.
4. **EXIT P -- PROVENANCE/SCOPE FAILURE:** a hash, prior-result, preregistration
   or read-only check fails.

The expected exit is not fixed in advance.  Every exit leaves metric, mesh,
collar-flow, APS, kernel, profile and overlap readiness false.

## 8. Evaluation result

**32/32 checks passed.  EXIT H: quantitative tubular hard stop.**

The certificate verified every Gate-607 source and payload hash, Gate 608's
terminal-atlas Exit A and both table digests, and Gate 609's abstract-plumbing
Exit A.  It then matched the five abstract plumbing edges to the five exact
terminal crossing charts listed above.  Each crossing equation vanished on
both registered axes, each implicit pivot was the constant unit `+1` or `-1`,
and all intersections were transverse.

The central coordinate

\[
z_1=(a_d+1)/(1-a_d)
\]

sent the three central plumbing points to `0,1,-1` exactly.  The three final
A1 conics, the two outer curves and the central multi-chart cocycle all gave
explicit degree-minus-two normal transitions.  In particular, the central
degree was not imported or hard-coded: the executable derived

\[
q_d/q_u=a/(a+1),\qquad q_v/q_u=a,\qquad q_v/q_d=a+1
\]

and the frame orders `(1,1,0)` at `a=0,-1,infinity`, hence degree `-2`.

The stable certificate identifiers are

```text
COMMON_ID=sc611-f044f9a7c3fc46f99bc0
PAYLOAD_SHA256=f044f9a7c3fc46f99bc0aa34e2af50bf57af367cc3d1c31aa0d0731be05e0365
SERIALIZED_BYTES=2799
```

The precise first missing object is an atlas-compatible nonlinear tubular
conjugacy with fixed fibre normalization and compact chart footprints.  Until
that object and its uniform denominator, pivot, separation and injectivity
bounds are supplied, Gate 609's `R=1/64` remains abstract and dimensionless.
No positive embedded radius, metric, mesh, APS operator, kernel, profile or
overlap is claimed.
