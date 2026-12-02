# Gate 761A two-coloured-slice chart-free boundary-response audit

**Date:** 2026-09-01  
**Scope:** exact three-family `Q=+2/3` and `Q=-1/3` nonneutral slices in the
frozen closed-quadratic-form convention  
**Canonical effect:** none; this is not a potential calculation, full Card-A
`ENGINE PASS`, or permission to reopen Gate 761

## First unretuned result

The joint coloured protocol was written and hashed before the engine's first
numerical execution.  That execution used the unchanged synthetic card,
registered grids and thresholds and returned exit code zero:

\[
 \boxed{\texttt{PASS / TWO-COLOURED-CHART-FREE-SLICES-ONLY}.}
\]

The frozen protocol is
`workplans/GATE761A_COLOURED_SLICES_PROTOCOL_v1.md`, SHA-256
`4331d83f9e4b81c22ff72981cd0b6382d24fce70390b84615daffbddb517a376`.
The implementation is
`audits/GATE761A_COLOURED_BOUNDARY_RESPONSE_ENGINE.py`, SHA-256
`dc480f3dc5a137b1318c2975883cda3c253e0d285d64b6fd682e95a9b8c09d5c`.
The frozen validation card remains SHA-256
`b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65`.

No input or threshold was revised after observing this result.

## Implemented joint object

For `a=u,d`, the source orders are

\[
 x_h^{(a)}=(q_{L,a}^1,q_{L,a}^2,q_{L,a}^3,
             a_R^1,a_R^2,a_R^3),
\]

\[
 x_l^{(a)}=(Q_{R,(2,1),a}^1,Q_{R,(2,1),a}^2,Q_{R,(2,1),a}^3,
             Q_{L,(1,2),a}^1,Q_{L,(1,2),a}^2,Q_{L,(1,2),a}^3).
\]

The two bridges are

\[
 \Lambda_{+2/3}=\operatorname{diag}(\lambda_q,\lambda_u),\qquad
 \Lambda_{-1/3}=\operatorname{diag}(\lambda_q,\lambda_d).
\]

Both matching problems use exactly the same in-memory `Psi_L`, `Psi_R` and
`Q` mass and kinetic arrays and exactly the same `lambda_q` array.  The
engine verified object identity for all ten common arrays.  Thus the down
block is not allowed a separately rotated copy of the quark-doublet bridge.

Each sector constructs the exact first-order family-matrix transfer on both
intervals and the primary unreduced `24 x 24` matching matrix.  The Wilson
rotation is applied at the physical long far endpoint before the unequal
`Q_2_1` and `Q_1_2` kinetic matrices.  The registered quantity is only

\[
 \log R_a(q,\theta)=\log|\det\mathbb F_a(q,\theta)|
                   -\log|\det\mathbb F_a(q,0)|.
\]

No colour multiplicity is inserted because this is a response validation,
not a contribution to the potential.

## Frozen-test evidence

| test | `Q=+2/3` | `Q=-1/3` | requirement | verdict |
|---|---:|---:|---:|---:|
| bare shifted-tower anchor, max error | `1.53874e-14` | `1.53874e-14` | `<=1e-10` | pass |
| largest tested bare nonzero-angle `log R` | `-9.86059e-08` | `-9.86059e-08` | `<=1e-10` | pass |
| cap-times-Schur identity, max error | `6.39488e-14` | `3.55271e-14` | `<=1e-10` | pass |
| cap points retained | `25/25` | `25/25` | at least 20 | pass |
| common-frame covariance error | `3.90799e-14` | `7.10543e-15` | `<=1e-10` | pass |
| omitted shared-`lambda_q` negative control | `2.73312e-03` | `3.12728e-04` | `>=1e-8` | pass |
| Wilson evenness error | `0` | `0` | `<=1e-10` | pass |
| Wilson `2 pi` periodicity error | `3.55271e-15` | `7.10543e-15` | `<=1e-10` | pass |
| `abs(log R(12))` | `4.84150e-10` | `4.85912e-10` | `<=1e-7` | pass |
| UV `abs(R_12/R_10)` in log-ratio magnitude | `0.00922384` | `0.00941802` | `<=0.1` | pass |
| compact-grid singular margin | `1.46432e-07` | `5.03018e-07` | `>1e-10` | pass |

The structural card also passed with zero warnings.  The compact diagnostic
used all `4,225` registered points per sector.  The smallest up-sector margin
was at `(q,theta)=(0.9333333333,0.6872233930)`; the smallest down-sector margin
was at `(7.6214285714,pi)`.  These are grid diagnostics, not interval proofs.

One common set of complex QR unitaries from seed `761101` acted on the
`Psi_L`, `Psi_R` and `Q` family frames in both sectors.  The positive result
therefore tests the required correlated transformations

\[
 \lambda_q\mapsto U_{\Psi_L}^\dagger\lambda_qU_Q,\qquad
 \lambda_{u,d}\mapsto U_{\Psi_R}^\dagger\lambda_{u,d}U_Q.
\]

The negative control left only the shared `lambda_q` untransformed and was
detected in both charge blocks, showing that the covariance pass is sensitive
to its common orientation.

## Interpretation and stop condition

This result extends the passed charged-lepton construction without a new
domain choice: all three nonneutral fermion slices are now executable as
genuinely chiral, three-family, noncommuting, chart-free matching problems.
It also shows that the quark up and down slices can be kept in one common
family frame rather than silently choosing two incompatible `lambda_q`
orientations.

It does **not** determine electroweak breaking.  No momentum integral,
relative functional-determinant weight, colour factor or Wilson minimum was
evaluated.  The neutral Nambu/Pfaffian and eta sector, gauge/ghost response,
interval zero-free enclosure, RG evolution and a physical Card-A point are
still absent.  The selected boundary-domain convention also remains a
consistent completion rather than a uniqueness theorem derived from the
metric-bundle geometry.

The literal scope flags remain

```text
potential_integrated=false
minimum_searched=false
observed_data_used=false
full_Card_A_engine=false
Gate_761_reentry_licensed=false
```
