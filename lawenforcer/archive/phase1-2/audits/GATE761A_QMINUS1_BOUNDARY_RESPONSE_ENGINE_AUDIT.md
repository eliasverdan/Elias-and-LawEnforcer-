# Gate 761A `Q=-1` chart-free boundary-response audit

**Date:** 2026-09-01  
**Scope:** exact three-family nonneutral charged-lepton slice in the frozen
closed-quadratic-form convention  
**Canonical effect:** none; this is not a Wilson-potential calculation, full
Card-A `ENGINE PASS`, or permission to reopen Gate 761

## Result

The first execution against the preregistered protocol passed all seven
charged-slice tests without changing the card, grids, thresholds or
implementation inputs:

\[
\boxed{\texttt{PASS / Q=-1-CHART-FREE-SLICE-ONLY}.}
\]

The implementation is
`audits/GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py`, SHA-256
`f16286efeec12cda26ed5024d71b89aba8327c3d733c92c6a58768d0d9f1a8ad`.
It verifies the frozen protocol
`workplans/GATE761A_QMINUS1_ENGINE_PROTOCOL_v1.md`, SHA-256
`130be50a4da508e8548a0c3d9dc5537b89385b79fb31b1379d1170af4cb4ed4b`,
against the synthetic card, SHA-256
`b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65`.

## Implemented object

For every Euclidean momentum `q=p_E L` and Wilson angle `theta`, the code
constructs the exact first-order family-matrix transfer on both intervals.
It retains the independent `Psi_L`, `Psi_R` and `L_m` bulk-mass matrices,
all eight relevant boundary kinetic matrices, and both complex bridge
matrices `lambda_ell` and `lambda_e`.  No family matrix is independently
diagonalized at a boundary.

The junction source order is

\[
x_h=(\ell_L^1,\ell_L^2,\ell_L^3,e_R^1,e_R^2,e_R^3),\qquad
x_l=(L_R^1,L_R^2,L_R^3,E_L^1,E_L^2,E_L^3).
\]

The full `Spin(5)` charged two-component Wilson rotation is applied to the
long-edge field at the physical far endpoint before the two unequal far
kinetic matrices are imposed.  The primary spectral object is the unreduced
`24 x 24` matching matrix

\[
\mathbb F_{-1}=
\begin{pmatrix}
N_h&0&D_h&0\\
0&N_l&0&D_l\\
pR_{J,h}&\Lambda_{-1}&1&0\\
\Lambda_{-1}^\dagger&pR_{J,l}&0&1
\end{pmatrix},
\qquad
\Lambda_{-1}=\operatorname{diag}(\lambda_\ell,\lambda_e).
\]

The only registered output is the momentum-resolved determinant magnitude

\[
\log R_{-1}(q,\theta)=
\log|\det\mathbb F_{-1}(q,\theta)|-
\log|\det\mathbb F_{-1}(q,0)|.
\]

Away from response-chart poles the code independently assembles
`det(D_h) det(D_l) det(K_-1)` and compares its log magnitude with the
unreduced determinant.  The unreduced matrix remains primary everywhere.

## Frozen-test evidence

| test | registered requirement | first-run result | verdict |
|---|---:|---:|---:|
| structural card | valid, zero warnings | valid, zero warnings | pass |
| bare shifted-tower anchor | max error `<=1e-10` | `7.1054e-15` | pass |
| Gate-761 `theta=0` sign | every tested nonzero-angle `log R<=0` | maximum `-9.8458e-08` | pass |
| cap times Schur identity | max error `<=1e-10`, at least 20 points | `4.9738e-14`, 25/25 points | pass |
| family covariance | ratio change `<=1e-10` | `3.5527e-15` | pass |
| omitted-`lambda_e` negative control | change `>=1e-8` | `2.5111e-02` | pass |
| Wilson evenness | max error `<=1e-10` | `0.0` | pass |
| Wilson `2 pi` periodicity | max error `<=1e-10` | `3.5527e-15` | pass |
| UV absolute tail | `abs(log R(12))<=1e-7` | `3.7296e-10` | pass |
| UV falloff ratio | `abs(R_12/R_10)<=0.1` in log-ratio magnitude | `0.0112299` | pass |
| compact-grid singular margin | `>1e-10` | `1.23137e-06` | pass |

The compact test used all `4,225` preregistered points.  Its smallest
relative singular value occurred at
`(q,theta)=(1.5642857143,1.3744467859)`.  This is a grid diagnostic, not a
zero-free interval enclosure.

The fixture is genuinely noncommuting: representative commutator norms for
bulk mass versus far kinetic matrices are `1.44997e-02` (`Psi_L`),
`1.36821e-02` (`Psi_R`) and `4.94773e-03` (`L_m`).  The covariance test uses
three independent complex QR unitaries from the frozen seed `761101` and
transforms all masses, contacts and bridges in their declared common family
frames.  Its negative control deliberately fails to transform only
`lambda_e`; the large detected change shows that the positive covariance
test is sensitive to bridge orientation rather than merely insensitive to
family data.

## Interpretation and stop condition

This closes one important implementation gap: a genuinely chiral,
three-family, noncommuting, two-edge charged block can be evaluated without
discarding fixed-source caps or choosing a Weyl chart through a pole.  It
also preserves the bare Gate-761 result that the decoupled long spinor favors
`theta=0` in the fermionic effective action.

It does **not** show that the coupled theory breaks electroweak symmetry.
No momentum integral or Wilson minimum was evaluated.  It does not include
the `Q=2/3` or `Q=-1/3` blocks, the full neutral Nambu/Pfaffian and eta phase,
the gauge/ghost response, an interval proof of domain stability, RG running,
or a physical Card-A point.  Moreover, the selected boundary sign convention
is one consistent realization from the domain-map audit; the metric-bundle
geometry has not yet derived its uniqueness.

The literal engine flags are therefore

```text
potential_integrated=false
minimum_searched=false
observed_data_used=false
full_Card_A_engine=false
Gate_761_reentry_licensed=false
```

The next licensed engineering step is to reuse this chart-free construction
for the two coloured nonneutral blocks, not to tune or minimize the Wilson
potential.
