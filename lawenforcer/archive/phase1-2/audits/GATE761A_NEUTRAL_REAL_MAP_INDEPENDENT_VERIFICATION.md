# Gate 761A neutral Real-map magnitude: independent verification

**Date:** 2026-09-01  
**Scope:** frozen neutral magnitude protocol and implementation only  
**Canonical effect:** none  
**Verifier:** `audits/GATE761A_NEUTRAL_REAL_MAP_INDEPENDENT_VERIFY.py`

## Verdict

The registered first-run label is reproducible:

\[
 \boxed{\texttt{PASS / NEUTRAL-REAL-MAP-MAGNITUDE-SLICE-ONLY}.}
\]

The neutral algebra itself survives independent matrix-level checks.  The
partial particle--hole map, the all-left coefficient ledger, the chart-free
cap congruence, the pivoted Pfaffian, full family covariance and the use of
the dimensionless momentum `q=pL` all agree with the frozen protocol.

However, an adversarial search between the registered grid points finds a
numerically resolved Euclidean contour zero at

\[
 (q,\theta)=(7.956618791368591,\pi).
\]

The zero lies inside the registered compact domain and is not a
Dirichlet-to-Neumann chart pole.  Therefore the literal coarse-grid test is
passed, but its apparent margin cannot be promoted to a zero-free-domain or
full Card-A `T7_domain_stability` result:

\[
 \boxed{\texttt{REGISTERED-GRID-PASS-REPRODUCED /}
 \ \texttt{OFF-GRID-CONTOUR-ZERO-FOUND}.}
\]

This does **not** invalidate the neutral magnitude construction.  It does
invalidate this frozen synthetic Card-A point as a candidate for a full
domain-stable engine pass.

## 1. Frozen-state and rerun record

The protocol hash is

`a7a3e974f4276d39dac8bcb9133b8a75ea5865d0815ebcc168cfa46553b356f2`.

The first numerical run used engine hash

`927b22ba327e3419db8b82981a38a6382739812b5a45720d9c2e0978b19dfb9a`.

After that run, the engine's Pfaffian-square diagnostic was corrected from
division by `max(abs(det),1)` to division by
`max(abs(det),finfo(float).tiny)`.  This changes a reporting normalization,
not the Card, protocol, threshold, response operator or registered outcome.
The audited engine hash is

`c72769098c2fb79df2f0f80863675145b3e726af036c640910cd5eef649b05ab`.

The corrected relative `Pf(A)^2=det(A)` error is about `2.42e-15`, still far
below the registered `1e-9` ceiling.  The complete registered run again exits
zero and reports all ten magnitude tests passed.  Its coarse `65 x 65`
diagnostic reports

| quantity | registered value |
|---|---:|
| minimum raw `Abar` relative singular margin | `5.798719136835906e-10` |
| reported location | `(q,theta)=(8,pi)` |
| registered floor | `1e-10` |

The protocol explicitly says this is not an interval enclosure.  The new
finding shows why that caveat is decisive rather than merely formal.

## 2. Real map and all-left ledger

The verifier reconstructs the map from its projectors rather than accepting
the engine's diagnostic booleans.  It confirms exactly, to displayed zero,

- `S^T=S`, `S^2=1` and `S^dagger S=1`;
- the left-source slots are retained;
- precisely `N_hR` and `L_lR` are exchanged between particle and hole with
  the registered spin epsilon; and
- no additional source slot is charge conjugated.

At off-grid `q=0.731`, it independently reconstructs the local all-left
kinetic and symmetric mass matrices.  The following insertions agree entry by
entry with the engine:

- `p Z_high_ell` on `nu_hL`;
- `p Z_long_ell^T` on `L_lR^c`;
- the full Hermitian `p Z_6` on `(N_h^c,N_l)`, including `Z_hl`;
- `lambda_ell*` and its transposed partner between `nu_hL` and `L_lR^c`;
- the full complex-symmetric `M_6`, including `M_hh`, `M_hl` and `M_ll`.

The relative errors for the kinetic matrix, mass matrix and `A_J` are all
zero at machine display precision.  Hermiticity of the kinetic form and
symmetry of the mass form are also reproduced.  In particular, there is no
second ordinary-Dirac insertion of `M_hl`.

This verifies the frozen convention; it does not derive that Real convention
from metric-bundle geometry.

## 3. Chart-free cap and Pfaffian algebra

At five off-grid points, including the bracket around the newly found zero,
the matrix identity

\[
 \bar A=R^T A_{\rm red}R
\]

holds with maximum relative error `1.33e-16`.  Thus the all-left placement and
both fixed-source caps are algebraically consistent.

The pivoted Pfaffian routine was compared with an independent recursive
Pfaffian on random complex antisymmetric matrices of dimensions
`2,4,6,8`.  The largest relative error was `8.79e-16`.  Independent random
congruences obeyed

\[
 \operatorname{Pf}(T^TAT)=\det(T)\operatorname{Pf}(A)
\]

to maximum relative error `4.79e-15`.

## 4. Strong family-covariance check

The engine's registered covariance check compares one determinant ratio.  The
independent verifier strengthens this to the complete `48 x 48` matrices.
For a fresh QR seed, it uses the all-left family frame

\[
 U_{\rm all}=\operatorname{diag}
 (U_{\Psi_L},U_{\Psi_R}^*,U_{L_m}^*,U_{L_m})
\]

and checks both `A_red` and `Abar` at three off-grid points.  The largest
matrix-congruence error is `6.67e-16`.  This confirms, in particular,

- `lambda_ell*` has the right all-left transformation;
- `Z_6` transforms by conjugation;
- `M_6` transforms by congruence; and
- the mixed bulk frames and all-left local frames are joined consistently.

## 5. Length-unit check

The synthetic card happens to use `L=1`, so a hidden `q`/`p` mistake would
not be visible in the registered run.  The verifier rescales both physical
edge lengths by `0.17`, `3.7` and `19`, reloads all bulk masses and boundary
kinetic lengths, and holds `q=pL` fixed.  The maximum changes in neutral log
ratios are respectively

| length rescaling | maximum log-ratio change |
|---:|---:|
| `0.17` | `2.85e-14` |
| `3.7` | `3.56e-15` |
| `19` | `5.69e-14` |

This independently confirms the engine's use of `p=q/L` and rules out an
accidental reliance on the numerical choice `L=1`.

## 6. Off-grid contour zero

The frozen `q` grid samples the final part of the domain only at approximately
`7.87381` and `8.0`.  On the symmetry boundary `theta=pi`, the reduced
Pfaffian has the bracket

| `q` | reduced Pfaffian |
|---:|---:|
| `7.956618` | `-1.6298174203e-8 - 2.79e-18 i` |
| `7.956619` | `+4.2968008439e-9 - 4.12e-19 i` |

Bisection resolves the sign change at

`q=7.956618791368591`.

At that point the relevant conditioning data are

| matrix | `sigma_min` | `sigma_max` | relative margin |
|---|---:|---:|---:|
| reduced physical kernel `A_red` | `4.11e-15` | `3.2312` | `1.27e-15` |
| chart-free kernel `Abar` | `1.25e-15` | `1.2108e7` | `1.04e-22` |
| edge chart `D` | `1.5985e-1` | `3.7704e3` | `4.24e-5` |

The edge-chart condition number is only about `2.36e4`, well below the
registered chart exclusion ceiling `1e12`.  Moreover, the reduced kernel
itself becomes singular and its Pfaffian changes sign.  The zero is therefore
not created merely by the nonunitary cap congruence, although that congruence
makes the raw `Abar` singular ratio much more ill-conditioned.

This is a numerical zero to double-precision resolution, not an interval
theorem.  But it is already enough to defeat a claim that the frozen grid
provides positive evidence for a zero-free compact domain.  Full Card-A test
7 explicitly requires no contour zero, so this synthetic point must not be
promoted to `ENGINE PASS`.

## 7. Required replacement for the coarse diagnostic

A defensible domain test should separate the invariant zero question from
the conditioning of one cap chart:

1. In regions where `D` is well-conditioned, isolate zeros with the reduced
   Pfaffian or canonically normalized reduced kernel.  A nonsingular
   congruence cannot create or remove a zero, whereas its raw singular-value
   ratio can change by many orders of magnitude.
2. On Real-symmetry boundaries where the Pfaffian is real, use adaptive
   sign-bracketing and interval root isolation in `q`, rather than a fixed
   rectangular sample.
3. In the two-dimensional interior, adaptively subdivide `(q,theta)` and
   certify a lower bound on the smallest singular value in a fixed physical
   norm.  A point grid alone cannot do this.
4. Near a `D`-chart pole, switch Darboux charts or use the unreduced matching
   matrix.  Do not interpret the condition number of `Abar` itself as a
   physical gap.
5. Repeat the certificate in dimensionless `q=pL` variables and under the
   allowed unitary family frames.

The immediate no-fit consequence is straightforward: do not retune this
synthetic card to erase the zero.  Record it as a failed domain-stability
point, keep the validated neutral response machinery, and apply the improved
root-isolation test to any future independently selected Card A.

## Scope stop

This verification does not evaluate the eta/Pfaffian phase, prove anomaly-safe
periodicity, integrate the Wilson potential, search for electroweak breaking,
derive the Real map or Majorana entries, reopen Gate 761, or license Gate 762.

