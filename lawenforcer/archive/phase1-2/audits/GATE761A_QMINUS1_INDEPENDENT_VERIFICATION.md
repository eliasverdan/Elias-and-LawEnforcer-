# Gate 761A `Q=-1` engine: independent verification

**Date:** 2026-09-01  
**Scope:** independent review of the frozen charged-lepton slice only  
**Canonical effect:** none

## Verdict

No material correctness flaw was found.  A clean rerun of
`GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py` against protocol v1 exited
zero and reproduced

\[
\boxed{\texttt{PASS / Q=-1-CHART-FREE-SLICE-ONLY}.}
\]

This verifies only the preregistered `Q=-1` implementation slice.  It is not
full Card-A `ENGINE PASS`, a Wilson-potential calculation, or permission to
reopen Gate 761.

The independently observed hashes were:

- protocol: `130be50a4da508e8548a0c3d9dc5537b89385b79fb31b1379d1170af4cb4ed4b`;
- synthetic card: `b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65`;
- engine: `f16286efeec12cda26ed5024d71b89aba8327c3d733c92c6a58768d0d9f1a8ad`.

All eleven dependency hashes listed in the frozen protocol also matched the
files currently present.

## Convention trace

The code agrees with the frozen domain map on each requested point:

- `high = (ell_L,e_R)` and `long = (L_R,E_L)` are the actual block orders;
- the raw long order is `(L_d,L_s,R_d,R_s)`, and the selector matrices give
  `x_J=(R_d,L_s)`, `y_J=(L_d,-R_s)`,
  `x_F=(L_d,R_s)`, and `y_F=(R_d,-L_s)`;
- `P_F(theta)=P_F(0) U_theta`, so the Wilson rotation acts on the physical
  far-end field before the unequal `(2,1)` and `(1,2)` kinetic matrices;
- the serialized `lambda_e` is used directly in the high-row/long-column
  upper-right block, with its adjoint in the lower-left block.  This is the
  Card-A convention and is the adjoint of the literal Gate-759 action
  coefficient;
- the engine uses `p=q/L`, `M_high=c/ell_w`, `M_long=c/L`, and restores every
  boundary kinetic coefficient as `R=L Z`; both interval lengths are then
  retained in their respective transfers.

For variables ordered as `(x_h,x_l,y_h,y_l)`, the implemented matrix has
block form

\[
 \mathbb F=\begin{pmatrix}N&D\\B&1\end{pmatrix}.
\]

With `Omega=-D^{-1}N` and `K=B+Omega`, its determinant is

\[
 \det\mathbb F=\det(N-DB)=\det D\,\det K,
\]

because the total source dimension is twelve.  An additional complex-valued
check, rather than only a log-magnitude check, gave
`max |det(F)/(det(D_h)det(D_l)det(K))-1| = 4.963e-14` at four points spanning
the registered range.

## Independent numerical checks

The clean rerun reproduced the decisive margins:

- bare analytic anchor error: `7.105e-15`;
- cap-times-Schur log-determinant error: `4.974e-14` on `25/25` points;
- family-covariance error: `3.553e-15`, while the omitted-`lambda_e`
  negative control changed the ratio by `2.511e-02`;
- evenness and `2 pi` periodicity errors: `0` and `3.553e-15`;
- `|log R(12)| = 3.730e-10` and the `q=12` to `q=10` falloff ratio was
  `1.123e-02`;
- minimum relative singular margin on all 4,225 registered grid points:
  `1.231e-06`.

Because the frozen card happens to use `L=1`, I separately rescaled both
lengths by `2.7`, divided every physical bulk mass by `2.7`, multiplied every
restored boundary coefficient `R` by `2.7`, and held `(q,theta)` fixed.  At
four independent points the maximum log-ratio change was `7.105e-15`; the
full matching matrices agreed to `1.147e-12` in absolute infinity norm (the
relative discrepancy is at floating-point level).  This directly checks the
otherwise hidden `q=pL` unit conversion.

A source search also found no fit target, response-weight parameter,
quadrature, potential integration, or minimizer.  The only evaluations are
the frozen validation grids.

## Non-fatal implementation note

`cap_schur_log_determinant` forms `D^{-1}N` before its caller applies the
registered `cond(D)>1e12` exclusion.  An exact chart pole could therefore
raise a linear-solve exception instead of being recorded as excluded.  This
does not affect the frozen execution: all 25 cap-test points are admitted,
the identity passes with a large margin, and the unreduced chart-free matrix
is the primary object everywhere.  A future robustness revision should test
the condition before solving, without changing the present scientific
verdict.

The compact-domain result remains a grid diagnostic, not an interval
zero-free proof, exactly as declared by the protocol.
