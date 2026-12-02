# Gate 761A coloured nonneutral-slices execution protocol v1

**Frozen:** 2026-09-01, before first execution of the coloured-slice engine  
**Scope:** the `Q=+2/3` (`lambda_q,lambda_u`) and `Q=-1/3`
(`lambda_q,lambda_d`) three-family blocks, evaluated jointly  
**Role:** implementation validation only; no Wilson-potential integration or
minimum search  
**Canonical effect:** none; passing is neither full Card-A `ENGINE PASS` nor
permission to reopen Gate 761

## 1. Frozen inputs and non-retuning rule

| artifact | SHA-256 |
|---|---|
| `audits/GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py` | `f16286efeec12cda26ed5024d71b89aba8327c3d733c92c6a58768d0d9f1a8ad` |
| `audits/GATE761A_QMINUS1_CLOSED_QUADRATIC_FORM_DOMAIN_MAP.md` | `fa8cf7eab9c7fa7ce97e29f401f1757cf217c19b35a02b79d1c216d8120d7359` |
| `audits/GATE761A_SYNTHETIC_VALIDATION_CARD.json` | `b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65` |
| `audits/validate_gate761a_card.py` | `cbd3d4175e1d6462ff900dd421ebdaae2648d38e966db9a151e713482f7efcf4` |

The same synthetic card, float64 complex arithmetic, grids, thresholds and
closed-form signs used by the passed `Q=-1` engine are retained.  No observed
Higgs, flavour, neutrino or precision input may be consulted.  The card,
grids, thresholds and matrix orientations may not be changed after seeing the
result.  A failure is reported as a failure of this first unretuned slice.

## 2. Joint coloured basis convention

For `a=u,d`, the high and long junction-source orders are

\[
 x_h^{(a)}=(q_{L,a}^1,q_{L,a}^2,q_{L,a}^3,
             a_R^1,a_R^2,a_R^3),
\]

\[
 x_l^{(a)}=(Q_{R,(2,1),a}^1,Q_{R,(2,1),a}^2,Q_{R,(2,1),a}^3,
             Q_{L,(1,2),a}^1,Q_{L,(1,2),a}^2,Q_{L,(1,2),a}^3).
\]

The high-row/long-column bridges are fixed as

\[
 \Lambda_{+2/3}=\operatorname{diag}(\lambda_q,\lambda_u),\qquad
 \Lambda_{-1/3}=\operatorname{diag}(\lambda_q,\lambda_d).
\]

Both charge blocks use one and the same serialized `M_Q`, `Q` boundary
kinetics, `U_Q` family frame and `lambda_q` matrix object.  They also share
the same `Psi_L` and `Psi_R` family frames.  In particular, no independent
diagonalization, conjugation, transpose or rephasing of `lambda_q` is allowed
between the up and down blocks.

The `Q=-1` first-order transfer, `epsilon_J=-1`, `epsilon_F=+1`, relation
`y+B x=0`, Wilson rotation and unreduced cap convention are copied with
`L_m -> Q`.  The Wilson rotation acts at the physical long far end before the
unequal `Q_2_1` and `Q_1_2` far kinetic matrices.

## 3. Registered outputs

For each charge block independently, register only

\[
 \log R_a(q,\theta)=
 \log|\det\mathbb F_a(q,\theta)|-
 \log|\det\mathbb F_a(q,0)|.
\]

The unreduced `24 x 24` matching matrix is primary.  Away from chart poles it
is cross-checked against `det(D_h) det(D_l) det(K_a)`.  There is no colour
multiplicity factor in this validation slice because no potential is formed.

## 4. Fixed tests and thresholds

The following tests are run separately for `Q=+2/3` and `Q=-1/3`, except the
family test, which is deliberately joint.

1. **Structural card:** the frozen card must pass `--level structural` with
   zero warnings.
2. **Bare anchor/decoupling:** after zeroing all contacts and bridges, the
   long-edge ratio must equal the sum of the three Gate-761
   opposite-projector ratios at
   `q=(0.03,0.20,0.80,2.50,7.00)` and
   `theta=(0.20,0.70,1.30,2.20,pi)`.  Maximum absolute error `<=1e-10`, and
   every tested nonzero-angle ratio must be nonpositive up to `1e-10`.
3. **Chart-free/cap identity:** at the same 25 points, excluding only points
   with `cond(D)>1e12`, the unreduced and cap-times-Schur log magnitudes must
   differ by `<=1e-10`; at least 20 points per charge must remain.
4. **Joint family covariance:** complex QR matrices from seed `761101` act
   once on the common `Psi_L`, `Psi_R` and `Q` frames.  All three bridges obey
   `lambda_q -> U_PsiL^dagger lambda_q U_Q` and
   `lambda_{u,d} -> U_PsiR^dagger lambda_{u,d} U_Q`.  At
   `(q,theta)=(0.73,1.17)`, each ratio change must be `<=1e-10`.  The negative
   control leaves the one shared `lambda_q` untransformed in both blocks;
   each ratio must change by at least `1e-8`.
5. **Wilson symmetries:** at
   `q=(0.03,0.30,1.00,4.00)` and
   `theta=(0.37,1.17,2.41)`, evenness and `2 pi` periodicity errors must each
   be `<=1e-10`.
6. **Ultraviolet diagnostic:** at `theta=1.17`, record `q=(8,10,12)` and
   require `abs(log R(12))<=1e-7` and
   `abs(log R(12))<=0.1 abs(log R(10))`.
7. **Compact-grid stability diagnostic:** on 65 uniform angles in `[0,pi]`
   and momenta `q=0.03` plus 64 uniform points in `[0.05,8]`, the minimum
   relative singular margin `sigma_min(F)/sigma_max(F)` must exceed `1e-10`
   for each charge.  This reuses the passed slice's fixed grid; it is not an
   interval enclosure and cannot satisfy full Card-A test `T7`.

## 5. Stop conditions and evidence

The first execution must report every grid, hash, error, singular margin,
per-charge verdict and the common-frame negative control.  It must also print

```text
potential_integrated=false
minimum_searched=false
observed_data_used=false
full_Card_A_engine=false
Gate_761_reentry_licensed=false
```

No potential integration or minimization is licensed even if both slices
pass.  A pass establishes only that the two coloured nonneutral blocks are
executable in the same frozen chart-free domain convention and genuinely
share their `Q`, `Psi_L`, `Psi_R` and `lambda_q` orientations.
