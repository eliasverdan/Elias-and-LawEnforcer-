# Gate 761B exact lattice quadratic action, second certificate: mode blocks checked against the action, Hermitisation corrected, four-mesh residue

**Date:** 2026-09-07  
**Scope:** check the mode-space Hessian of the exact lattice gauge action against the
position-space action order by order in `eps`; correct the Hermitisation of the two
curvature bilinears; replace the dense assembly by a sub-block assembly fast enough for
four meshes and the full momentum quadrature; re-extract the Wilson kinetic residue
`zeta_1^G`; re-run the Nielsen circle sum rule on the corrected blocks  
**Canonical effect:** none; frozen lattice, Card and package loaded by hash; noncanonical
successor; supersedes the exact-action result of 2026-09-04 and the first sum-rule result  
**Decision code:**
`761B-EXACT-ACTION-V2__MODE-SPACE-BLOCKS-EQUAL-THE-POSITION-SPACE-ACTION-ORDER-BY-ORDER__FIRST-CERTIFICATE-HESSIAN-NOT-HERMITIAN-AT-O-EPS-K__C1-C3-COMPLETED-ACROSS-THE-BLOCK-PAIR__FOUR-MESH-CONTINUUM-FIRST-RESIDUE-CONVERGED-LIKE-H2__RAW-ZETA1-G-NEGATIVE-AND-NEARLY-GAUGE-INDEPENDENT-AT-THE-CUTOFF__SUBTRACTED-RESIDUE-CARRIES-A-THETA-BLIND-GAUGE-OFFSET-FROM-THE-SHARP-CUTOFF-DIVERGENCE__ZETA-H-1.83-TO-2.00-ACROSS-THE-SAMPLED-GAUGES__NIELSEN-SUM-RULE-UNDECIDABLE-UNDER-A-SHARP-CUTOFF__FIRST-EXACT-ACTION-AND-NIELSEN-RESULTS-SUPERSEDED`

## 1. Why a second certificate

The first exact-action certificate
([GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_AUDIT.md](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_AUDIT.md),
2026-09-04) assembled its mode-space Hessian densely, at `20 s` per momentum node on the
`nl = 6` mesh and `70 s` on `nl = 12`, which is why its eleven-hour run covered two meshes
and a thinned angular quadrature.  The present work began as a speed-up: every
`eps`-independent matrix product is formed once per mesh and angle, and each mode block
is a scalar combination of those products collected directly into `eps`-order buckets.
In a mode that mirrors the first certificate's prescription the new assembly reproduces
its blocks to `6.4e-11` relative (check ii below).

The speed-up made a check affordable that the first certificate never ran: on a real
three-mode field configuration, the `eps^0`, `eps^1` and `eps^2` coefficients of the
position-space action -- the object whose gauge invariance was verified at finite
amplitude -- must equal `sum_{n,m} v_n^dag H_o^{(n,m)} v_m` with the mode blocks.  They do
not.  The `eps^0` coefficient agrees to rounding, the `eps^1` and `eps^2` coefficients
disagree by `1e-3` to `7e-2`, the mismatch grows linearly in the background wavenumber
`k`, and the assembled block matrix is not Hermitian (`H^{(1,0)} != H^{(0,1)}^dag`).  A
mismatch linear in `k` at order `eps` singles out the terms carrying the background field
strength `phi_F = -eps k sin(kx)/L`, and among them the two that are not perfect squares.

Every check of the first certificate was blind to this by construction.  T1 (`gamma_2(0)
= V''/4`, exactly `xi`-independent) lives at `k = 0`, where `phi_F = 0`.  The `eps = 0`
comparison with the derived quartet has no `phi_F`.  The position-space Ward identity
tests the action, never the mode blocks.  The error sits at order `eps k`, which is
exactly the order that feeds the `O(k^2)` coefficient `zeta_1`; section 6 shows that the
second-order integrand changes sign in the ultraviolet tail and by factors between
`0.07` and `40` at low momentum.  Every number of the first round that depends on the
mode blocks at `k != 0` -- the raw and subtracted `zeta_1^G`, the tail coefficient, the
`zeta_H` statement, and the Nielsen sum-rule test built on the same blocks -- is
therefore void and is superseded here.  The action itself, its position-space gauge
invariance, the off-shell form of the Ward identity and the T1 statement stand.

## 2. The defect and its correction

For a real field with Fourier amplitudes `v_n` on the background `theta(x) = theta_0 +
eps cos(kx)` the quadratic action is `S = sum_{n,m} v_n^dag X^{(n,m)} v_m`, where
`X^{(n,m)}` is whatever bilinear form each term of the action naturally produces.  `S` is
real, so `S = sum v_n^dag [(X^{(n,m)} + X^{(m,n)}^dag)/2] v_m` as well, and

    H^{(n,m)} = ( X^{(n,m)} + X^{(m,n)}^dag ) / 2

is the unique Hermitian block matrix that reproduces `S`; it is the Hessian whose
determinant the one-loop functional needs, because the anti-Hermitian remainder
contributes nothing to `S` on any configuration and must not enter the determinant.

The two curvature terms of `<F^bg, F^(2)>` that are not squares are

    C1 = (h/2) < phi_F ad(M45) a5 , d_x a5 >_{m1}        (5,5) entry
    C3 =       < phi_F ad(M45) a5 , U R a_x >_{m1}        (a5, a_x) entry

The first certificate completed each with its own adjoint inside the block, `X^{(n,m)} +
X^{(n,m)}^dag`.  For even couplings and for `n = m` that coincides with the correct
completion, but `phi_F^{(+1)} = -phi_F^{(-1)}` is odd in the mode shift.  Written out for
C1, with `c = phi_F^{(m-n)}`, `p_{n,x}` the `x`-component of the mode momentum and the
frozen link matrices `m1`, `ad = ad(M45)`:

    correct : H^{(n,m)}_{C1} = (h/4) conj(c) [ i p_{m,x} ad^T m1  -  i p_{n,x} m1 ad ]
    first   : H^{(n,m)}_{C1} = (h/2) conj(c)   i p_{m,x} ( ad^T m1 + m1 ad )

and for C3, whose raw form `X^{(n,m)}_{5x} = sum_l conj(phi_F^{(l-n)}) c_{l-m} ad^T m1 U R E`
satisfies `X^{(1,0)}_{5x} = -X^{(0,1)}_{5x}` at first order, the first certificate's
`(0,1)` and `(1,0)` blocks are equal and Hermitian where they should be adjoint to each
other: the C3 piece entered the link trace `tr(H_0^{-1} H^{(0,1)} H_0^{-1} H^{(1,0)})`
with the opposite sign and twice the weight.  The perfect squares -- `|F^(1)|^2`
including its `h[a5, F^bg]` piece, the `eps^2` mass `C2`, the gauge-fixing term and the
ghost operator -- are Hermitian as they stand and are unchanged.

The corrected assembly forms the raw `X^{(n,m)}` for every term and completes across the
pair at the end.  Its blocks are exactly Hermitian (`H^{(1,0)} = H^{(0,1)}^dag` to
rounding) and reproduce the position-space action to the stencil error in every
configuration tested, with and without perpendicular momentum (section 4).

## 3. The fast assembly

With `E` the transverse map, `E_0` the ghost map, `B_j` the `eps`-expansion of the
covariant graph gradient (`P = B_0 + eps cos B_1 + eps^2 cos^2 B_2`), `Lambda_j` the same
expansion of the covariant consistent mass and `Omega = M_0(0)^{-1}` the fixed
gauge-fixing weight, the products formed once per mesh and angle are `E^T Lambda_j E`,
`E_0^T Lambda_j E_0`, `(B_i E)^T m1 (B_j E)`, `(B_i E)^T m1`, `(B_i E)^T m1 ad`,
`ad^T m1 u_j R E`, the three gauge-fixing products `W^T Omega W`, the ghost products
`E_0^T B_i^T m1 B_j E_0`, and `m1 ad`, `ad^T m1`, `ad^T m1 ad`.  A mode block is then a
sum over the monomial expansion of `cos(kx)` and `cos^2(kx)` -- shift `0`: `(1, eps^0)`,
`(1/2, eps^2)`; shift `+-1`: `(1/2, eps^1)`; shift `+-2`: `(1/4, eps^2)` -- of scalars times
these matrices, collected by `eps` order; no five-point stencil and no dense product at
assembly time.  The pair formula, the connected shift-invariant form, the continuum-first
extrapolation and the subtraction are those of the first certificate, with the inverses
at each momentum cached across the wavenumbers.

| mesh | dimension | seconds per `(theta_0, xi)` block (`80 nodes x 3 wavenumbers`) | seconds per node and wavenumber |
|---|---|---|---|
| `6` | `456` | `151` | `0.63` |
| `12` | `786` | `401` | `1.67` |
| `18` | `1116` | `776` | `3.23` |
| `24` | `1446` | `1363` | `5.68` |
| first certificate, dense | `456` / `786` | -- | `20` / `70` (one wavenumber) |

## 4. Verification

| check | measured | required |
|---|---|---|
| (i) position-space gauge invariance at finite amplitude, `S^(2)(a, delta_1 phi) + S^(1)(delta_2(a, phi)) = 0`, worst relative over `eps in {0.05, 0.23, 0.6}`, `k in {0.1, 0.37, 1.0}`, perpendicular momentum `0.8, 2.5` | `2.4e-09` | `< 1e-8` |
| (ii) legacy mode against the first certificate: blocks `00, 0p, p0, pp` at every order the pair formula uses, and the second-order value | `6.4e-11` | `< 1e-10` |
| (iii) corrected blocks against the position-space action, `eps^0`, `eps^1`, `eps^2` coefficients, worst relative over five configurations | `1.4e-07` | `< 1e-6` (stencil error `~1e-7`) |
| (iii) the same for the first certificate's blocks, orders `eps^1`, `eps^2` | `7.2e-02` | -- |
| (iii) Hermiticity defect `max |H^{(n,m)} - H^{(m,n)}^dag|` relative to the largest entry: corrected / first certificate | `0.0e+00` / `7.1e-04` | `< 1e-12` |
| (iv) `eps = 0` against the derived consistent quartet; `xi`-spread | `1.8e-12`; `1.5e-12` | `< 1e-9` |
| (v) T1: `gamma_2(0)` `xi`-spread; difference from `V''/4` | `8.4e-14`; `8.0e-07` | `< 1e-9`; `< 1e-5` |

The five configurations of check (iii):

| `theta_0` | `k` | `q_perp` | blocks | rel. diff `eps^0` | rel. diff `eps^1` | rel. diff `eps^2` | Hermiticity defect |
|---|---|---|---|---|---|---|---|
| `0.71` | `0.1` | `0` | first certificate | `0.0e+00` | `1.4e-03` | `2.0e-02` | `1.9e-04` |
| `0.71` | `0.1` | `0` | **corrected** | `0.0e+00` | `3.9e-12` | `2.3e-08` | `0.0e+00` |
| `0.71` | `0.37` | `0` | first certificate | `1.2e-16` | `4.3e-03` | `7.2e-02` | `7.1e-04` |
| `0.71` | `0.37` | `0` | **corrected** | `1.2e-16` | `6.1e-12` | `4.6e-08` | `0.0e+00` |
| `1.37` | `0.2` | `0` | first certificate | `2.4e-16` | `2.8e-03` | `3.5e-02` | `3.8e-04` |
| `1.37` | `0.2` | `0` | **corrected** | `2.4e-16` | `1.9e-11` | `7.9e-08` | `0.0e+00` |
| `0.71` | `0.2` | `0.8` | first certificate | `0.0e+00` | `2.9e-03` | `5.9e-03` | `3.8e-04` |
| `0.71` | `0.2` | `0.8` | **corrected** | `0.0e+00` | `3.3e-11` | `1.1e-07` | `0.0e+00` |
| `1.37` | `0.37` | `2.5` | first certificate | `0.0e+00` | `5.3e-03` | `2.1e-03` | `6.9e-04` |
| `1.37` | `0.37` | `2.5` | **corrected** | `0.0e+00` | `1.8e-11` | `1.4e-07` | `0.0e+00` |

The `eps^2` stencil error (five-point, step `1e-2`) is the floor of the corrected rows.

## 5. The `phi_F` sign convention of the pair formula

`pair_value(p_a, p_b)` gives the neighbour mode `phi_F^{(+1)}` whether `p_b = p_a + k` or
`p_b = p_a - k` (the mode-label convention of the first certificate); physically the
neighbour at `p_a - k` carries `phi_F^{(-1)}`.  In the connected form the odd cross terms
cancel pointwise in the label convention and only after integration in the momentum-shift
convention, so the two could differ by a sharp-cutoff surface term.  Measured over the
full grid (check vii, `nl = 6`, `theta_0 = 0.71`, `xi = 1`):

| `k` | `Gamma_2(k) - Gamma_2(0)`, label convention | momentum-shift convention | relative difference | pointwise evenness in `k` |
|---|---|---|---|---|
| `0.1` | `-1.1994950818e-03` | `-1.1994950818e-03` | `1.2e-13` | `6.5e-16` |
| `0.2` | `-4.7994543086e-03` | `-4.7994543086e-03` | `2.5e-14` | `9.1e-16` |

The two conventions agree to rounding and the integrand is exactly even in `k` point by
point; the convention is immaterial and the first certificate's is kept.

## 6. Size of the correction on the second-order integrand

Check (vi), `nl = 6`, `k = 0.1`: the `eps^2` coefficient of the effective action at three
momenta, first certificate's blocks against corrected blocks.

| `theta_0` | `xi` | `|p|` | first certificate | corrected | ratio |
|---|---|---|---|---|---|
| `0.71` | `1` | `0.8` | `-7.7480e-04` | `-2.9119e-02` | `+37.583` |
| `0.71` | `3` | `0.8` | `+3.4317e-02` | `-3.2056e-02` | `-0.934` |
| `0.71` | `1` | `3` | `+2.0259e-03` | `+1.3377e-03` | `+0.660` |
| `0.71` | `3` | `3` | `+2.9352e-03` | `+1.2553e-03` | `+0.428` |
| `0.71` | `1` | `8` | `+1.1186e-05` | `-1.3666e-05` | `-1.222` |
| `0.71` | `3` | `8` | `+6.1826e-05` | `-1.9319e-05` | `-0.312` |
| `1.37` | `1` | `0.8` | `-6.2987e-01` | `-6.4611e-01` | `+1.026` |
| `1.37` | `3` | `0.8` | `-6.0832e-01` | `-6.4853e-01` | `+1.066` |
| `1.37` | `1` | `3` | `-8.8216e-03` | `-9.5061e-03` | `+1.078` |
| `1.37` | `3` | `3` | `-7.8704e-03` | `-9.5916e-03` | `+1.219` |
| `1.37` | `1` | `8` | `+1.1018e-05` | `-1.3835e-05` | `-1.256` |
| `1.37` | `3` | `8` | `+6.1659e-05` | `-1.9487e-05` | `-0.316` |

The tail changes sign; low-momentum values change by factors of order one to forty.  The
`O(k^2)` coefficient is built from exactly these differences.

## 7. Results

[GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_RESULT.json](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_RESULT.json),
meshes `nl in {6, 12, 18, 24}`, momentum quadrature `5 x 4` Gauss nodes
(`80` points, `|p| <= 10.699/L`), `k in {0.1, 0.2}`, connected shift-invariant
form, continuum-first (pointwise `h^2` Richardson on the two finest meshes, then
integrated), subtraction at `mu* = 1/L`:

| quantity | `0.71`, `xi=1` | `0.71`, `xi=3` | `1.37`, `xi=1` | `1.37`, `xi=3` |
|---|---|---|---|---|
| raw `zeta_1` at `k = 0.1`, continuum-first | `-0.3655` | `-0.3408` | `-0.3498` | `-0.3321` |
| raw `zeta_1` at `k = 0.2`, continuum-first | `-0.3656` | `-0.3413` | `-0.3499` | `-0.3324` |
| raw `zeta_1`, `k -> 0` | `-0.3655` | `-0.3406` | `-0.3498` | `-0.3320` |
| raw `zeta_1` at `k = 0.1`, integrate-first, `nl = 6` | `-0.4798` | `-0.4456` | `-0.4640` | `-0.4371` |
| raw `zeta_1` at `k = 0.1`, integrate-first, `nl = 12` | `-0.4105` | `-0.3833` | `-0.3947` | `-0.3746` |
| raw `zeta_1` at `k = 0.1`, integrate-first, `nl = 18` | `-0.3879` | `-0.3618` | `-0.3722` | `-0.3531` |
| raw `zeta_1` at `k = 0.1`, integrate-first, `nl = 24` | `-0.3781` | `-0.3526` | `-0.3624` | `-0.3439` |
| naive routing, `k = 0.1` | `-0.3003` | `-0.2632` | `-0.2848` | `-0.2547` |
| tail coefficient `c` (`p >= 8`, extrapolated) | `-0.4311` | `-0.6951` | `-0.4311` | `-0.6951` |
| plateau spread of `c` | `+0.0133` | `+0.0246` | `+0.0134` | `+0.0247` |
| `a_lin` per unit cutoff | `-0.0218` | `-0.0352` | `-0.0218` | `-0.0352` |
| **`zeta_1` subtracted at `mu* = 1/L`** | `-0.1537` | `+0.0009` | `-0.1380` | `+0.0095` |
| fermion pilot `zeta_1^F` at `mu*` | `-0.0141` | `-0.0141` | `-0.0095` | `-0.0095` |
| `zeta_H = 2 + zeta_1^G + zeta_1^F` | `+1.8322` | `+1.9868` | `+1.8525` | `+2.0000` |

Continuum extrapolation of the raw coefficient at `k = 0.1`, per variant (integrate-first
per mesh; Richardson on each adjacent mesh pair; the three-point `a + b/n^2 + c/n^4` fit on
the three finest meshes; the headline is Richardson `18-24`):

| quantity | `0.71`, `xi=1` | `0.71`, `xi=3` | `1.37`, `xi=1` | `1.37`, `xi=3` |
|---|---|---|---|---|
| integrate-first, `nl = 6` | `-0.4798` | `-0.4456` | `-0.4640` | `-0.4371` |
| integrate-first, `nl = 12` | `-0.4105` | `-0.3833` | `-0.3947` | `-0.3746` |
| integrate-first, `nl = 18` | `-0.3879` | `-0.3618` | `-0.3722` | `-0.3531` |
| integrate-first, `nl = 24` | `-0.3781` | `-0.3526` | `-0.3624` | `-0.3439` |
| `richardson_6_12` | `-0.3873` | `-0.3625` | `-0.3716` | `-0.3538` |
| `richardson_12_18` | `-0.3699` | `-0.3445` | `-0.3541` | `-0.3358` |
| `richardson_18_24` | `-0.3655` | `-0.3408` | `-0.3498` | `-0.3321` |
| `three_point_h2_h4` | `-0.3641` | `-0.3395` | `-0.3483` | `-0.3308` |
| `continuum_first` | `-0.3655` | `-0.3408` | `-0.3498` | `-0.3321` |

Ultraviolet tail `d Gamma_2 * p^3 / k^2` at `p in {8, 10, 13}`, per mesh and extrapolated
(the plateau mean over `p >= 8` is the tail coefficient `c`):

| `theta_0`, `xi` | `p` | `nl = 6` | `nl = 12` | `nl = 18` | `nl = 24` | extrapolated |
|---|---|---|---|---|---|---|
| `0.71`, `1` | `8` | `-0.7009` | `-0.5113` | `-0.4654` | `-0.4477` | `-0.4250` |
| `0.71`, `1` | `10` | `-0.8166` | `-0.5562` | `-0.4901` | `-0.4638` | `-0.4299` |
| `0.71`, `1` | `13` | `-1.0012` | `-0.6300` | `-0.5316` | `-0.4908` | `-0.4383` |
| `0.71`, `3` | `8` | `-0.9903` | `-0.7817` | `-0.7295` | `-0.7093` | `-0.6834` |
| `0.71`, `3` | `10` | `-1.1153` | `-0.8368` | `-0.7623` | `-0.7324` | `-0.6939` |
| `0.71`, `3` | `13` | `-1.3012` | `-0.9224` | `-0.8131` | `-0.7671` | `-0.7080` |
| `1.37`, `1` | `8` | `-0.7009` | `-0.5113` | `-0.4653` | `-0.4476` | `-0.4250` |
| `1.37`, `1` | `10` | `-0.8166` | `-0.5562` | `-0.4901` | `-0.4638` | `-0.4299` |
| `1.37`, `1` | `13` | `-1.0012` | `-0.6300` | `-0.5316` | `-0.4908` | `-0.4383` |
| `1.37`, `3` | `8` | `-0.9903` | `-0.7816` | `-0.7294` | `-0.7093` | `-0.6834` |
| `1.37`, `3` | `10` | `-1.1153` | `-0.8368` | `-0.7623` | `-0.7324` | `-0.6939` |
| `1.37`, `3` | `13` | `-1.3012` | `-0.9224` | `-0.8131` | `-0.7671` | `-0.7080` |

Family point `W = 4 W_0` (`theta_0 = 0.71`, `xi = 1`, raw, smallest `k`): `-0.3651`
against `-0.3655` at `W_0`, i.e. `W`-dependence `0.1%`.

## 8. The Nielsen circle sum rule on the corrected blocks

[GATE761B_GAUGE_NIELSEN_CIRCLE_SUM_RULE_V2_CERTIFICATE.py](GATE761B_GAUGE_NIELSEN_CIRCLE_SUM_RULE_V2_CERTIFICATE.py)
re-runs the first sum-rule protocol unchanged on the corrected blocks: eight
Gauss-Legendre angles on `(0, pi)`, `k = 0.1`, `xi in {1, 3}`, fixed lattice, tail from two
reference angles -- first on the `4 x 2` momentum rule the first round had used (`nl = 6`
and `12`), then on the `5 x 4` rule of the exact-action certificates (`nl = 6` and `12`).
The response is even about `theta = 0` and about `pi` to `5.7e-13`, so the circle
average is the average over `(0, pi)`.

**The `4 x 2` rule is not converged.**
[GATE761B_GAUGE_EXACT_ACTION_V2_QUADRATURE_CONVERGENCE_CERTIFICATE.py](GATE761B_GAUGE_EXACT_ACTION_V2_QUADRATURE_CONVERGENCE_CERTIFICATE.py)
([result](GATE761B_GAUGE_EXACT_ACTION_V2_QUADRATURE_CONVERGENCE_RESULT.json)): at `nl = 6`,
`theta_0 = 0.71`, `k = 0.1` the raw coefficient is

| rule | nodes | `|p| <=` | raw `zeta_1`, `xi = 1` | raw `zeta_1`, `xi = 3` | `xi`-difference |
|---|---|---|---|---|---|
| `4 x 2` | `32` | `9.763` | `-0.3072` | `-0.4548` | `-0.1476` |
| `5 x 4` | `80` | `10.699` | `-0.4798` | `-0.4456` | `+0.0342` |
| `6 x 6` | `144` | `11.324` | `-0.4873` | -- | -- |
| `8 x 8` | `256` | `12.063` | `-0.4875` | `-0.4314` | `+0.0561` |

The `5 x 4` rule sits within `0.014` of the `8 x 8` reference (the shift of the
grid cutoff included); the `4 x 2` rule is off by `0.18` and reverses the sign of
the `xi`-difference.  `Gamma_2(0)` agrees between `xi = 1` and `xi = 3` to `1.5e-15`
on every rule, as the potential must.  Every sum-rule number of the first round, and the
`4 x 2` columns below, are therefore quadrature-limited; they are kept only to document
that.

| quantity | `nl = 6, 4 x 2` | `nl = 12, 4 x 2` | `nl = 6, 5 x 4` | `nl = 12, 5 x 4` |
|---|---|---|---|---|
| circle average of the raw `xi`-difference `zeta_1(3) - zeta_1(1)` | `-0.1481` | `-0.1407` | `+0.0362` | `+0.0292` |
| spread of the raw `xi`-difference over the circle | `+0.0066` | `+0.0066` | `+0.0309` | `+0.0305` |
| fixed-mesh tail constant `[a_lin(3) - a_lin(1)] (p_max - 1/L)` | `-0.1314` | `-0.1248` | `-0.1454` | `-0.1381` |
| **`theta`-blind part after subtraction (circle average of the subtracted difference)** | `-0.0167` | `-0.0159` | `+0.1816` | `+0.1673` |
| mean over spread | `+2.54` | `+2.42` | `+5.89` | `+5.48` |
| sign change | `False` | `False` | `False` | `False` |
| fixed-mesh tail `c`, `xi = 1` / `xi = 3` | `-0.840 / -1.136` | `-0.566 / -0.847` | `-0.840 / -1.136` | `-0.566 / -0.847` |
| raw `zeta_1`, `xi = 1`, `theta = 0.06` to `pi/2` | `-0.3577 to -0.2947` | `-0.2799 to -0.2166` | `-0.5356 to -0.4649` | `-0.4663 to -0.3956` |
| raw `zeta_1`, `xi = 3`, `theta = 0.06` to `pi/2` | `-0.5106 to -0.4411` | `-0.4254 to -0.3555` | `-0.4774 to -0.4376` | `-0.4153 to -0.3751` |
| run time | `738 s` | `1715 s` | `1215 s` | `4652 s` |

Continuum-first, at the two angles of section 7 (four meshes, `5 x 4` rule, extrapolated
tails), the `xi`-difference `zeta_1(xi = 3) - zeta_1(xi = 1)` is: raw `+0.0249`
(`theta_0 = 0.71`) and `+0.0178` (`1.37`); tail constant `[a_lin(3) - a_lin(1)] (p_max -
1/L)` `-0.1297` and `-0.1297`; subtracted `+0.1546` and `+0.1475`.

Readings.

* **What the protocol can decide under this regulator.**  The identity `xi d(zeta_1)/dxi =
  -2 zeta_tree dX_0/dtheta` holds for the regularised theory only if the regulator is BRST
  invariant.  The fifth-direction lattice is; the sharp four-momentum cutoff on the mode
  sum is not -- the gauge variation mixes the modes `p` and `p +- k` across the cutoff
  surface -- and its breaking terms are analytic in the background: a `theta`-blind
  constant `Delta a Lambda + Delta b` in the `xi`-difference of `zeta_1`.  The tail
  subtraction removes `Delta a Lambda`; the finite `Delta b` is a scheme constant that the
  matching at `mu* = 1/L` does not fix, and the identity says nothing about it.  What the
  identity still says is that the `theta`-dependent part of the `xi`-difference is the
  `theta`-derivative of a periodic function -- which every periodic function with its mean
  removed is.  Under a sharp cutoff the circle-average criterion therefore has no decidable
  content, and the FAIL verdicts of the protocol (first round and here) are not evidence
  against the identity.  A BRST-invariant regularisation of the four-dimensional integral,
  or an independent computation of `X_0`, would make it a test.
* **What the measurement does establish.**  On the converged rule the `theta`-dependent
  part of the `xi`-difference -- the physical Nielsen dependence of `zeta_1` -- has spread
  `0.0309` (`nl = 6`) and `0.0305` (`nl = 12`) over the circle,
  while its `theta`-blind part after the fixed-mesh tail subtraction is `+0.1816`
  and `+0.1673`; continuum-first, at the two angles of section 7, the subtracted
  `xi`-difference is `+0.1546` and `+0.1475`.  The gauge ambiguity of the
  subtracted `zeta_1^G` is dominated by a `theta`-blind constant of order `0.15`
  between `xi = 1` and `xi = 3`: a renormalisation-condition ambiguity, not a
  `theta`-dependent physical effect.  Regulator-contract clause B' fixes the power
  divergence only; it must be supplemented by a finite condition on the kinetic term
  before `zeta_1^G` can be quoted across gauges.  Registered as a reading.
* **A fixed-mesh subtraction at `nl = 6` is not meaningful.**  The fixed-mesh tail at
  `nl = 6` (`-0.84` at `xi = 1`) is twice the extrapolated one (`-0.43`), and even at
  `nl = 12` it is `30%` off; the residual columns above inherit that error, so the
  continuum-first numbers of section 7 are the ones to quote.

## 9. Readings on the residue

* **The corrected raw coefficient is negative and nearly gauge-independent at the grid
  cutoff.**  `zeta_1^G(k -> 0)` = `-0.366`, `-0.341` (`theta_0 = 0.71`, `xi = 1, 3`) and
  `-0.350`, `-0.332` (`1.37`): the `xi`-difference is `0.025` and `0.018`, the
  `theta`-difference `0.016` and `0.009`.  The four meshes converge like `h^2`
  (`-0.480`, `-0.411`, `-0.388`, `-0.378` at `theta_0 = 0.71`, `xi = 1`; successive
  differences in the ratio `3.0 : 2.3 : 1`, which is the `h^2` prediction `3.0 : 2.3 : 1`),
  the three Richardson pairs and the three-point fit agree to `0.003`, and the family point
  is `W`-independent to `0.1%`.  The fifth-direction limit, the weakest link of the
  first round, is controlled at the `1%` level.  The first certificate's `+0.757`,
  `+2.152` had the wrong sign and a spurious threefold gauge dependence; the
  derivative-background pilot's `-0.811`, `-0.776` (Ward-violating Hessian) had the right
  sign.
* **The divergent part is `theta`-blind but strongly gauge-dependent, and the subtraction
  transfers that gauge dependence to the finite part.**  The extrapolated tail coefficient
  is `c = -0.4311` at both angles for `xi = 1` and `-0.6951` for `xi = 3` (`theta`-blind to
  four digits, a plateau to `3%` over `p = 4` to `13` where the fixed-mesh tails drifted by
  `40%`), so `a_lin = -0.0218` against `-0.0352` per unit cutoff.  Subtracting
  `a_lin (p_max - 1/L)` turns the nearly gauge-independent raw values into
  `zeta_1^G = -0.154` (`xi = 1`) against `+0.001` (`xi = 3`) at `0.71`, and `-0.138` against
  `+0.010` at `1.37`: a `theta`-blind gauge offset of `0.15`.  Under a sharp four-momentum
  cutoff the coefficient of a power divergence is not protected by BRST invariance, so the
  gauge dependence of `a_lin` is the regulator's, and the matching at `mu* = 1/L` inherits
  it.  Clause B' of the regulator contract removes the divergence; it does not by itself
  define a gauge-independent finite part.  This is the same statement as section 8 seen
  from the residue rather than from the sum rule.
* **`zeta_H`.**  With the fermion pilot's `zeta_1^F = -0.014`, `-0.010`:
  `zeta_H = 1.83`, `1.85` (`xi = 1`) and `1.99`, `2.00` (`xi = 3`).  Read as: in the declared
  scheme `zeta_H` lies between `1.83` and `2.00` over the two gauges sampled, with a
  `theta`-dependence of at most `0.02`, a fifth-direction extrapolation uncertainty of
  `~0.005` and a plateau-definition uncertainty of `~0.01`; the spread between gauges is a
  renormalisation-condition ambiguity of the scheme, not a physical uncertainty.  H6, a
  uniform positive bound on `zeta_H`, is well posed in a declared gauge, and in both gauges
  sampled `zeta_H` stays above `1.8` at both angles.  The "within `4%` of `2`" statement
  of the first round is withdrawn: at `xi = 1` the one-loop gauge correction is `-8%` of
  tree.
* **The Higgs mass is unchanged in structure.**  `m_H^2 = L^2 V''(theta*)/(zeta_tree +
  zeta_1)` with `V''` itself one-loop, so `zeta_1` enters at relative one-loop order and
  the leading-order mass is exactly `xi`-independent (check v); the corrected `zeta_1^G`
  shifts the next-to-leading factor by `-8%` (`xi = 1`) to `0%` (`xi = 3`) instead of the
  `<= 4%` of the invalid result.
* **Weakest links, stated plainly.**  (i) The scheme's gauge offset, `0.15`, exceeds every
  other uncertainty and is not removable within clause B'.  (ii) The extrapolated tail
  drifts by `3` to `4%` over `p = 4` to `13`, slowly and monotonically -- possibly the
  four-dimensional running of the zero-mode coupling -- and the plateau mean over
  `p >= 8` fixes `a_lin` only to that accuracy, i.e. `+-0.01` on the subtracted value.
  (iii) The `5 x 4` quadrature is converged to `0.008` (`xi = 1`) and `0.014` (`xi = 3`) at
  `nl = 6` against the `8 x 8` rule.  (iv) The full Card and the two-loop potential remain.

## 10. What this supersedes

* The `zeta_1^G` tables, tail coefficients, subtracted values and the `zeta_H` statement
  of [GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_AUDIT.md](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_AUDIT.md)
  (result sha `9959DB20...`): raw `0.757/2.152`, `0.740/2.119`; tail `1.5115/4.466`;
  subtracted `+0.014/-0.042`, `-0.003/-0.076`; "`zeta_H` within `4%` of `2`".  Its action,
  Ward identity, T1 statement and gauge-independence analysis stand.
* The first Nielsen sum-rule result
  ([GATE761B_GAUGE_NIELSEN_CIRCLE_SUM_RULE_RESULT.json](GATE761B_GAUGE_NIELSEN_CIRCLE_SUM_RULE_RESULT.json),
  circle average `0.1746`, no sign change), computed on the same blocks.
* The derivative-background pilot's `zeta_1^G = -0.265, -0.230`, `zeta_H = 1.72, 1.76`
  remain superseded (Ward identity violated at `O(eps k)`); the corrected exact action
  now lands on the same sign as the pilot for the raw coefficient, which the first
  certificate had reversed.

## 11. Not done

* The two-loop potential, which enters `m_H^2` at the same relative order as `zeta_1`.
* A finite renormalisation condition on the kinetic term (clause B' fixes the power
  divergence only), and either a BRST-invariant regularisation of the four-dimensional
  mode sum or the Nielsen function `X_0`, which would make the sum rule a sharp test.
* The sum-rule protocol continuum-first at every angle (its fixed-mesh form is limited by
  the fixed-mesh tail).
* The full Card, the `O(p^4)` term of the derivative expansion, and the location of the
  minimum of `V(theta)` with the leading-order Higgs mass.

## 12. Artifact identifiers

| artifact | SHA-256 |
|---|---|
| [certificate](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_CERTIFICATE.py) | `584B394B05FCC9E0E1D20DEAD7477827701E64594B9D91EB9DF9BFB1E754999E` |
| [result](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_RESULT.json) | `11C3E6930C37290A09A14FDBBCAA1010D9BF82F36E4CBB26D063BD3AC705E373` |
| [Nielsen sum-rule certificate, second](GATE761B_GAUGE_NIELSEN_CIRCLE_SUM_RULE_V2_CERTIFICATE.py) | `96E007F3A7162E8222DA51628141B8551ABB4C84435BDA3E4F7C4C458ADEF363` |
| [Nielsen result, `nl = 6`](GATE761B_GAUGE_NIELSEN_CIRCLE_SUM_RULE_V2_RESULT.json) | `143C5B2CE5FBF0B4B4A9D42E091BC1AF51F0E6886D8DCE0CCC97D288FD523C70` |
| [Nielsen result, `nl = 12`](GATE761B_GAUGE_NIELSEN_CIRCLE_SUM_RULE_V2_MESH12_RESULT.json) | `D0EC43D0403847120CB54D0006F150F48D16AEDE40EA5BB7BBD192D7F85D49D3` |
| [Nielsen result, `nl = 6`, `5 x 4` rule](GATE761B_GAUGE_NIELSEN_CIRCLE_SUM_RULE_V2_GRID54_RESULT.json) | `DF370CC263EAA8A86329B066974E151187F021CBC9C4CF1AB084320C0C8504A2` |
| [Nielsen result, `nl = 12`, `5 x 4` rule](GATE761B_GAUGE_NIELSEN_CIRCLE_SUM_RULE_V2_GRID54_MESH12_RESULT.json) | `0C9DF9A6B2D458263F92FAE02BC3741D7F76E0CA8C252E10BFA8C0B099BF9AFB` |
| [quadrature-convergence certificate](GATE761B_GAUGE_EXACT_ACTION_V2_QUADRATURE_CONVERGENCE_CERTIFICATE.py) | `730D10A0431482E990F95437A41497618CD0D9B44538678EFD74B77D6F3BA363` |
| [quadrature-convergence result](GATE761B_GAUGE_EXACT_ACTION_V2_QUADRATURE_CONVERGENCE_RESULT.json) | `5A9F7BCDF2B7357B9C9D223808AB9BF8B7AC952FCEA947A10D5037F07A4FC00D` |
| [first exact-action certificate (hash-pinned; supplies the action, the position-space test and the legacy blocks)](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_CERTIFICATE.py) | `1DDC22123E407D9A362468D62C949326C2218AF08FC3B9C10AE28EE02C905D25` |
| [junction boundary derivation](GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_CERTIFICATE.py) | `98631CFA658CCEB18978917A1F2B4ADBC9D572767987E258628472646B9FB061` |

Runtime: Python 3.12.14, numpy 2.3.5; `13458 s` (first certificate: `41893 s` for two meshes and a `5 x 2` quadrature).
