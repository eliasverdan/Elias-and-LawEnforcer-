# Gate 761B neutral residual-strip double-zero audit

Date: 2026-09-02  
Status: **NONCANONICAL, DECISIVE STRUCTURAL FINDING; zero existence was
conditional on one explicitly stated lemma, which the later realness-lemma
certificate proves (see the addendum in section 10)**  
Result:
`PASS_NINE_WILSON_PI_TWIN_BLOCK_SIGN_CHANGES__ZERO_EXISTENCE_CONDITIONAL_ON_REALNESS_LEMMA`  
Companions:
`GATE761B_NEUTRAL_RESIDUAL_STRIP_DOUBLE_ZERO_CERTIFICATE.py` and
`GATE761B_NEUTRAL_RESIDUAL_STRIP_DOUBLE_ZERO_RESULT.json`  
Canonical/frozen files changed: none.  No coefficient, cell, threshold or
Card entry is changed and no atlas is rerun.

## 1. Hard verdict

The nine unresolved compact `q`-strips of the corrected neutral atlas are not
interval-dependency artefacts.  They contain touching zeros of the neutral
characteristic.

1. **Exact arithmetic on frozen data.**  All sixteen frozen midpoint jets of
   the correlated-`q` pilot satisfy `f f''/f'^2 = 1/2` to within `0.07` of the
   double-root order two, every midpoint value is positive, and the two
   sibling leaves of each strip imply the same root to within `4e-5`.  A
   positive function whose quadratic Taylor data point to a common root on
   both sides is touching zero, not crossing it.  This is why the earlier
   Pfaffian sign-change scans and the interval atlas could not see the zeros.

2. **Rigorous structural layer at the Wilson endpoints.**  With the exact
   Wilson rotation at `theta = pi` (`cos(pi/2) = 0`, `sin(pi/2) = 1`) the native
   `24 x 24` block is exactly block diagonal; a twin `6 x 6` summand `A` and its
   partner `B = -A^T S`, `S = diag(1,1,1,-1,-1,-1)`, appear, so the native
   determinant carries `-det(A)^2`.  The outward complete-pivot disc
   enclosure of `det A` at the two frozen `q`-endpoints of **every one of the
   nine strips** excludes zero with **opposite certified real signs**.  At
   `theta = 0` the analogous exact decomposition holds with `B = S A^T S`;
   strips 7--9 again show certified opposite signs, strips 1--6 certified
   equal signs.

3. **Conditional theorem.**  If `det A(q)^2` is real along the strip
   (Lemma L below), then `det A` vanishes at some `q` inside each open strip,
   hence the neutral characteristic `det X_24` vanishes there, with a kernel of
   dimension at least two and a zero of order at least two: nine zeros on the
   `theta = pi` boundary, and three more on the `theta = 0` boundary for
   strips 7--9.

4. **Lemma L is not proved.**  It is verified numerically to at most
   `7.0e-13` relative imaginary part at 33 points per strip and endpoint, and
   it is expected from the self-adjoint Euclidean boundary problem, but no
   matrix-level identity was exhibited.  The verdict therefore says
   CONDITIONAL, and no canonical status changes.

Interior Wilson angles are sampled only and prove nothing: strips 4--6 are
positive near-miss valleys, strips 1--3 have no interior dip at all, and
strips 7--9 dip to the binary64 noise floor at every sampled angle.

## 2. Frozen inputs and preregistration

The certificate pins by SHA-256 the reviewed native interval core, the
neutral and parent engines, the synthetic Card, the exact nine-strip atlas of
the native third-chart result, the hardened scalar-characteristic pilot and
the correlated-`q` jet result.  The nine `q`-intervals tested are the connected
residual strips stored in the atlas; their endpoints were fixed by the earlier
interval failures, not by any determinant value computed here.  The twin
block indices, the two exact Wilson endpoints, the disc-elimination routine
(the reviewed complete-pivot routine of the scalar pilot) and every tolerance
were fixed before the endpoint discs were evaluated.

## 3. Exact decomposition at the Wilson endpoints

Row/column labels are `half:species family`, with half `A`/`B` the two
bipartite halves and species `nu_hL`, `N_hR`, `L_lR`, `N_lL`.

At `theta = pi` the native block splits exactly into

- a `2 x 2` block on `{A:L_lR2, A:N_lL2}`;
- a `4 x 4` block on `{A:N_hR2, A:N_hR3, B:N_hR2, B:N_hR3}`;
- a `6 x 6` block on `{A:N_hR1, A:L_lR1, A:L_lR3, A:N_lL1, A:N_lL3, B:N_hR1}`;
- the twin block `A` with rows `{A:nu_hL1..3, B:L_lR1..3}` and columns
  `{B:nu_hL1..3, B:N_lL1..3}`; and
- its partner `B` in the transposed position, `B = -A^T S`.

At `theta = 0` the split is into three `4 x 4` blocks on `{N_hR1, N_lL1}`,
`{N_hR2, N_hR3}`, `{N_lL2, N_lL3}` (both halves each), the twin block `A_0`
with rows `{A:nu_hL1..3, B:L_lR1..3}` and columns `{A:L_lR1..3, B:nu_hL1..3}`,
and its partner `B_0 = S A_0^T S`.

The certificate verifies at every endpoint that all off-block centres are
exactly `0.0`, that the off-block radii are formal guards below `1e-300`, that
the exact-endpoint ball lies inside the reviewed core's enclosure on a
`theta` interval of half-width `1e-12` around the endpoint, and that the twin
identity holds to relative `1e-18` or better.  The exactness of the zeros is
structural: the endpoint Wilson rotation has entries `0` and `+-1`, and the
Card's neutral couplings (`M_neutral6`, `Z_neutral6`, `lambda_ell`, the
Hermitian boundary kinetic forms) connect only the listed flavours.

## 4. Certified endpoint discs

`det A` at `theta = pi`; centre real part and outward radius from the disc
elimination; certified sign; and the sampled bisection root (diagnostic only).

| strip | `q` interval | `det A(q_0)` | `det A(q_1)` | radii at most | signs | diagnostic root |
|---:|---|---:|---:|---:|:---:|---:|
| 1 | `[0.1233984375, 0.131181640625]` | `-6.4751e-09` | `+1.4976e-09` | `2.9e-19` | `- +` | `0.1292483` |
| 2 | `[0.15453125, 0.1584228515625]` | `+1.0906e-09` | `-3.6922e-10` | `1.3e-19` | `+ -` | `0.1573638` |
| 3 | `[0.1662060546875, 0.1739892578125]` | `-1.4818e-09` | `+3.0491e-09` | `3.0e-19` | `- +` | `0.1704353` |
| 4 | `[4.598740234375, 4.614306640625]` | `+1.7145` | `-2.4213` | `3.7e-09` | `+ -` | `4.6050238` |
| 5 | `[4.8439111328125, 4.8594775390625]` | `-1.3509` | `+3.8128` | `7.5e-09` | `- +` | `4.8481804` |
| 6 | `[5.2486376953125, 5.268095703125]` | `+15.541` | `-28.911` | `7.2e-08` | `+ -` | `5.2559640` |
| 7 | `[6.240996093750001, 6.2448876953125]` | `-304.09` | `+512.60` | `8.3e-06` | `- +` | `6.2424583` |
| 8 | `[6.902568359375, 6.9064599609375]` | `+3263.6` | `-3558.2` | `7.1e-05` | `+ -` | `6.9044262` |
| 9 | `[7.0232080078125, 7.027099609375]` | `-12754.0` | `+2666.3` | `1.1e-04` | `- +` | `7.0264589` |

`det A_0` at `theta = 0`: strip 7 `+1.1404e+05 -> -3.2134e+05` (root
`6.2420202`), strip 8 `-5.6972e+05 -> +6.8280e+05` (root `6.9043298`), strip 9
`+1.9925e+06 -> -4.5831e+05` (root `7.0264034`); strips 1--6 have certified
equal positive signs at both `theta = 0` endpoints, so no zero is claimed
there.  Every disc excludes zero, every real part excludes zero, and every
imaginary centre is compatible with zero within the radius.

## 5. Lemma L: what is and is not established

**Lemma L.**  For each strip and endpoint angle, `det A(q, theta_end)^2` is
real for every `q` in the strip.

Under L the argument is elementary.  `g(q) = det A(q)^2` is real and
continuous with `g(q_0) > 0` and `g(q_1) > 0` (the endpoint values are certified
real and nonzero).  If `g` stayed positive, `det A` would be a continuous
nonvanishing real function with opposite signs at the endpoints, which is
impossible; hence `g`, and therefore `det A`, vanishes inside the open strip.
Since the native determinant carries `det(A)^2` as an exact factor at the
endpoint angle, the neutral characteristic has a zero of order at least two
there, with a two-dimensional kernel because `A` and `B` are singular
together.

L is expected: at a real Euclidean momentum with Hermitian Card data and a
real Wilson rotation the matching problem is self-adjoint, and its
Evans-type determinant should be real up to a constant phase.  The full
`48 x 48` Pfaffian is indeed real to `1e-16` at random points.  But no
constant conjugation symmetry of the stored `24 x 24` block, of the twin block
or of the `48 x 48` Nambu matrix could be exhibited (the twin block is not
similar to a real matrix and admits no constant pseudo-Hermitian metric), so
L stands as the one analytic obligation of this audit.  A proof of L, or an
equivalent matrix identity `conj(A_48) = W A_48 W^T` with `det W = 1`, would
promote the conditional theorem to an unconditional one.

## 6. Double-root signature of the frozen jets

From the frozen correlated-`q` result, exact rational arithmetic on the stored
binary64 centres gives `n = 1/(1 - f f''/f'^2)` and the implied root
`q_m - n f/f'`:

| strip | leaf | `n` (46+2 / 44+4) | implied roots | spread |
|---:|---|---|---|---:|
| 6 | left, right | `2.040`, `2.001` | `5.258418`, `5.258378` | `4.0e-5` |
| 7 | left, right | `2.002`, `1.942` | `6.242020`, `6.242048` | `2.8e-5` |
| 8 | left, right | `2.064`, `2.015` | `6.904350`, `6.904331` | `1.9e-5` |
| 9 | left, right | `1.968`, `1.996` | `7.026385`, `7.026403` | `1.8e-5` |

The implied roots coincide with the `theta = 0` bisection roots of strips 7--9
above and with the sampled dips of strip 6 at its cell angle.  This table is
exact arithmetic on frozen numbers; it is not a proof of a zero.

## 7. Sampled interior diagnostics (not proof)

| strips | behaviour at `theta = pi/4, pi/2, 3pi/4` |
|---|---|
| 1--3 | no interior dip: the minimum of `log|det|` sits at the strip edge and the smallest singular value stays near `0.05`; the only zeros found are on `theta = pi` |
| 4--6 | positive near-miss valley: smallest singular value `6e-5 -> 1e-5 -> 3e-6` as `theta` grows toward `pi`, second smallest far above it, determinant positive; consistent with a complex-conjugate pair of roots pinching onto the real axis exactly at `theta = pi` |
| 7--9 | dips to the binary64 noise floor at every sampled angle with the second singular value at `1e-7`--`1e-8`; consistent with double-zero curves crossing the whole Wilson interval, which binary64 cannot confirm or refute |

## 8. Consequences for the neutral kill test

1. The compact neutral zero-exclusion theorem the atlas was built to prove is
   false for the frozen synthetic Card on the `theta = pi` boundary,
   conditional on L.  No refinement of cells, charts or pivots can certify the
   nine strips, because they contain zeros.
2. The spectral gate of the assembly protocol, "no unexpected zero for
   `x > 0` plus a certified IR factorization", is violated at positive
   momentum unless the Minkowski/normalizability classification shows these
   zeros are not unwanted states.  The remaining-dynamics ledger's stop clause
   for the present Card therefore becomes active pending that classification.
   The Card is the synthetic engine-validation fixture, so this is a
   statement about that fixture and about the method, not about a physical
   Card.
3. The next computation is classification, not refinement: prove L; identify
   the `theta = pi` kernel, whose support lies in the Wilson-swapped
   `nu_hL`/`L_lR`/`N_lL` sector; and settle whether strips 7--9 are zero curves
   for every Wilson angle, which needs either an exact structural argument or
   arithmetic beyond binary64.

## 9. Hygiene and provenance

No fit, no threshold change, no coefficient change, no atlas rerun, sampling
never used as proof, and the conditional step labelled in the result code.
Runtime: Python 3.12.13, numpy 2.3.5, vendored mpmath 1.3.0 at 50 interval
digits.

| file | SHA-256 |
|---|---|
| `GATE761B_NEUTRAL_RESIDUAL_STRIP_DOUBLE_ZERO_CERTIFICATE.py` | `474F8BECFFA4B3FFD4DDD6F18A2BD112A2E592F5882DD629EF889ADBEBF62763` |
| `GATE761B_NEUTRAL_RESIDUAL_STRIP_DOUBLE_ZERO_RESULT.json` | `3AE51DAAF287E56EBD57481F04D3549AA910D520C89BB3F8EE831F77DADBA64E` |
| pinned scalar pilot certificate | `2C7ED717ED8FB635EC378B6D5091D9E7FB1625FB3ED0C77B4C6068556BD0B40A` |
| pinned scalar pilot result | `A3ECBF02CAB328A902646FB731EE92538F24BC9365657B0A2ED5CEDBF7AC8164` |
| pinned correlated-`q` jet result | `6F5AB2375538C75CE8E9BE68720781425AE3C4F527C3B9B26EC18F77056D3DE0` |
| pinned native third-chart atlas result | `26AFB708AD67E9C5B7FDBD735ADDEF59547CC83F69141487BECE098C8722D30E` |

The audit's own hash is intentionally not embedded in itself.

## 10. Addendum (2026-09-02, later): Lemma L discharged

`GATE761B_NEUTRAL_TWIN_BLOCK_REALNESS_LEMMA_CERTIFICATE.py` proves Lemma L by
an exact factorization of the twin block,
`A^T = diag(D_nu, D_ch) * (signed Hermitian pencil)`, whose three determinant
factors are all real (Dirichlet blocks `Hermitian x real`, Hermitian edge
responses by per-family unimodularity, and a signed Hermitian second factor).
The nine `theta = pi` zeros and the three `theta = 0` zeros are therefore
**unconditional**.  Their classification (eigenvalue crossings of the
long-edge lepton junction response; spacelike poles; normalizable; unwanted
state) is in `GATE761B_NEUTRAL_WILSON_ENDPOINT_ZERO_CLASSIFICATION_AUDIT.md`,
which also certifies real zeros of the charged characteristic.  The interior
of the strips is settled at 40 digits in
`GATE761B_NEUTRAL_RESIDUAL_STRIP_INTERIOR_40DIGIT_AUDIT.md`.  This certificate,
its result and their hashes are unchanged; the later certificates pin them.
