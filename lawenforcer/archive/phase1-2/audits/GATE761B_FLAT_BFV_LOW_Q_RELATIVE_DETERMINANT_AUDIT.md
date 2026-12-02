# Gate 761B free-flat BFV low-`q` relative-determinant audit

Date: 2026-09-01  
Status: **noncanonical pointwise fixed-angle low-`q` Gaussian log-magnitude pass; stratified residual scalar open**  
Canonical/frozen files changed: none  
Decision code: `761B-K0-LOW-Q-LOGDETERMINANT-PASS__STRATIFIED-RESIDUAL-SCALAR-OPEN`

## 1. Hard verdict

For the present free, flat, `K=0` Route-H gauge block, fix the two Wilson
angles first.  The continuum one-loop **logarithm** of their relative
determinant then has an integrable four-dimensional radial endpoint at
`q=0`.

For two fixed angles with the same residual nullities,

\[
 \mathcal W(q;\theta,\phi)=C_{\theta\phi}+O(q^2).
 \tag{1}
\]

For one enhanced and one generic angle,

\[
 \mathcal W(q;\theta_{\rm enh},\phi_{\rm gen})
   =9\log q+C_{eg}+O(q^2),
 \tag{2}
\]

with the sign reversed when the reference order is reversed.  Hence in both
orders

\[
 \int_0^\epsilon dq\,q^3|\mathcal W(q;\theta,\phi)|<\infty.
 \tag{3}
\]

This closes the free-flat **Gaussian log-magnitude** low-momentum tail.  It
does not construct the scalar residual BV/Haar/collective-coordinate
pushforward at `q=0`.  The latter remains necessary because the stabilizer
and Higgs residual spaces change rank at the enhancement points.

| target | verdict |
|---|---|
| fixed generic/generic pair | **PASS**, bounded at `q=0` |
| fixed enhanced/enhanced pair | **PASS**, bounded at `q=0` |
| fixed generic/enhanced pair | **PASS for the radial log determinant**, only an integrable `+/-9 log q` threshold |
| physical one-form versus scalar-dual zero powers | **PASS**, their difference is the constant index eight and cancels in every relative comparison in this family |
| joint uniform theorem as both `q->0` and `theta->pi Z` | **NOT CLAIMED** |
| raw exponentiated determinant ratio as a new measure | **NOT CLAIMED**; it behaves as `q^(+/-9)` and depends on which angle is the reference |
| stratified residual BV/Haar scalar | **OPEN** |
| full non-Abelian Wilson potential | **OPEN** |

No observation, fitted coefficient or new continuous parameter enters this
result.

## 2. The determinant and its actual weights

At positive Euclidean four-momentum the already declared free-flat BFV
combination is

\[
 \begin{split}
 \mathcal W(q;\theta,\phi)={}&{3\over2}
     \log {\det(\mathcal L_T(\theta)+q^2)
                  \over\det(\mathcal L_T(\phi)+q^2)}\\
 &+{1\over2}
     \log {\det(\mathcal L_C(\theta)+q^2)
                  \over\det(\mathcal L_C(\phi)+q^2)}
 -{1\over2}
     \log {\det(\mathcal L_0(\theta)+q^2)
                  \over\det(\mathcal L_0(\phi)+q^2)} .
 \end{split}                                                \tag{4}
\]

The three sectors and their physical zero-mode counts are:

| sector | weight in (4) | generic nullity | enhanced nullity | jump |
|---|---:|---:|---:|---:|
| transverse `A_mu` | `3/2` | `h0=9` | `h0=12` | `+3` |
| physical one-form `A5` (positive coexact modes plus `h1` harmonics) | `1/2` | `h1=1` | `h1=4` | `+3` |
| ghost plus retained-`B` reduction | `-1/2` | `h0=9` | `h0=12` | `+3` |

The colour octet contributes eight of the `h0` modes on both strata and
therefore causes no rank jump.  The jump is precisely the electroweak
three-ghost/three-angular-Higgs triplet found in the q=0 cochain audit.

If a nonnegative operator has nullity `h`, then

\[
 \det(\mathcal L+q^2)=q^{2h}\det{}'(\mathcal L)\,[1+O(q^2)].
 \tag{5}
\]

For a generic/enhanced comparison, inserting the three jumps into (4) gives

\[
 {3\over2}(3)+{1\over2}(3)-{1\over2}(3)={9\over2}
 \tag{6}
\]

powers of `log(q^2)`, or exactly `9 log q`.  Notice that the coexact and
ghost thresholds cancel one another; the remaining coefficient is the
three transverse vector thresholds with weight `3/2`.

## 3. Exact continuum endpoint order

The low-`q` claim does not require extrapolating the finite fifth-direction
mesh.  For one exact flat interval of length `L` and positive generator
metric `G`, the continuum Dirichlet-to-Neumann matrix expands as

\[
 D_e(q)=D_{e,0}+q^2D_{e,2}+O(q^4),                         \tag{7}
\]

where

\[
 D_{e,0}={G\over L}
 \begin{pmatrix}1&-1\\-1&1\end{pmatrix},\qquad
 D_{e,2}=LG
 \begin{pmatrix}1/3&1/6\\1/6&1/3\end{pmatrix}.           \tag{8}
\]

The first matrix is positive semidefinite and detects constant edge modes.
The second is positive definite: its scalar endpoint eigenvalues are
`L/2` and `L/6`, multiplied by the positive generator metric.

For sector `s`, the finite continuum endpoint matrix has the form

\[
 B_s(q,\theta)=E_s(\theta)^TD(q)E_s(\theta)+P_s(\theta)
 =B_{s,0}+q^2B_{s,2}+O(q^4),                              \tag{9}
\]

with `P_s>=0`.  On `ker B_(s,0)`, the penalty vanishes and the endpoint
embedding is injective, so `B_(s,2)` is strictly positive.  A block
determinant in the kernel/positive decomposition therefore gives

\[
 \det B_s(q,\theta)
 =q^{2h_s(\theta)}a_s(\theta)[1+O(q^2)],\qquad a_s>0.       \tag{10}
\]

All angle-independent interval interior determinants cancel in the
relative determinant.  Thus (10) fixes its complete vanishing order.

The executable check finds the expected endpoint nullities `9` and `12` in
the transverse and ghost sectors.  The minimum eigenvalue of `B_(s,2)` on
all tested kernels and sectors is

```text
0.6666666666666624
```

so no higher-order accidental zero is present.

## 4. The coexact scalar-dual subtlety

The continuum endpoint implementation of the coexact determinant uses its
scalar dual.  The two operators have exactly the same positive spectrum,
but different zero-mode counts:

\[
 h_{\rm physical\ one-form}=h^1,\qquad
 h_{\rm scalar\ dual}=h^0.                                \tag{11}
\]

At a representative common finite regulator the certificate finds:

| stratum | physical one-form nullity | scalar-dual nullity | common positive rank | maximum positive-spectrum error |
|---|---:|---:|---:|---:|
| generic | `1` | `9` | `159` | `1.10e-11` |
| enhanced | `4` | `12` | `156` | `9.10e-12` |

For one angle the physical one-form and scalar-dual determinants differ by
the explicit factor

\[
 q^{2(h^1-h^0)}=q^{-16}.                                  \tag{12}
\]

Crucially, the cochain index is `h0-h1=8` on **both** strata.  More
explicitly, the correction to the coefficient of `log q` in a
`theta/phi` relative determinant is

\[
 2\,{1\over2}\left[(h^1-h^0)_\theta-(h^1-h^0)_\phi\right]=0 . \tag{13}
\]

The factor (12) is therefore angle independent and cancels not only within
a regular stratum but also in a generic/enhanced relative comparison.  This
is why the scalar endpoint transfer gives the correct physical one-form
relative zero order in (6).  Had the index jumped, the transfer result
could not have been extended across strata without including the resulting
nonzero correction.

## 5. The two cases

### 5.1 Two fixed angles with the same residual nullities

Every physical nullity difference in (4) is zero.  Equation (10) gives

\[
 \mathcal W(q;\theta,\phi)=C_{\theta\phi}+O(q^2).          \tag{14}
\]

For the preregistered generic pair `theta=1.37`, `phi=0.71`, the endpoint
calculation gives

```text
C_(theta,phi) = 3.669022578281510
W(0.001)      = 3.669001738464777
remainder     = -2.083981673273172e-05
```

For the displayed enhanced pair `theta=pi`, `phi=0`, both the leading
constant and the relative determinant agree to numerical precision.  These
are distinct enhancement points (their unbroken embeddings need not be
identified as one connected stratum); only their equal nullities are used.
The general conclusion needed here is boundedness for a fixed same-nullity
pair, not equality of all enhanced points.

### 5.2 One fixed enhanced and one fixed generic angle

With `theta=0` enhanced and `phi=0.71` generic, the exact leading form is

\[
 \mathcal W(q;0,0.71)=9\log q+9.437038835994453+O(q^2).
 \tag{15}
\]

At `q=0.001`, the direct continuum endpoint determinant gives

```text
W(q)                                      -52.732796835804315
W(q) - 9 log(q) - 9.437038835994453       -3.816095953723675e-05
```

Reversing numerator and reference reverses every sign.  It does not change
the absolute radial integrability.

## 6. Four-dimensional infrared integrability

For `0<epsilon<=1`,

\[
 \int_0^\epsilon dq\,q^3|\log q|
 =\epsilon^4\left(-{\log\epsilon\over4}+{1\over16}\right).
 \tag{16}
\]

Equations (14)--(16) prove (3).  For example, the contribution from the
`9|log q|` term below `epsilon=0.01` is only

```text
1.0924132918473206e-07
```

before the common angular and `(2 pi)` normalization of the four-dimensional
momentum measure.  Thus the former positive cutoff `q0` can be taken to zero
at the level of the free-flat continuum **log-determinant integral**,
pointwise for every fixed pair considered here.

This statement is deliberately not a joint uniform estimate in `q` and
Wilson angle.  The leading constants reorganize when a generic angle itself
approaches an enhancement point.  It therefore does not by itself license
taking an angle limit, differentiating the Wilson potential, or exchanging
either operation with the `q` integral.  Those steps require a separate
two-variable domination theorem.

## 7. Why this is not the residual BV/Haar answer

The phrase "integrable determinant" can hide two different objects.  The
object entering the one-loop effective action is the logarithm (4), and its
absolute radial density passes.  The raw exponentiated ratio behaves as

\[
 e^{\mathcal W}\sim q^{+9}\quad\hbox{or}\quad q^{-9},      \tag{17}
\]

depending only on which angle was chosen as the reference.  Its direct
radial integrability is therefore not reference symmetric and is not the
criterion used for the effective action.  Likewise, if one writes the
Gaussian partition ratio as `exp(-W)`, the two behaviours exchange.

At exactly `q=0`, stabilizer ghosts must be removed from the Gaussian and
replaced by division by the faithful residual gauge group, while the
physical `A5` harmonics become collective coordinates.  Their joint scalar
requires:

1. a residual BV polarization through the rank jump;
2. the faithful stabilizer group and Haar normalization;
3. the continuum field-to-Haar measure map;
4. the normalization of the Wilson-Higgs collective coordinates; and
5. a continuous determinant-line trivialization producing the already
   derived regular-stratum orbit shape `C|sin(theta)|^3`.

None of these data is supplied by the fact that `q^3 log q` is integrable.
The low-`q` Gaussian integral is no longer an infrared-divergence
obstruction, but the scalar residual pushforward remains a structural
obstruction to the full Wilson potential.

## 8. Reproducible certificate

`GATE761B_FLAT_BFV_LOW_Q_RELATIVE_DETERMINANT_CERTIFICATE.py` verifies:

- the exact continuum DtN coefficients (8);
- endpoint nullities and positivity of the `q^2` form on every kernel;
- the physical `(h0,h1)` ranks for generic and enhanced angles;
- the physical-one-form/scalar-dual positive-spectrum equality, the
  single-angle `q^-16` kernel factor, and its exact cancellation in each
  relative comparison;
- the sector-weighted coefficients `0`, `+9` and `-9` of `log q`;
- direct continuum endpoint regression against (14) and (15); and
- the exact elementary radial integral (16).

The run exits zero.  Principal margins are

```text
minimum kernel q^2-form eigenvalue                  6.666666666666624e-01
maximum coexact/scalar-dual positive-spectrum error 1.091393642127514e-11
maximum |remainder| at q=0.001                      3.816095953723675e-05
```

Certificate SHA-256:
`890721FC8686FB4AA46C4C3F9D78A81BD29ABDA54FD9E90FC7364FB9472FB206`.

## 9. Exact stopping line

\[
 \boxed{
 \begin{gathered}
 \text{free-flat }K=0\text{ continuum radial log-determinant at }q=0:
 \mathrm{PASS},\\
 \text{fixed pair with the same residual nullities}:\ \mathcal W=C+O(q^2),\\
 \text{generic/enhanced fixed pair}:\ \mathcal W=\pm9\log q+C+O(q^2),\\
 \text{joint }(q,\theta)\text{ uniformity, residual BV/Haar scalar, and}
 \text{ full Wilson potential}:\ \mathrm{OPEN}.
 \end{gathered}}
 \tag{18}
\]
