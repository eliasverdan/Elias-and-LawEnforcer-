# Gate 761B infrared zero priming and intensive-potential audit

Date: 2026-09-01  
Status: **noncanonical target correction and conditional IR theorem**  
Canonical/frozen files changed: none  
Decision code: `761B-Q0-ZEROS-MUST-BE-FACTORED__PUNCTURED-GAP-PLUS-IR-ORDER-IS-THE-CORRECT-TARGET`

## 1. Hard result

A literal demand that every *raw, all-sector* relative matching matrix be
nonsingular on the closed set `q>=0` is not the correct Wilson-potential gate.
The reference configuration can contain physical massless fields and residual
gauge modes.  The gauge cochain already has such modes.  At
`(q,theta)=(0,0)`, the separate neutral IR certificate now proves that the
native `24 x 24` bipartite characteristic has rank 18 and nullity 6, hence the
full `48 x 48` skew form has rank 36 and nullity 12.  It does so by certifying
the heavy block invertible and verifying that the complementary native Schur
block is exactly zero.  This exact nullity is not evidence that the neutral
zero is benign: it may be an expected electroweak/reference zero or an
unwanted sterile state, and the gate remains open until the null vectors are
identified.  The observed `q^6` and `theta^12` determinant orders are currently
convergent native-matrix diagnostics, not yet a two-variable interval Taylor
theorem or a reduced-factor lower bound.

For the intensive four-dimensional potential, the correct target is:

1. identify every `q=0` null space and its symmetry/particle meaning;
2. factor its exact finite order from the matching determinant;
3. prove that the reduced factor is nonzero in an IR neighbourhood on each
   Wilson stratum;
4. reject any unwanted `q=0` state and exclude every **unexpected** zero for
   `q>0`; and
5. retain the nonzero-momentum modes that approach zero at an enhancement
   point.

Under these conditions the infrared logarithm is integrable against
`q^3 dq`.  A point zero is therefore not a licence to skip a failed point, but
neither is it by itself a physical pole obstruction to the potential.

| target | verdict |
|---|---|
| raw all-sector nonsingularity at all `q>=0` | **REJECTED as the wrong target** |
| exact `q=0` null-space and vanishing-order ledger | **REQUIRED** |
| unclassified `q=0` neutral state | **GATE OPEN** |
| classified unwanted `q=0` neutral state | **HARD FAILURE** |
| reduced determinant nonzero for `0<q<=epsilon` | **REQUIRED** |
| no unexpected Euclidean zero for every `q>0` | **REQUIRED** |
| logarithmic IR integrability after factoring | **PASS under the finite-order hypothesis** |
| finite, subexponential absolute residual normalization in the infinite-volume potential density | **DROPS pointwise at fixed regular angle, after the BV pushforward** |
| finite-volume partition function and global determinant line | **STILL REQUIRE the residual normalization** |

## 2. Finite-order factorization

Let `rho_s(q,theta)` be a native determinant or Pfaffian characteristic in a
fixed determinant-line trivialization on a connected Wilson stratum `s`, with
pure coordinate/chart prefactors already removed.  Suppose its zero at `q=0`
has finite order `r_s`, which is locally constant until a lower-dimensional
stratum is reached:

\[
 \rho_s(q,\theta)=q^{r_s}\widehat\rho_s(q,\theta),
 \qquad
 \widehat\rho_s(0,\theta)\ne0.                         \tag{1}
\]

For a nonnegative second-order operator whose momentum dependence is exactly
`L+q^2`, with `h` zero eigenvalues, the order is `r=2h`, since

\[
 \det(L+q^2)=q^{2h}\prod_{\lambda_j>0}(\lambda_j+q^2). \tag{2}
\]

First-order Dirac or Pfaffian characteristics may instead be linear rather
than quadratic in `q` per independent zero pair.  The order must be derived
from the local analytic normal form of the actual native operator; it must not
be inferred by taking a pointwise square root of a determinant.

The effective-potential magnitude uses the real logarithm of the modulus.  If
`theta=0` lies on a (possibly different) reference stratum `s_0`, equation (1)
gives

\[
 R^{\rm mag}_{s,s_0}(q,\theta)
 =[r_s-r_{s_0}]\log q
 +\log\left|{\widehat\rho_s(q,\theta)\over
             \widehat\rho_{s_0}(q,0)}\right|.             \tag{3}
\]

If both reduced factors are bounded above and away from zero on
`0<=q<=epsilon`, at fixed `theta` or uniformly on a stated compact subset of a
stratum, then for constants `A,B`

\[
 |R^{\rm mag}_{s,s_0}(q,\theta)|\le A|\log q|+B.            \tag{4}
\]

For `0<epsilon<=1`,

\[
 \int_0^\epsilon q^3|\log q|\,dq
 =\epsilon^4\left({|\log\epsilon|\over4}+{1\over16}\right),
 \qquad
 \int_0^\epsilon q^3dq={\epsilon^4\over4}.                \tag{5}
\]

Thus `q^3 R^mag` is absolutely integrable.  This is the exact
four-dimensional reason a finite-order massless determinant zero at one
momentum does not make the real one-loop potential divergent.  It says
nothing about the determinant/Pfaffian phase; that still requires a global
orientation and transport prescription.

Equation (5) proves pointwise existence of the integral, not continuity or
differentiability with respect to `theta` across strata.  A Higgs curvature or
minimization theorem still needs a uniform factored bound allowing the
required angle derivatives to pass under the integral, followed by the
separate canonical conversion from Wilson angle to the normalized Higgs
field.  No Higgs mass or curvature follows from this audit.

## 3. Gauge residual modes versus physical thresholds

The Route-H q=0 certificate gives

\[
 (h^0,h^1)=(9,1)\quad\hbox{generically},\qquad
 (h^0,h^1)=(12,4)\quad\hbox{at }\theta\in\pi\mathbb Z,     \tag{6}
\]

with constant index eight.  The three additional stabilizer ghosts and three
additional angular Wilson harmonics exchange rank at the enhancement.  Their
regular-stratum orbit Jacobian has shape

\[
 J_{\rm orb}(\theta)=C|\sin\theta|^3.                       \tag{7}
\]

Two operations must not be confused.

- The finite-dimensional exact `q=0` residual integral is treated by the
  stabilizer/Higgs collective-coordinate measure appropriate to its stratum.
- The physical nonzero-momentum gauge modes whose masses approach zero as
  `theta` approaches an enhancement remain in the determinant.  Deleting
  them with a rank-changing prime would remove the physical threshold.

Put the four-dimensional system temporarily in a compact volume `Vol_4`.
For two fixed backgrounds `theta` and `theta_ref` in the same regular stratum,
a consistently normalized finite residual factor would contribute

\[
 \Delta V_{\rm res}(\theta;\theta_{\rm ref})
 =-{1\over {\rm Vol}_4}\log {\mathfrak N_{\rm res}(\theta)
                              \over
                              \mathfrak N_{\rm res}(\theta_{\rm ref})}.
                                                               \tag{8}
\]

It vanishes pointwise as `Vol_4 -> infinity` whenever the stratum-appropriate
finite factor is nonzero and grows or decays at most subexponentially with
`Vol_4` (the usual normalized zero-mode powers give only `log Vol_4/Vol_4`).
This is a conditional scaling statement, not a construction of
`mathfrak N_res`.  In particular, equation (7) is a regular-stratum orbit
Jacobian, not yet the complete BV pushforward, and its unknown `C` is assumed
finite, positive and independent of `theta` on that stratum.

At an enhancement one must use the enhanced stabilizer measure rather than
put `theta_ref=0` into (7).  The safe order is: choose one finite regulator,
perform the stratified BV pushforward, and only then take the volume-density
limit.  The regular formula itself displays the nonuniformity:

\[
 -{1\over {\rm Vol}_4}\log J_{\rm orb}
 =-{\log C+3\log|\sin\theta|\over {\rm Vol}_4},\qquad
 \partial_\theta^2\left[-{1\over {\rm Vol}_4}
       \log J_{\rm orb}\right]
 ={3\over {\rm Vol}_4\sin^2\theta}.                       \tag{9}
\]

For every fixed regular `theta` these terms vanish as `Vol_4 -> infinity`,
but the convergence is not uniform as `theta` approaches an enhancement.
Taking `theta` to the endpoint first is outside the regular chart, and
differentiating the pointwise thermodynamic limit does not give an endpoint
Higgs curvature.  The finite-volume partition function and global determinant
line therefore still require the full stratified BV pushforward.  Subject to
the stated finite/subexponential assumptions, the undetermined absolute `C`
cannot serve as a continuous fit parameter for the infinite-volume potential
density; it remains undetermined and physically relevant to the finite-volume
normalization.

## 4. Corrected neutral gate

The neutral zero-exclusion programme must now split into two statements.

### IR statement

At every `q=0` singular point, whether symmetry-required or merely a
candidate, compute:

- the exact nullity and a basis for the null space;
- whether it is a physical massless state, Nambu/Real redundancy, cap factor
  or unwanted sterile mode;
- the exact order `r_s` in the native determinant/Pfaffian convention; and
- an interval lower bound on the reduced factor `widehat rho`.

The point `(0,0)` is explicitly included in this ledger.  It may not be hidden
by starting a scan at `q=0.03`, and integrability alone may not be used to
discard it.  If its null space is an unwanted sterile state, the neutral gate
fails.  `GATE761B_NEUTRAL_IR_NULLITY_AND_ORDER_CERTIFICATE.py` now closes the
exact-nullity sub-item only; classification, a rigorous native vanishing-order
theorem and an interval lower bound for the reduced factor remain open.

### Punctured-domain statement

After only the *classified* IR factors are removed, certify no zero for every
`q>0` and all `theta in [0,pi]`.  The existing ultraviolet compactification
and compact Taylor atlas are useful pieces of this punctured theorem.  Raw
closed-domain invertibility is neither necessary nor true, but the replacement
gate is strictly stronger than simply deleting the origin: it requires its
classification, exact order and reduced-factor lower bound.

## 5. Consequence for the programme

This correction removes an artificial all-sector blocker but adds no
permissive escape hatch.  A computed singularity must be classified and
factored.  An unwanted `q=0` state, an unexpected zero at any `q>0`, or a
reduced factor that also vanishes is a hard failure.  At minimum, this IR part
of the Wilson-potential gate remains unlicensed until the compact
punctured-domain complement, the neutral IR factorization, the stratified
residual BV pushforward, the common regulator and Pfaffian orientation are all
complete; the other Gate-761B operator and decoupling obligations remain in
force.

The companion
`GATE761B_IR_ZERO_PRIMING_AND_INTENSIVE_POTENTIAL_CERTIFICATE.py` checks the
finite-dimensional determinant factorization, equation (5), logarithmic IR
integrability and representative `1/Vol_4` scaling on compact subsets of the
regular stratum.  It neither determines `C`, constructs the endpoint measure,
nor licenses angle differentiation.  It changes no Card coefficient and uses
no observed datum.

The neutral-origin dependency hashes used for this status are:

- certificate:
  `F507FDEEF5677283E775E549504E37EB60E7ED912B1C39C5FB495F4623C443D8`;
- result:
  `6FF55D98225571765D25171015ADF3F135E47BC31EDA262C4436908AEF6463D5`.

The rerun exits zero.  Its largest determinant-factorization residual is
`1.0363861175723208e-12`, and its largest numerical error against the exact
integral (5) is `2.047404972965173e-14`.  Certificate SHA-256:
`0A3E3B5EC483F3CDD64704003747C1A42ABD654F518E83131A99742CD03C34B7`.
