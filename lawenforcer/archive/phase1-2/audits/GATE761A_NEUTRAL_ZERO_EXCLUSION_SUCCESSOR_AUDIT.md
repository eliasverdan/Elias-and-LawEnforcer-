# Gate 761A neutral zero-exclusion successor audit

Date: 2026-09-01  
Status: **NOT-PROVED / STRUCTURAL-OBSTRUCTION-PLUS-FINITE-EVIDENCE**  
Scope: noncanonical successor audit; no Gate or Card promotion

## 1. Hard verdict

The corrected native Majorana sign removes the six previously reported
Euclidean zeros, and the frozen Card-A point has strong finite-grid evidence
for a nonzero neutral kernel.  It does **not** yet have a zero-exclusion
theorem on

\[
  (q,\theta)\in[0.03,8]\times[0,\pi].
\]

The strongest simple analytic route fails for a structural reason: after the
full two-edge response and Real-map congruence, the reduced kinetic block is
Hermitian but not positive throughout the compact domain, while the two
Majorana pairing blocks cease to be conjugates at generic Wilson angle.
Consequently the one-mode identity

\[
 \operatorname{Pf}\begin{pmatrix}
 m\epsilon&-pI\\pI&-m^*\epsilon^*
 \end{pmatrix}=-(p^2+|m|^2)
\]

does not lift to a derived global sum of squares for the mixed Card-A matrix.
No coefficient, grid criterion or threshold was changed to obtain this
verdict.

## 2. What is analytic

### 2.1 Native one-mode coercivity

The relative sign is fixed before Card matching and gives the exact positive
Euclidean denominator `p^2+|m|^2`.  Thus the old one-mode crossing was a sign
artifact rather than a physical Card exclusion.

For several modes the same product factorization follows if the Hermitian
kinetic matrix and symmetric Majorana matrix reduce in a common flavour
basis.  That simultaneous reduction is a sufficient condition, not a
property derived for the full two-edge Card.

### 2.2 Exact 48-to-24 reduction

The corrected reduced kernel retains an exact spin-bipartite form.  In the
permuted order

```text
(particle spin 1, hole spin 2 ; particle spin 2, hole spin 1)
```

it is

\[
 P^T A_{\rm red}P=
 \begin{pmatrix}0&X\\-X^T&0\end{pmatrix},
 \qquad \det A_{\rm red}=\det(X)^2 .
\]

Therefore the zero problem is exactly a 24 by 24 determinant problem rather
than a generic 48 by 48 Pfaffian problem.  All five audit probes have zero
bipartite residual in binary64 arithmetic; the difference
`log|det A_red|-2 log|det X|` lies between `-1.4210854715202004e-14` and
`1.0658141036401503e-14`.

This is a genuine algebraic simplification, but not a positivity theorem for
`X`.

### 2.3 Eventual ultraviolet dominance

Let `Z_J` denote the complete twelve-flavour junction kinetic matrix.  The
frozen Card has

\[
 \lambda_{\min}(Z_J)=0.12968492709363266,
 \qquad
 \lambda_{\max}(Z_J)=0.1667082039324994.
\]

The exact hyperbolic transfer functions have a bounded Weyl response at each
fixed Wilson angle as `q` grows, while the junction kinetic term grows
linearly.  Thus, pointwise in `theta`,

\[
 A_{\rm red}(q,\theta)=qA_1+O(1),
 \qquad \sigma_{\min}(A_1)=\lambda_{\min}(Z_J)/L>0,
\]

and the neutral kernel is nonzero for sufficiently large `q`.  This is a
pointwise existential asymptotic exclusion.  The present audit does not prove
a `theta`-uniform remainder constant or a uniform explicit onset at `q=8`.

The direct diagnostic ratio

\[
 \frac{\|A_{\rm red}-A_{\rm kinetic}\|_2}
 {\sigma_{\min}(A_{\rm kinetic})}
\]

maximized over the four angles `0`, `0.7`, `1.17`, `pi` is:

| `q` | maximum sampled ratio | worst sampled angle |
|---:|---:|---:|
| 8 | `1.3387124643622546` | `pi` |
| 12 | `0.8829065608253` | `pi` |
| 20 | `0.5252575250686612` | `0` |
| 40 | `0.2609772553914676` | `0.7` |

The ratio above one at `q=8` shows why the elementary Weyl bound does not
close the requested ultraviolet edge.  The later values are finite-angle
diagnostics, not a uniform proof.

## 3. Why the simple sum of squares stops

At `(q,theta)=(0.03,0)` the Hermitian reduced kinetic block has eigenvalue
extrema

```text
-32.944155860070474, 58.09541455416557
```

and at `(0.03,pi)` they are

```text
-0.022126173852432398, 0.06816706368237051.
```

So positivity cannot be used on the low-`q` region.  At the generic point
`(1,0.7)`, the relative defect in the candidate conjugate-pairing identity
`C=-P*` is `0.2027751458554024`, although the kinetic Hermiticity defect is
only `2.3950574158867658e-18`.  The required conjugate block identity is
therefore absent, not merely hidden by numerical noise.

The chart-free cap is essential at response-chart poles, but it does not
restore this elementary structure: its corresponding Hermiticity and
conjugate-pairing defects are generically order one.  A proof must work with
the exact bipartite determinant or with a chart atlas; it cannot infer
positivity from the cap-completed display.

## 4. What the frozen numerics do establish

The corrected-sign no-fit rerun already records:

- `4225` chart-free evaluations on the preregistered `65 x 65` grid;
- minimum relative singular margin
  `1.1963893147548055e-8` at `(q,theta)=(8,pi)`, above the frozen
  `1e-10` diagnostic floor;
- no Pfaffian sign-changing root on `257`-point scans at `theta=0`, `0.7`
  and `pi`;
- minimum reduced margins on those slices of
  `1.9234073296924662e-4`, `3.434401469338862e-4` and
  `3.386478222886342e-4`, respectively;
- corrected margins at the six old root positions ranging from
  `0.0035115254365345135` to `0.15314665329300572`.

These results exclude zeros **at the sampled points** and exclude odd
sign-changing crossings resolved by the three one-dimensional scans.  They
do not exclude an even-multiplicity zero or a narrow zero contour between
samples.  The small chart-free minimum at `(8,pi)` is also strongly affected
by the non-unitary cap congruence: at the same point the reduced kernel's
relative margin is `0.057245513809849526`.

No outward-rounded interval result is claimed.  The available engine uses
binary64 eigensolvers, solves and BLAS operations; sampling it more densely
would remain a numerical scan.

## 5. Minimal missing certificate

A genuine compact-domain theorem now has a sharply limited implementation
target:

1. evaluate the scalar hyperbolic and trigonometric transfer functions with
   directed outward rounding on every adaptive `(q,theta)` box;
2. propagate those intervals through the frozen Card matrices;
3. use the exact 24 by 24 block `X` and a midpoint-preconditioned interval
   nonsingularity test;
4. use the reduced response where the interval `D` block is invertible and
   the chart-free cap (or a second response chart) on boxes intersecting a
   `D`-chart pole;
5. subdivide until every box in `[0.03,8] x [0,pi]` is certified, or return an
   unresolved box rather than silently treating it as nonzero;
6. derive a uniform remainder constant `C` in
   `sigma_min(A_red) >= q lambda_min(Z_J)/L-C` to attach the compact result to
   the asymptotic region.

Until those items exist, the appropriate statement is:

\[
 \boxed{\text{CORRECTED-SIGN CARD: STRONG FINITE EVIDENCE;
 GLOBAL NEUTRAL ZERO EXCLUSION: OPEN}.}
\]

## 6. Freeze and provenance

The audit script applies only the already-derived lower conjugate Majorana
pairing sign in memory.  It performs no search and changes zero Card
coefficients, zero registered grid entries, zero criteria and zero
thresholds.

| Artifact | SHA-256 |
|---|---|
| `GATE761A_NEUTRAL_ZERO_EXCLUSION_SUCCESSOR_AUDIT.py` | `a8127ed560cfd7e7a677eb47264cb21a6a101e8a6429242ec3a09e876a7563d4` |
| `GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py` | `c72769098c2fb79df2f0f80863675145b3e726af036c640910cd5eef649b05ab` |
| `GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py` | `f16286efeec12cda26ed5024d71b89aba8327c3d733c92c6a58768d0d9f1a8ad` |
| `GATE761A_NEUTRAL_NATIVE_SIGN_OLD_ZERO_RECHECK.py` | `f0612d2bcdc46b3620256129adacd4d9bcea4483bf6fa9b6a177fd28c991fbde` |
| `GATE761A_NEUTRAL_NATIVE_SIGN_NOFIT_RERUN_REPORT.md` | `adb8bec2b75d21b5d09c55cb3de1e00e742c8870a970aa6e9dd371271fe7ce2e` |
| `GATE761A_SYNTHETIC_VALIDATION_CARD.json` | `b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65` |

The report is noncanonical and does not edit any Gate, canonical ledger,
frozen engine or Card.
