# Gate 761B neutral residual-strip interior audit at 40 digits

Date: 2026-09-02  
Status: **NONCANONICAL, RESOLVED-ARITHMETIC DIAGNOSTIC; strips 7--9 are not
zero curves; the zero set of the compact band is the twelve Wilson-endpoint
points**  
Result:
`PASS_INTERIOR_DIPS_RESOLVED_POSITIVE_AT_40_DIGITS__ZERO_SET_CONFINED_TO_WILSON_ENDPOINTS`  
Companions:
`GATE761B_NEUTRAL_RESIDUAL_STRIP_INTERIOR_40DIGIT_CERTIFICATE.py` and
`GATE761B_NEUTRAL_RESIDUAL_STRIP_INTERIOR_40DIGIT_RESULT.json`  
Canonical/frozen files changed: none.

## 1. Question and answer

Do the nine residual `q`-strips of the corrected neutral atlas contain zeros of
the neutral characteristic at interior Wilson angles, or only on the endpoint
lines `theta = 0` and `theta = pi` where the double-zero and realness-lemma
certificates prove them?

Answer, at the level of resolved arithmetic: **only on the endpoint lines.**
Every interior minimum of `det X_24` over every strip is a strictly positive
number far above the 40-digit floor, no sign change occurs on any coarse grid,
and in strips 7--9 the smallest singular value at the dip follows
`sigma_min = c_k sin^2(theta)` across seven angles with relative spread below
`0.25%`, vanishing only at `theta in {0, pi}`.  Strips 7--9 are therefore not
zero curves, and the complete zero set of the neutral characteristic in
`0.03 <= q <= 8`, `0 <= theta <= pi` consists of the nine points on
`theta = pi` and the three points on `theta = 0` already certified.

This is a diagnostic at 40 significant digits, not an interval theorem.  It
does not certify any interior cell zero-free, and it changes nothing in the
atlas.

## 2. Method

The reviewed native `24 x 24` block (`core.chart_free_x_ball`) was transcribed
formula by formula into mpmath at 40 significant digits: transfer scalars
`cosh`, `sinh/kappa` per family, the high and long polarizations, the exact
Wilson rotation, the chirality projectors, the bipartite assembly and the
junction ledger.  The transcription reproduces the reviewed binary64 centres
to relative `1e-15` at five validation points, and its determinant has relative
imaginary part below `1e-31` at every evaluated point (below `1e-36` at most),
which is the realness of the neutral characteristic at generic Wilson angle
seen directly.

For each strip and each interior angle (`k pi/8`, `k = 1..7`, for strips 7--9;
`pi/4, pi/2, 3pi/4` for strips 1--6) the certificate evaluates `det X_24` on a
41-point grid over the strip, refines the minimum of `log|det|` by 70 golden
section steps, and reports the determinant, its sign, its relative depth
against the value `1e-3` away in `q`, and the three smallest singular values
from a 40-digit SVD.

## 3. Results

### Strips 1--3 (q near 0.12--0.17)

No interior dip at all: the minimum of `|det|` sits at the strip edge at every
angle and the smallest singular value stays between `0.04` and `0.08`.  The
interval failures here were low-momentum conditioning, not proximity to a
zero.  The only zeros are the three certified `theta = pi` points.

### Strips 4--6 (q near 4.6--5.3)

Positive near-miss valleys.  Relative depth `9e-2 -> 3e-3` (strip 4),
`3e-2 -> 1e-3` (strip 5), `7e-3 -> 2e-4` (strip 6) as `theta` goes from `pi/4`
to `3pi/4`; smallest singular value `6e-5 -> 1e-5`, `4e-5 -> 7e-6`,
`2e-5 -> 3e-6`; the second singular value is `10^2`--`10^4` times larger.  The
valley deepens monotonically toward `theta = pi`, where the certified double
zero sits.

### Strips 7--9 (q near 6.24, 6.90, 7.03)

Extremely deep but strictly positive near misses at every interior angle.

| strip | `det` at the dip, `pi/2` | relative depth, `pi/2` | `sigma_min / sin^2(theta)` (seven angles) | relative spread |
|---:|---:|---:|---:|---:|
| 7 | `1.69e+10` | `1.6e-12` | `1.814e-10 .. 1.818e-10` | `0.24%` |
| 8 | `1.41e+11` | `1.9e-15` | `5.929e-12 .. 5.931e-12` | `0.043%` |
| 9 | `2.15e+11` | `5.1e-16` | `2.2653e-12 .. 2.2659e-12` | `0.023%` |

The smallest singular value is `2.7e-11 -> 1.8e-10 -> 2.7e-11` across
`pi/8 .. 7pi/8` for strip 7, and similarly for strips 8 and 9, i.e. exactly
`c_k sin^2(theta)`; the second smallest is `1e-7`--`1e-9`, well resolved.  The
dip location drifts linearly with `theta` (strip 7: `6.242037 -> 6.242442`;
strip 8: `6.904334 -> 6.904423`; strip 9: `7.026406 -> 7.026457`), joining the
certified `theta = 0` root to the certified `theta = pi` root.

The picture is a complex-conjugate pair of zeros of the (real) determinant
pinching onto the real `q` axis exactly at the two Wilson endpoints, where the
twin-block structure is exact; at generic angle the twin sectors couple
through the Wilson rotation and the double zero lifts into a positive minimum
of relative size `sin^4(theta) x 10^-12` to `10^-16`.  This is why binary64
interval arithmetic can never certify these cells and why the double-precision
scans could not distinguish them from zero curves.

## 4. Consequences

1. The residual atlas is fully understood: 30,246 unresolved cells, nine
   strips, twelve genuine zeros, all on the Wilson endpoint lines; every
   interior cell is zero-free at the level of 40-digit arithmetic.
2. Interval certification of the interior remains infeasible with the present
   core (required relative enclosure width `1e-12` or smaller); a proof of
   interior positivity would have to be structural, for instance a sum-of-
   squares form of `det X_24` around the twin pair, and is not attempted here.
3. For the programme the decisive statement is unchanged by the interior:
   the frozen synthetic Card's neutral characteristic has genuine tachyonic
   zeros at the Wilson endpoints, classified in
   `GATE761B_NEUTRAL_WILSON_ENDPOINT_ZERO_CLASSIFICATION_AUDIT.md`.

## 5. Provenance

| file | SHA-256 |
|---|---|
| `GATE761B_NEUTRAL_RESIDUAL_STRIP_INTERIOR_40DIGIT_CERTIFICATE.py` | `294B0985F40A5088369102E88798D7FA07D00C7BC34CEED814D6E41AB64ACE2B` |
| `GATE761B_NEUTRAL_RESIDUAL_STRIP_INTERIOR_40DIGIT_RESULT.json` | `CDEA3789FAAC2F99AEC55890340C56C0BB7751357822E93981A51B6E129A816D` |
| pinned double-zero result | `3AE51DAAF287E56EBD57481F04D3549AA910D520C89BB3F8EE831F77DADBA64E` |

Runtime: Python 3.12.13, numpy 2.3.5, vendored mpmath 1.3.0 at 40 significant
digits; 1030 s.  The audit's own hash is intentionally not embedded in itself.
