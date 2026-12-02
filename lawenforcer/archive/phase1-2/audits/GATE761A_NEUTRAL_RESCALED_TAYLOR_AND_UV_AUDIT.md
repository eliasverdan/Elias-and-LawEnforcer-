# Gate 761A neutral rescaled-Taylor and ultraviolet audit

Date: 2026-09-01  
Status: **UNIFORM UV THEOREM FROM `q=11`; COMPACT THEOREM 86.2274% COMPLETE WITH AN EXPLICIT COMPLEMENT**  
Scope: noncanonical no-fit successor; no Card, threshold, Gate, or canonical edit

## 1. Decisive result

For the corrected native Majorana sign and the frozen synthetic Card,

\[
  \boxed{X(q,\theta)\ \hbox{is nonsingular for every}\ q\ge 11,
  \quad 0\le\theta\le\pi.}
\]

Here `X` is the exact `24 x 24` block in the spin-bipartite reduction of the
neutral `48 x 48` antisymmetric kernel.  This is a uniform theorem on an
infinite half-line, not a finite scan or an extrapolation.

The compact rectangle

\[
 [0.03,8]\times[0,\pi]
\]

is now rigorously certified on `0.862274169921875` of its area.  The remaining
area fraction `0.13772583007812428` is preserved as `25,694` disjoint boxes in
the result ledger.  Every remaining box stopped only because of the fixed
`50,000`-evaluation budget.  No box reached the depth ceiling and no zero was
detected.

The honest combined verdict is therefore

\[
 \boxed{\text{UV zero exclusion proved from }q=11;\quad
 \text{global compact exclusion still open}.}
\]

This closes the old merely existential ultraviolet statement with an
explicit onset.  It does not yet close the finite band between the compact
calculation and the uniform theorem.

## 2. Exact exponential rescaling

Write

\[
 a_i=\ell\sqrt{q^2+m_i^2}.
\]

Each diagonal-mass transfer has the exact factorization

\[
 T=T_{\rm h}\,E,
 \qquad E=\operatorname{diag}(e^{a_i},e^{a_i}),
\]

where `T_h` contains only bounded functions of `e^{-2a_i}`.  Because all
polarization and Wilson matrices commute with the repeated family exponent,

\[
 N=N_{\rm h}E,
 \qquad D=D_{\rm h}E,
\]

and hence

\[
 -D^{-1}N
 =E^{-1}(-D_{\rm h}^{-1}N_{\rm h})E.
\]

The implementation encloses the bounded hatted transfer and only the ratios
`exp(a_j-a_i)`.  It never forms the common exponentially large factor.  Six
point probes from `(0.03,0)` through `(8,pi)` contain the frozen corrected
reduced kernel.

This rescaling is an identity.  It is not a new field, a new coefficient, a
regulator choice, or a fitted approximation.

## 3. Correlation-preserving compact proof

Entrywise intervals lose the fact that the same `q` and `theta` occur in
every transfer entry.  The successor therefore propagates analytic interval
first derivatives of the complete response.  On a box `B` with midpoint
`(q_c,theta_c)`, it uses the mean-value enclosure

\[
 X(B)\subset X(q_c,\theta_c)
 +\partial_qX(B)[-\delta q,\delta q]
 +\partial_\theta X(B)[-\delta\theta,\delta\theta].
\]

The derivative of `W=-D^{-1}N` is enclosed from the exact identity

\[
 \partial W=-D^{-1}\bigl((\partial D)W+\partial N\bigr).
\]

No finite differences are used.  Twenty-seven independent frozen-kernel
points in low-, middle-, and high-`q` boxes lie inside the resulting Taylor
enclosures.

On a representative stored high-`q` box, the ordinary interval residual was
`2.1794066967688503`, which cannot prove invertibility.  The correlated
Taylor residual is `0.24548379362331998`, which proves invertibility on the
whole box.  The `50,000`-evaluation continuation gives:

| quantity | certified value |
|---|---:|
| combined compact area fraction | `0.862274169921875` |
| new accepted leaves | `21,039` |
| largest accepted Rump residual | `0.9799920914511894 < 0.98 < 1` |
| smallest accepted midpoint relative margin | `0.0009278594579821101` |
| unresolved leaves | `25,694` |
| depth-stopped leaves | `0` |

The unresolved area is concentrated as follows:

| `q` band | unresolved fraction of that band |
|---:|---:|
| `[0.03,0.1]` | `0.4715249197823659` |
| `[0.1,0.5]` | `0.044872283935546854` |
| `[0.5,4]` | `0` |
| `[4,6]` | `0.4409366989135721` |
| `[6,8]` | `0.08242290496826093` |

All compact boxes above approximately `q=7.066015625` are certified.

## 4. Uniform compactification of the ultraviolet half-line

Set

\[
 s=1/q.
\]

After dividing `X` by `q`, the junction kinetic block is constant, while the
Majorana mass and boundary response carry one factor of `s`.  The transfer
functions extend regularly to `s=0`:

\[
 g_i=\sqrt{1+m_i^2s^2},\qquad
 \frac{m_i}{\kappa_i}=\frac{m_i s}{g_i},\qquad
 \frac{q}{\kappa_i}=\frac1{g_i},
\]

and the potentially dangerous exponential ratio becomes

\[
 e^{a_j-a_i}
 =\exp\!\left[
 \ell\frac{(m_j^2-m_i^2)s}{g_j+g_i}
 \right].
\]

Thus the infinite domain `q >= q_UV` is the compact rectangle

\[
 0\le s\le 1/q_{\rm UV},\qquad 0\le\theta\le\pi.
\]

For `q_UV=11`, the outward interval calculation terminates with:

| quantity | certified value |
|---|---:|
| certified area fraction in `(s,theta)` | `1.0000000000000004` |
| evaluated boxes | `2,934` |
| accepted leaves | `1,979` |
| unresolved leaves | `0` |
| largest accepted Rump residual | `0.9528593618191901 < 0.98 < 1` |
| largest denominator-chart residual | `0.19569548164271683` |
| smallest midpoint relative margin | `0.18203092834486428` |

Five finite-`q` formula probes at `q=8,11,20,100`, including both Wilson
endpoints, are contained.  At `s=0` the normalized kernel reduces exactly to
the fixed junction kinetic block, whose smallest singular value is
`0.12968492709363266`.

The same method at `q_UV=8` rigorously closes `0.9390869140625004` of the
compactified half-line before its `20,000`-box budget.  Its unresolved boxes
lie only in

\[
 8.291497975708502\lesssim q\lesssim 11.07027027027027.
\]

Together with the complete `q>=11` theorem, this localizes the ultraviolet
remainder but does not erase it.

## 5. Exact obstruction in the remaining finite problem

The remaining obstruction is not exponential growth.  The exact rescaling
removes that.  It is also not a detected zero.

The reduced response is a coordinate chart that requires `D` to be
invertible.  In a deterministic `101`-box sample of the compact unresolved
ledger, `32` boxes could not certify that chart (`rho_D >= 0.9`), with a
largest denominator residual `10.160093604345018`.  Those boxes straddle a
denominator-chart pole.  Subdivision can prove boxes on either side, but a
box atlas based only on `D^{-1}` cannot cover the pole itself.

The complementary `N`-pivot algebra has now also been derived.  With

\[
 V=W^{-1}=-N^{-1}D,
\]

move to raw mixed order `Y=B(W)+J` and form

\[
 X_N=\operatorname{diag}(V^T,I)\,Y\,\operatorname{diag}(V,I).
\]

Its bulk part is exactly `[[0,-I],[I,0]]`; the local part contains only
nonnegative powers of `V`.  Wherever both charts exist,

\[
 \det X_N=\det(V)^2\det X.
\]

Four independent point probes satisfy this logarithmic determinant identity
to at worst `3.552713678800501e-15`.  Thus the algebraic complementary chart
is available and introduces no parameter.

The raw entrywise interval implementation of this new chart does not yet
close broad pole boxes: `N` itself loses the same shared-parameter
correlations before inversion.  The next decisive construction is therefore
not more brute-force sampling.  The minimal options are:

1. apply the existing mean-value/Taylor enclosure to `N` and `D` *before*
   the `N`-pivot solve, then propagate it through the derived `X_N`; or
2. row/column-rescale the full chart-free matching matrix so that its common
   transfer exponent is removed before interval preconditioning.

The existing Taylor chart should be retained away from those poles.  A
two-chart atlas can then consume the exact `25,694`-box complement directly.

## 6. Scope and programme consequence

This work supplies a genuine neutral-magnitude theorem in the ultraviolet
and a large rigorous compact certificate.  It does **not** determine the
Pfaffian orientation/eta phase, localized triality anomaly, or Minkowski
residues.  Gate 761 therefore remains closed.

In simple terms: the corrected Majorana sector is no longer failing because
we found a bad high-energy mode.  From `q=11` upward, no such zero exists.
The unfinished part is a finite collection of coordinate-chart seams and
small-gap boxes.  That is a sharply defined mathematical task, not an excuse
to retune the model.

## 7. Artifacts and hashes

| artifact | SHA-256 |
|---|---|
| `GATE761A_NEUTRAL_RESCALED_INTERVAL_CONTINUATION.py` (current, including experimental `N` chart) | `98CE0A9A00D870C36BB98D94179EA3502DCE0F3CB839649B8A8107A9B79E67B2` |
| `GATE761A_NEUTRAL_RESCALED_TAYLOR_CERTIFICATE_RESULT.json` | `EC55C17C5797CF3B7AFA2B408A81A75D7C669D7BEBB163A881AC1997FEA08E99` |
| `GATE761A_NEUTRAL_UV_COMPACTIFIED_CERTIFICATE.py` | `6D5F2DDF138C5BC48C79AEE84ED3133F73189738A7FFC4524E140EB501083F2F` |
| `GATE761A_NEUTRAL_UV_COMPACTIFIED_Q11_CERTIFICATE_RESULT.json` | `7A5C6E9716C406007A168D1E95A70AFF97A55824849A847ECEA55EA3E76997BB` |
| `GATE761A_NEUTRAL_UV_COMPACTIFIED_CERTIFICATE_RESULT.json` (`q_UV=8` partial ledger) | `10E982143C755B430F11B26F9969B2960C94668E7DA7BDF61EDA994C602E2661` |

The interval scripts use `mpmath==1.3.0`; a workspace-local copy was used for
this run.  The Card and both frozen parent engines retain their previously
recorded hashes.  The compact result embeds the pre-`N`-chart continuation
source hash `2DE5C47CEB78C673E545623D8314DECBA4B06BDE49231E7C1E1D3088D904DA88`;
the later `N`-chart addition does not alter the certified calculation it
records.
