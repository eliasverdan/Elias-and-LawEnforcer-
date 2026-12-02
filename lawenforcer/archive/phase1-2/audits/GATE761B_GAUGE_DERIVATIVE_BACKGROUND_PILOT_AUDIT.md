# Gate 761B gauge derivative-background pilot (electroweak block)

**Date:** 2026-09-03 (revised the same day: connected shift-invariant form, four meshes, gauge-parameter family)  
**Scope:** the one-loop correction `zeta_1` to the Wilson-angle kinetic residue
from the electroweak gauge quartet on the derivative background
`theta(x) = theta_0 + eps cos(kx)`, with exact finite-cutoff Slavnov--Taylor
content; and the gauge-parameter (Nielsen) family of the frozen quartet  
**Canonical effect:** none; frozen quartet, Card and package loaded by hash  
**Decision code:**
`761B-GAUGE-DERIVATIVE-BACKGROUND-PILOT-PASS__EXACT-LATTICE-COVARIANCE-EQUIVALENCE-PAIRING__CONNECTED-SHIFT-INVARIANT-FORM__ZETA1-G-MINUS-0.26-AT-MU-STAR__BULK-WARD-XI-INDEPENDENCE-EXACT__NIELSEN-NOT-ESTABLISHED-COEXACT-WENTZELL-TERM-BREAKS-THE-XI-FAMILY__ZETA-H-1.72-1.76-AT-PILOT-LEVEL`

## 1. Construction

[GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_CERTIFICATE.py](GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_CERTIFICATE.py)
takes the frozen quartet (same mesh, densities, `j`, `z`, Kirchhoff,
transverse and one-form maps, compressed coexact `C`) and makes it
lattice-gauge covariant: link transporters `U = exp(h ad A_5)` carry the
background in the derivative and in the consistent-mass neighbour couplings,
with `A_5 = theta(x) M_45 / L` on the long edge and an untwisted junction.
Background Feynman-gauge Hessian `-D_N D_N - 2 ad F_MN` with
`F_mu5 = d_mu A_5`, ghosts `-D_N D_N` on the Kirchhoff domain.  Second order
in `eps` is exact (modes `p`, `p +- k`); the four-momentum integral is
continuum-first (pointwise `h^2` Richardson over the long-edge meshes
`nl in {6, 12, 18, 24}` at 80 Gauss nodes, `|p| <= 10.7/L`, then `d^4p`).

Finite-cutoff checks (all exact):

| check | value |
|---|---|
| bulk gauge covariance of `K_gh, K_T, K_a5` and of the covariant mass | `3.7e-16` |
| flat mass recovered from unit transporters | exact |
| block reassembly of the frozen full spectra | `5.6e-15` |
| bulk-carried `theta_0`, untwisted junction, vs frozen junction twist | `3.6e-15` (every sector) |
| Hodge pairing on the covariant background | `3.7e-15` |
| inert colour block, second order | `0.0` |
| imaginary part of the second-order coefficient | `0.0` |
| curvature `gamma_2(0)` vs `V''/4` at `nl = 24` | `1.3e-2` (`0.71`), `3.3e-3` (`1.37`) |

## 2. Shift invariance of the `k^2` coefficient (revision)

The fermion pilot showed that a sharp four-momentum cutoff makes the naive
routing `Gamma_2(k) - Gamma_2(0) = sum_n [F(p_0, p_n) - F(p_0, p_0)]` carry a
routing-dependent surface term whenever the integrand has additive
single-momentum pieces.  The exact remedy is the connected form

\[
 \Gamma_2(k)-\Gamma_2(0)=\tfrac12\int\!\frac{d^4p}{(2\pi)^4}\sum_{n=\pm}
 \bigl[F(p_0,p_n)+F(p_n,p_0)-F(p_0,p_0)-F(p_n,p_n)\bigr],
\]

equal to the true per-volume coefficient under any shift-invariant
regularization.  For the gauge quartet the difference is not negligible: the
naive tail of the continuum-first `k`-coefficient, `d p^3/k^2`, is `-1.45` to
`-1.55` on `p in [4, 13]`, the connected tail is `-1.06` to `-1.12`.  The
raw integrated value moves by `-0.06`, the tail coefficient that fixes the
clause-B' subtraction by `0.43`.  Both forms are recorded; the connected form
is the pilot's reading.  (The previous version of this audit, naive routing,
three meshes, reported raw `-0.748`, `-0.713` and subtracted `+0.009`,
`+0.043`; those values are superseded.  The naive four-mesh, two-`xi` run is
kept as [GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_NAIVE_ROUTING_XI_RESULT.json](GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_NAIVE_ROUTING_XI_RESULT.json).)

## 3. Results (connected form, `xi = 1`, four meshes)

| quantity | `theta_0 = 0.71` | `theta_0 = 1.37` |
|---|---|---|
| `zeta_1` raw at the grid cutoff, `k -> 0` | `-0.8112` | `-0.7764` |
| `k`-dependence (`k = 0.1, 0.2`) | `-0.81116, -0.81099` | `-0.77639, -0.77636` |
| naive routing, same run (`k = 0.1`) | `-0.7488` | `-0.7144` |
| integrate-first by mesh `6/12/18/24` | `-0.708/-0.782/-0.798/-0.804` | `-0.667/-0.745/-0.762/-0.768` |
| tail `d p^3/k^2` at `p = 4, 6, 8, 10, 13` | `-1.058, -1.086, -1.103, -1.113, -1.122` | `-1.033, -1.084, -1.102, -1.113, -1.122` |
| tail at `p = 13` by mesh `6/12/18/24` | `-0.755/-0.997/-1.063/-1.089` | `-0.749/-0.994/-1.062/-1.088` |
| plateau `c` (`p >= 8`), spread | `-1.1125`, `0.020` | `-1.1124`, `0.020` |
| `theta`-blindness of `c` | `9.6e-5` | |
| `a_lin = 4 L^2 c / 8 pi^2` per unit cutoff | `-0.0564` | `-0.0564` |
| `zeta_1` subtracted at `mu* = 1/L` | `-0.2646` | `-0.2298` |
| `theta`-dependence of the finite part | `0.035` | |
| family point `W = 4 W_0` (raw, `k = 0.1`) | `-0.8107` (vs `-0.8112`) | |
| `zeta_H^G = 2 + zeta_1^G` | `1.735` | `1.770` |
| with the fermion pilot (`-0.0141`, `-0.0095`) | **`1.721`** | **`1.761`** |

Readings.  The `k`-dependent coefficient still decays as `c k^2/p^3` with a
`theta`-blind `c`: the five-dimensional renormalization of the bulk `F_mu5^2`
coupling, now `-0.056` per unit cutoff.  The plateau drifts by `1%` per node
from `p = 8` to `13`, so the subtraction carries an uncertainty of about
`0.01`.  Integrate-first values still drift toward the continuum-first value
(clause B confirmed on four meshes; the `18 -> 24` step changes the value by
`0.7%`).  The loop correction is negative: at pilot level `zeta_H` is
positive and `W`-independent to `0.07%`, about `13%` below the tree value,
with a finite `theta`-dependence of `0.035`.  H6 (a uniform positive lower
bound along the family) holds at pilot level in this reading.

## 4. Gauge-parameter family and the discrete Ward intertwining

The naive covariant-gauge family `H_xi = H_1 + (1/xi - 1) G^dag G` with
`G a = i p sigma + div a_5` and the frozen (`xi`-independent) ghost was added
to test Nielsen control.  Exact `xi`-independence of the `theta`-dependence of
the constant-angle functional requires the discrete intertwining
`D^dag H_1 D = K_gh^2` for the orbit map `D = (i p, P)`; with the frozen
quartet this reduces to `P^T C P = 0` for the coexact Wentzell term `C`.

| configuration (`nl = 6`, `Gamma(0.71) - Gamma(0)`, `xi in {1, 3, 1/2}`) | `xi`-spread at `p^2 = 0.25, 1, 4, 16` |
|---|---|
| quartet without the coexact Wentzell term | `2.8e-13, 1.1e-13, 3.4e-13, 2.3e-13` |
| frozen quartet with the term | `1.4e-2, 3.9e-2, 3.1e-2, 2.4e-3` (relative `0.8%`, `8%`, `44%`, `160%`) |
| `||P^T C P|| / ||K_0||`, rank of `C` | `0.076` (`nl=6`), `0.17` (`nl=12`); rank `10` |

In the naive two-`xi` run the finest-mesh `V''/4` differed by `54%` and
`42%` between `xi = 1` and `xi = 3`.  Reading: the bulk quartet plus ghosts is
exactly BRST/Ward intertwined on the lattice at every mesh (the
`xi`-independence is at rounding level), and the entire gauge-parameter
dependence comes from the frozen coexact Wentzell term, which the natural
orbit map does see (`P^T C P != 0`).  Consequences:

* Nielsen control is **not established**.  A consistent `xi`-family needs
  the BFV boundary-state sector that produces `C` (the algebraic Wentzell
  states `eta`), not the naive family; the frozen Feynman gauge is used as
  the declared prescription and `xi != 1` values are not meaningful.
* This sharpens obligation 1 of the regulator contract: at the level of the
  constant-angle functional the frozen quartet's `theta`-dependence is
  gauge-fixing dependent at order one unless the coexact term is shown to
  come with compensating boundary-state ghosts.  Until then the gauge
  response `R_G` is a declared prescription with this specific open point.

## 5. Not done

* A consistent gauge-parameter family with the boundary-state sector.
* Any Higgs mass or minimum; the full Card.
* Re-reading of the constant-angle gauge responses in a form that exhibits
  their gauge-fixing (in)dependence beyond the pilot's `nl = 6` diagnostic.

## 6. Artifact identifiers

| artifact | SHA-256 |
|---|---|
| [certificate](GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_CERTIFICATE.py) | `4FF82A98C3314C2EEDE8246AB952941A39DB456C22A8A95F60B463EDC8F165B0` |
| [result](GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_RESULT.json) | `0EE694CA76EF192213E2B855402215C29FBF584C8803BFD2100573F16390A5E7` |
| [naive-routing two-`xi` record](GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_NAIVE_ROUTING_XI_RESULT.json) | `C8742CF0B1A6F8810C9241BE2B9E265C44ACCE0709F0944E417AF8DA6751415E` (certificate `5120AD1A...`, `xi`-extended naive version) |
| [frozen BFV lattice certificate](GATE761B_REPRESENTATION_RESOLVED_FLAT_BFV_LATTICE_CERTIFICATE.py) | recorded in the result's `hashes` |
| [fermion pilot audit](GATE761B_FERMION_DERIVATIVE_BACKGROUND_PILOT_AUDIT.md) | see that audit |

Runtime: Python 3.12.13, numpy 2.3.5; `6109 s` (connected run), `5504 s`
(naive two-`xi` record).
