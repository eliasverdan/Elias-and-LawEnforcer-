# Gate 761B derivation of the gauge-consistent junction boundary structure

**Date:** 2026-09-04  
**Scope:** the one boundary term of the frozen gauge quartet that broke gauge-parameter
independence (the "coexact Wentzell factor" `p^2 C`, `C = P_W z P_W`, on the fifth
component `a5`), derived from the Card's junction data and gauge covariance; the
consistent quartet's Ward structure, gauge-parameter family and constant-angle
Wilson response; comparison with the frozen quartet  
**Canonical effect:** none; frozen quartet, Card and package loaded by hash; the
consistent quartet is a noncanonical successor construction  
**Decision code:**
`761B-JUNCTION-BOUNDARY-TERM-DERIVED__A5-TERM-IS-INDUCED-NOT-INDEPENDENT__CONSISTENT-QUARTET-EXACTLY-WARD-INTERTWINED-WITH-THE-FROZEN-GHOST__XI-INDEPENDENCE-EXACT__GAUGE-WILSON-RESPONSE-IS-THE-TRANSVERSE-RESPONSE__FROZEN-C-TERM-IS-A-GAUGE-FIXING-ARTEFACT-OF-2-TO-24-PERCENT`

## 1. Where the term comes from

The Card serializes the junction boundary data as a normal `F_{mu5}` action form.
The frozen assembly converts it to the Wentzell shear `z` and realizes it, for the
three transverse polarizations of `A_mu`, through junction boundary states `s`:

    junction value = j eta - zrange s,   penalty (1/2) s^T z^-1 s,

so that on shell `s = z E` with `E` the conormal flux (the Robin, or Wentzell,
condition `Q = q + Z E`).  The frozen quartet then (a) put the longitudinal
polarization `sigma` on the ghost (Kirchhoff) map, without boundary states, and
(b) gave `a5` a boundary mass `p^2 C` on its first-link trace.  Neither step
follows from the Card; (b) is not gauge covariant, since `P^T C P != 0`.

## 2. Derivation

On the lattice the invariant action of the longitudinal sector is

    S_inv = (1/2) (P sigma - i p a5)^dag m1 (P sigma - i p a5) + transverse F^2 terms,

with `P` the graph gradient; it is invariant under `sigma -> sigma + i p phi`,
`a5 -> a5 + P phi` for every `phi`.  Three facts fix the boundary structure:

1. **Covariance.**  The junction data act on the connection `A_mu` at the
   junction, on its internal index, for every Lorentz polarization.  The
   longitudinal `sigma` therefore lives on the transverse parameter map with the
   same boundary states and the same penalty as the three transverse
   polarizations.  The `s`-values are gauge invariant because gauge parameters
   are `j`-valued at the junction, so the penalty is invariant.
2. **No independent `a5` term.**  `F_{55} = 0`: the fifth component has no
   junction flux of its own and no boundary states.  Its junction coupling is
   induced by the `sigma` boundary states through the covariant flux
   `P sigma - i p a5`, and by nothing else.
3. **Gauge fixing.**  `G = i p Pi sigma + div a5`, with `Pi` the mass-orthogonal
   projection of `sigma` onto the ghost domain and `div = -m0^-1 P0^T m1` (minus
   the adjoint of the gradient), gives `G D = -m0^-1 K_gh` with the frozen ghost
   operator, so `H_xi = S_inv'' + (1/xi) G^dag m0 G` obeys
   `det H_xi = xi^-N det H_1` exactly, at every mesh and every twist.  The frozen
   ghost is the right ghost; the naive family failed only because of the `C` term.

One structural fact of the frozen transverse map matters for the inclusion of
the ghost domain: the map is rank deficient by four (94 parameters of rank 90 at
`nl = 6`, and `+66` per six segments), because four Wentzell-state directions
coincide with junction gauge-algebra directions.  The gauge-invariant inclusion
is through the `eta` columns only; a least-squares inclusion leaks into the
boundary states and spoils the invariance (residual `0.12`).

## 3. Verification on the frozen electroweak lattice

[GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_CERTIFICATE.py](GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_CERTIFICATE.py),
meshes `nl in {6, 12, 18}`, twists `theta in {0.71, 1.37, 2.5, pi - 0.01}`,
momenta `p in {0.25, ..., 8}`:

| check | value |
|---|---|
| `S_inv'' D = 0` | `5.1e-17` (relative) |
| `G D = -m0^-1 K_gh` (frozen ghost) | `1.7e-16` |
| `D^dag H_1 D = K_gh m0^-1 K_gh` | `1.7e-16` |
| `xi`-spread of `Gamma(theta) - Gamma(0)`, `xi in {1, 3, 1/2}` | `4.8e-12` worst, all meshes, twists, momenta |
| counting `dim sigma + dim a5 - 2 dim ghost` | `14` = number of boundary states, every mesh |

The counting says what the sector contains: after the BRST cancellation the
longitudinal, fifth-component and ghost fields leave exactly the fourteen junction
boundary states as physical content.

## 4. Consequences

**The constant-angle gauge response is the transverse response.**  The
consistent quartet's `W(theta) - W(0)` equals the frozen quartet *without* its
`C` term to seven digits at every mesh, twist and momentum.  Since the Hodge
pairing makes `(1/2) W_C(m1) - (1/2) W_gh` exactly `theta`-independent, the
gauge Wilson response is

    R_G(theta) = (3/2) W_T(theta) + const,

three transverse polarizations and nothing else.  The frozen `C` term added a
spurious `theta`-dependent piece:

| `p` | frozen / consistent (all four twists) |
|---|---|
| `0.25` | `1.005` |
| `0.5` | `1.024` |
| `1` | `1.073` |
| `2` | `1.139` |
| `4` | `1.19` |
| `8` | `1.24` |

Indicatively integrated with the protocol weight `q^3 dq / 8 pi^2` on the
sampled momenta, the response drops by `11%` (`theta_0 = 0.71`: `0.0206 -> 0.0183`;
`1.37`: `0.0451 -> 0.0401`; `2.5`: `0.0174 -> 0.0155`).  The `theta`-shape is
preserved (the ratio is nearly `theta`-independent), the normalization is not.

**The induced `a5` junction form is not the frozen one.**  Eliminating the
`sigma` boundary states from `H_1` induces on `a5` a boundary form that is
negative semidefinite (largest eigenvalue `0`, smallest `-0.056 p^2` at every
mesh), whose overlap with the frozen `+p^2 C` is negative and shrinks with the
mesh (`-0.69`, `-0.37`, `-0.25` at `nl = 6, 12, 18`).  The frozen term has the
wrong sign, the wrong shape, and no continuum counterpart.

**Gauge-parameter control.**  Nielsen control is established for the consistent
quartet: the `theta`-dependence of the constant-angle functional is exactly
`xi`-independent.  This closes the gauge-parameter half of obligation 1 of the
regulator contract for the constant-twist lattice quartet; the derivative
background is the remaining half (below).

## 5. What must now be re-read

* **Constant-angle gauge responses** built on `R_G = 3/2 W_T + 1/2 W_C - 1/2 W_gh`
  with the `C` term (the enhancement-angle and zero-fibre certificates, the H6
  constants) carry the `0.5`--`24%` artefact in their `W_C` piece.  Their
  structural conclusions (kernel ranks, joint-limit bounds, continuity) live in
  the transverse and ghost sectors and are unaffected; the normalization of the
  integrated response is `11%` high.
* **The kinetic residue.**  The derivative-background pilot used `m1c = m1 + C`
  for `a5`.  Dropping `C` reproduces the consistent quartet at constant angle,
  but on a spatially varying background the boundary-state sector need not be
  `eps`-independent, so the consistent `zeta_1^G` requires the coupled
  `(sigma, a5)` block with the covariant gradient.  An attempt to run it
  (2026-09-04, work in progress, not certified) exposed a further point: an
  order-by-order test of the lattice Ward identity, `S_inv(eps) D(eps) = 0`
  with `S_inv = H_1 - G^dag G` read off from the `xi`-family, shows the frozen
  pilot's Hessian is exact at orders `eps^0` and `eps^2` but not at order
  `eps^1`: the relative residual is `2.5e-2, 5.0e-2, 1.0e-1, 2.0e-1` at
  `k = 0.05, 0.1, 0.2, 0.4`, i.e. linear in `k`, largest in the transverse
  rows.  The pilot couples the modes `p` and `p +- k` through
  polarization-diagonal blocks in a per-mode polarization basis, neglecting the
  `O(k)` rotation between the bases, and its `-2 ad F` term is an averaged
  discretization.  Since `zeta_1` is the `O(k^2)` coefficient, an `O(k)` error at
  `O(eps)` enters it directly.  A rebuild in a fixed Cartesian basis from the
  exactly covariant lattice field strength
  `F_l = (d_mu V) V^-1 - a^L + V a^R V^-1` is under way; its quadratic part
  contains, besides `|F^(1)|^2`, a lattice correction `h [a5, d_mu A5]` inside
  the linear term, two curvature terms (`<F^bg, [a5, U a^R]>` and
  `(h/2) <F^bg, [a5, d_mu a5]>`) and an `eps^2` `a5` mass, and the Ward
  identity carries junction terms at `O(eps k)` where the algebra is broken.
  Until that is complete, every gauge `zeta_1^G` in the ledger (frozen and
  connected re-read) carries the `O(eps k)` mode-coupling error of the frozen
  pilot in addition to the `C` term; the constant-angle results of this audit
  are unaffected (they use no mode coupling).

## 6. Artifact identifiers

| artifact | SHA-256 |
|---|---|
| [certificate](GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_CERTIFICATE.py) | `98631CFA658CCEB18978917A1F2B4ADBC9D572767987E258628472646B9FB061` |
| [result](GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_RESULT.json) | `DF7CCA9F61C3D4206CE2457C632A4A680528B56E83836460C479312474C058AE` |
| [gauge pilot certificate (frozen lattice machinery)](GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_CERTIFICATE.py) | `4FF82A98C3314C2EEDE8246AB952941A39DB456C22A8A95F60B463EDC8F165B0` |
| frozen BFV lattice certificate, assembly, Card, package | recorded in the result's `hashes` |

Runtime: Python 3.12.13, numpy 2.3.5; `56 s`.
