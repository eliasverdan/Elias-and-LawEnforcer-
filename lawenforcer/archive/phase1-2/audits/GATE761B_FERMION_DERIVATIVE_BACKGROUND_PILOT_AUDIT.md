# Gate 761B fermion derivative-background pilot (neutral, charged, coloured)

**Date:** 2026-09-03  
**Scope:** the fermion-loop contribution to the Wilson-angle kinetic residue
`zeta_1` in every fermion sector of the assembly protocol
(`Xi_F = -2 R_e - 6 R_u - 6 R_d - R_N`), computed in the same
derivative-background construction as the gauge pilot; and the coloured
sectors' zero-freeness under the v2 boundary sign convention  
**Canonical effect:** none; frozen engines and Card loaded by hash; the v2
convention remains a noncanonical successor  
**Decision code:**
`761B-FERMION-DERIVATIVE-BACKGROUND-PILOT-PASS__EXACT-BULK-TWIST-EQUIVALENCE__COLOURED-SECTORS-ZERO-FREE-UNDER-V2__SHIFT-INVARIANT-CONNECTED-FORM-REQUIRED__FERMION-ZETA1-SMALL-NEGATIVE-W-INDEPENDENT__ZETA-H-1.72-1.76-WITH-THE-CONNECTED-GAUGE-RE-READ`

## 1. Construction

[GATE761B_FERMION_DERIVATIVE_BACKGROUND_PILOT_CERTIFICATE.py](GATE761B_FERMION_DERIVATIVE_BACKGROUND_PILOT_CERTIFICATE.py)
transcribes the frozen engines exactly and adds only the background:

* **Background.** `A_5 = theta(x)/L` on the `(d, s)` doublet of the long edge,
  generator `J = [[0, 1/2], [-1/2, 0]]`, carried in the bulk of the edge; the
  far end is untwisted.  For constant `theta_0` this is the frozen far
  rotation `exp(theta_0 J)` exactly (equivalence `1.2e-15` in every sector,
  for either sign of `J`: the determinants are even in `theta`).
* **Modes.** `theta(x) = theta_0 + eps cos(kx)` couples `p` to `p +- k` in
  the constant-coefficient transfer `exp(L G(eps))` of each family; the
  junction kinetic terms, the far Wentzell terms and the high edge are
  `x`-local and carry the mode momentum `|p_n|`.
* **Sectors.** Neutral: chart-free `24 x 24` Nambu block with the v2 all-left
  frame (`Pf Khat = det X24`), weight `-1`.  Charged: `Q = -1` matching
  matrix in the L/R frame with Wentzell-signed coefficients, weight `-2`.
  Up and down: the frozen coloured engine's aliases of the `Q = -1` API,
  charged-frame signing, weights `-6` each.  Mode-major reordering puts the
  centre mode in one contiguous `24 x 24` block; at `eps = 0` the blocks
  reproduce the frozen engines to `7.7e-15`.
* **Second order.** Exact: the transfer's Taylor coefficients `T_0, T_1, T_2`
  come from the block-triangular (Frechet) exponential, and `A_1, A_2` are
  exact polynomial coefficients of the three-mode operator.  (Central finite
  differences with step `1e-4` on entries of size `e^{13}` lose eight digits;
  that version showed a spurious `5%` curvature mismatch and `1e-3`
  imaginary parts.)
* **Momentum integral.** Continuum, `20` radial by `4` angular Gauss nodes,
  `|p| <= 10.7/L`, `k in {0.1, 0.2}`, two angles `theta_0 in {0.71, 1.37}`.

## 2. The shift-invariance requirement (new)

The far-end Wentzell terms `|p| Z` make individual pieces of the second-order
integrand grow linearly in `|p|` although their `k = 0` sum decays
exponentially (the relative-determinant bound).  Under a sharp cutoff on
`|p|` such single-momentum pieces `f(|p|) + g(|p +- k|)` produce a
routing-dependent surface term of order `Lambda^3 k^2`: the naive
`Gamma_2(k) - Gamma_2(0)` had a `k`-coefficient whose `p^3`-scaled tail was
`0.4154 p^2 + 0.02` (fit to four digits, `theta`-blind), a cubic
divergence that no five-dimensional operator can produce.

The exact remedy uses the shift identity.  Writing `F(a, b)` for the
contribution of one neighbour mode at momentum `b` to the second-order
coefficient of the centre mode at momentum `a` (half the bulk two-hop term
plus the boundary link), the per-volume coefficient equals, under any
shift-invariant regularization,

\[
 \Gamma_2(k)-\Gamma_2(0)
 = \tfrac12 \int\! \frac{d^4p}{(2\pi)^4} \sum_{n=\pm}
   \bigl[F(q_0,q_n)+F(q_n,q_0)-F(q_0,q_0)-F(q_n,q_n)\bigr],
\]

and the bracket vanishes identically on every additive piece `f(a) + g(b)`.
With it the integrand is exactly real (imaginary parts `1.9e-17`, against
`9.5e-4` for the naive form) and its tail decays faster than `1/p^3`:

| `p` | naive `d p^3/k^2` | connected `d p^3/k^2` |
|---|---|---|
| 4 | `6.68` | `-6.4e-3` |
| 6 | `14.98` | `8.5e-4` |
| 8 | `26.61` | `6.1e-4` |
| 10 | `41.57` | `4.3e-4` |
| 13 | `70.23` | `2.8e-4` |

The same test on the gauge pilot (mesh `nl = 6`, `theta_0 = 0.71`,
`k = 0.1`) shows the artefact is not confined to the fermion sectors: the
naive gauge tail `d p^3/k^2` is `-1.42` while the connected tail is `-0.98`
(`p = 4`) to `-0.75` (`p = 13`), a difference of about `0.5 k^2/p^3`; the
raw integrated value shifts only by `-7e-3` (`-0.7007 -> -0.7077`), but the
tail coefficient that fixes the clause-B' subtraction changes materially.  The
gauge pilot is therefore re-read in the connected form (see the gauge pilot
audit); the combined row below uses the connected-form gauge values, with
the superseded naive-routing combination shown for comparison.

## 3. Results

| quantity | `theta_0 = 0.71` | `theta_0 = 1.37` |
|---|---|---|
| curvature check `Gamma_2(0)` vs `V''/4` | `0.023740` vs `0.023734` (`2.4e-4`) | `0.009219` vs `0.009248` (`3.1e-3`) |
| `zeta_1^F` raw, `k -> 0` | `-0.01387` | `-0.00928` |
| by sector (neutral, charged, up, down) | `-0.0013, -0.0017, -0.0055, -0.0054` | `-0.0006, -0.0011, -0.0037, -0.0037` |
| `k`-dependence (`k = 0.1, 0.2`) | `-0.01380, -0.01358` | `-0.00917, -0.00885` |
| UV tail coefficient `c` (plateau `p >= 8`) | `4.4e-4` (decaying, spread `3.3e-4`) | same to `1.2e-5` |
| linear coefficient `a_lin` per unit cutoff | `2.2e-5` | `2.2e-5` |
| `zeta_1^F` subtracted at `mu* = 1/L` | `-0.01409` | `-0.00949` |
| family point `W = 4 W_0` (raw, `k = 0.1`) | `-0.01381` | -- |
| gauge `zeta_1` (`xi = 1`, connected re-read, subtracted) | `-0.2646` | `-0.2298` |
| **`zeta_H = zeta_tree + zeta_1^G + zeta_1^F`** | **`1.7213`** | **`1.7607`** |
| (with the superseded naive-routing gauge values `+0.0088`, `+0.0434`) | `1.9947` | `2.0339` |

Readings:

* The fermion loops lower the kinetic residue by about `1e-2`, roughly `40%`
  of it from each coloured sector, and the correction is `W`-independent to
  `0.5%` along the predeclared family.
* The fermion `k`-coefficient has no measurable linear cutoff term: the
  `theta`-blind bulk-coupling renormalization found in the gauge sector
  (`-0.078` per unit cutoff) has no fermion counterpart at this precision,
  and the clause-B' subtraction moves `zeta_1^F` by `2e-4`.
* `zeta_H` stays positive at both angles, about `13%` below the tree value
  `2` once the gauge pilot is read in the connected form; the residual
  `theta`-dependence (`0.04`) is the gauge sector's.

## 4. Coloured zero-freeness under v2

On `theta in {0, 0.71, 1.37, pi, 2.5}` and `55` momenta in `[0.01, 12]`,
both coloured matching determinants are real (relative imaginary part
`1.5e-18`) and positive throughout, and the kernel pencil
`[[b_h + Omega_h, Lambda], [Lambda^dag, b_l + Omega_l]]` has inertia `(6, 6)`
with minimum gap `3.63e-3` (up) and `3.64e-3` (down).  This closes the
"coloured sectors not run" gap of the spectral gate at grid level; the
coloured sectors' own interval atlas remains a separate item.

## 5. Not done

* Nielsen control is a gauge-sector notion; fermion loops are
  gauge-parameter independent at one loop.
* Higher orders in `eps` and `k`; a coloured interval atlas; any Higgs mass
  or minimum.
* A consistent gauge-parameter family (see the gauge pilot audit, section 4).

## 6. Artifact identifiers

| artifact | SHA-256 |
|---|---|
| [certificate](GATE761B_FERMION_DERIVATIVE_BACKGROUND_PILOT_CERTIFICATE.py) | `965B3C8995E3E2CB5E2A923ED3EAB058919E0452205B6064A7CDF7E71F8A591D` |
| [result](GATE761B_FERMION_DERIVATIVE_BACKGROUND_PILOT_RESULT.json) | `A4A911D81D5900D7276478D0CFEE8D838DBE3D8B0767692C21AA9A2E9A75258B` (combined block read against the connected gauge result; earlier run `3B50E8B4...`) |
| [v2 convention](GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py) | `4C5CCF441DE6E77127BC655063D709153B5DCA3AA0B0CBD8F4B759CA7866FF07` |
| [neutral interval core](GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py) | `EFD67C329565535F7B20C9453A1223853713BB671E830D2A02956E4A8BC53232` |
| [Q=-1 engine](GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py) | `F16286EFEEC12CDA26ED5024D71B89ABA8327C3D733C92C6A58768D0D9F1A8AD` |
| [Card](GATE761A_SYNTHETIC_VALIDATION_CARD.json) | `B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65` |

Runtime: Python 3.12.13, numpy 2.3.5; `318 s`.
