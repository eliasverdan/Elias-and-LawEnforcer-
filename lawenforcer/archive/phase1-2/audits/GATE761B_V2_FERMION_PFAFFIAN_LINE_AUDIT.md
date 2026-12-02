# Gate 761B fermion Pfaffian line over the Wilson loop (convention v2)

**Date:** 2026-09-03  
**Scope:** the physical spectral-flow term of the graph Pfaffian reduction
`w_1(Pf)[S^1] = SF_C(A_theta) mod 2`, evaluated for the neutral Nambu sector
and the charged `Q = -1` sector of the frozen synthetic Card under the v2
boundary sign convention  
**Canonical effect:** none; frozen files loaded by hash; v2 is noncanonical
successor status  
**Decision code:**
`761B-FERMION-PFAFFIAN-LINE__PHYSICAL-MOD2-SPECTRAL-FLOW-ZERO__NEUTRAL-PFAFFIAN-REAL-PERIODIC-POSITIVE__CHARGED-DETERMINANT-POSITIVE__REGULATOR-REPRESENTATIVE-IS-THE-ONLY-REMAINING-TERM`

## 1. Result

The Wilson-closing audit reduced the graph Pfaffian holonomy to a mod-two
spectral flow of the Riesz-continuous family `A_theta` around the Wilson
loop, with the closing automorphism `C` equal to `-1` on the far Spin(5)
spinors.  Spectral flow can occur only where the family has a kernel, and a
kernel at Euclidean four-momentum `|p| = q` exists exactly where the boundary
characteristic vanishes.  Under v2 that zero set is known completely: the
origin for the neutral sector, nothing for `q > 0` in either sector.  This
audit turns the zero-set theorem into the sign statement.

**Neutral.**  The doubled Nambu block `Khat = [[0, X_24], [-X_24^T, 0]]`
satisfies `Pf(Khat) = det X_24` (frozen pivoted Pfaffian, relative error
`3.5e-14`).  On a grid of nine momenta `0.05 <= q <= 12` and 145 angles
covering the full loop `0 <= theta <= 2 pi`:

| property | value |
|---|---|
| `det X_24` real | relative imaginary part `<= 3.4e-16` |
| `2 pi`-periodic under the Wilson rotation itself | relative error `<= 5.7e-14`; `U(theta + 2 pi) = -U(theta)` on the far long-edge spinor slots realizes the closing map's `-1` |
| sign on the grid | `+1` everywhere; by continuity and the certified zero-freeness for `q > 0` the sign is `+1` on the whole punctured domain |
| `q = 0` line | `det X_24(0, theta) > 0` for `theta` away from `2 pi Z`; at `theta in 2 pi Z` the zero has order `12` in `theta` and order `6` in `q` (log-slopes `11.99998`, `6.0000001`) |

An even-order zero does not change the sign of a real function.  Hence
`Pf Khat(q, theta) >= 0` on the closed domain, `> 0` off the origin, and the
mod-two spectral flow of the physical neutral family around the Wilson loop
is zero: **the physical neutral Pfaffian line over the Wilson loop is
trivial.**  The parity argument does not even need the branch analysis of
the origin audit: a total vanishing order of twelve forces an even number of
odd-order eigenvalue branches, so the flow is even; the origin audit's
`+-theta^2 |lambda_j|` branches show it is in fact zero crossing by crossing.

**Charged.**  The `Q = -1` matching determinant on the same grid is real
(relative imaginary part `<= 2.4e-18`), `2 pi`-periodic (`<= 1.4e-14`),
positive everywhere, with the Hermitian kernel pencil keeping exactly six
negative eigenvalues and a spectral gap `>= 0.0191`; its origin zero has
even order `6` in `theta` (log-slope `5.99999`) and order `6` in `q`.  The
charged sector therefore has no sign ambiguity and, in the boundary
reduction, no determinant phase.

**Regulator robustness.**  Shifting every bulk mass by a common
Pauli--Villars-type constant `Lambda in {0.5, 2, 5}` keeps all v2 one-family
responses positive (this is analytic for every real mass and `Z >= 0`) and
keeps the Wilson-endpoint twin pencils `G_nu`, `G_ch`, `S` positive definite
along the band at both endpoints (minima `0.0125/0.0187/0.162` at
`Lambda = 0.5` down to `0.0464/0.0070/0.0459` at `Lambda = 5`).  A heavy
Real-preserving partner of this type adds no crossing at the endpoints.

## 2. What is closed and what remains

Closed at successor level: the physical spectral-flow term of eq. (9) of the
Wilson-closing audit is zero for the lepton sectors of the synthetic Card
under v2; equivalently the Pfaffian sign can be fixed to `+` on the whole
loop by continuity from `theta = 0`, and a "pointwise positive square root"
is here not a substitute for the theorem but its consequence.

Not closed: the regulated five-dimensional graph domain, its face/corner
data and the eta/Chern--Simons representative of item 4 of the re-entry
tuple.  The reduction `w_1(Pf) = SF_C mod 2` holds for the complete
regulated family; this audit fixes the physical part of that spectral flow
to zero and shows that a Real-preserving heavy regulator field of
Pauli--Villars type does not disturb it at the endpoints.  The coloured
sectors (Dirac, determinant-valued) were not run and carry no Pfaffian sign
question.  The complex eta character of the full holonomy is a separate
quantized datum governed by the regulator contract.

## 3. Proof hygiene

No coefficient, threshold or grid criterion changes; frozen files loaded by
hash; the charged sector is evaluated in its own L/R frame realization
(frozen polarizations with Wentzell-signed coefficients), the neutral in the
all-left frame (v2 polarizations), never mixed.  Grid values fix the sign;
zero-freeness and continuity extend it, so sampling is not used as proof.

## 4. Artifact identifiers

| artifact | SHA-256 |
|---|---|
| [certificate](GATE761B_V2_FERMION_PFAFFIAN_LINE_CERTIFICATE.py) | `17BF1A2937F6E2AFECCBD6201FB266ADD019D5C098B91410950DE853231754C3` |
| [result](GATE761B_V2_FERMION_PFAFFIAN_LINE_RESULT.json) | `8BD56745B1ECC14E3329182618505FE2C49084C6F79C8E7C5B52C21146B4A274` |
| v2 atlas compact / bridge / UV / low-q results | `FD4DDB8C...`, `7DD23417...`, `A346EAC3...`, `797B1A18...` (pinned in the certificate) |
| v2 convention result | `433A3D8D7A39F8B0B79EB022A7CA404967E27638BF7F3FD9344433AF6457D5FE` |
| [Wilson-closing minimal-data audit](GATE761B_WILSON_CLOSING_AND_GRAPH_PFAFFIAN_MINIMAL_DATA_AUDIT.md) | frozen |

Runtime: Python 3.12.13, numpy 2.3.5, mpmath 1.3.0.
