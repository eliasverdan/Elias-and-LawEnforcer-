# Gate 761B Wilson-endpoint zero classification audit

Date: 2026-09-02  
Status: **NONCANONICAL, DECISIVE; classification `unwanted state` for the
frozen synthetic Card; charged-sector zeros certified**  
Result:
`PASS_ENDPOINT_ZEROS_ARE_LEPTON_RESPONSE_CROSSINGS__SPACELIKE_POLES__CHARGED_SECTOR_ZEROS_CERTIFIED`  
Companions:
`GATE761B_NEUTRAL_WILSON_ENDPOINT_ZERO_CLASSIFICATION_CERTIFICATE.py` and
`GATE761B_NEUTRAL_WILSON_ENDPOINT_ZERO_CLASSIFICATION_RESULT.json`  
Canonical/frozen files changed: none.

## 1. Hard verdict

The twelve certified zeros of the corrected neutral characteristic (nine at
`theta = pi`, three at `theta = 0`) are **eigenvalue crossings of the Hermitian
Euclidean junction response of the long-edge lepton multiplet `L_m`**, one per
family per crossing type.  In Minkowski signature each is a pole of the
neutral boundary two-point function at spacelike momentum `p^2 = -q*^2`
(units of the inverse long length), i.e. a tachyonic direction; on the compact
edges every such mode is normalizable.  For the stop clause of the
remaining-dynamics ledger the classification is **unwanted state**.

The same channel drives the **charged** sector: the parent engine's charged
matching determinant is real and has certified sign changes at nine real
momenta for `theta = pi` and eight for `theta = 0` inside the compact band.
The Card's "charged lepton response: pass" was a magnitude slice and never
tested this.  The frozen synthetic Card therefore fails the no-unexpected-zero
spectral gate in both sectors.  This is a property of the Card's long-edge
lepton boundary data, not of the neutral Nambu reduction.

## 2. Mechanism

By the realness-lemma factorization, at either endpoint

\[
 \det A=-\det D_\nu\,\det D_{ch}\,\det(W_\nu+K_\nu)\,\det S(q),
 \qquad
 S(q)=W_{ch}+\bar K_L+\lambda^\dagger (W_\nu+K_\nu)^{-1}\lambda,
\]

where `W_nu + K_nu` is the Hermitian junction response of the high-edge
`nu_hL` channel and `S(q)` is the Hermitian effective junction response of the
long-edge lepton channel (`L_lR -> L_lR` at `theta = 0`, the Wilson-swapped
`N_lL -> L_lR` channel at `theta = pi`) dressed by the Yukawa bridge.
`W_nu + K_nu` is positive definite on the whole compact band (smallest
eigenvalue `0.011`), so `det A = 0` exactly when `S(q)` has a zero eigenvalue,
or when `det D_ch S` vanishes across a pole of the channel response.  `S(q)`
is the effective Euclidean boundary quadratic form of the junction lepton
field after the bulk and the `nu_hL` channel are integrated out; a real
Euclidean momentum where it degenerates is a spacelike pole of the boundary
propagator.

The bare channel response `W_ch + conj K_L` is **negative definite up to
`q ~ 6.26`** at both endpoints and its three eigenvalues cross zero one family
at a time above that.  The Yukawa dressing adds three low-momentum crossings
at `theta = pi`, and the swapped channel has a response pole inside each of
strips 4--6.

## 3. The twelve zeros

`q*` is the bisection root of the twin-block determinant; `k` the crossing
eigenvalue index of `S`; `dmu/dq` its slope; `|v|^2` the family weights of the
crossing eigenvector; "pole" says whether `det D_ch` changes sign inside the
strip.

| strip | angle | `q*` | crossing family weights `|v|^2` | `dmu/dq` | pole inside strip | kernel support (two vectors) |
|---:|:---:|---:|---|---:|:---:|---|
| 1 | `pi` | `0.129248277` | `(0.84, 0.13, 0.03)` | `-1.40` | no | `A:nu_hL+B:L_lR`, `B:nu_hL+B:N_lL` |
| 2 | `pi` | `0.157363772` | `(0.08, 0.91, 0.01)` | `-1.14` | no | same sectors |
| 3 | `pi` | `0.170435316` | `(0.01, 0.00, 0.99)` | `-0.85` | no | same sectors |
| 4 | `pi` | `4.605023816` | `(1.00, 0.00, 0.00)` | `+66.3` | yes | `B:N_lL`, `B:L_lR` |
| 5 | `pi` | `4.848180369` | `(0.00, 0.73, 0.27)` | `+45.4` | yes | `B:L_lR+B:N_lL` |
| 6 | `pi` | `5.255964021` | `(0.00, 0.04, 0.96)` | `+60.2` | yes | `B:L_lR+B:N_lL` |
| 7 | `pi` | `6.242458272` | `(0.00, 0.24, 0.76)` | `+0.141` | no | `B:nu_hL+B:L_lR+B:N_lL` |
| 8 | `pi` | `6.904426240` | `(0.00, 0.72, 0.28)` | `+0.135` | no | `B:L_lR`, `B:nu_hL+B:N_lL` |
| 9 | `pi` | `7.026458871` | `(1.00, 0.00, 0.00)` | `+0.148` | no | `B:L_lR`, `B:nu_hL` |
| 7 | `0` | `6.242020248` | `(0.00, 0.24, 0.76)` | `+0.141` | no | `B:nu_hL`, `B:L_lR` |
| 8 | `0` | `6.904329838` | `(0.00, 0.72, 0.28)` | `+0.135` | no | `B:L_lR`, `B:nu_hL` |
| 9 | `0` | `7.026403432` | `(1.00, 0.00, 0.00)` | `+0.148` | no | `B:nu_hL+B:L_lR` |

Three crossing types appear, each once per family:

- **low momentum, `theta = pi` (strips 1--3):** the bare swapped channel is
  negative (`-0.09` to `-0.13`) but the Yukawa dressing
  `lambda^H (W_nu+K_nu)^{-1} lambda` is large because the `nu_hL` response is
  small (`0.05`--`0.11`), and lifts one eigenvalue through zero; the slope is
  negative;
- **pole-adjacent, `theta = pi` (strips 4--6):** the swapped Dirichlet block
  `D_NL` is singular inside the strip, the channel response passes through
  infinity and returns through zero within `0.02` in `q`; the large positive
  slopes record the steep return;
- **bare high-momentum crossings, both endpoints (strips 7--9):** the direct
  and swapped channel responses become positive one family at a time near
  `q = 6.27, 6.94, 7.05` (bare) and the dressed roots sit at
  `6.242, 6.904, 7.026`, almost identical at the two endpoints because the far
  Wilson rotation decouples at large `q`.

At each zero the native block has a two-dimensional kernel (two singular
values at `1e-13` to `1e-11`, the third at `0.007`--`0.26`).

## 4. Minkowski reading, residue and normalizability

- **Pole.**  `det X_24(q*, theta_end) = 0` at real Euclidean `q*` means the
  Euclidean boundary problem has a nontrivial solution at four-momentum
  `p_E^2 = q*^2`, i.e. the boundary two-point function has a pole at
  Minkowski `p^2 = -q*^2 / L^2`.  In synthetic units (`L = 1`) the
  tachyonic mass parameters are the `q*` above.
- **Residue.**  Near `q*` the singular part of the propagator is carried by
  the crossing eigenvector `v` of `S`, with strength `1/(dmu/dq)`; the slopes
  above give its sign and size.  The determinant has order two because the
  twin partner `B` is singular together with `A`.
- **Normalizability.**  Both edges are compact intervals of lengths `0.25` and
  `1`, so every matching solution has finite norm; there is no continuum
  subtlety of the kind that arises at the origin.

## 5. Charged sector

The charged matching matrix of the parent engine is
`[[N_h, 0, D_h, 0], [0, N_l, 0, D_l], [B_h, Lambda, I, 0], [Lambda^H, B_l, 0, I]]`
and factorizes as `det D_h det D_l det [[B_h+Omega_h, Lambda], [Lambda^H,
B_l+Omega_l]]` with `Omega = -D^{-1} N`; the kernel is Hermitian and the
`det D` factors are real by the same lemma, so the charged determinant is
real (observed relative imaginary part at most `8e-14`).  The certificate
assembles it from the reviewed interval core's outward `N`, `D` balls at the
exact endpoints and encloses its determinant at the two ends of each sign
change bracket found on a grid of spacing `0.01`.

| angle | certified zero brackets in `q` | count |
|:---:|---|---:|
| `pi` | `[0.52,0.53]`, `[1.62,1.63]`, `[2.24,2.25]`, `[4.60,4.61]`, `[4.84,4.85]`, `[5.25,5.26]`, `[6.29,6.30]`, `[6.95,6.96]`, `[7.06,7.07]` | 9 |
| `0` | `[1.52,1.53]`, `[2.22,2.23]`, `[4.60,4.61]`, `[4.85,4.86]`, `[5.25,5.26]`, `[6.29,6.30]`, `[6.95,6.96]`, `[7.06,7.07]` | 8 |

Every bracket has both disc enclosures excluding zero with opposite real
signs and passes the factorization and Hermiticity guards.  These charged
zeros are simple (the charged determinant is not a square) and lie near the
neutral roots of strips 4--9, because the long-edge lepton channel response
`B_l + Omega_l` is the common origin: its eigenvalues at the low bracket ends
show exactly one small eigenvalue crossing zero in each of the high-momentum
brackets.

## 6. What is and is not decided

Established: the mechanism, the sector, the family assignment, the Minkowski
location and the normalizability of every certified neutral zero; the
existence of real zeros of the charged characteristic at both Wilson
endpoints.

Not decided from frozen data: whether the sign of the long-edge polarization
convention ("sign-reversed at the long far end") is physically correct.  A
wrong relative sign would produce the same signature.  The parent engine's
anchors validated that convention and the crossings appear in the charged
sector independently of the Nambu real map, so the classification as a Card
property is the reading consistent with the frozen artifacts.  Under the
programme's rules the frozen synthetic Card now fails domain stability
(`T7`-type) in both sectors; the stop clause applies to this Card.

## 7. Provenance

| file | SHA-256 |
|---|---|
| `GATE761B_NEUTRAL_WILSON_ENDPOINT_ZERO_CLASSIFICATION_CERTIFICATE.py` | `12768FFF8690CD6DFB1AF968902736371BE54362BB53B65737531F08FB943E4A` |
| `GATE761B_NEUTRAL_WILSON_ENDPOINT_ZERO_CLASSIFICATION_RESULT.json` | `6CBC9251F68ACE0A00C6518D06DDFD574DB39E481A314CD99A26CE0F9E462F5F` |
| pinned double-zero result | `3AE51DAAF287E56EBD57481F04D3549AA910D520C89BB3F8EE831F77DADBA64E` |
| pinned realness-lemma result | `3552E8AF84041B83D21849E29B0CA324E37020A4F8A625A886314626A67AF601` |

Runtime: Python 3.12.13, numpy 2.3.5, vendored mpmath 1.3.0 at 50 interval
digits.  The audit's own hash is intentionally not embedded in itself.
