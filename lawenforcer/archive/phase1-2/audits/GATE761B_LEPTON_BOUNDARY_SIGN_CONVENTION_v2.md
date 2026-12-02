# Gate 761B lepton boundary sign convention v2

**Date:** 2026-09-02  
**Scope:** the successor of the variational sign fixed by equations (8b) and
(12) of the Gate-761A charged-lepton domain map, with the one-family free
massive anchors as the check, and the resulting zero-freeness of both lepton
characteristics on the frozen synthetic Card  
**Canonical effect:** none; the frozen v1 domain map, engines, Card and
thresholds are unchanged and are loaded by hash; the convention is installed
explicitly by `GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py`  
**Decision code:**
`761B-LEPTON-BOUNDARY-SIGN-V2__KINETIC-TERMS-CARRY-THE-CHIRALITY-SIGN__ONE-RULE-TWO-FRAME-REALIZATIONS__SYNTHETIC-CARD-ZERO-FREE-IN-BOTH-SECTORS`

## 1. Result

The domain map's uniform relation `y_b + pR_b x_b = 0` (its eq. 12) together
with the right-handed Darboux pair `y_b = -epsilon_b psi_L` (its eq. 8b) gives
every boundary kinetic term the sign appropriate to a left-handed source.  For
a right-handed source the bulk-induced junction response is negative (the
sign-anchor audit's closed form `W_R`), so the one-family pencil
`qZ_J + W_R` has a real zero near `q = 1/Z_J` for every positive Card.  These
are the certified charged zeros and the twelve neutral Wilson-endpoint zeros.

The repaired convention is one rule:

> every kinetic-type boundary term of a Weyl source, the bulk-induced response
> and the Wentzell coefficient alike, carries the chirality sign of that source
> in the frame in which the source is written.

Because the two lepton engines use different frames, the rule has two
realizations of the same boundary conditions.  In the charged `L/R` frame the
bulk response of a right-handed slot is already negative, so the Wentzell
coefficient of every right-handed slot enters with `-1`.  In the neutral
all-left Nambu frame every field has been conjugated to a left-handed one, so
every response must be positive and every Wentzell coefficient keeps its
positive Card value; this is the right-handed Darboux pair with the sign
`y_b = +epsilon_b psi_L`.  Both realizations impose the same far relation
`L_s = -qZ R_s`; they differ only in the frame-dependent sign of the Yukawa
bridge, Hermitian in the charged frame and antisymmetric in the Nambu frame.

Under this convention the frozen synthetic Card is zero-free in both sectors
on the compact band at real momentum:

| sector | statement | evidence |
|---|---|---|
| charged | no real zero of the matching determinant on `0.03<=q<=8` at nine Wilson angles and on `0.005<=q<=0.4` at three angles; the Hermitian kernel pencil has exactly six negative eigenvalues everywhere with spectral gap `>= 0.01145` | layer C/E of the certificate |
| neutral, `theta=pi` and `theta=0` | the twin block factors as `D x` Hermitian pencil; `G_nu`, `G_ch` and the Schur complement `S` are positive definite along the band (minimum eigenvalues `0.0113`, `0.0267`, `0.208` at `pi`; `0.0113`, `0.967`, `0.979` at `0`); no direct-summand determinant changes sign; the Majorana `N_hR2,3` block keeps `det >= 0.2006` | layer C/D/E |
| neutral, interior | the smallest relative singular margin of the native block at nine interior angles is `6.07e-7`, attained at the band edge `q=7.9` at every angle and increasing monotonically away from it: the earlier strip dips are gone and the residual floor is band-edge conditioning of the `D` factor | layer E |

The former nine residual strips, the twelve endpoint double zeros and the 17
charged sign changes were convention zeros.  No Card coefficient was changed
to remove them.

## 2. The anchors

The check is the free massive one-family edge of length `L`, mass `m`,
far Wentzell coefficient `Z`, junction coefficient `Z_J`, with
`c = cosh(kappa L)`, `s = sinh(kappa L)/kappa`, `kappa = sqrt(q^2+m^2)`.

1. **Sign rule in the v1 frame.**  For a left-handed junction source the
   engine response is `W_L = (qZ(c+ms)+qs)/(q^2Zs+c-ms) > 0`; for a
   right-handed one it is `W_R = -1/W_L < 0`.  The certificate reproduces this
   on the frozen engine at `q in {0.3, 2, 6}` for all four neutral channels:
   `nu_hL`, `N_lL` positive, `N_hR`, `L_lR` negative.  The sign of the response
   is the chirality of the junction source; a pencil `qZ_J + W` with `Z_J > 0`
   can therefore vanish only when `W < 0`.
2. **Positivity under v2.**  With the v2 polarizations installed on the
   frozen interval core, the `12 x 12` neutral response is positive definite on
   the band at `theta in {0, pi/2, pi}` (minimum eigenvalue `0.00702`).  The
   `d` channel becomes `|W_R|` exactly; the `s` channel, whose far end is
   right-handed, becomes `W_s' = (q^2Zs+c+ms)/(qZ(c-ms)+qs) > 0` with no pole
   on the band.  The closed forms agree with the engine to `2.5e-5` relative.
3. **Single-family pencils.**  Under the charged realization every one-family
   pencil is `-qZ_J + W_R < 0` (right-handed slot) or `qZ_J + W_L > 0`
   (left-handed slot); under the neutral realization every pencil is
   `qZ_J + |W| > 0`.  All 21 Card channels (three families of the long `d`,
   long `s`, high `nu` and high right-handed slots in both frames) are zero-
   free and pole-free on `0.02<=q<=14`.
4. **Dirac pair, charged frame.**  Ordering the twelve junction slots as
   left-handed `(ell, s)` against right-handed `(e, d)`, the kernel pencil is
   `[[P, X],[X^dagger, -N]]` with `P` and `N` positive definite and the Yukawa
   bridge coupling only across the two groups, so
   `det = (-1)^6 det P det(N + X^dagger P^-1 X)` cannot vanish.  The
   certificate verifies the inertia `(6,6)` and the gap along the band at
   nine angles (gap `0.0114` at `theta=0` rising to `0.0543` at `pi`).  The
   response-flipped alternative (v2 polarizations applied to the charged
   frame) is **not** a realization of the rule: it makes the bridge
   Hermitian between same-sign blocks and produces six bridge-dominated
   zeros at `theta=pi` in `0.088<=q<=0.119` (probe record in the sign-anchor
   audit's successor notes); it is rejected.
5. **Dirac pair, neutral frame.**  The antisymmetric bridge `(lambda, -lambda^dagger)`
   of the all-left Nambu twin block is healthy exactly with same-sign
   kinetic blocks, which v2 supplies: `S = G_ch + lambda^dagger G_nu^-1 lambda`
   is a sum of positive operators.
6. **Majorana singlet.**  The isolated `N_hR2,3` Nambu block is unchanged in
   sign and magnitude (`det >= 0.2006`, one sign along the band).

## 3. What changes in each engine

Neither frozen engine is edited.  The convention module supplies:

- **charged frame** (`GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py` matching
  matrix): the configuration transform `wentzell_signed`, which negates
  `Z_short_PsiR`, `Z_long_Lm_1_2`, `Z_junction_long_ell`,
  `Z_junction_high_e` and the `N_hR` block of `Z_neutral6`.  Equation (12)
  of the v1 map becomes `y_b + chi_b pR_b x_b = 0` with `chi_b = +1` for a
  left-handed and `-1` for a right-handed source slot.
- **neutral all-left frame** (`GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py`
  core): `install_neutral(core)` replaces `right_polarization` by
  `[[0, I],[+epsilon I, 0]]` (eq. 8b with `y_b = +epsilon_b psi_L`) and
  replaces the long-edge polarizations so that the `y` row of the
  right-handed slot is `-L_d` at the junction and `+L_s` at the far end.
  Equation (12) keeps its form because every conjugated source is
  left-handed.

Mixing the two realizations, or applying either one only to some edges,
describes a different operator and is excluded.

## 4. What is and is not established

Established, on the frozen synthetic Card under v2: the six anchors above;
charged zero-freeness with an analytic inertia argument and scans at nine
angles; neutral zero-freeness on both Wilson endpoint lines by positivity of
the twin pencils; positivity of the Majorana block; interior margins that
show no dip on a `9 x 300` grid.

Not established: interval-certified zero exclusion of the neutral interior
cells under v2.  The frozen atlas machinery was run under v1 and would have
to be rerun with the convention installed; the certificate uses point
evaluations there and records them as such.  The origin null-space
classification, the Pfaffian orientation and the regulator items of the
assembly protocol's stop line are untouched by this document.

## 5. Proof hygiene

No coefficient was fitted or changed.  The convention was fixed by an
independently checked free massive anchor (one family, both chiralities) and
is applied to every configuration and every edge of both engines.  The
frozen v1 files are loaded by SHA-256 pin.  Sampling is not used as proof:
the zero-freeness statements rest on the sign-definite pencil structure, and
the scans are reported as consistency checks.

## 6. Artifact identifiers

| artifact | SHA-256 |
|---|---|
| [convention module](GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py) | `4C5CCF441DE6E77127BC655063D709153B5DCA3AA0B0CBD8F4B759CA7866FF07` |
| [certificate](GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2_CERTIFICATE.py) | `F705BBF1FF71BD38933C3698FA40501DE4BBB21D8FAEB9E34BABEE5B5F87DE7C` |
| [result](GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2_RESULT.json) | recorded in the remaining-dynamics ledger |
| [v1 domain map](GATE761A_QMINUS1_CLOSED_QUADRATIC_FORM_DOMAIN_MAP.md) | superseded convention; file unchanged |
| [sign-anchor audit](GATE761B_LEPTON_WENTZELL_SIGN_ANCHOR_AUDIT.md) | `B12D947A486B280722451C0B7FCCABE26EF02FDFF4A25828C40C3992AA4129D4` |
| interval core | `EFD67C329565535F7B20C9453A1223853713BB671E830D2A02956E4A8BC53232` |
| neutral engine | `C72769098C2FB79DF2F0F80863675145B3E726AF036C640910CD5EEF649B05AB` |
| parent engine | `F16286EFEEC12CDA26ED5024D71B89ABA8327C3D733C92C6A58768D0D9F1A8AD` |
| synthetic Card | `B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65` |

Runtime: Python 3.12.13, numpy 2.3.5, mpmath 1.3.0.
