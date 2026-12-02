# Gate 761B lepton Wentzell sign-anchor audit

Date: 2026-09-02  
Status: **NONCANONICAL, DECISIVE DIAGNOSTIC; no convention adopted, no frozen
file changed**  
Result:
`PASS_WENTZELL_SIGN_IS_THE_DECISIVE_CONVENTION__CHIRALITY_RULE_CLEARS_CHARGED_AND_THETA0__THREE_THETA_PI_DIRAC_CROSSINGS_REMAIN`  
Companions:
`GATE761B_LEPTON_WENTZELL_SIGN_ANCHOR_CERTIFICATE.py` and
`GATE761B_LEPTON_WENTZELL_SIGN_ANCHOR_RESULT.json`

## 1. Question

The classification audit left one open call: are the certified tachyonic
zeros of the frozen synthetic Card a property of its parameter values, or of
the sign with which the boundary (Wentzell) kinetic terms enter the frozen
domain map `GATE761A_QMINUS1_CLOSED_QUADRATIC_FORM_DOMAIN_MAP.md`?  The
programme's no-fit rule allows a convention repair only when it is fixed by an
independently checked free massive anchor and applied to every configuration,
so the question is answered here with one-family anchors and labelled
counterfactuals.

## 2. Hard verdict

**The zeros are a consequence of the frozen sign convention, not of the Card's
values.**

1. The bare junction response of an edge is, per family, with
   `kappa = sqrt(q^2 + m^2)`, `c = cosh(kappa L)`, `s = sinh(kappa L)/kappa`
   and far kinetic coefficient `Z`,

   \[
    W_R(q)=-\frac{q^2 Z s + c - m s}{q Z (c + m s) + q s}\quad
    \text{(right-handed junction source)},\qquad
    W_L(q)=-\frac{1}{W_R(q)}>0\quad\text{(left-handed)}.
   \]

   Both closed forms reproduce the frozen engines to relative `1.2e-4` (the
   residual is the dropped off-diagonal far coupling), and on all four neutral
   channels the sign of the response equals the chirality of the junction
   source: positive for `nu_hL` and `N_lL`, negative for `N_hR` and `L_lR`.
   `W_R -> -1` as `q -> infinity` and `W_R -> -infinity` as `q -> 0` on the
   opposite-projector long edge.

2. Under the frozen uniform relation `y + pRx = 0` the junction pencil of a
   right-handed-source Dirac channel is `q Z_J + W_R(q)`: it is `-49.4`,
   `-34.8`, `-23.7` at `q = 0.02` for the three lepton families and
   `q Z_J - 1 + o(1)` at large `q`, so it has exactly one real zero near
   `q = 1/Z_J = 6.897` (`7.043`, `6.743`, `6.430`) for **every positive Card**.
   No parameter choice avoids it.  This is the origin of the high-momentum
   neutral zeros (strips 7--9) and of the charged zeros near `6.3`, `6.96`,
   `7.07`.

3. The one-family health table over the two long internal components shows
   the incompatibility directly: the `d` channel (right-handed at the junction)
   is zero-free only with the opposite junction sign, the `s` channel
   (left-handed at the junction) only with the frozen one.  A single uniform
   sign cannot serve both chiralities.

4. Counterfactual on the full Card, **chirality-signed rule** (negate the
   Wentzell coefficient at every right-handed source slot: `Z_short_PsiR`,
   `Z_long_Lm_1_2`, `Z_junction_long_ell`, `Z_junction_high_e`, the `N_hR`
   block of `Z_neutral6`):

   | quantity | frozen | chirality-signed |
   |---|---:|---:|
   | charged sign changes, five Wilson angles | `8 + 9 + 9 + 9 + 9 = 44` | `0` |
   | neutral twin-block sign changes, `theta = 0` | `3` | `0` |
   | neutral twin-block sign changes, `theta = pi` | `9` | `3` |

   The three surviving `theta = pi` crossings sit at `q = 0.089`, `0.109`,
   `0.119`, i.e. at `lambda_ii / 0.78` for the three neutral Yukawa entries
   (`0.07`, `0.08`, `0.09`): they are Yukawa-dressed Dirac crossings of the
   Wilson-swapped, massless-like `L` channel (response `~ -1.75 q`) against
   the `nu` channel (response `~ +0.38 q`), a `q^2 - lambda^2` structure where
   a healthy Dirac pair would give `q^2 + lambda^2`.  They implicate the
   relative sign between the `nu`--`L` pairing and the kinetic terms in the
   all-left Nambu frame, the same class of question the Nambu relative-sign
   audit settled for the Majorana singlets.

5. The domain map itself states that its variational sign is "one newly fixed
   realization, not a convention already selected by Gates 758--761" and that
   mixing conventions edge by edge describes a different operator.  A
   chirality-dependent sign is such a different operator.  Adopting it is a
   canon-level decision on the domain map, the engines and the Card semantics,
   and is **not** made here.

## 3. Why the uniform sign fails

The Green form `omega_b = epsilon_b (psi_L^dagger phi_R - psi_R^dagger phi_L)`
is chirality-odd.  The map's Darboux pairs (its equations 8a, 8b) absorb that
sign into the definition of `y_b` for right-handed sources, which makes the
transfer bookkeeping uniform, but the boundary action `x_b^dagger p R_b x_b`
of a right-handed Weyl source carries the opposite sign of `sigma_E . p`
relative to a left-handed one in the helicity frame.  Writing `y + pRx = 0` for
both chiralities therefore pits a positive Wentzell term against a negative
bulk response in every right-handed channel; the free one-family anchor of
section 2 exhibits the resulting real zero for any positive coefficients.

## 4. What the counterfactual establishes and what it does not

Established: the sign is decisive; the chirality-signed rule passes the free
anchors of both chiralities, clears the whole charged sector at five angles and
the neutral `theta = 0` line, and reduces the neutral `theta = pi` zeros from
nine to three of a different, Yukawa-dressed type.

Not established: that the chirality-signed rule is the physically correct
convention; that the remaining three crossings are removable by a second sign
(the `nu`--`L` pairing) rather than being a genuine feature of the
opposite-projector long edge at `theta = pi`; and anything about interior
Wilson angles under the counterfactual.  The frozen engines, Card and domain
map are unchanged.

## 5. Decision items

1. Decide the Wentzell sign convention in the domain map (chirality-signed
   versus uniform), with the one-family anchors of this audit as the
   independent check the no-fit rule requires.
2. Settle the `nu`--`L` pairing sign in the all-left Nambu frame by the same
   anchor method, then re-test the neutral `theta = pi` line.
3. Only then judge a Card by certified zero-freeness of both characteristics.

## 6. Provenance

| file | SHA-256 |
|---|---|
| `GATE761B_LEPTON_WENTZELL_SIGN_ANCHOR_CERTIFICATE.py` | `D6152D8F34D553B14E8C9882D17BF5BF9DBFC974CAEDD8616DDB00964175AF3F` |
| `GATE761B_LEPTON_WENTZELL_SIGN_ANCHOR_RESULT.json` | `600AED0C411C5809E3CE28B9D434BDC2ED140B1BF740E1BE210671B937FDD938` |
| pinned classification result | `6CBC9251F68ACE0A00C6518D06DDFD574DB39E481A314CD99A26CE0F9E462F5F` |

Runtime: Python 3.12.13, numpy 2.3.5, vendored mpmath 1.3.0.  The audit's own
hash is intentionally not embedded in itself.
