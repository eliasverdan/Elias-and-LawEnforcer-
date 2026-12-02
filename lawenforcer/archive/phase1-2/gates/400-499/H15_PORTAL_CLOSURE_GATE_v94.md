# The H15/m_H closure gate: derived coefficients, the matching-norm theorem, and the fork-blocked verdict (v94)

**Gates 419 + 420 - 2026-08-03**
**Certificates:** `scripts/419_h15_spectral_traces.py` (21/21),
`scripts/420_h15_threshold_closure.py` (16/16); numpy only.
**Addresses:** item 1 of PHENO_CLOSURE_WORKPLAN.md - the gate-400
re-posed residual (compute the portal quartics from the committed
spectral action against the signed target Delta_req = +0.10..+0.12).

## Executive verdict

**Outcome (c) of the declared exit criteria: the closure is blocked by
one precisely identified missing coefficient - the boundary-norm fork
`n` of the matching-norm theorem (sc.419 X1).**  Everything else is now
derived: the derived boundary band BRACKETS the committed checkpoint,
the committed-anchor branch closes within the declared-mass scheme band
(+0.040 vs +-0.052; +0.005 in the perturbative-b fork), the lock branch
fails outside it (-0.102), the portal running provably anti-closes, and
the derived tree threshold is negligible.  No m_H postdiction at the
0.1% level exists; a +-0.05-class CONDITIONAL closure does.

## 1. Declared content (stated, not derived)

ONE H15 in (15,2,2) with the tied bidoublet structure mirroring the
seed: per adjoint direction A, the Dirac-block term
H_A x T^A x G1 + (eps Hbar_A eps^T) x T^A x G2 - two family spurions,
exactly as the seed carries (Y1, Y2).  sc.410 H1 (H15 is NOT an inner
fluctuation) stands; this is a field-content declaration in gate 342's
"renormalizable alternative" sense.  Additional declared inputs: one
point on the two-parameter angle family (reference points displayed;
headline numbers family-independent where stated), and the committed
y_nu texture-scale (Resolution 2, y_D^(3) ~ 3e-3).

**The second bidoublet is NOT declared and NOT needed** (sc.419 S2):
the gate-347 two-spurion predictive reduction is refuted directly on
the committed anchors in the up-scale-nu setting (gen-1 miss factor
~2e2, the up-scale extension of gate-347's obstruction), so the
completion is forced to the four-spurion branch - which the tied Phi +
tied H15 already carry.

## 2. What is derived (all trace-level, regression-locked)

- **T15 Clebsch and gate-347 regressions:** quark:lepton = 1:-3 exact;
  the gate-347 sum rules hold exactly in the two-spurion
  specialization (sc.419 C2/S1).
- **Kinetic structure:** no Phi-H15 kinetic mixing (colour-traceless,
  exact); adjoint-diagonal; the closed-form 4x4 background metric
  matches the exact trace metric including the tilde-cross terms
  (sc.419 K1/L0).
- **The canonical lock (sc.419 L1):** canonical spurion norms obey
  exact sum rules ||yhat1||^2 + ||yhat2||^2 = g4^2/2 and
  ||ghat1||^2 + ||ghat2||^2 = 4 g4^2 (factor 8 = colour-trace ratio
  tr 1_4 / tr T^2).  Only spurion SHAPES are free.
- **THE MATCHING-NORM THEOREM (sc.419 X1; the central new result):**
  the canonical norm of the light direction that matches a given
  Yukawa set at Lambda is DIRECTION-INDEPENDENT,
  n^2 = (2/g^2) sum_f [P_f^2 + Q_f^2]
      + (3/8g^2) sum_f [(yu-ynu)_f^2 + (yd-ye)_f^2],
  P = (3yu+ynu)/4, Q = (3yd+ye)/4.  At the committed run-up anchors
  n^2 = 0.5486: exact unit-canonical matching at Lambda is IMPOSSIBLE.
  The unit-norm (pure-top) boundary is y_t(Lambda) = g4 sqrt(2/3) =
  0.5422 vs the committed run-up 0.4015 - a 35% boundary tension whose
  mixing-cosine reading REDERIVES the g.388 "y_eff = 0.66 fossil"
  structure from the trace normalization.
- **The derived light-Higgs quartic (sc.419 P3):** family-independent,
  lambda_ell(Lambda) = (1/2g^2)[3 tr yu^4 + tr ynu^4 + 3 tr yd^4 +
  tr ye^4](Lambda) x s^4, i.e. the TWO-POINT BAND
  {0.0884 (committed-anchor scale, s = 1), 0.2937 (lock scale,
  s = 1/n = 1.35)} - vs committed {0, 0.0176} and the sc.410
  unified-seed 0.2203.
- **The ell-chi portal COLLAPSE (sc.419 Q2; the direct answer to
  gate 400's re-posed residual):** under the committed low-scale
  seesaw (y_nu << y_u) the light-Higgs--Hom-line portal is
  y_nu^2-class suppressed: kappa(ell-chi) = 5.5e-06.  The unified
  limit y_nu -> y_u recovers sc.410's kappa = 0.147 exactly.
  **The kappa ~ 0.82 candidate is NOT derivable from the chi channel;
  the committed seesaw itself removes it.**
- **The complete heavy portal spectrum (sc.420 C):** the exact
  closed-form canonical Hessian at the ell-background gives all 124
  heavy modes; sum c^2 = 11.92; light block regression-locked to the
  master identity sum c^2 = 12 lambda^2 (so beta-additions read
  sum c^2/16pi^2).
- **Derived Z6-type couplings (sc.419 Z1):** |Z6| <= 0.01 on the
  family => tree threshold -sum Z6^2 = -1.2e-4, NEGLIGIBLE: gate
  400's candidate (c) (O(1)-mixing tree term) is not realized by the
  derived couplings on the decoupling ray.

## 3. The sign theorem (sc.420 D1) - a gate-400 correction

The scalar-portal beta-addition is a sum of squares (positive), and
the committed chain integrates DOWNWARD from a fixed Lambda boundary:
a positive beta-addition therefore LOWERS lambda_PS(M_KK) and WIDENS
the positive Delta_req.  **The portal RUNNING channel anti-closes.**
Gate-400 candidate (b)'s annotation "positive-definite in beta, i.e.
the right sign automatically" is corrected (its magnitude arithmetic
kap = sqrt(d_req LOOP/(n LSPAN)) is unaffected).  Closure can only
come from the boundary and the matching terms.  The Lambda-frozen
portal-running variant (labelled upper bound) lands at
lambda_PS(M_KK) ~ -0.8..-1.2: displayed, not used.

## 4. The verdict table (sc.420 H)

| chain variant | lambda_PS(M_KK) | miss vs -0.030 |
|---|---:|---:|
| committed zero boundary, committed scheme | -0.147 | +0.117 |
| committed Morse boundary, committed scheme | -0.131 | +0.101 |
| derived committed-anchor boundary (fork lo) | -0.070 | +0.040 |
| derived lock boundary (fork hi) | +0.072 | -0.102 |
| derived committed-anchor bd, perturbative-b | -0.035 | +0.005 |
| derived lock bd, perturbative-b | +0.102 | -0.132 |

Tree threshold -1.2e-4; finite matching band +-0.052 from the DECLARED
heavy-mass pattern (M_A in [1/2, 2] M_KK) - the single largest scheme
uncertainty; the declared masses are the EW-hierarchy-class input
certified irreducible in sc.409-418.

- The derived band brackets the checkpoint; the exact-closure boundary
  lambda*(Lambda) = 0.140 corresponds to Yukawa-scale factor
  s* = 1.123 inside the fork (1, 1.35).
- On the committed-anchor branch the chain closes WITHIN the band
  (+0.040 vs +-0.052), and to +0.005 in the perturbative-b fork - a
  CONDITIONAL closure at +-0.05-class lambda precision (roughly
  +-10 GeV-class in m_H, nowhere near the 0.1% measurement).
- On the lock branch it fails outside the band (-0.102).

**Why (c) and not (a)/(b):** not (a) because the in-band closure holds
only on one branch of an unresolved DERIVED fork and its precision is
the band, not 0.1%; not (b) because the failure is not a fixed
quantified factor - the derived band brackets zero miss.  The one
precisely identified missing object: the resolution of the n-fork
(which normalization of the light-Higgs Yukawa block at Lambda is
physical: the committed anchor tower or the unit-canonical spectral
lock), with the declared heavy-mass pattern setting the residual band.

## 5. Consequences recorded

1. Gate 400's re-posed residual is ANSWERED: the derived chi-portal is
   5.5e-6, not 0.82; the closure burden moves to the boundary.
2. The g.388 "y_eff fossil" is re-derived as the X1 matching-norm
   invariant - it was the spectral lock showing through the committed
   chain, not a mutually-tuned artifact only (gate 400's L2 exposure
   of the PAIRING stands; the VALUE now has a derivation).
3. The m_H chain's status changes from "missing +0.10 source" to
   "two-branch derived boundary bracketing the target": the missing
   object is one normalization bit, not a coupling.
4. For the predictions ledger: m_H closure = CONDITIONAL
   (on the n-fork resolution + declared masses), band-level.
