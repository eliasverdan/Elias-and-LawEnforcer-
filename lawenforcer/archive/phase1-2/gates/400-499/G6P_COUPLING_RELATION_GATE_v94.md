# The G6-P gate: the one predicted gauge-coupling relation -- and its kill-level refutation (v94)

**Gate 426 - 2026-08-03**
**Certificate:** `scripts/426_g6p_coupling_relation.py` (9/9; numpy
only).
**Addresses:** item 4 of QUADRATIC_SECTOR_WORKPLAN.md -- G6-P (parked
at gate 339, scheme-bounded at sc.421 V2) EXECUTED with the gate-342
exact heavy vectors and the sc.423 derived scalar pattern.

## Executive verdict

**Outcome (a) -- and the comparison is a quantified negative (a
successful outcome by the workplan's own rules): the relation is
predicted, fork-robust, and EXCLUDED at ~460 sigma-equivalents.**  The
derived N_g = 12 spectral unification (g4 = gL = gR at Lambda_det)
with the committed (Lambda, M_KK) is NOT RG-realized in any declared
scheme fork; the recorded 14.2% conformal tension is now a kill-level
number.  Predictions-ledger row 11 records it with the (already-fired)
falsification condition.

## 1. Anchor consistency -- and the parity split (A)

- The measured low-scale couplings run up to M_KK give
  **g3(M_KK) = 0.6640 and g2(M_KK) = 0.5701 -- exactly the committed
  g4 and gL anchors**: those anchors ARE the measured run-ups (colour
  matches SU(4) directly, left matches SU(2)_L).
- **The committed gR = 0.570 is the PARITY postulate, not the measured
  composition:** inverting the committed alpha_1 matching
  (alpha_1^-1 = (3/5)alpha_R^-1 + (2/5)alpha_4^-1) at M_KK demands
  gR = 0.458 (a 24% split).  This is exactly why G6-P was parked, now
  displayed as a number.
- Gate-344 finite constants regressed: +1/(12 pi), -1/(4 pi).

## 2. The relation (B)

**Design lever:** in gate-344's closed forms the scalar logs
ln(M_Delta3/mu) - ln(M_H2/mu) enter D_L and D_R IDENTICALLY, so

```
D_R - D_L  =  [PS running] + (-4 + 42 ln(m_X/mu) + 42 ln(m_WR/mu))/(12 pi)
```

is free of BOTH kappa_Delta and the heavy-doublet mass -- only the
gate-342 EXACT vectors (m_X = g4 w/sqrt2, m_WR = gR w/sqrt2) enter,
under the two declared w-identifications.  The PS running of the
difference is nearly universal (bR - bL = 0 conformal, 2/3 in both
perturbative forks):

| fork | w-id | D_L(M_t) | D_R(M_t) | D_R - D_L |
|---|---|---:|---:|---:|
| conformal (primary) | w=MKK | 11.00 | 49.41 | 38.41 |
| conformal (primary) | mX=MKK | 10.58 | 50.68 | 40.10 |
| pert minimal | w=MKK | 24.77 | 64.43 | 39.67 |
| pert minimal | mX=MKK | 24.35 | 65.70 | 41.35 |
| pert H15 | w=MKK | 24.14 | 63.81 | 39.67 |
| pert H15 | mX=MKK | 23.72 | 65.07 | 41.35 |

**Prediction: (D_R - D_L)(M_t) = 39.9 +- 1.5** (all six variants).

## 3. The comparison (C)

Measured (committed low-scale anchors): D_L = 20.71, D_R = 82.23,
D_R - D_L = 61.52.  Equivalently, the relation predicts

```
alpha_s(M_t) = 0.0240 [0.0228, 0.0253]   vs measured 0.1083
```

(alpha_3^-1 predicted 41.7 vs measured 9.23): **excluded at ~460
sigma-equivalents** (alpha_s-class measurement error; 14.7 theory-band
units).  Per-channel diagnostics: D_L misses +10 (conformal, the
14.2% tension) / -4 (perturbative, the ~5-7% side); D_R misses -25 to
-16 (dominated by the parity-vs-composition split); the kappa_Delta
band [0.1, 4pi] moves individual channels by only +-0.1 and cancels
exactly in the headline.

## 4. Consequences recorded (D)

1. **G6-P is un-parked as a quantified negative.**  Any future
   unification claim must move the scales, change the matter content,
   or reinterpret the N_g = 12 equality as a non-RG statement (a
   boundary normalization identity rather than a running-coupling
   condition).  The committed conformal reading survives only WITHOUT
   RG unification.
2. The committed anchors' split personality is now explicit: g4 and gL
   are measured run-ups; gR is the parity postulate (24% from the
   measured composition) -- the D_R channel is where the LR-parity
   theorem chain (strong CP) meets the gauge data.
3. Predictions-ledger row 11 added; falsification condition ALREADY
   FIRED and recorded as such (the programme's honest gauge-sector
   negative, per the ground rule that a rigorous negative is a
   successful outcome).

---

## Postscript (2026-08-04, gate 446: the mandated reinterpretation is EXECUTED)

`G6P_REINTERPRETATION_GATE_v94.md` (script 446, 20/20).  The N_g = 12 equality is RETIRED AS PHYSICS, RETAINED AS BOOKKEEPING: N_g = 12 = 3 gens x 2 (16-index) x 2 (KO doubling); the 16/45 carry PS indices (2,2,2)/(8,8,8) exactly (SO(10)-completeness avatar); the only surviving physical avatar is the equal-shift differential content (rem:unification's structural non-unification prediction).  All three escape doors of consequence 1 are closed: no scale (conformal gap monotone-growing; perturbative meeting e^96 x M_KK), no complete content, no scheme (c ~ 1e9).  The SS1 parity split is adjudicated SHARPER: the parity gauge leg is refuted at EVERY scale <= Lambda (Delta supplies 1.3 of the required 21.3 alpha^-1 units, 17x short); gR(M_KK) = 0.458 is data-forced.  Strong CP survives EXACTLY (real couplings CP-even, zero phase to arg det) -- the SS4.2 worry is resolved.
