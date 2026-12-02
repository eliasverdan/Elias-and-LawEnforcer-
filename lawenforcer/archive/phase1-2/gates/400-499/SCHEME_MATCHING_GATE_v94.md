# The scheme-matching gate: spectral-action vs committed normalizations (v94)

**Gate 421 - 2026-08-03**
**Certificate:** `scripts/421_scheme_matching.py` (12/12; numpy only)
**Addresses:** item 2 of PHENO_CLOSURE_WORKPLAN.md (hygiene layer for
the H15/m_H closure, gates 419/420).

## Exit deliverable met

A quantified scheme band is attached to every item-1 number, AND two
documented inconsistencies are recorded (the "or" branch triggered as
well): (i) gate-400 candidate (b)'s sign annotation, (ii) the X1
boundary-norm tension.

## 1. The convention map (exact identities, no residual factors)

- `F0 g^2 = pi^2/2` and `C = F0/8pi^2 = 1/(16 g^2)` (N_g = 12 per PS
  factor) - exact.
- The derived quartics land in the committed PS-chain convention
  `V = (lambda/2)|H|^4` with NO leftover conversion: unified-seed
  `lambda = (T4/T2^2) g^2/2 = 0.2203` (sc.410 G2 reproduced); the
  sc.419/420 background parameter is the |H|-modulus
  (`V4(x lhat) = (lambda/2) x^4`), locked by the 12 lambda^2
  light-block regression (sc.420 C4).
- Canonical-lock closed forms: `y_t^can(Lambda) = g yhat/sqrt(2 T2)`;
  the boundary relation `lambda(Lambda) = y_t(Lambda)^2` holds to 0.03%
  at the seed point (the NCG-style boundary condition, now a derived
  identity of the committed trace data).
- Field redefinitions: none needed off-diagonal (Phi-H15 kinetic mixing
  exactly zero); the only redefinitions are the per-sector lock
  rescales (`sum ||yhat||^2 = g^2/2`, `sum ||ghat||^2 = 4 g^2`).

## 2. The 0.2203-vs-{0, 0.0176} decomposition (item-2 deliverable 2)

| step | value | nature |
|---|---|---|
| unified seed | 0.2204 = g^2/2 | derived (shape-invariant closed form) |
| x 4/3 (nu-split lock) | 0.2939 = 2g^2/3 | STRUCTURAL: the committed low-scale seesaw empties the nu column (colour 4 -> 3+1) |
| x n^4 = 0.301 (X1 norm fork) | 0.0884 | STRUCTURAL: committed-anchor scale vs unit-canonical lock |
| vs committed Morse 0.0176 | factor 5.0 (committed-scale) / 16.7 (lock) | GENUINE RESIDUAL: two different functionals |

- **Convention part: ZERO.**  Both numbers live in the same
  (lambda/2)|H|^4 convention.
- **Morse/zero-boundary physics part:** the committed boundary
  {0, 0.0176} is the Morse-index trace of the committed metric-Higgs
  chain - a DIFFERENT functional from the spectral-action quartic
  trace.  The residual factor 5.0/16.7 between the two functionals is
  real and is recorded, not dissolved.  Resolving which functional
  supplies the physical boundary is the same open bit as the sc.420
  n-fork (they are two faces of one question: what is the physical
  normalization of the light-Higgs sector at Lambda).

## 3. The vector-threshold side (item-2 deliverable 3)

- **Both heavy-vector patterns are now DERIVED from their kinetic
  metrics with the same Killing vectors** (not merely recorded):
  elementary (flat Delta metric) 1 : 1 : 5/2 and composite
  (crossed-composite sigma-model metric) 1 : 1 : 5, each with 9 broken
  (8 degenerate at gR = g4: 6 X + 2 W_R; plus Z_R) and 12 unbroken.
  The factor 2 in the Z_R channel is a pure kinetic-metric scheme
  effect.
- D_L/D_R impact: the Z_R log shifts by ln(2)/2, i.e.
  Delta(alpha^-1) = 0.055 per unit Z_R one-loop coefficient (gate-344
  class coefficients => up to ~0.39).  G6-P stays PARKED; this is a
  scheme band, not a physics decision.
- **Unification forks** vs the derived N_g = 12 module unification
  (g4 = gL = gR at Lambda): committed-conformal spread 14.2%
  (permanent, carried explicitly; primary reading); perturbative
  minimal-content 5.3% (near-unification); H15-content 5.9%.

## 4. The scheme band on the item-1 numbers (exit deliverable)

Every sc.420 verdict-table row carries:

```
lambda_PS(M_KK) = [branch value]
                  +- 0.052   (declared heavy-mass pattern, ln 2)
                  +- 0.020   (two-loop slop, gate-400 (d) class)
   n-fork spread   0.142     (STRUCTURAL fork - never averaged)
   pert-b fork    +0.035     (displayed separately)
```

The structural n-fork dominates the additive bands, which is exactly
why sc.420's verdict is (c) (fork-blocked) rather than (a).

## 5. Documented inconsistencies (recorded, not silently repaired)

1. **Gate-400 candidate (b) sign annotation.**  "Positive-definite in
   beta, i.e. the right sign automatically" is FALSE under the
   committed downward integration: a positive beta-addition LOWERS
   lambda_PS(M_KK) and widens the positive Delta_req (sc.420 D1).
   The candidate's magnitude arithmetic is unaffected.  Closure must
   come from boundary/matching terms, and does (sc.420 B).
2. **The X1 boundary-norm tension.**  The committed run-up anchor
   tower sits at n = 0.741 of the unit-canonical spectral lock - a
   35% Yukawa-scale fork (y_t(Lambda): 0.4015 committed vs
   g4 sqrt(2/3) = 0.5422 lock).  This is the derived re-reading of
   the g.388 "y_eff = 0.66" fossil, and it is THE object blocking a
   sharp m_H statement (sc.420 H1).
