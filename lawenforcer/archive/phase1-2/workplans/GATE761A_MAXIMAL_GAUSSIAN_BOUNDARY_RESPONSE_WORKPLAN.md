# Gate 761A workplan: maximal Gaussian boundary-response engine

**Date:** 2026-09-01  
**Mode:** prospective implementation and structural feasibility; no best fit  
**Canonical status:** subordinate re-entry calculation for Gate 761; this is
not Gate 762 and does not license successor geometry

**Frozen dependencies:**

- Gate 758 report, SHA-256
  `dd387713e3316bd37daa8f2ada9da236ca6c5b04b1764f1f259906f15f8d2328`;
- Gate 759 report, SHA-256
  `225f56deba513460c42139cc4e39da063103213b6c465631d44e8449c6ad1855`;
- Gate 760 report, SHA-256
  `e7cde16791628a39e52285cd70f5ae31e3661e353287302588b2a11085af5a91`;
- Gate 761 report, `EXIT X / 761-NOT-EVALUABLE`, SHA-256
  `9bcc1164bf55e37a1a7b8f23a6f0836a41088def1a9a5f37e279fbd3285e85e0`;
- Gate-761 finite-manifest audit, SHA-256
  `a61bb6b01eb2a44cac0fa76c43d7d088610053727fa6f8ce347da8e2621397d2`;
- Gate-761 continuum-core audit, SHA-256
  `aaaf0cd0515ed3e6ff57f6985150af0f2f0d9491f13a48d08a64fcb92914d719`.

## 1. Question

The Wilson line remains the Higgs order parameter.  Gate 761 proved that its
uncoupled constant-diagonal continuum potential has its global minimum at the
unbroken point `theta=0`.  The present calculation asks the next narrower
question:

> Can the complete symmetry-allowed **quadratic** response of the frozen
> two-domain theory be represented by one finite, basis-covariant and
> numerically stable determinant, and can junction coupling move the minimum
> to nonzero `theta` on an open stable set?

The junction sector may alter the potential, but it may not replace the
Wilson line as the order parameter.  A nonzero minimum would still be
Wilson-line electroweak breaking.

## 2. Frozen theory and admitted data

No fields, representations, projectors, symmetries or supports may be added.
The Gates 758--761 two-edge graph is frozen.  The calculation admits the
maximal local Gaussian data already allowed by that graph:

- both edge lengths and all six positive bulk gauge coefficients;
- all residual-gauge-invariant tangential boundary kinetics;
- all allowed normal-field-strength quadratic forms, including cross-edge
  junction blocks;
- the four Hermitian family bulk-mass matrices and every positive boundary
  fermion kinetic form;
- the five charged bridge matrices;
- the complete neutral junction kinetic form and complex symmetric `6 x 6`
  neutral mass form, including high--high, high--long and long--long blocks;
- the self-adjoint thin-boundary prescription, gauge fixing, regulator signs,
  eta/Chern--Simons branch, cutoff and subtraction convention.

All continuous entries are **matched coordinates**, not predictions.  A
synthetic card may be used for validation, but no observed Higgs, flavour,
neutrino or precision observable may select a validation point.

## 3. Required engine

For Euclidean momentum `p` and Wilson angle `theta`, construct coupled
boundary kernels for every gauge/ghost and fermion sector.  The fermion
kernel must have the schematic form

\[
 {\mathbb K}_f(p,\theta)=
 \begin{pmatrix}
 K_h(p) & \Lambda(p)\\
 \Lambda^\dagger(p) & K_l(p,\theta)
 \end{pmatrix},
\]

with a Nambu/Pfaffian form in the neutral sector.  It is not permissible to
diagonalize `K_h`, `K_l`, the bridge, kinetic forms or Majorana blocks
independently before assembling this matrix.

The registered observable is the subtracted quantity

\[
 \Delta V(\theta)=\sum_s {(-1)^{F_s}n_s\over2}
 \int {d^4p_E\over(2\pi)^4}
 \log {\rho_s(p_E,\theta)\over\rho_s(p_E,0)},
\]

where `rho_s` is a determinant or Pfaffian magnitude in a fixed eta branch.
Local theta-independent pieces must be removed before numerical integration.

## 4. Preregistered validation tests

An implementation pass requires all of the following before any physical
scan is interpreted.

1. **Manifest closure:** every Card-A block has an explicit shape,
   transformation law, Hermiticity/symmetry condition and support label.
2. **Decoupling:** zero bridges reproduce the Gate-761 uncoupled determinant
   and its `theta=0` sign theorem.
3. **Analytic anchors:** scalar/one-family limits reproduce known interval
   Dirichlet-to-Neumann and shifted-tower roots.
4. **Basis covariance:** independent allowed unitary boundary-basis changes
   leave determinant ratios invariant to `1e-10` relative accuracy.
5. **Large gauge tests:** determinant ratios are even and `2 pi` periodic to
   `1e-10` on the validation cards.
6. **Ultraviolet control:** the subtracted log determinant has the predicted
   high-momentum falloff and the integrated potential is stable when the
   quadrature cutoff is enlarged.
7. **Domain stability:** all validation cards have positive Euclidean kinetic
   forms, no integration-contour zero, and a strictly positive first physical
   pole away from the declared chiral Standard-Model modes.
8. **Neutral completeness:** both the high--high and long--long Majorana
   blocks and their relative phase/eta bookkeeping are exercised; setting
   the latter to zero is not the default card.

Failure of any item means the engine is not yet a Gate-761 re-entry.

## 5. Open-region test

Only after all validation tests pass may the engine ask whether nonzero
Wilson minima occur.  The test is deliberately topological rather than a
best fit.

- Locate a stable card with `0 < theta_* < pi` without using observed
  electroweak quantities.
- Certify a finite-radius ball in dimensionless Card-A coordinates on which
  the minimum stays interior, the Higgs curvature stays positive, the
  Euclidean kernel stays nonsingular and the first unwanted pole stays
  gapped.
- Repeat with at least two quadrature resolutions and two ultraviolet
  cutoffs.
- Report the ball in the declared coordinate norm; do not convert its volume
  into a prior-dependent probability.

A bridge-induced interior minimum proves only that coupled Wilson breaking is
possible and structurally open inside a matched EFT.  It does not prove the
observed weak scale, naturalness, flavour predictivity, or metric-bundle
derivation.

## 6. Stop rules

- **ENGINE PASS:** all eight validation items pass.
- **OPEN-BREAKING WITNESS:** after an engine pass, an interior nonzero minimum
  is certified on a finite-radius stable ball.
- **STRUCTURAL NO-BREAKING:** a sign theorem proves `theta=0` for the complete
  allowed quadratic card.
- **NOT EVALUABLE:** a required Card-A block, eta/domain convention or
  determinant construction remains undefined.

Gate 761 may be reassessed only after `ENGINE PASS`.  Gate 762 remains closed
unless the later full Gate-761 criteria, including matched RG, pole/residue
and controlled-error extraction, are also met.  No result in this subordinate
calculation by itself promotes a mass, coupling, mixing angle or lifetime.
