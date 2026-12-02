# Gate 751 UV-defect activation, Higgs firewall and inflow workplan (v94)

**Date:** 2026-08-28  
**Dependency:** Gate 750, `sc750-42444fdbf88ed05404c9`  
**Mode:** four-question no-fit closure test

## Purpose

Gate 750 proves that the shared-bulk completion fails: the mandatory
`|D5 Delta|^2` term produces a full-rank Higgs Hessian of order `g5^2 w^2`.
It leaves a strict ultraviolet defect or a factorized cycle as the leanest
possible change of course.  This gate asks whether either structure is
actually forced by the metric-bundle programme, whether the projected
Majorana carrier is activated, whether defect locality removes every
positive-power-`w` Higgs term, and whether the resulting fixed-point quantum
theory preserves Gate 748 particle triality.

The four questions are kept logically separate.  A conditional consistency
theorem for a declared defect is not counted as a derivation of that defect or
of its nonzero vacuum.

## Frozen candidate and scope

- Retain Gate 749's `Spin(5)/Spin(4)` Wilson-line Higgs and Gate 750's endpoint
  automorphisms.
- Replace the failed bulk `Delta in (4,4_5)` by a field supported strictly at
  the colour/lepton-breaking endpoint, transforming only as the surviving
  boundary `(1,1,2_R)` representation and carrying `q_PA=1`.
- Retain the minimal Gate 750 fermion bookkeeping: two five-dimensional
  Dirac `(4,4_5)` multiplets per family with opposite first-end intrinsic
  signs and the same second-end sign, for three families.
- Treat `Z3_PA` as an exact finite symmetry coupled to a background field for
  the anomaly test.  A merely classical selection rule is insufficient.
- Do not select a radius, warp factor, boundary mass, scalar potential
  coefficient, Chern--Simons level, Higgs mass or Majorana scale by fit.

## Required tests

1. Trace every claimed physical interval, fixed defect, factorized cycle,
   warp profile and endpoint parity back to the currently certified metric
   data.  Classify each as derived, conditional representation, or new input.
2. Search the current spectral, boundary and RG ledgers for a sign theorem or
   boundary condition that forces a nonzero defect `Delta` vacuum.  Projection
   to `rank Delta <= 1` must not be confused with activation.
3. Prove or refute the following strict-defect firewall statement:

   > Local higher-dimensional gauge invariance forbids every local operator
   > containing an undifferentiated Wilson Higgs `A5`, including
   > `w^n A5^2` for `n>0`; nonlocal dependence on a boundary scale enters only
   > through bounded reflection/holonomy data and approaches a boundary
   > condition at large `w`, so it contains no positive power of `w`.

   The proof must distinguish exact absence of positive powers from absence
   of the finite `O(R^-2)` Wilson potential.
4. Compute localized continuous-gauge and `Z3_PA` anomaly characters at each
   endpoint for the frozen doubled three-family spectrum.  Do not infer local
   cancellation from the integrated four-dimensional spectrum.  If inflow is
   needed, exhibit the allowed bulk term, its quantized coefficient and its
   transformation under compensated particle triality.  An adjustable
   Chern--Simons counterterm is not a derivation.
5. State what changes if the high and low sectors instead live on factorized
   cycles, including which portals would be required for Yukawa and Majorana
   matching.

## Preregistered kills

- **K1 -- geometry import:** drawing a physical interval or UV brane does not
  show that the metric bundle forces it.
- **K2 -- zero/one conflation:** a one-dimensional allowed carrier can still
  sit at `Delta=0`.
- **K3 -- suppression/zero conflation:** exponential or inverse-power
  suppression is not an exact vanishing theorem for positive powers unless a
  Ward/locality argument establishes the asymptotic expansion.
- **K4 -- local/nonlocal conflation:** the remnant shift can forbid local
  `A5` polynomials while leaving a finite Wilson-line potential.
- **K5 -- integrated/local anomaly conflation:** zero total four-dimensional
  anomaly does not imply zero anomaly at each fixed point.
- **K6 -- arbitrary inflow:** a freely chosen or incorrectly quantized
  Chern--Simons level cannot be used to repair the model.
- **K7 -- classical triality:** the baryon Ward theorem is not exact until
  the localized finite-symmetry anomaly is trivial or cancelled by a defined
  invertible bulk phase.
- **K8 -- missing fields:** boundary Yukawas, Majorana mediators, regulator
  fermions and defect states must appear in the anomaly and RG ledgers.
- **K9 -- fit:** no small overlap, boundary mass, warp exponent, activation
  coefficient or inflow level may be adjusted to obtain the desired answer.

## Preregistered exits

- **EXIT D:** the present metric data force the defect/factorization and its
  nonzero activation, while the exact Higgs firewall and all endpoint quantum
  Ward identities close without a fit.
- **EXIT S:** a declared strict defect has an exact positive-power-`w`
  firewall and a consistent particle-triality quantum completion, but its
  geometric origin or activation remains underived.
- **EXIT F:** the geometry/activation remain inputs and either a positive
  power of `w` or a nontrivial uncancelled endpoint anomaly survives.
- **EXIT N:** no candidate architecture passes even conditionally.
- **EXIT X:** dependency, source, representation or certificate integrity
  fails.

## Stop rule

Select EXIT S only if the positive-power theorem is all-orders structural and
the endpoint anomaly calculation closes for a specified spectrum without a
chosen continuous parameter.  Record `defect not derived` and `activation not
derived` even if both quantum-consistency tests pass.  Do not promote a
conditional architecture to the metric-bundle theory.
