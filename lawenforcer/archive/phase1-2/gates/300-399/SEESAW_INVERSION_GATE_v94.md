# The seesaw inverts: M_R is forced, and the obstruction is a scale (v94)

**Gate 365 - 2026-07-29**
**Certificate:** `scripts/365_seesaw_inversion_analytic.py` (6/6)
**Follows:** `CLEBSCH_RELAXATION_GATE_v94.md` (Gate 364)
**Status: OVERTURNS Gate 364's conclusion.**

---

## The observation

For invertible `Y_nu` the seesaw relation inverts:

    m_nu = -(v/sqrt2) Y_nu M_R^-1 Y_nu^T      <=>      M_R = -(v/sqrt2) Y_nu m_nu^-1 Y_nu^T

So `M_R` is **not a free matrix to be fitted**. Given `Y_nu` -- which the charged
sector fixes, because `Y_nu = H0 - 3F` lives on the same pencil -- and the
observed light spectrum, `M_R` is *determined*. There is nothing to search over.

That single fact explains Gate 363 retrospectively. Those variants relaxed the
*texture* of a matrix with no freedom to relax: once `Y_nu` and `m_nu` are fixed,
the admissible `M_R` is a point, not a family. The 1.85x that "general symmetric
M_R" appeared to buy was the optimiser finding marginally better *charged* fits,
not better neutrino ones.

---

## The construction

Take any charged-sector solution. Let `U_e` diagonalise `Y_e Y_e^dagger`, and set

    V = U_e * U_PMNS(target),        m_nu = V diag(t) V^T,
    M_R = -(v/sqrt2) Y_nu m_nu^-1 Y_nu^T.

Then the light neutrino masses **and all four PMNS observables**, Dirac phase
included, are reproduced *identically* -- verified to 1e-14 relative on masses and
to machine precision on the mixing, from arbitrary charged-lepton bases.

*(Takagi convention matters here and cost one iteration: for `m = V Sigma V^T` the
eigenvectors of `m m^dagger` are the columns of `V`, not `V*`. Writing
`V* Sigma V^dagger` reproduces the masses but scrambles the PMNS, which is exactly
how the first run failed.)*

**Therefore the two-dimensional span {H0, F} is NOT the obstruction, and Gate
364's conclusion is overturned.** That conclusion rested on three consistent nulls
and a convergence pattern, and was flagged there as "not a proof". The proof went
the other way.

---

## What is actually violated: the scale

| | charged chi^2 | forced ||M_R|| / M_KK | excess over thm:weld |
|---|---:|---:|---:|
| best charged fit (no scale penalty) | **8.6794** | 1.5744e+06 | **+5.601 dex** |
| scale penalty, weight 0.25 | 626.65 | 1.8011e+04 | +3.659 dex |
| scale penalty, weight 1.00 | 4044.07 | 6.1795e+01 | +1.194 dex |
| scale penalty, weight 4.00 | 7619.05 | 5.0663e+00 | **+0.108 dex** |

thm:weld permits `[0.43, 3.95] x M_KK`, i.e. up to ~2.2e10 GeV. At the best
charged fit the forced right-handed scale is **8.83e15 GeV**.

The number is physically legible: ~1e16 GeV is exactly where a conventional
seesaw sits, since the observed neutrino masses with O(1) Dirac Yukawas require
`M_R ~ 1e14 - 1e16`. The model's compactification scale `M_KK ~ 5.6e9` is roughly
**five and a half orders of magnitude too low to host the seesaw its own Yukawa
sector demands**.

The trade-off curve is a genuine Pareto frontier. The weld bound can be brought
to within 0.108 dex -- but only at charged chi^2 = 7619. Both ends fail, and this
is the mechanism behind Gate 362's observation that the joint fit sits at 5x the
sum of its sector infima: the right-handed scale and the charged spectrum pull on
the *same* pencil parameters in opposite directions.

---

## Corroboration: Gate 363's V5 was under-converged, provably

The construction gives an explicit point with charged chi^2 = 8.6794 and the
neutrino masses exact, so for the 12-residual mass problem with a general `M_R`
and free scale,

    inf V5  <=  8.6794.

Gate 363 measured V5 = 410.61 -- under-converged by a factor of **47**. That was
inferred there from a containment violation (V5 > V1 despite containing it); it is
now demonstrated by construction. Gate 363's V4/V5 rows should be read as bounds
only, and its ladder does not support any claim about the Majorana sector's reach.

**Cross-checks.** The charged floor 8.6794 reproduces Gate 361's C5 value to four
decimals from an entirely different parametrisation (8 real gauge-fixed parameters
here, a 7-variable log-space reduction there). The whole gate was re-run clean, to
a private log with no other process writing, and every figure reproduced bit-identically.

---

## Where this leaves the programme

The flavour obstruction is **a scale obstruction inherited from the gravity
sector**, not a defect of the Yukawa construction. Restated in one line:

> The metric-bundle Yukawa sector can reproduce the charged masses, both mixing
> matrices with their CP phases, and the light neutrino spectrum -- but only with
> a right-handed neutrino scale ~1e16 GeV, and thm:weld pins that scale to ~1e10.

That relocates the open question out of flavour entirely. The live issues are now:

1. **Is thm:weld's band correct for `M_R`?** The bound was derived for the KK
   scale; whether the right-handed Majorana mass is required to lie in it, rather
   than merely being generated near it, is a question about the derivation, not
   about fitting. Note Gate 363 found the bound was never actually enforced on the
   physical masses in Gates 353-362, so its role has not been examined carefully.
2. **Can `M_KK` be raised?** It is slaved to Lambda in the committed chain.
3. If neither, the seesaw as implemented is excluded, and the neutrino masses need
   a different mechanism at the available scale.

**Named, not run:** an audit of whether thm:weld constrains the Majorana scale or
only the compactification scale. That is now the highest-value target in the
programme, and it is a derivation question rather than a numerical one.
