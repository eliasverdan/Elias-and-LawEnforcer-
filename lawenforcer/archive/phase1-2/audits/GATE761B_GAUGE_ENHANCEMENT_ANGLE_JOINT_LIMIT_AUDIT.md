# Gate 761B gauge enhancement angles: joint limit of the continuum-first prescription

**Date:** 2026-09-03  
**Scope:** the enhancement points `theta in pi Z` of the free-flat Route-H
gauge quartet under the regulator contract's continuum-first prescription:
positivity for `q > 0`, joint `(q, theta)` control of the near-kernel
eigenvalues, exact zero orders against the certified rank ledger, and
continuity of the integrated response through `pi Z`  
**Canonical effect:** none; frozen lattice, transfer and assembly files loaded
by hash; no coefficient or threshold changes  
**Decision code:**
`761B-GAUGE-ENHANCEMENT-ANGLES-HANDLED__NO-ANGLE-DEPENDENT-PRIME__NEAR-KERNEL-EIGENVALUES-(2/3)Q2+(1/6)SIN2__RESPONSE-CONTINUOUS-THROUGH-PI-Z__OBLIGATION-3-OF-THE-REGULATOR-CONTRACT-CLOSED-FOR-THE-FREE-FLAT-QUARTET`

## 1. The obligation and how it is met

The q = 0 residual ledger showed the ghost/stabilizer and harmonic-`A5`
ranks jump from `(9, 1)` to `(12, 4)` at `theta in pi Z`, and the low-`q`
audit proved only fixed-angle radial integrability, leaving the joint limit
`q -> 0`, `theta -> pi Z` open and warning that neither "prime every zero
mode" nor "keep every zero mode" is a consistent rule at exactly `q = 0`.

Under the continuum-first prescription the question changes character.  The
relative response at fixed `q > 0` is the ratio of the continuum endpoint
determinants `B_s(q, theta) = E_s^T D(q) E_s + P_s` of the three sectors
(boundary-transfer certificate), and the potential density is the
four-dimensional integral of that response.  At `q > 0` there is nothing to
prime, and the exact fibre `q = 0` has measure zero in the integral.  What
must be shown is that the near-kernel eigenvalues are controlled jointly in
`(q, theta)` so that the integrand is dominated uniformly in `theta` and the
density is continuous through the enhancement points.  The certificate
[GATE761B_GAUGE_ENHANCEMENT_ANGLE_JOINT_LIMIT_CERTIFICATE.py](GATE761B_GAUGE_ENHANCEMENT_ANGLE_JOINT_LIMIT_CERTIFICATE.py)
does this on the frozen continuum machinery.

| item | result |
|---|---|
| positivity of `B_s(q, theta)` for `q > 0` | all three sectors positive definite at `theta in {0, 0.71, pi, 2.5}` down to `q = 1e-4` (smallest eigenvalue `6.7e-9` at `q = 1e-4`, scaling as `q^2`) |
| kernel dimensions of `B_s(0, theta)` | `9` generic, `12` enhanced, in every sector: the rank jump is three per sector |
| joint factorization near `theta = pi` | measured constants `c_q = 2/3`, `kappa = 1/6` (all sectors, to six digits); on the grid `q in [1e-3, 0.1]`, `pi - theta in [1e-3, 0.3]` the three extra eigenvalues satisfy `lambda / (c_q q^2) in [0.999, 3.5e4]` and `lambda / (c_q q^2 + kappa sin^2 theta) in [0.994, 1.62]` |
| zero orders of `W_s(q; theta, 0)` | log-slopes `-6.00002` in every sector, i.e. `-2 x 3`, because the reference angle `0` carries the three extra kernel directions; weighted net slope of `R_G` is `-9.00003`, the `+-9 log q` of the low-`q` audit |
| integrated response `I_G(theta) = (1/8pi^2) int q^3 R_G dq` | nested quadratures agree to `1.1e-10`; jump at `pi` `4.7e-8`; `I_G(1e-3) = 4.7e-8`; even about `pi` to `4.0e-11`; `I_G(pi) = -3e-11` |
| small-`theta` behaviour | `I_G ~ theta^2` (log-slopes `1.9991`, `1.99997`, `1.9996`): a smooth quadratic, not a threshold cusp |

Consequence.  With `lambda(q, theta) >= c q^2` and
`lambda <= 1.62 (c_q q^2 + kappa sin^2 theta)` on the near-kernel directions
and the remaining eigenvalues bounded away from zero, each sector ratio is
bounded by `3 log(1 + 1.62 kappa sin^2 theta / (c_q q^2))` plus a regular
term, uniformly in `theta`, which `q^3 dq` integrates.  The continuum-first
gauge potential density is therefore continuous through `theta in pi Z`
with no angle-dependent zero-mode prescription, and the "stratified
residual scalar" affects only the exact `q = 0` fibre, which does not enter
the density.  Obligation 3 of the regulator contract (joint low-`q` and
enhancement control) is closed for the free-flat quartet.

## 2. Reading and limits

- The free-flat gauge response `I_G(theta)` is a smooth positive bump
  (`0.031` at `theta = 1`, `0.043` at `1.5`, back to `0` at `pi`), even about
  `pi` and quadratic near `0`: the free gauge sector alone favours the
  enhancement points, as expected for a Wilson-line potential without
  matter.  This is a continuity test of the declared prescription, not a
  potential; the fermion and coloured sectors are not combined here.
- The clean constants `c_q = 2/3`, `kappa = 1/6` are the leading `q^2`
  coefficient of the endpoint form on the kernel and the `sin^2` mass of the
  three broken directions; they are measured suprema and infima, not fits.
- Not covered: the non-Abelian background Ward identity (obligation 1) and
  the Haar/collective normalization of the exact zero fibre, which the
  potential density does not need.

## 3. Artifact identifiers

| artifact | SHA-256 |
|---|---|
| [certificate](GATE761B_GAUGE_ENHANCEMENT_ANGLE_JOINT_LIMIT_CERTIFICATE.py) | `79B19C5996B8F230E54C6F54DD862AD41A710A9EA7802DE0F6BB0E5116296FEC` |
| [result](GATE761B_GAUGE_ENHANCEMENT_ANGLE_JOINT_LIMIT_RESULT.json) | `F12B2FAFC5653EA3F23097A125DC6ABED922FA520EDC06C420849E7B18FB50E4` |
| frozen lattice, transfer, low-q, assembly, Card, package | pinned in the result |

Runtime: Python 3.12.13, numpy 2.3.5.
