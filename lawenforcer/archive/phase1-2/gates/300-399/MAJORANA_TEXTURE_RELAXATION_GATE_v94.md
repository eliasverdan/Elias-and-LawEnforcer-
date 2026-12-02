# Relaxing the 2+1 Majorana texture: the texture was the wrong suspect (v94)

**Gate 363 - 2026-07-29**
**Certificate:** `scripts/363_majorana_texture_relaxation.py` (9/9)
**Follows:** `JOINT_FIT_UNION_SEEDED_GATE_v94.md` (Gate 362)

---

## The finding that comes first: thm:weld was never enforced

In Gates 353-362 the Majorana matrix was written

    M_R = 10^p10 * [[1,0,0],[0,0,b],[0,b,0]],   |b| in [1e-4, 50]

and the weld bound `[0.43, 3.95] x M_KK` was applied to the **prefactor** `10^p10`.
But the physical right-handed masses are `10^p10 * {1, |b|, |b|}`, so with `|b|`
free up to 50 the heavy pair could sit far outside the band. A control run
reproducing that exact parametrisation (same seeder, budget and residuals as
Gate 362 stage A) returns chi^2 = 931.87 -- reproducing Gate 362's 979.93 -- with
best-fit right-handed masses

    [3.83, 131.60, 131.60] x M_KK      band: [0.43, 3.95] x M_KK

The heavy pair exceeds the top of the band by a factor of **33**. The bound was
present in the code and inert in the physics.

Gate 363 writes `M_R = 10^lM * N` with `N` normalised to unit spectral norm, so
`10^lM` **is** the heaviest right-handed mass and the bound bites on the spectrum.
Enforced properly, the committed model's mass-sector floor rises:

    931.87 / 979.93   (bound inert)   ->   2607.68   (bound enforced)

**Consequence for the record.** Every flavour number in Gates 353-362 was computed
in a model more permissive than the committed one. Those numbers remain valid
upper bounds for the model as implemented; they understate the committed model's
floor. Unusually, this makes the negative conclusions *stronger*, not weaker --
but the "committed model" label on them was wrong and is corrected here.

---

## The ladder

Twelve mass residuals (9 charged + 3 light neutrino), 260 starts each, identical
seeder throughout. M_R symmetric, so a Z3 grading admits exactly three textures.

| variant | chi^2 | vs V0 |
|---|---:|---:|
| V0 grading-0 2+1 + weld **[COMMITTED]** | 2607.68 | 1.000 |
| **V1 grading-0 2+1, scale FREE** | **343.21** | **0.132** |
| V2 grading-1 + weld *[counterfactual]* | 2749.10 | 1.054 |
| V3 grading-2 + weld *[counterfactual]* | 2216.37 | 0.850 |
| V4 general symmetric M_R + weld *[counterfactual]* | 1412.90 | 0.542 |
| V5 general symmetric, scale FREE *[counterfactual]* | <= 343.21 | -- |
| *charged-mass floor, for reference* | *8.80* | |

V2-V5 break SC336 F3, which **derived** `s_M = 0` from reality. They measure what
would be required, not what the model permits.

**V5 is under-converged and is recorded as a bound, not a value.** Its parameter
space strictly contains V1's, so `inf V5 <= inf V1 = 343.21`; the measured 410.61
at 23 parameters on 260 starts simply failed to reach it. Reported as `<= 343.21`.

---

## What relaxing the texture actually buys: almost nothing

- **The grading is irrelevant.** The three admissible textures give 2607.68,
  2749.10, 2216.37 -- a spread of 1.24x against the factor of 111 to be explained.
  The committed `s_M = 0` is neither specially good nor specially bad.
- **Generality is nearly irrelevant.** A fully general symmetric M_R (all six
  complex entries, 23 parameters, every grading constraint discarded) improves on
  the committed texture by only **1.85x**, and remains ~160x above the charged floor.
- **The scale bound is what binds, among Majorana constraints.** Releasing it
  alone buys **7.6x** (2607.68 -> 343.21), five times more than discarding the
  texture entirely.

**And none of it rescues the sector.** With every Majorana constraint abandoned at
once -- arbitrary symmetric M_R, scale free across fourteen decades -- the floor
stays at 343.21, still **39x** the charged-mass floor of 8.80.

Full 20 residuals on the best variant (V1, RGE-free at M3): chi^2 = 1702.55,
RMS-equivalent 9.2264, against Gate 362's RGE-free committed-texture 5371.78
(RMS-equivalent 16.39). Like-for-like that is a 3.2x improvement -- but V1 is not
the committed model, so it supersedes nothing. It is **not** comparable to Gate
360's full-RGE 14.4890, which remains the standing bound for the committed model.

---

## Why no M_R can work, and where to go instead

Gate 361's pencil theorem already explains this. All four Yukawas lie on
`P(t) = H0 + t F` at `t_u = 1`, `t_nu = -3`, `t_d = rho`, `t_e = -3 rho`. So
`Y_nu = H0 - 3F` is **fixed by the same p, q, r, s that fit the charged masses**,
before M_R is chosen at all. The seesaw can only reshape what Y_nu hands it: it
cannot repair a Dirac neutrino matrix whose singular values are already wrong.

That is why the ladder is flat. The obstruction is not in the Majorana sector,
and no relaxation there will move it.

**The next target is therefore the pencil itself** -- specifically the Clebsch
`-3` that places Y_nu at `t = -3`, which comes from the T_15 generator of the
Pati-Salam embedding. Relaxing *that* is the only remaining lever that reaches the
actual constraint. Named, not run.
