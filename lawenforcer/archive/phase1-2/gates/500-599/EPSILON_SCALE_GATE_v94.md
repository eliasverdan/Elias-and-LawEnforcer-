# Is ε a modulus or a scale? — and did gate 550 conflate them?
## REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 551 — 2026-08-10**
**Certificate:** `scripts/551_epsilon_scale.py`
**Consumes:** sc.448 (`Zmat`, the KN moment maps, the committed grid), **gate
550** (whose T1 failure this gate re-examines), gate 549, gates 449/451.

## 0. Why this gate exists — it re-examines my own result

Gate 550 concluded that the 447–451 arc's aggregate is **moduli-conditional**,
on the strength of the core-window mean moving `0.5238 → 0.5406 → 0.5823`
across `ε ∈ {0.6, 0.8, 1.0}` and leaving the committed envelope at `ε = 1.0`.

Asking "is `ε` fixed by committed physics?" exposes a structural fact that
gate 550 did not use:

- the real moment map `μ_R` is **quadratic** in `(B, i, j)`;
- so `(B, i, j) → s·(B, i, j)` sends the FI level `ζ → s²ζ`;
- `Zmat(ε) = ε·η`, so **`ε` is a pure overall SCALE** on the FI parameters,
  while the direction `η` is the genuine moduli coordinate;
- the fibre coordinate enters as `(B − z)`, so **`z → s·z` as well**.

**Gate 550 evaluated `q̂_ab(r)` on a FIXED radial grid while changing `ε`.** If
`ε` is a pure scale, that compares different physical regions of the same
geometry, and the apparent moduli-dependence is a **window artifact**, not
physics.

**This gate can retract a result I filed today.** It is registered before
evaluation so the outcome cannot be shaded either way.

## 1. Declared tests

- **T1 — the scaling law.** Verify directly that if `(B,i,j)` solves the
  moment-map system at level `εη`, then `s·(B,i,j)` solves it at `s²εη`.
  Exact algebra, checked numerically on the cached point (residual `< 1e-8`).
- **T2 — the invariance.** With `s = √(ε′/ε)`, test
  `q̂_ab(r; ε) = q̂_ab(s·r; ε′)` shell by shell, for `(ε, ε′) = (0.8, 1.0)`
  and `(0.8, 0.6)`. **Declared tolerance: ≤ 2% per pair per shell** over the
  overlapping radial range.
- **T3 — the consequence for gate 550.** If T2 holds, recompute the 449-CORE
  and 451-FLUX aggregates in **scale-adapted** windows (core radius `2.0·s`,
  flux weight recomputed on the scaled grid) and ask whether the grand means
  return inside the committed envelope `[0.485, 0.541]`.
- **T4 — the genuine moduli question.** Vary the **direction** `η` (not the
  scale) at fixed `ε = 0.8`: three declared perturbations of `η` at 10%
  magnitude, re-solved. Report the aggregate spread. **This is the moduli
  test gate 550 should have run.**
- **CTRL — non-triviality.** The scaled and unscaled comparisons must not be
  trivially equal (i.e. `s ≠ 1` and the fixed-grid disagreement of gate 550
  must reproduce), otherwise the test has no content.

## 2. Pre-registered kills

- **K1 (voids the run).** T1 fails — the scaling law is not what the algebra
  says, and nothing downstream is meaningful.
- **K2 (GATE 550 RETRACTED IN PART).** T2 holds and T3 returns the aggregates
  inside the envelope ⟹ **gate 550's T1 failure was a window artifact**, its
  `ε`-caveat is withdrawn, and the monolith remark added today must be
  corrected.
- **K3 (gate 550 stands).** T2 fails ⟹ `ε` is not a pure scale, the fixed-grid
  comparison was legitimate, and gate 550's caveat stands as written.
- **K4 (the real caveat moves to `η`).** T4 shows the aggregates moving under
  direction changes ⟹ the moduli caveat is real but is about `η`, not `ε`,
  and must be restated accordingly.

## 3. Declared exits

- **Exit 1 — ε IS A SCALE, 550 CORRECTED.** K2 fires and T4 is stable: the
  arc's claim is restored with respect to the moduli, and the outstanding
  question becomes what fixes the overall bubble scale (an `M_KK`-class
  relation), which is a *dimensionful* question, not a shape one.
- **Exit 2 — ε IS A SCALE BUT η MATTERS.** K2 and K4 both fire: the caveat is
  real but misattributed; restate it in terms of `η`.
- **Exit 3 — 550 STANDS** (K3).
- **Exit 4 — MACHINERY** (K1).

## 4. Predictions

- **P1.** T1 holds — it is elementary algebra and I have checked it by hand.
- **P2.** T2 holds to tolerance, so **K2 fires and my gate-550 T1 failure is a
  window artifact.** I record this plainly: if so, I filed a caveat against a
  committed result on the strength of a comparison I had mis-specified, and
  the correction is owed same-day.
- **P3.** T4 is the genuine unknown. `η` is a real moduli direction and I will
  not guess whether the aggregates are stable under it.

## 5. What this gate does NOT do

- It does not restore anything gate 549 closed (the framed-arm obstruction and
  the failure of moduli protection for *raw* ratios are untouched — 549's
  PART B used raw total-summed Grams on a fixed grid and inherits the same
  window question, which is noted but not re-run here).
- It does not answer what fixes the physical bubble scale; that is downstream
  of Exit 1.

*(Everything above this line was written before the script was run.)*
