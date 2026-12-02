# Can the cap normalization be reached without the PDE stack? (v94)
## REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 549 — 2026-08-10**
**Certificate:** `scripts/549_pde_free_normalization.py`
**Consumes:** sc.418/448 (the committed Kronheimer–Nakajima affine-`E₆` stable
point, KN residual 7.4e-18), sc.449/450/451 (localization and the flux
weight), **sc.542** (the charge-resolved channel table and its two structural
findings), gate 453 (five slots = one normalization × pattern), gate 458 (the
identifiability obstruction), gate 460 (the five absent spatial deliverables),
gate 470 (pattern lands ~4%, normalization misses), `NUMERICAL_STACK_SETUP_v94.md`.

## 0. Why this gate exists

Eleven gates closed on "the Gate-465 package is 0/8", and the plan doc costs
that package at months of work plus hardware. **But the Kronheimer
construction realises the ALE cap as a finite-dimensional hyper-Kähler
quotient — moment-map equations, not a nonlinear PDE — and the programme
already computes on it** (scripts 418/448–451/542, KN residual 7.4e-18). The
PDE requirement enters through the **global K3 / completed wall**, not the cap.

This gate tests three routes that would make the PDE stack unnecessary for
rows 2/10. They are alternatives to the same target — the **one scalar** gate
453 proved the five cap-flux slots reduce to — and are run together because
they share machinery and their answers interlock.

## 1. PART A — is the normalization cap-supported?

**Question.** Gates 447/451 showed the flux density is 95.8% inside `r ≤ 2`,
and sc.542 measured core fractions 0.865–0.993 for all five slot channels
*including the unit*. Does that localization **bound** the global-geometry
contribution to the normalization?

**Computation.** Recompute the five slot-channel radial profiles on the cached
point; for each, compute the tail fraction outside the core and outside the
grid, and propagate them into a fractional bound on the unit-normalized
ratios. Compare that bound with the precision rows 2/10 need — the gate-470
C1 band, `0.513 ± 0.028`, i.e. **~5%**.

- **A-pass:** every slot channel's out-of-core weight propagates to a ratio
  bound **below 5%** ⟹ the normalization is cap-determined to the required
  precision and the global K3 metric is **not needed for this object**.
- **A-fail:** some channel carries non-negligible weight outside the cap ⟹
  name which, and that is the object that forces the global geometry.

## 2. PART B — is the pattern moduli-protected?

**Question.** `θ_u` was closed in this programme by a non-renormalization
argument rather than a computation. The cap is hyper-Kähler. **Are the arm
ratios independent of position in the hyper-Kähler moduli?**

**Computation.** Re-solve the KN moment-map equations at several values of the
deformation parameter `ε` (the committed run uses `ε = 0.8`), recompute the
per-shell arm ratios at each, and test invariance.

- **B-pass:** the ratios are `ε`-independent within tolerance ⟹ they are
  **moduli-protected**, hence insensitive to metric details, and no metric
  construction can change them. This would be the strongest of the three
  outcomes.
- **B-fail:** the ratios move with `ε` ⟹ they are genuine metric data and
  protection is unavailable; report the sensitivity.

**Declared tolerance, fixed now:** ratios agree across `ε` to **≤ 5%**
(the same precision PART A targets). `ε` values: `{0.6, 0.8, 1.0}` —
the committed value plus one either side.

## 3. PART C — can one scalar be pinned by an exact sum rule?

**Question.** The outstanding object is a single normalization. `P` is a rank-4
orthogonal projector, so exact trace identities constrain the channel table
absolutely, not just up to scale. Does any of them pin the unit channel?

**Computation.** Test the exact identities on the cached point:
`tr P = 4`; `P² = P`; `Σ_{a,b over ALL blocks} tr(Π_a P Π_b P) = tr P`;
and the per-shell version. Then ask whether the committed slot channels'
absolute values are fixed by these, or whether the sum rule is saturated by
blocks outside the slot set (the `W`-block and the centre node).

- **C-pass:** the sum rule determines the unit channel's absolute normalization
  ⟹ the missing scalar is computable in closed form.
- **C-fail:** the sum rule is saturated by non-slot blocks and constrains only
  a combination ⟹ report exactly which combination, as the residual.

## 4. Pre-registered kills

- **K1 (voids the run).** The cached point fails its committed regressions
  (residual, equivariance, rank-4, lepton flatness).
- **K2 (THE PRIZE).** PART A passes **and** (B or C) passes ⟹ the cap
  normalization is reachable without the PDE stack, and the numerical
  programme for rows 2/10 collapses to machinery already on this machine.
- **K3 (the useful negative).** PART A fails ⟹ the named channel is what
  forces the global geometry — a sharper statement than "0/8 blocked", and it
  would justify the hardware spend on evidence.
- **K4 (scope guard).** No claim may be made that rows 2/10 are *derived*.
  This gate concerns only whether the **normalization object** is reachable;
  the entry-level phases (gate 458's rank-3 obstruction) are untouched.

## 5. Declared exits

- **Exit 1 — PDE-FREE ROUTE EXISTS** (K2). Name which parts carry it and what
  the remaining computation is.
- **Exit 2 — PARTIAL.** A passes, B and C fail ⟹ cap-support established but
  the scalar still needs constructing; the reduced problem is named.
- **Exit 3 — THE GLOBAL GEOMETRY IS FORCED** (K3). Report the responsible
  object.
- **Exit 4 — MACHINERY** (K1).

## 6. Predictions

- **P1.** PART A passes. sc.542 already measured core fractions 0.87–0.99 with
  last-3-shell fractions of 0.0; the tails look numerically negligible.
- **P2.** PART B is the genuine unknown and I will not guess. Hyper-Kähler
  moduli-independence of *ratios* is plausible but not implied by anything
  committed. **If it fails it fails, and that is information.**
- **P3.** PART C fails as stated: the `W`-block (the four framing directions,
  where lepton flatness puts weight 1) almost certainly absorbs the sum rule,
  leaving a combination rather than the unit alone.
- **⟹ most likely Exit 2**, with Exit 1 if B surprises.

## 7. What this gate does NOT do

- It does not construct a metric, a mode, or an overlap.
- It does not re-open sc.542's closed twisted-Gram route.
- It does not claim rows 2/10 (K4).
- It does not touch the entry-level phase problem.

*(Everything above this line was written before the script was run.)*

---

## 8. Results (2026-08-10; script 549, 5/8 — **EXIT 3, K3 FIRED**)

**VERDICT: the global geometry IS forced. All three PDE-free routes fail.**
P1 was WRONG (recorded), P2 came out negative, P3 was right.

### 8.1 PART A — FAILED, and it names the responsible object

Out-of-core weight by channel:

| channel | out-of-core | last-3-shell |
|---|---|---|
| AA | 0.0001 | 2.7e-15 |
| AB | 0.0270 | 3.6e-09 |
| AC | 0.0024 | 1.6e-13 |
| **BB** | **0.2866** | 5.5e-05 |
| BC | 0.0664 | 1.2e-08 |
| CC | 0.0065 | 6.0e-13 |

**Five of six channels are cap-supported to better than 7%. The `BB` channel
carries 28.7% of its weight outside the cap core**, which propagates to a
~57% bound on ratios — an order of magnitude worse than the ~5.5% rows 2/10
need. **My prediction P1 was wrong**, and the reason is on the record already:
`BB` is the **framed** arm, the node carrying the framing maps `i, j`, and
gate 448's CTRL had already flagged it (arm-weight asymmetry 1017, `W_B =
2054` against 2.0 and 2.8). What is new here is that its non-locality is
quantified and shown to be *the* obstruction.

**This is the useful negative.** "0/8, blocked" becomes: *the framed-arm block
carries 29% of its weight outside the cap, so the normalization is not
cap-determined, and it is the framing sector that forces the global geometry.*
That is a specific object to attack, and it justifies hardware spend on
evidence rather than assumption.

### 8.2 PART B — FAILED, and it raises a question about the committed arc

KN solves converged at all three moduli (residuals 4.5e-18, 7.4e-18,
1.4e-17). Raw total-Gram arm ratios:

| ε | AB | BC | CA |
|---|---|---|---|
| 0.6 | 0.0690 | 0.2995 | 0.2155 |
| 0.8 | 0.0657 | 0.3420 | 0.2383 |
| 1.0 | 0.0767 | 0.1737 | 0.2851 |

Relative spread **15.6% / 62.0% / 28.3%** — far outside the declared 5%.
**The arm ratios are NOT moduli-protected**; they are genuine metric data, and
the `θ_u`-style protection route is unavailable.

**FLAGGED, NOT CLAIMED — a question for the 447–451 arc.** `ε = 0.8` and the
`η` vector are *choices* fixing a point in the hyper-Kähler moduli, and this
gate shows a Gram-type functional moving substantially across them. The A-arc's
standing result — magnitude `0.49 ± 0.03`, "no adjustable choices remaining in
that statement" — never tested moduli-dependence.

**I am not claiming that result is wrong, and this gate does not test it.** My
PART B used a *reduced, raw, total-summed* functional (14 shells, 16 angles,
`r ≤ 10`), not the committed localization-respecting ones (gate 449's
per-shell-normalized core window, gate 451's flux weight). Those are precisely
the functionals designed to suppress the tail that dominates the raw Gram, so
they may well be far more stable. **Determining that requires its own gate and
is the named successor**: *re-run the 449/451 functionals across ε.* If they
are stable, the A-arc gains a robustness result it never had; if they are not,
the `0.49 ± 0.03` claim needs an explicit moduli caveat.

### 8.3 PART C — FAILED as predicted (P3)

The block decomposition is exactly complete: `Σ_{a,b} tr(Π_a P Π_b P) = tr P =
4` to **0.00e+00**. But the shares are

`A 0.4923 | B 0.8185 | C 0.4051 | centre 1.2253 | W 1.0588`

so **non-slot blocks (centre + W) take 57.1%** against the arms' 42.9%. The sum
rule constrains a combination in which the centre and framing blocks dominate;
it does not pin the unit channel. Exactly the `W`-block absorption predicted.

### 8.4 Standing

**The PDE stack is not avoidable by any of these three routes**, and the
programme's original assessment is vindicated on evidence rather than
assumption. What has changed is that the blocker is now *localized*: it is the
**framing sector**, not the cap geometry at large.

Two concrete follow-ups, in priority order:

1. **Re-run the 449/451 functionals across ε** (§8.2). Cheap, uses machinery in
   hand, and it either hardens or qualifies a committed result. **This should
   run before any hardware decision.**
2. **Ask whether the framed arm's out-of-core weight is physical or an
   artifact of the framing convention.** If the framing can be re-posed so its
   support is cap-local, PART A's obstruction may dissolve; if not, the global
   geometry is genuinely required and the staged numerical plan stands.

**K4 respected:** nothing here claims rows 2/10, and gate 458's rank-3
entry-level obstruction is untouched.

Next free script: 550.
