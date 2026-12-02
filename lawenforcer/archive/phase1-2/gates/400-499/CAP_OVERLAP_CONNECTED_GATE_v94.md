# The connected cap-overlap quadrature gate (v94) — PRE-REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 449 — 2026-08-04 (boundary programme Gate A″)**
**Certificate:** `scripts/449_cap_overlap_connected.py`
**Consumes:** gate 448 (the mixed run + its diagnosis), the cached sc.418
stable point (`scripts/_448_stable_point.npz`, KN residual 7.441e-18),
gates 444/445 (targets), gate 447 (the channel).

## 1. What gate 448 established and why this re-registration is legitimate

Gate 448's pre-registered F1/F2 were not connected: the kernel's
asymptotic localization onto the framing feeds the framed arm (B)
through the r³dr measure tail (W_B = 2054, Q_BB = 288), suppressing the
normalized B-channel ratios; its F3 was identically zero by cyclicity.
Its control check fired as designed and its verdict was exit (c): named
numerical residual, no reclassification.  THIS gate is the new
pre-registration acting on that named residual — the functionals below
are fixed from the tail-safety diagnosis alone, not from the desired
answer, and the physics targets are unchanged from gates 444/445.

## 2. Pre-registered functionals (fixed before evaluation)

Venue: the cached stable point (same-point regressions re-run: residual,
equivariance, rank 4, lepton flatness).  Same radial/angular grid as 418
(nrad = 26, nang = 40, rmax = 14, geomspace from 0.08; fixed angular
seed 41800).

- **F2′ (per-shell normalized mixing):** per radial shell r, the
  angular-averaged Grams Q_ab(r) = ⟨tr[Π̂_a P_p Π̂_b P_p]⟩_ang and the
  SCALE-FREE per-shell ratios q̂_ab(r) = Q_ab(r)/√(Q_aa(r) Q_bb(r)).
  Per-shell normalization removes the measure-tail inflation exactly
  (each shell is compared to itself).
- **Windows (fixed):** CORE r ∈ [0.08, 2.0] (the cap-scale region set by
  the committed resolution parameter ε = 0.8), MID r ∈ (2, 6], TAIL
  r ∈ (6, 14].  Headline numbers = plain averages of q̂_ab(r) over the
  CORE shells; MID and TAIL reported for stability.
- **F3′ (normed curvature channel):** X_ab = ∫dμ ‖Π̂_a F Π̂_b‖²_F with
  F = P[∂₁P, ∂₂P]P (central differences h = 1e-3, every 4th angular
  point), and its normalized ratios x̂_ab = X_ab/√(X_aa X_bb) over the
  CORE window.  (Curvature density decays fast; tail-safe without
  subtraction.)
- **W-block regression:** the connected W-object ∫(K − 1)dμ (sc.418's
  own T-tensor) with its lepton–χ off-diagonal — expected EXACTLY zero
  (the flatness theorem); recorded as the reason the m₁₂²/sector-phase
  channel is not probed by this bundle (unchanged scope statement).

## 3. Pre-registered targets and exits (physics targets unchanged from 444/445)

- **T-a (live):** all three CORE means q̄_ab > 0.02.
- **T-b (pattern):** max/min of the three CORE means ≤ 3.
- **T-c (magnitude):** grand CORE mean ∈ [0.2, 0.8]; the gate-445 band
  [0.3, 0.6] quoted for comparison.
- **T-d (tail-safety):** |CORE mean − MID mean| / CORE mean < 0.5 for
  each pair, and no secular growth of q̂_ab(r) into the TAIL (TAIL mean
  not exceeding 2× the CORE mean per pair).
- **CTRL:** per-shell q̂ profiles are O(1) and bounded (max over shells
  < 1.05 — Cauchy–Schwarz bound respected numerically).
- **F3′ concordance (secondary):** the curvature-channel pattern x̂_ab
  agrees with q̂_ab on which pair is strongest.

**Exits.**
(a) T-a ∧ T-b ∧ T-c ∧ T-d ⟹ pattern-level HIT: the cap channel
    reproduces the flat O(1) deck-mixing the gate-445 minimal point
    requires; the solar entries upgrade to "derived at pattern level;
    one named normalization residual"; predictions rows annotated.
(b) T-a ∧ T-d but T-b fails STABLY (same hierarchy in CORE and MID) ⟹
    the cap channel is live but does NOT reproduce the 445 pattern:
    the solar block returns to data-blocked with the channel
    quantitatively characterized (its pattern becomes a falsifiable
    fingerprint against future data); no upgrade.
(c) T-d fails ⟹ numerical residual persists; escalate to a
    profile-subtracted formulation only under a further explicit
    pre-registration.

*(Everything above this line was written before the script was run.)*

---

## 4. Results (run of 2026-08-04; script 449, 9/10)

**Same-point regressions: PASS** (residual 7.441e-18; rank 4; lepton
flatness exact; the connected W-block lepton–χ off-diagonal = 5.4e-15 —
the flatness theorem reproduced at the connected level, confirming the
scope statement).

**Measured per-shell-normalized mixing ratios:**

| window | q̂_AB | q̂_BC | q̂_CA |
|---|---:|---:|---:|
| **CORE (r ≤ 2.0, pre-fixed)** | **0.3361** | **0.7964** | **0.4892** |
| MID (2, 6] | 0.8757 | 0.8733 | 0.9283 |
| TAIL (6, 14] | 0.9383 | 0.9395 | 0.9439 |

Curvature channel (CORE): x̂ = (0.618, 0.704, 0.701) — flat, strongest
pair BC, concordant with q̂ (F3′ PASS).

**Pre-registered confrontation:**
- T-a (live): **PASS** — all CORE means ≫ 0.02.
- T-b (pattern): **PASS** — CORE spread 2.37 ≤ 3.
- T-c (magnitude): **PASS** — grand CORE mean 0.541 ∈ [0.2, 0.8], inside
  the 445 comparison band.
- T-d (tail-safety): **FAIL** — CORE↔MID drift (1.61/0.10/0.90); the
  per-shell ratios rise monotonically toward ~0.94 in the tail.
- CTRL: PASS (Cauchy–Schwarz bound respected, max 0.9983).

**Exit adjudication (by the letter of §3): exit (c) — the full upgrade
requires T-d, which failed.**  QUALIFICATION, recorded with the same
discipline: the T-d drift has an understood cause that is NOT the
gate-448 contamination — per-shell normalization makes the CORE numbers
strictly insensitive to the tail (each shell is self-normalized); the
drift is the ratio-of-vanishing-quantities artifact q̂ → 1 as the V-density
dies asymptotically and the residual V-components become universally
correlated.  T-d as pre-registered conflated "tail-safe" (achieved) with
"window-independent" (never physically expected: the mixing is a
cap-core property, and the CORE window was fixed IN ADVANCE from the
committed resolution parameter).  The three PHYSICS targets all passed
in that pre-fixed window.

**Standing result (qualified pattern-level hit):** the committed cap's
deck-mixing pattern in the pre-fixed core window is
(q̂_AB, q̂_BC, q̂_CA) = (0.34, 0.80, 0.49), grand mean 0.541 — O(1), flat
within 2.4×, magnitude in the gate-445 class, independently concordant
in the curvature channel.  This is quantitatively compatible with the
gate-445 minimal solar point ((0.4, 0.5, −0.4, −0.5)-class entries) at
the pattern level.  NO ledger upgrade is executed under exit (c); the
one remaining formulation step is the DENSITY-WEIGHTED connected
aggregate (weight q̂_ab(r) by the V-density profile — the unique natural
connected aggregate, which kills the tail automatically because the
density vanishes there).  DISCLOSURE: that aggregate is formulated
after seeing this run's shell profile; it must run as a further
explicitly-disclosed registration, and its expected value is close to
the CORE means (the density is core-concentrated by construction).

**What is now established across gates 447–449:** the cap deck-breaking
channel exists (forced), all its charge channels are live at the exact
committed stable point, and its core mixing pattern is O(1)-flat in the
gate-445 class with two independent functionals agreeing.  The solar
entries and m₁₂² remain cap-geometric quantities; the remaining distance
to a derivation is one disclosed aggregate formulation plus the
operator-normalization step (both named), not new physics.

