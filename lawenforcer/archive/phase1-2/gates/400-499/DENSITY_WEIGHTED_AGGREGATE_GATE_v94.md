# The density-weighted aggregate gate (v94) — DISCLOSED REGISTRATION, WRITTEN BEFORE EVALUATION

**Gate 450 — 2026-08-04 (boundary programme Gate A‴)**
**Certificate:** `scripts/450_density_weighted_aggregate.py`
**Consumes:** the cached sc.418 stable point; gate 449 (shell-profile
diagnosis and the named residual); gates 444/445 (unchanged physics
targets).

## 0. DISCLOSURE (read first)

This registration was formulated AFTER seeing gate 449's shell profile
(the monotone q̂ → 0.94 drift as the V-density dies).  It is therefore
not a blind pre-registration.  Mitigations, stated for the record:
(i) the aggregate below is the unique natural connected choice — weight
the per-shell ratios by where the V-density actually lives — and
involves NO window or tuning parameter at all (it removes the one
element of gate 449 that required a choice); (ii) the physics targets
are unchanged from gates 444/445 (fixed two gates before any cap number
existed); (iii) the expected outcome was stated in gate 449 §4 before
this gate was written: "close to the CORE means, since the density is
core-concentrated" — so a large surprise in EITHER direction is
informative; (iv) both density variants are declared here, with the
primary fixed, before the run.

## 1. Declared functionals

Per radial shell (same grid/measure/angular seed as 418/448/449):
q̂_ab(r) = Q_ab(r)/√(Q_aa(r) Q_bb(r)) as in gate 449, and two intrinsic
density weights:

- **ρ₁ (PRIMARY):** ρ₁(r) = wgt(r) · ⟨tr[Π_V P_p]⟩_ang — the linear
  V-mass of the kernel per shell (Π_V = the projector on the V⊕V part);
- **ρ₂ (robustness variant):** ρ₂(r) = wgt(r) · ⟨Σ_a tr[Π̂_a P Π̂_a P]⟩_ang
  — the quadratic Gram mass (the same object entering the ratio
  denominators).

Aggregates: q̄_ab = Σ_r ρ(r) q̂_ab(r) / Σ_r ρ(r), computed for both
densities.  The PRIMARY (ρ₁) decides the targets; ρ₂ is the
formulation-robustness check replacing 449's T-d.

## 2. Declared targets

- **T-a (live):** all three primary q̄_ab > 0.02.
- **T-b (pattern):** max/min of the primary q̄_ab ≤ 3.
- **T-c (magnitude):** grand primary mean ∈ [0.2, 0.8]; the 445 band
  [0.3, 0.6] quoted for comparison.
- **T-e (formulation robustness):** the ρ₂ aggregates agree with the
  primary within 30% per pair.
- **CTRL:** the density profiles are core-concentrated (≥ 70% of Σρ
  inside r ≤ 2.0 for the primary) — verifying the aggregate is not
  secretly a tail statement.

**Exits.**
(a) all pass ⟹ the pattern-level derivation stands WITHOUT any window
    choice: the solar entries upgrade to "derived at pattern level from
    forced cap topology; one named operator-normalization residual";
    predictions rows 2/8/10 annotated (JUNO wiring unchanged).
(b) T-b or T-c fail on the primary ⟹ the 449 core result was
    window-dependent after all: no upgrade; the channel's measured
    pattern is recorded as a fingerprint.
(c) T-e fails ⟹ formulation-dependence: no upgrade; both values
    recorded; escalation only via a genuinely independent functional
    class (e.g. Gate B torsion-side), not further re-weighting.

*(Everything above this line was written before the script was run.)*

---

## 3. Results (run of 2026-08-04; script 450, 4/6)

| quantity | value |
|---|---|
| PRIMARY (ρ₁) aggregates | AB 0.9337, BC 0.9347, CA 0.9403 |
| ρ₂ aggregates | 0.9261, 0.9266, 0.9396 (T-e PASS: within 1%) |
| grand primary mean | **0.936** — T-c FAIL (outside [0.2, 0.8]) |
| core concentration | **ρ₁: 0.004** — CTRL FAIL (≪ 0.70) |
| T-a / T-b | PASS / PASS (spread 1.01) |

**Verdict: EXIT (b) — no upgrade.**  The §0(iii) surprise fired in the
informative direction: the stated expectation ("the density is
core-concentrated") was WRONG.  The pointwise V-density decays (~1/r²)
but the flat-measure shell mass wgt·tr[Π_V P] ∝ r³·r⁻² GROWS outward, so
the windowless aggregate is tail-dominated and returns the asymptotic
uniform value ≈ 0.94 in every channel — the ratio-of-vanishing-quantities
plateau of gate 449, now dressed as an aggregate.  Both declared
densities agree (T-e), so this is a property of the flat-measure family,
not of one weighting.

## 4. What the three-run arc (448/449/450) has honestly established

The functional landscape of the cap deck-mixing is now mapped:

| formulation | result |
|---|---|
| global flat-measure Grams (448) | tail-contaminated; framed-arm inflation |
| pre-fixed core window (449) | (0.34, 0.80, 0.49), grand 0.541 — the 445-class pattern; curvature-channel concordant |
| windowless flat-measure aggregate (450) | uniform ≈ 0.94 (asymptotic plateau) |

**Formulation-robust conclusion:** the cap deck-mixing is O(1)-LIVE in
EVERY reading — never suppressed, in any formulation, anywhere from the
core to the tail.  The gate-447 channel is quantitatively confirmed at
the qualitative level beyond doubt.

**Formulation-dependent remainder:** the PATTERN.  The core reading
gives the 445-class (0.34/0.80/0.49); the flat-measure reading gives
uniform near-maximal 0.94 (which would OVERSHOOT the 445 point).  The
discriminator between them is exactly the physical wall-operator
profile: normalizable wall-localized Majorana operators carry their own
radial weight in the overlap integral, and whether that weight is
core-concentrated is a property of the committed wall solution, not of
the cap.  The "operator-normalization step" named at gate 447 is
therefore now sharper: it is not a scale convention but the SELECTOR
between the two measured patterns.

**Per §2 exit (b):** the measured patterns are recorded as fingerprints;
no predictions-row change; further escalation within re-weightings is
FORBIDDEN by this registration — the next legitimate probes are
(i) the wall-operator profile computation (the completed-wall kernel's
radial density on the cap side), and (ii) the genuinely independent
Gate-B torsion-side functionals.

Next free script: 451.
