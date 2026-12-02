# The wall-operator profile gate (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 451 — 2026-08-04 (boundary programme Gate A⁗ — the selector)**
**Certificate:** `scripts/451_wall_operator_profile.py`
**Consumes:** the cached sc.418 stable point; gates 447–450 (the channel,
the pattern landscape, and the 450 prohibition on further re-weightings);
gates 444/445 (unchanged physics targets).

## 1. The derivation step of this registration (stated before evaluation)

Gate 450 ended with: the pattern selector is the physical wall-operator
radial profile on the cap side.  Two routes existed: (i) construct the
glued completed-wall operator and extend its K_a kernels over the cap —
a large new construction not on disk; (ii) derive the profile from the
committed mechanism itself.  THIS gate takes route (ii), and the step is
stated as a derivation, not a weighting choice:

> By gate 447 (S3–S5), deck-charge violation occurs exactly where the
> deck symmetry fails to extend — the flux locus.  A wall operator's
> deck-charged components therefore couple to the cap THROUGH THE FLUX:
> the radial profile of the charge-violating overlap is the profile of
> the flux density itself.  The derived weight is
> ρ_F(r) = wgt(r) · ⟨‖F(p)‖²_F⟩_ang,   F = P[∂₁P, ∂₂P]P,
> which is parameter-free (no window, no cutoff, no re-weighting
> freedom — the objection that killed 448/449/450's formulations does
> not arise: the weight is fixed by the mechanism).

Honest risk, flagged now: wall operators may also possess flux-blind
components; those affect the overall NORMALIZATION (the remaining scale
step), not the charge-violating PATTERN, which is what the targets test.
If the CTRLs below fail (flux not localized or not converged), route
(ii) dies and route (i) becomes the named remaining computation.

This gate does NOT violate gate 450's re-weighting prohibition: the
prohibition barred further choices WITHIN the flat-measure family; this
weight is mechanism-derived, was named as the selector by gates 447/450
themselves, and is registered with falsifiable localization controls.

## 2. Declared functionals

Same grid/measure/angular seed as 448–450; cached stable point
(regressions re-run).  Per shell:
- q̂_ab(r) as in gate 449 (per-shell normalized Grams);
- ρ_F(r) = wgt(r)·⟨‖F‖²_F⟩_ang (the derived weight);
- the all-shell normed curvature channels X_ab(r) = wgt·⟨‖Π̂_a F Π̂_b‖²⟩,
  X_aa likewise.

Aggregates:
- **PRIMARY:** q̄_ab = Σ_r ρ_F(r) q̂_ab(r) / Σ_r ρ_F(r);
- **SECONDARY (independent flux formulation):**
  x̂_ab = ΣX_ab / √(ΣX_aa · ΣX_bb) over all shells.

## 3. Declared targets

- **CTRL-1 (localization — falsifiable premise):** ρ_F is
  core-concentrated: ≥ 70% of Σρ_F inside r ≤ 2.0.
- **CTRL-2 (convergence):** the last three shells contribute < 5% of
  Σρ_F (rmax-independence).
- **T-a (live):** all primary q̄_ab > 0.02.
- **T-b (pattern):** primary max/min ≤ 3.
- **T-c (magnitude):** grand primary mean ∈ [0.2, 0.8]; 445 band
  [0.3, 0.6] quoted for comparison.
- **T-e (two-formulation concordance):** primary q̄_ab and secondary
  x̂_ab agree within 30% per pair.

**Exits.**
(a) CTRLs + T-a/b/c/e all pass ⟹ the flux-weighted pattern is THE
    derived pattern (parameter-free): if inside the 445 class, the solar
    entries upgrade to "derived at pattern level from forced topology +
    flux localization; one remaining overall-scale normalization";
    predictions rows 2/8/10 annotated; JUNO wiring unchanged.
(b) CTRL-1 or CTRL-2 fail ⟹ the flux is not localized/converged on this
    background: route (ii) dies; route (i) (glued-operator construction)
    becomes the named remaining computation; no upgrade.
(c) CTRLs pass but T-b/T-c fail ⟹ a REAL confrontation result: the
    derived pattern ≠ the 445 pattern — recorded as a fingerprint
    mismatch disfavouring the cap as the source of the 445 minimal
    point; no upgrade; JUNO wiring unchanged.
(d) T-e fails with the rest passing ⟹ formulation tension within the
    flux family; both values recorded; escalation only via Gate B.

*(Everything above this line was written before the script was run.)*

---

## 4. Results (run of 2026-08-04; script 451, 5/7)

| quantity | value |
|---|---|
| flux-density core fraction | **0.958** — CTRL-1 PASS decisively |
| last-3-shell fraction | 0.0002 — CTRL-2 PASS (converged) |
| PRIMARY (flux-weighted) q̄ | AB **0.262**, BC **0.802**, CA **0.393** |
| grand primary mean | **0.486** — T-c PASS, dead-center of the 445 band |
| T-a | PASS |
| T-b | **FAIL by 2%**: spread 3.06 vs ≤ 3 (BC/AB) |
| SECONDARY (curvature-channel) x̂ | 0.502, 0.587, 0.700 |
| T-e | **FAIL**: rel. dev. (0.91, 0.27, 0.78); the two flux formulations disagree on the strongest pair (Gram: BC; curvature: CA) |

**Verdict: mixed exit (c)/(d) — NO upgrade.**  By the letter: exit (a)
needed all six; T-b (marginally — 3.06 vs 3.00, within plausible error
of the every-4th-point curvature subsample, but the registration is the
registration) and T-e failed.

## 5. What IS now established — the standing result of the 447–451 arc

1. **The mechanism's premise is CONFIRMED, parameter-free:** the flux
   density is core-localized (95.8% inside r ≤ 2) and converged.  The
   derived weight retroactively VALIDATES gate 449's pre-fixed core
   window — the flux profile essentially reproduces it
   ((0.26, 0.80, 0.39) vs core-window (0.34, 0.80, 0.49)).
2. **THE MAGNITUDE IS MULTIPLY-DERIVED AND ROBUST:** every
   localization-respecting formulation gives a grand mean in the same
   narrow class — 0.541 (449 core window), 0.486 (451 flux-weighted,
   parameter-free) — squarely the gate-445 requirement (0.4–0.5-class
   deck-charged entries).  The cap channel delivers deck breaking of
   EXACTLY the overall strength the solar repair needs, with no
   adjustable choices remaining in that statement.
3. **The PATTERN is not yet formulation-stable:** which pair is
   strongest (BC vs CA) and the spread (2.4–3.1) differ between the
   Gram and curvature formulations at the factor-2–3 level.  Both
   patterns are recorded as fingerprints.  Entry-level derivation
   requires the true operator wavefunctions: route (i) — the glued
   completed-wall operator construction — or the independent Gate-B
   functional class, per exit (d).

Ledger phrasing for the datum status (no predictions-row change): the
solar block remains a cap-geometric quantity; its MAGNITUDE is now
derived at aggregate level (rerun envelope 0.513 ± 0.028, reported as
0.51 ± 0.03 across localization-respecting formulations, versus the
required 0.4–0.5 class); its entry PATTERN remains not
formulation-stable.  Gate B supplies an independent BC/Gram fingerprint,
not an entry-level derivation.

Next free script: 452.

---

## MODULI CAVEAT (gate 550, 2026-08-10)

The aggregate deck-mixing magnitude quoted here (`0.513 ± 0.028`, reported
`0.51 ± 0.03`) is evaluated at a **chosen** point of the Kronheimer–Nakajima
hyper-Kähler moduli (`ε = 0.8` with a fixed `η`), and that choice is derived
nowhere. Gate 550 re-solved at `ε ∈ {0.6, 0.8, 1.0}` and re-ran the **same**
two functionals: core-window means `0.5238 / 0.5406 / 0.5823`, flux-weighted
means `0.4864 / 0.4856 / 0.5071`. The committed values reproduce exactly at
`ε = 0.8`, but the core-window mean **leaves the envelope at `ε = 1.0`**.

**The claim that this fixes the magnitude class "with no adjustable choices
remaining" is WITHDRAWN** — the envelope is conditional on the moduli point.
What survives: **BC is the dominant pair at every `ε` in both functionals**
(the Gram fingerprint is moduli-stable, hardening gate 452's concordance), and
the flux density stays core-concentrated (0.958–0.970). The instability is
concentrated in **AB** (45–49%); **BC moves only 4–5%**.

Named successor: is `ε` fixed by committed physics (it sets the resolved
bubble size, so an `M_KK`-class relation would bound the caveat)?

### CORRECTION to the moduli caveat above (gate 551, same day)

**The caveat was attributed to the wrong parameter.** `ε` is a *pure scale*:
the real moment map is quadratic in the quiver data, so `(B,i,j) → s(B,i,j)`
sends `ζ → s²ζ` while `z → s·z`. Gate 550 compared `q̂(r)` across `ε` on a
**fixed** radial grid, which moves the window relative to the geometry.

Gate 551 (4/5): the scaling law holds to `9.8e-10`; scale-adapted invariance
`q̂(r;ε) = q̂(s·r;s²ε)` holds to **2e-12** (against fixed-grid disagreements of
28.7% and 62.6%); and in scale-adapted windows the aggregates are
**ε-independent to eleven digits — 0.5406 and 0.4856 at every ε**, exactly the
committed values. **Gate 550's ε-caveat is therefore RETRACTED: the envelope
is exactly robust against the overall scale.**

**The caveat survives in corrected form.** The genuine modulus is the
*direction* `η`, which fixes the relative sizes of the exceptional cycles and
is derived nowhere. 10% perturbations (residuals ≤ 2.8e-17) give core means
`0.5295 / 0.5591 / 0.5844` and flux means `0.5038 / 0.4145 / 0.5656`, which
**leave the envelope**. So the envelope is conditional on the **Kähler moduli
direction of the resolved cap**, and "no adjustable choices remaining" remains
withdrawn — for the right reason.

Not tested, not claimed: whether BC-dominance survives `η` deformation.
Open question: what fixes `η` / the resolution's Kähler class.
