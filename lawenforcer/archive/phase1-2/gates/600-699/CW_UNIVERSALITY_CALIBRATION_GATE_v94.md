# Gate 674: P-CWU calibration — does the frozen method reproduce its own precedent? (v94)

**Planned certificate:** `scripts/674_pcwu_calibration.py`

**Registration frozen on 2026-08-20 before the certificate was created or
run.**  Author authorization for this gate: the in-session instruction of
2026-08-20 ("write and run the certificate") following the 673 report.
Read-only inputs: the 673 record (`CW_UNIVERSALITY_SCOPING_GATE_v94.md`,
EXIT Z, freeze `95a0a966…`), `workplans/P_CWU_WORKPLAN.md`,
`scripts/232_hosotani_r_derivation_quotient_selection.py`,
`scripts/233_orientation_deanchoring.py`,
`scripts/237_quotient_moduli_hessian.py`,
`paper/sm_from_lorentzian_metrics_standalone_clean.tex` (quotation only).

**The question (the 673-frozen MUST-PASS, K-CAL).**  With the frozen
ζ(−1/2)-Casimir method, reproduce by INDEPENDENT RECOMPUTATION:
(a) sc.233 T9 — the reference-vacuum Hessian is POSITIVE-DEFINITE at the
derived `r = 25/106` in the committed orientation, with the exact window
`r > 2/11`; and (b) sc.237 T19 — the TOTAL quotient moduli Hessian
(classical + fermionic one-loop − gauge bound) is positive.  The
global-energetic-minimum claim is NOT a target (sc.232's HONEST NEGATIVE,
disclosed at 673).  `r = 25/106` enters as the committed upstream input
(sc.232's exact ratio), not re-derived here.

**Scout disclosed in full — expected exit CAL-PASS.**  Both precedent
scripts were read in full before this registration; a calibration gate's
targets are inherently known, and the REGISTERED BLIND is (i) whether an
independent implementation — different code paths, a different physical
basis, and additional exact derivations — reproduces them, and (ii) the
precedents' re-run behaviour today.  Disclosures:

1. **Expected environmental failures on re-run (pre-declared exactly):**
   sc.233 and sc.237 hard-code the monolith at the PRE-REORG root path
   (`../sm_from_lorentzian_metrics_standalone_clean.tex`); after the
   2026-08-17 reorganisation the monolith lives under `paper/`.  Their
   tex-guard checks are therefore expected to fail ENVIRONMENTALLY today:
   sc.233 {T5, T6, T20, T25}; sc.237 {T25}.  The kill K-CAL applies to
   MATHEMATICAL checks only; the certificate must verify that every
   re-run failure lies inside the pre-declared environmental set and
   that every displaced tex needle verifies against the CURRENT
   `paper/` path.  (The stale-path class across pre-reorg scripts is a
   repo-health item outside this gate.)
2. **Independence plan:** leg A rebuilds the weight systems and Hessian
   in a DIFFERENT physical basis, derives the windows analytically
   (block-diagonality of the form + exact proportionality of the
   fermionic to the adjoint block restrictions: SU(4) factor 44/8 ⟹
   threshold `2/11`; L/R factor 88/8 ⟹ `1/11`) rather than probing;
   leg B rebuilds T* in a different arithmetic representation (doubled
   integers vs Fractions), recomputes the deck multiplicities,
   verifies the 2×2 block identity by coefficient comparison, and
   evaluates the relative curvature K_F by THREE schemes: sc.237's
   Abel/Richardson ladder, direct 12-period block summation, and an
   EXACT closed form derived in this scout and disclosed now so it
   cannot pose as blind:
   `K_F = (2/9) · Σ_{a=0..11} ΔN(a) · ψ((a+1)/12)`
   (from `per-j curvature = (8/3)(1 − 1/(j₂+1))`, the mean-zero
   periodicity killing the constant, and the standard digamma sum for
   periodic coefficients).  All three must agree, and match sc.237's
   printed K_F.
3. **Convention-robust form:** sc.237's T23 names a factor-2
   trace-convention caveat on the FLIP verdict.  For the committed-
   orientation target (b), the certificate additionally verifies the
   convention-robust inequality `(528 − 3·96)·K_F = 240·K_F > 0`, which
   holds with the classical term set to zero — so target (b) does not
   depend on the flagged convention.

## Registered exits

1. **EXIT CAL-PASS — the must-pass passes:** both targets reproduced
   independently; all three K_F schemes agree; every re-run failure is
   in the pre-declared environmental set; 675 is armed.
2. **EXIT K-CAL — the kill:** a mathematical target fails to reproduce;
   the arc dies at calibration (workplan rule).
3. **EXIT H/P — evidence/provenance failure** (including any
   log-weighted absolute trace appearing in any chain: the 652 ban).

Everything above this line was frozen before the certificate was created or
run.

## Audited evaluation record (2026-08-20)

```text
21/21 checks passed -- RUN 2 (run-1 disclosure below)
EXIT CAL-PASS -- THE MUST-PASS PASSES: sc.233 T9 and sc.237 T19
reproduced independently; 675 armed
COMMON_ID=sc674-efe460624b1a3a167d56
PAYLOAD_SHA256=efe460624b1a3a167d564dad91632722614f01f082113cbc00c367206f0d5126
```

**Run history (disclosed in full).**  Run 1 printed 16/18 and K-CAL.  The
cause was NOT a target failure: both 673-frozen targets were reproducing
throughout.  The failed check was the scout's SUPPLEMENTARY closed form,
frozen in this registration, which was mis-derived: it kept only the
convergent part of the kernel and assigned zero to the
divergent-oscillating constant part on the grounds of mean-zero
periodicity — but mean-zero kills the COMPLETE-PERIOD grouped sum, not
the ABEL limit.  The committed value (sc.237's heat regulator) is the
Abel/smooth-cutoff prescription — exactly the Gate-652-safe smooth
class — whose constant part has exact value `−(2/9)·Σ a·ΔN(a)`.  The
formula was corrected in the open; no frozen target, tolerance, or exit
was altered.  Run 2: 21/21.

**Both calibration targets reproduced by independent recomputation.**
Leg A (sc.233 T9): different physical basis; block-diagonality + EXACT
proportionality (`M_ferm|su4 = (44/8)·M_adj|su4`, `M_ferm|L,R =
11·M_adj|L,R`) give the windows ANALYTICALLY — committed pos-def iff
`r > 2/11`, standard iff `r < 1/11`, disjoint, dead zone `(1/11, 2/11)`;
at the committed input `r = 25/106` all five leading minors positive
(exact rationals); margins `275/212` and `275/106`.  Leg B (sc.237 T19):
T* rebuilt in doubled-integer arithmetic; deck multiplicities, the 2×2
block identity, and the per-j closed form `(8/3)(1 − 1/(j₂+1))` all
recomputed exactly; total quotient moduli Hessian along the trace
direction = `90.63 (classical) + 338.25 (fermionic) − 184.50 (gauge
bound) = 244.38 > 0`, and the convention-robust form `240·K_F = 153.75 >
0` holds with the classical term removed, so sc.237's T23 caveat cannot
touch the committed leg.

**The calibration's bonus results (sharpening sc.237).**
1. **The exact closed form:** `K_F = (2/9)·[Σ_a ΔN(a)·ψ((a+1)/12) −
   Σ_a a·ΔN(a)] = 0.640621375…`, with `Σ_a a·ΔN(a) = 8` EXACT — sc.237's
   numerically-extrapolated `0.640619` now has an analytic value.
2. **Smooth-class regulator independence:** heat-kernel and geometric
   regulators (Richardson-extrapolated) both reproduce the analytic Abel
   value of the constant part to <2e-3 — the committed prescription is
   canonical within the 652-safe smooth class (echoing g.650's
   profile-universality).
3. **Prescription sensitivity, named:** grouped/Cesàro summation would
   give `2.418399…` instead — the kernel's value is
   prescription-dependent at the level of its divergent-oscillating
   part, and the committed record's class selects Abel/heat.
   **CONSEQUENCE FOR 675 (binding): the frozen functional `F(η)`'s
   regularization must be pinned to the committed heat/Abel smooth
   class in the 675 registration.**

**Environmental note (pre-declared).**  Today's re-runs: sc.233 fails
exactly {T5, T6, T20, T25} and sc.237 exactly {T25} — all tex-guard
checks against the PRE-REORG monolith root path; every mathematical
check passes; all eight displaced needles verified against the current
`paper/` path in-certificate.  The stale-path class across pre-reorg
scripts is a repo-health item outside this gate.
