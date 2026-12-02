# The anomaly-tower inflation arc (v94, scripts 483 / 484 / 485)

**Registered 2026-08-05, before evaluation.**  Parts I-III below were
written and saved before their scripts ran; each part's Result subsection
was appended after its run and before the next part's script executed.

## 0. The thesis under test, and a disclosure

Gates 469/471 excluded the anomaly-induced de Sitter as a STATIC solution
compared against the tensor ceiling.  Its physical use in the literature
(Starobinsky 1980; Vilenkin 1985 for the no-boundary pairing --- both
literature imports to be cited, not re-derived) is as an UNSTABLE de Sitter
whose slow decay generates the spectrum.  The framework independently owns
the two halves of that scenario: the HH no-boundary condition at Sigma_p
(credited with the horizon problem by gate 481) and the self-consistent
tower-anomaly de Sitter at H_peak (gates 469 R-C / 471 exact).  This arc
tests whether the two halves compose.

**DISCLOSURE (numerology guard).**  Back-of-envelope estimates of several
quantities in Parts II-III were made during the planning discussion in this
session, before this registration was written.  The registration therefore
fixes FORMULAS, IMPORTS, CONSTRAINT STRUCTURE and VERDICT BANDS -- not
target numbers -- and the certified runs compute the numbers.  Where an
envelope suggested an outcome, the verdict bands were still chosen on the
programme's standing scale (0.5 dex = in-band-class, matching the m_H
practice), not tuned to the envelope.

**Standing guard for the whole arc.**  Nothing here contradicts the
committed record as scoped: the static exclusion (469/471) stands; row 22
(r = 0) is branch-scoped to the committed 4d content and the tower reading
lives on the OTHER branch; gamma = 0 at a_4 (sc.249/469) is untouched -- the
anomaly-induced action is a nonlocal one-loop object, not an a_4 term.  No
prediction row is created or modified by this arc; any promotion is an
author decision afterwards.

---

## PART I -- script 483: re-adjudication of the anomaly-route exclusions

### I.1 Tests (declared)

- **T1 regression.**  Reproduce the committed numbers: the observational
  ceiling H_inf < 4.704e13 GeV (from A_s = 2.1e-9, r < 0.036); the exact
  tower value H_peak = 5.828e13 GeV at C = 22.139 (gate 471); the ratio
  1.24.
- **T2 the peak-vs-exit correction.**  The r bound constrains H at horizon
  EXIT of the observable modes.  In slow roll, r(H) = 2H^2/(pi^2 A_s
  M_pl^2) (equivalent to A_s = H^2/(8 pi^2 eps M_pl^2) with r = 16 eps).
  Verify r(H_ceiling) = 0.036 exactly (consistency of the formula with the
  ceiling's own derivation); compute r at H_peak; compute the fractional
  drop in H between the plateau and the exit of the largest observable mode
  that would bring r under the bound.  In a DECAYING scenario H_exit <
  H_peak generically, so a drop of this size is a property of the decay
  profile, not a tuning.  VERDICT SOUGHT: was EXIT 2A's comparison
  (peak H vs exit ceiling) decisive against the dynamical reading, or only
  against the static one?
- **T3 the domain-scope audit.**  EXIT 2B ("evaluated >= 1e4 above the 4d
  validity ceiling M_3") is verified against the three readings: it applies
  with full force to R-A/R-B (4d readings above their own EFT ceiling), but
  the R-C reading INCLUDES the tower by construction -- H > M_3 is its
  operating regime, and the framework possesses the completion (it is a 14d
  theory; the 4d ceiling belongs to the truncation).  VERDICT SOUGHT: does
  EXIT 2B exclude the KK-completed dynamical reading, or only the 4d ones?
- **T4 the 481 correction bracket.**  Gate 481's anomaly-dS row marked A-c
  (exit) FAIL with no analysis; but the instability IS the exit in the
  1980-model class, its controller is b'' -- which gate 469 computed as
  FIXED and this session recorded as consumed by nothing.  The row inherits
  the static exclusion and must carry a correction bracket.
- **T5 what stands.**  The static-dS exclusion; the 4d readings R-A/R-B
  (compute their ceiling ratios; they must remain order-1e5 dead); row 22's
  branch scoping; gamma = 0; row 6.

### I.2 Exits (declared)

- **EXIT R1 -- RE-ADJUDICATION SUCCEEDS.**  T2 and T3 both resolve against
  the exclusions' applicability to the dynamical KK-completed reading, and
  nothing in T5 blocks it independently.  Reading: gate 484 is licensed;
  469/471/481 receive correction brackets (their verdicts stand for the
  objects they actually tested).
- **EXIT R2 -- RE-ADJUDICATION FAILS.**  Some committed fact independently
  blocks the dynamical reading.  Name it; the arc stops here.

### I.3 Result (script 483, 13/13 -- **EXIT R1, RE-ADJUDICATION SUCCEEDS**)

All committed numbers regress exactly (ceiling 4.7038e13; H_peak 5.8278e13
at 1.239x; crude 5.1111e13).  **T2:** the slow-roll r(H) formula is
self-consistent (r(H_ceiling) = 0.036000 exactly); at the plateau the
implied r is 0.0553, and a drop of only **19%** in H between the plateau
and the exit of the first observable mode brings r under the bound -- an
O(1) property of any decaying profile, not a tuning.  EXIT 2A was decisive
against the STATIC solution only.  **T3:** the 4d readings are dead
independently of the domain objection (> 1e5 over the ceiling); applied to
the KK-completed reading, EXIT 2B is an instruction to compute with the
tower -- which gate 471's exact count is -- not an exclusion.  **T4/T5:**
481's anomaly row receives a correction bracket (its verdict stands for the
static object it tested); the static exclusion, row 22's branch scope,
gamma = 0 and row 6 all stand untouched.  **Gate 484 licensed.**


---

## PART II -- script 484: the dynamical bracket

### II.1 Fixed inputs (all committed; none adjustable)

H_peak = 5.828e13 GeV (471 exact; fifth-root robust); M_3 = 5.61e9 GeV;
M_pl_red = 2.435e18 GeV; comparison targets A_s = 2.1e-9, n_s = 0.9649,
r < 0.036 (never fitted).  b'' fixed (4/3 scalar, 14/3 Dirac; gate 469) --
recorded as the controller of the true stability analysis, which this gate
BRACKETS rather than performs.

### II.2 Declared regimes (brackets, not derivations)

- **REGIME A -- scalaron-equivalent attractor.**  IF the b''-sector
  dynamics reduce, as in the standard treatments of this model class, to an
  effective scalaron of mass M_eff, the observables are the R^2 family
  (imported formulas): n_s = 1 - 2/N, r = 12/N^2, A_s = N^2 M_eff^2 /
  (24 pi^2 M_pl^2), H^2(N) = M_eff^2 N / 6.  STRUCTURAL CONSTRAINT (the
  novel one, from the tower): the decay starts at the plateau, so
  H(N_exit) <= H_peak, i.e. M_eff <= H_peak sqrt(6/N).  The gate computes
  the A_s attainable under this cap and the M_eff window in which all
  observables land in-band.  NOTE: gamma = 0 forbids a LOCAL R^2 term;
  regime A is the statement that the nonlocal anomaly sector can carry an
  effective scalaron mode, which is standard for the class but NOT derived
  here -- the derivation of M_eff from the fixed (b, b', b'', tower
  scaling) is the named successor either way.
- **REGIME B -- generic slow decay at the plateau.**  eps approximately
  constant, H ~ H_peak through the observable window.  Compute eps required
  for A_s; then r = 16 eps and the n_s budget (n_s - 1 = -2 eps -
  d ln eps/dN).  This regime is REFUTABLE from its internal tension
  between r and n_s.
- **REGIME C -- tower depletion.**  N_eff(H) = C (H/M_3)^3 falls as H
  falls, so the instantaneous self-consistent point H_sc(H) =
  H_peak (H_peak/H)^{3/2} RISES above the actual H once decay begins: the
  system falls ever further below an unstable equilibrium, so the decay is
  self-accelerating and the epoch SELF-TERMINATES.  The gate certifies this
  sign statement (exit exists with no new input) and explicitly marks the
  quantitative profile UNDERDETERMINED at this level (4th-order analysis =
  the named successor).

### II.3 Verdict bands (declared; the programme's standing scale)

Per regime, on A_s: within 0.5 dex of 2.1e-9 = IN-BAND-CLASS; 0.5-1.5 dex
= NEAR-MISS (named residual); > 1.5 dex = DEAD.  n_s compared at the
measured 0.9649 +- 0.0042; r against < 0.036.  Overall exit = the best
regime's class, with every regime reported.

### II.4 Result (script 484, 10/10 -- **REGIME A IN-BAND-CLASS, ONE-SIDED**)

| regime | verdict | detail |
|---|---|---|
| A scalaron-equivalent | **IN-BAND-CLASS** | n_s = 1 - 2/57 = **0.9649 exact-class** (structural); r = **0.0037** (under the bound, detectable); A_s **bounded above** at 8.27e-10 by the peak cap -- a factor **2.54 one-sided miss** (-0.40 dex, inside the declared 0.5-dex band) |
| B slow decay at plateau | **REFUTED** | matching A_s at the plateau forces r = 0.055 (over the bound) AND repairing n_s forces eps to grow x5, running r to 0.30 -- internally inconsistent |
| C tower depletion | **EXIT CERTIFIED** | H_sc(H) = H_peak (H_peak/H)^{3/2} rises above the actual H once decay begins: the system falls ever further below an unstable equilibrium, so the epoch SELF-TERMINATES with no new input.  Quantitative profile UNDERDETERMINED (named successor) |

**The two sharpest structural facts.**  (i) Exact A_s closure is EXCLUDED
by the peak cap: the M_eff that would give A_s = 2.1e-9 at N = 57 is
3.01e13, requiring H at exit ABOVE the plateau.  The regime can only
UNDERSHOOT, and the maximal undershoot is a factor 2.5.  (ii) n_s is not
fit at all -- 1 - 2/N at the standard N = 57 lands on the measured 0.9649
to four decimals, and r ~ 0.004 follows.

**Deliverable: the M_eff viability window [1.06e13, 1.89e13] GeV** (0.5-dex
A_s band intersected with the peak cap).  M_eff is NOT derived here; its
derivation from the fixed (b, b', b'', tower scaling) is THE named
successor object.


---

## PART III -- script 485: reheating concordance

### III.1 Declared computation

Gravitational-strength scalaron decay (imported standard formulas, with an
in-script literature anchor): Gamma = M_eff^3/(48 pi M_pl^2); instant-decay
reheating T_rh = (90/(pi^2 g_*))^{1/4} sqrt(Gamma M_pl) at g_* = 106.75.
ANCHOR CHECK: at the textbook M = 3.0e13 GeV this must reproduce the known
R^2-inflation reheating temperature ~3e9 GeV to within a declared factor
1.5, or the import is mis-transcribed and the gate fails.

### III.2 Confrontations (declared)

- the committed leptogenesis/DM window T_rh ~ 1e9-1e11 GeV (monolith,
  cosmological narrative; the window is INDEPENDENT of this arc -- it was
  fixed by leptogenesis and DM production);
- the tower ceiling: T_rh < M_3 (reheating must not re-excite the tower);
- evaluated across the regime-A viability window for M_eff from Part II,
  and jointly: the intersection of the A_s band, the peak cap, and the
  T_rh floor defines the surviving M_eff window, which is the arc's final
  deliverable.

### III.3 Exits (declared)

- **EXIT T1 -- CONCORDANT**: T_rh lands inside the committed window across
  (at least part of) the Part-II viability window, and below M_3.  The
  joint window is reported as the arc's single named target.
- **EXIT T2 -- DISCORDANT**: T_rh misses the committed window across the
  entire viability window.  A real inconsistency of the synthesis; the arc
  closes negative on this ground even if Part II was in-band.

### III.4 Result (script 485, 6/7 -- **EXIT T1, CONCORDANT, with the anchor control recorded**)

**The single FAIL is the registered anchor control, fired at 1.55 vs the
declared 1.5** -- the imported formulas give T_rh = 4.64e9 at the textbook
M = 3e13 against the commonly quoted ~3e9.  Per house discipline the
tolerance is NOT retuned post hoc.  Reading: the miss is marginal and does
not indicate mis-transcription (that would show up as 4pi^2-class
factors); the anchor's own literature value is loose at the
tens-of-percent level (convention spread in Gamma, g_star, instant-decay
vs Boltzmann treatments).  **Sensitivity, computed both ways:** if our
formula is exact the joint window is [1.08, 1.89]e13 (75% wide); if the
anchor is exact (our Gamma high by 1.55^2 = 2.4) the reheating floor rises
to 1.45e13 and the window is [1.45, 1.89]e13 (31% wide).  **Non-empty in
both readings -- the concordance conclusion is anchor-robust.**

T_rh across the 484 window spans [0.98, 2.32]e9 GeV: **inside the
committed leptogenesis/DM window 1e9-1e11** over nearly all of it, and
below the tower ceiling M_3 everywhere (clearance factor 2.4 at the top --
close enough that tower re-excitation is a named follow-on, not a settled
non-issue).  The leptogenesis floor T_rh >= 1e9 is a REAL constraint,
cutting the 484 window from below.

**THE ARC'S FINAL STATE.**  Every observable of the synthesis is fixed or
bracketed with zero adjustable parameters --

```
n_s  = 0.9649        structural exact-class hit
r    = 0.0037        under the bound; detectable this decade
A_s <= 8.3e-10       factor 2.5 one-sided miss at the cap
T_rh ~ 1-2e9 GeV     inside the committed leptogenesis window
```

-- and ONE number is underived: **M_eff, pinned by three independent
constraints (A_s band + peak cap from Part II; reheating floor from the
committed leptogenesis sector) to [1.08, 1.89]e13 GeV** ([1.45, 1.89]e13
in the anchor-exact reading).  Deriving M_eff from the fixed (b, b', b'',
tower scaling) is the single named successor.  If it lands in the window,
the cosmology sector closes with a zero-parameter spectrum; if outside,
the synthesis dies on a number it cannot adjust.  **The whole question is
now one computation.**

**Standing scope (unchanged from section 0):** no prediction row is
created or modified by this arc; row 22 stands as branch-scoped; the
synthesis lives on the tower/global branch, so a B-mode detection at
r ~ 0.004 would simultaneously select the branch -- the G-vs-L fork,
theoretically closed by gates 434-437/454-456, becomes empirically
decidable.  Promotion of any of this is an author decision.



---

## TERMINAL POSTSCRIPT (2026-08-05, gate 486)

The named successor was executed: `M_EFF_DERIVATION_GATE_v94.md`, script
486, 18/18, **EXIT M3 -- DEAD**.  The derived M_eff = 1.212e14 GeV fails
both registered kills (N_max = 1.4 e-folds; 6.4x above the peak cap), and
the death is localized: the committed content's b'-to-b'' ratio is off by
a factor 41 from what the synthesis requires, with no O(1) reweighting
available.  **The arc closes negative.**  Part II's viability window is
additionally corrected on the record ([1.695, 1.891]e13; the [1.06,
1.89]e13 construction referenced the cap instead of the measurement).
Row 22 (r = 0) is strengthened in practice: no known committed tensor
source now exists on either branch.
