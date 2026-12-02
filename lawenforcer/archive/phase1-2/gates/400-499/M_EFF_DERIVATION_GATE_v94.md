# The M_eff derivation (v94, script 486)

**Registered 2026-08-05, before the certified run.**  Sections 0-4 were
written and saved first; section 5 records the result.

## 0. What this gate is, and a full disclosure

This is the named successor of the 483-485 arc: derive the effective
scalaron mass M_eff from the fixed anomaly content and the tower scaling,
and confront it with the joint viability window.  Everything in the chain
is committed or triple-anchored; there is no adjustable number anywhere.

**DISCLOSURE (numerology guard, stronger than usual).**  The full
derivation chain below was worked through in planning, in this session,
BEFORE this registration was written -- including its numerical endpoint.
The planning result was M_eff ~ 1.2e13 GeV with A_s landing in the declared
NEAR-MISS class.  This registration therefore cannot pretend the answer is
unknown.  What it does instead is fix the DERIVATION CHAIN, the ANCHORS
that certify each step, and the VERDICT BANDS (unchanged from gate 484's
declared scale), so that the certified run is a reproducible record whose
every step can fail independently.  If any anchor fails, the gate fails
regardless of where the endpoint lands.

**A second disclosure: a bug found in gate 484 during planning.**  Gate
484's "in-band M_eff window" [1.06, 1.89]e13 was constructed as +-0.25 dex
in M around the CAP value -- i.e. A_s within 0.5 dex of the CAP's A_s --
instead of within 0.5 dex of the MEASURED A_s as its own registration
declared.  The corrected A_s-band edge is M >= 1.695e13, so the corrected
joint window is **[1.70, 1.89]e13 GeV** (and it becomes reading-independent
of the 485 anchor discrepancy, since the A_s edge exceeds both T_rh
floors).  This gate re-derives the window from the declared bands, checks
the correction in-script, and the arc doc / ledger rows receive brackets.

## 1. The derivation chain (declared)

1. **The b''-box-R anomaly term is the image of a local R^2 term.**  Under
   an infinitesimal conformal variation delta g = 2 omega g, the local term
   beta int sqrt(g) R^2 has trace -12 beta box R (derived in-script from
   the transformation R -> R - 2 omega R - 6 box omega, sqrt(g) ->
   (1+4 omega) sqrt(g); a symbolic check, not an import).  Hence a
   b''-box-R term in <T> corresponds to beta_eff = -b''/12, and the
   b'(E_4 - (2/3) box R) structure is NOT part of this image (it is the
   conformally paired combination) -- which is exactly why b'' being fixed
   (gamma = 0, gate 469) makes M_eff a derived number here while it is
   scheme-dependent generically.
2. **The scalaron mass.**  S = (M_pl^2/2) R + beta_eff R^2 is the R^2
   family with 1/(6 M_eff^2) = 2 beta_eff / M_pl^2, i.e.
   **M_eff^2 = M_pl^2/(12 beta_eff) = -M_pl^2 / b''_phys** (reduced
   Planck).  Non-tachyonic iff b''_total < 0.
3. **Per-field b'' values (360-unit convention of gates 249/469).**
   Scalar +4/3 and Dirac +14/3 are REGRESSIONS against gate 469's
   certified values.  The VECTOR b'' is not in the committed record (its
   b, b' charges were declared imports); it is COMPUTED here from the
   Gilkey a_4 assembly for the Maxwell-plus-ghost system (E = -Ric on the
   4-component block, tr Omega^2 = -|Riem|^2, ghosts = -2 minimal
   scalars), under a **TRIPLE ANCHOR that must reproduce all three known
   vector charges or the gate fails**:
   gamma_v = 0 (conformal invariance of Maxwell), alpha_v = +36/360
   (= 12/120, the imported C^2 charge), beta_v = -62/360 (the imported
   E_4 charge).  Only then is the box-R piece of the same assembly
   trusted, and b''_v = box_total + (2/3) beta_v per gate 469's own
   formula.
4. **Tower weighting.**  Exactly as gate 471 built C = (sum w' n)/72 =
   22.139 for b', the b'' analogue is C'' = (sum w'' n_dof)/72 with the
   SAME content assignment per level (N_s, N_f, N_v) = (28, 24, 21) and
   the SAME exact Weyl coefficient 1/72 (certified by 471's CTRL-A).
   Then b''_phys(H) = C'' (H/M_3)^3 / (360 (4 pi)^2).
5. **Evaluate at the plateau** H_peak = 5.8278e13 (471 exact) and form
   M_eff.  Then compute, with no further freedom: the e-fold budget
   N_max = 6 (H_peak/M_eff)^2 (must be >= 57); n_s = 1 - 2/57;
   r = 12/57^2; A_s = 57^2 M_eff^2/(24 pi^2 M_pl^2); T_rh via gate 485's
   anchored formulas (both anchor readings).

## 2. What can kill it (declared)

- any of the three vector anchors fails -> EXIT M4, nothing else reportable;
- b''_total > 0 -> tachyonic -> EXIT M3 DEAD.  NOTE the non-trivial
  structure: scalars and fermions alone give b'' > 0; only the gauge
  sector can flip the sign.  The framework's 21 vectors either save it or
  they don't;
- N_max < 57 -> the observable window does not fit under the plateau ->
  EXIT M3 DEAD;
- A_s more than 1.5 dex from 2.1e-9 -> EXIT M3 DEAD (gate 484's bands).

## 3. Exits (declared)

- **EXIT M1 -- IN-WINDOW.**  M_eff lands in the corrected joint window
  [1.70, 1.89]e13: the cosmology sector closes with a zero-parameter
  spectrum (A_s within 0.5 dex, T_rh in the leptogenesis window, n_s and
  r structural).  Promotion decision to the author.
- **EXIT M2 -- NEAR-MISS.**  All structural gates pass (sign, cap, e-fold
  budget, T_rh) but A_s lands 0.5-1.5 dex from the measurement.  The miss
  is localized and the named residual is the depletion-corrected spectrum
  profile (regime C's certified self-steepening decay modifies the pure-R^2
  A_s formula by an O(1) profile factor this bracket does not compute).
- **EXIT M3 -- DEAD** (any kill above): the synthesis dies on a number it
  cannot adjust, and the arc closes negative -- reported as prominently as
  a success.
- **EXIT M4 -- ANCHOR FAILURE**: the machinery is wrong; no verdict.

## 4. Standing scope

Carried unchanged from the arc: no prediction row is created or modified;
row 22 stands branch-scoped; the massive-KK anomaly weighting remains the
declared model-level assumption of the whole tower reading; promotion is an
author decision.

## 5. Result (script 486, 18/18 -- **EXIT M3, DEAD**)

### 5.1 Two process disclosures first

**The planning envelope was WRONG by a factor of 10.**  Section 0 disclosed
a planning endpoint of M_eff ~ 1.2e13 (near-miss class).  The certified
computation gives **M_eff = 1.212e14 GeV** -- the planning arithmetic
slipped a decade in the final division (M_pl/2.0e4 = 1.2e14, not 1.2e13).
The registration's anchor-and-kill structure existed for exactly this
contingency, and it worked.

**The first certified run (13/18) had a hardcoded verdict.**  Its verdict
block printed the planning numbers instead of computed values; the five
FAILs were the registered kills firing against the real number plus an
arbitrary sanity band.  The script was repaired to a fully computed verdict
(anchors and kills untouched; the sanity band widened to a pure unit-error
guard) and re-run: 18/18 with EXIT M3 computed from the run.  Both runs are
part of the record.

### 5.2 What the derivation gives

Every anchor passed: the scalar/Dirac b'' regressions (4/3, 14/3), and the
vector triple anchor -- the Gilkey assembly for Maxwell + ghosts reproduces
**gamma_v = 0 exactly, alpha_v = +36/360 = 12/120, beta_v = -62/360**, all
three known charges, from which the same assembly certifies
**b''(vector) = -232/3** (a new committed-machinery by-product).

```
sum w'' n = 28(4/3) + 24(14/3) + 21(-232/3) = -4424/3
C''       = -553/27 = -20.48        (b' analogue regresses to 22.139)
|b''_phys(H_peak)| = 4.039e8
M_eff     = M_pl / sqrt|b''| = 1.212e14 GeV
```

The SIGN gate passed non-trivially: scalars + fermions alone give +448/3
(tachyonic); only the 21 gauge vectors flip it.

### 5.3 The kills

- **e-fold budget: N_max = 6 (H_peak/M_eff)^2 = 1.4 << 57.**  The scalaron
  is HEAVIER than the plateau Hubble rate (M_eff/H_peak = 2.1): the
  anomaly-de-Sitter decays within ~1 Hubble time and no observable mode can
  exit during the decay.
- **peak cap: M_eff = 1.21e14 >= 1.89e13**, by a factor 6.4.

### 5.4 The death, localized (the useful part)

Fitting 57 e-folds under the plateau requires |C''| >= 841 against the
committed 20.48 -- **a factor 41, far beyond any O(1) reweighting** of the
declared content (massive-vector Stueckelberg shifts are ~2%-level).
Equivalently: the plateau that the committed b'' would need is
H* = 2.10 x H_peak, but the plateau is FIXED by the b' sector.  **The b'
and b'' sectors of the SAME committed content disagree by exactly the
factor that kills the synthesis.  No knob exists.**  The regime-C depletion
residual steepens the decay and makes it worse, not better.

### 5.5 Consequences

- **The anomaly-tower inflation synthesis (483-485) CLOSES NEGATIVE.**  Its
  registration said "out => the synthesis dies on a number it cannot
  adjust"; it did.  The arc's structural findings stand as recorded
  (483's static-vs-dynamic distinction was valid; 484's brackets were
  brackets; 485's concordance was conditional on a window the derived
  number does not reach).
- **Row 22 (r = 0) is STRENGTHENED in practice**: the one candidate
  primordial-tensor source on the tower branch is now dead by its own b'',
  so no known committed tensor source exists on EITHER branch.  Formal
  extension of the row's scope is an author decision.
- **The n_s/A_s structural debt (gates 479/480) stands** as the cosmology
  sector's honest bottom line: no source for the primordial spectrum, now
  with the boundary route (480) AND the tower-anomaly route (486) both
  closed by computation rather than by assumption.
- By-products retained: b''(vector) = -232/3 (triple-anchored); the
  corrected joint-window construction ([1.695, 1.891]e13, superseding gate
  484's buggy [1.06, 1.89]e13 -- now moot but on the record).

