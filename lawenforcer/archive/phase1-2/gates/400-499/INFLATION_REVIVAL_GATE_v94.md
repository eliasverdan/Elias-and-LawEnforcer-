# Inflation revival gate (v94, script 469)

**Registered 2026-08-04, before any evaluation.**  Sections 1-4 were written
and saved before the code was run.  Section 5 records the result.

## 0. Why this gate exists

Script 249 (2026-07-15) closed the Starobinsky sector negative at `a_4`
order by an EXACT structural vanishing: the anomaly-basis dynamical `R^2`
coefficient is

```
gamma = t1 + (t2 + t3)/3 = 5/4 - 2/3 - 7/12 = 0     EXACTLY
```

(4D conformal invariance of the massless Dirac operator; the committed
`c(R^2) = 125/4` rested on an exact sign erratum in the Lichnerowicz
endomorphism).  `n_s` and `r` were downgraded because their premise -- the
`R + R^2/6 M_S^2` structure -- is absent.

Script 249's own closing sentence named the surviving routes and did NOT
attempt them:

> "Any scalaron must come from beyond-`a_4` input (`a_6`,
> `Lambda^{-2}`-suppressed) or the anomaly-induced nonlocal sector --
> named, not attempted."

Those routes have now been idle for three weeks while forty-plus gates ran
elsewhere.  Meanwhile the monolith states the exposure plainly
(`rem:BI-status`): *"As the framework stands, with no `R^2` structure at
`a_4`, it makes no CMB-scale prediction at all; this is a gap, not a
prediction of null results."*

**This gate attempts both named routes.**  Either it restores the
framework's cosmological prediction sector, or it converts a silent,
open-ended gap into a stated structural result.

## 1. Route 1 -- the local `a_6` route (declared test)

The spectral action expands as `S = sum_k f_{d-k} Lambda^{d-k} int a_k`,
with `a_k` of mass dimension `k`.  The test is whether `a_6` can supply a
Starobinsky `R^2`.

This is a *dimensional* question, not a magnitude question, and it is
decidable exactly.  Test T1: enumerate the dimension of the invariants
carried by each `a_k` slot and identify which slot can carry `R^2`.

## 2. Route 2 -- the anomaly-induced (nonlocal) route

The 4D trace anomaly is written in the standard basis

```
<T^mu_mu> = b C^2 + b'(E_4 - (2/3) box R) + b'' box R
```

with, for `N_s` real conformal scalars, `N_f` Dirac fermions and `N_v`
gauge fields,

```
b  =  (N_s +  6 N_f + 12 N_v) / (120 (4 pi)^2)
b' = -(N_s + 11 N_f + 62 N_v) / (360 (4 pi)^2)
```

**Imported result (declared, literature).**  For the anomaly-induced
effective action together with the classical Einstein-Hilbert term, the
conformally flat equation admits a de Sitter solution with

```
H_0^2 = - M_P^2 / (32 pi b')  ,      M_P^2 = 1/G  (M_P = 1.221e19 GeV)
```

(Starobinsky 1980; Fabris-Pelinson-Shapiro, Nucl. Phys. B597 (2001) 539).
This equation is an IMPORT and is labelled as such; the gate does not
re-derive it.  What the gate supplies is the framework's own `b'`, which
carries **no free parameter**: it is fixed entirely by the committed field
content.  That is the whole point -- the de Sitter scale of this mechanism
is a pure content output.

**The `b''` question (the framework's distinguishing input).**  `b''` is the
one anomaly coefficient normally called scheme-dependent, because it is
shifted by adding a local `R^2` counterterm.  In this framework
`gamma = 0` EXACTLY at `a_4`, so **no local `R^2` counterterm is generated**
and `b''` is not free.  Test T4 extracts its fixed value from the same
Gilkey machinery that script 249 anchored, as

```
b'' = [total heat-kernel box-R coefficient] + (2/3) beta
```

in script 249's 360-unit convention, verified on the conformal-scalar
anchor.  `b''` does not enter `H_0`; it enters the stability/graceful-exit
analysis, which this gate names as a follow-on and does not attempt.

## 3. Content readings (declared before evaluation)

Three readings are evaluated and all three are reported.  No reading is
selected after the fact.

- **R-A, four-dimensional committed content.**  SM plus the framework's
  `nu_R`: `N_s = 4`, `N_f = 24`, `N_v = 12`.  This is the conformal-desert
  content, valid below `M_KK`.
- **R-B, unbroken Pati-Salam content.**  `N_v = 21`
  (`su(4) + su(2)_L + su(2)_R`), one chiral 16 per generation
  (`N_f = 24`), and the committed scalar sector.
- **R-C, KK-completed self-consistent reading.**  In a de Sitter background
  of curvature scale `H`, states of mass `< H` are effectively massless and
  contribute.  With the committed spatial `S^3/T^*` of scale
  `M_3 = 5.61e9 GeV`, the number of tower states below `H` grows as
  `N_eff(H) = N_0 (H/M_3)^3 / 3` for `M_3 < H < Lambda_det`, saturating at
  `N_eff(Lambda_det)` above the cutoff.  `H_0` is then obtained
  self-consistently.  **This reading carries a DECLARED MODELLING
  ASSUMPTION** -- massive KK modes are counted as effectively massless
  conformal states below `H` -- and is labelled model-level throughout.
  `N_0 = 128` is the committed real Majorana-Weyl fibre dimension.

Sensitivity is reported explicitly: in reading R-C the self-consistent
solution obeys `H_0^5 propto M_P^2 M_3^3 / N_0`, so `H_0` depends on the
whole normalisation only through a fifth root.

## 4. Confrontation targets and exits (declared before evaluation)

**Targets.**

- Observational ceiling: `H_inf / M_pl = pi sqrt(A_s r / 2)` with the
  measured `A_s = 2.1e-9` and the BICEP/Keck bound `r < 0.036`,
  `M_pl = 2.435e18 GeV` (reduced).  Computed in-script, not quoted.
- Framework validity ceiling: `M_3 = 5.61e9 GeV`, the declared domain of
  the relative Lorentzian EFT (`E << M_3`, Gates 1-5).

**Exits.**

- **EXIT 1 -- `a_6` ROUTE CLOSED EXACTLY.**  No `a_k` slot with `k > 4` can
  carry `R^2`.  Recorded as an exact structural statement, independent of
  route 2's outcome.  (This exit is expected to fire; if it does not, the
  dimensional bookkeeping of the spectral action is wrong and that is the
  headline instead.)
- **EXIT 2A -- ANOMALY ROUTE EXCLUDED BY DATA.**  `H_0` exceeds the
  observational ceiling in *every* reading.  Reading: inflation closes
  negative on both named routes; the framework has no inflation mechanism
  and this becomes a stated structural hole rather than an open item.
- **EXIT 2B -- ANOMALY ROUTE SELF-INCONSISTENT.**  `H_0 >> M_3` in every
  reading, so the 4D anomaly-induced analysis is evaluated outside its own
  validity domain.  Reading: the mechanism cannot be assessed in 4D and a
  higher-dimensional treatment is the named prerequisite.
- **EXIT 2C -- ANOMALY ROUTE LIVE.**  At least one reading gives `H_0`
  below the observational ceiling.  Reading: the revival is live and
  supplies a falsifiable inflationary scale with no fitted parameter; the
  named follow-ons are the stability/graceful-exit analysis (needs `b''`,
  computed here) and the perturbation spectrum (`n_s`, `r`).
  **Guard:** a reading that fires 2C while violating the framework's own
  validity ceiling must be reported as model-level, not promoted.

Exits 2A/2B/2C are not mutually exclusive across readings; the verdict
records which fires in which reading, and the honest overall reading is the
most conservative one consistent with the framework's declared domain.

---

## 5. Result (script 469, 19/19 PASS)

### 5.1 Route 1 -- CLOSED EXACTLY (EXIT 1 fires)

The spectral action expands as `S = sum_k f_{d-k} Lambda^{d-k} int a_k` with
`a_k` carrying invariants of mass dimension `k`.  `R^2` has mass dimension 4,
so it can appear in **exactly one slot, `a_4`** -- and `gamma = 0` empties
that slot exactly.  `a_6` carries dimension-6 invariants (`R^3`, `R box R`,
...) and cannot supply an `R^2` term *at any coefficient*.

This is stronger than script 249's own phrasing.  Its closing sentence
called the `a_6` scalaron "`Lambda^{-2}`-suppressed", i.e. present but
small.  It is not suppressed: **it is the wrong dimension and does not
exist even in principle.**  Route 1 needs no numerical estimate and admits
no revival.

### 5.2 Route 2 -- the anomaly-induced scale is a pure content output

The framework's `b'` carries no free parameter, so the imported de Sitter
equation collapses to the closed form

```
H_0^2 = 180 pi M_P^2 / N ,        N = N_s + 11 N_f + 62 N_v
```

(verified against the `-M_P^2/(32 pi b')` form to 1e-12).  Anchors: the
conformal scalar reproduces `(3/360, -1/360) = (1/120, -1/360)` and the
Dirac field `(18/360, -11/360) = (6/120, -11/360)`, both textbook, out of
script 249's own Gilkey machinery.  The spin-1 charges `(12/120, -62/360)`
are a declared import.

| Reading | `N` | `H_0` (GeV) | `H_0`/ceiling | `H_0`/`M_3` |
|---|---|---|---|---|
| R-A 4D committed (SM + `nu_R`) | 1012 | 9.13e18 | 1.94e5 | 1.63e9 |
| R-B unbroken Pati-Salam | 1594 | 7.27e18 | 1.55e5 | 1.30e9 |
| R-C KK-completed (MODEL-LEVEL) | 3.23e13 | **5.11e13** | **1.09** | 9.11e3 |

Observational ceiling computed in-script from `A_s = 2.1e-9` and
`r < 0.036`: `H_inf < 4.704e13 GeV`.

*Stand-in flagged:* R-B's scalar count `N_s = 28` (24 coset + 4 Higgs) was
fixed at run time; section 3 registered only "the committed scalar sector".
It is immaterial -- `N` is dominated by the `62 N_v` term and `H_0` scales
as `N^{-1/2}`, so R-B's five-order overshoot is insensitive to it.

**EXIT 2A fires** (every reading exceeds the ceiling) and **EXIT 2B fires**
(every reading sits above the framework's own 4D validity ceiling `M_3`, by
`9.1e3` at best).  The two clean 4D readings overshoot by ~5 orders while
being evaluated ~9 orders outside their domain of validity: doubly dead.

*Robustness against the one import.*  The verdict does not hinge on the
`32 pi` of the imported de Sitter equation.  In the clean readings
`H_0 propto const^{-1/2}`, so even a factor-100 error in that constant moves
`H_0` by 10x against a 1.5e5 overshoot; in R-C `H_0 propto const^{1/5}`, so
the same factor-100 error moves it by 2.5x.  Both conclusions survive.

### 5.3 `b''` is an output, not a scheme choice (new structural statement)

`b''` is the anomaly coefficient normally called scheme-dependent, because a
local `R^2` counterterm shifts it.  Here `gamma = 0` EXACTLY, so the
committed spectral action generates no such counterterm and `b''` cannot be
shifted.  Computed values in script 249's 360-unit convention:

```
b''(conformal scalar) = 2 - 2/3  = 4/3
b''(Dirac)            = 12 - 22/3 = 14/3
```

`b''` does not enter `H_0`; it enters the stability / graceful-exit
analysis.  That analysis is a **named follow-on and is not attempted here**.

### 5.4 The residue: the KK-completed reading lands on the data

The one non-trivial reading is R-C.  Self-consistency holds
(`M_3 < H_0 < Lambda_det`, so the three-dimensional `S^3/T^*` tower is open
and unsaturated; `M_X > H_0`, so the `S^1/Z_2` trace tower is not open and
only three dimensions count).  The solution obeys

```
H_0^5 = 540 pi M_P^2 M_3^3 / N_0
```

so `H_0` depends on the entire normalisation only through a **fifth root**.
It gives `H_0 = 5.11e13 GeV`, i.e. `1.087x` the current observational
ceiling -- an implied `r ~ 0.043` against the bound `r < 0.036`.

This is reported and **NOT promoted**, under the section-4 guard, for two
stated reasons:

1. it violates the framework's own 4D validity ceiling by `9.1e3`, so the
   4D anomaly-induced action is being used outside its domain; and
2. the base multiplicity needed to push `H_0` under the ceiling is
   `N_0 = 194` against the committed `128` -- an **O(1) change flips the
   verdict**, so R-C cannot by itself decide exclusion.

The fifth-root scaling is what makes this interesting rather than
meaningless: a factor 100 error in the normalisation moves `H_0` by only
2.5x.  The quantity is robust; the O(1) multiplicity is not yet pinned.

### 5.5 Net effect on the programme

- Both routes named by script 249 are now **attempted**, not pending.
- Route 1 is closed exactly and permanently.
- Route 2 is not viable as a 4D mechanism, and is domain-invalid in every
  reading.
- **The framework still has no derived inflation mechanism.**  What changes
  is the status of that statement: `rem:BI-status`'s "this is a gap, not a
  prediction of null results" becomes a *stated structural result with both
  candidate routes exhausted*, rather than an open-ended follow-up.
- One decisive follow-on is now well-posed and cheap: the **exact committed
  degeneracy count** on `S^3/T^* x S^1/Z_2` (replacing the declared `N_0`)
  would settle whether R-C sits above or below the ceiling.  Because of the
  fifth-root scaling, that single O(1) number is the whole question.
- Secondary follow-on: the stability / graceful-exit analysis, for which
  this gate supplies the fixed `b''`.

**No prediction-ledger row is created or upgraded by this gate.**  Row 6
(`NO a4-level R^2 inflation`) is unaffected and its status `U` stands.



---

**POSTSCRIPT (2026-08-05, gate 483):** the EXIT 2A/2B verdicts above stand for the object they tested -- the STATIC de Sitter.  Gate 483 (13/13) re-adjudicated them against the DYNAMICAL (Starobinsky-1980-class, decaying) KK-completed reading: 2A compared the plateau H to a bound that constrains H at horizon exit (a 19% decay clears it), and 2B binds the 4d readings, not the reading that includes the tower by construction.  The dynamical arc is gates 483-485 (ANOMALY_TOWER_INFLATION_GATES_v94.md); the R-C 'TARGET, not a prediction' residue recorded above was the correct instinct.
