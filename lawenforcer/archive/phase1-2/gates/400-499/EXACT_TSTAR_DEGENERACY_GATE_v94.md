> # PARTLY STALE — an intermediate branch claim, RETIRED 2026-08-14
> **Withdrawn:** this gate's intermediate branch claim. Per the predictions
> ledger's condensation, gates 469--486 explored local and tower-based
> tensor-source routes under *changing counterterm assumptions*, and those
> intermediate claims are retired. **Stands:** the note itself, deliberately
> retained as the detailed historical adjudication. **Current result:** row 22
> of `PREDICTIONS_LEDGER_v94.md` — a scoped negative census that assigns no
> physical tensor-to-scalar ratio.

# Exact S^3/T* degeneracy count and anomaly-scale resolution (v94, script 471)

**Registered 2026-08-04, before any evaluation.**  Sections 0-4 were written
and saved before the code was run.  Section 5 records the result.

## 0. Why this gate exists

Gate 469 closed both named inflation-revival routes, but its one non-trivial
reading (R-C, the KK-completed anomaly-induced de Sitter scale) rested on a
**declared modelling choice**: `N_eff(H) = N_0 (H/M_3)^3 / 3` with
`N_0 = 128` taken as the committed real Majorana-Weyl fibre dimension.  It
landed at `H_0 = 5.11e13 GeV`, i.e. `1.087x` the observational ceiling, and
gate 469 recorded honestly that

> `N_0 = 194` against the committed `128` would flip the verdict -- an O(1)
> change -- so R-C cannot by itself decide exclusion.

Because the self-consistent solution scales as a **fifth root**, that single
O(1) number is the entire remaining question.  This gate computes it
exactly.

## 1. The exact geometric input (no modelling)

For `S^3 = SU(2)` of radius `R`, scalar harmonics at level `n` form
`V_n (x) V_n^*` with degeneracy `(n+1)^2` and eigenvalue `n(n+2)/R^2`.
Quotienting by a freely acting `Gamma < SU(2)` on one factor leaves

```
d_n(Gamma) = (n+1) * m_n ,
m_n = (1/|Gamma|) sum_{gamma in Gamma} chi_n(gamma) ,
chi_n(theta) = sin((n+1) theta) / sin(theta)
```

For `Gamma = T^* = 2T` (binary tetrahedral, order 24) the exact conjugacy
data are: `1` element at `theta = 0`; `1` at `theta = pi` (the central
`-1`); `6` at `theta = pi/2` (the `Q_8` imaginary units); `8` at
`theta = pi/3` (trace `+1`, order 6); `8` at `theta = 2pi/3` (trace `-1`,
order 3).  Total `1+1+6+8+8 = 24`.

**ANCHORS (declared before evaluation).**  The computation must reproduce
three numbers already committed by gates 439/440, or the gate fails:

- the scalar tower on `S^3/T^*` **starts at `n = 6`** (all of
  `n = 1..5` must give `m_n = 0`, and `m_0 = 1`);
- its first degeneracy is **`d_6 = 7`**;
- its first eigenvalue is **`lambda_6 = 48/R^2`**.

These are independent committed values; reproducing all three from bare
character theory is the gate's correctness certificate.

## 2. The counting law

Summing exactly to level `N` gives the counting function `#{states with
lambda <= E^2}`.  Weyl's law for a 3-manifold predicts, per bosonic degree
of freedom,

```
N(E) ~ Vol(S^3/T^*) E^3 / (6 pi^2) = (2 pi^2 R^3 / 24) E^3 / (6 pi^2)
     = (E/M_3)^3 / 72 ,          M_3 = 1/R
```

**CTRL-A (declared):** the exact character sum must converge to this
coefficient `1/72`.  Tested at several cutoffs; convergence to better than
1% by `n ~ 10^3` is required.  (The physical sum runs to `n ~ H_0/M_3 ~
10^4`, so the asymptotic regime is the only one that matters
quantitatively; the exact low-lying structure is verified by the anchors.)

## 3. Spin-weighted counting (the correction gate 469 did not make)

The anomaly coefficient weights field types unequally:

```
N = N_s + 11 N_f + 62 N_v
```

Gate 469's `N_0 = 128` was a raw component count used as if it were this
weighted sum.  The exact statement is

```
N_eff(H) = C * (H/M_3)^3 ,      C = (sum_types w_type * n_dof_type) / 72
```

with `w = (1, 11, 62)` for (real conformal scalar, Dirac fermion, gauge
vector).  Gate 469 used `C = N_0/3 = 42.67`.

**DECLARED CONTENT ASSIGNMENT.**  The committed 4D content per tower level
is taken as the Pati-Salam field content of the framework: `N_v = 21`
(`su(4) + su(2)_L + su(2)_R`), `N_f = 24` Dirac (3 generations x 16 Weyl,
including `nu_R`), `N_s = 28` (24 coset + 4 Higgs) -- the same assignment
as gate 469's reading R-B, so no new choice is introduced.  This is an
ASSIGNMENT, not a derivation, and is labelled as such throughout.

## 4. What is decided, and the exits (declared before evaluation)

Self-consistency gives `H_0^5 = 180 pi M_P^2 M_3^3 / C`, so
`H_0 ~ C^{-1/5}`.  The gate therefore computes and reports **the threshold
value `C_flip` at which `H_0` crosses the observational ceiling**, and
states where the committed content sits relative to it.  That is the honest
deliverable: not a single number, but the exact position of the committed
content with respect to the decision boundary.

- **EXIT A -- ANOMALY ROUTE SURVIVES THE DATA.**  The exact weighted `C`
  gives `H_0` **below** the observational ceiling.  Reading: gate 469's
  exclusion was an artifact of its crude `N_0`, the route is not excluded by
  `r`, and the named follow-ons (stability via the fixed `b''`, then the
  perturbation spectrum) become worth doing.  The 4D-domain violation of
  gate 469's EXIT 2B still stands and must still be quoted.
- **EXIT B -- EXCLUSION CONFIRMED AND SHARPENED.**  The exact `C` gives
  `H_0` **above** the ceiling.  Reading: gate 469's verdict survives its own
  weakest step; the inflation sector closes negative in every reading
  including the exact-geometry one.
- **EXIT C -- INPUT-BLOCKED.**  The committed record does not fix the
  content assignment well enough to place `C` on either side of `C_flip`.
  Reading: name exactly what is missing; no verdict.
- **EXIT D -- ANCHOR FAILURE.**  Any of the three committed anchors of
  section 1 is not reproduced.  Reading: the machinery is wrong and nothing
  else in the gate is reportable.

**Guard.** Whatever fires, the gate does NOT promote a CMB observable to a
prediction row: gate 469's EXIT 2B (every reading sits above the
framework's own 4D validity ceiling `M_3`) is untouched by this
computation, and a mechanism evaluated outside its domain cannot supply a
prediction row.  This gate decides a *number*, not the mechanism's
legitimacy.

## 5. Result

*(written after execution; see below)*


---

**POSTSCRIPT (2026-08-05, gate 483):** EXIT B above ('exclusion confirmed and sharpened') holds for the STATIC de Sitter.  For the DYNAMICAL reading the same exact count supplies the plateau H_peak = 5.828e13 that gates 484/485 build on -- the 1.24x 'exclusion' becomes the statement that the plateau sits 24% above the exit ceiling, which a decaying profile clears.  See ANOMALY_TOWER_INFLATION_GATES_v94.md.
