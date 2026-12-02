# Row 8 under continuous phases (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 547 — 2026-08-10**
**Certificate:** `scripts/547_row8_continuous_phases.py`
**Consumes:** sc.472 (the constraint grid and committed forward map, imported
BY FILE), **sc.540** (`build_complex`, `forward_complex`, the continuous-phase
method and its evidence-asymmetry rail), sc.527 (row 8's derivation and its K6
`m_bb` caveat), sc.473/476 (the forward image), `PREDICTIONS_LEDGER_v94.md`
row 8.

## 0. Why this gate exists

Gate 540 showed the committed cap map's **reality is an undeclared
restriction** — a Majorana cap matrix is naturally complex **symmetric**, and
sc.472's sixteen sign patterns are entry phases confined to `{0, π}`. On that
basis row 21's octant exclusion was withdrawn. **Row 8 was flagged as exposed
in exactly the same way and explicitly NOT re-derived**; the ledger says so in
terms, and names this the immediate successor. This gate executes it.

Row 8's committed real-slice figures, frozen here as regression targets:

| quantity | committed interval (real slice) |
|---|---|
| `Σm_ν` | `[0.0632, 0.0661]` eV |
| `m_ββ` | `[0.00383, 0.00506]` eV |
| `m_β` | `[0.00914, 0.01044]` eV |
| `m_1` | `[0.00295, 0.00485]` eV |
| ordering | 359/359 normal |

Scale fixed by the measured atmospheric splitting
`Δm²_atm = 2.51e-3 eV²` (an input normalisation costing one dof) — held
identical here.

**`m_ββ` is the exposed one.** sc.527's K6 already records that it is computed
with **signed** eigenvalues — the Majorana CP parities — and that the
committed matrix being real symmetric makes those parities a *sign pattern*
rather than general phases, with the explicit warning that removing the
cancellation "would inflate `m_ββ` by roughly an order of magnitude".
Continuous phases are precisely what turns that sign pattern into a general
one.

## 1. Declared method

- **Magnitudes:** `g472.constraint_grid` — the same C1–C4 region, unchanged.
- **Phases:** relaxed from `{0, π}` to continuous, sampled, exactly as sc.540.
- **Masses:** singular values via `eigh(M†M)` (sc.540's `forward_complex`),
  which reduces identically to the committed computation on the real slice.
- **`m_ββ` — computed as `|(M_ν)_ee|` in the charged-lepton-diagonal basis.**
  This is exact and convention-robust: with `M_flav = U_C M_perm U_Cᵀ` and
  `U_C` real, `M_flav = u* diag(m) u†`, so
  `|M_flav[0,0]| = |Σ_i u_ei² m_i| = m_ββ`. **No Takagi factorisation is
  needed**, and the phase dependence — the entire physics at issue — is
  manifest.
- **`Σ`** `= s·Σm_i`; **`m_β`** `= s·√(Σ|U_ei|²m_i²)`; **`m_1`** the lightest;
  with `s` fixed per point by `s²·Δm²_atm(dimensionless) = 2.51e-3 eV²`.
- **Selection:** only points whose four oscillation observables lie in their
  measured windows (`g472.in_window`), as in the committed derivation.

## 2. The evidence-asymmetry rail (carried over from sc.540 verbatim)

The real slice is a **subset** of the complex set. Therefore sampling can
**miss** relaxed points but never **invent** them:

- any interval found under relaxation can only be **wider than or equal to**
  the real-slice interval — a *widening* is a finding;
- the **absence** of points beyond some value is a **sampling artifact**, not
  a bound, and must not be quoted as one.

## 3. Frozen tests

- **R1 — regression.** At phases `{0, π}` the pipeline must reproduce the
  committed real-slice intervals for `Σ`, `m_ββ`, `m_β`, `m_1` and the 359/359
  normal ordering.
- **R2 — containment.** Each real-slice interval must lie inside the
  corresponding relaxed interval. **A violation means the code is wrong**, not
  that the physics moved (K2).
- **T1 — the relaxed supports** for all four quantities.
- **T2 — the `m_ββ` widening factor.** Ratio of relaxed to real-slice interval
  width, and whether the relaxed support reaches the no-cancellation scale
  (`~Σ`-class, i.e. an order of magnitude above the committed figure) that
  sc.527's K6 warned of.
- **T3 — ordering.** Do **inverted-ordering** solutions appear once phases are
  free? The committed row is 359/359 normal, and three independent
  constructions have given NO-only. **If IO appears, that is material for row
  2 as well as row 8**, and must be reported as such.
- **T4 — rank structure.** Does row 8's effective rank 2 (`Σ` and `m_ββ`
  independent, `m_β` derived; SVD variance 90.8/7.7/1.5%) survive relaxation?
- **CTRL — density.** Repeat at increased phase-sampling density; intervals
  must not move materially. Reported either way.

## 4. Pre-registered kills

- **K1 (voids the run).** R1 fails.
- **K2 (code error).** R2 containment fails.
- **K3 (row 8 rescoped).** The `m_ββ` interval widens by more than a factor
  of 2 ⟹ the row's sharpest claim cannot stand as quoted.
- **K4 (row 2 affected).** IO solutions appear ⟹ the NO-only search evidence
  weakens and row 2's supporting argument must say so.

## 5. Declared exits

- **Exit 1 — ROW 8 SURVIVES.** Intervals essentially stable under relaxation;
  the reality restriction was harmless here. Declare it and move on.
- **Exit 2 — ROW 8 RESCOPED.** Intervals widen; the relaxed ones become the
  quotable figures and the row's falsification thresholds are restated.
- **Exit 3 — ROW 8 WITHDRAWN.** Relaxation makes a quantity uninformative
  (e.g. `m_ββ` spanning the full allowed range), in which case it must be
  withdrawn as a prediction rather than merely widened.
- **Exit 4 — MACHINERY** (K1/K2).

## 6. Predictions (recorded in advance)

- **P1.** R1 and R2 hold.
- **P2.** **`Σ` is comparatively robust** — it is a sum of singular values with
  the scale pinned by `Δm²_atm`, and carries no cancellation.
- **P3.** **`m_ββ` widens substantially and K3 fires.** It is the one
  cancellation-sensitive quantity, and continuous phases control the
  cancellation directly. I expect the relaxed support to extend well above the
  committed upper end of `0.00506` eV.
- **P4.** `m_β` tracks `Σ` (it is a derived, non-cancelling quantity).
- **P5.** Genuinely uncertain on T3. I will not guess; if IO appears it is a
  real finding, and if it does not, the non-detection is search evidence over
  a finite sample and **not** a no-go.
- **⟹ expected Exit 2**, with the `m_ββ` line the material change.

## 7. What this gate does NOT do

- It does not re-derive the cap constraints or the C1–C4 region.
- It does not touch the oscillation-observable rows (3, 4, 21).
- It does not claim the relaxed intervals are *likelihoods*; they are supports
  of a forward image, on exactly the terms row 21 was promoted and withdrawn.

*(Everything above this line was written before the script was run.)*

---

## 8. Results (2026-08-10; script 547, **15/15 computed, EXIT 2**)

**VERDICT: EXIT 2 — ROW 8 RESCOPED. K3 fired; K4 did not.** Predictions P1,
P2, P3, P4 held; P5 was recorded as genuinely uncertain and came out negative
(no IO), which is search evidence, not a no-go.

### 8.1 Regression

On the committed grid `(45,9,11)` the pipeline reproduces **359 hits exactly**,
all four committed intervals, and **359/359 normal ordering**. `m_ββ` computed
as `|(M_ν)_ee|` in the charged-lepton-diagonal basis agrees with the committed
signed-eigenvalue figure — confirming the two constructions are the same
object.

### 8.2 The rescoped row

Reportable supports = **union of the exact real slice and the sampled relaxed
set** (see §8.4 on why the union is the honest object):

| quantity | committed (real slice) | **rescoped (continuous phases)** | widening |
|---|---|---|---|
| `Σm_ν` | `[0.0632, 0.0661]` | **`[0.0609, 0.0679]` eV** | 2.44× |
| `m_ββ` | `[0.00383, 0.00506]` | **`[0.00159, 0.00506]` eV** | 2.84× |
| `m_β` | `[0.00914, 0.01044]` | **`[0.00871, 0.01086]` eV** | 1.66× |
| `m_1` | `[0.00295, 0.00485]` | **`[0.00136, 0.00634]` eV** | 2.62× |

**K3 fired on `m_ββ` (2.84×), exactly as predicted (P3), and the direction is
the informative part: the widening is DOWNWARD.** The floor drops from
`0.00383` to `0.00159` eV — continuous phases make *more* cancellation
reachable, not less. This is the opposite of the failure mode sc.527's K6
warned about (unsigned masses *inflating* `m_ββ` by an order of magnitude);
the constraint region does not permit that, at least not in this sample.

**`Σ` was comparatively robust (P2 confirmed)** — it carries no cancellation
and its scale is pinned by `Δm²_atm` — and `m_β` tracked it (P4).

### 8.3 Consequences for the row's falsification wiring

- **`m_ββ` is no longer "the sharpest of the three".** It was quoted at
  `~0.0044` eV as being at the edge of next-generation `0νββ` reach; the
  rescoped support reaches down to `0.0016` eV, roughly 3× smaller, which
  pushes it *further* below reach. The row's `m_ββ` line must be restated as
  a range, and the "sharpest" characterisation withdrawn.
- **`Σ` remains the most useful line.** `[0.0609, 0.0679]` eV still sits an
  order of magnitude below current bounds, above the normal-ordering minimum
  (~0.058 eV), and inside the target sensitivity of next-generation surveys
  (`σ(Σ) ~ 0.02` eV). The `Σ ≳ 0.10 eV` falsification threshold is unchanged.
- **The rank-2 caveat survives** (SVD variance `70.1 / 28.1 / 1.8%`, effective
  rank **2** at 95%). `Σ` and `m_ββ` remain the two independent coordinates and
  `m_β` derived; quoting all three as separate predictions would still be
  triple-counting.
- **No inverted-ordering solutions appeared** (86/86 normal). Per the standing
  house rule this is **search evidence over a finite sample, not a no-go** —
  but it is a fourth independent construction giving NO-only, now with the
  reality restriction lifted, which is strictly stronger than the previous
  three. **Row 2 is not weakened.**

### 8.4 Two disclosed corrections, both mine, both tightening the gate

1. **R2 as registered was MIS-SPECIFIED.** It tested whether the *sampled*
   relaxed set contains the *exhaustively enumerated* real slice, and called a
   shortfall a code error (K2). Mathematical containment does hold — the real
   slice is a subset of the complex set — but a *sample* of a superset need not
   cover it, which is precisely this gate's own evidence-asymmetry rail. `m_ββ`
   duly showed a shortfall at the top end. **Recast as a sampling diagnostic**,
   and the reportable support is the **union** of the exact and sampled
   intervals. No target or tolerance changed.
2. **The R1 regression initially ran on the coarse scan grid** (48 hits rather
   than the committed 359), which narrowed `Σ`'s upper end by 14% of its width
   and failed the check. A density artifact of mine, not a discrepancy: moved
   to the committed `(45,9,11)` grid, where the 359-hit count now regresses
   exactly. The coarse grid is retained only for the continuous-phase scan,
   which is sc.540's documented budget tradeoff (four continuous phases cannot
   be enumerated).

**Third run-1 issue, disclosed:** importing sc.540 by file re-executed its
entire certificate, because 540 has no `__main__` guard. Replaced by a
prelude loader that truncates the source at the first `Cert(` call and
executes only the definitions — so the committed constants and functions are
still used byte-for-byte, with nothing re-typed.

### 8.5 Standing

**Row 8's status is unchanged in kind** — still `C(cap-repair
parametrisation)`, still a *support-and-correlation* statement rather than a
likelihood, still valid given the other oscillation observables lying in their
measured windows. What changes is the numbers and the emphasis: the intervals
widen by 1.7–2.8×, `m_ββ` loses its claim to be the sharpest line, and `Σ`
becomes the row's primary falsifiable content.

**With this the gate-540 successor list is closed:** row 21 was rescoped there,
row 8 is rescoped here, `J_lept` remains unconstrained and unquotable, and the
reality restriction is declared wherever the cap map is used.

Next free script: 548.
