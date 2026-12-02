# The solar-flavour identification at the root: no relabeling escape, both repair branches sharpened, JUNO decision table (v94)

**Gate 422 - 2026-08-03**
**Certificate:** `scripts/422_solar_identification.py` (9/9; numpy only)
**Addresses:** item 3 of PHENO_CLOSURE_WORKPLAN.md - attack
`rem:solar-flavour-status` at the root (gate 401's tension, gate 402's
branch (iii) propagation).

## Verdict

**Option (c): the solar-flavour structure is IRREDUCIBLE within the
committed reading - now certified at the ROOT, one level below gate
401.**  The inverted-ordering prediction stays conditional on
`rem:solar-flavour-status`.  No monolith edit is required (the remark's
open status and branch list stand); this gate closes the relabeling
escape and one of the remark's two resolution branches.

## 1. The root structure (S1)

In the Z3-eigenstate (q-)basis the committed seesaw is INVARIANT:
iso = q0 (X = a^2/M_ee), pair = (q1, q2) (P = bc/M_taumu).  ALL flavour
content enters through the generation assignment Perm: {q} -> {e,mu,tau}
- the ordering of the charged overlap coefficients (|a_l|, |b_l|,
|c_l|), which `rem:generation-assignment` itself leaves open ("the full
matrix computation remains open").

## 2. The labeling clash traced to its root (S2)

Two committed sites pick OPPOSITE orderings of the same three
coefficients:

- the charged-hierarchy table (q = 0 heaviest, tau family):
  |a_l| = max;
- the sc.139 PMNS forward paragraph (atmospheric assignments, q_e = 0):
  |a_l| = min.

This is gate 401's labeling clash one level down: both sites rest on
one underived ordering bit, and they contradict each other.

## 3. The root scan: no relabeling escape (S3)

All SIX assignments, standard mass-ordering convention, committed
correction budget (|delta| <= 0.3 P, all channels, 4000 draws each,
24,000 total), joint criterion (solar e-content >= 0.9 AND Dm^2 ratio
in [0.01, 0.1] AND sin^2 th23 in [0.30, 0.70] AND sin^2 th13 < 0.05):

| Perm (q_e, q_mu, q_tau) | tree s23 | tree s13 | solar-e | viable |
|---|---|---|---|---|
| (0,1,2), (0,2,1) [sc.139-class] | 1.000 | 0.956 | 0.044 | 0 |
| (1,0,2), (2,0,1) | 1.000 | 0.044 | 0.956 | 0 |
| (1,2,0), (2,1,0) [charged-table-class] | 0.000 | 0.000 | 1.000 | 0 |

**ZERO jointly viable points in every assignment.**  Correcting the S2
clash to EITHER consistent choice (or any other) fails
phenomenologically: the committed texture frustrates (theta23-maximal)
against (e-rich solar doublet) for every labeling.

## 4. Repair branch (i) - the M_R hierarchy - is now DEAD (S4)

Flavour viability forces the q0 state INTO the solar doublet (X ~ P,
within a few 1e-3 relative), making the triple quasi-degenerate; the
atmospheric splitting must then come from the pair lifting
(delta <= 0.05, the committed correction class), which forces

    Sigma m_nu >= 3 sqrt(Dm2_atm / (2 delta)) = 0.48 eV.

The joint-viable scan minimum is 0.484 eV, versus the monolith's own
bound Sigma < 0.12 eV (quoted at `rem:generation-assignment`) and the
0.26 eV conservative variant.  **The "compensating Majorana hierarchy"
escape is cosmology-excluded within the committed correction class,
independently of its flat-profile prohibition.**  Gate-401's branch (i)
should be read as CLOSED.

## 5. Repair branch (ii) - the O(1) solar block - sharpened (S5)

- **Charged-side version: structurally excluded** by the
  theta13/theta23/e-content pincer.  Over the full charged 12-angle
  quadrant, the maximal solar e-content compatible with
  sin^2 th13 < 0.05 and the atmospheric window is 0.000 (observed
  0.978): rotating e-flavour into the doublet drags |U_e3|^2 and
  sin^2 th23 -> 1 with it.  One charged angle cannot serve both the
  committed reactor relation and the flavour repair.
- **Nu-side IN-BLOCK version: excluded by the monolith's own Sigma
  standard, marginally.**  Over the general family preserving the
  committed pseudo-Dirac 23-block (X free, (q0, pair) bridges to
  1.5 P, lifting <= 0.05 P; 20,000 draws), every jointly-viable point
  (140 found) has Sigma m_nu >= 0.138 eV > 0.12 eV.  The exclusion
  margin is 15%; under a relaxed 0.26 eV reading a
  quasi-degenerate-leaning corner survives (Sigma in [0.14, 0.26]),
  itself testable (cosmology/KATRIN class).  Mechanism: the IO m_ee
  floor (0.019 eV - the monolith's own eq:nu-mbb-range lower edge)
  forces the ee-entry to O(m0) while the committed 23-block pins
  |m(nu3)| near P.
- Consequently "deriving an O(1) solar block" means REPLACING the
  committed pseudo-Dirac block (the data matrix requires O(1)
  23-diagonals, which the block forbids at tree via the Z3 selection),
  not correcting it.  That is the sharpest form of the remark's
  branch (ii), and it remains the ONLY live resolution route.

## 6. The JUNO decision table (S7)

**BRANCH A - the committed tree reading (current monolith state; IO
conditional on rem:solar-flavour-status):**

- **JUNO -> INVERTED ordering:**
  - CONFIRMS: the committed spectrum SHAPE (pseudo-Dirac pair
    parametrically heavy, eq:nu-pair-iso-ratio); the falsification
    pincer's positive arm.
  - DOES NOT CONFIRM: the flavour identification - the solar doublet's
    e-content remains wrong at tree (0.044 vs 0.978).  The open item
    SHARPENS to: the committed pseudo-Dirac block itself must be
    replaced by an as-yet-underived structure (S5); no in-block repair
    exists (S3/S4/S5).
- **JUNO -> NORMAL ordering (>= 3 sigma):**
  - KILLS OUTRIGHT: the inverted-branch package -
    prop:tstar-neutrino-hierarchy's IO spectrum
    (eq:nu-io-minimal-spectrum: Sigma = 0.1004 eV, m_beta = 0.0495 eV,
    m_bb in [0.019, 0.049] eV); the pair-as-solar-doublet
    identification; the joint (flat-profile AND
    instanton-Dirac-scaling) reading.
  - SURVIVES: prop:MR-texture (the rigid 2+1 texture itself); the
    labeling-internal texture wins (theta23 maximal,
    sin th13 = sin th_ell/sqrt2 - charged-sector origin); the
    M_R ~ M_KK scale mechanism; all charged/quark-sector predictions
    (m_s/m_d = 21.7, theta-bar, the m_H chain).

**BRANCH B - the M_R-hierarchy repair (gate-401 branch (i)):**
excluded JUNO-INDEPENDENTLY by S4 (Sigma >= 0.48 eV in the correction
class vs 0.12 eV).  Recorded only as the reason it is dead.

## 7. Status propagation

No monolith edit required: `rem:solar-flavour-status` already carries
the open status and both branches; this gate's additions (no-relabeling
-escape; branch (i) closed; branch (ii) = block replacement) live here
and in PREDICTIONS_LEDGER_v94.md.  The five consumer sites' condition
brackets (gate 402) remain exactly right.

---

## Postscript (2026-08-04, gate 445: branch (ii) ADJUDICATED -- the item is irreducible at all three levels)

`SOLAR_BLOCK_REPLACEMENT_GATE_v94.md` (script 445, 19/19) executed the S5 "only live route".  CHARGE SELECTION THEOREM: the committed texture entries are exactly the deck-invariant ones; every repair entry is deck-charged (pair diagonals Z3 {2,1}, bridges {1,2}).  The required magnitude is now a number: d_min = 0.5 P with FOUR simultaneous O(1) deck-charged entries (minimal point at the sc.139 assignment -- no relabeling involved); this gate's 0.3 P budget null is reproduced engine-level.  The committed deck-charged spurion ceiling (e^{-S_eff} = 5.1e-3, charged-sector-anchored; epsilon = 1/67) falls 34x short.  VERDICT: branch (ii) is NOT an in-framework derivation route; rem:solar-flavour-status is irreducible at all three levels (labeling / corrections / replacement) and is carried as DATA-BLOCKED, awaiting JUNO.  The SS6 decision table is unchanged and remains the governing falsification wiring.

---

## Postscript (2026-08-04, gates 447–459: cap source and full-observable propagation)

The forced non-flat cap flux supplies the new O(1)-capable deck-charged source,
and the localization-respecting quadratures derive its aggregate magnitude as
`0.51+-0.03`.  Gate 458 nevertheless proves that the three non-negative
arm-pair magnitudes do not identify the signed/complex four-entry Majorana
block (nor the scalar `m12^2` row).  Gate 459 then restores the standard solar
angle omitted from gate 445's broad electron-content proxy.  The old minimal
point is NO-like with `sin^2 theta12 = 0.000301`, and every measured cap
fingerprint has zero full-observable hits over the registered sign, assignment
and normalization exhaustion.  Unrestricted patterns in the same magnitude
class do admit rare full NO-like witnesses.

Accordingly, section 6 is retained only as the decision table for the
**tree-IO benchmark**.  It is not a prediction of the unresolved cap-repaired
branch: normal ordering kills the tree package but is compatible with the
registered cap-class witnesses; inverted ordering confirms only the old
spectrum shape, not its flavour realization.  Overall ordering is OPEN pending
entry-level cap matching.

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
