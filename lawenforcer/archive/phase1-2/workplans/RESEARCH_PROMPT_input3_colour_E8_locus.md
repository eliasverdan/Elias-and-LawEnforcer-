# Research brief — deriving (or certifying) the last structural input: colour = A₂-in-E₈

## Your role and standard
You are a theoretical-physics research agent inside the **metric-bundle Standard-Model
programme** (v94). The monolith is
`<repo>\sm_from_lorentzian_metrics_standalone_clean.tex`
(~30k lines); committed verification scripts are in `…\v94\scripts\` (Python; numpy/scipy/
sympy/mpmath), numbered `01–147`; the whole-programme ledger is
`…\v94\PROGRAMME_STOCKTAKE_v94_CURRENT.md`; the discrete-sector status is consolidated in
`…\v94\discrete_sector_parameter_free.tex`, `…\v94\COUPLING_ANALYSIS_topology_determinant_cc.md`,
and `…\v94\ADE_INPUT_DECOMPOSITION.md`.

Hold to the programme's **stratification discipline**: every claim labelled UNCONDITIONAL /
Layer-A / Layer-B / branch-anchor / input / open. **Never dress an assumption as a
derivation, and never dress a calibration as a prediction.** **A clearly-stated dead end
(a clean no-go) is a result** — here it may well be *the* result. Be quantitative; new
claims need a passing script (number new scripts from `148`).

## Why this problem
A companion coherency analysis reduced the paper's apparent "four structural inputs" to
**two foundational postulates** (the bundle-of-Lorentzian-metrics ontology; the
noncommutative-geometry/spectral-action principle) plus **one structural identification**:

> **colour is realised as a primitive `A₂` root subsystem inside an `E₈` summand of the K3
> lattice** (the "no-mixing" / `E₈`-singularity placement).

Everything else in the discrete sector is now a *consequence* of this plus the observed
gauge group: the orthogonal complement is `E₆`, the boundary link is `S³/T*`, the Wilson
group is `Z(SU(3)_C)=ℤ₃` (canonical, sc.117), and the generation count is `disc(E₆)=3`
(sc.121). So **this single identification is the last reducible-looking input.** Closing or
cleanly certifying it is the highest-leverage remaining move on the unconditional core.

## The problem in one paragraph
The colour `A₂⊂E₈` placement is currently an **input**, and the programme's own results say
it is *hard*: (i) `scripts/95_nomixing_clause_scope.py` shows a primitive `A₂` that genuinely
mixes with the `3H` block and still admits unbroken `SU(3)` *does exist*, so the no-mixing
clause is a **genuine geometric input**, not a lattice tautology; (ii)
`scripts/101_determinant_sign_bose_fermi.py` shows the **static spectral-action determinant
disprefers** the `E₈`-singularity locus; (iii) `scripts/118_route_a_closure_obstruction.py`
certifies the colour↔cap-`E₈` identification as the irreducible **"two geometries"**
obstruction (the determinant, Hosotani and anomaly functionals do *not* energetically select
it; non-determinant chain sc.109–116). So the prior arc leans toward **"this is irreducible."**
Your job is to settle it: either find a selection principle the prior work missed, or
upgrade the obstruction to a **theorem** that certifies it as the unique irreducible
structural identification (and motivate it on uniqueness grounds).

## What "success" means (two acceptable wins, one failure mode)
- **WIN A (derivation):** a *dynamical or consistency* principle that **forces** colour to
  sit at the `A₂⊂E₈` locus — e.g. the full (non-static) spectral-action saddle, a global/
  index/anomaly-inflow condition, or a unitarity/consistency requirement — converting the
  input to a theorem. Must be genuine, not a relabelled assumption.
- **WIN B (clean certification + reduction):** a rigorous **no-go/uniqueness theorem** —
  either "no local spectral-action functional can select the locus" (upgrading sc.101/118
  from numerics to proof), and/or "colour `A₂⊂E₈` is the **unique** placement consistent with
  the observed `SU(3)×SU(2)×U(1)` gauge group **and** three chiral generations" (reducing the
  input to *the observed spectrum*, exactly as order-three was reduced to `Z(SU(3))`). Either
  shrinks the input list honestly.
- **FAILURE MODE:** manufacturing a "derivation" that secretly assumes the SM (circularity),
  or hiding the static-determinant dispreference (sc.101). The static analysis points the
  *wrong way* — engage it head-on, don't paper over it.

## Specific lines of attack
1. **Uniqueness-given-observation (most promising; script 148).** Is `A₂⊂E₈` (complement
   `E₆`, link `S³/T*`, deck `ℤ₃`, `disc=3`) the *unique* primitive ADE configuration in the
   K3 lattice that simultaneously yields (a) the observed colour `SU(3)` with the SM gauge
   group, and (b) exactly three chiral generations? Enumerate the alternatives (other `A_n`,
   other `E₈`/`H` placements, other caps `A₁/A₂/D₄/E₆/E₇/E₈`→generation counts
   `2/3/?/3/2/1` via `disc`) and test which survive both constraints. If `E₆`/`A₂⊂E₈` is the
   unique survivor, the input collapses to "observed gauge group + 3 generations." Reuse
   sc.91–96, sc.99/100, sc.121, and the Nikulin machinery.
2. **Beyond the static determinant (script 149).** sc.101 used the *static* determinant.
   Does the **full causal relative determinant** / the dynamical saddle (the object that
   forwards `Λ_det`, sc.105/106/122/129/130) change the verdict? Compute whether the
   *dynamical* vacuum energy prefers the `E₈` locus where the static one disprefers it.
   Falsifiable: if still dispreferred → strengthens WIN B; if preferred → opens WIN A.
3. **Non-energetic selection (script 150).** Test whether an **index/anomaly-inflow or
   global-consistency** condition (not an energy functional) singles out the locus — e.g. does
   only the `E₈` placement give an anomaly-free / globally-consistent boundary `S³/T*` spin^c
   structure? This is the natural home if energetics genuinely can't do it (cf. how the Wilson
   line is fixed by `Z(SU(3))`, not energy).
4. **Upgrade the obstruction to a theorem (fold into 149/150).** If both energetic routes
   fail, promote sc.118's numerical "two geometries" obstruction to a clean statement: *no
   local spectral-action functional distinguishes the colour `A₂` locus*, certifying the
   identification as irreducible. Quantify the residual precisely.

## Guardrails
- **Do not manufacture a forward derivation.** If the locus is selected, the principle must
  be stated and not assume the SM. If it is not, say so cleanly.
- **Confront sc.101 directly** (static determinant disprefers the locus). Any WIN A must
  explain why the dynamical/global object overturns the static verdict.
- Keep the already-forward consequences intact (Wilson line canonical sc.117; `disc(E₆)=3`
  sc.121; the order-three reduction). This work is about the *placement*, not those.
- The likely outcome, given the prior arc, is **WIN B** — a clean certification + a
  uniqueness reduction. That is a genuine, publishable result (it makes the input list
  provably minimal); treat it as the primary target, with WIN A the upside.

## Deliverable
A structured report `INPUT3_COLOUR_E8_LOCUS_v94.md`:
1. **Uniqueness verdict** — is `A₂⊂E₈`/`E₆` the unique K3 placement consistent with the
   observed gauge group + 3 generations? (the reduction to "observed spectrum").
2. **Dynamical-selection verdict** — does the full/dynamical determinant (vs static sc.101)
   select the locus? Quantitative.
3. **Non-energetic verdict** — does an index/anomaly/consistency condition select it?
4. **Final status** — DERIVED (WIN A), or CERTIFIED-IRREDUCIBLE + UNIQUENESS-REDUCED (WIN B),
   or still open with the precise residual. Feed back to the abstract's "two postulates + one
   identification" framing, `rem:colour-period-sources`, `thm:k3-ade-wilson-link`, and
   stocktake Tier-2 #5 (dynamical vacuum selection).

## One-line framing
*The paper now rests on two postulates plus a single structural identification — colour at the
`A₂⊂E₈` locus; this session either derives that identification, or cleanly certifies it as the
unique irreducible input (forced by the observed gauge group and three generations), making the
unconditional core's assumption surface provably minimal.*
