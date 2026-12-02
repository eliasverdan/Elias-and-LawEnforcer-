# Quadratic-sector workplan (v94)

**Started:** 2026-08-03 (same-day continuation of the pheno-closure session,
gates 419-422; PHENO_CLOSURE_WORKPLAN.md).
**Goal:** execute the QUADRATIC-SECTOR GATE and its five consumers:
(0) the universal quadratic-degeneracy theorem + the derived heavy-mass
pattern; (1) the m_H band recompute; (2) the n-fork via the two-sector
Higgs synthesis; (3) the activation sign via the gravity-locked F2;
(4) G6-P threshold un-parking (one predicted gauge-coupling relation);
(5) the one-knob merge (sigma + EW-v as one STr M^2 subtraction).
A rigorous negative on any item is a successful outcome.

**Ground rules.**  Measured values (m_H, alpha_s, sin^2 theta_W, M_Pl,
v_EW) enter only as comparison targets or labelled anchors, never in
selection or derivation steps.  All new machinery is regression-locked to
committed certificates before producing new numbers.  Scripts 419-422
execute on import (module-level sys.exit): needed functions are COPIED
into new certificates, never imported.  Statuses stay PENDING until the
scripts pass.  The kappa_Delta emergence arc (sc.413-418) is CLOSED and
is not reopened by anything here.

**Known starting point (certified 2026-08-03; audited this session):**

- sc.419 (21/21): canonical lock (g^2/2, 4g^2); matching-norm theorem
  n^2 = 0.5486; lambda_ell(Lambda) band {0.0884, 0.2937}; ell-chi portal
  collapsed to 5.5e-6; derived Z6 <= 0.01.
- sc.420 (16/16): m_H verdict (c) fork-blocked; derived boundary band
  brackets -0.030; declared-mass matching band +-0.052 (M_A in
  [1/2, 2] M_KK); 124-mode heavy Hessian, sum c^2 = 11.92; sign theorem.
- sc.421 (12/12): convention map exact; 0.2203 decomposition; both
  vector patterns derived; unification forks conformal 14.2% /
  perturbative 5.3-5.9%.
- sc.410 (23/23): V = -(F2 L^2/4pi^2) tr(Phi_F^2) + (F0/8pi^2)
  tr(Phi_F^4); activation fork mu <-> -(F2/F0) Lambda^2;
  F0 = pi^2/(2g^2).
- Committed gravity lock (monolith): prop:spectral-coefficients (a2 has
  ONE prefactor C for EH + YM + coset kinetics;
  g_PS^2 = 1/(2 M_Pl^2) in geometric units); rem:Newton-from-spectral
  (M_Pl^2/2 = C, 1/(4g^2) = C K_norm); the dynamical paper's appendix
  commits the 4d product expansion (16pi^2)^{-1}[L^4 F4 tr1
  - L^2 F2 tr E + F0 tr(E^2/2 + Omega^2/12)] with F2 = 2 int u f(u) du
  and F2 > 0 among its axioms.
- CC-decoupling scope (COUPLING_ANALYSIS_topology_determinant_cc.md):
  the no-gos target the ABSOLUTE vacuum trace (Lambda^10-divergent,
  a0-class); they do not decouple the a2-level EH/YM lock.
- Gate 342: w-scale heavy structure m_rad^2 = 4 lambda_D w^2,
  m_D3^2 = kappa_D w^2; exact vectors m_X^2 = g4^2 w^2/2,
  m_WR^2 = gR^2 w^2/2, m_ZR^2 = (gR^2 + 3g4^2/2) w^2/2.
- Gate 344: MS-bar background-field matching
  delta D_L = [1 - 21 ln(MX/mu) + ln(MD3/mu) - ln(MH2/mu)]/(12 pi),
  delta D_R = [-3 + 21 ln(MX/mu) + 42 ln(MWR/mu) + ln(MD3/mu)
  - ln(MH2/mu)]/(12 pi); note the scalar logs enter D_L and D_R
  IDENTICALLY, so D_R - D_L is free of both kappa_Delta and M_H2.
- Higgs identity (sc.131-137 + monolith rem:higgs-two-fields):
  metric-Higgs (SO(10) vector 10, order parameter) vs nu-Higgs (spinor
  16, propagating); no equivariant map; composite channels excluded;
  the 16.16.10 coupling is the (tree-protected) Dirac-mass source.
  sc.248: C_tr = 31/36 renormalizes the |H|^4 of the PROPAGATING field
  (weight-4 universality, field-agnostic); SC260: the Morse
  Delta-lambda_tr is a conditional matching hypothesis.
- Item-5 source note: FLAVOUR_HIERARCHY_DERIVABILITY_v94.md section 3
  (2026-06-29): EW-v's hard half "welded to the obstructed (7,7)
  absolute trace / STr M^2 / CC frontier".  Since then: G5 doubly
  certified NO; CC sigma = irreducible boundary datum ({I3, Lambda,
  sigma} weld); EW hierarchy = one of gate-342's three declared inputs
  (sc.409-418).

**The unproven observation item 0 must prove or refute:** the tr(D^2)
quadratic form on the (Phi + H15) field space appears exactly
proportional to the kinetic Gram (both are Re tr(C_a^dag C_b) forms on
the same real-linear basis), giving M^2(Lambda) = -c (F2/F0) Lambda^2 x
identity in the canonical frame.  If wrong, say so.

## Dependency chain

```
sc.419/420 trace + Hessian machinery (COPIED, regression-locked)
        |
ITEM 0 (sc.423): the quadratic-degeneracy theorem (quadratic form =
        |  const x kinetic Gram, exactly, full Phi + H15 space; why the
        |  Delta/composite sector differs); the derived M_KK-scale
        |  heavy-mass pattern with NO declared pattern:
        |  (i) degenerate boundary; (ii) RG mass-running per gauge rep;
        |  (iii) w-scale Delta-portal splittings from DERIVED portal
        |  couplings x w^2; (iv) exactly ONE overall subtraction (the
        |  EW-hierarchy input, unchanged)
        |  exit: exactly one of (a) theorem + pattern fully derived /
        |  (b) theorem holds, pattern partial (name each underived
        |  splitting) / (c) theorem FAILS (exhibit counterexample)
        v
ITEM 1 (sc.424): recompute the sc.420 finite matching band with the
        |  derived pattern replacing the declared M_A in [1/2,2] M_KK;
        |  regenerate the verdict table; does verdict (c) sharpen?
        |  update PREDICTIONS_LEDGER_v94.md row 1
        |
ITEM 4 (sc.426): feed the derived heavy spectrum into the gate-339/344
        |  matching; impose the derived unification g4 = gL = gR at
        |  Lambda; run down per scheme fork; output ONE predicted
        |  relation among low-energy gauge couplings with the scheme
        |  band; compare vs measured (sigma-equivalents)
        |  exit: (a) relation predicted + ledger row with falsification
        |  condition / (b) blocked (name the single missing piece)
        |
ITEM 5 (sc.427): re-verify the 2026-06-29 "EW-v + CC + G5 = ONE STr M^2
        |  knob" note against the post-ghost-fix record; if it survives,
        |  exhibit the knob via the item-0 explicit quadratic sector
        |  exit: (a) merged with a precise definition / (b) not
        |  mergeable (cite the obstruction)
        |
ITEM 3 (sc.425, alongside): does the committed a2 normalization tie
        |  1/(16 pi G) to f2 Lambda^2 x (a derived module count)?
        |  conventions mapped through the sc.421 dictionary; check the
        |  CC-decoupling no-gos do not extend to G_N; if locked, anchor
        |  f2 Lambda^2 against M_Pl (comparison target), compute the
        |  implied -(F2/F0) Lambda^2, test Scheme A vs the committed
        |  M_R ~ M_KK weld
        |  exit: (a) Scheme A excluded => activation input resolves to
        |  Scheme B (ledger reduction; propagate) / (b) lock
        |  unavailable/decoupled (fork stands) / (c) locked but Scheme A
        |  survives (state implied scales)
        v
ITEM 2 (sc.428, last -- consumes everything): audit sc.131-137 +
           sc.248 Morse chain (what does the Morse trace normalize; is
           the metric-Higgs Yukawa fundamental or induced; does
           weight-4 universality constrain a metric-spectral mixture);
           formalize: physical light Higgs = mixture of metric-Higgs
           (lambda_M = 0.0176) and spectral doublet (lambda_S =
           0.2937), overlap n on the spectral component, y_t^SM =
           n y_t^lock; derive lambda_phys(Lambda) = n^4 lambda_S +
           (1-n^2)^2 lambda_M + 2 n^2(1-n^2) kappa_x (+ odd-term
           status); recompute the sharp kappa_x target against
           sc.420's lambda* exactly; attempt to compute or bound
           kappa_x AND the mixing mass from committed structure
           exit: (a) kappa_x computed => m_H closure DECIDED /
           (b) mixture structurally inconsistent (name the clash) /
           (c) kappa_x not computable -- name the ONE missing object
```

## Status ledger

| Item | Deliverable | Status | Certificate |
|---|---|---|---|
| 0. degeneracy theorem + derived pattern | theorem + spectrum {M_A} + residual band | DONE 23/23 -- exit (b) | scripts/423_quadratic_degeneracy_pattern.py |
| 1. m_H band recompute | regenerated verdict table + ledger row 1 | DONE 9/9 -- verdict (c) stands, band localized by theorem | scripts/424_mh_derived_pattern_band.py |
| 3. activation sign via F2 | lock audit + Scheme-A scale test | DONE 14/14 -- exit (a): Scheme A excluded, activation resolves to Scheme B | scripts/425_activation_f2_gravity_lock.py |
| 4. G6-P coupling relation | one predicted relation + sigma comparison | DONE 9/9 -- exit (a): relation predicted AND excluded at ~460 sigma-equiv (quantified negative) | scripts/426_g6p_coupling_relation.py |
| 5. one-knob merge | note re-verification + merge test | DONE 9/9 -- exit (b): not mergeable (moment independence; Str-tower theorem) | scripts/427_one_knob_merge_audit.py |
| 2. two-sector synthesis | mixture theorem + kappa_x verdict | DONE 15/15 -- exit (c): kappa_x* = 0.0977, one named missing object | scripts/428_two_sector_higgs_synthesis.py |
| Gate docs | QUADRATIC_DEGENERACY_GATE_v94.md (items 0+1), ACTIVATION_F2_GATE_v94.md (item 3), G6P_COUPLING_RELATION_GATE_v94.md (item 4), ONE_KNOB_MERGE_GATE_v94.md (item 5), TWO_SECTOR_HIGGS_GATE_v94.md (item 2) | DONE | this session (2026-08-03) |
| Predictions ledger | row 1 updated, row 11 added (G6-P), cross-cutting notes | DONE | PREDICTIONS_LEDGER_v94.md |
| LaTeX note (required only if item 2 lands (a) or item 3 lands (a)) | tectonic-clean standalone note | DONE (item 3 landed (a)) | spectral_algebra_paper/y14_activation_f2_note.tex |
| Ledger claims | SCRIPT_NUMBER_LEDGER.md rows 423-428 | DONE (claimed before file creation; results filled after passes) | 2026-08-03 quadratic-sector section |
| FOLLOW-ON (2026-08-04): kappa_x derivation | interface derived + exact closure adjudicated | DONE 15/15 -- exit (a): kappa_x(Lambda) = 0.0286 DERIVED (sterility zero + Morse rank-one + gauge rank-one); exact closure REFUTED at the derived interface (kappa_x* = 0.0977 unreachable); miss +0.026 in-band; n-fork = sole m_H blocker | scripts/429_kappa_x_interface_derivation.py; KAPPA_X_INTERFACE_GATE_v94.md |
| FOLLOW-ON 2 (2026-08-04): m12^2 attack on the n-fork | mixing-mass source ledger + dichotomy | DONE 23/23 -- the n-fork RESOLVED BY RECLASSIFICATION: U(1)^2 selection theorem (all committed channels sector-phase-invariant => m12^2 = 0 exactly; Delta channel dim-5, 7 orders short); pure-sector states top-mass-excluded => m12^2 = 0.9952 w^2 FORCED as a new irreducible interface boundary datum (mu_3 = 0.995 w); m_H = C(m12^2-datum) at miss +0.026; interface ledger {kappa_Delta, delta_EW, ell_cc, m12^2}; propagation applied (monolith prop:higgs-mass addendum, predictions row 1 + note 1, banners on 428/429 docs) -- **WORKPLAN CLOSED: no open follow-on remains** | scripts/444_mixing_mass_interface_datum.py; MIXING_MASS_INTERFACE_GATE_v94.md |

## Design decisions (fixed before computation)

1. **Convention frame.**  Everything in the committed PS-chain
   convention V = (lambda/2)|H|^4 with the sc.419/420 canonical frame
   (2G-normalization); every constant fixed by regression to the sc.420
   light-block lock (12 lambda^2) before new numbers.
2. **Scheme (items 0/1/4).**  Committed-conformal reading primary
   (frozen gauge couplings over the PS span); perturbative-b fork
   documented alongside (minimal and H15-content b's).  MS-bar,
   matching at mu = M_KK.
3. **w-identification (items 0/1/4).**  The single scale identification
   w <-> M_KK is NOT derived here; both natural readings (m_X = M_KK
   and w = M_KK) are carried explicitly and their half-spread is part
   of the residual band.  This is declared, not tuned.
4. **Item 3 anchor discipline.**  M_Pl = 1.221e19 GeV enters ONLY as
   the labelled comparison anchor of the committed gravity lock; the
   verdict must be stated with a convention-slop robustness band (the
   exclusion must survive any O(10^3) bookkeeping factor to count).
5. **Item 4 relation choice.**  The headline relation is the one free
   of underived masses: D_R - D_L (gate-344 scalar logs cancel; vectors
   are gate-342 exact).  Equivalently alpha_s(M_t) predicted from
   (alpha_1, alpha_2)(M_t).  Sigma-equivalents against the committed
   low-scale anchors with alpha_s(M_Z) = 0.1179 +- 0.0009 class
   uncertainty (comparison targets only).
6. **Item 2 discipline.**  The mixture is a HYPOTHESIS under test, not
   a commitment: every required coupling is checked against the
   committed representation theory (rem:higgs-two-fields N-ality/
   equivariance obstructions) before any number is quoted.  The odd
   quartic terms are included in the identity derivation and their
   status (forbidden/suppressed/free) is derived, not assumed.
7. **No verdicts pre-filled.**  All exit criteria adjudicated by the
   scripts' printed numbers; the workplan statuses above are edited
   only after each script passes.

## Per-item verdicts (filled 2026-08-03, after all six scripts passed;
## every number below is a printed certificate value)

- **ITEM 0: exit (b).**  The degeneracy THEOREM is proved exactly:
  quadratic form = 16 g^2 x kinetic Gram entry-by-entry on all 128
  real modes (max dev 5e-32, crosses included); canonical boundary
  mass = -(F2/F0) Lambda^2 x 1_128 (the sc.410 mu-correspondence
  extended verbatim from the Hom line to the whole linear sector);
  the Delta sector differs exactly because tr(M^dag M) is quartic in
  Delta.  The pattern is PARTIALLY derived: degenerate boundary
  (theorem); massed-block spectrum (16 modes, ALL at c = 2, degenerate
  to y_nu^2 = 1.9e-5); rep-transport ratios (Z_H15/Z_Phi = 2.204;
  universal-Yukawa theorem; 6-dim invariant-space closure at 2e-14;
  the flowed Phi-block sign reproduces sc.411's radiative bidoublet
  condensation); one-subtraction structure exact.  NAMED underived:
  (i) THE ORPHAN THEOREM -- the 64 su(3)-octet H15 modes get exactly
  zero tree Delta-portal and the disconnected singlet portal does not
  occur in tr(D^4), so their w-scale masses are underivable from the
  spectral traces (gate-342's declared portals are FORCED: the
  derived-only pattern leaves 64 light coloured scalars);
  (ii) the w <-> M_KK identification (half-spread 0.378 in ln M).
- **ITEM 1: verdict (c) STANDS; the band is now LOCALIZED BY
  THEOREM.**  The threshold function is derived (pure-log, constants
  cancel exactly -- sc.420's convention was exact); the massed block
  carries only 4.3% of the portal weight vs the orphan class's 95.7%,
  so the derived matching (central +0.0024, residual +-0.0513) does
  not shrink the declared +-0.0523 -- and the reason is the orphan
  theorem: the m_H matching uncertainty IS the gate-342 declared
  octet couplings, not derivable spectral data.  Verdict table
  confirmed: committed-anchor miss +0.0380 (in-band), pert-b +0.0025
  (in-band), lock -0.1048 (out).  The n-fork remains THE blocker.
- **ITEM 3: exit (a) -- a ledger reduction.**  The committed lock
  exists (prop:spectral-coefficients single prefactor; the CC no-gos
  target only the a0-class absolute trace); the 4d product tie
  1/(16 pi G) = N_F f2 Lambda^2/(12 pi^2) (N_F = 96) anchored at
  M_Pl gives F2 = 1.32e7, F2/F0 = 1.18e6 => Scheme-A condensation at
  8.09e17 GeV: 8.2 orders above the committed weld, 3.0 orders above
  the cutoff itself, robust under 10^3 convention slop; the
  correspondence mu <-> -(F2/F0) Lambda^2 is severed at 16.3 orders
  in m^2.  With sc.412's independent vacuum-orientation exclusion,
  **the activation-sign input RESOLVES to the committed Scheme B**;
  kappa_Delta arc untouched.  Propagated (workplan fork language,
  predictions ledger, standalone note).
- **ITEM 4: exit (a) -- the relation is predicted AND the comparison
  is a kill-level negative.**  D_R - D_L is kappa_Delta- and
  M_H2-free (gate-344 scalar logs cancel identically); predicted
  (D_R - D_L)(M_t) = 39.9 +- 1.5 across all six fork x
  w-identification variants (fork-robust) vs measured 61.52;
  equivalently alpha_s(M_t) = 0.0240 predicted vs 0.1083 measured:
  excluded at ~460 sigma-equivalents.  Bonus anchors: the committed
  g4/gL ARE the measured run-ups (0.6640/0.5701); the committed
  gR = 0.570 is the parity postulate vs measured composition 0.458.
  G6-P un-parked as the quantified gauge-sector negative;
  predictions-ledger row 11 added with the (already-fired)
  falsification condition.
- **ITEM 5: exit (b).**  Step 1: the note SURVIVES -- as the committed
  Y14-side rem:cc-one-knob (the gravity arc upgraded exactly its
  reduction; G5 itself closed).  Step 2: the merge does NOT transport
  to the quadratic sector: the required delta-F2 values differ by
  10^72; F2/F4 are independent functionals (explicit positive family);
  and -- a by-product theorem -- the finite triple's fermionic
  supertrace tower vanishes identically (Str D_F^2k = 0, k = 1..3,
  9e-17, the KO-6 J-pairing), so the 4d CC problem is entirely
  bosonic and rides the independent F4 channel.  sigma and EW-v
  remain two declared data; no ledger-count change.
- **ITEM 2: exit (c) with the mixture UPGRADED to committed-consistent
  and the target made exact.**  The audit CORRECTS the hypothesis's
  labels: the Morse trace normalizes the PROPAGATING nu-doublet's
  |H|^4; the metric-Higgs Yukawa is fundamental (tree 16.16.10,
  ality 0); the nu-Higgs is Yukawa-inert (16.16.16 ality 3) -- so
  active = metric/lock (lambda_S), inert = nu/Morse (lambda_M), and
  y^SM = n y^lock still explains the n-fork.  The mixing mass exists
  exactly and only through the committed Delta in 16bar (ality-0
  invariant 10.16.16); required m12^2 = 1.00 w^2-class, cross-
  consistent with sc.423's derived sqrt2-w doublet.  Identity derived
  with odd terms Delta-suppressed (w/Lambda = 7.5e-6).  Sharp target:
  kappa_x* = 0.0977 (in-window); benchmarks: kappa_x = 0 -> miss
  +0.038, Morse-universal -> +0.031, alignment sqrt(lS lM) -> +0.0096
  (nearly closes).  kappa_x is NOT computable from committed
  structure (all three routes closed) -- **the ONE missing object =
  the metric-spectral interface quartic kappa_x(Lambda), the sc.421
  two-functional residual localized to one coupling with an exact
  target**.

## Follow-on verdict (2026-08-04, gate 429 -- after the script passed)

- **kappa_x DERIVATION: exit (a).**  The gate-428 missing object is
  DERIVED channel-by-channel: (S) the fermionic channel is EXACTLY
  ZERO (all four dim-4 nu-doublet trilinears N-ality-forbidden;
  first allowed operator dim-5, leak w/Lambda = 7.5e-6, cross
  <= 1.8e-11); (T) the Morse/trace-mode channel is the committed
  kappa|H|^2 Weyl-response bubble -- with kappa certified "identical
  for the internal vector 10 and spinor 16" the two-field bubble is
  (M^2 + kappa Sigma|h|^2)^2, i.e. THE RANK-ONE THEOREM: cross =
  diagonal exactly (numeric 8.6e-5; uniqueness by
  direction-independence, residual 2e-17; the diagonal-only reading
  delivers 50% on the mixture direction and is rejected by the
  certified field-agnosticism) => kappa_x(Lambda) = Delta-lambda_tr
  = 0.0285835; (G) the shared-SU(2)_L gauge loop is rank-one as well
  (cross/diag = 1.0003; diagonal locked to the committed 2.25 g^4 at
  1.0001) and DEPLETES the cross downward (kappa_x(M_KK) = 0.0108);
  (X) the Delta-exchange piece is negative-definite and
  declared-data-tied.  ASSEMBLY: lambda_phys(Lambda) = 0.1061/0.1084
  (lam_M-reading fork 0.0022) => chain miss +0.0262/+0.0245 -- IN
  the orphan band, at the two-loop band's edge.  **Exact closure is
  REFUTED at the derived interface** (kappa_x* = 0.0977 = 3.42 x
  derived; every committed channel exhausted; the alignment
  benchmark sqrt(lS lM) was numerology).  The m_H status: a
  conditional in-band closure at +0.026 with **the n-fork the sole
  remaining blocker**.
