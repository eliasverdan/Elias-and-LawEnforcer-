# Phenomenology closure workplan (v94)

**Started:** 2026-08-03.
**Goal:** execute the three phenomenology gates downstream of the dynamical
spectral-action programme (sc.409-418): (1) the H15/m_H threshold closure,
(2) the scheme-matching gate between the spectral-action and committed
normalizations, (3) the solar-flavour identification gating the
inverted-ordering prediction.  End state: a predictions/falsifiability
ledger comparable line-by-line with measured or upcoming data (m_H at 0.1%,
JUNO ordering, lattice m_s/m_d, nEDM).  A rigorous negative on any item is
a successful outcome.

**Ground rules.**  Measured values (m_H = 125.2, v_EW, lattice m_s/m_d,
oscillation data) enter only as comparison targets or labelled anchors,
never in selection or derivation steps.  All new machinery is
regression-locked to committed certificates before producing new numbers.
Statuses below stay PENDING until the scripts pass.

**Known starting point (certified 2026-08-03; not to be reopened):**

- vacuum-selection input ledger provably minimal: activation sign,
  rank-one selector kappa_Delta, EW hierarchy = irreducible boundary data
  (sc.409-418; the kappa_Delta emergence arc is closed by exact mechanisms);
- the minimal model's scalar sector is exactly Phi + Delta; H15 is provably
  NOT an inner fluctuation of the committed seeds (sc.410 H1).  Adding H15
  is a DECLARED field-content extension; its couplings are then derivable
  as spectral-action traces;
- gate 400: Delta_req = lambda_SM(M_KK) - lambda_PS(M_KK) = +0.10..+0.12
  (parameter-free PS leg); derived minimal-model portals kappa =
  (0.147, 0.000) close 1.6% of it; kappa ~ 0.82 (n = 2) is a target, not a
  derivation;
- committed anchors (labelled, never tuned): g4(M_KK) = 0.664 (b0 = 0
  reading), gL = gR = 0.570 at M_KK = 5.61e9, y_t(M_KK) = 0.5639,
  Lambda_det = 7.445e14, lambda(Lambda) in {0, 0.0176}, PS-chain
  convention V = (lambda/2)|H|^4;
- honest tensions on record: derived lambda_Phi(Lambda) = 0.2203 vs
  committed {0, 0.0176}; composite heavy-vector ratio 5 vs elementary 5/2;
  committed gL = gR = 0.570 != g4 = 0.664 at M_KK vs derived spectral
  unification at Lambda;
- nu sector: theta23 maximal and sin(th13) = sin(th_ell)/sqrt2
  committed-forward (labeling-internal); the IO prediction is conditional
  on rem:solar-flavour-status (gate 401 labeling clash + O(20x) flavour
  inversion; gate 402 branch (iii) propagated the named open item to all
  five consumer sites).

## Dependency chain

```
sc.410 trace machinery + gate-347 field theory (T15 Clebsch, sum rules)
        |
ITEM 1a (sc.419): H15 declared-content extension of the finite Dirac
        |  block; ALL H15 quadratic/quartic/portal/Yukawa-lift
        |  coefficients as spectral-action traces with canonical kinetic
        |  normalizations; T15 1:-3 and gate-347 sum rules as regressions;
        |  the full portal/Z6 inventory with multiplicities
        |  exit: derived-coefficient ledger, no load-bearing "+..."
        v
ITEM 2 (sc.421): the scheme map spectral-action <-> committed lambda-chain
        |  (F0 = pi^2/2g^2 vs (lambda/2)|H|^4 conventions, finite terms);
        |  the 0.2203 vs {0, 0.0176} decomposition; vector 1:1:5 vs
        |  1:1:5/2 in the D_L/D_R matching; committed g4 != gL vs derived
        |  unification    exit: quantified scheme band for every item-1
        |  number, or a documented inconsistency item 1 must carry
        v
ITEM 1b (sc.420): feed the derived portals/Z6/boundary into the gate-400
        |  threshold computation; committed-conformal scheme primary,
        |  perturbative-b variant documented; signs DERIVED, not asserted
        |  exit criterion: exactly one of
        |    (a) closes within the stated scheme band (m_H postdiction);
        |    (b) fails by a quantified factor (sharp named tension);
        |    (c) blocked by one precisely identified missing coefficient
        v
PREDICTIONS_LEDGER_v94.md + (if (a) or (b)) standalone LaTeX note

ITEM 3 (sc.422, independent): solar-flavour identification at the root:
        re-derive the solar-block labeling from the committed texture
        chain (sc.139 Z3 pseudo-Dirac, gate-401 engine); enumerate ALL
        generation assignments P with the single-q-per-family consistency
        constraint (charged table q_tau = 0 vs PMNS-paragraph q_e = 0);
        joint (flavour AND splitting) viability per branch incl. the two
        named repairs (M_R hierarchy ~ 1/eps; O(1) A4 solar block)
        exit criterion: exactly one of
          (a) resolvable within committed structure -> propagate,
              de-condition IO at the five consumer sites;
          (b) an error in one identification step, corrected+propagated;
          (c) irreducible -> IO stays conditional
        either way: the explicit JUNO decision table (both branches)
```

## Status ledger

| Item | Deliverable | Status | Certificate |
|---|---|---|---|
| 1a. H15 trace extension | derived-coefficient ledger + regressions | DONE 21/21 | scripts/419_h15_spectral_traces.py |
| 1b. m_H threshold closure | verdict (a)/(b)/(c) at committed anchors | DONE 16/16 -- verdict (c) | scripts/420_h15_threshold_closure.py |
| 2. scheme-matching gate | scheme band or documented inconsistency | DONE 12/12 -- band + two documented inconsistencies | scripts/421_scheme_matching.py |
| 3. solar identification | verdict (a)/(b)/(c) + JUNO decision table | DONE 9/9 -- verdict (c) + table | scripts/422_solar_identification.py |
| Gate docs | H15_PORTAL_CLOSURE_GATE_v94.md, SCHEME_MATCHING_GATE_v94.md, SOLAR_IDENTIFICATION_GATE_v94.md | DONE | this session (2026-08-03) |
| Predictions ledger | PREDICTIONS_LEDGER_v94.md | DONE | compiled from the four certificates |
| LaTeX note (required only if 1b lands (a)/(b)) | tectonic-clean standalone note | WRITTEN ANYWAY (verdict (c) contains the theorem + conditional-closure content worth the record) | spectral_algebra_paper/y14_h15_threshold_note.tex |
| Ledger claims | SCRIPT_NUMBER_LEDGER.md rows 419-422 | DONE (claimed before writing; results filled after passes) | 2026-08-03 section |

## Design decisions (fixed before computation)

1. **Declared content (item 1).**  H15 in (15,2,2) with the tied-bidoublet
   structure mirroring the seed Phi (per-adjoint-direction H^A and
   eps Hbar^A eps^T with family factors F1, F2).  The second bidoublet is
   added ONLY if the derivation forces it (decided by the trace
   computation, not assumed).  This is declared content, not derived
   content -- stated in every output.
   [OUTCOME 2026-08-03 (sc.419 S2): the pre-registered hope that the
   gate-347 parity two-spurion branch (F1 = F2) would suffice was
   REFUTED on the committed anchors (gen-1 miss x205); the computation
   forces the four-spurion branch, which the tied Phi + tied H15 already
   carry -- so NO second (1,2,2) bidoublet and no new field content
   beyond the declared H15.]
2. **Scheme (items 1-2).**  Committed-conformal reading primary
   (g4 constant b0 = 0, gauge couplings frozen over the PS span exactly as
   in gate 400); perturbative-b variant (H15 loop content in the gauge
   running) documented alongside.  MS-bar; matching at mu = M_KK;
   heavy-mass-pattern dependence quantified as part of the scheme band.
3. **Signs derived.**  The direction in which each candidate moves
   lambda_PS(M_KK) is computed from the integration direction of the
   committed chain, not asserted.  (Audit note: gate-400's candidate (b)
   sizing is a magnitude statement; whether a positive-definite beta
   addition closes or widens a positive Delta_req under the committed
   downward integration is exactly the kind of sign question sc.420/421
   must settle and display.)
4. **Item 3 engine.**  The gate-401 engine is reused verbatim as the
   regression layer; the new layer is the P-enumeration with the
   single-q-per-family constraint and the JOINT (flavour AND splitting AND
   all-angle) viability criterion, plus the two named repair branches
   evaluated under the same joint criterion.
5. **Anchors for item 3** (labelled comparison targets, never used in
   derivation): NuFIT-class values sin^2(th12) = 0.307, sin^2(th23) =
   0.573 (IO), sin^2(th13) = 0.0220, Dm2_21 = 7.42e-5, |Dm2_31| =
   2.51e-3 eV^2.

## Per-item verdicts (filled 2026-08-03, after all four scripts passed)

- **ITEM 1: verdict (c)** -- closure blocked by ONE precisely
  identified missing coefficient: the boundary-norm fork n of the
  sc.419 matching-norm theorem (n^2 = 0.5486 direction-independent;
  committed-anchor reading n = 0.741 vs unit-canonical lock n = 1).
  The derived boundary band maps to lambda_PS(M_KK) in
  [-0.070, +0.072], BRACKETING the committed checkpoint -0.030; the
  committed-anchor branch closes within the +-0.052 declared-mass band
  (miss +0.040; +0.005 in the pert-b fork) -- a CONDITIONAL closure at
  +-0.05-class lambda precision, NOT an 0.1% m_H postdiction; the lock
  branch fails (-0.102).  The gate-400 kappa ~ 0.82 chi-portal
  candidate is retired (derived value 5.5e-6: the committed low-scale
  seesaw itself removes it), the portal running provably anti-closes
  (sign theorem), and the derived Z6 tree threshold is negligible.
  See H15_PORTAL_CLOSURE_GATE_v94.md.
- **ITEM 2: band delivered + two documented inconsistencies.**
  Convention map exact (no residual factors; lambda = y_t^2 boundary
  relation to 0.03%); the 0.2203-vs-{0, 0.0176} discrepancy decomposed
  (convention 0%; structural x4/3 x n^4; genuine two-functional
  residual x5.0/x16.7 vs the Morse boundary -- recorded, not
  dissolved); both heavy-vector patterns DERIVED (elementary 5/2 vs
  composite 5 = pure kinetic-metric scheme effect); unification forks
  quantified (conformal 14.2% vs perturbative ~5-6%).  Documented
  inconsistencies: (i) gate-400 candidate (b)'s sign annotation
  (corrected by sc.420 D1), (ii) the X1 35% Yukawa-scale fork.
  See SCHEME_MATCHING_GATE_v94.md.
- **ITEM 3: verdict (c)** -- irreducible within the committed reading,
  certified at the ROOT: the labeling clash is an arithmetic
  contradiction between two committed sites on the charged overlap
  ordering (both resting on the bit rem:generation-assignment leaves
  open); ALL SIX generation assignments fail the joint criterion under
  the committed correction budget (24,000 draws, zero viable) -- no
  relabeling escape; repair branch (i) (M_R hierarchy) is
  COSMOLOGY-EXCLUDED within the correction class (Sigma >= 0.48 eV vs
  the monolith's own 0.12 eV bound) -- a NEW no-go; branch (ii)
  sharpens to REPLACING the pseudo-Dirac block (charged-side version
  pincer-excluded; in-block nu-side family fails the monolith's own
  Sigma standard, min 0.138 eV).  IO stays conditional on
  rem:solar-flavour-status; no monolith edit required; the JUNO
  decision table is produced for both branches.
  See SOLAR_IDENTIFICATION_GATE_v94.md.

## Same-day continuation (2026-08-03 evening): the quadratic-sector gate

The item-1 residuals were attacked the same day by the
QUADRATIC-SECTOR programme (QUADRATIC_SECTOR_WORKPLAN.md, gates
423-428).  The m_H verdict (c) STANDS with sc.420's numbers CONFIRMED,
and three of its ingredients changed status:

- the DECLARED heavy-mass pattern: the degeneracy theorem + orphan
  theorem (gate 423) derive the massed block (16 modes, exactly
  degenerate at sqrt2 w-class) and prove the remaining 95.7% of the
  matching weight rests on spectrally-underivable gate-342 couplings
  -- the +-0.052 band is thereby LOCALIZED, not shrunk
  (QUADRATIC_DEGENERACY_GATE_v94.md);
- the n-fork: explained as the two-sector mixture angle; closure = ONE
  interface quartic kappa_x(Lambda), exact target 0.0977
  (TWO_SECTOR_HIGGS_GATE_v94.md);
- the activation fork of the dynamical programme: RESOLVED to Scheme B
  by the gravity lock (ACTIVATION_F2_GATE_v94.md); and G6-P was
  un-parked as a ~460 sigma-equivalent quantified negative
  (G6P_COUPLING_RELATION_GATE_v94.md, predictions-ledger row 11).
