# Dynamical spectral-action workplan (v94)

**Started:** 2026-08-02.
**Goal:** build and test the minimal dynamical spectral-action model for the
selected geometry (A_PS on the standard KO-six module K_F, three families)
and decide whether it can produce Majorana activation and electroweak
symmetry breaking.  A rigorous negative is a successful outcome.

**Known negatives that must be preserved, not bypassed:**

- the minimal fermionic determinant stabilizes the zero Majorana profile
  (HOM_LINE_ONE_LOOP_EFFECTIVE_POTENTIAL_GATE_v94.md, sc.402 40/40);
- the explicit hard-cutoff activation branch needs
  G4*Lambda^2 > gamma_c = 4 pi^2 * 167/39 = 169.0486...,
  while strict microscopic matching gives G4^bare = 0;
- the current m_H calculation requires a positive threshold
  Delta_req = +0.10..+0.12 at M_KK; the portal kappa ~ 0.82 is a candidate
  only (MH_THRESHOLD_LEDGER_GATE_v94.md, gate 400).

## Dependency chain

```
Paper-I finite kinematics (A_PS, K_F, pi_F, J_F, gamma_F)   [committed]
        |
PHASE 1 (sc.409): complete finite triple + admissible-D_F classification
        |  exit: no implicit blocks; PS-phase sterility structure theorem;
        |        product with M4 (KO 2 mod 8); Y14 compression interface
        v
PHASE 2 (sc.410): Omega^1_D, junk, gauge law, scalar multiplets (Phi, Delta),
        |  spectral-action potential with EVERY coefficient derived as a
        |  trace; canonical normalizations; derived chi-Phi portals
        |  exit: canonically normalized tree Lagrangian + coefficient ledger
        v
PHASE 3 (sc.411): full one-loop CW supertrace (scalars, gauge, Goldstones,
        |  ghosts, Dirac, Majorana); counterterm list + renormalization
        |  conditions; regression against sc.402 negatives
        |  exit: reproducible V_1 with explicit Hessian and scheme ledger
        v
PHASE 4 (sc.412): stationary equations; simultaneous PS->SM + Majorana +
           EWSB test; unbroken-group and Hessian verification; boundedness,
           transmutation run, moment sensitivity; m_H threshold test
           exit: verdict (one of the four allowed outcomes) + no-go proofs
```

## Status ledger (final, 2026-08-03)

| Item | Status | Certificate |
|---|---|---|
| Phase 1: finite triple + classification | DONE 44/44 | scripts/409_ps_finite_triple_complete.py |
| Phase 2: fluctuation scalar sector + tree potential | DONE 23/23 | scripts/410_inner_fluctuation_scalar_sector.py |
| Phase 3: one-loop CW supertrace | DONE 23/23 | scripts/411_full_cw_supertrace.py |
| Phase 4: vacuum test + verdict | DONE 17/17 | scripts/412_dynamical_vacuum_test.py |
| LaTeX draft (8 pp, tectonic, 0 undefined refs) | DONE | spectral_algebra_paper/y14_dynamical_spectral_action.tex |
| Ledger entries | DONE | SCRIPT_NUMBER_LEDGER.md (2026-08-03 section) |

## Design decisions (fixed before computation)

1. **Module.** The dynamical model lives on the Yukawa-active standard
   module K_F (32 per generation, three generations), not on the
   Yukawa-sterile Cartan carrier; Paper-I proves K_F is selected by
   demanding nonzero Yukawas.  A_PS = M_4(C) + H_L + H_R acts by
   pi(m, qL, qR) = diag(qL x 1_4, qR x 1_4, 1_2 x m, 1_2 x m) on
   (PL, PR, AL, AR); gamma_F = diag(+,-,-,+); J_F = (PL<->AL, PR<->AR) K.
2. **Seeds.** D_F carries the unified Dirac seed and the Majorana seed
   M_R.  Whether each is PS-first-order-compatible is a Phase-1
   computation, not an assumption.  Species alignment is the declared
   vacuum-alignment input (rem:dirac-nonunique of Paper-I).
3. **Fluctuations.** Gauge fields: ordinary inner fluctuations of the
   product triple.  Scalars: whatever the fluctuation calculus of the
   seeds actually produces (first-order-legal sector) plus the generalized
   (semigroup) sector where first order fails; the composite structure
   H = k_R Delta Delta is to be verified against the committed Y14
   transfer, not assumed.  The honest statement about what remains EFT
   data is a Phase-1/2 deliverable.
4. **Scheme.** MS-bar, background R_xi (Landau xi = 0 for the vacuum
   analysis; xi-sensitivity checked), matching scales
   Lambda_det = 7.445e14 (committed) and M_KK = 5.61e9 for thresholds.
5. **Anchors (labelled, never tuned):** g4(M_KK) = 0.664, gL = gR = 0.570,
   y_t(M_KK) = 0.5639, lambda(Lambda) in {0, 0.0176},
   lambda_SM(M_KK) = -0.030.
6. **Two matching schemes carried in parallel:**
   - Scheme A (spectral-moment matching): quadratic terms proportional to
     f_2 Lambda^2 > 0 with derived trace ratios; this generalizes the
     hard-cutoff activation branch.
   - Scheme B (strict Y14 microscopic matching): the committed transferred
     functional (positive Hom-line quadratic mu, G4^bare = 0).
   The verdict must be stated per scheme, with the committed scheme
   primary.

## Final verdict (2026-08-03, after scripts 409-412 passed)

**OUTCOME 3: the minimal geometry dynamically produces NEITHER Majorana
activation NOR electroweak symmetry breaking**, in the precise sense
that no point of the admissible matching family yields a vacuum with
simultaneous PS->SM breaking, nonzero Majorana coefficient, EWSB,
unbroken SU(3)_C x U(1)_em, and positive physical Hessian.

Per scheme:

- **Scheme B (committed strict matching; primary):** zero is the global
  vacuum at tree level (positive quadratic + positive quartic) and
  remains stable against the COMPLETE one-loop supertrace — scalars,
  vectors, Goldstones, ghosts, Dirac and Majorana fermions — extending
  sc.402's fermion-only result.  The canonical composite quartic runs
  1.764 -> 1.304 > 0 over the committed window ln(Lambda/M_KK) = 11.80:
  no Coleman-Weinberg transmutation minimum exists.  The EW quadratic is
  not part of the selection functional (v stays an anchor).
- **Scheme A (spectral moments, any F2 > 0):** the Delta sector does
  condense (nonzero Majorana coefficient), but the derived quartic
  (F0 m4/4pi^2)(r^2-2q)^2 ANTI-selects the SM rank-one orbit by the
  structural factor 4 (texture/scale/moment-independent).  The joint
  global minimum (grad 4e-12) sits exactly at q/r^2 = 0.2500 (rank two)
  with a simultaneous bidoublet condensate |Phi| = 0.64: unbroken gauge
  dimension 6, SU(3)_C broken, Q_em not preserved (|K_Q| = 0.67 vs 0 at
  the SM point).  The one-loop supertrace preserves the ordering
  (-0.294 rank-1-best vs -0.324 joint at Q = m_V).  The SM point is a
  saddle with NO barrier (not even metastable).

**The three smallest missing objects** (all certified irreducible at
this level, and exactly Gate-342's declared EFT inputs — the input list
is re-derived as necessary and sufficient):

1. a positive rank-one selector kappa_Delta q (the derived tree
   coefficient of q is -4 B r^2 < 0: anti-selecting);
2. a negative renormalized Hom-line quadratic (committed matching gives
   +mu; equivalently G4 Lambda^2 > gamma_c = 169.0486... is needed while
   G4^bare = 0) — the single fork mu <-> -(F2/F0) Lambda^2;
   **[FORK RESOLVED 2026-08-03, gate 425 (14/14, exit (a)): the
   committed gravity lock (prop:spectral-coefficients single-prefactor
   a2; M_Pl the labelled anchor; 1/(16 pi G) = N_F f2 Lambda^2/12pi^2,
   N_F = 96) anchors F2/F0 = 1.18e6, putting the Scheme-A condensation
   at 8.09e17 GeV — 8.2 orders above the committed M_R ~ M_KK weld and
   3.0 orders ABOVE the cutoff itself, robust under 10^3 convention
   slop; the correspondence is SEVERED at 16.3 orders in m^2.
   Together with sc.412's independent vacuum-orientation exclusion,
   the activation quadratic is strict-matching BOUNDARY DATA (Scheme
   B), not the spectral moment.  The input remains declared data (no
   count change); the fork is closed.  See ACTIVATION_F2_GATE_v94.md;
   the kappa_Delta arc (sc.413-418) is untouched.]**
3. the electroweak hierarchy input (in Scheme A the bidoublet condenses
   at the PS scale: all 8 Phi directions tachyonic at -0.25 = -0.50 f2
   + 0.25 portal).

**m_H threshold:** derived portals kappa = (0.147, 0.000) close 0.0016
of Delta_req = +0.10 (1.6%); kappa ~ 0.82 is NOT derived; the chi-H15
portal cannot be generated (H15 is not an inner fluctuation — sc.410
H1).  The gate-400 residual therefore needs the H15/renormalizable
completion, not the minimal model.

## Coefficient provenance table

Full table: section 9 of spectral_algebra_paper/y14_dynamical_spectral_action.tex.

| Class | Contents |
|---|---|
| Derived (trace-level) | kinematic dim 272; PS first-order = unified Dirac 8N^2 (Majorana-sterile); SM space 16N^2 + 16 N(N+1)/2 + 14 N(N-1)/2; crossed composite M = k_R Delta_{sJ}Delta_{s'I} x M_R; tr D^2 / tr D^4 closed forms; (r^2-2q)^2 quartic, anti-selection factor 1/4 and sign -4Br^2q; portals (0.147, 0.000) and their positivity; lambda_Phi(Lambda) = 0.2203; F0 = pi^2/(2g^2), N_g = 12, g4 = gL = gR at Lambda; central-u(1) kill; vector pattern {6,2,1}; Goldstone counts; kappa_f = 1/2 (regression-locked); quartic running 1.764 -> 1.304 |
| Physical admissibility | f >= 0 (so F0, F2 > 0); 4d; KO-6; committed cap enumeration + nondegeneracy axioms (inherited); vacuum-point normalization of the composite kinetic metric |
| Empirical anchors (labelled) | g4 = 0.664, gL = gR = 0.570 (M_KK), y-anchors at M3, 2+1 M_R texture, lambda_SM(M_KK) = -0.030, Delta_req = +0.10; none used in selection |
| Unresolved / not derived | ~~sign+magnitude of the renormalized Hom-line quadratic (THE decisive fork)~~ **fork resolved to Scheme-B boundary data by gate 425 (2026-08-03); mu stays declared data** ; kappa_Delta > 0 selector; EW hierarchy; H15/second-bidoublet sector; mediator sector (G4^bare = 0) |

## Honest tensions recorded (not resolved here)

- Derived lambda_Phi(Lambda) = 0.2203 vs committed boundary set
  {0, 0.0176}: an order-of-magnitude mismatch between the spectral-action
  quartic normalization and the committed Morse/zero boundary values.
- Composite-metric heavy-vector ratio m_ZR^2/m_X^2 = 5 vs Gate-342's
  elementary-Delta 5/2 (at gL = gR = g4): a physical fingerprint of the
  crossed-composite kinetic term vs the matched EFT convention.
- Committed gL = gR = 0.570 != g4 = 0.664 at M_KK vs the derived
  spectral unification g4 = gL = gR at Lambda: the committed conformal
  reading (b0 = 0) does not enforce module-level unification.
