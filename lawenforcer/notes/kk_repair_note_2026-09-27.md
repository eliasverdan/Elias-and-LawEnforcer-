# KK repair search (27 Sep 2026)

Exploratory, **not pre-registered**. This is the answer to "it seems the KK
mechanism fails? we should see if there is a repair", asked after the five
KK-line protocols (`../../RESULTS_2026-09-27_{null_direction_kk,flux_stabilisation,hybrid_kk_finite,kk_thresholds,finite_higgs_hybrid}.md`).
- It ran as a workflow (run `wf_81f73a52-2a1`, 7 agents). Three lenses each
  had a proposer and an adversarial referee: control, free quotients, and
  vacuum/predictivity. A synthesis followed.
- Every number is traceable to `working/*_report.txt`, `*_referee.txt` and
  the scripts' `*_output.txt` beside them.

| file | content |
|---|---|
| `SYNTHESIS.md` | the answer, the ranked table of 23 candidates, the one surviving repair (N3) with two frozen-protocol outlines (K, R), the structurally closed list, and the relation to the Majorana synthesis and Test M |
| `raw_agent_results.json` | the proposers' and referees' structured returns, verbatim |
| `working/` | the six reports and their scripts and logs |

## Headlines

- **The KK mechanism is a kinematic success and a dynamical and quantitative
  failure.**
  - Chirality is imported from the finite space.
  - There is no geometric Higgs.
  - Control is structural: (M_D ℓ_K)² V_P f = 2/g² for any isometry gauge
    field, with no Planck mass and no warp factor in it, so g ≈ 0.5 forces
    M_D R ≈ 1.
  - a/b is an input.
- **Closed for control and ratio-fixing:** other spaces, free quotients (the
  systole shrinks faster than M_D grows), warping, large flux, species,
  string/WZW readings, Casimir energy, curvature-squared terms, and the full
  spectral action (a positive runaway to decompactification).
- **One partial repair: N3 = (S⁵/Z3 × S³)/Z2**, the free quotient by
  W_B = diag(ω,ω,ω,1). Its isometry group is SU(3) × U(1)_{B−L} ×
  SU(2)_L × SU(2)_R, and π₁ = Z6.
  - Doublet–triplet splitting becomes geometric: the (6,1,1) is projected out,
    and the (1,2,2) is the lightest odd mode for a/b < √7.
  - The Majorana carrier becomes colour-blind, (1,1,3)_{±2}, which removes the
    Majorana synthesis's leg drag.
  - Costs:
    - the Z3 needs J on ℝ⁶, so it is D5's colour half entered as topology;
    - there is no 4D Pati–Salam phase, so Test M is lost in its present form;
    - m_R ≈ 10⁶–10¹⁰ GeV, depending on the declared light content;
    - no single spin lift keeps a whole 16, so the family must be the
      regular-representation bundle, with two independent Yukawas.
- **Next, if pursued:**
  - Protocol K (cheap): certify the N3 projection, and check the stability of
    the two-flux vacuum at l ≥ 1. This matters for N as well.
  - Protocol R (decisive): the content-to-m_R map on N3, then an LR-phase
    analogue of Test M.
- **Run since** (28 Sep): K3 as the frozen Test FVS
  (`../../RESULTS_2026-09-27_flux_vacuum_stability.md`). Verdict (UNSTABLE,
  UNSTABLE, UNSTABLE): the lumpy (2,0) mode is tachyonic at every ratio and
  survives N and N3, so the line has no stable vacuum and Protocol R lapses
  unless a new stabiliser is found.
