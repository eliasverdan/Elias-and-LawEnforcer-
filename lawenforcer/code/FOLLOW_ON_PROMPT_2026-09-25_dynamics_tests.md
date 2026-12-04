# Follow-on prompt: test the dynamics diagnosis of 25 September 2026

You are continuing a research programme that derives the kinematics of a Pati–Salam (PS) extension of the Standard
Model from the bundle of pointwise Lorentzian metrics, and that has been looking for its dynamics. Your role is an
independent investigator who runs **pre-registered tests** of a specific diagnosis.

Do not assume the diagnosis is right. A clean negative, a correction of the diagnosis, or an unexpected positive are
all useful outcomes. Audit attractive and negative claims with the same standard.

Repository root: `<repo>`. Paths below are relative to it.

## Read first, in this order

1. `START_HERE.md`: the whole programme, the trust rules and the glossary.
2. `spectral_route_2026-09/notes/dynamics_diagnosis_2026-09-25/DIAGNOSIS.md`: the diagnosis you are testing.
3. `spectral_route_2026-09/RESULTS_2026-09-25_mpp_parity_top_mass.md` (Test M): the model and engine you will reuse,
   including its "What this does and does not show" and its caveats.
4. `spectral_route_2026-09/RESULTS_2026-09-24_adjoint_parity_tests.md` (tests J and LR: the triplet mechanism and
   parity) and `spectral_route_2026-09/RESULTS_2026-09-24_planck_scale_tests.md` (P, Q and VA: Planck-scale boundary
   data; VA found the radiatively generated orientation misaligned).
5. `spectral_route_2026-09/notes/topology_2026-09-25/TOPOLOGY_AND_BEYOND.md` §0, §2, §3 and §7: the class-weighted
   lock, the W_B projection, the charge-bit no-go and the spectral-triple orbifold lift.
6. `spectral_route_2026-09/notes/missing_ingredients_2026-09-22/SYNTHESIS.md` §2 (the lock theorem, the Li sign),
   read through its two addenda (`ADDENDUM_2026-09-23_other_side.md`, `ADDENDUM_2026-09-23b_D5.md`).
7. `spectral_route_2026-09/RESEARCH_HANDOFF_2026-09-21_independent_audit.md` §9: the workspace and reproducibility
   rules.

## The diagnosis in brief (what you are testing)

- **H1, the root cause.**
  - The spectral action is the fermion-induced part of the bosonic effective action.
  - Its relations at Λ are compositeness conditions, so it overshoots M_t and M_h.
  - It is Schur-convex (Pauli democracy), so it prefers spread vacua. The Standard Model is instead dominated by one
    direction in every channel: one heavy ν_R per family, one light up-type doublet, one heavy family.
- **H2, the fix is a division of labour.**
  - The *shape* of the finite Dirac operator D_F comes from axioms on the background: order one plus the photon
    condition give D5, and Hodge duality gives non-degeneracy.
  - The spectral action supplies only the kinetic terms and gauge unification.
  - The magnitudes come from Planck-scale gravitational boundary conditions (criticality: the multiple-point principle
    or asymptotic safety).
  - If the vacuum structure is to be dynamical, it needs a bosonic tree-level sector.
- **H3, the topology review's general results.**
  - Holonomies and spin structures never flip the lock inside a holonomy class.
  - W_B = exp(4πiY) is the unique canonical colour projector.
  - No holonomy, flux or canonically lifted orbifold parity isolates the charge-conserving Majorana line while keeping
    the Higgs.
- **Calibration you must keep in mind.**
  - The SM alone with λ = β_λ = 0 at M̄_Pl gives (M_t, M_h) = (172.47, 128.58) at 2 loops, or (172.62, 128.66) at 3.
  - Test M gives M_t = 173.53 at M_h = 125.20, with one fitted parameter n.
  - So M_t near the Planck-critical line is a weak discriminator. Prefer observables that the SM's own criticality does
    not fix.

## The tests

Run each as a **frozen protocol**, following the programme's rules (below):
- write the question, method, controls, variation set, decision rules and your priors *before* computing;
- freeze the prefix by sha256 with the end-marker line;
- append results below the marker.

Suggested order: T1, T2, T4, T3; T5 only if time allows. One protocol file per test, or one file with sections if
tests share an engine.

### T1. An independent check of the topology review's three general results (hours)

The aim is to confirm, correct or refute each result, with an independent derivation and independent code: do not
reuse `topo_projection_scan.py` or `topo_ncg_orbifold_lift.py` except as a comparison at the end.

- **(a) The class-weighted lock.**
  - Prove it: the cross term γ^μγ ⊗ [A_μ, D_F], the isotypic decomposition, and the positivity of twisted heat traces.
  - Spot-check it numerically on S¹ × ℝ³ with a *broken-direction* holonomy acting on the right-handed slots (e.g. W_B,
    and a generic B−L angle), using the reading-A Majorana block H.
  - Use completely monotone cutoffs and two non-CM healthy cutoffs. Compare rank one with the equal-norm spread
    *within* one holonomy class, and across classes.
- **(b) The charge-bit no-go.** Re-derive it for abelian torus holonomies, non-abelian images (via the SU(2)_R
  stabiliser argument) and fluxes. Then scan with your own code.
- **(c) The spectral-triple orbifold lift.**
  - With the programme's own finite geometry, build U = u J u J⁻¹ for inner involutions u of H_R ⊕ H_L ⊕ M₄(C) on the
    reading-A H_F. Use the helpers in `spectral_route_2026-09/scripts/jl_common.py`, because importing `cl_onefamily`
    raises MemoryError.
  - List which components of the Dirac and Majorana blocks of D_F are invariant, including the central (fermion-number)
    freedom.
  - State and justify your convention for the spinor part of the parity in an odd-dimensional product.
- **Output.**
  - A verdict per item: CONFIRMED / CORRECTED / REFUTED.
  - If confirmed, a proposition–proof write-up suitable for the restatement paper, including the correction of
    `restatement.tex` l.1734–1735, whose summary overstates test B.

### T2. Orientation and one-sidedness under Planck-critical boundary data (about a day)

- **Question.** Does *one* boundary principle, criticality at k_tr ≈ M̄_Pl, give the magnitudes (Test M) *and* the
  vacuum structure? That structure is the one-sided ν_R vacuum, the SM orientation, and an up-type light doublet.
- **Setup.**
  - Take Test M's central fit (LRT content, n* = 1.558).
  - Set every *dimensionless* scalar coupling of that content to zero at k_tr. This includes the left–right cross
    couplings ρ and ρ′, the X–triplet and X–bidoublet portals, and the triplet self-couplings.
  - Run them with the one-loop PS RGEs (gauge boxes, and the y_t, y_ν and f contributions) to m_R.
  - Keep the dimensionful couplings as declared inputs, in particular test J's triplet cubic μ and mass m_T
    (c_T = μ²/4m_T²). They are not generated from zero by running.
- **Measure.**
  - (i) LR.2's one-sided condition ρ > 2λ_eff at m_R. This is Test M's open item.
  - (ii) Using `jl_common.classify_J` / `classify_LR` / `solve_point` with the *radiatively generated* quartics in place
    of the spectral lock quartic β, find the minimum c_T for which the SM orbit is the global minimum, and compare it
    with test J's threshold (c_T > β).
  - (iii) Which doublet is lighter.
- **Pre-register:**
  - **ALIGNED-NATURAL:** one-sided holds, and the SM orientation holds for c_T at or below a threshold you fix in
    advance (for example one tenth of J's spectral-quartic threshold).
  - **ALIGNED-TUNED:** as above, but it needs a larger c_T.
  - **MISALIGNED:** no c_T gives the SM orbit, or one-sidedness fails.
  - **UNDETERMINED:** the result is sensitive to the variation set.
- **Why it matters.** VA found Planck-zero data misaligned *without* the triplet. If the radiatively generated purity
  quartic is loop-small, a weakly coupled triplet may suffice. That would make the vacuum sector natural, not
  strongly coupled.

### T3. A zero-parameter Test M: n from a principle (one to two days)

- **Question.** Test M fits one parameter, n = y_ν²/y_t² at m_R, to M_h. Can a principle fix n *before* the output is
  seen, so that (M_t, M_h) become two predictions?
- **(a) Structure first.**
  - Express n* = 1.558 through the third-family 10/126 Dirac admixture r = y₁₂₆/y₁₀, with the programme's Clebsch
    conventions checked explicitly in `scripts/pt_engine.py` and `scripts/pl_common.py`.
  - Record the Dąbrowski–Sitarz result: their Hodge condition forbids n = 1 but fixes no value (DIAGNOSIS §3).
  - Check whether it survives for the reading-A D_F *with its Majorana block*, which they did not treat.
- **(b) Candidate principles.** Evaluate each, and write the predicted n into the frozen prefix before running the
  engine at that n.
  - (i) An asymptotic-safety Yukawa fixed point with the LRT content (Eichhorn–Held-type gravitational contributions
    f_y and f_g). f_y and f_g must be fixed by observables *other than* M_t and M_h, or taken from the literature with
    their ranges.
  - (ii) A finite-geometry condition on the Dirac block: an analogue of D5's maximal equalizer for the 10 ⊕ 126 menu, a
    boundary of the Hodge-allowed set, or a Clebsch structure implied by the fibre's Clifford data. The honest
    expectation is SILENT; say so if it is.
  - (iii) A second observable that depends on n, under a stated minimal assumption: for example y_τ/y_b at m_R under a
    common 126 admixture, or a neutrino observable beyond Test M's m_ν3 = 0.05 eV target.
- **Pre-register, per candidate:** FIXES (a value with an uncertainty) / CONSTRAINS (a range) / SILENT.
  - For any candidate that FIXES n, run Test M's model at that n with no refit.
  - PASS iff both |M_t − 172.57| ≤ 2 × 0.29 + Δ_th and |M_h − 125.20| ≤ 2 × 0.11 + Δ_th(M_h).
  - A PASS would be the programme's first zero-parameter prediction; say so only if it happens.
- **Priors.** State your own. The author's diagnosis puts a low prior (about 10–15%) on any principle landing near
  n ≈ 1.56.

### T4. Robustness of Test M (half a day to a day)

- **Question.** Is Test M's PASS-SHARP stable once its two dominant approximations are improved?
  - Heavy thresholds at m_R. Replace the tree-level Schur complement for the heavy singlet by one-loop threshold
    matching, and include the heavy spectrum (triplets, X_L, leptoquark and sextet states). Re-evaluate the W3a/W3b
    matching-scale variants, which were inconsistent or had no fit.
  - The transition scale k_tr, which dominates Δ_th. Pre-register one principled choice with a stated rationale (for
    example the reduced against the non-reduced Planck mass, or a gravitational fixed-point transition scale) and a
    variation band.
- **Verdict** under Test M's own decision rules: PASS-SHARP / PASS-WEAK / FAIL / INCONCLUSIVE, with the robustness cap.

### T5 (optional). The constrained theory

- Impose the shape axioms on the reading-A background: order one plus the photon condition, and Hodge duality if T3(a)
  finds it compatible. Characterise the allowed set.
- Minimise the spectral action restricted to that set.
- Derive the radial Majorana quartic with the boundary relations, and run it to m_R. This is option (a)'s stated next
  step (`ADDENDUM_2026-09-23_other_side.md` §5).
- Report which outputs are *not* inherited from the SM's criticality.

## Rules of the workspace (non-negotiable)

- **Frozen protocols.**
  - Everything above the marker line `(Results follow below; nothing above this line was edited after the run.)` is
    frozen.
  - Scripts check the prefix sha256 at start-up.
  - Keep one log per run, as `results/<prefix>_*_runN_output.txt`; failed runs are kept.
  - Variants outside the variation set cannot change a verdict.
  - Every verdict states the numbers it rests on, and your priors are stated before computing.
- **Reuse engines unchanged.**
  - `pt_engine.py` (sha256 `726a5fa3…7777`), `pl_common.py` (`d3e794ce…`), `jl_common.py` and `mp_common.py`.
  - Record their hashes, and do not call their `startup()` from a new protocol.
  - Any run-time rebinding (as in `pl_common` / `jl_common`) must be declared in your protocol.
- **Environment.**
  - Use the CPython 3.12 runtime `<home>\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe`
    so that `spectral_route_2026-09/scripts/_deps` (numpy 2.5.3, scipy 1.18.1) loads. A bare `python` is 3.11.
  - Windows prints need ASCII or `PYTHONIOENCODING=utf-8`.
  - Write long scripts with a file-writing tool, not shell heredocs.
- **Files.**
  - Put new work in `spectral_route_2026-09/` (for example `RESULTS_2026-09-2X_<name>.md`, `scripts/<prefix>_*.py`,
    `results/<prefix>_*`).
  - Never move or rename path-pinned files (see START_HERE, "Where things are").
  - Add nothing to `canon/`.
- **Agents.** Use at most three concurrent deep-reading agents. Persist their outputs to disk; subagents cannot write
  `.md`, so use `.txt`.
- **Git.**
  - Commit locally only when the author asks, and never push.
  - When you commit:
    - update START_HERE ("Where things stand", Read in this order), PAPERS.md if a paper is affected, and
      `context/spectral_route.md`;
    - run `python scripts/tools/build_status.py` and `python scripts/tools/context_pack.py --check`.
  - Leave other sessions' untracked work alone.

## Do not redo (closed, with records)

- Further fermion-induced functionals, trace weightings, twists, reality sectors, graded or super traces, running
  variants or observer-as-field routes for the vacuum *sign*: closed by the lock theorem and the 22–23 Sep panels.
- Holonomy or Hosotani *selection*: dead on S¹, S³/T* and L(3,1) in both statistics orientations (topology review §4).
- Topology, domain walls or symmetric mass generation as sign sources: closed (topology review §5–§6).
- The two-region boundary test: FAIL, `RESULTS_2026-09-23_two_region_boundary.md`.

## Deliverables

- One frozen protocol with appended results per test, plus scripts, logs and JSON.
- A one-page summary: each verdict, the numbers, what changed in the diagnosis (confirmed, corrected or refuted,
  hypothesis by hypothesis), and the next step.
- A short status update appended to `notes/dynamics_diagnosis_2026-09-25/DIAGNOSIS.md` (a dated addendum, not an edit
  of the body).
