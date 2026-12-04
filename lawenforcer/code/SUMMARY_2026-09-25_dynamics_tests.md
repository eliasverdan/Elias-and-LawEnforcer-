# Dynamics tests T1–T4 of the 25 September diagnosis: one-page summary (25 September 2026)

Protocols with results: `RESULTS_2026-09-25_T1_topology_check.md`, `…_T2_planck_orientation.md`,
`…_T3A_principles_for_n.md`, `…_T3B_zero_parameter_testM.md`, `…_T4_testM_robustness.md`. Index:
`notes/dynamics_tests_2026-09-25/README.md`. Every protocol was frozen by sha256 before its runs. Deviations are
recorded in each file: implementation fixes between run 1 and run 2 in T1, T3A and T4; no frozen text was edited.

## Verdicts

| test | verdict | the numbers |
|---|---|---|
| **T1 (a)** class-weighted lock | **CORRECTED**: the proof's first step is wrong, the result stands | Cross term ∇^A D_F: D_F must be *parallel*, not "[A_μ, D_F] = 0". With a constant D_F in the W_B gauge the class formula misses by 0.5–5 %; the winding (parallel) configuration agrees to 7 × 10⁻¹⁴. All 720 completely monotone rows lock. On S¹ × ℝ³, any non-increasing cutoff suffices |
| **T1 (b)** charge bit and W_B | **CONFIRMED** | 2016 SU(4)-breaking classes, 84 with a Higgs zero mode, 0 separations. W_B is unique up to conjugation and the centre. 52 non-abelian Higgs pairs, all with central SU(2)_R parts |
| **T1 (c)** orbifold lift | **CONFIRMED** | 270 involutions, 0 refutations. The only exceptions break SU(2)_L |
| **T2** Planck-critical orientation | **MISALIGNED**; **DOWN-LIGHT**. The vacuum structure is not supplied | From zero at M̄_Pl: λ_T = −0.088 (triplet direction unbounded); ρ = −0.009 (one-sidedness needs c_T > 0.332, beyond the EFT edge 0.298); π2R = +0.126 (h_u heavier) |
| **T3 stage A** principles for n | (i-a) FIXES n_k = 15/22; (i-b) FIXES by condition; (ii) **SILENT**; (iii) FIXES n_bτ = 2.356 ± 0.339 | Hodge: holds on the vacuum algebra, with or without the Majorana block, except when a Yukawa vanishes or *both* quark–lepton pairs are degenerate. K-A2 FAIL as frozen (77 against 49). The control misread DS: their own §4.1 algebra gives the rule the implementation finds, point by point |
| **T3 stage B** zero-parameter Test M | B-ia, B-ib **INCONCLUSIVE**: the central point violates the model's own consistency, with λ_s(m_R) < 0. B-iii **INCONCLUSIVE (Δ_th(M_h) = 9.97 GeV > 5, from the principle's own band)** | B-ia: M_t = 184.0, M_h = 153.3 GeV. B-ib: 184.3, 154.1. B-iii: 162.84 and 100.39 (consistent); the misses 9.7 and 24.8 GeV exceed even the inflated bounds 5.0 and 10.2 |
| **T4** Test M robustness | **FAIL** | k_tr = M_Pl with full running and one-loop matching gives M_t = 174.24 GeV, Δ_th = 0.80 (W12a), and 3 of 16 variants excluded (cap met exactly). The deviation is 1.67 against a bound of 1.38. At M̄_Pl the improved treatment gives 173.57 (Test M 173.53) |

## What changed in the diagnosis, hypothesis by hypothesis

- **H1, Pauli democracy: confirmed and extended.**
  - T1 confirms the class-by-class lock, with a corrected proof and a weaker cutoff condition on S¹ × ℝ³.
  - T2 finds the same bias in the running. From Planck-zero data, the orientation and the doublet ordering are
    decided by fermion boxes alone: the Majorana box gives β > 0 (spread preferred), the Majorana–Dirac box gives
    π2R > 0 (down-type light). The gauge boxes make the triplet and the X_L–X_R directions negative. So criticality
    inherits the fermion-induced democracy through the RGEs.
- **H1, compositeness overshoot:** not tested directly.
- **H2, "shape from axioms": corrected.**
  - The Hodge condition holds on the reading-A vacuum algebra *with* the Majorana block, which answers the case DS left
    open.
  - But it forbids only a *simultaneous* quark–lepton degeneracy of both sectors. Since y_τ ≠ y_b at m_R, it does
    **not** forbid n = 1 and does not force the 126 admixture. `DIAGNOSIS.md` §3 and bottom line 5 overstate it.
  - With the full PS algebra it holds only at the SU(4)-symmetric point (n = 1, y_τ = y_b), without the Majorana
    block.
  - The first-order equalizer jumps only at r = 0. No finite-geometry condition fixes n.
- **H2, "magnitudes from Planck criticality": weakened.**
  - Test M's pass rests on k_tr = M̄_Pl. The pre-registered principled scale, M_Pl, moves M_t by +0.71 GeV to a FAIL.
    The improved thresholds are not the issue: +0.04 GeV at M̄_Pl.
  - No candidate principle fixes n usefully:
    - the AS fixed-point ratios (n ≈ 0.64–0.68, f²/y_t² ≈ 1; for B-ia an RG-invariant ray) halve the Majorana Yukawa,
      so λ_s runs negative from its Planck zero and the model has no ν_R vacuum;
    - b–τ with a common admixture gives M_t = 162.8, M_h = 100.4 GeV at n = 2.36: y_τ/y_b and M_h cannot share one admixture.
- **H2, "vacuum structure needs a bosonic tree-level sector": confirmed, sharpened.**
  - Criticality cannot supply it. The sector needs boundary data of its own in three places:
    - λ_T > 0 for the triplet;
    - an X_L–X_R coupling ρ > 2λ₀ − c_T, or D-parity breaking;
    - the sign of the doublet splitting.
  - With λ_T > 0 given, orientation alone needs c_T ≈ β_rad = 0.19, about one tenth of the spectral value (T2's
    stabilised scan).
  - T4.T shows that the window must be re-evaluated at the k_tr used: at M_Pl, β_rad ≈ 0.26–0.28.
- **H3, the topology review:** (a) corrected (the statement holds for parallel D_F), (b) and (c) confirmed.
- **The calibration: confirmed, sharply.**
  - The choice between M̄_Pl and M_Pl moves Test M's M_t by 0.5–0.7 GeV, as much as the experimental 2σ
    (0.58 GeV). M_t near the critical line discriminates only once k_tr is fixed by something other than M_t.

## Not run

T5, the constrained theory, was not run.
- Its first step was to impose Hodge duality if T3(a) found it compatible. T3(a) finds it compatible but non-selective
  (open), so it adds no constraint on the shape beyond D5.
- Minimising the spectral action on the D5-allowed set is the Schur-convex functional that the lock theorem already
  closes.

## Next step

1. **Fix k_tr without using M_t.** For example, the fixed-point transition scale for this matter content from an
   asymptotic-safety computation, pre-registered. Otherwise M_t cannot test the construction.
2. **Declare the bosonic vacuum data as inputs and test them.** The data are λ_T(k_tr) > 0, the D-parity-breaking
   scale or ρ, and the doublet splitting. Rerun J/LR with T2's radiative quartics at the chosen k_tr, with the window
   (β, 2λ₀) recomputed there.
3. **Use observables that criticality does not fix.** For example m_R and the neutrino sector. n now needs an up-type
   admixture distinct from the down-type one (common-admixture b–τ puts M_h near 100 GeV).
4. **Author's decision:** insert T1's propositions (`notes/dynamics_tests_2026-09-25/T1_restatement_insert.tex`) and
   the correction of `restatement.tex` l.1733–1735 into the restatement paper. Correct `DIAGNOSIS.md` §3's Hodge
   reading (done in the addendum there).
