# Scoping XI: non-conformal curvature couplings (26 November 2026)

*Unrefereed scoping, single agent. Brief frozen before any computation: `BRIEF_XI.txt`. Scripts and
outputs in `working/` (py -3.11, one thread). Nothing outside this folder edited; nothing committed. Labels: [C]
computed here, [R] record file:line (DISPOSITIONS take precedence), [H] hypothesis, [E] estimate, [L] literature (from
memory unless marked fetched). N = spectral_route_2026-09/notes.*

## 0. Short answer

- **Source of xi = 1/6:** only the spectral action (TC SCOPING l.116, l.383-384; CCM eq. 3.41), now closed as the
  dynamics. Nothing else on the record fixes xi; it is an uncounted default.
- **Induced gravity** [C]: Mbar^2 > 0 iff 120(1-6 xi_Delta) + 120(1-6 xi_Sigma) + 8(1-6 xi_Phi) + 12(1-6 xi_X) > 36;
  common xi < 0.144; M_* = 2-3 Mbar for common xi in [-0.008, 0.076]. Sigma and the decuplets carry the weight. **Scheme:**
  uniform heat-kernel cutoff with ghosts; the sign at 1/6 flips in other cutoff readings (threshold 0.17-0.22), and in
  dimensional regularisation there is no condition at all.
- **Running** [C]: xi = 1/6 is a one-loop fixed point; in H_b's couplings the strong norm sector attenuates the common
  deviation to ~0.06 between Lambda_b and m_R (Delta, Sigma, sextet pulled to 1/6), Phi barely moves: a zero start at
  Lambda_b gives xi(m_R) = Delta 0.156, Phi 0.087, Sigma 0.147. The first e-fold is non-perturbative; above Lambda_b
  (pole at 1.85e15) nothing connects to M_*.
- **Inflation** [C]: xi_eff = 0.711 xi_Phi + 0.289 xi_Sigma - (K/2B) xi_Delta - 0.0086 + 0.0077-weighted heavy-scalar
  threshold. At the adopted point (M_h 125.347 GeV) survival needs xi_eff >= -0.0132 (record: -0.0398): Delta <= 0.144,
  or Phi >= 0.204, or the doublets >= 0.193, or a common xi(m_R) <= 0.018.
- **Joint:** at m_R a common near-minimal xi satisfies both (survival by 0.04 GeV in M_h). But a minimal or AS start at
  Lambda_b runs to xi_eff = -0.090 (-0.039 to -0.076 for lower starts): more tachyonic; needs M_h >= 125.74 GeV; fails at
  the fixed-order matching, undecided at the RG-improved one. Parameter-free in xi, but a worse case, not a rescue (K3).
- **R5:** count unchanged; if anything xi is an uncounted declared item.

## 1. Where xi = 1/6 comes from (task 1)

- The record's only source is the spectral action [R]: N/topology_cosmology_2026-09-29/SCOPING.md l.116 ("Every scalar of
  the spectral action is conformally coupled (xi = 1/6)"), l.117 (the Higgs gets 2H^2), l.383-384 (CCM hep-th/0610241
  eq. 3.41, xi_0 = 1/12 in the (1/2)|DH|^2 normalisation, i.e. conformal). Every later use cites this: PROTOCOL_VC l.19
  ("TC l.116-117, l.383-385"), Check VC NOTE l.29, l.196, l.228; Check IH NOTE l.11, l.250-251 ("The cause is the
  record's conformal coupling ... attributed to the spectral action"); premise inventory NOTE l.237; big.tex l.2793,
  l.4108-4109 ("that the record gives every scalar, and attributes to the spectral action"), l.5544.
- The spectral action is no longer the record's dynamics (closed four ways: dynamics-options 13 Oct; spectral-action
  audit 30 Oct) [R, memory index]. So xi = 1/6 is a default without a source.
- Nothing else in the record fixes xi [R, search of notes/*.md and big.tex]:
  - B3 ("no mass terms", classical scale invariance; big.tex l.2360, l.2621, l.4011) is global scale invariance; xi is
    dimensionless and allowed for any value. Only LOCAL Weyl invariance of the scalar action would force 1/6 [L], and
    the record has no Weyl-invariant gravity sector (big.tex l.844 concerns unimodular gravity's graviton block).
  - QG EFT statement REPORT.txt l.466-467 (A5): "Non-minimal couplings xi R |phi|^2 are dimension four and allowed.
    Harmless for xi of order one" (flat-space Lambda_b physics; Mbar/xi reaches Lambda_b only at xi = 1600). (The task
    statement's "3-30 GeV per unit coefficient" is A6, l.468-469, about dimension-six Planck operators c', not xi.)
  - QG boundary scoping NOTE l.62-65: asymptotic safety's fixed-point xi is tiny (xi_* <~ 1e-3, Wetterich 1911.06100 [L,
    as quoted]) and xi is irrelevant at the Gaussian-matter fixed point with fermions (Oda-Yamada 1510.03734 [L]).
  - QG bundle scoping (large xi phi^2 R, agravity sign conventions, l.347, l.659) and Test QG-I (l.75: agravity's
    conformal value is -1/6 in its sign): closed or model-building; they do not fix a small xi.
  - Dark-matter scoping l.742: xi_S "conformal or minimal" is declared there.
  - GL-I (gl_mechanisms NOTE l.281, l.333, l.860): D5's survival bound H < 0.9-1.4e13 GeV is computed AT xi = 1/6.
- So xi is not on the R5 ledger (it was treated as derived), and every curvature-dependent result of the record
  (TC's 2H^2, GL-I, VC-H, IH, IH-R, the riders) is conditional on it.

## 2. Induced gravity with per-multiplet xi_i (task 2) [C, `working/xi_ig.py`, `xi_ig_output.txt`]

- Formula (TD's): Mbar^2 = Lambda^2 N_eff / (96 pi^2), N_eff = sum_i n_i (1 - 6 xi_i) + N_W - 4 N_V, with the H_b content
  from the engine [C, `xi_probe.json`]: Delta_R 60, Delta_L 60, Phi 8, Sigma 120, sextet 12 real (260); N_W = 48 Weyl,
  N_V = 21; fermions + vectors give 48 - 84 = -36.
- Region Mbar^2 > 0: the half-space 120 (1 - 6 xi_Delta) + 8 (1 - 6 xi_Phi) + 120 (1 - 6 xi_Sigma) + 12 (1 - 6 xi_X) > 36
  (xi_L = xi_R by parity). Weights d N_eff / d xi_i = -360 (Delta_R + Delta_L), -720 (Sigma), -72 (sextet), -48 (Phi):
  **Sigma and the decuplets dominate equally (120 real each); Phi and the sextet are irrelevant.**
  - common xi: xi < 0.1436 (260), 0.1425 (248);
  - Sigma alone at 0 (others 1/6): N_eff = 84, M_* = 3.36 Mbar; the decuplets alone at 0: the same; Phi alone or the
    sextet alone at 0: still negative (-28, -24).
- Cutoff: M_* = Mbar sqrt(96 pi^2 / N_eff): 2.06 Mbar (5.0e18 GeV) at common xi = 0 or 1e-3 (N_eff 224 / 222);
  2.55 Mbar at 0.05; 3.7 Mbar at 0.10; 13 Mbar at 0.14. **"M_* = 2-3 Mbar" needs N_eff in [105, 237], i.e. common xi in
  [-0.008, 0.076].**
- **Scheme (per the TD referee's SF-TD-2, relayed by the coordinator): everything above is the uniform proper-time /
  heat-kernel cutoff, one cutoff for all species, Feynman-gauge vectors with their two ghosts: weights 1 (real scalar at
  xi = 0) : 1 (Weyl) : -4 (vector).** The sign at xi = 1/6 is as scheme-dependent as the size [C, xi_ig.py s.2]:

  | scheme reading | w_Weyl | w_V | N_eff at xi = 1/6 | common-xi threshold | M_* at xi = 0 |
  |---|---|---|---|---|---|
  | heat kernel, ghosts (TD, used here) | 1 | -4 | -36 | 0.1436 | 2.06 Mbar |
  | vectors without ghosts (4/6 - 1 per vector) | 1 | -2 | +6 | 0.1705 (> 1/6) | 1.89 Mbar |
  | two physical polarisations as minimal scalars | 1 | +2 | +90 | 0.2244 | 1.65 Mbar |
  | fermions counted Dirac-like (2 per Weyl), ghosts | 2 | -4 | +12 | 0.1744 | 1.87 Mbar |
  | dimensional regularisation | - | - | no Lambda^2 term | none | not induced |

  The vector coefficient is the known ambiguous one (contact terms, gauge dependence; Kabat-type issues [L]). So "xi =
  1/6 gives the wrong sign" holds only in the ghost-including uniform-cutoff reading; in DR the quadratic piece is absent,
  Mbar is a renormalised input, and there is no condition on xi at all. What survives every cutoff reading: N_eff
  grows as xi falls (d N_eff/d xi = -1560 for a common xi), and at xi ~ 0 the content gives M_* ~ 1.6-2.1 Mbar.
- Further caveats [L, standard]: (i) with species-dependent regulators even the relative weights change; (ii) graviton + ghost loops omitted (gauge-dependent a_1, O(10) in N_eff units against
  224, so <~ 5 % in M_*) [E]; (iii) the scalar content must be weakly coupled up to M_*: TD found lambda_N(Lambda_b) <~
  0.036 needed, outside the benchmark's 0.3-3; with lambda_N = 1 at Lambda_b the scalar sector's one-loop pole is at
  1.85e15 GeV and xi_i(M_*) is not connected to xi_i(Lambda_b) by any computable running (s.3).

## 3. Running of xi_i (task 3) [C, `working/xi_run.py`, `xi_run_output.txt`, `out/xi_run.json`; `xi_smcheck.py`]

- Formula [L, standard: (xi - 1/6) R renormalises like a scalar mass matrix at one loop; Buchbinder-Odintsov-Shapiro;
  Markkanen-Nurmi-Rajantie-Stopyra 2018 for the SM; from memory, not fetched]. Real canonical scalars, V = (1/24) lam phi^4,
  two-component fermions with mass matrix Y^a phi_a:
  16 pi^2 d(xi - 1/6)_ab/dt = lam_abef (xi - 1/6)_ef + [2 Re tr(Y^a+ Y^a) - 6 sum_G g_G^2 C2_G(a)] (xi - 1/6)_ab.
  So xi = 1/6 (all scalars) is a one-loop fixed point; any other value runs.
  - Check on the SM [C, xi_smcheck]: the same contraction code gives 12 lam + 6 y_t^2 - 9/2 g^2 - 3/2 g'^2 to 2e-8
    (an identity check of normalisations, not an independent derivation of the gauge term).
  - Per multiplet: 16 pi^2 d delta_i/dt = sum_j Ahat_ij delta_j + D_i delta_i, Ahat_ij = (1/n_i) sum_{a in i, e in j}
    lam_aaee from the engine's 214 invariants (2 [Hess V(e_a)]_ee), D_i = 2 Y2_i - 6 sum g^2 C2; Casimirs from the
    engine's generators (R: 4.5, 2; Phi: 3/4, 3/4; Sigma: 4, 3/4, 3/4; sextet: 2.5 - standard).
  - Controls [C]: the norm invariant (|p_A|^2)^2/4 gives Ahat = 2 (n_j + 2 delta_ij) to 1.2e-12; isotropy of sum_e
    lam_abee inside each block to 3e-3 (Phi, the PQ-type 2 x 2 structure is that small) or better; parity rows mirror.
- Couplings: H_b's own trajectory (inf_rc: S2H_H_b boundary, lambda_N = 1 at Lambda_b = 1.375e15, run to m_R).
  - At Lambda_b the matrix has one eigenvalue 477 (the norm mode: all blocks' (xi - 1/6) together; 477/16 pi^2 = 3 per
    e-fold) and four of -8.6 to +0.1; at m_R 37.6 and four of -17 to -0.4 (gauge terms dominate the differences).
  - Propagator Lambda_b -> m_R (delta(m_R) = P delta(Lambda_b)), rows R L P S X:
    ```
    R [ 1.020 -0.324 -0.018 -0.562 -0.053]     the norm mode is attenuated to ~0.06;
    L [-0.324  1.020 -0.018 -0.562 -0.053]     the block differences grow by up to ~1.3;
    P [-0.132 -0.132  1.002 -0.239 -0.022]     Phi is barely self-coupled (Ahat_PP 0.5-6),
    S [-0.279 -0.279 -0.017  0.743 -0.048]     so its deviation from 1/6 survives.
    X [-0.260 -0.260 -0.015 -0.470  1.050]
    ```
  - Starts at Lambda_b, common: xi_i(Lambda_b) = 0 -> xi(m_R) = Delta 0.156, Phi 0.087, Sigma 0.147, sextet 0.159;
    1e-3 -> the same to 5e-4; 1/6 -> 1/6 (fixed point). **Running down, 1/6 is strongly attractive for the multiplets in
    the norm sector (Delta, Sigma, sextet), not for Phi.**
- How far to trust it: at Lambda_b the norm mode's expansion parameter is 477/16 pi^2 ~ 3, so the first ~0.5-1 e-fold
  below Lambda_b is not perturbative; the attenuation there is a one-loop extrapolation. Starting the one-loop running
  lower (pretending the start sits at 8.3e14, 5.1e14, 1.9e14 GeV) gives xi(m_R) for a zero start of Delta 0.131 / 0.107 /
  0.061, Phi 0.075 / 0.062 / 0.037 (xi_combine). The direction (Delta and Sigma pulled toward 1/6 faster than Phi) holds
  in every range; the size is not controlled. In the strong reading (lambda_N -> infinity at Lambda_b) one-loop says the
  norm-mode deviation is erased entirely [H].
- Above Lambda_b: not computable. The one-loop pole is at ~1.85e15 (TD), 0.3 e-fold above Lambda_b, so xi_i(M_* ~ 5e18)
  is not connected to xi_i(Lambda_b) in the benchmark. Only TD's small-lambda_N variant (lambda_N(Lambda_b) <~ 0.036) runs
  perturbatively from M_*; there the quartic part is ~30 times weaker and the gauge terms (D_i ~ -5 to -12) make
  (xi - 1/6) GROW downward by ~exp(12 x 8.2 / 16 pi^2) ~ 1.9 for Delta over 8.2 e-folds [E, not computed with the engine].
- Below m_R: the light doublet's xi runs with the SM one-loop formula inside Check IH's machinery (as before).

## 4. The inflation side with xi != 1/6 (task 4) [C, `working/xi_resp.py`, `xi_resp_output.txt`; `xi_sm*.py`]

- Linear response on X at H_b, x = 1, convention H, aligned vacuum (s0 2.98213, K/2B 1.204925: the rider's, exactly).
  Light doublet: 71.1 % Phi, 28.9 % Sigma's colour singlet (weights from its eigenvector).
  - Controls [C]: uniform xi = 1/6 tree gives -0.0341542 (rider's direct -0.0341572); the vector+fermion threshold by
    response -0.0086473 (rider's -0.0086442); a non-uniform assignment (Delta 0.1, Phi 0.2, Sigma 0.05) by Check IH's
    direct method +0.0361104 vs the linear formula +0.0361104.
  - **Result:** xi_eff = 0.7107 xi_Phi + 0.2893 xi_Sigma - (K/2B) xi_Delta + 0 xi_L + delta_thr(vector, fermion)
    + sum_i tau_i (xi_i - 1/6), with tau = Delta_R +0.0020, Delta_L -0.0018, Phi +0.0016, Sigma +0.0052, sextet +0.0006
    (sum 0.0077: all xi_i = 0 adds only -0.0013; Check IH's "order 1e-3" estimate holds). The sextet and Delta_L enter
    only through the small threshold. Central: K/2B = 1.18672 (two loops [TL]), delta_thr = -0.00864; at all 1/6 this
    reproduces the rider's -0.03977.
- Requirement (SM side, Check IH's ih_sm_lib, way-(ii) profiles, x = 1) [C, xi_sm.py, xi_sm2.py]:

  | matched M_h (GeV) | 125.035 | 125.20 | **125.347** | 125.50 | 125.60 |
  |---|---|---|---|---|---|
  | xi_req(m_R) for H_max = H_K1 | +0.0029 | -0.0038 | **-0.0132** | -0.0300 | -0.0480 |

  M_h,req: 125.12 at xi 0, 125.22 at -0.005, 125.30 at -0.0099, 125.71 / 125.74 / 125.76 / 125.81 at -0.08 / -0.09 / -0.10 / -0.12.
  Control: H_max(-0.04, 125.347) = 0.659 H_K1 (rider: 0.661 at -0.0398). For xi_eff >= +0.005 the classical H_cl leaves
  the grid and H_max grows fast (10 H_K1 at +0.02).
- (a) **At the adopted point (M_h 125.347) the history survives iff xi_eff(m_R) >= -0.0132**, against the record's
  -0.0398: a shift of +0.0266.
- (b) Which xi_i give it, at m_R, one set at a time (others 1/6) [C, xi_combine]:

  | moved at m_R | slope d xi_eff/d xi | survives iff |
  |---|---|---|
  | Delta_R = Delta_L | -1.186 | xi_Delta <= 0.144 (-13 %) |
  | Phi | +0.712 | xi_Phi >= 0.204 (+22 %) |
  | Sigma | +0.295 | xi_Sigma >= 0.257 (+54 %) |
  | Phi and Sigma | +1.007 | xi_doublets >= 0.193 (+16 %) |
  | Delta and Sigma | -0.892 | <= 0.137 (-18 %) |
  | all, common xi | -0.179 | **xi <= 0.018** |

  So "above 1/6" is true only for the doublet-carrying multiplets; the decuplet wants BELOW 1/6, and a common xi wants
  near-minimal: at common xi(m_R) = 0, xi_eff = -0.0099 and the history needs M_h >= 125.30 GeV, passing at 125.347 by
  0.04 GeV (thin). The common-xi result does not depend on K/2B (the tree part is xi (1 - K/2B) -> 0).

## 5. The joint question (task 5) [C + E]

- **At the level of values at m_R there is no tension, there is a relation:** a common xi(m_R) in [0, 0.018] (or any
  set with xi_Delta and xi_Sigma low and xi_Phi not lower than them) gives survival at M_h 125.347 AND, read as UV values,
  Mbar^2 > 0 with M_* = 2.06-2.2 Mbar (heat-kernel-with-ghosts scheme; in the other cutoff schemes too, s.2). The task
  statement's "inflation wants xi above 1/6" is an artefact of moving the doublets alone.
- **But the values that matter for induced gravity are UV values, and the benchmark's running does not carry a low xi
  down to m_R.** With xi_i(Lambda_b) = 0 (minimal) or 1e-3 (AS) for every multiplet, the one-loop running gives a definite
  xi(m_R) = (Delta 0.156, Phi 0.087, Sigma 0.147) and **xi_eff = -0.0897** (-0.0894 for 1e-3): MORE tachyonic than the
  record's -0.0398, because the strong norm sector pulls the decuplet back to 1/6 while Phi stays low (d xi_eff / d xi_i
  at Lambda_b: Delta_R -1.39, Delta_L +0.21, Phi +0.73, Sigma +0.72, sextet +0.03).
  - With the one-loop running trusted only from lower starts (8.3e14 / 5.1e14 / 1.9e14 GeV): xi_eff = -0.076 / -0.063 /
    -0.039. Every range gives xi_eff <= the record's value.
  - At M_h 125.347 that is 0.46 H_K1 (fails; the record's xi gives 0.66). It needs a matched M_h >= 125.74 GeV (125.71-
    125.74 over the ranges), against the fixed-order 125.35 (fails by 0.39 GeV, record margin -0.21) and the RG-improved
    125.50 / 126.07 / 126.30 at k = 1/2, 1, 2 (fail / pass by ~0.3 / pass by ~0.55; their own xi_eff were not recomputed
    here).
  - **So with a minimal or AS start the survival becomes a parameter-free statement in the xi sector - and it is a
    worse case, not a rescue: it fails at the fixed-order matching and stays undecided at the RG-improved one (K3: NOT A
    CHECK at the record's precision).** Its inputs are still the hard items (lambda_N sets the attenuation; B through
    K/2B; the strongly coupled first e-fold).
  - A start at Lambda_b that rescues: Phi alone raised, xi_Phi(Lambda_b) >= 0.105 with the others at 0 (0.203 with the
    others at 1/6); or a start giving a common xi(m_R) = 0, which needs xi(Lambda_b) ~ -1.6 (Delta, Sigma), -0.9 (Phi)
    with the full running (-0.09 to -0.55 for the lower starts). Both are new declared numbers.
- Connecting to induced gravity: xi(M_*) is not connected to xi(Lambda_b) in the benchmark (pole at 1.85e15). Only by
  assuming xi_i(Lambda_b) = xi_i(M_*) (no running across the unknown completion) does the joint question become the one
  above, and its answer is: induced gravity (needs common xi <~ 0.14, scheme-dependent) and a minimal start are
  compatible; survival is then worse. TD's small-lambda_N variant, which could run from M_*, is not the benchmark (its
  lambda_N is outside the band; D5's order and M_WR there are not computed) [R: TD (c)].
- Label: **neither TENSION-REAL (K1) nor RELATION (K2): K3, a consistent region exists at m_R but no single UV statement
  delivers it through the benchmark's running; the natural UV statements (minimal, AS) make the inflation margin worse.**

## 6. R5 accounting (task 6)

- xi = 1/6 was never counted (it was read as derived from the spectral action, s.1). With the spectral action closed it
  is an uncounted default; honest bookkeeping makes "the curvature couplings" a declared item (or a declared premise)
  whatever value is chosen. This does not lower the count; if anything it exposes one uncounted item [A].
- "xi_i = 0 at the induced-gravity scale" would replace that default by another default (minimal coupling), add the
  induced-gravity reading (Mbar from the content: G_N is not a counted item; the cutoff is regulator-dependent; it
  needs a small-lambda_N content that is not the benchmark), and - through the running - make the inflation margin worse
  rather than better. Removed: nothing. Added: at least the premise, and (for survival) either the RG-improved matching
  or a rescue (small-field inflaton, a raised xi_Phi). **Count unchanged.**
- Nothing found here fixes xi_i from the construction. The only principled candidates on the record (spectral action:
  closed; AS fixed point xi_* <~ 1e-3: model-dependent, as quoted; local Weyl invariance: not a premise) give 1/6 or ~0,
  and the benchmark's own running maps both near 1/6 for the decuplets.

## 7. Predictions (BRIEF_XI) scored

| | Prediction | Outcome |
|---|---|---|
| P1 | single source = spectral action; nothing else fixes xi; not on R5 (85 %) | held |
| P2 | common threshold 0.143; half-space; Sigma alone suffices (85 %) | held (0.1436; Sigma alone or the decuplets alone suffice); but the sign is scheme-dependent (s.2, per SF-TD-2) |
| P3 | (xi - 1/6) shrink running down, factors 0.3-0.9, unequal; M_* -> Lambda_b undefined (75 %) | held in kind; the norm mode shrinks far more (to ~0.06), the differences grow slightly (up to ~1.3), Phi barely moves |
| P4 | tree xi_eff = sum w_b xi_b - (K/2B) xi_R; common xi -> -0.19 xi; scalar threshold 0.005-0.03 (70 %) | tree held exactly (weights 0.711/0.289); scalar threshold smaller than predicted (0.0013 at all xi = 0) |
| P5 | at common xi(m_R) = 0 survives at 125.35 (60 %) | held, by 0.04 GeV in M_h |
| P6 | joint region exists at m_R; the 20 % rescue a corner (60 %) | held |
| P7 | running from 0 or 1e-3 leaves xi(m_R) non-uniform; K3 (65 %) | held, with a sign I did not predict: the running makes xi_eff more negative (-0.090) |
| P8 | nothing lowers the count (95 %) | held |

## 8. Limits and not done

- Unrefereed. One point (H_b), one matching scale (x = 1), one loop for xi's running and for the response (K/2B scaled
  to the two-loop value for the central reading); the RG-improved IH-R cases were not recomputed with the new xi_eff.
- The running near Lambda_b is non-perturbative (expansion parameter ~3); above Lambda_b nothing is computable.
- Block-averaged xi: the PQ-type 2 x 2 structures of Phi, Sigma and the sextet (generated at the 3e-3 level) were
  dropped; the induced-gravity a_1 coefficients, the graviton loop and the regulator are as in s.2.
- VC-T (thermal survival), GL-I's D5 survival with xi_Delta != 1/6 (a lower xi_Delta weakens the Hubble mass on s, so
  D5's own survival can only improve [A]) and the small-lambda_N variant were not computed.
- Files: working/xi_probe.py (content), xi_ig.py, xi_run.py, xi_smcheck.py, xi_resp.py, xi_sm.py, xi_sm2.py,
  xi_combine.py, their *_output.txt and out/*.json. xi_resp.py read the rider's H_b Hessian bilinears from a local copy
  (working/cache/H_b, deleted afterwards to save 175 MB; re-copy G_x1_e55db964cad1a692.npy from the rider's
  inflation/cache/H_b to re-run).
- The SM side reuses Check IH's way-(ii) profile family with central M_t, alpha_s; for xi_eff >= +0.005 the bound is
  no longer the classical one (H_cl off the grid).
