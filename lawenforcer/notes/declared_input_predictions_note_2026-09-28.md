# Test DIP: what does the declared-input construction still predict? -- frozen protocol (28 September 2026)

*Written at the author's request ("let's do the declared-input predictions"; brief: commit to the declared-input
version, take the vacuum bit and the couplings as inputs, and look for predictions that survive, such as relations
among the heavy Majorana-sector masses). Scoped the same day in NOTES (inventory.txt, theory.txt, loopholes.txt,
design.txt and their scripts). Reviewed before freezing by two independent referees (NOTES/referee_physics.txt,
NOTES/referee_protocol.txt); their fixes and the orchestrator's decisions OD1-OD8 are applied here (fix log
NOTES/fix_log_v2.txt), followed by an independent verification (NOTES/verify_v2.txt, fixes P1-P17) and the orchestrator's
replacement of the B4 hadronic estimate (NOTES/orch_b4_direct.py; sec. 9). Frozen before any run. Everything above the marker line is frozen; results are appended below it,
deviations are recorded there, and the verdict under the frozen rules is reported first.*

## 0. Purpose, rules and inputs

### 0.0 Conventions

- Paths are relative to the repository root. SR = spectral_route_2026-09/, RS = restatement_paper/restatement.tex,
  RA = SR/paper_reading_A/, NOTES = SR/notes/declared_predictions_2026-09-28/.
- "(repo: file)" = a number read from that file or printed by a script in NOTES. "(web: source)" = checked on
  28 September 2026 against the named abstract or journal record. "(from memory; to be checked)" = not verified.
- Units: GeV unless stated; light-neutrino masses in eV. "~" marks an estimate.

### 0.1 The question and the honest scope

- The question. Once the declared inputs of RS (conclusion, "What is declared", items (i)-(vii)) are fixed or fitted,
  which consequences of the construction survive, which of them are specific to the construction rather than generic
  to any Pati-Salam (PS), left-right (LR) or seesaw model with the same fields, and do they survive current data?
- What scoping found (NOTES, all three notes agree on points 1-3 and disagree on point 4):
  1. D5 (Assumption ass:vacuum, RS l.1849) fixes the gauge DIRECTION of the Majorana condensate, all families on one
     product line (RS rem:families, l.1726), not the family matrix F. The three heavy Majorana masses are free. There
     is no relation among them in the declared-input version (inventory 1.14, 3(c); theory C3; loopholes 0).
  2. "No 120" is a one-family statement; for N_f >= 2 the J-real menu contains 120-type channels with antisymmetric
     family matrices (RA sec6_dirac.tex "Family structure"; NOTES/inv_family_menu_check_run1_output.txt K2-K4: two-family
     dimension 1056 = 272*3 + 240). The Dirac Yukawas are general complex matrices. No Spin(10) tie between the
     (15,2,2) and (10,1,3) couplings is supplied by any source (inventory 3(b)).
  3. With parity adopted, m_R = 4.518e13 GeV follows from SM gauge data alone (zero surplus), and the heavy-vector
     mass ratios follow from group theory. Both are generic to LR-symmetric PS (theory C1, C5; loopholes C1).
  4. Disagreement. loopholes.txt (6.1) finds no item that is forced, specific and testable. theory.txt (C6) finds
     one: exact baryon number from the global U(1) that unimodularity removes from the gauge group, which forbids
     proton decay and n-nbar although the menu contains diquark and leptoquark scalars. The two notes use different
     readings of "couplings as inputs" (NCG-structure couplings versus an arbitrary PS-invariant potential). This
     protocol declares the reading as a framework choice (sec. 1.2), evaluates both readings, prints both labels,
     certifies the symmetry (check S1) and its specificity (check S2).
- Honest scope. No forced, construction-specific, testable POSITIVE prediction is expected. The requested "relations
  among heavy Majorana masses" exist only
  (a) under an added Dirac texture (card T0, sec. 5.1), where the heavy spectrum is fixed by light data;
  (b) under declared type-II dominance with parity (card T2, sec. 5.2): M_Ni proportional to m_i and heavy mixing equal
      to the PMNS matrix (exactly only if the charged-lepton mass matrix is Hermitian; otherwise up to the left-right
      charged-lepton misalignment, NOT-ASSESSED, D11), an LR-generic relation;
  (c) under spectral a4 relations that the brief drops (recorded, OUTSIDE-BRIEF, sec. 3 A8).
  The heavy Majorana-sector scalar masses obey one quartic-independent sum rule in C0 (A6), expected PS-GENERIC.
  DIP is therefore designed as the most informative test available:
  - Part A certifies the structural consequences with a class and a check each;
  - Part B scores every data-exposed item against named data, and supplies a re-scorable kill list (sec. 8.4);
  - the decisive question with teeth is whether exact baryon number, specifically its Delta B = 1 part (no proton
    decay, item A4p), is a forced, construction-specific, testable, discriminating null prediction (items A4, B4);
  - cards T0 and T2 are the two conditional settings in which the heavy Majorana masses are related.
  The expected overall label is PREDICTIVE-NULL, qualified NCG-SHARED (the survivor is a property of the
  noncommutative-geometry form, shared with the Chamseddine-Connes-van Suijlekom (CCvS) spectral PS model, not of the
  fibre), printed next to the reading-G label ACCOMMODATING (flag READING-DEPENDENT). That pair is informative and
  cannot be spun: it says the declared-input construction makes no positive low-energy prediction, and its one null
  prediction rests on reading the declared couplings as the coefficients of the construction's own action.
- theory.txt's second survivor (theta-bar = 0 from the fibre's parity, no axion) needs an exact PQ phase with three
  families and real Phi-Sigma mixings. D1 argues that the PQ phase is broken by independent Y_u, Y_d; D3 (derived at
  the editing stage) argues that even with an exact PQ phase the parity-allowed complex Phi-Sigma mixing induced by
  <Delta_R> gives theta-bar = O(1) at tree level. This protocol therefore expects that item NOT FORCED; S1(i) and S3
  decide.

### 0.2 What is established and not re-tested

- Structure (theorems; RS main theorem and secs. 4-6): PS type from the (6,4) DeWitt inertia; only the compact part is
  gaugeable (prop:unitary); one chiral 16 per family (prop:sixteen); hypercharges (prop:hypercharge); KO-6 real
  structure (prop:real); the finite algebra of CCvS under premises D1-D4 (thm:reconstruction); a pure vacuum leaves
  exactly the SM (thm:sm, cor:pure-sm); the Lorentzian datum (J_-, gamma_F) with D_F = chi_+ D_L (prop:lorentzian).
- The one-family KO-6 menu Sym^2(16) = (1,2,2) + (15,2,2) + 2(6,1,1) + (10bar,1,3) + (10,3,1), real dimension 272
  (RA thm:menu; RA appA A.4). The menu of the repaired Lorentzian datum (J_-, gamma_F) equals gamma_F x (Euclidean
  menu) (SR/RESULTS_2026-09-26_reading_A_lorentzian_repair.md, claim (c), l.53).
- D5 and its equivalent forms, its technical naturalness and the common product line (RS thm:commutant, cor:equivalent,
  prop:dressing, cor:onebit, rem:families). The lock theorem (why D5 is declared; RS thm:lock, thm:lockcurved).
- Covariance of inner fluctuations. Inner fluctuations without the first-order condition form a semigroup that extends
  the unitary group of the algebra (Chamseddine, Connes, van Suijlekom, arXiv:1304.7583, J. Geom. Phys. 73 (2013)
  222-234; web: abstract). The configuration space {D + fluctuations} is therefore mapped onto itself by Ad(u) for every
  u in U(A_F), including the central U(1) that unimodularity removes. The exactness of U(1)_F (sec. 2 D1) is a theorem;
  S1 is an implementation check of it.
- The spectral action's exact Peccei-Quinn (PQ) phase phi -> e^{i alpha} phi in the one-family arena phi in M_2(C)
  (RS prop:doublet, l.1622-1633) and the Majorana-number invariance of the spectral potential (declared as U(1)_X in
  Tests J and LR, SR/RESULTS_2026-09-24_adjoint_parity_tests.md sec. 1.1). Whether the PQ phase survives with three
  families is NOT established; it is decided here (S1(i)).
- Test LR (same file): the fibre Pin parity P maps the menu onto itself (LR.1 HOLDS), the one-sided vacuum is generic
  (LR.2), and the LR fit exists (LR.3 FIT, m_R = 4.518e13 GeV, Lambda = 1.345e15 GeV, g = 0.5345).
- Tests A, C, M, T4, LD, LD-P and the finite-Higgs hybrid (M_t verdicts). They rest on quartic or Yukawa principles
  (spectral relations, Planck zeros, multiple-point criticality) that the declared-input brief drops. With declared
  quartics M_h is an input and there is no M_t prediction. Not re-scored.
- Gauge fields are elementary (Test HLS DEAD; KK kinematic only; RS rem:elementary).
- Karimi 2019 (arXiv:1905.04533; cited in RS as Karimi Khozani; extracted text
  SR/notes/missing_ingredients_2026-09-22/working/a4_khozani.txt l.7, l.1006): the spectral PS potential is
  proton-decay free at tree level up to dimension-nine operators although diquark and leptoquark vertices exist.
  DIP's A4 is the all-orders symmetry statement behind this.

### 0.3 Rules

1. Freezing. Nothing above the marker changes after freezing. Every DIP script recomputes the sha256 of the frozen
   RESULTS file's bytes (SR/RESULTS_2026-09-28_declared_input_predictions.md) up to and including the marker line, data[:index(MARKER) + len(MARKER)] (the
   pt_engine.protocol_hash rule; MARKER is the exact marker line below), checks that the marker occurs exactly once in
   the file, and aborts on mismatch. The repository stores files byte-for-byte (.gitattributes "* -text"), so line
   endings cannot change on checkout.
2. Files. Scripts SR/scripts/dip_common.py, dip_controls.py, dip_structure.py, dip_run.py. Logs
   SR/results/dip_<name>_runN_output.txt (one per run; failed runs kept). Records SR/results/dip_<name>.json plus a
   per-run copy dip_<name>_runN.json. Scratch directory SR/results/dip_scratch/ (created by dip_common; see rule 3).
3. Imported code, unchanged (full sha256 checked at start-up, control K0; values computed on 28 Sep,
   NOTES/edit_hashes_run1_output.txt):
   - SR/scripts/pt_engine.py 726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777 (SM and PS running,
     ps_gauge_coeffs, ps_rhs, v7_shifts, heavy_spectrum, buttazzo_couplings, sm_weinberg_gamma, integrate, INPUTS,
     FERMIONS_PS). Its own startup() is not called. It is the first import of every DIP script, before numpy,
     scipy, sympy and fst_check2. It puts SR/scripts/_deps on sys.path, and the Codex runtime also carries a global
     numpy 2.3.5 that an earlier numpy import would load (NOTES/verify_hashes_run1_output.txt). K0 checks that numpy,
     scipy, sympy and mpmath are loaded from SR/scripts/_deps with the versions of rule 5 (mpmath 1.3.0). ps_rhs reads the content keys c4s, cRs unconditionally (pt_engine l.312) and a44, a4R, aRR, hRR if
     has_s; the engine's CONTENTS helper holds only its own two contents, so dip_common builds every content dict
     explicitly as dict(scalars=..., b, bab from ps_gauge_coeffs(FERMIONS_PS, scalars), c4s=0, cRs=0, a44=0, a4R=0,
     aRR=0, hRR=0). The six dummy keys enter no beta function because DIP always runs has_s = False.
   - SR/scripts/fst_check2.py 6b63e0f92261a907f84b442d0d062028f9f623367e32e046a0488c6008c6bddc (Cl(6,4) gammas, C, J,
     gamma_F, chi_+, chi_-, P16, P16b, pi_CC, basis_AF) and the module it imports, SR/scripts/fst_check.py
     ed164ab5fdcd610b23febf44d19cf9e69fbb7aab91ed7cb5832e3e48e9feb81f. SR/scripts is put on sys.path. fst_check2's
     module-level prints are import-time output. Its last line writes fst_state.npy into the current directory, so it
     is imported with the working directory set to SR/results/dip_scratch/ (os.chdir before the import, restored
     after). The file written there is left in place and its sha256 is printed; it is never read. The existing
     NOTES/fst_state.npy (from the scoping import) is not touched.
   - Not imported, not needed: SR/scripts/fst_check3.py (23f862de01e78e3a6a20e05c05831880d1c879cbf3fb3b9ebc37306cb47530c3;
     it runs its checks at import) and SR/scripts/jl_common.py
     (125ebbf0065c57283b935c1b1613e6a5cdab6dbb6f788fd99631cb7404654a69). The Lorentzian menu is built as
     gamma_F x (Euclidean menu) (S1(c)). Do NOT import cl_onefamily (MemoryError at import; Test LR deviation 1).
   - Code re-implemented verbatim with attribution (not imported, because the sources run checks at import):
     restatement_paper/checks/restatement_checks3.py
     fcd79d662a545889679f8596ccecbb265fe5b90ec5f00e81417b03625f7aeea4 (l.13-55, commutant_dim, nf parameterised);
     NOTES/theory_scalars.py 5725f7702bf6afd1dc2852471d97bf0f3175a1ba44bbc8fbe05f02eb06e60424;
     NOTES/theory_symmetry.py 87d7ad0ee75e09b39d50a00c1f3403373b053d9d2a66c286898102f02130dce0;
     NOTES/theory_gauge.py 8271c924a76d5caeff7d1b3ce3b1319d62f427d53074fcd4cfa46ebe8ba0757e;
     NOTES/inv_family_menu_check.py 3eed55305c84711ac93bec571446a725bf0ed5eab14bd2e625478bf04f2ee8dc;
     NOTES/theory_seesaw.py 4e33263b2713044a6a03e47783cbd9bc81b134a1b79e929ba01cbb6f44045c3a (PMNS and Majorana-phase
     convention of T0 only).
4. Frozen records read (full sha256 checked, K0):
   - SR/results/jl_fits.json 7f3330b36d86ccd3fed741a2ea7f4f421f5d38d7e8db8e881b00312377ca3798;
   - SR/results/pt_A_run.json bc260edda2fb0d765e5009d6b4ba663ff035c85d5705657dc422a75531ffc44d;
   - NOTES/data_sheet_orchestrator.txt 06d1e74fb5a219fe37e16166b67d7581216f67e70d07521bf952b32e2c40b497 (unchanged;
     the numbers used are copied into sec. 0.5 and those copies are authoritative).
   Cited, not read by any script: NOTES/referee_k8_grid_check_run1_output.txt
   637cfc004404da0ed1dbc5b7399406be9749cab7df0f7f0580e2496368d4b95c (K8 reference values, copied into K8).
5. Runtime: Codex CPython 3.12.14 (<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/
   python.exe), numpy 2.5.3 and scipy 1.18.1 from SR/scripts/_deps, sympy 1.14.0; PYTHONIOENCODING=utf-8. K0 prints
   the versions. Random draws use numpy default_rng with the seed named in each check (base 20260928); every seed is
   printed. A check that names no seed uses default_rng(20260928 + k), with k its position in the list K0-K13,
   S1-S10, B1-B10 (K0 = 0, ..., K13 = 13, S1 = 14, ..., S10 = 23, B1 = 24, ..., B10 = 33). Budget: about 2 hours for
   all scripts together, itemised in sec. 12. The workload is fixed by this
   protocol: the estimates are not rules, and a slower run is not cut.
6. Variants. Only the variants of sec. 7 are run. The reading variants (V-G, V-PQ) are alternative declared
   frameworks: each gets its own overall label, printed in the verdict line; they never change a primary label and
   never raise FRAGILE. The model-choice variants (set C) never change a primary label; each can only raise FRAGILE
   (sec. 7). A variant not in sec. 7 may be reported but cannot change anything.
7. Reporting. Every label states the numbers it rests on. Every data comparison names the data row of sec. 0.5.
8. Ledger (loopholes 3.2). The results state that DIP makes no M_t prediction and list the completions scored on M_t
   so far (A, C1, J.4, LR.3, finite-Higgs hybrid, Q n=1, M, T4, LD-R, LD-P: one PASS-SHARP, Test M, not robust).
9. Pre-freeze review. Done: two referee passes (NOTES/referee_physics.txt, NOTES/referee_protocol.txt) and the
   orchestrator's decisions, applied in this text (NOTES/fix_log_v2.txt); an independent verification of that text
   (NOTES/verify_v2.txt), whose fixes P1-P17 are applied; the orchestrator's B4 change (sec. 9). The text was produced
   from NOTES/protocol_v2.txt by NOTES/orch_make_v3.py.
10. Reruns. A failed control makes the run BROKEN. A rerun may change code only to fix a demonstrated bug; the failed
    run is kept and the fix is recorded as a deviation. Tolerances, grids, seeds, rules and data rows never change after
    freezing.
11. Freezing commit. The commit that freezes the RESULTS file contains every file whose hash is frozen in rules 3-4 and
    the whole NOTES folder (untracked at the time of writing).

### 0.4 Inputs (frozen numbers)

- SM inputs: pt_engine INPUTS: M_t = 172.57 +- 0.29 GeV, M_h = 125.20 +- 0.11 GeV, alpha_s = 0.1180 +- 0.0009,
  M_W = 80.3692 GeV, v = 246.22 GeV; Buttazzo et al. couplings at M_t (engine buttazzo_couplings); Mbar_Pl =
  2.435e18 GeV.
- Test LR central record (jl_fits.json, fits['LR|central']): m_R = 4.51803e13 GeV, Lambda = 1.34519e15 GeV,
  g = 0.534471 (the unified coupling at Lambda for the Test LR content, not for MENU-LR), couplings at m_R
  yps_m = (g4, gL, gR) = (0.568073, 0.540744, 0.540744).
- Test A central record (pt_A_run.json, central): y_nu(M_N) = 0.689579, M_N = 1.484469e14 GeV, eta_W = 0.727671,
  m_nu3_min = 0.070656 eV (used only by the arithmetic control K2).
- Drafting values (recomputed by the editor, NOTES/edit_numbers_run1_output.txt; not used as inputs): parity scale
  4.51799e13 GeV, g2(m_R) = 0.540761, g3(m_R) = 0.568100, y_t(m_R) = 0.45848, lambda(m_R) = -0.00855; parity scale with
  V7 on 4.6182e13 GeV; eta(m_R -> M_Z) = 0.7674, eta(m_R -> M_t) = 0.7821; w = 1.18156e14 GeV (M2); Lambda(MENU-LR)
  = 1.4352e15 GeV (one loop, g = 0.57353) and 1.3527e15 GeV (two loops, g = 0.58081); f_max(m_R) = 1.5882 (c_f = 17/2),
  2.1275 (c_f = 4), 1.4723 (c_f = 17/2, ceiling sqrt(2 pi)); cap = f_max w = 1.8765e14 GeV.
- Quark and CKM inputs for card T0 only (from memory; to be checked by the orchestrator): MS-bar values at M_Z from
  Xing, Zhang, Zhou 2008 (arXiv:0712.1419): m_u = 1.27e-3 GeV, m_c = 0.619 GeV, m_t = 171.7 GeV, used only as
  r_u = m_u/m_t and r_c = m_c/m_t; CKM standard parametrisation s12 = 0.2250, s23 = 0.0418, s13 = 0.00369,
  delta = 1.14 rad (PDG-like).
- Hadronic inputs for the counterfactual rates of B4 only: the direct lattice form factor
  abs(W0(<pi0|(ud)_R u_L|p>)) = 0.131 GeV^2 at mu = 2 GeV (web: Aoki, Izubuchi, Shintani, Soni, PRD 96 (2017) 014506,
  arXiv:1705.01338, Table 4: -0.131(4)(13) GeV^2; width formula their eq. (1)); m_p = 0.938272 GeV, m_pi0 =
  0.134977 GeV; a short-distance running factor A_R = 1.25 (declared, order of magnitude). The draft's tree-level
  chiral estimate (alpha_H = 0.0144 GeV^3, which the same paper confirms, with f_pi = 0.130 GeV and D + F = 1.267) is
  not used: the authors find that the indirect method overestimates the amplitude by 1.3-1.4, and the draft's
  normalisation carried a further sqrt2 (effective W0 = 0.251 GeV^2, rate x 3.83; NOTES/orch_b4_direct_run1_output.txt).
  n-nbar six-quark matrix element abs(<nbar|O|n>) = 1e-4 GeV^6 (Rinaldi et al. 2019, arXiv:1809.00246; from memory).

### 0.5 Data used for scoring (each row: data set, number, CL, how it is used)

| id | data | number | CL | use |
|---|---|---|---|---|
| D1 | NuFIT 6.0, IC24 with SK-atm (Esteban et al., arXiv:2410.05380, JHEP 12 (2024) 216), NO | s12^2 0.308 (3s 0.275-0.345), s13^2 0.02215 (0.02030-0.02388), s23^2 0.470 (0.435-0.585), delta 212 deg (124-364), Dm21^2 7.49e-5 (6.92-8.05e-5), Dm31^2 2.513e-3 (2.451-2.578e-3) eV^2 | 1s/3s as published | central values (primary); 3s extremes in the U set |
| D1' | same, IO | s13^2 0.02231, s23^2 0.550, delta 274 deg, Dm32^2 -2.484e-3 (3s -2.547 to -2.421e-3) | as published | IO rows |
| D2' | DESI DR2 BAO + CMB, LambdaCDM, "when accounting for neutrino oscillation constraints" (Elbers et al., arXiv:2503.14744, abstract; web; data sheet item 2) | m_lightest < 0.023 eV (with D1/D1' splittings: Sigma(NO) < 0.103 eV, Sigma(IO) < 0.132 eV) | 95 % | PRIMARY for every three-neutrino prediction (lightest mass; B6(c), T0, T2) (OD1); ordering rule below |
| D2 | same, LambdaCDM, prior Sigma >= 0 (arXiv:2503.14738, 2503.14744) | Sigma m_nu < 0.0642 eV | 95 % | REPORTED: comparing a three-neutrino prediction, which contains the oscillation floor, with a bound taken under the prior Sigma >= 0 mixes priors, so D2 cannot decide a verdict on its own (OD1); it sets the reported flag D2-TENSION |
| D3 | same, w0waCDM | Sigma m_nu < 0.163 eV | 95 % | secondary: reported beside D2'; weaker than D2' for every three-neutrino spectrum (K6), so it never decides alone |
| D4 | same, Feldman-Cousins | Sigma m_nu < 0.053 eV | 95 % | INADMISSIBLE (fails control K12); reported as a generic three-neutrino tension only |
| D5 | Planck 2018 + BAO | Sigma m_nu < 0.12 eV | 95 % | reported only (from memory) |
| D6 | KamLAND-Zen complete (arXiv:2406.11438) | T1/2(136Xe) > 3.8e26 yr; m_bb < 28-122 meV (NME range) | 90 % | exclusion uses the most favourable (largest) limit 0.122 eV; the floor comparison uses 0.028 eV |
| D7 | Super-K I-IV (arXiv:2010.16098) | tau/B(p -> e+ pi0) > 2.4e34 yr | 90 % | B4 |
| D8 | Super-K 2014 (arXiv:1408.1195) | tau/B(p -> nubar K+) > 5.9e33 yr | 90 % | B4 (web: physics referee) |
| D9 | Super-K bound neutrons (PRD 103 (2021) 012008); ILL | tau_nnbar > 4.7e8 s; ILL > 0.86e8 s | 90 % | B4 (ILL from memory) |
| D10 | neutron EDM (Abel et al. 2020, PRL 124, 081803) | abs(d_n) < 1.8e-26 e cm, i.e. abs(theta-bar) < ~1e-10 | 90 % | B5 (from memory; to be checked) |
| D11 | QCD-axion searches | no discovery | - | B5 (qualitative row) |
| D12 | colliders and K_L -> mu e | W_R > ~6 TeV, Z' > ~5 TeV, leptoquarks > ~2 TeV (ATLAS/CMS 13 TeV, from memory); BR(K_L -> mu e) < 4.7e-12 (E871, hep-ex/9811038), giving M_X > g4 x 1.28e6 GeV for identity alignment (repo: SR/RESULTS_2026-09-18_neutrinos_VI.md N4, derived with M_X = g4 w; g4 = g4(m_R) here) | 90 % | B1: M_X against the K_L bound, M_WR and M_Z' against the collider bounds |
| D13 | cosmic strings | CMB G mu < ~1.5e-7 (from memory); LVK O3 (arXiv:2101.12248, PRL 126 (2021) 241102) G mu <~ 4e-15 for the one-loop-distribution model (web: physics referee), weaker (~1e-10-1e-11) for other loop models (from memory); NANOGrav 15-yr stable Nambu-Goto G mu <~ 1e-10 (arXiv:2306.16219, 2404.02705; from memory, model dependent) | 95 % | B9 |
| D14 | leptogenesis | Davidson-Ibarra M_N1 > ~5e8-2e9 GeV (hep-ph/0202239); eta_B = 6.1e-10 (Planck 2018) | - | T0 flag only (from memory) |

- Admissibility rule for cosmology (control K12): a cosmological neutrino-mass bound can decide a verdict only if it
  allows the generic normal-ordering minimum (m_lightest = 0, Sigma_min(NO) = 0.0588 eV from D1 central values; repo:
  NOTES/edit_numbers_run1_output.txt (F)). D2', D2 and D3 allow it; D4 does not. Among the admissible rows, D2' decides
  for every three-neutrino prediction; D2 is reported only (prior mixing, OD1); D3 is reported and is never stricter
  than D2'.
- Ordering rule for D2'. The abstract states "a preference for the normal mass ordering and an upper limit on the
  lightest neutrino mass of m_l < 0.023 eV (95%)"; the paper body's treatment of the orderings was not verified
  (OPEN, fix log). D2' is applied to the lightest mass of either ordering (NO: m_1; IO: m_3). If the bound is NO-only,
  IO points are compared only with D3 (secondary, never decisive), so no cosmological row can exclude them. Every label and flag that uses
  D2' is computed under both readings; if they differ, the reading under which the item is not excluded (T0-ALLOWED,
  NOT-EXCLUDED) decides, every flag is printed under both readings, and the flag D2'-ORDERING is raised.
- Future reach (never scored; recorded for the kill list, all from memory): Hyper-K p -> e+ pi0 ~1e35 yr; DUNE
  p -> nubar K+ ~1e34 yr; ESS NNBAR tau_nnbar ~1e9-1e10 s; n2EDM ~1e-27 e cm; LEGEND-1000 / nEXO m_bb ~9-20 meV;
  next-generation cosmology sigma(Sigma m_nu) ~0.015-0.02 eV.


## 1. Model: the primary card C0, the readings, and the reference models

### 1.1 Framework (not varied)

- Separate gauge bundle; elementary gauge fields (RS rem:elementary). Euclidean bosonic action with a Wick-rotated
  base; fermionic datum (J_-, gamma_F), D_F = chi_+ D_L, Majorana-Weyl Grassmann prescription (RS prop:lorentzian).
- Fermions: N_f = 3 copies of the 16 = (4,2,1) + (4bar,1,2) (input vi).

### 1.2 The readings of "couplings as inputs" (a declared framework choice; reading N primary)

- The reading is a declared framework choice, not a card choice (OD2). Readings N and G are always both evaluated,
  and the reading-PQ result is always reported; their overall labels are printed together in the verdict line
  (sec. 8.3).
- Reading N (primary). The declared couplings are the coefficients of the operators of the construction's own action,
  with values and signs declared rather than computed from f_0, f_2, f_4. Precisely:
  - the Yukawa couplings are the blocks of the three-family D_F in the Chamseddine-Connes ansatz (RA sec6_dirac.tex
    "Family structure"): Dirac blocks X^{LR} (x) Y + X^{RL} (x) Y^dag with Y_u on the up-type and Y_d on the down-type
    slots of the (1,2,2) part and independent (15,2,2) parts, Majorana block T H T^T (x) F;
  - the scalar fields are those of the card (sec. 1.3 table). The inner-fluctuation span of this D_F is computed and
    reported (S1(i)), but in C0 the sec. 1.3 table overrides it (for example C0 declares an independent f_S, while the
    fluctuation span ties f_S = F, item A7);
  - the scalar potential is the most general renormalisable polynomial in the card's fields that is invariant under
    G_PS (x P when parity is adopted) x U(1)_F, and in addition x U(1)_PQ if and only if S1(i) returns PQ-CLOSED; it
    is invariant under nothing else. The list is closed: a further symmetry found in the run is reported, never
    imposed;
  - U(1)_F (fermion number, the U(1) removed by unimodularity) is on the list because it is a symmetry of the form of
    the action (sec. 0.2, sec. 2 D1). Its status is nevertheless decided by S1: if S1 FAILS for U_F, reading N imposes
    nothing beyond G_PS (x P) (and A4 is NOT FORCED); if S1 is UNDECIDED, A4's FORCED status is UNDECIDED (sec. 8.3)
    and every other item is evaluated with U(1)_F imposed;
  - U(1)_PQ is exact in the one-family arena (RS prop:doublet) and is expected to be broken by independent family
    matrices Y_u, Y_d (sec. 2 D1). If S1(i) returns PQ-CLOSED, declared input (iii) is the soft term
    m12^2 Tr(phi~^dag phi) + h.c., the only PQ-breaking operator. If PQ-OPEN or UNDECIDED, U(1)_PQ is not imposed, (iii)
    is supplied by Y_d itself ("another source of the bottom mass"), and every PQ-breaking, U(1)_F-invariant operator
    is allowed;
  - inputs (ii) and (iv) are U(1)_F-invariant mass terms and portals (below).
  Justification: the brief keeps the construction's action and declares its coefficients; an operator that violates
  an exact symmetry of that action is not one of its couplings but an extension. The RS list of declared inputs
  contains one symmetry-breaking input, (iii) for PQ, and none that breaks U(1)_F. Tests J and LR used the same
  reading for the Majorana number (U(1)_X).
- Reading G (reading variant V-G). The most general renormalisable G_PS (x P)-invariant potential and Yukawa sector
  for the same fields, no global symmetry imposed. Under V-G, exact baryon number is not forced (sec. 2 D2).
- Reading PQ (reading variant V-PQ; theory.txt C9). Reading N with U(1)_PQ imposed on the potential by declaration and
  broken only by the soft (iii), whatever S1(i) finds. If S1(i) finds PQ-OPEN, V-PQ is not radiatively stable (the
  Yukawas generate PQ-breaking quartics at one loop, logarithmically), and a strong-CP statement obtained under it is
  imposed by declaration (class rule 1). Pati-Salam axion literature for the alternative: Di Luzio et al. 2020
  (arXiv:2005.00012; content not checked).

### 1.3 Card C0 (primary)

| choice | C0 (primary) | source / reason |
|---|---|---|
| gauge kinetic term | spectral f0 single trace: g4 = gL = gR at Lambda (Lambda an output) | RS rem:elementary; used in every frozen RG test |
| spectral relations kept | gauge unification only; no spectral Yukawa, Majorana or quartic relation | brief; loopholes C6-C7 (the dead sum rule 3y_t^2 + y_nu^2 = 4g^2 comes from the same a4 normalisation) |
| parity | the fibre Pin parity P adopted as an exact symmetry of the declared action; P-partners added (Delta_L, S_L); one-sided spontaneous breaking | RS prop:parity; Test LR CONSISTENT; the only choice that fixes a scale (loopholes R2). The headline item A4 does not depend on it |
| global form | G = (SU(4) x SU(2)_L x SU(2)_R)/Z2, Z2 = <(-1,-1,-1)> (faithful on the fermions) | inventory 1.3; used only for defect statements |
| PS-phase scalars (content MENU-LR) | one complex copy of each menu irrep: Phi(1,2,2), Sigma(15,2,2), S_L(6,1,1), S_R(6,1,1), Delta_R(10,1,3), Delta_L(10,3,1) | RS thm:menu (real dims 8, 120, 24, 60, 60); Sigma required by input (iv); P-partners by P |
| Majorana carrier | linear Delta_R(10,1,3) (carrier M2), vev <Delta_R^{nu nu}> = w/sqrt2 on e_nu e_nu^T, M_WR = gR w/sqrt2 | renormalisable covariant carrier (RS sec:testM; loopholes R1) |
| D5 realisation | declared quartics make the D5 point a local minimum (Li-regime signs allowed); not a hard constraint | brief ("vacuum bit as input"); the hard-constraint reading is variant V-M1 |
| family matrix F | complex symmetric 3x3, rank 3 (one heavy state per family, ass:vacuum wording), otherwise free; common to Delta_L and Delta_R by P | RS rem:families; inventory 6.4 |
| S_R coupling | independent declared f_S (EFT reading); the fluctuation tie f_S = F, m_6 = m_10 at Lambda recorded only (A7) | brief |
| Dirac Yukawas | CC ansatz (sec. 1.2): Y_u, Y_d on the (1,2,2) slots (in LR notation (Y_u Phi + Y_d Phi~)/2) and (15,2,2) parts on both slots; Hermitian by P; 120-type antisymmetric family parts included; no Spin(10) tie | inventory 3(a)-(b); RA sec6 |
| doublet sector (ii), (iii) | one light SM doublet, obtained by the declared tuning of the Tr(Phi^dag Phi) mass (declared light against the spectral sign); the other doublets at m_R; (iii) as fixed by S1(i) (sec. 1.2) | RS prop:doublet (spectral sign overridden by declaration) |
| (iv) | m^2(Sigma) > m^2(Phi), Sigma at m_R | RS conclusion (iv) |
| quartics | free (declared) within reading N; no boundary condition; M_h is an input | brief |
| neutrino masses | type I + type II; type II from the U(1)_F-invariant, P-allowed beta-type quartics Tr(Phi Delta_R Phi^dag Delta_L^dag), Tr(Phi~ Delta_R Phi^dag Delta_L^dag), Tr(Phi Delta_R Phi~^dag Delta_L^dag) (only the last is also PQ-invariant; charges printed by S1(h)); their coefficients are declared nuisances | sec. 2 D8 |
| thresholds and matching | every heavy state at m_R; tree-level matching 1/g1^2 = 0.6/gR^2 + 0.4/g4^2, g2 = gL, g3 = g4 at mu_m = m_R = M_WR; below m_R the three N_i are gauge singlets at f_i w and their thresholds are neglected in every running (declared; sec. 2 D10) | as Tests LR, M |
| loop orders | SM two loops (engine, Buttazzo inputs) below m_R; above m_R PS two-loop gauge (ps_gauge_coeffs of the content) with y_nu(m_R) = y_t(m_R), both running with the engine betas (has_N = True, has_s = False, so f = 0 inside ps_rhs), quartics frozen | as Test LR |
| Planck-scale or criticality conditions | none (no k_tr, no MPP, no Planck zeros) | loopholes R5 |
| pole-mass conversion | not needed (no M_t prediction) | loopholes R9 |
| data vintage | sec. 0.5 | frozen (loopholes R10) |

### 1.4 Reference models and the classification rule

- R-SS: SM + 3 N_R with general renormalisable couplings plus every SM-invariant higher-dimension operator suppressed
  by a heavy scale >= m_R (an EFT with no specified ultraviolet completion).
- R-PS: SU(4) x SU(2)_L x SU(2)_R with the same field content as the card, the most general renormalisable
  gauge-invariant Lagrangian, no global symmetry imposed (reading G without P).
- R-LR: R-PS with exact generalised parity P (reading G with P).
- R-CCvS: the spectral PS model of CCvS (arXiv:1304.8050, 1507.08161) in reading N, without the fibre's parity and
  Lorentzian datum. Used only for sub-flags. It has the same U(1)_F by the covariance theorem of sec. 0.2.
- Item properties (each item gets all of them):
  - FORCED: yes (holds in C0 for every admissible value of the declared continuous inputs), CONDITIONAL (holds only in
    a named card, T0 or T2), UNDECIDED (its deciding check is UNDECIDED), or no.
  - CLASS, assigned in this order:
    1. NOT-A-PREDICTION if the item is one of the equivalent forms of a declared input (RS cor:equivalent), a
       restatement of a card choice of sec. 1.3 (a declared coefficient value or a declared discrete choice: a field,
       coupling, texture, carrier or threshold), or a function of fitted quantities alone (surplus 0).
       Rule 1 never reclassifies an item that follows from the FORM of the construction's action (its operator
       content and the symmetries of that form, certified by a check), as opposed to a declared coefficient value or a
       declared discrete choice. The reading (sec. 1.2) is a framework choice, not a card choice: an item that follows
       from a symmetry of the action's form certified by S1 is classified by rules 2-5; it carries the reading
       dependence, and its label under reading G is printed beside it. An item that holds only because a symmetry is
       imposed by declaration (for example theta-bar = 0 under V-PQ when S1(i) returns PQ-OPEN) restates that
       declaration and is NOT-A-PREDICTION;
    2. SEESAW-GENERIC if it holds in R-SS for all its parameters;
    3. PS-GENERIC if it holds in R-PS for an open dense set of its parameters;
    4. LR-GENERIC if it holds in R-LR for an open dense set but not in R-PS;
    5. CONSTRUCTION-SPECIFIC otherwise, with a sub-flag: NCG-SHARED (holds in R-CCvS: a property of the NCG form,
       not of the fibre), FIBRE+NCG (needs the NCG form and a fibre-supplied datum such as P), or FIBRE.
  - TYPE: POSITIVE (a definite non-null value or bounded interval that a measurement could confirm), NULL (a process
    or particle forbidden), CONSISTENCY (a condition to be met by data or history), STRUCTURAL (no observable).
  - TESTABLE-NOW: a row of sec. 0.5 bears on it under a stated rule.
  - DISCRIMINATING (NULL items only; decided in B4/B5 by this rule alone, separately for each forbidden process):
    - reference model: the one named by the next class down; for CONSTRUCTION-SPECIFIC, R-LR if the card adopts
      parity, R-PS otherwise;
    - admissible parameter space: the card's field content (every irrep the card contains, whatever its declared
      threshold: the reference model's masses are its own parameters); every physical heavy mass (an eigenvalue of a
      positive-definite mass matrix) in [M_low, Lambda], where M_low is the card's heavy-state scale (m_R in C0;
      3 m_R or m_R/3 under V-mu; the C0 value of m_R where the card leaves m_R free, V-noP) and Lambda is the card's
      cutoff (Mbar_Pl under V-K); every dimensionless coupling of modulus <= 0.1, so every product of two couplings
      is <= 1e-2;
    - DISCRIMINATING iff this space contains a point at which the reference model's rate for the process, computed
      with the frozen formulas of sec. 2 D2, gives a lifetime below 1/10 of the sec. 0.5 bound (p -> e+ pi0:
      2.4e34 yr/10 = 2.4e33 yr; n-nbar: 4.7e8 s/10 = 4.7e7 s); NON-DISCRIMINATING otherwise. The factor 10 covers
      the rate uncertainty of the frozen estimate (sec. 2 D2); the factor-100 threshold of the draft is reported as
      rule variant RV-100 and never decides (sec. 4 B4, sec. 9). A content with no
      renormalisable coupling that mediates the process gives NON-DISCRIMINATING;
    - it is evaluated for C0 and for every model-choice variant's content (sec. 7).

### 1.5 Conditional cards T0 and T2 (sec. 5)

- T0 = C0 plus the declared texture M_nuD(m_R) = M_u(m_R) (Sigma has no up-column coupling), P-Hermitian, in the
  charged-lepton mass basis with left rotation V_L = V_CKM (primary; V_L = 1 and Haar-random V_L are variants), type I
  only (all beta-type coefficients zero). F is then fixed by light data: M_R = -M_D^T m_nu(m_R)^{-1} M_D. T0 is the
  only declared-input route found in which the heavy Majorana masses are fixed by data. It is NOT forced (inventory
  6.6; loopholes R7); it cannot change the overall label.
- T2 = C0 with type-II dominance declared (all type-I contributions negligible) and P exact. Then M_nu = v_L F and
  M_N = w F with one F (F_L = F_R by P; repo theory_symmetry (3)), so M_Ni/M_Nj = m_i/m_j and the heavy mixing matrix
  equals the PMNS matrix up to the declared phase conventions (exactly only if the charged-lepton mass matrix is
  Hermitian; otherwise up to the left-right charged-lepton misalignment, NOT-ASSESSED, D11); w/v_L is free. It is NOT forced and cannot change the
  overall label (OD4).

### 1.6 Variant cards: reading variants (set R), model-choice variants (set C) and theory uncertainties (set U)

- R (reading variants; each gets its own overall label; never raise FRAGILE): V-G, V-PQ (sec. 1.2).
- U (enters predicted intervals; the most favourable point is used for exclusion). Points are varied one at a time
  from the primary point, not factorially:
  - SM loops 1 and 3 (engine sm_rhs, loops = 1, 3, from Buttazzo couplings at M_t); alpha_s +- 1 sigma;
    M_t +- 1 sigma;
  - V7 finite gauge thresholds on (engine v7_shifts called with content_name = 'composite' for both carriers: its
    formula depends only on (g4, gR) and on the vector content, which is the same for M2 and M3 (W_R at m_R, X at
    (g4/gR) m_R, Z' an SM singlet); all heavy scalars at m_R, so no scalar logs). With V7 on, the parity scale solves
    1/g1^2 - 0.6/g2^2 - 0.4/g3^2 = d1 - 0.6 d2 - 0.4 d3 at mu = m_R, with (d1, d2, d3) = v7_shifts(g4, gR, 'composite')
    evaluated on the tree-inverted PS couplings (1/g4^2 = 1/g3^2 - d3, 1/gR^2 = 1/g2^2 - d2), iterated to 1e-12 in
    ln m_R (drafting value 4.6182e13 GeV);
  - for T0, B6 and T2 only: eta(m_R -> M_t) = 0.7821 in place of the primary eta(m_R -> M_Z);
  - for T0 only: r_u x (1 +- 0.4), r_c x (1 +- 0.15), and the D1 3-sigma extremes of s12^2, s23^2, delta, Dm21^2,
    Dm31^2 one at a time (s13^2 central), plus one favourable corner (every U parameter at the end that lowered
    m_1,min in the one-at-a-time scan).
- C (model-choice variants; reported card by card; can only raise FRAGILE):
  - V-noP: no parity (no partners; gR(m_R) free, m_R undetermined; A10 not forced; T0 and T2 not evaluable);
  - V-K: free gauge kinetic terms (no unification condition; Lambda undefined, replaced by Mbar_Pl where a cutoff is
    needed);
  - V-M1: D5 as a hard constraint (field space = squares of product vectors; the only physical Majorana-sector scalar
    of Delta_R is the radial mode s; RS ass:vacuum commentary l.1854-1861); S_L, S_R stay as independent card fields;
  - V-M3: composite (4,1,2) carrier X_R + X_L with the singlet stand-in (Tests A, M), M_WR = gR w/2; it replaces
    Delta_R, Delta_L and keeps the rest of MENU-LR;
  - V-MIN: content Phi + Delta_R + Delta_L at m_R (Sigma and the S's at Lambda);
  - V-mu: matching at mu_m = m_R/3 and 3 m_R (the physical M_WR moves by x3; not in U because V7 in U supplies the
    same threshold logs, and both would double count);
  - V-GF: simply connected gauge group (defect statements only);
  - V-FL: fluctuation reading f_S = F, m_6 = m_10 at Lambda (A7 only);
  - T0 variants: V_L = 1; Haar-random V_L (50 draws); f_max in {1.0, the sqrt(2 pi) ceiling (1.4723), sqrt(4 pi) at m_R
    only}; eta = 1 (no Weinberg running); carrier M3 (w = 2 m_R/gR, c_f = 4); V-mu. (The draft's mixed type-I +
    type-II T0 variants are dropped for the budget: they need the full quadratic matrix seesaw solution at every phase
    point; the type-II-dominated limit is card T2; the mixed case is NOT-ASSESSED.)


## 2. Derivations made while drafting (analytic expectations the checks test)

### D1. The exact global symmetries of the NCG action

- In the fst_check2 basis let chi_+ be the colour-block chirality (+1 on the "4" sector, which carries the particles in
  the CC bimodule, -1 on the "4bar" sector, which carries the antiparticles) and gamma_F = chi_+ chi_- the total
  chirality. In the notation of theory_symmetry.py, U(aL, aR) = phases (e^{i aL}, e^{i aR}, e^{-i aL}, e^{-i aR}) on
  (particle-L, particle-R, antiparticle-L, antiparticle-R). Then U_F(b) = U(b, b) = exp(i b chi_+) and
  U_PQ(g) = U(g, -g) = exp(i g gamma_F); the PQ phase of RS prop:doublet (phi -> e^{i alpha} phi with H fixed) is
  U(-alpha, 0), a combination of the two.
- Both commute with J_+ (J chi_+ J^-1 = -chi_+ and J gamma_F J^-1 = -gamma_F, J antilinear: repo
  inv_family_menu_check_run1_output.txt), hence with J_- = gamma_F J_+; with gamma_F, chi_+, chi_-; and with pi(A_F)
  (block diagonal on the two sectors, gamma_F-even).
- U_F(b) = Ad(u) = u J u J^-1 for u = (e^{-ib} 1_4, 1, 1) in U(A_F): the U(1) removed from the gauge group by
  unimodularity (repo: NOTES/theory_symmetry_run1_output.txt (1)). It is fermion number F = 3B + L (F = +1 on every
  particle state of the 16, -1 on the antiparticles). U_PQ is not in U(A_F).
- For any D in the menu, U D U^dag stays in the menu and differs from D by rephasing its blocks (repo theory_symmetry
  (1)): Dirac (pR <- pL) by e^{i(aR - aL)}, Majorana-R (aR <- pR) by e^{-2i aR}, Majorana-L (aL <- pL) by e^{-2i aL}.
  So F charges: Dirac 0, Majorana-R and Majorana-L -2; PQ charges: Dirac -2, Majorana-R +2, Majorana-L -2.
- When is such a rephasing a symmetry of the action with the couplings held fixed? Exactly when U maps the
  configuration space {D + A : A in the inner-fluctuation span of D} onto itself (then it is a field redefinition),
  since the spectral action is spectral and the fermionic action is invariant under xi -> U xi for [U, J] = 0.
  - U_F: it acts trivially on the Dirac blocks, and the Majorana fluctuations fill a complex space (second order:
    Sym^2(C^8) (x) R, 72 real per family matrix; the first-order Sigma lies in its span; SR/notes/fst_result.md sec. 6),
    which is closed under complex rephasing. So U_F is expected to be an exact symmetry for any family structure.
    (This also follows from the covariance of inner fluctuations under the full unitary group U(A_F), of which U_F is
    the Ad-image of a central element (sec. 0.2); S1(i) confirms it numerically.)
  - U_PQ: write the Dirac block of the vacuum as Y_+ (x) 1_R + Y_- (x) tau3_R with Y_+- = (Y_u +- Y_d)/2. The
    first-order Dirac fluctuations sum q_R^dag D q_L then span Y_+ (x) H + Y_- (x) iH (H the quaternions; for a single
    term q_R = 1 and q_R = i sigma_1 separate the two parts). For one family (scalar y_+-, both nonzero, i.e.
    y_u != +-y_d) this is y_+ H + y_- iH = M_2(C), a complex space: PQ exact, as in RS prop:doublet. For y_u = y_d it
    is y_+ H, not complex. For three families with linearly independent Y_+ and Y_- it is not closed under
    multiplication by i: PQ is expected to be broken by the Yukawa structure itself; in LR notation the Dirac block is
    (Y_u Phi + Y_d Phi~)/2 with Phi = Phi_1 + Phi_2, Phi_1 in H, Phi_2 in iH. Second-order terms vanish on
    colour-universal parts and cannot restore closure unless Y_+ lies in the complex span of the (15,2,2) family
    matrices (non-generic). Reduced quaternion model (repo: NOTES/referee_physics_checks_run2_output.txt (5)): one
    family closed (residual 8e-16), three families with independent Hermitian Y_u, Y_d open (residual 0.75), Y_d =
    0.3 Y_u closed.
- Hence every spectral functional Tr f(D_A^2/Lambda^2) and the fermionic action <J xi, D_A xi> are invariant under U_F
  for every cutoff f and all field values; U(1)_PQ is expected to be a symmetry only of the one-family arena.
- The D5 vacuum block (nu_R nu_R, Majorana-right) has F = -2 and B-L = +2 (repo theory_symmetry (2)). So the
  combination F + (B-L), which is 4B on the fermions (quarks 4/3, leptons 0), is unbroken. No Majoron arises: the
  U(1)_F breaking by <Delta_R> is compensated by gauged B-L (the vacuum is invariant under F + (B-L)). The only
  violation of F + (B-L) is the anomaly: U(1)_F has mixed anomalies with SU(2)_L^2 (+2 per family) and SU(2)_R^2 (-2
  per family) only (the 4 and 4bar cancel for SU(4)^2; eight F = +1 and eight F = -1 Weyl states per family cancel
  gravity and F^3), so B is violated only in units abs(Delta B) in 3Z by SU(2)_L (and, above m_R, SU(2)_R) instantons
  and sphalerons (Delta B = Delta L; zero-temperature rate ~ exp(-16 pi^2/g^2)).
- Expected: S1 HOLDS in both bases, for N_f = 1, 2, 3, including 120-type Dirac parts and the Lorentzian menu; S1(i)
  returns PQ-OPEN.

### D2. What U(1)_F forbids, and what a generic PS model allows

- Any B-violating operator must violate F, since B = (F + (B-L))/4 and B-L is gauged.
- In R-PS with the MENU-LR fields, F-violating gauge invariants exist at low dimension (charges in the D1 convention;
  S_L and S_R both carry F = -2, being coordinates of the Majorana blocks):
  - I_SS = eps_{ijkl} S_L^{ij} S_R^{kl} (dimension 2, F charge -4): S_L couples (F-invariantly) to QQ (diquark) and QL
    (leptoquark), S_R to u^c d^c (diquark) and u^c e^c, d^c nu^c (leptoquark); the eps contraction mixes the diquark
    components of one with the leptoquark components of the other, giving Delta B = 1 (proton decay) by S exchange;
  - I_RR = eps S_R S_R and I_LL = eps S_L S_L (F charge -4; I_RR exists without P): they mix the diquark and
    leptoquark components inside one field;
  - the F-violating Yukawa S_R^dag (4,2,1)(4,2,1) (F charge +4; PS-invariant because 6 ~ 6bar), and its P-image with
    S_L: with the F-invariant S_R Yukawa it gives tree-level QQ -> u^c e^c by S_R exchange with no scalar mixing;
  - I_MM = eps eps tr_2(D D D D), D = Delta_R eps (Mohapatra-Marshak, dimension 4, F charge -8): after one vev it
    contains the <nu nu>(uu)(dd)(dd) vertex (repo theory_scalars run2 (E): gauge invariant to 6.9e-16, coefficient
    5.66), giving Delta B = 2 (n-nbar) by sextet exchange.
  All are forbidden in reading N. The MIN content (Phi, Delta_R, Delta_L) has no renormalisable Delta B = 1 operator
  (Delta^3 Delta^dag vanishes; Delta_L Delta_R and Delta Delta Phi Phi contain no SU(4) singlet; physics referee).
  F-invariant operators (for example S_R S_R Delta_R^dag Delta_R^dag, S_L S_R^dag, Delta_L^dag Delta_R and the
  beta-type quartics; some are PQ-charged, which matters only if PQ-CLOSED) are 4B-invariant after the vev and
  harmless for baryon number.
- Counterfactual rates in R-PS (order of magnitude; formulas frozen here, inputs sec. 0.4; evaluated at the
  maximal-rate point of the admissible space of sec. 1.4; repo: NOTES/edit_b4_routes_run1_output.txt):
  - proton, route 1 (one complex S_R with the F-invariant and the F-violating Yukawa): C = y y'/M_S^2, maximal at
    M_S = M_low;
  - proton, route 2 (two fields mixed by an F-violating mass I_SS, I_RR or I_LL; mass-eigenstate form):
    C = y y' sin th cos th (1/M_1^2 - 1/M_2^2), maximal at th = pi/4, M_1 = M_low, M_2 = Lambda:
    C = (y y'/2)(1/M_low^2 - 1/Lambda^2). (A degenerate "maximal mixing" point mu^2 = M^2 has a massless eigenstate
    and is not admissible);
  - Gamma(p -> e+ pi0) = [m_p/(32 pi)] (1 - m_pi0^2/m_p^2)^2 W0^2 A_R^2 abs(C)^2 (Aoki et al. 2017, eq. (1), one
    operator; inputs sec. 0.4); the route with the shorter lifetime is used. Error budget (rate): hadronic 10 % and
    running 20 % in amplitude, and a factor 2 in amplitude for the O(1) operator normalisation (Fierz, Clebsch and
    sqrt2 conventions): about a factor 6, covered by the factor 10 of the sec. 1.4 rule.
  - At M_low = m_R = 4.518e13 GeV and abs(y y') = 1e-2: route 1 tau = 3.62e30 yr, route 2 tau = 1.45e31 yr; both
    below D7/10 = 2.4e33 yr (margins 663 and 165; repo: NOTES/orch_b4_direct_run1_output.txt). D7 alone requires
    abs(y y') < 1.2e-4 (route 1) at M_S = m_R. The largest heavy-state scale that still discriminates (route 1) is
    2.29e14 GeV = 5.07 m_R. So R-PS can produce observable proton decay: A4p is expected DISCRIMINATING. Under V-mu
    (heavy states at 3 m_R) route 1 gives 2.93e32 yr (margin 8.2 against 2.4e33 yr; 0.82 against the RV-100 threshold
    2.4e32 yr).
  - n-nbar: delta m = lambda_MM w f^3 abs(<nbar|O|n>)/M_6^6. At lambda_MM = f = 0.1, M_6 = m_R, w = 1.18e14 GeV:
    tau_nnbar = 4.7e51 s; at lambda_MM = f = 1 still 4.7e47 s, far above D9/10 = 4.7e7 s. A4n is expected
    NON-DISCRIMINATING (R-PS cannot produce it at m_R either).
- Loops do not generate F violation (a classical global symmetry with no colour or gravitational anomaly).
  Planck-suppressed operators that break global symmetries lie outside the declared action; with
  QQQL/Mbar_Pl^2 the proton lifetime would be ~8e44 yr (repo: NOTES/edit_numbers_run1_output.txt (G)).

### D3. Strong CP at tree level (with P)

- P commutes with J and chi_+, anticommutes with gamma_F, swaps SU(2)_L and SU(2)_R (Phi -> Phi^dag, Sigma ->
  Sigma^dag, Delta_R <-> Delta_L) and maps the menu onto itself (Test LR LR.1; repo theory_symmetry (3)). P-invariance
  of D_F forces Hermitian Dirac family matrices and F_L = F_R. theta_QCD = 0 from P (the f0 kinetic term has no
  F Fdual).
- Reality rule. P forces a coefficient real only if it maps its operator to that operator's own conjugate. It does so
  for Tr(phi~^dag phi) (repo theory_symmetry (3)), so the soft m12^2 is real. It does not for an operator containing
  Delta_R: P maps it to (the conjugate of) an operator containing Delta_L instead, so P only ties the two coefficients
  (c_L = c_R^*) and c_R may be complex. After <Delta_R> such an operator acts as a complex mass term of the doublets.
- The doublet system. The four colour-singlet SM doublets (Y = +1/2 each) are H_1, H_2 in Phi and H_3, H_4 in Sigma
  (the colour-singlet (1,2,2) inside (15,2,2), along the B-L generator); in LR notation H_1 = i sigma_2 phi_1^* and
  H_2 = phi_2, and likewise for Sigma. PQ charges (+2, -2, +2, -2). The Phi-Sigma operators
  O_1 = Tr_2(Phi^dag Sigma^a) X^a_R and O_2 = Tr_2(Phi^dag Sigma^a tau^k_R) X^{a,k}_R, with X^a_R =
  Tr(Delta_R^dag T^a Delta_R) and X^{a,k}_R its SU(2)_R-triplet analogue, are G_PS-invariant, U(1)_F- and
  U(1)_PQ-neutral and, by the reality rule, P-allowed with complex coefficients. At the D5 vev they give independent
  complex (1,3) and (2,4) entries of order w^2 in the doublet mass matrix (Tr_2(Phi^dag Sigma) = H_3^dag H_1 +
  H_2^dag H_4). A bilinear Phi-Sigma term does not exist (1 x 15 contains no singlet). Since Sigma sits at m_R ~ w
  (input (iv)), the light doublet has an O(1) Sigma admixture with a relative phase that no symmetry removes (a
  relative Phi-Sigma rephasing is not a symmetry: the Hermitian Yukawa family matrices are fixed).
- Case PQ-CLOSED (and reading PQ). The doublet mass matrix has real diagonal and (1,2) entries and complex (1,3),
  (2,4) entries. theta-bar = arg det(M_u M_d) with M_u = (Y_u c_1^* + Y_d c_2^* + Y15u c_3^* + Y15d c_4^*)/2,
  M_d = (Y_u c_2 + Y_d c_1 + Y15u c_4 + Y15d c_3)/2 (c the light-doublet direction, sec. 3.1 S3(d)) is then
  generically O(1) at tree level (drafting toy, repo: NOTES/edit_s3_toy_run1_output.txt: structure S-CLOSED-P,
  median distance from {0, pi} 0.48, all 2000 samples above 1e-6; with the Phi-Sigma entries real by hand, or with
  Sigma decoupled, max 5.8e-13). theory.txt C9 and the draft of this protocol took these entries to be real; that holds
  only if the O_1, O_2 coefficients are declared real, an extra input that reading N does not contain. This
  derivation was made at the editing stage; S3(c) certifies the operators and their reality pattern, and S3(d)
  decides.
- Case PQ-OPEN (expected by D1). In addition the alpha_2-type quartic alpha_2 [Tr(Phi~^dag Phi) Tr(Delta_R^dag
  Delta_R) + Tr(Phi~ Phi^dag) Tr(Delta_L^dag Delta_L)] (P maps it to itself, alpha_2 complex) gives a complex (1,2)
  entry, and the PQ-charged Phi-Sigma~ and Sigma-Sigma~ operators fill the remaining entries. theta-bar is generically
  nonzero at tree level, as in the generic LR model with P (Maiezza, Nemevsek, PRD 90 (2014) 095002,
  arXiv:1407.3678; web: physics referee). (The phase enters through the induced doublet admixtures; the simple form
  "3 x the relative phase + arg det(Y_u Y_d)" holds only when M_u ~ Y_u k1 and M_d ~ Y_d k2.)
- Consequence. A10 is expected NOT FORCED in C0 whatever S1(i) finds: theta-bar joins the declared inputs, or an axion
  must be added. Reading PQ does not rescue it at tree level, because O_1 and O_2 are PQ-neutral. Formally (OD5): if
  S1(i) returns PQ-OPEN, A10 is NOT FORCED by the argument of this case with S1(i) as its check, and S3(d) runs only
  under V-PQ; if PQ-CLOSED, S3(d) runs in C0 and decides FORCED for A10.
- Expected: A10 FORCED (and then CONSTRUCTION-SPECIFIC, FIBRE+NCG, DISCRIMINATING by literature, LOOP-OPEN: the
  radiative theta-bar is not computed) only if PQ-CLOSED and S3(d) HOLDS; otherwise NOT FORCED. S3(d) is expected to
  FAIL in every setting in which it runs.

### D4. Heavy vectors

- Exactly 9 heavy vectors: W_R^+- (2 real), three complex X in (3,1,2/3) (6 real), one Z'.
  M2: M_WR = gR w/sqrt2, M_X = g4 w/sqrt2, M_Z'^2/M_WR^2 = 2 + 3 (g4/gR)^2.
  M3: M_WR = gR w/2, M_X = g4 w/2, M_Z'^2/M_WR^2 = 1 + (3/2)(g4/gR)^2.
  With parity, g4 = g3(m_R), gR = g2(m_R): M_X/M_WR = 1.0505, M_Z'/M_WR = 2.3045 (M2) or 1.6296 (M3); massless
  U(1)_Y with sin^2 theta_W(m_R) = 0.3840 (repo theory_gauge_run1_output.txt). M2 at the primary point: M_WR =
  4.518e13, M_X = 4.746e13, M_Z' = 1.041e14 GeV (repo: NOTES/edit_numbers_run1_output.txt (A)). X couples
  quark-lepton currents and conserves B and L separately: no gauge-mediated proton decay (PS-GENERIC).

### D5. Heavy scalars of the M2 carrier

- Delta_R: 60 real, 9 eaten, 51 physical in 7 SM multiplets (s, delta^--, three sextets, two triplets). With the
  general U(1)_F-invariant Delta_R potential (5 quartics) two quartic-independent tree-level sum rules hold (repo
  theory_scalars run2 (A)):
    SR1: m^2(T_-4/3) - m^2(T_-1/3) = (1/2) m^2(delta^--);   SR2: m^2(S_1/3) - m^2(T_-1/3) = (1/2) m^2(S_4/3).
  With S_R present (13 quartics) only SR2 - SR1 survives (run2 (B)): m^2(S_1/3) - m^2(T_-4/3) = (1/2)(m^2(S_4/3) -
  m^2(delta^--)).
- Quantum-number argument (why SR2 - SR1 is PS-GENERIC). At the D5 point the unbroken group is G_SM (x Z2) together
  with the global F + (B-L) = 4B of reading N. An F-violating operator of charge q_F != 0 keeps charge q_F after vev
  insertions (each vev has F + (B-L) = 0), so its quadratic part connects only states of equal SM quantum numbers and
  different 4B. In the Delta_R + S_R + S_L system the only such pairs are the charge -+1/3 colour triplets: T_-1/3 of
  Delta_R and the triplets of S_R and S_L (sextets and singlets exist only in Delta_R, and T_-4/3 has no partner).
  Delta_L, Phi and Sigma are SU(2)_L non-singlets and cannot mix with them at w. SR2 - SR1 contains no T_-1/3 and no
  S triplet, so no F-violating term (I_MM, I_RR, I_SS, I_LL, eps_{ijk} eps_{abcd} Delta_i^{ae} Delta^*_{k,ef}
  Delta_j^{fb} S^{cd} with S = S_R or S_L, or any other) can change it. The same argument shows that the F-neutral
  S_L mixings of C0 (S_L^dag S_R and its quartic dressings) touch only the same triplet block. SR1 and SR2 separately
  fail already in reading N once S_R is present. I_MM contributes nothing at quadratic order (every term with two vev
  insertions puts two equal colour indices into one eps). S5 checks all of this.
- Under V-M1 (hard constraint) the tangent space of the Segre cone at the vacuum has real dimension 10, the gauge orbit
  9: only s is physical (repo run2 (D)).

### D6. Heavy Majorana masses

- For any rank-3 F, H = (c x r)(c x r)^T (x) F has the maximal commutant 24 (RS rem:families): D5 imposes nothing on
  F. M_Ni = f_i w with f_i the singular values of F. Relations among M_N1, M_N2, M_N3: none in C0.
- Ceiling: f(mu) <= sqrt(4 pi) on [m_R, Lambda] for the engine-normalised f (M_N = f w, f = f_Delta/sqrt2; Test LD
  sec. 1.1), with 16 pi^2 df/dt = f (c_f f^2 + 2 y_nu^2 - 45/4 g4^2 - 9/2 gR^2), c_f = 17/2 for the covariant
  Delta_R Yukawa (Test LD sec. 1.2), y_nu(mu) from the C0 trajectory. Drafting value on the MENU-LR two-loop trajectory:
  f(m_R) <= 1.5882, so M_N3 <= 1.877e14 GeV (repo: NOTES/edit_numbers_run1_output.txt (B)); recomputed in B3.
- OUTSIDE-BRIEF: keeping the spectral Majorana normalisation (SR/RESULTS_2026-09-22_independent_audit.md l.90-96:
  g^2 = pi^2/(2 f0), kappa_c^2 = 4 pi^2/(f0 a), Y_M = kappa_c R, a = tr R^dag R) with the composite conventions
  M_WR = gR w/2, M_Ni = (y_Mi/sqrt2) w gives Tr Y_M^dag Y_M = 8 g^2 and sum_i (M_Ni/M_WR)^2 = 16 at Lambda
  (inventory 1.19, "to be checked"; verified symbolically in S10). It is not scored: it re-imports half of the a4
  normalisation whose Dirac half (3 y_t^2 + y_nu^2 = 4 g^2) is falsified (Test A).

### D7. Card T0

- m_nu(M_Z) = eta m_nu(m_R) with eta = kappa(M_Z)/kappa(m_R) from the one-loop SM Weinberg-operator running along the
  two-loop trajectory (the engine's Test A convention); the oscillation data are identified with m_nu(M_Z). Drafting
  values: eta(m_R -> M_Z) = 0.7674 (primary), eta(m_R -> M_t) = 0.7821 (U point) (repo: NOTES/edit_numbers_run1_output.txt
  (A)). The scoping scan (theory_seesaw.py (b)) omitted eta; including it multiplies M_R by eta. N_i thresholds below
  m_R are neglected in eta (declared; effect on M_R below 10 %, estimate).
- For small m_1 the Majorana phases partly cancel the 1/m_1 term of sigma_max(M_R), and the bound falls only as
  ~cap^-0.5 (so eta acts as cap/eta and lowers m_1,min by ~eta^0.47, not by eta). Expected at the primary point
  (V_L = V_CKM, eta(M_Z), f_max = 1.5882, delta central; repo: NOTES/edit_numbers_run1_output.txt (C)):
  m_1,min = 2.864e-3 eV, Sigma_min(NO) = 0.06219 eV; V_L = 1: 2.686e-3 eV, 0.06195 eV; eta(M_t): 2.891e-3 eV;
  eta = 1: 3.243e-3 eV; IO: m_3,min = 7.94e-3 eV, Sigma_min(IO) = 0.1081 eV.
- Against D2' the NO margin is 0.023 - 0.00286 = 20.1 meV (not MARGINAL), and IO points pass D2' too (m_3 >= 7.9 meV).
  Against D2 (reported only) Sigma_min(NO) lies 2.0 meV below 0.0642 eV (D2-TENSION) and IO fails.
- On the accepted set (coarse drafting grid, repo (D)): M_N1 ~ 2e3-4e6 GeV, M_N3 up to the cap: N1 thermal
  leptogenesis impossible (D14). Maximal m_bb on the NO accepted set with m_1 < 0.023 eV: ~24 meV (inside the
  LEGEND-1000 / nEXO reach); with Sigma < 0.0642 eV: ~3.3 meV.
- The bound is texture-dependent: V_L is not fixed by the construction, and a Haar scan may lower it; with a 20 meV
  margin to D2' no T0 variant is expected to flip the T0 label.

### D8. Light-neutrino genericity (C0, F free)

- Casas-Ibarra: any light spectrum is reproduced by some (F, Y_nu) with M_N3 <= cap and every singular value of Y_nu
  below 1. With R = 1 the singular values are sqrt(2 M_i m_i(m_R))/v, so M = s cap (0.01, 0.1, 1) with
  s = min(1, 0.81/max_i(2 cap c_i m_i(m_R)/v^2)), c = (0.01, 0.1, 1), keeps them <= 0.9 (s >= 0.898 at the primary cap,
  repo (H)). So the light sector of C0 predicts nothing beyond "three Majorana neutrinos" (SEESAW-GENERIC).
- Heavy contributions to 0nubb (W_R-N and delta^-- exchange) are suppressed relative to light exchange by
  ~ (M_W/M_WR)^4 (p^2/(M_N m_bb)) ~ 1e-50 or smaller (referee estimates 1e-52, 4e-54): light exchange only.
- Type II with P: v_L ~ (beta_1 k1 k2 + beta_2 k1^2 + beta_3 k2^2)/(rho w) in the usual LR notation
  (<Phi> = diag(k1, k2)), i.e. v_L ~ (beta/rho) x v^2/w = (beta/rho) x 0.51 eV; all three beta terms are
  U(1)_F-invariant, only beta_3 is also PQ-invariant. With beta_1,2 allowed (PQ-OPEN) type II can be comparable to type
  I for beta/rho ~ 1e-2-1 (drafting estimate; cf. Test LR LR.4(i)). Declared nuisance.

### D9. Defects

- pi_2(G/H) = Z: monopoles, M ~ 4 pi M_X/g4^2 ~ 1.9e15 GeV. For M2 (and M1 with H dynamical) the element
  z = (i 1_4, 1, diag(i, -i)) fixes the vev and is not in G_SM on the 16 (repo theory_symmetry (4): mismatch 2.000):
  H = G_SM x Z2, Z2 = (-1)^{3(B-L)}, stable Z2 strings with G mu ~ pi w^2/M_Pl^2 ~ 2.9e-10 (estimate). M3: no strings.
  P: domain walls not bounded by strings. Monopoles formed after inflation overclose, and Z2 strings formed after
  inflation exceed the LVK one-loop bound (4e-15) by five orders and the NANOGrav stable-string bound (~1e-10): the
  history in which PS breaks before the end of inflation, with T_RH < m_R and no PS restoration, is required, and it
  removes both. PS-GENERIC / LR-GENERIC.

### D10. Electroweak vacuum and desert

- Below m_R the theory is the SM plus three gauge-singlet N_i with masses f_i w <= f_max w (unbounded below; in T0
  M_N1 ~ 2e3-4e6 GeV, repo: NOTES/edit_numbers_run1_output.txt (D), and M_N2 ~ 1e7-1e11 GeV, repo:
  NOTES/theory_seesaw_run2_output.txt, without eta), plus the Weinberg operator from the states above each threshold.
  The N_i are gauge singlets, so B1 and B2 are unaffected; their thresholds are neglected in eta (D7).
- lambda_SM < 0 above ~3.2e10 GeV and lambda(m_R) = -0.0086 (repo). Metastable, as for the SM (SEESAW-GENERIC).
  PS-phase boundedness needs lambda(m_R+) + lambda_hs^2/lambda_s > 0: a condition on the declared portals, not a
  prediction.

### D11. Card T2 (type-II dominance with P)

- With P, F_L = F_R = F. If type I is negligible, M_nu(m_R) = v_L F and M_N = w F (v_L defined in the engine
  normalisation M_N = F w). In the charged-lepton mass basis F = U* diag(m(m_R)) U^dag/v_L, so M_Ni = (w/v_L) m_i(m_R)
  and M_Ni/M_Nj = m_i/m_j (the one-loop SM Weinberg running is flavour-universal up to y_tau^2 terms, neglected), and
  the heavy mixing matrix (which diagonalises M_N in the right-handed charged-lepton basis) equals U_PMNS up to the
  Majorana phase convention, exactly iff the charged-lepton mass matrix is Hermitian (V_eR = V_eL). With the generic
  tree-level doublet phase of D3 it is not Hermitian, and the equality holds only up to the left-right charged-lepton
  misalignment (NOT-ASSESSED). LR-generic (Tello, Nemevsek, Nesti, Senjanovic, Vissani 2011, arXiv:1011.3522,
  PRL 106 (2011) 151801; web: bibliographic record; the proportionality statement is from memory of the body).
- Predicted ratios over the D2'-allowed range m_lightest in [0, 0.023] eV (repo: NOTES/edit_numbers_run1_output.txt
  (E), D1 central): NO: M_N1/M_N3 in [0, 0.417], M_N2/M_N3 in [0.1726, 0.4456], M_N1/M_N2 in [0, 0.936]; IO:
  M_N3/M_N2 in [0, 0.419], M_N1/M_N2 in [0.9848, 0.9875]. Over the 3-sigma extremes of the splittings the ends move by
  at most 0.007 (M_N2/M_N3 lower end 0.1659-0.1790).
- Ceiling condition: M_N(heaviest) = (w/v_L) m_heaviest(m_R) <= f_max w, i.e. v_L >= m_heaviest(m_R)/f_max, i.e.
  w/v_L <= f_max w/m_heaviest(m_R): NO at m_1 = 0: v_L >= 0.0411 eV, w/v_L <= 2.87e24 (0.0453 eV and 2.61e24 at
  m_1 = 0.023 eV); IO at m_3 = 0: v_L >= 0.0409 eV, w/v_L <= 2.89e24. With v_L ~ (beta/rho) 0.51 eV (D8) this needs
  beta/rho >~ 0.08.


## 3. Part A: structural predictions (recorded with a proof or a check)

Each row: statement | FORCED | CLASS | TYPE | check | expected label.

- A1. One-step breaking PS -> SM at m_R by the D5 condensate; unbroken group G_SM (x Z2 for M2). No adjoint in the
  menu, so no intermediate stage (Test J.3). | yes | PS-GENERIC (minimal PS) | STRUCTURAL | not re-tested |
  RECORDED.
- A2. Three light Majorana neutrinos; 0nubb occurs, by light exchange only. | yes (rank-3 F) | SEESAW-GENERIC (a
  consequence of D5 plus seesaw) | POSITIVE | D8, B6 | scored in B6.
- A3. No gauge-mediated proton decay. | yes | PS-GENERIC | NULL | D4 | NOT-EXCLUDED (scored in B4).
- A4. Exact baryon number (all orders in perturbation theory; abs(Delta B) in 3Z only by instantons), in two parts
  with one FORCED status:
  - A4p. No Delta B = 1 process: no proton decay in any channel, no Delta B = 1 heavy-scalar process.
  - A4n. No Delta B = 2 process: no n-nbar, no Delta B = 2 heavy-scalar process.
  | yes in reading N iff S1 HOLDS (UNDECIDED iff S1 UNDECIDED) | by S2, per part: CONTRAST -> CONSTRUCTION-SPECIFIC
  (NCG-SHARED); NO-CONTRAST -> PS-GENERIC | NULL | S1, S2, B4 | scored in B4 (expected A4p DISCRIMINATING,
  A4n NON-DISCRIMINATING).
- A5. Heavy-vector content and ratios (D4). | yes given carrier and P | PS-GENERIC | POSITIVE, UNTESTABLE | S4 |
  RECORDED / UNTESTABLE.
- A6. Heavy-scalar spectrum of M2: in C0 (S_R and S_L present) the one quartic-independent sum rule SR2 - SR1 (SR1 and
  SR2 separately only for Delta_R alone); V-M1: only s. | yes given carrier | by S5: SR-PS-GENERIC -> PS-GENERIC;
  SR-NCG -> CONSTRUCTION-SPECIFIC (NCG-SHARED) | POSITIVE, UNTESTABLE | S5 | UNTESTABLE (expected PS-GENERIC).
- A7. Fluctuation tie f_S = F, m_6 = m_10 at Lambda. | no (dropped by the brief; V-FL) | CONSTRUCTION-SPECIFIC
  (NCG-SHARED) | STRUCTURAL | recorded (repo P2_qft.md l.181-182, 288) | RECORDED, OUTSIDE-BRIEF.
- A8. No relation among the heavy Majorana masses in C0; ceiling M_Ni <= f_max w; with P, one F for Delta_L and
  Delta_R. Conditional relations: card T0 (sec. 5.1) and card T2 (sec. 5.2). Spectral relation sum (M_Ni/M_WR)^2 = 16
  at Lambda recorded OUTSIDE-BRIEF. | yes (negative statement) | ceiling LR-GENERIC | STRUCTURAL | S7, S10, B3 |
  RECORDED / UNTESTABLE.
- A9. Defects (D9). | yes given carrier, P and G | PS-GENERIC / LR-GENERIC | CONSISTENCY | S8, B9 | CONSISTENT
  (HISTORY-DEPENDENT).
- A10. theta-bar = 0 at tree level, no QCD axion. | yes in C0 iff S1(i) returns PQ-CLOSED and S3(d) HOLDS; UNDECIDED iff S1(i)'s PQ
  record or S3(d) is UNDECIDED and the other does not exclude it (expected:
  no; D3: PQ-OPEN by D1, and even if PQ-CLOSED the complex Phi-Sigma mixing gives theta-bar = O(1)) | if forced:
  CONSTRUCTION-SPECIFIC (FIBRE+NCG); "no axion" alone LR-GENERIC | NULL | S1(i), S3, B5 | expected NOT FORCED; if
  forced, scored in B5 with flag LOOP-OPEN.
- A11. Family structure: for N_f >= 2 the J-real menu is Sym^2(16) (x) Sym^2(C^n) + Lambda^2(16) (x) Lambda^2(C^n);
  Dirac family matrices general (Hermitian with P), Majorana symmetric; no flavour relation. | yes | NOT-A-PREDICTION |
  STRUCTURAL | S6 | RECORDED.
- A12. No Yukawa relation: the first-order condition with respect to A_PS would force Y_nu = Y_u, Y_e = Y_d (excluded by
  data) and is not imposed (repo NOTES/loopholes_checks_output.txt B2). | yes | NOT-A-PREDICTION | STRUCTURAL |
  recorded | RECORDED.
- A13. Below m_R: the SM, the N_i and higher-dimension operators suppressed by m_R. Only the heavy vectors (and, by
  the card's threshold choice, the menu scalars) sit at m_R. | yes (vectors) | LR-GENERIC | CONSISTENCY | B1 |
  CONSISTENT.

### 3.1 Structural checks (dip_structure.py)

- S1. Global symmetries (decides FORCED for A4). In the fst_check2 basis and in the abstract CC basis of
  theory_symmetry.py, for N_f = 1, 2, 3 (family index carried trivially by pi(A_F), J = J_S (x) complex conjugation):
  (a) U_F(b) and U_PQ(g) for random b, g commute with J_+, J_-, gamma_F, chi_+, chi_- and every element of basis_AF;
  (b) U_F(b) = Ad(u) for u = (e^{-ib} 1_4, 1, 1);
  (c) U D U^dag lies in the menu for 20 random menu elements D, including nonzero (1,2,2), (15,2,2), both (6,1,1),
      (10,1,3), (10,3,1) components and, for N_f >= 2, antisymmetric Dirac family parts (projection residual relative);
      for N_f = 1 also for the Lorentzian menu of the repaired datum (J_-, gamma_F): built as gamma_F x (Euclidean
      menu) (sec. 0.2), with a direct check that each of its basis elements is odd, J_- -real (J_- = gamma_F J_+,
      matrix gamma_F C) and gamma_F-Krein-self-adjoint, and that its real dimension is 272; for U commuting with
      gamma_F the Lorentzian result then follows from the Euclidean one, and both are printed;
  (d) block phases as in D1;
  (e) Tr D^{2k} (k = 1..4) and Tr exp(-D^2) invariant under D -> U D U^dag, and the inner fluctuation sum_i a_i [D, b_i]
      with random a_i, b_i in pi(A_F) maps covariantly. (The trace invariance holds for every unitary: a sanity check,
      not a symmetry test; the content is in (c) and (i));
  (f) the fermionic bilinear <J xi, D xi> is invariant under xi -> U xi, D -> U D U^dag for random xi;
  (g) the D5 block has F = -2, B-L = +2 (B-L from the su(4) generator diag(1,1,1,-3)/3 acting by commutator), is
      annihilated by F + (B-L), and F + (B-L) = 4B on the 16 (quarks 4/3, leptons 0);
  (h) print the (F, PQ, B-L, T3R) charge table of every menu irrep and of the operators I_SS, I_RR, I_LL, the
      F-violating Yukawa S_R^dag (4,2,1)(4,2,1), I_MM, S_L S_R^dag, Delta_L^dag Delta_R, the three beta-type
      quartics, Tr(phi~^dag phi) and O_1, O_2, O_3 of S3(c);
  (i) configuration-space covariance (N_f = 3, abstract CC basis, seed 20260928), for two data in the CC ansatz,
      both with a random rank-3 complex symmetric F on the nu_R line only (one-sided vacuum) and entries O(1):
      - (P) the C0 datum: random Hermitian Y_u, Y_d (linearly independent) and Hermitian (15,2,2) family matrices on
        both slots;
      - (noP) the V-noP datum: the same with random complex, non-Hermitian matrices.
      U_F must pass for both. The PQ record that fixes reading N's potential and A10 in C0 is that of (P); the record
      of (noP) is used under V-noP; both are printed. K13(a) uses (P). With S(X) = X_sa + J X_sa J^-1 and
      X_sa = (X + X^dag)/2:
      - V1 = the real span of S(a [D, b]) for a, b over a real basis of pi(A_F);
      - V2 = the real span of V1 and of S((J a J^-1)[A, J b J^-1]) for 2000 random A in V1 and random a, b in the
        basis;
      - U-covariance: require (U D U^dag - D) in V2 and U V2 U^dag = V2. The residual is the sine of the largest
        principal angle, i.e. the largest singular value of (1 - Q Q^T) Q' with Q, Q' orthonormal real bases of V2 and
        of U V2 U^dag (scipy.linalg.subspace_angles is acceptable), never the arccos of a cosine; for the vector
        (U D U^dag - D) it is the norm of its component outside V2 divided by its norm;
      - numerical ranks: the number of singular values above 1e-10 times the largest; (i) is UNDECIDED unless the
        singular spectrum has a gap of at least 1e4 at that cut and the rank of V2 is unchanged when 500 further
        second-order samples are added;
      - U = U_F(b): must pass; U = U_PQ(g): PQ-CLOSED iff the residual is <= 1e-9, PQ-OPEN iff > 1e-3, UNDECIDED
        otherwise. PQ decisions are statements about the linear hull (necessary for covariance of the configuration
        space, which is not a linear space); PQ-CLOSED is taken as sufficient for fixing reading N's potential
        (declared);
      - controls inside (i) (colour-universal D_F, no (15,2,2) parts): N_f = 1 with scalar y_u != +-y_d (both y_+-
        nonzero) must give PQ-CLOSED; N_f = 1 with y_u = y_d must give PQ-OPEN (the span y H is not complex); a
        three-family D_F with Y_u = Y_d must give a V1 Dirac part equal to Y (x) H;
      - print the PS decomposition (multiplicities of each irrep, by the three PS Casimirs) of V1 and V2 for the
        three-family D_F (reported, never adopted: the sec. 1.3 table fixes C0's fields).
  Tolerances (relative Frobenius residuals): 1e-11 for (a), (b), (d)-(g); 1e-10 for (c); 1e-9 for (i).
  Label (it decides A4 and uses U_F only): HOLDS iff every U_F residual of (a)-(f), every residual of (g), in both
  bases for all N_f, and the U_F residual of (i) are at or below their tolerances; the U_PQ residuals of (a)-(f) are
  printed with the PQ record; UNDECIDED iff some of these U_F or (g) residuals exceeds its tolerance and none exceeds
  1e-4, or (i) is UNDECIDED by the rank rule; FAILS iff some of these U_F or (g) residuals exceeds 1e-4. The PQ record of (i) is reported separately (it decides reading N's
  potential and A10, not A4). Because U_F-covariance is a theorem (sec. 0.2), a FAILS or UNDECIDED result for U_F is
  first examined for a bug under rule 10; if no bug is demonstrated, the label stands with the consequence of sec. 1.2
  (FAILS: reading N imposes nothing beyond G_PS (x P) and A4 is NOT FORCED).
- S2. Specificity of A4. On the MENU-LR fields construct the F-violating gauge invariants I_SS = eps S_L S_R,
  I_RR = eps S_R S_R, I_LL = eps S_L S_L, the F-violating Yukawa S_R^dag (4,2,1)(4,2,1) (and its P-image with S_L),
  and I_MM. For each: gauge invariance under 20 random group elements (relative residual <= 1e-12); its F charge from
  the U(1)_F action (-4, -4, -4, +4, -8; <= 1e-12); a nonzero B-violating component (for the three mass terms the
  diquark-leptoquark mixing entry; for the Yukawa route, the S_R colour-triplet component couples to a diquark through
  one Yukawa and to a leptoquark bilinear through the other; for I_MM the <nu nu>(uu)(dd)(dd) coefficient). Control:
  the F-neutral invariant S_L S_R^dag has F charge 0 (<= 1e-12). For a card with P (C0), each Delta B = 1 route is also
  built in P-symmetrised form (the operator plus its P image; P-invariance <= 1e-12 relative) and must keep a nonzero
  Delta B = 1 component; A4p is CONTRAST (reference model R-LR, sec. 1.4) only if some route passes in that form.
  Labels, per part of A4:
  - A4p: CONTRAST iff at least one Delta B = 1 route (I_SS, I_RR, I_LL or the Yukawa route) passes;
  - A4n: CONTRAST iff I_MM passes;
  - UNDECIDED iff no route of that part passes and some residual lies in (1e-12, 1e-6]; NO-CONTRAST otherwise.
  Under V-noP (no S_L) S2 uses I_RR and the Yukawa route for A4p; under V-M3 (no Delta) A4n has no renormalisable
  mediator.
- S3. Parity and tree-level theta-bar (decides FORCED for A10).
  (a) P = Gamma6 Gamma7 Gamma8 (fst_check2 basis, as LR.1): [P, J] = 0, P gamma_F P^-1 = -gamma_F, [P, chi_+] = 0, P
      maps the N_f = 3 menu onto itself, P U_PQ(g) P^-1 = U_PQ(-g) (<= 1e-12). Always run.
  (b) P-invariant D_F <=> Hermitian Dirac family matrices and equal L/R Majorana matrices. Always run.
  (c) Operator certification (always run). Construct explicitly (Phi a 2x2 complex matrix; Sigma^a, a = 1..15, 2x2
      complex matrices; Delta_R, Delta_L complex symmetric 4x4 matrices with an SU(2) triplet index) the operators
      O_1 = Tr_2(Phi^dag Sigma^a) X^a_R, O_2 = Tr_2(Phi^dag Sigma^a tau^k_R) X^{a,k}_R and O_3 = Tr(Phi~^dag Phi)
      Tr(Delta_R^dag Delta_R), and the soft term O_0 = Tr(Phi~^dag Phi). Verify: G_PS invariance (20 random elements,
      <= 1e-12 relative); U(1)_F charge 0; U(1)_PQ charges abs 4 for O_0 and O_3, 0 for O_1 and O_2; P maps O_0 to its
      own conjugate, and maps O_1, O_2, O_3 to operators that contain Delta_L and not Delta_R (<= 1e-12); at the D5 vev
      O_1 and O_2 are nonzero, linearly independent bilinears in the doublets with support on the (1,3) and (2,4)
      entries (printed). Label STRUCTURE-CERTIFIED iff all hold. Otherwise, after a
      rule-10 bug check, an operator that fails G_PS invariance or U(1)_F neutrality is dropped (the entries it alone
      fills are zero), each entry's reality follows the P-mapping result, and the label NOT-CERTIFIED is reported. The parametrisation of S3(d) takes each entry's
      reality from this check: an entry is real iff every operator that fills it is mapped by P to its own conjugate
      (or is Hermitian), complex otherwise.
  (d) Tree-level theta-bar in the light-doublet reduction. Runs in C0 only if S1(i) returns PQ-CLOSED, and always
      under V-PQ (OD5).
      - Reduction (analytic). Units w = 1. After <Delta_R> = (w/sqrt2) e_nu e_nu^T (made real by a U(1)_F x U(1)_{B-L}
        rotation), the terms of the potential quadratic in the four doublets H = (H_1, H_2, H_3, H_4) of D3 form
        H^dag M^2 H with M^2 a 4 x 4 Hermitian matrix. Terms with more than two doublets, the induced Delta_L vev and
        the induced heavy-doublet vevs change the doublet phases only at relative order (v/w)^2 = 4.3e-24 and are
        dropped; no other field mixes with the doublets at quadratic order (SU(2)_L is unbroken at w).
      - Parametrisation (PQ-CLOSED and V-PQ; from S3(c)): diagonal entries real, uniform in [0.2, 1.2] (heavy
        doublets at ~m_R before tuning); (1,2) = m12^2 real (soft term (iii)), uniform in [-0.3, 0.3]; (1,3) and (2,4)
        independent, complex if S3(c) certifies them so, real and imaginary parts uniform in [-0.3, 0.3]; all other
        entries zero (PQ).
      - Tuning (declared input (ii)). The Tr(Phi^dag Phi) mass (a common shift of the (1,1) and (2,2) entries) is
        solved by 200 bisection steps so that the smallest eigenvalue of M^2 is zero. A sample whose shifted matrix has
        its second eigenvalue below 0.01, has no root in [-5, 5], or has a null-vector residual abs(M^2 c) > 1e-12 is
        redrawn; the redraw count is printed. The light doublet is the normalised null vector c (overall phase fixed by
        hypercharge); the vevs are <H_a> = c_a v/sqrt2.
      - Mass matrices (CC ansatz, LR notation, quark rows): M_u = (Y_u c_1^* + Y_d c_2^* + Y15u c_3^* + Y15d c_4^*)/2
        and M_d = (Y_u c_2 + Y_d c_1 + Y15u c_4 + Y15d c_3)/2 (the common factor v/sqrt2 drops out of the phase), with
        Y_u, Y_d, Y15u, Y15d random Hermitian (P), entries uniform in [-1, 1] in real and imaginary parts
        (antisymmetric imaginary parts included). theta-bar = arg det(M_u M_d); d = min(abs(theta-bar),
        abs(pi - abs(theta-bar))).
      - 2000 samples (seed 20260928 + 3), double precision (every quantity is O(1) in these units; drafting toy:
        resolution ~2e-13).
      - Labels: HOLDS iff d <= 1e-10 in every sample; FAILS iff d > 1e-6 in at least one sample; UNDECIDED otherwise.
        Recorded: the distribution of d, the fraction above 1e-6, the fraction at pi (theta-bar = pi is CP-conserving
        but physically excluded; the declared sign is 0), and the same computation with the (1,3), (2,4) entries real
        by hand and with Sigma decoupled ((1,3) = (2,4) = 0) (both recorded, never decisive).
      Negative and positive controls: K11(a), K11(d), K11(e).
- S4. Heavy vectors: explicit 21 generators on the M2 carrier ((10,3) part of Sym^2(C^8), H -> T H + H T^T) and on
  the M3 carrier (C^4 (x) C^2); 12 massless and 9 massive; ratios as D4; reproduces heavy_spectrum (control K3).
- S5. Heavy scalars (decides CLASS for A6):
  (i) the theory_scalars computation (re-implemented) for Delta_R alone and for H = Delta_R + S_R: number of
      independent U(1)_F-invariant quartics (expect 5 and 13), the mass-function fits, the sum rules as exact
      rationals (SR1, SR2 for Delta_R alone; SR2 - SR1 with S_R);
  (ii) C0 content: add S_L (a second (6,1,1)) with the F-neutral bilinear S_L^dag S_R and the F-neutral quartics
       Tr(Delta^dag Delta) S_L^dag S_R and (Delta^dag T^a Delta)(S_L^dag T^a S_R), random complex coefficients (seed
       20260928 + 5);
  (iii) R-PS: add with random complex coefficients I_MM, I_RR, I_SS, I_LL and Q_4 = eps_{ijk} eps_{abcd}
       Delta_i^{ae} Delta^*_{k,ef} Delta_j^{fb} S^{cd} for S = S_R and S = S_L (each checked gauge-invariant,
       <= 1e-12, and F-charged);
  (iv) verify: every quadratic term added in (ii)-(iii) has support only in the charge -+1/3 colour-triplet block at
       the D5 point (relative weight outside <= 1e-10); SR2 - SR1 holds with (ii) and with (ii) + (iii) (exact-rational
       fit residual <= 1e-9); I_MM leaves every mass^2 unchanged (<= 1e-9 relative); V-M1 tangent/orbit dimensions
       (10, 9).
  Labels: SR-PS-GENERIC iff SR2 - SR1 holds in (ii) and in (ii) + (iii); SR-NCG iff it holds in (ii) and fails in
  (ii) + (iii); SR-BROKEN iff it fails already in (ii) (then A6 records no sum rule in C0).
- S6. Family menu: dimensions 272, 1056, 2352 for N_f = 1, 2, 3 (computed, not only the formula
  272 n(n+1)/2 + 240 n(n-1)/2); the antisymmetric blocks are i x (Lambda^2(16)); the colour-universal (1,2,2)
  direction with an antisymmetric family matrix lies in the menu (repo K4 reproduced).
- S7. No heavy-Majorana relation: for 50 random complex symmetric F of each rank 1, 2, 3 (N_f = 3), commutant_dim of
  (c x r)(c x r)^T (x) F is 24; the singular values of F are arbitrary positive triples (50 random triples realised).
  Controls on the recorded two-family cases: 24 (common line), 13 (different lines), 23 (one colour line, different
  weak lines) (RS rem:families). Label NO-RELATION iff all 24. (RS rem:families is a theorem: S7 can fail only by a
  bug; its negative controls 13 and 23 are what give it content.)
- S8. Z2 matter parity: z fixes the M2 vev, multiplies the M3 vev by -1, is not in G_SM x <(-1,-1,-1)> acting on the
  16 (min mismatch >= 1), and z^2 lies in G_SM. Label Z2-STRINGS(M2) / NONE(M3).
- S9. Recorded (does not affect labels): the real span of first-order fluctuations sum a[D_F, b] for a colour-dependent
  Dirac block K = diag(1,1,1,k) (k = 3) (x) weak structure plus the nu_R Majorana line, decomposed by the three PS
  Casimirs. Label NATIVE iff (15,2,2) appears (CCvS 2013 claim, never recomputed in the repo; inventory 1.13(d)).
- S10. Recorded: sympy verification of the OUTSIDE-BRIEF relation of D6 from the audit formulas.


## 4. Part B: numerical items scored against data (dip_run.py)

- B1. Parity scale and heavy vectors. Compute m_R (root of 1/g1^2 - 0.6/g2^2 - 0.4/g3^2 = 0 on the SM trajectory;
  with V7 on as in sec. 1.6), g2, g3, y_t, lambda at m_R, w, M_WR, M_X, M_Z' (M2 and M3), sin^2 theta_W(m_R), over U;
  report V-mu (x3) and V-noP (m_R undetermined: N/E). CLASS: m_R NOT-A-PREDICTION (rule 1: surplus 0; its value is the
  LR-generic D-parity scale); ratios PS-GENERIC. Rule: CONSISTENT iff, at the most favourable U point (sec. 7), M_X exceeds the
  D12 K_L bound g4(m_R) x 1.28e6 GeV and M_WR, M_Z' exceed the D12 collider bounds; otherwise INCONSISTENT. Every U
  point at which a bound fails is reported. Expected: CONSISTENT by seven orders.
- B2. Cutoff and perturbativity. Two-loop PS gauge running from m_R per content (MENU-LR primary; MIN-LR, COMP-LR
  (= Test LR's LR0) variants), with the Yukawa treatment of the sec. 1.3 table: Lambda where g4 = gL, g(Lambda), the
  largest gauge coupling on [m_R, Lambda]. CLASS NOT-A-PREDICTION. Rule: CONSISTENT iff, at the most favourable U
  point (sec. 7), m_R < Lambda < Mbar_Pl and every gauge coupling < 2 on [m_R, Lambda]; every U point at which a
  condition fails is reported. Expected (MENU-LR): Lambda = 1.3527e15 GeV, g(Lambda) =
  0.5808 at two loops; 1.4352e15 GeV, 0.5735 at one loop (repo: NOTES/edit_numbers_run1_output.txt (B)). The effect of
  f on the two-loop Yukawa trace is omitted (it enters ps_rhs only with has_s = True, which C0 does not use; percent
  level on a NOT-A-PREDICTION quantity).
- B3. Majorana ceiling. f_max(m_R) = the largest f(m_R) with f(mu) <= sqrt(4 pi) on [m_R, Lambda] for the
  engine-normalised f (M_N = f w, f = f_Delta/sqrt2), beta of D6 with c_f = 17/2, gauge couplings and y_nu(mu) from the
  B2 primary trajectory. M_N3 <= f_max w. Over U. Also recorded: c_f = 4 (M3) and the ceiling sqrt(2 pi) (sqrt(4 pi)
  on f_Delta). CLASS LR-GENERIC; UNTESTABLE. Feeds T0 and T2. Expected 1.5882 (M_N3 <= 1.877e14 GeV), 2.1275, 1.4723.
- B4. Baryon number. Prediction from A4: tau_p = tau_nnbar = infinity (perturbatively). Rules: A4p is EXCLUDED iff a
  published discovery (>= 5 sigma) of any Delta B = 1 nucleon-decay channel exists; A4n iff one of n-nbar oscillation or
  of a Delta B = 2 dinucleon decay exists; otherwise NOT-EXCLUDED against D7-D9 (current: none). DISCRIMINATING by the sec. 1.4 rule, separately for A4p (p -> e+ pi0 by routes 1 and 2 of D2) and
  for A4n (n-nbar via I_MM), for C0 and for every model-choice variant's content. Also recorded: the R-PS rates at
  abs(y y') in {1, 1e-2, 1e-4} for both routes, the coupling bound implied by D7, the largest heavy-state scale that
  discriminates, and the n-nbar lifetime at lambda_MM = f = 1. Expected: A4p DISCRIMINATING (3.62e30 yr against
  2.4e33 yr), A4n NON-DISCRIMINATING (4.7e51 s against 4.7e7 s). Also reported, never decisive: the DISCRIMINATING
  outcome under the factor-100 threshold (rule variant RV-100) for C0 and for every model-choice variant, and the
  reading-N overall label that RV-100 would give (expected: V-mu at 3 m_R NON-DISCRIMINATING under RV-100, hence A4p
  FRAGILE and reading-N label ACCOMMODATING under RV-100).
- B5. Strong CP. Scored only if A10 is FORCED. Prediction: theta-bar_tree = 0, d_n at the CKM level (~1e-32 e cm, from
  memory), no QCD axion. Rules: EXCLUDED iff a nonzero d_n is measured (> 5 sigma) or a QCD axion is discovered;
  NOT-EXCLUDED otherwise (D10, D11). DISCRIMINATING recorded as LITERATURE (D3). Flag LOOP-OPEN. If A10 is NOT FORCED,
  B5 is labelled NOT-A-PREDICTION (theta-bar declared) and the V-PQ result of S3(d) is reported.
- B6. Light-neutrino map (C0).
  (a) Reachability. Grid: both orderings; m_lightest in {0, 1e-4, 1e-3, 1e-2, 3e-2, 0.1} eV; Majorana phases on a
      4 x 4 grid; D1 central. Construction: (F, Y_nu) by Casas-Ibarra with R = 1 and M = s cap (0.01, 0.1, 1),
      s = min(1, 0.81/max_i(2 cap c_i m_i(m_R)/v^2)), c = (0.01, 0.1, 1) (largest singular value of Y_nu <= 0.9).
      Checks: the round trip (<= 1e-10), every singular value of Y_nu <= 1, M_N3 <= cap. REACHABLE-ALL iff every point
      passes. A failure is a bug (for R = 1 a small enough s always exists) and makes the run BROKEN; RESTRICTED is not
      a possible outcome, and no item is classified after the run.
  (b) m_bb bands (light exchange): NO over m_1 in [0, 0.023] eV (D2') and all phases, IO over m_3 in [0, 0.023] eV.
      Rule: EXCLUDED iff the band's lower end exceeds 0.122 eV (D6) for both orderings; otherwise NOT-EXCLUDED.
  (c) Cosmology: EXCLUDED iff for both orderings the generic minimum (m_lightest = 0) violates D2' at the most
      favourable 3-sigma point; otherwise NOT-EXCLUDED. D3 reported beside it. IO's conflict with D2 (0.0989 eV >
      0.0642 eV) is recorded as generic and prior-mixed. (By K12 no admissible row can exclude the generic minimum;
      B6(c) is kept as the record of the comparison.)
  CLASS SEESAW-GENERIC throughout.
- B7. Card T0: sec. 5.1.
- B8. Electroweak vacuum: mu_inst (SM lambda zero crossing), lambda(m_R), min lambda on [M_t, m_R] over U. RECORDED,
  SEESAW-GENERIC.
- B9. Defects: monopole mass, G mu (M2), the consistency condition of D9. Rule: A9/B9 is CONSISTENT iff a history
  exists in which PS breaks before the end of inflation, with T_RH < m_R and no PS restoration, compatible with every
  D13 row; it is flagged HISTORY-DEPENDENT iff monopoles or Z2 strings formed after inflation would violate a D13 row
  (expected: yes, by five orders in G mu against LVK). A9 can never be INCONSISTENT on its own.
- B10. Card T2: sec. 5.2.


## 5. Conditional cards

### 5.1 Card T0: the texture with data-fixed heavy Majorana masses

- Inputs. m_R, gR, y_t(m_R) from B1 (primary point); m_t(m_R) = y_t(m_R) v/sqrt2; light up masses
  m_q(m_R) = r_q s m_t(m_R), s = exp(-(3/2) Int_{M_t}^{m_R} y_t^2 dt/16 pi^2) (one-loop Yukawa-ratio running; the
  M_Z -> M_t step is neglected); M_D = V_L^dag diag(m_u, m_c, m_t) V_L, V_L = V_CKM (primary); w = sqrt2 m_R/gR;
  cap = f_max w with f_max from B3; eta = eta(m_R -> M_Z) (D7); D1 oscillation data identified with m_nu(M_Z).
- Light matrix: m_nu(M_Z) = U* diag(m_1, m_2, m_3) U^dag with U the standard PMNS matrix times diag(1, e^{i a21/2},
  e^{i a31/2}) (the theory_seesaw.py convention); m_nu(m_R) = m_nu(M_Z)/eta. Seesaw at the single scale m_R:
  M_R = -M_D^T m_nu(m_R)^{-1} M_D; heavy masses = singular values of M_R. Thresholds between M_N1 and m_R neglected
  (declared; effect on M_R below 10 %, estimate).
- Scan (OD3):
  - Primary settings (NO and IO, V_L = V_CKM, U central): m_lightest on a 400-point log grid in [1e-6, 0.1] eV; at
    each m_lightest (a21, a31) on a 90 x 90 grid and a Nelder-Mead polish (xatol 1e-7, fatol 1e-3, maxiter 2000) from
    the best 5 grid points; delta at the D1 central value. These settings supply the accepted-set ranges.
  - Every setting: m_lightest,min is refined by bisection (brentq) in log10 m_lightest with tolerance 1e-4 on
    g(m) = ln(min over phases of sigma_max(M_R)/cap), bracketed by the first accepted grid point and the grid point
    just below it where a grid exists, and by [1e-6, 0.1] eV otherwise, with the same phase minimisation at each step.
    If g(0.1 eV) > 0 the setting's accepted set is empty (m_lightest,min = none, and the setting counts as excluded).
    If g(1e-6 eV) <= 0, m_lightest,min is recorded as < 1e-6 eV. After the root is found, g is evaluated at 6
    log-spaced points on each side, in [1e-6 eV, 0.999 m_min] and [1.001 m_min, 0.1 eV]; if a point below is accepted
    or a point above is rejected, the setting is re-run on the full 400-point grid, m_lightest,min is the refined first
    accepted grid point, and the setting is flagged NON-MONOTONE (reported). The refined
    value is the one reported and scored; the grid supplies the ranges.
  - U points (sec. 1.6), NO only, bisection only: 10 D1 extremes, r_u +-, r_c +-, SM loops 1 and 3, alpha_s +-, M_t +-,
    V7, eta(M_t), and the favourable corner (23 settings). The most favourable U point is the minimum of m_1,min over
    these settings. IO is decided at the primary point; only if IO fails D2' there is it re-run over the same U points.
  - C variants, NO only, bisection only: V_L = 1; 50 Haar-random V_L (default_rng seed 20260928 + 7), each with a
    45 x 45 phase grid and 3 polishes; f_max in {1.0, 1.4723, sqrt(4 pi) at m_R only}; eta = 1; M3 (w = 2 m_R/gR,
    f_max from c_f = 4); V-mu x 2 (8 settings plus 50 draws). The Haar variant's T0 label is computed on the union of
    the 50 accepted sets (most favourable: the minimum of the 50 values of m_1,min); the fraction of draws that are
    individually T0-EXCLUDED is reported.
- Accepted set A = {points with sigma_max(M_R) <= cap}. Outputs per ordering: m_lightest,min (refined) and the full
  accepted m_lightest set; Sigma at m_lightest,min; the m_bb range on A with m_lightest < 0.023 eV and, reported, with
  Sigma < 0.0642 eV; M_N1, M_N2, M_N3 ranges on A; the fraction of A with M_N1 >= 1e9 GeV.
- Labels (OD1):
  - T0-EXCLUDED iff A is empty, or no point of A at the most favourable U point passes D2' (NO: m_1 < 0.023 eV; IO:
    m_3 < 0.023 eV, with the ordering rule of sec. 0.5); T0-ALLOWED otherwise.
  - Flags: MARGINAL iff 0.023 eV - m_lightest,min(NO) < 3e-3 eV at the primary point; D2-TENSION iff Sigma_min(NO) >
    0.0642 eV - 0.003 eV at the primary point (reported, not a verdict); NO-ONLY iff no IO point of A passes D2';
    NO-N1-LEPTOGENESIS iff M_N1 < 1e9 GeV on all of A (D14); D2'-ORDERING (sec. 0.5); FRAGILE iff a T0 variant
    changes T0's tuple (sec. 7).
  - Recorded predictions for the kill list: m_lightest,min and Sigma_min per ordering; the maximal m_bb on A with
    m_lightest < 0.023 eV (expected ~24 meV, NO) and with Sigma < 0.0642 eV (expected ~3.3 meV).
- CLASS PS-GENERIC (SO(10)-inspired texture on a PS gauge group), FORCED = CONDITIONAL. T0 never changes the overall
  label.

### 5.2 Card T2: type-II dominance (OD4)

- Inputs: D1/D1' (central and the one-at-a-time 3-sigma extremes of Dm21^2, Dm31^2 (Dm32^2 for IO)), eta, f_max and w
  from B1/B3.
- Outputs: the ratio bands M_Ni/M_Nj = m_i/m_j over m_lightest in [0, 0.023] eV (D2') for both orderings; the heavy
  mixing matrix (U_PMNS at D1 central, with the Hermiticity caveat of D11); the ceiling condition v_L >=
  m_heaviest(m_R)/f_max, i.e. w/v_L <= f_max w/m_heaviest(m_R), and M_N(heaviest) <= f_max w.
- Expected (D11): NO M_N1/M_N3 in [0, 0.417], M_N2/M_N3 in [0.173, 0.446]; IO M_N3/M_N2 in [0, 0.419], M_N1/M_N2 in
  [0.985, 0.987]; v_L >= 0.041 eV, w/v_L <= 2.9e24.
- CLASS LR-GENERIC, FORCED = CONDITIONAL, TYPE POSITIVE, UNTESTABLE (the heavy states are at <= 1.9e14 GeV). Label
  RECORDED / UNTESTABLE. T2 never changes the overall label.


## 6. Controls (all must PASS before any label counts)

- K0. Hashes and versions: the protocol prefix (rule 1, marker unique), every file that rules 3-4 list as imported,
  re-implemented or read (the two "not imported" files and the cited K8 reference are recorded, not checked), and the
  runtime versions of rule 5.
- K1. Parity scale: the SM two-loop root reproduces jl_fits 'LR|central' m_R = 4.51803e13 GeV and gL = gR = 0.540744
  to relative 1e-4; the dip_common eta routine reproduces eta(m_R -> M_Z) = 0.7674 and eta(m_R -> M_t) = 0.7821 to
  1e-3 relative (drafting values, NOTES/edit_numbers_run1_output.txt (A)).
- K2. Seesaw arithmetic (a unit and convention control of m = y^2 v^2 eta/(2 M_N), the formula used in B6 and T0):
  with the pt_A_run.json central values it reproduces m_nu3_min = 0.070656 eV to 1e-6. It does not test the eta
  routine: Test A's SM segment runs with its fitted M_t = 181.74 GeV (pt_A_run.json central), so its eta_W SM part
  (0.7385) is not comparable with DIP's trajectory.
- K3. Heavy vectors: S4's mass matrices reproduce heavy_spectrum for both carriers ('general' for M2, 'composite' for
  M3) to 1e-9 relative (12 massless, 9 massive).
- K4. Finite geometry: J^2 = +1, J gamma_F = -gamma_F J, J chi_+ J^-1 = -chi_+, J chi_- J^-1 = +chi_-, order zero for
  the CC assignment <= 1e-12, real dim pi(A_F) = 40, anti-Hermitian part 22 (reproduces
  NOTES/inv_family_menu_check_run1_output.txt); one-family menu 272.
- K5. Casas-Ibarra round trip <= 1e-10 on 10 random points.
- K6. From D1 central values (three significant figures): Sigma_min(NO) = 0.0588 eV, Sigma_min(IO) = 0.0989 eV,
  Sigma(NO, m_1 = 0.023 eV) = 0.103 eV, Sigma(IO, m_3 = 0.023 eV) = 0.132 eV; hence D3 (0.163 eV) is weaker than D2'
  in both orderings.
- K7. MENU-LR bookkeeping: ps_gauge_coeffs(FERMIONS_PS, MENU-LR) returns b = (4/3, 26/3, 26/3) exactly (<= 1e-12);
  the one-loop Lambda is 1.4352e15 GeV for MENU-LR and 1.435e15 GeV for the Test LR content (theory_lambda) to 1e-3
  relative, with g(Lambda) = 0.5735 (MENU-LR) against 0.5340 (Test LR content) to 1e-3 relative; the Test LR value
  lies within 2 % of jl_fits 'LR|V1 (PS gauge one loop)'.
- K8. T0 pipeline in scoping mode (eta = 1, V_L = 1, f_max = 1.0, w = sqrt2 x 4.5180e13/0.540761 GeV, D1 central,
  delta central): the bisection-refined m_1,min lies in [0.97, 1.00] x 3.69e-3 eV, and the first accepted point of
  the 400-point grid (located by bisection over the grid index, each point with the full 90 x 90 phase grid and
  polish) lies in [1.00, 1.03] x 3.69e-3 eV. Reference values: 3.660e-3 eV (0.992) and 3.7276e-3 eV
  (1.010), grid index 285 (NOTES/referee_k8_grid_check_run1_output.txt; NOTES/edit_numbers_run1_output.txt (C)).
- K9. U_F(b) = Ad(u) (<= 1e-12) and F = +1 on all 16 particle states, -1 on the antiparticles.
- K10. PQ control (known result, RS prop:doublet): in the one-family arena (phi in M_2(C), H = w e_nu e_nu^T) the
  spectral invariants are unchanged under phi -> e^{i alpha} phi (<= 1e-12).
- K11. Controls of the theta-bar and menu machinery (2000 samples each, S3(d) method):
  (a) Hermitian Yukawas replaced by non-Hermitian random ones, every M^2 entry real: d > 1e-3 in at least 90 % of
      samples (drafting toy 99.9 %; NOTES/edit_s3_toy_run1_output.txt);
  (b) I_MM reproduces theory_scalars run2 (E) (gauge invariance <= 1e-12 relative, charge 4 x charge(Delta),
      coefficient 5.66 to 1e-3);
  (c) a random non-menu Hermitian operator is NOT mapped into the menu by the projection used in S1(c) (residual
      > 0.1);
  (d) the (1,3), (2,4) entries real by hand and a complex alpha_2-type term added by hand to the (1,2) entry: d > 1e-6
      in at least 50 % of samples (shows that S3(d) can fail; drafting toy 100 %, NOTES/edit_s3_k11d_run1_output.txt);
  (e) every off-diagonal entry real: d <= 1e-10 in every sample (shows that S3(d) can hold; drafting toy max 2.1e-13).
- K12. Admissibility: D2' (allows m_lightest = 0), D2 (0.0642 eV) and D3 (0.163 eV) allow Sigma_min(NO) of K6 and D4
  (0.053 eV) does not; D2' is classified decisive for three-neutrino predictions, D2 REPORTED (prior mixing, OD1), D3
  secondary.
- K13. Negative controls of the covariance and charge machinery:
  (a) S1(i) applied to the family rephasing U_fam = e^{i theta} on the family-1 particle states and e^{-i theta} on
      their J-images (theta = 1.0; it commutes with J, gamma_F, chi_+-, and pi(A_F), so it passes S1(a)) must return
      non-closed (residual > 1e-3): it shows that S1(i) separates symmetries from rephasings of the family matrices;
  (b) the F-charge routine of S2 returns 0 for S_L S_R^dag and -4 for I_SS (<= 1e-12).
- A failed control makes the run BROKEN (rule 10).


## 7. Variation sets

- U (sec. 1.6): enters every predicted interval of B1, B2, B3, B6, T0 and T2; the exclusion and consistency rules use
  the most favourable point, i.e. the extreme over the one-at-a-time settings (and, for T0, the favourable corner).
- R (reading variants V-G, V-PQ). The overall label is computed separately under each by sec. 8.3 and printed in the
  verdict line next to the primary label. They never raise FRAGILE and never change a primary label.
- C (model-choice variants). Each is run for every item it can affect, and for A4 in every case. For each item the
  tuple (FORCED, CLASS with its sub-flag, TYPE, DISCRIMINATING, label) is recomputed with that variant's content.
  FRAGILE is raised on the item iff some component of the tuple differs from its C0 value. An item that is not
  evaluable under a variant (N/E, for example T0 under V-noP) is reported N/E and gets no FRAGILE from it. A C-variant
  never changes a primary label.

  | variant | kind | items re-evaluated | expected effect |
  |---|---|---|---|
  | V-G | reading | all; overall label | ACCOMMODATING (A4 NOT FORCED); printed in the verdict line; no FRAGILE |
  | V-PQ | reading | A10, B5; overall label | S3(d) expected FAILS (O_1, O_2 are PQ-neutral); overall label as C0; no FRAGILE |
  | V-noP | model | A4p, A4n (S2 without S_L; M_low = C0 m_R), A9 (no walls), A10, B1 (N/E), T0, T2 (N/E) | A4 tuple unchanged |
  | V-K | model | B2 (N/E), A4 (route 2 with M_2 = Mbar_Pl) | none |
  | V-M1 | model | A5 (ratios as M2 if H is dynamical), A6 (only s), A9, B6 cap | none expected |
  | V-M3 | model | A4 (A4n has no renormalisable mediator), A5 (1.63), A9 (no strings), B3 (c_f = 4), T0 cap | FRAGILE on A4n and A9 possible (neither can qualify) |
  | V-MIN | model | B2, A4 (S fields at Lambda in the card, masses free in the reference model) | none |
  | V-mu | model | B1 (x3), A4 (M_low = 3 m_R: route 1 2.93e32 yr, margin 8.2; m_R/3: margin 5e4; RV-100 at 3 m_R: margin 0.82), T0 cap (x3) | none expected on A4p; FRAGILE on T0 possible |
  | V-GF | model | A9 (monopole charges) | none |
  | V-FL | model | A7, A4 | none |
  | T0 variants | model | T0 | FRAGILE on T0 possible (not expected: 20 meV margin to D2') |


## 8. Decision rules

### 8.1 Item labels

- EXCLUDED: the item contradicts an admissible data row under its stated rule. For NULL items: a published discovery
  (>= 5 sigma) of the forbidden process or particle. For interval items: the whole predicted interval, at the most
  favourable point of its nuisance scan and of U, lies outside the data's allowed range at the stated CL.
- NOT-EXCLUDED: testable now and not EXCLUDED.
- CONSISTENT / INCONSISTENT: consistency rows (B1, B2, A9, A13).
- UNTESTABLE: no row of sec. 0.5 or of the future-reach list bears on it.
- RECORDED: a structural statement certified by its check.
- N/E: not evaluable under a variant.
- NOT-ASSESSED: needs work outside this protocol (N2-dominated leptogenesis; the radiative theta-bar; the Spin(10)
  texture fit; the mixed type-I + type-II T0; the charged-lepton misalignment of T2).
- Flags: FRAGILE, MARGINAL, D2-TENSION, D2'-ORDERING, NO-ONLY, NO-N1-LEPTOGENESIS, LOOP-OPEN, HISTORY-DEPENDENT,
  READING-DEPENDENT, NCG-SHARED, FIBRE+NCG, OUTSIDE-BRIEF, DISCRIMINATING / NON-DISCRIMINATING.

### 8.2 T0 and T2 labels: sec. 5.

### 8.3 Overall label (applied in this order, separately under readings N, G and PQ)

| label | rule |
|---|---|
| BROKEN | any control of sec. 6 fails in the final run |
| INCONSISTENT | some forced consistency item of C0 (B1, B2, A13) is INCONSISTENT at the most favourable U point (A9 cannot be, sec. 4 B9) |
| EXCLUDED | some item with FORCED = yes in C0 (any class) is EXCLUDED by an admissible row |
| INCONCLUSIVE | S1 or S2 is UNDECIDED (A4's FORCED status or CLASS is undecided), and no other item qualifies for PREDICTIVE or PREDICTIVE-NULL (readings N and PQ; under reading G this row does not apply) |
| PREDICTIVE | some item has FORCED = yes, CLASS = CONSTRUCTION-SPECIFIC, TYPE = POSITIVE, TESTABLE-NOW, label NOT-EXCLUDED, and no LOOP-OPEN or FRAGILE flag |
| PREDICTIVE-NULL | no PREDICTIVE item, and some item has FORCED = yes, CLASS = CONSTRUCTION-SPECIFIC, TYPE = NULL, TESTABLE-NOW, DISCRIMINATING, label NOT-EXCLUDED, and no LOOP-OPEN or FRAGILE flag |
| ACCOMMODATING | otherwise |

- S3 cannot make the label INCONCLUSIVE: A10 can never qualify on its own (LOOP-OPEN).
- Verdict line, in this format: "DIP: <label> [reading N; qualifying item(s); sub-flag] / <label> [reading G] /
  <label> [reading PQ]; READING-DEPENDENT (if the three labels are not all equal); T0: <label> [flags]; T2: RECORDED
  [ratio bands]; ledger: ...". The reading-N label is never quoted without the reading-G label. The line then names the
  reason for ACCOMMODATING when that is the label (which item failed which property).
- Candidate qualifiers are only A4p (via B4, proton decay), A4n (via B4, n-nbar; expected NON-DISCRIMINATING) and A10
  (via B5; forced only if PQ-CLOSED and S3(d) HOLDS, and then LOOP-OPEN, so it cannot qualify on its own). No POSITIVE
  construction-specific candidate exists in C0 (sec. 0.1), and B6(a) cannot create one (it has no RESTRICTED outcome),
  so PREDICTIVE is not expected to be reachable.

### 8.4 Kill list (re-scorable on new data; the item it would exclude and its class)

| id | observation | excludes | class |
|---|---|---|---|
| KL1 | proof of Dirac neutrinos (e.g. inverted ordering established and m_bb bounded below the IO floor of 18.2 meV at the most favourable NME) | A2 | SEESAW-GENERIC |
| KL2 | any nucleon-decay discovery (A4p) or n-nbar discovery (A4n) | A4 (C0, reading N) | CONSTRUCTION-SPECIFIC (NCG-SHARED) |
| KL3 | a QCD axion, or d_n above the CKM level without another CP source (or a computed radiative theta-bar > 1e-10) | A10, only if FORCED (PQ-CLOSED and S3(d) HOLDS) | FIBRE+NCG |
| KL4 | any W_R, Z' or X below ~1e13 GeV that is not accompanied by light menu scalars shifting m_R (a light menu scalar alone is a re-declaration of thresholds, not a kill) | B1/A13 (parity card) | LR-GENERIC |
| KL5 | a stable-string background at G mu ~ 1e-10 with no monopole problem | A9 | PS-GENERIC, HISTORY-DEPENDENT |
| KL6 | an admissible lightest-mass bound below m_lightest,min(T0) (~2.9 meV, NO), or a NO 0nubb signal above max m_bb(T0) (~24 meV on A with m_1 < 0.023 eV) | T0 only | PS-GENERIC (conditional) |
| KL7 | an admissible cosmological bound (with the oscillation prior) that excludes the NO floor (m_1 = 0, Sigma = 0.0588 eV) | every three-neutrino model | not a verdict on the construction |


## 9. Known in advance (blindness)

- Seen before freezing, in the scoping scripts (NOTES): the one-family, abstract-basis versions of S1(a)-(d),(g),
  S3(a) and a simplified S3(d) with real vevs imposed by hand; I_MM invariance (K11(b)); SR1, SR2 and the D5-hard count
  (S5(i) without the I_MM mass check); S4 and K3 to 1e-6; S6 for N_f = 2; S8; m_R at 1, 2, 3 loops; the heavy ratios;
  Lambda at one loop; f_max for Lambda = 1.345e15 GeV; T0 without eta (theory_seesaw run2), and eta itself
  (design_eta_check run2).
- Seen before freezing, by the referees (NOTES/referee_*_output.txt): the PQ span in a reduced quaternion model
  (PQ-OPEN, residual 0.75); the B4 counterfactual lifetimes; n-nbar; the T0 minima by direct phase minimisation with
  eta(M_t) (primary, V_L = 1, eta = 1, IO) and their CPU cost; K8's grid values; two-loop Lambda(MENU-LR) and f_max on
  the MENU-LR trajectory; the B6(a) margins of the draft's construction; the K6 numbers and the IO floor; the prior
  dependence of the Sigma bound (toy); the S3 magnitudes at physical scales.
- Seen before freezing, by the editor (NOTES/edit_*_output.txt): every drafting value of sec. 0.4; T0 at the v2
  primary point with eta(M_Z) and its variants (V_L = 1, eta(M_t), eta = 1, f_max 1.4723 and 1.0, IO), the accepted-set
  ranges and m_bb maxima; the T2 ratio bands and ceiling condition; the B4 routes and the V-mu margins; the B6(a)
  construction's s values; the S3(d) toy for four entry structures (S-CLOSED-P gives O(1) theta-bar) and the K11(a),
  (d), (e) toys; the full hashes.
- Seen before freezing, by the orchestrator (NOTES/orch_b4_direct_run1_output.txt): the B4 lifetimes with the direct
  lattice form factor, under both thresholds. The orchestrator replaced the draft's chiral estimate by the direct form
  factor (the better published input; it lengthens every counterfactual lifetime by 3.83) and the draft's factor 100
  by 10 (the estimate's error budget, sec. 2 D2), AFTER seeing that with the direct form factor and the factor 100 the
  V-mu variant (heavy states at 3 m_R) is NON-DISCRIMINATING (margin 0.82), which would make A4p FRAGILE and the
  reading-N label ACCOMMODATING, while with the factor 10 it is DISCRIMINATING (margin 8.2). With the draft's own
  estimate and factor 100 the margin was 3.1. This choice decides the reading-N label; the results therefore print the
  RV-100 outcome beside it (sec. 4 B4), and the physical statement behind both is the same: a generic PS model with the
  menu's (6,1,1) scalars below about 5 m_R and couplings of 0.1 gives p -> e+ pi0 faster than the Super-K bound by a
  factor of 80 or more at 3 m_R, and 6.6e3 at m_R.
- So A4's FORCED status is a theorem and is known in advance; the labels of A5, A8, A9, B1, B2, B3, B6 are determined
  in advance; T0's primary label and flags are determined in advance (only its U and C variants and the Haar union are
  new); the PQ outcome of S1(i) and the outcome of S3(d) are anticipated by reduced models; and the overall label
  PREDICTIVE-NULL (NCG-SHARED) with reading-G label ACCOMMODATING is the expected outcome. DIP's open questions are
  S1(i) on the full three-family CC operator (and its PS decomposition), S2 and S3(c) on explicit operators, S5 with the
  F-violating terms and S_L, S7, S9, S10, B2-B3 over U and contents, and the T0 variants.
- Genuinely new in the run: S1 for N_f = 3 in the fst_check2 basis and for the Lorentzian menu; S1(i) and K13; S2's
  explicit operators; S3(c); S3(d) on the frozen parametrisation; S5(ii)-(iv); S7; S9; S10; the two-loop Lambda for the
  content variants; B3 over U; the T0 U and C settings and the Haar scan; T2 over the U extremes.


## 10. Stated priors (before any run)

| item | prior |
|---|---|
| all controls PASS (possibly after a logged bug fix) | 94 % |
| S1 HOLDS (N_f = 1, 2, 3, both bases, Lorentzian menu, configuration-space covariance for U_F) | 97 % (a theorem; implementation risk only) |
| S1(i) PQ-OPEN for three families | 90 % (PQ-CLOSED 5 %, UNDECIDED 5 %) |
| S2: A4p CONTRAST / A4n CONTRAST | 97 % / 95 % |
| S3(c) STRUCTURE-CERTIFIED (O_1, O_2 complex-allowed) | 90 % |
| S3(d) HOLDS in C0 (i.e. A10 FORCED) | 2 % |
| S3(d) HOLDS under V-PQ | 5 % |
| S5 SR-PS-GENERIC | 95 % |
| S7 NO-RELATION | 99 % |
| S9 NATIVE | 80 % |
| B4 A4p DISCRIMINATING / A4n NON-DISCRIMINATING | 97 % / 99 % |
| B6(a) REACHABLE-ALL | 99 % |
| T0-ALLOWED | 97 % (MARGINAL < 1 %, D2-TENSION 97 %, NO-ONLY 3 %, FRAGILE 5 %, NO-N1-LEPTOGENESIS 97 %) |
| T0-EXCLUDED | < 1 % |
| overall PREDICTIVE-NULL (NCG-SHARED), reading N | 85 % |
| overall ACCOMMODATING, reading N | 5 % |
| overall PREDICTIVE | 0.5 % |
| overall EXCLUDED | 0.5 % |
| overall INCONSISTENT | 1 % |
| BROKEN or INCONCLUSIVE | 8 % |
| label under reading G: ACCOMMODATING | 97 % |
| label under reading PQ: equal to reading N | 95 % |


## 11. What the outcomes mean, and what DIP can and cannot conclude

- PREDICTIVE-NULL (expected). With D5 and the couplings declared, the construction's one forced, specific, testable
  and discriminating consequence is exact baryon number, through its Delta B = 1 part: the proton does not decay in
  any channel although the scalar menu contains diquarks and leptoquarks, because the NCG action keeps the
  fermion-number U(1) that unimodularity removes from the gauge group. It is a null prediction with teeth only
  relative to a generic model whose menu (6,1,1) diquark-leptoquark scalars lie within reach: under the B4 rule
  (coupling products <= 1e-2, factor 10) that means M_S <~ 2.3e14 GeV ~ 5 m_R (under RV-100: ~2.9 m_R). It is falsifiable by Hyper-K or DUNE
  (n-nbar is forbidden too, but a generic PS model cannot produce it at m_R either, so ESS NNBAR cannot discriminate).
  It is shared with the CCvS spectral PS model: it tests the noncommutative-geometry form, not the fibre. It holds in
  reading N only; under reading G the label is ACCOMMODATING, and the verdict line prints both.
- Strong CP. If S1(i) finds PQ-OPEN (expected), the declared-input construction does not solve strong CP and
  theta-bar joins the declared inputs; RS input (iii) ("another source of the bottom mass") is then supplied by Y_d
  through Phi~ for N_f = 3, and RS prop:doublet's closing statement about the exact phase is a one-family statement
  (recorded outside DIP). If S3(d) FAILS under V-PQ (expected), the parity solution of theory.txt C9 fails already at
  tree level, through the parity-allowed complex Phi-Sigma mixing induced by <Delta_R>, whatever the PQ status; if
  it held, theta-bar = 0 at tree level without an axion would be a second, loop-open null statement.
- Everything else is generic to PS / LR / seesaw or a fit: m_R = 4.5e13 GeV, the heavy-vector ratios, the heavy-scalar
  sum rule SR2 - SR1 (PS-GENERIC by quantum numbers, if S5 confirms), Majorana neutrinos, the defects (which require
  PS breaking before the end of inflation), metastability. The heavy Majorana masses obey no relation (answer to the
  brief), except in the added texture T0 and under declared type-II dominance T2 (M_Ni proportional to m_i, heavy
  mixing = PMNS, an LR-generic relation).
- ACCOMMODATING (reading N). S1 fails in the full setting, or S2 shows no Delta B = 1 contrast, or B4 finds A4p
  non-discriminating, or A4p is FRAGILE: at low energy the declared-input construction is an SM + high-scale seesaw with
  no specific consequence (loopholes 6.2). The verdict line names which.
- INCONSISTENT / EXCLUDED. A forced consistency row fails, or a forced item contradicts admissible data (neither
  expected with current data).
- PREDICTIVE. Not expected to be reachable (sec. 8.3). If it occurred it would be a genuine positive prediction and
  would be audited before it is recorded.
- T0-ALLOWED (expected; not MARGINAL, with D2-TENSION): the "natural" texture survives the DESI DR2 bound with the
  oscillation prior by ~20 meV in m_1, predicts m_1 >= ~2.9 meV (NO) or m_3 >= ~7.9 meV (IO), Sigma >= ~0.062 eV
  (NO), m_bb up to ~24 meV (NO, D2') or ~3.3 meV (under the reported D2 cut), and no N1 thermal leptogenesis
  (M_N1 <~ 1e7 GeV). It does not select the ordering under D2'; under the reported D2 only NO survives. T0-EXCLUDED
  would mean the only data-fixed heavy spectrum dies; the heavy spectrum then stays free.
- T2: under declared type-II dominance the heavy Majorana spectrum is the light one scaled by w/v_L (<= 2.9e24), with
  PMNS mixing (exactly only if the charged-lepton mass matrix is Hermitian; otherwise up to the left-right
  charged-lepton misalignment, NOT-ASSESSED, D11): a relation, but LR-generic and untestable.
- DIP can conclude: whether the declared-input construction has a forced, specific, testable prediction, which item it
  is and what its class is, under each reading; the status of every data-exposed item against named data; a frozen
  consistency map (B1, B2, B3) against which a later principle for f2, the textures or the vacuum can be tested without
  refitting.
- DIP cannot conclude: anything fibre-specific at low energy (no such item exists); the radiative theta-bar; N2
  leptogenesis; a Spin(10)-factorised Yukawa texture (model-building on a PS gauge group, loopholes T-S: it would need
  its own protocol and a parameter count first); the mixed type-I + type-II seesaw; anything about quantum-gravity
  violation of global symmetries; the framework as a whole (only cards are scored).


## 12. Scripts, inputs, outputs, runtime

- dip_common.py: start-up (hashes and versions, sec. 0.3; scratch directory), frozen inputs (sec. 0.4, 0.5), engine
  wrappers (SM trajectory to the parity root, with and without V7; PS two-loop gauge integrator for an arbitrary scalar
  list through ps_gauge_coeffs and ps_rhs with the explicit content dict of rule 3, has_s = False, has_N = True,
  freeze_quartics = True; eta to M_Z and M_t), PMNS/CKM builders, Casas-Ibarra, carrier generators, finite-geometry
  builders (fst_check2 import under rule 3; abstract CC basis), U_F, U_PQ, U_fam, P, commutant_dim (re-implemented),
  the S3(d) routine, JSON writer. Linear-algebra plan (fixed for the budget; it changes no tolerance or label):
  - the menu of S1(c), S6 and K11(c) is the image of the orthogonal projector Pi(X) = (Y + J Y J^-1)/2, where Y is the
    Hermitian part of (X - gamma_F X gamma_F)/2;
  - its dimension is the trace of Pi over the odd elementary basis;
  - its orthonormal basis is computed once per finite-geometry basis and N_f, and reused;
  - V1 and V2 of S1(i) lie in that space, which is checked (projection residual <= 1e-10); every S1(i) and K13 span,
    rank and principal angle is computed in its coordinates (at most 4100 x 2352);
  - U V2 U^dag is represented by U applied to the orthonormal basis of V2, not by a new SVD.
- dip_controls.py: K0-K13 -> results/dip_controls_runN_output.txt, dip_controls.json.
- dip_structure.py: S1-S10 -> results/dip_structure_runN_output.txt, dip_structure.json.
- dip_run.py: B1-B10 with the U, R and C sets -> results/dip_run_runN_output.txt, dip_run.json.
- Order: controls, structure, run; each later script aborts if dip_controls.json of the same run series records a
  failed control.
- Budget (OD3; estimates, not rules; timing basis: NOTES/edit_numbers_run1_output.txt (C) (grid slice of 8100 SVDs
  0.069 s, 5 polishes 0.26 s, full 400-point setting ~132 s, bisection settings 5-22 s, a 45 x 45 bisection 8 s) and
  NOTES/referee_protocol_checks_run1_output.txt (G)):

  | script / step | estimate |
  |---|---|
  | dip_controls: K0-K7, K9, K10, K12 | ~1 min |
  | dip_controls: K8 (one bisection) | ~0.5 min |
  | dip_controls: K11 (5 x 2000 S3(d) samples) | ~0.5 min |
  | dip_controls: K13 (reuses the S1(i) basis of V2) | ~1 min |
  | dip_structure: S1(a)-(h), N_f = 1, 2, 3, two bases (menu by the projector Pi; one orthonormal N_f = 3 basis per finite-geometry basis) | ~15 min |
  | dip_structure: S1(i) (in menu coordinates; V1, V2, +500 samples, U_F, U_PQ, both data, controls, PS decomposition) | ~5 min |
  | dip_structure: S2, S3(a)-(d), S4 | ~3 min |
  | dip_structure: S5 (i)-(iv) | ~10 min |
  | dip_structure: S6-S10 | ~4 min |
  | dip_run: B1-B3 over U and contents; B4-B6, B8, B9, T2 | ~4 min |
  | dip_run: T0 primary full grids (NO, IO) and their bisections | ~5 min |
  | dip_run: T0 U points (23 bisections, NO) | ~10 min |
  | dip_run: T0 C variants (8 bisections) and 50 Haar draws (~8 s each) | ~10 min |
  | total | ~75 min (~85 min if IO must be re-run over U). A dense SVD of the 4608 x 18432 N_f = 3 generator matrix takes 488 s here (NOTES/verify_timing_run1_output.txt); the plan above avoids repeating it. |

(Results follow below; nothing above this line was edited after the run.)


## Results (appended 28 September 2026, after run 1)

### Verdict under the frozen rules

**DIP: PREDICTIVE-NULL [reading N; A4p; NCG-SHARED] / ACCOMMODATING [reading G] / PREDICTIVE-NULL [reading PQ];
READING-DEPENDENT; T0: T0-ALLOWED [D2-TENSION, NO-N1-LEPTOGENESIS]; T2: RECORDED.**

- **The qualifying item is A4p, exact baryon number in its Delta B = 1 part.** It is FORCED (S1 HOLDS),
  CONSTRUCTION-SPECIFIC with sub-flag NCG-SHARED (S2 CONTRAST), NULL, TESTABLE-NOW, DISCRIMINATING and NOT-EXCLUDED, with
  no FRAGILE or LOOP-OPEN flag.
- **Mechanism.** The noncommutative-geometry action keeps the fermion-number U(1) that unimodularity removes from the
  gauge group, and 4B = F + (B-L) survives the D5 vacuum. So in reading N the proton does not decay in any channel,
  although the scalar menu contains diquarks and leptoquarks.
- **Why it discriminates.** A generic parity-symmetric Pati-Salam model with the same fields gives
  tau(p -> e+ pi0) = 3.62e30 yr at the admissible maximal-rate point (heavy states at m_R, couplings 0.1). That is below
  D7/10 = 2.4e33 yr by a margin of 663, and below the Super-K bound itself by a factor of 6.6e3.
- **The item is shared with the CCvS spectral PS model.** It tests the noncommutative-geometry form, not the fibre.
- **Under reading G** (any PS-invariant potential for the same fields) no item qualifies, so the label is ACCOMMODATING.
  The reasons printed are: A4p NOT FORCED; A4n NOT FORCED and NON-DISCRIMINATING; A10 NOT-A-PREDICTION.
- **Rule variant RV-100** (reported, never decisive; sec. 9) gives ACCOMMODATING under every reading.
  - Under the factor-100 threshold the V-mu x3 variant (heavy states at 3 m_R) is NON-DISCRIMINATING: 2.93e32 yr
    against 2.4e32 yr, margin 0.82. That makes A4p FRAGILE.
  - So the reading-N headline rests on the factor 10 that the orchestrator fixed before freezing, after seeing this
    margin (sec. 9).
  - The physical content is the same under both rules. At 3 m_R the generic model still decays 82 times faster than the
    Super-K bound allows; the two rules differ only in how large a safety factor is demanded.
- **Ledger (rule 8).** DIP makes no M_t prediction. The completions scored on M_t so far are A, C1, J.4, LR.3, the
  finite-Higgs hybrid, Q n=1, M, T4, LD-R and LD-P, with one PASS-SHARP (Test M, not robust).

### Files and hashes

- **Protocol prefix** sha256 0dcfbbcf9d1f52ce94903341338ac9c3414f5bcfddb13b24fd2ea6fff7741c72, checked by every script
  at start-up (K0 PASS).
- **Scripts as run:**
  - `scripts/dip_common.py` b14b37baaaad80f80e40e84634212b9e0b5f73d5b236625d4d46ba33240cdc43;
  - `scripts/dip_controls.py` afdcf2eedbd1e9c47a261d982cf7c513b14e16333b3b5610da43d2de7560098b;
  - `scripts/dip_structure.py` a927078e366c1c1c34b8b1bc607acf18ae88769703a5014abe5e0282b920534f (the hash recorded
    by K13(b) in dip_controls.json; dip_structure prints MATCH);
  - `scripts/dip_run.py` 267a60d679e49883dc15a9eb93536c36c655b3039fa422e4c059c8ccb4e963e3.
- **Logs:**
  - `results/dip_controls_run1_output.txt` 74a03eff…a49e;
  - `results/dip_structure_run1_output.txt` bfd56f59…848d;
  - `results/dip_run_run1_output.txt` 1ed5902f…4d8b.
- **Records:** `results/dip_controls.json`, `dip_structure.json`, `dip_run.json`, and their `_run1` copies.
  Console captures (stdout and stderr) are in `results/dip_scratch/*_run1_console.txt`.
- **Run 1 was the only run.** controls 143 s (21:38-21:41), structure 406 s (21:41-21:47), run 3213 s (21:47-22:41),
  all under OPENBLAS_NUM_THREADS = OMP_NUM_THREADS = 4 (audit defect 6).

### Controls (all 14 PASS, run 1)

- K0 hashes and versions.
- K1: m_R = 4.51799e13 GeV (relative -9.2e-6 to jl_fits); eta(M_Z) = 0.76744, eta(M_t) = 0.78212.
- K2: seesaw arithmetic.
- K3: heavy vectors, 12 massless and 9 massive, 3e-16.
- K4: finite geometry.
- K5: Casas-Ibarra.
- K6: 0.05878 / 0.09892 / 0.10273 / 0.13210 eV.
- K7: MENU-LR b = (4/3, 26/3, 26/3); one-loop Lambda 1.43520e15 GeV.
- K8: refined m_1,min = 3.66009e-3 eV (0.99189 x 3.69e-3); first accepted grid index 285 (1.01019).
- K9, K10, K11: fractions 0.9995 and 1.000, max d 8e-14.
- K12.
- K13: U_fam non-closed; the S2 charge routine checked.

### Structural checks (dip_structure)

| check | label | numbers |
|---|---|---|
| S1 | **HOLDS** | 84 U_F and (g) residuals over both bases and N_f = 1, 2, 3, including the Lorentzian menu; worst 8.0e-15 against 1e-11. S1(i): U_F residual 4.4e-14 (P) and 7.4e-14 (noP); rank rule DECIDED. |
| S1(i) PQ record | **PQ-OPEN** for both data | U_PQ residuals 0.763-0.808 (P, the C0 datum) and 0.867-0.919 (noP). Internal controls pass (one family y_u != y_d CLOSED; y_u = y_d OPEN; Y_u = Y_d gives Y (x) H). V2 = 208 real, G_PS-invariant. |
| S2 | **CONTRAST** (A4p and A4n, C0) | Every Delta B = 1 route (I_SS, I_RR, I_LL, the Yukawa route) passes in plain and P-symmetrised form; I_MM coefficient 5.657. V-M3 and V-M1: A4n NO-CONTRAST (no Delta; I_MM vanishes on the Segre cone to 3e-17). |
| S3(a), (b) | HOLDS | — |
| S3(c) | **STRUCTURE-CERTIFIED** | O_1, O_2 are PQ-neutral, U(1)_F-neutral, G_PS-invariant, and P maps them to Delta_L operators, so their coefficients are complex-allowed. Entries: (1,2) real (O_0), (1,3) and (2,4) complex (O_1, O_2). |
| S3(d) | C0 **NOT RUN** (PQ-OPEN, OD5); V-PQ **FAILS** | Median d = 0.498; fraction above 1e-6 = 1.000. Recorded: real by hand HOLDS (max 4.6e-12); Sigma decoupled HOLDS (1.5e-13). |
| S4 | RECORDED | M_X/M_WR = 1.05056, M_Z'/M_WR = 2.30456 (M2). |
| S5 | **SR-PS-GENERIC** | 5 and 13 quartics; SR2 - SR1 holds with the S_L and F-violating terms; I_MM leaves the spectrum unchanged; V-M1 (10, 9). |
| S6 | RECORDED | Menu dimensions 272, 1056, 2352. |
| S7 | **NO-RELATION** | All 150 commutants 24; triples and negative controls pass. |
| S8 | Z2-STRINGS(M2) / NONE(M3) | — |
| S9 | NATIVE | (15,2,2) appears in the first-order span of a colour-dependent D_F; the colour-universal control does not. |
| S10 | VERIFIED (OUTSIDE-BRIEF) | — |

### Numerical items (dip_run)

- **B1: CONSISTENT.**
  - m_R over U is in [4.438e13, 5.171e13] GeV (primary 4.51799e13); sin^2 theta_W(m_R) = 0.3840.
  - M2 at the primary point: w = 1.18156e14, M_WR = 4.518e13, M_X = 4.746e13, M_Z' = 1.041e14 GeV.
  - Smallest margin to a D12 bound: 7.5e7.
- **B2: CONSISTENT.** MENU-LR two-loop Lambda = 1.35271e15 GeV, g(Lambda) = 0.58081; over U, [1.273e15, 2.449e15] GeV
  (the SM one-loop point gives the top). MIN-LR 8.63e14 GeV; COMP-LR 1.139e15 GeV.
- **B3.** f_max = 1.58820 (U: [1.517, 1.595]). M_N3 <= 1.877e14 GeV (U: up to 2.06e14). c_f = 4: 2.1275; sqrt(2 pi)
  ceiling: 1.4723.
- **B4.** A4p DISCRIMINATING in C0 and in every model-choice variant: margins 663; V-mu x3 8.18; V-mu /3 5.4e4.
  A4n NON-DISCRIMINATING: 4.7e51 s against 4.7e7 s. No discovery (D7-D9): NOT-EXCLUDED.
- **B5.** A10 NOT FORCED (PQ-OPEN): NOT-A-PREDICTION, theta-bar declared. Under V-PQ S3(d) FAILS, so strong CP is not
  solved at tree level even with an imposed PQ phase.
- **B6.**
  - (a) REACHABLE-ALL: 192 points at every U point; worst round trip 4.6e-16.
  - (b) m_bb bands: NO [0, 24.19] meV; IO [18.17, 53.72] meV (lowest IO lower end over the scan 17.92 meV). NOT-EXCLUDED.
  - (c) Generic minimum: Sigma_min(NO) = 0.05878 eV. NOT-EXCLUDED.
- **B8.** mu_inst = 3.16e10 GeV (U: 2.3e8 to 1.0e11); lambda(m_R) = -0.0086 (U: -0.026 to -0.006). RECORDED:
  metastable, as in the SM.
- **B9: CONSISTENT, HISTORY-DEPENDENT.**
  - Monopole mass 1.85e15 GeV. G mu (M2 Z2 strings) = 2.94e-10 (U: 2.8e-10 to 3.9e-10), which would violate the LVK
    one-loop bound (4e-15) if the strings formed after inflation.
  - PS must break before the end of inflation, with T_RH < m_R.
- **T0 (card, conditional; never changes the overall label).**
  - Result: T0-ALLOWED [D2-TENSION, NO-N1-LEPTOGENESIS], FRAGILE from none.
  - Primary point: m_1,min = 2.864e-3 eV (NO), Sigma = 0.06219 eV; IO m_3,min = 7.94e-3 eV.
  - The most favourable U point is the favourable corner, which lowers m_1,min to 7.61e-4 eV (driven by delta = 364
    deg, which alone gives 1.05e-3 eV).
  - The 50 Haar-random V_L give m_1,min from 1.34e-4 to 2.10e-2 eV (median 4.1e-3); none is individually excluded.
    Three draws (04, 13, 47) were NON-MONOTONE and were resolved on the full grid by the frozen rule.
  - Accepted set (NO, primary): M_N1 in [2.2e3, 5.9e6] GeV, M_N2 in [7.8e6, 3.6e11] GeV, M_N3 up to the cap; no point
    has M_N1 >= 1e9 GeV. m_bb up to 24.1 meV (m_1 < 0.023 eV), or 3.4 meV with Sigma < 0.0642 eV.
  - So T0's lower bound on m_1 is not robust: it falls from 2.9 meV to 0.8 meV over the 3-sigma ranges, and to 0.13 meV
    for other left rotations.
- **T2: RECORDED / UNTESTABLE.**
  - Ratio bands: NO M_N1/M_N3 in [0, 0.417], M_N2/M_N3 in [0.173, 0.446]; IO M_N3/M_N2 in [0, 0.419],
    M_N1/M_N2 in [0.985, 0.988].
  - Envelope over U: NO M_N2/M_N3 [0.166, 0.450].
  - Ceiling: v_L >= 0.040-0.048 eV, w/v_L <= 2.6e24-3.1e24.

### Deviations, notes and readings

1. **Blindness (a deviation from sec. 9).** During implementation, the authors' unit tests ran several checks at their
   FROZEN seeds before the official run, so these outcomes were seen in advance:
   - S1(i) PQ-OPEN (U_PQ residuals 0.764/0.869, then 0.81/0.92) and S3(d) under V-PQ FAILS (median d 0.498);
   - S2 CONTRAST (C0);
   - S3(a)-(c); S4-S10;
   - S1(a)-(g) for N_f = 1 and 2.
   The T0 behaviour at delta = 364 deg was also glimpsed qualitatively on fake inputs. Sec. 9 had listed S1(i), S2,
   S3(c), S3(d), S5(ii)-(iv), S7, S9 and S10 as "genuinely new in the run"; they were not. Every outcome agrees with the
   reduced models and derivations that sec. 9 already listed as anticipating them. The dev tests and their outputs are
   in NOTES/dev_tests/ (post-freeze material).
2. **Pre-run code fixes (not protocol deviations; no run preceded them).** The script audit (NOTES/audit_scripts.txt,
   verdict READY-TO-RUN) found 12 minor defects. The orchestrator fixed seven before run 1:
   - 1: the sec. 12 menu-projection check is enforced, and the out-of-menu residuals count in the U_F residual;
   - 2: failed internal controls of S1(i) and S2 now give UNDECIDED instead of a warning;
   - 3: K13(a) requires the rank rule to be decided;
   - 4: B9's flag follows the literal D13 rule (strings only);
   - 7: no silent substitution of D1 charges;
   - 8: the S7 label uses its own controls;
   - 12: the recorded S3(d) variants are derived from the S3(c) structure.
   Defect 6 (BLAS threads) was handled by the launch environment. Defect 5 (IO bands under a NO-only ordering reading
   of D2') was not fixed: it has no label effect, since both ordering readings give the same labels.
3. **Readings confirmed by the orchestrator (audit defect 9; no overall-label effect):**
   - A4n is NO-CONTRAST under V-M1 (I_MM vanishes identically on the Segre cone), hence FRAGILE;
   - A7 is FRAGILE under V-FL;
   - A9 is FRAGILE under V-noP (no domain walls, so CLASS changes);
   - PS-GENERIC NULL items take the reference model R-SS, which has no renormalisable mediator and is therefore
     NON-DISCRIMINATING.
   None of A4n, A7 or A9 can qualify.
4. **Cosmetic cross-check in the run-1 log.** B5 prints "WARNING: DISAGREE" because it compares the full
   dip_structure string 'no (PQ-OPEN: NOT FORCED by the D3 argument, S1(i) its check)' with dip_run's 'no'. Both
   record A10 FORCED = no. No label depends on it, and no rerun was made (rule 10 allows a rerun only to fix a bug that
   affects a result).
5. **Rule 11 freezing commit.** It has not been made yet: the author has not asked for a commit. The freeze rests on
   the prefix hash, which every script checks at start-up (K0 PASS). Everything written after freezing (dev_tests, the
   audit, the run outputs) is post-freeze material.
6. **Implementation choices.** Every choice the protocol leaves open is printed at the top of each log (the IC lists).
   None changes a frozen number.

### Interpretation

- **The answer to the brief.** Once the vacuum bit and the couplings are declared, the construction makes no positive
  low-energy prediction:
  - the heavy Majorana masses obey no relation;
  - the gauge sector spends its three couplings on m_R, Lambda and g;
  - the light-neutrino sector is seesaw-generic;
  - strong CP is not solved;
  - the defects and metastability are generic.
- **The one forced, specific, testable consequence is a null prediction: no proton decay, ever.** It comes from the
  form of the noncommutative-geometry action (its fermion-number symmetry), not from the fibre. It holds only when the
  declared couplings are read as coefficients of that action's own operators (reading N).
  - It has teeth: a generic Pati-Salam model with the same menu scalars near m_R would already be excluded by Super-K.
  - Hyper-K or DUNE would falsify it by observing any nucleon decay.
- **Relations among the heavy Majorana masses exist only in the added textures.**
  - T0 (M_nuD = M_u) survives the data, but its lower bound on m_1 is fragile, and it rules out N1 thermal
    leptogenesis.
  - T2 (type-II dominance with parity) gives heavy mass ratios equal to the light ones: LR-generic and untestable.

## Erratum (18 October 2026, record turn; not part of the frozen protocol or of the run)

Rows D13 and D9 lie above the marker, which is frozen and hash-pinned, so they are corrected here. No verdict, label or
number of the run changes. Sources: `notes/bundle_predictions_2026-10/working/referee.txt` (S4, M2, S6),
arXiv:2101.12248 Sec. V, arXiv:2607.27410.

- **D13 and D9, the string bounds.** LVK O3's "one-loop-distribution" bound, G mu <~ 4e-15, is the number for loop
  model B (Lorenz-Ringeval-Sakellariadou). Models C-1 and C-2 give (2.1-4.5)e-15 and (4.2-7.0)e-15.
  - For model A (Blanco-Pillado-Olum-Shlaer) LVK excludes only G mu >~ 9.6e-9 to 1e-6, and the pulsar-timing bound
    (~1e-10) is the strongest.
  - So D13's "weaker (~1e-10-1e-11) for other loop models (from memory)" is wrong for model A. "The LVK one-loop
    bound" in D9 and B9 means the model-B bound.
  - B9 is unchanged. M2's strings (2.94e-10) also exceed the pulsar-timing bound, and the monopoles alone already
    require the history.
- **D2, the DESI update.** DESI DR2 Results IV (July 2026; adds ACT DR6 and SPT-3G D1 to Planck PR4 and lensing) is
  reported beside D2, under OD1, as a reported row only:
  - Sigma m_nu < 0.0592 eV (95 %, LambdaCDM, with Ly-alpha full shape);
  - Sigma m_nu < 0.0565 eV without Ly-alpha full shape. This lies below the normal-ordering floor (0.0588 eV), so it
    fails K12 as D4 does;
  - w0waCDM < 0.166 eV, reported beside D3.

  D2' (the oscillation-prior row) still decides, and D2-TENSION stands.
- **Hash check.** The frozen prefix's sha256 is unchanged by this append: 0dcfbbcf9d1f52ce94903341338ac9c3414f5bcfddb13b24fd2ea6fff7741c72.

## Erratum (30 October 2026, spectral-action audit; not part of the frozen protocol or of the run)

Source: `notes/spectral_action_audit_2026-10-30/NOTE.md` §3 (finding Ua-1), confirmed by a verifier.
No verdict, label or grade changes. Appended below everything else; the bytes above are unchanged.

- **The spectral heavy-neutrino relation (Ua-1).** l.582–586 and row A8 (l.685–687) state Σ_i (M_Ni/M_WR)² = 16 at
  Λ. The arithmetic is right in the conventions stated there, but they pair the doublet W_R convention
  (M_WR = g_R w/2) with the triplet Majorana normalisation; the spectral single-carrier value is 8.
  - The relation is OUTSIDE-BRIEF and unscored, so no score changes. Test S corrected it on 30 Sep, without a pointer
    back.
  - The copies in `notes/declared_predictions_2026-09-28/inventory.txt` and `design.txt`, and in
    `notes/outside_dynamics_2026-09-30/S2_topological_vacuum.txt`, carry dated notes. `protocol_v2.txt` and
    `protocol_v3.txt` are left unchanged: v3 is a byte copy of this file's frozen prefix, made from v2 by
    `orch_make_v3.py` (rule 9). This erratum covers their copies, v2 l.565 and l.667, v3 l.584 and l.686.
  - With √8 in place of 4, Test A's M_t is unchanged (that file's erratum of the same day).
- **Hash check.** The frozen prefix's sha256 is unchanged by this append:
  0dcfbbcf9d1f52ce94903341338ac9c3414f5bcfddb13b24fd2ea6fff7741c72.
