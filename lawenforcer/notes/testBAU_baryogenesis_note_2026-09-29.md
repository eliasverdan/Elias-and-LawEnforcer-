# Test BAU: can the declared construction make the baryon asymmetry? -- frozen protocol (29 September 2026)

*Written at the author's request ("do both, start with the Test BAU protocol"), after the scoping review
SR/notes/topology_cosmology_2026-09-29/SCOPING.md sec. 3.1. The derivation stage is in NOTES (below). The draft (v1) was
reviewed by two independent referees: NOTES/referee_physics.txt (verdict: not ready; four label-changing errors) and
NOTES/referee_protocol.txt (verdict: not ready; eight critical defects), and v3 again in round 2
(NOTES/referee_physics_r2.txt, NOTES/referee_protocol_r2.txt). Every finding and its disposition is in
NOTES/fix_log.txt; this text implements them. Everything above the marker line is frozen at the freeze; results are
appended below it, deviations are recorded there, and the verdict under the frozen rules is reported first.*

## 0. Purpose, rules and inputs

### 0.0 Conventions of this document

- Paths are relative to the repository root. SR = spectral_route_2026-09/, DIP = SR/RESULTS_2026-09-28_declared_input_predictions.md,
  NOTES = SR/notes/test_bau_2026-09-29/, SCOPE = SR/notes/topology_cosmology_2026-09-29/.
- Units: GeV unless stated; light-neutrino masses in eV or meV where stated.
- "(repo: file)" = read from that file. "(lit: arXiv id)" = taken from that paper, as checked on arXiv on 29 Sep 2026 by
  the scoping agents (SCOPE/working/agent_C2_leptogenesis_literature.txt, agent_C3_...txt) or by the referees.
- R = eta_B / eta_B^obs. Labels are in capitals (PASS, FAIL, ...).

### 0.1 The question and the honest scope

- **Why this question.** In reading N the noncommutative-geometry action keeps a fermion-number U(1), and 4B = F + (B-L)
  survives the declared vacuum D5: baryon number is exact in perturbation theory (DIP A4p, FORCED, NCG-SHARED). DIP B9
  requires Pati-Salam (PS) to break before the end of inflation, with T_RH < m_R. So the baryon asymmetry can come only
  from B-L violation by the Majorana masses, converted by electroweak sphalerons: leptogenesis. DIP found that the
  texture T0 (Dirac neutrino mass matrix equal to the up-quark mass matrix at m_R) has no N1 thermal leptogenesis and
  left N2-dominated leptogenesis NOT-ASSESSED.
- **The question.** Can the texture T0, in the construction's own left-right-symmetric seesaw, produce the observed
  baryon asymmetry under the two declared histories of sec. 1.7?
- **The decisive card is T0-P(real).** The construction has left-right parity P (Test LR; DIP C0 "with P"), and P forces
  a type-II term (DIP D8, a declared nuisance). With M_D = M_u the type-I part alone is not small (m_t(m_R)^2/cap = 34
  meV against m_3(m_R) = 65 meV), so the seesaw of "T0 plus parity" is mixed type I + II. With P the Dirac matrix is
  Hermitian and the type-II coefficient vt is real (sec. 1.3): T0-P(real) is the P-consistent card. Its texture declares
  the eigenvalues of the Hermitian M_u positive (sign class S_u = +1, sec. 1.2).
- **The control-grade card is T0-I** (type I only). It is NOT blind (sec. 0.3).
- **Scope.** A consistency test of a declared texture under the construction's exact baryon number and two declared
  histories, not a test of the fibre. Leptogenesis with free textures (DIP card C0) is generically possible and is not
  scored. The mechanism is PS-generic ("SO(10)-inspired" leptogenesis); what the construction adds is that exact B
  makes it the only route. A FAIL does not cover: the three other eigenvalue-sign classes of M_u (sec. 1.2), a complex vt
  (reported as variant V6), a tuned light Delta_L (scalar-triplet leptogenesis), non-thermal N production (inflaton
  decays), or histories other than H1 and H2.

### 0.2 What is established and not re-tested

- DIP's primary point (repo: SR/results/dip_run.json; DIP sec. 5.1): m_R = 4.5179895e13, w = 1.18155675e14 (carrier M2,
  M_WR = g_R w/sqrt2 = m_R, g_R = 0.5408), f_max = 1.58819908, cap = f_max w = 1.87654735e14, eta(M_Z) = 0.76744247
  (one-loop Weinberg-operator running, m_nu(m_R) = m_nu(M_Z)/eta), and the T0 Dirac masses at m_R, M_D diag =
  (5.34035623e-4, 0.260289804, 79.8231932).
- DIP's data rows D1/D1' (NuFIT 6.0) and D2' (DESI DR2 with the oscillation prior). The DESI DR2 neutrino paper gives
  m_lightest < 0.023 eV (NO) and < 0.024 eV (IO) (lit: 2503.14744 eqs. 22-23, checked by the scoping agent C2); the IO
  value 0.024 is a change of DIP's row (DIP used 0.023 for both).
- Test LR: the fibre Pin parity maps the menu onto itself as a P-type (not C-type) left-right symmetry
  (SR/RESULTS_2026-09-24_adjoint_parity_tests.md, LR.1).
- DIP's T0 record (m_1,min, KL6) concerns the mapping V_L = V_CKM^* (sec. 1.2): 2.8639e-3 eV there against 2.8599e-3 eV
  in the physical mapping (NOTES/proto/proto_cap_run2_output.txt; referee_protocol B2).

### 0.3 Blindness declaration

- **T0-I is not blind.** The literature scout of the scoping review ran a rough, unvalidated scan of T0-I on the DIP slice
  (lepton-quark phases zero) (method in SCOPE/working/agent_C2 sec. 7.3): 0.007-0.013 of eta_B^obs at NuFIT-central
  (delta, theta23); 0.019-0.034 with (delta, theta23) free in 3 sigma and zero initial N2 abundance; at most 0.087-0.12
  in electron-flavour corners with thermal initial N2 abundance; 0.0007-0.165 over ten Haar-random V_L. With the two
  lepton-quark phases now free (sec. 1.2) T0-I is a larger card than the one scanned.
- **Thresholds fixed after those numbers.** The FAIL margin (a factor 3) and the HIERARCHICAL ratio (3) were chosen after
  the scout's T0-I numbers were known (referee_protocol B5); the ratio-10 rule is printed as a rule variant (sec. 3).
- **T0-P has not been evaluated by anyone.** No asymmetry, efficiency or eta_B of T0-P was computed before the freeze.
  Computed on T0 inputs before the freeze (none of it an asymmetry): by the author, the cap boundary m_1,min of T0-I in
  three mappings (NOTES/proto/proto_cap_run2_output.txt; run 1 lost its output to a buffered pipe and is empty); by the
  protocol referee (scratch scripts ref_*.py in the session scratchpad, reported in referee_protocol working notes):
  T0-P existence windows and acceptance fractions per branch, table-domain and staging coverage of the accepted set
  (K_i and P0 ranges), type-I/type-II cancellation fractions, cond(Z) and double-vs-mpmath errors, and T0-I cap
  boundaries.
- **Derivation-stage inventory** (NOTES/proto/; generic, random, synthetic or literature inputs unless stated):

| script | runs / logs | what it computed |
|---|---|---|
| proto_reconstruction.py | run1 (absolute Newton tolerance: spurious "non-family" solutions), run2 (relative tolerance: none) | Takagi, P-type reconstruction and its completeness on random inputs |
| proto_precision.py | run1 | double vs mpmath residuals on random inputs; its "mpmath re-solve" kept double roots, so it does not support any claim about mpmath (referee_protocol G2) |
| proto_debug.py, proto_debug2.py | run, not logged | condition numbers on random inputs |
| proto_boltzmann.py | run1 | stage solver, kappa fit, EFT vs CRV, the tau_A benchmark |
| proto_cap.py | run1 empty, run2 | T0-I cap boundary in three mappings (T0 inputs, no asymmetry); its last line mislabels DIP's K8 scoping value |
| proto_table.py | run1 | kappa-table interpolation error (draft grid) |
| dev_pipeline.py | run1 | the draft pipeline on SYNTHETIC D and V_L (not T0): timing and the H1 artefact |
| proto_overlap.py | run1 | sequential vs coupled stages (generic inputs) |

  Pre-freeze dry runs of the v3 controls and of the v3 run pipeline on synthetic textures (session scratchpad, not in
  the repository) computed no T0 quantity; nor did the round-2 referees' scratch scripts (r2_*.py: generic inputs or
  synthetic textures; referee_physics_r2, referee_protocol_r2), the round-3 referee's (r3_heavier*.py: generic
  two-state equations; referee_protocol_r3), or the author's timing and development tests of the overlap envelope
  (synthetic stages and textures) and his copies of the heavier-state scan (generic two-state equations).

### 0.4 Frozen inputs and declared constants

| symbol | value | source |
|---|---|---|
| m_R = M_WR | 4.5179895474961920e13 | DIP primary (repo: dip_run.json U_points.primary.mR) |
| w | 1.1815567500730402e14 | B3.primary.w |
| f_max, cap | 1.588199082971082, 1.876547346944294e14 | B3.primary.f_max, .cap |
| eta(M_Z) | 0.7674424660487358 | U_points.primary.eta_MZ |
| M_D diag at m_R | (5.34035622776648e-4, 0.26028980354231895, 79.82319316226037) | T0.primary.NO.setting.mD |
| DIP m_1,min (K6 target) | 2.8638883007668712e-3 eV | T0.primary.NO.mmin.m_min |
| CKM | s12 = 0.2250, s23 = 0.0418, s13 = 0.00369, delta_CKM = 1.14 rad, PDG parametrisation | DIP sec. 0.4 |
| NuFIT 6.0 NO | s12^2 = 0.308, s13^2 = 0.02215, s23^2 = 0.470, delta = 212 deg, Dm21^2 = 7.49e-5, Dm31^2 = 2.513e-3 eV^2; 3 sigma: s23^2 in [0.435, 0.585], delta in [124, 364] deg | T0.primary.NO.setting.P |
| NuFIT 6.0 IO | s12^2 = 0.308, s13^2 = 0.02231, s23^2 = 0.550, delta = 274 deg, Dm21^2 = 7.49e-5, Dm32^2 = -2.484e-3 eV^2 | T0.primary.IO.setting.P |
| m_lightest range | NO m_1 in [1e-7, 0.023] eV; IO m_3 in [1e-7, 0.024] eV; IO masses m3 = m_l, m2 = sqrt(m_l^2 - Dm32^2), m1 = sqrt(m2^2 - Dm21^2) (DIP's construction) | D2', 2503.14744 |
| eta_B^obs, floor | 6.12e-10 (normalisation of R); floor 6.00e-10 (3 sigma, sigma = 0.04e-10): R_thr = 6.00/6.12 = 0.980392 | lit: 1807.06209 |
| conversion | eta_B = 0.96e-2 N_{B-L} (N normalised to N_N^eq(T >> M) = 1) | lit: hep-ph/0401240; 2507.06144 eq. 26 |
| v, m_* | 174 GeV; m_* = 1.08e-3 eV | lit: 2507.06144 eq. 28 |
| T_sph | 131.7 GeV (sphaleron freeze-out) | lit: 1404.3565 |
| flavour regimes | U for M > 5e11; 2F (tau, tau-perp) for 5e8 < M <= 5e11; 3F for M <= 5e8 | lit: 1711.02861 sec. 3 |
| flavour coupling | C3 = [[188/179, 32/179, 32/179], [49/358, 500/537, 142/537], [49/358, 142/537, 500/537]] (e, mu, tau; the matrix for ~1e5 < T < 1e9 GeV, electron Yukawa out of equilibrium; below ~1e5 GeV the fully equilibrated matrix applies, not modelled; the option only widens the bracket); C2 = [[581/589, 104/589], [194/589, 614/589]] (tau-perp, tau) | lit: 2507.06144 eqs. 44, 48 (scout transcription, SCOPE/working/agent_C2 sec. 1.11) |
| type-II range | vt real, |vt| in [1e-14, 5e-10] GeV (1e-5 to 0.5 eV), both signs (V6: complex) | DIP D8 (beta/rho <= 1, a declared soft edge) |
| gauge decoupling | T_g = M_WR/13 = 3.4754e12 GeV (on-shell W_R inverse decays, Gamma_ID/H = 1 at x = 13), band [T_g/1.4, 1.4 T_g] (a factor 2 in the rate moves T_g by < 10 %) | referee_physics B.2, B.5; round 2 N2 |
| triplet mass | M_Delta in {m_R/3, m_R, 3 m_R} | declared (DIP puts heavy scalars at m_R) |
| histories | H1 (gauge-thermalised, any T_RH >= T_g): start at T_g, thermal N; H2: T_RH = 1e12, zero N | sec. 1.7 |

- **Single scale.** m_D, mhat (= m_nu(M_Z)/eta), G, M_i, h, K and eps are all taken at the single scale m_R; there is no
  running between m_R and T ~ M_i (a 20-35 % effect on the K's; part of the factor-3 margin, sec. 3).

### 0.5 Rules

1. **Freeze.** The frozen prefix is the file's raw bytes data[:data.index(MARKER) + len(MARKER)], MARKER = the UTF-8
   bytes of the last line of this frozen text (the marker line, which begins "(Results follow below") without its
   newline; the marker occurs exactly once; the repository stores files byte-for-byte (.gitattributes "* -text"). Every
   script recomputes its sha256 and aborts on mismatch. The hash is recorded with the results.
2. **Runtime.** CPython 3.12.14 at <home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe
   with numpy 2.5.3, scipy 1.18.1 and mpmath 1.3.0 loaded from SR/scripts/_deps. OPENBLAS_NUM_THREADS = OMP_NUM_THREADS
   = MKL_NUM_THREADS = 1 are set by bau_common.py before numpy is imported, and bytecode writing is off. K0 checks and
   prints versions, load paths and these settings. Every process opts itself out of Windows execution-speed power
   throttling (scheduling only; recorded in the log). All printed text is ASCII; logs are UTF-8 files.
3. **Inputs.** The numbers of sec. 0.4 are typed into the scripts. K0 checks sha256 of SR/results/dip_run.json
   (78a64d1a6f8032e622e37e7a761008012063d4d6755d7c74e74a76639d9c1da4) and that the values at the JSON paths of sec. 0.4
   (and the NuFIT NO and IO rows) equal the typed ones to 1e-12 relative, and that |V_CKM| from the typed angles equals
   T0.primary.NO.setting.VL_abs to 1e-12. No DIP code is imported.
4. **Logs.** Each script writes SR/results/bau_<name>_runN_output.txt (tee of stdout and stderr) and SR/results/
   bau_<name>.json plus bau_<name>_runN.json, and prints and records its own sha256 and that of bau_common.py. An
   existing log of the same run number is never overwritten.
5. **Order.** bau_controls.py first. bau_run.py aborts unless bau_controls.json of the same run and frozen prefix
   records every control K0-K17 passing.
6. **Seeds.** Every random or quasi-random draw uses a seed named here and printed in the log: controls
   20260929000 + 10 k (k = control number); Haar draws of V5 20260929000 + 5000 + k (k = 0..9); scans (sec. 2.4)
   S + 100000 card + 10000 variant + 1000 draw + 10 class + history, S_A = 20260929000000, S_B = 20260929500000.
7. **BROKEN, INCOMPLETE.** A failed control makes the run BROKEN (verdict line "Test BAU: BROKEN"). A job of bau_run.py
   that raises (for example a stage ODE that does not report success) makes the run INCOMPLETE (verdict line "Test BAU:
   INCOMPLETE (...)"); every finished job is kept in a per-job checkpoint file. A rerun may change code only to fix a
   demonstrated bug; the failed run is kept and the fix is recorded below the marker as a deviation. Tolerances,
   grids, seeds, sizes, rules and data rows never change after the freeze.
8. **Deviations.** Anything the implementation does that this protocol does not specify is an IMPLEMENTATION CHOICE,
   listed in the code and printed at the top of every log.
9. **Workload.** The workload is fixed by this protocol; the time estimates of sec. 7 are not rules, and a slower run is
   not cut.

## 1. Conventions and derivations (frozen)

### 1.1 Lagrangian conventions

- Four-component, barred convention: Dirac masses -psibar_L M psi_R; the light-neutrino Majorana term
  -(1/2) nubar_L m nu_L^c + h.c.; with nu_alpha = U_{alpha i} nu_i (PDG PMNS as used by NuFIT) this gives m = U D_m U^T,
  U = U_PDG(theta12, theta13, theta23, delta) diag(e^{i rho}, 1, e^{i sigma}), rho, sigma in [0, pi) (m depends on
  e^{2 i rho}, e^{2 i sigma} only).
- Di Bari's convention for every formula below (lit: 1012.2343, 2507.06144): the overall sign of the type-I term is
  dropped, mhat = m_D M^{-1} m_D^T + mhat^II = U D_m U^T. h = m_D'/v, rows = charged-lepton flavour, columns = N_i.
- CP asymmetries eps_{i alpha} = (Gammabar_{i alpha} - Gamma_{i alpha})/(Gamma_i + Gammabar_i), Gamma = Gamma(N_i ->
  l_alpha phi), so eps > 0 produces B-L > 0 (2507.06144 eq. 29).
- Light masses enter at m_R: D_m = diag(m_i)/eta.

### 1.2 The texture

- **Physical mapping (primary).** With P the Yukawa matrices are Hermitian. In the basis where the down quarks and
  charged leptons are diagonal (M_e = M_d at the PS level), M_u = V_CKM^dag D_u S_u V_CKM (V_CKM = U_uL^dag U_dL, PDG
  form), where S_u = diag(+-1) holds the signs of the eigenvalues of the Hermitian M_u.
- **Lepton-quark phases.** The PS family rephasings are used up in bringing V_CKM to PDG form; the lepton basis in which
  the PMNS matrix has PDG form differs by a diagonal phase matrix fixed by the (free, reconstructed) Majorana couplings.
  Hence m_D = V_L^dag D S_u V_L with V_L = V_CKM diag(e^{i rho_L}, 1, e^{i sigma_L}), (rho_L, sigma_L) in [0, 2 pi)^2
  free nuisances (an overall phase is irrelevant) - Di Bari's scanned parametrisation (referee_physics 1e). The slice
  rho_L = sigma_L = 0 is DIP's ("DIP slice", variant V0).
- **Sign class.** For type I the classes S_u are equivalent; for vt != 0 they are not (referee_physics 1f,
  referee_protocol I1). The T0 texture declares S_u = +1 (M_u positive definite). The three other classes are not tested.
- **In Di Bari's notation** this is the SO(10)-inspired texture with V_L = V_CKM diag(e^{i rho_L}, 1, e^{i sigma_L}) and
  alpha = D/(1 MeV, 0.4 GeV, 100 GeV) = (0.534, 0.651, 0.798).
- **DIP-literal mapping (variant V2).** DIP built the light matrix in the Weyl convention (m^(W) = U^* D U^dag) but used
  M_D = V_CKM^dag D V_CKM, the barred form, in the Weyl seesaw M_R = -M_D^T m^{-1} M_D. Since M^(W) = M^(4)*, DIP's
  texture is physically m_D = V_CKM^T D V_CKM^*, i.e. V_L = V_CKM^* (the CKM phase reversed); control K6 shows DIP's
  spectra are reproduced in this mapping and not in the physical one. (Had M_D been meant with N rows, the same code
  would be the physical mapping; the claim rests on the formula as written.)

### 1.3 The P-type left-right seesaw

- With P (psi_L <-> psi_R, Delta_L <-> Delta_R, Phi -> Phi^dag) the four-component Majorana couplings satisfy f_L = f_R
  (lit: 1612.05503 eqs. 4-5; with C one gets the holomorphic structure of 1211.2837). In the barred convention and with
  Di Bari's dropped sign

      mhat = vt G^* + m_D (w G)^{-1} m_D^T,      M_R = w G,      m_D Hermitian,

  with G the symmetric Majorana coupling (M_N = G w, DIP sec. 5.2) and vt the type-II coefficient (verified against
  1612.05503 eqs. 8, 9, 13 by the physics referee, item 2b; vt = -(w/v_R) v_L^*).
- **vt is real.** P maps each operator that induces the Delta_L vev, Tr(X Delta_R Y^dag Delta_L^dag), to its own
  conjugate, so its coefficient is real; with the real vevs that make M_D Hermitian, vt is real, of either sign
  (referee_physics 2c). The transformation to the PMNS-PDG basis (sec. 1.2) leaves vt unchanged. A complex vt needs a
  spontaneous phase, which would generically also make M_D non-Hermitian; it is reported as variant V6 (CPV).
- This is not the holomorphic C-type equation of Akhmedov-Frigerio (hep-ph/0509299), whose eight "dual" solutions
  underlie the statement that four of eight solutions give successful leptogenesis (lit: 0808.2058, hep-ph/0612194).

### 1.4 Theorem (reconstruction of G), existence and the cancellation measure

- Let m_D = V^dag D V (V unitary, D > 0 diagonal, i.e. S_u = +1) and Z = D^{-1/2} (V mhat V^T) D^{-1/2}, Takagi
  Z = U_Z Sigma U_Z^T, Sigma = diag(sigma_1 <= sigma_2 <= sigma_3). With G = V^T D^{1/2} Y D^{1/2} V the equation is
  vt Y^* + Y^{-1}/w = Z.
- **Claim.** If the sigma_k are distinct and nonzero, every solution is Y = U_Z^* diag(y_1, y_2, y_3) U_Z^dag with
  vt y_k^* + 1/(w y_k) = sigma_k. With y = r e^{i phi}, vt = |vt| e^{i theta}: |vt|^2 r^4 + (2|vt| cos theta/w -
  sigma^2) r^2 + 1/w^2 = 0 and e^{i phi} = (vt r + 1/(w r))/sigma; two roots when sigma_k^2 >= 2|vt|(1 + cos theta)/w,
  none otherwise; for vt = 0 only y = 1/(w sigma).
- **Proof (sketch).** Right-multiplying by Y: Z Y - 1/w = vt Y^dag Y, so H = e^{-i theta}(Z Y - 1/w) = |vt| Y^dag Y is
  Hermitian positive. With H = U_Z H' U_Z^dag, Y = U_Z^* Sigma^{-1}(e^{i theta} H' + 1/w) U_Z^dag; Y = Y^T gives
  H'^T = Sigma^{-1} H' Sigma, and the Hermiticity of H' then gives [Sigma^2, H'] = 0, so H' is diagonal for distinct
  sigma_k (re-derived by the physics referee, item 3a).
- **Existence is all-or-none.** Each k has 0 or 2 roots, so for vt != 0 either all 8 branches b in {0,1}^3 exist or none
  (bit 0: the smaller r^2, "type-I-like", y -> 1/(w sigma) as vt -> 0; bit 1: the larger, "type-II-like"). For real vt:
  vt < 0 (theta = pi): always; vt > 0 (theta = 0): iff |vt| <= w sigma_1^2/4. For complex vt: iff theta lies in the window
  cos theta <= w sigma_1^2/(2|vt|) - 1 around pi.
- **Not covered:** degenerate sigma (a continuous O(2) family for mixed bits; measure zero; ill-conditioned nearby),
  sigma_1 = 0 (excluded by m_1 >= 1e-7 eV), and S_u != +1 (no theorem; Newton finds solutions outside the family).
- **Cancellation measure.** c_k = (|vt| r_k + 1/(w r_k))/sigma_k >= 1 (= 1 for vt = 0 and for vt > 0); Delta = max_k
  c_k. Delta >> 1 means the type-I and type-II terms cancel in a Takagi direction. TUNED iff Delta > 10 (sec. 3).
- Roots: r^2_large = (-b + sqrt(b^2 - 4ac))/(2a), r^2_small = c/(a r^2_large).
- Derivation-stage checks: NOTES/proto/proto_reconstruction_run2_output.txt (Newton completeness on random inputs;
  run 1 used an absolute tolerance that accepted spurious solutions). Controls K2, K9, K15.

### 1.5 Heavy mass basis, washout parameters

- Takagi M_R = w G = U_M diag(M_1 <= M_2 <= M_3) U_M^T; m_D' = m_D U_M^* gives mhat^I = m_D' diag(M)^{-1} m_D'^T; h =
  m_D'/v. K_{i alpha} = |m'_{D alpha i}|^2/(M_i m_*), K_i = sum_alpha K_{i alpha}, P0_{i alpha} = K_{i alpha}/K_i.
- Cap: a point is ACCEPTED iff M_3 <= cap.

### 1.6 CP asymmetries

- **Type I** (Covi-Roulet-Vissani in Di Bari's sign; lit: 1012.2343 eq. 19), summed over every j != i, x_j =
  M_j^2/M_i^2: eps^I_{i alpha} = 3/(16 pi (h^dag h)_ii) sum_{j != i} { Im[h*_{alpha i} h_{alpha j} (h^dag h)_{ij}]
  xi(x_j)/sqrt(x_j) + (2/3) Im[h*_{alpha i} h_{alpha j} (h^dag h)_{ji}] Rreg(x_j) }, xi(x) = (2/3) x [(1+x) ln((1+x)/x)
  - 1 - Rreg'(x)], regulated self-energy factors Rreg'(x) = (1-x)/((1-x)^2 + a_j^2), Rreg(x) = (x-1)/((x-1)^2 + a_j^2),
  a_j = (h^dag h)_jj M_j/(8 pi M_i); for x > 1e4 xi = 1 + 5/(9x) + 13/(18x^2).
- **Type II** (vertex with a virtual Delta_L; lit: hep-ph/0405093 eqs. 11a, 12a, in Di Bari's sign, verified by the
  physics referee, item 4c): eps^II_{i alpha} = f(y_i) 3 M_i/(16 pi v^2 (h^dag h)_ii) Im[h*_{alpha i} (mhat^II h^*)_{alpha i}],
  mhat^II = vt G^*, with the Antusch-King vertex factor f(y) = 2y(1 - y ln(1 + 1/y)), y_i = M_Delta^2/M_i^2 (f -> 1 for
  y -> infinity; f(1) = 0.614), M_Delta in {m_R/3, m_R, 3 m_R} (sec. 3).
- **Gauge decays above M_WR.** For M_i > M_WR, eps_i is multiplied by Gamma_Y/(Gamma_Y + Gamma_g), Gamma_Y =
  (h^dag h)_ii M_i/(8 pi), Gamma_g = g_R^2 M_i (1-r)^2 (1+2r)/(32 pi r), r = M_WR^2/M_i^2 (both charges). Such states are
  tail stages (sec. 1.7) and cannot decide a PASS.
- eps_{i alpha} = dilution x (eps^I + eps^II). The triplet's own decays and its Delta L = 2 processes are not
  included. In H2 M_Delta/T_RH >= 15. In H1 the triplet decouples like W_R at ~M_Delta/13 only for M_Delta >~ m_R; at
  the low end of the band (M_Delta = m_R/3) its Delta L = 2 processes stay active down to ~1e12 GeV, which matters only
  for stages producing above ~1e12 GeV (tail stages, and non-tail N_i >~ 3e12 GeV). The log prints, per exact point,
  the number of (i, alpha) with |eps^I| + |eps^II| > 1e6 |eps|.

### 1.7 Thermal histories, tail stages and neglected effects

- **Gauge decoupling.** W_R-mediated processes keep the N_i at equilibrium while they are fast. Decoupling is set by the
  on-shell W_R inverse decays: Gamma_ID/H = 44.8 x^4 K1(x), x = M_WR/T, = 1 at x = 13, so T_g = M_WR/13 = 3.475e12 GeV,
  stable to a factor 2 in the rate (referee_physics B.2, B.5; the off-shell 2 -> 2 rate 1.4e-39 (T/GeV)^3 is subdominant).
- **H1 (gauge-thermalised)**: any T_RH >= T_g (B9 requires T_RH < m_R). Every N_i starts at z_i = M_i/T_start with
  N_N = N_eq(z_i) and no asymmetry produced before; T_start in {T_g/1.4, T_g, 1.4 T_g} (the band, folded into
  R_lo/R_hi); T_c = T_g is the central value.
- **H2**: T_RH = 1e12 GeV < T_g, instantaneous reheating (declared idealisation), zero initial abundance; T_start = T_c =
  1e12.
- The two histories are declared, not a bracket of all histories: eta_B is not monotone in T_RH.
- **Staging.** In both evaluators the staged states are those with M_i/T_start <= 30; z0 = max(1e-4, M_i/T_start).
- **Tail stages.** Stage i is a tail stage iff z_start = M_i/T_c > 3 or M_i > m_R/3. Their production is exponentially
  sensitive to T_start and to the idealisations of this section, and near M_WR the state is never a clean Yukawa state.
  They count in R_hi but cannot carry a PASS (sec. 3).
- **Delta L = 2 flag (DL2).** For each producing stage i with at least 10 % of the stage contributions (sec. 3):
  kappa_eff,i = mhat^II + sum_{M_j > M_i} v^2 h_j h_j^T/M_j (the Weinberg operator of states heavier than N_i);
  integral = 0.186 (M_i/1e10 GeV) (||kappa_eff,i||_F/eV)^2 / max(z_start,i, 1) (lit: hep-ph/0401240). The largest
  integral I over the producing stages multiplies the asymmetry by a factor in [exp(-I), 1], so R_lo and R_core,lo are
  multiplied by exp(-I) where they are positive and R_hi and R_core,hi where they are negative (the sequential values
  of RV-SEQ likewise); DL2 iff I > 1.
- **Neglected, and part of the factor-3 margin of sec. 3:** spectator processes, Delta L = 1 scatterings (they can raise
  weak-washout kappa by x2-3), thermal corrections, running between m_R and M_i, momentum dependence, Delta L = 2
  scatterings outside the DL2 flag, gauge scatterings below T_g, and the resonance regulator ambiguity. The X leptoquark
  conserves B and L; the heavy doublet gives (M_2/M_H)^2 corrections.
- **LATE-DECAY** (reported): the dominant state has K < 1e-2 (it may dominate the energy density before decaying; the
  entropy release is not modelled).

### 1.8 Boltzmann stages and the decoherent sequential scheme

- **One stage** per staged N_i, in its own z = M_i/T from z0 to z_end = min(max(100, 20/sqrt(K_i)), M_i/T_sph), solved
  with unit sources (linearity): with Delta = N_N - N_eq, dDelta/dz = -D Delta + z^2 K1(z)/2 (= -dN_eq/dz), and for each
  component a, dN_a/dz = D Delta - P0_a W N_a (uncoupled) or dN/dz = D Delta 1 - W diag(P0) C N (flavour-coupled block),
  each integrated twice, with the source D Delta restricted to its positive and to its negative part (the parts
  produced while N_N > N_eq and while N_N < N_eq); kappa is their sum;
  D = K_i z K1/K2, W = (1/4) K_i z^3 K1, N_eq = z^2 K2(z)/2; Delta(z0) = 0 (thermal) or -N_eq(z0) (zero); Radau with an
  analytic Jacobian, rtol 1e-8, atol 1e-16. The produced asymmetry of a component with source eps_a is eps_a kappa_a (or
  Kappa eps for a block). Washout factors of pre-existing asymmetry are analytic: exp(-P0 K_i omega) or
  expm(-omega diag(K) C), omega = int_{z0}^{z_end} z^3 K1(z)/4 dz (omega(0, inf) = 3 pi/8), by adaptive quadrature.
- **Stage order**: decreasing M_i. **State**: a Hermitian 3x3 asymmetry matrix A in the charged-lepton basis, A = 0 at
  T_start. Before a 2F stage the tau-(e,mu) coherences are set to 0 (tau Yukawa); before a 3F stage A -> diag(A).
- **U stage**: l_i = h_{. i}/|h_{. i}|, P = |l_i><l_i|, Q = 1 - P: A -> (sqrt(w) P + Q) A (sqrt(w) P + Q) +
  (sum_alpha eps_{i alpha}) kappa P - the exact solution of the washout dA/dz = -(P0 W/2){P, A}: the l_i block is
  multiplied by w, the complement kept, the coherences multiplied by sqrt(w) (referee_physics 6c; control K10).
- **2F stage**: tau with K_{i tau}, eps_{i tau}; in the e-mu block the direction t_i = normalised projection of l_i with
  K_{i perp} = K_{ie} + K_{i mu}, eps_{i perp} = eps_{ie} + eps_{i mu}, and the same sqrt(w) rule.
- **3F stage**: each alpha with K_{i alpha}, eps_{i alpha}.
- **Final**: N_{B-L} = Tr A; eta_B = 0.96e-2 N_{B-L}.
- **Options** (each a two-valued switch folded into R_lo/R_hi, sec. 3):
  - *phantom terms*: ON adds, in a 2F stage, diag(eps_{ie} - (K_{ie}/K_{i perp}) eps_{i perp}, eps_{i mu} - ...) x
    kappa(K_{i perp}/2) to the e-mu block (2507.06144 eq. 27), and in a U stage diag(eps_{i alpha} - P0_{i alpha} eps_i)
    x kappa(K_i/2);
  - *flavour coupling*: ON replaces the 2F (tau-perp, tau) and 3F (e, mu, tau) washouts by the coupled forms with C2, C3
    (the coherences in the e-mu block then use the uncoupled sqrt(w_perp)).
- **Regime bands**: a stage with M_i in [boundary/max(3, K_i/10), 3 boundary] (boundaries 5e11 and 5e8) is evaluated in
  both adjacent regimes; only assignments monotone in M (U >= 2F >= 3F with decreasing mass) are kept.
- For a 2F N2 stage and a 3F N1 stage this is 2507.06144 eq. 27 plus N1's own production (control K7).

### 1.9 Precision

- Exact evaluations: V_L (built in double) is re-orthonormalised at dps 40 (modified Gram-Schmidt); mhat, D and vt are
  converted exactly; Z, its Takagi factorisation, the charts of vt (sec. 2.4), the roots, Y, G, M_R, its Takagi
  factorisation and m_D' are computed in mpmath with 40 digits; h and M are then converted to double; asymmetries, K and
  the stages are computed in double.
- The fast scan is double precision throughout. The protocol referee found double adequate on the card (M_i, K and the CP
  invariants within 2.4e-6 of mpmath at 802 accepted branch-points; cond(Z) <= 1.5e9); mpmath is a safeguard and makes
  the residual controls (K2, K15) meaningful.

### 1.10 The literature expectation (for the priors only)

- T0's alpha_2 = 0.651 is below the lower bound found for SO(10)-inspired N2 leptogenesis with type-I seesaw (alpha_2 >~ 1
  for V_L ~ V_CKM, 3.4 for V_L = 1; lit: 1012.2343). The one study with M_D = M_u exactly in a PS model fails without
  flavour coupling and works with it only in a tuned corner now excluded by oscillation data (lit: 1507.06431,
  2507.06144 fn. 3). For the C-type mixed seesaw with M_D = M_u four of eight solutions work (lit: 0808.2058, SUSY;
  hep-ph/0612194); nothing is known for the P-type equation.

## 2. Cards, scans and variants

### 2.1 Card T0-P(real) (decisive)

- Texture sec. 1.2 (physical mapping, S_u = +1, lepton-quark phases free), P-type seesaw sec. 1.3 with real vt, normal
  ordering, (delta, s23^2) at NuFIT-central values. Both histories.
- Continuous parameters (chart coordinates in [0, 1)): log10(m_1/eV) in [-7, log10 0.023]; rho, sigma in [0, pi);
  rho_L, sigma_L in [0, 2 pi); u_vt.
- Classes: sign s of vt (s = -1: theta = pi; s = +1: theta = 0) x branch b in {0,1}^3: 16 classes, class index
  4 b_1 + 2 b_2 + b_3 + 8 [s = +1].
- **Chart of |vt|**: log10|vt| = -14 + u_vt (h - (-14)), h = log10(5e-10) for s = -1 and h = min(log10 5e-10,
  log10(w sigma_1^2/4 (1 - 1e-9))) for s = +1 (existence, sec. 1.4); if h <= -14 the class does not exist at that point;
  u_vt is clipped to [0, 1 - 1e-9]. The chart is evaluated with the double sigma_1 in the fast scan and with the mpmath
  sigma_1 in exact evaluations.

### 2.2 Card T0-I (control-grade, not blind)

- As T0-P(real) with vt = 0 (one class, branch (0,0,0)); parameters m_1, rho, sigma, rho_L, sigma_L.

### 2.3 Variants (reported; they never change a card's primary label)

- V0 DIP slice (rho_L = sigma_L = 0). V1 V_L = 1 (the lepton-quark phases drop out). V2 DIP-literal V_L = V_CKM^* x
  phases. V3 (delta, s23^2) free in their NuFIT 6.0 3 sigma ranges (two more chart coordinates; 2^(m+1) samples). V4
  inverted ordering (IO row; m_3 lightest). Each for T0-P(real) and T0-I, both histories.
- V5: ten Haar-random V_L (outside the SO(10)-inspired class; Haar draws with the Mezzadri phase fix, seeds sec. 0.5;
  lepton-quark phases absorbed), T0-P(real) and T0-I, both histories, reduced sizes (sec. 2.4).
- V6 (CPV): T0-P with complex vt (8 branch classes), phases free, both histories; chart of theta = arg vt: theta = pi +
  (2 u_theta - 1) h, h = pi if c* >= 1 and pi - arccos(c*) otherwise, c* = w sigma_1^2/(2|vt|) - 1, u_theta clipped to
  [1e-9, 1 - 1e-9]; |vt| log-uniform on its range; the window fraction h/pi is recorded.
- Rule variants (reported, computed from the same evaluations): RV-HIER10 (HIERARCHICAL at ratio 10), RV-TUNE100 (TUNED
  at Delta > 100), RV-SEQ (the labels from the sequential values alone, without the overlap envelope: R_seq,lo/hi and
  R_core,seq,lo/hi of sec. 3 in place of R_lo/hi and R_core,lo/hi).

### 2.4 Scan algorithm (identical for every card and variant; sizes per block)

1. **Samples.** For each seed key (A, B) and class: scipy.stats.qmc.Sobol(d, scramble=True,
   rng=numpy.random.default_rng(seed)).random_base2(m), seed as in sec. 0.5 (card 0 = T0-P, 1 = T0-I; variant 0-7;
   draw 0-9 for V5; history 0 = H1, 1 = H2).
2. **Fast objectives** (double precision; the staging, initial abundances and z0 of sec. 1.7; central configuration:
   T_c, regimes by mass, M_Delta = m_R, coupling OFF, phantom OFF and ON): R_fast = CONV N_{B-L}/eta_obs; R_fast,core =
   the same with tail-stage production removed. J_fail = max over phantom OFF/ON of R_fast; J_pass = min over phantom
   OFF/ON of min(R_fast, 2 R_fast,core). The fast phantom terms use kappa from the (K, P0) table at P0/2 (unflavoured
   stages at P0 = 1/2 and z0 = 1e-4). Non-existing or non-ACCEPTED points get -inf. kappa of unflavoured stages from a table on log10 K in [-6, 6] (step 1/6) x z0 in
   {1e-4, 0.03, 0.1, 0.25, 0.5, 0.75, 1, 2, ..., 30}, interpolated by a cubic spline in z0 on each K row and linearly in
   log10 K; flavoured stages from a table on (log10 K, log10 P0 in [-10, 0] step 0.2) at z0 = 1e-4 (their z0 <= 0.5),
   interpolated bilinearly; both store asinh(kappa/1e-10) and are clamped at their edges; washout factors analytic, with
   log omega(z0) a cubic spline on 401 nodes in log10 z0. Samples outside the (K, P0) domain are counted and printed.
   Tables are built at start-up by the stage solver of sec. 1.8.
3. **Polish.** Per class and seed: the npol/2 best samples by J_pass and the npol/2 best by J_fail, at most a quarter of
   each set per decade of m_1, are polished by Nelder-Mead on -J (its own objective) in the chart coordinates (phases
   wrapped, others clipped to [0, 1)), initial simplex x0 + 0.05 e_k (-0.05 at the upper edge), maxiter 400, xatol 1e-4,
   fatol 1e-4 max(1, |J(start)|), penalty 1e6 at non-ACCEPTED points (counted).
4. **Exact evaluation** (sec. 1.9, the bracket of sec. 3) of the best nex/2 polished points of each objective per class
   and seed; the best nover/2 polished points of each objective over all classes of the seed; and ncal random ACCEPTED
   Sobol points per class and seed (calibration; numpy default_rng(seed + 7)). Existence and acceptance are re-checked in
   mpmath; points that fail there are discarded and counted.
5. **Sizes** (m, npol, nex, nover, ncal): primary cards (16, 32, 8, 32, 4); variants V0-V4, V6 (15, 16, 4, 16, 2); V5
   (12, 4, 2, 4, 1); two seeds (A, B) everywhere. A card's results are the union over its seeds and classes.

## 3. Decisive quantities and labels

- **Bracket.** An exact point is evaluated in every configuration: T_start in the history's list (H1: T_g/1.4, T_g,
  1.4 T_g; H2: 1e12) x every kept regime assignment x M_Delta in {m_R/3, m_R, 3 m_R} (type II; one value for T0-I) x
  phantom {OFF, ON} x flavour coupling {OFF, ON}. In each configuration N_{B-L} = sum_i c_i exactly (the scheme is
  linear in the productions), c_i = stage i's production alone after all later stages = the sum over stage i's kappa
  entries of L_s (v_p + v_n), with L_s the scheme's response to the unit entry and v_p, v_n the entry's parts produced
  with positive and with negative source (sec. 1.8).
- **Overlap envelope.** A lighter staged state N_j whose washout still acts while N_i produces overlaps stage i. The
  rule is per kappa entry, with K_ia the own washout of the flavour component the entry sits in (U: K_i, phantom entry
  K_i/2; 2F: K_tau, K_perp, phantom entry K_perp/2; 3F: K_alpha; an entry (a, b) of a coupled block: K_ia of its row a
  times min(1, C_aa)): the entry overlaps every lighter staged state when K_ia < 3, else those with
  M_i/M_j < max(10, 30/sqrt(K_ia)). (A weakly self-washed component is produced with both signs late into the partner's
  washout; outside this set the sequential scheme underestimates it by up to ~30x, referee_protocol_r2.) Each
  overlapping N_j washes the entry's asymmetry with some fraction t_j in [0, 1] of its washout (t_j = 1 the sequential
  scheme, t_j = 0 none; coherences in the U and 2F regimes carry w^(t_j/2), coupled blocks expm(t_j G)). The parts
  produced with positive and with negative source are washed differently (production with zero initial abundance
  changes sign), but in a fixed order: the stage's N_N - N_eq changes sign once, so the negative-source part is
  produced first and still has at least as much of each partner's washout ahead of it. For some t* in [0, 1]^n the
  positive part has t_p in [0, t*] and the negative part t_n in [t*, 1] componentwise, and each part is a mixture over
  its production instants. The entry's range is therefore [min, max] over t* of (v_p times the range of F over
  [0, t*]) + (v_n times the range of F over [t*, 1]), where F(t) is the scheme's response to the unit entry; for a
  one-signed entry (thermal initial abundance) it is v times the range of F over [0, 1]^n. With coherences or flavour
  coupling F is not monotone in t, so these extremes can lie inside the box (an interfering U -> U -> U geometry,
  K17). F(t) is assembled exactly from the component maps of the partners' washouts
  (U: P A P, the P-Q coherences, Q A Q; 2F: the P_t block, the coherences, the Q_t block and tau, or with coupling the
  four matrix units of expm(t G2) and the coherences and Q_t block; 3F: the flavours, or with coupling the nine matrix
  units of expm(t G3)), each propagated through the rest of the scheme. The range of F over [0, 1]^n is taken on a
  grid in t (one partner: 801 points, uniform and logarithmic down to 1e-9; two partners: 129 per axis, down to 1e-7)
  refined twice on 33 points per axis around each extreme; the ordered range on a grid of 4001 points (one partner,
  uniform and logarithmic down to 1e-9) or 513 per axis (two partners, down to 1e-7), with the ranges over the
  sub-boxes as cumulative minima and maxima. The assembled ends must equal the sequential and no-washout runs to 1e-6
  of the component scale; an entry that misses this keeps the unordered two-end envelope and is counted (printed). An
  entry without an overlapping state contributes L_s (v_p + v_n). Stage i's range is the sum over its entries, widened
  to contain c_i.
  Per configuration lo and hi are the sums of the ranges; R_lo = the smallest lo and R_hi = the largest hi over the
  configurations; R_core,lo and R_core,hi are the same over non-tail stages only; R_seq,lo/hi and R_core,seq,lo/hi are
  the extremes of the sequential sums over the configurations (rule variant RV-SEQ). For one component the envelope
  is [min(c, b), k_p + w k_n] (b = c without the partner's washout, w its washout factor, k_n <= 0); with thermal
  initial abundance [min, max](c, b), and the sequential scheme never overestimates the coupled solution for a
  lighter partner then (proto_overlap). K11 checks the envelope against coupled two-state equations; K17 checks the
  assembly and the grids. Within the scheme a stage's own washout acts before the partners' fractions; when
  concurrent washouts do not commute (non-parallel U or 2F directions, coupled blocks with different diag(P0)) the
  interleaving is not modelled, which is part of the theory margin (referee_protocol_r3).
- **Heavier states.** A heavier staged state N_j keeps washing out while N_i produces, and the sequential scheme never
  applies that washout to stage i's product. On coupled two-state equations (referee_protocol_r3; K11 (c)):
  - one-signed production (thermal initial abundance) is only lowered: by up to ~4x at M_j/M_i = 3 (K_ja = 1e3), by
    at most 6 % at M_j/M_i >= 10 (K_ja <= 1e4). HIERARCHICAL therefore asks for ratio 10 to heavier staged states;
  - with zero initial abundance a weakly self-washed entry is raised (the heavier washout removes the early negative
    part): up to x400 at M_j/M_i = 3, x56 at 10 and x4 at 30 for K_ia = 0.003, while entries with K_ia >= 3 change by
    at most 15 % at M_j/M_i >= 5. So in a history with zero initial abundance, an entry with own washout
    0 < K_ia < 3 that has a heavier staged state with M_j/M_i < max(10, 30/sqrt(K_ia)) is widened by letting the
    heavier washout multiply each of its two parts by any factor in [0, 1]: with [F_min, F_max] the range of F on the
    entry's box (its sequential and no-washout values included), each part ranges over v times [min(0, F_min),
    max(0, F_max)] (for v_p >= 0 >= v_n: up to v_p max(0, F_max) + v_n min(0, F_min), down to v_p min(0, F_min) +
    v_n max(0, F_max)). This no-cancellation bound scales with the entry's size; on the coupled two-state equations
    k_n <= coupled <= k_p holds in every case, within ~1.3x of the truth at the x414 case (referee_protocol_r3
    addendum, X-3). The count of such entries is printed; the sequential values (RV-SEQ) are unchanged.
- **Central configuration** (T_c, regimes by mass, M_Delta = m_R, options OFF): R_c, the stage contributions c_i (stage i's
  production alone) and washout sensitivities s_i = |R_c - R_c(stage i not washing)|/|R_c|. Stage i is RELEVANT iff
  |c_i|/sum_j |c_j| >= 0.1 or s_i >= 0.1. R_c,ph is the same configuration with phantom terms ON.
- **HIERARCHICAL** iff every relevant staged N_i has max(M_i, M_j)/min(M_i, M_j) >= 3 with every other N_j (staged or
  not) and M_j/M_i >= 10 with every heavier staged N_j: the CP asymmetries and the stages assume separated states
  (the overlap envelope brackets the staging error for lighter partners; heavier states as in the bracket above;
  quasi-degenerate states are outside the declared treatment). RV-HIER10 prints the verdict at ratio 10 to every
  state.
- **TUNED** iff Delta > 10 (sec. 1.4); RV-TUNE100 at 100.
- **A point PASSES** iff it is ACCEPTED, R_lo >= R_thr (= 0.980392), R_core,lo >= R_thr/2 (tail stages supply at most
  half), and it is not DL2.
- **Labels per card and history**, in this order:
  - **EMPTY**: no ACCEPTED exact point.
  - **PASS**: some passing point is HIERARCHICAL and not TUNED.
  - **FINE-TUNED-ONLY**: some point passes (non-hierarchical or tuned).
  - **FAIL**: every ACCEPTED exact point has R_hi < R_thr/3 AND the search diagnostics pass.
  - **SEARCH-LIMITED**: every ACCEPTED exact point has R_hi < R_thr/3 but a search diagnostic fails.
  - **THEORY-LIMITED**: otherwise; reported with its reasons: "tail" (every ACCEPTED point has R_core,hi < R_thr/3),
    "configuration" (some point with finite edges has R_lo < R_thr <= R_hi), "overlap" (every ACCEPTED point has
    R_seq,hi < R_thr/3: only the overlap treatment blocks the FAIL side), "heavier" (the heavier-state rule widened
    some ACCEPTED point), else "near-miss".
- **Search diagnostics** (for FAIL): (a) the best exact R_hi of seeds A and B agree within a factor 1.5, or both are below
  R_thr/10; (b) for each seed, the maximum of J_fail over the whole Sobol set is at most 1.2 times its maximum over the
  first half, or below R_thr/10; (c) the proxy calibration c_prox = the 95th percentile of max(R_c, R_c,ph)/J_fail over
  the exact points with J_fail > 1e-3 R_thr, and the bracket width B = max(1, the 95th percentile of
  R_hi/max(R_c, R_c,ph) over the exact points with max(R_c, R_c,ph) > 1e-3 R_thr): c_prox <= 3 and
  c_prox B max(J_fail over all samples) < R_thr/3 (if no exact point has J_fail > 1e-3 R_thr: max J_fail < 1e-3 R_thr).
- **Sub-flag MARGINAL** (on PASS): the best HIERARCHICAL, not TUNED passing point has R_lo < 3 R_thr.
- **Primary label** of a card = the better of its two histories (PASS > FINE-TUNED-ONLY > THEORY-LIMITED =
  SEARCH-LIMITED > FAIL > EMPTY); both are printed.
- **Verdict line**: "Test BAU: T0-P(real) <label> [H1 <label>, H2 <label>] (V3 <label>); T0-I <label> [H1, H2] (V3
  <label>); variants: ...; V5 Haar T0-P {...}, T0-I {...}; rule variants: RV-HIER10 T0-P(real) <label>, RV-TUNE100
  T0-P(real) <label>, RV-SEQ T0-P(real) <label>". The decisive item is T0-P(real)'s primary label. A failed control
  gives "Test BAU: BROKEN", a failed job "Test BAU: INCOMPLETE (...)".
- **The factor 3** on the FAIL side covers the neglected effects listed in sec. 1.7; a MARGINAL PASS is not robust to
  them.
- **Reported for every PASS or FINE-TUNED-ONLY card**: the passing points' ranges of m_1, Sigma m_nu, m_bb (light
  exchange), |vt| and its sign, rho_L, sigma_L, Delta, R_lo, R_hi, R_core,lo; the classes; M_1..M_3; the dominant state,
  its M/w and K (EFT-LIMITED if M/w > 0.1; LATE-DECAY); the largest |A_alpha alpha|/|Tr A| at the central
  configuration; the fraction of Sobol samples with J_pass >= R_thr (chart measure); for V3 also delta and theta23; for
  V6 the window fraction.

## 4. Controls (all must pass before bau_run.py runs; seeds sec. 0.5)

- **K0** prefix hash and marker; runtime versions, load paths and the BLAS/bytecode settings; sha256 of dip_run.json and
  the typed inputs at the JSON paths of sec. 0.4 (incl. the NuFIT NO and IO rows) to 1e-12; |V_CKM| from the typed
  angles against T0.primary.NO.setting.VL_abs to 1e-12.
- **K1 Takagi**: double, 2500 matrices (2000 random complex symmetric; 200 multiples of the identity; 100 each with
  singular values (1, 1, 2), (1e-14, 1, 2), (1e-12, 1e-6, 1)): reconstruction residual <= 1e-12 relative to ||M||,
  unitarity defect <= 1e-9; mpmath (dps 40), 20 matrices with singular values (1e-12, 1e-6, 1): residual <= 1e-30.
- **K2 reconstruction** (random D in [1e-3, 1e2], Haar V, mhat in [3e-12, 1e-10] GeV, complex |vt| in [1e-13, 1e-9]):
  (a) 200 points: every existing branch satisfies the physical equation evaluated in mpmath (V re-orthonormalised,
  genuine mpmath inverse of G) to relative residual <= 1e-25; branches per point are 0 or 8, and 8 occurs; (b) branch
  (0,0,0) at vt = 1e-20 equals the type-I G to 1e-8, and the type-I G equals m_D^T mhat^{-1} m_D/w to 1e-25; (c) six
  points with an existing family, 150 Newton starts each: >= 100 converge, and every converged Y is in the family in the
  Takagi frame (Y' = U_Z^T Y U_Z diagonal to |Y'_kl| <= 1e-8 sqrt|Y'_kk Y'_ll|, each Y'_kk equal to one of that
  direction's roots to 1e-8); the number of distinct members reached is printed.
- **K3 asymmetries** (h ~ 0.01 x Gaussian, T0-like scale): the EFT form of the N3 loop equals the CRV j = 3 term to 1e-6 at
  M3/M2 = 1e8; conjugating h and mhat^II flips eps^I and eps^II (1e-12); xi's series and closed form agree at 1e4 to
  1e-10; the regulators change eps by < 1e-6 at M_j/M_i = 10; f(1) = 2(1 - ln 2) to 1e-12, f continuous at y = 1e4 to
  1e-10, |f(1e8) - 1| <= 1e-8; the gauge dilution is 1 below M_WR, 1 at threshold to 1e-12, and equals its formula at
  1e14 to 1e-12.
- **K4 stages and tables**: thermal-initial kappa within 15 % of the fit of 2507.06144 eq. 37 for K in {0.1, 0.3, 1, 3,
  10, 30, 100, 1000}; ln(washout)/(-3 pi K/8) = 1 to 1e-6 for K in {0.1, 1, 10, 100}; the (K, P0) table reproduces 200
  random ODE values (log10 K in [-3, 5], log10 P0 in [-8, 0], alternating initial abundance) and the (K, z0) table 100
  random ODE values (log10 z0 in [-4, log10 30]) to |table - ODE| <= 0.05 |ODE| + 1e-6; the omega spline reproduces
  quadrature at 50 random z0 to 1e-6.
- **K5 benchmark** tau_A of 2507.06144 Table 1 (alpha = (1,5,1), masses (1 MeV, 2 GeV, 100 GeV), its PMNS and V_L angles
  and phases, m_1 = 2.6 meV, Dm_sol = 8.65 meV, Dm_atm = 50.1 meV, type I, zero initial abundance at T_start = 1e16, no
  light-mass running, N2 two-flavour and N1 three-flavour as in eq. 27 of the paper, N3 in the loops only, no band rule,
  options OFF): eta_B > 0 and eta_B/6.1e-10 in [1/1.5, 1.5] (the benchmark's own normalisation). tau_B and mu, and
  tau_A with the options, are reported.
- **K6 mapping and cap**: (a) at 20 random points (m_1 log-uniform in [1e-3, 2e-2] eV, DIP's Majorana phases a21, a31
  uniform), the singular values of the type-I M_R in the DIP-literal mapping equal those of DIP's
  M_R = -M_D^T (U diag(1/m) U^T) M_D (M_D = V_CKM^dag D V_CKM, U = U_PDG diag(1, e^{i a21/2}, e^{i a31/2})) to 1e-6, and
  those of the physical mapping differ by > 1e-3 at >= 18 of the 20; (b) the refined m_1,min of the accepted set in the
  DIP-literal mapping (DIP's 90x90 phase grid, 5 Nelder-Mead polishes with xatol 1e-7, fatol 1e-3, maxiter 2000, brentq
  in log10 m_1 on [-3, -2] with xtol 1e-5) equals 2.8638883e-3 eV to 5e-4; the physical and V_L = 1 values are recorded.
- **K7 bookkeeping**: for a 2F N2 stage then a 3F N1 stage, the scheme equals eq. 27 plus N1's own production built from
  the same solutions, for zero and thermal initial abundance; 3F then 3F equals sum_alpha eps_{2 alpha} kappa_{2 alpha}
  w_{1 alpha} plus N1's production; with phantom terms ON it equals eq. 27 with its phantom bracket; all to 1e-12; in the
  U regime an asymmetry along l_3 is untouched by an N2 stage with l_2 orthogonal to l_3 and multiplied by w with
  l_2 = l_3 (1e-12); the staging rule of the fast evaluator equals the exact one at 100 random spectra, both histories.
- **K8 conjugation**: conjugating mhat, V_L and vt flips R_lo <-> -R_hi, R_seq,lo <-> -R_seq,hi and R_c (exact
  evaluation, every branch, real and complex vt, and type I, both histories) to 1e-9 of the sequential scale;
  conjugating h and negating eps flips the fast scheme to 1e-9 (50 random points, both histories).
- **K9 charts** (random D, Haar V, NO masses): complex-vt window: all 8 branches exist at mapped points and none just
  outside; real vt > 0: all exist below the limit and none above it (x (1 + 1e-6)); real vt < 0: all exist; in mpmath at
  chart coordinates 0, 0.5 and 1 existence agrees with the double chart.
- **K10 coherences**: the sqrt(w) rule reproduces the density-matrix ODE dA/dz = -(W/2){P, A} on the physics referee's
  counter-example (N3 leaves |e><e|, an unflavoured N2 along (e + mu)/sqrt2 with K_2 in {1e-3, 0.3, 3, 30}, N1 washes
  e) to 1e-6 relative.
- **K11 stage overlap** (two states, one flavour component of N2 washed by P0 K_2 and by N1 with K_1; coupled common-z
  Boltzmann equations; both initial abundances): (a) P0 = 1, K_2 in {0.003, 0.01, 0.1, 1, 3, 10}, K_1 in {0.3, 3, 10},
  mass ratio in {3, 10, 15, 30, 100} (180 cases): where the rule of sec. 3 makes N1 overlap, the envelope of sec. 3
  (ordered fractions, computed by the code's own routine) contains the coupled value (1e-3); elsewhere the sequential
  value lies within [0.5, 1.01] of it; (b) K_2 in {3, 10}, P0 in {0.1, 0.01, 0.001}, mass ratio in {10, 30, 100},
  K_1 in {1, 3, 10} (108 cases; P0 K_2 < 3, so N1 overlaps): the envelope contains the coupled value (1e-3); (c) a
  HEAVIER state washing the producer's component during stage i (K_i in {0.01, 0.1, 1, 3}, K_ja in {1e2, 1e3, 1e4},
  mass ratio in {3, 5, 10, 30}, both initial abundances; 96 cases): coupled/sequential >= 0.9 at ratio >= 10, every
  zero-initial case with coupled/sequential > 1.2 lies inside the heavier-state rule of sec. 3, and every coupled
  value lies inside that rule's bound [k_n, k_p] (1e-6).
- **K12 flavour coupling**: a coupled block with C = 1 equals the uncoupled kappas (1e-7); expm(-omega diag(K) C3) equals
  the integrated washout matrix (1e-6); C2 and C3 equal their typed fractions.
- **K13 stage completeness**: zero-initial kappa > 0 at every P0 = 1 table node; zero-initial kappa = 9 pi^2 K^2/64 to 1 %
  at K = 1e-5 and 1e-4; thermal kappa >= 0.999 at K = 1e-4.
- **K14 quark-sector convention**: with M_u = V^dag D_u V in the basis where M_d is diagonal (V PDG, random angles and
  phase), the barred-convention V_CKM = U_uL^dag U_dL reproduces |V| and the Jarlskog invariant J(V) (not J(V^*)) to
  1e-9 at 20 points.
- **K15 forward round trip** at the card's hierarchy: 20 random G (singular values log-uniform in [1e-10, f_max]), the T0
  masses D, V = V_CKM x random phases, vt > 0, < 0 and complex: mhat := vt G^* + m_D (wG)^{-1} m_D^T in mpmath; some
  branch of the reconstruction reproduces G (Takagi values and the matrix) to 1e-20.
- **K16 type-I limit end to end** (5 synthetic points, both histories, the full bracket): vt = -1e-20, branch (0,0,0)
  gives R_lo, R_hi and the sequential values of the type-I evaluation to 1e-6.
- **K17 overlap envelope** (150 synthetic configurations: three staged states with random regimes in decoherence order,
  random h, K, eps and stage solutions, random phantom and coupling switches; the heaviest or the middle state
  producing): for every kappa entry the assembled F(t) equals the scheme with fractional partner washouts at three
  random t (1e-9 of the component scale), and its ends equal the sequential and no-washout runs (1e-9); a fine scan
  finds nothing beyond the grid extremes (one partner: 20001 uniform and 4001 logarithmic points down to 1e-12, 1e-6
  of max |F|; two partners: 401 + 401 per axis down to 1e-10, 1e-4 of max |F|); every partner regime occurs with
  coupling OFF and ON. An interfering U -> U -> U geometry (producer along e, partner along (e + mu)/sqrt2 with
  w = e^-20, later state along (cos 15 deg, -sin 15 deg, 0) with w = e^-40) has its envelope minimum <= 1e-9 and below
  min(ends) - 0.1 max(ends), and stage_envelope returns that minimum (1e-12) and the larger end (1e-9) without
  fallback. The entry washouts K_ia and the partner rule of sec. 3 reproduce ten and four typed cases. On 40 random
  entries with v_p > 0 > v_n the ordered range lies inside the unordered one and contains both ends (1e-9), and a
  finer grid (15998 points; 1025 per axis) moves it by at most 1e-4 of max |F| (v_p - v_n).

## 5. Expected outcomes and priors

| outcome | prior |
|---|---|
| T0-I: FAIL | 40 % |
| T0-I: THEORY-LIMITED or SEARCH-LIMITED | 52 % |
| T0-I: PASS or FINE-TUNED-ONLY | 8 % |
| T0-P(real): PASS | 25 % |
| T0-P(real): FINE-TUNED-ONLY | 15 % |
| T0-P(real): THEORY-LIMITED or SEARCH-LIMITED | 50 % |
| T0-P(real): FAIL | 10 % |

(T0-I's FAIL prior was lowered from the draft's 90 % to 70 % because the lepton-quark phases, flavour coupling and
phantom terms were not in the scout's scan. Both FAIL priors were lowered again before the freeze, to 40 % and
10 %: the overlap envelope's no-washout end makes R_hi < R_thr/3 hard to reach when strongly washing states overlap
(referee_protocol_r2 S5), and in H2 the heavier-state rule widens it near a heavier staged state
(referee_protocol_r3 X-2, X-3); RV-SEQ and the reasons "overlap" and "heavier" report those cases.)

## 6. What the outcomes mean

- **T0-I FAIL, T0-P(real) PASS.** The construction's natural texture makes the baryon asymmetry only through parity's
  type-II term. That gives the parity sector (so far a nuisance) a cosmological role and turns the passing region into
  neutrino predictions (m_1, m_bb, the sign of vt, the branch). The mechanism is PS-generic, but exact B makes it the
  only route: the first positive cosmological consequence of the declared theory, conditional on T0, S_u = +1 and
  reading N. A MARGINAL PASS says the same with no margin for the neglected effects.
- **Both FAIL.** Under reading N the only data-fixed heavy spectrum is excluded by cosmology in both histories, including
  flavour coupling, phantom terms, the T_g and M_Delta bands and the overlap bound. The Dirac neutrino matrix must then
  differ from M_u (a sizeable (15,2,2) contribution, native to the menu, DIP S9) or the declared idealisations fail
  (sec. 0.1 scope). A clean negative for T0 with S_u = +1, not for the construction.
- **FINE-TUNED-ONLY / THEORY-LIMITED / SEARCH-LIMITED.** Recorded with the tuning, the configuration or the diagnostic
  that limits the decision. THEORY-LIMITED with the reason "overlap" or "heavier" (RV-SEQ FAIL or SEARCH-LIMITED)
  reads: the sequential values stay below the threshold everywhere, but the staging model cannot exclude a pass when
  overlapping washout is removed, or when a heavier state's washout breaks the cancellation in a weak zero-initial
  producer; a likely negative that this protocol does not certify.
- In every case: the result is PS-generic in mechanism and reading-N-specific in its forcing; it says nothing about the
  fibre.

## 7. Scripts, outputs, budget

- SR/scripts/bau_common.py: inputs, K0, logging, Takagi (double and mpmath), charts, reconstruction, CP asymmetries,
  stage solver, tables, scheme (exact and fast), evaluators, polish, scan, labels, diagnostics.
- SR/scripts/bau_controls.py: K0-K17 -> SR/results/bau_controls_runN_output.txt, bau_controls.json.
- SR/scripts/bau_run.py: the cards and variants -> SR/results/bau_run_runN_output.txt, bau_run.json, and
  bau_run_runN_checkpoint.jsonl (one line per finished job, failed jobs included).
- Both use worker pools of 8 processes (tables; the 66 card x variant x history jobs, longest first).
- Budget (estimates, not rules): controls ~20 min; tables ~5 min; the run ~10-15 h of CPU, ~2 h wall.

(Results follow below; nothing above this line was edited after the run.)

## Results (run 1, 29 September 2026)

### Verdict under the frozen rules

**T0-P(real): PASS in both histories (H1 PASS, H2 PASS), not MARGINAL; RV-HIER10, RV-TUNE100 and RV-SEQ agree.
T0-I: THEORY-LIMITED (H2 FAIL, certified; H1 blocked only by the overlap envelope, its sequential values stay at or
below 0.15 of eta_B^obs).** The full verdict line is printed with the tables below.

- The run: controls K0-K17 ALL PASS (bau_controls run 1, 16:10-16:27); bau_run run 1 16:27-17:47 (4779 s, pool of 8),
  66 jobs, none failed. Envelope fallbacks 0 at every exact point (assembled-end deviation at most 1e-10). No code or
  text above the marker changed after the freeze (prefix sha256 08e76264...f13e); no deviations.
- Decisive card, H1 (thermal N from T_g): 103 of 412 accepted exact points pass; 7 are HIERARCHICAL and not TUNED
  ("strict"). Best strict point: R_lo 12.2 (R_hi 20.5), M = (1.04e13, 1.04e14, 1.87e14) GeV, N1 dominant with
  K = 66, Delta = 1, vt = +3.3e-11 GeV (branch class 11). No H1 point uses the heavier-state rule (thermal history).
- Decisive card, H2 (T_RH = 1e12 GeV, zero initial N): 47 of 415 pass; 24 strict. Best strict point: R_lo 6.84
  (R_hi 14.1), M = (6.3e4, 3.00e12, 4.8e13) GeV, N2 dominant with K = 53, Delta = 9.6, vt = -5.0e-10 GeV (class 2).
  The best strict point with Delta = 1: R_lo 6.73, M = (3.00e12, 7.2e13, 1.9e14) GeV, N1 dominant, vt = +4.6e-11 GeV.
  The heavier-state rule widened 73 accepted points (10 of the passing ones), none of the strict passes.
- T0-I: H2 FAIL with all three search diagnostics passing (best R_hi 0.0129; c_prox 0.999, width 1.03). H1
  THEORY-LIMITED with reasons "configuration" and "overlap": the overlap envelope's no-washout end lifts 2 of 40 points
  above R_thr/3 (max R_hi 1.03), while the sequential values stay at or below 0.147. RV-SEQ gives SEARCH-LIMITED there
  because the two seeds' best sequential values differ (0.147 and 0.0125; diagnostic (a)).
- Variants: every T0-P variant is PASS (V0, V1, V2, V3, V4, V6); T0-I variants are FAIL (V1, V4) or THEORY-LIMITED
  (V0, V2, V3). V5 (ten Haar-random V_L): T0-P PASS 6, FINE-TUNED-ONLY 4; T0-I FAIL 8, SEARCH-LIMITED 1,
  THEORY-LIMITED 1.
- Against the priors (sec. 5): T0-P(real) PASS had 25 %; T0-I THEORY-LIMITED or SEARCH-LIMITED had 52 %.

### Reading (sec. 6)

- The construction's natural texture T0 (M_nuD = M_u at m_R, S_u = +1), in its own P-type left-right seesaw with the
  type-II term that parity forces, produces the observed baryon asymmetry in both declared histories. Without that
  term (T0-I) it does not: H2 is a certified FAIL, and in H1 the sequential values reach at most 15 % of eta_B^obs
  (the label is THEORY-LIMITED only because the overlap envelope cannot exclude a pass there).
- So the pre-registered reading "T0-I FAIL, T0-P(real) PASS" applies, with one qualification: T0-I's primary label is
  THEORY-LIMITED, not FAIL, for the reason just given. Parity's type-II term, declared a nuisance (DIP D8), is what
  makes the baryon asymmetry. This is the first positive cosmological consequence of the declared theory, conditional
  on T0, S_u = +1, reading N and the two declared histories.
- The mechanism is PS-generic, as sec. 0.1 said: T0-P passes for 6 of 10 Haar-random V_L and in every variant. The
  work is done by T0's Dirac masses together with the type-II term, not by the CKM-like V_L.

### Caveats that bound the PASS (read before citing it)

1. **Tail-boundary concentration.** 6 of the 7 strict H1 passes have their producing state within 1e-5 of
   z_start = M/T_c = 3, the edge of the frozen tail rule (a stage with z_start > 3 is a tail stage and cannot carry a
   PASS); in H2, 22 of the 24 have z_start between 2.975 and 3 (21 within 3e-4 of 3). The search drives the producer to the largest non-tail mass because the CP asymmetry grows
   with M. Interior strict passes exist in both histories, with thinner margins:
   - H1: z_start = 1.21, R_lo 1.58 (R_hi 3.27);
   - H2: z_start = 2.88, R_lo 3.47, and z_start = 1.70, R_lo 1.04.
   Restricted to z_start < 2.9, H1 would be a MARGINAL PASS and H2 a PASS. The frozen labels do not use this
   restriction; it is reported because the tail rule itself idealises an exponential T_start sensitivity, and the edge
   points are the most sensitive to it.
2. **Declared histories.** H1 (thermal N from the gauge-decoupling temperature T_g) and H2 (instantaneous reheating to
   1e12 GeV with zero N) are declared idealisations (sec. 1.7), not a bracket of all histories.
3. **Type-II range and tuning.** Every strict point with vt > 0 (all 7 in H1; classes 10, 11, 15 in H2, 17 points) has
   |vt| = 3.3e-11 to 9.9e-11 GeV, inside the declared range, and Delta = 1. The 7 strict H2 points with vt < 0
   (class 2) have |vt| = 1.9e-10 to 5e-10 GeV, reaching the declared soft upper edge of the type-II range (DIP D8,
   beta/rho <= 1), with Delta = 1.8-9.7, up to just below the TUNED threshold 10.
4. **Staging model.** No strict pass relies on the heavier-state widening. The Delta L = 2 integrals of the strict
   passes (0.13-0.91) are folded into R_lo, and the MARGINAL flag (R_lo < 3 R_thr) is off in both histories (best
   strict R_lo 12.2 in H1, 6.84 in H2). The neglected effects of sec. 1.7 (spectator processes, Delta L = 1
   scatterings, running between m_R and M_i, momentum dependence) are not in R_lo; the factor-3 margin of sec. 3
   applies to the FAIL side only.
5. **Fast-search domain (V1 only).** With V_L = 1 many Sobol samples fall outside the (K, P0) table domain (flavour
   projections below 1e-10); this affects that variant's search only, not the exact evaluations.

### Neutrino ranges of the strict passing points (T0-P(real))

- H1: m_1 5.1-12 meV, Sigma m_nu 65.5-78.3 meV, m_bb 1.4-6.1 meV; vt > 0 with |vt| 3.3e-11 to 6.6e-11 GeV
  (0.033-0.066 eV); branch classes 10, 11, 13, 14; dominant state at 4.2e12-1.04e13 GeV (M/w 0.036-0.088), K 66-103.
- H2: m_1 2.8-23 meV, Sigma m_nu 62-103 meV, m_bb 0.28-17.5 meV; vt of both signs, |vt| 4.6e-11 to 5.0e-10 GeV;
  classes 2, 10, 11, 15; dominant state at 1.7e12-3.0e12 GeV (M/w 0.014-0.025), K 53-160.
- These are not sharp predictions: together they span most of the normal-ordering window allowed by NuFIT 6.0 and
  DESI DR2. The sign of vt is fixed (positive) only in H1.

### Verdict line and run record

```
Test BAU: T0-P(real) PASS [H1 PASS, H2 PASS] (V3 PASS); T0-I THEORY-LIMITED [H1 THEORY-LIMITED, H2 FAIL] (V3 THEORY-LIMITED); variants: V0 DIP slice T0-P PASS; V0 DIP slice T0-I THEORY-LIMITED; V1 V_L=1 T0-P PASS; V1 V_L=1 T0-I FAIL; V2 DIP-literal T0-P PASS; V2 DIP-literal T0-I THEORY-LIMITED; V4 IO T0-P PASS; V4 IO T0-I FAIL; V6 CPV T0-P PASS; V5 Haar T0-P {'FINE-TUNED-ONLY': 4, 'PASS': 6}, T0-I {'FAIL': 8, 'SEARCH-LIMITED': 1, 'THEORY-LIMITED': 1}; rule variants: RV-HIER10 T0-P(real) PASS, RV-TUNE100 T0-P(real) PASS, RV-SEQ T0-P(real) PASS
```

Frozen prefix sha256: 2b5fc90aca1f992b857e4c1970a43af24628e2d380ae4958330473521b582e63 (run 1); controls all pass: True; run elapsed 4779 s; pool 8.

### Controls

| control | pass | key numbers |
|---|---|---|
| K0 | True |  |
| K1 | True | residual 3.03e-15; unitarity 3.7e-10; mp_residual 1.9e-40 |
| K2 | True | worst_residual 2.44e-29; rel_typeI 4.1e-10 |
| K3 | True | eft_vs_crv 3.8e-09; conjugation 0; xi_continuity 1.15e-12; regulator 9.56e-12; f_ak [0.0, 1.0804690475652023e-12, 6.666666663157628e-09]; dilution 5.55e-17 |
| K4 | True | table_worst 0.74; table_U_worst 0.459; omega_worst 8.35e-08 |
| K5 | True | ratio 1.28; M [332370.52740635927, 459644959788.53577, 222239558595632.7]; options [0.8257776334880965, 1.2803256791693867] |
| K6 | True | lit_rel 4.43e-08; dip_literal 0.00286; physical 0.00286; VL1 0.00269 |
| K7 | True | zero [2.220446049250313e-16, 2.220446049250313e-16, 0.0]; thermal [0.0, 2.220446049250313e-16, 2.220446049250313e-16]; U 2.22e-16; staging_mismatch 0 |
| K8 | True | exact_worst 0; fast_worst 0; n 17; n_unbounded 0 |
| K9 | True | bad {"C_in": 0, "C_out": 0, "R_in": 0, "R_out": 0, "Rm_in": 0}; counts {"C_in": 16000, "C_out": 10904, "R_in": 8528, "R_out": 16000; mp_fail 0; mp_n 810 |
| K10 | True | worst 2.08e-13 |
| K11 | True | rows_flavour [["zero", 3.0, 0.1, 10.0, 1.0, 0.02398209634145956, 0.024741; rows_heavier [["zero", 0.01, 100.0, 3.0, 0.0001308743161116191, 0.0127888; n_env 144; n_seq 36; bad_env 0; bad_seq 0 |
| K12 | True | identity 0 |
| K13 | True | node_min 0.0193; weak [0.007354184824664323, 0.0005182194277782992]; thermal 1 |
| K14 | True | worst 2.23e-11 |
| K15 | True | worst 3.1e-29; fails 0 |
| K16 | True | worst 7.97e-09 |
| K17 | True | assembly 5.47e-14; ends 2.61e-14; scan1 0; scan2 0; n_frac 1.14e+03; n1 167 |

### Labels

| card | primary | H1 | H2 | RV-HIER10 | RV-TUNE100 | RV-SEQ | marginal |
|---|---|---|---|---|---|---|---|
| T0-P(real) | PASS | PASS | PASS | PASS | PASS | PASS | False |
| T0-I | THEORY-LIMITED | THEORY-LIMITED | FAIL | THEORY-LIMITED | THEORY-LIMITED | SEARCH-LIMITED | False |
| V0 DIP slice T0-P | PASS | FINE-TUNED-ONLY | PASS | PASS | PASS | PASS | False |
| V0 DIP slice T0-I | THEORY-LIMITED | THEORY-LIMITED | FAIL | THEORY-LIMITED | THEORY-LIMITED | SEARCH-LIMITED | False |
| V1 V_L=1 T0-P | PASS | PASS | PASS | PASS | PASS | PASS | False |
| V1 V_L=1 T0-I | FAIL | FAIL | FAIL | FAIL | FAIL | FAIL | False |
| V2 DIP-literal T0-P | PASS | PASS | PASS | PASS | PASS | PASS | False |
| V2 DIP-literal T0-I | THEORY-LIMITED | THEORY-LIMITED | FAIL | THEORY-LIMITED | THEORY-LIMITED | THEORY-LIMITED | False |
| V3 delta,s23 free T0-P | PASS | PASS | PASS | PASS | PASS | PASS | False |
| V3 delta,s23 free T0-I | THEORY-LIMITED | THEORY-LIMITED | THEORY-LIMITED | THEORY-LIMITED | THEORY-LIMITED | THEORY-LIMITED | False |
| V4 IO T0-P | PASS | FINE-TUNED-ONLY | PASS | PASS | PASS | PASS | False |
| V4 IO T0-I | FAIL | FAIL | FAIL | FAIL | FAIL | FAIL | False |
| V5 Haar 00 T0-P | PASS | FINE-TUNED-ONLY | PASS | PASS | PASS | PASS | True |
| V5 Haar 00 T0-I | FAIL | FAIL | FAIL | FAIL | FAIL | FAIL | False |
| V5 Haar 01 T0-P | FINE-TUNED-ONLY | FINE-TUNED-ONLY | THEORY-LIMITED | FINE-TUNED-ONLY | FINE-TUNED-ONLY | FINE-TUNED-ONLY | False |
| V5 Haar 01 T0-I | FAIL | FAIL | FAIL | FAIL | FAIL | FAIL | False |
| V5 Haar 02 T0-P | FINE-TUNED-ONLY | FINE-TUNED-ONLY | THEORY-LIMITED | FINE-TUNED-ONLY | FINE-TUNED-ONLY | FINE-TUNED-ONLY | False |
| V5 Haar 02 T0-I | FAIL | FAIL | FAIL | FAIL | FAIL | FAIL | False |
| V5 Haar 03 T0-P | PASS | FINE-TUNED-ONLY | PASS | PASS | PASS | PASS | True |
| V5 Haar 03 T0-I | FAIL | FAIL | FAIL | FAIL | FAIL | FAIL | False |
| V5 Haar 04 T0-P | PASS | PASS | PASS | PASS | PASS | PASS | False |
| V5 Haar 04 T0-I | THEORY-LIMITED | THEORY-LIMITED | THEORY-LIMITED | THEORY-LIMITED | THEORY-LIMITED | FAIL | False |
| V5 Haar 05 T0-P | FINE-TUNED-ONLY | FINE-TUNED-ONLY | THEORY-LIMITED | FINE-TUNED-ONLY | FINE-TUNED-ONLY | FINE-TUNED-ONLY | False |
| V5 Haar 05 T0-I | FAIL | FAIL | FAIL | FAIL | FAIL | FAIL | False |
| V5 Haar 06 T0-P | FINE-TUNED-ONLY | FINE-TUNED-ONLY | THEORY-LIMITED | FINE-TUNED-ONLY | FINE-TUNED-ONLY | FINE-TUNED-ONLY | False |
| V5 Haar 06 T0-I | FAIL | FAIL | FAIL | FAIL | FAIL | FAIL | False |
| V5 Haar 07 T0-P | PASS | PASS | PASS | PASS | PASS | PASS | False |
| V5 Haar 07 T0-I | FAIL | FAIL | FAIL | FAIL | FAIL | FAIL | False |
| V5 Haar 08 T0-P | PASS | FINE-TUNED-ONLY | PASS | PASS | PASS | PASS | True |
| V5 Haar 08 T0-I | SEARCH-LIMITED | SEARCH-LIMITED | SEARCH-LIMITED | SEARCH-LIMITED | SEARCH-LIMITED | SEARCH-LIMITED | False |
| V5 Haar 09 T0-P | PASS | PASS | PASS | PASS | PASS | PASS | False |
| V5 Haar 09 T0-I | FAIL | FAIL | FAIL | FAIL | FAIL | FAIL | False |
| V6 CPV T0-P | PASS | FINE-TUNED-ONLY | PASS | PASS | PASS | PASS | False |

### Card details (primary cards and variants; V5 omitted)

| card | hist | label (reasons) | RV-SEQ | n exact / acc / passing | best R_lo | best R_hi | best R_seq_hi | best R_core_lo | best M (GeV) | best cls | dom | Delta | m1 (eV) | Sum m (eV) | m_bb (eV) | abs vt (GeV) | diag a/b/c (c_prox, width) | acc samples | out-of-domain | env fallback / check |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| T0-P(real) | H1 | PASS | PASS | 412 / 412 / 103 | 1.98e+06 | 5.49e+06 | 5.49e+06 | 1.98e+06 | 6.07e+12 6.07e+12 4.27e+13 | 3 | 0 | 6.15 | 0.0188 | 0.0931 | 0.0198 | 5e-10 | - | 277216 | 0 | 0 / 6.07e-12 |
| T0-P(real) | H2 | PASS | PASS | 415 / 415 / 47 | -3.23e+05 | 5.57e+05 | 2.33e+05 | 0 | 3.58e+12 3.58e+12 5.12e+13 | 3 | 0 | 7.56 | 0.0101 | 0.0745 | 0.0108 | 5e-10 | - | 277138 | 0 | 0 / 3.03e-13 |
| T0-I | H1 | THEORY-LIMITED (configuration,overlap) | SEARCH-LIMITED | 40 / 40 / 0 | -0.199 | 1.03 | 0.0103 | -0.199 | 3.43e+04 8.58e+10 4.24e+12 | 0 | 1 | 1 | 0.00763 | 0.0699 | 0.00358 | 0 | - | 13230 | 0 | 0 / 4.76e-15 |
| T0-I | H2 | FAIL | FAIL | 40 / 40 / 0 | 0.00607 | 0.0129 | 0.0125 | 0.00607 | 9.23e+03 1.45e+09 1.33e+14 | 0 | 1 | 1 | 0.023 | 0.103 | 0.0227 | 0 | True/True/True (0.999, 1.03) | 13239 | 0 | 0 / 2.25e-15 |
| V0 DIP slice T0-P | H1 | FINE-TUNED-ONLY | FINE-TUNED-ONLY | 203 / 203 / 40 | 2.08e+06 | 5.56e+06 | 5.56e+06 | 2.08e+06 | 5.89e+12 5.89e+12 4.54e+13 | 3 | 0 | 6.48 | 0.0183 | 0.0918 | 0.0191 | 5e-10 | - | 141631 | 0 | 0 / 2.04e-12 |
| V0 DIP slice T0-P | H2 | PASS | PASS | 200 / 200 / 16 | -164 | 442 | 261 | -164 | 2.33e+12 1.01e+13 3.40e+13 | 3 | 0 | 19.1 | 0.00575 | 0.0666 | 0.00716 | 5e-10 | - | 141653 | 0 | 0 / 1.86e-11 |
| V0 DIP slice T0-I | H1 | THEORY-LIMITED (overlap) | SEARCH-LIMITED | 13 / 13 / 0 | -8.22e-08 | 0.551 | 0.057 | -8.22e-08 | 1.50e+05 3.64e+10 2.97e+12 | 0 | 1 | 1 | 0.00632 | 0.0676 | 0.000137 | 0 | - | 6179 | 0 | 0 / 5.57e-15 |
| V0 DIP slice T0-I | H2 | FAIL | FAIL | 13 / 13 / 0 | 0.00276 | 0.00673 | 0.00673 | 0.00276 | 9.46e+03 1.32e+09 1.43e+14 | 0 | 1 | 1 | 0.023 | 0.103 | 0.0226 | 0 | True/True/True (0.997, 1) | 6196 | 0 | 0 / 2e-15 |
| V1 V_L=1 T0-P | H1 | PASS | PASS | 190 / 190 / 58 | 2.26e+06 | 5.67e+06 | 5.67e+06 | 2.26e+06 | 5.58e+12 5.58e+12 4.49e+13 | 3 | 0 | 6.45 | 0.0172 | 0.0894 | 0.0181 | 5e-10 | - | 138563 | 127062 | 0 / 1.13e-12 |
| V1 V_L=1 T0-P | H2 | PASS | PASS | 193 / 193 / 21 | -1.24e+03 | 1.24e+03 | -1.52e-07 | -2.3e-07 | 7.45e+05 1.19e+13 1.19e+13 | 10 | 1 | 1 | 0.00665 | 0.0681 | 0.000293 | 3.64e-10 | - | 138655 | 71688 | 0 / 8.3e-13 |
| V1 V_L=1 T0-I | H1 | FAIL | FAIL | 12 / 12 / 0 | 0.00558 | 0.00892 | 0.00892 | 0.00558 | 1.04e+04 1.29e+09 1.34e+14 | 0 | 1 | 1 | 0.023 | 0.103 | 0.0211 | 0 | True/True/True (0.996, 1) | 6595 | 6211 | 0 / 1.5e-15 |
| V1 V_L=1 T0-I | H2 | FAIL | FAIL | 12 / 12 / 0 | 0.00558 | 0.00892 | 0.00892 | 0.00558 | 1.04e+04 1.29e+09 1.34e+14 | 0 | 1 | 1 | 0.023 | 0.103 | 0.0211 | 0 | True/True/True (0.997, 1) | 6604 | 6004 | 0 / 1.38e-15 |
| V2 DIP-literal T0-P | H1 | PASS | PASS | 209 / 209 / 53 | 1.47e+06 | 5.08e+06 | 5.08e+06 | 1.47e+06 | 7.10e+12 7.10e+12 4.24e+13 | 3 | 0 | 5.97 | 0.0224 | 0.101 | 0.0209 | 5e-10 | - | 138586 | 0 | 0 / 5.4e-12 |
| V2 DIP-literal T0-P | H2 | PASS | PASS | 206 / 206 / 24 | -35.4 | 5.59e+03 | 0.358 | -0.00309 | 1.50e+10 9.12e+12 9.16e+12 | 9 | 2 | 1 | 0.0149 | 0.0845 | 0.0088 | 4.6e-10 | - | 138624 | 0 | 0 / 5.24e-14 |
| V2 DIP-literal T0-I | H1 | THEORY-LIMITED (configuration) | THEORY-LIMITED | 20 / 20 / 0 | -1.07 | 2.92 | 1.46 | -1.07 | 3.21e+04 6.04e+11 6.06e+11 | 0 | 1 | 1 | 0.00795 | 0.0704 | 0.00388 | 0 | - | 6627 | 0 | 0 / 7.69e-13 |
| V2 DIP-literal T0-I | H2 | FAIL | FAIL | 20 / 20 / 0 | -0.00112 | 0.0945 | -5.2e-07 | -0.00112 | 5.83e+04 1.84e+09 4.45e+13 | 0 | 1 | 1 | 0.0138 | 0.082 | 0.00337 | 0 | True/True/True (1, 1.02) | 6607 | 0 | 0 / 2.8e-14 |
| V3 delta,s23 free T0-P | H1 | PASS | PASS | 204 / 204 / 53 | 2.61e+06 | 5.71e+06 | 5.71e+06 | 2.61e+06 | 4.84e+12 4.84e+12 4.52e+13 | 3 | 0 | 6.29 | 0.0151 | 0.0848 | 0.0148 | 5e-10 | - | 276347 | 0 | 0 / 3.34e-11 |
| V3 delta,s23 free T0-P | H2 | PASS | PASS | 206 / 206 / 30 | -2.4e+04 | 2.37e+04 | -7.43e-06 | -0.032 | 9.86e+09 8.49e+12 8.52e+12 | 9 | 1 | 1 | 0.0063 | 0.0675 | 0.00295 | 4.79e-10 | - | 276379 | 0 | 0 / 1.11e-13 |
| V3 delta,s23 free T0-I | H1 | THEORY-LIMITED (configuration) | THEORY-LIMITED | 28 / 28 / 0 | -2.44 | 5.65 | 2.84 | -2.44 | 1.17e+05 7.97e+11 7.99e+11 | 0 | 1 | 1 | 0.00169 | 0.0607 | 0.00211 | 0 | - | 13806 | 0 | 0 / 3.68e-13 |
| V3 delta,s23 free T0-I | H2 | THEORY-LIMITED (configuration,overlap,heavier) | FAIL | 26 / 26 / 0 | -0.989 | 2.28 | 0.00138 | -0.989 | 4.09e+04 5.00e+11 4.40e+12 | 0 | 1 | 1 | 0.00141 | 0.0603 | 0.00273 | 0 | - | 13805 | 0 | 0 / 5.27e-13 |
| V4 IO T0-P | H1 | FINE-TUNED-ONLY | FINE-TUNED-ONLY | 148 / 148 / 25 | 5.07e+04 | 1.21e+05 | 9.55e+04 | 5.07e+04 | 1.04e+13 1.04e+13 3.88e+13 | 3 | 0 | 10.8 | 0.0114 | 0.113 | 0.0364 | 5e-10 | - | 120417 | 0 | 0 / 4.84e-11 |
| V4 IO T0-P | H2 | PASS | PASS | 140 / 140 / 7 | 12.9 | 25.4 | 25.4 | 0 | 6.36e+12 1.46e+13 4.60e+13 | 3 | 0 | 4.6e+04 | 2.6e-06 | 0.0989 | 0.0467 | 5e-10 | - | 120417 | 0 | 0 / 1.42e-14 |
| V4 IO T0-I | H1 | FAIL | FAIL | 17 / 17 / 0 | 0.00666 | 0.0142 | 0.0138 | 0.00666 | 3.99e+03 1.50e+09 1.28e+14 | 0 | 1 | 1 | 0.024 | 0.134 | 0.0512 | 0 | True/True/True (0.995, 1.03) | 3794 | 0 | 0 / 3.41e-15 |
| V4 IO T0-I | H2 | FAIL | FAIL | 18 / 18 / 0 | 0.0067 | 0.0142 | 0.0138 | 0.0067 | 3.99e+03 1.50e+09 1.28e+14 | 0 | 1 | 1 | 0.024 | 0.134 | 0.0512 | 0 | True/True/True (0.998, 1.03) | 3801 | 0 | 0 / 4.57e-15 |
| V6 CPV T0-P | H1 | FINE-TUNED-ONLY | FINE-TUNED-ONLY | 110 / 110 / 45 | 2.85e+06 | 5.81e+06 | 5.81e+06 | 2.85e+06 | 4.44e+12 4.44e+12 4.86e+13 | 3 | 0 | 6.71 | 0.0133 | 0.0811 | 0.0132 | 5e-10 | - | 131704 | 0 | 0 / 3.23e-12 |
| V6 CPV T0-P | H2 | PASS | PASS | 112 / 112 / 16 | 3.55e+03 | 3.94e+03 | 3.91e+03 | 0 | 3.72e+12 3.79e+12 4.93e+13 | 3 | 0 | 6.7 | 0.0107 | 0.0757 | 0.0102 | 5e-10 | - | 131646 | 0 | 0 / 2.06e-14 |

### V5 Haar draws

| draw | T0-P(real) [H1, H2] | T0-I [H1, H2] |
|---|---|---|
| 00 | PASS [FINE-TUNED-ONLY, PASS] | FAIL [FAIL, FAIL] |
| 01 | FINE-TUNED-ONLY [FINE-TUNED-ONLY, THEORY-LIMITED] | FAIL [FAIL, FAIL] |
| 02 | FINE-TUNED-ONLY [FINE-TUNED-ONLY, THEORY-LIMITED] | FAIL [FAIL, FAIL] |
| 03 | PASS [FINE-TUNED-ONLY, PASS] | FAIL [FAIL, FAIL] |
| 04 | PASS [PASS, PASS] | THEORY-LIMITED [THEORY-LIMITED, THEORY-LIMITED] |
| 05 | FINE-TUNED-ONLY [FINE-TUNED-ONLY, THEORY-LIMITED] | FAIL [FAIL, FAIL] |
| 06 | FINE-TUNED-ONLY [FINE-TUNED-ONLY, THEORY-LIMITED] | FAIL [FAIL, FAIL] |
| 07 | PASS [PASS, PASS] | FAIL [FAIL, FAIL] |
| 08 | PASS [FINE-TUNED-ONLY, PASS] | SEARCH-LIMITED [SEARCH-LIMITED, SEARCH-LIMITED] |
| 09 | PASS [PASS, PASS] | FAIL [FAIL, FAIL] |

### Follow-up: Test BAU-E (edge case, 29 September 2026)

SR/RESULTS_2026-09-29_testBAU-E_edge_followup.md (its own frozen protocol and run): **EDGE-ROBUST and
TEMPERATURE-ROBUST in both histories.** T0-P(real) still passes with the tail rule tightened from z_start > 3 to
z_start > 2 (H1 best strict R_lo 10.3, H2 3.35) and to z_start > 1 (H1 4.98, H2 1.42, MARGINAL); the run-1 strict
passes survive moving the starting temperatures by x/2 in H2 (21 of 24 at all five factors) and in H1 wherever the
Delta L = 2 flag stays below 1 (2 of 7 at all five factors; the other five are DL2-flagged at x >= 1.4). Caveat 1
above is answered; caveats 2-5 stand. The strongest passes still use the heaviest producer the rule allows.
