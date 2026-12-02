# P4 -- adversarial referee of the supplier stage (P1 NCG, P2 QFT, P3 structure), 2026-09-22

STATUS: FINAL (2026-09-22). All scripts run; outputs next to each script in `scratchpad\missing\stage2\referee\`.

Inputs read in full: BRIEF.md, BRIEF2.md, P1_ncg.md, P2_qft.md, P3_structure.md (all three COMPLETE, none partial), and the
supplier scripts I re-ran or audited (`stage2\p2_t3_ew.py`, `p2_common.py`, `p2_t1_t2_output.txt`, `p2_t1_audit_output.txt`,
`p1_graded.py`/`_output.txt`, `p1_twosector_window.py`, `cle\cle_bb3.py`/`_output.txt`).
My scripts: `scratchpad\missing\stage2\referee\` (standalone; nothing imported from the repository; the CLE re-run uses P1's
scratch copies of the corpus `fst_check*.py`, copied again into `referee\cle_rerun\`). Nothing written to the repository.
Interpreter: Codex Python 3.12 with `SR\scripts\_deps`.
Labels: [C] computed here (script named), [E] corpus/verified reference, [I] my inference, [S] speculation.

## 1. Headline

1. **Every load-bearing number I re-derived with my own code is CONFIRMED.** That covers:
   - the cone shapes (1,-4,4) and (1,0,0), and ||P6 H||^2 = d, on random X (not just the two-parameter slice);
   - the vector shapes tr M_V^2 = 6.5 z^2 - 4 d (P1's 13 z^2 - 8 d in its normalisation), tr M_V^4 = (33,-88,64) and the
     D-term (2.5,-8,0);
   - the Casimir energies 13/2 (product) and 11/2 (maximally entangled) on the rank-one U(8) orbit;
   - P1's sector table (the f0 lock) and portal ratios (1,3,1,3)/0;
   - P2's Q9 up-lighter-than-down and rank-one EW quartic;
   - P3's so(6,4) facts: Killing signature (24,21), Lorentz image meeting k in dimension 3, generating 45, centraliser 0,
     and the unbounded 54' directions;
   - P2's sextet-decuplet split rate 6.72/16pi^2, derived analytically.
   [C: `referee\r1_cone_casimir.py`, `r2_lock_q9.py`, `r3_so64_flat.py`]
2. **P2's only "promising" candidate, Q9, is OVERSTATED, and a new tree-level hazard kills its general form.** Q9 is the
   Li-regime finite functional -c1 Tr D^4 + c2 (Tr D^2)^2.
   - On the full (1+15,2,2) Dirac block with the universal PS mass that Q9's own double trace supplies, the lightest
     multiplet at the nu_R vacuum is 16 real directions, all with right index = (lepton, R-up). They are a colour-singlet
     doublet plus a (3,2) leptoquark doublet, exactly degenerate.
   - The Q9 quartic restricted to them is identical along the singlet and the leptoquark rays. V(t) - V(0) =
     5.25, 36, 384 at t = 0.5, 1, 2 for both.
   - So tuning the Higgs light makes a colour-triplet scalar equally light, with no tree-level preference for the singlet vev.
   - Q9 works only on the minimal arena: the cone plus the colour-universal (1,2,2). Otherwise it needs one more sign,
     m^2(15,2,2) > m^2(1,2,2). [C: `r2_lock_q9.py` (C), (D)]
   - Q9 also has zero predictions. c1 and c2 are free, so lambda_H(Lambda) is free.
   - RG run (NEW) [C: `r9_q9_flow.py`, `r9b_q9_flow_c1.py`]:
     - The Li and portal signs are RG-stable.
     - The SM ray is the first to lose stability, which amounts to radiative PS -> SM breaking in the right direction.
     - But it happens at mu* ~ Lambda e^{-0.65/|a|}, i.e. within 0.3 e-folds of Lambda for a spectral-size flip, so the
       condensate sits at the cutoff. m_R/Lambda = 1/57 needs a flip about 14 times weaker than spectral.
   - Verdict: **open as an EFT compression of sec9, dead as a supplier.**
3. **NEW THEOREM, closing the last in-class loophole: the f0 lock holds for EVERY cutoff F, not only at a4.**
   - For constant fields in flat space, rank one minus any equal-norm spread is
     Delta V = int_0^{4M} mu(q) pi(q) dq, with mu >= 0 an explicit Abel-inverse weight and pi the Dirac gauge kinetic form
     factor. pi(q) = 4 int xi(1-xi) F(xi(1-xi) q) dxi is the textbook vacuum-polarisation kernel.
   - Hence a spectral action can prefer the SM-preserving Majorana vacuum at total scale M only if its gauge kinetic form
     factor is NEGATIVE somewhere at Euclidean p^2 <= 4 M Lambda^2, i.e. p <~ 2 m_R: a gauge ghost/tachyon at the Majorana
     scale.
   - Checks:
     - G'' = F exactly (sympy);
     - the form factor matches QED to 12 digits;
     - NNLS represents the tent kernels with mu >= 0 exactly, while a control function fails;
     - 15/15 sign-changing cutoffs that achieve rank-one preference show pi < 0 in the predicted window, including three that
       keep f2, f4 > 0.
   - This upgrades BRIEF2's "one wall, one sign" from a4 to all orders in the flat constant-field functional.
   [C: `r3_so64_flat.py`, `r6_formfactor.py`, `r7_lock_theorem.py`; section 2 R1-12]
4. **P1's "for ANY single trace on the cone, eta > 0 <=> alpha < 0" is FALSE as stated.**
   - Counterexample: a fermion whose Majorana Yukawa to the (6,1,1) part of the composite is -2 times its (10,1,3) Yukawa,
     M = H - 3 P6 H. Its single trace is (alpha, eta, kappa) = (1, 5, 3.25): positive, bounded, with a rank-one global minimum.
   - The reflection M = H - 2 P6 H (the uncrossed composite w w^T) gives exactly (1,0,0).
   - The programme's own fluctuation structure fixes c = 0, so this is model building. But it is one sector, untuned and
     one-sided (weight t > 0.8), so it is cheaper than P1's two-sector bosonic construction (1/33 < t < 1/24).
   - The M1(a) sign is therefore equivalent to a Wilson-coefficient sign in an honest EFT. On the cone, where X is a (4,1,2)
     scalar, it is the familiar lambda_2 < 0 of a (4,1,2) Higgs. [C: `r5_single_trace_shapes.py`; physics I]
5. **P2's (15,2,2) light-doublet route (Q7) is worse than reported.**
   - At the nu_R vacuum the spectral quadratic form on the full Dirac block has 112 exact zero modes. Only 16 directions are
     massive, at eigenvalue 8 in my units.
   - So the "light quark-coupled up doublet" is degenerate not only with a down partner but with colour octets and leptoquarks.
     A second PS mass split is needed before the Weyl lemma even applies. [C: `r2_lock_q9.py` (C)]
6. **P3 is sound.** The identified reading is excluded, M5 is dead and the separated reading follows. The algebra is exactly
   right, and the parity = LR-parity inertia argument checks by hand: P = +1 on V+ and (-,-,-,+) on V-. The "one citable
   result" is modest and correct.
7. **The CLE degeneracy is reproduced with a new seed: 32/32 off-orbit, charge-breaking zeros.** A purity-penalised search also
   reaches V = 1e-12 at the MAXIMALLY spread Majorana block (0.707, 0.707). Details in R1-6.
   - It is NOT a junk-quotient artefact: the curvature is independent of the representative, and pure-gauge points give V = 0.
   - The zeros obey exact per-block sum rules: the Majorana-R sum of s^2, the Dirac sum of s^2 and Tr D^2 are conserved,
     while Tr D^4 varies.
   - My reading [I, med-high]: on the PS first-order field space the Connes-Lott potential only sees trace-type data. It
     behaves like the double trace (eta = 0 on the cone), so it cannot select a shape. This is the same wall seen from the
     other side.
8. **Bottom line on suppliers.** Nothing in P1-P3 supplies M1(a), M1(b), M2, M3 or M4 from a principle.
   - M5 is not needed (separated reading).
   - The reading decision is supplied (separated), plus a second, finite-Wick/Krein sub-decision that P1 made explicit.
   - The honest minimal input set is:
     - one Majorana-shape sign: Li on the linear arena, lambda_2(X) < 0 on the cone;
     - one doublet-splitting sign;
     - explicit PQ breaking, or m_b from elsewhere;
     - on larger arenas, the (15,2,2)-(1,2,2) mass sign and the sextet-orientation sign;
     - two hierarchy tunings;
     - N_gen = 3;
     - the Yukawas.

## 2. R1 -- re-derivations (verdict per number)

| # | claim (lens) | my check | outcome | verdict |
|---|---|---|---|---|
| R1-1 | single trace on cone (1,-4,4), double trace (1,0,0), \|\|P6 H\|\|^2 = d (P1, P2, BRIEF2) | own C^8 = C^4 x C^2 construction, 40 random complex X, basis z^4, z^2 d, d^2 with z = tr X^dag X, d = det X^dag X (`r1_cone_casimir.py`) | (1,-4,4) resid 1.9e-15; (1,0,0) resid 1.7e-15; \|\|P6 H\|\|^2 = 1.000 d resid 2.7e-16 | CONFIRMED |
| R1-2 | tr M_V^2 = 13 z^2 - 8 d, tr M_V^4 = (33,-88,64), D-term (2.5,-8,0) (P1 2.3) | same script, equal couplings | 6.5 z^2 - 4 d (ratio -0.6154, identical; factor 2 = norm of H); (33,-88,64) resid 5e-16; D-term (2.5,-8,0) exactly | CONFIRMED |
| R1-3 | Peskin-Preskill/Casimir energy on the rank-one U(8) orbit: 13/2 product, 11/2 maximally entangled; massive vectors 9 vs 12; tr M_V^4 8.25 vs 3.75 (P2 T2b) | same script, random orientations | 6.5000 / 6.1724 / 5.7500 / 5.5000 at s2 = 0, 0.3, 0.5, 0.707; = 6.5 - 4 x (sextet fraction) exactly; massive 9/14/14/12; tr M_V^4 8.25/6.56/4.69/3.75; single trace constant (1.000) along the orbit | CONFIRMED (the sign of the physical conclusion is regulator-dependent, as P2 says) |
| R1-4 | f0 lock (P1 Finding 1.1): cone quartic and su(2)_R and Majorana kinetic weights all ∝ (w_pR + w_aR); portal up (1,3,1,3), down 0 | own 32-dim H_F, own block placement and gauge representation; covariance D(g.fields) = rho(g) D rho(g)^dag checked; commutant dim 4 (`r2_lock_q9.py` A) | pR, aR: (1,-4,4), others 0; su(2)_R only in pR, aR; Majorana kinetic only in pR, aR; up portal 0.25/0.75/0.25/0.75 = (1,3,1,3); down 0 in all four | CONFIRMED |
| R1-5 | Q9: up lighter than down (5 vs 6), EW quartic minimal at rank one (5.5 vs 5.75) (P2 T3 A5) | own implementation, same functional | up 22 vs down 24, EW quartic 23.0 (rank one) vs 23.5 (k_u = k_d); spectral sign gives 2 vs 0 and a k_u = k_d minimum. Numbers differ from P2's by normalisation of the double trace (32-dim H_F counts both copies); c2 is free, so only signs are meaningful | CONFIRMED (signs); the absolute ratios carry no information |
| R1-6 | CLE on the PS first-order field space with healthy BB-type trace and dynamical Majorana line: exactly degenerate, 24/24 zeros charge-breaking, rank-two Majorana (P1 3.4) | re-run of P1's setup (unmodified up to the minimisation) with a NEW seed, 32 starts, plus junk-representative independence, pure-gauge V = 0, sum rules, purity-penalised search (`referee\cle_rerun\r4_cle.py`) | see block below | see block below |
| R1-7 | sextet-decuplet split rate 2(gamma_10 - gamma_6) = -6.72/16pi^2 and 0.204 vs 2.45 at m_R (P2 T2a) | analytic: the gauge part of the MS-bar mass beta is -6 g^2 C_2(R) m^2 (gauge-independent); lambda- and Yukawa-contractions are U(8)-universal on H (P2's check 5.7e-14 and my R1-3). So the split rate is 6 g^2 (C_10 - C_6) m^2 = 6(0.28)(4) = 6.72 exactly. Integrated over 4 e-folds with \|m^2\| from 1 to 0.575, this gives about 0.04256 x 4 x 0.72 = 0.12 absolute, i.e. 0.21 relative to \|m_10^2(m_R)\| = 0.575 | analytic 0.21 vs P2 0.204; the bound with no shrinkage is 0.30 | CONFIRMED; the factor ~10 shortfall is robust |
| R1-8 | thermal Pi_10 - Pi_6 = g^2 T^2 (P2 T4b) | analytic: gauge thermal mass C_2 g^2 T^2/4, and (6.5 - 2.5)/4 = 1 | exact | CONFIRMED |
| R1-9 | P3: Killing signature (24+,21-), dim(Lorentz ∩ k) = 3, generated algebra 45, centraliser 0; 54' directions t = (0,0,0,-16) and (0,0,0,4) | own DeWitt Gram at lambda = -1/2 (inertia (6,4) reproduced), own congruence action, ad-matrix Killing form, explicit eta-selfadjoint S (`r3_so64_flat.py`) | (24,21,0), ratio 8.0000; 3; 45; 0; direction A t = (0,0,0,-16), direction B (0,0,0,4), both eta-selfadjoint | CONFIRMED |
| R1-10 | P1 family-graded window 2^(1/4) < r3 < sqrt 2; two-sector window 1/33 < t < 1/24 | analytic. Majorana quartic ∝ tr(W K^4) = 2 - r^4 < 0 needs r > 2^(1/4); kinetic ∝ tr(W K^2) = 2 - r^2 > 0 needs r < sqrt 2. The two-sector window uses delta_max = d/z^2 = 1/4, which I confirmed as the true maximum on the cone (s1^2 s2^2/(s1^2+s2^2)^2 <= 1/4) | exact | CONFIRMED (but see R2 on P1 headline 5) |
| R1-11 | P2 Q7/T3 A1: Majorana-induced mass form on the full Dirac block = up {4 x16, 0 x48}, down 0, cross 0 | own full 128-real quadratic form (`r2_lock_q9.py` C) | spectral form: 16 massive (eigenvalue 8 in my units), 112 zero modes; massive = right index (lepton, R-up) only | CONFIRMED, but the consequence is OVERSTATED (see R2-Q7) |
| R1-13 | P2's untested Q9 survival claim ("the flip must survive running; \|eta(Lambda)\| >~ 0.4 suffices") | Q9 boundary through P2's engine copy, RK4 (`r8_q9_boundary_rates.py`, `r9_q9_flow.py`, `r9b_q9_flow_c1.py`); spectral tensor and double-trace normalisation checked first | eta and the portal split are RG-stable, but the rank-one ray destabilises at t* = -0.3 (c1 = 1) and -1.9 (c1 = 0.15); alpha(m_R) = -0.26 in the c1 = 0.15 run | OVERSTATED: survival of the sign is not the issue; boundedness fails first (radiative breaking near Lambda) |

Not independently re-derived: P2's RG-improved flows (T3 split 0.56 -> 0.38 at m_R; mass-run trajectory; two-loop scalar ratio).
They run on P2's copy of the corpus Stage D engine, which P2 validated on the SM mass beta and O(N) two-loop. P2's own eta/alpha
column reproduces Stage D at t = -2.25, which is an internal reproduction. Robustness of "no crossing" in T3: MEDIUM.
- The fixed-coupling extrapolation crosses at t = -4.5, against m_R at t = -4.05, so the verdict leans on the RG deceleration
  (lambda running down).
- The linear arena is formally unbounded beyond t = -2.25.
- Two-loop/one-loop is about 0.3-0.5 at Lambda.
The sign of the verdict is probably right. Its margin is a factor of about 2, not a factor of 10.

### R1-6 CLE re-run (block) -- `referee\cle_rerun\r4_cle.py`, output `r4_cle_output.txt`
- Setup reproduced exactly: dim pi(Omega^1) 48, junk 72, field space 24 = 8 + 16, kinetic +4 on all 24 (BB-type), Hessian 19 zero
  modes and 5 positive. The Dirac-only line gives one mode at sqrt2 |D_dir| plus 7 zeros, which is corpus E5 "no Majorana line".
  - P1's bidoublet masses (0.392, 0.911, 0.911, 1.636) differ from corpus E5 "generic" (0.58, 0.83, 0.83, 1.53). This is a
    different random draw (m_d/m_u = 3.75 against the corpus's 2.16; `SR\RESULTS_2026-09-17_connes_lott_elsner.md` l.58), not
    an error.
- **R-i, NEW.** The CL curvature is independent of the representative of d rho (random kernel elements added): max relative
  difference 1.2e-13. So the junk quotient is done correctly.
- **R-ii, NEW.** Pure-gauge points u D u^* (finite u in U(A_F)) lie in the field space and give V = O(1e-14): gauge invariance holds.
- **R-iii, new seed 424242, 32 starts.** All 32 end at V < 1e-12. All 32 are OFF the input orbit (D^2 spectrum differs), all 32
  are charge-breaking, all have stabiliser dimension 5, and the Majorana-R s2/s1 ranges over 0.049-0.857.
- **SUM RULES, NEW.** Over all 32 zeros, the Majorana-R sum of s^2 (Delta 5e-8), the Dirac sum of s^2 (5e-8) and Tr D^2 (8e-8) are
  conserved to minimiser precision. Tr D^4 varies over -0.88 ... -0.009, always BELOW the input's 2.088.
- **R-iv, NEW.** A purity-penalised search reaches V = 1.3e-12 at Majorana-R singular values (0.7072, 0.7070): the maximally
  spread block, with |[Q,D]|/|D| = 0.63.
  - The printed purity 0.25 counts each singular value twice (both J-copies); the singular values themselves are
    unambiguous.
- **Verdict:** CONFIRMED and STRENGTHENED.
  - On the PS first-order field space, the CL potential's zero set contains every configuration with the input's block traces,
    up to and including the maximally spread Majorana block. Tr D^4 is maximal at the SM-preserving input.
  - So adding any positive single trace (the a4 spectral term, or fermion Coleman-Weinberg) to CL selects the most spread zero,
    and a Li-sign term would be needed to select the input. CLE is the double-trace face of the same wall. [C + I]

### R1-12 (NEW) the all-orders lock theorem for Tr F(D^2) -- `r3_so64_flat.py`, `r6_formfactor.py`, `r7_lock_theorem.py`
Setting: flat space, constant finite fields, fixed Tr D_F^2 (fixed norm). The finite eigenvalues are m_i = lambda_i^2/Lambda^2.
- **Potential.** Tr F(D^2/Lambda^2) is proportional to sum_i G(m_i), with G(m) = int (v-m)_+ F(v) dv and G'' = F. This is exact;
  sympy gives G'' - F = 0 for three cutoffs.
- **Kernel identity.** For rank one (M, 0, ...) against any spectrum m' with the same sum M:
  - Delta V = int_0^M F(u) K(u) du, with K(u) = (M - u) - sum (m'_i - u)_+ >= 0.
  - R(u) = 2K(u)/u is continuous, non-increasing and has R(M) = 0.
  - Check: R' = -(M - sum_{m'_i > u} m'_i)/u^2 <= 0 between the break points, and there are no jumps at them.
- **Gauge form factor.** From the Barvinsky-Vilkovisky non-local heat kernel for a Dirac operator:
  - h(x) = f(x) - 4 f_Omega(x), with f = int_0^1 e^{-xi(1-xi)x} dxi and f_Omega = (1-f)/(2x);
  - pi(0) = 2/3, reproducing P1's +2/3.
  - Superposing heat kernels gives pi(q) = int_0^{q/4} F(v) (8v/q^2)(1 - 4v/q)^{-1/2} dv, with q = p^2/Lambda^2.
  - So pi(q) is a POSITIVE-kernel average of F on [0, q/4]. This checks against direct BV to 1e-10 for e^{-u} and for a
    sign-changing F.
  - INDEPENDENT CHECK: h(x) equals the textbook spinor-QED Feynman-parameter kernel 4 int_0^1 xi(1-xi) e^{-xi(1-xi)x} dxi to
    12 digits at x = 1e-3 ... 100. So the formula does not depend on my memory of the BV coefficients, and
    pi(q) = 4 int_0^1 xi(1-xi) F(xi(1-xi) q) dxi. (The BV and Codello-Zanusso references themselves are UNVERIFIED this
    session.)
- **Theorem.** K is an Abel-type positive mixture of the gauge kernels: K(u) = int_u^M mu(s) k_{4s}(u) ds.
  - Here mu(s) = s^{3/2} g(s) and g(s) = -(1/pi) int_s^M R'(u)(u-s)^{-1/2} du >= 0.
  - Hence Delta V = int_0^M mu(s) pi(4s) ds.
  - **If the gauge kinetic form factor is non-negative for all Euclidean momenta p^2 <= 4 M Lambda^2, the rank-one
    (SM-preserving) Majorana spectrum is never below ANY spread spectrum of equal norm, for EVERY cutoff F.**
  - Numerical confirmation (NNLS on 200- and 400-cell grids): the k = 2, 3, 4 tents are represented with mu >= 0 exactly
    (residual 0, total masses 0.375, 0.5, 0.5625 = int K/(2/3)). The control, a box function not in the cone, leaves
    residual 0.39.
  - All 15 sign-changing cutoffs I tried that achieve Delta V < 0 at M = (m_R/Lambda)^2 = 3e-4 have pi < 0 somewhere in
    q in (0, 4M]. This includes three "narrow dip" cutoffs that keep f2 > 0 and f4 > 0. [`r6_formfactor_output.txt`]
- **Reading [I, high].** A spectral action can prefer the SM-preserving vacuum at m_R only if its gauge kinetic form factor
  turns negative at Euclidean momenta below about 2 m_R. That is a gauge ghost/tachyon at the Majorana scale.
  - This is the brief's "a passing check that verifies a tachyon is a physical failure" in theorem form.
  - It upgrades BRIEF2 item 1 (Schur-convexity at a4 for convex F) to all orders in the flat constant-field functional,
    with the hypothesis "F convex" replaced by the weaker and physical "gauge form factor positive up to 2 m_R".
  - Scope limits:
    - flat background, constant finite fields;
    - quadratic order in F_mu nu for the form factor, in the symmetric background;
    - one Dirac-type sector (sector weights multiply both sides equally, P1's lock).
  - Non-constant fields and curvature (the a6 fibre coupling, Stage H) are not covered, but Stage H found them shape-blind.

## 3. R2 -- refutation attempts on the surviving candidates

Candidates that survived stage 2:
- P2 Q9, "promising as an input principle";
- P2 Q3, "open, only after I1";
- P1 SUSY-PS, "open only as a different theory";
- P3 K(E10), "open but out of programme";
- P3's reading decision (separated reading).

I also attacked the three verdict-changing negative statements, because a wrong "dead" is as costly as a wrong "promising":
- P1 headline 5;
- P1's CLE verdict;
- P2's invariant-hyperplane claim.

### R2-Q9. Li-regime finite functional V_F = -c1 Tr D_F^4 + c2 (Tr D_F^2)^2, c2 > c1 > 0 (P2 section 3)
Attacks, in order of damage:
1. **Hidden colour-breaking direction (NEW, computed, damaging).** [C, `r2_lock_q9.py` (C)]
   - Setting: the full (1+15,2,2) Dirac block (the general seed / linear arena), with the universal PS mass that Q9's own
     double trace supplies.
   - The Q9 quadratic form at the nu_R vacuum has its lowest eigenvalue on exactly 16 real directions, with RIGHT index =
     (lepton, R-up). Their weight is spread uniformly over the four LEFT colour values: 0.125 per (I, alpha).
   - This multiplet is the colour-singlet doublet plus a (3,2) scalar leptoquark doublet (q_L nu_R coupling).
   - The Q9 quartic restricted to it is U(4)-blind on the left index. The singlet and leptoquark rays give identical V(t) at
     every t tested (quadratic coefficient 16 = 16; pure quartic 20 = 20; V(t) = 5.25, 36, 384 on both).
   - So "tune the up doublet light" makes a colour-triplet equally light, and the tree potential cannot orient the EW vev
     towards the singlet.
   - Repair (2x2 mixing computed, (D)): give the (15,2,2) a larger PS mass than the (1,2,2). With m15^2 = 10 c1 w^2 (my
     units, where the leptoquark portal is 8), the tuned m1^2 is 5, the singlet block is (0, 7) and the leptoquark sits at +2.
     At m15^2 = m1^2 the leptoquark is exactly massless. The condition is therefore exactly one extra sign,
     m^2(15,2,2) > m^2(1,2,2).
   - On the colour-universal (1,2,2)-only arena (CCvS Phi), the hazard is absent.
   - Net effect: P2's "one sign for three choices" holds only on the minimal arena (cone + (1,2,2)).
     - On the linear Majorana arena, add sec9's sextet-orientation sign; P2 says so.
     - On the general seed, add the 15-vs-1 mass sign as well.
     - So Q9 costs 1, 2 or 3 signs depending on the arena, against sec9's (kappa, eta, rho-sign, lambda_d).
2. **No predictions (decisive against "supplier").** [I, high]
   - c1 and c2 are free. The Higgs quartic at Lambda is (c2 (Tr_H D^2)^2 - c1 Tr_H D^4) over the kinetic normalisation: free.
   - The Majorana-sector quantities (alpha, eta, the Sigma masses) are unobservable at the m_R scale.
   - BRIEF2's success criterion for M1 ("at least one prediction: kappa/lambda_H, m_H, m_t") is not met.
   - Even if c1 is pinned to the spectral magnitude (sign flipped), c2 absorbs m_H.
3. **Origin of the positive double trace.** [I, high]
   - Integrating out any healthy heavy field X at tree level, with coupling a X O and mass term M^2 X^2/2, gives
     V_eff = -a^2 O^2/(2 M^2). This is NEGATIVE.
   - So the most natural UV completion of (Tr D_F^2)^2 has the wrong sign for Li: a heavy singlet or dilaton coupling to
     Tr D_F^2, e.g. the CCvS sigma, whose tree exchange is known in the corpus to lower the Higgs quartic.
   - A positive double trace is an elementary coupling or needs a wrong-sign (auxiliary/ghost) exchange.
   - This removes the one "principled" origin one might have hoped for.
4. **Running survival: RUN, and damaging for spectral-size couplings.** [C, `r8_q9_boundary_rates.py`, `r9_q9_flow.py`,
   `r9b_q9_flow_c1.py`; P2's guarded copy of the corpus Stage D engine, 80-field arena]
   - Consistency checks: the spectral tensor reproduces cone g^2(8,-32,32) and portal (0.56, 0, 0); the double-trace tensor
     normalisation is 1.0000.
   - Q9 boundary: V = kappa_s(-c1 Tr D^4 + c2 (Tr D^2)^2).
   - Boundary rates at Lambda (16pi^2 d/dt, c1 = 1, i.e. a flipped single trace of spectral size):
     - c2/c1 = 1.25: tree cone (0.56, 8.96, -8.96); alpha-dot +908 (scalar loop +919); eta-dot -350, so Li strengthens
       towards the IR; d(down-up)/dt = -10.7, so the portal split grows towards the IR.
     - c2/c1 = 2: alpha-dot +2520.
     - The double trace is N-enhanced (O(80)-type scalar loop) and runs down fast.
   - RG-improved RK4 flow (DT = 0.25). The rank-one (SM) ray of the running tree quartic loses stability almost at once:

     | c2/c1 | alpha(0) | alpha(-0.25) | alpha(-0.5) |
     |---|---|---|---|
     | 1.25 | 0.56 | -0.45 | -1.12 |
     | 2.0 | 2.24 | +0.09 | -0.76 |

     - On the cone the argmin of the running quartic stays at delta = 0 (rank one), eta grows (8.96 -> 10.5 / 11.1), and the
       portal split down-up stays positive and grows (0.56 -> 0.61 / 0.62).
     - Runs stopped at t = -0.5 once the crossing was established.
   - **Window test, c1 = 0.15** (|a| = 0.336, c2/c1 = 2; `r9b_q9_flow_c2r_2.00_c1_0.15_output.txt`, summary `r9b_summary.txt`):
     - alpha runs 0.336 -> 0.207 (t = -0.5) -> 0.117 (-1) -> 0.046 (-1.5) -> 0.014 (-1.75) -> -0.016 (-2) -> -0.132 (-3).
     - It crosses zero at t* = -1.9. The argmin stays at rank one, eta grows 1.34 -> 1.84, and the split stays at 0.082-0.084
       (the portal sign is RG-stable).
     - My large-b estimate |t*| ~ 1/(0.73|a|) is too optimistic because |a| itself grows towards the IR. Empirically
       |t*| |a| ~ 0.65 from the two runs (0.3 x 2.24, 1.9 x 0.336).
     - So the rank-one ray stays stable down to m_R (|t*| >= 4.05) only for |a| <~ 0.16, i.e. c1 <~ 0.07 of the spectral
       single trace.
     - P2's erosion lower bound (|a| >~ 0.1) was derived at the spectral Li boundary. It does not apply here, because under Q9
       eta GROWS towards the IR.
   - Reading [I, med-high]:
     - A Li-regime (negative single-trace) matrix quartic of spectral size is in the fluctuation-induced (Coleman-Weinberg)
       first-order regime. Its large-N double trace runs to zero within a fraction of an e-fold, and the rank-one ray becomes
       unbounded.
     - The Majorana condensate is then generated radiatively at mu* ~ 0.7-0.8 Lambda, i.e. at the cutoff. That is the E1
       situation again, and it is incompatible with m_R/Lambda ~ 1/57 and with trusting the truncation.
     - The direction is right (rank one = SM on the cone), but the scale is wrong.
     - The crossing time scales as |t*| ~ 0.65/|a| (fit below), and it depends only weakly on c2 because the large-N double
       trace is driven towards an IR attractor.
   - **Net Q9 RG verdict [C+I].**
     - The Li sign and the portal sign are RG-stable.
     - Boundedness is not. The SM (rank-one) ray is always the FIRST to destabilise, so Q9 plus running is a radiative
       (Coleman-Weinberg / Gildener-Weinberg-type) PS -> SM breaking in the right direction on the cone. This is a genuine
       positive that P2 did not have.
     - But the scale comes out as mu* ~ Lambda exp(-0.65/|a|). m_R/Lambda = 1/57 needs |a| ~ 0.16, i.e. a flipped single trace
       about 14 times weaker than the spectral one.
     - Since the spectral a2 term still supplies a Lambda^2 mass, the mass tuning is not removed. The relation relocates the
       hierarchy (m_R/Lambda <-> |a|) rather than predicting it.
     - Caveats: linear arena, one loop, the tree-quartic crossing used as the CW indicator (no full CW minimisation). The
       orientation inside the rank-one U(8) orbit on the linear arena is still undecided (R2-Q3).
5. **Phenomenology of the rank-one bidoublet.** [I, med]
   - Q9 gives k_d = 0 at tree level (tan beta = infinity, m_b = m_tau = 0), so explicit PQ' breaking is needed for m_b.
   - This is not a defect: with a pure-10 Yukawa (y_t = y_b at Lambda) the data want tan beta ~ m_t/m_b ~ 50.
   - A small PQ-breaking m_12^2 against a heavy (~ m_R) down doublet gives large tan beta naturally.
   - So Q9 is compatible with the b-tau-t unification pattern. It predicts nothing about it.
6. **Ghost / f0 lock.** [E, confirmed R1-4]
   - Q9 is a declared potential. Its kinetic terms stay spectral (positive), so there is no ghost.
   - It cannot come from any sector-weighted trace (P1's lock, confirmed). It cannot come from ANY Tr F(D^2) whose gauge form
     factor stays positive up to p ~ 2 m_R (theorem R1-12).

- **Verdict:** OPEN as a compression of the sec9 EFT on the minimal arena.
  - Its one-loop flow breaks PS radiatively along the SM direction on the cone, which is a plus.
  - That happens at mu* ~ Lambda e^{-0.65/|a|}, so the single-trace flip must be about 14 times weaker than spectral to reach
    m_R/Lambda ~ 1/57.
  - DEAD as a supplier: no principle, no prediction, and a tree-level leptoquark degeneracy on the general arena.
  - Confidence high (supplier verdict), med (RG details).

### R2-Q3. Log-regime vector box orienting the rank-one U(8) orbit (P2)
- On the cone the question does not arise: a rank-one X gives product w automatically (R1-3, cone point X = e30: energy 6.5,
  sextet fraction 0).
- On the linear arena it is a 1-2% loop effect.
  - A hard-cutoff Lambda^2 Casimir term of about 70 m_R^2 with the wrong sign swamps it (confirmed R1-3).
  - Only a mass-independent reading of the spectral boundary condition leaves it in play, and there the legs oppose the
    vector box.
- **Verdict:** DEAD on the linear arena under any cutoff reading; IRRELEVANT on the cone. Confidence med-high.

### R2-SUSY-PS (P1 item 2)
- My D-term shape (2.5,-8,0) confirms that the D-term prefers spread (R1-2).
- Kuchimanchi-Mohapatra PRD 48 (1993) 4352 (P1 saw the text) is exactly this charge-breaking wall. It is repaired only by
  R-parity breaking or extra multiplets (Aulakh-Benakli-Senjanovic PRL 79 (1997) 2188, per P1).
- **Verdict:** DEAD inside the programme; a different theory with more inputs. Confidence high.

### R2-K(E10) (P3 C6)
- I did not re-fetch the abstracts. The logic is sound on P3's reading: 48 = 56 - 8 is SU(8) arithmetic once SU(3)xU(1) is
  embedded, and the embedding is a choice.
- Adopting it replaces the fibre, reading A and PS.
- One adversarial point P3 did not state: the programme's so(6,4) has no image on the level-0 fields of any of these cosets
  except the 6-dim Lorentz image (P3's own computation). So there is no sense in which K(E10) "extends" v94.
- **Verdict:** OPEN but out of programme; low. Not a supplier of M3 for v94. Confidence med (abstracts only).

### R2-separated reading (P3 conclusion)
- I tried to rescue the identified reading. The centraliser of the Lorentz image in so(6,4) is 0 (confirmed R1-9).
  - This follows from absolute irreducibility: 10 = 9 + 1 under SO(1,3), and an equivariant G-antisymmetric map is a scalar on
    each block, hence 0.
  - So no internal generator commutes with Lorentz on V. That is Coleman-Mandula at the fibre level; P3's C4 stands.
- One more cost of the separated reading, stated explicitly by P1 and not by P3: it does not by itself settle reading A's finite
  Krein/Wick sub-question.
  - Keep eta_F = chi_-: finite Wick rotation, Majorana line frozen (a ghost if dynamical).
  - Or adopt eta_F = gamma_F: Besnard-Brouder, a healthy Majorana line, but CL-degenerate on PS (R1-6).
  - This second decision is independent of the first.
- **Verdict:** the separated reading is the only consistent one (high). The decision also costs the physical content of "colour
  = gravitational half", "framed observer supplies J" and "lambda = -1/2 selects PS".

### R2 on negative verdicts (could a "dead" be wrong?)
- **P1 headline 5 / 2.5 ("for ANY single trace on the cone, eta > 0 <=> alpha < 0"; "Li needs a positive double trace"): FALSE
  as stated.** [C, `r5_single_trace_shapes.py`]
  - Take a PS-covariant linear mass map M(H) = H + c P6(H), i.e. a fermion whose Yukawa to the (6,1,1) part of the composite
    differs from its (10,1,3) Yukawa: c = y_6/y_10 - 1. Its single trace tr(M M^dag)^2 on the cone is:

    | c | 1 | 0 | -0.5 | -1 | -1.5 | -2 | -3 |
    |---|---|---|---|---|---|---|---|
    | (alpha, eta, kappa) | (1,-3,11.25) | (1,-4,4) | (1,-3.75,2.39) | (1,-3,1.25) | (1,-1.75,0.39) | (1,0,0) | (1,5,3.25) |

  - At c = -3 the single trace itself is positive, bounded and Li-shaped: the rank-one global minimum holds at fixed norm.
  - Combined with the 16's own trace at weight 1, a sector with weight t gives (1+t, -4+5t, 4+3.25t). That is Li-shaped for
    every t > 0.8: one-sided, no upper window, no bosons.
  - Interpretation [I]:
    - c = -2 is the reflection 1 - 2P6. It maps the crossed composite H(X) to the uncrossed rank-one w w^T with w = vec X,
      which is why it gives exactly the double trace.
    - The programme's fluctuation structure fixes c = 0 (all families couple to the same crossed block).
    - So c < -2 needs a fermion coupling to the two PS components of the composite with independent Yukawas: a Wilson-
      coefficient sign.
    - In EFT language, with the cone field X a (4,1,2) scalar, this is the familiar lambda_2 < 0 of a (4,1,2) Higgs.
      Note tr(X^dag X)^2 = z^2 - 2d; the spectral single trace on the cone equals [tr(X^dag X)^2]^2.
  - Consequence:
    - P1's DEAD verdicts on its own constructions stand.
    - Its general impossibility claim is OVERSTATED. The cheapest model-building supplier of M1(a) on the cone is ONE extra
      fermion sector with y_6/y_10 < -1, cheaper than P1's two-sector bosonic construction.
    - It is still model building: DEAD as a principle, open as a model (low).
- **P2 "eta cannot cross zero through U(8)-invariant dynamics at any order": OVERSTATED.** [I]
  - The invariant-hyperplane argument covers the pure-scalar flow (O(72) symmetry at a = 0).
  - The Majorana Yukawa is U(8)-invariant but not O(72)-invariant. It generates the single trace at one loop (anti-Li, P2's own
    number), and its higher-loop signs are not controlled by the argument.
  - The practical verdict (no crossing) rests on the one-loop numbers, not on an all-orders theorem.
- **P2 Q7 ((15,2,2) light up doublet): the consequence is worse than stated.** [C]
  - With the universal PS mass, the spectral form at the nu_R vacuum on the full Dirac block has 112 exact zeros: up 48 + down
    64. Only the 16 right-lepton directions are lifted.
  - The quark-universal up direction is therefore degenerate with colour-octet and leptoquark doublets, not only with a down
    partner.
  - A (15,2,2) versus (1,2,2) PS mass split is required before anything else. Q7 stays DEAD.
- **P1 CLE (dead):** CONFIRMED with a new seed and stronger checks (R1-6).
  - The degeneracy is structural. The zeros conserve every block trace and only lower Tr D^4, i.e. they spread the spectrum.
  - So any positive single-trace correction (spectral a4, fermion Coleman-Weinberg) added to CL picks the MOST spread zero.
  - The CL functional thus inherits the same wall rather than escaping it [I, med-high].
- **P2 Q2 (cutoff alignment, dead): regulator-conditional.** P2 says so. The sign is fixed only under a hard cutoff; in a
  mass-independent scheme there is no Lambda^2 term. Downgrade "dead" to "dead under cutoff readings, marginal otherwise".
  This changes no ranking.

## 4. R3 -- ranking per ingredient

| ingredient | best supplier found | status | cost | single next calculation that would move it |
|---|---|---|---|---|
| M1a Majorana shape | none: IRREDUCIBLE INPUT. Best compression: one sign. On the cone it is lambda_2(X) < 0 for the (4,1,2) composite field, equivalently a negative purity coefficient (sec9 kappa(t^2 - q), or Q9's -c1 Tr D_F^4 + c2 (Tr D_F^2)^2). On the linear arena, add the sextet-orientation sign (sec9 eta\|\|S\|\|^2), because gauge alignment prefers the entangled, colour-breaking points (R1-3). Model-building alternative: one fermion sector with y_6/y_10 < -1 (R2, new) | open as input; no principle | 1 sign (cone) or 2 (linear) | The in-class loophole is now CLOSED (R1-12 theorem: rank-one preference at scale M forces pi < 0 at p^2 <= 4M Lambda^2). The next calculation is to extend the theorem beyond flat constant fields: the same kernel comparison with the a6/curvature terms and with a non-constant (Hosotani/Wilson-line) background. That is the only place a spectral principle could still hide, about 1-2 days. Otherwise, declare the sign. |
| M1b doublet splitting | none: IRREDUCIBLE INPUT. Best compression: the same flipped finite single trace (Q9) flips the Majorana-bidoublet portal. On the (1,2,2) arena this gives a light up doublet with an O(1) top Yukawa, a non-tachyonic heavy down doublet and no axion, at the cost of m_b = 0 at tree level | open as input | the M1a sign (if one functional), plus explicit PQ' breaking for m_b; on the (1+15,2,2) arena, also m^2(15,2,2) > m^2(1,2,2) (leptoquark hazard, R2-Q9.1) | Q9 flow now RUN (portal sign RG-stable; rank-one ray destabilises at |t*| ~ 0.65/|a|). Next: the full one-loop Coleman-Weinberg minimisation of Q9 at |a| ~ 0.16 on the CONSTRAINED cone (the corpus Stage E/F engine, pullback metric). Include the (15,2,2) sector, to test (i) that the radiative vacuum is rank one and SM-oriented, (ii) that the leptoquark degeneracy is lifted by loops in the right direction, and (iii) what mu*/Lambda comes out. About a day. |
| M2 scales (f0, m_R/Lambda, v) | none: IRREDUCIBLE INPUT, shared with every spectral model. g^2 = pi^2/(2 f0) trades f0 for g(Lambda); the CCvS entropy cutoff (f0 = ln 2) fails (g^2 = 7.1, BRIEF2 item 7). A sign-changing F would tie m_R to a structure scale of F (headline 3), but that is a relabelling, not a prediction | closed | 1 datum + 2 tunings | none worth funding inside the programme |
| M3 family number | none: IRREDUCIBLE INPUT. There is no family symmetry in the fibre spinor module (commutant 4-dim abelian), Clifford enlargements give powers of 2, and Out(D5) = Z2 (P3). K(E10) chooses 3 via an embedding and replaces the fibre | closed in-programme | N_gen = 3 | (framing only) one reading day on arXiv:2503.13155: does the SU(3)xU(1) ⊂ SU(8) embedding pass through Pati-Salam? |
| M4 flavour | none: IRREDUCIBLE INPUT. The only candidate constraint seen is the Dabrowski-Sitarz Hodge-duality condition (arXiv:1806.07282; abstract only: it requires mass mixing and mass differences) | open, untested | Yukawa matrices | read the Dabrowski-Sitarz body and test the Hodge condition on the reading-A PS D_F (finite linear algebra, hours) |
| M5 soldering | NOT NEEDED: the identified reading is excluded (P3 C4, confirmed centraliser 0; charged graviton; BDGH hep-th/0007220 per P3; GW170817 per A4) | dead | -- | none |
| reading decision | SUPPLIED: separated reading (P3). A second decision remains that P3 does not state: reading A's finite Wick/Krein form (eta_F = chi_-: Majorana frozen or a ghost) versus the Besnard-Brouder form (eta_F = gamma_F: a healthy Majorana line, but CL-degenerate on PS, and it drops the observer-fixed finite Wick rotation) (P1 3.3, R1-6) | decided (1st), open (2nd) | the physical content of "colour = gravitational half", "framed observer supplies J", "lambda = -1/2 selects PS" | writing task: restate the kinematic core as the type-matching selection rule (any lambda < -1/4), and choose eta_F explicitly |

## 5. R4 -- bottom line (at most ten sentences)

1. The programme was missing a principle for three or four signs. Its own no-go work already contained the reason, three times
   over: fermion-induced positive trace functionals are Schur-convex. I proved (R1-12) that in the flat constant-field
   Tr F(D^2) this holds for EVERY cutoff F whose gauge kinetic form factor stays positive up to p ~ 2 m_R. Any spectral
   preference for the SM-preserving vacuum costs a gauge ghost at the Majorana scale.
2. So one coefficient, f0 > 0, simultaneously gives healthy gauge kinetic terms, the spread (charge-breaking) Majorana shape and
   the heavy up-type doublet.
3. Stage 2 confirms, with independently re-derived numbers, that no NCG-side modification escapes this lock. The modifications
   tried were:
   - graded, Krein-weighted, family-graded and super traces;
   - CLE, which is exactly degenerate and only sees block traces;
   - twisted and grand-symmetry variants;
   - running, thermal history and gap equations.
4. Every surviving "supplier" is a declared EFT term. The candidates are:
   - sec9's kappa(t^2 - q) and rho-term;
   - Q9's -c1 Tr D_F^4 + c2 (Tr D_F^2)^2;
   - a fermion with y_6/y_10 < -1.
   Q9 is the most economical, and its one-loop flow even breaks PS radiatively in the SM direction. But:
   - it predicts nothing;
   - the breaking scale is Lambda e^{-0.65/|a|}, so the sign flip must be about 14 times weaker than spectral to reach m_R;
   - on the general (1+15,2,2) arena it leaves a tree-level-degenerate colour-triplet leptoquark unless one more mass sign is
     imposed.
5. Structurally, the identified reading (PS acting on the metric's own fibre) is excluded by linear algebra: the centraliser of
   Lorentz in so(6,4) is 0. So M5 is not needed and the separated reading must be adopted.
6. After that choice the kinematic core is a type-matching selection rule that needs only lambda < -1/4, and lambda = -1/2 is a
   statement about the gravitational contour.
7. Nothing in or near the fibre supplies a family number or flavour, and K(E10) would replace the fibre rather than extend it.
8. What must be accepted as input, as in CCvS:
   - the Majorana-shape sign (one sign on the cone, two on the linear arena);
   - the doublet-splitting sign plus explicit PQ breaking (or m_b from elsewhere);
   - on the general arena, the (15,2,2)-over-(1,2,2) mass sign;
   - two hierarchy tunings;
   - N_gen = 3;
   - the Yukawa matrices;
   - reading A's finite Krein-form choice.
9. Inside the Tr F(D^2) class nothing remains open for constant fields. The only unexplored place a principle could hide is
   non-constant or curved backgrounds (Wilson-line/Hosotani-type vacua), where the theorem has not been extended. Everything
   else is bookkeeping of inputs.

## 6. Not done / caveats
- **Q9 through the RG.** Done on the LINEAR 80-field arena only: two c1 = 1 runs to t = -0.5 (stopped after the crossing)
  and one c1 = 0.15 run to t = -4. Three caveats:
  - The constrained-cone engine (Stage F) was not used.
  - No full Coleman-Weinberg minimisation was done.
  - The |t*| ~ 0.65/|a| scaling is a two-point fit.
- **P2's RG-improved trajectories** (T3 split 0.56 -> 0.38; mass run; two-loop ratio) were audited, not independently
  re-derived. The T3 no-crossing margin is only about a factor of 2.
- **Theorem R1-12 scope.** It is proved for flat space, constant finite fields, the Dirac-type gauge form factor at quadratic
  order in the symmetric background, and rank one against equal-norm spreads. It is not extended to curvature or a6 terms, to
  non-constant backgrounds, or to the Lorentzian/Krein setting (S3-LOR is still open).
- **References not fetched this session:** Barvinsky-Vilkovisky / Codello-Zanusso (form-factor coefficients; replaced by the
  QED-kernel identity check); the K(E10) abstracts (relied on P3); Besnard-Brouder conventions (relied on P1); Peskin 1980 and
  Kuchimanchi-Mohapatra (relied on P2/P1). No new literature claims are made here beyond those labelled.
- **The sextet-reflected Yukawa construction (R2)** was not given an anomaly-free field content beyond the remark that a fourth
  16 with independent (y_6, y_10) would be anomaly-free. It was not run through loops, and it is model building by
  construction.
- **CLE:** one family and the first-order field space only, as in P1 and the corpus; three families not run.
- **Script bug (P1, noted by P1 itself).** The "physical flat 2" line in `cle_bb3_output.txt` is a QR artefact. My re-run does
  not use it.

