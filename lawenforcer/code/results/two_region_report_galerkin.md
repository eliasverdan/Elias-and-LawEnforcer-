# Two-region boundary calculation: report of agent `galerkin` (23 September 2026)

Protocol: `RESULTS_2026-09-23_two_region_boundary.md` (frozen; not edited). Role: the full non-commuting numerical
engine and the main T1/T2 results. Labels: [C] computed, [P] proved, [I] inference, [S] speculation.

STATUS: DRAFT; sections 3.3-3.4 and 5 await the minimisation and magnitude parts of the physics log.

## 0. Result in brief

- **Decision (literal application of the protocol): FAIL.** T2 fails for every physical outside unit P, and it fails by
  exact symmetry, not by a numerical margin. So no P can give KEEP, whatever T3 turns out to be. (T3 is not this
  agent's task and was not run.)
- **Engine validation.** C1, C2, C3 pass; C4 passes internally (two independent engines of this agent, agreeing to
  <= 8e-7 relative on five non-commuting configurations). The cross-agent C4 is for the orchestrator.
- **Two mechanisms, one per class of outside** [P + C]:
  1. *Outside with a Majorana component* (P_a, P_a(U), P_c) — **vacuum transfer.** The interface has a term linear in
     the inside mass. As M -> infinity:
     I = -sqrt(t/pi) Tr(sgn(P) D_in) + O(D_in^2) = -2 sqrt(t/pi) c_P Re Tr(H_out^dag H_in) + O(H^2),
     with c = 1 (P_a, P_a(U)) and c = 1/sqrt5 (P_c). The smooth step gives the same coefficient (it is proportional to
     int f). At fixed norm this drives H_in to H_out/|H_out|, which is full rank:
     - the minimiser follows U (T2 FAIL);
     - the minima on both the cone and the linear arena are spread (T1 FAIL).
  2. *Pure Dirac (bidoublet) outside* (P_b) — **Schur-concave but entanglement-blind.** P_b commutes with the whole
     U(8)_diag, the (colour, slot) rotations acting identically on L and R.
     - So W depends only on the Takagi values sigma_j of H_in. In O2 it is exactly
       W(H) - W(0) = sum_j phi(t sigma_j^2), phi(m) = e^(-m/2) I_0(m/2) - e^(-m), for every M.
     - phi is subadditive, so the cone minimum is delta = 0 (T1 cone part passes).
     - Every rank-one H, Segre or entangled, gives the same W (to 1e-11). "Product beats entangled at equal spectrum"
       is false (T2 FAIL), and the linear-arena minimum is the whole rank-one orbit rather than a Segre square.
- **Prior confirmed.** The orchestrator's prior (FAIL by T2 through vacuum transfer, and T1 for P_a) is confirmed and
  sharpened:
  - the transfer is a linear boundary (Josephson-type) term;
  - the one physical unit without that term (P_b) cannot distinguish the SM product line from an entangled rank-one
    line.

## Files (all new; nothing existing was edited)

| file | content |
|---|---|
| `scripts/two_region_galerkin_engine.py` | engine G (multi-element p-Galerkin), engine J (Jost determinant + Talbot), exact scalar step, finite space (copied from `b_common`, equality checked), cutoffs |
| `scripts/two_region_galerkin_controls.py` | C1, C2, C3, internal C4, symmetry demonstrations S1-S4 |
| `scripts/two_region_galerkin_physics.py` | grid scans, cone and arena minimisations, Josephson curves, magnitudes |
| `scripts/two_region_galerkin_linear.py` | the linear (alignment) term |
| `scripts/two_region_galerkin_exact.py` | closed forms (P_b single-value function; P_a commuting limit) |
| `scripts/two_region_galerkin_spotcheck.py` | Galerkin re-evaluation of the load-bearing T1/T2 comparisons |
| `results/two_region_galerkin_controls_run1_output.txt` | controls run 1 (its C3 flag is FAIL only through an over-tight tolerance on the Jost zero; kept) |
| `results/two_region_galerkin_controls_run2_output.txt` | controls run 2 (tolerance set to the Talbot round-off floor; final engine) |
| `results/two_region_galerkin_physics_run1_output.txt` | physics |
| `results/two_region_galerkin_linear_run1_output.txt`, `results/two_region_galerkin_exact_run1_output.txt`, `results/two_region_galerkin_spotcheck_run1_output.txt` | as named |

All scripts: interpreter `<home>\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe`,
run with `-B` (no `__pycache__` is written into the repository).

## 1. Set-up and derivations

### 1.1 Reduction, multiplicity, cutoffs [P]

- 4D operator on R^3 x R_x with constant tangential fields: D = gamma^a d_a + gamma^x d_x + gamma_5 (x) D_F(x), so
  D^2 = -d_a d_a + [-d_x^2 + D_F^2 + gamma^x gamma_5 D_F'].
- The bracket involves only the Clifford pair (gamma^x, gamma_5), which acts on C^4 as the 2-dimensional irreducible
  representation (sigma_x, sigma_y) with **multiplicity 2**. The 1D operator is the protocol's
  D_1 = -i sigma_x d_x (x) 1_32 + sigma_y (x) D_F(x).
- Per unit area:
  W = Tr f(D^2/Lambda^2)|_interface = 2 Lambda^3 (4 pi)^(-3/2) I_F,   I_F = Tr_1D,interface F3(D_1^2/Lambda^2),
  where F3(m) = Gamma(3/2)^(-1) int_0^inf u^(1/2) f(u + m) du (the tangential momentum integral) and Lambda = t^(-1/2).
- Heat kernel: F3 = e^(-m), so W = 2 (4 pi t)^(-3/2) I(t).
- Bulk per unit volume: 4 Lambda^4 (4 pi)^(-2) sum_j G(lambda_j^2/Lambda^2), G(m) = int_0^inf u f(u+m) du (as stage-3 b3).
- **Smooth step (stated):** f(x) = Q(4, 4x) = e^(-4x) (1 + 4x + 8x^2 + 32x^3/3), the regularised upper incomplete
  gamma function.
  - It is flat to O(x^4) at 0 and has f(1) = 0.433.
  - Q(n+1, (n+1)x) tends to the sharp step at x = 1 as n -> infinity.
  - Heat-kernel (Laplace) representation, exact and finite:
    f(tD^2) = sum_{k=0}^{3} (4^k/k!) (tD^2)^k e^(-4tD^2) = sum_k (4^k/k!) t^k (-d/dtau)^k e^(-tau D^2) at tau = 4t.
  - F3 and G are e^(-4m) times cubic polynomials, given in closed form in the engine.
- Normalisation throughout: Tr H_in H_in^dag = 1, i.e. Tr D_in^2 = 2, so the rank-one Majorana mass is 1.
- W is minimised; I is reported, since W = (positive constant) x I at fixed t.

### 1.2 sigma_z split and sector equality [P]

- For piecewise-constant D_F and psi continuous at the jumps, the cross term of |D_1 psi|^2 is
  -d/dx(psi^dag sigma_z D_F psi) on each piece. Hence
  ||D_1 psi||^2 = sum_{s = +-1} [ int (|psi_s'|^2 + psi_s^dag D_F^2 psi_s) + s psi_s(0)^dag (D_out - D_in) psi_s(0) + end terms ].
- So D_1^2 = H_+ (+) H_-, with H_s = -d^2 + D_F(x)^2 + s (D_out - D_in) delta(x).
- For gamma_F-odd D_in and D_out (every legitimate finite Dirac operator), gamma_F H_+ gamma_F = H_-, so I = 2 I_+.
  Checked: |R_+ - R_-| = 2e-16 on the contour. The Gamma-even control breaks this, and both sectors are computed there.

### 1.3 Engine J: Jost-determinant formula [derived; validated by C2-C4]

- Relative to (1/2) uniform-in + (1/2) uniform-out on R:
  Delta Tr (H_s + s)^(-1) = d/ds log det(K1 + K2 + s_z dD) - (1/2) d/ds log det K1 - (1/2) d/ds log det K2,
  with K_i = (D_i^2 + s)^(1/2) and dD = D_out - D_in.
- Then I_F = (1/2 pi i) int_Br F3(-t s) Delta Tr(H + s)^(-1) ds, evaluated on the Weideman-Trefethen optimised
  cotangent contour (N = 48 nodes, and 36 or 40 as the second resolution).
- Scalar check: it reproduces the closed-form delta-potential trace (1/2) e^(-tm^2)(e^(g^2 t/4) erfc(g sqrt t/2) - 1)
  to 1e-16.

### 1.4 Engine G: Galerkin [the protocol's engine]

- p-version, multi-element C0 integrated-Legendre (Lobatto) basis on [-L, L], extending the referee engine
  `r1_galerkin_boundary.py`. It uses the quadratic form of D_1 (all 64 components) or of one sigma_z sector
  (32 channels), which is exactly equivalent (difference 7e-11).
- psi is continuous at x = 0 through a shared vertex. The mesh is graded on the outside for decay rates up to M + 2
  (smallest element 0.6/(M + 2), ratio 3) and has elements of length <= 4 elsewhere, with degree
  p = 1.25 k_max l/2 + 10, k_max = 11. The second resolution multiplies all degrees by 1.25-1.3.
- Outer boundary condition (identical in the three runs of I(t)): Dirichlet on all components of the form of D_1,
  or the chiral bag chi_F = 1 (C3 shows the two agree to 1e-9).
- Uniform runs on the same mesh decouple exactly into scalar Dirichlet spectra shifted by the eigenvalues of D_F^2.
- For speed, a simultaneous block decomposition of (D_in, D_out) is used, from a random element of their commutant.
  Blocks with D_in = D_out contribute exactly 0 and are skipped.

### 1.5 Exact scalar step for C2 [derived]

- For H = -d^2 + m1^2 theta(-x) + m2^2 theta(x) + g delta(x):
  I_s[w] = sum_b w(E_b) - (w(m1^2) + w(m2^2))/4 + (1/pi) w(a) Th(a) + (1/pi) int_a^inf w'(E) Th(E) dE,
  with Th(E) = arg(k1 + k2 + g) at E + i0, k_i = (m_i^2 - E)^(1/2), a = min m_i^2.
- There is at most one bound state, a root of k1 + k2 + g = 0.
- Commuting 2 x 2 step D_F = m(x) tau_x: I = 2 [I_s(g = m2 - m1) + I_s(g = m1 - m2)].
- For m1 m2 < 0 the attractive sector has the Jackiw-Rebbi zero mode E_b = 0, two in total. Found exactly at 0 in C2.

### 1.6 M -> infinity (the analytic limit) [derived; checked M = 10 ... 1000]

- Outside solutions decay only if psi(0) is in E_-(sigma_z (x) S), where S = sgn P.
- The inside half-line therefore carries an induced local boundary condition:
  - sector +: Dirichlet on E_+(S), Robin with -D_in on E_-(S);
  - sector -: the mirror.
- The resulting resolvent is
  Delta Tr (H + s)^(-1) -> d/ds log det_{E_-(S)} Pi_-(K1 - D_in)Pi_- + d/ds log det_{E_+(S)} Pi_+(K1 + D_in)Pi_+ - d/ds log det K1.
- O1 and O2 have the same limit. The approach is O(1/M): for example P_a, nu_R nu_R, heat t = 0.3:
  M = 10, 30, 100, 1000 give -0.32488, -0.31071, -0.30487, -0.30251, against -0.30224 at infinity.
- Γ-even control (S = 1): the limit is exactly the stage-3 chiral bag, 1 - e^(-t lam^2) per active pair (error 2e-13).

**Commuting closed form (P_a, real symmetric H with eigenvalues h_j, M = infinity) [P + C]:**
- W - W(0) = sum_j g(h_j), with g(h) = erfc(h sqrt t) - e^(-t h^2).
  - h > 0 (aligned with the outside) has no bound state.
  - h < 0 carries a Jackiw-Rebbi mode: g -> 2 - erfc(|h| sqrt t) - e^(-t h^2).
- Checked on random real H to 7e-13 (`exact` log).

### 1.7 The linear (alignment / Josephson) term [P + C]

- Expanding the M = infinity resolvent to first order in D_in (K1 = sqrt s + O(D^2)) gives
  -(1/2) Tr(S D_in) s^(-3/2).
- Inverting this:
  I_F = -(1/2) Tr(S D_in) sum_p c_p (-t)^p (a t)^(1/2 - p)/Gamma(3/2 - p) + O(D_in^2).
  - Heat kernel: -sqrt(t/pi) Tr(S D_in).
  - The smooth step gives the identical coefficient, because it is proportional to int_0^inf f = 1 for both.
- Tr(S D_E(0, H)) = 2 c_P Re Tr(H_out^dag H_in), with c_P = 1 (P_a), 1 (P_a(U), H_out = U U^T), 1/sqrt5 (P_c), and
  0 (P_b, and the Γ-even control).
- Finite-difference check (`linear` log): agreement to 1e-7 at M = infinity for all P and both cutoffs. At M = 10 and
  30 the coefficient is within 1% of the limit in both variants.
- Consequence at fixed norm (small inside mass/Lambda): W is minimised by H_in parallel to H_out, i.e. vacuum transfer
  to a full-rank inside for every P with a Majorana part.

### 1.8 Exact symmetries [P; numerical demonstration in `controls` S1-S3]

| P | symmetry of W(H_in) | consequence | numerical check |
|---|---|---|---|
| P_b | U(8)_diag: V = g on (colour, slot) of L and R, g* on antiparticles; V P_b V^dag = P_b, V D_in(H) V^dag = D_in(g H g^T) | W depends only on the Takagi values of H; all rank-one H tie (product = entangled) | 7e-13 (random g); prod = ent. real = ent. complex to 1e-12 |
| P_a, P_c | O(8) (g real orthogonal) | all real rank-one w w^T tie (product = real entangled) | 1e-12 |
| P_a(U) | covariance W_{P_a(U)}(H) = W_{P_a}(U^-1 H U^-T) | minimiser moves with U | 1e-13 |

- **P_b closed form [P + C].** Under U(8)_diag the problem splits into 2-dim blocks (L_+-, R_+-) per Takagi mode,
  with D_in = diag(0, +-sigma) and D_out = M tau_x (O2).
  - The Jost determinant factorises: det(K1 + K2 +- dD) = (sqrt(M^2 + s) + sqrt s)(sqrt s + q -+ sigma), with
    q = (sigma^2 + s)^(1/2). So M drops out of the sigma-dependence.
  - Summing blocks and sectors gives 1/(sqrt(s) q) - 1/q^2, i.e.
    W(H) - W(0) = sum_j phi(t sigma_j^2), phi(m) = e^(-m/2) I_0(m/2) - e^(-m)   (heat kernel, O2, every M, and M = infinity).
  - The smooth step follows by the heat-kernel representation.
  - Checked to 1e-12 for single modes and random H, both cutoffs (`exact` log).
- **Shape of phi.** phi(m) = m/2 - 5m^2/16 + ... near 0. It peaks at m* = 2.12 (phi = 0.331), has an inflection at
  m = 3.8, and decays as (pi m)^(-1/2).
- **Subadditivity.** max over a, b in [0, 10] of phi(a+b) - phi(a) - phi(b) is 0, attained only at a = 0 or b = 0.
  Hence rank one is the fixed-norm minimum of sum_j phi.
- O1 is not M-independent (the Majorana mass continues outside), but it is still a separable function of the sigma_j
  by the same symmetry.

## 2. Engine validation (protocol sec. 3)

All numbers are from `results/two_region_galerkin_controls_run1_output.txt`; run 2 (final engine) is identical to the
digits shown unless noted.

**C1 (chiral-bag half line, chi_F = 1): PASS [C].**
- Galerkin, full Dirac form, bag condition at both ends, L = 12, two resolutions:
  - lam = 0.7: b = 0.1367060226, 0.3873736058, 0.7700745148 (t = 0.3, 1, 3);
  - lam = 1.5: b = 0.4908435794, 0.8946007754, 0.9988291204.
  - Both equal 1 - e^(-t lam^2) to <= 1.1e-10; the inert pair gives 0 to 6e-11.
  - The smooth step gives F3(0) - F3(t lam^2) to 1e-10.
  - The referee's six-digit numbers are reproduced.
- The Γ-even outside through the step pipeline converges to the same function:
  M = 10, 30, 100, 300 give 0.2266, 0.1664, 0.1456, 0.1397 at t = 0.3, and the M = infinity formula gives
  0.1367060226 (error 1.7e-13).

**C2 (commuting 2 x 2 steps vs the exact scattering + bound-state formula): PASS [C].**
- Cases m1 -> m2: 0.7 -> 1.9; 0.7 -> -1.9 (JR); 1 -> -1 (JR); 0 -> 3; -0.5 -> 3 (JR); 1 -> +-10; 1 -> +-30; 0.3 -> 0.31.
- t = 0.3, 1, 3, both cutoffs; Galerkin at L = 8 (smooth step at t = 3 at L = 16).
- Worst Galerkin relative error 1.2e-5, for the tiny step 0.3 -> 0.31 whose I is 1e-5 absolute. All others are
  <= 2.5e-6. Jost vs exact: <= 2e-9.
- JR bound states are found at E^2 = 0 exactly.
- Example, 0.7 -> -1.9, heat: I = 0.6714644540, 1.2135482029, 1.7188887554.
- (Run 1's printed "M = 1000" limit line was wrong because quad could not integrate over [1, 1e6]. The exact routine
  was then fixed by truncating the E-integral at a2 + 80/(a t) with geometric sub-intervals; after the fix M = 1000
  agrees with the Jost engine to 1e-11. Run 2 has the corrected line.)

**C3 (no step, L-independence, outer BC): PASS [C].**
- O1 with M = 0, full 32-channel Galerkin with random H_in: max |I| = 5.8e-9 (eigensolver round-off). Jost: 8.7e-12.
  - Run 1 flagged C3 FAIL only because its Jost threshold was 1e-12, below the Talbot round-off floor (about 1e-11 at
    N = 48). Run 2 uses 1e-10.
- L = 8, 12, 16 for the JR step 0.7 -> -1.9: heat identical to 1e-10 and equal to the L = infinity Jost value.
  - The smooth step at t = 3 needs L >= 12: L = 8 is off by 1.3e-4 through e^(-L^2/(4 a t)) leakage, L = 12 by 4e-7,
    L = 16 by 4e-10.
- Non-commuting check (H_in = nu_R nu_R, P_a(U) random, O1, M = 10): max |I(L) - I(16)| = 6.1e-8 (heat, L = 8, 12)
  and 5.3e-8 (smooth, L = 12). This agrees with Jost to 1e-8.
- Outer BC: Dirichlet vs chiral bag agree to 5e-10.

**C4, internal (Galerkin vs Jost; the protocol's C4 asks for two independent engines): PASS [C].**

| configuration | ‖[D_in, D_out]‖ | Galerkin blocks | max rel. diff heat | smooth (t <= 1) |
|---|---|---|---|---|
| P_a, O2, M = 10, random H | 4.92 | 16 | 2.7e-8 | 2.7e-6 |
| P_a(U), O1, M = 30, nu_R nu_R | 15.8 | 4 (+ 1x1) | 3.4e-7 | 1.2e-7 |
| P_b, O2, M = 10, entangled | 5.00 | 2x2 (+1x1) | 2.5e-8 | 4.6e-8 |
| P_c, O1, M = 3, cone point with phases | 2.61 | 4x4 | 2.1e-9 | 3.7e-7 |
| P_c, O2, M = 30, random H | 14.8 | 32 (full) | 7.9e-7 | 3.0e-6 |

- Galerkin p-refinement changes the values by <= 1.2e-5. The Jost contour N = 40 vs 48 changes them by <= 4e-11.
- The engines are independent: one uses eigenvalues of a discretised D^2 on a finite interval, the other the analytic
  resolvent on R. They share only the finite-space matrices.

## 3. Physics runs (protocol sec. 2; production engine J, spot-checked by engine G)

Settings:
- P in {P_a, P_a(U1..U6) (six Haar U, seeds 1000-1005), P_b, P_c} plus the Γ-even control;
- O1 and O2 at M = 3, 10, 30, plus M = infinity;
- t = 0.3, 1, 3; heat and smooth step.

Configurations (`physics` log A; all at Tr HH^dag = 1):
- the cone family X = cos th e4 e0^T + sin th e^(i phi) e1 e1^T, overall phase e^(i beta), with th on 9 points in
  [0, pi/4] (delta = sin^2(2 th)/4 from 0 to 1/4), phi and beta each in {0, pi/4, pi/2};
- 8 random cone points;
- the linear-arena list (nu_R nu_R; nu_R nu_R x i and x (-1); three SU(4) x SU(2)_R rotations of it; entangled real,
  complex and generic rank-one; +-1_8/sqrt8; four random H);
- for each P_a(U_k), the "copy of the outside" U_k U_k^T/sqrt8 and the aligned rank-one (U e_nu)(U e_nu)^T.

The two contour resolutions agree to 1.3e-10 over the whole grid.

### 3.1 P_b (custodial bidoublet outside)

- **Cone (T1 cone part): PASS** in every setting, both cutoffs, all t, M = 3, 10, 30, infinity, O1 and O2 [C].
  - The grid minimum is at delta = 0.
  - Example W(delta) - W(0) along the family, O2 M = 10, heat t = 1: +0.0071, +0.0267, +0.0543, +0.0844, +0.1120,
    +0.1334, +0.1469, +0.1514 (monotone up to delta = 1/4).
  - Exact reason: subadditivity of phi (sec. 1.8).
  - The same family for the Γ-even chiral-bag control gives +0.2527 at delta = 1/4, so P_b has about 60% of the
    bag's shape strength.
- **Linear arena: the minimum is the entire rank-one orbit** [P + C].
  - nu_R nu_R, its phases, three PS rotations, and real, complex and generic entangled rank-one H all give the same W
    to <= 1.3e-10.
  - The spread 1_8/sqrt8 is higher by 0.186 (heat t = 1) and random H by about 0.165.
  - So the minimum is rank one but not a Segre square. The T1 arena clause ("the minimum must be the square of a
    Segre vector") is **not met** (degenerate).
- **T2: FAIL** [P + C]. Product and entangled rank-one at equal spectrum tie exactly (U(8)_diag). Numerically:
  1e-11 (Jost), 8.5e-9 (Galerkin).
- O2 is exactly M-independent in its H-dependence (1e-12 for M = 3, 10, 30 vs infinity). O1 approaches the same
  function as O(1/M).

### 3.2 P_a and P_c (Majorana / mixed outside)

- **Linear arena: minimum at the outside-aligned full-rank H = 1_8/sqrt8** in every setting [C].
  - Relative to nu_R nu_R: -1.924 (P_a, O2 M = 10, heat t = 1), -1.913 (P_a, M = infinity), -0.80 (P_c).
  - Anti-aligned -1_8/sqrt8 is the maximum (+4.19).
  - T1 arena FAIL; T2 FAIL (the minimiser is "determined by P").
- **Cone grid.**
  - At t = 0.3 the minimum is the maximally spread real cone point (delta = 1/4) in every setting, both cutoffs.
    Examples: P_a, M = infinity, heat: -0.31390 vs rank-one -0.30224; P_c: -0.09484 vs -0.09036.
  - At t = 1 and 3 the best grid point is delta = 0, but the cone minimisations of sec. 3.3 find lower complex cone
    points at delta = 1/4.
  - T1 cone FAIL.
- **Exact ties (O(8)).** Real product = real entangled rank-one to 4e-12 (P_a) and 6e-11 (P_c). Complex entangled is
  higher (+0.52, P_a, heat t = 1).
- **Josephson / Andreev phase curve** (W(e^(i alpha) nu_R nu_R) - W(nu_R nu_R), alpha = 0 ... pi, P_a, M = infinity,
  heat t = 1): 0, +0.008, +0.035, +0.093, +0.211, +0.444, +0.863, +1.405, +1.685.
  - The minimum is at the outside's phase.
  - The maximum at alpha = pi is the Jackiw-Rebbi (pi-junction) configuration, with a zero mode, and matches
    2 - erfc - e^(-t) - (erfc - e^(-t)).
  - The O1/O2 curves at M = 10 are within 0.05 of the limit.

### 3.3 P_a(U): orientation test (six random U)

- The arena minimum is the **copy of the outside** U U^T/sqrt8: -2.58 relative to nu_R nu_R (U1, O2 M = 10, heat
  t = 1), and similarly for every U [C].
- The cone-grid minimum is spread (delta = 0.08-0.25) with margins 0.24-0.48 below the best rank-one point, and its
  location (phases phi, beta) depends on U.
- The Josephson curve of nu_R nu_R is minimised at a U-dependent phase.
- **T2 FAIL (vacuum transfer)** and **T1 FAIL**.

[cone and arena minimisations (physics log B, C): to be inserted]

## 4. O1 vs O2 and M dependence (informative)

- Every conclusion above is the same in O1 and O2 and at M = 3, 10, 30 and infinity.
- The two variants converge to the common M = infinity limit as O(1/M).
- P_b in O2 is exactly M-independent.
- At M = 3 the outside is not yet a wall, but the orderings are unchanged.

## 5. Magnitude relative to the bulk (informative)

[physics log E: to be inserted]

## 6. Criteria (literal)

[table to be inserted]

## 7. Not done / caveats

[to be inserted]
