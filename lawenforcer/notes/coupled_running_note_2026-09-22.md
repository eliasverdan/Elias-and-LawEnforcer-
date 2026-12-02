# Frozen protocol: Stage D, coupled one-loop running of all quartic invariants (22 September 2026)

Follows Stage C of `RESULTS_2026-09-22_independent_audit.md`. Script `scripts/coupled_running.py`; logs `results/coupled_running_runN_output.txt`; state checkpoints `results/coupled_running_state.npz`. Non-canonical.

## Model (declared before the run)

Scalars: 76 real canonical fields, H in Sym^2(C^8) (72 real; (10,1,3)+(6,1,1)) and a quaternionic bidoublet
phi in (1,2,2)_R (4 real). The quaternionic condition is a linear, gauge-compatible constraint and is preserved
by running; the composite cone for H is not, so H is linear. Gauge SU(4) x SU(2)_L x SU(2)_R with orthonormal
generators, couplings g_4, g_L, g_R. Fermions: three families of (4,2,1)+(4,1,2) in the gauge beta
functions; Yukawa couplings carried by one family only (the seesaw-realistic hierarchical case rho = 1):
Dirac y (colour-universal, B = (y/sqrt2) I_4 x conj(Phi)) and Majorana y_M (N = y_M H), in the all-left Weyl
basis M_F = [[0, B], [B^T, N]]. All couplings are represented by tensors, not by a hand-enumerated invariant
basis: the quartic potential is the full symmetric tensor lambda_ABCD with V = lambda q^4/24.

Boundary values at Lambda (from Stage C): g_4 = g_L = g_R = g_0 with g_0^2 = 0.28 (input; CCvS-like unification
value), y^2 = g_0^2/2, y_M^2 = 8 g_0^2, and the tree quartic lambda_0 = d^4 [tr((M_F^dagger M_F)^2)/(8 g_0^2)],
which is the canonical form of c_4 Tr D_F^4 and reproduces lambda_H = g^2/2 for the doublet (the known
Chamseddine-Connes relation) and lambda = 8 g^2 for tr[(H^dagger H)^2].

One-loop equations (16 pi^2 d/dt, t = ln mu/Lambda):
- quartic: Lambda^2 (three channels of lambda lambda) + 12 (three channels of the vector tensor)
  - 8 (three channels of the fermion tensor tr(Q^AB Q^CD), Q^AB = (Y^A^dagger Y^B + h.c.)/2)
  + four legs of gamma with 16 pi^2 gamma = Re tr(Y^dagger Y) - 3 sum g^2 C_2(S);
- Yukawa: (1/2)(Y_2^T Y^A + Y^A Y_2) + 2 sum_B Y^B conj(Y^A) Y^B + sum_B Gamma_AB Y^B - 3 sum g^2 {C_2(F), Y^A};
- gauge: -b g^3 with b = (11/3) C_2(G) - (2/3) N_fam T(F) - (1/6) T_real(S), computed from the generators.
These are the standard Machacek-Vaughn one-loop results in the form derived from the Coleman-Weinberg
functional; the engine is validated inside the script before use.

## Validation checks (must PASS before the flow is run)

- D1: Yukawa model (one real scalar, one Dirac fermion as two Weyl): 16 pi^2 beta_y = 5 y^3,
  16 pi^2 beta_lambda = 3 lambda^2 + 8 lambda y^2 - 48 y^4 for V = lambda phi^4/24, 16 pi^2 gamma = 2 y^2.
- D2: Standard Model with Higgs, gauge SU(3) x SU(2) x U(1) and the top Yukawa in the all-left basis:
  16 pi^2 beta_lambda = 24 lambda^2 - 6 y_t^4 + 12 lambda y_t^2 + (3/8)(2 g^4 + (g^2 + g'^2)^2) - lambda (9 g^2 + 3 g'^2)
  for V = lambda |H|^4, and 16 pi^2 beta_{y_t} = y_t [(9/2) y_t^2 - 8 g_3^2 - (9/4) g^2 - (17/12) g'^2];
  gauge invariance of the Yukawa tensors verified numerically.
- D3: Pati-Salam setup: scalar generators antisymmetric, Yukawa tensors gauge invariant (the conjugation
  convention is fixed by this check and reported), unit rank-one vector spectrum
  {g_4^2 x6, g_R^2 x2, 3 g_4^2 + 2 g_R^2 x1, 0 x12}, gauge b-coefficients equal to the hand values
  b_4 = -22/3, b_L = -19/6, b_R = +7/2, tree quartic restricted to the cone equal to
  8 g_0^2 (z^4 - 4 z^2 d + 4 d^2) and to the doublet lambda_H = g_0^2/2.

## Flow and diagnostics

Integrate with classical RK4 in t from 0 downwards, step 0.25, to t = -14 (Lambda/mu = 1.2e6) unless a
stopping rule fires. At every step record g_4, g_L, g_R, y, y_M; the cone fit alpha, eta, kappa of the
quartic restricted to X = x e_4 e_0^T + y e_1 e_1^T; the fractional one-loop rate
r = ||16 pi^2 beta_lambda|| / (16 pi^2 ||lambda||) (Frobenius); the maximum tensor entry; and the minimum of
V_4 on the unit sphere found by 3000 random directions plus projected-gradient descent from the ten lowest
(a heuristic for an unbounded direction, not a proof of boundedness).

Stopping rules: NaN; r > 2 (perturbativity lost); a negative sphere minimum (unbounded quartic
direction found); t <= -14.

## Decisive physical criteria (declared before the run)

- D5 PASS: eta(t) crosses from negative to positive at some t_c with r(t_c) < 1, all gauge and Yukawa
  couplings below sqrt(4 pi), and no negative sphere direction found at or before t_c. Then the
  SM-preserving rank-one condensate is the preferred shape at scales below Lambda e^{t_c} within one-loop
  validity, and the remaining obligations (mass-term tuning at m_R, electroweak sector, thresholds) are
  NOT REACHED here.
- D5 FAIL: eta stays negative until a stopping rule fires, or the crossing happens only where r >= 1
  (outside one-loop control), or an unbounded direction appears first. Report which.
- D6 INFORMATIVE: t_c, the couplings at t_c, and the scale ratio Lambda/mu_c; sensitivity to g_0^2 in
  {0.20, 0.40} if time permits, in separate runs with the same protocol.

No parameter is fitted. The one-family Yukawa simplification and the RK4 step are declared inputs.

(Results follow below; nothing above this line was edited after the run.)

## Results (appended after the runs; nothing above the marker was edited)

Frozen prefix sha256 `22ad728f9ec8ca4f801415c97a611411b18524ca9c1317c19a1730dd1552d59e`; source sha256 of
`coupled_running.py` `1cf1d89500aff94725c9668d9f37c34f90668645f827c4a49c7fdf68e522bb4c` (validation run, run 1 and
run 2 use the same file). Runtime as in Stages A-C. Runs executed in the background with complete logs redirected,
because the tool's foreground limit is ten minutes.

Deviations from the protocol text, stated: (1) the sphere search used 1000 random directions plus six structured
points and descent from the ten lowest, not 3000; a negative value found this way is an exact evaluation, so the
FAIL below does not depend on the heuristic. (2) The protocol's hand values for b were written in the opposite sign
convention to the formula two lines above them; the engine uses beta_g = -b g^3 and the check tested
b = (+22/3, +19/6, -7/2), the same physics (SU(4) and SU(2)_L asymptotically free, SU(2)_R not).

### Validation (`results/coupled_running_validate_run1_output.txt`, 22 checks PASS)
D1: 5 y^3 and 3 lambda^2 + 8 lambda y^2 - 48 y^4 reproduced to 1e-9. D2: Standard-Model beta_lambda engine
-3.37022140875 vs formula -3.37022140875, tensor isotropic, top beta reproduced as a tensor identity; the doublet
needs no conjugation. D3: Yukawa gauge invariance fixes the conventions to conj(Phi) in the Dirac block and H (not
conj H) in the Majorana block, as derived; b = (22/3, 19/6, -7/2); unit rank-one vector spectrum
{0 x12, 1 x6, 2 x2, 7 x1}; tree cone fit (2.24, -8.96, 8.96) = g_0^2 (8, -32, 32); doublet quartic g_0^2/8;
boundary Yukawas y = 0.3742, y_M = 1.4967 (y_M^2/2 = 4 g^2 is the Chamseddine-Connes singlet relation).

### Run 1: g_0^2 = 0.28, dt = 0.25 (`results/coupled_running_run1_output.txt`, `_run1_trajectory.json`, `_run1_state.npz` at t = -2.0)
First right-hand side 7.2 s; about 62 s per step including the sphere search.

| t | g_4 | g_R | y | y_M | alpha | eta | eta/alpha | rate r | sphere min | in H? |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.00 | 0.5292 | 0.5292 | 0.3742 | 1.4967 | 2.240 | -8.960 | -4.000 | 0.536 | 0.0350 | no (doublet) |
| -0.50 | 0.5326 | 0.5275 | 0.3723 | 1.4647 | 1.755 | -7.294 | -4.156 | 0.392 | 0.0274 | no |
| -1.00 | 0.5362 | 0.5259 | 0.3707 | 1.4357 | 1.457 | -6.235 | -4.281 | 0.306 | 0.0219 | no |
| -1.25 | 0.5380 | 0.5251 | 0.3700 | 1.4221 | 1.346 | -5.838 | -4.337 | 0.274 | 0.0169 | yes |
| -1.50 | 0.5398 | 0.5243 | 0.3694 | 1.4091 | 1.254 | -5.503 | -4.390 | 0.247 | 0.0109 | yes |
| -1.75 | 0.5416 | 0.5235 | 0.3688 | 1.3967 | 1.174 | -5.216 | -4.442 | 0.225 | 0.0065 | yes |
| -2.00 | 0.5435 | 0.5227 | 0.3683 | 1.3848 | 1.106 | -4.968 | -4.492 | 0.205 | 0.0026 | yes |
| -2.25 | 0.5453 | 0.5219 | 0.3679 | 1.3735 | 1.046 | -4.750 | -4.542 | 0.189 | -0.0009 | yes |

Stop: negative quartic direction found at t = -2.25 (Lambda/mu = 9.5). **D5 FAIL**: eta never crossed zero; the
potential became unbounded first, with all couplings perturbative and r <= 0.54 throughout.

### Diagnostic (`scripts/coupled_running_diag.py`, run 2; run 1 failed on a script defect, a SystemExit raised before the module name was bound, source and log retained)
Reproduces the t = -2.25 state from the checkpoint. Sphere minimum -0.000895. The direction is pure H (bidoublet
fraction 3e-123), all eight singular values equal (0.2500 +- 0.0001), sextet fraction 4e-9, decuplet 1.0000,
tr[(H^dagger H)^2]/||H||^4 = 0.1250, the minimum possible: the maximally spread (10,1,3) with H^dagger H
proportional to the identity. Along it 16 pi^2 dV/dt = +2.087: scalar loop +1.661, vector +0.521, fermion box
-0.111, legs +0.017 (Yukawa -0.003, gauge +0.020); V therefore decreases towards the infrared at 0.013 per e-fold
and is already negative. Other directions at the same state: cone rank-one V = 0.261 with 16 pi^2 dV/dt = +8.87
(scalar +13.65, legs -4.92, vector +1.03, fermion -0.89); cone spread V = 0.036, +2.95; doublet V = 0.012, +1.08.

### Reading
1. eta rises towards the infrared exactly as Stage C predicted, but the single-trace coefficient alpha falls
   faster, so the normalized shape preference eta/alpha moves away from rank one (-4.00 to -4.54). Analytically,
   at the boundary d(eta/alpha)/dt is proportional to (-336 + 4 x 96) lambda^2/alpha > 0, i.e. eta/alpha decreases
   towards the infrared. Stage C's informative estimate C6, which held lambda fixed, is superseded.
2. The one-loop potential becomes unbounded along the maximally spread decuplet after 2.25 e-folds. That direction
   has the smallest tree quartic of the single-trace structure (||H||^4/8) and receives a large positive beta from
   the large couplings of the other directions through the scalar loop; the Majorana fermion box is subdominant.
3. Because y^2 = g_0^2/2, y_M^2 = 8 g_0^2 and lambda = 8 g_0^2 all scale with g_0^2, the flow depends at leading
   order on g_0^2 t only, so the instability is expected at t ~ -0.63/g_0^2 for any boundary value. Run 2 at
   g_0^2 = 0.40 tests this (appended below).
4. The unstable direction has rank eight and does not lie on the composite cone (rank at most four in H, with
   singular values x^2, xy, xy, y^2). The failure therefore hinges on the audit's declared hypothesis that the
   linear field is the quantum arena; in the constrained twenty-coordinate sigma model this direction does not
   exist as a field.

### Run 2: g_0^2 = 0.40, dt = 0.25 (`results/coupled_running_run2_output.txt`, `_run2_trajectory.json`, `_run2_state.npz`, `_run2.json`)
Same script and hash. Stop: negative quartic direction found at t = -1.75 after 7 steps; D5 FAIL for the same
reason (eta never crossed zero). Trajectory: alpha 3.200 -> 1.419, eta -12.80 -> -6.513, eta/alpha -4.000 -> -4.591,
rate 0.766 -> 0.248, sphere minimum 0.0500 (doublet) -> 0.0296 (H, t = -0.75) -> 0.0008 (t = -1.50) -> -0.0058
(t = -1.75); couplings perturbative throughout (g_4 0.632 -> 0.654, g_R 0.632 -> 0.623, y_M 1.789 -> 1.629).
Scaling check (D6): the sphere minimum crosses zero at t ~ -1.53 here and at t ~ -2.19 in run 1; g_0^2 t = -0.61
in both cases, confirming that the flow depends on g_0^2 t only up to small gauge-running corrections. The failure
is therefore universal in the boundary value g_0^2: for any g_0^2 the linear-H potential becomes unbounded at
Lambda/mu = exp(0.61/g_0^2) (9 for 0.28; 4.6 for 0.40; 21 for 0.20), always before eta changes sign.

### Physical verdict (D5, both runs)
FAIL. Under the spectral boundary values on the linear field, the one-loop flow does not select the
Standard-Model-preserving rank-one shape: eta/alpha moves the wrong way and the potential loses boundedness along
the maximally spread decuplet within a decade below Lambda, inside nominal one-loop control. Not reached: the
constrained sigma-model version of the same calculation, the electroweak sector, thresholds and the Higgs mass.
