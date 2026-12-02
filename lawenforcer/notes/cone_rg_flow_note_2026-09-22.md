# Frozen protocol: Stage F, renormalisation-group-improved flow of the constrained (cone) model (22 September 2026)

Follows Stage E (`RESULTS_2026-09-22_cone_sigma_model.md`). Script `scripts/cone_rg_flow.py`; log
`results/cone_rg_flow_runN_output.txt`; record `results/cone_rg_flow.json`. Non-canonical.

## Model and declared truncations

Field space and tree data as in Stage E (twenty-coordinate cone, pullback metric, spectral boundary values,
one family of Yukawas, g_0^2 = 0.28 primary). The one-loop flow of the potential on the cone is

  dV/dt = (1/32 pi^2) Str M^4,  M_S^2 = G(t)^{-1} nabla nabla V (covariant Hessian of the running metric),

in the bare-field description in which the kinetic metric runs and no field rescaling is performed.

1. Potential on the cone at phi = 0: V(X; t) = z^4 v(delta; t), z = tr X^dagger X, delta = det X^dagger X / z^2
   in [0, 1/4]. Homogeneity is preserved by the one-loop flow, so v(delta; t) on [0, 1/4] is the complete state
   of the potential in this sector. The bidoublet sector is frozen at its tree form (portal g_0^2 w z^2, quartic
   g_0^2 w^2/8) except for its wavefunction factor; its four modes contribute to Str M^4 with masses
   2 g_0^2 z^2/Z_phi. Their share of the scalar loop at the boundary is below one percent (Stage E spectra:
   0.28 x4 against 2.24 x9 and 6.72), so this truncation is declared, not tested.
2. Metric running: G(t) = J^T Z(t) J with Z(t) = Z_10(t) P_10 + Z_6(t) P_6 on the decuplet and sextet parts of H,
   dZ_r/dt = -2 gamma_r, 16 pi^2 gamma_r = Re tr(Y^dagger Y)|_r - 3 sum_X g_X^2 C_2^X(r): the pullback of the
   linear one-loop wavefunction renormalisation (fermion loop exact; gauge loop in Landau gauge taken from the
   linear theory, i.e. with an unconstrained internal scalar line). Dropped: the scalar-loop curvature-times-
   Hessian kinetic counterterm, estimated at half a percent per e-fold relative. Systematic on the gauge part
   probed by a variant with the gauge contribution to gamma halved and a variant with Z frozen.
3. Gauge couplings and Yukawas run as in Stage D (analytic b's; one-loop Yukawa beta with the linear engine).
4. Vector masses (M_V^2)_XY = g_X g_Y (theta^X Q)^T Z (theta^Y Q); fermion masses from y_M(t) H(X).
5. Numerics: Chebyshev-Lobatto collocation with N = 16 in delta, derivatives from the spectral differentiation
   matrix, RK4 with dt = 0.02 from t = 0 down to t = -14 unless a stopping rule fires; convergence check with
   N = 24 (informative).

## Mathematical checks (must PASS)

- F1: at t = 0 the chain-rule covariant Hessian built from v, v', v'' reproduces, at every node, Str M^4 from the
  direct Stage E construction (linear tensor, Jacobian, Gauss-form Christoffels) to relative 1e-8; the Hessian
  spectra agree.
- F2: 16 pi^2 gamma_10 = 4 g^2 - 3 (9/2 g_4^2 + 2 g_R^2) and 16 pi^2 gamma_6 = 4 g^2 - 3 (5/2) g_4^2 at the
  boundary (with y_M^2/2 = 4 g^2), from the engine's matrices; P_10 and P_6 are complementary projectors
  commuting with the gauge action.
- F3: tree v(delta) = 8 g_0^2 (1 - 2 delta)^2 at the nodes; the one-step RHS at t = 0 gives
  d alpha/dt = Str(0)/(32 pi^2) with Str(0) = 4 x 90.06 = 360.2 (Stage E value scaled from unit Q to z = 1).

## Decisive physical criteria (declared before the run)

Rank one preferred at scale t when v(delta; t) >= v(0; t) for all nodes delta > 0; t_c is the first (least
negative) such t. Boundedness on the cone: min_delta v(delta; t) > 0. Rate r = ||dv/dt|| / ||v|| (L2 over nodes).

- F5 PASS: t_c exists with min_delta v(delta; t) > 0 for all t in [t_c, 0], r < 1 on that interval, and all
  couplings below sqrt(4 pi). Report t_c, v at t_c, Z_10, Z_6, y_M, g at t_c, and whether v stays positive
  afterwards down to t = -14.
- F5 FAIL: v becomes negative somewhere before t_c, or no crossing before t = -14 or before r > 2 or
  perturbativity loss. Report which, with the delta responsible.
- F6 INFORMATIVE: the same for the variants (metric frozen; gauge part of gamma halved; g_0^2 = 0.20 and 0.40),
  and the N = 24 convergence check.

No parameter is fitted. The truncations in items 1-3 are declared inputs.

(Results follow below; nothing above this line was edited after the run.)

## Results (appended after the runs; nothing above the marker was edited)

Frozen prefix and source hashes are printed at the top of each log and recorded in `results/cone_rg_flow_g0.28.json`,
`_g0.20.json`, `_g0.40.json`; trajectories in `results/cone_rg_flow_g*_trajectories.json`.

### Deviation from the frozen numerics, stated
Run 1 (`results/cone_rg_flow_g*_run1_output.txt`, source `results/cone_rg_flow_run1_source.py.txt`) used the
frozen Chebyshev collocation (N = 16) and was numerically unstable: the rate jumped from 0.36 to 9 within 0.2
e-folds at t = -1.2, the N = 24 variant failed earlier (t = -0.82), the halved-gauge variant diverged to
v_spread = -2.1, and a kink formed at the delta = 1/4 endpoint. Diagnosis: the one-loop leading-log flow is
quadratic in v'', so its linearisation about a convex v is anti-diffusive towards the infrared and high-order
modes grow with N^2; a collocation scheme is ill-posed for this equation (the exact functional flow is well
posed, but it is a different, non-perturbative equation). Repair, run 2: Galerkin projection of the flow onto
polynomials of degree P in u = 4 delta by least squares on the Chebyshev nodes, P = 4 primary with P = 3 and
P = 6 as truncation checks. This is the cone analogue of the Stage D tensor flow. The validation items F1-F3 do
not involve the scheme and are unchanged; every other protocol item is unchanged. All validation checks PASS in
all three runs: gamma_10, gamma_6, gamma_phi = (-4.34, -0.98, -0.14)/16 pi^2; the chain-rule covariant Hessian
agrees with the direct Stage E construction to 9e-15 at every node; Str M^4 at rank one and z = 1 is 360.248 =
4 x 90.062.

### Primary run: g_0^2 = 0.28, P = 4, N = 16, dt = 0.02
Stop: unbounded before crossing at t = -6.60 (Lambda/mu = 735); no crossing at any t; maximum projection
residual 8.0%; rate between 0.22 and 0.49 throughout; couplings perturbative (final y_M = 1.233, g_4 = 0.581,
g_R = 0.509, Z_10 = 0.666, Z_6 = 0.890).

| t | v(rank one) | v(spread) | ratio | gap to rank one | rate | Z_10 | Z_6 | y_M | g_4 |
|---|---|---|---|---|---|---|---|---|---|
| 0.00 | 2.240 | 0.560 | 0.250 | -1.680 | 0.494 | 1.000 | 1.000 | 1.497 | 0.529 |
| -1.00 | 1.455 | 0.413 | 0.284 | -1.042 | 0.359 | 0.945 | 0.987 | 1.436 | 0.536 |
| -2.00 | 1.044 | 0.322 | 0.309 | -0.722 | 0.291 | 0.892 | 0.972 | 1.385 | 0.543 |
| -3.00 | 0.791 | 0.255 | 0.323 | -0.536 | 0.252 | 0.840 | 0.956 | 1.342 | 0.551 |
| -4.00 | 0.620 | 0.199 | 0.321 | -0.421 | 0.228 | 0.790 | 0.939 | 1.306 | 0.559 |
| -5.00 | 0.496 | 0.144 | 0.291 | -0.352 | 0.217 | 0.741 | 0.921 | 1.274 | 0.567 |
| -6.00 | 0.403 | 0.074 | 0.183 | -0.330 | 0.241 | 0.694 | 0.901 | 1.248 | 0.576 |
| -6.60 | 0.357 | -0.002 | -0.005 | -0.359 | 0.360 | 0.666 | 0.890 | 1.233 | 0.581 |

The minimum of v over the family sits at delta = 1/4 (the spread configuration) at every step.

### Variants at g_0^2 = 0.28
- Metric frozen: unbounded at t = -9.64, no crossing. Gauge part of gamma halved: -8.12, no crossing.
- N = 24: identical to N = 16 (t_unb = -6.60), converged in the node count.
- P = 3: bounded down to t = -14 (v_spread = 0.016, v_rank_one = 0.100, gap -0.084), no crossing, projection
  residual 1.9%. P = 6: rate > 2 at t = -6.38 with exploding coefficients (residual 18%): the ill-posedness
  returns with more modes.
- At t = -2 the P = 3, 4, 6 and N = 24 flows agree to 2% (v_rank_one 1.044, v_spread 0.322-0.327), so the
  flow is truncation-independent for |t| below about 5. Beyond that the boundedness verdict depends on the
  truncation; the absence of a crossing does not.

### Sensitivity (P = 4)
g_0^2 = 0.20: unbounded at -9.24, no crossing (P = 3: bounded to -14, no crossing; metric frozen -13.48).
g_0^2 = 0.40: unbounded at -4.62, no crossing (P = 3: -10.52; metric frozen -6.74). In all three runs
g_0^2 t_unb = -1.85, so the scaling law of Stage D holds with the metric running included, and no crossing
occurs anywhere.

### Physical verdict F5: FAIL (no crossing)
1. The RG-improved constrained model is far more stable than the linear one: the spread direction reaches zero
   at Lambda/mu of order 700 at P = 4 and not at all at P = 3, against Lambda/mu of order 10 for the linear
   field. The linear model's failure was a field-space artefact, as Stage E anticipated.
2. But the shape preference never flips. The charge-breaking spread configuration is preferred at every scale in
   every run and variant. The favourable boundary sign of Stage E (B_eta + 4 B_alpha = -908 g^4) raises the
   ratio v_spread/v_rank_one only from 0.25 to a maximum of 0.32 near three e-folds; a crossing needs 1. The
   improvement is then reversed by the vector loop (g_4 grows towards the infrared) and by the running metric
   (Z_10 falls to 0.67, which raises the decuplet masses and speeds up the running; metric frozen: -9.6 versus
   -6.6). The gauge-loop systematic changes the unboundedness scale by 25% and nothing else.
3. Limitations as declared: one loop, leading log, bidoublet sector frozen, curvature counterterm dropped, one
   Yukawa family; and the polynomial truncation beyond |t| of about 5.

Conclusion: with the spectral boundary values, neither field space selects the Standard-Model-preserving
condensate at one loop. The obstruction is now traceable to the boundary data themselves: the single-trace tree
quartic with eta(Lambda) = -4 alpha(Lambda), together with the shape structure of the vector loop. On the cone the
scalar loop has the right sign but not the strength to overturn it.
