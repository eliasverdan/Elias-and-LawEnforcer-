# Frozen protocol: Stage E, one-loop effective potential of the constrained (cone) sigma model (22 September 2026)

Follows Stage D (`RESULTS_2026-09-22_coupled_running.md`). Script `scripts/cone_sigma_model.py`; log
`results/cone_sigma_model_runN_output.txt`; record `results/cone_sigma_model.json`. Non-canonical.

## Model (declared before the run)

Constrained field space: the twenty coordinates the geometry produces at tree level, a quaternionic bidoublet
phi (4 real, canonical) and X in M_{4x2}(C) (16 real) with H = H(X), H_(Ia,Jb) = X_(Ja) X_(Ib). Kinetic term:
the pullback through Q(x, phi) = (canonical coordinates of H(X), phi) of the flat canonical metric of Stage D,
G = J^T J with J = dQ/dx. This is exactly the programme's pullback metric 2 z tr(dX^dagger dX) + 2 |tr X^dagger dX|^2
in canonical units. Potential: the Stage D tree quartic restricted to the cone, V(x, phi) = V_lin(Q(x, phi)),
with the spectral boundary values (g_0^2 = 0.28, y^2 = g_0^2/2, y_M^2 = 8 g_0^2, lambda_0 as in Stage D); no
mass term (same as Stage D). Gauge and fermion sectors as in Stage D; gauge orbits lie on the cone, so the vector
mass matrix is the Stage D one evaluated on the cone.

One-loop effective potential on constant backgrounds (background-field method in Riemann normal coordinates):
V_eff = V + (1/64 pi^2) [ sum_scalars m^4 (ln m^2/Lambda^2 - 3/2) + 3 sum_V m^4 (ln m^2/Lambda^2 - 5/6)
 - 2 sum_Weyl m^4 (ln m^2/Lambda^2 - 3/2) ], with the scalar masses the eigenvalues of G^{-1} nabla nabla V,
nabla nabla V = d d V - Gamma dV the covariant Hessian of the Levi-Civita connection of G. For the pullback of a
flat metric, Gamma^d_ab = G^{de} (J_e . K_ab) with K = d^2 Q/dx dx, so nabla nabla V = J^T V_AB J + (K_ab)^perp . V_A
(tangential Hessian plus the normal second fundamental form times the gradient). Negative eigenvalues at
non-stationary backgrounds enter through ln|m^2| (standard; the imaginary part concerns the background, not the
vacuum). Along a ray Q = s Q_hat with ||Q_hat|| = 1 and t = ln(s/Lambda): V_eff/s^4 = V(Q_hat) + finite part
+ (t/32 pi^2) Str M^4(Q_hat). The leading-log part (t/32 pi^2) Str M^4 is the fixed-order counterpart of the
Stage D flow; couplings are held at their boundary values (declared limitation; Stage D showed the running of
couplings slows the linear flow by a factor of order 1.5 over two e-folds but does not change its outcome).

The same quantities are computed for the linear model (Stage D field space, scalar masses from the 76x76 Hessian)
at the same field points, so that the effect of the field space is isolated, and as a calibration against the
Stage D flow.

## Mathematical checks (must PASS)

- E1: the Gauss-formula Christoffel symbols agree with the ones computed from dG (residual < 1e-9); metric
  compatibility nabla G = 0 (residual < 1e-9); the spectrum of G^{-1} nabla nabla V is invariant under a random
  gauge transformation of the background (an isometry of G that preserves V), to 1e-8 relative; the naive
  coordinate Hessian is not invariant in general (reported).
- E2: on the cone the tree potential equals (g^2/8) w^2 + g^2 w z^2 + 8 g^2 (z^2 - 2 d)^2 with w = |phi|^2,
  z = tr X^dagger X, d = det X^dagger X; the vector mass matrix from the pullback metric G(k_X, k_Y) equals the
  Stage D matrix evaluated on the cone; fermion masses coincide with the linear model at the same point.
- E3: Str M^4 on the two-singular-value family delta = d/z^2 in [0, 1/4] is finite on the grid (metric
  nondegenerate away from X = 0).

## Decisive physical criteria (declared before the run)

Shape family on the cone at phi = 0: delta in {0, 0.01, ..., 0.25}, unit ||Q||. Leading-log potential
V_LL(delta, t) = V(delta) + (t/32 pi^2) S(delta), S = Str M^4. Rank one is preferred at fixed z when
V_LL(delta, t) > V_LL(0, t) for all delta > 0; t_c is the least negative t at which this holds for all delta
(exists only if S(delta) < S(0) for every delta > 0). Unboundedness: t_unb is the least negative t at which
V_LL < 0 along any direction among the delta family, 300 random cone directions (X and phi), the doublet, and
mixed rank-one plus doublet directions.

- E4 PASS: t_c exists and t_c > t_unb (the crossing happens at a larger field scale than the loss of
  boundedness), and the full fixed-order V_eff at t = t_c confirms both statements. Then the constrained model
  selects the SM-preserving shape at one loop with spectral boundary values, at field scales Lambda e^{t_c}, and
  the remaining obligations (running of the sigma-model couplings, the mass term, the electroweak sector) are
  NOT REACHED.
- E4 FAIL: no crossing, or unboundedness first, or the fixed-order check contradicts the leading-log result.
  Report which, with the direction responsible.
- E5 INFORMATIVE: the linear model's t_c and t_unb by the same method, to be compared with the Stage D flow
  (unboundedness at t = -2.25 along the maximally spread decuplet); the size of the Christoffel correction; a
  quadratic fit of S_cone(delta) in delta (polynomial if it fits; the cone loop may be rational).

No parameter is fitted. Boundary couplings held fixed and one family of Yukawas are declared inputs.

(Results follow below; nothing above this line was edited after the run.)

## Results (appended after the runs; nothing above the marker was edited)

Frozen prefix and source hashes are printed at the top of `results/cone_sigma_model_run2_output.txt` and recorded in
`results/cone_sigma_model.json`. Run 1 (`_run1_output.txt`, `_run1_source.py.txt`) stopped on a script defect: the
tree-value invariance check used an absolute tolerance 1e-10 on a value of order 1e5; replaced by a relative
tolerance (and the vector-mass check likewise). No physical quantity changed. Run 2: 11 mathematical checks PASS,
physical criterion E4 FAIL as specified below.

### E1-E2 (geometry and consistency)
Gauss-formula Christoffel symbols agree with the dG formula; metric compatibility holds; the covariant spectrum is
invariant under a random finite gauge transformation of the background (tree value 103800.66487574 at both
points); the Christoffel correction is 20% of the Hessian norm at a Gaussian random point; the tree potential on the
cone equals (g^2/8) w^2 + g^2 w z^2 + 8 g^2 (z^2 - 2d)^2; the vector mass matrix from the pullback metric equals
the Stage D matrix on the cone. The naive coordinate Hessian is also invariant under gauge transformations
(they are linear in the cone coordinates), so that comparison is uninformative; the covariant one is used.

### E3 (shape family at unit ||Q||, phi = 0; S = Str M^4, cone = covariant, lin = 76-mode Hessian)

| delta | V_tree | S_cone | S_naive | S_lin |
|---|---|---|---|---|
| 0 (rank one) | 0.5600 | 90.06 | 102.61 | 120.17 |
| 0.05 | 0.4536 | 72.07 | 81.92 | 100.37 |
| 0.10 | 0.3584 | 55.56 | 62.63 | 82.66 |
| 0.15 | 0.2744 | 40.49 | 44.98 | 67.02 |
| 0.20 | 0.2016 | 27.04 | 29.39 | 53.45 |
| 0.25 (spread) | 0.1400 | 15.62 | 16.41 | 41.96 |

Covariant cone scalar masses squared at unit Q: rank one {0 x6, 0.28 x4, 2.24 x9, 6.72}; spread {0.28 x4, 0.56 x12,
1.68 x4}. Quadratic fits in delta of the scalar-loop part: cone 90.73 - 383.43 delta + 324.17 delta^2 (residual
0.26%, so the cone loop is nearly but not exactly polynomial), linear 120.74 - 421.48 delta + 421.48 delta^2
(residual 4e-15).

### E4 (decisive, leading log with boundary couplings held fixed)
- Cone: t_c = -1.878 (crossing to rank-one preference); t_unb = -1.964 on the family (the rank-one direction
  itself reaches V = 0 first), -1.981 over 300 random cone directions and the doublet/mixed directions. Overall
  t_unb = -1.964. The crossing precedes unboundedness by 0.09 e-folds at leading log; with the finite one-loop
  terms included (fixed order) the order reverses: at t = t_c the family minimum is -0.0070 at delta = 0.10 while
  rank one is +0.0032. Fixed-order table (cone): t = -1.5: rank one 0.111, minimum 0.034 at delta = 0.25 (spread
  preferred, all positive); t = -2.0: all negative, minimum at delta = 0.03; t = -3, -4: rank one is the minimum
  but negative. **E4 FAIL** by the declared criterion: the constrained model does not exhibit a bounded one-loop
  potential with the SM-preserving shape; the shape flip and the loss of boundedness are coincident within the
  accuracy of the fixed-coupling one-loop approximation.
- Linear model at the same order (E5 calibration): t_c = -1.698 on the cone family (matching Stage C's C6 = 1.70),
  but t_unb = -0.757 along the off-cone maximally spread decuplet (V = 0.070, S = 29.22), i.e. unboundedness long
  before any crossing, consistent in ordering with the Stage D flow; in absolute terms the Stage D flow reached the
  instability at t = -2.25, three times later, because the couplings run down. Fixed-coupling estimates are
  therefore about three times too fast in |t| for the linear model, and presumably comparably for the cone.

### Derived coefficients on the cone (z-normalisation, per g^4, from the fits; vector and fermion from Stage C)
Scalar loop (cone): z^4 4630, z^2 d -19560, d^2 16540; linear: 6160, -21505, 21505. Totals with vectors
(99, -264, 192) and fermions (-128, 512, -512): cone B_alpha = 4601, B_eta = -19312, so B_eta + 4 B_alpha = -908 < 0:
the normalised shape preference eta/alpha moves TOWARD rank one in the infrared for the constrained model, at
0.10 per e-fold initially, whereas for the linear model B_eta + 4 B_alpha = +3204 > 0 (it moved away, as Stage D
observed). This is the structural difference between the two field spaces. Its magnitude is small compared with
the rate at which the whole cone quartic runs down (0.51 per e-fold at rank one), which is why the two events
coincide at this order.

### Reading
1. The constrained model removes the linear model's off-cone instability by construction and reverses the sign
   of the ratio criterion. Both are genuine improvements attributable to the field space.
2. It does not, at one loop with fixed boundary couplings, deliver a bounded potential with the desired shape:
   the entire cone quartic (rank one included) runs to zero at about the same scale at which rank one becomes
   preferred. Whether proper running of the sigma-model couplings (the potential as a function of (w, z, d), the
   metric renormalisation from fermion, gauge and curvature loops, and the mass term) separates the two events is
   NOT REACHED and is the next decisive calculation. The Stage D calibration suggests both events occur about
   three times deeper in |t| than the fixed-coupling estimates, without determining their order.
3. The Christoffel term is not negligible (20% of the Hessian norm; 102.6 versus 90.1 for S at rank one), so any
   further sigma-model work must keep the covariant Hessian.

## Erratum (30 October 2026, spectral-action audit; not part of the frozen protocol or of the run)

Source: `notes/spectral_action_audit_2026-10-30/NOTE.md` §3 (finding F-3, a convention), confirmed by a verifier.
No verdict, label or grade changes. Appended below everything else; the bytes above are unchanged.

- **Family counting (F-3).** The boundary values y² = g₀²/2 and y_M² = 8g₀² (l.13) are three-family values with one
  dominant family; one-family traces give exactly a third. Stage D uses them the same way, so nothing here changes.
