# Frozen protocol: independent audit computations (22 September 2026)

Auditor: independent pass requested by `FOLLOW_ON_PROMPT_2026-09-21_independent_audit.md`.
Non-canonical. No gate, canon, ledger or manuscript file is touched.

Scripts: `scripts/audit_exact_cutoff.py` (Stage A), `scripts/audit_kinetic_sign_momentum.py` (Stage B),
`scripts/audit_shape_running.py` (Stage C). Logs: `results/audit_*_runN_output.txt`.

## Stage A: does the exact flat homogeneous spectral action have a tree vacuum at all?

Assumptions. Flat Euclidean R^4, constant finite Dirac operator D_F, cutoff density f >= 0 with
convergent moments f_0 = f(0), f_2 = int f, f_4 = int v f. Momentum integration gives the exact
action density (Lambda^4/4 pi^2) sum_i F(lambda_i/Lambda^2) with lambda_i the eigenvalues of
D_F^2 and F(s) = int_s^inf (v-s) f(v) dv. The a_2/a_4 truncation is the Taylor polynomial
F(0) + F'(0) s + F''(0) s^2/2, which reproduces V = c_4 Tr D_F^4 - c_2 Tr D_F^2 with
c_2 = 4 f_2 Lambda^2/(16 pi^2), c_4 = 2 f_0/(16 pi^2).

Mathematical checks (must all PASS).
- A1: F' = -int_s^inf f <= 0 and F'' = f for f = v^n e^{-v}, n = 0..3, and for the sharp cutoff.
- A2: Taylor data F(0) = f_4, F'(0) = -f_2, F''(0) = f_0; the truncated polynomial's stationary
  point is s* = f_2/f_0, and c_2/(2 c_4) = (f_2/f_0) Lambda^2 exactly. Hence every tree-level
  stationary value used on 2026-09-21 (u = c_2/(2 c_4), r^4 = c_2/(2 c_4)) sits at
  D_F^2 ~ (f_2/f_0) Lambda^2, i.e. at the cutoff.
- A3: along every ray D_F -> t D_F, the exact density is non-increasing in t, strictly
  decreasing when D_F != 0 and f > 0 near zero; checked symbolically for the 32x32
  correlated-image operator at rank-one, rank-two and Higgs+Majorana sample points.
- A4: the truncated polynomial along the same rays has a minimum at finite t where the exact
  density is still strictly decreasing; the truncation error at the claimed minimum is
  computed (INFORMATIVE numbers).
- A5: the shape-slope sign theorem of `VACUUM_PRIORITIES_2026-09-21.md` section 4 is
  re-derived independently (fixed z, q = y^2, derivative at q = 0 is -4 z sum_j lambda_j
  int_0^{lambda_j z^2} f). Also confirm the eigenvalues of H(X)^dagger H(X) are
  x^4, x^2 y^2, x^2 y^2, y^4 using the composite map.

Expected physical reading (declared before the run). If A1-A4 pass: the exact homogeneous
flat-space action has no nonzero stationary point for any seed or field content; the
tree-level "vacuum selection" verdicts B1/B2 (correlated), A2 (general seed) and P2
(twist) describe a truncation artefact evaluated at the cutoff and cannot decide vacuum
selection either way. This does not restore a desired vacuum; it moves the question to the
renormalisation-group-improved potential with spectral boundary conditions. A5 passing
means the shape preference of the exact action at fixed z is confirmed, but z itself is not
held fixed by anything in the exact action.

## Stage B: heat-kernel-independent check of the twisted kinetic signs

Assumptions. Flat R^4, Hermitian Euclidean gammas, f(v) = e^{-v}, Lambda = 1, massless
background, plane-wave perturbation sigma(x) = cos(k x) with amplitude epsilon. Second-order
Dyson expansion of Tr exp(-D^2) (or Tr exp(-D^dagger D)) in epsilon; Gaussian momentum
integrals done exactly; extract the coefficient of epsilon^2 k^2.

Three operators:
- P-type: D = -i gamma.d + gamma_5 epsilon sigma (ordinary finite fluctuation).
- S-type: D = -i gamma.d + epsilon sigma (Hermitian S, the twisted relative direction).
- Sigma-type: D = -i gamma.d + i epsilon sigma, action Tr f(D^dagger D) (anti-Hermitian S).

Predictions from the 2026-09-21 heat-kernel derivation (a_4 two-derivative term
2 tr(dP)^2 - 2 tr(dS)^2 over 16 pi^2, with <(d cos kx)^2> = k^2/2):
- B1 (MATH): P-type coefficient of epsilon^2 k^2 = +1/(16 pi^2).
- B2 (MATH): S-type coefficient = -1/(16 pi^2). PASS means the negative kinetic sign of
  `TWISTED_EXTENSION_2026-09-21.md` is confirmed by an independent method including
  normalisation; FAIL means that derivation is wrong.
- B3 (MATH): Sigma-type coefficient = +1/(16 pi^2) under Tr f(D^dagger D).
- B4 (INFORMATIVE): the exact S-type form factor as a function of k is bounded; report its
  values at k = 0, 1, 3, 10 to show the negative gradient term is a small-k statement.

Physical reading declared in advance. B2 PASS confirms P1 of the twist note as a
mathematical fact about the Hermitian-S slice with the chosen action. B3 PASS shows the
sign is fixed by the reality prescription of S (Hermitian vs anti-Hermitian), which the
primary literature ties to rho-selfadjointness with respect to an indefinite form, not to
ordinary selfadjointness; the physical sector therefore remains unresolved, and P1 is
"confirmed within the tested slice", not a theorem about the extension.

## Stage C: leading-log one-loop sign of the shape-selecting coupling (candidate test)

Candidate. "Renormalisation-group improvement with spectral boundary conditions": the tree
potential is only a boundary condition at Lambda; the shape of the Majorana condensate at
m_R << Lambda is decided by the running restricted quartics. Independent motivation: it is
the standard use of the spectral action (Chamseddine-Connes; CCvS 2015) and it is forced
by Stage A. Hypothesis changed: the field space for loops is the linear symmetric field
H in Sym^2(C^8) with canonical kinetic term (the composite constraint is not protected),
and the tree spectral potential is used at Lambda only.

Restricted potential on composite backgrounds X = x e_4 e_0^T + y e_1 e_1^T, z = x^2 + y^2,
d = x^2 y^2: every quartic invariant restricts to a combination of z^4, z^2 d, d^2, so
V|cone = alpha z^4 + eta z^2 d + kappa d^2. Rank one (d = 0) is a local minimum at fixed z
iff eta > 0. Tree boundary from lambda tr[(H^dagger H)^2] = lambda (z^2 - 2d)^2:
alpha = lambda, eta = -4 lambda, kappa = 4 lambda. One-loop running of the restriction:
d(V|cone)/d ln mu = (1/32 pi^2) Str M^4|cone with
Str M^4 = sum_scalars m^4 + 3 sum_vectors m^4 - 2 sum_Weyl m^4.

Spectral boundary values derived in the script from a_4 with explicit 32-dimensional
generators, three families, family Majorana matrix R with a = tr R^dagger R,
b = tr (R^dagger R)^2, rho = b/a^2 in [1/3, 1]: g_4^2 = g_L^2 = g_R^2 = 6 pi^2/(f_0 C),
C = tr_32(T^a T^a) summed over particle and antiparticle actions (expected 12 for three
families, giving g^2 = pi^2/(2 f_0)); canonical H_c with H = kappa_c H_c,
kappa_c^2 = 4 pi^2/(f_0 a); lambda = 8 g^2 rho; fermion loop weight 64 g^4 rho.

Mathematical checks (must PASS).
- C1: vector mass matrix M^2_ab = 2 g_a g_b Re tr[(T_a H + H T_a^T)^dagger (T_b H + H T_b^T)]
  reproduces at unit rank one the spectrum g_4^2 (x6), g_R^2 (x2), 3 g_4^2 + 2 g_R^2 (x1),
  0 (x12), and the polynomial 3 L z^4 - 8 L z^2 d + 16 (g_4^2 + g_R^2)^2 d^2 for tr M_V^4
  with L = 5 g_4^4 + 4 g_4^2 g_R^2 + 2 g_R^4 at all sample shapes.
- C2: the scalar mass matrix G^{-1} Hess of lambda tr[(H^dagger H)^2] on the 72 real
  canonical coordinates (Frobenius metric weights 1 diagonal, 2 off-diagonal) gives
  tr[(M_S^2)^2] that fits A z^4 + B_S z^2 d + C d^2 exactly on 3 shapes and reproduces 3 more.
- C3: fermion loop -2 tr[(H^dagger H)^2] gives z^2 d coefficient +8 (per unit y^4).
- C4: C = 12 and unified g_4 = g_L = g_R at Lambda for this representation.

Decisive physical criterion.
- C5: b_tot(rho) := B_V + 64 rho B_F + 64 rho^2 B_S with B_V = -264 (from C1 with
  g_4 = g_R), B_F = +8. PASS if b_tot(1) < 0 (eta increases towards the infrared for a
  hierarchical family matrix, the seesaw-realistic case); FAIL if b_tot(1) >= 0. Report
  b_tot at rho = 1, 1/2, 1/3.
- C6 (INFORMATIVE): the leading-log scale ratio needed for eta to cross zero,
  ln(Lambda/m_R) = 4 lambda(Lambda) 32 pi^2 / (|b_tot| g^4) at g^2 = 0.28, and whether it is
  below 30. This is not a running solution; the quartic self-coupling runs fast at these
  boundary values and a coupled solution is NOT REACHED here.

Stopping rules. If C5 FAILS at rho = 1, the candidate fails at leading log for the
spectral boundary and the note records what boundary change would be needed. If C5 PASSES,
the later obligations (coupled running of all invariants, mass-term tuning, Higgs sector,
thresholds) are recorded as NOT REACHED. No parameter is fitted in Stage C.

(Results follow below; nothing above this line was edited after the run.)

## Results (appended after the runs; nothing above the marker was edited)

Frozen prefix sha256: `7f6d8d89d0a480422d0586ede85f4f21492c29e3e8b6f8eb9ebc01753c62e620` (printed by all three scripts).
Runtime: Python 3.12.14, SymPy 1.14.0, NumPy 2.5.3 from `scripts/_deps`, foreground, cwd `scripts/`.

### Stage A: `audit_exact_cutoff.py`, run 1, 27/27 checks PASS
Log `results/audit_exact_cutoff_run1_output.txt`; record `results/audit_exact_cutoff.json`; source sha256 `f59e4f4a9d9eab5bbfed5e42298b5330a6bc110a623e2a668183d37b635f917a`.
- A1 PASS (n = 0..3, sharp cutoff, momentum normalisation pi^2 Lambda^4 F).
- A2 PASS: c_2/(2 c_4) = (f_2/f_0) Lambda^2. Truncation stationary point s* = 1.000 (exp), 0.886 (gauss), 0.500 (rational);
  exact F is still decreasing there (slopes -0.368, -0.186, -0.222); at 2 s* exact vs truncated = (0.135, 1.000), (0.0025, 0.500), (0.250, 0.500).
- A3 PASS: exact ray density strictly decreasing for rank-one, rank-two and Higgs+Majorana samples of the 32x32 correlated-image operator.
- A4: the truncated polynomial has an interior minimum at t^2 lambda_max = 1.00, 1.00, 1.86 where the exact slope is -1.47, -5.89, -67.0; at t = 3 exact vs truncated = (30.0, 95), (24.0, 284), (0.066, 1.79e6).
- A5 PASS: eigenvalues of H(X)^dagger H(X) are x^4, x^2 y^2 (x2), y^4, 0 (x4); shape-slope identity and negativity for exp and sharp cutoffs.
Declared reading applies: no nonzero tree stationary point exists in the exact homogeneous flat action; the 2026-09-21 tree-level vacuum verdicts are truncation artefacts at the cutoff.

### Stage B: `audit_kinetic_sign_momentum.py`, run 3, 9/9 checks PASS
Run 1 (`..._run1_output.txt`, source `..._run1_source.py.txt`): script defect, the k^2 coefficient was read from an unexpanded quotient and returned 0; no physics computed. Run 2 (`..._run2_*`): P and S checks passed, then the informative form-factor line failed because the momentum symbol was not substituted before numerical evaluation. Run 3: complete. Source sha256 recorded in `results/audit_kinetic_sign_momentum.json`.
- B1 PASS: P-type epsilon^2 k^2 coefficient x 16 pi^2 = +1; k^0 = -2 (matches a_2).
- B2 PASS: S-type (Hermitian) = -1; k^0 = +6 (matches a_2: 12 tr S^2 x 1/2).
- B3 PASS: Sigma-type (anti-Hermitian S under Tr f(D^dagger D)) = +1; k^0 = -2.
- B4: S-type exact form factor x 16 pi^2 at k = 0, 1, 3, 10: 8.00, 7.09, 3.71, 2.12 (bounded, decreasing).
Declared reading applies: P1 of the twist note is confirmed within the Hermitian slice; the sign is fixed by the reality prescription of S.

### Stage C: `audit_shape_running.py`, run 2, 9 mathematical checks PASS, physical C5 PASS
Run 1 (`..._run1_output.txt`, source `..._run1_source.py.txt`): script defect, a finite-difference Hessian check at relative tolerance 1e-5 with step 1e-3 failed because the quartic's fourth-derivative term is of the same size; replaced by the exact five-point second derivative of a quartic (tolerance 1e-8). No physics changed. Source sha256 `17d59b90571c39df00e82a151a92be53bab61d1e04a3c8693e07853eb0652719`.
- C1 PASS: unit rank-one vector spectrum {0 x9, g_4^2 x6, g_R^2 x2, 3 g_4^2 + 2 g_R^2 x1}; 3 tr M_V^4 = 99 z^4 - 264 z^2 d + 192 d^2 at g_4 = g_R = 1 (residual 3e-16), reproducing the 2026-09-21 polynomial.
- C2 PASS: scalar loop tr[(G^{-1} Hess)^2] = lambda^2 (96 z^4 - 336 z^2 d + 336 d^2), exact on six shapes (residual 4e-16).
- C3 PASS: fermion loop -2 z^4 + 8 z^2 d - 8 d^2.
- C4 PASS: C = 12 for SU(4) and SU(2)_R with three families, hence g_4 = g_L = g_R at Lambda and g^2 = pi^2/(2 f_0); Clifford trace tr(E^2) = -2 F F verified.
- C5 PASS: b_tot(rho) = -264 + 512 rho - 21504 rho^2 = -21256 (rho = 1), -5384 (1/2), -2483 (1/3). The coefficient of z^2 d in Str M^4 is negative for every rho, so eta runs positive towards the infrared at leading log.
- C6 (INFORMATIVE): leading-log crossing ln(Lambda/m_R) = 1.70 (rho = 1), 3.35 (1/2), 4.85 (1/3) at g^2 = 0.28. Needed B_S < -3.875; found -336.
Caveats recorded in `CANDIDATES_2026-09-22.md`: leading log only, lambda(Lambda) = 8 g^2 rho is large and the 72-component field gives a large-N loop factor, other quartic invariants enter at two loops, mass-term tuning untouched, Higgs sector NOT REACHED.

## Erratum (30 October 2026, spectral-action audit; not part of the original record)

Source: `notes/spectral_action_audit_2026-10-30/NOTE.md` §3 (finding F-1), confirmed by a verifier.
No verdict, label or grade changes. Appended below everything else; the bytes above are unchanged.

- **"Strictly decreasing" (F-1).** A3's "strictly decreasing when D_F != 0 and f > 0 near zero" (l.24–25) and the
  expected reading's "no nonzero stationary point for any seed or field content" (l.35–36) need two qualifiers:
  f ≥ 0, and some nonzero eigenvalue of t²D_F²/Λ² below the upper end of f's support. Since F′(s) = −∫_s^∞ f, a
  compactly supported cutoff (the sharp one included) leaves the density constant once every nonzero eigenvalue is
  past its support, with degenerate stationary points there; and for a sign-changing f, stationary points below
  the cutoff are possible.
  - Every use in the record is for f ≥ 0. The restatement (`prop:notree`), the lock paper and the record split state
    it correctly; Reading A's statement is corrected in the audit note's §7.1.
