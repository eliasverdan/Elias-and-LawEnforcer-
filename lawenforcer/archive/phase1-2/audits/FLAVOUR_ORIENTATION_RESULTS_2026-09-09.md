# Dynamically selected competing flavour orientations

9 September 2026. A new successor-action branch using the same existing junction bridge and two short-far Hermitian coefficient fields. No measured mass or angle is an input. Earlier actions, registrations, calculations and papers are preserved.

**Result:** the original minimal candidate has an exact fermion-determinant alignment obstruction. A different symmetry assignment and different far-field rank branch admit a stable misaligned angular vacuum without supplying its angle. There is an analytic global-interior existence theorem on the fixed rank/radius orbits, an exact full-graph fermion determinant, and a numerical eight-real-direction angular Hessian with seven positive directions and one residual symmetry zero.

**Scope:** this selects an orientation in a specified reduced flavour model. It is not the full 312-scalar quantum vacuum, an anomaly-free quantum protection theorem, or a physical second-mass calculation. The alternative changes the action assumptions; it is not a discovery that the unchanged original action already works.

## 1. What the original three-field candidate actually selects

The [independent exact determinant calculation](FLAVOUR_ORIENTATION_DETERMINANT_2026-09-09.md) strengthens the earlier weak-seed warning. Write the two far occupied overlaps with the rank-one seed as x,z. At finite positive exponential kinetic shifts and arbitrary right bridge strength, the one-charged-sector Gaussian determinant ratio is

    R(p;x,z) = 1 + g_R^2 Z(p;x) F(p;z),
    Z=z0-x dz,   F=f0-z df,
    df>0, dz>=0, dz>0 away from the isolated reflection zero.

The angular energy, relative to x=z=0, is the integral of p^3 log[R(p;0,0)/R(p;x,z)]/(4 pi^2). Its two partial derivatives are strictly positive. Hence the old positive rank-one far backgrounds select x=z=0 and switch off the mass-generating tensor. This conclusion retains the full graph tower and is not an expansion in the bridge. Interacting higher loops remain outside it.

Simply keeping more powers of the original bridge therefore cannot provide the missing selection. Nor does adding one Hermitian matrix on each side at J solve the general renormalizable independent-family problem: its fixed-spectrum potential is bilinear on two probability simplices. Additional local noncommuting frames on both sides at J would also allow a local mass shortcut. These obstructions are reviewed in [the symmetry audit](FLAVOUR_ORIENTATION_COMPETITION_REVIEW_2026-09-09.md).

This type of alignment problem has precedent in dynamical flavour potentials; the original reference establishes its own representation-dependent results, not the graph theorem above: [Alonso et al., On The Potential of Minimal Flavour Violation](https://arxiv.org/abs/1103.2915).

## 2. The new three-field branch

All source supports and gauge groups stay as before. The graph is Fs--J--Fl. The change is to the declared global flavour symmetry and scalar potentials.

| Existing field | Support | New selected branch |
|---|---|---|
| One right bridge Y | J | Rank one and nilpotent: Y=s a b†, a†b=0 |
| Phi_A=M_F H_F,Psi_L | Fs | Near a positive rank-two matrix h_A C_A |
| Phi_B=M_F H_F,Psi_R | Fs | Near a positive rank-two matrix h_B C_B |

The other right bridges remain aligned with the same seed; they are still independent existing dynamical fields, not additional selected family directions. All other source fields, both edges and all three geometric vertices remain. The count refers to three independently active flavour matrices, not three total fields or a new global minimality theorem.

Replace independent U(3)_A x U(3)_B by common U(3)_F and a relative chiral U(1):

    psi_A -> U psi_A,       psi_B -> zeta^(-1) U psi_B,
    Y -> zeta U Y U†,       Phi_A,B -> U Phi_A,B U†.

Here A includes Psi_L,Psi_q,Psi_l and B includes Psi_R; Y maps B to A. In the actual high-right from long-right source rows the coefficient is Y†. This common family identification is new structure. No family gauge connection is introduced, and its quantum symmetry implementation is not assumed proved.

The bounded local seed potential

    V_Y = lambda_Y(q-s^2)^2 + kappa_Y(q^2-Tr[(YY†)^2])
          + xi |TrY|^2,          q=Tr(YY†),
    lambda_Y,kappa_Y,xi>0,

has simultaneous zeros precisely at rank-one traceless matrices of norm s. For Y=s a b†, tracelessness means a†b=0 and hence Y^2=0. It selects orthogonal source and image lines without specifying either line. The exact unit-coefficient real Hessian has seven orbit zeros and eleven positive normal directions. Xi has the appropriate mass-squared dimension for canonical dimension-one Y.

## 3. Why local protection is not automatically lost

At Fs the original full Pati-Salam representation argument still forbids a direct local left/right mass from these gauge-singlet coefficient fields.

At J, choose the common basis a=e1,b=e2 only for calculation. The nilpotent seed is s E12. Arbitrary diagonal family phases, compensated by zeta=exp[i(phi_b-phi_a)], leave this seed invariant. A covariant mass entry M_ij then acquires phase

    exp[i(phi_b-phi_a+phi_i-phi_j)].

Only M_ab survives all those phases. Thus every local symmetry-covariant mass function of the sole seed background remains proportional to Y, including higher polynomial covariants. TrY times the identity is allowed as a function but vanishes on this stratum. This argument requires other J backgrounds to preserve the same residual group.

The graph-local prescription remains necessary: importing the actual far matrices into an independent J matching term would bypass it. The common symmetry alone does not imply locality. The full quantum Ward identity also requires a new anomaly/domain audit; the previous independent-family SU(2) protection has not been silently transferred to this different symmetry.

## 4. Local competition using the two far fields

Set C_A=I-u u† and C_B=I-v v† for unit three-family vectors u,v. The rank-two branch is important: each far matrix now has a single kernel line. The fermion determinant wants those lines to be a and b, which are orthogonal.

A bounded renormalizable local scalar completion is

    V_F = sum_i {lambda_i Tr[(Phi_i^2-h_i Phi_i)^2]
                 + eta_i(Tr Phi_i^2-2h_i^2)^2}
          + rho Tr Phi_A^2 Tr Phi_B^2
          - gamma ||[Phi_A,Phi_B]||_F^2,
    lambda_i,eta_i>0,       rho>2 gamma>0.

The inequality ||[A,B]||_F^2 <= 2 Tr(A^2)Tr(B^2) proves boundedness. On the rank-two orbits, with t=|u†v|^2,

    ||[C_A,C_B]||_F^2 = 2t(1-t),
    V_F(t) = constant - 2 gamma h_A^2 h_B^2 t(1-t).

This interaction favours partial noncommutation. Its preference conflicts with the fermion preference t=0. For rank-one far matrices in three families, the larger kernels can accommodate both zero seed overlaps while still allowing noncommuting far matrices; the rank-two choice removes that escape.

The polynomial completion shifts radial equations. Its finite-coupling minimum is near the projectors, not exactly on them. The [local scalar note](FLAVOUR_ORIENTATION_LOCAL_POTENTIAL_2026-09-09.md) gives the canonical Hessian and full 18-coordinate numerical minima, including the coefficients registered below. At those coefficients there are eleven positive normal modes, with smallest curvature about 4.00001x10^-6, and seven common-orbit zeros. The maximum eigenvalue displacement from the projector reference is about 8.89x10^-6. These are numerical local-scalar diagnostics, not interval bounds or a calculation of the scalar and graph terms minimized together.

## 5. Exact global-interior theorem for the angular problem

Use h_A=h_B=1 for the following formulas, or replace gamma by gamma h_A^2 h_B^2. Define

    x=a† C_A a,      z=b† C_B b,      t=|u†v|^2.

The retained graph energy V_f(x,z) is strictly increasing in both x and z. For any fixed t, its minimization over all complex three-family vectors reduces exactly to

    u=cos(r) a+sin(r) b,
    v=sin(s) a+cos(s) b,
    r,s>=0,   r+s=delta=arcsin(sqrt(t)),
    x=sin^2(r),   z=sin^2(s).

This is not an assumed real-plane ansatz. The Fubini-Study triangle inequality gives r+s>=delta for arbitrary complex vectors. A coplanar pair with smaller or equal individual r,s attains equality and lowers any increasing V_f. Thus it contains the complete Pareto frontier of the minimization problem.

For 0<delta<pi/2, the derivative along this frontier is negative at r=0 and positive at r=delta. Every minimizing pair has r,s>0. Let alpha=partial_x V_f(0,0)>0 and beta=partial_z V_f(0,0)>0. Near delta=0, minimized fermion cost is

    [alpha beta/(alpha+beta)] delta^2 + O(delta^4).

The commutator term contributes -2 gamma delta^2+O(delta^4). Therefore

    gamma > alpha beta / [2(alpha+beta)]

guarantees a negative interior trial energy. At t=0 and t=1 the commutator term vanishes and V_f>=0. Compactness then forces every global minimum to have 0<t<1, and the frontier argument gives 0<x,z<1. The mass-generating orientation is selected rather than declared.

For a leading linear graph force the result is even explicit:

    min_(fixed t) [alpha x+beta z]
      = [alpha+beta-sqrt((alpha+beta)^2-4 alpha beta t)]/2.

Its sum with the commutator energy is strictly convex, so the minimum is unique in t under the same inequality. The exact determinant need not be replaced by this linear approximation in the existence proof. [Independent geometry review](FLAVOUR_ORIENTATION_COMPETITION_GEOMETRY_2026-09-09_REVIEW.md).

## 6. Registered full charged-fermion angular witness

The [candidate registration](FLAVOUR_ORIENTATION_CANDIDATE_2026-09-09.json) fixes L0=1, lengths 1/4 and 1, theta=1, zero bulk masses, universal left bridges 0.1, aligned nilpotent right bridges 0.1, h_A=h_B=1 and M_F=100. Other kinetic weights are one. The neutral six-by-six mass/bridge background is zero, with its kinetic block equal to the identity and its fields retained.

The charged Gaussian angular energy is 3 V_up+3 V_down+V_e=7 V_single under those specified identical inputs. These are colour/species multiplicities, not electric-charge-squared factors. The neutral quadratic block without a right bridge is invariant under independent family rotations and contributes no relative angular force. This does not remove neutral scalar fluctuations or assert their full vacuum stationarity.

The local angular coefficient is gamma=10^-6; the bounded completion uses rho=3x10^-6 and lambda_i=eta_i=0.1. These are illustrative singlet action inputs, not values fitted to masses. The earlier one-charged-sector diagnostic and its registration are preserved separately; the seven-copy extension was registered before its numerical minimization.

| Quantity | Numerical value, L0 units |
|---|---:|
| alpha | 1.30632484 x 10^-10 |
| beta | 6.63397035 x 10^-6 |
| Critical gamma | 6.53149556 x 10^-11 |
| Selected mutual kernel overlap t | 0.49996734 |
| Left occupied overlap x | 0.49995750 |
| Right occupied overlap z | 9.69385755 x 10^-11 |
| Energy relative to t=0 | -4.99934686 x 10^-7 |
| Norm of doubly projected C_A Y C_B, unit seed | 4.92286946 x 10^-6 |

The numerical angular gradient is below 2x10^-22. The complete CP2 x CP2 eight-real-direction Hessian includes complex and spectator-family perturbations. It has one residual global-orbit zero and seven positive curvatures; the smallest positive value is approximately 2.61x10^-10. The zero remains a physical symmetry direction; this fixed-Y slice is not a count of all global Goldstones. Coordinate curvatures are not physical scalar pole masses.

An unreduced 24-source determinant with the nilpotent bridge and rank-two far matrices agrees with the analytic single-sector ratio; it retains all interval modes. Two quadrature orders agree. These decimal results and numerical Hessian signs are not interval-certified physical predictions. The global-interior theorem is analytic; the tabulated point is a separately verified stable numerical stationary point.

The small z comes from unequal graph responses: beta/alpha is about 50,800. The cheaper direction moves much more than the stiff direction. It is not an independently inserted tiny angle. Neither z nor the displayed tensor norm is a fermion mass or measured mixing angle.

## 7. Allowed terms, stability and the remaining quantum issue

Common conjugation permits mixed quadratic, cubic and quartic far invariants. On the projector strata they give a general c0+c1 t+c2 t^2. The commutator form is one coefficient choice, not the most general action or a symmetry-fixed prediction of t=1/2.

A useful open sufficient region for an interior minimum with the exact increasing graph force is

    c2>0,   -2c2<c1<-alpha beta/(alpha+beta).

The upper inequality destabilizes t=0. The lower gives a positive derivative at t=1 along the minimized frontier, since its graph contribution is nondecreasing. Directly, the first theorem uses the commutator's vanishing endpoint values. The numerical test adds allowed linear tilts of -gamma,-gamma/2,0,gamma/2,gamma: all five retain positive interior overlaps and stable two-angle Hessians. Their angles vary, as they should.

This demonstrates robustness over a coefficient region. It does not prove that arbitrary allowed terms, UV matching or quantum corrections land in that region. Small mixed coefficients and the relative chiral symmetry require their own technical-naturalness analysis. Local scalar stability and fixed-orbit graph stability have been checked separately; no numerical bound yet controls their full coupled radial shifts and all higher-loop contributions.

The relative U(1) may have mixed anomalies with dynamical gauge fields. A discrete replacement needs actual anomaly and graph-inflow checks; it is not an automatic repair. In the simplified isolated 24-component chiral-carrier diagnostic, the mixed SU(4) and pure discrete tests obstruct the naive choices. This conditional diagnostic is not a complete anomaly calculation for the five-dimensional graph. See the [independent audit](FLAVOUR_ORIENTATION_COMPETITION_REVIEW_2026-09-09.md) and [Hsieh's discrete-anomaly analysis](https://arxiv.org/abs/1808.02881). An anomalous global symmetry's obstruction to gauging and explicit breaking of a Ward identity are distinct issues.

Finally, the previous numerical mass 7.84469x10^-15/L0 belongs to a different rank-one far background and scalar covariance. It must not be assigned to this vacuum. The rank-two fields have new radial normalization, angular vertices and a full mixed scalar Hessian. A nonzero projected tensor shows that the selected orientation enables the communication mechanism; proving its complete nonzero loop coefficient and resulting mass requires a new calculation.

## 8. What this completes and what follows

The missing orientation-selection idea now has a concrete realization: two local far matrices compete with the exact graph-mediated fermion preference, producing a stable misalignment without prescribing an angle. No extra elementary fields or graph vertices are required. The price is an explicit new common-family symmetry assignment, a nilpotent seed branch, rank-two far potentials and a chosen open interaction region.

The next calculation should couple radial relaxation to this angular vacuum and recompute the scalar propagator and mass insertion there, while auditing the protecting quantum symmetry. A complete full-sector vacuum, hierarchy protection, observed mass prediction, interacting regulator and UV completion remain open.

Validate the assembled evidence with `python audits/FLAVOUR_ORIENTATION_VALIDATION_2026-09-09.py`; add `--rerun` to reproduce all four scientific checkers. Their 94 controls comprise 11 exact-determinant controls, 35 local-potential controls, 27 symmetry/geometry review controls and 21 selected-angular-vacuum controls. These are a mixture of exact algebra and numerical checks, not 94 continuum or quantum theorems. The [determinant](FLAVOUR_ORIENTATION_DETERMINANT_2026-09-09_RESULT.json), [local scalar](FLAVOUR_ORIENTATION_LOCAL_POTENTIAL_2026-09-09_RESULT.json), [symmetry review](FLAVOUR_ORIENTATION_COMPETITION_REVIEW_2026-09-09_RESULT.json), and [selected angular vacuum](FLAVOUR_ORIENTATION_SELECTION_2026-09-09_RESULT.json) retain their precise scopes.
