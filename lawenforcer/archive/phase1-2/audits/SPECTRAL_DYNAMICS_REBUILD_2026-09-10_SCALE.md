# Metric-ray isospectrality and the joint scale equations

10 September 2026. New analytic companion to the [conditional compact benchmark](<<repo>/audits/SPECTRAL_DYNAMICS_REBUILD_2026-09-10_RADION.md>). No historical action, operator or result is changed. This note separates a fibre isometry from a physical scale, then gives necessary and sufficient local Hessian conditions within a declared two-variable potential. It does not supply a physical compactification, chiral domain, quantum completion or vacuum.

## 1. The original metric ray does not dilate the fibre geometry

For a point q of the original Lorentz-metric fibre and tangent variations h,k,

    G_lambda,q(h,k)=tr(q^-1 h q^-1 k)
                     +lambda tr(q^-1 h) tr(q^-1 k).

The constant ray map Phi_u(q)=e^u q has differential h -> e^u h. Therefore

    Phi_u^* G_lambda=G_lambda.                            (1)

With a reference density used only to write q=e^u qhat and fix |det qhat|, the split is

    G_lambda=4(1+4lambda) du^2+G_shape.                   (2)

Thus u translates an intrinsic product direction. It does not rescale intrinsic distances. At lambda=-1/2 the coefficient is -4; this records the fibre signature, not a ghost diagnosis for an as-yet unspecified physical scalar. The distinction and its restrictions are established in [the common-deformation audit, lines 34–68](<<repo>/audits/METRIC_BUNDLE_COMMON_DEFORMATION_2026-09-10.md:34>). The [foundation contract, rows F1-G, F1-L and S0-KREIN through S3-LOR](<<repo>/canon/FOUNDATION_CONTRACT_v94.md>) retains the operator, positive topology, domain and trace as additional physical data.

Here is the precise conditional spectral consequence. Suppose a spin lift and a Hilbert realization have been supplied, and a family of physical operators transports all geometric, gauge, scalar and domain data by this isometry. Let U_u be the resulting unitary identification of Hilbert spaces. Require

    Dom(D_u)=U_u Dom(D_0),
    D_u=U_u D_0 U_u^-1,
    P_u=U_u P_0 U_u^-1,                                 (3)

where P is the supplied positive spectral operator, for example D^2. For any functional calculus for which the trace exists,

    Tr f(P_u/Lambda^2)=Tr f(P_0/Lambda^2).                (4)

The same applies to a determinant or relative trace if its reference, subtraction and normalization transport equivariantly. This follows from unitary functional calculus and trace invariance; no heat expansion is needed. A fixed cutoff Lambda and fixed ordinary profile f do not break (4).

Several qualifications are essential. On the original noncompact indefinite fibre there is no established absolute trace to which (4) can simply be applied: two divergent traces do not define a finite potential. Moving one point q along the ray is also not, by itself, a family of physical Dirac operators. An x-dependent u(x) may change horizontal data and create derivative terms. If q is the physical section g, its change affects the spacetime metric and must be analyzed as such. Equation (1) is not a theorem of conformal invariance for the completed spacetime action. A kinetic term can coexist with a constant-shift symmetry; the isometry alone does not supply either that term or a propagating field.

To obtain a nonconstant spectral potential along a proposed size direction, some actual operator data must change beyond the transported family (3). Possibilities include a genuine homothety G_R=R^2 G_0; non-transported boundaries or localization profiles; additional background sections, masses or connection data; or a physically justified non-equivariant measure. These are distinct physical inputs to be specified and tested. Calling the ray coordinate a radius does not provide them.

## 2. A genuine scale with a fixed spectral cutoff

For a genuine internal homothety and an appropriately identified spinor bundle, an operator may instead have the form

    D_R,w=R^-1 [D_0+z Phi],       z=wR.                 (5)

Its squared internal operator then scales as R^-2 L(z). This is a conditional model form, not an assertion about the original fibre ray. In a product with an external four-dimensional space, integrating external momenta per unit fixed external volume leads dimensionally to

    U(R,z)=R^-4 F(s,z),           s=Lambda R,             (6)

when the profile and other dimensionless data are held fixed. Fixed dimensionful masses or further scales add arguments such as mR. In particular, a fixed Lambda prevents replacing F(s,z) by a function of z alone without an actual limiting argument or matching prescription.

Set t=log(mu R), with mu fixed. At a joint stationary point of (6),

    s F_s=4F,                    F_z=0.                 (7)

The Hessian in (t,z) is then

    H=R^-4 [[s^2 F_ss-3s F_s, s F_sz],
             [s F_sz,             F_zz]].              (8)

These are the equations for the complete fixed-profile function. Subtracting its power terms changes the problem unless the subtraction follows from a specified renormalization or physical matching prescription. Keeping an asymptotic term outside its controlled regime does not establish a stationary point of (6).

All stability interpretations here require a fixed physical frame and a positive physical scalar kinetic matrix. For a nongravitational theory this means the fixed external metric. With dynamical gravity and a field-dependent Jordan coefficient F_grav, the relevant two-derivative constant-field potential is proportional to V_J/F_grav^2. The formulas apply to that Einstein potential after its actual scale dependence has been derived. They cannot be imposed on V_J while discarding the simultaneous metric equation. The [radion companion, sections 4–7](<<repo>/audits/SPECTRAL_DYNAMICS_REBUILD_2026-09-10_RADION.md>) treats this distinction explicitly.

## 3. Classical scale invariance cannot select an isolated finite radius

If there are no fixed dimensionful scales in the chosen physical potential and w is the only mass-dimension-one scalar, dimensional analysis gives

    U(R,z)=R^-4 F_0(z).

The two independent stationary equations are

    F_0(z)=0,                    F_0'(z)=0.             (9)

At a solution, H_tt=H_tz=0. The radius direction is flat; it cannot be a strict isolated minimum. If F_0 is nonzero at a shape extremum, its radial force remains nonzero. This is the elementary scaling obstruction to determining an absolute scale from a homogeneous classical potential. It leaves open anomalous running, fixed scales, boundary conditions and additional interactions.

## 4. One-loop logarithms: simultaneous extremum and stability

In a low-energy regime where a single-log approximation has actually been derived, hold the renormalized couplings at a fixed mu and write

    U(R,z)=R^-4 [A(z)+B(z)t],       t=log(mu R).         (10)

Terms beyond this form, including running resummations, power corrections and higher logarithms, require their own derivatives. Define C=A+Bt. Direct differentiation gives

    U_t=R^-4 (B-4C),
    U_z=R^-4 (A'+tB').

Thus a joint stationary point obeys

    A+Bt=B/4,                    A'+tB'=0.             (11)

For B nonzero, the first equation fixes

    t*=1/4-A/B,

and the remaining equation is equivalently

    d/dz [A/B+(1/4) log|B|]=0.                          (12)

At that point the exact Hessian of the truncation (10) is

    H_(t,z)=R^-4 [[-4B, B'],
                  [ B', A''+tB'']].                   (13)

Positive-definite quadratic stability, after removing gauge directions and with positive kinetic norm, is therefore equivalent to

    B<0,
    A''+tB''+(B')^2/(4B)>0.                            (14)

These conditions are sufficient for a strict local minimum; a degenerate shape minimum requires higher-order analysis. The second line is the Schur complement after the radius is allowed to relax. It is stronger than positive scalar curvature at fixed radius. For several physical shape variables z^a it becomes

    Hess(A)+t Hess(B)+(grad B)(grad B)^T/(4B) > 0,

as a matrix on the remaining physical shape directions. The coordinate change between (R,w) and (t,z) is invertible for R>0, so the inertia at a stationary point is unchanged. Physical masses still require the generalized eigenvalue problem H v=m^2 K v with the actual positive kinetic matrix K.

If B=0 at a stationary point, A=0. The radial Hessian vanishes. Nonzero B' gives a saddle through the mixed entry; B'=0 leaves at least a flat radial direction at this order. No strict minimum results from that case. At a strict minimum of (10), U*=B/(4R^4)<0 in its specified additive-energy convention. This does not fix the cosmological constant or establish a gravitational vacuum.

The old parametrization U=R^-4(C_old-D_old log(R/R_0)) is recovered with constant B=-D_old. Positive radial curvature then requires D_old>0 and gives H_tt=4D_old/R^4. It does not decide a simultaneous Pati–Salam scalar extremum unless the actual z dependence and mixed Hessian are included.

## 5. What a supertrace sign establishes

For a finite set of ordinary flat four-dimensional Gaussian fields, suppose

    m_i^2=c_i(z)/R^2,

and the chosen renormalized one-loop expression is

    U_1=(1/(64 pi^2)) sum_i (-1)^F_i n_i m_i^4
                       [log(m_i^2/mu^2)-k_i].

Here n_i and the ghost treatment must count the actual fluctuation complex consistently. Substitution yields

    A_1=(1/(64 pi^2)) Str[c_i^2(log c_i-k_i)],
    B_1=-(1/(32 pi^2)) Str(c_i^2).                      (15)

In this specific truncation, positive Str(m_i^4) is necessary for a strict radius minimum. It is not sufficient: equations (11) and the shape Schur complement (14) must also hold. Massless thresholds and infrared singularities require a controlled treatment before applying derivatives. A full compact tower cannot be assigned a naive divergent supertrace of masses; its logarithmic coefficient must be obtained from the actual regularized operator, complete multiplicities and domain, including relevant curvature and boundary terms.

The positive classical spectral trace Tr f and the signed Gaussian logarithmic determinant are different functionals. Their signs and spectra cannot be interchanged. The standard heat-kernel treatment of one-loop determinants and local ultraviolet terms is reviewed by [Vassilevich, sections 1 and 2](https://arxiv.org/html/hep-th/0306138v3); equation (15) follows here simply by substituting m_i^2=c_i/R^2 in the displayed finite-field expression.

## 6. A bare regulated fermion determinant does not rescue the monotone benchmark

For a positive spectral operator P_R, the modulus of a Dirac fermion determinant gives the Euclidean contribution

    Gamma_F=-(1/2) Tr log P_R.

With a common fixed positive proper-time regulator epsilon and a fixed, R-independent reference normalization, its regulated expression is

    Gamma_F,epsilon=(1/2) integral_epsilon^infinity
                              ds/s Tr exp(-s P_R),      (16)

up to that reference term. Assume infrared convergence, or retain an explicit common infrared regulator. If on a fixed Hilbert-space identification

    P_R=P_fixed+R^-2 L,                L>=0,

then differentiating the heat trace by the trace version of Duhamel's formula gives

    d_R Tr exp(-sP_R)=2s R^-3 Tr[L exp(-sP_R)] >= 0.     (17)

The trace of the product of the two positive operators is nonnegative whenever it exists; commutativity is unnecessary. Equations (16)–(17) imply a nonnegative bare regulated radius derivative, strictly positive when a nonzero L sector contributes. Such a term cannot cancel the strictly positive radius derivative of the heat spectral benchmark. An arbitrary Dirac mass matrix need not give this operator form: cross terms must be checked, as they are removed by the specified grading in the companion product operator.

For a smooth nonincreasing profile f, the same trace argument yields

    d_R Tr f(P_R/Lambda^2)
      =Tr[f'(P_R/Lambda^2) P_R']/Lambda^2 >= 0,           (18)

under the required differentiability and trace bounds. Positivity of f alone is not the monotonicity hypothesis. Plateaus can remove strictness. The benchmark's heat profile has strict derivative because its internal nonzero modes have positive weight.

This is an undivided internal trace, per unit fixed external four-volume. It is the normalization of the new X4 times internal-S3 benchmark. Dividing by an R-dependent internal volume would change the functional and introduce another derivative; (17) would no longer establish the sign of that redefined density. No interpretation as the physical three-dimensional spatial universe is used.

Removing the ultraviolet regulator generally requires R-dependent local subtractions and physical matching. Their derivatives can change the monotonicity of the renormalized potential. Therefore this is not a universal theorem against fermion-loop stabilization. Nor can the same fermion determinant be added a second time if the proposed spectral action is itself its induced effective action. A consistent rebuild must identify which degrees of freedom have already been integrated out and derive the remaining matching prescription.

## 7. Finite local matching is an input only when it has not been fixed

In (10), an allowed but unspecified local term c/R^4 shifts A to A+c. With constant B, it shifts t* by -c/B and therefore changes a putative hierarchy exponentially. This is a concrete sensitivity of an incompletely matched action.

It does not mean c can be varied while holding a completely specified microscopic functional fixed. Once the operator, profile, domain, trace and subtraction or physical renormalization conditions determine c, it is a computed coefficient of that model. A compensating renormalization-scheme change does not change observables. Varying a finite coefficient while leaving all other matching data fixed changes the model. Conversely, a classical finite spectral trace alone does not automatically supply the ultraviolet matching for every additional quantum determinant.

For a successful scale-and-breaking calculation the missing object is consequently specific: a completed physical potential, in the correct gravitational frame, whose allowed R and z derivatives are fixed and whose joint stationary point has positive physical kinetic norm and Hessian. Equations (7)–(8) test an exact finite-cutoff model; equations (11)–(15) test a derived logarithmic regime. Neither calculation can be replaced by naming the metric-ray coordinate a scale, importing an old constant determinant, or treating a radius-only extremum as a stable joint vacuum.
