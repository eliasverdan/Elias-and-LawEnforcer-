# Boson, ghost and scalar gravitational traces

7 September 2026. Registered in PHYSICAL_COMPLETION_PASS_REGISTRATION. Gravity is a classical background here; the calculation integrates the declared matter/gauge fluctuations at one loop. It does not add a graviton path integral. The Euclidean convention is L=-F R/2+V+..., on a closed four-dimensional base. Boundary heat terms and determinant phases require separate domains.

This calculation supplies the missing spin-dependent coefficients and exact internal-trace formulas. A newly found gauge-domain mismatch prevents silently applying a massive-vector tower to the old gauge quartet. Section 3 provides an explicit alternative covariant completion and states its additional input. Scalar mass and curvature matrices need not commute; section 5 retains that effect.

## 1. Derive each heat coefficient from its operator

For P=-nabla^2+E_phys on a rank-n bundle with connection curvature Omega, the integrated local coefficients, with the common factor (4pi t)^-2 suppressed, are

a0=n,
a2=n R/6-tr E_phys,
a4=n(5R^2-2Ric^2+2Riem^2)/360
    -R tr E_phys/6+tr E_phys^2/2+tr Omega^2/12.          (1)

The omitted local divergence is n Delta R/30-Delta tr E_phys/6. This is the sign convention E=-E_phys in [Vassilevich's universal formula](https://arxiv.org/pdf/hep-th/0306138), equation 4.28. It integrates to zero for constant internal backgrounds on the declared closed base.

A real scalar with P0=-nabla^2+xi R has n=1, E_phys=xi R and Omega=0. A one-form has Hodge operator P1=-nabla^2 I+Ric, n=4, tr E_phys=R, tr E_phys^2=Ric^2 and tr Omega^2=-Riem^2. The latter minus sign follows by tracing two antisymmetric curvature generators. Applying (1) gives the following table. Each row is the heat combination inside Gamma=-1/2 integral dt/t K; negative entries represent ghost subtraction, not negative physical multiplicity.

| Operator/complex | a0 | coefficient b in a2=b R | a4, modulo integrated divergences |
|---|---:|---:|---|
| Real scalar, xi | 1 | 1/6-xi | C^2/120-E_GB/360+(xi-1/6)^2 R^2/2 |
| Hodge one-form | 4 | -1/3 | (-40R^2+172Ric^2-22Riem^2)/360 |
| Maxwell plus complex ghost, P1-2P0 | 2 | -2/3 | C^2/10-31E_GB/180 |
| Massive Stueckelberg vector, P1+P0-2P0 | 3 | -1/2 | 13C^2/120-7E_GB/40+R^2/72 |
| Four-component Dirac square before its negative statistics sign | 4 | -1/3 | (-18C^2+11E_GB)/360 |

Here P0 in gauge complexes is minimally coupled, xi=0. The massive row equals the Maxwell row plus one minimal scalar. In particular, it is not three scalar heat kernels, and not a Dirac heat kernel multiplied by its flat degrees of freedom. The checker independently verifies the curvature contractions and Weyl/Euler conversion with rational arithmetic.

## 2. The domain and zero modes determine which gauge row applies

Suppose a closed internal gauge complex d:H0->H1 exists, with A0=d^dagger d and A1=dd^dagger. Their positive spectra agree by mapping an eigenvector u to du/sqrt(lambda). Thus

K_A1(t)-K_A0(t)=h1-h0=-index(d).

The minimally covariantized vector, fifth component and ghost have the exact heat combination

K_gauge(t) = K_X,1(t) K_A0(t)+K_X,0(t) K_A1(t)
            -2K_X,0(t)K_A0(t)
 = [K_X,1(t)-K_X,0(t)]K_A0(t)-index(d)K_X,0(t).          (2)

If the index is constant along the Wilson family, its last term cancels in the relative trace. Then the relative gauge trace uses the massive-vector row. Zero modes have not been discarded: at a massless threshold a Stueckelberg vector decomposes into a Maxwell field and a physical scalar. Removing that scalar changes the theory. If the kernel/cokernel content or domain changes, retain the corresponding residual terms and gauge volumes.

The new VARYING_BACKGROUND_RESIDUE construction finds that the old lattice gauge complex does not satisfy the needed identification: at ns=2,nl=3 the transverse physical space has dimension 57, while the ghost and link spaces each have dimension 47. The transverse parameterization has 61 coordinates, but only four lie in the kernel of its field map. Ten of the fourteen previously released coordinates are actual field directions. Consequently the existing ghost/link d does not identify the transverse operator with A0 in (2). This count is stable under mesh changes in that construction; it is a boundary-domain mismatch.

The old normalization of all fourteen penalty coordinates defines a possible Gaussian insertion, but is not automatically the intrinsic measure of these physical fields. The new quotient construction integrates only the genuine null coordinates and retains the physical Gram factors. Its exact measure calculation is in the residue note. A flat 3R_T/2 character by itself therefore does not fix the curved gauge complex or its gravitational trace.

## 3. An explicit minimally covariantized tower completion

There is a concrete four-dimensional local EFT completion for any positive transverse operator A_T with its full normalized spectral trace. In its eigenbasis A_T u_n=m_n^2 u_n, give each mode a vector A_mu,n and a Stueckelberg scalar pi_n, with quadratic action

S_n=integral sqrt(g) [F_mu,nu,n F^mu,nu,n/4
                  +(nabla_mu pi_n-m_n A_mu,n)^2/2].      (3)

Gauge transformations are delta A_mu,n=nabla_mu alpha_n and delta pi_n=m_n alpha_n. Choose G_n=nabla^mu A_mu,n-m_n pi_n, gauge weight 1/(2xi), a fixed L2 gauge-group metric, and its normalized gauge-fixing Gaussian. At xi=1 the vector and scalar squares are P1+m_n^2 and P0+m_n^2; the complex ghost is P0+m_n^2. Direct Gaussian integration gives the massive row of section 1, with a common regulator and all zero-mode factors retained.

This supplies the partners missing from (2) if adopted as a successor. In the graph representation m=A_T^(1/2) is generally nonlocal in the internal coordinate, so (3) is a local four-dimensional KK EFT, not a proved local five-dimensional parent. Its gauge parameter space is the full transverse space; that is an enlargement relative to the old ghost domain. Non-Abelian interactions and the physical graph/domain match must be supplied separately. The old frozen model is not reclassified by this construction.

For the current continuum transverse form this spectral identification can be proved directly. Work at fixed positive edge lengths and PSD rank stratum, with K_g=0 as in the actual gauge Card, and use weighted outward conormal flux E. As a reference, put Neumann conditions E=0 at every junction end while retaining the actual far caps. Their theta-dependent long rotations are unitarily equivalent because the long bulk operator is scalar, so the reference cap spectra are theta-independent. Let W(z) be their Neumann-to-Dirichlet map and Gamma(z) the solution map from junction flux. The second-order Green identity gives W'(z)=Gamma(z)^dagger Gamma(z). If V is an orthonormal frame for ker(j^dagger), the full boundary equation is V^dagger(gamma u+ZE)=0 with E in Ran V. Put F(z)=V^dagger[W(z)+Z]V. Solving the forced cap equation gives

(A_T-z)^-1-(A_cap-z)^-1
 =-Gamma_V(z)F(z)^-1 Gamma_V(bar z)^dagger,
Tr(relative resolvent)=-partial_z Delta log det F(z).

At z=-q^2 this F is exactly the positive compression C in OTHER_SECTOR_CONTROL. Therefore

partial_q Delta log det C(q)=2q Tr[(A_T(theta)+q^2)^-1
                                      -(A_T(0)+q^2)^-1].

Its proved high-q decay fixes the integration constant. Thus the full relative spectral logarithm R_T=Tr_internal[log(A_T(theta)+q^2)-log(A_T(0)+q^2)] is the continuum transverse characteristic, with the cap and Hilbert normalization retained. This proof concerns the positive continuum transverse form; it does not identify the old finite quartet or choose its physical measure.

For completion (3), a common positive infrared regulator mu/L gives the exact-in-internal-spectrum coefficients

Delta V_G,mu =3/(16pi^2 L^4) integral_mu^infinity
                   q(q^2-mu^2) R_T(q,theta)dq,
Delta F_G,mu =1/(16pi^2 L^2) integral_mu^infinity q R_T(q,theta)dq,
Delta L_G,curv2 =[13C^2/120-7E_GB/40+R^2/72]
                                      R_T(mu,theta)/(32pi^2). (4)

To derive (4), insert R_T=-integral dt/t exp(-q^2t)Delta K_T in the proper-time action. The radial primitive gives the first formula. The a2 coefficient b=-1/2 gives the second, using L=-F R/2. This explains why simply inserting the flat 3R_T/2 into the earlier fermion Einstein formula is wrong.

The existing continuous gauge bound makes the first two integrals convergent as mu tends to zero. For example the omitted Einstein contribution below mu<=1 is bounded by

mu^2[21+14log(1/mu)]/(16pi^2 L^2),

and the ultraviolet tail from Q>=4 by

28 exp(-2Q)(Q^2/2+Q/2+1/4)/(pi^2 L^2).                 (5)

These are new explicit gravitational tail bounds for the declared completion. Its curvature-squared coefficient still needs the massless-threshold treatment. Equation (4) is not a claim that the old unmatched gauge domain has acquired the required partners.

## 4. Real scalar traces, portal fields and renormalized thresholds

For a real scalar internal operator A_s>=0 with constant nonminimal coefficient xi, define its full relative logarithm R_s as for R_T. Whenever the relative heat data are UV compatible, the same derivation gives

Delta V_s,mu =1/(16pi^2 L^4) integral_mu^infinity
                  q(q^2-mu^2)R_s(q,theta)dq,
Delta F_s,mu =-(1/6-xi)/(8pi^2 L^2)
                         integral_mu^infinity q R_s(q,theta)dq,
Delta L_s,curv2 =[C^2/120-E_GB/360+(xi-1/6)^2R^2/2]
                                      R_s(mu,theta)/(32pi^2). (6)

A complex scalar counts as two real fields. The compact axion is one real field; its radial partner is another. A massless axion or Goldstone retained below the matching scale is not also integrated out in (6). A negative scalar Hessian eigenvalue is a background instability; replacing it by its absolute value would change the calculation.

Ordinary scalar masses depending on the background do not usually obey the Wilson family's UV cancellation. For a constant positive mass-squared eigenvalue x, a specified four-dimensional scalar subtraction gives

V_s,ren=x^2[log(x/mu_R^2)-3/2]/(64pi^2),
F_s,ren=(1/6-xi)x[log(x/mu_R^2)-1]/(16pi^2),
L_s,curv2,ren=a4_s log(x/mu_R^2)/(32pi^2).               (7)

The finite cosmological, Einstein and curvature counterterms must accompany (7). These equations follow by subtracting the first small-t terms of the proper-time integrals; they are not convergent unsubtracted relative Wilson integrals. The scalar potential and nonminimal couplings themselves receive counterterms. For vector loops, specify the continued spin convention and finite subtraction as well; the familiar vector constant 5/6 versus a fixed-four-dimensional heat convention's 3/2 is a finite local matching difference.

For a simple two-radial-field portal with

V= lambda_S(s^2-f^2)^2/4+lambda_T(t^2-F^2)^2/4
   +kappa(s^2-f^2)(t^2-F^2)/4,

the vacuum radial Hessian is [[2lambda_S f^2,kappa fF],
[kappa fF,2lambda_T F^2]]. It is positive definite for lambda_S,lambda_T>0 and kappa^2<4lambda_Slambda_T. Its two eigenvalues, not the unmixed diagonal entries, enter (7). This is an explicit stable portal extension, with supplied couplings. The gauged PQ completion uses these two complex scalar moduli; one angular combination is eaten and the orthogonal compact angle remains. The extra gauge vectors and heavy fermions must be included once with their actual masses.

## 5. Noncommuting scalar mass and curvature matrices

A general constant scalar background has a real symmetric mass matrix Q and nonminimal matrix Xi in

P_s=-nabla^2 I+Q+R Xi.

Even at constant scalar background, Q and Xi need not commute. At first order in curvature, the exact internal coefficient is

R t Tr[(I/6-Xi)exp(-tQ)].

For the R^2 coefficient, put C_s=Xi-I/6. Duhamel expansion and cyclicity of the trace give

t^2 R^2/2 integral_0^1 dv
 Tr[exp(-t(1-v)Q) C_s exp(-tvQ) C_s].                    (8)

The remaining C_Weyl^2/120-E_GB/360 coefficient multiplies Tr exp(-tQ). For Q=diag(x_i), (8)'s integrand integrated in v is

sum_ij |(C_s)_ij|^2 L_t(x_i,x_j),
L_t(x,y)=[exp(-tx)-exp(-ty)]/[t(y-x)],
L_t(x,x)=exp(-tx).                                      (9)

This is continuous at degeneracy and positive for positive t. The commuting shortcut Tr[C_s^2 exp(-tQ)] is generally wrong; it follows only when the matrices commute. The checker supplies a two-field negative control. Equations (8)-(9), with the same local subtractions, specify the local R^2 term with no curvature derivatives. They are exact in the internal mass matrix, not the full nonlocal quadratic-curvature form factors on a varying-curvature base. A spacetime-varying scalar background additionally requires its derivative vertices and field-space connection; this constant-background calculation does not compute them.

## 6. A complete curved benchmark and its harmonic correction

On S4 of radius r, the scalar spectrum is

lambda_l=l(l+3)/r^2,
d_l=(2l+3)(l+1)(l+2)/6, l>=0.

The coexact one-form Hodge spectrum is

nu_l=(l+1)(l+2)/r^2,
e_l=l(l+3)(2l+3)/2, l>=1.

The full one-form trace is K_1=K_coexact+K_0-1. Hence the exact massive-vector heat combination is K_1-K_0=K_coexact-1, whereas Maxwell gives K_coexact-K_0-1. The subtracted constant is the scalar harmonic mode; silently summing only transverse harmonics loses it. These spectra follow from the scalar/vector sphere harmonics tabulated in [Kluth and Litim](https://arxiv.org/abs/1910.00543), with the Ricci endomorphism added to their rough vector Laplacian.

Tensor either of these complete traces with the circle's full internal heat trace. This gives an exact convergent finite-cutoff benchmark, including base and internal orders and the stated harmonic/ghost convention. A positive scalar spectral-action trace is distinct from this statistics-weighted gauge combination. The numerical checker verifies the sphere coefficients independently against the spectral sums and evaluates the full product trace at a finite cutoff.

## 7. The action now specified, and what remains a physical input

For the declared covariant operator choices, the parity-even matter action through base curvature squared is the sum of the existing correctly counted fermion trace, (4), the retained scalar expressions (6) or (7)-(9), and explicit finite local terms. Use the full scalar Hessian and the new PQ/gauge spectra, together with their light/heavy split. The physical coefficient list is

V_ren(phi), F_ren(phi), K_ij(phi), H_ab(phi),
c_C(phi), c_E(phi), c_R2(phi), scalar nonminimal Xi_ij,
plus higher-derivative coefficients when retained.

The previous reference conditions V_ref=0, F_ref=M_*^2, K_theta,ref=2/L^2 and zero reference independent curvature-squared coefficients remain possible matching choices. New thresholds require rematching to those conditions; they cannot be added while silently holding the same bare coefficients. All scalar curvature couplings can be set to zero at a named reference as a minimal choice, but their loop corrections and running must then be included.

There is an exact underdetermination witness: change xi from 0 to 1/6 in a massive scalar action. Every flat constant-angle determinant is unchanged, while (6)-(7) change the Einstein threshold and R^2 coefficient. The same flat Card therefore admits distinct gravitational actions. The spin traces are now computed; choosing these nonminimal and finite coefficients still requires physical matching or extra premises.

For the actual old gauge domain, the missing partners and its intrinsic measure require the comparison in the residue note before (4) is a physical prediction. The metric-to-graph reduction, full interacting scalar map, renormalized residue and scale selection remain necessary. These explicit limitations prevent the conditional tower construction from being mistaken for an already selected full physical scalar/gravity theory.
