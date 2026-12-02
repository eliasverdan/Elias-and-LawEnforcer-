# A Lorentzian volume-clock candidate: exact constraint and reconstruction tests

8 September 2026. New follow-up to [the reviewed quantum note](RESEARCH_QUANTUM_2026-09-08.md), its rejected real Euclidean bosonic measure, and [the results ledger](RESEARCH_RESULTS_2026-09-08.md). The selected S2 action, compact T3 reference, fixed Card/generator, graph fields, sourced domain and old outputs are unchanged. This note does not promote a regulator or an effective field theory to a UV completion.

**Result.** A concrete alternative to real Euclidean integration is tested: finite-mode Lorentzian ADM quantization, using the existing Einstein-frame spatial volume as time and an instantaneous positive square root of the scalar constraint. Its matter part admits positive finite form approximants which recover the actual mixed radion/messenger pole and source response. Nevertheless, the proposed *combined* positive-frequency/real-constraint prescription fails two necessary tests already before any UV limit: its clock gauge has zero Faddeev–Popov bracket at the stationary reference; and its time-dependent square-root evolution does not solve its stipulated real Wheeler–DeWitt constraint. The latter failure has an explicit nonzero matrix element in the physical light-mode sector, including after instantaneous vacuum subtraction. This excludes this named prescription with its declared requirements. A constructive repair then transports an initially positive Klein–Gordon subspace through the real constraint: section 7 proves finite-state positivity, invertibility and the required time-dependent norm, and verifies a four-state realization. Its occupation/tower limit and physical flat-vacuum reconstruction remain open. These results are not a no-go for all Lorentzian quantizations, all operator orderings, or all UV completions.

## 1. What is being proposed, and what must pass

[AX candidate, not adopted] Call the candidate **VCP**, volume-clock positive-frequency quantization. Its proposed extension to the full theory is a sequence of same-field canonical cutoffs, with constraints and graph domain retained, on one sign branch of the volume momentum. Use the existing metric variable to select time, and require a positive Schrödinger norm plus reconstruction of a real, second-order densitized scalar constraint. No observer, dust, scalar clock, asymptotic boundary, extra transverse field or four-derivative leading action is added. This is a proposed microscopic *prescription*, not an already constructed all-sector regulator.

To prevent unproved all-sector claims, the decisive necessary sector is specified completely here. Retain the homogeneous isotropic Einstein metric on the actual T3, lapse N, and spatially homogeneous real-amplitude radion/messenger block. Retain the exact sourced profile in the radion direction and use a finite form-Galerkin space only for the homogeneous-Neumann remainder. Quantize the resulting finite number of real oscillators on L2 with Lebesgue measure. On the existing positive volume use tau=log(V/V*) as clock and choose the positive spectral square root. In fixed field coordinates require the real constraint ordering

    (partial_tau^2 + Theta(tau)) Psi = 0.                         (1)

The stated candidate also requires its states to obey

    i partial_tau Psi = H(tau) Psi,  H(tau)=sqrt(Theta(tau)),       (2)

with the positive, tau-independent Schrödinger inner product. Operator ordering (1), the sign branch, the clock, and the inner product are independent quantum choices. Requiring both (1) and (2) is a testable extra requirement; classical equality of their symbols does not guarantee it. Defining only (2) is a different reduced quantization, which this note does not declare inconsistent away from clock turning points.

The nonlinear full theory has further Gauss, spatial-diffeomorphism, fermion-phase and cutoff-removal obligations. None is claimed solved. Failure of this necessary sector suffices to reject VCP as stated, without assuming any particular unavailable full regulator. The homogeneous calculation is the quadratic matter Hessian over the family of constant-volume flat reference metrics, with the volume/lapse dependence retained. It is not claimed that an arbitrary finite matter-mode subspace is an exact invariant nonlinear truncation of S2.

## 2. A form cutoff that actually retains the sourced boundary row

Use the same definitions as the reviewed quantum calculation:

    A=3M^2/2,  L=L0,  t=m_r^2>0,
    nu_n=m^2+(n pi/L)^2,
    phi_0=1, phi_n=sqrt(2)cos(n pi r),
    w=partial_b v_b|_(b=1),  q=z+beta w,
    v_b(r)=sqrt(2)/m [J0 cosh(mLb(1-r))+J1 cosh(mLb r)]/sinh(mLb).

Here beta=b-1, and q is the real messenger fluctuation; tau is a distinct metric variable. The kinetic/stiffness forms are

    M_form=A beta^2+L ||z+beta w||^2,
    K_form=A t beta^2+L sum_n nu_n z_n^2.                        (3)

In the cutoff space z=sum_(n=0)^K z_n phi_n, retain the *full* w, not its cosine truncation. Hence q_r=beta w_r at both endpoints exactly, with w_r(0)=-sqrt(2)LJ0 and w_r(1)=sqrt(2)LJ1. The form basis lies in the shifted strong natural row. Its density in the form space follows from density of the Neumann cosine span in H1(I). Imposing homogeneous Neumann directly on q would change the physical problem.

The finite matrices in coordinates (beta,z_0,...,z_K) are

    M00=A+L||w||^2, M0,n+1=Lw_n, Mn+1,n+1=L,
    K00=At, Kn+1,n+1=Lnu_n, other entries of K zero.              (4)

Both forms are positive definite. In particular (3), not a potentially indefinite approximate subtraction, proves positivity of M. Generalized eigenvectors u_i normalized by u_i^T M u_j=delta_ij give canonical homogeneous fields f_i and positive masses omega_i^2=s_i. Their radion weights are Z_i=A(u_i)_beta^2. The full spectral limit includes the entire tower, including zero-radion-overlap states.

For reproducibility, with a=m^2 and

    R(s)=L/sqrt(a-s)[(J0^2+J1^2)coth(Lsqrt(a-s))
                         +2J0J1 csch(Lsqrt(a-s))],

one has

    w_n=(sqrt(2)/L) j_n(nu_n-2a)/nu_n^2,
    ||w||^2=(2/L^2)[R'(0)-2aR''(0)+(2/3)a^2R'''(0)].             (5)

The finite normalized beta resolvent at Euclidean P>0 is 1/S_K(P), where

    S_K(P)=P+t+(L/A)P[sum_(n<=K)nu_n w_n^2/(P+nu_n)
                                      +sum_(n>K)w_n^2].         (6)

Therefore S_K-S=(L/A)P^2 sum_(n>K)w_n^2/(P+nu_n)>0 unless the omitted sourced coefficients vanish. This proves convergence to the actual prior full-tower Schur response, rather than to a different endpoint problem. Since |w_n|<=2L(J0+J1)/(n pi)^2 for n>=1 and nu_n>=(n pi/L)^2,

    0<=S_K(P)-S(P)<=4L^5(J0+J1)^2 P^2/(5 A pi^6 K^5), K>=1.    (7)

The response error is at most the right side divided by (P+t)^2. This is an analytic bound; displayed decimal eigenvalues are high-precision diagnostics, not directed enclosures.

## 3. Deriving the gravitational constraint without adding a clock field

Set ds_E^2=-N^2dt_coordinate^2+a_scale^2 d x^2 on the same periodic coordinates, with V=V* exp(tau)=V* a_scale^3. The Einstein normalization is the selected M^2 R_E/2. After the existing temporal GHY completion, the homogeneous action to quadratic order in the canonical matter fields is

    L_hom=-(M^2 V/(3N)) dot(tau)^2
          +sum_i [V dot(f_i)^2/(2N)-NV omega_i^2 f_i^2/2].        (8)

This retains the negative gravitational volume kinetic term required by the ADM constraint; the positive radion kinetic energy has already been counted in the f_i. The volume is not another radion.

The canonical momenta and constraint are

    p_tau=-2M^2 V dot(tau)/(3N),  p_i=V dot(f_i)/N,
    C=-3p_tau^2/(4M^2 V)+H_m,
    H_m=sum_i[p_i^2/(2V)+V omega_i^2 f_i^2/2],  C=0.             (9)

Densitizing by the everywhere positive 4M^2 V/3 gives

    C_tilde=-p_tau^2+Theta_cl,
    Theta_cl=(2M^2/3) sum_i[p_i^2+V^2 omega_i^2 f_i^2].          (10)

No Hamiltonian constraint was discarded to obtain a positive matter Hilbert space. On a nonzero branch one may solve p_tau=+/-sqrt(Theta_cl), but its validity as a clock gauge must be tested separately.

**[NEG] The clock is singular at the stationary reference.** For chi=tau-tau_label the gauge bracket is

    {chi,C}=-3p_tau/(2M^2 V).                                  (11)

At the flat stationary S2 reference all momenta and f_i vanish; (11) is exactly zero. The lapse needed for unit tau-rate diverges as p_tau tends to zero. The Hamiltonian vector of the homogeneous constraint vanishes at that equilibrium, so no smooth homogeneous phase-space function can provide a regular intrinsic clock there by a change of clock coordinates. This does not rule out relational constructions with other patches or nonstationary states.

The same constraint makes the often implicit alternative fail: holding flat geometry and p_tau=0 while treating its positive-energy oscillator Fock space as already physical. Classically (9) then implies H_m=0 and thus f_i=p_i=0 for every retained positive-frequency oscillator. If one imposes a vacuum-subtracted positive quantum H_m, its kernel contains only the oscillator vacuum. Its excited Fock states do not satisfy that fixed-gravity constraint. They need gravitational momentum/backreaction or another declared physical reconstruction.

For a nonzero homogeneous matter energy E, (9) instead requires |p_tau|=sqrt(4M^2 VE/3), giving |dot(tau)/N|=sqrt(3E/(M^2 V)). Thus backreaction is not optional in this closed zero-spatial-momentum sector. This is a constraint on joint states, not a claim that matter excitations are forbidden in the actual gravitational theory. It also does not retract the earlier external-flat-metric Gaussian determinant or classical source-response benchmark; neither was a construction of the full physical gravitational Hilbert space.

The relation to second-order constraints on compact symmetric backgrounds was checked against the primary [De Vuyst, Eccles, Hoehn and Kirklin analysis, sections 2.4 and 3](https://arxiv.org/html/2411.19931v2). Its general discussion includes backgrounds with matter and explicitly distinguishes formal covariant arguments from model-specific existence results. Here the needed homogeneous constraint is derived directly from S2, and no general linearization-stability sufficiency theorem is imported for the sourced graph theory.

## 4. Positive square root does not reconstruct the declared real constraint

Quantize (10) on fixed-coordinate L2(R^d,df) with p_i=-i partial_(f_i), hbar=1:

    Theta(tau)=(2M^2/3) sum_i[-partial_(f_i)^2
                                     +V(tau)^2 omega_i^2 f_i^2]. (12)

At any finite mode count and finite positive V this is a positive harmonic-oscillator operator with its usual self-adjoint realization; the Schwartz space gives a common calculation core. Its positive square root defines (2), locally in tau, and the Schrödinger norm is conserved. This is a finite-dimensional quantum mechanical fact, not reflection/physical positivity of the full interacting quantum gravity theory.

**[NEG, exact]** Differentiate (2) without assuming H commutes with its derivative:

    partial_tau^2 Psi=-i H' Psi-H^2 Psi,
    (partial_tau^2+Theta)Psi=-i H' Psi.                         (13)

Here prime denotes the derivative in the fixed-coordinate Hilbert space. Since Theta depends on V, H' is nonzero. In an instantaneous eigenbasis of positive Theta at the reference volume, differentiating H^2=Theta gives the exact Sylvester relation

    <m|H'|n>=<m|Theta'|n>/(sqrt(lambda_m)+sqrt(lambda_n)).         (14)

For one physical oscillator, let c=2M^2/3. At V=V* its spectrum is lambda_n=c V omega(2n+1), and

    <0|Theta'|0>=c V omega,
    <0|Theta'|2>=sqrt(2)c V omega,
    <0|H'|0>=(1/2)sqrt(c V omega)>0,
    <0|H'|2>=sqrt(2)c V omega/[sqrt(c V omega)+sqrt(5c V omega)]. (15)

The state labels refer only to occupation numbers of that physical mixed mode. The other retained positive oscillators can be held in their instantaneous ground states; their contribution increases denominators in (14) but cannot annul the nonzero numerator for the selected 0-to-2 transition. Hence the failure is not cured by retaining further graph modes at any finite cutoff. The candidate has no cutoff-wise exact constraint construction from which to take its claimed limit.

Instantaneous subtraction of the oscillator zero-point term changes Theta to

    Theta_NO=c[-partial_f^2+V^2 omega^2 f^2-V omega],             (16)

which has nonnegative eigenvalues 2cVomega n. This is an explicitly different matching choice, not automatic cancellation of the gravitational cosmological constant. It removes the diagonal ground-state derivative in (15), but not the off-diagonal one:

    <0|H_NO'|2>=sqrt(2)cVomega/sqrt(4cVomega)
                  =sqrt(cVomega/2)>0.                         (17)

The instantaneous ground eigenfunction itself changes width with V. Its rotation is precisely why setting the instantaneous vacuum eigenvalue to zero fails to remove the reconstruction defect. With all finite modes instantaneously subtracted, the same matrix element (17) remains for an excitation in one mode. Ordinary local vacuum-energy counterterms need not implement (16) on the full tower or arbitrary volume; no such claim is made.

More generally, on a fixed positive Hilbert space, a self-adjoint H satisfying H^2=Theta cannot also make (13) vanish for arbitrary initial states unless H'=0. The operator derivative of a self-adjoint H is symmetric on the common core, whereas its coefficient -i is antisymmetric. A real scalar matching shift changes some matrix elements of Theta but cannot cancel the 0-to-2 element above. A tau-dependent change of oscillator basis produces an extra connection in its Schrödinger generator and corresponding transformed second-order equation; omitting that connection is not a repair.

The time-independent massless free negative control has omega=0, Theta=c p^2 independent of tau, and no defect (13). The retained S2 light mode has strictly positive omega, so this exception is inapplicable. As further context for treating measure/ordering as selected data, the primary [Kaimakkamis, Partouche, Sil and Toumbas minisuperspace analysis](https://arxiv.org/abs/2412.18532) derives measure-dependent operator-ordering corrections in its own model. No result from that different cosmological model is used to select an ordering here.

## 5. Reproducible checks and acceptance limits

Run `python audits/UV_DEFINITION_NEXT_2026-09-08_CHECKS.py` from the workspace with SymPy and mpmath. The script writes only [its result JSON](UV_DEFINITION_NEXT_2026-09-08_RESULT.json). It checks the ADM Legendre transform, densitization, clock bracket and zero, square-root residual identity, exact-profile norm and both source rows, positivity and orthogonality of finite generalized eigenvectors, and recovery of the prior full-tower light mode. It also computes the nonzero derivative matrix elements (15), (17) using the actual physical light frequency.

The graph values use the existing illustrative L=M=J0=J1=1, m=2, m_r^2=9/25. V*=1 in L0^3 units is separately supplied only for the homogeneous gravity numerical illustration; no change to previous torus choices or benchmark inputs is made. The JSON gives the full-tower reference and K=0,4,12,32 finite form approximants. Equation (7), positivity, the gauge degeneracy and reconstruction defect are analytic statements; numerical agreement illustrates them without establishing a continuum theory.

## 6. Input ledger and the next falsifiable construction

| Input or requirement | Status and consequence |
|---|---|
| S2 action, graph/source row, positive reference, compact T3 | Existing input, retained exactly in the tested Hessian sector; no parameter is removed or fitted |
| Homogeneous Einstein volume as internal clock, sign of p_tau | New candidate choices; gauge bracket (11) excludes a regular clock chart through the stationary reference |
| Finite z-form cutoff retaining full w | New regulator choice for this sector only; preserves source row and recovers full mixed spectrum by (6)-(7) |
| Lebesgue matter Hilbert norm, positive spectral square root | New quantum prescription; has ordinary norm positivity, but that is insufficient for physical constrained reconstruction |
| Real densitized ordering (1) | New operator-ordering requirement; inconsistent with instantaneous square-root evolution by (13)-(17) |
| Instantaneous zero-point subtraction | Explicit optional new matching choice; tested and fails to remove the off-diagonal defect; not adopted as a covariant full-theory counterterm |
| Continuum/high-frequency dynamics, nonlinear constraints, fermionic phases | Still open; no all-sector cutoff, interacting measure or UV limit is claimed |

**Next precise alternative.** A two-component Lorentzian constraint evolution can retain both signs instead of silently enforcing (2). For the same finite form Theta define Y=(Psi,partial_tau Psi) and

    partial_tau Y = [[0,I],[-Theta(tau),0]] Y.                   (18)

This solves the stipulated real constraint exactly and conserves its indefinite Klein–Gordon sesquilinear form. To turn it into a positive physical construction requires an explicitly selected positive subspace/complex structure transported by (18), and a gauge-invariant relational observable prescription through the volume-clock turning point. Instantaneously selecting the positive square root at every tau is ruled out by (13); propagating a subspace selected on one initial slice is a distinct state choice. Section 7 completes transport and norm positivity at finite occupation dimension. The remaining test is to compute its induced beta two-point kernel, establish the occupation/tower limit, and test the small-backreaction proper-time reconstruction against the same full-tower pole and boundary source response. A counterexample to that response fails the candidate. Passing would be a necessary reconstruction result, still not the interacting UV limit.

At the stationary reference an intrinsic clock is degenerate, so this next construction must state whether it uses overlapping nonstationary patches or a genuinely gauge-invariant boundary/state amplitude. It cannot add a clock field under the name of a coordinate, drop the compact Hamiltonian constraint, or identify tau-frequency with proper-time mass by fiat. The candidate now has a concrete eliminated branch and a specific replacement test; physical calibration, common interacting regulation and UV completion remain distinct unfinished problems.

## 7. Completed finite-state repair: a transported positive constraint subspace

[THM/COND, finite states] The reconstruction part of the next alternative can already be completed in a finite occupation space. This adds a second cutoff: project the finite-mode oscillator Hilbert space into a fixed finite span of reference oscillator wavefunctions. Let Theta_D(tau)=P_D Theta(tau) P_D be its Hermitian matrix. Raw Theta_D is strictly positive at the initial volume. Choose an initial slice tau0 and H0=sqrt(Theta_D(tau0)); solve the matrix initial-value problem

    U''+Theta_D(tau) U=0, U(tau0)=I, U'(tau0)=-iH0.              (19)

Smoothness on every finite tau interval gives a unique finite matrix solution. Direct differentiation using Hermiticity of Theta_D shows

    W=i(U^dagger U'-U'^dagger U)=2H0>0, constant.                (20)

If U(tau)v=0 for any nonzero v, then v^dagger W v=0 at that tau, contradicting positivity. Thus U is invertible throughout every finite interval. The initial positive Klein–Gordon subspace transports to a positive subspace of exact solutions of the *projected* real constraint. This proves finite-state positivity and constraint reconstruction, conditional on the initial-slice/subspace choice; it is stronger than merely writing an indefinite conserved form.

Writing Psi(tau)=U(tau)Psi0 gives the positive time-dependent metric and induced generator

    G(tau)=(U^-1)^dagger 2H0 U^-1 >0,
    H_eff=iU' U^-1,
    Psi^dagger G Psi=Psi0^dagger 2H0 Psi0,
    H_eff^2+iH_eff'=Theta_D,
    G'=i(GH_eff-H_eff^dagger G).                                (21)

These identities show exactly what replaces instantaneous square-root evolution: H_eff generally is not self-adjoint in the *fixed* L2 norm, and the positive metric is transported as well. The positive KG norm is conserved; no negative-norm oscillator was added. Neither G nor H_eff is fixed solely by Theta at the observation slice: they retain the initial-slice/state-subspace choice. Equation (21) supplies the derivative term absent from VCP.

The [transport checker](UV_DEFINITION_NEXT_2026-09-08_TRANSPORT_CHECKS.py) and [result](UV_DEFINITION_NEXT_2026-09-08_TRANSPORT_RESULT.json) project onto four fixed occupation states of the actual mixed light mode, retain its raw zero-point energy, and evolve tau=0 to 0.4. The matrix entries are computed as P_D p^2 P_D and P_D f^2 P_D, not as squares of separately truncated p and f. A midpoint/Cayley integrator preserves (20) algebraically at each step; separate 40/80/160-step comparisons test continuum time integration. Its endpoint differences have ratio 3.99967, consistent with second-order convergence. At 160 steps the smallest eigenvalue of G is approximately 1.1813981, max-entry KG error is 2.11e-35, and max-entry non-Hermiticity of H_eff in fixed L2 is approximately 0.462018. Those values illustrate the proved positive-transport statement; the numerical integration is not an exact continuum or infinite-occupation computation. All five transport checks pass.

The two cutoffs have different meanings: section 2 controls the *graph form* approximation and retains exact natural source rows; this section additionally truncates *quantum occupation number*. Removing either cutoff in (19)-(21), proving a physical constraint inner product for the full nonlinear theory, and defining relational observables through the volume-clock degeneracy are unproved. Raw H0>0 is essential to the simple invertibility proof. Instantaneous normal ordering would give a zero-norm vacuum under this KG construction; positivity then applies only to a strictly positive initial spectral subspace, which excludes that vacuum and does not solve the flat-reference problem. In the original ambient space its transported U is rectangular: (20) proves injectivity and a positive norm on its transported image, but (21) must use the inverse restricted to that image, not a full-space matrix inverse. Alternatively, an explicitly reprojected square system would be a new finite-state prescription. Retaining zero-point energy, as the numerical test does, also does not identify its state with the flat S2 vacuum.

**Updated next test.** At finite states the positive transport and real-constraint compatibility requested in section 6 are now established. The next independent requirements are a uniform occupation/tower limit of the transported positive form and beta two-point kernel, plus a declared gravitational relational/proper-time reconstruction. The flat-clock bracket remains zero. This finite repair is a state-dependent constraint construction, not a microscopic UV completion or a replacement for the full interacting regulator.


