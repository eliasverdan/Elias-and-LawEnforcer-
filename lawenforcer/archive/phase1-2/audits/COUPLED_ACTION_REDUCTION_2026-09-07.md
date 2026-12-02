# Interacting reduction and a common matched action

7 September 2026. Registered in COUPLED_ACTION_REDUCTION_2026-09-07_REGISTRATION. This successor supplies interacting reduction tests, a scalar realization on an explicitly chosen metric-fibre chart, a coefficient selector that acts on the graph itself, and one matching prescription. It does not identify an auxiliary positive operator with the indefinite metric Dirac operator, or fit the synthetic Card to experiment.

## 1. A gap is insufficient for nonlinear truncation

Let P retain the kernel of the positive transverse operator A_N, Q=1-P, and let A_N|Q>=g>0. For a real scalar with normalized retained wavefunction u, write Phi=h u+chi, P chi=0. A local quartic interaction lambda Phi^4/4! gives the transverse equation

epsilon^-2 A_N chi + (lambda/6) Q(h u+chi)^3=0.                 (1)

Assume u belongs to L6, so Q u^3 is in L2, and that the form/L4 domain is dense and admits the stated variations. The oscillator example below has Schwartz profiles. In the general strict-decrease argument, approximate -J by admissible form-domain directions if it is not itself in that domain.

Setting chi=0 is an exact truncation only if Q u^3=0, or lambda h^3=0. The linear gap theorem in METRIC_GRAPH_MATCHING does not imply this condition. With lambda>=0 the transverse energy is strongly convex in chi on its quadratic-form/L4 domain. Its unique minimizer obeys

||chi_min||_2 <= lambda epsilon^2 |h|^3 ||Q u^3||_2/(6g),

-lambda^2 epsilon^2 h^6 ||Q u^3||_2^2/(72g)
 <= E(h,chi_min)-E(h,0) <= 0.                                (2)

To prove these bounds, the quartic has a monotone derivative, the quadratic part has Hessian at least g/epsilon^2, and the gradient at chi=0 is J=lambda h^3 Q u^3/6. Strong convexity gives ||chi_min||<=||J||epsilon^2/g and E_min>=E(0)-||J||^2 epsilon^2/(2g). If J is nonzero, a sufficiently small displacement along -J lowers the energy, so the upper inequality is strict. Derivatives along the graph/base add a positive quadratic form and do not weaken the estimates for an appropriate bounded source.

Near h=0, solving the elliptic equation perturbatively gives the leading local threshold

Delta V_tree=-lambda^2 epsilon^2 h^6/72
             <Q u^3,(A_N|Q)^-1 Q u^3>+O(h^8).                 (3)

The expansion is local around the zero field in a regularity space where multiplication is continuous; the nonperturbative energy bound (2) does not require this Taylor expansion. The h^6 coefficient has a fixed negative sign even though the original potential is positive. The full minimized energy remains bounded below; extrapolating (3) as a complete potential would be another truncation error.

Non-Abelian gauge fields impose a related algebraic condition. If both the gauge parameter and gauge field carry profile u, their commutator carries u^2. A one-mode non-Abelian truncation therefore requires u^2 proportional to u. A nonzero continuous normalized profile on a connected transverse space must then be constant. More generally, a finite-dimensional unital subalgebra of continuous functions on a connected space contains only constants: multiplication by any member satisfies a polynomial identity, so its continuous image is a finite set and hence one point. A spectral gap does not replace this gauge-algebra closure condition.

The distinction between a low-energy effective theory and exact nonlinear closure is substantive. At one loop, heavy/light mixing also survives the projection; [Henning, Lu and Murayama](https://arxiv.org/abs/1604.01019) derive its functional matching treatment. The direct estimates above identify the corresponding tree source in the present setting.

## 2. A positive scalar operator on a declared metric chart, and its ultraviolet cost

Choose a spacetime foliation and restrict to determinant-one Lorentzian forms whose induced spatial metric is positive. This is a physical restriction and breaks full SL(4,R) equivariance. Coordinates are a real symmetric 3x3 matrix S (six orthonormal coordinates for tr dS^2) and beta in R^3. Put gamma=exp S, N^2=exp(-tr S), and

q(S,beta) = [[-N^2+beta^T gamma beta, beta^T gamma],
            [gamma beta,                 gamma]].             (4)

Its determinant is -1 and its signature is (-+++), by the Schur complement. Conversely every metric in this chart has these lapse, shift and positive spatial data. The chart is R^9; it is not the whole homogeneous shape space and is not an invariant compactification.

Supply the Euclidean coordinate metric and the positive scalar operator

A_N=-Delta_z+|z|^2-9,   z=(S,beta) in R^9.                      (5)

The closure from Schwartz functions is self-adjoint and nonnegative. Creation/annihilation operators give eigenvalues 2|n|, unique normalized ground state u0=pi^-9/4 exp(-|z|^2/2), and gap g=2. An alternative smooth density is related by its explicit unitary multiplication map; it does not turn this chosen principal symbol into the indefinite invariant Dirac operator. These are the elementary oscillator operators also used in [the Witten-deformation construction](https://arxiv.org/abs/1710.09579).

Equations (1)-(3) now have explicit constants. In d dimensions,

I4=integral u0^4=(2pi)^(-d/2),
||Q u0^3||^2=pi^-d[3^(-d/2)-2^-d]>0,

C_d=<Q u0^3,(A_N|Q)^-1 Q u0^3>
 =(2pi)^-d/4 integral_0^(1/4) [(1-x)^(-d/2)-1] dx/x
 =(2pi)^-d/4 sum_(k>=1) (d/2)_k/[k! k 4^k].                  (6)

For example the one-dimensional Hermite coefficients are zero at odd levels and have squared magnitude binomial(2k,k)/(2pi 16^k) at level 2k. Multiplying their generating functions gives (6). The series has positive terms; after K terms its tail is at most the next term divided by 1-r_K, with r_K=(1/4) max(1,(d/2+K+1)/(K+2)). This is an analytic omitted-series certificate, not a finite-mode assumption.

Confinement solves scalar normalizability but changes the global ultraviolet trace:

K_N(t)=(1-exp(-2t))^-9 ~ (2t)^-9.                            (7)

Thus its global heat growth corresponds to eighteen transverse phase-space dimensions, not nine. Combining (7) with graph bulk t^-1/2 and a four-dimensional base t^-2 gives t^-23/2. One must not apply the fourteen-dimensional compact-product Mellin weights to this confined noncompact operator. The difference arises because the classically accessible position volume grows with energy. A positive gap and the local differential order alone do not determine the integrated heat growth.

There is an interacting scalar/gauge alternative with the same scalar spectrum. Use the fixed weight w=u0^2, normalized by integral w=1, and

L_w=-w^-1 partial_i(w partial_i),
S_w=integral dz w(z) integral_(X x graph)
       [F^2/(4g^2)+|D phi|^2/2+V(phi)+...].                   (8)

Multiplication by u0 conjugates L_w to (5). Transverse constant fields, constant gauge parameters and A_i=0 close exactly under the local polynomial equations, provided all coefficients and endpoint actions are transverse-independent. Their action is precisely the graph action because integral w=1. This repairs the nonlinear closure problem by changing the interaction measure: it is different from the flat-measure quartic in (1). Its global heat trace is still (7).

Equations (4)-(8) are an explicit scalar/gauge realization on a chosen metric chart. They do not select the physical transverse spinor module. A periodic compact nine-torus instead gives the earlier fourteen-dimensional crossover but has sixteen constant Dirac spinors. A dynamical weight, transverse metric or extra internal gauge field also has its own equations and fluctuations; freezing these in (8) is declared input, not a solution of their gravitational field equations.

## 3. Select the actual graph coefficients without adding an unrelated Higgs

The elementary parity bidoublet and the graph Wilson Higgs remain different constructions. Adding the bidoublet potential to the old Wilson potential does not identify their fields. A direct alternative is to give dynamics to the graph's own allowed family coefficients.

For every strictly positive boundary family kinetic matrix use a Hermitian coordinate H and K=exp H; keep fixed-rank zero blocks fixed. Dirac bridges use complex coordinates with their existing representation support; sterile Majorana blocks use complex symmetric coordinates. Shared coefficients on the charged/neutral members of a weak doublet are a single field. A generic unconstrained mass matrix on all source slots is forbidden: doublet-singlet and active Majorana entries need the Higgs intertwiners described in GLOBAL_PHASE_EXTENSION. Bulk/far/junction coefficients in a larger unbroken multiplet must stay tied there as well.

Let c be the resulting finite real coordinate tuple, with the Frobenius metric on its independent blocks and physical singlet scalar coordinates phi=M_F c. The target c_* is the declared Card tuple in these coordinates. On the specified family frame, apply simultaneous order-three deck rephasing and complex conjugation, including the correct congruence on Majorana blocks. This is a finite group of orthogonal transformations on c. Remove repeated orbit points and call the remaining points c_g. If the orbit has m points, define

D_*=product_(g != identity) ||c_*-c_g||^2,
V_C(c)=m_C^2 M_F^2/(2D_*) product_g ||c-c_g||^2.               (9)

Supply the canonical Frobenius kinetic term |D phi|^2/2 for this coefficient sector at the reference. With a different kinetic metric, physical mass eigenvalues are those of G_*^-1 Hess V_C; a coordinate Hessian alone does not determine them.

For m=1 the empty product D_* is one. All orbit points have the same multiset of distances, so (9) is invariant under the finite group, nonnegative, coercive, and has exactly that orbit as its minima. Its Hessian with respect to phi at every minimum is exactly m_C^2 I. This proves an explicitly normalized selector rather than leaving its stiffness as an uncomputed product of small distances. Exponentiation ensures positivity of K at every value of H. The potential's radius of weak-coupling control must still be assessed from its higher derivatives; choosing m_C small relative to M_F times the orbit separation makes a local expansion controllable.

This constructs a possible stable coefficient sector in the graph action itself. The target, M_F, m_C, coefficient maps and chosen deck status remain input. A family change of basis transforms the target tensors too; (9) is not a derivation of preferred basis data. CP-related minima need not be separate physical vacua if that transformation is gauged. Promoting the full tuple preserves the frozen graph only at the selected target, not at other backgrounds. Its new scalar loops and kinetic insertions must be included. The companion checker tests positivity and orbit normalization on the actual allowed Card family matrices; the general proof is independent of their decimal values.

## 4. One action, one Hessian, and a light/heavy split

A conditional physical action at a fixed EFT scale can now be written without combining incompatible Higgs fields. On a closed oriented spin base use the full graph fermion multiplets and their covariant boundary maps; the local boundary homogeneous sigma model in INTERACTING_DOMAIN_RESIDUE; the coefficient fields of section 3; the chosen PQ gauge/fermion/scalar completion; and a classical spacetime metric. In Euclidean convention its local terms are

S_E = S_graph,bulk[A,Psi;c] + S_boundary,sigma[A,Sigma]
    + S_boundary,fermion[Psi;c,H_W]
    + integral_X sqrt(g) { G_IJ(phi) Dphi^I Dphi^J/2
      + K_ab(phi) F^a_mu,nu F^b,mu,nu/4 + V(phi)
      -F(phi) R/2 + c_C C^2+c_E E_GB+c_R R^2 }
    + S_PQ,Yukawa + S_topological + s_BRST Psi_gf.              (10)

The four-dimensional K term contains only gauge factors or boundary kinetic terms not already in S_graph,bulk. The same rule applies to fermions: retained graph modes are not added again as independent SM species. H_W denotes the chosen covariant Wilson/Higgs map, not an automatic identification with an elementary bidoublet. The global extension and the boundary sigma model specify new data; their exact match to the old constant-background Card is restricted to their stated sector.

The enlarged junction gauge symmetry requires explicit fermion dressing. Let U represent a point in G_b/H, rho the full junction representation, and let A_* be any H-invariant Hermitian kinetic/Dirac matrix. Then A(U)=rho(U) A_* rho(U)^dagger is independent of the representative U->Uh and transforms covariantly under G_b. For an H-invariant symmetric Majorana bilinear use M(U)=rho(U)^(-T) M_* rho(U)^(-1). These formulas return the Card blocks in unitary gauge and specify the added Goldstone-fermion vertices. They require genuine global representations and H intertwiners. For varying K(U,c), use the symmetrized kinetic bilinear and its positive Hilbert metric; differentiating the normalization contributes further vertices. Keeping only the old printed matrices after enlarging the gauge group would omit these interactions.

V includes (9), PQ radial wells and its allowed breaking operators, and explicitly specified mixed scalar terms. One possible finite reference choice is zero direct mixed scalar portals at mu_*; this is a matching condition, not a symmetry that keeps them zero. No quark-mass, Higgs-mass or CKM fit is implied by c_*. A scalar model that reproduces the synthetic Card is a constructed model, not a fit to observation.

For nonlinear scalar coordinates the covariant quadratic operator contains

Q^I_J=G^IK nabla_K nabla_J V,
Xi^I_J=-G^IK nabla_K nabla_J F/2,
E^I_J=Q^I_J+Xi^I_J R
       -R^I_KJL(G) D_mu phi^K D^mu phi^L + gauge-fixing terms. (11)

Here R(X,Y)Z=nabla_X nabla_Y Z-nabla_Y nabla_X Z-nabla_[X,Y]Z. Equivalently the curvature endomorphism acts on a fluctuation eta as -R(eta,D_mu phi)D^mu phi. A latitude fluctuation about an equatorial map into a unit sphere therefore has endomorphism -|D phi|^2, fixing the sign.

The scalar connection, target curvature and gauge-scalar mixing are part of the Hessian. The ordinary second derivative in a convenient coordinate is equivalent at a stationary constant background, but not generally off shell. In particular the new boundary Goldstone sigma metric adds vertices absent from an arbitrary free Stueckelberg tower. The gravitational functional expansion is treated systematically in [Larue and Quevillon](https://arxiv.org/abs/2303.10203); the present formula fixes which Hessian must be inserted into the prior heat coefficients.

Let H be that complete gauge-fixed graded Hessian with the intrinsic measure, and let a smooth isolated spectral subspace L retain the light fields over the background region under consideration. Include the complete gauge multiplets/BRST partners in the split. With heavy block H_HH, the exact Gaussian identities are

H_eff,L=H_LL-H_LH H_HH^-1 H_HL,
STr log H=STr log H_HH+STr log H_eff,L.                        (12)

These statements require invertibility on the regulated heavy block and compatible graded block operations. The path integral also evaluates the classical heavy saddle, including (3). For a local Wilsonian action, expand the heavy Schur block and subtract the loops of the resulting light EFT when matching: mixed heavy/light diagrams are not exhausted by log H_HH alone. Apply one regulator to (12), including ghosts and measure factors. Appending the full old Wilson determinant and then integrating the same retained light fermions again double counts those modes.

At an enhancement angle a fixed-dimensional heavy/light split may fail. Choose a region whose heavy eigenvalues are uniformly separated and retain every potentially light crossing mode. In particular the proved lepton Xi_F=18 log q prevents a finite local all-modes curvature-squared action at zero infrared mass. Its light determinant stays in the low-energy theory as a nonlocal functional; no finite c_R subtraction removes the physical threshold.

## 5. Explicit finite matching data and a coupled-vacuum test

The remaining coefficients can be specified consistently as model input. A concrete reference prescription at a declared scale mu_* and a chosen regular background is:

- renormalized F_*=M_*^2>0 and V_*=rho_* are supplied gravitational measurements/inputs;
- scalar kinetic metric is the stated positive G_*, gauge kinetic matrix is a supplied positive K_*, and the Wilson kinetic reference is zeta(theta_*)=2 in its fixed field/gauge convention;
- all declared elementary scalar nonminimal couplings and c_C,c_E,c_R are zero at mu_* in this illustrative prescription;
- renormalized scalar tadpoles vanish and the physical scalar Hessian has the supplied positive eigenvalues, including m_C^2 for the coefficient selector;
- direct scalar portals and additional finite higher-operator coefficients are zero at mu_* in the stated covariant subtraction scheme, unless expressly included in the chosen PQ completion.

These are boundary conditions for running and matching, not consequences of flat determinants. Renormalization of the nonlinear sigma EFT requires its full symmetry-allowed local operator basis at the retained derivative order. Setting its finite coefficients to zero is a scheme/model choice; it does not set divergent coefficients or their beta functions to zero. An actual numerical prediction requires evaluating the full matched functional, not only naming the subtraction scale.

The reference conditions can preserve a finite CP/deck symmetry without choosing one vacuum in the bare action. For orbit points c_g define

w_g(c)=product_(h != g) [||c-c_h||^2/||c_g-c_h||^2]^3.

It is one at c_g and vanishes to order six at every other orbit point. For any prescribed compatible quadratic jet j_g, the polynomial

C(c)=sum_g w_g(c) T_(2,c_g)[j_g(c)/w_g(c)]                    (13)

has exactly that value, gradient and Hessian at each c_g. The division is expanded only near c_g, where w_g is nonzero; T_2 is a finite Taylor polynomial. If the jets transform with the group, (13) is invariant. Thus one may match loop tadpoles and masses at all symmetry-related vacua explicitly. This introduces further finite polynomial coefficients; it is not a claim of radiative naturalness.

The counterterm can have degree 6m-4 and either leading sign, so it does not inherit the original selector's global positivity. If global boundedness of the displayed polynomial action is wanted, add the explicit invariant stabilizer kappa M_F^4 [product_g ||c-c_g||^2]^3 with kappa>0. Its degree 6m is higher and its jets through quadratic order vanish at every target. It restores polynomial coercivity without changing the reference matching. This does not prove a global quantum minimum outside the EFT field range; the following stability test is local.

For a constant-field stationary spacetime in the two-derivative theory, the scalar equation is

V_,I - R F_,I/2=0,   R=4V/F,
equivalently V_,I F-2V F_,I=0.                              (14)

In the stability criterion below, require Hess V_tree>=m^2 I throughout the whole closed ball, not merely at its center.

The physical Einstein-frame scalar Hessian involves V/F^2 and the Einstein-frame kinetic metric. Flat-space tadpole cancellation alone does not solve (14) at a nonzero cosmological constant. If a correction delta V has gradient at most eta, Hessian norm at most delta<m^2 on a ball of radius r around a strongly convex tree minimum, and eta<(m^2-delta)r, the total flat potential has a unique minimum in that ball, with displacement at most eta/(m^2-delta). This follows from the outward gradient bound and strong monotonicity. It supplies a quantitative stability criterion once the actual loop derivatives are bounded. If the inequality is unverified, a tree selector minimum is not a proved quantum vacuum.

## 6. Physical matching has a scale constraint

The boundary sigma metric fixes its stiffness only after the common gauge-action multiplier is chosen. If the dimensionless Robin matrix is B and the long-edge coupling is g5^2, the physical boundary metric is B/(g5^2 L); equivalently alpha B/L^2 with alpha=L/g5^2. The literal Card and an operator-isospectral rescaling alpha are different interacting actions. A scale estimate such as 4pi times the smallest boundary stiffness is an EFT diagnostic, not a theorem of UV completion.

Likewise, four-dimensional SM running to a PQ threshold is applicable to the graph programme only if the graph towers are above that threshold, or if a supplied UV matching construction replaces their effects. The conditions

mu_probe << M_KK=1/L,   M_KK << M_perp=1/epsilon

describe one possible low-energy/product hierarchy; they do not select L. A PQ example built with SM running above a much lower M_KK is not yet a PQ example of that graph. All scales, the boundary completion's cutoff and the transverse spectrum must fit one common EFT range before its various certificates can be combined into a physical prediction.

## 7. Absolute gauge zero modes and the added PQ gravitational thresholds

The newly constructed local boundary complex also corrects the absolute scalar count of the earlier arbitrary Stueckelberg tower. Its electroweak index is zero and its colour index is eight. The full gauge heat trace is

K_gauge=(K_X,1-K_X,0) K_A0 -8 K_X,0.                          (15)

At a generic Wilson angle the kernel dimensions are h0=9 and h1=1: eight gluons and one photon, together with one physical Wilson scalar. At zero angle they are h0=12,h1=4. The boundary Goldstone partners are eaten/paired, not eighteen extra massless scalars. The term -8K_X,0 is a bookkeeping correction to the all-Proca expression; after zero-mode decomposition all physical scalar multiplicities are nonnegative. It cancels in the relative angle trace, but not in an absolute gravitational trace. Merely knowing the relative 3R_T/2 functional would miss it.

The gauge sector also fails to cancel the earlier lepton infrared curvature logarithm. At fixed positive short length and sin(theta)!=0, relative to theta=0, the three lost A0 zero modes give R_T=-6 log q+O(1). Here q=mu L is a common dimensionless infrared mass regulator, not the renormalization scale mu_*. The lepton thresholds are three Dirac plus three Majorana fields, or 4.5 Dirac equivalents. With the existing minimal covariantization, their combined lepton/electroweak result is

Delta L_E,curv2=-log(q)/(16pi^2)
                 [11 C^2/20-53 E_GB/80+R^2/24]+O(1).         (15a)

Indeed the weighted curvature row is -(9/2)G_Dirac+3G_Proca. Its separate Weyl-square contributions are 9/40 and 13/40, so they reinforce. This is an exact infrared coefficient for this subsum, modulo integrated total derivatives on a closed base. All theta in pi Z are excluded: at theta=pi the gauge zero-mode loss disappears even though the lepton loss persists. Other sectors and nonminimal scalar couplings need their own trace. Equation (15a) requires retaining the light fields or their nonlocal curvature functional; it does not justify integrating out massless fields into a finite local action.

For the original even-N gauged PQ module, each heavy pack contains eighteen Dirac components: nine coloured, one charged lepton and eight sterile components. There are n_D=18(N+1) such Dirac components in total. With minimal scalar curvature coupling, the physical bosons after breaking are the massive X vector, the massless V vector, two radial scalars and one axion. Before breaking they are two Maxwell fields and four real scalars. These give identical unweighted ultraviolet coefficients; including fermion statistics, the full supertrace coefficients are

a0=8-4n_D,
a2/R=-2/3+n_D/3,
a4=(7/30+n_D/20) C^2-(16/45+11n_D/360) E_GB+R^2/18.          (16)

This identity tests the eaten-mode count as well as the spin trace. It assumes every listed mass is below the scale at which this ultraviolet coefficient is used. A different replacement gauge group has a different particle count and must not reuse (16).

At a constant flat scalar background with positive radial eigenvalues x_1,x_2 and x_X=m_X^2, define l(x)=log(x/mu_*^2). The heavy local thresholds in the fixed four-dimensional heat subtraction convention are

V_heavy={sum_(r=1,2) x_r^2[l(x_r)-3/2]
          +3x_X^2[l(x_X)-3/2]
          -4 sum_D x_D^2[l(x_D)-3/2]}/(64pi^2),

F_heavy={sum_(r=1,2) x_r[l(x_r)-1]/6
          -x_X[l(x_X)-1]/2
          +sum_D x_D[l(x_D)-1]/3}/(16pi^2),

L_heavy,curv2={sum_(r=1,2) G_scalar l(x_r)
               +G_Proca l(x_X)-sum_D G_Dirac l(x_D)}/(32pi^2). (17)

The G rows are the actual scalar, Proca and four-component Dirac a4 coefficients in BOSON_SCALAR_GRAVITY_TRACE. Each colour and sterile component is counted once in sum_D. The massless V field and retained axion belong to the light theory, not log(0) in (17). Vector finite constants such as the familiar 5/6 in a different dimensional scheme require the corresponding finite conversion, rather than changing (17) alone.

Portals replace x_1,x_2 by the eigenvalues of the full radial mass Hessian. Nonminimal matrices require the previously proved noncommuting Duhamel curvature trace. Gauge kinetic mixing replaces x_X by the eigenvalue of the canonically normalized gauge mass matrix. Equations (11)-(12), not an independent sum of unmixed determinants, govern a background with nonzero cross blocks. Thus these remaining PQ gravitational thresholds are calculable once the actual completion and masses are selected; adding PQ protection never leaves the previous bare gravity coefficients automatically intact.

This pass provides an action and matching *construction* with explicit choices and executable consistency tests. The physical spinor reduction, the full interacting continuum residue, the actual high-scale continuation and an observed coupled vacuum remain obligations wherever the companion results do not establish them.

For the distinct interval-Wilson PQ replacement in PQ_PHYSICAL_WINDOW, the X/V/pack terms in (16)-(17) are absent. On its Gaussian benchmark the added PQ heat is instead

K_extra(t)=K_X,scalar(t) [1+exp(-t m_rad^2)]
  +(K_X,1(t)-K_X,0(t)) sum_(n>=1) exp[-t(n pi/ell)^2]
  +2 K_X,scalar(t) sum_(n>=0) exp[-t(m_Q^2+(n pi/ell)^2)].     (18)

The first line keeps the axion and the supplied stabilized radion. The second is the massive PQ-vector tower with no massless photon; the third is one complex charged scalar. A common local proper-time regulator, rather than an independently hard-truncated winding sum, defines its UV thresholds. The interval's additional SM gauge KK towers must also be included, once, with their own boundary matter and gauge data. Positive scalar self-interactions replace the Gaussian masses by the actual profile-dependent Hessian. All finite terms and the phase-independent on-shell boundary-source energy require the same gravitational/radion matching.

The replacement currently uses boundary SM fermions and an ordinary boundary Higgs. It is a complete alternative low-energy field assignment, not a proof that those fields coincide with the old graph's Wilson-Higgs modes. Attaching this PQ interval to the old graph changes the colour domain and spectrum unless an explicit gluing construction is supplied. Equations (10)-(18) identify the action and trace data that must be rematched for that choice; the two candidate spectra are never summed as though both had been selected.
