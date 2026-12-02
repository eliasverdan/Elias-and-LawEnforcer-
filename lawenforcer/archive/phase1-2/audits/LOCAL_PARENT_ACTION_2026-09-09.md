# A graph-local successor with the accepted quadratic Card

9 September 2026. Independent construction for the next primitive-local Wilson-vacuum test. This is a new selected action, denoted S_loc. It does not edit S2, any Card, or historical claims. The construction retains S2's existing fields and reduced common-radion geometry. It establishes a primitive-local **matter** action in that reduced geometric setting, not an unrestricted local five-dimensional gravitational parent or a quantum ultraviolet completion.

**Result.** There is no obstruction to replacing the nonlocal coefficient product selector by strictly support-local potentials while preserving its selected target and quadratic coefficient Hessian. Removing the Wilson selector then leaves a classical flat Wilson family. At its fixed, fully matched tree background, the coefficient, gravity and complete sourced-PQ Gaussian blocks have no Wilson-angle dependence. Their determinants cancel in the same-background Wilson-relative real Gaussian energy. The nontrivial leading angular calculation consequently consists of the existing charged fermions, the completed neutral Real fermions, and the entire gauge/sigma/ghost block. Local scalar stiffness adjustments cannot provide a missing leading angular force while preserving a gapped tree background and the accepted quadratic fermion/gauge Card.

## 1. Definition and sources

Use the field inventory, faithful central quotients, induced bundles, fixed reductions, physical parameter decoder, accepted target c_star, natural domains and relative-PQ action in [S2](../canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md). The required supporting derivations are [configuration fields](FOUNDATION_CONFIGURATION_FIELDS_2026-09-07.md), [graph action](FOUNDATION_ACTION_GRAPH_2026-09-07.md), [neutral domain](NEUTRAL_DOMAIN_COMPLETION_2026-09-07.md), [source/radion variation](FOUNDATION_ACTION_VARIATION_2026-09-07.md), and [stationary quadratic decoupling](FOUNDATION_SMOOTH_STATIONARY_2026-09-08.md).

In particular, retain one metric g, b>0, all 312 coefficient scalars, both edge connections, the 18-coordinate junction sigma, all existing fermions, and the one relative PQ connection B with its one charged scalar Q. Retain s=1 and the common length ansatz

    ell_s=L0 b/4,  ell_l=L0 b,  G_e=g+ell_e^2 dr^2.

The inherited b is a single reduced geometric modulus on X. This construction does not prove that its chosen potential or the imposed common-radius truncation comes from an unrestricted local five-dimensional gravity theory. It imposes graph locality on the retained matter interactions; the reduced geometric-singlet action remains an explicit postulate. This distinction is needed if “primitive local parent” is intended to include the origin of the gravitational truncation itself.

Write c=(c_J,c_sF,c_lF), with orthonormal real Frobenius coordinates on each support. The dimensions are

| Support | Kinetic-matrix coordinates | Bridge/mass coordinates | Total |
|---|---:|---:|---:|
| Common junction J | 10 times 9 plus 36 | 5 times 18 plus 42 | 258 |
| Short far vertex sF | 2 times 9 | 0 | 18 |
| Long far vertex lF | 4 times 9 | 0 | 36 |
| Total | 180 | 132 | 312 |

The neutral Hermitian and symmetric 6 by 6 blocks are both supported at J, including their high/long sterile cross blocks. A coupling between the two incident edge traces at their common vertex is local. An interaction between either trace and a far-vertex field is not a primitive vertex interaction.

## 2. Explicit local scalar potentials

On every vertex v in {J,sF,lF}, supply its own fixed target tensor c_v,star from the already accepted Card/overrides, and set

    V_c,v = (m_C^2 M_F^2/2) ||c_v-c_v,star||_v^2,
    V_c,loc = V_c,J + V_c,sF + V_c,lF,       m_C,M_F>0.             (1)

Equivalently, (1) is the sum over the existing matrix fields of the Hermitian Frobenius square for H-H_star, the complex Frobenius square for each bridge difference, and the Frobenius square restricted to the complex symmetric neutral subspace. Off-diagonal coordinates use the same orthonormal real metric as S2. This does not replace that metric by an unweighted list of independent matrix entries.

Each potential density belongs to its named vertex. Its value and coefficients require no field or target tensor from another vertex. There is no old global normalization D_star involving distances to far-support orbit points. The equality of the three mass coefficients is a selected common input; separate positive masses could be used without changing the angle-independence argument below. The already accepted equal numerical target values on different supports do not identify their fields.

In Jordan variables the coefficient kinetic term remains

    -(M_F^2/2) sum_v ||d c_v||_v^2.

Equation (1) is nonnegative and has the unique coefficient minimum c_star. Its value and gradient vanish there and its Hessian is m_C^2 M_F^2 I_312. The old normalized product selector has exactly these same three jets at c_star: the factor ||c-c_star||^2 multiplies D_star plus terms of first and higher order in c-c_star. Thus the replacement preserves the old canonical coefficient mass m_C at b=1, the selected fermion quadratic operator, and the gauge/sigma kinetic and domain data. It changes cubic and higher coefficient-scalar interactions. Separately deleting the Wilson selector intentionally removes its Wilson-scalar stiffness; the entire S2 scalar Hessian is therefore not preserved. No claim that the changed scalar interactions were fixed by the old Card is made.

This potential explicitly supplies the orientation and eigenvalues of the target family tensors. It does not derive flavour, reduce the accepted target's independent parameter freedom, or implement the later symmetry-protected rank-one flavour candidate. Its purpose is to test the new locality restriction on a concrete, already specified quadratic graph. These are different selected branches.

The single-centre potential does not preserve the old artificially included deck/CP orbit of degenerate minima. That orbit had not been established as a symmetry of the complete S2 action, nor as gauge equivalence. No established gauge symmetry is broken by this change. If a genuine discrete symmetry of a separately completed action is required, one can instead form independent finite-orbit product potentials **within each vertex**, with each normalization using only that vertex's distinct orbit points. Such a choice generally adds independent mixed-vertex discrete minima and is a different model. It is not required or adopted here.

## 3. Gauge invariance uses the actual sigma

Keep the faithful groups

    G=(SU(3) x SU(2)_L x U(1)_6Y)/Z6,
    G_s=(SU(4) x SU(2)_L x SU(2)_R)/Z2,
    G_l=(SU(3) x Spin(5) x U(1)_6X)/Z6,
    K=(SU(3) x SU(2)_L x SU(2)_R x U(1)_6X)/Z6.

The junction gauge values remain independent K_s x K_l values. Sigma is a section with fibre (K_s x K_l)/G_diag, with local representative U equivalent to Uh for h in G. No smaller diagonal-only junction gauge group is substituted.

The c_v coordinates are gauge-singlet family-coefficient coordinates in their reference source supports. At J, their insertions are the existing G intertwiners dressed by

    A(U,c_J)=rho(U) A_ref(c_J) rho(U)^dagger,
    M(U,c_J)=rho(U)^(-T) M_ref(c_J) rho(U)^(-1).                 (2)

The first formula includes the actual positive K=L0 exp H insertions; the second includes the all-left symmetric neutral mass. The representative change U -> Uh is harmless because the reference tensors are intertwiners in their actual G supports. Under the independent left K_s x K_l action, (2) has exactly the covariance needed by the boundary fermion bilinears. At the far vertices, the family matrices multiply the identity on the respective full G_s representation or allowed Spin(4) summand, as already required by S2.

Equation (1) is a potential for the intrinsic singlet coefficient coordinates; it is independent of the representative U and globally well-defined in the admitted family chart. It is not the noninvariant instruction to hold dressed matrix components fixed while transforming U. All symmetrized kinetic terms, induced source-frame derivatives, the K derivative in the natural fermion row, and the conjugate neutral transport remain in the action. In particular, no extra sterile bridge, elementary Higgs or family connection is added.

Because K_s x K_l acts transitively on the sigma fibre, a potential for sigma alone that is invariant under this full local action is constant. The local singlet potentials do not fix a physical sigma coordinate by hand. A local normal A_r value also cannot furnish a primitive Higgs potential: arbitrary allowed normal derivatives of the gauge parameter give the remnant shift. The only relative Wilson variable comes from actual transport and endpoint reductions. Neither a primitive function of that transport nor the old kappa(w-w_star)^2 is present in S_loc.

The frozen family tensors can explicitly break continuous family rotations; passive family basis changes transform them together with the other tensors. There is no new spontaneous continuous-family orbit and no coefficient-sector Goldstone mode in (1). The existing gauge/sigma complex still has h0=9,h1=1 on a generic Wilson background and h0=12,h1=4 at the enhancement point. The physical Wilson modes remain classically flat. They and the gauge modes that change status at enhancement must remain in the full gauge/sigma determinant, not be added as separate elementary scalar determinants or discarded as heavy fields.

## 4. The remaining action and singlet matching

Retain S_YM, S_Sigma, S_F, S_PQ, S_mix, S_GHY and the scalar/Einstein kinetic terms from S2. Replace its potential by

    V_J,loc = b^2 [rho_Lambda + (3/4) M^2 m_r^2 (log b)^2]
              + V_c,loc
              + gamma_0 + gamma_1(b-1) + gamma_2(b-1)^2/2
              + Lambda_B^4 (b-1)^4/b^2.                       (3)

There is no coefficient product selector and no Wilson selector. The existing endpoint sources J0 and J1 couple only to the Q trace at their respective endpoints. Q is retained as a field; neither its solved energy nor a second complete Q determinant is appended to this action.

For fixed aligned positive source constants, eliminating Q only for the purpose of finding a static solution gives

    E_Q(b)=-[(J0^2+J1^2)coth(mL0 b)+2J0 J1 csch(mL0 b)]/m.

To retain the same matched b=1 flat reference and radial potential curvature, choose

    rho_Lambda=0,
    gamma_0=-E_Q(1), gamma_1=-E_Q'(1), gamma_2=-E_Q''(1).       (4)

The factor J0 J1 in the **generated** source energy is allowed: it arises by Q propagation. The status of (4) requires care. A primitive local density with three fixed singlet numbers gamma_i is local. Fixing those numbers by three global vacuum-matching conditions is also a legitimate parameter calibration; it does not turn (3) into a primitive Wilson potential. All three numbers are independent of the electroweak Wilson angle. However, they are not predictions of locality and are not separately local functions of arbitrary, independently variable endpoint source spurions.

If “no far-data import” is imposed on the parameter-selection rule as well as on the action density, (4) cannot be used to claim local derivation of the radius vacuum. The honest stronger-locality alternative is to leave gamma_i as independent singlet inputs and solve for the resulting radius. It need not be b=1, and the accepted b=1 numerical benchmark then need not apply. This report adopts the explicitly **matched singlet constants** interpretation, retaining the same selected radius inputs as S2 and supplying no fitted theta. That distinction is an input-cost boundary, not a hidden extra interaction.

With (4), c=c_star, flat base metric, zero odd fields, constant compatible sigma, flat graph connections of any admitted Wilson angle, B=0 and the actual source solution

    Q_b(r)=[J0 cosh(mL0 b(1-r))+J1 cosh(mL0 b r)]
              /[m sinh(mL0 b)]                               (5)

form a classical stationary family at b=1. The integrated potential and its full first functional variation vanish. Internal messenger profile stress need not vanish pointwise. The positive radial well and inherited barrier give local transverse stability and the existing small-radius lower-bound control; a unique global radius vacuum is not established.

## 5. Which Gaussian determinants can depend on theta?

The claim is made at the **same matched tree background** for every theta, in the same declared zero-temperature R4 Gaussian measure/domain prescription, with all graph towers retained. It concerns the real parity-even Gaussian energy; it does not settle a global fermion Pfaffian phase, the full quantum master equation, or absolute gravitational vacuum normalization. A finite-volume or thermal prescription is a distinct calculation.

### 5.1 Coefficient scalars

At b=1, use canonical phi=M_F delta c. Their quadratic operator is

    K_c(p)=p_E^2 I_312+m_C^2 I_312.                            (6)

Neither the potential nor the scalar metric contains theta. The possible b derivative of the Einstein scalar metric multiplies two coefficient fluctuations and hence first contributes at cubic order around constant c_star. Similarly V_c,loc has zero value and first derivative at its minimum, so there is no quadratic b-c potential mixing. A coefficient variation of a boundary fermion bilinear produces delta c times two odd fluctuations, which is cubic at the zero-fermion body. It is not a missing boson-fermion Gaussian mixing. Consequently the whole coefficient determinant cancels in a Wilson-relative ratio.

### 5.2 Radion and the real messenger amplitude

Keep their coupled operator. With beta=delta b, q=delta(sqrt(2) Re Q), and dot v_star=(partial_b sqrt(2)Q_b)|_1, its stiffness and kinetic form remain

    qform(beta,q)=integral_0^1 [L0^-1 |d_r(q-beta dot v_star)|^2
                         + L0 m^2 |q-beta dot v_star|^2] dr
                         +(3/2)M^2 m_r^2 beta^2,
    Mform=diag(3M^2/2,L0 I).                                  (7)

The normal row is d_r(q-beta dot v_star)=0 at both endpoints. Neither (7), the profile nor the row depends on theta. Positivity follows from the displayed square completion for m,m_r,M>0. Do not replace (7) by a free radion plus an independently Neumann real messenger, or add the profile-induced low-frequency radion kinetic term a second time. The coupled determinant cancels without requiring that false factorization.

### 5.3 PQ vector, phase and normal components

The complex Q is an SM singlet. Its nonzero real profile mixes the imaginary Q fluctuation with the relative PQ gauge/normal fields through |(d-iB)Q|^2. The physical compact PQ holonomy is part of this block, with its endpoint-identity gauge transformations and fixed endpoint source phases. These are not a free zero-source Q tower plus a separate axion.

The block and its profile-dependent natural/gauge-fixed domains involve only b,m,g5P,J0,J1 and Q_star. They have no electroweak Wilson transport. The local mixed term B wedge C3 begins at cubic fluctuation order at B_star=0 and F_SM,star=0, since C3 is quadratic in the SM curvature. It therefore gives no SM-PQ quadratic mixing here. The full PQ block, including the actual ghosts and its scalar mixing, has zero Wilson-relative Gaussian contribution.

### 5.4 Metric and diffeomorphism sector

Use Einstein variables g_E=b g. At this exact matched stationary body, all base derivatives vanish and U_tot=dU_tot=0. Varying the full integrated reduced action, including Q endpoints, therefore gives zero first-order matter stress. The quadratic harmonic metric operator decouples from matter, as in the cited stationary analysis. Matter's nontrivial internal profile does not invalidate this statement; dropping its endpoints or singlet matching would invalidate it.

The free metric and its diffeomorphism gauge factors are theta-independent. This cancellation is a comparison statement; it does not require claiming positivity of the unreduced Euclidean conformal factor or solving the absolute gravity measure. On a moving, curved or unmatched background the same decoupling need not hold.

### 5.5 Gauge/sigma and fermions

The SM graph connection is flat, but its transport enters the global boundary-value problem. Its full gauge/sigma/ghost operator depends on theta and must be retained. The scalar metric b dependence in gauge kinetic terms does not yield a quadratic b-gauge mixing at F_star=0; its first interaction with the linearized field strength squared is cubic. The sigma background has omega_mu=0, giving the analogous conclusion for its kinetic term. Sigma's gauge-coupled fluctuations are already in the gauge complex, not in (6).

All fermion quadratic data at c_star, b=1 remain those of the accepted physical Card with its quark overrides and full Real neutral pairing. Their theta dependence is exactly that obtained by transport in this graph operator. The neutral trace/Pfaffian magnitude weight must be taken from the completed Real domain; a separate charged copy, an uncoupled sterile determinant, or an undressed neutral cap would change the theory.

Endpoint counting can be treated without assuming constant individual kernel dimensions. For the paired full gauge complex A0=d^dagger d, A1=d d^dagger and every p>0, the positive spectra agree and

    Tr log(p^2+A1)-Tr log(p^2+A0)=(h1-h0) log p^2=-8 log p^2.

The full vector/normal/sigma/ghost Gaussian is consequently (3/2)Tr log(p^2+A0)-4 log p^2. The last term cancels in the Wilson-relative energy even when (h0,h1) changes from (9,1) to (12,4). Equivalently, after removing the theta-independent colour block the electroweak index is zero. This is the spectral-pairing justification for using the complete electroweak determinant at enhancement; it is not an assumption that each unpaired mode space stays fixed.

It follows, in the stated common real Gaussian prescription, that

    Delta V1(theta)=Delta V1,charged(theta)
                    +Delta V1,neutral-Real(theta)
                    +Delta V1,gauge+sigma+ghost(theta).       (8)

The angle-independent remainder cancels. In particular, the scalar, PQ and metric sectors are not missing competing **one-loop fixed-background angular forces** for this S_loc. They remain necessary for absolute energy, other observables, higher loops and relaxation.

## 6. Relaxation, robustness and the limits of this selection

Let chi denote the other physical scalar variables after gauge reduction, including the coupled radion/PQ block. If its tree Hessian H is invertible and positive with a gap independent of the formal loop parameter ell, write

    V(theta,chi)=V0(chi)+ell V1(theta,chi)+ell^2 V2(theta,chi)+...,
    chi(theta)=chi0-ell H^-1 V1,chi(theta,chi0)+O(ell^2).

Then

    V_rel(theta)=V0(chi0)+ell V1(theta,chi0)
       +ell^2 [V2(theta,chi0)
                 -(1/2)V1,chi^T H^-1 V1,chi]+O(ell^3).        (9)

Thus radial/coefficient/PQ relaxation cannot add a missing leading angular force under these hypotheses. Its first effect on the relaxed potential is second order, together with genuine two-loop contributions. The same statement applies to any other theta-independent, gapped local coefficient potential with the same minimum and accepted graph quadratic data: altering its stiffness leaves (8) unchanged. Choosing a stiffness of loop order, or a nearly flat additional physical direction, invalidates this expansion and requires a new coupled leading calculation.

Physical Wilson zero modes and gauge enhancement kernels are not included in the invertible heavy H. At an endpoint there are four Wilson tangent directions, so a one-coordinate second derivative is insufficient by itself for a fully reduced scalar Hessian claim. The complete gauge/sigma domain must be kept when approaching that point. Massless spacetime gravity and unbroken gauge modes also do not become invertible heavy scalars by notation.

No numerical ell=1 bound on displacement, Hessians, two-loop terms or all 312 scalar tadpoles is supplied here. Those bounds would be needed to turn formal perturbative persistence into a physical finite-coupling vacuum theorem. Locality does not fix the remaining target tensors, local masses, higher-derivative matching operators, or quantum counterterms. In particular, it does not prevent allowed local operator coefficients from affecting the Wilson potential at higher orders through propagation.

## 7. Interpretation of the next angular calculation

Equation (8) closes the **inventory** of the real one-loop Wilson-relative Gaussian energy for this explicit minimal local successor. A completed neutral calculation can therefore decide whether the accepted quadratic graph supplies a leading competing force; uncomputed coefficient, PQ or gravitational Gaussian determinants cannot be cited as an unspecified angular rescue for this background.

If (8) has a controlled stable generic interior minimum, it becomes meaningful to calculate its leading self-coupling relations and test the coupled expansion (9). If it favours only the symmetry-preserving endpoint, that is a failure of this selected local realization to dynamically select the desired generic Wilson vacuum at leading order. It would not be a no-go theorem for all local metric-bundle actions. Changing admitted quadratic input data, adding independently motivated local operators, or entering a regime with additional light scalar directions would define a distinct test.

The construction is analytic. It inherits the explicit Card decoder and previously derived domain formulas; it adds no new numerical scientific validation or interval certification. The support counts, Hessian agreement, covariance, Taylor-order separation and determinant cancellations are established by the displayed formulas and action expansion. This note does not claim a fresh independent proof of every imported action/domain result.
