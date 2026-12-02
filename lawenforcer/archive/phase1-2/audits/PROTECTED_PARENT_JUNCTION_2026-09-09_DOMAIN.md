# A protected H junction: explicit welded gauge and fermion domains

9 September 2026. New classical quadratic successor. This note does not modify S2, its Card, its 312-scalar action, or previous spectral results. It constructs a particular protected junction and proves the fixed-background graph operators self-adjoint. The primary construction is a **hard diagonal H gauge weld**, with two independent fermion source traces joined by an H-invariant Dirac bridge. It has no physical junction sigma. A soft H-link comparison is stated separately.

**Result.** Extend both complete edges to H=(SU(4) x Spin(5))/diag Z2, use R=(4,4) on each, weld their gauge bundles at J, and place G_s at the short far end and G at the long far end. The long-far G reduction is an explicit strengthening of the old K reduction: it moves the required SM breaking away from the protected junction. Uniform short-L and long-R junction source polarizations commute with H. The resulting augmented Dirac operator and paired gauge complex have complete eigenvalue-independent domains. At aligned Wilson transport the gauge kernel is the SM algebra and the four physical scalar tangent directions form one Higgs doublet. The free fermion kernel contains precisely one SM-plus-sterile chiral family per supplied family copy, including at arbitrary finite bridge lambda. This is an existence construction with selected inputs, not a spectrum fit, quantum anomaly theorem, or proof of a stable broken vacuum.

## 1. Geometry, representations and what changes

Take two compact intervals I_s=[0,ell_s] and I_l=[0,ell_l], ell_s,ell_l>0, each oriented from their common junction J at y=0 to its own far endpoint. The base for the spectral/variational construction is flat Lorentzian X; the Euclidean magnitude operator is obtained only after defining the Lorentzian Hamiltonian. Smooth fixed background connections may be included. No moving-radion or full nonlinear Einstein existence claim is made here.

Both edges carry a principal H bundle and a Dirac field in

    H=(SU(4) x Spin(5))/{(1,1),(-1,-1)},
    R=C^4 tensor C^4,   dim_C R=16.                           (1)

There are n_f family copies; n_f=3 is an input if retained. The quotient and embeddings are the faithful ones proved in [the representation audit](PARENT_OPERATOR_RESTRICTION_2026-09-09_REPRESENTATIONS.md). In particular,

    G_s=(SU(4) x SU(2)_L x SU(2)_R)/Z2 subset H,
    K=(SU(3) x SU(2)_L x SU(2)_R x U(1)_6X)/Z6 subset H,
    G=(SU(3) x SU(2)_L x U(1)_6Y)/Z6 subset K,
    6Y=6X+6T_R^3.                                          (2)

The hard weld is a fixed isomorphism T0 between the two H bundles at J. In identified frames T0=I_R. Allowed gauge transformations satisfy

    h_s(0)=h_l(0) in H,
    h_s(ell_s) in G_s,
    h_l(ell_l) in G.                                        (3)

Their normal derivatives at J remain independent. Hence the normal connection is not a gauge-invariant junction scalar. The tangential connections satisfy a_s,mu(0)=a_l,mu(0) in an identified fixed frame; globally this is the usual connection equality under T0, including its derivative if a varying representative of T0 is used. There is no old K-valued junction reduction, no fixed G projector at J, and no dynamical link coordinate being hidden as gauge fixing.

The actual H-breaking reductions are at distances ell_s and ell_l from J. Fixed far-source projectors and far coefficients have those same supports. The long-far G reduction is not silently relabelled as the old K reduction. Without this change the residual gauge group is larger, as quantified in section 7.

Extending the edge gauge groups adds four short and six long bulk gauge directions: 21+19 becomes 25+25. The old 18-coordinate sigma is removed in the hard-weld model. The bulk fermion internal inventory does not increase: the old short pair and the old long pair are exactly the two restrictions of R, so each edge still has 16 Dirac internal components per family. Their interactions and junction polarizations change. Old split bulk masses, source-dependent junction coefficients, numerical spectra and existence results are not inherited unchanged.

Choose positive invariant bulk gauge metrics rho_e on h=su(4)+spin(5), with independent positive coefficients rho_e,4 and rho_e,5 on its simple ideals. These are inverse five-dimensional squared couplings. A split coefficient on different generators of the same simple ideal would break H and is not allowed in the protected bulk neighborhood. Likewise choose a bulk mass

    M_e=I_R tensor m_e,

where m_e is a Hermitian family matrix. With an independently imposed common family U(n_f), m_e is a real scalar times I_family. H itself does not constrain family matrices. There is no claim that a one-complex-parameter family bridge follows from H without that extra family restriction.

## 2. H-compatible Lorentz source polarizations

Distinguish Lorentz projectors p_L,p_R from internal Spin(4) projectors P_+,P_- on R. The latter have rank eight each and obey P_++P_-=I_R. At J select

    short: x_s=L_s(0),       y_s=-R_s(0),
    long:  x_l=R_l(0),       y_l=+L_l(0).                    (4)

Every internal component on a given junction side has the same Lorentz source chirality. Thus the source projectors are p_L tensor I_R and p_R tensor I_R and commute with H. The old mixed choices p_L P_+ + p_R P_- and its opposite are not present at J. Merely moving their labels while retaining their junction domain would not yield this construction.

At both far endpoints use the old compatible mixed chirality pattern

    x_F=P_+ L_F+P_- R_F,
    y_F=P_+ R_F-P_- L_F.                                   (5)

This is notation for the direct sum of the actual left and right Weyl source spaces, not an unrestricted Lorentz sum. It commutes with G_s at short far and with G at long far. At long far the additional G-breaking selection is solely its declared geometric reduction and admitted coefficients; it does not require a new scalar projector field.

The polarization matrix Pi(P)=[[P,1-P],[-(1-P),P]] is unitary and preserves the canonical first-order Green pairing. Conjugating to a gauge that removes A_y transports the complete P, K, source frames and tangential connection. The fixed-polarization gauge with the actual A_y retained is sufficient for this construction and avoids omitting those induced terms.

## 3. Local boundary kinetic and bridge action

At J take positive kinetic lengths k_s,k_l and a complex bridge lambda:

    K_J=diag(k_s I_R,k_l I_R) tensor I_family,
    B_J=[[0,lambda I_R],[lambda* I_R,0]] tensor I_family.     (6)

For H alone these scalar family factors may instead be positive Hermitian k_s,k_l and an arbitrary complex family map Lambda, with the off-diagonal adjoint retained. Equation (6) is the common-family choice. The internal bridge space is exactly Hom_H(R_l,R_s)=C I_R; the kinetic coefficients remain two independent positive inputs. There is no mass/kinetic relation or copy-exchange symmetry unless additionally imposed.

In Lorentz notation the junction mass is -lambda bar(s_L)T0 l_R plus its Hermitian conjugate. Equation (6) is its Hermitian profile-Hamiltonian map. Same-side Majorana terms are absent: R is complex as an H module and has no invariant bilinear pairing R tensor R -> C. An ordinary cross kinetic term between these opposite Lorentz source chiralities is not supplied by (6).

At short far choose

    K_sF=k_s,+ P_+ + k_s,- P_-,       k_s,+,k_s,->0,

with scalar family identity, or allowed positive Hermitian family matrices. At long far choose independent positive lengths k_l,i on the six G irreducibles i=q,ell,u,d,N,e:

    K_lF=sum_i k_l,i P_i.                                   (7)

They commute with the source grading. Set B_sF=B_lF=0 in this definite successor. A sterile Majorana term at long far is permitted by G alone, but is forbidden by the selected common physical family U(n_f) acting fundamentally on both physical edge multiplets. Its two same-chirality family factors have no invariant bilinear. Adding one would therefore change the family-symmetry assumption as well as introduce a distinct far matching input and alter the sterile zero-mode conclusion. It is not an allowed operator within the selected common-family truncation.

Use the symmetrized five-dimensional Dirac action, its polarization term and the boundary action of [the graph-action derivation](FOUNDATION_ACTION_GRAPH_2026-09-07.md):

    S_pol=-(1/2) sum_endpoints integral_X (x†y+y†x),
    S_boundary=sum_endpoints integral_X
      [(i/2)(x† K s^mu D_mu x-(D_mu x)† K s^mu x)-x† Bx].    (8)

The boundary B at J joins the two independent traces. No fermion continuity condition is added. At constant coefficients (8) produces

    y+Bx=iK s^mu D_mu x.                                    (9)

For varying coefficients/source frames, the full extra term i D_mu(Ks^mu)x/2 is required, as in the original action; it is not a second separately added connection. The two independent fermion traces transform under the one welded H junction group. Both (6) and (8) are invariant. Their all-left representations are R and R*, with opposite source chirality. Consequently their formal perturbative H anomaly tensors cancel pairwise, tr_R T{T,T}-tr_R T{T,T}=0. This local representation check is not an anomaly/inflow/regulator theorem for the full graph.

## 4. Exact Dirac Green form and augmented self-adjoint operator

For each fixed smooth background, let D_e=d/dy+A_e,y and let the profile expression be

    D_int,e=[[0,-D_e-M_e],[D_e-M_e,0]].                      (10)

Inner products are antilinear in the first entry. On the maximal edgewise H1 domain, using (4)-(5), integration by parts gives exactly

    <psi,D_int phi>-<D_int psi,phi>
           =-<x_psi,y_phi>+<y_psi,x_phi>.                    (11)

The sum in (11) includes all four endpoint traces. Anti-Hermiticity of A_y and Hermiticity of M_e supply the interior cancellation. The junction gauge weld does not identify fermion values and therefore imposes no hidden restriction on the independent x and y traces. Their joint trace map is surjective onto the full source and complementary spaces.

Let K be the direct sum of all positive kinetic forms (6)-(7), and B the Hermitian map with the one junction block (6). Define

    H_K=[direct_sum_e L2(I_e; (R tensor C^n_f)_L
                                      +(R tensor C^n_f)_R)]
                                      plus (C^d,K),
    d=4 dim_C(R tensor C^n_f)=64 n_f,
    Dom D_K={(psi,v): psi edgewise H1, v=x(psi)},
    D_K(psi,v)=(D_int psi, K^-1[Bx(psi)+y(psi)]).            (12)

Boundary states are traces of the same fermions, not independently added four-dimensional species. The eigenvalue equation implies y+Bx=zKx only after eliminating v. The operator domain (12) itself is independent of z.

The boundary-state Green form is <x_psi,y_phi>-<y_psi,x_phi>, since B=B†; it cancels (11). To prove maximality, apply the adjoint identity to interior test functions, obtaining edgewise H1 regularity for the adjoint bulk component. Independently vary each complementary trace y and each source trace x. The coefficients of y force the adjoint boundary coordinate to equal x of its bulk component. The coefficients of x then force its boundary image to be K^-1(Bx+y). Hence Dom D_K*=Dom D_K and D_K is self-adjoint. Density follows by approximating arbitrary finite boundary coordinates with thin H1 endpoint profiles of vanishing bulk L2 norm. A first-order graph norm estimate controls the H1 norm; compact interval embedding and finite boundary dimension give compact resolvent.

This is a new application of the full Green-form proof in [the augmented-domain construction](COMMON_GRAPH_OPERATOR_DOMAIN_2026-09-07.md), with the new actual source maps and coefficient algebra. It is not inferred merely from Hermiticity of a momentum-dependent response matrix. Strict positivity of K and positive edge lengths are hypotheses. A singular zero-kinetic limit needs its own maximal-relation domain.

Let chi=diag(+I_L,-I_R) in the bulk and let chi_b be +I on left source slots and -I on right source slots. Then x(chi psi)=chi_b x(psi), y(chi psi)=-chi_b y(psi), [K,chi_b]=0 and {B,chi_b}=0. The augmented grading preserves (12) and anticommutes with D_K. Thus the flat one-particle Hamiltonian

    H(k)=D_K tensor I_2-chi_hat tensor(sigma dot k)

is self-adjoint and satisfies H(k)^2=D_K^2 tensor I_2+|k|^2. The two Pauli components are the physical spin multiplicity. A second unconstrained four-component spinor tensor would double it. Since this candidate is purely Dirac, no additional Nambu or neutral Majorana copy is introduced. A future far Majorana term, also abandoning the selected common-family symmetry, would require a correctly weighted Real completion, not the old neutral Card pasted into this changed domain.

## 5. Gauge value, flux and paired normal/ghost domains

At quadratic order about a flat background, use the positive gauge form

    a0(a,a)=sum_e integral_0^ell_e <D_e a_e,rho_e D_e a_e> dy,
    Q0={a_e in H1: a_s(0)=a_l(0),
                    a_s(ell_s) in g_s, a_l(ell_l) in g}.     (13)

Here a is any fixed transverse tangential component, D_e is the adjoint covariant derivative and the far conditions are understood in the actual transported reductions. The positive bulk inner product is sum integral <a,rho a>. Let E_e=epsilon_e rho_e D_e a_e, with epsilon=-1 at J and +1 at far. Variation of (13) gives

    a_s(0)=a_l(0),       E_s(0)+E_l(0)=0,
    P_g_s^perp a_s(ell_s)=0,  P_g_s E_s(ell_s)=0,
    P_g^perp a_l(ell_l)=0,    P_g E_l(ell_l)=0.              (14)

The projections can be taken in a fixed positive invariant reference form; rho remains inside E. This matters for the hypercharge generator combining the two simple ideals with potentially different couplings. The form is closed on its fixed linear trace subspace and densely defined. Its nonnegative self-adjoint operator is -D_e^2 on H2 functions with (14), and has compact resolvent.

In the full variational notation, define j_J by delta S_matter|_J=integral <j_J,delta A_J>. The Lorentzian natural row in the original action-current convention is

    E_s^mu+E_l^mu=j_J^mu,                                  (15)

with corresponding projected far matter currents. At the zero-fermion quadratic body these currents have no linear term, giving (14). Equality of gauge values and the sum-flux equation do not imply equality of fermion traces. They are separate variations of the selected action.

The complete free normal/ghost pairing is specified by one closed differential:

    d f=(D_s f_s,D_l f_l),
    Dom d={f_e in H1: f_s(0)=f_l(0),
                    f_s(ell_s) in g_s, f_l(ell_l) in g}.     (16)

Use the same weighted bulk inner product in degrees zero and one. Integration by parts gives d†v=-D_e v_e with domain

    v_e in H1,
    rho_s v_s(0)+rho_l v_l(0)=0,
    P_g_s rho_s v_s(ell_s)=0,
    P_g rho_l v_l(ell_l)=0.                                 (17)

The degree-zero operator A0=d†d is (13)-(14). The degree-one operator A1=dd† is -D_e^2 with (17) and the additional condition d†v in Dom d. Explicitly,

    D_s v_s(0)=D_l v_l(0),
    P_g_s^perp D_s v_s(ell_s)=0,
    P_g^perp D_l v_l(ell_l)=0.                              (18)

The closed differential yields both nonnegative self-adjoint operators, their paired positive spectra and their actual ghost/normal domains. Compactness follows from the same regular interval estimates. In a covariant free gauge fix, the four tangential components and the complex ghosts use A0, and the internal normal component uses A1. Equations (17)-(18) are conditions for those paired representatives; no independent gauge-invariant condition on A_y is appended to the nonlinear gauge group (3). In particular, imposing zero normal value at J would remove the physical Wilson mode and change this model.

There is no sigma equation in the hard-weld action. Treating a missing sigma as 25 additional independent scalar fields would double count a different model. The free gauge/BV pairing just defined does not prove an interacting quantum master equation or a physical measure at arbitrary backgrounds.

## 6. Exact aligned fermion zero modes and chirality audit

Use aligned transport, so A_y=0 and both far P_+ projectors agree in the common internal frame. Set m_s,m_l real scalars for the displayed profiles, retaining arbitrary finite complex lambda and all positive kinetic lengths. At spectral value z=0, bulk equations are

    L_e(y)=exp(m_e y)L_e(0),
    R_e(y)=exp(-m_e y)R_e(0).                               (19)

The far equations y_F=0 force R_s=R_l=0 on P_+ and L_s=L_l=0 on P_-. The two junction equations are, with the signs fixed by (4) and (6),

    -R_s(0)+lambda R_l(0)=0,
    L_l(0)+lambda* L_s(0)=0.                               (20)

On P_+ choose arbitrary a in P_+R tensor C^n_f:

    L_s(y)=exp(m_s y)a,
    L_l(y)=-lambda* exp(m_l y)a,
    R_s=R_l=0.                                             (21)

On P_- choose arbitrary b in P_-R tensor C^n_f:

    R_s(y)=lambda exp(-m_s y)b,
    R_l(y)=exp(-m_l y)b,
    L_s=L_l=0.                                             (22)

Every zero solution is of (21) or (22). There is no division by lambda, so the conclusion also holds at lambda=0. Positive K affects normalization but not the zero equations. With Hermitian family masses and a family bridge Lambda, replace exponentials by matrix exponentials and the two coefficients by -Lambda† and Lambda respectively; the same dimension argument holds.

Thus dim ker(D_K)|L=8 n_f and dim ker(D_K)|R=8 n_f exactly at alignment. For example, for a P_+ component i=q or ell, its positive normalization in the scalar-family case is

    N_L,i=integral_s exp(2m_s y)dy
          +|lambda|^2 integral_l exp(2m_l y)dy
          +k_s+k_s,+ exp(2m_s ell_s)
          +|lambda|^2 k_l,i exp(2m_l ell_l).                 (23)

The right normalization for i=u,d,N,e is

    N_R,i=|lambda|^2 integral_s exp(-2m_s y)dy
          +integral_l exp(-2m_l y)dy
          +k_l+|lambda|^2 k_s,- exp(-2m_s ell_s)
          +k_l,i exp(-2m_l ell_l).                          (24)

These norms show explicitly that the finite bridge distributes a chiral zero mode across both edges; it does not automatically lift it or create a second family. At lambda=0 the left modes reside on the short edge and the right modes on the long edge.

Under the unbroken aligned G, the left physical components are q_L+ell_L and the right components are u_R+d_R+N_R+e_R. Charge-conjugating the latter gives one ordinary all-left SM-plus-sterile family. The numerical chiral index is zero, since there are eight left and eight right components; the representation-valued chiral content is not vectorlike under G. This index does not derive n_f=3, does not guarantee masslessness at misaligned Wilson transport, and does not constitute an anomaly proof. Nonzero Wilson transport can pair these modes and changes the full KK spectrum. No spectrum or hierarchy is calculated here.

The index can also be read from the decoupled limit: the short edge has index +8 n_f because its J source is uniformly left and its far source has ranks 8+8; the long edge has index -8 n_f. The Hermitian odd bridge and bulk mass deformations preserve the total Fredholm index. The explicit solutions establish the stronger aligned kernel count for the chosen B_F=0 action.

## 7. Physical gauge group and Wilson-Higgs count

For flat connections and the hard weld, the holonomy along the path from short far through J to long far is defined modulo

    W ~ h_sF W h_lF^-1,       h_sF in G_s, h_lF in G.

Thus the physical space is the double coset G_s\H/G. The unbroken algebra at W is g_s intersect Ad_W g. At alignment this is g, dimension12. A generic Spin(5) Higgs displacement leaves colour and electromagnetism, dimension9. The SU(4) part of W can be removed by the full SU(4) contained in G_s; the remaining orbit problem is the standard action of SU(2)_L x U(1)_R on Spin(5)/Spin(4)=S4. Its generic orbit has dimension three, leaving one invariant angle. At either aligned endpoint its tangent complement has four real dimensions.

At alignment the four scalar directions transform as the real (2,2) of Spin(4), which under G is one complex weak doublet with Y=1/2. They are normal-connection modes in ker A1, not an elementary bidoublet added to the field list.

The exact Fredholm index of (16) is

    index d=50-25-(25-21)-(25-12)=8.                        (25)

One proof starts from two unrestricted derivative maps, whose index is 50, and imposes 25 independent junction-value equalities plus 4 and 13 far essential trace restrictions. Equivalently one solves the covariantly constant sections and complementary cokernel constraints directly. Therefore

    h0-h1=8,
    aligned: h0=12, h1=4,
    generic: h0=9, h1=1.                                   (26)

The h0 values come from the actual algebra intersection, not from index alone. Positive gauge couplings do not alter these kernel dimensions. At positive spectral value the A0/A1 multiplicities pair exactly. With an explicit zero-temperature R4 Gaussian prescription this implies, for p>0,

    Tr log(p^2+A1)-Tr log(p^2+A0)=(h1-h0)log p^2
                                             =-8 log p^2.  (27)

The kernel difference is constant across enhancement, even though h0 and h1 each jump. The identity controls multiplicity bookkeeping; it is not a new convergent determinant computation or endpoint mass prediction.

For comparison, retaining **K** at long far would give index=11, aligned h0=15,h1=4 and generic h0=12,h1=1. The larger generic algebra is su(3)+u(1)_X+su(2), not the intended SM broken group. Retaining the entire long **G_l** instead would give index=15 and h0=15,h1=0 everywhere: G_s\H/G_l is a point because those far groups break complementary factors. That alternative has no physical Wilson Higgs. These are diagnostic alternatives, not simultaneous sectors.

The old Higgs normalization and vacuum determinants cannot be reused: the hard-weld normal mode samples both new H edges and their new positive couplings. No angle is selected in the classical flat family. Its dynamical vacuum, masses and self-couplings require a fresh calculation for this operator.

## 8. Optional soft H link, kept separate

An alternative replaces the hard gauge weld with independent H_s x H_l junction values and a link U in (H_s x H_l)/H_diag, equivalently U in H with U->h_s U h_l^-1. It has 25 coordinates, seven more than the historical sigma. At J dress the bridge as lambda rho_R(U), retain the uniform source chiralities, and add

    S_link=-(1/2) integral_X <Omega_mu,F_Sigma^2 Omega^mu>,
    Omega=U^-1(d+A_s)U-A_l,                                (28)

with independent positive invariant coefficients F_4^2,F_5^2 on h's two simple ideals. These are extra inputs. Around U=1, writing its tangent as xi, Omega_mu=partial_mu xi+a_s,mu-a_l,mu. The quadratic natural rows and sigma equation are

    E_s^mu+F_Sigma^2 Omega^mu=0,
    E_l^mu-F_Sigma^2 Omega^mu=0,
    partial_mu(F_Sigma^2 Omega^mu)=0,                       (29)

up to the consistently included action-defined matter currents beyond the zero-fermion quadratic body. The nonlinear sigma equation uses the corresponding covariant derivative and bridge torque. It is not obtained by imposing both xi=0 and an additional normal gauge condition.

One precise paired differential has

    d_soft f=(D_s f_s,D_l f_l, f_s(0)-f_l(0)),

with only the far essential trace restrictions in its degree-zero domain. The degree-one junction coordinate has metric F_Sigma^2. Its adjoint domain has

    -rho_s v_s(0)+F_Sigma^2 eta=0,
    -rho_l v_l(0)-F_Sigma^2 eta=0,

and the far projected conormal conditions. This yields (29), the joint normal/sigma row, and nonnegative self-adjoint paired operators by the same closed-form construction. The index is 50-4-13-25=8, with the same physical kernel dimensions as (26), but the massive spectrum and sigma interactions differ from the hard weld. An infinite-stiffness interpretation of the weld would require an explicit operator-limit proof; it is not used to establish the primary domain.

This soft alternative has independent H_s and H_l boundary gauge actions. Its separate source-chirality anomaly and possible inflow/Wess-Zumino requirements cannot be dismissed by the diagonal cancellation quoted for the hard weld. The hard-weld primary avoids introducing that extra sigma sector; no full quantum consistency conclusion for either version is made here.

## 9. Protection achieved and obligations left

The primary junction now has an actual H-invariant field/domain/action configuration. The old locally available G projectors cannot be inserted as fixed junction tensors while preserving (3). Schur's lemma therefore applies to the **actual** primitive internal bridge and kinetic operators, not merely to an abstract core projected onto a symmetry-breaking source domain. Propagation to the distant reduced endpoints can still generate effective nonlocal dependence and split spectra. A local regulator respecting the full Ward identities is needed to turn the classical operator restriction into a counterterm-protection theorem.

The new action retains two independent kinetic coefficients, an independent bridge, bulk couplings/masses, positive lengths and far matching data. H does not connect different derivative orders. Nor does it protect arbitrary family identity without an additional family premise. This is a concrete reduction of local internal-species freedom, not a complete parameter prediction.

The fixed quadratic matter/gauge variational problem is closed by (4)-(18). The aligned light field content is audited by (21)-(27). A full scalar/radion/PQ successor, quantum measure and phase, boundary anomalies and inflow, higher-order local operators, stable Wilson vacuum, physical calibration and controlled observables remain separate work. In particular, retaining the old arbitrary 312 coefficient fields at J with their old G-supported insertions would reintroduce the H breaking this construction removed. They require an explicit relocation, a new covariant multiplet completion, or replacement in a later nonlinear action. No such change is hidden in this quadratic construction.

All results in this note are analytic constructions and counts. No numerical scan, observed input fit, reuse of old determinant values, or claim of a stable interior vacuum is made.
