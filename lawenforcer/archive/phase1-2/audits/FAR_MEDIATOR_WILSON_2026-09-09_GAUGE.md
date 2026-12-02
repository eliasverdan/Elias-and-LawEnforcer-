# Far-boundary mediator: gauge matching and geometric limits on its strength

9 September 2026. Independent operator and matching audit. The bulk is the transparent, common-trace parent of [the common-origin construction](COMMON_ORIGIN_WILSON_2026-09-09_CONSTRUCTION.md), with G_s at short far and G at long far. Add a vectorlike Dirac multiplet Q, in the complete restriction of R=(4,4) to G, at long far. There are three identical family copies. This is a real addition of physical fields. The audit derives group indices, identifies the location and loop order of the gauge threshold, and tests concrete geometric origins for the mediator's mixing. It performs no vacuum scan and changes no previous file.

**Result.** A complete degenerate Q family gives equal SU(3) and SU(2) gauge thresholds and a hypercharge threshold larger by 5/3. This pure-heavy contribution preserves common-trace 3/8 coefficient matching, but does not determine bulk density contrast or the independent source mixing. Positivity and self-adjointness permit arbitrarily strong mixing. In contrast, the exact modes of a free endpoint collar have gamma=|mu|^2/M below two, and a specific one-cell midpoint discretization gives gamma=2. Neither geometric realization produces an open momentum band with pK_F>1. For a massive scalar collar the correct general statement is a paired-response product bound; no universal bound on each separate response is asserted.

## 1. Actual far fields and the exact tree response

At the physical long boundary the gauge algebra is g=su(3)+su(2)+u(1)_Y. Retain the existing source chirality on each G irreducible: left on q and ell, right on u,d,N,e. A vectorlike Q supplies both Lorentz chiralities in every one of those representations. A source x_L couples to Q_R, and a source x_R couples to Q_L. The chosen common real mass M>0 and common mixing magnitude |mu| are additional restrictions beyond G covariance; G permits different masses and mixings on its six inequivalent summands.

For either source chirality, eliminating Q at Euclidean magnitude p>0 gives the exact positive source kinetic response

    K_F(p)=|mu|^2/(p^2+M^2).                              (1)

This one-source elimination does not supply an independent bridge to another graph trace. The covariant completion includes the accompanying gauge vertices and higher operators. A free rational momentum function alone is not that full interacting completion; general heavy-fermion functional matching makes this distinction explicit. [Ellis et al., The Fermionic Universal One-Loop Effective Action](https://arxiv.org/abs/2006.16260).

The full determinant is the determinant of the enlarged bulk-plus-Q operator. In a Schur representation it is

    det D_full = det D_Q det(D_bulk/source - A D_Q^-1 B).  (2)

At the flat Wilson background the pure four-dimensional D_Q determinant is theta independent: Q samples the local tangential G connection and no normal Wilson transport by itself. The mixed Schur factor retains the nonlocal angular dependence. Its cap can cancel out of a fixed-input *relative angular* determinant, but cannot be deleted when establishing the complete physical spectrum or locating its poles. A family triplet adds 48 ordinary four-dimensional Dirac internal components, with both Lorentz chiralities. There is no Majorana or extra Nambu half-weight. The vectorlike pairs cancel their perturbative local gauge anomalies.

The useful dimensionless strength and maximal response are

    gamma=|mu|^2/M,
    pK_F(p)=gamma (p/M)/[1+(p/M)^2],
    max_(p>0) pK_F(p)=gamma/2, at p=M.                   (3)

Consequently a strict band with pK_F>1 exists exactly when gamma>2. Its endpoints are p/M=(gamma plus-or-minus sqrt(gamma^2-4))/2. Equation (3) is a response criterion, not by itself a vacuum criterion. In the five-dimensional source normalization [mu]=mass^(1/2), so gamma is dimensionless.

## 2. Complete G indices: both Lorentz chiralities are required

The internal representation restricted to G is

    q=(3,2)_(1/6),   ell=(1,2)_(-1/2),
    u=(3,1)_(2/3),   d=(3,1)_(-1/3),
    N=(1,1)_0,       e=(1,1)_(-1).                        (4)

Use tr_fund(T^a T^b)=delta^(ab)/2 for SU(3) and SU(2), and the physical hypercharge Y shown in (4). Each row below is one ordinary Dirac multiplet, including its two Lorentz chiralities:

| Internal summand | T_3 including spectator dimension | T_2 including spectator dimension | tr Y^2 including all internal components |
|---|---:|---:|---:|
| q | 1 | 3/2 | 1/6 |
| ell | 0 | 1/2 | 1/2 |
| u | 1/2 | 0 | 4/3 |
| d | 1/2 | 0 | 1/3 |
| N | 0 | 0 | 0 |
| e | 0 | 0 | 1 |
| One complete R | 2 | 2 | 10/3 |

The representation trace already includes every internal multiplicity. It is not doubled again for Lorentz chirality; the standard Dirac loop coefficient supplies that multiplicity. Equivalently, in the normalized Abelian coordinate Y_1=sqrt(3/5)Y, all three internal indices are two.

The one-loop Dirac beta-function contributions per complete R are

    b_3=b_2=(4/3)2=8/3,
    b_Y=(4/3)(10/3)=40/9.                                (5)

For the three families these are 8,8,40/3. A calculation using only the original chiral source inventory would incorrectly halve the contribution of the added vectorlike fields.

## 3. The pure-Q threshold is far-localized

Normalize localized gauge coefficients as

    S_far,G = (1/4) integral_X
                  [z_3 F_3^a F_3^a+z_2 F_2^i F_2^i+z_Y F_Y^2].

With the connection convention placing the inverse gauge coupling in z, the pure-heavy leading logarithm is

    delta z_a = N_f T_a/(12 pi^2) log(Lambda^2/M^2)
                                      + finite matching. (6)

For N_f=3 and a common M,

    delta z_3=delta z_2=(1/(2 pi^2))log(Lambda^2/M^2),
    delta z_Y=(5/(6 pi^2))log(Lambda^2/M^2),               (7)

apart from the corresponding finite scheme-dependent terms. A useful expression fixing the normalization is the pure-Dirac vacuum-polarization coefficient

    delta z_a(q^2) = [N_f T_a/(2 pi^2)] integral_0^1 du u(1-u)
           log[Lambda^2/(M^2+u(1-u)q^2)] + finite terms,  (8)

where q is external Euclidean gauge momentum. Its zero-momentum logarithm uses integral u(1-u)=1/6 and gives (6). The common-trace ratios hold throughout this pure-heavy form factor when all masses and representations are degenerate.

Because Q is confined to long far, (6)-(8) multiply a *long-far localized* operator. They are not either edge's bulk density rho(y). Coupling Q to a bulk field through its trace does not move the support of its pure determinant into the bulk. Separate bulk densities and bare boundary gauge coefficients remain possible local matching data. Even known higher-dimensional spectra leave boundary gauge matching freedom unless extra assumptions remove it. [Contino et al., Running and Matching from 5 to 4 Dimensions](https://arxiv.org/abs/hep-ph/0108102).

If a localized gauge kinetic term is admitted as a leading action input, it changes the projected far flux equation. In Euclidean notation its allowed-channel row is

    P_G E_out + p^2 Z_G A_far=0,                          (9)

with the correct group-valued kinetic form and any associated boundary-state norm. The forbidden tangential values still satisfy the declared G reduction. A new leading gauge determinant must use (9); inserting a coefficient into an old Neumann determinant without changing its domain is incorrect.

The pure-Q coefficient is not automatically the full gauge threshold of the strongly mixed bulk-Q system. The second determinant in (2) has its own gauge dependence, heavy-light matching terms and vertices. Physical heavy gaps after mixing must be assessed in the full operator. The bare M alone does not prove a low-energy decoupling regime.

## 4. What is preserved by the common trace, and what is not fixed

For a common-trace bulk at the aligned background let E=integral rho(y)dy. Its zero-mode kinetic coefficients are g_2^-2=E and g_Y^-2=(5/3)E. Adding only the common degenerate pure-Q threshold gives

    g_2^-2=E+delta z_2,
    g_Y^-2=(5/3)(E+delta z_2),
    g_Y^2/(g_2^2+g_Y^2)=3/8.                              (10)

The SU(3) coefficient receives the same increment as SU(2). Thus this particular threshold preserves the common-trace matching ratio. It is a relation between declared kinetic coefficients, not a claim that the measured weak angle after symmetry breaking and running equals 3/8.

At a G boundary, symmetry permits independent z_3^(0),z_2^(0),z_Y^(0), as well as split heavy masses and mixings on (4). A complete degenerate R with one mass is an explicit restriction. The source mixing mu does not occur in the pure-Q threshold (6), whereas it enters (1) multiplicatively. Varying mu at fixed M and representation therefore changes the reflection strength (3) without changing the pure-heavy logarithm. No unavoidable relation between gamma and bulk gauge density follows.

There is also a loop-order distinction. With an ordinary nonzero tree gauge action, delta z from (6) is order hbar. Its insertion into the one-loop gauge vacuum determinant first changes the vacuum at order hbar squared. The tree-level Schur response (1), by contrast, belongs in the enlarged fermion one-loop determinant immediately. A purely induced gauge action or a resummed matching prescription requires separate power counting and a new leading boundary domain. These regimes cannot be silently mixed.

## 5. Positive operator completion does not bound gamma

The far resonator can be kept as a genuine local finite-dimensional Dirac system. Let x,y be the bulk source and complementary traces with Green form

    G_bulk(psi,phi)=-<x_psi,y_phi>+<y_psi,x_phi>.

Let q be the positive-norm boundary Dirac coordinate, H_Q its Hermitian off-diagonal mass matrix, and C its source-to-opposite-chirality mixing map. A convenient eigenvalue-independent realization is

    H_total=L2_bulk direct-sum C_Q,
    Dom D_total={(psi,q): psi in H1, y(psi)=-Cq},
    D_total(psi,q)=(D_bulk psi,H_Q q+C^dagger x(psi)).      (11)

The boundary contribution to the Green form is

    <q_psi,C^dagger x_phi>-<C^dagger x_psi,q_phi>,

which cancels the bulk form on (11). The unrestricted source trace and finite boundary coordinates give the usual maximality proof, so this is self-adjoint for every finite C and Hermitian H_Q. Its Hilbert norm is positive and contains no mu-dependent sign. Choosing C to select the opposite Lorentz chirality yields (1) after Schur elimination. This is an ordinary Dirac extension; no positivity of a fermionic mass matrix, whose spectrum naturally has both signs, is required.

Thus locality, a positive norm, Hermiticity and gauge covariance impose no upper bound gamma<=2. A sufficiently large mixing is not excluded by those principles. A bound must come from a more specific origin that fixes the relative scale of the contact, kinetic norm and intrinsic mass. Identifying that origin is materially different from selecting mu to obtain a useful momentum band.

## 6. Exact free-collar modes provide a specific stronger restriction

For a canonical massless endpoint collar of length delta with the same source chirality at its entrance and physical far endpoint,

    K_collar(p)=tanh(p delta)/p.                          (12)

There is an exact positive spectral resolution

    K_collar(p)=(2/delta) sum_(n=0)^infinity
                1/[p^2+((n+1/2)pi/delta)^2].             (13)

One derivation uses the boundary Green function of -partial_y^2+p^2 with Neumann condition at the entrance and Dirichlet condition at the far end. Its normalized eigenfunctions are sqrt(2/delta)cos[(n+1/2)pi y/delta]; their entrance residues are 2/delta. The explicit boundary Green value is tanh(p delta)/p, proving (13).

Each pole therefore has fixed data

    M_n=(n+1/2)pi/delta,
    |mu_n|^2=2/delta,
    gamma_n=4/[(2n+1)pi]<2.                              (14)

More strongly, for any positive subset of the exact spectral poles,

    pK_subset(p)<=pK_collar(p)=tanh(p delta)<1.            (15)

The conclusion is not limited to taking one pole. No exact positive spectral truncation of this free same-source collar generates the open band in (3). Retaining all poles restores the previously proved transparent-collar response and its full determinant caps.

Equation (13) represents the fermion entrance two-point function. Treating its modes as genuinely localized four-dimensional fields with arbitrary independent gauge vertices would not reproduce the entire resolved collar action. The actual modes carry inherited bulk gauge overlap integrals, normal-connection couplings and higher operators. One must retain or derive those as well before interpreting the pole representation as a complete common-origin gauge matching model.

## 7. One concrete free boundary site gives the limiting strength gamma=2

A specified one-cell midpoint discretization supplies a second explicit origin. Let a canonical massless cell of length delta have entrance values (L_0,R_0), far values (L_1,R_1), and the same-source far condition R_1=0. The real Euclidean midpoint equations are

    L_1-L_0=(p delta/2)(R_1+R_0),
    R_1-R_0=(p delta/2)(L_1+L_0).                         (16)

Solving them gives

    -R_0/L_0 = p delta/[1+p^2 delta^2/4],
    K_cell(p)=delta/[1+p^2 delta^2/4].                    (17)

This is exactly one positive Dirac resonator with

    M_cell=2/delta,
    |mu_cell|^2=4/delta,
    gamma_cell=2.                                        (18)

The normalization can be exhibited rather than guessed. Put l=(L_1+L_0)/2, r=R_0/2. Equations (16) become

    [[p delta,2],[2,-p delta]] [l,r]^T=[0,2L_0]^T.

With the positive cell norm delta(|l|^2+|r|^2), canonical site coordinates are sqrt(delta)(l,r). Their mass is 2/delta and their contact is 2/sqrt(delta), as in (18). The complementary trace is -R_0=-2r. The exact site Schur response is therefore (17).

The same midpoint rule supplies a concrete quadratic gauge counterpart. In a common transported frame its cell form is

    q_G=(rho/delta)|A_1-A_0|^2
                           +(rho p^2 delta/4)|A_1+A_0|^2.

Eliminating an allowed free far value gives N_allowed=rho p^2 delta/[1+p^2 delta^2/4]=rho p^2 K_cell. A forbidden far value A_1=0 gives N_forbidden=rho/delta+rho p^2 delta/4. The relative difference is dressed by the cell's gauge transport before using distinct endpoint frames. Thus this specified quadratic discretization correlates the two sector responses as well as fixing gamma. It is not a claim that an arbitrary boundary site has this gauge action or these matching coefficients.

Its pK_cell reaches one only at p=2/delta and is smaller elsewhere. It supplies no open sign-flip interval. This is a definite finite lattice model, not a discretization-independent theorem. It approximates the low-momentum free collar; the exact collar coefficient of p^2 in K is -delta^3/3, whereas (17) gives -delta^3/4. One must not call this approximation the exact continuum response or infer arbitrary high-momentum continuum spectra from its transfer. As a separate positive one-site boundary model, however, (17)-(18) are exact and show explicitly how a free geometric contact can fix gamma at the reversal threshold.

## 8. Massive collars require a paired constraint

For an arbitrary regular real scalar mass profile, use the positive Euclidean canonical collar transfer

    T=[[a,b],[c,d]],     ad-bc=1,     a,b,c,d>0  (p>0).

The same-source responses for the two opposite Lorentz source selections are

    pK_L=c/d,            pK_R=b/a.

Hence

    p^2 K_L K_R=bc/(ad)=bc/(1+bc)<1.                     (19)

An individual response can be large. For example a constant positive M on a long collar gives K_L(0)=[exp(2M delta)-1]/(2M), while the opposite response is correspondingly suppressed. Equation (19), rather than a separate bound on every massive-pole gamma, is the invariant statement supplied by parent-scalar propagation. It applies when the two source channels come from the same declared collar and mass profile. Assigning them unrelated pole residues abandons that relation and changes the microscopic inputs.

The full transparent-interval sign theorem continues to apply to a resolved scalar collar: its ordered transfer remains positive and unimodular. A generic far resonator with unrestricted mu is a different domain extension, as (11) makes explicit; it is not excluded by the transparent theorem merely because both descriptions have positive norms.

## 9. Consequence for the new vacuum target

The added far mediator can access a response band that the free geometric origins above cannot. That is a concrete change of operator structure, and its full fermion determinant must decide whether a stable interior vacuum actually occurs. No such vacuum is inferred here from gamma>2 alone.

The pure-heavy gauge threshold is a genuine correlated output of the specified representation and mass, but it does not fix the contact mu, remove far bare matching terms or create bulk density contrast. In the ordinary leading one-loop vacuum calculation it is also of higher insertion order than the exact tree Schur response. A successful common-origin restriction must therefore determine the strong far contact and the relevant gauge matching data from its microscopic action, while retaining the added modes and an appropriate perturbative prescription. Neither an arbitrary positive site nor an independently selected gamma is yet that determination.
