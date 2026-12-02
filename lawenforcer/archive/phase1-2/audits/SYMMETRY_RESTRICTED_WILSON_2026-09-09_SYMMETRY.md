# What a family symmetry actually restricts on the retained graph

9 September 2026. Independent analytic audit for the next restricted Wilson-vacuum test. This is a new branch, not a reinterpretation of the accepted Card. No numerical vacuum or spectral test is performed in this note.

**Conclusion.** An unbroken common family symmetry gives a well-defined, substantially smaller quadratic background-data family and exact degeneracy relations. It does not equate coefficients on inequivalent gauge representations or different vertices. A symmetric scalar potential can select the proposed body with a fixed positive coefficient gap. The numerical slice in which all six Dirac bridges have one common value is an additional explicit selection. It is useful for testing whether this matter content can generate an interior Wilson vacuum, but its inter-sector equalities are not predictions of family symmetry.

Sources for the graph-specific statements are [local parent](LOCAL_PARENT_ACTION_2026-09-09.md), [field inventory](FOUNDATION_CONFIGURATION_FIELDS_2026-09-07.md), [full gauge representations](UNIFIED_GRAPH_HIGGS_2026-09-07.md), [physical neutral completion](NEUTRAL_DOMAIN_COMPLETION_2026-09-07.md), and [reference action](../canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md). The results below are direct representation-theoretic deductions for these fields. They do not import a symmetry of the older numerical Card.

## 1. Precise common family action

Let a constant U in U(3) act in the fundamental family representation on each of the four physical five-dimensional Dirac multiplets Psi_L, Psi_R, Psi_q and Psi_l. Gauge connections, sigma, the reduced geometry and PQ fields are family singlets. This symmetry acts on family multiplicities, commutes with the existing gauge representations, and does not exchange multiplet kinds or graph supports. It is global, with no added family gauge connection.

The physical Dirac family convention matters. On the all-left sterile source space ordered as (high.Nc, long.N), the action is

    R_N(U) = diag(U*, U).                                      (1)

Using diag(U,U) on this all-left space would define a different transformation of the physical multiplets. In particular the old finite coefficient-orbit convention is not a proof of the symmetry (1).

Every ordinary Hermitian family coefficient transforms by H -> U H U^dagger; hence K=L0 exp(H) has the same covariance. Each physical Dirac bridge transforms by B -> U B U^dagger. In the neutral all-left presentation,

    H_N -> R_N H_N R_N^dagger,
    M_N -> R_N^(-T) M_N R_N^(-1).                              (2)

The latter is the coefficient transformation for the symmetric all-left bilinear. The sigma dressing and source-domain maps act on gauge/source indices and preserve this family covariance. Bulk transport, natural boundary rows, augmented boundary norms, and the physical neutral Real structure must all retain these transformations.

This is a classical and Gaussian symmetry audit. No regulated interacting family Ward identity, anomaly cancellation or nonperturbative exact global U(3) statement is proved here. Common SU(3) already suffices for the quadratic Schur-lemma conclusions below, including absence of an invariant symmetric two-fundamental Majorana form. Using its name does not dispense with a separate quantum audit.

## 2. The invariant quadratic background-data family has 30 real boundary parameters

At a body that leaves the common family group unbroken, Schur's lemma gives

    K_a = k_a I_3,                 k_a>0,                       (3)
    B_r = lambda_r I_3,            lambda_r complex.             (4)

There are sixteen ordinary Hermitian 3 by 3 kinetic supports and five ordinary Dirac bridges. Their coefficients remain independent across the already distinct supports.

For the two sterile source sectors, the fundamental and conjugate fundamental are inequivalent. Consequently

    K_N = diag(k_Nh I_3, k_Nl I_3),
    M_N = [[0, lambda_N I_3], [lambda_N I_3, 0]].               (5)

The neutral cross kinetic term vanishes. Both same-sector Majorana blocks vanish. The permitted opposite-sector symmetric block is the sixth Dirac bridge; it is not an extra seventh bridge. These statements follow from (1)-(2), not from arbitrarily dropping Majorana eigenvalues in a pre-existing neutral numerical matrix.

The resulting count is

| Invariant boundary datum | Real dimension |
|---|---:|
| Sixteen ordinary positive scalar kinetic coefficients | 16 |
| Two sterile positive scalar kinetic coefficients | 2 |
| Five ordinary complex scalar bridges | 10 |
| One sterile complex scalar bridge | 2 |
| Total | 30 |

This is a count before possible passive field-rephasing quotients. It is the invariant subspace of the 312-real-coordinate **quadratic background data**, not a claim that only thirty dynamical coefficient scalars remain. All 312 coefficient fluctuations can be retained. Nor is it a count of all allowed interacting or higher-derivative couplings.

Each of the four independent bulk mass matrices is also scalar, M_e=m_e I_3. Their four real numbers are not part of the boundary count. Existing representation-forced equalities continue to hold within a short G_s representation and a long Spin(5) spinor. Family symmetry imposes no new equality between m_PsiL, m_PsiR, m_q and m_l. Geometry, gauge densities, the sigma metric, singlet matching and all other invariant local coefficients remain separate inputs.

## 3. A local symmetric potential with a fixed positive gap exists

Choose any invariant target c_star of (3)-(5), and retain the support-local potential and coefficient kinetic metric

    V_c = sum_v (m_C^2 M_F^2/2) ||c_v-c_v,star||_v^2,
    L_kin,c = -(M_F^2/2) sum_v ||d c_v||_v^2,                 (6)

where the norms are the existing orthonormal real Frobenius norms, including the symmetric neutral subspace. Family transformations are orthogonal in these real coordinates; their fixed target makes (6) invariant. The positive kinetic decoder exp(H) is covariant. Both assertions apply also to (2), because R_N is unitary.

Equation (6) has a unique coefficient minimum and canonical coefficient Hessian m_C^2 I_312 at b=1. The whole common family group fixes that minimum. Thus there are no spontaneously broken family generators and no family Goldstones. Non-singlet coefficient fluctuations remain massive fields, not discarded gauge directions. Existing physical Wilson/gauge zero modes are separate and remain part of the full gauge complex.

In particular, the proposed numerical body

    all H_star = 0,
    all ordinary B_star = lambda I_3,
    M_N,star = [[0,lambda I_3],[lambda I_3,0]],
    all four bulk masses = 0,                                 (7)

with real lambda, is allowed. Here H_star=0 means physical K=L0 I in the reference decoder. A code that uses dimensionless K=1 must retain that unit convention. Setting every bridge to the same lambda, taking lambda real, setting all bulk masses to zero, and equating all kinetic coefficients are **additional choices of a numerical slice**. U(3) permits them but does not force them.

The actual registration also includes the common positive kinetic length kappa=1/10, with H_star=log(kappa) I, alongside kappa=1. Both are invariant fixed targets with the same coefficient Hessian; neither numerical value is selected by U(3).

Exact family symmetry of the action alone also does not force an unbroken vacuum: another invariant potential could spontaneously select a non-scalar family target. Equation (6) is the explicit ingredient that prevents that in this branch. Its positive m_C gap permits the already proved separation between the leading angular Gaussian energy and higher-order coefficient relaxation.

## 4. What is unavoidable at physical poles and in currents

At a fixed invariant background, the complete charged graph operator, including its Hilbert metric and natural domain, is

    A_r(theta) = a_r(theta) tensor I_3.                         (8)

This is an operator statement on the full intervals, not a finite-mode approximation. Every isolated pole in a given charge sector has a threefold family multiplicity. Pole residues are identical within that family triplet. A family-singlet charged current has the form j_rs tensor I_3, so it cannot connect different family labels. If three selected light quarks are the family copies of the same graph mode, their usual family mixing is unphysical within the exactly degenerate triplet; no nontrivial observable CKM mixing is generated.

The neutral operator (5) pairs into Dirac families. It does not give six independently weighted Majorana copies. Its determinant/Pfaffian multiplicity must still be taken from the physical neutral-domain proof. A statement that the entire matter angular determinant is twenty-four identical single-family Dirac copies additionally needs equality of the one-family operators in the chosen slice: 3 families times (one charged lepton + one neutral Dirac + 3 up colours + 3 down colours) = 24. This numerical coefficient is not implied by U(3) alone, which leaves the charged/neutral/quark operators a_r different.

These degeneracies are substantive physical restrictions, but fail as a realistic account of the observed nondegenerate charged families. A stable interior Wilson minimum would not remove them, because theta is a family singlet. Conversely, no inter-sector mass ratio follows from (8): changing lambda_u while keeping the other invariant coefficients fixed is symmetry allowed. To translate other potential or graph relations into observations requires identified light poles, positive normalized residues, physical current overlaps, the stated vacuum and matching prescription. Equality of coefficient matrices by itself is not a pole-mass calculation.

## 5. Why a single aligned flavour spurion does not solve the remaining problem

One must specify its transformation law. The established MFV framework treats the usual Yukawa-type spurions as the sources of flavour-symmetry breaking; it is a restriction on allowed flavour tensors, not a universal equality of the coefficients of all allowed operators. See [D'Ambrosio, Giudice, Isidori and Strumia, 2002](https://arxiv.org/abs/hep-ph/0207036). The following single-spurion restrictions are stronger special choices for this graph, not automatic consequences of standard MFV.

### One Hermitian adjoint

Let S=S^dagger transform as S -> U S U^dagger, and require every family coefficient to be a covariant function of S with no other flavour-breaking tensor. Then

    H_v = f_v(S),       B_r = g_r(S),       M_e = h_e(S).        (9)

The Hermitian coefficients have real spectral values; bridge values may be complex. All matrices diagonalize in one common family frame. Cayley-Hamilton permits degree at most two at a fixed three-eigenvalue S, with invariant-dependent coefficients.

For distinct eigenvalues s_i, define

    P_i(S) = product_(j != i) (S-s_j I)/(s_i-s_j).

The symmetry permits independently at each allowed support

    K_v = sum_i k_vi P_i(S),    k_vi>0,
    B_r = sum_i b_ri P_i(S).                                  (10)

Thus every diagonal kinetic or bridge spectrum can be assigned independently by interpolation. A shared spurion does not produce a mass-ratio sum rule unless its permitted functions/coefficient set are further restricted.

The full graph operator remains a direct sum over the three family labels. Charged currents preserve that label, even when the three masses differ. If one light mode of each label is selected, the resulting mixing matrix has no inter-family mixing, up to relabelling and phases. More generally the exact statement is absence of cross-label current elements; it does not assume absence of mixing with heavier modes within a label, nor exact unitary three-mode truncation. Degeneracies of S enlarge the unbroken subgroup and strengthen the restrictions. No claim that all possible flavour-diagonal CP effects vanish is needed.

### One bifundamental

A different precise option uses U(3)_short x U(3)_long and Y -> U_s Y U_l^dagger. Same-side kinetic/bulk tensors are functions of YY^dagger or Y^dagger Y; a bridge has the structure f_r(YY^dagger)Y, subject to its source orientation. A singular-value decomposition gives common short and long family frames for every such coefficient. It yields the same no-inter-family-current conclusion. Separate functions still interpolate independent diagonal values. With only this spurion, a surviving common family phase forbids sterile same-sector Majorana bilinears. Adding an independent symmetric Majorana spurion changes the restriction.

### One general complex adjoint is not an alignment principle

If instead T -> U T U^dagger is a non-normal complex adjoint, both T and T^dagger are allowed. Their noncommutative words generically generate the full matrix algebra. Explicitly, write T=A+iB with Hermitian A,B, let A have three distinct eigenvalues, and let every off-diagonal B_ij in its eigenbasis be nonzero. The allowed products P_i(A) B P_j(A) are nonzero multiples of all matrix units E_ij. Arbitrary matrices can therefore be expressed by allowed words with independently chosen coefficients. Merely counting this as “one spurion” does not reduce the available local matrix space. Demanding a low-degree polynomial, bounded coefficients or special representation is additional information.

The sharp aligned-class conclusion is therefore: at least two noncommuting Hermitian flavour directions, or equivalent extra flavour structure, are needed to generate nontrivial quark mixing. That is a useful obstruction, not a proof that two arbitrary spurions produce a predictive model.

These are algebraic statements about admitted background tensors. Implementing one dynamical spurion across different vertices would additionally require a primitive-local construction. A field at one vertex cannot be imported into a different vertex's bare density merely by writing a common symbol S. No such cross-vertex primitive interaction is used in the tested unbroken U(3) action.

## 6. Custodial and left-right proposals on this fixed graph

An ordinary internal symmetry commuting with the gauge action operates on multiplicities of each gauge representation. It fixes allowable tensor structures but does not fix the independent overall coefficient multiplying each invariant kinetic or bridge operator. Different derivative orders also remain different invariant operators. Equalities between inequivalent multiplets require a transformation that actually exchanges them together with the gauge/domain data, or an additional dynamical principle.

The short multiplets are (4,2,1) and (4,1,2) of G_s, while the long multiplets are (3,4,1) and (1,4,-3) of G_l. The edge groups G_s and G_l have different Lie algebras, and the retained edge lengths differ by four. There is no existing graph isometry/gauge automorphism that exchanges the short and long edges and their complete field data. A putative quark/lepton permutation similarly does not commute with the long colour and X representations. Consequently neither “universality” nor custodial terminology justifies tying all six bridge coefficients or all boundary kinetic coefficients.

At the long far boundary, (2,1) and (1,2) are inequivalent Spin(4) summands. Spin(4) invariance alone permits their two independent kinetic coefficients. An additional left-right exchange could tie them only if it extends to the entire action and domain.

The naive L <-> R factor exchange fails a necessary condition on the present junction sigma space (K_s x K_l)/G_diag. It takes the diagonally embedded SU(2)_L and Y=T_R^3+X reduction to SU(2)_R and T_L^3+X. These subgroups are not related by an inner conjugation of K_s x K_l: inner conjugations of its product algebra do not exchange the L and R simple ideals. Hence the proposed outer factor exchange does not by itself define a symmetry of the same fixed homogeneous space and reduction data. The full source polarizations and chirality map would also need checking. Restoring such a parity would require a changed/completed set of reduction data or additional fields; it is not a numerical equality to impose on the present Card and call symmetry protected.

This excludes that specified naive parity, not every conceivable enlarged or spontaneously broken custodial completion. Existing bulk Spin(5)/Spin(4) gauge structure supplies the ties already in the action. It does not by itself supply a full custodial theorem for the matched junction metric, spectra and observables, nor an unexplained relation tying flavour bridges to gauge couplings.

## 7. Recommended interpretation of the next test

Use (7) as a declared one-parameter slice inside the unbroken-family local action, retaining the full physical neutral and gauge determinants. Establishing an interior minimum anywhere on an openly stated slice would answer a structural question: the existing field content can support radiative interior alignment after local quadratic inputs are changed. A certified obstruction on a wider positive family would be even stronger. Neither outcome should be promoted to realistic flavour or to a relation selected by U(3).

If an interior minimum is found, first count the unused singlet coefficients in (3)-(5), and verify whether the proposed observable relation survives their allowed deformations. Selecting one numerical slice and eliminating its one parameter is a relation of that slice. The substantive next selection principle must justify why those other invariant coefficients are tied or irrelevant. This note identifies that remaining burden explicitly.
