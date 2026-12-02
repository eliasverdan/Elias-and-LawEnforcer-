# Minimal separated flavour supports and their counterterm limits

9 September 2026. New audit of an explicitly proposed interaction restriction. It changes no Card, previous action, canon or manuscript. The construction uses the existing fields but does not attribute strict graph-vertex locality to the old coefficient potential. Companion checker/result: `FLAVOUR_LOCALITY_MINIMALITY_2026-09-09_CHECKS.py` and `_RESULT.json`, with twenty-one exact controls passing.

**Result.** In the fixed charged-map class defined below, three active matrix blocks on two flavour-bearing vertices are the smallest arrangement supporting the proposed mixed-scalar one-loop rank-lifting tensor while forbidding a direct local remote mass. The blocks are a rank-one junction bridge and the two existing short-far Hermitian kinetic fields. The complete geometry still contains three vertices and both edges; its Wilson chirality path also uses the long far end. This is a conditional lower bound for a specified mechanism, not a global minimum over all possible field identifications, neutral sectors, higher interactions or new actions.

## 1. Actual supports and the new restriction

`FOUNDATION_CONFIGURATION_FIELDS_2026-09-07.md`, sections 1--5, specifies two intervals I_s and I_l meeting at J, with distinct far ends F_s and F_l. Both short multiplets live on I_s:

| Multiplet | Gauge representation | Far vertex |
|---|---|---|
| Psi_L | (4,2,1) of G_s | F_s |
| Psi_R | (4,1,2) of G_s | F_s |

They do not live at different far vertices. F_s retains the full Pati--Salam group G_s=(SU(4) times SU(2)_L times SU(2)_R)/Z2. J and F_l have their specified reductions. The long multiplets carry the existing Wilson Higgs transport; no elementary bidoublet is added at F_s.

The active source blocks already exist:

- `junction_masses/charged/lambda_e` can serve as Y at J, with the other right-bridge backgrounds aligned as required by the declared flavour symmetry.
- `boundary_fermion_kinetics/short_far/Psi_L` is K_A=L0 exp(H_A).
- `boundary_fermion_kinetics/short_far/Psi_R` is K_B=L0 exp(H_B).

These are three independent matrix fields, not three numerical arrays reused as one field. The full inventory remains 23 matrix fields and 312 real coordinates. The actual kinetic insertions and source rows follow from `FOUNDATION_ACTION_GRAPH_2026-09-07.md`, equations (14)--(16).

The new restriction is that local flavour interactions at a vertex use only its own coefficient fields and the bulk field traces there. Non-singlet flavour information at another vertex must be communicated by retained graph propagation. In particular a J bridge coefficient may not be an arbitrary function of H_A(F_s),H_B(F_s). At F_s, however, H_A and H_B are co-located, so their symmetry-allowed mixed scalar potentials are local and must not be discarded.

This rule is not a consequence of the current field inventory. The c fields were defined on the common four-dimensional base X with labelled boundary couplings. The old product potential V_C(c) mixes all supports and must be replaced, for example by a sum of vertex potentials with the stated local field content. The Wilson selector is already nonlocal along I_l. Its treatment and any other nonlocal interaction need a separate explicit decision; merely calling the coefficient fields localized does not make the old action graph-local. The bounded communication claim below is for the retained matter sector on fixed positive metric/radius backgrounds. Shared four-dimensional gravitational/radion fields and a full interacting regulator have not been proved to preserve a stronger all-sector locality principle.

## 2. Why the short far end forbids a local cross mass

A cross bilinear between Psi_L and Psi_R transforms under the local gauge group as

    conjugate(4,2,1) tensor (4,1,2) = (1+15,2,2).

It contains no gauge singlet. Equivalently, the SU(2)_L center acts with opposite signs on the two multiplets, so every such bilinear is odd. The existing F_s coefficient scalars are family matrices and gauge singlets. Gauge adjoints, their covariant derivatives and the radius cannot compensate the missing doublet representations. Thus a local chirality-changing bilinear dressed only with these F_s fields is forbidden. A transported junction/long Higgs insertion could compensate it, but that would be a nonlocal graph operator, not an allowed local F_s counterterm under the new rule.

This is a statement about bilinears and the declared background. It does not forbid gauge-invariant four-fermion operators, other allowed local currents, or a new gauge-breaking condensate. Those possibilities are not silently excluded from a general EFT.

At J the existing bridges have their actual sigma-dressed source supports. A flavour composite H_B Y H_A is covariant in the same right-bridge support if all three matrices are local there. It needs no new gauge representation. Co-locating the noncommuting flavour data with Y would therefore admit a local coefficient of that form and lose the proposed locality protection. Strict vertex locality excludes importing the actual F_s matrices into this J counterterm. It does not exclude local J composites built from genuinely local J fields.

## 3. The defined minimality class

The lower bound is restricted to the following choices:

1. Keep the existing charged bridge and exponential kinetic maps and their independent field supports; do not identify the two far matrices or add a new map coupling one field to both source slots.
2. Use one rank-one non-singlet right-bridge background Y at J and otherwise family-universal/locally aligned data there.
3. Place additional independent family orientations only in the two original F_s kinetic fields.
4. Seek the first mixed-scalar one-loop communication channel, with a covariant local scalar potential and no independently inserted local chirality-breaking mass source.

For Y mapping family space A to B, let P_A and P_B project onto its two-dimensional kernels. If only the A-side far field is nontrivial, the opposite U(2)_B symmetry remains and a mass map still has rank at most one. The same argument applies with the sides exchanged. A wavefunction correction has the form A Y+Y B at first order and obeys

    P_B (A Y+Y B) P_A = 0.                            (1)

Positive invertible canonical normalization cannot change rank. Both remote source sectors must therefore participate to obtain the proposed first-order mass on the two tree kernels. With the original independent maps, this needs Y,H_A,H_B: three active matrix blocks. A single common Hermitian field coupled to both kinetic slots, a suitable neutral six-by-six source, alternative operators, or a different flavour representation is outside this lower-bound class and could change its count.

For locality to forbid the local composite, the chirality spurion and additional orientation data must occupy distinct flavour supports. The existing pair J,F_s achieves that two-support lower bound. The original long sector and F_l cannot be removed: the selected electroweak chirality conversion uses the Wilson transport/reduction data. Thus the proposal uses two flavour-bearing vertices of the existing three-vertex graph, not a new two-vertex geometry.

## 4. Tree rank and a genuine rank-lifting tensor

The exact boundary equations contain K through lambda K in the mass characteristic, or through the external covariant derivative. At lambda=0 the full characteristic is independent of every boundary K. Consequently arbitrary positive, noncommuting H_A,H_B backgrounds cannot by themselves lift the existing zero-mode kernel at tree level. This is stronger than a three-mode normalization argument: it uses the unreduced source equations.

A mixed one-loop channel can instead have a chirality-changing tensor

    delta M = I_AB T_B Y T_A,                         (2)

where T_A,T_B are derivatives of the actual kinetic maps in correlated scalar directions and I_AB includes momentum, source normalization and full graph propagation. Equation (2) is a permitted tensor structure, not by itself proof that its complete coefficient is nonzero. Its genuine first-order light-mass test is P_B delta M P_A != 0.

For example set Y=e3 e3^dagger, T_A=E13+E31 and T_B=E23+E32. These are Hermitian far insertions and

    T_B Y T_A = e2 e1^dagger,
    rank(Y+t T_B Y T_A)=2 for t!=0.                   (3)

The 2-by-2 minor on rows (2,3), columns (1,3) equals t. Neither a left-only nor right-only insertion gives this result. This explicitly distinguishes a possible second mass from a normalization correction. The useful basis-independent condition is that both insertions move the occupied line of Y in their respective family spaces; comparing a commutator of H_A and H_B in different family spaces is not itself invariant.

An equally admissible witness uses rank-one far projectors C_A,C_B with a nonzero overlap, strictly between zero and one, with the occupied lines of Y. The suggested C_A=C_B=projector[(e2+e3)/sqrt(2)] satisfies this condition. These are fixed witnesses until their relative orientations have been selected by a complete vacuum calculation.

## 5. A local mixed scalar channel needs no new bidoublet

H_A and H_B transform by conjugation under separate family groups. A term Tr(H_A H_B) would require an extra identification of those spaces and is not generally invariant. Products of separate traces are invariant. For canonical Hermitian fields F_A,F_B, a local example is

    V_mix = chi [Tr(F_A^2)-v_A^2][Tr(F_B^2)-v_B^2],   (4)

alongside positive individual norm potentials. Around nonzero reference norms, (4) correlates radial fluctuations. If the individual norm terms are a_A[Tr(F_A^2)-v_A^2]^2 and a_B[Tr(F_B^2)-v_B^2]^2, their radial Hessian is

    [[8 a_A v_A^2, 4 chi v_A v_B],
     [4 chi v_A v_B, 8 a_B v_B^2]].                   (5)

It is positive for a_A,a_B>0 and chi^2<4 a_A a_B. This establishes a mixed scalar propagator without adding a gauge bidoublet or a third far field. It does not select relative family orientations with respect to the remote Y.

For a positive two-real-scalar squared-mass matrix [[m_A^2,mu_AB^2],[mu_AB^2,m_B^2]], the Euclidean cross propagator is exactly

    G_AB(p) = -mu_AB^2 /
       [(p^2+m_A^2)(p^2+m_B^2)-(mu_AB^2)^2].          (6)

It falls as -mu_AB^2/p^4. The actual derivative vertex is obtained by varying the symmetrized boundary kinetic action; both momenta and the source-frame terms matter. An arbitrary nondifferentiated four-dimensional Yukawa must not replace it. The independent radiative-mass calculation evaluates that vertex and its seagulls; this minimality note does not substitute its auxiliary algebra for that calculation.

## 6. What graph separation can and cannot make finite

An F_s cross mass must communicate with the chirality-converting junction/long sector. The fermion line therefore travels a positive graph distance. At fixed positive length, a suitable Euclidean resolvent bound has a polynomial prefactor times exp(-p d), with d>0; the out-and-back short segment alone has length 2 ell_s. The actual Wilson conversion can impose further long-edge travel. When such a bound is established for the complete source-domain propagator, every polynomial ultraviolet numerator is integrable:

    integral_0^infinity p^n exp(-2 ell_s p) dp
        = n!/(2 ell_s)^(n+1).                        (7)

This is the mechanism for ultraviolet finiteness of the isolated communication channel. A finite graph-mode truncation would not prove it, and taking ell_s to zero is not uniform. The numerical coefficient and any infrared limit require the actual graph resolvent, not only (7). At higher loop order local divergent subgraphs must first be subtracted; separation of the remaining diagram is not a proof of all-sector renormalizability.

Finiteness does not remove all local matching data. The mixed scalar couplings and scalar masses in (4)--(6) are allowed inputs. Local F_s current-current operators with H_A,H_B insertions are also compatible with the full Pati--Salam symmetry. Their loop contractions can use the same nonlocal chirality path. Their finite coefficients need an EFT truncation, matching prescription or quantitative suppression bound. Local J kinetic/coefficient fields remain dynamical; communication can induce nonuniversal reference shifts there. Any claim beyond the isolated leading channel must retain those fields, counterterms and induced shifts.

Therefore the defensible conclusion is that locality forbids the direct local mass counterterm carrying the remote orientation and can render a specified first communication coefficient finite. It is not that all higher coefficients, scalar scales or the final physical mass ratio have become parameter-free.

## 7. Relative orientation remains a consequential vacuum problem

The local F_s potential can select the spectra/ranks of its fields, but independent family invariance leaves their orientation relative to Y classically flat. The numerical interior-projector witness is not thereby a coupled stationary quantum vacuum. Vacuum diagrams communicating through the graph can align or misalign these data and must be included before claiming a dynamical mass mechanism.

There is a useful conditional warning in the weak-Y limit. Suppose Y=y b a^dagger is rank one, C_A,C_B are rank-one far projectors, remaining family data are universal, and the regulated or subtracted quadratic coefficient in y exists. Every unperturbed A propagator has family form G0+G1 C_A, and similarly on B. At order |y|^2 a closed fermion loop thus depends on the orientations only through

    V_2 = A0+A1 x+A2 z+A3 x z,
    x=a^dagger C_A a, z=b^dagger C_B b, 0<=x,z<=1.    (8)

Spin, gauge and full graph factors determine the coefficients but do not change this bilinear dependence. Equation (8) is a convex interpolation of its four corner values, so it has a minimum at a corner. An interior minimum with both x,z strictly between zero and one is possible only if all four corner values coincide, leaving this leading order flat. At every corner the far projectors preserve or annihilate the occupied Y lines, and the projected tensor in (2) vanishes. Boundary-flat cases also have one such vanishing side.

Thus generic leading weak-Y vacuum alignment can eliminate the rank-lifting witness. This is a bounded expansion argument, not an evaluation of the complete determinant at the registered finite bridge value. Higher orders, additional interactions or other fields could change the orientation potential; they must be computed and their parameters counted. The construction presently establishes an available communication channel in a minimal fixed-map class, not successful dynamical selection of small masses and realistic mixing.

## 8. Reproduction and scope

Run the companion checker for twenty-one exact gauge-center, null-space/rank, zero-spectral-row, mixed-scalar, exponential-moment and leading-orientation controls. The independent graph/radiative notes supply the actual propagator and loop coefficient. No neutral-six-component, PQ, bulk-flavour, alternative-field-identification or new-representation construction has been exhaustively classified. No global minimum, full quantum locality theorem, phenomenological fit or UV completion is claimed.
