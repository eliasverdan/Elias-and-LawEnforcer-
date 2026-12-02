# Exact carriers and intertwiners for a proposed common junction operator

9 September 2026. Independent representation audit. No numerical vacuum, fitting or spectral test is performed here. This note proposes an abstract common operator core and distinguishes it from an actual symmetry of the retained graph action. It changes no historical field inventory, Card, action or domain.

**Result.** The short and long physical sixteen-dimensional internal carriers are two restrictions of the same faithful irreducible representation

    H=(SU(4) x Spin(5))/Z2,          R=(4,4).                  (1)

An H-invariant map between two copies of R is a scalar identity. Its restriction and source projection give all six existing Dirac bridges, with the neutral bridge included and no Majorana term. This supplies a concrete construction of the common-bridge ansatz. It does not make H a symmetry of the existing source domains or fix a mass/kinetic relation. The intertwiner space expands from one complex dimension in the abstract H core to four under common K and six under actual G. Those additional local operators remain allowed by the current boundary symmetry.

The needed existing definitions are in [the full graph representations](UNIFIED_GRAPH_HIGGS_2026-09-07.md), [the field inventory](FOUNDATION_CONFIGURATION_FIELDS_2026-09-07.md), [the action and source conventions](FOUNDATION_ACTION_GRAPH_2026-09-07.md), [the physical neutral completion](NEUTRAL_DOMAIN_COMPLETION_2026-09-07.md), and [the reference action](../canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md). All representation counts below are for one family unless stated otherwise.

## 1. Four common-K blocks, with physical source chirality retained

Use K=[SU(3) x SU(2)_L x SU(2)_R x U(1)_(6X)]/Z6 and write the U(1) integer charge as a subscript. Define

| Block | K representation | Complex dimension | Short junction source | Long junction source |
|---|---|---:|---|---|
| A | (3,2,1)_1 | 6 | four-dimensional L | four-dimensional R |
| B | (1,2,1)_(-3) | 2 | L | R |
| C | (3,1,2)_1 | 6 | R | L |
| D | (1,1,2)_(-3) | 2 | R | L |

The short multiplets give

    (4,2,1) -> A+B,             (4,1,2) -> C+D.

The long multiplets give

    (3,4)_1 -> A+C,             (1,4)_(-3) -> B+D.

Thus their **physical internal gauge carriers**, before packaging their source components as all-left Weyl fields, are isomorphic:

    R_s|K = R_l|K = A+B+C+D.                                  (2)

This isomorphism reverses the chosen four-dimensional source chirality block by block, exactly as a Dirac bridge must. It does not assert that the source is one Weyl representation of dimension sixteen. Each original five-dimensional Dirac multiplet still has both bulk four-dimensional chiral components; the natural source polarization selects the indicated trace component.

The hypercharge embedding is 6Y=6X+6T_R^3. It gives

| K block | Restriction to G=[SU(3) x SU(2)_L x U(1)_(6Y)]/Z6 |
|---|---|
| A | q=(3,2)_1 |
| B | ell=(1,2)_(-3) |
| C | u=(3,1)_4 plus d=(3,1)_(-2) |
| D | N=(1,1)_0 plus e=(1,1)_(-6) |

All six physical G irreducibles are inequivalent. These are the physical u,d,e components; their right-source charge conjugates have the usual all-left conjugate representations.

## 2. An explicit maximal compatible isometry

Let F=C^4 with SU(4) decomposition F=F_c+F_e under SU(3) x U(1), where F_c has dimension three and charge1 and F_e has dimension one and charge-3. Let S=C^4 be the Spin(5) spinor with Spin(4) decomposition S=S_L+S_R, each of dimension two. Then both internal carriers are F tensor S, grouped in different orders:

    R_s=(F tensor S_L)+(F tensor S_R),
    R_l=(F_c tensor S)+(F_e tensor S).

With the inherited tensor-product inner product the canonical regrouping is

    T_0 : ((q_L,ell_L),(q_R,ell_R))
                -> ((q_L,q_R),(ell_L,ell_R)).                 (3)

Here L/R in the subscript denotes the Spin(4) summand, not the selected Lorentz source chirality. Equation (3) is a unitary permutation/association map, intertwines K, and reverses the physical source chirality through the table above. It preserves colour and both weak factors. There is no missing neutral channel.

Choose the opposite orientation if the bridge is defined from long to short; its map is T_0^dagger. Once common bases and this orientation are fixed, taking B=lambda T_0 ties all six **physical** bridge coefficients to one complex lambda. This is an actual possible map, not an attempted isometry between inequivalent carriers.

However, K alone allows

    T_K = t_A P_A T_0 + t_B P_B T_0
                    + t_C P_C T_0 + t_D P_D T_0,             (4)

where the four projectors are, in tensor coordinates,

    P_A=P_c tensor P_L,   P_B=P_e tensor P_L,
    P_C=P_c tensor P_R,   P_D=P_e tensor P_R.

Thus dim_C Hom_K(R_l,R_s)=4. K invariance forces lambda_u=lambda_d and lambda_N=lambda_e, but it does not relate those two values to each other, lambda_q or lambda_ell. A K-compatible unitary isometry allows four independent block phases. Under G, P_C and P_D each split into their T_R^3 projectors, yielding dim_C Hom_G(R_l,R_s)=6 and six independent block phases for an isometry. A general intertwiner permits six independent complex magnitudes/phases. Requiring one scaled isometry already adds a nontrivial restriction beyond gauge covariance.

For three unconstrained families, these complex dimensions multiply by nine, because each scalar block can be an arbitrary family map. With the previously selected unbroken common family U(3), Schur's lemma returns each family block to a scalar, leaving the one-family counts above.

## 3. The common H core exists, including the faithful quotient

Take H and R as in (1), with action a tensor b on C^4 tensor C^4. If a tensor b is the identity, both factors are scalar. The SU(4) centre is {1,i,-1,-i}; the Spin(5) spinor centre is {1,-1}. The only product-one pairs are (1,1) and (-I_4,-I_4). Therefore R is faithful precisely on the displayed quotient. Its external tensor product is irreducible, so

    End_H(R)=C I_16,
    dim_C Hom_H(R_l,R_s)=1,                                  (5)

and an H-invariant Hermitian form on one R is one real scalar times the fixed positive identity.

The actual short group embeds by

    [a,g_L,g_R] -> [a,diag(g_L,g_R)].                         (6)

The kernel on its covering group is exactly (a,g_L,g_R)=(-I_4,-I_2,-I_2) together with the identity, giving the existing G_s quotient. The long embedding is

    [g_3,b,z] -> [diag(z g_3,z^(-3)),b].                      (7)

For (7) to lie in the identity class of H, its two entries must both be epsilon times the identity, epsilon=+1 or -1. Hence z^3=epsilon, g_3=epsilon z^(-1)I_3 and b=epsilon I_4. These are exactly the six powers of

    (omega_3,-I_4,exp(i pi/3)),

the kernel already divided out in G_l. Thus (7) is an embedding of the actual faithful long group, not merely a Lie-algebra map. The intersection of the images (6)-(7) is the existing K: the SU(4) factor reduces to SU(3) x U(1), and the Spin(5) factor reduces to Spin(4), with the same inherited central quotient.

Consequently

    R|G_s=(4,2,1)+(4,1,2),
    R|G_l=(3,4)_1+(1,4)_(-3),                               (8)

exactly reproducing the physical Dirac internal field inventory. No new H connection, H gauge boson or fermion has been added by writing (1). At this stage H is an abstract organising group for a chosen operator before source projection.

## 4. Source projection breaks H and cannot be omitted

Let Gamma=P_L-P_R on the Spin(5) spinor, extended by the identity on F. To avoid confusing the two chiralities, denote Lorentz Weyl projectors by p_L,p_R and internal Spin(4) projectors by P_L,P_R. The source projectors are

    Pi_s=p_L tensor P_L+p_R tensor P_R,
    Pi_l=p_R tensor P_L+p_L tensor P_R.                      (9)

The generators of Spin(5)/Spin(4) do not commute with Gamma. Acting on a projected source with those generators moves it into the complementary trace space. Thus the source spaces and the full natural boundary domains are not H representations under the naive pointwise action. The retained junction gauge values are only independent K_s x K_l values, with the actual sigma and G reduction.

The distinction is visible in all-left notation. Define

    W_s=A+B+C*+D*,
    W_l=A*+B*+C+D=W_s*.                                     (10)

These are the all-left short and long source carriers. In particular the short all-left carrier restricts under G_s as (4,2,1)+(bar4,1,2); it is not (8). It is invalid to call that chiral sixteen the restriction of the H representation R in (1).

Indeed, Hom_K(W_s,W_l)=0: the four K irreducibles in W_s and the four in W_l are disjoint. This does **not** remove the Dirac bridges, because a two-left-Weyl mass is a bilinear, not a Hermitian linear map W_s->W_l. Its invariant pairing space is

    Hom_K(W_s*,W_l),    dim_C=4,                             (11)

and the corresponding G bridge space has dimension six. Direct Hom_G(W_s,W_l), in contrast, has dimension one, from the two sterile singlets alone; it accounts for the possible sterile cross kinetic term rather than all six Dirac pairings. Confusing (11) with direct Hom_K(W_s,W_l) would incorrectly prohibit all existing masses.

A preprojection invariant core nevertheless defines an allowed restricted operator. For example, projecting an ordinary cross-copy mass with internal identity gives

    -lambda [bar s_L T_0 l_R + bar s_R T_0 l_L] + h.c.,      (12)

where only the matching internal summands from (9) survive. Each term is an existing local Dirac bridge. It is a construction of coefficient ties from one chosen common core; it is not a proof that the projected action inherits H Ward identities.

## 5. Charge conjugation and the neutral Dirac map

Use charge conjugation on the right-sourced physical fields to obtain (10). In the existing all-left mass convention, the doublet-source bridge is conjugated and the singlet-source bridge is not. For the scalar core (12), the all-left pairs therefore carry

| Physical support | Short all-left slot | Long all-left slot | Symmetric all-left coefficient |
|---|---|---|---|
| q | q_L | (q_R,long)^c | lambda* |
| ell | ell_L | (ell_R,long)^c | lambda* |
| u | (u_R,short)^c | u_L,long | lambda |
| d | (d_R,short)^c | d_L,long | lambda |
| N | (N_R,short)^c | N_L,long | lambda |
| e | (e_R,short)^c | e_L,long | lambda |

This agrees with the current neutral loader: its active doublet all-left cross block is lambda_ell.conj(), while the sterile cross block is supplied in M_neutral6. For three universal families it gives

    M_N=[[0,lambda I_3],[lambda I_3,0]].                      (13)

The opposite cross block is the transpose required by symmetry, not a newly adjustable coefficient. Both sterile same-side Majorana blocks vanish for this projected Dirac core. Hermitian conjugation of the physical action and symmetric all-left pairing are different operations; making all all-left entries equal to the same complex number would transcribe (12) incorrectly. With real lambda this distinction is invisible numerically, which is why it should be kept explicit.

If dual SU(2) doublets are converted back to fundamental notation with an alternating tensor, corresponding order/sign changes are fixed basis maps on both fields and pairings. They do not supply independently adjustable relative bridge signs. The canonical map (3) uses the actual dual pairing and avoids hiding those conventions.

These statements concern charge conjugation needed for the source representation. They are not a proof of a physical CP symmetry or a strong-CP result. H invariance allows complex lambda. In a purely Dirac quadratic model its one common phase can be moved by a relative physical edge-family rephasing, but the effect of such rephasings in a regulated interacting theory with topological terms requires a separate audit.

## 6. Kinetic commutants and the remaining copy freedom

For one physical internal carrier, the Hermitian commutant dimensions are

| Covariance imposed before/source-compatible restriction | Hermitian dimension on one carrier |
|---|---:|
| H on unprojected irreducible R | 1 |
| K on A+B+C+D | 4 |
| G on q+ell+u+d+N+e | 6 |

For the two actual source systems, chirality is important. The full all-left carrier W_s+W_l has eight inequivalent K irreducibles, so its K-invariant Hermitian kinetic form has dimension eight. At G it has ten distinct nonneutral irreducibles and two identical sterile singlets. Therefore

    End_G(W_s+W_l)=C^10 + M_2(C),
    dim_R Herm End_G=10+4=14.                                (14)

The extra two real coordinates are the complex sterile cross kinetic term. They are allowed because the two sterile all-left fields have the same G representation and Lorentz chirality. This matches the original junction chart: ten nonneutral one-family kinetics plus one Hermitian two-by-two sterile block. Under the additionally imposed common physical family U(3), the two all-left sterile family representations are conjugate and fundamental, so that cross kinetic term is forbidden; the junction count then becomes twelve real scalar kinetic inputs, six on each side. The six far kinetic singlets give the earlier total eighteen.

The full symmetric mass-form count is likewise useful. K allows the four cross pairings in (11). G allows six Dirac cross pairings plus two additional sterile same-side Majorana forms, hence eight complex symmetric mass coefficients in the complete one-family chart. A Dirac core chooses the six-pair subspace; the common physical U(3) also forbids the two Majorana terms. No extra independent neutral bridge is added beyond the existing sterile cross block.

Even an actual H-invariant **unprojected two-copy** theory would not fix all normalizations. On R_s+R_l, Schur's lemma gives End_H=M_2(C) tensor I_16, not a scalar on the copy space. A Hermitian kinetic form has four real copy-space coefficients; a distinct mass operator has its own coefficients. After the complementary source projections (9), ordinary same-internal-index cross kinetic terms vanish and the two diagonal kinetic weights remain. The same-copy Dirac masses vanish on a single projected source, while cross-copy masses give (12). Hence the projected simple core retains at least

    kappa_s, kappa_l > 0,       lambda complex.              (15)

H ties the representation components **within** each weight but does not equate kappa_s with kappa_l, and it does not relate lambda to a kinetic coefficient. A unitary copy-exchange symmetry, fixed copy-space operator, mediator factorization or matching condition would be additional structure. A fixed invariant inner product defines how to call T_0 an isometry; it does not identify coefficients of operators with different derivative order.

## 7. What the existing sigma can and cannot accomplish

Write the existing junction sigma locally as U=(u_s,u_l) with u_s,u_l in K, modulo simultaneous right multiplication by h in G. For any G intertwiner T_0, including (3), define

    T_Sigma(U)=rho_s(u_s) T_0 rho_l(u_l)^dagger.              (16)

Under U->Uh, the factors cancel precisely because T_0 intertwines G. Equation (16) transforms covariantly under the independent left K_s x K_l gauge values, is local at the common junction, and remains unitary for an isometric T_0. No extra sigma field is needed merely to write lambda T_Sigma. The opposite mass block is its Hermitian conjugate, or its correctly charge-conjugated symmetric all-left form.

For a K intertwiner, (16) depends only on the relative K element u_s u_l^(-1), after using T_0 to identify the two K modules. It factors through

    (K_s x K_l)/G_diag -> (K_s x K_l)/K_diag.

The fibre is K/G, of dimension three. Thus this particular bridge does not depend on three of the eighteen sigma directions. Those directions are still present in the specified sigma kinetic/gauge sector. This blindness does not restore diagonal K as the unbroken group or remove any source/gauge condition. Promoting that restoration to a property of the whole theory would require changing the reduction and sigma/domain construction, not just selecting the bridge coefficient.

Similarly, embeddings (6)-(7) let the same formula be viewed as an H-core identity restricted to K-valued sigma data. The existing sigma does not range over a general relative H element, and the source projectors (9) are not H covariant. Actual independent H_s x H_l transformations would require an enlarged transformation/field space and covariant completion of the projector and boundary data. No such enlarged gauge symmetry or additional dynamics is silently included in this note.

Merely enlarging the sigma target to (H_s x H_l)/G_diag would **not** protect the common bridge. At its reference point the stabilizer would still be G. Every one of the six G intertwiners could still be dressed by the analogue of (16), now using H-valued representatives. The reference bridge space would remain six-dimensional. Adding the missing parent gauge bosons without changing this stabilizer does not turn that space into Hom_H.

One possible stronger construction would make diagonal H the actual unbroken group at the junction, with a link target (H_s x H_l)/H_diag, and place every H-breaking reduction, fixed projector or spurion a positive graph distance away. Then the junction-local internal intertwiner space could be Hom_H=C, conditional on a local regulator and the appropriate H Ward identities. This is a description of necessary ingredients for that particular protection mechanism, not a completed or unique parent theory. Finite propagation to distant breaking data can still produce nonlocal dependence in the generated boundary action and split physical spectra. Nor would local H invariance tie kinetic coefficients to mass coefficients or remove copy-space freedom.

Such a construction would materially change the retained graph. If both entire edges were extended to H gauge theories, the short gauge algebra would increase from dimension21 to25, adding four directions, and the long algebra from19 to25, adding six. A construction that extends H only in neighborhoods of the junction would instead require specified interfaces and their domains; the stated full-edge count should not be mistaken for a theorem that this is the only realization. The old short/long junction value reductions to K, the non-H-covariant source projectors (9), and the sigma stabilizer would all have to be removed, replaced or relocated consistently. Keeping any of them at the same junction would leave a local H-breaking tensor available. The old field/domain existence theorem and quantum claims would not automatically transfer to that changed theory.

## 8. Implication for the proposed next test

There is a concrete common local parent **operator core**: the faithful H irrep (4,4), its invariant inner product, two identified copies and the projected identity bridge. It produces all six existing Dirac entries with the correct physical source map. This is stronger and more specific than merely setting six unrelated numbers equal.

But the existing physical symmetry still permits the additional K/G projector operators (4) and their six-support refinements, together with independent kinetic coefficients and the other admitted local terms. Their absence cannot be inferred from Schur's lemma for a group that does not act on the projected domain. The next decisive audit is therefore whether a specified completion or matching principle forbids those terms and ties the independent copy-space kinetic/mass data. Without that step, the construction supplies a well-defined restrictive matching ansatz and testable internal equalities, not an unavoidable observable relation of the full graph framework.
