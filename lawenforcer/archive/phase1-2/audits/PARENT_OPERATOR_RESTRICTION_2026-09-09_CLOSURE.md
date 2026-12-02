# Boundary closure of the proposed common parent operator

9 September 2026. Independent analytic audit. This note evaluates the candidate parent core (H=(SU(4)\times Spin(5))/\mathbb Z_2), with its (R=(4,4)) representation, against the **actual existing graph** and its moving junction sigma. It does not run a numerical vacuum search, calculate a graph beta function, or modify any selected action.

**Conclusion.** A parent-scalar kinetic or bridge tensor is a meaningful restriction at a specified matching scale. The existing graph does not supply an (H) Ward identity protecting that restriction. Its actual local junction data construct six independent support projectors, including an explicit up-sector projector. A local sigma-dressed up-bridge variation therefore respects all the retained gauge and classical family symmetries while departing from the common parent coefficient. Gauge exchange already has non-universal Casimir tensor structures. These facts establish absence of symmetry protection and an explicit allowed independent matching direction. They do **not** establish a nonzero divergent coefficient or a numerical running rate for this graph.

## 1. What the parent core does and does not imply

On an irreducible complex (R=(4,4)), Schur's lemma restricts an (H)-equivariant endomorphism to a scalar multiple of (I_R). Combining this with the declared unbroken common family (U(3)) restricts the corresponding family-and-parent tensor to (c I_R\otimes I_3). It can therefore motivate a common bare kinetic coefficient and, between identified copies of (R), a common bridge.

The actual graph has different bulk gauge groups on its two edges, marked inequivalent endpoints, fixed boundary reductions, chiral source projectors, and the existing junction sigma. It has independent (K_s\times K_l) gauge values at the junction; the stabilizer of a sigma representative is (G_{\rm diag}), where (G) is the faithful Standard Model group. Neither the full field/domain configuration nor its gauge connection is (H)-invariant merely because the retained matter components can be assembled into (R). A core coefficient proportional to (I_R) does not cause the endpoint projectors or gauge action to commute with all of (H).

For the present question, the relevant commutant is the one allowed by the actual junction reduction, accompanied by sigma dressing. The selected common core is a one-dimensional subspace inside a larger allowed boundary coefficient algebra. The inherited support and dressing statements are given in [the configuration inventory](FOUNDATION_CONFIGURATION_FIELDS_2026-09-07.md), sections 3–5, and [the local action](LOCAL_PARENT_ACTION_2026-09-09.md), sections 2–3.

## 2. Six projectors made solely from existing local gauge data

Use the ordinary hypercharge normalization (Q=T_L^3+Y). In a physical Dirac-family reference frame, the six supports in (R|_G) are

| Support | Colour, weak representation | (Y^2) | Complex rank per family |
|---|---|---:|---:|
| (q) | ((3,2)) | (1/36) | 6 |
| (u) | ((3,1)) | (4/9) | 3 |
| (d) | ((3,1)) | (1/9) | 3 |
| (\ell) | ((1,2)) | (1/4) | 2 |
| (e) | ((1,1)) | (1) | 1 |
| (N) | ((1,1)) | (0) | 1 |

Passing to an all-left charge-conjugate frame changes relevant signs of (Y) and conjugates colour representations, but leaves these squared charges and Casimirs unchanged. These projectors are not a choice of family direction.

With conventional fundamental generator normalization (\operatorname{tr}(T_aT_b)=\delta_{ab}/2), define on this admitted source space

\[
 C=\frac34\sum_{a=1}^8 T_{c,a}T_{c,a},\qquad
 W=\frac43\sum_{i=1}^3 T_{L,i}T_{L,i}.
\]

The fundamental/antifundamental colour Casimir is (4/3) and the weak-doublet Casimir is (3/4), so (C) projects onto all colour triplets and (W) onto all weak doublets. They commute with (Y^2). The six explicit projectors are

\[
\begin{aligned}
 P_q&=CW,& P_\ell&=(I-C)W,\\
 P_u&=C(I-W)(3Y^2-I/3),&
 P_d&=C(I-W)(4I/3-3Y^2),\\
 P_e&=(I-C)(I-W)Y^2,&
 P_N&=(I-C)(I-W)(I-Y^2).
\end{aligned} \tag{1}
\]

Substitution of the six rows of the table proves directly that these are orthogonal idempotents, have the stated ranks, and sum to (I_R). In particular they span all six scalar support directions. Equivalently, the six distinct eigenvalues of (Y^2) allow the same projectors to be constructed by Lagrange interpolation polynomials in (Y^2) alone. This is an algebraic statement about the actual admitted representation; it is not an assertion that every such polynomial first appears at one loop.

The generators in (1) specify the already given local (G) reduction. Their invariant sums are globally defined endomorphisms in the associated support bundles. No Wilson transport, far-end field, new family spurion or arbitrary nonlocal matching function has been introduced.

## 3. A fully local departure from the common bridge

Let (C_0:R_l\to R_h) denote the existing reference identification used by the proposed common bridge, restricted to its admitted matching source supports. Since it intertwines the actual (G) representation, (P_{u,h}C_0=C_0P_{u,l}). The reference variation

\[
 \Delta B_{\rm ref}=\epsilon P_{u,h}C_0\otimes I_3 \tag{2}
\]

changes only the up bridge, equally in all three families. It is a local junction bilinear on the two incident traces. In a physical Dirac frame its dressed coefficient is

\[
 \Delta B(U)=\rho_h(U_s)\Delta B_{\rm ref}\rho_l(U_l)^\dagger. \tag{3}
\]

The representative redundancy (U\sim Uh), (h\in G), cancels because (2) is a (G) intertwiner. Under independent left (K_s\times K_l) transformations, (3) transforms with the covariance of the actual two fermion traces. Thus it respects the full existing junction gauge action; it does not silently replace it by diagonal (G).

In the all-left description, embed (2) and its transpose into the corresponding symmetric mass block and use exactly the inherited transformation (M(U)=\rho(U)^{-T}M_{\rm ref}\rho(U)^{-1}). These are equivalent source-frame descriptions, not two additional interactions.

Adding (2) at the junction preserves the selected common parent core coefficients elsewhere and every actual gauge symmetry. It breaks formal (H) universality at a boundary whose admitted projector data already break (H). If an extra axiom forbids every dependence of bare boundary coefficients on those projectors, (2) violates that **extra axiom**; it does not violate graph locality, the existing family symmetry, or the existing gauge symmetry. This precisely identifies what a stronger restriction would have to enforce.

The same projectors give independent Hermitian kinetic variations on each high/long source support. The symmetrized kinetic density and the existing induced connection must be retained when coefficients vary; changing the scalar coefficient in that density does not justify dropping its derivative terms. At an unbroken family background the existing chart allows twelve real junction kinetic singlets and six complex bridge singlets. The six far kinetic singlets add up to the previously counted eighteen kinetic singlets and thirty real boundary-background coordinates. Gauge-forced ties inside a support remain intact.

## 4. Gauge tensor structures and the limit of the radiative conclusion

An exchange contraction with two colour vertices and a colour-scalar internal coefficient has the exact group factor

\[
 \sum_a T_{c,a} I_R T_{c,a}=C_3
   =\frac43(P_q+P_u+P_d), \tag{4}
\]

which is not proportional to (I_R). On a universal bridge, the corresponding intertwined contraction similarly gives (\lambda C_3 C_0). The colourless supports give zero in this contribution. Weak and hypercharge contractions give, respectively,

\[
 C_2=\frac34(P_q+P_\ell),\qquad
 Y^2=\frac1{36}P_q+\frac49P_u+\frac19P_d+\frac14P_\ell+P_e. \tag{5}
\]

Already (Y^2) distinguishes the up and down singlets. These are allowed local tensor structures, and the gauge-algebra operations on a universal identity generate directions outside its scalar span. They preserve family identity and therefore cannot be dismissed as violating common family (U(3)).

Equations (4)–(5) do not compute their coefficients. A loop amplitude is its group factor times graph-dependent propagators, source vertices, regulator and subtraction data; the complete answer can also involve sigma, normal components, bulk-to-boundary terms and other diagrams. Wavefunction coefficients alone are gauge- and field-normalization dependent. A calculation with the actual graph, Ward identities and a declared operator basis is needed before claiming a nonzero divergent coefficient, a definite beta function, or a physical ratio's running. In particular, this audit does not assert that the fixed graph's exact quantum corrections have already been proved to leave every proposed parent relation.

There is established precedent for boundary counterterms generated by bulk propagation. Georgi, Grant and Hailu explicitly calculate a one-loop fermion boundary kinetic counterterm in a five-dimensional Yukawa orbifold theory, their equations (3.6)–(3.7). That establishes the mechanism in their theory, whose domain and interactions differ from this graph. It supplies no coefficient for (2) here. [Primary paper: Brane Couplings from Bulk Loops](https://arxiv.org/abs/hep-ph/0012379).

Orbifold gauge calculations likewise distinguish bulk from boundary wavefunction effects and use the actual reduced boundary symmetry. They are relevant precedents, not a substitute for this graph's calculation. [Primary paper: Bulk and brane radiative effects in gauge theories on orbifolds](https://arxiv.org/abs/hep-th/0204223).

## 5. What would close the restriction

Write the selected coefficient family as (c=f(a)), with a small list of parent parameters (a). A claim of renormalization closure requires showing, in a specified scheme and modulo legitimate field redefinitions, that the computed counterterm vector is tangent to that family:

\[
 \delta c\in\operatorname{im} Df(a).
\]

An actual symmetry of the **whole boundary problem** could supply the needed Ward identities. Alternatively a specified ultraviolet matching construction could compute the coefficients of the projector operators and thereby replace their freedom with predictions. Merely writing one common (H)-scalar core operator does neither, because its required full-domain symmetry is absent.

This does not invalidate using a common bare coefficient at a declared finite cutoff or matching scale. Such a model can be calculated order by order with explicit matching conditions. It means that its universal boundary relation is an additional matching assumption until the independent local projector coefficients are fixed or excluded by a demonstrated mechanism. The present exact result is the explicit local freedom (2) and the lack of an existing protecting symmetry. Generation of that direction in this graph remains an open calculation.
