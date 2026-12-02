# Relative APS generation operator and no-cover gate (v94)

**Gate:** 340  
**Date:** 2026-07-20  
**Verification:** scripts/340_relative_aps_generation_operator.py

## Executive verdict

The bulk Haar-pushforward route is closed negative in the present geometry, not merely incomplete. The canonical boundary cover

\[
 p:S^3/Q_8\longrightarrow S^3/T^*
\]

does not extend over the index-carrying Wilson complement \(W\). Equivalently, the primitive boundary cover class does not lie in the image of

\[
 H^1(W;\mathbb Z_3)\longrightarrow H^1(\partial W;\mathbb Z_3).
\]

The manuscript's no-interior-\(\mathbb Z_3\)-equivariance theorem proves this by showing that an extension would produce a forbidden closed equivariant completion; its fixed-point index would fail algebraic-integrality in \(\mathbb Z[\omega]\). Hence there can be no single untwisted bulk operator on a threefold cover whose pushforward equals the three twisted APS operators.

There is nevertheless a strongest valid relative construction. One may form the direct-sum APS operator

\[
 \mathcal D_{\rm rel}^{+}
 =\bigoplus_{a=0}^2
 \left(D_{W,\chi_a}^{+}\widehat\otimes1_{V_{16}}\right)
\]

with block APS boundary condition. Its equivariant **index class**, after the external character action is declared, is

\[
 \operatorname{Ind}_{PS\times\mathbb Z_3}\mathcal D_{\rm rel}^{+}
 =[V_{16}]\otimes(\chi_0+\chi_1+\chi_2).
\]

This is the desired virtual \(3V_{16}\) class. It does not make three generations unconditional: selecting this direct sum as the physical matter operator is precisely \(P_{\rm cov}/G_{\rm prod}\), and the current vanishing theorems do not prove \(\operatorname{coker}D_{W,\chi_a}^+=0\). A spectral section controls a family of domains; it does not turn an index-one virtual class into a one-dimensional kernel.

Priority 3 therefore closes with a definitive boundary: **conditional relative three-generation operator — yes; bulk cover pushforward — impossible; actual three zero-mode families — analytically open.**

## 1. Topological extension obstruction

A connected principal \(\mathbb Z_3\)-cover of a space \(X\) is classified by a primitive class

\[
 [a]\in H^1(X;\mathbb Z_3)
 \cong\operatorname{Hom}(\pi_1X,\mathbb Z_3).
\]

Let \(i:M=\partial W\hookrightarrow W\). The canonical boundary cover extends over \(W\) if and only if

\[
 [a]\in\operatorname{im}i^*,
\]

or equivalently, by the long exact sequence of the pair,

\[
 \delta[a]=0
 \quad\text{in}\quad
 H^2(W,M;\mathbb Z_3).
\]

The established theorem

\[
 \nexists\ \varphi:\pi_1(W)\to\mathbb Z_3
 \quad\text{with}\quad
 \varphi|_{\pi_1(M)}:T^*\twoheadrightarrow\mathbb Z_3
\]

therefore says

\[
 \boxed{\delta[a]\ne0.}
\]

This is the precise obstruction class which earlier reports described informally as failure of the cover to extend.

## 2. Equivariant-integrality proof

If an extending free cover of \(W\) existed, gluing it to the \(D_4\) triality cap would give a closed \(\mathbb Z_3\)-equivariant spin\(^{c}\) four-manifold with two fixed points and free complement. The Atiyah--Segal--Singer fixed-point theorem would require, for \(g\ne1\),

\[
 \operatorname{ind}(g)
 =\frac{s}{3}(\omega^a+\omega^b),
 \qquad s=\pm1.
\]

For \(a,b\in\{0,1,2\}\), none of these values is an algebraic integer in \(\mathbb Z[\omega]\): in the integral basis \((1,\omega)\), the numerator coefficients are never both divisible by three. A character value of a finite-dimensional virtual representation must be an algebraic integer. Contradiction.

This also explains why the triality cap transfer must remain relative/APS rather than a closed equivariant index construction.

## 3. The relative direct-sum operator

For each character \(a=0,1,2\), let

\[
 D_{W,\chi_a}^{+}:
 H^1_{\rm APS}(W,S^+_{\mathfrak s_a})
 \longrightarrow
 L^2(W,S^-_{\mathfrak s_a})
\]

be the existing Fredholm APS operator. The boundary kernels vanish in the audited family, so the exact APS projectors are defined without a zero-mode convention:

\[
 P_{\rm APS}^{\rm rel}
 =\bigoplus_{a=0}^2P_{\ge0}(B_{\chi_a}).
\]

Tensor with the already-derived Pati--Salam carrier and take the finite external sum:

\[
 \mathcal H_{\rm rel}^{\pm}
 =\bigoplus_{a=0}^2
 L^2(W,S^\pm_{\mathfrak s_a})\otimes V_{16},
\]

\[
 \mathcal D_{\rm rel}^{+}
 =\bigoplus_{a=0}^2
 \left(D_{W,\chi_a}^{+}\otimes1_{V_{16}}\right).
\]

The boundary Haar expectation supplies the canonical positive metric and normalized trace on the three finite summands. Pati--Salam acts on \(V_{16}\); the finite character algebra remains external and adds no local gauge boson.

Since

\[
 \operatorname{Ind}D_{W,\chi_a}^{+}=1,
\]

index additivity and equivariant multiplicativity give

\[
 \operatorname{Ind}_{PS\times\mathbb Z_3}\mathcal D_{\rm rel}^{+}
 =[V_{16}]\otimes(\chi_0+\chi_1+\chi_2).
\]

Its complex representation dimension is \(16\times3=48\).

## 4. Why this is not a disguised bulk pushforward

The three summands are different relative spin\(^{c}\)/character problems. They are placed in one block operator by external direct sum. There is no interior deck transformation relating them and no untwisted operator \(\widetilde D_W\) with

\[
 p_*\widetilde D_W\simeq\mathcal D_{\rm rel}.
\]

The regular character is therefore an externally declared coefficient action, albeit one with a unique Haar metric. It is not the deck action of an interior cover.

This distinction matters:

- **boundary Haar pushforward:** canonical once the cover-field postulate is adopted;
- **relative direct sum:** mathematically well-defined once all three APS problems are selected;
- **bulk cover pushforward:** topologically impossible;
- **physical coexistence of all three blocks:** a field-content postulate.

## 5. Kernel versus index

For each block,

\[
 \operatorname{Ind}D_{W,\chi_a}^{+}
 =\dim\ker D_{W,\chi_a}^{+}
  -\dim\operatorname{coker}D_{W,\chi_a}^{+}
 =1.
\]

This permits every pair

\[
 (\dim\ker,\dim\operatorname{coker})=(1+n,n),
 \qquad n\ge0.
\]

The cap vanishing theorem proves

\[
 \ker D_{P,\rm APS}^{+}
 =\operatorname{coker}D_{P,\rm APS}^{+}=0
\]

and localizes the index on \(W\). It does not imply the corresponding cokernel vanishes on \(W\). No positivity estimate for the \(W\) curvature term or Kähler/Kodaira vanishing hypothesis has been supplied.

A spectral section is useful when a family of tangential operators crosses zero and one needs a continuous Fredholm domain. Here the fixed boundary kernels already vanish. Even in a family, a spectral section preserves the family index; it does not determine the separate kernel and cokernel dimensions. Thus it cannot close the physical zero-mode claim by itself.

## 6. Exact additional premises

The strongest three-generation statement requires three logically separate premises:

1. \(P_{\rm cov}\): physical boundary matter is the normalized finite-cover pushforward, so the regular external coefficient is selected;
2. \(G_{\rm prod}\): the Pati--Salam \(V_{16}\) is explicitly tensored with each selected relative APS operator;
3. \(V_{\rm cok}\): every selected block has vanishing cokernel, or an alternative theorem identifies the relevant chiral physical state space with the positive index bundle.

Under all three,

\[
 \ker\mathcal D_{\rm rel}^{+}
 \cong V_{16}\otimes(\chi_0\oplus\chi_1\oplus\chi_2).
\]

Only the carrier \(V_{16}\), the three index values and the boundary Haar metric are currently derived. The selection and analytic vanishing premises remain additional.

## 7. Strongest theorem

### Theorem (relative three-generation operator/no-cover dichotomy)

For the current \(E_6\)-cap/Wilson-complement geometry:

1. the primitive boundary \(\mathbb Z_3\)-cover class has nonzero connecting obstruction \(\delta[a]\) and cannot extend over \(W\);
2. consequently no single untwisted bulk cover Dirac operator can push forward to the three character-twisted APS operators;
3. the block relative operator \(\mathcal D_{\rm rel}^{+}\) is nevertheless a well-defined Fredholm construction with virtual index
   \[
   [V_{16}]\otimes(\chi_0+\chi_1+\chi_2);
   \]
4. its interpretation as three coexisting physical generations is conditional on \(P_{\rm cov}\) and \(G_{\rm prod}\);
5. its interpretation as three actual chiral zero-mode copies additionally requires \(V_{\rm cok}\), which is not supplied by the existing cap vanishing or spectral-section results.

Thus the generation programme has reached its sharp endpoint inside the current geometry: the regular boundary carrier is canonical and a relative \(3V_{16}\) index operator can be constructed, but an unconditional bulk-pushforward derivation is topologically excluded. \(\square\)

## 8. Programme consequence

There are only two honest routes forward:

1. adopt the relative boundary-matter postulates and treat three generations as a minimal physical axiom constrained by the canonical Haar correspondence; then focus on the predictive relations of Gate 338;
2. change the bulk geometry so that the boundary cover class extends, which is a new theory and must re-audit the equivariant-integrality obstruction, the APS indices and the Wilson sector.

Within v94, more cover, groupoid or spectral-section manipulations cannot remove the obstruction.
