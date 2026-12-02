# Basis-compatible audit of the cubic-root CKM/PMNS factorization

## Executive result

The factorization proposed in arXiv:2312.01525 contains one exact and useful
match to the regular-generation $Y^{14}$ framework:

\[
 D_{Z_3}=\operatorname{diag}(\omega^2,\omega,1)
 =P\,\operatorname{diag}(1,\omega,\omega^2)P^{-1}.
\]

Thus its universal cubic-root diagonal is exactly the $Y^{14}$ deck
generator, up to reversal of the character ordering.

The stronger proposed interpretation in terms of near-tetrahedral $A_4$
rotations does **not** survive the required basis audit.  The standard real
tetrahedral triplet and the diagonal deck-character representation are
related by the discrete Fourier transform.  Applying that transform to the
deck generator but not to the remaining $A_4$ matrices compares
incompatible bases.  In the basis where $D_{Z_3}$ is diagonal, the
basis-compatible $A_4$ image is unitary and generally complex, not the
ordinary real $SO(3)$ subgroup used for the fitted rotations in the paper.

The surviving phenomenological insight is instead a charge-sector target:

- CKM has almost exactly Galois-paired nontrivial deck-sector norms;
- PMNS has strongly unequal nontrivial deck-sector norms;
- both use all three adjoint-charge sectors;
- the existing $S_{12}$ and $C_{0L}$ pointed selectors do not span the
  four fitted frame logarithms.

The paper therefore supports the $Y^{14}$ deck organization of flavour but
does not supply, or approximate in a basis-compatible way, the missing
geometric flavour selector.

The complete numerical/symbolic audit is
`scripts/311_z3_ckm_pmns_a4_basis_audit.py` (`42/42 PASS`).

## 1. Input factorization

Kielanowski, Juárez Wysozka and Vázquez Mercado write

\[
 V
 =R(\alpha;\theta_L,\phi_L)
  D_{Z_3}
  R(\alpha;\theta_R,\phi_R)^T,
\]

with

\[
 D_{Z_3}=\operatorname{diag}(\omega^2,\omega,1),
 \qquad \omega=e^{2\pi i/3},
\]

and reported angles

\[
 \alpha_{\rm CKM}=1.04\frac{2\pi}{3},
 \qquad
 \alpha_{\rm PMNS}=1.01\frac{2\pi}{3}.
\]

Rodrigues reconstruction from their tabulated axes gives

\[
 |V_{\rm CKM}|=
 \begin{pmatrix}
 0.97431&0.22518&0.00379\\
 0.22505&0.97345&0.04181\\
 0.00872&0.04107&0.99912
 \end{pmatrix},
\]

\[
 |V_{\rm PMNS}|=
 \begin{pmatrix}
 0.83867&0.52418&0.14786\\
 0.32419&0.65578&0.68180\\
 0.43764&0.54332&0.71644
 \end{pmatrix}.
\]

The Majorana case is not treated in that paper.

Reference: <https://arxiv.org/abs/2312.01525>.

## 2. Exact deck-generator identification

The $Y^{14}$ coefficient module is

\[
 K_{\rm reg}=\mathbb C[\mathbb Z_3],
 \qquad
 U=\operatorname{diag}(1,\omega,\omega^2).
\]

Let

\[
 P=
 \begin{pmatrix}
 0&0&1\\
 0&1&0\\
 1&0&0
 \end{pmatrix}.
\]

Then

\[
 D_{Z_3}=PUP^{-1}.
\]

This identification is exact, not approximate, and is independent of the
fitted rotation angles.  It is the strongest connection supplied by the
paper.

## 3. The basis-compatibility obstruction

In the real sheet basis take the tetrahedral triplet generators

\[
 S=\operatorname{diag}(1,-1,-1),
 \qquad
 T=
 \begin{pmatrix}
 0&1&0\\
 0&0&1\\
 1&0&0
 \end{pmatrix},
\]

which obey

\[
 S^2=T^3=(ST)^3=1
\]

and generate $A_4$.  The deck cycle is $T$ in this basis.  With

\[
 F_{ab}=\frac1{\sqrt3}\omega^{ab},
 \qquad W=FP,
\]

one obtains

\[
 F^\dagger TF=U,
 \qquad
 W^\dagger TW=D_{Z_3}.
\]

The compatible $A_4$ representation in the paper's character ordering is

\[
 \rho_D(g)=W^\dagger\rho_{\rm real}(g)W.
\]

It is a unitary representation, but it is not an all-real (SO(3))
subgroup.  Consequently, a fitted real rotation $R(\alpha;\theta,\phi)$
cannot simultaneously be interpreted as a small deformation of the real
tetrahedral representation while $D_{Z_3}$ is interpreted as the diagonal
deck generator.  One must transform both structures together.

Numerically, comparison with the naive real $A_4$ matrices gives relatively
small CKM Frobenius distances

\[
 (0.14968,0.23483),
\]

which explains the initially suggestive tetrahedral-axis observation.
Comparison with the basis-compatible order-three matrices instead gives

\[
 (2.42028,2.41347).
\]

The fitted rotations are therefore not small compatible-$A_4$
deformations.  The earlier axis-angle proximity was a coordinate comparison,
not a basis-covariant geometric result.

## 4. Exact-$A_4$ finite-candidate theorem

### Proposition

Suppose both species frames are exact elements of the basis-compatible
$A_4$ image:

\[
 G_L,G_R\in\rho_D(A_4).
\]

Since $D_{Z_3}=\rho_D(T)$,

\[
 V_0=G_LD_{Z_3}G_R^\dagger\in\rho_D(A_4).
\]

Hence exact $A_4$ produces at most twelve distinct mixing matrices.

### Proof

The product and inverse of elements of the group image remain in the image.
Exhaustive enumeration verifies that the $12^2$ pairs collapse to precisely
twelve distinct matrices. \(\square\)

The closest absolute-value errors are

\[
 \min_{G\in\rho_D(A_4)}
 \bigl\||V_{\rm CKM}|-|G|\bigr\|_F
 =0.325952309,
\]

\[
 \min_{G\in\rho_D(A_4)}
 \bigl\||V_{\rm PMNS}|-|G|\bigr\|_F
 =0.990331694.
\]

Thus neither matrix is an exact $A_4$ candidate.  This agrees with the
existing exact-$A_4$ flavour no-go, now stated directly for the paper's
factorized frames.

## 5. Deck-charge profiles

In the paper ordering define

\[
 \Pi_r(M)
 =\frac13\sum_{k=0}^2
 \omega^{-rk}D_{Z_3}^kM D_{Z_3}^{-k}.
\]

Both fitted mixing matrices have nonzero (r=0,1,2) components.  Their
Frobenius norms are

| matrix | $\|\Pi_0V\|_F$ | $\|\Pi_1V\|_F$ | $\|\Pi_2V\|_F$ |
|---|---:|---:|---:|
| CKM | 1.701505448 | 0.229198695 | 0.228795034 |
| PMNS | 1.283237425 | 0.964959636 | 0.649734262 |

Since $V$ is unitary, the squared norms sum to three.  The normalized deck
profiles are therefore

\[
 \mathcal I_{\rm CKM}
 =(0.965040263,0.017510681,0.017449056),
\]

\[
 \mathcal I_{\rm PMNS}
 =(0.548899430,0.310382366,0.140718204).
\]

The relative split between the two charged CKM norms is only

\[
 0.001762736,
\]

whereas for PMNS it is

\[
 0.390445984.
\]

This is a useful, basis-compatible phenomenological observation.  The quark
matrix is extremely close to Galois-paired charged strength, as expected for
the real paired selector

\[
 S_{12}=E_{12}+E_{21}.
\]

The lepton matrix is not, consistent with the need for additional bridge and
neutral structures.  Equality of sector norms alone does not fix their
orientations or phases, so this is a consistency target rather than a
derivation.

## 6. Compatible breaking tensors

For each fitted frame choose the nearest order-three compatible $A_4$
element $G_f$ and define

\[
 R_f=G_fe^{X_f},
 \qquad X_f^\dagger=-X_f.
\]

Returning $X_f$ to the real triplet basis and decomposing

\[
 \operatorname{End}(3)
 =1\oplus1'\oplus1''\oplus3_s\oplus3_a
\]

gives the following squared-norm fractions:

| frame | $1'\oplus1''$ | $3_s$ | $3_a$ |
|---|---:|---:|---:|
| CKM left | 0.000637 | 0.449015 | 0.550349 |
| CKM right | 0.008499 | 0.510476 | 0.481025 |
| PMNS left | 0.255257 | 0.182088 | 0.562654 |
| PMNS right | 0.354510 | 0.306602 | 0.338888 |

The singlet trace is zero, as required by determinant one.  The breaking is
not a pure $3_a$ real-frame displacement.  In the compatible basis it
contains substantial $3_s$, and in the lepton sector substantial
$1'\oplus1''$, content.  Moreover the linear expansion

\[
 V\simeq
 G_LD_{Z_3}G_R^\dagger
 +G_L(X_LD_{Z_3}-D_{Z_3}X_R)G_R^\dagger
\]

has large residual error.  The paper's fitted frames are not within a
controlled infinitesimal neighbourhood of exact compatible $A_4$.

## 7. Comparison with the pointed-McKay selectors

The existing geometric support tensors are

\[
 S_{12}=E_{12}+E_{21},
\]

and

\[
 C_{0L}
 =E_{01}+E_{10}+E_{02}+E_{20}.
\]

They span two dimensions of the three-dimensional real symmetric
off-diagonal space.  After translating their character ordering to that of
the paper, the fractions of the fitted Hermitian breaking logarithms captured
by their span are

| frame | captured norm fraction |
|---|---:|
| CKM left | 0.576489434 |
| CKM right | 0.618907329 |
| PMNS left | 0.415622274 |
| PMNS right | 0.690636418 |

None lies in the two-tensor span.  Therefore the paper does not close the
pointed-selector problem.  It requires four independently fitted frame
operators with components outside the existing support span.

This does not invalidate the established roles of $S_{12}$ and $C_{0L}$:

- $S_{12}$ remains sufficient for the conditional Cabibbo (12)-sector
  construction;
- $C_{0L}$ remains the unique pointed/Galois-even Majorana bridge direction;
- neither was claimed to generate a complete three-family CKM or PMNS frame.

## 8. Status and next gate

### What the paper adds

1. An exact independent occurrence of the $Y^{14}$ deck spectrum
   \((1,\omega,\omega^2)\).
2. A compact phenomenological realization using every deck-charge sector.
3. A sharply defined charge-profile target for future geometric Dirac
   operators.
4. A notable Galois pairing of the CKM charged-sector strengths.

### What it does not add

1. A basis-compatible near-$A_4$ derivation of the rotations.
2. A geometric source for species-dependent frame tensors.
3. A computation of Yukawa eigenvalues or right diagonalizers.
4. A Majorana operator.
5. Any determination of $g_\partial/M_\partial$, the neutral
   reduced-coefficient ratio, or microscopic supercriticality.

The next positive-completion test should therefore avoid fitting the paper's
rotation axes.  It should construct the actual $Y^{14}$ boundary/ALE Dirac
intertwiners $M_u,M_d,M_e,M_\nu$, calculate their left Hermitian operators,
and test the derived mixing matrices against the deck profiles

\[
 \mathcal I(V)
 =\frac13
 \left(
 \|\Pi_0V\|_F^2,
 \|\Pi_1V\|_F^2,
 \|\Pi_2V\|_F^2
 \right).
\]

A prediction would require these profiles, their phases, and the relevant
eigenvalue gaps to follow from the same boundary operator without inserting
CKM or PMNS data.  Until that calculation is available, the paper is a useful
phenomenological comparator rather than a missing geometric theorem.
