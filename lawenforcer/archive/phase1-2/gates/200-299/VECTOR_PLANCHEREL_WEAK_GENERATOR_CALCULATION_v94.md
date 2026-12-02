# Vector-Plancherel weak-generator calculation (SC275)

## Outcome

The six geometric weak generators can now be calculated on the **actual**
SC226 fibre spin module

\[
 S_9=\operatorname{Spin}\!\left(\operatorname{Sym}^2_0\mathbb R^4\right),
 \qquad \dim_{\mathbb C}S_9=16.
\]

This closes the finite-spin and fixed-domain parts of the proposed spectral
redirect, but not the identification of the full Plancherel kernel.

The exact result is:

1. (S_9|_M=4(\chi_1\oplus\chi_2\oplus\chi_3\oplus\chi_4)), with explicit
   rank-four projectors (P_a);
2. the six (\mathfrak{so}(4)) matrices have exactly the SC228 perfect-matching
   supports, including their previously omitted (4\times4) multiplicity
   blocks;
3. in the fixed-(\lambda), decomposable class, the unique physical
   normalization is

   \[
   \boxed{\widehat T_{ij}^{\rm loc}(\lambda)
   =H_{16}(\lambda)^{-1/2}T_{ij}H_{16}(\lambda)^{1/2}},
   \qquad
   H_{16}=\sum_{a=1}^4\rho_aP_a;
   \]

4. these six operators are (H_{16})-skew, bounded with physical norm (2),
   preserve the common radial (B_{\mathcal J}) domain, obey the exact
   (\mathfrak{so}(4)) brackets, and have six-dimensional curvature span;
5. the scalar densities and all these algebraic conditions still do **not**
   decide whether the actual vector-valued Plancherel image is decomposable,
   Weyl-shifted, or a more general intertwining kernel;
6. the physical diagonal weight still cannot extend to a trace on the full
   weak algebra. Consequently the Yang--Mills quadratic functional and its
   coefficient remain unproved.

Thus the honest verdict is

\[
\boxed{\text{full-spin blocks and conditional fixed-domain family closed},}
\]

\[
\boxed{\text{true Plancherel support and tracial spectral action still open}.}
\]

No change has been made to the monolith.

## 1. The correct spin module

SC226 does not use the chiral Spin(6,4) module from SC268. Its Plancherel
(K)-type is the spin module of the nine-dimensional tangent representation

\[
 \mathfrak p=\operatorname{Sym}^2_0(\mathbb R^4).
\]

Let (E_A), (A=1,\ldots,9), be an orthonormal basis of (\mathfrak p), let
(\Gamma_A) be irreducible (16\times16) Euclidean Clifford matrices, and let
(X_{ij}=E_{ij}-E_{ji}\in\mathfrak{so}(4)). The tangent action is

\[
 \Omega_{ij}(S)=X_{ij}S-SX_{ij},
 \qquad \Omega_{ij}\in\mathfrak{so}(9).
\]

Its exact spin lift is

\[
 \boxed{T_{ij}
 =\frac14\sum_{A,B=1}^9(\Omega_{ij})_{AB}\Gamma_A\Gamma_B.}
\]

This construction gives six skew-adjoint (16\times16) matrices and preserves
all Lie brackets:

\[
 [T_{ij},T_{kl}]=d\operatorname{Spin}(9)
 ([\Omega_{ij},\Omega_{kl}]).
\]

A physical plane generator has absolute weights

\[
 0,\quad1,\quad2,
\]

so (\|T_{ij}\|=2). This is the first correction to the provisional scalar
matrix-unit model: the multiplicity-four blocks carry nontrivial spin data.

## 2. Exact (M)-channel projectors

For the determinant-one sign group

\[
 M=\{\varepsilon=(\varepsilon_1,\ldots,\varepsilon_4):
 \varepsilon_i=\pm1,\ \prod_i\varepsilon_i=1\},
\]

let (R(\varepsilon)) be its tangent-spin lift, with the SC226 central choice

\[
 R(-1,-1,-1,-1)=-1_{16}.
\]

The four channel projections are obtained without a multiplicity assumption:

\[
 \boxed{P_a=\frac18\sum_{\varepsilon\in M}
 \varepsilon_aR(\varepsilon).}
\]

Direct Clifford calculation gives

\[
 P_aP_b=\delta_{ab}P_a,
 \qquad \sum_aP_a=1,
 \qquad \operatorname{rank}P_a=4.
\]

This independently reconstructs

\[
 S_9|_M=4(\chi_1\oplus\chi_2\oplus\chi_3\oplus\chi_4).
\]

## 3. The six multiplicity blocks

The channel support is exactly the three SC228 matchings, but the two
generators in each grade are complementary rather than identical:

| generator | channel edges | ranks on the two (4\times4) edges |
|---|---|---|
| (T_{12}) | (12,34) | (4,2) |
| (T_{34}) | (12,34) | (2,4) |
| (T_{13}) | (13,24) | (4,2) |
| (T_{24}) | (13,24) | (2,4) |
| (T_{14}) | (14,23) | (4,2) |
| (T_{23}) | (14,23) | (2,4) |

For example,

\[
 P_bT_{12}P_a\ne0
 \quad\Longleftrightarrow\quad
 \{a,b\}=\{1,2\}\text{ or }\{3,4\}.
\]

Although one edge block of an individual generator has rank two, a generic
combination inside each two-dimensional grade,

\[
 T_{12}+cT_{34},\quad
 T_{13}+cT_{24},\quad
 T_{14}+cT_{23},
\]

has rank four on both edges away from a finite exceptional set of (c). Thus
the full weak algebra still supplies the channel equivalences behind the
SC228 trace obstruction; it does not do so through six scalar matrix units.

## 4. The forced local density normalization

Put

\[
 H_{16}(\lambda)=\sum_a\rho_a(\lambda)P_a,
 \qquad
 W(\lambda)=H_{16}(\lambda)^{1/2}.
\]

The physical direct integral has norm

\[
 \|f\|_H^2=\int\langle f(\lambda),H_{16}(\lambda)f(\lambda)\rangle,d^3\lambda.
\]

If the transformed generator is assumed to be decomposable at fixed
(\lambda), and if its common-Lebesgue representative is required to be the
geometric (S_9) matrix (T_{ij}), the equation

\[
 W\widehat T_{ij}^{\rm loc}W^{-1}=T_{ij}
\]

has the unique solution

\[
 \boxed{\widehat T_{ij}^{\rm loc}=W^{-1}T_{ij}W.}
\]

For a source channel (a) and target channel (b), the full block formula is

\[
 \boxed{
 P_b\widehat T_{ij}^{\rm loc}P_a
 =\sqrt{\frac{\rho_a}{\rho_b}}\,P_bT_{ij}P_a.}
\]

The square-root density ratio is therefore forced, but the factor multiplying
it is the exact (4\times4) Clifford block, not a scalar.

The apparent wall divergence is a coordinate effect in the common-Lebesgue
frame. In the physical weighted Hilbert space,

\[
 \|\widehat T_{ij}^{\rm loc}\|_H
 =\|T_{ij}\|=2.
\]

Moreover,

\[
 (\widehat T_{ij}^{\rm loc})^*H_{16}
 +H_{16}\widehat T_{ij}^{\rm loc}=0,
\]

and similarity preserves every bracket. This repairs the raw-domain problem
for the conditional decomposable realization.

## 5. Fixed-domain and curvature consequences

Let (b(\lambda)) be the scalar radial part of the vacuum vertical operator;
for SC270 it is the square root of the scalar (B_{\mathcal J}^2). Since
(\widehat T_{ij}^{\rm loc}) is decomposable and (b) is scalar,

\[
 b\widehat T_{ij}^{\rm loc}
 =\widehat T_{ij}^{\rm loc}b.
\]

Consequently

\[
 \|b\widehat T_{ij}^{\rm loc}f\|_H
 \le2\|bf\|_H,
\]

so every generator preserves (\operatorname{Dom}b). The same graph-domain
statement holds for (B_{\mathcal J}=\mathcal Jb), because the fixed Cartan
flag is bounded and compact-compatible; no claim that the flag is a scalar is
needed.

For

\[
 A_\mu(x,\lambda)=\sum_{i<j}A_\mu^{ij}(x)
 \widehat T_{ij}^{\rm loc}(\lambda),
\]

the perturbation is bounded on the physical fibre, the base Dirac family has
the vacuum domain by Kato--Rellich, and

\[
 F=dA+A\wedge A
\]

remains in the six-dimensional weak algebra. The commutator curvature span is
exactly (\mathfrak{so}(4)). Together with the independent fifteen colour
directions, the conditional family therefore has all (21) bounded vector
species.

This establishes a fixed-domain family. It does **not** yet establish a
semifinite tracial spectral action for that family.

## 6. Why this is not yet the exact Plancherel image

Let

\[
 \mathcal F_a:\mathcal H_a\longrightarrow
 L^2(\mathfrak a^*,\rho_a,d\lambda)\otimes\mathbb C^4
\]

be the actual channel Fourier/Poisson transforms. The exact source-target
block is tautologically

\[
 \boxed{
 \widehat T_{ba}=\mathcal F_b\,T_{ba}\,\mathcal F_a^{-1}.}
\]

The densities determine the positive Radon--Nikodym part required for this
block to be bounded. They do not determine its unitary/intertwining part.
Both of the following can satisfy the same weighted adjoint equation:

\[
 \sqrt{\frac{\rho_a(\lambda)}{\rho_b(\lambda)}}
 U_{ba}(\lambda)\,\delta(\lambda'-\lambda),
\]

and

\[
 j_{ba}(\lambda)\,\delta(\lambda'-w\lambda),
\]

as can a general two-frequency unitary kernel. A finite-grid calculation in
the verification script exhibits local and shifted-support solutions with the
same weighted-isometry equation and inequivalent support.

This is consistent with the homogeneous-vector-bundle Fourier theory: the
transform takes values in multiplicity/intertwining spaces and its range is
subject to nontrivial intertwining conditions. Scalar Plancherel densities do
not reconstruct those operators. See
[Olbrich--Palmirotta](https://arxiv.org/abs/2202.06905).

Therefore SC275 proves a conditional local theorem, not the equality

\[
 \mathcal F_{\rm Pl}T_{ij}\mathcal F_{\rm Pl}^{-1}
 =\widehat T_{ij}^{\rm loc}.
\]

That equality must be calculated from the vector-valued Poisson kernels or
normalized standard intertwiners.

## 7. The trace obstruction survives unchanged

The physical diagonal functional is

\[
 \Phi_H(A)=\int\operatorname{Tr}(H_{16}(\lambda)A(\lambda)),d^3\lambda.
\]

Generic combinations in each weak grade have full-rank polar parts linking
the matched channel projections. A tracial extension would therefore require
equal traces for those equivalent projections. But

\[
 \Phi_H(P_a(E))=4\int_E\rho_a(\lambda)d^3\lambda
\]

is generically unequal to (\Phi_H(P_b(E))). Hence no trace on the full local
weak algebra can extend the physical diagonal weight.

This means the derived (H)-skew family does not by itself produce a
gauge-invariant Yang--Mills spectral functional. In particular, the local
quadratic form and its normalization coefficient cannot yet be claimed as a
relative spectral-action output.

## 8. Exact next theorem

The remaining non-postulatory calculation is now narrower:

> **(S_9) intertwiner theorem required.** Construct the four
> (S_9|_M) channel Poisson transforms for (SL(4,\mathbb R)/SO(4)), compute
> the normalized matrix-valued standard intertwiners on their multiplicity-four
> spaces, and evaluate
> (\mathcal F_bT_{ij}\mathcal F_a^{-1}) for all six (T_{ij}). Prove from
> those formulas whether the kernel is fixed-(\lambda), Weyl-shifted, or
> genuinely two-frequency.

Only after that theorem can one make an unconditional domain/affiliation
statement. If the answer is local, SC275 supplies the exact normalization and
domain proof immediately. If it is Weyl-shifted, the SC228 crossed-product
trace becomes relevant. If it is a general kernel, a larger operator algebra
and a new trace theorem are required.

## Reproduction

Run:

```powershell
python scripts/275_vector_plancherel_weak_generators.py
```

Result: **43 PASS, 0 FAIL**.
