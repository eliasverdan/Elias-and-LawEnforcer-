# Product triple and spectral-action equivalence

## Outcome

After the Majorana first-order equalizer and three-generation extension, the
recovered finite data are, up to basis ordering, the conventional
Connes--Chamseddine finite input:

\[
 \mathcal A_F=\mathbb C\oplus\mathbb H\oplus M_3(\mathbb C),\qquad
 \dim_{\mathbb C}\mathcal H_F=96,
\]

with four arbitrary Dirac generation matrices and one symmetric Majorana
matrix. Consequently, forming the standard product with a Euclidean spin
four-manifold gives a product triple unitarily equivalent to the classic
spectral Standard Model.

The result is therefore stronger than mere compatibility but weaker than a
new independent spectral-action derivation:

\[
 \boxed{\text{the classic Standard Model spectral action transfers by
 unitary equivalence}.}
\]

## 1. Product structure

With the four-dimensional spin triple
\((C^\infty(M),L^2(M,S),\not D_M,J_M,\gamma_5)\), define

\[
 \begin{aligned}
 \mathcal A&=C^\infty(M)\otimes\mathcal A_F,\\
 \mathcal H&=L^2(M,S)\otimes\mathcal H_F,\\
 D&=\not D_M\otimes1+\gamma_5\otimes D_F,\\
 J&=J_M\otimes J_F,\qquad
 \gamma=\gamma_5\otimes\gamma_F.
 \end{aligned}
\]

The KO dimensions add as \(4+6=2\pmod8\), giving

\[
 J^2=-1,\qquad JD=DJ,\qquad J\gamma=-\gamma J.
\]

These are exactly the product rules used in the standard construction.

## 2. Inner fluctuations

The unimodular gauge Lie algebra is

\[
 \mathfrak u(1)_Y\oplus\mathfrak{su}(2)_L\oplus\mathfrak{su}(3)_C.
\]

The physical one-generation trace normalizations are

\[
 I_2=2,\qquad I_3=2,\qquad I_1=\sum_{\rm Weyl}Y^2=\frac{10}{3}.
\]

Hence the spectral normalization is

\[
 g_3^2=g_2^2=\frac53g_1^2.
\]

SC290 and SC291 show independently that the self-adjoint finite one-form
calculus contains exactly one complex Higgs doublet. The reduced Majorana
block commutes with \(\mathcal A_F\), so it supplies no additional singlet.

## 3. Flavour invariants

The heat-kernel coefficients depend on the finite Dirac data through the
standard five invariants

\[
 \begin{aligned}
 a&=\operatorname{Tr}\!\left(
 M_\nu^*M_\nu+M_e^*M_e+
 3(M_u^*M_u+M_d^*M_d)\right),\\
 b&=\operatorname{Tr}\!\left(
 (M_\nu^*M_\nu)^2+(M_e^*M_e)^2+
 3(M_u^*M_u)^2+3(M_d^*M_d)^2\right),\\
 c&=\operatorname{Tr}(M_R^*M_R),\\
 d&=\operatorname{Tr}((M_R^*M_R)^2),\\
 e&=\operatorname{Tr}(M_R^*M_RM_\nu^*M_\nu).
 \end{aligned}
\]

The full finite matrix satisfies

\[
 \operatorname{Tr}(D_F^2)=4a+2c,\qquad
 \operatorname{Tr}(D_F^4)=4b+2d+8e.
\]

Thus no additional finite invariant appears relative to the classic model at
the \(a_4\) level.

## 4. What this proves

Once the conventional spectral action principle is adopted, the reduced
product yields the same Euclidean Standard Model coupled to gravity as the
classic construction, with the same gauge normalization, Higgs sector,
seesaw data, and cutoff-scale relations.

The literature theorem being transferred is Alain Connes,
[Noncommutative Geometry and the Standard Model with Neutrino
Mixing](https://arxiv.org/abs/hep-th/0608226), especially its finite-Dirac
classification and product-triple theorem.

## 5. What this does not prove

- The spectral action principle itself is an additional postulate.
- The cutoff function and its moments are not derived from \(Y^{14}\).
- Generation number and flavour parameters remain unselected.
- Unitary equivalence of the reduced triple does not provide a high-scale
  Pati--Salam breaking solution.
- Strong orientability and ordinary finite Poincare duality remain failed as
  recorded in SC289.

The novelty, if the complete chain survives review, lies in the geometric
origin of the finite algebra/module and its Majorana equalizer—not in a new
low-energy heat-kernel expansion.

## 6. Reproduction

Run

    python scripts/292_product_spectral_action_equivalence.py

The audit returns \(30\) passes with no failures.
