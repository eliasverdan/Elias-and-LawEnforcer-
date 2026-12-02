# Semifinite Plancherel realization and APS promotion criterion

**Date:** 2026-07-14  
**Verification:** `scripts/225_semifinite_plancherel_promotion.py`

## 1. Exact object constructed

Let

\[
 \Omega=\mathfrak a^*/W,
 \qquad
 d\mu_{\rm Pl}(\lambda)
 =\frac{|c(i\lambda)|^{-2}}{(2\pi)^3|W|}\,d^3\lambda,
\]

where the quotient notation means that the normalization reproduces the
full-space integral in `eq:Zreg-def`.  On

\[
 \mathcal K_{\rm Pl}=L^2(\Omega,d\mu_{\rm Pl})
\]

take the multiplication algebra

\[
 \mathcal N_F=L^\infty(\Omega,d\mu_{\rm Pl}),
 \qquad
 \tau_F(M_h)=\int_\Omega h\,d\mu_{\rm Pl}quad(h\ge0).
\]

This is a faithful normal semifinite trace.  The multiplier
`Q(lambda)=|lambda|^2+5` is affiliated with `N_F`, and

\[
 \tau_F(f(Q))=Z_{\rm reg}
\]

with the manuscript's normalization.

Let `H_c` be the compact base/conformal Hilbert space, including a declared
finite compact spin multiplicity, and let `A_c` be its positive elliptic
spatial square.  Define

\[
 \mathcal N_{\rm sp}=\mathcal B(H_c)\bar\otimes\mathcal N_F,
 \qquad
 \tau_{\rm sp}=\operatorname{Tr}_{H_c}\bar\otimes\tau_F,
\]

and

\[
 A_0=A_c\otimes1+1\otimes Q.
\]

For every `R`,

\[
 \tau_{\rm sp}(1_{[0,R]}(A_0))
 =\sum_{a_j<R}\mu_{\rm Pl}
   \{\lambda:|\lambda|^2+5\le R-a_j\}<\infty.
\]

Therefore `A_0` has `tau_sp`-compact resolvent.  It does not have ordinary
compact resolvent.

## 2. Heat density and transported beta identity

At the vacuum the tensor trace factorizes exactly:

\[
 \tau_{\rm sp}(e^{-tA_0})
 =\operatorname{Tr}_{H_c}(e^{-tA_c})
  \frac1{(2\pi)^3|W|}\int_{\mathfrak a^*}
   e^{-t(|\lambda|^2+5)}|c(i\lambda)|^{-2}d^3\lambda.
\]

The compact factor has order `t^-2` and the fibre density order `t^-9/2`,
so the spatial density is `t^-13/2`.  Consequently

\[
 \tau_{\rm sp}(A_0^{1/2-z})<\infty
 \quad\Longleftrightarrow\quad \Re z>7
\]

at the high-energy boundary.  For positive `A_0`, functional calculus gives

\[
 \int_{\mathbb R}\frac{d\xi}{2\pi}(\xi^2+A_0)^{-z}
 =\frac{\Gamma(z-1/2)}{2\sqrt\pi\Gamma(z)}A_0^{1/2-z}.
\]

For `Re z>7` both sides are `tau_sp`-trace class, so Tonelli in the positive
case and holomorphy in the complex case give

\[
 \int_{\mathbb R}\frac{d\xi}{2\pi}
 \tau_{\rm sp}((\xi^2+A_0)^{-z})
 =C(z)\tau_{\rm sp}(A_0^{1/2-z}).
\]

Thus

\[
 \zeta^{\rm tr}_{F,\tau}(z;0)
 =iC(z)\tau_{\rm sp}(A_0^{1/2-z})
\]

is now an honest semifinite vacuum density, rather than merely a formal
reinterpretation of an ordinary trace.

## 3. APS promotion criterion

On the boundary, use

\[
 \mathcal N_\partial
 =\mathcal B(H_{\partial c})\bar\otimes\mathcal N_F,
 \qquad
 \tau_\partial=\operatorname{Tr}_{H_{\partial c}}\bar\otimes\tau_F.
\]

For an interacting tangential path `B_tau`, the correct hypotheses are:

1. `B_tau` is self-adjoint and affiliated with `N_partial`;
2. its resolvent is `tau_partial`-compact;
3. the path is Riesz-continuous in the affiliated-operator topology;
4. its low-energy window has finite `tau_partial`-trace;
5. charge conjugation preserves `tau_partial` and the full multiplicity
   measure;
6. a semifinite trivializing perturbation or spectral section exists.

Then the APS projection lies in `N_partial`.  Kato transport works on gapped
patches exactly as before.  At a crossing, ordinary finite rank is replaced by
finite `tau_partial`-trace, and the endpoint identity becomes

\[
 \operatorname{sf}_{\tau_\partial}(B_\tau)
 =\operatorname{Ind}_{\tau_\partial}(P_0,\Pi_0)
  -\operatorname{Ind}_{\tau_\partial}(P_1,\Pi_1).
\]

Semifinite spectral flow can be real valued.  Hence the compact-resolvent
argument `K^1([0,1])=0` cannot simply be copied: contractibility of the
parameter interval alone does not trivialize the coefficient-algebra index
class.  Existence of the semifinite spectral section is a hypothesis until the
actual boundary module is constructed.

## 4. The spinor-lift obstruction exposed by sc225

The exact algebra above realizes the object actually displayed in the
appendix.  But that displayed Plancherel theorem has left side `L2(X)^K` and is
explicitly the scalar-spherical transform.  The spectral action instead needs
sections of the fibre spinor bundle.  For a homogeneous vector bundle, the
Fourier transform carries `K`-type multiplicity spaces and generally a
matrix-valued Plancherel structure.  A single unspecified finite multiplier
cannot be inserted without proof.

Therefore sc225 closes the minimal scalar-spherical semifinite vacuum density,
but does not itself prove the physical spinor lift.  SC226 subsequently
addresses:

- the post-GHP spinor `K`-types and their multiplicity spaces;
- the correct matrix-valued Plancherel measure and trace normalization;
- the action of charge conjugation on those multiplicities;
- whether all five off-vacuum channels are affiliated with the resulting
  algebra, or whether a larger group/crossed-product algebra is necessary.

Only after that lift can the uniform semifinite APS heat, DtN and
transported-Wick variation calculus be proved for the actual family.

**SC226 update.**  The first three bullets are now closed by
`SEVEN_SEVEN_SPINOR_KTYPE_PLANCHEREL_LIFT_v94.md`: four odd-central channels,
multiplicity four, exact three-tanh/three-coth densities, self-conjugate charge
channels, and the corrected spin gap `1/2`.  The final off-vacuum affiliation
bullet and the uniform family estimates remain open.

Primary background:

- A. L. Carey, J. Phillips, A. Rennie and F. A. Sukochev,
  [The Local Index Formula in Semifinite von Neumann Algebras I: Spectral
  Flow](https://arxiv.org/abs/math/0411019).
- M.-T. Benameur et al., [An Analytic Approach to Spectral Flow in von Neumann
  Algebras](https://arxiv.org/abs/math/0512454).
- C. Wahl, [Spectral flow and winding number in von Neumann
  algebras](https://arxiv.org/abs/math/0608030).
- M. Olbrich and G. Palmirotta, [A topological Paley-Wiener-Schwartz Theorem
  for sections of homogeneous vector bundles on G/K](https://arxiv.org/abs/2202.06905).
