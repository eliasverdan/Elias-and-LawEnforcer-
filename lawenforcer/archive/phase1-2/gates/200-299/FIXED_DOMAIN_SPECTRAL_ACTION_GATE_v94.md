# Fixed-domain physical spectral-action gate (SC270)

## Outcome

The requested simultaneous theorem does **not** hold for the currently derived
unquotiented metric fibre and its physical spin Plancherel measures.

There is a natural formal fluctuated family

\[
 \mathscr D_A
 =D_X^A\widehat\otimes 1+\gamma_5\widehat\otimes B_{\mathcal J},
 \qquad
 B_{\mathcal J}=\mathcal J\sqrt{1+Q},
\]

where

\[
 Q(\lambda)=|\lambda|^2+\frac12,
 \qquad B_{\mathcal J}^2=|\lambda|^2+\frac32.
\]

In an unweighted matrix realization, every smooth compactly supported
\(\mathfrak k\)-connection is an order-zero bounded perturbation. Kato--Rellich
then gives a common self-adjoint domain, and the resolvent identity preserves
semifinite compactness.

That realization, however, does not carry the physical trace. With the actual
four channel measures \(\rho_a(\lambda)d^3\lambda\), all six weak
\(\mathfrak{so}(4)\) generators change channels. At Weyl walls their normalized
operators grow as \(1/|u|\), are not relatively bounded by
\(B_{\mathcal J}\), and do not preserve its domain. Consequently there is no
single physical self-adjoint domain containing the vacuum and all 21 local
Pati--Salam connection directions.

Thus

\[
 \boxed{\text{fixed domain}+\text{physical Plancherel trace}
 +\text{all 21 local modes}\quad\text{are incompatible}.}
\]

A positive result remains. The Weyl-symmetrized **local quadratic** heat
coefficient exists and gives an explicit positive Yang--Mills Hessian. It is a
finite-order relative-EFT coefficient, not the trace of a completed
off-vacuum Breuer--Fredholm family.

## 1. The candidate family and the conditional common-domain theorem

Let the Euclideanized base be a compact four-manifold, or work with a compactly
supported local heat density on a complete base. On

\[
 L^2(X,S_X)\widehat\otimes\mathcal H_{F,\mathrm{spin}},
\]

put

\[
 D_X^A=i\gamma^\mu(\nabla_\mu+A_\mu),
 \qquad A\in\Omega^1_c(X,\mathfrak k).
\]

The compact Clifford representation derived in SC269 commutes with
\(B_{\mathcal J}^2=1+Q\). Hence

\[
 \mathscr D_A^2=(D_X^A)^2\widehat\otimes1
                 +1\widehat\otimes(1+Q).
\]

If \(c(A)\) is bounded in a fixed tracial von Neumann algebra containing all
matrix directions, then

\[
 \operatorname{Dom}\mathscr D_A=operatorname{Dom}\mathscr D_0
\]

by Kato--Rellich. Moreover,

\[
 (\mathscr D_A-i)^{-1}-(\mathscr D_0-i)^{-1}
 =-(\mathscr D_A-i)^{-1}c(A)(\mathscr D_0-i)^{-1},
\]

so the ideal property preserves tau-compactness of the resolvent.

This proves that the operator formula is analytically sound **if** boundedness,
affiliation and a common trace are available. The physical channel measures
show that those hypotheses cannot be satisfied simultaneously.

## 2. Why the physical Plancherel trace cannot contain pointwise channel mixing

SC226 gives four spin channels

\[
 \mathcal H_a=L^2(\mathfrak a^*,\rho_a(\lambda)d^3\lambda)
 \widehat\otimes\mathbb C^4,
 \qquad a=1,\ldots,4,
\]

with

\[
 \rho_a(\lambda)=
 \prod_{i<j}\frac{u_{ij}}2
 \begin{cases}
 \coth(\pi u_{ij}/2),&a\in\{i,j\},\\
 \tanh(\pi u_{ij}/2),&a\notin\{i,j\}.
 \end{cases}
\]

The densities are positive but pointwise unequal. On the diagonal algebra the
physical trace is

\[
 \tau_{F,\mathrm{spin}}(T)
 =\frac1{(2\pi)^3|W|}
 \sum_a\int\rho_a(\lambda)
 \operatorname{Tr}_{\mathbb C^4}T_{aa}(\lambda)d^3\lambda.
\]

Suppose it extended to pointwise \(M_4(\mathbb C)\) channel matrices. The
matrix units make the four minimal channel projections Murray--von Neumann
equivalent. Traciality would therefore require, for every measurable set
\(E\),

\[
 \int_E\rho_a\,d\lambda=\int_E\rho_b\,d\lambda.
\]

This implies \(\rho_a=\rho_b\) almost everywhere, contradicting the explicit
densities. Equivalently, on a common Lebesgue realization the physical
functional is the nontracial weight

\[
 \Phi_h(T)=\int\operatorname{tr}(h(\lambda)T(\lambda))d^3\lambda,
 \qquad h=\operatorname{diag}(\rho_1,\ldots,\rho_4).
\]

It is invariant under a pointwise unitary \(U\) only if \([U,h]=0\).

The SC228 character calculation gives

\[
 \mathfrak{so}(4)|_M
 =2\eta_{12}\oplus2\eta_{13}\oplus2\eta_{14}.
\]

These three grades give the three perfect matchings of the four channels, so
all six weak generators leave the pointwise centralizer. Even if the colour
\(\mathfrak{su}(4)\) directions remain channel diagonal, the complete
\(15+6=21\) family is already impossible.

## 3. The fixed-domain obstruction at a Weyl wall

Near a representative wall \(u=0\), an incident channel has

\[
 \frac u2\coth\frac{\pi u}{2}=\frac1\pi+O(u^2),
\]

while a nonincident channel has

\[
 \frac u2\tanh\frac{\pi u}{2}=\frac\pi4u^2+O(u^4).
\]

Therefore

\[
 \frac{\rho_a}{\rho_b}\sim\frac{C}{u^2},
 \qquad
 \left(\frac{\rho_a}{\rho_b}\right)^{1/2}
 \sim\frac{C^{1/2}}{|u|}.
\]

A local channel transition \(E_{ab}\), represented between the physical
weighted Hilbert spaces, consequently contains this \(1/|u|\) factor.

The failure is stronger than mere unboundedness. Choose a function supported
in a bounded neighborhood of the wall with

\[
 f(u)\sim |u|^{-1}.
\]

In the vanishing-density input channel,

\[
 \int |f|^2\rho_b\,du\sim\int du<\infty.
\]

In the incident output channel,

\[
 \int |f|^2\rho_a\,du\sim\int\frac{du}{u^2}=\infty.
\]

On this bounded spectral neighborhood, \(B_{\mathcal J}\) is itself bounded.
Thus \(f\in\operatorname{Dom}B_{\mathcal J}\), but
\(E_{ab}f\notin\mathcal H_a\). It follows that the transition is neither
\(B_{\mathcal J}\)-bounded nor defined on the whole vacuum domain.

The maximal self-adjoint multiplication domain for a nonzero weak transition
is therefore strictly different from the maximal vacuum domain. Restricting
the vacuum operator to their intersection does not repair the theorem: the
restriction is no longer the maximal self-adjoint vacuum operator. Hence no
common self-adjoint domain includes both \(A=0\) and arbitrary weak
fluctuations.

## 4. Why the obvious alternatives do not solve the stated problem

### Equal-weight matrix trace

Using

\[
 L^2(\mathfrak a^*,d^3\lambda)\otimes\mathbb C^{16}
\]

makes pointwise matrix connections bounded and gives a common domain. But its
Lebesgue/matrix trace has fibre spectral order three. The physical trace has
order nine because its densities have degree six. This replacement changes
the spectral dimension, cutoff moments and every derived coefficient.

### Weyl crossed product

Simultaneous Weyl/channel transitions preserve the physical trace. Their
kernels lie on

\[
 \lambda'=w\lambda.
\]

The local gauge connection has kernel on \(\lambda'=\lambda\). Away from Weyl
fixed walls these supports are disjoint. Replacing a local gauge field by a
normalized Weyl intertwiner would therefore introduce nonlocal dynamics.

### Modular weight

The weight \(\Phi_h\) exists, but ordinary gauge invariance requires
\([A,h]=0\). A KMS-twisted transformation can preserve the weight only after
changing the reality, BRST and current-conservation laws. That is the
previously rejected twisted-dynamics branch, not a closure of the selected
relative-vacuum theory.

## 5. The derived local Yang--Mills Hessian

Although the complete family fails, the quadratic local coefficient has an
exact Weyl-symmetrized value.

Let \(\chi\) be a positive rapidly decreasing cutoff profile and define the
per-channel physical moment

\[
 \boxed{
 \mathcal M_\chi(\Lambda)
 =\frac1{(2\pi)^3|W|}
  \int_{\mathfrak a^*}
  \rho_a(\lambda)\,
  \chi\!\left(\frac{|\lambda|^2+3/2}{\Lambda^2}\right)
  d^3\lambda.}
\]

This does not depend on \(a\). Indeed, the Weyl group permutes the channels,
\(\rho_{w(a)}(w\lambda)=\rho_a(\lambda)\), while the regulator and Lebesgue
measure are Weyl invariant.

For a four-dimensional Dirac operator, the gauge part of the heat coefficient
is

\[
 a_4(D_A^2)-a_4(D_0^2)
 =\frac1{24\pi^2}
 \int_X-\operatorname{Tr}_{S^+}
       (F_{\mu\nu}F^{\mu\nu}).
\]

The coefficient follows directly from

\[
 \operatorname{tr}_{S_X}(E_F^2)=-2\operatorname{tr}(F^2),
 \qquad
 \operatorname{tr}_{S_X}(\Omega_F^2)=4\operatorname{tr}(F^2),
\]

inserted into

\[
 (4\pi)^{-2}\frac1{360}
 \operatorname{tr}(180E^2+30\Omega_{\mu\nu}\Omega^{\mu\nu}).
\]

Consequently the local relative spectral density contains

\[
 \boxed{
 S_{\Lambda,\chi}^{\mathrm{YM}}[A]
 =\frac{\mathcal M_\chi(\Lambda)}{24\pi^2}
  \int_X-\operatorname{Tr}_{S^+}
       (F_{\mu\nu}F^{\mu\nu}).}
\]

On

\[
 S^+=(\mathbf4,\mathbf2,\mathbf1)
 \oplus(\overline{\mathbf4},\mathbf1,\mathbf2),
\]

the Dynkin index of each of \(SU(4)\), \(SU(2)_L\) and \(SU(2)_R\) is two in
the convention \(-\operatorname{tr}_{\rm fund}(T_aT_b)=\frac12\delta_{ab}\).
Thus

\[
 S_{\Lambda,\chi}^{\mathrm{YM}}
 =\frac{\mathcal M_\chi(\Lambda)}{12\pi^2}
 \sum_{i=4,L,R}\int_X F^a_{i,\mu\nu}F_i^{a,\mu\nu},
\]

and comparison with \(\frac1{4g_i^2}\int F_i^aF_i^a\) gives

\[
 \boxed{g_4^{-2}=g_L^{-2}=g_R^{-2}
 =\frac{\mathcal M_\chi(\Lambda)}{3\pi^2}.}
\]

The sign is positive. Because the fibre has spectral order nine,

\[
 \mathcal M_\chi(\Lambda)\sim C_\chi\Lambda^9.
\]

This coefficient is fully determined once \(\chi\), \(\Lambda\), the
Plancherel normalization and the chiral-versus-real doubling convention are
fixed. Those choices are not fixed by the algebra theorem itself. In the
selected relative-vacuum EFT it is therefore a regulator/matching-dependent
Wilson coefficient, not yet an absolute prediction.

## 6. Correction to the SC268--SC269 closure statement

The following parts survive:

- the vacuum oriented multiplier \(B_{\mathcal J}\);
- its finite-trace spectral windows on the channel-diagonal vacuum algebra;
- the internal classification of the minimal compact Clifford algebra;
- the 21-dimensional abstract derivation algebra;
- the positive compact spin-trace form;
- the Weyl-symmetrized local Yang--Mills Hessian above.

What does not survive is the promotion of the physical vacuum trace to

\[
 L^\infty(\Omega)\bar\otimes\operatorname{End}(S^+)
\]

while retaining the unequal four-channel densities. On the full matrix algebra
that functional is a weight, not a trace. Accordingly, SC268's full-matrix
semifinite trace must be read as conditional/equal-weight; it is not the
physical SC226 trace.

## 7. Verdict

The exact requested theorem is obstructed internally:

\[
 \boxed{
 \begin{gathered}
 \text{physical four-channel trace}
 +\text{local weak mixing}
 +\text{fixed vacuum domain}\\
 \text{cannot coexist.}
 \end{gathered}}
\]

The strongest derived replacement is

\[
 \boxed{\text{positive Weyl-symmetrized local Yang--Mills Hessian with}
 \quad g_i^{-2}=\mathcal M_\chi/(3\pi^2),}
\]

explicitly labelled as a finite-order relative-EFT coefficient.

Closing the full operator theorem would require new input: a compact quotient,
a derived dynamical channel measure, or a derived real modular gauge theory.
All three change the present ontology and therefore cannot be silently added.

## Reproduction

Run:

`python scripts/270_fixed_domain_spectral_action_gate.py`
