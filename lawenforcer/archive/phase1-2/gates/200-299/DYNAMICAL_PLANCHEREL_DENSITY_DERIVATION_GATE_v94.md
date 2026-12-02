# Dynamical Plancherel-density derivation gate (SC274)

## Outcome

The physical density

\[
 H(\lambda)=\sum_{a=1}^4\rho_a(\lambda)P_a
\]

is already derived uniquely as the Radon--Nikodym operator of the full-spin
Plancherel measure relative to common Lebesgue measure. What is not derived is
a local spacetime field whose value is \(H\) and which transforms in the
adjoint representation of the full weak group.

The distinction is decisive. This gate proves:

1. \(H\) has exact discrete Weyl/channel covariance and needs no promotion for
   that symmetry;
2. no smooth local equivariant composite of the existing fields can have the
   noncentral value \(H\) at the unbroken Pati--Salam vacuum;
3. a dressing constructed locally from the gauge connection cannot supply the
   missing orientation without inverse derivatives or path data;
4. treating \(H\) as a covariantly constant bundle metric reduces weak
   curvature to its centralizer and removes the six intended weak modes;
5. the full vector-valued Plancherel transform may nevertheless normalize the
   actual geometric weak generators by density ratios. That is an operator
   representation issue, not a dynamical-\(H\) field.

Thus:

\[
 \boxed{\text{static }H\text{ is derived},}
\qquad
 \boxed{\text{dynamical local }H\text{ is not composite of current fields}.}
\]

The strongest non-postulatory next calculation is the exact
vector-valued-Plancherel image of the six geometric weak generators.

## 1. What \(H\) actually is

SC226 derives four mutually absolutely continuous measures

\[
 d\mu_a(\lambda)=\rho_a(\lambda)d^3\lambda.
\]

Their common-measure Radon--Nikodym operator is

\[
 \boxed{H=\frac{d\mu_{\rm spin}}{d^3\lambda}
 =\operatorname{diag}(\rho_1,\rho_2,\rho_3,\rho_4).}
\]

It is a spectral density on \(\mathfrak a^*\), not initially a field on
spacetime. Its eigenvalues depend on the continuous spectral parameter and
have different wall orders.

For the three double-transposition Weyl elements,

\[
 \rho_{w(a)}(w\lambda)=\rho_a(\lambda),
\]

so

\[
 \boxed{H(w\lambda)=P_wH(\lambda)P_w^{-1}.}
\]

This is the exact covariance already forced by harmonic analysis. It moves
the spectral parameter together with the channel and is the reason the SC228
Weyl crossed product preserves the physical trace.

No continuous local Pati--Salam transformation law for \(H\) follows from
this discrete identity.

## 2. Fixed-point obstruction for a composite \(H\)

Let \(\mathscr Y\) denote all currently derived local metric-bundle fields and
operators, including the Cartan flag \(\mathcal J\), the vacuum multiplier
\(Q\), the Cartan coset scalar \(\phi\), the gauge connection \(A\), and its
curvature.

At the selected vacuum,

\[
 \phi=0,\qquad A=0,\qquad F=0,
\]

while \(\mathcal J\) and \(Q\) are fixed by

\[
 K=SO(6)\times SO(4).
\]

Suppose a smooth local composite

\[
 \mathcal H[\mathscr Y](x,\lambda)
\]

were \(K\)-equivariant:

\[
 \mathcal H[k\cdot\mathscr Y]
 =R(k)\mathcal H[\mathscr Y]R(k)^{-1}.
\]

Because the vacuum \(\mathscr Y_0\) is fixed by every constant \(k\in K\),
equivariance forces

\[
 \mathcal H[\mathscr Y_0]
 =R(k)\mathcal H[\mathscr Y_0]R(k)^{-1}
 \quad\text{for every }k.
\]

The six weak generators realize every edge of the four-channel graph. Their
commutant on the channel representation is scalar. Hence

\[
 \boxed{\mathcal H[\mathscr Y_0]=h_0(\lambda)1.}
\]

But the physical density is generically noncentral:

\[
 H(\lambda)=\operatorname{diag}(\rho_1,\ldots,\rho_4),
\qquad \rho_a\ne\rho_b.
\]

This gives the fixed-point contradiction

\[
 \boxed{\text{smooth equivariant composite at a }K\text{-fixed vacuum}
 \ne H.}
\]

The result is representation-theoretic and does not depend on a proposed
kinetic term.

## 3. Why the existing 24 Cartan scalars cannot orient \(H\)

The Cartan scalar tangent space is

\[
 \mathfrak m\cong(\mathbf6,\mathbf4)
\]

under \(SO(6)\times SO(4)\). The tangent to a generic weak orbit of \(H\) is
the weak adjoint

\[
 T_H\mathcal O_H\cong(\mathbf1,\mathbf6).
\]

There is no \(K\)-equivariant linear map

\[
 (\mathbf6,\mathbf4)\longrightarrow(\mathbf1,\mathbf6),
\]

because the source contains a nontrivial \(SO(6)\) factor and no colour
singlet.

Equivalently, \(\phi=0\) is a fixed point under the homogeneous \(K\)-action,
so any smooth \(\mathcal H(\phi)\) again has a \(K\)-invariant value at
\(\phi=0\). The first possible weak connection made from \(\phi\) is the
quadratic Berry term

\[
 \frac12[\phi,d\phi]_{\mathfrak k},
\]

already isolated in SC268. It cannot provide the six linear Stueckelberg
orientations required to rotate a noncentral \(H\).

Choosing a nonzero \(\phi\) vacuum could evade the fixed-point theorem only by
spontaneously breaking \(K\) and supplying new vacuum data. That is not the
current Pati--Salam vacuum.

## 4. Why the gauge connection does not provide a local dressing

Write an attempted orbit field as

\[
 \mathcal H[A]=U[A]H_0U[A]^{-1}.
\]

For it to transform covariantly, a dressing \(U[A]\) must transform with an
undifferentiated gauge parameter. Linearizing around \(A=0\), write

\[
 U[A]=1+\theta[A]+O(A^2).
\]

The required transformation is

\[
 \delta_\varepsilon\theta=\varepsilon,
\]

whereas

\[
 \delta_\varepsilon A_\mu=\partial_\mu\varepsilon+O(A).
\]

Every local differential functional of \(A\) produces derivatives of
\(\varepsilon\). Obtaining \(\varepsilon\) itself requires an inverse
derivative, a Green function, a path-ordered Wilson line, or a gauge choice.
Each introduces nonlocal or additional data.

Constant gauge transformations give an even shorter obstruction:
\(A=0\) is fixed by every constant transformation, so a local equivariant
\(\mathcal H[A]\) evaluated at zero must commute with \(K\).

The dressing-field literature confirms the geometric interpretation:
existence of such a dressing reduces the principal bundle and changes the
gauge/BRST description. It is not generated automatically by a connection.

Primary references:

- [Attard--François--Lazzarini--Masson, dressing field method](https://arxiv.org/abs/1702.02753)
- [Zając, geometric dressing-field approach](https://arxiv.org/abs/2105.09919)

## 5. Passive covariance is not a dynamical gauge symmetry

One can always introduce an orbit-valued spurion

\[
 H_U=UH_0U^{-1}.
\]

Then

\[
 \operatorname{tr}(H_UX)
\]

is frame-covariant if \(H_U\) and \(X\) are transformed together. This is a
passive change of components or a family of backgrounds.

It is not a gauge symmetry of one fixed background unless \(U\) is itself a
field or gauge redundancy. On the regular spectral set, a generic
four-eigenvalue \(H_0\) has a six-dimensional weak orbit, so \(U\) supplies
six orientation/Stueckelberg variables.

If instead \(H\) is declared a fixed bundle metric and the connection is
required to preserve it,

\[
 D_\mu H=0,
\]

then integrability gives

\[
 [F_{\mu\nu},H]=0.
\]

For generic distinct channel eigenvalues, the weak Lie-algebra centralizer is
zero. Thus all six weak curvature components vanish. The fifteen colour
directions may remain because they act on a different factor, but the desired
weak gauge theory is lost.

Allowing \(D_\mu H\ne0\) requires equations, energy and BRST transformations
for \(H\). That is a genuinely dynamical weight, not a passive metric.

## 6. The vector-valued Plancherel alternative

There is one important conclusion that does not require a dynamical field.
Let

\[
 \mathcal F_{\rm Pl}:
 L^2(F_0,S_9)\longrightarrow\widehat{\mathcal H}_{\rm Pl}
\]

be the actual vector-valued Plancherel transform. A bounded skew-adjoint
geometric weak generator \(T\) has bounded spectral image

\[
 \widehat T=\mathcal F_{\rm Pl}T\mathcal F_{\rm Pl}^{-1}.
\]

In a common Lebesgue trivialization its decomposable part must satisfy

\[
 \boxed{\widehat T^*H+H\widehat T=0.}
\]

For one pure channel pair, writing \(k_{ab}=-k_{ba}\) in an orthonormal
channel frame gives the forced normalization

\[
 \boxed{
 \widehat T_{ab}
 =\sqrt{\frac{\rho_b}{\rho_a}}\,k_{ab},
 \qquad
 \widehat T_{ba}
 =-\sqrt{\frac{\rho_a}{\rho_b}}\,\overline{k}_{ab}.}
\]

Although one coefficient diverges at a wall, the full operator is bounded
between the weighted channel Hilbert spaces: conjugation by \(H^{1/2}\)
turns it into the constant skew matrix \(k\).

This observation means that the raw matrix unit used in a decomposable model
need not be the actual Plancherel image of the geometric generator. The exact
transformed operator must be computed before assigning its domain.

It does **not** solve the trace problem. Once these normalized partial
isometries make the channel projections equivalent, no trace can retain their
unequal local weights. The SC228 matrix-unit trace contradiction still
applies. Nor is it yet known whether the true transformed generator is purely
decomposable, a normalized Knapp--Stein operator, or a more general kernel.

The external vector-bundle Fourier literature establishes that the correct
transform concerns sections and nontrivial multiplicity/intertwining data,
rather than a scalar spherical transform:

- [Olbrich--Palmirotta, Fourier transform for homogeneous vector bundles on \(G/K\)](https://arxiv.org/abs/2202.06905)

## 7. Exact derived theorem

> **No-composite dynamical-density theorem.** On the current unbroken
> Pati--Salam vacuum, no smooth local \(K\)-equivariant functional of the
> already-derived metric-bundle fields can equal the noncentral SC226
> Plancherel density \(H\). A local dressing from the connection is likewise
> impossible without inverse derivatives or path/gauge data. Treating \(H\)
> as covariantly constant restricts weak curvature to its centralizer.

The theorem does not say that the physical density is arbitrary. Its
eigenvalues and discrete Weyl covariance are exactly derived. It says that
promoting their channel orientation to a continuous local field requires an
order parameter not contained in the present \(K\)-fixed vacuum data.

## 8. Programme consequence

The attempt to derive a dynamical \(H\) from current fields closes negatively.
The remaining non-postulatory work is more precise:

1. construct the full vector-valued Plancherel transform for the SC226 spin
   bundle;
2. calculate the exact spectral kernels of the six geometric weak generators;
3. verify their \(H\)-skew adjointness and common \(B_{\mathcal J}\) domain;
4. determine whether the result is decomposable, Weyl-shifted, or genuinely
   pseudodifferential in \(\lambda\);
5. keep the trace theorem separate: bounded geometric generators do not by
   themselves extend the physical diagonal trace to their full algebra.

This calculation may refine the domain conclusion of SC270. It cannot by
itself produce an exact tracial spectral action with unequal channel weights.

## Reproduction

Run: python scripts/274_dynamical_plancherel_density_gate.py
