# Cubic-vertex and charged-profile existence gate

## Executive result

The object

\[
 \boxed{\text{canonically normalized cubic boundary vertex}
 +\text{dynamically nonzero charged profile}}
\]

does **not** exist in the present \(Y^{14}\) construction.

There is a close kinematical near miss:

- the transferred parent calculus contains a fundamental
  \[
  \Delta\in(2_R,1_L,4);
  \]
- ordinary Dirac cubic vertices through
  \((2_R,2_L,1)\) exist;
- nonzero \(\Delta\) stationary points exist on the \(S=0\) boundary of the
  transferred scalar field space.

But the desired Majorana object fails at three independent levels.

First, there is no elementary gauge-invariant cubic containing two
right-handed fermions and one \(\Delta\). For

\[
 R_R=(2_R,1_L,4),
\]

three \(SU(2)_R\) doublets contain no singlet. Independently, the \(SU(4)\)
centre forbids a singlet in either \(4\otimes4\otimes4\) or
\(4\otimes4\otimes\bar4\). The first allowed Majorana carrier is quadratic:

\[
 \operatorname{Sym}^2(2,4)
 =(3,10)\oplus(1,6).
\]

Accordingly, on the transferred seed that satisfies first order on the
Standard Model subalgebra,

\[
 H_{\dot aI\dot bJ}
 =(k^R)^*\Delta_{\dot aJ}\Delta_{\dot bI}.
\]

The fermionic Majorana interaction is therefore a two-fermion/two-\(\Delta\)
composite interaction, not a cubic with one \(\Delta\).

Second, \(k^R\) remains the input symmetric generation matrix. Because the
observable finite algebra acts as the identity on
\(K_{\rm reg}\), every finite one-form factorizes:

\[
 (a_0\otimes1)
 [D_{\rm gauge}\otimes M,\ a_1\otimes1]
 =
 a_0[D_{\rm gauge},a_1]\otimes M.
\]

Inner fluctuation changes the gauge scalar but cannot rotate or normalize the
generation tensor \(M\). Thus the pointed \(C_{0L}\) direction is not a
dynamical scalar field in the gauge-safe coefficient branch. It remains a
direction inside the input space

\[
 M_R\in\operatorname{Sym}_3(\mathbb C).
\]

Third, the available nonzero \(\Delta\) extrema are not stable full-field
vacua. With \(S=0\), \(\mu=F_2/F_0\), and
\(\kappa=|k^R|\), both

\[
 \Delta_1=w\,e_{11},
 \qquad
 \Delta_2=w(e_{11}+e_{22}),
 \qquad
 w^4=\frac{\mu}{\kappa^2},
\]

are stationary. Their normalized potential values are

\[
 P(\Delta_1)=-\frac{\mu^2}{2},
 \qquad
 P(\Delta_2)=-2\mu^2.
\]

The rank-two point is preferred within the isolated \(\Delta\) sector.
Nevertheless \(X=H^\dagger H\) has a nontrivial kernel at both points. For an
\(S\)-variation supported in that kernel,

\[
 P(\varepsilon)-P(0)
 =-2\mu\varepsilon^2+\varepsilon^4,
\]

so the real Hessian is

\[
 \frac{d^2P}{d\varepsilon^2}(0)=-4\mu<0.
\]

Both nonzero extrema are full-field saddles. The reachable global minimum has

\[
 \Delta=0,\qquad SS^\dagger=\mu I_8,\qquad P_{\min}=-8\mu^2.
\]

The exact audit is
scripts/308_cubic_vertex_charged_profile_existence.py (50/50 PASS).

## 1. Representation-theoretic cubic obstruction

The right-handed Pati--Salam fermion carrier is

\[
 R_R=(2_R,1_L,4).
\]

An elementary Majorana Yukawa vertex with the fundamental scalar
\(\Delta=(2_R,1_L,4)\) would require a singlet in

\[
 R_R\otimes R_R\otimes\Delta
\]

or in the variant with \(\bar\Delta\).

For \(SU(2)\),

\[
 2\otimes2=1\oplus3,
\]

and hence

\[
 2\otimes2\otimes2=2\oplus2\oplus4.
\]

There is no singlet.

For \(SU(4)\), let \(z=iI_4\) be the central generator. Its action on
\(4\otimes4\otimes4\) is \(i^3=-i\), while its action on
\(4\otimes4\otimes\bar4\) is \(i^2(-i)=i\). Neither phase is one, so neither
tensor product contains an invariant.

Thus

\[
 \operatorname{Hom}_{G_{\rm PS}}
 (R_R\otimes R_R\otimes\Delta,\mathbb C)=0.
\]

The symmetric right-fermion bilinear instead decomposes as

\[
 \begin{aligned}
 \operatorname{Sym}^2(2\otimes4)
 &=
 \bigl(\operatorname{Sym}^2 2\otimes\operatorname{Sym}^2 4\bigr)
 \oplus
 \bigl(\Lambda^2 2\otimes\Lambda^2 4\bigr)\\
 &=(3,10)\oplus(1,6).
 \end{aligned}
\]

The dimensions agree:

\[
 36=3\cdot10+1\cdot6.
\]

The quadratic composite \(\Delta\Delta\) carries exactly these
representations. This explains why the generalized second-order fluctuation
produces \(H\sim\Delta\Delta\).

### Generic-initial-Dirac escape

If the parent initial Dirac operator is taken generic rather than satisfying
first order on the Standard Model subalgebra, the

\[
 (3_R,1_L,10)\oplus(1_R,1_L,6)
\]

field may be fundamental rather than composite. It can then support an
ordinary cubic Majorana vertex, using the conjugate carrier as required by
conventions.

This is a genuine mathematical escape, but it is not present in the
transferred \(Y^{14}\) seed. It enlarges the initial finite Dirac data and
introduces precisely the extra Majorana field and coupling that the
construction was meant to derive.

## 2. Dirac cubics exist but are not normalized predictions

For left and right fermions,

\[
 R_L=(1_R,2_L,4),
 \qquad
 R_R=(2_R,1_L,4),
\]

one has

\[
 \bar4\otimes4=1\oplus15.
\]

Therefore the gauge representations admit Dirac scalar channels

\[
 (2_R,2_L,1),
 \qquad
 (2_R,2_L,15).
\]

The singlet channel is carried by \(\phi\); the adjoint channel appears in the
\(\phi\)-\(\Sigma\) composite structure. These give kinematically valid cubic
fermion vertices.

But with three generations their coefficients are

\[
 M_e,M_\nu,M_u,M_d\in M_3(\mathbb C).
\]

Representation theory normalizes Clebsch maps after choosing invariant inner
products; it does not select these four matrices. Canonical normalization of
the scalar kinetic term can fix one overall norm, but it cannot select a
direction in the nine-complex-dimensional generation coefficient space.

The Majorana coefficient space similarly remains

\[
 \operatorname{Sym}_3(\mathbb C),
 \qquad \dim_{\mathbb C}=6.
\]

Normalizing its Frobenius norm would still leave a projective family of
directions, including the unfixed charged/neutral ratio found in SC307.

## 3. Why generation pointing does not create a scalar

On the gauge-safe regular-generation branch,

\[
 \mathcal H_F^{\rm reg}
 =\mathcal H_F^{(1)}\otimes K_{\rm reg},
 \qquad
 \pi(a)=\pi_F(a)\otimes1_3.
\]

Let a seed finite-Dirac block be

\[
 D_X=D_X^{(1)}\otimes M_X.
\]

Every represented one-form is a sum of terms

\[
 (\pi(a_0)\otimes1)[D_X,\pi(a_1)\otimes1]
 =
 \pi(a_0)[D_X^{(1)},\pi(a_1)]\otimes M_X.
\]

Hence the scalar fluctuation space is determined by the one-family gauge
calculus, while the generation matrix is carried through unchanged.

This proves:

> The parent \(\Delta\), \(\phi\), and \(\Sigma\) fields are gauge multiplets,
> not generation-link fields. The pointed-McKay bridge \(C_{0L}\) is not a
> fluctuating component of any of them on the coefficient branch.

Promoting \(C^*(\mathbb Z_3)\) to the local observable algebra could produce
generation link fields. The earlier gauge-cost theorem shows that this is a
different theory: the untwisted branch adds \(U(1)_X\), while ordinary first
order forces neutral Yukawas diagonal unless link fields and further
generalized calculus are introduced.

## 4. Classification of nonzero transferred extrema

Write

\[
 X=H^\dagger H,\qquad Y=SS^\dagger.
\]

The compact potential is

\[
 P=
 \frac12\operatorname{Tr}X^2
 +2\operatorname{Tr}(XY)
 +\operatorname{Tr}Y^2
 -\mu\operatorname{Tr}X
 -2\mu\operatorname{Tr}Y.
\]

At \(S=0\), a rank-one \(\Delta\) gives one nonzero eigenvalue of \(X\);
an equal-singular-value rank-two \(\Delta\) gives four. Radial stationarity
sets every nonzero eigenvalue to \(\mu\), producing the two values displayed
in the executive result.

These are also stationary under infinitesimal \(S\)-variations because
\(Y=SS^\dagger\) begins quadratically at \(S=0\). They are therefore genuine
stationary points of the fundamental-field potential, not merely radial
solutions.

They are not minima. Since \(\operatorname{rank}X<8\), choose a unit vector
\(v\in\ker X\) and an \(S\)-variation for which

\[
 SS^\dagger=\varepsilon^2|v\rangle\langle v|.
\]

Then the exact leading variation is

\[
 -2\mu\varepsilon^2+\varepsilon^4.
\]

The instability is independent of the detailed orientation of the nonzero
\(\Delta\).

## 5. Existence theorem

### Cubic/profile nonexistence theorem

For the transferred \(Y^{14}\) Pati--Salam seed, extended by the gauge-safe
regular-generation coefficient module:

1. the fundamental charged Majorana fluctuation
   \(\Delta\in(2_R,1_L,4)\) exists;
2. no elementary gauge-invariant cubic couples two right fermions to one
   \(\Delta\);
3. the allowed Majorana carrier is the quadratic composite
   \(H=(k^R)^*\Delta\Delta\);
4. its generation direction is the input
   \(k^R\in\operatorname{Sym}_3(\mathbb C)\);
5. inner fluctuations do not create a \(C_{0L}\)-valued generation scalar;
6. nonzero rank-one and rank-two \(\Delta\) stationary points exist, but both
   possess negative full-field directions;
7. the reachable global minimum has \(\Delta=0\).

Consequently the requested normalized cubic vertex and dynamically stable
pointed charged profile do not occur together—or separately in the required
form—in the current construction.

## 6. Minimal viable escape routes

There are two mathematically coherent next routes.

### Route A: generic parent finite Dirac operator

Make the \((3_R,10)\oplus(1_R,6)\) Majorana carrier fundamental. Then:

- an elementary cubic Majorana vertex exists;
- its kinetic normalization can be computed from the spectral action;
- its generation matrix and potential coefficients remain new initial-Dirac
  data unless independently derived from \(Y^{14}\).

This route is spectral but no longer a consequence of the presently recovered
seed.

### Route B: matched boundary EFT

Introduce a boundary field

\[
 \Phi_{\rm gen}\in3_s
\]

or directly in the pointed line generated by \(C_{0L}\), together with a
gauge-equivariant vertex and a boundary potential. A successful construction
must derive:

\[
 \langle\Phi_{\rm gen}\rangle\ne0,
 \qquad
 \frac{\beta}{\alpha}=0.976379819303\ldots,
\]

and an additional tensor that lifts the exact Dirac degeneracy found in
SC307.

This is naturally a matched relative-EFT extension. It is not present in the
bare boundary/ALE or transferred spectral actions.

## 7. Adjudication

- **Exists:** the Pati--Salam gauge scalar \(\Delta\).
- **Exists:** ordinary Dirac cubic representation channels.
- **Exists:** nonzero but unstable \(\Delta\) stationary points.
- **Absent:** an elementary cubic Majorana vertex with one \(\Delta\).
- **Absent:** geometry-fixed generation Yukawa normalization.
- **Absent:** a dynamical \(C_{0L}\)-valued scalar on the coefficient branch.
- **Absent:** a stable or global nonzero Majorana vacuum.

The boxed completion object is therefore absent from the current
\(Y^{14}\) framework.
