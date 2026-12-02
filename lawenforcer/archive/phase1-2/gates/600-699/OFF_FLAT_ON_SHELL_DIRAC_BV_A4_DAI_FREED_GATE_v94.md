# Gate 693: off-flat on-shell Dirac--BV \(a_4\) bridge and Dai--Freed transport (v94)

**Status:** REGISTERED / FROZEN BEFORE CERTIFICATE  
**Date:** 2026-08-21  
**Depends on:** Gates 599--601, 604, 690--692; S1-SA, S2-LOCAL,
S6-A4FORMAL, S9-BVREL, S11-DFTRANSPORT, E1-PHYS, E3-ONE16

## 0. Number, scope and disclosed scout

Gate 692 is the current frontier and STATUS.md declares 693 next. No Gate
693 file or script existed when this registration was written. Gate 689
remains the unrelated P-ANOM reservation and is not touched.

This gate is the requested successor to Gates 690--692: replace one flat
endpoint by an explicit smooth Yang--Mills critical connection with nonzero
curvature, retain the same reduced fixed-\(\xi=1\) Dirac--BV closed calculus,
prove that the relative spectral functional reaches the local \(a_4F^2\)
constant, and transport the chiral phase by the same five-dimensional
Dai--Freed map.

The hand scout was not blind and is frozen here before any certificate exists.
It predicts:

1. the homogeneous \(SU(2)_L\) midpoint connection on the round quotient is an
   exact nonflat Yang--Mills solution;
2. the relative BV heat constant is
   \[
    \Delta a_4^{\rm BV}={3\beta\over64R};
   \]
3. the fermionic Dai--Freed phase remains \(+1\) in the Gate-692 normalization
   \(\mathfrak N_0\); and
4. the endpoint is a sphaleron with a negative bosonic mode. Therefore no
   positive massless BV Gaussian or full one-loop phase may be inferred.

The certificate must be allowed to refute any of these expectations.

## 1. Frozen geometry and explicit nonflat endpoint

Put
\[
 \Sigma=S^3_R/T^*,\qquad
 M_\beta=S^1_{\beta,\mathrm{AP}}\times\Sigma,\qquad |T^*|=24.
\]

The gauge and ghost time spin is periodic; the displayed AP label applies to
the fermion. Use Gate 604's faithful Pati--Salam bundle \(P_W\) with primitive
Wilson connection \(A_W\). Its \(SU(2)_L\) holonomy is the identity, so that
factor is globally trivial and commutes with the Wilson connection in the
other factors.

Let \(T_a=-i\sigma_a/2\), so
\[
 [T_a,T_b]=\epsilon_{ab}{}^cT_c,\qquad
 \operatorname{tr}_{\mathbf2}(T_aT_b)=-{1\over2}\delta_{ab}.
\]

Choose the Maurer--Cartan form invariant under the actual free deck action:
\(g^{-1}dg\) for a left quotient or \(-dg\,g^{-1}\) for a right quotient.
Call the resulting descended \(su(2)\)-valued form \(\Theta\), normalize the
round orthonormal coframe by
\[
 \Theta={2\over R}T_ae^a,\qquad d\Theta+\Theta\wedge\Theta=0,\qquad
 *_3(\Theta\wedge\Theta)={2\over R}\Theta,
\]
and embed it in \(su(2)_L\subset\mathfrak k_\Delta\). Define
\[
 A(c)=A_W+c\Theta_L,\qquad
 F(c)=c(c-1)\Theta_L\wedge\Theta_L.
\]

The frozen off-flat endpoint is
\[
 \boxed{A_\sharp=A_W+\frac12\Theta_L.}
\]

The certificate must establish descent, smoothness, the common bundle, and
\[
 d_{A(c)}*_3F(c)
 ={2\over R}c(c-1)(2c-1)\Theta_L\wedge\Theta_L.
\]

Thus \(A_\sharp\) is nonflat and Yang--Mills on shell. It must also reproduce
\[
 -\operatorname{tr}_{\mathbf2}\!\left(F_{\mu\nu}F^{\mu\nu}\right)
 ={3\over R^4},\qquad
 \operatorname{Vol}\Sigma={\pi^2R^3\over12},\qquad
 -\int_{M_\beta}\operatorname{tr}_{\mathbf2}(F^2)\,d{\rm vol}
 ={\beta\pi^2\over4R}.
\]

With \(S_{\rm YM}=-(2g_L^2)^{-1}\int\operatorname{tr}_{\mathbf2}F^2\), this is
\(S_{\rm YM}(A_\sharp)=\beta\pi^2/(8g_L^2R)\).

## 2. Frozen on-shell-path firewall

The phrase “smooth on-shell \(A_s\)” is split into two mathematically distinct
objects.

1. \(A_\sharp\) is a smooth nonflat **on-shell endpoint**.
2. A collar-constant connection-space interpolation
   \[
    A_s=A_W+f(s){\Theta_L\over2}
   \]
   is used for Dai--Freed transport. Its interior is generally **off shell**.

No flat-to-nonflat all-on-shell interpolation may be asserted. Indeed, for a
smooth path of Yang--Mills critical connections,
\[
 {d\over ds}{1\over2}\|F_{A_s}\|^2
 =\langle d_{A_s}^*F_{A_s},\dot A_s\rangle=0.
\]

Starting at a flat endpoint forces zero action along the whole path and hence
\(F_{A_s}=0\). A gauge/isometry orbit of \(A_\sharp\) is an on-shell family but
is not a curve of physically distinct moduli.

## 3. Frozen reduced Dirac--BV Hessian and domains

Use the Gate-690 fields, antifield convention, Gaussian weights and exact
\(B\)-field Schur elimination at background Feynman gauge \(\xi=1\). For
\(A\in\{A_W,A_\sharp\}\), the Euclidean compact blocks are
\[
 P_{0,A}=d_A^*d_A,
\]
\[
 (P_{1,A}a)_\mu
 =-\nabla_A^\rho\nabla^A_\rho a_\mu
   +{\rm Ric}_\mu{}^\nu a_\nu
   -2[F_\mu{}^\nu,a_\nu],
\]
and the left-Weyl square
\[
 P_{F,A}=D_{\beta,A,+}^*D_{\beta,A,+},\qquad
 D_{\beta,A,+}=\partial_\tau+H_A.
\]

The weights are frozen as
\[
 (w_1,w_0,w_F)=\left({1\over2},-1,-{1\over2}\right).
\]

All compact domains are literal \(H^2(M_\beta)\) graph domains on their fixed
finite-rank bundles; \(\operatorname{Dom}D_{\beta,A,+}=H^1\). On
\(X=\mathbb R\times\Sigma\), use Gate 690's Fourier/joint-spectral closed graph
domains, not a spatial \(H^2\) slogan. The second-order Lorentzian blocks are
normally hyperbolic and the Weyl Hamiltonian is self-adjoint on \(H^1\).

On-shellness is load-bearing for the background Ward identities
\[
 P_{1,A}d_A=d_AP_{0,A},\qquad
 d_A^*P_{1,A}=P_{0,A}d_A^*
\]
on the common smooth core. No claim of \(\xi\)-independence, retained-\(B\)
complex powers or an interacting quantum master theorem is allowed.

## 4. Frozen relative spectral functional

Define the unprimed compact relative BV heat trace
\[
 \Theta^{\rm BV}_{\sharp|W}(t)
 =\sum_{j=1,0,F}w_j
  \left(\operatorname{Tr}e^{-tP_{j,A_\sharp}}
       -\operatorname{Tr}e^{-tP_{j,A_W}}\right).
\]

The vector Hessian may have negative eigenvalues, but it is elliptic,
self-adjoint and bounded below, so its heat trace exists for every \(t>0\) and
has the ordinary local small-time expansion. The primary UV spectral
functional is the heat-cutoff member
\[
 \boxed{\mathcal S^{\rm BV}_{\Lambda,\beta}(\sharp|W)
 :=\Theta^{\rm BV}_{\sharp|W}(\Lambda^{-2}).}
\]

The exact target is
\[
 \Delta a_0^{\rm BV}=0,\qquad
 \Delta a_2^{\rm BV}=0,\qquad
 \mathcal S^{\rm BV}_{\Lambda,\beta}
 =\Delta a_4^{\rm BV}+O(\Lambda^{-2}).
\]

For a Laplace-transform Schwartz cutoff, the corresponding constant is
\(f(0)\Delta a_4^{\rm BV}\). No hard-edge or Gate-650 logarithm is imported.

## 5. Frozen local \(a_4F^2\) target

In the common antihermitian trace convention, the local heat coefficients to
be recomputed are
\[
 a_4(P_1)\big|_{F^2}
 =(4\pi)^{-2}\left(-{5\over3}\right)
   \int\operatorname{tr}_{\rm ad}F^2,\qquad
 a_4(P_0)\big|_{F^2}
 =(4\pi)^{-2}{1\over12}
   \int\operatorname{tr}_{\rm ad}F^2.
\]

Consequently vector plus complex ghost gives
\[
 a_4^{g+gh}\big|_{F^2}
 =(4\pi)^{-2}\left(-{11\over12}\right)
   \int\operatorname{tr}_{\rm ad}F^2.
\]

Gate 599's full-Dirac coefficient, chirality halving and the fermionic Gaussian
weight give
\[
 a_4^{F,w}\big|_{F^2}
 =(4\pi)^{-2}{1\over6}
   \int\operatorname{tr}_{16}F^2.
\]

For the \(SU(2)_L\) embedding,
\[
 \operatorname{tr}_{\rm ad}F^2=4\operatorname{tr}_{\mathbf2}F^2,\qquad
 \operatorname{tr}_{16}F^2=4\operatorname{tr}_{\mathbf2}F^2,
\]
because \(\mathbf{16}\) contains four \(SU(2)_L\) doublets. The complete
reduced BV target is therefore
\[
 \boxed{
 \Delta a_4^{\rm BV}\big|_{F^2}
 =-{3\over(4\pi)^2}\int_{M_\beta}
     \operatorname{tr}_{\mathbf2}(F_{\mu\nu}F^{\mu\nu})\,d{\rm vol}
 ={3\beta\over64R}. }
\]

Equivalently the coefficient is \(-b_0/2=-3\) in fundamental-trace units,
with \(b_0=6\) for \(SU(2)_L\) coupled to the one Weyl \(\mathbf{16}\). The
certificate must derive this from the three Laplace-type blocks rather than
insert a beta function.

## 6. Frozen mass-stabilized Wick/Feynman bridge

The homogeneous endpoint is expected to be a sphaleron. Let
\[
 m_*^2>\max_{j,A}\{0,-\inf\operatorname{spec}P_{j,A}\}
\]
and replace every second-order block by \(P_{j,A}+m_*^2\) for the contour
comparison. This common shift makes the scalar Feynman-to-Wick rotation
modewise valid on the Gate-690 branch. Since the equal-rank relative
\(a_0,a_2\) terms vanish, the shift does not change the relative \(F^2\)
constant. The finite-\(\beta\) Euclidean coefficient divided by \(\beta\) must
therefore agree with the mass-stabilized Lorentzian density coefficient,
\[
 {1\over\beta}\Delta a_4^{\rm BV}={3\over64R}.
\]

No \(m_*\downarrow0\) positive-Gaussian theorem is registered.

## 7. Frozen Dai--Freed phase target

Along the collar-constant static connection-space interpolation \(A_s\), put
\[
 L_s=\operatorname{Det}(D_{\beta,s,+})^{-1},\qquad
 Y_\gamma=[0,1]_s\times M_\beta.
\]

Flatness and on-shellness are not hypotheses of the Gate-692 reflection
argument. Staticity gives
\[
 D_{\beta,s,+}^*D_{\beta,s,+}
 =-\partial_\tau^2+H_s^2\ge{\pi^2\over\beta^2}.
\]

On the exact Dai--Freed graph domain, the same
\(\mathcal J=c(d\tau)\mathcal R_\tau\) must give
\[
 \eta_5=0,\qquad h_5\equiv0\pmod2,\qquad
 \operatorname{PT}^{\rm DF}_{\sharp|W}=+1
\]
in the independently fixed positive Quillen frames of \(\mathfrak N_0\).

Gauge and path consistency require both parts of the anomaly audit:
\(I_6(\mathbf{16})=0\) for Bismut--Freed curvature and the Gate-258/593
trivial faithful-quotient mapping-torus character for large-gauge holonomy.
The endpoint gauge action must be included when a loop closes only modulo
gauge. The preferred-time counterterm
\(d\tau\wedge{\rm CS}_3(A)\) is nonzero on this sphaleron in general and remains
explicitly excluded by \(\mathfrak N_0\); it may not be silently used to change
the phase.

This is the **fermionic determinant-line phase only**. A negative bosonic mode
produces a separate Morse/contour phase in the full BV Gaussian.

## 8. Frozen exact obligations

| ID | Required result |
|---|---|
| A1 | Prove quotient descent, common-bundle placement, nonzero curvature, the Yang--Mills equation and the exact curvature/action integral for \(A_\sharp\). |
| A2 | Prove the on-shell-path firewall and label the Dai--Freed interpolation off shell in its interior. |
| A3 | Construct the reduced \(\xi=1\) background Hessian with common closed Euclidean/Lorentzian domains and prove the on-shell Ward identities. |
| A4 | Prove that the compact relative heat functional exists with \(\Delta a_0=\Delta a_2=0\). |
| A5 | Recompute the vector, ghost and Weyl \(a_4F^2\) coefficients and obtain \(3\beta/(64R)\) from the explicit endpoint. |
| A6 | Establish the common-mass Wick/Feynman constant-term bridge without claiming a massless positive determinant. |
| A7 | Extend the exact Dai--Freed graph-domain pairing to the nonflat static path and obtain phase \(+1\) in \(\mathfrak N_0\). |
| A8 | Prove gauge/path consistency using local and global anomaly cancellation, including endpoint gauge action for loops. |
| A9 | Exhibit the sphaleron negative direction and keep its bosonic contour phase, the gauge-\(\xi\) family, absolute Lorentzian trace and noncompact Fock line outside the result. |

## 9. Pre-registered kills

- **K0 -- number collision.** Gate 693 was already occupied or a reservation
  was overwritten.
- **K1 -- descent/bundle failure.** The Maurer form does not descend for the
  declared deck action or is added across unrelated bundles.
- **K2 -- on-shell-path inflation.** The affine/homogeneous interpolation is
  called a path of Yang--Mills solutions.
- **K3 -- flatness or action error.** \(F_\sharp=0\), the Yang--Mills equation
  fails, or the exact quotient integral is not reproduced.
- **K4 -- flat-Hodge substitution.** The curved background Hessian is replaced
  by Gate 690's flat Hodge Laplacian and the \(-2\,{\rm ad}F\) term is omitted.
- **K5 -- wrong BV weight/coefficient.** A Dirac-only \(a_4\), ghost parity or
  doubled-Weyl convention is reported as the complete BV coefficient.
- **K6 -- negative-mode concealment.** The sphaleron is called stable, its
  Gaussian positive, or the mass regulator is removed without a contour/Morse
  theorem.
- **K7 -- phase conflation.** Fermionic Dai--Freed phase \(+1\) is called the
  full bosonic-plus-fermionic one-loop phase.
- **K8 -- anomaly/gauge omission.** Open-cylinder pairing is used as a
  quotient-configuration-space holonomy theorem without the endpoint gauge
  action and global anomaly character.
- **K9 -- counterterm injection.** A preferred-time
  \(d\tau\wedge{\rm CS}_3\) term is admitted silently.
- **K10 -- Lorentzian/global inflation.** A compact heat constant or
  per-time Wick continuation is called an absolute Lorentzian trace, a
  noncompact Fock determinant or a full-\(Y\) theorem.
- **K11 -- gauge-family inflation.** Fixed \(\xi=1\) is called a Nielsen or
  gauge-parameter-independence theorem.
- **K12 -- source/certificate failure.** An exact identity or maintained
  analytic source cannot be reproduced.

## 10. Registered exits

1. **EXIT A -- OFF-FLAT \(a_4\)/DAI--FREED BENCHMARK CONSTRUCTED.** A1--A9
   pass. The result is conditional on the Gate-604 physical bundle and
   \(\mathfrak N_0\), and retains every hard stop above.
2. **EXIT H -- HEAT CONSTANT ONLY.** The nonflat endpoint and compact local
   \(a_4\) theorem hold, but the Lorentzian or determinant-line bridge fails.
3. **EXIT P -- PHASE ONLY.** Dai--Freed transport survives, but no complete
   reduced BV \(a_4\) constant is proved.
4. **EXIT O -- OFF-FLAT CONSTRUCTION OBSTRUCTED.**
5. **EXIT X -- SOURCE OR CERTIFICATE FAILURE.**

## 11. Frozen maintained sources

- Gates 599--601 for the formal/local Dirac \(a_4\) boundary and propagation;
- Gates 604 and 690--692 for the physical bundle, fixed-\(\xi=1\) calculus,
  thermal determinant line and normalization;
- M. S. Volkov, *Sphaleron on \(S^3\)*,
  [arXiv:hep-th/9609200](https://arxiv.org/abs/hep-th/9609200), especially the
  homogeneous path, midpoint solution and fluctuation determinant;
- D. V. Vassilevich, *Heat kernel expansion: user's manual*,
  [arXiv:hep-th/0306138](https://arxiv.org/abs/hep-th/0306138), especially the
  Laplace-type \(a_4\), Yang--Mills vector/ghost and spinor formulas;
- X. Dai and D. S. Freed, *Eta-Invariants and Determinant Lines*,
  [arXiv:hep-th/9405012](https://arxiv.org/abs/hep-th/9405012), with the 2001
  erratum.

Everything above this line is frozen before the Gate-693 certificate is
created or run.

---

# Evaluation

## 12. Verdict

**EXIT A -- OFF-FLAT \(a_4\)/DAI--FREED BENCHMARK CONSTRUCTED.**

On the exact Gate-604 Wilson bundle, the connection
\[
 \boxed{A_\sharp=A_W+\frac12\Theta_L}
\]
is smooth, nonflat and Yang--Mills on shell.  For the reduced fixed-\(\xi=1\)
Dirac--BV heat functional,
\[
 \boxed{
 \mathcal S^{\rm BV}_{\Lambda,\beta}(\sharp|W)
 ={3\beta\over64R}+O(\Lambda^{-2}).}
\]

The constant is exactly the integrated local vector-plus-ghost-plus-one-Weyl
\(a_4F^2\) coefficient.  After a common positive mass shift, the same
coefficient is obtained from the static Feynman branch per unit time:
\[
 \boxed{\Delta a_4^{\rm BV}/\beta={3\over64R}.}
\]

For the chiral determinant line, the nonflat static interpolation has
\[
 \boxed{\operatorname{PT}^{\rm DF}_{\sharp|W}=+1}
\]
in \(\mathfrak N_0\), with path and gauge consistency on the declared
configuration component.

The endpoint is a sphaleron, not a vacuum.  It has a negative Yang--Mills
direction, so the massless bosonic Gaussian and the full one-loop phase remain
outside this result.

## 13. Descent, curvature and the exact on-shell endpoint

Use the maintained presentation \(\Sigma=T^*\backslash SU(2)\).  The left
Maurer--Cartan form \(\Theta=g^{-1}dg\) obeys
\[
 L_\gamma^*\Theta=(\gamma g)^{-1}d(\gamma g)=g^{-1}dg
\]
and therefore descends.  With \(e^a=(R/2)\omega^a\),
\[
 \Theta=T_a\omega^a={2\over R}T_ae^a,\qquad
 \Theta\wedge\Theta
 =T_1\omega^2\wedge\omega^3+\text{cyclic}.
\]

Gate 604 has trivial \(SU(2)_L\) adjoint holonomy.  In the universal-cover
description
\[
 P_W=(SU(2)\times K_\Delta)/T^*,
\]
the \(su(2)_L\) adjoint summand is consequently trivial.  The descended
\(\Theta_L\) is a global \(\operatorname{ad}P_W\)-valued one-form, so adding it
to \(A_W\) stays in the same affine connection space.  The \(SU(4)\) and
\(SU(2)_R\) Wilson factors commute with it.

Maurer--Cartan algebra gives
\[
 F(c)=c\,d\Theta+c^2\Theta^2=c(c-1)\Theta^2,
\]
and
\[
 *_3\Theta^2={2\over R}\Theta,\qquad
 d_{A(c)}\Theta=(2c-1)\Theta^2.
\]
Therefore
\[
 d_{A(c)}*_3F(c)
 ={2\over R}c(c-1)(2c-1)\Theta^2.
\]
The homogeneous critical points are exactly \(c=0,\frac12,1\); \(c=0,1\)
are flat and \(c=\frac12\) is nonflat.  With zero matter background, the
four-dimensional static Yang--Mills equation on
\(\mathbb R\times\Sigma\) or \(S^1_\beta\times\Sigma\) reduces to this
three-dimensional equation.

In the orthonormal frame, put \(q_c=4c(c-1)/R^2\).  Then
\[
 F_{23}=q_cT_1,\qquad F_{31}=q_cT_2,\qquad F_{12}=q_cT_3,
\]
so
\[
 \operatorname{tr}_{\mathbf2}(F_{ij}F^{ij})
 =-{48\over R^4}c^2(1-c)^2.
\]
At \(c=\frac12\) this is \(-3/R^4\).  Since
\[
 \operatorname{Vol}(S^3_R/T^*)={2\pi^2R^3\over24},
\]
one obtains
\[
 \int_{M_\beta}\operatorname{tr}_{\mathbf2}
 (F_{\mu\nu}F^{\mu\nu})\,d{\rm vol}
 =-{\beta\pi^2\over4R}
\]
and
\[
 S_{\rm YM}(A_\sharp)={\beta\pi^2\over8g_L^2R}.
\]
This is the full-sphere homogeneous sphaleron action divided by \(|T^*|=24\).
The static field has finite spatial energy but infinite action on all of
\(\mathbb R_t\); it is not an instanton.

## 14. The path is not an on-shell moduli curve

For a differentiable path of Yang--Mills critical connections,
\[
 {d\over ds}{1\over2}\|F_{A_s}\|^2
 =\langle d_{A_s}^*F_{A_s},\dot A_s\rangle=0.
\]
Thus action is constant along every genuine critical-moduli path.  A path
starting at \(A_W\) has zero action and must remain flat.  It cannot reach
\(A_\sharp\).

The collar-constant affine path used below is therefore deliberately off shell
away from its endpoints.  Dai--Freed transport needs a smooth family of
connections, not a family of Yang--Mills solutions.  The interpolation
parameter is neither physical time nor a five-dimensional Yang--Mills field
equation.

## 15. Background Hessian, domains and Ward identities

After the exact Gate-690 \(B\)-Schur elimination, background Feynman gauge gives
the stated \(P_{1,A}\), \(P_{0,A}\) and \(P_{F,A}\).  They are formally
self-adjoint Laplace-type operators with smooth finite-rank coefficients on
the compact cylinder.  Their Friedrichs/self-adjoint realizations have
\[
 \operatorname{Dom}P_{j,A}=H^2(M_\beta),\qquad
 \operatorname{Dom}D_{\beta,A,+}=H^1(M_\beta),
\]
up to the fixed periodic/AP time conditions, and have compact resolvent.  A
finite curvature endomorphism does not change these graph domains.

On the Lorentzian product, the second-order blocks are normally hyperbolic.
The spatial elliptic realizations are self-adjoint, bounded below and have
compact resolvent.  Fourier transformation in time therefore supplies the
same literal joint-spectral domains as Gate 690, while the first-order
\(H_A\) has domain \(H^1(\Sigma)\) and generates unitary Weyl evolution.

The commutator calculation for the background operator gives
\[
 P_{1,A}d_A-d_AP_{0,A}
 =\operatorname{ad}(d_A^*F_A)
\]
with the corresponding adjoint identity.  Hence both Ward identities hold
at \(A_W\) and \(A_\sharp\).  This is precisely where endpoint on-shellness is
used; no such assertion is made along the interior transport path.

## 16. Relative heat theorem and cancellation of \(a_0,a_2\)

Each \(e^{-tP_{j,A}}\) is trace class for \(t>0\).  The finite negative spectrum
of the vector block does not affect existence or the local \(t\downarrow0\)
expansion.  Because both endpoints live on the same bundle with identical
metric, spin structure, ranks and principal symbols, the relative \(a_0\)
coefficient vanishes.

At \(a_2\), the curvature part of the vector endomorphism has tangent trace
\(F_\mu{}^\mu=0\); the ghost has no curvature endomorphism; and the Clifford
term in the Weyl square has zero spin trace.  All connection-independent
metric terms cancel relatively.  Therefore
\[
 \Delta a_0^{\rm BV}=\Delta a_2^{\rm BV}=0.
\]

The closed four-dimensional heat expansion then gives
\[
 \Theta^{\rm BV}_{\sharp|W}(t)
 =\Delta a_4^{\rm BV}+O(t),
\]
and setting \(t=\Lambda^{-2}\) proves the registered constant-term
asymptotic.

## 17. Exact BV \(a_4F^2\) calculation

Write every operator in the Laplace convention
\[
 P=-(\nabla^2+E).
\]
For the background-gauge vector,
\[
 (E_F)_\mu{}^\nu=2\,\operatorname{ad}(F_\mu{}^\nu),\qquad
 (\Omega_F)_{\mu\nu}
 =\operatorname{ad}(F_{\mu\nu})\,\mathbf1_{T^*M}.
\]
Antisymmetry of \(F_{\mu\nu}\) gives
\[
 \operatorname{tr}E_F^2=-4\operatorname{tr}_{\rm ad}F^2,\qquad
 \operatorname{tr}\Omega_F^2=4\operatorname{tr}_{\rm ad}F^2.
\]
The universal
\((4\pi)^{-2}(180E^2+30\Omega^2)/360\) formula therefore yields
\[
 a_4(P_1)\big|_{F^2}
 =(4\pi)^{-2}\left(-{5\over3}\right)
 \int\operatorname{tr}_{\rm ad}F^2.
\]
For the scalar ghost \(E=0\), so
\[
 a_4(P_0)\big|_{F^2}
 =(4\pi)^{-2}{1\over12}
 \int\operatorname{tr}_{\rm ad}F^2.
\]
Applying weights \(+\frac12,-1\) gives
\[
 a_4^{g+gh}\big|_{F^2}
 =(4\pi)^{-2}\left(-{11\over12}\right)
 \int\operatorname{tr}_{\rm ad}F^2.
\]

Gate 599's full Dirac-square coefficient is
\[
 (4\pi)^{-2}\left(-{2\over3}\right)
 \int\operatorname{tr}_{16}F^2.
\]
The Weyl square halves it, and the fermionic Gaussian weight
\(-\frac12\) changes it to
\[
 a_4^{F,w}\big|_{F^2}
 =(4\pi)^{-2}{1\over6}\int\operatorname{tr}_{16}F^2.
\]

For the selected \(SU(2)_L\),
\[
 \operatorname{tr}_{\rm ad}=4\operatorname{tr}_{\mathbf2},\qquad
 \operatorname{tr}_{16}=4\operatorname{tr}_{\mathbf2};
\]
the second identity follows from the four doublets in
\((\mathbf4,\mathbf2,\mathbf1)\).  Consequently
\[
 -{11\over12}(4)+{1\over6}(4)=-3,
\]
and hence
\[
 \Delta a_4^{\rm BV}
 =-{3\over(4\pi)^2}
  \int_{M_\beta}\operatorname{tr}_{\mathbf2}F^2
 ={3\beta\over64R}.
\]
This derives rather than imports \(b_0=6\), since the coefficient is
\(-b_0/2=-3\) in fundamental-trace units.

## 18. Common-mass Lorentzian/Wick bridge

The spatial elliptic Hessians are bounded below.  Choose one
\(m_*^2\) larger than the absolute value of every negative lower bound.  For
each spatial eigenvalue \(\lambda\), the Gate-690 contour identity applies:
\[
 \lim_{\epsilon\downarrow0}(-i)
 \int_{\mathbb R}{d\nu\over2\pi}
 {1\over\lambda+m_*^2-\nu^2-i\epsilon}
 ={1\over2\sqrt{\lambda+m_*^2}}.
\]
At finite spatial cutoff this is exact; heat regularization and compact Weyl
bounds justify removal of that cutoff exactly as in Gate 690.  The massive
Feynman derivative and the Euclidean derivative therefore agree.

A common shift multiplies heat traces by \(e^{-tm_*^2}\).  Its constant term is
\[
 \Delta a_4(m_*)=\Delta a_4-m_*^2\Delta a_2
 +{m_*^4\over2}\Delta a_0=\Delta a_4.
\]
Thus the mass-stabilized Lorentzian density and the finite-cylinder Wick
functional have the same \(F^2\) coefficient \(3/(64R)\).

This bridge does not authorize \(m_*\downarrow0\): the unshifted sphaleron
Hessian is not positive.

## 19. Nonflat Dai--Freed phase and gauge/path consistency

For every connection on the static collar path,
\[
 D_{\beta,s,+}=\partial_\tau+H_s,\qquad
 D_{\beta,s,+}^*D_{\beta,s,+}
 =-\partial_\tau^2+H_s^2\ge{\pi^2\over\beta^2}.
\]
Thus the boundary family remains invertible even if \(H_s\) crosses zero.
Choose \(0<a<\pi^2/\beta^2\) in the exact Gate-692 Dai--Freed graph domain.

Flatness never entered the thermal-reflection proof.  The same
\(\mathcal J=c(d\tau)\mathcal R_\tau\) anticommutes with the five-dimensional
Dirac realization, reverses the normal Clifford action, commutes with the
full boundary sign and preserves its graph.  Hence \(\eta_5=0\).
Antiperiodic Fourier sectors pair as \(n\leftrightarrow-n-1\), with no fixed
sector, so \(h_5\) is even.  In the independently fixed positive Quillen
frames,
\[
 \tau(Y_\gamma)=1,\qquad
 \operatorname{PT}^{\rm DF}_{\sharp|W}=+1.
\]

The open-cylinder result is promoted to a statement on the quotient
configuration component only after composing endpoint gauge actions for
loops.  The universal \(I_6(\mathbf{16})\) vanishes, so the Bismut--Freed
connection is flat, and Gate 258/593 gives trivial large-gauge/mapping-torus
holonomy for the faithful-quotient one-\(\mathbf{16}\) system.  Parallel
transport is consequently gauge and path consistent in \(\mathfrak N_0\).

Because the background is static and purely spatial, \(F\wedge F=0\).
Nevertheless \(d\tau\wedge{\rm CS}_3(A_\sharp)\) need not vanish.  It remains
excluded as a preferred-time, non-four-dimensionally-covariant counterterm;
the phase \(+1\) is exact in the chosen scheme, not metric-derived.

## 20. Sphaleron negative mode and the full-phase firewall

Along the homogeneous curve,
\[
 S_{\rm YM}(c)
 ={2\pi^2\beta\over g_L^2R}c^2(1-c)^2,
\qquad
 S_{\rm YM}''\!\left({1\over2}\right)
 =-{2\pi^2\beta\over g_L^2R}<0.
\]
Gauge transformations leave the action fixed, so this is a genuine physical
negative direction.  In the standard background-Hessian normalization it is
the homogeneous eigenmode with eigenvalue \(-2/R^2\).  This proves at least
one negative mode, not an exact Morse index.

Accordingly:

- the compact small-time heat coefficient is rigorous;
- the common-mass Feynman/Wick bridge is rigorous;
- the fermionic Dai--Freed phase is \(+1\);
- but the unshifted bosonic determinant needs an independent contour and
  Morse-index phase.

No complete one-loop phase, stable vacuum, vacuum-selection result,
gauge-parameter theorem, absolute Lorentzian trace, noncompact Fock line or
full metric-bundle operator follows.

## 21. Obligation adjudication

| Test | Result | Evidence |
|---|---|---|
| A1 | PASS | Descended Maurer form, Wilson-dressed common bundle, exact curvature/YM polynomial and quotient action integral. |
| A2 | PASS | Yang--Mills action is constant along critical-moduli paths; the determinant-line interpolation is explicitly off shell. |
| A3 | PASS | Correct nonflat background Hessian, \(H^2/H^1\) domains, normally hyperbolic Lorentzian blocks and on-shell Ward identities. |
| A4 | PASS | Compact relative heat trace exists; equal principal data and trace identities give \(\Delta a_0=\Delta a_2=0\). |
| A5 | PASS | Vector, ghost and Weyl coefficients combine to \(-3(4\pi)^{-2}\operatorname{tr}_{\mathbf2}F^2=3\beta/(64R)\). |
| A6 | PASS | A common stabilizing mass gives the exact static contour rotation and leaves the relative \(a_4\) constant unchanged. |
| A7 | PASS | The flatness-free Gate-692 graph-domain pairing gives nonflat static transport \(+1\). |
| A8 | PASS | Local polynomial and faithful-quotient global character give gauge/path consistency, with endpoint gauge actions retained. |
| A9 | PASS | The homogeneous negative direction is explicit; bosonic Morse phase and every larger open problem remain outside scope. |

No preregistered kill fires.  The terminal registered exit is EXIT A.

## 22. Certificate record

Certificate:
`scripts/693_off_flat_on_shell_dirac_bv_a4.py`

Final run:

- computed/static checks: **35/35 PASS**;
- separately labelled sourced assertions: **12/12 PASS**;
- terminal verdict: **EXIT A -- OFF-FLAT A4/DAI--FREED BENCHMARK
  CONSTRUCTED**;
- common semantic ID: `sc693-e6ca79a71debce414c64`;
- payload SHA-256:
  `e6ca79a71debce414c64f256ffa98e2418efe1282520620d6fcec56cfaad2f30`;
- script SHA-256:
  `4CE0C9801B8F8896ED2E17648DB61A54EAC190B16059E84D4E94883CECBBE0F3`.

The first certificate run passed all 35 computed/static checks and 11 of 12
sourced text assertions.  The sole failure was an overly literal source needle
which omitted the inline-math delimiter in
`\(\operatorname{ad}P_W\)`; the written proof itself was present.  The needle
was corrected without changing any mathematical test or payload, and the
second run passed 35/35 plus 12/12.

A final adversarial read then corrected the off-shell Ward-commutator
coefficient from an erroneous `-2` to
`P_{1,A}d_A-d_AP_{0,A}=\operatorname{ad}(d_A^*F_A)`, in the displayed
anti-Hermitian/background-gauge convention.  It vanishes at both on-shell
endpoints, so the Ward identities, all heat coefficients, payload and EXIT A
are unchanged.  The certificate was rerun after this correction and again
passed 35/35 plus 12/12.
