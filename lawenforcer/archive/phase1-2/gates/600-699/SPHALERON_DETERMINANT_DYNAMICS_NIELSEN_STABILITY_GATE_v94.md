# Gate 694: quotient sphaleron determinant, dynamics, Nielsen identity and stability (v94)

**Status:** REGISTERED / FROZEN BEFORE CERTIFICATE  
**Date:** 2026-08-21  
**Depends on:** Gates 599--601, 604, 690--693; S1-SA, S5-BVOPEN,
S9-BVREL, S11-DFTRANSPORT, S12-OFFA4DF, E1-PHYS, E3-ONE16

## 0. Scope and disclosed scout

Gate 693 is the current completed frontier and no Gate 694 file or script
existed when this registration was written.  This gate adjudicates the five
requested continuations on the same round benchmark:

1. the negative-mode contour and complete character-projected one-loop
   sphaleron ratio;
2. real-time roll-off, thermal activation and Euclidean tunnelling;
3. the existence or nonexistence of a stable nonflat Yang--Mills endpoint;
4. a compact on-shell BV/Nielsen theorem for every \(\xi>0\); and
5. the minimal scalar and Einstein backreaction ledgers, including the
   one-loop gauge running and the question of dynamical selection.

The hand scout is disclosed before the certificate.  It predicts a mixed
positive/negative outcome: the quotient sphaleron has exactly one spatial
negative mode; its determinant can be written as an exact
\(T^*\)-character-projected zeta product and its decay contour fixed; the
homogeneous transition saddle has action \(\pi^2/(3g_L^2)\); the on-shell
one-loop ratio is \(\xi\)-independent when the \(B\)-normalization is retained;
but no stable nonflat pure-Yang--Mills critical point exists on the round
quotient, and the committed scalar/metric sectors do not dynamically select
the sphaleron.  The certificate is allowed to refute every prediction.

## 1. Frozen exits

- **EXIT A -- complete promotion.**  All five requested branches close with a
  stable nonflat endpoint and a fully selected scalar--gravity vacuum.
- **EXIT B -- determinant/dynamics theorem plus stability no-go.**  The
  contour, projected determinant, transition saddle and Nielsen theorem close,
  while stable-background and scalar--gravity selection are killed or remain
  conditional on new physical input.
- **EXIT R -- representation only.**  Only a formal, unevaluated determinant
  representation is obtained.
- **EXIT X -- failure.**  A frozen arithmetic, domain, gauge, contour or
  descent test fails.

The expected exit is B, not A.

## 2. Frozen geometry and homogeneous reduction

Use Gate 693's connection
\[
 A(c)=A_W+c\Theta_L,\qquad
 F(c)=c(c-1)\Theta_L^2,
\]
on \(\Sigma=S^3_R/T^*\).  The Lorentzian homogeneous action must reduce to
\[
 L_{\rm hom}={\pi^2R\over2g_L^2}\dot c^{,2}
 -{2\pi^2\over g_L^2R}c^2(1-c)^2 .
\]
The certificate must reproduce
\[
 E_{\rm sph}={\pi^2\over8g_L^2R},\qquad
 \ddot c+{4\over R^2}c(1-c)(1-2c)=0,
\]
and, at \(c=1/2+q\),
\[
 \ddot q-{2\over R^2}q+O(q^3)=0,
 \qquad \lambda_-=-{2\over R^2},\qquad
 \Omega_-={\sqrt2\over R}.
\]

The exact real-time motion at arbitrary homogeneous energy is the quadrature
\[
 t-t_0=\sqrt{{M\over2}}
 \int_{c_0}^{c(t)}{du\over\sqrt{E-V(u)}},\quad
 M={\pi^2R\over g_L^2},\quad
 V={2\pi^2\over g_L^2R}c^2(1-c)^2.
\]
No deterministic decay time is assigned to the exactly static saddle; a rate
requires an ensemble or a tunnelling boundary condition.

## 3. Frozen Euclidean saddle and homogeneous tunnelling determinant

With the stated orientation, the descended self-dual solution is
\[
 {dc_I\over d\tau}={2\over R}c_I(1-c_I),\qquad
 c_I(\tau)={1+\tanh((\tau-\tau_0)/R)\over2}.
\]
It connects \(A_W\) to the flat connection \(A_W+\Theta_L\), whose
\(SU(2)_L\) holonomy is the canonical nonabelian \(T^*\) inclusion.  It is not
a return to the original Wilson flat sector.  The frozen topological and
action targets are
\[
 \Delta CS={1\over24},\qquad
 S_I={8\pi^2\over g_L^2}\Delta CS
 ={\pi^2\over3g_L^2}.
\]

In the homogeneous truncation the nonzero instanton fluctuation operator is
\[
 \mathcal O_I=-\partial_\tau^2+{4\over R^2}
 -{6\over R^2}\operatorname{sech}^2((\tau-\tau_0)/R),
 \qquad \mathcal O_0=-\partial_\tau^2+{4\over R^2}.
\]
The certificate must obtain
\[
 {\det{}'\mathcal O_I\over\det\mathcal O_0}={R^2\over48},\qquad
 K_{\rm hom}={4\sqrt3\over R}\sqrt{{S_I\over2\pi}},
\]
so that the homogeneous one-instanton density is
\(K_{\rm hom}e^{-S_I}\).  This is not the transverse four-dimensional
instanton determinant.

For the one-Weyl \(\mathbf{16}\), the certificate must test the spectral-flow
claim: precisely the Wilson-neutral \(SU(2)_L\) doublet has one level crossing
at \(c=1/2\).  If so, the zero-temperature Weyl determinant on the instanton
vanishes without the corresponding fermion insertion.  No vacuum-decay rate
may then be inferred from the bosonic homogeneous prefactor alone.

## 4. Frozen binary-tetrahedral projector

For \(q=0,1,2\), define
\[
 m_q(\ell)={1\over24}\sum_{\gamma\in T^*}
 \overline{\chi_q(\gamma)}\,
 \chi_{\ell}^{SU(2)}(\gamma),
\]
and set it to zero outside \(\ell\in\tfrac12\mathbb Z_{\ge0}\).  The
certificate must construct \(T^*\) explicitly, prove integrality and verify
that the one-dimensional characters occur only at integer \(\ell\).

For a left quotient in the invariant Maurer--Cartan frame, projection replaces
the cover left-factor dimension \(2\ell+1\) by \(m_q(\ell)\); it is forbidden
to divide cover degeneracies by 24.

## 5. Frozen complete gauge/ghost spectra on the quotient

Put \(\nu(n,\sigma)=3-|\sigma|\) for \(n\ge3\),
\(\nu(1,\sigma)=\delta_{\sigma0}\), and
\(\nu(2,\sigma)=2\delta_{\sigma0}+\delta_{|\sigma|1}\).  The spatial
sphaleron-vector spectrum is
\[
 R^2\lambda_{v\sharp}=n^2+\sigma^2-3,
 \quad
 d_{v\sharp}=\nu(n,\sigma)(n+\sigma)
 m_0\!\left({n-\sigma-1\over2}\right),
 \quad \sigma=0,\pm1,\pm2.
\]
The scalar/temporal/ghost sphaleron spectrum is
\[
 R^2\lambda_{s\sharp}=n^2+\sigma^2-3,
 \quad d_{s\sharp}=(n+\sigma)
 m_0\!\left({n-\sigma-1\over2}\right),
 \quad n\ge2,\quad\sigma=0,\pm1.
\]
At the flat endpoint,
\[
 R^2\lambda_{v0}=n^2+\sigma^2-1,
 \quad d_{v0}=3(n+\sigma)m_0\!\left({n-\sigma-1\over2}\right),
 \quad n\ge2,\quad\sigma=0,\pm1,
\]
and
\[
 R^2\lambda_{s0}=n^2-1,
 \quad d_{s0}=3n,m_0\!\left({n-1\over2}\right),\quad n\ge1.
\]
Terms with invalid labels or zero multiplicity are absent.  The three
\(n=1\) flat scalar modes are stabilizer zero modes and are primed.

The decisive test is that \((n,\sigma)=(1,0)\) supplies exactly one and only
one negative spatial mode on the quotient.  On the periodic thermal circle
its tower is
\[
 \lambda_k=\left({2\pi k\over\beta}\right)^2-{2\over R^2}.
\]
The Langer saddle has Morse index one exactly when
\[
 \boxed{\beta<\sqrt2\pi R}.
\]

## 6. Frozen one-Weyl spectrum and thermal determinant

Only \((4,2,1)\subset\mathbf{16}\) changes between the two endpoints.  Its
four \(SU(2)_L\) doublets carry Wilson-character multiplicities
\[
 (r_0,r_1,r_2)=(1,3,0).
\]
At the flat endpoint the spatial eigenvalues and projected multiplicities are
\[
 E^+_{k}={k+3/2\over R},\quad d^+_{k,q}=(k+2)m_q(k/2),
\]
\[
 E^-_{k}=-{k+3/2\over R},\quad
 d^-_{k,q}=(k+1)m_q((k+1)/2),\qquad k\ge0.
\]

At \(c=1/2\), for every \(\ell>0\), the proposed spatial spectrum is
\[
 {1\over R}\{,2\ell+2,;-2\ell,;
 +2\sqrt{\ell(\ell+1)},;-2\sqrt{\ell(\ell+1)},\}
\]
with right-factor multiplicities
\(2\ell+3,2\ell-1,2\ell+1,2\ell+1\), respectively, each multiplied by
\(m_q(\ell)\).  At \(\ell=0\) it is \(0\) once and \(2/R\) three times.
The certificate must derive, not assume, this spectrum from
\[
 H_\sharp={1\over R}\left(4L\!\cdot\!S+2S\!\cdot\!T+{3\over2}\right).
\]

The compact AP Quillen modulus is the zeta-renormalized product of
\(2\cosh(\beta E/2)\) over these projected modes; its Dai--Freed phase is the
Gate-693 value \(+1\).  It is a paired/Quillen modulus, not a standard
four-dimensional Seeley determinant with a nonexistent Agmon ray.

## 7. Frozen negative thimble and full one-loop ratio

Fix the normalized Gaussian measure \(dx/\sqrt{2\pi}\) on each real mode.
For \(\lambda_-=-2/R^2\), the false-vacuum half-thimble is the rotation that
makes the Langer imaginary part negative:
\[
 \int_{\mathcal J_-/2}{dx\over\sqrt{2\pi}}
 e^{-\lambda_-x^2/2}=-{i\over2\sqrt{|\lambda_-|}}.
\]

Let \(\Det'_{\zeta,\mu}\) denote the compact, minimally subtracted relative
determinant with stabilizer and negative modes omitted, using the same local
counterterm normalization \(\mathfrak N_0\) as Gates 692--693.  Normalize the
compact residual gauge-group Haar volume to one.  The frozen complete
one-loop ratio is
\[
 {Z_\sharp^{1\ell}\over Z_W^{1\ell}}
 =-{i\over2\sqrt{|\lambda_-|}}e^{-\beta E_{\rm sph}}
 {\Det'P_{0,\sharp}\over\Det'P_{0,W}}
 \left({\Det''P_{1,\sharp}\over\Det'P_{1,W}}\right)^{-1/2}
 {\Det_QD_{\sharp,+}\over\Det_QD_{W,+}}.
\]
Here \(\Det''\) omits the single negative mode as well as zero modes, while
all its nonzero Matsubara partners are retained.  The four determinant
factors are to be evaluated by the spectra in Sections 5--6, not by cover
degeneracies.

In the Morse-one temperature window, the Langer--Affleck rate is therefore
\[
 \Gamma_{\rm th}=-{\Omega_-\over\pi}
 \operatorname{Im}{Z_\sharp^{1\ell}\over Z_W^{1\ell}}>0.
\]
This exact determinant formula is acceptable as a computation only if the
certificate generates every projected multiplicity and finite truncations
converge under the declared zeta/heat subtraction.  A bare formal symbol is
EXIT R.

## 8. Frozen \(\xi\)-family and Nielsen theorem

For every \(\xi>0\), retain the same on-shell Hodge decomposition and put
\[
 P_{1,A}^{(\xi)}=P_{1,A}^{(1)}+(\xi^{-1}-1)d_Ad_A^*.
\]
On the scalar complement of \(\ker d_A\), the isometry
\(U_A=d_AP_{0,A}^{-1/2}\) must give
\[
 P_{1,A}^{(\xi)}\big|_{\operatorname{im}d_A}
 =U_A(P_{0,A}/\xi)U_A^{-1},
 \qquad
 P_{1,A}^{(\xi)}\big|_{\ker d_A^*}=P_{T,A}.
\]

The Schur-eliminated \(B\) Gaussian is not discarded.  With the same scalar
zeta regulator it contributes
\[
 Z_{B,A}(\xi)=\xi^{-\zeta_{P_{0,A}}(0)/2},
\]
which must cancel
\(\Det(P_{0,A}/\xi)=\xi^{-\zeta_{P_{0,A}}(0)}\Det P_{0,A}\)
endpoint by endpoint.  Hence
\[
 \partial_\xi\Gamma^{(1)}_{\rm BV}[A]=0
 \quad\text{for }d_A^*F_A=0,
\]
including the transverse negative-thimble phase.  Off shell, the allowed
statement is the Nielsen identity
\[
 \partial_\xi\Gamma_\xi+\left\langle C_\xi,
 {\delta\Gamma_\xi\over\delta A}\right\rangle=0,
\]
not raw gauge independence.

On the ultrastatic Lorentzian benchmark, the common closed calculus is the
orthogonal direct sum of the unchanged transverse graph domain and the
rescaled scalar longitudinal graph domain.  This restricted theorem does not
construct a general retained-\(B\) complex-power calculus and therefore does
not close `S5-BVOPEN` globally.

## 9. Frozen stable-background search

The certificate must test both:

1. the complete left-invariant \(SU(2)_L\) classification, up to constant
   gauge and right-isometry, gives only \(c=0,1/2,1\); and
2. the general rigidity theorem for a stable finite-energy Yang--Mills
   connection on a complete three-manifold with nonnegative Ricci curvature.

Since \(\operatorname{Ric}_\Sigma=2R^{-2}h>0\) and \(\Sigma\) has no local
flat factor, a stable pure-Yang--Mills critical connection must be flat.
Therefore a stable nonflat endpoint on this fixed round benchmark does not
exist, in any Wilson sector.  This is a no-go result, not permission to import
a formal spin-\(1/2\)-only adjoint embedding.

## 10. Frozen minimal scalar running and selection firewall

The minimal inner-fluctuation scalars are one tied
\(\Phi\in(1,2,2)\) and one \(\Delta\in(\bar4,1,2)\).  For one Weyl
\(\mathbf{16}\), the one-loop gauge coefficients to be checked are
\[
 \boxed{(b_4,b_L,b_R)=\left(13,{17\over3},5\right)}
\]
in \(\beta(g_i)=-(b_i/(4\pi)^2)g_i^3+\cdots\).

\(\Delta\) is an \(SU(2)_L\) singlet and cannot lift the sphaleron mode.
A nonzero covariantly constant bidoublet on the full-curvature homogeneous
background would obey \(F_{ij}\Phi=0\), forcing \(\Phi=0\).  A stable
nonconstant Yang--Mills--Higgs solution is a new nonlinear PDE problem and is
not inferred.

The existing exact scalar-potential fork must be propagated: strict matching
selects the zero profile; spectral-moment matching selects a rank-two
colour/electromagnetism-breaking orbit and condenses the bidoublet at the same
scale.  Neither branch supplies the requested stable nonflat endpoint.
“Full running” beyond the displayed gauge coefficients additionally depends
on the arbitrary Yukawa matrices, scalar matching scheme and gravitational
counterterms and is not uniquely fixed by the algebraic core.

## 11. Frozen metric backreaction

At the sphaleron,
\[
 \rho={3\over2g_L^2R^4},\qquad p={\rho\over3}.
\]
For \(G_{\mu\nu}+\Lambda g_{\mu\nu}=8\pi G_NT_{\mu\nu}\), an exact static
Einstein--Yang--Mills product exists only at
\[
 \boxed{R^2={8\pi G_N\over g_L^2},\qquad
 \Lambda={3\over2R^2}={3g_L^2\over16\pi G_N}.}
\]
It is not a selected vacuum: besides the gauge sphaleron mode, the homogeneous
scale perturbation obeys
\[
 \ddot\epsilon={2\over R^2}\epsilon.
\]
A scalar vacuum energy merely shifts \(\Lambda\); it does not remove either
negative direction without a new coupled solution and Hessian.

## 12. Kills and propagation

The primary analytic anchors to be checked rather than treated as numerical
inputs are: Volkov, `hep-th/9604054`, Eqs. 5.16--5.20 for the complete cover
spectrum and unique negative mode; Smilga, `hep-th/9504117` for the
homogeneous instanton/sphaleron family; Stern, `arXiv:0808.0667`, Theorem 1.4
for stable Yang--Mills rigidity on three-manifolds; and the on-shell Nielsen
cancellation exhibited in Baacke--Heitmann, `hep-th/9905201`.

- **K0:** Gate-number collision.
- **K1:** any division of cover degeneracies by 24.
- **K2:** more or fewer than one quotient spatial gauge negative mode.
- **K3:** use of the Langer saddle outside \(\beta<\sqrt2\pi R\).
- **K4:** a full zero-temperature tunnelling rate that ignores the Weyl zero
  mode or the transverse instanton determinant.
- **K5:** dropping the regulated \(B\)-normalization in the \(\xi\)-family.
- **K6:** claiming off-shell raw \(\xi\)-independence.
- **K7:** claiming a stable nonflat pure-Yang--Mills background on the round
  quotient.
- **K8:** calling the tuned Einstein-static sphaleron dynamically selected or
  stable.
- **K9:** importing an \(H_{15}\), a second bidoublet, fixed Yukawa matrices or
  gravitational counterterms as derived data.
- **K10:** changing the Gate-692 Dai--Freed normalization or multiplying the
  fermionic phase \(+1\) by a spurious three-dimensional eta root.

If EXIT B passes, add one restricted conditional side row after
`S12-OFFA4DF`; retain `S3-LOR` and `S5-BVOPEN` verbatim as open general
problems.  Propagate the stable-background no-go, the thermal-window and
zero-mode firewalls to the current-state and logical-chain ledgers.

## 13. Evaluation: exact homogeneous dynamics

The certificate constructs the projector and the reduced mechanics and gives
**EXIT B**.  With \(h=2c-1\),

\[
 L_{\rm hom}={\pi^2R\over8g_L^2}\dot h^{\,2}
 -{\pi^2\over8g_L^2R}(1-h^2)^2,
 \qquad \Omega_-={\sqrt2\over R}.
\]

Besides the energy quadrature, the barrier-energy separatrix is explicit:

\[
 h(t)={\sqrt2\over
 \cosh(\sqrt2(t-t_0)/R)}.
\]

It is homoclinic: in the closed homogeneous system it leaves and returns to
the sphaleron.  It is not irreversible decay.  With a declared heat bath and
damping eigenvalue \(\kappa\), the one-coordinate Langer result is

\[
 {Z_{\rm sph}^{\rm hom}\over Z_{\rm vac}^{\rm hom}}
 ={1\over2i}{\sinh(\beta/R)\over
 \sin(\beta/(\sqrt2R))}
 \exp\!\left[-{\pi^2\beta\over8g_L^2R}\right],
\]

\[
 \Gamma_{\rm hom}={|\kappa|\over2\pi}
 {\sinh(\beta/R)\over\sin(\beta/(\sqrt2R))}
 \exp\!\left[-{\pi^2\beta\over8g_L^2R}\right].
\]

Weak damping sets \(|\kappa|=\sqrt2/R\); the metric-bundle programme itself
does not supply a bath or damping law.

The Euclidean kink passes all descent and action checks:

\[
 Q={1\over24},\qquad S_I={\pi^2\over3g_L^2},\qquad
 {\det{}'\mathcal O_I\over\det\mathcal O_0}={R^2\over48},
\]

\[
 K_{\rm hom}={4\sqrt3\over R}\sqrt{{S_I\over2\pi}}.
\]

This constructs an explicit fractional \(SU(2)_L\) self-dual saddle with the
same action scale, not the \(SU(4)\) saddle or Yukawa zero-mode vertex required
by the hierarchy mechanism.
Its endpoints have inequivalent flat \(SU(2)_L\) holonomies on the quotient,
so it is sector mixing unless the path integral is declared to sum those
holonomy sectors.

## 14. Evaluation: exact Morse index, contour and projected determinant

Volkov's cover spectrum has one physical spatial negative mode and no other
negative or sphaleron-zero modes.  Restriction to the \(T^*\)-invariant
subspace cannot create new negative modes, while the unique mode
\(\delta A\propto\Theta_L\) descends.  Hence

\[
 \operatorname{ind}_{\rm Morse}^{\rm spatial}(A_\sharp)=1,
 \qquad\lambda_-=-{2\over R^2}.
\]

On the circle, away from thresholds,

\[
 \mu_\beta=1+2\left\lfloor{\beta\over\sqrt2\pi R}\right\rfloor.
\]

At \(\beta=m\sqrt2\pi R\), there are \(2m-1\) negative modes and two new
zero modes.  The one-negative-mode Langer formula is therefore restricted to
\(\beta<\sqrt2\pi R\).

The outgoing false-vacuum half-thimble has phase \(-i\).  Including every
nonzero Matsubara partner of the unstable spatial oscillator gives

\[
 Z_-={1\over4i\sin(\beta/(\sqrt2R))}.
\]

The certificate builds every \(T^*\)-projected gauge/ghost multiplicity and
the full midpoint Weyl spectrum; the defining-half-plane spatial zeta sums
converge at the displayed numerical checkpoints.  In the common heat/zeta
finite-part scheme, let \(\mathcal R_\beta>0\) denote the stable projected
vector/ghost ratio, the positive AP one-\(\mathbf{16}\) Quillen modulus and
the explicitly chosen stabilizer normalization.  Then

\[
 {Z_\sharp\over Z_W}
 ={\mathcal R_\beta\over4i\sin(\beta/(\sqrt2R))}
 \exp\!\left[-{\pi^2\beta\over8g_L^2(R)R}\right],
\]

and conditionally

\[
 \Gamma_{\rm th}={|\kappa|\over4\pi
 \sin(\beta/(\sqrt2R))}\,
 \mathcal R_\beta
 \exp\!\left[-{\pi^2\beta\over8g_L^2(R)R}\right].
\]

This is an exact, evaluable character-projected determinant functional, not
a numerical prediction for a physical rate.  In particular, the cover result
cannot be divided by 24.  The unequal endpoint stabilizers
\(\dim\mathfrak h_W=13\), \(\dim\mathfrak h_\sharp=10\) require a declared
stratified Haar/collective-coordinate normalization; the certificate chooses
unit normalized compact Haar volumes but does not derive that measure from
the metric-bundle theory.

## 15. Evaluation: the chiral zero mode blocks a vacuum tunnelling rate

Along the full path,

\[
 H(c)=R^{-1}\left(4L\cdot S+4cS\cdot T+{3\over2}\right).
\]

In the middle \(K=\ell\) sector,

\[
 RH_\ell(c)=
 \begin{pmatrix}
 3/2-3c&2\sqrt{\ell(\ell+1)}\\
 2\sqrt{\ell(\ell+1)}&c-1/2
 \end{pmatrix},
\]

whose determinant is
\(-3(c-1/2)^2-4\ell(\ell+1)<0\) for \(\ell>0\).  Only the
\(\ell=0,q=0\) singlet crosses:

\[
 E_0(c)={3/2-3c\over R}.
\]

Because the four \(SU(2)_L\) doublets have Wilson counts \((1,3,0)\), the
APS spectral-flow magnitude is exactly one.  The massless one-\(\mathbf{16}\)
instanton therefore has one chiral zero mode.  Its vacuum-to-vacuum
determinant vanishes; the nonzero semiclassical object is a fermion-inserted
matrix element.  The AP thermal sphaleron determinant remains nonzero because
there is no zero Matsubara frequency.

The Hamiltonian may differ from the Gate-330 orientation by one global sign.
That reverses the direction of spectral flow but changes neither its absolute
value, the \(2\cosh\) modulus, the zero mode nor the Dai--Freed phase \(+1\).

## 16. Evaluation: compact Nielsen theorem and Lorentzian limit

For every \(\xi>0\), the compact Euclidean nonminimal operator is strongly
elliptic and self-adjoint on \(H^2\).  On shell, the exact spectral pairing is
implemented by

\[
 U_A=d_AP_{0,A}^{-1/2}:
 (\ker P_{0,A})^\perp\longrightarrow\overline{\operatorname{im}d_A},
\]

\[
 U_A^*P_{1,A}^{(\xi)}U_A=P_{0,A}/\xi,
 \qquad P_{1,A}^{(\xi)}|_{\ker d_A^*}=P_{T,A}.
\]

At a matched \(P_0\)-spectral cutoff, the retained/Schur \(B\) factor
\(\xi^{-N/2}\) cancels the longitudinal vector scaling mode by mode.  Zeta
continuation gives

\[
 Z_{B,A}(\xi)=\xi^{-\zeta_{P_{0,A}}^\perp(0)/2},
\]

which cancels the vector factor endpoint by endpoint.  Consequently the
compact, on-shell, stratified one-loop functional and its physical negative
thimble are \(\xi\)-independent once the same \(B\), stabilizer and contour
data are transported.  The integrated \(a_4\) coefficient is independently
\(\xi\)-invariant: the extra longitudinal \(a_4\) is unchanged under
\(t\mapsto t/\xi\).

The all-order conditional identity is

\[
 {1\over2}(\Gamma,\Gamma)+\chi\partial_\xi\Gamma=0,
 \qquad
 \partial_\xi\Gamma=-(\Gamma,\Xi_\xi).
\]

It requires an anomaly-free regulator and measure satisfying the extended
master identity.  Off shell it is a field redefinition, not raw equality.

One frozen expectation does **not** pass: for \(\xi\ne1\) the Lorentzian
principal symbol is nonminimal and no longer normally hyperbolic.  Smooth
causal Green maps can be built on shell from the \(\xi=1\) vector and scalar
Green maps, but Gate 690's closed joint-spectral graph-domain proof cannot be
reused verbatim, and the retained \(B\) block has no compact-resolvent zeta
calculus.  Thus the compact on-shell Nielsen theorem passes conditionally;
the general Lorentzian retained-\(B\) theorem remains S5-BVOPEN.

## 17. Evaluation: no stable nonflat pure-Yang--Mills replacement

The certificate verifies the complete left-invariant classification.  After
signed singular-value reduction, the critical equations give only

\[
 c=0,\quad c={1\over2},\quad c=1,
\]

with the middle point the sphaleron and the endpoints flat.  More generally,
Stern's three-dimensional rigidity theorem applies because
\(\operatorname{Ric}_\Sigma=2R^{-2}h>0\): every stable finite-energy
Yang--Mills connection on the round quotient is flat.  This covers
nonhomogeneous connections, all bundles and all Wilson sectors.  Therefore
the requested stable nonflat pure-Yang--Mills background does not exist.

## 18. Evaluation: scalars, running and gravity

If \(\Phi(1,2_L,2_R)\) and \(\Delta(\bar4,1,2_R)\) are declared ordinary
elementary complex EFT fields alongside one Weyl \(\mathbf{16}\), the exact
one-loop gauge coefficients are

\[
 (b_4,b_L,b_R)=\left(13,{17\over3},5\right),
 \qquad \beta(g_i)=-{b_i\over16\pi^2}g_i^3+\cdots .
\]

The \(SU(2)_L\) local coefficient becomes

\[
 \Delta a_4^{\rm BV+\Phi}={17\beta\over384R}.
\]

This elementary-field declaration is not automatically the scalar theorem of
the separate dynamical spectral-action paper: there \(\Delta\) is a composite
crossed square with a field-dependent kinetic metric and three-family inputs.
That paper's two actual branches nevertheless settle the selection question:
strict matching selects the zero profile and leaves the gauge instability;
spectral-moment matching selects the wrong rank-two, colour-breaking orbit.
Neither supplies a stable nonflat endpoint.  \(\Delta\) is \(SU(2)_L\)-neutral,
and a covariantly constant nonzero \(\Phi\) is killed by
\(F_{ij}\Phi=0\).  An inhomogeneous stabilizing scalar would require a new
coupled Yang--Mills--Higgs solution and Hessian.

The pure gauge sphaleron can backreact to an exact Einstein-static product
only at

\[
 R^2={8\pi G_N\over g_L^2},\qquad
 \Lambda={3\over2R^2}.
\]

It remains doubly unstable: the gauge mode and the independent scale mode
both grow as \(e^{\sqrt2t/R}\).  A scalar vacuum energy only shifts the
effective cosmological constant.  Thus no configuration is dynamically
selected by the completed calculation; the flat sectors are the local
classical minima and the sphaleron is the transition saddle between them.

## 19. Obligation adjudication

| Requested continuation | Result | Status |
|---|---|---|
| Negative contour and full one-loop sphaleron functional | Exact Morse index, outgoing thimble, every quotient multiplicity and renormalized zeta-product formula constructed; numerical physical rate still needs bath and stratified measure. | PASS / conditional rate |
| Real-time, thermal and tunnelling dynamics | Exact homogeneous mechanics, separatrix, Langer window, self-dual kink, action and one-coordinate determinant; chiral zero mode forbids a vacuum tunnelling determinant. | PASS with firewall |
| Stable nonflat on-shell background | General rigidity theorem proves none exists in pure YM on the fixed round quotient. | NO-GO |
| Gauge-\(\xi\) BV/Nielsen theorem | Compact on-shell matched-\(B\) cancellation and integrated \(a_4\) independence proved; general Lorentzian retained-\(B\) calculus remains open. | PARTIAL PASS |
| Scalar sector, running and metric backreaction | Elementary-scalar gauge running and exact Einstein tuning computed; scalar branches and two negative modes exclude dynamical selection. | NEGATIVE selection result |

No arithmetic, projector, contour, descent, local-coefficient or
Dai--Freed-phase kill fires.  The failed Lorentzian/common-domain expectation
and the absence of a stable endpoint rule out EXIT A.  The terminal registered
exit is **EXIT B**.

## 20. Certificate record

Certificate: scripts/694_sphaleron_dynamics_nielsen_stability.py.

Final run:

- computed/static checks: **40/40 PASS**;
- separately labelled sourced assertions: **13/13 PASS**;
- terminal verdict: **EXIT B -- exact reduced determinant/dynamics theorem;
  stable-YM no-go**;
- common semantic ID: sc694-46a523e5a84fcfb0a6a7;
- payload SHA-256:
  46a523e5a84fcfb0a6a750514ef87c1a764df5e9351915c2da3b1f95a4a2f007;
- script SHA-256:
  4106D62B7B965F74C0A3A43D0A5CC2688DE666B0916D35D37EC9E9EEC90A2838.

The first run exposed one mistyped threshold test and two overly literal
source needles.  They were corrected without changing a target formula or
semantic payload; the final run then passed 40/40 plus 13/13.
