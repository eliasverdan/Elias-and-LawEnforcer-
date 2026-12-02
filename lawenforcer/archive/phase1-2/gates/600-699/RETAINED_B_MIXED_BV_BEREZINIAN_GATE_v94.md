# Gate 695: retained-\(B\) mixed-order BV Berezinian on the compact benchmark (v94)

**Status:** REGISTERED / FROZEN BEFORE CERTIFICATE  
**Date:** 2026-08-21  
**Depends on:** Gates 599--601, 604, 690, 692--694; S1-SA,
S5-BVOPEN, S9-BVREL, S11-DFTRANSPORT, S12-OFFA4DF, S13-SPHDYN

## 0. Scope, question and disclosed scout

Gate 694 proved the on-shell Hodge pairing for every \(\xi>0\) only after
Schur elimination of the Nakanishi--Lautrup field \(B\), with the
\(B\)-normalization and the unequal stabilizer strata left as explicit
hypotheses.  Gate 600 therefore still contains a sharper analytic question:
does the *retained* gauge--\(B\) Hessian define a closed mixed-order operator
with compact resolvent, and can its BV Gaussian be regularized without
silently assuming zeta multiplicativity?

This gate adjudicates that question on the compact thermal benchmark
\[
 M_\beta=S^1_\beta\times\Sigma,\qquad
 \Sigma=S^3_R/T^*,
\]
for the two Gate-693 on-shell connections
\[
 A_W,\qquad A_\sharp=A_W+\frac12\Theta_L,
\]
one Weyl \(\mathbf{16}\), periodic gauge/ghost/\(B\) fields, antiperiodic
fermions, \(\xi>0\), and
\[
 0<\beta<\sqrt2\pi R.
\]
The last inequality avoids physical zero-mode thresholds and leaves exactly
one sphaleron Morse direction.

The disclosed scout predicts that the coupled retained-\(B\) block does have
a mixed \(H^2/H^1\) compact-resolvent realization.  Its longitudinal
eigenvalues occur in exact pairs whose product is independent of \(\xi\).
The correct object is a common-mode paired BV pushforward; an isolated
order-zero \(B\) heat determinant and a blindly factorized absolute zeta
determinant are forbidden.  The \(13\to10\) stabilizer jump requires a
separate declared residual BV normalization.  Thus even a positive exit is a
compact one-loop benchmark theorem, not a canonical interacting BV measure
or a general Lorentzian calculus.  The certificate may refute every scout
prediction.

No Gate 695 file or certificate existed before this registration was frozen.

## 1. Frozen exits

- **EXIT A -- compact retained-\(B\) theorem.**  The on-shell Hodge
  realization is closed and compact-resolvent; the matched paired
  Berezinian exists; the residual complex is treated by the declared
  stratum-wise normalization; the result is independent of \(\xi\) and the
  auxiliary \(B\)-scale; it equals Gate 694 and preserves the local
  \(a_4F^2\), physical thimble and Dai--Freed results.
- **EXIT S -- fixed-stratum theorem / residual obstruction.**  The mixed
  operator and every nonzero quartet close, but no consistent declared
  cross-stratum residual pushforward can be supplied.
- **EXIT R -- paired cutoff only.**  Finite-mode Schur cancellation works,
  but closedness, compact resolvent, or the paired continuation is not
  established.
- **EXIT O -- operator obstruction.**  The proposed mixed graph realization
  fails closedness, self-adjointness, mixed ellipticity or compactness.
- **EXIT X -- certificate failure.**  A frozen algebra, stabilizer, heat,
  contour, source or propagation test fails.

The expected exit is A in the explicitly declared residual convention, with
the physical qualification stated in Sections 8 and 13.

## 2. Frozen on-shell Hilbert complex

For either endpoint put
\[
 P_{0,A}=d_A^*d_A,\qquad
 \mathfrak h_A=\ker P_{0,A}=\ker d_A,
\]
and let \(K_A\) be the ungauge-fixed Yang--Mills Hessian on one-forms.  The
on-shell Ward identities to be certified are
\[
 K_A d_A=0,\qquad d_A^*K_A=0.
\]
On the orthogonal complement of \(\mathfrak h_A\),
\[
 U_A=d_AP_{0,A}^{-1/2}:
 \mathfrak h_A^\perp\longrightarrow\overline{\operatorname{im}d_A}
\]
is an isometry and
\[
 L^2\Omega^1(\operatorname{ad}P_\Delta)
 =\ker d_A^*\oplus\overline{\operatorname{im}d_A}.
\]
The gauge-fixed vector operator is
\[
 P_{1,A}^{(\xi)}
 =K_A+\xi^{-1}d_Ad_A^*,
\]
and therefore
\[
 P_{1,A}^{(\xi)}\big|_{\ker d_A^*}=K_{T,A},\qquad
 U_A^*P_{1,A}^{(\xi)}U_A=P_{0,A}/\xi.
\]

The ghost, antighost and \(B\) fields in the nonzero Gaussian are all
restricted to \(\mathfrak h_A^\perp\).  Their finite-dimensional residual
parts are treated only by Section 8.

## 3. Frozen retained-\(B\) operator and contour

Introduce one common positive measure scale \(\mu_B\).  Before the convergent
\(B\)-contour rotation, the real symmetric retained Hessian is
\[
 \mathbb H^R_{A,\xi,\mu_B}
 =
 \begin{pmatrix}
 K_A&\mu_Bd_A\\
 \mu_Bd_A^*&-\xi\mu_B^2
 \end{pmatrix}.
\]
Its Schur complement with respect to the lower block is exactly
\[
 K_A+\xi^{-1}d_Ad_A^*=P_{1,A}^{(\xi)}.
\]
The infinitely many negative auxiliary directions are rotated uniformly by
\(B=ib\).  On the resulting convergent contour the longitudinal block for
\(P_{0,A}\phi=\lambda\phi\), \(\lambda>0\), is the complex symmetric matrix
\[
 H^W_{\lambda,\xi,\mu_B}
 =
 \begin{pmatrix}
 0&i\mu_B\sqrt\lambda\\
 i\mu_B\sqrt\lambda&\xi\mu_B^2
 \end{pmatrix}.
\]
With
\[
 S_{\lambda,\xi,\mu_B}
 =
 \begin{pmatrix}
 1&0\\
 -i\sqrt\lambda/(\xi\mu_B)&1
 \end{pmatrix},
\]
the frozen algebra target is
\[
 S^T H^W S
 =\operatorname{diag}(\lambda/\xi,\xi\mu_B^2),
\qquad \det S=1,\qquad \det H^W=\mu_B^2\lambda.
\]
The normalized \(B\)-measure is \(\mu_B\,db/\sqrt{2\pi}\).  Neither the
uniform auxiliary contour nor its phase may be counted as a physical
negative mode.

## 4. Frozen mixed graph realization

Let \(P_{0,A}\phi_j=\lambda_j\phi_j\) on
\(\mathfrak h_A^\perp\) and \(u_j=U_A\phi_j\).  The nonresidual real operator
must be realized as
\[
 \mathbb H_A'
 \simeq K_{T,A}\oplus
 \bigoplus_j
 \begin{pmatrix}
 0&\mu_B\sqrt{\lambda_j}\\
 \mu_B\sqrt{\lambda_j}&-\xi\mu_B^2
 \end{pmatrix}
\]
on the domain
\[
 \operatorname{Dom}\mathbb H_A'
 =
 (H^2\cap\ker d_A^*)\oplus
 U_AH^1(\mathfrak h_A^\perp)\oplus
 H^1(\mathfrak h_A^\perp).
\]
Equivalently, the two mixed coefficients obey
\[
 \sum_j\lambda_j(|x_j|^2+|y_j|^2)<\infty.
\]
The form domain target is
\[
 \operatorname{Dom}|\mathbb H_A'|^{1/2}
 =
 (H^1\cap\ker d_A^*)\oplus
 U_AH^{1/2}(\mathfrak h_A^\perp)\oplus
 H^{1/2}(\mathfrak h_A^\perp).
\]

For every \(\lambda>0\), the real longitudinal eigenvalues are
\[
 r_\pm(\lambda)
 ={ -\xi\mu_B^2\pm
 \sqrt{\xi^2\mu_B^4+4\mu_B^2\lambda}\over2},
\qquad
 r_+r_-=-\mu_B^2\lambda.
\]
Thus \(r_\pm\sim\pm\mu_B\sqrt\lambda\).  The frozen theorem target is that
\(\mathbb H_A'\) is closed and self-adjoint with compact resolvent.  In
Douglis--Nirenberg weights its principal symbol has transverse factor
\(|k|^2\) and longitudinal--\(B\) determinant
\(-\mu_B^2|k|^2\), hence is mixed elliptic for \(k\ne0\).

An \(H^2\oplus H^2\) domain is a kill.  So is the claim that isolated
multiplication by \(\xi I\) has a standalone compact-resolvent heat calculus.
The compactness claim concerns the *coupled* mixed operator only.

## 5. Frozen paired Berezinian

At a common finite \(P_0\)-spectral cutoff containing \(N\) positive modes,
\[
 \prod_{j=1}^N\det H^W_{\lambda_j,\xi,\mu_B}
 =\mu_B^{2N}\prod_{j=1}^N\lambda_j
 =\prod_{j=1}^N
 \left(\xi\mu_B^2\right)\left(\lambda_j/\xi\right).
\]
Consequently each longitudinal--\(B\)--ghost quartet contributes
\[
 \mu_B\,(\mu_B^2\lambda)^{-1/2}\lambda
 =\lambda^{1/2},
\]
independent of \(\xi\) and \(\mu_B\).

The frozen continuation is performed *after this pairing*.  In zeta notation
the contour-normalized factor is
\[
 \mathcal N_{B,A}
 =(-\mu_B^2)^{\zeta^\perp_{P_{0,A}}(0)/2},
\]
with the fixed logarithm branch inherited from the uniform \(B\)-contour, and
\[
 \Det_{\rm pair}'D_{A,\xi,\mu_B}
 =(-\mu_B^2)^{\zeta^\perp_{P_{0,A}}(0)}
 \Det_\zeta'P_{0,A}.
\]
Therefore
\[
 \mathcal N_{B,A}
 {\Det'P_{0,A}\over
  (\Det_{\rm pair}'D_{A,\xi,\mu_B})^{1/2}}
 =(\Det'P_{0,A})^{1/2}.
\]
The retained one-loop gauge/BV Gaussian must reduce to
\[
 Z^{\rm ret}_{A,\xi}
 =\mathfrak N_{\rm res,A}\,
 (\Det'P_{0,A})^{1/2}
 (\Det''K_{T,A})^{-1/2}
 \mathcal T_A,
\]
where \(\mathcal T_A\) is the separately transported physical Morse thimble.

This is a paired BV pushforward, not a standalone \(B\)-zeta determinant.
Retaining \(\mathbb H\) and also multiplying by a second Schur vector
determinant is double counting and is a kill.

## 6. Frozen absolute-zeta anomaly firewall

The ordinary absolute spectral zeta of the real mixed block is not silently
identified with the paired determinant.  Its longitudinal part has the
formal continuation
\[
 \zeta_{|D|}(s)=
 2\mu_B^{-s}\sum_{\lambda>0}\lambda^{-s/2}
 \cosh\!\left[
 s\,\operatorname{arsinh}
 {\xi\mu_B\over2\sqrt\lambda}
 \right].
\]
Relative to the paired Schur prescription, its four-dimensional local
multiplicative anomaly is to be tested in the form
\[
 \mathcal A_A(\xi,\mu_B)=
 {\xi^2\mu_B^2\over2}\operatorname*{Res}_{z=1}\zeta_{P_{0,A}}(z)
 -{\xi^4\mu_B^4\over24}
 \operatorname*{Res}_{z=2}\zeta_{P_{0,A}}(z).
\]
For \(A_\sharp\) relative to \(A_W\),
\[
 \Delta\operatorname*{Res}_{z=2}\zeta_{P_0}
 =\Delta\operatorname*{Res}_{z=1}\zeta_{P_0}=0,
\]
because the base, rank and scalar \(a_0,a_2\) data agree.  Hence this anomaly
cancels in the relative pair, although it need not vanish endpointwise.
Claiming unqualified zeta multiplicativity is a kill.

No heat trace \(e^{-t\mathbb H^R}\) is used: the real spectrum is unbounded
below.  Heat coefficients enter only through the Laplace-type Schur blocks.

## 7. Frozen heat and constant-term targets

The certificate must independently recover
\[
 \Delta a_4(P_0)
 =(4\pi)^{-2}{1\over12}
 \int_{M_\beta}\operatorname{tr}_{\rm ad}F_{\mu\nu}F^{\mu\nu}
 =-{\beta\over192R},
\]
and, using \(h_W=13\), \(h_\sharp=10\),
\[
 \Delta\zeta^\perp_{P_0}(0)
 =\Delta a_4(P_0)-\Delta h
 =3-{\beta\over192R}.
\]
Omitting \(B\) would leave the spurious relative effective-action term
\[
 -{1\over2}\left(3-{\beta\over192R}\right)\log\xi.
\]

With BV weights \(+\tfrac12\) for the vector and \(-1\) for the complex
ghost, the local gauge/ghost coefficient is
\[
 {1\over2}\left(-{5\over3}\right)-{1\over12}
 =-{11\over12}.
\]
Adding the weighted one-Weyl term must leave the Gate-693 result
\[
 \boxed{\Delta a_4^{\rm BV}={3\beta\over64R}},
\]
for every \(\xi>0\).  The retained \(B\) pushforward may not create an
additional local \(F^2\) coefficient.

## 8. Frozen residual BV convention

The stabilizer dimensions are
\[
 h_W=13,\qquad h_\sharp=10,\qquad \Delta h=-3.
\]
The nonzero Gaussian is defined on
\(\mathfrak h_A^\perp\).  The complete residual quartet
\((c_0,\bar c_0,B_0)\), the residual gauge action and its collective
coordinates are removed before the infinite-dimensional pushforward and
replaced by a finite-dimensional normalized Haar/orbit density
\(\mathfrak N_{\rm res,A}\).

This density is a **declared residual BV normalization**, not a derived
absolute orbit measure.  Equivalently, if the \(B_0\) Gaussian is temporarily
retained, it must be accompanied endpointwise by
\[
 \mathcal N_{\rm res,A}(\xi)=\xi^{h_A/2},
\]
so that it agrees with priming the entire residual complex.  Naively
retaining \(B_0\) while priming the ghost zero modes produces
\[
 {Z_{B_0,\sharp}\over Z_{B_0,W}}=\xi^{3/2}
\]
and is a hard kill.

Because the two endpoints lie on different orbit strata, this gate does not
derive a canonical numerical ratio
\(\operatorname{Vol}H_W/\operatorname{Vol}H_\sharp\), an orbit Jacobian, or
a globally smooth complement bundle along the interpolation.  It proves
\(\xi\)-independence in the declared stratum-wise convention only.  Removing
this declaration requires a future equivariant/stratified BV measure theorem.

## 9. Frozen Morse and Dai--Freed separation

The physical sphaleron mode satisfies
\[
 d_{A_\sharp}^*v_-=0,\qquad
 K_{T,\sharp}v_-=-{2\over R^2}v_-.
\]
It is therefore independent of \(\xi\) and does not mix with \(B\).  In the
Morse-one window its outgoing thermal factor remains
\[
 \mathcal T_\sharp={1\over
 4i\sin\!\left(\beta/(\sqrt2R)\right)}.
\]
At \(\beta=m\sqrt2\pi R\) the operator develops extra physical zero modes;
those thresholds are outside this gate.

The AP Weyl operator remains invertible and the Gate-692/693 Dai--Freed
transport phase in normalization \(\mathfrak N_0\) remains \(+1\).
That fermionic phase does not remove the bosonic thimble phase.  The uniform
auxiliary \(B\)-contour is not a physical instability or transition rate.

## 10. Frozen certificate requirements

The independent certificate must use only standard-library arithmetic and
must not import numerical outputs from scripts 690--694.  It must:

1. verify the frozen registration and upstream semantic identifiers;
2. reconstruct \(h_W=13\), \(h_\sharp=10\) and the orbit dimensions;
3. construct exact retained-\(B\) matrices for several \(\lambda,\xi\), prove
   the shear, determinant, inverse and unit Jacobian identities;
4. prove finite-cutoff \(\xi\)- and \(\mu_B\)-cancellation for unequal
   endpoint mode counts;
5. exhibit failures when \(B\) is omitted, mismatched or double-counted;
6. compute the naive \(\xi^{3/2}\) zero-mode ratio and its residual
   compensation;
7. recover \(\Delta a_4(P_0)\),
   \(\Delta\zeta^\perp_{P_0}(0)\) and
   \(\Delta a_4^{\rm BV}\);
8. derive the unique transverse negative mode, thermal Morse counts and
   outgoing product;
9. needle all domain, anomaly, residual-measure, Lorentzian and QME
   firewalls; and
10. emit a canonical payload SHA-256, semantic common identifier and its own
    file SHA-256.

Computed checks and sourced/written assertions must be reported separately.
No tautological equality counts as a computed check.

## 11. Frozen hard kills

Any one of the following forces EXIT R, O or X:

- treating the isolated order-zero \(B\) block as a compact heat operator;
- assigning all fields a common \(H^2\) domain;
- omitting the common \(B\)-measure scale \(\mu_B\);
- using \(e^{-t\mathbb H^R}\) despite its unbounded-below spectrum;
- assuming zeta multiplicativity or ignoring the local anomaly;
- continuing separate infinite products before common-mode pairing;
- integrating \(B_0\) while priming \(c_0,\bar c_0\) without compensation;
- claiming the declared residual normalization is a derived Haar/orbit
  measure;
- counting auxiliary \(B\)-contour directions as physical Morse modes;
- including both the retained block and its Schur determinant;
- claiming the result proves an interacting quantum master equation;
- claiming a general \(\xi\ne1\) Lorentzian complex-power calculus, absolute
  Lorentzian trace, noncompact Fock determinant line, or physical bath/rate.

## 12. Frozen sources

Primary analytic sources to be checked in the evaluation are:

- Douglis--Nirenberg, *Interior estimates for elliptic systems of partial
  differential equations*, Comm. Pure Appl. Math. 8 (1955),
  DOI 10.1002/cpa.3160080406;
- Vassilevich, *Heat kernel expansion: user's manual*,
  arXiv:hep-th/0306138;
- Schwarz, *Geometry of Batalin--Vilkovisky quantization*,
  arXiv:hep-th/9205088;
- Nielsen, Nucl. Phys. B101 (1975), DOI 10.1016/0550-3213(75)90301-6;
- Baacke--Heitmann, *Gauge invariance of the one-loop effective action of the
  Higgs field in the SU(2) Higgs model*, arXiv:hep-th/9905201;
- Volkov, *Sphaleron on \(S^3\)*, arXiv:hep-th/9604054;
- Dai--Freed, *Eta invariants and determinant lines*,
  arXiv:hep-th/9405012.

These sources do not by themselves derive this programme's residual
normalization, absolute orbit-volume ratio or Lorentzian complex powers.

## 13. Frozen propagation firewall

A positive exit may add one restricted conditional row for the compact
retained-\(B\) one-loop theorem.  It must not weaken:

- S3-LOR: no canonical physical Lorentzian trace;
- S5-BVOPEN: no general interacting BV/BRST supertrace or QME;
- Gate 690's fixed-\(\xi=1\) Lorentzian scope;
- Gate 694's contour and stratified-measure hypotheses; or
- the absence of a derived bath, irreversible rate, noncompact Fock line and
  absolute orbit measure.

The result, if positive, strengthens the compact regulator calculus and
shows that the order-zero \(B\) field is not an operator obstruction *when
coupled on shell*.  It does not complete the physical dynamics.

## 14. Frozen evaluation record

To be appended only after the registration is frozen and the independent
certificate has run.

## 15. Evaluation correction: contour and sign convention

The preregistration was frozen before the certificate.  Its finite-mode
Wick algebra is correct, but the adversarial audit found that two phrases
need an explicit evaluated convention:

1. \(B=ib\) alone is not an absolutely convergent joint \((a_L,b)\) cycle,
   because the real part then contains no \(a_L^2\) damping.  For each
   \(\lambda>0\), the evaluated full sheared cycle is
   \[
   a_L\in\mathbb R,\qquad
   b=y-{i\sqrt\lambda\over\xi\mu_B}a_L,\qquad y\in\mathbb R.
   \]
   Equivalently one performs the \(b\) Gaussian as an ordered oscillatory
   integral and then analytically continues.  The shear has determinant one
   and gives
   \[
   {1\over2}(a_L,b)H^W(a_L,b)^T
   ={1\over2}{\lambda\over\xi}a_L^2
    +{1\over2}\xi\mu_B^2y^2.
   \]
   This full sheared cycle, not the pure uniform rotation in isolation, is
   the convergent auxiliary thimble.

2. After that Wick rotation and the declared positive measure
   \(\mu_B\,dy/\sqrt{2\pi}\), the contour-normalized determinant is positive:
   \[
   \det H^W_{\lambda,\xi,\mu_B}=+\mu_B^2\lambda.
   \]
   Accordingly the evaluated continuation of the Section-5 formulas is
   \[
   \Det_{\rm pair}^{W\,\prime}D_{A,\xi,\mu_B}
   =(\mu_B^2)^{\zeta^\perp_{P_{0,A}}(0)}
    \Det_\zeta'P_{0,A},
   \]
   \[
   \mathcal N^W_{B,A}
   =(\mu_B^2)^{\zeta^\perp_{P_{0,A}}(0)/2}.
   \]
   The frozen \((-\mu_B^2)^\zeta\) notation belongs to the unrotated real
   spectral-cut block and is not used as the Wick determinant.

For completeness, at every finite common \(P_0\)-mode cutoff the real block
has one negative \(r_-\) eigenvalue for each positive scalar eigenvalue.  Its
phase is \(e^{i\pi N}\); the same paired continuation sends
\(N\) to \(\zeta^\perp_{P_0}(0)\), giving
\[
 e^{\,i\pi\zeta^\perp_{P_0}(0)}.
\]
The inverse square root contributes
\(e^{-i\pi\zeta^\perp_{P_0}(0)/2}\), while the oriented
\(B=+ib\) contour contributes
\(e^{+i\pi\zeta^\perp_{P_0}(0)/2}\).  They cancel.  The unit-Jacobian shear
adds no phase.  Thus no auxiliary phase contaminates either the physical
Morse thimble or the separately normalized Dai--Freed phase.

## 16. Evaluation: closed mixed operator and compact resolvent

Put
\[
 Q_A=P_{0,A}^{1/2}\big|_{\mathfrak h_A^\perp}.
\]
The positive elliptic scalar operator \(P_{0,A}\) on compact \(M_\beta\) has
discrete positive eigenvalues \(\lambda_j\to\infty\).  Hence \(Q_A\) is
self-adjoint on \(H^1_\perp\) and has compact resolvent.  On
\(\mathfrak h_A^\perp\oplus\mathfrak h_A^\perp\), define
\[
 D_{0,A}=
 \begin{pmatrix}0&\mu_BQ_A\\ \mu_BQ_A&0\end{pmatrix},
 \qquad
 \operatorname{Dom}D_{0,A}=H^1_\perp\oplus H^1_\perp.
\]
The constant unitary Hadamard rotation makes \(D_{0,A}\) unitarily
equivalent to
\[
 \mu_BQ_A\oplus(-\mu_BQ_A).
\]
It is therefore self-adjoint, closed and compact-resolvent.  Now
\[
 D_{\xi,A}=D_{0,A}+
 \operatorname{diag}(0,-\xi\mu_B^2)
\]
is a bounded self-adjoint perturbation on the same maximal graph domain.
For any common resolvent point, the resolvent identity is
\[
 (D_{\xi,A}-z)^{-1}
 =(D_{0,A}-z)^{-1}
 \left[1+\operatorname{diag}(0,-\xi\mu_B^2)
             (D_{0,A}-z)^{-1}\right]^{-1}.
\]
The first factor is compact and the second bounded, so the resolvent remains
compact.  This also proves the explicit eigenvalue formula and
\(r_\pm(\lambda_j)\to\pm\infty\).

On shell, \(K_Ad_A=0=d_A^*K_A\), so the Hodge unitary separates the
longitudinal block just proved from \(K_{T,A}\).  The latter is the
self-adjoint elliptic transverse Yang--Mills Hessian with
\[
 \operatorname{Dom}K_{T,A}=H^2\cap\ker d_A^*,
\]
after its finite residual kernel is split off.  Direct sum therefore gives
the maximal graph domain
\[
 \operatorname{Dom}\mathbb H_A'
 =(H^2\cap\ker d_A^*)\oplus U_AH^1_\perp\oplus H^1_\perp
\]
and a self-adjoint compact-resolvent operator.

Finally, the two eigenvector rotations of each real \(2\times2\) block are
unitary and, for large \(\lambda\),
\[
 c_1(1+\sqrt\lambda)\le 1+|r_\pm(\lambda)|
 \le c_2(1+\sqrt\lambda)
\]
with constants independent of the mode.  The graph norm is therefore
equivalent to the \(H^1\oplus H^1\) norm, while the graph norm of
\(|D_{\xi,A}|^{1/2}\) is equivalent to
\(H^{1/2}\oplus H^{1/2}\).  Together with the transverse square-root domain,
\[
 \operatorname{Dom}|\mathbb H_A'|^{1/2}
 =(H^1\cap\ker d_A^*)\oplus
 U_AH^{1/2}_\perp\oplus H^{1/2}_\perp.
\]
This direct spectral proof supplies the closedness, maximal-domain and
compactness statement that a finite symbol test alone could not establish.
The Douglis--Nirenberg symbol is consistent with it but is not being used as
a substitute for the proof.

## 17. Evaluation: paired pushforward and absolute-zeta anomaly

At every finite common \(P_0\)-mode cutoff, the full sheared Gaussian gives
\[
 \mu_B(\mu_B^2\lambda)^{-1/2}\lambda=\lambda^{1/2}.
\]
Therefore continuation of the *already paired* expression gives
\[
 \mathcal N^W_{B,A}
 {\Det'P_{0,A}\over
  (\Det_{\rm pair}^{W\,\prime}D_{A,\xi,\mu_B})^{1/2}}
 =(\Det'P_{0,A})^{1/2}.
\]
This proves equality with Gate 694 and independence of \(\xi\) and
\(\mu_B\) on every fixed nonresidual stratum.  It is not zeta
multiplicativity between separately continued factors.

The relation to the ordinary absolute zeta is also explicit.  Define
\[
 \mathcal A_A:=
 \log\Det_{\rm pair}^{W\,\prime}D_{\xi,A}
 -\log\Det_\zeta|D_{\xi,A}|.
\]
Writing \(c=\xi\mu_B/2\), the exact spectral identity is
\[
 \zeta_{|D|}(s)=2\mu_B^{-s}\sum_{\lambda>0}
 \lambda^{-s/2}\cosh\!\left[
 s\,\operatorname{arsinh}{c\over\sqrt\lambda}\right].
\]
Near \(s=0\),
\[
 \operatorname{arsinh}^2{c\over\sqrt\lambda}
 ={c^2\over\lambda}-{c^4\over3\lambda^2}+O(\lambda^{-3}).
\]
Only the poles of \(\zeta_{P_0}\) at \(z=1,2\) can contribute to the first
\(s\)-derivative; all higher terms vanish there.  The Laurent expansion gives
\[
 \mathcal A_A=
 {\xi^2\mu_B^2\over2}
 \operatorname*{Res}_{z=1}\zeta_{P_{0,A}}(z)
 -{\xi^4\mu_B^4\over24}
 \operatorname*{Res}_{z=2}\zeta_{P_{0,A}}(z),
\]
or equivalently
\[
 \log\Det_\zeta|D_{\xi,A}|
 =\log\Det_\zeta'P_{0,A}
  +2\zeta^\perp_{P_{0,A}}(0)\log\mu_B-\mathcal A_A.
\]

For the rank-21 adjoint scalar Laplacian on
\(\operatorname{Vol}M_\beta=\beta\pi^2R^3/12\) with
\(\operatorname{Scal}=6/R^2\),
\[
 \operatorname*{Res}_{z=2}\zeta_{P_0}(z)
 ={7\beta R^3\over64},\qquad
 \operatorname*{Res}_{z=1}\zeta_{P_0}(z)
 ={7\beta R\over64}.
\]
These depend on the common base and rank, not on the connection.  They are
equal at \(A_W\) and \(A_\sharp\), so
\[
 \Delta\mathcal A=0.
\]
The anomaly is not zero absolutely: at
\(\beta=R=\mu_B=1,\xi=2\), it is \(7/48\).  This is why the paired
prescription and the absolute zeta may not be conflated.

No heat trace \(e^{-t\mathbb H^R}\) is introduced: the real mixed operator is
unbounded below.  Its compact resolvent supports the direct spectral
decomposition; all heat coefficients used in the constant term belong to
the Laplace-type Schur blocks.

## 18. Evaluation: residual complex and exact limitation

The charge census and curvature centralizer give
\[
 (h_W,h_\sharp)=(13,10),\qquad
 (\dim\mathcal O_W,\dim\mathcal O_\sharp)=(8,11).
\]
If \(B_0\) is integrated while the ghost zero modes are primed, the ratio
contains \(\xi^{3/2}\).  The evaluated convention instead removes the
*complete* residual sector before the Gaussian pushforward.  It includes
\(c_0,\bar c_0,B_0\), every covariantly constant transverse
\(a_\tau\)/thermal-holonomy zero mode, the corresponding collective
coordinate, residual determinant-line orientation, and stabilizer action.
Equivalently, temporary \(B_0\) integration is compensated by
\(\xi^{h_A/2}\) endpointwise.

This is a consistent stratum-wise declaration and proves
\[
 \partial_\xi\log Z^{\rm ret}_{A,\xi}=0
\]
within each declared residual convention.  It is not a derivation of a
single equivariant BV density across the rank jump.  The programme still has
no canonical numerical value for
\[
 {\operatorname{Vol}H_W\over\operatorname{Vol}H_\sharp},
\]
the orbit/zero-mode Jacobian, or the cross-stratum determinant-line
identification.  Thus:

- with the frozen declared \(\mathfrak N_{\rm res,A}\), Gate 695 earns the
  restricted **EXIT A**;
- without that declaration, its intrinsic content is **EXIT S**, a
  fixed-stratum retained-\(B\) theorem plus a cross-stratum obstruction.

No absolute relative Berezinian or physical transition rate is claimed.

## 19. Evaluation: local coefficient, Morse mode and phase

The independent arithmetic reconstructs
\[
 \Delta a_4(P_0)=-{\beta\over192R},\qquad
 \Delta\zeta^\perp_{P_0}(0)
 =3-{\beta\over192R}.
\]
It derives the vector/ghost coefficient \(-11/12\), then uses
\(\operatorname{tr}_{\rm ad}=4\operatorname{tr}_{\bf2}\),
\(\operatorname{tr}_{16}=4\operatorname{tr}_{\bf2}\), and
\(\int\operatorname{tr}_{\bf2}F^2=-\beta\pi^2/(4R)\) to obtain
\[
 \Delta a_4^{\rm BV}={3\beta\over64R}.
\]
The paired retained-\(B\) pushforward adds no \(F^2\) coefficient.

The certificate also implements the admissibility factor
\(\nu(n,\sigma)\).  It leaves precisely
\((n,\sigma,\lambda R^2)=(1,0,-2)\) with multiplicity one and no
nonresidual vector zero mode.  The invariant coframe is co-closed and
\(\sum_i[A_i,\Theta_i]=0\), proving this mode is transverse.  Its eigenvalue
and outgoing factor
\[
 [4i\sin(\beta/\sqrt2R)]^{-1}
\]
are consequently \(\xi\)-independent.  The outgoing orientation remains the
Gate-694 Picard--Lefschetz declaration, not a derived bath.  The auxiliary
contour phase cancels as in Section 15, while the AP Dai--Freed phase remains
the separately normalized \(+1\).

## 20. Evaluation: source scope and verdict

The direct-sum proof above specializes the mixed-order issue registered by
Douglis--Nirenberg.  Vassilevich supplies the Laplace-type heat/zeta
normalizations.  Schwarz supplies the finite-dimensional BV-pushforward
framework but does **not** derive this programme's residual density.
Nielsen and Baacke--Heitmann support on-shell gauge-parameter independence,
not an absolute cross-stratum measure.  Volkov supplies the cover sphaleron
spectrum, and Dai--Freed supplies the separate fermionic line transport.

The evaluated result is:

\[
\boxed{\text{EXIT A in the declared stratum-wise residual convention}}
\]
\[
\boxed{\text{EXIT S intrinsically if that convention is not supplied}.}
\]

It discharges Gate 600's retained-\(B\) *compact on-shell benchmark*
obstruction.  It does not close S5-BVOPEN and does not construct a general
Lorentzian \(\xi\ne1\) complex-power calculus, an absolute Lorentzian trace,
an interacting QME, a noncompact Fock determinant line, an absolute orbit
measure, a bath or an irreversible rate.

## 21. Evaluation evidence

- computed/static certificate: **58/58 PASS**;
- separately labelled sourced assertions: **17/17 PASS**;
- common semantic ID: `sc695-34d4c2cc5250f2fa24f8`;
- payload SHA-256:
  `34d4c2cc5250f2fa24f800078e17e101c1673ee76d89fb13e7cbce4fcfd8c838`;
- script SHA-256:
  `b28452c0ae45819e3fbfd583238791441e8581328de914badff8ec04f6698f8d`.

The bootstrap run was used only to pin the canonical payload.  The
adversarial audit then replaced assigned/tautological checks by reconstructed
residues, trace-index arithmetic, the exact \(\nu(n,\sigma)\) census and the
Maurer--Cartan transversality calculation before the final recorded run.

**EXIT A -- compact retained-\(B\) paired Berezinian in the declared
stratum-wise residual convention.**  This is the final registered exit.  The intrinsic
cross-stratum obstruction recorded above remains part of this qualified
verdict.
