# Gate 703: active (SU(2)_L) thermal-holonomy BV pushforward and faithful-descent test (v94)

**Date:** 2026-08-22  
**Status:** FROZEN TARGET / EVALUATION PENDING  
**Scope:** the compact Euclidean Wilson endpoint on
\(M_\beta=S^1_\beta\times S^3_R/T^*\), its active
\(SU(2)_L\) residual one-dimensional BV complex, and the exact stable
one-loop determinant as a function of thermal holonomy.  This is not yet a
joint \(H_W\)-holonomy pushforward, a Wilson-to-sphaleron scalar, a
Lorentzian construction, or a transition rate.

## 1. Question left by Gates 700--702

Gate 700 identified the compact endpoint comparison as a residual BV
semidensity rather than a canonical scalar.  Gate 702 then proved the exact
endpointwise quadratic split and showed that a spectral prime does not
integrate the Wilson Polyakov zero mode.

Gate 703 asks the next sharply limited question:

> Does the complete one-dimensional residual BV complex exponentiate the
> Wilson \(a_\tau\) zero mode to compact holonomy with the Haar/Weyl measure,
> and does the resulting one-loop weight descend to the isolated relative
> quotient \(H_W/H_\sharp\simeq SO(3)_L\)?

The two clauses are independent.  A successful compact \(SU(2)_L\) integral
need not define a function of the relative \(SO(3)\) coordinate once chiral
matter and the faithful quotient are retained.

## 2. Frozen stabilizers, active lift, and faithful quotient

Write

\[
 K_\Delta={SU(4)\times SU(2)_L\times SU(2)_R\over
 \Delta},\qquad
 \Delta=\langle(-I_4,-I_L,-I_R)\rangle .
\]

With \(C_4=S(U(3)\times U(1))\) and \(T_R\simeq U(1)\), Gates 700--702 give

\[
 H_W={C_4\times SU(2)_L\times T_R\over\Delta},\qquad
 H_\sharp={C_4\times Z(SU(2)_L)\times T_R\over\Delta},
\]

and the exact sequence

\[
 1\longrightarrow H_\sharp\longrightarrow H_W
 \longrightarrow SO(3)_L\longrightarrow1.
\]

Holding the spectator holonomies fixed at the identity defines an injective
active lift

\[
 SU(2)_L\hookrightarrow H_W,\qquad g\longmapsto[1,g,1].
\]

It is an honest \(SU(2)\), not an \(SO(3)\), subgroup.  The two central
active holonomies are distinct points of this slice.  They become identified
only after multiplying by an element of \(H_\sharp\), which simultaneously
changes the \(SU(4)\) and \(SU(2)_R\) spectator lifts through \(\Delta\).

The active chiral matter is the \((4,2,1)\) part of one left Weyl \(16\).
The four \(SU(2)_L\) doublets have Wilson deck-character counts

\[
 (r_0,r_1,r_2)=(1,3,0).
\]

The \((\bar4,1,2)\) summand is an active \(SU(2)_L\) singlet and cancels from
the normalized active-holonomy ratio.

## 3. Frozen one-dimensional BV pushforward and Haar measure

The residual complex must include every time-dependent gauge mode,

\[
 \Omega^0(S^1_\beta,\mathfrak{su}(2))
 \xrightarrow{d_{a_\tau}}
 \Omega^1(S^1_\beta,\mathfrak{su}(2)),
\]

together with \((\bar c,B)\) and the shifted BV duals.  Keeping only the
constant Lie-algebra coordinate would miss the nonzero-mode Faddeev--Popov
Jacobian.

Choose the conjugacy-alcove representative

\[
 U(\theta)=\operatorname{diag}(e^{i\theta},e^{-i\theta}),
 \qquad0\leq\theta\leq\pi .
\]

The root determinant is

\[
 \det_{\mathfrak{su}(2)/\mathfrak t}(1-\operatorname{Ad}U)
 =4\sin^2\theta .
\]

After division by the Weyl group, the one-dimensional BV/FP pushforward
derives the \(\sin^2\theta\) Haar shape.  Choosing the canonical compact-group
probability normalization gives

\[
 \boxed{d\mu_{SU(2)}^{\rm class}(\theta)
 ={2\over\pi}\sin^2\theta\,d\theta .}
\]

The \(4\sin^2\theta\) factor is already contained in this measure and must
not be multiplied a second time.  For comparison, with \(\varphi\in[0,\pi]\)
the \(SO(3)\) class probability is

\[
 d\mu_{SO(3)}^{\rm class}(\varphi)
 ={2\over\pi}\sin^2(\varphi/2)\,d\varphi .
\]

For any common metric rescaling, the Haar volume in the numerator and the
residual gauge-group volume in the denominator scale identically:

\[
 {1\over\operatorname{Vol}_\ell(SU(2))}
 \int_{SU(2)}d\operatorname{Vol}_\ell\,f
 =\int_{SU(2)}d\mu^{\rm prob}\,f .
\]

Thus this consistently normalized active-group average removes the Gate-700
auxiliary Haar scale on this slice.  Probability normalization and the
\(U=1\) determinant reference are explicit active-slice conventions; they
do not by themselves construct or normalize the missing joint
\(H_W/H_\sharp\) physical pushforward.

## 4. Frozen thermal product identities

For a positive bosonic spatial frequency \(\omega\), the charged adjoint
root pair gives

\[
 \rho_B(\omega,\theta)
 :=\prod_{m\in\mathbb Z}^{\rm sym}
 {[(2\pi m+2\theta)/\beta]^2+\omega^2
  \over(2\pi m/\beta)^2+\omega^2}
 ={\cosh(\beta\omega)-\cos2\theta
  \over\cosh(\beta\omega)-1}.
\]

This is the one-complex-root (equivalently the square-root of the full real
root-plane determinant) building block appropriate to the Gate-695 Gaussian
half-power.  The root-pair exponents below supply the full real result.

For one antiperiodic \(SU(2)\) doublet and one positive spatial magnitude
\(E\), the two fundamental weights combine to

\[
 \rho_F(E,\theta)
 ={\cosh(\beta E)+\cos\theta
  \over\cosh(\beta E)+1}.
\]

The fermion formula already combines both fundamental weights; its
multiplicity must not be doubled.  Both identities use the same symmetric
thermal pairing as Gates 691--695.  Their right-hand sides are positive on
the closed alcove for \(\omega,E>0\).

## 5. Frozen binary-tetrahedral multiplicities

For the one-dimensional deck character \(\chi_q\), define

\[
 m_q(j):=\dim\operatorname{Hom}_{T^*}
       (\chi_q,\operatorname{Sym}^{j}\mathbb C^2)
 ={1\over24}\sum_{g\in T^*}\overline{\chi_q(g)}
       \chi_{\operatorname{Sym}^{j}}(g),
 \qquad j\in\mathbb Z_{\geq0},
\]

and put \(m_q(j)=0\) for \(j<0\).  This is exactly the Gate-694 projector
convention; \(j=2\ell\), so \(m_q(j)\leq j+1\).

## 6. Frozen active gauge--ghost determinant

Before Hodge cancellation, the flat Wilson spectra have

\[
 b_s(n)=n\,m_0(n-1),\qquad n\geq2,\qquad
 \omega_s^2={n^2-1\over R^2},
\]

and

\[
 b_v(n,\sigma)=(n+\sigma)m_0(n-\sigma-1),\qquad
 \omega_v^2={n^2+\sigma^2-1\over R^2},
 \qquad\sigma=0,\pm1,\qquad n\geq2.
\]

The temporal-boson plus complex-ghost exponent is \(+b_s\); the spatial
vector exponent is \(-b_v\).  The \(\sigma=0\) vector term has exactly the
same frequency and multiplicity as the scalar term and cancels termwise.
Consequently the gauge--ghost ratio reduces to the coexact product

\[
 \boxed{
 R_g(\theta)=\prod_{n=2}^{\infty}
 \left[{\cosh(\beta n/R)-\cos2\theta
 \over\cosh(\beta n/R)-1}\right]^{-B_n},
 }
\]

where

\[
 B_n=(n+1)m_0(n-2)+(n-1)m_0(n).
\]

The spatially constant scalar block is excluded here because the
one-dimensional BV pushforward in Section 3 supplies its compact Haar
completion.

## 7. Frozen active Weyl determinant

Put

\[
 E_k={k+\tfrac32\over R},\qquad
 M_{kq}=r_q\big[(k+2)m_q(k)+(k+1)m_q(k+1)\big].
\]

The normalized one-\(16\) active fermion factor is

\[
 \boxed{
 R_F(\theta)=\prod_{q=0}^2\prod_{k=0}^{\infty}
 \left[{\cosh(\beta E_k)+\cos\theta
 \over\cosh(\beta E_k)+1}\right]^{M_{kq}} .
 }
\]

The exact lowest witness is \(M_{0,0}=2>0\).  No additional factor of two is
allowed: \(\rho_F\) already contains the two active weights.

## 8. Frozen convergence, positivity, and active probability

The character bound gives \(B_n=O(n^2)\) and \(M_{kq}=O(k^2)\).  Uniformly
on the alcove,

\[
 |\log\rho_B(n/R,\theta)|\leq C_\beta e^{-\beta n/R},
 \qquad
 |\log\rho_F(E_k,\theta)|\leq C'_\beta e^{-\beta k/R}.
\]

Thus both products converge absolutely and uniformly for every \(\beta>0\).
They are continuous and strictly positive.  Moreover

\[
 0<R_g(\theta)R_F(\theta)\leq1 .
\]

With the declared probability-Haar and \(U=1\) reference conventions, define
the exact active-slice scalar and normalized equilibrium measure

\[
 I_W(\beta/R)={2\over\pi}\int_0^\pi
 \sin^2\theta\,R_g(\theta)R_F(\theta)\,d\theta,
\]

\[
 d\mathbb P_W(\theta)
 ={(2/\pi)\sin^2\theta R_g(\theta)R_F(\theta)\over I_W}\,d\theta .
\]

For finite \(\beta\), \(0<I_W<1\); as \(\beta\to\infty\), the products
approach one uniformly and \(d\mathbb P_W\) approaches class Haar.  This is a
finite-temperature active-holonomy weight, not a vacuum-selection theorem.
Although the determinant factor is largest at \(\theta=0\), the Haar density
vanishes at both alcove endpoints, so no endpoint is declared dynamically
selected.

## 9. Frozen center and faithful-descent discriminator

Multiplication by the active center induces the alcove involution

\[
 \theta\longmapsto\pi-\theta .
\]

The adjoint factor descends:

\[
 R_g(\pi-\theta)=R_g(\theta).
\]

The chiral matter factor does not:

\[
 R_F(\pi-\theta)\neq R_F(\theta)
\]

for generic \(\theta\), since \(\cos\theta\mapsto-\cos\theta\) and
\(M_{0,0}>0\).  Equivalently \(U\mapsto-U\) exchanges antiperiodic and
periodic temporal twists for an active doublet.

This is **not** a failure of the faithful \(K_\Delta\) representation or a
new anomaly.  The one \(16\) descends jointly under
\((-I_4,-I_L,-I_R)\).  It is a failure only of descent to the isolated
relative coordinate \(H_W/H_\sharp\simeq SO(3)_L\) while the common
\(H_\sharp\) holonomies are frozen.  The full determinant is a function on
the joint faithful stabilizer stack, not on this isolated \(SO(3)\) factor.

## 10. Frozen sharp-endpoint and phase firewalls

The formulas above are Wilson-endpoint formulas.  For a static
\(X=a_\tau\), the compact Gauss equation gives
\(D_{A_\sharp}^*D_{A_\sharp}X=0\), hence
\(\|D_{A_\sharp}X\|^2=0\).  The spatial curvature spans
\(\mathfrak{su}(2)_L\), so the active Lie-algebra component of \(X\) is zero.
A generic noncentral active holonomy would instead produce
\(F_{\tau i}=[X,A_{\sharp i}]\neq0\) and leave the static on-shell endpoint.
Only the central active group holonomies commute with the sphaleron; they lie
inside the connected group \(H_\sharp\simeq C_4\times T_R\), so there is no
canonical separate active \(\mathbb Z_2\) sum.  At \(U=-I\), the active doublets
become periodic and the Gate-694 midpoint spatial zero mode makes the
four-dimensional Weyl determinant vanish.  No function
\(R_\sharp(\theta)\), Wilson-to-sphaleron scalar, or discrete sharp sum is
claimed here.

Every Wilson active doublet-weight pair contributes a positive thermal
factor, with \(E_k\geq3/(2R)\).  Hence the declared iterated thermal phase is
\(+1\) throughout this active slice.  The four doublets also pass the
mod-two global anomaly test.  This does not replace the joint faithful
Dai--Freed determinant-line analysis of Gates 593 and 692.

Flat temporal holonomy has zero local curvature.  It changes winding terms,
not local heat coefficients; no new \(a_4\) counterterm or Gate-695
correction is generated.

## 11. Frozen exits

- **EXIT A -- FULL FAITHFUL HOLONOMY SCALAR:** joint faithful \(H_W\)- and
  \(H_\sharp\)-holonomy residual BV pushforwards, including the common
  \(C_4\times T_R\) variables and the \(\Delta\) identification, are
  constructed and yield the complete physical endpoint scalar.
- **EXIT H -- ACTIVE HOLONOMY / FAITHFUL-DESCENT OBSTRUCTION:** the exact
  \(SU(2)_L\) Haar pushforward and convergent Wilson determinant pass, but
  chiral matter prevents descent to the isolated relative \(SO(3)\) factor.
- **EXIT R -- HAAR SHAPE ONLY:** the residual BV complex gives Haar, but no
  controlled holonomy-dependent determinant exists.
- **EXIT O -- COMPACT PUSHFORWARD OBSTRUCTION:** even the one-dimensional
  residual BV/Haar construction fails.
- **EXIT X -- INTEGRITY, GROUP, OR SPECTRAL ARITHMETIC FAILURE.**

The expected honest exit is H.

## 12. Acceptance obligations

1. Reconstruct the binary-tetrahedral character multiplicities exactly.
2. Derive normalized \(SU(2)\) and \(SO(3)\) class Haar and the FP root
   determinant without double counting.
3. Derive both symmetric thermal-product identities.
4. Reproduce the gauge/ghost degeneracies and exact \(\sigma=0\) Hodge
   cancellation.
5. Reproduce \((r_0,r_1,r_2)=(1,3,0)\), \(M_{kq}\), and \(M_{0,0}=2\).
6. Prove absolute uniform convergence and positivity for every \(\beta>0\).
7. Derive the active probability normalization and Haar-scale cancellation.
8. Test the center involution with both an adjoint-even and a fermion-odd
   witness.
9. Prove the distinction between isolated \(SO(3)\) failure and joint
   \(K_\Delta\) descent.
10. Preserve the sharp-endpoint, local-counterterm, phase, Lorentzian, bath,
    and rate firewalls.

## 13. Hard kills

- Integrating only the constant Lie-algebra mode and omitting the nonzero
  one-dimensional ghost determinant.
- Multiplying \(4\sin^2\theta\) on top of class Haar a second time.
- Treating the active lift as \(SO(3)\) in the presence of doublets.
- Doubling \(M_{kq}\) after using the paired-weight \(\rho_F\).
- Omitting the exact scalar/\(\sigma=0\) vector cancellation.
- Calling a generic sharp active holonomy on shell.
- Calling isolated \(SO(3)\) non-descent a global gauge anomaly.
- Calling the active-slice integral the full \(S18\)-residual scalar, a
  Gate-695 correction, vacuum selection, bath, or irreversible rate.

## 14. Dependencies and source boundary

The frozen repository dependencies are Gates 593, 604, 691--694, and
700--702.  Gate 604 fixes \(K_\Delta\), \(W\), and the faithful one-\(16\)
representation.  Gates 593 and 692 supply the separate global/Dai--Freed
phase firewall; Gate 691 fixes the paired antiperiodic thermal convention.
Gate 693 supplies the sharp curvature/centralizer input, and Gate 694
supplies the exact \(T^*\) projectors and spatial spectra.  Gates 700--702
supply the stabilizer extension, residual-line interpretation, homogeneous
modes, and exact endpoint quadratic split.

The Weyl integration formula and the two thermal products are derived in
the evaluation from finite-dimensional root data and convergent symmetric
products.  No absolute four-dimensional determinant, noncompact Fock line,
or global constant-coupling path integral is imported.

## 15. Canon propagation contract

On EXIT H, add one restricted row
\(\texttt{S21-HOLACT}\,[\mathrm{COND}]\).  Keep
\(\texttt{S18-RESLINE}\) open at the full physical-scalar level and leave
\(\texttt{S3-LOR}\) and the full \(\texttt{S5-BVOPEN}\) unchanged.

The next positive target is the joint faithful compact holonomy stack,
including the common \(C_4\times T_R\) variables and the diagonal-center
identification.  A rate remains premature until a physical scalar and an
actual real-time bath/damping model both exist.

## 16. Registration lock

This target, exit ladder, dependency set and hard-kill list are frozen before
the final certificate evaluation.  Computed/static checks and sourced/written
assertions are counted separately.  No assigned-zero, phrase-only theorem,
or hard-coded expected exit counts as computed evidence.

## 17. Evaluation record

### 17.1 One-dimensional BV/FP pushforward

**[ACTIVE GROUP]** The exact root eigenvalues of
\(\operatorname{Ad}U(\theta)\) are \(1,e^{2i\theta},e^{-2i\theta}\).
The non-Cartan determinant is therefore

\[
 (1-e^{2i\theta})(1-e^{-2i\theta})=4\sin^2\theta .
\]

Fourier gauge fixing on \(S^1_\beta\), including the complete
\((c,\bar c,B,a_\tau)\) complex and division by the Weyl group, gives the
class-Haar shape.  The declared compact probability normalization gives

\[
 \int_0^\pi{2\over\pi}\sin^2\theta\,d\theta=1.
\]

The Faddeev--Popov factor occurs exactly once.  Multiplying the normalized
measure by another \(4\sin^2\theta\) changes its integral to \(3\), providing
the no-double-count certificate control.

For a center-even class function, the map

\[
 \varphi=2\min(\theta,\pi-\theta)
\]

pushes this measure exactly to
\((2/\pi)\sin^2(\varphi/2)d\varphi\) on \(SO(3)\).  The centralizer census is
\(SU(2),T,SU(2)\) at \(\theta=0\), generic \(\theta\), and \(\theta=\pi\),
respectively.  On \(SO(3)\) it is \(SO(3)\), \(SO(2)\), and \(O(2)\) at
\(\varphi=0\), generic \(\varphi\), and \(\varphi=\pi\).  In particular the
last orbit is an orbifold stratum, not another zero of the root determinant.

The source-level Weyl/torsion interpretation agrees with Blau--Thompson,
arXiv:hep-th/9305010, equations (3.24)--(3.27), (3.39)--(3.41), and
arXiv:hep-th/9501075, equations (4.5)--(4.8), (4.25).  These sources fix the
torsion/Haar shape; the probability normalization remains the declared
compact-group convention used in this active slice.

### 17.2 Exact quotient spectra and thermal products

**[BINARY TETRAHEDRAL PROJECTOR]** Exact quaternion multiplication
reconstructs all 24 elements of \(T^*\), its three \(Q_8\) cosets, and the
character projector \(m_q(j)\).  The low table is

\[
 (m_0,m_1,m_2)_{j=0,\ldots,6}
 =((1,0,0),(0,0,0),(0,0,0),(0,0,0),
   (0,1,1),(0,0,0),(1,0,0)).
\]

The symmetric periodic product and the paired antiperiodic product reproduce
\(\rho_B\) and \(\rho_F\) independently from finite Matsubara cutoffs.  The
root-plane BV weights are

\[
 \hbox{temporal boson }(-1)+\hbox{complex ghost }(+2)=+1,
 \qquad \hbox{spatial vector }=-1.
\]

At every \(n\geq2\), the temporal/ghost scalar and the \(\sigma=0\) vector
have the same frequency and multiplicity and cancel.  The surviving exact
coexact exponent is

\[
 B_n=(n+1)m_0(n-2)+(n-1)m_0(n),\qquad B_2=3.
\]

For one \(16\), the active doublet counts are \((1,3,0)\).  The paired
fundamental-weight product has exponent

\[
 M_{kq}=r_q[(k+2)m_q(k)+(k+1)m_q(k+1)],
 \qquad M_{0,0}=2.
\]

The pair of active weights is already inside \(\rho_F\); an additional
factor of two is excluded by the exact finite-dimensional count.

### 17.3 Convergence and active-slice scalar

**[UNIFORM MAJORANTS]** Exact coefficient recurrences prove

\[
 \sum_{n\geq2}(n^2-1)q^n
 ={q^2(3-q)\over(1-q)^3},\qquad
 \sum_{k\geq0}(k+1)(k+2)q^k={2\over(1-q)^3}.
\]

Together with the logarithmic bounds in Section 8, these identities prove
absolute uniform convergence on the full alcove for every \(\beta/R>0\).
Independent finite-product tails satisfy the analytic majorants at
\(\beta/R=0.35,0.8,2\).

The normalized active integral has the numerical checkpoints

\[
 \begin{array}{c|cccc}
 \beta/R&0.5&1&3&8\\ \hline
 I_W&0.0045023237&0.1131255111&0.9359860514&0.9999744109
 \end{array}
\]

under the probability-Haar and \(U=1\) reference conventions.  Coarse and
fine quadratures agree within \(3\times10^{-7}\).  The integral is positive,
strictly below one at finite temperature, and approaches one as
\(\beta/R\to\infty\).  It is an active-subgroup equilibrium factor, not the
full physical endpoint scalar.

### 17.4 Faithful-descent discriminator

**[CENTER TEST]** At the interior pair
\(\theta=\pi/3\) and \(2\pi/3\), Haar and \(R_g\) agree exactly, while every
occupied fermion factor is larger at \(\pi/3\).  Hence

\[
 R_g(\pi-\theta)=R_g(\theta),\qquad
 R_F(\pi-\theta)\ne R_F(\theta).
\]

The result is not a gauge anomaly.  The diagonal generator
\((-I_4,-I_L,-I_R)\) acts by \(({-1})({-1})(1)=+1\) on \((4,2,1)\) and by
\(({-1})(1)({-1})=+1\) on \((\bar4,1,2)\).  Thus one \(16\) is a genuine
\(K_\Delta\) representation.  What fails is basicness with respect to the
isolated projection \(H_W\to H_W/H_\sharp\) when the common spectator
holonomies are held fixed.  Symmetrizing \(R_F\) by hand would discard the
faithful center correlation and is forbidden.

### 17.5 Sharp endpoint, phase, and local terms

**[SHARP FIREWALL]** The compact Gauss identity gives

\[
 D_{A_\sharp}^*D_{A_\sharp}X=0
 \quad\Longrightarrow\quad
 \|D_{A_\sharp}X\|^2=0.
\]

Since the sphaleron curvature spans \(\mathfrak{su}(2)_L\), there is no
continuous active Lie-algebra holonomy at \(A_\sharp\).  The central active
group points lie in connected \(H_\sharp\); there is no separately derived
active \(\mathbb Z_2\) sum.  If the \(U=-I\) twist is inspected in the active
lift, antiperiodic doublets become periodic and the known midpoint spatial
zero makes the Weyl determinant vanish.

At \(A_W\), every paired fermion factor is positive because
\(E_k\geq3/(2R)\), so the iterated thermal phase remains \(+1\).  Flat
temporal holonomy changes only winding terms.  It introduces no local
\(a_4\) coefficient, no new renormalization scale, and no Gate-695
correction.

### 17.6 Firewalls and verdict

The gate constructs no joint \(H_W\)/\(H_\sharp\) holonomy integral, no full
\(S18\)-residual scalar, no Wilson-to-sphaleron endpoint ratio, no vacuum
selection, no absolute or infinite-time Lorentzian trace, no noncompact Fock
line, no bath, and no irreversible rate.  \(S3\)-LOR and the full
\(S5\)-BVOPEN remain open.

\[
 \boxed{\text{EXIT H -- ACTIVE HOLONOMY / FAITHFUL-DESCENT OBSTRUCTION}}
\]

### 17.7 Canonical payload

```json
{"S18_RESLINE_scalar_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"active_lift_scalar":true,"active_measure":"(2/pi)*sin(theta)^2*R_g*R_F*dtheta","active_phase":"+1 on the Wilson active slice","bath_or_rate":false,"counterterm":"no new local a4 term; flat temporal holonomy","exit":"H","fermion_isolated_SO3_descent":false,"fp_determinant":"4*sin(theta)^2; included exactly once in Haar","full_endpoint_scalar":false,"gate":703,"gate695_correction":false,"gauge_center_even":true,"haar_probability_normalization":"declared compact-group convention","haar_shape":"derived from one-dimensional BV/FP pushforward","joint_holonomy_pushforward_constructed":false,"new_row":"S21-HOLACT","next_target":"joint C4 x SU(2)_L x T_R holonomy pushforward modulo Delta","one16_joint_K_Delta_representation_descent":true,"reference_normalization":"U=1 declared active-slice convention","scope":"compact Euclidean Wilson active-SU(2)_L holonomy lift","sharp_continuous_active_holonomy":false,"stable_products":"uniformly absolutely convergent for beta/R>0","vacuum_selected":false}
```

### 17.8 Interpretation and next target

Gate 703 closes the nonlinear compact completion of the *active Wilson
subgroup* that Gate 702 left as a Polyakov semidensity.  It derives the Haar
shape, computes the stable determinant over that compact variable, and makes
the auxiliary active Haar scale disappear when group volume and integration
measure are normalized together.

It also proves why this is not yet the desired physical scalar.  The adjoint
sector sees only \(SO(3)\), but the chiral \(16\) sees the two \(SU(2)\)
lifts.  The missing object is therefore the joint faithful compact
pushforward over \(H_W\) and \(H_\sharp\), including the common
\(C_4\times T_R\) holonomies and the diagonal \(\Delta\) identification.
This is a finite-dimensional global problem, not another ultraviolet
counterterm or Lorentzian trace problem.

### 17.9 Certificate record

- registration-prefix SHA-256:
  `9c40443e2a45e6cb4039098d1fe9388624d99774941f42bdce78ccbc8e4e9ac6`;
- evaluation-proof SHA-256: `2c995139b7b75a0accd71cb4ecd93b4dcdb97d7b4e26da891df87cdd256036b2`;
- script SHA-256: `c4a7dff94802c97755369c24d48fd005a375a2885f5776ab2f8c811b0bcbda82`;
- payload SHA-256:
  `fcc5601d02e007b1de697c3a3b970a5ec842a5adf1fe05f2f7ec3b38e2dc621e`;
- common semantic ID: `sc703-fcc5601d02e007b1de69`;
- certificate totals: **32/32 computed/static + 12/12 sourced/written assertions**;
- final registered verdict:
  **EXIT H -- ACTIVE HOLONOMY / FAITHFUL-DESCENT OBSTRUCTION**.
