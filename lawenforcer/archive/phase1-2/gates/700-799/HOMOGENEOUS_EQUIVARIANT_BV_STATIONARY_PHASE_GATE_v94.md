# Gate 701: homogeneous equivariant BV stationary phase and residual scalar (v94)

**Date:** 2026-08-22  
**Status:** FROZEN TARGET / EVALUATED BELOW  
**Scope:** the finite-dimensional time-independent homogeneous \(SU(2)_L\)
sector of the Gate-693--700 compact benchmark; not the continuum field theory.

## 1. Question and expected boundary

Gate 700 proves that the continuum one-loop comparison is intrinsically a
graded residual Berezinian semidensity until a compatible residual/orbit
pushforward is supplied. Gate 701 asks the strongest tractable successor:

> On one exact finite-dimensional homogeneous quotient containing both
> \(A_W\) and \(A_\sharp\), can one use a single action-weighted \(L^2\)
> measure to derive the stabilizer volume, orbit Jacobian and local
> stationary-phase coefficient, prove slice and gauge-parameter independence,
> and state exactly what this does **not** establish in the continuum theory?

The expected positive result is a scalar **homogeneous local coefficient**.
It diagnoses the finite factor which a continuum factorization would have to
reproduce, but it may not correct Gate 695's continuum residual convention
unless a new equivariant factorization theorem separates the full BV complex
into this homogeneous quotient and one common acyclic complement. It must not
be called a full field-theory BV pushforward, full Matsubara determinant,
state, bath or irreversible rate.

## 2. Exact covariant homogeneous configuration space

Write

\[
 C_4=S(U(3)\times U(1)),\qquad T_R\simeq U(1),
\]

and retain Gate 700's exact stabilizers

\[
 H_W={C_4\times SU(2)_L\times T_R\over\Delta},\qquad
 H_\sharp={C_4\times Z(SU(2)_L)\times T_R\over\Delta},
\]

with

\[
 1\longrightarrow H_\sharp\longrightarrow H_W
 \longrightarrow SO(3)_L\longrightarrow1.
\]

Let

\[
 V=\operatorname{Mat}_3(\mathbb R),\qquad
 A_X=A_W+T_aX_{ai}\omega^i,
 \quad T_a=-{i\over2}\sigma_a,\quad\omega^i={2\over R}e^i.
\]

The effective action on the fixed-Wilson slice is

\[
 R\cdot X=RX,\qquad R\in SO(3)_L.
\]

A direct \(K_\Delta\)-action on this fixed-Wilson slice is not defined.
The covariant object is instead the associated bundle

\[
 \mathcal X_{\rm hom}=K_\Delta\times_{H_W}V,
 \qquad (k,X)\sim(kh^{-1},\operatorname{Ad}(h_L)X),
\]

with \(K_\Delta\) acting by left multiplication. There is an equivalence of
quotient groupoids

\[
 [\mathcal X_{\rm hom}/K_\Delta]\simeq[V/H_W].
\]

Its dimension is \((21-13)+9=17\). The gauge saturation of the scalar
\(cI\) curve is a cone singular at \(C=0\); its smooth linear span is all of
\(M_3(\mathbb R)\). Thus this is the minimum smooth associated-vector-bundle
ansatz in the registered homogeneous linear class, not a categorical
minimality claim among arbitrary nonlinear subsets.

The common spectator kernel \(H_\sharp\) cancels in the **relative** result,
leaving the effective compact group

\[
 G_{\rm eff}=H_W/H_\sharp\simeq SO(3)_L.
\]

The endpoints are

\[
 x_W=[1,0],\qquad x_\sharp=[1,{1\over2}I_3].
\]

Their full \(K_\Delta\) stabilizers are exactly \(H_W,H_\sharp\), with
dimensions \(13,10\) and full orbit dimensions \(8,11\). In the effective
model, \(X=0\) is fixed by \(SO(3)\), whereas \(X=I/2\) has trivial effective
stabilizer and a three-dimensional orbit.

## 3. Curvature, action and critical census

Define

\[
 (\operatorname{cof}X)_{ai}
 ={1\over2}\epsilon_{abc}\epsilon_{ijk}X_{bj}X_{ck}.
\]

The descended curvature and static Euclidean action are

\[
 F_X={1\over2}T_a(\operatorname{cof}X-X)_{ai}
 \epsilon_{ijk}\omega^j\wedge\omega^k,
\]

\[
 \boxed{S_\beta(X)={2\pi^2\beta\over3g_L^2R}
 \|\operatorname{cof}X-X\|_F^2.}
\]

Thus

\[
 S_\beta(0)=S_\beta(I)=0,
 \qquad S_\beta(I/2)={\beta\pi^2\over8g_L^2R}.
\]

After signed singular-value reduction, \(X=\operatorname{diag}(x,y,z)\)
obeys

\[
 x(1+y^2+z^2)=3yz
\]

and its cyclic companions. Subtraction yields

\[
 (x^2-y^2)(1+z^2)=0
\]

and cyclic permutations. The complete critical-orbit census is therefore

\[
 X=0,\qquad X={1\over2}R,\qquad X=R,\qquad R\in SO(3).
\]

The \(X=R\) flat orbit belongs to the second flat homogeneous sector. This
gate uses disjoint invariant tubular cutoffs around \(X=0\) and \(X=I/2\);
it does not silently omit \(X=R\) from a claimed global integral.

## 4. One common action-weighted measure

For time-independent active modes and constant effective gauge parameters,
freeze the same action-weighted \(L^2\) convention

\[
 g_1(\delta X,\delta Y)=\alpha\operatorname{tr}(\delta X^T\delta Y),
 \qquad \alpha={\beta\pi^2R\over3g_L^2},
\]

\[
 g_0(\epsilon,\eta)=\kappa\,\epsilon\cdot\eta,
 \qquad \kappa={\beta\pi^2R^3\over12g_L^2}.
\]

The normalized field density is

\[
 d\mu_V=(2\pi\hbar)^{-9/2}\alpha^{9/2}d^9X.
\]

For \(T_a=-i\sigma_a/2\), the induced effective-group volume is

\[
 \boxed{\operatorname{Vol}_{g_0}(SO(3))=8\pi^2\kappa^{3/2}.}
\]

This is not endpointwise probability Haar. It is one common registered
\(L^2\)-Haar convention. The theorem must show how changes of the common
field and group metric conventions cancel in the **complete homogeneous
ratio**, rather than hiding them in separately normalized endpoint volumes.

## 5. Exact Hessians and orbit map

Relative to \(g_1\), the static Hessian endomorphism at the vacuum is

\[
 Q_W={4\over R^2}I_9.
\]

At \(X=I/2\), use the orthogonal decomposition

\[
 V=\mathbb RI\oplus\mathfrak{so}(3)\oplus\operatorname{Sym}_0(3),
 \qquad 1+3+5=9.
\]

The exact Hessian is

\[
 \boxed{Q_\sharp=-{2\over R^2}\oplus0_3
 \oplus{10\over R^2}I_5.}
\]

The scalar direction is the unique homogeneous negative mode. The three
antisymmetric zero modes are exactly the effective gauge orbit, and the five
traceless-symmetric directions are positive.

For

\[
 \rho_X(\epsilon)=\Omega(\epsilon)X,
\]

one has \(\rho_W=0\), whereas

\[
 \boxed{\rho_\sharp^*\rho_\sharp={2\over R^2}I_3,
 \qquad J_\sharp=\sqrt{\det(\rho_\sharp^*\rho_\sharp)}
 =\left({2\over R^2}\right)^{3/2}.}
\]

The same \(J_\sharp\) is supplied by the three formerly residual ghost/FP
modes in Gate 695. It must appear once in a self-contained quotient
calculation and must **not** be multiplied into Gate 695 a second time.

## 6. Finite BV complex and common pushforward

At a critical \(X\), use the effective finite gauge-fixing/BV complex

\[
 \mathfrak{so}(3)\xrightarrow{\rho_X}V
 \xrightarrow{Q_X}V^*\xrightarrow{\rho_X^*}\mathfrak{so}(3)^*,
\]

together with its finite ghost and nonminimal \((\bar c,B)\) doublet. At
\(W\) the complex retains effective stabilizer cohomology; at \(\sharp\) it
is acyclic after the orbit directions are quotiented. This is not Gate 700's
full thermal residual complex: it omits the continuum \(a_\tau\)/Polyakov
holonomy, nonhomogeneous modes and their shifted antifields. Local
orthogonal-slice Gaussian integration must reproduce the unreduced compact
action-groupoid stationary phase; no single smooth slice is asserted across
the rank jump.

For every finite \(\xi>0\), the longitudinal, ghost and retained-\(B\)
factors must cancel mode by mode in the same convention, including the
three-dimensional stabilizer jump. The result must be independent of the
auxiliary \(B\)-scale \(\mu_B\) and of the orthogonal slice.

## 7. Frozen stationary-phase formulas

Choose invariant tubular cutoffs \(\chi_j\), equal to one near their critical
orbits and supported in disjoint tubes.  Let \(\Gamma_W\) be the real vacuum
cycle and let \(\widetilde\Gamma_\sharp^{\rm out}\) be the full oriented local
steepest-descent cycle obtained by Gate 694's outgoing rotation of the unique
negative normal direction.  Define

\[
 Z_W^{\rm hom}={1\over\operatorname{Vol}_{g_0}(G_{\rm eff})}
 \int_{\Gamma_W}\chi_W e^{-S_\beta/\hbar}\,d\mu_V,
 \qquad
 Z_\sharp^{\rm hom}={1\over2\operatorname{Vol}_{g_0}(G_{\rm eff})}
 \int_{\widetilde\Gamma_\sharp^{\rm out}}\chi_\sharp
 e^{-S_\beta/\hbar}\,d\mu_V^{\mathbb C}.
\]

For their leading clean-orbit stationary-phase coefficients, and with the
outgoing half-thimble already declared in Gate 694, the finite homogeneous
stabilizer normalization is

\[
 \boxed{{\mathfrak N_{{\rm res},\sharp}\over
 \mathfrak N_{{\rm res},W}}=
 {\operatorname{Vol}_{g_0}(SO(3))\over(2\pi\hbar)^{3/2}}.}
\]

The complete orbit factor in a self-contained homogeneous quotient is

\[
 \mathcal J_{\rm res,total}=
 {\operatorname{Vol}_{g_0}(SO(3))\over(2\pi\hbar)^{3/2}}
 \left({2\over R^2}\right)^{3/2}.
\]

The second factor is \(J_\sharp\). Gate 695 already contains the corresponding
three-mode FP factor through its primed ghost/longitudinal determinant, so it
must not be multiplied twice. The first boxed normalization is **not** a
continuum correction to Gate 695 without the missing equivariant
homogeneous/nonhomogeneous factorization lemma.

As a self-contained nine-dimensional check, the local saddle ratio is the
asymptotic expansion

\[
 \boxed{
 {Z_\sharp^{\rm hom}(\hbar)\over Z_W^{\rm hom}(\hbar)}\sim
 -{i\over2\sqrt{2/R^2}}
 {\operatorname{Vol}_{g_0}(SO(3))J_\sharp
  \over(2\pi\hbar)^{3/2}}
 \sqrt{{(4/R^2)^9\over(10/R^2)^5}}
  \exp\!\left[-{\beta\pi^2\over8g_L^2R\hbar}\right]
  [1+O(\hbar)].}
\]

The factor \(-i/2\) is inherited contour data, not selected by the Hessian.
The displayed leading term is a static homogeneous local coefficient, not Gate 694's full
Matsubara determinant and not a rate.

Equivalently, before the outgoing phase its positive real coefficient is

\[
 \mathcal R_{\rm hom}^{+}=
 {8\pi^2\over(2\pi\hbar)^{3/2}}
 \left({\beta\pi^2R\over6g_L^2}\right)^{3/2}
 {64\over25\sqrt5\,R^3}
 \exp\!\left[-{\beta\pi^2\over8g_L^2R\hbar}\right],
\]

and the declared half-thimble multiplies it by \(-i/2\).

## 8. Measure and slice invariance

Let \(g_1\mapsto s_1g_1\) and \(g_0\mapsto s_0g_0\). Then

\[
 \operatorname{Vol}(SO(3))\mapsto s_0^{3/2}\operatorname{Vol}(SO(3)),
 \quad J_\sharp\mapsto(s_1/s_0)^{3/2}J_\sharp,
\]

while the ratio of vacuum to normal sphaleron Hessian determinants scales as

\[
 {\sqrt{\det Q_W}\over\sqrt{|\det Q_\sharp^{\rm normal}|}}
 \mapsto s_1^{-3/2}
 {\sqrt{\det Q_W}\over\sqrt{|\det Q_\sharp^{\rm normal}|}}.
\]

The powers cancel exactly. The homogeneous scalar is therefore independent
of common Riemannian density normalization and of whether Haar is expressed
in probability or \(L^2\) coordinates, provided the orbit Jacobian and
Hessian determinants are transformed consistently. Mixing probability Haar
with the unchanged \(L^2\) Jacobian is not a measure change; it is an
inconsistent hybrid and is a hard failure.

## 9. Exact scope and reuse

This gate may report:

1. the exact finite homogeneous quotient and its scalar local coefficient;
2. the \(L^2\)-to-Haar/orbit Jacobian and slice independence;
3. the finite residual normalization which a future continuum factorization
   would have to reproduce;
4. the inherited one-negative-mode contour in the window
   \(\beta<\sqrt2\pi R\).

It may not report:

1. a continuum stratified BV pushforward or continuum orbit measure;
2. a correction or scalar evaluation of Gate 700's full residual line;
3. a full thermal/Matsubara determinant beyond Gate 694;
4. a derived outgoing thimble, state, bath, damping or recrossing factor;
5. an irreversible thermal or tunnelling rate;
6. a noncompact Fock determinant line, absolute Lorentzian trace, all-\(\xi\)
   Lorentzian complex powers, dynamical-gravity QME or selected vacuum.

## 10. Exit ladder

- **EXIT H -- HOMOGENEOUS SCALAR / CONTINUUM FIREWALL.** The common finite
  quotient, action, measure, Hessians and FP map give the boxed scalar local
  coefficient; slice, \(\xi\), \(\mu_B\) and common-density normalizations
  cancel. No continuum/rate claim.
- **EXIT C -- DECLARED HOMOGENEOUS MEASURE ONLY.** A scalar exists only after
  a separate endpoint Haar/measure declaration or the FP matching is not
  derived.
- **EXIT L -- LINE ONLY.** The finite BV output remains line-valued.
- **EXIT X -- ARITHMETIC/INTEGRITY FAILURE.** The covariant space, action,
  critical census, Hessian, stabilizer or Jacobian test fails.

## 11. Hard kills

The certificate must fail any branch that:

1. lets \(K_\Delta\) act directly on the fixed-Wilson \(V\);
2. drops the faithful quotient \(\Delta\) or replaces \(SO(3)\) by \(SU(2)\);
3. uses separately normalized endpoint measures;
4. calls probability Haar the derived continuum BV measure;
5. omits or double counts \(J_\sharp\);
6. grafts the finite residual normalization onto Gate 695 without a full
   equivariant homogeneous/nonhomogeneous factorization;
7. counts the gauge zero modes as physical or hides the negative mode;
8. claims a global integral while omitting the \(X=I\) flat orbit;
9. calls the inherited outgoing half-thimble dynamically derived;
10. calls the static ratio a full thermal determinant or rate;
11. promotes the result to the continuum BV theory, gravity or noncompact
    Lorentzian spectral calculus.

## 12. Source and dependency map

1. **Gate 694** supplies the homogeneous action, unique physical negative
   mode, outgoing half-thimble declaration, thermal Morse window and full
   quotient-projected determinant which remains separate.
2. **Gate 695** supplies the paired retained-\(B\) Berezinian and exact
   \(\xi,\mu_B\) cancellation on each stratum; its primed determinant already
   contains the nonzero \(J_\sharp\) FP factor.
3. **Gate 700** supplies the exact full stabilizers, \(SO(3)\) quotient and
   graded residual-line firewall.
4. **Cattaneo--Mnev--Reshetikhin, arXiv:1507.01221**, Theorem 2.9 and
   Appendix F, supplies finite BV pushforward on semidensities and the
   residual-field interpretation.
5. **Adams, arXiv:hep-th/9704159**, equations (2), (13), (15), supplies the
   separate inverse-stabilizer and primed FP factors. Its isolated-orbit
   assumptions are used here only after the finite invariant tubular cutoff
   has isolated each critical orbit.

The finite-dimensional quotient calculation in Sections 2--8 is proved
directly. No cited theorem is inflated into a continuum singular-stratum
pushforward.

## 13. Frozen certificate obligations

The executable certificate must:

1. pin Gates 694, 695, 700 and their scripts and semantic payloads;
2. require exactly one Gate 701 heading and one 701_*.py certificate;
3. reconstruct the stabilizer/orbit dimensions and exact \(SO(3)\) quotient;
4. build the cofactor action as an exact polynomial and verify invariance;
5. derive the three critical classes and all three action values;
6. differentiate the polynomial exactly and verify the Hessian spectra
   \(2^9\) at \(0\) and \((-1)^1,0^3,5^5\) at \(I/2\);
7. derive \(Q_W=4R^{-2}I_9\) and
   \(Q_\sharp=(-2,0^3,10^5)R^{-2}\);
8. derive \(\rho_\sharp^*\rho_\sharp=2R^{-2}I_3\) and \(J_\sharp^2=8R^{-6}\);
9. verify that \(J_\sharp\) equals the three-mode FP square root and reject a
   deliberate double-\(J\) control;
10. reconstruct \(8\pi^2\kappa^{3/2}\), the residual normalization and the
    static coefficient powers;
11. prove cancellation of independent \(s_0,s_1\) density rescalings;
12. reconstruct complete retained-\(B\) \(\xi\)-cancellation and fail the
    omitted-compensator control;
13. preserve the single-negative-mode window and inherited-thimble status;
14. derive every exit from primitive evidence and exercise all exits;
15. separate exact computations from sourced/written assertions;
16. pin the registration, evaluation, script, canonical JSON payload and
    dependency hashes with mutation controls.

Assigned zeros, hard-coded theorem booleans and a hard-coded expected exit do
not count as computed evidence.

## 14. Frozen payload and propagation

The canonical payload must record at least:

    gate, exit, scope, covariant_space, effective_group, exact_sequence,
    stabilizers, orbit_dimensions, critical_classes, action_sharp,
    hessian_W, hessian_sharp, orbit_gram, fp_jacobian,
    residual_normalization, homogeneous_scalar, common_scale_invariant,
    slice_independent, xi_cancelled, mu_B_cancelled, outgoing_thimble,
    full_continuum_BV, continuum_factorization, gate695_correction,
    full_thermal_determinant, bath_or_rate,
    absolute_trace, noncompact_fock_line, S3_LOR_closed, S5_BVOPEN_closed,
    new_row.

On EXIT H propagate one restricted row S19-HOMBV [COND]. Keep S18-RESLINE
as the continuum line-level boundary, and keep S3-LOR plus the full
S5-BVOPEN open.

## 15. Registration hash record

The prefix through this section is frozen before Script 701 is written. Its
SHA-256 is recorded by the certificate.

## 16. Evaluation record

### 16.1 Covariant model, action and critical orbits

**[COVARIANT MODEL]** The fixed-Wilson fibre \(V=M_3(\mathbb R)\) is not
assigned a direct K_Delta action. The evaluated full object is

    K_Delta x_{H_W} V,

and the quotient groupoids satisfy
\([\mathcal X_{\rm hom}/K_\Delta]\simeq[V/H_W]\). The common ineffective
\(H_\sharp\) cancels relatively, leaving \(SO(3)_L\). The associated space
has dimension \(17\); its two full orbits have dimensions \(8,11\), with
normal dimensions \(9,6\).

**[GROUP EXACT]** Gate 700's quaternion-adjoint computation proves that the
finite central quotient is well defined, that the kernel of
\(SU(2)_L\to SO(3)_L\) is exactly \(\{\pm1\}\), and that the map is onto.
Consequently the effective quotient is \(H_W/H_\sharp\simeq SO(3)_L\), not
\(SU(2)_L\), and the common finite centre cancels from the compatible Haar
ratio.

**[ACTION/CENSUS]** Exact differentiation of the polynomial
\(\|\operatorname{cof}X-X\|_F^2\) gives

\[
 S_\beta(0)=S_\beta(I)=0,\qquad
 S_\beta(I/2)={\beta\pi^2\over8g_L^2R}.
\]

The diagonal critical equations and signed-SVD argument give precisely

\[
 X=0,\qquad X={1\over2}R,\qquad X=R,\quad R\in SO(3).
\]

The last \(X=R\) orbit is not dropped: the two requested coefficients are
defined with disjoint invariant tubular cutoffs around \(0\) and \(I/2\).

### 16.2 Exact Hessian and FP evaluation

The exact polynomial Hessians, converted with the same \(L^2\) field metric,
are

\[
 Q_W={4\over R^2}I_9,
\]

\[
 Q_\sharp=-{2\over R^2}P_{\rm tr}
 +0\,P_{\rm anti}+{10\over R^2}P_{\rm sym,0},
\]

where the projector ranks are \(1,3,5\). Thus the midpoint is a clean
Morse--Bott orbit with one physical negative direction, three gauge-orbit
zeros and five positive normal directions.

The evaluated orbit map has

\[
 \rho_\sharp^*\rho_\sharp={2\over R^2}I_3,\qquad
 J_\sharp^2={8\over R^6}.
\]

The real normal-determinant ratio is

\[
 {\sqrt{\det Q_W}\over
  \sqrt{|\det Q_\sharp^{\rm normal}|}}
 ={64\over25\sqrt5\,R^3}.
\]

### 16.3 Primary-source and finite-BV evaluation

**[SOURCE CMR]** Cattaneo--Mnev--Reshetikhin, arXiv:1507.01221,
Theorem 2.9, defines finite BV pushforward on semidensities. Appendix F gives
the one-loop residual-field interpretation. Here it is applied to the finite
BV action groupoid only; this is not a continuum singular-stratum theorem.

For the finite groupoid one may use

\[
 S_{\rm BV}=\beta V(X)+\langle X^*,-\rho_cX\rangle
 -{1\over2}\langle c^*,[c,c]\rangle+\langle\bar c^*,B\rangle .
\]

Here \(\rho_cX:=\Omega(c)X\) is the infinitesimal left action; it is not the
ordinary matrix commutator with \(X\).

Compact \(SO(3)\) is unimodular and its three-copy standard action on
\(M_3(\mathbb R)\) is divergence-free in the invariant density. Hence the
finite classical master equation and formal finite-dimensional QME hold.
At \(0\), \(\ker\rho=\mathfrak{so}(3)\); at \(I/2\), \(\ker\rho=0\).
Accordingly no single ordinary invertible FP slice exists at both orbits.
The calculation uses the unreduced compact action groupoid and local tubes,
retaining residual ghosts where required.

For one nonzero orbit/ghost eigenvalue \(\lambda\), retain \(B\) with scale
\(\mu_B\). On the transported Wick contour the longitudinal--\(B\) block is

\[
 \mathcal H_{\lambda,\xi,\mu_B}=
 \begin{pmatrix}
  0&i\mu_B\sqrt\lambda\\
  i\mu_B\sqrt\lambda&\xi\mu_B^2
 \end{pmatrix},
 \qquad \det\mathcal H=\mu_B^2\lambda .
\]

With normalized \(B\)-measure \(\mu_B\,db/\sqrt{2\pi}\), the squared bosonic
factor is \(\mu_B^2/|\det\mathcal H|=1/\lambda\); the complex ghost factor
has square \(\lambda^2\). The squared total factor is therefore \(\lambda\),
so the paired factor is \(\sqrt\lambda\), independently of \(\xi\) and
\(\mu_B\). The three orbit modes give
\(J_\sharp=\lambda^{3/2}\) at \(\lambda=2/R^2\). At \(W\) those directions
are residual instead; the inverse stabilizer supplies
\(\operatorname{Vol}(SO(3))^{-1}\). This proves the compact coarea/BV pairing
used here. CMR supplies the finite semidensity pushforward; the Haar pairing
is the additional registered common-measure datum.

**[SOURCE ADAMS]** Adams, arXiv:hep-th/9704159, separates the
inverse-stabilizer factor from the primed FP determinant. His isolated-orbit
hypothesis is met here only after the invariant tubular cutoff isolates each
clean finite critical orbit. It is not invoked for the continuum thermal
residual system.

### 16.4 Common measure, slice and scaling evaluation

**[COMMON MEASURE]** In stripped common units the evaluated coefficients are

    alpha=beta*pi^2*R/(3*g_L^2),
    kappa=beta*pi^2*R^3/(12*g_L^2),
    Vol(SO(3))=8 pi^2 kappa^(3/2).

The induced midpoint orbit metric is
\((\alpha/2)\langle\ ,\ \rangle_0\), and its embedded orbit volume is

\[
 8\pi^2\left({\alpha\over2}\right)^{3/2}
 =\operatorname{Vol}_{g_0}(SO(3))J_\sharp .
\]

**[SLICE/BV]** Coarea stationary phase on the compact action groupoid and
finite BV Gaussian integration in any local orthogonal slice give the same
quotient coefficient. The longitudinal, ghost and retained-\(B\) powers
cancel exactly; the result is independent of xi and mu_B. This is local
slice independence, not one smooth FP slice through both orbit types.

**[NO-DOUBLE-FP]** Gate 695 already contains the three-mode
\(J_\sharp=(2/R^2)^{3/2}\) through its primed ghost/longitudinal factor.
A self-contained homogeneous quotient contains that Jacobian once. Any
comparison with Gate 695 must multiply only the separately identified finite
stabilizer normalization, and even that is not a continuum correction
without the missing factorization theorem.

**[SCALE CANCELLATION]** Under independent auxiliary rescalings \(s_0\) and
\(s_1\), the group volume contributes \(s_0^{3/2}\), the orbit Jacobian
contributes \(s_1^{3/2}s_0^{-3/2}\), and the normal determinant ratio
contributes \(s_1^{-3/2}\). The powers cancel exactly. Probability Haar and
\(L^2\)-Haar coordinates therefore give the same complete finite coefficient
only when their Jacobians and determinants are transformed consistently.

### 16.5 Verdict and static coefficient

All finite-model obligations pass. Before the inherited outgoing phase,

\[
 \mathcal R_{\rm hom}^{+}=
 {8\pi^2\over(2\pi\hbar)^{3/2}}
 \left({\beta\pi^2R\over6g_L^2}\right)^{3/2}
 {64\over25\sqrt5\,R^3}
 e^{-\beta\pi^2/(8g_L^2R\hbar)}.
\]

**[THIMBLE FIREWALL]** Gate 694's outgoing half-thimble multiplies this
coefficient by \(-i/2\). It remains a Gate 694 declaration and is not
dynamically selected here. The one-negative-mode thermal window remains
\(\beta<\sqrt2\pi R\).
The nine-dimensional static Hessian itself has index one for every \(\beta\);
the stated bound is precisely the condition that the omitted nonzero
Matsubara complement contributes no additional negative modes.

**[CONTINUUM FIREWALL]** S18-RESLINE remains the programme-level boundary.
The finite model omits the continuum \(a_\tau\)/Polyakov holonomy,
nonhomogeneous complement and their shifted antifields. No equivariant
factorization through the stabilizer jump has been proved. **NO CONTINUUM
BV** scalar or Gate-695 correction is claimed.

**[RATE FIREWALL]** The coefficient is not the full Matsubara determinant.
There is no derived bath, damping or recrossing functional and **NO RATE**.

**[OPEN ROWS]** S3-LOR remains OPEN and full S5-BVOPEN remains OPEN.

\[
 \boxed{\text{EXIT H -- HOMOGENEOUS SCALAR / CONTINUUM FIREWALL}}
\]

### 16.6 Canonical payload

```json
{"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"absolute_trace":false,"action_sharp":"beta*pi^2/(8*g_L^2*R)","bath_or_rate":false,"common_scale_invariant":true,"continuum_factorization":false,"covariant_space":"K_Delta x_{H_W} Mat_3(R)","critical_classes":["0","SO(3)/2","SO(3)"],"effective_group":"SO(3)_L","exact_sequence":"1->H_sharp->H_W->SO(3)_L->1","exit":"H","fp_jacobian":"(2/R^2)^(3/2); already in Gate 695","full_continuum_BV":false,"full_thermal_determinant":false,"gate":701,"gate695_correction":false,"hessian_W":"(4/R^2)^9","hessian_sharp":"(-2/R^2)^1,0^3,(10/R^2)^5","homogeneous_scalar":true,"mu_B_cancelled":true,"new_row":"S19-HOMBV","noncompact_fock_line":false,"orbit_dimensions":{"A_W":8,"A_sharp":11},"orbit_gram":"(2/R^2) I_3","outgoing_thimble":"Gate 694 declaration","residual_normalization":"Vol_g0(SO(3))/(2*pi*hbar)^(3/2)","scope":"finite homogeneous local stationary phase","slice_independent":true,"stabilizers":{"A_W":13,"A_sharp":10},"xi_cancelled":true}
```

### 16.7 Interpretation

Gate 701 closes the density-normalization problem only inside one exact
finite spatial homogeneous quotient. It proves the compensation which Gate
700 could not assume: a single global density ties together orbit volume,
FP Jacobian and normal determinants, making the local scalar independent of
slice and Haar coordinates.

The next programme-level milestone is unchanged but now sharper: construct a
\(K_\Delta\)-equivariant tubular factorization of the **full** continuum BV
semidensity into this homogeneous action groupoid and one common acyclic
nonhomogeneous factor, including \(a_\tau\), residual ghosts, nonminimal
fields and antifields across the \(13\to10\) stabilizer jump.

### 16.8 Certificate record

- registration-prefix SHA-256: `9d31130afed57ed47085bf789178b633d2b633e39dddc80898b3a3158c50b5d3`;
- evaluation-proof SHA-256: `88493dabcdef40f4c6f965b508183811ecbf99109df4330b99bb86543f620a11`;
- script SHA-256: `a415bfb7a9d08ac6ff0002ebff9146b3d6c7553516e57e01d5287b1a3ac0df9b`;
- payload SHA-256: `0fe896c6279e082522de97a13c09e7e9e44efab7aa912aa55c82eff8913c6e74`;
- common semantic ID: `sc701-0fe896c6279e082522de`;
- certificate totals: **26/26 computed/static + 12/12 sourced/written assertions**;
- final registered verdict:
  **EXIT H -- HOMOGENEOUS SCALAR / CONTINUUM FIREWALL**.
