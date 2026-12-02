# Flavour restrictions, actual graph symmetries, and quantum protection

8 September 2026. New conditional action proposals and exact algebra checks. No frozen S2 field map, target potential, Card, canon, or manuscript is changed. Companion checker/result use this filename prefix; twenty-three controls pass.

The calculation distinguishes three statements. A small eigenvalue of a frozen bilinear does not by itself restore a symmetry of the interacting S2 action. A single Hermitian spurion with eigenvalues `(-a,0,a)` does not protect a geometric mass relation against even kinetic matching. A newly imposed **full-action** bifundamental family symmetry can protect a rank-one mass limit, including its coefficient fluctuations; it then predicts exactly two massless families, not two small nonzero masses. The third statement is a constructive conditional protection mechanism with a failed exact massless holdout, rather than a derivation of observed masses.

## 1. The full graph test that a zero bilinear misses

The actual action is `FOUNDATION_ACTION_GRAPH_2026-09-07.md`, equations (5), (9), and (14)–(16), with the inventory in `FOUNDATION_CONFIGURATION_FIELDS_2026-09-07.md`, sections 4–5. The four kinds of five-dimensional Dirac multiplets are short `Psi_L`, short `Psi_R`, long `Psi_q`, and long `Psi_l`. Each has three families. Their bulk masses are frozen data. The 312 dynamical coefficient coordinates include seventeen kinetic matrix fields, five complex charged bridge matrices, and one complex symmetric neutral matrix. They are not fixed spurions merely because their classical reference values are specified.

Consider first family-independent phase transformations of whole gauge multiplets, keeping coefficient values fixed. Since a bulk Dirac mass preserves a vector phase, this test does not require an invalid five-dimensional axial transformation. The bridge constraints are

\[
 \lambda_q:\alpha_L=\alpha_q,\quad
 \lambda_u,\lambda_d:\alpha_R=\alpha_q,\quad
 \lambda_\ell:\alpha_L=\alpha_\ell,\quad
 \lambda_e:\alpha_R=\alpha_\ell . \tag{1}
\]

The incidence matrix has rank three: only the common phase remains before imposing neutral Majorana constraints. Removing only `lambda_e` leaves rank three. Removing both lepton bridges leaves rank two, but still enforces `alpha_L=alpha_R` through the quark bridges. Thus neither operation produces the proposed independent short left/right lepton phase. A phase acting only on the lepton component of a short Pati–Salam multiplet fails to commute with its full gauge interactions. Extra constraints from neutral Majorana terms can reduce these phase symmetries, not manufacture the missing one. This is a concrete obstruction to that proposed lift, not a classification of every possible nonlinear symmetry.

More seriously, setting `<lambda_e>=0` does not remove `delta lambda_e(x)` from the action. With canonical coefficient fluctuations `phi^A=M_F delta c^A`, the bridge still contains

\[
 -\frac{\phi^A}{M_F}\,x_h^\dagger
 \frac{\partial B}{\partial c^A}x_l+\mathrm{h.c.} \tag{2}
\]

These chirality-changing vertices survive at zero expectation value. One may transform a bridge as a bifundamental to make (2) covariant, but must then transform **all** coefficient fields and replace the old potential by an invariant one. The existing finite-orbit potential has a finite set of target zeros. A nontrivial continuous orbit of a nonzero charged target cannot lie in that finite zero set; hence the potential cannot possess the claimed continuous bridge rephasing symmetry. The fixed nonuniversal bulk matrices also break a new full family U(3) unless they are replaced by universal data or promoted within a specified covariant action. A simultaneous change of the reference values and the fluctuation action is therefore necessary.

## 2. Why one Hermitian spurion does not protect geometric masses

Let a **new** Hermitian traceless family field/spurion transform by conjugation, `F -> U F U^dagger`, and suppose its potential selects `F0=diag(-a,0,a)`. The potential and its selection are treated in the separate flavour-mechanism construction. At this vacuum, `I,F,F²` are linearly independent. In particular the even kinetic map

\[
 K_L=K_R=I+c F^2 \tag{3}
\]

is U(3)-covariant and invariant under `F -> -F`; it is positive for `c>=0`. It is allowed even when an odd mass correction is forbidden by a consistently lifted sign symmetry. It is not absorbed by a universal field normalization or a coefficient linear in F.

For a localization approximation `m_i^0=m_* exp(k f_i)` with `f_i=(-a,0,a)`, canonical normalization of (3) gives

\[
 m_i=\frac{m_*e^{kf_i}}{1+c f_i^2},\qquad
 G:=\frac{m_1m_3}{m_2^2}=\frac1{(1+ca^2)^2},\qquad
 \left.\partial_c\log G\right|_0=-2a^2. \tag{4}
\]

The original geometric relation `G=1` is therefore not protected by those family/evenness assignments. This is an exact normalization counterexample to the relation, although the exponential mass formula itself is only a proposed localization approximation and must be checked against the full characteristic determinant. Moving (3) by a field redefinition transfers the new parameter into other couplings; it does not recover a parameter-free relation.

There is an earlier consistency issue for an exact, sector-preserving sign symmetry: at `F0`, combine the sign flip with the family permutation exchanging the first and third eigenvectors. This leaves the vacuum invariant and exchanges the two outer family sectors. If it is an exact symmetry of their entire action/domain, those sectors have identical physical spectra, rather than unequal exponential masses. A sign-invariant potential alone does not imply that the fermion couplings have that symmetry. In particular the old kinetic map `exp(H)` is not invariant under a bare traceless `H -> -H`. The mechanism note treats this obstruction independently.

## 3. An explicit one-loop coefficient and its graph normalization

For a retained set of four-dimensional fermion modes normalized in the **augmented** bulk plus endpoint norm, write their source-value matrices as `X_h` and `X_l`. The Yukawa matrix induced by (2) is

\[
 Y_A=\frac1{M_F}X_h^\dagger(\partial_A B)X_l, \tag{5}
\]

with the actual supported chiral block and its Hermitian conjugate. Boundary values have inverse-square-root-length units, so (5) is dimensionless. Replacing source values by arbitrary unit amplitudes would miss this normalization. A family-universal overlap and a radial Hermitian direction can give `Y=y F0`; here `y` is the overlap including `M_F`, not a new asserted numerical S2 coupling. If that radial Yukawa is prohibited by a particular parity lift, this particular diagram is absent; the allowed kinetic operator (3) remains a separate symmetry test.

For one canonically normalized real scalar and Dirac interaction `-phi bar psi Y psi` with Hermitian Y, compute the local four-dimensional pole using `d=4-2epsilon`. Feynman combination of the scalar and fermion denominators gives the ultraviolet integral

\[
 I_0(\Delta)=\mu^{2\epsilon}\int\frac{d^{4-2\epsilon}k_E}{(2\pi)^{4-2\epsilon}}
 \frac1{(k_E^2+\Delta)^2}
 =\frac1{16\pi^2\bar\epsilon}+O(1),\quad
 \int_0^1x\,dx=\frac12. \tag{6}
\]

For Euclidean inverse fermion operator `i slash p+M`, the loop kinetic term has pole `+i slash p Y²/(32 pi² epsilon_bar)`. Hence the cancelling kinetic counterterm is

\[
 \delta Z=-\frac{Y^2}{32\pi^2\bar\epsilon}
 =-\frac{y^2F_0^2}{32\pi^2\bar\epsilon}. \tag{7}
\]

For general chiral Y the two wavefunction maps are `Y^dagger Y` and `Y Y^dagger` with the same coefficient. The standard Dirac versus Majorana counting and chiral matrix placement agree with [Fox, Grimus and Löschner, equations (56) and (110), section 6](https://arxiv.org/pdf/1705.09589). We derive (6)–(7) here for the specified one-scalar Dirac convention and do not import the source's scalar spectrum.

This is a nonzero calculable pole in the declared local mode EFT, and a necessary matched kinetic structure whenever this channel is present. It is not the complete 312-field/full-KK graph loop, a universal numerical value of c, or a proof that no other channel contributes. Above the graph matching scale, the loop needs the actual tower and boundary regulator; below it, its finite part is matched. In a fully unbroken adjoint multiplet, summing all equally weighted generators can produce a universal matrix even though a radial channel separately gives F². Conversely symmetry breaking and unequal scalar thresholds allow nonuniversal finite terms. The symmetry argument (3) does not depend on claiming a particular uncancelled full-tower divergence.

The mass numerator supplies a second useful diagnostic: a correlated real Hermitian Yukawa contributes a chirality-changing pole proportional to `Y M Y/(16 pi² epsilon_bar)`. For

\[
 M=\operatorname{diag}(0,M_H),\qquad
 Y=g\begin{pmatrix}0&1\\1&0\end{pmatrix},\qquad
 (YMY)_{11}=g^2M_H. \tag{8}
\]

A zero tree mass alone therefore does not imply multiplicative renormalization. Equation (8) is an explicit local counterexample, **not** a claimed total S2 mass correction. In particular two real directions making a complex Yukawa can cancel this mass pole: `Y M Y+(iY)M(iY)=0`. Here Y and iY are **chiral** Yukawa matrices; iY is not a second Hermitian four-component scalar matrix. Its corresponding four-component vertex has pseudoscalar structure. The checker includes that negative control so a single scalar diagram is not mistaken for a complete model result. An exact full-action chiral symmetry, when present, enforces the appropriate complete cancellation/selection rule.

## 4. A positive full-graph protection candidate using existing fields

Replace, rather than supplement, the old target-dependent flavour restrictions by the following declared global family symmetry:

\[
 U(3)_A\times U(3)_B,\qquad
 A=\{\Psi_L,\Psi_q,\Psi_\ell\},\quad B=\{\Psi_R\}. \tag{9}
\]

This is a new global symmetry proposal, not a new gauged group or extra particle inventory. It acts by the same U_A or U_B on the family indices of the corresponding entire bulk multiplet. Universal bulk masses commute with it. All endpoint projectors and the Wilson/gauge/sigma factors are family-blind, so the transformation preserves the actual source supports. Kinetic fields transform by conjugation on their supported family spaces; `exp H` then transforms covariantly and stays positive. Charged bridges transform as their associated homomorphism representations. Neutral symmetric coefficient fields transform by the corresponding congruence, including the block-diagonal A/B action on their six-dimensional source space. This makes the full natural equation `y+B x=iK s^mu D_mu x+i D_mu(Ks^mu)x/2` covariant, not only a reduced mass matrix.

At the proposed reference, take bulk and kinetic flavour backgrounds universal, A–A bridge backgrounds `lambda_q,lambda_ell` universal, and the three R–A backgrounds `lambda_u,lambda_d,lambda_e` proportional to one rank-one bifundamental Y. Choose orientation `Y -> U_A Y U_B^dagger`; reversing a source convention uses Y^dagger and changes no result. All neutral Majorana backgrounds vanish. **All 312 fields remain** in their respective representations; the extra bridge fields may fluctuate independently. Their invariant potential must have this aligned reference as a minimum. It must not be the old finite-target potential. Family-invariant norm penalties can align several same-representation bridges without setting their fluctuations identically equal; their proportionality constants are family scalars and remain new action inputs.

For one existing bridge, an example of a target-free invariant potential is

\[
 V(Y)=\lambda(q-v^2)^2+\kappa(q^2-r),\quad
 q=\operatorname{tr}Y^\dagger Y,\quad
 r=\operatorname{tr}(Y^\dagger Y)^2,\quad \lambda,\kappa>0. \tag{10}
\]

For nonnegative eigenvalues `l_i` of `Y^dagger Y`, `q²-r=2 sum_(i<j) l_i l_j`. Thus every zero of (10) has one singular value v and two zero singular values. This selects a rank, without installing target mass eigenvalues. Stability of the complete aligned scalar potential, including all orthogonal coefficient directions and possible condensates, is an additional full-action choice; it is not proven from (10) alone.

Take `Y0=diag(0,0,v)` and an invariant vacuum. Its stabilizer includes independent `SU(2)_A` and `SU(2)_B` acting on the two kernels. A light Dirac mass map must satisfy

\[
 T_A M=0,\qquad M T_B=0 \tag{11}
\]

for all embedded SU(2) generators. Solving the nine-entry matrix equations gives **only M33**, so every mass entry touching either two-dimensional kernel vanishes. Coefficient fluctuations do not invalidate this result: they transform in the full invariant path integral, and cannot leave a nonsinglet fermion bilinear with an invariant vacuum after integration. This is precisely the extra premise missing from a zero expectation value in section 1.

The checker also anchors the light chiral carrier in the actual source domain. At an explicitly diagnostic universal reference with zero bulk masses, `theta=pi/2`, `lambda_ell=1`, and `lambda_e=0`, the unreduced one-family eight-by-eight zero-momentum matrix has rank six. One zero solution is the decoupled short right source; the other lies in the coupled A sector. Restoring `lambda_e=1` makes this matrix invertible. Three families with rank-one Y consequently have two massless Dirac pairs at this reference. The check keeps the exact old left/right short and mixed long polarizations; it does not replace them by arbitrary endpoint continuity. This diagnostic reference is not a calibrated prediction Card, and the quantum statement still requires an unbroken vacuum and the above Ward premises.

Perturbative counterterms built from this one bifundamental include `Y Y^dagger Y` and `tr(Y^dagger Y)Y`. At rank one both equal `v²Y`, so they preserve rank. The wavefunction structures `Y Y^dagger` and `Y^dagger Y` preserve the two kernels as well. More general diagrams involving all other invariant fluctuating fields are constrained by (11); their coefficients need not reduce to just those two monomials. On a nearby genuinely small spurion breaking the residual groups, any analytic symmetry-respecting correction must carry the corresponding breaking representation. That is a conditional technical-naturalness statement. It does not generate a second or third singular value from an exactly rank-one invariant limit.

## 5. Anomalies, regulator scope, and the holdout

The protecting factors needed in (11) are traceless SU(2) family transformations. At vanishing external flavour connection, their mixed dynamical-gauge-squared and mixed gravity coefficients vanish: family-independent gauge/spin insertions factor against `tr T=0`. This statement uses the full family-universal multiplets, not selected anomalous subcomponents. An axial family U(1) need not enjoy that property and is not invoked to prove the zeros. Possible global 't Hooft anomalies when coupling the family symmetry to its own background fields do not automatically violate the dynamical gauge Ward identity or generate a mass in the zero-flavour-background perturbative problem. No new claim that the family group can be gauged on every bundle is made.

For the conditional perturbative conclusion, choose a regulator and counterterms respecting these linear family actions together with the actual gauge/Real structure, and a vacuum preserving the residual SU(2) factors. Family transformations commute with the universal bulk operators and covariant endpoint/augmented norm; the existing paired heat construction can therefore be organized in family representations. That compatibility is not a proof that all interacting gauge/gravity master identities or global determinant-line phases have already been completed. Nonperturbative spontaneous breaking, a flavour background anomaly, or finite noninvariant matching is a changed premise requiring separate analysis.

The result is a real protected limit, but not a successful observed hierarchy: where the graph index/domain identifies the corresponding low A/B chiral pairs, after calibrating the nonzero family scale the other two masses are **exactly zero**. The explicit source-domain anchor above verifies that identification at one admitted universal reference; rank one alone is not a count of all graph poles. Gauge/radiative effects respecting the declared symmetry cannot turn the protected pair masses into small nonzero electron and muon masses. To obtain those, supply additional symmetry-breaking spurions or a dynamical phase that breaks the residual factors; select their sizes independently of the held-out masses; propagate their counterterms and scalar-vacuum corrections; then recompute the full graph poles. An exponential one-spurion formula with unknown `F²` kinetic matching is not a substitute for those steps.

Run `python audits/FLAVOUR_QUANTUM_PROTECTION_2026-09-08_CHECKS.py`. The twenty-three exact controls cover the actual bridge incidence obstruction, independent/even `F²`, its normalized geometric-ratio effect, the one-loop numerator coefficients and mass-cancellation negative control, the residual-family invariant mass space, trace anomaly factors, rank-preserving covariants, and the unreduced graph's zero-mode anchor. They do not purport to sum the interacting graph tower or fit a physical hierarchy.
