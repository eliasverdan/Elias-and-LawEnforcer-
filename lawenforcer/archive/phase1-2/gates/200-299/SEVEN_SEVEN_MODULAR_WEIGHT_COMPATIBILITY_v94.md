# SC236 — Canonical modular-weight compatibility test

Date: 2026-07-14  
Status: canonical weight constructed; unchanged local gauge/BRST dynamics not preserved  
Verification: `scripts/236_modular_weight_compatibility.py`

## Question

SC235 proved that the trace-compatible Weyl crossed product is not a
consistent truncation of the actual local five-term equations.  SC236 tests
the most direct unchanged-geometry rescue: retain the local channel-changing
operators, replace the ordinary trace by the nontracial weight canonically
defined by the four physical SC226 Plancherel densities, and use its modular
flow to restore cyclicity.

The result is negative for the **existing** local dynamics.  The canonical
weight is well defined and recovers the SC234 high-energy integrability
thresholds, but generic local channel transitions are neither in its
centralizer nor in the bounded imaginary-time analytic domain required by the
KMS identity.  Consequently the ordinary local gauge and BRST variations do
not vanish.  A rescue remains conceivable only after replacing the existing
gauge law and anomaly descent by genuinely modular/twisted ones.

## 1. Canonical four-channel weight

Use the common unweighted realization

\[
\mathcal H_0=L^2(\mathfrak a^*,d^3\lambda)\otimes\mathbb C^4
\]

and set

\[
h(\lambda)=\operatorname{diag}
 (\rho_1(\lambda),\rho_2(\lambda),
  \rho_3(\lambda),\rho_4(\lambda)).
\]

For positive operators define the faithful normal semifinite weight

\[
\Phi_h(T)=\operatorname{Tr}
 \bigl(h^{1/2}Th^{1/2}\bigr).
\]

Its modular automorphism group is

\[
\sigma_t(T)=h^{it}Th^{-it},
\qquad
\sigma_t(E_{ab})=
 \left(\frac{\rho_a}{\rho_b}\right)^{it}E_{ab}.
\]

At a regular fixed spectral point the finite matrix weight obeys

\[
\Phi_h(AB)=\Phi_h\bigl(B\sigma_{-i}(A)\bigr).
\]

Thus the proposed modular mechanism exists algebraically.

## 2. Centralizer

Channel-diagonal operators commute with `h`.  A simultaneous normalized Weyl
transition also centralizes the weight because

\[
\rho_{w(a)}(w\lambda)=\rho_a(\lambda).
\]

This recovers the SC228 crossed-product result.  A fixed-parameter local
transition does not:

\[
[h,E_{ab}]=(\rho_a-\rho_b)E_{ab}\ne0
\]

almost everywhere.  The centralizer therefore contains the diagonal and
normalized-Weyl sectors, not the generic local five-term transitions.

## 3. Weyl-wall analytic obstruction

At the wall `u=lambda_1-lambda_2=0`, a channel incident on the root has

\[
\frac u2\coth\frac{\pi u}{2}\longrightarrow\frac1\pi,
\]

whereas a nonincident channel has

\[
\frac u2\tanh\frac{\pi u}{2}
 \sim\frac{\pi u^2}{4}.
\]

Hence for a representative incident/nonincident pair

\[
\frac{\rho_a}{\rho_b}\sim C|u|^{-2}.
\]

Real modular time is harmless because the factor has modulus one.  The KMS
continuation to `t=-i`, however, contains `rho_a/rho_b` itself and is
unbounded.  Equivalently, the raw transition on the physical weighted Hilbert
spaces requires the amplitude

\[
\left(\frac{\rho_a}{\rho_b}\right)^{1/2}
 \sim C^{1/2}|u|^{-1}.
\]

Therefore a constant local nontrivial transition is not an entire analytic
element of the bounded Tomita algebra.  Cutting out the walls produces an
analytic core, but the cutoff is not preserved by the actual homogeneous local
fields and cannot define their global action.

## 4. Gauge and BRST obstruction

Let `K` be an infinitesimal local gauge generator and let an adjoint observable
transform by the existing law `delta_K X=[K,X]`.  Then

\[
\delta_K\Phi_h(X)
 =\operatorname{Tr}\bigl(h[K,X]\bigr)
 =\operatorname{Tr}\bigl([h,K]X\bigr).
\]

This vanishes for all `X` exactly when `K` lies in the centralizer of the
weight.  The nontrivial local channel directions have `[h,K] != 0`, so generic
positive `X=F^*F` already gives a nonzero variation.  The standard weighted
Yang–Mills functional is therefore not invariant under the physical local
gauge group.

The same term appears in the BRST variation.  Invoking the KMS identity does
not repair it because the homogeneous local generators fail the required
`sigma_-i` bounded analyticity.  A twisted commutator

\[
[K,X]_\sigma=KX-X\sigma_{-i}(K)
\]

would define a different gauge transformation and different source
conservation law.  It is new dynamics, not a reformulation of the existing
five-term equations.

## 5. Relative integrability survives but is insufficient

The weight retains the physical radial order `r^8 dr`.  Consequently an
order-minus-three relative resolvent symbol still satisfies

\[
T\in L^p(\Phi_h)
\quad\Longrightarrow\quad
p>3\quad\text{(fibre)},
\qquad p>\frac{13}{3}\quad\text{(full spatial)}.
\]

The first integrable resolvent-power differences remain `m=5` and `m=7`.
This is a real positive result: the modular weight can measure sufficiently
smoothing local relative operators even though they are not ordinarily
compact.

It does not solve the action problem.  Integrability, gauge covariance and
cyclic variation are independent requirements.  The identity also retains
infinite weight on the unquotiented fibre, so the absolute cosmological term is
not normalized by this construction.

## 6. Relation to the anomaly problem

The modular charge of a local transition is

\[
\delta_{ab}(\lambda)=\log\rho_a(\lambda)-\log\rho_b(\lambda).
\]

It obeys the exact one-cocycle identity

\[
\delta_{ab}+\delta_{bc}=\delta_{ac},
\]

but it is a continuous, spectral-parameter-dependent function diverging at
Weyl walls.  It is not the discrete relative eta phase already isolated in the
global anomaly problem.  A modular theory would therefore introduce an
additional local/modular BRST cocycle whose cancellation must be proved before
the existing eta descent can even be applied.

SC236 does not compute the remaining global eta invariant.  It proves that the
canonical weight does not make the **ordinary** BRST variation close.

## Verdict and programme consequence

The most direct modular rescue of the current theory fails:

1. `Phi_h` exists and agrees with the physical vacuum densities;
2. diagonal and normalized-Weyl operators lie in its centralizer;
3. generic local terms (a), (c), and (d) do not;
4. their imaginary modular continuation is unbounded at Weyl walls;
5. the ordinary local gauge/BRST variation is generically nonzero;
6. SC234 integrability thresholds survive but cannot define a gauge-invariant
   action.

The remaining unchanged-fibre possibility is no longer merely “choose a
weight.”  It is to build a **new modular gauge theory** with twisted
transformations, twisted current conservation, a modular anomaly-cancellation
theorem and a compatible transported-Wick/relative calculus.  That is a
substantial change of dynamics.  If the programme insists on its existing
local five-term equations, the compact-quotient/discrete-spectrum branch is the
surviving route.
