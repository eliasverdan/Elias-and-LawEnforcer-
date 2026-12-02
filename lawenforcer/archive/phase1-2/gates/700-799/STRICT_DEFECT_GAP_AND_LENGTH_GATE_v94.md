# Gate 754: strict-defect gap, high-scale saturation and interval-length audit (v94)

**Date:** 2026-08-28  
**Certificate:** `scripts/754_strict_defect_gap_and_length.py`  
**Workplan:** `workplans/DOMAIN_ACTIVATION_LOCALITY_RG_GATES752_755_WORKPLAN.md`  
**Dependency:** Gate 751, `sc751-747e8379d52ff78b89c9`  
**Status:** **EXIT O / 754-NOSTABILIZED-L -- A POSITIVE LOCAL SELF-ADJOINT DEFECT HAS A UNIFORM GAP AND HIGH-`w` BOUNDARY-CONDITION SATURATION, BUT V94 DERIVES NEITHER ITS DOMAIN HYPOTHESES NOR AN INDEPENDENT STABILIZED LOW INTERVAL LENGTH**

## 1. Executive result

The strict-defect mechanism is stronger than Gate 751 could certify, but not strong enough
to complete the metric-bundle dynamics.

For a declared microscopic local theory with an exact five-dimensional Ward identity and
positive self-adjoint boundary/interface action:

- every local undifferentiated `w^n A5^2` term is exactly absent;
- the boundary problem has no negative boundary state;
- a quantitative uniform gap of order `L^-2` follows;
- the reflection operator is contractive and has no Euclidean pole; and
- a large positive boundary scale tends to a Dirichlet wall.  The nonlocal Wilson
  potential approaches a finite `L^-4` function with inverse-boundary-scale corrections,
  rather than acquiring a positive power of `w`.

This is **saturation**, not zero.  The finite Hosotani potential remains and the Higgs mass
is still generically `O(g4^2/(16 pi^2 L^2))`.

The programme nevertheless fails the length test.  Current v94 contains no action that
stabilizes a new low `L`, and its previously displayed radius balance is a zero crossing
of a monotone potential, not a stationary radion solution.  More generally, a potential
with only one scale `mu(w)` fixes `mu L`, so any isolated minimum makes `L` track `1/w`.
An independent scale, rigid/topological length, or a derived multi-scale warped mechanism
is required.

## 2. Exact local Ward statement

For a broken generator at an orbifold endpoint,

\[
 \epsilon^{\hat a}|_\partial=0,
 \qquad \partial_5\epsilon^{\hat a}|_\partial\ \hbox{arbitrary},
\]

and hence

\[
 \delta A_5^{\hat a}|_\partial
 =g_5^{-1}\partial_5\epsilon^{\hat a}|_\partial+\cdots.
\]

A strictly endpoint-supported `Delta` has no bulk `D5 Delta`.  Applying the Ward
functional to a local boundary potential gives

\[
 \frac{\partial V_{\rm loc}}{\partial A_5^{\hat a}}s^{\hat a}=0
\]

for arbitrary endpoint shift `s`.  Therefore `Vloc` is independent of every
undifferentiated coset `A5`.  All local `w^n A5^2` coefficients vanish.

This D=5 remnant symmetry and the absence of a brane `A5` mass are the result of
[von Gersdorff--Irges--Quiros](https://arxiv.org/abs/hep-ph/0210134).  The stronger
all-orders non-Abelian orbifold quantum statement still requires a BRST/BV regulator and
domain that preserve this Ward identity; the Abelian torus all-orders result in
[Hosotani](https://arxiv.org/abs/hep-ph/0607064) does not by itself supply that missing
completion.

Derivative terms such as `w^(2n) tr(F_mu5 F^mu5)` remain allowed.  The theorem protects
the local potential, not the Higgs wave-function normalization.

## 3. Positive self-adjoint boundary theorem

Define the boundary problem through its quadratic form, avoiding Robin-sign convention
ambiguity:

\[
 q_w[\psi]=\int_0^L
  (|D_5\psi|^2+\langle\psi,V\psi\rangle)dy
 +\langle\psi(0),B_0(w)\psi(0)\rangle
 +\langle\psi(L),B_L(w)\psi(L)\rangle,
\]

with `V>=0` and Hermitian `B0,BL>=0`, plus any orthogonal Dirichlet projectors.
On `H1([0,L])` this form is closed and semibounded and defines a self-adjoint compact-
resolvent operator.

For one scalar channel, outward-normal Robin data are

\[
 f'(0)=M_0 f(0),\qquad f'(L)=-M_L f(L).
\]

The positive eigenvalues obey

\[
 D(k)=(M_0M_L-k^2)\sin(kL)
      +k(M_0+M_L)\cos(kL)=0.
\]

The quadratic form excludes a negative state when `M0,ML>=0`.  A zero eigenfunction
would require

\[
 M_0+M_L+M_0M_LL=0,
\]

which in the positive cone occurs only for `M0=ML=0`.

If `M0 L>=beta>0`, the elementary trace estimate

\[
 \|f\|^2\le2L|f(0)|^2+L^2\|f'\|^2
\]

gives the explicit uniform bound

\[
 \boxed{\lambda_1\ge L^{-2}\min(1,\beta/2).}
\]

For matrices, every `w`-sensitive channel must obey the same coercivity condition.  A
kernel of `B` must be lifted by the bulk, the other endpoint, or declared as a protected
zero mode.  The complete gauge, Goldstone, ghost and fermion-squared blocks must share a
compatible domain; a scalar exemplar alone is not a full quantum proof.

Self-adjointness without positivity is insufficient.  A negative half-line Robin
coefficient has a pole and a bound state `lambda=-M^2`.  An interior delta interface with

\[
 f'_+-f'_-=Gf
\]

is self-adjoint for `G=G^dagger`, but a negative eigenvalue of `G` produces a pole at
`|G|/2` and a bound state `-G^2/4`.

Positive boundary forms, self-adjointness and the norm-resolvent Dirichlet limit are
treated in [arXiv:1511.06086](https://arxiv.org/abs/1511.06086).

## 4. Reflection and high-`w` saturation theorem

At Euclidean momentum `p`, the positive Robin reflection operator is

\[
 R_B=(pI-B)(pI+B)^{-1}.
\]

Functional calculus gives

\[
 I-R_B^\dagger R_B
 =4pB(pI+B)^{-2}\ge0.
\]

Thus `R_B` is contractive and pole-free for `p>=0`.  If the smallest relevant boundary
eigenvalue tends to infinity,

\[
 R_B=-I+2pB^{-1}+O(B^{-2}),
\]

so the boundary becomes Dirichlet rather than transmitting a mass of order `B` to the
light mode.

Under the six explicit hypotheses

1. microscopic five-dimensional locality;
2. an exact anomaly-free boundary Ward identity;
3. all high-`w` local Hessian contributions enter positive boundary/interface forms;
4. a uniform gap for every determinant block;
5. no primitive endpoint-spanning Wilson operator and nonsingular positive Higgs kinetic
   normalization; and
6. an interval length `L` independent of `w`,

the holonomy-dependent determinant can be written

\[
 \Delta V(\theta,w)=\frac{\sigma}{2}\int\frac{d^4p}{(2\pi)^4}
 \log\det[1-R_0(p,w)U(\theta)R_L(p)U^{-1}e^{-2\kappa L}]_{\theta-0}.
\]

Contractivity, the gap and the exponential factor give dominated convergence.  For a
large boundary eigenvalue `M(w)`,

\[
 \boxed{\Delta V=L^{-4}
 [F_\infty(\theta)+O((M(w)L)^{-1})].}
\]

Local polynomial self-energies may depend on positive powers of `w`, but are
holonomy-independent and cancel in the `theta-0` subtraction.  Robin Casimir determinants
and their distance-dependent subtraction are exhibited in
[Romeo--Saharian](https://arxiv.org/abs/hep-th/0311052).

## 5. The remaining leakage tests

### 5.1 Boundary kinetic terms and mediators

An energy-dependent boundary operator can have

\[
 B_{\rm eff}(p,w)=M(w)+Z_b(w)p^2+\cdots.
\]

Positive `Zb` can preserve contraction but changes canonical Higgs normalization;
negative `Zb` can create a ghost or pole.  Integrating out a boundary mediator can hide
poles in `B_eff`.  The full coupled self-adjoint Hessian and its gap must therefore be
certified before taking a Schur complement.

### 5.2 Finite thickness

A finite-width `Delta` profile loses the exact boundary-shift zero because
`|D5 Delta|^2` is allowed.  The frozen-profile overlap

\[
 g_5^2w^2\int |f_\Delta(y)A_5(y)|^2dy
\]

is then nonzero.  It does not alone prove that the relaxed light eigenvalue grows as
`w^2`.  A positive UV collar whose height tends to infinity can expel the light mode and
converge to a Dirichlet wall at the collar edge, leaving a gap of order the inverse
remaining length.  Indefinite support, support filling the whole interval, a shrinking IR
region or a coupled Goldstone pole is fatal.  Finite thickness therefore requires the
exact coupled spectral problem; it is not the strict-defect theorem.

### 5.3 Bilocal portals and backreaction

A primitive operator such as

\[
 \Delta_0^\dagger U(0,L)C_LU(0,L)^\dagger\Delta_0
\]

is gauge invariant and bypasses the local Ward theorem.  Only microscopic locality can
exclude it as an independent bare operator.  Exchange generated by a local field is
acceptable only after its full propagator is shown bounded or exponentially suppressed.

Defect vacuum energy of order `w^4` can also make `L=L(w)` through gravitational junction
conditions.  V94 contains no interval Einstein/radion action with which to test this.

## 6. Why the current programme does not stabilize an independent `L`

With only one dimensionful scale `mu(w)`, dimensional analysis gives

\[
 V(L,w)=L^{-4}F(x),\qquad x=\mu(w)L.
\]

The stationary equation is

\[
 -4F(x)+xF'(x)=0.
\]

An isolated solution fixes `x=x_*`, hence

\[
 L_*=x_*/\mu(w).
\]

If `mu` tracks `w`, so does `L^-1`.  In the Dirichlet saturation limit
`F(x)->F_inf`, the remaining `F_inf/L^4` is monotone unless `F_inf=0`, in which case
`L` is flat rather than stabilized.  An independent scale or a genuine multi-scale/
warped modulus mechanism is mandatory.

The existing monolith does not evade this result.  Its displayed balance

\[
 V=A/R_3^4-C/(L^2R_3^2)
\]

uses `V=0` to quote a radius ratio, while

\[
 \partial_LV=2C/(L^3R_3^2)>0.
\]

That point is a zero crossing, not a radion extremum.  The paper separately says the
simple circle radion potential is monotone and leaves physical interval derivation and
cosmological stabilization open.  Its Morse gap confines a fibre trace; it is not a low
physical fifth dimension.  Goldberger--Wise stabilization
([hep-ph/9907447](https://arxiv.org/abs/hep-ph/9907447)) is an existence example that
adds a bulk scalar and two brane potentials, not a result already contained in v94.

## 7. Decision

The exact result is

\[
 \boxed{\text{EXIT O / 754-NOSTABILIZED-L}.}
\]

The positive local-domain theorem is a reusable conditional module: it turns high `w`
into a hard boundary condition and retains an `O(L^-2)` Higgs scale.  But current v94
does not derive the required local positive domain, exclude bilocal/mediator/kinetic
failures, or stabilize `L` independently of `w`.  No radius, Robin coefficient, warp
factor or Casimir coefficient was fitted, and no Higgs mass is predicted.

## Machine-readable payload

~~~json
{"decision":{"exit":"O","failure_mode":"754-NOSTABILIZED-L","next":"derive a physical local positive domain and an independent multi-scale or rigid length mechanism","status":"conditional gap and high-w saturation theorem; no v94 domain or stabilized low L"},"dependency":{"gate751_common_id":"sc751-747e8379d52ff78b89c9"},"domain":{"complete_coupled_domain_derived":false,"negative_Robin_has_bound_state":true,"positive_Robin_compact_resolvent":true,"positive_Robin_self_adjoint":true,"uniform_gap_bound":"lambda1 >= L^-2 min(1,beta/2) when M0 L >= beta > 0 and ML >= 0"},"higgs":{"all_local_undifferentiated_w_power_mass_terms_zero":true,"finite_thickness_exact_zero":false,"large_positive_boundary_scale":"Dirichlet saturation with inverse-M corrections","positive_power_kinetic_terms_allowed":true,"primitive_bilocal_excluded_by_current_metric_data":false,"wilson_potential_asymptotic":"L^-4 [F_inf(theta)+O((M L)^-1)]"},"length":{"current_radion_action_exists":false,"existing_balance_is_stationary":false,"independent_low_L_derived":false,"one_scale_stationary_solution":"L_star=x_star/mu(w)","single_saturated_C_over_L4_stabilizes":false},"scope":{"coefficient_fit_performed":false,"higgs_mass_predicted":false,"radius_fit_performed":false}}
~~~

**VERDICT: EXIT O / 754-NOSTABILIZED-L.**
