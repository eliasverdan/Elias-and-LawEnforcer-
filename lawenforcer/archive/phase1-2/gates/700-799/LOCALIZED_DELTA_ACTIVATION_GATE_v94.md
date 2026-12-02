# Gate 753: localized `Delta` activation without a fitted mass (v94)

**Date:** 2026-08-28  
**Certificate:** `scripts/753_localized_delta_activation.py`  
**Workplan:** `workplans/DOMAIN_ACTIVATION_LOCALITY_RG_GATES752_755_WORKPLAN.md`  
**Dependency:** Gate 751, `sc751-747e8379d52ff78b89c9`  
**Status:** **EXIT O / 753-SIGNFREE -- THE PROJECTED DEFECT CARRIER DOES NOT FIX THE SIGN OF ITS RENORMALIZED RADIAL MASS; THE STANDARD LOCAL SELF-ADJOINT BOUNDARY COEFFICIENT IS ZERO OR STABILIZING**

## 1. Executive result

Gate 750 leaves one affine colourless right-doublet carrier,

\[
 \Delta_{aI}=d_a\delta_{I\ell},\qquad r=\Delta^\dagger\Delta\geq0,
\]

including the point `Delta=0`.  Its local potential begins

\[
 V_\partial(r)=m_\Delta^2r+\lambda_\Delta r^2+\cdots,
 \qquad \lambda_\Delta>0.
\]

Consequently,

\[
 \boxed{\Delta\ne0\quad\Longleftrightarrow\quad
 m_{\Delta,\mathrm{eff}}^2<0},\qquad
 r_*=-\frac{m_{\Delta,\mathrm{eff}}^2}{2\lambda_\Delta}.
\]

The rank projector fixes the direction of a possible condensate but not this radial
sign.  The operator `r` is neutral under the gauge group, the endpoint parity and
`Z3_PA`, so a finite localized counterterm `delta m_Delta^2 r` is allowed.  Current
metric-bundle data neither remove that counterterm nor give a matching condition that
fixes it.

There is a stronger conditional sign result.  For the standard local self-adjoint Dirac
boundary domain on a flat product interval, a positive spectral cutoff and no extra
dimensionful defect source, the leading boundary heat-kernel term is zero or
nonnegative.  Homogeneous running then preserves the origin and the sign.  Thus that
minimal completion does **not** activate `Delta`.

This is a scoped obstruction, not a theorem that defect breaking is impossible in every
UV completion.

## 2. Exact boundary heat-kernel test

For a Laplace-type operator with mixed local boundary conditions

\[
 \Pi_-\psi=0,\qquad(\nabla_n+S)\Pi_+\psi=0,\qquad
 \chi=\Pi_+-\Pi_-,
\]

the five-dimensional boundary coefficient contains

\[
 a_3^\partial=\frac{(4\pi)^{-2}}{384}
 \int_{\partial M}\!\operatorname{tr}
 \bigl(96\chi E+96SK+192S^2+\cdots\bigr).
\]

The general formula and its dependence on the boundary domain are given in
[Vassilevich's heat-kernel review](https://arxiv.org/abs/hep-th/0306138).
With a positive cutoff moment this is the first standard place a cutoff-squared
localized mass could appear.

For a local self-adjoint Dirac domain,

\[
 \{\chi,\gamma_n\}=0.
\]

A constant radial insertion `E_r` is a spin scalar and therefore commutes with the
normal Clifford action.  Cyclicity of the trace gives the exact cancellation

\[
 \operatorname{Tr}(\chi E_r)
 =\operatorname{Tr}(\gamma_n^{-1}\chi E_r\gamma_n)
 =-\operatorname{Tr}(\chi E_r)=0.
\]

If instead `Delta` enters minimally through a self-adjoint Robin endomorphism linear in
`Delta`, the quadratic contribution is

\[
 \delta a_3^\partial(r)=\frac1{32\pi^2}
 \int_{\partial M}\operatorname{Tr}S_\Delta^2\geq0.
\]

It stabilizes the origin.  An indefinite/non-self-adjoint insertion, an independently
chosen quadratic term in `S`, or a cross term with another boundary field is new domain
or mediator data.  In the canonical product-domain construction the Robin endomorphism
contains the geometric extrinsic-curvature contribution and no Higgs/`Delta` insertion;
see [Chamseddine--Connes](https://arxiv.org/abs/1008.3980).

The next coefficient contains terms such as `K E`, `S E` and `K S^2`.  They can yield a
term of order `Lambda K r`, but their sign depends on the normal orientation, warp,
tension solution and exact boundary operator.  On the current flat product branch,
`R=K=0`; the relevant hyperkahler ALE branch is scalar-flat.  The negative scalar
curvature of the symmetric-tensor **configuration fibre** is not a spacetime defect
curvature and has no licensed coupling to `r`.

## 3. Why topology does not set the amplitude

Index, eta and Chern--Simons terms can quantize phases and anomaly inflow.  They do not
produce a continuous radial force near a gapped origin.  Multiplying a topological
density by `r` would introduce an ordinary unquantized Wilson coefficient.  The origin
and a small nonzero radial profile also lie in the same affine topological sector, and
the frozen gapped family has no spectral crossing at zero Majorana amplitude.

Accordingly, topology may select an allowed representation or phase, but the supplied
topological data do not make `m_\Delta^2` negative.

## 4. Existing activation routes

### Scheme B

The transferred Majorana carrier is quadratic,

\[
 H=(k^R)^*\Delta\Delta.
\]

Its determinant therefore starts at fourth order in fundamental `Delta` and has zero
Hessian at the origin.  The direct Hom-line determinant has positive curvature there.
The complete Scheme-B one-loop supertrace retains `Delta=0`.

### Scheme A

The gravity-locked Scheme-A numbers are

\[
 \Lambda_{\rm det}=7.445\times10^{14}\ \mathrm{GeV},\qquad
 m_A=8.09\times10^{17}\ \mathrm{GeV}=1.086\times10^3\Lambda_{\rm det}.
\]

Its mass-squared is `2.08e16` times the committed `w^2`, and its preferred orientation
is rank two and colour breaking.  A bulk/composite tachyon above its cutoff cannot be
borrowed as an elementary strict-defect mass.

### Four-fermion threshold

The hard-cutoff channel activates only for

\[
 G_4\Lambda^2>4\pi^2\frac{167}{39}=169.048608716095\ldots,
\]

while strict matching has `G4_bare=0`.  Even after adding that interaction, obtaining
`rho=w` requires `G4 Lambda^2` to lie about `3.32e-10` above criticality for order-one
Yukawa coupling (`4.18e-8` for `g=4 pi`).  This is a near-critical fit.

## 5. RG theorem and its boundary

With no other dimensionful source, dimensional analysis in a mass-independent scheme
gives

\[
 \frac{d m_\Delta^2}{d\log\mu}=\gamma_\Delta(\mu)m_\Delta^2,
 \qquad
 m_\Delta^2(\mu)=m_\Delta^2(\mu_0)
 \exp\!\left(\int\gamma_\Delta d\log\mu\right).
\]

Zero remains zero and the sign cannot cross.  In a multi-field completion the general
equation also contains additive masses, trilinears and finite thresholds,

\[
 \beta_{m_\Delta^2}=A_{\Delta j}m_j^2
 +B_{\Delta ab}\mu_a\mu_b^*+\cdots.
\]

Those terms can cause a crossing, but the necessary fields, masses, couplings and
boundary matching maps are exactly the missing scalar/mediator ledger.  General
gauge-theory RG equations do contain such dimensionful sources; see
[Luo--Wang--Xiao](https://arxiv.org/abs/hep-ph/0211440).  Merely setting an allowed
mass to zero at one scale is not a protected zero ideal.

## 6. Naturalness and the missing datum

For the committed comparison values

\[
 w=5.61\times10^9\ \mathrm{GeV},\qquad
 \frac{w}{\Lambda_{\rm det}}=7.5353\times10^{-6},
\]

and `lambda_Delta=1`, a vacuum `r_*=w^2` needs

\[
 \frac{|m_\Delta^2|}{\Lambda_{\rm det}^2}=1.1356\times10^{-10}.
\]

Because `r` is symmetry-neutral, this hierarchy is not technically natural in the
current EFT.  It would become plausible if the geometry first supplied an intrinsic
threshold already of order `w` and a matching principle fixed the coefficient with an
order-one negative sign.  Choosing a Robin coefficient, warp curvature, counterterm or
near-critical coupling to reproduce `w` merely relocates the fit.

A later re-entry must therefore provide all of:

1. a derived physical defect/domain and an operator realization of `Delta`;
2. a complete boundary heat-kernel or threshold trace with a negative renormalized
   radial coefficient;
3. a principle fixing the finite counterterm;
4. a derived `w`, stable quartic and spectrum below the cutoff; and
5. preservation of the rank ideal, the Higgs shift Ward identity and particle triality.

## 7. Decision

\[
 \boxed{\text{EXIT O / 753-SIGNFREE}.}
\]

No scalar mass, curvature, Robin term, threshold, critical coupling or vacuum value was
fitted.  The current bundle fixes neither the sign nor the magnitude of the independent
renormalized relevant coefficient.

## Machine-readable payload

~~~json
{"activation":{"affine_origin_retained":true,"criterion":"m_Delta_eff_squared < 0","derived_nonzero_Delta":false,"rank_projector_fixes_radial_sign":false},"boundary_heat_kernel":{"a3_chi_E_radial_trace":0,"a3_minimal_self_adjoint_Robin_sign":"nonnegative","a4_curvature_sign_fixed":false,"flat_product_R_and_K_zero":true},"decision":{"exit":"O","failure_mode":"753-SIGNFREE","next":"derive a physical defect with an intrinsic O(w) threshold and a matching principle that fixes the finite radial counterterm","status":"localized Delta activation is not derived; the renormalized neutral mass sign is independent data"},"dependency":{"gate751_common_id":"sc751-747e8379d52ff78b89c9"},"existing_routes":{"four_fermion_bare_G4":0,"four_fermion_critical_G4_Lambda_squared":169.048608716095,"scheme_A_mass_over_cutoff":1086,"scheme_A_orientation_acceptable":false,"scheme_B_activates":false,"transferred_Delta_Hessian":0},"naturalness":{"target_abs_mass_squared_over_cutoff_squared":1.1356024321631522e-10,"w_over_cutoff":7.535258562793821e-06},"renormalization":{"finite_radial_counterterm_allowed":true,"homogeneous_flow_preserves_sign":true,"radial_operator_symmetry_neutral":true,"threshold_sign_derived":false},"scope":{"counterterm_fit_performed":false,"curvature_fit_performed":false,"declared_w_used_as_derivation":false,"majorana_scale_derived":false,"Robin_fit_performed":false}}
~~~

**VERDICT: EXIT O / 753-SIGNFREE.**
