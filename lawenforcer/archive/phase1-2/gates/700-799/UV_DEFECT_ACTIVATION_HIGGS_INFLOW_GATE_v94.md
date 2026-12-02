# Gate 751: UV-defect activation, Higgs firewall and fixed-point inflow (v94)

**Date:** 2026-08-28  
**Workplan:** `workplans/UV_DEFECT_ACTIVATION_HIGGS_INFLOW_GATE751_WORKPLAN.md`  
**Dependency:** Gate 750, `sc750-42444fdbf88ed05404c9`  
**Status:** **EXIT F / 751-NODERIVE -- THE PRESENT METRIC BUNDLE FORCES NEITHER THE DEFECT NOR ITS ACTIVATION; A STRICT DEFECT REMOVES THE LOCAL HIGGS MASS BUT DOES NOT YET PROVE ZERO FOR EVERY HIGH-SCALE OVERLAP; THE FROZEN ENDPOINT SPECTRUM DOES PRESERVE PARTICLE TRIALITY**

---

## 1. Four answers

| question | no-fit answer | reason |
|---|---|---|
| Does v94 force a physical UV fixed defect or a factorized low `Spin(5)` cycle? | **No.** | The trace `S1/Z2`, its endpoints and its parity data are a structural conjecture/fibre-internal representation.  The Morse realization has no fixed point.  The low `Spin(5)` interval is a Gate-749 branch addition, not a consequence of the current metric carrier. |
| Does it derive nonzero `Delta` activation there? | **No.** | Projection proves only `rank Delta <= 1`.  A defect spurion is nonzero by declaration; a defect field has an independent neutral radial coefficient whose sign is not fixed. |
| Does a defect make every positive-power-`w` Higgs overlap exactly zero? | **No, literally.** | It exactly removes the dangerous **local undifferentiated** `w^n A5^2` potential if the five-dimensional Ward identity is exact.  It still allows derivative/kinetic overlaps, a finite nonlocal Wilson potential, finite-thickness leakage and, unless excluded by a locality theorem, bilocal Wilson portals. |
| Do localized anomalies and Chern--Simons inflow preserve particle triality? | **Yes for the frozen Gate-750 spectrum, conditionally on its declared 5D domain.** | The two bulk copies cancel at the colour/lepton endpoint.  At the other endpoint they reduce to three anomaly-free Pati--Salam `16`s, including the full finite `Z3_PA` character.  No particle-triality inflow is required.  New defect fermions or mediator sectors would reopen the calculation. |

These answers are asymmetric but useful.  The endpoint anomaly was a possible fatal
obstruction and does not kill the minimal doubled spectrum.  The actual missing work is
geometric origin, activation and a complete locality/domain theorem.

## 2. Geometry audit: a fixed point is not yet a physical defect

The certified metric-fibre decomposition gives the trace line and the nine-dimensional
traceless fibre.  It does not turn the trace line into a fifth base coordinate.  The
monolith explicitly keeps two inequivalent readings:

1. a postulated `S1/Z2` representation with imposed endpoint parities; and
2. noncompact Morse/Witten confinement, which gives a mass gap but has no fixed point.

The parameter ledger calls trace parity a structural conjecture and says that the actual
compact interval and its stabilization remain to be derived.  The neutrino ``branes'' are
part of a supplied orbifold construction.  The ADE cap supplies a high-scale boundary
link, but not the required trace endpoint carrying only a leptonic right doublet.

There is also no current low custodial `Spin(5)` cycle.  The existing
MacDowell--Mansouri `SO(5)/SO(4)` is gravitational, whereas Gate 749's internal
`Spin(5)` is a genuine enlargement.  The committed finite `T*` Wilson sector is rigid,
and the existing parity table has no colourless Higgs `A5` zero mode.  Formal O'Neill
language on `M4 x S1/Z2` assumes the compactification and connection; it does not
construct their physical Hilbert domain or large-gauge Ward identity.

Therefore neither proposed exit can be recovered by relabelling an existing object:

```text
trace Morse gap != physical UV brane,
ADE boundary link != trace-orbifold endpoint,
gravitational SO(5) != internal custodial Spin(5),
representation support != wave-function localization.
```

Primary internal anchors are the standing convention in
`paper/sm_from_lorentzian_metrics_standalone_clean.tex:1194-1256`, the structural-
conjecture entry at `:20435-20453`, the rigidity theorem at `:3240-3285`, and Gates
749--750.  Gate 750 itself records the UV defect and factorized cycle as future
architectural changes, not derived consequences.

## 3. Activation audit: projection does not choose zero versus nonzero

Let the surviving boundary field be one complex `SU(2)_R` doublet `d`, and set

\[
 r=d^\dagger d.
\]

The identical-boson contraction `d^T epsilon d` vanishes.  Gauge symmetry and exact
particle triality allow the neutral local potential

\[
 V_{\rm def}=m_{\rm def}^2 r+\lambda_{\rm def}r^2,
 \qquad \lambda_{\rm def}>0.
\]

Thus a nonzero minimum requires

\[
 m_{\rm eff}^2<0,
 \qquad r_*=-\frac{m_{\rm eff}^2}{2\lambda_{\rm eff}}>0.
\]

No exact symmetry fixes this sign because `r` is neutral.  The allowed counterterm
`delta m^2 r` can change it.  In the strict-composite spectral normalization the same
statement is written as

\[
 V=a_2r^2+a_4r^4,
 \qquad a_2<0,\quad a_4>0,
 \qquad r_*^2=-\frac{a_2}{2a_4}.
\]

The existing candidates do not close this sign bit.

- Scheme B selects the origin, and its complete one-loop supertrace does not generate a
  Coleman--Weinberg minimum; its relevant positive quartic stays positive under the
  certified running.
- Scheme A supplies a negative coefficient for the **composite** radial variable, not a
  tachyonic elementary `Delta` mass.  Its gravity-locked activation scale is above its EFT
  cutoff and misses the committed weld by many orders, so it cannot be transferred to a
  new defect.
- The affine-E6 pushforward is exactly lepton-flat, and the conjugate Dirichlet-to-Neumann
  relative defect is zero.  Neither supplies a leptonic radial source.
- The ALE background Hessian is flat in this sector; scalar-flat hyperkahler curvature
  gives no ordinary `xi R r` sign.
- No action for the new interval's radion, warp factor, defect tension or their
  `r`-dependent couplings exists.  A tension alone is field independent.
- Pure multiplicative RG evolution preserves the sign of `m^2`.  An additive threshold
  could activate the field only after its source, matching and sign are derived in the new
  defect EFT.

If `Delta` is instead called a fixed spurion or boundary condition, `Delta != 0` is an
input and not dynamical activation.

## 4. What the strict-defect Higgs Ward identity really proves

At a fixed point the gauge parameter for a broken/coset generator is odd:

\[
 \epsilon^{\hat a}(y_f)=0,
 \qquad \partial_5\epsilon^{\hat a}(y_f)\ \text{is arbitrary}.
\]

Consequently

\[
 \delta A_5^{\hat a}(y_f)
 =g_5^{-1}\partial_5\epsilon^{\hat a}(y_f)+\cdots .
\]

A strictly delta-supported boundary field transforms only under the unbroken boundary
group and has no `D5 Delta`.  Invariance under arbitrary
`partial5 epsilon^hat` therefore forces a **local boundary potential** to be independent
of undifferentiated `A5`.  In particular,

\[
 \boxed{[\,w^n A_5^{\hat a}A_5^{\hat b}\,]_{\rm local}=0
 \quad\text{for every }n>0.}
\]

This is the real structural gain over Gate 750: the mandatory bulk term
`|D5 Delta|^2` and its `g5^2 w^2` Hessian are absent.  In five dimensions there is also
no internal antisymmetric `F_ij` tadpole.  The remnant brane symmetry and this special
five-dimensional result are derived in
[von Gersdorff--Irges--Quiros](https://arxiv.org/abs/hep-ph/0210134).

The theorem is not the statement that all contact disappears.  Local invariant terms
such as

\[
 \frac{r}{\Lambda_{\rm def}^{,k}}F_{\mu5}^{\hat a}F^{\mu5}_{\hat a}
\]

can carry positive powers of `w` after activation and renormalize the Higgs kinetic term.
They do not generate a constant-`A5` potential, but they belong in canonical
normalization and positivity tests.

The Wilson holonomy

\[
 U(\theta)=P\exp\!\left(ig_5\int_0^L A_5dy\right)
\]

is nonlocal and is allowed.  For a specified coercive local boundary action its
holonomy-dependent determinant has the scattering form

\[
 \Delta V(\theta,w)=\frac{(-1)^FN}{2}
 \int\frac{d^4p}{(2\pi)^4}
 \log\det\!\left[1-R_0(p,w)U R_L(p)U^{-1}e^{-2pL}\right]_{\theta-0}.
\]

For a positive Robin coefficient `M(w)`, a scalar eigenchannel has, up to convention,

\[
 \rho(p,M)=\frac{p-M}{p+M},\qquad |\rho|\le1,
 \qquad \rho=-1+\frac{2p}{M}+O(M^{-2}).
\]

If the spectrum has a uniform gap, the exponential restricts the integral to
`p L=O(1)`, giving

\[
 \Delta V=L^{-4}\left[F_\infty(\theta)
 +\frac{c_1(\theta)}{ML}+O((ML)^{-2})\right],
\]

and hence a Higgs mass of order `L^-2`, not `M^2`, at large positive `M`.  This is a
conditional decoupling/saturation result, consistent with the finite periodic Wilson
potential discussed in
[Haba--Hosotani--Kawamura--Yamashita](https://arxiv.org/abs/hep-ph/0401183)
and the large-gauge analysis of
[Hosotani](https://arxiv.org/abs/hep-ph/0607064).

It is not yet a theorem of v94 because the programme has not supplied the complete
self-adjoint boundary action, its positive Hessian, a uniform spectral gap, or an
independent stabilized `L`.  The following allowed failure modes remain open:

1. a primitive bilocal Wilson operator with explicit `w^n`;
2. any finite bulk thickness of the `Delta` profile, restoring
   `g5^2w^2 int |f(y)A5(y)|^2dy`;
3. a boundary Yukawa/Majorana term, regulator or anomaly that breaks the remnant Ward
   identity;
4. an indefinite Robin operator or boundary bound-state pole;
5. large or negative `w`-dependent Higgs kinetic normalization; and
6. radion/backreaction equations that make `L^-1` itself proportional to `w`.

Therefore the exact answer to the literal Gate-751 question is **no**: the strict defect
proves zero for the dangerous local potential, not for every Higgs/high-scale overlap.

## 5. Endpoint-resolved anomaly calculation

The warning in the user's cited papers is essential.  A five-dimensional Dirac field
can contribute one half of a four-dimensional Weyl anomaly at a fixed point, weighted by
the local orbifold parity.  Cancellation after integration is not enough; see
[Scrucca--Serone--Silvestrini--Zwirner](https://arxiv.org/abs/hep-th/0110073)
and
[von Gersdorff--Quiros](https://arxiv.org/abs/hep-th/0305024).

For each family Gate 750 requires two bulk Dirac `(4,4_5)` copies.  In a left-handed
convention their parity insertions are

\[
 \lambda_0^{q}=P_4\otimes\Omega_5,
 \qquad \lambda_0^{\ell}=-P_4\otimes\Omega_5,
\]

\[
 \lambda_L^{q}=\lambda_L^{\ell}=1_4\otimes\Omega_5.
\]

The localized anomaly is linear in this insertion.

### 5.1 Colour/lepton endpoint

At `y=0`,

\[
 \frac12(\lambda_0^q+\lambda_0^\ell)=0.
\]

Thus every perturbative continuous anomaly trace cancels pointwise between the two
copies.  Because their physical particle-triality charges are identical, the localized
finite `Z3_PA` eta characters are inverse and cancel there as well.  This is stronger than
integrated zero-mode anomaly cancellation.

### 5.2 Pati--Salam endpoint

At `y=L`, the two half contributions add to one full chiral family,

\[
 (4,2,1)_L\oplus(\bar4,1,2)_L.
\]

For three families the continuous `SU(4)^3` anomaly cancels between `4` and `bar4`.
There is no perturbative cubic anomaly for either `SU(2)`, and each weak factor sees
twelve doublets, so both Witten parities are even.

The continuous parent particle-phase `U(1)` is **not** preserved: its three-family
weak-instanton coefficients are `(+12,-12)` for `SU(2)_L` and `SU(2)_R`.  The quantum
claim is therefore only the finite subgroup `Z3_PA`, not an accidental continuous
symmetry.

The finite particle-triality character is exactly the Gate-748 calculation, now located
at this endpoint.  With `2T(fund)=1`,

\[
 S_1=72=0\pmod3,
 \qquad S_3=216=0\pmod9,
\]

\[
 (A_{SU(4)^2-PA},A_{SU(2)_L^2-PA},A_{SU(2)_R^2-PA})
 =(18,12,24)=0\pmod3.
\]

Hence the faithful `Z3_PA` Dai--Freed character is trivial at this endpoint too.  The
VEV compensator is a gauge transformation in the endpoint-preserved group, so the
diagonal particle/baryon-triality remnant is anomaly-free by restriction.

### 5.3 Inflow

The localized anomaly vector for the frozen spectrum is `(0,0)`, not merely `(a,-a)`.
No Chern--Simons inflow is required for particle triality or for the perturbative endpoint
gauge anomaly.  Five-dimensional Chern--Simons/Green--Schwarz inflow can cancel only
appropriate globally vanishing localized anomalies; it cannot repair an arbitrary
four-dimensional surviving anomaly.  This is the central restriction in
[von Gersdorff--Quiros](https://arxiv.org/abs/hep-th/0305024).  A regulator-generated
example is given by
[Pilo--Riotto](https://arxiv.org/abs/hep-th/0202144).

An ordinary gauge Chern--Simons term contains only particle-triality-neutral gauge
fields, so a correctly quantized one would preserve `Z3_PA`.  On the simply connected
cover, one `(4,4_5)` Dirac shifts the `SU(4)` level by
`dim(4_5) A(4)/2=2`, already integral; six copies give level `12`, which is also a
multiple of four and passes the relevant `Z2` quotient divisibility test.  The complete
large-gauge lattice for the diagonal central quotient and the regulator/domain choice is
not derived, but this unresolved parity datum does not create a nontrivial endpoint
`Z3_PA` character in the frozen spectrum.

If the Majorana interaction is UV-completed with new boundary chiral fermions, those
states must be added to both endpoint and finite-bordism ledgers.  A nontrivial discrete
triality anomaly would require a `Z3`-dependent invertible bulk phase, not an arbitrary
ordinary gauge Chern--Simons coefficient.  The defect scalar itself contributes no
fermion anomaly.  The discrete conditions used here follow the Dai--Freed analyses in
[Garcia-Etxebarria--Montero](https://arxiv.org/abs/1808.00009) and
[Hsieh](https://arxiv.org/abs/1808.02881).

## 6. Factorization is cleaner but not free

If the high Majorana carrier and the low Wilson Higgs live on genuinely factorized local
domains and the microscopic action is a direct sum, cross-local counterterms vanish by
construction.  That is stronger than profile suppression.  But v94 contains no such low
`Spin(5)` factor, no independently derived low radius and no theorem excluding
bifundamental or bilocal operators.

Complete factorization also removes the interactions needed to communicate Dirac
Yukawas and the Majorana scale to the observed fermions.  Any connecting bulk fermion,
boundary mixing, gravitational backreaction or Wilson portal must be restored to the
scalar, RG and anomaly ledgers and retested for high-scale leakage.  Factorization is a
clear architectural option, not a free consequence of the present metric bundle.

## 7. Decision and next derivation target

The preregistered result is

\[
 \boxed{\text{EXIT F / 751-NODERIVE}.}
\]

This is not a rejection of gauge-Higgs protection.  It identifies exactly what is robust:

- the shared-bulk `O(gw)` failure disappears on a strict defect;
- the remnant shift forbids every local undifferentiated Higgs potential carrying a
  positive power of the defect scale; and
- the minimal doubled three-family endpoint spectrum preserves particle triality without
  a chosen inflow coefficient.

What is not derived is equally definite:

- the physical defect or factorized low cycle;
- nonzero `Delta` activation;
- the complete boundary action/domain needed to exclude bilocal, thickness, kinetic and
  radion loopholes; and
- the anomaly/RG contribution of any UV Majorana mediators not already in the frozen
  spectrum.

The minimal honest next step is therefore a **domain construction**, not another scalar
fit: derive from the metric bundle a physical two-domain or defect geometry with a
specified local self-adjoint action.  Only then compute its localized spectral action and
RG flow to see whether it fixes the radial sign and satisfies the bounded-reflection
conditions.  Until that exists, the UV-defect completion is a natural candidate mechanism,
not a result of v94.

## Machine-readable payload

~~~json
{"activation":{"defect_field_nonzero_derived":false,"scheme_A_transfer_licensed":false,"scheme_B_activates":false,"spurion_nonzero_is_input":true},"anomaly":{"cover_parity_level_per_dirac":2,"cover_parity_level_six_diracs":12,"continuous_parent_PA_U1_preserved":false,"full_quotient_regulator_completion_derived":false,"gauged_endpoint_anomalies_frozen_spectrum":"zero at both endpoints","new_boundary_mediators_audited":false,"particle_triality_endpoint_character":"trivial at both endpoints for frozen doubled three-family spectrum","particle_triality_inflow_required":false,"ypi_finite_K2_PA":[18,12,24],"ypi_finite_S1":72,"ypi_finite_S3":216,"ypi_witten_doublets_each_weak_factor":12,"yzero_parity_insertion_sum":0},"decision":{"exit":"F","failure_mode":"751-NODERIVE","next":"derive a physical local self-adjoint defect or factorized domain and its localized activation/RG action","status":"conditional local Higgs-mass firewall and endpoint triality pass; geometry, activation and every-overlap theorem do not"},"dependency":{"gate750_common_id":"sc750-42444fdbf88ed05404c9"},"geometry":{"factorized_low_spin5_cycle_derived":false,"physical_uv_fixed_defect_derived":false,"spin5_wilson_interval_is_branch_addition":true,"trace_orbifold_is_physical_fifth_dimension":false},"higgs":{"all_positive_power_w_higgs_overlaps_exactly_zero":false,"bilocal_wilson_portal_excluded":false,"finite_thickness_excluded":false,"independent_low_L_derived":false,"large_w_reflection_saturation":"conditional on a coercive local boundary action and uniform gap","local_undifferentiated_A5_positive_power_w_potential_zero":true,"positive_power_w_kinetic_overlap_allowed":true},"scope":{"coefficient_fit_performed":false,"higgs_mass_predicted":false,"majorana_scale_predicted":false,"proton_lifetime_computed":false}}
~~~

**VERDICT: EXIT F / 751-NODERIVE.**
