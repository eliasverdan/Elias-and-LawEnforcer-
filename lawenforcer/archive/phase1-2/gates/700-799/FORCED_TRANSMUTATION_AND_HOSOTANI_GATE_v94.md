# Gate 760: forced transmutation and Hosotani computation licence (v94)

**Date:** 2026-08-31  
**Certificate:** `scripts/760_forced_transmutation_and_hosotani.py`  
**Workplan:** `workplans/FERMION_DOMAIN_AND_FORCED_SCALE_GATES759_760_WORKPLAN.md`  
**Detailed audit:** `audits/GATE760_FORCED_TRANSMUTATION_HOSOTANI_AUDIT.md`  
**Dependencies:** Gate 758 and the frozen Gate-759 field card  
**Status:** **EXIT O / 760-NO-FORCED-CLOCK-OR-SCALE-MAP -- EVEN GRANTING A SUCCESSFUL GATE 759, THE FROZEN THEORY HAS NO DERIVED TRANSMUTATION CLOCK FOR THE LONG EDGE, NO `L^{-1}=c_L Lambda` MAP, AND THEREFORE NO LICENCE FOR A NUMERICAL HOSOTANI PREDICTION**

## 1. Executive result

Gate 760 was evaluated without changing the Gate-759 candidate.  No hidden
gauge group, spectator fermion, scalar, threshold or boundary term was added
after inspecting a beta function.  To isolate the scale question, this gate
grants conditionally that Gate 759 could return `D` or `C`; it does not claim
that the fermion/domain/anomaly gate actually passed.

The result is a hard no-go for the frozen scale mechanism.

Below the first long-edge threshold the only genuine four-dimensional gauge
theory is the Standard Model with three chiral families, one Wilson-line
Higgs doublet and neutral singlet neutrinos.  In the convention

\[
 \mu {dg_a\over d\mu}=-{b_{0,a}\over16\pi^2}g_a^3+O(g_a^5),
\]

its exact one-loop coefficients are

\[
 (b_{0,3},b_{0,2},b_{0,Y})
 =\left(7,{19\over6},-{41\over6}\right).
\]

Colour and weak isospin therefore admit ordinary formal transmutation
scales,

\[
 \Lambda_3=\mu_0e^{-8\pi^2/[7g_3^2(\mu_0)]},
 \qquad
 \Lambda_2=\mu_0e^{-48\pi^2/[19g_2^2(\mu_0)]}.
\]

They do not determine the long interval.  Each exponent contains an
independent junction-matched coupling,

\[
 {1\over g_a^2(\mu_0)}=
 {\ell_w\over g_{w5,a}^2}+{L\over g_{H5,a}^2}+z_a
 +\Delta_a^{\rm th}(\mu_0),
\]

and no equation derives `L^{-1}=c_L Lambda_a`, including `c_L`.  Using an
observed coupling or weak scale to solve this equation backwards would be a
fit and a logical circle.

The tempting alternatives are not physical four-dimensional clocks.  The
Pati--Salam factors are removed at the high-edge boundary scale `w`.
`Spin(5)` has no unbroken four-dimensional gauge zero mode.  The long-edge
`Q_i,L_i` mediators have no zero modes.  Their beta coefficients can audit
group arithmetic and thresholds, but cannot be inserted into a
four-dimensional exponential as though the interval and its KK tower were
absent.  In the actual five-dimensional theory `g_5^2` is itself a length;
a strong scale proportional to `1/g_5^2` is a supplied dimensional scale,
not dimensional transmutation.

No forced condensate has the required stable `Spin(5)->Spin(4)` alignment,
and the radion action contains no scale-matching theorem.  Consequently

\[
 \boxed{\text{EXIT O / 760-NO-FORCED-CLOCK-OR-SCALE-MAP}.}
\]

The finite one-loop Hosotani determinant is defined below.  It is not
numerically evaluated because Gate 760 is neither `D` nor `C`.

## 2. Frozen theory and the three RG regimes

The matter content is exactly the workplan card:

\[
 3\big[(4,2,1)+(4,1,2)\big]_{\rm 5D\ Dirac}
\]

on the short Pati--Salam edge, intended to leave the all-left chiral zero
modes

\[
 3\big[(4,2,1)+(\bar4,1,2)\big],
\]

and

\[
 Q_i=(3,4)_{1/6},\qquad L_i=(1,4)_{-1/2},
 \qquad i=1,2,3,
\]

as long-edge five-dimensional Dirac mediators with no chiral zero mode.  The
sole scalar zero mode is the complex `A_5` Higgs doublet.  The exact fermion
projectors, Hermitian bulk-mass matrices, junction mixings and boundary
kinetics remain whatever Gate 759 derives or records as independent; Gate
760 does not select convenient values.

Three RG descriptions must be separated.

1. **Below `L^{-1}`**, logarithmic four-dimensional running applies to the
   actual zero modes.
2. **At a KK threshold**, the massive states contribute spectral threshold
   functions.  A complete 4D KK-layer coefficient is only a diagnostic.
3. **Above compactification**, the local theory is a nonrenormalizable 5D
   EFT with dimensionful bulk couplings, cutoff-dependent power terms and
   boundary logarithms.  It is not governed by one constant 4D `b_0`.

This is also the dimensional origin of the two-loop Casimir form

\[
 V(L)={C_1\over L^4}+{C_2g_5^2\over L^5},
 \qquad L_*=-{5C_2g_5^2\over4C_1}.
\]

It can fix a dimensionless ratio but leaves the absolute length proportional
to the independent `g_5^2`.  The five-dimensional calculation is given by
[von Gersdorff and Hebecker](https://arxiv.org/abs/hep-th/0504002).

## 3. Exact one-loop beta arithmetic

For a simple 4D factor,

\[
 b_0={11\over3}C_2(G)
 -{2\over3}\sum_{\rm Weyl}T(R_f)
 -{1\over3}\sum_{\rm complex}T(R_s).
\]

A Dirac fermion contributes `-(4/3)T(R)`.  Spectator-representation
multiplicities are included.  For an abelian factor the gauge term vanishes
and the index is replaced by charge squared.  These conventions agree with
the general gauge-theory RG equations of
[Luo, Wang and Xiao](https://arxiv.org/abs/hep-ph/0211440).

### 3.1 Physical zero-mode theory

For the Standard Model,

\[
\begin{split}
b_{0,3}&=11-{2\over3}(6)=7,\\
b_{0,2}&={22\over3}-{2\over3}(6)-{1\over3}\left({1\over2}\right)
 ={19\over6},\\
b_{0,Y}&=-{2\over3}(10)-{1\over3}\left({1\over2}\right)
 =-{41\over6}.
\end{split}
\]

The hypercharge-neutral `N^c` fields do not contribute.  Hypercharge is not
an infrared clock; its formal one-loop Landau scale is

\[
 \Lambda_Y^{\rm Landau}=\mu_0
 e^{48\pi^2/[41g_Y^2(\mu_0)]}.
\]

### 3.2 Pati--Salam threshold proxy

Treating the intended three chiral families as a formal 4D Pati--Salam
theory gives

\[
\begin{array}{c|c|c|c}
\text{factor}&\sum_{\rm Weyl}T(R)&b_0&\text{formal scale from }w\\ \hline
SU(4)&6&32/3&w e^{-3\pi^2/[4g_4^2(w)]}\\
SU(2)_L&6&10/3&w e^{-12\pi^2/[5g_L^2(w)]}\\
SU(2)_R&6&10/3&w e^{-12\pi^2/[5g_R^2(w)]}
\end{array}
\]

One vectorlike 4D layer of the original 5D Dirac fields instead gives

\[
 (b_{0,4},b_{0,L},b_{0,R})=left({20\over3},-{2\over3},-{2\over3}\right).
\]

The difference is not an ambiguity: it demonstrates that the chiral
zero-mode coefficient cannot be continued through an infinite KK tower.
Pati--Salam is boundary-broken at `w`, so none of these formal exponentials
is reached by an unbroken 4D Pati--Salam theory.

### 3.3 Long-edge threshold proxy

Use

\[
 C_A(Spin(5))=3,\qquad T(\mathbf4)=\frac12,
 \qquad C_2(\mathbf4)=\frac54.
\]

For `N_Q` copies of `(3,4)_{1/6}` and `N_L` copies of
`(1,4)_{-1/2}`, one complete 4D Dirac layer under the bulk group has

\[
\begin{split}
b_{0,3}^{\rm layer}&=11-{8\over3}N_Q,\\
b_{0,5}^{\rm layer}&=11-{2\over3}(3N_Q+N_L),\\
b_{0,X}^{\rm layer}&=-{4\over9}N_Q-{4\over3}N_L.
\end{split}
\]

The frozen `N_Q=N_L=3` result is

\[
 (b_{0,3}^{\rm layer},b_{0,5}^{\rm layer},b_{0,X}^{\rm layer})
 =\left(3,3,-{16\over3}\right).
\]

At two loops, for Dirac fermions and no independent scalar,

\[
 b_1={34\over3}C_A^2-
 \sum_f\left({20\over3}C_A+4C_2(R_f)\right)T(R_f).
\]

The coloured `Q_i` supply nine `Spin(5)` Dirac spinors and the `L_i` supply
three.  Thus

\[
 b_{1,5}=102-12(25){1\over2}=-48.
\]

The colour proxy sees twelve Dirac fundamentals and gives

\[
 b_{1,3}=102-12\left(20+{16\over3}\right){1\over2}=-50.
\]

The formal two-loop `Spin(5)` zero would lie at
`g_*^2=-16 pi^2 b_0/b_1=pi^2`, outside a weakly controlled Banks--Zaks
regime.  It proves neither confinement nor a coset condensate.  More
decisively, full `Spin(5)` has no 4D zero-mode gauge factor in this boundary
problem.

After branching `4 -> (2,1)+(1,2)` and using `Y=T_R^3+X`, the three
vectorlike family layers make the fermion-only SM shifts

\[
 (\Delta b_{0,3},\Delta b_{0,2},\Delta b_{0,Y})
 =\left(-8,-8,-{40\over3}\right).
\]

These are not a complete above-threshold beta function: gauge and `A_5` KK
levels occur in the same region, boundary conditions split the masses, and
the exact bulk mass and mixing matrices remain independent.

## 4. Why no forced clock survives

The scale test requires more than `b_0>0`.

1. The geometry must force the gauge group and active matter.
2. It must determine the ultraviolet coupling and thresholds rather than use
   an observed coupling as input.
3. The strong vacuum must supply the required `Spin(5)/Spin(4)` order
   parameter.
4. An equation must map that scale to the interval or compositeness scale,
   including its dimensionless matching constant.

The Standard-Model factors pass only the first condition.  Their couplings
contain the six factor-resolved bulk gauge coefficients, three junction
kinetics and threshold corrections.  Colour confinement has no demonstrated
`Spin(5)/Spin(4)` order parameter.  The weak coupling is part of the EFT
defined after `L` is supplied and gives no radion equation.

The bulk `Spin(5)` factor does not improve the result.  It is the gauged
symmetry whose boundary holonomy defines the Higgs, not a separate 4D strong
theory with a global `Spin(5)` flavour symmetry.  Making it strongly coupled
introduces the cutoff scale controlled by dimensionful `g_{H5,5}^2`; it does
not prove the vacuum alignment.  Introducing hypercolour would be new
matter-and-gauge data forbidden by the no-fit protocol.

Even if a genuine `Lambda` existed, a massless Wilson/Casimir functional has

\[
 V(L,\theta)=L^{-4}F(\theta)
\]

and no finite stationary `L`.  A function

\[
 V(L,\theta)=L^{-4}{\cal F}(\theta,\Lambda L)
\]

could in principle stabilize the length, but its existence and extremum
require a calculated radion/gravity action, boundary tensions and matching
terms absent from the frozen theory.  Writing `L^{-1}=c_L Lambda` is not that
calculation.

## 5. Exact Hosotani computation, conditionally specified

Let

\[
 U(\theta)=P\exp\left(i\int_0^Ldy\,A_5\right)
 =e^{i\theta^{\hat a}T^{\hat a}}.
\]

Gauge away the constant bulk `A_5` and rotate the appropriate endpoint
projector by `U(theta)`.  For every gauge, ghost and fermion species `s`,
solve the Euclidean bulk equation at momentum `p_E`, include both endpoint
projectors, bulk mass matrices, junction kinetic/mixing matrices and the
short-edge Dirichlet-to-Neumann response, and form one coupled boundary
matrix

\[
 {\mathbb M}_s(p_E,\theta).
\]

The exact spectral function is

\[
 \rho_s(-p_E^2;\theta)=\det {\mathbb M}_s(p_E,\theta),
\]

whose continued zeros give the KK masses.  The finite holonomy-dependent
one-loop potential is

\[
 V_1(\theta)-V_1(0)=
 {1\over2}\sum_s(-1)^{F_s}n_s
 \int{d^4p_E\over(2\pi)^4}
 \log{\rho_s(-p_E^2;\theta)\over\rho_s(-p_E^2;0)}.
\]

The boundary-effective-action construction is given by
[Panico and Wulzer](https://arxiv.org/abs/hep-th/0703287).  The nonlocal
Wilson-phase finiteness and its carefully limited all-order scope are
discussed by [Hosotani](https://arxiv.org/abs/hep-ph/0607064); explicit
`SO(5) x U(1)` calculations show the sensitivity of the vacuum to fermion
and boundary data in [Hosotani](https://arxiv.org/abs/0901.2415).

The determinant must contain the charged gauge/ghost towers, three coloured
`Q_i` towers, three `L_i` towers, the high-edge boundary values through their
junction mixings, the complete neutral Majorana/charge-conjugating domain and
the kinetic Schur complement.  Once junction mixing is nonzero, the two-edge
fermion determinants cannot be factorized.

A licensed calculation would minimize `V_eff`, test the full Wilson-angle
Hessian and residual gauge group, compute the kinetic matrix

\[
 {1\over2}Z_{\hat a\hat b}(\theta)
 \partial_\mu\theta^{\hat a}\partial^\mu\theta^{\hat b},
\]

and obtain

\[
 (m_H^2)^i{}_j=(Z^{-1/2})^{i\hat a}
 {\partial^2V_{\rm eff}\over
  \partial\theta^{\hat a}\partial\theta^{\hat b}}
 (Z^{-1/2})^{\hat b}{}_j\bigg|_{\theta_*}.
\]

Gauge and fermion masses must be taken from the corresponding spectral
zeros, not imposed from textbook single-interval formulae.

The calculation remains a family of models until structure fixes `L`,
`ell_w`, six bulk gauge couplings, junction gauge kinetics and abelian
mixing, all fermion bulk-mass/kinetic matrices, all junction mixing matrices,
the fermion projectors, the Majorana matrix or discrete twist, endpoint
`F_{mu5}^2` terms, and any quantized eta/Chern--Simons branch.  Selecting
these from the observed weak, Higgs, top or neutrino data would violate the
registered gate.

## 6. Kill ledger and decision

| registered kill | result |
|---|---|
| `K760-AF` | **fires for the required clock:** ordinary `SU(3)_c` and `SU(2)_L` are AF, but no forced AF sector supplies the interval or `Spin(5)/Spin(4)` compositeness clock |
| `K760-UV` | **fires:** every formal hierarchy exponent contains an underived matched coupling |
| `K760-TH` | **fires:** bulk masses, exact parities, boundary kinetics and junction mixings leave thresholds independently variable |
| `K760-MAP` | **fires:** no theorem gives `L^{-1}=c_L Lambda` |
| `K760-VAC` | **fires:** neither a forced condensate alignment nor a parameter-independent Hosotani minimum has been obtained |
| `K760-FIT` | does not fire; no observed datum selected an input |

`K760-UV` and `K760-MAP` are separately fatal.  This is `EXIT O`, not
`EXIT R`: the frozen theory does not contain a natural but numerically
uncertain clock-to-length relation; it contains no such relation.

If Gate 759 returns `R`, `O` or `X`, its earlier failure is the first reason
the downstream electroweak computation is blocked.  Even if Gate 759 is
later upgraded to `D` or `C`, the present Gate-760 no-scale result remains.

No numerical Hosotani minimum, weak scale, Higgs mass, top mass or neutrino
mass has been computed or claimed.

## Machine-readable payload

~~~json
{"beta":{"long_dirac_layer_proxy":{"Spin5_b0":"3","Spin5_b1":"-48","SU3_b0":"3","SU3_b1":"-50","U1X_b0":"-16/3","physical_4d_running_sector":false},"long_mediator_SM_fermion_shifts":{"SU2":"-8","SU3":"-8","U1Y":"-40/3"},"pati_salam_chiral_proxy":{"SU2L":"10/3","SU2R":"10/3","SU4":"32/3","physical_below_w":false},"pati_salam_dirac_layer_proxy":{"SU2L":"-2/3","SU2R":"-2/3","SU4":"20/3"},"sm_zero_mode":{"SU2L":"19/6","SU3c":"7","U1Y":"-41/6","physical_4d_running_sector":true},"spin5_group_data":{"C2_spinor4":"5/4","CA":"3","T_spinor4":"1/2","dirac_spinors":12}},"decision":{"exit":"O","failure_mode":"760-NO-FORCED-CLOCK-OR-SCALE-MAP","hosotani_computation_licensed":false,"status":"conditional even on a D/C Gate 759, no forced clock, UV exponent, condensate alignment or scale map is derived"},"dependency":{"conditional_gate759_DC_grant_used_for_scale_audit":true,"gate758_exit":"R","gate759_pass_claimed_by_gate760":false,"gate759_required_for_downstream_computation":true,"workplan_frozen_matter_unchanged":true},"hosotani":{"canonical_Higgs_Hessian_computed":false,"coupled_spectral_determinant_defined":true,"finite_theta_subtracted_functional_defined":true,"independent_parameter_classes":["two lengths and radion/background","six bulk gauge couplings and junction gauge kinetics","fermion bulk mass and kinetic matrices","junction mixing matrices","fermion endpoint projectors","Majorana matrix or derived twist","endpoint F_mu5 kinetics","eta and Chern-Simons branches"],"numerical_minimum_computed":false,"physical_masses_predicted":false},"kills":{"K760_AF_required_clock":true,"K760_FIT":false,"K760_MAP":true,"K760_TH":true,"K760_UV":true,"K760_VAC":true,"ordinary_SM_AF_factors_exist":true},"matter":{"higgs_complex_doublets":1,"long_L_5D_Dirac":3,"long_Q_5D_Dirac":3,"long_mediator_chiral_zero_modes":0,"sm_chiral_families":3},"scale":{"five_dimensional_g5_squared_is_length":true,"forced_composite_alignment":false,"forced_physical_4d_Spin5_clock":false,"low_scale_derived":false,"map_L_inverse_equals_cLambda_derived":false,"pati_salam_survives_below_w":false,"sm_SU2_formal_transmutation":"mu0 exp[-48 pi^2/(19 g2^2(mu0))]","sm_SU3_formal_transmutation":"mu0 exp[-8 pi^2/(7 g3^2(mu0))]","uv_couplings_derived":false},"scope":{"hidden_sector_added":false,"higgs_mass_used":false,"low_scale_used":false,"matter_changed_after_beta_audit":false,"neutrino_mass_used":false,"numerical_hosotani_run":false,"top_mass_used":false}}
~~~

**VERDICT: EXIT O / 760-NO-FORCED-CLOCK-OR-SCALE-MAP.**

