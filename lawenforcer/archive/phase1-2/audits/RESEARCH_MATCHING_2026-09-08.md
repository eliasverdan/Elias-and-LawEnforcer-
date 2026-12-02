# Inverse matching and observable degeneracies of the selected S2 reference

8 September 2026. New research continuation; no new numbered gate. Read with [the fixed action and domain](../canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md), [the full-tower proof](FOUNDATION_REFERENCE_BENCHMARK_2026-09-08.md), and [selection audit](RESEARCH_SELECTION_2026-09-08.md).

**[THM/COND]** In the equal, positive endpoint-source subclass, with L0, m and M independently supplied and a specified canonical radion probe, the light pole and its spectral weight uniquely determine J squared and the bare radion curvature squared. An exact inverse, a feasibility region and full-tower enclosures are below. **[NEG]** Those two observations do not identify the positive unequal-source S2 family or its already free barrier coefficient. We exhibit the continuous degeneracy, a response that distinguishes it, and a normalized quartic vertex invisible to all tree two-point data. This is synthetic inverse matching, not an observed-vacuum fit.

## 1. Input and calibration registration

The [registration](../benchmarks/classical_reference/matching_registration_2026-09-08.json) was written before the new inverse calculation. It fixes the two calibration quantities and two off-pole response holdouts. The calibration intervals are the previously frozen [benchmark result](../benchmarks/classical_reference/radion_messenger_result.json), not newly selected or experimental measurements. They were generated from M L0=1, m L0=2, mr L0=0.6 and J0 L0^(5/2)=J1 L0^(5/2)=1. Recovery of these inputs is a consistency test; it is not evidence for the model in Nature.

| Input class | Datum | Role and missing measurement |
|---|---|---|
| Supplied coefficient target | Exact Card, generator forms, accepted unfitted quark overrides; 312 real coordinates | Selects c*, source maps and sigma metric; no measured flavour calibration has been performed |
| Fixed conditional sector data | L0, M, m; positive aligned equal sources; trivial relative holonomy | Define the inversion class; physical units and gravitational/probe normalization require independent calibration |
| Synthetic calibration | s_light and canonical radion spectral weight Z_light | Determine J squared and mr squared only in that subclass |
| Predeclared holdouts | G_sigma,sigma at Euclidean squared momenta 1/L0² and 4/L0² | Conditional model tests after calibration; not data in this session |
| Nuisance parameters invisible here | M_F, m_C, kappa, w*, g5P, Lambda_B and most Card coordinates | Require coefficient, gauge/Wilson, phase-sector or higher-point observations; no inferred numbers |
| Vacuum/gravity | rho_Lambda=0 and three finite source-energy subtraction constants | Supplied flat-reference matching; not a measured cosmological-constant calculation |
| Quantum | Regulator, finite counterterms and scale dependence | Not part of the tree inversion; quantum corrections remain unbounded here |

**[AX]** A canonical radion probe means an independently normalized external source j_sigma coupled to sigma=sqrt(A) beta, A=3M²/2, at linear order. A pole residue becomes a measurement only after identifying and calibrating such a probe coupling. The existing action has not supplied an observed experimental radion source. Rescaling an unknown probe coupling would add an identifiability degeneracy. No current primary experimental numbers are inserted, so there is no empirical uncertainty, scale conversion, collider exclusion or observed mass identification to report. A dimensionless calculation cannot test dimensional experimental bounds while L0 is unspecified.

## 2. Coupled stationary equations, including gravity and endpoint rows

**[DEF]** Work at classical tree order in exactly S2. The metric is the four-dimensional Einstein metric g_E=b g_J; only g_J and b are gravitational variables. Keep the whole messenger Q, full gauge connections, sigma and all coefficient fields. No graph determinant, profile-induced kinetic term or second Higgs/axion field is appended.

On a base-independent branch with vanishing base field strengths and odd body, choose real aligned endpoint sources. If alpha denotes relative PQ holonomy, static minimization of the retained messenger gives

\[
 E_Q(b,\alpha)=-\frac{(J_0^2+J_1^2)\coth(mL_0b)
                  +2J_0J_1\cos\alpha\,\operatorname{csch}(mL_0b)}m,
 \qquad U_{\rm stat}=b^{-2}[V_J(b,c,w)+E_Q(b,\alpha)].                 \tag{1}
\]

Equation (1) is an on-shell *static evaluation*, not a second term in the primitive action. The primitive equations are D_r²Q=(m L0 b)²Q and

\[
 \epsilon (L_0b)^{-1}D_rQ|_a=\overline J_a,
 \quad B_\mu|_a=0,\quad
 P_{\rm allow}(g_{5,e}^{-2}n_MF_e^{M\mu}-j_\partial^\mu)=0,
 \quad y+B_Fx=iKs^\mu D_\mu x+\tfrac i2D_\mu(Ks^\mu)x.              \tag{2}
\]

The actual sigma variation and distributed Wilson variation, and both variations of B wedge C3, remain equations. In this branch their terms vanish because omega=0, F_base=0, odd body=0 and V_w=0. No independent Wilson-coordinate Euler equation is imposed in addition to variation of its underlying connection. V_w=0 suffices to set the distributed transport current and sigma variation to zero. No extra Neumann restriction is imposed on B_r. Real Q and alpha=0 set the scalar phase current and relative PQ force to zero. The derivative of (1) in alpha is positive times sin(alpha), with positive alpha curvature at zero; other alpha stationary points must be assessed separately.

For constant scalar variables and a maximally symmetric base, the remaining coupled equations are

\[
 \partial_b U_{\rm stat}=0,\quad \partial_{c^A}U_{\rm stat}=0,
 \quad V_w=0,\quad \partial_\alpha U_{\rm stat}=0,
 \qquad M^2G^E_{\mu\nu}=-U_{\rm stat}g^E_{\mu\nu},
 \quad R_E=4U_{\rm stat}/M^2.                                    \tag{3}
\]

The compact stationary reference is the flat member U_stat=0, with b=1, c=c*, w=w*, alpha=0 and

\[
 Q_*(r)=\frac{J_0\cosh[mL_0(1-r)]+J_1\cosh(mL_0r)}{m\sinh(mL_0)}. \tag{4}
\]

The declared source counterterm is precisely minus the second Taylor polynomial of E_Q(b,0) at b=1. Hence the total radius value and tadpole vanish and the static radial curvature is A mr². At c* the selector gives its chosen positive Hessian, and at w* the Wilson selector is critical. Formulae (2)-(4) verify the primitive sourced boundary problem and integrated Einstein equations, not unrestricted five-dimensional Einstein equations. The latter would impose additional pointwise profile-stress equations absent from S2.

**[COND]** Static positivity of the real amplitude/radius block follows from the full square-completed form below. This does not prove a global vacuum or strict positivity of every gauge coordinate. Competing coefficient minima, massless modes and other scalar sectors retain their own conditions. Changing the parameters below changes their prescribed source counterterm by the *same matching rule*, explicitly; at each point all calculations use one action with its own fixed parameters, not a momentum-dependent retuning.

## 3. Exact inverse theorem and sensitivity

Write beta=delta b, q=delta(sqrt(2)Q), w=partial_b(sqrt(2)Q_b)|_1 and z=q-beta w. The unchanged natural row is z_r=0, the kinetic norm is A beta²+L0||q||² and stiffness is

\[
 A m_r^2\beta^2+\int_0^1[L_0^{-1}z_r^2+L_0m^2z^2]dr.              \tag{5}
\]

The cosine modes have nu_n=m²+(n pi/L0)². In the equal-source class w_n=J h_n, with h_n given by the prior proof, including the constant mode and every even mode. Odd modes remain physical with zero radion overlap. Define

\[
 H(s)=\frac{L_0}{A}\sum_n\frac{h_n^2\nu_n}{\nu_n-s},\qquad
 K(s)=\frac{L_0}{A}\sum_n\frac{h_n^2\nu_n^2}{(\nu_n-s)^2}
       =H(s)+sH'(s).                                             \tag{6}
\]

H,K are positive for 0<s<m². The exact response denominator and source norm give

\[
 D(s)/A=m_r^2-s[1+J^2H(s)],\quad Z=[1+J^2K(s)]^{-1}.
\]

Consequently

\[
 \boxed{J^2=\frac{Z^{-1}-1}{K(s)},\qquad
 m_r^2=s\left[1+(Z^{-1}-1)\frac{H(s)}{K(s)}\right].}              \tag{7}
\]

**Proof [THM/COND].** The prior form-domain proof gives the complete response and positivity, with no Neumann-domain application to w itself. Substituting the second equation into the first gives (7). Conversely each admissible (s,Z) produces a positive source and a positive mr²; D'(s)<0 ensures the reconstructed root below m² is the unique light root. In the specifically declared mr<m subclass, the exact image is

\[
 0<s<m^2,\qquad
 \left[1+(m^2/s-1)K(s)/H(s)\right]^{-1}<Z<1.                    \tag{8}
\]

The endpoint Z=1 corresponds to vanishing sources, outside the positive-source subclass. This is a conditional parameter exclusion if actual calibrated response measurements violate (8); it is not an experimental exclusion already performed.

The inverse is locally nonsingular. In coordinates (mr²,J²) versus (s,Z),

\[
 \det\frac{\partial(m_r^2,J^2)}{\partial(s,Z)}=-\frac1{Z^3K(s)}\ne0,
 \quad \partial_Z J^2=-\frac1{Z^2K},\quad
 \partial_sJ^2=-J^2K'/K,\quad
 \partial_{m_r^2}s=Z,\quad\partial_{J^2}s=-ZsH.                  \tag{9}
\]

These follow by differentiating (7) and using K=H+sH'. They separate intrinsic conditioning from the computational tail error. Relative inference of a very small source remains poorly conditioned when Z approaches one. If m or probe normalization is unknown, (7) is a family of inversions, not identification of those additional inputs.

## 4. Full-tower numerical result and error budget

The [standard-library workbench](../benchmarks/classical_reference/matching_workbench.py) imports the old interval primitives without editing or rerunning its result writer. It reads the frozen calibration intervals, uses 72-digit directed arithmetic and the existing directed pi enclosure, and writes [new results](../benchmarks/classical_reference/matching_result_2026-09-08.json). At cutoff N=1024 the conservative tail for either parity is

\[
 \sum_{n>N}h_n^2\le\frac{16}{3\pi^4N^3}
\]

in L0 units. For s in a calibration interval below m², multiply this by (L0/A)/(1-s_upper/nu_next) for H, and by its squared denominator factor for K. At negative s both factors are at most one. Positive interval terms therefore enclose the entire omitted tower. Inverse and response errors are propagated outward, including the old pole/weight calibration uncertainty. Ignoring their correlation only enlarges the intervals.

Rounded outward for display:

| Conditional quantity | Enclosure |
|---|---|
| J L0^(5/2) | [0.99999999995278, 1.00000000004722] |
| mr L0 | [0.59999999997834, 0.60000000001502] |
| G_sigma,sigma(-L0^-2)/L0², held out | [0.61318347525876, 0.61318347530733] |
| G_sigma,sigma(-4L0^-2)/L0², held out | [0.19831924370481, 0.19831924371697] |

The held-out responses agree with independent forward substitution of the old known mr,J within these enclosures. They remain the same synthetic theory, using a shared kernel; they are not an independent dataset or an independent analytic derivation. Eleven executable controls verify positivity, inverse containment, conditional feasibility and the displayed response separation. The continuum proof of the kernels and tail is separate from these finite checks. There is no error allowance for loops, omitted operators, empirical inputs or unidentified probe couplings.

## 5. Continuous nonidentifiability without equal sources

Let J+=(J0+J1)/2, J-=(J0-J1)/2. Positive aligned sources mean |J-|<J+. Even w_n depend on J+; odd w_n depend on J-. Define (H+,K+) and (H-,K-) by (6) on their respective parity sequences, normalized per unit J±. For any 0<=r<1 set

\[
 J_+^2=\frac{Z^{-1}-1}{K_++rK_-},\quad J_-^2=rJ_+^2,
 \quad m_r^2=s(1+J_+^2H_++J_-^2H_-).                            \tag{10}
\]

**[NEG, exact]** Equation (10) has exactly the same (s,Z) throughout every part satisfying the positive light-branch conditions. This is a continuous degeneracy within the selected S2 parameter family, not a field redefinition. Source exchange gives a further discrete ambiguity in this block. The full model need not identify its two distinct endpoints under exchange.

At r=0.81, the certified family gives approximately J0 L0^(5/2)=1.8773236507, J1 L0^(5/2)=0.0988065079 and mr²L0²=0.3601169063, while preserving the light pole and weight exactly by (10). Its held-out G(-L0^-2)/L0² lies in [0.61242837299494,0.61242837306520], disjoint from the equal-source interval. This extra response can distinguish these displayed candidates. No global uniqueness from adding one response is asserted; it needs a separate inverse analysis. All tower states are retained, including previously dark odd modes which now acquire overlap.

## 6. A normalized vertex which the two-point function cannot determine

The S2 reference already contains an independently supplied positive t=Lambda_B^4. Its Einstein-frame term is U_B=t(b-1)^4/b^4. At b=1 its first nonzero jet is fourth order. For any coupled normal mode phi_i,

\[
 \beta=\frac{\phi_i}{\sqrt{N_i}}+\text{other modes},\qquad
 N_i=A/Z_i,\qquad
 \boxed{\frac{\partial\lambda_{iiii}}{\partial t}
        =\frac{24}{N_i^2}=\frac{24Z_i^2}{A^2}>0.}                \tag{11}
\]

Here U contains lambda_iiii phi_i^4/4!. Because this parameter changes no first, second or third jet, it changes no tree propagator or cubic exchange vertex. Thus the difference in the normalized connected tree four-point function is exactly the new contact vertex; no compensation by the unchanged exchanges occurs. This is a vertex/response statement. Compact T3 gravity does not by itself supply an asymptotic scattering matrix. In L0 units the computed light-vertex sensitivity is

\[
 \partial\lambda_{llll}/\partial(tL_0^4)
 \in[5.54863627774314,5.54863627803529].                           \tag{12}
\]

Positive t values maintain the selected source-collapse barrier while producing distinct interactions invisible to the entire tree quadratic spectrum. This demonstrates a missing matching datum in the *existing* action, without adding a field or operator. The broader invariant-potential deformations in the selection audit can additionally preserve all low reference jets while creating deeper vacua; quadratic calibration therefore selects neither the global nor the observed vacuum.

## 7. Dependencies and next falsifiable step

**Removed inputs:** within the declared equal-source two-unknown subclass, mr and J can be replaced by two calibrated response observables. This is a change from bare-parameter inputs to measured inputs, not a geometric prediction. **Added inputs:** none to the physical S2 calculation; source equality, fixed m,M,L0 and an ideal normalized probe are explicit conditional premises. The synthetic registration adds no empirical data.

**Calculable:** the inverse, feasibility region, full-tower response holdouts and light quartic sensitivity. **Still independent:** absolute scale, source asymmetry unless measured, barrier and higher interactions, Card target, other sectors, quantum finite matching and vacuum selection. The next concrete matching test is a jointly specified physical probe and independent mass/normalization measurements, followed by a third response or second pole to test source equality, and a higher-point measurement to determine t. No candidate observed particle can yet be assigned to this scalar without those inputs and the remaining coupled spectrum/phenomenology calculation.
