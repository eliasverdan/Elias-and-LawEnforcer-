# Global evolution: same-chart continuation and two exact gravitational tests

Date: 8 September 2026. New research continuation of foundation step 11. No action parameter, Card, generator, graph, historical artifact, canon or monolith is changed. All claims concern the selected leading two-derivative S2 in [the compact reference](../canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md), with its actual natural boundary equations. This note adds no numbered gate.

**Checkpoint.** [THM, conditional on the accepted local theorem] Uniform control of every mixed physical derivative, together with an interior nondegenerate fixed chart, gives smooth continuation through a finite chart time. [NEG] The supplied inverse estimate does not itself close a finite-order energy continuation bound. [THM/NEG, exact S2 subfamily] Arbitrarily small compatible homogeneous gravitational perturbations of the reference include finite-proper-time curvature singularities. [THM, exact nonzero-flux subfamily] A locally rotationally symmetric balanced colour-flux branch has an explicit solution and is future causally geodesically complete, while leaving the fixed reference metric chart. These conclusions use the same selected action; neither is nonlinear stability of an unrestricted neighborhood.

## 1. What can actually be restarted

Read dependencies in the order [current status](../canon/PROGRAMME_STATUS_2026-09-07.md), [C1–C86](../canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md), [normative contract](../canon/FOUNDATION_CONTRACT_v94.md), compact reference, and [CLOSURE](FOUNDATION_CLOSURE_2026-09-08.md) with [BODY](FOUNDATION_CLOSURE_BODY_2026-09-08.md), [INVERSE](FOUNDATION_CLOSURE_INVERSE_2026-09-08.md), [ITERATION](FOUNDATION_CLOSURE_ITERATION_2026-09-08.md). C85–C86 and ITERATION §§5–8 are the local-existence, uniqueness and compatible-dependence input. No new Nash–Moser theorem is invoked here.

[DEF] In the fixed reference Coulomb/harmonic chart write

\[
 U=(g_E,b,c,A_s,A_l,\Sigma,B,Q),\qquad
 \mathcal B_m(t)=\sum_{j+k\le m}\|\partial_t^j U(t)\|_{X^k}.
 \tag{1}
\]

Here X^k is ordinary component H^k on each compact T3×[0,1] cylinder, together with H^k on the independent base/sigma factors. Connection norms refer to the same fixed bundle atlas and reference connection. Include the reconstructed temporal connections in U, or reconstruct them by the BODY Green maps; these alternatives are equivalent for the all-grade smooth condition below with fixed gaps. Pressure is the normalized auxiliary pressure, equal to zero at a physical reduced zero. It is not additional Cauchy data. The norms are gauge-chart norms of the physical fields, not gauge-invariant curvature-only norms.

[THM, strong same-chart continuation criterion] Let a smooth constrained S2 body solution exist on [0,T), T<infinity. Assume:

1. For every integer m, sup_{t<T} B_m(t)<infinity.
2. Uniform constants 0<d<D bound b, lapse N, physical edge lengths, eigenvalues of the spatial metric relative to the reference, and the positive physical kinetic matrices between d and D. This includes boundary K_v and the sigma metric on its independent tangent range. The timelike-coordinate condition has uniform margin N²−gamma_ij shift^i shift^j≥d.
3. The solution stays a positive distance inside the established small principal-coefficient neighborhood and fixed field/sigma chart. The ordinary temporal Gauss, relative PQ and cross/adjoint-cross inverses retain uniform complementary gaps/singular-value bounds; the augmented boundary-symbol/normal-matrix margins and fixed coercive shifts remain uniform. The finite reference Gauss kernel is retained, never inverted. No endpoint/source/projector rank changes occur.
4. All solutions are expressed in the same graph, bundle, spin, endpoint reduction and gauge chart, with the fixed source/action data. Initial Einstein/Gauss constraints and the complete equation-generated corners hold; throughout (0,T) the full equations and natural rows hold.

Then the solution extends smoothly as the same physical S2 solution to [0,T+eta) for some eta>0 in that chart. This is a sufficient, deliberately strong criterion; no sharp finite index is claimed.

**Proof.** At each j,k, the condition at grade j+k+1 gives

\[
 \|\partial_t^jU(t)-\partial_t^jU(s)\|_{X^k}
 \le |t-s|\sup_{u<T}\|\partial_t^{j+1}U(u)\|_{X^k}.
 \tag{2}
\]

Thus every time jet has an X^k limit at T. Uniqueness of limits and the continuous inclusions identify a single smooth jet; Sobolev embedding on the compact cylinders and their independent boundary factors gives C-infinity convergence. Each differentiated essential/natural/constraint identity contains finitely many derivatives. Pass to the limit at a sufficiently high grade. Wilson transport is a continuous finite-interval ODE map; temporal Gauss and its differentiated natural rows are continuous on this positive fixed-gap chart by BODY. Therefore all constraints and every corner hold for the limiting Cauchy datum. No classical normal trace is taken at a merely H1 terminal Gauss rung; any fixed required trace is supplied by a higher smooth grade.

The limiting datum remains in the permitted local chart by the strict margins. Apply the accepted local theorem at t=T. All its time jets agree with the limiting old jets, because the complete reduced evolution/constraint recursion and complementary normalizations are the same. Gluing gives a smooth solution across T and preserves every natural row; uniqueness in the common gauge chart identifies any overlapping constructions. This argument does not require a uniform restart time for an arbitrary merely bounded finite-Sobolev family. QED.

An equivalent contrapositive is useful: at a finite maximal endpoint *within this admitted chart category*, either some mixed derivative bound fails or a listed chart/positivity/gap/rank condition fails. It is not a dichotomy between physical curvature singularity and existence of a new chart.

For a fixed finite Grassmann algebra, the same endpoint/gluing proof applies if (1) is imposed on every component at every retained degree, with all higher superconstraints and corners. The body criterion alone has not been used to claim uniform high-degree bounds without the relevant forced estimates. There is no infinite-Grassmann conclusion.

## 2. Why a low energy criterion has not followed

[NEG, implication from the displayed estimates] The physical linear estimate is

\[
 \|\Psi(U)f\|_{\mathbb X_m}\le C_m(T_0,\text{gaps},\|U\|_{Z_{30}})
 [\|f\|_{\mathbb Y_{m+8}}+(1+\|U\|_{Z_{m+30}})\|f\|_{\mathbb Y_8}].
 \tag{3}
\]

It is an inverse along an already supplied smooth body on a fixed slab, for zero initial jets and the full natural source package. It is not a nonlinear bound for that body's own high norms. Differentiating the nonlinear solution and inserting the result into (3) leaves high background norms; those cannot be moved into a low Gronwall constant by relabeling. The local construction also uses the finite Y87 cutoff test and finitely many compatible-lift seminorms. Its relative C-infinity neighborhood result does not state that a particular physical H30 or energy ball has a uniform lifespan. A finite-order continuation theorem may be derivable with further work, but this note does not assign it an unsupported index.

The old mixed-source concentration obstruction C49 additionally prevents deducing L2 control of C3(F) from L2 curvature energy on the four-dimensional spatial graph carrier. Boundary flux cancellation in the augmented energy requires independent sigma and sourced PQ equations. A proposed nonlinear estimate that deletes them is not an estimate for S2.

[OPEN] A useful next analytical target is a nonlinear commuted energy estimate and compatible restart construction depending on an explicitly listed finite set of physical initial norms and the chart margins. It must control temporal Gauss at the correct strong/weak rungs and all current/source boundary derivatives. An integral curvature criterion, a low-energy criterion, and a theorem transporting the gauge slice between overlapping charts are each stronger separate targets.

## 3. An exact singular family in the reference zero-flux sector

[DEF] Keep precisely the stationary internal fields of compact reference §5:

\[
 b=1,\quad c=c_*,\quad w=w_*,\quad D\Sigma=0,\quad Q=Q_1(r),
 \quad B=0,\quad\Psi=0,
 \tag{4}
\]

with zero base gauge curvature, the same fixed internal Wilson connection, rho_Lambda=0, and the exact positive endpoint sources J0,J1. Choose any epsilon>0 and the original fixed torus periods. Put

\[
 ds^2=-dt^2+\sum_{i=1}^3 (1-\epsilon t)^{2p_i}(dx^i)^2,
 \qquad p=(-1/3,2/3,2/3),\quad 0\le t<\epsilon^{-1}.
 \tag{5}
\]

[THM] This is an exact constrained full-S2 body solution in its own smooth spacetime coordinates, not a substitution-derived reduced action.

**Every retained equation.** With H_i=−epsilon p_i/(1−epsilon t), the two Kasner identities sum p_i=sum p_i²=1 give

\[
 \sum_{i<j}H_iH_j=0,\quad
 \dot H_i+(\sum_jH_j)H_i=0,\quad
 \sum_i(\dot H_i+H_i^2)=0.
 \tag{6}
\]

Thus all Einstein vacuum equations and initial Hamiltonian/momentum constraints hold. At (4), the integrated internal messenger energy and the selected counterterm/potential cancel both their value and first radius variation, independently of the base metric: all internal fields have no base derivatives. The internal messenger equation and epsilon_endpoint L0^{-1} partial_r Q=Jbar are unchanged. The scalar coefficient and Wilson/sigma variations vanish at their selected critical values. All conormal gauge currents vanish; all forbidden endpoint values remain those of the reference. The mixed B wedge C3 term has zero curvature source. Finally the Jordan radius equation's explicit M²R/2 term vanishes because R=0. This last check is essential; stationary matter by itself would not permit an arbitrary curved metric. These identities hold throughout the exact family, so all initial corners hold at every order.

At t=0 the spatial metric is the reference flat metric, and its time derivative is −2epsilon diag(p_i). In harmonic time

\[
 \tau=-\epsilon^{-1}\log(1-\epsilon t),\quad
 N=dt/d\tau=e^{-\epsilon\tau},\quad
 \gamma_{ii}=e^{-2\epsilon p_i\tau},
 \tag{7}
\]

the coordinate functions obey the wave-coordinate condition: sqrt(gamma)/N=1 and the spatial coordinates have no spatial metric dependence. Initial lapse is one and its derivative is O(epsilon). Therefore the compatible harmonic-gauge Cauchy data converge in every smooth seminorm to the stationary data as epsilon tends to zero. Spatial torus size and all action constants remain fixed.

For a diagonal Bianchi-I metric, the orthonormal curvature components give

\[
 R_{abcd}R^{abcd}=4\left[\sum_i(\dot H_i+H_i^2)^2
                     +\sum_{i<j}H_i^2H_j^2\right]
 =\frac{64\epsilon^4}{27(1-\epsilon t)^4}.
 \tag{8}
\]

This diverges at finite proper time t=epsilon^{-1}; comoving timelike curves are geodesics and reach that limit in finite proper time. No C2 extension through their endpoint can have bounded curvature. The radius, all coefficient kinetic matrices, Wilson/sigma and PQ/messenger fields remain exactly at the reference. A positive scalar block and its bounded tree potential cannot prevent this purely gravitational singularity.

[NEG, exact scope] No assertion that all sufficiently small fully compatible data near this flat compact reference have future geodesically complete S2 developments can hold. This is a homogeneous contracting-vacuum counterexample, not a claim of generic instability under every restriction on the initial expansion. Its initial extrinsic curvature has trace −epsilon. The curvature singularity occurs at tau=infinity in (7), and the solution leaves any small fixed reference metric chart earlier. Hence it neither contradicts section 1 nor supplies a finite-harmonic-coordinate-time blow-up example. The proper-time singularity is invariant; the harmonic lapse failure is a separate chart feature.

## 4. A solved nonzero-stress balanced colour-flux branch

Use exactly [NONLINEAR_CONSTRAINTS §6](FOUNDATION_NONLINEAR_CONSTRAINTS_2026-09-08.md), whose full-action embedding is rechecked here. The existing diagonal colour fields on both edges are

\[
 F=\frac{q_ea_1}{a_2a_3}dt\wedge dx^1 T_e
       +q_mdx^2\wedge dx^3T_m,
 \quad T_e=\mathrm{diag}(1,1,-2),\quad T_m=\mathrm{diag}(1,-1,0),
 \quad 6q_e^2=2q_m^2,
 \tag{9}
\]

with q_m ell2 ell3=2 pi n, n a fixed nonzero integer, and colour bundle presentation L+L^{-1}+1. This is the earlier admitted nonzero-flux sector; it is not a small zero-flux perturbation obtained by changing the topology. Hermitian component notation in (9) corresponds to the anti-Hermitian reference curvature by F_A=−iF. The actual colour normalization kappa_c is retained, including its selected embedding indices.

Tr F²=0 and Tr(F wedge F)=Tr F=0 pointwise. Thus the radius and full relative-PQ character source vanish, whereas the positive stress remains. The fixed fields (4), genuine messenger endpoint sources and sigma equations still solve their variations. The conormal curvature is zero, diagonal colour stabilizes sigma, and all Gauss/momentum constraints hold. Maxwell's equation is the exact identity sqrt(−g)F^{t1}=−q_e T_e. These checks account for the full natural boundary fluxes; none has been set to zero by deleting a boundary term from the action.

Restrict to a2=a3=a>0. Define k=H1, h=H2=H3 and

\[
 r=\rho/M^2=C/a^4,\quad C=2\kappa_c q_m^2/M^2>0.
 \tag{10}
\]

The complete independent Einstein equations and constraint are

\[
 \dot k=−r−(k+2h)k,\quad \dot h=r−(k+2h)h,\quad
 2kh+h^2=r,\quad \dot r=−4hr.
 \tag{11}
\]

The constraint derivative is −2(k+2h) times the constraint residual, so it is preserved. On h>0, eliminate k and use dot a=ah:

\[
 \dot h=(r−3h^2)/2,\quad
 \frac{d}{da}(a^3h^2)=C/a^2,\quad
 h^2=(Da−C)/a^4,
 \tag{12}
\]

where D>0 is the integration constant fixed by initial data. Integration of d log a1/da=k/(ah) gives a1=A sqrt(Da−C)/a, A>0. Consequently an explicit parametrization of the entire branch is

\[
 x>0,\quad a=(x^2+C)/D,\quad a_1=ADx/(x^2+C),\quad
 t=t_h+\frac{2}{D^2}(x^3/3+Cx).
 \tag{13}
\]

C is fixed by the actual quantized flux and action constants; A,D are initial-data integration constants, not new action coefficients. Initial equal rates k=h occur at x²=C/3 and immediately evolve anisotropically. Every positive x is regular, dt/dx>0 and t tends to infinity with x. Thus all fields define a smooth full-S2 solution for every future proper time after any chosen x0>0, by direct construction beyond the small reference chart.

[THM, future causal geodesic completeness in this family] From (13), a1 is asymptotic to a positive constant times t^{-1/3}, while a is asymptotic to a positive constant times t^{2/3}. Along a metric geodesic the three translation momenta P_i=a_i² dx^i/dlambda are conserved. For timelike normalization delta=1 and null delta=0,

\[
 \frac{d\lambda}{dt}=\left(\delta+P_1^2/a_1^2
                          +(P_2^2+P_3^2)/a^2\right)^{-1/2}.
 \tag{14}
\]

For each nonzero null or timelike geodesic, the quantity in parentheses is at most K t^{2/3} for large t. Hence d lambda/dt≥K^{-1/2}t^{-1/3}, whose integral diverges. Finite-time metric coefficients are regular on the compact torus, so no causal geodesic terminates at finite t either. This proves future causal geodesic completeness directly, with no noncompact dispersive theorem.

It does not prove stability of this branch, decay of unrestricted perturbations, or attraction to an isotropic vacuum. Physical size along x1 shrinks at infinite proper time; the chart and lapse bounds of section 1 need not stay uniform globally. Compact zero modes and quantized flux were retained in (10)–(14), not removed by an inverse.

**A useful negative control at the other end.** As x tends to zero, a tends to C/D but a1 tends to zero and k diverges. Nevertheless direct curvature computation gives

\[
 R_{abcd}R^{abcd}
 =\frac{4D^8(5C^2−6Cx^2+3x^4)}{(C+x^2)^8}
 \longrightarrow 20D^8/C^6<\infty.
 \tag{15}
\]

This is a finite-past degeneration of this compact spatial foliation, not the invariant curvature blow-up of (8). Deciding an extension with the compact identifications, a globally hyperbolic Cauchy surface, the colour bundle and the same admissible gauges needs an actual transition/extension construction. Focusing or divergence of k alone does not settle it. This note makes no such extension claim.

## 5. Evidence, inputs and next falsifiable work

The derivations in §§1,3,4 are written continuum arguments. [The reproducible SymPy checker](RESEARCH_GLOBAL_2026-09-08_CHECKS.py) differentiates the explicit formulas and records [exact finite results](RESEARCH_GLOBAL_2026-09-08_RESULT.json): 18 positive identities and three expected negative controls. It checks Ricci/constraint equations, constraint propagation, both Kretschmann formulas and their relevant limits. The successful runtime was Python 3.11 at `<home>/AppData/Local/Microsoft/WindowsApps/PythonSoftwareFoundation.Python.3.11_qbz5n2kfra8p0/python.exe`, with SymPy 1.14.0. Run that executable on the checker from the workspace; other installed Python versions need not contain SymPy. [Independent root review](RESEARCH_REVIEW_2026-09-08_ROOT_GLOBAL.md) accepted these stated scopes without a material correction. These symbolic checks have no floating-point error; they do not discretize the general PDE, prove a chart-transition theorem, or certify nonlinear stability. No external specialized existence/singularity theorem is used: the continuation argument uses the accepted local S2 theorem and the two families are verified directly.

| Result | Input change | Calculable or falsifiable consequence | Remaining obstruction |
|---|---|---|---|
| Strong continuation criterion [THM] | No action input; explicit all-grade and margin hypotheses | Finite chart-time endpoint cannot occur while all listed conditions hold | Finite-order physical bound and quantitative compatible restart |
| Contracting Kasner [THM/NEG] | Homogeneous gravitational initial data, arbitrarily small epsilon; same zero-flux reference sector | Exact invariant singularity at proper time 1/epsilon | Expansion-restricted stability remains separate |
| Balanced LRS branch [THM] | Existing quantized nonzero colour flux sector; A,D initial data | Exact nonzero-stress, future causally complete S2 solution | Non-LRS/non-Abelian/inhomogeneous perturbations and gauge atlas |
| Past pancake [NEG/OPEN] | No further input | Divergent extrinsic curvature does not imply divergent curvature invariant | Compact/bundle-compatible extension theorem |

A smallest next bounded test within the flux family is to linearize the full constrained homogeneous Bianchi-I system against H2−H3: exactly d(H2−H3)/dt=−(H1+H2+H3)(H2−H3), so its product with volume is conserved. Along (13), the volume is A x(x²+C)/D, asymptotic to a constant times t. The *linear transverse shear difference* therefore decays as t^{-1}; the mean expansion also decays as t^{-1}, so its relative size need not decay. This defeats an inference of isotropization from decay of the dimensional shear alone. Nonlinear orbital stability requires following the changed volume and the remaining coupled modes, and is not asserted here.

