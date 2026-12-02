# A usable selected classical reference and its first enclosed response benchmark

Date: 2026-09-08. Foundation step 10 follows the [off-shell inverse construction](FOUNDATION_INVERSE_2026-09-08.md). The deliverable is a compact specification of one existing classical branch, a reproducible calculation from its action to a scalar response, and a further spatial estimate. This provides a working reference without claiming that its physical inputs have been derived from metric geometry.

## 1. What can now be used

The [classical reference specification](../canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md) collects the selected S2 action, actual graph bundles and fields, dimensional conventions, source and boundary maps, finite constraints, stationary reference and remaining free parameters. It fixes the short-edge ratio to s=1 and distinguishes the accepted coefficient target from older diagnostic targets. It records which data are inherited, newly selected or still to be supplied for an application.

The [runnable workbench](../benchmarks/classical_reference/README.md) includes an exact-decimal input file, standard-library solver and result with directed arithmetic and a full omitted-tower bound. Its numerical example fixes the radion/real-messenger block. Other reference sectors retain their admitted parameters and decouple at quadratic order; the example is not a numerical fit or complete numerical specification of the entire graph model.

The benchmark is useful because the selected static radion curvature was previously known not to be a physical pole. It now has a complete classical conversion, including the messenger profile kinetics and every internal mode.

## 2. A source probes a mode of the actual coupled action

At the selected flat Einstein reference put A=3M²/2, beta=delta b, q=delta v and w=partial_b v_b at fixed unit interval coordinate. The exact real-messenger/radion quadratic forms are

\[
 \mathcal M=A\beta^2+L_0\|q\|^2,\qquad
 \mathcal K=A m_r^2\beta^2+a(q-\beta w,q-\beta w),
 \quad a(z,z)=\int_0^1(L_0^{-1}z_r^2+L_0m^2z^2)\,dr.
 \tag{1}
\]

The natural boundary condition is Neumann for z=q−beta w, not for q. The primitive Einstein messenger kinetic coefficient is L0; adding an extra profile kinetic term while retaining q would double count it. The complete source-energy matching and its endpoint contributions remain in the static Hessian. Other S2 quadratic blocks decouple at this full critical, zero-stress reference, not on an arbitrary moving background.

For cosine modes phi_n, set nu_n=m²+(n pi/L0)² and j_n=J0 phi_n(0)+J1 phi_n(1). The radius derivative has the exact coefficients

\[
 w_n={\sqrt2 L_0j_n[(n\pi)^2-(mL_0)^2]
            \over[(n\pi)^2+(mL_0)^2]^2}.
 \tag{2}
\]

Solving the dynamical messenger equation at s=omega²−|p|² gives the full scalar response denominator

\[
 D(s)=A(m_r^2-s)-L_0s\sum_{n=0}^{\infty}
                         {w_n^2\nu_n\over\nu_n-s}.
 \tag{3}
\]

The physical light mode satisfies D(s_light)=0. A weak external source to the canonical radion sqrt(A) beta has response A/D(s). Its positive spectral coefficient is

\[
 Z={A\over A+L_0\sum_nw_n^2\nu_n^2/(\nu_n-s_{light})^2}.
 \tag{4}
\]

The coefficient multiplies 1/(s_light−s); the complex-analysis residue in the opposite denominator convention is negative. For nonzero sources and m_r<m, the light pole lies below both the correctly normalized static-profile approximation and the supplied curvature parameter. The derivative identity partial s_light/partial(m_r²)=Z holds with the other block parameters fixed. It is a model response relation, not a new measured particle mass.

The [benchmark derivation](FOUNDATION_REFERENCE_BENCHMARK_2026-09-08.md) supplies the complete boundary derivation, positivity, active-mode interlacing, exact Green representation and analytic error bound for the adiabatic approximation. Equal endpoint sources leave the odd messenger modes physical but with zero radion overlap.

## 3. Enclosed numerical result and its uncertainty

The exact example input is

\[
 ML_0=1,\quad mL_0=2,\quad m_rL_0=0.6,\quad
 J_0L_0^{5/2}=J_1L_0^{5/2}=1.
 \tag{5}
\]

No absolute L0 is selected by this calculation. These inputs specify a mathematical classical reference point and do not establish ultraviolet validity or agreement with observations.

| Quantity | Enclosed output in L0 units |
|---|---|
| Supplied potential-curvature mass | 0.6 |
| Adiabatic profile mass | 0.51878838392 to 0.51878838394 |
| Full light mass | 0.514267004452 to 0.514267004465 |
| Canonical radion spectral weight Z | 0.721238276187 to 0.721238276207 |

Thus the full light mass is approximately 14.2888% below the supplied curvature mass. The adiabatic approximation overestimates it by approximately 0.879189%. The remaining canonical radion spectral weight is carried by other coupled modes.

The [solver](../benchmarks/classical_reference/radion_messenger.py) uses outward-rounded Decimal intervals. Pi is enclosed using exact rational alternating-series bounds in Machin's identity; square roots are widened by adjacent representable numbers. The [result](../benchmarks/classical_reference/radion_messenger_result.json) records a cutoff squared-mass arithmetic bracket of width less than 7.7e-23/L0², separately from the analytic tower tail. For N=1024 the final mass enclosure has width less than 1.2e-11/L0.

The proof of the tail uses |w_n|<=2L0(|J0|+|J1|)/(pi² n²), the integral bound for sum_(n>N) n^-4, the positive resolvent factor and -D'(s)>=A. No extrapolation from a finite matrix is used to enclose the infinite system. Independent NumPy finite-matrix and direct-profile quadrature checks agree with the corresponding finite formulas. They are additional diagnostics, not the source of the continuum bound.

The input and result files also contain a source-amplitude scan and several cutoffs. Each source point uses its prescribed finite static matching; it does not vary the source while falsely keeping its source-energy cancellation fixed. The two-page benchmark PDF displays this distinction and its error budget.

## 4. A concrete normalization repair in the reference specification

The reference audit checks the literal data schema and loaders rather than inferring physical units from informal names. The raw bulk mass entries are edge-length-times-mass. At the frozen s=1 reference, short entries therefore decode with 4/L0 and long entries with 1/L0. The decoded dimensional masses are then held fixed under b variation. Dividing the raw short entries by L0 would miss a factor four; dividing again by the varying b would define a different radius family.

The accepted unified quark target also differs from the original raw Card and older coloured diagnostic. The reference specification names its override and the required generator-coordinate sidecar. Older diagnostic spectra and numerical bounds are not silently imported as results for the accepted target. The radion/messenger calculation above is unaffected by this correction because those parameters were independently dimensional and explicitly supplied.

## 5. The analytical continuation and remaining work

The [spatial estimate note](FOUNDATION_REFERENCE_TAME_2026-09-08.md) develops high-low control from the already established low-order local saddle inverse. It commutes base tangential derivatives, retains the half-order natural source package, and recovers normal derivatives jointly from divergence, the pressure row and the stiffness-Gauss/scalar equations. Differentiated coefficients multiply lower total solution jets. Interpolation keeps their high norms outside the low-norm inverse constant.

The resulting estimate is in assembled spatial coefficient norms, with fixed coefficient offset four. The corresponding ordinary Robin/cross Green maps have first and second parameter estimates in that grading. Their exact compositions also control the physical projection and reduced mass maps, with a fixed low X1 input; X0 remains covered by the separate weak estimate.

The proof now retains the actual off-shell Wilson second variation, including its ordered transport integrals. Its Volterra term survives away from the stationary Wilson critical point. A direct transport equation gives the required order-zero high-low bound without assigning a smooth-kernel norm across the ordering diagonal. An independent exact matrix fixture detects the omitted term: the correct mixed Hessian is 24/125, whereas dropping the ordered term gives zero.

This is distinct from completing the nonlinear existence proof. The next transfer must express the entire coefficient tuple and its variations in the physical body variables, including eliminated Gauss potentials and time derivatives, then combine spatial and time estimates in one total-order grading. The nonlinear second derivative, common-time smallness threshold, convergence, uniqueness and dependence still require that combined proof. A finite list of high-order estimates or numerical convergence does not supply it.

## 6. Reuse and verification

The compact reference and runnable benchmark can be used now within their stated domain. A physical application must supply the remaining parameters and matching scale, choose a compatible state, and declare which outputs are tests rather than calibration inputs. This benchmark's source-to-pole relation is a concrete output of selected data; it does not remove those data.

The [finite controls](FOUNDATION_REFERENCE_2026-09-08_RESULT.json), [Wilson control](FOUNDATION_REFERENCE_WILSON_2026-09-08_RESULT.json) and [validation manifest](FOUNDATION_REFERENCE_2026-09-08_VALIDATION.json) separate algebra checks, directed numerical enclosures, written continuum estimates and artifact preservation. The [monolith build record](../paper/MONOLITH_REFERENCE_BUILD_2026-09-08.json) records source/PDF synchronization. Earlier numbered gates, proof artifacts and deposited snapshots remain historical.

Physical selection of the action and vacuum, observed matching, total interacting PQ quality, unrestricted higher-curvature dynamics and a quantum construction remain separate programme requirements.
