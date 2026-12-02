# Independent review of the branched far-cap result

9 September 2026. Reviewed the main report, DOMAIN, FERMIONS and GAUGE notes; original and supplemental registrations; MODEL, RESULT and VALIDATION files; and both preserved gauge-check scripts/results. This is an analytic and saved-artifact review, with read-only count/hash checks. The scientific suites were not rerun.

**Verdict: pass within the stated scope; no blocking error found.** The construction gives a valid classical graph domain and derived gauge/fermion responses. The finite scan finds no broken lowest point, while the independent analytic theorem proves a nonempty symmetric-vacuum region for every finite N. These statements do not amount to an all-length exclusion theorem or a completed physical vacuum. The main report keeps that distinction.

## Domain, determinant and counting

The signed Green form is correctly written in physical (L,R) traces before the Euclidean transfer rephasing. Selected-source continuity and the complementary signed flux sum cancel it exactly and impose a maximal isotropic trace subspace. Positive canonical edge norms, the leaf conditions and the common G root identification give the stated self-adjoint graph realization. It deliberately differs from transparent serial H propagation. Weighted transmission alpha remains another allowed domain; choosing alpha=1 is the stated Kirchhoff axiom, not a consequence of G or branch permutations.

The full (4N+2)-amplitude fermion matrix retains the independent branch sources and complementary traces. Eliminating its branch blocks produces cosh^(2N)(p delta) times the reduced determinant and the complete residual factor cosh^(2N-2)(p delta). The N=1 entire-interval identity checks exactly. The N-1 orthogonal branch combinations supply real angle-independent half-integer towers; their caps cancel only at fixed input in an angular ratio. They are neither discarded states nor a reason to multiply the angular logarithm by N. The inherited three-family count remains 24 angular pair factors, with their full coupled spectrum inside the characteristic.

The gauge form on 21 short, 12 root and 12N leaf coordinates yields the leaf cap a^(12N) and the root load N rho p tanh(p delta). The stated F_W and F_Z follow from the inherited endpoint overlap, with the 8/5 factor requiring the common trace. The index-eight degree-zero/degree-one pairing and real 3/2 relative weight remain valid. The trees add massive modes but no additional Wilson zero modes. Gauge propagation has changed at tree level; no loop threshold is being inserted into an unrelated tree kernel.

## Exact small-branch theorem

I checked the full inequality independently. With u=pT and N delta/T<=1/16, z<=u/16. On [0,1], the fermion endpoint-derivative integrand is bounded below by (15/17)u^3 sech^2(u), whose integral is at least 15/[68 cosh^2(1)]. A negative contribution requires u>16 and is bounded in magnitude by u^3 csch^2(u). Integrating its exponential bound gives the stated polynomial times exp(-32)/(1-exp(-32))^2. The elementary rational relaxation is also correct:

\[
I>\frac{15}{272}-\frac1{65536}
=\frac{61423}{1114112}>0.
\]

Thus V_F'(1)<0. Convexity in x makes V_F strictly decreasing throughout [0,1]. The actual branched gauge contribution is nonnegative relative to its equal endpoint values, so pi is the strict global angular minimum for 0<delta/T<=1/(16N). This is a sufficient region, not a sharp phase boundary. For N>=2 it coexists with a high-momentum reflection-sign change and therefore directly disproves the inference that such a change alone forces breaking. The proof does not exclude every higher-energy local extremum of the total potential outside, or even merely from its global comparison inside, that region.

## Numerical evidence and provenance

The saved scan contains the registered **35 grid cases and 18 endpoint-balance/neighbor diagnostics**. None has an interior lowest point among the detected stationary points and endpoints. The six midpoint splits and equal-endpoint ratios in the main table agree with the saved records. At each refined balance the detected interior stationary point is a maximum and both endpoints have positive angular curvature. For N=2 the reported theta=1.5911674772 and energy=0.0095660366 agree with the saved maximum.

The supplemental VALIDATION result has **126/126 passing assertions**, including **72 complete fermion matrix anchors**. Its maximum absolute fermion log-determinant error is 1.7763568394e-15. The positive spectral sum is checked with a bounded positive remainder, not mistaken for an exact finite-pole truncation. Independent adaptive energy/slope comparisons have maximum discrepancy 5.1299242632e-14 and no recorded integration warnings. The six balance-length/order comparisons agree. Corrected case-count labels match the actual loop dimensions; the main report discloses that labeling correction.

Gauge evidence is recorded separately, rather than added ambiguously to the 126 assertions. The preserved singular-named GAUGE_CHECK script/result has **36 comparisons**, with maximum full-ratio error 5.7163163092e-12 and leaf-cap identity error 1.9184653866e-11. The separately registered plural-named GAUGE_CHECKS script/result has **54 comparisons**, with maximum full-ratio error 9.2157392828e-12, reduced-ratio error 4.2490455598e-12 and absolute leaf-cap identity error 3.7999825508e-11. The checked full matrices are positive definite. Direct comparison confirms both gauge results' recorded watched-input and source hashes match the present files.

The registered stationary search uses a finite mesh and brackets detected sign changes. It is not an interval certificate of every stationary point at every input. The main report appropriately describes a negative finite search and relies on the separate analytic bound for its continuous claim.

## Conditional relations and physical interpretation

The small-angle relations follow from the full pole expansions with k=N delta:

\[
m_f^2=\frac{\theta^2}{4(T+k)^2}+O(\theta^4),\qquad
m_W^2=\frac{\theta^2}{2T(T+k)}+O(\theta^4),\qquad
\frac{m_f^2}{m_W^2}\longrightarrow\frac{T}{2(T+k)}.
\]

They agree with the inherited gauge normalization g_W^(-2)=rho(T+k) and f_theta squared=2rho/T. These are conditional leading classical spectral relations near alignment. No broken vacuum has been established at which to evaluate them, the free ratio k/T remains, and universal families are not realistic flavour. In k M_0=N pi/2, M_0 denotes a pole of the eliminated branch Green function; the coupled symmetric physical masses require the full characteristic. The report explicitly distinguishes those poles from final mass eigenvalues.

Finally, varying delta or N requires restoring the absolute cap energies and specifying renormalized local vacuum terms. The allowed branch density N epsilon_5,G delta shifts the length force, while vertex and leaf tensions enter topology comparisons. A subtraction setting those terms to zero is a matching condition. The graph does not derive N, delta/T, unit transmission, the absence of additional G-local terms or a stabilized metric. Its local anomaly test and positive Gaussian domain are not a proof of a regulator-independent interacting quantum completion. These limits are retained in the final report; no unsupported observable prediction or radiative-closure claim is promoted.
