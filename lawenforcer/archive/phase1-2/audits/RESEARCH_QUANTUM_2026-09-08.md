# Quantum definition, an actual mixed one-loop calculation, and a microscopic obstruction

Date: 2026-09-08. New research note for the selected s=1, alpha=1 S2 model. No old Card, coefficient target, classical action, graph topology, domain, numbered gate or monolith is changed. Review status: written derivations and controls supplied for independent review; not a full interacting EFT construction.

**Checkpoint.** [THM, conditional on the stated Gaussian prescription] The complete radion/real-messenger quadratic block has an exact relative one-loop determinant on the reference compact T3. Its source-boundary mixing produces an explicitly computable linear ultraviolet divergence in addition to quadratic/logarithmic ones. A second derivative with respect to the supplied static curvature t=m_r^2 gives a finite, strictly positive compact-space loop response. [NEG] The real-positive-metric Euclidean Boltzmann candidate below fails its conformal convergence test on the same fields. [COND] A total PQ-force inequality quantifies the additional UV information needed. These results remove no physical input and do not identify the reference with the observed vacuum.

## 1. Starting point, quantum order and common domain

Read with [the reference](../canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md), [the closure](FOUNDATION_CLOSURE_2026-09-08.md), its BODY/INVERSE/ITERATION companions, [the graph action](FOUNDATION_ACTION_GRAPH_2026-09-07.md), [gravity](FOUNDATION_ACTION_GRAVITY_2026-09-07.md), [variation](FOUNDATION_ACTION_VARIATION_2026-09-07.md), and [prior quantum/PQ limits](COMMON_ACTION_UV_PASS_RESULTS_2026-09-07.md). The local smooth theorem remains classical and fixed-chart. Its compatible finite-Grassmann data are not an integration measure over physical fermions.

[DEF] Quantum calculation here means the O(hbar) Gaussian effective-action contribution of one decoupled Hessian block of the actual interacting S2 action at its specified stationary reference. It includes the canonical radion, hence its scalar/gravity mixing, but no graviton loop and no other-sector loop. Einstein-frame metric is external and flat during this calculation. An analytic continuation of this stationary Gaussian to R_tau times the same T3 defines its Euclidean vacuum prescription; it is not a claimed Wick rotation of every nonlinear gravitational background. Torus periods P_i remain arbitrary until the numerical example chooses P_i=2 pi L0. No R3 dispersion estimate or decompactification is used.

The real-amplitude block decouples at quadratic order at b=1,c=c_*, aligned real messenger and zero fermionic body, for the reasons proved in [the full-tower benchmark, section 1](FOUNDATION_REFERENCE_BENCHMARK_2026-09-08.md). Let A=3M^2/2, L=L0, t=m_r^2, w=partial_b v_b|_1 and z=q-beta w. Its kinetic and stiffness forms are

    M = A beta^2 + L ||q||^2,
    K = A t beta^2 + L <z,H_N z>,
    H_N = -L^-2 partial_r^2 + m^2.

The last pairing is a quadratic form. Form domain is R x H1(I), and the associated strong row is z_r=0 at both endpoints. In particular q_r=beta w_r and w_r(0)=-sqrt(2)L J0, w_r(1)=sqrt(2)L J1. Neither w nor q is generally in the homogeneous Neumann domain. Use the trace-compatible form before taking limits. Integrating a separately substituted profile and also integrating q would double count; that is not done here.

[AX, limited Gaussian convention] Use the positive canonical measure for this block, induced by M, and a single base-momentum damping exp(-p^2/Lambda^2) for its relative determinant, with the entire graph tower taken first via its convergent form Schur complement. This defines a legitimate regulator for the stated block and its comparison, not a Ward-preserving common regulator for all coupled fields. The comparison is a subtraction determinant on the same augmented form space: an unmixed canonical radion of t and the Neumann z tower. It adds no field and does not change S2. Its choice is explicit finite matching data.

## 2. Completed mixed one-loop calculation

Use phi_0=1, phi_n=sqrt(2)cos(n pi r), nu_n=m^2+(n pi/L)^2 and j_n=J0 phi_n(0)+J1 phi_n(1). At fixed dimensional parameters,

    w_n = sqrt(2)L j_n [(n pi)^2-(mL)^2]/[(n pi)^2+(mL)^2]^2.

Thus sum nu_n w_n^2 is finite although H_N w is not an ordinary Neumann-domain L2 vector. Write p^2=p0^2+sum_i(2 pi k_i/P_i)^2. Finite form-Galerkin determinants, followed by the locally uniform convergent limit, give

    S(p^2) = p^2+t + (L/A)p^2 sum_n nu_n w_n^2/(p^2+nu_n),              (1)
    Delta V_Lambda = (1/(2 V3)) sum_(k in Z3) integral dp0/(2 pi)
             exp(-p^2/Lambda^2) log[S(p^2)/(p^2+t)].                  (2)

Here V3=product P_i. The canonical normalization cancels between the two determinants. The triangular q=z+beta w change has unit Jacobian at every finite stage; its constant kinetic determinant is retained, not multiplied by an extra profile kinetic determinant. Equation (1) is D(-p^2)/A from the actual secular problem. It retains every tower state, including modes of zero radion overlap, whose comparison determinants cancel. The physical zero spatial momentum is retained and is infrared finite because t,m>0.

There is a useful explicit demonstration of why the natural boundary row affects ultraviolet matching. Set a=m^2 and

    R(s)=sum_n j_n^2/(nu_n-s)
        =L/sqrt(a-s) [(J0^2+J1^2)coth(L sqrt(a-s))
                       +2 J0 J1 csch(L sqrt(a-s))].

Let R0=R(0), R1=R'(0), R2=R''(0). Exact partial fractions give, for P=p^2>0,

    E = sum_n nu_n w_n^2 = (2/L^2)(R0-4a R1+2a^2 R2),
    W(P) = sum_n nu_n^2 w_n^2/(nu_n+P)
         = (2/L^2)[(1+2a/P)^2 R(-P)
                    +(-4a/P-4a^2/P^2)R0+(4a^2/P)R1],
    S(P)=P+t+(L/A)E-(L/A)W(P).                                     (3)

R(-p^2)=L(J0^2+J1^2)/p+O(p^-3), with endpoint cross terms exponentially small at high p. Define

    c=(L/A)E,
    d=2(J0^2+J1^2)/A,
    e=8a(R0-a R1)/(A L).

Then

    S(p^2)=p^2+t+c-d/p+e/p^2+O(p^-3),
    log[S/(p^2+t)] = c/p^2-d/p^3
                      +(e-ct-c^2/2)/p^4+O(p^-5).                  (4)

Dimensions are [c]=2, [d]=3, [e]=4. The d term is nonzero for the actual positive endpoint sources. It is missed if w is falsely put in the Neumann operator domain and a divergent moment sum is replaced by a finite moment expansion.

For the smooth Gaussian base cutoff the zero-image ultraviolet contribution is

    Delta V_Lambda,div = 1/(16 pi^2) [c Lambda^2/2
                 -d sqrt(pi) Lambda/2
                 +(e-ct-c^2/2) log(Lambda/mu)].                     (5)

An infrared smooth partition is understood when the asymptotic terms are subtracted. Compact-space nonzero Poisson images do not alter these ultraviolet coefficients: the infrared-partitioned symbol has arbitrarily integrable high derivatives, so its nonzero-image Fourier integrals admit repeated integration by parts, uniformly as the cutoff is removed. The physical finite-volume part is kept in (2). A sharp cutoff changes the displayed power-divergence convention; these are matching terms, not invariant predictions. Equation (5) is a counterterm calculation on a constant background, not a derivation of the full off-shell covariant counterterm functions. Its negative is required in this subtraction scheme. Zero classical finite coefficients at mu*=L^-1 do not remove it.

At fixed A,L,w,nu, two t derivatives yield an exact UV-finite response of this loop contribution:

    F(t)=partial_t^2 Delta V_ren
        =1/(2V3) sum_k integral dp0/(2pi)
                  [(p^2+t)^-2-S(p^2)^-2] > 0.                     (6)

This uses a subtraction affine in t for this relative determinant. An independently selected finite nonlinear function of t changes the full matched response; (6) is the loop contribution in the declared prescription, not an observed susceptibility. Its integrand is nonnegative, nonzero except at p=0, and O(p^-6) since 0<S-(p^2+t)<=c. Hence the compact sum/integral and the removal of any bounded common cutoff converge by domination. This is a completed common-domain one-loop result, with gravity limited to the retained canonical radion and no claim of full interacting Ward identities.

A reproducible analytic enclosure needs no fitted tower cutoff. Put K_k^2=sum_i(2pi k_i/P_i)^2. Direct integration of the scalar upper comparison gives

    0<F(t)<=1/(8V3) sum_k [(K_k^2+t)^-3/2
                                  -(K_k^2+t+c)^-3/2].              (7)

For equal periods 2pi L, the tail outside |k|_infinity<=N is at most

    (1/(8V3)) (3c/2) L^5 [12/N^2+1/(2N^4)].                       (8)

Indeed a shell has 24n^2+2 points, K_k^2>=n^2/L^2, and the mean-value bound on the summand is (3c/2)(K_k^2+t)^-5/2. A strict lower bound uses only k=0 and p0 in [u,v] and its negative, 0<u<v:

    delta_min=(L/A)u^2 nu_0 w_0^2/(u^2+nu_0),
    F(t)>=(v-u)/(2pi V3) [(v^2+t)^-2-(v^2+t+delta_min)^-2].         (9)

The difference decreases with its positive base denominator and increases with delta; this proves (9). There is no discretized p0 quadrature error.

For the existing benchmark L=M=J0=J1=1, m=2, t=9/25, and additionally supplied periods 2pi L, the script evaluates c=1.66027376266, d=2.66666666667, e=6.28238532835. Equations (7)-(9), at N=25,u=1/2,v=1, evaluate to the deliberately broad bounds approximately 1.83992e-5 and 6.28626e-3 on the dimensionless F. These decimal evaluations are high-precision numerical diagnostics, not directed-rounding enclosures; the displayed analytic expressions carry the rigorous inequality. This proves a positive nonzero loop effect and its finiteness without pretending to provide a precision measurement.

The [checker](RESEARCH_QUANTUM_2026-09-08_CHECKS.py) and [result](RESEARCH_QUANTUM_2026-09-08_RESULT.json) contain three symbolic identities (finite Schur determinant, rational partial fractions, logarithmic series), five Green/tower comparisons with analytic omitted tails, and the bounds above. They require Python with SymPy and mpmath. The machine's installed Python has these packages; the bundled document runtime does not. No old benchmark is rerun or modified.

## 3. Quantum-definition ledger and the exact remaining obstruction

[OPEN] A common full-S2 quantum construction is still missing. The following is a specification ledger, not assertions that its missing rows have been solved.

| Ingredient | Supplied or proposed | Missing necessary data/test |
|---|---|---|
| Variables | Same 312 c fields, b, one metric, actual short/long connections, independent curved sigma, source-constrained charged/Real fermions, relative PQ B and complex Q | No replacement by independent Wilson Higgs or extra boundary species |
| Local gauge/BV | Classical action and its natural boundary currents define gauge arrows and classical Noether identities | Construct BV complex on the moving augmented trace domain, with sigma/source-map/metric-connection vertices and residual finite Gauss variables; verify regulated quantum master identity |
| Positive bosonic block | Equations (1)-(9), fixed stationary form domain, canonical volume and single base cutoff | Extend to the full mixed Hessian and moving backgrounds, preserving natural rows and principal symbols |
| Candidate regulator for full theory | Covariant background higher-derivative or heat regularization on the **augmented** gauge/sigma and fermion complexes, same regulator scale and subtraction bookkeeping | A name or formal supertrace does not prove regulator/domain covariance; prove intertwining with the actual boundary BRST differential or calculate the breaking and restore it by admissible counterterms |
| Ghost and zero-mode sectors | The actual factor d maps bulk gauge values to bulk one-forms plus 18 sigma directions; generic h0=9,h1=1 | Use its adjoint joint normal/sigma row, complementary inverse and residual measure; never independently impose zero normal and zero sigma or give kernel modes a fake inverse |
| Charged and Real fermions | Classical source domain has K-positive augmented norm and its half derivative connection; Real/Nambu counting fixed once | Phase of determinant/Pfaffian, regulator mass signs, eta transport and trivialization over every allowed global sector remain to be supplied |
| Global gauge measure | Local complete-pack anomalies cancel in their proved categories | Full graph/sigma large-transformation phase, faithful quotient/nonliftable bundles and relative endpoint data cannot be inferred from localized anomaly polynomials |
| Gravity | One-loop radion contribution computed; remaining metric may be treated perturbatively in 1/M after gauge fixing | Graviton/ghost propagator contour, regulator, diffeomorphism identities and gravitational counterterms; no exact four-derivative evolution |
| Classical limit | Remove O(hbar) insertions and recover the original S2 variational domain | Counterterms that would alter natural rows must be varied consistently and treated as perturbative EFT insertions, or explicitly matched as new leading data |

The regulator/domain obstruction is concrete. The physical field-dependent fermion trace operator includes K(c) and half D(Ks); the sigma adjoint carries a joint normal/sigma row. A cutoff applied separately to a bulk Dirichlet/Neumann Laplacian and independent endpoint coordinates does not commute with either trace relation or the gauge differential. Its projected BRST variation therefore exits the cutoff space. Classical local anomaly cancellation alone does not bound or cancel this regulator breaking. A repair could exist, but requires an actual common operator/measure and restoration calculation. The older noncanonical [regulator contract](GATE761B_COMMON_REGULATOR_CONTRACT_v1_NONCANONICAL.md) explicitly does not supply the missing all-sector theorem.

## 4. Necessary counterterm-generating class and matching data

[DEF] Declare the requested perturbative target as one-loop S2 EFT, with up to four **base** derivatives in its even bosonic effective action, fixed graph topology/reductions and fixed-rank positive chart. Integration by parts, tensor identities and perturbative field redefinitions modulo the leading equations identify equivalent bulk insertions only when their boundary terms and induced natural rows are retained. No expansion order in scalar amplitude or graph derivatives has been supplied. Scalar coordinates b,c are dimensionless, so derivative order is not a bound on powers of them.

[NEG] There is no finite numerical counterterm basis under those premises. Already a scalar Hessian insertion produces functions of the prescribed nonpolynomial selector/kinetic maps. The primitive Wilson potential is nonlocal along the graph; loop insertions built from its Volterra variations can produce graph multilocal kernels while remaining local on X. The locality theorem forbidding primitive graph bilocals cannot be applied to an action which already contains one. The following is a necessary generating ledger, not an exhaustive coefficient count or computed beta-function table.

| Support/order | Necessary allowed structures, with invariant coefficient functions on the scalar/holonomy chart |
|---|---|
| Base, zero/two derivatives | U(b,c,W,Sigma,...), F(b,c,W,...)R; full scalar target metric, mixed scalar gradients and gauge-kinetic functions; source and physical mass/bridge renormalizations |
| Gauge bulk and graph endpoints | tr F_MN F^MN renormalization for the actual invariant forms; endpoint tangential tr F_mu nu F^mu nu; allowed normal-curvature and mixed junction response insertions with reduction projectors; scalar-dressed kinetic functions and mixed Abelian kinetics where allowed by the groups |
| Sigma and fermion endpoints | Curved sigma target metric and its measure vertices; K(c), B_F(c), the symmetric neutral form, covariant half-connection terms; bulk/boundary fermion kinetic/mass and higher covariant-derivative, Pauli and multi-fermion insertions at the chosen engineering order; source-map variations retained |
| Four base derivatives, even bosons | R^2, Ricci^2, Riemann^2 (or C^2,R^2,E_GB), R times scalar kinetic tensors, Ricci contracted with scalar gradients, four-gradient scalar target tensors, covariant second-derivative tensors, gauge/scalar derivative and curvature terms; equation-redundant terms may be traded with their boundary completions |
| PQ | F_B^2, |DQ|^2, |Q|^2 and interactions such as |Q|^4, R|Q|^2, scalar portals and boundary source/kinetic/potential terms permitted by endpoint-identity gauge maps; endpoint Q_a need not carry a protecting gauge charge under this restricted group |
| Graph nonlocal, base local | Wilson invariants, mixed Wilson/source/coefficients, covariant derivatives thereof, and multilinear transport kernels generated by primitive Wilson vertices; truncating these requires an explicit expansion rule or additional locality principle |
| Odd/topological | Existing integral B wedge C3 and any quantized level shifts allowed by the faithful global data; local theta/character coefficients and possible parity-odd terms classified with their boundary descent; quantized levels are not freely continuous subtraction coefficients |
| Spacetime boundary | GHY renormalization and curvature/normal-derivative boundary completions for retained bulk counterterms, plus corner data when present; graph endpoints are distinct supports |
| BV-exact | Gauge-fixing/field-redefinition/ghost renormalizations needed to restore the regulated master identity; these do not replace possible nontrivial anomaly classes |

A four-base-derivative truncation does not by itself cover arbitrary graph normal derivatives or fermion engineering dimension. A usable finite computation must additionally declare maximum external legs, normal-derivative order, and a scalar Taylor/power-counting neighborhood, or accept coefficient functions/kernels as matching data. These are precisely the missing definition choices, not a reason to silently change the selected S2 fields. Equation (5) derives three necessary constant-background subtraction coefficients for one actual block. Promoting them to arbitrary backgrounds and finding every coefficient is still OPEN.

At a reference scale mu, every allowed divergent structure requires a subtraction; finite coefficients must be independently measured or selected. The reference's zero finite boundary-gauge, portal and curvature coefficients are selections at mu*, not radiative protection. The block calculation removes no such freedom. For perturbative higher-derivative insertions use leading propagators/domain and vary each insertion; resumming them into a new exact Hamiltonian would be a new higher-derivative dynamics claim.

## 5. Total interacting PQ quality: a quantitative requirement

[DEF/COND] Restrict here to the ordinary trivial-electroweak pure-colour sector so the selected C3=3Q3 character gives physical strong angle phi=3 theta+theta_QCD (mod 2pi). Other faithful quotient/background sectors retain their full differential character. On a chosen low-energy branch after consistently integrating or minimizing the other gapped variables, let

    V_eff(theta)=-chi cos(phi)+Delta V_total(theta),
    Delta V_total=sum_(n>=1) A_n cos(n theta+delta_n).

The cosine QCD potential is an explicit low-energy approximation here; more generally replace chi sin(phi) by V_QCD'(phi). chi and all A_n are matched physical energy densities. The total includes sourced messenger, gauge, anomaly, radial, gravitational and any threshold effects; a Gaussian component is not the total. Envelope differentiation is allowed only after the other equations and their natural rows are solved.

At a stationary point,

    3 chi sin(phi) = -partial_theta Delta V_total.                 (10)

Consequently, **conditional on a selected local branch |phi|<pi/2**, a sufficient phase-uniform quality requirement is

    B_total := ||partial_theta Delta V_total||_infinity
             <= sum_n n|A_n| < 3 chi sin(epsilon).                 (11)

If one seeks a phase-robust guarantee over independent unknown phases, the sum bound is also the required worst-case budget for that class; it is not a necessary inequality for each specially aligned model. Existence, uniqueness and global selection of that branch require further curvature/amplitude control and are not implied by (11). For a general measured QCD potential use 3 min_(epsilon<=|phi|<=phi_max)|V_QCD'(phi)| in place of the cosine expression.

To make the required size numerical without importing an unregistered empirical fit, select **illustrative inputs** chi=(75 MeV)^4 and epsilon=10^-10. Equation (11) requires

    B_total < 9.4921875e-15 GeV^4,
    |A_n| < (9.4921875e-15/n) GeV^4

if a single harmonic saturates the whole budget. For n=1 this is |A_1|^(1/4)<0.312134 MeV. These are conditional required values, not a latest experimental determination of chi or a derived neutron-EDM limit. With a proved messenger force budget B_Q, the remaining sectors must jointly satisfy

    B_gauge + B_anomaly + B_radial + B_gravity + B_other
           < 3 chi sin(epsilon) - B_Q,

provided the right-hand side is positive. Renormalized sectors must be partitioned once; no double counting of a retained field determinant is allowed. The old finite-chain 200-link Gaussian value and old running window are not transferred to the present continuum model. Its formerly incompatible link/control conditions remain excluded at their declared inputs. Nothing here fixes the unknown force budgets. It instead states a falsifiable quantitative requirement on a future microscopic matching calculation.

The role of QCD susceptibility is verified against the primary [Borsanyi et al. lattice study](https://www.nature.com/articles/nature20115). That study calculates QCD thermodynamics/topological susceptibility under its specified lattice and cosmological assumptions; none of its axion-dark-matter assumptions, numerical fits or uncertainty estimates is imported here.

## 6. Concrete microscopic candidate and a failed necessary test

[AX, candidate to test] Consider a real Euclidean metric-bundle statistical definition with the same matter fields and graph, positive Riemannian four-metrics as variables, weight exp(-S_E), an ultralocal positive bosonic product measure whose finite-mode density is bounded below by C(1+||a||)^(-q), C>0, on the conformal tubes specified below (and has at most polynomial upper growth), quotient by diffeomorphisms and the actual graph gauge group, and the original faithful bundle/relative sectors. Regulate by a finite covariant mode or triangulation approximation; observables would be gauge-invariant Wilson transport, invariant curvature correlations and matter poles after continuation. No conformal contour rotation or new stabilizing higher-curvature action is supplied. Its hoped-for route to S2 is the saddle/long-distance limit. This is a definite naive microscopic candidate, not a completed measure or a claimed quantum-gravity framework.

It fails a necessary elementary Boltzmann convergence test before the hard Pfaffian/global questions. In Einstein variables hold b=1, c=c_*, actual stationary real messenger profile and compatible constant Wilson/sigma data; all other fields vanish as at the reference. The matched integrated matter potential is exactly zero. For a conformal Euclidean metric g=e^(2 sigma) g_flat with sigma smooth, periodic on T3 and compactly supported in Euclidean time, the internal matter/source potential still cancels after graph integration, and base matter gradients vanish. The gravitational action is exactly

    S_E[e^(2sigma)g_flat] = -3 M^2 integral e^(2sigma)|d sigma|^2.   (12)

This follows from R(e^(2sigma)g)=e^(-2sigma)[R(g)-6 Delta sigma-6|d sigma|^2] and integration by parts. Boundary sigma vanishes, so no omitted GHY surface contribution changes the result. Positive radion kinetic energy does not repair a metric conformal direction with b fixed. These curved metrics are not generally diffeomorphic to the flat metric, so quotienting gauge copies does not remove the family.

For sigma=A f(tau) cos(2pi x1/P1), with f=1 on a nonzero time slab and zero near its boundary, the spatial term obeys S_E<=-c0 sqrt(A) exp(2A) for all sufficiently large A and some c0>0. For example integrate over a spatial band of width proportional to A^(-1/2) adjacent to a maximum, where sin^2 is proportional to A^(-1) and exp(2A cos) is bounded below by a constant times exp(2A). A single zero-measure field slice would not alone prove divergence of a full integral. At a fixed finite smooth bosonic cutoff in conformal coordinates which contains this mode and evaluates the original action on g=e^(2sigma)g_flat, write the other D retained coordinates as eta. This is the explicit candidate realization tested; an arbitrary metric-component spectral or triangulation cutoff need not preserve this family. On ||eta||<=exp(-kA), smoothness of the actual S2 coefficients near b=1,c=c_* and finite derivative order bound the action perturbation by C1(1+A)^q1 exp(KA)||eta||; the metric exponentials contribute finite K at this fixed cutoff. Choose k>K+1. The change is then at most one for large A. This tube has positive transverse volume proportional to exp(-kDA). The stipulated positive polynomial lower bound on its measure density makes its contribution at least a positive constant times integral dA (1+A)^(-q) exp[-kDA+c0 sqrt(A) exp(2A)-1], which diverges. This establishes failure of the specified real positive **bosonic** Boltzmann integration part, not a theorem about an arbitrary signed or complex fermionic/gravitational measure. A proposed microscopic measure with determinant/phase effects that removes this tube bound is additional input and requires its own test. Equivalently, fixed small conformal amplitude and arbitrarily high spatial frequency sends (12) to minus infinity while the metric eigenvalues stay bounded and positive; that latter statement alone is an instability test, not the measure-theoretic proof. Thus the declared real bosonic measure and positive scalar block do not supply the proposed continuum construction. The standard conformal-action problem is independently discussed in the primary [Gibbons–Hawking–Perry paper](https://doi.org/10.1016/0550-3213(78)90161-X); equation (12) is derived here specifically for the selected reference matter.

This rejects only that specified real-Boltzmann candidate. A complex integration cycle, a Lorentzian constraint/state prescription, a microscopic positive higher-curvature measure or a genuinely nonperturbative fixed-point construction would be additional physical input. None is selected by the metric carrier or by the present heat coefficients. A contour rotation must specify its global cycle, phase, reflection/causal reconstruction and compatibility with the Real fermion and endpoint measures; it cannot be inserted as an automatic theorem. The next falsifiable test is to supply such a prescription and show convergence/positive physical reconstruction of even the conformal-plus-radion reference sector while reproducing its same poles and natural source boundary row.

## 7. Dependency and evidence checkpoint

| Claim | Type/evidence | Inputs removed/added; next obstruction |
|---|---|---|
| Exact mixed Gaussian determinant and boundary-sensitive UV terms | THM at stationary reference; written form/Schur/Green derivation, exact finite identities and analytic tower tail | Removes no coefficient; adds explicit Gaussian measure, subtraction comparison and base regulator; full covariant counterterm completion remains |
| Positive finite second parameter derivative on compact T3 | THM in specified subtraction; dominated sum/integral and explicit analytic bounds | Makes a definite loop-sector sign and regulator-removal test calculable; finite full-theory matching and other loops remain |
| No finite counterterm count from the stated derivative cutoff alone | NEG by unrestricted dimensionless scalar powers, graph derivatives and admitted Wilson kernels | Requires amplitude/normal-derivative/engineering truncation or functional matching data |
| Total PQ-force budget | COND from stationary equation and branch hypothesis; arithmetic is reproducible | Adds chi, epsilon and branch assumptions; no UV budget is proved small |
| Real metric Boltzmann candidate | NEG by exact conformal family and positive-volume finite-mode tube integral under the specified bosonic measure | Rejects that candidate; no-go for all quantum gravity is not claimed |
| Controlled interacting EFT and UV completion | OPEN | Common graph BV regulator/restoration, global determinant/Pfaffian phase, counterterms/finite matching and a viable microscopic measure remain necessary |

No numerical field parameter is tuned, no observed fit is performed, and no release is opened. The next concrete EFT work is an off-shell augmented gauge/sigma/fermion regulator test at one external coefficient/gauge insertion, including its natural boundary Ward terms and global-phase specification. Its success is not implied by the completed scalar block.


