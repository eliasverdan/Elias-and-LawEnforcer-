# Metric-fibre/graph matching: a controlled completion and an obstruction

7 September 2026. Registered in PHYSICAL_COMPLETION_PASS_REGISTRATION. This note constructs a positive product carrier with an explicit transverse spectrum, proves its graph approximation and computes its heat-trace crossover. It then tests the hypotheses against the actual metric fibre. The product construction is supplied physical input; it is not an identification of two different operators by their low-energy determinants.

## 1. A precise matching model

Let A_G>=0 be one of the constructed self-adjoint squared graph operators, including its positive boundary Hilbert states and fixed domain. Let N be a compact positive nine-dimensional transverse space with a nonnegative self-adjoint operator A_N. Assume ker A_N has finite dimension r and the rest of the spectrum is bounded below by lambda_1>0. On the product domain define

A_epsilon=A_G tensor I+epsilon^-2 I tensor A_N.

The spectral theorem defines this positive operator and its domain: the squared weighted sum of its eigenvalues times the squared expansion coefficients is summable. Let J identify H_G tensor ker A_N with the retained subspace, and Q=I-JJ^dagger. For z below the transverse threshold and outside the graph spectrum,

J^dagger(A_epsilon-z)^-1 J=(A_G tensor I_r-z)^-1,
||(A_epsilon-z)^-1-J(A_G tensor I_r-z)^-1J^dagger||
 <= [lambda_1/epsilon^2-Re z]^-1.                         (1)

This follows by diagonalizing A_N: every Q block has real spectrum at least lambda_1/epsilon^2. At z=-mu^2, mu>0, the error is at most epsilon^2/(lambda_1+mu^2 epsilon^2). Equation (1) is a genuine operator estimate with an identification map. It preserves the full chosen graph boundary operator, because that operator was included as input.

A bounded Hermitian interaction V, ||V||<=v, gives the exact retained Schur operator

A_eff(z)=A_G tensor I_r+V_00
 -V_0Q[Q A_epsilon Q+V_QQ-z]^-1 V_Q0.                    (2)

The last term has norm at most v^2/(lambda_1/epsilon^2-v-Re z), when this denominator is positive. For z=-mu^2 and mu^2>v, the projected resolvent differs from that of A_G tensor I_r+V_00 by at most

v^2/[(lambda_1/epsilon^2+mu^2-v)(mu^2-v)^2].             (3)

Use the positivity lower bound on both resolvents and the Schur resolvent identity to obtain (3). If V grows like epsilon^-2, the estimate gives no small correction. Thinness alone is not sufficient.

If the retained eigenspace varies over the base or graph, differentiation of its orthonormal basis u_a produces the connection <u_a,du_b> and the positive complement term <du_a,Q du_b>. These terms follow by expanding the kinetic quadratic form of sum_a psi_a u_a. They must be retained along with mixing in (2). The projection must also preserve the gauge representation and boundary domain. A spectrum gap does not itself supply these compatibilities.

Actual limits of graph-like manifolds can depend on the vertex scaling, potential and boundary conditions; see the primary constructions of [Exner and Post](https://arxiv.org/abs/math-ph/0312028) and their [vertex-coupling approximation](https://arxiv.org/abs/1205.5129). Equations (1)-(3) are a direct proof for the explicitly separable model here. They do not borrow a manifold-limit theorem without its geometric hypotheses.

## 2. An explicit nine-dimensional spectrum and both heat regimes

Take N to be a flat torus with coordinates of period 2pi and A_N=-Delta. Then lambda_n=|n|^2 for n in Z^9, r=1 and lambda_1=1. This scalar transverse carrier is a concrete positive-square model. For physical transverse spinors, periodic torus spin structure has sixteen constant spinors, whereas a nontrivial antiperiodic spin structure has no kernel. One cannot copy r=1 into the full spinor theory. A carrier projection and its Clifford compatibility would be additional input.

With u=t/epsilon^2 the exact transverse heat trace is

K_N,epsilon(t)=[sum_(n in Z) exp(-u n^2)]^9
 = (pi/u)^(9/2)[sum_(k in Z) exp(-pi^2 k^2/u)]^9.        (4)

Poisson summation proves the equality. For u>0,

18 exp(-u) <= K_N,epsilon(t)-1
 <= [1+2exp(-u)/(1-exp(-3u))]^9-1.                       (5)

The upper bound uses n^2>=1+3(n-1) for integers n>=1; the lower bound counts the eighteen first excited modes. Therefore the complete product heat trace is exactly K_G(t)K_N,epsilon(t). At t>>epsilon^2 it is the graph trace with the quantified error (5). At t<<epsilon^2, (4) gives the additional factor (pi epsilon^2/t)^(9/2), with an exponentially bounded dual correction. The total base-plus-internal heat singularity then changes from t^-5/2 to t^-7, as required for dimensions five and fourteen.

For a heat-profile spectral action at cutoff Lambda, the graph regime requires Lambda epsilon<<1. To resolve the graph's bulk tower as well, Lambda L>>1. The joint window is

1/L << Lambda << 1/epsilon.                              (6)

Thus a separation epsilon<<L is required. With Lambda epsilon large, the transverse modes must be included and the fourteen-dimensional moments are appropriate for this supplied product operator. This is a crossover, not a universal multiplicative correction to old numbers.

Finite graph boundary states tensor with the same transverse spectrum. They do not alter the leading bulk dimension, but their subleading trace and threshold terms remain part of the exact product. The torus kernel and spin multiplicity also show that recovering the graph's numerical field count needs more than matching dimensions.

## 3. Exact relative Wilson thresholds in the circle benchmark

The full antiperiodic circle tower from EXACT_WILSON_GRAVITY_TRACE has an explicit transverse-mass extension. Put a=m_perp L, including a_n=(L/epsilon)|n| for the torus. Replacing q by sqrt(q^2+a^2) in its characteristic and integrating the exponential winding series gives, for one charged Dirac tower,

Delta V_a(theta)=3/(16pi^2 L^4) sum_(k>=1)
 (-1)^k(cos(k theta)-1) exp(-2ka)
 [1+2ka+(4/3)k^2a^2]/k^5,

Delta F_a(theta)=1/(48pi^2 L^2) sum_(k>=1)
 (-1)^k(cos(k theta)-1) exp(-2ka)[1+2ka]/k^3.             (7)

For example the radial primitive for V is
integral_a^infinity kappa(kappa^2-a^2)exp(-2k kappa)dkappa
=exp(-2ka)[a^2/(2k^2)+3a/(4k^3)+3/(8k^4)].
This proves all coefficients in (7); a=0 reproduces the previous exact tower. Sum (7) over all n in Z^9 for this transverse completion.

There is a uniform omitted-transverse bound without truncating a nine-dimensional grid. Let b=L/epsilon. The inequalities

(1+2x+4x^2/3)exp(-2x)<=3exp(-x),
(1+2x)exp(-2x)<=2exp(-x),
|n|>=||n||_1/3

give

sum_(n!=0)|Delta V_(b|n|)|
 <=9/[8pi^2 L^4(1-exp(-b))] [coth(b/6)^9-1],
sum_(n!=0)|Delta F_(b|n|)|
 <=1/[12pi^2 L^2(1-exp(-b))] [coth(b/6)^9-1].             (8)

These conservative bounds tend to zero exponentially. They prove decoupling of the relative nonlocal Wilson terms in this explicit model, including all transverse multiplicities. They do not show that absolute cosmological or Einstein matching constants vanish. Those constants receive local thresholds and require one common regulator and specified subtraction.

Different epsilon or transverse geometry gives the same exact projected graph operator in (1), while changing the full heat trace and absolute gravitational matching. This is an explicit nonuniqueness witness: low-energy graph data do not determine the omitted spectrum.

## 4. Why the actual homogeneous metric fibre does not yet supply this model

The metric fibre is noncompact and indefinite. Its determinant-one shape space is SL(4,R)/SO(1,3), of dimension nine; it is not the positive compact torus used in (4). The programme already requires a supplied positive majorant and domain for its spinor operator. Neither compactification, a normalizable transverse kernel, a gap, nor vertex/bridge data has been derived from the fibre metric.

There is a sharper obstruction for the direct homogeneous scalar shape measure. Let mu be its invariant positive density obtained from the absolute determinant of the nondegenerate metric. It has infinite total measure: take a relatively compact open patch where q_22 lies in (1,2), and act by diag(e^a,e^-a,1,1) with integer multiples of a>log(2)/2. The q_22 intervals of the images are disjoint and each has the same finite positive measure. This construction stays at determinant one and fixed signature.

Suppose a nonzero finite-dimensional transverse subspace of L2(shape,mu) were invariant under SL(4,R). Its induced representation is unitary. A finite-dimensional unitary representation of the connected group SL(4,R) is trivial: its Lie-algebra map into u(r) is either zero or injective by simplicity, and injection would pull back a positive invariant inner product onto the noncompact real simple algebra, which is impossible. Its vectors would therefore be invariant scalar functions, constant almost everywhere by transitivity. A nonzero constant is not square integrable because mu is infinite. Thus

there is no nonzero finite-rank, fully SL(4,R)-equivariant scalar transverse selector in this unconfined L2 construction.                         (9)

This proof is for the stated scalar measure and symmetry category, not every possible spinor, confinement or observer-dependent reduction. It identifies the symmetry-breaking input a compact/gapped construction would have to supply. A finite group deck label does not remove (9) for the full shape group, and finite-volume cutoffs do not stay fully invariant.

## 5. A complete matching specification and its present status

One reviewable conditional completion is now explicit: the positive product A_epsilon, the compact torus transverse spectrum, projection onto its scalar kernel, a chosen graph operator/domain, and cutoff window (6). Equations (1)-(8) quantify its operator and relative-trace matching. The checker evaluates both heat regimes, the gap bound, bounded mixing and massive winding thresholds.

To identify this completion with the physical programme, supply the positive physical fibre operator, compactification/confinement and scale epsilon, the retained spin/gauge module, compatible boundary/vertex limit, Berry and mixing terms, and common finite threshold conditions. A global Dirac construction must include its actual Clifford and spin multiplicity; adding a scalar torus heat factor to a graph fermion determinant does not construct that Dirac operator. These inputs cannot be inferred from the corrected fibre curvature or the graph's determinant magnitudes alone.
