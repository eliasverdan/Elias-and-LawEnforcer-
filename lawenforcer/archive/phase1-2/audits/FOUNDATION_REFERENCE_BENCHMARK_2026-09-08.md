# An actual radion–messenger pole benchmark with the full interval tower

Date: 2026-09-08. New successor for the selected leading two-derivative classical action S2. No earlier action, Card, proof or matching coefficient is edited.

**Result.** The actual stationary real-messenger/radion block reduces to one exact meromorphic secular equation, with positive physical spectral weights and an explicit convergent tower. The light pole is strictly below the static-profile derivative approximation and the supplied radion curvature m_r. This is a tree-level response benchmark in the specified model, not an observed radion mass or a quantum matching result.

The starting point is [SMOOTH_STATIONARY, equation (3)](FOUNDATION_SMOOTH_STATIONARY_2026-09-08.md), with the sourced profile, Einstein kinetic normalization and full source-energy matching from [ACTION_VARIATION, sections 6–8](FOUNDATION_ACTION_VARIATION_2026-09-07.md). The numerical solver and certified enclosures are supplied separately by the root benchmark calculation; the analytic derivation below retains the entire tower.

## 1. The physical quadratic block and its exact boundary condition

Use the selected flat Einstein reference, b=1, real aligned J0,J1>0, zero relative PQ connection, the actual sourced messenger Q=v_b(r)/sqrt(2), and zero fermionic body. Hold L0, m, M, J0,J1 and all declared finite matching coefficients fixed. Define

\[
 A=\frac32 M^2,\qquad \beta=\delta b,
 \quad q=\delta v,\qquad
 w(r)=\left.\partial_b v_b(r)\right|_{b=1},
 \qquad z=q-\beta w .                                \tag{1}
\]

The b derivative is at fixed unit coordinate r. It is not a derivative at fixed proper distance y=L0 b r. At the reference beta and delta log b agree to first order. The exact quadratic kinetic and stiffness forms are

\[
 \mathcal M(\beta,q)=A\beta^2+L_0\int_0^1q^2dr,
 \qquad
 \mathcal K(\beta,q)=A m_r^2\beta^2+a(z,z),
 \quad
 a(z,z)=\int_0^1[L_0^{-1}z_r^2+L_0m^2z^2]dr .       \tag{2}
\]

They enter the quadratic Lagrangian with the usual factor one half. In signature (−,+,+,+), its base kinetic term is minus one half of the displayed metric contracted with base derivatives. The Einstein primitive messenger kinetic coefficient is exactly L0: the Jordan factor L0 b and the Weyl factor cancel. The radion coefficient at b=1 is A. No separately added profile kinetic term is to be appended to (2); it is already contained when q is retained.

In the z variables the stiffness is diagonal, but the kinetic form is

\[
 \mathcal M(\beta,z)
    =(A+L_0\|w\|^2)\beta^2
       +2L_0\beta\langle w,z\rangle+L_0\|z\|^2 .     \tag{3}
\]

Its Schur complement is A>0. Thus this change of variables introduces no ghost. The natural condition is

\[
 z_r(0)=z_r(1)=0,
 \quad\hbox{equivalently}\quad
 q_r(a)=\beta w_r(a),\qquad a=0,1 .                  \tag{4}
\]

In particular w_r(0)=−sqrt(2)L0 J0 and w_r(1)=sqrt(2)L0 J1. Imposing homogeneous Neumann q while retaining beta and these fixed sources would change the variational problem. The form domain is R times H1(I); its associated strong domain is z in H2 with (4). It is safe to use the Neumann operator on z. Treating its application to w as an ordinary L2 vector would conceal the boundary source, since w itself is not in the Neumann operator domain.

The other full-S2 quadratic blocks decouple here. The total static functional and its full first variation vanish at the matched reference, so the integrated linear stress and quadratic Einstein–matter mixing vanish. Coefficient and Wilson potentials are critical; their b-dependent prefactors first produce mixed terms at cubic order. The real amplitude is separate from the phase/PQ-vector block on the aligned real reference. The mixed colour/PQ topological term starts at cubic order. Fermion body zero removes bilinear tree mixing with beta. These statements use the stated reference, not an arbitrary evolving background or a literal five-dimensional Einstein truncation.

## 2. Exact tower coefficients at fixed dimensional parameters

Let

\[
 \phi_0=1,\quad\phi_n(r)=\sqrt2\cos(n\pi r)\ (n\ge1),
 \qquad \nu_n=m^2+(n\pi/L_0)^2,
 \quad j_n=J_0\phi_n(0)+J_1\phi_n(1).
 \tag{5}
\]

The phi_n are orthonormal for dr. The profile equation and its source boundary conditions give, by integration by parts,

\[
 v_n(b)=\langle\phi_n,v_b\rangle
       ={\sqrt2 L_0b\,j_n\over(n\pi)^2+(mL_0b)^2},
 \qquad
 w_n={\sqrt2 L_0j_n[(n\pi)^2-(mL_0)^2]
                      \over[(n\pi)^2+(mL_0)^2]^2} .  \tag{6}
\]

The numerator in w_n is essential. A common-scale or fixed-proper-coordinate differentiation would give a different result. The w_n decay as n^−2, so w is in the Neumann form domain and sum nu_n w_n^2 is finite.

For J0=J1=J, all odd n have w_n=0. More explicitly,

\[
 w_0=-{2\sqrt2J\over m^2L_0},\qquad
 w_{2k}={4L_0J[(2k\pi)^2-(mL_0)^2]
                        \over[(2k\pi)^2+(mL_0)^2]^2},
 \qquad w_{2k+1}=0 .                                 \tag{7}
\]

The odd messenger modes remain physical eigenmodes; they simply have zero radion overlap. An additional tuned even coefficient can vanish when its internal momentum equals m. Such uncoupled modes must not be counted as missing states.

## 3. The exact pole equation

Let s=omega^2−|p|^2 be the base invariant frequency squared. Write

\[
 H_N=-L_0^{-2}\partial_r^2+m^2
 \quad\hbox{on the Neumann domain of }z .
 \tag{8}
\]

Away from its eigenvalues, the messenger equation from (2)–(3) is

\[
 (H_N-s)z=s\beta w,
 \qquad
 z_n={s\beta w_n\over\nu_n-s},
 \qquad
 q_n={\beta\nu_n w_n\over\nu_n-s}.                 \tag{9}
\]

The radion row is A(m_r^2−s)beta−a(w,z)=0. Since z obeys (4), integration by parts gives a(w,z)=L0<w,H_N z> with no leftover endpoint term. Substitution gives the exact secular function

\[
 \boxed{\displaystyle
 D(s)=A(m_r^2-s)-L_0s\sum_{n=0}^\infty
                   {w_n^2\nu_n\over\nu_n-s}.}
 \tag{10}
\]

The coupled poles with nonzero beta satisfy D(s)=0. Convergence is locally uniform off the active poles because w_n^2=O(n^−4). This is a one-channel secular equation derived from the full tower, not a finite-mode fit or a static elimination at nonzero frequency.

Setting z=0 would be the static-profile response q=beta w, which solves (9) only at zero frequency. Its derivative expansion gives A+L0||w||^2 as the leading effective kinetic coefficient; it does not give the exact propagating mass.

## 4. Positivity, active interlacing and the light-mode bracket

The stiffness (2) is positive when m,m_r>0, and the kinetic metric (3) is positive. The interval operator has compact resolvent. The resulting generalized eigenproblem therefore has discrete positive spectrum and positive mode norms. On every interval avoiding active nu_n,

\[
 D'(s)=-A-L_0\sum_n{w_n^2\nu_n^2\over(\nu_n-s)^2}<0.
 \tag{11}
\]

At an active messenger eigenvalue, D tends to minus infinity from below and plus infinity from above. There is exactly one coupled root between consecutive **active** messenger eigenvalues and one positive root below the first active eigenvalue. Modes with w_n=0 remain at nu_n with beta=0. At an accidental crossing a coupled pole and an uncoupled mode have their separate multiplicities. For equal sources the active sequence is even, so it would be incorrect to assert one coupled root in every gap of the full odd/even Neumann sequence.

For the benchmark m_r^2<m^2, define

\[
 a_0={L_0\|w\|^2\over A},\quad
 s_{ad}={m_r^2\over1+a_0},\quad
 B=m^2(1+a_0)+m_r^2,
 \qquad
 s_-={2m_r^2m^2\over B+\sqrt{B^2-4m_r^2m^2}}.
 \tag{12}
\]

Then the exact light pole obeys

\[
 0<s_-\le s_{light}<s_{ad}<m_r^2 .                  \tag{13}
\]

The strict inequalities hold for nonzero sources. To prove the bracket, use 1<=nu_n/(nu_n−s)<=1/(1−s/m^2) for 0<s<m^2 in (10), and solve the resulting upper scalar denominator exactly. Thus even the correctly normalized adiabatic estimate overestimates the light mass. A useful controlled error bound is

\[
 0<s_{ad}-s_{light}
 \le {L_0s_{ad}^2\langle w,H_N^{-1}w\rangle
       \over(A+L_0\|w\|^2)(1-s_{ad}/m^2)} .          \tag{14}
\]

Indeed D(s_ad)=−L0 s_ad^2<w,(H_N−s_ad)^−1w>, while −D' is at least A+L0||w||^2 below the first pole. The resolvent bound proves (14). This is a derivative-expansion error bound within a fixed gapped quadratic model, not a quantum/EFT error bound.

## 5. Source response, canonical weights and residues

Introduce a weak external scalar source through +j_beta(x) beta(x) in the linearized action. Its response is

\[
 G_{\beta\beta}(s)={1\over D(s)},\qquad
 \sigma=\sqrt A\,\beta,
 \quad G_{\sigma\sigma}(s)={A\over D(s)} .           \tag{15}
\]

This defines a physical linear-response benchmark for a specified source; it does not posit an additional propagating field. The causal response uses omega continued from the upper half-plane. At a coupled pole s_i, the eigenvector with beta=1 has messenger profile (9) and kinetic norm

\[
 N_i=A+L_0\sum_n{w_n^2\nu_n^2\over(\nu_n-s_i)^2},
 \qquad
 Z_i={A\over N_i},\qquad 0<Z_i<1 .                  \tag{16}
\]

The positive spectral coefficient is 1/N_i multiplying 1/(s_i−s) in G_beta beta, or Z_i in G_sigma sigma. The complex-analysis residue at s=s_i is its **negative**. This sign convention avoids calling a positive spectral weight a positive residue in the opposite denominator convention. The canonically normalized mode has beta=1/sqrt(N_i), q_n=nu_n w_n/[(nu_n−s_i)sqrt(N_i)].

Completeness gives sum_i Z_i=1, with uncoupled modes contributing zero. This can also be checked from the large Euclidean-frequency behavior: since sum nu_n w_n^2 is finite, D(−Q^2)=A Q^2+O(1), so G_sigma sigma(−Q^2) behaves as 1/Q^2. Mixing redistributes the original canonical radion weight across the tower; it does not remove or duplicate that degree of freedom.

There is also an exact parameter-response identity. Vary the supplied static curvature m_r^2 while holding A, w and all nu_n fixed. Implicit differentiation of D(s_light)=0 gives

\[
 \left.\frac{\partial s_{light}}{\partial m_r^2}
          \right|_{A,w,\nu}=\frac{A}{N_{light}}=Z_{light},
 \qquad
 0<Z_{light}<\frac{s_{light}}{m_r^2}
              <\frac{s_{ad}}{m_r^2}<1 .             \tag{16a}
\]

For the strict weight inequality, each active term nu_n^2/(nu_n−s)^2 is larger than nu_n/(nu_n−s) at the positive light pole; the latter sum is fixed by (10). These are conditional response identities within this supplied family of actions, not observational bounds. In physical units beta is dimensionless, D has mass dimension four, N has mass dimension two, and the positive beta pole coefficient 1/N has dimension L0 squared. The canonical weight Z is dimensionless.

## 6. An exact Green-function evaluation without mode truncation

For kappa=sqrt(m^2−s), the Neumann resolvent kernel with respect to dr is

\[
 G_s(r,t)={L_0\cosh(\kappa L_0 r_<)
                    \cosh(\kappa L_0(1-r_>))
                       \over\kappa\sinh(\kappa L_0)}.
 \tag{17}
\]

Continuation across imaginary kappa uses the same meromorphic expression; the apparent square-root choice cancels. Define the endpoint resolvent

\[
 R(s)=\sum_n{j_n^2\over\nu_n-s}
  ={L_0\over\kappa}
    [(J_0^2+J_1^2)\coth(\kappa L_0)
                        +2J_0J_1\operatorname{csch}(\kappa L_0)].
 \tag{18}
\]

For equal sources this becomes 2J^2 L0 coth(kappa L0/2)/kappa and exhibits only the even poles. Put a=m^2. The rational partial-fraction identity gives, for s nonzero and away from poles,

\[
 \sum_n{w_n^2\nu_n\over\nu_n-s}
 ={2\over L_0^2}\left[
 { (s-2a)^2\over s^3}(R(s)-R(0))
 +{4a(s-a)\over s^2}R'(0)-{2a^2\over s}R''(0)
 \right].                                             \tag{19}
\]

The value at s=0 is the regular limit. Cancellation in (19) can be numerically severe near zero; the positive tower sum or a Taylor implementation is preferable there. In particular

\[
 \|w\|^2={2\over L_0^2}
      [R'(0)-2aR''(0)+\tfrac23a^2R'''(0)].             \tag{20}
\]

Equations (17)–(20) give an independent exact Green representation of the same infinite system. They do not assume a finite lattice or sampled interpolation.

## 7. Explicit omitted-tower controls

Let J_sum=|J0|+|J1| and retain modes through n=N>=1. Equation (6) implies

\[
 |w_n|\le{2L_0J_{sum}\over\pi^2n^2},\qquad
 T_N=\sum_{n>N}w_n^2
       \le {4L_0^2J_{sum}^2\over3\pi^4N^3}.          \tag{21}
\]

For equal sources, retain even modes n=0,2,...,2K. Then a sharper direct bound is

\[
 T_K^{even}\le{L_0^2J^2\over3\pi^4K^3},
 \qquad \nu_{next}=m^2+[2(K+1)\pi/L_0]^2 .           \tag{22}
\]

On 0<=s<=b<m^2, either tail obeys

\[
 0\le\sum_{tail}{w_n^2\nu_n\over\nu_n-s}
       \le {T\over1-b/\nu_{next}},\qquad
 0\le\sum_{tail}{w_n^2\nu_n^2\over(\nu_n-s)^2}
       \le {T\over(1-b/\nu_{next})^2}.               \tag{23}
\]

Here nu_next is the first omitted mode for the chosen truncation. Since omitted terms decrease D(s) for positive s, the truncated light root s_K is an upper bound for the true root. If b bounds that root, monotonicity and −D'>=A give

\[
 0\le s_K-s_{light}
    \le {L_0 b T\over A(1-b/\nu_{next})}.             \tag{24}
\]

The same tail bounds control the norm (16); evaluating its s dependence over a certified root interval then encloses the canonical weight. Squared-mass enclosures convert monotonically to mass enclosures. These are conservative analytic tails. The numerical benchmark must separately enclose pi, elementary functions if used, arithmetic and the root search; floating agreement alone is not the complete bound.

## 8. A definite dimensionless model point and its limits

Use L0 as the unit of length and choose

\[
 ML_0=1,\quad mL_0=2,\quad m_rL_0=3/5,
 \quad J_0L_0^{5/2}=J_1L_0^{5/2}=1 .                 \tag{25}
\]

This positive symmetric source is the primary benchmark. The same formulas also allow a J=1/4 comparison to display the weaker-mixing regime. All these numbers are supplied model parameters. With (25), A L0^2=3/2 and the bare radion curvature is 9/(25 L0^2). The lowest eigenvalue of the bare Neumann messenger block is nu_0=4/L0^2; this mode couples to the radion. The first actual uncoupled mode is odd n=1 with mass squared (4+pi^2)/L0^2. Equations (7), (10), (16) and (22) are sufficient for an exact-arithmetic enclosure of the light pole and its weight.

The [directed solver result](../benchmarks/classical_reference/radion_messenger_result.json), using modes through n=1024 and the general tail (21), gives the following outward-rounded enclosures:

\[
 m_{light}L_0\in[0.5142670044524238,\;0.5142670044643224],
 \qquad
 Z_{light}\in[0.7212382761878486,\;0.7212382762068360].   \tag{26}
\]

The adiabatic mass is approximately 0.51878838393/L0, compared with the supplied static curvature mass 0.6/L0. The certified omitted-tower error in s L0 squared is below 1.224 times 10^−11; the arithmetic-only cutoff root bracket has width below 7.624 times 10^−23. These are separate numerical error budgets. They do not bound radiative or omitted-EFT corrections. The solver is [radion_messenger.py](../benchmarks/classical_reference/radion_messenger.py), with all parameters and precision choices in its [input JSON](../benchmarks/classical_reference/radion_messenger_input.json).

The finite source-energy matching that sets the static curvature and the positive barrier remain those already selected in S2. The barrier has zero Hessian at b=1 and does not enter this pole. No retuning of m_r or replacement of source boundary data is made as the tower cutoff increases. No precomputed graph determinant is appended to this tree calculation.

The benchmark establishes how a specified source probes a physical scalar normal mode of the actual selected quadratic action. It is useful for distinguishing the bare potential curvature, the adiabatic profile approximation and the full dynamical pole. It does not establish an observed particle, a uniquely metric-derived parameter point, radiative/global vacuum stability, a physical UV cutoff above all tower modes, or a complete five-dimensional gravitational solution. Quantum and finite-threshold matching would be additional calculations in this same model.

## 9. Reproducible controls and their scope

The standalone standard-library checker [FOUNDATION_REFERENCE_2026-09-08_CHECKS.py](FOUNDATION_REFERENCE_2026-09-08_CHECKS.py) writes [FOUNDATION_REFERENCE_2026-09-08_RESULT.json](FOUNDATION_REFERENCE_2026-09-08_RESULT.json). Its 19 grouped exact controls check the finite pencil and source cofactor, dynamic eigenvector/norm identities, the strict weight chain, Green partial fractions, fixed-unit-coordinate differentiation, positive-polynomial and telescoping tail bounds, interval operations against independent rational arithmetic, Machin's identity and its alternating brackets, and the actual reference short/long mass decoder. Three expected negative controls detect the false static pole, false homogeneous Neumann q, and false identification of the raw coloured Card with the separately supplied unified long-quark target. No historical engine or checker is executed.

Finite identities and interval primitive controls support the derivation; they do not replace the continuum form-domain, positivity, interlacing or infinite-tail proofs above. The directed benchmark solver carries the separate full-tower numerical enclosure. Neither artifact certifies general nonlinear evolution or quantum phase/mass matching.
