# Coupled radion/real-messenger vacuum stress and a Schur-factor sign theorem

8 September 2026. New successor to [the mixed quantum determinant](RESEARCH_QUANTUM_2026-09-08.md) and [conditional complex-Q Casimir](NEUTRAL_VACUUM_COMPLETION_2026-09-08.md). The selected S2 action, full profile, natural rows, physical parameters and prior outputs are unchanged.

**[THM/COND]** The entire positive radion/real-Q quadratic block has a finite spatial Casimir and a strictly negative rho+p_i. Its complementary radion Schur factor also has this sign; it cannot cancel the conditional real-Q pressure. The proof uses the actual variational domain and all graph modes. This is a genuine coupled Gaussian calculation at the fixed reference, not the full interacting quantum vacuum.

## 1. Physical block, counting and subtraction

At the retained flat, constant, aligned real reference, the existing decoupled even block is

    M=A beta²+L ||q||²,
    K=A t beta²+L <q-beta w,H_N(q-beta w)>,
    A=3M_Pl²/2, t=m_r², H_N=-L^-2 partial_r²+m².

The form domain is R times H1(I). The associated operator domain imposes the natural row (q-beta w)_r=0; that derivative trace is not imposed on arbitrary H1 form elements. The sourced profile derivative w is retained exactly; it is not put in the homogeneous Neumann operator domain. Canonical normalization by M produces a strictly positive, compact-resolvent self-adjoint operator K_can. Let its eigenvalues be lambda_n, starting at n=0, and let nu_n=m²+(n pi/L)² be the ordinary real-Q Neumann eigenvalues.

Only this real-Q/radion block is fully diagonalized here. The separately displayed imaginary-Q determinant is **conditional on the PQ connection and phase fields**. Those fields mix with the imaginary messenger in the full theory. Replacing the conditional real-Q determinant by the actual coupled block is valid Schur bookkeeping; adding a second copy of Q or declaring the remaining PQ factor solved is not.

The calculation isolates the nonzero spatial Poisson images of the stationary zero-temperature determinant on R times T3. It subtracts the entire infinite-base contribution at the same background. Thus it supplies the regulator-independent finite-volume difference and its period response. It does not fix the graph-winding, infinite-base vacuum potential, finite local potential matching, or the off-reference b tadpole. The latter requires the full background derivative of the Hessian.

## 2. Exact sign of the previously unspecified complementary factor

Restricting the form to beta=0 gives exactly H_N with its physical norm, on a closed subspace of codimension one. The variational eigenvalue principle therefore gives

    lambda_n <= nu_n <= lambda_(n+1)                 (n>=0).       (1)

For the retained benchmark lambda_0<nu_0 strictly. The compact heat traces consequently obey, for s>0,

    0 < T_c(s)-T_N(s) <= exp(-s lambda_0),
    T_c=sum_n exp(-s lambda_n), T_N=sum_n exp(-s nu_n).             (2)

The lower bound follows term by term from the first inequality in (1), with strictness at n=0. For the upper bound use exp(-s nu_n)>=exp(-s lambda_(n+1)) and telescope. No finite tower truncation is involved. Weyl growth or (1) guarantees convergence at fixed s; passing the finite telescoping bound to the limit is legitimate.

For any positive spectral heat trace T independent of the periods at fixed physical background, the spatial finite-volume energy of real bosonic modes is

    V_fv[T]=-1/(32 pi²) sum_(j in Z3, j!=0)
                 integral_0^infinity ds s^-3 exp(-R_j²/(4s)) T(s),
    R_j²=sum_i P_i² j_i².                                        (3)

For the complementary Schur factor use T=T_c-T_N. Equations (2)-(3) prove that this factor has negative V_fv and strictly positive partial_(P_i) V_fv. Thus its rho+p_i=-P_i V_(P_i) is strictly negative. The complete real coupled block has the same sign. In particular the actual radion complement cannot repair the earlier conditional-Q pressure within this decomposition.

This strengthens the previous result, which left the complementary determinant's sign open. It does not fix the sign of the remaining PQ, fermion, gauge, or gravitational determinants. A local covariant counterterm at the same flat constant-field background has zero rho+p_i and cannot change the conclusion. Another sector or a different background/state is still possible.

## 3. Exact spectrum and finite-volume summation

The full-tower secular function already derived from this domain is

    S(P)=P+t+(L/A) P sum_n nu_n w_n²/(P+nu_n).

Its roots S(-lambda)=0 give all modes with nonzero radion overlap. Modes with w_n=0 are retained separately. At equal positive sources the odd n modes are exactly dark, while the even n poles each interlace one shifted root. The endpoint Green function

    R(s)=2 L J² coth(L sqrt(m²-s)/2)/sqrt(m²-s)

and its derivatives evaluate S exactly by the previous partial-fraction identity. Ordinary high-precision bracketing of this meromorphic function is not an eigenvalue truncation.

For each real mass mu, (3) becomes

    V_mu=-mu²/(4 pi²) sum_(j!=0) K2(mu R_j)/R_j²,
    sum_i P_i partial_(P_i) V_mu
         =mu³/(4 pi²) sum_(j!=0) K3(mu R_j)/R_j.                  (4)

Both kernel magnitudes decrease with mu: differentiating x^nu K_nu(x) gives -x^nu K_(nu-1)(x). This also follows directly by differentiating the positive proper-time integral. The Bessel representations are consistent with [DLMF 10.32](https://dlmf.nist.gov/10.32), and the normalization is independently recovered from (3); no species factor is imported.

The existing benchmark L=M_Pl=J0=J1=1, m=2, t=.36 and P_i=2 pi gives the leading actual masses

    .5142670044611793, 2.328275928150893, 3.724191778237173,
    6.606723761732979, 9.634647871604038, 12.72689722508166,
    15.83477533870418.

The first agrees with the earlier directed light-pole enclosure. The numerical matrix here is never substituted for the exact secular function.

| Finite spatial contribution | L0^4 V_fv | L0^4 sum_i P_i partial_(P_i) V_fv |
|---|---:|---:|
| Full coupled real-Q/radion block | -0.00005727926969394645 | +0.0003699643971653311 |
| Conditional imaginary Q | -0.00000002201399298777008 | +0.0000003352261718577116 |
| These two factors | -0.00005730128368693422 | +0.0003702996233371889 |
| Earlier conditional complex Q | -0.00000004402798597554016 | +0.0000006704523437154232 |
| Complementary radion factor | -0.00005725725570095868 | +0.0003696291709934734 |

For the two displayed factors together, each direction requires an opposite contribution of approximately 0.000123433207779063 L0^-4 to rho+p_i. An energy counterterm alone leaves pressure -0.000123433207779063 L0^-4 in each direction. This is a requirement on other contributions, not a fitted cosmological constant or an observed static vacuum.

## 4. Graph and image tails

The code retains seven exact mixed eigenvalues and seven conditional imaginary-Q Neumann masses, with images |j|_infinity<=18. The tail proof is separate from floating arithmetic.

For z>0 the integral representation and cosh u>=1+u²/2 imply

    K_nu(z)<=sqrt(2 pi/z) exp[-z+nu²/(2z)].

A spatial shell has 24n²+2<=26n² points. For each retained mass mu, set P=P_min, q=exp(-mu P). The energy image tail beyond N is bounded by

    C_E q^(N+1)/(1-q),
    C_E=26 mu²/(4 pi² P²) sqrt(2 pi/(mu P)) exp(2/(mu P)).

The common-period derivative image tail is bounded by

    C_D q^(N+1)[(N+1)/(1-q)+q/(1-q)²],
    C_D=26 mu³/(4 pi² P) sqrt(2 pi/(mu P)) exp(9/(2 mu P)).

Here n^-1/2<=1 and n^1/2<=n were used conservatively. Monotonicity of the kernels in mu bounds all fourteen retained modes' image tails by fourteen times the lightest mode's bound.

For omitted mixed modes n>=7, (1) gives sqrt(lambda_n)>=pi(n-1)/L; omitted Neumann masses satisfy sqrt(nu_n)>=pi n/L. Apply the same positive kernel bound, sum spatial shells, and bound n^(3/2)<=n² for energy and n^(5/2)<=n³ for the derivative. This reduces the graph tails to differentiated geometric series. The reproducible expressions are in graph_tail() in [the checker](COUPLED_SCALAR_CASIMIR_2026-09-08_CHECKS.py).

In the declared units the combined omitted contributions are bounded by 3.620e-28 for energy and 4.828e-26 for the summed period derivative, excluding ordinary root evaluation, Bessel arithmetic and input errors. These very small truncation bounds do not turn the binary64 result into a directed decimal certificate. Image refinements, period finite differences, full secular residuals and recovery of the previous conditional-Q pressure are separate diagnostics.

## 5. Consequence for the coupled vacuum programme

This computes the finite-volume stress of an actual coupled Hessian block and closes the sign of its complementary radion factor. It supplies no hidden input and no new quantum state prescription beyond the registered stationary Gaussian. It also gives a reproducible necessary stress target for the omitted sectors.

Solving all stationary equations still requires the complete potential and all other physical determinants, especially the conditional imaginary-Q/PQ complement, finite matching, neutral fermion phase data, gauge identities and the gravitational contour. Positive local scalar stiffness cannot replace those equations. The exact sign proof rules out cancellation by the actual real-Q/radion complement; it is not a no-go theorem for all possible coupled quantum vacua.
