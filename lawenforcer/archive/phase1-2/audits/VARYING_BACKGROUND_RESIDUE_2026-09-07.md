# Varying-background two-point function and the physical measure

7 September 2026. New successor derivation. The registration predates computation. Frozen engines and earlier outputs remain unchanged.

The corrected V2 action supplies an exact finite-regulator two-point formula with momentum-dependent vertices, both momentum routings and seagulls. Its external-momentum Taylor coefficient can be calculated algebraically, without fitting a small-momentum slope. The actual-Card diagnostics below verify that formula. A physical quotient measure can also be constructed from the existing bulk Hilbert form; it integrates four redundant coordinates, rather than normalizing all fourteen released boundary coordinates. The resulting pointwise measure factors cancel from the subtracted kinetic coefficient, but their constant-background functional need not equal the earlier stipulated normalization.

The full renormalized continuum residue remains undetermined. The interior Yang--Mills divergence can already be calculated, and a finite kinetic counterterm survives every constant-angle determinant test. The supplied reference condition zeta_R(theta_ref)=2 can fix its common constant once the reference-subtracted loop difference exists; section 8 gives that conditional construction. Boundary/domain control, a common BRST-compatible regulator and light-mode treatment are still needed. No pole mass or positivity certificate follows from this note.

## 1. The action and its off-shell identity

The input is `GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_CERTIFICATE.py`, with its pinned V1 position-space action. Its long link is V=exp(h a5) Vbar and

\[
 hF_{\mu5}=(\partial_\mu V)V^{-1}
                 +\operatorname{Ad}(V)a_\mu^R-a_\mu^L.
\]

For A5bar=theta(x)T/L, T=M45, the background curvature is exactly Fbar_mu5=(partial_mu theta)T/L. The second variation contains both the square of the linearized curvature and its background-curvature contraction:

\[
 S_2=\tfrac12\|F^{(1)}\|^2
                  +\langle\bar F,F^{(2)}\rangle
                  +S_{\mu\nu,2}+S_{\rm boundary,2}.
\]

In particular F^(1) contains h[a5,Fbar], while F^(2) contains (h/2)[a5,partial_mu a5], (h^2/2)[a5,[a5,Fbar]] and [a5,U a_mu^R]. Dropping any of these terms changes a varying-background two-point function even when every constant-angle determinant is unchanged.

Gauge invariance of the full action S implies S_i R^i_alpha=0. Differentiating with respect to a fluctuation gives the exact identity

\[
                 S_{ij}R^j_\alpha+S_j\partial_iR^j_\alpha=0. \tag{1}
\]

The second term is required off shell. For the actual lattice it is the contraction of the background linear action with the quadratic gauge transformation, whose link component follows from the BCH expansion. At the checker point theta0=.71, k=.37, epsilon=.23, the Hessian-only contraction is -0.000177080598981, and the source contraction is +0.000177080598953. Their relative cancellation error is 1.6e-10. Thus replacing (1) by S''R=0 fails as a concrete negative control.

V2 also completes each raw Fourier block with the adjoint of its reversed block, H_nm=(X_nm+X_mn^dagger)/2. The old self-block completion fails the position-space first variation by 2.48% in the new check; the corrected second-order action agrees to below 8e-9 relative. A constant-background test cannot detect this error because the odd curvature vertex vanishes there.

## 2. Exact momentum-dependent two-point formula

Use theta(x)=theta0+epsilon cos(k x1), with q=L p_E and k dimensionless. For the bosonic quadratic form H and ghost K, write their epsilon-order Fourier blocks as A_r^(n,m), r=0,1,2, with loop momenta p_n=p+n k e1. Let G(p)=A_0(p)^(-1), and let weights be w_H=1/2 and w_K=-1. The coefficient of epsilon^2 in the effective action density is

\[
 \gamma_2(k;p)=\sum_{A=H,K}w_A\left\{
 \operatorname{tr}[G(p)A_2^{00}(k)]
 -\tfrac12\sum_{\sigma=\pm1}
 \operatorname{tr}[G(p)A_1^{0\sigma}(k)
       G(p+\sigma k e_1)A_1^{\sigma0}(k)]\right\}.       \tag{2}
\]

This is the diagonal trace of the exact second variation of log det A. The first term is the seagull. Its factor, and both neighbours in the bubble, are necessary. The code evaluates (2) directly; it does not assume that exchanging a momentum label and a signed physical shift leaves an individual curvature vertex unchanged.

For the V2 action every displayed matrix block is a polynomial of degree at most two in k. The coefficient extraction

\[
 A(k)=A_0+kA_1+k^2A_2,\quad
 A_1=[A(1)-A(-1)]/2,\quad
 A_2=[A(1)+A(-1)]/2-A(0)                              \tag{3}
\]

is therefore an exact algebraic identity, not a small-step approximation. The checker verifies the polynomial reconstruction at a fourth point independently. The inverse has coefficients

\[
 G_0=A_0^{-1},\quad G_1=-G_0A_1G_0,\quad
 G_2=G_0A_1G_0A_1G_0-G_0A_2G_0.                       \tag{4}
\]

Products in (2) are then multiplied as Taylor polynomials. At every fixed nonzero Euclidean loop momentum where the constant-background matrices are invertible, this yields the exact external-momentum derivative

\[
 z_{h,\xi}(p;\theta_0)=4[k^2]\gamma_2(k;p).            \tag{5}
\]

Here h denotes the internal graph discretization. The factor four follows from the spatial average of cos^2: Gamma/V=epsilon^2[U''+zeta k^2]/4+O(epsilon^3,k^4). In physical units the kinetic coefficient is Z_theta=L^(-2) zeta. Constant-angle angular derivatives and (5) are different operator insertions.

At a finite external Fourier regulator, apply the same trace identity to the entire projected matrix, keeping its boundary modes and seagulls. An independently assembled two-mode determinant gives epsilon^2 coefficient 1.5511571855, against 1.5511578297 from the trace formula; the error is 6.5e-7 from the separate determinant stencil. Omitting the seagull changes that coefficient by 4.08275. The equality of the algebraic trace and determinant follows before numerical evaluation.

At fixed p=(.4,.7,0,0), ns=2, the actual-Card jets are:

| nl | theta0 | xi | z_h,xi(p;theta0) |
|---:|---:|---:|---:|
| 3 | .71 | 1 | -5.9975594380 |
| 3 | .71 | 3 | -5.9018727578 |
| 6 | .71 | 1 | -6.0936345181 |
| 3 | 1.37 | 1 | -2.0155908970 |

These are pointwise finite-mesh integrands, not integrated residues, bounds or continuum extrapolations. Direct evaluations at k=.01,.02 agree with the exact jets after an independent check to below 4.5e-7. The nonzero gauge-parameter dependence is not a failure of (1): an off-shell two-point coefficient can depend on xi. A physical pole requires the full inverse propagator, mixing, the vacuum condition and the Nielsen identity. The distinction between individual Green functions and a properly defined physical pole is established in [Gambino and Grassi, hep-ph/9907254](https://arxiv.org/abs/hep-ph/9907254).

## 3. Intrinsic physical field measure, rather than all-penalty normalization

Let E=ltrans map the transverse parameter coordinates sigma into actual bulk finite-element fields. On the current ns=2,nl=3 mesh, dim sigma=61, rank E=57, and dim ker E=4. The ghost-domain dimension is 47 and the released penalty has rank fourteen. Thus ten released directions change the bulk field. They cannot all be called redundant auxiliary coordinates merely because they appeared in the boundary parametrization.

Choose Q an orthonormal Euclidean frame for im E, N an orthonormal frame for ker E, and T=E^+Q. Then

\[
 \sigma=Tz+Nv,\quad ET=Q,\quad EN=0,\quad
 S=[T,N],\quad J=|\det S|.
\]

The physical Hilbert metric is M_z=Q^dagger M_raw Q=T^dagger M_t T, obtained from the covariant bulk mass form. The null penalty P_N=N^dagger P N is positive definite; its smallest eigenvalue is 21.12889859 at the checker point. After shifting v to remove its cross term, the effective physical quadratic form is

\[
 A_{\rm phys}=T^\dagger A T
       -T^\dagger P N(P_N)^{-1}N^\dagger P T,
\]

because all derivative and bulk terms vanish on ker E. Exactly,

\[
 \det A_{\rm param}=\det P_N\,\det A_{\rm phys}/J^2.   \tag{6}
\]

Define the physical field measure by the bulk Hilbert norm on z, and represent the four null auxiliaries by a normalized Gaussian with precision P_N. In parameter coordinates the multiplier for one polarization is therefore

\[
 f_\sigma=\frac{(\det M_z\det P_N)^{1/2}}{J}.         \tag{7}
\]

This produces det(M_z^(-1/2) A_phys M_z^(-1/2))^(-1/2), independently of the chosen parameter coordinates. The new numerical determinant check of (6) has error 5.7e-14. The construction realizes the given bulk Hilbert space and removes precisely its redundant parametrization. It does not normalize away the ten additional physical field directions.

The gauge-group and gauge-fixing factors can be fixed just as explicitly. Give the gauge parameter phi its bulk ghost-domain Gram m0. The variation of the gauge-fixing covector G is -K_gh phi, so delta-function gauge fixing relative to dmu(phi)=(det m0)^(1/2)dphi supplies det K_gh/(det m0)^(1/2). Average the covector G with a normalized Gaussian of precision Omega/xi; that supplies (det Omega)^(1/2)xi^(-n0/2). The link field has Gram m1. Up to background-independent constants, the intrinsic finite-dimensional quotient functional is consequently

\[
 Z_{\rm intrinsic}=
 f_\sigma^4(\det m_1)^{1/2}
 \frac{(\det\Omega)^{1/2}}{(\det m_0)^{1/2}}
 \xi^{-n_0/2} Z_{\rm raw}.                            \tag{8}
\]

The frozen action uses Omega=m0(theta0)^(-1), held fixed while the background perturbation epsilon is varied. Formula (8) includes the normalization associated with a retained Gaussian gauge-fixing/B sector, rather than silently discarding it. The familiar Hilbert Gaussian definition of the functional measure is discussed in [Vassilevich, section 1, equation (1.5)](https://arxiv.org/pdf/hep-th/0306138).

Equation (8) is an explicit measure construction for the current finite field spaces. It generally differs from normalizing all fourteen released penalty coordinates as in the earlier conditional gauge successor. Ward identities alone do not identify these two functionals. Matching this finite quotient construction to the parent theory or a continuum regulator remains necessary; the earlier 3R_T/2 functional is not silently promoted to the intrinsic answer.

There is a useful exact consequence for the present residue. All factors in (7)-(8) depend pointwise on theta(x), with no external derivative. With a common local product measure their logarithm is of the form sum_x f_h(theta(x)) (or a regulated delta(0) integral). Its epsilon^2 coefficient is f_h''(theta0)/4 for every nonzero Fourier mode and is independent of k. Hence it cancels from

\[
             \gamma_2(k)-\gamma_2(0),                 \tag{9}
\]

where k=0 denotes the analytic zero-momentum two-point limit with the same cosine normalization. This cancellation removes the measure ambiguity from the *finite-regulator subtracted kinetic vertex* for the stated class of ultralocal measures. It does not identify their potentials, justify momentum-dependent nonlocal measures, or prove that a background-dependent spectral truncation preserves (9). A common fixed coordinate regulator is essential to the algebraic statement.

## 4. A common continuum regulator and what the lattice limit needs

Before shifting loop momentum or taking the internal continuum limit, define one functional regulator. A covariant proper-time candidate is

\[
 \Gamma_{\Lambda,\mu}=
 -\sum_{A=\Delta_B,\Delta_{gh}}w_A
 \int_{\Lambda^{-2}}^\infty\frac{dt}{t}\,e^{-\mu^2t}
                    \operatorname{Tr}e^{-tA},         \tag{10}
\]

including the physical measure and the same specified boundary domains. Mu>0 is a common infrared regulator. The second variation is the exact Duhamel expression

\[
 \delta^2\Gamma_{\Lambda,\mu}
 =\sum_A w_A\int_{\Lambda^{-2}}^\infty dt\,e^{-\mu^2t}
 \left\{\operatorname{Tr}(e^{-tA}\delta^2A)
 -t\int_0^1d\alpha\,
 \operatorname{Tr}(e^{-(1-\alpha)tA}\delta A
                        e^{-\alpha tA}\delta A)\right\}. \tag{11}
\]

This is a controlled continuum formula whenever the stated heat operators and inserted traces exist. It preserves the common subtraction between seagulls and bubbles. It is not obtained by independently damping each propagator in (2). A sharp central-loop-momentum cutoff changes under p -> p+k; the difference is a surface term. Replacing the full two-point kernel by a rearranged connected expression without transforming that cutoff is an additional scheme choice, not a proof of shift invariance.

There is an explicit continuum negative control. For f(p)=1/(p^2+m^2), rotational symmetry and the divergence theorem give

\[
 [k^2]\int_{|p|\le\Lambda}\frac{d^4p}{(2\pi)^4}
                 [f(p+k e_1)-f(p)]
 =-\frac{\Lambda^4}{32\pi^2(\Lambda^2+m^2)^2}
 \longrightarrow-\frac1{32\pi^2}.                    \tag{11a}
\]

Thus even taking the cutoff to infinity after a formal momentum shift can leave a finite local kinetic term. The checker verifies the finite-cutoff coefficient by independently integrating the radial Laplacian. The raw integrals are divergent; (11a) is a comparison of two regulated routings, not a violation of translation invariance of a convergent integral.

For the actual action, the following are needed to pass from (2) to a certified continuum residue: a common Hilbert/domain realization of the varying-background Hessian, its ghost and B operators; convergence of the corresponding heat traces with one and two curvature/derivative insertions; uniform short-proper-time bounds after subtracting all allowed bulk and boundary local terms; and infrared control of the differentiated traces. Convergence of constant-angle finite determinants does not supply any of these inserted estimates. Richardson fits on a few meshes and a measured high-q plateau do not prove them either.

There is an additional concrete domain distinction. The existing ghost-to-link differential d=P e0 maps dimensions 47 -> 47 on the displayed mesh. Its node operator d^dagger d acts on the Kirchhoff ghost domain. The physical transverse Robin/normal-shear operator acts on 57 field coordinates. It therefore cannot be identified with d^dagger d solely from the flat quartet determinant. A Stueckelberg/BRST completion pairing the transverse tower needs ten boundary partner directions or a proved constrained Proca reduction with its measure. This matters for curved-space vector heat coefficients as well as for varying backgrounds.

## 5. An analytic continuum ultraviolet benchmark for the actual interior

The ordinary interior five-dimensional Yang--Mills operator in background Feynman gauge is Delta_AB=-D^2 delta_AB-2 ad(F_AB), with ghost -D^2. This is the continuum bulk limit of the exact mixed-curvature action. Boundary terms are deliberately excluded from the following interior calculation.

For a Laplace-type operator on flat space, the relevant heat coefficient is tr(E^2/2+Omega_AB Omega_AB/12). The standard expression and vector application appear in [Vassilevich, equations (4.28) and section 4.2.1](https://arxiv.org/pdf/hep-th/0306138). Tracing five vector components gives tr E^2=-4 tr_ad F_AB F_AB. Consequently the boson-minus-ghost weighted coefficient is

\[
 \left[\tfrac12(5/12-2)-1/12\right]
           \operatorname{tr}_{\rm ad}F_{AB}F_{AB}
       =-\tfrac78\operatorname{tr}_{\rm ad}F_{AB}F_{AB}. \tag{12}
\]

This numerical factor is checked exactly as a rational identity. In the actual eleven-dimensional electroweak adjoint block, ad(M45) rotates three two-planes, so -tr ad(M45)^2=6. For F_mu5=(partial_mu theta)T/L, the weighted coefficient is (21/(2L^2))(partial theta)^2. Integrating the long edge of length L and the short-proper-time interval gives

\[
 \Gamma_{\rm div}^{\rm bulk}
 =-\frac{21\Lambda}{L(4\pi)^{5/2}}
               \int d^4x\,(\partial\theta)^2+\cdots,
 \qquad
 \boxed{\delta\zeta_{\rm bulk}
           =-\frac{42\Lambda L}{(4\pi)^{5/2}}+\cdots.} \tag{13}
\]

The cutoff here is the proper-time cutoff in (10), not the old sharp radial cutoff, so their linear coefficients need not be numerically identical. Equation (13) is a calculated local bulk benchmark, not a fit. It does not include boundary logarithms or power terms, the nonminimal xi-dependent off-shell operator, or the finite Wilson-dependent residue. A complete subtraction must derive those remaining terms from the same regulator and domain.

The physical bulk counterterm delta S=(delta k/4) integral <F_AB,F_AB>, with the positive invariant gauge inner product, is allowed by the very same gauge symmetry. On a constant Wilson background F=0 it is invisible. On theta(x) it shifts the kinetic coefficient. Its finite renormalized value is not fixed by choosing mu*=1/L or by subtracting the divergent part in (13). The reduced theory also permits the gauge-invariant term c_theta(mu)/2 integral tr[(D_mu U)^dagger D_mu U], where U is the Wilson transporter, and boundary terms compatible with the endpoint symmetries. Whether a given reduced term comes from a local parent boundary term must be matched, not inferred from a radial determinant. Thus a finite kinetic normalization condition is indispensable even after all integrals converge.

## 6. Controlled continuum two-point benchmark and the infrared obstruction

For a single real massive scalar with Delta=-partial^2+M(theta), M>0, a common subtraction can be performed exactly. The seagull is momentum-independent, and a Feynman-parameter calculation of the bubble gives

\[
 \Pi(k)-\Pi(0)=\frac{[M'(\theta_0)]^2}{32\pi^2}
 \int_0^1dx\,\log\left[1+
           \frac{x(1-x)k^2}{M(\theta_0)}\right],
\]
\[
             Z_{\rm scalar}
       =\frac{[M'(\theta_0)]^2}{192\pi^2 M(\theta_0)}. \tag{14}
\]

This finite continuum result follows by shifting momentum only after introducing the common Feynman parameter and subtracting at k=0. It validates the factors in (2) and displays a nonlocal form factor rather than guessing a local kinetic term. For M=1.7 and M'=.8, (14) gives 0.000198668987534; direct numerical parameter integration agrees to 5.9e-8 relative. This is a benchmark, not a substitution of a scalar operator for the actual vector/ghost problem.

It also provides a precise warning about enhancement angles. If M(theta)=theta^2, then at every nonzero theta the k->0 derivative equals 1/(48pi^2), whereas at theta=0 the linear mass vertex vanishes and the subtracted two-point kernel is exactly zero. The theta->0 and external-momentum derivative limits do not commute. A mass gap or a more refined light-mode/vertex estimate is therefore needed to assert uniform residue convergence. The earlier uniform angular C2/C3 potential theorems do not resolve this external-momentum issue.

For the actual gauge spectrum, persistent inert zero modes must first be separated from theta-sensitive light modes. At an enhancement angle one should retain the light fields and the nonlocal form factor rather than assign a local residue through an unproved exchange of limits. The same issue must be checked along the shrinking-edge family before transporting any residue lower bound to W=infinity.

## 7. What is now executable, and what is still needed

The new checker runs seventeen meaningful tests: exact external-momentum polynomial reconstruction and inverse jets; independent finite-k and full-determinant checks; seagull and old-Hermitisation negative controls; the physical field/auxiliary quotient identity; off-shell Ward cancellation and its false on-shell simplification; gauge-parameter dependence of the kinetic vertex despite agreement at zero momentum; the actual adjoint bulk heat trace; the controlled continuum scalar benchmark; the finite routing surface term; and the transverse zero-mode obstruction at a proposed gapped reference. Its JSON contains input hashes, actual finite integrands and explicit non-certification of a continuum physical residue.

The remaining required data are concrete: the varying-background continuum domains and boundary scalar/BRST partners; one regulator for physical fields, ghosts, group/B normalization and their measures; control of the full bulk and boundary derivative counterterms in that regulator; implementation of the supplied finite reference condition; and a light-mode prescription at enhancement points. The source already contains enough coefficients to calculate finite momentum vertices. What is missing is the operator and renormalization construction that would make their integrated continuum value a physical kinetic coefficient.

## 8. Use the supplied reference normalization: a conditional finite difference

The programme already supplies the possible matching condition zeta_R(theta_ref)=2, equivalently K_theta=2/L^2 at the reference. A new arbitrary normalization need not be fitted. Once the common subtracted loop difference exists, that condition fixes the remaining constant kinetic counterterm in the minimal pure-Wilson sector. Here is a precise local statement explaining why the difference is a useful target.

Assume the completed bulk, boundary, ghost and B operators have local gauge-covariant domains and a local heat expansion. Assume all other local background fields and their covariant jets are fixed along the constant-angle family, or are jointly conjugated with its boundary tensors. At any bulk point or endpoint y_b choose, on a small patch,

\[
 g_{\theta_0}(y)=\exp[-\theta_0 T(y-y_b)/L].
\]

With the corresponding connection convention, this removes the constant A5 background. It equals the identity at y_b, so it preserves the boundary projectors, Robin/shear tensors and junction embeddings there. At a junction one can use this transformation on the long edge and the identity on the short edge; their vertex values agree. It is independent of spacetime x. Since the perturbation delta A5=delta theta(x)T/L and all its curvatures commute with T, their transformed germs are independent of theta0. Thus the full local operator and boundary germs relevant to the two-derivative coefficient are equivalent for every theta0.

It follows that **every local bulk and boundary short-time counterterm proportional to (partial theta)^2 is theta0-independent under these hypotheses**, including finite local counterterms constructed from the same fixed germs. The general locality of bulk and Robin/mixed boundary coefficients is described in [Vassilevich, sections 4 and 5](https://arxiv.org/pdf/hep-th/0306138). The short-time coefficients cannot see the mismatch between the gauge choices made on disjoint endpoint patches; that mismatch is the global Wilson holonomy.

This is a local-germ theorem. It is not by itself a proof of the needed uniform remainder after taking two external-momentum derivatives. In particular, the current complete vector/ghost boundary domains still need the comparison discussed above. The finite FEM gauge weight uses an inverse Gram matrix and must also be shown to tend to the specified local covariant continuum weight. One cannot assume locality for its unresolved limit merely from a finite Ward check.

Under that domain/locality theorem, the required inserted heat-trace estimates, and an infrared prescription, the supplied matching condition gives the concrete definition

\[
 \boxed{\zeta_R^{(\xi)}(\theta;\mu)=2+
 \lim_{\Lambda\to\infty}\lim_{h\to0}
 \left[\delta\zeta_{h,\Lambda,\mu}^{(\xi)}(\theta)
       -\delta\zeta_{h,\Lambda,\mu}^{(\xi)}(\theta_*)\right].} \tag{15}
\]

The same regulator, measure and subtraction must be used for both terms, with the continuum limit taken before removing the ultraviolet regulator. The tree kinetic coefficient is constant in the current minimal Card; otherwise its reference-subtracted difference must be added. Mu can be removed only on a proved gapped active sector or after retaining its light nonlocal fields. Equation (15) imposes zeta_R(theta_star)=2 exactly. It remains an off-shell coefficient in the fixed xi and field convention, not a pole observable.

There is an analytically useful transverse reference: theta_star=pi/2. Positivity of the transverse quadratic form means a zero mode has covariantly constant edge fields and zero junction penalty, hence junction trace j eta. The long far Dirichlet obstruction for the actual embedding is

\[
 B_\theta=P_D U_\theta j_l,\qquad
 B_\theta^\dagger B_\theta=\frac{\sin^2\theta}{2}
 \begin{pmatrix}1&0&0&0\\0&1&0&0\\0&0&1&-1\\0&0&-1&1\end{pmatrix}. \tag{16}
\]

For sin(theta)!=0 its kernel is the single vector eta=(0,0,1,1), the persistent photon generator L3+R3+X. Its long component is proportional to M12 plus X and commutes with T, so it is inert under the Wilson perturbation. After removing that fixed inert zero mode, compact resolvent gives a positive transverse gap at pi/2. This argument is independent of a momentum grid; the new numerical test checks its matrix transcription. It does not prove a gap for the unresolved full vector/ghost completion. The original theta=0 reference has three additional transverse zero modes. Changing that reference to pi/2 is an explicit rematching choice, not an equality of two previously fixed schemes.

Finally, (15) does not eliminate additional physical functions. A reduced Wilson operator c_W(theta)(partial theta)^2 is nonlocal in the internal coordinate and is not constrained by the local-germ theorem; its reference-subtracted part must be supplied or excluded as part of the completion. Local boundary operators can also produce theta-dependent kinetic terms if a charged condensate, a boundary mass/endomorphism or its covariant normal jets change with theta. For example f(chi(theta))(partial theta)^2, or the kinetic term induced by eliminating a profile chi(theta), survives a single reference condition. Higher-curvature boundary terms contribute on curved backgrounds; at fixed flat curvature they cannot acquire theta dependence from the pure commuting A5 connection alone. Thus the theorem applies to the fixed pure-Wilson local backgrounds specified above, not to an unspecified condensed scalar sector.
