# An interacting boundary completion and a continuum residue theorem

7 September 2026. New unnumbered successor construction. The registration predates the computation. Frozen Cards, engines, earlier certificates and the manuscript are unchanged. The companion checker distinguishes exact rational inequalities, finite transcription checks and the continuum arguments below.

**Result.** The current transverse Robin/shear action has a compact, interacting boundary sigma completion. It adds eighteen boundary Goldstone coordinates and enlarges the junction gauge and ghost domains. Its positive first-order complex reproduces the current transverse operator exactly, with full index eight. A quantitative spectral gap controls its active electroweak sector away from enhancement. For its actual scalar/ghost operator, the reference-subtracted continuum two-derivative coefficient exists at every fixed positive short length; its ultraviolet cutoff remainder is bounded by a constant times the inverse cutoff. This last theorem does **not** establish the differentiated ultraviolet remainder of the full vector–bulk-scalar–boundary-Goldstone Hessian.

## 1. The physical boundary form, including its measure

Use dimensionless lengths in units of the long length L. The actual Card has ell_s=1/4, ell_l=1 and zero tangential gauge coefficients. Its normal electroweak action N is the matrix assembled by `lift_junction_normal_form`. Let rho be the bulk density, O=diag(+I7,-I11) the native junction orientation, and Z=rho^-1 O N O rho^-1. The four long Spin(5)/Spin(4) directions are the kernel of Z and remain Dirichlet at the junction. On the allowed fourteen-dimensional space let Z_R be its positive restriction and let j:R4→R14 be the actual common SU(2)_L,Y embedding, Y=T_R3+X.

For a physical junction connection a, eliminate the common connection eta:

\[
 \frac12 a^T B a
 =\min_\eta\frac12(a-j\eta)^TZ_R^{-1}(a-j\eta),\qquad
 B=Z_R^{-1}-Z_R^{-1}j(j^TZ_R^{-1}j)^{-1}j^TZ_R^{-1}.
 \tag{1}
\]

Thus B is positive semidefinite, ker B=im j and rank B=10. The Euler boundary condition, with E the outward conormal, is

\[
 E+Ba=0.
 \tag{2}
\]

It is equivalent to a+Z_R E=j eta and j^T E=0: substitution in either direction proves the equivalence. The opposite sign is not equivalent and is a checker negative control. Equation (1) is the physical form after the redundant shear coordinates have been removed; it is not the old normal action N itself.

The exact loaded Card inequalities can be checked with rational arithmetic. The allowed restriction of N is strictly diagonally dominant with positive diagonal, and its maximum absolute row sum is below one. All rho entries are at least one. Consequently 0<Z_R<=I. On m=(im j)^perp,

\[
 b^TBb=\min_\eta\|Z_R^{-1/2}(b-j\eta)\|^2\geq\|b\|^2.
 \tag{3}
\]

These inequalities also hold for the exact family rho_short(s)=rho_short(1)/s, ell_s(s)=s/4, 0<s<=1. The rational model means exact scaling of the binary64-loaded base entries; decimal replacements are a separate, equally admissible Card if its inequalities are checked. The companion script does not identify floating eigensolver output with an exact proof.

The action and bulk density are invariant under the common H. Therefore B is Ad(H)-invariant. The checker verifies this exactly after using the integral SO(4) commutator table in the normalized basis. The ten positive eigenvalues at the displayed Card, supplied as diagnostics, are approximately

\[
 3.6969234,\quad3.8442785\ (2),\quad6.0877464,\quad
 9.4674556\ (3),\quad43.1590734,\quad73.4043988\ (2).
\]

The physical Gaussian measure is supplied explicitly. Give bulk fields their L2 metric with density rho, and give the boundary sigma field below its invariant Riemannian volume. In a finite shear parametrization a_bulk=E_par u, choose an orthonormal frame Q of im E_par, E_par T=Q, and an orthonormal frame N_0 of ker E_par. Write u=T x+N_0 n and P_nn=N_0^T P N_0. The normalized auxiliary integral is

\[
 \frac{\sqrt{\det P_{nn}}}{(2\pi)^{r/2}}
 \int dn\,e^{-\frac12(Tx+N_0n)^TP(Tx+N_0n)}
 =e^{-\frac12x^TP_{\rm phys}x},
 \quad
 P_{\rm phys}=T^TPT-T^TPN_0P_{nn}^{-1}N_0^TPT.
 \tag{4}
\]

The remaining integration measure is sqrt(det M_phys) dx, where M_phys=T^T M T is the physical Gram matrix. For a linear change u=(T,N_0)(x,n), its ordinary coordinate Jacobian must also be included if starting with du. Equation (4) explains both the auxiliary determinant and the physical Gram normalization; Ward identities alone do not select them. For this supplied action, the physical Schur form in (4) equals the boundary form (1). The old quartet with only four junction ghost values is not the interacting completion described here.

## 2. Compact nonlinear boundary fields and the dimensional normalization

An electroweak compact covering group is

\[
 G_{b,E}=(SU(2)_{L,s}\times SU(2)_{R,s}\times U(1)_{X,s})
          \times(SU(2)_{L,l}\times SU(2)_{R,l}\times U(1)_{X,l}),
 \qquad H_E=SU(2)_{L,\rm diag}\times U(1)_Y.
 \tag{5}
\]

Choose the circle periods so that the displayed rational Y embedding is closed. The adjoint Card does not select a unique faithful global quotient; (5) is a supplied compact cover. The target G_b,E/H_E has dimension ten. Because B kills h and is Ad(H)-invariant, it defines a positive G_b,E-invariant metric on this target.

Represent a sigma field by U(x) in G_b,E with U~U h(x). Set omega=U^-1(d+A_b)U. A genuine local interacting action is

\[
 S_b=\frac{\alpha}{2L^2}\int_X\omega_\mu^T B\omega^\mu,\qquad
 S_{\rm bulk}=\sum_e\frac{\alpha\rho_{e,\rm Card}}{4L}
                    \int_{X\times I_e}F^a_{MN}F^{aMN}.
 \tag{6}
\]

The inhomogeneous term h^-1 dh in omega is killed by B. Under a boundary gauge transformation A_b→g A_b g^-1−dg g^-1 and U→g U, omega is unchanged. Thus the action is gauge invariant before linearization. In unitary gauge U=1 it is exactly (1). Expanding the Maurer–Cartan form gives nonzero cubic and quartic interactions; this is not an assignment of independent free Stueckelberg fields to eigenvalues. With C^TC=B and chi=-C pi near U=exp pi, the quadratic boundary term is one half the norm squared of d chi−C A_b. No radial Higgs field or ultraviolet radial completion has been selected.

The Card explicitly defines its bulk gauge coordinate as edge_length/g5_squared. Its literal normalization is alpha=1. More generally (6) gives

\[
 \frac1{g_{5,e}^2}=\frac{\alpha\rho_{e,\rm Card}}L,
 \qquad f_b^2=\frac{\alpha B}{L^2}.
 \tag{7}
\]

Since the long density is one, alpha=L/g5,long^2 and f_b^2=B/(g5,long^2 L). At alpha=1, g5,long^2=L and the smallest electroweak metric scale is f_min≈1.9227/L. Choosing alpha other than one preserves the linear operator after a common rescaling but changes the literal action, interaction strengths and tree residue; it is additional matching data. It must not be described as an unfixed common coefficient already absent from the Card.

The boundary sigma model is an effective theory. Its derivative loop expansion requires E^2 times the largest target sectional-curvature scale to be small compared with 16 pi^2. The familiar 4 pi f estimate is dimensional power counting, not a computed cutoff for this anisotropic target. A simultaneous PQ or other high threshold requires a compatible hierarchy or a separate ultraviolet completion. Its invariant volume also generates local measure vertices in nonlinear coordinates; those cannot be discarded when computing the complete interacting Hessian.

The colour extension uses G_b,c=SU(3)_s×SU(3)_l, H_c=SU(3)_diag and the actual octet normal matrix [[.20,.03],[.03,.24]], with the same density/orientation conversion and (1), tensor the octet identity. It supplies eight further Goldstone coordinates. The full allowed junction Lie algebra has dimension 30 and common SM algebra dimension 12: the compact target has dimension 18. The short six leptoquark directions and long four coset directions have zero normal coefficients and geometric Dirichlet values at the junction. Their complements are Lie subalgebras, so imposing these boundary reductions is compatible with nonlinear gauge transformations. There are no Goldstone fields for those geometric Dirichlet directions in this construction.

If the existing H-invariant fermion junction bilinears are included in the enlarged gauge theory, they must be dressed by U, or defined as equivariant maps of the associated coset bundles. Their old numerical matrices may be the unitary-gauge values, but the dressed action has additional Goldstone–fermion vertices. Compatible global representations and these mixed vertices are required inputs to the joint interacting reduction; they are not inferred from the adjoint Gaussian Card alone.

The local dressing itself is explicit. For each boundary representation R_i of G_b set Psi_hat_i=R_i(U)^-1 Psi_i, and replace an old H-invariant bilinear by the identical bilinear in the hatted fields. Left G_b transformations cancel. Changing the representative U→Uh sends each hatted field to R_i(h)^-1 Psi_hat_i, under which the original H-invariant contraction is unchanged. This also works for Majorana contractions using the appropriate transpose. It retains the numerical matrices at U=1 and fixes their sigma vertices. Global representation and fermion-domain compatibility remain separate requirements.

## 3. A local BRST action and the closed Hilbert complex

For the convention in (6), use sA=Dc, sc=−[c,c]/2 and sU=−cU; also s bar(c)=b and sb=0. These obey the usual nilpotent gauge algebra. Bulk ghosts take values in the allowed product algebra at the junction, not only in the diagonal H. Gauge fixing is BRST exact, s Psi. The geometric Dirichlet reductions apply to ghosts as well. The general action-derived interval-boundary method is discussed by [Csaki, Grojean, Murayama, Pilo and Terning](https://arxiv.org/abs/hep-ph/0305237); the matching of the present coefficients is the independent calculation (1)–(7).

Here is a closed positive complex for the quadratic action about the constant background A5=theta T/L, U=1 and A_mu=0. It also specifies the measure independently of coordinates. In Card units put

\[
 \mathcal H_0=\bigoplus_e L^2(I_e,\mathfrak g_e;\rho_e),\qquad
 \mathcal H_1=\bigoplus_e L^2(I_e,\mathfrak g_e;\rho_e)\oplus\mathbb R^{18},
 \qquad d_\theta f=(D_{y,\theta}f,C\gamma_Jf).
 \tag{8}
\]

The finite factor uses orthonormal Goldstone coordinates; C incorporates (1) in the dimensionless energy form. Dom d consists of H1 edge functions satisfying just the geometric Dirichlet constraints: six short leptoquark values at J, four long coset values at J and at the long far endpoint. The allowed junction traces are independent product-algebra values. All other far values are free. Trace is bounded on H1, and the graph norm is equivalent to its H1 norm, so d is densely defined and closed. Integration by parts gives

\[
 d_\theta^\dagger(v,\chi)=-D_{y,\theta}v,\qquad
 P_{\rm allow}(n\rho v+C^T\chi)|_J=0,
 \quad P_{\rm allow}n\rho v|_{\rm far}=0.
 \tag{9}
\]

The sign in (9) is fixed by the outward normal. There is no extra condition on the boundary complement whose test values were Dirichlet. Thus A0=d†d has exactly (2), the actual current transverse operator. A1=dd† supplies its local bulk-scalar/boundary-Goldstone partner. Both are nonnegative self-adjoint with compact resolvent. The first-order block Q=[[0,d†],[d,0]] is self-adjoint. Its index calculation is an instance of the finite-vertex first-order graph construction studied by [Olaf Post](https://arxiv.org/abs/0708.3707); closedness, the actual adjoint condition and the counts here follow directly from (8)–(9).

In background Feynman gauge the invariant quadratic form is

\[
 \frac14\|\partial_\mu A_\nu-\partial_\nu A_\mu\|^2
 +\frac12\|\partial_\mu\chi-d_\theta A_\mu\|^2,
 \qquad G=\partial_\mu A_\mu-d_\theta^\dagger\chi.
 \tag{10}
\]

The gauge-fixed blocks are −partial_X^2+A0 on each vector component, −partial_X^2+A1 on the scalar space, and −partial_X^2+A0 on the complex ghosts. This proves a positive elliptic **constant-background** complex in the operator sense; it does not assert that every nonlinear background Hessian is positive. The bulk principal symbol and the ordinary A0 mixed boundary problem are strongly elliptic. A separate hybrid boundary analysis is required for the full varying-background A1/vector operator. BRST invariance is not a replacement for that test; [Moss](https://arxiv.org/abs/1301.0717) provides explicit reasons to distinguish the two questions.

For varying theta(x), the full action includes the usual Yang–Mills curvature vertex proportional to −2 ad(F_mu5), and the p-dependent vertices and seagulls must be varied together. The exact off-shell Ward identity is S_,IJ R^J_a+S_,J R^J_a,I=0, not S_,IJ R^J_a=0 on an arbitrary background. For a general sigma background the covariant Jacobi Hessian contains −R_target(eta,D_mu U)D^mu U, as well as potential and mixed gauge terms. At U=1,A_mu=0 that background sigma derivative vanishes, but it need not vanish in the joint reduction. No flat-target Hessian is asserted for arbitrary coupled backgrounds.

## 4. Index, light scalar fields and an explicit active gap

The derivative on an interval with d bulk components has index d before boundary value constraints. Each independent Dirichlet constraint reduces it by one; adding a finite target space of r Goldstones reduces it by r. Hence

| Sector | Bulk components | Dirichlet constraints | Goldstone coordinates | index d |
|---|---:|---:|---:|---:|
| Electroweak | 18 | 8 | 10 | 0 |
| Colour | 16 | 0 | 8 | 8 |
| Leptoquark | 6 | 6 | 0 | 0 |
| Full | 40 | 14 | 18 | 8 |

Equivalently solve d f=0 by parallel transport and impose the endpoint values. For theta outside pi Z the electroweak kernel is the photon, dimension one; at theta in pi Z it is dimension four. Equation (9) gives the same electroweak kernel dimension for d†. At generic theta the scalar kernel is the Wilson direction T, with zero boundary-Goldstone coordinate. Colour has h0=8,h1=0; leptoquarks have neither. Thus the full generic light content is h0=9,h1=1, and the enhanced content h0=12,h1=4. Most of the eighteen boundary coordinates are gauge partners, not eighteen additional light scalars. In particular

\[
 K_{A1}(t)-K_{A0}(t)=-8.
 \tag{11}
\]

On a product curved base the compatible gauge heat is therefore (K_X,1−K_X,0)K_A0−8K_X,0, not an absolute tower with all scalar zero modes silently removed. The index term cancels between angles.

There is a useful gap with no sampled spectral premise. In the electroweak sector let |sin theta|>=sigma>0. On the complement of the fixed photon kernel, uniformly in 0<s<=1,

\[
 A0\geq\delta_\sigma I,\qquad
 \delta_\sigma=\left(\frac8\sigma+\frac3{\sqrt2}\right)^{-2}.
 \tag{12}
\]

Proof: write the junction trace b=j eta+r, r perpendicular to im j. If the quadratic energy is E, (3) gives ||r||<=sqrt E. Long transport to its Dirichlet far projection gives ||P_D U_theta j_l eta||<=2 sqrt E. The actual adjoint algebra gives exactly

\[
 (P_DU_\theta j_l)^T(P_DU_\theta j_l)
 =\frac{\sin^2\theta}{2}
 \begin{pmatrix}1&0&0&0\\0&1&0&0\\0&0&1&-1\\0&0&-1&1\end{pmatrix}.
 \tag{13}
\]

Thus ||eta_active||<=2 sqrt(2) sqrt(E)/sigma, while ||j||=2. The integrated maximum bulk density times length is at most two across the two electroweak edges. The covariant fundamental theorem of calculus bounds the remaining bulk L2 error by sqrt(E/2), since the longest edge has length one. Distance to the photon line is consequently at most (8/sigma+3/sqrt2)sqrt E. Orthogonality proves (12). The positive spectrum of A1 is paired with A0, so the same bound holds after removing its fixed Wilson kernel. At sigma=1 this gives delta>=0.0097617, a conservative bound, not the first eigenvalue. Both fixed zero modes commute with T and are annihilated by theta vertices; removing them does not alter those inserted traces. Colour and leptoquarks are theta independent.

## 5. Continuum inserted control before removal of the cutoff

The first-order domains in (8)–(9) are independent of theta and

\[
 Q_\theta=Q_0+\theta\mathbb V,\qquad\|\mathbb V\|\leq1
 \quad(L=1).
 \tag{14}
\]

Only the long bulk derivative changes; the trace map and Goldstone factor do not. It is not necessary to assume that the squared A1 domain is independent of theta. For A0 it is independent here: P_allow ad(T) P_allow=0 at the long endpoints, so the theta term drops from the projected conormal condition. Boundary-domain statements are made in the fixed physical L2 measure of section 1.

Removing the connection by orthogonal transport, relaxing all value constraints and dropping the positive boundary form bounds the A0 eigenvalues below by direct Neumann interval spectra. Hence for the full Card family

\[
 K_{A0}(t)\leq40+\frac{21\ell_s+19}{2\sqrt{\pi t}},\qquad
 \operatorname{Tr}e^{-tQ^2}\leq80+\frac{21\ell_s+19}{\sqrt{\pi t}}.
 \tag{15}
\]

This estimate is independent of the size of B_s. With R=(p^2+Q^2)^-1, p>0, it also gives Tr R<=80/p^2+(21 ell_s+19)/p by integration in t. A first variation of Q^2 is the quadratic-form anticommutator {Q,V}; it need not be treated as a bounded operator. Its useful estimates are

\[
 |P'[u,v]|\leq\|V\|(\|Qu\|\|v\|+\|u\|\|Qv\|),\quad
 P''=2V^2,
 \quad\|R^{1/2}P'R^{1/2}\|\leq\frac{2\|V\|}{\sqrt{p^2+\delta_\sigma}}.
 \tag{16}
\]

The last estimate is on the active space. Expanding the two terms in the form anticommutator and using ||Q R^(1/2)||<=1 yields the Hilbert–Schmidt bound ||R^(1/2)P'R^(1/2)||_2^2<=4||V||^2 Tr R. These inequalities, (15), and the gap justify the Duhamel/resolvent two-point traces with any common positive proper-time cutoff. External momentum derivatives add resolvents and at most polynomial base momenta. Their large-time remainders are bounded by a polynomial times exp(−delta_sigma t/2), using K(t)<=exp(−delta_sigma t/2)K(t/2) on the active space. They give genuine continuum finite-cutoff control for this completion, not convergence inferred from a mesh. They do not by themselves remove a five-dimensional ultraviolet divergence.

## 6. A proved reference-subtracted scalar/ghost residue

This section concerns the **actual** P_theta=−partial_X^2+A0(theta(x)) factor, including its Robin matrix (1), not a comparison model. It is the ghost/scalar-Laplacian determinant building block. The physical bulk-scalar/boundary-Goldstone partner is A1; the scalar weight below does not claim to compute that varying-background operator. Give the A0 determinant weight w (w=1/2 for one real scalar building block, w=−1 for a complex ghost). Use dimensionless external momentum k=p_external L, theta(x)=theta0+epsilon cos(k x1), and define the coefficient per base volume

\[
 H_2(t;\theta_0)=[\epsilon^2 k^2]\operatorname{Tr}e^{-tP_\theta}.
 \qquad
 \zeta_{w,\Lambda}(\theta_0)=-4w\int_{\Lambda^{-2}}^\infty
                         \frac{dt}{t}\,H_2(t;\theta_0).
 \tag{17}
\]

The factor four follows from Gamma=(zeta/2)int(partial theta)^2 and the cosine average. A common infrared regulator can be included, then removed on an active gapped arc by (12). Fixed inert zero modes have zero insertion and contribute nothing to (17).

Here P is a Laplace-type operator on each five-dimensional cylinder with local mixed Dirichlet/Robin conditions at its endpoints. Several incident edge fibres form the finite vector bundle at the junction; multiplying by the constant density square roots makes the Robin matrix symmetric. Near a junction all edge collars have the same principal normal operator, so the finite coupling is an ordinary matrix Robin condition. There is no boundary kinetic term in A0. The local heat expansion and its parameter-differentiated remainder therefore apply. These hypotheses, the Lopatinski condition and the coefficients through a5 are established for this class in [Branson, Gilkey, Kirsten and Vassilevich](https://arxiv.org/abs/hep-th/9906144). Applying its local parametrix on fixed collars and then differentiating smooth compact parameter families gives a uniform remainder on each fixed-s compact theta arc. The required derivative is a finite smooth-background jet: it can equivalently be extracted from two external-momentum insertions by Duhamel's formula.

For the noncompact flat base, the external-momentum derivative is justified at the kernel level: differentiating its Fourier factor twice inserts the squared tangential separation. Multiplication of a Gaussian heat bound by that separation squared is bounded by a constant times t times a Gaussian with a larger fixed width. The differentiated collar parametrix and its remainder thus retain the stated heat order after the k^2 coefficient is extracted. The result is per unit base volume; it does not assume that a continuously varying Fourier momentum is periodic on a fixed torus.

For this commuting Wilson perturbation the first possible two-derivative bulk term is a4, and the first boundary term is a5. In a collar of each endpoint, gauge away the constant theta0 using exp(−(y−y_endpoint)theta0 T), which equals the identity at that endpoint. This leaves the projectors and B unchanged there, and leaves the perturbation delta theta T unchanged everywhere in the collar. Bulk local jets have the same property. Every local coefficient of the two-derivative response is consequently independent of theta0. This uses locality and commutation, not a trace of a constant spectrum. In particular

\[
 H_2(t;\theta)=c_4(s)t^{-1/2}+c_5(s)+r(t;\theta,s),
 \quad |r(t;\theta,s)|\leq C_{J,s}t^{1/2},\quad0<t\leq t_0,
 \tag{18}
\]

uniformly on a compact arc J. Coefficients below a4 have no two-derivative invariant for these fixed projectors, boundary forms and flat pure-connection background. All s-dependence in (18) is retained; (15) alone is not a uniform-s differentiated parametrix bound.

Take theta and theta_ref in a common compact region away from enhancement, for example an arc containing pi/2. Equation (18) gives the explicit subtraction and remainder

\[
 \begin{split}
 \Delta\zeta_w(\theta,\theta_{\rm ref})
  &=-4w\int_0^\infty\frac{dt}{t}
       [H_2(t;\theta)-H_2(t;\theta_{\rm ref})],\\
 |\Delta\zeta_w-\Delta\zeta_{w,\Lambda}|
  &\leq\frac{16|w|C_{J,s}}{\Lambda},\qquad\Lambda^{-2}\leq t_0.
 \end{split}
 \tag{19}
\]

The numerical constant C_J,s has not been certified, but its finiteness and the convergence order are proved by the stated ordinary mixed-boundary expansion; the factor 16 allows both remainders in (18). Thus a continuum relative residue exists for this actual sector. A finite mesh is unnecessary for the existence statement. Equation (19) is not a numerical prediction for its value.

There is a stronger finite-order corollary. The endpoint-centred gauge transformation fixes all local theta0 jets, not just those appearing in a4 and a5. Applying the differentiated ordinary mixed-boundary expansion to any specified finite order shows that, for every positive integer N, there are finite constants C_(N,J,s) and t_(N,J,s)>0 with

\[
 |H_2(t;\theta)-H_2(t;\theta_{\rm ref})|\leq C_{N,J,s}t^N,
 \qquad
 |\Delta\zeta_w-\Delta\zeta_{w,\Lambda}|
 \leq\frac{4|w|C_{N,J,s}}{N}\Lambda^{-2N}.
 \tag{19a}
\]

The second inequality holds when Lambda^-2 is at most t_(N,J,s). The constants depend on the requested order; no common exponential remainder, numerical constant, or uniform s→0 bound is asserted. The explicit low-order bound (19) remains sufficient for the existence proof.

For orientation, in an eigenbasis of A0 at a fixed gapped angle the scalar bubble has the exact finite-mode form

\[
 \Pi(k)-\Pi(0)=\frac1{32\pi^2}\sum_{ij}|(A0')_{ij}|^2
 \int_0^1 dx\,
 \log\left(1+\frac{x(1-x)k^2}{x\lambda_i+(1-x)\lambda_j}\right)
 \tag{20}
\]

for one real scalar. The seagull is independent of k in this factor and cancels in the displayed difference. A0' is differentiated on the common physical Hilbert space and domain, including its differential connection vertex. The infinite internal sum needs the common heat prescription of (17)–(19); termwise unregulated subtraction is not licensed. Formula (20) provides an actual continuum form-factor representation with the correct noncommuting eigenvalue denominator, rather than substituting a constant-angle Hessian for a residue.

## 7. Matching, counterterms and what is still missing

Within the supplied pure Wilson background and fixed local coefficients, the divergent local two-derivative coefficients in this scalar/ghost sector are common to all theta and cancel in (19). One may set a finite reference value and write

\[
 \zeta_{w,R}(\theta)=\zeta_{w,R}(\theta_{\rm ref})
                         +\Delta\zeta_w(\theta,\theta_{\rm ref}).
 \tag{21}
\]

If the programme's earlier convention zeta_R(theta_ref)=2 is imposed on the **complete rematched theory**, the analogous full formula is 2+sum of its renormalized relative contributions. The full formula remains conditional on the missing vector–Goldstone hybrid residue theorem and the other coupled sectors. It is not obtained by assigning the number two separately to the ghost or scalar contribution. A reference away from enhancement avoids confusing kernel changes with an infrared-normalization condition; changing the old massless reference is a finite rematching choice.

The local cancellation theorem applies to the fixed pure Wilson family. Additional local operators whose coefficients or backgrounds vary, sigma-target curvature with nonconstant U, condensed boundary matter, or independent bulk and boundary higher-derivative operators can change the kinetic response. A finite Wilson-line-dependent function multiplying (partial theta)^2 is nonlocal along the graph and is further Wilsonian matching data. Ward symmetry alone does not remove it. The full sigma Hessian and its nonlinear measure also generate local target-metric and curvature counterterms. Their complete coupled-background analysis is not covered by (18).

The new checker passes twenty-one finite/exact checks: positivity and H-invariance of the loaded Card, exact Robin/shear equivalence, rank-ten factorization, its physical Schur form, paired electroweak complexes on two meshes and three angles, colour index/light fields, the analytic far-obstruction formula, inert zero-mode insertions, and negative controls for the wrong sign and an inadmissible target metric. It does not compute the full renormalized residue or certify a physical pole. The full interacting compact action, positive constant-background domain and the restricted continuum theorem are established additions. The unresolved hybrid ultraviolet estimate is a specific next mathematical task, not a reason to reuse the old sampled quartet certification.

An independent adversarial review checked (8)–(19), including the domain signs, index, gap factors, Hilbert–Schmidt estimate and the factor sixteen in the cutoff remainder. It found no substantive error and confirmed the all-finite-order local cancellation used in (19a). This is a mathematical review record, not an additional numerical certification of unknown constants.
