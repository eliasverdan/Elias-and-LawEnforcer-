# A collective far-vertex kinetic contribution to the second mass

9 September 2026. New candidate only. The old S2 action, Card, coefficient potential and historical audit files remain unchanged. Inputs are registered in `FLAVOUR_LOCALITY_CANDIDATE_2026-09-09.json`. This note derives the scalar sector, actual symmetrized vertex, and isolated projected mass insertion. The independent `FLAVOUR_LOCALITY_GRAPH_KERNEL_2026-09-09_CHECKS.py` and its result supply the full far-source Green function, its convergence checks and normalized numerical integral. The author checker/result under this note's prefix contain eighteen exact controls.

The candidate uses the existing Hermitian kinetic fields at the **same short far vertex**: `H_F,PsiL` and `H_F,PsiR`. It does not move the right bridges out of the junction or add a particle. Instead, it imposes a new graph-local action restriction: the short far flavour backgrounds cannot be inserted directly into junction coefficient maps. The far Pati–Salam gauge representations `(4,2,1)` and `(4,1,2)` forbid a local short-far left/right mass. A mixed contribution must propagate to the existing junction bridge and through the actual Wilson-sensitive long graph. These restrictions replace the old global flavour target potential and exclude independent flavour-sensitive bilocal matching; they are not properties proved for unchanged S2.

## 1. A local, bounded scalar potential with calculable mixed covariance

Use canonical Hermitian fields `Phi_a=M_F H_F,a`, with kinetic term `Tr(dPhi_a dPhi_a)/2`, for `a=A,B`. Let

\[
 p_a=\operatorname{Tr}\Phi_a^2-h_a^2,\qquad
 V=\sum_{a=A,B}\left[\lambda_a\operatorname{Tr}(\Phi_a^2-h_a\Phi_a)^2
       +\eta_a p_a^2\right]+\kappa p_Ap_B,
 \tag{1}
\]

where `h_a,lambda_a,eta_a>0` and `kappa²<4 eta_A eta_B`. Every term is local at the short far vertex. The cross term is a product of two family singlets, so it respects independent conjugation transformations of the two Hermitian fields. The potential is bounded below: its p quadratic form is positive, and the remaining trace squares are nonnegative.

Every zero has `Phi_a=h_a C_a`, where `C_a²=C_a`, `C_a^dagger=C_a`, and `Tr C_a=1`. Indeed the trace-square constraint makes each Hermitian eigenvalue either zero or h_a, while p_a=0 forces exactly one nonzero eigenvalue. Thus (1) selects a rank using singlet scales, without inserting three target eigenvalues. It does not select the orientation of C_a relative to the rank-one junction bridge.

At such a zero, write the canonically normalized radial fluctuation as `delta Phi_a=phi_a C_a`. The full nine-real-coordinate Hessian of each separate potential has four orbit zeros, four eigenvalues `2 lambda_a h_a²`, and one radial eigenvalue

\[
 m_a^2=2(\lambda_a+4\eta_a)h_a^2. \tag{2}
\]

The radial direction is orthogonal to the other Hessian eigenspaces. The mixed Hessian from (1) acts only on the two radial directions and has entry

\[
 \mu_{AB}^2=4\kappa h_Ah_B. \tag{3}
\]

Consequently their exact Euclidean covariance is

\[
 D_{AB}(q)=-\frac{4\kappa h_Ah_B}
 {(q^2+m_A^2)(q^2+m_B^2)-16\kappa^2h_A^2h_B^2},
 \qquad
 D_{AB}^{(1)}(q)=-\frac{4\kappa h_Ah_B}
 {(q^2+m_A^2)(q^2+m_B^2)}. \tag{4}
\]

Here the superscript (1) denotes the term linear in kappa. The diagonal scalar covariances have no linear-kappa correction. The positivity condition on (1) implies a positive radial mass matrix. Four orbit modes per Hermitian field remain physical in this local scalar subsystem; graph interactions may generate an orientation potential. They must not be removed as family gauge modes.

For the registered witness, `h_A=h_B=1`, `lambda_A=lambda_B=eta_A=eta_B=0.1`, `kappa=0.01`, so `m_A²=m_B²=1` and `mu_AB²=0.04`. The primary radiative calculation uses `D_AB^(1)=-0.04/(q²+1)²`. The exact covariance in (4), if evaluated for comparison, differs first at cubic order in kappa.

## 2. The derivative term fixes a nonzero vertex at zero external momentum

The actual source action is the symmetrized term in `FOUNDATION_ACTION_GRAPH_2026-09-07.md`, equation (14), and its equation (16) contains

\[
 iK s^\mu D_\mu x+\frac i2(D_\mu K)s^\mu x. \tag{5}
\]

For a scalar insertion carrying momentum `q-p`, the first term supplies the incoming fermion momentum p and the second supplies `(q-p)/2`. Therefore the scalar vertex is

\[
 V_a(p,q)=\frac i2 K'_a\,s\mathord\cdot(p+q),
 \qquad V_a(0,q)=\frac i2K'_a\,s\mathord\cdot q. \tag{6}
\]

It does **not** vanish at p=0. Dropping the derivative of K would wrongly remove this vertex, or replacing it by a one-sided derivative would change its factor.

The exact radial derivative of the positive kinetic map is

\[
 K_a=L_0\exp(\Phi_a/M_F),\quad
 \bar K_a=L_0\exp(h_aC_a/M_F),\quad
 K'_a=\frac{L_0}{M_F}e^{h_a/M_F}C_a. \tag{7}
\]

The calculation is deliberately organized to leading order in `1/M_F²`, keeping h_a and the scalar masses fixed. Thus `K'_a=L0 C_a/M_F+O(M_F^-2)` and the fermion Green function and external norm can consistently be evaluated at universal `K=L0 I`. Corrections from the nonuniversal static kinetic backgrounds enter this two-vertex diagram at relative order `h_a/M_F`. This does not pretend that a nonzero Hermitian reference has exactly universal K. The registered `M_F=100` makes this an explicit small-background expansion, not an empirical calibration.

## 3. The full graph kernel and the isolated linear-kappa term

Let `G_AB^mass(q)` denote the scalar chirality-changing coefficient of the **full** far-source fermion Green function between short Psi_L and short Psi_R, with the actual source polarizations and positive endpoint coefficients. It must include the junction bridge, long Wilson reflection, and all internal graph modes. Let `X_A,X_B` be the far source values of the massless external modes, normalized in the augmented bulk plus endpoint Hilbert norm.

The one-loop inverse-propagator insertion is the usual contraction `-int V_A G V_B D_AB`. In the Euclidean convention with inverse Dirac operator `i slash p+M`, the two i factors in (6) turn its scalar mass numerator into `+q² G_AB^mass/4`. Thus the projected insertion has the form

\[
 \delta m_{AB}^{(1)}=
 \frac{L_0^2}{M_F^2}\int\frac{d^4q}{(2\pi)^4}
 \frac{q^2}{4}D_{AB}^{(1)}(q)\,
 X_A^\dagger C_A G_{AB}^{\rm mass}(q)C_B X_B.
 \tag{8}
\]

Changing endpoint or Dirac mass phase conventions changes a reported signed matrix entry consistently, not its nonzero singular value. One must not replace this Green function by a chosen light pole or assume it is positive: the actual Robin/Wilson factor can change sign with q. With radial four-momentum integration, the combined measure and vertex factor are `q^5 dq/(32 pi²)` before the scalar covariance, source values and family projection.

The ultraviolet decay comes from propagation between the far flavour insertions and the junction/Wilson mass conversion, not from a family cutoff. The actual shortest chirality-changing route includes the long Wilson-sensitive reflection; it is not justified to substitute merely a short-edge separation without computing the kernel. Infrared convergence must use the mass-changing heavy channel of the full resolvent, rather than an unprojected massless trace pole. The independent graph audit verifies those properties for the registered witness.

At this order and linear in kappa, (8) is an isolated diagram class. The two external massless chiral states have support in different short multiplets, so one scalar vertex is needed on each. AA or BB scalar diagrams cannot produce this external LR entry. Diagonal scalar covariances have no linear-kappa term. A kinetic seagull is proportional to the external momentum and vanishes at p=0, and there is no mixed `phi_A phi_B` derivative of either individual K map. Renormalized radial one-point conditions can shift a local K reference, but that shift is also a kinetic term at zero external momentum. There is consequently no omitted linear-kappa kinetic seagull which cancels (8). This isolates the specified coupling coefficient, not every diagram of the complete interacting theory.

## 4. Rank projection and external normalization

Use the registered occupied-family projector `Y=P3`. In its `(family 2,family 3)` slice take

\[
 C_A=C_B=\frac12\begin{pmatrix}1&1\\1&1\end{pmatrix},\qquad
 P_0=\begin{pmatrix}1&0\\0&0\end{pmatrix}.
\]

Then

\[
 P_0C_A Y C_B P_0=\frac14P_0. \tag{9}
\]

At the universal reference the complete chirality-changing Green function factors in the family direction Y; the independent graph result supplies its scalar coefficient. By contrast `P0(A_LY+YA_R)P0=0` for arbitrary A_L,A_R. The new insertion is therefore a rank-growing contribution, not ordinary factorized wavefunction running. The active two-family determinant of `Y+t P0 C_A Y C_B P0` is t/4. Alignment of either C with Y kills the projected contribution, as does vanishing kappa or either graph communication bridge.

The normalized physical mass is not the unnormalized entry (9). For zero bulk masses and unit endpoint kinetics in the registered graph, the right external short zero mode has norm squared `Z_R=2.25`. The left mode also includes its long-graph admixture, giving

\[
 Z_L=2.25+g_L^2\frac{\sin^2(\theta/2)+2}{\cos^2(\theta/2)}. \tag{10}
\]

Thus if the graph audit defines `I=int_0^infty dq q^5 D_AB^(1)(q) G_heavy(q)/(32 pi²)` in L0=1 units, its physical projected entry is `I/[4 M_F² sqrt(Z_L Z_R)]`. The fixed witness gives the numerical diagnostics `I=7.1055063051252737e-10`, `Z_L=2.2789533923122857`, and `delta m22=7.84469489372623e-15/L0`. The separate graph checker proves strict positivity with directed intervals and an analytic ultraviolet-tail bound, rather than relying only on a floating-point quadrature sign; these rounded diagnostic values are not themselves directed bounds. Equation (10) and the integral are supplied and independently checked by the actual graph calculation; the scalar checker here does not replace that domain proof. Using the exact scalar covariance instead of its linear-kappa part increases this integral by about 0.120156 percent for the witness; that higher-order comparison does not alter the definition of the isolated coefficient.

There is no extra factor of two for the mixed scalar: the two permutations of the A/B vertices cancel the perturbation expansion's `1/2!`. An ordered external LR entry has one AB covariance; its RL Hermitian conjugate is not a second contribution to the same entry. There is no closed fermion loop spin trace, no lepton color multiplicity, and no additional family trace. The family factor is precisely the projected `1/4` in (9).

## 5. Why a field redefinition does not erase this test

A kinetic field redefinition can move derivative interactions into other vertices. It cannot justify dropping them. Already for a commuting four-dimensional kinetic factor `K(phi)`, canonical normalization changes a fixed mass into `K_L(phi)^(-1/2) M K_R(phi)^(-1/2)` and produces scalar-dependent mass vertices and seagulls. For the actual graph, changing only the far source variable additionally changes its trace embedding and conormal coupling to the bulk. Omitting those transformed terms changes the action.

There is no constant chiral symmetry protecting the targeted second-family mass while also preserving Y and both nonaligned far kinetic backgrounds. The untouched first-family direction is a separate remaining kernel. The rank of a mass matrix at every fixed classical scalar value is not a Ward identity for the scalar-integrated two-point function. A complete admissible field redefinition must reproduce the projected on-shell coefficient. Our calculation keeps the original symmetrized action and all terms at the isolated linear-kappa, leading-`M_F^-2` order, where the direct seagull checks above apply.

## 6. What this witness does and does not establish

The finite result is conditional on a genuinely graph-local microscopic flavour prescription. The previous S2 class admitted X-local but graph-nonlocal matching; a free flavour-sensitive nonlocal mass coefficient could reproduce (8) with an arbitrary finite value. Such a coefficient must be excluded by the new locality restriction or computed in a specified local parent. Local Pati–Salam invariance at the short far vertex and locality at the junction then forbid a counterterm containing both far projectors and the junction bridge at one point. Local subdivergences still require ordinary symmetry-preserving renormalization.

This is a fixed rank-lift witness, not a selected physical vacuum or a mass fit. The relative orientation in (9), h_a, M_F, bridge values, and scalar couplings are declared inputs. The local potential (1) selects ranks and radial scales but does not select the relative orientations. Full graph loops may produce an orientation force; it must be solved before calling the reference a coupled vacuum. Kappa is not asserted to be selected, generated, or technically natural by itself. The large-M_F decoupling expansion and finite nonlocal propagation control the displayed coefficient; they do not protect the scalar singlet hierarchy or establish all-sector quantum closure.

The remaining first-family kernel is not lifted by (9). A third mass and relative quark/lepton orientations need additional controlled structure. Small perturbations of a rank-one spectrum can cause order-one rotations within its degenerate light subspace; only mixing with a genuinely gapped occupied family is uniformly suppressed. No observed mass ratio or mixing angle has been used to choose the witness.

Run `python audits/FLAVOUR_LOCALITY_RADIATIVE_MASS_2026-09-09_CHECKS.py` for the eighteen scalar/vertex/rank controls, and run the separate graph checker for the normalized finite integral. This division keeps the exact local scalar algebra distinct from the complete internal propagator calculation.
