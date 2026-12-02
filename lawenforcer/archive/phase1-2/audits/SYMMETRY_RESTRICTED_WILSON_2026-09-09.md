# Family symmetry, Wilson selection and residual spectral freedom

9 September 2026. New unnumbered successor to the [completed local-parent test](LOCAL_PARENT_NEUTRAL_VACUUM_2026-09-09.md). The [main registration](SYMMETRY_RESTRICTED_WILSON_2026-09-09_REGISTRATION.md) preceded the parameter scan; the [residual-freedom registration](SYMMETRY_RESTRICTED_WILSON_2026-09-09_RESIDUAL_REGISTRATION.md) separately preceded the follow-up comparisons. Historical actions and results remain unchanged. No Gate 762 or empirical prediction is promoted.

**Result.** A common unbroken family symmetry reduces the allowed boundary background data from 312 real coordinates to 30 and forces exact family degeneracy. It leaves enough independent singlet bridge freedom to change a charged spectral ratio while preserving the same locally stable Wilson endpoint. The selected symmetric slices have no sampled interior minimum. This rules out this restriction as a sufficient route to the requested realistic vacuum-and-relation chain, while supplying exact formulas that expose the remaining freedom.

The most direct comparison changes only the allowed up bridge lambda_u. With all other bridges equal to1 and the common kinetic length kappa=.1, theta=pi stays locally stable and lowest at the seventeen registered angles. Yet the first positive up/charged-lepton graph-pole ratio changes from approximately **0.840033** to **1**. This is a comparison of tree spectra in the selected phase, with one-loop static angular stability; it is not a measured quark/electron ratio or a complete quantum-pole prediction.

## 1. The restriction and the input count

Impose a constant common U(3) transformation on the original physical Dirac-family triplets. It commutes with the existing gauge representations and acts without exchanging graph vertices or distinct multiplet kinds. Select an unbroken background through the invariant positive support-local coefficient potentials described in the [symmetry audit](SYMMETRY_RESTRICTED_WILSON_2026-09-09_SYMMETRY.md).

At that background all ordinary family kinetic and Dirac-bridge matrices are scalar:

\[
K_a=k_aI_3,\qquad B_r=\lambda_rI_3.
\]

On the actual all-left sterile source space, the representation is diag(U*,U), so

\[
K_N=\operatorname{diag}(k_{Nh}I_3,k_{Nl}I_3),\qquad
M_N=\begin{pmatrix}0&\lambda_NI_3\\\lambda_NI_3&0\end{pmatrix}.
\]

Both same-sector Majorana blocks and the cross kinetic block vanish. There are eighteen real positive kinetic coefficients and six complex bridge coefficients: **30 real boundary-background parameters**, before passive rephasings. Four real scalar bulk masses and the other geometric/gauge/scalar inputs remain separate. All 312 coefficient fluctuations remain in the action and can have a common positive mass m_C. The selected body has no broken family orbit and no family Goldstones. A general invariant potential could break the family symmetry; the specified potential is the explicit choice that prevents that here.

Schur's lemma gives the full charged interval operator and domain the form a_r(theta) tensor I3. Every charged pole therefore has at least threefold family multiplicity, including equal residues within its triplet. The Wilson angle is a family singlet, so selecting it cannot lift this degeneracy. The symmetry does not tie the separate up, down, charged-lepton and neutral bridge strengths. These exact statements already distinguish the restriction's real consequences from equalities merely chosen in a benchmark.

The unavoidable family degeneracy fails the intended realistic flavour interpretation. No reassignment of different tower levels to the three families is used to conceal it.

## 2. Exact full-tower angular formulas

The [charged analytic reduction](SYMMETRY_RESTRICTED_WILSON_2026-09-09_ANALYTIC.md) eliminates the short traces without discarding their cap determinants. With x=sin²(theta/2), the complete single-family characteristic has the form

\[
\det\mathcal M=C(p)[A(p)(1-x)+B(p)x],\qquad A,B,C>0.
\]

For positive long-far kinetic lengths k1,k2 and positive effective junction loads beta1,beta2,

\[
B-A=-(1-p^2k_1k_2)(1-\beta_1\beta_2),\qquad
\beta_j=pk_{l,j}+|\lambda_j|^2/\alpha_j.
\]

The short-edge response alpha_j is positive at every p>0. Thus positive kinetics permit either fermionic angular force. The energy of each Dirac copy is convex in x wherever the differentiated integral exists:

\[
\frac{\partial^2V_f}{\partial x^2}
=\frac1{4\pi^2}\int_0^\infty dp\,p^3
\frac{(B-A)^2}{[A+(B-A)x]^2}\ge0.
\]

For the chosen zero-bulk-mass, common-kinetic slices, a stable formula is

\[
\alpha=p\kappa+\frac{p\kappa+\tanh(p/4)}{1+p\kappa\tanh(p/4)},
\quad\beta=p\kappa+\lambda^2/\alpha,
\]
\[
v=\frac{p\kappa-1}{p\kappa+1}\,e^{-2p}\frac{1-\beta}{1+\beta},
\qquad F(p,\theta)=1+v^2-2v\cos\theta.
\]

The relative single-family logarithm is log[F(theta)/F(0)]. This formula retains the entire tower and avoids subtracting nearly equal large transfer logarithms at high momentum. For unequal left/right bridges, replace F by

\[
F=1+v_Lv_R-(v_L+v_R)\cos\theta.
\]

### The complete gauge contribution also reduces exactly

Integrating the fourteen far endpoint variables in the existing full electroweak operator leaves a positive near-junction matrix

\[
K_\theta=K_0+d(p)\sin^2\theta\,VV^T,
\quad d(p)=\frac{p}{\sinh p\cosh p},
\]
\[
K_0=B_g+\operatorname{diag}(\rho_s p\tanh(p/4),p\tanh p\,I_7).
\]

Here V embeds the three orthonormal long Spin(4) generators mixed with the Dirichlet coset by the Wilson rotation. In the inherited allowed14 coordinates its nonzero rows are V[7:10]=I3/sqrt2 and V[10:13]=-I3/sqrt2. The Schur determinant of the removed far block is angle-independent.

For the retained Card, electric-charge invariance gives

\[
dV^TK_0^{-1}V=\operatorname{diag}(a_C,a_C,a_N),\qquad a_C,a_N>0.
\]

The matrix determinant lemma therefore yields the exact full real ratio

\[
\frac{D_{\rm EW}(p,\theta)}{D_{\rm EW}(p,0)}
=(1+a_C\sin^2\theta)^2(1+a_N\sin^2\theta).
\]

Its complete paired gauge/sigma/ghost energy is strictly increasing and concave in y=sin²theta. The gauge energy has minima at0 and pi and a maximum atpi/2. These statements concern this retained gauge action, with the kernel-count cancellation already established in the local-parent test. They are not a universal theorem about arbitrary gauge matching coefficients.

This positive linear-solve formula removes the high-momentum gauge subtraction noise as well. Direct full endpoint determinants independently check the reduction.

## 3. What the registered vacuum scan found

The prescribed illustrative slices use kappa in {.1,1}, zero physical bulk masses, and a common real bridge lambda in {0,.1,.25,.5,.75,1,1.5,2,3,4}. The full gauge/sigma data, graph lengths, field content and reduced singlet matching remain fixed. Equating scalar coefficients across inequivalent supports is additional benchmark input, not a consequence of U(3).

The neutral Dirac limit is independently checked in the physical domain. The common slice contains 24 identical single-family Dirac contributions: three families times one charged lepton, one neutral Dirac, three up colours and three down colours. All other Gaussian angular terms cancel as in the explicit local parent.

No sampled interior minimum occurs in any of the twenty registered parameter cases. Selected comparisons, in Delta v=L0^4[V1(theta)-V1(0)], are:

| kappa | Common lambda | Lowest registered endpoint | Delta v at pi |
|---|---:|---:|---:|
| .1 | 0 | 0 | positive |
| .1 | .5 | 0 | positive |
| .1 | .75 | pi | -.0255050 |
| .1 | 1 | pi | -.1672902 |
| .1 | 2 | pi | -.4445028 |
| .1 | 4 | pi | -.5690381 |
| 1 | all ten tested values | 0 | positive |

Both0 and pi are symmetry-preserving endpoints. Switching between them does not produce the desired generic electroweak vacuum.

For kappa=.1, the energy of the two endpoints crosses numerically at common lambda approximately **.711450812**. At that value the pi/2 energy is approximately **+.0371155** above either endpoint. Separately, pi first becomes locally stable near lambda=.488349584, while0 loses local stability near lambda=.946154862. Thus the sampled endpoint switch occurs within a region where both endpoints are locally stable. The energy crossing, local-stability thresholds and a globally certified transition are different claims; only the first two are calculated here.

The scans and refinements do not rule out every unsampled interior minimum or every other symmetry-allowed set of singlet inputs. The analytic positive-gap relaxation argument remains formal in loop order; a finite-coupling full quantum vacuum has not been established.

## 4. Same locally stable endpoint, changed unused spectral ratio

The follow-up changes just lambda_u in {.75,1,1.25}, holding the common left quark bridge and every other bridge at1 and kappa=.1. This is an allowed deformation inside the same family-symmetric action class. The matter sum is fifteen unchanged single-family Dirac copies plus nine up copies with bridge pair(1,lambda_u). The neutral action is unchanged.

At theta=pi the full single-family timelike charged characteristic factorizes as

\[
\det\mathcal M(m,\pi)=d_s^2D_l^2
[\lambda_L^2-a_s(m)a_l(m)]
[\lambda_R^2-a_s(m)a_l(m)],
\]
\[
d_s=\cos(m/4)-m\kappa\sin(m/4),\qquad
D_l=\cos m-m\kappa\sin m,
\]
\[
a_L(m)=m\kappa+\frac{m\kappa+\tan(mL)}{1-m\kappa\tan(mL)}
=m\kappa+\tan[mL+\arctan(m\kappa)].
\]

The two cap factors are explicitly retained. Below the first long-cap singularity m_c, solving m_c+arctan(m_c kappa)=pi/2, each a_L is positive and strictly increasing. The product a_s a_l increases from zero to infinity, so each nonzero bridge has exactly one simple positive channel root there and no earlier root. At kappa=.1, m_c is approximately1.4288700112. This is an analytic ordering argument for the full graph channels, distinct from floating numerical root accuracy.

Each channel obeys

\[
\lambda_j^2=a_s(m_j)a_l(m_j),\qquad
\frac{dm_j}{d\lambda_j}=
\frac{2\lambda_j}{a_s'(m_j)a_l(m_j)+a_s(m_j)a_l'(m_j)}>0.
\]

Thus the dependence of an actual characteristic pole on the allowed bridge is strict, not merely a change in an auxiliary potential coefficient. The independently assembled physical24-source matrix becomes singular at the computed roots with the expected multiplicities.

| lambda_u | Delta v(pi) | v1''(pi) | First up pole m_u L0 | First charged-lepton pole m_e L0 | m_u/m_e |
|---|---:|---:|---:|---:|---:|
| .75 | -.1407055 | .1469242 | .8495699 | 1.0113534 | .8400327 |
| 1 | -.1672902 | .1591370 | 1.0113534 | 1.0113534 | 1 |
| 1.25 | -.1868884 | .1680974 | 1.0113534 | 1.0113534 | 1 |

Theta=pi remains locally stable and lowest at all seventeen sampled angles in every row. At lambda_u=1.25 the right-channel up pole instead rises to1.1224219/L0, while the unchanged left channel remains the lightest. The plateau of the *first* pole is this change of channel ordering, not disappearance of coefficient dependence.

Each separated channel has three family copies. The all-equal bridge case accidentally coincides two different channels and gives six light positive poles, excluding ordinary Dirac spin. The charged-lepton comparison has this sixfold coincidence throughout. These multiplicities are retained; the table is not an identification with observed up and electron particles.

The same local stationary angle and positive static curvature therefore **do not determine this cross-sector pole ratio**. The positive curvature at the reference rows also permits small allowed bridge deformations while retaining local angular stability. The continuously varying right-channel mass is fixed by the displayed monotone equation. No global-vacuum or higher-loop error bound is inferred from this local statement.

## 5. The single-spurion alternatives are constrained too

The [symmetry audit](SYMMETRY_RESTRICTED_WILSON_2026-09-09_SYMMETRY.md) also distinguishes several often conflated proposals. A single Hermitian family tensor, or one bifundamental tensor with no other flavour-breaking directions, aligns all covariant kinetic and bridge functions in a common family frame. Exact graph propagation and currents then preserve the family label. It permits independent diagonal spectra through polynomial interpolation, so it supplies no mass-ratio rule while still forbidding realistic inter-family mixing under the usual three-light-family identification.

A general non-normal complex adjoint is different: its Hermitian and anti-Hermitian parts provide two noncommuting directions whose words can span the entire matrix algebra. Calling this “one tensor” alone does not reduce the admitted local matrix freedom. These are graph-specific algebraic checks of stronger proposals; the established [MFV framework](https://arxiv.org/abs/hep-ph/0207036) is itself a restriction on flavour-breaking tensors, not a universal equality of their independent operator coefficients.

These spurion statements are conditional algebraic restrictions. A dynamical implementation across different vertices must also respect primitive graph locality; a local field at one vertex cannot simply be inserted into another vertex's bare interaction. No such nonlocal insertion is used in the tested U(3) branch.

Naive left-right exchange also fails to preserve the present junction reduction without further structure. An ordinary internal symmetry that commutes with the gauge action cannot exchange inequivalent gauge representations or force equal coefficients for unrelated invariant operators. A proposed larger symmetry must specify its actual action on the fields, sigma and domains.

## 6. Evidence and reproducibility

The [main checker](SYMMETRY_RESTRICTED_WILSON_2026-09-09_CHECKS.py) and [main result](SYMMETRY_RESTRICTED_WILSON_2026-09-09_RESULT.json) record fifteen passing controls. The [residual checker](SYMMETRY_RESTRICTED_WILSON_2026-09-09_RESIDUAL_CHECKS.py) and [residual result](SYMMETRY_RESTRICTED_WILSON_2026-09-09_RESIDUAL_RESULT.json) record eleven. Together these are thirteen physical/transcription/numerical controls and thirteen preservation controls, not twenty-six continuum theorems. The accompanying [independent review](SYMMETRY_RESTRICTED_WILSON_2026-09-09_REVIEW.md) records the analytic and numerical scope checks.

The main checks compare the reflection formula with full charged and actual neutral determinants, verify the tripled family blocks, independently check the gauge reduction and unreduced gauge integral, and compare65-digit physical determinants at selected momenta. Matter uses segmented orders32/64 through p=24; gauge uses32/48 through p=18. Registered energy comparisons differ by at most approximately1.01e-12. The residual energy changes are below5.7e-13. These are convergence diagnostics, not rigorous finite-band error enclosures.

For the changed common-kinetic matter family, the exact bound |v|<=exp(-2p) gives

\[
|\log[F(\theta)/F(\theta_r)]|\le4\operatorname{atanh}(e^{-2p}).
\]

For24 Dirac copies the omitted energies below p=1e-4 and above p=24 are bounded respectively by approximately3.0863e-16 and2.5515e-17 in L0^-4 units. The unequal-bridge factor is bounded by the same extrema, so the same24-copy estimate applies to the residual comparison. These new analytic bounds do not borrow the old Card's neutral constants. Gauge tails retain their independently established scope; a reference change can require summing two bounds.

The pole equation is evaluated with80-digit arithmetic, then checked against the full timelike characteristic. Printed digits are not directed interval enclosures. Its first-channel ordering and multiplicities follow from the separate analytic monotonicity/factorization argument. The quantum regulator, interacting family Ward identity, higher-order vacuum corrections and physical particle matching remain open.

## 7. What this changes in the research target

The tested restriction has clear consequences, and they are inadequate: exact unbroken family symmetry gives the wrong degeneracy, while even a locally stable selected endpoint leaves a variable cross-sector pole ratio. A one-direction flavour-breaking ansatz permits arbitrary eigenvalues and removes inter-family mixing. The obstacle is now stated at the level of full graph spectra and actual symmetry-allowed coefficients.

The next candidate must provide a reason for the **relative strengths of the remaining invariant operators**, together with sufficient noncommuting flavour structure. A concrete next target is to test whether the junction kinetic and bridge operators can arise from one specified local parent operator with a fixed invariant bilinear and actual representation maps. Any claimed coefficient ties must be derived from that construction and audited against allowed independent boundary terms. Its first unused spectral relation should be declared before vacuum selection or calibration. The current results supply a controlled test harness and explicit failure criteria for that stronger proposal.

This work does not establish the desired new realistic observable relation. It establishes why family universality and vacuum stationarity are insufficient to force the tested spectral ratio, and where a stronger physical restriction must act.
