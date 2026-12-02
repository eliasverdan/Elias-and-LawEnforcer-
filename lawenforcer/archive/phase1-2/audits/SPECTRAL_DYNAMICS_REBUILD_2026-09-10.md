# Rebuilding spectral dynamics: an explicit operator and its joint vacuum test

10 September 2026. New calculation following the provenance reconstruction. This pass defines and evaluates a candidate action instead of modifying the old scale numbers. It makes no claim to have derived a complete physical theory. Historical files are unchanged; the old cutoff, hierarchy exponent and gauge anchors are not inputs to the calculations below.

**Outcome.** The most direct ordinary positive spectral-action construction fails a necessary vacuum test: a genuine uniform compact-size mode has no isolated stable finite-radius vacuum. For the heat profile its exact action has no finite-radius stationary point at all. The original metric-point scaling has a different problem: with transported analytic data it is isospectral and supplies no restoring potential. These are bounded dynamical results, not a universal exclusion of spectral or quantum dynamics.

The calculation also identifies an approximation hazard: in this candidate, keeping only the first heat terms can create a radius or scalar minimum that the full trace does not possess. We must determine a vacuum in a controlled effective action before extracting its heavy spectrum.

Detailed derivations: [scale and quantum conditions](<<repo>/audits/SPECTRAL_DYNAMICS_REBUILD_2026-09-10_SCALE.md>), [radius and gravity](<<repo>/audits/SPECTRAL_DYNAMICS_REBUILD_2026-09-10_RADION.md>), [finite scalar sector](<<repo>/audits/SPECTRAL_DYNAMICS_REBUILD_2026-09-10_FINITE.md>).

## 1. What is frozen, and what is added

The original premises remain the metric bundle with its corrected DeWitt metric and the conditional Pati–Salam algebra/representation results. They do not provide a positive compact internal manifold, a physical radion, or a self-adjoint Lorentzian spectral trace. Those unresolved bridges are recorded in the [foundation contract](<<repo>/canon/FOUNDATION_CONTRACT_v94.md:119>).

The independent dynamical principle tested here is the ordinary spectral action: use one self-adjoint operator, one common spectral profile and its ordinary Hilbert-space trace for the bosonic action. This is an established candidate action principle, not a theorem forced by the metric-bundle algebra. Its original interpretation includes a bare action whose couplings require physical running and matching; see [Chamseddine and Connes](https://arxiv.org/abs/hep-th/9606001).

To evaluate this principle without an undefined indefinite-spectrum calculation, supply a positive Euclidean product realization. Let X be a closed four-dimensional spin manifold, K any fixed compact Riemannian spin manifold, and H_F the specified finite graded Hermitian carrier. Let

\[
\gamma_F^2=1,\qquad \Phi^\dagger=\Phi,\qquad
\{\gamma_F,\Phi\}=0.
\]

Here \(\Phi\) contains the permitted finite Dirac/scalar blocks. Rescale the internal metric by \(R^2\) and use its transported self-adjoint domain. For constant fields define

\[
Q(R,\Phi)=R^{-1}D_K\otimes\gamma_F+1\otimes\Phi,
\qquad
\mathcal D=D_X\otimes1+\gamma_X\otimes Q.
\]

Then exactly

\[
\mathcal D^2=D_X^2+R^{-2}D_K^2+\Phi^2.
\tag{1}
\]

Take \(S_E=\operatorname{Tr}f(\mathcal D^2/\Lambda^2)\), with fixed \(\Lambda>0\). The profile \(f(u)=e^{-u}\) gives an explicit benchmark. A wider monotonicity statement below covers smooth nonincreasing profiles when the trace and its derivative exist. Positive multiplicities and an overall positive normalization do not change the stationarity result.

This is a declared candidate class. It does not identify K with the original metric fibre, derive a physical compactification from its topology, fix a real/chiral product realization, or establish positive Lorentzian kinetic terms. Round S3 is used only as an exactly summable internal example. It is not inferred from the fibre's S3 homotopy type, nor proposed as a complete chiral Standard Model compactification. The general radius obstruction does not depend on that example.

The trace includes the full internal spectrum. Dividing it by the varying internal volume would define a different action. External metric, R and permitted finite fields are independent variables for the necessary constant-field equations.

## 2. The original metric ray is not this radius

For the corrected DeWitt geometry,

\[
G_{cq}(ch,ck)=G_q(h,k).
\]

Consequently the metric-point ray \(q\mapsto cq\) is an isometry of the fibre geometry. If the operator, domain, measure and trace prescription are transported equivariantly, the corresponding operators are unitarily equivalent. Their spectra and spectral actions coincide. The resulting action cannot give this ray an isolated preferred value.

This does not forbid a physical potential from extra structure. A boundary kept fixed, an external weight, an observer-dependent realization or another interaction can break the equivalence. Its response must be calculated as part of the physical model; it is not intrinsic volume growth along the ray. The [scale note](<<repo>/audits/SPECTRAL_DYNAMICS_REBUILD_2026-09-10_SCALE.md>) states the conditional isospectral result and its limits.

Thus there are two distinct tests: an isometric metric-point motion cannot supply the old potential by itself; a genuine compact homothety changes eigenvalues and must be analyzed dynamically.

## 3. Exact radius equation for a genuine homothety

Let \(\lambda_j^2\), \(\kappa_n^2\), and \(\varphi_a^2\) be the eigenvalues of the three commuting squares in (1). An eigenvalue of \(\mathcal D^2\) is

\[
p_{jna}=\lambda_j^2+\frac{\kappa_n^2}{R^2}+\varphi_a^2.
\]

At fixed external metric and finite fields,

\[
\partial_R S_E=
\sum_{j,n,a} f'(p_{jna}/\Lambda^2)
\left[-\frac{2\kappa_n^2}{\Lambda^2R^3}\right]\geq0.
\tag{2}
\]

For the heat profile it is strictly positive whenever the internal operator has a nonzero mode, as a compact elliptic Dirac operator does. Hence **there is no finite constant-radius joint stationary point** in this candidate, even if the external metric and scalar equations are varied too: joint stationarity necessarily includes this allowed partial variation.

For smooth profiles with plateaus, (2) gives a nondecreasing action and excludes an isolated strict radius minimum, but can allow flat intervals. We do not infer a strictly positive derivative for every cutoff or differentiate a sharp spectral step as though it were smooth.

This is an exact Euclidean statement about the selected product class. It is not a time-evolution prediction and is not a theorem about every Lorentzian or renormalized spectral functional. Internal curvature is already included in \(D_K\); correcting it while retaining a uniform homothety does not change the sign argument. A different operator with nontrivial competing R dependence requires a new calculation.

### Explicit check and a false minimum

For a unit round S3 the Dirac levels are \(\pm(n+3/2)\), with multiplicity \((n+1)(n+2)\) each. This spectrum and its Poisson summation are given in [Chamseddine and Connes, section 2.2](https://arxiv.org/html/0812.0165v1). Writing \(x=\Lambda R\),

\[
H_K(x)=2\sum_{n\geq0}(n+1)(n+2)
e^{-(n+3/2)^2/x^2}.
\]

Every differentiated summand is positive. Its large-x two-term expression is

\[
H_{K,\mathrm{asym}}(x)=\sqrt\pi\left(\frac{x^3}{2}-\frac{x}{4}\right).
\]

That polynomial has an apparent minimum at \(x=1/\sqrt6\). At this point:

| Quantity | Value |
|---|---:|
| Two-term trace | \(-0.1206002\) |
| Exact trace | \(5.48384\times10^{-6}\) |
| Exact \(dH_K/d\log R\) | \(1.48064\times10^{-4}>0\) |

The negative approximate trace and nonzero exact derivative expose an uncontrolled use of a large-radius expansion. No physical radius is predicted by that stationary polynomial.

## 4. Gravity comes from the same action

It would be incorrect to minimize a Jordan-frame density while ignoring its field-dependent Einstein coefficient. For the heat profile, keep the internal trace exact and expand only in external curvature/derivatives. Set

\[
H=H_K(\Lambda R)\operatorname{tr}_F e^{-\Phi^2/\Lambda^2},
\qquad C=\frac1{4\pi^2}.
\]

The external Dirac heat coefficient is \(E+\mathcal R_4/6=-\mathcal R_4/12\); the convention and heat formulas are documented in [Vassilevich, section 4](https://arxiv.org/html/hep-th/0306138v3). With Lorentzian two-derivative convention \(F\mathcal R_4/2-V_J\), the correlated coefficients are

\[
V_J=C\Lambda^4H,
\qquad F=\frac{C\Lambda^2H}{6}>0.
\]

The Einstein-frame potential therefore is

\[
V_E=M_P^4\frac{V_J}{F^2}
=\frac{36M_P^4}{CH},
\qquad \partial_RV_E<0.
\tag{3}
\]

The frame change reverses the sign of the radius slope but does not create a zero. The direct constant-field equations would demand both \(\mathcal R_4=24\Lambda^2\) and \(\mathcal R_4=12\Lambda^2\). They are incompatible within this truncation. Both are also outside its controlled low-curvature regime, so the exact Euclidean proof (2), not a high-curvature extrapolation, carries the stronger bounded result.

Field-independent four-dimensional Einstein and cosmological additions do not alter the exact partial derivative (2). Genuine R-dependent local terms can. The complete scalar kinetic matrix and physical continuation remain unproved; there is no need to assume them positive to diagnose failure of a necessary stationary equation. The [gravity derivation](<<repo>/audits/SPECTRAL_DYNAMICS_REBUILD_2026-09-10_RADION.md>) treats these qualifications explicitly.

## 5. Finite breaking sector before truncation

On a fixed flat external background, the exact heat potential is

\[
U_J(R,\Phi)=C\Lambda^4H_K(\Lambda R)
\operatorname{tr}_F e^{-\Phi^2/\Lambda^2}.
\]

Whenever \(\Phi\mapsto t\Phi\) is an allowed field direction,

\[
\frac{dU_J(R,t\Phi)}{dt}
=-2tC\Lambda^2H_K
\operatorname{tr}_F\left(\Phi^2e^{-t^2\Phi^2/\Lambda^2}\right)<0
\]

for nonzero \(\Phi\) and \(t>0\). The pure heat action thus has no nonzero radial stationary point on this finite-field cone. In the old unrestricted finite parametrization, scaling the bidoublet by t and the fundamental breaking field by \(\sqrt t\) scales its linear Dirac and quadratic Majorana blocks together. Fixed affine mass entries or field constraints can invalidate that direction and must be retained.

The quartic expansion of one eigenvalue illustrates the danger:

\[
e^{-t^2}\quad\longrightarrow\quad1-t^2+\tfrac12t^4.
\]

The polynomial has a nonzero minimum at \(t=1\); the exact derivative there is \(-2/e\), not zero. More generally every nonzero scaling minimum of this quartic truncation has at least one squared finite mass of order \(\Lambda^2\) or larger. It is outside a uniformly small-mass expansion. This does not exclude a renormalized low-energy Higgs potential; it rules out treating that particular bare polynomial minimum as a minimum of the full heat action without further work.

We also evaluated the actual crossed Majorana map

\[
K(\Delta)_{aI,bJ}=\Delta_{aJ}\Delta_{bI}.
\]

If the two squared singular values of \(\Delta\) are x and y, then

\[
\operatorname{spec}(K^\dagger K)
=\{x^2,y^2,xy,xy,0,0,0,0\}.
\]

At fixed \(r=x+y\), convexity of the exponential shows that the equal rank-two configuration minimizes the pure Majorana heat factor on a fixed external background. For each nonzero family coefficient the rank-two minus rank-one difference is proportional to

\[
4t-3-t^4=-(1-t)^2(t^2+2t+3)<0,
\quad 0<t<1.
\]

This is an exact version of the restricted bare orientation obstruction, not a full physical vacuum theorem. Metric elimination can reverse this ordering through (3), and a fixed non-scaling Yukawa block can produce a minimum in a restricted Majorana direction. Neither removes the independent radius obstruction. The [finite-sector note](<<repo>/audits/SPECTRAL_DYNAMICS_REBUILD_2026-09-10_FINITE.md>) supplies the complete doubling, singular-value derivation and an explicit fixed-Yukawa exception.

## 6. What a quantum completion must actually achieve

The spectral action and a one-loop determinant are different functionals. If a spectral action is itself claimed to arise from a particular fermion determinant, adding the same determinant again would double count that contribution. A physical effective action must state its fields, measure, loop multiplicities, subtraction and matching together.

There is a useful further restriction. Before R-dependent subtractions, a proper-time regulated fermionic parity-even action has the sign

\[
\Gamma_F^{\rm reg}=+\frac12
\int_{\epsilon}^{\infty}\frac{ds}{s}
\operatorname{Tr}_{\rm phys}e^{-sP_R},
\qquad P_R=R^{-2}L+M^2,
\]

with the appropriate additional Majorana factor and convergent infrared prescription. If \(L\geq0\), the internal trace is unnormalized, and M is R-independent, its radius derivative is nonnegative too. Merely appending this unsubtracted fermion determinant cannot supply an opposing radius force in the declared class. Renormalized local terms, bosonic contributions and a changed physical operator can change this conclusion; their finite matching is precisely part of the reconstruction.

For a controlled low-energy action with a single genuine scale R and \(z=wR\), derive the effective potential in a fixed physical frame. If the classical theory has no additional dimensionful data, it has the form \(R^{-4}F(z)\). Joint stationarity requires \(F=F'=0\) and leaves a flat scale direction. Classical scale invariance alone does not select a nonzero isolated radius.

At one logarithmic order, write instead

\[
U(R,z)=R^{-4}[A(z)+B(z)\ell],
\qquad \ell=\log(\mu R).
\]

For independent variables \((\ell,z)\), the joint stationary equations are

\[
A+B\ell=\frac B4,
\qquad A'+\ell B'=0.
\tag{4}
\]

At a stationary point the Hessian, apart from a positive \(R^{-4}\) factor, is

\[
\begin{pmatrix}
-4B & B'\\
B' & A''+\ell B''
\end{pmatrix}.
\]

For a positive physical kinetic metric, a positive-definite mass matrix in these two directions is equivalent to

\[
B<0,
\qquad
A''+\ell B''+\frac{(B')^2}{4B}>0.
\tag{5}
\]

In a finite four-dimensional Coleman–Weinberg truncation with \(m_i^2=c_i(z)/R^2\),

\[
B(z)=-\frac{\operatorname{Str}c_i(z)^2}{32\pi^2}.
\]

Thus a positive physical mass-fourth-power supertrace is necessary for a positive radial mass at this order, but it is not sufficient: the mixed condition in (5), the other scalar directions and the physical kinetic norms still matter. Degenerate minima require higher-order analysis. The finite function A fixes the scale and enters the shape equation; the logarithmic coefficient alone cannot do so.

Equations (4)–(5) are derived requirements for a completion, not a computation of A or B for a completed metric-bundle theory. Fixed cutoffs, independent masses and tensions generally add \(\Lambda R\) or other arguments, so that this logarithmic form cannot be assumed for the exact action above. Once an ultraviolet prescription and matching conditions are fixed, finite terms are predictions of that prescription; they should not then be varied freely to fit a desired vacuum.

## 7. What has been accomplished, and the decision it supports

This pass constructs an explicit self-adjoint Euclidean operator family, evaluates its full constant-field action, includes the correlated gravitational coefficient, tests the finite breaking sector and derives joint quantum stability conditions. It produces a decisive result for a whole natural candidate class rather than another numerical adjustment of the old scales.

It has **not** produced a stable physical vacuum, a new value of either scale, or a heavy spectrum about such a vacuum. Those quantities cannot be extracted from a candidate that fails its necessary radius equation. Euclidean self-adjointness also does not complete the original Lorentzian analytic or chiral-reduction problem.

The next substantive mechanism must change an assumption responsible for the monotonicity: a derived non-product spectral response, a physical constraint on the deformation, or a consistently matched quantum/local contribution with an opposing radius response. It must also determine the mixed size–breaking interaction. A common normalization change, the same uniformly rescaled curved spectrum, or a new coefficient chosen to make the derivative vanish does not achieve that.

My preferred continuation is the **renormalized quantum effective action with its finite radius-dependent matching derived from a specified physical prescription**, using the same operator and particle inventory throughout. Its first deliverable should be the actual A and B (or their non-logarithmic replacements), followed by (4)–(5), not an assumed exponential hierarchy. If the physical prescription cannot fix that finite information, the spectral route remains a conditional model-building framework rather than a predictive dynamics bridge.

## 8. Verification

The [independent checker](<<repo>/audits/SPECTRAL_DYNAMICS_REBUILD_2026-09-10_CHECKS.py>) passes 13 grouped numerical and symbolic checks; [machine-readable results](<<repo>/audits/SPECTRAL_DYNAMICS_REBUILD_2026-09-10_CHECKS.json>) record their scope. Eigenvalue and Poisson sums agree to about \(1.9\times10^{-14}\) relative error on the comparison grid. Direct complex-matrix diagonalization checks the crossed Majorana eigenvalues. Finite differences check the radius derivative; symbolic calculations check the gravitational ratios and joint Hessian.

The sign results are proved analytically and are not inferred from the grids. Independent review found no mathematical blocker in the checker, its Poisson formula, matrix spectrum, pointwise Hessian substitution or gravitational conventions. These checks validate the declared benchmark and conditional equations, not the full physical metric-bundle theory. No historical script was imported or executed.

A separate review of this synthesis confirmed the stated operator, frame and matching restrictions. All 16 local links in the four companion reports resolve, with any stated line anchors in range.
