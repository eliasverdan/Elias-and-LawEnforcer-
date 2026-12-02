# Protected junction vacuum: a global obstruction in the minimal homogeneous gauge model

9 September 2026. Completed calculation for the [protected parent junction](PROTECTED_PARENT_JUNCTION_2026-09-09.md), under the preserved [scan registration](PROTECTED_PARENT_VACUUM_2026-09-09_REGISTRATION.md), [validation registration](PROTECTED_PARENT_VACUUM_2026-09-09_VALIDATION_REGISTRATION.md) and [mass-extension algebra addendum](PROTECTED_PARENT_VACUUM_2026-09-09_MASS_EXTENSION_REGISTRATION.md). Historical actions, Cards and results are unchanged. No Gate 762.

**Result.** The minimal protected-junction module with homogeneous gauge densities cannot select an electroweak-broken **global** minimum of its leading real one-loop angular potential. This is now an analytic theorem for all ten positive boundary kinetic lengths, every finite common complex bridge and arbitrary real constant parent-symmetric bulk masses. It is not merely the outcome of a parameter scan.

The registered massless calculation independently found no interior minimum in 206 cases, including 192 unequal-far-end cases. Seventy-five contrast cases select theta=0 and 117 select theta pi. Both are electroweak-symmetric gauge endpoints. The theorem does not exclude an interior metastable local minimum above the endpoints, although none appeared in the registered searches. Unequal gauge densities, additional local operators, other physical fields and a full coupled quantum vacuum remain outside this conclusion.

## 1. The action actually calculated

Use the hard diagonal H gauge weld, H=(SU(4) x Spin(5))/diag Z2, with uniform short-L and long-R junction sources. Short far retains G_s; long far has the relocated Standard Model reduction G. Both far source polarizations remain L on P+ and R on P-. The three common-family copies of R=(4,4) remain supplied inputs.

The numerical experiment sets ell_s=L0/4, ell_l=L0, both scalar bulk masses to zero, and all four bulk gauge densities to the same positive value, numerically 1/L0. The invariant forms are 2Tr on the SU(4) fundamental and -Tr on the SO(5) vector. Localized gauge kinetic terms are zero. These are explicit action choices; equality of the four densities is not forced by H, which has two simple factors and two edges.

The Gaussian inventory is the complete gauge/normal/ghost system and the physical Dirac fermions of this module on flat, noncompact R^4 at zero temperature. There is no junction sigma, primitive Wilson selector or fitted angular potential. The old coefficient scalars, radion/gravity and PQ sectors have not been completed for this successor and their determinants are not imported. Every energy is V(theta)-V(0) at the same local inputs. Absolute vacuum energies across different input choices are not compared.

Put x=sin^2(theta/2) in [0,1], y=sin^2(theta)=4x(1-x), and T=ell_s+ell_l. At either endpoint the gauge algebra has dimension 12. Interior points have colour plus electromagnetism, of dimension 9. An interior ground state is therefore the electroweak-breaking target of this test.

## 2. New full-tower determinants

For the massless formulas, define the positive response

\[
 r(p;L,k_F)=\frac{\tanh(pL)+pk_F}{1+pk_F\tanh(pL)}.
\]

For each rotating plus/minus pair, the short source eigenvalues are s+=pk_Js+r_s,+ and s-=pk_Js+1/r_s,-. The long eigenvalues are l+=pk_Jl+1/r_l,D and l-=pk_Jl+r_l,S, where D and S denote the appropriate doublet and singlet far supports. Let g=|lambda|^2. Its full characteristic, after retaining and then cancelling the angle-independent far caps in this fixed-input ratio, is

\[
 \frac{D(x)}{D(0)},\qquad
 D(x)=A+(B-A)x,
\]
\[
 A=(s_+l_++g)(s_-l_-+g),\qquad
 B=(s_+l_-+g)(s_-l_++g).
\]

This is the new uniform-source operator. It was checked against an independent 8x8 first-order matching matrix containing every far cap. Caps cannot be discarded when counting chiral zeros or continuing to poles.

There are eight physical Dirac pair factors per family: six coloured and two uncoloured, including the sterile channel. Thus there are 24 factors. Each has weight -1/(4pi^2) times the radial p^3 integral of its logarithm. No further Majorana half or spin multiplier is applied.

The newly derived gauge ratio is

\[
 \frac{\det K_\theta}{\det K_0}
 =(1+F_Wy)^2(1+F_Zy),\qquad
 F_W=\frac1{2\sinh^2(pT)},\quad
 F_Z=\frac4{5\sinh^2(pT)}.
\]

The derivation uses the density-weighted far-subalgebra projection, including the mixed hypercharge direction. An independent 58x58 endpoint matrix retains the common junction and both far value spaces. The complete gauge, normal and ghost relative weight is +3/(16pi^2) times its p^3 logarithmic integral. The paired index h0-h1=8 stays fixed across enhancement, so the residual kernel-count term cancels in the angular ratio. There is no additional sigma determinant.

The [fermion derivation](PROTECTED_PARENT_VACUUM_2026-09-09_FERMIONS.md), [gauge derivation](PROTECTED_PARENT_VACUUM_2026-09-09_GAUGE.md) and [Gaussian scope/normalization note](PROTECTED_PARENT_VACUUM_2026-09-09_SCOPE.md) supply the complete formulas. The method is a direct spectral Coleman-Weinberg calculation for the specified domains; conventional applications to other gauge-Higgs models do not determine this module's coefficients. [Medina, Shah and Wagner, Gauge-Higgs Unification and Radiative Electroweak Symmetry Breaking in Warped Extra Dimensions](https://arxiv.org/abs/0706.1281).

## 3. The decisive theorem: every interior point is above the endpoint chord

For the stated homogeneous minimal gauge action, three families and any positive lengths, the full angular potential obeys

\[
\boxed{
 V(x)-[(1-x)V(0)+xV(1)]
 >\frac{6869}{122880\pi^2T^4}\,x(1-x),\qquad0<x<1.
}
\]

The quantity in brackets is a weighted average of the two endpoint energies. It is at least the lower endpoint energy. The strictly positive margin therefore excludes every interior **global** minimum, uniformly over the allowed fermion coefficients covered below.

The proof has three substantive steps.

First, each fermion pair's endpoint ratio is uniformly bounded:

\[
 \tanh^2(pT)\le R=\frac{B}{A}\le\coth^2(pT).
\]

One obtains this by optimizing the positive rational ratio in g, whose only nonconstant positive extremum is at g=sqrt(s+s-l+l-), and using the two edge response condition-number bounds. No equality between distinct far kinetic coefficients is required.

Second, the amount by which one negative-sign fermion contribution can lie below its endpoint chord is controlled by the Jensen gap

\[
 J(R,x)=\log(1-x+xR)-x\log R.
\]

Writing a=csch^2(pT), the endpoint-ratio envelope gives the uniform bound

\[
 J(R,x)\le x(1-x)[a-\log(1+a)].
\]

For example, this follows from the exact identity

\[
 \log(1+ax)-x\log(1+a)
 =x(1-x)\int_0^a\frac{z\,dz}{(1+z)(1+xz)},
\]

and the reciprocal identity J(R^-1,x)=J(R,1-x). Summing all 24 physical pairs gives a uniform upper bound on the fermions' depression below the chord.

Third, let h(z)=integral_0^infinity dt t^3 log[1+z csch^2(t)]. It is increasing and concave, with h(1)=93zeta(5)/64 and h'(0)=3zeta(3)/2. Concavity gives the gauge lower bound h(z)>=z h(1) for the two gauge arguments, both between zero and one. Combining the exact gauge multiplicity with the 24-pair fermion bound yields

\[
 V(x)-[(1-x)V(0)+xV(1)]
 \ge\frac{x(1-x)}{\pi^2T^4}
       \left[\frac{13671}{1280}\zeta(5)-9\zeta(3)\right].
\]

No floating zeta value is needed to establish its sign: zeta(5)>33/32 and zeta(3)<263/216 imply that the bracket exceeds 6869/122880. This proves the displayed strict bound. At the numerical total length T=1.25L0, the sharper bracket gives a coefficient approximately 0.01063933435/L0^4 multiplying x(1-x); the exact rational bound remains the proof.

The proof is in [fermion analysis sections 7-8](PROTECTED_PARENT_VACUUM_2026-09-09_FERMIONS.md). It is a new analytic result beyond the original scan, independently reviewed before promotion.

It also establishes strict local angular stability of the lower endpoint. Let delta=V(1)-V(0) and let B denote the sharper positive coefficient multiplying x(1-x) above. The endpoint derivatives exist because the ratio envelope bounds their integrands by an integrable multiple of p^3 csch^2(pT). Taking one-sided limits in the chord inequality gives V_x(0)>=delta+B and V_x(1)<=delta-B. Hence the lower endpoint has theta-curvature at least B/2; if the endpoint energies tie, both do. In particular both endpoints cannot be locally unstable simultaneously anywhere in this theorem's class.

## 4. Constant scalar bulk masses do not evade the obstruction

The initial numerical experiment was massless. The analytic envelope extends to arbitrary real constant H- and common-family-scalar masses M_s,M_l.

For one edge set k=sqrt(p^2+M^2), a=cosh(kL)+(M/k)sinh(kL), d=cosh(kL)-(M/k)sinh(kL), and t=(p/k)sinh(kL). The positive transfer matrix satisfies ad-t^2=1. Across all nonnegative far kinetic loads and both far chiralities, a uniform L junction source has response range [t/d,a/t], and a uniform R source has range [t/a,d/t]. Both condition numbers are

\[
 \frac{ad}{t^2}=1+\frac1{t^2}\le\coth^2(pL),
\]

because sinh(kL)/k increases with k>0 and therefore t>=sinh(pL). Adding a positive scalar junction kinetic term only decreases the condition number. The endpoint-ratio envelope and the entire barrier proof consequently survive unchanged.

The theorem thus covers all ten independent positive kinetic lengths, both constant scalar bulk masses, every finite common complex bridge and all positive edge lengths, with three families and the homogeneous minimal gauge assumptions retained. Neither choosing different positive kinetic numbers nor adding constant parent-symmetric bulk masses can produce a globally preferred broken vacuum in this class.

## 5. Numerical results and local stability

The registered families used both junction kinetics eta in {.1,1}; both short-far kinetics a in {.1,1}; all six long-far kinetics b in {.01,.03,.1,.3,1,3,10,30}; and lambda in {.1,.25,.5,1,2,4}. The 192 contrast cases are supplemented by fourteen common cases, including zero bridge. These choices explore the allowed freedom; they are not observed-angle calibrations.

Every one of the 206 cases has an endpoint as its numerically lowest point. Among the contrast cases 75 select0 and 117 select pi. No interior local minimum was detected by the endpoint-inclusive mesh and analytic-derivative bracketing. This last local-minimum statement remains a finite-search result: the global barrier theorem does not rule out an interior metastable minimum above the endpoints for untested inputs.

For eta=a=.1 and lambda=1, representative values are:

| Long-far b | [V(pi)-V(0)] L0^4 | V''(0) L0^4 | V''(pi) L0^4 | Lower endpoint |
|---:|---:|---:|---:|---|
| .1 | -.1580074299 | -.0440850811 | .1213886346 | pi |
| 1 | .0187191901 | .0576296386 | .0400376589 | 0 |
| 3 | .1118222331 | .1047085646 | -.0071532057 | 0 |

At b=1 both endpoints are locally stable and the detected interior stationary point theta approximately 1.813779729 is a maximum, with curvature approximately -.03801437223/L0^4. Changing b switches which symmetric endpoint is preferred; it does not create a broken ground state.

For this same eta,a,lambda, endpoint0 becomes locally stable at b approximately .3324158467 and endpoint pi loses local stability at b approximately 2.4934662651. These are **local stability thresholds**, not the point where their energies cross. The complete run records six such threshold brackets and no interval with both endpoints unstable. It does not label these as a certified global phase transition.

With common far kinetic products, a separate sign theorem is stronger about the selected endpoint: the fermion determinant increases with x, so nonzero lambda selects pi globally; at lambda=0 the gauge endpoint energies tie. The pi point has an enhanced Standard Model-type gauge algebra, but the finite bridge lifts the aligned chiral zero modes there. It is not the observed electroweak-broken vacuum.

The fresh Wilson metric is f^2=2/[ell_s/rho_s5+ell_l/rho_l5], giving 1.6/L0^2 for the numerical inputs. A potential curvature divided by f^2 is a static curvature mass squared, not a calculated quantum Higgs pole. At an endpoint the four real Higgs directions have equal curvature under the actual doublet symmetry and C2 premise.

## 6. Verification and practical scope

The [model implementation](PROTECTED_PARENT_VACUUM_2026-09-09_MODEL.py), [initial checker](PROTECTED_PARENT_VACUUM_2026-09-09_CHECKS.py) and preserved [206-case result](PROTECTED_PARENT_VACUUM_2026-09-09_RESULT.json) contain the full matrices, reduced determinants, stationary-point searches and original outcomes. The [separate validation](PROTECTED_PARENT_VACUUM_2026-09-09_VALIDATION.json) and its [source](PROTECTED_PARENT_VACUUM_2026-09-09_VALIDATION.py) preserve that result and add exact algebraic identities, the rational barrier margin and convergence checks for negative outcomes.

The original 14 controls and the additional 23 validation controls all pass. Full fermion and gauge matrix-ratio discrepancies are below 2.7x10^-15 and 2.3x10^-13 respectively. The 64-versus 128 quadrature comparison for every 206 cases changes the recorded energies, curvatures and stationary angles by at most1.8x10^-15; independent adaptive comparisons differ by at most8.3x10^-14. A separate gauge polylogarithm integral agrees. These are numerical consistency checks, not directed interval enclosures. Analytic omitted angular-energy bounds are below 4.9x10^-24 in the IR and 6.4x10^-31 in the UV. The global theorem requires none of these numerical tolerances.

The [independent review](PROTECTED_PARENT_VACUUM_2026-09-09_REVIEW.md) checks multiplicities, weighted hypercharge, cap retention, the proof and the scalar-mass extension. Hashes preserve the prior action/Card evidence and distinguish the original experiment from later validation.

The conclusion concerns the leading real one-loop angular energy of the specified fixed-background module. It does not prove its full interacting quantum theory, stabilize the lengths, complete the coefficient/PQ/gravity action or exclude metastable broken vacua throughout every extension.

The remaining physical question has narrowed: any globally broken vacuum must evade at least one premise of this theorem. The already allowed nonhomogeneous gauge densities and localized gauge terms are outside the bound, as are changed field content and more general mass/operator structures. None has yet been shown to provide the desired vacuum, and a successful tuned choice would not make an observable relation unavoidable. A next restriction should explain such structure physically before using it to choose an angle.
