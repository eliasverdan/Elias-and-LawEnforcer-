# Gate 753 draft audit: localized `Delta` activation without a fitted mass

**Draft only -- 2026-08-28.** This file is an isolated research artifact for
Gate 753. It does not edit the canonical ledgers or Gate 751.

## Executive verdict

The no-fit activation attempt returns

\[
\boxed{\text{EXIT O / 753-SIGNFREE}.}
\]

For the strict defect carrier retained after Gate 750,

\[
 r=\Delta^\dagger\Delta\geq0,
 \qquad
 V_{\partial}(r)=m_\Delta^2 r+\lambda_\Delta r^2+\cdots,
 \qquad \lambda_\Delta>0,
\]

the origin remains part of the projected carrier. A nonzero vacuum requires

\[
 m_{\Delta,\mathrm{eff}}^2<0,
 \qquad
 r_*=-\frac{m_{\Delta,\mathrm{eff}}^2}{2\lambda_\Delta}>0.
\]

The current metric-bundle data do not force that inequality. The radial
operator `r` is neutral under every frozen symmetry, so a finite localized
counterterm `delta m_Delta^2 r` is allowed. Every presently calculable source
is either zero, stabilizing, sign-preserving, or outside its certified EFT
window. Every potentially negative source requires at least one missing
continuous datum: a boundary Dirac/domain insertion, a curvature/warp scale,
a heavy threshold and its couplings, or the renormalized relevant coefficient
itself.

This is not a universal no-go against defect breaking. It is an exact
minimal-data obstruction: with the present field and symmetry ledger, the
renormalized coefficient `m_Delta^2(mu_0)` is independent data. If the physical
Majorana scale is also to be predicted, its magnitude is needed in addition to
its sign.

There is also a useful conditional sign theorem. For a flat product interval,
a standard self-adjoint local Dirac boundary domain, a positive spectral cutoff
function, no additional dimensionful defect source, and Scheme-B matching with
`m_Delta^2 >= 0`, the leading boundary heat-kernel term is zero or
nonnegative and the subsequent homogeneous RG flow cannot activate `Delta`.

## 1. Frozen constraints and the exact activation question

Gate 750 projects the zero-mode carrier to the colourless right doublet,

\[
 \Delta_{aI}=d_a\delta_{I\ell},\qquad \operatorname{rank}\Delta\leq1,
\]

but explicitly retains `Delta=0`. Gate 751 already records the independent
neutral radial coefficient and prohibits three common false positives:

1. deleting the origin by projectivizing the rank-one cone;
2. declaring a nonzero spurion or a value of `w`; and
3. transferring the bulk Scheme-A tachyon to a new strict defect.

The only Gate-753 success condition is therefore a derived, regulator- and
matching-complete contribution that makes the **renormalized** coefficient
negative while staying below the cutoff.

## 2. Boundary heat-kernel audit

### 2.1 General mixed-domain coefficient in five bulk dimensions

For a Laplace-type operator `D=-(nabla^2+E)` with mixed local boundary data
`Pi_- psi=0`, `(nabla_n+S)Pi_+ psi=0`, put
`chi=Pi_+-Pi_-`. The general boundary coefficient contains

\[
 a_3^\partial=\frac{(4\pi)^{-(n-1)/2}}{384}
 \int_{\partial M}\!\operatorname{tr}\bigl(
 96\chi E+96SK+192S^2+\text{curvature/projector terms}\bigr).
\]

This is equation `a3bou` in
[Vassilevich's heat-kernel review](https://arxiv.org/abs/hep-th/0306138).
For `n=5`, the spectral action multiplies this coefficient by a positive
moment times `Lambda^2`. It is therefore the only standard local place where a
cutoff-squared **boundary** mass could first appear.

### 2.2 Exact cancellation of the `chi E_Delta` candidate

For a self-adjoint local Dirac domain, the boundary involution obeys
`{chi,gamma_n}=0`. A constant radial insertion in the squared Dirac operator,
`E_r`, commutes with `gamma_n`. Cyclicity then gives

\[
 \operatorname{Tr}(\chi E_r)
 =\operatorname{Tr}(\gamma_n^{-1}\chi E_r\gamma_n)
 =-\operatorname{Tr}(\chi E_r)=0.
\]

Equivalently, in the standard product/bag realization `chi` has balanced spin
eigenspaces while `E_r` is spin-scalar. This cancellation survives an internal
orbifold matrix so long as the constant radial square commutes with the normal
Clifford action.

Thus a bulk zero-order scalar square cannot furnish a `Lambda^2 r` boundary
tachyon through `96 chi E` in the standard local self-adjoint domain.

### 2.3 The Robin-square candidate is nonnegative

If a genuinely localized scalar is encoded minimally as a self-adjoint,
off-diagonal Robin endomorphism `S_Delta` linear in `Delta`, gauge invariance
removes the linear trace and the quadratic part is

\[
 \delta a_3^\partial(r)
 =\frac{1}{32\pi^2}
 \int_{\partial M}\operatorname{Tr}(S_\Delta^2)\geq0.
\]

For a positive cutoff moment this stabilizes the origin. A negative result
would require an indefinite/non-self-adjoint domain, a separately inserted
quadratic term in `S`, or another field-dependent cross term. Each is new
boundary data and the first option also threatens coercivity/unitarity.

In the canonical product spectral triple with boundary, `S` contains only the
extrinsic-curvature term and no Higgs field; the vanishing follows from the
projector/normal-gamma algebra. See
[Chamseddine--Connes](https://arxiv.org/abs/1008.3980), especially their
construction of `S` and the subsequent spectral-action coefficients.

### 2.4 What the next coefficient can and cannot do

The general `a_4` boundary coefficient contains `120 K E`, `720 S E`, and
`480 K S^2`. These can produce `Lambda K r` once a non-flat embedding and an
exact domain are supplied. Their sign is not universal: it depends on the
normal orientation, the endpoint, the warp/tension solution, and the way
`Delta` enters `E` or `S`.

The explicit noncommutative product calculation has the paired terms

\[
 \frac16 R\,r\quad\text{in the bulk},\qquad
 \frac13 K\,r\quad\text{on the boundary},
\]

with the same sign and the required factor of two. This is a variational
consistency relation, not an activation theorem. Both vanish on the flat
product branch.

### 2.5 Three inequivalent uses of “boundary spectral action”

They must not be conflated.

| realization | radial quadratic | Gate-753 status |
|---|---|---|
| `Delta` is a bulk finite fluctuation | the bulk `a_2` moment can be tachyonic | fails strict-defect Higgs insulation through `D_5 Delta`; Scheme A is also scale-excluded |
| `Delta` enters a five-dimensional boundary domain | standard `chi E_r` vanishes; minimal self-adjoint `S_Delta^2` is nonnegative | no activation in the standard local domain; other domains are missing data |
| an independent four-dimensional defect spectral triple | a Scheme-A-like negative `F_{2,partial} Lambda_partial^2 r` is possible | the boundary triple, moment, cutoff, normalization and finite matching are all new; not a current derivation |

The apparent tachyon obtained by moving the four-dimensional Scheme-A formula
onto a defect is therefore a new model assumption, not a consequence of the
existing bundle.

## 3. Curvature, extrinsic curvature and topology

The most general local radial coefficient can contain schematically

\[
 m_{\rm eff}^2=m_0^2+c_4R_\partial+c_5R_5|_\partial
 +c_1K^2+c_2K_{ab}K^{ab}+c_3n\!\cdot\!\nabla K
 +c_K\Lambda K+\cdots.
\]

The current branches give no negative sign:

- on a flat product interval, `R_5=R_partial=K_ab=0`;
- the relevant hyperkahler ALE branch is scalar-flat, so an ordinary
  `xi R r` term vanishes;
- the exact fibre scalar curvature `R_fibre=-36` is curvature of the
  configuration-space fibre, not spacetime or defect curvature, and there is
  no licensed pullback multiplying `r`;
- no action currently fixes a radion, warp factor, brane tension, or an
  `r`-dependent tension coupling. A tension by itself is field-independent.

Curved-boundary QFT requires additional boundary counterterms and has explicit
extrinsic-curvature RG terms; this is a reason to enlarge the coefficient
ledger, not a sign prediction. See
[McAvity--Osborn](https://arxiv.org/abs/cond-mat/9206009).

Euler, Pontryagin, eta, index and Chern--Simons terms classify phases or anomaly
inflow. They are insensitive to the continuous radial amplitude near the
gapped origin in the present family. Multiplying a topological density by `r`
would simply introduce another ordinary Wilson coefficient whose sign is not
quantized. Gate 301 also found no spectral crossing at zero Majorana amplitude.

## 4. Finite calculus, thresholds and the two existing schemes

### 4.1 Scheme B and the transferred composite

The transferred Majorana carrier is

\[
 H=(k^R)^*\Delta\Delta.
\]

Consequently its determinant starts at fourth order in the fundamental
`Delta`; its Hessian at `Delta=0` is exactly zero. At the natural matching
scale the leading quartic is positive. The direct Hom-line determinant instead
has positive curvature at the origin. The complete Scheme-B one-loop
supertrace retains the zero vacuum and generates no Coleman--Weinberg minimum.

### 4.2 Scheme A cannot be borrowed

The gravity-locked Scheme-A numbers are

\[
 \Lambda_{\rm det}=7.445\times10^{14}\ \mathrm{GeV},\qquad
 |\mu_A|=6.54\times10^{35}\ \mathrm{GeV}^2,
\]

\[
 m_A=8.09\times10^{17}\ \mathrm{GeV}
 =1.086\times10^3\Lambda_{\rm det}.
\]

The mass-squared is `2.08e16` times the committed `w^2`. Gate 425 therefore
excludes it independently of its already-wrong rank-two/colour-breaking
orientation. Its tachyon is also a bulk/composite result, not an elementary
strict-defect mass.

### 4.3 Thresholds

A heavy scalar, fermion or KK tower may generate

\[
 \delta m_\Delta^2\sim\frac{c_i}{16\pi^2}M_i^2,
\]

but the sign depends on statistics, representation, Yukawa/portal matrices,
boundary conditions and the subtraction prescription. The strict candidate
contains no completely specified mediator spectrum or boundary matching map,
so there is no licensed additive threshold.

The already-audited hard-cutoff four-fermion route activates only for

\[
 \gamma=G_4\Lambda^2>
 \gamma_c=4\pi^2\frac{167}{39}=169.048608716095\ldots,
\]

whereas strict microscopic matching has `G_4^bare=0`. Even if that missing
interaction were added, obtaining `rho=w` for order-one Yukawa coupling needs
`gamma/gamma_c-1 = 3.32e-10`; for `g=4 pi` it is about `4.18e-8`. This is a
near-critical fit, not a no-fit derivation.

## 5. RG sign theorem and its exact boundary

With only dimensionless gauge, quartic and Yukawa couplings and no other
dimensionful source, dimensional analysis in a mass-independent scheme gives

\[
 \frac{d m_\Delta^2}{d\log\mu}=\gamma_\Delta(\mu)m_\Delta^2,
 \qquad
 m_\Delta^2(\mu)=m_\Delta^2(\mu_0)
 \exp\!\left(\int_{\mu_0}^{\mu}\gamma_\Delta d\log\mu'\right).
\]

Zero stays zero and a nonzero sign cannot cross. This is the relevant exact
RG theorem for the frozen one-field strict-defect candidate.

In a completed multi-field theory the general form is instead

\[
 \beta_{m_\Delta^2}=A_{\Delta j}m_j^2
 +B_{\Delta ab}\mu_a\mu_b^*+\cdots,
\]

and matching adds finite thresholds. Such additive sources can cause a sign
crossing, but their masses, trilinears, portals and boundary conditions are
precisely the missing scalar/mediator ledger. General gauge-theory RGEs do
include dimensionful parameters; see
[Luo--Wang--Xiao](https://arxiv.org/abs/hep-ph/0211440). Setting an allowed
coefficient to zero at one scale is not enough unless the whole zero ideal is
shown invariant.

Classical scale invariance does not rescue the present branch. A
Coleman--Weinberg minimum would require a derived running quartic and boundary
conditions satisfying the stationary and stability conditions. The complete
current supertrace fails that test.

## 6. Scale and naturalness audit

Using the committed comparison values

\[
 w=5.61\times10^9\ \mathrm{GeV},\qquad
 \Lambda_{\rm det}=7.445\times10^{14}\ \mathrm{GeV},
\]

gives

\[
 \frac{w}{\Lambda}=7.5353\times10^{-6}.
\]

For `lambda_Delta=1`, a vacuum `r_*=w^2` needs

\[
 m_\Delta^2=-2w^2=-6.2944\times10^{19}\ \mathrm{GeV}^2,
 \qquad
 \frac{|m_\Delta^2|}{\Lambda^2}=1.1356\times10^{-10}.
\]

Because `r` is symmetry-neutral, a cutoff-sized localized mass is allowed.
The small ratio is not technically natural without a shift/Goldstone symmetry,
supersymmetry, compositeness with a derived transmutation scale, or a geometric
threshold already near `w`. A `Lambda K r` route with order-one normalized
coefficient would need `|K|` of order `8.45e4 GeV`; an `R r` route would need a
curvature scale of order `w`. Neither scale or sign is currently derived.

This identifies the only natural-looking change of course: first derive a
factorized high-scale cycle or defect geometry whose intrinsic threshold is
already `O(w)`, and then compute its boundary domain and full threshold trace.
If that geometry supplies the scale, an order-one negative coefficient could
be natural. Choosing the curvature, Robin coefficient or critical coupling to
reproduce `w` would merely move the fit.

## 7. Exact obstruction and success conditions for a later completion

The present obstruction can be stated without scheme rhetoric:

> In the affine projected carrier, `r` is a symmetry-allowed relevant
> operator. Current geometry supplies neither a nonzero signed invariant of
> mass dimension two nor a boundary matching principle that fixes its finite
> coefficient. Therefore no current Ward identity, index, heat-kernel
> coefficient or homogeneous RG equation determines `m_Delta^2<0`.

A future Gate-753 re-entry would have to certify all of the following:

1. a derived physical defect/domain and a derived realization of `Delta` in
   its operator, not merely a parity table;
2. the complete `a_3/a_4` or threshold trace with a negative **renormalized**
   radial coefficient after all bosons, fermions and counterterms;
3. a principle fixing the finite counterterm or matching condition;
4. `m_eff^2=-2 lambda_eff w^2` with `w` and `lambda_eff` derived and all
   eigenvalues below the cutoff;
5. preservation of the Gate-750 rank ideal, the strict-defect Higgs Ward
   identity and particle triality.

Without item 3, even a negative bare heat-kernel term is not a physical sign
theorem.

## 8. Certificate design

A canonical `scripts/753_localized_delta_activation.py` should contain the
following independent blocks.

| block | required checks |
|---|---|
| `I` integrity | SHA-256 pins and text anchors for Gates 301, 402, 425, 465, 750 and 751 plus the Gate-753 workplan |
| `P` potential | affine origin retained; exact minimizer for both signs; no projective-origin deletion |
| `H3` heat kernel | construct `Pi_+`, `Pi_-`, `chi`; verify `{chi,gamma_n}=0`; verify `Tr(chi E_r)=0`; verify `Tr(S_Delta^2)>=0`; test that a nonlinear/domain insertion is classified as new data |
| `H4` curvature | verify flat `R=K=0`; display the sign reversal under normal orientation for every odd-`K` term; keep ALE scalar-flat and fibre curvature logically distinct |
| `F` finite calculus | transferred `H~Delta^2` has zero Hessian; Scheme-B direct curvature is nonnegative; Scheme-A scale and orientation exclusions |
| `T` topology | origin and a nonzero radial profile lie in the same topological sector; frozen gapped family has zero spectral flow; CS/eta terms do not supply `r` |
| `R` RG | solve the homogeneous ODE and prove sign preservation; enumerate every additive mass/trilinear/threshold source and fail closed if its coefficient is absent |
| `S` scale | reproduce `w/Lambda`, target `m^2/Lambda^2`, Scheme-A ratios, `gamma_c`, and the near-critical tuning |
| `K` kill controls | deliberately reject declared `w`, a chosen negative counterterm, bulk Scheme-A transfer, a fitted warp/Robin coefficient, and a threshold with incomplete spectrum |
| `V` verdict | select EXIT D only for a negative renormalized coefficient with no new continuous datum; otherwise emit the exact missing datum and EXIT C/O/X |

The companion draft probe is `tmp/753_localized_delta_activation_probe.py`.

## 9. Dependency hashes used by this draft

```text
e84cd01f84e67077b0d517a8c6059afa98d53adc90d98aaa0623e9bfa1d5c4df  gates/700-799/UV_DEFECT_ACTIVATION_HIGGS_INFLOW_GATE_v94.md
757b769dde42b7f3e37606e0048dcfa88c399b7f2bd266e9f033f2fa3cb92ad3  gates/400-499/ACTIVATION_F2_GATE_v94.md
1d077e297d276e799ed6e71103744a40274aba564a76e6f7b3428d53d26f2b1d  gates/400-499/HOM_LINE_ONE_LOOP_EFFECTIVE_POTENTIAL_GATE_v94.md
d9c11df45a7ddd18a9b5b783bc099900e09a7f5e6123b62468fa0f581d8cda9c  gates/400-499/TOPOLOGY_FREE_Z3_ACTIVATION_GATE_v94.md
a8cbfeae104125f801361301c29dee7a6bc0383c3b0f922287996d3e0cdf0179  gates/400-499/FULL_MAJORANA_K3_ALE_VACUUM_FUNCTIONAL_GATE_v94.md
16b3970da0eff2e6d7e228e49b9c9a32af8b39cb5b578a9221a88babd9b7ee02  gates/400-499/BOUNDARY_KAPPA_DELTA_DERIVATION_GATE_v94.md
```

These are audit pins only, not canonical common IDs.
