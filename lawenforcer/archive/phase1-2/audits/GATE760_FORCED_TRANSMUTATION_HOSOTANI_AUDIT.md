# Gate 760 forced-transmutation and Hosotani audit

**Date:** 2026-08-31  
**Dependency:** Gate 758 and the frozen Gate-759 candidate in
`workplans/FERMION_DOMAIN_AND_FORCED_SCALE_GATES759_760_WORKPLAN.md`  
**Status:** **conditional audit; no field, boundary condition or coefficient
has been added to improve the result**

## Executive verdict

Even if Gate 759 is granted a successful fermion/domain/anomaly completion,
the frozen theory does **not** pass Gate 760.

The only genuine four-dimensional zero-mode gauge theory below the first
long-edge threshold is the Standard Model with three chiral families, one
Wilson-line Higgs doublet and gauge-singlet neutrinos.  Its one-loop
coefficients, in the convention

\[
 \mu {d g_a\over d\mu}=-{b_{0,a}\over16\pi^2}g_a^3+O(g_a^5),
\]

are

\[
 (b_{0,3},b_{0,2},b_{0,Y})=
 \left(7,{19\over6},-{41\over6}\right).
\]

Thus colour and weak isospin are asymptotically free at one loop.  That fact
does not select the compactification length.  Their transmutation scales are

\[
 \Lambda_3=\mu_0\exp\!\left[-{8\pi^2\over7g_3^2(\mu_0)}\right],
 \qquad
 \Lambda_2=\mu_0\exp\!\left[-{48\pi^2\over19g_2^2(\mu_0)}\right].
\]

Both exponents contain independently matched gauge couplings,

\[
 {1\over g_a^2(\mu_0)}=
 {\ell_w\over g_{w5,a}^2}+{L\over g_{H5,a}^2}+z_a
 +\Delta_a^{\rm th}(\mu_0),
\]

and neither the metric bundle nor the two-edge action derives a map

\[
 L^{-1}=c_L\Lambda_3\quad\hbox{or}\quad L^{-1}=c_L\Lambda_2.
\]

The short-edge Pati--Salam factors do not survive as four-dimensional gauge
groups below `w`, and the long-edge `Spin(5)` factor has no unbroken
four-dimensional zero mode.  The `Q_i` and `L_i` mediators have no zero
modes.  Their four-dimensional beta coefficients are therefore useful
threshold diagnostics, not independent RG clocks.  Above a compactification
threshold the theory is a five-dimensional EFT with a dimensionful gauge
coupling; a scale proportional to `1/g_5^2` is an input scale, not dimensional
transmutation.

No already-forced sector supplies a condensate with a demonstrated
`Spin(5) -> Spin(4)` alignment, and no radion or spectral theorem supplies
the missing map from a strong scale to `L`.  The hard result is

\[
 \boxed{\text{EXIT O / 760-NO-FORCED-CLOCK-OR-SCALE-MAP}.}
\]

The exact one-loop Hosotani calculation is specified below, but it is not
numerically executed and cannot be advertised as a prediction.  Gate 760 is
not in `D` or `C`, so the workplan's computation licence does not activate.

## 1. Frozen matter and scale regimes

The audit uses only the following card.

| support | gauge group | frozen fermions | zero-mode status |
|---|---|---|---|
| short edge | `SU(4) x SU(2)_L x SU(2)_R` up to the stated quotient | three 5D Dirac copies of `(4,2,1)` and `(4,1,2)` | intended to leave three all-left `(4,2,1)+(bar 4,1,2)` families after the boundary projection |
| long edge | `SU(3)_c x Spin(5) x U(1)_X` | three `Q_i=(3,4)_{1/6}` and three `L_i=(1,4)_{-1/2}` 5D Dirac mediators | no chiral zero modes |
| common 4D zero-mode theory | `SU(3)_c x SU(2)_L x U(1)_Y` | three SM families, neutral `N^c` components and one `A_5` Higgs doublet | the only genuine 4D EFT below `L^{-1}` |

There are three distinct calculations and they must not be conflated.

1. **Below `L^{-1}`:** ordinary logarithmic four-dimensional running of the
   zero modes.  These beta coefficients can define genuine infrared scales.
2. **Near a KK threshold:** individual massive towers produce threshold
   functions.  A beta coefficient assigned to one complete 4D KK layer is a
   group-theory diagnostic, not a scale-independent beta function over a
   large range.
3. **Above a compactification threshold:** the local description is a
   nonrenormalizable five-dimensional gauge EFT.  The bulk coupling has mass
   dimension `-1/2`, or `g_5^2` has the dimension of length.  Cutoff-sensitive
   power running and boundary logarithms cannot be replaced by the simple
   four-dimensional transmutation formula.

The last point is also why the two-loop Casimir term is proportional to
`g_5^2/L^5`: it may stabilize a dimensionless ratio but leaves the absolute
length proportional to the independent `g_5^2`.  This dimensional structure
is computed explicitly by
[von Gersdorff and Hebecker](https://arxiv.org/abs/hep-th/0504002).

## 2. One-loop coefficient convention

For a simple four-dimensional factor,

\[
 b_0={11\over3}C_2(G)
 -{2\over3}\sum_{\text{Weyl }f}T(R_f)
 -{1\over3}\sum_{\text{complex }s}T(R_s).
\]

For a Dirac fermion the Weyl term is equivalently
`-(4/3)T(R)`.  Multiplicities from every spectator gauge representation are
included in the sums.  For the abelian factors the gauge term is absent and
`T(R)` is replaced by the charge squared with all representation
multiplicities.  General gauge-theory RG equations and conventions are given
by [Luo, Wang and Xiao](https://arxiv.org/abs/hep-ph/0211440).

The group data used here are

\[
 C_2(SU(N))=N,\qquad T(\mathbf N)=\frac12,
\]

and, with `T(5)=1` for `Spin(5)`,

\[
 C_2(Spin(5))=3,\qquad T(\mathbf4_{\rm spinor})=\frac12.
\]

## 3. The genuine low-energy coefficients

For three SM families, one complex Higgs doublet and any number of
hypercharge-neutral `N^c`, the separate contributions give

\[
\begin{split}
b_{0,3}&=11-\frac23(6)=7,\\
b_{0,2}&=\frac{22}{3}-4-\frac16=\frac{19}{6},\\
b_{0,Y}&=-\frac{41}{6}.
\end{split}
\]

Here `g_Y` is the unrescaled Standard-Model hypercharge coupling.  The
singlet neutrinos do not change any result.  Integrating the one-loop equation
gives

\[
 {1\over g_a^2(\mu)}={1\over g_a^2(\mu_0)}
 +{b_{0,a}\over8\pi^2}\log{\mu\over\mu_0}.
\]

For `b_0>0`, its formal strong scale is

\[
 \Lambda_a=\mu_0
 \exp\!\left[-{8\pi^2\over b_{0,a}g_a^2(\mu_0)}\right].
\]

Hypercharge instead has a formal ultraviolet Landau scale

\[
 \Lambda_Y^{\rm Landau}=\mu_0
 \exp\!\left[{48\pi^2\over41g_Y^2(\mu_0)}\right]
\]

and is not an infrared clock.

### Why the two asymptotically free SM factors do not solve Gate 760

- `g_3(\mu_0)` and `g_2(\mu_0)` are independent combinations of two bulk
  kinetic coefficients, junction kinetic terms and thresholds.  Their
  exponents are not outputs of the present geometry.
- The low-energy EFT and its couplings are defined only after `L` and its
  threshold have been supplied.  Using their measured values to solve back
  for `L` would be a fit and a logical circle.
- Colour confinement does not furnish a `Spin(5)/Spin(4)` order parameter.
  Weak-isospin running is interrupted by whatever electroweak vacuum the
  Hosotani potential produces; it likewise supplies no geometric radion
  equation.
- No operator in the frozen action equates either confinement length with
  the long-edge length, and no calculation fixes a matching constant `c_L`.

Thus the existence of ordinary dimensional transmutation is not the same as
a derived compactification or compositeness scale.

## 4. Short-edge Pati--Salam diagnostic

Suppose, only to expose the group arithmetic, that the intended three chiral
Pati--Salam families were treated as a four-dimensional theory over a
running window:

\[
 3\left[(4,2,1)+(\bar4,1,2)\right].
\]

Then

\[
\begin{array}{c|c|c|c}
\text{factor}&\sum_{\rm Weyl}T(R)&b_0&\text{formal scale from }w\\ \hline
SU(4)&6&32/3&w\exp[-3\pi^2/(4g_4^2(w))]\\
SU(2)_L&6&10/3&w\exp[-12\pi^2/(5g_L^2(w))]\\
SU(2)_R&6&10/3&w\exp[-12\pi^2/(5g_R^2(w))]
\end{array}
\]

This table is **not** a new mechanism.  The Pati--Salam vectors are removed
at the same boundary scale `w`; there is no lower-energy unbroken
Pati--Salam interval on which these formal scales can be reached.  Moreover
`g_4(w)`, `g_L(w)` and `g_R(w)` are three independent inputs.

For completeness, one vectorlike 4D level of the original 5D Dirac fields
would double the fermionic contribution and give

\[
 (b_{0,4},b_{0,L},b_{0,R})=\left({20\over3},-{2\over3},-{2\over3}\right).
\]

That discontinuity is a warning that an infinite KK tower is not described
by pretending the chiral zero-mode coefficient continues above `w`.

## 5. Long-edge mediator diagnostic

The `Spin(5)` spinor branches as

\[
 \mathbf4\longrightarrow(\mathbf2,\mathbf1)
 \oplus(\mathbf1,\mathbf2)
\]

under `Spin(4)=SU(2)_L x SU(2)_R`.  With `Y=T_R^3+X`, each pair
`Q_i+L_i` contains a vectorlike copy of the SM-family charge pattern,
including a neutral state, but by construction none is a zero mode.

If one complete mediator layer is viewed as 4D Dirac matter under the
unbroken **bulk** group, the general `N_Q,N_L` matter card gives

\[
\begin{split}
b_{0,3}^{\rm layer}&=11-{8\over3}N_Q,\\
b_{0,5}^{\rm layer}&=11-{2\over3}(3N_Q+N_L),\\
b_{0,X}^{\rm layer}&=-{4\over9}N_Q-{4\over3}N_L.
\end{split}
\]

For the frozen `N_Q=N_L=3`,

\[
 (b_{0,3}^{\rm layer},b_{0,5}^{\rm layer},b_{0,X}^{\rm layer})
 =\left(3,3,-{16\over3}\right).
\]

The two asymptotically free entries are only marginal at one loop.  In the
standard 4D Dirac convention

\[
 \beta(g)=-{b_0g^3\over16\pi^2}
           -{b_1g^5\over(16\pi^2)^2}+\cdots,
\]

the no-scalar coefficient is

\[
 b_1={34\over3}C_A^2-
 \sum_{\rm Dirac\ f}\left({20\over3}C_A+4C_2(R_f)\right)T(R_f).
\]

For the `Spin(5)` proxy,

\[
 C_A=3,\qquad T(\mathbf4)=\frac12,\qquad
 C_2(\mathbf4)=\frac54.
\]

The three coloured `Q_i` supply nine Dirac spinors and the three `L_i`
supply three more, so there are twelve spinors and

\[
 b_{1,5}= {34\over3}(3)^2
 -12\left(20+5\right){1\over2}
 =102-150=-48.
\]

The analogous `SU(3)` proxy has twelve Dirac fundamentals and

\[
 b_{1,3}=102-12\left(20+{16\over3}\right){1\over2}=-50.
\]

At face value the two-loop `Spin(5)` proxy has a zero at
`g_*^2=-16 pi^2 b_0/b_1=pi^2`, far outside a controlled weak-coupling
Banks--Zaks regime.  It therefore proves neither confinement nor a
`Spin(5)/Spin(4)` condensate.  More fundamentally, neither proxy is the RG
of an unbroken 4D zero-mode factor in this interval theory.

Equivalently, after branching to the Standard Model, the three vectorlike
family layers make the fermion-only shifts

\[
 (\Delta b_{0,3},\Delta b_{0,2},\Delta b_{0,Y})
 =\left(-8,-8,-{40\over3}\right).
\]

The latter is not the full beta function above a KK threshold: massive gauge
and `A_5` levels appear in the same region, and boundary conditions split the
tower.  A correct calculation uses threshold spectral functions.

Most importantly, `Spin(5)` has no four-dimensional gauge zero mode.  Its
boundary conditions already reduce the gauge symmetry, so

\[
 \Lambda_5^{\rm proxy}=\mu_0
 \exp[-8\pi^2/(3g_5^2(\mu_0))]
\]

is only a counterfactual 4D formula.  In the actual five-dimensional bulk,
`g_{H5,5}^2` is a length and any strong-coupling/cutoff estimate proportional
to `1/g_{H5,5}^2` simply exposes the independent dimensional input.

## 6. Composite reinterpretation audit

The frozen model contains a gauged `Spin(5)` on an interval and a Wilson-line
coset.  It does not contain a separate confining 4D theory whose **global**
symmetry demonstrably breaks as

\[
 Spin(5)\longrightarrow Spin(4).
\]

Making the existing bulk `Spin(5)` strongly coupled does not supply the
missing proof:

1. its strong scale is controlled by the dimensionful `g_{H5,5}^2` and the
   EFT cutoff;
2. no gauge-invariant forced bilinear and no vacuum-alignment calculation
   select the required coset;
3. confinement of the very gauge group used to define the Wilson line is not
   automatically a composite-Higgs completion of that Wilson line; and
4. the frozen `Q_i,L_i` masses and boundary mixings are independent, so even
   the active strong matter content is threshold-dependent.

A new hypercolour group could address this, but it is specifically excluded
by the Gate-760 no-fit rule.  The audit therefore finds no forced
compositeness clock.

## 7. Scale-map and radion audit

Even a genuine strong scale would not by itself determine the interval.  The
missing equation is a dynamical extremality condition for `L`.  With only
massless towers,

\[
 V(L,\theta)=L^{-4}F(\theta)
\]

has no finite stationary point in `L` unless `F(\theta)=0`, which leaves a
flat direction.  Adding a transmuted scale can produce

\[
 V(L,\theta)=L^{-4}{\cal F}(\theta,\Lambda L),
\]

but the existence and location of an extremum depend on a calculated
function, radion kinetic terms, boundary tensions and gravitational
counterterms.  None is fixed here.  Positing `L^{-1}=c_L\Lambda` would add the
missing result as an assumption, including the undetermined `c_L`.

The Gate-760 kills are consequently:

| kill | finding |
|---|---|
| `K760-AF` | SM factors are asymptotically free, but no forced AF sector is a clock for the `Spin(5)/Spin(4)` Higgs or the interval |
| `K760-UV` | every formal exponential contains an underived matched UV coupling |
| `K760-TH` | bulk masses, boundary conditions, boundary kinetics and junction mixings control KK thresholds and remain independent unless Gate 759 derives them |
| `K760-MAP` | no action or radion theorem derives `L^{-1}=c_L Lambda` |
| `K760-VAC` | no forced condensate with the required alignment exists; the Hosotani minimum is not yet determined |
| `K760-FIT` | not fired: no observed scale or mass was used in this audit |

`K760-UV` and `K760-MAP` are each independently fatal.  The appropriate
classification is `EXIT O`, rather than `EXIT R`, because the frozen theory
does not merely contain a natural clock with an unknown numerical value: it
contains no sector-to-length map at all.

## 8. Exact Hosotani calculation that would be licensed by a pass

This section specifies the calculation; it does not execute it.

### 8.1 Background and spectral problem

Choose a constant background in the four broken generators,

\[
 U(\theta)=P\exp\!\left(i\int_0^Ldy\,A_5\right)
 =\exp(i\theta^{\hat a}T^{\hat a}).
\]

A gauge transformation can remove the constant `A_5` from the long-edge
bulk operator and rotate one endpoint/projector by `U(theta)`.  For every
species `s` -- gauge, ghost, scalar fluctuation and fermion -- one must then:

1. solve its Euclidean bulk equation at momentum `p_E`, retaining its full
   family bulk-mass matrix;
2. impose both endpoint projectors and every boundary kinetic term;
3. include the short-edge Dirichlet-to-Neumann response at the shared
   junction;
4. include all local high/long-edge junction mixings in one coupled boundary
   matrix `M_s(p_E,theta)`; and
5. define the spectral function

\[
 \rho_s(-p_E^2;\theta)=\det M_s(p_E,\theta),
\]

whose analytically continued zeros are the complete KK masses.

This boundary-effective-action method is developed for 5D gauge and
gauge-Higgs theories by
[Panico and Wulzer](https://arxiv.org/abs/hep-th/0703287).  Explicit
`SO(5) x U(1)` gauge-Higgs calculations also show that the vacuum depends on
the chosen fermion and boundary data; see
[Hosotani](https://arxiv.org/abs/0901.2415).

### 8.2 Finite determinant

The renormalized holonomy-dependent one-loop functional is

\[
 V_1(\theta)-V_1(0)=
 {1\over2}\sum_s(-1)^{F_s}n_s
 \int{d^4p_E\over(2\pi)^4}
 \log{\rho_s(-p_E^2;\theta)\over
           \rho_s(-p_E^2;0)}.
\]

`n_s` is the signed physical multiplicity after the gauge, Goldstone and
ghost Hessians are combined.  The ratio, rather than either determinant
alone, removes the holonomy-blind local divergences.  Large gauge invariance
and the nonlocal nature of the Wilson phase underlie the finiteness; the
scope of the established all-order theorem and its non-Abelian extension is
stated carefully by
[Hosotani](https://arxiv.org/abs/hep-ph/0607064).

In this theory the determinant must contain:

- the `Spin(5)/Spin(4)`-charged gauge/ghost towers;
- all three coloured `Q_i` and colourless `L_i` towers;
- the high-edge chiral boundary values coupled through their junction
  mixings;
- the complete neutral sector with its actual Majorana/charge-conjugating
  domain; and
- the positive boundary kinetic Schur complement.

Colour gauge towers are holonomy-neutral by themselves and cancel from the
subtracted potential, but colour multiplies the `Q_i` contribution by three.
The high and long fermions cannot be assigned separate determinants once a
junction mixing is turned on.

### 8.3 Vacuum and masses

After running every independent coefficient to a common matching scale, a
licensed computation would find all stationary points

\[
 \partial_{\theta^{\hat a}}V_{\rm eff}=0
\]

and test the full Hessian and the residual gauge group.  The Wilson-angle
kinetic term must be computed independently,

\[
 {1\over2}Z_{\hat a\hat b}(\theta)
 \partial_\mu\theta^{\hat a}\partial^\mu\theta^{\hat b},
\]

including endpoint `F_{\mu5}^2` terms.  The canonically normalized Higgs mass
matrix is then

\[
 (m_H^2)^i{}_j=
 (Z^{-1/2})^{i\hat a}
 {\partial^2V_{\rm eff}\over
  \partial\theta^{\hat a}\partial\theta^{\hat b}}
 (Z^{-1/2})^{\hat b}{}_j
 \bigg|_{\theta_*}.
\]

`W`, `Z` and fermion masses must be read from the corresponding zeros of
`rho_s(p^2;theta_*)`; simple textbook relations may not be imposed in the
presence of two-edge junction kinetics and mixings.

### 8.4 Parameters that still prevent a prediction

The spectral problem is not numerical until the following are fixed by
structure rather than observation:

- `L`, `ell_w` and the radion/background metric;
- six factor-resolved 5D gauge couplings, three junction gauge kinetics and
  any permitted abelian kinetic mixing;
- Hermitian family bulk-mass and kinetic matrices for `Psi_L`, `Psi_R`, `Q`
  and `L`;
- every junction mixing matrix needed to communicate the Wilson line to the
  chiral families;
- all fermion endpoint projectors and their regulator-compatible phases;
- the neutral-sector Majorana matrix or a genuinely derived discrete twist;
- endpoint `F_{mu5}^2` and other kinetic normalizations entering `Z`; and
- quantized Chern--Simons/eta branches required by the anomaly calculation.

Changing these data changes the Fourier coefficients, vacuum angle and
Higgs Hessian.  Evaluating a benchmark point would demonstrate existence,
not derive electroweak dynamics.

## 9. No-fit decision and downstream licence

No measured weak scale, Higgs mass, top mass, neutrino mass or desired
hierarchy was inserted.  No gauge factor or multiplet was added, removed or
reweighted to improve a coefficient.

The findings are:

\[
\begin{array}{c|c}
\text{claim}&\text{result}\\ \hline
\text{forced 4D asymptotically free factor exists}&
\text{yes: ordinary }SU(3)_c\text{ and }SU(2)_L\\
\text{its UV coupling is derived}&\text{no}\\
\text{it has the required }Spin(5)/Spin(4)\text{ condensate}&\text{no}\\
\text{a physical 4D }Spin(5)\text{ clock exists}&\text{no}\\
L^{-1}=c_L\Lambda\text{ is derived}&\text{no}\\
\text{Hosotani determinant is formally defined}&\text{yes}\\
\text{Hosotani/electroweak prediction is licensed}&\text{no}
\end{array}
\]

Therefore

\[
 \boxed{\text{Gate 760 FAILS: EXIT O / 760-NO-FORCED-CLOCK-OR-SCALE-MAP}.}
\]

If Gate 759 itself returns `R`, `O` or `X`, that earlier failure is the first
dependency and independently blocks the calculation.  If Gate 759 were later
upgraded to `D` or `C`, this Gate-760 scale obstruction would still remain.
