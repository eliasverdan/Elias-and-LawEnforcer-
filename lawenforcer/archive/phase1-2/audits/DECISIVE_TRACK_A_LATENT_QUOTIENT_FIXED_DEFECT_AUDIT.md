# Decisive target, track A — latent quotient and fixed-defect audit

Status: **draft audit only; no canon or gate edited**

Question: does the current v94 corpus already contain a genuinely
metric-derived discrete isometry, quotient, fixed defect, spectral cover, or
factorized UV/IR cycle that can inherit a canonical physical self-adjoint
domain without a fitted coefficient?

## Result

There is one genuine kinematic advance:

> The tangent trace-reversal involution integrates globally, once the physical
> metric section \(g\) is used, to a natural conformal reflection
> \[
> {\cal C}_g(q)=|\det(g^{-1}q)|^{-1/2}q
> \]
> on each four-dimensional Lorentz-metric fibre. It is an exact DeWitt
> isometry for every nondegenerate \(\lambda\), and its fixed locus is the
> relative-unimodular hypersurface.

This gives a coefficient-free **kinematic fixed wall**, but not the required
physical UV defect:

- its total fixed set has dimension \(4+9=13\), rather than dimension four;
- its quotient is a noncompact half-line times the noncompact traceless fibre,
  not a compact \(S^1/\mathbb Z_2\);
- the Morse/Witten operator is not invariant, so no current physical operator
  descends to the quotient;
- the physical connection, particle lift, positive Hilbert realization and
  domain remain additional data;
- the reflection is orientation reversing in the vertical fibre and requires
  a Pin/complex-phase lift, exchanging the two half-spin bundles.

A second exact fibre isometry,
\[
{\cal I}_g(q)=gq^{-1}g,
\]
does fix the metric section \(\sigma_g(X)\) locally and hence has the desired
four-dimensional fixed component. It also fails: its local quotient is a
codimension-ten cone rather than a boundary, the lift of its transverse
\(-I_{10}\) has square \(-1\) in \(\operatorname{Spin}(6,4)\), and the full
operator is again not invariant.

The strongest two-end candidate, the suspended \(S^4/T^*\) geometry, has a
canonical radial domain with **no endpoint extension parameter**. But the
current MM \(S^4\) embedding is contradicted by Gate 747; even if separately
declared, its \(\operatorname{Spin}(5)\) is gravitational, its poles are
codimension-four orbifold points rather than interval boundaries, and it has
no continuous Wilson one-form.

Thus the current corpus contains a new kinematic involution but no latent
physical completion. Recommended classification:

> **KINEMATIC CANDIDATE FOUND / PHYSICAL QUOTIENT NOT DERIVED.**

### Decisive checklist

| Check | Exact answer | Consequence |
|---|---:|---|
| determinant exponent in dimension four | \(-2/4=-1/2\) | \({\cal C}_g\) inverts the relative determinant and squares to one |
| DeWitt isometry | yes, for every nondegenerate \(\lambda\) | a genuine fibre-metric symmetry, with no fitted coefficient |
| fixed-locus codimension | one in each fibre; dimension \(13\) over \(X\) | a kinematic wall, not a four-dimensional defect |
| quotient domain | conditional Neumann/Dirichlet parity at the one wall | canonical only for a separately invariant physical operator; the quotient remains a half-line |
| present Morse/Witten operator descends | no | the current dynamics cannot use that parity domain |
| \(S^4/T^*\) radial endpoint extension | none | both poles are limit-point; regularity is forced |
| \(S^4/T^*\) radius survives | yes, \(R_3\) | domain uniqueness does not derive the geometric scale |
| internal custodial \(\operatorname{Spin}(5)\) | no | the available \(\operatorname{Spin}(5)\) is gravitational and Gate 747 forbids the needed carrier |

## 1. Global conformal reflection integrating trace reversal

Let \(q\in Y_p\) be a Lorentzian bilinear form and let \(g=g_p\) be the
physical metric section. Define the coordinate-free positive scalar

\[
d_g(q)=|\det(g^{-1}q)|.
\]

For a vector space of dimension \(n\), set

\[
{\cal C}_g(q)=d_g(q)^{-2/n}q.
\]

In the programme's \(n=4\),

\[
\boxed{{\cal C}_g(q)=d_g(q)^{-1/2}q.}
\]

The exponent is forced. If \(q\mapsto aq\), its determinant changes by
\(a^n\); the exponent \(-2/n\) makes the determinant invert:

\[
d_g({\cal C}_gq)=d_g(q)^{-1}.
\]

It follows immediately that \({\cal C}_g^2=1\). Positive rescaling preserves
the Lorentz signature and chosen component.

Because the programme already has a smooth global metric section \(g\), the
relative determinant is a smooth positive scalar on the chosen Lorentz
component. Hence \({\cal C}_g\) is a globally defined smooth vertical bundle
automorphism over \(\operatorname{id}_X\), not merely a coordinate formula.
It is natural under pullback:
\[
 {\cal C}_{\varphi^*g}(\varphi^*q)=\varphi^*{\cal C}_g(q).
\]
Moreover, Levi--Civita parallel transport preserves \(g\) and relative
determinants, so it intertwines \({\cal C}_g\). This closes the
metric-bundle/gravitational automorphism check. It does not imply invariance of
the independent physical connection or particle operator.

### 1.1 Exact differential and the monolith involution

For \(h\in T_qY_p\),

\[
d({\cal C}_g)_q(h)
=d_g(q)^{-2/n}
\left[h-\frac{2}{n}\operatorname{tr}(q^{-1}h)q\right].
\]

At \(q=g\) and \(n=4\),

\[
d({\cal C}_g)_g(h)
=h-\frac12g\,\operatorname{tr}_g h
=\mathcal T(h).
\]

This is exactly the trace-reversal involution at
`paper/sm_from_lorentzian_metrics_standalone_clean.tex:1436-1462`.
Thus the tangent involution does have a natural global integration relative
to the already-present metric section. The otherwise unsupported phrases
“geometric \(\mathbb Z_2\) from conformal inversion” at
`paper/sm_from_lorentzian_metrics_standalone_clean.tex:13826-13828` and
`:13914-13917` can be given this precise kinematic meaning.

### 1.2 Exact DeWitt-isometry proof

Write

\[
X=q^{-1}h,\qquad Y=q^{-1}k,\qquad
t=\operatorname{tr}X,\quad s=\operatorname{tr}Y.
\]

Under \({\cal C}_g\),

\[
X'=X-\frac{2t}{n}I,\qquad
Y'=Y-\frac{2s}{n}I,
\]

so \(\operatorname{tr}X'=-t\) and
\(\operatorname{tr}Y'=-s\). Direct expansion gives

\[
\operatorname{tr}(X'Y')=\operatorname{tr}(XY).
\]

Therefore

\[
\begin{aligned}
G_{\lambda,{\cal C}_gq}
\bigl(d{\cal C}_g h,d{\cal C}_g k\bigr)
&=\operatorname{tr}(X'Y')
 +\lambda\operatorname{tr}X'\operatorname{tr}Y'\\
&=\operatorname{tr}(XY)+\lambda ts\\
&=G_{\lambda,q}(h,k).
\end{aligned}
\]

No value of \(\lambda\) or continuous coefficient is fitted.

Equivalently, with
\[
u=\frac1n\log d_g(q),
\]
the exact product decomposition of
`paper/sm_from_lorentzian_metrics_standalone_clean.tex:12563-12574` and
`:22236-22247` makes \({\cal C}_g\) the reflection \(u\mapsto-u\) while
leaving the determinant-one shape fixed.

### 1.3 Fixed locus, codimension and quotient

\[
\operatorname{Fix}({\cal C}_g)
=\{q:d_g(q)=1\}.
\]

Since
\[
d(\log d_g)_q(h)=\operatorname{tr}(q^{-1}h)
\]
is nonzero in the trace direction, this is a smooth codimension-one
hypersurface in each ten-dimensional fibre. Over the base,

\[
\dim\operatorname{Fix}({\cal C}_g)=4+9=13.
\]

It contains \(\sigma_g(X)\), but fixes every traceless shape of relative
determinant one. It is therefore not a four-dimensional brane.

The quotient of the trace line by this one reflection is

\[
\mathbb R_u/\langle u\mapsto-u\rangle\cong[0,\infty),
\]

not a compact interval. A compact \(S^1/\mathbb Z_2\cong[0,L]\) requires a
second reflection, equivalently a translation \(u\sim u+2L\). Neither the
second centre nor \(L\) follows from \({\cal C}_g\).

The fixed wall also retains the whole
\(\operatorname{SL}(4,\mathbb R)/\operatorname{SO}(3,1)\) continuum. The
ordinary trace on that factor diverges
(`paper/sm_from_lorentzian_metrics_standalone_clean.tex:12551-12574` and
`:10842-10851`). Integrating it out does not canonically turn the
thirteen-dimensional wall into a four-dimensional defect.

### 1.4 Why the current operator does not descend

The trace dynamics uses

\[
V(u)=Ae^{pu}-qu,\qquad p=9,\quad q=15
\]
at `paper/sm_from_lorentzian_metrics_standalone_clean.tex:13983-14025`.
No reflection about any centre is a symmetry:

\[
V'''(u)=Ap^3e^{pu}>0,
\qquad
V'''(u_0)=p^2q=1215.
\]

The Witten potential

\[
U(u)=A^2p^2e^{2pu}-Ap(2q+p)e^{pu}+q^2
\]
also has unequal ends:
\[
U(c+s)\to\infty,\qquad U(c-s)\to q^2
\quad(s\to\infty).
\]

Hence

\[
[H_W,{\cal C}_g]\ne0.
\]

The even and odd subspaces are not invariant under the current trace
operator. Consequently the no-fit parity domain of Gate 752 cannot be
obtained by equivariant descent for the current dynamics.

If one discards the Morse operator and separately declares an
\({\cal C}_g\)-invariant Laplace-type operator, Gate 752 applies:
even fields obey Neumann and odd fields Dirichlet at the wall, with no Robin
coefficient. That is a conditional replacement dynamics, not a derivation of
the present one.

### 1.5 Bundle and spin-lift costs

Fibrewise \({\cal C}_g\) is metric-derived. Promoting it to a symmetry of the
total physical operator additionally requires:

1. a horizontal connection for which \(g\) is parallel (the Levi-Civita
   connection supplies a gravitational candidate);
2. invariance of the independent physical \(K_\Delta\) connection and
   coefficient bundle;
3. a lift of the reflection to every particle bundle;
4. the Gate-591 positive Hilbert/polarization and closed-domain data.

Items 2–4 remain `E1-PHYS`/`S0-KREIN`/`S1-SA` in
`canon/FOUNDATION_CONTRACT_v94.md:105-111`.

The vertical differential of \({\cal C}_g\) has one \(-1\) eigenvalue and
nine \(+1\) eigenvalues, so it reverses vertical orientation. A fermionic
lift is Pin-like rather than an ordinary Spin action and exchanges the two
half-spin bundles. The programme's physical half-spin \(\mathbf{16}\) is
therefore not by itself an equivariant bulk carrier.

## 2. Full fibre geodesic inversion

There is a second natural involution:

\[
\boxed{{\cal I}_g(q)=gq^{-1}g.}
\]

Direct differentiation and cyclicity of trace show

\[
{\cal I}_g^2=1,\qquad
G_{\lambda,{\cal I}_gq}(d{\cal I}_g h,d{\cal I}_g k)
=G_{\lambda,q}(h,k).
\]

At \(q=g\),

\[
d({\cal I}_g)_g(h)=-h.
\]

Thus \(\sigma_g(X)\) is a locally isolated fixed component: this candidate
has the desired four-dimensional fixed locus without a location coefficient.
Indeed, the derivative of \({\cal I}_g-\operatorname{id}\) at \(g\) is
\(-2I_{10}\), so the implicit-function theorem makes the fixed point isolated
in each nearby fibre.

It gives a genuine **geometric singular-stratum candidate**, but not yet the
required physical defect:

- locally the quotient is
  \(\mathbb R^{10}/\{\pm1\}\), a codimension-ten orbifold cone, not a
  codimension-one boundary;
- it reverses the trace coordinate, so the same Morse/Witten obstruction
  prevents full-operator descent;
- its transverse action is \(-I_{10}\). A lift in
  \(\operatorname{Spin}(6,4)\) is the ten-dimensional volume element, whose
  square is
  \[
  \omega_{6,4}^2=(-1)^{10\cdot9/2}(-1)^4=-1.
  \]
  Hence no ordinary order-two Spin lift exists. The two lifts
  \(\pm\omega_{6,4}\) instead generate the same fermionic
  \(\mathbb Z_4^f\) up to central fermion parity; accepting that extension
  requires a declared fermionic orbifold symmetry but no continuous
  coefficient. A genuinely order-two \(\operatorname{Spin}^c\) lift can be
  obtained by multiplying by \(\pm i\), at the cost of determinant-line/lift
  data.

For the scalar Riemannianized cone, the reduced transverse \(s\)-wave has
inverse-square coefficient
\[
 \frac{(10-1)(10-3)}4=\frac{63}{4}>\frac34,
\]
and every higher angular channel is larger. The tip is therefore limit-point
and the punctured-cone scalar Laplacian is essentially self-adjoint: its
regular/Friedrichs domain has no extension parameter. This is a no-fit domain,
but not an activation mechanism. Current physical fields are defined on the
four-dimensional base, not as a quotient field theory on this ten-transverse
cone; the independent physical connection is not shown equivariant; and
orbifold geometry alone does not create a localized twisted sector. A
\(\Delta\) field/action at the fixed section would still have to be added.

## 3. The \(S^4/T^*\) suspension and its radial domain

The strongest existing two-pole construction is recorded at
`paper/sm_from_lorentzian_metrics_standalone_clean.tex:34692-34737`:
\(T^*\) acts freely on the equatorial \(S^3\) and fixes the north and south
poles of \(S^4\). The quotient is the suspension of \(S^3/T^*\), with two
local \(B^4/T^*\) cone points. Gate 437 makes the distinction explicit at
`gates/400-499/LARGE_SCALE_TOPOLOGY_TRANSPORT_GATE_v94.md:548-571`.

This is a real orbifold fixed-point geometry, not a smooth free quotient.

### 3.1 No endpoint extension parameter

The monolith's separated Dirac square is

\[
H_k=-\frac{d^2}{d\chi^2}
 +\frac{(k+\frac32)^2-\frac14}{\sin^2\chi},
\qquad 0<\chi<\pi,\quad k\ge0
\]
at `paper/sm_from_lorentzian_metrics_standalone_clean.tex:34740-34777`.
The inverse-square coefficient is

\[
a_k=(k+\tfrac32)^2-\tfrac14=(k+1)(k+2)\ge2.
\]

Near either pole, the two formal solutions behave as

\[
u_{\rm reg}\sim\chi^{k+2},
\qquad
u_{\rm sing}\sim\chi^{-k-1}.
\]

Only the first is in \(L^2(d\chi)\). Both endpoints are therefore
limit-point for every allowed \(k\). The minimal radial operator is
essentially self-adjoint and has **no endpoint extension parameter**.
The displayed conditions \(u(0)=u(\pi)=0\) are forced regularity conditions,
not fitted Dirichlet data. This removes an endpoint matching coefficient; it
does **not** determine the sphere radius \(R_3\), which remains the geometric
scale multiplying the spectrum.

Equivalently, once the round \(S^4\) and its gravitational
\(T^*\subset\operatorname{Spin}(4)\) lift are declared, the closed-manifold
Dirac operator is self-adjoint and its restriction to the closed
\(T^*\)-equivariant subspace remains self-adjoint. Character twists can label
discrete sectors, but no continuous endpoint angle appears. This is a
canonical **gravitational radial** domain, not yet a canonical physical
particle-bundle endpoint domain.

This is the strongest positive domain result in the candidate.

### 3.2 Why the orbit interval is not a physical extra cycle

The finite \(T^*\) quotient remains four-dimensional:

\[
(S^4/T^*)\setminus\{N,S\}
\cong(0,\pi)\times(S^3/T^*).
\]

The interval is the cohomogeneity-one/radial coordinate, not the quotient
space of the finite \(T^*\) action. Restricting to angular invariant modes is
a spectral truncation, not derivation of a one-dimensional physical base.
The poles are codimension-four orbifold points, not codimension-one
endpoints carrying independent gauge parities.

The suspension has
\[
H^1(S^4/T^*;\mathbb R)=0.
\]
Thus no continuous harmonic one-form or Wilson modulus lives on it. Any
orbifold holonomy is discrete; it cannot supply the four continuous
gauge-Higgs coordinates.

### 3.3 The internal-\(\operatorname{Spin}(5)\) obstruction

Gate 747 gives two exact obstructions:

1. At
   `gates/700-799/SPECTRAL_PARTICLE_GRADING_AND_HIGGS_BIRTH_GATE_v94.md:418-471`,
   the current carrier has zero colorless
   \((\mathbf1,\mathbf4)\) multiplicity and
   \[
   C_{\mathfrak{so}(6,4)}(\mathfrak{so}(6))
   =\mathfrak{so}(4),
   \]
   of dimension six rather than ten. The needed internal custodial
   \(\mathfrak{so}(5)\) is absent.
2. At `:475-505`, the induced Lorentz embedding contains no
   \((\tfrac12,\tfrac12)\) vector, so it cannot extend to the claimed
   \(\mathfrak{so}(1,4)\) by four translations.

There is an independent geometric check. The Euclidean fibre
\(\operatorname{SL}(4,\mathbb R)/\operatorname{SO}(4)\) is a symmetric space
of noncompact type with nonpositive sectional curvature. A totally geodesic
round \(S^4\) would inherit positive sectional curvature, which is
impossible. Equivalently, \(\operatorname{SO}(5)\) is not a subgroup acting
transitively inside this \(\operatorname{SL}(4,\mathbb R)\) geometry.

Thus the monolith's claimed totally geodesic MM \(S^4\) is not a current
metric-fibre theorem. A separately supplied Cartan/soldering
\(\operatorname{SO}(5)/\operatorname{SO}(4)\) can exist, but its
\(\operatorname{SO}(4)\) is Euclidean Lorentz and its tetrad is a spacetime
vector-valued one-form. It is not the internal custodial group or a scalar
Higgs. This gravitational-versus-custodial distinction is also stated
canonically at
`gates/700-799/HIGGS_INSULATION_AND_BARYON_TRIALITY_GATE_v94.md:164-167`.

Even on the declared Euclidean orbifold, Gate 454 finds a nonzero localized
graviton/ghost cone coefficient and an unfixed finite point coupling
\(c_{T^*}(\mu)\):
`gates/400-499/ORBIFOLD_HH_AMPLITUDE_GATE_v94.md:179-207`.
The canonical operator domain therefore does not make the quantum localized
action parameter-free.

## 4. Other latent constructions: scoped exhaustion

### Canonical \(\mathbb Z_3\) cover

The cover
\[
S^3/Q_8\longrightarrow S^3/T^*
\]
is genuine and metric-compatible, but its deck action is free and has no
fixed defect. More decisively, it does not extend over the index-carrying
interior:
`gates/300-399/RELATIVE_APS_GENERATION_OPERATOR_GATE_v94.md:9-40` and
`:42-93`. Its strongest operator is an externally selected direct sum of
three relative APS problems, not the pushforward of one bulk operator
(`:95-159`).

The \(D_4\) triality cap does have two isolated fixed points, but its
equivariant index vanishes and it admits no closed equivariant completion:
`paper/sm_from_lorentzian_metrics_standalone_clean.tex:6866-6945`. It remains
an auxiliary index cap.

### Mapping tori

Every mapping-torus occurrence in the current corpus belongs to
Dai–Freed anomaly transport. It is a parameter-space interpolation cycle,
not a physical fifth dimension. The corpus explicitly prevents reusing the
physical thermal circle because the spin structures differ:
`gates/600-699/RELATIVE_DETERMINANT_LINE_ETA_PHASE_GATE_v94.md:473-498`.

### Spectral covers

A literal corpus search finds no spectral-cover, cameral-cover, or
eigenvalue-cover construction. The nearest construction is the character
cover above, whose interior extension is topologically obstructed.

### Endpoint automorphism lifts

Gate 750 constructs globally coherent normalizer intertwiners
\({\cal P}_0,{\cal P}_\pi\), but only after declaring the extended
\(K_{\Delta,5}\) interval. It explicitly records the equivariant structure as
new boundary data:
`gates/700-799/SHARED_ORBIFOLD_HIGGS_SEGRE_PROJECTOR_GATE_v94.md:83-133`.
It does not generate the interval.

### Existing product structures

The exact trace/traceless product is metric-derived, but its heat traces
multiply and its coefficients convolve
(`paper/sm_from_lorentzian_metrics_standalone_clean.tex:12278-12318`).
It is not a sequestering direct sum. The finite product spectral triple at
`gates/200-299/PRODUCT_SPECTRAL_ACTION_EQUIVALENCE_v94.md:27-48` is likewise
a tensor product after the finite physical data are supplied; it is not an
extra fixed-defect geometry.

## 5. Concrete future candidate and kill tests

The lowest-cost genuinely new route exposed by this audit is not to invent an
arbitrary brane, but to test the metric-derived \({\cal C}_g\) or
\({\cal I}_g\) involution against a modified physical completion.

### Candidate C — unimodular reflection wall

Prerequisites:

1. retain \({\cal C}_g\) as the exact geometric involution;
2. replace or derive trace dynamics that commutes with it;
3. supply a Pin/particle-bundle lift on the full \(S^+\oplus S^-\) carrier;
4. prove a positive physical Hilbert realization invariant under the lift;
5. confine or compactify the traceless wall directions without a fitted
   projection;
6. localize and activate \(\Delta\) while proving the Higgs communication
   operator vanishes.

Kill tests:

- any nonzero \([D_{\rm phys},{\cal C}_g]\);
- any free second-reflection centre or radius;
- retention of the unconfined \(\operatorname{SL}(4)/\operatorname{SO}(3,1)\)
  continuum;
- a lift that requires an undeclared mirror family or determinant line;
- a localized counterterm whose finite coefficient is independent data;
- any off-diagonal UV/IR communication that reopens positive-power-\(w\)
  Higgs terms.

### Candidate I — metric-section cone defect

Prerequisites:

1. use \({\cal I}_g\) and supply a fermionic
   \(\mathbb Z_4^f\) or \(\operatorname{Spin}^c\) lift;
2. construct an invariant physical operator on the cone quotient;
3. derive localized degrees of freedom at \(\sigma_g(X)\);
4. show that their couplings preserve particle triality and do not communicate
   high-scale powers to the Higgs.

Kill tests:

- demanding an ordinary order-two Spin lift;
- treating a codimension-ten cone as an interval boundary;
- inferring localized matter from essential self-adjointness;
- using the non-invariant Morse operator.

## 6. Machine-checkable certificate

The companion probe should verify:

1. dimension-four exponent \(-1/2\);
2. determinant inversion and \({\cal C}_g^2=1\);
3. exact DeWitt norm preservation over rational matrices;
4. \(d{\cal C}_g|_g=\mathcal T\);
5. fixed-wall fibre dimension \(9\), total dimension \(13\);
6. one reflection gives one half-line endpoint;
7. Morse third derivative \(1215\);
8. exact \({\cal I}_g^2=1\), its DeWitt isometry and isolated fixed section;
9. \(\omega_{6,4}^2=-1\) and scalar-cone coefficient \(63/4\);
10. \(S^4\) radial coefficients \(a_k=(k+1)(k+2)\ge2\) and only one
   \(L^2\) endpoint branch;
11. \(H^1(S^4/T^*;\mathbb R)=0\);
12. zero colorless \((1,4)\) multiplicity and dimensions \(6\ne10\);
13. exact canonical source markers for every logical-status seam.

The certificate output must distinguish:

- `metric_conformal_involution_derived=true`;
- `kinematic_fixed_wall_derived=true`;
- `metric_section_fixed_component_derived=true`;
- `physical_four_dimensional_defect_derived=false`;
- `full_operator_equivariance_derived=false`;
- `compact_interval_derived=false`;
- `s4_radial_domain_unique=true`;
- `internal_spin5_derived=false`.
