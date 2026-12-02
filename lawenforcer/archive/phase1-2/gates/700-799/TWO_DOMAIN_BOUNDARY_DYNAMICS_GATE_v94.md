# Gate 758: minimal two-domain boundary dynamics and no-scale obstruction (v94)

**Date:** 2026-08-31  
**Certificate:** scripts/758_two_domain_boundary_dynamics.py  
**Workplan:** workplans/TWO_DOMAIN_BOUNDARY_BREAKING_GATE758_WORKPLAN.md  
**Dependencies:** Gates 748--757  
**Status:** **EXIT R / 758-TWO-DOMAIN-NOSCALE -- A DECLARED TWO-EDGE LOCAL THEORY HAS THE EXACT GAUGE/HIGGS ZERO-MODE CENSUS AND NO FIXED-BACKGROUND POSITIVE-POWER-\(w\) WILSON-HIGGS MASS, BUT THE LOW SCALE, FERMION BRIDGE, LOCALIZED ANOMALY AND GRAVITATIONAL COMPLETION ARE NOT DERIVED**

## 1. Executive result

There is a coherent minimal successor to the failed shared-bulk scalar
construction.

Use two five-dimensional edges which meet only at a four-dimensional
Standard-Model junction.  A short edge carries Pati--Salam gauge fields and
breaks Pati--Salam to the Standard Model by boundary conditions.  A separate
long edge carries
\(SU(3)_c\times\operatorname{Spin}(5)\times U(1)_X\); its four
\(\operatorname{Spin}(5)/\operatorname{Spin}(4)\) components of \(A_5\) are
the Wilson Higgs.  There is no \(\Delta\), no field with support on both
edges, and no primitive bilocal operator connecting their far endpoints.

The bosonic zero-mode census then works exactly:

\[
\begin{array}{c|c}
\text{sector}&\text{massless four-dimensional fields}\\ \hline
\text{short Pati--Salam edge}&12\ \text{Standard-Model gauge bosons}\\
\text{long Higgs edge}&12\ \text{Standard-Model gauge bosons}
 \text{ identified diagonally, plus }4\ A_5\text{ Higgs modes}.
\end{array}
\]

Every unwanted Pati--Salam vector has first mass
\(\pi/(2\ell_w)\), and the long edge has no coloured scalar zero mode.
The construction therefore passes the frozen spectrum test.

It also yields a precise fixed-background firewall.  In a microscopic local
theory with the residual five-dimensional Ward identity, a positive
self-adjoint coupled domain, no endpoint-spanning primitive operator, a
uniformly nonsingular kinetic Schur complement and no anomaly, the
holonomy-dependent effective action has

\[
 m_{H,\mathrm{can}}^2(w,L)
 =\frac1{L^2}\left[
 c_0+c_{\log}\log(wL)+
 \sum_{q>0}\frac{c_q}{(wL)^q}
 +O(e^{-c wL})\right].
\]

There is no term \(c_p w^p\), \(p>0\), and in particular every
\(w^2H^\dagger H\) channel vanishes.  This is stronger than merely omitting
one scalar portal: local polynomial ultraviolet terms cannot see a flat
Wilson holonomy, while every admitted nonlocal route either lives on the
long edge at scale \(L^{-1}\) or is controlled by a contractive boundary
response.  The theorem is conditional on a fixed gravitational background.
Radion and gravitational backreaction are not covered.

Removing \(\Delta\) also exposes a new algebraic Majorana possibility.  The
particle-triality operation can be combined with a Pati--Salam gauge
transformation \(h_B\) so that the all-left \(N^c\) is neutral.  A boundary
\(N^cN^c\) term is then compatible with the compensated remnant, while the
same remnant acts on low-energy gauge invariants as \(\omega^{4B}\) and still
forbids \(\Delta B=1,2\).  This is an opening, not a derived neutrino theory:
the charge-conjugating boundary domain, family tensor and localized
anomaly/inflow phase are not yet fixed.

The decisive failure is the low scale.  A massless Casimir term does not
stabilize \(L\); a massive term with mass \(w\) makes \(L^{-1}\) track \(w\);
and the two-loop gauge minimum fixes an absolute length only in terms of the
independent dimensionful coupling \(g_5^2\).  Dimensional transmutation is
the only credible no-new-dimensionful-input route found, but the present
architecture neither forces a transmuting sector nor derives
\(L^{-1}=c_L\Lambda\).  The model is technically natural as an external EFT,
not yet dynamics derived by the metric bundle.

The result is therefore

\[
\boxed{\text{EXIT R / 758-TWO-DOMAIN-NOSCALE}.}
\]

## 2. The frozen two-edge theory

### 2.1 Graph and support category

Let the physical internal graph have two edges

\[
 I_w=[-\ell_w,0],\qquad I_H=[0,L],
\]

with common four-dimensional vertex \(J=X^4\times\{0\}\).  The bulk
manifolds are

\[
 {\cal M}_w=X^4\times I_w,\qquad
 {\cal M}_H=X^4\times I_H.
\]

The short edge has

\[
 G_w=\frac{\operatorname{Spin}(6)\times\operatorname{Spin}(4)}
 {\langle(-1,-1)\rangle},
\]

and the long edge has

\[
 G_H=SU(3)_c\times\operatorname{Spin}(5)\times U(1)_X,
\qquad X=\frac{B-L}{2}.
\]

Only the common subgroup

\[
 H=G_{\rm SM},\qquad
 Y=T_R^3+\frac{B-L}{2},
\]

is gauged at \(J\).  A microscopic field has support on one edge or on the
junction, never on both edge interiors.  The action category contains local
bulk and junction operators but no primitive open-Wilson-line kernel joining
\(-\ell_w\) to \(L\).

This support declaration is the essential change from Gate 750.  The
operator \(|D_5\Delta|^2\), which generated \(g_5^2w^2A_5^2\) when
\(\Delta\) and the Higgs occupied the same bulk, is absent because
\(\Delta\) itself is absent and the high domain has no Higgs \(A_5\) zero
mode.

### 2.2 Minimal action

On a fixed four-dimensional gravitational background, the minimal bosonic
action is

\[
\begin{split}
S_{\rm bos}={}&-
\sum_{A\in\{4,L,R\}}\frac1{4g_{w5,A}^2}
\int_{{\cal M}_w}\!\operatorname{tr}F_{w,A}^2
-\sum_{B\in\{3,5,X\}}\frac1{4g_{H5,B}^2}
\int_{{\cal M}_H}\!\operatorname{tr}F_{H,B}^2\\
&-\frac14\int_J\!
\left(z_3F_3^2+z_2F_2^2+z_1F_Y^2\right)
+S_{\rm gf}+S_{\rm gh}.
\end{split}
\]

The signs in the first line mean the sum of the two negative Yang--Mills
terms.  Fermion bulk actions and local junction kinetic/mixing operators may
be added only after their representations and domains are declared.  The
gravity/radion action is deliberately not hidden in this fixed-background
definition.

The six factor-resolved bulk coefficients are independent.  A parent metric
trace could later relate them, but the present two-domain action contains no
such theorem.  Identifying the Standard-Model boundary connection constrains
the measured four-dimensional combinations; it does not equate the bulk
coefficients.

At the junction the Standard-Model connections are identified,

\[
 A_{\mu,w}^{H}|_J=A_{\mu,H}^{H}|_J=A_{\mu,J},
\]

and variation gives a weighted Kirchhoff condition

\[
 \frac1{g_{w5}^2}n_wF_w^{5\mu}
 +\frac1{g_{H5}^2}n_HF_H^{5\mu}
 +\sum_{a=3,2,1}z_a{\cal P}_aD_\nu F_a^{\nu\mu}
 =J^\mu_J .
\]

Gauge transformations agree on \(H\) at \(J\).  Orthogonal broken
parameters vanish there.

### 2.3 Boundary domain

Write

\[
 \mathfrak g_w=\mathfrak h\oplus\mathfrak h_w^\perp .
\]

At \(y=-\ell_w\), the full Pati--Salam algebra is preserved:

\[
 \partial_5A_\mu^{\mathfrak g_w}=0,\qquad
 A_5^{\mathfrak g_w}=0.
\]

At \(J\),

\[
\begin{array}{c|cc}
&A_\mu&A_5\\ \hline
\mathfrak h&N&D\\
\mathfrak h_w^\perp&D&N .
\end{array}
\]

For the long edge define

\[
 \mathfrak k=\mathfrak{su}(3)_c\oplus\mathfrak{spin}(4)
 \oplus\mathfrak u(1)_X,\qquad
 \mathfrak g_H=\mathfrak k\oplus\mathfrak m_4.
\]

At \(J\), \(H\) is preserved.  At \(y=L\), \(K\) is preserved.  Thus

\[
\begin{array}{c|cc}
\text{long-edge generator}&A_\mu&A_5\\ \hline
\mathfrak h&NN&DD\\
\mathfrak k\ominus\mathfrak h&DN&ND\\
\mathfrak m_4=\mathfrak{spin}(5)/\mathfrak{spin}(4)&DD&NN .
\end{array}
\]

Here the first boundary label is at \(J\).  These separated
Dirichlet/Neumann conditions are the quadratic-form domain; ghosts and
gauge-fixing fields must be assigned the compatible BRST domain.

## 3. Exact spectrum and the rank-reduction caveat

The dimensions are

\[
\dim G_w=15+6=21,\qquad \dim H=8+3+1=12.
\]

The twelve \(H\) vectors have \(NN\) boundary conditions and constant zero
modes.  The nine \(G_w/H\) vectors have \(DN\) conditions and

\[
 m_{w,n}=\frac{(n+\tfrac12)\pi}{\ell_w},
\qquad n=0,1,\ldots .
\]

Their \(A_5\) partners have \(ND\) conditions and no zero mode.  Define the
high gauge-boson scale internally by

\[
 w:=m_{w,0}=\frac{\pi}{2\ell_w}.
\]

No observed scale has been used in this definition.

For the long edge,

\[
\dim G_H=8+10+1=19,\qquad
\dim K=8+6+1=15.
\]

The twelve Standard-Model vectors are \(NN\).  The three elements of
\(\mathfrak k\ominus\mathfrak h\) have mixed boundary conditions and no
zero mode.  The four generators in
\(\mathfrak m_4\) have \(DD\) vectors and \(NN\) fifth components.  Hence

\[
\boxed{A_{5,0}\in\mathbf4\text{ of }SO(4)
=(\mathbf2,\mathbf2),}
\]

which is one colourless Higgs bidoublet, or one complex Standard-Model
doublet after the usual \(Y=T_R^3+X\) embedding.  There is no coloured
scalar zero mode.

The diagonal junction condition leaves one, not two, massless copies of each
Standard-Model vector.  Its four-dimensional inverse coupling begins as

\[
 \frac1{g_a^2}
 =\frac{\ell_w}{g_{w5,a}^2}
 +\frac{L}{g_{H5,a}^2}+z_a+\cdots ,
\qquad a=3,2,1.
\]

This relation demonstrates rather than removes the independent gauge and
boundary coefficients.

There is an important rank caveat.  Pati--Salam to Standard Model is not the
fixed algebra of an involutive automorphism of
\(\mathfrak{su}(4)\oplus\mathfrak{su}(2)_L\oplus\mathfrak{su}(2)_R\).
An automorphism cannot continuously mix the non-isomorphic simple ideals so
as to retain only
\(Y=T_R^3+(B-L)/2\); inner parities preserve rank, and exchanging the two
\(\mathfrak{su}(2)\) ideals retains a diagonal \(\mathfrak{su}(2)\), not the
Standard Model.

The declared condition is nevertheless a classically consistent subgroup
boundary reduction.  Since \(\mathfrak h\) is a subalgebra and
\([\mathfrak h,\mathfrak h_w^\perp]\subseteq\mathfrak h_w^\perp\), its
orthogonal Neumann/Dirichlet split cancels the Yang--Mills boundary form and
is closed under the residual gauge algebra.  Boundary-condition consistency
and BRST/unitarity constraints in Higgsless gauge theories are analysed by
[Ohl and Schwinn](https://arxiv.org/abs/hep-ph/0312263).

Thus no continuous boundary mass or hidden scalar is required in the
declared EFT.  But the rank-reducing projector is external data, not yet
forced by the metric bundle.  Replacing it by a Wilson line would add a
holonomy/Higgs-like datum rather than derive it; rank reduction by Wilson
lines is discussed in [hep-th/0504117](https://arxiv.org/abs/hep-th/0504117).

## 4. Fixed-background no-positive-power-\(w\) theorem

### 4.1 Precise premises

The following theorem applies to the declared nongravitational theory only
when all eight premises hold:

1. the microscopic action is local on the two-edge graph;
2. no field has support connecting the two far endpoints;
3. the residual five-dimensional Ward/BRST identity is exact in the
   regulator and threshold matching;
4. every gauge, Goldstone, ghost, fermion and mediator block has a common
   positive self-adjoint coupled domain;
5. the boundary Dirichlet-to-Neumann operators are positive and have no
   \(w\)-dependent light pole;
6. the Higgs kinetic Schur complement is positive, uniformly nonsingular
   and is canonically normalized only after all boundary dressings;
7. localized gauge and compensated-triality anomalies are cancelled without
   a Ward-breaking counterterm; and
8. \(L\) is held fixed while \(w\to\infty\).

Premise 8 is a theorem scope, not a derived fact.  Section 7 explains why the
current programme cannot yet promote it to a gravitational statement.

### 4.2 Local part

For each Higgs coset generator, the boundary gauge parameter obeys

\[
 \epsilon^{\hat a}|_{\partial I_H}=0,\qquad
 \partial_5\epsilon^{\hat a}|_{\partial I_H}\ \text{arbitrary},
\]

and therefore

\[
 \delta A_5^{\hat a}|_{\partial I_H}
 =g_{H5}^{-1}\partial_5\epsilon^{\hat a}+\cdots .
\]

No local bulk or boundary polynomial in an undifferentiated \(A_5^{\hat a}\)
is gauge invariant.  Hence

\[
 [w^p A_5^2]_{\rm local}=0,\qquad p\ge0,
\]

including \(p=2\).  In BRST language these operators are absent from
\(H^0(s|d)\), so their coefficients and beta functions vanish in a
Ward-preserving local scheme.  Explicit orbifold calculations of the absent
brane mass and surviving wave-function terms are given in
[hep-ph/0206029](https://arxiv.org/abs/hep-ph/0206029) and
[hep-th/0204223](https://arxiv.org/abs/hep-th/0204223).

Local high-edge loops may generate powers of \(w\) in vacuum energy or local
gauge coefficients.  They cannot see the flat long-edge holonomy.  After
subtracting the zero-holonomy functional, every such polynomial term cancels.
This is why the theorem concerns the Wilson-Higgs mass, not the cosmological
constant.

### 4.3 Boundary response and nonlocal part

Integrating out a positive scalar channel on a short interval gives at the
junction

\[
 B_N(p)=p\tanh(p\ell_w)
       =p^2\ell_w+O(p^4\ell_w^3)
\]

when its far endpoint is Neumann, and

\[
 B_D(p)=p\coth(p\ell_w)
       =\ell_w^{-1}+\frac13p^2\ell_w+O(p^4\ell_w^3)
\]

when its far endpoint is Dirichlet.  The associated reflection coefficient

\[
 r_B(p)=\frac{p-B(p)}{p+B(p)}
\]

obeys \(|r_B|\le1\).  As \(w=\pi/(2\ell_w)\to\infty\), the first response
decouples as a short Neumann stub and the second saturates to a Dirichlet
wall.  Neither sends a mass proportional to \(w\) into a long-edge zero
mode.

For matrices the same result follows from

\[
 R_B=(pI-B)(pI+B)^{-1},\qquad
 I-R_B^\dagger R_B=4pB(pI+B)^{-2}\ge0.
\]

The holonomy-dependent determinant has transfer form

\[
 \Delta V(\theta,w)=\frac{\sigma}{2}
 \int\frac{d^4p}{(2\pi)^4}
 \log\det\!\left[
 1-R_J(p,w)U(\theta)R_L(p)U^{-1}e^{-2\kappa L}
 \right]_{\theta-0}.
\]

Contractivity, the gap and the propagation factor permit dominated
large-\(wL\) expansion:

\[
 \Delta V(\theta,w)
 =L^{-4}\left[
 F_\infty(\theta)+
 O((wL)^{-1})+O(e^{-c wL})\right],
\]

with logarithmic \(w\)-dependence allowed through renormalized dimensionless
couplings.  Therefore the canonically normalized quadratic term has the form
stated in Section 1 and

\[
\boxed{\operatorname{Coeff}[w^pH^\dagger H]=0
\quad\text{for every }p>0.}
\]

This result is saturation, not a zero Higgs potential.  The finite Hosotani
functional remains \(O(L^{-4})\), so generically
\(m_H^2=O(g_4^2/(16\pi^2L^2))\).  The Abelian-torus all-order result in
[Hosotani](https://arxiv.org/abs/hep-ph/0607064) does not by itself prove the
full non-Abelian orbifold BRST statement required here.

## 5. Complete leakage ledger

| channel | result in the frozen theory | exact status |
|---|---|---|
| elementary \(w^2H^\dagger H\) portal | no elementary \(H\); the Higgs is a holonomy | absent |
| shared \(|D_5\Delta|^2\) | no \(\Delta\), no shared bulk field | absent |
| local bulk or junction \(w^pA_5^2\) | excluded by the remnant shift | exact if the Ward identity and regulator survive |
| boundary \(F_{\mu5}^2\) and higher derivatives | allowed and independently running | safe only after positive nonsingular canonical normalization |
| tree mediator exchange | no spanning mediator in the frozen spectrum | absent by the declared support category; every later mediator reopens the audit |
| heavy threshold loops | local polynomial part is holonomy blind; dimensionless couplings may receive logs | no positive-\(w\) Higgs mass under the theorem premises |
| finite Wilson determinant | \(L^{-4}F(\theta)\) with inverse-\(wL\) or exponential corrections | nonzero but \(L\)-controlled |
| primitive bilocal Wilson portal | excluded from the microscopic local action | an axiom of the successor, not derived from current metric data |
| generated bilocal propagation | possible only through a declared connecting field | safe only with a uniform gap and no \(w\)-growing linear source |
| finite-thickness overlap | there is no common collar or shared profile on the strict graph | exactly absent in this architecture; smoothing the vertex reopens it |
| fermion/Majorana response | not yet specified completely | must have no \(w\)-dependent light pole |
| gauge kinetic mixing | allowed where symmetries permit it | independent coefficient and Schur-complement obligation |
| Chern--Simons/anomaly inflow | may redistribute localized anomalies | unclosed until the actual fermion/projector spectrum is fixed |
| radion, warp and gravity | high-edge vacuum energy can make \(L=L(w)\) | outside the fixed-background theorem and presently open |

The table explains the precise sense in which “every \(w^2H^\dagger H\)
channel vanishes.”  It is proved for the complete local nongravitational
theory in the frozen support category under the listed operator-domain
premises.  It is not proved after allowing an arbitrary bilocal EFT,
Ward-breaking anomaly, singular kinetic matrix or dynamical radion.

## 6. No-\(\Delta\) Majorana and baryon fork

Let \(\omega=e^{2\pi i/3}\) and retain the all-left particle charges

\[
 q(L,N^c,H)=(1,2,0)\pmod3.
\]

Bare particle triality alone gives \(N^cN^c\) charge one and would forbid a
fixed Majorana mass.  The boundary reduction supplies a different
possibility.  Define

\[
 h_B=\operatorname{diag}
 \left(e^{2\pi i/9},e^{2\pi i/9},
 e^{2\pi i/9},\omega^2\right)\in SU(4)
\]

and combine it with particle triality:

\[
 g_B=PA\cdot h_B.
\]

Although \(h_B\) is not itself in the junction gauge group \(H\), it
normalizes the \(H\)-projector and therefore defines a candidate discrete
automorphism of the boundary domain.  Establishing that it acts on the full
fermion, ghost and regulator domain is part of the anomaly obligation below.
The determinant is one and

\[
 h_B^3=\operatorname{diag}(\omega,\omega,\omega,1),
\]

the colour-centre operation on the Pati--Salam fundamental.  The lepton
component of the all-left \(\bar{\mathbf4}\) field \(N^c\) receives
\(\omega^2\) from \(PA\) and \(\omega\) from \(h_B\), hence is neutral under
\(g_B\).  Consequently

\[
 \frac12N^{cT}C{\cal M}_NN^c\,\delta_J
\]

is algebraically allowed without a \(\Delta\) VEV.  On gauge-invariant
low-energy operators the same operation reduces to

\[
 g_B:\ {\cal O}\longmapsto\omega^{4B({\cal O})}{\cal O},
\]

so

\[
 \Delta B=1,2\quad\Longrightarrow\quad C_{\cal O}=0.
\]

This compensated construction preserves the strongest Gate-748 baryon
selection while removing its rank-one-vacuum antecedent.  It does not prove
that a local Majorana term is generated or determine the complex symmetric
family matrix \({\cal M}_N\).

A second no-\(\Delta\) possibility is a charge-conjugating or
Scherk--Schwarz fermion domain on a covering circle of radius \(R_B\):

\[
 M_n=\frac{n+\alpha}{R_B},\qquad
 m_\nu=-\pi R_B\cot(\pi\alpha)\,m_D^Tm_D.
\]

Thus

\[
 M_{\rm eff}=[\pi R_B\cot(\pi\alpha)]^{-1}.
\]

The choice \(\alpha=0\) leaves a zero mode, \(\alpha=1/2\) gives an exact
tower cancellation, and an independently derived order-three twist
\(\alpha=1/3\) would give

\[
 M_{\rm eff}=\frac{\sqrt3}{\pi R_B}=0.551\,R_B^{-1}.
\]

Higher-dimensional seesaw sums are developed in
[Dienes--Dudas--Gherghetta](https://arxiv.org/abs/hep-ph/9811428), and
charge-conjugating boundary conditions in
[Grzadkowski--Wudka](https://arxiv.org/abs/hep-ph/0501238).  The distinct
behaviour of the Majorana zero mode and the nonzero charge-conjugate tower is
also emphasized by
[Abe--Adachi--Fujimoto](https://arxiv.org/abs/2607.11150).

The bosonic two-edge theory derives none of \(\alpha\), \(R_B=\ell_w\), the
needed fermion doubling, or the family Yukawa tensor.  These formulae are
therefore candidate tests, not fitted predictions.  Until one such domain is
derived, the strict minimal fermion branch remains Dirac.

Localized anomalies can survive even when the integrated four-dimensional
spectrum is anomaly-free.  The new projector and \(g_B\) action change the
endpoint problem, so Gate 751's anomaly cancellation cannot be inherited.
The exact chiral boundary spectrum, regulator mass signs, five-dimensional
Chern--Simons levels and equivariant eta phase must be recomputed.  The
relevant localization and inflow mechanisms are analysed in
[hep-th/0110073](https://arxiv.org/abs/hep-th/0110073) and
[hep-th/0305024](https://arxiv.org/abs/hep-th/0305024).

## 7. Low length or compositeness scale

### 7.1 What does not select \(L\)

A massless one-loop Casimir potential has

\[
 V_1(L)=\frac{C_1}{L^4},\qquad
 \frac{dV_1}{dL}=-\frac{4C_1}{L^5}.
\]

It has no finite stationary point unless \(C_1=0\), in which case \(L\) is
flat rather than selected.

Adding a field of mass \(m\) gives

\[
 V(L)=L^{-4}F(mL).
\]

An isolated extremum fixes \(mL=x_*\).  If \(m=w\), the alleged low scale
tracks the high scale.  If \(m\) is independent, the mechanism has merely
moved the unexplained dimensional input.

At two loops a five-dimensional gauge sector can produce schematically

\[
 V(L)=\frac{C_1}{L^4}+\frac{C_2g_5^2}{L^5},
\qquad
 L_*=-\frac{5C_2g_5^2}{4C_1},
\qquad
 g_4^2=-\frac{4C_1}{5C_2}.
\]

This can select a dimensionless coupling if the signs and spectrum work, but
the absolute length remains proportional to the independent dimensionful
\(g_5^2\).  The two-loop gauge mechanism is analysed by
[von Gersdorff--Hebecker](https://arxiv.org/abs/hep-th/0504002), with
one-loop higher-dimensional Casimir systematics in
[Ponton--Poppitz](https://arxiv.org/abs/hep-ph/0105021).

A Goldberger--Wise scalar can stabilize a radion, but adds a bulk mass,
boundary potentials and gravitational matching data.  It is an existence
construction, not a no-fit consequence of this architecture.  Nor does the
v94 Morse/fibre length become a physical interval length merely by
relabeling it.

### 7.2 The only credible no-new-dimensional-input route

Dimensional transmutation could generate

\[
 \Lambda_X=w\exp\!\left[-\frac{8\pi^2}
 {b_0g_X^2(w)}\right].
\]

This is structurally attractive because the hierarchy is produced by RG
evolution from dimensionless ultraviolet data.  But a no-fit derivation
requires all of the following:

1. the frozen geometry forces the transmuting gauge group and its matter;
2. its ultraviolet coupling is inherited rather than chosen to hit a target;
3. thresholds fix the beta-function coefficient \(b_0\);
4. the strong vacuum has the required
   \(\operatorname{Spin}(5)/\operatorname{Spin}(4)\) order parameter; and
5. the theory derives \(L^{-1}=c_L\Lambda_X\), including \(c_L\).

None is presently proved.  A composite/pNGB interpretation of the same
\(SO(5)/SO(4)\) Higgs may make transmutation more natural than a literal long
interval, but it replaces the length problem by the need to derive the
strong group, matter content and vacuum alignment.  Adding a hidden group
because its running happens to produce a desired scale is prohibited by the
no-fit rule.

Accordingly,

\[
\boxed{\text{independent low }L^{-1}\text{ or compositeness scale:
 not derived}.}
\]

## 8. Independent coefficients and RG evolution

The finite minimal ledger, before higher-dimensional EFT operators are
included, is:

| class | independent data | RG status |
|---|---|---|
| bulk gauge kinetics | six coefficients \((g_{w5,4},g_{w5,L},g_{w5,R};g_{H5,3},g_{H5,5},g_{H5,X})\), one per simple/abelian factor | allowed; no cross-edge or cross-factor equality is protected |
| geometry | \(\ell_w,L\), or their radion fields in gravity | independent; \(w=\pi/(2\ell_w)\), while \(L\) is not selected |
| junction gauge kinetics | \(z_3,z_2,z_1\), plus any permitted abelian mixing | additively generated and independently running |
| Higgs kinetic operators | bulk normalization and endpoint \(F_{\mu5}^2\), higher derivatives and allowed Schur-complement mixings | allowed and running; must remain positive and nonsingular |
| bulk fermions | representation multiplicities, parity projectors, Hermitian family bulk-mass matrices and kinetic normalizations | unspecified; determine localization, anomalies and the Wilson potential |
| junction fermions | Hermitian kinetic matrices and all gauge-invariant left/right mixing or Yukawa matrices | allowed; no flavour relation follows without a family symmetry |
| Majorana sector | complex symmetric \({\cal M}_N\), or twist \(\alpha\) and its domain | allowed by compensated \(g_B\); magnitude/texture not derived |
| Wilson functional | Fourier coefficients of \(F(\theta)\) after the complete spectrum is fixed | finite nonlocal outputs, not local counterterms; currently uncomputed |
| topological terms | quantized five-dimensional Chern--Simons levels and discrete eta counterterms | no continuous beta between thresholds; jump at mass-sign crossings |
| gravity/stabilization | bulk Planck coefficients, cosmological terms, junction tensions, radion kinetic/potential data | independent and presently absent |

In the full five-dimensional EFT this ledger is infinite: every
symmetry-allowed higher-derivative local operator appears with an independent
coefficient unless a UV spectral action supplies matching relations.

There are only two relevant exact RG ideals:

\[
 c_{\rm local\ }A_5\text{\rm\ potential}=0
 \quad\Longrightarrow\quad
 \beta_c=0
\]

under the local five-dimensional Ward identity, and

\[
 C_{\Delta B=1,2}=0
 \quad\Longrightarrow\quad
 \beta_C=0
\]

under an exact anomaly-free compensated \(g_B\).  Local divergences cannot
generate a primitive bilocal Wilson operator in the microscopic local
category, although finite propagation generates the Hosotani functional.

Every neutral allowed coefficient runs independently.  In particular:

\[
 \mu\frac{d}{d\mu}\frac1{g_a^2}
 =\beta_a^{\rm bulk}L+\beta_a^{J}+\cdots ,
\]

and a boundary Majorana matrix obeys schematically

\[
 \mu\frac{d{\cal M}_N}{d\mu}
 =\gamma_N^T{\cal M}_N+{\cal M}_N\gamma_N+S_{\not L}.
\]

The source \(S_{\not L}\) vanishes only if the rest of the declared domain has
an exact lepton number; an allowed coefficient is not thereby forced
nonzero.  Likewise, equal bulk couplings, vanishing boundary kinetic terms
and special family textures are not RG-invariant claims without a symmetry
of the complete two-edge action.

No complete numerical beta system exists until the fermion representations,
projectors, mediator content, power-counting order and regulator are fixed.
This is an honest coefficient ledger, not a claim that the remaining
numbers have been predicted.

## 9. Fermion bridge and electroweak incompleteness

The bosonic construction does not yet show how one chiral Standard-Model
family is assembled across the two domains.  A realistic completion must
choose among junction-localized fermions, separate edge multiplets joined by
local boundary mixing, or a new field with broader support.  The last choice
would violate the frozen support category and reopen the Higgs leakage
theorem.

The completion must simultaneously derive:

- three chiral families with no exotic zero modes;
- gauge-Higgs Yukawa couplings and their family hierarchy;
- a compensated-\(g_B\) Majorana or a genuinely Dirac neutrino domain;
- cancellation of continuous and finite localized anomalies at each
  endpoint; and
- a positive BRST/BV domain for the full gauge--fermion--ghost Hessian.

Until these data are fixed, the sign and minimum of \(F(\theta)\), the
electroweak-breaking angle, the Higgs quartic and the Higgs mass are not
predictions.  Gauge-Higgs unification explains why the scalar is protected;
it does not automatically make the Wilson potential realistic.

## 10. Decision and next decisive gate

The architecture passes the exact bosonic spectrum test.  It also proves the
absence of every positive-power-\(w\) Wilson-Higgs mass **conditional on** the
eight fixed-background premises in Section 4.  The still-unfrozen fermion,
anomaly and kinetic domains mean that the complete model has not yet
discharged all eight premises.  Boundary-condition Pati--Salam breaking is
therefore the preferable next test before reintroducing a dynamical \(\Delta\).

It does not reach a derived working dynamics:

- the Pati--Salam-to-SM projector is a consistent but external
  rank-reducing boundary datum;
- the low length or compositeness scale is not selected;
- the fermion bridge, Yukawas and Wilson potential are not computed;
- the compensated Majorana opening has no derived boundary spectrum or
  family tensor;
- the localized anomaly, Chern--Simons and eta obligations remain open; and
- radion/gravitational backreaction can still transmit \(w\) through
  \(L(w)\).

No measured Higgs, weak, neutrino or proton datum was used to choose a
length, coupling, twist, projector, beta coefficient or boundary mass.  No
coefficient was fitted and no new hidden sector was introduced.

The next decisive target is a finite **projector--fermion--anomaly gate**:
freeze the exact chiral representations and boundary projectors, test the
compensated \(g_B\) eta/inflow character, and determine whether an
order-three charge-conjugating twist is forced.  Only after that passes is it
worth performing a frozen census of already-present transmuting sectors and
testing whether any derives the low scale.

## Machine-readable payload

~~~json
{"anomaly":{"compensated_boundary_triality_algebraic":true,"full_localized_gauge_anomaly_cancelled":false,"full_compensated_triality_eta_derived":false,"old_gate751_inflow_inherited":false},"architecture":{"delta_present":false,"high_A5_zero_modes":0,"high_broken_generators":9,"high_broken_first_mass":"pi/(2 ell_w)","high_group_dimension":21,"junction_group_dimension":12,"low_A5_Higgs_zero_modes":4,"low_group_dimension":19,"low_mixed_generators":3,"low_SM_vector_zero_modes":12,"physical_intervals_derived_by_metric_bundle":false,"primitive_bilocal_present":false,"shared_bulk_fields":false,"SM_boundary_is_involution_fixed_group":false,"SM_subgroup_boundary_classically_self_adjoint":true},"coefficients":{"boundary_gauge_kinetics_independent":["z3","z2","z1"],"bulk_couplings_frozen_minimum":6,"bulk_factor_couplings_generically_independent":true,"complete_finite_beta_system_derived":false,"fermion_bulk_masses_and_mixings_independent":true,"gravity_coefficients_supplied":false,"higher_dimensional_local_tower_infinite":true,"majorana_family_tensor_independent":true,"protected_zero_ideals":["local undifferentiated A5 potential","DeltaB=1,2 operators conditional on anomaly-free compensated gB"],"wilson_Fourier_data_computable_only_after_spectrum":true},"decision":{"exit":"R","failure_mode":"758-TWO-DOMAIN-NOSCALE","next":"freeze the projector/fermion domain, compute localized gauge and compensated-triality anomaly/inflow, then audit only already-forced transmuting sectors","status":"coherent technically natural two-domain EFT with exact bosonic spectrum and conditional fixed-background Higgs firewall; low scale and quantum fermion completion not derived"},"firewall":{"absolute_all_channel_theorem":false,"canonical_kinetic_Schur_uniformity_derived":false,"fixed_background_no_unsuppressed_positive_power_w":true,"gravity_radion_closed":false,"high_w_boundary_response":"Neumann-stub decoupling or Dirichlet saturation","local_w_power_A5_zero":true,"positive_DtN_contractive":true,"primitive_bilocal_absent_by_microscopic_locality":true,"shared_D5Delta_absent":true,"target_asymptotic":"mH_can^2=L^-2[c0+c_log log(wL)+sum_q>0 c_q/(wL)^q+O(exp(-c wL))]"},"majorana":{"alpha_1_2_tower_mass":0,"alpha_1_3_Meff_over_RB_inverse":"sqrt(3)/pi","alpha_1_3_numeric":0.5513288954,"alpha_1_3_twist_derived":false,"bare_PA_fixed_majorana_invariant":false,"compensated_gB_Nc_neutral":true,"family_yukawa_derived":false,"hB_cube":"diag(omega,omega,omega,1)","hB_determinant_one":true,"local_boundary_majorana_generated":false},"scale":{"dimensional_transmutation_only_no_new_dimensionful_candidate":true,"forced_transmuting_sector":false,"Goldberger_Wise_no_fit":false,"low_scale_derived":false,"map_L_inverse_equals_cLambda_derived":false,"massless_one_loop_Casimir_minimum":false,"two_loop_absolute_L_derived":false},"scope":{"coefficient_fit_performed":false,"higgs_mass_predicted":false,"low_length_fit_performed":false,"majorana_scale_predicted":false,"neutrino_mass_used":false,"proton_lifetime_computed":false}}
~~~

**VERDICT: EXIT R / 758-TWO-DOMAIN-NOSCALE.**
