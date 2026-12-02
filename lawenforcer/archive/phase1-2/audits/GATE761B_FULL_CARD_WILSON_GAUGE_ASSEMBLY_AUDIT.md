# Gate 761B full-Card Wilson-rotated gauge assembly audit

Date: 2026-09-01  
Status: **noncanonical successor-coordinate transverse pass; full BFV open**  
Canonical/frozen files changed: none  
Decision code:
`761B-ROUTEH-TRANSVERSE-TEMPLATE-CONDITIONAL-PASS__STRICT-CARD-NOT-EVALUABLE`

## 1. Hard verdict

There is a representation-complete, chart-free **Route-H transverse
template** with the dimensions and block pattern of the two-domain Card-A
gauge ledger.  It uses the abstract common generator

\[
Y=T_R^3+X
\]

and never inserts a free hypercharge angle.  At nonzero Wilson angle the weak,
neutral, charged and Higgs-coset entries must be lifted into one real
electroweak space and rotated together.  Treating them as independent
determinants after the rotation is incorrect.

Independent review initially found two missing maps, not one:

1. the generator Gram/charge-to-orthonormal coordinate and charged
   realification package; and
2. the conversion from the Card's boundary `F_(mu5) Z_perp F^(mu5)`
   **action form** to Route H's outward-conormal shear `Q=q+ZE`.

The second item was closed algebraically by
GATE761B_ACTION_FORM_TO_CONORMAL_SHEAR_AUDIT.md:

\[
 Z_{\rm shear}=O B^{-1}N_\perp B^{-1}O.                       \tag{0}
\]

The first item is now closed for a successor fixture by
`GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json`, whose invariant forms,
coordinate maps, charged realification and Wilson-angle conversion are
checked by `GATE761B_NOFIT_GENERATOR_COORDINATE_CERTIFICATE.py`.  The
certificate applies (0) in that declared fixture.  The frozen graph fixes the
native junction orientation as `O_J=diag(+short,-long)`.

No observed datum or coefficient fit selected this package.  It declares the
standard representation trace on each factor; the relative overall scale
between different simple factors is a natural structural convention, not
something forced by representation theory or the parent metric geometry.
The strict frozen Card remains non-evaluable because its own serialized value
is only the opaque word `synthetic`; the sidecar defines a strict successor
fixture and does not rewrite history.

The exact structural result is:

| target | verdict |
|---|---|
| abstract common hypercharge direction | **PASS**, fixed by `Y=T_R3+X` |
| numerical common embedding column | **PASS for the successor sidecar** |
| chart-free electroweak matching template | **PASS for the successor sidecar**, `47 x 47` |
| octet matching template | **PASS**, `5 x 5` per identical real component |
| leptoquark matching template | **PASS**, `2 x 2` per identical real component |
| Card action-form to Route-H shear | **ALGEBRAIC PASS** in the graph-fixed orientation and successor coordinates |
| junction block patterns included | **PASS for the successor sidecar** |
| Wilson rotation of a declared common plane and shear tensor | **PASS** |
| bare long-edge reflection determinant anchor | **PASS** |
| sampled evenness and adjoint-matrix `2 pi` periodicity | **PASS** at machine precision |
| faithful-quotient endpoint group and edge representation lift | **PASS in the later splitting audit**; full graph-domain `2 pi` closing automorphism remains open |
| numerical canonical hypercharge from the successor fixture | **PASS in Card units** |
| numerical canonical hypercharge from the present Card alone | **NOT EVALUABLE** |
| strict full-Card transverse determinant | **NOT EVALUABLE** |
| full BFV functional determinant | **NOT EVALUATED** |

The normalization obstruction is real.  The card contains

```text
generator_trace_convention = "synthetic"
```

as an opaque label.  It does not itself resolve the generator Gram matrices
needed to whiten `X_PS`, `T_R3` and `X`, nor name the charged complex-to-real
map.  The successor sidecar now supplies them.  The Card specification also
defines the normal entries as action coefficients, not as the shear used by
this template. Equation (0) fixes their relation in the sidecar coordinates;
copying the numerical action matrix directly into the shear is incorrect.

This was **not** repaired with another fitted coefficient.  Representation
traces give `nu_PS=2/3`, a uniform Spin(5) charge-frame rescaling, and the
charged realification.  Together with (0), those facts now certify the
successor transverse matrices below.  They do not construct the missing
longitudinal/ghost/BFV functional determinant.

## 2. Why a single electroweak block is required

At zero Wilson angle use the real junction trace spaces

\[
V_w^{\rm EW}
=\langle L_w^1,L_w^2,L_w^3,R_w^1,R_w^2,R_w^3,X_w\rangle,
\qquad \dim V_w^{\rm EW}=7,
\]

and

\[
V_H^{\rm EW}
=\langle L_H^1,L_H^2,L_H^3,R_H^1,R_H^2,R_H^3,
H^1,H^2,H^3,H^4,X_H\rangle,
\qquad \dim V_H^{\rm EW}=11.
\]

Here the four `H` directions are the long
`Spin(5)/Spin(4)` coset.  In the successor's unit-Gram native coordinates,
the common Standard-Model connection is embedded by

\[
j_J(0): (A_L^1,A_L^2,A_L^3,B_Y)
\longmapsto
\bigl(A_{L,w}^a=A_{L,H}^a=A_L^a;\;
R_w^3=X_w=R_H^3=X_H=B_Y\bigr).                 \tag{1}
\]

The displayed long `SO(5)` matrices are an auxiliary frame `E_A`, while the
dynamical coordinates in (1) multiply `e_A=E_A/sqrt(2)`.  The auxiliary
frame obeys

\[
 [R_1,R_2]=-\sqrt2\,R_3 .
\]

Thus the sidecar's unit-Gram `SU(2)` generators are `R_i/sqrt(2)`, and (1)
is literal in those native coordinates.  In the auxiliary displayed-`E`
frame the long entries of the weak and hypercharge columns are instead
`1/sqrt(2)`; all forms must transform with them.

Let

\[
R_\theta
=1_{V_w}\oplus\bigl({\rm Ad}_{e^{\theta_f M_{45}}}\oplus1_X\bigr)
\]

act only on the long junction trace.  After gauging the constant `A5`
background out of the bulk,

\[
 j_J(\theta)=R_\theta j_J(0),
\qquad
Z_J(\theta)=R_\theta Z_J(0)R_\theta^T.          \tag{2}
\]

Here `theta_f` is the frozen vector/`SO(5)` cocharacter angle.  If `theta_e`
denotes the coefficient of the unit-Gram Higgs generator
`e_H=M45/sqrt(2)`, then `theta_e=sqrt(2) theta_f`.  The adjoint matrix is
`2 pi` periodic in `theta_f`; the `Spin(5)` lift changes by its central minus
sign after that turn.  Local fermion projectors are already periodic because
that sign drops out of conjugation.  What remains open is topology-general
bundle/domain and Pfaffian transport on the faithful quotient.

Rotating the common plane but leaving the long-supported entries of `Z_J`
fixed would violate covariance.  Equation (2) is essential: the Card's
cross-edge weak, neutral and charged entries rotate with the fields on which
they act.

The Wilson adjoint rotation mixes the long `L`, `R` and coset generators.
Consequently the zero-angle Standard-Model representation blocks do not stay
separate.  They are only a convenient way to serialize the one `18 x 18`
real form `Z_J(0)`.

## 3. Conditional lift of the Card block patterns

After fixing a generator-coordinate completion, the certificate lifts the
junction action forms into one real electroweak space and converts them with
(0).  The frozen Card itself lists action forms, not pre-existing Route-H
shears.

| Card block | lift into `V_w^EW + V_H^EW` |
|---|---|
| `weak_triplet_1_3_0` | the same real `2 x 2` multiplicity matrix on each of `L^1,L^2,L^3` |
| `neutral_singlet_1_1_0` | the serialized real `4 x 4` matrix in `(X_w,R_w^3,R_H^3,X_H)` order |
| `charged_singlet_1_1_1` | realification of its Hermitian `2 x 2` matrix on `(R_w^1,R_H^1,R_w^2,R_H^2)` |
| `higgs_doublet_1_2_1over2` | its real scalar times the identity on the four long coset directions |

The charged lift declared for the executable successor completion is

\[
H=A+iB
\quad\longmapsto\quad
H_{\mathbb R}=\begin{pmatrix}A&-B\\B&A\end{pmatrix}.          \tag{3}
\]

Equation (3) is the standard realification for the sidecar's declared
negative-root representative `z=x+i y`.  The no-fit sidecar now names this
map and the associated generator normalization, so it is strict for the
successor fixture.  The frozen Card itself still lacks that metadata and is
not retroactively relabelled.

The separate colour and leptoquark blocks account for the rest of the gauge
algebra.  Thus the construction covers

\[
21=8_{\rm colour}+7_{\rm EW}+6_{\rm leptoquark}
\]

short real generators and

\[
19=8_{\rm colour}+11_{\rm EW}
\]

long real generators.  No Card representation is silently discarded.

## 4. Chart-free transfer and vertex equations

Orient each edge coordinate from the junction toward its far endpoint.  Let
`G_e` be its positive bulk kinetic-density matrix and let `E` include that
weight and the outward-normal sign.  For Euclidean momentum `p`, the exact
Cauchy transfer is

\[
\begin{split}
q_f&=\cosh(p\ell_e)q_J
-{\sinh(p\ell_e)\over p}G_e^{-1}E_J,\\
E_f&=p\sinh(p\ell_e)G_eq_J-\cosh(p\ell_e)E_J .                \tag{4}
\end{split}
\]

At any vertex define the Route-H shifted trace

\[
Q=q+ZE.
\]

If `j:U -> V` is the raw embedding of the allowed connection and `K` is the
tangential kinetic form on its coefficient vector, introduce the constrained
boundary-state coordinate `eta` and impose

\[
Q-j\eta=0,
\qquad
j^TE+p^2K\eta=0.                                               \tag{5}
\]

`eta` is the shifted trace of the same bulk connection.  It is not a new
boundary particle and carries no new coefficient.  Equation (5) remains
regular when `K` is singular and contains no Dirichlet-to-Neumann inverse.

For the electroweak block the unknown vector is

\[
(q_w,E_w,q_H,E_H,\eta_J,\eta_{H,f}),
\]

of dimension

\[
7+7+11+11+4+7=47.                                             \tag{6}
\]

The constraints have the matching count

\[
7\quad\hbox{(short far)}
+(11+7)\quad\hbox{(long far)}
+ (18+4)\quad\hbox{(junction)}
=47.                                                           \tag{7}
\]

Equations (2), (4) and (5) therefore give one square global characteristic
matrix through every local DtN chart pole.  The unbroken octet gives the same
construction with two edge Cauchy pairs and one common junction state, hence
`5 x 5`.  A short leptoquark has a shifted-Dirichlet junction and an unbroken
far cap, hence `2 x 2`.

The frozen Card does in fact define its normal matrix as the coefficient
`N_perp` of the boundary action
`F_(mu5)^T N_perp F^(mu5)/2`.  It does **not** identify it with the
conormal shear `Z` in (5).  The action audit now derives the exact conversion

\[
 Z=O B^{-1}N_\perp B^{-1}O,                                  \tag{7a}
\]

with `E=-O B F_(mu5)`.  The frozen coordinates
`I_w=[-ell_w,0]`, `I_H=[0,L]` give
`O_J=diag(+short,-long)`, so every short--long off-diagonal action entry
changes sign in the shear.  This removes the orientation ambiguity without
adding a coefficient.

Basis covariance also has to be applied to every object at once.  If
`q=S q'` and the common coordinate obeys `eta=T eta'`, Green-pairing
covariance gives

\[
 G'=S^TGS,\qquad
 j'=S^{-1}jT,\qquad
 K'=T^TKT,\qquad
 Z'=S^{-1}ZS^{-T},\qquad
 R'=S^{-1}RS.                                                \tag{7b}
\]

An action form instead transforms as `N_perp'=S^T N_perp S`.  The
certificate's two `nu_PS` runs change only selected weights; they are
therefore two distinct template completions of an opaque serialization, not
a basis-covariance test of one physical Card.

## 5. Successor hypercharge readout

Let `b` denote the already integrated bulk coefficient `ell/g5^2`, let `k`
denote a tangential endpoint coefficient, and let

\[
\nu_{PS}=\|X_{PS}\|^2/\|T_{15}\|^2 .
\]

For a constant common hypercharge connection the normal field strengths
vanish, so `Z` does not enter its two-derivative normalization.  In
general, if `y_e` and `y_b` are the coordinate columns of the
abstract generator on each bulk edge and tangential boundary fiber, then

\[
 \kappa_Y=\sum_e y_e^T B_e y_e+\sum_b y_b^T K_b y_b.          \tag{8}
\]

In the successor native coordinates used by the certificate, (8) becomes

\[
\begin{split}
\kappa_Y={}&b_{w,R}+\nu_{PS}b_{w,4}
 +b_{H,5}+b_{H,X}\\
&+k_{w,f,R}+\nu_{PS}k_{w,f,4}
 +k_{H,f,R}+k_{H,f,X}+k_{J,Y}.                                \tag{8a}
\end{split}
\]

In those same native coordinates,

\[
B_Y^{\rm can}=\sqrt{\kappa_Y}\,B_Y,
\qquad
g_Y={1\over\sqrt{\kappa_Y}},
\qquad
 j_Y^{\rm raw,norm}={1\over\sqrt{\kappa_Y}}(1,1,1,1)         \tag{9}
\]

in the neutral order `(X_w,R_w^3,R_H^3,X_H)`.  This is a normalized raw
zero-mode column, not a separately chosen hypercharge angle.

With conventional fundamental normalization

\[
T_{15}={\operatorname{diag}(1,1,1,-3)\over2\sqrt6},
\qquad
X_{PS}={B-L\over2}=\sqrt{2\over3}T_{15},
\]

so

\[
\nu_{PS}={2\over3}.                                           \tag{10}
\]

For the numerical coefficient arrays inherited by the successor fixture, all
four bulk factor coefficients are one and all tangential coefficients are
zero.  The sidecar's native-coordinate embedding therefore gives

\[
\kappa_Y={11\over3},
\qquad
g_Y=\sqrt{3\over11}=0.522232967867\ldots,
\qquad
 j_Y^{\rm raw,norm}=\sqrt{3\over11}(1,1,1,1).                  \tag{11}
\]

These are certified algebraic readouts of the successor fixture in its Card
units, not predictions of the observed low-energy coupling and not a strict
readout of the opaque original Card.  The long-only subspace has equal
`Spin(5)` and `X` weights,
hence `beta_Y=pi/4`; the finite-momentum template does not insert that
angle.

For comparison only, if the opaque original string `synthetic` were instead
completed by unit norm for every named generator, the same coefficient JSON
would give

\[
\nu_{PS}=1,
\qquad \kappa_Y=4,
\qquad g_Y={1\over2}.                                         \tag{12}
\]

The nonzero difference between (11) and (12) remains the explicit witness
that the frozen serialization alone was underdetermined.  The no-fit
successor selects (11) by the declared standard representation-trace
convention, not by proximity to an observed coupling.  The two runs are
distinct completions, not passive basis changes of one theory.

## 6. Reproducible certificate

`GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY.py` reads the frozen synthetic Card
and changes no coefficient.  Under each of the two explicitly labelled
template completions it checks:

- orthonormality of an explicit `so(5)` `(L,R,H)` basis;
- the exact non-charge-normalized relation
  `[R1,R2]=-sqrt(2)R3` in that basis;
- orthogonality and `2 pi` periodicity of `Ad exp(theta T45)`;
- rank four of the common `(SU2_L,Y)` embedding for every tested angle;
- isospectrality of `Z_J(theta)` and `Z_J(0)`;
- exact recovery of the weak, neutral and charged numerical block patterns at
  `theta=0` after the shear/realification interpretation is imposed;
- the `47 x 47`, `5 x 5` and `2 x 2` chart-free matrix dimensions;
- a positive singular value on the declared finite open grid;
- sampled evenness and adjoint-matrix periodicity of the electroweak
  log-absolute determinant ratio; and
- equality to the independent bare long-edge reflection determinant.

The strongest numerical residuals are

```text
bare reflection-anchor maximum error        8.88e-15
2 pi periodicity maximum error               5.33e-15
evenness maximum error                       0
rotated-Z spectrum maximum error             3.89e-16
theta=0 weak/neutral/charged lift errors      0 / 0 / 0
```

For the conventional completion, the smallest sampled singular values are

```text
full electroweak 47 x 47 block               6.12e-06
octet 5 x 5 block                            5.92e-04
leptoquark 2 x 2 block                       2.09e-02
```

These are finite-grid health checks, not uniform gap proofs.  The smallest
electroweak value occurs at the largest sampled momentum after fixed row
scalings and must not be interpreted as a physical near-zero pole.

At `p=10`, `theta=1.1`, the conventional-template electroweak
log-determinant ratio is `1.41e-8`.  This is suggestive finite-grid
decay, not a common-regulator ultraviolet theorem.

Script SHA-256:
`A5F1605FC970076C83BBC457E1ACD2798CD2FD75D62AD516C37C1D9CE59C9DD2`.

## 7. Exact stopping line

This target materially narrows the gauge problem:

\[
\boxed{\text{successor-coordinate Route-H transverse template: constructed}}
\]

but

\[
\boxed{\text{full BFV determinant: not yet constructed}.}
\]

The coordinate and orientation actions formerly numbered 1--2 are now done.
The q=0 rank ledger is also supplied by
`GATE761B_ROUTEH_Q0_RESIDUAL_AND_STABILIZER_AUDIT.md`: it finds
`(h0,h1)=(9,1)` generically and `(12,4)` on the enhancement strata, with
constant index eight.  The next minimal actions are therefore:

1. construct the longitudinal, Goldstone, ghost and retained-`B` operators
   with the same Wilson-rotated domain as the transverse block;
2. perform the stratified residual BV/collective-coordinate pushforward
   across the three-by-three stabilizer/Higgs jump;
3. extend the finite action-derived cap theorem to the completed continuum
   mixed-order regulator;
4. establish the non-Abelian background Ward identity and sectorial bounds;
   and
5. only then insert the resulting complete gauge response into the
   preregistered Wilson-potential integral.

No observed coupling, Higgs mass or electroweak scale was used.  No new
continuous parameter and no second scalar were introduced.  The Higgs remains
the Wilson-line/metric-section `A5` mode.
