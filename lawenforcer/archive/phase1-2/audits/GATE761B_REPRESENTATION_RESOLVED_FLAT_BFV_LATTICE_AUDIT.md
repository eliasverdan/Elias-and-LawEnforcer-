# Gate 761B representation-resolved flat BFV lattice audit

Date: 2026-09-01  
Status: **noncanonical finite-regulator pass; continuum and non-Abelian promotion open**  
Canonical/frozen files changed: none  
Decision code: `761B-FLAT-FREE-REPRESENTATION-RESOLVED-COMMON-LATTICE-PASS__CONTINUUM-WARD-RESIDUAL-OPEN`

## 1. Hard verdict

The existing Gate 761B successor artifacts are sufficient to assemble one
representation-resolved **free, flat-background, finite-dimensional**
Wentzell--BFV gauge regulator.  No Card coefficient is changed and no
observed datum is used.

The construction uses one linear finite-element mesh and one proper-time
variable for all of

```text
three transverse A_mu components
+ the longitudinal/A5 Hodge pair
+ ghost and antighost
+ retained Nakanishi--Lautrup B
+ the algebraic K=0 Wentzell boundary states.
```

It includes all gauge representations at once: eight colour generators, the
single Wilson-rotated electroweak block, and six real short-edge leptoquark
generators.  The finite BRST/Hodge cancellation and geometric `2 pi`
periodicity pass on every tested refinement and Wilson stratum.

This closes the earlier **finite common-regulator assembly** gap.  It does
not prove a continuum mixed-order heat theorem, a non-Abelian background Ward
identity, or the scalar residual-BV pushforward through the enhancement
strata.  Gate 761 remains closed and the Wilson potential is not yet licensed.

| target | verdict |
|---|---|
| successor generator frames in every free gauge/BFV field | **PASS** |
| all Card gauge representations in one graph complex | **PASS** |
| action-derived transverse physical-`Q` lattice operator | **PASS** |
| physical coexact `C=P_W ZP_W` factor retained | **PASS in the declared lowest-order lattice regulator** |
| exact/ghost positive-spectrum pairing at one cutoff | **PASS** |
| retained-`B` paired pushforward on the same positive spectrum | **PASS** |
| q=0 ranks | **PASS**, `(h0,h1)=(9,1)` generic and `(12,4)` enhanced |
| full regulated heat integrand under `theta -> theta+2 pi` | **PASS** on the finite meshes |
| continuum mesh limit and uniform momentum control | **NOT CLAIMED** |
| background-covariant non-Abelian Ward identity | **NOT CLAIMED** |
| scalar residual/Haar/collective-coordinate normalization | **NOT CLAIMED** |

## 2. Inputs and why no new physics is inserted

The assembly uses the following already fixed successor data.

1. `GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json` supplies the native
   representation trace frames, `nu_PS=2/3`, charged realification and the
   Wilson angle convention.
2. `GATE761B_ACTION_FORM_TO_CONORMAL_SHEAR_AUDIT.md` supplies

   \[
   Z=O B^{-1}N_\perp B^{-1}O,
   \qquad Q=q+ZE.                                             \tag{1}
   \]

3. `GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY_AUDIT.md` supplies the complete
   transverse representation lift and coherent adjoint Wilson rotation.
4. `GATE761B_FULL_WENTZELL_BFV_OPERATOR_AUDIT.md` supplies the pulled-back
   scalar plane, the exact/coexact split and the retained-`B` convention.
5. `GATE761B_ACTION_DERIVED_Q_CAP_GAUSSIAN_AUDIT.md` supplies the constrained
   Gaussian realization of the physical `Q` source.
6. `GATE761B_ROUTEH_Q0_RESIDUAL_AND_STABILIZER_AUDIT.md` supplies the graph
   cochain and the expected residual ranks.

The mesh size is a regulator refinement, not a matched coefficient.  The
choice of the lowest-order finite-element/de Rham realization is a declared
regularization scheme.  Its removal still requires a convergence and
scheme-independence theorem; this audit does not disguise that theorem as
already proved.

## 3. One representation-resolved trace space

In successor-native coordinates the bulk gauge fibers are

\[
 \dim\mathfrak g_w=21=8_c+7_{\rm EW}+6_{\rm LQ},
 \qquad
 \dim\mathfrak g_H=19=8_c+11_{\rm EW}.                       \tag{2}
\]

The junction trace space therefore has dimension forty.  Its common
connection space has dimension twelve,

\[
 U_J=8_c\oplus 3_L\oplus 1_Y.                                \tag{3}
\]

The short far endpoint retains all twenty-one directions.  The long far
endpoint retains fifteen: colour eight plus `Spin(4)+X` seven.  At the
junction,

\[
 j_J(\theta)=R_\theta j_J(0),
 \qquad
 Z_J(\theta)=R_\theta Z_J(0)R_\theta^T,                      \tag{4}
\]

where `R_theta` acts only on the long electroweak eleven-space.  The same
adjoint transport is used for `A_mu`, the longitudinal field `sigma`, `A5`,
`c`, `bar c` and `B`; conormals transform contragrediently and every `eta`
uses its declared allowed-subalgebra coordinates.  Thus no sector is left in
the old auxiliary `Spin(5)` frame while another is moved to the unit-Gram
frame.

The resulting junction shear has rank thirty.  On the regular strata its
compression to the relative/coexact plane has rank eighteen.  Both ranks are
derived from the existing Card forms after (1), not selected from a Wilson
minimum.

## 4. Action-derived transverse operator

Let `K_h` and `M_h` be the stiffness and mass matrices of the same linear
finite-element bulk action on both edges.  At a vertex decompose

\[
 Z=R_Z Z_+R_Z^T,
 \qquad Z_+>0.                                                \tag{5}
\]

The independent boundary coordinates are the allowed shifted trace `eta`
and the positive-range coordinate `s`, with

\[
 f_v=j_v\eta_v-R_Zs_v.                                       \tag{6}
\]

The finite quadratic form is

\[
 {1\over2}f^T K_hf+{1\over2}s^TZ_+^{-1}s,                    \tag{7}
\]

and its mass form is `f^T M_h f/2`.  Varying `s` and `eta` gives the
finite action version of `Q=j eta` and conserved allowed conormal.  Because
every tangential `K` entry in the present synthetic Card is zero, the `eta`
variables are algebraic rather than new Hilbert-space particles.  The
certificate removes precisely the zero-mass algebraic block by its Schur
complement before taking the finite spectrum.

This is the multi-representation implementation of the earlier
action-derived physical-`Q` theorem, not a determinant of the transverse
matching matrix pasted onto a separate ghost regulator.

## 5. One graph differential for longitudinal, A5 and ghosts

Let `E_0(theta)` embed the allowed junction and far zero-cochain coordinates
into all bulk nodes, let `delta_h` be the incidence derivative on that same
mesh, and let `M_0,M_1` be the action-derived zero- and one-form metrics.  The
whitened graph differential is

\[
 d_h(\theta)=M_1^{1/2}\,\delta_hE_0(\theta)M_0^{-1/2}.        \tag{8}
\]

The ghost and bare one-form operators are therefore

\[
 P_0=d_h^Td_h,
 \qquad P_1=d_hd_h^T.                                       \tag{9}
\]

Their positive eigenvalues are the squares of the same singular values at
every finite cutoff.  This is an exact Ward/Hodge statement, not an
asymptotic cancellation.

The physical coexact factor must not be cancelled.  In the declared
lowest-order one-form regulator, let `T_partial` take the first-link trace at
the junction and put

\[
 C_\theta=P_WZ_J(\theta)P_W,
 \qquad
 M_{1,C}=M_1+T_\partial^TC_\theta T_\partial.                 \tag{10}
\]

The coexact Wentzell spectrum is the finite generalized spectrum of

\[
 K_1=M_1\delta_hE_0M_0^{-1}E_0^T\delta_h^TM_1
 \quad\hbox{against}\quad M_{1,C}.                            \tag{11}
\]

At `C=0`, (11) reduces exactly to the positive spectrum in (9).  At the
actual nonzero `C`, it remains as the physical scalar response.  Equation
(10) is the explicit regulator realization whose continuum convergence is
the next analytic obligation; the present audit claims only the finite
operator.

## 6. Finite Ward and retained-B checks

For every zero-cochain `chi`, the exact scalar pair is

\[
 \sigma=q\chi,
 \qquad a_5=d_h\chi.                                        \tag{12}
\]

The finite gauge-invariant and gauge-fixing combinations obey

\[
 h=d_h\sigma-q a_5=0,
 \qquad
 g=q\sigma+d_h^Ta_5=(q^2+P_0)\chi.                           \tag{13}
\]

Thus the boundary normal action is identically blind to every exact mode,
as required by the canonical shear.  Ghost, antighost, longitudinal and
retained `B` are cut off on the same positive spectrum.  For each positive
`P_0` eigenvalue `lambda`, the frozen Gate-695 contour and measure give

\[
 \mu_B(\mu_B^2\lambda)^{-1/2}\lambda=\sqrt\lambda,           \tag{14}
\]

before any proper-time continuation.  No isolated order-zero `B`
determinant is introduced.

At `C=0`, the pointwise common-cutoff heat identity is

\[
 \operatorname{Tr}_{+}e^{-tP_1}
 =\operatorname{Tr}_{+}e^{-tP_0}                             \tag{15}
\]

for every `t>0` at finite mesh.  The actual `C` deformation is deliberately
left in the gauge response rather than being deleted as “unphysical.”

## 7. Residual ranks and Wilson periodicity

Across twelve independent mesh/stratum cases the certificate obtains

\[
 (h^0,h^1)=
 \begin{cases}
 (9,1),&\sin\theta\ne0,\\
 (12,4),&\sin\theta=0,
 \end{cases}                                                 \tag{16}
\]

and the transverse zero-mode count equals `h0`, as required by the positive
action identity.  This reproduces the independent q=0 ledger inside the new
common regulator.

For positive four-momentum the finite gauge heat integrand is assembled as

\[
 {3\over2}\operatorname{Tr}e^{-t(P_T+q^2)}
 +{1\over2}\operatorname{Tr}e^{-t(P_C+q^2)}
 -{1\over2}\operatorname{Tr}e^{-t(P_0+q^2)}.                 \tag{17}
\]

All three terms use the same `t`, mesh and transported frames.  Equation
(4) makes every finite matrix and (17) `2 pi` periodic.  The certificate
tests the spectra as well as the summed heat integrand, rather than checking
only a transverse log-absolute determinant.

## 8. Certificate results

`GATE761B_REPRESENTATION_RESOLVED_FLAT_BFV_LATTICE_CERTIFICATE.py` checks
three refinements, two generic angles and two enhancement angles.  Its main
maximal residuals are

```text
positive Hodge spectral pairing              5.9117155615240335e-12
common proper-time Hodge pairing             1.0820233597996776e-12
finite BRST/Ward intertwining                 3.1033652076065580e-12
retained-B congruence and paired factor       4.5474735088646410e-13
2 pi full-spectrum periodicity                6.4801497501321140e-12
2 pi complete heat-integrand periodicity      4.2632564145606010e-13
field-frame transport                         4.4408920985006260e-16
Z conjugation                                 0
```

Certificate SHA-256:
`EAD5B09A745FDC747E034B90615E9E7A296AA3C98EC6416E2BEEA0A30DF0AB1D`.

## 9. Exact stopping line

The first missing map is no longer a representation or free finite-lattice
map.  It is the promotion

\[
 \boxed{\text{this common finite action regulator}
 \longrightarrow
 \text{one mesh-independent continuum relative heat determinant}.} \tag{18}
\]

That promotion must prove convergence of the physical-`Q` transverse
operator and the boundary one-form trace in (10), uniform control at small
and large four-momentum, and compatibility with the fixed-stratum
mixed-order retained-`B` continuation.  Separately, the programme still
needs:

1. the stratified residual BV/Haar/collective-coordinate scalar through the
   three-by-three rank jump;
2. the background-covariant non-Abelian extension and Ward identity; and
3. the topology-general graph/Pfaffian phase.

None of those follows from a flat finite-matrix test.  Accordingly the exact
result is

\[
 \boxed{\text{free flat common finite regulator: PASS;}
 \quad\text{continuum/non-Abelian engine: OPEN}.}             \tag{19}
\]
