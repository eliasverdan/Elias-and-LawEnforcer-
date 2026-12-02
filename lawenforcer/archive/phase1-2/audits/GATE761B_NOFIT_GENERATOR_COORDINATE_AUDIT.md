# Gate 761B no-fit generator-coordinate and charged-realification audit

Date: 2026-09-01  
Status: **noncanonical successor convention pass; frozen synthetic Card remains non-strict**  
Canonical/frozen files changed: none  
Decision code: `761B-REPRESENTATION-GRAM-SIDECAR-PASS__STRICT-SYNTHETIC-CARD-STILL-OPAQUE`

## 1. Result

The missing generator Gram and charged-realification layer can be closed for
a successor without fitting a coefficient or using an observed electroweak
datum.  The closure uses an explicit standard representation-trace
convention and the already frozen charge assignments.

This convention is natural but not uniquely forced: an invariant form on
each simple factor is unique only up to an overall scale, and representation
theory does not fix the relative overall scale between different factors.
The sidecar is therefore a new discrete structural convention.  It is not a
passive re-expression of an already fully defined physical Card.

It must be recorded as the explicit sidecar
`GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json`.  It cannot be read back
into the frozen Card's opaque string
`generator_trace_convention="synthetic"`.  Thus it defines a strict
**successor fixture**, not a retroactive strict evaluation of that Card.

| item | verdict |
|---|---|
| relative invariant-form scale on each simple factor | **DECLARED by standard representation traces; not parent-forced** |
| `X_PS=sqrt(2/3) T15` and `nu_PS=2/3` | **DERIVED within the declared `SU(4)` form** |
| unit-Gram-to-auxiliary `Spin(5)` coordinate map | **DERIVED after the trace convention** |
| common weak and hypercharge columns | **DERIVED in both declared coordinate systems** |
| charged complex-to-real lift and determinant multiplicity | **DERIVED after declaring the negative-root representative** |
| frozen vector angle versus unit-Gram component angle | **DERIVED** |
| coefficient or observed-data fit | **NONE** |
| strict frozen-Card normalization | **NOT EVALUABLE** |
| full BFV determinant | **STILL OPEN** |

## 2. Invariant forms

Use Hermitian `SU(2)` generators `t_i=sigma_i/2` with

\[
 \langle A,B\rangle_2=2\operatorname{tr}_{\bf2}(AB).
\]

Use the same fundamental convention on `SU(4)`.  Then

\[
 T_{15}={\operatorname{diag}(1,1,1,-3)\over2\sqrt6},
 \qquad
 X_{PS}={\operatorname{diag}(1,1,1,-3)\over6}
       =\sqrt{2\over3}\,T_{15},                             \tag{1}
\]

so `||T15||^2=1` and `||X_PS||^2=2/3`.  The factor `nu_PS=2/3`
is therefore a representation Gram factor, not a fitted hypercharge angle.

For the displayed real antisymmetric `Spin(5)` frame
`E_A=(L_i,R_i,H_a)`, the canonical form is

\[
 \langle A,B\rangle_5=-\operatorname{tr}_{\bf5}(AB)
 =-2\operatorname{tr}_{\bf4_{spin}}(\rho(A)\rho(B)).        \tag{2}
\]

The displayed matrices obey `Gram(E)=2 I`.  Hence the unit-Gram basis is

\[
 e_A={E_A\over\sqrt2},\qquad x_E={x_e\over\sqrt2}.         \tag{3}
\]

The `L` and `R` parts of this frame also have the conventional unit `SU(2)`
structure constants (up to the displayed harmless orientation automorphism).
The coset element `e_H`, however, is not a lattice/cocharacter generator.
The executable may still use the displayed matrices to calculate an adjoint
rotation because a uniform basis rescaling does not change the matrix of a
fixed adjoint map.  Its dynamical arrays are newly declared to use the `e`
coordinates.

## 3. Common connection columns

In the successor native coordinates the common weak column is `(1,1)` on
`(short SU2L,long Spin5-L)`.  In literal displayed-`E` coordinates it is
`(1,1/sqrt(2))`.

In Card neutral order

\[
 (X_{PS,w},T^3_{R,w},T^3_{R,H},X_H),
\]

the successor-native hypercharge column is `(1,1,1,1)`, while the literal
displayed-`E` column is `(1,1,1/sqrt(2),1)`.  If the first entry is instead
the orthonormal `T15`, its coefficient is `sqrt(2/3)`.

Every form, conormal and trace map must transform coherently.  Let
`q_E=S q_e`, let the paired conormal be
`Econ_E=S^(-T) Econ_e`, and allow boundary coordinates to transform as
`eta_E=T eta_e`.  Then

\[
 j_E=Sj_eT^{-1},\qquad B_E=S^{-T}B_eS^{-1},\qquad
 N_E=S^{-T}N_eS^{-1},                                      \tag{4}
\]

\[
 Z_E=SZ_eS^T,\qquad R_E=SR_eS^{-1},\qquad
 K_E=T^{-T}K_eT^{-1}.                                      \tag{4a}
\]

Transforming only the embedding column would change the theory.

The sidecar also names the native frame of every stored class: short
`SU(4)` uses its orthonormal fundamental-trace basis with `X_PS` embedded as
in (1); short `SU(2)` uses `sigma_i/2`; long `Spin(5)` uses `e_A`; Abelian
entries use the frozen fractional `X,Y` charges; normal and tangential
blocks use those named factor coordinates; and each `eta` space uses the
corresponding allowed-subalgebra coordinates.  This declaration is what
makes (4)--(4a) executable in the successor.

Hermitian short generators are bridged to the real anti-Hermitian gauge
algebra by multiplication by `i`.  For the long frame, `J_R^i=-i e_R^i`
obeys the standard Hermitian `SU(2)` commutator.  This removes a formerly
implicit sign convention without changing a spectrum.

## 4. Charged realification

The frozen Card does not name a root representative.  The sidecar declares
the stored complex representative of the `|Y|=1` pair to be
`zeta_-=F^1+iF^2`.  If `H=A+iB` is Hermitian, then in the real order
`(F_s^1,F_H^1,F_s^2,F_H^2)`,

\[
 \rho_-(H)=\begin{pmatrix}A&-B\\B&A\end{pmatrix},
 \qquad
 {1\over2}\zeta_-^\dagger H\zeta_-
 ={1\over2}r^T\rho_-(H)r.                                 \tag{5}
\]

Moreover,

\[
 \det_{\mathbb R}\rho_-(H)=|\det_{\mathbb C}H|^2,
 \qquad
 {1\over2}\log\det_{\mathbb R}\rho_-(H)
 =\log|\det_{\mathbb C}H|.                                \tag{6}
\]

Thus, after that declared root convention, the real lift adds no hidden
conjugate multiplicity.  A positive-root representative would reverse both
off-diagonal signs and must not be mixed with (5).

## 5. Wilson angle is not the component coordinate

The unit-Gram Higgs generator and the frozen vector/`SO(5)` cocharacter are
different:

\[
 e_H={M_{45}\over\sqrt2},\qquad
 U(\theta_f)=e^{\theta_fM_{45}}=e^{\theta_e e_H},\qquad
 \theta_e=\sqrt2\,\theta_f.                                \tag{7}
\]

The frozen vector/adjoint angle `theta_f` has period `2 pi`.  The corresponding
unit-Gram component interval is `2 pi sqrt(2)`.  In the spinor representation,

\[
 \rho(M_{45})={1\over2}\Gamma_4\Gamma_5,
\]

so the frozen spinor lift is reproduced exactly.  It equals `-I` after a
geometric `2 pi` turn and returns to `+I` after `4 pi`.  Thus `M45` is a
closed `SO(5)`/vector cocharacter but only a path to the central `-I` in
`Spin(5)`.  Local fermion projectors are already `2 pi` periodic because the
central sign drops out of conjugation, and the homogeneous liftable closing
map has passed earlier tests.  What remains open is topology-general
bundle/domain and Pfaffian transport on the faithful joint quotient.

## 6. Certificate and consequence

`GATE761B_NOFIT_GENERATOR_COORDINATE_CERTIFICATE.py` checks the invariant
Grams, Hermitian/anti-Hermitian bridge, all ten vector-versus-spinor trace
entries, commutators, equation (1), both common-column maps, the declared
negative-root charge, 48 charged realification trials, scaling covariance,
24 full coordinate-covariance trials, determinant multiplicity, the angle
conversion and the spinor `2 pi/4 pi` signs.

The rerun passes with maximum recorded residual
`5.684341886080802e-14`.  The exact artifact hashes are:

- package SHA-256:
  `453616DA00700DC44B10BE256D4A9E73B8CEFB906DC27D699E65B9449B6C6A85`;
- certificate SHA-256:
  `A6772EAEE6F9F0FBF4348B4D158301CFCF5D57DC549BA6165D56657C7ABFECB4`.

This closes one of the previously missing numerical maps in the Route-H
transverse successor.  It does not construct the longitudinal/ghost/BFV
quartet, the residual orbit measure or the faithful-quotient Pfaffian line.
