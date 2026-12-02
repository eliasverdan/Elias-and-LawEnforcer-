# Gate 761A full fermion Schur derivation

**Date:** 2026-09-01  
**Scope:** exact Euclidean Gaussian boundary response for the frozen Gate
758--761 two-edge fermion theory  
**Workplan:**
`workplans/GATE761A_MAXIMAL_GAUSSIAN_BOUNDARY_RESPONSE_WORKPLAN.md`, SHA-256
`fb17b8e1988c48a087bfad82ad04d4505d06926933e6762962a947e7d90b62f4`  
**Status:** **THE BASIS-COVARIANT FERMION FORMULA EXISTS, BUT ITS PHYSICAL
CARD IS NOT SELECTED BY GATES 758--761: THE THIN-BOUNDARY/REAL DOMAIN, ETA
BRANCH, MATCHED MATRICES AND UNIFORM STABILITY CONDITIONS REMAIN INPUTS**

## 1. Executive result

The complete quadratic fermion problem can be reduced exactly to finite
matrices at each Euclidean four-momentum.  The reduction does not require a
KK truncation and it remains valid for noncommuting boundary flavour
matrices.

For each edge, integrate the open interval with its far-end boundary
condition held fixed.  This gives a meromorphic junction Weyl response
`Omega_e(p)` and a fixed-source bulk determinant, called the **cap** below.
After adding the junction kinetic and bridge matrices, every non-Majorana
sector has the boundary kernel

\[
 \mathbb K_D(p,\theta)=
 \begin{pmatrix}
 K_h(p)&\Lambda_D(p)\\
 \Lambda_D^\dagger(-p)&K_l(p,\theta)
 \end{pmatrix}.
\]

Here `Lambda_D` contains the five independent Dirac bridges
`lambda_q,lambda_u,lambda_d,lambda_l,lambda_e`, inserted in their fixed
Standard-Model component spaces.  It does **not** contain an independently
declared sixth neutral Dirac bridge.  In the all-left neutral convention that
datum is the off-diagonal block of the required complex-symmetric form

\[
 \mathcal M_6=
 \begin{pmatrix}
 M_{hh}&\lambda_N^T\\
 \lambda_N&M_{ll}
 \end{pmatrix}=\mathcal M_6^T .
\]

The complete electrically neutral connected sector, including the neutral
component of the `lambda_l` bridge, must be Nambu doubled.  Its Grassmann
kernel is antisymmetric and its functional integral is a Pfaffian, not the
determinant obtained by inserting Majorana eigenvalues into the uncoupled
Dirac formula.

For an invertible high response the ordinary Schur complement is

\[
 \mathcal S_l(p,\theta)=K_l(p,\theta)
 -\Lambda_D^\dagger(-p)K_h^{-1}(p)\Lambda_D(p),
\]

and the Nambu Schur complement is

\[
 \mathcal A_{l|h}(p,\theta)=
 \mathcal A_l(p,\theta)
 +\mathcal B_{hl}^{T}(p)\mathcal A_h^{-1}(p)
  \mathcal B_{hl}(p).
\]

These expressions are exact for `p>0`; at a source zero or chart pole the
unreduced matching matrix is used and the result is obtained by continuity.
The determinant ratio also contains the fixed-source cap.  Dropping it is
legal only after proving that its `theta` ratio is one.  The chart-free
formula below makes this obligation explicit.

Thus there is no algebraic obstruction to writing the Gate-761A fermion
engine.  There is also no new derivation of dynamics.  Gates 758--761 do not
select any numerical bridge, kinetic or Majorana matrix, do not select the
Majorana Real/eta domain or the thin-brane prescription, and do not prove a
uniform gap.  Consequently this derivation supplies an implementation
specification, not an `ENGINE PASS` or an electroweak-breaking result.

## 2. Frozen spaces and coefficient blocks

Give both edges coordinates increasing away from the junction:

\[
 x_w=-y\in[0,\ell_w],\qquad x_H=y\in[0,L].
\]

The edge fields and family spaces remain exactly those of Gates 758 and 759:

\[
 \begin{array}{c|c|c}
 \text{edge}&\text{five-dimensional Dirac multiplets}&\text{family space}\\ \hline
 I_w&\Psi_L=(4,2,1),\ \Psi_R=(4,1,2)&\mathbb C^3\oplus\mathbb C^3\\
 I_H&Q=(3,4)_{1/6},\ L_m=(1,4)_{-1/2}&\mathbb C^3\oplus\mathbb C^3.
 \end{array}
\]

At `J`, the high source traces are the physical chiral values

\[
 h=(q_L,u_R,d_R,\ell_L,e_R,N_R),
\]

with right-handed values charge conjugated only when an all-left neutral
basis is invoked.  The long source traces are the Gate-759 allowed half

\[
 (2,1)_R+(1,2)_L
\]

of each Spin(5) spinor.  At `x_H=L` the opposite half is allowed.  The high
edge uses the same four-dimensional chirality at its two endpoints.

The four bulk kinetic matrices may first be whitened.  In any such common
bulk basis the remaining constant family masses obey

\[
 \mathsf M_{\Psi_L}=\mathsf M_{\Psi_L}^\dagger,
 \quad \mathsf M_{\Psi_R}=\mathsf M_{\Psi_R}^\dagger,
 \quad \mathsf M_Q=\mathsf M_Q^\dagger,
 \quad \mathsf M_L=\mathsf M_L^\dagger.
\]

The long masses are tensored with the identity on the Spin(5) spinor (and
colour for `Q`).  This commutation with the Wilson rotation is what makes the
matrix transfer formula in Section 3 exact for a general Hermitian family
mass.  Diagonalizing a bulk mass is a computational device only: every
boundary matrix must be rotated with it.

The boundary kinetic manifest used here is the full Gate-761 manifest:

| support | matrices before the neutral replacement | condition |
|---|---:|---|
| high far end `-ell_w` | 2 Hermitian `3 x 3` blocks for `Psi_L,Psi_R` | action-derived far-domain data |
| junction, high trace | 6 Hermitian `3 x 3` blocks for `q,u,d,l,e,N^c` | positive total kinetic form |
| junction, long trace | 6 Hermitian `3 x 3` blocks for `q,u,d,l,e,N` | positive total kinetic form |
| long far end `L` | 4 Hermitian `3 x 3` blocks for the two Spin(4) parts of `Q,L_m` | action-derived far-domain data |

At the neutral junction the separate high and long `3 x 3` kinetic blocks
are replaced by

\[
 \mathcal Z_N^J=
 \begin{pmatrix}Z_{hh}&Z_{hl}\\Z_{hl}^\dagger&Z_{ll}\end{pmatrix}
 =(\mathcal Z_N^J)^\dagger>0,
\]

a Hermitian `6 x 6` form.  The cross block cannot be erased while retaining
a claim to the maximal symmetry-allowed Gaussian card.  Thus the eighteen
species slots are serialized as sixteen Hermitian `3 x 3` matrices plus one
Hermitian `6 x 6` matrix: seventeen stored matrices and 180 raw real
coordinates, exactly as in the Gate-761 manifest.

## 3. Exact edge transfer and Weyl response

### 3.1 Constant-mass transfer matrix

Use Hermitian Euclidean gamma matrices and let `gamma_n,e` denote the gamma
matrix along the coordinate pointing away from the junction.  At fixed
Euclidean momentum the bulk equation is

\[
 \mathscr D_e(p)\Psi_e=
 \left[\gamma_{n,e}\partial_{x_e}+i\slashed p_E+
 \mathsf M_e\right]\Psi_e=0.
\]

Define

\[
 \mathcal A_e(p)=-\gamma_{n,e}(i\slashed p_E+\mathsf M_e),
 \qquad
 \kappa_e=(p_E^2+\mathsf M_e^2)^{1/2}.
\]

Because the family mass commutes with the spacetime gamma matrices,

\[
 \mathcal A_e^2=\kappa_e^2.
\]

Functional calculus therefore gives the exact, untruncated transfer matrix

\[
 \boxed{
 \mathcal T_e(d_e;p)=e^{d_e\mathcal A_e}
 =\cosh(d_e\kappa_e)
  +\mathcal A_e{\sinh(d_e\kappa_e)\over\kappa_e}.}
\]

This equation remains valid when `M_e` is not diagonal in the basis used by
the junction matrices.  A stable high-momentum representation is

\[
 e^{-d_e\kappa_e}\mathcal T_e
 ={1\over2}\left(1+\mathcal A_e\kappa_e^{-1}\right)
 +{e^{-2d_e\kappa_e}\over2}
  \left(1-\mathcal A_e\kappa_e^{-1}\right).
\]

The stripped exponential is local and holonomy independent and cancels in
the registered subtraction.

### 3.2 Boundary graph and the exact Möbius response

Choose a canonical Darboux polarization of the Dirac Green boundary form.
Write the junction and far traces as pairs `(x,y)` such that `x` is the
allowed/source half, `y` is its complementary canonical momentum, and the
boundary form is

\[
 \mathfrak b((x,y),(x',y'))=x^\dagger y'-y^\dagger x'.
\]

In these coordinates write

\[
 \binom{x_F}{y_F}=
 T_e(p,\theta)\binom{x_J}{y_J},\qquad
 T_e=\begin{pmatrix}T_{11}&T_{12}\\T_{21}&T_{22}\end{pmatrix}.
\]

`T_e` is the preceding spinor transfer conjugated by the fixed endpoint
polarization matrices.  Let the far boundary action and projector give the
maximal relation

\[
 A_F(p,\theta)x_F+B_F(p,\theta)y_F=0.
\]

Far-end kinetic terms are included in `A_F,B_F`; they are not appended after
the response is computed.  Define

\[
 N_e=A_FT_{11}+B_FT_{21},\qquad
 D_e=A_FT_{12}+B_FT_{22}.
\]

Where `D_e` is invertible, the exact junction Weyl response is

\[
 \boxed{y_J=\Omega_e x_J,\qquad
 \Omega_e(p,\theta)=-D_e^{-1}(p,\theta)N_e(p,\theta).}
\]

This is a matrix identity.  Boundary matrices need not commute with the bulk
mass, and none is diagonalized before the products are formed.  A zero of
`D_e` is a coordinate-chart pole, not automatically a physical pole.  At
such a point the unreduced equations `N_e x_J+D_e y_J=0` are retained or a
different Darboux chart is used.

The long Wilson background is gauged out of the open interval with the gauge
transformation chosen to be the identity at `J`.  The local junction
matrices are then independent of `theta`, while the complete far relation is
pulled back by

\[
 U_s(\theta)=\exp\!\left({\theta\over2}\Gamma_4\Gamma_5\right).
\]

For example, in one fixed convention
`(A_F,B_F)(theta)=(A_F,B_F)(0) U_s(theta)^{-1}` on the Spin(5) indices.
Rotating the junction projector instead, as in the Gate-761 continuum-core
audit, is unitarily equivalent.  Putting the Wilson rotation at the far end
makes locality of the ultraviolet limit manifest.

### 3.3 Fixed-source cap

Gaussian integration over an edge with `x_J` held fixed produces both the
on-shell response and a fixed-source bulk determinant.  In the displayed
chart the latter is represented, up to a common nonzero entire
normalization, by `det D_e`.  Hence the determinant of an assembled boundary
kernel alone need not be the complete spectral determinant.

Equivalently, if \(\mathscr D_{e,D}\) denotes the regulated bulk Dirac operator with
the source half fixed to zero at `J` and the declared physical relation at
the far end, define

\[
 c_D(p,\theta)=\prod_e
 \operatorname{Det}_{\rm reg}\mathscr D_{e,D}(p,\theta).
\]

The boundary reduction identity is

\[
 \operatorname{Det}_{\rm reg}\mathscr D_{\rm coupled}
 \doteq c_D\det\mathbb K_D.
\]

The `(N,D)` transfer representation is the finite-dimensional
Gelfand--Yaglom/Forman realization of this identity and fixes the cap's
normalization by the Gate-761 analytic anchor.  The cap is derived from the
edge transfer and far relation; it is mandatory determinant bookkeeping, not
an additional matched coefficient.

This point can be made chart free.  Suppose the junction action gives the
two equations

\[
 y_h+B_hx_h+\Lambda x_l=0,
 \qquad
 y_l+B_lx_l+\Lambda^\dagger x_h=0.
\]

Together with the far equations, all eigenvalue conditions are the zeros of

\[
 \boxed{
 \mathbb F_D=
 \begin{pmatrix}
 N_h&0&D_h&0\\
 0&N_l&0&D_l\\
 B_h&\Lambda&1&0\\
 \Lambda^\dagger&B_l&0&1
 \end{pmatrix}}
\]

acting on `(x_h,x_l,y_h,y_l)^T`.  Away from chart poles,

\[
 \det\mathbb F_D\doteq
 \det D_h\det D_l
 \det\begin{pmatrix}
 B_h+\Omega_h&\Lambda\\
 \Lambda^\dagger&B_l+\Omega_l
 \end{pmatrix},
\]

where `doteq` suppresses only a fixed ordering sign.  This identity both
proves the boundary Schur formula and restores any zeros hidden by poles of
`Omega`.  An implementation may omit a cap ratio only after verifying that
it is `theta` independent in its chosen polarization.

### 3.4 Analytic anchors

With all boundary kinetics and bridges set to zero, the transfer formula has
the required limits.

1. The scalar second-order reduction gives the Gate-758 responses
   `p tanh(p d)` and `p coth(p d)` for Neumann and Dirichlet far endpoints.
2. A massless same-projector high fermion has its chiral zero and nonzero
   towers `n pi/ell_w`.
3. One long Spin(5) family with opposite projectors gives, for
   `q=p_E L`, `mu=M L`,

\[
 \bar\rho_{f,\mathrm{red}}(q,\theta;\mu)
 =q^2\left({1-e^{-2\kappa}\over2\kappa}\right)^2
  +e^{-2\kappa}\cos^2{\theta\over2},
 \qquad \kappa=(q^2+\mu^2)^{1/2},
\]

   twice in the full Spin(5) spinor log.  Its massless Minkowski roots are
   `(n+1/2) pi +/- theta/2`.

The cap times the boundary determinant, not either factor in isolation, must
reproduce the third anchor.  This is a decisive unit test of the response
normalization.

## 4. Charged/Dirac junction kernel and ordinary Schur ratio

Let `E_{h,a}` and `E_{l,a}` be fixed gauge-component embeddings into the
complete high and long junction source spaces.  In the convention

\[
 S_J^{D}=\bar h\Lambda_D l+\bar l\Lambda_D^\dagger h,
\]

the five Gate-759 bridge terms give

\[
\begin{split}
 \Lambda_D={}&E_{h,q}\lambda_qE_{l,Q_R}^\dagger
 +E_{h,u}\lambda_u^\dagger E_{l,U_L}^\dagger
 +E_{h,d}\lambda_d^\dagger E_{l,D_L}^\dagger\\
 &+E_{h,\ell}\lambda_\ell E_{l,L_R}^\dagger
 +E_{h,e}\lambda_e^\dagger E_{l,E_L}^\dagger.
\end{split}
\]

This equation only fixes daggers relative to the displayed Gate-759 action;
changing the definition of a right-handed source conjugates the associated
embedding as well.  The invariant object is the quadratic form.

The local junction kinetic symbols are denoted `B_h^J(p)` and `B_l^J(p)`.
They contain the appropriate Euclidean Weyl symbol, schematically
`i slash(p) tensor Z`, projected onto each surviving SM multiplet.  Define

\[
 K_h(p)=\Omega_h(p)+B_h^J(p),\qquad
 K_l(p,\theta)=\Omega_l(p,\theta)+B_l^J(p).
\]

The exact boundary kernel is therefore

\[
 \boxed{
 \mathbb K_D(p,\theta)=
 \begin{pmatrix}
 K_h(p)&\Lambda_D\\
 \Lambda_D^\dagger&K_l(p,\theta)
 \end{pmatrix}.}
\]

It is essential to assemble this matrix before taking determinants.  The
Wilson rotation mixes the `(2,1)` and `(1,2)` parts of `Q` and `L_m`.
Consequently the answer factorizes only into conserved colour/electric-charge
blocks after the neutral background is chosen; it does not factorize into
five independent `lambda_a` determinants.

For `p>0` and invertible `K_h`,

\[
 \det\mathbb K_D=det K_h\det\mathcal S_l,
 \qquad
 \boxed{\mathcal S_l=K_l-\Lambda_D^\dagger K_h^{-1}\Lambda_D.}
\]

Let `c_D(p,theta)` be the fixed-source cap product.  The positive spectral
magnitude registered for a complex block is

\[
 \rho_D(p,\theta)=
 |c_D(p,\theta)|\,|\det\mathbb K_D(p,\theta)|.
\]

Since the high response is holonomy independent,

\[
 \boxed{
 \log{\rho_D(p,\theta)\over\rho_D(p,0)}
 =\log{|c_D(p,\theta)|\over|c_D(p,0)|}
 +{1\over2}\log{
 \det[\mathcal S_l^\dagger(\theta)\mathcal S_l(\theta)]
 \over
 \det[\mathcal S_l^\dagger(0)\mathcal S_l(0)]}.}
\]

The unreduced `det F_D` definition is used at `p=0`, at a chart pole or when
`K_h` is singular.  This prevents a spurious loss of the declared chiral
Standard-Model modes.

## 5. Complete neutral `6 x 6` form and Pfaffian Schur ratio

### 5.1 The connected neutral space

Collect the singlet junction values in the all-left convention,

\[
 \mathcal N=(N^c_1,N^c_2,N^c_3,N_1,N_2,N_3)^T.
\]

The maximal local mass form is

\[
 \boxed{
 \mathcal M_6=
 \begin{pmatrix}
 M_{hh}&\lambda_N^T\\
 \lambda_N&M_{ll}
 \end{pmatrix},\qquad
 M_{hh}=M_{hh}^T,\quad M_{ll}=M_{ll}^T.}
\]

It has 42 real coordinates.  Both diagonal Majorana blocks are mandatory in
the maximal Gaussian manifest.  Compensated triality permits them but fixes
none of their entries and does not make either block nonzero.

The Nambu doubling must be performed on the **whole connected neutral
electric-charge sector**, not only on these six singlets.  That sector also
contains the neutral component of the high lepton doublet, the corresponding
long Spin(5) components and the `lambda_l` bridge.  Let `n` denote all its
left-Weyl boundary amplitudes and let `E_N` inject the six singlet values into
`n`.  Then

\[
 \widehat{\mathcal M}_N=E_N^T\mathcal M_6E_N
\]

is the anomalous pairing matrix on the full connected space, with zeros on
the nonsinglet entries.  Let `K_N(p,theta)` be the restriction of the
number-conserving response `K_D` to that connected neutral space.  It includes
the neutral component of `lambda_l` and the full neutral kinetic form

\[
 i\bar\sigma_E\!\cdot p\,
 \begin{pmatrix}Z_{hh}&Z_{hl}\\Z_{hl}^\dagger&Z_{ll}\end{pmatrix}
\]

on the injected singlet subspace.  The off-diagonal kinetic block and the
off-diagonal Majorana/Dirac block `lambda_N` are distinct data.

### 5.2 Antisymmetric Nambu kernel

For the paired momenta `(p,-p)`, use the Grassmann vector

\[
 \Xi(p)=(n(p),\bar n^{,T}(-p))^T.
\]

With `epsilon` the antisymmetric two-component spinor metric, the exact
finite boundary Nambu kernel is

\[
 \boxed{
 \mathcal A_N(p,\theta)=
 \begin{pmatrix}
 \epsilon\otimes\widehat{\mathcal M}_N&-K_N^T(p,\theta)\\
 K_N(p,\theta)&\epsilon^*\otimes
                 \widehat{\mathcal M}_N^\dagger
 \end{pmatrix},\qquad
 \mathcal A_N^T=-\mathcal A_N.}
\]

The neutral Gaussian integral is `Pf_eta A_N`.  Its regulator-independent
positive magnitude is

\[
 |\operatorname{Pf}\mathcal A_N|
 =\det(\mathcal A_N^\dagger\mathcal A_N)^{1/4}.
\]

The complex phase requires a fixed eta/spectral-flow branch and the
corresponding Chern--Simons counterterm.  It cannot be reconstructed from the
positive magnitude.

### 5.3 High/long Nambu Schur complement

Reorder `Xi` into high and long Nambu variables.  The kernel has the
antisymmetric block form

\[
 \mathcal A_N=
 \begin{pmatrix}
 \mathcal A_h&\mathcal B_{hl}\\
 -\mathcal B_{hl}^{T}&\mathcal A_l
 \end{pmatrix}.
\]

Suppressing the fixed embeddings into the larger neutral sector, the blocks
are

\[
 \mathcal A_h=
 \begin{pmatrix}
 \epsilon M_{hh}&-K_{hh}^T\\K_{hh}&\epsilon^*M_{hh}^\dagger
 \end{pmatrix},\qquad
 \mathcal A_l=
 \begin{pmatrix}
 \epsilon M_{ll}&-K_{ll}^T\\K_{ll}&\epsilon^*M_{ll}^\dagger
 \end{pmatrix},
\]

and

\[
 \mathcal B_{hl}=
 \begin{pmatrix}
 \epsilon\lambda_N^T&-K_{lh}^T\\
 K_{hl}&\epsilon^*\lambda_N^\dagger
 \end{pmatrix}.
\]

Here `K_hl` includes the allowed neutral cross kinetic response and every
number-conserving bridge component in the connected neutral sector.  The
display is therefore not permission to omit the neutral part of
`lambda_l`.

When `A_h` is invertible, the Pfaffian Schur identity gives

\[
 \operatorname{Pf}\mathcal A_N
 =\operatorname{Pf}\mathcal A_h\,
  \operatorname{Pf}\!\left(
  \mathcal A_l+\mathcal B_{hl}^T\mathcal A_h^{-1}\mathcal B_{hl}
  \right).
\]

Thus

\[
 \boxed{
 \mathcal A_{l|h}=\mathcal A_l+
 \mathcal B_{hl}^T\mathcal A_h^{-1}\mathcal B_{hl}}
\]

and, with `c_N` the fixed-source Nambu/Pfaffian cap,

\[
 \boxed{
 \log{\rho_N(p,\theta)\over\rho_N(p,0)}
 =\log{|c_N(p,\theta)|\over|c_N(p,0)|}
 +{1\over4}\log{
 \det[\mathcal A_{l|h}^\dagger(\theta)
              \mathcal A_{l|h}(\theta)]
 \over
 \det[\mathcal A_{l|h}^\dagger(0)
              \mathcal A_{l|h}(0)]}.}
\]

Precisely, if \(\mathscr A_{e,D}\) is the Nambu lift of the fixed-source bulk operator,

\[
 c_N(p,\theta)=\prod_e
 \operatorname{Pf}_{\eta}\mathscr A_{e,D}(p,\theta),
 \qquad
 \operatorname{Pf}_{\eta}\mathscr A_{\rm coupled}
 \doteq c_N\operatorname{Pf}_{\eta}\mathcal A_N.
\]

In the number-conserving bulk its positive magnitude is obtained from the
same `(N,D)` transfer data as the complex cap.  Its phase must use the same
eta branch as the finite boundary Pfaffian.

As in the ordinary sector, the unreduced Pfaffian or a nonsingular chart is
used through a high-block zero.  A Takagi diagonalization of `M_6` before
assembling `K_N` is not valid unless every kinetic, bulk-response and bridge
matrix is transformed by the same congruence.

After decomposing only by the unbroken colour and electric charge, the full
fermion spectral ratio is

\[
 \boxed{
 \log{\rho_F(p,\theta)\over\rho_F(p,0)}
 =\sum_{\mathcal Q\ne0}d_{\mathcal Q}
   \log{\rho_{D,\mathcal Q}(p,\theta)
             \over\rho_{D,\mathcal Q}(p,0)}
  +\log{\rho_N(p,\theta)\over\rho_N(p,0)}.}
\]

Colour may instead be retained explicitly inside each determinant, in which
case its multiplicity is not repeated in `d_Q`.  This bookkeeping choice
cannot change the ratio.

## 6. Basis covariance

Let `S_h,S_l` be any fixed nonsingular boundary redefinitions, including the
nonunitary maps used to whiten positive kinetic forms.  In a complex sector,

\[
 K_h\mapsto S_h^\dagger K_hS_h,\qquad
 K_l\mapsto S_l^\dagger K_lS_l,\qquad
 \Lambda_D\mapsto S_h^\dagger\Lambda_DS_l.
\]

Therefore

\[
 \mathbb K_D\mapsto
 \operatorname{diag}(S_h,S_l)^\dagger
 \mathbb K_D\operatorname{diag}(S_h,S_l),
\]

and its determinant acquires only the `theta`-independent factor
`|det S_h det S_l|^2`.  The ratio is invariant.  The ordinary Schur
complement transforms by congruence as
\(\mathcal S_l\mapsto S_l^\dagger\mathcal S_lS_l\), so its ratio is
invariant separately once the cap is transformed consistently.

For the neutral all-left variables, with `S=diag(S_h,S_l)`,

\[
 K_N\mapsto S^\dagger K_NS,\qquad
 \widehat{\mathcal M}_N\mapsto S^T
 \widehat{\mathcal M}_NS.
\]

The Nambu matrix undergoes the congruence

\[
 \mathcal A_N\mapsto R^T\mathcal A_NR,qquad
 R=\operatorname{diag}(S,S^*).
\]

Since `Pf(R^T A R)=det(R) Pf(A)`, its magnitude gains the common factor
`|det S|^2`, which cancels between `theta` and zero.  This is the analytic
basis-covariance proof required before the workplan's numerical `1e-10`
test.

In particular, independent diagonalizations of `K_h`, `K_l`, `Lambda_D`,
`Z_N` and `M_6` are not basis changes of one theory.  They alter the relative
orientations and hence the Wilson potential.

## 7. Self-adjointness, reality and domain conditions

The finite formulas describe a physical self-adjoint problem only if all of
the following are enforced.

1. **Bulk reality.**  The whitened bulk masses are Hermitian and the bulk
   kinetic matrices are positive.  The Spin(5) Wilson rotation is unitary.
2. **Endpoint Lagrangian condition.**  Each Lorentzian far relation has full
   rank and, in canonical boundary coordinates,

\[
 \operatorname{rank}(A_F,B_F)=n,qquad
 A_FB_F^\dagger=B_FA_F^\dagger.
\]

   This is the maximal-isotropic condition for the Green form.  Momentum-
   dependent relations must come from the declared boundary action or a
   smooth-thickness limit, not be imposed as an arbitrary spectral boundary
   condition.
3. **Junction adjoints.**  Every kinetic matrix is Hermitian, the complete
   kinetic quadratic form is positive, and the lower bridge block is the
   adjoint of the upper one.  With the outward-normal convention used above,
   these conditions make the two edge fluxes cancel under junction
   variation.
4. **Majorana reality.**  `M_6=M_6^T`; the Nambu kernel is antisymmetric and
   obeys the charge-conjugation/reflection relation associated with the fixed
   Euclidean convention.  In a canonical complex basis this includes
   `K(p)^dagger=K(-p)` and conjugate pairing of nonreal eigenvalues.
5. **No contour zero.**  The cap and the unreduced coupled Euclidean matching
   operator have no zero for real `p_E>0`.  A zero is a tachyon, ghost or
   incorrectly continued pole and invalidates the validation card.
6. **Positive residues and gap.**  After Minkowski continuation, every
   retained kinetic residue is positive and the first unwanted pole is
   strictly separated from zero.  The declared chiral Standard-Model poles
   are treated by an infrared limiting prescription, not deleted from the
   determinant.
7. **One regulator/domain.**  The same thin-boundary prescription defines
   the kinetic contacts, bridge contacts, Majorana contact, Green form and
   eta phase.  Mixing prescriptions between blocks need not define a
   self-adjoint operator.

These requirements are checks on a numerical Card-A point.  Hermiticity of
the input matrices alone does not prove them.

## 8. Large-momentum subtraction and large gauge transformations

Place the Wilson rotation at the long far endpoint and use the scaled
transfer matrix of Section 3.  Locality then gives, after complete cap and
response assembly,

\[
 \Omega_l(p,\theta)-\Omega_l(p,0)
 =O\!\left(p^r e^{-2pL}\right)
\]

for some finite Gaussian power `r`.  If the high response and the coupled
kinetic Schur complement are uniformly nonsingular with at most polynomial
inverse growth, then

\[
 \log{\rho_F(p,\theta)\over\rho_F(p,0)}
 =O\!\left(p^s e^{-2pL}\right)
\]

for another finite `s`.  The four-dimensional integral with measure `p^3 dp`
is therefore ultraviolet convergent.

The subtraction must be performed at the integrand level with the same
cutoff, eta branch and local counterterms:

\[
 \Delta V_F(\theta)=-{1\over2}
 \int{d^4p_E\over(2\pi)^4}
 \log{\rho_F(p_E,\theta)\over\rho_F(p_E,0)},
\]

with the conventional multiplicities restored sector by sector.  Numerically
one evaluates `log det[1+K(0)^-1 delta K]` or the corresponding Nambu
expression, never the difference of two exponentially large raw
determinants.

A power-law `theta`-dependent tail is not a renormalized prediction.  It
means that a cap was dropped, a multiplet/domain is incomplete, a primitive
nonlocal term entered, or the regulator violated the Wilson-line Ward
identity.

The determinant magnitudes are `2 pi` periodic because the sign acquired by
a Spin(5) spinor under a `2 pi` rotation cancels in the homogeneous boundary
projector and in the determinant/Pfaffian magnitude.  `theta -> -theta` is
related by the residual gauge conjugation for the frozen neutral Higgs
direction, so the complete magnitude is even when all embeddings respect the
declared junction gauge group.  The **Pfaffian phase** has these properties
only after the eta/Chern--Simons branch passes the global anomaly test.  Gate
759 did not establish that last statement.

## 9. Relation to the eight preregistered engine tests

| workplan test | consequence of this derivation | remaining executable obligation |
|---|---|---|
| 1. manifest closure | every fermion bulk response, endpoint kinetic, junction kinetic, five Dirac bridges and full neutral mass form has a location and transformation law | combine with the separately derived gauge/ghost manifest and serialize every coefficient |
| 2. decoupling | set all bridges and neutral cross kinetics to zero and use the bare endpoint card; high caps cancel and the long cap-response product reduces to Gate 761 | reproduce its pointwise sign theorem numerically |
| 3. analytic anchors | the transfer formula gives the scalar `tanh/coth`, high chiral towers and exact shifted long-spinor roots | test all anchors in the same normalization used by the code |
| 4. basis covariance | proved by congruence above | random unitary and nonunitary whitening tests to `1e-10` |
| 5. large gauge | determinant magnitude is even and `2 pi` periodic under the stated domain | test numerically; the eta phase remains conditional |
| 6. ultraviolet control | full cap-response subtraction is exponentially convergent under uniform ellipticity | demonstrate cutoff/quadrature stability and reject any power tail |
| 7. domain stability | exact no-zero and residue conditions are stated | Gates 758--761 do not prove them; test every validation card |
| 8. neutral completeness | `M_hh`, `lambda_N`, `M_ll` and the neutral `6 x 6` kinetic form all enter one Nambu Pfaffian | choose and exercise a nonzero `M_ll` card and fix its Real/eta prescription |

The algebraic derivation therefore advances tests 1--6 and specifies tests 7
and 8, but it does not by itself pass any numerical validation card.

As a purely algebraic machine check, seeded complex random matrices gave

\[
 \begin{array}{c|c}
 \text{identity}&\text{relative residual}\\ \hline
 \det\mathbb K_D=\det K_h\det\mathcal S_l&4.12\times10^{-16}\\
 \det\mathbb F_D=\det D_h\det D_l\det\mathbb K_D&1.68\times10^{-15}\\
 \operatorname{Pf}\mathcal A_N=
 \operatorname{Pf}\mathcal A_h\operatorname{Pf}\mathcal A_{l|h}
 &4.85\times10^{-16}.
 \end{array}
\]

The Nambu Schur complement was antisymmetric to
`1.69 x 10^-15` in the same check.  These tests validate the finite-matrix
identities only; they do not instantiate any physical Card-A coefficient.

## 10. What Gates 758--761 do not derive

The following data cannot be inferred from the frozen gates and must not be
silently assigned zero or chosen using observed Higgs/flavour quantities:

- the entries and relative family orientations of the four bulk masses, all
  boundary kinetic matrices and the five charged bridges;
- any entry of `M_hh`, `lambda_N` or `M_ll`, including the assertion that one
  of the diagonal blocks vanishes;
- the positive `6 x 6` neutral kinetic form and whether a proposed point has
  a uniformly nonsingular kinetic Schur complement;
- the action-derived thin-boundary/contact prescription needed to turn the
  formal junction bilinears into one self-adjoint graph domain;
- the compatible neutral Real structure, regulator mass signs, eta branch
  and integer Chern--Simons representative;
- a uniform fermion gap over a Card-A neighbourhood; general bulk masses and
  boundary terms can create quasi-zero or Euclidean-contour modes;
- the coefficient-resolved RG flow to `mu=1/L`, threshold scheme and
  truncation uncertainty;
- the value of `L`, its relation to the high scale, or a nonzero Wilson
  minimum; and
- the anomaly-safe periodicity of the full Pfaffian **phase**, as opposed to
  its positive spectral magnitude.

There is one further implementation boundary.  This audit derives the full
fermion factor only.  Gate-761A also requires the coupled gauge/ghost
boundary response, canonical hypercharge normalization and Wilson-angle
kinetic matrix.  No fermion determinant can substitute for those blocks.

## 11. Decision

The correct next engine is now mathematically definite:

1. compute each exact edge transfer and its `(N,D)` pair;
2. assemble the unreduced matching determinant, including the cap;
3. insert all five Dirac bridges before charge-sector factorization;
4. Nambu-double the complete connected neutral sector and use the full
   `6 x 6` symmetric form;
5. subtract at `theta=0` before integration; and
6. test covariance, periodicity, ultraviolet falloff and domain stability.

The formula is finite and basis covariant, but the frozen programme does not
select the required physical domain or coefficients.  In the terminology of
the preregistered workplan:

\[
 \boxed{\text{FERMION SCHUR FORMULA: DERIVED; ENGINE PASS: NOT YET EARNED}.}
\]

If the Card-A implementation is restricted to information already derived in
Gates 758--761, the appropriate stop is `NOT EVALUABLE`, specifically because
the thin-boundary/Real/eta choice and numerical matched matrix card remain
undefined.  Supplying those as explicitly matched inputs would make the
formula executable, but would not make them metric-bundle predictions.

## Machine-readable summary

~~~json
{"decision":{"fermion_schur_formula_derived":true,"engine_pass":false,"stop_from_gates_758_761_alone":"NOT EVALUABLE"},"ordinary":{"kernel":"[[K_h,Lambda_D],[Lambda_D^dagger,K_l(theta)]]","schur":"K_l-Lambda_D^dagger K_h^-1 Lambda_D","fixed_source_cap_required":true,"charged_bridge_blocks":5},"neutral":{"kinetic_form":"Hermitian positive 6x6 including high-long cross block","mass_form":"complex symmetric 6x6 [[M_hh,lambda_N^T],[lambda_N,M_ll]]","mass_real_coordinates":42,"whole_connected_neutral_sector_nambu_doubled":true,"pfaffian_not_dirac_determinant":true,"long_long_block_required":true},"transfer":{"general_constant_hermitian_family_mass":true,"kk_truncation":false,"matrix_mobius_response":true,"chart_poles_handled_by_unreduced_matching_matrix":true},"algebra_checks":{"ordinary_schur_relative_residual":4.123778745259355e-16,"cap_matching_relative_residual":1.681643854378051e-15,"pfaffian_schur_relative_residual":4.848873013450611e-16,"nambu_schur_antisymmetry_norm":1.6894354283000656e-15},"conditions":{"self_adjoint_thin_boundary_prescription_required":true,"eta_CS_branch_required":true,"uniform_euclidean_nonsingularity_required":true,"positive_pole_residues_required":true,"theta_subtraction_before_integration":true},"not_derived":{"matched_matrices":true,"real_majorana_domain":true,"eta_phase":true,"uniform_gap":true,"RG_system":true,"nonzero_wilson_minimum":true}}
~~~
