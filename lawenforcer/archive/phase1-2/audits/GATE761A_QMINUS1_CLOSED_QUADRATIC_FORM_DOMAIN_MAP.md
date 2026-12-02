# Gate 761A charged-lepton closed-form domain map

**Date:** 2026-09-01  
**Scope:** one explicit nonneutral `Q=-1` coefficient-to-domain map for the
frozen Gate-761A fermion theory  
**Canonical effect:** none; this audit does not edit or reopen a gate, select a
physical Card-A point, or scan a Wilson potential

## Result

There is a concrete closed-quadratic-form realization of the charged-lepton
slice.  In the conventions fixed below, every far-end relation is

\[
 A_F(p)x_F+B_F(p)y_F=0,
 \qquad (A_F,B_F)=(pR_F,{\bf1}),
\]

and the junction relation is

\[
 {\bf y}_J+{\cal B}_{J,-1}(p){\bf x}_J=0.
\]

In the source order

\[
 {\bf x}_J=(\ell_L,e_R;L_R,E_L)^T,
\]

the complete local junction matrix is

\[
\boxed{
 {\cal B}_{J,-1}(p)=
 \begin{pmatrix}
 pR^J_{\ell h}&0&\lambda_\ell&0\\
 0&pR^J_{eh}&0&\lambda_e^{\dagger}\\
 \lambda_\ell^\dagger&0&pR^J_{\ell l}&0\\
 0&\lambda_e&0&pR^J_{el}
 \end{pmatrix}.}
\tag{1}
\]

Every entry displayed in (1) is a `3 x 3` family matrix.  The dagger on
`lambda_e` is for the literal Gate-759 action convention
`bar E_L lambda_e e_R`.  If a JSON card instead stores every charged bridge
with a high-family row and a long-family column, then

\[
 \lambda_e^{\rm card}:=(\lambda_e^{\rm action})^\dagger
\]

and the upper-right block in (1) is simply `lambda_e_card`.

The map is self-adjoint in the associated boundary Hilbert space because all
`R` matrices are Hermitian and (1) is Hermitian for arbitrary complex
`lambda_ell,lambda_e`.  Positivity and a uniform pole gap are separate engine
tests and do not follow from self-adjointness.

This is **one newly fixed realization**, not a convention already selected by
Gates 758--761.  The present Card-A fields `trace_map_id`, `jump_map_id` and
`prescription_id` do not specify the sign of the canonical momentum or the
sign with which a boundary action enters its Euler equation.  Replacing
`y -> -y` everywhere sends `(A_F,B_F,cal B_J)` to
`(A_F,-B_F,-cal B_J)` and describes the same operator after the corresponding
response convention is changed.  Mixing the two conventions edge by edge
would describe a different operator.  An implementation must therefore name
the convention in this audit (or an explicitly translated one) in its engine
version identifier.

## 1. Euclidean and helicity convention

Use coordinates increasing away from the junction,

\[
 x_w=-y\in[0,\ell_w],\qquad x_H=y\in[0,L].
\]

Thus the outward-normal signs are

\[
 \epsilon_J=-1,\qquad \epsilon_F=+1
\tag{2}
\]

on both edges.  Take

\[
 \sigma_E^a=\bar\sigma_E^a=\sigma^a\quad(a=1,2,3),\qquad
 \sigma_E^4=i{\bf1}_2,\quad \bar\sigma_E^4=-i{\bf1}_2,
\]

\[
 \gamma_E^\mu=
 \begin{pmatrix}0&\sigma_E^\mu\\
 \bar\sigma_E^\mu&0\end{pmatrix},\qquad
 \gamma_\chi=
 \begin{pmatrix}-{\bf1}_2&0\\0&{\bf1}_2\end{pmatrix}.
\tag{3}
\]

These five matrices are Hermitian and obey the Euclidean Clifford algebra.
Write a five-dimensional spinor as `(psi_L,psi_R)^T`, with `psi_L` the
`-1` eigenspace of `gamma_chi`.  For `p=sqrt(p_mu p_mu)>0`, define

\[
 u(p)={\sigma_E\cdot p\over p},\qquad u^\dagger u={\bf1},
 \qquad \widehat\psi_R=i\,u(p)\psi_R.
\tag{4}
\]

Equation (4) is only the unitary singular-value/helicity evaluation frame for
a fixed momentum.  The underlying local trace fields remain the Weyl fields;
no nonlocal `|partial|` boundary condition is being introduced.  The
conjugate singular-value sheet gives the complex-conjugate determinant, and
the CP-even determinant magnitude is obtained by the corresponding spin
multiplicity.  At `p=0`, use the continuous limit of the formulae below.

For a Hermitian family bulk mass `M`, the Euclidean equation

\[
 [\gamma_\chi\partial_x+i\gamma_E\cdot p+M]\Psi=0
\]

becomes

\[
 {d\over dx}\binom{\psi_L}{\widehat\psi_R}
 =\begin{pmatrix}M&p\\p&-M\end{pmatrix}
  \binom{\psi_L}{\widehat\psi_R}.
\tag{5}
\]

Consequently the exact raw transfer over a distance `d` is

\[
 {\cal T}(d;p,M)=
 \begin{pmatrix}
 C+M\kappa^{-1}S&p\kappa^{-1}S\\
 p\kappa^{-1}S&C-M\kappa^{-1}S
 \end{pmatrix},
\quad
 \kappa=(p^2+M^2)^{1/2},
\tag{6}
\]

where `C=cosh(d kappa)` and `S=sinh(d kappa)` are matrix functions.  No
boundary family matrix has been diagonalized in obtaining (6).

## 2. Canonical boundary polarizations and signs

In the frame (4), normalize the Green form at an endpoint `b` to

\[
 \omega_b(\Psi,\Phi)=\epsilon_b
 (\psi_L^\dagger\widehat\phi_R-
  \widehat\psi_R^\dagger\phi_L).
\tag{7}
\]

If the allowed/source chirality at `b` is left-handed, define

\[
 x_b=\psi_L,\qquad y_b=\epsilon_b\widehat\psi_R.
\tag{8a}
\]

If it is right-handed, define

\[
 x_b=\widehat\psi_R,\qquad y_b=-\epsilon_b\psi_L.
\tag{8b}
\]

Both choices put (7) in the same Darboux form

\[
 \omega_b=x_b^\dagger y_b'-y_b^\dagger x_b'.
\tag{9}
\]

For later machine use, the polarization matrices acting on
`v=(psi_L,widehat psi_R)^T` are

\[
 P_L^{(\epsilon)}=
 \begin{pmatrix}1&0\\0&\epsilon\end{pmatrix},\qquad
 P_R^{(\epsilon)}=
 \begin{pmatrix}0&1\\-\epsilon&0\end{pmatrix},
 \qquad \binom{x}{y}=P_{L/R}^{(\epsilon)}v.
\tag{10}
\]

The signs in (8)--(10) are the outward-normal signs missing from the symbolic
Gate-761A Schur derivation.  They are also the reason that a source-centered
transfer from `J` to `F` is anti-symplectic: the total Green form is the sum
of the two outward-oriented endpoint forms, while raw propagation preserves
the unoriented Wronskian.

## 3. From serialized kinetic coefficients to boundary relations

Let `Z_b` denote a dimensionless Card-A boundary kinetic matrix.  The Card-A
serialization divides the dimensionful coefficient by the common long
length, so restore

\[
 R_b=L Z_b.
\tag{11}
\]

If a future card changes this unit convention, only (11), not the domain
formulae, changes.  On the positive singular-value sheet, the boundary
quadratic form is `x_b^dagger p R_b x_b`.  This audit fixes its variational
sign by

\[
 y_b+pR_bx_b=0.
\tag{12}
\]

Thus a far-end coefficient enters the abstract relation as

\[
 \boxed{A_F(p)=pR_F,\qquad B_F(p)={\bf1}.}
\tag{13}
\]

Zero contact correctly reduces to `y_F=0`, namely the complementary bare
chirality is killed.

### 3.1 High far end

The high source order is `(ell_L,e_R)`.  Its polarizations and coefficient
matrices are

\[
 P_{J,h}=P_L^{(-)}\oplus P_R^{(-)},\qquad
 P_{F,h}=P_L^{(+)}\oplus P_R^{(+)},
\tag{14}
\]

\[
 R_{F,h}=L\,\operatorname{diag}
 (Z^{b_w}_{\Psi_L},Z^{b_w}_{\Psi_R}),
\quad
 (A_{F,h},B_{F,h})=(pR_{F,h},{\bf1}_6).
\tag{15}
\]

The high polarized transfer is therefore

\[
 T_h^{\rm pol}=P_{F,h}
 [\mathcal T(\ell_w;p,M_{\Psi_L})\oplus
  \mathcal T(\ell_w;p,M_{\Psi_R})]
 P_{J,h}^{-1}.
\tag{16}
\]

Here `M_PsiL=c_PsiL/ell_w` and `M_PsiR=c_PsiR/ell_w` in the Card-A bulk
mass convention.

### 3.2 Long far end and Wilson rotation

Use the raw charged internal order `d=(2,1)_{Q=-1}` and
`s=(1,2)_{Q=-1}`.  At `J`, Gate 759 allows `d_R+s_L`; hence

\[
 x_{J,l}=\binom{\widehat L_{R,d}}{L_{L,s}},\qquad
 y_{J,l}=\binom{L_{L,d}}{-\widehat L_{R,s}}.
\tag{17}
\]

Gauge the Wilson background out of the open interval with the transformation
equal to the identity at `J`.  Fix its charged two-component action to

\[
 U_\theta=
 \begin{pmatrix}
 \cos(\theta/2)&\sin(\theta/2)\\
 -\sin(\theta/2)&\cos(\theta/2)
 \end{pmatrix}\otimes{\bf1}_3.
\tag{18}
\]

At the far end set `tilde L=U_theta L` and
`widehat tilde R=U_theta widehat R`.  The opposite Gate-759 projector allows
`d_L+s_R`, so

\[
 x_{F,l}=\binom{\widetilde L_{L,d}}
                    {\widehat{\widetilde L}_{R,s}},\qquad
 y_{F,l}=\binom{\widehat{\widetilde L}_{R,d}}
                    {-\widetilde L_{L,s}}.
\tag{19}
\]

Equations (17)--(19) define explicit matrices `P_J,l` and
`P_F,l(theta)`.  With the raw transfer (6), tensored with the charged
two-component identity,

\[
 T_l^{\rm pol}(p,\theta)=P_{F,l}(\theta)
 [\mathcal T(L;p,M_{L_m})\otimes{\bf1}_2]
 P_{J,l}^{-1}.
\tag{20}
\]

The far coefficients remain diagonal in the physical Spin(4) frame:

\[
 R_{F,l}=L\,\operatorname{diag}
 (Z^{b_H}_{L_m,(2,1)},Z^{b_H}_{L_m,(1,2)}),
\quad
 (A_{F,l},B_{F,l})=(pR_{F,l},{\bf1}_6).
\tag{21}
\]

This placement matters when the two far kinetic matrices differ: the Wilson
rotation belongs in `P_F,l(theta)` and may not be commuted through `R_F,l`.

### 3.3 Junction coefficients

Restore each junction kinetic coefficient with (11) and set

\[
 R_{J,h}=\operatorname{diag}(R^J_{\ell h},R^J_{eh}),
 \qquad
 R_{J,l}=\operatorname{diag}(R^J_{\ell l},R^J_{el}).
\tag{22}
\]

The Gate-759 action reads

\[
 \bar\ell_L\lambda_\ell L_R+
 \bar E_L\lambda_e e_R+\mathrm{h.c.}
\]

in this slice.  Hence its high-row/long-column Hessian is

\[
 \Lambda_{-1}=\operatorname{diag}
 (\lambda_\ell,\lambda_e^\dagger).
\tag{23}
\]

The junction form and its Euler relation are

\[
 q_J={\bf x}_J^\dagger
 \begin{pmatrix}pR_{J,h}&\Lambda_{-1}\\
 \Lambda_{-1}^\dagger&pR_{J,l}
 \end{pmatrix}{\bf x}_J,
\]

\[
 {\bf y}_J+{\cal B}_{J,-1}{\bf x}_J=0,
 \qquad
 {\cal B}_{J,-1}=
 \begin{pmatrix}pR_{J,h}&\Lambda_{-1}\\
 \Lambda_{-1}^\dagger&pR_{J,l}
 \end{pmatrix},
\tag{24}
\]

which is (1).  Standard-Model invariance forbids a kinetic contact between
the doublet and singlet slots, even though both selected components have
electric charge `-1` after the neutral Wilson background is chosen.

## 4. Domain, response and chart-free determinant

Write each polarized transfer in block form

\[
 \binom{x_F}{y_F}=
 \begin{pmatrix}T_{11}&T_{12}\\T_{21}&T_{22}\end{pmatrix}
 \binom{x_J}{y_J}.
\]

Equations (13), (15) and (21) give

\[
 N_e=A_{F,e}T_{11,e}+B_{F,e}T_{21,e},\qquad
 D_e=A_{F,e}T_{12,e}+B_{F,e}T_{22,e}.
\tag{25}
\]

Away from a chart pole,

\[
 y_{J,e}=\Omega_e x_{J,e},\qquad
 \Omega_e=-D_e^{-1}N_e,
\]

and the charged-lepton boundary kernel is

\[
 K_{-1}(p,\theta)=
 {\cal B}_{J,-1}(p)+
 \operatorname{diag}(\Omega_h(p),\Omega_l(p,\theta)).
\tag{26}
\]

The map should be implemented chart free.  In the high/long split the
unreduced matching matrix is

\[
 \boxed{
 {\mathbb F}_{-1}=
 \begin{pmatrix}
 N_h&0&D_h&0\\
 0&N_l&0&D_l\\
 pR_{J,h}&\Lambda_{-1}&{\bf1}&0\\
 \Lambda_{-1}^\dagger&pR_{J,l}&0&{\bf1}
 \end{pmatrix}.}
\tag{27}
\]

Its zero set remains valid when `D_h` or `D_l` is singular.  Where both are
invertible,

\[
 \det\mathbb F_{-1}\doteq
 \det D_h\det D_l\det K_{-1}.
\tag{28}
\]

Thus the two `det D` factors are the fixed-source caps in this convention.
They may not be omitted from a Wilson ratio unless their ratio is separately
proved to be one.

## 5. Closedness and self-adjointness check

For fixed tangential momentum, start from the closed bulk graph form and add
the far and junction terms in (12) and (24).  Interval traces are continuous
from the bulk form domain to a finite-dimensional boundary space.  The
kinetic contacts are Hermitian nonnegative forms, and the bridges are finite
Hermitian off-diagonal trace perturbations.  The resulting form pencil is
closed.  Its Wick-rotated Hamiltonian realization is self-adjoint in the
bulk-plus-boundary inner product; the boundary kinetic matrices contribute
the boundary part of that inner product.

The same conclusion follows directly from the Green form.  A relation
`y+B x=0` gives, for two domain vectors,

\[
 x^\dagger y'-y^\dagger x'
 =-x^\dagger Bx'+x^\dagger B^\dagger x'=0
\]

whenever `B=B^dagger`.  It has the full source dimension and is therefore
maximal isotropic.  This holds for (13) and (24).  The unitary Wilson matrix
(18) preserves (7), and Hermitian bulk masses make (6) preserve the raw
Wronskian.  Hence the entire two-edge relation is self-adjoint.

Three qualifications are essential.

1. Arbitrary bridge size can create a light or tachyonic pole.  Hermiticity
   proves self-adjointness, not Gate-761A domain stability.
2. Positive-semidefinite contact matrices do not by themselves prove
   positivity of the complete Euclidean response.  That remains engine test
   `T7`.
3. The Euclidean determinant phase still requires the declared regulator and
   eta branch.  This nonneutral slice has no Majorana Pfaffian, but it does
   not settle the neutral phase problem.

## 6. Bare analytic anchors

Set all contact matrices and bridges to zero, take one family and `M=0`.
Then

\[
 \mathcal T(d;p,0)=
 \begin{pmatrix}\cosh(pd)&\sinh(pd)\\
                 \sinh(pd)&\cosh(pd)\end{pmatrix}.
\tag{29}
\]

### 6.1 Same-projector high edge

For an `L` source at both endpoints, (8) gives

\[
 x_F=cx_J-sy_J,\qquad y_F=sx_J-cy_J,
\]

where `c=cosh(p ell_w)` and `s=sinh(p ell_w)`.  The bare relations
`y_J=y_F=0` therefore require

\[
 \rho_{h,L}(p)=\sinh(p\ell_w)=0.
\]

The `R,R` source gives the same spectral function up to a fixed sign.  Under
`p=i k`,

\[
 \sin(k\ell_w)=0,qquad k_n={n\pi\over\ell_w}.
\]

The `n=0` solution is the intended chiral zero mode; the nonzero towers begin
at `pi/ell_w`.  This reproduces the Gate-759 same-projector anchor.

### 6.2 Opposite-projector long edge

For the doublet component, the source is `R` at `J` and `L` at `F`.
Equations (8) and (29) give

\[
 x_F=sx_J+cy_J,\qquad y_F=cx_J+sy_J.
\]

Thus `y_J=y_F=0` requires `cosh(pL)=0`.  The singlet component, with `L` at
`J` and `R` at `F`, gives the same function up to sign.  Therefore

\[
 \cos(kL)=0,qquad k_n={(n+1/2)\pi\over L},
\]

with no chiral zero mode.  This reproduces the Gate-759 opposite-projector
anchor.

Finally retain (18).  In Minkowski signature the two far complementary
conditions have determinant

\[
 \cos^2(kL)\cos^2{\theta\over2}
 -\sin^2(kL)\sin^2{\theta\over2}
 =\cos\!\left(kL+{\theta\over2}\right)
  \cos\!\left(kL-{\theta\over2}\right).
\tag{30}
\]

The roots are

\[
 kL=(n+1/2)\pi\pm{\theta\over2},
\]

which is the Gate-761 shifted-tower anchor.  Equations (27)--(28), not a
Schur determinant without its caps, must reproduce (30) in code.

## 7. What this resolves and what it does not

This audit resolves the smallest missing action-to-domain step for the
`Q=-1` engine slice:

- Euclidean gamma and singular-value/helicity frame: fixed;
- outward-normal and canonical-momentum signs: fixed;
- high and long far coefficient maps `(A_F,B_F)`: fixed;
- junction kinetic and `lambda_ell/lambda_e` placement: fixed;
- self-adjointness criterion: proved; and
- same/opposite-projector and Wilson-shift anchors: reproduced.

It does not prove that this sign convention is selected by the metric-bundle
geometry.  It also does not implement the determinant, validate a physical
card, prove a gap, fix the neutral Real/eta domain, or earn `ENGINE PASS`.

\[
\boxed{\text{ONE EXPLICIT }Q=-1\text{ DOMAIN MAP: CLOSED; UNIQUE MAP FROM THE
CURRENT IDENTIFIERS: NOT DERIVED}.}
\]
