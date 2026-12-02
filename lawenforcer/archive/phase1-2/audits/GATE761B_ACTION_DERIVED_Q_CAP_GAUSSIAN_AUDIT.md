# Gate 761B action-derived physical-`Q` cap audit

Date: 2026-09-01  
Status: **noncanonical finite-regulator theorem; augmented-zeta comparison remains conditional**  
Canonical/frozen files changed: none  
Decision code: `761B-ACTION-QCAP-LATTICE-PASS__WENTZELL-ZETA-COMPARISON-CONDITIONAL`

## 1. Decisive result

The physical cap gap identified in the independent review can be closed in an
explicit action-derived lattice regulator.

For a realified bosonic block on every fixed semidefinite rank stratum, at a
nonsingular fixed `q>0` in an invertible transfer chart and with outward
conormals and the normalized hard-constraint measure, the exact finite
Gaussian satisfies

\[
 {\det \mathscr H^{Q_J=0}_{h,\theta}
  \over
  \det \mathscr H^{Q_J=0}_{h,0}}
 =
 {\det F_{Q,h}(\theta)\over\det F_{Q,h}(0)}.                 \tag{1}
\]

Here `h` denotes a regular gauge-covariant finite-element or finite-difference
bulk action, `mathscr H` is the reduced constrained Hessian in independent
coordinates after the Wentzell boundary state and hard constraints are
included, and `F_Q` maps the action-normalized far solution frame to the
physical junction source

\[
 Q_J=\gamma_JA+Z_JE_J.                                     \tag{2}
\]

The absolute identity is

\[
 \boxed{
 \det \mathscr H^{Q_J=0}_{h,\theta}
 =\mathcal C_h\det F_{Q,h}(\theta),
 \qquad
 \mathcal C_h={(-1)^{\dim W_f}\det H_{II,h}\det B_h^\dagger
       \over
       \det_+Z_J\det_+Z_f}.}                               \tag{3}
\]

`H_{II,h}` is the bulk-interior pivot, `B_h` is the junction-to-far
off-diagonal block of the action-derived discrete Dirichlet-to-Neumann
matrix, and `det_+` is the product of positive eigenvalues, with the empty
product equal to one.  The sign is the orientation sign for the declared
column order `(eta,E_W)` and an oriented orthonormal frame `[j,w]`; it cancels
from (1).

There is therefore no **additional** cap coefficient beyond the action data
`Z` and `K`.  All mesh, source-measure and absolute Gaussian normalization
resides in `mathcal C_h`.  In an exactly gauge-covariant discretization where
the Wilson line is moved into determinant-one coherent boundary transport,
the ranks and positive eigenvalues of `Z`, the bulk action, and the frame
orientation are unchanged, so `mathcal C_h` is independent of the Wilson
angle.

Conditional on convergence of the finite-element Dirichlet-to-Neumann maps
and the angle-independent normalization just stated, (1) has the pointwise
fixed-`q` action-defined relative continuum limit

\[
 {\Det_{\rm lat}\mathbb A^{Q_J=0}_{\theta}(q)
  \over
  \Det_{\rm lat}\mathbb A^{Q_J=0}_{0}(q)}
 =
 {\det F_Q(q,\theta)\over\det F_Q(q,0)}.                    \tag{4}
\]

This is an exact finite-regulator pass and a conditional pointwise continuum
statement.  It is not a uniform `q` bound and does not justify interchanging
the mesh limit with the Wilson-potential momentum integral.  Equality of (4)
with an independently normalized **augmented Wentzell zeta determinant** is
not promoted to a theorem here.  Standard Forman/Gel'fand--Yaglom results
cover regular matrix Sturm--Liouville systems and general fixed linear
boundary conditions, but eliminating a nonzero `K` from the augmented
operator makes the boundary condition depend on the spectral parameter.  A
Wentzell-specific zeta comparison or the corresponding common-cut contour
asymptotic remains required if the programme insists on that separate
regularization rather than using (4).

| target | verdict |
|---|---|
| action-derived reduced finite Gaussian with Wentzell state | **PASS** on a fixed nonsingular stability chamber |
| outward-conormal orientation | **PASS** |
| semidefinite `Z` constraints and their measure | **PASS** on every fixed rank stratum in the realified finite block |
| exact relative physical-`Q` cap | **PASS** in the lattice regulator |
| pointwise relative continuum lattice limit | **CONDITIONAL** on DtN convergence and exact angle-independent normalization; numerically demonstrated for the declared two-channel interval |
| absolute cap normalization | **scheme dependent; explicitly isolated in `mathcal C_h`** |
| equality with ordinary matrix Sturm--Liouville zeta determinant when `K=0` | **covered conditionally by standard Forman/GY theory** under its regularity, self-adjointness, invertibility and common-normalization hypotheses |
| equality with the augmented `K!=0` Wentzell zeta determinant | **CONDITIONAL / not claimed** |
| common regulator across the complete gauge, ghost and fermion Card | **NOT EVALUATED** |

## 2. The action and the outward conormals

Let a regular bulk discretization have nodal field vector `f`.  Split its
variables into the junction trace `f_J`, interior variables `f_I`, and the far
trace `f_f`.  Eliminating `f_I` by an exact Schur complement gives

\[
 S^{\rm os}_{h,\rm bulk}
 ={1\over2}
 \binom{f_J}{f_f}^{\!\dagger}
 \begin{pmatrix}A_h&-B_h\\-B_h^\dagger&D_h\end{pmatrix}
 \binom{f_J}{f_f}.                                         \tag{5}
\]

The conormals are defined by variation of the action at the two endpoints:

\[
 E_J=A_hf_J-B_hf_f,
 \qquad
 E_f=D_hf_f-B_h^\dagger f_J.                               \tag{6}
\]

They are both **outward**.  In an interval coordinate increasing from the
junction to the far end, (6) tends to `E_J=-partial_5 f(0)` and
`E_f=+partial_5 f(L)`.  This corrects the earlier numerical test, which used
the same coordinate derivative at both endpoints.

Write each positive-semidefinite normal coefficient in an orthonormal
range/kernel frame,

\[
 Z_v=R_vZ_{v,+}R_v^\dagger,
 \qquad Z_{v,+}>0,
 \qquad N_vN_v^\dagger=I-R_vR_v^\dagger.                   \tag{7}
\]

At the junction, hold the full physical source `x=Q_J` fixed and impose the
kernel constraint by the independent coordinate `s_J`:

\[
 f_J=x-R_Js_J.                                               \tag{8}
\]

At the far boundary let `j:U_f->V_f` be the isometric allowed-connection
embedding and use the boundary state `eta` and range coordinate `s_f`:

\[
 f_f=j\eta-R_fs_f.                                          \tag{9}
\]

The complete reduced boundary action is

\[
 S_{h,\partial}(x;s_J,\eta,s_f)
 =S^{\rm os}_{h,\rm bulk}(f_J,f_f)
 +{1\over2}s_J^\dagger Z_{J,+}^{-1}s_J
 +{1\over2}s_f^\dagger Z_{f,+}^{-1}s_f
 +{q^2\over2}\eta^\dagger K_f\eta .                       \tag{10}
\]

No inverse is taken on a kernel of `Z` or `K`.  Varying (10) gives

\[
 s_J=Z_{J,+}R_J^\dagger E_J,
 \qquad x=f_J+Z_JE_J,                                      \tag{11}
\]

and at the far end

\[
 s_f=Z_{f,+}R_f^\dagger E_f,
 \qquad Q_f=f_f+Z_fE_f=j\eta,
 \qquad j^\dagger E_f+q^2K_f\eta=0.                       \tag{12}
\]

Thus both the shifted physical source and the far Wentzell equations follow
from one quadratic action.  They are not imposed afterward as unrelated
matching rules.

## 3. The constraint measure

Use flat Lebesgue measure in the orthonormal independent coordinates

\[
 d\mu_h=\prod_I df_I\;ds_J\;d\eta\;ds_f.                   \tag{13}
\]

This is also the measure obtained by a normalized hard-constraint limit.  At
the far end the ambient constraint is

\[
 \mathcal A(f_f,\eta)=N_f^\dagger(j\eta-f_f)=0,             \tag{14}
\]

and its parametrization is

\[
 \mathcal L(\eta,s_f)=(j\eta-R_fs_f,\eta).                 \tag{15}
\]

The coarea Jacobians cancel exactly:

\[
 \det(\mathcal L^\dagger\mathcal L)
 =\det(\mathcal A\mathcal A^\dagger).                      \tag{16}
\]

Indeed, the left side reduces to
`det(I+j^dagger N_f N_f^dagger j)` and the right side to
`det(I+N_f^dagger j j^dagger N_f)`; equality is Sylvester's determinant
identity.  Therefore

\[
 \delta(\mathcal A)\,df_f\,d\eta=d\eta\,ds_f.              \tag{17}
\]

The junction version is immediate because `R_J` is isometric.  Multiplying
(13) by fixed positive-range metric factors is another admissible absolute
measure convention, but it changes only `mathcal C_h`.  Coherent unitary Wilson
transport preserves all such factors.

## 4. Exact determinant theorem

Choose an oriented orthonormal complement `w` so `[j,w]` is oriented.  The
far equations (12) have the action-normalized frame

\[
 \binom{Q_f}{E_f}
 =
 \begin{pmatrix}
 j&0\\-jq^2K_f&w
 \end{pmatrix}
 \binom{\eta}{\epsilon}.                                   \tag{18}
\]

Put `f_f=Q_f-Z_fE_f` and solve the second equation in (6):

\[
 f_J=(B_h^\dagger)^{-1}(D_hf_f-E_f),
 \qquad E_J=A_hf_J-B_hf_f.                                 \tag{19}
\]

The physical cap matrix is then defined, with no orientation ambiguity, by

\[
 F_{Q,h}:\binom{\eta}{\epsilon}\longmapsto
 f_J+Z_JE_J.                                                 \tag{20}
\]

For invertible `Z_J,Z_f`, use variables `y=(f_J,f_f,eta)`.  In the
homogeneous fixed-source determinant set the prescribed source to zero and
write `x_out=Q_J` for its residual.  If `H_y` is the Hessian of (10), its
gradient components can be row-reduced to

\[
 g_J=Z_J^{-1}x_{\rm out},
 \qquad g_f=Z_f^{-1}r,
 \qquad g_\eta=s-j^\dagger Z_f^{-1}r,                       \tag{21}
\]

where

\[
 r=Q_f-j\eta,
 \qquad s=j^\dagger E_f+q^2K_f\eta.                        \tag{22}
\]

Next change columns from `y` to `(eta,epsilon,r,s)`.  Equations (18)--(19)
give the inverse map explicitly.  Its oriented Jacobian is

\[
 \det {\partial(f_J,f_f,\eta)
       \over\partial(\eta,\epsilon,r,s)}
 ={(-1)^{\dim W_f}\over\det B_h^\dagger}.                  \tag{23}
\]

In these columns the map `(x_out,r,s)` is block upper triangular with diagonal
blocks `(F_{Q,h},I,I)`.  Taking determinants of (21)--(23) proves

\[
 \det H_y
 ={(-1)^{\dim W_f}\det B_h^\dagger
   \over\det Z_J\det Z_f}\det F_{Q,h}.                     \tag{24}
\]

For semidefinite `Z`, replace it temporarily by
`Z+epsilon N N^dagger`, apply (24), and take the normalized stiff-Gaussian
limit.  If `k_v=dim ker Z_v`, then

\[
 \det Z_{v,\epsilon}=\epsilon^{k_v}\det{}_+Z_v,
 \qquad
 \epsilon^{k_J+k_f}\det H_\epsilon\longrightarrow
 \det H_{\rm red}.                                          \tag{24a}
\]

The normalized hard Gaussian is

\[
 (2\pi\epsilon)^{-k/2}
 \exp\!\left[-{\|\mathcal A z\|^2\over2\epsilon}\right],    \tag{24b}
\]

so the same powers cancel in the measure.  Equations (16)--(17) show that no
hidden incidence-angle Jacobian remains.  The result is (24) with `det`
replaced by `det_+` and with the reduced Hessian of (10).  This establishes
each fixed semidefinite rank stratum; it makes no continuity claim across a
rank jump.

Finally, undoing the interior Schur complement multiplies (24) by
`det H_{II,h}`, proving (3).  Dividing the theorem at `theta` by the same
theorem at zero proves (1).  For a positive real bosonic Gaussian, or after a
single determinant phase/branch has been specified throughout the stability
chamber, the corresponding partition-function ratio is

\[
 {Z_h(\theta)\over Z_h(0)}
 =\left[{\det F_{Q,h}(\theta)\over\det F_{Q,h}(0)}\right]^{-1/2}. \tag{25}
\]

## 5. Continuum statement and exact stopping line

For a regular matrix Sturm--Liouville block, assume a consistent stable,
gauge-covariant finite-element scheme has convergent endpoint
Dirichlet-to-Neumann maps:

\[
 (A_h,B_h,D_h)\longrightarrow(A,B,D).                       \tag{26}
\]

Equations (18)--(20) use only finite matrix products in the open chart
`det B_h!=0`.  Hence `F_{Q,h}->F_Q` pointwise at fixed positive `q` (and
uniformly only on compact families for which the assumed DtN convergence and
chart margin are uniform).  Taking the ratio in (1) before taking `h->0`
removes `mathcal C_h` and gives (4) under those hypotheses.  Singular transfer
charts and a chart-free continuum determinant are not proved by this
certificate.

This discrete-to-boundary reduction is the mechanism proved in Forman's
finite-difference determinant theorem, which relates difference-operator
determinants directly to finite boundary data:
[Forman, *Determinants, finite-difference operators and boundary value
problems*](https://doi.org/10.1007/BF02097240).  Matrix Sturm--Liouville zeta
determinants with arbitrary fixed linear self-adjoint boundary conditions are
covered by [Kirsten and McKane](https://arxiv.org/abs/math-ph/0403050), and a
discrete/continuous generalized Gel'fand--Yaglom treatment with Lagrangian
boundary conditions is given by [Shea](https://arxiv.org/abs/2011.02996).

Under their regularity, self-adjointness, invertibility and common-
normalization hypotheses, those references justify the standard `K=0` zeta
identification.  They are
not silently cited as a theorem for the eliminated `K!=0` spectral-parameter
boundary pencil.  The exact stopping line is therefore

\[
 \boxed{
 \begin{gathered}
 \text{physical fixed-}Q\text{ cap in the action-derived lattice regulator:
 PASS},\\
 \text{its pointwise continuum lattice limit: CONDITIONAL},\\
 \text{independent augmented-Wentzell zeta equality: CONDITIONAL}.
 \end{gathered}}                                             \tag{27}
\]

This is sufficient to use the cap in a Wilson potential only if the complete
gauge, ghost and fermion calculation adopts the same action-derived regulator
and subtraction.  It does not by itself supply that common full-Card
regulator.

## 6. Reproducible certificate

`GATE761B_ACTION_DERIVED_Q_CAP_GAUSSIAN_CERTIFICATE.py` checks:

- 36 exact `Fraction`-arithmetic Hessian/cap/Jacobian identities;
- all nine pairs `rank Z_J,rank Z_f in {0,1,2}` for the declared
  two-channel block;
- four rational determinant-one Wilson rotations per rank pair;
- 36 exact relative-`theta` determinant identities;
- 36 exact coarea/constraint-measure Gram identities;
- 24 witnesses that the old same-coordinate-derivative near sign gives a
  different cap;
- the exact finite Gaussian/cap ratio on six successively refined linear
  finite-element meshes; and
- numerical convergence of that ratio to the analytic continuum
  Dirichlet-to-Neumann result for the declared two-channel interval.

The run exits zero.  Its principal margins are

```text
maximum finite-mesh Gaussian/cap identity error  8.881784197001252e-16
continuum ratio                                  1.0463035221297619
128-element ratio                                1.0463047226889963
128-element continuum error                      1.2005592344710436e-06
```

Script SHA-256:
`8187DF46CAF03584F74CD57E131143838085C9ADF6B92A7D71951C41686336D5`.
