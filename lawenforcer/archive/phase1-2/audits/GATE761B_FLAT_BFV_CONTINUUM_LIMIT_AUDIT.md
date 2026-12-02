# Gate 761B free-flat BFV continuum-limit audit

Date: 2026-09-01  
Status: **noncanonical fixed-proper-time continuum pass; lattice relative-determinant interchange open**  
Canonical/frozen files changed: none  
Decision code: `761B-FREE-FLAT-K0-REDUCED-NORM-RESOLVENT-AND-HEAT-COMPACTA-PASS__SMALL-T-RELATIVE-LIMIT-OPEN`

## 1. Hard verdict

The representation-resolved flat BFV lattice has a mesh-independent
continuum limit in the strongest form that can presently be proved without
supplying a new regulator theorem.

For the current synthetic Card, whose tangential boundary kinetic matrix is
`K=0`, the following statements pass.

1. The action-derived physical-`Q` transverse finite elements converge in
   norm resolvent to a nonnegative self-adjoint graph operator.
2. The nonzero spectrum of the one-form problem with
   `C=P_W Z P_W` is exactly equal, at every mesh, to a scalar dual problem.
   That dual problem has a definite mesh-independent boundary-layer limit.
   The limit releases precisely `Ran C`, retains `ker C` as a hard
   constraint, and contains no new coefficient.
3. Eigenvalues, spectral projectors away from zero, and heat traces converge
   uniformly for proper time in every compact subset of `(0,infinity)`.
   Since four-momentum only adds `q^2 I`, the heat-trace convergence is
   uniform for all `q>=0` on such a proper-time compactum.
4. The standard ghost block and the paired retained-`B` block converge on the
   same mesh.  Consequently the complete **free flat gauge/BFV heat
   integrand** has a continuum limit at fixed positive proper time.

This is not yet convergence of the lattice determinant.  A finite lattice
cannot approximate an infinite-dimensional heat trace uniformly down to
`t=0`: its heat trace tends to its finite dimension, whereas the continuum
trace grows like `t^{-1/2}`.  In a Wilson-angle *difference* the local terms
should cancel, but a uniform discrete relative small-`t` estimate (or an
equivalent boundary-determinant theorem for the coexact boundary layer) has
not been proved.  Therefore the order of limits

\[
 h\longrightarrow0,
 \qquad \int_0^\infty {dt\over t}
\]

may not yet be interchanged.  The four-momentum Wilson potential remains
unlicensed.

| target | verdict |
|---|---|
| physical-`Q` transverse norm-resolvent limit | **PASS** |
| `C`-deformed coexact positive-spectrum limit | **PASS**, through the exact scalar dual |
| direct one-form norm resolvent including harmonic kernels | **NOT CLAIMED**; the varying one-form Hilbert spaces and residual projections still need an explicit identification |
| eigenvalue convergence with multiplicity | **PASS** |
| heat trace for `t in [tau,T]`, `tau>0` | **PASS**, uniformly in `q>=0` |
| continuum relative heat determinant inside one fixed residual stratum | **WELL-DEFINED TARGET** |
| convergence of finite-lattice determinant to that target | **OPEN at the uniform relative small-`t` step** |
| rank-changing residual BV normalization | **OPEN** |
| non-Abelian background Ward identity | **OPEN** |

## 2. Scope and notation

There are two intervals `e=s,l`, with lengths `L_e`, constant positive
fiber metrics `G_e`, and finite real fibers of dimensions twenty-one and
nineteen.  Put

\[
 \mathcal H= L^2((0,L_s),G_s)\oplus L^2((0,L_l),G_l).
                                                               \tag{1}
\]

At the junction, `j_theta:U->R^40` is the transported common-connection
embedding and `Z_theta>=0` is the action-derived conormal shear.  The long
far trace lies in its declared fifteen-dimensional allowed subspace; the
short far trace is unrestricted.  All Wilson dependence is the already
fixed orthogonal adjoint transport on the long `Spin(5)` fiber.  It commutes
with `G_l`, because the ten `Spin(5)` directions have one common bulk
coefficient and the inert `X` direction is not mixed.

Let

\[
 h=\max(h_s,h_l),\qquad h_e=L_e/N_e,                         \tag{2}
\]

and take shape-regular refinements, so both `h_e` tend to zero and their
ratio stays in a fixed compact subset of `(0,infinity)`.  This is a regulator
condition, not a physical parameter.  No observed datum, Card coefficient,
or continuous matching constant is changed.

## 3. Physical-`Q` transverse continuum form

Diagonalize the fixed-rank shear as

\[
 Z_\theta=R_\theta Z_{+,\theta}R_\theta^T,
 \qquad Z_{+,\theta}>0.                                    \tag{3}
\]

For a junction trace `v`, define the finite boundary form

\[
 \beta_{T,\theta}(v)=
 \inf_{\substack{\eta\in U,\ s\in\mathbb R^{\operatorname{rank}Z}\
                   v=j_\theta\eta-R_\theta s}}
 s^T Z_{+,\theta}^{-1}s,                                   \tag{4}
\]

with value `+infinity` when the trace constraint has no solution.  The
continuum transverse form is

\[
 \mathfrak a_{T,\theta}[f]
 =\sum_{e=s,l}\int_0^{L_e} f_e'(x)^T G_e f_e'(x)\,dx
  +\beta_{T,\theta}(\gamma_Jf),                            \tag{5}
\]

on edgewise `H^1` functions obeying the far trace constraints.  Equation
(4) is just the coordinate-free elimination of the certificate's algebraic
`eta,s` block.  It is a closed nonnegative finite-dimensional boundary form,
so (5) is closed and defines a nonnegative self-adjoint compact-resolvent
operator `A_T(theta)` in (1).

The lattice form is exactly the restriction of (5) to continuous linear
finite elements.  Its apparent zero-mass boundary coordinates merely
represent (4); their Schur elimination neither changes the finite spectrum
nor adds a boundary particle.  Piecewise-linear interpolation preserves all
endpoint trace subspaces, and these spaces are dense in the form domain.
Thus the forms Mosco-converge.  The resolvents are collectively compact by
the graph `H^1 -> L^2` Rellich embedding.  Standard compact-form convergence
then upgrades strong to generalized norm-resolvent convergence:

\[
 \left\|J_h(A_{T,h}(\theta)+1)^{-1}P_h
 -(A_T(\theta)+1)^{-1}\right\|\longrightarrow0 .           \tag{6}
\]

Here `P_h` is the `L^2(G)` projection and `J_h` is the finite-element
inclusion.  The boundary matrices form a compact orthogonally transported
family with fixed positive spectra.  The trace and elliptic constants can
therefore be chosen uniformly in `theta`, including the enhancement angles;
the zero-mode rank jump does not destabilize the shifted resolvent in (6).

## 4. Exact finite coexact duality

Let `D_h` be the unwhitened incidence derivative, `M_0` the zero-form mass,
`M_1` the one-form mass, and `T_J` the first-link trace used in the passing
flat lattice certificate.  Put

\[
 C_\theta=P_{W,\theta}Z_\theta P_{W,\theta},
 \qquad M_{1,C}=M_1+T_J^TC_\theta T_J.                     \tag{7}
\]

The coexact generalized pencil is

\[
 K_{1,h}=M_1D_hM_0^{-1}D_h^TM_1,
 \qquad K_{1,h}a=\lambda M_{1,C}a.                         \tag{8}
\]

For rectangular matrices, `XY` and `YX` have identical nonzero spectra with
algebraic multiplicity.  Applying this identity to (8) proves, exactly at
every mesh,

\[
 \operatorname{spec}_{>0}(K_{1,h},M_{1,C})
 =\operatorname{spec}_{>0}L_{C,h},                         \tag{9}
\]

where

\[
 L_{C,h}=M_0^{-1/2}D_h^TM_1M_{1,C}^{-1}M_1D_hM_0^{-1/2}.
                                                               \tag{10}
\]

This identity is stronger than an empirical spectral match.  It isolates the
only unusual continuum question in one shrinking first-cell block.

## 5. The boundary-layer limit forced by `C`

Write

\[
 G=G_s\oplus G_l,
 \qquad H_h=h_sG_s\oplus h_lG_l.                           \tag{11}
\]

If `eta` is the allowed junction zero-cochain and `v_1` is the value at the
first interior nodes, set `delta_h=v_1-j_theta eta`.  Woodbury reduction of
(10), or direct multiplication of its first-link block, gives the exact
boundary contribution

\[
 \delta_h^TG(C_\theta+H_h)^{-1}G\delta_h.                  \tag{12}
\]

For a positive-semidefinite matrix `C` and positive `H_h->0`, the finite
matrix functionals

\[
 x\mapsto x^T(C+H_h)^{-1}x                              \tag{13}
\]

Gamma-converge to

\[
 \begin{cases}
 x^TC^\dagger x,&x\in\operatorname{Ran}C,\\
 +\infty,&x\notin\operatorname{Ran}C.
 \end{cases}                                               \tag{14}
\]

Indeed, in the orthogonal split `Ran C direct-sum ker C`, the kernel block of
the inverse grows like `H_h^{-1}`, while the range block converges to
`C^{-1}`; the Schur cross terms vanish in the liminf and recovery sequences.

The first cells have vanishing `L^2` volume.  Hence their finite jump may
survive as a boundary datum even though the remaining piecewise-linear
function converges in `L^2`.  Equations (12)-(14) give the limiting boundary
form

\[
 \beta_{C,\theta}(v)=
 \inf_{\substack{\eta\in U\\
      x=G(v-j_\theta\eta)\in\operatorname{Ran}C_\theta}}
 x^TC_\theta^\dagger x.                                   \tag{15}
\]

Thus the continuum trace may be written

\[
 v=j_\theta\eta+G^{-1}R_{C,\theta}y,
 \qquad
 \beta_{C,\theta}=y^TC_{+,\theta}^{-1}y.                  \tag{16}
\]

For the present Card, `rank C_theta=18` at both generic and enhancement
angles.  Equation (16) shows exactly what the lowest-order first-link rule
means in the continuum: it releases eighteen relative trace directions with
the action-fixed pseudoinverse penalty, while the remaining directions stay
hard.  The effect neither disappears nor introduces a fitted boundary mass.

Let `L_C(theta)` be the self-adjoint compact-resolvent operator defined by the
ordinary bulk gradient form plus (15) and the fixed far constraints.  The
finite-matrix convergence (14), one-dimensional trace compactness away from
the shrinking cells, and a recovery sequence with precisely the jump (16)
prove Mosco convergence of (10) to this form.  Collective compactness again
gives

\[
 \left\|J_h(L_{C,h}(\theta)+1)^{-1}P_h
 -(L_C(\theta)+1)^{-1}\right\|\longrightarrow0 .           \tag{17}
\]

This is norm-resolvent convergence of the **reduced scalar dual**.  It is not
presented as literal norm-resolvent convergence of the raw one-form matrices,
whose Hilbert metrics vary with `h` and whose harmonic kernels require a
separate identification.

## 6. Spectra, kernels and heat traces

Norm-resolvent convergence plus compactness gives convergence of every
eigenvalue with multiplicity and of spectral projections separated by a
fixed contour.  A uniform heat-tail bound follows as well.  For the
transverse sector, min-max comparison with the decoupled Neumann graph gives
a Wilson-uniform one-dimensional Weyl lower bound.  For the coexact dual,

\[
 M_1-M_1M_{1,C}^{-1}M_1                                  \tag{18}
\]

has rank at most `rank C=18`.  Finite-rank interlacing therefore bounds its
tail by the bare graph-Laplacian tail after at most eighteen indices.  Hence,
for each `0<tau<T<infinity`, the eigenvalue convergence may be summed:

\[
 \sup_{\theta}\sup_{t\in[\tau,T]}
 \left|\operatorname{Tr}e^{-tA_{T,h}(\theta)}
       -\operatorname{Tr}e^{-tA_T(\theta)}\right|\to0,      \tag{19}
\]

and similarly for the ghost and reduced coexact operators.

The kernels on the two sides of the `XY/YX` duality are not the same.  The
scalar dual carries the stabilizer kernel `h0`, while the one-form problem
carries the harmonic kernel `h1`.  The correct continuum coexact heat trace
is therefore

\[
 H_C(t,\theta)=h^1(\theta)
 +\operatorname{Tr}'e^{-tL_C(\theta)},                    \tag{20}
\]

where the prime removes the `h0(theta)` scalar-dual kernel.  The already
certified ranks are

\[
 (h^0,h^1)=(9,1)\quad\hbox{generically},
 \qquad (12,4)\quad\hbox{at }\theta\in\pi\mathbb Z.       \tag{21}
\]

Equation (20) is why comparing the two unprimed scalar heat traces would show
an apparent constant difference of eight; it is a kernel bookkeeping effect,
not a failed continuum limit.

Four-momentum introduces no new analytic difficulty in this free flat Card:

\[
 A(q)=A(0)+q^2I,
 \qquad
 \operatorname{Tr}e^{-tA(q)}=e^{-tq^2}\operatorname{Tr}e^{-tA(0)}. \tag{22}
\]

The shifted norm-resolvent convergence is locally uniform in `q`; the common
`1/(1+q^2)` resolvent tail promotes it to all `q>=0`.  More directly, (22)
and `e^{-tq^2}<=1` make (19) uniform for every `q>=0`.

Combining the three transverse polarizations, (20), and the ghost gives the
mesh-independent fixed-proper-time limit of

\[
 {3\over2}H_T(t,q,\theta)
 +{1\over2}H_C(t,q,\theta)
 -{1\over2}H_0(t,q,\theta).                               \tag{23}
\]

The retained `B` factor is paired mode by mode with this same positive ghost
spectrum, so it needs no independent heat operator.

## 7. What can and cannot yet be called a determinant

At the continuum level, two Wilson angles in one fixed residual stratum have
the same local heat coefficients.  At the junction their boundary data are
orthogonally conjugate by a rotation commuting with the bulk principal
coefficient; at the far endpoints the data are unchanged.  Heat locality on
a finite interval therefore makes the relative small-`t` expansion vanish
term by term.  On a compact subset of a residual stratum, the primed positive
spectrum also has a uniform large-`t` gap.  Consequently the continuum
relative proper-time expression

\[
 \log {\operatorname{Det}'A(\theta)\over
             \operatorname{Det}'A(\phi)}
 =-\int_0^\infty {dt\over t}
  \left(\operatorname{Tr}'e^{-tA(\theta)}
       -\operatorname{Tr}'e^{-tA(\phi)}\right)             \tag{24}
\]

is a well-defined mesh-independent target for `theta,phi` in that stratum.
For `q>0` the shift removes the infrared zero-mode issue.  Crossing an
enhancement point at `q=0` still requires the missing residual
Haar/collective-coordinate normalization.

What has **not** been proved is

\[
 \lim_{h\to0}\int_0^\infty {dt\over t}\,\Delta H_h(t)
 \stackrel{?}=\int_0^\infty {dt\over t}\,
                    \lim_{h\to0}\Delta H_h(t).             \tag{25}
\]

The fixed-`t` theorem gives no dominator near `t=0`.  Absolute uniformity is
impossible because every finite matrix has a finite heat-trace limit at the
origin.  Relative uniformity may still hold because coherent Wilson transport
cancels all local terms, but it needs one of the following additional proofs:

1. a mesh-uniform off-diagonal/Davies--Gaffney estimate strong enough to show
   that Wilson dependence requires propagation between separated endpoints;
2. an exact discrete Forman/Gel'fand--Yaglom identity for the reduced
   `C` boundary layer, followed by convergence of its boundary transfer
   matrix; or
3. a mesh-uniform relative resolvent trace estimate on a common contour.

That is now the first rigorous regulator obstruction.  It is analytic and
scheme-related, not a missing physical coefficient.

## 8. Reproducible certificate

`GATE761B_FLAT_BFV_CONTINUUM_LIMIT_CERTIFICATE.py` imports the passing common
lattice implementation and independently constructs (15)-(16).  On four
refinements and four Wilson angles (two generic, two enhanced) it checks:

- exact equality of the positive coexact and scalar-dual spectra;
- the rank-eight difference between scalar and one-form residual kernels;
- convergence of the original coexact positive heat trace to the independent
  limiting boundary form;
- nested Ritz monotonicity for the transverse and limiting scalar forms;
- exact `exp(-t q^2)` factorization at `q=0,0.7,3,12`; and
- `2 pi` heat periodicity.

The principal regression margins are

```text
maximum exact coexact/dual spectral error                 3.4924596548080444e-10
maximum exact q-shift factorization error                 7.105427357601002e-15
maximum 2 pi coexact heat periodicity error               4.3085535139653075e-12
maximum transverse nested-Ritz monotonicity violation     0
maximum limit-form nested-Ritz monotonicity violation     0
maximum n=16 coexact/limit positive-heat difference       2.4832956844639043e-02
```

At `t=0.2`, the last difference decreases on the generic `theta=1.37`
sequence as

```text
n=2     2.573232637136478e-01
n=4     1.356154303693700e-01
n=8     5.842344474792149e-02
n=16    2.483295684463904e-02
```

The numerical sequence is a regression witness, not the proof; the proof is
the exact duality (9), finite-dimensional limit (14), and compact-form
argument leading to (17)-(19).

Certificate SHA-256:
`5D72F9ECFDD1018402EF1120E0354D11CF0FF5BCB7901E10833700497C4D15D0`.

## 9. Exact stopping line

The earlier statement "continuum mesh limit not claimed" can now be narrowed
to

\[
 \boxed{
 \begin{gathered}
 \text{free flat }K=0\text{ transverse and reduced coexact continuum: PASS},\\
 \text{spectra and heat traces on fixed positive-}t\text{ compacta: PASS},\\
 \text{uniform }q\ge0\text{ on those compacta: PASS},\\
 \text{lattice relative determinant / }t\downarrow0\text{ interchange: OPEN},\\
 \text{non-Abelian and rank-changing residual completion: OPEN}.
 \end{gathered}}                                            \tag{26}
\]

This is enough to remove the mesh as a physical ambiguity from the free flat
operator at fixed proper time.  It is not yet enough to evaluate the Wilson
potential or to claim Higgs-scale insulation from the fully integrated
determinant.
