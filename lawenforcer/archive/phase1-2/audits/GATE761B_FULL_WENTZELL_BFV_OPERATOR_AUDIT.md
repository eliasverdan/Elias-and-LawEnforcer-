# Gate 761B full Wentzell--BFV gauge-operator audit

Date: 2026-09-01  
Status: **noncanonical decisive partial completion**  
Canonical/frozen files changed: none  
Decision code: `761B-B2B3-LOCAL-ABELIAN-SYMBOL-PASS__FULL-CARD-NOT-EVALUABLE`

## 1. Hard verdict

The Route-H gauge problem can be advanced beyond its previous principal
coexact calculation.  On a flat background, at `xi=1`, the nonzero-mode free
two-edge field content

```text
three four-dimensionally transverse A_mu components
+ four-dimensional-longitudinal/A_5 sector
+ ghost and antighost
+ Nakanishi--Lautrup B
```

can be organized into one local free-Abelian Wentzell--BFV operator template
after the auxiliary sector is treated by the frozen Gate-695 paired
pushforward.  This is not yet the complete global operator.  The normal
matrix `Z` and tangential matrix `K` are the already serialized Card
coefficients.  No new field coefficient and no independent electroweak
scalar is introduced.

The result splits sharply:

| target | verdict |
|---|---|
| common Route-H domain | **PASS**, with `U/W` conventions identical to the B1 uniqueness audit |
| canonical, rather than naive `Q`-Lorenz, gauge-fixing pullback | **PASS** |
| transverse bulk-plus-boundary operator with `K` and `Z` | **PASS** at the free/background-flat level |
| self-adjointness and nonnegativity | **PASS** for the local regular-graph template on the Wilson-angle-independent health cone `K>=0`, `Z>=0` in the declared sign convention |
| pointwise Wentzell complementing-symbol injectivity | **PASS** on that cone; appropriately separated negative `K` and `Z` channels give explicit forbidden decaying roots |
| abstract fixed-stratum `L2` sectorial estimate | **PASS in the later uniform-resolvent audit**; mixed-Sobolev parameter regularity remains open |
| exact/ghost cancellation and physical coexact factor | **PASS** |
| chart-free cap/DtN identity and chart-pole removal | **PASS algebraically** in the chosen simple-cap normalization |
| physical source normalization for general Wentzell/Wilson-rotated caps | **PASS in the later action-derived finite lattice regulator**; augmented zeta and uniform `q` control remain open |
| representative bare two-edge zero-mode rank check | **PASS** |
| q=0 kernel/stabilizer and finite paired ledger | **PASS in the later cochain certificate**; scalar residual-BV/Haar and collective-coordinate pushforward remains open |
| frozen nonzero-mode `B=i b` paired pushforward | **PASS at a common finite spectral cutoff** |
| `B`-eliminated Wentzell graph branch | **CONDITIONAL** on the exact-mode spectral pairing |
| literal continuum retained-`B` mixed-order determinant | **NOT EVALUATED** |
| all Card representations and Wilson-rotated transverse matrices | **SUCCESSOR TEMPLATE CONSTRUCTED** with the later explicit no-fit sidecar; frozen opaque Card remains non-strict and the representation-resolved quartet/common regulator remains open |
| non-Abelian quantum Ward/anomaly statement | **NOT EVALUATED** |

Thus B2 and B3 have a genuine free Abelian nonzero-mode partial pass, not a
full Card-A pass.  Gate 761 remains closed.

## 2. Common vertex notation

At a vertex `v`, let `V_v` be the conormal-normalized space of all incident
edge traces.  The allowed common connection lies in a subspace `U_v`, with
isometric embedding

\[
 j_v:U_v\longrightarrow V_v,
 \qquad W_v=(j_vU_v)^\perp .                                  \tag{1}
\]

For the shared two-edge Standard-Model generator, `dim V=2`, `dim U=1`, and
`W=U^perp` is the relative line.  At an unbroken degree-one endpoint `U=V`;
at a broken Dirichlet endpoint `U=0`.  Positive bulk kinetic weights and
outward orientations are included in the conormal `E`.

The Route-H scalar domains are

\[
 \gamma c,\gamma\bar c\in U,\quad
 \partial_\nu c,\partial_\nu\bar c\in W,
 \qquad
 \gamma A_5\in W,\quad \partial_\nu A_5\in U .              \tag{2}
\]

This is the same Kirchhoff/anti-Kirchhoff pair conditionally selected by
`GATE761B_GRAPH_HODGE_UNIQUENESS_AUDIT.md`.  No Robin map is added.

Let `Z_v=Z_v^dagger` be the normal-field-strength matrix on `V_v` and let
`K_v=K_v^dagger` be the tangential boundary kinetic matrix on `U_v`.  The
physical shifted connection is

\[
 Q_v=\gamma_v A+Z_vE_v.                                      \tag{3}
\]

Junction matter and tangential field strengths use `Q`.  Gauge fixing does
not result from the naive replacement `A -> Q` in the Lorenz functional; it
is the canonical pullback described in section 5.

## 3. Full transverse Wentzell operator

### 3.1 Domain and operator

At fixed Euclidean four-momentum `q`, first suppose `K_v>0` on `U_v` and
introduce the boundary connection state `eta_v`.  It is constrained by

\[
 \gamma_v A+Z_vE_v=j_v\eta_v .                               \tag{4}
\]

It is not a new particle: it is the shifted trace of the same bulk
connection.  The Hilbert space and operator are

\[
 \begin{split}
 {\cal H}_{T,K}&=L^2(X)\oplus\bigoplus_v(U_v,K_v),\\
 {\mathbb L}_{T,q}(A,\eta)_\text{bulk}
   &=(-D_5^2+q^2)A,\\
 {\mathbb L}_{T,q}(A,\eta)_v
   &=q^2\eta_v+K_v^{-1}j_v^\dagger E_v .                     \tag{5}
 \end{split}
\]

Consequently its eigenvalue equation is the parameter-independent bulk
domain (4) together with

\[
 j_v^\dagger E_v+(q^2-\lambda)K_v\eta_v=0 .                 \tag{6}
\]

For semidefinite `K`, write `U=Ran K direct-sum ker K`.  Only `eta_R` in
`Ran K` is a Hilbert-space boundary component.  The kernel component is
algebraic, and (6) imposes

\[
 P_{\ker K}j^\dagger E=0 .                                   \tag{7}
\]

At `K=0`, no boundary Hilbert-space component remains; (4),(7) reduce to the
ordinary sheared graph relation `Q in jU`, `j^dagger E=0`.  Thus the frozen
synthetic Card, whose tangential entries vanish, is included without taking
an inverse of zero.

The same equations apply at far caps.  `U=V` gives an unbroken Wentzell cap;
`U=0` gives the shifted broken condition `gamma A+ZE=0`.  A Wilson angle may
rotate a far projector by a unitary representation matrix.  This preserves
the local self-adjointness and positivity statements but has not yet been
assembled for every Card representation.

### 3.2 Self-adjointness

For two fields in the domain, the bulk Green form is

\[
 \langle\gamma A,E_{\widetilde A}\rangle
 -\langle E_A,\gamma\widetilde A\rangle .                    \tag{8}
\]

Substituting (4), the terms containing `Z` cancel because `Z=Z^dagger`.  The
remaining two terms cancel the Green form of the boundary component
`K^{-1}j^dagger E` in (5).  The relation has maximal rank at every regular
finite-graph vertex.  It therefore defines the self-adjoint augmented
Wentzell realization, with the semidefinite case understood by the
range/kernel split above.

This also gives a closed-form presentation on the positive range of `Z`:

\[
 \langle E,ZE\rangle
 =\langle j\eta-\gamma A,Z^+(j\eta-\gamma A)\rangle,
 \qquad P_{\ker Z}(j\eta-\gamma A)=0 .                       \tag{9}
\]

Only ordinary `H^1` traces occur on the right.  Hence this is not the
undefined insertion of a squared normal derivative into an old `H^1` form;
it is a new, named self-adjoint extension.

### 3.3 Positivity

For an operator-domain field, integration by parts and (4)-(6) at
`lambda=0` give the exact Rayleigh identity

\[
 \begin{split}
 \langle(A,\eta),{\mathbb L}_{T,q}(A,\eta)\rangle
  ={}&\int_X\bigl(|D_5A|^2+q^2|A|^2\bigr)\\
    &+\sum_v\langle E_v,Z_vE_v\rangle
     +q^2\sum_v\langle\eta_v,K_v\eta_v\rangle .             \tag{10}
 \end{split}
\]

Therefore

\[
 \boxed{Z_v\succeq0,\quad K_v\succeq0\quad\hbox{for every active vertex}}
                                                                    \tag{11}
\]

is a sufficient, Wilson-angle-independent cone for nonnegativity.  It is a
health condition, chosen before a Higgs minimum, not a fit.  The maximal
Wilsonian Card permits more general finite-cutoff charts; (11) does not prove
those charts healthy.

### 3.4 Pointwise complementing-symbol injectivity

For a decaying collar mode with

\[
 \kappa=(q^2-\lambda)^{1/2},\qquad \operatorname{Re}\kappa>0,
\]

write its bulk amplitude as `a`.  The augmented boundary symbol is

\[
 \begin{pmatrix}
  I+\kappa Z&-j\\
  \kappa j^\dagger&\kappa^2K
 \end{pmatrix}
 \binom{a}{\eta}=0 .                                         \tag{12}
\]

If a kernel existed, the two rows would imply

\[
 \|a\|^2+\kappa\langle a,Za\rangle
 +\overline\kappa\langle\eta,K\eta\rangle=0 .              \tag{13}
\]

Taking the real part contradicts `Re kappa>0` on (11), unless `a=eta=0`.
Thus the frozen local complementing symbol is pointwise injective throughout
the standard cut sector.  This does not establish the uniform estimates in
mixed boundary weights, large `(q,lambda)` scaling, vertex corners and the
common sectorial resolvent region required for a full parameter-ellipticity
theorem.  Those estimates remain `NOT EVALUATED`.

The negative-direction witnesses belong to different channels.  In
a shifted-Dirichlet channel `U=0` (equivalently an isolated relative `W`
channel), `z<0` gives `1+kappa z=0` and the forbidden root
`kappa=-1/z>0`.  In an unbroken scalar channel `U=V`, `Z=0`, a negative
tangential coefficient gives `det B=kappa(1+kappa k)` and the root
`kappa=-1/k>0`.  A negative-`Z` witness would be invalid in that same
unbroken `K=0` channel, whose augmented determinant is simply `kappa`.  The
PSD cone is sharp in these scalar subchannels and a clean sufficient cone in
a general coupled block.

When `K=0`, the symbol first forces `a in W`; only
`C=P_WZP_W|_W` survives, reproducing the earlier exact condition `C>=0`.
Nonzero tangential kinetics allow all of `Z` to become distinguishable, as
anticipated by the canonical-shear quotient audit.

## 4. Transverse transfer and the algebraic cap identity

Let `mathsf F(lambda)` and `mathsf E(lambda)` be the junction trace and
conormal matrices of a basis already satisfying a chosen, normalized far-cap
relation.  The corresponding chart-free transverse characteristic is

\[
 \rho_T^{\rm cf}=\det
 \begin{pmatrix}
  W^\dagger(\mathsf F+Z\mathsf E)\\
  U^\dagger\mathsf E+(q^2-\lambda)K\,
  U^\dagger(\mathsf F+Z\mathsf E)
 \end{pmatrix}.                                               \tag{14}
\]

The products in the second row are ordered as displayed.  When `mathsf F` is
invertible, put `D=mathsf E mathsf F^{-1}`.  Then

\[
 \rho_T^{\rm cf}
 =\det\mathsf F\;\det
 \begin{pmatrix}
  W^\dagger(I+ZD)\\
  U^\dagger D+(q^2-\lambda)K\,U^\dagger(I+ZD)
 \end{pmatrix}.                                               \tag{15}
\]

The first factor is the algebraic fixed-source edge **cap** in this chosen
basis normalization.  Equation (14), not the DtN expression alone, continues
through every zero of `det mathsf F`, so a DtN chart pole is not counted as a
physical pole.  This identity by itself does not determine the physical
Gaussian source normalization or measure for a general augmented Wentzell far
cap; `GATE761B_ACTION_DERIVED_Q_CAP_GAUSSIAN_AUDIT.md` subsequently supplies
that normalization in a fixed finite lattice regulator.

For nonseparated Wilson-rotated far conditions, one should retain the full
edge transfer matrix and all far boundary-state columns in one global
matching matrix and derive its source normalization from the same quadratic
form.  That is the defined next implementation step; silently dropping its
determinant is forbidden.

## 5. Canonically pulled-back scalar quartet

Let `sigma` be the four-longitudinal component and `a=A_5`, with

\[
 h=\sigma'-qa,\qquad g=a'-q\sigma .                           \tag{16}
\]

The correct pulled-back Route-H plane is

\[
 \sigma+Zh\in U,\quad h\in W,
 \qquad a\in W,\quad g\in U .                                \tag{17}
\]

It is Lagrangian.  Replacing `g` by a Lorenz functional built naively from
`Q=sigma+Zh` is not equivalent and is non-Lagrangian for generic compressed
`Z`; no such replacement is made here.  The tangential `K F_{mu nu}(Q)^2`
term vanishes on a four-longitudinal mode, so `K` does not alter (17).

For a ghost eigenfunction `chi` in the Kirchhoff domain,

\[
 (\sigma,a)=(q\chi,\chi'),\qquad h=0,\quad g=-\lambda\chi .  \tag{18}
\]

Thus every nonzero exact mode obeys (17), is untouched by `Z`, and is
isospectral with the ghost.  A coexact potential `phi` gives

\[
 (\sigma,a)=(\phi',q\phi),\qquad g=0,\quad h=-\lambda\phi,
\]

and the remaining physical pencil is

\[
 P_U\phi=0,
 \qquad P_W\phi'-\lambda C\phi=0,
 \qquad C=P_WZP_W|_W .                                      \tag{19}
\]

On `C>=0`, this is the positive augmented coexact operator already derived
in the Route-H audit.  It is retained in the determinant; BRST does not
cancel it.

For simple Neumann far caps, the ghost basis has

\[
 \mathsf F_N=\operatorname{diag}\cosh(\kappa\ell_e),\qquad
 \mathsf E_N=\operatorname{diag}\kappa\sinh(\kappa\ell_e).
\]

For the Hodge-dual Dirichlet caps,

\[
 \mathsf F_D=\operatorname{diag}{\sinh(\kappa\ell_e)\over\kappa},
 \qquad \mathsf E_D=\operatorname{diag}\cosh(\kappa\ell_e).
\]

On the two-edge tree and at `C=0`, their chart-free characteristics obey

\[
 \boxed{\rho_{\rm gh}(\kappa)=-\kappa^2\rho_{\rm coex,0}(\kappa).} \tag{20}
\]

The factor `kappa^2` is the connected Kirchhoff zero-mode difference.  It is
not an omitted cap.

## 6. Frozen `B=i b` contour and paired pushforward

Use the bulk gauge-fixing fermion

\[
 \Psi_\xi=\int\bar c\bigl(G(A)+{\xi\over2}B\bigr),
 \qquad G(A)=D_A^\dagger A,                                  \tag{21}
\]

on the common smooth graph core.  The boundary plane is (17).  The frozen
Gate-695 real retained Hessian, including its measure scale `mu_B`, is

\[
 \mathbb H^R_{A,\xi,\mu_B}
 =\begin{pmatrix}
 K_A&\mu_Bd_A\\
 \mu_Bd_A^\dagger&-\xi\mu_B^2
 \end{pmatrix}.                                               \tag{22}
\]

Its Schur complement with respect to the negative lower block is
`K_A+xi^{-1}d_A d_A^dagger`, with the **plus** gauge-fixing sign.  The
infinitely many auxiliary directions use the one frozen rotation `B=i b`.
For `P_0 phi=lambda phi`, `lambda>0`, the convergent-contour block and its
unit-determinant congruence are

\[
 H^W_{\lambda,\xi,\mu_B}
 =\begin{pmatrix}
 0&i\mu_B\sqrt\lambda\\
 i\mu_B\sqrt\lambda&\xi\mu_B^2
 \end{pmatrix},
 \qquad
 S^TH^WS=\operatorname{diag}(\lambda/\xi,\xi\mu_B^2),       \tag{23}
\]

so `det H^W=mu_B^2 lambda`.  The frozen measure is

\[
 d\mu_B(b)=\mu_B{db\over\sqrt{2\pi}},                       \tag{24}
\]

not an `xi`-dependent normalization.  At a common finite positive-mode
cutoff, the longitudinal--`B` block and its complex ghost give

\[
 \mu_B(\mu_B^2\lambda)^{-1/2}\lambda=\lambda^{1/2},           \tag{25}
\]

independent of `xi` and `mu_B`.  This is the origin of the final
`[det' L_gh]^{+1/2}` factor below.  Separately continuing an order-zero `B`
determinant, or inserting an `xi`-dependent `B` measure to cancel it, would
violate the frozen prescription.

The certificate verifies (23)-(25) mode by mode.  It does **not** transfer
Gate 695's compact-benchmark retained-`B` mixed-domain theorem automatically
to the new Wentzell graph.  Although the exact Route-H modes have the ghost
spectrum and the finite paired algebra passes, closedness, compact resolvent,
paired continuation and the residual-BV normalization on every
Wilson-rotated graph stratum remain `NOT EVALUATED`.  The exact
`B`-eliminated graph branch is therefore conditional rather than a completed
measure theorem.

## 7. Conditional nonresidual determinant factorization

At nonzero four-momentum there are three four-transverse real components.
The scalar Hessian decomposes into one exact and one coexact sector.  Since
`L_exact` and `L_gh` have identical nonzero spectra, the free Route-H quartet
partition function is

\[
 \boxed{
 {\cal Z}'_{\rm gauge,nonres}(q,\theta)
 =
  [\det'{\mathbb L}_T]^{-3/2}
  [\det'{\mathbb L}_{\rm coex,C}]^{-1/2}
  [\det' L_{\rm gh}]^{+1/2}.}                                \tag{26}
\]

Equivalently,

\[
 \Gamma'_{\rm gauge,nonres}
 ={3\over2}\log\det'{\mathbb L}_T
 +{1\over2}\log\det'{\mathbb L}_{\rm coex,C}
 -{1\over2}\log\det' L_{\rm gh}.                            \tag{27}
\]

For the simple normalized cap models evaluated here, every determinant in
(26)-(27) includes its algebraic fixed-source factor through a chart-free
matching matrix.  The later action-derived cap theorem supplies the finite-
lattice source normalization, but not an augmented-zeta or uniform-`q`
theorem.  For a broken
one-edge relative complex, the
previous exact `longitudinal/A_5 = ghost^2` characteristic identity makes the
last two factors cancel, leaving the usual transverse `-3/2` weight.  At
`C=0`, the positive Kirchhoff and anti-Kirchhoff spectra cancel after the
representative zero-mode factor (20) is treated separately.

Equation (26) is an operator factorization, not yet a numerical functional
determinant.  A common Wilson-angle regulator and subtraction are still
required.  The complete partition function also carries a residual factor
`mathfrak N_res`; it is not determined in this audit.

## 8. Representative zero-mode check; global ledger open

The prime in (26) is defined on the nonresidual sector.  The calculation here
establishes only the following representative facts, not a global priming
theorem.

1. In the bare connected two-edge Neumann/Dirichlet model at `q=0`, the
   Kirchhoff ghost matching matrix has one constant kernel.
2. The two-edge tree has first Betti number zero, so the shared
   bare anti-Kirchhoff coexact model has no harmonic one-form.  The toy rank
   check is `rank ghost=1`, `rank coexact=2` at `q=0`.
3. For `q>0`, the constant-in-the-fifth-direction ghost maps to the ordinary
   four-dimensional exact gauge mode and participates in the cancellation.
4. The expected constant `A_5` mode in a broken `NN` long-edge sector is the
   Wilson-Higgs collective coordinate, not a ghost.  Its actual multiplicity
   and transport must be checked after the Wilson-rotated cap assembly.
5. Equation (10) constrains transverse kernels on the PSD cone, but it does
   not classify kernels across every rotated projector, augmented boundary
   state or representation block.

The complete residual quartet, stabilizer dimensions, orbit measure and
continuous transport of primes over the Wilson loop have not been assembled.
Accordingly the global zero-mode/residual-BV ledger is `NOT EVALUATED`.

## 9. Reproducible certificate

`GATE761B_FULL_WENTZELL_BFV_CERTIFICATE.py` checks:

- 64 complex-momentum cap/DtN identities;
- 256 positive-semidefinite augmented boundary symbols;
- explicit negative-`K` and correctly separated shifted-Dirichlet
  negative-`Z` decaying roots;
- the representative Kirchhoff/anti-Kirchhoff cap and zero-mode identity;
- a nonzero-`C` coexact cap identity;
- the frozen Gate-695 `B=i b`, `mu_B db/sqrt(2 pi)` nonzero-mode paired
  pushforward; and
- 500-point positive-`q` transverse health scans for the frozen Card's octet
  and weak junction blocks.

The run exits zero.  Its main numerical margins are:

```text
maximum transverse cap identity error       2.2249592942289696e-15
minimum sampled PSD-symbol singular value   1.4305606701355394e-01
maximum scalar cap identity error            6.4047456679787536e-15
nonzero-C coexact cap identity error         3.3766115072321297e-16
B-contour congruence error                     7.105427357601002e-15
B-block determinant error                     1.7763568394002505e-15
B paired-quartet factor error                  4.440892098500626e-16
octet reduced matching minimum, q>0           6.249999979932291e-09
weak reduced matching minimum, q>0            6.249999979697918e-09
```

The last two minima occur at the lower endpoint `q=1e-4` and tend toward the
expected common gauge zero at `q=0`; they are not global gap certificates.
No coefficient was changed.  This older certificate did not scan the neutral
block because its coordinate package had not yet been declared and the
broken charged/coset blocks require their representation-specific far
projectors.  The later no-fit standard-trace sidecar closes the successor
coordinate convention, and the neutral fermion zero problem is handled by a
separate interval engine rather than retrofitted into this gauge certificate.

Script SHA-256:
`B2A76AD751DA20BF4203FA592064D316DEF15D83FCE8305E815BE32DBE81493E`.

## 10. Exact stopping line

This audit supplies a local free-Abelian transverse Wentzell operator template
and the nonzero Hodge/BFV algebra inside the Route-H successor and PSD health
cone.  Later audits add an abstract fixed-stratum `L2` sectorial estimate, the
action-to-shear conversion, a graph-oriented transverse Card template and an
exact action-derived finite-lattice `Q`-cap.  A later sidecar also supplies an
explicit standard-trace generator/realification convention for the successor,
and the q=0 cochain certificate fixes the generic/enhanced ranks, nonzero
spectral pairing and retained-`B0` compensation.  They do not supply
mixed-Sobolev or uniform-`q` control, a full stratified residual measure or the
Wilson potential.  The remaining gauge work is now narrower:

1. propagate the declared successor native frames through every longitudinal,
   Goldstone, ghost, retained-`B` and boundary-state block;
2. promote the existing transverse assembly to the full
   coexact/ghost/retained-`B` Card in one common regulator;
3. prove the uniform mixed-weight parameter-ellipticity/sectorial resolvent
   estimates and implement one common heat/zeta or contour regulator for the
   augmented transverse and coexact spaces;
4. construct the Gate-695 retained-`B` mixed graph domain and paired
   continuation with the already-certified nonzero-mode and residual-`B0`
   algebra;
5. extend the flat principal result to the background-covariant non-Abelian
   operator and prove the relevant Ward identity, including localized
   anomaly/inflow data; and
6. convert the now-complete q=0 rank/stabilizer ledger into a stratified
   residual BV/collective-coordinate pushforward and transport its determinant
   line continuously over the Wilson loop; and
7. only then combine this determinant with the charged, coloured and neutral
   fermion responses.

The correct overall result is therefore

\[
 \boxed{\text{local nonzero Route-H template: PARTIAL PASS on PSD cone;}\quad
 \text{full Card gauge engine: NOT EVALUATED}.}               \tag{28}
\]
