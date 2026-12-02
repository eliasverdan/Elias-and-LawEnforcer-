# Gate 761B Wentzell uniform-resolvent and physical-cap audit

Date: 2026-09-01  
Status: **noncanonical analytic successor audit**  
Canonical/frozen files changed: none  
Decision code: `761B-FIXED-PSD-L2-SECTORIAL-PASS__ACTION-Q-CAP-LATTICE-PASS__AUGMENTED-ZETA-OPEN__UNIVERSAL-RANK-WEIGHTS-NOGO`

## 1. Decisive result

Two gaps in the reviewed full Wentzell--BFV audit can be narrowed, but they
must not be conflated.

1.  On every fixed positive-semidefinite `K,Z` rank stratum, the augmented
    Wentzell graph operator is a nonnegative self-adjoint compact-resolvent
    operator.  Its spectral theorem gives a **uniform sectorial resolvent
    estimate**, including semidefinite `K` and `Z`.  Coherently transported
    Wilson rotations preserve the estimate.  This is a pass.
2.  There is **no single ordinary Douglis--Nirenberg leading boundary
    symbol over the whole closed cone** `K,Z>=0`.  The polynomial degree at
    infinity changes when an eigenvalue of `K` or `Z` reaches zero.  Boundary
    weights must be assigned after the range/kernel and incidence stratum is
    fixed.  This is a structural no-go for a rank-blind weighting, not an
    operator obstruction.
3.  The physical junction source is
    `Q=gamma A+Z E`, not the raw trace `gamma A`.  With this source, the
    algebraic chart-cap candidate is `det F_Q`, where `F_Q` is the
    propagated `Q`-trace of one action-normalized far Wentzell frame.
    Exact finite linear algebra gives `unreduced characteristic = Q-cap x
    Q-response characteristic` for arbitrary coupled and Wilson-rotated far
    conditions.  The subsequent action-derived constrained-Gaussian theorem
    in `GATE761B_ACTION_DERIVED_Q_CAP_GAUSSIAN_AUDIT.md` proves the same cap
    exactly in a common finite lattice regulator on each fixed rank stratum.
    Its pointwise continuum limit is conditional on convergent DtN maps and
    exact angle-independent normalization; an independently normalized
    augmented-Wentzell zeta equality remains open.
4.  A `theta`-independent absolute Gaussian constant would depend on
    the functional-measure and zeta-scale convention.  It cancels from
    `V(theta)-V(0)` once a common continuum relative-determinant theorem is
    supplied; it is not claimed here as an absolute partition-function
    normalization.
5.  Gate 695's retained-`B` proof transfers to the nonresidual Abelian graph
    one fixed Wilson stratum at a time.  The contour is the full sheared
    thimble recorded in Gate 695, not the pure phrase `B=i b` by itself.
    A global residual-BV normalization across kernel-rank jumps remains
    open.

The result is therefore neither a full Card gauge engine nor a license to
integrate the Wilson potential.  It closes the abstract fixed-stratum
`L2` resolvent question and the algebraic cap factorization while exposing
the continuum determinant and global data that remain absent.

| target | verdict |
|---|---|
| fixed-stratum self-adjoint compact Wentzell realization | **PASS** |
| abstract `L2` sectorial resolvent bound uniform in `q` and Wilson angle | **PASS** on the PSD cone in each natural augmented norm |
| one DN boundary weighting uniformly principal-invertible through all `rank K,rank Z` changes | **NO-GO** |
| fixed-rank mixed-Sobolev/local parameter regularity | **NOT EVALUATED** by the spectral-theorem bound |
| physical fixed-`Q` algebraic cap/response factorization | **PASS** |
| action-derived finite-lattice determinant equals the relative `Q`-cap | **PASS** on each fixed nonsingular rank stratum |
| pointwise lattice continuum limit | **CONDITIONAL** on DtN convergence and exact angle-independent normalization |
| augmented-Wentzell zeta determinant equals the relative `Q`-cap | **NOT YET PROVED** |
| absolute cap normalization | **NOT CLAIMED / scheme dependent** |
| nonresidual Gate-695 paired retained-`B` continuation | **PASS** on each fixed graph stratum |
| residual measure across Wilson stabilizer jumps | **NOT EVALUATED** |
| complete representation-resolved Card determinant | **NOT EVALUATED** |

## 2. Semidefinite augmented operator

At each vertex let `V` be the incident trace space, `j:U->V` the isometric
embedding of the common connection, and `W=(jU)^perp`.  Put

\[
 Q=\gamma A+ZE,
 \qquad K=K^\dagger\succeq0,
 \qquad Z=Z^\dagger\succeq0.                              \tag{1}
\]

Write `U=R_K direct-sum N_K`, with `R_K=Ran K` and `N_K=ker K`.  Only the
`R_K` component of the boundary trace is an augmented Hilbert-space state.
The `N_K` component remains algebraic.  Thus

\[
 \mathcal H_K=L^2(X)\oplus\bigoplus_v(R_{K_v},K_v),         \tag{2}
\]

where the second summand has inner product
`<eta_R,K eta_R>`.  The zero-momentum operator has bulk part `-D_5^2` and
boundary part

\[
 K_R^{-1}P_Rj^\dagger E.                                  \tag{3}
\]

Its domain consists of edgewise `H^2` fields for which there is a unique
full `eta=eta_R+eta_N` obeying

\[
 Q=j\eta,
 \qquad P_Nj^\dagger E=0.                                 \tag{4}
\]

No inverse of `K` or `Z` is used on a kernel.  The maximal Green relation
from the reviewed audit gives self-adjointness.  Its exact quadratic identity
is

\[
 \langle x,\mathbb A_0x\rangle_{\mathcal H_K}
 =\int_X|D_5A|^2+\sum_v\langle E_v,Z_vE_v\rangle\ge0.       \tag{5}
\]

Every self-adjoint extension of a second-order operator on a finite metric
graph has compact resolvent; adding the finite-dimensional `R_K` state does
not change compactness.  Equivalently, an operator-domain bounded sequence
is edgewise bounded in `H^2`, its traces are bounded, and Rellich compactness
on the finite edges plus finite dimensionality of the boundary state gives
compact embedding into (2).

At Euclidean four-momentum `q`, including the boundary kinetic term gives
exactly

\[
 \mathbb A(q)=\mathbb A_0+q^2 I_{\mathcal H_K},
 \qquad \operatorname{spec}\mathbb A(q)\subset[q^2,\infty). \tag{6}
\]

This is the useful observation: the semidefinite kernels do not need to be
forced into an invertible boundary symbol in order to prove sectoriality.

## 3. Uniform sectorial estimate

Fix `0<epsilon<pi/2` and remove an `epsilon`-wedge around the positive real
axis:

\[
 \Lambda_\epsilon=
 \{\zeta\ne0:\operatorname{dist}(\arg\zeta,2\pi\mathbb Z)
                    \ge\epsilon\}.                         \tag{7}
\]

Elementary plane geometry gives a constant `c_epsilon>0` such that, for
all `q>=0` and `zeta in Lambda_epsilon`,

\[
 \operatorname{dist}(\zeta,[q^2,\infty))
 \ge c_\epsilon(q^2+|\zeta|).                              \tag{8}
\]

The spectral theorem applied to (6) therefore gives

\[
 \boxed{
 \|\bigl(\mathbb A(q)-\zeta\bigr)^{-1}\|_{\mathcal H_K\to\mathcal H_K}
 \le {c_\epsilon^{-1}\over q^2+|\zeta|}.}                 \tag{9}
\]

The associated energy and graph estimates are

\[
 \|\mathbb A(q)^{1/2}(\mathbb A(q)-\zeta)^{-1}\|
 \le {C_\epsilon\over(q^2+|\zeta|)^{1/2}},
 \qquad
 \|\mathbb A(q)(\mathbb A(q)-\zeta)^{-1}\|
 \le C_\epsilon.                                          \tag{10}
\]

These constants do not contain `K^{-1}` or `Z^{-1}`.  Hence (9)-(10) hold
on semidefinite strata, including `K=0` and/or `Z=0`, in each stratum's
natural Hilbert norm.  Hilbert spaces of different dimension when `rank K`
changes are not falsely identified.

If the Wilson dependence transports `j,W,K,Z` by the declared unitary
representation matrices, the boundary Hilbert spaces and boundary data are
unitarily trivialized.  The complete operators at distinct Wilson angles
need not be unitarily equivalent--that would erase the physical holonomy--
but (9)-(10) are nevertheless exactly uniform in `theta`, because their
constant uses only the common spectral half-line.  The spectral-theorem
estimate is only an augmented-Hilbert-space `L2`
resolvent statement.  It does not by itself prove a mixed-Sobolev
Douglis--Nirenberg estimate, boundary trace bounds, or the high-`q`
asymptotics of a functional determinant.  A fixed-rank local parameter
theorem may have constants depending on the smallest frozen positive
eigenvalue and the incidence angles between `Ran Z`, `j Ran K`,
`j ker K` and `W`, but that stronger theorem is not established in
this audit.

The resolvent difference between two fixed-rank graph extensions is finite
rank by the boundary-data/Krein formula.  Thus the leading one-dimensional
Weyl law is the ordinary graph law and the fixed-stratum heat/zeta or contour
calculus has a common cut.  Equation (9) does not solve a residual zero-mode
rank jump at `q=0`; primes still have to be transported on a constant-rank
stratum.

## 4. Why one rank-blind DN symbol is impossible

For a collar root `kappa`, the augmented boundary pencil is

\[
 B(\kappa)=
 \begin{pmatrix}
 I+\kappa Z&-j\\
 \kappa j^\dagger&\kappa^2K
 \end{pmatrix}.                                             \tag{11}
\]

Already in scalar subchannels its determinant has different degree at
infinity:

| channel | determinant | degree |
|---|---:|---:|
| broken `U=0`, `z=0` | `1` | 0 |
| broken `U=0`, `z>0` | `1+kappa z` | 1 |
| unbroken `U=V`, `k=0` | `kappa` | 1 |
| unbroken `U=V`, `k>0,z=0` | `kappa+k kappa^2` | 2 |
| unbroken `U=V`, `k>0,z>0` | `kappa+k kappa^2+zk kappa^3` | 3 |

A single choice of row and column orders cannot make the leading matrix
full rank in all five cases: a term that is principal on a positive range
vanishes identically on its kernel, where a lower-order constraint becomes
principal.  The correct construction is a **stratified pencil**:

1. split `Ran K/ker K` and `Ran Z/ker Z`;
2. refine by their incidence with `jU` and `W`;
3. assign the polynomial grades of (11) on that fixed finite-dimensional
   pencil; and
4. keep the positive eigenvalues bounded away from zero while claiming a
   uniform local estimate.

For noncommuting `K,Z` the required refinement is the finite matrix-pencil
reduction, not a simultaneous diagonalization that need not exist.  The
serialized representation maps and canonical hypercharge column are needed
before this can be listed for the full Card.  Consequently:

\[
 \boxed{\text{rank-blind DN weights: NO-GO; fixed-stratum sectoriality: PASS}.} \tag{12}
\]

This no-go does not undo (9).  It only forbids presenting one high-frequency
boundary symbol as if the order could not change on the boundary of the PSD
cone.

## 5. Gate-695 retained-`B` transfer

Let `P_0` be the self-adjoint Kirchhoff ghost Laplacian at a fixed Wilson
angle and remove its finite residual kernel.  Compactness of the finite graph
gives

\[
 Q_0=P_0^{1/2},\qquad \operatorname{Dom}Q_0=H^1_\perp,      \tag{13}
\]

with compact resolvent.  The exact Route-H vector modes are isometric to the
positive ghost modes.  Hence the retained longitudinal--auxiliary block is
the Gate-695 operator

\[
 D_{\xi}= 
 \begin{pmatrix}0&\mu_BQ_0\\ \mu_BQ_0&-\xi\mu_B^2\end{pmatrix},
 \qquad
 \operatorname{Dom}D_\xi=H^1_\perp\oplus H^1_\perp.        \tag{14}
\]

The off-diagonal part is unitarily equivalent to
`mu_B Q_0 direct-sum -mu_B Q_0`; the lower diagonal entry is a bounded
self-adjoint perturbation.  Thus (14) is closed, self-adjoint and
compact-resolvent.  This supplies the mixed-order continuum step on each
fixed nonresidual Abelian graph stratum without assigning an isolated heat
operator to `B`.

The convergent contour must be quoted in its evaluated Gate-695 form.  For
`P_0 phi=lambda phi`, `lambda>0`, after the oriented auxiliary rotation the
full unit-Jacobian cycle is

\[
 a_L\in\mathbb R,
 \qquad
 b=y-{i\sqrt\lambda\over\xi\mu_B}a_L,
 \qquad y\in\mathbb R.                                     \tag{15}
\]

It gives

\[
 {1\over2}(a_L,b)H^W(a_L,b)^T
 ={\lambda\over2\xi}a_L^2+{\xi\mu_B^2\over2}y^2.          \tag{16}
\]

With measure `mu_B dy/sqrt(2 pi)`, common positive-mode pairing with the
complex ghost yields

\[
 \mu_B(\mu_B^2\lambda)^{-1/2}\lambda=\lambda^{1/2}.        \tag{17}
\]

Continuation is performed only after this pairing.  Saying only `B=i b`
without the shear (15) is not an absolutely convergent joint contour.  This
audit therefore upgrades the reviewed result to a fixed-stratum
nonresidual retained-`B` pass, but it does not invent the missing residual
Haar/orbit density when the ghost kernel changes rank.

## 6. The physical fixed source and its far frame

The earlier algebraic split used a raw trace matrix `F` and called `det F`
a cap in that chart.  That identity is correct, but it is not yet the
physical source normalization when `Z` is nonzero.  Junction matter and the
boundary kinetic action hold fixed

\[
 Q_J=\gamma_JA+Z_JE_J.                                     \tag{18}
\]

Let the total far trace fiber have dimension `n`; it may combine many edges,
so no separated-cap assumption is made.  Choose transported orthonormal
frames `j_f` for `U_f` and `w_f` for `W_f`.  At fixed `q`, the
action-normalized far Wentzell equations in the canonical variables
`(Q_f,E_f)` are

\[
 w_f^\dagger Q_f=0,
 \qquad
 j_f^\dagger E_f+q^2K_fj_f^\dagger Q_f=0.                  \tag{19}
\]

They have the full-rank frame

\[
 S_f^Q(q,\theta)=
 \begin{pmatrix}
 j_f&0\\
 -j_fq^2K_f&w_f
 \end{pmatrix}.                                             \tag{20}
\]

This frame is valid for semidefinite `K_f`; it never uses `K_f^{-1}`.  Its
normalization is fixed by the action: `j_f,w_f` are orthonormal and the
coefficient of `j_f^dagger E_f` in (19) is the identity.  Multiplying the
boundary equations or the frame by an arbitrary `q,theta`-dependent matrix
would change the Gaussian Jacobian and is not allowed silently.

Introduce the determinant-one canonical shear

\[
 \mathcal S(Z)=\begin{pmatrix}I&Z\\0&I\end{pmatrix},
 \qquad (Q,E)^T=\mathcal S(Z)(\gamma A,E)^T.                \tag{21}
\]

Let `mathcal T(q,theta)` be the complete bulk transfer from the junction to
the far boundary, including every edge and representation mixing.  Propagate
the far frame back to the junction and shear to the physical source:

\[
 \begin{pmatrix}F_Q\\E\end{pmatrix}
 =\mathcal S(Z_J)\,\mathcal T^{-1}\,
  \mathcal S(Z_f)^{-1}S_f^Q.                               \tag{22}
\]

Equation (22), rather than a separately normalized edge-by-edge Weyl chart,
also covers coupled/nonseparated and Wilson-rotated far conditions.

## 7. Algebraic physical cap and the action-derived lattice closure

Holding `Q_J=x` fixes the coefficient vector of the far frame by
`c=F_Q^{-1}x`.  Therefore the physical Dirichlet-to-Neumann response is

\[
 D_Q=EF_Q^{-1}.                                             \tag{23}
\]

For junction data `(j_J,w_J,K_J)`, the unreduced characteristic is

\[
 \rho^{\rm cf}_Q=
 \det\begin{pmatrix}
 w_J^\dagger F_Q\\
 j_J^\dagger E+q^2K_Jj_J^\dagger F_Q
 \end{pmatrix}.                                             \tag{24}
\]

Whenever the physical source chart is open,

\[
 \boxed{
 \rho^{\rm cf}_Q
 =\det F_Q\;
 \det\begin{pmatrix}
 w_J^\dagger\\
 j_J^\dagger D_Q+q^2K_Jj_J^\dagger
 \end{pmatrix}.}                                            \tag{25}
\]

Thus `det F_Q`, not the raw `det F`, is the **algebraic cap
candidate** belonging to the fixed source (18).  The raw split remains a
legitimate algebraic chart, but its cap and response must be transformed
together.

A generic finite Gaussian does obey the Schur identity.  If `x` is held
fixed and `y` contains bulk-interior and far-boundary variables, then

\[
 \int d\mu(y)\,e^{-\frac12(x,y)^TH(x,y)}
 =(\det H_{yy})^{-1/2}
 e^{-\frac12x^T(H_{xx}-H_{xy}H_{yy}^{-1}H_{yx})x}.          \tag{26}
\]

Equation (26) alone does not identify `det H_yy` with `det F_Q`.  The
companion action-derived audit now supplies the missing constrained lattice
Hessian, Wentzell boundary state, semidefinite hard-constraint measure and
Jacobian.  It proves, at fixed nonsingular `q>0` and on each fixed rank
stratum,

\[
 {\det \mathscr H^{Q_J=0}_{h,\theta}
  \over\det \mathscr H^{Q_J=0}_{h,0}}
 ={\det F_{Q,h}(q,\theta)\over\det F_{Q,h}(q,0)}.            \tag{26a}
\]

There is no additional cap coefficient.  The pointwise lattice continuum
limit follows conditionally when the DtN maps converge and an exactly
gauge-covariant discretization makes the absolute normalization angle
independent.  What remains unproved is the separate zeta identification

\[
 {\Det_\zeta\mathbb A^{Q_J=0}_{\theta}(q)
  \over
  \Det_\zeta\mathbb A^{Q_J=0}_{0}(q)}
 \stackrel{?}= {\det F_Q(q,\theta)\over\det F_Q(q,0)}.      \tag{27}
\]

for the augmented `K!=0` Wentzell operator.  It requires a precisely
applicable Wentzell/Forman or common-cut contour theorem.  Neither (26a) nor
the numerical two-channel continuum check gives uniform `q->0` or `q->infty`
control, a rank-jump theorem, or permission to interchange the lattice limit
with the Wilson-potential momentum integral.

On the PSD cone and at `q>0`, the fixed-`Q_J=0` problem has no kernel by the
same positive energy identity as (5), now with the `q^2` terms included.
Hence `F_Q` cannot vanish there.  At `q=0`, genuine residual gauge or
Wilson-Higgs zero modes must still be primed explicitly.  Away from the
positive real problem, or at any attempted chart singularity, (24) remains
the authoritative expression.

Equation (26a) fixes the relative normalization needed for
`V(theta)-V(0)` if every sector adopts that same action-derived regulator and
subtraction.  The absolute constant remains scheme dependent and cancels.
No absolute constant or cap normalization is promoted to a matched
coefficient.

## 8. Reproducible finite certificate

`GATE761B_WENTZELL_CAP_NORMALIZATION_CERTIFICATE.py` checks, without observed
data or coefficient adjustment:

- twenty coupled three-channel far Wentzell frames with Wilson rotations;
- physical outward-conormal signs at the two ends of every test interval;
- the full far equations with semidefinite `K` and arbitrary PSD `Z`;
- the physical `Q`-cap times `Q`-response identity (25);
- that the raw trace cap and physical `Q` cap genuinely differ when `Z_J` is
  nonzero;
- the five exact scalar polynomial degrees proving the rank-blind weighting
  no-go; and
- the corrected full Gate-695 sheared cycle and paired quartet factor.

The run exits zero.  This older certificate checks the algebraic factorization;
the separate action-derived Gaussian certificate proves (26a).  Neither
certificate proves the zeta identity (27).  The older certificate's
principal margins are

```text
maximum far-frame residual                         2.2287957753839727e-16
maximum physical Q-cap identity relative error     1.6401992627049193e-16
minimum sampled physical Q-cap modulus             6.476107487828767e-01
maximum raw-F versus physical-F_Q difference       2.712118355812296e+02
maximum full Gate-695 cycle congruence error        1.4210854715202004e-14
maximum paired-quartet factor error                 0
```

Script SHA-256:
`B59FB837D7620E68860449DCC4C9A5C6252C505661B20525519CAE055A121149`.

## 9. Exact stopping line

This audit supports the following upgrade:

\[
 \boxed{
 \begin{gathered}
 \text{fixed PSD Wentzell stratum: abstract }L^2\text{ sectorial PASS},\\
 \text{physical fixed-}Q\text{ algebraic cap factorization: PASS},\\
 \text{action-derived finite-lattice relative cap: PASS},\\
 \text{pointwise continuum lattice limit: CONDITIONAL},\\
 \text{augmented-Wentzell zeta identity: OPEN},\\
 \text{uniformly principal rank-blind DN weighting: NO-GO}.
 \end{gathered}}                                             \tag{28}
\]

It does **not** supply the canonical hypercharge embedding, the actual
representation-resolved Wilson transfer matrices, the Wilson-circle
zero-mode/stabilizer ledger, a cross-stratum residual BV density, the
background-covariant non-Abelian Ward/anomaly proof, or the numerical gauge
determinant.  Those remain the conditions for a full Card gauge-engine pass.
