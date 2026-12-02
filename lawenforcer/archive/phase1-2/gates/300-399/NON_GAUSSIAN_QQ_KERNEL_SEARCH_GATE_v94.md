# Committed non-Gaussian centre/traceless (QQ)-kernel search gate (v94)

## Executive verdict

The specific search is complete.  Neither of the two candidate microscopic
sectors supplies the missing interaction

\[
 \Delta\mathcal L_{QQ}=-\frac12 Q^T\Lambda Q,
 \qquad Q=(Q_z,Q_{ss})^T,
\]

in the committed theory:

\[
 \boxed{\Lambda_{\rm bare}=0_{2\times2}.}
\]

This is not a failure to evaluate a difficult coefficient.

1. The embedded BPST saddle with the required Wilson framing does not exist.
2. The valid affine-(E_6) Kronheimer--Nakajima instanton sector has a
   24-real-dimensional unlifted moduli space, but the committed action has no
   boundary functional that lifts it and no mixed collective-coordinate--
   (Q_A) source.  Hence it defines no local (QQ) kernel.
3. The gauge-completed four-fermion/HS construction acts on a fermion current
   (j), not on (Q_z,Q_{ss}).  Moreover its strictly matched coefficient is
   (G_4^{\rm bare}=0) and its source vertex is zero.
4. The exact conjugate relative DtN source vanishes.  The canonical
   moment-map-square interaction is linear in (Q_A) and an external physical
   invariant, not quadratic in (Q).  The unpaired determinant produces the
   free two-particle continuum, while the full Mathai--Quillen alternative
   cancels the acyclic normal response.

There is also a sharp rank theorem.  If one adds a positive massive real
collective or HS coordinate (m) with a matched source vector
\(\ell=(\ell_z,\ell_{ss})\), then

\[
 \mathcal L[m,Q]
 =\frac12M^2m^2-m\,\ell^TQ
 \quad\Longrightarrow\quad
 \Delta\mathcal L_{QQ}
 =-\frac12Q^T\frac{\ell\ell^T}{M^2}Q.
\]

Thus its sign is attractive in the declared Euclidean convention, but its
kernel is an outer product and has rank at most one.  Two attractive
eigenchannels require two linearly independent, nonzero matched source
vectors.  The two-mediator construction of Gate 334 is therefore not an
over-parametrization of a hidden one-field effect: it is exactly the minimal
rank required by the composite-pole test of Gate 335.

## 1. Projection being tested

Let (F=\mu-\zeta\) be the 318-dimensional real constraint-normal field and

\[
 Q_z(F)=\frac12\langle F,P_zF\rangle,
 \qquad
 Q_{ss}(F)=\frac12\langle F,P_{ss}F\rangle,
\]

where

\[
 P_z+P_{ss}=1,
 \qquad P_zP_{ss}=0,
 \qquad \operatorname{Tr}P_z=18,
 \qquad \operatorname{Tr}P_{ss}=300.
\]

For every already committed non-Gaussian sector, integrate out only fields
whose action, source and measure are already matched.  Its local quartic
normal projection is defined by

\[
 \Lambda^{(r)}_{AB}
 =-\left.
 \frac{\partial^2\Delta\mathcal L_r^{\rm eff}}
      {\partial Q_A\partial Q_B}
 \right|_{Q=0},
 \qquad A,B\in\{z,ss\}.
\]

This definition prevents three false positives:

- a positive covariance \(\langle Q_AQ_B\rangle_c\) is not an attractive
  interaction;
- an external portal \(\rho_RQ_A\) is not a (Q_AQ_B) vertex;
- a propagator or instanton weight without a matched (Q_A) source is not a
  kernel.

## 2. Wilson-compatible instanton sector

### 2.1 The BPST route is absent

Gate 316 proves that no embedded (SU(2)\to SU(4)) BPST instanton restricts
to the required asymptotic Wilson representation

\[
 \rho_W=\mathbf1_0\oplus3\mathbf1_1
 \quad\text{or}\quad
 \bar\rho_W.
\]

The provisional BPST orientation measure therefore belongs to the wrong
framing sector.  Its contribution to the present projection is not an
unknown number; it is inadmissible:

\[
 \boxed{\Lambda_{\rm BPST}=0.}
\]

### 2.2 The valid affine-(E_6) replacement has no matched (Q) source

The correct Wilson-framed object is the affine-(E_6) quiver variety with

\[
 v=(6,3,0,5,4,4,2),
 \qquad w=(0,0,1,0,3,0,0),
\]

and generic-stability real dimension 24.  Those 24 directions are genuine
collective coordinates before boundary lifting.  The existing data do not
specify:

1. a physical chamber and selected saddle locus;
2. a boundary lifting functional and positive Hessian on that locus;
3. a mixed insertion (m_\alpha\ell_{\alpha A}Q_A);
4. the corresponding determinant, measure and orientation.

Consequently the valid instanton sector cannot presently be integrated into
a local (QQ) exchange.  The instanton action (e^{-S_{\rm inst}}) is a
semiclassical weight; by itself it neither supplies the missing mixed vertex
nor fixes the sign of a quartic normal operator.  At zero theta the
instanton/anti-instanton pair is real, but reality is not a source map.

Hence

\[
 \boxed{\Lambda_{\rm KN}^{\rm bare}=0.}
\]

If future boundary data lift (r) real collective coordinates with positive
mass matrix (H) and source matrix (L_{\alpha A}), their exchange would
give

\[
 \Lambda_{\rm coll}=L^TH^{-1}L\succeq0,
 \qquad
 \operatorname{rank}\Lambda_{\rm coll}=\operatorname{rank}L\leq\min(r,2).
\]

This proves what an instanton completion must actually calculate.  The
dimension 24 makes rank two possible, but does not force even rank one: the
rank is the rank of the still-missing mixed source (L), not the dimension
of the moduli space.

## 3. Gauge-completed four-fermion boundary sector

The conditional localized action of Gates 309--310 is

\[
 \mathcal L_{\rm HS}
 =\frac12M_\partial^2\rho^2-g_\partial\rho j,
 \qquad
 G_4=\frac{g_\partial^2}{M_\partial^2},
\]

where (j) is the normalized (C_{0L}) Majorana current.  Eliminating

\(\rho\) gives an attractive fermionic current--current operator, but this
action contains no (Q_A):

\[
 \frac{\partial^2\mathcal L_{\rm HS}^{\rm eff}}
      {\partial Q_A\partial Q_B}=0.
\]

More strongly, exact collar conjugation kills the relative source and the
committed finite field content contains no elementary Majorana source.  Gate
310 therefore gives

\[
 G_4^{\rm bare}=0,
 \qquad y_R^{\rm bare}=0,
\]

and Gate 315 gives the corresponding gauge-completed mixed boundary vertex
zero.  Thus

\[
 \boxed{\Lambda_{4\psi}^{\rm bare}=0.}
\]

Even granting the conditional nonzero HS field does not change this result.
One must additionally derive a mixed term

\[
 -\rho(\ell_zQ_z+\ell_{ss}Q_{ss}).
\]

Only then does eliminating (ho) produce

\[
 \Lambda_{4\psi\to QQ}
 =\frac1{M_\partial^2}
 \begin{pmatrix}
 \ell_z^2&\ell_z\ell_{ss}\\
 \ell_z\ell_{ss}&\ell_{ss}^2
 \end{pmatrix},
 \qquad \det\Lambda_{4\psi\to QQ}=0.
\]

The single charged (C_{0L}) HS line can therefore yield at most one
attractive (QQ) eigenchannel even after a new mixed source is supplied.

## 4. Control sectors and false positives

### 4.1 Relative DtN functional

The conjugate collar operators are exactly related, so the normalized
relative DtN defect is zero.  It supplies neither the fermion source nor a
normal-composite source:

\[
 \Lambda_{\rm DtN}=0.
\]

### 4.2 Canonical moment-map-square interaction

The selector-free degree-two coupling classified in Gate 332 is

\[
 \Delta V_{\partial,2}^{\rm can}
 =\frac12(\lambda_S\rho_S+\lambda_6\rho_6)\|F\|^2
 =(\lambda_S\rho_S+\lambda_6\rho_6)(Q_z+Q_{ss}).
\]

It is linear in (Q).  It changes the normal Hessian and yields finite soft
traces, but it is not a quartic normal binding interaction.  Therefore its
direct (QQ) projection is zero.  If one were instead to promote one new
massive scalar to a linearly exchanged mediator, the common metric direction
would be (u=(1,1)), giving only

\[
 \Lambda_{\rm common}=\gamma
 \begin{pmatrix}1&1\\1&1\end{pmatrix},
 \qquad \operatorname{rank}\Lambda_{\rm common}=1.
\]

The two physical scalar labels (S) and (6) do not help when their
constraint tensors are proportional to the same identity metric.

### 4.3 Determinant and Mathai--Quillen branches

The ordinary unpaired normal determinant is Gaussian in (F).  Its
quadratic-current correlator has positive two-particle cuts but contains no
local attractive (QQ) vertex.  The next determinant order is concave in an
external scalar background, not in an independently integrated normal
composite.  Thus

\[
 \Lambda_{\rm unpaired}^{\rm bare}=0.
\]

In the alternative full Mathai--Quillen theory, the moment-map-metric
deformation is BRST exact and the acyclic boson/fermion normal response
cancels.  It also supplies no physical (QQ) attraction, and its result
cannot be added to the unpaired branch.

## 5. Exhaustive source ledger

| candidate | committed (Q_A) source? | strict coefficient | (\Lambda_{AB}^{\rm bare}) | conditional rank/sign |
|---|---:|---:|---:|---|
| Wilson-framed embedded BPST | no saddle | inadmissible | (0) | none |
| affine-(E_6) KN collective coordinates | no lifting or mixed source | absent | (0) | (L^TH^{-1}L\succeq0), rank (=\mathrm{rank}L\le2) after new data |
| gauge-completed four-fermion/HS line | no (Q_A) vertex | (G_4=y_R=0) | (0) | one new HS source gives attractive rank (\le1) |
| conjugate relative DtN | no | exactly zero | (0) | none |
| canonical moment-map-square portal | external (\rho_RQ_A), not (QQ) | conditional portal | (0) | one exchanged common-metric scalar gives rank 1 |
| unpaired normal determinant | covariance only | Gaussian | (0) | continuum, no local binding kernel |
| full Mathai--Quillen branch | paired cancellation | BRST exact | (0) | zero acyclic response |

The sum over all committed sectors is therefore still zero.  Even the most
generous one-source completions do not solve the two-channel problem unless
two nonparallel source maps are separately introduced and matched.

## 6. Minimal positive completion and exact pole criterion

The most general local invariant on the two characteristic currents is

\[
 \Delta\mathcal L_{QQ}
 =-\frac12\left(
 \lambda_zQ_z^2+2\lambda_{z,ss}Q_zQ_{ss}
 +\lambda_{ss}Q_{ss}^2\right).
\]

It has two attractive eigenchannels exactly when

\[
 \lambda_z>0,
 \qquad \lambda_{ss}>0,
 \qquad
 \lambda_z\lambda_{ss}-\lambda_{z,ss}^2>0.
\]

Equivalently, a positive two-mediator exchange gives

\[
 \Lambda=L^T(M^2)^{-1}L,
 \qquad \operatorname{rank}\Lambda=2
 \quad\Longleftrightarrow\quad
 \operatorname{rank}L=2.
\]

In the subtraction convention of Gate 335, with

\[
 D=\operatorname{diag}(18,300),
 \qquad \chi_0(0)=\frac{D}{16\pi^2},
\]

the two onset eigenvalues are those of

\[
 \frac1{16\pi^2}D^{1/2}\Lambda D^{1/2}.
\]

A channel reaches criticality when one eigenvalue reaches 1.  Two
supercritical attractive channels require both eigenvalues to exceed 1.  In
the diagonal case this reproduces

\[
 \lambda_{z,c}=\frac{8\pi^2}{9},
 \qquad
 \lambda_{ss,c}=\frac{4\pi^2}{75}.
\]

These threshold values remain subtraction dependent, but the rank theorem
and the absence of a bare source do not.

## 7. Strongest theorem and programme consequence

### Theorem (committed non-Gaussian (QQ)-kernel no-go)

Using the committed Wilson framing, affine-(E_6) quiver data, relative
boundary matching, gauge-completed four-fermion field content, unpaired
normal action and its Mathai--Quillen alternative:

1. every strictly matched contribution to the local kernel on
   \((Q_z,Q_{ss})\) vanishes;
2. a single newly lifted collective or HS coordinate produces a positive
   semidefinite outer-product kernel and hence at most one attractive
   eigenchannel;
3. a rank-two attractive kernel requires two independently nonzero and
   nonparallel mixed source vectors, or an explicit positive-definite local
   (2\times2) Wilson kernel.

Therefore no already committed instanton or four-fermion interaction hides
the two boundary mediators.  The Gate-334 mediator plane is genuine EFT
matching content unless the microscopic theory is enlarged by a boundary
lifting functional whose mixed-source matrix has rank two.  \(\square\)

This result closes the proposed search and makes the next gate narrower.  It
is no longer useful to scan existing determinant or BPST coefficients.  A
positive microscopic route must construct one of the following:

- a rank-two boundary lifting/source map
  \(L:\operatorname{span}\{Q_z,Q_{ss}\}\to T^*\mathcal M_{\rm inst}\);
- two gauge-singlet boundary composites with independently normalized centre
  and traceless sources;
- an explicit local positive-definite (QQ) Wilson kernel, declared and
  matched at (M_\partial).

The executable audit is
`scripts/336_non_gaussian_qq_kernel_search.py`.

