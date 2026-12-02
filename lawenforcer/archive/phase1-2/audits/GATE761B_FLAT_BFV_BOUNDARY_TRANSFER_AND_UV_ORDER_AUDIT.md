# Gate 761B flat-BFV boundary-transfer and ultraviolet-order audit

Date: 2026-09-01  
Status: **noncanonical pointwise determinant pass; certified-mesh four-momentum order obstruction**  
Canonical/frozen files changed: none  
Decision code: `761B-K0-FIXED-Q-FORMAN-PASS__CONTINUUM-EXPONENTIAL-UV-PASS__CERTIFIED-MESH-INTEGRATE-FIRST-FAIL`

## 1. Hard verdict

The exact discrete Forman/Gel'fand--Yaglom route does produce a genuine
increment, but it does **not** close the regulator problem in the strongest
order originally hoped for.

For the current free, flat, `K=0` Card and for two angles in one fixed
residual stratum:

1. the finite generalized determinant is exactly reducible to endpoint
   boundary data;
2. the endpoint data converge at every fixed `q>0` to the analytic flat-
   interval transfer problem;
3. this proves the pointwise lattice-to-continuum relative-determinant limit
   for the transverse, reduced coexact and ghost sectors for the displayed
   generic-stratum pair; the same transfer argument applies pairwise while
   the endpoint ranks and residual prescription stay fixed;
4. the resulting **continuum** relative determinant has an exponentially
   decreasing large-`q` tail, so its four-dimensional momentum integral is
   ultraviolet integrable for that pair; but
5. on each certified mesh, `N=1,2,4,8`, the present consistent-mass
   generalized determinant has a resolved nonzero `a_1/q^2`
   Wilson-dependent tail.  Therefore `q^3 log R_h(q)` grows linearly and the
   four-dimensional momentum integral on each of those meshes is not
   convergent.  An all-finite-`N` nonvanishing theorem is not claimed.

The certified integrate-first realizations and the continuum-first operation
differ in admissibility:

\[
 \boxed{
 \lim_{h\to0}\log R_h(q)=\log R(q)\quad(q>0)\ \text{passes},
 \qquad
 \int^\infty dq\,q^3\log R_{h_N}(q)\ \text{fails for }
 N\in\{1,2,4,8\}.}
                                                               \tag{1}
\]

The result defines a mathematically controlled **ultraviolet-tail
candidate** in this free-flat sector: remove the fifth-dimensional mesh at
fixed momentum and then integrate the continuum boundary determinant above
a fixed positive `q_0`.  What is **not** yet justified is treating the
current fifth-dimensional lattice by itself as a complete regulator,
integrating over arbitrarily large four-momentum before removing that
lattice, or identifying the candidate with a complete gauge-invariant
Wilson potential.

| target | verdict |
|---|---|
| exact finite endpoint/Schur determinant identity | **PASS** |
| exact coexact/scalar-dual positive-spectrum reduction | **PASS** |
| fixed-`q` lattice relative-determinant limit | **PASS** for the displayed generic-stratum pair; pairwise extension requires fixed endpoint ranks/residual treatment |
| analytic continuum large-`q` bound | **PASS** for that pair, polynomial times `exp(-2qL_H)` |
| continuum free-flat four-momentum ultraviolet tail | **PASS** above fixed `q_0>0` |
| finite-mesh four-momentum integral | **FAILS** on every certified mesh `N=1,2,4,8`; all-`N` statement open |
| interchange of mesh removal and momentum integration | **NOT VALIDATED; integrate-first fails on the four certified meshes** |
| full Wilson potential | **NOT LICENSED**: low-`q`/residual BV, non-Abelian background and a complete regulator prescription remain open |

No observed datum, fitted coefficient or new continuous parameter enters
this result.

## 2. Determinants being compared

Let `theta` and `phi` lie in one residual stratum.  For a finite mesh write
the spectra of the transverse, physical coexact and ghost generalized
eigenvalue problems as

\[
 \{\lambda^T_{j,h}(\theta)\},\qquad
 \{\lambda^C_{j,h}(\theta)\},\qquad
 \{\lambda^0_{j,h}(\theta)\}.                              \tag{2}
\]

At positive Euclidean four-momentum the free-flat BFV logarithm is

\[
 \begin{split}
 \mathcal W_h(q;\theta,\phi)
 ={}&{3\over2}\sum_j
 \log{q^2+\lambda^T_{j,h}(\theta)
           \over q^2+\lambda^T_{j,h}(\phi)}\\
 &+{1\over2}\sum_j
 \log{q^2+\lambda^C_{j,h}(\theta)
           \over q^2+\lambda^C_{j,h}(\phi)}
 -{1\over2}\sum_j
 \log{q^2+\lambda^0_{j,h}(\theta)
           \over q^2+\lambda^0_{j,h}(\phi)} .             \tag{3}
 \end{split}
\]

The retained `B` pushforward is already paired with the same positive ghost
spectrum, so (3) is the previously declared free-flat common-cutoff
combination.  Zero modes cause no problem at `q>0`.  Keeping `theta,phi` in
one stratum makes their residual dimensions equal; crossing an enhancement
point still requires the separate residual-BV/Haar construction.

The determinant in (3) is the determinant of the generalized operator.  If
a finite quadratic pencil is `H_h(q)=K_h+q^2M_h`, then

\[
 \prod_j(q^2+\lambda_{j,h})
 ={\det(K_h+q^2M_h)\over\det M_h}.                          \tag{4}
\]

The mass denominator in (4) is essential.  Omitting it confuses an
action-coordinate Gaussian determinant with the determinant of the
mass-normalized Hilbert-space operator and gives the wrong large-`q`
normalization.

## 3. Exact finite boundary theorem

Split the action variables into endpoint variables `b` and raw bulk-interior
variables `i`.  For each sector, after the already certified algebraic
`K=0` boundary coordinates have been eliminated where necessary, write

\[
 H_h(q,\theta)=
 \begin{pmatrix}
 H_{bb,h}(q,\theta)&H_{bi,h}(q,\theta)\\
 H_{ib,h}(q,\theta)&H_{ii,h}(q)
 \end{pmatrix}.                                             \tag{5}
\]

All Wilson dependence is in coherent endpoint embeddings.  The raw interior
pivot is therefore independent of the angle.  Gaussian elimination gives
the exact identity

\[
 {\det H_h(q,\theta)\over\det H_h(q,\phi)}
 ={\det S_h(q,\theta)\over\det S_h(q,\phi)},
 \qquad
 S_h=H_{bb,h}-H_{bi,h}H_{ii,h}^{-1}H_{ib,h}.                \tag{6}
\]

Applying the same identity to the mass matrix gives the generalized
determinant version

\[
 \log R_h(q;\theta,\phi)
 =\log{\det S_h(q,\theta)\over\det S_h(q,\phi)}
  -\log{\det S^M_h(\theta)\over\det S^M_h(\phi)}.           \tag{7}
\]

Equation (7) is the discrete Forman identity needed here.  It is an exact
finite-dimensional Schur-complement theorem, not an appeal to a fitted cap.
The certificate verifies it directly for the full representation-resolved
ghost block on four meshes and three momenta.  The maximum determinant
residual is

```text
2.3021584638627246e-12
```

and the angle dependence of the raw interior pivot is exactly zero in the
implementation.

The other two sectors reduce to the same statement as follows.

- For the transverse block, the earlier action-derived physical-`Q` theorem
  is precisely (6), with its hard semidefinite constraints and algebraic
  boundary state included.  The mass normalization in (7) is then applied
  after the null coordinate redundancy has been removed.
- For the coexact block, the nonzero spectra of `XY` and `YX` agree exactly.
  Moving the `C=P_WZP_W` factor to the scalar side produces the scalar dual
  used in the continuum-limit audit.  The coexact and scalar-dual zero-mode
  powers of `q` differ, but that power cancels between two angles in the same
  stratum.  Thus their relative determinants are equal.

The maximum positive-spectrum coexact/scalar-dual discrepancy in the new
run is `6.184563972055912e-11`.

## 4. Explicit flat finite-element transfer

For one channel of density `g`, interval length `L`, `N` equal elements and
`h=L/N`, the consistent linear finite-element pencil for
`-partial_5^2+q^2` has element matrix

\[
 H_e(q)={g\over h}
 \begin{pmatrix}
 1+x^2/3&-1+x^2/6\\
 -1+x^2/6&1+x^2/3
 \end{pmatrix},
 \qquad x=qh.                                               \tag{8}
\]

Put

\[
 a={g\over h}(1+x^2/3),\qquad
 b={g\over h}(-1+x^2/6).                                   \tag{9}
\]

Every interior solution obeys

\[
 b u_{r-1}+2a u_r+b u_{r+1}=0,
 \qquad
 \binom{u_{r+1}}{u_r}
 =\begin{pmatrix}-2a/b&-1\\1&0\end{pmatrix}
  \binom{u_r}{u_{r-1}}.                                    \tag{10}
\]

Taking the `(N-1)`st power of the displayed two-by-two matrix, solving for
the two endpoint-normalized solutions, and evaluating the endpoint action
rows gives exactly the same discrete Dirichlet-to-Neumann matrix as the
interior Schur complement.  The certificate checks fifteen such identities;
the maximum entry error is

```text
1.1168843627729075e-13.
```

For fixed `q`, eventually `x<sqrt(6)`.  In that range the characteristic
exponent is determined by

\[
 \cosh\xi_h={1+x^2/3\over1-x^2/6}
            ={6+2x^2\over6-x^2},
 \qquad {\xi_h\over h}\longrightarrow q.                  \tag{11}
\]

Consequently the discrete endpoint map converges to the exact flat-interval
outward-conormal map

\[
 D_e(q)=qG_e
 \begin{pmatrix}
 \coth(qL_e)&-\operatorname{csch}(qL_e)\\
 -\operatorname{csch}(qL_e)&\coth(qL_e)
 \end{pmatrix}.                                             \tag{12}
\]

The mass normalization in (7) also has an explicit transfer.  Its interior
recurrence is `u_(r-1)+4u_r+u_(r+1)=0`; hence its off-diagonal endpoint
coupling decreases as

\[
 \rho^N,\qquad \rho=2-\sqrt3<1.                            \tag{13}
\]

The surviving endpoint mass caps are local.  Coherent Wilson transport
conjugates every local junction datum together and commutes with the long
bulk metric, so their determinant is angle independent.  It follows that

\[
 {\det S^M_h(\theta)\over\det S^M_h(\phi)}\longrightarrow1. \tag{14}
\]

For the coexact scalar dual, the first-link matrix is modified by

\[
 hG\,(hG+C)^{-1}hG.                                        \tag{15}
\]

On `Ran C` this converges to the already derived jump/penalty boundary form;
on `ker C` it retains the hard trace constraint.  The remaining elements use
(10), so the same endpoint-transfer convergence applies.

Equations (6)--(15) prove the fixed-`q` determinant limit for the displayed
pair; they extend pairwise only while the endpoint ranks and residual
prescription remain fixed.  The numerical regression at `N=8` has maximum
sector error `0.001907999883968614` against the independent analytic endpoint
construction, down from order-one errors on the coarsest mesh.

## 5. Why the continuum ultraviolet tail is safe

For `x=qL>=1`, (12) gives

\[
 \coth x-1={2e^{-2x}\over1-e^{-2x}},
 \qquad
 \operatorname{csch}x={2e^{-x}\over1-e^{-2x}}.             \tag{16}
\]

Move the Wilson rotation from the long junction data into a change of basis
on the long edge.  The bulk metric commutes with that rotation, and the
junction embedding, `Z`, `P_W` and every range/kernel frame are transported
coherently.  The completely local, endpoint-decoupled matrix is therefore
angle independent.  The only place that still distinguishes the two angles
is the fixed long-far boundary plane.

After the long-far endpoint variables are eliminated, angle dependence at
the junction contains two long-edge off-diagonal transfers:

\[
 \delta S_J(q,\theta)
 =-B_H(q,\theta)D_H(q)^{-1}B_H(q,\theta)^T,
 \qquad B_H=O(qe^{-qL_H}).                                  \tag{17}
\]

The inverse premise in that sentence is not merely assumed.  Let `E` be the
endpoint parameter embedding and `P>=0` the transverse/coexact boundary
penalty.  The continuum boundary matrix is

\[
 B(q,\theta)=E(\theta)^T D(q)E(\theta)+P(\theta).          \tag{18}
\]

For `q>0`, the interval DtN matrix `D(q)` is positive definite.  On the
current Card, `ker E` has trivial intersection with `ker P`; equivalently,
the asymptotic local form

\[
 B_{\rm loc}(q,\theta)=qE(\theta)^TG E(\theta)+P(\theta)   \tag{19}
\]

is positive definite.  The exact endpoint-decoupled DtN form replaces each
`qG_e` by `q coth(qL_e)G_e>=qG_e`, separately for the unequal short and long
lengths.  Thus the logarithms have no positive-`q` determinant zero and all
endpoint inverses exist.  Since `q coth(qL)` is increasing, the exact local
form at `q>=1` is bounded below by its value at `q=1`; its inverse is
uniformly bounded (a fortiori polynomially bounded).  The certificate checks
the exact length-dependent local form and gives

```text
maximum Wilson-rotation/incident-metric commutator   4.614630679460929e-16
minimum local endpoint eigenvalue for tested q>=1    1.3130352854993315
maximum local decoupled logdet difference             2.842170943040401e-14
```

The metric commutation and coherent transport make the completely local
determinant angle independent.  The remaining full matrix is a small
off-diagonal perturbation of this positive local matrix.  For sufficiently
large `q`, its Schur perturbation norm is less than one and the standard
finite-dimensional `log det(I-X)` bound applies.  Consequently there are
Card-fixed constants `C,m,q_0` such that in each of the three sectors, and
hence for (3),

\[
 |\mathcal W(q;\theta,\phi)|
 \le C(1+q)^m e^{-2qL_H},\qquad q\ge q_0.                  \tag{20}
\]

This is the required integrable continuum bound:

\[
 \int_{q_0}^{\infty}dq\,q^3
       |\mathcal W(q;\theta,\phi)|<\infty.                 \tag{21}
\]

For the current Card `L_H=1`.  Between the two preregistered generic test
angles, the certificate finds

```text
q       |W(q)| exp(2 q L_H)
2       4.739369693655378
3       5.465378391147934
4       6.122562860421177
5       6.686332039971450
6       7.164591573356351
```

The slow residual growth is the harmless polynomial factor allowed in
(20); the exponential is fixed by the physical separation from the long
junction to the long far boundary.

## 6. The finite-mesh ultraviolet obstruction

For any fixed finite spectrum,

\[
 \sum_j\log\left(1+{\lambda_j\over q^2}\right)
 ={p_1\over q^2}-{p_2\over2q^4}
  +{p_3\over3q^6}+O(q^{-8}),
 \qquad p_r=\sum_j\lambda_j^r.                             \tag{22}
\]

Thus the first coefficient of (3) is

\[
 a_{1,h}={3\over2}\Delta p^T_{1,h}
          +{1\over2}\Delta p^C_{1,h}
          -{1\over2}\Delta p^0_{1,h}.                     \tag{23}
\]

On the four certified meshes the common finite BFV assembly does not make
(23) vanish.  For `phi=0.71`, `theta=1.37`, both generic, the direct Card
calculation gives

| elements per edge | `a_(1,h)` |
|---:|---:|
| 1 | `-21.650017294229656` |
| 2 | `-9.546783722287728` |
| 4 | `-0.3526221337815514` |
| 8 | `-7.277535041794181e-05` |

The value becomes rapidly small as the mesh is refined, exactly as locality
suggests, but it is nonzero at every displayed finite regulator.  At
`q=10^6`, the maximum discrepancy between `q^2 \mathcal W_h(q)` and (23) is
`1.0069207689866744e-09`.

It follows that

\[
 q^3\mathcal W_h(q)=a_{1,h}q+O(q^{-1}),                    \tag{24}
\]

so the four-dimensional radial integral diverges for every certified mesh.
An exact Forman identity cannot remove this term: it only rewrites the same
determinant in endpoint variables.  The four nonzero values do not prove
that `a_(1,h)` is nonzero for every possible finite `N`; that stronger
statement would require an analytic all-`N` moment formula.  They do prove
that none of the actual finite regulators used in this certificate can be
integrated to unbounded four-momentum.

The mechanism seen on the certified meshes is precise.  The lattice
discretizes the fifth direction but leaves four-momentum unregulated.  At
fixed `h`, the limit `q h -> infinity` probes the finite-element mass matrix
rather than the continuum propagation law (12).  At fixed `q`, by contrast,
`qh -> 0` as `h -> 0` and the correct continuum transfer is recovered.  This
explains the certified order obstruction; proving the corresponding
nonuniformity statement for every finite `N` still requires an all-`N`
moment analysis.

## 7. What is now allowed, and what is still needed

This audit permits the following **iterated free-flat ultraviolet-tail
candidate** for the displayed pair:

\[
 \mathcal W(q;\theta,\phi)
 :=\lim_{h\to0}\mathcal W_h(q;\theta,\phi),
 \qquad
 V_{\rm UV}(\theta)-V_{\rm UV}(\phi)\propto
 \int_{q_0}^\infty dq\,q^3\mathcal W(q;\theta,\phi).     \tag{25}
\]

The second integral is rigorous by (20).  This is a real improvement over
fixed-proper-time convergence: the continuum relative determinant itself is
now fixed by action-derived endpoint data.  This audit does not prove the
`q`-near-zero endpoint, nor the residual collective-coordinate/Haar factor;
those must be supplied before replacing `q_0` by zero.

It does not yet license the programme's full Wilson potential.  One of the
following regulator completions must still be made explicit.

1. Adopt the continuum-first order behind (25) as the declared regulator
   prescription and prove that the same
   continuum-first boundary determinant respects the non-Abelian background
   Ward identity, the low-`q` residual-BV pushforward and the required
   renormalization/locality axioms.
2. Supply a genuinely common four- and fifth-dimensional covariant regulator
   (or a proved common subtraction) whose finite-cutoff relative determinant
   has an integrable Wilson-dependent tail and converges to (25).

Neither choice introduces a physical matching coefficient.  It is a choice
of regulator definition, but it must be stated and proved rather than hidden
inside a numerical cutoff.  The residual enhancement strata, graph phase
and non-Abelian background problems remain independent obligations.

## 8. Reproducible certificate

`GATE761B_FLAT_BFV_BOUNDARY_TRANSFER_UV_ORDER_CERTIFICATE.py` checks:

- fifteen explicit element-recurrence versus Schur-complement DtN identities;
- twelve full ghost generalized determinant versus endpoint determinant
  identities;
- angle independence of every raw interior pivot;
- exact positive coexact/scalar-dual spectral pairing;
- pointwise convergence of all three relative determinants to independently
  assembled analytic endpoint matrices;
- the first three finite-mesh spectral power sums and their full BFV weights;
- the `q^2 \mathcal W_h -> a_{1,h}` asymptotic;
- the Wilson-rotation/metric commutator, local endpoint positivity and local
  determinant cancellation entering the large-`q` proof; and
- the continuum `exp(-2qL_H)` tail regression.

The run exits zero.  Principal margins are

```text
maximum explicit element-transfer DtN error        1.1168843627729075e-13
maximum finite ghost Forman/Schur identity error    2.3021584638627246e-12
maximum coexact/scalar-dual spectral error          6.184563972055912e-11
maximum N=8 pointwise continuum error               1.9079998839686140e-03
minimum displayed |a_1,h|                           7.2775350417941810e-05
maximum q^2 W_h-a_1,h error at q=10^6               1.0069207689866744e-09
maximum Wilson-rotation/metric commutator             4.6146306794609290e-16
minimum local decoupled endpoint eigenvalue q>=1      1.3130352854993315e+00
maximum local decoupled logdet difference             2.8421709430404010e-14
```

Certificate SHA-256:
`116ECEF2217DB2BD0C781DBF66FA324CAA429251D04398F452C02506D7FC4D4F`.

Compact result:
`GATE761B_FLAT_BFV_BOUNDARY_TRANSFER_UV_ORDER_RESULT.json`, SHA-256
`D270BBBC85C1D2C0BBE694B1AC42B64891EF83D40BE899D10537D18647E9D6F1`.

## 9. Exact stopping line

\[
 \boxed{
 \begin{gathered}
 \text{free-flat }K=0\text{ relative determinant at fixed }q>0:
 \mathrm{PASS}\text{ for the displayed generic pair},\\
 \text{continuum large-}q\text{ Wilson bound}:\mathrm{PASS}
 \text{ for that pair},\\
 \text{certified meshes }N=1,2,4,8\text{ integrated over unbounded 4D momentum}:
 \mathrm{FAIL},\\
 \text{all-finite-}N\text{ obstruction}:\mathrm{OPEN},\\
 \text{full Wilson potential and regulator-order independence}:
 \mathrm{OPEN}.
 \end{gathered}}
                                                               \tag{26}
\]
