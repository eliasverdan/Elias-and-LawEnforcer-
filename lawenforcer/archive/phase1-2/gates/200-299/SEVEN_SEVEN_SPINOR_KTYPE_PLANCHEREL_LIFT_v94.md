# SC226 — Spinor (K)-type Plancherel lift on (SL(4,mathbb R)/SO(4))

Date: 2026-07-14  
Status: exact vacuum lift; interacting five-term affiliation still open  
Verification: `scripts/226_spinor_ktype_plancherel_lift.py`

## 1. Result

Let

\[
G=SL(4,\mathbb R),\qquad K=SO(4),\qquad
F_0=G/K,\qquad M=Z_K(A).
\]

Then (M) is the determinant-one diagonal sign group

\[
M=\{\operatorname{diag}(\varepsilon_1,\ldots,\varepsilon_4):
\varepsilon_i=\pm1,\ \prod_i\varepsilon_i=1\}\cong(\mathbb Z/2)^3.
\]

If (S_9) is the complex (16)-dimensional spin module for the tangent
representation (K\to SO(\mathfrak p)\cong SO(9)), then

\[
S_9|_M\cong4(\chi_1\oplus\chi_2\oplus\chi_3\oplus\chi_4),
\qquad \chi_a(\varepsilon)=\varepsilon_a.
\]

These are precisely the four characters with
(\chi_a(-I)=-1).  No even-central (M)-character occurs.

For (\lambda=(\lambda_1,\ldots,\lambda_4)), (sum_i\lambda_i=0), put
(u_{ij}=\lambda_i-\lambda_j).  In the normalization of the manuscript's
spherical density, the four spinorial densities are

\[
\rho_a(\lambda)=\prod_{i<j}\frac{u_{ij}}2
\begin{cases}
\coth(\pi u_{ij}/2),&a\in\{i,j\},\\
\tanh(\pi u_{ij}/2),&a\notin\{i,j\}.
\end{cases}
\]

Every channel therefore has exactly three coth roots and three tanh roots.
The exact vacuum spinor trace is

\[
\tau_{F,\mathrm{spin}}\bigl(h(D_{F_0}^2)\bigr)
=\frac{4}{(2\pi)^3|W|}\sum_{a=1}^4
\int_{\mathfrak a^*}h\!\left(|\lambda|^2+\frac12\right)
\rho_a(\lambda)\,d^3\lambda.
\]

This is not (16) times the scalar-spherical measure at finite energy.
It becomes (16) times the scalar leading density only in the ultraviolet,
because both tanh and coth factors tend to the same (|u|/2) limit.

## 2. Isotropy-spin restriction

The tangent representation is

\[
\mathfrak p=\operatorname{Sym}^2_0(\mathbb R^4).
\]

For (m=\operatorname{diag}(\varepsilon_i)\in M), its three diagonal
traceless axes are fixed and its six off-diagonal axes have eigenvalues
(\varepsilon_i\varepsilon_j).  Each of the six pair flips reverses four
tangent axes.  Hence its Spin(9) character vanishes.  The central element
(-I\in SO(4)) acts trivially on (mathfrak p), but not on the lifted spin
module.  Along the path with torus angles
((\theta_1,\theta_2)=(t,t)), (0\le t\le\pi), the tangent rotation angles
are

\[
2\theta_1,\quad2\theta_2,\quad\theta_1+\theta_2,\quad
\theta_1-\theta_2.
\]

At the endpoint there are three (2\pi) rotations, so the lift is
((-1)^3=-1\in\operatorname{Spin}(9)).  Thus

\[
\operatorname{tr}_{S_9}(1)=16,\qquad
\operatorname{tr}_{S_9}(-I)=-16,\qquad
\operatorname{tr}_{S_9}(m)=0
\]

for the six remaining (m\in M).  Frobenius projection gives multiplicity
(4) exactly for the four odd-central characters and (0) for the other
four.

An independent weight check gives

\[
S_9|_{\operatorname{Spin}(4)}\cong(\mathbf4,\mathbf2)
\oplus(\mathbf2,\mathbf4).
\]

The diagonal kernel of (\operatorname{Spin}(4)\to SO(4)) acts trivially,
while the (SO(4)) element (-I) acts as (-1) on both summands.  This
confirms both the existence and the sign of the isotropy lift.

## 3. Rank-one Plancherel factors

For split (SL(4,\mathbb R)), the rank-one (SL(2,\mathbb R)) factor attached
to (\alpha_{ij}) is

\[
\frac{u_{ij}}2\tanh\frac{\pi u_{ij}}2
\quad\text{if }\chi(m_{ij})=+1,
\qquad
\frac{u_{ij}}2\coth\frac{\pi u_{ij}}2
\quad\text{if }\chi(m_{ij})=-1,
\]

where (m_{ij}) flips coordinates (i,j).  For
(\chi_a(\varepsilon)=\varepsilon_a), the second case occurs exactly when
(a\in\{i,j\}).  There are three such roots.

Near a wall, the distinction is sharp:

\[
\frac u2\tanh\frac{\pi u}2=\frac\pi4u^2+O(u^4),\qquad
\frac u2\coth\frac{\pi u}2=\frac1\pi+O(u^2).
\]

Consequently the physical spin density is not obtainable by inserting an
unspecified spin multiplicity into the spherical integral.  The Weyl group
(S_4) permutes the four channels transitively; their sum is Weyl invariant.

## 4. The corrected Dirac-square constant

The manuscript correctly has

\[
\rho_G=(3/2,1/2,-1/2,-3/2),\qquad |\rho_G|^2=5,
\]

which is the scalar Laplacian gap.  It is not the spin Dirac-square gap.
Parthasarathy's formula on the noncompact symmetric space is

\[
D_{F_0}^2=-\Omega_G+|\rho_K|^2-|\rho_G|^2.
\]

For a unitary principal series of the split group,

\[
\Omega_G=-(|\lambda|^2+|\rho_G|^2).
\]

On a compact Cartan of (SO(4)), write
(\operatorname{diag}(i\theta_1,-i\theta_1,
i\theta_2,-i\theta_2)).  The manuscript's trace normalization induces
the dual metric (rac12 I_2).  The positive (K)-roots are
(e_1-e_2,e_1+e_2), hence (\rho_K=e_1) and

\[
|\rho_K|^2=\frac12.
\]

Therefore

\[
D_{F_0}^2|_{\pi_{\chi_a,\lambda}}
=\left(|\lambda|^2+\frac12\right)\mathbf1.
\]

The former (+5) expression remains the scalar-spherical operator
(Q_{\mathrm{sph}}=-\Delta_{F_0}).  It is retained as the exact SC225
semifinite benchmark, but it is no longer identified with the geometric
spin Dirac square.

## 5. Semifinite consequences

Define the disjoint four-channel multiplier algebra

\[
\mathcal N_{F,\mathrm{spin}}
=\bigoplus_{a=1}^4L^\infty(\mathfrak a^*,\rho_a\,d^3\lambda)
\bar\otimes M_4(\mathbb C)
\]

with the trace displayed in section 1.  It is faithful, normal and
semifinite.  Bounded spectral sets have finite trace, so the vacuum spin
Dirac square has trace-compact resolvent in this algebra.

Each density has polynomial degree six on the three-dimensional spectral
parameter space.  Thus the fibre order remains (3+6=9), the compact-base
product order remains (13), and the transported trace-class half-plane
remains (\operatorname{Re}z>7).  Charge conjugation fixes every channel
because all four sign characters are real and self-inverse.

The finite-energy heat trace and all moments do change:

* the gap is (1/2), not (5);
* three tanh factors are replaced by coth factors in each channel;
* scalar-spherical moment values such as (f_6/f_5) are not automatically
  physical spinor moments and must be recomputed before phenomenological use.

## 6. What remains open

SC226 closes the vacuum spinor (K)-type measure, its multiplicities,
charge-conjugation channel action, Casimir constant and semifinite trace.
It does not prove that the five-term off-vacuum operator family is affiliated
with this direct-sum algebra.  The off-diagonal fields can mix the four
(M)-channels and may require a matrix-valued or crossed-product enlargement.
Uniform semifinite APS heat, relative-resolvent and Dirichlet-to-Neumann
trace-ideal estimates for that enlarged family remain the next spectral
obstacle.

## 7. Reproducibility

Run:

```powershell
python scripts/226_spinor_ktype_plancherel_lift.py
```

The script enumerates (M), performs the Frobenius projections, independently
checks the Spin(9)-to-Spin(4) branching by weights, constructs all four exact
densities, checks Weyl covariance and wall limits, derives both rho norms,
checks Parthasarathy cancellation, and guards the manuscript labels and scope.
