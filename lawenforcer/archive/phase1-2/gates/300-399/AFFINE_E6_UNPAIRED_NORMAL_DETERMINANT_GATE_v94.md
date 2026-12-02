# Affine-\(E_6\) unpaired constraint-normal determinant gate (v94)

## Executive verdict

The direct physical route can be evaluated far enough to decide its wall
behaviour without inventing the missing Mathai--Quillen partners.  At a
regular point of the affine-\(E_6\) quiver variety, define the positive
constraint-normal operator

\[
 K_\eta=d\mu_{x_\eta}d\mu_{x_\eta}^{\dagger}>0,
 \qquad \dim_{\mathbb R}K_\eta=3\dim\mathfrak g_v=318.
\]

Under \(x_\eta\mapsto\sqrt\varepsilon x_\eta\), its leading Hessian is
\(\varepsilon K_\eta\).  Therefore the ordinary real-boson determinant is

\[
 \Gamma^{(1)}_\perp(\varepsilon,0)
 =\frac12\log\det(\varepsilon K_\eta)
 =159\log\varepsilon+\frac12\log\det K_\eta.
\]

Let \(\rho_R=|\Phi_R|^2\), for \(R=S,6\), and let \(G_{R,0}\) be the
leading field-dependent normal Hessian.  The projected quadratic coefficient
is

\[
 \Pi_R^\perp(\varepsilon\eta)
 =\frac{A_R^\perp(\eta)}{\varepsilon}
   +C_R^\perp(\eta)+O(\varepsilon),
 \qquad
 A_R^\perp(\eta)
 =\frac12\operatorname{Tr}(K_\eta^{-1}G_{R,0}),
 \qquad B_R^\perp=0.
\]

Consequently:

1. if the physical insertion is a nonzero norm-square,
   \(G_{R,0}\succeq0\), then \(A_R^\perp>0\);
2. the resulting positive threshold diverges as \(1/\varepsilon\), so it has
   no finite \(\varepsilon\downarrow0\) wall value;
3. the 318-mode finite determinant itself produces no
   \(B_R\log\varepsilon\) term at quadratic order;
4. this pole is infrared failure of decoupling, **not a Wilsonian threshold**
   that can be used to close Gate 324 at the singular wall.

The route therefore yields a conditional sign but not the desired finite
numbers.  It also isolates the next decisive calculation: determine the
collapse order of the physical ALE pushforward vertex.  If
\(G_R(\varepsilon)=O(\varepsilon)\), the pole disappears and a finite
coefficient survives.  Neither the existing 3-by-3 tip Green kernel nor the
universal ADHM projector fixes that order.

The exact numerical audit is
`scripts/328_affine_e6_unpaired_normal_determinant.py`.

## 1. Which operator is being integrated out

For the committed dimension and framing vectors

\[
 v=(6,3,0,5,4,4,2),\qquad w=(0,0,1,0,3,0,0),
\]

the quiver gauge algebra, ambient representation, and moment-map target have
dimensions

\[
 \dim\mathfrak g_v=\sum_i v_i^2=106,
 \quad \dim_{\mathbb R}\mathbb M=448,
 \quad \dim_{\mathbb R}(\mathfrak g_v^*\otimes\mathbb R^3)=318.
\]

At a regular stable point, \(d\mu\) is surjective.  Hence

\[
 K_\eta=d\mu d\mu^\dagger
\]

is a positive 318-by-318 operator on the constraint target.  Gate 326 proved
the scaling identity

\[
 d\mu_{\sqrt\varepsilon x}^{\dagger}
 d\mu_{\sqrt\varepsilon x}
 =\varepsilon d\mu_x^{\dagger}d\mu_x.
\]

The nonzero spectra of \(d\mu^\dagger d\mu\) and
\(d\mu d\mu^\dagger\) agree, so the target-space normal operator also scales
linearly in \(\varepsilon\).

The present gate deliberately does not add the 318 fermionic
constraint-antighosts of the Mathai--Quillen completion.  It computes the
ordinary unpaired real-boson determinant selected as route 2 in Gate 327.

## 2. Exact small-\(\varepsilon\) expansion

Write the most general analytic leading expansion relevant to a quadratic
background insertion as

\[
 \mathcal L_\perp(\varepsilon,\rho_R)
 =\varepsilon K+\varepsilon^2K_1
  +\rho_R(G_{R,0}+\varepsilon G_{R,1})
  +O(\varepsilon^3,\rho_R\varepsilon^2,\rho_R^2).
\]

For real bosonic variables,

\[
 \Gamma^{(1)}_\perp=\frac12\operatorname{Tr}\log\mathcal L_\perp.
\]

Differentiating at \(\rho_R=0\) gives

\[
\begin{aligned}
 \Pi_R^\perp(\varepsilon\eta)
 &=\left.\partial_{\rho_R}\Gamma^{(1)}_\perp
   \right|_{\rho_R=0}\\
 &=\frac1{2\varepsilon}\operatorname{Tr}(K^{-1}G_{R,0})\\
 &\quad+\frac12\operatorname{Tr}\!\left(
 K^{-1}G_{R,1}-K^{-1}K_1K^{-1}G_{R,0}
 \right)+O(\varepsilon).
\end{aligned}
\]

Thus

\[
 \boxed{A_R^\perp=\tfrac12\operatorname{Tr}(K^{-1}G_{R,0}),
 \qquad B_R^\perp=0,}
\]

and

\[
 \boxed{C_R^\perp=\tfrac12\operatorname{Tr}\!\left(
 K^{-1}G_{R,1}-K^{-1}K_1K^{-1}G_{R,0}
 \right).}
\]

The statement \(B_R^\perp=0\) is restricted to this finite 318-dimensional
analytic block.  A continuum ALE pushforward or a separate renormalized
spectral density could generate logarithms, but that is additional operator
data and is not present in the direct finite block.

## 3. Signs

Because \(K>0\), if \(G_{R,0}\succeq0\), then

\[
 K^{-1/2}G_{R,0}K^{-1/2}\succeq0
\]

and therefore

\[
 A_R^\perp\ge0,
\]

with strict inequality exactly when \(G_{R,0}\ne0\).  This is the sign
available from the direct bosonic route.  It applies to the geometric
norm-square insertion before any independently signed APS or species vertex
is introduced.  If the physical pushforward makes \(G_{R,0}\) indefinite,
its sign must instead be calculated from that vertex.

The next background order is not stabilizing.  With
\(\rho_R=|\Phi_R|^2\), the self-quartic term is

\[
 -\frac{\rho_R^2}{4\varepsilon^2}
 \operatorname{Tr}\bigl[(K^{-1}G_{R,0})^2\bigr],
\]

and the mixed \(S\)-six term is

\[
 -\frac{\rho_S\rho_6}{2\varepsilon^2}
 \operatorname{Tr}(K^{-1}G_{S,0}K^{-1}G_{6,0}).
\]

They are nonpositive for simultaneously positive commuting insertions.  This
is the familiar concavity of \(\log\det\) and shows why the divergent
quadratic term cannot be read in isolation as a completed stable potential.

The finite coefficient \(C_R^\perp\) has no universal sign: the
\(-K^{-1}K_1K^{-1}G_{R,0}\) contribution competes with \(G_{R,1}\).

## 4. What happened to chamber independence

Gate 327 fixed the reflection determinant character to \(+1\).  Therefore,
for a reflection functor represented by an orthogonal/unitary map \(U_i\),

\[
 K_{s_i\eta}=U_iK_\eta U_i^{-1},\qquad
 G_{R,0}(s_i\eta)=U_iG_{R,0}(\eta)U_i^{-1}
\]

implies

\[
 A_R^\perp(s_i\eta)=A_R^\perp(\eta).
\]

Thus the pole coefficient is equal on Weyl-related rays.  This does not prove
constancy under a continuous change of \(\eta\) not generated by conjugation.
The trace
\(\operatorname{Tr}(K_\eta^{-1}G_R(\eta))\) can vary continuously while
all operators remain positive and regular.  More importantly, if
\(A_R^\perp>0\), \(\Pi_R\) has no finite wall limit at all, so equality of
finite chamber limits is no longer the relevant question.

## 5. Why the existing Green kernel and projector do not finish the trace

There are three distinct objects in the ledger:

1. Gate 307's affine-Cartan pseudoinverse compressed to the pointed tips is a
   3-by-3 generation propagator \(G_{\rm tip}\).
2. Gate 327's universal projector
   \(P_{\ker}=1-\mathbb D(\mathbb D^\dagger\mathbb D)^{-1}\mathbb D^\dagger\)
   fixes the universal instanton-bundle image and hence the singlet and
   exterior-square carriers.
3. The present \(K_\eta=d\mu d\mu^\dagger\) is a 318-by-318 normal Hessian
   at a specified stable ADHM point.

The first object cannot be substituted for the third: their spaces and
dimensions differ.  The second fixes an image but not a metric spectrum or
the normalization of a field-dependent Hessian.  Even after imposing
positivity and reflection covariance, the replacements

\[
 G_R\mapsto\lambda_R G_R,
 \qquad K\mapsto\alpha K,
 \qquad \lambda_R,\alpha>0,
\]

preserve all current structural constraints but send

\[
 A_R^\perp\mapsto\frac{\lambda_R}{\alpha}A_R^\perp.
\]

Hence neither numerical \(A_S,A_6\) nor their ratio follows from the current
data.  One needs an explicit stable representative \(x_\eta\), its
gauge-fixed metric, and the physical species-dependent ALE pushforward
vertices that define \(G_S\) and \(G_6\).

## 6. The collapse-order trichotomy

The most useful output of the direct route is a sharper target.  Suppose

\[
 G_R(\varepsilon\eta)=\varepsilon^{q_R}\widehat G_R+o(\varepsilon^{q_R}).
\]

Then

\[
 \Pi_R^\perp(\varepsilon\eta)
 \sim\frac12\varepsilon^{q_R-1}
 \operatorname{Tr}(K_\eta^{-1}\widehat G_R).
\]

Therefore:

\[
\begin{array}{c|c|c}
q_R&\Pi_R^\perp&\text{wall result}\\ \hline
0&A_R/\varepsilon&\text{IR pole; no finite threshold}\\
1&\text{finite nonzero}&\text{candidate finite matching coefficient}\\
>1&0&\text{normal block decouples from the channel}
\end{array}
\]

The scale-invariant universal projector does not determine \(q_R\).  The
power comes from the ALE measure/pushforward, the normalized physical vertex,
and the way the external \(S\) or Plucker-six carrier is coupled to the
constraint-normal modes.

This is the **collapse-order test**: compute the homogeneity of the complete
physical vertex under \(x\mapsto\sqrt\varepsilon x\).  It is narrower and
more decisive than attempting a raw 318-by-318 numerical determinant before
the vertex has been defined.

## 7. Wilsonian interpretation

Formally, a positive \(A_S\) or \(A_6\) eventually exceeds the Gate-324
inequalities

\[
 \Pi_S>2\mu,\qquad \Pi_6>2\mu\kappa^2
\]

as \(\varepsilon\downarrow0\).  This is not a valid stabilization result.
The same limit sends the eigenvalues of the modes being integrated out to
zero:

\[
 \lambda_a(\mathcal L_\perp)=\varepsilon\lambda_a(K)+\cdots.
\]

Once those eigenvalues are at or below the external momentum or matching
scale, the modes are light and must remain in the low-energy theory.  The
divergent Gaussian partition function and the \(1/\varepsilon\) response are
an infrared signal of that failure of decoupling.  A counterterm depending
on the FI ray could cancel the pole algebraically, but its coefficient would
be precisely new polarization/matching input rather than a prediction of the
committed \(Y^{14}\) data.

## 8. Gate verdict and next route

The direct unpaired determinant route is therefore closed at the universal
level:

\[
\begin{array}{c|c}
\text{quantity}&\text{result}\\ \hline
\Gamma_\perp^{(1)}(\varepsilon,0)&159\log\varepsilon+O(1)\\
A_R^\perp&\frac12\operatorname{Tr}(K^{-1}G_{R,0})\\
\operatorname{sign}A_R^\perp&+\text{ for a nonzero norm-square vertex}\\
B_R^\perp&0\text{ for the finite normal block}\\
C_R^\perp&\text{finite formula, numerically undetermined}\\
\text{finite wall threshold}&\text{fails if }G_{R,0}\ne0
\end{array}
\]

The next highest-leverage route is not to diagonalize an unspecified
318-by-318 matrix.  It is to derive the scaling exponent \(q_R\) for the
complete physical ALE pushforward in both channels.  Three outcomes are then
clean:

1. \(q_S=q_6=1\): compute the finite traces and return directly to the two
   Gate-324 inequalities;
2. either \(q_R=0\): retain the corresponding normal modes in a wall EFT, or
   introduce a nonzero physical resolution/matching scale;
3. either \(q_R>1\): this determinant cannot repair that channel, forcing a
   different physical source of the missing Hessian.

## Primary references

- P. B. Kronheimer, *The construction of ALE spaces as hyper-Kaehler
  quotients*, J. Differential Geom. 29 (1989), 665--683.
- H. Nakajima, *Instantons on ALE spaces, quiver varieties, and Kac--Moody
  algebras*, Duke Math. J. 76 (1994), 365--416.
- M. F. Atiyah and L. Jeffrey, *Topological Lagrangians and cohomology*,
  J. Geom. Phys. 7 (1990), 119--136.
