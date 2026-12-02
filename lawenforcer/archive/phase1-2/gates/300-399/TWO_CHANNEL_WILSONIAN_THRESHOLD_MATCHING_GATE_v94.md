# Two-channel Wilsonian threshold-matching gate (v94)

## Executive result

After the Plucker reduction, both conditions for the Standard-Model parent
vacuum are ordinary background-field two-point inequalities.  Around

\[
 \Delta_0=w e_{11},\qquad w^4=\frac{\mu}{\kappa^2},\qquad S_0=0,
\]

define the matched zero-momentum self-energies

\[
 \Pi_S(0):=a,
 \qquad
 \Pi_6(0):=4\mu\kappa^2c.
\]

Then the two projected inverse propagators are, up to positive wave-function
normalizations,

\[
 \boxed{\Gamma_S^{(2)}(0)=-2\mu+\Pi_S(0)},
 \qquad
 \boxed{\Gamma_6^{(2)}(0)=-2\mu\kappa^2+\Pi_6(0)}.
\]

Therefore Gate 320's global-vacuum conditions are exactly

\[
 \boxed{\Pi_S(0)>2\mu},
 \qquad
 \boxed{\Pi_6(0)>2\mu\kappa^2},
\]

equivalently \(a>2\mu\) and \(c>1/2\).

This is the main constructive result of Gate 324: the apparent two-leg versus
eight-leg mismatch of Gate 321 disappears in the broken-background Hessian.
The purity vertex uses six background \(\Delta_0\) legs and leaves two
fluctuating \((\mathbf1,\mathbf6)\) legs.  Both gates can therefore be decided
by one block-diagonal 1PI Hessian calculation, although their projections and
thresholds remain independent.

Fixing a Wilsonian subtraction convention makes the signs meaningful, but it
does not make them topological.  The present (Y^{14}) data still do not
supply the two projected spectral supertraces.  At strict bare matching
\(\Pi_S=\Pi_6=0\), so both channels fail.  Moreover, the simplest
determinant-only charged-saddle ansatz gives opposite signs in the two
channels and cannot pass both thresholds.

The exact audit is `scripts/324_two_channel_wilsonian_thresholds.py`.

## 1. Exact background Hessians

For an \(S\) fluctuation supported in \(\ker X_0\), write
\(SS^\dagger=\epsilon^2|v\rangle\langle v|\).  The quadratic potential is

\[
 \Delta P_S=(a-2\mu)\epsilon^2+O(\epsilon^4).
\]

For a normal parent fluctuation

\[
 \delta\Delta_\perp=\sum_{j=2}^4z_je_{2j},
 \qquad A_{1j}=wz_j,
\]

the undeformed parent and purity pieces give

\[
 \begin{aligned}
 \Delta P_0&=-2\mu\kappa^2\|A\|^2+O(\|A\|^4),\\
 c\,Q&=+4c\mu\kappa^2\|A\|^2+O(\|A\|^4).
 \end{aligned}
\]

Hence

\[
 \Delta P_6
 =2\mu\kappa^2(2c-1)\|A\|^2+O(\|A\|^4).
\]

This independently reproduces the global threshold \(c>1/2\).  It also
identifies the precise object that a boundary/ALE calculation must return:
the zero-momentum 1PI two-point kernel in the exterior-square channel.

## 2. Fixed Wilsonian scheme

Choose a physical matching scale \(M_\partial\), canonical positive kinetic
normalizations for the \(S\) and \(A\) fluctuations, and impose

\[
 \Pi_S(M_\partial)=\Pi_6(M_\partial)=0.
\]

Equivalently, this declares Gate 320's parent action to be the UV matching
action and fixes the two finite local counterterms there.  Integrating the
boundary/ALE shell down to scale \(\mu_R\) defines

\[
 \Pi_R(\mu_R)
 =\operatorname{FP}_{M_\partial}
 \mathsf P_R\frac{\delta^2\Gamma_{\rm shell}}
 {\delta\Phi_R^\dagger\delta\Phi_R}\bigg|_{p=0,\Delta_0},
 \qquad R=S,6.
\]

Here \(\mathsf P_S\) is the kernel-direction singlet projector and
\(\mathsf P_6\) is the Plucker/exterior-square projector.  Once these
conditions are fixed, adding an arbitrary finite counterterm would change the
matching theory rather than merely change notation.  Thus the inequalities
are operationally meaningful in this scheme.

## 3. Sign audit

The shell coefficient is a projected supertrace, schematically

\[
 \Pi_R(0)
 =\sum_n \sigma_{R,n}\,
 \frac{|g_{R,n}|^2}{\lambda_n^2},
\]

where \(\lambda_n^2>0\) follows from the spectral gap, while
\(\sigma_{R,n}\) contains statistics, APS phase, Euler-class orientation and
the sign of the physical vertex.  The gap fixes the denominators, not the
numerators or \(\sigma_{R,n}\).

Two elementary expansions expose the issue:

\[
 -\log\langle e^{-JO}\rangle
 =J\langle O\rangle-\frac12J^2\langle OO\rangle_c+\cdots
\]

for a positive bosonic covariance, whereas

\[
 -\operatorname{Tr}\log(D+V)
 =\cdots+\frac12\operatorname{Tr}(D^{-1}V)^2+\cdots
\]

has the opposite even-order determinant sign before phases and orientation.

For the canonical Wilson decomposition

\[
 \mathbf6=\mathbf3_{-2}\oplus\bar{\mathbf3}_{+2},
\]

the conjugate charged APS factor is

\[
 \omega+\bar\omega=-1.
\]

Consequently, under the **minimal determinant-only, positive-Euler,
canonical-orientation ansatz**, a neutral fermionic contribution can give
\(\Pi_S>0\), while the charged six receives the extra minus sign and gives
\(\Pi_6<0\).  That minimal ansatz cannot realize the parent vacuum.  This is
conditional, not a full no-go: bosonic sectors, different lifted vertices,
wall-crossing contributions or a nontrivial determinant orientation can
alter the supertrace.

## 4. Gate verdict

Gate 324 closes the matching architecture but not the numerical thresholds:

\[
 \begin{array}{c|c|c|c}
 \text{channel}&\text{bare curvature}&\text{required threshold}&
 \text{current matched value}\\ \hline
 S&-2\mu&\Pi_S>2\mu&0\\
 (\mathbf1,\mathbf6)&-2\mu\kappa^2&
 \Pi_6>2\mu\kappa^2&0
 \end{array}
\]

The next calculation is no longer an eight-point amplitude in isolation.  It
is the two-block background-field Hessian of the gauge-completed
boundary/ALE effective action, evaluated in one fixed subtraction scheme.
Gate 325 determines whether the existing (Y^{14}) periods select the
affine-(E_6) chamber and orientation needed to define that Hessian by
localization.

