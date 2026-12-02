# Boundary-deformed parent vacuum gate (v94)

## Question and strict answer

Can the boundary generation order parameter already obtained in the low-energy EFT repair both defects of the compact parent Pati--Salam potential: the negative \(S\)-direction at the charged stationary point and the preference for the rank-two charged orbit?

There is a sharp conditional answer.  At fixed boundary condensate, precisely two independent gauge-invariant deformations suffice:

1. a positive \(S\)-mass shift; and
2. a purity-sensitive invariant of \(X=h(\Delta)^\dagger h(\Delta)\).

They give a global rank-one, \(S=0\) minimum in the enlarged positive cone.  Neither deformation works alone.  The present \(Y^{14}\) construction, however, does **not** yet derive either coefficient before symmetry breaking.  Its boundary field is defined only after the Standard-Model equalizer has been imposed, so using that field to cause the same breaking would be circular without a Pati--Salam-covariant lift.

Thus this gate produces a minimal conditional completion and an exact matching target, not a derivation of the vacuum from the current bare data.

## 1. Parent potential and its two independent failures

Write

\[
 X=h^\dagger h\succeq0,\qquad Y=SS^\dagger\succeq0,
\]

and suppress an overall positive normalization.  The compact parent potential audited in Script 308 is

\[
 P_0(X,Y)=\frac12\operatorname{tr}X^2+2\operatorname{tr}(XY)
 +\operatorname{tr}Y^2-\mu\operatorname{tr}X-2\mu\operatorname{tr}Y,
 \qquad \mu>0.
\]

At the rank-one and rank-two charged stationary points one has \(Y=0\), but every kernel direction of \(X\) contains

\[
 \Delta P_0=-2\mu\epsilon^2+\epsilon^4,
\]

so the Hessian eigenvalue is \(-4\mu\).  Moreover, at \(Y=0\) the rank-two stratum reaches \(-2\mu^2\), whereas the rank-one stratum reaches only \(-\mu^2/2\).  Stability and orbit selection are therefore separate problems.

## 2. Minimal gauge-safe deformation

Consider the effective, boundary-induced potential

\[
 P_{a,c}(X,Y)=P_0(X,Y)+a\operatorname{tr}Y
 +c\,Q(X),
\]

with

\[
 Q(X)=(\operatorname{tr}X)^2-\operatorname{tr}X^2
      =2\sum_{i<j}\lambda_i\lambda_j\geq0.
\]

Both additions are Pati--Salam gauge invariants.  The first is the effective \(S\)-mass portal.  The second is the lowest invariant at the same \(X^2\) order that vanishes exactly on the rank-at-most-one cone and hence can distinguish purity.  A universal shift proportional only to \(\operatorname{tr}X\) cannot do this.

### Theorem (global rank-one cone minimum)

If

\[
 a\geq2\mu,\qquad c>\frac12,
\]

then on the full cone \(X,Y\succeq0\),

\[
 \min P_{a,c}=-\frac{\mu^2}{2},
\]

and every minimizer obeys

\[
 Y=0,\qquad \operatorname{rank}X=1,\qquad \operatorname{tr}X=\mu.
\]

Proof.  Since \(X,Y\succeq0\), \(\operatorname{tr}(XY)\geq0\), and

\[
 \operatorname{tr}Y^2+(a-2\mu)\operatorname{tr}Y\geq0,
\]

with equality at \(Y=0\).  Put \(s=\operatorname{tr}X\) and \(q=\operatorname{tr}X^2\leq s^2\).  Then

\[
 P_{a,c}(X,0)=\left(\frac12-c\right)q+cs^2-\mu s.
\]

For \(c>1/2\), the coefficient of \(q\) is negative, so fixed \(s\) is minimized by \(q=s^2\), which for a positive matrix is precisely rank at most one.  The remaining expression is \(s^2/2-\mu s\), minimized at \(s=\mu\).  This proves the claim.  The decomposable rank-one \(\Delta\) orbit is the orbit whose connected stabilizer was already shown to be the Standard Model group.

The boundary value \(a=2\mu\) is semidefinite in the \(S\) sector; \(a>2\mu\) gives a strictly positive kernel-direction Hessian.  For a strict local mass gap one therefore needs \(a>2\mu\).

## 3. Necessity of both structures

- If \(a<2\mu\), choose \(Y\) in a kernel direction of a rank-one \(X\).  Its quadratic coefficient is negative, so the charged point remains unstable regardless of \(c\).
- If \(c=1/2\), the \(X\)-energy depends only on \(\operatorname{tr}X\), and all ranks with trace \(\mu\) are degenerate.
- If \(c<1/2\), spreading fixed trace among additional eigenvalues lowers the energy; rank one is not selected.
- Raising only the \(S\)-mass (\(a\geq2\mu,c=0\)) removes the old \(Y\) minimum but retains the rank-two preference.
- Adding only the purity penalty (\(c>1/2,a=0\)) selects the charged rank but leaves the exact \(-4\mu\) \(S\)-Hessian defect.

This also rules out the tempting single-scalar portal \(\rho^2\operatorname{tr}X\) as a complete repair: it merely shifts the radial coefficient \(\mu\) and is blind to rank.

## 4. Relation to the boundary generation field

After condensation, an even boundary field \(\rho\) could *parameterize* the two effective coefficients, for example

\[
 a=\alpha_\partial\rho_*^2,
 \qquad c=c_\partial\rho_*^2/M_\partial^2,
\]

so the conditional inequalities become

\[
 \alpha_\partial\rho_*^2>2\mu,
 \qquad c_\partial\rho_*^2/M_\partial^2>\frac12.
\]

The boundary EFT of Gate 309 gives, in its supercritical phase,

\[
 \rho_*^2=-m_{\rm eff}^2/\lambda_R,
\]

and Gate 310 gives the exact four-fermion threshold

\[
 G_4\Lambda^2>4\pi^2\frac{167}{39}
 =169.048608716\ldots .
\]

These facts do not yet match \(\alpha_\partial\) or \(c_\partial\).  More importantly, the audited \(\rho\) line is the \(C_{0L}\) generation coefficient in the already equalized Standard-Model boundary theory.  No Pati--Salam-covariant field or composite whose pre-breaking exchange generates the two portals has been constructed.  Treating \(\rho_*\) as their source is consequently a valid two-stage EFT ansatz but not yet a noncircular derivation.

At strict bare level the earlier audits give (G_4=0) and no matched portal coefficients, so the current construction sits at (a=c=0) and fails both inequalities.

## 5. Exact (M_3) matching target

A successful microscopic completion must now produce the following data from one gauge-completed boundary/ALE calculation:

\[
 \mathcal M_{M_3}=
 (G_4,\alpha_\partial,c_\partial,M_\partial;
   \zeta,T,\widetilde{\det},\mathcal O,\Gamma,\mathrm{or};
   \Xi,\mathcal I_{16}).
\]

Here:

- \(G_4\) must cross the exact boundary-condensation threshold;
- \(\alpha_\partial,c_\partial\) must obey the two vacuum inequalities after solving the gap equation;
- the six middle entries are the stability chamber, physical torus, determinant lift, operator insertion, integration cycle and orientation required by the affine-(E_6) localization gate;
- \(\Xi\) is the finite KK correspondence from Gate 318, and \(\mathcal I_{16}\) is the still-missing total physical index-to-matter coupling that turns the regular coefficient result into three physical \(16\)'s.

For the Yukawa cascade, the same microscopic calculation must contain at least two nonproportional gauge-completed species tensors.  A single charged insertion can support only the down/neutrino pair, gives equal Galois-conjugate phases and has \(J=0\); it cannot generate all four species or physical CP violation.

## 6. Gate verdict and next move

The parent-vacuum problem is no longer an unstructured search.  It has been reduced to two sign-and-size tests:

\[
 \boxed{a>2\mu},\qquad \boxed{c>1/2}.
\]

This is a real positive result: if a gauge-completed boundary construction supplies these two coefficients, the compact parent potential has a global rank-one/SM minimum and no competing \(S\)-condensed minimum on the positive cone.  But the coefficients are new Wilson data at present, and the known \(C_{0L}\) boundary field cannot be used pre-breaking without a Pati--Salam-covariant lift.

The highest-leverage next calculation is therefore not another vacuum scan.  It is the construction (or no-go classification) of the smallest Pati--Salam-invariant boundary/ALE correlator whose low-energy expansion has independent projections onto

\[
 \operatorname{tr}Y
 \quad\text{and}\quad
 (\operatorname{tr}X)^2-\operatorname{tr}X^2.
\]

That calculation would simultaneously decide whether the conditional parent vacuum is realized and provide the missing operator insertions needed by the affine-\(E_6\) localization program.
