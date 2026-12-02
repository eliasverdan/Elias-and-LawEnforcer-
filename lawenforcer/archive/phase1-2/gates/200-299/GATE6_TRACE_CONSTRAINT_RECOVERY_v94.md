# Gate-6 recovery I: constrained trace and corrected quartic target (SC261)

## Result

The first predictive recovery attempt gives two decisive results.

1. **The MacDowell--Mansouri constrained formulation is physically healthy,
   but it has no trace-mode determinant.**  It cannot generate
   \(D_{\rm tr}\) or a trace-induced Higgs quartic.
2. **The numerical target used by the old Morse-threshold closure is stale.**
   Re-running the programme's own minimal SM-plus-adjoint system from the
   actual threshold \(M_3=5.61\times10^9\) GeV reduces the required high-scale
   shift from \(0.0286\) to approximately \(0.016\).

Thus the old coincidence

\[
\frac{31}{36}\frac{\log189}{16\pi^2}\simeq0.02858
\]

neither follows from the constrained theory nor matches the current scale
ledger.

## 1. What the fixed-norm constraint actually does

Let the first-order gravitational Higgs have five components and impose

\[
C(\Phi)=\Phi^A\Phi_A-\ell^2=0
\]

with a Lagrange multiplier.  Around \(\Phi_0=\ell e_5\), the linearized
constraint is

\[
\delta C=2\ell\,\delta\Phi^5=0.
\]

The radial/conformal fluctuation is therefore absent from the tangent space.
In polar variables the constrained measure is

\[
d^5\Phi\,\delta(\Phi^2-\ell^2)
=\frac{\ell^3}{2}\,d\Omega_4,
\]

which is a constant at fixed \(\ell\).  Gauge fixing the four broken
\(SO(1,4)/SO(1,3)\) directions gives an algebraic Faddeev--Popov factor
proportional to \(\ell^4\), also constant.  Neither factor depends on the
independent light \(\nu\)-Higgs background.

Consequently the reduced Hessian is the Hessian restricted to tangent/gauge
cohomology.  It contains no radial block
\(-\partial^2+M_{m tr}^2(H)\), hence no factor
\(\tfrac12\log\det P_{\rm tr}(H)\).  A constraint can remove the wrong-sign
state or a propagating Morse mode can produce a determinant; one cannot use
both descriptions simultaneously without an explicit equivalence that
recreates the same reduced determinant.  The existing SC186 script supplies
no canonical transformation, BV map, constraint ghost complex, or Jacobian
that does so; its claimed duality is asserted by unconditional checks.

If one makes \(\ell\) or the constraint surface depend on \(H\), the measure
can generate an \(H\)-dependent local term, but that dependence is a new
portal function and must itself be matched.  It is not fixed by the MM
constraint.

## 2. The old quartic target used an obsolete threshold

SC37/SC59 use

\[
M_{\rm KK}^{\rm ref}=10^{13}\ {\rm GeV}
\]

when switching on the two adjoint Weyl multiplets.  The current scale ledger
instead has

\[
M_3=5.61\times10^9\ {\rm GeV}.
\]

Using the same RG equations and changing only that threshold gives:

| Evaluation scale | \(\lambda\) with old \(10^{13}\) threshold | required shift to \(0.0176\) | \(\lambda\) with actual \(M_3\) | corrected required shift |
|---|---:|---:|---:|---:|
| \(4.58\times10^{14}\) GeV | \(-0.010989\) | \(0.028589\) | \(0.000735\) | \(0.016865\) |
| \(7.46\times10^{14}\) GeV | \(-0.010965\) | \(0.028565\) | \(0.001989\) | \(0.015611\) |

Adding the advertised trace number \(0.028584\) on the actual branch yields
\(\lambda=0.0293\) or \(0.0306\), overshooting the target by
\(0.0117\)--\(0.0130\).  This is far beyond the quoted
\(8\times10^{-4}\) quartic uncertainty.

SC133's statement that the result is robust because the threshold and target
are scale independent is therefore incorrect: the renormalized running
quartic at the matching scale changes when the active-field threshold moves.

This corrected number is still provisional.  The script switches on only the
adjoint zero modes and does not include the full KK tower beginning at
\(M_3\).  Gate 6 therefore needs a piecewise tower match before *any* precise
high-scale target is final.

## 3. Healthy-sector replacement audit

The existing SC37 inventory remains useful after changing its target.

- The minimal eight-mode gauge-size estimate is \(0.01021\).  It is below even
  the corrected \(0.0156\)--\(0.0169\) requirement.
- The diagnostic 24-mode estimate is \(0.03063\), now almost twice the
  corrected target.  It was never a calculated coefficient: the portal,
  masses, group factors, ghost contribution and subtraction scheme are not
  specified.
- The coset scalars have no established \(|\nu|^2|\phi|^2\) portal, so they
  give no independent one-loop threshold in the stated action.
- The adjoint \(45\) has no Higgs Yukawa in the repaired action.  Adding one
  would introduce new matching data and a fermionic contribution of the wrong
  sign for the desired simple positive repair.
- The compact-gauge/KK route is physically admissible, but SC198 already shows
  that the one-sided vector tower is power-law divergent.  A relative
  holonomy calculation with the complete ghost and scalar system is required.

## 4. Surviving predictive route

The only route still capable of closing the Higgs part of Gate 6 without a new
unphysical state is a **healthy holonomy-relative KK match**:

\[
\Gamma_{\rm rel}[H]
=\Gamma_{W}[H]-\Gamma_{0}[H],
\qquad
\Delta\lambda_{\rm KK}
=\frac1{4!}\frac{\partial^4\Gamma_{\rm rel}}{\partial h^4}\Big|_{h=0}.
\]

It must use the actual \(S^3/T^*\) multiplicities, the normalized action of
every broken compact generator on the \(\nu\) doublet, vector/Goldstone/ghost
cancellation, and the same subtraction on the Wilson and trivial sectors.
Because local divergences are holonomy blind, their difference is the only
plausible scheme-stable quantity.  The result must then be matched at \(M_3\)
and run to the higher scale with a residual \(M_3\)-matching uncertainty.

## Verdict

**The constrained-trace recovery closes negative:** it restores positivity by
removing the radial mode and therefore removes its determinant.  It cannot
rescue the trace/Higgs threshold.  The healthy KK-relative calculation is the
remaining predictive attempt, but its target must be recomputed together with
the tower rather than fixed to the obsolete \(0.0286\).

## Reproduction

```powershell
python scripts/261_constrained_trace_corrected_target.py
```
