# Constrained boundary-value flavour fit gate (v94)

**Gate 343 — 2026-07-20**

## Result

The fourteen-real-parameter Gate-338 boundary surface has now been transported
from

\[
 M_3=5.61\times10^9\ {\rm GeV}
\]

to \(\mu_0=172.69\,\mathrm{GeV}\) with the complete Gate-341 one-loop matrix
RGEs.  The evolving \(3\times3\) matrices were never projected back onto the
four boundary supports.

In the declared twenty-observable Dirac benchmark, the best bounded fit is

\[
 \boxed{q=(q_u,q_d,q_\nu,q_e)=(1,-1,0,1)}
\]

with

\[
 \boxed{\chi^2_{\rm bench}=3538.18,
 \qquad {\rm RMS}_{\rm standardized}=13.3007.}
\]

It therefore fails the declared benchmark by a wide margin.  The conclusion
is numerical evidence against this minimal common-spurion texture, not a
dataset-independent no-go theorem and not a precision global fit.

The same calculation establishes three useful positive facts:

1. the full-matrix boundary-value problem is numerically stable;
2. one-loop evolution really leaves the four-support matching surface;
3. the failure is much larger than the RGE integration error.

## 1. Boundary surface and parameter count

At \(M_3\), impose

\[
 Y_f=y_{f0}I+k_{fz}C+k_{f,ss}S+q_f\xi X,
 \qquad f=u,d,\nu,e,
\]

where the twelve \(y_{f0},k_{fz},k_{f,ss}\) are real and the one common
\(\xi\) is complex.  Thus the continuous dimension is

\[
 12+2=14.
\]

The residue charges \(q_f\in\{0,\pm1\}\) are discrete assignments, not fitted
continuous parameters.  The simultaneous transformation

\[
 (q_u,q_d,q_\nu,q_e)\mapsto
 -(q_u,q_d,q_\nu,q_e),\qquad \xi\mapsto-\xi
\]

is exact, so the \(3^4=81\) raw assignments reduce to 41 inequivalent classes.

The common-threshold branch is used: both singlet mediators and all heavy
Pati--Salam fields are matched at \(M_3\).  Their tree effects are already
encoded in the boundary coefficients.  Unknown finite flavour thresholds are
set to zero.  Gate 344's finite gauge thresholds affect the parent gauge
boundary values but do not add Yukawa fit parameters below \(M_3\).

## 2. Full matrix transport

The calculation integrates

\[
\begin{aligned}
16\pi^2\dot Y_u&={3\over2}(H_u-H_d)Y_u+(T-G_u)Y_u,\\
16\pi^2\dot Y_d&={3\over2}(H_d-H_u)Y_d+(T-G_d)Y_d,\\
16\pi^2\dot Y_\nu&={3\over2}(H_\nu-H_e)Y_\nu+(T-G_\nu)Y_\nu,\\
16\pi^2\dot Y_e&={3\over2}(H_e-H_\nu)Y_e+(T-G_e)Y_e,
\end{aligned}
\]

with \(H_f=Y_fY_f^\dagger\), the complete common trace \(T\), and analytic
one-loop running of the three Standard-Model gauge couplings.  These are the
Gate-341 left-handed-index equations.  Each Runge--Kutta state contains all
four complex \(3\times3\) matrices.

At the best point, the low-scale distances from
\(V_4=\operatorname{span}_{\mathbb C}\{I,C,S,X\}\) are

\[
 (9.53\times10^{-4},\ 1.58\times10^{-4},\
 4.58\times10^{-19},\ 2.62\times10^{-9})
\]

for \((u,d,\nu,e)\).  Thus the numerical trajectory confirms the analytic
Gate-341 statement that \(V_4\) is a boundary surface, not an invariant RGE
ansatz.

## 3. Declared benchmark

This is an existence/stress benchmark at \(\mu_0\), not an experimental
likelihood.  It uses representative running Yukawa singular values, CKM data
and normal-order Dirac-PMNS targets.  The standardized residuals use

\[
 \sigma_{\log_{10}m}=0.03\ {\rm dex},\qquad
 \sigma_{\log s_{ij}}=0.03,
 \qquad \sigma_\delta=0.10\ {\rm rad}.
\]

These are declared numerical tolerances rather than experimental covariance
errors.  There are twelve singular values and eight mixing observables,
giving twenty residuals for fourteen continuous boundary inputs.

The neutrino branch is Dirac.  A Majorana mass matrix, seesaw thresholds and
Majorana phases are not activated and cannot be inferred from this fit.

## 4. Bounded search and anti-hang design

The search is deliberately finite and checkpointed:

1. construct real three-support mass seeds for all four species;
2. scan all 41 sign-inequivalent residue classes without RGE transport;
3. run a six-step full-matrix RGE screen on the best three classes plus the
   CP-relevant and zero-charge controls;
4. refine the best two patterns with twenty RGE steps;
5. use three local starts for the leading pattern and retain the exact input
   point as one start, so refinement cannot worsen its seed;
6. evaluate the winner independently with 40 and 80 RK4 steps.

All optimizers have explicit function-evaluation caps and print progress
checkpoints.  The completed run takes tens of seconds rather than entering an
unbounded nested multistart search.

The discrete scan is exhaustive only at the algebraic ranking stage.  Five
representative/leading classes receive full RGE screening and two receive the
final refinement.  This is sufficient for the present stress test but is one
reason the result is not promoted to a theorem.

## 5. Best point

The best common spurion is

\[
 |\xi|=2.3634\times10^{-4},
 \qquad \arg\xi=1.69867.
\]

The fitted-to-target singular-value ratios are

| species | generation 1 | generation 2 | generation 3 |
|---|---:|---:|---:|
| \(u\) | 0.9991 | 2.3600 | 1.4709 |
| \(d\) | 1.1707 | 3.5778 | 1.9820 |
| \(\nu\) | 1.0041 | 0.8932 | 0.6444 |
| \(e\) | 1.1889 | 0.9097 | 0.5995 |

The largest mass discrepancy is

\[
 0.5536\ {\rm dex},
\]

compared with the declared \(0.03\)-dex band.

The mixing comparison is

| observable | target | fit |
|---|---:|---:|
| \(s_{12}^{\rm CKM}\) | 0.2250 | 0.1209 |
| \(s_{23}^{\rm CKM}\) | 0.04182 | 0.01348 |
| \(s_{13}^{\rm CKM}\) | 0.003732 | 0.006502 |
| \(\delta_{\rm CKM}\) | 1.196 | 6.2735 |
| \(s_{12}^{\rm PMNS}\) | 0.5514 | 0.9997 |
| \(s_{23}^{\rm PMNS}\) | 0.7570 | 0.9540 |
| \(s_{13}^{\rm PMNS}\) | 0.1490 | 0.1447 |
| \(\delta_{\rm PMNS}\) | 3.4383 | 3.1369 |

The problem is therefore not one isolated datum.  The common texture cannot
simultaneously hold the second/third-family hierarchies, the small quark
angles and the two large but nonmaximal lepton angles at this benchmark point.

## 6. Numerical diagnostics

The standardized-residual Jacobian has numerical rank

\[
 \operatorname{rank}J=14/14
\]

and condition number

\[
 \kappa(J)=1.37\times10^6.
\]

Thus all fourteen local directions are visible, but the surface is highly
sloppy.  This makes the large residual more informative than a tiny
parameter-error estimate would be, while also warning against interpreting
the best-fit parameter values as precise measurements.

For the same final parameter vector, the maximum change in any standardized
residual between 40- and 80-step RK4 transport is

\[
 \boxed{1.06\times10^{-5}}.
\]

This is six orders of magnitude below the \(13.30\) RMS failure.  RGE
integration error is not the cause.

The three-start leading-pattern refinement changes
\(\chi^2_{\rm bench}\) only from 3539.87 at the screening stage to 3538.18.
The reported minimum may still be local, but a viable point would need an
improvement by orders of magnitude, not a small optimizer correction.

## 7. Interpretation

This calculation changes the status of the minimal flavour completion:

- **kinematic sufficiency remains true:** \(I,C,S,X\) can generate general
  Hermitian support and nonzero CP invariants;
- **RGE consistency is now explicit:** full matrices can be transported from
  the fourteen-dimensional boundary surface without adding fit parameters;
- **phenomenological sufficiency is not supported:** the common one-complex-
  spurion surface misses the declared masses and mixings badly.

The wall is therefore related to the earlier generation/Yukawa walls.  The
programme has enough algebraic matrix support, but it still lacks enough
**independently normalized physical species tensors**.  Full matrix running
does not manufacture those boundary directions; it only curves the image of
the existing fourteen-dimensional surface.

The result points to a specific next model change rather than a broader
cosmological detour.  The smallest serious alternatives are:

1. replace the single common \(\xi X\) by a second independently normalized
   oriented species tensor;
2. allow a second Pati--Salam bidoublet or renormalizable \(H_{15}\) carrier,
   giving independent quark/lepton and up/down structures;
3. activate a declared Majorana sector and fit the lepton observables only
   after the seesaw thresholds are included;
4. compute finite heavy-field Yukawa thresholds and test whether they supply
   a new tensor direction rather than merely rescale the existing supports.

Options 1 and 2 enlarge the boundary data and must be charged honestly to the
parameter ledger.  Option 3 changes the neutrino problem but does not repair
the quark mass and CKM misses.  Option 4 is the only route that might enlarge
the effective low-energy tensor structure without simply declaring another
free tree-level matrix, but it requires the heavy-light Yukawa 1PI matching
that remains open after Gate 344.

## 8. Reproducibility

Run

```text
python -u scripts/343_constrained_boundary_value_flavour_fit.py
```

The script prints every search checkpoint, all leading residue assignments,
the final singular values and mixing observables, the low-scale complement
norms, Jacobian spectrum, 40/80-step convergence test and a dynamic PASS/FAIL
benchmark verdict.
