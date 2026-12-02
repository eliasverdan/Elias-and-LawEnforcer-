# Affine-E6 local regulator-family stencil / physical-promotion gate (v94)

**Registration fixed on 2026-08-04 before the first Script-466 certificate
run.**

**Planned certificate:**
scripts/466_affine_e6_local_regulator_family_stencil.py

## 1. Question

What is the strongest completed-wall family that can actually be instantiated
from the committed repository data, without silently introducing a selected
K3 metric, a new FI direction, a wall eigensystem, or fitted neutrino data?

Gate 465 established the contract for a physical \(C^2\) family and found its
eight-file package absent. Script 466 now attempts construction rather than
another abstract Hessian audit. Its permitted positive result is a
machine-readable family only at the level genuinely supplied by the sources.

The committed numerical seed is the affine-\(E_6\)
Kronheimer--Nakajima/ADHM stable point cached by Script 448 from the Script-418
calculation:

\[
 (B_1,B_2,i,j)_0,\qquad \varepsilon_0=0.8.
\]

This point is a local quiver/fiber representative. It is not a selected global
K3 vacuum and contains no pointwise Ricci-flat K3 metric.

## 2. Coordinate and scope separation

Three different variable classes are kept disjoint:

\[
 x=(q,u)\quad\hbox{physical vacuum coordinates},\qquad
 s>0\quad\hbox{auxiliary regulator scale},\qquad
 y\in\mathbb C^2\quad\hbox{spatial fiber coordinate}.
\]

Script 466 sets

\[
 \text{physical coordinates}=\varnothing
\]

for its serialized package. It varies \(s\), evaluates the fiber map at fixed
scaled coordinate \(y\), and never calls either variable a physical modulus.
The output lives only under

regulator_family_data/sc466_affine_e6/.

It must not create, copy into, or modify family_data/. In particular:

1. the local ADHM kernel projector is not the global completed-wall
   Dirac/Riesz projector;
2. the 24-dimensional affine-\(E_6\) instanton deformation cohomology is not
   the Gate-465 physical K3-vacuum tangent;
3. the cap integration coordinate is not \(s\) or \(x\); and
4. a fixed generic FI ray is an auxiliary regulator choice, not an
   action-selected resolution direction.

## 3. Exact homogeneous local family

The hyperkahler moment-map homogeneity gives the exact scaled family

\[
\begin{aligned}
 B_{1,s}&=sB_{1,0},&
 B_{2,s}&=sB_{2,0},&
 i_s&=s i_0,&
 j_s&=s j_0,\\
 \varepsilon_s&=s^2\varepsilon_0,&
 Z_s&=s^2 Z_0.
\end{aligned}
\]

For

\[
\mu_{\mathbb C}=[B_1,B_2]+ij
\]

and

\[
\mu_{\mathbb R}=\frac12\left(
[B_1,B_1^\dagger]+[B_2,B_2^\dagger]
+i i^\dagger-j^\dagger j\right),
\]

one therefore has

\[
\mu_{\mathbb C,s}=s^2\mu_{\mathbb C,0},\qquad
\mu_{\mathbb R,s}-Z_s
=s^2(\mu_{\mathbb R,0}-Z_0).
\]

The squared moment residual scales as \(s^4\). The exact regulator jets are

\[
 X_s=sX_0:\quad X'_s=X_0,\quad X''_s=0,
\]

and

\[
 M_s=s^2M_0:\quad M'_s=2sM_0,\quad M''_s=2M_0.
\]

These identities must be checked against centered finite differences at two
step refinements. They are regulator derivatives, not \(x\)-derivatives.

## 4. Scaled fiber projector

At \(p=sy\), the affine-\(E_6\) ADHM map satisfies

\[
 \mathcal A_s(sy)=s\mathcal A_0(y),\qquad
 H_s(sy)=\mathcal A_s^\dagger\mathcal A_s=s^2H_0(y).
\]

Consequently the rank-four kernel projector in the scaled trivialization is

\[
 P_s(sy)=P_0(y).
\]

Script 466 must directly reconstruct the \(96\times100\) map from the cached
stable point and verify:

1. four numerical zero eigenvalues separated from the fifth;
2. \(H_s=s^2H_0\) and fifth-eigenvalue scaling;
3. projector Hermiticity and idempotence;
4. projector invariance over at least three \(s\)-levels; and
5. vanishing first and second \(s\)-jets within the numerical error.

This is a genuine local fiber-projector family. It is not evidence that the
global wall operator, its domain, or its Riesz projector has been
discretized.

## 5. Pregluing interface

The local family is compatible with the separately proved cutoff-pregluing
scaling on a fixed generic FI ray,

\[
 \boldsymbol\zeta=t^2\eta,\qquad
 r_t=t^\alpha,\qquad 0<\alpha<\frac23.
\]

For the registered display choice \(\alpha=1/2\), the raw neck orders are

\[
 g_{t,\eta}-g_0=O(t^2),\qquad
 A_{t,\eta,a}-A_{0,a}=O(t^{1/2}).
\]

These orders and the raywise generalized resolvent/Riesz convergence theorem
are provenance metadata only. The repository does not supply the exact
global family \((g_t,A_{t,a})\), comparison maps, absolute error constants, or
a numerical global operator matrix. Script 466 must not serialize the local
quiver block as if those objects existed.

## 6. Serialized auxiliary package

All files share one package ID:

1. manifest.json -- source hashes, coordinate roles, scales, provenance and
   non-promotion flags;
2. quiver_family.npz -- the scaled stable-point arrays, moment values,
   residuals and analytic/finite-difference regulator jets;
3. deformation_dimension_ledger.npz -- only the exact
   \((C^0,C^1,C^2,H^1)=(106,448,318,24)\) complex-dimension ledger;
4. fiber_projector_family.npz -- the scaled fiber maps' spectral gaps and
   rank-four projectors;
5. physical_promotion_gap.json -- file-by-file comparison with Gate 465's
   eight physical-family requirements; and
6. hashes.json -- artifact hashes and the common package ID.

The dimension ledger does not claim that a numerical \(H^1\) quotient basis
has been constructed. No cap proxy is serialized unless it is recomputed from
its own spatial quadrature and labeled as such.

Every output manifest must contain:

\[
\begin{gathered}
\texttt{physical\_family=false},\quad
\texttt{selected\_vacuum=false},\\
\texttt{global\_completed\_wall=false},\quad
\texttt{physical\_coordinates=[]},\\
\texttt{regulator\_coordinates=[s]},\quad
\texttt{physical\_promotion=false}.
\end{gathered}
\]

## 7. Certificate tiers

### S -- source and role audit

1. Authenticate the cached stable point and its producing Script-448 source.
2. Confirm the committed \(\varepsilon_0\), moment-map residual and dimension
   ledger.
3. Confirm that the selected-vacuum invariants give the FI origin and no
   canonical signed resolution tangent.
4. Confirm that pregluing supplies a regulator theorem but no exact/global
   numerical K3 family.
5. Confirm that the local fiber projector, instanton deformation space and
   spatial cap coordinate have the distinct roles declared above.

### F -- homogeneous quiver family

1. Recompute the base complex and real moment maps.
2. Instantiate at \(s=(1,1/2,1/4)\).
3. Verify exact array, FI, moment and squared-residual scaling.
4. Verify the base residual remains within the committed tolerance.

### J -- regulator two-jets

1. Compare analytic first and second \(s\)-derivatives of the quiver arrays
   and moment maps with two centered-difference refinements.
2. Verify convergence of the finite-difference discrepancies.
3. Label every derivative as auxiliary.

### K -- scaled fiber kernel

1. Reconstruct the ADHM maps at a fixed registered \(y\).
2. Verify rank, gap, scaling, Hermiticity and idempotence.
3. Verify the projector's first and second regulator jets vanish in the
   scaled trivialization.

### A -- artifact integrity

1. Serialize the six-file auxiliary package deterministically.
2. Verify all hashes, common IDs, finite arrays and coordinate-role flags.
3. Verify that no physical-family filename is used and family_data/ is not
   created or modified by the script.

### P -- physical-promotion audit

Compare against DIFFERENTIABLE_COMPLETED_WALL_FAMILY_SCHEMA_v94.md. A physical
promotion requires the selected global K3 metric/connection family,
common-domain wall operators, normalized spatial modes/profiles, seven complex
overlap two-jets, matching/counterterm data, determinant/eta family, and
physical constraint quotient with errors. Local quiver scaling fills none of
those eight physical files.

### V -- verdict

Report the strongest exit without relabeling the auxiliary package.

## 8. Predeclared exits

1. **Exit 1 -- physical family instantiated.** All eight physical files are
   externally present and pass Gate 465; the auxiliary package is merely
   provenance.
2. **Exit 2 -- physical package present but invalid.** At least one claimed
   physical file exists, but provenance, differentiability, domain, branch or
   error tests fail.
3. **Exit 3 -- auxiliary family constructed, physical promotion blocked.**
   The local affine-\(E_6\) family and derivative pipeline validate, but the
   selected global completed-wall family remains absent.
4. **Exit 4 -- auxiliary construction failure.** The cached stable point,
   homogeneity, spectral gap or artifact integrity fails.
5. **Exit 5 -- nonsmooth local crossing.** The local kernel rank or fifth
   eigenvalue gap changes over the registered scale stencil.

Exit 3 is positive mathematical progress but leaves Gate 465's physical
isolation verdict unchanged. No measured neutrino mass, mixing angle,
ordering, CP phase, Higgs quantity or cosmological datum enters the gate.

---

## 9. Certified result (Script 466: 71/71)

**Exit 3 -- the auxiliary local affine-\(E_6\) family is constructed and
serialized; physical promotion is blocked.**

This is a genuine construction, not a synthetic witness. Starting from the
committed Script-448 stable point, the certificate instantiated

\[
s=(1,\tfrac12,\tfrac14),\qquad
(B_1,B_2,i,j)_s=s(B_1,B_2,i,j)_0,\qquad
\varepsilon_s=s^2\varepsilon_0 .
\]

The recomputed base squared moment-map residual is
\(7.4414881\times10^{-18}\), agreeing with the cache. Complex and real moment
maps scale as \(s^2\), the constraint defect scales as \(s^2\), and its
squared norm scales as \(s^4\) with zero measured relative discrepancy on the
registered levels.

### Regulator two-jets

The analytic first and second \(s\)-jets were checked with centered
differences at steps \(10^{-3}\) and \(5\times10^{-4}\):

- linear quiver-family first-jet relative error:
  \(1.39\times10^{-13}\);
- scaled norm of its nominally zero second jet:
  \(1.20\times10^{-10}\);
- quadratic moment first-jet relative error:
  \(4.82\times10^{-13}\); and
- quadratic moment second-jet relative error:
  \(2.64\times10^{-9}\).

These are derivatives with respect to the auxiliary regulator \(s\), not
physical vacuum derivatives.

### Local fiber projector

At the registered scaled spatial coordinate, the \(96\times100\) ADHM map
obeys \(\mathcal A_s=s\mathcal A_0\), its fiber Hessian obeys
\(H_s=s^2H_0\), and the fifth eigenvalues are

\[
(0.20607715,\ 0.05151929,\ 0.01287982),
\]

exactly following the \(s^2\) law. The first four eigenvalues remain numerical
zero modes at every level. The rank-four projector is invariant in the scaled
trivialization; its maximum Hermiticity and idempotence defects are
\(1.24\times10^{-16}\) and \(1.78\times10^{-15}\). Its finite-difference first
and second regulator-jet norms are \(2.56\times10^{-11}\) and
\(1.04\times10^{-7}\).

This projector is the local affine-\(E_6\) ADHM fiber projector. It is not the
completed-wall Dirac/Riesz projector.

### Machine-readable package

Six deterministic, hashed artifacts were written under
regulator_family_data/sc466_affine_e6/:

1. manifest.json;
2. quiver_family.npz;
3. deformation_dimension_ledger.npz;
4. fiber_projector_family.npz;
5. physical_promotion_gap.json; and
6. hashes.json.

All numerical archives carry one common package ID; every stored numerical
array is finite; all hashes verify; and deterministic NPZ reproduction is
byte-identical. The manifest records no physical coordinates, identifies
\(s\) as regulator and \(y\) as spatial, uses no empirical target, and sets
physical-family, selected-vacuum, global-completed-wall and
physical-promotion flags to false. The physical family_data/ directory was
unchanged.

The exact complex-dimension ledger

\[
(C^0,C^1,C^2,H^1)=(106,448,318,24)
\]

is serialized only as an instanton-deformation Euler ledger. No quotient
basis is claimed, and \(H^1=24\) is not identified with the physical
K3-vacuum tangent.

### Physical-promotion verdict

The physical Gate-465 package remains \(0/8\). Script 466 supplies none of its
filenames and does not replace the missing:

- selected global Ricci-flat K3 metric and harmonic-connection two-jets;
- common-domain global wall operators and independent boundary projectors;
- normalized spatial eigensections and scalar/\(\Delta\)/Higgs profiles;
- seven complex overlap and activation/coefficient two-jets;
- finite matching and determinant/eta two-jets; or
- physical constraint/gauge quotient with error enclosures.

Therefore the local regulator layer is now explicit and executable, while
Gate 465's physical-functional Exit 4 remains unchanged. The next decisive
step is not another local scaling calculation: it is to supply an
action-selected physical K3/ALE family (or declare that choice as new model
data), solve its global metric/connection and common-domain operator family
at two refinements, and then evaluate the physical two-jets.
