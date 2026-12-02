# Gate 606: resolved-\(E_6\) APS profile realizability

**Status:** REGISTERED BEFORE THE CERTIFICATE.<br>
**Registration date:** 2026-08-15.<br>
**Scope:** this gate may create or modify only this note and
`scripts/606_resolved_e6_aps_profile_realizability.py`.  It does not edit the
monolith, public ledgers, prediction rows, PDFs, packages, or Gates 581--605.

## 1. Requested calculation and the type check

The requested chain is:

1. instantiate one smooth resolved-\(E_6\) metric and charged connections;
2. choose an APS domain;
3. certify the actual kernel and cokernel numerically;
4. normalize the three charged profiles and compute the four overlaps
   \(I_{01},I_{02},I_{11},I_{22}\).

Before a discretization is accepted, the gate requires all four objects to
belong to the same manifold and operator.  The maintained K3 decomposition is

\[
 \overline X_{\rm idx}=W\cup_M P_{E_6},
 \qquad M=S^3/T^*,
\]

where \(P_{E_6}\) is the negative \(E_6\) ALE cap and \(W\) is the Wilson
complement.  The existing theorem assigns

\[
 \ker D^+_{P,a,\rm APS}=\operatorname{coker}D^+_{P,a,\rm APS}=0,
 \qquad
 \operatorname{ind}D^+_{W,a,\rm APS}=1.
\]

Thus a numerical resolved-ALE calculation is a cap calculation.  It is not the
index-one Wilson-complement problem.  Cap APS zero modes may not be substituted
for Wilson modes, and the collar powers used in Gate 582 may not be reported as
Dirac eigenspinors.

## 2. One explicit Kronheimer quotient

Use the affine-\(E_6\) graph

\[
 E=\{(0,1),(1,2),(0,3),(3,4),(0,5),(5,6)\},
 \qquad
 \delta=(3,2,1,2,1,2,1).
\]

Let \(V_i=\mathbb C^{\delta_i}\).  For each oriented edge \(e:i\to j\),
introduce

\[
 X_e\in\operatorname{Hom}(V_i,V_j),\qquad
 Y_e\in\operatorname{Hom}(V_j,V_i).
\]

The doubled representation space has quaternionic dimension
\(\sum_e\delta_i\delta_j=24\), hence real dimension 96.  The effective gauge
group is

\[
 K=\left(\prod_i U(\delta_i)\right)/U(1)_{\rm diag},
 \qquad \dim_{\mathbb R}K=23.
\]

With the displayed edge orientation, freeze the moment-map convention

\[
 \begin{aligned}
 \mu_{\mathbb C,i}
 &=\sum_{h(e)=i}X_eY_e-\sum_{t(e)=i}Y_eX_e,\\
 \mu_{\mathbb R,i}
 &=\frac12\left[
 \sum_{h(e)=i}(X_eX_e^\dagger-Y_e^\dagger Y_e)
 +\sum_{t(e)=i}(Y_eY_e^\dagger-X_e^\dagger X_e)
 \right].
 \end{aligned}
\]

Set \(\mu_{\mathbb C}=0\), and set
\(\mu_{\mathbb R,i}=\zeta_i1_{V_i}\) at scale \(\ell=1\), with

\[
 \boxed{
 \zeta=\frac15(5,6,-78,7,8,9,11).}
\]

The affine node is node 2.  This vector obeys
\(\sum_i\delta_i\zeta_i=0\).  The certificate will enumerate every positive
real-root dimension vector \(0<\alpha<\delta\), verify that there are 72, and
require \(\zeta\cdot\alpha\ne0\) for all of them.  This makes the chosen real
FI level regular in the frozen chamber.

The metric is not an invented radial ansatz.  It is the quotient metric induced
from

\[
 \sum_e\operatorname{tr}(dX_e\,dX_e^\dagger+dY_e\,dY_e^\dagger)
\]

on \(\mu^{-1}(0,\zeta)/K\).  At a numerical level-set point \(q\), let
\(J_\mu\) be the real moment-map Jacobian and \(G_q\) the infinitesimal gauge
matrix.  The horizontal tangent space is

\[
 H_q=\ker J_\mu\cap(\operatorname{im}G_q)^\perp.
\]

The certificate must recover \(\dim H_q=4\).  The mechanical connection is

\[
 \Theta_q=(G_q^TG_q)^+G_q^T\,dq,
\]

and the determinant characters of the one-dimensional tip representations
induce the two primitive tautological unitary connections.  The neutral
connection is trivial.  This is an explicit local resolved-\(E_6\) metric and
connection specification; a converged moment-map point and horizontal
four-frame are the minimum numerical realization accepted by this gate.

## 3. Truncation and APS domain

For an eventual global cap computation, truncate the ALE end at an invariant
radius \(R\), productize a collar \([-\varepsilon,0]\times M\), and use

\[
 D_a=c(\nu)(\partial_x+B_{\chi_a}),\qquad
 \operatorname{Dom}D^+_{P,a,\rm APS}
 =\{u\in H^1:P_{\ge0}(B_{\chi_a})\gamma u=0\}.
\]

The round boundary spectrum has no zero mode.  A local quotient point and
horizontal metric do not by themselves construct the global quotient atlas,
boundary triangulation, product collar, spin frame, or nonlocal APS projector.
The certificate must inventory these arrays rather than infer their existence.

## 4. The cap-to-Wilson extension required by the overlaps

The physical compression formula uses normalized Wilson-side modes.  A cap
profile exists only after constructing the cap Poisson map

\[
 E_{P,a}=\mathcal P^+_{P,a}\,\mathfrak j^{-1}\gamma_W
\]

and proving

\[
 \gamma_W\psi_{W,a}\in\mathfrak j\Lambda^+_{P,a}.
\]

Only then are the four complex overlaps defined by

\[
 \begin{aligned}
 I_{01}&=\int_P\langle E_{P,0}\psi_{W,0},
                   \Phi_{AB}E_{P,1}\psi_{W,1}\rangle\,d\mathrm{vol},\\
 I_{02}&=\int_P\langle E_{P,0}\psi_{W,0},
                   \Phi_{CA}E_{P,2}\psi_{W,2}\rangle\,d\mathrm{vol},\\
 I_{11}&=\int_P\langle E_{P,1}\psi_{W,1},
                   \Phi_{BC}E_{P,1}\psi_{W,1}\rangle\,d\mathrm{vol},\\
 I_{22}&=\int_P\langle E_{P,2}\psi_{W,2},
                   \Phi_{BC}E_{P,2}\psi_{W,2}\rangle\,d\mathrm{vol}.
 \end{aligned}
\]

The Gate-582 substitutions \((1,(r/R)^4,(r/R)^4)\) are regression controls,
not evaluations of these expressions.

## 5. Registered tests

### Q1 -- exact quotient data

Verify the affine Cartan null root, the 24-dimensional quaternionic ambient
space, 23-dimensional effective gauge group, 69 independent real moment
conditions, and four-dimensional quotient.

### Q2 -- explicit regular FI point

Verify the trace constraint, enumerate the 72 positive real-root vectors in
the fundamental box, and prove the chosen FI vector has no root-wall hit.

### Q3 -- local numerical realization

Attempt a deterministic SciPy least-squares solve of the frozen moment maps.
Accept a local metric sample only if the normalized moment residual is below
\(10^{-9}\), the moment Jacobian has rank 69, the effective gauge matrix has
rank 23, and the horizontal intersection has dimension four.  Failure here is
reported; it is not replaced by the framed Gate-448 instanton point.

### Q4 -- manifold/operator type

Require source anchors showing that \(P_{E_6}\) is the ALE cap, that the cap
APS kernel and cokernel vanish, and that the index-one operator is on \(W\).
Require the named root audit to show that \(u_0\) is an \(A_2\) root while
\(u_1,u_2\) have mixed \(E_6+A_2\) content.

### Q5 -- global numerical readiness

Inventory the metric atlas/mesh, spin connection, harmonic/tautological
connection arrays, boundary mesh/operator/projector, Wilson-complement metric,
kernel representatives, and cap Poisson map.  Presence means loadable arrays
with compatible dimensions, not an empty placeholder or prose declaration.

### Q6 -- actual kernel and overlap stop

If the selected cap theorem gives kernel dimension zero, normalized cap APS
profiles do not exist.  The four overlaps and their ratios are then
**undefined**, not zero-valued predictions.  They may be computed only if a
Wilson-side kernel and the typed Poisson/transmission extension of Section 4
are both present.

## 6. Exits

- **EXIT F -- FULL NUMERICAL REALIZATION:** one global operator supplies stable
  kernel/cokernel counts on nested refinements, the cap Poisson map passes its
  trace residual, and all four complex overlaps converge.
- **EXIT L -- LOCAL QUOTIENT ONLY:** the honest resolved-\(E_6\) quotient is
  instantiated locally, but the global atlas/APS operator or Wilson-to-cap map
  is absent.  No profile/overlap claim is made.
- **EXIT T -- TYPED STOP:** the requested modes are assigned to the ALE cap
  although the maintained index-one modes live on \(W\), or zero cap kernels
  are normalized into profiles.  The four-overlap calculation is blocked.
- **EXIT N -- LOCAL NUMERICAL FAILURE:** even the frozen moment-map level point
  or four-dimensional horizontal space is not realized at the registered
  tolerances.

## 7. Hard stops

The gate must stop rather than publish overlap numbers if any of the following
occurs:

- the framed 24-real-dimensional instanton quiver is reused as the four-real-
  dimensional ALE base;
- a Gibbons--Hawking \(A\)-type metric is relabelled \(E_6\);
- an index is used as a kernel/cokernel count;
- a cap APS zero mode is asserted despite the cap vanishing theorem;
- an outward APS trace is extended across the cap without a Calderon/Poisson
  inclusion test;
- the quartic collar proxy is reported as an eigenspinor;
- zero modes are normalized when the computed kernel is zero.

Everything above this line is frozen before the Gate-606 certificate is
created or run.

---

## 8. Evaluation record

The first launch under the clean bundled Python stopped before evaluation
because SciPy was unavailable.  The repository's old `numerics/venv` was also
non-relocatable: its interpreter points to a removed WindowsApps Python.  This
was an environment preflight, not a mathematical failure.  The certificate was
then made self-contained with a deterministic NumPy minimum-norm
Levenberg--Marquardt solver.

The first mathematical run obtained the same local quotient solution reported
below.  It returned `27/29` computed and `5/7` sourced only because two source
needles did not allow intervening TeX punctuation and the two Gate-491
placeholder archives were tested by byte size instead of their explicit
`defined=false`/empty-array contents.  Those four audit probes were repaired;
the moment equations, FI data, rank thresholds, type test, and exit were not
changed.

The final run and an independent rerun both give:

- **29/29 computed checks passed**;
- **7/7 sourced assertions passed**;
- **0 failures**;
- local level-point SHA-256
  `4b5099b8549cfb03ccb24156bd034054e7b77b422be235769e3a0f0b5e781633`;
- final certificate SHA-256
  `660EDAAF84CA7884C29577967E62B1C442656CE44CA032BFE85F5F527857B154`.

## 9. Numerical geometry result

The new computation genuinely realizes one local point of the **unframed**
affine-\(E_6\) quotient at the frozen FI level.  It is not the old framed
instanton cache.

| quantity | result |
|---|---:|
| normalized moment-map residual | \(2.111\times10^{-13}\) |
| displayed moment coordinates | 72, with 3 trace dependencies |
| moment-map Jacobian rank | 69 |
| infinitesimal gauge-orbit rank | 23 |
| combined slice rank | 92 |
| horizontal quotient dimension | 4 |
| quotient metric on the computed orthonormal frame | positive definite |
| mechanical projector idempotence / gauge orthogonality | passed |

The exact root census found all 72 positive real-root dimension vectors in the
fundamental affine box.  The chosen FI point hits none of their walls; its
smallest exact wall distance is one.  In contrast, the Gate-448 framed
instanton FI vector fails the unframed central trace constraint and is not
reused.

This is the maximum honest local metric/connection realization available
without constructing a global quotient atlas.  It supplies a numerical
horizontal frame and the mechanical connection at one resolved-\(E_6\) point;
it does not silently manufacture a global spin mesh or APS projector.

## 10. Kernel/cokernel adjudication

The requested chain stops on a **manifold/operator mismatch**, not on an
eigensolver tolerance:

\[
 \boxed{
 \dim\ker D^+_{P,a,\rm APS}=0,
 \qquad
 \dim\operatorname{coker}D^+_{P,a,\rm APS}=0
 \quad(a=0,1,2).}
\]

These are the maintained exact cap values.  The numerical quotient just
constructed is precisely this ALE cap \(P_{E_6}\).  The three index-one
operators are instead \(D^+_{W,a,\rm APS}\) on the uninstantiated K3 Wilson
complement.  Moreover, the closed coefficient roots are not pure cap classes:
\(u_0\) is an \(A_2\) root and \(u_1,u_2\) have mixed
\(E_6+A_2\) components.

The global readiness audit found:

- 0/5 required spatial operator sidecars;
- the Gate-491 metric and mesh archives present only as explicit undefined,
  empty placeholders;
- no cap Poisson/Calderon extension payload;
- no numerical Wilson-complement metric, Chern connections, boundary
  projector, or kernel representatives.

Consequently no numerical claim about the separate Wilson kernel and cokernel
is made.  An index value cannot replace that computation.

## 11. Charged profiles and four overlaps

Because every cap APS kernel is zero, there is no nonzero cap eigenspinor to
normalize.  Therefore

\[
 I_{01},I_{02},I_{11},I_{22},R_{1,\rm cap},R_{2,\rm cap}
 \quad\text{are **undefined** for the requested cap-APS chain.}
\]

They are not assigned zero: doing so would turn the ratios into \(0/0\) and
hide the absence of the modes.  The prior Gate-582 values remain explicitly
collar/flux proxies.

The four physical integrals become well-defined only after either:

1. constructing a full K3 metric, excising \(P_{E_6}\), solving the three
   Wilson APS operators, and numerically constructing both Calderon spaces and
   the cap Poisson extensions; or
2. changing to the rigid-root transmission operator and solving its paired
   \(W/P\) problem, with the new domain stated explicitly.

Both routes require the Wilson-complement geometry.  A larger local cap point
cloud does not remove that dependency.

## 12. Verdict

**EXIT T -- LOCAL \(E_6\) QUOTIENT REALIZED; CAP KERNEL ZERO;
WILSON/POISSON DATA ABSENT; OVERLAPS UNDEFINED.**

This closes the attempted computation as stated.  It also exposes a semantic
defect in the previous handoff: “resolved-core charged kernel profiles” cannot
mean normalized APS kernels of the negative-\(E_6\) cap.  They must mean typed
Poisson extensions of Wilson-side modes, or modes of a separately declared
transmission problem.  Until one of those objects is built, the four numbers
cannot be upgraded beyond proxy status.
