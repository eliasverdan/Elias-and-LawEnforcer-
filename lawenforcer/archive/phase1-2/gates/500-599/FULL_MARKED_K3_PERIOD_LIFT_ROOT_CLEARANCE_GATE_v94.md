# Full marked-K3 period lift and exhaustive root-clearance gate (v94)

**Script:** `scripts/500_full_marked_k3_period_lift.py`

**Registration fixed on 2026-08-06 before the first canonical Script-500
evaluation or artifact-writing run.**  The rational completion below was found
during gate design and is therefore disclosed as a new benchmark/model datum,
not as an action-selected solution.  The result, exit and check count remain
pending.  No exit is preferred in advance.

Script 500 is the exact successor to Script 491, package
`sc491-82fea7f27c03485990f0`.  It answers only the first obstruction identified
there: whether the corrected candidate-29 \(E_6\) period family has an explicit
nonzero-complement lift to \(3U\oplus2E_8(-1)\) whose centre and complete
registered neighbourhood avoid every integral \((-2)\)-wall.

All outputs are written under
`k3_period_lift_data/sc500_full_marked_k3_period_lift/`.  The run may not create
or modify `family_data/`, `operator_data/`, `k3_realization_data/`,
`physical_family_matching_data/`, or any paper source.

## 1. Frozen scope and non-promotion boundary

The target is a marked positive three-plane and its exact period jets.  A
root-clear positive plane determines a smooth marked hyperkahler K3 by the K3
period theorem (with the usual orientation/component choice), but this does
not identify that plane with the period point of the particular registered
Weierstrass equation

\[
 y^2=x^3+s^4z^4x+z^5(s^7+z^7).
\]

Accordingly the run must distinguish:

1. equality with the exact fixed-equation/algebraic-anchor period point;
2. compatibility with the same primitive \(E_6\) marking, orientation and
   marked/polarized deformation component; and
3. mere abstract existence in the K3 period domain.

Unless an exact period comparison proves item 1, the highest available grade
is a **Torelli-compatible re-anchor**: a new marked K3 benchmark in the same
component.  Script 500 cannot construct a resolved atlas, invert periods,
solve a Ricci-flat PDE, produce a pointwise metric or connection, fill a
Gate-465 family file, evaluate a wall kernel/operator/overlap, match an action
coefficient, select a vacuum, or change any neutrino or cosmology prediction.

## 2. Frozen lattice, marking and corrected period convention

Use the integral lattice

\[
 \Lambda_{K3}=3U\oplus2E_8(-1),\qquad
 U=\begin{pmatrix}0&1\\1&0\end{pmatrix},
\]

in coordinate order

```text
(e1,f1,e2,f2,e3,f3,C1,...,C8,D1,...,D8).
```

Its Gram matrix is denoted \(G\).  Script 500 must reverify that \(G\) is
integral, even, unimodular and has signature \((3,19)\).  The primitive
\(E_6\) embedding \(E:\mathbb Z^6\hookrightarrow\Lambda_{K3}\) uses the first
\(E_8\) published-curve indices

```text
(1,5,0,4,2,3)
```

in Gate-467 alpha order and must obey

\[
 E^TGE=-A,
\]

where \(A=A_{E_6}\) is the positive Cartan matrix.

The input \(Z\in\mathbb R^{6\times3}\) contains simple-root **coefficient
vectors**.  The physical simple-root period matrix is

\[
 P=AZ,
\]

not \(Z\) and not \(A^{-1}Z\).  Every centre, jet and neighbourhood check must
reconstruct \(AZ\) exactly in this convention.

The frozen hyperkahler rotation is the orthogonal matrix whose columns are

\[
 H_K=\left(
 \frac{(1,2,4)^T}{\sqrt{21}},
 \frac{(2,-1,0)^T}{\sqrt5},
 \frac{(4,8,-5)^T}{\sqrt{105}}
 \right).
\]

The raw marked candidate and physical centre are

\[
 M=\begin{pmatrix}
 -1&5&6\\0&11&10\\4&12&15\\1&5&13\\3&3&6\\2&5&9
 \end{pmatrix},\qquad
 Z_0=\frac1{12}M H_K.
\]

Script 500 must bind and verify the parent artifact rather than silently
replace these values.

## 3. Frozen nonzero-complement construction

Let \(K\) be a rational basis for the ten-dimensional negative complement of
the embedded \(E_6\).  In the first \(E_8\) block its two columns are

\[
 k_1=(0,0,0,0,0,0,1,0)^T,
\]

\[
 k_2=(2,4/3,2/3,1,4/3,5/3,0,1)^T,
\]

and its remaining eight columns are the standard coordinate vectors of the
second \(E_8\) block.  Thus

\[
 E^TGK=0,\qquad K^TGK=-Q,
\]

with \(Q\) positive definite.  Both identities and \(\det Q=1/3\) must be
checked exactly.

The frozen rational completion datum is

\[
 C=\frac17\begin{pmatrix}
 0&0&2\\
 3&-3&-2\\
 2&3&-2\\
 -1&3&-1\\
 -2&2&-2\\
 -1&1&0\\
 -3&-3&3\\
 2&2&0\\
 2&-1&0\\
 2&-3&-1
 \end{pmatrix}.
\]

This \(C\) is frozen as the first corrected-convention rational witness found
in gate design.  It is not fitted to an empirical target, derived from the
microscopic action, selected by a vacuum functional, or identified with the
fixed Weierstrass equation.

For a symmetric \(3\times3\) matrix \(T\), let \(U(T)\) have column \(j\)
equal to

\[
 e_j+\frac12\sum_{i=1}^3T_{ij}f_i
\]

in the three hyperbolic planes.  For \(X\in\mathbb R^{6\times3}\), define

\[
 T(X)=I_3+X^TAX+C^TQC,
\]

\[
 V_C(X)=U(T(X))-EX+KC,
\]

and, in the physical frame,

\[
 \widetilde V(Z)=V_C(ZH_K^T)H_K.
\]

The run must prove identically, not at selected floating-point samples, that

\[
 \widetilde V(Z)^TG\widetilde V(Z)=I_3,
 \qquad E^TG\widetilde V(Z)=AZ.
\]

The map is quadratic.  With \(X=ZH_K^T\), its complete differential data are

\[
 dT=H^TAX+X^TAH,
\]

\[
 d^2T[H_1,H_2]=H_1^TAH_2+H_2^TAH_1,
\]

and all third and higher jets vanish.  Script 500 must serialize all 18 first
jets and all 324 ordered second jets, and independently verify the 171
symmetric representatives and the differentiated Gram/period identities.

## 4. Registered centre, chart and path

For exact arithmetic and root tests use the registry frame

\[
 X_0=M/12,
\]

because right multiplication by \(H_K\) does not change the positive plane or
its orthogonal root lattice.  The complete registered neighbourhood is the
closed 18-dimensional coefficient ball

\[
 \mathcal B_{1/16}=\{X_0+H:\operatorname{tr}(H^TAH)\le(1/16)^2\}.
\]

This is stronger than a node-only test.  The run must regenerate the Script-491
two-level \(C^2\) design, prove that all 1297 unique nodes lie in this ball
(the largest node norm is \(\sqrt2/64\)), and evaluate them only as an audit of
the continuum certificate.  It must also test the straight path
\(X(t)=tX_0\), \(0\le t\le1\), separately.  The point \(X=0\) is a diagnostic
wall endpoint, not the candidate centre and not part of \(\mathcal B_{1/16}\).

## 5. Exact centre root-clearance certificate

Let \(W_0=V_C(X_0)\).  Form the rational period map

\[
 \Pi_0=W_0^TG:\mathbb Z^{22}\longrightarrow\mathbb Q^3.
\]

After clearing the least positive common denominator, Script 500 must compute
the Smith normal form with unimodular transformations, prove the integer
kernel is saturated of rank 19, and restrict \(-G\) to that kernel.  Exact
Gram-LLL reduction followed by exact LDL/Fincke--Pohst enumeration must either
exhibit a vector of norm 2 or prove that the minimum nonzero norm is strictly
larger than 2.  Floating singular values, a coefficient box, a finite sample
of roots, or a search without a proved termination bound does not pass.

The denominator, Smith invariants, kernel determinant/discriminant, reduction
transformation, LDL pivots, visited-node count and every minimum-norm witness
must be recorded.  Independent direct multiplication must recheck every
claimed kernel vector and witness against the original \(G\) and \(\Pi_0\).

## 6. Exhaustive clearance of the full ball

Define the centre majorant

\[
 \mathcal M_0=2GW_0W_0^TG-G.
\]

It must be proved positive definite exactly.  If a \((-2)\)-root \(r\) becomes
orthogonal to \(V_C(X_0+H)\), set

\[
 \epsilon(H)=\|(V_C(X_0+H)-W_0)^TG\mathcal M_0^{-1/2}\|_2.
\]

The registered global reduction must prove

\[
 \epsilon(H)<\frac{33}{256\sqrt2}
\]

throughout \(\mathcal B_{1/16}\).  One permitted exact derivation is

\[
 \|DV_0[H]\|_{\mathcal M_0,F}^2
 =\|H\|_A^2+rac12\|H^TAX_0-X_0^TAH\|_F^2,
\]

together with \(\operatorname{tr}(X_0^TAX_0)=1\), positive definiteness of
\(X_0^TAX_0\), and

\[
 \|D^2V[H,H]/2\|_{\mathcal M_0,F}\le\|H\|_A^2/\sqrt2.
\]

It follows that every crossing root must satisfy the strict centre bound

\[
 r^T\mathcal M_0r
 \le\frac{2}{1-2\epsilon(H)^2}
 <\frac{131072}{64447}<4.
\]

Script 500 must nevertheless enumerate the closed exact ellipsoid
\(r^T\mathcal M_0r\le4\) over \(r\in\mathbb Z^{22}\), using exact rational
LDL/Fincke--Pohst bounds and no floating pruning.  It then filters exactly for
\(r^TGr=-2\).

For every surviving root, write its three periods on the ball as the exact
quadratic polynomial

\[
 p_r(H)=r^TGV_C(X_0+H)
       =p_r(0)+L_r(H)+Q_r(H).
\]

The root is cleared only if an exact algebraic or outward-rounded interval
certificate proves \(\|p_r(H)\|_2>0\) on the entire A-norm ball.  The
deterministic cascade is:

1. an exact reverse-triangle bound using the induced \(A\)-norm of \(L_r\)
   and a proved quadratic bound for \(Q_r\);
2. for any undecided root, deterministic interval branch-and-bound with
   rational box endpoints, exact ball intersection/exclusion and outward
   rounding;
3. if any box remains undecided at the registered resource ceiling, select
   Exit 4 rather than infer clearance from floating samples.

The certificate must store the complete ellipsoid census, root filter,
per-root lower bound or interval tree, worst root, worst certified margin,
rounding mode and independent replay result.  The 1297-node audit cannot
replace this continuum proof.

The straight path \(tX_0\), \(0<t\le1\), is certified by the same finite-bound
logic or an exact one-variable root isolation.  A collision at \(t=0\) is
expected and must not be hidden; any collision at \(t>0\) is reported.

## 7. Anchor compatibility adjudication

The run must make three separate Boolean/masked determinations:

- `abstract_marked_k3_period_realized`: period-domain, orientation and root
  clearance have passed;
- `same_marked_polarized_component`: the primitive \(E_6\) embedding,
  chamber/path data and Torelli component are compatible;
- `fixed_weierstrass_period_equality`: exact equality with the registered
  Weierstrass period point has independently been computed and proved.

The third field is `defined=false`, not `false`, unless actual fixed-equation
period data and an exact comparison are supplied.  Component compatibility
must never be worded as equality of period points.  The rational \(C\) remains
new model data at every exit.

## 8. Deterministic checks and artifact discipline

The check tiers are fixed as:

- **R:** registration, unique Script-500 claim, six exits, thirteen artifacts,
  protected-directory snapshots and no empirical/action selection;
- **P:** Script-491 package/hash verification and transitive source hashes;
- **L:** K3 lattice, primitive \(E_6\) marking, complement basis and exact
  \(Q,C\) data;
- **V:** exact frame, physical periods, orientation and all first/second jets;
- **C:** Smith/kernel/minimum certificate at the centre;
- **E:** exact majorant ellipsoid enumeration and \((-2)\)-root filter;
- **B:** continuum ball, 1297-node audit and straight-path clearance;
- **A:** anchor-grade adjudication and promotion boundary;
- **D:** deterministic serialization, hashes, source stability and byte-identical
  unchanged rerun.

All JSON is sorted canonical JSON.  Every NPZ member is deterministic, uses
fixed ZIP metadata and forbids pickle/object arrays.  Undefined fields use
explicit masks and correctly shaped empty arrays; undefined physical data are
never zero-filled.  A second unchanged run must reproduce every byte before a
`DONE` ledger state is permitted.

## 9. Six mutually exclusive, stage-ordered exits

1. **Provenance inconsistency:** registration, package IDs, hashes, protected
   directories or corrected period conventions do not compose.
2. **Construction absent:** no explicit nonzero-complement \(22\times3\)
   candidate satisfying the registered construction is supplied.
3. **Candidate failure:** the supplied candidate fails an exact lattice,
   marking, positivity, Gram, period, orientation or centre-root test.
4. **Centre-only / exhaustive-clearance unresolved:** the centre is a valid
   root-clear marked period plane, but the straight path or complete
   radius-\(1/16\) continuum certificate is obstructed, fails, or remains
   rigorously undecided.
5. **Root-clear Torelli-compatible re-anchor:** the centre, path and full ball
   pass exhaustively, yielding a smooth marked K3 family in the compatible
   marked/polarized component, but equality with the fixed Weierstrass period
   point is not independently proved.
6. **Fixed-equation anchor clearance:** Exit-5 conditions pass and an exact
   independent period comparison proves that the constructed plane is the
   registered Weierstrass/algebraic-anchor period point.

Exit 5 is a successful closure of the Script-491 full-lattice obstruction,
but carries the explicit re-anchor grade.  It does not license atlas, metric,
Gate-465 or phenomenology promotion.

## 10. Thirteen registered artifacts

Script 500 writes exactly these timestamp-free files under
`k3_period_lift_data/sc500_full_marked_k3_period_lift/`:

1. `manifest.json`;
2. `marked_k3_lattice.npz`;
3. `algebraic_anchor_periods.npz`;
4. `nonzero_complement_frame.npz`;
5. `full_marked_period_family.npz`;
6. `full_period_jets.npz`;
7. `neighbourhood_interval_model.npz`;
8. `majorant_ellipsoid.npz`;
9. `root_clearance_certificate.npz`;
10. `anchor_compatibility.json`;
11. `source_provenance.json`;
12. `promotion_gap.json`;
13. `hashes.json`.

The first twelve carry one common package ID.  `hashes.json` hashes exactly
those twelve.  `source_provenance.json` contains the full parent/source hash
ledger so no fourteenth provenance artifact is introduced.

## 11. Evaluation result

**Script 500: 118/118, Exit 5 -- root-clear Torelli-compatible re-anchor.**
Two complete unchanged runs reproduce all thirteen artifacts byte-for-byte
under common package ID `sc500-8dee3fea857db8a2db7d`.

### 11.1 Exact marked lift and centre theorem

The frozen nonzero-complement datum passes exactly.  With
\(X_0=M/12\), the rational frame \(W_0=V_C(X_0)\) obeys

\[
 W_0^TG W_0=I_3,
 \qquad E^TG W_0=AX_0,
\]

and the physical rotation gives
\(\widetilde V(Z)=V_C(ZH_K^T)H_K\) with physical periods \(AZ\).  The
quadratic family identity holds symbolically, all 18 first and 324 ordered
second jets pass their differentiated Gram and period identities, the 171
symmetric representatives are complete, and every higher jet vanishes.

The centre period map has least common denominator \(14112\).  Its exact Smith
invariants are \((1,1,2)\); the replayed unimodular right transformation gives
a saturated rank-19 integer kernel.  The restricted positive kernel form has
discriminant

```text
1974564912276418169143296 = 2^28 * 3^12 * 7^12.
```

Exact LLL/LDL/Fincke--Pohst enumeration visits 67 nodes and finds the zero
vector plus four signed norm-four witnesses.  Hence the kernel minimum is
exactly four and no integral \((-2)\)-root is orthogonal at the centre.

### 11.2 Complete radius-1/16 clearance

The exact centre operator Gram proves \(2F-M_L>0\), while the hyperbolic
quadratic block is exactly \(2I_3\).  Therefore

\[
 \epsilon<\frac{33}{256\sqrt2},
 \qquad
 r^T\mathcal M_0r<\frac{131072}{64447}<4
\]

for any root that could cross the complete 18-dimensional ball.  The stronger
registered closed search \(r^T\mathcal M_0r\le4\) is exhaustive: 1,024,112
recursion nodes produce 16,757 lattice points, including 16,140 roots (8,070
sign pairs).  No root lies below the strict crossing cutoff.  Independently,
all 16,140 filtered roots pass the exact reverse-triangle replay; the worst
pair has

\[
 \|p_0\|^2=\frac{23}{588},\qquad
 \operatorname{tr}(JF^{-1}J^T)=4,
\]

and certified margin

\[
 \sqrt{23/588}-\frac18=0.0727767586409\ldots>0.
\]

The regenerated two-level design has 649 nodes per level and 1297 unique
nodes, all strictly inside the ball; its non-claim-bearing full-root audit has
minimum period norm \(1/7\).  The continuum theorem, not those samples, is the
clearance certificate.

### 11.3 Straight path and anchor grade

The two exact radius-\(1/4\) majorant balls centred at \(t=1/4,3/4\) cover
\(X(t)=tX_0\).  Their exact operator bounds give crossing cutoff \(256/83\).
The two finite searches contain respectively 2,011 and 2,089 lattice points,
1,860 and 2,010 roots, and 2,510 roots in their union.  Exact common-gcd
calculation for the three rational quadratic period components gives 2,438
constant gcds and precisely 72 linear gcds.  The latter vanish only at
\(t=0\) and are exactly the embedded \(E_6\) roots.  Thus no root vanishes for
any \(0<t\le1\), while the endpoint honestly retains the intended \(E_6\)
wall and no hidden extra root.

This proves an explicit smooth marked hyperkahler K3 period family and clears
the full-lattice obstruction left by Script 491.  The grade is nevertheless
**Torelli-compatible re-anchor**: the primitive \(E_6\) marking, orientation,
wall endpoint and deformation component compose, but the actual period point
of the fixed registered Weierstrass equation has not been computed or compared
exactly.  The rational \(C\) remains new benchmark/model data, not an
action-selected vacuum.

Accordingly no period inverse, resolved smoothing atlas, Ricci-flat metric,
connection, Gate-465 family file, overlap, matched coefficient, vacuum,
neutrino prediction or cosmology prediction is promoted.  The next geometric
target is an actual marked period comparison for the fixed Weierstrass anchor;
only after that comparison should period-to-atlas and metric acquisition be
attempted.

### 11.4 Process note

The first two incomplete launches exposed, respectively, an empty-array shape
bug when the strict crossing set proved empty and an attempted 64-bit
serialization of a larger exact Smith transformation.  The fixes changed only
audit/serialization handling: the empty set is stored with shape \((0,22)\),
and unbounded integer witnesses use exact base-10 arrays.  All theorem-level
checks had already passed.  The subsequent two complete unchanged runs pass
118/118 and are byte-identical.
