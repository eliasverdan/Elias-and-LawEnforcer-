> # PARTLY STALE — the candidate table has been CORRECTED
> **Withdrawn:** SC497's candidate table as printed here. **Stands:** the
> topology-neutral activation and geometric pinching analysis. **Successor:**
> `TOPOLOGY_NEUTRAL_CHARGE_CONCENTRATION_GATE_v94.md`, which carries the
> corrected table.

# Topology-neutral bubble activation and geometric pinching gate (SC497)

## Verdict

The present framework does **not** yet force a nonflat topological bubble.
Its compactness and action-to-ADE results have the form

\[
  \text{if a concentration bubble exists in a fixed ALE/APS sector,}
  \quad\text{then it is an ALE/ADE saddle},
\]

not

\[
  \text{topology-neutral dynamics}
  \quad\Longrightarrow\quad
  \text{a nonzero concentration point exists}.
\]

Moreover, the native rank-one orbit of the non-topological
\(\Delta\in(\bar 4,2)\) dynamics does not repair the gap: its stabilizer is
connected and its projective normal slice has complex rank three.  It does not
produce the surface quotient \(\mathbb C^2/C_3\).

There is, however, a sharp positive result.  Let \(P_\Gamma\) be a connected,
simply-connected, nonflat hyper-Kähler ALE four-manifold.  Without naming a
finite group, boundary link, Wilson character, root lattice, K3 cap, orbifold,
or phenomenological output, **any one** of

\[
  \boxed{\frac14<\operatorname{AVR}(P_\Gamma)<\frac12},
  \tag{497.1}
\]

\[
  \boxed{12\pi^2<\int_{P_\Gamma}|\operatorname{Rm}|^2<30\pi^2},
  \tag{497.2}
\]

or

\[
  \boxed{b_2(P_\Gamma)=2}
  \tag{497.3}
\]

forces

\[
  |\Gamma|=3,
  \qquad \Gamma\cong C_3,
  \qquad P_\Gamma\text{ is of type }A_2.
  \tag{497.4}
\]

The endpoints in (497.1) and (497.2) are sharp: \(A_1\) and \(A_3\) sit at
them.  The framework presently derives none of (497.1)--(497.3), so (497.4)
is a forcing theorem with an explicitly open geometric premise, not a promoted
topological conclusion.

The next decisive target is therefore no longer “choose between \(A_2\) and
\(E_6\).”  It is earlier in the chain:

> derive, from the topology-neutral metric-bundle dynamics, a compulsory
> nonzero concentration charge and a quantitative estimate strong enough to
> imply one of (497.1)--(497.3).

No topology and no prediction are promoted by this gate.

> **SC498 successor note.**  Equations (497.1)--(497.3) are one-connected-
> bubble selectors.  For an unrestricted finite bubble tree, the sharp
> total-energy selector is
> \(\mathcal T=\{A_2\}\iff12\pi^2<E_{\mathcal T}<24\pi^2\):
> the \(24\pi^2\) upper endpoint is \(A_1+A_1\).  Total \(b_2=2\) likewise
> leaves \(A_2\) versus \(A_1+A_1\) until no splitting is proved.

---

## 1. The non-circular order of derivation

The topology-forcing chain must be ordered as follows:

\[
\begin{aligned}
&\text{topology-neutral fields and action}\\
&\quad\Longrightarrow\text{ nonzero concentration}\\
&\quad\Longrightarrow\text{ nonflat hyper-Kähler ALE limit}\\
&\quad\Longrightarrow\text{ geometric pinching}\\
&\quad\Longrightarrow |\Gamma|=3\\
&\quad\Longrightarrow A_2,\ L(3,1),\ \mathbb C^2/C_3\\
&\quad\Longrightarrow\text{ admissible APS/Wilson and orbifold consequences}.
\end{aligned}
\tag{497.5}
\]

Nothing on a later line may be used to prove an earlier line.  In particular,
a primitive order-three character, a lens link, an ADE cap, a K3 root lattice,
or a Wilson representative cannot occur in the premise of a strict derivation
of \(C_3\).

The topology-neutral configuration space must therefore be schematically

\[
  \mathcal C_0
    = \mathcal C_{\rm smooth,0}
      \sqcup \coprod_{\tau\in\mathfrak T}\mathcal C_\tau,
  \tag{497.6}
\]

where \(\mathfrak T\) is the set of topological strata allowed by the same
local field equations.  The trivial/no-bubble stratum is included.  A theorem
may select a stratum from \(\mathcal C_0\); it may not define the domain to be
the desired stratum and then call existence or stability within that domain a
selection theorem.

### 1.1 Provenance audit of the present mainline

The committed construction currently contains the following topology before
the variational comparison begins:

| Present statement | What it establishes | Why it cannot force topology |
|---|---|---|
| The stable bubble has an isolated compact three-link | Defines the bubble class | The link is already boundary topology |
| Stationary phase is taken in a fixed boundary and relative homology class | Stability within a sector | It cannot compare different sectors |
| \(\mathcal C_{\rm SA}^{(3)}\) is the determinant-active order-three K3/ADE space | A well-defined order-three branch | Order three is in the domain name and clauses |
| A primitive \(\alpha\in H^1(\partial P;\mathbb Z_3)\) and Wilson representative \(W\) are required | Supplies the intended APS/Wilson sector | It assumes the character whose geometry is meant to derive |
| The compact K3 completion is accepted as input | Supplies the global index completion | It cannot be used as an upstream selector |
| \(G_{\rm geom}\) is imposed in the colour branch | Relates internal roots to K3 classes conditionally | The carrier is explicitly unavailable |
| H2 starts with a finite Wilson boundary | Gives qualitative Euclidean growth | It assumes a finite spherical end and gives only an unspecified \(c>0\) |
| H3 minimizes in fixed APS boundary/topological data | Selects a saddle in a component | It does not compare group orders |
| Global anomaly cancellation gives a flat unitary determinant-line trivialization | Protects consistency | Trivial holonomy supplies no compulsory nonzero defect |

These ingredients remain valid **inside** a selected branch.  The audit changes
their logical location, not their fixed-sector mathematics.

---

## 2. Bubble activation is an independent theorem, and it is missing

### Proposition 497.A — compactness does not imply concentration

The present coercive compactness theorem gives smooth convergence away from
finitely many concentration points and identifies energy lost at such a point
with a finite-action bubble.  A finite set may be empty.  Consequently the
theorem permits a convergent sequence with no lost energy and no bubble.

This is not a technicality.  In the topology-neutral class, flat
\(\mathbb R^4\) supplies the local model

\[
  \Gamma=1,
  \qquad \operatorname{AVR}=1,
  \qquad \int|\operatorname{Rm}|^2=0.
  \tag{497.7}
\]

It is complete, Ricci-flat, noncollapsed, and finite-action.  Therefore the
current qualitative analytic hypotheses do not exclude the zero sector.

### Proposition 497.B — positive curvature action does not activate \(A_2\)

For a positive coefficient multiplying the on-shell curvature energy, the
flat configuration has lower energy than every nonflat ALE configuration.  If
nonflatness is separately imposed, the first ALE competitor is \(A_1\):

\[
  E_{\rm flat}=0,
  \qquad E_{A_1}=12\pi^2,
  \qquad E_{A_2}=\frac{64}{3}\pi^2.
  \tag{497.8}
\]

Thus a positive bare curvature term prefers flat space, and after an imposed
nonflatness constraint it prefers \(A_1\), not \(A_2\).  A topological constant
or finite counterterm can reverse a comparison only after sectors have been
specified; it cannot supply topology-neutral activation.

### 2.1 Audited candidate sources

Several existing structures can label a nonzero sector, but none proves that
the realized field lies in it:

| Candidate | What survives | Missing activation statement |
|---|---|---|
| Mathai–Quillen/characteristic degree | Quantized labels once a cycle/map is supplied | The zero class is not excluded |
| \(\pi_3\) of the projective rank-one orbit | Nonzero winding sectors exist | The constant map has charge zero; the affine carrier contracts through \(\Delta=0\) |
| Relative spin\(^c\) index/bordism | Constrains or fills supplied boundary data | It does not create a boundary or nonflat fill |
| Determinant/global anomaly character | The character is trivial and the determinant line is consistently trivialized | Unit holonomy cannot require a defect |
| Metric-fibre \(\pi_3\) sectors | Quantized winding sectors exist | The zero-winding constant section is admissible; no current equation forces a nonzero class or converts fibre winding into a base-curvature ALE defect |

The prior rank-one activation result is therefore directly relevant: the full
renormalizable \(\Delta\)-potential permits \(\Delta=0\), and the committed
strict scheme selects that origin.  A projective treatment removes the origin
kinematically; it does not dynamically prove that the affine field avoids it.

### Corollary 497.C — the action-to-ADE theorem remains conditional

The current result is sound in the form

\[
  \text{stable noncollapsed Ricci-flat bubble}
  \Longrightarrow \text{hyper-Kähler ALE/ADE bubble}.
  \tag{497.9}
\]

It cannot presently be strengthened to assert the existence of the object on
the left-hand side.

---

## 3. The rank-one orbit does not generate the required orbifold

Let \(G=SU(4)\times SU(2)\), and choose a nonzero decomposable representative
of \(\Delta\in\mathbb C^4\otimes\mathbb C^2\); replacing the first factor by
its dual only conjugates the displayed phases.

### Proposition 497.D — connected stabilizer

The affine stabilizer of a fixed nonzero rank-one representative is

\[
  G_\Delta\cong U(3).
  \tag{497.10}
\]

One explicit embedding is

\[
  A\longmapsto
  \left(
    \operatorname{diag}\bigl((\det A)^{-1},A\bigr),
    \operatorname{diag}\bigl(\det A,(\det A)^{-1}\bigr)
  \right),
  \qquad A\in U(3),
  \tag{497.11}
\]

with the exponents conjugated in the dual convention.  Both displayed
matrices have determinant one and their phases cancel on the chosen tensor.
The dimension check is

\[
  \dim G=18,
  \qquad \dim(G\cdot\Delta)=9,
  \qquad \dim G_\Delta=9=\dim U(3).
  \tag{497.12}
\]

Since \(U(3)\) is connected,

\[
  \pi_0(G_\Delta)=1.
  \tag{497.13}
\]

In particular, the internal central element
\(\omega I_3\in SU(3)\subset U(3)\) is connected to the identity by

\[
  A(t)=e^{2\pi i t/3}I_3,
  \qquad 0\le t\le1.
  \tag{497.14}
\]

It is not a discrete component forced by symmetry breaking.

The projective stabilizer has one additional connected phase (up to the
finite common kernel), so projectivization does not create a component group.

### Proposition 497.E — wrong normal dimension and wrong quotient

The projective rank-one locus is the Segre variety

\[
  \mathbb{CP}^3\times\mathbb{CP}^1
  \hookrightarrow \mathbb{CP}^7.
  \tag{497.15}
\]

It has complex dimension four and complex codimension three.  Therefore its
normal slice is \(\mathbb C^3\), not \(\mathbb C^2\).

Up to dual/conjugate convention, the affine stabilizer acts normally by

\[
  \rho_N(A)=(\det A)^{-1}A.
  \tag{497.16}
\]

This map is surjective onto \(U(3)\).  Its scalar kernel is
\(\{I_3,-I_3\}\), because

\[
  \rho_N(\lambda I_3)=\lambda^{-2}I_3=I_3
  \quad\Longleftrightarrow\quad \lambda=\pm1.
  \tag{497.17}
\]

Hence the effective normal action is still connected.  Since \(U(3)\) is
transitive on the unit \(S^5\subset\mathbb C^3\), the full orbit-space slice
is only the radial half-line.

If one instead quotients by the chosen central \(C_3\) alone, its normal
weights are

\[
  (1,1,1)\quad\text{on }\mathbb C^3,
  \tag{497.18}
\]

with five-dimensional link \(S^5/C_3\).  The \(A_2\) surface singularity is

\[
  \mathbb C^2/C_3,
  \qquad (z_1,z_2)\mapsto(\omega z_1,\omega^2 z_2),
  \tag{497.19}
\]

with weights \((1,2)\) and three-dimensional lens link.  Equations
(497.18) and (497.19) are different singularities.

Thus the rank-one orbit derives an internal \(C_3\) subgroup after nonzero
rank-one activation, but neither its stabilizer nor its normal slice forces the
spatial \(A_2\) orbifold.

---

## 4. Complete ALE census

For a connected, simply-connected hyper-Kähler ALE four-manifold of ADE type,
let \(r=b_2(P_\Gamma)\).  The asymptotic volume ratio and Gauss–Bonnet energy
are

\[
  \Theta_\infty
  :=\operatorname{AVR}(P_\Gamma)
  =\frac1{|\Gamma|},
  \qquad
  E(P_\Gamma)
  :=\int_{P_\Gamma}|\operatorname{Rm}|^2
  =8\pi^2\left(r+1-\frac1{|\Gamma|}\right).
  \tag{497.20}
\]

The full finite-subgroup classification gives:

| Type | \(|\Gamma|\) | \(r=b_2\) | \(\Theta_\infty\) | \(E/\pi^2\) |
|---|---:|---:|---:|---:|
| \(A_{n-1}\), \(n\ge2\) | \(n\) | \(n-1\) | \(1/n\) | \(8(n-1/n)\) |
| \(D_k\), \(k\ge4\) | \(4(k-2)\) | \(k\) | \(1/[4(k-2)]\) | \(8(k+1-1/[4(k-2)])\) |
| \(E_6\) | 24 | 6 | \(1/24\) | \(167/3\) |
| \(E_7\) | 48 | 7 | \(1/48\) | \(383/6\) |
| \(E_8\) | 120 | 8 | \(1/120\) | \(1079/15\) |

The low entries controlling the sharp gaps are:

| Type | \(\Theta_\infty\) | \(E/\pi^2\) |
|---|---:|---:|
| flat | 1 | 0 |
| \(A_1\) | \(1/2\) | 12 |
| \(A_2\) | \(1/3\) | \(64/3\) |
| \(A_3\) | \(1/4\) | 30 |
| \(D_4\) | \(1/8\) | 39 |
| \(E_6\) | \(1/24\) | \(167/3\) |

The \(A\)-family energy is strictly increasing with \(n\); the \(D\)-family
begins at 39 and is strictly increasing; the exceptional family begins above
that.  These facts close the infinite families rather than merely checking a
finite list.

---

## 5. Sharp geometry-only forcing theorems

### Theorem 497.F — AVR pinching forces \(A_2/C_3\)

Assume \(P_\Gamma\) is connected, simply-connected, nonflat, hyper-Kähler and
ALE.  If

\[
  \frac14<\Theta_\infty<\frac12,
\]

then by (497.20)

\[
  \frac14<\frac1{|\Gamma|}<\frac12
  \quad\Longrightarrow\quad
  2<|\Gamma|<4.
\]

Therefore \(|\Gamma|=3\).  The unique group of order three is cyclic, and the
finite-\(SU(2)\)/McKay classification identifies its ALE resolution as
\(A_2\).  No group or boundary datum occurs in the hypothesis.

The interval is sharp in the ADE census: \(A_1\) lies at \(1/2\) and
\(A_3\) lies at \(1/4\).  A useful symmetric but narrower formulation is

\[
  \left|\Theta_\infty-\frac13\right|<\frac1{12}.
  \tag{497.21}
\]

The radius \(1/12\) is maximal for a symmetric open ball, because \(A_3\) is
exactly that distance from \(A_2\).

### Theorem 497.G — curvature-energy pinching forces \(A_2/C_3\)

Under the same hypotheses, if

\[
  12\pi^2<E(P_\Gamma)<30\pi^2,
\]

then the ADE census contains exactly one entry in the open interval:

\[
  E(P_\Gamma)=\frac{64}{3}\pi^2,
  \qquad P_\Gamma=A_2,
  \qquad \Gamma=C_3.
  \tag{497.22}
\]

Again the endpoints are the neighboring \(A_1\) and \(A_3\) energies.  The
maximal symmetric open ball about the \(A_2\) value is

\[
  \left|rac{E}{\pi^2}-\frac{64}{3}\right|<\frac{26}{3},
  \tag{497.23}
\]

because \(A_3\), at distance \(26/3\), is nearer than \(A_1\), at distance
\(28/3\).

### Theorem 497.H — harmonic-rank forcing

For these ALE spaces, the dimension of the \(L^2\) harmonic two-form space is
the ADE rank \(r=b_2\).  The equality \(r=2\) occurs only for \(A_2\).  Thus a
topology-neutral analytic index theorem that derived exactly two normalizable
harmonic two-forms would also force \(C_3/A_2\).

---

## 6. Why the present H1–H3 package does not imply the pinching

### H1: cutoff scale separation

The blow-up scale and cutoff ratio constrain a dimensionful curvature radius.
Both \(\Theta_\infty\) and \(\int|\operatorname{Rm}|^2\) are invariant under
four-dimensional metric rescaling.  Consequently scale separation alone
cannot place either invariant in the required window.

### H2: noncollapsing

The current conclusion is

\[
  \operatorname{Vol}B_r(x)\ge c r^4
  \qquad\text{for some }c>0.
  \tag{497.24}
\]

All finite-\(SU(2)\) ALE spaces have a positive asymptotic volume ratio, so an
unspecified positive \(c\) does not distinguish their orders.  Strict forcing
would require the normalized asymptotic statement

\[
  \frac14<
  \lim_{r\to\infty}\frac{\operatorname{Vol}B_r(x)}{\omega_4r^4}
  <\frac12,
  \tag{497.25}
\]

with both inequalities derived from topology-neutral estimates.

### H3: fixed-end minimization

Minimization among metrics with a given ALE end and relative topological class
can choose the hyper-Kähler representative inside that class.  It cannot
compare \(A_1,A_2,A_3,D_4,E_6,\ldots\), because those lie in different classes.

### The SC496 density threshold

The earlier implication

\[
  \rho:\Gamma\twoheadrightarrow C_3
  \quad\text{and}\quad \operatorname{AVR}>\frac16
  \quad\Longrightarrow\quad \Gamma=C_3
  \tag{497.26}
\]

is correct and sharp **after** the primitive character is supplied.  It is not
a topology-neutral selector.  With \(\rho\) removed, the inequality
\(\operatorname{AVR}>1/6\) admits

\[
  \text{flat},\ A_1,\ A_2,\ A_3,\ A_4.
  \tag{497.27}
\]

Equation (497.1) is the stronger character-free replacement.

---

## 7. Exact missing bridge

A successful topology-neutral activation theorem needs more than a named
charge.  It must construct an upstream object \(Q\) and prove all of the
following without fixing an ADE, APS, Wilson, K3, or orbifold sector:

1. **Definition:** \(Q\) is defined on the topology-neutral configuration
   space \(\mathcal C_0\) and is invariant under the allowed gauge,
   diffeomorphism, and finite-action homotopies.
2. **Quantization:** \(Q\) lies in a discrete lattice, so concentration cannot
   leak continuously to zero.
3. **Nonvanishing:** the field equations, global constraints, or a compulsory
   relative index prove \(Q\ne0\) for every admissible vacuum—not merely for a
   chosen component.
4. **Concentration:** a topology-neutral coercive estimate such as
   \[
     \sum_i\int_{P_i}|\operatorname{Rm}|^2
       \ge c_0|Q|>0
     \tag{497.28}
   \]
   forces at least one nonflat bubble.
5. **Pinching:** the same upstream data imply one of (497.1)--(497.3), possibly
   together with a one-bubble/no-splitting theorem.

Items 3 and 5 are the hard parts.  A characteristic class that can take the
value zero does not activate topology.  An energy lower bound that merely
forces “some nonflat ALE” selects \(A_1\) first under a positive action; it
does not select \(A_2\).

Three mathematically clean exits are now visible:

- derive the normalized expanding-annulus estimate (497.25);
- derive the curvature-energy bracket (497.2) from a nonzero charge plus a
  topology-neutral upper bound;
- derive exactly two \(L^2\) harmonic two-forms from an upstream relative
  index whose nonzero value is itself compulsory.

Until one of these is proved, the correct logical status is

\[
  \boxed{
  \text{A}_2/C_3\text{ is sharply forceable from geometry, but the required
  geometric premise and bubble activation remain open.}}
  \tag{497.29}
\]

---

## 8. What survives after the provenance firewall

The reordering does not discard the downstream work.  It classifies it.

### Topology-neutral or conditionally reusable

- metric-bundle local dynamics and the open-cone fibre;
- compactness/bubble extraction, with zero bubbles explicitly allowed;
- Ricci-flat/hyper-Kähler ALE classification conditional on a bubble;
- the Gauss–Bonnet energy and asymptotic-volume identities;
- generic Kronheimer, McKay, conic, APS, and determinant analysis after the
  asymptotic group has been derived;
- the internal algebraic \(C_3=Z(SU(3))\), conditional on nonzero rank-one
  support.

### Downstream branch data only

- \(A_2/C_3\) or \(E_6/T^*\) cap choice;
- lens/spherical-space-form eta and torsion data;
- K3 root-divisor embeddings;
- primitive order-three boundary characters;
- Wilson representatives, orbifold projections, flavour consequences, and
  all scale/CMB outputs.

If (497.1), (497.2), or (497.3) is eventually derived, the \(A_2\) orbifold,
McKay, APS, and Wilson analysis can be rebuilt downstream with no feedback from
its outputs into the selector.

Global Cauchy topology, primitive gauge holonomy, and all radii remain separate
questions even after local \(A_2/C_3\) is forced.

---

## 9. Executable certificate

Run

```powershell
python scripts/497_topology_neutral_bubble_activation_pinching.py
```

The certificate performs exact rational checks of the complete ADE formulas
and infinite-family tails; verifies the sharp AVR, energy, and harmonic-rank
selectors; audits the committed source for preloaded topology; checks the
rank-one stabilizer path and normal representation; exhibits the flat/no-bubble
countermodel; and enforces the upstream/downstream provenance order.

Frozen result:

```text
SC497 result: 123/123 checks passed
Verdict: the committed framework does not yet force a nonflat bubble.
Conditional theorem: a nonflat simply-connected hyper-Kahler ALE bubble
with 1/4<AVR<1/2, or 12*pi^2<E<30*pi^2, or b2=2 is exactly A2/C3.
Missing bridge: derive Q!=0 plus concentration and one pinching bound from
topology-neutral dynamics.  No topology or prediction is promoted.
```
