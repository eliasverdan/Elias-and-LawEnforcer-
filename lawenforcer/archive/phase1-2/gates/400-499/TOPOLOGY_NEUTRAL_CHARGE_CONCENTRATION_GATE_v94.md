# Topology-neutral charge and concentration-activation gate (SC498)

## Verdict

The registered exit is **NO-GO for the present framework**, with two sharp
positive results.

No currently committed characteristic number, index, winding, anomaly,
spectral-flow, no-boundary datum, or gauge charge proves the complete chain

\[
  \text{topology-neutral equations}
  \Longrightarrow Q\ne0
  \Longrightarrow \text{gravitational concentration}
  \Longrightarrow A_2/C_3.
  \tag{498.1}
\]

Every audited candidate fails at least one of the following requirements:

1. it is defined on the topology-neutral configuration space
   \(\mathcal C_0\), including the trivial/no-defect stratum;
2. the equations of motion or admissibility conditions force \(Q\ne0\);
3. a bubble-tree conservation theorem puts no charge on the smooth body or
   necks;
4. the charge controls **gravitational** curvature concentration rather than
   only gauge or texture energy;
5. the resulting defect is pinned to one \(A_2\) bubble rather than allowed to
   split into two \(A_1\) bubbles.

The first sharp positive result is a correction to the selector itself.  For a
finite bubble tree \(\mathcal T\) whose vertices are connected,
simply-connected, nonflat hyper-Kähler ALE four-manifolds,

\[
  \boxed{
  \mathcal T=\{A_2\}
  \quad\Longleftrightarrow\quad
  12\pi^2<E_{\mathcal T}<24\pi^2 .}
  \tag{498.2}
\]

This is the sharp **full-tree** replacement for SC497's one-bubble interval
\(12\pi^2<E<30\pi^2\).  The endpoints are realized by \(A_1\) and
\(A_1+A_1\).  Thus SC497 remains correct on its stated connected one-bubble
scope, but its \(30\pi^2\) upper endpoint cannot be used before a one-bubble
or no-splitting theorem has been proved.

The second positive result is the closest bridge furnished by the already
derived internal \(C_3\).  Its complex weight-\((1,2)\) four-plane has the
nonzero universal equivariant Euler class

\[
  e_{C_3}(\mathbb C_1\oplus\mathbb C_2)
  =(u)(2u)=2u^2\ne0,
  \qquad
  H^*(BC_3;\mathbb Z)=\mathbb Z[u]/(3u),\quad |u|=2.
  \tag{498.3}
\]

But (498.3) becomes a class on spacetime only after a classifying map
\(f:X\to BC_3\), equivalently a principal \(C_3\) bundle, is supplied.  The
topology-neutral trivial bundle has \(f^*u=0\), hence
\(f^*e_{C_3}=0\).  A nontrivial pullback therefore assumes precisely the
spatial/Wilson datum that the derivation is meant to produce.  The universal
internal class is real and useful; it is not yet a spatial defect charge.

No topology and no prediction are promoted by this gate.

---

## 1. What a topology-forcing charge theorem actually has to prove

A sector label and a selected sector are different statements.  Likewise, a
nonzero global charge and a curvature bubble are different statements.

For a degenerating sequence, the relevant conservation law must have the
form

\[
  Q_{\rm total}
  =Q_{\rm body}+Q_{\rm neck}
   +\sum_{i=1}^{N}q(P_i).
  \tag{498.4}
\]

Even if \(Q_{\rm total}\ne0\), equation (498.4) permits

\[
  Q_{\rm body}=Q_{\rm total},
  \qquad N=0.
  \tag{498.5}
\]

Bubble activation therefore needs a **body- and neck-vanishing theorem**, not
merely charge quantization.  After activation, selection is a further step.
For an additive ALE-rank charge with \(Q_{\rm total}=2\) and
\(Q_{\rm body}=Q_{\rm neck}=0\), the partitions are

\[
  2=2
  \qquad\text{or}\qquad
  2=1+1,
  \tag{498.6}
\]

corresponding to

\[
  A_2
  \qquad\text{or}\qquad
  A_1+A_1.
  \tag{498.7}
\]

Thus the required object is not just a topological charge.  It must be a
**relative, localizing, gravitational, and indecomposable defect charge**.

The weakest complete standard is:

\[
\begin{array}{ll}
\text{Definition:}&Q\text{ exists on all of }\mathcal C_0,\\
\text{Activation:}&\mathrm{EOM}\Longrightarrow Q_{\rm total}\ne0,\\
\text{Localization:}&Q_{\rm body}=Q_{\rm neck}=0,\\
\text{Coercivity:}&E_{\rm def}\ge c|Q_{\rm total}|>0,\\
\text{Pinching:}&12\pi^2<E_{\rm def}<24\pi^2
                  \text{ or an equivalent no-splitting theorem.}
\end{array}
\tag{498.8}
\]

A lower bound by itself cannot do the last job: arbitrarily many \(A_1\)
bubbles satisfy an arbitrarily large lower bound.

---

## 2. Material correction: the Lorentzian metric fibre is not contractible

Let \(F_0\) be the identity component of the fibre of Lorentzian metrics.  Up
to the determinant direction,

\[
  F_0=GL^+(4,\mathbb R)/SO^+(3,1),
  \qquad
  F_0^{\rm tr}=SL(4,\mathbb R)/SO_0(3,1).
  \tag{498.9}
\]

Mostow/polar decomposition retracts these reductive homogeneous spaces onto
the quotient of maximal compact subgroups:

\[
  F_0\simeq SO(4)/SO(3)\simeq S^3.
  \tag{498.10}
\]

Consequently

\[
  \boxed{\pi_3(F_0)=\mathbb Z.}
  \tag{498.11}
\]

The manuscript already states (498.10)--(498.11) in its fibre-topology and
fibre-instanton discussions.  Elsewhere it calls
\(SL(4,\mathbb R)/SO_0(3,1)\) contractible by Iwasawa decomposition.  That is
the wrong quotient.  Contractibility applies to the Riemannian symmetric
space

\[
  SL(4,\mathbb R)/SO(4),
  \tag{498.12}
\]

and separately to the physical scalar coset

\[
  SO(6,4)/(SO(6)\times SO(4))\simeq\mathbb R^{24}.
  \tag{498.13}
\]

SC497's candidate table has been corrected.  The two contradictory mainline
occurrences must be restated in the next propagation pass because their
surrounding “no non-factored instanton” conclusion depends on the invalid
contractibility claim.

This correction does **not** activate topology.  A metric-fibre winding
number still needs:

- a compact oriented three-cycle and a framing/trivialization on which to
  evaluate it;
- a field equation excluding the constant section;
- a theorem transferring fibre-texture charge to base Riemann curvature;
- a pinching or no-splitting estimate.

The constant section has winding zero.  Moreover an ordinary two-derivative
three-dimensional texture has Derrick scaling

\[
  E_2[\phi_\lambda]=\lambda E_2[\phi],
  \tag{498.14}
\]

so winding alone supplies no positive scale-independent lower bound as
\(\lambda\to0\).  A Skyrme-type term, a critical higher-derivative term, or a
mixed gravitational transgression would be new dynamics.

---

## 3. The strongest characteristic-class calculation inside the metric bundle

Along the canonical metric section,

\[
  V:=\sigma_g^*T^vY\cong\operatorname{Sym}^2T^*X.
  \tag{498.15}
\]

This bundle has rank ten over a four-manifold.  Therefore

\[
  e(V)\in H^{10}(X;\mathbb Z)=0.
  \tag{498.16}
\]

The splitting-principle weights of \(T_{\mathbb C}X\) may be written
\(\{x,-x,y,-y\}\).  Summing the squares of the ten symmetric-square
weights gives six times the vector result, hence

\[
  p_1(\operatorname{Sym}^2T^*X)=6p_1(TX).
  \tag{498.17}
\]

It is not an independent charge.  On the topology-neutral mainline bases
\(\mathbb R^4\), \(\mathbb R\times\Sigma^3\), and the admitted
asymptotically flat/de Sitter cases, the committed metric-only result is
\(p_1(TX)=0\).

The negative DeWitt four-plane does not evade this conclusion.  It is
constructed only after choosing a future timelike vector \(u\), and the
SC496 soldering identifies it pointwise with \(TX\).  A time-oriented
Lorentzian spacetime already has a nowhere-zero timelike section, so

\[
  e(TX)=0.
  \tag{498.18}
\]

Finally, metric compatibility gives \(\nabla g=0\).  The vertical component
of the canonical metric section's horizontal differential is zero.  There is
therefore no canonical transverse zero set whose Thom class could generate a
defect.

### 3.1 The internal equivariant Euler class

The derived \(C_3\) representation does improve the algebraic situation.  If
\(L_j\) is the complex line of character \(j\), then the isolated crepant
four-plane is

\[
  (R_-^4,J)\cong L_1\oplus L_2,
\]

and equation (498.3) follows.  This is the strongest topology-free
characteristic datum found in the audit.

For a principal \(C_3\) bundle \(P\to X\) classified by
\(f:X\to BC_3\), the spacetime class is

\[
  e(P\times_{C_3}R_-^4)=f^*(2u^2).
  \tag{498.19}
\]

But the trivial classifying map is admissible and gives zero.  Forcing
\(f^*u\ne0\) is exactly the missing theorem that a nontrivial spatial
\(C_3\) bundle/Wilson sector exists.  Declaring (498.19) nonzero would insert
the desired topology by hand.

Even a nonzero (498.19) would initially force a zero of a transverse section,
not an ALE curvature bubble.  A vertical-to-base curvature localization
identity would still be needed.

---

## 4. Exact countermodels to the tempting charge transfers

### 4.1 MacDowell--Mansouri degree does not follow from the tetrad

The MM branch introduces a Euclidean Higgs map
\(\Phi:S^4\to S^4\) with \(k=\deg\Phi\in\mathbb Z\).  This already uses a
compact Euclidean \(S^4\) domain and restricted \(S^4\) target, and no current
equation excludes \(k=0\).

More decisively, the Cartan co-tetrad is a **covariant** derivative,

\[
  e^a{}_{\mu}=(D_A\Phi)^a{}_{\mu},
  \tag{498.20}
\]

not the ordinary derivative of the map.  On a parallelizable local or compact
four-base, take

\[
  \Phi=\ell e_5,
  \qquad
  A_\mu=\ell^{-1}J_{\mu5}.
  \tag{498.21}
\]

Then

\[
  d\Phi=0,
  \qquad
  D_\mu\Phi=e_\mu,
  \qquad
  \det(e^a{}_{\mu})=1.
  \tag{498.22}
\]

Thus a constant, degree-zero Higgs can have nondegenerate Cartan soldering.
The explicit matrix calculation is certified in SC498.  This is consistent
with the standard Cartan-gravity formulation, where the coframe and Lorentz
connection are components of one Cartan connection; see
[Westman--Zlosnik](https://arxiv.org/abs/1302.1103) and
[Wise](https://arxiv.org/abs/gr-qc/0611154).

There is also a normalization mismatch:

\[
  k=c_2^+=1,
  \qquad
  \chi(S^4)=2,
  \tag{498.23}
\]

and the manuscript correctly states that these are distinct.  For an ALE
vertex,

\[
  r=b_2=\chi-1=-\sigma.
  \tag{498.24}
\]

Therefore \(\chi=2\) corresponds to \(A_1\), not \(A_2\); \(A_2\) has
\((r,\chi,\sigma)=(2,3,-2)\).

### 4.2 Gauge instanton number does not activate gravitational bubbling

On flat \((\mathbb R^4,\delta)\), a BPST \(SU(2)\) instanton has

\[
  c_2=1,
  \qquad
  \int_{\mathbb R^4}|\operatorname{Rm}(\delta)|^2=0.
  \tag{498.25}
\]

The normalized radial density integration is reproduced exactly in the
certificate.  Hence no universal inequality

\[
  \int|\operatorname{Rm}|^2\ge c|c_2|,
  \qquad c>0,
  \tag{498.26}

follows while the physical gauge connection is independent of the
Levi-Civita connection.  A mixed topological coupling that transfers gauge
charge into a gravitational Euler/signature defect would be genuinely new
architecture.

### 4.3 Signature change is the wrong kind of defect

The constant-coefficient path

\[
  g_s=\operatorname{diag}(s,1,1,1),
  \qquad -1\le s\le1,
  \tag{498.27}

crosses \(\det g=0\) once between Lorentzian and Euclidean endpoints.  Every
nonsingular member is flat.  Therefore even a mod-two intersection number
for a prescribed signature-changing path does not imply ALE curvature
concentration.  The wall is codimension one in the metric carrier; an ALE
point defect is a different, codimension-four analytic phenomenon.  The
committed dynamics also permit reflection at the wall, so the crossing is not
universally forced.

---

## 5. Candidate census

| Candidate | What is genuinely available | Decisive failure |
|---|---|---|
| Lorentzian metric-fibre \(\pi_3\) | \(\pi_3(F_0)=\mathbb Z\) | Needs a three-cycle/framing; constant section has zero winding; no \(\mathrm{Rm}\) bound |
| \(C_3\)-equivariant Euler/Thom class | Universal class \(2u^2\ne0\) | Nonzero spacetime pullback already requires a nontrivial principal \(C_3\) bundle |
| Projective \(\Delta\)/Segre winding | \(\pi_3(\mathbb{CP}^3\times\mathbb{CP}^1)=\mathbb Z\) | Projectivization removes \(\Delta=0\); the affine field contracts through the origin and current dynamics select it |
| MM degree | \(k\in\pi_4(S^4)=\mathbb Z\) after the \(S^4\) restriction | \(k=0\) remains; \(D_A\Phi\) can be nondegenerate with \(d\Phi=0\); \(k=1\ne r=2\) |
| Euler/Gauss--Bonnet | Exact curvature identity once a closed manifold or ALE end is supplied | The domain topology/end is already present; global charge can stay on the smooth body |
| Pontryagin/signature | APS/Chern--Weil identity in a supplied relative problem | Mainline topology-neutral bases have \(p_1=0\); the trivial sector is allowed |
| Metric-bundle \(e,p_1\) | \(e(V)=0\), \(p_1(V)=6p_1(TX)\) | Gives no new nonzero class |
| Gauge \(c_2\)/Chern--Simons | Quantized after bundle and asymptotic data are supplied | Flat connection has zero charge; BPST charge does not control \(\mathrm{Rm}\) |
| Spin\(^c\)/APS index | Integer after manifold, line, boundary operator, and projector are supplied | It constrains a supplied cap; it does not create a boundary or force bubbling |
| Spectral flow/family index | Integer for a specified operator path | Constant path has zero flow; a zero mode is not curvature concentration |
| Determinant/anomaly holonomy | A flat consistently trivialized determinant line | Actual character and closed-loop holonomy are trivial; phases give no positive energy |
| Mathai--Quillen degree | Equivariant index in the fixed affine-\(E_6\) quiver/ALE branch | It is topology-loaded; the 318 physical partners are absent and acyclic response cancels |
| Signature-wall intersection | Mod-two crossing after endpoints are fixed | Crossing is not forced and can occur with \(\mathrm{Rm}=0\) |
| No-boundary \(S^4\) data | Smooth compact cap if that global topology is chosen | \(S^4\) is an input and a smooth body can carry its Euler number without a bubble |
| \(BZ_3\) bordism / eta--rho / Wilson CS | Protects a supplied primitive boundary class and its APS phase | Requires the boundary and class first; persistence is not activation and a phase gives no curvature bound |
| K3 Euler/signature budget | Fixed total \((\chi,\sigma)=(24,-16)\) after K3 is supplied | The budget can split among many bubbles and is not topology-neutral |
| \(L^2\)-harmonic rank | \(b_2(P)=r\) for an existing ALE vertex | It is defined after bubbling; total rank two allows \(A_2\) or \(A_1+A_1\) |
| Stiefel--Whitney/spin data | Orientation, time orientation, and spin/spin\(^c\) consistency | Relevant obstruction classes are already zero; the trivial determinant line remains allowed |

Ray--Singer torsion is not lattice-valued and supplies only a finite
fixed-sector weight.  Nieh--Yan/Holst transgressions are not live quantized
charges in the committed torsion-free Levi-Civita sector.  Neither changes the
census.

The K3 budget failure is not merely logical.  In the Kummer degeneration,
the sixteen singularities of \(T^4/\mathbb Z_2\) resolve with sixteen
Eguchi--Hanson \(A_1\) bubbles.  Their energies and signatures exactly exhaust

\[
  16(12\pi^2)=192\pi^2,
  \qquad
  16(-1)=-16.
  \tag{498.28}
\]

Thus the complete K3 budget does not select \(A_2\).  A modern rigorous Kummer
construction explicitly obtains Eguchi--Hanson metrics as the ALE rescaled
limits: [Jiang, arXiv:2501.08491](https://arxiv.org/abs/2501.08491).

---

## 6. Sharp full-tree theorem

Let

\[
  \mathcal T=\{P_1,\ldots,P_N\}
\]

be a finite bubble tree of connected, simply-connected, nonflat hyper-Kähler
ALE four-manifolds, and define

\[
  E_{\mathcal T}
  =\sum_{i=1}^{N}\int_{P_i}|\operatorname{Rm}|^2.
  \tag{498.29}
\]

For an ADE vertex of rank \(r\) and group at infinity \(\Gamma\),

\[
  \frac{E(P_\Gamma)}{8\pi^2}
  =r+1-\frac1{|\Gamma|}.
  \tag{498.30}
\]

The low spectrum is

\[
\begin{array}{c|ccccc}
\text{tree}&\varnothing&A_1&A_2&A_1+A_1&A_3\\ \hline
E_{\mathcal T}/\pi^2&0&12&64/3&24&30.
\end{array}
\tag{498.31}
\]

Every nonflat vertex has energy at least \(12\pi^2\), with equality only for
\(A_1\).  Therefore \(E_{\mathcal T}<24\pi^2\) implies \(N\le1\).  If also
\(E_{\mathcal T}>12\pi^2\), the only remaining single vertex is \(A_2\):
\(A_3\) already has energy \(30\pi^2\), \(D_4\) has \(39\pi^2\), and the
families increase thereafter.  Conversely \(E_{A_2}=64\pi^2/3\) lies in the
open interval.  This proves (498.2).

The interval is maximal and sharp in the tree spectrum.  Its nearest lower
competitor is \(A_1\), while its nearest upper competitor is not \(A_3\) but
\(A_1+A_1\).

The theorem requires the stated simply-connected hyper-Kähler ALE-vertex
hypothesis.  If compactness produces a non-simply-connected bubble and only
its universal cover is classified, an additional quotient analysis is
required.

### 6.1 Why AVR and \(L^2\) rank need a one-bubble theorem

AVR is a per-end/per-vertex invariant, not an additive invariant of a tree.
The window

\[
  \frac14<\operatorname{AVR}(P_i)<\frac12
\]

identifies that vertex as \(A_2\), but it does not exclude other vertices.

Likewise

\[
  \dim H^2_{(2)}(P)=2
\]

forces \(A_2\) for one connected ALE bubble.  A theorem giving only

\[
  \sum_i\dim H^2_{(2)}(P_i)=2
\]

leaves \(A_2\) and \(A_1+A_1\).  If the quantity is a signed Fredholm index,
kernel/cokernel cancellation introduces an additional gap before it can be
read as the unsigned rank.

---

## 7. Conditional curvature binding

There is a useful pure-geometric comparison.  At total ALE rank two,

\[
  2E_{A_1}-E_{A_2}=\frac{8\pi^2}{3}>0.
  \tag{498.32}
\]

More generally,

\[
\frac{E_{A_a}+E_{A_b}-E_{A_{a+b}}}{8\pi^2}
=
\frac{ab(a+b+2)}{(a+1)(b+1)(a+b+1)}>0.
\tag{498.33}
\]

Repeated merging shows that at fixed total rank \(R\), one \(A_R\) vertex
uniquely minimizes the bare positive curvature energy among all \(A\)-type
trees.  At the same rank, \(D_R\) and \(E_R\) have larger group order than
\(A_R\), hence larger energy by (498.30).  Therefore:

> Conditional on a localized total rank \(R\), a legitimate comparison by
> the bare positive curvature functional, and no topology-dependent finite
> terms, the unique minimum is one \(A_R\) bubble.

For \(R=2\), this gives \(A_2\).  It is not yet a physical selector.  SC495
proved that allowed finite Euler/Weyl and isotropy-supported terms can reverse
cross-topology effective-action differences while preserving the same local
saddles and boundary operators.  Equations (498.32)--(498.33) become
promotable only after a UV prescription controls those finite terms.  They
also do not derive the rank \(R=2\) premise.

---

## 8. What is now forced, conditional, and still absent

### Forced or corrected

- The internal algebraic \(C_3\) remains derived at the rank-one orbit level.
- The Lorentzian metric fibre has genuine \(\pi_3=\mathbb Z\); the contrary
  contractibility argument is invalid.
- The internal weight-\((1,2)\) representation has a nonzero universal
  \(C_3\)-equivariant Euler class.
- The vertical metric bundle supplies no new ordinary Euler/Pontryagin charge:
  \(e=0\), \(p_1=6p_1(TX)\).
- The full-tree interval \((12,24)\pi^2\) is the sharp geometry-only
  \(A_2\) selector.
- At fixed rank, bare curvature binds ADE trees into one \(A_R\) vertex.

### Conditional

- Given one nonflat simply-connected hyper-Kähler ALE bubble, the SC497 AVR,
  energy, or \(b_2\) windows identify \(A_2\).
- Given a primitive geometric \(\Gamma\twoheadrightarrow C_3\) and a
  Thom-preserving degree-\(\pm1\) map, SC496 forces faithfulness and hence
  \(\Gamma=C_3\).
- Given localized rank two plus no splitting, curvature binding selects
  \(A_2\).

### Still absent

- a topology-neutral field equation forcing any relevant \(Q\ne0\);
- a canonical nontrivial classifying map \(X\to BC_3\);
- a body- and neck-vanishing conservation theorem;
- a mixed transgression from internal/gauge charge to base Riemann curvature;
- a derived upper bound \(E_{\rm def}<24\pi^2\) or no-splitting theorem;
- UV control needed to promote cross-topology curvature binding.

---

## 9. The next decisive target

> **Resolved and superseded by SC499.** The ordinary nonzero pullback in
> (498.34) is not merely underived; it is impossible on the admitted smooth
> oriented four-bases. The class \(2u^2\) is order-three torsion, whereas
> ordinary \(H^4\) is torsion-free in the closed oriented case and vanishes
> in the boundary, globally hyperbolic and punctured cases. Also
> \([S^3,BC_3]=0\), so a \(C_3\) torsor cannot be a smooth codimension-four
> point charge. SC499 replaces (498.34) by a relative/link target and proves
> that integer total ALE rank two plus a nonzero character on one actual
> vertex link forces exactly \(A_2\).

The candidate inventory is now exhausted far enough that another abstract
integer is unlikely to help.  The next useful target is the closest surviving
structure:

> **Equivariant defect-transgression target.** Starting only from the derived
> internal \(C_3\) weight-\((1,2)\) module and the actual \(Y^{14}\) fields,
> either construct a canonical dynamical classifying map and relative Thom
> class whose pullback is forced nonzero and localizes into base curvature, or
> prove that every natural pullback factors through the trivial \(C_3\) bundle.

A positive result would have to establish

\[
\begin{aligned}
&a:X\setminus Z\longrightarrow BC_3,
\qquad a^*(2u^2)\ne0,\\
&Q_{\rm body}=Q_{\rm neck}=0,
\qquad Q_{\rm def}=2,\\
&12\pi^2<E_{\rm def}<24\pi^2
\quad\text{or}\quad N_{\rm bubbles}=1.
\end{aligned}
\tag{498.34}
\]

If the only way to obtain \(a^*u\ne0\) is to specify a nontrivial Wilson or
principal \(C_3\) bundle, that route closes as circular.  If a canonical
field zero set produces \(a\) dynamically, it would be the first genuine
topology-forcing bridge in the chain.

---

## 10. Reproducibility

Run

```text
python scripts/498_topology_neutral_charge_concentration.py
```

The certificate verifies:

- all committed provenance anchors and the fibre-topology contradiction;
- the Mostow-retract dimension checks and metric-bundle characteristic-class
  arithmetic;
- the nonzero universal \(C_3\)-equivariant Euler class and its trivial
  spacetime pullback;
- the constant-Higgs/nondegenerate-Cartan-tetrad countermodel;
- the BPST gauge-charge/flat-gravity countermodel;
- the flat signature-change countermodel;
- the complete registered charge-candidate failure matrix;
- charge conservation and the \(2=2=1+1\) splitting obstruction;
- the exact low bubble-tree spectrum and theorem (498.2);
- the general curvature-binding identity (498.33);
- the two honest sufficient packages and the registered NO-GO exit.

Result: **146/146 checks passed**.
