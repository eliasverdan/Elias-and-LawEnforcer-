# Named-root and contraction-chamber audit

## Verdict

The finite McKay calculation lands in two different senses.

\[
\boxed{
\begin{array}{c|c}
\text{orbit-level local McKay data} & \text{proved}\\
\text{one simultaneous fixed-chamber }(0,e_+,e_-)\text{ triple}
& \text{proved constructively}\\
\text{the manuscript's named global roots satisfy the vanishing theorem}
& \text{not defined well enough to test}
\end{array}}
\]

At orbit level, the three classes used in the sector-family ledger have
exactly the required \(E_6\) discriminant content:

- a colour \(A_2\) root has zero \(E_6\) degree class;
- the \(81\) roots in one mixed orbit have \(E_6\) projection in the
  minuscule \(\mathbf{27}\) orbit;
- the other \(81\) have projection in the
  \(\overline{\mathbf{27}}\) orbit.

After \(E_6\)-Weyl normalization their dominant Dynkin labels are

\[
0,\qquad e_+,\qquad e_-.
\]

Thus the *local character-to-McKay-node dictionary* is proved.
The explicit \(E_8\) enumeration in `verify_proof_round6.py` proves more:
there exists one fixed \(E_6\) chamber containing simultaneous representatives
of the three sector orbits with labels \(0,e_+,e_-\).  This removes a possible
finite-lattice obstruction.  It does not make those representatives the
manuscript's named holomorphic line bundles or select their effective signs.

The source does not, however, choose three vectors \(u_0,u_1,u_2\), one
ordered \(E_6\) simple-curve basis, and one polarization/effective chamber.
It chooses one \(A_2\)-root orbit and two \(81\)-element mixed-root orbits.
Consequently the displayed data determine neither

\[
d_a=(u_a\!\cdot C_1,\ldots,u_a\!\cdot C_6)
\]

for three named representatives nor

\[
h^0(E_a)+h^0(E_a^{-1}).
\]

There is also a stronger compatibility obstruction.  Under a literal
single-K3 geometric reading, the condition

\[
\Sigma\perp E_8
\]

puts the full connected \(E_8\) root configuration in the null locus.  Its
ADE contraction is an \(E_8\) singularity with link

\[
S^3/2I,
\]

where \(2I\) is the binary icosahedral group.  Since

\[
2I_{\mathrm{ab}}=0,
\]

this link has no primitive \(\mathbb Z_3\) character triple.  It is not the
\(E_6\) link \(S^3/T^*\), for which
\(T^*_{\mathrm{ab}}\cong\mathbb Z_3\).

Therefore the exact \(E_6\)-cone kernel theorem and a literal full-\(E_8\)
contraction cannot be imposed on the same local singularity.

---

## 1. What is actually selected in the manuscript

The sector-family theorem specifies

\[
u_a^2=-2
\]

and the three boundary discriminant classes.  Its existence proof uses:

\[
u_0\in\Phi(A_2),
\]

and, for the two primitive sectors,

\[
u_1\in(\mathbf{27},\mathbf3),
\qquad
u_2\in(\overline{\mathbf{27}},\overline{\mathbf3})
\]

inside

\[
E_8\supset E_6\oplus A_2.
\]

The root inventory verifies the counts

\[
6+72+81+81=240
\]

and the mixed projection norms

\[
\|u_{\rm mixed}^{E_6}\|^2=\frac43,
\qquad
\|u_{\rm mixed}^{A_2}\|^2=\frac23.
\]

These facts select orbits, not representatives.  Weyl equivalence is enough
for the index and boundary-character ledger because those depend only on
norm and discriminant class.  It is not enough for sheaf cohomology, which
depends on a fixed holomorphic marking, integral lift, sign and chamber.

## 2. Orbit-level McKay theorem

Fix an \(E_6\) simple-root basis \(C_1,\ldots,C_6\).  The two minuscule
fundamental weights have squared norm \(4/3\).  Every weight in
\(\mathbf{27}\) is in the Weyl orbit of one minuscule weight, and every
weight in \(\overline{\mathbf{27}}\) is in the orbit of the other.
Therefore:

\[
\begin{aligned}
u_0^{E_6}&=0,\\
w_1u_1^{E_6}&=\varpi_+,\\
w_2u_2^{E_6}&=\varpi_-
\end{aligned}
\qquad
(w_1,w_2\in W(E_6)).
\]

In dominant Dynkin labels this is

\[
0,\quad e_+,\quad e_-.
\]

This abstract argument proves that each orbit contains a McKay-normalized
representative.  By itself it does **not** prove that two independently chosen
Weyl transformations \(w_1,w_2\) arise from one fixed marking of the
exceptional curves.  The explicit calculation below supplies precisely that
existence statement, but still does not identify the source's unspecified
representatives with those dominant lifts.

The correct manuscript-level conclusion is:

> The sector orbits admit representatives satisfying the local McKay degree
> condition.  Choosing those representatives is additional geometric data.

### 2.1 One explicit simultaneous chamber

Use the standard coordinate model of \(E_8\), take

\[
\alpha=(1,-1,0,0,0,0,0,0),\qquad
\beta=(0,1,-1,0,0,0,0,0)
\]

for \(A_2\), and define \(E_6\) as the roots orthogonal to
\(\alpha,\beta\).  The regular height

\[
h=(1,3,7,11,19,29,43,61)
\]

selects the following six indecomposable positive \(E_6\) roots:

\[
\begin{aligned}
s_1&=\tfrac12(-1,-1,-1,-1,-1,1,-1,1),\\
s_2&=\tfrac12(-1,-1,-1,1,1,1,1,-1),\\
s_3&=(0,0,0,-1,1,0,0,0),\\
s_4&=(0,0,0,0,0,-1,1,0),\\
s_5&=\tfrac12(1,1,1,1,-1,1,1,-1),\\
s_6&=\tfrac12(1,1,1,1,1,-1,-1,1).
\end{aligned}
\]

Their Gram matrix is

\[
\begin{pmatrix}
2&0&0&-1&-1&-1\\
0&2&0&0&0&-1\\
0&0&2&0&-1&0\\
-1&0&0&2&0&0\\
-1&0&-1&0&2&0\\
-1&-1&0&0&0&2
\end{pmatrix},
\]

so this is one fixed \(E_6\) chamber.  In the same chamber choose

\[
\begin{aligned}
u_0&=\alpha,\\
u_1&=\tfrac12(1,1,-1,-1,1,1,1,1),\\
u_2&=\tfrac12(1,-1,-1,1,1,1,1,1).
\end{aligned}
\]

Direct pairing with \((s_1,\ldots,s_6)\) gives

\[
\bigl(\langle u_0,s_i\rangle\bigr)_i=0,\qquad
\bigl(\langle u_1,s_i\rangle\bigr)_i=e_3,\qquad
\bigl(\langle u_2,s_i\rangle\bigr)_i=e_2.
\]

The inverse Gram matrix has diagonal entry \(4/3\) at nodes \(2\) and
\(3\), so these are the two minuscule nodes.  After the one allowed common
inversion of primitive character labels, this is exactly
\(0,e_+,e_-\).

The calculation is exhaustive: the coordinate model contains \(240\)
\(E_8\) roots and \(72\) roots orthogonal to \(A_2\); each primitive
\(A_2\) class has a unique dominant \(E_6\) label.  The verifier checks these
counts, chamber regularity, the Gram matrix, uniqueness, minuscule norms, and
the simultaneous representatives.  What remains is not another Weyl-orbit
search.  It is the geometric assertion that these chosen lattice vectors are
the actual holomorphic coefficient lines in one partial-\(E_6\) K3 model and
that their effective divisors are rigid.

## 3. Why rigidity is not an orbit invariant

For a holomorphic line \(E\) on a K3 with \(c_1(E)^2=-2\),

\[
h^1(E)=h^0(E)+h^0(E^{-1})-1.
\]

The desired vanishing is equivalent to

\[
h^0(E)+h^0(E^{-1})=1.
\]

Norm and discriminant class do not determine this number.  For example, on
an elliptic K3,

\[
E_n=\mathcal O(C+nF)
\]

can have the same root square \(-2\) while \(h^1(E_n)=n\).
Accordingly, replacing an unspecified mixed root by a Weyl-equivalent
dominant weight is harmless for lattice arithmetic but not automatically
for the global holomorphic line.

To run the orbifold vanishing theorem, the paper must specify:

1. a marked complex K3;
2. an ordered \(E_6\) exceptional configuration;
3. three actual roots \(u_a\);
4. the McKay full-transform normalization;
5. one polarization/effective chamber;
6. the rigid-divisor calculation for those three lines.

## 4. Full-\(E_8\) versus partial-\(E_6\) contraction

Let \(\Sigma\) be the hyperkähler positive three-plane.  Orthogonality of a
root \(r\) to \(\Sigma\) means that \(r\) is a collapsed ADE class.  The
manuscript proves

\[
\Sigma\perp E_8
\quad\Longleftrightarrow\quad
\Sigma\perp E_6\ \text{and}\ \Sigma\perp A_2
\]

inside the selected \(E_8\) block.

Choose a resolution chamber in which the simple roots of this connected
\(E_8\) system are effective.  A nef contraction class vanishing on all
eight simple curves contracts their connected negative-definite
configuration.  By the ADE classification the resulting rational double
point is type \(E_8\), not type \(E_6\).

The boundary groups are different:

\[
\begin{array}{c|c|c}
\text{singularity}&\text{link group}&\text{abelianization}\\ \hline
E_6&T^*&\mathbb Z_3\\
E_8&2I&0.
\end{array}
\]

Hence the cover

\[
S^3/Q_8\longrightarrow S^3/T^*
\]

belongs specifically to the partial \(E_6\) contraction.  It cannot be the
boundary cover of the full \(E_8\) contraction.

This is not repaired by saying that the mixed roots have an \(E_6\)
projection.  The singularity type is determined by the connected null
configuration, not by projecting its roots onto one sublattice.

## 5. Exact alternatives

There are four coherent choices.

### A. Partial \(E_6\) contraction

Use

\[
\Sigma\perp E_6,\qquad \Sigma\not\perp A_2
\]

for the auxiliary cone geometry.  The \(T^*\) link and its
\(\mathbb Z_3\) cover survive.  Colour \(A_2\) must then be realized by a
different, explicitly declared gauge/fibre mechanism rather than by the same
collapsed K3 root block.

### B. Two-geometry correspondence

Keep the \(E_8\) lattice only as the closed index-completion ledger and use a
separate partial \(E_6\) cap for the boundary operator.  Then construct an
explicit correspondence identifying their discriminant classes.  They
cannot be described as one literal contraction.

### C. Full \(E_8\) contraction

Retain \(\Sigma\perp E_8\) geometrically.  Then replace the local cone,
boundary group, eta ledger and family-cover argument by their \(E_8\)
counterparts.  The present \(\mathbb Z_3\) cover mechanism is lost.

### D. Physical-cover architecture

Take the physical generation coefficient from the canonical cover of the
homogeneous physical \(S^3/T^*\) branch, under
\(P_{\rm GNS}^{\rm cov}\), and use the K3/APS system only as an external
compatibility ledger.  The unresolved auxiliary root chamber then does not
carry the physical family count.

## 6. Reassessment

The finite root enumeration succeeds: a single fixed chamber with simultaneous
\(0,e_+,e_-\) representatives exists.  The manuscript-level theorem still
fails to close because the source has not selected those representatives as
global holomorphic lines, has not proved rigid effectivity in a partial-\(E_6\)
model, and its strongest literal period condition changes the singularity
from \(E_6\) to \(E_8\).

The sharp result is:

\[
\boxed{
\begin{gathered}
\text{sector orbits}\Longrightarrow
\text{the correct local McKay classes};\\
\text{one fixed chamber contains a simultaneous }(0,e_+,e_-)
\text{ triple};\\
\text{named rigid full transforms}\Longleftarrow
\text{an additional geometric selection and rigidity proof};\\
\text{one literal full-\(E_8\) contraction}
\Longrightarrow
\text{no }T^*\text{ link and no }\mathbb Z_3\text{ cover}.
\end{gathered}}
\]

For the current standalone-paper strategy, Alternative D is the cleanest
mainline.  If the APS kernels are to remain load-bearing, Alternative A or B
must be chosen explicitly before the cone-transmission theorem can be called
a theorem about the manuscript's geometry.
