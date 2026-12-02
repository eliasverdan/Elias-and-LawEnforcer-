# Affine-\(E_6\) quiver localization and physical-vertex gate

## Executive result

The genuine Wilson-framed affine-\(E_6\) instanton moduli space exists at
generic stability and has real dimension \(24\), but the present
\(Y^{14}\) data do not define a canonical equivariant localization problem on
it.

The obstruction is sharper than “the integral has not been evaluated.”  The
fixed framing is

\[
 w=(0,0,1,0,3,0,0),
\]

whose three affine-\(E_6\) tip multiplicities are

\[
 (w_2,w_4,w_6)=(1,3,0).
\]

Because these multiplicities are all distinct, the stabilizer of \(w\) in the
arm-permutation group \(S_3\) is trivial.  The cyclic deck translation and
the Galois inversion therefore do not act inside the fixed framed quiver
variety: they carry it to different or conjugate framing data.  They cannot
serve as an internal localization symmetry.

The framing commutant is

\[
 G_W=U(1)\times U(3).
\]

Its basis-free centre is \(U(1)^2\), and the diagonal scalar is gauge-trivial
on ADHM data.  Hence the canonical effective torus is only one relative
\(U(1)\).  A generic maximal torus has effective rank three, but choosing it
amounts to choosing a splitting of the multiplicity-three framing into three
lines and assigning equivariant weights.  No such basis or weights are fixed
by the Wilson representation.

The real FI/stability parameter lies in

\[
 \delta^\perp\subset\mathbb R^7,
 \qquad \delta=(3,2,1,2,1,2,1),
\]

which has dimension six.  The origin is the singular wall, while Gate 316's
non-emptiness theorem assumes generic stability.  The current metric/ALE
ledger does not select a point or chamber in this six-dimensional space.

Therefore a physical localization requires additional data

\[
 \mathfrak L=(\zeta,T,\widetilde{\det D},\mathcal O_{f,A},
 \Gamma_{\rm int},\mathrm{or}),
\]

consisting of a stability chamber, an effective torus and lift, a lifted
determinant/Pfaffian line, the gauge-completed operator insertion, and an
integration cycle/orientation.  None is fixed sufficiently to give the eight
four-species coefficients.

There is also an independent support obstruction.  The single canonical
charged generation field has nonzero projections only on the down and
neutrino arms.  Even a perfectly defined localization of this one insertion
cannot populate \(u,d,e,\nu\) simultaneously.  At least a second independent
source/insertion is necessary.  The equal charged APS phases and conjugate
saddle pairing supply no relative CP phase.

Thus Gate 319 closes as a **localization-readiness no-go plus a conditional
target theorem**:

\[
 \boxed{
 \begin{gathered}
 \text{correct 24D quiver variety: derived and nonempty},\\
 \text{canonical physical localization datum: not derived},\\
 \text{one-source four-species Yukawa completion: impossible},\\
 \text{next input: chamber + lifted gauge-completed insertions + measure}.
 \end{gathered}}
\]

The exact audit is
`scripts/319_affine_e6_quiver_localization_gate.py`.

## 1. Fixed quiver data

Use the affine-\(E_6\) node convention with central node \(0\) and arms

\[
 0-1-2,\qquad0-3-4,\qquad0-5-6.
\]

The Cartan matrix \(C\), null root, framing, first-Chern vector and minimal
dimension vector are

\[
 \begin{aligned}
 \delta&=(3,2,1,2,1,2,1),\\
 w&=(0,0,1,0,3,0,0),\\
 u&=(0,0,4,0,0,0,0),\\
 v&=(6,3,0,5,4,4,2).
 \end{aligned}
\]

They obey

\[
 C\delta=0,\qquad Cv=w-u,\qquad w\cdot\delta=4.
\]

The quaternionic dimension is

\[
 d_{\mathbb H}=w\cdot v-\frac12v^TCv=6,
\]

so the real dimension is \(24\).  Gate 316 constructs a nonvanishing affine
lowering path and hence proves non-emptiness for generic stability.

## 2. Discrete symmetry theorem

### Theorem 2.1

The stabilizer of the fixed framing \(w\) in the automorphism group of the
affine-\(E_6\) diagram is trivial.

#### Proof

Every diagram automorphism fixes the central node and permutes the three
equal-length arms.  Its action on the framing is therefore the permutation
action on the tip triple \((1,3,0)\).  Since the three entries are distinct,
only the identity permutation fixes the triple. \(\square\)

### Consequences

1. The cyclic character translation rotates the three arms and changes the
   framing.
2. Galois inversion fixes the neutral arm and exchanges the charged arms,
   sending

   \[
   (1,3,0)\longmapsto(1,0,3).
   \]

   It relates the instanton and conjugate-instanton moduli problems but is not
   an internal symmetry of either one.
3. Averaging over the arm group is a sum over different boundary conditions,
   not an equivariant integral on one physical moduli space.

This mirrors the generation-sector result: character translation is an
available change of framing, not a gauge symmetry of the pointed problem.

## 3. Continuous framing symmetry

The framing representation contains one neutral line and three identical
charged lines.  Its unitary commutant is

\[
 G_W=U(1)\times U(3),
 \qquad \dim_{\mathbb R}G_W=10.
\]

Its centre is \(U(1)^2\).  If a common scalar \(t\) acts on all framing
spaces, the ADHM transformations

\[
 i\mapsto it^{-1},\qquad j\mapsto tj
\]

are undone by the scalar quiver gauge transformation on \(V\).  The common
scalar therefore acts trivially on the quotient.  The canonical effective
centre has rank one.

A maximal torus of \(U(1)\times U(3)\) has rank four, or effective rank three
after removing the common scalar.  But the three individual \(U(1)\) factors
inside \(U(3)\) require a basis of its defining multiplicity space.  Only the
conjugacy class of such a torus is intrinsic.  Numerical localization weights
or a preferred fixed-point labelling are not.

This does not prove that every chosen relative-\(U(1)\) fixed locus is
positive-dimensional; that requires solving the fixed equations.  It proves
the prior obstruction: the physical data do not yet specify the action whose
fixed locus and Euler classes should be used.

## 4. Stability/chamber data

For the affine quiver the real moment-map parameter must satisfy the null-root
constraint

\[
 \zeta\cdot\delta=0.
\]

Thus its parameter space has dimension six.  Removing an overall positive
scale still leaves five directional parameters before wall identifications.
The point \(\zeta=0\) lies on every root wall and corresponds to the singular
orbifold limit; it is not the generic-stability hypothesis used in the
non-emptiness proof.

The K3/ALE construction supplies a period/Kähler structure in the larger
geometric problem, but no map has been constructed from that period data to a
specific physical \(\zeta\) for this framed instanton functional.  Such a map
could close the chamber part of the gate; until then \(\zeta\) is matching
data.

## 5. What a localization theorem would need

For a torus \(T\) acting on a smooth moduli space, equivariant localization
expresses an integral as contributions from fixed components once an
equivariant cohomology/K-theory class and appropriate compactness or contour
conditions are supplied.  In the present problem the required tuple is:

1. **\(\zeta\):** the physical smooth stability chamber;
2. **\(T\to G_W\):** an effective torus action and numerical weights;
3. **\(\widetilde{\det D}\):** a lift of the relative determinant/Pfaffian line
   to \(T\);
4. **\(\mathcal O_{f,A}\):** the actual gauge-completed insertion, with
   \(f=u,d,e,\nu\) and \(A=1,15\);
5. **\(\Gamma_{\rm int}\):** a compact cycle, contour, or decay theorem making
   the noncompact integral meaningful;
6. **orientation:** a coherent sign/phase convention compatible with the
   conjugate saddle.

Gate 316 fixes the quiver, its dimension, and the common charged APS phase.
It fixes none of items 1--5 completely.  The old \(S^3/\mathbb Z_3\) BPST
orientation volume cannot supply item 5 because the BPST framing is
representation-theoretically impossible and its moduli dimension is wrong.

## 6. Four-species and CP obstruction

With

\[
 t=\sqrt{\frac{39}{334}},
\]

the canonical charged field has projections

\[
 \Pi_0=0,\qquad
 \Pi_1=tS_{01},\qquad
 \Pi_2=tS_{02}.
\]

For the current Wilson residue assignment,

\[
 \Pi_u=0,\qquad \Pi_d=tS_{01},\qquad
 \Pi_e=0,\qquad \Pi_\nu=tS_{02}.
\]

The singlet and adjoint-\(15\) Pati--Salam carriers distinguish quarks from
leptons once coefficients are supplied, but multiplication by those Clebsches
cannot turn a zero generation projection into a nonzero one.  Hence a single
localized source cannot produce all four Yukawa matrices.

The two charged APS phases are equal.  A common phase cancels from
\(YY^\dagger\), and adding the conjugate saddle produces a real sum unless an
additional oriented insertion gives unequal complex weights.  Localization
of the present real/Galois-paired data therefore does not by itself create a
physical CKM/PMNS phase.

## 7. Conditional positive target

If future geometry supplies the localization tuple \(\mathfrak L\) and at
least two independent gauge-completed insertions, define

\[
 y_{f,A}
 =\int_{\Gamma_{\rm int}}
   e^{-S_{\rm rel}}\,\mathcal O_{f,A}\,
   \operatorname{Pf}(D)\,d\mu.
\]

A successful completion must establish:

- finiteness and gauge independence;
- nonzero values in all required species sectors;
- at least two nonproportional species vectors;
- a non-removable relative complex phase;
- a supercritical attractive Majorana/boundary channel if vacuum activation
  is claimed.

The result should then feed Gate 320 as actual matched coefficients, not as a
generic spurion.

## 8. Primary references

- H. Nakajima, “Instantons on ALE spaces for classical groups,”
  <https://arxiv.org/abs/1801.06286>.
- M. F. Atiyah and R. Bott, “The moment map and equivariant cohomology,”
  *Topology* 23 (1984), 1--28,
  <https://www.math.stonybrook.edu/~mmovshev/MAT570Spring2008/BOOKS/atiyahbott_moment.pdf>.
