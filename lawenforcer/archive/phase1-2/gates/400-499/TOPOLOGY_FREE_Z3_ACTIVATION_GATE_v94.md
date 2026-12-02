# Topology-free \(\mathbb Z_3\) activation gate

## Outcome

The \(Y^{14}\) representation data do determine the relevant **rank-one
orbit type**, and every nonzero point of that orbit has an
\(SU(3)\) stabilizer factor whose centre is

\[
\mu _3=\{1,\omega,\omega^2\}\cong\mathbb Z_3.
\]

This is a topology-free derivation: it uses neither an \(S^3\) quotient nor
a Wilson line, ADE/K3 data, a primitive-root input, or an observed Standard
Model output.  Different rank-one representatives give conjugate embeddings,
so the abstract \(\mathbb Z_3\) is independent of the representative.

What is **not** determined is whether that orbit is populated.  The exact
renormalizable invariant-potential classification gives the sharp result:

* on the full carrier \(\bar4\otimes2\), a nonzero rank-one minimum requires
  two independent sign choices, one for radial activation and one for
  rank-one purity;
* after restriction to the intrinsic closed (Segre) orbit cone, purity is
  kinematic and activation reduces to exactly one sign choice;
* the committed strict-matching \(Y^{14}\) action selects the zero profile,
  and its complete computed one-loop supertrace does not reverse that
  conclusion; the noncommitted spectral-moment branch condenses into rank
  two instead.

Thus the algebraic \(\mathbb Z_3\) is derived, but its physical activation is
not.  On the intrinsic carrier the remaining algebraically relevant datum is
precisely the binary decision “zero versus nonzero.”  A continuous radial
scale accompanies the nonzero phase, but it does not change the recovered
abstract algebra or its \(\mu_3\) centre.

## 1. Source boundary

The derivation admits only:

1. the \(Y^{14}\) Cartan--spin identification
   \(\mathcal R=(\bar4,1,2)\);
2. the compact action of \(SU(4)\times SU(2)_R\);
3. locality and a real renormalizable scalar potential;
4. the already certified finite first-order equalizer, used only after a
   nonzero rank-one support exists.

No topology, Wilson holonomy, orbifold parity, deck group, \(S_3\), binary
polyhedral group, ALE/K3 geometry, or low-energy output enters the proof.

Two logically different statements must also be kept separate:

\[
k^R\ne0\quad\text{(finite Majorana seed)},
\qquad
\langle\Delta\rangle\ne0\quad\text{(breaking vacuum)}.
\]

The committed dynamical workplan starts with \(k^R\) (or \(M_R\)) in the
finite Dirac operator.  Inner fluctuations preserve that generation tensor;
they do not manufacture it from zero.  The invariant-potential theorem below
addresses the second question, conditional on the presence of the
\(\Delta\) channel.  For the transferred composite
\(H=(k^R)^*\Delta\Delta\), the effective breaking map is nonzero only when
both statements hold.

Write a field in \(\mathcal R\) as a complex \(4\times2\) matrix
\(\Delta\) and put

\[
X=\Delta^\dagger\Delta,\qquad
r=\operatorname{tr}X,\qquad
q=(\operatorname{tr}X)^2-\operatorname{tr}(X^2).
\]

If \(x,y\geq0\) are the two squared singular values of \(\Delta\), then

\[
r=x+y,\qquad q=2xy.
\]

## 2. Complete invariant theorem through degree four

### Theorem 2.1

Up to an additive constant, every real
\(SU(4)\times SU(2)_R\)-invariant polynomial on
\(\bar4\otimes2\) of field degree at most four is

\[
\boxed{V(\Delta)=m^2r+\lambda r^2+\kappa q.}
\]

There is no invariant linear or cubic term, the quadratic invariant \(r\) is
unique, and \(r^2,q\) span the quartic invariants.

### Proof

The carrier is irreducible and nontrivial, so it has no invariant covector;
Schur's lemma makes its Hermitian norm the unique quadratic invariant.  The
centres of \(SU(4)\) and \(SU(2)\) exclude odd-degree scalar monomials.

Balanced quartics contain two contractions.  They may be taken as

\[
(\operatorname{tr}X)^2,\qquad \operatorname{tr}(X^2),
\]

or equivalently as \(r^2\) and
\(q=r^2-\operatorname{tr}(X^2)\).

The only remaining degree-four possibility would be a holomorphic epsilon
contraction.  It vanishes identically.  In matrix language the four
\(SU(4)\) slots can contain only the two columns \(u,v\) of \(\Delta\), so
their alternating product is proportional to

\[
u\wedge v\wedge u\wedge v=0.
\]

Equivalently, the Cauchy decomposition of
\(\operatorname{Sym}^4(\bar4\otimes2)\) contains only partitions with at
most two rows, whereas an \(SU(4)\) determinant singlet requires four rows.
The antiholomorphic case is its conjugate.  This exhausts all field degrees
through four. \(\square\)

## 3. Exact orbit-minimum classification

For fixed \(r\), positivity of \(X\) gives

\[
0\leq q=2xy\leq \frac{r^2}{2}.
\]

The two endpoints have an invariant meaning:

\[
q=0\ (r>0)\Longleftrightarrow\operatorname{rank}\Delta=1,
\qquad
q=\frac{r^2}{2}\Longleftrightarrow x=y=\frac r2.
\]

The quartic part is coercive precisely in the strict domain

\[
\boxed{\lambda>0,\qquad \lambda+\frac\kappa2>0.}
\]

At fixed \(r\), minimization is immediate:

\[
\begin{array}{c|c|c}
\text{coefficient}&\text{minimizing orbit}&\text{effective quartic}\cr
\hline
\kappa>0&q=0\text{ (rank one)}&\lambda r^2\cr
\kappa=0&\text{all ranks degenerate}&\lambda r^2\cr
\kappa<0&q=r^2/2\text{ (equal rank two)}&(\lambda+\kappa/2)r^2.
\end{array}
\]

The radial minimum is therefore:

\[
\begin{array}{c|c}
m^2\geq0&r_*=0,\cr
m^2<0,\ \kappa\geq0&r_*=-m^2/(2\lambda),\cr
m^2<0,\ \kappa<0&r_*=-m^2/[2(\lambda+\kappa/2)].
\end{array}
\]

Consequently, on the unrestricted field space a strict nonzero rank-one
vacuum requires

\[
\boxed{m^2<0\quad\text{and}\quad\kappa>0.}
\]

Symmetry and boundedness force neither sign.

For \(m^2<0\), \(\kappa>0\), the sufficiency and global strictness normal to
the orbit are displayed by the exact completion

\[
V-V_{\min}=\lambda(r-r_*)^2+\kappa q,
\qquad r_*=-\frac{m^2}{2\lambda}.
\]

Conversely, if \(\kappa<0\), then

\[
V-V_{\min}
=\left(\lambda+\frac\kappa2\right)(r-r_*)^2
+\kappa\left(q-\frac{r^2}{2}\right),
\]

whose second term is nonnegative and vanishes precisely on the equal-rank-two
orbit.  These completions make the necessity of the two signs explicit.

The purity invariant has a useful positive-norm form.  If \(u,v\) are the
two columns of \(\Delta\), then in the normalization of this gate

\[
q=2\|u\wedge v\|^2
=2\sum_{I<J}|\Delta_{I1}\Delta_{J2}-\Delta_{J1}\Delta_{I2}|^2.
\]

Accordingly, a genuinely derived positive norm in the
\((6,1)\cong(\Lambda^24,\Lambda^22)\) channel would structurally force
\(\kappa>0\).  The present finite calculus contains no such independent
channel.  This identifies a concrete topology-free repair target without
pretending that it is already present.

## 4. Three exact counterexamples

The failure of a symmetry-only activation theorem is constructive.  The
following potentials obey the same group symmetry and are all coercive:

\[
\begin{aligned}
V_0&=+r+r^2+q,\\
V_1&=-r+r^2+q,\\
V_2&=-r+r^2-q.
\end{aligned}
\]

Their global minima are respectively

\[
\begin{array}{c|c|c}
V_0&r=0&V_{\min}=0,\cr
V_1&r=1/2,\ q=0\text{ (rank one)}&V_{\min}=-1/4,\cr
V_2&r=1,\ x=y=1/2\text{ (rank two)}&V_{\min}=-1/2.
\end{array}
\]

Thus representation theory, compact symmetry and coercivity admit the
unbroken, rank-one and rank-two phases.  Any rule that selects one of them
must supply information beyond those hypotheses.

## 5. Why the intrinsic orbit reduces the obstruction to one bit

The projectivized decomposable locus

\[
\mathbb P\mathcal C_1
=\mathbb{CP}^3\times\mathbb{CP}^1
\subset\mathbb P(\bar4\otimes2)
\]

is the unique closed orbit of the complexified group.  This is an intrinsic
orbit-type statement: no representative line is named.  On its affine cone
\(\mathcal C_1\), one has \(q\equiv0\), so the complete renormalizable
potential collapses to

\[
V_{\mathcal C_1}(r)=m^2r+\lambda r^2,
\qquad \lambda>0.
\]

Projectivization is essential here: it has already deleted \(\Delta=0\).
In the affine carrier the origin is itself a closed orbit and lies in the
closure of every nonzero rank-one orbit.  For example, on the dual
\(\bar4\) convention the one-parameter subgroup
\(\operatorname{diag}(t^{-3},t,t,t)\in SL_4(\mathbb C)\) sends the first
dual-basis rank-one tensor to \(t^3\) times itself.  It tends to zero as
\(t\to0\).  Likewise, “maximal surviving factorwise algebra” selects rank
one only after comparing the nonzero ranks: the zero field preserves the
entire Pati--Salam algebra.  Neither projective closedness nor the
maximal-survival criterion can therefore prove activation.

Hence

\[
\boxed{
m^2\geq0\Longrightarrow\Delta=0,
\qquad
m^2<0\Longrightarrow r_*=-\frac{m^2}{2\lambda}>0.}
\]

The rank-one condition is no longer an adjustable dynamical choice; it is
the definition of the intrinsic carrier.  For purposes of algebra recovery,
the only remaining choice is the sign bit

\[
\mathsf a=\mathbf1_{\{m^2<0\}}.
\]

The allowed local counterterm \(\delta m^2r\) preserves every admitted
topology-free symmetry and can flip \(\mathsf a\).  Therefore neither the
symmetry nor a loop contribution by itself gives a regulator-independent
sign theorem.  A Ward identity, a microscopic matching condition, or another
new dynamical principle would be needed to fix it.

This statement is deliberately scoped.  It is a no-go for derivation from
the admitted \(Y^{14}\) representation, symmetry and local-potential data;
it is not a claim that no enlarged microscopic theory could ever calculate
the sign.

## 6. Topology-free extraction of \(\mathbb Z_3\)

Assume \(\mathsf a=1\).  Choose a representative only to display the
conjugacy class,

\[
\Delta_*=w\,e_4e_1^{\mathsf T},\qquad w\ne0,
\qquad
P_\ell=\operatorname{diag}(0,0,0,1).
\]

The colour-side commutant is

\[
\operatorname{Cent}_{M_4(\mathbb C)}(P_\ell)
=M_3(\mathbb C)\oplus\mathbb C.
\]

Its compact derived factor is \(SU(3)\).  If
\(\omega=e^{2\pi i/3}\), then

\[
z=\operatorname{diag}(\omega,\omega,\omega,1)\in SU(4),
\qquad z^3=I,
\]

and \(z\ne I\).  It commutes with the entire upper \(SU(3)\) block and
generates its centre:

\[
Z(SU(3))=\langle z\rangle=\mu_3\cong\mathbb Z_3.
\]

For another rank-one line, both \(P_\ell\) and \(z\) are conjugated by an
element of \(SU(4)\).  Therefore the embedding is defined only up to
conjugacy, while its abstract group and order are intrinsic.

The right partial support similarly reduces
\(\mathbb H_R\) to \(\mathbb C_R\).  Once the Majorana coefficient is
nonzero, the finite first-order equalizer identifies the two complex
characters and gives

\[
\mathcal A_{\rm SM}
\cong\mathbb C\oplus\mathbb H\oplus M_3(\mathbb C).
\]

Thus \(SU(3)\) and its \(\mathbb Z_3\) centre arise before any \(S^3\) or
Wilson construction.  If \(\mathsf a=0\), the same object exists as the
stabilizer of the intrinsic candidate orbit, but no vacuum projector has
physically instantiated it.

## 7. Adjudication against the committed \(Y^{14}\) dynamics

The elementary renormalizable classification above is not being mistaken for
the transferred composite polynomial.  With ordinary field dimension one,
the crossed composite invariants
\(\operatorname{tr}(H^\dagger H)\) and
\(\operatorname{tr}[(H^\dagger H)^2]\) are respectively quartic and octic
in \(\Delta\).  They must be adjudicated directly.

That direct adjudication resolves the abstract fork negatively in every
current branch:

1. `Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md` gives an exact
   sum-of-squares lower bound attained at \(\Delta=0\) on the reachable
   one-generation branch.
2. In the isolated charged sector, its equal-singular-value rank-two orbit
   has value \(-2\), below the rank-one value \(-1/2\).
3. The restored nonzero charged stationary profiles have a negative Hessian
   direction and are saddles.
4. The strict-matching Scheme B in
   `DYNAMICAL_SPECTRAL_ACTION_WORKPLAN.md` retains zero as the global vacuum
   after the complete one-loop scalar, vector, Goldstone, ghost, Dirac and
   Majorana supertrace; no Coleman--Weinberg minimum appears.
5. Spectral-moment Scheme A does condense, but the crossed composite
   structurally prefers \(q/r^2=1/2\) in the normalization used here: equal
   rank two.  Its joint minimum breaks colour, remains below the best
   rank-one point at one loop, and Gate 425 independently places its
   condensation scale above the cutoff.
6. `HOM_LINE_ONE_LOOP_EFFECTIVE_POTENTIAL_GATE_v94.md` finds positive direct
   Hom-line curvature at the natural matching scale.  Its hard-cutoff
   activation requires
   \(G_4\Lambda^2>169.048608716095\ldots\), whereas strict microscopic
   matching has \(G_4^{\rm bare}=0\).  The finite mass counterterm remains
   allowed.

So the present non-topological dynamics do not merely fail to prove
activation: their certified minimum is on the inactive side.  Moving to the
active side requires a new matched coefficient or a new principle.  On the
full crossed-composite potential a positive purity deformation must also be
large enough to overcome the existing rank-two preference; its sign alone is
not a sufficient repair.

Two legacy routes are inadmissible in the present logical order.  The old
three-generation slice uses \(\mathbb Z_3/2T\) flavour sectors and Yukawa
hierarchies, and the older boundary activation account attaches flavour
labels to already \(\mathbb Z_3\)-graded flat sectors before importing a
boundary quadratic.  Neither can be used in a derivation ordered as

\[
\text{activation}\longrightarrow SU(3)
\longrightarrow Z(SU(3))\cong\mathbb Z_3.
\]

## 8. Verdict

\[
\boxed{
\begin{array}{l}
\textbf{ALGEBRAIC RESULT:}\quad
\text{rank-one support}\Longrightarrow SU(3)
\Longrightarrow Z(SU(3))=\mu_3\cong\mathbb Z_3,\\[2mm]
\textbf{FULL-CARRIER DYNAMICS:}\quad
\text{activation and rank-one purity require two independent signs},\\[2mm]
\textbf{INTRINSIC-CONE DYNAMICS:}\quad
\text{activation reduces exactly to the one sign }m^2<0,\\[2mm]
\textbf{CURRENT }Y^{14}\textbf{ DYNAMICS:}\quad
\text{strict matching gives }\Delta=0;\ \text{spectral moments give rank two.}
\end{array}}
\]

This closes the annotated alternative: a nonzero rank-one orbit is **not**
derived by the current non-topological dynamics.  What can be proved is that,
conditional on the finite seed and after the independently intrinsic
rank-one orbit restriction, its vacuum activation is exactly a binary
symmetry-breaking datum for algebraic purposes.  The
\(\mathbb Z_3\) itself is then forced by the centre of the derived
\(SU(3)\), not selected for its phenomenological outputs.

This is an internal algebraic \(\mathbb Z_3\).  It does **not** by itself
assert \(\pi_1(\Sigma)=\mathbb Z_3\), select an
\(S^3/\mathbb Z_3\) spatial sector, or supply a Wilson homomorphism.  Those
are logically later realization questions, exactly as required by the
proposed ordering.

The closest still-untested topology-free enlargement is to make the
\((3_R,1_L,10)\oplus(1_R,1_L,6)\) Majorana scalar fundamental rather than
the composite \(\Delta\Delta\).  It admits an ordinary cubic Majorana
vertex, but its complete invariant potential and vacuum orbit have not been
derived.  It would also enlarge the initial finite-Dirac data, so it is an
avenue for a new model, not a hidden consequence of the present carrier.

## Reproducibility

Script `scripts/492_topology_free_majorana_activation.py` checks the
projector and order-three generator, the singular-value invariant bounds,
coercivity and all three exact witness minima, the intrinsic-cone sign fork,
and the frozen committed-action anchors.
