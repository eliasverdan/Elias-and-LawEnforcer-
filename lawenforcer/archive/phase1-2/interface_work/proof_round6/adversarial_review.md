# Adversarial review of the round-six descent and kernel theorems

## Overall verdict

The finite-cover construction is mathematically sound at the level of:

\[
E_p,\qquad
\mathcal E_p=\Gamma(p_*\mathbf1),\qquad
C(\widetilde M)\rtimes\mathbb Z_3
\sim_{\rm Morita}C(M),
\]

and the amplification and fixed-character countermodels correctly show that
the present physical hypotheses do not select one copy.

Three corrections are required in `cover_descent_theorem.md`:

1. the classification \(H\simeq\mathcal E_p\otimes F\) requires a
   centre-preserving \(C(M)\)-linear action, not an arbitrary unital left
   crossed-product action;
2. minimal pointed GNS removes the residual line ambiguity only in its
   **deck-covariant** form, with the canonical deck unitary fixing the cyclic
   vector;
3. the regular representation is a canonical isomorphism **class**, not an
   object with a unique equivariant isomorphism.

The most serious issue is in
`descent_kernel_integration.md`, Theorem 7.1.  The Dolbeault calculation uses
the Kähler Chern Dirac operator, while the transmission/APS comparison assumes
an exact product collar.  An exact product Kähler collar with round
\(S^3/T^*\) is not automatic and is in fact strongly obstructed: on a
Riemannian product \(I\times M\), \(\partial_t\) is parallel, so a parallel
Kähler complex structure would make \(J\partial_t\) a nonzero parallel
tangent vector on \(M\); the round spherical space form has none.  The
transmission theorem can be repaired by using the unmodified Kähler operator
and its genuine Calderón spaces, or by productizing and separately proving
that no kernel crosses zero.  It cannot presently combine exact Dolbeault
cohomology and the stated exact product APS operator without that bridge.

The generic-transversality and elliptic-K3 countermodel arguments in
`actual_kernel_theorem.md` are essentially valid, subject to the detailed
qualifications below.  The exact-cone route remains conditional and also
needs a metric/tangential-operator seam calculation.

---

## Findings by claim

### 1. Haar expectation

**Status: no issue.**

For the finite free transitive cover,

\[
E_p(f)(x)=\frac13\sum_{p(y)=x}f(y)
\]

is indeed the unique unital positive \(C(M)\)-bimodule expectation invariant
under the deck action.  Faithfulness follows fibrewise.  The Watatani index
is \(3\,1\).

The statement should remain restricted to the chosen cover algebra.  It does
not select a physical representation of that algebra; the draft already says
this.

### 2. Hilbert-module GNS uniqueness

**Status: correct after one precision correction.**

The Paschke/Hilbert-module GNS construction gives a minimal pointed
\(\widetilde A\)--\(A\) correspondence

\[
(\mathcal E_p,\pi_p,\Omega_p),\qquad \Omega_p=[1],
\]

unique up to a pointed \(\widetilde A\)--\(A\) unitary.  Amplifications are
not minimal relative to that cyclic vector, so minimal GNS excludes
\(\mathcal E_p\otimes\mathbb C^m\), \(m>1\).

However, ordinary pointed GNS uniqueness does not by itself distinguish all
Picard twists together with their possible deck linearizations.  On this
cover, \(p^*\ell_b\) is trivial, so
\(\mathcal E_p\otimes\ell_b\) can be isomorphic to \(\mathcal E_p\) as a
\(\widetilde A\)--\(A\) correspondence after choosing an upstairs
trivialization, while carrying a twisted deck implementation.

**Required correction:** formulate the closing premise as **minimal
deck-covariant pointed GNS**:

\[
U_g\Omega_p=\Omega_p,\qquad
U_g\pi_p(f)U_g^{-1}=\pi_p(g\!\cdot\! f).
\]

Uniqueness must be required to intertwine these \(U_g\).  This fixes the
canonical deck implementation and removes the nontrivial line twist.  An
equivalent correction is to include the canonical crossed-product
\(B\)-action as part of the pointed data.

### 3. “Unique equivariant isomorphism” for the regular fibre

**Status: wording is false.**

The fibre is canonically in the regular isomorphism class, but a regular
representation has many equivariant automorphisms: its unitary commutant is
the unitary group of \(\mathbb C[\mathbb Z_3]\), equivalently three Fourier
phases.

**Required correction:** replace “up to the unique equivariant isomorphism”
by “canonically in the regular isomorphism class.”  This agrees with the
later phase discussion.

### 4. Global isomorphism
\(C(\widetilde M)\rtimes G\simeq\operatorname{End}_{C(M)}(\mathcal E_p)\)

**Status: no issue for the stated finite free cover.**

For a finite free action,

\[
C(\widetilde M)\rtimes G
\cong\mathbb K_{C(M)}(\mathcal E_p).
\]

Since \(\mathcal E_p\) is finite projective,

\[
\mathbb K_{C(M)}(\mathcal E_p)
=\mathbb L_{C(M)}(\mathcal E_p)
=\operatorname{End}_{C(M)}(\mathcal E_p).
\]

Full and reduced crossed products coincide because \(G\) is finite.  The
normalization \(1/3\) in the inner product only rescales local frames and
does not change this isomorphism.

For a smooth theorem, one should say separately that the same statement
holds for the appropriate smooth finite-projective endomorphism algebra; the
\(C^*\)-statement alone does not automatically identify Fréchet completions.

### 5. Classification \(H\simeq\mathcal E_p\otimes F\)

**Status: hidden hypothesis required.**

The bundle-Azumaya theorem is correct if \(H\to M\) carries a
**fibrewise/centre-preserving** representation of

\[
\mathcal B=\underline{\operatorname{End}}(p_*\mathbf1).
\]

Equivalently, the representation must satisfy

\[
\rho(fb)=M_f\rho(b),
\qquad f\in C(M)=Z(B),
\]

where \(M_f\) is multiplication by \(f\) on \(H\).

The phrase “equivalently, a finite-projective right \(A\)-module with a
unital left \(B\)-action” is too broad.  A unital representation of the
centre may act through a different base map \(q:M\to M\); then \(B_x\) does
not act on \(H_x\), and the displayed fibrewise proof does not apply.

**Required correction:** add centre compatibility explicitly.  Under it,

\[
F=\underline{\operatorname{Hom}}_{\mathcal B}(\mathcal E_p,H),
\qquad
H\simeq\mathcal E_p\otimes F,
\]

and the commutant formula are correct.

### 6. “Imprimitivity iff \(F\) is a line”

**Status: no issue after Finding 5.**

For

\[
H=\mathcal E_p\otimes F
\]

with the canonical centre-preserving left \(B\)-action,

\[
B\longrightarrow\mathbb K_A(H)
\]

is onto exactly when \(\operatorname{rank}F=1\).  A Hermitian line is an
\(A\)--\(A\) imprimitivity module, so it preserves the Morita equivalence.
For rank \(m>1\), the left algebra acts as
\(M_3\otimes1_m\subsetneq M_{3m}\).

This selects rank three but leaves a Picard twist.  It is therefore weaker
than canonical pointed descent.

### 7. Flat line twists

**Status: distinction required.**

The formula

\[
(p_*\mathbf1)\otimes\ell_b
\cong\bigoplus_a\ell_{a+b}
\]

does show that a flat character twist has the same regular deck
representation/local-system isomorphism class after relabelling.

It does **not** generally give an isomorphism of the fixed
\(B\)--\(A\) imprimitivity bimodules.  A \(B\)-linear isomorphism

\[
\mathcal E_p\otimes L\longrightarrow\mathcal E_p
\]

would trivialize the corresponding Picard line.  Thus the twist is absorbed
as a \(G\)-representation, but not necessarily as a pointed or
crossed-product correspondence.

**Required correction:** specify the category in every “absorbed” or
“equivariantly isomorphic” statement.

### 8. Pushforward and boundary Dirac decomposition

**Status: no issue under the stated lift assumptions.**

The projection formula

\[
p_*(p^*V)\cong V\otimes p_*\mathbf1
\]

is canonical.  Likewise

\[
p_*B_{\widetilde M}
\cong\bigoplus_aB_{M,\ell_a}
\]

holds provided the spin structure on \(\widetilde M\) is the pullback of the
one on \(M\), the metric is lifted, and all coefficient connections are the
induced flat connections.  These assumptions should remain explicit because
\(S^3/Q_8\) has more than one spin structure.

### 9. Real grading

**Status: coefficient statement correct; total formula incomplete.**

Complex conjugation on \(p_*\mathbf1\) satisfies

\[
J_p^2=1,\qquad J_p\ell_a=\ell_{-a},
\]

so the external family coefficient is an even KO-zero factor.

The displayed map

\[
J_{\partial,p}(v\otimes\xi)
=j_{16}(v)\otimes J_p\xi
\]

only describes its action from the particle summand to the CPT summand.  It
does not define the return map or verify \(J^2\), \(JD=\pm DJ\), and
\(J\gamma=\pm\gamma J\).

**Required correction:** define the blockwise action on both summands, or
write

\[
J_{\rm total}=J_{\rm one\ family}\otimes J_p
\]

on the already CPT-complete one-family carrier and cite its verified KO
signs.  Bare \(V_{16}\) is not itself a real Pati--Salam representation.

### 10. One-copy no-go and countermodels

**Status: no issue.**

The regular amplifications

\[
\mathcal E_p\otimes\mathbb C^m
\]

are exact countermodels to one-copy selection.  The particle line
\(\ell_1\) with CPT partner \(\ell_2\) correctly shows that faithful deck
action plus physical CPT does not force a regular particle coefficient.
Three fixed-character modes correctly carry \(3\chi_v\), not the regular
character.

The conclusion should remain:

\[
\text{the cover constructs the canonical candidate, but physical minimal
GNS descent is an additional principle.}
\]

### 11. Calderón trace/Poisson maps

**Status: no issue for a fixed operator.**

For a fixed elliptic Dirac operator and fixed APS domain,

\[
\tau_a:\ker D^+_{W,a,\rm APS}
\stackrel{\sim}{\longrightarrow}
\operatorname{ran}\mathfrak C_a\cap L^+_{\rm APS,a}
\]

is injective by boundary unique continuation and onto by definition of the
Calderón range.  Its inverse is the Poisson solution operator.

The map depends on the full bulk operator, not only on \(\ell_a\).  The
draft correctly says this.

### 12. Relative regular-kernel identification

**Status: correct only as an isomorphism class; one integrated formula is
under-typed.**

If every scalar block has index one and zero cokernel, each \(K_a\) is a
one-dimensional boundary-transported \(\chi_a\)-space.  Hence, at one fixed
background,

\[
\bigoplus_aK_a\cong K_{\rm reg}
\]

as a \(G\)-representation, noncanonically up to three phases and generator
inversion.

`cover_descent_theorem.md` states this correctly and records Berry-line
ambiguities.  In `descent_kernel_integration.md`, Theorem 9.1 instead writes

\[
\bigoplus_a\mathcal P_a:
\bigoplus_a\Lambda_a^{\rm APS}
\longrightarrow
\chi_0\oplus\chi_1\oplus\chi_2.
\]

But \(\mathcal P_a\) lands in \(K_a\), not literally in
\(\mathbb C_{\chi_a}\).

**Required correction:** write the target first as
\(\bigoplus_aK_a\), then compose with explicitly chosen unitary
identifications

\[
\iota_a:K_a\stackrel{\sim}{\longrightarrow}\mathbb C_{\chi_a}.
\]

\(P_{\rm cov}\) supplies the Haar metric and the regular boundary module; it
does not canonically choose these phases or identify separate Poisson kernel
lines across a parameter space.

### 13. Global kernel lines

**Status: correctly flagged in `cover_descent_theorem.md`; must also qualify
the integrated theorem.**

Over a parameter space \(T\), fibrewise cokernel vanishing gives line bundles
\(\mathscr K_a\to T\), not canonical trivial lines.  They can have Berry
holonomy.  Reality gives

\[
\mathscr K_{-a}\cong\overline{\mathscr K_a}
\]

only if the parameter family itself carries the required conjugation
identification.  It does not trivialize the neutral line or produce one
common multiplicity line.

A global formula

\[
\bigoplus_a\mathscr K_a\cong K_{\rm reg}\otimes F
\]

needs a coherent character-translation theorem.  Fibrewise rank three is
not enough.

### 14. No cover over \(W\)

**Status: no issue.**

For the principal \(\mathbb Z_3\)-cover class
\([p]\in H^1(M;\mathbb Z_3)\), extension over \(W\) is equivalent to

\[
\delta[p]=0\in H^2(W,M;\mathbb Z_3).
\]

The established no-extension theorem therefore implies \(\delta[p]\ne0\).
The external direct sum of three APS operators is not a Fourier decomposition
of one operator on a cover of \(W\).

### 15. Rigid-root \(h^1=0\)

**Status: arithmetic correct, existence conditional.**

Given the explicit hypotheses

\[
h^0(E)=1,\qquad h^0(E^{-1})=0,\qquad c_1(E)^2=-2,
\]

K3 Riemann--Roch and Serre duality give

\[
\chi(E)=1,\qquad h^1(E)=0.
\]

The inverse-effective orientation gives the same conclusion.  There is no
error in this calculation.

What is not proved is that the three selected v94 root classes are represented
by the required rigid effective/anti-effective lines in one smooth chamber,
with the audited boundary restrictions.  The collapsed period wall does not
supply this automatically.

### 16. Kähler/product incompatibility in the rigid-root transmission theorem

**Status: major hidden assumption.**

`descent_kernel_integration.md` simultaneously assumes:

1. a smooth Kähler K3 and its Chern/Dolbeault Dirac operator;
2. an exact product metric and connection near the cut \(M\);
3. the round \(S^3/T^*\) tangential problem used by the APS ledger.

These are not automatically compatible.  Exact productization generally
destroys the Kähler metric used to identify the Dirac kernel with
\(H^{0,*}(E)\).  Conversely an exact product Kähler collar would force a
parallel tangent vector \(J\partial_t\) on \(M\), incompatible with the round
spherical space form.

**Required correction:** choose one of two valid formulations:

- retain the Kähler Chern Dirac operator, use its genuine nonproduct
  Calderón spaces, and formulate the exact transmission theorem without
  claiming it is the current product APS operator; or
- productize the metric/connection and prove by a quantitative no-crossing
  argument that the closed kernel and cokernel remain \((1,0)\).

Without this bridge, Theorem 7.1 is not a theorem about one simultaneously
specified operator.

### 17. Transmission kernel and cokernel gluing

**Status: standard once Finding 16 is repaired, but one identity should be
stated as a hypothesis or cited theorem.**

For the same closed Dirac operator cut into \(W\) and \(P\), imposing the
cap Cauchy-data space on \(W\) does identify the positive transmission kernel
with the closed positive kernel.  The cokernel statement also holds when the
Green-form annihilator satisfies

\[
(J\Lambda^+_{P})^{\perp_{\rm Green}}
=J\Lambda^-_{P}.
\]

The draft asserts this in prose.  Because orientation and Clifford-normal
signs are load-bearing here, it should state the identity explicitly and
cite the Calderón adjoint relation.  Transmission ellipticity/Fredholmness
should also be stated.

The theorem remains a theorem for a cap-dependent nonlocal boundary
condition, not for the current spectral APS condition.  Section 7.3 correctly
acknowledges this.

### 18. External \(V_{16}\) versus honest twist

**Status: distinction is correctly made.**

For the genuine spectator operator

\[
D^+_{W,a}\otimes1_{V_{16}},
\]

kernel and cokernel factorization are exact.  For
\(D^+_{W,a}\otimes E_{16}^W\), they are not, and the audited Chern character
and indices must be used.  A negative index makes cokernel vanishing
impossible.

The only required scope guard is that “spectator” means an actually trivial
bundle and connection over \(W\), including the boundary operator.  If the
physical Wilson/cocharacter connection is retained, the spectator theorem
does not apply.  The integrated draft already treats the physical
identification as a separate assumption.

### 19. Exact actual-kernel equivalence theorem

**Status: no issue, with standard domain conventions.**

For the closed APS realization \(A^+\),

\[
\operatorname{coker}A^+=0
\iff
\ker A^*=0
\iff
\lambda_1(AA^*)>0
\iff
\|A^*\phi\|^2\ge\varepsilon\|\phi\|^2
\]

and the Calderón-intersection formulation are correct.  The domain of
\(AA^*\) must be understood as

\[
\{\phi\in\operatorname{Dom}A^*:A^*\phi\in\operatorname{Dom}A\}.
\]

This is a clarification, not a substantive defect.

### 20. Sard--Smale Proposition 9.1

**Status: plausible and essentially correct, but not yet a complete
standalone proof.**

The pointwise fact used in the proof is valid in four dimensions: for a
nonzero negative Weyl spinor \(\phi\),

\[
T_x^*W\longrightarrow S_x^+,\qquad
\alpha\longmapsto c(i\alpha)\phi
\]

is a real-linear isomorphism.  Together with unique continuation, this gives
universal transversality.  The adjoint operator has complex index \(-1\);
after restricting \(\phi\) to the unit sphere, the vertical real index is
negative, so generic fibres are empty.

**Required additions:**

1. specify Sobolev exponents making the connection space separable and the
   universal section \(C^r\);
2. state that the boundary connection is fixed on a collar, so the APS domain
   is a fixed Banach domain;
3. justify elliptic regularity and unique continuation for the APS solutions;
4. correct the displayed linearization by inserting the missing plus sign;
5. distinguish independent parameters from a shared physical family.

For independently variable sector connections, the simultaneous residual set
is a **product**

\[
\prod_a\mathcal A_a^{\rm surj},
\]

not an intersection of subsets of different affine spaces.  If all three
connections are constrained by one common metric/cocharacter/saddle
parameter, residuality of the three unconstrained problems does not imply
that the constrained diagonal family intersects the regular set.

The proposition therefore proves generic abundance, not selection of the
physical representative; the draft correctly states the latter limitation.

### 21. Elliptic-K3 \(E_n\) counterexample

**Status: valid, with one minor specification.**

For an elliptic K3 with a reducible fibre and a smooth rational fibre
component \(C\),

\[
E_n=\mathcal O_X(C+nF)
\]

has

\[
c_1(E_n)^2=-2,\qquad
h^0(E_n)=n+1,\qquad
h^0(E_n^{-1})=0,\qquad
h^1(E_n)=n.
\]

Thus its Chern Dirac dimensions are \((n+1,n)\) with index one.  This is a
valid counterexample to “root norm plus index implies surjectivity.”

For complete precision, assume an elliptic fibration with section and no
multiple fibres, so

\[
\mathcal O_X(F)=\pi^*\mathcal O_{\mathbb P^1}(1)
\]

and \(h^0(\mathcal O_X(nF))=n+1\) is immediate.  A square-\(-2\) class in the
even K3 lattice is automatically primitive, so the primitivity claim is not
a problem.

### 22. Finite-rank smoothing countermodel

**Status: no issue.**

For a surjective index-one representative, the construction

\[
T^+=(1-P_f)A_0^+
\]

does produce a same-symbol, same-boundary-domain Fredholm operator with
dimension pair \((2,1)\).  Taking \(f\) compactly supported permits the
finite-rank perturbation to be written with an interior-supported smooth
kernel.  It is correctly presented as a countermodel to a broad
symbol/index implication, not to a theorem about a future pure connection
Dirac operator.

### 23. Exact-cone Calderón claim

**Status: plausible locally, but two important corrections are required.**

For the exact flat cone \(B^4/T^*\), separation of variables and the gap

\[
\operatorname{spec}B_a\cap(-1/2,1/2)=\varnothing
\]

do select one spectral half-space of boundary data.  The orbifold character
lines also extend locally as associated orbifold lines.  These are useful
exact statements.

First, a first-order Dirac operator is not semibounded and does not itself
have a Friedrichs extension.  The canonical terms are the
orbifold-smooth/minimal Dirac domain, or the Friedrichs domain of \(D^2\).

Second, the exact cone metric at \(r=1\),

\[
dr^2+r^2g_M,
\]

is not an exact product collar.  Gluing it directly to the current
product-type \(W\) metric need not produce a smooth global Dirac operator;
the second fundamental/mean-curvature term and the transported tangential
operator must be matched.  Inserting a smoothing collar can destroy the
claim that the cap Calderón projector at the cut is exactly spectral.

**Required correction:** either alter the \(W\) collar to the same conic
normal form and recompute the APS convention, or insert a transition region
and prove its scattering map preserves the desired half-space.  The open
orientation identities

\[
J\Lambda^\pm_{C,a}=L^\pm_{\rm APS/ad,W,a}
\]

must include this zero-order/tangential matching, not only a sign check.

The draft correctly leaves the global orbifold line, Kawasaki index and
\(H^{0,1}_{\rm orb}\) vanishing open.  Therefore the cone route is a
well-defined research route, not a completed cokernel proof.

### 24. Strongest conditional theorems

**Status: logically valid after the corrections above.**

`actual_kernel_theorem.md`, Theorem 11.1, is explicitly conditional on one
of the statements equivalent to adjoint injectivity.  Alternatives (c)--(e)
must incorporate the product/Kähler and cone-seam corrections above.

`descent_kernel_integration.md`, Theorem 9.1, is valid as a conditional
fixed-background theorem after replacing its direct target
\(K_{\rm reg}\) by

\[
\bigoplus_aK_a
\]

and adding chosen phase identifications with \(K_{\rm reg}\).  Its claim of
three **physical** atoms continues to depend entirely on the stated physical
realization assumption.

---

## Required correction checklist

Before citing the round-six package as closed:

1. add centre preservation to Theorem 5.2 of
   `cover_descent_theorem.md`;
2. replace “unique equivariant isomorphism” by “unique regular isomorphism
   class”;
3. strengthen \(P_{\rm GNS}\) to covariant pointed GNS, with
   \(U_g\Omega=\Omega\);
4. distinguish deck/local-system absorption of \(\ell_b\) from
   \(B\)--\(A\) bimodule equivalence;
5. complete the blockwise total real structure or cite the one-family
   real carrier tensor theorem;
6. type the integrated Poisson map as
   \(\oplus\Lambda_a\to\oplus K_a\), then choose
   \(K_a\simeq\chi_a\);
7. do not combine Kähler Dolbeault dimensions with an exact product collar
   without a metric-deformation/no-crossing theorem;
8. state the Green-annihilator identity and Fredholmness for the transmission
   boundary condition;
9. complete the Sobolev/Fredholm setup for Proposition 9.1 and replace the
   three-sector “intersection” by a product unless a common parameter space
   is constructed;
10. replace “Friedrichs Dirac” terminology and solve the cone/product collar
    seam before using the exact-cone half-space for the present APS operator.

With these corrections, the strongest honest conclusion remains:

\[
\boxed{
\begin{gathered}
\text{the cover canonically constructs one minimal regular descent object;}\\
\text{its physical selection is an explicit covariant-GNS premise;}\\
\text{actual relative kernel lines require a separate adjoint-vanishing or
transmission theorem;}\\
\text{no theorem in the package constructs one covered operator on \(W\).}
\end{gathered}}
\]
