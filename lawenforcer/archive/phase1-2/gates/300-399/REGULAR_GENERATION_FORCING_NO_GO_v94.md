# Regular-generation forcing in the \(Y^{14}\) metric-bundle programme

## Executive verdict

Three physical generations have **not** been derived from the bare
\(Y^{14}\)/K3/ALE data.

The strongest unconditional multiplicity statement is

\[
  (n_0,n_1,n_2)=(a,b,b),\qquad a,b\in\mathbb N_0,
\]

once the available character conjugation/reality is imposed.  Deck
covariance alone imposes no equality.  Pointed automorphisms add at most the
same relation \(n_1=n_2\).  Faithfulness of the group action, anomaly
cancellation, equivariant-index compatibility, the Pati--Salam
representation, ordinary first order, and zero local gauge cost do not force
\(a=b=1\).  In particular,

\[
  K_{\rm pair}=\chi_1\oplus\chi_2
\]

is a faithful, real, anomaly-safe, zero-gauge-cost counterexample with no
neutral generation.

There is a clean conditional forcing theorem.  If the physical coefficient
object is required to be nonzero, minimal, and invariant under tensoring by a
generator of \(\widehat{\mathbb Z_3}\), then

\[
  K\simeq K\otimes\chi_1
  \quad\Longrightarrow\quad
  (n_0,n_1,n_2)=(m,m,m),
\]

and minimal nonzero rank gives \((1,1,1)\).  The same conclusion follows from
minimal faithfulness as a module over the full algebra
\(C^*(\mathbb Z_3)\simeq\mathbb C^3\), or from a strong object-level McKay
fusion invariance.  None of these stronger premises follows from the pointed
boundary/ALE data: character translation changes the flat line and is not an
automorphism of the pointed tensor category because it does not preserve the
tensor unit.  Thus this is a useful weakening of the named \(A_{\rm reg}\),
not a derivation of it.

The independent map \(G_{\rm ind}\) also remains additional input.  An APS
index class of rank one has no Pati--Salam action and cannot naturally turn
itself into the irreducible fibre module \(\mathbf{16}\).  A product-index
formula gives

\[
  \operatorname{Ind}(D_{\chi}\otimes 1_{\mathbf{16}})
  =[\mathbf{16}]\otimes\operatorname{Ind}(D_\chi)
\]

only after the \(\mathbf{16}\)-coupled operator is supplied.  The present
construction has not produced that operator, a boundary-to-fibre gluing
intertwiner, or the analytic hypotheses which identify its actual kernel
with the virtual index class.

The honest status is therefore

\[
 \boxed{
 \begin{gathered}
 \text{three index-one APS character sectors: derived},\\
 \text{regular simultaneous coefficient module: conditionally forced},\\
 \text{three physical }\mathbf{16}\text{s: not derived; }A_{\rm reg}
 \text{ and }G_{\rm ind}\text{ remain independent input.}
 \end{gathered}}
\]

The exact finite audit is
`scripts/317_regular_generation_forcing_no_go.py`.

## 1. Objects which must remain distinct

Let

\[
 G=T^*/Q_8\cong\mathbb Z_3,
 \qquad \widehat G=\{\chi_0,\chi_1,\chi_2\},
 \qquad \chi_a\chi_b=\chi_{a+b\ ({\rm mod}\ 3)}.
\]

The following six objects are not interchangeable.

1. **Alternative APS problems.**  A choice of flat boundary line
   \(L_{\chi_a}\) defines an APS problem \(D_{\chi_a}\).  Choosing one
   character gives one boundary condition or superselection sector.

2. **A family over a three-point parameter space.**  The collection
   \(\{D_{\chi_a}\}_{a=0}^2\) is a family indexed by the discrete space
   \(\widehat G\).  Its index is a class in
   \(K^0(\widehat G)\cong\mathbb Z^3\), here the rank vector \((1,1,1)\).
   This records three available problems, not their simultaneous physical
   inclusion.

3. **An external sum of index or determinant objects.**  Once the direct
   image along \(\pi:\widehat G\to\{*\}\) is deliberately applied, one has
   the categorical biproduct
   \(\bigoplus_a\operatorname{Ind}D_{\chi_a}\).  For determinant lines the
   determinant of a direct sum is the graded tensor product of the three
   determinant lines.  These constructions are mathematically canonical
   *after the pushforward functor has been selected*.  Index theory does not
   declare this pushforward to be the physical matter functor.

4. **A regular rank-three local system.**  The cover
   \(p:S^3/Q_8\to S^3/T^*\) supplies an available local system
   \(p_*\mathbf1\), and
   \[
     p_*\mathbf1\cong L_{\chi_0}\oplus L_{\chi_1}\oplus L_{\chi_2}.
   \]
   Its fibre has three independent sheet values and deck character
   \((3,0,0)\).  A field in one fixed character line is a different local
   object.

5. **Three physical Pati--Salam atoms.**  The desired matter module is
   \[
     \mathcal H_{\rm matter}
       =V_{16}\otimes K_{\rm reg},
     \qquad
     K_{\rm reg}=\chi_0\oplus\chi_1\oplus\chi_2.
   \]
   This requires both selection of \(K_{\rm reg}\) and a rule coupling every
   selected index carrier to the same \(V_{16}\).

6. **A local algebra versus an external coefficient.**  The local algebra
   \(C^*(G)\simeq\mathbb C^3\) has three central idempotents.  If it is put
   into the fluctuated observable algebra, its unitaries and one-forms have
   physical consequences.  If it is retained only as an external coefficient
   datum and \(\mathcal A_{\rm SM}\) acts by
   \(\pi_{16}(a)\otimes1_K\), it adds no gauge boson.  The two uses of
   \(\mathbb C^3\) must not be conflated.

## 2. Multiplicity classification

Write a finite complex \(G\)-module as

\[
 K(n)=\mathbb C^{n_0}\otimes\chi_0
 \oplus\mathbb C^{n_1}\otimes\chi_1
 \oplus\mathbb C^{n_2}\otimes\chi_2,
 \qquad n_a\in\mathbb N_0.
\]

### Theorem 2.1 (exact consequences of the elementary axioms)

The admissible multiplicity vectors are as follows.

| Axiom | Exact condition on \((n_0,n_1,n_2)\) | Does it force \((1,1,1)\)? |
|---|---|---|
| A complex deck action exists | arbitrary \(\mathbb N_0^3\) | No |
| Antiunitary reality \(J\chi_a=\chi_{-a}\) | \(n_1=n_2\) | No |
| Functoriality under all pointed group automorphisms | \(n_1=n_2\) (the only nontrivial automorphism is inversion) | No |
| Invariance under tensoring by \(\chi_1\) | \(n_0=n_1=n_2\) | Only with minimal nonzero rank |
| Faithful action of the group \(G\) | \(n_1+n_2>0\) | No |
| Faithful group action plus reality | \((a,b,b)\) with \(b\ge1\) | No; the minimum is \((0,1,1)\) |
| Faithful module over \(C^*(G)=\mathbb C^3\) | \(n_0,n_1,n_2\ge1\) | Only with minimal total rank |
| Weak McKay closure of the support plus group faithfulness | \(n_0,n_1,n_2\ge1\) | Only with a separate multiplicity-minimality axiom |
| Strong object-level McKay invariance \(K\simeq\chi_1\otimes K\) | \(n_0=n_1=n_2\) | Only with minimal nonzero rank |
| Standard mod-three linear/cubic anomaly congruences | \(n_1-n_2\equiv0\pmod3\) for identical charged atoms | No |
| Exact conjugate-pair anomaly cancellation | every \((a,b,b)\) | No |
| Real/equivariant-index compatibility | virtual coefficients fixed by inversion; for honest modules \((a,b,b)\) | No |
| Pati--Salam compatibility and external first order | arbitrary \(K\), with reality imposing \(n_1=n_2\) | No |
| Zero additional local gauge cost | arbitrary external coefficient \(K\) | No |

#### Proof

Tensoring by \(\chi_1\) cyclically permutes the isotypic multiplicities:

\[
 (n_0,n_1,n_2)\longmapsto(n_2,n_0,n_1).
\]

Hence \(K\simeq K\otimes\chi_1\) is equivalent to equality of all three
multiplicities.  Inversion fixes \(\chi_0\) and exchanges
\(\chi_1,\chi_2\), so reality and pointed-automorphism invariance give only
\(n_1=n_2\).

A representation of the group \(\mathbb Z_3\) is faithful as soon as one
nontrivial character occurs.  With reality its least nonzero faithful form is
\(\chi_1\oplus\chi_2\).  By contrast, a representation of the semisimple
algebra

\[
 C^*(G)=\mathbb Ce_0\oplus\mathbb Ce_1\oplus\mathbb Ce_2
\]

is faithful only when every central idempotent has nonzero support.  Minimal
total dimension then gives one copy of every character.  These are different
notions of faithfulness.

For weak McKay closure, the support is required to contain the tensor unit
and to be closed under tensor product and dual.  Any faithful support contains
a nontrivial character; that character generates \(\widehat G\), so the
support must contain all three simples.  Closure says nothing about the
positive multiplicities.  Strong object-level invariance is the tensor-shift
condition already treated.

For charges \(0,+1,-1\), the ordinary linear and cubic anomaly sums are both
proportional to \(n_1-n_2\); their mod-three versions impose only the displayed
congruence.  Every real conjugate pair cancels exactly.  Thus anomalies cannot
relate the neutral multiplicity to the charged pair.  The remaining entries
follow because the equivariant representation ring is freely generated by
the three characters and because an external generation factor commutes with
the Pati--Salam/Standard Model algebra. \(\square\)

### Corollary 2.2 (bare-data counterexamples)

The module

\[
 K_{\rm pair}=\chi_1\oplus\chi_2
\]

obeys reality, inversion functoriality, faithful deck action, exact
conjugate-pair anomaly cancellation, real equivariant-index compatibility,
Pati--Salam compatibility, ordinary first order, and zero gauge cost when it
is external.  It violates the desired neutral multiplicity.  If weak fusion
support closure is also demanded, then

\[
 K_{2,1,1}=2\chi_0\oplus\chi_1\oplus\chi_2
\]

obeys it while still failing exact regular multiplicity.  Therefore no subset
of the listed bare axioms which omits transitive tensor invariance or an
equivalent multiplicity-minimal algebra axiom forces \((1,1,1)\).

## 3. Why character twisting is not already an intrinsic symmetry

Let \(\mathcal C_{\rm flat}\) be the groupoid whose objects are the flat lines
\(L_{\chi_a}\) on the pointed boundary and whose morphisms are connection-
preserving line isomorphisms.  The tensor product makes its isomorphism
classes the pointed group \(\widehat G\), with unit \(L_{\chi_0}\).

There are two different operations.

1. A pointed tensor automorphism must preserve the unit and multiplication.
   For \(\mathbb Z_3\), its only possible permutations are the identity and
   inversion \(a\mapsto-a\).  Their orbits are \(\{0\}\) and \(\{1,2\}\).

2. Tensoring every object by \(L_{\chi_1}\) is the translation
   \(a\mapsto a+1\).  It is transitive on the three labels, but it sends the
   tensor unit to \(L_{\chi_1}\).  Indeed
   \[
    (L_a\otimes L_1)\otimes(L_b\otimes L_1)
      =L_{a+b+2},
    \qquad
    (L_a\otimes L_b)\otimes L_1=L_{a+b+1}.
   \]
   Hence translation is not a pointed monoidal automorphism.

Nor is there a natural isomorphism
\(L_{\chi_a}\simeq L_{\chi_{a+1}}\): the lines have different holonomy.
Tensoring by a nontrivial flat line changes the boundary problem rather than
performing a gauge transformation within it.  The same is true for the APS
operators.  The family may be translated as a set of parameters, but a
coherent lift to unitary maps between its kernels or determinant lines is
additional data.

This proves the central naturality obstruction:

> The transitive operation which would equate all three multiplicities is
> available as a change of flat twist, but it is not an automorphism of the
> pointed boundary datum and is not implemented by the current physical
> groupoid.

## 4. The generation functor and the pushforward question

Define the virtual index functor

\[
 \mathfrak I:\mathcal C_{\rm flat}\longrightarrow K^0({\rm pt}),
 \qquad
 \mathfrak I(L_{\chi_a})
 =[\ker D^+_{\chi_a}]-[\ker D^-_{\chi_a}].
\]

The audited APS values say only

\[
 \operatorname{rank}\mathfrak I(L_{\chi_a})=1.
\]

### Proposition 4.1 (what the finite pushforward really supplies)

Let \(X=\widehat G\) and \(\pi:X\to\{*\}\).  The family index is the class

\[
 [\mathfrak I]=(1,1,1)\in K^0(X)\cong\mathbb Z^3.
\]

There is a canonical additive direct image once \(\pi_*\) is chosen:

\[
 \pi_*[\mathfrak I]
   =\bigoplus_{a=0}^2\mathfrak I(L_{\chi_a}),
 \qquad \operatorname{rank}=3.
\]

There is likewise a canonical *available* character-decorated object

\[
 \mathcal R(\mathfrak I)
 =\bigoplus_{a=0}^2\mathfrak I(L_{\chi_a})\otimes\chi_a,
\]

whose virtual character multiplicities are \((1,1,1)\).  These formulae do
not imply that the physical matter functor is \(\pi_*\mathfrak I\) or
\(\mathcal R(\mathfrak I)\).

#### Proof

A vector bundle over a finite discrete set is a tuple of vector spaces, and
the additive direct image to a point is their direct sum.  Character
decoration is also a defined tensor operation.  Neither construction is a
selection theorem: the evaluation functors at any one point
\(\operatorname{ev}_a(\mathfrak I)=\mathfrak I(L_{\chi_a})\) are equally
well-defined, as are weighted sector sums at partition-function level.
Index additivity computes the result of a chosen direct sum; it does not
choose among these functors. \(\square\)

### Proposition 4.2 (no canonical cross-sector identification)

The equality of the three index ranks does not canonically identify their
index or determinant lines.

#### Proof

Let \(I_a\) and \(I_b\) be two one-dimensional complex lines.  Their
automorphism groups contain independent scalings
\(\lambda_a,\lambda_b\in\mathbb C^\times\).  A natural map
\(F:I_a\to I_b\) would obey

\[
 \lambda_bF=F\lambda_a
\]

for all independent scalings.  Taking \(\lambda_a=1\) and
\(\lambda_b=-1\) forces \(F=0\).  A nonzero identification therefore
requires correlated phases, a trivialization, or a coherent symmetry lift.
The bare family supplies none. \(\square\)

For a determinant line family, a Quillen metric or Bismut--Freed connection
can control metric and parallel transport when there is an actual smooth
family.  It does not create morphisms between disconnected, inequivalent flat
twists or select a physical trace over them.  A partition-function sum
\(\sum_aw_aZ_a\) additionally needs weights/phases; reality gives
\(w_1=w_2\) but leaves \(w_0\) independent.

## 5. McKay fusion, locality, gluing, and descent

### McKay fusion

The pointed character sector has fusion
\(\chi_a\otimes\chi_b=\chi_{a+b}\).  This supplies an action on the *set of
available labels*.  It does not make the physical generation object a module
functor for that action.  Requiring support closure gives all three supports
only after a nontrivial character and the tensor unit are required, and still
does not fix multiplicities.  Requiring coherent object-level invariance is
precisely the extra transitive axiom used below.

### Locality

Locality is compatible with a field in one flat line, with a conjugate pair,
or with the rank-three direct sum.  Local operators preserve a fixed
superselection label unless additional charged intertwiners are supplied.
Thus locality does not supply an orbit trace; it more naturally preserves the
sector distinction.

### Gluing

APS gluing pairs boundary data for a fixed determinant/spin\(^c\) datum.
If a boundary state space is *defined* as a direct sum over determinant
classes, gluing sums over that declared label.  The definition of the state
space precedes the sum.  Moreover, the existing cover does not extend over
the index-carrying complement, so the three bulk operators are not the
pushforward of one untwisted bulk operator on a threefold cover.  Current
gluing therefore does not derive \(A_{\rm reg}\).

### Descent

The regular local system \(p_*\mathbf1\) is canonical and available on the
boundary.  Descent in the opposite direction also allows every equivariant
character line.  Geometry provides both constructions; it does not select the
regular one as the fermion coefficient.  A free-cover groupoid does not help:
on one orbit \(C(G)\rtimes G\cong M_3(\mathbb C)\), whose centre is only
\(\mathbb C\), and the groupoid is Morita-equivalent to the quotient.  Reading
three central physical species from it requires a restriction of scalars or a
new sector algebra.

## 6. Conditional regular-forcing theorem

### Axiom \(A_{\rm orb}^{16}\) (minimal orbit-complete coefficient)

For each physical chiral \(V_{16}\) atom, its finite external coefficient
object \(K\) is required to satisfy:

1. \(K\ne0\);
2. there is a coherent unitary isomorphism
   \(K\simeq K\otimes\chi_1\);
3. \(K\) has minimum complex dimension among nonzero objects satisfying 2;
4. the Standard Model/Pati--Salam algebra acts as
   \(\pi_{16}(a)\otimes1_K\), and \(K\) is not included in the fluctuated
   local observable algebra.

### Theorem 6.1 (minimal-input regular forcing)

Under \(A_{\rm orb}^{16}\),

\[
 K\simeq\chi_0\oplus\chi_1\oplus\chi_2
\]

uniquely up to unitary \(G\)-equivalence.  It adds no gauge boson or scalar,
preserves KO reality, grading, order zero and ordinary first order, and permits
arbitrary flavour matrices after the coefficient space exists.

#### Proof

The tensor isomorphism cyclically permutes multiplicities and therefore gives
\(n_0=n_1=n_2=m\).  Nonzero requires \(m\ge1\); minimality gives \(m=1\).
The observable algebra acts trivially on \(K\), so its gauge Lie algebra and
represented one-forms are exactly those of the one-family triple.  Define

\[
 J_K(z_0,z_1,z_2)=(\bar z_0,\bar z_2,\bar z_1),
 \qquad \gamma_K=1.
\]

Then \(J_K^2=1\) and the total KO signs are unchanged.  Since
\([\pi_{16}(a)\otimes1_K,M]=0\) for generation endomorphisms in the relevant
factor, the ordinary first-order calculation reduces to the one-family one
and imposes no diagonal character constraint. \(\square\)

### Exact status of the axiom

The axiom is weaker in wording than directly declaring
\(K=K_{\rm reg}\): it asks only for nonzero minimal invariance under the
available character-twist action.  For \(\mathbb Z_3\) it is mathematically
equivalent to the regular conclusion.  Its physical content is not supplied
by bare \(Y^{14}\), because the twist action is not a pointed automorphism or
gauge equivalence.  Thus the theorem is a **minimal-input conditional forcing
theorem**, not a positive intrinsic derivation.

An equivalent algebraic premise is: every chiral \(V_{16}\) is a minimal
faithful module over an external \(C^*(G)\).  The factorization “on every
\(16\)” is essential; faithfulness of the total Hilbert space could be
satisfied by putting different idempotents on unrelated particle species.

## 7. Independent classification of \(G_{\rm ind}\)

Let \(V_{16}\) denote the intrinsic chiral Cartan spinor with Pati--Salam
action

\[
 V_{16}\cong(4,2,1)\oplus(\bar4,1,2).
\]

The virtual APS index line has no such action.

### Theorem 7.1 (index-to-matter naturality no-go)

From the functor \(\mathfrak I\) and the equality
\(\operatorname{Ind}D_{\chi_a}=1\) alone there is no nonzero natural
Pati--Salam-equivariant transformation which identifies an index line with
\(V_{16}\), and no canonical functor which changes a scalar index class into
the \(16\)-module without supplying \(V_{16}\) as coefficient data.

#### Proof

Give an index line the trivial Pati--Salam action, as in the present APS
ledger.  A Pati--Salam-equivariant map from it to \(V_{16}\) has image in
\(V_{16}^{G_{\rm PS}}\).  The central element \(-1_4\in SU(4)\) acts by
\(-1\) on both \(4\) and \(\bar4\), hence

\[
 V_{16}^{G_{\rm PS}}=0,
 \qquad
 \operatorname{Hom}_{G_{\rm PS}}(\mathbf1,V_{16})=0.
\]

More generally, a scalar functor carries no data from which a nontrivial
Pati--Salam representation can be reconstructed.  One may define the tensor
functor \(T_{16}(L)=V_{16}\otimes L\), but choosing this functor is precisely
the missing coupling rule. \(\square\)

### Conditional product-index closure

The weakest clean replacement for a bare identification is the following.

> **Axiom \(G_{\rm prod}\).**  For every selected character, the physical
> chiral bulk/boundary operator is the external product or explicitly coupled
> operator \(D_{\chi_a}^{\rm phys}=D_{\chi_a}\widehat\otimes1_{V_{16}}\),
> Pati--Salam acts only on \(V_{16}\), and the physical zero-mode module is
> defined from this operator.  If an actual kernel rather than a virtual
> class is claimed, assume or prove constant kernel dimension and vanishing
> cokernel (or the appropriate spectral-section replacement).

Then index multiplicativity gives

\[
 \operatorname{Ind}_{G_{\rm PS}}D_{\chi_a}^{\rm phys}
   =[V_{16}]\otimes\operatorname{Ind}D_{\chi_a}
   =[V_{16}].
\]

With \(A_{\rm orb}^{16}\), the direct sum gives three copies.  This is a
valid K-theoretic theorem.  It is not currently a theorem about the
\(Y^{14}\) operator because the files under audit do not construct this
coupled product/gluing operator.  In addition, an integer index is a virtual
difference \([\ker D^+]-[\ker D^-]\); it is not by itself a canonical
one-dimensional zero-mode space.

Thus \(A_{\rm reg}\) and \(G_{\rm ind}\) solve different problems:

\[
 \begin{array}{ccl}
 A_{\rm reg} &:& \text{which character sectors coexist?}\\
 G_{\rm ind} &:& \text{why does each selected index carrier carry }V_{16}?
 \end{array}
\]

Neither implies the other.

## 8. Gauge cost and finite-spectral-triple audit

### Local \(\mathbb C^3\) branch

For \(u=\operatorname{diag}(u_0,u_1,u_2)\) and the real structure which
inverts characters, the real gauge action is

\[
 uJ_KuJ_K^{-1}
 =\operatorname{diag}(1,u_1\bar u_2,u_2\bar u_1).
\]

Its continuous image is the relative family \(U(1)_X\) with charges
\((0,+1,-1)\).  Its trace on conjugate multiplicities vanishes, so
unimodularity does not remove it.  Ordinary first order with the three
central idempotents gives, for a generation matrix \(M\),

\[
 [[M,b],b'^o]_{ij}
 =M_{ij}(b_j-b_i)(b'_{-j}-b'_{-i}),
\]

and forces \(M_{ij}=0\) for \(i\ne j\).  The untwisted local-algebra route
therefore has an extra gauge boson and diagonal neutral Yukawas.  A
real-central twisted representation removes the gauge boson but retains the
diagonal first-order obstruction.

### External coefficient branch

With

\[
 \pi(a)=\pi_{16}(a)\otimes1_K,
\]

the generation coefficient supplies no local unitary, gauge connection, or
inner fluctuation.  The gauge algebra, unimodularity kernel, and one-Higgs
one-form calculus are unchanged.  KO reality requires the charged character
multiplicities to pair, but arbitrary complex Dirac generation matrices and
a symmetric Majorana generation matrix are allowed after \(K\) is supplied.

### Poincare duality and flavour

For \(N=\dim K>0\), external replication multiplies the ordinary finite
intersection form by \(N\).  Its kernel and rank are unchanged.  In
particular, three generations do not repair the known rank-two intersection
form.  Conversely, arbitrary CKM/PMNS-capable matrices become possible only
after a generation coefficient space has been independently established;
their availability cannot be used to derive that space.

## 9. Dependency table

| Conclusion | Bare APS family | Reality / pointed inversion | Transitive twist or strong fusion | Minimality | Per-\(16\) external coefficient | Product-index coupling \(G_{\rm prod}\) |
|---|:---:|:---:|:---:|:---:|:---:|:---:|
| Three available index-one sectors | yes | no | no | no | no | no |
| \(n_1=n_2\) | no | yes | no | no | no | no |
| Equal multiplicities \(n_0=n_1=n_2\) | no | no | yes | no | no | no |
| Exactly \((1,1,1)\) | no | no | yes | yes | must apply to each atom | no |
| No added generation gauge boson | no | no | no | no | yes: keep coefficient external | no |
| Arbitrary flavour matrices compatible with first order | no | no | no | no | yes | no |
| One virtual \(V_{16}\) per selected index | no | no | no | no | supplies \(V_{16}\) | yes |
| Actual \(V_{16}\)-valued zero-mode module | no | no | no | no | yes | yes, plus kernel/cokernel control |
| Three physical \(V_{16}\)s | no | no | yes | yes | yes | yes |
| Repair of finite Poincare duality | no | no | no | no | no | no |

## 10. Strongest honest theorem

### Theorem 10.1 (regular-generation irreducible-input theorem)

For the present pointed \(Y^{14}\)/ALE boundary data, assume only:

1. the three flat character lines and their index-one APS classes;
2. deck covariance;
3. the available antiunitary reality/inversion;
4. functoriality under automorphisms of the pointed data;
5. anomaly freedom, equivariant-index/KO compatibility, Pati--Salam
   compatibility, ordinary first order, and zero additional local gauge cost.

Then the physical multiplicities are not determined beyond
\((n_0,n_1,n_2)=(a,b,b)\).  Even group faithfulness allows \((0,1,1)\), and
weak McKay support closure allows unequal positive multiplicities.  No
natural nonzero Pati--Salam intertwiner turns the scalar index functor into
the \(V_{16}\)-matter functor.

Within the coefficient/product-index route classified here, exactly three
physical \(V_{16}\)s follow once two logically independent additional
structures are supplied, and any alternative route must replace both kinds
of missing information:

1. a per-\(V_{16}\), minimal orbit-complete external coefficient axiom such
   as \(A_{\rm orb}^{16}\) (equivalently the relevant content of
   \(A_{\rm reg}\));
2. a coupled product/gluing rule such as \(G_{\rm prod}\) (the substantive
   content of \(G_{\rm ind}\)).

The current metric-bundle data supplies neither structure.  Therefore the
regular triple is uniquely characterized by a concise naturality axiom, but
that axiom and the index-to-matter coupling are irreducible additional input
at this gate. \(\square\)

## 11. Recommended wording in the two papers

### `short_paper/metric_bundle_condensed.tex`

Retain the conditional status, but sharpen Assumption `ass:gen` into two
separate clauses:

> The APS construction gives a family index class \((1,1,1)\in
> K^0(\widehat{\mathbb Z_3})\).  Its additive pushforward and the regular
> character-decorated sum are canonically available mathematical objects,
> but bare pointed functoriality relates only the conjugate sectors and does
> not select either object as the physical matter bundle.  We therefore
> assume (i) a minimal orbit-complete external coefficient on every chiral
> \(\mathbf{16}\), and independently (ii) a coupled product/gluing operator
> whose equivariant index is \([\mathbf{16}]\) in each selected sector.

Then state the corollary as “three physical generations, conditional on the
orbit-complete coefficient and product-index coupling.”  Avoid saying that a
determinant-line direct sum itself is a rank-three matter bundle.

### `spectral_algebra_paper/y14_spectral_algebra.tex`

After the three-copy consistency subsection, add:

> The boundary/ALE index family does not remove the generation-number input.
> Reality and pointed automorphisms imply at most \(n_1=n_2\); exact equality
> of all three multiplicities requires an additional transitive
> character-twist (or minimal faithful external \(C^*(\mathbb Z_3)\)) axiom.
> Moreover, an index-one scalar class becomes a Pati--Salam \(\mathbf{16}\)
> only after a \(\mathbf{16}\)-coupled product/gluing operator is specified.

The current statement that the three-copy extension is consistent but does
not predict the generation number is correct and should remain.  Cross-refer
to this gate for the proof that neither KO reality, first order, anomalies,
nor the available McKay/pointed functoriality closes the gap.

## 12. Primary references and reproducibility

The core finite-group and naturality arguments above are elementary and are
proved in the note.  The analytic background is:

- M. F. Atiyah and I. M. Singer, “The index of elliptic operators IV,”
  *Annals of Mathematics* 93 (1971), 119--138,
  https://annals.math.princeton.edu/1971/93-1/p06 — the family index as a
  K-theory class.
- M. F. Atiyah, V. K. Patodi, and I. M. Singer, “Spectral asymmetry and
  Riemannian geometry I,” *Math. Proc. Cambridge Philos. Soc.* 77 (1975),
  DOI 10.1017/S0305004100049410 — the APS boundary index framework.
- J.-M. Bismut and D. S. Freed, “The analysis of elliptic families I: metrics
  and connections on determinant bundles,” *Commun. Math. Phys.* 106 (1986),
  159--176, https://www.maths.ed.ac.uk/~v1ranick/papers/bismfree1.pdf — the
  determinant bundle, metric, connection, and additivity setting.
- D. Quillen, “Determinants of Cauchy--Riemann operators over a Riemann
  surface,” *Funct. Anal. Appl.* 19 (1985), 31--34,
  DOI 10.1007/BF01086022 — determinant-line geometry.

Run

```text
python scripts/317_regular_generation_forcing_no_go.py
```

The audit checks the character permutations, every multiplicity
classification above on a finite exhaustive domain, reality, the two notions
of faithfulness, weak and strong fusion closure, anomaly conditions,
cross-line naturality, the Pati--Salam intertwiner obstruction, local gauge
cost, first-order diagonality, external gauge safety, and the Poincare-duality
rank guard.
