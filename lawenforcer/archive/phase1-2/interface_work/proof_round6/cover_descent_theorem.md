# Canonical finite-cover descent and the one-copy obstruction

## Executive verdict

Let

\[
1\longrightarrow Q_8\longrightarrow T^*
\longrightarrow G\cong\mathbb Z_3\longrightarrow1
\]

be the binary-tetrahedral quotient and let

\[
p:\widetilde M=S^3/Q_8\longrightarrow M=S^3/T^*
\]

be the resulting free threefold cover.  The cover canonically determines all
of the following:

1. the normalized fibrewise Haar expectation
   \[
   E_p:C(\widetilde M)\longrightarrow C(M);
   \]
2. its minimal Hilbert-module GNS correspondence
   \[
   \mathcal E_p=L^2\!\left(C(\widetilde M),E_p\right)
   \cong\Gamma(p_*\mathbf1),
   \]
   of complex rank three;
3. the regular deck action
   \[
   \mathcal E_p
   \cong\ell_0\oplus\ell_1\oplus\ell_2;
   \]
4. the Green--Rieffel imprimitivity equivalence
   \[
   C(\widetilde M)\rtimes G
   \ \sim_{\mathrm{Morita}}\ C(M);
   \]
5. for the intrinsic chiral Clifford atom \(\mathcal V_{16}\), the projection
   formula
   \[
   p_*(p^*\mathcal V_{16})
   \cong\mathcal V_{16}\otimes p_*\mathbf1.
   \]

Thus there is a canonical, positive, real, graded-compatible **one-copy
regular descent object**.  It is substantially stronger than the statement
that the three character lines are merely available.

The existing metric-bundle hypotheses do not, however, identify the physical
fermion coefficient with this object.  For every \(m\geq1\),

\[
\mathcal V_{16}\otimes\mathcal E_p\otimes\mathbb C^m
\]

preserves the cover, Haar metric, complete vertical Clifford action, deck
covariance, Pati--Salam action, CPT completion and external-coefficient
zero-gauge-cost property.  It contains \(3m\), not three, chiral atoms.
Moreover a fixed-character particle bundle

\[
\mathcal V_{16}\otimes\ell_1
\]

with CPT partner
\(\overline{\mathcal V}_{16}\otimes\ell_2\) has a faithful deck action and a
valid real completion but does not contain the regular particle coefficient.
These are exact countermodels to any claim that the present cover, reality,
faithfulness or Clifford hypotheses alone force physical one-copy descent.

The sharp additional input is therefore one of the following equivalent or
successively weaker physical principles:

- **minimal deck-covariant pointed GNS descent:** the physical coefficient is
  the minimal
  GNS correspondence of \((C(\widetilde M),E_p)\), with cyclic vector
  \([1]\), canonical deck unitaries fixing \([1]\), and covariance of the
  left action;
- **one-field finite-cover descent:** the fundamental boundary fermion is one
  unconstrained \(p^*\mathcal V_{16}\)-valued field upstairs, and physical
  boundary matter is its full pushforward, with no fixed-character projection
  and no additional upstairs multiplicity;
- **imprimitivity selection:** the physical coefficient implements the
  canonical \(C(\widetilde M)\rtimes G\)--\(C(M)\) Morita equivalence.  This
  forces one regular orbit up to a line-bundle twist; deck-covariant pointed GNS
  normalization removes that residual ambiguity.

The first formulation is the most precise minimal closure.  It proves one
copy by GNS minimality, rather than by declaring rank three separately.  It is
not currently derived from the DeWitt metric or the auxiliary APS indices.

Finally, this theorem is a boundary theorem.  The cover does not extend over
the Wilson complement \(W\).  Hence it does not construct a single covered
bulk operator, prove APS cokernel vanishing, or identify the three relative
index units with three actual physical zero modes.

---

## 1. Exact geometric input

### 1.1 The principal cover

The commutator subgroup of \(T^*\) is \(Q_8\), so

\[
T^*/Q_8\cong\mathbb Z_3.
\]

The quotient map defines a principal \(G\)-cover

\[
p:\widetilde M=S^3/Q_8\longrightarrow S^3/T^*=M.
\]

Both spaces carry the round quotient metric and the compatible spin
structures used in the exact eta calculation.  The action of \(G\) on
\(\widetilde M\) is free and transitive on every fibre \(p^{-1}(x)\).

For \(a\in\mathbb Z_3\), let

\[
\chi_a(g)=\omega^a,\qquad \omega=e^{2\pi i/3},
\]

and let

\[
\ell_a=\widetilde M\times_G\mathbb C_{\chi_a}
\]

denote the associated flat character line.  Reversing the convention for
the principal action replaces \(a\) by \(-a\) everywhere and changes none of
the conclusions.

The relevant cohomology is

\[
H^2(M;\mathbb Z)\cong H_1(M;\mathbb Z)\cong\mathbb Z_3.
\]

Thus the three topological complex line classes on \(M\) are represented by
the three flat lines \(\ell_a\).  This is the same order-three boundary datum
that appears in the Wilson and spin\(^{c}\) ledgers.

### 1.2 The intrinsic vertical atom

The complete positive-chiral vertical Clifford algebra is

\[
\mathcal A_+\cong\underline{\operatorname{End}}(\mathcal V_{16}),
\]

with fibre \(M_{16}(\mathbb C)\).  Its unique simple particle module is
\(\mathcal V_{16}\), whose Pati--Salam restriction is

\[
\mathcal V_{16}\!\downarrow_{G_{\rm PS}}
=
(\mathbf4,\mathbf2,\mathbf1)
\oplus
(\overline{\mathbf4},\mathbf1,\mathbf2).
\]

The \(14\)-dimensional Majorana--Weyl condition supplies the separate CPT
half \(\overline{\mathcal V}_{16}\).  It does not by itself select a family
coefficient.

The monolith explicitly treats the fermion coefficient bundle as chosen:
the continuous Clifford geometry supplies the \(\mathcal V_{16}\) atom, not
its multiplicity.  Therefore the existence of one intrinsic atom on the
physical base cannot be silently replaced by the statement that one copy of
that atom is a field on \(\widetilde M\).

---

## 2. The unique normalized cover expectation

Set

\[
A=C(M),\qquad \widetilde A=C(\widetilde M).
\]

The invariant algebra is

\[
\widetilde A^G=p^*A\cong A.
\]

Define

\[
\boxed{
E_p(f)(x)
=\frac1{3}\sum_{y\in p^{-1}(x)}f(y)
=\frac1{|G|}\sum_{g\in G}(g\cdot f)(\widetilde x),
}
\]

where the second expression is independent of the chosen lift
\(\widetilde x\) of \(x\).

### Theorem 2.1 -- Haar expectation

\(E_p:\widetilde A\to A\) is a faithful unital positive conditional
expectation.  It is the unique unital positive \(A\)-bimodule map invariant
under the deck action.

#### Proof

Unitality, positivity and the \(A\)-bimodule property follow directly from
the fibre average.  If \(E_p(f^*f)=0\), every nonnegative number
\(|f(y)|^2\) in every finite fibre has zero sum, so \(f=0\); hence \(E_p\) is
faithful.

Any unital positive \(A\)-bimodule map is fibrewise a probability measure on
the three-point fibre.  Write its weights as
\((w_0,w_1,w_2)\).  Transitivity of the deck action and deck invariance give

\[
w_0=w_1=w_2,
\]

while unitality gives \(\sum_aw_a=1\).  Hence every weight is \(1/3\).
Local trivializations give this calculation on each evenly covered open set,
and uniqueness makes the local expectations agree on overlaps. \(\square\)

This is a uniqueness theorem for the state **after the cover algebra is
chosen**.  It is not yet a theorem saying that physical fermions are the GNS
space of that state.

---

## 3. Hilbert-module GNS and the regular local system

Give \(\widetilde A\) the right \(A\)-module structure

\[
(\xi a)(y)=\xi(y)a(p(y))
\]

and the \(A\)-valued inner product

\[
\langle\xi,\eta\rangle_A
=E_p(\xi^*\eta).
\]

Its completion is denoted

\[
\mathcal E_p=L^2(\widetilde A,E_p).
\]

Because the cover is finite, no additional analytic completion changes the
underlying finite-projective module:

\[
\boxed{
\mathcal E_p\cong\widetilde A_A
\cong\Gamma(p_*\mathbf1).
}
\]

Local sheet functions form an orthogonal frame of squared norm \(1/3\).
A global quasi-basis can be assembled from such frames and a partition of
unity; individual sheet idempotents need not exist globally.  The resulting
Watatani index is the central function

\[
\operatorname{Ind}(E_p)=3\,1_A.
\]

### Theorem 3.1 -- Regularity

The deck action on \(\mathcal E_p\) is unitary and fibrewise regular.  There
is a canonical character-projector splitting

\[
\boxed{
\mathcal E_p
\cong
\Gamma(\ell_0)\oplus\Gamma(\ell_1)\oplus\Gamma(\ell_2).
}
\]

Each character occurs exactly once.

#### Proof

For \(x\in M\),

\[
(p_*\mathbf1)_x
=\operatorname{Fun}(p^{-1}(x),\mathbb C).
\]

The fibre \(p^{-1}(x)\) is a free transitive \(G\)-set.  Choosing one lift
identifies this function space with \(\mathbb C[G]\), and changing the lift
conjugates the identification by a regular translation.  The representation
is therefore canonically in the regular isomorphism class.  It does not have
a unique equivariant trivialization: the three Fourier phases remain
equivariant automorphisms.

Let \(U\) be the global unitary induced by a deck generator.  The idempotents

\[
P_a=\frac13\sum_{k=0}^2\omega^{-ak}U^k
\]

are global parallel rank-one projectors.  Their images are the associated
character lines \(\ell_a\). \(\square\)

The normalized fibre trace is

\[
\operatorname{tr}_p(T)(x)
=\frac13\operatorname{Tr}_{(p_*\mathbf1)_x}T_x.
\]

It fixes the convention for a generation trace.  It does not determine any
Yukawa or Majorana matrix.

### Boundary Dirac compatibility

Let \(B_{\widetilde M}\) be the spin Dirac operator on the round cover and
let \(B_{M,\ell_a}\) be the quotient spin Dirac operator twisted by
\(\ell_a\).  The spin structure and metric lift through the local isometry
\(p\), so pushforward and Fourier decomposition give

\[
\boxed{
p_*B_{\widetilde M}
\cong
B_{M,p_*\mathbf1}
\cong
B_{M,\ell_0}\oplus B_{M,\ell_1}\oplus B_{M,\ell_2}.
}
\]

This is a genuine single boundary operator.  The corresponding statement
over the index-carrying four-manifold \(W\) is false because the cover does
not extend over \(W\).

---

## 4. Pushforward of an upstairs line and the projection formula

It is important to distinguish four objects:

1. a line \(\ell_a\) on \(M\);
2. the trivial line \(\mathbf1_{\widetilde M}\) upstairs;
3. a \(G\)-equivariant Hermitian line \(\widetilde L\) upstairs;
4. an arbitrary line upstairs with no chosen \(G\)-linearization.

Only the third object has a canonical deck-equivariant pushforward.  Because
the action is free, equivariant descent gives a line

\[
L=\widetilde L/G\longrightarrow M
\]

and a canonical equivariant isomorphism

\[
\widetilde L\cong p^*L.
\]

The finite-cover projection formula then gives

\[
\boxed{
p_*\widetilde L
\cong p_*(p^*L)
\cong(p_*\mathbf1)\otimes L
\cong\bigoplus_{a=0}^2(\ell_a\otimes L).
}
\]

Thus an equivariant upstairs line always pushes to one regular orbit, possibly
with a common downstairs line twist.  An arbitrary non-linearized upstairs
line still has a rank-three direct image as a vector bundle, but it has no
canonical deck representation because \(g^*\widetilde L\) has not been
identified with \(\widetilde L\).

For every vector bundle \(V\to M\),

\[
\boxed{
p_*(p^*V)
\cong V\otimes p_*\mathbf1.
}
\]

On sections the map is

\[
v\otimes f\longmapsto
\bigl[y\mapsto f(y)v(p(y))\bigr].
\]

It is natural, unitary for the normalized fibre metric, and intertwines every
bundle endomorphism of \(V\).

Taking \(V=\mathcal V_{16}|_M\) yields

\[
\boxed{
p_*(p^*\mathcal V_{16})
\cong
\mathcal V_{16}\otimes
(\ell_0\oplus\ell_1\oplus\ell_2).
}
\]

This statement does not transform an index line into a \(\mathbf{16}\).
The \(\mathbf{16}\) is already present and is pulled back before being pushed
forward.

### Flat global twists on the actual boundary

For the standard flat character lines,

\[
(p_*\mathbf1)\otimes\ell_b
\cong
\bigoplus_a\ell_{a+b}
\cong p_*\mathbf1
\]

by permutation of the three summands.  Hence flat character-line twists do
not change the deck-representation/local-system isomorphism class of the
regular module on this particular \(M\).  This does not in general identify
the fixed pointed \(B\)--\(A\) correspondence: a \(B\)-linear identification
would have to trivialize the Picard line.  A connection-level twist by a
nonstandard connection can likewise change the operator even when the
underlying topological line class is the same.

On a more general physical base \(X\), a multiplicity line
\(L\in\operatorname{Pic}(X)\) need not be a cover-character line and need
not be absorbed.  The boundary theorem must therefore distinguish rank-three
one-orbit selection from a global trivialization of its residual line.

---

## 5. Green imprimitivity and the exact multiplicity classification

Define the transformation-groupoid algebra

\[
B=\widetilde A\rtimes G.
\]

It acts on \(\mathcal E_p\) by multiplication and deck translation:

\[
(fu_g)\xi(y)=f(y)\xi(g^{-1}y).
\]

### Theorem 5.1 -- Cover imprimitivity

The left action induces an isomorphism

\[
\boxed{
B\stackrel{\sim}{\longrightarrow}
\mathbb K_A(\mathcal E_p)
=\operatorname{End}_A(\mathcal E_p),
}
\]

and \(\mathcal E_p\) is a \(B\)--\(A\) imprimitivity bimodule.
Equivalently,

\[
C(\widetilde M)\rtimes G
\sim_{\rm Morita}C(M).
\]

#### Proof

Fibrewise,

\[
B_x\cong C(G)\rtimes G\cong M_3(\mathbb C),
\qquad
\operatorname{End}_{\mathbb C}((\mathcal E_p)_x)
\cong M_3(\mathbb C).
\]

The diagonal sheet functions and the cyclic deck shift generate all nine
matrix units, so the displayed representation is fibrewise onto and
faithful.  The identifications vary continuously and agree under changes of
local sheet labels.  Since \(\mathcal E_p\) is full as a right \(A\)-module,
it is the standard finite-free-action imprimitivity module. \(\square\)

This theorem has a crucial interpretation.  The full groupoid algebra has
scalar centre fibrewise:

\[
C(G)\rtimes G=M_3(\mathbb C).
\]

Its three character projectors are not central; sheet-mixing matrix units
connect them.  Thus the groupoid presentation is Morita-equivalent to the
quotient geometry.  Calling the three restricted \(A\)-module components
three physical species is still a choice to treat \(\mathcal E_p\) as an
external coefficient and not to fluctuate the full matrix algebra locally.

### Theorem 5.2 -- All full-groupoid coefficient modules

Let \(H\to M\) be a finite-rank Hermitian bundle carrying a fibrewise
nondegenerate representation of

\[
\mathcal B=\underline{\operatorname{End}}(p_*\mathbf1).
\]

Equivalently, let \(\Gamma(H)\) be a finite-projective right \(A\)-module
with a unital left \(B\)-action which is **centre preserving**:

\[
\rho(fb)=M_f\rho(b),
\qquad f\in A=Z(B).
\]

Without this condition the centre could act through a different base map,
and the following fibrewise classification would be false.  Define

\[
F=\underline{\operatorname{Hom}}_{\mathcal B}
(p_*\mathbf1,H).
\]

Then evaluation is an isomorphism

\[
\boxed{
H\cong(p_*\mathbf1)\otimes F.
}
\]

Moreover,

\[
\boxed{
\underline{\operatorname{End}}_{\mathcal B}(H)
\cong\underline{\operatorname{End}}(F),
\qquad
\operatorname{rank}H=3\,\operatorname{rank}F.
}
\]

#### Proof

Each fibre algebra is \(M_3(\mathbb C)\), whose unique simple module is
\(\mathbb C^3\).  Fibrewise Morita evaluation therefore gives

\[
H_x\cong\mathbb C^3\otimes F_x.
\]

The Hom spaces have locally constant dimension and patch to the bundle \(F\).
Evaluation is smooth and fibrewise invertible, hence a bundle isomorphism.
The commutant statement is the double-centralizer theorem. \(\square\)

Consequences:

- retaining the full groupoid action forces equal character multiplicities;
- it does **not** determine their common multiplicity
  \(m=\operatorname{rank}F\);
- \(H\) implements a \(B\)--\(A\) imprimitivity equivalence exactly when
  \(F\) is a line bundle;
- the canonical GNS module is the distinguished case \(F=\mathbf1\).

Indeed, if \(m>1\), then

\[
B_x=M_3(\mathbb C)
\longrightarrow
\operatorname{End}(H_x)=M_{3m}(\mathbb C)
\]

acts as \(M_3(\mathbb C)\otimes1_m\) and is not the full compact-operator
algebra.  Thus requiring the physical coefficient itself to be an
imprimitivity module removes higher multiplicity.  A line twist remains
because tensoring an imprimitivity module by an \(A\)--\(A\) line
equivalence preserves imprimitivity.

### Pointed GNS uniqueness removes the amplification

The triple

\[
(\mathcal E_p,\pi_p,\Omega_p),
\qquad
\Omega_p=[1],
\]

is the minimal Hilbert-module GNS representation of \(E_p\):

\[
\langle\Omega_p,\pi_p(f)\Omega_p\rangle_A=E_p(f),
\]

and

\[
\overline{\operatorname{span}}\{
\pi_p(f)\Omega_p a:f\in\widetilde A,\ a\in A
\}
=\mathcal E_p.
\]

Equip the correspondence with the canonical deck unitaries

\[
U_g\Omega_p=\Omega_p,
\qquad
U_g\pi_p(f)U_g^{-1}=\pi_p(g\!\cdot\!f).
\]

Hilbert-module GNS uniqueness in this deck-covariant pointed category implies
that every other covariant pointed cyclic realization of \(E_p\) is
unitarily equivalent to this one, through a unitary intertwining the
\(U_g\).  Ordinary pointed correspondence data without this covariance do
not by themselves eliminate every Picard twist and deck linearization.
Amplifications

\[
\mathcal E_p\otimes\mathbb C^m,\qquad m>1,
\]

can represent the same expectation on one summand, but are not minimal with
respect to that cyclic vector.  Thus **minimal deck-covariant pointed GNS**,
unlike bare Haar invariance, is an exact one-copy criterion.

---

## 6. Real grading and the complete \(V_{16}\) carrier

In the sheet basis define

\[
(J_p\xi)(y)=\overline{\xi(y)}.
\]

Then

\[
J_p^2=1,\qquad
J_pU=UJ_p.
\]

In the character basis this reads

\[
\boxed{J_p:\ell_a\longrightarrow\ell_{-a}.}
\]

Treat the cover coefficient as even:

\[
\gamma_p=1,\qquad D_p^{\rm finite}=0.
\]

It is therefore a KO-zero coefficient and does not alter the KO signs of the
one-family real graded carrier.

Let \(\mathcal H_{\rm one\ family}^{\mathbb R}\) denote the already
CPT-complete one-family real graded carrier, with verified real structure
\(J_{\rm one\ family}\).  The descended real carrier is

\[
\boxed{
\mathcal H_{\partial,p}^{\mathbb R}
=
\mathcal H_{\rm one\ family}^{\mathbb R}\otimes\mathcal E_p.
}
\]

Equivalently, its particle/CPT block decomposition is

\[
(\mathcal V_{16}\otimes\mathcal E_p)
\oplus
(\overline{\mathcal V}_{16}\otimes\overline{\mathcal E_p}).
\]

Using \(\overline{\mathcal E_p}\cong\mathcal E_p\) through \(J_p\), define on
the full carrier

\[
J_{\partial,p}
=J_{\rm one\ family}\otimes J_p.
\]

This defines both off-diagonal directions and retains all one-family
spacetime/finite KO signs.  On the particle block it reads
\(v\otimes\xi\mapsto j_{16}(v)\otimes J_p\xi\).  The grading is the
one-family grading tensored with \(1_{\mathcal E_p}\).

The particle rank is

\[
\operatorname{rank}_{\mathbb C}
(\mathcal V_{16}\otimes\mathcal E_p)
=16\cdot3=48.
\]

The complete vertical Clifford action is

\[
a\longmapsto a\otimes1_{\mathcal E_p}.
\]

Consequently the common-coefficient theorem gives the same
\(\mathcal E_p\) on every quark/lepton and left/right Pati--Salam component:

\[
\mathcal V_{16}\otimes\mathcal E_p
\cong
\bigl((\mathbf4,\mathbf2,\mathbf1)\otimes\mathcal E_p\bigr)
\oplus
\bigl((\overline{\mathbf4},\mathbf1,\mathbf2)\otimes\mathcal E_p\bigr).
\]

If \(w_g\) is the fixed gauge Wilson action on \(\mathcal V_{16}\), the total
deck/Wilson lift is

\[
\rho(g)=w_g\otimes U_g.
\]

After stripping \(w_g\), the residual family action is the common regular
factor \(U_g\).

If \(\mathcal E_p\) is kept as an external coefficient, the local observable
algebra acts as

\[
\pi_{\rm obs}(a)=\pi_{16}(a)\otimes1_{\mathcal E_p}.
\]

It therefore adds no continuous gauge field, no local ghost and no inner
fluctuation.  Promoting the full groupoid algebra to a fluctuated local
observable algebra is a different theory and produces a family matrix gauge
sector.

---

## 7. Why the existing hypotheses do not select one copy

### Countermodel A: regular amplification

For every \(m\geq1\), put

\[
K_m=\mathcal E_p\otimes\underline{\mathbb C}^{\,m}
\]

and

\[
\mathcal P_m=\mathcal V_{16}\otimes K_m.
\]

Let the deck group, cover algebra and full vertical Clifford algebra act on
the first, cover and Clifford factors respectively, and let complex
conjugation act on \(\mathbb C^m\).  Then \(\mathcal P_m\) has:

1. the canonical cover and Haar metric;
2. a faithful deck action;
3. the complete vertical Clifford action;
4. one common coefficient across \(V_{16}\);
5. Pati--Salam covariance;
6. CPT and grading completion;
7. no extra local gauge field when the coefficient is external.

Nevertheless,

\[
\operatorname{rank}K_m=3m.
\]

Every existing local algebraic identity survives direct sum.  Thus none can
distinguish \(m=1\) from \(m=2\).

### Countermodel B: a faithful fixed character

Take the particle coefficient

\[
K_{\rm P}=\ell_1
\]

and the antiparticle coefficient

\[
K_{\rm A}=\ell_2=\overline{\ell_1}.
\]

Then

\[
(\mathcal V_{16}\otimes\ell_1)
\oplus
(\overline{\mathcal V}_{16}\otimes\ell_2)
\]

has a valid CPT completion.  The particle deck representation \(\chi_1\) is
already faithful because \(G=\mathbb Z_3\).  This model is exactly the type
of single-isotypic boundary data found in a fixed-character APS problem.
It does not use the full sheet algebra and has only one particle coefficient
line.

Therefore deck faithfulness plus reality does not force the regular particle
module.

### Countermodel C: three inert modes

Three modes in a fixed line have coefficient

\[
\ell_v\otimes\mathbb C^3
\]

and character \(3\chi_v\).  Its character on
\((1,g,g^2)\) is

\[
(3,3\omega^v,3\omega^{2v}),
\]

whereas the regular character is

\[
(3,0,0).
\]

Thus an index equal to three, or three actual kernel elements, still does not
prove regular descent.

### No-selection theorem

The following currently established properties do not force
\(K_{\rm phys}\cong\mathcal E_p\):

- existence and uniqueness of the cover;
- uniqueness of its Haar expectation;
- the three character lines;
- the sectorwise APS index ledger;
- full vertical Clifford-module compatibility;
- Pati--Salam covariance;
- CPT/real grading;
- faithful deck action;
- positivity of the coefficient metric;
- absence of a local family gauge factor.

They are simultaneously satisfied by at least one of the countermodels
above with a different physical coefficient.  The cover determines the
candidate functor, not its physical use.

---

## 8. The sharp conditional descent theorem

### Definition 8.1 -- Physical minimal-GNS descent

The principle \(P_{\rm GNS}^{\rm cov}\) consists of the following statement:

> The physical boundary family coefficient is the minimal deck-covariant
> pointed
> Hilbert-module GNS correspondence of the canonical normalized cover
> expectation \(E_p\).  Equivalently, it is generated by the single cyclic
> cover vector \([1]\), with no orthogonal amplification, and carries the
> canonical deck implementation satisfying
> \(U_g[1]=[1]\) and
> \(U_g\pi(f)U_g^{-1}=\pi(g\!\cdot\!f)\).

This is more precise than “choose the regular representation.”  The regular
representation and its multiplicity follow from a canonical state and its
minimal realization.

### Theorem 8.2 -- One-copy finite-cover descent

Assume:

1. the physical GUT-scale boundary is the selected
   \(M=S^3/T^*\);
2. the canonical cover is
   \(p:S^3/Q_8\to S^3/T^*\);
3. the complete physical particle atom is \(\mathcal V_{16}\);
4. \(P_{\rm GNS}^{\rm cov}\) holds;
5. the cover coefficient remains external to the fluctuated local observable
   algebra.

Then the physical boundary particle bundle is canonically

\[
\boxed{
\mathcal E_{\rm P}^{\partial}
\cong
\mathcal V_{16}\otimes
(\ell_0\oplus\ell_1\oplus\ell_2).
}
\]

It contains exactly one copy of every deck character and exactly three
chiral \(V_{16}\) atoms.  Its coefficient metric and normalized trace are
fixed by \(E_p\); its CPT completion and grading are inherited as in
Section 6; its local Pati--Salam gauge algebra and one-form calculus are
unchanged.

#### Proof

By Theorem 2.1 the normalized deck-invariant expectation is uniquely \(E_p\).
By deck-covariant Hilbert-module GNS uniqueness and
\(P_{\rm GNS}^{\rm cov}\), its physical
coefficient is unitarily \(\mathcal E_p\), with no extra orthogonal summand.
Theorem 3.1 gives the three characters once each.  The projection formula
and the complete Clifford-module theorem give
\(\mathcal V_{16}\otimes\mathcal E_p\) with one common coefficient on the
whole atom.  Section 6 supplies reality and grading.  External treatment
makes the local observable algebra act trivially on the coefficient, so no
new gauge field is generated. \(\square\)

### Equivalent one-upstairs-field formulation

A geometrically direct sufficient premise is:

> There is one unconstrained physical
> \(p^*\mathcal V_{16}\)-valued boundary field on \(\widetilde M\), with
> independent values on the three sheets; the physical downstairs field is
> its full pushforward, not its invariant or fixed-character projection.

Then the projection formula immediately gives the conclusion of
Theorem 8.2.  The words “one field” exclude the amplification
\(p^*\mathcal V_{16}\otimes\mathbb C^m\); “unconstrained” excludes an
isotypic projection.

This premise is not stated by the current metric-bundle construction.  The
physical base is \(X^4\), while \(\widetilde M\) first enters as the canonical
cover of the ADE/Wilson boundary link.

### Weaker imprimitivity formulation

It is enough for generation **rank** to require:

> The physical family coefficient is a
> \(B\)--\(A\) imprimitivity bimodule for the canonical cover groupoid.

Theorem 5.2 then gives

\[
K_{\rm phys}\cong\mathcal E_p\otimes L
\]

for a line bundle \(L\), so \(\operatorname{rank}K_{\rm phys}=3\).
Deck-covariant pointed GNS descent selects the literal untwisted
correspondence.  On the actual boundary a standard flat
\(L=\ell_b\) is absorbed by cyclic relabeling only at the level of the
regular deck representation/local system; it need not be absorbed as the
fixed pointed \(B\)--\(A\) bimodule.  A connection-level or more general
physical-base twist remains a separate datum.

This is the precise sense in which “primitive KK class” can be useful:
it must be realized by an actual positive imprimitivity correspondence with
a constructed inverse.  Declaring the physical \(K\)-class primitive without
constructing that correspondence merely renames the desired multiplicity
condition.

---

## 9. Relative Fourier--Poisson descent

The nonextension of the cover over \(W\) does not prevent a relative
boundary-to-bulk construction.  It changes its type.  One must first split
the boundary data by the canonical Haar/Fourier projectors and then solve
three different APS problems, one character at a time.

### 9.1 Fourier splitting of the admissible Cauchy data

Let

\[
\Pi_a^{\rm F}
=\frac13\sum_{k=0}^2\omega^{-ak}U^k
\]

be the Fourier projector on the cover coefficient.  It gives

\[
\Pi_a^{\rm F}
H^{1/2}(M,S_M\otimes p_*\mathbf1)
\cong
H^{1/2}(M,S_M\otimes\ell_a).
\]

For each selected spin\(^{c}\) extension over \(W\), let

\[
D^+_{W,a}:
\operatorname{Dom}_{\rm APS}(D^+_{W,a})
\longrightarrow L^2(W,S^-_{\mathfrak s_a})
\]

be the corresponding chiral operator, let \(\mathfrak C_a\) be its
Calderón projector, and define

\[
\Lambda_a^{\rm APS}
=
\operatorname{ran}\mathfrak C_a
\cap\ker P_{\geq0}(B_a)
\subset
H^{1/2}(M,S_M\otimes\ell_a),
\]

with the complementary sign if the opposite APS convention is adopted.
The regular admissible boundary space is not the whole Sobolev section space;
it is

\[
\boxed{
\Lambda_{\rm reg}^{\rm APS}
=
\Lambda_0^{\rm APS}
\oplus\Lambda_1^{\rm APS}
\oplus\Lambda_2^{\rm APS}
\subset
H^{1/2}(M,S_M\otimes p_*\mathbf1).
}
\]

Thus Haar/Fourier projection supplies the three ambient character spaces,
while the Calderón intersection determines which boundary values actually
extend as harmonic bulk solutions.  A character label alone is not enough
to define the Poisson lift.

### 9.2 Characterwise trace and Poisson operators

Set

\[
K_a=\ker D^+_{W,a,\rm APS},
\qquad
C_a=\operatorname{coker}D^+_{W,a,\rm APS}.
\]

Boundary unique continuation and the defining property of the Calderón
projector give inverse isomorphisms

\[
\tau_a:
K_a\stackrel{\sim}{\longrightarrow}\Lambda_a^{\rm APS},
\qquad
\mathcal P_a:
\Lambda_a^{\rm APS}\stackrel{\sim}{\longrightarrow}K_a,
\]

\[
\tau_a\mathcal P_a=1,
\qquad
\mathcal P_a\tau_a=1.
\]

Their external direct sums define

\[
\boxed{
\tau_{\rm rel}=\bigoplus_a\tau_a,
\qquad
\mathcal P_{\rm rel}=\bigoplus_a\mathcal P_a:
\Lambda_{\rm reg}^{\rm APS}
\mathop{\rightleftarrows}^{\ \mathcal P_{\rm rel}\ }_{\ \tau_{\rm rel}\ }
K_0\oplus K_1\oplus K_2.
}
\]

This is the literal relative descent map.  It is block diagonal because its
three targets are kernels of three different operators on three different
spin\(^{c}\) coefficient bundles.  It is not the Poisson operator of one
covered Dirac operator on \(W\).

Pullback of \(\tau_a(K_a)\) to \(\widetilde M\) lies in the
\(\chi_a\)-Fourier subspace.  The Haar metric makes the three trace spaces
orthogonal.  Their bulk images are declared orthogonal by the external
Hilbert direct sum; this orthogonality is not produced by three projectors
inside one pre-existing bulk bundle.

### Theorem 9.1 -- Conditional actual-kernel regularity

Assume, for every \(a\in\mathbb Z_3\),

\[
\operatorname{ind}D^+_{W,a,\rm APS}=1,
\qquad
\operatorname{coker}D^+_{W,a,\rm APS}=0.
\]

Then

\[
\dim_{\mathbb C}K_a=1
\]

and boundary transport gives an isomorphism class of \(G\)-representations

\[
\boxed{
K_0\oplus K_1\oplus K_2
\cong
\chi_0\oplus\chi_1\oplus\chi_2
=K_{\rm reg}.
}
\]

For the external complete Clifford atom,

\[
\mathscr D_{\rm rel}^{+,16}
=
\bigoplus_{a=0}^2
(D^+_{W,a,\rm APS}\otimes1_{V_{16}}),
\]

one has

\[
\boxed{
\ker\mathscr D_{\rm rel}^{+,16}
\cong
V_{16}\otimes K_{\rm reg},
}
\]

so the relative particle kernel contains exactly three chiral
Pati--Salam \(V_{16}\) atoms.  The CPT-completed carrier adds the conjugate
antiparticle half and does not double the particle-family count.

#### Proof

Fredholm duality and the index formula give

\[
1
=\dim K_a-\dim C_a.
\]

The assumed vanishing of \(C_a\) therefore gives \(\dim K_a=1\).
The trace isomorphism places its boundary data in the
\(\chi_a\)-isotypic subspace, and the Poisson inverse transports that label
back to the corresponding external bulk block.  Taking all three blocks
gives the regular character once.

Because \(V_{16}\) is a finite external coefficient and the geometric
operators act as the identity on it,

\[
\ker(D^+_{W,a}\otimes1_{V_{16}})
=K_a\otimes V_{16}.
\]

Direct-sum additivity gives the displayed kernel. \(\square\)

Without cokernel vanishing, the exact result is instead

\[
\dim K_a=1+\dim C_a
\]

and

\[
\bigoplus_aK_a
\cong
\bigoplus_a
(1+\dim C_a)\chi_a
\]

as a boundary-transported character ledger.  The virtual difference remains
\(K_{\rm reg}\), but the actual kernel can contain additional vectorlike
pairs and unequal character multiplicities.

### 9.3 Phase, line and coherence ambiguities

At one fixed geometry, an isomorphism

\[
K_a\cong\mathbb C_{\chi_a}
\]

is determined only up to a phase in \(U(1)\).  Normalizing a kernel vector in
the bulk \(L^2\) metric fixes its length, not its phase.  The Haar metric fixes
orthogonality of distinct boundary characters, not a preferred phase in each
one-dimensional Cauchy-data space.

For a parameter space \(T\), uniform boundary gaps and uniform adjoint
coercivity make the \(K_a\) into Hermitian line bundles
\(\mathscr K_a\to T\).  They may carry Berry holonomy.  Reality supplies

\[
\mathscr K_{-a}\cong\overline{\mathscr K_a},
\]

but does not canonically trivialize \(\mathscr K_0\) or identify all three
lines with one common line.  A global formula

\[
\mathscr K_{\rm tot}\cong K_{\rm reg}\otimes F
\]

therefore requires a coherent translation or a common-line theorem in
addition to fibrewise cokernel vanishing.  The absence of an interior deck
action is precisely why such cross-sector coherence does not come for free.

Changing the generator of \(G\) exchanges \(a=1\) and \(a=2\).  Changing the
selected bulk extension or connection changes the Calderón and Poisson
operators even when the boundary character is fixed.  These ambiguities do
not alter the fixed-background count in Theorem 9.1, but they matter for a
global family over moduli.

### 9.4 Physical status

Theorem 9.1 is an actual-kernel theorem for the **external relative
operator**.  To call its kernel physical matter still requires:

1. \(P_{\rm GNS}^{\rm cov}\), or another physical selection of the regular boundary
   object;
2. an operator/grading intertwiner from the auxiliary relative carrier to
   the \(Y^{14}\) physical fermion carrier;
3. compatibility of the kinetic quadratic forms and CPT structures.

Thus the complete conditional chain is

\[
\text{Haar/GNS on }M
\ \xrightarrow{\ \Pi_a^{\rm F}\ }\
\Lambda_a^{\rm APS}
\ \xrightarrow{\ \mathcal P_a\ }\
K_a
\ \xrightarrow{\ \otimes V_{16}\ }\
K_a\otimes V_{16},
\]

performed for three separate \(a\)-blocks.  At no stage is a cover of \(W\)
introduced.

---

## 10. Boundary-to-bulk scope

### 10.1 Homogeneous physical branch

If the physical base is globally

\[
X\cong\mathbb R_t\times M,
\]

the cover extends trivially in time:

\[
p_X:
\mathbb R_t\times\widetilde M
\longrightarrow
\mathbb R_t\times M.
\]

All boundary descent statements pull back to \(X\), and the physical
principal kinetic symbol can be taken on
\(\mathbb R_t\times M\) with coefficient \(p_{X*}\mathbf1\).

If \(S^3/T^*\) is only a small-scale microstructure inside a different
large-scale spatial manifold, there is no canonical global cover of \(X\)
without an additional classifying map.  In that branch the theorem remains
a local/boundary coefficient theorem.

### 10.2 Auxiliary Wilson complement

The proved no-interior-cover theorem states that no homomorphism

\[
\pi_1(W)\longrightarrow\mathbb Z_3
\]

restricts to the canonical quotient \(T^*\to\mathbb Z_3\) on the boundary.
Consequently there is no cover \(\widetilde W\to W\) whose restriction is
\(\widetilde M\to M\), and no identity

\[
p_*\widetilde D_W
=D_{W,\ell_0}\oplus D_{W,\ell_1}\oplus D_{W,\ell_2}
\]

for one untwisted covered bulk operator.

The three APS problems remain an external relative family.  Their established
indices are

\[
\operatorname{ind}D^+_{W,\ell_a}=1,
\]

but this gives only

\[
(\dim\ker,\dim\operatorname{coker})=(1+r_a,r_a).
\]

The cover-descent theorem neither proves \(r_a=0\) nor constructs a natural
line inside a larger kernel.

### 10.3 Exact logical separation

There are therefore three independent statements:

\[
\begin{array}{ll}
\text{boundary coefficient:}
&
\mathcal E_p=\ell_0\oplus\ell_1\oplus\ell_2
\quad\text{canonically available};\\[3pt]
\text{physical selection:}
&
K_{\rm phys}=\mathcal E_p
\quad\text{under }P_{\rm GNS}^{\rm cov};\\[3pt]
\text{actual bulk modes:}
&
\dim\ker D^+_{W,\ell_a}=1
\quad\text{only after adjoint-cokernel vanishing}.
\end{array}
\]

None can substitute for another.

---

## 11. Minimal research test for deriving \(P_{\rm GNS}^{\rm cov}\)

The remaining question is no longer whether the regular module exists.  It
is whether the metric-bundle field theory forces the minimal cover
representation.  A successful derivation must supply all of the following:

1. **Physical upstairs field algebra.**  Construct the boundary CAR/one-particle
   space from one \(p^*\mathcal V_{16}\)-valued field on \(\widetilde M\),
   rather than importing \(\widetilde M\) only as an auxiliary spectral
   cover.
2. **Descent rather than projection.**  Show that locality and the physical
   observable map require restriction of scalars/full pushforward.  Taking
   deck invariants or one isotypic component must violate a stated physical
   axiom, not merely be declared undesirable.
3. **GNS minimality.**  Identify a canonical cyclic vector/state whose
   minimal Stinespring--GNS realization is the physical coefficient.  This is
   the step that excludes \(\mathcal E_p\otimes\mathbb C^m\).
4. **Operator compatibility.**  Derive the descended boundary kinetic
   operator and its real graded domain, and match it with
   \(\bigoplus_aB_{M,\ell_a}\).
5. **No local matrix gauge sector.**  Explain why the groupoid algebra acts as
   an external correspondence rather than a fluctuated local observable
   algebra.
6. **Relative bulk coupling.**  Separately construct a mapping-cone,
   spectral-section or boundary-condition product connecting the descended
   boundary module to the three Wilson-complement operators.  This cannot be
   a nonexistent cover of \(W\).

The decisive no-go test is equally clear.  If the proposed physical axioms
are all invariant under

\[
K\longmapsto K\otimes\mathbb C^m,
\]

then they cannot prove one copy.  If they admit the real fixed-character
model of Countermodel B, they cannot prove regularity.  A proposed descent
principle closes the family rank only if it excludes both countermodels for a
demonstrated physical reason.

---

## 12. Strongest claim suitable for a standalone paper

The following statement is rigorous and keeps the remaining premise visible:

> The canonical free cover
> \(S^3/Q_8\to S^3/T^*\) carries a unique normalized deck-invariant
> conditional expectation.  Its minimal Hilbert-module GNS correspondence is
> the Green imprimitivity module \(p_*\mathbf1\), has finite index three, and
> decomposes as the three boundary character lines with multiplicity one.
> Pullback and pushforward of the intrinsic complete chiral Clifford atom
> obey the projection formula
> \[
> p_*(p^*\mathcal V_{16})
> \cong
> \mathcal V_{16}\otimes
> (\ell_0\oplus\ell_1\oplus\ell_2),
> \]
> compatibly with Pati--Salam action, Wilson/deck factorization, CPT and
> grading.  Hence minimal deck-covariant physical GNS descent produces exactly three
> boundary \(V_{16}\) atoms without adding a local continuous family gauge
> sector.
>
> The only valid continuation over the Wilson complement is relative:
> Fourier-project the boundary module into its three character lines and
> apply the three characterwise Calderón/Poisson solution operators.  If each
> selected APS block has index one and vanishing cokernel, the external
> relative kernel is exactly
> \[
> V_{16}\otimes
> (\chi_0\oplus\chi_1\oplus\chi_2).
> \]
> This is a direct sum of three actual kernels, not the pushforward of one
> covered operator on \(W\).
>
> The present metric-bundle and APS hypotheses determine this canonical
> descent object but do not prove that it is the physical coefficient.
> Regular amplifications and fixed-character real carriers are exact
> countermodels.  The physical identification is therefore one explicit
> finite-cover descent principle.  It remains distinct from the Wilson-side
> cokernel theorem because the cover does not extend over the
> index-carrying complement.

This is stronger than treating \(K_{\rm reg}\) as an arbitrary
three-dimensional coefficient.  It derives its metric, trace, real
structure, character content, projection formula and one-copy property from
one minimal-GNS premise.  It does not claim that the premise itself has
already been derived.

---

## 13. Source anchors

- `sm_from_lorentzian_metrics_standalone_clean.tex`, lines 6240--6268:
  the exact spin/eta data on \(S^3/T^*\) and its canonical cover
  \(S^3/Q_8\).
- Same source, lines 6429--6450: the no-interior-cover theorem.
- Same source, lines 6452--6487: character confinement in a fixed APS
  problem.
- Same source, lines 6545--6691: the regular-family premise, sector-family
  ledger, regular-pushforward criterion and exact obstruction.
- Same source, lines 6709--6750: the free-cover groupoid Morita theorem.
- Same source, lines 6752--6801: the stronger local-sector minimal-faithful
  premise and its non-derivation from the present ontology.
- Same source, lines 843--960 and 1005--1031: physical-base and
  GUT-scale-topology scope.
- Same source, lines 19577--19602: the continuous Dirac geometry supplies
  the \(V_{16}\) atom but not its coefficient multiplicity.
- Same source, lines 22578--22622: the complete \(14\)-dimensional
  Majorana--Weyl/Clifford decomposition.
- `PHYSICAL_HAAR_PUSHFORWARD_CORRESPONDENCE_GATE_v94.md`: canonical
  expectation, Haar--GNS module and projection formula.
- `REGULAR_PUSHFORWARD_RESEARCH_v94.md`: fixed-character, superselection and
  no-bulk-cover obstructions.
- `RELATIVE_KK_GENERATION_CORRESPONDENCE_v94.md`: classification of finite
  relative correspondences and the nonselecting nature of a total Kasparov
  product.
- `interface_work/family_boundary_bulk_map.md`, Sections 3--5 and 8:
  characterwise Calderón/Poisson maps, the actual-kernel functor, cokernel
  criterion, and phase/reality caveats.
- `interface_work/proof_round2/real_graded_family_product.md`: CPT-completed
  real graded relative carrier.
- `interface_work/proof_round5/common_clifford_family_coefficient.md`: common
  coefficient on the full \(V_{16}\).
