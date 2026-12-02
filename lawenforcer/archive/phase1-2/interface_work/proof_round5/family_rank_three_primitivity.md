# Rank three and one-orbit primitivity

## Verdict

The present metric-bundle, Clifford, reality and charged-pairing data do
**not** prove rank three.

For a coefficient bundle over \(X\), two perfect distinct-charge pairings
prove at most

\[
\boxed{
K\cong K_{\rm reg}\otimes F,\qquad
K_{\rm reg}=\chi_0\oplus\chi_1\oplus\chi_2,}
\]

where \(F\to X\) is an arbitrary multiplicity bundle of rank \(m\ge1\).
At a point, or after pushforward to a finite coefficient space, this reads

\[
K\cong mK_{\rm reg}.
\]

There is an exact one-orbit theorem, but its \(K_0\) formulation is
fibrewise or point-valued.  Once a coherent order-three family translation
is present, the following are equivalent for every fibre \(x\):

\[
\boxed{
\begin{aligned}
&\dim_{\mathbb C}K_x=3;\\
&K_x\text{ is one simple character orbit};\\
&K_x\text{ is a simple module for }
  \mathbb C^3\rtimes\mathbb Z_3;\\
&\operatorname{End}_{\mathbb C^3\rtimes\mathbb Z_3}(K_x)=\mathbb C;\\
&[K_x]\text{ is the primitive positive generator of }
  K_0(M_3(\mathbb C)).
\end{aligned}}
\]

Here "one character orbit" means one copy of the simple transitive
covariant module, so each character sector is one-dimensional.  It does
not mean merely that the three sector labels form a transitive set: that
weaker property also holds for \(mK_{\rm reg}\) with arbitrary \(m\).

Globally, rank three permits

\[
K=K_{\rm reg}\otimes F
\]

with a nontrivial line bundle \(F\).  It does not force \(F\) to be trivial
or define a canonical primitive element of \(K^0(X)\).

---

## 1. What two perfect charged pairings prove

Let

\[
K=\bigoplus_{a\in\mathbb Z_3}K_a\otimes\chi_a
\]

be a coefficient bundle whose character-sector bundles have constant ranks

\[
n_a=\operatorname{rk}K_a.
\]

Suppose two everywhere-perfect equivariant bilinears have distinct external
family charges \(s\ne t\):

\[
B_s:K\otimes K\longrightarrow\chi_s,\qquad
B_t:K\otimes K\longrightarrow\chi_t.
\]

Their adjoints are bundle isomorphisms

\[
\beta_s:K\stackrel{\sim}{\longrightarrow}K^\vee\otimes\chi_s,
\qquad
\beta_t:K\stackrel{\sim}{\longrightarrow}K^\vee\otimes\chi_t.
\]

Composition constructs the charged bundle isomorphism

\[
U_{s,t}
=
(\beta_t\otimes1_{\chi_{s-t}})^{-1}\beta_s:
K\stackrel{\sim}{\longrightarrow}K\otimes\chi_{s-t}.
\]

Equivalently, the two support reflections

\[
r_s(a)=s-a,\qquad r_t(a)=t-a
\]

compose to the nontrivial translation

\[
r_sr_t(a)=a+s-t.
\]

Since every nonzero element generates \(\mathbb Z_3\), the three sector
bundles are mutually isomorphic after their flat character factors are
stripped.  Taking

\[
F=K_0
\]

as one representative multiplicity bundle gives

\[
\boxed{
K\cong
(\chi_0\oplus\chi_1\oplus\chi_2)\otimes F
=K_{\rm reg}\otimes F.}
\]

In particular,

\[
n_0=n_1=n_2=\operatorname{rk}F=m.
\]

Nothing in this argument determines \(F\), its rank, or its topological
class.

---

## 2. Direct-sum no-go for an unconditional rank theorem

For every \(m\ge1\), define the trivial multiplicity example

\[
K_m=\mathbb C^m\otimes
(\chi_0\oplus\chi_1\oplus\chi_2).
\]

Choose any nondegenerate symmetric bilinear form
\(q:\mathbb C^m\otimes\mathbb C^m\to\mathbb C\), and for
\(s\in\mathbb Z_3\) set

\[
B_s(u\otimes e_a,v\otimes e_b)
=q(u,v)\,\delta_{a+b,s}.
\]

The adjoint of \(B_s\) sends the \(a\)-sector isomorphically to the dual of
the \(s-a\)-sector.  Therefore every \(B_s\) is perfect.  Choosing two
distinct charges supplies the two perfect forms needed by the translation
theorem for every \(m\).

Now put

\[
E_m=V_{16}\otimes K_m
\]

and add the CPT conjugate
\(\overline V_{16}\otimes\overline K_m\).  Each \(E_m\) has:

1. the complete positive vertical Clifford action;
2. a common coefficient \(K_L=K_R=K_m\) on the full \(V_{16}\);
3. Pati--Salam covariance and CPT completion;
4. two perfect charged family pairings;
5. the induced nontrivial character translation.

All local Clifford, grading, real-structure, deck-covariance and pairing
identities are preserved under direct sum.  Nevertheless,

\[
\dim_{\mathbb C}K_m=3m.
\]

The case \(m=2\) is already a countermodel to any claim that the listed
hypotheses force three generations.  Allowing nontrivial bundles \(F\)
only enlarges the class of countermodels.

---

## 3. Fibrewise crossed-product theorem

Let

\[
D=\mathbb C^3
=\mathbb Ce_0\oplus\mathbb Ce_1\oplus\mathbb Ce_2
\]

be the algebra of character-sector projectors.  Assume that the charged
translation has been coherently promoted to a unitary \(U\) satisfying

\[
Ue_aU^{-1}=e_{a+1},\qquad U^3=1.
\]

The pair \((D,U)\) is a covariant representation of the cyclic action.

### Theorem

\[
\boxed{D\rtimes\mathbb Z_3\cong M_3(\mathbb C).}
\]

### Proof

On the defining orbit \(\mathbb C^3\), let \(e_a\) be the diagonal
rank-one projectors and let \(U\) be the cyclic permutation matrix.  The
operators

\[
E_{ij}=e_iU^{\,i-j}e_j
\]

are the nine matrix units:

\[
E_{ij}E_{kl}=\delta_{jk}E_{il},\qquad E_{ij}^*=E_{ji}.
\]

They span \(M_3(\mathbb C)\).  The finite crossed product has vector-space
dimension \(3\cdot3=9\), so this representation is an isomorphism.
\(\square\)

Every finite module over \(M_3(\mathbb C)\) is

\[
K_x\cong\mathbb C^3\otimes\mathbb C^m,
\]

and its commutant is

\[
\operatorname{End}_{D\rtimes\mathbb Z_3}(K_x)
\cong M_m(\mathbb C).
\]

Thus the fibre is simple, equivalently has scalar commutant, exactly when
\(m=1\).

---

## 4. Bundle form of the crossed-product theorem

Let

\[
\mathcal K_{\rm reg}
=\ell_0\oplus\ell_1\oplus\ell_2
\]

denote the actual sum of the three flat character lines.  The globally
natural algebra generated locally by the sector projectors and a coherent
charged translation is

\[
\boxed{\mathcal B=\underline{\operatorname{End}}(\mathcal K_{\rm reg}).}
\]

It is a split Azumaya algebra bundle, locally isomorphic to
\(M_3(\mathbb C)\).  It need not be the constant matrix-algebra bundle:
a literal identification

\[
C(X,\mathcal B)\cong C(X)\otimes M_3(\mathbb C)
\]

requires a global trivialization or projective frame for
\(\mathcal K_{\rm reg}\).  Without that choice, the appropriate global
object can equivalently be described as the graded/Fell crossed-product
bundle.

Morita equivalence for the split algebra \(\mathcal B\) gives

\[
\boxed{K\cong\mathcal K_{\rm reg}\otimes F}
\]

for a vector bundle \(F\to X\).  Its commutant bundle is

\[
\boxed{
\underline{\operatorname{End}}_{\mathcal B}(K)
\cong\underline{\operatorname{End}}(F).}
\]

Consequently,

\[
\operatorname{rk}K=3
\quad\Longleftrightarrow\quad
\operatorname{rk}F=1
\quad\Longleftrightarrow\quad
\underline{\operatorname{End}}(F)\cong\mathbb C_X.
\]

These are fibrewise statements.  If \(F\) is a line bundle, the algebra of
global commuting endomorphisms is

\[
\Gamma(\underline{\operatorname{End}}F)\cong C(X),
\]

not \(\mathbb C\) unless \(X\) is a point.  Rank three also does not imply
\(F\cong\mathbb C_X\).

Including the parent Clifford block gives the algebra bundle

\[
\mathcal A_+\otimes\mathcal B
\cong
\underline{\operatorname{End}}
(\mathcal V_{16}\otimes\mathcal K_{\rm reg}),
\]

which is locally \(M_{48}(\mathbb C)\).  It acts on

\[
\mathcal V_{16}\otimes\mathcal K_{\rm reg}\otimes F,
\]

with commutant bundle \(\underline{\operatorname{End}}(F)\).  The complete
Clifford/family carrier is fibrewise irreducible exactly when
\(\operatorname{rk}F=1\).

The irreducibility of \(V_{16}\) for \(A_+\) alone does not imply this: its
commutant on \(V_{16}\otimes K\) remains
\(\underline{\operatorname{End}}(K)\).

---

## 5. Pointwise and global \(K\)-theory

At a point, Morita equivalence gives

\[
K_0(M_3(\mathbb C))
\cong K_0(\mathbb C)
\cong\mathbb Z.
\]

The class of the defining simple module \(\mathbb C^3\) is the positive
generator.  The module

\[
\mathbb C^3\otimes\mathbb C^m
\]

has class \(m\) times that generator.  Hence

\[
[K_x]\text{ is primitive and positive}
\quad\Longleftrightarrow\quad m=1.
\]

This proves the primitive-\(K_0\) equivalence only fibrewise, or after a
specified pushforward to a finite coefficient space.

For a compact base \(X\), global Morita equivalence gives

\[
\boxed{
K_0(C(X,\mathcal B))
\cong K^0(X).}
\]

The class of \(K\) corresponds to \([F]\).  A rank-one \(F\) can be a
nontrivial line bundle, and \([F]\) need not be a distinguished primitive
class of \(K^0(X)\).  Thus global primitive \(K\)-theory is not equivalent
to rank three without an additional pushforward, triviality or
normalization theorem.

For noncompact physical spacetime, replace \(C(X,\mathcal B)\) by the
\(C^*\)-algebra \(C_0(X,\mathcal B)\) of sections vanishing at infinity;
the right-hand side is the corresponding compact-support \(K\)-theory.

---

## 6. Coherence caveat

The pairings canonically produce a charged bundle isomorphism

\[
K\longrightarrow K\otimes\chi.
\]

After a local trivialization it cycles the three character sectors.  To
obtain an action of the crossed product, one must additionally choose

\[
U^3=1.
\]

The pairing-derived third iterate commutes with the sector algebra, but for
\(\operatorname{rk}F=m>1\) it is generally an
\(\operatorname{Aut}(F)\)-valued transformation, not a scalar.  Even
fibrewise, altering the three sector maps so that their product is the
identity is a noncanonical extra choice.  Globally, continuity and
compatibility with the bundle connection are further conditions.

The crossed-product theorem is therefore conditional on coherent
order-three normalization.  It is not a hidden consequence of equal
multiplicities or a canonical scalar normalization.

---

## 7. Weakest useful APS-facing replacement

A useful selection premise is

\[
\boxed{
0<K_{\rm phys}\le
\chi_0\oplus\chi_1\oplus\chi_2}
\]

in the positive representation cone after a specified point-valued APS
pushforward, together with invariance under a nontrivial character
translation.

The inequality says that the pushed-forward physical coefficient is
nonzero, multiplicity-free and contains no copies outside the three-sector
ledger.  Translation invariance gives

\[
n_0=n_1=n_2,
\]

while the inequality gives

\[
n_a\in\{0,1\}.
\]

Nonzero then forces

\[
\boxed{K_{\rm phys}=K_{\rm reg}.}
\]

This index-exhaustion/no-copy principle is more informative than the APS
index value alone: an index is a virtual class and does not by itself say
that the physical kernel is a nonzero subobject with no cokernel,
duplicated spectator summands or residual multiplicity bundle.

Any one of the following would close the multiplicity step at the stated
level:

- fibrewise simplicity of the crossed-product family module;
- a rank-one multiplicity bundle, equivalently
  \(\underline{\operatorname{End}}(F)\cong\mathbb C_X\);
- a primitive positive point/pushforward \(K_0\)-class after a specified
  normalization;
- the displayed multiplicity-free APS exhaustion principle;
- an independently proved physical rank \(\operatorname{rk}K=3\).

None is presently derived from the DeWitt metric, the vertical Clifford
atom or the spectral action.

---

## 8. Source anchors

- `sm_from_lorentzian_metrics_standalone_clean.tex`, lines 1252--1272:
  \(V_{16}=(\mathbf4,\mathbf2,\mathbf1)\oplus
  (\bar{\mathbf4},\mathbf1,\mathbf2)\).
- Same source, lines 22578--22622: complete \(14\)-dimensional Clifford
  factorization and positive Majorana--Weyl carrier.
- Same source, lines 19577--19602: the continuum geometry supplies the
  \(V_{16}\) atom but not its coefficient multiplicity.
- Same source, lines 6562--6590 and 6622--6645: the three-sector ledger is
  external and is not automatically physical matter.
- Same source, lines 6752--6801: minimal-faithful sector selection appears
  only as an additional premise.
- `interface_work/proof_round4/stable_physical_realization.md`, Sections
  2--4 and 7: full-module realization and the family
  \(\Psi_m\) of equally natural multiplicity maps.
- `interface_work/proof_round4/charged_pairing_family_selector.md`,
  Sections 1--3: two-perfect-pairing translation theorem.
- `interface_work/proof_round2/real_graded_family_product.md`, Sections
  5--7: balanced \(V_{16}\oplus\overline V_{16}\) real product.
- `spectral_algebra_paper/y14_spectral_algebra.tex`, lines 1006--1021:
  generation tensoring is consistent but its multiplicity is not predicted.
