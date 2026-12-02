# Cover descent and actual kernels: integrated decision theorem

## Executive verdict

There are two genuine maps in the present family construction, but they are
not the two halves of one bulk-cover operator:

\[
\begin{aligned}
&\textbf{boundary descent:}&&
p_*(p^*V_{16})
\cong V_{16}\otimes p_*\mathbf 1,
\\[1mm]
&\textbf{relative solution:}&&
\mathcal P_a:
\Lambda_a^{\rm APS}
\stackrel{\sim}{\longrightarrow}
\ker D^+_{W,a}.
\end{aligned}
\]

The first uses the canonical free cover

\[
p:\widetilde M=S^3/Q_8\longrightarrow M=S^3/T^*,
\qquad \operatorname{Deck}(p)=\mathbb Z_3,
\]

and its normalized Haar conditional expectation.  It is an actual
rank-three boundary Hilbert-module pushforward.  The second is the
Calderón/Poisson inverse for a separately chosen spin\(^{c}\) APS operator
on the auxiliary Wilson complement \(W\).  It is an actual
boundary-Cauchy-data-to-solution map.

They cannot be identified with one ordinary pushforward theorem on \(W\).
The cover obstruction is nonzero:

\[
\boxed{
\delta_{\rm cov}[p]\ne0
\quad\text{in}\quad
H^2(W,M;\mathbb Z_3).
}
\]

Consequently there is no cover
\(\widetilde W\to W\) restricting to \(p\), and no untwisted
\(\widetilde D_W\) whose deck-Fourier pushforward is

\[
D_{W,0}\oplus D_{W,1}\oplus D_{W,2}.
\]

The three APS blocks are therefore an **external relative biproduct**.  The
boundary Haar module can select and metrize that biproduct only after the
physical pushforward principle \(P_{\rm cov}\) is adopted.  It does not turn
the biproduct into the descent of one bulk-cover operator.

There is a second independent obstruction at the actual-kernel level:

\[
\operatorname{ind}D^+_{W,a}=1
\quad\Longrightarrow\quad
\dim K_a=1+\dim C_a,
\]

where

\[
K_a=\ker D^+_{W,a},
\qquad
C_a=\operatorname{coker}D^+_{W,a}.
\]

Thus every selected block has at least one actual positive-APS-chiral
solution, but it is a line exactly when \(C_a=0\).  The present package
does not yet specify a unique unperturbed pair \((g_W,A_a)\), much less prove
the required adjoint coercive estimate.

Finally, there are two inequivalent meanings of “couple \(V_{16}\)”:

1. with \(V_{16}\) as a constant external spectator,
   \[
   D^+_{W,a}\otimes1_{V_{16}},
   \]
   the index and kernel factorize;
2. with the genuine cocharacter-induced bundle \(E_{16}^W\), the Chern
   character is
   \[
   \operatorname{ch}(E_{16}^W)=16+88x^2,
   \]
   and the relative indices on the selected coefficient-line lift are
   \[
   \boxed{(-50,-42,-36),}
   \]
   while the corresponding closed particle-block index is \(-160\) in
   every base sector.

The second theory is not the first theory written geometrically.  It does
not have the spectator \(3V_{16}\) index and cannot support the current
“one positive \(V_{16}\) per sector with no partners” interpretation.

Hence the exact answer is:

\[
\boxed{
\begin{gathered}
\text{cover descent and actual-kernel realization are logically
independent in the current geometry;}\\
\text{they can be packaged in one \emph{relative correspondence theorem}
only after external selection and physical-realization inputs;}\\
\text{they cannot be one ordinary bulk-cover pushforward theorem on \(W\).}
\end{gathered}}
\]

---

## 1. Typed objects and the two four-dimensional bases

The notation must distinguish the auxiliary index geometry from physical
spacetime.

### 1.1 Auxiliary index geometry

Write

\[
\overline X_{\rm idx}=W\cup_M P_{E_6},
\qquad
\partial W=-M,
\qquad
\partial P_{E_6}=M.
\]

The selected root-norm spin\(^{c}\) classes on the closed completion are

\[
c_a=2u_a,
\qquad
u_a^2=-2,
\qquad
c_a^2=-8,
\]

and restrict to the three boundary character sectors.  Their relative APS
operators on \(W\) have index one.

Neither \(W\) nor \(\overline X_{\rm idx}\) is the Lorentzian physical base.
They supply an auxiliary Fredholm problem and its filling index.

### 1.2 Physical spacetime

Write the Lorentzian base as \(X_{\rm phys}\).  On the homogeneous branch,

\[
X_{\rm phys}\simeq\mathbb R_t\times M.
\]

Only on this branch do the boundary character lines extend canonically in
time:

\[
\ell_a^{X}
=\operatorname{pr}_M^*\ell_a.
\]

If the manuscript instead uses \(M\) only as a small-scale spatial link
inside a different global spatial manifold, there is no global
\(X_{\rm phys}\to B\mathbb Z_3\) supplied by the current data.  In that case
the \(\chi_a\) remain external labels rather than actual flat line bundles
on all of spacetime.

### 1.3 The physical vertical atom

The \(14\)-dimensional Clifford factorization independently supplies

\[
\mathcal V_{16}^{X}\longrightarrow X_{\rm phys}
\]

and, on the particle half,

\[
\mathcal E_{\rm P}^{X}
\cong\mathcal V_{16}^{X}\otimes K
\]

whenever the complete positive-chiral vertical Clifford action is retained
as an actual globally split matrix-algebra module.  The CPT half is

\[
\overline{\mathcal V}_{16}^{X}\otimes\overline K.
\]

This theorem fixes the atom type.  It does not identify an APS index unit on
\(W\) with one atom on \(X_{\rm phys}\), and it does not select the
multiplicity object \(K\).

---

## 2. Four maps which must not be conflated

The current sources use “boundary-to-bulk,” “pushforward,” and
“realization” for maps of four different types.

### 2.1 Boundary finite-cover pushforward

Let

\[
A=C(M),
\qquad
\widetilde A=C(\widetilde M).
\]

The unique positive normalized deck-invariant conditional expectation is

\[
E_p(f)(x)
=\frac13\sum_{y\in p^{-1}(x)}f(y).
\]

Completing \(\widetilde A\) with

\[
\langle f_1,f_2\rangle_A=E_p(f_1^*f_2)
\]

gives the rank-three Hilbert \(A\)-module

\[
\mathcal E_p\cong\Gamma(p_*\mathbf1).
\]

Its fibre is the regular representation

\[
\chi_0\oplus\chi_1\oplus\chi_2.
\]

For a Pati--Salam bundle on \(M\), the projection formula is the unitary
bundle identity

\[
\boxed{
p_*(p^*V_{16}^M)
\cong V_{16}^M\otimes p_*\mathbf1.
}
\]

This is a genuine cover-descent theorem on \(M\).  Calling the resulting
module the physical boundary matter module is the additional principle
\(P_{\rm cov}\).  In its sharp form, \(P_{\rm cov}\) means the minimal
deck-covariant pointed GNS correspondence: the canonical deck unitaries fix
the cyclic vector \([1]\), and no isotypic projection, Picard
relinearization, or orthogonal amplification is allowed.

### 2.2 Individual line/spin\(^{c}\) extension

Each boundary line \(\ell_a\) can occur as the restriction of a separately
chosen, generally non-flat line or spin\(^{c}\) datum on \(W\).  Fix

\[
\sigma_a=(\mathfrak s_a,S_a^\pm,A_a,g_W).
\]

The three choices need not, and in the present \(W\) cannot, be the Fourier
components of one deck-equivariant bulk datum.  Boundary torsion also does
not determine the bulk square, connection, or Calderón projector.

### 2.3 Calderón/Poisson actual-solution map

For the fixed operator \(D^+_{W,a}\), let \(\mathfrak C_a\) be its
Calderón projector and define

\[
\Lambda_a^{\rm APS}
=
\operatorname{ran}\mathfrak C_a
\cap\ker P_{\ge0}(B_a).
\]

Boundary trace and Poisson extension give inverse maps

\[
\tau_a:K_a\stackrel{\sim}{\longrightarrow}\Lambda_a^{\rm APS},
\qquad
\mathcal P_a:\Lambda_a^{\rm APS}
\stackrel{\sim}{\longrightarrow}K_a.
\]

This is the literal boundary-to-\(W\) solution map.  Its source is not the
whole section space of \(\ell_a\) and not the abstract character
\(\chi_a\).  The subspace \(\Lambda_a^{\rm APS}\) already depends on the
bulk operator through \(\mathfrak C_a\).

### 2.4 Stable index-to-matter map

Pushing the scalar APS class to a point and then attaching the physical atom
defines the conditional stable candidate

\[
\Phi_{\rm st}(\chi_a)
=
[\mathcal V_{16}^{X}\otimes\ell_a^X]
\quad\text{in }K^0_{\rm vert}(X_{\rm phys}).
\]

This requires the normalization

\[
1_{\rm APS}\longmapsto[\mathcal V_{16}^{X}].
\]

It is unique after that normalization, but the normalization is not proved
by either the APS theorem or the Clifford theorem.  It is a map of stable
classes, not a map of actual kernels or unbounded operators.

These four constructions have different sources, targets and functoriality.
Only the first and third are currently actual analytic maps, and they live
on different sides of the cover obstruction.

---

## 3. No single ordinary pushforward theorem on \(W\)

### Theorem 3.1 — cover/Poisson separation

For the current Wilson complement \(W\), there is no diagram in which the
three Poisson maps are the character components of the solution operator of
one untwisted Dirac operator on a threefold cover of \(W\).

### Proof

The cover is classified by

\[
[p]\in H^1(M;\mathbb Z_3).
\]

It extends over \(W\) exactly when

\[
\delta_{\rm cov}[p]=0
\quad\text{in}\quad
H^2(W,M;\mathbb Z_3).
\]

The audited no-interior-cover theorem gives

\[
\delta_{\rm cov}[p]\ne0.
\]

Hence no \(\widetilde W\to W\) restricts to \(p\).  If an untwisted
\(\widetilde D_W\) existed with

\[
p_*\widetilde D_W
\simeq
D_{W,0}\oplus D_{W,1}\oplus D_{W,2},
\]

its underlying deck cover would supply precisely the forbidden extension.
Therefore such an operator does not exist.  The external direct sum and
\(\oplus_a\mathcal P_a\) remain valid, but are not a hidden cover
pushforward. \(\square\)

### Consequence

Cover descent and kernel realization are not alternative proofs of one
claim:

- cover descent determines a rank-three boundary coefficient module and its
  Haar metric;
- the APS problem determines solution spaces of three separately selected
  fillings;
- neither construction selects the other.

A groupoid, mapping-cone or gerbe reformulation could package the obstruction
as a twisted relative class, but that would be a new theory.  It would still
need a Morita trivialization to produce an ordinary physical
\(V_{16}\otimes K_{\rm reg}\), and it would not evade the actual-kernel
problem.

---

## 4. The actual-kernel fork

For every selected scalar block,

\[
\operatorname{ind}D^+_{W,a}=1.
\]

Fredholm duality gives

\[
C_a
\cong
\ker D^-_{W,a,\rm ad},
\]

and therefore

\[
\boxed{
(\dim K_a,\dim C_a)=(1+r_a,r_a),
\qquad r_a\ge0.
}
\]

The index proves at least one actual positive-APS-chiral solution in each
selected block.  It does not prove exact one-dimensionality.

### 4.1 Exact criterion

After selecting one definite unperturbed geometry and connection, the
following are equivalent:

\[
\begin{aligned}
C_a=0
&\iff
\ker D^-_{W,a,\rm ad}=0\\
&\iff
\lambda_1\!\left(D^+_{W,a}D^-_{W,a,\rm ad}\right)>0\\
&\iff
\|D^-_{W,a,\rm ad}\phi\|^2
\ge\varepsilon_a\|\phi\|^2\\
&\iff
\Lambda^-_{W,a}\cap L^-_{\rm APS,W,a}=\{0\}.
\end{aligned}
\]

Thus exact one-mode realization needs:

1. a specified \(W,g_W,A_a\), collar and smooth resolution or singular
   Fredholm domain;
2. the adjoint APS projector derived from the Green form;
3. one of the displayed coercivity/transversality theorems.

Cap invertibility, boundary invertibility and closed-K3 index additivity do
not imply this result.  In particular, the statement that the “entire
kernel” localizes on \(W\) is too strong; only the index has been localized.

### 4.2 Finite-rank stabilization

An interior-supported finite-rank smoothing \(Q_a\) can always be chosen so
that

\[
D^+_{W,a}+Q_a
\]

is surjective and has a one-dimensional kernel.  This proves the absence of
an abstract Fredholm obstruction.  It does not prove the result for the
unperturbed Dirac operator.  Unless \(Q_a\) is derived as a local,
gauge-covariant, real, graded and common-\(Y^{14}\) lower-order term, it is
new matching data.

### 4.3 Stable versus actual physics

Cokernel vanishing is unnecessary for the virtual class

\[
[K_a]-[C_a]=1
\]

or for the conditional positive stable carrier.  It is necessary if the
paper claims that the unperturbed auxiliary kernel itself is one line with
no opposite-APS-chiral partner.

An alternative physical route is an equivariant maximal-rank mass map

\[
m_a:C_a\longrightarrow K_a
\]

which gaps \(r_a\) index-zero pairs.  This is dynamics, not an index theorem.

---

## 5. The \(V_{16}\) coupling decision

This fork must be made before any numerical or kernel statement.

### 5.1 Spectator/external coefficient branch

Define

\[
D_{W,a}^{+,{\rm sp}}
=D^+_{W,a}\otimes1_{V_{16}},
\]

where \(V_{16}\) is a constant finite coefficient and the auxiliary
connection acts trivially on it.  Then

\[
\ker D_{W,a}^{+,{\rm sp}}
=K_a\otimes V_{16},
\qquad
\operatorname{coker}D_{W,a}^{+,{\rm sp}}
=C_a\otimes V_{16},
\]

and

\[
\operatorname{Ind}_{PS\times\mathbb Z_3}
D_{W,a}^{+,{\rm sp}}
=[V_{16}]\otimes\chi_a.
\]

Numerically, each block has spectator index \(16\), and the regular external
sum has numerical index \(48\).

This is the only current APS branch in which:

- the kernel factorization is automatic;
- a complete \(V_{16}\) sits in every selected character sector;
- the relative particle class is
  \[
  [V_{16}]\otimes(\chi_0+\chi_1+\chi_2).
  \]

It remains an external product.  It has not been identified with the
physical \(Y^{14}\) operator.

### 5.2 Honest cocharacter-twisted filling branch

Let \(L_2\to W\) be the selected coefficient-line lift with

\[
x=c_1(L_2),
\qquad
Q_W(x,x)=-\frac23,
\]

and let \(E_{16}^W\) be the Pati--Salam bundle induced by the physical
cocharacter.  Its weights on \(V_{16}\) are

\[
(-1)^6,\quad 3^2,\quad(-3)^3,\quad5^3,\quad(-7)^1,\quad1^1,
\]

so

\[
\sum_iq_i=0,
\qquad
\sum_iq_i^2=176,
\]

and

\[
\boxed{
\operatorname{ch}(E_{16}^W)=16+88x^2.
}
\]

On the boundary,

\[
\boxed{
E_{16}^W|_M
\cong5\chi_0\oplus10\chi_1\oplus\chi_2
}
\]

up to simultaneous generator inversion.  Thus the gauge Wilson
characters are distributed nonuniformly among the internal components.

The exact relative APS formula is

\[
\operatorname{Ind}^{\rm PS}_{W,a}
=16+88Q_W(x,x)
+\frac12\rho_a^{\rm PS/spect}.
\]

For the selected coefficient/root lift,

\[
\boxed{
\left(
\operatorname{Ind}^{\rm PS}_{W,0},
\operatorname{Ind}^{\rm PS}_{W,1},
\operatorname{Ind}^{\rm PS}_{W,2}
\right)
=(-50,-42,-36).
}
\]

The closed K3 particle-block index is

\[
\boxed{-160}
\]

in each base sector, and the regular relative sum is

\[
-50-42-36=-128.
\]

These are not small corrections to \(16\) and \(48\).  A negative index does
not mean a negative-dimensional kernel; it means an excess of adjoint
chirality.  In particular, cokernel vanishing is impossible for these
operators, because

\[
\dim\ker-\dim\operatorname{coker}<0.
\]

Nor does the kernel factor as \(K_a\otimes V_{16}\): the nontrivial
connection acts on the internal weights and only its preserved subgroup,
not the constant full matrix action, commutes with the auxiliary operator.

The three relative offsets are unequal independently of \(Q_W(x,x)\).
Consequently no change of one common self-intersection can restore three
spectator indices.

### 5.3 Determinant-line convention

If the cocharacter is applied to the spin\(^{c}\) determinant line rather
than its coefficient square root, then \(x\) is doubled in the bulk.  The
\(88x^2\) contribution is quadrupled.  With the original sector labels held
fixed, the relative indices are

\[
\boxed{(-226,-212,-218),}
\]

and the closed indices are \(-688\).  Relabelling the inverted generator
only swaps the last two entries; it does not undo the magnitude change.

Thus “coefficient line versus determinant line” is not merely a harmless
boundary relabelling once a bulk Chern character is computed.

### 5.4 Architectural conclusion

The two expressions

\[
[\mathcal V_{16}^{X}]\,
\operatorname{Ind}_{\rm APS}(D^+_{W,a})
\]

and

\[
\operatorname{Ind}_{\rm APS}
\left(D^+_{W,a}\otimes E_{16}^W\right)
\]

belong to different constructions.  The first pushes the scalar index to a
point and attaches the physical atom afterwards.  The second inserts
nontrivial \(W\)-direction gauge topology before taking the index.

The projection formula cannot identify them because
\(E_{16}^W\) is not pulled back from a point.  A paper must choose one
branch.  The honest twisted-filling branch requires a new physical
interpretation; it cannot be used to prove the spectator three-family claim.

---

## 6. Real graded structure and the particle-index convention

### 6.1 The particle operator is complex

For a selected scalar block set

\[
A_a=D^+_{W,a,\rm APS},
\qquad
\mathscr D_a=
\begin{pmatrix}
0&A_a^*\\
A_a&0
\end{pmatrix}.
\]

The external particle product

\[
\mathscr D_{\rm P}
=\bigoplus_a(\mathscr D_a\otimes1_{V_{16}})
\]

is self-adjoint and graded, but the three selected particle blocks do not
form a real cycle.

There are two obstructions:

1. \(V_{16}\) is a complex chiral Pati--Salam module and its conjugate is
   \(\overline V_{16}\);
2. spin\(^{c}\) conjugation sends
   \(\mathfrak s_a\) to \(\overline{\mathfrak s_a}\), and the selected
   neutral bulk determinant class is non-torsion and not isomorphic to its
   inverse.

Boundary character inversion by itself does not remove the second
obstruction.

### 6.2 Minimal CPT completion

The minimal real carrier is

\[
\boxed{
\mathcal H_{\rm rel}^{\mathbb R}
=
\bigoplus_a\left[
L^2(W,S_{\mathfrak s_a})\otimes V_{16}
\oplus
L^2(W,S_{\overline{\mathfrak s_a}})
\otimes\overline V_{16}
\right].
}
\]

On it one has an antiunitary \(J_{\rm rel}\) with the KO-four signs

\[
J_{\rm rel}^2=-1,
\qquad
J_{\rm rel}\mathscr D_{\rm rel}^{\mathbb R}
=\mathscr D_{\rm rel}^{\mathbb R}J_{\rm rel},
\qquad
J_{\rm rel}\Gamma_{\rm APS}^{\mathbb R}
=\Gamma_{\rm APS}^{\mathbb R}J_{\rm rel}.
\]

Equipping the already present
\(V_{16}\oplus\overline V_{16}\) coefficient with the finite KO-six data
gives the usual KO-two product signs.  It must not be represented as another
tensoring by a second finite \(32\)-state module.

### 6.3 Which index counts particles

The CPT-balanced self-adjoint completion has net Fredholm index zero.  The
family ledger is the index of the chosen particle polarization and positive
APS half.  Therefore:

- zero total real index does not erase the particle index;
- the conjugate half is not three extra particle generations;
- the particle index cannot be replaced by the index of the full real
  operator without losing the quantity being counted.

### 6.4 CPT does not impose particle self-conjugacy

For an arbitrary particle coefficient

\[
K=\bigoplus_an_a\chi_a,
\]

the real carrier is

\[
(V_{16}\otimes K)
\oplus
(\overline V_{16}\otimes\overline K).
\]

This exists for every multiplicity triple \((n_0,n_1,n_2)\).  CPT alone
does not imply \(n_1=n_2\) on the particle half.  That equality follows only
after imposing the stronger particle self-conjugacy

\[
K\cong\overline K.
\]

Any earlier statement that “reality forces the charged-sector
multiplicities to agree” must be read in this stronger, particle-self-dual
sense, not as a consequence of physical CPT completion.

### 6.5 Majorana blocks

A constant finite Majorana matrix does not automatically preserve the
balanced bundle.  It changes \(V_{16}\) to \(\overline V_{16}\) while the
geometric spin\(^{c}\) coefficient must change simultaneously.  A global
Majorana term therefore requires a zero-order bundle map in the appropriate
Hom line,

\[
T_{ab}:
S_{\mathfrak s_a}
\longrightarrow
S_{\overline{\mathfrak s_b}},
\]

with the required character and real-structure compatibility.  This is
where the dressed-\(\Delta\) operator data enter.  The real graded carrier
alone does not construct that map or prove it nondegenerate.

### 6.6 Two gradings

The APS grading \(\gamma_W\) and the physical
spacetime/internal grading are not the same object.  A genuine realization
must prove how

\[
\gamma_W,\qquad
\gamma_X,\qquad
\gamma_F,\qquad
\Gamma_{14}
\]

are related.  Positive APS chirality on the auxiliary \(W\) does not by
itself identify observed four-dimensional handedness.

---

## 7. Exact rigid-root transmission replacement

There is a coherent way to obtain an exact one-dimensional auxiliary kernel
without first proving the Wilson-side APS coercive estimate.  It replaces the
current spectral APS boundary condition by the exact transmission condition
induced from a selected smooth K3 cap.

### 7.1 Smooth lattice-polarized input

Assume:

1. \(X_a\) is a smooth Kähler K3 surface split smoothly as
   \[
   X_a=W\cup_M P
   \]
   along the cutting hypersurface, and the unmodified Kähler metric is
   retained on both pieces;
2. \(E_a\to X_a\) is a holomorphic Hermitian line with
   \[
   c_1(E_a)=u_a,\qquad u_a^2=-2;
   \]
3. the spin\(^{c}\) determinant is \(E_a^2\), so its characteristic class
   is
   \[
   c_a=2u_a,\qquad c_a^2=-8;
   \]
4. either \(E_a\) or \(E_a^{-1}\) is the line of a rigid effective
   \((-2)\)-root divisor;
5. the Dirac connection is the Chern connection.

No exact product collar, round-link tangential operator, or spectral APS
identification is assumed here.  In fact an exact product Kähler collar over
the round spherical space form would force the nonzero tangent field
\(J\partial_t\) to be parallel, which is impossible on the round link.  The
theorem below is therefore a transmission theorem for the genuine
nonproduct Chern--Dirac operator.

The surfaces \(X_a\) may be one lattice-polarized K3 carrying all three root
classes or three separately selected spin\(^{c}\) problems.  In the latter
case the resulting family is still an external direct sum.

The rigidity hypothesis means, after possibly replacing \(E_a\) by its
inverse,

\[
h^0(X_a,E_a)=1,
\qquad
h^0(X_a,E_a^{-1})=0.
\]

On a K3,

\[
\chi(X_a,E_a)
=2+\frac12u_a^2
=1
\]

and Serre duality gives

\[
h^2(X_a,E_a)=h^0(X_a,E_a^{-1})=0.
\]

Therefore

\[
h^1(X_a,E_a)=0.
\]

If the inverse line is the effective one, the same calculation gives
\((h^0,h^2)=(0,1)\) and again \(h^1=0\).

Under the Kähler identification,

\[
D^+_{X_a,E_a}
=\sqrt2\left(\bar\partial_{E_a}
+\bar\partial_{E_a}^*\right),
\]

with

\[
\ker D^+_{X_a,E_a}
\cong
H^{0,0}(X_a,E_a)\oplus H^{0,2}(X_a,E_a),
\]

\[
\operatorname{coker}D^+_{X_a,E_a}
\cong H^{0,1}(X_a,E_a).
\]

Hence

\[
\boxed{
\dim\ker D^+_{X_a,E_a}=1,
\qquad
\operatorname{coker}D^+_{X_a,E_a}=0.
}
\]

This is stronger than the closed index calculation: it determines the two
closed Dolbeault dimensions separately.

### 7.2 Cap transmission boundary condition

Let

\[
\Lambda^+_{P,a}
\subset H^{1/2}(M,S^+_M\otimes\ell_a)
\]

be the positive-chiral Cauchy-data space of the cap operator, and let
\(\mathfrak j\) denote the boundary orientation/Clifford identification from
the cap side to the \(W\) side.  Define

\[
\operatorname{Dom}D^{+,{\rm tr}}_{W,a}
=
\left\{
\psi\in H^1(W,S^+_{\mathfrak s_a}):
r_W\psi\in\mathfrak j\Lambda^+_{P,a}
\right\}.
\]

This is the exact transmission boundary condition: a \(W\)-solution is
admitted precisely when its boundary value is the trace of a harmonic cap
solution with which it can be glued.

The Calderón projector is a zeroth-order pseudodifferential projection also
for this nonproduct operator.  Its range defines an elliptic Fredholm
boundary condition.  With \(\omega\) the Green boundary pairing, the standard
adjoint Calderón identity is

\[
\left(\mathfrak j\Lambda^+_{P,a}\right)^{\perp_\omega}
=\mathfrak j\Lambda^-_{P,a}.
\]

### Theorem 7.1 — rigid-root transmission kernel

Under the hypotheses of Section 7.1,

\[
\boxed{
\ker D^{+,{\rm tr}}_{W,a}
\cong
\ker D^+_{X_a,E_a}
\cong\mathbb C,
}
\]

and

\[
\boxed{
\operatorname{coker}D^{+,{\rm tr}}_{W,a}
\cong
\operatorname{coker}D^+_{X_a,E_a}
=0.
}
\]

#### Proof

Restriction sends a closed harmonic spinor on \(X_a\) to a harmonic
spinor on \(W\) whose trace lies in
\(\mathfrak j\Lambda^+_{P,a}\).

Conversely, let \(\psi_W\) lie in
\(\ker D^{+,{\rm tr}}_{W,a}\).  By definition of the cap Cauchy-data space,
there is a harmonic cap spinor \(\psi_P\) with the matching trace.  Boundary
unique continuation makes this cap extension unique.  The pair
\((\psi_W,\psi_P)\) glues to a weak closed harmonic spinor, which is smooth
by elliptic transmission regularity.  Restriction and gluing are inverse.
Thus the positive kernels are isomorphic.

The displayed Green-form identity identifies the adjoint domain with the
negative-chiral cap transmission space.  Repeating the same argument for the
adjoint identifies

\[
\ker\left(D^{+,{\rm tr}}_{W,a}\right)^*
\cong
\ker D^-_{X_a,E_a}.
\]

The right side is the closed cokernel and vanishes by the Dolbeault
calculation.  Fredholm duality gives the claimed Wilson-side cokernel
vanishing. \(\square\)

This theorem is an exact kernel-level gluing theorem, not merely APS index
additivity.

### 7.3 Comparison with the current spectral APS domain

The current operator uses the spectral boundary space

\[
L^+_{\rm APS,a}
=\ker P_{\ge0}(B_a)
\]

in the stated convention.  The transmission space is

\[
L^+_{\rm tr,a}
=\mathfrak j\Lambda^+_{P,a}.
\]

The transmission theorem and the current spectral APS problem presently
refer to different operators as well as different boundary domains.  The
former uses the unmodified Kähler Chern--Dirac operator.  The latter uses a
productized collar and the audited round-link operator \(B_a\).

For any *one fixed product-type Dirac operator*, its cap Calderón projector
and the appropriate spectral APS projector have the same principal symbol
and differ by a smoothing operator.  Thus, after an independently justified
productization, those two boundary problems:

- have the same interior principal symbol;
- lie in the same Fredholm class after the relevant relative-index
  correction;
- but generally have different domains and can have different kernels and
  cokernels.

For the unmodified Kähler operator, the rigid-root theorem proves

\[
\Lambda^-_{W,a}
\cap
\mathfrak j\Lambda^-_{P,a}
=\{0\}.
\]

The current product-type APS theorem requires the different statement

\[
\Lambda^-_{W,a}
\cap
L^-_{\rm APS,a}
=\{0\}.
\]

The first does not imply the second.  Equality of their Fredholm indices
also does not imply equality of their kernel dimensions.

There are two bridges to cross: first a no-crossing theorem for deforming the
closed Kähler Chern--Dirac operator to the required product/round-collar
operator, and then a boundary-domain comparison for that fixed product
operator.  The latter admits three exact routes:

1. **No-crossing path.**  Construct a continuous path of elliptic boundary
   spaces \(L^-_t\) from
   \(\mathfrak j\Lambda^-_{P,a}\) to \(L^-_{\rm APS,a}\) and prove
   \[
   \Lambda^-_{W,a}\cap L^-_t=\{0\}
   \quad\text{for every }t.
   \]
   A vanishing total Maslov index or spectral flow is not enough by itself,
   because crossings can cancel.
2. **Quantitative projector estimate.**  Use a bounded right inverse for the
   surjective transmission problem and prove that the smoothing difference
   between the two boundary projectors is smaller than the corresponding
   open-surjectivity threshold.
3. **Long-neck estimate.**  Insert a product cylinder and use the nonzero
   boundary spectral gap to prove exponential convergence of the cap
   Calderón space to the appropriate APS spectral space, with a quantitative
   bound strong enough to preserve adjoint injectivity.

Only the metric/connection no-crossing bridge together with one of these
three boundary bridges would transfer the exact transmission theorem to the
current spectral APS operator.  Without both, the transmission theorem
defines a different, cap-dependent boundary-value problem.

### 7.4 Does the replacement give a physical family theorem?

It gives a coherent **auxiliary actual-kernel theorem**:

\[
\ker D^{+,{\rm tr}}_{W,a}\cong\mathbb C
\]

for each rigid root.  It does not by itself give a physical family theorem.
Four qualifications remain.

1. The present v94 selection is at a collapsed ADE wall.  A smooth
   lattice-polarized chamber, polarization, root orientation and Chern
   connection are new geometric data until derived.
2. The cap transmission condition is nonlocal from the viewpoint of \(W\):
   it remembers the entire cap Calderón projector.  It is natural for
   cutting/gluing, but is not the current local spectral APS prescription.
3. The three root lines are still separate coefficient problems.  The
   no-cover theorem remains valid, so their direct sum is external.
4. An auxiliary K3 harmonic spinor is not automatically a physical
   four-dimensional \(Y^{14}\) matter field.  The realization conditions
   P1--P9 below remain necessary.

### 7.5 Combination with boundary Haar descent

If each \(E_a|_M\) has the audited character \(\chi_a\), then the three
transmission Cauchy spaces pull back to the three Fourier-isotypic boundary
subspaces.  Under \(P_{\rm cov}\), the normalized Haar module selects their
regular external sum and supplies its metric:

\[
\bigoplus_a\Lambda_{P,a}^{\rm tr}
\xrightarrow{\ \oplus\mathcal P_a^{\rm tr}\ }
\bigoplus_a\ker D^{+,{\rm tr}}_{W,a}
\]

Each kernel on the right is a one-dimensional line.  Chosen unitary phase
identifications

\[
\iota_a:\ker D^{+,{\rm tr}}_{W,a}\stackrel{\sim}{\longrightarrow}
\mathbb C_{\chi_a}
\]

then identify their direct sum with
\(\chi_0\oplus\chi_1\oplus\chi_2\).  The Haar metric does not choose these
three Poisson phases, and over a parameter space the kernel lines can carry
Berry holonomy.

With the spectator coefficient,

\[
\ker
\bigoplus_a
\left(D^{+,{\rm tr}}_{W,a}\otimes1_{V_{16}}\right)
\cong
V_{16}\otimes
(\chi_0\oplus\chi_1\oplus\chi_2).
\]

This is the strongest exact auxiliary realization presently visible.  It is
still not the pushforward of one operator on a cover of \(W\), and it becomes
physical only after the full-module, real-graded and \(Y^{14}\)-operator
realization is proved.

If \(E_{16}^W\) is honestly coupled instead of using a spectator, the scalar
Dolbeault calculation no longer applies.  One must calculate the cohomology
of the sixteen weighted line summands; its index is the already audited
\(-160\) on the closed K3 in the coefficient convention.  Thus the
transmission replacement does not erase the \(V_{16}\)-twisting warning.

---

## 8. Decision tree

### Node 0 — Which “bulk” is intended?

#### Branch A: physical spacetime \(X_{\rm phys}\)

If

\[
X_{\rm phys}\simeq\mathbb R\times M,
\]

then the boundary cover has the product extension

\[
p_X:
\mathbb R\times\widetilde M
\longrightarrow
\mathbb R\times M.
\]

For a physical kinetic operator \(D_X\) whose fields and connection lift
equivariantly, one may seek the honest physical projection formula

\[
p_{X*}(p_X^*D_X)
\cong
D_X\otimes1_{\mathcal E_p^X}.
\]

This would be one actual physical cover-pushforward operator theorem and
would give a rank-three coefficient bundle.  It would not use the APS
filling index, the root-norm sectors or cokernel vanishing.  Here “three
families” is a coefficient-rank statement, not a count of \(L^2\) zero
modes of a Lorentzian operator.

**Go condition:** prove the global homogeneous branch, identify this
pushforward with the \(Y^{14}\) physical matter operator, and adopt or derive
\(P_{\rm cov}\).

**Stop condition:** if \(M\) is only a local microstructure and no global
classifying map \(X_{\rm phys}\to B\mathbb Z_3\) exists, retain only external
character labels.

#### Branch B: auxiliary Wilson complement \(W\)

The cover does not extend.  There are then three subbranches.

##### B1. Stable two-geometry realization

Push each scalar APS index to a point, impose

\[
1_{\rm APS}\mapsto[\mathcal V_{16}^{X}],
\]

and attach the physical atom on \(X_{\rm phys}\).  This gives a stable
carrier without requiring cokernel vanishing.

**Output:** a conditional \(K\)-class, not an actual kernel or operator map.

##### B2. Relative actual-kernel realization

Choose all three \(\sigma_a\), form

\[
\mathcal D_{\rm rel}^+
=\bigoplus_a(D^+_{W,a}\otimes1_{V_{16}})
\]

in the spectator branch, prove \(C_a=0\), add the CPT-conjugate blocks, and
construct the physical realization intertwiner.  The cokernel step has two
honest versions:

- retain the current spectral APS domain and prove its adjoint gap; or
- adopt the rigid-root cap transmission domain of Section 7, for which the
  actual kernel theorem is exact, and state explicitly that the boundary
  condition has changed.

Recovering the current spectral APS operator from the second version still
requires the no-crossing/projector estimate of Section 7.3.

**Output:** exactly three auxiliary kernel \(V_{16}\)'s and, conditional on
the physical intertwiner, three physical families.

**Non-output:** this remains a relative three-block operator, not a cover
pushforward.

##### B3. Honest Pati--Salam-twisted filling

Use \(D^+_{W,a}\otimes E_{16}^W\) and accept the recomputed indices

\[
(-50,-42,-36)
\]

in the coefficient convention.

**Output:** a different twisted-filling theory.

**Stop condition for the old family claim:** do not interpret it as one
positive \(V_{16}\) per sector or retain the spectator value \(16\).

#### Branch C: change the index geometry

Replace \(W\) by \(W'\) for which

\[
\delta_{\rm cov}[p]=0.
\]

Then a single cover-pushforward theorem is possible in principle, but only
after constructing:

1. the actual cover \(\widetilde W'\to W'\);
2. a deck-equivariant spin\(^{c}\) Dirac operator with product boundary;
3. an equivariant Pati--Salam coefficient which is either demonstrably a
   spectator/pullback or has a newly computed Chern character;
4. the character-wise kernel/cokernel theorem;
5. the CPT-completed real graded structure.

All APS, eta, cap, Wilson and \(\Delta\) calculations must then be recomputed.
This is a new geometric theory, not a repair internal to the present \(W\).

---

## 9. Maximal conditional relative theorem

### Theorem 9.1 — integrated relative family realization

Assume:

1. three specified product-type spin\(^{c}\) APS operators
   \(D^+_{W,a}\) with the audited boundary characters;
2. \(\operatorname{ind}D^+_{W,a}=1\) and
   \(\operatorname{coker}D^+_{W,a}=0\) for all \(a\);
3. \(P_{\rm cov}\), so the physical boundary coefficient is the normalized
   finite-cover pushforward \(p_*\mathbf1\);
4. the \(V_{16}\) factor is the external spectator coefficient, not
   \(E_{16}^W\);
5. the complete particle/CPT balanced product of Section 6;
6. a full-module-preserving physical realization which intertwines the
   relative coefficient output with the low-energy \(Y^{14}\) matter
   operator and identifies the gradings.

Then

\[
\bigoplus_a\mathcal P_a:
\bigoplus_a\Lambda_a^{\rm APS}
\stackrel{\sim}{\longrightarrow}
\bigoplus_aK_a,
\qquad
K_a:=\ker D^+_{W,a},
\]

is an actual rank-three relative solution correspondence.  After choosing
unitary phase identifications
\(\iota_a:K_a\to\mathbb C_{\chi_a}\), its target is isomorphic to
\(\chi_0\oplus\chi_1\oplus\chi_2\), and the particle
kernel of the external product is

\[
\boxed{
\ker\mathcal D_{\rm rel}^+
\cong
V_{16}\otimes
(\chi_0\oplus\chi_1\oplus\chi_2).
}
\]

Its CPT completion is the balanced real graded carrier

\[
\left[
V_{16}\otimes K_{\rm reg}
\right]
\oplus
\left[
\overline V_{16}\otimes\overline K_{\rm reg}
\right].
\]

This theorem gives exactly three physical Pati--Salam particle atoms only
through assumption 6.  It does not produce a cover of \(W\), and assumptions
3 and 6 are not consequences of the scalar APS index.

### Proof

Assumption 2 and index one give \(\dim K_a=1\).  The trace/Poisson maps
identify these lines with the APS-compatible Cauchy spaces.  Assumption 3
selects their regular external sum and supplies its Haar metric.  Since the
\(V_{16}\) coefficient is constant, finite tensor exactness gives

\[
\ker(D^+_{W,a}\otimes1_{V_{16}})
=K_a\otimes V_{16}.
\]

External direct-sum additivity gives the displayed particle kernel.
Assumption 5 supplies the conjugate blocks and real structure, and assumption
6 supplies the physical interpretation.  The no-cover theorem remains
untouched. \(\square\)

### Stable version

If assumption 2 is weakened to the known index-one theorem, the conclusion
survives only as

\[
[V_{16}]\otimes
(\chi_0+\chi_1+\chi_2)
\]

in the particle index/vertical-module \(K\)-group.  The actual positive
kernel has dimension

\[
16\left(3+\sum_ar_a\right),
\]

and its self-adjoint completion contains the corresponding adjoint sectors.

---

## 10. What would count as a genuine physical boundary-to-bulk map?

A Poisson map into an auxiliary K3 complement is mathematically genuine but
not yet physically genuine.  A physical theorem must supply all of the
following typed data.

### P1. One declared ontology

State whether:

- \(W\) is an internal/fibre geometry of the physical \(Y^{14}\) operator;
- \(W\) is only an auxiliary index completion;
- or a correspondence/cobordism relates \(W\) to \(X_{\rm phys}\).

In the current programme it is auxiliary.  Therefore equality of the two
Dirac operators cannot be assumed.

### P2. A selected physical boundary module

Prove or assume that physical matter uses

\[
\mathcal E_{16,p}
=\Gamma(V_{16}^M)\widehat\otimes_{C(M)}\mathcal E_p,
\]

rather than evaluation in one character sector or a sum over disconnected
backgrounds.  Require the canonical deck implementation to fix the GNS
vector \([1]\).  This is the exact covariant content of \(P_{\rm cov}\).

### P3. A fixed unbounded relative operator

Display \(g_W,A_a\), both APS domains, the exact external or twisted
\(V_{16}\) coefficient, and the operator on the real balanced carrier.
Topological spin\(^{c}\) classes alone are insufficient.

### P4. Actual low-energy coefficient spaces

Either prove \(C_a=0\), or construct a local equivariant mass pairing which
removes all index-zero pairs.  A virtual index class is not an actual
low-energy species space.

### P5. An actual complete vertical module

Construct an actual bundle and action

\[
\mathcal A_+
\cong\operatorname{End}(\mathcal V_{16}^{X})
\curvearrowright\mathcal E_{\rm P}^{X},
\]

so that

\[
\mathcal E_{\rm P}^{X}
\cong\mathcal V_{16}^{X}\otimes K.
\]

Equality in a stable \(K\)-group does not supply this action or its operator.

### P6. A correctly typed realization intertwiner

The finite APS kernel should first become a physical coefficient bundle, for
example on the homogeneous branch

\[
\mathcal K_{\rm APS}^{X}
=
\bigoplus_a
\underline{K_a}_{\,X}\otimes\ell_a^X.
\]

One then needs a fibrewise full-module map

\[
\Theta:
\mathcal V_{16}^{X}\otimes\mathcal K_{\rm APS}^{X}
\longrightarrow
\mathcal E_{\rm matter,P}^{Y^{14}}
\]

and the induced map on spacetime spinor sections.  It must intertwine the
Pati--Salam/Clifford action, inner product and deck labels.

A bare map

\[
\bigoplus_aK_a\otimes V_{16}
\longrightarrow\mathcal H_{\rm matter}^{Y^{14}}
\]

is otherwise under-typed: the left side is a finite coefficient space while
the right side is a spacetime field Hilbert space.

### P7. Operator, not only symbol, matching

At minimum prove an effective operator identity of the form

\[
\Theta^{-1}D_{Y^{14}}^{\rm low}\Theta
=
D_{X}^{\rm gauge}\otimes1_{\mathcal K_{\rm APS}}
+\gamma_X\otimes D_F^{\rm eff}
\]

on specified domains, or prove the corresponding equality of low-energy
quadratic forms and spectral projections.  Matching only the boundary
principal symbol cannot transport the filling index: replacing \(W\) by
\(W\#K3\) leaves the boundary symbol fixed and changes the index.

### P8. Grading and CPT compatibility

Prove compatibility with:

\[
J,\qquad
\gamma_W,\qquad
\gamma_X,\qquad
\gamma_F,\qquad
\Gamma_{14},
\]

including the particle polarization used for the family count.  Include the
conjugate spin\(^{c}\) blocks and \(\overline V_{16}\); do not impose a real
structure on bare \(V_{16}\).

### P9. Physical normalization and decoupling

Derive why one APS index unit maps to one physical atom, normalize the
kinetic term positively, and show that any extra kernel/cokernel pairs are
massive or absent.  The stable normalization

\[
1_{\rm APS}\mapsto[\mathcal V_{16}^{X}]
\]

is precisely the statement to be proved, not a consequence of Morita
uniqueness after it is assumed.

Only a construction satisfying P1--P9 should be called a physical
boundary-to-bulk map.  The existing Poisson maps satisfy the auxiliary
solution part of P3--P4; the boundary Haar correspondence satisfies P2 once
\(P_{\rm cov}\) is adopted.  The cross-geometry operator realization,
normalization and grading identification remain open.

---

## 11. Convention and claim conflicts requiring correction

### C1. The symbol \(X\)

Some earlier notes use \(X\) for the closed K3 completion and others for
Lorentzian spacetime.  Use

\[
\overline X_{\rm idx}
\quad\text{and}\quad
X_{\rm phys}
\]

throughout.  Otherwise a boundary-to-\(W\) Poisson map can be mistaken for a
map into physical spacetime.

### C2. Coefficient line versus determinant line

If a spin\(^{c}\) spinor is written as a spin bundle twisted by \(E_a\), its
determinant is \(E_a^2\).  On boundary \(\mathbb Z_3\), multiplication by two
is character inversion.  In the bulk it also quadruples the square.  The
conventions are interchangeable only for boundary labels, not for the
twisted APS index.

Every formula must say whether \(a\) labels:

- the spinor coefficient line;
- the determinant line;
- or a relabelled inverted boundary generator.

### C3. Deck character versus gauge Wilson character

The deck quotient \(T^*/Q_8\) and the Pati--Salam/colour Wilson subgroup are
not the same group.  Their boundary characters may fuse as

\[
(a,c)\longmapsto a+c
\]

with anti-diagonal kernel.  This compatibility does not create an interior
deck action, a sum over \(a\), or a common bulk cover.

### C4. Fixed-character and regular branches

Three modes of one fixed-character problem carry \(3\chi_a\), not

\[
\chi_0+\chi_1+\chi_2.
\]

The inert-copy branch and the regular branch are inequivalent physical
models.  Calculations performed in one cannot be used as selection theorems
for the other.

### C5. Spectator and honestly twisted \(V_{16}\)

The round-two real graded product and the Gate-340 virtual
\(3V_{16}\) formula are valid for

\[
D_{W,a}\otimes1_{V_{16}}.
\]

They must not be cited for

\[
D_{W,a}\otimes E_{16}^W.
\]

The latter has the round-four indices \((-50,-42,-36)\) and closed index
\(-160\) per sector in the coefficient convention.

### C6. “The entire kernel localizes”

The monolith statement near
`sm_from_lorentzian_metrics_standalone_clean.tex:6479` is stronger than the
proved gluing theorem.  Cap kernel/cokernel vanishing localizes the
**index**.  It does not prove \(C_a=0\) on \(W\) or identify the entire
closed kernel with the Wilson-side APS kernel.

### C7. Reality and charged multiplicities

`family_boundary_bulk_map.md` states that reality forces equality of the
charged-pair multiplicities.  The later particle/CPT audit sharpens this:
physical CPT sends \(K\) to a separate \(\overline K\) and allows arbitrary
particle multiplicities.  Equality \(n_1=n_2\) follows only if inversion is
also imposed within the particle coefficient, \(K\cong\overline K\).

### C8. “Correct reality” of the boundary \(V_{16}\) pushforward

The boundary projection formula is correct on the particle module, but KO
reality is inherited only after using the full one-family

\[
V_{16}\oplus\overline V_{16}
\]

and the conjugate boundary coefficient.  Bare chiral \(V_{16}\) is not a real
Pati--Salam module.

### C9. APS chirality versus physical Weyl chirality

The index uses auxiliary four-dimensional APS chirality.  The physical
\(14\)-dimensional decomposition already correlates spacetime and vertical
chirality.  An explicit product-grading theorem is required before one is
identified with the other.

### C10. Stable class versus actual operator

The stable formula

\[
\Phi_{\rm st}(\chi_a)
=[\mathcal V_{16}^{X}\otimes\ell_a^X]
\]

does not construct an actual full-module bundle, select a line in an
index-one kernel, or intertwine \(D_{W,a}\) with \(D_{Y^{14}}\).  The
common-\(K\) Morita theorem applies only after the actual global matrix
algebra and module are realized.

### C11. Later unconditional “three-generation” wording

The action-level phrase “\(\chi^\alpha\), \(\alpha=1,\ldots,48\), the three
generations” and the headline “unique physical solution \(n_{16}=3\)” in the
monolith must be read conditionally.  The detailed proof correctly says
that Hosotani stability leaves \(n_{16}\in\{2,3\}\), and that choosing
\(n_{16}=3\) additionally uses \(A_{\rm reg}/G_{\rm ind}\), now compressed
to \(P_{\rm cov}\) plus the physical realization bridge.

### C12. The real index of the honestly twisted theory

The CPT-completed self-adjoint index is zero.  This does not restore the
spectator particle index or cancel the \(-160\) warning.  The relevant
comparison is between the chosen particle-block indices before CPT
completion.

---

## 12. Research and paper decision

There are two coherent paper architectures.

### Architecture I — physical cover coefficient, APS as a consistency ledger

On the homogeneous physical branch, construct the product cover of
\(X_{\rm phys}\) and prove

\[
p_{X*}(p_X^*D_X)
\cong D_X\otimes1_{\mathcal E_p^X}
\]

inside the actual \(Y^{14}\) matter Hilbert space.  Use the Haar
correspondence to supply the generation coefficient, and use the
\(14\)-dimensional Clifford theorem to supply \(V_{16}\).  Retain the three
APS root sectors as a compatible topological/index ledger, not as the
physical origin of the three coefficient copies.

This is the cleanest route if the goal is one physical operator.  It avoids
the unresolved Wilson cokernel and the \(-160\) twisted-filling problem.
Its honest remaining premise is \(P_{\rm cov}\), together with the global
homogeneous physical cover and \(Y^{14}\) operator identification.

### Architecture II — relative APS realization

Keep the three scalar APS blocks as the generation coefficients.  Then the
paper must:

1. call the construction a relative external three-block operator;
2. either prove the Wilson spectral-APS adjoint coercive estimates, or replace
   the domain by the rigid-root cap transmission condition and use Theorem
   7.1; if the latter is chosen, do not describe it as a proof for the old APS
   domain without the additional smoothing/no-crossing estimate;
3. use only the spectator \(V_{16}\) external product for the \(3V_{16}\)
   claim;
4. construct the CPT-balanced real graded product;
5. state \(P_{\rm cov}\) and the index-to-matter/operator realization
   explicitly.

This preserves the APS interpretation but cannot become one bulk-cover
pushforward theorem on the present \(W\).

### Architecture III — honest one-geometry twisted filling

If the Pati--Salam cocharacter bundle is required to live on the same
auxiliary filling operator, the old family claim must be abandoned and the
indices \((-50,-42,-36)\) treated as the starting data of a new theory.
One must then explain the large opposite-chirality excess, reconstruct the
physical particle polarization, and recompute the family selection problem.

### Recommended stop/go criterion

Do not continue trying to prove that the present boundary cover secretly
extends over \(W\); that route is closed by
\(\delta_{\rm cov}[p]\ne0\).  Do not insert \(E_{16}^W\) into a spectator
index formula.

Proceed with an actual-kernel theorem only after fixing a definite
unperturbed \((g_W,A_a)\).  If a uniform adjoint gap can be proved, the
relative kernel lines close.  If not, either derive an allowed mass pairing
or demote the APS result to a stable index ledger.

Most importantly, choose whether generation number is:

- the rank of the physical Haar-pushforward coefficient on
  \(X_{\rm phys}\); or
- the number of exact auxiliary APS kernel lines transferred by an explicit
  two-geometry realization.

The current documents sometimes use both at once.  They are compatible
only after the maximal conditional theorem above; neither derives the other.

---

## 13. Source anchors

The integrated verdict uses:

- `interface_work/family_boundary_bulk_map.md`: the cover/line/spin\(^{c}\)
  distinction, Calderón/Poisson functor, conditional kernel theorem and
  no-cover theorem;
- `RELATIVE_APS_GENERATION_OPERATOR_GATE_v94.md`: the external relative
  operator and kernel-versus-index endpoint;
- `PHYSICAL_HAAR_PUSHFORWARD_CORRESPONDENCE_GATE_v94.md`: the normalized
  boundary expectation, rank-three Hilbert module and projection formula;
- `interface_work/proof_round2/wilson_cokernel_vanishing.md`: the
  underdetermination theorem and exact coercivity/transversality criteria;
- `interface_work/proof_round2/real_graded_family_product.md`: the
  undoubled-reality obstruction and minimal CPT-balanced product;
- `interface_work/proof_round3/family_selection_endpoint.md`: the
  particle/CPT distinction and the failure of a kernel-to-physical
  realization theorem;
- `interface_work/proof_round4/stable_physical_realization.md`: the
  two-geometry push-to-point/attach-\(V_{16}\) candidate and normalization
  no-go;
- `interface_work/proof_round4/twisted_ps_aps_index.md`: the honest
  cocharacter-twisted indices and coefficient/determinant convention fork;
- `interface_work/proof_round5/common_clifford_family_coefficient.md`: the
  actual full-module common-\(K\) theorem and its stable-versus-actual caveat;
- `sm_from_lorentzian_metrics_standalone_clean.tex`, especially the
  two-four-manifold remark, no-interior-cover theorem, corrected sector
  ledger, regular-pushforward obstruction and \(14\)-dimensional Clifford
  decomposition.
