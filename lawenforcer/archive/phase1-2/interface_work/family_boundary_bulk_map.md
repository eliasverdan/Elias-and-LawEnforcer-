# Physical family boundary-to-bulk map

## Purpose and verdict

This note isolates the strongest rigorous map presently available from the
\(E_6\)/binary-tetrahedral boundary data to bulk fermion spaces, and then
states exactly what must be added before those spaces may be called three
physical Pati--Salam families.

The short verdict is:

\[
\boxed{
\begin{gathered}
\text{boundary character family}
\;\longrightarrow\;
\text{three relative APS index classes}
\quad\text{is established},\\[2mm]
\text{boundary character family}
\;\longrightarrow\;
\text{three nonzero positive-chiral bulk kernel spaces}
\quad\text{follows already from index }+1,\\[2mm]
\text{those kernels are exactly one-dimensional}
\quad\text{iff } \operatorname{coker}D^+_{W,a}=0,\\[2mm]
\text{three exact bulk kernel lines}
\;\longrightarrow\;
3\,V_{16}
\quad\text{requires regular-sector selection, an external product,}\\
\text{and a physical realization map.}
\end{gathered}}
\]

There is no single bulk-cover pushforward realizing the three character
operators. The canonical boundary cover does not extend over the
index-carrying Wilson complement \(W\). Consequently the strongest possible
construction in the current geometry is a **relative external direct sum**,
not the pushforward of one untwisted Dirac operator on a threefold bulk cover.

The essential distinction is between four statements:

1. three boundary characters exist;
2. three APS problems exist and each has index one;
3. each APS problem has exactly one positive-chiral zero mode;
4. the three zero modes are the generation multiplicity space of the same
   Pati--Salam \(16\).

The current framework establishes 1 and, on the selected root-norm branch, 2.
Because the index is \(+1\), statement 2 already implies at least one actual
positive-chiral zero mode in every selected block. The open analytic problem
on \(W\) is whether each block has **exactly** one such mode and no
opposite-chirality partner. Statement 4 is a physical product/selection
statement, not a consequence of index theory.

---

## 1. Geometric and spectral data

### 1.1 The \(E_6\) cap and its boundary

Let \(P=P_{E_6}\) be the negative-definite \(E_6\) plumbing, regarded either
as a compact plumbing or as a compact truncation of its ALE hyper-Kähler
completion. Its oriented boundary is

\[
 M=\partial P \cong S^3/T^*,
\]

where \(T^*\) is the binary tetrahedral group. The relevant finite groups and
cohomology are

\[
 T^*/Q_8\cong \mathbb Z_3=:G,\qquad
 H_1(M;\mathbb Z)\cong H^2(M;\mathbb Z)_{\mathrm{tors}}
 \cong A_{E_6}\cong\mathbb Z_3.
\]

The quotient \(T^*\twoheadrightarrow G\) defines the canonical free cover

\[
 p:\widetilde M=S^3/Q_8\longrightarrow M=S^3/T^*.
\]

Write

\[
 \widehat G=\{\chi_0,\chi_1,\chi_2\},\qquad
 \chi_a(g)=\omega^a,\qquad \omega=e^{2\pi i/3},
\]

and let \(\ell_a\to M\) be the corresponding flat Hermitian line. Then

\[
 p_*\mathbf 1\cong \ell_0\oplus\ell_1\oplus\ell_2.
\]

This regular rank-three local system is canonically **available** on the
boundary. Geometry alone does not say that it, rather than one \(\ell_a\), is
the physical fermion coefficient.

### 1.2 The Wilson complement

Let \(X\) be the selected K3-type spin\(^{c}\) completion and put

\[
 W=\overline{X\setminus P},\qquad \partial W=-M.
\]

The sector-family construction supplies, under the crepant-ADE and
root-norm selection hypotheses, three global characteristic classes

\[
 c_a=2u_a,\qquad u_a^2=-2,\qquad c_a^2=-8,
\]

whose boundary discriminant images run through the three elements of
\(H^2(M;\mathbb Z)\cong\mathbb Z_3\). Let \(\mathfrak s_a\) denote the
corresponding restrictions to \(W\), labelled so that the boundary spinor
coefficient has character \(\chi_a\).

There is a harmless convention issue here. If a spin\(^{c}\) structure is
written as a spin structure twisted by a line \(E_a\), then its determinant
line is \(E_a^2\). Multiplication by two is inversion on \(\mathbb Z_3\), so
the coefficient-line and determinant-line labels differ at most by
\(a\mapsto-a\). Nothing below depends on this choice.

### 1.3 Exact boundary and cap data

For the round spherical boundary and the audited twists,

\[
 \ker B_a=0\qquad(a=0,1,2),
\]

with exact eta values

\[
 \eta(B_0)=\frac{167}{144},\qquad
 \eta(B_1)=\eta(B_2)=-\frac{25}{144},\qquad
 \rho(B_{1,2},B_0)=-\frac43.
\]

The cap problems obey

\[
 \ker D^+_{P,a,\mathrm{APS}}
 =\operatorname{coker}D^+_{P,a,\mathrm{APS}}=0.
\]

Since \(\sigma(X)=-16\), the closed spin\(^{c}\) index in each selected
root-norm sector is

\[
 \operatorname{ind}D^+_{X,a}
 =\frac{c_a^2-\sigma(X)}8
 =\frac{-8+16}{8}=1.
\]

APS gluing and the vanishing cap index therefore give

\[
 \boxed{\operatorname{ind}D^+_{W,a,\mathrm{APS}}=1
 \quad(a=0,1,2).}
\]

This is an **index localization** statement. Cap kernel/cokernel vanishing
does not imply cokernel vanishing on \(W\).

### 1.4 Boundary Wilson-character gluing

The primitive Wilson line and the primitive APS boundary line agree up to
inversion,

\[
 L_{\mathrm{idx}}|_M\cong \ell_W^{\pm1}.
\]

The deck and colour groups are not identified. On a boundary component with
deck character \(a\) and colour/Wilson character \(c\), the operator sees the
fused character

\[
 G_{\mathrm{deck}}\times G_{\mathrm{colour}}
 \longrightarrow G_{\mathrm{fused}},\qquad
 (a,c)\longmapsto a+c,
\]

whose kernel is anti-diagonal. This establishes compatibility of the two
boundary data sets, but it supplies neither a sum over \(a\) nor a bulk deck
action.

---

## 2. Extension is three different questions

It is important not to conflate extension of the cover, extension of a
complex line, and extension of a spin\(^{c}\) problem.

### Definition 2.1: cover extension

The cover \(p\) is classified by a primitive class

\[
 [p]\in H^1(M;\mathbb Z_3).
\]

It extends over \(W\) exactly when

\[
 [p]\in\operatorname{im}\bigl(H^1(W;\mathbb Z_3)
 \longrightarrow H^1(M;\mathbb Z_3)\bigr),
\]

equivalently when its connecting obstruction vanishes:

\[
 \delta_{\mathrm{cov}}[p]=0
 \quad\text{in }H^2(W,M;\mathbb Z_3).
\]

For the current Wilson complement,

\[
 \boxed{\delta_{\mathrm{cov}}[p]\ne0.}
\]

Thus no free threefold cover of \(W\) restricts to \(p\).

### Definition 2.2: line-bundle extension

A flat boundary line \(\ell_a\) extends as a possibly non-flat complex line
over \(W\) exactly when

\[
 c_1(\ell_a)\in
 \operatorname{im}\bigl(H^2(W;\mathbb Z)\longrightarrow
 H^2(M;\mathbb Z)\bigr),
\]

or equivalently

\[
 \delta_{\mathrm{line}}c_1(\ell_a)=0
 \quad\text{in }H^3(W,M;\mathbb Z).
\]

Nonextension of the principal \(\mathbb Z_3\)-cover does **not** imply
nonextension of its associated torsion line as a non-flat bulk line. The
selected global classes \(u_a\) provide the needed individual bulk
extensions in the sector-family construction.

### Definition 2.3: spin\(^{c}\) extension datum

A spin\(^{c}\) APS extension datum for \(\ell_a\) is a tuple

\[
 \sigma_a=(\mathfrak s_a,S^\pm_a,A_a,g_W),
\]

where:

1. \(\mathfrak s_a\) is a spin\(^{c}\) structure on \(W\);
2. the induced boundary spinor bundle is, up to the fixed convention,
   \(S_M\otimes\ell_a\);
3. \(A_a\) is a unitary connection agreeing with the flat connection on a
   collar of \(M\);
4. \(g_W\) and all coefficient data are of product type on that collar.

After one spin\(^{c}\) extension is fixed, other extensions form a torsor
under the appropriate subgroup of \(H^2(W;\mathbb Z)\), and the determinant
class changes by twice that subgroup. Boundary data therefore does not select
a unique bulk operator.

### Consequence

The current geometry permits three separately chosen spin\(^{c}\) APS
problems but forbids interpreting them as Fourier components of one
untwisted operator on a bulk cover:

\[
\boxed{
\text{individual non-flat spin\(^{c}\) extensions: available;}
\qquad
\text{one extending deck cover: impossible.}}
\]

---

## 3. The boundary and bulk categories

### Definition 3.1: boundary character category

Let \(\mathcal B_G\) be the finite semisimple Hermitian category whose objects
are

\[
 E=\bigoplus_{a=0}^2 \mathbb C^{n_a}\otimes\ell_a,
\qquad n_a\in\mathbb N_0,
\]

and whose morphisms are parallel unitary-module maps. Equivalently,
\(\mathcal B_G\simeq\operatorname{Rep}_{\mathrm{fd}}(G)\). Every morphism is
block diagonal:

\[
 T=\bigoplus_{a=0}^2T_a,\qquad
 T_a:\mathbb C^{n_a}\to\mathbb C^{m_a}.
\]

The regular object is

\[
 R_G=p_*\mathbf1
 \cong\ell_0\oplus\ell_1\oplus\ell_2.
\]

### Definition 3.2: chosen relative APS realization

A relative APS realization is a choice

\[
 \sigma=\{\sigma_0,\sigma_1,\sigma_2\}
\]

of one extension datum for each simple boundary line. It defines

\[
 D^+_{\sigma(E)}
 :=
 \bigoplus_{a=0}^2
 \left(1_{\mathbb C^{n_a}}\otimes D^+_{W,a}\right)
\]

with block APS boundary condition

\[
 P_{\mathrm{APS}}(E)
 =\bigoplus_{a=0}^2
 \left(1_{\mathbb C^{n_a}}\otimes P_{\ge0}(B_a)\right).
\]

This is an external biproduct of different spin\(^{c}\) problems. It is not
the pushforward of one operator on a cover of \(W\).

### Definition 3.3: virtual and actual functors

Set

\[
 K_a:=\ker D^+_{W,a,\mathrm{APS}},\qquad
 C_a:=\operatorname{coker}D^+_{W,a,\mathrm{APS}}
 \cong\ker\bigl(D^+_{W,a,\mathrm{APS}}\bigr)^*.
\]

The virtual index functor is

\[
 \mathcal I_\sigma(E)
 =
 \bigoplus_{a=0}^2
 \mathbb C^{n_a}\otimes
 \bigl([K_a]-[C_a]\bigr)\otimes\chi_a.
\]

The actual positive-kernel functor is

\[
 \mathcal K_\sigma(E)
 =
 \bigoplus_{a=0}^2
 \mathbb C^{n_a}\otimes K_a\otimes\chi_a,
\]

and acts on a morphism \(T=\oplus T_a\) by

\[
 \mathcal K_\sigma(T)
 =\bigoplus_a T_a\otimes1_{K_a}.
\]

The \(G\)-action in these formulas is a **boundary-transported character
label**, not an action by diffeomorphisms of \(W\).

### Definition 3.4: the actual trace/Poisson boundary-to-bulk map

Let \(\mathfrak C_a\) be the Calderón projector of \(D^+_{W,a}\), and let

\[
 \Lambda_a^{\mathrm{APS}}
 :=
 \operatorname{ran}\mathfrak C_a
 \cap\ker P_{\ge0}(B_a)
 \subset H^{1/2}(M,S_M\otimes\ell_a)
\]

be the APS-compatible Cauchy-data space, with the evident change of sign if
the opposite APS convention is used. Boundary restriction and the Poisson
solution operator give mutually inverse maps

\[
 \tau_a:
 K_a\stackrel{\cong}{\longrightarrow}\Lambda_a^{\mathrm{APS}},
 \qquad
 \mathcal P_a:
 \Lambda_a^{\mathrm{APS}}\stackrel{\cong}{\longrightarrow}K_a,
\]

\[
 \tau_a\mathcal P_a=1_{\Lambda_a^{\mathrm{APS}}},
 \qquad
 \mathcal P_a\tau_a=1_{K_a}.
\]

Thus \(\mathcal P_a\) is the literal boundary-to-bulk map. Its source is not
the whole character-line section space and not an abstract vector labelled
only by \(a\); it is the finite-dimensional subspace of boundary data that
lies simultaneously in the Calderón range and the APS-allowed spectral
subspace. Determining that subspace already uses the bulk operator.

For a general object \(E=\oplus_a\mathbb C^{n_a}\otimes\ell_a\), set

\[
\Lambda_\sigma(E)
=\bigoplus_a\mathbb C^{n_a}\otimes\Lambda_a^{\mathrm{APS}},
\qquad
\mathcal P_\sigma(E)
=\bigoplus_a1_{\mathbb C^{n_a}}\otimes\mathcal P_a.
\]

Then

\[
\mathcal P_\sigma:\Lambda_\sigma
\stackrel{\cong}{\Longrightarrow}\mathcal K_\sigma,
\qquad
\tau_\sigma:\mathcal K_\sigma
\stackrel{\cong}{\Longrightarrow}\Lambda_\sigma
\]

are inverse natural isomorphisms. This is the strongest functorial
boundary-to-bulk statement: it sends **APS-compatible Cauchy data** to actual
solutions. A functor from character labels alone still requires the chosen
bulk realization \(\sigma\).

### Proposition 3.5: the established virtual functor

For the selected sector family,

\[
 \mathcal I_\sigma(\ell_a)=\chi_a,
\]

and hence

\[
 \mathcal I_\sigma(E)=
 \sum_{a=0}^2n_a\chi_a
\quad\text{in }R(G).
\]

In particular,

\[
 \mathcal I_\sigma(R_G)
 =\chi_0+\chi_1+\chi_2.
\]

This is the rigorous content of the regular **index ledger**. It does not say
that \(R_G\) is the physical input object, nor that
\(\mathcal K_\sigma(R_G)\) has dimension three.

#### Proof

The collar and APS conditions make each \(D^+_{W,a}\) Fredholm. The selected
closed K3 class has index one, the matching \(E_6\) cap has index zero, and
the boundary operator has no kernel, so APS gluing gives
\(\operatorname{ind}D^+_{W,a}=1\). Additivity under external direct sums and
character decoration give the formula. \(\square\)

---

## 4. Exact analytic hypotheses

The following hypotheses separate standard Fredholm input from genuinely
open work.

### \(H_{\mathrm{ext}}\): coherent individual extensions

For every \(a\), choose a spin\(^{c}\) structure and connection
\(\sigma_a\) restricting to the required boundary character, with the
root-norm class \(c_a^2=-8\). The three choices need not arise from a cover,
but they must be fixed coherently enough to define the external direct sum.

**Current status:** individual selected classes are supplied by the
sector-family construction; uniqueness or a canonical choice is not proved.

### \(H_{\mathrm{APS}}\): Fredholm boundary problem

\(W\) is compact with smooth boundary, all data are product type in a collar,
and \(B_a\) is self-adjoint. Use the exact spectral projector
\(P_{\ge0}(B_a)\).

**Current status:** satisfied for the fixed audited geometry. The exact
boundary kernels vanish.

### \(H_{\mathrm{ind}}\): index-one localization

\[
 \operatorname{ind}D^+_{W,a,\mathrm{APS}}=1
 \quad\text{for all }a.
\]

**Current status:** established under the crepant-ADE/root-norm sector
selection and cap-transparency hypotheses.

### \(H_{\mathrm{cok}}\): Wilson-complement adjoint vanishing

\[
 C_a=\operatorname{coker}D^+_{W,a,\mathrm{APS}}=0
 \quad\text{for all }a.
\]

Equivalently, the complementary-APS adjoint has no zero modes. A directly
checkable sufficient condition is a coercive estimate

\[
 \| (D^+_{W,a})^*\phi\|_{L^2}^2
 \ge \varepsilon_a\|\phi\|_{L^2}^2,
\qquad \varepsilon_a>0,
\]

for every \(\phi\) in the adjoint APS domain.

**Current status:** open. The proved cap estimate is not an estimate on
\(W\). This hypothesis is needed for the **exact multiplicity-one** claim,
not for existence of a positive-chiral zero mode: index \(+1\) already gives
\(\dim K_a\ge1\).

### \(H_{\mathrm{fam}}\): constant-rank parameter family

For a continuous or smooth parameter space \(T\), require:

1. graph-norm or norm-resolvent continuity of \(D^+_{W,a,t}\);
2. a uniform boundary gap
   \[
   \operatorname{spec}(B_{a,t})\cap(-\gamma,\gamma)=\varnothing
   \quad(\gamma>0);
   \]
3. continuous APS projections, or a specified spectral section if crossings
   are allowed;
4. a uniform adjoint coercive estimate as in \(H_{\mathrm{cok}}\).

These conditions imply that \(K_a\to T\) is a Hermitian line bundle. A
spectral section by itself controls domains and the family index; it does not
imply rank-one kernels.

**Current status:** not established globally over the physical moduli.

### \(H_{\mathrm{sel}}\): physical regular-object selection

The physical boundary object is \(R_G\), not evaluation at one character and
not merely a sum over disconnected histories.

Any one of the following is a sufficient formulation:

1. **finite-cover pushforward \(P_{\mathrm{cov}}\):** physical boundary
   matter is induced using the normalized deck-Haar conditional expectation;
2. **minimal orbit completeness \(A_{\mathrm{orb}}^{16}\):** the external
   coefficient on each chiral \(16\) is nonzero, minimal, and invariant under
   tensor translation by a generator;
3. **minimal faithful sector module \(A_{\mathrm{alg}}^{16}\):** every
   chiral \(16\) is factorized with the minimal faithful external
   \(C^*(\mathbb Z_3)\)-module;
4. **total-index route:** atom purity, pointed reality, total matter class
   \(3[V_{16}]\), and faithful deck detection.

The fourth route already presupposes a total index-to-matter correspondence.

**Current status:** the Haar pushforward is canonical once selected, but no
current theorem forces physical matter to use that functor.

### \(H_{\mathrm{prod}}\): Pati--Salam external product

Let

\[
 V_{16}\cong(4,2,1)\oplus(\bar4,1,2)
\]

be the already-derived chiral Pati--Salam carrier. Define

\[
 D^{+,16}_{W,a}:=D^+_{W,a}\widehat\otimes1_{V_{16}}
\]

on the trivial/external finite coefficient \(V_{16}\), with Pati--Salam
acting only on the second factor and the sector algebra kept outside the
fluctuated local observable algebra.

If a nontrivial \(W\)-dependent Pati--Salam connection is included instead,
factorization of kernels must be proved anew; it is not covered by this
hypothesis.

**Current status:** this is a mathematically well-defined candidate and is
the operator-level content of \(G_{\mathrm{prod}}\). Its identification with
the physical \(Y^{14}\) matter operator is not derived.

### \(H_{\mathrm{phys}}\): chirality and physical realization

There is a unitary map from the relative APS output to the physical matter
sector which:

1. intertwines the Pati--Salam action;
2. preserves the chosen grading and identifies APS positive chirality with
   the intended generation multiplicity rather than with an additional
   particle species;
3. is compatible with CPT/real structure, with \(a\leftrightarrow-a\);
4. intertwines the kinetic operator or its low-energy zero-mode restriction.

This is the remaining substantive content of \(G_{\mathrm{ind}}\). An
auxiliary K3/ALE zero mode is not automatically a four-dimensional massless
fermion.

---

## 5. Strongest conditional theorem

### Theorem 5.1: relative actual-kernel functor

Assume \(H_{\mathrm{ext}}\), \(H_{\mathrm{APS}}\),
\(H_{\mathrm{ind}}\). Then:

1. \(\mathcal K_\sigma:\mathcal B_G\to
   \operatorname{Hilb}^{+}_{G,\mathrm{fd}}\) is an additive functor;
2. for every simple boundary character,
   \[
   \dim_{\mathbb C}K_a
   =1+\dim_{\mathbb C}C_a\ge1,
   \]
   so every selected block contains at least one actual positive-chiral
   bulk zero mode;
3. the maps
   \[
   \Lambda_a^{\mathrm{APS}}
   \mathop{\rightleftarrows}^{\mathcal P_a}_{\tau_a}K_a
   \]
   are inverse boundary-to-bulk/Cauchy-trace isomorphisms;
4. the regular boundary object has actual bulk kernel
   \[
   \mathcal K_\sigma(R_G)
   =K_0\oplus K_1\oplus K_2,
   \]
   of dimension
   \[
   3+\sum_{a=0}^2\dim C_a\ge3;
   \]
5. the three summands are positive-chiral and mutually orthogonal in the
   external direct-sum Hilbert structure;
6. after pullback of their Cauchy data to \(\widetilde M\), they lie in the
   three mutually orthogonal Fourier-isotypic subspaces of the Haar
   boundary Hilbert space;
7. this \(G\)-module structure is boundary transported and does not define
   an interior deck action on \(W\).

If \(H_{\mathrm{cok}}\) also holds, then

\[
\dim K_a=1,\qquad
\mathcal K_\sigma(\ell_a)\cong\chi_a,
\qquad
\mathcal K_\sigma(R_G)
\cong\chi_0\oplus\chi_1\oplus\chi_2.
\]

If \(H_{\mathrm{fam}}\) also holds, these \(K_a\) form smooth Hermitian line
bundles over the parameter space and their direct sum has constant rank
three.

#### Proof

By \(H_{\mathrm{APS}}\), each chiral Dirac operator with APS domain is
Fredholm. By \(H_{\mathrm{ind}}\),

\[
 \dim K_a-\dim C_a=1.
\]

Hence \(\dim K_a=1+\dim C_a\ge1\), proving existence of an actual
positive-chiral bulk zero mode in every selected block. External direct sums
commute with kernels, and every morphism in \(\mathcal B_G\) is block
diagonal, so

\[
 T=\bigoplus_aT_a\longmapsto
 \bigoplus_aT_a\otimes1_{K_a}
\]

defines an additive functor.

Boundary unique continuation makes \(\tau_a\) injective. By the defining
property of the Calderón projector, its image consists exactly of boundary
traces of harmonic interior spinors; imposing the APS spectral condition
cuts this to \(\Lambda_a^{\mathrm{APS}}\). The standard Poisson solution
operator is therefore the inverse of \(\tau_a\) on this subspace. Pulling
\(\Lambda_a^{\mathrm{APS}}\) to \(\widetilde M\) places it in the
\(\chi_a\)-isotypic subspace. The normalized Haar inner product on a cover
fibre makes distinct character subspaces orthogonal. Transport through the
trace/Poisson isomorphism therefore labels \(K_a\) by \(\chi_a\). Since the
cover does not extend, this is a boundary label, not a bulk deck
transformation.

The block Hilbert sum makes the three bulk sectors orthogonal by
construction. There is no claim that three subspaces of one pre-existing,
unsplit bulk bundle were topologically projected out.

Under \(H_{\mathrm{cok}}\), \(C_a=0\), so each nonzero kernel has dimension
one and its character is exactly \(\chi_a\). This gives the regular
rank-three conclusion.

For a parameter family, the uniform boundary gap gives continuous APS
domains and \(H_{\mathrm{cok}}\) gives uniform surjectivity. The index is
locally constant, so each kernel has constant rank one. Standard smooth
Fredholm-family theory then promotes the kernels to Hermitian line bundles.
\(\square\)

### Lemma 5.2: finite-rank surjective stabilization

For each index-one block \(D^+_{W,a}\), there exists a finite-rank smoothing
operator \(Q_a\), supported away from the boundary collar, such that

\[
 D^+_{W,a}+Q_a
\]

has the same APS domain and principal symbol, is surjective, and has
one-dimensional kernel.

#### Proof

Let \(r_a=\dim C_a\), so \(\dim K_a=r_a+1\). Finite-dimensional Fredholm
reduction says that a compact perturbation removes the cokernel exactly when
the induced map

\[
 K_a\longrightarrow C_a,\qquad
 \psi\longmapsto
 \Pi_{C_a}Q_a\psi
\]

is surjective. Dirac unique continuation for the kernel and adjoint kernel
allows the required matrix elements to be realized by smooth test sections
supported in any fixed nonempty interior open set. One may therefore choose
a rank-\(r_a\) smoothing \(Q_a\), with Schwartz kernel supported in the
interior, whose reduced map \(K_a\to C_a\) is onto. Standard
Lyapunov--Schmidt reduction then makes \(D^+_{W,a}+Q_a\) surjective. Its
Fredholm index remains one because \(Q_a\) is compact, so its kernel has
dimension one. Since \(Q_a\) vanishes near the collar, \(B_a\), the APS
projector, and the boundary character are unchanged. \(\square\)

This lemma proves that there is no abstract Fredholm obstruction to an exact
one-mode representative in each block. It does **not** prove
\(H_{\mathrm{cok}}\) for the unperturbed geometric Dirac operator. The
operators \(Q_a\) are new analytic/matching data and may violate locality,
Dirac-type provenance, gauge covariance, reality, or a common
\(Y^{14}\)-origin unless those properties are imposed and verified. A
blockwise real/graded and \(V_{16}\)-equivariant stabilization can be sought,
but choosing it is part of the physical bridge.

### Corollary 5.3: conditional three Pati--Salam families

Assume all hypotheses of Theorem 5.1 together with
\(H_{\mathrm{cok}}\), \(H_{\mathrm{sel}}\),
\(H_{\mathrm{prod}}\), and \(H_{\mathrm{phys}}\). Define

\[
 \mathcal F_{16}(E)
 :=\mathcal K_\sigma(E)\widehat\otimes V_{16}.
\]

Then

\[
 \mathcal F_{16}(R_G)
 \cong
 V_{16}\otimes
 (\chi_0\oplus\chi_1\oplus\chi_2),
\]

and the physical relative operator

\[
 \mathcal D^+_{\mathrm{rel},16}
 =
 \bigoplus_{a=0}^2
 \left(D^+_{W,a}\widehat\otimes1_{V_{16}}\right)
\]

has actual kernel

\[
 \boxed{
\ker\mathcal D^+_{\mathrm{rel},16}
\cong
 V_{16}\otimes
 (\chi_0\oplus\chi_1\oplus\chi_2).}
\]

Thus it contains exactly three orthogonal positive-chiral
Pati--Salam \(16\) atoms, with complex dimension \(48\), before the separate
CPT completion of the finite Hilbert space.

#### Proof

For a finite-dimensional spectator factor,

\[
 \ker(D^+_{W,a}\otimes1_{V_{16}})
 =K_a\otimes V_{16},
\]

and similarly for the cokernel. Theorem 5.1 gives
\(K_a\cong\mathbb C\) and vanishing cokernel. Direct-sum additivity gives the
displayed kernel. Pati--Salam acts only on \(V_{16}\), while the boundary
character acts only on \(K_a\), so the actions commute. The physical
interpretation and grading follow from \(H_{\mathrm{phys}}\). \(\square\)

### What survives without \(H_{\mathrm{cok}}\)

The index-one result implies

\[
 \dim K_a=1+\dim C_a.
\]

Therefore every selected sector has at least one positive-chiral solution,
but the exact kernel can contain additional positive/negative vectorlike
pairs. Writing \(r_a=\dim C_a\),

\[
 [K_a]=(1+r_a)\chi_a,\qquad [C_a]=r_a\chi_a,
\qquad [K_a]-[C_a]=\chi_a.
\]

The virtual regular character remains correct, while the actual kernel rank
need not be three. This is why neither an index calculation nor a spectral
section closes the zero-mode claim.

---

## 6. No-cover theorem and its consequence

### Proposition 6.1: no single bulk pushforward

There is no free \(G\)-cover

\[
 \widetilde W\longrightarrow W
\]

restricting to \(p:\widetilde M\to M\). Consequently there is no untwisted
bulk operator \(\widetilde D_W\) whose deck-Fourier pushforward is

\[
 p_*\widetilde D_W
 \simeq D_{W,0}\oplus D_{W,1}\oplus D_{W,2}.
\]

#### Proof

The boundary cover class has nonzero connecting obstruction

\[
 \delta_{\mathrm{cov}}[p]\ne0
 \quad\text{in }H^2(W,M;\mathbb Z_3),
\]

so it is not in the restriction image of \(H^1(W;\mathbb Z_3)\). Equivalently,
there is no homomorphism

\[
 \pi_1(W)\longrightarrow\mathbb Z_3
\]

whose restriction is \(T^*\twoheadrightarrow\mathbb Z_3\). The existing
fixed-point integrality argument gives the same obstruction: an extension
glued to the \(D_4\) triality cap would have a non-algebraic-integral
equivariant index character. Therefore an interior deck cover and its
untwisted Dirac operator do not exist. \(\square\)

### Consequence

The relative direct sum in Corollary 5.3 is not a provisional presentation
of a hidden bulk-cover operator. It is the strongest operator available
without changing the geometry. Any paper should call it a **relative
three-block APS operator** and state that physical coexistence of the blocks
is selected externally.

---

## 7. Why the \(16\) cannot emerge from a scalar index line

The APS index line has trivial Pati--Salam action. There is no nonzero
Pati--Salam-equivariant map

\[
 \mathbf1\longrightarrow V_{16},
\]

because \(V_{16}^{G_{\mathrm{PS}}}=0\). Thus no natural transformation can
turn a scalar index class into the irreducible \(16\) without supplying
\(V_{16}\) as coefficient data.

The legitimate operation is tensor product:

\[
 T_{16}(K)=K\otimes V_{16}.
\]

Its index formula,

\[
 \operatorname{Ind}_{G_{\mathrm{PS}}\times G}
 \left(D^+_{W,a}\otimes1_{V_{16}}\right)
 =[V_{16}]\otimes\chi_a,
\]

is rigorous once the product operator is specified. It computes the output
of \(G_{\mathrm{prod}}\); it does not derive \(G_{\mathrm{prod}}\) from the
index.

At the boundary, the finite-cover projection formula provides the canonical
candidate

\[
 p_*(p^*V_{16})
 \cong V_{16}\otimes p_*\mathbf1.
\]

This solves the algebraic tensoring problem once the finite-cover physical
pushforward principle is adopted. It cannot be continued as one
cover-pushforward operator over \(W\), because Proposition 6.1 forbids the
bulk cover.

---

## 8. Orthogonality, chirality, and reality

### 8.1 Three notions of orthogonality

1. **Boundary Fourier orthogonality is canonical.** The normalized Haar
   expectation
   \[
   E_p(f)(x)=\frac13\sum_{y\in p^{-1}(x)}f(y)
   \]
   makes the \(\chi_a\)-isotypic subspaces mutually orthogonal.
2. **Bulk block orthogonality is chosen.** The spaces \(K_a\) belong to
   different coefficient bundles. Their orthogonality follows from declaring
   the external direct-sum Hilbert structure.
3. **Orthogonal projectors inside one pre-existing bulk field bundle are not
   derived.** Such projectors would require an interior sector algebra or an
   extending deck action. The latter is impossible, and the former is new
   field content.

### 8.2 Two notions of chirality

Under \(H_{\mathrm{cok}}\), the APS operator has one positive-chiral kernel
and no adjoint negative-chiral kernel. This is a genuine mathematical
chirality statement on \(W\).

Calling that line a generation multiplicity of the four-dimensional chiral
\(V_{16}\) is an additional grading identification. The K3/ALE chirality is
auxiliary and does not, by itself, decide observed spacetime handedness.

### 8.3 Reality

Boundary conjugation exchanges

\[
 \ell_1\longleftrightarrow\ell_2,\qquad \ell_0\longleftrightarrow\ell_0.
\]

A compatible real family requires antiunitary identifications

\[
 J_K:K_a\longrightarrow K_{-a},
\]

together with the finite Pati--Salam real structure mapping particle and
CPT sectors appropriately. Reality forces equality of the charged-pair
multiplicities, but does not force the neutral sector. It therefore cannot
replace \(H_{\mathrm{sel}}\).

---

## 9. Obstruction ledger

| Link in the chain | Strongest current result | What is missing or impossible | Exact discharge condition |
|---|---|---|---|
| \(E_6\) plumbing \(\to M\) | \(M=S^3/T^*\), \(H_1(M)=\mathbb Z_3\), and \(A_{E_6}=\mathbb Z_3\) are established | Nothing at the finite-topology level | None |
| \(M\to\{\ell_0,\ell_1,\ell_2\}\) | Three flat character lines and the cover \(S^3/Q_8\to S^3/T^*\) are canonical | Topology does not select which line or sum is physical | \(H_{\mathrm{sel}}\) |
| Boundary cover \(\to W\) | Nonextension is proved | A single bulk deck cover/pushforward is impossible in current geometry | Change the bulk geometry; no lemma within current \(W\) can remove \(\delta_{\mathrm{cov}}[p]\ne0\) |
| Boundary line \(\to\) bulk line | Selected non-flat extensions exist through the root classes | No canonical extension functor; boundary torsion does not fix bulk square or connection | Classify \(\operatorname{im}[H^2(W)\to H^2(M)]\), spin\(^{c}\) lifts, and preferred connections |
| Bulk line \(\to\) Fredholm APS operator | Standard once product collar and APS projector are fixed; \(h(B_a)=0\) in the audited geometry | Uniform control over a full moduli family | \(H_{\mathrm{APS}}\) and \(H_{\mathrm{fam}}\) |
| APS Cauchy data \(\to\) actual bulk solutions | \(\mathcal P_a:\Lambda_a^{\mathrm{APS}}\xrightarrow{\sim}K_a\) is the Poisson inverse of boundary trace | A bare character label does not determine \(\Lambda_a^{\mathrm{APS}}\); the Calderón range depends on the bulk operator | Construct the explicit Calderón/Poisson operators for the selected geometry |
| APS operator \(\to\) index one | Derived per selected sector by K3 formula plus cap transparency | Depends on the root-norm/crepant selection, not boundary topology alone | \(H_{\mathrm{ind}}\) |
| Index one \(\to\) at least one actual positive mode | Derived algebraically: \(\dim K_a=1+\dim C_a\ge1\) | Exact multiplicity one and absence of opposite-chirality partners are open | \(H_{\mathrm{cok}}\), preferably a coercive adjoint estimate |
| Fixed kernels \(\to\) constant-rank kernel bundle | Local stability follows if surjectivity persists | Boundary crossings or adjoint zero modes can change kernel rank | Uniform boundary gap/spectral-section control plus uniform adjoint coercivity |
| Three sector kernels \(\to\) orthogonal triple | Canonical on boundary; valid for an external bulk direct sum | No intrinsic bulk deck projectors in one field bundle | Adopt external block sum, or add a physical sector algebra |
| Mathematical APS chirality \(\to\) physical Weyl chirality | Positive virtual index is established | Auxiliary \(W\)-chirality is not automatically four-dimensional handedness | Grading-compatible \(H_{\mathrm{phys}}\) |
| Scalar kernel line \(\to V_{16}\) | External tensor product and boundary projection formula are available | No natural equivariant map \(\mathbf1\to V_{16}\) | \(H_{\mathrm{prod}}\) plus a physical realization map |
| Three available sectors \(\to\) three simultaneous families | The regular object and Haar metric are canonical once chosen | Gauge equivalence, inversion, anomaly inflow, gluing, and equal indices do not select it | \(P_{\mathrm{cov}}\), \(A_{\mathrm{orb}}^{16}\), \(A_{\mathrm{alg}}^{16}\), or an equivalent physical axiom |
| Virtual \(3V_{16}\) \(\to\) actual \(3V_{16}\) | Relative index class \([V_{16}](\chi_0+\chi_1+\chi_2)\) is valid | Cokernel and physical-operator identification remain | \(H_{\mathrm{cok}}+H_{\mathrm{phys}}\) |
| Three families \(\to\) flavour | Three-copy finite triple admits arbitrary flavour matrices | Their values, mixing, and deck breaking are not derived; exact deck covariance makes matrices circulant and commuting | A species-sensitive mediator or controlled deck-breaking/locking datum |

---

## 10. What topology does not force

The following conclusions must not be attributed to the
\(E_6/T^*/\mathbb Z_3\) topology:

1. a bulk \(\mathbb Z_3\)-cover or interior deck symmetry;
2. a canonical choice among the three spin\(^{c}\) extensions;
3. the direct sum of all three sectors as one physical Hilbert space;
4. equal path-integral weights for three disconnected backgrounds;
5. cokernel vanishing on \(W\);
6. constant actual kernel dimension under metric/connection deformations;
7. an identification of APS chirality with observed spacetime chirality;
8. a Pati--Salam action on the scalar index line;
9. the external-product operator \(D_{W,a}\otimes1_{V_{16}}\) as the actual
   \(Y^{14}\) kinetic operator;
10. masslessness or lightness of the resulting four-dimensional fermions;
11. Yukawa matrices, CKM/PMNS mixing, or a flavour hierarchy;
12. equivalence between one spin\(^{c}\) problem of index three and three
    index-one character problems.

In particular,

\[
 \operatorname{ind}D_L=3
 \quad\not\Longrightarrow\quad
 D_L\simeq D_0\oplus D_1\oplus D_2.
\]

A single fixed-character index-three problem carries boundary character
\(3\chi_a\), not the regular character
\(\chi_0+\chi_1+\chi_2\).

---

## 11. Next lemmas that would discharge the assumptions

The following are concrete, theorem-sized targets. They are ordered by
logical leverage.

### Lemma target 1: classify all boundary-to-bulk spin\(^{c}\) lifts

Compute explicitly the maps and connecting homomorphisms

\[
 H^2(W;\mathbb Z)\longrightarrow H^2(M;\mathbb Z)
 \longrightarrow H^3(W,M;\mathbb Z),
\]

and the restriction map on spin\(^{c}\) structures. The result should:

1. prove directly which \(\ell_a\) occur as boundary coefficients;
2. enumerate bulk lifts modulo \(H^2(W,M;\mathbb Z)\);
3. recover the three selected root-norm lifts;
4. prove whether root norm \(-2\) selects a unique lift up to the stated
   lattice symmetries;
5. separate line extension from the already-proved cover obstruction.

This would turn \(H_{\mathrm{ext}}\) from a chosen sector construction into a
complete classification.

### Lemma target 2: construct explicit product-type sector operators

For each \(a\), exhibit \(g_W\), \(A_a\), the collar normal form

\[
 D^+_{W,a}=c(\nu)(\partial_r+B_a),
\]

and the exact APS domain. Construct its Calderón projector and Poisson
operator explicitly enough to identify

\[
\Lambda_a^{\mathrm{APS}}
=\operatorname{ran}\mathfrak C_a\cap\ker P_{\ge0}(B_a)
\quad\text{and}\quad
\mathcal P_a:\Lambda_a^{\mathrm{APS}}\xrightarrow{\sim}K_a.
\]

Verify that the restriction agrees with the computed \(T^*\)-character and
eta ledger. This removes any ambiguity about which connection, which
determinant/coefficient convention, and which actual boundary data realize
\(D_{W,a}\).

### Lemma target 3: prove the Wilson-complement adjoint estimate

Establish

\[
 \|(D^+_{W,a})^*\phi\|^2
 \ge \varepsilon\|\phi\|^2
\]

for the complementary APS domain, uniformly in \(a\). A proof may use one of
the following:

1. a Weitzenböck formula with a positive lower bound for the scalar/curvature
   endomorphism and controlled APS boundary term;
2. a Kähler identification followed by an appropriate
   Kodaira--Nakano/relative-cohomology vanishing theorem;
3. a generic-surjectivity theorem with fixed boundary data, together with a
   proof that the selected physical background lies in the regular set;
4. a symmetry-preserving realization of the finite-rank stabilization in
   Lemma 5.2 from an allowed \(Y^{14}\) lower-order term, followed by a proof
   that its coefficient is the geometrically selected one;
5. an explicit spectral or numerical estimate certified with rigorous error
   bounds.

This is the single lemma that converts the existing virtual family into
three exact bulk kernel lines.

### Lemma target 4: kernel-level gluing, not only index gluing

Stretch the \(M\)-neck and construct the exact sequence relating

\[
 \ker D_X,\quad \ker D_{W,\mathrm{APS}},\quad
 \ker D_{P,\mathrm{APS}},
\]

including extended solutions and scattering Lagrangians. Use the cap
vanishing and boundary gap to prove an actual isomorphism of kernel spaces,
not merely equality of indices. This would also correct any inference that
cap vanishing alone localizes the full kernel.

### Lemma target 5: constant-rank family theorem

On the intended metric/connection parameter space:

1. prove a uniform spectral gap for every \(B_{a,t}\), or construct a
   specified spectral section;
2. prove zero total spectral flow on closed loops;
3. prove the adjoint estimate uniformly;
4. construct the smooth kernel lines \(K_a\to T\);
5. compute their Berry/Bismut--Freed holonomy and show that it respects
   \(a\leftrightarrow-a\).

This discharges \(H_{\mathrm{fam}}\) and identifies any residual phase
ambiguity.

### Lemma target 6: real, graded unbounded product with \(V_{16}\)

Construct the relative unbounded cycle

\[
 \bigoplus_a
 \left(D^+_{W,a}\widehat\otimes1_{V_{16}}\right)
\]

inside the actual \(Y^{14}\) fermion Hilbert space, not only as an abstract
finite tensor product. Prove:

1. domain compatibility and self-adjoint completion;
2. Pati--Salam equivariance;
3. compatibility with grading and real structure;
4. the projection formula on the boundary;
5. equality of the low-energy kernel with \(K_a\otimes V_{16}\);
6. no unintended extra continuous family gauge field.

This discharges \(H_{\mathrm{prod}}\) at operator level.

### Lemma target 7: derive or reject the physical pushforward principle

Starting from the metric-bundle fermion measure or locality axioms, prove
that the physical boundary field is

\[
 p_*(p^*V_{16})
\]

with the normalized Haar expectation, rather than a field in one associated
character line. A successful theorem must distinguish:

1. simultaneous sheet values in one field;
2. a direct sum of superselection Hilbert spaces;
3. a sum over topological histories.

If such a selection theorem is impossible within the present ontology, state
\(P_{\mathrm{cov}}\) as the minimal additional physical axiom. This is the
sharpest possible closure of \(H_{\mathrm{sel}}\).

### Lemma target 8: physical chirality and CPT realization

Construct an explicit intertwiner

\[
 \Phi_{\mathrm{phys}}:
 \bigoplus_a K_a\otimes V_{16}
 \longrightarrow\mathcal H_{\mathrm{matter}}^{Y^{14}}
\]

and prove that it preserves:

1. the Pati--Salam action;
2. the spacetime/internal grading convention;
3. \(J: a\leftrightarrow-a\) and particle/CPT pairing;
4. the kinetic quadratic form;
5. the count of physical, rather than auxiliary, massless modes.

This is the final form of \(G_{\mathrm{ind}}\).

---

## 12. Recommended theorem-level claim for a standalone paper

The strongest defensible statement is:

> The \(E_6\) ALE boundary canonically supplies a
> \(\mathbb Z_3\)-character family and an available regular boundary
> Hilbert module. The selected K3 root-norm extensions define three
> character-labelled relative APS operators of index one. Consequently every
> selected block has at least one actual positive-chiral bulk zero mode, and
> its APS-compatible Cauchy data are carried into the bulk by the Poisson
> solution operator. Their direct sum,
> externally tensored with the intrinsic Pati--Salam \(16\), has virtual
> index
> \[
> [V_{16}]\otimes(\chi_0+\chi_1+\chi_2).
> \]
> If the Wilson-complement adjoints have zero kernel, the regular
> finite-cover pushforward is selected as physical matter, and the relative
> product is identified with the \(Y^{14}\) fermion operator, then its actual
> kernel is exactly three chiral Pati--Salam \(16\)'s.

The paper should immediately append:

> The boundary cover does not extend over the Wilson complement, so this is
> necessarily a relative three-block construction rather than a single bulk
> cover pushforward. Cokernel vanishing, physical pushforward selection, and
> the operator-level index-to-matter realization remain the three irreducible
> gates.

This wording keeps the full kinematic chain visible while preventing a
virtual index, an available boundary module, and an actual physical
zero-mode space from being conflated.

---

## 13. Source map within v94

The statements consolidated here are audited in:

- `sm_from_lorentzian_metrics_standalone_clean.tex`, especially the
  \(E_6\) eta ledger, cap transparency, index localization, no-interior-cover,
  character confinement, boundary-character gluing, and corrected
  sector-family theorem;
- `I3_BOUNDARY_CHARACTER_GLUE_v94.md`;
- `APS_THREE_CHARACTER_COMPULSION_v94.md`;
- `BOUNDARY_GROUPOID_SPECTRAL_ATTACK_v94.md`;
- `REGULAR_GENERATION_FORCING_NO_GO_v94.md`;
- `RELATIVE_KK_GENERATION_CORRESPONDENCE_v94.md`;
- `PHYSICAL_HAAR_PUSHFORWARD_CORRESPONDENCE_GATE_v94.md`;
- `RELATIVE_APS_GENERATION_OPERATOR_GATE_v94.md`;
- `THREE_GENERATION_FINITE_TRIPLE_GATE_v94.md`;
- `spectral_algebra_paper/y14_spectral_algebra.tex`.

The latest relative-APS gate supplies the decisive status correction: the
bulk-cover route is topologically closed, the relative virtual
\(3V_{16}\) operator is valid, and actual three zero-mode families remain
conditional on Wilson-complement cokernel vanishing and the physical
selection/product bridge.
