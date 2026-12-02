# Bundle-to-spectral-triple compression theorem

## Outcome

The viable compression is a **relative APS kernel compression at the selected
vacuum**.  It is not a finite-rank band projection of the unquotiented
metric-fibre Dirac operator.  The latter is ruled out by its continuous
Plancherel spectrum.

For any fixed compatible relative realization, the formal compression theorem
is already available once the three Wilson-complement adjoints are known to
have zero kernel.  It gives

\[
 \mathcal E_F
 \cong
 (V_{16}\oplus\overline V_{16})\otimes\mathbb C^3,
 \qquad \dim_{\mathbb C}\mathcal E_F=96,
\]

and compresses a geometrically defined zero-order field \(\Phi\) to

\[
 D_F=P\Phi P.
\]

The algebra, grading and real structure commute with the kernel projection,
so they descend exactly.  If the compressed Majorana entry is nonzero, its
largest first-order equalizer is the already-derived Standard Model algebra
\(\mathbb C\oplus\mathbb H\oplus M_3(\mathbb C)\).

The subsequent wall analysis closes the geometric and analytic parts of this
construction: the canonical orbifold operator has three coercive rank-one APS
blocks, tame resolutions have the same Riesz limit, and the cover-pushforward
theorem selects their regular direct sum (at the conditionality grade of the
committed cap enumeration and family nondegeneracy axioms).  The fixed-vacuum
spacetime Feshbach theorem now also proves that the actual low spectrum is
governed by the compressed product operator with an \(O(\varepsilon)\)
norm-resolvent error.

The Majorana Hom-line obstruction splits in two.  A genuine global bounded
map can be constructed, including examples with nonzero APS compression, so a
bare constant is no longer being used.  But the present bundle axioms, index
data and transferred action do not force its coefficient to be nonzero.  The
spectral-triplet derivation is therefore conditional on Majorana activation;
the varying-internal-vacuum family theorem and numerical overlap data are
separate refinements.  See SPECTRAL_TRIPLET_THREE_GATE_CLOSURE_v94.md.

---

## 1. Why the projector must be relative

Let \(F_0=SL(4,\mathbb R)/SO(4)\) be the Wick-rotated noncompact metric-fibre
factor.  Its spinor operator has continuous spectral law

\[
 D_{F_0}^2=|\lambda|^2+\frac12,
 \qquad \lambda\in\mathbb R^3.
\]

Every nontrivial bounded spectral window meeting the Plancherel support has
infinite ordinary rank, while a window below \(1/2\) has rank zero.  Therefore
there is no nonzero finite-rank projector

\[
 \mathbf 1_I(D_{F_0})
\]

from which a finite Standard Model Hilbert space can be compressed.

The available finite-rank object comes instead from the compact
Wilson-complement boundary problem.  Let \(W\) be the selected compact
spin\({}^c\) four-manifold with boundary \(-S^3/T^*\).  For each
\(a\in\mathbb Z_3\), fix the selected product-collar datum

\[
 \sigma_a=(\mathfrak s_a,S_a^\pm,A_a,g_W)
\]

and the chiral APS operator

\[
 A_a=D^+_{W,a,\mathrm{APS}}:
 \operatorname{Dom}A_a\subset L^2(W,S_a^+)
 \longrightarrow L^2(W,S_a^-),
\]

\[
 \operatorname{Dom}A_a
 =\{\psi\in H^1(W,S_a^+):P_{\ge0}(B_a)r\psi=0\}.
\]

The audited boundary operators satisfy \(\ker B_a=0\), and the localized APS
indices are

\[
 \operatorname{ind}A_a=1,
 \qquad a=0,1,2.
\]

Put

\[
 \mathscr B_a=
 \begin{pmatrix}
 0&A_a^*\\ A_a&0
 \end{pmatrix}
\]

with the adjoint complementary-APS domain.  Then \(\mathscr B_a\) is
self-adjoint with compact resolvent.  Its zero eigenspace is finite
dimensional and canonically projected by

\[
 P_a=\mathbf1_{\{0\}}(\mathscr B_a).
\]

This \(P_a\) is the compression projector.  It exists because of the compact
relative APS problem, not because the bare metric fibre has acquired an
isolated eigenvalue.

---

## 2. Hypotheses

The fixed-vacuum theorem uses the following hypotheses.

### \(C_{\mathrm{pol}}\): polarized-resolution input for the smooth route

A marked smooth complex K3 \((X,I)\) is supplied with a Kahler class
\([\omega_\varepsilon]\) in a definite resolution chamber, including the
signed FI ray, effective \(E_6\)-root orientation, and holomorphic root lines
\(E_a\).

**Status:** not fixed by the existing selected-vacuum invariants.  Those
invariants select the collapsed wall \(\Sigma\perp E_6\), while the residual
hyperkahler-frame \(SO(3)\) leaves no distinguished Kahler direction and the
wall leaves no signed resolution ray.  This is therefore an additional input
for the smooth construction; see
`SELECTED_VACUUM_POLARIZED_K3_GATE_v94.md`.  It is not logically required by
the abstract compression theorem once \(C_{\mathrm{APS}}\) is assumed, because
a future canonical singular-wall realization could discharge
\(C_{\mathrm{APS}}\) without choosing a smooth polarization.

### \(C_{\mathrm{orb}}\): canonical wall operator

Alternatively, form the partial-\(E_6\) orbifold completion

\[
 X_0=W\cup_{S^3/T^*}[B^4/T^*],
\]

glue each fixed Wilson coefficient line to its local character orbifold line,
choose the harmonic connection in the resulting orbifold Chern class, and use
the unique minimal/maximal conic Dirac domain.  The link spectrum has no
eigenvalue in \((-1/2,1/2)\), so the doubled wall operator is essentially
self-adjoint with compact resolvent and has a canonical kernel projector.

**Status:** the operator/domain construction and intrinsic transmission
realization are closed in `CANONICAL_ORBIFOLD_COMPRESSION_GATE_v94.md` relative
to a fixed selected orbifold metric and coefficient lines on \(W\).  The
current source fixes the coefficient norm, boundary character and Weyl orbit.
`ORBIFOLD_ROOT_DIVISOR_RIGIDITY_CALCULATION_v94.md` now supplies three named
global lifts on a concrete \(U\oplus E_8(-1)\)-polarized K3.  The
\(E_6\)-Weyl part of the original ambiguity vanishes
after contraction because exceptional-root differences restrict trivially to
\(W\); the complementary colour-\(A_2\) weight is fixed by the explicit
rigidity-compatible selection.  The three canonical McKay full transforms are
 fixed root divisors, so orbifold adjoint coercivity is closed throughout their
effective marked chamber.  The vacuum does not select one complex K3 point,
but the coordinate marking is only a representative modulo the lattice/Weyl
quotient and the coercivity proof is independent of the continuous point.
The separate \(C_{\mathrm{wall}}\) theorem is now closed for the declared
cutoff-preglued smooth regulators.

### \(C_{\mathrm{APS}}\): fixed relative operator

The three selected data \(\sigma_a\) are fixed, product type near the
boundary, the tangential operators \(B_a\) are invertible, and
\(\operatorname{ind}A_a=1\).

**Status:** closed on the canonical orbifold wall operator, relative to the
selected orbifold metric and coefficient lines.  A smooth representative is
auxiliary because every tame generic resolution has the same Riesz limit.

### \(C_{\mathrm{cok}}\): exact multiplicity one

\[
 \ker A_a^*=0,
 \qquad a=0,1,2.
\]

Since \(\operatorname{ind}A_a=1\), this is equivalent to

\[
 \dim_{\mathbb C}\ker A_a=1.
\]

**Status:** closed throughout the effective marked chamber by rigidity of the
three McKay root sheaves; the canonical orbifold limit inherits the same
adjoint coercivity.

### \(C_{\mathrm{sel}}\): regular-sector selection

The physical family coefficient is the regular boundary object

\[
 R_{\mathbb Z_3}=\chi_0\oplus\chi_1\oplus\chi_2,
\]

realized by the external direct sum of the three relative problems.  No
single bulk cover is assumed; the boundary cover does not extend over \(W\).

**Status:** discharged conditionally by the cover-pushforward identification
theorem.  Deck covariance, the commutative fluctuation calculus and the
committed cap restrictions force the regular sum, uniquely up to the existing
affine character relabelings.  The cap enumeration and the two declared family
nondegeneracy axioms retain their stated conditional status.

### \(C_{16}\): Pati--Salam coefficient

The particle operator is externally tensored with the intrinsic chiral
carrier

\[
 V_{16}=(4,2,1)\oplus(\bar4,1,2).
\]

The Pati--Salam algebra acts only on this finite coefficient.  The geometric
APS operator acts as the identity on it.

**Status:** the coefficient and its representation are derived by the
Cartan--spin reconstruction.  Its identification with physical matter is an
operator-level interface hypothesis.

### \(C_J\): minimal CPT completion

Adjoin the conjugate spin\({}^c\) problems and \(\overline V_{16}\).  Charge
conjugation intertwines the conjugate tangential operators and hence their APS
domains.  The balanced carrier is

\[
 \mathscr H_{\mathrm{bal}}=
 \bigoplus_{a=0}^2\left[
  L^2(W,S_{\mathfrak s_a})\otimes V_{16}
  \oplus
  L^2(W,S_{\overline{\mathfrak s_a}})\otimes\overline V_{16}
 \right].
\]

**Status:** explicitly constructed.  The undoubled three-block particle
operator is not a real cycle; the balanced completion is necessary.

### \(C_\Phi\): geometric zero-order operator

There is a bounded self-adjoint zero-order bundle map \(\Phi\) on
\(\mathscr H_{\mathrm{bal}}\) such that

\[
 [J,\Phi]=0,
 \qquad \{\gamma_F,\Phi\}=0,
\]

and whose Majorana component is a section of the required conjugate Hom line.
The algebra acts factorwise on the finite coefficient, and \(\Phi\) has the
desired Pati--Salam or post-equalizer covariance.

**Status:** global existence is closed.  For a map from sector \(b\) to the CPT
copy of sector \(a\), the required line is
\(H_{ab}=E_a^{-1}\otimes E_b^{-1}\); interior-supported global maps preserve
the APS domains, and a rank-one witness can be chosen with nonzero compression.
Canonical microscopic matching and nonzero activation are not derived.  In
fact the current axioms and minimal transferred action admit the zero
coefficient, so activation requires new dynamics or an explicit
nonzero-vacuum premise.

---

## 3. Exact fixed-vacuum compression theorem

### Proposition 3.0 (index-level finite compression)

Assume \(C_{\mathrm{APS}}\), \(C_{\mathrm{sel}}\), \(C_{16}\), and
\(C_J\), but not \(C_{\mathrm{cok}}\).  Write

\[
 r_a=\dim\ker A_a^*=\dim\operatorname{coker}A_a.
\]

Then \(\dim\ker A_a=1+r_a\), and the self-adjoint block has

\[
 \dim\ker\mathscr B_a=1+2r_a.
\]

Consequently the balanced three-sector projector is finite rank with

\[
 \operatorname{rank}_{\mathbb C}P
 =32\sum_{a=0}^2(1+2r_a)
 =96+64\sum_{a=0}^2r_a.
\]

Thus the relative geometry already supplies a finite kernel compression for
every fixed representative.  What remains conditional is its identification
with **exactly** the 96-state three-generation carrier: every nonzero \(r_a\)
adds a CPT-balanced vectorlike pair.

#### Proof

The index identity gives
\(1=\dim\ker A_a-\dim\ker A_a^*\).  The kernel of
\(\mathscr B_a=\bigl(\begin{smallmatrix}0&A_a^*\\A_a&0\end{smallmatrix}\bigr)\)
is \(\ker A_a\oplus\ker A_a^*\), hence has dimension \(1+2r_a\).
Tensoring with \(V_{16}\) multiplies by \(16\), and CPT completion doubles
the result.  Summing the three external sectors gives the formula. \(\square\)

### Theorem 3.1 (relative kernel compression)

Assume \(C_{\mathrm{APS}}\), \(C_{\mathrm{cok}}\),
\(C_{\mathrm{sel}}\), \(C_{16}\), \(C_J\), and \(C_\Phi\).  Let

\[
 \mathscr B_{\mathrm{rel}}^{\mathbb R}
 =\bigoplus_{a=0}^2
 \left[(\mathscr B_a\otimes1_{V_{16}})
 \oplus
 (\overline{\mathscr B}_a\otimes1_{\overline V_{16}})\right]
\]

on \(\mathscr H_{\mathrm{bal}}\), and let

\[
 P=\mathbf1_{\{0\}}(\mathscr B_{\mathrm{rel}}^{\mathbb R}).
\]

Then:

1. \(P\) is a canonical finite-rank orthogonal projection for the fixed
   relative data;
2. its range is
   \[
    \mathcal E_F:=P\mathscr H_{\mathrm{bal}}
    \cong
    (V_{16}\oplus\overline V_{16})\otimes
    (\chi_0\oplus\chi_1\oplus\chi_2),
   \]
   so \(\dim_{\mathbb C}\mathcal E_F=96\);
3. \(P\) commutes with the represented Cartan--spin algebra, the finite
   grading, and the CPT real structure;
4. the compressed finite operator
   \[
    D_F:=P\Phi P\big|_{\mathcal E_F}
   \]
   is a self-adjoint, real, grading-odd finite Dirac operator;
5. if the Dirac/Yukawa part of \(\Phi\) is colour preserving and its
   Majorana part is supported on the intrinsic decomposable right-handed
   orbit, then \(D_F\) has exactly the previously classified Standard Model
   Dirac--Majorana block pattern;
6. if that Majorana compression is nonzero, the unique largest real unital
   star subalgebra of the parent algebra satisfying first order for \(D_F\)
   is
   \[
    \mathcal A_{\mathrm{SM}}
    \cong\mathbb C\oplus\mathbb H\oplus M_3(\mathbb C).
   \]

#### Proof

Every \(\mathscr B_a\) is self-adjoint with compact resolvent, so its kernel
is finite dimensional and \(P_a=\mathbf1_{\{0\}}(\mathscr B_a)\) is an
orthogonal finite-rank spectral projection.  By
\(C_{\mathrm{cok}}\) and \(\operatorname{ind}A_a=1\),

\[
 \dim\ker A_a=1,
 \qquad \ker A_a^*=0.
\]

Thus the particle kernel of the three-block direct sum is

\[
 \bigoplus_a(\ker A_a\otimes V_{16})
 \cong V_{16}\otimes\mathbb C^3,
\]

of complex dimension \(48\).  Charge conjugation supplies the conjugate
kernel of the same dimension, giving the balanced dimension \(96\).

The geometric operators act as the identity on the finite Cartan--spin
coefficient.  Hence their kernel projections commute with the represented
parent algebra and with the finite grading.  On the CPT-completed direct sum,
charge conjugation maps each particle kernel to the corresponding conjugate
kernel, so \(JP=PJ\).

Self-adjointness of \(D_F\) follows from
\((P\Phi P)^*=P\Phi P\).  Since \(P\) commutes with \(J\) and \(\gamma_F\),

\[
 JD_FJ^{-1}=D_F,
 \qquad \{D_F,\gamma_F\}=0.
\]

The block classification is the finite intertwiner calculation already
established on \(V_{16}\oplus\overline V_{16}\); tensoring with the three
kernel lines replaces each one-family coefficient by a generation matrix and
introduces no new species block.  Finally, for a nonzero decomposable
Majorana entry, the first-order equalizer theorem applies verbatim because
\(P\) commutes with the algebra representation.  This gives
\(\mathcal A_{\mathrm{SM}}\).  \(\square\)

### What Theorem 3.1 does and does not say

The theorem proves an exact matrix compression.  It does **not** yet prove
that the subspace \(\mathcal E_F\) is invariant under the full microscopic
operator \(\mathscr B+\Phi\), because generally

\[
 (1-P)\Phi P\ne0.
\]

It also does not prove that the low spectrum of the microscopic operator is
approximated by \(D_F\).  Those are the contents of the Feshbach/adiabatic
step below.

---

## 4. Compression to the almost-commutative product

Let \(M^4\) be a compact Euclidean spin manifold with spin Dirac operator
\(D_M\).  At a fixed internal vacuum define

\[
 \mathscr D_{\mathrm{micro},\varepsilon}
 =D_M\otimes1
  +\gamma_5\otimes\left(\varepsilon^{-1}
    \mathscr B_{\mathrm{rel}}^{\mathbb R}+\Phi\right)
\]

and \(\mathbf P=1\otimes P\).  Since the fixed-vacuum projection is
independent of the spacetime point,

\[
 [\mathbf P,D_M\otimes1]=0,
 \qquad
 P\mathscr B_{\mathrm{rel}}^{\mathbb R}P=0.
\]

Therefore the exact matrix compression is

\[
 \boxed{
 \mathbf P\mathscr D_{\mathrm{micro},\varepsilon}\mathbf P
 =D_M\otimes1_{\mathcal E_F}+\gamma_5\otimes D_F.}
\]

This identity is independent of \(\varepsilon\).  Together with the
compressed algebra, real structure and grading, it is precisely the usual
almost-commutative product data.

### Corollary 4.1 (fixed-vacuum product triple)

Under the hypotheses of Theorem 3.1, and after a unitary identification of
the three kernel lines with the generation coefficient \(\mathbb C^3\), the
compressed data are

\[
 \begin{aligned}
 \mathcal A&=C^\infty(M)\otimes\mathcal A_{\mathrm{SM}},\\
 \mathcal H&=L^2(M,S_M)\otimes\mathcal H_F^{(3)},\\
 D&=D_M\otimes1+\gamma_5\otimes D_F,\\
 J&=J_M\otimes J_F,\\
 \gamma&=\gamma_5\otimes\gamma_F.
 \end{aligned}
\]

It is unitarily equivalent to the conventional real-even Standard Model
product triple with right-handed neutrinos and with the compressed flavour
matrices.

The phrase "after a unitary identification" is important.  Without a
canonical trivialization of the three kernel lines, the output is naturally a
twisted almost-commutative geometry whose finite Hilbert spaces form a
Hermitian bundle.  An ordinary global product triple is the special case in
which that bundle and its projected connection are trivialized.

---

## 5. The matrix elements of the finite Dirac operator

Choose normalized kernel vectors \(\psi_a\in\ker A_a\) locally.  For a
zero-order geometric field \(\Phi\), the compressed generation matrices are
not declared constants; they are overlap integrals:

\[
 (D_F)_{a\alpha,b\beta}
 =\int_W
 \left\langle
   \psi_a(w)\otimes e_\alpha,
   \Phi(w)\bigl(\psi_b(w)\otimes e_\beta\bigr)
 \right\rangle\,d\operatorname{vol}_W(w).
\]

Here \(a,b\) are generation/character labels and \(\alpha,\beta\) are
Pati--Salam species labels.  This formula cleanly divides the remaining
problem:

- representation theory and Hom-line charges determine which entries vanish;
- the normalized APS zero modes determine the overlap factors;
- the geometric field profile and its matching determine magnitudes and
  phases;
- a change of kernel frame acts by generation-unitary conjugation, as it
  should.

For a Majorana entry the integrand exists globally only when \(\Phi\) contains
a bundle map

\[
 T_{ab}:S_{\mathfrak s_b}\longrightarrow
 S_{\overline{\mathfrak s_a}}
\]

in the correct inverse-character channel.  This is the operator form of the
global \(\Delta_R\)/generation-field obligation.

---

## 6. Low-energy spectral equivalence

Let \(Q=1-P\).  Relative to \(P\oplus Q\), the microscopic internal operator
has block form

\[
 \varepsilon^{-1}\mathscr B+\Phi
 =
 \begin{pmatrix}
  P\Phi P&P\Phi Q\\
  Q\Phi P&\varepsilon^{-1}Q\mathscr BQ+Q\Phi Q
 \end{pmatrix}.
\]

For spectral parameter \(z\), the exact Feshbach operator is

\[
 F_\varepsilon(z)
 =P\Phi P-z
 -P\Phi Q
  \left(\varepsilon^{-1}Q\mathscr BQ+Q\Phi Q-z\right)^{-1}
  Q\Phi P.
\]

If the complement has a uniform gap

\[
 \|\mathscr BQ\xi\|\ge\delta\|Q\xi\|,
 \qquad\delta>0,
\]

then, for bounded \(\Phi\) and \(z\) in a fixed compact low-energy set away
from the complement spectrum,

\[
 \left\|
 \left(\varepsilon^{-1}Q\mathscr BQ+Q\Phi Q-z\right)^{-1}
 \right\|=O(\varepsilon).
\]

More explicitly, whenever

\[
 \varepsilon\bigl(\|Q\Phi Q\|+|z|\bigr)<\delta,
\]

the Neumann-resolvent estimate gives

\[
 \left\|
 \left(\varepsilon^{-1}Q\mathscr BQ+Q\Phi Q-z\right)^{-1}
 \right\|
 \le
 \frac{\varepsilon}
 {\delta-\varepsilon(\|Q\Phi Q\|+|z|)}.
\]

Consequently

\[
 F_\varepsilon(z)=D_F-z+O(\varepsilon)
\]

in operator norm, with correction bounded by

\[
 \frac{\varepsilon\|P\Phi Q\|\,\|Q\Phi P\|}
 {\delta-\varepsilon(\|Q\Phi Q\|+|z|)}.
\]

This is the finite-dimensional core of the low-energy theorem.

### Theorem 6.1 (fixed-vacuum spacetime compression)

At a fixed internal vacuum let

\[
 \mathcal D_\varepsilon
 =D_M\otimes1+\gamma_5\otimes
  (\varepsilon^{-1}\mathscr B+\Phi),
 \qquad \{D_M,\gamma_5\}=0,
\]

where \(P=\mathbf1_{\{0\}}(\mathscr B)\) is spacetime-independent,
\(Q=1-P\), and
\(\|\mathscr BQ\xi\|\ge\delta\|Q\xi\|\).  For \(|z|\le\Lambda\), put

\[
 r_\varepsilon(z)
 =\frac1{\delta/\varepsilon-\|Q\Phi Q\|-|z|}.
\]

Whenever the denominator is positive, the exact complement resolvent has norm
at most \(r_\varepsilon(z)=O(\varepsilon)\), because

\[
 \left(D_M\otimes Q+\gamma_5\otimes
  \varepsilon^{-1}Q\mathscr BQ\right)^2
 =D_M^2\otimes Q+\varepsilon^{-2}(Q\mathscr BQ)^2.
\]

Consequently the exact Feshbach correction is bounded by

\[
 \|Q\Phi P\|^2r_\varepsilon(z)=O(\varepsilon).
\]

Uniformly on every contour separated from the spectrum of

\[
 A=D_M^{\mathcal E_F}+\gamma_5\otimes D_F,
\]

the generalized resolvents and their Riesz projectors converge in norm at
rate \(O(\varepsilon)\).  Thus \(A\), not merely the matrix \(P\Phi P\),
governs the actual low spectrum.  The explicit block-resolvent estimate and
proof are in SPECTRAL_TRIPLET_THREE_GATE_CLOSURE_v94.md, Theorem 3.1.

### Target Theorem 6.2 (varying-vacuum family compression)

For a smooth spacetime-parameter family of APS operators, assume:

1. graph-norm smoothness of the family and its APS domains;
2. a uniform boundary gap, or a fixed compatible spectral section;
3. \(C_{\mathrm{cok}}\) uniformly, so the kernel bundle has constant rank;
4. a uniform spectral gap on its orthogonal complement;
5. bounded graph commutators of the horizontal connection with the vertical
   family;
6. a bounded real, grading-odd field \(\Phi\) with the required Hom-line
   structure.

Then the low-energy resolvent of the full adiabatic operator is, after the
canonical kernel-bundle identification, norm-resolvent equivalent to

\[
 D_M^{\mathcal E_F}+\gamma_5\otimes D_F
\]

up to \(O(\varepsilon)\), where

\[
 \nabla^{\mathcal E_F}=P\nabla^{\mathscr H}P
\]

is the projected Berry/Bismut--Freed connection.

**Status:** the fixed-vacuum theorem is proved above and allows arbitrary
bounded spacetime dependence in \(\Phi(x)\).  The displayed family statement
remains conditional only when the *internal vacuum itself* varies, so that
\(P(x)\) and the APS domains acquire horizontal derivatives.  Such a family may
generate a flavour/kernel-bundle connection, but this does not by itself
derive the independent Pati--Salam gauge connection.

---

## 7. Dependency and noncircularity

The intended logical order is

\[
\begin{array}{c}
Y^{14}\text{ Cartan--spin data}
\\ \Downarrow
\\
(\mathcal A_{\mathrm{PS}},V_{16},J_F,\gamma_F)
\\ \Downarrow
\\
\text{selected relative APS data on }W
\\ \Downarrow
\\
P=\mathbf1_{\{0\}}(\mathscr B_{\mathrm{rel}}),
\quad \mathcal E_F=P\mathscr H
\\ \Downarrow
\\
\text{global zero-order field }\Phi,
\quad D_F=P\Phi P
\\ \Downarrow\quad (P\Phi_M P\ne0)
\\
\mathcal A_{\mathrm{SM}}
=\operatorname{Eq}_{\mathrm{1st}}(D_F)
\\ \Downarrow
\\
\text{compressed almost-commutative triple.}
\end{array}
\]

The Standard Model algebra is selected only after the nonzero parent-level or
boundary-level Majorana field has been constructed.  One must not begin with
the reduced Standard Model spectral action, use it to activate \(\Phi_M\), and
then present that activation as the cause of the same reduction.

---

## 8. Exact status ledger

| Obligation | Required output | Current status |
|---|---|---|
| Polarized K3 forcedness | decide whether the selected vacuum fixes a smooth complex/Kahler direction and resolution chamber | closed negatively: it fixes the collapsed wall, not a polarization; see `SELECTED_VACUUM_POLARIZED_K3_GATE_v94.md` |
| Canonical wall realization | construct a polarization-free orbifold operator and domain at \(\boldsymbol\zeta=0\) | closed relative to the selected orbifold metric and Wilson coefficient lines; see `CANONICAL_ORBIFOLD_COMPRESSION_GATE_v94.md` |
| FI-regulator independence | prove smooth McKay resolutions converge to the wall projector for every fixed generic chamber | closed for cutoff-preglued regulators, raywise and uniformly away from secondary walls |
| Definite interior realization | one selected \((W,g_W,E_a,A_a)\), collar and Fredholm extension | closed at the canonical orbifold wall, relative to its metric and coefficient lines; smooth regulators are auxiliary |
| Relative APS domains and self-adjoint completion | compact-resolvent \(\mathscr B_a\) and canonical \(P_a\) | closed after a definite representative is chosen |
| Index localization | \(\operatorname{ind}A_a=1\) in all three sectors | closed under selected root-norm/cap hypotheses |
| Adjoint coercivity | \(\ker A_a^*=0\) | closed throughout the effective marked chamber; no canonical complex K3 point is required for this rank statement |
| Regular-sector selection | all three blocks are physical | closed conditionally by cover pushforward; not a consequence of the index alone |
| External \(V_{16}\) product | three Pati--Salam families | mathematically defined; physical identification open |
| CPT completion | real balanced carrier | closed |
| Global Majorana Hom-line map | globally defined off-diagonal \(\Phi_M\) | closed for existence and APS compatibility; \(H_{ab}=E_a^{-1}\otimes E_b^{-1}\) |
| Boundary generation field | allowed charged collective field and tensor | direction/support derived; conversion, normalization and activation open |
| Fixed-vacuum matrix compression | standard product formula | proved in Theorem 3.1 under the listed hypotheses |
| Uniform family kernel bundle | smooth rank-three family space | unnecessary at fixed vacuum; varying-vacuum extension remains conditional |
| Feshbach/adiabatic estimate | low-energy spectral equivalence | proved at fixed vacuum with \(O(\varepsilon)\) norm-resolvent and Riesz bounds |
| Numerical Yukawa data | evaluated overlap matrices | open |
| Standard Model equalizer | \(\mathcal A_{\mathrm{SM}}\) for nonzero decomposable Majorana entry | closed |

---

## 9. Immediate proof programme

### Gate C0: select the microscopic relative operator

#### C0 adjudication

`SELECTED_VACUUM_POLARIZED_K3_GATE_v94.md` closes the forcedness question
negatively for the smooth route.  The selected-vacuum data retain the oriented
period three-plane and select the collapsed condition \(\Sigma\perp E_6\), but
they contain neither a distinguished unit Kahler direction in \(\Sigma\) nor
a signed generic FI/resolution ray.  The residual \(SO(3)\) action on the
hyperkahler frame has no fixed unit vector, while \(\zeta=0\) lies on every
root wall.  Therefore a smooth polarization cannot be a canonical function of
the currently retained invariants.

For the smooth construction introduce the explicit premise

> \(C_{\mathrm{pol}}\): a marked smooth polarized K3
> \((X,I,[\omega_\varepsilon])\) resolving the selected \(E_6\) wall, with a
> generic signed FI ray, effective root orientation, and holomorphic root
> lines \(E_a\).

This is additional geometric input unless it is later derived dynamically or
proved auxiliary by a chamber-independent wall-limit theorem.  The alternative
is to construct a canonical singular/orbifold Fredholm realization at
\(\zeta=0\), in which case no smooth polarization need be physical input.

#### Canonical singular C0 realization

`CANONICAL_ORBIFOLD_COMPRESSION_GATE_v94.md` now constructs that alternative.
For each sector,

\[
 \mathcal E_{a,0}
 =E_a^W\cup_M[B^4\times\mathbb C_{\chi_a}/T^*]
\]

is unique up to orbifold-line isomorphism; the harmonic connection is unique
up to gauge once the orbifold metric and Chern class are fixed; and the link
gap makes the conic Dirac realization unique.  Cutting the compact orbifold
defines the intrinsic transmission domain without choosing the disputed APS
normal sign.

The local ALE model contributes no \(L^2\) kernel or cokernel for the audited
harmonic McKay connections.  The follow-up gate
`ORBIFOLD_COERCIVITY_AND_TAME_RESOLUTION_GATE_v94.md` verifies the
Kronheimer--McKay scaling estimates and hence the tameness of the canonical
 cutoff-preglued regulator.  The resolvent-smoothed graph-defect estimate in
`VACUUM_MARKING_AND_RIESZ_CLOSURE_v94.md` proves that every fixed generic FI
ray has the same wall projector, uniformly on compact sets of directions away
from secondary walls.  An optional exact/action-selected family still needs
its own weighted comparison because the manuscript does not specify one.

The C1 problem has now been solved on the canonical orbifold operator.  Its
three clutching lines were identified with rigid McKay root sheaves.  That
identification has been
audited: a simultaneous McKay-normalized triple exists.  The rigidity gate
selects the geometry-compatible representatives
\(u_0=(1,-1,0^6)\),
\(u_1=\tfrac12(1,-1,1,-1,-1,-1,-1,-1)\), and
\(u_2=\tfrac12(-1,-1,1,1,-1,-1,-1,-1)\).  On the concrete marked K3 they are
the fixed divisors \(C_7\), \(C_7+C_8\), and
\(2C_1+2C_2+C_4+C_5+2C_6+C_7+2C_8\), respectively.  Hence
\(h^0(E_a)+h^0(E_a^{-1})=1\), \(H^1(E_a)=0\), and orbifold adjoint coercivity
holds.  The
\(E_6\)-Weyl representative is nevertheless irrelevant to the wall operator:
its changes are supported in the contracted cap and vanish on \(W\).
The alternative colour-\(A_2\) Weyl quotient is unavailable from the existing
fibre/Wilson action because that action cannot change the geometric Chern
class on \(W\).

Gate C0 is consequently closed on the wall route:

1. **C0a (closed):** the canonical wall operator and chamber-independent
   preglued regulator remove \(C_{\mathrm{pol}}\) from the physical ledger.
2. **C0b (closed relative to the selected orbifold metric and coefficient
   lines):** the harmonic orbifold connections and compatible McKay
   resolutions give \((W,g_W,E_a,A_a)\).
3. **C0c (closed):** the link gap fixes the minimal/self-adjoint singular
   domain and the intrinsic transmission formulation removes the normal-sign
   ambiguity.

Display one definite smooth realization

\[
 (W,g_W,E_a,A_a),\qquad a=0,1,2,
\]

including the product collar, outward-normal convention, exact APS and
adjoint APS projectors, and either a smooth resolution/polarization or a
specified singular Fredholm extension at the collapsed wall.  The preferred
route is to derive the harmonic/Chern connection and metric from the selected
vacuum or action.  Merely choosing an arbitrary generic compatible connection
would prove existence of compressible representatives, not derivation from
the bundle.

#### Candidate C0 realization

There is a concrete existence route that does not require a closed formula
for the Kronheimer metric:

1. fix a marked polarized K3 surface \((X,I,[\omega])\) on the intended
   partial-\(E_6\) locus, including the embedded/truncated \(E_6\) cap and the
   three selected root classes \(u_a\) of type \((1,1)\);
2. use the Calabi--Yau theorem to select the unique Ricci-flat K3 metric in
   \([\omega]\);
3. since \(\operatorname{Pic}^0(X)=0\), realize each integral \((1,1)\) class
   by its holomorphic line and choose its Hermitian--Einstein/Chern connection,
   unique up to unitary gauge after normalization;
4. restrict these data to \(W=\overline{X\setminus P_{E_6}}\), fix the
   boundary character gauge, and specify either an exact product-collar
   deformation with its transgression term or the corresponding non-product
   APS/Calderon realization;
5. prove that the boundary gap survives this passage and record the resulting
   self-adjoint domains.

This would produce one definite operator up to unitary gauge from a
**polarized K3 datum**.  The audit now shows that bare \(Y^{14}\) does not
select the complex structure, Kahler class, signed resolution ray, cap radius,
or collar realization.  The first three belong to \(C_{\mathrm{pol}}\); the
last two remain part of the operator-realization theorem.

### Gate C1: selected-operator cokernel

This gate is closed on the canonical wall operator and throughout every
effective marked tame-resolution chamber:

\[
 \|(A_a)^*\phi\|^2\ge\varepsilon_a\|\phi\|^2
\]

on the complementary APS domains.  Rigidity of the three McKay root sheaves
gives the positive estimate and hence exactly three kernel lines.

### Gate C2: explicit kernel representatives

Construct normalized \(\psi_a\in\ker A_a\), analytically where possible and
numerically otherwise, and verify their boundary traces against the Calderon
and APS projectors.  This turns the Yukawa problem into explicit overlap
integrals rather than an abstract finite matrix.

### Gate C3: global Hom-line field

The global and domain parts are closed.  The sector-\((a,b)\) line is
\(E_a^{-1}\otimes E_b^{-1}\); a smooth interior-supported map is automatically
compatible with the particle and CPT APS domains, and nonzero-compression
witnesses exist.  The remaining C3 obligation is physical: derive a canonical
normalization and a stable nonzero profile from the microscopic action.

### Gate C4: fixed-vacuum compression certificate

Using finite-dimensional bases of the three kernels and the recovered
\(V_{16}\oplus\overline V_{16}\) carrier, verify:

\[
 [P,\pi(a)]=[P,J]=[P,\gamma_F]=0,
 \quad
 (P\Phi P)^*=P\Phi P,
 \quad
 J(P\Phi P)=(P\Phi P)J,
\]

and reproduce the Standard Model first-order equalizer.  This certificate
should test a derived projected matrix, not insert a target \(D_F\).

### Gate C5: adiabatic estimate

Closed at fixed internal vacuum by Theorem 6.1: the uniform complement gap
controls the full \(P^\perp\Phi P\) block and gives norm-resolvent and Riesz
convergence at \(O(\varepsilon)\).  Only a varying-vacuum extension still needs
graph-smooth APS domains and horizontal commutator bounds.

---

## 10. Source map

The ingredients consolidated here are currently distributed across:

- `spectral_algebra_paper/y14_spectral_algebra.tex`, Sections on inherited
  finite KO-six kinematics, the product triple, activation, and scope;
- `interface_work/family_boundary_bulk_map.md`, for the three relative APS
  blocks, kernel functor, and exact obstruction ledger;
- `interface_work/proof_round6/actual_kernel_theorem.md`, for the cokernel
  equivalence, generic result, countermodel, and selected-operator gap;
- `interface_work/proof_round2/real_graded_family_product.md`, for the
  self-adjoint APS completion, reality obstruction, CPT-balanced carrier, and
  global Majorana Hom-line requirement;
- `SPECTRAL_CONNECTION_REDIRECT_v94.md`, for the no-finite-rank-band theorem on
  the unquotiented metric fibre;
- `BOUNDARY_EFT_GENERATION_FIELD_DERIVATION_v94.md`, for the local generation
  field and its conditional nonzero phase.

The compression theorem is therefore not a new postulate.  It is the missing
operator statement that assembles these established pieces while exposing
exactly where new geometry is still required.

---

## Postscript (2026-08-04, gate 438: cap-kernel source correction)

Every statement in this document that sources the family lines from the literal negative-cap APS kernels (ker D^+_{P,a,APS} on P_{-E6}) must be read with the gate-438 correction: those kernels VANISH (ker = coker = 0 for all a, per the committed localization theorem), so the literal cap-kernel source is the zero object.  The three rank-one family spaces live on the CANONICAL COMPLETED-WALL/TRANSMISSION operator (K_a = ker A_a = Ran P_{0,a}); the separately named outward-APS realization has (dim ker, dim coker) = (1+r_a, r_a) and its equality with the transmission realization is OPEN pending a domain-equivalence theorem.  See `LOCAL_ADE_FAMILY_OPERATOR_TRANSPORT_GATE_v94.md` SS2.

**Addendum (gate 442):** the transmission-vs-outward-APS equality left OPEN above is now a theorem (`APS_TRANSMISSION_DOMAIN_EQUIVALENCE_GATE_v94.md`, 20/20): discrepancy = dim ker A_a = 0 on the committed record, so both realizations carry the same (1, 0) sector data.
