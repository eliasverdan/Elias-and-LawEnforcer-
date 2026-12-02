# Three-gate closure for the spectral-triplet derivation

## Outcome

The three remaining obligations do not have the same logical status.

1. **The three-sector carrier is selected, conditionally.**  The
   cover-pushforward theorem removes the separate premise
   \(C_{\mathrm{sel}}\): the coefficient is the regular deck module
   \(\chi_0\oplus\chi_1\oplus\chi_2\), uniquely up to the already-fixed affine
   relabelings of \(\mathbb Z_3\).  This retains the conditionality of the
   committed cap enumeration and the declared family nondegeneracy axioms.
2. **A global Majorana Hom-line operator exists.**  There is no remaining
   topological or APS-domain obstruction to a bounded global off-diagonal
   operator, and a global Hom-bundle map can be chosen with nonzero
   compression.
3. **Nonzero activation is not forced by the present theory.**  Zero obeys all
   structural axioms, index theory cannot detect the coefficient, and the
   minimally transferred scalar action has a reachable minimum at zero.  New
   matched dynamics or an explicit nonzero-vacuum premise is necessary.  The
   exact Hom-line one-loop audit sharpens this: at the natural spectral
   matching scale the fermion determinant has positive zero-profile
   curvature; the transferred \(H\sim\Delta^2\) variable has zero
   \(\Delta\)-Hessian and a positive computed tree-plus-fermion quartic; and
   the only explicit radiative branch requires
   \(G_4\Lambda^2>169.048608716095\ldots\), whereas strict matching gives
   \(G_4^{\rm bare}=0\).
4. **Low-energy spectral equivalence is proved at a fixed internal vacuum.**
   The complement gap and spacetime chirality anticommutation give an
   \(O(\varepsilon)\) Feshbach correction, including the full
   \(P^\perp\Phi P\) term.  The low Riesz projectors therefore converge to
   those of \(D_M^{\mathcal E_F}+\gamma_5\otimes D_F\).

Thus the irreducible physical input is now the activation of a nonzero
Majorana coefficient, not the existence of the Majorana bundle map.  The
varying-vacuum family theorem and numerical overlaps are separate refinements.

---

## 1. Physical selection of the regular three-sector carrier

Let \(p_X:\widetilde X\to X\) be the selected three-sheeted deck cover and let
\(L_a\), \(a\in\mathbb Z_3\), be its character lines.  Adopt the committed cap
enumeration

\[
 \mathfrak s_a=\mathfrak s_0\otimes L_a
\]

and the family-sector nondegeneracy conditions already recorded in the
programme.  Let \(D_{\rm phys}\) be self-adjoint, \(J\)-real and
deck-covariant, with the commutative \(Y^{14}\) one-form fluctuation sector and
the committed character restrictions at the cap.

### Theorem 1.1 (regular-sector selection)

Under these hypotheses,

\[
 D_{\rm phys}=p_{X*}(p_X^*D_X)=D_X\otimes1_{E_P},
 \qquad
 K_{\rm phys}\cong
 \operatorname{Ind}_{Q_8}^{T^*}{\bf1}
 =\chi_0\oplus\chi_1\oplus\chi_2.
\]

The decomposition is unique up to

\[
 a\longmapsto\pm a+c,
 \qquad a,c\in\mathbb Z_3,
\]

which is exactly the existing torsor translation and deck-orientation
convention.

### Proof

The commutative fluctuation calculus acts trivially on the deck coefficient:

\[
 a[D\otimes1_K,b]=(a[D,b])\otimes1_K.
\]

Thus it cannot delete, duplicate or mix family sectors.  Deck covariance makes
the coefficient commutant circulant, and Fourier transformation diagonalizes
it into \(\chi_0,\chi_1,\chi_2\).  Frobenius induction for
\(Q_8\triangleleft T^*\) identifies the cover pushforward with their regular
sum.  The committed cap enumeration identifies the \(a\)-th summand with the
APS problem for \(\mathfrak s_0\otimes L_a\).  Every permutation of three
characters is affine over \(\mathbb Z_3\), so the stated conventions exhaust
the ambiguity.

This theorem eliminates an *additional* \(C_{\mathrm{sel}}\) premise.  It does
not turn the committed cap enumeration or declared nondegeneracy conditions
into consequences of the bare bundle.

---

## 2. Construction of the global Majorana Hom-line operator

Write

\[
 c_1(\det\mathfrak s_a)=2u_a,
 \qquad E_a=\mathcal O(D_a),
 \qquad c_1(E_a)=u_a.
\]

Charge conjugation changes \(2u_a\) to \(-2u_a\).  A Clifford-scalar
zero-order map from sector \(b\) to the CPT copy of sector \(a\), written as

\[
 S_{\mathfrak s_b}\otimes H_{ab}
 \longrightarrow S_{\overline{\mathfrak s_a}},
\]

requires

\[
 -2u_a=2u_b+2c_1(H_{ab}).
\]

Hence

\[
 \boxed{
 H_{ab}=E_a^{-1}\otimes E_b^{-1},
 \qquad c_1(H_{ab})=-(u_a+u_b).}
\]

This sector-dependent formula explains the earlier no-go for one common,
everywhere invertible charged line on all three sectors.

### Proposition 2.1 (global existence and a nonzero compression witness)

For each allowed pair \(a,b\), the required smooth Hom-line has nonzero global
sections.  In addition, if \(0\ne\psi_b\in\ker A_b\) and
\(0\ne J\psi_a\in\ker\overline A_a\), the full zero-order Hom bundle contains
a smooth section \(T_{ab}\), supported away from the boundary, for which

\[
 \langle J\psi_a,T_{ab}\psi_b\rangle_{L^2}\ne0.
\]

Its self-adjoint \(J\)-real completion, tensored with the intrinsic
right-neutrino species map, is a genuine global Majorana perturbation with
nonzero APS compression.

### Proof

Rigidity supplies a root section \(s_a\) of \(E_a\), unique up to scale.  With
the Hermitian line metrics, \(s_a^*\otimes s_b^*\) is a smooth section of
\(E_a^{-1}\otimes E_b^{-1}=H_{ab}\).  It may vanish on the root divisors, so it
is not the forbidden perfect common isomorphism, but it supplies the
geometric Hom-line direction.

For a direct nonzero-compression witness, unique continuation gives an
interior open set on which both zero modes are nonzero.  Choose
\(0\le\chi\in C_c^\infty(W^\circ)\), not identically zero, in that set and
define

\[
 T_{ab}(x)v
 =\chi(x)\,J\psi_a(x)
  \langle\psi_b(x),v\rangle .
\]

Then

\[
 \langle J\psi_a,T_{ab}\psi_b\rangle
 =\int_W\chi\,|J\psi_a|^2|\psi_b|^2>0.
\]

The map is a smooth global section of the required full Hom bundle.  Its
interior support gives zero boundary trace, so it preserves every homogeneous
APS/transmission boundary condition.  Self-adjointness and \(J\)-reality are
obtained by adding the adjoint and \(J\)-image.

This witness is not claimed to be the dynamically selected Clifford-scalar
profile.  It proves that global topology and the APS domain do not force the
compressed Majorana block to vanish.  Evaluating the compressed matrix element
of the distinguished root-section profile remains an explicit overlap
calculation.

### Theorem 2.2 (activation obstruction)

The current bundle, spectral-triple axioms, APS index data and minimally
transferred scalar action do not imply

\[
 P\Phi_M P\ne0.
\]

### Proof

If \(\Phi_M\) is allowed, then \(\lambda\Phi_M\) obeys the same linear bundle,
reality, grading and domain conditions for every scalar \(\lambda\), including
\(\lambda=0\).  Ordinary index theory is invariant under bounded zero-order
perturbations.  Before symmetry breaking, a bare Pati--Salam-equivariant
boundary intertwiner is forbidden; after reduction, the right-neutrino block
is a singlet and symmetry permits both zero and nonzero coefficients.  The
finite neutrino block can already be invertible at zero Majorana coefficient
when the Dirac-neutrino coupling is nonzero.  Finally, the transferred scalar
functional presently in the programme has an accessible minimum at zero
charged profile.  None of these mechanisms excludes \(\lambda=0\).

Therefore geometry supplies the allowed line and a direction only up to scale.
Activation needs one genuinely new ingredient:

- a matched boundary/ALE action with a normalized interaction whose stable
  vacuum has \(\lambda\ne0\);
- a topological/asymptotic condition that distinguishes the nonzero phase; or
- an explicit nonzero-vacuum/nondegeneracy premise.

Only after that input does the completed equalizer theorem imply

\[
 \mathcal A_{\rm PS}\longrightarrow\mathcal A_{\rm SM}.
\]

---

## 3. Fixed-vacuum spacetime Feshbach theorem

Let \(M\) be compact Riemannian spacetime.  Let \(D_M\) be self-adjoint with

\[
 \{D_M,\gamma_5\}=0.
\]

Let \(\mathscr B\) be the self-adjoint vertical relative/orbifold operator,
\(P=\mathbf1_{\{0\}}(\mathscr B)\), \(Q=1-P\), and suppose

\[
 \|\mathscr BQ\xi\|\ge\delta\|Q\xi\|.
\]

At a fixed internal vacuum, \(P,Q,\mathscr B\) are independent of spacetime.
Let \(\Phi(x)\) be any bounded self-adjoint zero-order interaction and set

\[
 \mathcal D_\varepsilon
 =D_M\otimes1+\gamma_5\otimes
  (\varepsilon^{-1}\mathscr B+\Phi).
\]

On \(P\mathscr H\) define

\[
 A=D_M^{\mathcal E_F}+\gamma_5\otimes D_F,
 \qquad D_F=P\Phi P,
\]

and put

\[
 m=\|Q\Phi Q\|,
 \qquad w=\|Q\Phi P\|.
\]

### Theorem 3.1 (generalized norm-resolvent compression)

Fix \(\Lambda>0\).  If \(|z|\le\Lambda\) and

\[
 \frac{\delta}{\varepsilon}>m+\Lambda,
\]

then the \(Q\)-block

\[
 C_\varepsilon
 =D_M\otimes Q+\gamma_5\otimes
  (\varepsilon^{-1}Q\mathscr BQ+Q\Phi Q)
\]

obeys

\[
 \|(C_\varepsilon-z)^{-1}\|
 \le r_\varepsilon(z)
 :=\frac1{\delta/\varepsilon-m-|z|}.
\]

The exact Feshbach operator is

\[
 F_\varepsilon(z)
 =A-z-W^*(C_\varepsilon-z)^{-1}W,
 \qquad W=Q(\gamma_5\otimes\Phi)P,
\]

so

\[
 \|F_\varepsilon(z)-(A-z)\|
 \le w^2r_\varepsilon(z)=O(\varepsilon).
\]

If

\[
 \operatorname{dist}(z,\operatorname{spec}A)\ge\eta>0,
 \qquad w^2r_\varepsilon(z)<\eta,
\]

then, with \(\iota:P\mathscr H\hookrightarrow\mathscr H\),

\[
 \begin{aligned}
 &\|(\mathcal D_\varepsilon-z)^{-1}
       -\iota(A-z)^{-1}\iota^*\|\\
 &\quad\le
 \frac{w^2r_\varepsilon}{\eta(\eta-w^2r_\varepsilon)}
 +\frac{2wr_\varepsilon}{\eta-w^2r_\varepsilon}
 +r_\varepsilon
 +\frac{w^2r_\varepsilon^2}{\eta-w^2r_\varepsilon}
 =O(\varepsilon).
 \end{aligned}
\]

### Proof

First omit \(Q\Phi Q\) and write

\[
 C_\varepsilon^0
 =D_M\otimes Q+\gamma_5\otimes
  \varepsilon^{-1}Q\mathscr BQ.
\]

Because \(\{D_M,\gamma_5\}=0\),

\[
 (C_\varepsilon^0)^2
 =D_M^2\otimes Q
  +\varepsilon^{-2}(Q\mathscr BQ)^2
 \ge\delta^2\varepsilon^{-2}Q.
\]

Thus unbounded horizontal momentum cannot cancel the vertical gap.  Adding
the bounded \(Q\Phi Q\) block and \(z\) gives the complement resolvent bound by
a Neumann argument.

The Schur-complement identity gives \(F_\varepsilon(z)\) exactly.  Its
correction has norm at most \(w^2r_\varepsilon\).  The resolvent identity gives

\[
 \|F_\varepsilon^{-1}-(A-z)^{-1}\|
 \le
 \frac{w^2r_\varepsilon}
 {\eta(\eta-w^2r_\varepsilon)}.
\]

The two off-diagonal blocks are each bounded by

\[
 \frac{wr_\varepsilon}{\eta-w^2r_\varepsilon},
\]

and the \(Q\)-block is bounded by

\[
 r_\varepsilon+
 \frac{w^2r_\varepsilon^2}{\eta-w^2r_\varepsilon}.
\]

Adding the four block bounds proves the estimate.

### Corollary 3.2 (low Riesz-projector convergence)

Let \(\Gamma\subset\{|z|\le\Lambda\}\) be a contour in the resolvent set of
\(A\), separated from its spectrum by \(\eta>0\).  For sufficiently small
\(\varepsilon\), it is also in the resolvent set of
\(\mathcal D_\varepsilon\), and

\[
 \left\|
 \frac1{2\pi i}\oint_\Gamma
  (\mathcal D_\varepsilon-z)^{-1}\,dz
 -\iota\left[
 \frac1{2\pi i}\oint_\Gamma(A-z)^{-1}\,dz
 \right]\iota^*
 \right\|=O(\varepsilon).
\]

Hence the actual low-energy spectral subspace, with multiplicities, converges
to that governed by
\(D_M^{\mathcal E_F}+\gamma_5\otimes D_F\), not merely by \(P\Phi P\).

This theorem permits arbitrary bounded spacetime dependence in \(\Phi(x)\).
A genuinely varying internal vacuum \(P(x)\), or horizontal connections that
do not preserve \(P\), require the additional Berry/Bismut--Freed
graph-commutator estimates.  That is a strict extension, not a gap in the
standard fixed-vacuum product theorem.

---

## 4. Revised derivation ledger

| Obligation | Result |
|---|---|
| Three rank-one APS kernels | proved at the canonical wall and stable under tame resolution |
| Physical regular direct sum | proved by cover pushforward, conditional on the committed cap enumeration and declared nondegeneracy axioms |
| Global Majorana Hom line | constructed; \(H_{ab}=E_a^{-1}\otimes E_b^{-1}\) |
| Nonzero Majorana compression | existence proved in the full Hom bundle; the distinguished root-profile overlap is not yet evaluated |
| Majorana activation | closed negatively through the exact fermion determinant; the Wilsonian branch needs \(G_4\Lambda^2>169.0486\ldots\), while strict matching gives \(G_4^{\rm bare}=0\) |
| Fixed-vacuum low spectrum | proved by the \(O(\varepsilon)\) Feshbach estimate and Riesz convergence |
| Varying-vacuum family theorem | conditional on graph-smooth APS domains and horizontal commutator bounds |
| Standard Model equalizer | proved whenever the selected Majorana coefficient is nonzero |

The full spectral triplet is therefore derived **conditionally on activation**.
There is no longer a separate three-sector selection premise and no longer a
fixed-vacuum low-energy spectral-equivalence gap.
