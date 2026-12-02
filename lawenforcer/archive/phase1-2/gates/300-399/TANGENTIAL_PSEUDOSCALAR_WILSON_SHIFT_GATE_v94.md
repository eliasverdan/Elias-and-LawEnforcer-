# Tangential pseudoscalar and Wilson-shift gate

**Date:** 2026-07-18
**Verification:** `scripts/314_tangential_pseudoscalar_wilson_shift_gate.py`
(53/53 PASS)

## 1. Question and answer

SC313 showed that the canonical deck orientation

\[
 X=\frac{U-U^\dagger}{i\sqrt3}
   =\operatorname{diag}(0,1,-1)
\]

together with the pointed bridge \(C_{0L}\) and light bridge \(S_{12}\)
generates the full Hermitian \(M_3\) support.  What remained was a coefficient
problem: does the actual \(Y^{14}\) tangential/boundary/ALE operator provide a
nonzero pseudoscalar that can multiply \(X\), survive the Galois involution,
and couple differently to the four fermion species?

The result is a partial positive result inside a strict negative theorem.

> **Tangential pseudoscalar no-go.** Every real scalar spectral functional of
> the present bare tangential operator is equal on the conjugate
> \(\chi_1,\chi_2\) sectors.  Hence its deck-odd coefficient
> \(\operatorname{Tr}(Xf(B))=F_1-F_2\) vanishes.  The local thirteen-dimensional
> Clifford volume element does not evade this statement: on the irreducible
> boundary spinor module it is the scalar \(-1\), not an independent chirality.

> **Wilson-shift lemma.** Cyclically shifting the Galois-even affine-\(E_6\)
> profile by a species Wilson residue does produce a nonzero \(X\) component.
> Its exact coefficients are \(0,+25/192,-25/192\) for residues \(0,1,2\).
> This is genuine species-sensitive orientation data.

> **Normalization obstruction.** That coefficient belongs to a positive
> Kähler/propagator metric.  In the matched single-sector construction it is
> removed by real canonical field normalization.  The normalized mass
> candidates retain their repeated singular value, commuting Gram operators,
> and common generalized-CP reality.  It is therefore not the missing cubic
> boundary vertex.

Thus the gate does not close the full Dirac/Majorana problem.  It improves the
status by deriving the species-sensitive orientation coefficient that SC313
had left open, while proving that the coefficient is kinematic rather than a
zero-order mass source.

## 2. The actual local \(13\)-dimensional pseudoscalar

The SC302 tangential module is

\[
 S_{13}=\mathbb C^2\otimes\mathbb C^{16}\otimes\mathbb C^2
       \cong\mathbb C^{64},
\]

with thirteen Clifford generators

\[
 \begin{aligned}
 G_{\Sigma,i}&=\gamma_i^{(3)}\otimes1\otimes\sigma_1,\\
 G_{F,a}&=1\otimes\gamma_a^{(9)}\otimes\sigma_2,\\
 G_c&=1\otimes1\otimes\sigma_3.
 \end{aligned}
\]

Their ordered volume product is, in the explicit representation,

\[
 \Omega_{13}=G_1\cdots G_{13}=-1_{64}.
\]

This is the expected odd-dimensional Clifford fact: the volume element is
central and acts as a scalar on an irreducible complex module.  There is no
independent boundary chirality grading analogous to an even-dimensional
\(\gamma_*\).  Consequently a proposed insertion
\(\Omega_{13}f(B)\) differs from \(f(B)\) only by an overall sign and cannot
distinguish the two nontrivial deck characters.

## 3. Spectral-functional cancellation theorem

Write the character decomposition of the tangential Hilbert space as

\[
 \mathcal H=\mathcal H_0\oplus\mathcal H_1\oplus\mathcal H_2,
 \qquad
 U|_{\mathcal H_q}=\omega^q.
\]

The geometric real structure exchanges the conjugate sectors,

\[
 J:\mathcal H_1\longrightarrow\mathcal H_2,
 \qquad JB_1J^{-1}=B_2.
\]

Therefore, for every real Borel function \(f\) for which the relevant
ordinary, relative, or semifinite trace exists,

\[
 \operatorname{Tr}_{\mathcal H_1}f(B_1)
 =\operatorname{Tr}_{\mathcal H_2}f(B_2).
\]

Since \(X\) has eigenvalues \((0,1,-1)\),

\[
 \operatorname{Tr}\!\left[Xf(B)\right]
 =\operatorname{Tr}_{\mathcal H_1}f(B_1)
  -\operatorname{Tr}_{\mathcal H_2}f(B_2)=0.
\]

This covers in particular:

- heat traces and spectral-action functions of \(B^2\);
- real log-determinant densities;
- the sign/eta functional;
- any real inversion-paired class sum on \(S^3/T^*\).

The exact APS values make the cancellation explicit:

\[
 \eta(\chi_0)=\frac{167}{144},
 \qquad
 \eta(\chi_1)=\eta(\chi_2)=-\frac{25}{144},
 \qquad
 \eta_X=\eta(\chi_1)-\eta(\chi_2)=0.
\]

The common \(SL(4,\mathbb R)/SO(4)\) Plancherel and conformal factors do not
alter the conjugate-character equality.  The exact conjugate DtN relative
defect from SC307 also remains zero.  A local gravitational scalar or
gravitational Chern--Simons density is character-blind and cannot provide
the missing coefficient either.

## 4. The Wilson-shift lemma

The Fourier-transformed affine-\(E_6\) tip metric is

\[
 K^{(0)}=\operatorname{diag}\!\left(\frac{13}{32},\frac23,\frac23\right).
\]

Put

\[
 a=\frac{13}{32},\qquad b=\frac23,
 \qquad b-a=\frac{25}{96}.
\]

A species Wilson residue \(r\in\mathbb Z_3\) cyclically translates the
character label.  The three shifted metrics are

\[
 \begin{aligned}
 K^{(0)}&=\operatorname{diag}(a,b,b),\\
 K^{(1)}&=\operatorname{diag}(b,b,a),\\
 K^{(2)}&=\operatorname{diag}(b,a,b).
 \end{aligned}
\]

Every diagonal matrix has a unique decomposition in
\(\{1,X,X^2\}\).  Its \(X\) coefficient is
\((K_{11}-K_{22})/2\), hence

\[
 c_X^{(0)}=0,
 \qquad
 c_X^{(1)}=\frac{b-a}{2}=\frac{25}{192},
 \qquad
 c_X^{(2)}=-\frac{25}{192}.
\]

Moreover

\[
 P_{12}K^{(1)}P_{12}=K^{(2)}.
\]

Thus the charged profiles are not separately Galois invariant, but the
residue-labelled family is Galois covariant.  This is exactly the structure
needed for different Wilson residues to couple orientation differently to
different species without introducing a new generation matrix by hand.

This is the positive content of the gate.

## 5. Why it remains Kähler rather than Yukawa data

Let the three affine charge supports be

\[
 \begin{aligned}
 M_0&=D E_{00}+O(E_{12}+E_{21}),\\
 M_1&=O(E_{01}+E_{10})+D E_{22},\\
 M_2&=O(E_{02}+E_{20})+D E_{11},
 \end{aligned}
\]

where

\[
 D=\frac{167}{288},\qquad O=-\frac{25}{288}.
\]

If the shifted positive metric is generously assigned to the corresponding
species channel, canonical normalization gives

\[
 \widehat M_r=(K^{(r)})^{-1/2}M_r(K^{(r)})^{-1/2}.
\]

For every \(r\), the singular values are

\[
 \left\{\frac{|D|}{a},\frac{|O|}{b},\frac{|O|}{b}\right\}.
\]

The twofold degeneracy therefore survives exactly.  Each
\(\widehat M_r\widehat M_r^\dagger\) is diagonal, all three Gram operators
commute, and all normalizing transformations are real positive.  They cannot
generate a relative complex coefficient or a nonzero Jarlskog invariant.

The distinction is categorical:

\[
 \boxed{\text{species-sensitive kinetic orientation}\ne
        \text{species-sensitive zero-order Dirac vertex}.}
\]

The nonzero \(25/192\) is therefore a useful derived coefficient, but it does
not replace \(g_\partial\), \(y_R\), or the dynamically nonzero charged
generation profile.

## 6. Relation to the existing Wilson/instanton mechanism

The existing nonperturbative ledger contains

\[
 \operatorname{CS}(W_4)=\frac1{24},
 \qquad
 \operatorname{CS}(W_4^2)=\frac16
\]

in its committed interpolation representatives.  This gives a nonzero
charged-sector odd component \((1/24-1/6)/2=-1/16\) and certainly distinguishes
Wilson sectors.

It does not contradict the tangential no-go.  It is not a real scalar
functional of the bare conjugate tangential blocks.  It uses the selected
\(SU(4)\)-breaking Wilson embedding and a nonperturbative interpolation.  At
tree-level \(\theta=0\), its instanton factor is a real scalar weight
\(e^{-S}\).  It can control hierarchies and sector populations, but a real
weight alone does not construct the missing boundary trilinear map

\[
 \Phi_X\otimes\overline\psi_{L,f}\otimes\psi_{R,f}\longrightarrow\mathbb C.
\]

This also clarifies the relationship to the independent relative-EFT and
non-Wilson reduction work:

- the spectral/boundary lane classifies the finite algebra and all allowed
  generation support;
- the Wilson/instanton lane can provide species-dependent real weights;
- neither result substitutes for the independent non-Wilson Standard Model
  reduction;
- a future mixed vertex could connect the lanes, but no such connection has
  yet been derived.

## 7. Exact remaining gate (corrected by SC315)

The shortest remaining test is now not another scalar trace.  Those are
excluded by the theorem above.  SC315 additionally shows that the initially
proposed species-resolved three-point coefficient

\[
 y_f^{(X)}=
 \left.
 \frac{\delta^3\Gamma_{\rm rel}}
 {\delta\Phi_X\,\delta\overline\eta_{L,f}\,\delta\eta_{R,f}}
 \right|_{\Phi=\eta=0,W=W_4}
\]

and its equivalent zero-mode matrix element

\[
 y_f^{(X)}=
 \left\langle\psi^{(0)}_{L,f},
 \mathcal V_X\psi^{(0)}_{R,f}\right\rangle_{\partial/ALE}
\]

are not Pati--Salam invariant as written: \(\Phi_X\) is gauge neutral while
the Dirac bilinear requires a bidoublet carrier.  The first allowed Dirac
object, evaluated separately for \(u,d,e,\nu\), is

\[
 \Gamma^{(4)}_{f,X;A}
 =\frac{\delta^4\Gamma_{\rm rel}}
 {\delta\Phi_X\,\delta H_A\,
  \delta\overline\eta_{L,f}\,\delta\eta_{R,f}},
 \qquad H_A\in(1,2,2)\ \text{or}\ (15,2,2).
\]

The available Majorana object instead contains the composite
\(\Phi_X\Delta\Delta\psi_R\psi_R\) carrier.  SC315 computes the conditional
radial-generation factor as \(0.288041305519\), but the strict bare coupling
is zero and the collective-coordinate tensor/phase remain open.

A positive completion requires all of the following:

1. the gauge-completed \(\mathcal V_{X,A}\) must arise from genuine
   \(Y^{14}\) boundary/ALE and bidoublet fields,
   not an inserted endomorphism;
2. at least one \(\Gamma^{(4)}_{f,X;A}\) must be nonzero after zero-mode
   saturation;
3. the four coefficients must not all be proportional;
4. at least one relative phase must survive the common generalized-CP
   transformation;
5. the induced quadratic term must be supercritical if the field is to
   acquire a nonzero profile.

If this mixed coefficient vanishes, the bare spectral lane has a definitive
full-mixing/CP no-go.  If it is nonzero, the already proved SC313 algebraic
closure immediately supplies the full \(M_3\) operator support.

## 8. Status

The present status is therefore

\[
 \boxed{
 \begin{array}{c}
 \text{full generation-matrix support: proved},\\
 \text{species-sensitive orientation in the shifted Kähler metric: proved},\\
 \text{bare tangential pseudoscalar source: excluded},\\
 \text{normalized cubic mass vertex and charged condensate: open}.
 \end{array}}
\]

This is stronger than simply saying that the coefficient is unknown: the
large class of scalar spectral/eta/DtN candidates is now closed, and the one
surviving Wilson-shift effect has been isolated and shown not to be a mass
vertex.
