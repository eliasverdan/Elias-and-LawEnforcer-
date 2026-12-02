# Curved-fibre spinor-operator gate

## Registration

**Gate:** 587  
**Status at registration:** preregistered, before execution of
`scripts/587_curved_fibre_spinor_operator_audit.py`.  
**Scope:** the Dirac/Lichnerowicz operator on the physical curved fibre

\[
 F=\operatorname{GL}^{+}(4,\mathbb R)/\operatorname{SO}^{+}(3,1)
\]

and only the claim that it has no normalisable spinor zero modes.  This gate
does not edit the monolith or any shared ledger, does not select a family
module, and does not infer a particle mass from a Wick-rotated operator.

The gate audits the seam between:

- the foundation statement that the correctly specified curved-fibre
  Dirac/Lichnerowicz computation is open; and
- the later proposition which applies the scalar Flensted--Jensen rank
  criterion directly to spinor sections and declares the spectrum purely
  continuous.

## 1. Claims being tested

The maintained monolith first states that a tree-level mass or zero-mode
claim requires the correctly specified curved homogeneous-fibre Dirac
operator, its Lichnerowicz endomorphism, and the physical propagation input,
and that this computation is open.  Later it asserts that
\(D_F\) on \(S_F^+\) has purely continuous spectrum and no \(L^2\) zero
modes because

\[
 \operatorname{rank}(G/H)=3
 \ne
 \operatorname{rank}(K/(K\cap H))=1 .
\]

The following implications are separately tested:

\[
\begin{array}{c}
\text{rank mismatch for scalar }L^2(G/H)\\
\Downarrow\ ?\\
\text{no relative scalar discrete series},
\end{array}
\qquad
\begin{array}{c}
\text{no relative scalar discrete series}\\
\Downarrow\ ?\\
\text{no point spectrum or kernel for a twisted spinor Dirac operator}.
\end{array}
\]

The first implication is a theorem in the reductive symmetric-space setting.
The second is not the same theorem.

## 2. Operator data required before a physical spectral claim

The physical DeWitt metric has indefinite signature.  A statement about
the spectrum or \(L^2\) kernel of its Dirac operator must specify at least:

1. the lift of the noncompact isotropy
   \(H=\operatorname{Spin}_0(3,1)\) to the spinor fibre and the resulting
   homogeneous bundle \(G\times_H S\);
2. a positive Hilbert majorant, equivalently a fundamental symmetry
   \(\mathcal J\), for the natural Krein spinor pairing;
3. the closed operator domain and the intended notion of adjointness
   (Hilbert self-adjoint, Krein self-adjoint, or
   \(\mathcal J\)-self-adjoint);
4. completeness or a boundary condition/extension theorem;
5. the measure and normalisability convention;
6. all twists, potentials and determinant-line dependence.

The finite-dimensional \(\operatorname{Spin}(6,4)\) spin representation is
not a unitary representation of the noncompact isotropy for a positive
definite fibre inner product.  Consequently the Hilbert-space induced
representation used for scalar \(L^2(G/H)\) cannot simply be relabelled
\(L^2(G/H,S_F^+)\).

The scalar Flensted--Jensen criterion classifies discrete
\(G\)-subrepresentations in the scalar regular representation
\(L^2(G/H)\).  A spinor bundle instead involves a nontrivial isotropy
representation and requires its own twisted Plancherel/branching analysis.
Moreover, the absence of group discrete series for
\(\operatorname{SL}(4,\mathbb R)\) does not mean that its unitary dual is
empty or that every induced vector-bundle operator has already been
classified.

## 3. Exact determinant-line splitting

Away from the degenerate value \(\lambda=-1/4\), the central determinant
direction is orthogonal to the traceless orbit:

\[
 F\cong\mathbb R_t\times
 Z,\qquad
 Z=\operatorname{SL}(4,\mathbb R)/\operatorname{SO}_0(3,1).
\]

Writing \(h=h_0+a q\), with
\(\operatorname{tr}(q^{-1}h_0)=0\), gives

\[
 G_{\lambda,q}(h_0,aq)=0,\qquad
 G_{\lambda,q}(aq,aq)=4(1+4\lambda)a^2.
\]

At the selected value \(\lambda=-1/2\), the determinant line is the fourth
negative direction and has norm \(-4a^2\).  The traceless block has
signature \((6,3)\), so the full tangent signature is \((6,4)\).

This product direction is useful analytically, but it does not by itself
choose a positive Hilbert realization of the pseudo-Riemannian Dirac
operator.

## 4. Named conditional realization

For a bounded, exact statement, define the following additional analytic
structure.

**Definition (translation-invariant product Wick realization,
\(\mathsf{PW}\)).**  Choose:

1. a complete Riemannian Wick rotation
   \(g_W=dt^2+g_Z^W\) on \(\mathbb R_t\times Z\);
2. the product spinor bundle and positive Hilbert space
   \[
   \mathcal H_W=L^2(\mathbb R,dt)\widehat\otimes
   L^2(Z,S_Z);
   \]
3. an essentially self-adjoint product Dirac operator on
   \(C_c^\infty(\mathbb R\times Z,S_W)\),
   \[
   D_W=c(dt)\bigl(\partial_t+D_Z\bigr),
   \]
   with \(D_Z\) self-adjoint;
4. twists and connections pulled back from \(Z\), with no
   \(t\)-dependent potential, weight, boundary, compactification or domain.

Equivalent Clifford conventions may place factors of \(i\) or a grading in
the product formula; the invariant content required below is

\[
 D_W^2=-\partial_t^2+D_Z^2
\]

as a nonnegative quadratic form.

### Conditional theorem

**Theorem 587.A (determinant-line zero-mode exclusion).**  Under
\(\mathsf{PW}\),

\[
 \boxed{\ker_{L^2}D_W=\{0\}.}
\]

**Proof.**  For \(\psi\) in the closed operator domain,

\[
 \|D_W\psi\|^2
 =
 \|\partial_t\psi\|^2+\|D_Z\psi\|^2.
\]

If \(D_W\psi=0\), both nonnegative terms vanish.  Thus
\(\partial_t\psi=0\) distributionally, so \(\psi\) is constant along the
full line \(\mathbb R_t\).  A nonzero constant is not square-integrable
against \(dt\), hence \(\psi=0\).  Equivalently, Fourier transformation in
\(t\) gives

\[
 \widehat{D_W^2}(\xi)=\xi^2+D_Z^2;
\]

an \(L^2\) zero mode would have to be supported at the measure-zero set
\(\xi=0\) and lie in \(\ker D_Z\), which again gives the zero vector.
\(\square\)

This proof does not require a scalar Flensted--Jensen rank criterion and
does not require \(\ker D_Z=0\).  It also does not prove that every part of
the spectrum is absolutely continuous, nor does it apply after adding
\(t\)-dependent twists, a confining potential, a weighted measure, a
boundary, or a compact determinant direction.

Most importantly, \(\mathsf{PW}\) is an added positive analytic
realization.  Until a comparison theorem identifies its kernel with that of
a specified physical Krein operator, Theorem 587.A is not an unconditional
theorem about the Lorentzian-fibre Dirac operator.

## 5. Lichnerowicz sign audit

The monolith prints the convention

\[
 D_Y^2=\nabla^{Y,*}\nabla^Y+\frac{R(Y)}4
\]

and elsewhere fixes

\[
 R_F=-36.
\]

In that same convention the fibre entry is therefore

\[
 \boxed{\frac{R_F}{4}=-9,}
\]

not \(+36/4=+9\).  The sign error is not a harmless display issue: a
negative zeroth-order term cannot supply the advertised positive
Lichnerowicz lower bound.  On the indefinite physical fibre,
\(\nabla^*\nabla\) is not a nonnegative elliptic Laplacian in any case, so
neither a positive mass nor a tachyon follows without the missing operator
realization and dimensional scale.

## 6. Preregistered tests and kills

### T1 -- source seam

Locate both the earlier OPEN statement and the later unconditional no-go.
The gate fails if either is silently ignored.

### T2 -- exact DeWitt algebra

At \(\lambda=-1/2\), verify trace/traceless orthogonality, trace norm
\(-4\), traceless inertia \((6,3)\), full inertia \((6,4)\), and
\(R_F/4=-9\).

### T3 -- theorem scope

Record separately:

- the scalar relative-discrete-series rank criterion;
- the twisted spinor induced representation;
- the missing positive Hilbert/Krein/domain data.

**Kill K1:** treating the scalar criterion as a theorem for spinor sections.  
**Kill K2:** assuming the noncompact isotropy spin representation is a
positive-unitary fibre representation.  
**Kill K3:** using the word “spectrum” without a closed operator and
adjointness convention.

### T4 -- product/Wick theorem

Verify the exact Clifford anticommutation identity in finite matrix models
and register the Fourier/energy proof of Theorem 587.A.

**Kill K4:** claiming the theorem for a \(t\)-dependent potential, weight,
boundary or compactification.  
**Kill K5:** promoting the Wick theorem to the physical Krein operator
without a comparison theorem.

### T5 -- sign and propagation

Locate the printed \(+36/4=9\) entry against the committed \(R_F=-36\).

**Kill K6:** retaining a positive mass-bound interpretation after the sign
correction.

## 7. Preregistered exits

### EXIT P -- physical no-go proved

This exit requires all physical Krein/fundamental-symmetry/domain data, a
valid twisted-spinor spectral theorem, and a proof that the physical
\(L^2\) kernel vanishes.  A scalar rank calculation is insufficient.

### EXIT N -- old proof fails; product/Wick conditional negative

The scalar-to-spinor inference fails, but Theorem 587.A proves
\(\ker_{L^2}D_W=0\) under the explicitly added \(\mathsf{PW}\) realization.
The physical Lorentzian-fibre question remains open.

### EXIT O -- fully open

Neither a valid physical operator theorem nor the product/Wick zero-mode
theorem survives the registered tests.

## 8. Result

**Post-gate-586 regression execution:** 2026-08-14, using the bundled
Python 3.11 environment.  **25/25 computed checks passed; five standard
analytic/reductive facts were reported separately as sourced assertions.**

**VERDICT: EXIT N -- OLD SPINOR PROOF FAILS; PRODUCT/WICK CONDITIONAL
NEGATIVE; PHYSICAL KREIN-DIRAC ZERO-MODE QUESTION OPEN.**

The exact audit establishes:

1. the scalar rank mismatch \(3\ne1\) excludes scalar relative discrete
   series in \(L^2(G/H)\), but does not prove the asserted spectrum of the
   twisted homogeneous spinor bundle;
2. the original later proposition did not specify the fundamental symmetry,
   positive Hilbert majorant, closed domain, adjointness convention or
   twisted Plancherel theorem needed for the physical pseudo-Riemannian
   operator; gate 586 now states that limitation and leaves the physical
   operator/domain open;
3. in the printed Lichnerowicz convention \(R_F=-36\) gives
   \(R_F/4=-9\); gate 586 has replaced the former \(+9\) entry by \(-9\)
   and removed its positive-mass-bound interpretation;
4. under the explicitly additional translation-invariant product Wick
   realization \(\mathsf{PW}\), the determinant-line factor proves
   \(\ker_{L^2}D_W=0\) without using Flensted--Jensen;
5. no comparison theorem currently transfers that conditional Wick result
   to the physical Krein operator.

The first two executions returned 24/25 because one static source needle
expected dollar-delimited \(t\) while the preregistration used
\(\backslash(\,\backslash)\) delimiters.  The needle was narrowed to the
unchanged structural phrases “pulled back from” and “dependent potential.”
No hypothesis, threshold, theorem or exit was changed.

After gate 586 repaired the monolith, the unmodified certificate returned
21/25: the four failures were exactly the stale regression expectations that
the old spinor assertion, scalar-to-spinor inference, unitary-dual leap and
\(+9\) table entry were still present.  Those four static checks now require
the repaired scope proposition, absence of the unitary-dual leap, and the
corrected \(-9\)/no-positive-bound entry.  No exact algebra, analytic
assertion, product-Wick hypothesis, theorem or verdict was changed.

## Reproducibility

Run:

    python scripts/587_curved_fibre_spinor_operator_audit.py

The certificate uses exact rational matrix algebra and static source checks.
Standard analytic results used in the infinite-dimensional product proof are
reported as sourced assertions rather than disguised as finite computation.
