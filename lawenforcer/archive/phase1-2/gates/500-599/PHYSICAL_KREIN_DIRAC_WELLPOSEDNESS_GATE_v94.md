# Physical curved-fibre Krein--Dirac well-posedness gate

## Registration

**Gate 591 -- 2026-08-14**  
**Status at registration:** preregistered, before execution of
`scripts/591_physical_krein_dirac_wellposedness_gate.py`.  
**Scope:** only the intrinsic operator data for the pseudo-Riemannian Dirac
expression on

\[
 F=\operatorname{GL}^{+}(4,\mathbb R)/\operatorname{SO}_{0}(3,1),
 \qquad \operatorname{sign}(G_{-1/2})=(6,4).
\]

This gate asks whether the actual homogeneous spinor bundle and Dirac
expression determine, without an extra Wick rotation, observer, Euclidean
metric, polarization or boundary prescription:

1. a homogeneous spin structure and spinor bundle;
2. a fundamental symmetry and positive Hilbert majorant;
3. a closed dense operator domain; and
4. a symmetry-compatible Krein-self-adjoint realization.

It does **not** calculate a spectrum, kernel, mass, heat trace or spectral
action.  It does not identify the conditional product-Wick operator of
Gate 587 with the physical pseudo-Riemannian operator.

## 1. Fixed objects and meanings

Let

\[
 G=\operatorname{GL}^{+}(4,\mathbb R),\qquad
 H=\operatorname{SO}_{0}(3,1),\qquad F=G/H.
\]

At the Lorentz form \(q_0\), the isotropy representation is the action of
\(H\) on \(\operatorname{Sym}^{2}(\mathbb R^{3,1})^{*}\), equipped with the
DeWitt form at \(\lambda=-1/2\).  A *natural* datum in this gate means a
\(G\)-equivariant datum on the homogeneous bundle.  A construction made
after choosing a Cartan involution, maximal negative distribution,
Riemannian Wick metric, observer field or boundary condition is recorded
only as an auxiliary-choice construction.

A fundamental symmetry \(\mathcal J\) is a bounded involution, self-adjoint
for the nondegenerate spinor pairing \([\ ,\ ]\), such that
\((u,v)_{\mathcal J}=[u,\mathcal Jv]\) is positive definite.  Statements
about a Hilbert adjoint, closure or Krein self-adjointness must name the
Hilbert topology and domain on which those words are used.

## 2. Preregistered tests

### T1 -- homogeneous spin lift

Decompose the tangent isotropy representation under a maximal compact
\(\operatorname{SO}(3)\subset H\), track the positive and negative DeWitt
blocks, and test the lift of

\[
 H\longrightarrow \operatorname{SO}_{0}(6,4)
\]

to \(\operatorname{Spin}_{0}(6,4)\).  Distinguish existence of the
homogeneous spinor bundle from existence of a positive spinor metric.

**Kill K1:** treating the algebraic half-spin module of
\(\operatorname{Spin}(6,4)\) as, by itself, a positive Hilbert fibre.

### T2 -- invariant fundamental symmetry

Test whether the isotropy action on the spinor fibre preserves a positive
definite Hermitian form.  Equivalently, test whether a \(G\)-invariant
fundamental symmetry/Hilbert majorant exists.  The test must use the actual
noncompact isotropy action, not merely the compact subgroup used in the
Pati--Salam branching.

**Kill K2:** calling a Cartan/observer-dependent fundamental symmetry
canonical.  
**Kill K3:** claiming invariance under all of \(G\) after reducing to a
maximal compact subgroup.

### T3 -- domain and adjointness

For the invariant pseudo-Riemannian Dirac differential expression, inventory
what the homogeneous geometry fixes and what it does not fix:

- the indefinite spinor pairing and invariant density;
- a Hilbert completion;
- minimal/maximal or other closed domains;
- boundary/asymptotic conditions at infinity;
- the notion of Hilbert or Krein adjoint.

Formal symmetry on compactly supported smooth sections is not accepted as
self-adjointness of a closed realization.

**Kill K4:** using geodesic completeness alone as an elliptic
essential-self-adjointness theorem in split signature.  
**Kill K5:** using the graph closure to claim self-adjointness without proving
equality with the appropriate adjoint domain.

### T4 -- auxiliary-choice construction

Record the strongest statement that follows after choosing a smooth maximal
negative distribution/spacelike reflection and its lifted spinor
fundamental symmetry.  Check that this supplies a positive majorant and a
dense minimal graph closure when the formal Dirac expression is closable.
Any Krein-self-adjoint extension or equality of minimal and maximal domains
must be separately assumed or proved.

**Kill K6:** transferring the product-Wick theorem of Gate 587 to the
physical Dirac expression without an intertwining/comparison theorem.

### T5 -- canonicity hard stop

If T2 fails, stop before spectrum or kernel.  The final verdict must say
that operator-dependent spectral claims are prescription-dependent until an
additional physical polarization and domain principle is supplied.

## 3. Preregistered exits

### EXIT C -- canonical physical realization

The homogeneous data determine a \(G\)-invariant fundamental symmetry,
positive Hilbert completion and a closed dense Krein-self-adjoint physical
Dirac realization.

### EXIT A -- auxiliary realization only

The homogeneous spinor bundle and formal Dirac expression exist, but a
positive majorant and closed realization require auxiliary choices.  At
least one such construction is mathematically coherent, but it is not
\(G\)-canonical.

### EXIT N -- no well-posed realization established

The spin lift or even an auxiliary closed realization fails the registered
tests.

## 4. Stop rule

Failure of a \(G\)-invariant fundamental symmetry is a hard stop for the
programme's unconditional fibre spectral claims.  Gate 591 may document
auxiliary realizations, but it must not continue to a spectrum, kernel,
zero-mode or mass calculation.

## 5. Result

**Execution:** 2026-08-14, using the bundled Python 3.11 environment.
**26/26 computed checks passed; six standard spin/functional-analytic facts
were reported separately as sourced assertions.**

**VERDICT: EXIT A -- HOMOGENEOUS SPIN BUNDLE EXISTS; ONLY AUXILIARY
POLARIZED CLOSED REALIZATIONS; NO \(G\)-CANONICAL PHYSICAL KREIN--DIRAC.**

### 5.1 The spin lift exists

Under the maximal compact \(\operatorname{SO}(3)\subset H\), the tangent
isotropy module splits as

\[
 \operatorname{Sym}^{2}(\mathbb R^{3,1})^{*}
 \cong
 \underbrace{\mathbf 1\oplus\mathbf 5}_{G_{-1/2}>0}
 \oplus
 \underbrace{\mathbf 1\oplus\mathbf 3}_{G_{-1/2}<0}.
\]

For a generator of \(\pi_1(\operatorname{SO}(3))\), the positive block has
rotation weights \(1,2\), hence winding parity
\(1+2\equiv1\pmod2\); equivalently the certificate obtains the squared-weight
sum \(1^2+2^2=5\).  The negative block has weight \(1\), also odd.  The
restriction of the spin cover to the maximal compact closes precisely when
the \(\operatorname{SO}(6)\) and \(\operatorname{SO}(4)\) loop parities
agree.  They do, so

\[
 H\longrightarrow\operatorname{SO}_0(6,4)
 \quad\text{lifts to}\quad
 H\longrightarrow\operatorname{Spin}_0(6,4).
\]

Thus the homogeneous full spinor bundle exists.  Its complex rank is 32,
with chiral ranks \(16+16\).  This confirms the algebraic half-spin
\(\mathbf{16}\), but also exposes an operator distinction: the even-dimensional
Dirac expression interchanges \(S^+\) and \(S^-\).  It is not a self-adjoint
operator on \(S^+\) alone.

### 5.2 No invariant positive majorant exists

The exact commutant calculation for the Lorentz isotropy action on the
ten-dimensional tangent module has equation rank 98 and nullity 2.  Its
commutant is generated by the identity and the Lorentz trace projector.
Consequently every invariant involution acts by independent signs on the
trace line and the traceless nine-dimensional module.  The four possible
majorant inertias are

\[
 (4,6),\qquad(7,3),\qquad(3,7),\qquad(6,4),
\]

never \((10,0)\).  Hence there is no \(H\)-invariant spacelike reflection
and therefore no \(G\)-invariant reflection-type Hilbert majorant.

There is also no more general invariant positive Hermitian form on the
spinor fibre.  The certificate obtains Killing inertia \((3,3)\) for
\(\mathfrak{so}(3,1)\), and its action on the spin module is nontrivial.  If
that action preserved a positive Hermitian form, its infinitesimal image
would lie in a compact unitary algebra and

\[
 B_\rho(X,Y)=-\operatorname{Tr}(\rho(X)\rho(Y))
\]

would be a positive-definite invariant form on the noncompact simple algebra
\(\mathfrak{so}(3,1)\), a contradiction.  A local fundamental symmetry
compatible with the multiplication algebra would give exactly such an
invariant fibre form.

This is an invariant impossibility result, not a failure to guess a useful
matrix: the full homogeneous symmetry and a positive local Hilbert norm
cannot coexist.

### 5.3 What an auxiliary choice does provide

The certificate constructs an explicit spacelike reflection using the
\(\mathbf1\oplus\mathbf5\) positive and
\(\mathbf1\oplus\mathbf3\) negative splitting above.  Its associated
majorant has inertia \((10,0)\).  It commutes with spatial rotations but not
with boosts.  Geometrically this is an observer/Cartan polarization: it is a
valid extra choice, not an invariant output of \(F\).

After choosing a smooth spacelike reflection \(r\):

1. its spin lift \(\mathcal J_r\) supplies a positive \(L^2\) majorant;
2. the formally Krein-symmetric Dirac expression on
   \(C_c^\infty(F,S)\) is closable, so its minimal graph closure is a closed
   densely defined operator in that chosen topology;
3. if the associated Riemannian metric
   \(G_r(u,v)=G(u,rv)\) is complete, the Baum--Strohmaier theorem makes that
   closure Krein-self-adjoint.

The last statement is a conditional theorem.  The metric-bundle data do not
select \(r\), do not prove completeness for a selected \(r\), and do not
provide a domain principle independent of that polarization.  Formal
\(G\)-covariance remains on compactly supported smooth sections, but a
bounded full-\(G\) action preserving the chosen completion and closed domain
would require a separate proof.

Gate 587's product-Wick realization is another auxiliary construction and is
not an intertwining theorem for this physical expression.

### 5.4 Hard-stop consequence

The programme currently has a natural homogeneous spinor bundle and formal
pseudo-Riemannian Dirac expression, but not a canonical physical spectral
operator.  Therefore its fibre spectrum, kernel, zero modes and masses remain
prescription-dependent.  No such quantity was evaluated in this gate.

The first execution returned 23/26 because three static needles did not strip
Markdown boldface and \(\backslash(\,\backslash)\) delimiters in the
preregistration note.  Those needles were narrowed to the unchanged
structural phrases.  No mathematical test, hypothesis, threshold, stop rule
or exit was changed.

## 6. Primary analytic source

- Alexander Strohmaier, *On Noncommutative and Semi-Riemannian Geometry*,
  **Journal of Geometry and Physics 56** (2006), 175--195,
  [doi:10.1016/j.geomphys.2005.01.005](https://doi.org/10.1016/j.geomphys.2005.01.005),
  especially Sections 4.2 and 5.2--5.3 and Theorem 5.2.
- The essential Krein-self-adjointness result quoted there is due to
  Helga Baum, *Spin-Strukturen und Dirac-Operatoren über
  pseudoriemannschen Mannigfaltigkeiten*, Teubner-Texte zur Mathematik 41
  (1981).  Gate 591 uses the reproduced theorem only with its stated
  completeness hypothesis.

## Reproducibility

Run:

    python scripts/591_physical_krein_dirac_wellposedness_gate.py

The certificate will compute the finite-dimensional lift and invariant-form
obstructions exactly.  Infinite-dimensional functional-analytic statements
will be reported separately as sourced assertions rather than presented as
finite computation.
