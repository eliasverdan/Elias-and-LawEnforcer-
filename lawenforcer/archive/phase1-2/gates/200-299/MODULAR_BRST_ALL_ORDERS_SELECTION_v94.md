# Modular BV/BRST all-orders selection test

**Date:** 2026-07-15  
**Status:** standalone negative selection result under the fixed-weight,
ordinary-reality ontology; not propagated to the monolith  
**Verification:** `scripts/251_modular_brst_all_orders_closure.py`

## Executive verdict

SC250 keeps the decomposable semifinite branch alive at the operator-algebra
level.  SC251 asks the stricter physical question: can the canonical physical
weight support the complete local gauge algebra, ordinary reality/unitarity,
and an all-orders finite counterterm class simultaneously?

Under the existing ontology the answer is **no**.

There are two possible gauge implementations:

1. ordinary `*`-automorphisms preserve physical reality, but invariance of the
   fixed weight forces the gauge transformations into the centralizer of the
   density matrix and removes generic channel mixing;
2. KMS-twisted transformations preserve the weight exactly and close as a Lie
   action, but fail the ordinary `*`/reality condition away from the
   centralizer.

SC239's alternative -- retain ordinary gauge transformations and add a local
moment counterterm -- is exact at every fixed finite moment degree.  It does not
give an all-orders completion: the exact resolvent/spectral functional probes
arbitrarily high powers, while the physical densities are transcendental, so
the repair requires an infinite tower of regulator-dependent counterterms.

The semifinite modular completion therefore fails the selection gates unless
the theory adds a dynamical weight, a compensator, or a new twisted involution.
Each is new physical structure, not a consequence presently derived from the
metric-bundle ontology.

## 1. Fixed-weight unitary no-go

At each regular spectral parameter let

\[
 h(\lambda)=\operatorname{diag}(\rho_1(\lambda),\ldots,\rho_4(\lambda)),
 \qquad
 \Phi_h(X)=\operatorname{tr}(hX).
\]

Every `*`-automorphism of `M4(C)` is inner, `alpha_u(X)=uXu^*`, with `u`
unitary.  It preserves the weight for every `X` iff

\[
 \Phi_h(uXu^*)=\Phi_h(X)
 \quad\forall X
 \quad\Longleftrightarrow\quad
 u^*hu=h.
\]

For ordinary unitary `u`, this is equivalent to `[u,h]=0`.  On the regular set
the four densities are generically distinct, so the invariant unitary group is
the diagonal centralizer.  Infinitesimally,

\[
 \delta_K\Phi_h(X)=\operatorname{tr}([h,K]X),
\]

which vanishes for every observable iff `[h,K]=0`.

Thus no fixed faithful physical weight with unequal channel densities admits
the full local channel-mixing gauge group as weight-preserving
`*`-automorphisms.

## 2. Exact KMS symmetry and the reality obstruction

The KMS automorphism at imaginary modular time is

\[
 \sigma_{-i}(X)=hXh^{-1}.
\]

The finite twisted action

\[
 T_u(X)=uX\sigma_{-i}(u^*)
\]

preserves the weight exactly by the KMS identity.  Its infinitesimal version

\[
 \delta_c^\sigma X=cX-X\sigma_{-i}(c)
\]

also satisfies

\[
 [\delta_c^\sigma,\delta_d^\sigma]
 =\delta_{[c,d]}^\sigma,
 \qquad
 \Phi_h(\delta_c^\sigma X)=0.
\]

So there is no Lie-algebra or Wess--Zumino obstruction at this stage.

The obstruction is physical reality.  `sigma_{-i}` is not a
`*`-automorphism:

\[
 \sigma_{-i}(X)^*=\sigma_{+i}(X^*).
\]

For noncentral `u`, a self-adjoint `X` is not carried to a self-adjoint
`T_u(X)`.  Likewise the infinitesimal transformation has no fixed Hermitian or
anti-Hermitian parity.  This is precisely the general difficulty that twisted
spectral-triple gauge constructions must solve with additional reality data.

Within v94, no such twisted involution has been derived.  The earlier test that
no constant Krein/fundamental symmetry implements the lambda-dependent modular
ratio prevents identifying it with the existing `J` structure.

## 3. Why the SC239 repair is not all-orders finite

For observables of fibre degree at most `N`, SC239 constructs a polynomial
counterterm

\[
 q_a^{(N)}=-\Pi_N^w(\rho_a)
\]

whose moments cancel the ordinary gauge anomaly through degree `N`.  This is a
valid finite-order renormalization statement.

The exact functional is not finite-degree.  Resolvents and spectral regulators
contain

\[
 (A+sB)^{-k}
 =A^{-k}\sum_{n=0}^{\infty}
 (-1)^n {k+n-1\choose n}(sBA^{-1})^n,
\]

with nonzero coefficients at every order for a generic perturbation.  Quantum
loops likewise generate arbitrarily high local operators in the conceded
non-renormalizable gravitational/gauge EFT.

The physical densities contain `tanh` and `coth` factors and are not
polynomials.  Therefore no finite `q_a` can match all their moments.  Taking
`N` to infinity produces an infinite regulator-dependent counterterm tower,
which fails the finite-predictivity selection criterion.

The gauge variation of the regulator, held fixed in SC239, begins at the same
higher orders and does not remove this conclusion.

## 4. Selection result

The following combination is impossible on the current unquotiented branch:

- fixed physical Plancherel weight;
- ordinary positive `*`/reality structure;
- full local channel-mixing gauge algebra;
- exact all-orders invariance;
- finite symmetry-determined counterterm class.

At least one must be changed.

Permitted reopenings are:

1. **dynamical weight:** transform `h` with the fields and supply its kinetic,
   constraint and BRST sectors;
2. **compensator:** add a modular/Stueckelberg field restoring ordinary
   reality;
3. **twisted involution:** construct a positive physical Hilbert structure in
   which the KMS action is real and unitary;
4. **restrict the gauge group:** retain only the centralizer, which does not
   reproduce the intended interacting Pati--Salam/SM theory.

Options 1--3 are new theories.  They should not be adopted merely to save the
trace; each would require its own uniqueness and low-energy correspondence
derivation.

## 5. Programme consequence

Under the agreed selection rule -- preserve the existing ontology and do not
add unforced structure -- the semifinite twisted completion is **closed
negative** as the fundamental all-orders theory.

The recommended sequence therefore advances to:

1. test whether a compact quotient is forced or uniquely selected by existing
   geometry; and
2. construct the relative-vacuum EFT in parallel, since it remains the maximal
   formulation supported without an absolute trace.

The decomposable semifinite weight remains useful for vacuum and finite-order
relative calculations.  What is closed is its promotion, without new physical
input, to the complete unitary interacting theory.
