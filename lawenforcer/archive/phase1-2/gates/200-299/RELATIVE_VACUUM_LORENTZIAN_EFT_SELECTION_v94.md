# Selection of the physical Lorentzian theory: relative-vacuum EFT (SC253)

> **Status refinement (SC259):** Gate 5 fixes the physical below-cutoff field
> content of this branch.  The wrong-sign trace/conformal mode is not an
> asymptotic degree of freedom and lies above the cutoff,
> \(M_u/\Lambda=\sqrt{189}>1\).  It is integrated out; any claimed trace-sector
> determinant or threshold must re-enter, if at all, as a Gate-6 matching
> coefficient supplied by a unitary constrained or ultraviolet description.

> **Matching status (SC260):** that physical matching map is not presently
> available.  In particular, the Morse gap \(189\) does not by itself fix the
> heavy--light Hessian or the finite Higgs-quartic counterterm.  The selected
> EFT remains consistent with real measured Wilson coefficients below its first
> omitted threshold, but its determinant-derived Higgs and absolute-scale
> claims are conditional until Gate 6 is closed.

## Decision

The framework should presently be formulated as a **local, relative-vacuum
Lorentzian effective field theory**, not as an exact theory defined by an
absolute spectral trace.

This is not an arbitrary preference among four equally viable options.  It is
the only option that survives the completed gates without adding a new global
geometry, a new involution, or a new dynamical weight:

| Candidate | What makes it attractive | Decisive current result |
|---|---|---|
| Compact quotient | Ordinary finite-volume traces | Fails forcedness: \(\Gamma\) is not derived, and finite covers change absolute predictions (SC252) |
| Semifinite twisted dynamics | Uses the physical unequal Plancherel weights | The KMS action preserves the weight but not the ordinary physical \(*\); ordinary BRST repair requires an all-orders counterterm tower (SC251) |
| Covariant averaging | Avoids choosing a compact quotient | A finite invariant total measure is unavailable on the noncompact fibre; normalized averaging either becomes a non-normal/nontracial object or reduces to a per-volume density, not an absolute determinant (SC250–SC251) |
| Relative-vacuum EFT | Preserves the established vacuum operator and ordinary local reality/BRST | Survives, provided its claims are explicitly finite-order and density-valued |

The selection is therefore an exercise in **minimal ontology**.  We keep what
has an operator-level construction and weaken the prediction claim where the
global trace does not exist.

## Exact definition of the selected branch

Let \(W_0\) be the source-free diagonal vacuum and let \(P_0\) be its
gauge-fixed Lorentzian operator.  The physical theory is defined perturbatively
for compactly supported/local fluctuations \(w=W-W_0\) on a globally
hyperbolic base region as follows.

1. **Free theory.** Use the fixed-domain, essentially self-adjoint vacuum
   operator and its causal/Feynman boundary value established in SC247.
2. **Observables.** Use local covariant functionals and the ordinary physical
   involution.  Gauge symmetry is represented by the ordinary BV/BRST complex,
   not by a KMS-twisted reality law.
3. **Fibre dependence.** Integrate the continuous fibre only in local
   Plancherel/heat-kernel **densities**.  Do not assert an ordinary global trace
   for a homogeneous nonzero multiplier.
4. **Renormalization.** Subtract local vacuum coefficients through a declared
   operator/loop order and include every symmetry-allowed local counterterm at
   that order.
5. **Predictions.** State the scale \(E/\Lambda<1\), truncation order, scheme,
   matching scale, and the resulting remainder estimate.  Only quantities
   stable under allowed local counterterm redefinitions count as predictions.

For the established full spatial spectral dimension \(d_s=13\), the simple
mass-shift shadow has

\[
k_{\rm rel}(t)=(4\pi t)^{-13/2}
\big(e^{-tm_1^2}-e^{-tm_0^2}\big).
\]

The leading volume coefficient cancels, but local terms through order \(t^6\)
remain.  Subtracting those finitely many one-loop coefficients leaves
\(O(t^{1/2})\).  The integrated homogeneous expression still grows with fibre
volume; only the renormalized density is being claimed.  SC253 verifies this
distinction explicitly.

At EFT order \(K\), contributions are organized in powers of
\(\epsilon=E/\Lambda\).  Under the standard bounded-coefficient estimate, the
uncomputed tail is bounded by

\[
|R_K|\leq C\frac{\epsilon^{K+1}}{1-\epsilon}.
\]

There are finitely many local operators at each fixed \(K\), but no claim that
one finite counterterm list closes the theory at all orders.  This is exactly
where the EFT avoids the failed all-orders premise of SC251.

## What is already real at operator level

The following components have more than formal status:

- the diagonal vacuum bundle operator, a fixed domain, essential
  self-adjointness, causal/Feynman resolvent boundary value, and the operator
  Wick-rotation identity on the vacuum sector (SC247);
- relative resolvent/heat ideal estimates on the affiliated
  channel-diagonal/normalized-Weyl subsector, with the sharp warning that the
  generic five-term homogeneous perturbation is not ordinary trace class
  (SC234);
- ordinary local matrix involution and algebraic BRST nilpotence when no
  unequal global channel weight is inserted into the gauge functional;
- finite-order local counterterm cancellation, while all-orders closure was
  correctly rejected (SC239/SC251).

These facts provide a free Lorentzian theory and a controlled perturbative
starting point.  They do **not** yet provide the complete interacting EFT.

## Proof package still required

The following items are now the closure programme for this one selected
branch.

### 1. Classical BV closure

Write the complete background-split field/ghost/antifield content and an
action \(S_{\rm BV}\) on a stated common domain.  Prove the classical master
equation

\[
(S_{\rm BV},S_{\rm BV})=0
\]

including the metric-bundle constraint, channel mixing actually retained in
the EFT, and all boundary terms.  The small algebraic check in SC253 is only a
nilpotence sanity test, not this theorem.

### 2. Lorentzian domains and microlocal spectrum condition

Extend the SC247 vacuum construction to the allowed compactly supported
backgrounds: common invariant domain, Green hyperbolicity (or an explicitly
weaker causal parametrix statement), Hadamard two-point functions, and the
wavefront-set conditions needed to multiply distributions in time-ordered
products.

### 3. Local renormalized products

Construct causal time-ordered products (for example by Epstein–Glaser/pAQFT
methods) and prove locality, covariance, causal factorization, scaling, and
the finite counterterm classification at every declared EFT order.  The
global noncompact fibre trace must not re-enter through this construction.

### 4. Quantum BRST/anomaly closure

Prove the quantum master equation modulo the local anomaly cohomology.  This
requires both perturbative/local anomalies and the relative eta or mod-two
global anomaly in the \((7,7)\) fermionic sector.  If a nontrivial anomaly
class remains, the branch is obstructed rather than repaired by an arbitrary
counterterm.

### 5. Physical unitarity

Prove positivity/unitarity on BRST cohomology: causal unitarity of the local
S-matrix, compatibility of the Krein/physical projection with time evolution,
and an optical-theorem/Cutkosky statement at the first nontrivial loop order.
SC247 supplies unitary free evolution; it does not prove interacting
unitarity.

### 6. Matching and decoupling

Derive or measure the Wilson coefficients by matching to the metric-bundle
spectral data, show regulator/scheme dependence cancels in observables, and
prove decoupling of discarded modes to the claimed power in \(E/\Lambda\).
Any coefficient not fixed by matching must be labelled an EFT parameter, not
a forward prediction.

## Falsification gates

The selected branch fails if any of the following occurs:

1. the full retained field content does not satisfy the classical master
   equation on a common domain;
2. a non-removable local or global BRST anomaly is present;
3. the causal physical S-matrix is not unitary on BRST cohomology;
4. infinitely many counterterms contribute at a single fixed target order;
5. a quoted observable depends at the claimed accuracy on the fibre
   exhaustion, gauge fixing, or unmatched regulator data;
6. matching cannot reproduce the coefficients previously advertised as
   derived.

## Status statement to use now

> The metric-bundle programme currently defines an operator-level Lorentzian
> vacuum sector and motivates a local relative-vacuum EFT around it.  Quantum
> corrections are renormalized local spectral densities at a declared finite
> order, not an absolute trace over the noncompact metric fibre.  Full BV/QME
> closure, anomaly cancellation, interacting unitarity, and microscopic
> matching remain to be proved.

That statement makes “what we derive” coincide with “what is actually
constructed.”  Stronger nonperturbative or absolute-normalization claims
should remain suspended unless one of the rejected branches acquires the new
theorem that its gate requires.

## Reproduction

```powershell
python scripts/253_relative_vacuum_eft_selection.py
```
