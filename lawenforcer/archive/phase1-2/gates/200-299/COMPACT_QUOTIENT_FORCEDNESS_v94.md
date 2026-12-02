# Compact-quotient forcedness gate (SC252)

## Question

Does replacing the noncompact metric fibre

\[
F_0=SL(4,\mathbb R)/SO(4)
\]

by a compact locally symmetric quotient \(M_\Gamma=\Gamma\backslash F_0\)
follow from the existing metric-bundle derivation, or does it add an
independent global assumption?

## Exact gate

A compact quotient is acceptable as the *derived* physical Lorentzian theory
only if the preceding ontology selects, up to physically irrelevant
equivalence,

1. a torsion-free cocompact lattice \(\Gamma<SL(4,\mathbb R)\);
2. its embedding/conjugacy class and spin/global bundle data;
3. its covolume, or a derived normalization that removes covolume dependence;
4. a spectrum independent of any remaining admissible quotient choice.

Finiteness of a trace is not by itself a selection principle.  The quotient
must also be forced by the same data from which the claimed observables are
derived.

## Finite-cover obstruction

Assume one admissible lattice \(\Gamma\) has been supplied and let
\(\Gamma'\subset\Gamma\) have finite index \(m>1\).  Then

\[
M_{\Gamma'}\longrightarrow M_\Gamma
\]

is an \(m\)-sheeted local isometry and

\[
\operatorname{Vol}(M_{\Gamma'})
=m\operatorname{Vol}(M_\Gamma).
\]

The two spaces have the same local symmetric-space metric, dimension, local
curvature tensor, Lie algebra, channel representation, and local differential
operator symbol.  Nevertheless their global spectra need not agree, their
ordinary heat traces are extensive in the covolume, and their determinants
and infrared gaps change.  Therefore any criterion constructed solely from
the already-derived local data assigns the same admissibility to both but
cannot select between their absolute predictions.

This is not cured by rigidity.  Mostow/strong rigidity constrains the metric
*after a lattice has been chosen*; it does not derive the lattice from
\(SL(4,\mathbb R)/SO(4)\).

SC252 verifies the covering mechanism independently using cycle graphs and
its continuum circle counterpart.  A degree-\(m\) cover preserves every local
neighbourhood while

\[
\lambda_1\mapsto m^{-2}\lambda_1,\qquad
\det{}'\Delta\mapsto m^2\det{}'\Delta,
\]

and the ultraviolet heat trace scales by \(m\).  Dividing by volume makes the
local heat density cover-independent, but that abandons the absolute
normalization which compactification was invoked to provide.

## Relation to the programme's topology

The existing discrete/topological ingredients (the spherical-space-form,
ADE/K3, and conformal-circle sectors) do not currently construct a
cocompact lattice in \(SL(4,\mathbb R)\), prove its torsion/spin properties, or
fix its covolume.  A map from those data to a unique \(\Gamma\) would be a new
theorem and is presently absent.

## Verdict

**The compact quotient fails the canonicity/forcedness gate.**  It is a valid
family of infrared regulators or additional global models, and it does make
ordinary traces finite.  It is not presently the theory derived by the
metric-bundle framework: choosing \(\Gamma\) injects new physical information,
and admissible finite covers change the quantities one hoped to predict.

The recommended sequence therefore advances to the relative-vacuum EFT
branch.  A compact quotient should be reconsidered only if an independent
construction derives a unique lattice and proves quotient-independence (or a
measurable physical dependence) of the target observables.

## Reproduction

```powershell
python scripts/252_compact_quotient_forcedness.py
```

Expected result: `SC252 RESULT: 22/22 checks passed`.
