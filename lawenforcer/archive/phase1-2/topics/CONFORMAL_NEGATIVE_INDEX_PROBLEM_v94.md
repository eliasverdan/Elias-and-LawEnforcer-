# Conformal negative index: the compactified v94 trace is not globally Pi1

**Date:** 2026-07-13  
**Status:** foundational correction discovered during WP-7.7B.
**Propagated 2026-07-13:** manuscript now carries
`rem:conformal-index-correction` (after `thm:krein-jtrace`'s proof) plus
erratum brackets in `def:krein-structure`, `thm:krein-jtrace`,
`thm:seven-seven-vacuum-jtrace`, and the corrected Q1 phrasing in
`rem:noncompact-definability`.  The "immediate next theorem" below is
**delivered at model level** by script 204 (18/18 PASS): uniform Agmon
angle under the script-202 perturbation, trace-class sectorial heat
difference for every proper time, and the corrected infinite-rank
first-variation condition `Tr(Pi_conf Q1 Pi_conf e^{-tP0}) = 0` established
MODE-WISE by an exact structural identity (so(eta)-invariance of the conformal
direction; `2(1+4 lambda) tr(eta^{-1}S) = 0` on the det-fixed sl(4) coset).
See SEVEN_SEVEN_NONPERTURBATIVE_ROADMAP_v94.md section 7.

## Finding

The manuscript's pointwise DeWitt metric has one negative conformal line after base Wick rotation. That statement is correct:

\[
T_h\operatorname{Sym}^2(T^*X)
=E_+\oplus E_-,\qquad \dim E_-=1.
\]

It does not imply that the global field space is a Pontryagin space `Pi1`. On a compactified base/internal section `M`, the negative field sector is

\[
\mathcal K_-=L^2(M,E_-).
\]

Unless `M` is a single point, this space is infinite-dimensional. In a Fourier/eigenfunction basis, every scalar conformal mode supplies another negative vector. Compactification makes the modes discrete but leaves countably infinitely many of them.

Therefore

\[
\dim\mathcal K_-=\infty,
\]

not one.

## Where the current argument changes category

`def:krein-structure` first describes the negative object as the conformal field direction and then states `rank(P_-)=1` on the global Hilbert space. These are different notions:

- the negative **bundle rank** is one;
- the negative **Hilbert/Krein index** is infinite.

Script 88 makes the distinction visible. Its conformal factor is a circle tower

\[
p_m=2\pi m/L,\qquad m\in\mathbb Z,
\]

and the unrotated trace contains `sum_m exp(+t p_m^2)`. Thus the script itself uses infinitely many wrong-sign modes. Its successful operation is

\[
\sum_m e^{+tp_m^2}\quad\longrightarrow\quad
\sum_m e^{-tp_m^2},
\]

the Gibbons--Hawking--Perry rotation of the entire conformal field contour.

By contrast, the formula

\[
\operatorname{Tr}_J f
=\operatorname{Tr}f-2\operatorname{Tr}(P_-f),
\qquad \operatorname{rank}P_-=1,
\]

changes only one global vector. It cannot flip an infinite Fourier tower and cannot turn the divergent wrong-sign heat sum into the convergent theta sum. Script 203 verifies this directly.

## Consequences

1. The automatic finite-index definitizability theorem for `Pi_k` cannot be invoked with `k=1` for the global conformal field space.
2. H1 as checked in script 88 proves positivity of the internal Schur blocks, not finiteness of the global conformal index.
3. H2 proves pointwise trace/traceless orthogonality. It can prevent mixing but does not reduce `L^2(M,E_-)` to one dimension.
4. The compactified vacuum result may still be constructed by a full conformal contour rotation or Feynman/sectorial analytic continuation. What fails is its identification with a finite-rank `J`-trace on a Pontryagin `Pi1` space.
5. The rank-one condition derived in the first WP-7.7B pass, `P_-Q1P_-=0`, is not yet the correct global off-vacuum condition because the required global `P_-` projects onto the full conformal field sector and has infinite rank.

## Correct replacement target

Let `Pi_conf` denote the fibrewise multiplication projection onto the conformal line. Globally,

\[
\Pi_{\rm conf}:L^2(M,E_+\oplus E_-)
\longrightarrow L^2(M,E_-)
\]

has infinite rank. The off-vacuum analysis must prove one of the following:

- a sectorial/GHP contour deformation of the whole conformal field that is stable under the lower-order perturbation `W`;
- a Feynman complex-power calculus for the coupled operator with uniform resolvent estimates;
- or a specifically constructed infinite-index Krein functional calculus strong enough to define the desired trace density.

The first variation is correspondingly

\[
\frac d{ds}\Big|_0\operatorname{Tr}_{\rm GHP}f(P_s),
\]

where `Tr_GHP` is defined by the full contour prescription. It cannot be replaced a priori by `Tr(J_conf f(P_s))` with a rank-one global correction.

## Immediate next theorem

The most economical repair is:

> On the compactified ultrastatic vacuum, define the conformal sector by rotating every eigenmode of the scalar conformal operator to the common positive sector. Prove that the bounded/order-one perturbation found in script 202 preserves a common Agmon angle and that the resulting sectorial heat-resolvent difference is trace class for every positive proper time.

This retains the successful numerical content of script 88 and the relative-form bound of script 202, while removing the incorrect global `Pi1` identification.
