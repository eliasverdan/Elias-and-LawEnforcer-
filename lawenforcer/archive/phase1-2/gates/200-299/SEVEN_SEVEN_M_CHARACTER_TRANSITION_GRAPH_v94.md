# SC228 — M-character transition graph and minimal channel algebra

Date: 2026-07-14  
Status: finite channel algebra closed; spectral-variable affiliation remains  
Verification: `scripts/228_m_character_transition_graph.py`

## Result

Let `M=(Z/2)^3` be the determinant-one diagonal sign group and let

\[
\mathcal O=\{\chi_1,\chi_2,\chi_3,\chi_4\},\qquad
\chi_a(\varepsilon)=\varepsilon_a
\]

be the four odd-central channels of SC226.  The even-central character group is

\[
H=\{1,\eta_{12},\eta_{13},\eta_{14}\}\cong(\mathbb Z/2)^2,
\qquad \eta_{ij}(\varepsilon)=\varepsilon_i\varepsilon_j.
\]

Labels differing by `(1,1,1,1)` define the same character on `M`, so
`η12=η34`, `η13=η24`, and `η14=η23`.  Multiplication makes `O` an `H`-torsor.
The nontrivial elements act as

\[
\eta_{12}:(12)(34),\qquad
\eta_{13}:(13)(24),\qquad
\eta_{14}:(14)(23).
\]

These are the three perfect matchings whose union is the complete graph `K4`.

## Why the five-term operator realizes the graph

Under `M`,

\[
\mathfrak p=\operatorname{Sym}^2_0(\mathbb R^4)
\cong 3\cdot1\oplus2\eta_{12}\oplus2\eta_{13}\oplus2\eta_{14},
\]

whereas

\[
\mathfrak{so}(4)
\cong2\eta_{12}\oplus2\eta_{13}\oplus2\eta_{14}.
\]

Therefore:

| term | channel action |
|---|---|
| (a) base/gauge Dirac | base part gives loops; the `so(4)` gauge generators give all three matchings |
| (b) fibre Dirac | M-equivariant, hence channel-preserving |
| (c) Shiab/tangent Clifford | three trivial tangent axes give loops; six off-diagonal axes give all matchings |
| (d) T/Yukawa | an endomorphism of the same spin bundle; it cannot enlarge an algebra already equal to `M4` |
| (e) mean curvature | identity on the fibre spinor, hence channel-preserving |

More generally, since

\[
S_9|_M=4\sum_{a=1}^4\chi_a,
\]

the conjugation representation on `End(S9)` contains only even-central
characters, each of the four characters with multiplicity 64.  Thus the
off-vacuum operator never leaves the odd four-channel sector.

## Algebraic closure and the trace obstruction

Let `P_a` be the four channel projections and `U_η` the transition permutation.
The sixteen products `P_b U_η` are the sixteen matrix units.  Abstractly,

\[
\ell^\infty(\mathcal O)\rtimes H\cong M_4(\mathbb C).
\]

Including the SC226 multiplicity four therefore gives algebraic matrix size
`M16`.  But the four densities, although mutually absolutely continuous, are
not equal pointwise.  This blocks the naïve decomposable algebra

\[
L^\infty(\mathfrak a^*)\bar\otimes M_4(\mathbb C)_{\rm channel}
\]

with the SC226 trace.  If pointwise matrix units made `P_a(E)` and `P_b(E)`
equivalent, traciality would force

\[
\int_E\rho_a\,d\lambda=\int_E\rho_b\,d\lambda
\]

for every measurable `E`, hence `ρa=ρb` almost everywhere, which is false.

The trace-preserving candidate must move the spectral parameter as well.  The
same three double transpositions are Weyl elements, and

\[
\rho_{w_\eta(a)}(w_\eta\lambda)=\rho_a(\lambda).
\]

Therefore simultaneous Weyl/channel action preserves the SC226 trace and
defines the group-measure-space candidate

\[
\mathcal N_{\rm grp}
=\left(\bigoplus_aL^\infty(\mathfrak a^*,\rho_a d\lambda)
\bar\otimes M_4(\mathbb C)_{\rm mult}\right)\rtimes H.
\]

The graph is closed, but the trace selects this spectral action over naïve
pointwise `M4` mixing.

## What remains

This does **not** yet prove affiliation of the actual five-term operator.
The next obstacle is now sharper:

1. determine whether each channel-changing component is a normalized
   Knapp–Stein/Weyl intertwiner in `Ngrp`;
2. for position-dependent coefficients, compute the transformed kernel class;
3. identify the smallest group/pseudodifferential von Neumann algebra carrying
   those kernels and a compatible semifinite trace;
4. prove relative form affiliation and then the APS heat/resolvent/DtN ideals.

The channel graph itself is no longer unknown; trace-compatible realization is.
