# WP-7.7B calculation: the off-vacuum square and its relative bound

**Date:** 2026-07-13  
**Status:** derived operator identity plus finite-block/Weyl-law verification
(script 202, 14/14 PASS).  **Update, same day:** remaining-input item 5 (the
infinite-mode GHP/sectorial construction) is delivered at model level by
script 204 (18/18 PASS), and item 3 is evaluated at the Gram/Schur level with
a POSITIVE outcome: the conformal-diagonal channel vanishes structurally for
channels (a),(c),(d) — so(eta) generators leave the conformal direction eta
invariant, and the det-fixed coset satisfies
`G_lambda(eta,2S) = 2(1+4 lambda) tr(eta^{-1}S) = 2(1+4 lambda) tr(X) = 0` on
sl(4) — so `Tr(Pi_conf Q1 Pi_conf e^{-tP0}) = 0` holds mode-wise despite the
infinite rank of `Pi_conf`, and the off-vacuum onset is O(s^2).  Channel (e)
remains excluded until input 1 (the `D_H` coefficient) is displayed.  Inputs
1, 2, 4 remain open.  Manuscript propagation:
`rem:conformal-index-correction`.  See
SEVEN_SEVEN_NONPERTURBATIVE_ROADMAP_v94.md section 7.

## 1. Rotation stage and operator

The calculation is performed only after the two rotations used by the compactified vacuum construction:

\[
(7,7)\xrightarrow{\text{base Wick}}(13,1)
\xrightarrow{\text{GHP conformal}}(14,0).
\]

At this stage let `D0` denote the positive, compactified vacuum Dirac operator with APS/Feynman domain. Its square `P0=D0^2` has scalar Laplace-type principal symbol. On the Schur block of `eq:y14-schur-block`,

\[
D_{0,k}^2=(\lambda_k^2+c_k^2)1.
\]

No `Cl(6,4)` spinor fundamental symmetry is used at this stage.  The first pass
treated the remaining `J` as the manuscript's proposed rank-one conformal object

\[
J_{\rm conf}=1-2P_-,\qquad \operatorname{rank}P_-=1.
\]

The subsequent global-index audit (script 203) shows that this rank statement is
only pointwise.  On the field Hilbert space the conformal projection has range
`L2(M,E_-)` and infinite rank.  Thus the rank-one calculations below are
diagnostic counterexamples to the claimed implication, not the final global
definition; see `CONFORMAL_NEGATIVE_INDEX_PROBLEM_v94.md`.

## 2. What the five-term formula implies

The manuscript gives

\[
D_Y=D_X\otimes1+\gamma_5\otimes D_F+D_A+D_T+D_{\vec H}.
\]

After continuation to the positive stage, the perturbation is a multiplication endomorphism

\[
W=W_{\delta A}+W_A+W_T+W_H.
\]

Here

\[
\begin{aligned}
W_{\delta A}&=\gamma^\mu\otimes a_\mu^{ab}\Sigma^F_{ab},\\
W_A&=\frac14F^a_{\mu\nu}\gamma^{\mu\nu}\gamma_5\otimes(\gamma_F)_a,\\
W_T&=\frac12(D_\mu\varepsilon_A)\gamma_5\gamma^\mu\otimes T_F^A,
\end{aligned}
\]

with the phases required by the chosen Feynman/Wick continuation understood. The connection variation in term (a) must be included in a full dynamical calculation; restricting attention to (c)--(e) is only legitimate when the base connection is held fixed.

~~The manuscript names `D_{vec H}` but does not display its formula or coefficient.~~
**RESOLVED 2026-07-13 (script 205; manuscript `prop:mean-curvature-term`):**
`D_H = (1/4)(d_mu ln det G_fib) gamma^mu (x) 1 = -(1/2) c(Hbar)`, with
`det G_lambda[h] = 64 (1+4 lambda)(det h)^{-5}` giving
`Hbar = (5/2) grad ln det h` — identically zero along det-fixed (sl(4))
deformations, supported purely on the trace/conformal R^+ Morse channel, and
an exact gradient.  With `phi=-(5/4) log det h`, `D_H=[D0,phi]` and therefore
`Q1^(e)={D0,[D0,phi]}=[P0,phi]`.  Heat smoothing plus trace cyclicity gives
`Tr(Q1^(e) exp(-tP0))=0` exactly; equal-eigenvalue diagonal blocks vanish
mode-wise.  The formally antisymmetric/Stokes calculation is the coordinate
form of this commutator proof.  Thus channel (e) satisfies the section-6
first-variation condition.  In the
standard submersion Dirac decomposition the mean-curvature contribution is
bounded Clifford multiplication, so its differential-order classification was
already robust; the v94 normalisation is now displayed.

## 3. Exact extraction along an operator-affine path

Choose the local path

\[
D_s=D_0+sW,
\]

on the common graph domain. Then

\[
\boxed{
P_s=D_s^2=P_0+sQ_1+s^2Q_0,
\qquad Q_1=\{D_0,W\},\quad Q_0=W^2.}
\]

Since `W` is order zero,

\[
Q_1=2WD_0+[D_0,W]
\]

has order at most one, while `Q0` has order zero. Consequently neither changes the scalar order-two principal symbol.

This corrects an ambiguity in the initial roadmap: `Q0` is bounded for an operator-affine path. For a nonlinear path in the underlying fields,

\[
W_s=sW_1+s^2W_2+O(s^3),
\]

one instead has

\[
P_s=P_0+s\{D_0,W_1\}
+s^2\bigl(W_1^2+\{D_0,W_2\}\bigr)+O(s^3).
\]

The second field-path coefficient can therefore retain an order-one part. This does not threaten ellipticity, but it must not be called purely zeroth order.

## 4. Relative form bound

Assume first that the continued `D0` and `W` are self-adjoint. For every `u` in `Dom(D0)` and every `delta>0`,

\[
\begin{aligned}
|\langle u,Q_1u\rangle|
&=2|\operatorname{Re}\langle D_0u,Wu\rangle|\\
&\le \delta\|D_0u\|^2+\delta^{-1}\|W\|^2\|u\|^2.
\end{aligned}
\]

Thus `Q1` is infinitesimally form-bounded relative to `P0`; `Q0` is bounded by `||W||^2`. For variable coefficients the operator graph estimate follows from

\[
\|Q_1u\|\le2\|W\|_\infty\|D_0u\|
+\|[D_0,W]\|_\infty\|u\|,
\]

provided `W` has the required covariant `W^{1,infinity}` regularity. On the determinant-active bounded sublevels, this is the concrete specialisation of the already stated `prop:actual-lower-order-form-bound`.

For non-self-adjoint continued channels the corresponding sectorial form estimate must be proved with `W` and `W*`; script 202 deliberately checks the Hermitian post-GHP continuation and does not assume this phase audit away.

## 5. Consequence for parameter-ellipticity and heat traces

The order-two principal symbol is unchanged. Hence parameter-ellipticity is locally stable, and a common spectral cut follows for sufficiently small `s` once the continued channel is sectorial and the APS boundary principal symbol is fixed. The appropriate trace object is obtained from the resolvent or Duhamel formula, for example

\[
e^{-tP_s}-e^{-tP_0}
=-\int_0^t e^{-(t-r)P_s}(P_s-P_0)e^{-rP_0}\,dr.
\]

On the compactified 13-dimensional spatial/internal section, heat smoothing dominates the Weyl shell growth `k^12` for every `t>0`. Script 202 verifies this explicitly on Schur blocks.

This is enough to replace script 200's unnecessary and false real-spectrum requirement. The post-GHP self-adjoint path has a positive square; in a more general sectorial continuation, complex eigenvalues are still compatible with trace-class heat differences.

## 6. New rank-one condition

The first variation of the regularised trace is not controlled by the ordinary Clifford trace alone. When `[J_conf,P0]=0`,

\[
\frac{d}{ds}\Big|_{0}\operatorname{Tr}
\bigl(J_{\rm conf}e^{-tP_s}\bigr)
=-t\operatorname{Tr}\bigl(J_{\rm conf}Q_1e^{-tP_0}\bigr).
\]

Using `J_conf=1-2P_-`, bulk Clifford parity may kill `Tr(Q1 e^{-tP0})`, while leaving

\[
2t\operatorname{Tr}\bigl(P_-Q_1e^{-tP_0}\bigr)
\]

nonzero. Therefore the quadratic off-vacuum onset requires the additional condition

\[
\boxed{\operatorname{Tr}(P_-Q_1e^{-tP_0})=0}
\]

for the relevant regulator family. At a scalar Schur level it reduces to the matrix element `P_- Q1 P_-=0`. Script 202 gives an explicit rank-one probe showing that ordinary `Tr Q1=0` does not imply this condition.

This is the precise successor to the failed first-order argument in script 200
*if* a finite-rank conformal truncation is imposed.  Globally, script 203 shows
that the conformal projection is infinite-rank, so the final condition must be
formulated inside the full GHP/sectorial contour prescription.

## 7. Result and remaining inputs

The calculation proves, under a consistent Hermitian post-GHP continuation:

- the actual off-vacuum Dirac corrections are lower-order endomorphisms;
- `Q1={D0,W}` is infinitesimally form-bounded relative to `P0`;
- `Q0=W^2` is bounded along an operator-affine path;
- the principal symbol and local parameter-ellipticity are stable;
- heat smoothing gives a convergent compactified tower even with 13-dimensional Weyl growth;
- quadratic onset requires a separate rank-one conformal matrix-element identity.

Five inputs remain before this becomes a v94 theorem:

1. ~~write the missing formula and coefficient for `D_{vec H}`~~ — **DONE
   2026-07-13** (script 205, `prop:mean-curvature-term`; see section 2 above);
2. ~~fix and audit the Feynman/Wick phase of every (a),(c),(d),(e) channel~~ —
   **DONE 2026-07-13** (script 206, 18/18): phases FORCED by contraction
   pairing over the seven rotated directions (no prescription dependence);
   physical Krein class table (a) odd / (c) even / (d) odd / (e) even, all
   definite and uniform; final-stage dagger table (a),(c) anti-H / (d),(e) H
   inside the 202/204 sector budget.  **The Majorana/C-pairing reality half:
   DONE same day (script 209, 17/17):** Cl(7,7) is the d = 6 mod 8
   SYMPLECTIC class (single MW 128 has no kinetic bilinear — the displayed
   sesquilinear functional is the committed, load-bearing reading, new
   manuscript remark rem:fermionic-pairing-convention); under the
   symplectic-Majorana reading the channel table assembles coherently
   ((a),(c) survive with Omega; (d) via its flavour-symmetric Yukawa tensor;
   (e) drops identically); surviving bilinears real up to quantized
   structural gamma_5 phases;
3. ~~identify the actual conformal vector/projection on the coupled graph
   domain and evaluate `P_-Q1P_-`~~ — **DONE 2026-07-13**: Gram/Schur level
   (script 204 Part 4: mode-wise vanishing for (a),(c),(d); script 205
   Part 5: (e) by exact-gradient Stokes) + **coupled-graph-domain level
   (script 208, 15/15):** the actual off-vacuum conformal object is the Riesz
   projection of the perturbed sectorial operator; Kato's formula reproduced
   numerically; its first-order correction is STRICTLY off-diagonal
   (`Pi0 (dPi/ds) Pi0 = 0` exactly) so `Tr((dPi/ds) e^{-tP0}) = 0`
   identically — the Gram-level evaluation IS the coupled-domain evaluation
   at first order; cross-sector collisions give conjugate pairs with graded
   group trace `2 e^{-t mu^2} cos(t s b)` EVEN in s (quadratic onset survives
   interlacing; the only possible linear term = a nonzero group-diagonal
   trace of Q1, excluded by the structural identities); order-one Q1
   heat-controlled at 13-dim Weyl growth;
4. ~~derive a uniform common Agmon angle from the bounded-sublevel atlas rather
   than merely invoking it~~ — **DONE 2026-07-13** (script 207, 12/12): the
   atlas constants (A2)-(A3) transfer to `P_s = L_x + sQ1 + s^2Q0` via the
   section-4 form bound (shifted sector theta + O(s), explicit s*, uniform
   over the chart ensemble); `||Q1 (L_x - z)^{-1}|| ~ |z|^{-1/2}` along the
   common ray gives Neumann/parametrix convergence with a single resolvent
   constant over (chart, s, ray); APS-shadow collar conditions (Dirichlet /
   Robin `u' = +|b| u` per tangential-mode sign — the sign selecting the
   decaying collar extension) keep uniform gap and sector; the two-chart
   patched parametrix remainder is commutator-small along the ray (local ⟹
   global); the conformal/GHP block rides along; and degenerating one chart's
   ellipticity constant destroys the common angle ((A2)-uniformity is
   load-bearing).  Manuscript: addendum bracket in
   `thm:pseudoR-APS-sectorial-parametrix` + `rem:conformal-index-correction`.
5. ~~replace the incorrect global `Pi1` identification by the full infinite-mode
   GHP/sectorial construction isolated in
   `CONFORMAL_NEGATIVE_INDEX_PROBLEM_v94.md`~~ — **DONE at model level
   2026-07-13** (script 204, 18/18).

Items 2--5 were subsequently closed at the algebraic, heat, Agmon, and coupled
graph-domain levels by scripts 204--209.  Script 214 then identified the
remaining value-level distinction: those off-shell estimates do not imply a
single real-axis Feynman cut when conjugate pairs occur.  The next structural
test is a uniform positive symmetrizer; failing that, a transported Wick
polarization must be constructed and named separately.
