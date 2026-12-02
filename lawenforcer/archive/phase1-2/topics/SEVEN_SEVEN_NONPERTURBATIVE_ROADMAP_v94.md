# The (7,7) Lorentzian spectral action: v94 frontier and next construction

**Date:** 2026-07-14 (results of the continuation session appended as section 7)  
**Status:** propagated through SC236 — manuscript carries the correction as
`rem:conformal-index-correction` plus erratum brackets in `def:krein-structure`,
`thm:krein-jtrace`, `thm:seven-seven-vacuum-jtrace`, and the Q1 phrasing of
`rem:noncompact-definability`; bibliography gains DerezinskiSiemssen2018,
Vasy2020, NakamuraTaira2021 (all web-verified).

## 1. What v94 already has

The programme is not starting from a blank Lorentzian problem. It has four useful layers:

1. **Local invariants.** The Gilkey/Seeley--DeWitt coefficient calculation supplies the local bosonic action independently of the unresolved global Lorentzian trace.
2. **Vacuum factorisation.** At the Pati--Salam vacuum, the base and fibre squares factorise (manuscript Lemma `lem:vacuum-factorisation`; script 103).
3. **Compactified conformal regularisation (correction required).** After the stated base Wick rotation and compactification, the remaining conformal defect is represented in the manuscript by the symmetry
   \[
   J_{\rm conf}=1-2P_-.
   \]
   The pointwise negative bundle rank is one, but script 203 shows that the
   global negative field space is `L2(M,E_-)` and has infinite index.  Script
   88 successfully models a full GHP rotation of all conformal Fourier modes,
   not a rank-one global `J` correction.  The analytic continuation remains a
   viable route, but the `Pi1`/finite-rank formulation of
   `thm:krein-jtrace` requires replacement.
4. **Relative determinant.** The determinant-active calculations use relative/subtracted traces. This is the load-bearing fallback and does not require the absolute non-compact trace.

The genuinely open object remains the absolute non-compact semisimple fibre contribution on `SL(4,R)/SO(3,1)`, together with a full Lorentzian functional-integral definition. The cosmological-constant magnitude is a separate obstruction: defining the trace does not force the required suppression.

**SC236 update.**  The canonical nontracial weight built from the four physical
spinor densities exists and measures the SC234 smoothing ideals, but it does
not preserve the unchanged local gauge/BRST dynamics.  Fixed-parameter channel
transitions have unbounded imaginary modular factors at Weyl walls, and
`delta Phi=Tr([h,K]X)` is generically nonzero.  The noncompact branch now means
a genuinely twisted modular gauge theory with new current and anomaly descent;
it is not obtained by merely replacing the trace in the existing action.

## 2. The new candidate advance: a Feynman zeta density

Script 199 identifies the right external technology for the compactified ultrastatic vacuum. If

\[
D_Y^2=\partial_\tau^2-L,\qquad L\phi_n=M_n^2\phi_n,\quad M_n^2>0,
\]

then, initially for large `Re(s)`, the Feynman boundary value per unit time is

\[
\zeta_F(s)=\frac1{2\pi}\sum_n w_n\int_{\mathbb R}
(M_n^2-\omega^2-i0)^{-s}\,d\omega.
\]

Mode by mode, contour rotation gives

\[
\int_{\mathbb R}(M^2-\omega^2-i0)^{-s}d\omega
=i\sqrt\pi\,\frac{\Gamma(s-\tfrac12)}{\Gamma(s)}M^{1-2s}.
\]

This is a real advance over citing a Wick correspondence at the level of `KK`-classes: it targets the value of a Lorentzian zeta **density**. It is also aligned with the Feynman complex-power construction of Dang--Wrochna.

It is not yet a theorem for the v94 operator. Before promotion, four points must be closed:

- replace the model multiplicities in script 199 by the actual compactified spectral counting law;
- state the object as a local/per-unit-time Feynman zeta density, not an ordinary heat trace of the hyperbolic operator;
- prove essential self-adjointness/Feynman resolvent estimates for the actual squared operator, including its bundle endomorphism;
- distinguish Mellin synthesis of the meromorphically continued density from a literal trace of `exp(-D_Y^2/Lambda^2)`, which does not exist on the unbounded negative Lorentzian spectrum.

Thus script 199 is a promising lemma and model verification, not yet a first-principles nonperturbative spectral action.

## 3. Audit of the attempted off-vacuum extension

Script 200 cannot be promoted. With the bundled scientific Python it returns **12/16 PASS**; the failed checks include its central claims:

- not every displayed (c)--(e) generator is `J`-symmetric;
- below the alleged gap threshold the random `J`-symmetric perturbation produces non-real eigenvalues at every tested KK level;
- high KK levels are not protected from complexification;
- the measured trace change is approximately linear in the script's test, not quadratic.

There is also a structural mismatch. Script 200 uses

\[
J_F=\gamma_F^7\gamma_F^8\gamma_F^9\gamma_F^{10}
\]

on the `Cl(6,4)` spinor module. On its 128-dimensional base--fibre block, `1_4 tensor J_F` has negative index 64. The manuscript's `J_conf=1-2P_-` has negative index one. They encode different indefinite structures and cannot be identified.

Moreover, `J`-self-adjointness and `||W||<g_0` do not imply real spectrum on an eigenspace of mixed Krein type. Script 201 constructs, for arbitrarily small `epsilon`, a `J`-self-adjoint perturbation with

\[
\operatorname{spec}(D+W)\supset\{g+i\epsilon,g-i\epsilon\},
\qquad ||W||=\epsilon\ll g.
\]

This falsifies the real-spectrum route, but it does **not** falsify off-vacuum trace control.

## 4. Correct off-vacuum theorem to pursue

The correct target is a trace-ideal theorem, not a spectral-reality theorem.

Let `P0` be the actual compactified, rotated vacuum square.  Along an
operator-affine path let

\[
P_\epsilon=P_0+\epsilon Q_1+\epsilon^2Q_0,
\qquad Q_1=\{D_0,W\},\quad Q_0=W^2,
\]

be the off-vacuum operator, with `Q1` of order at most one and `Q0` bounded.
For a nonlinear path in the underlying fields the second coefficient is instead
`W1^2+{D0,W2}` and can retain an order-one part. The desired proposition should
assume or prove:

1. `P0` is parameter-elliptic in a fixed sector and has compact resolvent.
2. `Q1(P0+1)^(-1/2)` and `Q0(P0+1)^(-1)` are bounded uniformly for small `epsilon`.
3. The fibrewise conformal projection extends to the common graph domain, and
   the off-diagonal conformal/positive blocks are relatively bounded; globally
   this projection has infinite rank.
4. A common Agmon angle exists for `P_epsilon`.

Then one can seek the resolvent identity

\[
(P_\epsilon-z)^{-1}-(P_0-z)^{-1}
=-(P_\epsilon-z)^{-1}(P_\epsilon-P_0)(P_0-z)^{-1}
\]

and prove the relevant Schatten estimate along the sectorial contour. The heat or cutoff-functional difference follows by contour integration. Complex-conjugate eigenvalues are allowed.

For the first variation of the `J`-trace one must calculate the actual object

\[
\frac{d}{d\epsilon}\Big|_{0}\operatorname{Tr}
\bigl[J_{\rm conf} f(P_\epsilon/\Lambda^2)\bigr],
\]

not the ordinary finite-matrix traces `Tr(W)` and `Tr(DW)` used in script 200.
Clifford parity may still kill the bulk local linear term, but the rank-one
conformal contribution and domain mixing must be checked separately.  The
resulting new condition is `Tr(P_- Q1 exp(-tP0))=0` (at a scalar Schur level,
`P_- Q1 P_-=0`).

Script 201 supplies an important positive model result: a bounded `J`-self-adjoint perturbation can create non-real pairs at every KK level while the heat-trace difference remains absolutely summable and begins at order `||W||^2`. This is exactly why the trace-ideal route is both weaker and more useful than spectral-reality persistence.

## 5. Construction sequence

### WP-7.7A -- Compactified vacuum Feynman density

- Replace script 199's surrogate tower by the exact spectral counting input used elsewhere in v94.
- Prove the mode-sum convergence half-plane from a Weyl law rather than a fitted finite cutoff.
- Formulate the Feynman zeta density and its meromorphic continuation with the precise phase convention.
- Promote only after separating density, integrated trace, and Mellin-defined action.

### WP-7.7B -- Off-vacuum compactified trace

- Write the actual post-base-Wick/post-GHP operator and its domains; do not mix `Cl(1,3) tensor Cl(6,4)` with the post-Wick `Cl(4,0) tensor Cl(9,1)` stage.
- Prove stability of parameter-ellipticity and a common spectral cut under (c)--(e).
- Establish a resolvent/heat-kernel Schatten bound.
- Evaluate the bulk and rank-one pieces of the first variation of `Tr_J` separately.

### WP-7.7C -- Non-compact semisimple fibre

- Determine whether a Feynman complex-power calculus can be constructed on the actual homogeneous pseudo-Riemannian fibre operator.
- Work locally first: diagonal kernel, wavefront set, meromorphic continuation, and residues.
- Only then address integration against the `|lambda|^9` Plancherel measure and relative subtraction.
- If using a nontracial weight, construct its twisted gauge/BRST law and prove
  bounded modular analyticity for the actual local generators; SC236 excludes
  the canonical weight with the unchanged commutator dynamics.

### WP-7.7D -- Nonperturbative quantum dynamics

- Specify the Lorentzian configuration space, gauge fixing/BV complex, contour, and boundary state.
- Construct cutoff measures or oscillatory distributions at finite spectral resolution.
- Prove cylindrical consistency/tightness or state precisely the weaker continuum limit used.
- Demonstrate reflection/causal unitarity properties appropriate to the chosen construction.
- Include the modular cocycle in the relative eta/anomaly descent whenever the
  noncompact weighted branch is chosen.

## 6. Immediate decision

The highest-leverage next calculation is WP-7.7B at the operator level: extract the exact off-vacuum `Q1` and `Q0` from equation `eq:Dirac-5terms`, after the two rotations, and prove relative boundedness against `P0`. This is local, falsifiable, and does not wait for the much harder non-compact homogeneous-space calculus.

Until that is done, keep script 200 as a superseded exploratory attempt and use script 201 as its audit.

**[DONE 2026-07-13: script 202 delivered the Q1/Q0 extraction and relative form
bound; script 204 delivered the corrected infinite-mode step — see section 7.
Script 200 now carries a SUPERSEDED header block.]**

## 7. Continuation-session results (2026-07-13)

All committed scripts now run clean in this environment:

| script | result | content |
|---|---|---|
| 199 | 22/22 PASS on a fresh source rerun (the retained `_199_run.log` predates the floor-aware finite-epsilon check) | Feynman zeta-density model: contour lemma, phase identity via reflection formula, tachyonic no-go, self-calibrated d_eff ~ 13 tower threshold, cylinder poles/residues, Mellin synthesis |
| 200 | SUPERSEDED (header-marked; kept as audit trail) | falsified real-spectrum route |
| 201 | 11/11 PASS | audit of 200: mixed-Krein-type complexification; trace-ideal route survives |
| 202 | 14/14 PASS | WP-7.7B: Q1={D0,W} order one + form-bounded, Q0 bounded, symbol stability, rank-one probe |
| 203 | 10/10 PASS | global conformal index infinite; rank-one J-trace cannot produce the theta sum |
| 204 | 18/18 PASS (new) | the corrected route, below |

**Script 204 — the "immediate next theorem" of the conformal-index note, at model level.**
Rotating every conformal mode (script 88's actual operation) gives a positive
vacuum with convergent trace at full 13-dim Weyl growth; the script-202
perturbation classes preserve a **common Agmon angle uniformly in the tower**
(sector half-angle O(s)); the sectorial heat difference is **trace class for
every proper time**, below an explicit Duhamel envelope; and — the new exact
result — the **conformal-diagonal first-variation channel vanishes
structurally**: `so(eta)` generators leave the conformal direction invariant
(delta_X eta = X^T eta + eta X = 0), and the det-fixed coset gives
`G_lambda(eta, 2S) = 2(1+4 lambda) tr(eta^{-1} S) = 2(1+4 lambda) tr(X) = 0`
on `sl(4)` (sympy-exact, both base signatures).  Since every conformal Fourier
mode carries the same fibre direction eta, the corrected infinite-rank
condition `Tr(Pi_conf Q1 Pi_conf e^{-tP0}) = 0` holds **mode-wise** — it
survives the infinite rank of the conformal projection — and the off-vacuum
onset is O(s^2); injecting an artificial conformal-diagonal term demonstrably
switches on the first-order term (matched against the exact Duhamel
coefficient).  Channels covered: (a),(c),(d); channel (e) is excluded until
its v94 coefficient is displayed (input 1 below).

Note the trace-part subtlety that makes this work: the sl(4) condition is
`tr(eta^{-1}S) = tr(X) = 0`, not `tr S = 0`; the pure-trace generator pairs to
`2(1+4 lambda) tr(X)` and is exactly the separately-confined R^+ Morse
direction of `rem:noncompact-definability`'s `R^+ x SL(4,R)/SO(3,1)` split —
the framework's own factorisation is what keeps the physical coset channel
traceless.

**Manuscript propagation applied:** `rem:conformal-index-correction` (after
`thm:krein-jtrace`'s proof) with erratum brackets in `def:krein-structure`,
`thm:krein-jtrace`, `thm:seven-seven-vacuum-jtrace` (+ its proof), an upgraded
off-vacuum item (3) in `rem:seven-seven-bridge-scope`, and the corrected Q1
phrasing in `rem:noncompact-definability`.  Layer-B statuses and the
`Lambda_det`/`R_3` scorecard unchanged in substance (the determinant stack
rests on the KK sums + relative determinant, which never used the finite-rank
J-correction).

**Remaining, in priority order** (unchanged from sections 2/4 where not struck):
1. WP-7.7B inputs: ~~the `D_H` coefficient (manuscript gap)~~ **DONE 2026-07-13
   (script 205; manuscript `prop:mean-curvature-term`):**
   `D_H = (1/4)(d_mu ln det G_fib) gamma^mu (x) 1 = -(5/4)(d_mu ln det h) gamma^mu (x) 1`,
   coefficient pinned twice (spin-connection assembly; formal self-adjointness,
   both exact); `det G_lambda[h] = 64(1+4 lambda)(det h)^{-5}` ⟹ `Hbar = (5/2)
   grad ln det h`: ZERO on every det-fixed (sl(4)) deformation, confined to the
   trace/conformal R^+ Morse channel (`-10 (grad sigma) gamma^mu`), and — since
   `Hbar` is an exact gradient — `Q1^(e) = 2 w.grad + div w` is formally
   antisymmetric: channel (e) satisfies the corrected infinite-rank
   first-variation condition mode-wise by Stokes (third mechanism, after
   so(eta)-invariance and sl(4)-tracelessness), completing (a),(c),(d),(e).
   The undefined "(1/2) eta^a kappa_a" in thm:fermionic-lagrangian's proof is
   replaced.  **Per-channel Wick/GHP phases: DONE 2026-07-13 (script 206,
   18/18):** the two rotations act on exactly the seven (7,7)-negative
   directions (3 base-spatial + 3 shift + 1 conformal, = lem:shift-mode-slaving),
   every rotated index is contracted between a coefficient and a
   Clifford/derivative slot, so the i's cancel pairwise and the phases are
   FORCED (residual imaginary part measured at exactly 0).  Physical Krein
   class table definite and channel-uniform: (a) beta-odd (derivative-paired),
   (c) beta-even, (d) beta-odd, (e) beta-even (measure-paired, matching its
   205 derivation); final-stage dagger table (a),(c) anti-Hermitian /
   (d),(e) Hermitian, non-normality of P_s linearly bounded inside the 202/204
    sector budget; perturbed spectra keep Re > 0 with an O(s)-thin strip below
    threshold.  **Correction (script 214, 26/26):** this closes the algebraic
    phase/sector input but not the mass-shell cut: an upper/lower conjugate pair
    in the same strip requires opposite real-frequency contour rotations.
   A single stray i flips the physical class and leaves residual i ~ 1 in the
   forced-continuation identity (load-bearing; note the naive spectral detector
   misleads — mis-phasing an anti-Hermitian component Hermitianises it).
   Honest remainder flagged: the action-level reality of (c),(d) is the
   Majorana/C-pairing statement of sec:Hermitian-Yukawa (a C-matrix symmetry,
   not a beta statement).  **Uniform Agmon atlas for the perturbed family:
   DONE 2026-07-13 (script 207, 12/12):** atlas constants transfer through the
   202 form bound (shifted sector theta+O(s), explicit s*, chart-uniform);
   `||Q1 R_0(z)|| ~ |z|^{-1/2}` along the common ray ⟹ Neumann/parametrix
   convergence with ONE resolvent constant over (chart, s, ray) — the
   perturbed family inherits `thm:pseudoR-APS-sectorial-parametrix`; APS-shadow
   collars (Dirichlet/Robin per tangential sign) stable; patched-parametrix
   gluing globalises the ray; conformal/GHP block rides along; degenerating
   (A2)-uniformity destroys the angle (load-bearing).
   **WP-7.7B ledger: ALL INPUTS CLOSED at model level** — 1 (sc.205, 16/16),
   2 (sc.206, 18/18), 3 (sc.204/205 Gram/Schur + sc.208 coupled-graph-domain,
   15/15), 4 (sc.207, 12/12), 5 (sc.204, 18/18).  The sc.208 closure: the
   off-vacuum conformal object = Riesz projection of the perturbed sectorial
   operator; Kato off-diagonality makes the domain-mixing correction
   trace-invisible at first order (Gram-level evaluation = coupled-domain
   evaluation); cross-sector collisions give conjugate pairs with graded group
   trace 2e^{-t mu^2}cos(tsb) EVEN in s (quadratic onset survives interlacing;
   only possible linear term = the group-diagonal trace of Q1, excluded
   structurally); order-one Q1 heat-controlled at 13-dim Weyl growth.
   **Majorana/C-pairing reality: DONE 2026-07-13 (script 209, 17/17), with a
   FORMULATION-FORK FINDING surfaced to the manuscript
   (rem:fermionic-pairing-convention):** the measured Cl(7,7) pairing
   classification is the d = 6 mod 8 SYMPLECTIC pattern (C gamma^M uniformly
   antisymmetric; MW real structure exists, U U* = +1, all gammas real in the
   Majorana basis) — so a single MW 128 has NO kinetic bilinear; the
   manuscript's displayed SESQUILINEAR functional (reading (i)) is unaffected
   and now explicitly flagged as load-bearing; a Majorana-bilinear reading
   (ii) requires the standard symplectic flavour pairing, under which the
   measured channel table assembles coherently: (a),(c) C-symmetric (survive
   with the kinetic Omega), (d) C-antisymmetric (survives through its
   flavour-SYMMETRIC Yukawa tensor — the Majorana-symmetric-Yukawa
   mechanism), (e) C-antisymmetric (DROPS IDENTICALLY — symplectic
   vector-current vanishing, consistent with sc.205).  Surviving bilinears
   REAL in the Majorana basis up to quantized structural gamma_5 phases
   (-pi/2 for (c),(d), exactly their gamma_5 content); stray-i / complex-data
    tampering detected at O(1).  REMAINING before operator-level promotion:
    WP-7.7A only (conformal-state normalization and the off-vacuum
    symmetrizer/transported-Wick-polarization fork).
2. WP-7.7A promotion inputs: **PARTIAL 2026-07-13 (corrected script 210,
   16/16; script 211, 22/22):** the committed
   degeneracies (2,0,0,0,0,6,8) DERIVED from T* character theory
   (d_k = (k+2)m0(k/2)+(k+1)m0((k+1)/2); Frobenius mean (k+1)(k+2)/12; the
   12-periodic character remainder rho = [11/12,0,-1/4,0,-5/12,0,5/12,0,1/4,
   0,-11/12,0] is exactly mean-zero, and the delta window sums are exactly
   -16/3 — the O(K) twisted-sector counting term).  Because d_k already
   contains both Dirac signs, the external Weyl coefficient is 1/36; 1/18
   was a factor-of-two error.  Re s>2 and pole s=2 apply to the selected
   external Schur channel.  The relative Schur difference converges for
   Re s>−1 and the determinant summand is O(k^{−4}).  They do not replace the
   absolute fibre factor: vacuum factorisation plus the 9D traceless fibre
   and 1D conformal factor give thirteen spatial dimensions, full Re s>7,
   and leading pole s=7.  Script 212 (18/18) gives the exact coefficient
   formula; for a conformal circle,
   C13=A0F Lconf/(19459440 pi^(7/2)) and
   Res_7=A0F Lconf/(26542080 pi^(7/2)).  STILL OPEN: (i) choose and normalise
   the conformal compactification/state and fibre-spin multiplicity;
   (ii) ~~frozen ultrastatic vacuum essential self-adjointness/Feynman
   resolvent~~ **DONE 2026-07-13 (script 213, 21/21):** the joint spectral sum
   P=∂_t²+A is essentially self-adjoint, ‖(P−iε)⁻¹‖≤1/ε (sharp on shell), and
   for Re s>7 the operator density is
   ζ_E=Γ(s−1/2)/(2√πΓ(s))Tr A^{1/2−s}, ζ_F=iζ_E, with residue
    iA13/(√(4π)Γ(7)).  **OFF-VACUUM CORRECTION DONE 2026-07-13 (script 214,
    26/26):** the existing sectorial/common-Agmon hypotheses are insufficient
    for a universal single `-i0` cut.  The normal pair `m^2±ib` forces phases
    `+i/-i` and noncommuting vacuum/boundary limits.  The off-shell spatial
    `S_p`, `p>13/3`, target survives as necessary but not sufficient.  STILL
    OPEN fork sharpened by **script 215 (26/26):** a positive symmetrizer would
    require `[A_0,H]=Q_1-Q_1^*`; the allowed script-208 collision block violates
    its degenerate-cluster condition, while generic 13D inverse-gap growth is
    `n^(12/13)`.  The actual channel algebra must prove cluster cancellation
    plus a bounded global Sylvester transform.  Without that new identity,
    construct a path-independent Kato-transported Wick polarization and state
    explicitly that it is not one real-axis resolvent boundary.
3. WP-7.7C/D as before (non-compact fibre; nonperturbative dynamics) — the
   certified walls (scripts 156/179/187) stand.

4. **Transported Wick surviving route: DONE ABSTRACTLY 2026-07-13 (script 216,
   25/25).**  On a connected family of invertible sectorial spatial APS
   operators with fixed graph domain and one common negative Agmon cut,
   `zeta_F^tr(z;tau)=i C(z) Tr A_tau^(1/2-z)` is an endpoint-defined
   holomorphic density.  The operator beta integral, conjugate-pair continuity,
   braid/similarity invariance, two-path independence, derivative formula,
   absolute half-plane `Re z>7`, relative half-plane `Re z>13/2`, and residue
   `iA13/(sqrt(4pi)Gamma(7))` are verified.  This is not the single real-axis
   boundary ruled out by scripts 214--215.  STILL OPEN: promote the fixed-cut
   hypotheses from the model/atlas to the actual full bundle, establish the
   uniform APS trace-norm calculus there, normalize the conformal state/spin
   multiplicity, and explicitly adopt the transported object as the physical
   Lorentzian spectral density.

5. **APS-domain promotion: DONE LOCALLY / GLOBAL DATA OPEN 2026-07-13
   (script 217, 26/26).**  The fixed-principal-symbol clause of the existing
   atlas is not a fixed-domain theorem because exact APS projectors jump at
   tangential zero crossings.  On a uniformly gapped patch the Kato polar
   unitary explicitly intertwines the APS projectors; a collar extension
   conjugates to a fixed domain and preserves the transported complex-power
   trace.  Across crossings, exact APS requires either finite-packet isolation
   or a spectral section (with the family-index obstruction checked).  STILL
   OPEN: write the actual full 13D tangential family, compute its crossing
   packet/index, choose the resolution, and prove uniform Sobolev condition
   numbers plus trace-norm parametrix bounds.

6. **Pathwise spectral-section obstruction: CLOSED / ENDPOINT INTEGER
   ISOLATED 2026-07-14 (script 218, 26/26).**  The actual Wick parameter is an
   interval, so `K^1([0,1])=0` and a spectral section exists along every
   Riesz-continuous tangential path.  Its exact-APS endpoint defects obey
   `sf(B)=ind(P_0,Pi_0)-ind(P_1,Pi_1)`.  Hence zero spectral flow is necessary
   and sufficient for a section matching exact APS at both ends.  The
   charge-conjugate primitive E6 determinant path has zero unpaired flow and
   passes this test.  STILL OPEN: extend the pairing calculation to the
   unspecified conformal/fibre-spin boundary blocks; compute the relative APS
   bulk correction (boundary finite rank is not automatically a finite bulk
   determinant); and promote continuous Kato transport to the holomorphic
   parameter neighbourhood required by the transported-Wick theorem.

7. **Full normal-tower boundary correction: CLOSED ON THE PRODUCT COLLAR
   2026-07-14 (script 219, 29/29).**  Changing one tangential APS assignment
   from Dirichlet to Robin produces the exact collar quotient
   `det_R/det_D=a+m coth(m ell)`, not a finite matrix factor.  Its relative
   heat constant is `1/2`, giving the boundary-scale term
   `log[(a+m coth(m ell))/mu]`, while its transported density starts at
   `Re z>1/2`.  Equal charge-conjugate collars flipped in opposite directions
   cancel the entire resolvent/zeta/determinant correction and its scale
   anomaly.  STILL OPEN: prove equality of the lower-order
   Dirichlet-to-Neumann data in the missing full-13D conjugate blocks; otherwise
   construct and normalize their residual relative boundary determinant.

8. **Lower-order DtN mismatch: FINITE PACKET CLOSED / FULL-BOUNDARY
   TRACE-CLASS FORK ISOLATED 2026-07-14 (script 220, 40/40).**  Green's
   identity gives `dot Q=P*WP`.  After Schur-complementing the common boundary
   complement, the finite crossing packet carries
   `det_F(1+(Khat_+-Khat_-)Khat_-^{-1})`; this is holomorphic and
   scale-independent, and equals one under exact conjugation.  On the full
   12D boundary, a generic boundary mismatch gives total order `-1` and an
   interior-potential mismatch order `-2`; neither is trace class.  One needs
   finite-rank/smoothing support, cancellation through order below `-12`, or a
    renormalized boundary determinant. The high-energy criterion is resolved
    by script 222 below.

9. **Complete DtN-symbol conjugation audit: CONDITIONAL THEOREM CLOSED /
   FULL-BUNDLE DATA OPEN 2026-07-14 (script 222, 41/41).** In the frozen
   hierarchy, a first-order collar mismatch survives at DtN order `0`, and an
   endomorphism mismatch survives at order `-1`. Exact antiunitary
   intertwining of the complete collar differential operators, conormal traces
   and Robin data transports the Poisson, DtN and matching operators exactly,
   cancelling their full symbols. On a 12D boundary, matching the principal
   symbol still leaves twelve required layers `q_0,...,q_-11`; the first
   admissible ordinary-Fredholm mismatch is order `-12`. The current
   action-level Majorana reality and primitive-E6 crossing-sign pairing do not
   establish this operator identity. STILL OPEN: write the missing conformal
   and fibre-spin tangential blocks in collar normal form and test the complete
   charge-conjugation, trace/orientation and Robin identities block by block.
   If the first nonzero defect occurs at order `0` through `-11`, construct the
   renormalized APS boundary determinant and its local counterterm ledger.

10. **Post-GHP complete-collar naturality: FORMAL HIGH-ENERGY ROUTE CLOSED /
    GLOBAL DOMAIN OPEN 2026-07-14 (script 223, 40/40).**  The final Euclidean
    `Cl(14)` module admits an explicit quaternionic antiunitary `J_+` that
    fixes all fourteen Clifford generators, exchanges chiralities, and covers
    the conformal gamma plus every fibre-spin connection generator.  All five
    geometric Dirac channels intertwine; complex data map to the conjugate
    sector.  Thus the full formal collar, square, DtN and Robin/APS-shadow
    operators intertwine exactly.  The corrected full-symbol rule is
    `a_+(y,xi)=U_+ conjugate[a_-(y,-xi)] U_+^{-1}`.  The twelve sc.222 layers
    therefore cancel automatically for geometric conjugate collars.  OPEN at
    sc.223: choose the conformal compactification and fibre-spin multiplicity;
    construct the actual global `B_tau`; compute its low-energy spectral-flow
    packet; and prove invariant spectral-section, holomorphic Kato-domain and
    uniform trace-norm APS estimates.  Script 224 corrects the operator
    category in which this must be done.

11. **Plancherel/compact-resolvent audit: ORDINARY BRANCH OBSTRUCTED /
    SEMIFINITE ROUTE SURVIVES 2026-07-14 (script 224, 40/40).**  Only the conformal
    line is compactified; `SL(4,R)/SO(4)` remains noncompact and is explicitly
    decomposed over continuous `lambda in R^3`, with
    `D_F^2=|lambda|^2+5`.  A bounded annulus supplies infinitely many
    orthonormal indicators on which the resolvent is uniformly bounded below,
    so the ordinary resolvent is not compact and bounded spectral projections
    have infinite Hilbert rank.  The finite fibre integral is a Plancherel heat
    density; its `t^-9/2` exponent and the resulting `M^13`, `Re z>7` and
    residue formulae survive as density statements.  A compact quotient would
    recover the ordinary sc213/sc216--223 hypotheses but is new topology and
    changes the exact spectral problem.  The route compatible with the
    existing Plancherel normalization is to construct a semifinite algebra and
    trace, prove `tau`-compact resolvent, and promote APS spectral flow and the
    transported-Wick trace to the Breuer--Fredholm category.  The existing
    coupled-Dirac no-go excludes confinement within the stated geometry.

12. **Semifinite Plancherel promotion: VACUUM DENSITY CLOSED /
    SPINOR LIFT OPEN 2026-07-14 (script 225, 42/42).**  The exact committed
    scalar-spherical density is now an operator-theoretic object:
    `N_F=L-infinity(a*/W,mu_Pl)` with its integral trace, tensored with the
    ordinary trace on the compact base/conformal factor.  The vacuum square is
    affiliated and has `tau`-compact resolvent; bounded spectral windows have
    finite `tau`-trace, the heat density has order `t^-13/2`, the transported
    beta identity holds for `Re z>7`, and the leading residue is unchanged.
    The APS replacement is formulated in the Breuer--Fredholm category, where
    crossing packets need finite `tau`-trace and spectral flow can be real.
    Contractibility of `[0,1]` alone does not kill the coefficient-algebra
    index.  **New exact obstacle:** the appendix displays only the scalar
    `K`-spherical transform, while the physical fibre Dirac acts on a spinor
    homogeneous bundle.  Compute its K-type multiplicity spaces and
    matrix-valued Plancherel trace, prove charge-conjugation invariance, and
    show that all five interacting channels are affiliated with that algebra
    (or construct the necessary larger crossed-product algebra).  Only then
    can the uniform semifinite APS heat/DtN calculus be promoted.
