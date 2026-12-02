# Can the LMS rule be made a theorem? A scoping

*11 November 2026. Scoping only: proof sketches and two numerical probes. Not refereed. Nothing outside this folder
was changed, and nothing was committed.*

## Files

| file | contents |
|---|---|
| `probe_spectrum.py` | anatomy of the physical spectrum in flat and AdS cavities (d = 4, 7 geometries, 6 values of α): reality, excess, trace content, wall flux |
| `probe_convergence.py` | convergence in N of the complex pairs found by the first probe; a lower bound for negative-norm modes |

| `WALL.md` and `secular.py`, `probe_scan.py`, `probe_halfdisc.py`, `probe_X.py`, `probe_W.py` | the wall problem, later on 11 Nov: the secular equation and the α-independent criterion |

All import the 15 Oct engine (`../lms_positive_lambda_2026-10-15/lms_lambda_positive_checks.py`) unchanged.

## Verdict

**Partly.** The rule of Liu, Marolf and Santos (LMS, arXiv:2310.08555) can be proved in full where there is no
cavity wall, and in one direction where there is one. The other direction with a wall, which is the setting of
their numerics, is not reachable by the structural arguments below.

| statement | setting | status |
|---|---|---|
| **A. Index theorem.** The signed count Δ_I is independent of α and equals the thermodynamic index | any α with a nondegenerate gauge block; identification with the heat capacity in the static spherical sector | provable (sketch in §2) |
| **A′. Corollary.** Negative heat capacity implies an LMS-negative mode, at every α in the window | static spherical cavities, Λ ≤ 0 | follows from A |
| **B. No-wall theorem.** The spectrum is real; it is the TT Lichnerowicz spectrum plus an explicit positive scalar tower; the LMS count equals the TT count for every α in the window | closed or complete Einstein saddles, Λ ≤ 0 | provable (sketch in §3) |
| **B′. Corollary for Λ > 0.** The window on a closed Einstein manifold is (κ/L₁ − 1, −1/n), apart from the volume mode | closed Einstein, Λ > 0 | follows from B |
| **C. Converse with a wall.** Positive heat capacity implies no LMS-negative mode | cavities, Λ ≤ 0 | open; not by the methods of §4. *Later on 11 Nov:* reduced to one α-independent positivity statement about the TT equation, see `WALL.md` |

Here n is the dimension, λ = α/2, R_ab = κ g_ab, and L₁ is the lowest non-zero eigenvalue of the scalar Laplacian.

**What this means for a paper.** A and B are theorems about someone else's numerical rule, with short proofs.
Together with the 15–16 Oct material they give a paper with real analytic content. They do not give "the rule is a
theorem" in the cavity setting. C is the statement that would, and it is a hard-analysis problem.

## 1. Setting

Notation as in the 15 Oct notes. Q is the Hessian, G = G_λ the DeWitt norm, W the gauge directions, S the slice
(the G-orthogonal complement of W), and L the operator with Q = G(·, L·) on S. The rule calls a saddle stable when
every eigenvalue of L has positive real part. The index is

> Δ_I = #(μ < 0, norm > 0) − #(μ < 0, norm < 0) = n₋(Q on S) − n₋(G on S),

with complex pairs counting zero. The LMS count is Δ_I + 2 × (excess), where the excess is the number of
negative-norm negative modes plus the number of complex pairs with negative real part.

Two facts from the record are used throughout.

- **Trace lemma** (15 Oct). On an Einstein background, an eigenmode on the slice has a trace t with
  (1+λ)(−∇²t) = [κ − μ(1+nλ)/(n−2)] t.
- **Sufficient criterion** (15 Oct, matter note). If S splits G-orthogonally into a part where G and Q are both
  negative and a part where both are positive, every eigenvalue has positive real part. No Q-orthogonality is
  needed: L + L† is then positive.

## 2. Statement A: the index

**α-independence.** n₋(Q on S) is n₋ of Q on the quotient by W, which contains no λ. n₋(G on S) is n₋(G) − n₋(G on
W) by inertia additivity. Inside the window G is a continuous family of nondegenerate forms, and so is its
restriction to W as long as the gauge block is nondegenerate. So neither number can change. For Λ ≤ 0 the gauge
block is positive for α > −2 (LMS §3.2). In a finite truncation the statement is exact; in the continuum it is a
statement about a relative index. This is the argument of the 15 Oct note, §2.

**What the index counts.** Let S₋ be the conformal directions put on the slice: h = φg + (gauge), with φ = 0 at a
Dirichlet wall. Then

- G is negative definite on S₋ when the gauge block is positive, since the slice representative has norm at most
  G(φg, φg) = n(1+nλ)∫φ²;
- Q(φg, φg) is proportional to ∫[−(n−1)|∇φ|² + nκφ²], so Q is negative definite on S₋ for Λ ≤ 0.

S₋ is a maximal G-negative subspace, so n₋(G on S) = dim S₋, and by inertia additivity for Q

> Δ_I = n₋(Q on the Q-orthogonal complement of S₋).

That complement is the set of perturbations with tr E(h) = 0: the linearised constant-scalar-curvature slice of
Gibbons, Hawking and Perry. So **Δ_I is the Morse index of the action on that slice, for every α**.

**Identification with thermodynamics.** In the static spherical sector the Euclidean action is linear in the lapse
(checked to 40 digits on 15 Oct, representative note, K2). The Hessian then has the form "multiplier × linearised
constraint + a form on the constraint's kernel", and the kernel is one-dimensional: the mass direction. Inertia
additivity gives n₋(Q) = (number of lapse functions) + [C < 0], and n₋(G) is the same number of lapse functions.
So Δ_I = [C < 0]. The 15 Oct scan found exactly this for every black hole (d = 4 and 5, flat and AdS).

*Later on 11 Nov:* the rotation-derivation study (`../rotation_derivation_2026-11-11/`) checked this sketch
numerically. The lapse-linear argument gives Δ_I equal to the index on the Hamiltonian-constraint surface only up to
one boundary-localised unit that it does not control, and for Λ > 0 the Hamiltonian-constraint slice and the
constant-scalar-curvature slice have different indices. For Λ ≤ 0 all of them equal [C < 0] in the cases computed.

*Not yet done:* the counting at the bolt and the wall has to be written out. The same sketch would give 1 for de
Sitter caps, where the numerics give 0, so the proof must show where Λ > 0 differs. Until it does, the
identification rests on the numerics.

**Corollary A′.** If C < 0 the index is odd, so there is a real negative eigenvalue with positive norm. Negative
heat capacity therefore implies LMS instability at every α in the window. At α = −1 this is the direction Reall
proved (hep-th/0104071).

## 3. Statement B: no wall

On a closed Einstein manifold, or a complete one with fall-off that kills boundary terms:

1. The G-orthogonal complement of S₋ in S is the set of slice modes with t = 0, which are the TT tensors. So
   S = S₋ ⊕ TT.
2. Q(S₋, TT) = 0, because tr E(h) = 0 for a TT tensor. So L preserves both parts.
3. On TT, G is positive and L is the Lichnerowicz operator Δ_L − 2κ (up to normalisation). No λ appears.
4. On S₋, G is negative definite, so the eigenvalues are real. By the trace lemma they are
   μ = (n−2)[κ − (1+λ)L]/(1+nλ), with L running over the scalar Laplace eigenvalues.

Consequences:

- **Λ ≤ 0, inside the window:** every scalar eigenvalue is positive. The spectrum is real, the negative modes are
  exactly the TT negative modes, and the LMS count equals the classical count of Gross, Perry and Yaffe and of
  Prestidge, for every α in the window.
- **Outside the window:** the scalar tower is negative at large L. This is the published Corollary 8.5.
- **Λ > 0 (B′):** the volume mode L = 0 always fails. The others are positive iff λ > κ/L₁ − 1. By the
  Lichnerowicz–Obata bound L₁ ≥ nκ/(n−1), with equality only on the round sphere, this lower end lies below −1/n,
  so the interval is not empty. On the sphere the L₁ modes are gauge, and the next level gives the 15 Oct value
  −(n+3)/(2(n+1)). On S² × S² (L₁ = 2κ) the lower end is λ = −1/2 itself: de Donder is marginal there.

*Not yet done:* a statement of the fall-off conditions for asymptotically AdS and flat saddles, and completeness
of the two towers on a non-compact manifold. A check of whether LMS or Ivo–Maldacena–Sun state any of this for
general α; at α = −1 it is standard.

## 4. Statement C: why the wall blocks the converse

With a Dirichlet wall the splitting of §3 misses one direction. Counting functions and point conditions in the
static spherical sector, S₋ ⊕ (TT with the wall conditions) has codimension one in S. The missing direction joins
a conformal factor that does not vanish at the wall to a TT tensor that cancels it there. Q couples it to both
towers. This count was not verified numerically.

The probes show what that coupling does (d = 4; flat cavities R/r_h = 1.2, 2, 3; AdS cavities with r_h = 0.3, 1;
α = −0.55 … −1.9; 42 cases):

- **No excess in any case.** The count is 0 or 1, as thermodynamics requires. This is LMS's finding.
- **The spectrum is not real.** 26 complex eigenvalues occur, all with positive real part. The lowest mode of the
  flat R = 1.2 cavity at α = −1.6 is the pair 2.6794 ± 0.3528i, identical at N = 30, 40 and 56.
- **Positive-norm modes are nearly TT.** Their trace fraction is 10⁻⁸ to 10⁻², and their eigenvalues move with α
  only in the third or fourth digit. In the large AdS cavity they do not move at all (1.703, 10.28, 25.66).
- **No mode is exactly TT** in the small cavities, as the count predicts.
- **A lower bound holds in 48 of 48 cases:** every real negative-norm mode has μ ≥ (n−2)|κ|/|1+nλ|, the no-wall
  value at L = 0. Equivalently the wall flux of the trace never exceeds its gradient energy.

So the converse cannot follow from reality of the spectrum, and the sufficient criterion fails for the obvious
splitting. A proof would have to show that the complex pairs cannot reach the imaginary axis when Λ ≤ 0. The trace
lemma turns that into a bound on the wall flux ∮ t̄ ∂ₙt, and the wall conditions do not close on t alone: two
relations at the wall leave one free parameter. What remains is an analysis of the radial system on the
Schwarzschild(–AdS) background. I see no shortcut and put the odds of a proof low.

A weaker target may be within reach: the lower bound above, as a theorem for real negative-norm modes. It would
give "no negative-norm negative mode" and leave only the complex pairs.

## 5. Recommendation

1. Write out A and B as theorems. Both are short. The open points are listed at the end of §2 and §3.
2. Build the paper on B (full agreement without a wall, both ends of the window, Λ > 0 corollary), A (index and
   one direction with a wall), the trace lemma, and the 15–16 Oct Λ > 0 and matter results as the limits.
3. State C as a conjecture, with the lower bound of §4 as a sharper one.
4. Send the proofs to an independent referee before any of this is cited.

## 6. Status

**New here:** the reading of Δ_I as the Gibbons–Hawking–Perry index; Corollary A′; statement B in general, with
B′ and the Lichnerowicz–Obata remark; the wall-mode count; the in-window complex pairs for Λ ≤ 0; the lower bound.

**From the record:** α-independence of the index, the trace lemma, the sufficient criterion, lapse-linearity, the
agreement of Δ_I with the heat capacity.

**Caveats:** every proof is a sketch. The probes cover d = 4 and the static spherical sector only. Novelty against
LMS's own text was not re-checked for B.
