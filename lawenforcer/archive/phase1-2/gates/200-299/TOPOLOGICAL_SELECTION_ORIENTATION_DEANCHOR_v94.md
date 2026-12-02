# De-anchoring the statistics orientation: the stability dichotomy

**v94, 2026-07-14 (part 5 of the topological-selection arc; follows sc.221/230/231/232).**
New committed script: **233** (26/26). Topology lane = 230+ block.

> **One-line verdict.** The (fermion +, gauge −) orientation of the committed one-loop
> functional — which underlies D_CW < 1, the scale tower, and sc.232's parameter-free SM
> selection — was **never derived from statistics** (sc.129/130 impose it via `abs()` +
> a comment citing sc.122), and the manuscript's own path-integral definition
> (`thm:Dvac-CW-identity`) actually displays the **opposite** (standard Euclidean)
> orientation. Script 233 pins the fork exactly and resolves it: at the derived
> r = 25/106, the committed-orientation stability window (r > 2/11) and the
> standard-orientation window (r < 1/11) are **disjoint**, and the derived r lies in the
> committed window only. Given the stationary-phase/no-negative-mode principle — the same
> logic `prop:stable-saddle-H3` already uses — **the orientation is forced**. The
> empirical D_CW < 1 anchor is retired; D_CW < 1 becomes a consequence.

---

## 1. The fork, pinned exactly (T1–T6)

- **Statistics baseline (T1):** per-mode Matsubara products give Z_boson = 1/(2sinh βω/2),
  Z_fermion = 2cosh βω/2, hence the standard static reduction F = +½Σω_B − ½Σω_F. This is
  the orientation `thm:Dvac-CW-identity` displays (+½ log det bosons, −½ log det fermions).
- **With the computed kernels** (f_spin = 25/972, f_vec = 53/486, e_s = 7/9, e_v = −2/9 —
  all the charged towers have *higher* regularized zero-point sums), the standard
  orientation gives ΔΓ(SM − triv) = **−977/1944** (proxy) and **−527/9** (quotient) — the
  global (−1) of the committed values.
- **The committed assembly** (V_dim = +977/1944) is imposed in sc.129/130 by `abs()` on
  the towers plus the comment "character-functional sign (sc.122)"; sc.122 anchors it to
  the trivial-vacuum Hessian ("c_B > 0 is the standard Coleman–Weinberg sign").
- **The reconciling prose fails:** rem:trivial-vacuum infers ΔΓ > 0 from fermionic mode
  *depletion* (ΔN = −96) — but the computed relative kernels are *positive*: under the
  standard orientation fermions would *lower* ΔΓ. The depletion inference and the
  committed kernels are incompatible [erratum-grade flag].
- Both orientations appear textually in the monolith: the coset-stability section uses
  (boson +, fermion −) explicitly; the committed V_CW uses (fermion +, gauge −).

## 2. The stability dichotomy (T7–T14)

prop:Hessian-trivial recomputed from scratch (explicit weight enumeration: M_adj|SU4 = 8Q,
M_ferm|SU4 = 44Q, L/R blocks 8 vs 88):

| orientation | reference-vacuum stability window | derived r = 25/106 |
|---|---|---|
| committed (fermion +, gauge −) | **r > 2/11** | **inside** (margin 275/212 ≈ 1.297) |
| standard (boson +, fermion −) | **r < 1/11** | outside by **275/106 ≈ 2.594** |

The windows are **disjoint** — no r stabilizes both — and for r ∈ (1/11, 2/11) *neither*
orientation stabilizes the reference (the derived r avoiding that dead zone is a
non-trivial pass). At r = 25/106: committed ⟹ positive-definite (strict local minimum);
standard ⟹ negative-definite (**five negative modes at the reference**).

Side discovery: 275/106 ≈ 2.594 is almost certainly the origin of the manuscript's
"clears by ≳2.6×" (which matches neither the 8/73 ratio, 2.15, nor 2/11, 1.30).

## 3. The de-anchoring (T20–T22)

**Premise (S):** the reference vacuum of the relative-determinant construction (every f
and e in the apparatus is *relative to* the trivial point) is a stable stationary point —
no negative modes. This is verbatim the stationary-phase logic of
`prop:stable-saddle-H3`'s proof ("otherwise the stationary-phase contour either runs to
that lower saddle or acquires a negative mode"), extended from gravitational to holonomy
fluctuations.

**Theorem (this script):** given (S), the derived r, and exact rep theory, the committed
orientation is forced. The chain now runs:
**(S) ⟹ orientation ⟹ V_dim > 0 ⟹ D_CW < 1 (derived, was committed) ⟹ the sc.232
quotient ordering.** Nothing downstream changes (sc.231/232 used exactly the
(S)-selected orientation); the anchor beneath them is upgraded from empirical to
principled.

**Substantive physics:** the (S)-selected orientation *overrides* the naive Euclidean
statistics assembly. The orientation is physical content of the determinant-active
stable-saddle class, not bookkeeping. *Why* the causal (7,7)/GHP measure realizes it
microscopically is open (WP-7.7A-adjacent: the causal-determinant theorem fixes the
modulus; the exponent-sign is the measure/power question).

## 4. The flat-point landscape (T15–T19; new, with an honest wrinkle)

Exact 5×5 Hessians at all 20 flat points, derived r, both orientations:

- committed-stable: **trivial only**; standard-stable: **A-I-ω, A-ω-I only** (so under
  the standard orientation the reference is unstable *and* the stable points are non-SM —
  the committed architecture fails doubly).
- **The SM point's proxy-functional Hessian is indefinite** under the committed
  orientation. Framing: this is a *proxy-level* statement, consistent with the known fact
  that the proxy functional does not select the SM (sc.232 T6); the manuscript's actual
  mechanism for the SM sector is **Z₃ topological superselection** (rem:superselection) +
  the *quotient* ordering (sc.232, which does select the SM among flat sectors). The
  quotient-level continuous-moduli Hessian is not computed here (needs per-element
  kernels beyond the character functional) — named follow-up item, relevant to the
  precise scope of rem:no-rolling-modulus's "CW-massed" phrase.

## 5. Accumulated erratum-grade flags for the propagation pass (surfaced, NOT edited)

1. `rem:trivial-vacuum`: the ΔN = −96 depletion inference contradicts the positive
   computed kernels; the correct statement is "the charged towers have higher regularized
   zero-point sums, and V_dim > 0 in the (S)-selected orientation".
2. `thm:Dvac-CW-identity`: displayed standard orientation vs the committed assembly —
   needs a bracket recording the (S)-selected sign (or the microscopic-measure caveat).
3. "c_B > 0 is the standard Coleman–Weinberg sign" → it is the *stability-selected* sign;
   the naive-standard sign is its negative.
4. "clears by ≳2.6×" → 275/106 (r vs the 1/11 standard-window threshold), or restate as
   2.15× vs 8/73.
5. (from sc.232) appendix r-phrasing at p = 3 → parameter-free quotient table; sc.116
   supersession pointer.

## 6. Scripts

- `scripts/233_orientation_deanchoring.py` (26/26) — Matsubara-product statistics
  baseline; the exact fork (proxy + quotient); weight-census Hessian recompute (8Q/44Q/
  8/88); disjoint stability windows (2/11 vs 1/11, thresholds probed exactly); the
  dichotomy at the derived r; 20-point Hessian landscape; de-anchoring verdict; guards.
- Builds on: 232 (derived r and kernels), 122 (character functional + Hessian anchor),
  129/130 (committed assembly), `prop:Hessian-trivial`, `thm:trivial-stable`,
  `thm:Dvac-CW-identity`, `rem:trivial-vacuum`, `rem:superselection`,
  `prop:stable-saddle-H3` (the (S) principle), sc.194/209 (what the fermionic-measure
  route does and does not provide).
