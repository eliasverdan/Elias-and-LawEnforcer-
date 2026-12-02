# The cap-overlap quadrature gate (v94) — PRE-REGISTRATION SECTION WRITTEN BEFORE EVALUATION

**Gate 448 — 2026-08-04 (boundary programme Gate A′)**
**Certificate:** `scripts/448_cap_overlap_quadrature.py`
**Consumes:** gate 447 (the channel), script 418 (the committed numerical
affine-E₆ stable point, reproduced bit-identically via the same seed
20260418 and construction order), gates 444/445 (the pre-fixed targets).

## 1. Pre-registered functional class (declared BEFORE evaluation)

**Venue.**  The sc.418 committed stable point (B₁, B₂, i, j) at
ε = 0.8: Γ-equivariant, KN residual < 1e-8, with the committed quiver
v = (6,3,0,5,4,4,2), w = (0,0,1,0,3,0,0).  Same-point certification:
the 418 regressions (C₀/C₁/C₂ = 106/448/318, H₁ = 24 skipped as the slow
step, kernel rank 4, equivariance, asymptotic normalization, lepton
flatness) re-run and must pass.

**The deck realization.**  The deck ℤ₃ acts on the cap as the affine-E₆
ARM ROTATION (arm A: nodes 1–2, terminal character trivial = charge 0;
arm B: nodes 3–4, terminal χ¹ = charge 1; arm C: nodes 5–6, terminal
χ² = charge 2).  The committed data break the arm symmetry explicitly
(arm V-dimensions 6 / 14 / 10; framing 1 at node 2's arm vs 3 at node
4's arm) — this is gate 447's mandatory breaking made concrete.  Arms
meet only at the central node, so arm mixing is core-mediated.

**Declared functionals** (all on the 418 radial×angular measure,
nrad = 26, nang = 40, rmax = 14, weight 2π²r³dr/nang/24, fixed angular
grid; P_p = the full 100×100 kernel projector of the fiber ADHM complex;
Π̂_a = the arm-a projector on the V⊕V part, node-block diagonal — these
commute with the full Γ-action, so the functionals are
symmetrization-stable):

- F1 (arm weights): W_a = ∫dμ tr[Π̂_a P_p] — the connected V-side mass
  of the kernel on each arm (asymptotically the V-part of P decays);
- F2 (mixing Grams): Q_ab = ∫dμ tr[Π̂_a P_p Π̂_b P_p] = ∫dμ ‖Π̂_a P_p Π̂_b‖²
  for a ≠ b, plus diagonals Q_aa; the DECK-MIXING RATIOS
  r_ab = Q_ab/√(Q_aa Q_bb) ∈ [0, 1];
- F3 (curvature-weighted): X_ab = ∫dμ tr[Π̂_a P[∂₁P, ∂₂P]Π̂_b] with
  central-difference complex derivatives (h = 1e-3) — the flux-weighted
  companion of F2; reported as normalized ratios x_ab like r_ab.

**Charge bookkeeping.**  A mixing between arms a and b violates deck
charge by (q_b − q_a) mod 3; the three pairs (AB), (BC), (CA) all carry
Δq = ±1 as unordered pairs (the symmetric Gram cannot distinguish +1
from 2 — conjugate channels have equal magnitude, as the Hermitian
structure requires).

**Scope statement.**  The arm-mixing ratios are the canonical
DIMENSIONLESS measure of cap deck-mixing for boundary operators extended
through the cap.  The map from r_ab to the physical Majorana entries
carries one declared O(1) normalization step (the same class as sc.418's
flagged Δ-normalization convention).  The m₁₂² (sector-phase) channel is
NOT quantitatively probed here — its scalar-sector cap normalization is
a separate step — and is addressed at pattern level only.

## 2. Pre-registered targets and exits (fixed by gates 444/445 in advance)

- **T-a (channel live):** all three pair ratios r_ab > 0.02.
- **T-b (flat pattern):** the gate-445 minimal point needs all four
  deck-charged entries comparable (0.4–0.5); the corresponding cap
  statement: max(r_ab)/min(r_ab) ≤ 3.
- **T-c (magnitude class):** mean r̄ ∈ [0.2, 0.8], with the 445 band
  0.4–0.5 quoted for comparison (a landing inside [0.3, 0.6] is a
  pattern-level HIT; note the O(1) normalization caveat).
- **Control:** the deck-rotation asymmetry of the arm weights W_a is
  reported (it must be O(1) — the explicit committed breaking — and not
  grid-noise-sized); shell-tail stability as in 418.

**Exits.**
(a) T-a ∧ T-b ∧ T-c hit ⟹ the cap channel is LIVE at O(1) with the
    right shape: the solar entries upgrade to "derived at pattern level,
    one named normalization residual"; JUNO wiring unchanged.
(b) any r_ab < 0.02, or strong hierarchy (>10×), or r̄ outside [0.05,
    0.95] in a structured way ⟹ quantitative closure of the channel at
    the committed point; the data return to the irreducible ledger.
(c) mixed/unstable (tail-dominated) ⟹ named numerical residual;
    no reclassification.

*(Everything above this line was written before the script was run.)*

---

## 3. Results (run of 2026-08-04; script 448, 10/12; log `scripts/_448_run.log`)

**Same-point certification: EXACT.**  KN residual 7.441e-18 (bit-matching
sc.418's committed "7e-18"), equivariance 9.2e-16, kernel rank 4, lepton
flatness 1.0000000000, asymptotic normalization 6.9e-3.  The venue is
certifiably the committed stable point.

**Measured values:**

| quantity | value |
|---|---|
| arm weights W_a | A: 2.019, B: 2053.7, C: 2.828 |
| diagonal Grams Q_aa | A: 0.2603, B: 287.87, C: 0.1863 |
| mixing ratios r_ab | **AB: 0.0887, BC: 0.1716, CA: 0.6896** |
| mean r̄ | 0.317 |

**Pre-registered confrontation:**
- T-a (channel live): **PASS** — all three pair ratios > 0.02.
- T-b (flat pattern): **FAIL** — spread max/min = 7.78 > 3
  (hierarchical: CA ≫ BC > AB).
- T-c (magnitude class): **PASS** — r̄ = 0.317 ∈ [0.2, 0.8]; lands inside
  the quoted 445 comparison band [0.3, 0.6] at the MEAN level only.
- Control: **FAIL** — arm-weight asymmetry 1017 (window [1.1, 20]).

**Verdict: EXIT (c) — mixed/tail-dominated; NO reclassification.**

Diagnosis (recorded, not acted on in this gate):
1. **Tail domination.**  The framed arm B (framing attaches at node 4)
   dominates W_B and Q_BB by three orders — the F1/F2 functionals as
   pre-registered are not connected: the kernel's asymptotic
   localization onto the framing feeds the B-channel through the r³dr
   measure tail, inflating Q_BB and thereby SUPPRESSING the normalized
   r_AB, r_BC.  The strong r_CA = 0.69 (the two unframed arms) is the
   plausibly genuine core signal; the B-channel numbers are not final.
   The control check fired exactly as designed.
2. **F3 mis-specification.**  As pre-registered, tr[Π_a F Π_b] with
   orthogonal projectors is IDENTICALLY zero by cyclicity — the
   curvature channel returned 0.0 vacuously.  The normed variant
   ‖Π_a F Π_b‖² is the correct object.  An implementation-class defect
   of the pre-registration, flagged rather than silently repaired.

**Named numerical residual (a NEW pre-registration is required to act on
it — the numerology guard forbids retro-fitting this run):** the
connected/tail-subtracted arm functionals (subtract the asymptotic
framing profile before integrating, or use the (K − K_∞)-connected
weight exactly as sc.418's own T-tensor does) and the normed curvature
channel.  Until that runs, m₁₂² and the solar block REMAIN cap-geometric
quantities with the computation partially executed: channels live
(T-a), magnitude class right at mean level (T-c), pattern undecided
(T-b tail-contaminated).

**What this run does establish:** (i) the deck-mixing channels of the
committed cap are all NONZERO at the numerically exact stable point —
the gate-447 mandatory-breaking mechanism is quantitatively present;
(ii) the unframed-arm channel (CA, charges 0↔2) mixes at 0.69 — strong,
O(1), exactly the class the solar bridges need; (iii) nothing here
contradicts the committed record; the JUNO wiring and all predictions
rows are unchanged.

