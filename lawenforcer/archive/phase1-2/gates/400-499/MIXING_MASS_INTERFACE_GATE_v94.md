# The mixing-mass interface gate: the n-fork m₁₂² attack (v94)

**Gate 444 — 2026-08-04**
**Certificate:** `scripts/444_mixing_mass_interface_datum.py` — **23/23 PASS**
**Consumes:** gates 419 (X1 invariant), 423 (degeneracy theorem, √2-w
doublet, one-subtraction structure), 424 (lock-branch exclusion), 428
(two-sector mixture, required m₁₂²), 429 (sterility zero, Morse rank-one,
gauge rank-one).
**Type:** deterministic proof/consistency certificate; no scans, no fits.

## 1. Executive verdict

**The n-fork RESOLVES — not by deriving n, but by a forced
reclassification: the mixing mass m₁₂² is a NEW IRREDUCIBLE INTERFACE
BOUNDARY DATUM whose value the committed anchors fix at
m₁₂² = 0.9952 w², and the n-fork ceases to be an open scheme choice.**

The structure of the argument:

**U(1)² SELECTION THEOREM.**  Every committed quantum channel preserves
the two independent sector phases U(1)_a × U(1)_ν:
- the Morse/Weyl-response channel is a function of the total weight-2
  density |h_a|² + |h_ν|² (phase-Fourier projection of the (−1,+1)
  charge sector = 0 to 5e-17);
- the shared-SU(2)_L gauge channel couples sector-diagonally (gauge
  bosons carry no sector charge; a mixing self-energy is homogeneous in
  the seed, |c| ~ g²/16π² ≪ 1 ⟹ no bootstrap);
- the fermionic spectral traces carry ZERO h_ν-degree at renormalizable
  level (gate-429 sterility: the four dim-4 ν-trilinears have Z₄ center
  charges {3,1,1,3}).

The mass mixing h_a†h_ν carries charge (−1,+1) ≠ 0, so **each committed
channel gives m₁₂² = 0 exactly**.  The unique committed
charge-compensating spurion is Δ, through the one center-allowed
invariant 10·16·16 (2+1+1 ≡ 0 mod 4; direct 10·16 mixing has no singlet,
dim 160 = 16 + 144) — and the ν-leg sterility makes that channel
dimension-5.

**THE Δ CHANNEL IS QUANTITATIVELY DEAD.**  Dressed bound with committed
numbers (leak w/Λ = 7.5e-6; universal-Yukawa trace 2g² = 0.882;
loop 1/16π²): m₁₂² ≤ 4.2e-8 w² under the committed one-subtraction
scheme — **7+ orders short** of the required 0.995 w².  The unsubtracted
Λ-quadratic reading overshoots ×745 and is excluded by sc.423's exact
one-subtraction structure.  No committed reading lands at the datum.

**THE DICHOTOMY FORCES BRANCH (a).**
- (b) *no mixing*: the light Higgs is a pure sector state.  Pure-active
  ⟹ y_t = y_lock = 0.5422 vs the committed run-up 0.4015 — 35% high,
  top-mass excluded (independently consistent with gate 424's
  lock-branch m_H exclusion, −0.105).  Pure-inert ⟹ y = 0 — excluded
  outright.
- (a) *the mixing mass exists as boundary data*: FORCED.  Required value
  m₁₂² = n√(1−n²)·2w² = **0.9952 w²** (n² = 0.5486; the two independent
  committed routes to n — the X1 matching-norm invariant and the Yukawa
  anchor ratio 0.4015/0.5422 — agree to <0.1%).  Equivalently
  μ₃ = 0.995 w: an O(1)-natural trilinear at the breaking scale, no new
  hierarchy.

## 2. What changed in the ledger

| Before (gates 428/429) | After (this gate) |
|---|---|
| n-fork = open scheme choice, "sole m_H blocker" | n-fork = ONE named boundary datum m₁₂² (= μ₃w), value anchor-fixed |
| m_H status: C(n-fork), miss +0.026 | m_H status: **C(m₁₂²-datum)**, miss +0.026 unchanged |
| interface ledger: κ_Δ, δ_EW, ℓ_cc | interface ledger: κ_Δ, δ_EW, ℓ_cc, **m₁₂²** |

This is the same terminal shape as the κ_Δ arc (gates 413–418): every
committed emergence route closed by exact mechanisms (here: one symmetry
theorem + one quantitative bound), leaving one named O(1)-natural datum.
It is also the FIFTH appearance of the structure-blind-interface pattern
(Morse bubble, gauge loop, portal block, residue gate 441, and now the
U(1)²-invariant channels).

## 3. Numerology guard

m₁₂² = w² *exactly* (0.5% away) would force n = 1/√2 and
y^SM(Λ) = 0.3834 vs the committed 0.4015 — a 4.5% miss, outside anchor
precision.  REJECTED: the datum is 0.9952 w², not a hidden exact law
(the same discipline that killed the √(λ_Sλ_M) alignment benchmark at
gate 429).

## 4. Consistency notes

- The mixture angle θ = 42.21° is near-maximal, consistent with the
  sc.423 degeneracy theorem: with quasi-degenerate diagonals, an O(w²)
  off-diagonal dominates the angle — the structure hangs together.
- The pert-b branch of gate 424 lives inside the anchor class at the
  band level; the dichotomy here concerns the mixture's dynamical
  support, and its residual spread stays inside the declared ±0.051/
  ±0.020 bands.
- DO NOT reopen: deriving m₁₂² from deck/sector-covariant functionals is
  closed by the same class of argument as gates 414/418/441; any future
  derivation claim must name a NEW charge-(−1,+1)-breaking datum first.

## 5. Propagation list — EXECUTED (2026-08-04, author-authorized)

1. monolith prop:higgs-mass: current-status addendum appended to the
   status bracket (the retired −|Z₆|² language superseded in place;
   retrodiction now "conditional on the m₁₂² interface datum");
   rebuilt clean;
2. PREDICTIONS_LEDGER row 1: C(n-fork) → C(m₁₂²-datum) with the
   anchor-fixed 0.9952 w²; cross-cutting note 1 extended;
3. resolution banners added to TWO_SECTOR_HIGGS_GATE_v94.md and
   KAPPA_X_INTERFACE_GATE_v94.md;
4. QUADRATIC_SECTOR_WORKPLAN.md follow-on-2 row added — **workplan
   CLOSED, no open follow-on remains**.

Next free script: 445.

---

## Postscript (2026-08-04, gate 447: the datum RECLASSIFIES as a cap-geometric quantity)

`CAP_FLUX_DECK_BREAKING_GATE_v94.md` (script 447, 25/25): the forced non-flat cap flux (SNF(E6) surjectivity + flat non-extension) supplies the named sector-phase-breaking datum this gate required.  The mandatory-breaking theorem (boundary constraint rank 6 vs cap rank 0) + the open Delta-leg channel + the O(1) wall-locality amplitude class reclassify m12^2 = 0.9952 w^2 from irreducible boundary datum to CAP-GEOMETRIC QUANTITY with a defined, unexecuted overlap quadrature (venue: the sc.418 affine-E6 stable point; target fixed by THIS gate in advance).  The SS1 discipline stands: the deck-charged datum is named -- it is the forced cap flux.
