# The triplet-twist η discriminator: Δη = 1 exactly — the family fork is spectrally visible (v94)

**Gate 383 - 2026-07-30**
**Certificate:** `scripts/383_triplet_twist_eta_discriminator.py` (14/14; exact rationals + Q(ω); Abel spectral cross-check)
**Follows:** gate 382 (`THREE_DIM_IRREP_SUBSTRATE_GATE_v94.md`), which localised the fork on the order-4 (Q₈) class
**Addresses:** `rem:three-dim-irrep-residual` / round-7 §14 / audit avenue **A5**

---

## What was computed

The twisted Dirac η on S³/T\* for every family-candidate module, via the
per-element defect sum

    η(D_ρ) = (1/24) Σ_{γ≠1} χ_ρ(γ) · F(γ),   F(γ) = 2/(2 − tr γ),

derived from the flat-twisted Bär spectrum ±(k+3/2) with Peter–Weyl
multiplicities and Hurwitz/Abel continuation.

**Convention pinned by a double anchor.** The formula reproduces **both**
committed equivariant η-ledger values on S³/T\* exactly:

| twist | η | status |
|---|---|---|
| trivial (rank 1) | **167/144** | committed ledger anchor #1 — exact |
| χ₁, χ₂ (each) | **−25/144** | committed ledger anchor #2 — exact, imaginary parts identically zero |

A wrong side/sign/orientation convention cannot hit both exact rationals.
The spectral route independently confirms the bookkeeping: the regular
module's lowest level is the Killing-spinor pair (m₊ = 2, m₋ = 0 at ±3/2 —
matching `prop:S3T-killing-spinors` exactly), and Abel sums of the actual
spectrum converge to the defect-formula values.

## The result

| module (rank 3) | η | ρ-invariant (η − 3·η_triv) |
|---|---|---|
| regular χ₀⊕χ₁⊕χ₂ | **13/16** (three ways: character sum; direct class function; Q₈-pushdown η_triv(S³/Q₈)) | −8/3 |
| triplet (A₄) | **−3/16** | −11/3 |

**Δη = η_regular − η_triplet = 1, exactly** — and recomputing the difference
from gate 382's T8 class function alone gives the same value from the
order-4 class only: (1/24)·6·4·F(ord-4) = 1, with F(ord-4) = 1. The
localisation prediction is verified.

Supporting structure:

- **h = 0 for every flat twist** (the quotient spectrum is a subset of
  ±(k+3/2)), so reduced-η conventions shift nothing;
- **Δη ≠ 0 under every affine reconvention** c·η + d·rank (equal ranks ⟹
  Δ → c·1 ≠ 0), including (η+h)/2;
- the unit of asymmetry is visible at the bottom of the tower: the triplet's
  lowest modes sit at **−5/2** (multiplicity 2, first positive at +7/2),
  where the regular module starts at **+3/2** with the Killing-spinor pair;
- ρ-invariants are **equal mod 1** (both ≡ 1/3: same flat-bundle torsion
  class) but differ by the **integer 1** — one unit of spectral flow. The
  discriminating content therefore lives in the counting/index layer, not in
  torsion.
- Recorded observation (not adjudicated): η(spinorial-2 twist) = 29/72,
  sharing the numerator of `prop:eta-Tstar`'s −29/432 under a convention
  factor.

## Consequence for avenue A5

Gate 382's T8 dichotomy is **resolved to its first branch**: the fork
between the regular deck-character family and the A₄-triplet family **is
spectrally visible** — the discriminator does not cancel. The collapse
branch (A5 ≡ A9, exclusion only via the cover-pushforward identification)
is **refuted**: the boundary spectral data themselves separate the two
candidates, by one exact unit.

## The remaining step, sharply posed

To convert visibility into the (I4)-independent **exclusion**, one committed,
independently-anchored consumer of the **family-twisted** boundary η/index
must be identified — the quantity that takes the regular-module value
(13/16-side data) where the triplet would supply −3/16-side data.
Candidates, in order of plausibility:

1. the **counting law / per-sector index-one structure** (consumes
   per-character η/index data; the integer-1 spectral-flow separation is
   exactly its currency);
2. **SC336's deck-charge Dirac-form foreclosure** (family-sector, but
   (I4)-adjacent — using it would need care to avoid circularity);
3. **Gate 333's threefold-cover Haar module** (= the A9 route — no longer
   *necessary*, per this gate, but still sufficient).

Explicitly **not** a valid consumer: the gauge-sector V_CW/Casimir ledger —
its 167/144-type entries are **Wilson-line** twists, not family twists.

Next: script **384** — trace the counting-law chain to the family-twisted
boundary term and certify which value it consumes. No monolith edit is made
by this gate (`rem:three-dim-irrep-residual`'s status is unchanged until the
consumer is named; what has changed is that the exclusion is now known to be
*spectrally possible* and quantified).

*(Method note: the Abel spectral check initially failed at x = 0.998 with a
fixed truncation K = 6000 — the coefficients grow like k², so the tail was
O(100). K now scales as 30/(1−x). The exact results were never affected.)*
