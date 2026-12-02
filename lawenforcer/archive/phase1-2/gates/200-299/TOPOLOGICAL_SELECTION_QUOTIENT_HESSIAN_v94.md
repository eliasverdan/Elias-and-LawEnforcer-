# The quotient continuous-moduli Hessian: rigidity, the forgotten classical term, and the physical orientation discriminator

**v94, 2026-07-14 (part 6, closing the named open item of `rem:orientation-status`(b)).**
New committed script: **237** (27/27; renumbered from 234 — number taken by the parallel session's actual-kernel script). Topology lane = 230+ block. Not (7,7) territory:
every object is a compact S³/T* boundary-tower computation.

> **One-line verdict.** Three results: **(1)** H¹(T*, ad ρ_W) = 0 — flat connections on
> S³/T* are *isolated*; rolling between vacua is cohomologically impossible
> (rem:no-rolling-modulus corroborated at the π₁/cohomology level). **(2)** The Cartan
> "Wilson-moduli" directions are **non-flat on S³/Γ** and carry a classical YM mass the
> proxy analysis omits (an S¹ intuition); but at the committed g = 0.66 the classical term
> (≈ 91 in trace-direction units) does **not** dominate the quotient-exact one-loop
> fermionic curvature (≈ 338, from a new closed form). **(3)** The **total** physical
> Hessian is positive under the committed orientation (≥ 244; the SM point is stable —
> the "CW-massed" census confirmed, with the mass a genuine classical+CW sum) and
> **negative across the entire gauge-bound range under the flipped orientation**
> ([−432, −63]) — so the physical stability principle discriminates orientations on the
> quotient, **upgrading sc.233's de-anchoring from the one-loop level to the physical
> level** (two mechanical caveats named).

---

## 1. Rigidity (T0–T4)

The deck representation splits into χ_q weight lines plus the fixed Cartan. Exact
generator-relation cocycle computation on the explicit 24-element T* (ℚ(ω) field
arithmetic): trivial line — Z¹ = Hom(T*, ℂ) = 0 (torsion abelianization); non-trivial
lines — dim Z¹ = dim B¹ = 1 (averaging). Hence **H¹(T*, ad ρ_W) = 0 at every flat
point**: no continuous flat moduli exist; every deformation is non-flat at first order;
"rolling off" any vacuum is impossible cohomologically, not merely dynamically.

## 2. The classical term the proxy forgets (T5–T9)

On S¹ compactifications the Wilson torus is classically flat and the one-loop Hessian
decides. On S³/Γ it is not: A = θσ³⊗H has F = θ dσ³⊗H ≠ 0 (curl σ = 2σ, anchored by the
Maxwell bottom ω = 2). Every neutral Cartan direction carries classical mass²; every
charged direction starts at the bottom of the charged twisted vector tower. For
H = diag(1,1,1,−3), in the stated convention (1/2g²)∫tr_f|F|²:
**classical″ = 4·tr(H²)·Vol(S³/T*)/g² ≈ 90.6** at g = 0.66. Structural finding: the
one-loop Cartan Hessian of app:trivial-vacuum-analysis is not the whole story on the
quotient — but neither is the classical term (next section).

## 3. The quotient-exact one-loop curvature (T10–T16) — new closed forms

Along the fibre direction the spinor family D(b) = D + bγ³ closes in exact 2×2 blocks at
fixed (j, m):

- **Block identity** (verified as a polynomial identity in b):
  (|λ₊|+|λ₋|)² = 4[(j+1)² + 4m(j+1)b/(2j+1) + b²].
- **Per-(j,m) curvature** 2[1 − 4m²/(2j+1)²]/(j+1); **per-j sum = 16j/(3(2j+1))**
  (→ 8/3 asymptotically; 0 at j = 0). Finite-difference cross-checked (this check caught
  a factor-2 slip in the first draft — the reason it exists).
- **Quotient assembly:** deck-relative multiplicities ΔN are 12-periodic mean-zero;
  Abel/Richardson gives the fermionic moduli curvature per unit charge²
  **K_F = 0.640619** (Galois-symmetric in q). The divergent absolute part is deck-blind
  (Frobenius mean) = the flat vacuum polarization absorbed in the running of 1/g² — the
  same absolute/relative split as the committed Casimir apparatus.

## 4. Assembly and verdicts (T17–T24), H = diag(1,1,1,−3), unit-coherent

| term | value |
|---|---|
| classical″ (orientation-free) | +90.6 |
| one-loop fermionic, K_F·528 (committed: +) | +338.2 |
| one-loop gauge bound, K_F·96·3 | ≤ 184.5 |
| **committed-orientation total** | **≥ +244 > 0** |
| **flipped-orientation range** | **[−432, −63] < 0** |

- **No classical dominance** (ratio one-loop/classical ≈ 3.7): the quotient moduli
  Hessian is live orientation-sensitive physics.
- **SM point resolved:** positive total under the committed orientation — the
  rem:no-rolling-modulus "CW-massed" census is confirmed quotient-level, the mass being a
  genuine classical+CW sum. The sc.233 proxy indefiniteness is resolved: the proxy
  omitted both the classical term and the correct quotient kernels.
- **The physical discriminator:** under the flip, the total is negative for the *entire*
  gauge-bound range — premise (S) applied to the **total physical functional** forces the
  committed orientation. sc.233's dichotomy (previously at the one-loop-functional level)
  is thereby upgraded.
- Unchanged: the inter-sector ordering (sc.232) — a statement about one-loop *values* at
  flat points, where the classical term vanishes identically.

**Named caveats (mechanical follow-ups, honesty):** (i) a factor-2 trace-convention shift
in the classical term would make the flip verdict depend on the exact vector-tower
curvature rather than the ×3 bound; (ii) the exact spin-1-block vector curvature should
replace that bound. Neither affects the committed-orientation positivity (margin 244).

## 5. Monolith update

`rem:orientation-status`(b) — the named open item — updated in place with the sc.237
result (backup of the propagation pass retained; rebuild verified). No other monolith
text touched.

## 6. Scripts

- `scripts/237_quotient_moduli_hessian.py` (27/27) — T* generator/word machinery; exact
  ℚ(ω) cocycle ranks (H¹ = 0); frame-algebra classical term; 2×2 block identity + closed
  per-j curvature; deck-relative Abel assembly (K_F); unit-coherent assembly for an
  explicit H; verdicts and caveats.
- Builds on: 233 (orientation fork), 232 (kernels, multiplicities), 210/197 (counting
  machinery), `app:trivial-vacuum-analysis`, `rem:no-rolling-modulus`,
  `rem:orientation-status`, `prop:Lich-vanish` (classical anchor).
