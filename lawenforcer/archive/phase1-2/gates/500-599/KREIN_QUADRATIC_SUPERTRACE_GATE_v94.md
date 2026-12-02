# The Krein-graded quadratic supertrace (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 562 — 2026-08-11 (speculation-frontier arc, computation 2 of 2)**
**Certificate:** `scripts/562_krein_quadratic_supertrace.py`
**Consumes:** g.427 (the by-product theorem: finite-triple
`Str(D_F^{2k}) = 0`, k = 1,2,3, at vacuum AND random fields, by the KO-6
J-pairing; the F2/F4 independence; the `10^72` CC/EW mismatch), g.423/424
(the quadratic-sector structure; m_H band machinery — NOT re-run),
`lem:grav-quadratic-positivity` + the gravity-arc ghost-mass fix (the
bosonic quadratic form is positivized), `lem:brst-determinant-line-quotient`
(ghosts cancel unphysical polarizations only), the committed tower
degeneracies `(2,0,0,0,0,6,8)` (sc.210).

## 0. The question

Speculation 4 of the frontier discussion: does a Krein/J-graded supertrace
structure cancel the quadratic (`a₂` / `Λ²|H|²`) sensitivity of the
committed theory — hierarchy protection without SUSY? The corpus already
contains half an answer (g.427's by-product); this gate completes the
structure: does the finite-triple cancellation EXTEND to the full product
tower, is it an identity in the Higgs field, and does anything committed
do the same on the bosonic side?

## 0b. HAND SCOUT — FULL DISCLOSURE (the 523/473 idiom)

1. **The tower extension looks like a two-line theorem.** For the product
   operator `D = D_geom ⊗ 1 + γ_geom ⊗ D_F`, every term of `D^{2k}`
   carries on the triple factor either `Str_F(D_F^{2j}) = 0` (j ≥ 1,
   g.427) or `Str_F(1) = 0` (equal block dimensions `(+,−,−,+)` on
   `(PL, PR, AL, AR)`) ⟹ the graded trace vanishes LEVEL-BY-LEVEL in the
   tower. Expected: certified on a model product carrying the committed
   degeneracies.
2. **The field-identity should hold:** g.427 found `Str = 0` at random
   `Φ`; expect the numerical `Φ`-Hessian of `Str(D_F²)` at the vacuum to
   vanish too ⟹ **the fermionic `Λ²|H|²` coefficient cancels
   identically** — the fermionic half of the hierarchy is
   Krein-protected in the committed structure.
3. **The bosonic side has no committed grading.** The gravitational
   quadratic form is positivized (`lem:grav-quadratic-positivity`; the
   ghost-mass fix); BRST removes only unphysical polarizations; the
   DeWitt `(6,4)` signature does NOT enter the committed heat trace as a
   sign grading. A bosonic supertrace would be a NEW declaration —
   exactly P-C's complement, not committed content.
4. Expected verdict (~75%): **Exit P — PARTIAL: fermionic protection is a
   theorem of the committed structure (427 + the tower extension); the
   hierarchy's genuine carrier is the BOSONIC F2 channel; δ_EW's
   irreducibility is CONFIRMED and sharpened ("the tuning is purely
   bosonic"); the full idea-4 unlock is refuted; the CC–EW merge stays
   separately dead (the 427 `10^72`).**

## 1. Frozen tests

- **T1 — 427 regression.** Rebuild the finite triple verbatim (same
  committed Yukawas, Majorana pattern, `γ_F = diag(+,−,−,+)`, seed
  20260427): `Str(D^{2k}) = 0`, k = 1,2,3, at the vacuum and the same two
  random field points, relative to the plain trace, at `< 1e-12`.
- **T2 — the field-identity.** `Str(D_F²(Φ)) = 0` at 20 fresh random `Φ`
  draws (declared seed 562), AND the numerical `Φ`-Hessian of
  `Str(D_F²)` at the vacuum (4 real directions of the doublet, central
  differences) vanishes at `< 1e-10` relative ⟹ the fermionic
  `Λ²|H|²` coefficient is zero AS AN IDENTITY, not at points.
- **T3 — THE TOWER-EXTENSION THEOREM (the new content).**
  (i) `Str_F(1) = 0` (equal block dimensions — computed);
  (ii) the model product with the COMMITTED tower: levels
  `λ_k = ±(3/2 + k)`, degeneracies `(2,0,0,0,0,6,8)` (k ≤ 6):
  `STr((D_geom ⊗ 1 + γ_geom ⊗ D_F)^{2k}) = 0` for k = 1,2,3, to machine
  precision, AND level-by-level; (iii) the algebraic reason exhibited
  (each expansion term factorizes through a vanishing triple factor);
  (iv) the `Φ`-Hessian of the FULL product supertrace vanishes too (the
  tower inherits the field-identity).
- **T4 — the bosonic side (anchors + census).** (i) anchors:
  `lem:grav-quadratic-positivity` present; the F2/F4 independence and the
  `10^72` mismatch present in the 427 record (re-verify the arithmetic
  `1.2e-24 / 3.3e-96 ≈ 10^{71.6}`); (ii) statement checks: the committed
  bosonic channels carry no sign grading (positivized form; BRST removes
  only gauge doublets) ⟹ NO committed mechanism cancels the bosonic
  `a₂`; a bosonic supertrace would be a new P-C-class declaration.
- **T5 — the verdict assembly.** The idea-4 census: fermionic = theorem;
  bosonic = carrier; δ_EW confirmed-and-sharpened; CC link dead by
  arithmetic; no ledger change.
- **Guards.** κ_Δ, δ_EW, m₁₂², ℓ_cc statuses untouched regardless of
  exit; the CC-magnitude no-gos NOT reopened; Scheme A untouched; the
  m_H band (423/424) not re-run; no monolith edit.

## 2. Kills / exits

- **K1 (voids):** T1 fails — the 427 by-product does not reproduce;
  machinery stop.
- **Exit P (expected):** T2/T3 land, T4 finds no bosonic grading ⟹
  PARTIAL protection: **the fermionic tower is Krein-protected as an
  identity; the hierarchy is purely bosonic**; speculation 4 closed as
  "half-true, already latent in the corpus; no unlock".
- **Exit F (surprise, negative):** T3 fails — the cross terms do NOT
  cancel; the protection is triple-only; record the obstruction.
- **Exit B (surprise, positive):** T4 uncovers a committed bosonic
  grading ⟹ pursue immediately (would be the real unlock).

## 3. Predictions (frozen)

- **P1** T1 reproduces at `< 1e-12`.
- **P2** the field-identity holds (`< 1e-10`).
- **P3** the tower extension holds to machine precision, level-by-level,
  k = 1,2,3.
- **P4** no bosonic grading; the `10^72` arithmetic checks.
- **P5 → Exit P.**

## 4. What this gate does NOT do

No naturalness claim beyond the fermionic identity; no new grading is
declared; no CC statement (the magnitude no-gos stand; the `10^72` keeps
the sectors decoupled); no ledger or monolith edit; the parked rows and
the numerical stack are untouched.

*(Everything above this line was written before the script was run.)*

---

## Results (2026-08-11; script 562, **10/10 computed + 2 asserted — EXIT P**)

**PARTIAL PROTECTION, exactly as registered: the fermionic tower is
Krein-protected as an identity; the hierarchy is purely bosonic.** All
five predictions held; first run.

1. **T1:** g.427's by-product reproduces at `9.1e-17`.
2. **T2 (new):** `Str(D_F²(Φ)) = 0` at 20 fresh field points (`9.4e-17`)
   and the `Φ`-Hessian at the vacuum vanishes (`1.1e-11`) — **the
   fermionic `Λ²|H|²` coefficient is zero AS AN IDENTITY in the field.**
3. **T3 (the new theorem):** the cancellation EXTENDS to the full product
   tower carrying the committed degeneracies `(2,0,0,0,0,6,8)`:
   `STr(D^{2k}) = 0`, k = 1,2,3, at `9.1e-19`, **level-by-level**
   (`3.8e-18`), and the field-identity is inherited (`1.2e-18`). The
   algebraic reason is two lines: every term factorizes on the triple
   through `Str_F(D_F^{2j}) = 0` or `Str_F(1) = 0`.
4. **T4:** no committed bosonic grading exists
   (`lem:grav-quadratic-positivity`; BRST removes only unphysical
   polarizations; the DeWitt `(6,4)` signature does not enter the heat
   trace as a sign); the CC/EW channels stay decoupled
   (`1.2e-24 / 3.3e-96 = 3.6e71`).

> **Speculation 4 verdict: HALF-TRUE AND ALREADY LATENT.** Naturalness
> without SUSY holds on the fermionic side of the committed structure —
> now as a tower-level field-identity, not just a vacuum by-product. What
> remains of the hierarchy problem is exactly the bosonic F2 channel:
> **δ_EW's irreducibility is CONFIRMED and SHARPENED — "the tuning is
> purely bosonic."** No unlock; no ledger change; a bosonic supertrace
> would be a new P-C-class declaration the corpus does not contain.

Candidate monolith remark (AUTHOR DECISION, not applied): the fermionic
tower-protection identity deserves a sentence wherever δ_EW is discussed —
it sharpens the honest statement of what is and is not tuned. Next:
script 563.
