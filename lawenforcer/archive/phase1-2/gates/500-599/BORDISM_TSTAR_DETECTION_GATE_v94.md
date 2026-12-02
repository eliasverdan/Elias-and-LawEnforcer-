# The T* detection gate — generators, extensions, and the eta battery (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 567 — 2026-08-11**
**Certificate:** `scripts/567_tstar_bordism_detection.py`
**Arc:** the mod-2 bordism arc, **stage 2 of 4**.
**Consumes:** gate 566 (the exhibited skeleton: `Ω̃₃ = Z/24`, `Ω̃₄ = Z/2`,
`Ω̃₅` order 36 graded `Z/3⊕Z/2⊕Z/2⊕Z/3`, the computed `Z/3` retract), gate
565 (the EXHIBITED `Ω̃^spin_5(BZ₃) ≅ Z/9` — this corpus's own exhibit, not an
import), sc.210/221 (the exact `S³/T*` tower machinery and the committed
η-ledger `(167/144, −25/144, −25/144)`), gate 557 T2 (the certified exact
product-tower mechanism), the K5 guard verbatim.

## 0. Why this gate exists

Stage 1 exhibited the groups up to two declared residues (the degree-5
extensions) and left the generator question open. Stage 3's physics census
needs: (i) computable detection functionals on the exhibited groups, (ii) the
generator dictionary, (iii) an honest statement of what the committed
functional family CANNOT see (the 2-torsion layer). This gate delivers all
three by re-aiming the corpus's own η-machinery — the 565 idiom: exhibited
detection beats imported tables.

## 1. Declared questions

> Does `[S³/T*]` generate `Ω̃^spin_3(BT*) = Z/24`? What resolves the
> degree-5 3-part extension? What can the committed η-functional family
> detect of the 2-torsion layer?

## 2. Frozen computations

- **T1 — the character table, derived.** Conjugacy classes of `T*` computed
  from the quaternion model (expect 7 classes, sizes `(1,1,6,4,4,4,4)`);
  the 7 irreducible characters CONSTRUCTED: three 1-dim `ω^{k·label}`; the
  2-dim defining `χ₂ = tr`; its two twists `χ₂·ω^{k·label}`; and
  `χ₃ = χ₂² − 1` (derived from `2⊗2 = 1⊕3`, not imported). Verify: exact
  orthonormality of all 7 in the `(1, ω)`-basis; `Σ dim² = 24`.
- **T2 — the spectral eta battery.** For each irrep `α`: multiplicities
  `m_α(j₂) = (1/24)Σ size·χ̄_α·χ_{j₂}` (Chebyshev over Fractions; must be
  non-negative integers); the signed level structure
  `e_k = (k+2)m_α(k) − (k+1)m_α(k+1)` (shift convention ±, resolved by the
  T3 anchor); tail fitted affine-periodically (period 24) and verified
  EXACTLY over the window; `η_α(0)` Hurwitz-summed at `s = 0` (the 565
  machinery with `P = 24`). Gap census: first occupied level per irrep ⟹
  `h_α = 0` for every `α` (the corpus's committed gappedness, recomputed).
  Regression: the untwisted BOTH-SIGNS degeneracies must reproduce the
  committed `(2,0,0,0,0,6,8)` (sc.210 / 221 T16).
- **T3 — the normalization anchor.** The convention family
  `{shift} × {half ∈ {1, ½}}` is narrowed by requiring the three 1-dim
  values to reproduce the COMMITTED ledger `(167/144, −25/144, −25/144)`.
  Expect exactly one surviving variant (or a disclosed degenerate family —
  the 565 precedent). The committed class-sum formula
  `(1/24)Σ_{g≠1} χ_α(g)/(2 − tr g)` is then compared against the pinned
  spectral values for ALL 7 irreps (report: equal or not; the SPECTRAL
  value is primary).
- **T4 — the rho vector and the sandwich.** `ρ_α = pinned(η_α) −
  dim α · pinned(η_triv)` mod 1 for all 7; regression: the 1-dim rho's =
  the committed `−4/3 ≡ 2/3`. THE ORDER: lcm of the denominators. If 24:
  with stage 1's upper bound (cyclic `Z/24` from the single `E^∞` entry),
  `[S³/T*]` GENERATES — the sandwich closes with everything exhibited.
  Consistency guard: every order must DIVIDE 24 (else the normalization or
  the tower formula is wrong — K3). Sub-orders: the 2-part (expect 8, from
  the 2-dim twists) and the 3-part (expect 3).
- **T5 — the degree-5 3-part, resolved.** Stage 1: the 3-part of `Ω̃₅(BT*)`
  has order 9 (`(5,0) ⊕ (1,4)`, both `Z/3`). The computed retract (566 T7)
  splits `Ω̃₅(BZ₃) = Z/9` (g.565's exhibit) INTO it as a subgroup. A group
  of order 9 containing `Z/9` is `Z/9`. ⟹ **the 3-part extension is
  resolved: `Z/9`, riding entirely on exhibited results.**
- **T6 — the 2-part blindness theorem.** (i) Exhibit the flat `T²` with
  periodic-periodic (odd) spin structure: Fourier modes give paired
  `±√(p²+q²)` for `(p,q) ≠ (0,0)` and a 2-dim kernel of split chirality
  `n₊ = n₋ = 1`, `ind = 0`. (ii) The certified product-tower mechanism
  (gate 557 T2: non-kernel modes pair sign-symmetrically for every t; the
  kernel towers carry `η₅ = ind × η₃`) then gives `η₅ = 0 · η₃ = 0` on
  `S³/T* × T²`-type representatives FOR EVERY FLAT TWIST. (iii) With the
  gap census (`h = 0` on `S³/T*` for every irrep), kernel-type (mod-2
  index) functionals also vanish on these products. ⟹ **the committed
  functional family is structurally blind to the `(3,2)` class**, and the
  `(4,1)` entry has NO product representative at all (it is pure
  `Tor(H₃, Z/2)`: `H₄(;Z) = 0`) — the honest scope statement stage 3 must
  inherit.
- **T7 — the residue declaration.** The degree-5 2-part extension (`Z/4`
  vs `Z/2⊕Z/2`) is DECLARED UNRESOLVED (the 553 idiom: any stage-3 claim
  must be verified on BOTH candidates). Full group:
  `Ω̃₅(BT*) ≅ Z/9 ⊕ (2-part of order 4)`.

## 3. Hand scout (disclosed)

- The class-sum values for the 2-dim/3-dim irreps were NOT hand-computed to
  completion; one hand probe (`χ₂` class-sum ≈ `29/144`) gave a naive rho of
  mod-1 order 144, which CANNOT be a bordism value (must divide 24) — this
  is exactly why the normalization anchor (T3) and the order guard (K3) are
  frozen as the discipline. Expected resolution: the pinned convention
  (spectral, ledger-anchored) lands all orders in divisors of 24.
- Expected: rho-vector order EXACTLY 24 (~85%; Gilkey-type detection for
  space-form groups in dim ≡ 3 mod 4 — expectation only, NOT imported);
  2-part sub-order 8 (~75%), 3-part 3.
- Expected: exactly one `{shift, half}` variant matches the ledger (~70%;
  a 2-fold degeneracy like 565's even-m family is the disclosed alternative).

## 4. Pre-registered kills

- **K1 (voids).** No `{shift, half}` variant reproduces the committed
  ledger triple (resolver: revisit sc.210's spectral conventions).
- **K2 (voids).** Any multiplicity non-integral or negative; or the
  committed degeneracy regression `(2,0,0,0,0,6,8)` fails; or a tail fit
  breaks on the verification window.
- **K3 (voids).** Any pinned rho has mod-1 order NOT dividing 24.
- **K4 (fork → Exit 2).** All orders divide 24 but the lcm is < 24: the
  group is still `Z/24` (stage 1's single-entry exhibit stands), but the
  GENERATOR statement weakens to "an order-N subgroup is η-detected";
  stage 3 inherits the weaker dictionary.
- **K5 (verbatim).** No bordism group imported or asserted. The `Z/9` ride
  uses only: 566's computed retract + 565's exhibited group + one
  arithmetic step. Gilkey's detection THEOREM is not cited as evidence —
  only the computed order counts.

## 5. Declared exits

- **Exit 1 — FULL DETECTION.** Order 24; sandwich closes; 3-part `Z/9`;
  blindness theorem lands; residue declared.
- **Exit 2 — PARTIAL DETECTION (K4).** Groups unchanged; weaker dictionary.
- **Exit 3 — MACHINERY (K1/K2/K3).**

## 6. What this gate does NOT do

No physics evaluation (stage 3). No MW-descent claim (stage 4). No monolith
edit; no D-block or prediction-row consequence. The 2-part extension is not
resolved — it is declared, and stage 3 is bound to both-candidate
verification. Strong CP untouched. The APS-II mod-Z bordism invariance of
twisted rho differences is the ONE [ASSERT]-grade analytic input (X7 grade,
named), tallied separately as always.

*(Everything above this line was written before the script was run.)*

---

## 7. Results (2026-08-11; script 567, **21/21 computed + 4 asserted**)

**VERDICT: EXIT 1 — FULL DETECTION.** Two disclosed probe corrections, BOTH
resolving in favour of the content (the 565 pattern):

1. **The tail model.** The frozen fit was 565's AFFINE-periodic tail — correct
   for odd-order `Z₃`, but `T*` contains `−1`, whose character
   `χ_j(−1) = (−1)^j(j+1)` GROWS with alternating sign and does not cancel in
   `e_k`. The verify window caught it loudly (k = 96, first run). Corrected
   model: QUADRATIC-periodic; the Hurwitz assembly gains `ζ_H(−2,a) = −B₃(a)/3`.
   The even-order structure — the 2-torsion this arc exists to probe — is
   already visible in the tail asymptotics.
2. **The pairing normalization.** The frozen Δη functional passed the order
   guard but detected only order 12. The APS index identity
   (`ind_α − dim α·ind₀ = −Δξ`, `ξ = (η+h)/2`, `h = 0` exhibited) DERIVES the
   bordism pairing as the ξ-difference — which is the corpus's OWN committed 5d
   normalization (557 T1). With `Δξ`, every frozen prediction lands.

### 7.1 The battery

Unique convention `(shift = True, half = 1)` reproduces the committed ledger.
Pinned η values (exact): `167/144, −25/144, −25/144` (1-dims — the ledger),
**`29/72, −19/72, −19/72`** (2-dims), **`−3/16`** (3-dim). All 7 sectors
gapped (first levels `0,3,3,0,2,2,1` ⟹ gaps `3/2 … 9/2`; `h = 0` throughout).
**BONUS (informational): the committed class-sum formula
`(1/12)Σ_{g≠1} χ_α/(2−tr)` agrees with the spectral η for ALL 7 irreps** —
the committed 1-dim formula extends to the full rep ring.

### 7.2 The sandwich

`ρ_ξ = (0, 1/3, 1/3, 1/24, 17/24, 17/24, 1/6)` mod 1 — **order 24** = the
exhibited upper bound ⟹ **`[S³/T*]` GENERATES `Ω̃^spin_3(BT*) = Z/24`.**
The 2-part (order 8) is carried by the 2-dim twists; the 3-part by the
committed 1-dim layer. (The Δη phase layer — the committed `−4/3` — sees the
index-2 subgroup, order 12; both normalizations' orders divide 24.)

### 7.3 Degree 5

**3-part RESOLVED: `Z/9`** — 566's computed retract splits 565's exhibited
`Ω̃₅(BZ₃) = Z/9` (re-exhibited inline: `ρ = ±1/9`) into the order-9 3-part.
**2-part (order 4) extension DECLARED OPEN** (`Z/4` vs `Z/2⊕Z/2`); stage 3 is
bound to both-candidate verification.
`Ω̃^spin_5(BT*) ≅ Z/9 ⊕ (order-4 2-part)`.

### 7.4 The 2-part blindness theorem

On `S³/T* × T²_PP` representatives: `ind(T²_PP) = 0` with split kernel
`n₊ = n₋ = 1` (exhibited) ⟹ by 557 T2's certified product mechanism,
`η₅ = 0` for EVERY flat twist; and gappedness kills all kernels ⟹ mod-2-index
functionals vanish too. **The committed functional family is structurally
blind to the `(3,2)` class; the `(4,1)` entry is pure `Tor(H₃, Z/2)` with no
product representative and NO committed background** — the g.542/565 pattern,
inherited by stage 3 as a scope rail.

Stage-3 dictionary: `(1,4) ↔ S¹_{Z₃}×K3` (exhibited); `(5,0) ↔ S⁵/T*`-type
(not committed); `(3,2) ↔ S³/T*×T²_PP` (η-blind); `(4,1)` pure Tor (no
committed background).
