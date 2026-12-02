# The A5 orientation test (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 543 — 2026-08-10**
**Certificate:** `scripts/543_a5_orientation_test.py`
**Consumes:** `thm:LR-exact` + `rem:LR-exact-clause-scope`, `rem:LR-resolution`
(Candidate 1), `rem:LR-one-mechanism` incl. its script-532 correction,
`cor:WL`, `cor:Wilson-unique`, `thm:kps-carrier-branching-no-go` (the oriented
Cartan split `V = V_+ ⊕ V_−`, `K_PS = Spin(6)×Spin(4)`), monolith Step 16 and
`scripts/138_strong_cp_denote.py` T1 (the committed `r`), `rem:ale-orientation-anchors`
(Kronheimer `W^+ = 0`), the repaired ledger `sec:reader-guide` (A5 status **O**),
gate 522 CTRL-3, gates 524/525/526 and **gate 532** (the CS/θ route, closed
phase-only).

## 0. Why this gate exists, and what it does NOT reopen

Gate 532 closed **Candidate 2** (the non-perturbative relative θ-term): the
invariant discriminates but supplies no energy splitting without a second
CP-odd phase, and the committed content has none. **Candidate 1 — the
spacetime orientation — has never been tested.** Gate 522's CTRL-3 explicitly
protected it as open and forbade merging A5 into the orientation bit F2
without a certificate. This gate supplies the certificate, either way.

**This gate does not attempt to lift an energy degeneracy** and therefore does
not touch `thm:LR-exact` or its all-orders corollary. Candidate 1 is expressly
*kinematic*: "a topological choice, not a dynamical mechanism". The question is
whether the L↔R label is **defined by** data already in the ledger, not whether
one vacuum is dynamically preferred.

**The internal tension that makes this load-bearing.** `cor:WL` states that
"which SU(2) factor is identified with the weak interaction **is fixed by the
spacetime orientation**", and `cor:Wilson-unique` uses that to assert the SM
Wilson line is unique up to orientation — a *uniqueness* claim. The repaired
ledger says the opposite: the orientation "is Candidate 1, but whether it
*fills* this entry is **open** and is not assumed here." Both readings are in
the committed manuscript. Exactly one can survive this gate.

## 1. The committed structure being tested (read, not assumed)

- `thm:kps-carrier-branching-no-go`: the DeWitt tangent module carries its
  canonical **oriented** Cartan split `V = V_+ ⊕ V_−`, `dim V_+ = 6`,
  `dim V_− = 4`; the orientation involution has stabilizer
  `K_PS = Spin(6)×Spin(4)`, `k_PS = su(4) ⊕ su(2)_L ⊕ su(2)_R`, and the
  construction forces `S^+ = (4,2,1) ⊕ (4bar,1,2)`.
- Monolith `sec:normal-projectors` and Step 16: `su(2)_L = so(4)_+`
  (**self-dual**), `su(2)_R = so(4)_−` (**anti-self-dual**) — the two factors
  are distinguished by the **Hodge star on `V_−`**, i.e. by the **orientation
  of `V_−`**.
- Step 16 / script 138 T1: the geometric L↔R parity σ is the cotangent-fibre
  time reversal `T: e⁰ ↦ −e⁰`, acting as `r = diag(−1,−1,−1,+1)` on `R⁴_−`;
  `det r = −1` flips the Hodge star and exchanges `su(2)_L ↔ su(2)_R`.

So the L/R labels are fixed by an orientation — **but of `V_−`, an internal
DeWitt-module factor, not manifestly of spacetime.** The whole question is
whether that internal orientation is an independent bit or is the spacetime
orientation in disguise, and — decisively — whether the *composite* physical
statement survives the induced transformation.

## 2. Declared computations

`V = Sym²(T*X)` with the DeWitt metric `G(S,S') = tr(SS') − c (tr S)(tr S')`,
indices by `η = diag(+,−,−,−)`; `c` scanned, the committed regime being any
`c > 2/n = 1/2` (the trace direction turns negative). All exact/machine
precision; numpy only.

- **T1 — signature.** `G` on the 10-dim `Sym²` has signature `(6,4)`, and the
  negative eigenspace is `V_− = span{E_{01},E_{02},E_{03}} ⊕ {τ}` with `τ` the
  trace (metric) direction. Reported for a `c`-scan; the `(6,4)` regime must be
  exactly `c > 1/2`.
- **T2 — regression onto the committed `r`.** The induced action of the
  spacetime involution `T: e⁰↦−e⁰` on `V_−`, in the basis of T1, equals
  `diag(−1,−1,−1,+1)` — i.e. **script 138's committed `r`, re-derived from
  `Sym²` rather than posited**. Same for spatial parity `P`.
- **T3 — the orientation-transport identity (the positive half).** For every
  `Λ` in the split-preserving subgroup `O(1)×O(3)` (exhaustive over generators
  + 200 deterministic random `R ∈ O(3)` at both `s = ±1`):
  `det(Λ|_{V_−}) = det(Λ|_{T*X})` and `det(Λ|_{V_+}) = +1`, hence
  `det(Λ|_V) = det(Λ)`.
  ⟹ the internal `V_−` orientation is **not an independent bit**: it is the
  spacetime orientation.
- **T4 — the Clifford module.** Build `Cl(10)` (32×32), chirality
  `γ_11 = γ_1…γ_10`, Weyl blocks `S^± ` (16 each); `su(2)_L`, `su(2)_R` as the
  SD/ASD parts of `so(4)` on the `V_−` directions; verify the branching
  content of `S^+` by quadratic-Casimir eigenvalues: one 8-dim block with
  `su(2)_L`-spin ½ and `su(2)_R`-singlet, one 8-dim block with the reverse
  (= `thm:kps-carrier-branching-no-go`'s `(4,2,1) ⊕ (4bar,1,2)` at the level
  the L/R question needs).
- **T5 — THE DECISIVE TEST.** Lift the orientation-reversing `Λ` (both `T` and
  `P`) to `Cl(V)` and determine, by explicit computation, **both**:
  (a) does the lift exchange `S^+ ↔ S^−`?
  (b) does it exchange `su(2)_L ↔ su(2)_R`?
  Then evaluate the **composite physical pairing** — "the unbroken SU(2) (the
  one *not* carrying the Z₃ Wilson line) acts on the doublet inside the
  positive-chirality module" — and report whether it is **preserved** or
  **flipped**.
- **T6 — the second route (only if T5 gives "preserved").** Can the committed
  cap anti-self-duality (`W^+ = 0`, Kronheimer orientation,
  `rem:ale-orientation-anchors`) select which `su(2)` factor hosts the flat
  `Z₃` Wilson line? Test: the Wilson line is **flat**, `F = 0`; compute its
  SD and ASD projections. If both vanish identically the ASD condition is
  **vacuous** on it and cannot select.

## 3. Pre-registered kills

- **K1 (voids the run).** T1 or T2 fails: the `Sym²`/DeWitt reconstruction does
  not reproduce the committed `V_−` and `r`; nothing downstream is meaningful.
- **K2 (THE GOOD OUTCOME — A5 CLOSES).** T5 finds the composite pairing
  **flipped**: spacetime orientation reversal maps SM ↦ mirror, so fixing the
  orientation fixes the assignment. A5 merges into F2; the ledger drops by
  one; `cor:WL`/`cor:Wilson-unique` are vindicated and the ledger entry is
  corrected.
- **K3 (second route closes it).** T6 finds the ASD cap condition non-vacuous
  and selecting. A5 closes by a topological route independent of K2.
- **K4 (the correction outcome).** T5 preserved **and** T6 vacuous: the
  orientation does **not** fill A5; the entry stands, and
  `cor:WL`/`cor:Wilson-unique` **over-claim** and require a correction notice.

## 4. Declared exits

- **Exit 1 — A5 FILLED BY ORIENTATION** (K2). Ledger −1.
- **Exit 2 — A5 FILLED BY THE ASD CAP** (K3). Ledger −1, different route.
- **Exit 3 — A5 STANDS; TWO COROLLARIES OVER-CLAIM** (K4). No ledger change;
  a monolith correction is owed at `cor:WL` and `cor:Wilson-unique`; the
  ledger/corollary tension resolves **in favour of the ledger**.
- **Exit 4 — MACHINERY** (K1).

## 5. Predictions recorded in advance (numerology guard)

- **P1.** T1–T4 pass. In particular T2 reproduces `r = diag(−1,−1,−1,+1)`
  exactly: I derived it by hand from `Sym²(T*X)` before writing this
  registration — `E_{0i} ↦ −E_{0i}` (three sign flips) and `τ ↦ τ` — and it
  agrees with script 138's committed `r`. This is a genuine regression of the
  committed object onto an independent derivation, not a fit.
- **P2 — I predict K2 does NOT fire.** `det(Λ|_{V_+}) = det(Sym²R) =
  (det R)^{4} = +1` and `det(Λ|_{V_−}) = det Λ`, so an orientation-reversing
  `Λ` reverses the orientation of the **whole** of `V`, its Clifford lift is
  **odd**, and it therefore **swaps `S^+ ↔ S^−`** — at the same time as it
  swaps `su(2)_L ↔ su(2)_R`. **Both flip, so the composite is invariant** and
  orientation reversal maps SM ↦ SM. Under this reading the two vacua are
  separated not by the orientation but by *which duality type hosts the Z₃
  Wilson line*, which is a second, independent bit.
- **P3 — I predict T6 comes out vacuous**, for the same structural reason that
  defeated gate 532: the Wilson line is **flat**, so `F = 0` is
  simultaneously self-dual and anti-self-dual and the cap's `W^+ = 0` anchor
  places no condition on it. (Gate 532: on a flat connection the θ-term is a
  phase, not an energy. Same flatness, same failure mode.)
- **⟹ predicted Exit 3.** If P2/P3 hold, this gate produces a **correction to
  two committed corollaries** and confirms the repaired ledger was right to
  keep A5 open. That is a real outcome, not a null: it removes a uniqueness
  over-claim from the manuscript.

## 6. What this gate does NOT do

- It does not reopen `thm:LR-exact`, its corollary, or gate 532.
- It does not touch the strong-CP result: σ-parity forcing
  `θ_gauge = 0` uses only that σ is an involution exchanging the factors,
  which T1/T2 **re-derive**; nothing here weakens it.
- It does not claim no mechanism exists — only what the *committed* content
  does or does not supply, at census strength.
- It changes no prediction-ledger row (A5 is an input-ledger entry, not a
  prediction).

*(Everything above this line was written before the script was run.)*

---

## 7. Results (2026-08-10; script 543, final run 21/21 computed + 1 asserted)

**VERDICT: EXIT 3 — K4 FIRED. The spacetime orientation does NOT fill A5.
The ledger entry STANDS, and `cor:WL` and `cor:Wilson-unique` OVER-CLAIM.
Predictions P1, P2, P3 all held.**

### 7.1 The positive half — an input that is NOT independent (T1–T3)

Reconstructing `V = Sym²(T*X)` from scratch:

- **T1** signature `(7,3)` below `c = 1/4`, degenerate exactly at `c = 1/4`,
  `(6,4)` above — the committed regime. The threshold is `c > 1/4` in this
  script's convention, derived from the pure-trace norm `4 − 16c` (the
  registration quoted the textbook `c > 2/n = 1/2`, which belongs to a
  different normalization; **criterion repaired and disclosed**, content
  unchanged). `V_− = span{E₀₁,E₀₂,E₀₃} ⊕ {trace}` to 6.7e-16.
- **T2 — the committed `r`, re-derived rather than posited.** The
  cotangent-fibre time reversal `T: e⁰ ↦ −e⁰` induces on `V_−` **exactly**
  `r = diag(−1,−1,−1,+1)`, deviation **0.0** — i.e. script 138's committed
  matrix, obtained here from `Sym²` instead of assumed. Spatial parity `P`
  gives the same `r`; `det r = −1`. This is an independent regression of a
  load-bearing committed object, and it **strengthens the strong-CP chain's
  foundation** (σ's swap property no longer rests on a single script).
- **T3 — the orientation transport identity.** Over 400 deterministic cases
  in `O(1)×O(3)` (both orientation classes present, 200/400):
  `det(Λ|V_−) = det(Λ)` (4.4e-16) and `det(Λ|V_+) = +1` always (4.4e-15) —
  `V_+` is **orientation-blind** — hence `det(Λ|V) = det(Λ)`.
  ⟹ **the internal orientation of the DeWitt module is not an independent
  bit: it IS the spacetime orientation.** A hidden extra input is foreclosed.

### 7.2 The decisive half — why that is nevertheless not enough (T4–T5)

- **T4** `Cl(10)`, `S^±` 16+16, `su(2)_L/su(2)_R` = SD/ASD parts of `so(4)`
  closing and commuting; `S^+` splits **8+8** with **complementary** supports
  (Casimir values `{0,3}` — the hardcoded `3/4` of run 1 was wrong for this
  generator normalization; **criterion repaired to a normalization-free,
  strictly stronger form**), reproducing the committed
  `(4,2,1) ⊕ (4bar,1,2)` content at the level the L/R question needs.
- **T5a** the lift of the orientation-reversing map **anticommutes** with
  `γ₁₁` (dev 0.0) ⟹ it **exchanges `S^+ ↔ S^−`**.
- **T5b** the *same* lift maps `su(2)_L → su(2)_R` and back (4.4e-16) and
  does **not** preserve `su(2)_L` (residual 1.0).
- **T5c — THE RESULT.** The equivariant transport test:
  `LIFT(su(2)_L-doublet block of S^+)` equals the `su(2)_R`-doublet block of
  `S^−`, **projector deviation exactly 0.0**. Chirality and the L/R label
  flip **together**, so the composite physical pairing — "the unbroken SU(2)
  acts as a doublet on the positive-chirality module" — is **INVARIANT**.
  ⟹ **spacetime orientation reversal maps SM ↦ SM, not SM ↦ mirror.**
  Fixing the orientation therefore selects nothing.

  (Run 1's version of this test compared hardcoded-`3/4` counts that were
  `(0,0)` on both sides — **vacuous, it would have "passed" regardless**. The
  repaired test is normalization-free and can genuinely fail. Disclosed.)

### 7.3 The second route also fails, for gate 532's reason (T6)

The `Z₃` Wilson line is **flat**: for both placements of the order-3 holonomy
the curvature vanishes, so its self-dual and anti-self-dual projections
**both vanish identically** (0.0). The cap's `W^+ = 0` anchor
(`rem:ale-orientation-anchors`, Kronheimer) constrains the **metric**
curvature, not a flat gauge holonomy, and is therefore **vacuous** here.
**This is the same flatness that defeated gate 532** — there, `F = 0` made
the relative θ-term a phase rather than an energy; here it makes the duality
anchor empty. One structural fact has now closed both candidate mechanisms.

### 7.4 What this changes

1. **`cor:WL` and `cor:Wilson-unique` over-claim and need a correction
   notice.** Both state that which `SU(2)` is the weak interaction "is fixed
   by the spacetime orientation" — `cor:Wilson-unique` calls that ambiguity
   "fixed … by the chirality convention on spinors" and uses it to assert
   Wilson-line **uniqueness**. T5 shows the chirality convention flips in
   lockstep with the L/R labels, so it fixes nothing. The uniqueness claim
   must be restated as "unique up to the L↔R bit, which remains a declared
   input". **The ledger/corollary tension is resolved in favour of the
   ledger**, and gate 522's CTRL-3 is vindicated: refusing to merge A5 into
   F2 without a certificate was correct.
2. **A5 is sharpened.** The residual bit is not "which orientation" but
   **which duality type (SD or ASD) hosts the `Z₃` Wilson line** — a cleaner
   and more attackable statement than "which SU(2) is the weak force".
3. **`rem:LR-resolution` Candidate 1 is now CLOSED**, alongside Candidate 2
   (gate 532). Both named candidates in the committed record have been tested
   and neither fills A5. Any future closure needs a mechanism outside both.
4. **No ledger change; no prediction row touched; `thm:LR-exact`, its
   corollary, gate 532 and the strong-CP result are all untouched** (the
   last is corroborated — see T2).

### 7.5 Scope, stated

The Clifford module was built as complex `Cl(10)`; the `(4,2,1)` vs
`(4bar,1,2)` distinction proper (the `su(4)` complex structure) was **not**
verified — only the `su(2)` doublet/singlet content and complementarity,
which is what the L/R question turns on. A signature-faithful `so(6,4)` real
form would be needed for the conjugation-level statement, and is not required
here. Three run-1 instrument/criterion defects are disclosed above; **in every
case the repair made the test stricter, and none touched K2/K3.**

Next free script: 544.
