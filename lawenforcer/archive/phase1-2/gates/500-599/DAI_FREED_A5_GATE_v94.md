# The 5d Dai–Freed route to A5 (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 553 — 2026-08-10**
**Certificate:** `scripts/553_dai_freed_a5.py`
**Consumes:** **gate 523** (which named this as successor 2 and imposed the K5
scope guard), **gate 544** (the reality no-go, and the fact that the L↔R swap
acts on the committed content as `n₁ ↔ n₂`), gate 543, gate 532,
`thm:LR-exact`, `rem:LR-resolution`.

## 0. Why this gate exists

Gate 523 closed the 3d boundary η-ledger against A5 and recorded exactly two
untested objects. `Im χ₁₆` was successor 1; it was executed (gates 524–526)
and closed as phase-only (gate 532). **Successor 2 — the 5d Dai–Freed anomaly
proper, `Ω^spin_5(BZ₃)` — has never been run**, and gate 544 left it as the
one genuinely live route to A5, explicitly outside its own theorem's scope.

Gate 523's **K5 guard**, carried here verbatim and unweakened:

> No bordism group may be **imported or asserted**. If a positive forcing
> claim would require one, it must be **exhibited and verified**.

## 1. Declared question

> Does the 5d Dai–Freed anomaly distinguish the Standard Model vacuum from its
> parity conjugate?

## 2. Frozen computations

- **T1 — EXHIBIT the group.** Build the Atiyah–Hirzebruch spectral sequence
  `E²_{s,t} = H_s(BZ₃; Ω^spin_t) ⟹ Ω^spin_{s+t}(BZ₃)` from scratch:
  compute `H_s(BZ₃; Z)` and `H_s(BZ₃; Z/2)` by Smith normal form on the
  standard periodic free resolution of `Z` over `Z[Z₃]`, and combine with
  `Ω^spin_t = (Z, Z/2, Z/2, 0, Z, 0)` for `t = 0…5`.
  **Declared expectation:** because `3` is odd, `H_s(BZ₃; Z/2) = 0` for
  `s > 0`, killing every `Ω^spin_{1,2}` row; in total degree 5 only `(5,0)`
  and `(1,4)` survive, each `Z/3`, so the reduced group has **order 9**.
  Differentials in and out of both must be checked to vanish for degree
  reasons.
  **Honest limit, declared now:** the AHSS determines the group only **up to
  extension** (`Z/9` versus `Z/3 ⊕ Z/3`). This gate does **not** resolve the
  extension, and §3's argument must not depend on it.
- **T2 — the swap is an automorphism.** Gate 544 established that the L↔R
  swap acts on the committed `Z₃` charge content as `n₁ ↔ n₂`, i.e. as
  complex conjugation of the deck character, i.e. as the non-trivial element
  of `Aut(Z₃)`. Certify that this induces a **group automorphism** `φ` of the
  bordism group (functoriality of `Ω^spin_*(B−)` under `BZ₃ → BZ₃`).
- **T3 — THE DECISIVE STEP.** The Dai–Freed consistency requirement is the
  **vanishing** of the anomaly class. For **any** group automorphism `φ` and
  any element `α`, `φ(0) = 0`, hence
  `α = 0 ⟺ φ(α) = 0`.
  So if the SM configuration carries class `α` and the mirror carries `φ(α)`,
  **either both are anomaly-free or both are anomalous** — the condition
  cannot separate them. Certify this on the exhibited group by exhaustive
  enumeration over both candidate extensions and both automorphisms.
- **T4 — SHARPNESS CONTROL (mandatory).** The argument must not be a
  tautology. Exhibit that a **non-vanishing-type** condition — `α = β` for a
  fixed `β` with `φ(β) ≠ β` — **does** separate the two configurations. If no
  such `β` exists in the group the test has no content and the result must be
  reported as vacuous.

## 3. Pre-registered kills

- **K1 (voids the run).** T1's homology regressions fail
  (`H_s(BZ₃;Z) = Z/3` for `s` odd, `0` for `s` even `> 0`;
  `H_s(BZ₃;Z/2) = 0` for `s > 0`).
- **K2 (THE PRIZE — A5 FORCED).** The anomaly condition distinguishes the two
  configurations ⟹ one vacuum is inconsistent, A5 becomes **derived**, and the
  last input of the discrete sector closes.
- **K3 (BLIND).** T3 holds ⟹ the 5d anomaly is blind to A5 for the same
  structural reason gate 544 found in 3d, and **the last named route closes**.
- **K4 (scope guard, from 523 verbatim).** No claim may rest on an
  unexhibited group; and no claim may rest on the extension, which this gate
  does not resolve.

## 4. Declared exits

- **Exit 1 — A5 FORCED** (K2).
- **Exit 2 — THE ANOMALY IS BLIND** (K3). A5's irreducibility extends from
  character-scalar boundary invariants (gate 544) to the 5d Dai–Freed anomaly,
  closing the final named route; A5 becomes irreducible against **every** route
  the corpus has named.
- **Exit 3 — VACUOUS** (T4 fails).
- **Exit 4 — MACHINERY** (K1).

## 5. Predictions

- **P1.** T1 gives order 9 with `E²` concentrated at `(5,0)` and `(1,4)`.
- **P2. K3 fires and the answer is Exit 2.** The reason is embarrassingly
  general: a *vanishing* condition is invariant under every automorphism, and
  gate 544 already showed the swap acts as one. **I record that I expected this
  before computing, and that it makes the group computation a non-vacuity
  check rather than the substance of the argument.**
- **P3.** T4 passes — the group has order 9, so elements `β` with
  `φ(β) ≠ β` exist and a non-vanishing condition would separate. The blindness
  is therefore a property of the *vanishing form* of the Dai–Freed condition,
  not of the group being too small.

## 6. What this gate does NOT do

- It does not resolve the extension `Z/9` vs `Z/3⊕Z/3`.
- It does not compute the actual anomaly class of the committed configuration
  — it shows that no such computation could separate the two vacua under a
  vanishing condition.
- It does not touch `thm:LR-exact`, gate 532, or gate 544's theorem.

*(Everything above this line was written before the script was run.)*

---

## 7. Results (2026-08-10; script 553, **8/8 computed + 1 asserted**)

**VERDICT: EXIT 2 — THE 5d DAI–FREED ANOMALY IS BLIND TO A5 (K3). The last
named route is closed.** All three predictions held.

### 7.1 The group, exhibited (K5 satisfied)

Built from scratch, nothing imported:

- `H_s(BZ₃; Z) = Z/3` for `s` odd, `0` for `s` even `> 0` (periodic
  resolution; SNF of the boundary map gives `[3]`);
- **`H_s(BZ₃; Z/2) = 0` for every `s > 0`** — `gcd(3,2) = 1`. *This is where
  "p odd" does its work*: the entire `Ω^spin_{1,2} = Z/2` column dies.
- `E²` in total degree 5 (reduced): non-zero **only** at `(5,0)` and `(1,4)`,
  each `Z/3`.
- Every differential into or out of both survivors lands in a zero group —
  `(5,0)` has targets `(3,1), (2,2), (1,3)`, all zero; `(1,4)` has sources
  `(3,3), (4,2), (5,1), (6,0)`, all zero.

⟹ **reduced `Ω^spin_5(BZ₃)` has order 9, with associated graded `Z/3 ⊕ Z/3`.**

**Declared limit, honoured:** the AHSS leaves the extension (`Z/9` vs
`Z/3⊕Z/3`) unresolved. §7.2 is verified on **both** candidates, so no claim
rests on it.

### 7.2 The argument, and why it is general

Gate 544 established that the L↔R swap acts on the committed content as
`n₁ ↔ n₂` — conjugation of the deck character, i.e. the non-trivial element of
`Aut(Z₃)`. By functoriality of `Ω^spin_*(B−)` that induces a **group
automorphism** `φ` of the bordism group.

The Dai–Freed consistency requirement is the **vanishing** of the anomaly
class. For any group automorphism, `φ(0) = 0`, hence

> `α = 0 ⟺ φ(α) = 0`.

Verified **exhaustively** over both candidate extensions and all their
automorphisms (6 on `Z/9`, 48 on `Z₃×Z₃`): no automorphism sends a zero class
to a non-zero one or vice versa. **So either both vacua are anomaly-free or
both are anomalous. The anomaly cannot select.**

### 7.3 Sharpness (T4) — this is not a tautology

Both candidate groups contain elements **moved** by some automorphism. So a
**non-vanishing-type** condition — `α = β` with `φ(β) ≠ β` — *would* separate
the two configurations. **The blindness is a property of the VANISHING FORM of
the Dai–Freed condition, not of the group being too small.** Had the physics
demanded a non-zero target class, this route would have worked.

### 7.4 What this completes

A5 was certified irreducible by gate 544 against **character-scalar boundary
invariants**, with `Ω^spin_5(BZ₃)` explicitly excluded from that theorem's
scope and named as the one live route. It is now closed, and closed for the
**same structural reason**: the swap acts as a relabeling automorphism, and
every consistency condition the framework can impose — reality of an
invariant, or vanishing of a class — is automorphism-invariant.

> **A5 is irreducible against every route the corpus has named.** Candidate 1
> (orientation, gate 543), Candidate 2 (`Im χ₁₆` / relative θ-term, gates
> 523/532), the whole family of real trace-determined boundary invariants
> (gate 544), and now the 5d Dai–Freed anomaly (this gate).

A closure would need an object that is conjugation-**odd**, **energy-valued**,
*and* enters through a condition that is **not** of vanishing type. No such
object exists in the committed content, and none is suggested by it.

### 7.5 Scope, stated

This gate does not resolve the extension; does not compute the actual anomaly
class of the committed configuration (it shows no such computation could
separate the vacua under a vanishing condition); and does not touch
`thm:LR-exact`, gate 532, or gate 544's theorem.

Next free script: 554.
