# Is discriminant-group cyclicity independently motivated? (v94)
## REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 548 — 2026-08-10**
**Certificate:** `scripts/548_cyclicity_motivation.py`
**Consumes:** **sc.221** (the internal admissibility selector — PART A's
definability criterion, PART B's `v+c` character confinement, PART C's
deck-pump rigidity), gate 546 (the cyclicity residue and the `n_char`
scope finding), gate 545, gate 520, sc.230, the I3 bridge (sc.153–155).

## 0. The question

Gate 546 found that `disc(E₆) ≅ Z₃` is **cyclic** while the disconnected
competitor's `disc(A₂+A₂) ≅ Z₃×Z₃` is **not**, and that **no committed
selector tests cyclicity** — the parity selector tests only `|disc|` odd, and
both pass. It named the successor:

> Is "the discriminant group is cyclic" **independently motivated**, or is it
> merely a **restatement** of premise (b)?

This matters because a cyclicity requirement that is independently forced
would *replace* premise (b) and remove an input. One that is not would leave
premise (b) where it is.

## 1. What sc.221 actually requires (read, not assumed)

sc.221 PART A's certificate is **not** "odd" as a primitive. Its stated
mechanism is:

> the structural definability certificate exists **iff every non-trivial
> Wilson/deck character is COMPLEX** — a real non-trivial character is its own
> conjugate, the conjugate-sector pairing that cancels spectral flow is then
> unavailable, and a real sector of odd multiplicity with sector-preserving
> anticommuting `C² = +1` conjugation is permanently pinned.

For a finite abelian group, "every non-trivial character is complex" ⟺ no
character of order 2 ⟺ **odd order**. So the criterion is a statement about
**reality of characters**, and `|Γ^ab|` odd is its corollary — which is why
this gate must test the criterion in its own terms, not through the corollary.

## 2. Frozen tests

- **T1 — does sc.221's criterion reach the competitor?** Enumerate all
  characters of `Z₃×Z₃` and test which are real (self-conjugate). **Declared
  expectation:** none of the 8 non-trivial characters is real, so the
  competitor **PASSES** sc.221's certificate ⟹ the admissibility selector
  does **not** deliver cyclicity.
- **T2 — the connected theorem.** Over the complete ADE list of finite
  `Γ ⊂ SU(2)`, test whether `|Γ^ab|` odd ⟹ `Γ^ab` cyclic. **Declared
  expectation: TRUE**, because the only non-cyclic abelianisation is
  `Z₂×Z₂` (from `D_even`) and it has even order. If so, **on connected caps
  cyclicity is already implied by parity and adds nothing.**
- **T3 — the logical placement.** Combine T1 and T2: cyclicity is strictly
  stronger than parity **only** on disconnected configurations — i.e. exactly
  where premise (b) already acts. Determine whether, given the other committed
  conditions, cyclicity and premise (b) are equivalent in force.
- **T4 — the COST accounting (what dropping premise (b) would actually
  cost).** For the competitor, count the additional discrete data the
  connected case does not need:
  (a) **I3 bridge**: the deck `Z₃` is identified with the colour-centre `Z₃`.
      Count the subgroups of order 3 in `Z₃×Z₃` — each is a candidate
      identification, and the bridge supplies no canonical one.
  (b) **`v+c` character confinement** (sc.221 PART B, a *theorem* on
      `S³/T*`: deck shift and gauge-centre shift are the same operation, the
      nine `(v,c)` towers collapsing to three): count the surjections
      `Z₃×Z₃ → Z₃` needed to state the fusion at all, and whether any is
      canonical.
  (c) **`n_char`** — already shown ill-posed for a disconnected cap (g.546).
- **T5 — CONTROL.** The survivor must need none of these: deck `= Z₃`
  exactly, exactly one subgroup of order 3 (itself), the fusion canonical.
  **If the control fails, the cost accounting is measuring an artifact.**

## 3. Pre-registered kills

- **K1 (voids the run).** T2 fails, or T5 fails.
- **K2 (THE PRIZE).** T1 shows the competitor **fails** sc.221's criterion ⟹
  cyclicity *is* independently motivated by a committed condition ⟹ premise
  (b) is replaceable and an input can be removed.
- **K3 (restatement).** T1 shows the competitor passes and T4 finds **no**
  additional cost ⟹ cyclicity is a pure restatement with nothing gained.
- **K4 (restatement with a price).** T1 shows the competitor passes but T4
  finds named additional inputs ⟹ premise (b) is a **bookkeeping economy**,
  not a hidden assumption: dropping it does not open a rival configuration for
  free, it relocates the cost.

## 4. Declared exits

- **Exit 1 — INDEPENDENTLY MOTIVATED** (K2). Premise (b) replaceable.
- **Exit 2 — PURE RESTATEMENT** (K3). No gain; record and close.
- **Exit 3 — RESTATEMENT WITH A PRICE** (K4). Cyclicity is not forced, but
  the competitor costs *N* named additional inputs, quantified.
- **Exit 4 — MACHINERY** (K1).

## 5. Predictions

- **P1.** T1: all 8 non-trivial characters of `Z₃×Z₃` are complex ⟹ **the
  competitor PASSES sc.221** ⟹ K2 does **not** fire. This is worth recording
  precisely because one might have hoped the admissibility selector excluded
  it; it does not.
- **P2.** T2 holds: odd ⟹ cyclic for every finite `Γ ⊂ SU(2)`.
- **P3.** T4(a): `Z₃×Z₃` has **4** subgroups of order 3 ⟹ the I3 identification
  costs a 1-of-4 discrete choice. T4(b): 8 non-trivial homomorphisms
  `Z₃×Z₃ → Z₃`, none canonical.
- **P4. → Exit 3.** Cyclicity is not independently forced; premise (b) is an
  economy whose removal relocates cost rather than saving it.

## 6. What this gate does NOT do

- It does not re-open I3, sc.155, or the enhancement-dictionary face.
- It does not claim the competitor is excluded — only what it would cost.
- It does not weaken sc.221's selector; it delimits its reach.

*(Everything above this line was written before the script was run.)*

---

## 7. Results (2026-08-10; script 548, **10/10 computed + 2 asserted, first run**)

**VERDICT: EXIT 3 — RESTATEMENT WITH A PRICE (K4). Cyclicity is NOT
independently motivated; but dropping premise (b) relocates cost rather than
saving it.** All four predictions held.

### 7.1 sc.221's selector is blind to cyclicity (K2 did not fire)

Tested in the criterion's own terms — reality of characters, not the "odd"
corollary:

| group | characters | non-trivial | **real** non-trivial |
|---|---|---|---|
| survivor `Z₃` | 3 | 2 | **0** |
| competitor `Z₃×Z₃` | 9 | 8 | **0** |

`Z₃×Z₃` has odd order, so no character has order 2 and **all eight
non-trivial characters are complex**. The competitor therefore **passes**
sc.221's definability certificate outright. This is worth stating plainly
because one might reasonably have hoped the admissibility selector excluded
it: **it does not.** Cyclicity is not forced by any committed condition.

### 7.2 The connected theorem — cyclicity is free where it doesn't matter

> **For every finite `Γ ⊂ SU(2)`, `|Γ^ab|` odd ⟹ `Γ^ab` cyclic.**

Verified with no counterexample over the complete ADE list. The only
non-cyclic abelianisations are `Z₂×Z₂` (from `D₄, D₆, D₈, D₁₀, D₁₂`), and
every one is **even**-order, so the committed parity selector kills them
independently. **On connected caps, cyclicity is already implied by parity and
adds nothing.**

Combining with §7.1: cyclicity is strictly stronger than parity **only on
disconnected configurations** — precisely where premise (b) already acts.
Given the other committed conditions, **the two are equivalent in force**.
There is no cheaper reformulation to be had.

### 7.3 The price of dropping premise (b)

The competitor is not free. It costs **three** named additional inputs that
the survivor does not need:

1. **I3 bridge — a 1-of-4 choice.** `Z₃×Z₃` has **4** subgroups of order 3.
   Identifying "the" deck `Z₃` with the colour centre requires selecting one,
   and the bridge supplies no canonical choice.
2. **`v+c` fusion — a 1-of-8 choice.** There are **8** non-trivial
   homomorphisms `Z₃×Z₃ → Z₃`, none canonical. sc.221 PART B's confinement
   result — that deck shift and gauge-centre shift are the *same* operation on
   the boundary spectrum, a **theorem** on `S³/T*` — **cannot even be stated**
   for the competitor without first making that choice.
3. **`n_char` is ill-posed** for a disconnected cap (gate 546).

**CONTROL (T5) passed:** the survivor needs none of these — deck `= Z₃`
exactly, exactly one subgroup of order 3 (itself), and the fusion is the
identity map, hence canonical. So the cost accounting is measuring a real
asymmetry, not an artifact of how the competitor was set up.

### 7.4 What this settles

**Premise (b) is a bookkeeping economy, not a hidden assumption.** Removing it
does not open a rival configuration for free; it relocates the cost into at
least three further discrete choices, two of which would break committed
results (the I3 identification and sc.221's fusion theorem) rather than merely
add parameters.

Together with gates 545 and 546 the premise-(b) picture is now complete:

- **545** — no additive invariant can see connectedness; the two
  configurations are exactly degenerate; minimality *and* action both cut the
  wrong way.
- **546** — the competitor has no determined generation count; premise (b)'s
  load is well-formedness, not selection between 3 and 9.
- **548** — cyclicity, the one untested structural difference, is not
  independently forced, and the competitor would cost three further inputs.

**Both of gate 546's named successors are now closed.**

### 7.5 Scope

This gate delimits sc.221's reach; it does not weaken it. It does not re-open
I3, sc.155, or the enhancement-dictionary face, and it does not claim the
competitor is excluded — only what admitting it would cost.

Next free script: 549.
