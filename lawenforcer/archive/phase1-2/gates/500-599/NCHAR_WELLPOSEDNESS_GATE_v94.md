# Is `n_char = disc(cap)` well posed for a disconnected cap? (v94)
## REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 546 — 2026-08-10**
**Certificate:** `scripts/546_nchar_wellposedness.py`
**Consumes:** sc.230 PART D (T31–T33, the derivation of `n_char = 3`), sc.221
(the admissibility selector, survivors `{Z_odd, T*}`), gate 520 (the "sole
barrier between three and nine" headline), gate 536, **gate 545** (the
additivity theorem and the T6 residue this gate executes).

## 0. The question, and why it can only reduce exposure or leave things as they are

Gate 545's T6 observed that a two-component link has no single `π₁`, and that
a diagonal `Z₃` supplies 3 characters where `n_char = disc(cap)` would demand
9 — but it declined to claim anything, because settling it requires auditing
the committed derivation. This gate performs that audit.

**sc.230 PART D states the chain explicitly** (T31–T33):

> `cap = E₆ ⟹ disc = 3 ⟹ **deck = Z₃ = Ab(T*)** (McKay, sc.221) ⟹ boundary
> `S³/T*` ⟹ sector family ⟹ `n_char = 3 = disc(E₆)`

T32 is the load-bearing identity: "*cap discriminant = deck order*". So
`n_char` counts **characters of the deck group**, and its equality with
`disc(cap)` is a McKay coincidence **for a single `Γ`**. The question is
whether that identity survives when the cap has two blocks.

Note the asymmetry of possible outcomes: this gate cannot *increase* the
framework's exposure. Either the competitor's count is determined (and gate
520 stands, or needs a numerical correction), or it is not determined (and
premise (b)'s load shrinks from "sole barrier between 3 and 9" to a
well-formedness condition).

## 1. Declared question

> Does the committed derivation `n_char = disc(cap)` determine a generation
> count for a **disconnected** cap — and if not, what is premise (b)
> actually holding back?

## 2. Frozen computations

- **T1 — McKay regression.** For every ADE root lattice of rank ≤ 8, compute
  the discriminant **group** (not just its order) by Smith normal form of the
  Cartan matrix. Compare with the abelianisations of the corresponding binary
  polyhedral groups under McKay (`A_n ↔ Z_{n+1}`, `D_n ↔ Z₄` (n odd) or
  `Z₂×Z₂` (n even), `E₆ ↔ Z₃`, `E₇ ↔ Z₂`, `E₈ ↔ 1`), the latter cited
  `[ASSERT]` to the McKay correspondence.
- **T2 — THE SHARP FACT.** Enumerate the discriminant groups realisable by a
  **single** ADE cap of rank ≤ 8 and determine whether `Z₃×Z₃` is among them.
  **Declared expectation:** it is **not** — the only non-cyclic discriminant
  groups arising from a single ADE block are `Z₂×Z₂` (from `D_even`). If so,
  the competitor's discriminant group **is not the deck group of any single
  bubble**, and its 9 "characters" cannot be the character family of any one
  deck group.
- **T3 — the two readings, and whether they agree.** For the competitor,
  compute the count under the two defensible readings:
  (a) **multiplicative/lattice:** `|disc(A₂⊕A₂)| = |Z₃×Z₃| = 9`;
  (b) **additive/index:** the index localises at singular points and gate
  545 certified that every invariant in this package is additive over
  disjoint union, giving `3 + 3 = 6`.
  If (a) ≠ (b), the committed chain adjudicates neither and the count is
  **not determined**.
- **T4 — deck coherence regression** (from 545 T6): order 3 admits no
  non-trivial permutation of two components; the competitor has no single
  `π₁`.
- **T5 — NON-VACUITY CONTROL (mandatory, and the guard against motivated
  reasoning).** The **survivor's** chain must remain fully intact: `E₆` is a
  single block, `Γ = T*` is a single group, `Ab(T*) = Z₃`, `disc(E₆) = Z₃`,
  and `n_char = 3` is derived exactly as sc.230 PART D has it. **If this
  control fails, the audit has proved too much and the run is void.**
- **T6 — successor (ii), cyclicity.** Check that every sc.221 survivor
  (`Z_odd`, `T*`) has **cyclic** abelianisation, and that every single ADE
  cap with **odd** discriminant has cyclic discriminant group. Report whether
  "discriminant group is cyclic" is (a) automatically satisfied by all
  connected parity-surviving candidates and (b) violated by the competitor.

## 3. Pre-registered kills

- **K1 (voids the run).** T1 fails, or **T5 fails** — if the argument
  dissolves the survivor's count too, it is wrong and nothing may be
  reported.
- **K2 (520 stands).** The two readings **agree** on a single value for the
  competitor ⟹ the count is determined and gate 520's headline is correct as
  written.
- **K3 (numerical correction).** The readings agree on a value **other than
  9** ⟹ 520's "three and nine" needs its number corrected.
- **K4 (dissolution).** The readings **disagree**, or `Z₃×Z₃` is unrealisable
  as a single deck group ⟹ the committed chain determines no count for a
  disconnected cap.

## 4. Declared exits

- **Exit 1 — NOT DETERMINED** (K4). Premise (b)'s load is **well-formedness**,
  not selection between 3 and 9. Gate 520's headline is restated; the
  framework's exposure **decreases**.
- **Exit 2 — DETERMINED, = 9** (K2). Gate 520 stands verbatim.
- **Exit 3 — DETERMINED, ≠ 9** (K3). 520 corrected numerically.
- **Exit 4 — MACHINERY / PROVED TOO MUCH** (K1).

## 5. Predictions

- **P1.** T1 regression holds; the lattice and McKay sides agree throughout.
- **P2.** T2: `Z₃×Z₃` is **not** realisable by a single ADE cap of rank ≤ 8;
  the only non-cyclic case is `Z₂×Z₂` from `D_even`.
- **P3.** T3: the readings **disagree** (9 vs 6). → **Exit 1.**
- **P4.** T5 passes — the survivor's derivation is untouched.
- **P5.** T6: all admissible connected candidates have cyclic discriminant
  groups, and the competitor is the only non-cyclic survivor of parity.

## 6. What this gate does NOT do

- It does not re-derive the index theorem or recompute `n_char` from a
  spectral calculation; it audits the **committed chain's scope**.
- It does not claim the competitor is *excluded* — only that the committed
  derivation assigns it no count.
- It does not touch premise (b)'s status as an input, nor any prediction row.

*(Everything above this line was written before the script was run.)*

---

## 7. Results (2026-08-10; script 546, **11/11 computed + 2 asserted, first run**)

**VERDICT: EXIT 1 — NOT DETERMINED (K4). The committed chain assigns the
disconnected cap no generation count. Premise (b)'s load is
WELL-FORMEDNESS, not selection between three and nine.** All five
predictions held. **The anti-motivated-reasoning control T5 passed.**

### 7.1 The sharp fact

Discriminant groups of all 16 ADE types of rank ≤ 8, by Smith normal form,
agree with the McKay abelianisations with **zero mismatches**. Among them:

> **`Z₃×Z₃` is the discriminant group of NO single ADE cap.** The only
> non-cyclic case arising from a single block is `Z₂×Z₂`, from `D₄`, `D₆`,
> `D₈`.

So the competitor's nine "characters" **cannot be the character family of any
one deck group**. They are the product of two independent deck groups, one per
bubble.

### 7.2 Why that breaks the derivation

sc.230 PART D derives the count *through the deck group*, not through the
lattice:

> `n_char = |deck| = |Ab(Γ)| = |disc(cap)|`

with T32 carrying the load ("cap discriminant = deck order") and the middle
equality being McKay **for a single `Γ`**. A two-block cap has two deck
groups and no single one (T4, regressing 545's T6: a group of order 3 admits
no non-trivial permutation of two components). The chain's premise is absent.

Accordingly the two defensible readings **disagree**:

| reading | value |
|---|---|
| multiplicative / lattice: `|disc(A₂⊕A₂)| = |Z₃×Z₃|` | **9** |
| additive / index: one bubble each, and gate 545 certified this whole package is additive over disjoint union | **6** |

**The committed derivation adjudicates neither.** It does not assign the
disconnected configuration a count at all.

### 7.3 The control that makes this honest

**T5 passed:** `E₆` is a single block with cyclic discriminant `Z₃` of order 3
matching `Ab(T*)`, so `n_char = 3` is derived exactly as sc.230 PART D has it.
**The audit does not prove too much** — it removes a count from the
disconnected competitor without touching the survivor's. This control was
registered specifically because the desired conclusion was the
exposure-reducing one, and it was the run's main way to fail.

### 7.4 What this changes, stated conservatively

**Gate 520's headline — "premise (b) is the sole barrier between three and
nine generations" — is CORRECTED.** The competitor was never shown to yield
nine; that number is `|disc|` read as a count, outside the derivation that
licenses reading `|disc|` as a count.

Note that **sc.230 itself never made the claim**: its T21 kills the
`E₆`-total by K4 (connectedness) and asserts nothing about its generation
number. The correction is to gate 520's framing, not to the older scan.

What premise (b) actually holds back is now: **a configuration for which the
framework's central construction — one deck group, one Wilson line, one
holonomy sector — is not defined.** That is a *well-formedness* condition of
the kind a theory legitimately carries, not a physical selection between two
competing predictions.

**Honest limits.** (i) The competitor still does not yield three, so premise
(b) still excludes something — what changed is *what*. (ii) This gate audits
the committed chain's **scope**; it does not re-derive the index theorem for a
disconnected cap, so it cannot say the disconnected count is *nothing* rather
than *something not yet computed*. (iii) The framework's exposure decreases,
but premise (b) remains an input.

### 7.5 Successor (ii): cyclicity — executed

Every single ADE cap with **odd** discriminant has a **cyclic** discriminant
group (`A₂, A₄, A₆, A₈, E₆`); the non-cyclic `Z₂×Z₂` cases are even-order and
die on the committed parity selector regardless. So:

> "The discriminant group is cyclic" is satisfied **automatically** by every
> connected parity-surviving candidate and **violated** by the competitor.

`[ASSERT]` sc.221's admissibility survivors `{Z_odd, T*}` likewise have cyclic
abelianisations. **Whether cyclicity is independently motivated or merely a
restatement of premise (b) is NOT settled here** — but it is a strictly
sharper way to state the premise, and it is no stronger on the survivors.

### 7.6 Propagation

**No monolith edit is required: the 3-vs-9 claim appears nowhere in the
451-page manuscript** (grep for "nine generation", "three and nine",
"ambiguous between" returns empty). The correction is confined to the audit
trail — gate 520's document and the project memory. A postscript has been
added to `PREMISE_B_DEFINITION_GATE`-side documentation accordingly.

Next free script: 547.
