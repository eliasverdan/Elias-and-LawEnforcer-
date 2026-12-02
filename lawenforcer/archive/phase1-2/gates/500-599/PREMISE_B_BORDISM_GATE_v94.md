# The premise-(b) bordism attack (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 545 — 2026-08-10**
**Certificate:** `scripts/545_premise_b_bordism.py`
**Consumes:** sc.230 (the discrete-sector scan: PART A transparency
universality, PART C kill provenance, K4 = premise (b)), gate 520 (premise (b)
= the sole barrier between 3 and 9 generations; K7 minimality cuts backwards),
gate 536 (Nikulin glue PASSES for A₂+A₂; single-block ≡ connectedness),
sc.221 (the internal admissibility selector, survivors `{Z_odd, T*}`),
gates 434/437/447 (the decorated bordism invariant and the cap-flux locus),
gate 523 (K5 scope guard on bordism groups), gate 544 (the family-no-go
method), `rem:ale-orientation-anchors` (the ADE curvature-energy values).

## 0. What is already closed, and what this gate may therefore not re-run

**sc.230 PART A already killed the obvious attack.** The APS-transparency
identity `v_k²/2 − ρ_k/2 = 0` is the *boundary-defect = discriminant-form*
identity and holds **for every ADE cap**, by the closed form
`η(χ_k) = (p²−1)/(6p) − k(p−k)/p` on `L(p,1)`. 230 records it as an "honest
negative": it "certifies architecture-wide consistency and selects nothing."
**This gate must not re-derive transparency as a candidate discriminator.**
It is reproduced below only as a regression and as a *non*-discriminator.

**The competitor and the survivor** (sc.230 PART C, gate 520):

| config | ambient `G` | cap | disc | link | `n_char` |
|---|---|---|---|---|---|
| survivor | `E₈` | `E₆` | 3 | `S³/T*` (connected) | 3 |
| competitor | `E₆` | `A₂+A₂` | 9 | `L(3,1) ⊔ L(3,1)` | 9 |

The competitor passes Kronheimer ADE-ness, Nikulin glue (g.536), and internal
parity (9 is odd). It dies **only** by K4 = connectedness = premise (b).

## 1. Declared question

> Can any obstruction the committed package can build exclude the
> **disconnected** competitor — and if not, is that a failure of search or a
> theorem about the whole class of available invariants?

## 2. Frozen computations

- **T1 — regressions.** Reproduce from bare data: `disc(E₆) = 3`,
  `disc(A₂⊕A₂) = 9`; the lens closed form `η(χ_k) = (p²−1)/(6p) − k(p−k)/p`
  giving `ρ₁(L(3,1)) = −2/3`; the committed `ρ(S³/T*) = −4/3`; sc.230's kill
  provenance (A/D by K1, `E₇` by parity alone, `E₆`-total by K4 alone).
- **T2 — THE ADDITIVITY THEOREM (the gate's core).** Certify that every
  invariant in the committed boundary package is **additive over disjoint
  union**: `η`, `ρ`, the transparency combination, Ray–Singer torsion
  (log-additive), the ADE curvature energy, and any bordism class. Then prove
  the consequence: an additive invariant evaluated on `M₁ ⊔ M₂` is a function
  of the pieces alone, so **it cannot see connectedness as such**. It can
  obstruct the competitor only if the *arithmetic of the summed value* fails
  where the survivor's succeeds — which is T3.
- **T3 — THE GENUINE BORDISM SHOT (arithmetic of the sum).** Compute the
  decorated invariant of the competitor by additivity,
  `ν(L(3,1) ⊔ L(3,1)) = 2·ν(L(3,1))`, and compare with `ν(S³/T*)`, **both as
  rationals and mod 1** (the class in `Q/Z`, which is where a
  bordism-style obstruction would live). An obstruction exists iff the
  competitor's value is non-absorbable where the survivor's is absorbable.
  **Declared expectation, to be certified or refuted:** `2·(−2/3) = −4/3`,
  which is *exactly* `ρ(S³/T*)`, so the two configurations are **numerically
  degenerate** in this invariant, both as rationals and mod 1.
- **T4 — discriminant-group STRUCTURE (new; 520 computed only the order).**
  `disc(E₆) ≅ Z₃` (cyclic) vs `disc(A₂⊕A₂) ≅ Z₃×Z₃` (**non**-cyclic),
  computed from Smith normal form. Record whether any committed condition
  tests cyclicity. Note the classical **Milnor `p²`-condition**: a group with
  a `Z_p×Z_p` subgroup cannot act freely on `S³`, so a *connected* spherical
  space form can never have `H₁ = Z₃×Z₃` — flagged as a conditional
  observation, since it presupposes connectedness and therefore cannot
  independently derive it.
- **T5 — the action/energy comparison (new).** From
  `rem:ale-orientation-anchors`' coherence identity, the ADE curvature
  energies in units of `π²`: `A₂ = 64/3`, `E₆ = 167/3`. Compare
  `2×A₂ = 128/3` against `E₆ = 167/3`. **Declared expectation: the
  competitor is CHEAPER**, i.e. an action/minimality argument cuts the *wrong
  way*, a new quantitative instance of gate 520's K7.
- **T6 — deck coherence and whether `n_char = 9` is even well posed.** For a
  two-component link there is no single `π₁`. Enumerate the `Z₃` actions: a
  group of order 3 cannot permute two components non-trivially, so any deck
  action is diagonal. Ask whether the competitor possesses a single deck
  group of the kind the Wilson-line construction requires, and hence whether
  its generation count is defined at all.

## 3. Pre-registered kills

- **K1 (voids the run).** T1 regressions fail.
- **K2 (THE PRIZE).** T3 finds the competitor's summed invariant
  non-absorbable where the survivor's is absorbable ⟹ **premise (b) is
  DERIVED and the generation count is forced.**
- **K3 (dissolution).** T6 shows the competitor has no well-defined single
  deck group, so `n_char = 9` is not a defined quantity ⟹ premise (b) is a
  **well-formedness** condition, not a selector, and gate 520's "sole barrier
  between three and nine" must be **restated**.
- **K4 (the family no-go).** T2 + T3 confirm additivity and degeneracy ⟹ no
  additive invariant can obstruct, and the reason is structural.
- **K5 (scope guard, inherited from 523 verbatim and unweakened).** No
  bordism group (`Ω^spin_3`, `Ω^spin_5`, or `spin^c` analogue) may be
  imported or asserted. If a positive forcing claim would require one, it
  must be **exhibited and verified**; absent that, only negative results may
  be reported.

## 4. Declared exits

- **Exit 1 — PREMISE (b) DERIVED** (K2). The largest available result: the
  generation count `3` ceases to rest on a stated premise.
- **Exit 2 — DISSOLUTION** (K3). The competitor is not a well-posed
  configuration; premise (b)'s load is *well-formedness*, not selection.
  520's headline is corrected and the framework's exposure **decreases**.
- **Exit 3 — FAMILY NO-GO** (K4). Premise (b) certified irreducible against
  the additive class, with the reason (connectedness is a global property;
  the package is additive; the two configurations are numerically
  degenerate).
- **Exit 4 — MACHINERY** (K1).

## 5. Predictions (recorded in advance)

- **P1.** T1 holds; in particular `ρ₁(L(3,1)) = −2/3` and `ρ(S³/T*) = −4/3`.
- **P2.** T3 comes out **degenerate**: `2×(−2/3) = −4/3` exactly, and equal
  mod 1. **K2 does NOT fire.** The bordism-style invariant is blind not by
  accident but because the survivor's cap and the competitor's two caps carry
  the *same total* discriminant-form data.
- **P3.** T5 cuts the wrong way: `128/3 < 167/3`. Two `A₂` bubbles are
  *cheaper* than one `E₆` bubble.
- **P4.** T4 shows a genuine structural difference (cyclic vs non-cyclic) that
  **no committed condition currently tests** — the most promising residue.
- **P5.** Most likely **Exit 3**, with Exit 2 a live possibility via T6.

## 6. What this gate does NOT do

- It does not re-run transparency as a discriminator (sc.230 PART A closed it).
- It does not compute or import any bordism group (K5).
- It does not re-open the colour locus, `n_char = disc(cap)`, or sc.221's
  admissibility selector.
- It changes no prediction row.

*(Everything above this line was written before the script was run.)*

---

## 7. Results (2026-08-10; script 545, **19/19 computed + 4 asserted, first run**)

**VERDICT: EXIT 3 — FAMILY NO-GO (K4). The bordism/additive route cannot
exclude the disconnected competitor. K2 did not fire; K3 was NOT claimed.
All five predictions held.**

### 7.1 The finding — exact numerical degeneracy

The competitor and the survivor are **identical** in every additive invariant
the committed package owns:

| invariant | survivor (`E₆` cap, `S³/T*`) | competitor (`A₂+A₂`, `L(3,1)⊔L(3,1)`) |
|---|---|---|
| `ρ` | `−4/3` | `2 × (−2/3) = −4/3` |
| `ρ` mod 1 | `2/3` | `2/3` |
| generator `v²` | `−4/3` | `2 × (−2/3) = −4/3` |
| transparency `(2v)²/8 − ρ/2` | `0` | `0` |

**This is the explanation of why nothing has ever discriminated.** It is not
that the searches were unlucky or the invariants too coarse: the two
configurations carry *literally the same values*, including in `Q/Z` where a
bordism-style class would live. `2 × (−2/3) = −4/3` is not a coincidence to
be explained away — it is the statement that two `A₂` caps carry the same
total discriminant-form data as one `E₆` cap.

### 7.2 Why the whole family is blind (the theorem)

Certified: `ρ`, the curvature energy, the generator self-pairing and the
transparency combination are **all additive over disjoint union** (torsion is
log-additive, `[ASSERT]` to gate 452). Hence any such invariant on `M₁ ⊔ M₂`
is a function of the pieces alone and **cannot detect connectedness as
such**. It could obstruct only if the *arithmetic of the sum* failed — and
§7.1 shows it does not.

**Connectedness is a global property; the available package is additive.
That mismatch is structural, not a gap in the search.**

### 7.3 Two further negatives, both new and both quantitative

- **T5 — the action cuts the wrong way.** Using the committed ADE curvature
  energies, two `A₂` bubbles cost `128/3 π²` against one `E₆` bubble at
  `167/3 π²`. **The nine-generation competitor is CHEAPER.** This is a new,
  quantitative instance of gate 520's K7: not only rank-minimality but
  *action* selects the wrong configuration. Any future attempt must not be an
  energy argument either.
- **T3d — transparency reproduced as a non-discriminator**, per sc.230
  PART A. Recorded so the route is not re-run a fourth time.

### 7.4 THE RESIDUE — the one thing no committed condition tests

`disc(E₆) ≅ **Z₃** (cyclic)` versus `disc(A₂+A₂) ≅ **Z₃×Z₃** (non-cyclic)` —
same order 9-vs-3 arithmetic that gate 520 reported, but a **different
group**, which 520 did not compute. The committed parity selector tests only
`|disc|` **odd**, and both pass. **Cyclicity is tested nowhere.**

Two observations that make this the live lead, both stated with their limits:

1. Among *single* ADE caps, odd discriminant already implies cyclic
   discriminant group (`A_n` gives `Z_{n+1}`, `E₆` gives `Z₃`; the
   non-cyclic case `D_even → Z₂×Z₂` is even-order and dies on parity anyway).
   So **"the discriminant group is cyclic" is satisfied automatically by every
   connected candidate that survives parity, and is violated by the
   disconnected competitor.** It is therefore a candidate *replacement* for
   premise (b) that is no stronger on the survivors.
2. `[ASSERT]` The Milnor `p²`-condition (a group with a `Z_p×Z_p` subgroup
   cannot act freely on `S³`) says a *connected* spherical space form can
   never have `H₁ = Z₃×Z₃`. **This is conditional and cannot derive
   connectedness** — it presupposes it. Recorded as motivation, not as an
   argument.

Whether cyclicity is an independent requirement or merely a restatement of
premise (b) is **not settled here**, and this gate does not claim it is. It is
the sharpest reformulation currently available.

### 7.5 What was deliberately NOT claimed

**K3 (dissolution) did not fire, and I declined to force it.** T6 establishes
that a group of order 3 cannot permute two components, so any deck action is
diagonal; that the competitor has no single `π₁`; and that a diagonal `Z₃`
supplies 3 characters where `n_char = disc(cap)` would demand 9. That is
suggestive that `n_char = 9` may not be a well-posed quantity for a
disconnected cap — **but establishing it requires re-deriving the committed
index formula for a disconnected cap, which this gate did not do** (T6d).
Recorded as the residue; not banked as a result. If it were established, gate
520's "sole barrier between three and nine" would need restating and the
framework's exposure would *decrease*.

### 7.6 Standing

Premise (b) is **certified irreducible against the additive/bordism class**,
with the reason (global property, additive package, exact degeneracy). Every
criterion tried to date now has a recorded verdict: parity misses (520),
Kronheimer misses (520), Nikulin glue passes (536), minimality cuts backwards
(520 K7), **action cuts backwards (this gate)**, and **every additive
invariant is degenerate between the two (this gate)**.

**K5 respected: no bordism group was computed, imported or asserted**, so no
forcing claim rests on one. `Ω^spin_5(BZ₃)` and its `spin^c` analogue remain
untested and unclaimed.

Named successors, each needing its own registration: (i) determine whether
`n_char = disc(cap)` is well posed for a disconnected cap — the T6 residue,
and the only route that would *reduce* the framework's exposure; (ii) decide
whether discriminant-group cyclicity is independently motivated (e.g. by
sc.221's admissibility selector, whose survivors `{Z_odd, T*}` all have
cyclic abelianization) or is a restatement of premise (b).

Next free script: 546.
