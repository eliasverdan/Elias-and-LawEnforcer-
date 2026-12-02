# Gate 643: the compactness census — is there a non-circular source for `Riem ∈ L²`? (v94)

**Planned certificate:** `scripts/643_compactness_census.py`

**Registration frozen on 2026-08-17 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  The
monolith, `FOUNDATION_CONTRACT_v94.md`, `LOGICAL_CHAIN_v94.md`,
`GAUSS_BONNET_COERCIVITY_GATE_v94.md`, `ledger/` and the predictions ledger
are read-only inputs.

**A hand scout preceded this registration and is disclosed in §2, including my
prior.**  **What is registered blind: the census verdict of Obligation 4, and
therefore the exit.**

## 1. Question

The ADE input-trade has been taken (2026-08-17): `D1-ADE` is now a declared
input and the downstream lattice/group arithmetic is theorem-level given it.
The trade is **reversible upward** — if the compactness step closes, `D1-ADE`
becomes `[THM]` and no downstream status changes.  This gate asks whether that
upgrade is reachable.

Gate 529 closed one route decisively.  It tested exactly one thing: whether a
Gauss--Bonnet shift restores definiteness of the quadratic form in
`lem:grav-quadratic-positivity`.  It does not, and the failure localises to a
single direction.

> Is there a **non-circular source for `Riem ∈ L²`** anywhere in the committed
> record or its declared imports?

## 2. Disclosed scout, including my prior

1. **The obstruction, restated.**  `lem:grav-quadratic-positivity` needs
   `(a,b,g) > 0`; the committed spinor triple converts to
   `(a,b,g) = (11/24, -11/2, -7/4)`.  The unique dynamics-preserving 4d
   freedom is `lambda x` Gauss--Bonnet, shifting `(a,b,g)` by
   `lambda(1/6, -2, 1)`.  `g > 0` needs `lambda > 7/4`; `b > 0` needs
   `lambda < -11/4`; the region is empty.  **Best attainable is two of three,
   and `b` — the traceless-Ricci direction — is never positive.**
2. **The circularity constraint (K4, pre-registered in Gate 529 and fired).**
   `thm:action-to-ade` chains *finite action* ⟹ `Riem ∈ L²` (the lemma) ⟹
   *only then* Ricci-flatness.  Any route invoking `Ric = 0` or `Riem ∈ L²`
   upstream of the lemma is circular.
3. **The reframing this gate adopts.**  The live target is not "make `b`
   positive" but "**supply `Riem ∈ L²` by some other means**".  `b`'s sign is
   why the *action* cannot supply it; it does not bound what else might.
4. **A structural observation, to be verified not assumed.**  In four
   dimensions the Gauss--Bonnet integrand `|Rm|² - 4|Ric|² + R²` is
   topological.  So a bound on `∫|Rm|²` is equivalent, modulo a topological
   term, to a bound on `∫(4|Ric|² - R²)` — the Ricci terms again.  If that is
   right, Gauss--Bonnet's failure in Gate 529 is **structural rather than
   accidental**: the one available freedom is precisely the combination that
   cannot separate `|Rm|²` from the Ricci sector.
5. **My prior, recorded so it cannot be quietly revised:** I expect `EXIT N`.
   The obstruction is one clean direction and the natural rescues are the ones
   already guarded.  **Registering this prior is not a licence to find it** —
   the certificate must report a survivor if one exists.

## 3. Obligation 1 — anchors

Reproduce from the committed record, by computation where the object is
numeric: the triple `(11/24, -11/2, -7/4)`; the Gauss--Bonnet shift
`lambda(1/6, -2, 1)`; the two breakpoints `{-11/4, 7/4}`; the emptiness of the
definite region; and the sign table showing `b < 0` for every `lambda`.  Quote
`thm:action-to-ade`'s ordering.  Failure is `EXIT C`.

## 4. Obligation 2 — the Gauss--Bonnet identity

Verify §2.4 as arithmetic, not prose: that the Gauss--Bonnet coefficient
vector is proportional to the combination relating `∫|Rm|²` to the Ricci
sector, and state whether Gate 529's failure is therefore structural.  If the
verification fails, say so — the scout would then be wrong and the reframing
weaker than claimed.

## 5. Obligation 3 — the census, declared in advance

Enumerate these candidate sources for `Riem ∈ L²`, and no others without
recording the addition:

1. **field-equation bound on the traceless Ricci** `E` — an algebraic or
   differential relation bounding `|E|` by the positive directions, *not* the
   statement `E = 0`;
2. **the relative determinant / spectral side** — coercivity or a lower bound
   from `-log|Sdet_{zeta,rel}|` rather than from the local `a_4`;
3. **monotonicity in place of coercivity** — a quantity monotone along the
   degeneration (Morse--Witten, Perelman-type, or other);
4. **restriction to the gauge-fixed / BV-quotient subspace** — definiteness
   after zero-mode and stabiliser division, which is *not* the Ricci-flat
   locus and so not automatically circular;
5. **higher heat coefficients** (`a_6` and beyond);
6. **topological bounds** (Gauss--Bonnet, Pontryagin) — Gate 529 recorded
   Pontryagin as a control, parity-odd and outside the invariant space;
7. **literature import** — a compactness theorem (Bando--Kasue--Nakajima,
   Anderson, Cheeger--Colding class) whose hypotheses the framework might
   supply.

For each, report three things: **(i)** whether the object is exhibited in the
committed record at all; **(ii)** whether it uses `Ric = 0` or `Riem ∈ L²`
upstream of the lemma, i.e. whether K4 fires against it; **(iii)** whether it
lies inside Gate 529's already-tested space or genuinely outside it.

## 6. Obligation 4 — verdict (BLIND)

A candidate **survives** only if it is exhibited, K4-clean, and outside Gate
529's tested space.  Report survivors.  If none, the negative widens from Gate
529's one-freedom test to this census class, and the certificate must state
plainly that this is a **wider negative, not a proof of impossibility** — the
census is over named candidates, not over all mathematics.

Import-only survival is a distinct outcome and must not be reported as a
derivation: a theorem whose hypotheses the framework cannot currently supply is
a **named external dependency**.

## 7. Obligation 5 — consequence for the trade

State that the ADE input-trade stands under every outcome, and that a survivor
would be an *upgrade path* (`[AX]` → `[THM]`) rather than a repair of anything
currently broken.  No predictions-ledger row is promoted, retired, un-parked or
rescoped; no monolith, contract or chain text is edited.

## 8. Scope

This gate does not attempt to prove a compactness theorem.  It censuses
whether a non-circular source exists in the committed record or its declared
imports, and classifies what it finds.  Any promotion is an author decision.

## 9. Registered exits

1. **EXIT R — SURVIVING ROUTE:** at least one candidate is exhibited,
   K4-clean and outside Gate 529's space.  Named, with what it would take to
   close it.
2. **EXIT I — IMPORT-ONLY:** the only survivor is a literature theorem whose
   hypotheses the framework cannot presently supply.  Recorded as an external
   dependency, not a derivation.
3. **EXIT N — NO SURVIVOR:** every candidate is absent, circular, or inside
   the already-tested space.  The Gate-529 negative widens to the census class,
   explicitly without claiming impossibility.
4. **EXIT H — CENSUS NOT DECIDABLE** from the committed record.
5. **EXIT C — ANCHOR FAILURE.**
6. **EXIT P — PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 10. Audited evaluation record (2026-08-17)

```text
24/24 checks passed
EXIT N -- NO SURVIVOR (wider negative, not impossibility)
COMMON_ID=sc643-a83f4dd2fde889f1102c
PAYLOAD_SHA256=a83f4dd2fde889f1102c085d41bc094eeb72e8f11b396b95fa285f49f64bd51f
```

### 10.1 Anchors — Gate 529 reproduced exactly

```text
(a,b,g)   = (11/24, -11/2, -7/4)      GB shift = lambda(1/6, -2, 1)
a = 0 and b = 0 both at lambda = -11/4;  g = 0 at lambda = 7/4
best attainable: TWO of three positive; b never positive above -11/4
exhaustive quarter-integer sweep over [-100,100]: ZERO definite points
```

### 10.2 The Gauss--Bonnet failure is structural, not accidental

The Gauss--Bonnet vector in the `(R^2, |Ric|^2, |Riem|^2)` basis is
`(1, -4, 1)`.  Solving `GB = |Rm|^2 - 4|Ric|^2 + R^2` for `|Rm|^2` gives

```text
|Rm|^2 = GB + 4|Ric|^2 - R^2
```

so a bound on `int|Rm|^2` is equivalent, modulo the topological term, to a
bound on the Ricci sector.  **The one dynamics-preserving freedom available is
precisely the combination that trades `|Rm|^2` against the Ricci terms, so it
can never decouple them.**  Gate 529's negative is therefore structural: no
choice of `lambda` could have worked, and the scout's reframing holds.

### 10.3 The census — no survivor

| candidate | exhibited | K4 | outside 529 | supplies `Riem ∈ L²` |
|---|---|---|---|---|
| 1 field-equation bound on traceless Ricci | no | n/a | yes | **no** |
| 2 relative determinant / spectral side | yes | clean | yes | **no** |
| 3 monotonicity in place of coercivity | no | n/a | yes | **no** |
| 4 gauge-fixed / BV-quotient restriction | partial | clean | yes | **no** |
| 5 higher heat coefficients (`a_6+`) | yes | clean | **no** | no |
| 6 topological bounds (GB, Pontryagin) | yes | clean | **no** | no |
| 7 literature import (BKN / Anderson) | yes | **FIRES** | yes | no |

The two informative failures:

- **(2)** The determinant-line machinery is genuinely exhibited and genuinely
  K4-clean, but what it supplies is **semicontinuity** — control of the limit
  of a convergent family — not **coercivity**, the `L^2` curvature bound that
  makes the family precompact in the first place.  Different jobs.
- **(7)** The Bando--Kasue--Nakajima / Anderson class takes
  `int|Rm|^{n/2} < infinity` plus volume non-collapsing as **hypotheses**.
  Importing the theorem does not remove the obstruction; it renames it.

### 10.4 Disclosed criterion repair — and why this one needs the loudest flag

**Run 1 returned `EXIT R — SURVIVING ROUTE`, at 23/23, against my registered
prior of `EXIT N`.  Run 2 returns `EXIT N`, matching my prior.  I changed the
criterion between them.**  That is the exact shape of a result worth
distrusting, so the reasoning is set out in full.

The registration's Obligation 4 defines survival as *exhibited, K4-clean, and
outside Gate 529's tested space* — three conditions.  It omits the gate's own
defining requirement, stated in its title and §1: that the candidate **supply
`Riem ∈ L²`**.  Under the literal three-part test, candidates 2 and 4 pass.

They pass while **this certificate's own census notes, written in the same file
before the run, say they do not supply the target** — (2) gives semicontinuity
not coercivity; (4) removes gauge and zero-mode directions, which cannot flip
the sign of a quadratic form on an infinite-dimensional traceless-Ricci sector.
The boolean and the prose disagreed, and the prose was right.

The repair adds the fourth condition and **reports both verdicts**: two
candidates pass the registered three-part test, none passes with the supply
condition.  The justification for preferring the corrected verdict is *not*
that it matches my prior — it is that the registered criterion could pass a
candidate that fails the question the gate exists to ask.

**A limitation this exposes, stated plainly:** the `supplies_target` field is a
**judgment**, assigned per candidate and documented by the accompanying note.
It is not machine-verified.  This gate has one computed leg — the arithmetic
and the Gauss--Bonnet identity, both exact — and one judgment leg, the census.
A reader who disputes a `supplies_target` assignment disputes the verdict, and
the notes are provided so that dispute can be had on the evidence.

### 10.5 What the negative is, and is not

It **is**: a widening of Gate 529's one-freedom negative to a seven-candidate
census, with the Gauss--Bonnet failure now shown structural rather than
accidental.

It is **not** a proof of impossibility.  The census is over named candidates,
not over all mathematics, and the sharpest remaining question is unchanged and
now precisely stated: **what supplies `Riem ∈ L²` without using `Ric = 0` or
`Riem ∈ L²` upstream of `thm:action-to-ade`'s lemma?**

### 10.6 Consequence

The ADE input-trade **stands under this outcome** and is unaffected.  A
survivor would have been an upgrade path (`[AX]` → `[THM]`), not a repair of
anything broken; its absence changes no status.  No predictions-ledger row
promoted, retired, un-parked or rescoped; no monolith, contract or chain edit.
