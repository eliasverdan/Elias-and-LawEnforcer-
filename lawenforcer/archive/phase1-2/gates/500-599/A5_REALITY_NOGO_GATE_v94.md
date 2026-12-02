# The A5 reality no-go (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 544 — 2026-08-10**
**Certificate:** `scripts/544_a5_reality_nogo.py`
**Consumes:** gate 523 (the η-ledger obstruction gate, EXIT 2 negative-structural,
and its §7.5 residual list), gate 436 (`ρ₁₀ = ρ₂₀ = −4/3`), gate 447 (the
APS-transparency identity and the forced cap flux), gate 452 (Ray–Singer
torsion `T(χ₁) = T(χ₂) = 3/2`), gates 524/525/526 (`Im χ₁₆`, the CS level and
invariant `c = 1/3`), **gate 532** (the relative θ-term is phase-only; a
lifting needs a second CP-odd phase `φ`), **gate 543** (Candidate 1 closed;
the residual bit is orientation-independent), `cor:Wilson-unique` (the two
ambiguities), `thm:LR-exact`.

## 0. Why this gate exists

Gate 523 fired K3 — `η(χ₁) = η(χ₂)` — and recorded it as killing the A5
target. **There is a gap in that reading, and this gate closes it.** 523's
sector decomposition was computed under **`W₄` alone**
(`diag(ω,ω,ω,1)`, giving `(n₀,n₁,n₂) = (4,6,6)`), which is L↔R symmetric *by
construction* and therefore cannot see A5 at all. Its K3 concerned
`χ₁ ↔ χ₂` — the `Z₃` generator labelling, which `cor:Wilson-unique` lists as
ambiguity **(i)** — whereas A5 is ambiguity **(ii)**, the outer automorphism.

Hand arithmetic with the **full** Wilson line `W = (W₄, W_L, W_R)` indicates
the content is genuinely L/R-asymmetric, and that the invariant is blind for
a *different and more general* reason than 523 stated. This gate certifies
that, and generalises it from one invariant to the whole family.

**FULL DISCLOSURE (gate 523/473 idiom).** The `(5,10,1)`/`(5,1,10)`
decomposition below was worked out by hand before this registration was
written, and the general lemma of §2.3 was conjectured from it. This
registration is therefore **not blind**. The criteria and exits below are
frozen; the certificate must recompute every number from the branchings and
bare `T*` class data, importing nothing. **If the certificate contradicts the
hand arithmetic, the certificate wins and the disagreement is recorded.**

## 1. Declared question

> Is *every* invariant the committed boundary package can build blind to the
> L↔R assignment — and if so, exactly what property must a future closure
> object have?

## 2. Frozen computation

### 2.1 Regression anchor
Re-derive from bare `T*` class data, exact rationals, nothing imported:
`η(χ) = (1/12) Σ_{g≠1} χ(g)/(2 − tr g)` ⟹ `η(χ₀) = 167/144`,
`η(χ₁) = η(χ₂) = −25/144`. Class data: sizes `{1,1,6,4,4,4,4}`, traces
`{2,−2,0,−1,1,−1,1}`; `Q₈` = the `{2,−2,0}` block. Also reproduce 523's
`W₄`-only decomposition `(4,6,6)` as a cross-check on the branching code.

### 2.2 The full-Wilson-line decomposition (new — 523 never did this)
Compute the `Z₃` charge multiset of `16 = (4,2,1) ⊕ (4bar,1,2)` and of
`45 = (15,1,1) ⊕ (1,3,1) ⊕ (1,1,3) ⊕ (6,2,2)` under the **full** committed
`W`, for both placements, from the branchings:
- **SM:** `W_L = I`, `W_R = diag(ω,ω²)`;
- **mirror:** `W_L = diag(ω,ω²)`, `W_R = I`;
with `W₄ = diag(ω,ω,ω,1)` in both.
**Declared expectation (hand-derived, to be certified or refuted):**
`16` gives `(n₀,n₁,n₂) = (5,10,1)` for SM and `(5,1,10)` for the mirror —
i.e. **the swap acts exactly as `n₁ ↔ n₂`**, and the content is asymmetric
with `n₁ − n₂ = 9 ≠ 0`.

### 2.3 THE GENERAL LEMMA (the gate's real content)
The spherical-space-form defect depends on a group element only through its
rotation angle, i.e. through its **trace**. Claim:

> For *any* real, trace-determined class function `f`, the invariant
> `I(χ) = Σ_{g≠1} f(tr g) χ(g)` satisfies `I(χ₁) = I(χ₂)`, and hence every
> assembled phase `Φ = Σ_c n_c I(χ_c)` is invariant under `n₁ ↔ n₂`.

Reason to be certified: the two non-trivial `Z₃` cosets of `T*` carry
**identical trace multisets** `[−1,−1,−1,−1,1,1,1,1]`, so their `f`-sums are
equal; with `ω + ω² = −1` the invariant collapses to a real number
independent of which coset is which. **This covers η, ρ, the transparency
identity, and the Ray–Singer torsion in one stroke** — not one invariant but
the entire family the committed boundary package can build.

Certified by: (a) exact verification of the trace multisets; (b) the
symbolic collapse; (c) a **randomised sweep** over 2000 independent real
trace-functions `f`, each of which must give `I(χ₁) = I(χ₂)` and
`Φ_SM = Φ_mirror`.

### 2.4 Parity sweep of the committed invariants
For each committed boundary invariant, record its conjugation parity:
η-ledger, `ρ₁₀`/`ρ₂₀` (gate 436), the APS-transparency combination
`(2v)²/8 − ρ/2` (gate 447), Ray–Singer torsion (gate 452 — regression
target, recomputation out of scope, flagged `[ASSERT]` with named source),
and `Im χ₁₆` (gates 524–526). Exactly one must come out **odd**.

### 2.5 Non-vacuity controls (mandatory)
- **CTRL-1:** `n₁ − n₂ = 9 ≠ 0` for the `16` — the *content* distinguishes
  the two vacua, so the blindness is a property of the INVARIANT, not of the
  content. Without this the theorem would be vacuous.
- **CTRL-2:** a counterfactual invariant with `I(χ₁) ≠ I(χ₂)` **does**
  separate the vacua: `Φ_SM − Φ_mirror = (n₁−n₂)(I(χ₁)−I(χ₂)) = 9ΔI ≠ 0`.
  The test is therefore sharp, not tautological.
- **CTRL-3:** reproduce 523's `(4,6,6)` under `W₄`-only, confirming the gap
  is real and is a scope limitation of 523, not an error in it.

## 3. Pre-registered kills

- **K1 (voids the run).** The anchor fails to reproduce `167/144` and
  `−25/144`, or CTRL-3 fails to reproduce `(4,6,6)`.
- **K2 (refutes the hand arithmetic).** The full-`W` decomposition is not
  `(5,10,1)`/`(5,1,10)`, or the swap is not `n₁ ↔ n₂`. The certificate wins;
  the registration's §2.2 expectation is recorded as wrong.
- **K3 (THE LIVE-TARGET OUTCOME).** Some committed boundary invariant is
  conjugation-**odd** *and* energy-valued. Then A5 is attackable after all and
  this gate flips to naming the successor rather than closing the question.
- **K4 (vacuity).** CTRL-1 or CTRL-2 fails — the content does not distinguish
  the vacua, or a counterfactual odd invariant also fails to separate them.
  The theorem would then be empty and must not be claimed.

## 4. Declared exits

- **Exit 1 — THE REALITY NO-GO.** Anchor holds, decomposition certified,
  lemma certified, exactly one odd object (`Im χ₁₆`) and it is energy-inert
  by gate 532. ⟹ **A5 is CERTIFIED IRREDUCIBLE relative to the committed
  content**, with a sharp specification of what a closure needs: an object
  that is conjugation-**odd** *and* **energy-valued**.
- **Exit 2 — LIVE TARGET** (K3). Name the successor; no no-go claimed.
- **Exit 3 — REFUTED EXPECTATION** (K2) with the lemma surviving or not;
  report exactly what the branchings give.
- **Exit 4 — MACHINERY** (K1) or **VACUOUS** (K4).

## 5. Scope guard (carried over from 523 K5, unweakened)

The theorem is scoped to **character-scalar boundary invariants on `S³/T*`**.
It does **not** compute `Ω^spin_5(BZ₃)` or any bordism group, and makes no
claim about the 5d Dai–Freed anomaly, which remains genuinely untested and is
the one named live route. No forcing claim, positive or negative, may rest on
an unexhibited bordism group.

## 6. Predictions (disclosed, not blind — see §0)

- **P1.** Anchor and CTRL-3 hold.
- **P2.** `(5,10,1)`/`(5,1,10)` confirmed; swap = `n₁ ↔ n₂`; `n₁−n₂ = 9`.
- **P3.** The lemma holds for all 2000 random trace-functions.
- **P4.** Exactly one odd object: `Im χ₁₆`. → **Exit 1.**
- **P5.** The `45` is conjugation-symmetric (real representation), so it
  contributes equally in both placements and cannot help.

*(Everything above this line was written before the script was run.)*

---

## 7. Results (2026-08-10; script 544, **27/27 computed + 2 asserted, first run**)

**VERDICT: EXIT 1 — THE REALITY NO-GO. A5 is CERTIFIED IRREDUCIBLE relative
to the committed content.** All five predictions held; no kill fired except
as designed. No instrument defects this run.

### 7.1 The direct answer to the commissioning question

**No — the forced ASD cap flux does NOT place the `Z₃` holonomy in a
determined factor.** P3: the APS-transparency identity `(2v)²/8 − ρ/2`
evaluates to **0 for both placements**, identically, because `v² = −4/3` is a
property of the `E₆` form alone and `ρ₁₀ = ρ₂₀ = −4/3`. The flux enters the
consistency condition only through conjugation-even quantities, so it is
blind to the bit. The route is closed, and closed *with a reason*.

### 7.2 The gap in gate 523, closed

**CTRL-3 confirms 523's scope limitation was real, not an error:** its
`W₄`-only decomposition `(4,6,6)` is reproduced exactly, along with
`15 → (9,3,3)` and `6 → (0,3,3)`. That decomposition is L↔R symmetric by
construction and could not see A5.

**With the FULL Wilson line the content IS asymmetric** (new; 523 never
computed this):

| content | SM (`W_L=I`, `W_R=ω`) | mirror (`W_L=ω`, `W_R=I`) |
|---|---|---|
| **16** | `(5,10,1)` | `(5,1,10)` |
| **45** | `(25,10,10)` | `(25,10,10)` |

The swap acts **exactly as `n₁ ↔ n₂`**, and `n₁ − n₂ = 9 ≠ 0` for the **16**.
The **45** is conjugation-symmetric (P5 confirmed) and cannot help either way.
**So the committed content genuinely distinguishes the two vacua** — and yet
the assembled η-phase is `1505/24` for *both*. **Gate 523's conclusion
survives, now against a decomposition that can actually see the bit.**

### 7.3 The general lemma — the whole family, not one invariant

The two non-trivial `Z₃` cosets carry **identical trace multisets**
`[−1,−1,−1,−1,1,1,1,1]` (A7). Since a spherical-space-form defect depends on
a group element only through its rotation angle, i.e. its trace, every such
invariant has equal coset sums, and with `ω + ω² = −1` collapses to a real
number independent of which coset is which.

Certified over **2000 independent random real trace-functions**: all are real
(L1), all satisfy `I(χ₁) = I(χ₂)` (L2), and all give swap-invariant assembled
phases (L3) — **0 failures in 2000**. This covers η, ρ, the transparency
identity and the Ray–Singer torsion in one stroke.

**CTRL-2 makes it sharp rather than tautological:** a counterfactual invariant
with `I(χ₁) ≠ I(χ₂)` separates the vacua by exactly `9ΔI ≠ 0`. **The
blindness is a property of REALITY, not of the content.**

### 7.4 The dichotomy, and what a closure now requires

| object | parity | reaches the energy? |
|---|---|---|
| η-ledger | EVEN | — |
| `ρ₁₀`, `ρ₂₀` | EVEN | — |
| APS transparency (cap flux) | EVEN | — |
| Ray–Singer torsion `[ASSERT]`, g.452 | EVEN | — |
| **`Im χ₁₆`** | **ODD** (`4+9ω` ↦ `−5−9ω`, exact conjugates) | **NO** — phase-only (g.532) |

Exactly one committed boundary object is conjugation-odd (P7), and gate 532
proved it energy-inert absent a second CP-odd phase `φ` — which the committed
content cannot supply, *because the η-ledger is real*. **The reality that
blocks every invariant is the same reality that blocks `φ`: one obstruction,
two hats.**

⟹ **A5 cannot be filled by any character-scalar invariant the committed
boundary package can build.** A future closure needs an object that is
conjugation-**ODD** *and* **ENERGY-VALUED**. That is a sharp specification,
and this gate shows the committed package contains no such object.

### 7.5 Status of A5 and of the candidate routes

`rem:LR-resolution` named two candidates. **Both are now closed:** Candidate 2
by gate 532 (phase-only) and gate 523 (η blind), Candidate 1 by **gate 543**
(the orientation composite is invariant; the residual bit is
orientation-independent). This gate generalises the first closure from one
invariant to the family, and supplies the reason the second was doomed too.

**A5 upgrades from "open, unfilled" (status O) to CERTIFIED IRREDUCIBLE
relative to the committed content** — the status `I3` holds via the
decoration corollary. It remains a ledger entry; what changes is that it is
now accompanied by a theorem saying why, and by a specification of what would
remove it.

### 7.6 Scope, unweakened

Scoped to **character-scalar boundary invariants on `S³/T*`**.
`Ω^spin_5(BZ₃)` was **not** computed; 523's K5 guard is carried over intact,
and the **5d Dai–Freed anomaly remains the one genuinely live route** to A5.
Nothing here forbids it — the theorem says the *3d boundary package* is
blind, not that no object anywhere can be odd and energy-valued. Gate 523's
own successor ordering stands: that computation is expensive and is now, for
the first time, aimed at a target with everything cheaper eliminated.

Next free script: 545.

---

## 8. Monolith propagation (author-authorized, executed 2026-08-10)

Backup: `sm_from_lorentzian_metrics_standalone_clean.tex.bak_20260810_pre_544_a5`.
Four edits, one coherent correction:

1. **`cor:WL`** — the clause "which `SU(2)` factor is identified with the weak
   interaction **is fixed by the spacetime orientation**" is **withdrawn** and
   replaced by "is the declared `L↔R` input of §`sec:reader-guide`"; the
   closing sentence becomes "Once that bit is declared, `(W_L,W_R)` is unique."
2. **New `rem:WL-orientation-correction`** immediately after it, stating the
   withdrawal explicitly and giving the reason with the computed numbers
   (`det(Λ|V_−) = det Λ` vs `det(Λ|V_+) = +1` over 400 group elements; the
   Clifford lift anticommutes with the chirality operator; transport
   projector deviation 0; the residual bit is orientation-independent).
3. **`cor:Wilson-unique`** — ambiguity (i) left intact (it was never tested
   here and is fixed by the generator choice); ambiguity (ii)'s "fixed by the
   chirality convention on spinors" **withdrawn**, and the uniqueness claim
   restated as uniqueness **up to that bit**. Its proof's closing sentence
   ("These are then distinguished by the spacetime orientation") replaced by
   the declared-input statement.
4. **`rem:LR-resolution`** — new closing block recording that **both**
   candidates are closed, the full-`W` decomposition `(5,10,1)`/`(5,1,10)`
   with `n₁−n₂ = 9` (the non-vacuity), the identical-trace-multiset reason,
   the family scope (η, ρ, transparency — hence the forced cap flux — and
   torsion), the single odd object and its energy-inertness, the closure
   specification (conjugation-odd **and** energy-valued), and the
   `Ω^spin_5(BZ₃)` scope guard.
5. **`sec:reader-guide` A5 entry** — "whether it *fills* this entry is open"
   replaced by the certified-irreducible statement with both closures, the
   specification, and the scope guard; the entry **stands**, "now with a
   theorem stating why".

**Build: 451pp, 0 errors, 0 undefined references, 0 undefined citations**
(the single "undefined" line is the pre-existing `OMS/cmtt/m/n` font-shape
warning, present in the baseline log too). 449 → 451pp is the added
correction text. `publication/monolith/` synced (`.tex` and `.pdf`).
**Deposit archives remain STALE** — `scripts/489_build_publication_packages.py`
must be re-run before any deposit.
