# The B(T*×G_SM) physics gate — the open-item adjudication (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 568 — 2026-08-11**
**Certificate:** `scripts/568_bordism_physics_adjudication.py`
**Arc:** the mod-2 bordism arc, **stage 3 of 4** — THE ADJUDICATION GATE for
the monolith's last named open anomaly item:

> *"The complete mod-2 cobordism classification (the spin-bordism invariant
> of `B(T*×G_SM)` with the `(7,7)` Majorana–Weyl reality) remains open."*

**Consumes:** gates 566/567 (the exhibited `Ω̃^spin_≤5(BT*)`: `Z/3, 0, Z/24,
Z/2, Z/9⊕(order-4)`; the detection battery `ρ_ξ = (0, 1/3, 1/3, 1/24, 17/24,
17/24, 1/6)`; the 2-part blindness theorem; the both-candidates obligation),
gate 565 (lens `ρ = ±1/9`, the `Z/9` generator), gate 557 (T1 circle rho
`−q/3` ξ-normalized; T2 the exact product-tower mechanism; T4 the coefficient
formula), gates 560/565 (the committed content's zero census on `BZ₃`),
sc.555 (the full-`W` branchings `(65,50,23)`), sc.221 PART A/B (abelian
Wilson forced, `v+c` fusion), `prop:MW`, the K5 guard verbatim.

## 0. The adjudicated statement, stated precisely

The open item is the INTERNAL-SYMMETRY (Dai–Freed/SPT) layer: does the
committed 4d content — `3×16 ⊕ 2×45` with its fused `Z/3` charge structure
`N = (65, 50, 23)` under the canonical abelian Wilson line, deck group `T*`,
`(7,7)` MW reality — carry a non-trivial anomaly phase on any class of
`Ω̃^spin_5(B(T*×G_SM))`? The corpus committed the index/η-inflow layer
(sc.160/189: compensated) and left the full bordism classification open.
Stages 1–2 exhibited the `T*` side; this gate assembles the full background
group in range, evaluates the committed content on EVERY committed-background
generator, and adjudicates.

## 1. The decomposition (assembled in T2)

`Ω̃^spin_5(B(T*×G)) = Ω̃^spin_5(BT*) ⊕ [smash sector] ⊕ Ω̃^spin_5(BG)`:

- **`T*`-part** (exhibited, 566/567): `Z/9 ⊕ (2-part of order 4)`.
- **Mixed (smash) part** (computed here by Künneth + starved differentials):
  `H̃₅(BT*∧BG; Z)` concentrated in the `t = 0` row ⟹ extension-free:
  `(Z/3)³` (deck × {SU(3), SU(2), c₁²-instanton}) `⊕ Z/24`
  (deck-`[S³/T*]` × `U(1)`-flux `[S²]`). Gauge homology inputs are the
  standard product tables (named [ASSERT], X6 grade).
- **Pure-gauge part**: `Ω^spin_5(BG_SM) = 0` (all four global forms) and
  `Ω^spin_5(BSpin(10)) = 0` — **the one imported-group [ASSERT]** (named:
  García-Etxebarria–Montero 2018; Wan–Wang), quarantined: the adjudication
  sentence is phrased "modulo the standard pure-gauge layer". Nothing NEW
  rests on it: the corpus already commits perturbative gauge-anomaly freedom.

## 2. Frozen computations

- **T1 — the committed state tables.** The 16 and 45 as SM-multiplet lists
  with `(SU3, SU2, 6Y, fused-q)` tags, BOTH Wilson orientations (the
  `ω ↔ ω̄` swap moves the lepton-singlet assignments); anchors that must
  reproduce committed numbers: per-16 counts `(5,10,1)`, per-45
  `(25,10,10)`, full-`W` `(65,50,23)` (555/557); `Σ6Y = 0` per multiplet
  set; `Σ(6Y)² = 120` per 16, `480` per 45; Dynkin totals = embedding-index
  anchors `T_{SU3}(16) = T_{SU2}(16) = 4 = 2·2`, `T_{SU3}(45) =
  T_{SU2}(45) = 16 = 8·2`.
- **T2 — THE NATURALITY THEOREM (the gate's key structure).**
  (i) COMPUTED: every 1-dim `T*`-character kills `Q8` (labels ≡ 0 on `Q8`).
  (ii) COMMITTED INPUT (named): the content's internal `T*`-structure is
  exactly the fused 1-dim characters — the Wilson line is canonically
  ABELIAN (`Ab(T*) = Z/3` forced, 221 PART A; `v+c` fusion, 221 T15).
  (iii) ⟹ the content-twist factors through `p: T* → Z/3` ⟹ by naturality
  of the η/Dai–Freed pairing, `θ_content = θ^{BZ₃} ∘ p_*` on the whole
  `T*`-sector. (iv) ARITHMETIC: `p_*` kills all 2-torsion (target `Z/9`
  odd) ⟹ **the committed content's anomaly phase is trivial on the ENTIRE
  2-part — including the `(4,1)` class that no committed functional can
  even detect, and on both candidate extensions (the 567 obligation is
  discharged STRUCTURALLY).** The `(7,7)` MW reality's only 5d home was
  this 2-torsion layer ⟹ its bordism clause is VACUOUS for the committed
  content (T5 states this sharply).
- **T3 — the `T*` 3-part census.** The content phase on the `Z/9`
  GENERATOR `[L(3;1,1,1)]` (565): `Σ_q N_q·ρ₅(q) = (50 − 23)/9 = 3 ∈ Z` ⟹
  phase trivial on the generator ⟹ on all of `Z/9`. Cross-checks: the
  `(1,4)`-functional `Â(K3)·Σ N_q·ρ_circle(q) = 2·(−96/3) = −64 ∈ Z`;
  `Σ q·N_q = 96 ≡ 0 mod 3`; `N₁ − N₂ = 27 ≡ 0 mod 3` (the X2 linkage:
  everything traces to `3 | content`).
- **T4 — the four mixed censuses** (both orientations; the 557 T2 product
  mechanism: `η₅ = Σ_q ρ(q-twist)·ind_q(4d factor)`):
  - `SU(3)`-instanton: `C = −(1/3)Σ_q q·T_q^{SU3} mod 1`. Scout: per-16
    `Σq·T = 3`, per-45 `9` ⟹ total `27 ≡ 0`.
  - `SU(2)`-instanton: same shape. Scout: `3`/`9` ⟹ `27 ≡ 0`.
  - `U(1)`-flux (the NEW `Z/24` deck×flux class, representative
    `S³/T* × S²(c₁ = 1)`): `C = Σ_q S_q·ρ_ξ(χ_q) mod 1` with
    `S_q = Σ_{sector q} 6Y` and `ρ_ξ = (0, 1/3, 1/3)` (567). Scout:
    per-16 `(S₁+S₂)/3 = 6`, per-45 `0` ⟹ `18 ∈ Z` ⟹ trivial.
  - `c₁²`-instanton: `C = −(1/3)Σ_q q·[Σ(6Y)²]_q · (unit) mod 1` (unit
    caveat declared: zero-ness is normalization-independent). Scout:
    per-16 `54` (or `90` in the other orientation), per-45 `270` — all
    `≡ 0 mod 3`.
- **T5 — assembly + the MW statement + the adjudication.** If every
  computed sector is trivial: **NO GLOBAL OBSTRUCTION** — the open item
  resolves (modulo the quarantined pure-gauge assert), and a candidate
  replacement sentence for the monolith's Anomalies remark is PRINTED as a
  PROPOSAL (author decision; no edit).

## 3. Hand scout (disclosed)

All censuses computed by hand land at ZERO in both orientations (values
27, 27, 18, ≡0-mod-3 as above) — the week's compensation pattern, and the
X2 linkage again: every zero traces to `3 | (content multiplicities)`.
Prediction: Exit 1 at ~90%. The residual 10%: a state-table error my
anchors would catch (Exit 3), or a genuine surprise in the 45-sector
bookkeeping (Exit O — the prize-kill). I record that the obstruction
outcome has a REAL kill-path here: the census values are computed integers
mod 3; any single nonzero fires K2.

## 4. Pre-registered kills

- **K1 (voids).** Any anchor fails: counts, `Σ6Y`, `Σ(6Y)²`, Dynkin
  embedding-index totals, or the (65,50,23) regression.
- **K2 (THE PRIZE-KILL — OBSTRUCTION FOUND).** Any census value ≠ 0 ⟹
  **Exit O**: an obstruction candidate. Per the 560 idiom it must be
  adversarially re-attacked IN-SESSION (registration against my own
  result) before being reported as real. A confirmed obstruction would be
  an inconsistency of the committed vacuum — the largest possible finding,
  and the least likely.
- **K3 (voids).** The naturality chain breaks: some 1-dim character fails
  to kill `Q8` (contradicts the character table), or the committed-input
  citation is wrong (the Wilson line NOT abelian — contradicts 221 PART A).
- **K4 (voids).** The smash/Künneth bookkeeping fails its own census.
- **K5 (verbatim).** No bordism group imported or asserted EXCEPT the
  quarantined pure-gauge [ASSERT] (named, standard, nothing new rests on
  it). The `T*`-side and mixed-side groups are 566/567/this-gate exhibits.

## 5. Declared exits

- **Exit 1 — NO OBSTRUCTION; THE OPEN ITEM RESOLVES.**
- **Exit O — OBSTRUCTION CANDIDATE (K2):** mandatory in-session
  adversarial follow-up before any claim.
- **Exit 3 — MACHINERY.**

## 6. What this gate does NOT do

- No monolith edit (a candidate sentence is PROPOSED only — author
  decision, per the standing rules).
- No MW-descent derivation (stage 4's subject; the rails stand).
- No D-block consequence; the mod-3 declaration is NOT made; strong CP
  untouched; no prediction-row change.
- The pure-gauge layer is asserted (named), not exhibited — the
  adjudication sentence carries that qualifier explicitly.

*(Everything above this line was written before the script was run.)*

---

## 7. Results (2026-08-11; script 568, **13/13 computed + 5 asserted, first run**)

**VERDICT: EXIT 1 — NO OBSTRUCTION; THE OPEN ITEM RESOLVES** (modulo the
quarantined pure-gauge assert). Every hand-scout prediction held; every
census landed at zero in BOTH Wilson orientations.

### 7.1 The tables and anchors (T1)

Counts `(5,10,1)` / `(25,10,10)` / `(65,50,23)`; `Σ6Y = 0`;
`Σ(6Y)² = 120/480`; Dynkin embedding-index anchors
`T_{SU3}(16) = T_{SU2}(16) = 4 = 2·2`, `T(45) = 16 = 8·2` — all reproduce,
both orientations.

### 7.2 THE NATURALITY THEOREM (T2) — the gate's structural core

Every 1-dim `T*`-character kills `Q8` (computed); the committed content's
internal structure is exactly the fused 1-dim characters (canonical ABELIAN
Wilson holonomy — committed input, named); hence
**`θ_content = θ^{BZ₃} ∘ p_*`** on the whole `T*`-sector, and `p_*` kills
all 2-torsion (`gcd(2^k, 9) = 1`) ⟹ **the content's phase is trivial on the
ENTIRE 2-part — the `(3,2)` and `(4,1)` classes, the degree-4 `Z/2`, and
BOTH candidate extensions.** 567's both-candidates obligation is discharged
structurally, not case-by-case.

### 7.3 The censuses (T3/T4)

- `Z/9` generator `[L(3;1,1,1)]`: `Σ N_q ρ₅(q) = (50−23)/9 = 3 ∈ Z` ⟹
  trivial on all of `Z/9`. Cross-checks: `(1,4)`-functional `= −64 ∈ Z`;
  `Σ q N_q = 96 ≡ 0`; `N₁ − N₂ = 27 ≡ 0` (the X2 linkage).
- Mixed sector (exhibited `(Z/3)³ ⊕ Z/24`, t = 0 row, extension-free):
  `SU(3)`: `Σq·T_q = 27 ≡ 0`; `SU(2)`: `27 ≡ 0`; `U(1)`-flux (the NEW
  `Z/24` deck×flux class): `(S₁+S₂)/3 = 18` resp. `0` ⟹ trivial; `c₁²`:
  `810` resp. `1674`, both `≡ 0 mod 3`. All four vanish in both
  orientations.
- Pure gauge: `0` (the ONE imported group, quarantined, named:
  García-Etxebarria–Montero 2018; Wan–Wang 2019).

### 7.4 The MW statement (T5)

The `(7,7)` Majorana–Weyl reality's only possible degree-5 bordism home is
the 2-torsion layer; the committed content is `Q8`-blind ⟹ **the MW clause
of the open item is VACUOUS at the 5d bordism level for the committed
content** — its real work remains the committed perturbative `Tr(γ₁₅)`
statement (`prop:MW`).

### 7.5 The proposal (AUTHOR DECISION — not applied)

A candidate replacement sentence for the monolith's Anomalies remark is
printed in the certificate output (classification exhibited; content phase
trivial everywhere; MW clause vacuous at this level; scripts 566–568). No
monolith edit was made.
