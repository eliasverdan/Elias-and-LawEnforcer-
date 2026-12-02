> # RETRACTED 2026-08-11 — the Exit-1 verdict only (by gate 560, same session).
> The claim "the (1,4) coefficient is non-zero mod 3, DERIVED" is withdrawn:
> the content assignment `(v, 1, 1)` in T4 took the per-sector unit from the
> AUXILIARY sector-family ledger (`thm:regular-z3-k3` — "a family ledger…
> does not assert"), while the committed determinant problem's line is
> `L_idx` (`c₁² = 8`, index **3** at one character, `thm:austermann-k3-index`
> + `prop:character-confinement`) — which computes `C = −3v ≡ 0`. Gate 560's
> census: EVERY committed reading (regular branch, inert branch, completed
> line, full-`W`) computes **0**; the non-zero readings carry no committing
> anchor. The gate's T1 anchors, T2 transparency loop, T3 tower census, and
> T5 exclusion sweep all STAND and are reused by 560. See §Correction below
> and `INFLOW_ADVERSARIAL_GATE_v94.md`.

# The 13D tangential boundary reduction (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 558 — 2026-08-11 (13D tangential boundary reduction, stage 2 of 3 —
THE reduction gate)**
**Certificate:** `scripts/558_tangential_boundary_reduction.py`
**Consumes:** g.557 (the candidate table + the formula
`C = −Σ_q q·m_q·I_q mod 3`; the fork), g.556 (the criterion), g.553 (K5;
the exhibited group), g.554 (P-D), sc.221 (PARTS A–C: internal admissibility,
v+c fusion, pump rigidity, gap census; guard (v)), sc.218
(endpoint-defect identity), sc.223 (`𝒥₊` maps sector `v` to sector `−v`),
`thm:regular-z3-k3` (per-sector spin-c unit), `def:global-SA-det-moduli`
clause (ii) (FIXED primitive boundary character; `ℓ_W^{±1}` glue
equivalence, `thm:boundary-character-glue`), `prop:aps-family-not-compulsory`
(inversion-invariant weights are `(a,b,b)`; the regular sum is NOT forced in
the determinant problem), `prop:regular-pushforward-obstruction` (a sum over
flat backgrounds = superselection sectors, not one Hilbert space),
`thm:lorentzian-causal-relative-determinant-measure` /
`eq:lorentzian-aps-zeta-equality` (the committed bulk phase = APS/zeta
determinant + `iπη_rel/2`), `lem:E6-spinc-rho-fractional` +
`lem:exact-eta-ledger` (the committed fractional phase), sc.189
(APS transparency).

## 0. The question and the DECLARED REDUCTION DEFINITION (frozen)

g.556's criterion: the D-block closes by inflow iff the 13D tangential
sector's boundary term carries a `(1,4)`-coefficient `≢ 0 mod 3`. Gate 557
reduced every eta-type candidate on the `(1,4)` generator to
`C = −Σ_q q·m_q·I_q mod 3` and left ONE fork: fixed-primitive-sector
(selects) vs summed/even assembly (blind).

**Declared definition of the reduction (frozen now, before evaluation).**
The committed 13D structure's only `Z₃`-coupled boundary phase is the
determinant line's APS eta/Chern–Simons term
(`eq:lorentzian-aps-zeta-equality`). The *inflow functional* is that phase
read as a function of the flat `Z₃` background (the Dai–Freed reading — the
background is the argument, exactly as in g.553's framework); its
`(1,4)`-coefficient is its response on `S¹_{Z₃} × K3` at unit holonomy, i.e.
`C` of the content the committed structure installs on that geometry. The
gate DERIVES that content from committed theorems — it does not choose from
557's list. If the committed theorems do not determine the content, that is
exit K3 (underdetermination), not a licence to pick.

## 0b. HAND SCOUT — FULL DISCLOSURE (the 523/473 idiom)

The reading pass behind this registration produced the following analysis;
the certificate must confirm or refute each leg, and wins on conflict:

1. `def:global-SA-det-moduli` (ii) FIXES one primitive non-trivial boundary
   character per determinant problem, with the two signs `ℓ_W^{±1}`
   equivalent glue choices. The committed content at fixed background is the
   per-sector spin-c unit `(q, m, I) = (v, 1, 1)` ⟹ `C(v=1) = 2`,
   `C(v=2) = 1` — the conjugate pair `{1, 2}`, **`≢ 0` under EITHER glue
   choice**. Non-vanishing is glue-independent; the sign is the glue
   convention.
2. The summed alternative `(1,1,1)` (⟹ `C = 0`) is the superselection sum:
   `prop:regular-pushforward-obstruction` says a sum over flat-bundle
   backgrounds produces a DIRECT SUM OF SUPERSELECTION HILBERT SPACES — it
   is not the effective action's phase at any background, and
   `prop:aps-family-not-compulsory` says nothing in the determinant problem
   forces it.
3. The `𝒥₊`-evenness worry dissolves the same way: sc.223's real structure
   maps the sector-`v` object to the sector-`(−v)` object — evenness is a
   statement about the superselection SUM, not about either committed
   fixed-background object.
4. Every inversion-invariant weight assignment `(a, b, b)`
   (`prop:aps-family-not-compulsory`'s invariant form) gives
   `C = −3b ≡ 0`: **an inflow coefficient can be non-zero ONLY by fixing
   one primitive sector** — the corpus's fixed-character branch is exactly
   that.
5. The physical full-`W` assembly `(65, 50, 23)` is the BOUNDARY-anomaly
   side of a matching condition, not the bulk term; its blindness (557)
   is consistent, not contradictory.
6. On the 5d sector the reduction is CROSSING-FREE: the fused deck towers
   are gapped at `3/2` and the deck pump norm is `1/3 < 3/2` (221 PART C)
   ⟹ `sf = 0` along the Wick path ⟹ the boundary term is pure eta/CS — no
   spectral-section packet residue contaminates the coefficient.
7. Expected verdict: **`C ∈ {1, 2} ≢ 0 mod 3, DERIVED** (as a conjugation
   class; the residual `±` is `thm:boundary-character-glue`'s convention,
   which decides WHICH conjugate vacuum matches, not WHETHER the condition
   separates).

## 1. Frozen tests

- **T1 — anchors (the committed structure is what the derivation says).**
  Monolith regressions: (i) clause (ii)'s fixed primitive character +
  `ℓ_W^{±1}` glue equivalence; (ii) `prop:aps-family-not-compulsory`'s
  `(a,b,b)` invariant-weight statement and non-compulsion verdict;
  (iii) `prop:regular-pushforward-obstruction`'s superselection sentence;
  (iv) `eq:lorentzian-aps-zeta-equality` (the committed phase);
  (v) sc.218/221 caveat lines (guard (v) is the debt being paid, still
  present); (vi) sc.223's conjugate-sector mapping statement.
- **T2 — the committed fractional phase, recomputed, and the integrality
  loop.** The 3d eta ledger `(167/144, −25/144, −25/144)`; `ρ_3d = −4/3`;
  the APS transparency `(2v)²/8 − ρ/2 = −2/3 + 2/3 ≡ 0 mod Z`
  (`lem:E6-spinc-rho-fractional`, sc.189) ⟹ the per-sector CAP index is an
  INTEGER ⟹ the per-sector K3 unit `I = 1` is an integer ⟹ `C` is
  well-defined in `Z/3`. (The consistency loop: transparency is exactly
  what makes the 5d coefficient well-posed.)
- **T3 — the reduction is crossing-free (the 218 machinery at the
  boundary).** Recompute the fused-tower gap census from the exact
  `S³/T*` machinery (quaternion T*, Chebyshev characters, the committed
  degeneracy formula): every fused sector gapped with `|λ| ≥ 3/2`; deck
  pump norm `≤ 1/3 < 3/2` (Weyl bound + numeric witness) ⟹ `sf = 0` on the
  reduction path (endpoint-defect identity, sc.218) ⟹ the boundary term is
  PURE eta/CS: no crossing-packet determinant enters the coefficient.
- **T4 — THE COEFFICIENT.** The fixed-background response on
  `S¹_{Z₃} × K3`: content `(v, 1, 1)` for glue `v = 1` and `v = 2`:
  `C(1) = 2`, `C(2) = 1`; the conjugation class `{1, 2}`;
  **`C ≢ 0 mod 3` under BOTH glue choices** (the invariant statement);
  φ-odd; extension-independent (557 T4b re-run); the functional
  `h ↦ −v·h/3 mod 1` is a homomorphism on `Z/3` (linearity in the
  background class — the Dai–Freed structure).
- **T5 — the zero-routes each excluded by a NAMED committed theorem, with
  the arithmetic recomputed.** (i) regular sum `(1,1,1)` → `C = 0`, excluded
  as the-functional's-value by superselection
  (`prop:regular-pushforward-obstruction`); (ii) ALL inversion-invariant
  weights `(a,b,b)` → `C = −3b ≡ 0` for every `(a,b)` in a sweep — the
  glue equivalence identifies the two fixed-sector DESCRIPTIONS, it does
  not average them (the average IS the superselection object);
  (iii) `𝒥₊`-evenness applies to the sum only (sc.223 anchor);
  (iv) the full-`W` boundary assembly `(65,50,23)` → `0` (regression) and
  is scope-excluded (it is the matching's other side).
- **T6 — guards.** The 5d coefficient is NOT identified with any 3d
  invariant (`ΔΦ = 1/3` stays a separate object; the 3d ledger is
  conjugation-even, the 5d class odd — recompute both); strong CP
  untouched; the A5/A4/I3 target confrontation DEFERRED to gate 559; no
  monolith edit; K5 honoured.

## 2. Kills / exits

- **K1 (voids):** any T1 anchor or T2/T3 recomputation fails.
- **K2 (the absolute negative):** a committed theorem forces the
  functional's content to be inversion-invariant `(a,b,b)` ⟹ `C ≡ 0`;
  the D-block is irreducible against the matching class too — the
  specification theorem gains its final entry.
- **K3 (underdetermination):** the committed theorems determine NEITHER
  the fixed-background nor the summed reading ⟹ the coefficient is a NEW
  irreducible mod-3 datum; record the sharpened irreducibility (closure =
  one bit), not a closure.
- **K4 (scope):** the coefficient cannot be separated from the 3d ledger
  (the objects will not decouple) ⟹ machinery, not physics.
- **Exit 1 — THE COEFFICIENT IS `≢ 0 mod 3`, DERIVED** (conjugation class
  `{1, 2}`; residual freedom = the glue sign, which selects WHICH vacuum
  matches). The g.556 criterion is MET by the committed structure; the
  D-block matching conditions become statable — gate 559.
- **Exit 2 — K2. Exit 3 — K3. Exit 4 — K1/K4.**

## 3. Predictions (frozen)

- **P1** all six T1 anchors hold.
- **P2** the transparency loop closes: per-sector integrality ⟺ `C`
  well-posed in `Z/3`.
- **P3** the gap census reproduces `(2,0,0,0,0,6,8)` at `s = 0` and gaps
  `≥ 3/2` in all three fused sectors; pump bound `1/3 < 3/2`; `sf = 0`.
- **P4** `C(v=1) = 2`, `C(v=2) = 1`; both `≢ 0`; homomorphism in `h`.
- **P5** every `(a,b,b)` sweep value `≡ 0`; the four zero-routes are
  excluded by their named theorems.
- **P6 → Exit 1.**

## 4. What this gate does NOT do

It does not claim the physics ADOPTS the matching condition (no mechanism
claim — P-D's condition becomes STATABLE, which is 559's subject); it does
not resolve the glue sign (a convention, flagged); it does not identify the
5d coefficient with any 3d invariant; it does not edit the monolith or any
ledger row; it does not touch strong CP, the M-block, or any do-not-reopen
item.

*(Everything above this line was written before the script was run.)*

---

## Results (2026-08-11; script 558, **26/26 computed + 4 asserted — EXIT 1**)

**THE (1,4) COEFFICIENT IS NON-ZERO MOD 3, DERIVED.** All six predictions
held; no kill fired; first run.

> **`C = 2` (glue `v = 1`) / `C = 1` (glue `v = 2`) — the conjugation class
> `{1, 2}`, non-zero under BOTH glue choices.** The `±` is
> `thm:boundary-character-glue`'s convention; non-vanishing is
> glue-independent.

### The derivation (no step chosen from a list)

1. **T1 (7 anchors):** the committed `Z₃`-coupled boundary phase is the
   determinant line's `iπη_rel/2` term in the FIXED-primitive-character
   branch (`def:global-SA-det-moduli` (ii), `ℓ_W^{±1}` glue equivalence,
   `eq:lorentzian-aps-zeta-equality`); `prop:aps-family-not-compulsory`
   (invariant weights `(a,b,b)`; sum not forced);
   `prop:regular-pushforward-obstruction` (background sum = superselection);
   sc.223 (conjugation maps sector `v` to `−v`); guard (v)'s debt line
   still present.
2. **T2:** the exact ledger `(167/144, −25/144, −25/144)`; `ρ_3d = −4/3`;
   APS transparency `−2/3 + 2/3 ≡ 0` ⟹ **the per-sector cap index is an
   integer ⟹ the coefficient is well-posed in `Z/3`** (the transparency
   result is exactly what makes the 5d question well-defined).
3. **T3:** exact `S³/T*` tower census (quaternion T*, Chebyshev
   characters): committed `s = 0` degeneracies `(2,0,0,0,0,6,8)`
   reproduced; fused gaps `[3/2, 9/2, 9/2]`; pump norm `1/3 < 3/2` ⟹
   `sf = 0` on the reduction path ⟹ **the boundary term is pure eta/CS —
   no crossing-packet contamination** (the 218 machinery, evaluated).
4. **T4:** the fixed-background response on `S¹_{Z₃} × K3` is the
   per-sector spin-c UNIT at the fixed character: `C(1) = 2, C(2) = 1`;
   homomorphism in the background class (Dai–Freed structure);
   extension-independent.
5. **T5:** every route to zero excluded by a NAMED theorem with the
   arithmetic recomputed: ALL inversion-invariant weights `(a,b,b)` give
   `C = −3b ≡ 0` (7×7 sweep) — **a non-zero coefficient REQUIRES fixing
   one primitive sector, which is exactly the committed branch**; the
   summed object is the superselection direct sum (not a phase at any
   background); `𝒥₊`-evenness applies only to that sum; the full-`W`
   boundary assembly `(65,50,23) → 0` is the matching's OTHER side.

### Scope (exact)

The one definitional step is frozen in §0: the committed phase read as a
functional of the flat `Z₃` background (the Dai–Freed reading). The gate
does NOT claim the physics adopts the matching condition (559's subject),
does NOT pin the glue sign (a convention of the same kind as the
B-convention `s = +1`), does NOT identify the 5d class with any 3d
invariant (the 3d ledger is conjugation-even; the 5d class odd — computed
side by side), and touches neither strong CP nor any do-not-reopen item.

**g.556's criterion is MET by the committed structure: the D-block matching
conditions become statable.** Sc.221's guard (v) debt, at the
one-coefficient scope 556 reduced it to, is PAID. Next: script 559.

---

## Correction (2026-08-11, gate 560 — same session)

The Exit-1 VERDICT above is **retracted** (banner at top). The error was in
T4's content assignment: `(v, 1, 1)` used the per-sector unit of the
AUXILIARY sector-family ledger, which the corpus itself does not commit as
the anomaly content (three anchors: "a family ledger… does not assert";
"the bulk selection of `c₁(L_idx)²` is a separate question"; the
`thm:austermann-k3-index` index space "not identified with copies of the
physical fibre"). The committed problem's own line `L_idx` has index 3 at
one character (`3χ_v`, character confinement) — `C = −3v ≡ 0` — and gate
560's full census finds **every committed reading computes 0**. What
stands from this gate: the seven T1 anchors, the T2 integrality loop, the
T3 crossing-free tower census, the T4 homomorphism/extension checks, and
the T5 exclusion sweep (all reused by 560). The corrected verdict lives in
`INFLOW_ADVERSARIAL_GATE_v94.md`: **`C ≡ 0` as committed; `≢ 0` requires
exactly one new mod-3 content declaration, which the corpus permits but
does not supply.** Guard (v)'s debt at the one-coefficient scope is still
paid — the answer is simply the other one.
