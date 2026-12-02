# The 13D boundary-term scout (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 557 — 2026-08-11 (13D tangential boundary reduction, stage 1 of 3)**
**Certificate:** `scripts/557_boundary_term_scout.py`
**Consumes:** g.556 (the criterion: one mod-3 `(1,4)` coefficient decides the
D-block; candidate split; φ = inversion), g.553 (the exhibited
`Ω̃^spin_5(BZ₃)`, K5 guard), g.554 (P-D: conjugation-odd, energy-valued,
matching type), g.555 (full-`W` branchings; `ΔΦ = 292/3`), sc.221 (guard (v);
PART B v+c fusion; PART C pump rigidity), `thm:regular-z3-k3` (per-sector
spin-c units), sc.216–219/223 (transported-Wick/APS/collar machinery;
`𝒥₊ = U₊K` real structure), `lem:brst-determinant-line-quotient` (ghost
cancellation), g.542 (sum-charge blindness pattern), g.523 (divisibility
`n₁+n₂ ≡ 0 mod 3`).

## 0. The question

Stage 1 of the commission "compute the boundary reduction of the 13D
tangential blocks far enough to read off the `(1,4)` coefficient mod 3".
This gate does NOT derive the coefficient. It charts the space: within the
committed 13D tangential family (five-term collar operator; base `S³/T*` ⊗
fibre `F₀ = SL(4,R)/SO(4)` ⊗ conformal; deck/Wilson `Z₃`), identify the
candidate boundary terms of Chern–Simons/eta type that restrict non-trivially
to the 5d `BZ₃` sector, and compute each candidate's mod-3 coefficient CLASS
on the `(1,4)` generator `S¹_{Z₃} × K3`. **No selection is claimed** — which
candidate the committed transported-Wick/GHP structure actually produces is
gate 558's subject.

## 0b. HAND SCOUT — FULL DISCLOSURE (the 523/473 idiom)

A hand analysis preceded this registration and is disclosed in full; the
certificate must recompute everything and wins on any conflict:

1. The circle rho for `Z₃` characters appears to be exactly
   `ρ(q) = −q/3 mod 1` (Hurwitz-zeta value `η(0) = 1 − 2a` at `a = q/3`,
   kernel term at `q = 0`), conjugation-ODD — the 5d counterpart of the
   conjugation-EVEN 3d ledger `ρ₁ = ρ₂ = −4/3` (g.556's `u^k` unification).
2. Eta on `S¹_c × K3` factorizes: non-zero K3 modes pair `±`, only the
   `ind(D_{K3})` chiral zero modes carry the circle eta ⟹ every candidate
   coefficient has the form **`C = −Σ_q q · m_q · I_q mod 3`** (units `1/3`;
   sign = orientation convention; conjugation flips `C → −C`, so the
   invariant statement is the class `{C, −C}`, and "selects" ⟺ `C ≢ 0`).
3. Consequences the certificate must confirm or refute:
   - regular per-sector assembly `(m_q, I_q) = (1, 1)` for `q = 0, 1, 2`:
     `C ≡ −(0+1+2) ≡ 0` — BLIND (the g.542 sum-charge pattern);
   - pump rigidity (221 PART C) forces `I₁ = I₂` ⟹ ANY assembly that sums
     conjugate sectors with equal weights is blind;
   - fixed primitive sector `v`: `C = −v ≡ ±1 ≢ 0` — SELECTS either sign;
   - full-`W` physical content `N = (65, 50, 23)`: `Σ q·N_q = 96 ≡ 0` AND
     `N₁ − N₂ = 27 ≡ 0 mod 3` ⟹ BLIND (mirror and trivial likewise; expect
     per-block 16s: `9 ≡ 0`, 45s: `18 ≡ 0`);
   - `𝒥₊`-real (metric-fluctuation/conformal) blocks have `m_q = m_{−q}` ⟹
     `C ≡ 0` — the σ-density candidate is blind AS COMMITTED even though its
     bare class `−(−16) ≡ 1` would select if attached to one unit charge;
   - ghost blocks cancel in the determinant line (BRST doublets) — blind;
   - bare `Â(K3) = 2` attached to one unit charge would give `C ≡ 1` —
     selects in class; whether any committed block realizes that attachment
     is NOT decided here.

## 1. Frozen tests

- **T1 — the circle rho, EXHIBITED (K5 idiom).** Spectrum
  `λ_n = n + a` of `−i d/dθ − a` on the oriented unit circle;
  `η(0) = ζ_H(0, a) − ζ_H(0, 1−a) = 1 − 2a` for `0 < a < 1`, verified TWO
  independent ways: (i) the exact Abel/heat-smoothed sum
  `Σ sign(λ) e^{−t|λ|} = [e^{−ta} − e^{−t(1−a)}]/(1 − e^{−t}) → 1 − 2a`
  numerically as `t ↓ 0`; (ii) the exact rational endpoint values. Kernel:
  `h = 1` at `a = 0`, else `0`; `η̃ = (η + h)/2`;
  `ρ(q) := η̃(q/3) − η̃(0) = −q/3` exactly; checks: conjugation-odd
  (`ρ(1) + ρ(2) ≡ 0 mod 1`), order 3 (`3ρ(q) ≡ 0 mod 1`), consistency with
  the exhibited group's `Z/3` at `(1,4)`.
- **T2 — the product factorization, EXHIBITED at model level.** Finite chiral
  model `D_4 = [[0, T†], [T, 0]]` with tunable `ind = dim ker T − dim ker T†`
  ∈ {1, 2}; product operator on (truncated circle) × (model): verify exactly
  that (i) every `±μ` pair of non-zero model modes contributes zero eta,
  (ii) the total eta equals `ind × η_{S¹}(a)` with the chirality sign
  convention declared, (iii) the REDUCED (relative to `a = 0`) value equals
  `ind × ρ(q)` — kernel bookkeeping included.
- **T3 — the committed K3 densities, RECOMPUTED.** `σ = −16` from
  `E₈(−1)² ⊕ 3H` (leading-minor positivity of the E₈ Cartan; H hyperbolic);
  `Â = −σ/8 = 2`; per-sector spin-c `(c_k² − σ)/8 = (4·(−2) + 16)/8 = 1` for
  ALL `k` (committed `c_k = 2u_k`, `u_k² = −2`), sum 3; `χ = 2 + b₂ = 24`
  (`b₂ = 2·8 + 3·2 = 22`); the mixed-root norm split `(−4/3, −2/3)` sums to
  `−2` (221 T24 anchor). PUMP-RIGIDITY ARITHMETIC: the per-sector vector
  `(1,1,1)` has `I₁ − I₂ = 0` ⟹ its conjugation-odd Fourier component is
  ZERO.
- **T4 — the coefficient formula, CERTIFIED.** From T1+T2:
  `C(content) = −Σ_q q·m_q·I_q mod 3` in units of `1/3` on the `(1,4)`
  generator; φ-oddness (`q → −q` gives `−C`); extension-independence (the
  `(1,4)` class generates an order-3 subgroup under BOTH `Z/9` and `Z/3⊕Z/3`
  — computed on both); pure-gravity blocks (`q = 0` throughout) contribute
  `0` to the REDUCED class, and `Ω^spin_5(pt) = 0` (from 553's ledger,
  re-run inline) kills the unreduced part.
- **T5 — THE CANDIDATE TABLE (the deliverable).** Compute `C` exactly for:
  (a) regular per-sector units; (b) fixed primitive sector `v = 1` and
  `v = 2`; (c) bare `Â` attached to one unit charge; (d) bare `σ` attached to
  one unit charge, AND the committed `𝒥₊`-even attachment; (e) ghost/Euler —
  BRST-doublet cancellation verified on an explicit conjugate-parity model
  pair, `χ ≡ 0` as bare class; (f) the full-`W` physical assembly from the
  555 branchings (SM, mirror, trivial; per-block 16s/45s), via
  `Σ q·N_q mod 3` and `N₁ − N₂ mod 3` separately. Census: selecting vs
  blind; the FORK stated.
- **T6 — consistency guards.** (i) 3d evenness vs 5d oddness recomputed side
  by side (`ρ₁ = ρ₂ = −4/3` from the T* class table vs `ρ(1) ≠ ρ(2)` on the
  circle); (ii) scope rail verbatim: a phase difference is not a selection;
  the A4 3d target `ΔΦ = 1/3` is NOT identified with the 5d coefficient;
  (iii) the 553 homology/AHSS regressions re-run inline (nothing imported);
  (iv) strong CP untouched; no monolith edit; the fixed-vs-summed fork NOT
  resolved here.

## 2. Kills / exits

- **K1 (voids):** T1's two computations of `η(0)` disagree, or T2's
  factorization fails at machine-exact level.
- **K2 (contradiction with 556):** every candidate computes `≡ 0 mod 3` —
  the 556 split was wrong; escalate to a machinery audit before any gate 558.
- **K3 (vacuity):** all candidates compute the SAME class — no fork, staging
  collapses; record and let 558 absorb stage 1.
- **Exit 1 — THE TABLE STANDS:** at least one selecting and one blind
  candidate; formula certified; fork sharp. Stage 2 (gate 558) inherits a
  well-posed target.
- **Exit 2 — K2. Exit 3 — K3. Exit 4 — machinery.**

## 3. Predictions (frozen)

- **P1** `ρ(q) = −q/3` exactly; odd; order 3.
- **P2** model eta `= ind × η_{S¹}` exactly; reduced value `= ind × ρ`.
- **P3** the table: regular `≡ 0`; fixed-sector `≡ ∓1 ≢ 0`; charged-`Â`
  `≡ 1`; committed-σ blind by `𝒥₊`-evenness (bare charged-σ `≡ 1`); ghosts
  cancel; full-`W` assemblies `≡ 0` via BOTH `Σ q·N_q ≡ 0` and
  `N₁ − N₂ ≡ 0` (16s: 9, 45s: 18).
- **P4 → Exit 1**, with the fork = {fixed-primitive-sector: selects} vs
  {every committed summed/even assembly: blind}, and the charged-`Â`/σ
  classes selecting in principle but with NO committed attachment exhibited.

## 4. What this gate does NOT do

No candidate is selected; no inflow mechanism is claimed; the coefficient is
NOT derived (stage 2); no ledger item changes status; no monolith edit; K5
honoured (all bordism-level facts exhibited inline or re-run from 553's own
machinery).

*(Everything above this line was written before the script was run.)*

---

## Results (2026-08-11; script 557, **30/30 computed + 3 asserted — EXIT 1**)

**THE CANDIDATE TABLE STANDS.** P1, P2, P4 held exactly; P3 held in every
`≡ 0 mod 3` claim, with one hand-scout arithmetic slip in a parenthetical
(disclosed below).

### The formula (certified)

On the `(1,4)` generator `S¹_{Z₃} × K3`, every eta-type candidate evaluates
to
> **`C = −Σ_q q·m_q·I_q mod 3`** (units `1/3`),

from the exhibited circle rho `ρ(q) = −q/3` (two independent computations,
quadratic convergence) and the exhibited product factorization
`ρ_5d = ind × ρ(q) mod 1` (two chiral models, both charges, kernel
bookkeeping at `a = 0` included). φ-odd on every table row;
extension-independent (order-3 subgroup under both `Z/9` and `Z/3⊕Z/3`);
pure-gravity (`q = 0`) blocks contribute 0 and `Ω^spin_5(pt) = 0` kills the
unreduced part.

### The table

| candidate | `C mod 3` | status |
|---|---|---|
| (a) regular per-sector units `(1,1,1)` | 0 | BLIND (g.542 sum-charge pattern) |
| (b) fixed primitive sector `v = 1` / `v = 2` | 2 / 1 | **SELECTS** (conjugate pair `{1,2}`) |
| (c) bare `Â(K3) = 2` on a unit charge | 1 | selects in class; **no committed attachment exhibited** |
| (d) bare `σ = −16` on a unit charge | 1 | selects in class; committed `𝒥₊`-even attachment is **0** |
| (e) ghost/Euler, unit charge | 0 | BLIND (`χ = 24 ≡ 0`; BRST doublets cancel independently) |
| (f) full-`W` SM / mirror / trivial | 0 / 0 / 0 | BLIND (`Σ q·N_q = 96, 123, 0` all `≡ 0` AND `N₁−N₂ = 27, −27, 0` all `≡ 0`) |

Key structural facts: **pump rigidity (221 PART C) makes the per-sector
index vector `(1,1,1)`, whose conjugation-odd Fourier component is ZERO** —
every uniform conjugate-sector sum is blind; the `𝒥₊`-real metric/conformal
blocks have `m_q = m_{−q}` — blind; the physical full-`W` content is blind
through BOTH invariants (per-block: each 16 carries asymmetry 9, the 45s'
asymmetry is exactly 0).

### Hand-scout slip (P3 parenthetical)

The frozen P3 guessed the 27 splits as "16s: 9, 45s: 18". Computed: each
single 16 carries 9 (`3 × 9 = 27` total) and the 45s' asymmetry is **0
exactly** (`n45 = (25,10,10)`). Every `≡ 0 mod 3` claim in P3 holds; the
split guess was wrong; the certificate wins.

### Probe defects found on the first run (all fixed before this section)

Four label-vs-computation mismatches, all in my own probes, none touching
content: (i) the ghost check computed `X − X = 0` — vacuous, replaced by an
`[ASSERT]` to `lem:brst-determinant-line-quotient` plus a real arithmetic
leg (`χ = 24 ≡ 0`, which would fail for 22/23); (ii) candidate (e) was
encoded with multiplicity 0 (blind by construction) — now unit-charge;
(iii) T4a claimed φ-oddness "on all candidates" while testing only a probe —
now T5h checks every row; (iv) T6b hardcoded the homology pattern — now
recomputed from the resolution. First-run 29/29 → final 30/30; no verdict
changed.

### The fork (gate 558's subject)

Does the committed transported-Wick/GHP boundary reduction produce the
**fixed-primitive-sector** object (selects, `C ∈ {1,2}`) or a **summed/even
assembly** (blind, `C = 0`)? The corpus pulls both ways:
`def:global-SA-det-moduli` + `prop:aps-family-not-compulsory` (the
determinant-active problem fixes ONE primitive sector; the regular family is
NOT compulsory there) vs `thm:cover-family`/`A_reg` (the physical content
realizes all three sectors). NOT resolved here. Next: script 558.

*(Addendum 2026-08-11, later same session: gate 560 resolved the fork —
every COMMITTED reading lands on the blind side; the selecting candidates
carry no committing anchor. This gate is reading-agnostic and stands in
full; its formula and table are the machinery of 560's census.)*
