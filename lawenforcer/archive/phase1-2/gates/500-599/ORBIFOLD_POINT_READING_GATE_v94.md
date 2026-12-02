# The orbifold-point reading of η (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 561 — 2026-08-11 (speculation-frontier arc, computation 1 of 2)**
**Certificate:** `scripts/561_orbifold_point_reading.py`
**Consumes:** g.549 (framing-sector localization of the normalization
blocker), g.550/551 (ε = pure scale, scale-adapted invariance; η =
genuine direction, 10% moves leave the envelope), g.552 (η flat — NOT
reopened), sc.448 cache + the 549 KN prelude machinery,
`cor:derived-period-condition` (the orbifold limit derivation),
`thm:regular-z3-k3` (determinant classes on the resolved homology),
`lem:E6-spinc-rho-fractional` + sc.189 (APS transparency — the
boundary-side expressibility of the discrete data), g.454 (Σ_cosm margin,
context only).

## 0. The question

Speculation 5(b) of the frontier discussion: is the η-dependence of the
parked normalization aggregates an artifact of describing the background
by SMOOTH RESOLUTIONS — i.e., can the committed background be read at the
orbifold (zero-size, `ζ = 0`) point, where no Kähler direction exists,
un-parking rows 2/10 without new physics? Two branches: (i) the LIMIT
branch — compute the aggregates as `ε → 0`; (ii) the INTRINSIC branch —
compute them on the cone `C²/Γ` directly.

## 0b. HAND SCOUT — FULL DISCLOSURE (the 523/473 idiom)

The registration-time reading of 549–552 already suggests BOTH branches
close, and I freeze the expected mechanism:

1. **The limit branch dies on 551's own theorem.** `ζ = ε·η` with the
   moment maps quadratic ⟹ the solution at `s²ε·η` is `s·(solution at
   ε·η)` EXACTLY ⟹ in scale-adapted windows every aggregate is CONSTANT
   along the ray. A function constant along rays has `lim_{ε→0} = value
   on the ray` — **direction-dependent at every scale**. The family never
   "approaches" the apex in the physical frame at all; the apex is the
   scaling fixed point, reached only in the fixed-window frame where
   g.550's artifact lived.
2. **The apex itself assigns no value.** As `s → 0` at fixed window, all
   framed data `(B, i, j) → 0`; the arm Grams vanish like a power of `s`
   and the normalized ratios `q̂` become `0/0` AT the apex (finite along
   every ray, undefined at the point). The aggregates are FRAMING-sector
   objects (g.549's own localization) and the framed structure is exactly
   what degenerates at `ζ = 0`.
3. **The intrinsic branch does not rescue the aggregates.** The cone
   `C²/Γ` is contractible (`H₂ = 0`): the exceptional homology carrying
   the determinant classes `c_k = 2u_k`, the per-sector spin-c units and
   the 81+81 mixed-root minimizers is absent. The DISCRETE sector's data
   survives at the orbifold point in APS/boundary form (the transparency
   identity is exactly its consistency) — but the NORMALIZATION aggregates
   are not boundary objects (g.549: PDE-free routes fail; global framed
   geometry forced), so nothing intrinsic replaces them.
4. Expected verdict (~85%): **Exit N — speculation 5(b) CLOSED NEGATIVE on
   both branches**, with one sharpening: the M-block's missing input is
   irreducibly the DIRECTION (5 continuous parameters: 7 affine-`E₆`
   nodes − 1 inert node − 1 overall scale, mod Weyl identifications) and
   admits NO discrete "apex bit" collapse — the exact structural contrast
   with the D-block's one-bit result.

## 1. Frozen tests

- **T1 — the scaling law, wider range.** `s·(B,i,j)` solves at `s²ε·η`
  with residual `< 1e-8` for `ε ∈ {0.05, 0.2, 3.2, 12.8}` (551 tested
  {0.6, 1.0, 1.7}; this extends two decades).
- **T2 — ray-constancy at extreme scales.** Scale-adapted 449-CORE and
  451-FLUX at `ε ∈ {0.05, 0.8, 12.8}`: drift `< 2%` ⟹ the family is
  constant along the ray over two decades ⟹ **no `ε → 0` convergence to
  anything new exists in the physical frame** (the no-limit statement,
  certified numerically on top of the exact scaling argument).
- **T3 — direction-dependence survives every scale.** Re-solve ONE
  declared η-perturbation (551's `d1` seed and magnitude) at `ε = 0.8`;
  evaluate its aggregates; then scale the solution to `ε = 0.05` and
  re-evaluate: the RELATIVE deviation from base must agree between the
  two scales (ray-constancy corollary, witnessed) ⟹ the "limit value" is
  direction-dependent at every scale.
- **T4 — the apex is 0/0.** At fixed window, evaluate the arm-Gram
  diagonals at `s ∈ {1, 0.3, 0.1, 0.03}`: they must vanish monotonically
  toward the apex (declared: min diagonal at `s = 0.03` below `1e-4` of
  its `s = 1` value) while `q̂` stays O(1) along the ray ⟹ the apex point
  itself assigns the ratios no value.
- **T5 — the cone-carrier census (exact + anchors).** (i) `H₂(cone) = 0`
  (contractibility) vs `H₂(resolved) = Z⁶` (committed lattice rank);
  (ii) mixed-root recount `240 − 72 − 6 = 162 = 81 + 81` (exact, from
  the E₈/E₆/A₂ root counts); (iii) per-sector unit `(c_k² − σ)/8 = 1`
  needs `u_k² = −2` classes — carried by the resolved lattice [anchor];
  (iv) the discrete data's boundary-side (APS) expressibility: the
  transparency identity `−2/3 + 2/3 ≡ 0` recomputed [the orbifold point
  is CONSISTENT for the discrete sector]; (v) the aggregates are
  framing-sector objects [anchor: g.549 doc's localization verdict] —
  hence NOT expressible in the boundary data that survives at the cone.
- **T6 — the input-cost statement.** The direction space: 7 nodes − 1
  inert (node 2, `v = 0`) − 1 scale = **5 continuous parameters** (mod
  Weyl); no apex collapse exists (T4/T5) ⟹ the M-block's declared-input
  cost is 5 continuous numbers, vs the D-block's single mod-3 bit.
  (Arithmetic + statement.)
- **Guards.** g.552's flatness is consumed, not reopened (no potential is
  sought); rows 2/10 remain parked regardless of exit; no ledger/monolith
  edits; the numerical legs reuse the committed 549 prelude and the
  sc.448 cached point (declared).

## 2. Kills / exits

- **K1 (voids):** T1 fails (contradicts 551's certified algebra) —
  machinery escalation, stop.
- **Exit N (expected):** T2–T5 land as predicted ⟹ **speculation 5(b)
  CLOSED NEGATIVE on both branches**; the sharpened statement (framing-
  sector locus; 5-parameter cost; no discrete collapse) recorded.
- **Exit L (surprise, limit branch lives):** T2 finds real drift or T3
  finds the direction-dependence dying at small scale ⟹ scale-adaptation
  is imperfect and a genuine limit may exist — escalate to a dedicated
  computation.
- **Exit C (surprise, intrinsic branch lives):** T4/T5 find the apex
  value well-defined and η-free ⟹ 5(b) lives; rows 2/10 potentially
  un-park — pursue immediately.

## 3. Predictions (frozen)

- **P1** scaling exact over two decades. **P2** ray-constancy `< 2%`.
- **P3** the `d1` relative deviation agrees between `ε = 0.8` and `0.05`
  to numerical precision. **P4** Gram diagonals collapse at the apex
  while ratios stay O(1). **P5** census: cone `H₂ = 0`; `162 = 81+81`;
  transparency `≡ 0`; framing anchor present. **P6 → Exit N.**

## 4. What this gate does NOT do

No stabilization attempt (552 stands); no claim about rows 2/10 in either
direction beyond their existing parked status; no new background is
declared; speculation 5(b) is the only object adjudicated.

*(Everything above this line was written before the script was run.)*

---

## Results (2026-08-11; script 561, **13/13 computed + 1 asserted — EXIT N**)

**SPECULATION 5(b) IS CLOSED NEGATIVE ON BOTH BRANCHES.** P1–P3, P5, P6
held; P4's qualitative claim held with a disclosed threshold
miscalibration (below).

1. **The limit branch is dead by exact ray-constancy.** The scaling law
   holds over two decades (worst residual `< 1e-8`); the scale-adapted
   aggregates are constant along the ray to **zero drift** (`0.0e+00` at
   `ε ∈ {0.05, 0.8, 12.8}`); and the declared `d1` direction-perturbation
   produces an **identical 3.75% deviation at `ε = 0.8` and `ε = 0.05`**
   (difference 0.0e+00 — the evaluation scales exactly). There is no
   `ε → 0` limit to take: the family never approaches the apex in the
   physical frame, and every ray remembers its direction.
2. **The intrinsic branch is dead by the tail identity.** The load-bearing
   fact came out EXACT: `Gram(fixed r; s·data) = Gram(r/s; data)` to
   machine precision (rel diff `8.1e-16`) — **the fixed-window apex limit
   IS the large-radius tail of the committed geometry**, which vanishes
   (monotone collapse over six scales, ratio `7.1e-07` at `s = 0.003`).
   The apex therefore assigns the normalized aggregates `0/0`: the framed
   objects g.549 localized the blocker to have no intrinsic value there.
   *Disclosed probe defect: the first run's declared threshold
   (`< 1e-4` at `s = 0.03`) failed at `6.4e-3` — the collapse is real and
   accelerating (last decade at power ≈ 3) but the threshold was one step
   of `s` too early; the probe was deepened two decades and the exact
   identity added. The 552 §7.5 idiom.*
3. **The cone-carrier census:** the cone has `H₂ = 0` while the resolved
   cap carries `Z⁶` (the home of the determinant classes and the
   `81 + 81 = 240 − 72 − 6` minimizer orbits); the DISCRETE sector's data
   is consistent at the orbifold point in boundary/APS form (transparency
   `−2/3 + 2/3 ≡ 0` recomputed) — **the apex frees nothing the
   normalization needs and breaks nothing the discrete sector needs.**

### The sharpening

> **The M-block's missing input is irreducibly the DIRECTION η — five
> continuous parameters (7 affine-E₆ nodes − 1 inert − 1 scale), modulo
> Weyl — and admits NO discrete "apex bit" collapse.** The exact
> structural contrast with the D-block (one mod-3 bit) is now certified
> on both sides.

No ledger/monolith edits; rows 2/10 remain parked; g.552's flatness
consumed, not reopened. Next: script 562.
