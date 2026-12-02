# Small-p and large-p Hosotani campaigns: independent recomputation (v94)

**Gate 377 - 2026-07-30**
**Certificate:** `scripts/377_smallp_largep_independent_recompute.py` (6/6)
**Addresses:** the 2026-07-16 ledger's two strongest survivors (C1, C2)

---

## What the ledger asked for, and what was already done

The ledger's strongest survivor was `prop:small-p-instability` +
`tab:small-p-competitors`: the table and case proof were computed against a
reference with `W_R = I`, not the paper's own
`W_SM = (diag(z,z,z,z^{p-3}), I, diag(z,z^{-1}))`. Against the true `W_SM`,
`Delta A > 0` for `p = 7..11`, so the r-independent reading fails. Its companion
`prop:large-p-instability` had a false proof step: `delta_16 >= 0 for t > t_+`.

**Both were already repaired in the monolith.** `rem:smallp-baseline` states the
`W_R = I` baseline explicitly and replaces the r-independent claim with an
r-committed one; `prop:large-p-instability`'s proof now states `delta_16 < 0` for
every `p >= 16` and restricts the elimination to the committed content.

So this gate does not re-derive the fix. It **verifies it independently**, with
the Pati-Salam characters implemented from scratch.

## Conventions, validated before anything else

    V(W) = [Re chi_adj(W) - 21] - r [ n16 (Re chi_16 - 16) + n45 (Re chi_45 - 45) ]

on `K = SU(4) x SU(2)_L x SU(2)_R`, with `adj = 15+3+3`, `16 = (4,2,1)+(4bar,1,2)`,
`45 = 15+3+3+(6,2,2)`. Checked against the paper's own `p = 3` anchors:

| | computed | paper |
|---|---:|---:|
| `A_SM(p=3)` | **-12.000000** | -12 |
| `B_SM(p=3)` | **16.5 n16 + 60.0** | 33/2 n16 + 60 |

Both exact. Conventions fixed independently of the paper's own script.

---

## Results

**V2 -- the table's closed forms, `W_R = I` baseline.** All seven rows reproduce
exactly (`|diff| < 1e-8`), including the irrational entries
(`-20(4t+3)`, `12 sqrt2 - 40`, `-8(t-1)g(t)` with `g(t)=4t^3+2t^2-3t-2`).

**V3 -- against the TRUE `W_SM`.** `Delta A > 0` for `p = 7, 8, 9, 10, 11` --
the ledger finding confirmed, and `rem:smallp-baseline`'s corrected statement with
it.

**V4 -- the r-committed values.** At `r = 25/106 = 0.235849`:

| p | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|---:|---:|---:|
| computed | -16.857 | -13.090 | -7.726 | -4.961 | -3.662 | -3.084 | -1.651 |
| paper | -16.9 | -13.1 | -7.7 | -5.0 | -3.7 | -3.1 | -1.7 |

All seven reproduce, and all are strictly negative: **the elimination of
`5 <= p <= 11` stands at the committed `r`.**

**V5 -- large-p closed forms.** `Delta A = 8(t-1)(2t^2-1)^2` and
`Delta B = -64(t-1)^2(t+1)(t-t_+)(t-t_-)` reproduce exactly at `p = 16, 20, 30, 60`.
`t_+ = 0.919044`, `t_- = -0.544044`, `p_* = 15.5083` (paper: 0.9190, -0.5440, 15.51).

**V6 -- the `delta_16` sign.** Negative for every `p` tested:
`-0.082392` at `p=16` and `-0.007392` at `p=30`, against the paper's quoted
`-0.082` and `-0.007`. So at `n45 = 0` one has `Delta B > 0` and the SM wins for
`r > |Delta A|/Delta B` -- the "for every `n16>=1, n45>=0`" universality does fail,
exactly as the corrected proof states.

---

## Verdict

Both ledger items are confirmed **repaired and numerically correct**. The
r-independent readings are dead; the r-committed eliminations of `5 <= p <= 11`
and `p >= 16` both stand at the derived `r = 25/106` with the committed content
`(n16, n45) = (3, 2)`.

**One caveat worth stating.** Both eliminations now depend on the committed
content and the derived `r`, so they inherit whatever uncertainty attaches to
`r = 25/106`. `thm:trivial-stable` already records that the margin there is 30%
and "not asymptotic". The same applies here: the p-elimination is no longer an
all-`r` structural result but a statement at the committed point. That is what the
corrected text says, and it is what the numbers support.

**What remains from the ledger's needs-computation set:** `prop:ghost-free`
(pre-SC249 assembly), `prop:coset-killing-norms` (proof aborts mid-display),
`prop:inst-mb` (exponent 6.7 vs the live coupling), `prop:gauge-signature`
(rows 3-4). None was touched here.
