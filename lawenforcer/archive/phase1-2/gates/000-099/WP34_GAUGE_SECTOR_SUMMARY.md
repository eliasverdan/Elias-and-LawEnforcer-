# WP-3/4 — gauge sector (compact reduction + Yang–Mills emergence)

**Date:** 2026-06-24
**Status:** both questions SETTLED — WP-4 in the negative (honest downgrade, with a
clean obstruction), WP-3 the BRST objection RESOLVED via the nonlinear-realization
reading. Paper compiles clean (346 pp, 0 undefined refs/cites/errors). This was the
research-open gauge sector; the realistic outcomes (per synthesis) are now concrete.

## WP-4 — Yang–Mills connection emergence: Path-iii OBSTRUCTED
The χ-ν composite `B(χ,ν)→ψ` (adjoint Dirac spinor) supplies, on the generic
stratum, rank **74 of 84** (=4×21) of the adjoint-Dirac/Shiab equation; the residual
**10-dim normal cokernel** = `(S⊗stab_K(ν)) ∩ (proj δν)⊥` = `4·6−14` is adjoined as an
independent field (scripts 63–66). WP-4 asked whether a natural higher metric tensor
(`∇³S`, `∇⁴R`) could supply the 10 from metric data (Path-iii).

**`scripts/97_ym_path_iii_obstruction.py` (8/8) settles it NO**, with a faithful
rep-theory model (K_C = SL(4)×SL(2)×SL(2) on `16=(4,2,1)+(4̄,1,2)`):
- reproduces `dim stab_K(ν)=6` (rank-15 orbit), hence `4·6−14=10`, `60+16−2=74`;
- **the normal cokernel is ν-DEPENDENT**: `stab_K(ν)` rotates with ν (`‖P1−P2‖=2.84`);
- **the intersection `⋂_ν stab_K(ν)=0`** (k acts faithfully on the 16).

Therefore no ν-independent element — in particular no metric tensor `∇³S`/`∇⁴R`,
built from geometry alone — can lie in `S⊗stab_K(ν)` for generic ν, so it cannot
canonically supply `P_N(χ,ν)`. **Path-iii is obstructed; the 10 normal Shiab
variations are an irreducible independent variational input.**

Paper: `rem:chi-nu-status` caveat (a) updated — the "future metric-tensor theorem
supplies P_N" hope is now closed in the negative; cites script 97.

**Honest YM status:** 74/84 of the adjoint-Dirac/Shiab equation is supplied by the
composite χ-ν (matter) data; the remaining 10 is an independent Shiab variation, NOT
derived from the metric bundle. "All 21 PS generators emerge purely from metric data"
is **false**; the honest statement is metric+matter composite (74/84) + 1 independent
adjoint-spinor equation (the 10).

## WP-3 — compact-sector reduction: BRST objection RESOLVED
The audit's COMPACT objection: `A^m=0` is not invariant under full SO(6,4) gauge/BRST
(`δA^m = Dc^m ≠ 0`). **`scripts/98_compact_symmetric_pair.py` (10/10)** verifies the
resolution: `(so(6,4), so(6)⊕so(4))` is a **symmetric pair** (`[k,k]⊆k, [k,m]⊆m,
[m,m]⊆k`), `m` is the 24-dim `(6,4)` Goldstone coset, Killing negative-definite on `k`
(−16) / positive on `m` (+16). So SO(6,4)/K is a Riemannian symmetric space:
- in the nonlinear-realization reading only the **compact K is gauged** (right-sign,
  unitary YM), SO(6,4) is a **global** structure group, `m`-directions are Goldstone
  coset fields — so there is **no gauged SO(6,4) symmetry for `A^m=0` to violate**; the
  BRST complex is built on K, and the absence of an `m` gauge field is automatic.

Paper: new `rem:compact-brst` after `rem:cremmer-julia`, stating this directly (cites
script 98). The substantive input is the choice of compact-K YM/spectral-action
dynamics (Layer A), not a non-BRST-closed truncation.

## Gauge-sector ledger
| Item | Status |
|---|---|
| Compact reduction `A^m=0` | unitarity-derived; BRST objection **resolved** (symmetric pair, nonlinear realization, K gauged) — script 98 |
| Adjoint Dirac spinor ψ from χ-ν | rep-theoretically unique (mult 1), regular (existing) |
| YM equation rank 74/84 from composite | ✅ (scripts 63–66) |
| The 10-dim normal cokernel from metric data | **NO — Path-iii obstructed** (script 97); irreducible independent variation |

**Net:** the gauge sector is honestly characterized. The compact reduction is a
clean nonlinear-realization with K gauged (no BRST pathology). YM emergence is
74/84-derived-from-matter, with the residual 10 an independent adjoint-spinor
equation — NOT supplied by the metric bundle (proven, not just unproven). The
overclaim "all 21 generators + dynamics emerge from the metric bundle alone" is
downgraded to the precise, defensible statement.

## Session-wide status
P0 (correctness/integrity) → WP-1 (Krein trace, DET/R₃→B) → WP-2 (3-gen lattice +
scripts 91/92) → period condition (93/94/95) → WP-5 (A2 uniqueness, 96) → WP-3/4
(gauge sector, 97/98). Scripts 88, 91–98 all committed and passing; paper 346 pp,
compiles clean. The remaining open frontier is genuinely dynamical (Lemma A no-mixing
from saddle dynamics) or terminal-sector (flavour/neutrino/inflation downgrades, WP-9)
— or the kinematic-core paper split.
