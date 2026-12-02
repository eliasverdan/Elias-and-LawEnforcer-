# The 2026-07-16 verification-ledger tail: adjudicated and closed (v94)

**Gate 399 - 2026-07-31**
**Certificate:** `scripts/399_ledger_tail_closure.py` (15/15)
**Addresses:** audit T5 — the remaining 2026-07-16 ledger items (A25/LR-exact, A25/app:scan, SC227 carry, McKay-seesaw, A30/Ω¹⁴, APS-gluing, R1/B10, M-series, M9, Meff ledger)
**Monolith:** four small carry-through edits; rebuilt **433 pp / 0 undefined**; backup `.bak_20260731_pre_399.tex`

---

## The finding

Most of the tail was **already repaired** by the 2026-07-26/29/30
passes. This gate adjudicated every item against the *current* monolith
(text probes for repair signatures, plus quantitative re-verification
where cheap), applied the four genuinely-remaining small fixes, and
explained the two triage artifacts.

## Verified already repaired (11 items)

| Item | Current state |
|---|---|
| A25/`thm:LR-exact` | Proof now states P(**16**) = **16̄** and rescues via (i) Re χ and (ii) D-parity — the ledger's recommended routes. Group theory re-verified: the swapped character equals the conjugate character on 200 random torus elements, and Re χ₁₆ is P-invariant. |
| A25/`app:scan` | Supersedure flag present in-unit ("the lens-proxy thresholds of this table are superseded"; derived r = 25/106 stated). |
| SC227 carry | Retraction markers present at **all five** downstream sites (flat restatement, `thm:rho-support-closure` items + rigour, `prop:h2-bound` text + rigour, `rem:inst-pinning`). |
| McKay-seesaw | `rem:seesaw-not-ew` states the no-vanishing-diagonal obstruction with the correct arithmetic (m_KK⁽⁰⁾ = 8.4×10⁹ GeV, shift ~7×10⁻⁷ GeV — re-verified) and [Status: OPEN]. |
| A30/Ω¹⁴ | Flagged at the source of 57/4: "an assumption, not a theorem … remains open and is flagged." |
| APS-gluing | Γ_glue ≥ 0 now rests on the D3-orientation + η-pairing + zero-mode-exclusion route with an honest structural-rigour bracket. |
| R1/B10 | The 2026-07-16 move happened (gap 1233 → ~57 lines, dated comment in place); the triage's LIVE was an order-only artifact. |
| M5 | Triage's own probe shows the table correct; verdict-logic artifact. Closed. |
| M6 | Erratum remark records the correction (with the exact η_sign ledger) rather than announcing an outstanding one. |
| M8 | "exact N=1" replaced by the representational-only / naming-fossil statement (gate 381's rescope). |
| M12 | `rem:cc-assessment` opens "Superseded; retained as a pointer" with the two readings distinguished. |

M13 read: `prop:Zt-asymptotic` is self-consistent at the (2π)³|W|
convention; no literal (4πt)^{−d/2} mismatch; non-load-bearing.

## Fixes applied this gate (4 edits, each probe-verified)

1. **Meff ledger carry-through** (`eq:cutoff-ledger-Meff`): both
   numerical inputs (M_S, the scalar-spherical |ρ_fibre| moments) are
   retracted (SC249/SC227); the relation is retained as the slaving
   *form* only, value consistency-check-only.
2. **M9**: `ConnectionFromFermionNote` added to the
   remaining-conditional note ledger with its honest scope (Theorem 4.1
   supplies the path-(ii) linearised uniqueness, cited at five sites —
   load-bearing for that clause; no headline SM-derivation result rests
   on it). The campaign-complete sentence adjusted accordingly.
3. **M3/M4**: `thm:Z3-unique` (d) now carries the lens-proxy pointer
   ("superseded at p = 3 — the internal selection operates at the
   derived r = 25/106, rem:WL-stability-margin").
4. **M11**: `sec:EW-caveats` opens with a dated status bracket pointing
   to `rem:higgs-two-fields` and `rem:hierarchy-status`.

## What remains open — by design, not by neglect

The flagged model postulates and named inputs themselves (the Ω¹⁴
ansatz, the McKay light-mode mechanism, the CC magnitude) are honest
open problems carried with explicit flags — no carry-through defect
remains from the 2026-07-16 ledger.
