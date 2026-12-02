# Session brief — attacking the residual gaps after the 2026-07-30/31 campaign

You are continuing the v94 metric-bundle programme. The 2026-07-30 audit
(`PROGRAMME_AUDIT_2026-07-30.md`, incl. §7b and the dated postscripts) and
gates **376–391** executed its entire priority sequence A1–A8: the
2026-07-16 needs-computation series and SUSY cluster are closed, the
A4-triplet family fork is committed-sector-conditional (Δη = 1), the
Cabibbo↔Resolution-2 fork is dissolved and `prop:cabibbo-reactor` is
promoted to the right convention (the former 4.7σ reactor strain is now a
0.05% m_s/m_d concordance), the family-sector input ledger is closed
(hypothesis → scope-consequence; κY_ν → declared axiom), the precision
layer is resolved into per-claim labels, and the certified-bound programme
has its trace-propagation layer plus a first nonvacuous SDP mixing bound.

**Read before acting:** `PROGRAMME_AUDIT_2026-07-30.md` (§7b + postscripts),
`SCRIPT_NUMBER_LEDGER.md` (rows 376–391), and the gate file for whichever
target you pick. Trust later gates over older narrative summaries.

## Ground state

- Monolith `sm_from_lorentzian_metrics_standalone_clean.tex`: **431 pp,
  0 undefined**; ~12 dated status brackets added 07-30/31. Build:
  `pdflatex -interaction=nonstopmode` ×2; verify "Output written" +
  no "undefined references".
- Y14 papers: build with `..\tectonic.exe`, **NOT pdflatex**. Current
  package sha `05b6bb3c…97cb8` (extraction 26 pp, record 28 pp — the
  2026-07-31 reissue supersedes earlier shas); suite 412/412, clean-room
  verified. Deposit `metric_bundle_SM.zip`: 742 entries, current.
- **Next free script number: 392.** Claim a row in
  `SCRIPT_NUMBER_LEDGER.md` BEFORE writing `scripts/NNN_*.py`. Parallel
  sessions have been active on this tree — re-read the ledger before
  claiming, and re-check file mtimes before editing the tex.
- `cvxpy` 1.9.2 + CLARABEL/SCS is installed (first declared solver
  dependency; scripts 391+ only). Scripts ≤390 must stay
  numpy/scipy/sympy-only.

## Targets, in priority order (pick per session scope; don't start all)

**T1 — the mixing-certificate ladder (A6 finish; decisive branch
retirement).** Gate 391's Lasserre-2 bound: s_ub = 0.9997 (exact
maximality excluded; observed sin²θ₂₃ = 0.573 survives — decisive
threshold is s_ub < 0.9787). Ladder, in expected-yield order:
(1) **couple the down/lepton charged sector** into the POP — gate 390's
d/e trace bands and α/β determinant bounds are polynomial and drop in;
this is G369's actual pinning mechanism and the largest tightening;
(2) Lasserre level 3 (455-monomial basis); (3) solver precision (clear
`optimal_inaccurate`); (4) rational SOS extraction for full rigour.
Files: `scripts/390`, `scripts/391`, `TRACE_PROPAGATED_BOUND_GATE_v94.md`,
`SDP_MIXING_BOUND_GATE_v94.md`. Success = certified s_ub < 0.9787 ⟹ the
exploratory pencil branch is retired by certificate.

**T2 — A9: the cover-pushforward identification (highest single
leverage).** Prove the homogeneous cover pushforward IS the physical Y¹⁴
matter operator — one identification closes three things: the family
sector's sole open residual, the strict A4-triplet exclusion (per gates
382–384 the fork is η-visible, Δη = 1, and A9 suffices alone), and the
last Layer-A premise. Attack shape (from the 07-26 audit): a uniqueness
argument — any deck-covariant positive identification intertwining the
committed boundary data is unique up to the Pic = ℤ₃ torsor (which is
already the charge convention). Files: `rem:cover-route-scope`,
`thm:cover-family` (tex ~7300–7400), Gate 333's conditional expectation,
`interface_work/proof_round7/FAMILY_COEFFICIENT_REORGANISATION.md` §§8, 11.

**T3 — the Layer-B shifted-tower derivation (m_μ/m_e unbracketing).**
The single research item between the flavour ladder and full forward
status: derive the shifted-tower Casimir model's absolute normalisation
from the quotient spectrum. `rem:vcw-exact-status` localises it: the true
T\*-equivariant relative Casimir is a different object (per-weight 7/9
spinor, −2/9 vector vs the model's 25/1944, +53/972); the committed
V_CW = 977/1944 is model-exact but downstream-anchored. Any derivation
(or a proof the identification is impossible) resolves the
model-conditional label on m_μ/m_e (+0.3%) — currently at every headline
site including the abstract. Files: `rem:vcw-exact-status` (tex ~17132),
`scripts/197_vcw_next_digit_equivariant.py`, the SC330 Hurwitz machinery.

**T4 — the 45-sector Yukawa coefficient display (m_H's residual).**
Gates 388/389: the m_H chain is implemented and coherent, but the
displayed `eq:beta-lam-PS` cannot reach λ(Λ) = 0 — the missing negative
quartic source is quantified (δ ≈ 0.76 std ⟹ a 2×**45**-sector Yukawa
trace at ŷ₄₅ ≈ 0.60). Derive and display those coefficients (from
`prop:b1-exact`'s content via Machacek–Vaughn), re-run the chain
(`scripts/388`), and confirm/refute the 126 ± 2 table rows. Success =
the two-regime chain reproducible from displayed text alone.

**T5 — the 2026-07-16 ledger tail.** Remaining: **11 author-judgment
items** (largest: A25 `thm:LR-exact` — proof step (b) claims P(16) = 16
"reordered" but P(16) = 16̄; repair via the Re χ_R / D-parity route the
corollary already uses), the SC227 carry-through, A30's underived Ω¹⁴
(sole origin of 57/4 — derive or flag), the McKay-seesaw table inversion,
the APS-gluing sign, the M-series needs-reading items (M3, M4, M6, M8,
M11, M12, M13; M9 live), and R1 (move `prop:period-stability` — note it
was already moved 2026-07-16; verify and close). Files:
`VERIFICATION_LEDGER_2026-07-16.md`, `scripts/376_ledger_triage.py`
(re-run it for current state).

**T6 — user-action items (do not do these unprompted):** core-split
(stocktake §10), the two Zenodo/arXiv uploads, erratum delivery
confirmation, git commit of the paper tree.

## Standing rules (hard-won this week — do not relearn)

- **Ledger discipline:** claim the number first; one gate = one script +
  one `*_GATE_v94.md` + a DONE row with the verdict.
- **Tex edits:** backup first (`.bak_YYYYMMDD_desc.tex`), Edit-tool exact
  strings (never heredocs — `\t`/`\r` mangling), rebuild ×2 and verify
  page count + zero undefined after every batch.
- **Matched effort:** a lower optimiser value supersedes; a higher one
  says nothing; no structural claim without matched budgets + plateau.
- **Never restrict ρ to real** — arg ρ is physical.
- **Check the computed quantity is the claimed quantity** (the D1/mask
  lesson) whenever a certificate reduces a claim to a small matrix.
- **Relaxation safety** (certificates): dropped constraints enlarge the
  feasible set — valid for max-bounds, invalid for min-bounds.
- Text probes on the tex: whitespace-normalise first (line-wrapping
  defeats substring search).
- PowerShell: `2>$null`/`2>&1` on native exes can fake nonzero exit
  codes — on a surprising failure, capture to a file and check
  `$LASTEXITCODE` directly. Y14 builds: tectonic, not pdflatex.
- Falsification watch (steady state): the m_s/m_d cross-check
  (21.727 required vs 21.738 derived), IO/JUNO, Σm_ν–DESI pincer,
  w(z) = −1, τ_p.

Suggested opening move: state which target(s) this session takes, re-read
the ledger for concurrent claims, then execute gate-style.
