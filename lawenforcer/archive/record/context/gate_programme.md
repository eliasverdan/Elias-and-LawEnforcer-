# Context pack: gate programme (phase I)

Phase I is the numbered gate programme: pre-registered investigations numbered to 761 (529 gate records, 496 of them numbered), from June to 31 Aug 2026. Each gate is a `*_GATE_v94.md` note whose question, method, kills and exits were frozen before any computation, plus a certificate script `scripts/NNN_*.py`. The foundation reset came at Gate 586 (14 Aug) and was sharpened by Gates 591--593. The frontier is Gate 761, which closed *not evaluable* (X / 761-NOT-EVALUABLE); Gate 762 was never opened. Use this pack to work with the canon, audit an old gate, or understand the tooling.

Closing a gate mechanically, from Gates 707–722:
1. Hash the note's frozen prefix into the script (`FROZEN_PREFIX_SHA`).
2. Put the script's needles verbatim into the evaluation record.
3. Print the canonical JSON payload, which must be the only json block.
4. Hash the proof into `EVALUATION_PROOF_SHA`.
5. Write the script SHA into the certificate tail, which must end the file exactly.

Order matters: proof hash, then script edit, then tail. After closing, run `build_gate_index.py`, `build_status.py` and `lint_repo.py`, and add the `ledger/` entry. Copy the tail code from the latest closed script rather than improvising. After any canon or ledger edit, re-run all frontier certificates from 708 on.

## Read first
- `canon/FOUNDATION_CONTRACT_v94.md` — the normative dependency ledger for phase-I claims (rows, [COND]/[NEG]/[OPEN] statuses)
- `canon/PREDICTIONS_LEDGER_v94.md` — predictions and negatives row by row (lacks the phase-II negatives)
- `canon/GATE_INDEX.md` — every gate record and its banner (generated 31 Aug)
- `canon/SCRIPT_NUMBER_LEDGER.md` — index into the per-century script ledgers
- `gates/700-799/PROGRAMME_CONSOLIDATION_2026-08-26.md` — the gate-732 consolidation (non-normative, frontier 735)
- `ledger/700-799.md` — prose verdicts for scripts 700–761

## The frontier gates (752–761)
- `gates/700-799/PHYSICAL_SELF_ADJOINT_DOMAIN_GATE_v94.md` — 752: domain not derived
- `gates/700-799/LOCALIZED_DELTA_ACTIVATION_GATE_v94.md` — 753: sign-free
- `gates/700-799/STRICT_DEFECT_GAP_AND_LENGTH_GATE_v94.md` — 754: no stabilised length
- `gates/700-799/BOUNDARY_RG_AND_EQUIVARIANT_ETA_GATE_v94.md` — 755
- `gates/700-799/UNIFIED_GEOMETRIC_COMPLETION_GATE_v94.md` — 756: geometric trilemma
- `gates/700-799/FLUXED_CYCLE_PHYSICAL_CARRIER_GATE_v94.md` — 757: auxiliary BPS cap
- `gates/700-799/TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md` — 758: two-domain, no scale
- `gates/700-799/FERMION_DOMAIN_AND_COMPENSATED_TRIALITY_GATE_v94.md` — 759: Majorana domain not forced
- `gates/700-799/FORCED_TRANSMUTATION_AND_HOSOTANI_GATE_v94.md` — 760: no forced clock or scale map
- `gates/700-799/MATCHED_EFT_OPEN_REGION_AND_EVALUABILITY_GATE_v94.md` — 761: not evaluable (the frontier)

## After the frontier: the 761A/B successor stream (1–7 Sep, in audits/)
- `audits/GATE761B_REMAINING_DYNAMICS_LEDGER.md` — where the successor work stood on 7 Sep
- `audits/GATE761_EXISTING_MACHINERY_INVENTORY.md` — reusable calculations
- `audits/GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.md` — the adopted v2 chirality/Wentzell convention
- `audits/GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_AUDIT.md` — the corrected exact action (after the Hermitisation bug)
- `audits/GATE761B_COMMON_REGULATOR_CONTRACT_v1_NONCANONICAL.md` — the regulator contract used by the phase-II quantum passes

## Historical and self-declared stale (read critically)
- `canon/LOGICAL_CHAIN_v94.md` — whole-chain map; banner: stale foundation, superseded by Gate 584 and the contract
- `canon/CURRENT_STATE_LEDGER.md` — narrative ledger to about 15 Aug; partly stale
- `audits/PROGRAMME_AUDIT_2026-07-30.md` — the best pre-reset retrospective
- `audits/VERIFICATION_LEDGER_2026-07-16.md` — the pre-reset verification ledger
- `audits/VERAS_SERIES_COMPARISON_2026-07-14.md` — literature comparison
- `audits/EXTERNAL_LITERATURE_MECHANISM_REVIEW_v94.md` — literature mechanisms

## Tooling (`scripts/tools/`; it must stay two levels below the repo root)
- `scripts/tools/gatelib.py` — shared certificate primitives (PASS/FAIL, DETERMINATION, ASSERT) and basename lookup
- `scripts/tools/build_gate_index.py` — regenerates `canon/gates.json` and `canon/GATE_INDEX.md`
- `scripts/tools/build_status.py` — regenerates `STATUS.md`
- `scripts/tools/lint_repo.py` — repository lint
- `scripts/tools/context_pack.py` — these reading lists
- `scripts/tools/audit_banners.py` — status-banner audit queue
- `scripts/tools/split_ledger.py` — one-shot, 2026-08-10: split the script ledger into `ledger/`; it still points at the pre-reorganisation path
- `scripts/tools/reorganise_v94.py` — one-shot, 2026-08-17: moved the root documents into folders. Historical, and the cause of the broken pre-reorganisation certificates. Run `--dry-run` first if you ever run it at all
