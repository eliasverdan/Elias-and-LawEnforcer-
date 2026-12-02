# Gate 660: P-REL adjudication — adopt or decline (v94)

**Planned certificate:** `scripts/660_prel_adjudication.py`

**Registration frozen on 2026-08-20 before the certificate existed.**
Read-only inputs: the Gate 654/655/656/658 notes, `workplans/P_REL_WORKPLAN.md`.
The adjudication rule is the workplan's frozen clause: **adoption iff 656
Exit F + 657 mechanism, or 659 forces a tilt; otherwise decline as
curation.**  This gate applies the rule; it does not revisit the evidence.
The author's instruction to run this gate constitutes the author decision the
workplan requires.

## Obligations

O1 — verify the chain: 654 EXIT A (law-candidate), 655 EXIT Z (frozen
inventory), 656 EXIT N (Target 1 killed), 658 EXIT C (Target 2 killed);
verify gates 657 and 659 were never created (their conditions never fired).
O2 — apply the frozen rule and record the verdict.
O3 — state what stands (Gate 654's zero-exception separation and
dimensionless-survivor theorems, as standalone results) and what closes
(the P-REL workplan); any monolith propagation of the arc is a separate
author batch.

## Registered exits

1. **EXIT D — ADOPTION DECLINED AS CURATION; WORKPLAN CLOSED.**
2. **EXIT A — ADOPTED** (unreachable unless O1 finds a forcing exit).
3. **EXIT H/P — chain/provenance failure.**

Everything above this line was frozen before the certificate was created or
run.

## Audited evaluation record (2026-08-20)

```text
6/6 checks passed
EXIT D -- P-REL ADOPTION DECLINED AS CURATION; THE WORKPLAN IS CLOSED
COMMON_ID=sc660-dacaa796c1882e0ef885
PAYLOAD_SHA256=dacaa796c1882e0ef885e82a97b816893e6e98f700127b075d91a09b1ec1b978
```

Chain verified (654 A / 655 Z / 656 N / 658 C; 657 and 659 never created);
the frozen rule applied: no forcing exit exists on either target ⟹
**adoption DECLINED as curation.**  What stands, as standalone results about
the audit record: Gate 654's zero-exception separation and the
dimensionless-survivor theorem.  Monolith propagation of the P-REL arc
(654-660) is a separate author batch.  Disclosed run history: run 1 returned
EXIT A because the forcing test matched "EXIT F" in 656's REGISTERED-exits
list (em-dash form) rather than its audited record (ASCII form) — the
recurring self-tripping class; the test was corrected to the run-record
spelling, no rule altered.
