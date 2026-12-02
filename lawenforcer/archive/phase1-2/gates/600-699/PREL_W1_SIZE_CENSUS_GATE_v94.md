# Gate 656: P-REL W1 — the size census: is `ln(Λ_det/v)` a frozen relative invariant? (v94)

**Planned certificate:** `scripts/656_prel_w1_size_census.py`

**Registration frozen on 2026-08-20 before the certificate existed.**
Read-only inputs: the Gate 655 note (commitment
`sc655-094beea3dcf7f68f8922`), `canon/LOGICAL_CHAIN_v94.md`,
`workplans/P_REL_WORKPLAN.md`.  **The evaluation universe is exactly Gate
655's 77 closed members `E × K`.  E and K may not be extended.  Additive
combinations are OUTSIDE the frozen closure** — per the workplan, reaching
the target only through post-hoc combinations is the KILL, not a hit.

## The test

Target: `T = ln(Λ_det/v)`, with committed `Λ_det = 7.46e14 GeV` (quoted from
the scales ledger) and the measured anchor `v = 246.22 GeV` — the ONE
measured anchor P-REL's A2 permits.  A member `m` MATCHES iff
`|m − T| ≤ max(0.002, band(m))`, where `0.002` reflects the committed
value's 3-significant-figure precision and `band(m)` is the member's own
derived band (only the `S_eff` family carries one, `±0.07·k`).

**Pre-registered transparency diagnostic (NOT admissible for any exit):**
the certificate will also report the best TWO-member additive combination,
explicitly labelled OUTSIDE THE FROZEN CLOSURE.  It is reported so that no
post-hoc observation can later pose as blind; it cannot support Exit F or M.
The scout's disclosed `2×(57/4) = 28.5` observation is adjudicated by the
registered criterion like every other member.

## Registered exits

1. **EXIT F — UNIQUE FORCED MATCH:** exactly one member matches; Target 1
   proceeds to the mechanism gate 657.
2. **EXIT M — MULTIPLE MATCHES:** a selection problem, not a derivation;
   Target 1 unforced.
3. **EXIT N — NO MATCH (the kill):** zero members match; Target 1 is DEAD;
   gate 657 does not run; P-REL adoption rests entirely on Target 2
   (gates 658/659).
4. **EXIT H — universe reconstruction fails the 655 commitment.**
5. **EXIT C/P — anchor/provenance failure.**

Everything above this line was frozen before the certificate was created or
run.

## Audited evaluation record (2026-08-20)

```text
7/7 checks passed
EXIT N -- NO MATCH: TARGET 1 IS DEAD; gate 657 does not run;
P-REL adoption rests entirely on Target 2
COMMON_ID=sc656-3062451d95dc612ca183
PAYLOAD_SHA256=3062451d95dc612ca183142137c924f91ae75d4f4a43b35a05c9b9c9bb973f7c
```

- `T = ln(Lambda_det/v) = 28.73952`.  **Matches in the frozen universe: 0.**
  Nearest member: `2 x (57/4) = 28.5`, off by `0.2395 = 120x` the registered
  tolerance -- the disclosed scout observation is adjudicated and is NOT a
  match.
- **Transparency diagnostic (INADMISSIBLE, outside the frozen closure):**
  `2x(57/4) + 25/106 = 28.7358` (off by `0.0037`).  Reported so it cannot
  later pose as blind; per the workplan's kill clause, reaching the target
  only through post-hoc combinations IS the kill.  If a future gate ever
  DERIVES that sum structurally (a mechanism producing `2x(57/4) + r`), it
  enters through the front door as a new committed exponent -- it cannot
  enter through this census.
- Disclosed run history: run 1 failed only its own reconstruction check (a
  listing-convention mismatch with 655's members_closed: 77 exact rationals
  plus the separately-carried S_eff band family); the check was aligned with
  655's convention, the evaluated universe unchanged.
- **Consequence: the hierarchy is NOT a frozen relative invariant.  Per the
  workplan, gate 657 does not run and P-REL adoption now rests entirely on
  Target 2 (gates 658/659).**
