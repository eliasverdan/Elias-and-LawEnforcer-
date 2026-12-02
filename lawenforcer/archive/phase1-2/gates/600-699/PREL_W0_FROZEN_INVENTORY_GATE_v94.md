# Gate 655: P-REL W0 — axioms, sector pairs, and the FROZEN exponent inventory (v94)

**Planned certificate:** `scripts/655_prel_w0_frozen_inventory.py`

**Registration frozen on 2026-08-20 before the certificate existed.**  Read-only
inputs: `canon/LOGICAL_CHAIN_v94.md`, `scripts/197_vcw_next_digit_equivariant.py`,
`scripts/129_dcw_magnitude_casimir_resolution.py`, `workplans/P_REL_WORKPLAN.md`,
the Gate 654 note.  Per the workplan: **no comparison of any member to
`ln(Lambda_det/v)` is permitted in this gate**, and the certificate must
self-verify that its evaluation logic contains no occurrence of the target
(`28.7`, `246`, `ln(Lambda_det/v)`).

## The axioms (P-REL, stated)

A1. Physical content of the committed kinematics consists exclusively of
relative spectral invariants: (a) differences/ratios of spectral invariants
between committed sectors at fixed geometry; (b) topological/index/η/CS data;
(c) conformally invariant (Weyl-class) functionals.
A2. Absolute single-sector normalizations are not physical; dimensionful
statements are ratios to one measured anchor.
A3. All analytic evaluations use the Gate-652-safe class (power-weight/
Casimir, relative determinants); log-weighted absolute traces are excluded.

## Sector pairs admitting relative invariants (inventory)

P1 Wilson vs trivial vacuum on `S^3/T*` (the `D_CW`/`V_CW` pair).
P2 deck charge sectors `q` vs `q'` (character/η differences).
P3 fermionic vs bosonic towers (the g.427+562 identity's home).
P4 cap vs bulk (APS/CS boundary pair, `c = 1/3`).
P5 conformal (Weyl) sector vs topological term (g.645 split).

## The frozen exponent set

Base exponents `E`, each to be verified by quoted committed text:
`57/4` (trace-gap chain); `V_CW = 977/1944`; `f_spin = 25/972`;
`f_vec = 53/486`; `c_B = 53/1458`; `r = 25/106`; `1/12 = 1/h(E6)`;
`c = 1/3` (CS); `4/3` (η-defect); `S_eff = 5.26` (extraction band ±0.07).
**Excluded with reason:** `A_DET = 28.621` — measured `alpha_s` run up
(g.636), a data-derived quantity, not a committed relative invariant; its
exclusion is load-bearing precisely because its magnitude sits near the
Target-1 region, and admitting it would make the census circular.

**Frozen closure rule:** admissible members are `k·e`, `e ∈ E`, with `k` in
the multiplier set `K = {1, 2, 3, 4, 6, 1/2, 1/3, 1/4, 3/2, 2/3}` — the
degeneracy/helicity/Weyl-Majorana factors the committed assemblies actually
use.  Nothing outside `E × K` may be evaluated by Gate 656; Gate 656 may not
extend `K` after seeing the target.

## Registered exits

1. **EXIT Z — INVENTORY FROZEN:** every base exponent verifies by quoted
   committed text; the no-target guard passes; the payload hash IS the
   commitment consumed by Gate 656.
2. **EXIT H — a base exponent fails verification.**
3. **EXIT C/P — anchor/provenance failure.**

Everything above this line was frozen before the certificate was created or
run.

## Audited evaluation record (2026-08-20)

```text
9/9 checks passed
EXIT Z -- INVENTORY FROZEN
COMMON_ID=sc655-094beea3dcf7f68f8922
PAYLOAD_SHA256=094beea3dcf7f68f89229944dfa686fa85fd9f01a1f35c78cd14e03cc0081f3b
```

Frozen: axioms A1-A3; five sector pairs; 9 exact base exponents + S_eff
(5.26 +- 0.07); multiplier set K (10 members); **77 closed members = the
complete universe Gate 656 may evaluate**; `A_DET` excluded with its reason
(data-derived, near-target, admission would be circular).  Every base
exponent verified by quoted committed text.  **The payload hash is the
commitment: Gate 656 must consume `sc655-094beea3dcf7f68f8922` and may not
extend E or K after seeing the target.**  Disclosed run history: run 1
failed its own no-target guard on the guard's literal check-string and one
evidence path (1/h(E6) lives in the predictions ledger); both evaluator
defects repaired, no rule altered.  No comparison to the target was
performed anywhere in this gate.
