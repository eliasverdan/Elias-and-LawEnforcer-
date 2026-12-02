# Gate 663: W-MOD calibration — does the declared state's modular flow equal the committed time evolution? (v94)

**Planned certificate:** `scripts/663_wmod_calibration.py`

**Registration frozen on 2026-08-20 before the certificate existed.**
Read-only inputs: the 662 note (frozen target, non-extendable),
`canon/FOUNDATION_CONTRACT_v94.md`, `canon/LOGICAL_CHAIN_v94.md`.

**The target (frozen at 662):** on g.604's declared ultrastatic benchmark
(`n = ∂_t`, self-adjoint `H_A` on the declared positive Hilbert space), the
declared thermal state's modular flow must equal the committed time
evolution.  **This is a MUST-PASS calibration: the mathematics is the
standard Takesaki/quasi-free-KMS theorem instantiated on the committed
spectrum; failure kills the candidate at birth and must be reported as
such.**

**Scout disclosed:** the proof-shape is the quasi-free symbol identity.  For
the gauge-invariant quasi-free state with symbol `A = (1+e^{beta h})^{-1}`
on the one-particle space of the committed tower (`h` = the g.604
Hamiltonian, spectrum `(l+3/2)/R` with the exact `N_q` multiplicities), the
KMS identity `(1-A) = e^{beta h} A` holds exactly, the one-particle modular
operator is `Delta_1 = A/(1-A) = e^{-beta h}`, and hence
`Delta_1^{is} = e^{-i beta s h}`: **the modular flow IS the committed time
evolution at thermal-time scaling `t = -beta s` (Takesaki; quasi-free CAR
form, Rocca–Sirugue–Testard).**  Registered blind: the numerical residuals.

## Obligations

O1 — quote the benchmark declarations (coherent physical Weyl Hamiltonian;
ultrastatic benchmark with self-adjoint `H_A`); reproduce the committed
first-appearance anchors of the tower.
O2 — verify the symbol identity `(1-A) = e^{beta h} A` on the committed
spectrum (`l = 0..200`, at least three values of `beta`) to machine
precision.
O3 — verify `Delta_1^{is}` acts as `e^{-i beta s h}` on random one-particle
vectors over the tower (several `s`, `beta`) to `1e-12`.
O4 — state the convention (`t = -beta s`) and the LIMITS: this is
calibration, not new physics; the positive Hilbert space is the g.604
DECLARED polarization, so the state-dependence wound of W-MOD is carried,
not cured; no interface datum is derived here (that is 664's job and its
candidates are frozen).

## Registered exits

1. **EXIT CAL-PASS — calibration passed; 664 is armed.**
2. **EXIT CAL-FAIL — the identity or flow test fails: the candidate dies at
   calibration and W-MOD terminates (disclosed, not softened).**
3. **EXIT H/P — evidence/provenance failure.**

Everything above this line was frozen before the certificate was created or
run.

## Audited evaluation record (2026-08-20)

```text
6/6 checks passed
EXIT CAL-PASS -- CALIBRATION PASSED; GATE 664 IS ARMED
COMMON_ID=sc663-aee8ccdc70ca3c09662b
PAYLOAD_SHA256=aee8ccdc70ca3c09662b1064f17534d84c188e01acffadb35ded26d8be44193f
```

On the committed tower (l = 0..200, exact anchors reproduced), for beta in
{0.5, 1, 3}: the quasi-free KMS symbol identity holds to `1.1e-16`, and
`Delta_1^{is}` equals the committed time evolution `e^{-i beta s h}` on
random one-particle vectors to `3.4e-13` -- **the declared state's modular
flow IS the committed time evolution at thermal-time scaling `t = -beta s`
(Takesaki / quasi-free CAR).**  Limits carried: calibration only; the
positive Hilbert space is the g.604 DECLARED polarization (the
state-dependence wound travels); no interface datum derived.  Disclosed:
run 1 failed one provenance needle (an apostrophe -- "state's" in the 662
note vs "state" in the needle); corrected, no rule altered.  **The three
frozen 664 forcing candidates are unchanged and non-extendable.**
