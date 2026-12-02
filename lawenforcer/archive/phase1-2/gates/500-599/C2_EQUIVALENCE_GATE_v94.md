# Certify or withdraw C2 — the orbifold/Morse equivalence

**Gate 537 — 2026-08-10**
**Certificate:** `scripts/537_c2_equivalence_audit.py`
**Executes:** gate 502's named successor **(iii)**, outstanding since 2026-08-07.
**Consumes:** `sec:geom-total-space` (the two treatments), `rem:center-resolution`,
`rem:trivial-vacuum`, `prop:morse-trace-mass`, `sec:reader-guide` (the A4 entry
written at gate 522); gates 455, 502, 522.

---

## 0. Why this gate exists

Gate 502 audited C2 — *"the two treatments lead to identical low-energy physics"*
(orbifold vs Morse readings of the trace direction) — at status **A**:
**asserted**, no certificate, no script, no proof reference. It is the weakest
status in that gate's ladder and the claim is load-bearing throughout.

Gate 502 also flagged a second consequence: C2 *"governs whether the fibre
orbifold owes a fixed-point datum analogous to F1 — which has never been
computed there."*

It has become more urgent since. Gate 522 wrote **A4** into the authoritative
ledger with a branch scope that leans on C2: A4 is an input on the pure
$S^3/T^*$ construction, while `rem:center-resolution` claims dynamical
resolution in the orbifold framework — a resolution that inherits C2.

## 1. Declared questions

> **Q1.** Is C2 certifiable as stated?
> **Q2.** Does A4's orbifold resolution use structure available **only** in the
> orbifold reading? If so, the two readings differ exactly where C2 is
> load-bearing.
> **Q3.** Does the fibre orbifold owe a fixed-point datum, and has it been
> computed?

## 2. Frozen method

1. Confirm C2's status: locate the claim, and search the corpus for any
   certificate, script or proof reference attached to it.
2. Read C2's own stated caveat and determine whether it is load-bearing.
3. Examine `rem:center-resolution`'s mechanism and ask whether it is
   reproducible in the Morse reading.
4. Count fixed-point-localised terms actually computed for $S^1/\Z_2$.

## 3. Pre-registered kills

- **K1 (moots the gate).** If a certificate for C2 exists anywhere, gate 502's
  status **A** was wrong and this gate stops.
- **K2 — C2 fails where load-bearing.** If A4's resolution uses orbifold-only
  structure (fixed-point breaking), then the two readings do **not** give
  identical physics on the question A4 turns on.
- **K3 — the fixed-point datum is owed and missing.** If the orbifold reading
  *uses* fixed-point physics, it owes fixed-point-localised terms; if none has
  been computed, that is an uncounted item of the same class as F1.
- **K4 — honesty guard.** C2 states its own caveat ("identical **up to the
  masses of non-zero modes**"). A verdict that ignores that caveat, in either
  direction, is invalid. Orbifold projection **removes** modes; a Morse
  potential **gives them masses**. Those differ, and the difference is exactly
  the stated caveat.

## 4. Declared exits

- **Exit 1 — certify as stated.**
- **Exit 2 — narrow and certify.** The strong claim fails; a specific weaker
  claim (identical zero-mode content, identical physics below the non-zero-mode
  scale) is defensible and replaces it.
- **Exit 3 — withdraw.** No defensible version.
- **Exit 4 — undecidable from the committed record**; name what is missing.

## 5. Predictions recorded in advance

- **P1.** K1 does not fire; C2 has no certificate, confirming gate 502.
- **P2.** **K2 fires.** `rem:center-resolution` breaks $\SU(4)\to
  \SU(3)\times\UU(1)_{B-L}$ *"at the orbifold fixed point"* — a construction
  the Morse reading structurally lacks, since it keeps the trace direction
  non-compact and has no fixed point.
- **P3.** **K3 fires.** The orbifold reading uses fixed-point physics, so it
  owes fixed-point-localised terms; expect none computed.
- **P4.** → **Exit 2.** The strong form is not certifiable; the defensible
  narrowing is that the two readings agree on zero-mode content and hence below
  the non-zero-mode scale, which is where §§Wilson–cosmology live. **A4's
  branch scope survives but for a sharper reason** than gate 522 recorded:
  not "inherits an uncertified equivalence" but "uses structure the equivalence
  does not supply".

## 6. What this gate does NOT do

- It does not compute the fixed-point terms; it determines whether they are
  owed.
- It does not change A4's ledger status, which is **I** either way.
- It does not adjudicate whether the orbifold reading is *correct* — only
  whether it is *equivalent to the Morse reading*.

---

*(Everything above this line is fixed before evaluation.)*

---

## 7. Results (run of 2026-08-10; script 537, **11/11 + 3 asserted**)

**EXIT 2 — NARROW AND CERTIFY.** K1 did not fire; **K2 and K4 fired**; **K3 is
UNDECIDED**, contrary to P3.

### 7.1 K1 — gate 502 confirmed

No script citation, no rigour bracket, no proof environment anywhere near the
claim. **Status A (asserted) stands.**

### 7.2 K2 fired — C2 fails where it is load-bearing

`rem:center-resolution` resolves the trivial-vacuum problem by breaking
$\SU(4)\to\SU(3)\times\UU(1)_{B-L}$ **at the orbifold fixed point**, after
which the Wilson line acts as a *centre* element of the residual $\SU(3)$ and
$\Delta V$ receives zero contribution from every $n=0$ representation (gluons,
the $(\mathbf8,\mathbf1)_0$ of the adjoint fermions, all electroweak bosons and
leptons).

**The Morse reading keeps the trace direction non-compact and has no fixed
point at which to do this.** So the two readings differ precisely on the
question A4 turns on. The strong form of C2 is **not certifiable**.

### 7.3 K4 — the claim's own caveat is load-bearing

C2 states that the Morse spectrum matches $S^1/\Z_2$ *"up to the masses of
non-zero modes"*. That caveat is the whole difference: **an orbifold projection
removes modes; a Morse potential gives them masses.** Agreement holds where the
non-zero modes are inaccessible and is not automatic elsewhere.

### 7.4 The defensible narrowing — Exit 2

The two readings agree on **zero-mode content**, hence on physics **below the
non-zero-mode scale** — which is the content of §§Wilson–cosmology. Most uses
of C2 survive; the unqualified form does not. Applied to the monolith at both
the point of use and the ledger.

### 7.5 A4's entry, sharpened

Gate 522 recorded that the orbifold resolution "inherits an uncertified
equivalence". **The correct statement is stronger: it *uses structure the
equivalence does not supply*.** The orbifold branch is an escape only once its
fixed-point data is supplied; until then A4 is an input on **both** readings.
Ledger entry updated accordingly.

### 7.6 K3 UNDECIDED — P3 was wrong, and the probe was the reason

P3 predicted K3 would fire: that the orbifold reading owes an F1-style
undetermined fixed-point coupling and none is computed. **Not established.**

The run-1 probe tested "no fixed-point-localised term computed anywhere" with a
regex loose enough to match `brane-localised` wherever it appeared — and it hit
two *descriptive* uses (the cosmological-constant note; the $M_R$ orbifold
relation), neither a computed counterterm. The probe cannot distinguish "uses
brane-localised structure" from "owes an undetermined coupling", which is the
actual question.

Recorded as undecided rather than patched into firing. **Gate 502's flag stands
as an open item** and is the named successor.

### 7.7 Probe-quality note, for whoever reads these certificates

This is the **third loose probe** in the 522–537 arc — gate 522's regex expected
a brace where the source closes inline maths, gate 535's asserted the wrong
convergence direction, and this one over-matched. In every case the *content*
survived and the *probe* was wrong. Certificates in this arc should be read
with that asymmetry in mind: the determinations are more reliable than the
pass/fail lines.

### 7.8 Named successor

**Does the $S^1/\Z_2$ fibre orbifold owe an undetermined fixed-point coupling
analogous to F1 ($c_{T^*}(\mu)$, gate 455)?** If yes, it is an uncounted item
of the same class and the ledger grows. Gate 502 flagged it; neither that gate
nor this one has settled it.

Next free script: 538.
