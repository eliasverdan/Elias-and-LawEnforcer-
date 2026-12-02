# Gate 633: the Z3-split first moment — threshold constant or non-universal running? (v94)

**Planned certificate:** `scripts/633_z3_split_first_moment.py`

**Registration frozen on 2026-08-17 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Script
198, its committed data, Gates 426 and 446, their notes, the predictions
ledger and the monolith are read-only inputs.

**A hand scout preceded this registration and is disclosed in full in §2.**
The fermionic colour-channel numbers below were already computed by hand
before the exits were fixed.  **The vector-sector obligation (§7) and the
cancellation question are registered blind** — nothing about them was
computed, estimated or guessed before this note was frozen.

## 1. Question

Script 198 part (i) supplies the committed Pati–Salam matching correction
`delta alpha_4^-1(M_3) = 0.00 +- 0.05`.  Its computable core is the Z3-split
fermion sum: a level-deviation sequence `c_l` weighted by `ln(l + 3/2)`.

The script proves `c_l` is exactly periodic with period 12 and **sums to zero
over every period** (its own check `(i)-structure`).  It then reports the
sharp partial sums as log-divergent, **rejects them**, and replaces them with
a zeta-regularised `delta_split = +0.0174`.  The stated ground for rejection
is:

> *"the sharp sum's log-divergence is the artifact of cutting a
> zero-mean-but-offset oscillation and is rejected with cause"*

This gate asks one structural question:

> Is that logarithm a regularisation artifact, or is it a non-universal
> one-loop running contribution that was misclassified as a threshold
> constant?

The distinction is decidable without choosing a prescription: **a matching
correction at `M_3` must not depend on the ultraviolet cutoff.**  If the
quantity moves with `Lambda`, it belongs in the beta function between `M_KK`
and `Lambda`, whatever regularisation is applied to it.

The gate constructs no metric, no profile and no Gate-583 observable, and
computes nothing about the solar sector.

## 2. Disclosed scout — what was already known when the exits were fixed

By hand, before this registration:

```text
c_j          = (25/9, 0, 0, 0, -25/9, 0, 25/9, 0, 0, 0, -25/9, 0)
period sum   = 0                     (reproduces 198's own check)
first moment = -200/9
log coeff A  = -50/27 = -1.851852
delta_sharp(N) = 0.7501 + 0.2947 ln(N/12)   [offset stable 1e-4, N = 1536..6144]
delta_sharp at N = Lambda_det/M_KK = 132709 : +3.4941  (direct summation)
```

These are **fermionic colour-channel** values only.  They are disclosed so
that no obligation below can be read as a blind confirmation of a number this
gate already had.  The certificate must nevertheless re-derive every one of
them from 198's machinery rather than importing them from this note.

**Not scouted, and registered blind:** the vector-sector deviation sequence,
its first moment, its sign relative to the fermionic one, whether the two
cancel, and every number in §7.

## 3. Obligation 1 — reproduce Script 198 exactly

The certificate must rebuild `T*`, `coset`, `chiV`, `N_q` and
`level_deviation` from Script 198's source and reproduce, to stated
tolerance:

1. the committed first-appearance table (`chi_0` at `l=0`, `chi_1/chi_2`
   first at `l=4`, `chi_0` again at `l=6`);
2. the multiplet index totals `T_4(16) = 2` and `T_4(45) = 8`;
3. the zero period sum of `c_l`, verified over at least 8 periods;
4. **198's own published `delta_split = +0.0174`** by the same zeta route,
   and its Abel cross-check.

Failure of any of these is `EXIT C`: without reproducing 198 this gate has no
standing to reinterpret it.

## 4. Obligation 2 — derive the log coefficient

For a period-`P` sequence `c_j` with `sum_j c_j = 0`,

\[
 \sum_{l<N} c_l \ln(l+a) \;=\; A\,\ln(N/P) \;+\; {\rm const} \;+\; o(1),
 \qquad A \;=\; \frac1P\sum_{j} c_j\,(j+a).
\]

The certificate must **derive** this — the leading term cancels on the zero
mean, and the `1/m` term of `ln(12m + j + a)` leaves the first moment against
the harmonic sum — and then **verify** it numerically against sharp partial
sums over at least four octaves, reporting the residual offset and its
stability.

Asserting the formula without the octave verification is `EXIT H`.

## 5. Obligation 3 — the stated rejection ground

Script 198's rejection text attributes the divergence to a *"nonzero in-period
mean"*.  Its own earlier check proves the mean is **zero**.  The certificate
must verify both statements independently and record the discrepancy as a
documentation defect, stating plainly that the divergence is sourced by the
**first moment**, not the mean.

This obligation is discharged by recording, not by repairing: no edit to
Script 198 is authorised by this gate.

## 6. Obligation 4 — the classification test (the headline)

Evaluate `delta_sharp` at the level cutoffs corresponding to a ladder of
ultraviolet scales spanning at least three decades around `Lambda_det`, and
fit the dependence.

- If `d(delta_sharp)/d(ln Lambda)` is nonzero and equals `-A/(2 pi)` to
  stated tolerance, the quantity is **cutoff-dependent** and therefore not a
  threshold constant.  Report the implied non-universal beta-function
  contribution.
- If it is consistent with zero, the committed classification stands.

The certificate must state that this test is **prescription-independent**: it
asks whether the object depends on `Lambda`, not which finite part to keep.

## 7. Obligation 5 — the vector sector (BLIND)

Script 198's `R1` convention sets the vector contribution to zero and lets the
determinant normalisation absorb it, on the ground that the `R2` one-sided
octet tower diverges as a power.  That power divergence is universal and its
absorption is not in question here.

The **deviation from the Z3 average** in the vector sector is a different
object, and is the exact analogue of the fermionic `c_l`.  The certificate
must build it from committed content:

- gauge multiplet: the `SU(4)` adjoint `15`, decomposed under the unbroken
  `SU(3) x U(1)` as `8 + 3 + 3bar + 1`, with the coset `3 + 3bar` carrying the
  nonzero deck charge and `8 + 1` neutral — this is the Wilson/Hosotani
  structure already committed, not a new assignment;
- colour Dynkin indices `T(8) = 3`, `T(3) = T(3bar) = 1/2`, `T(1) = 0`, with
  the **derived completeness check** `sum = 4 = T_4(15)`, mirroring 198's own
  `T_4(16) = 2` / `T_4(45) = 8` check;
- vector loop factor `-11/3` against the Weyl-fermion `+2/3`, **including the
  relative sign**;
- the `SU(2)_L` and `SU(2)_R` adjoints are colour-blind and must be shown to
  contribute zero to this channel.

Report the vector deviation sequence, its period sum, its first moment, its
log coefficient, and **the combined fermion + vector coefficient**.

The relative sign makes exact cancellation a live possibility.  It is
registered as `EXIT N` below precisely so that it cannot be reported as
anything other than what it would be: a demonstration that the committed
`0.00` is *right for a better reason than it gave*.

## 8. Obligation 6 — the consequence, as a fork and not a verdict

Script 198 line 265/275 feeds `delta_split` directly into the two-scale gap.
The certificate must report the gap under **both** prescriptions, with the
committed band, and must state:

1. that the prescription question is **open** — the spectral action is itself
   a regularisation and 198 cites in-framework zeta precedent (sc.129/130),
   so the zeta choice is defensible and this gate does not refute it;
2. that what the gate establishes is the **classification**, and that a
   `Lambda`-dependent quantity cannot be a threshold constant under either
   prescription;
3. that the `alpha_R^-1 - alpha_L^-1` channel of Gate 446 — the 21.3 unit
   requirement of predictions row 11 — is **out of scope**: it needs `SU(2)`
   Dynkin data not present in 198's frozen table, and the certificate must
   not extrapolate to it, must not multiply the colour result by loop-factor
   ratios, and must not report any number against 21.3;
4. that **no predictions-ledger row is promoted, retired, un-parked or
   rescoped**, and no monolith text is edited — every such move is an author
   decision on the evidence.

Arithmetic note: the deviation sequences and moments are exact rationals and
must be reported as such.  Only the logarithmic sums and the gap arithmetic
are floating point, and the certificate must say so.

## 9. Registered exits

1. **EXIT A — CLASSIFIED AS RUNNING:** anchors hold; the log coefficient is
   derived and verified; the quantity is cutoff-dependent at the stated
   tolerance; the vector analogue is computed and does not cancel it.  The
   committed `delta_split` is then a finite part chosen by prescription from
   an object that carries genuine `Lambda` dependence.
2. **EXIT N — CANCELLATION:** as EXIT A through the derivation, but the
   combined fermion + vector log coefficient vanishes exactly.  The committed
   `0.00` matching is then **derived rather than prescribed**, 198's answer is
   vindicated on stronger grounds than it claimed, and the two-scale
   concordance is unthreatened.
3. **EXIT Z — CLASSIFIED AS THRESHOLD:** the cutoff-dependence test comes back
   consistent with zero, contradicting the scout.  The scout would then be
   wrong and must be recorded as such.
4. **EXIT H — HARD STOP:** a required committed input is not derivable, or the
   octave verification of the coefficient formula fails.
5. **EXIT C — ANCHOR FAILURE:** Script 198's published values cannot be
   reproduced.
6. **EXIT P — PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 10. Audited evaluation record (2026-08-17)

Final report, second run; the first run and its correction are disclosed in
§10.5.

```text
32/32 checks passed
EXIT A -- CLASSIFIED AS RUNNING
COMMON_ID=sc633-2b14ec99c0dcedb75aad
PAYLOAD_SHA256=2b14ec99c0dcedb75aad562e4b208549000aed51496bb79bbfd29bd6ad13cf0c
```

**Reproducibility caveat, disclosed.**  The payload embeds the SHA-256
inventory of its consumed inputs, and this note is one of them.  Appending
this evaluation record therefore necessarily changes the common ID.  The ID
above is from the run that produced every number below; re-running against
this note as it now stands gives

```text
32/32 checks passed
EXIT A -- CLASSIFIED AS RUNNING
COMMON_ID=sc633-30945ede51f68eceb195
PAYLOAD_SHA256=30945ede51f68eceb195a19ae4ee4b52c0933b7f4285a76fcf0150b5f49a68fa
```

with **every physics quantity bit-identical** — only the note's own hash
moved.  The second ID is the one a reader reproduces.

### 10.1 Anchors — Script 198 reproduced

The committed first-appearance table, the index totals `T_4(16) = 2` /
`T_4(45) = 8`, exact periodicity over nine periods and the zero period sum all
reproduce.  **198's published `delta_split` is recovered as `+0.017444`** by
the same Hurwitz route, with the Abel cross-check at `+0.017368` (spread
`1e-4`).  The gate therefore has standing to reinterpret 198.

### 10.2 The coefficient — derived and verified

```text
c_j^ferm     = (25/9, 0, 0, 0, -25/9, 0, 25/9, 0, 0, 0, -25/9, 0)
period sum   = 0            mean = 0            first moment = -200/9
A_ferm       = -50/27 = -1.851852
```

The slope `-A/(2 pi) = +0.294731` is verified against period-aligned sharp
sums over four octaves with errors halving each octave (`6.9e-5 -> 8.7e-6`,
1/N convergence) and a residual offset stable to `9e-5`.

### 10.3 The stated rejection ground is false — but the rejection is right

Script 198 attributes its divergence to a *"nonzero in-period mean"*.  The
mean is **zero** — 198's own check proves it, and this gate re-verifies it.
The divergence is sourced by the **first moment**, a term that does not appear
anywhere in 198's source.

**However, the raw sharp sum genuinely is ill-defined**, and this gate found
the reason 198 did not state: shifting the cutoff across the twelve residue
classes at `N ~ 132708` swings the value by **5.2150 units**.  A cutoff that
lands at KK level `132708` versus `132709` is not physics.  **Script 198 was
correct to reject the raw sharp sum; its stated reason was not the correct
one.**

### 10.4 The classification — the headline

Separating the artifact from the trend:

| | |
|---|---|
| oscillation over residue classes | `5.2150` units — pure cutting artifact |
| period-aligned trend, `d/d(ln Lambda)` | `+0.294731`, flat across four decades |
| period-aligned `delta_sharp(Lambda_det)` | `+3.4941` (fermion) |
| committed zeta value | `+0.0174` |

The trend survives the artifact and is exactly the derived `-A/(2 pi)`.  **A
quantity whose value depends on `Lambda` is not a threshold constant under any
prescription.**  Zeta regularisation removes the artifact and the trend
*together*; only the artifact was argued for.

### 10.5 The vector sector (blind) — no cancellation

```text
c_j^vec  = (-55/9, 0, 0, 0, 55/9, 0, -55/9, 0, 0, 0, 55/9, 0)
A_vec    = +110/27 = +4.074074
A_total  = A_ferm + A_vec = +20/9 = +2.222222      EXIT N condition NOT met
```

The `SU(4)` completeness check `sum T(8,3,3bar,1) = 4 = T_4(15)` holds, and the
colour-blind `SU(2)_L`, `SU(2)_R` adjoints contribute exactly zero as required.

The vector coefficient is **larger than the fermionic one and opposite in
sign**.  They do not cancel, so the committed `0.00` is not rescued by a
hidden cancellation — the registered `EXIT N` does not fire.

### 10.6 The consequence, as a fork

| prescription | two-scale gap | significance |
|---|---|---|
| committed (zeta) | `+0.283` | `0.8 sd` |
| sharp, fermion only | `+3.760` | `10.9 sd` |
| sharp, fermion + vector | `-3.927` | `-11.4 sd` |

**The two sharp readings have opposite signs.**  This is the sharpest honest
statement available: the alternative to the committed prescription is not a
single number but a family whose sign depends on which sectors are included,
and the programme cannot presently compute the physical member.  It is
therefore *not* established that the committed gap is wrong — only that its
`0.8 sd` concordance rests entirely on a prescription choice whose stated
justification does not hold, and that the object being regularised carries
genuine `Lambda` dependence.

### 10.7 Disclosed correction (first run, 26/31)

The first run returned **EXIT P** with five failures.  Three were
check-design defects in this certificate: two provenance checks matched
strings that are wrapped across source and markdown line breaks, and the
D-tier slope tolerance was set to `1e-6` against a sequence converging as
`1/N` (final error `8.7e-6`).  These were repaired without altering any
claim.

The fourth and fifth were substantive and are the reason §10.3 exists.  The
L-tier test cut the tower at `N = int(Lambda/M_KK) = 132709`, which is **not**
a multiple of the period.  The scout quoted in §2 had used `132708`.  The two
differ by `5.2` units, and the first run's measured slopes (`-0.147`, then
`+3.0`) were a mixture of trend and residue.  **The failure was real and the
scout's framing of "+3.49 as the sharp value at the physical cutoff" was
wrong** — that number is one member of a twelve-fold family.  The certificate
was corrected against its own scout: the classification test now runs on the
period-aligned subsequence, and the oscillation amplitude was promoted to a
check in its own right, where it now *supports* Script 198's rejection.

No exit was loosened, no tolerance was moved toward a desired verdict, and the
registered exits were not edited.

### 10.8 Scope

No predictions-ledger row is promoted, retired, un-parked or rescoped; no
monolith text is edited; Script 198 is not modified.  Nothing is reported
against Gate 446's `21.3` in the `alpha_R - alpha_L` channel, which remains out
of scope for want of `SU(2)` Dynkin data in 198's frozen table.  All promotions
are author decisions on this evidence.
