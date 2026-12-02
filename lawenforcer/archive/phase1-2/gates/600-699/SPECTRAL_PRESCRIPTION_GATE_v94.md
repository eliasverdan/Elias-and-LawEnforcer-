# Gate 638: which prescription does the spectral action mandate? (v94)

**Planned certificate:** `scripts/638_spectral_prescription.py`

**Registration frozen on 2026-08-17 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Gates
633--637, Script 198, their notes, the monolith and the predictions ledger are
read-only inputs.

**A hand scout preceded this registration and is disclosed in full in §2.**
The structural result was found before the exits were fixed.  **The value of
this certificate is the machine-checkable three-way derivation and the
explicit statement of what the argument does and does not establish**, not
discovery.

## 1. Question

Predictions row 7 carries a resolution condition, added when Gates 633--637
were propagated:

> exhibit which prescription the spectral action mandates for a `Z_3`-split
> Kaluza--Klein tower at a Wilson-line point.

Gate 637 showed four cutoff regulators agree on the `ln Lambda` coefficient
while `zeta` alone lacks it, and deliberately declined to call `zeta` wrong,
because `zeta` is not a cutoff scheme.  This gate asks the framework's own
regulator instead.

There is a real argument on each side, and the gate exists because neither is
obviously right:

- **For `zeta`:** the spectral action's gauge kinetic term sits in the
  Seeley--DeWitt coefficient `a_4`, which is a **local** invariant.  Local
  invariants cannot depend on `ln(Lambda/M_KK)`, a ratio of scales.  So the
  asymptotic expansion of `Tr f(D/Lambda)` contains no such logarithm, and a
  prescription returning a `Lambda`-independent constant looks right.
- **For a cutoff:** `Tr f(D/Lambda)` is by construction a function of
  `Lambda`, and its asymptotic expansion is only asymptotic.  Anything the
  expansion misses is still in the trace.

The question is therefore sharp and structural: **is the `Z_3`-split
logarithm a local effect or a global one?**

## 2. Disclosed scout

Worked out by hand before this registration.  Write the deviation sequence in
its discrete Fourier basis, `c_l = sum_k chat_k omega^{kl}` with
`omega = e^{2 pi i/12}`.  Then

```text
chat_0 = 0                          (exactly -- the sequence has zero mean)
support = k in {2, 4, 8, 10}        (all four holonomy-CHARGED sectors)
per-k contributions: k=2,10 -> +0.694444 each;  k=4,8 -> +0.231481 each
sum_{k != 0} chat_k/(1 - omega^k) = 1.8518518519 = 50/27
closed form -(sum_j j c_j)/12      = 50/27
Gate 637's measured |A|            = 50/27
```

So the `ln Lambda` coefficient equals the **Abel sum of the deviation
sequence**, and that Abel sum is carried **entirely by the holonomy-charged
Fourier sectors**; the holonomy-neutral sector contributes exactly zero.

**Nothing about the certificate's tolerances, the numerical Abel limit, or the
exit was fixed by the scout.**

## 3. Obligation 1 — anchor on Gate 637

Rebuild the deviation sequence from Script 198's machinery and reproduce Gate
637's `A = -50/27` and slope `+0.294731`.  Failure is `EXIT C`.

## 4. Obligation 2 — the holonomy decomposition, derived three ways

Derive the `ln Lambda` coefficient as the Abel sum of `c_l`, and verify it by
**three independent routes** that must agree:

1. the Fourier/holonomy sum `sum_{k != 0} chat_k/(1 - omega^k)`;
2. the closed form `-(sum_j j c_j)/P` obtained from the L'Hopital limit of
   `(sum_j c_j r^j)/(1 - r^P)` as `r -> 1`;
3. a direct numerical Abel limit `lim_{r->1} sum_l c_l r^l`, summed far enough
   that convergence is demonstrated rather than asserted.

Route 2 must be derived in the certificate, not asserted, and reported as an
exact rational.

## 5. Obligation 3 — the locality test (the decisive one)

Report `chat_0`, the holonomy-**neutral** Fourier amplitude, and its
contribution to the logarithm.

This is the computable avatar of the locality argument.  A flat Wilson line
has zero field strength, so it contributes to **no** local heat-kernel
invariant; the holonomy-neutral sector is the part of the spectrum blind to
the Wilson line.  Therefore:

- if the logarithm is carried by the **neutral** sector, it is a local effect,
  it belongs in `a_4`, and the locality argument for `zeta` bites;
- if it is carried by the **charged** sectors, it is a global (holonomy)
  effect, it is **absent from the asymptotic expansion by construction**, and
  the locality argument — while true — decides nothing.

The certificate must report the per-`k` contributions and identify which
sectors are `Z_3`-charged (`k` a multiple of `P/3 = 4`).

## 6. Obligation 4 — the verdict, and its limits

If Obligation 3 comes out global, the certificate must state the conclusion
**and** its boundary, in its own output:

1. the logarithm is a Wilson-line (holonomy) effect, invisible to `a_4`;
2. it is therefore missing from the asymptotic expansion of
   `Tr f(D/Lambda)` — but the asymptotic expansion is not the trace;
3. `Tr f(D/Lambda)` is by construction a **cutoff trace, a function of
   `Lambda`**; `zeta`-continuation defines a different object, one that
   discards `Lambda`-dependence by analytic continuation, and the spectral
   action does not license that step;
4. **hence the spectral action mandates the `Lambda`-carrying reading.**

And the limits, stated plainly:

- this argues from the **structure** of the trace and the locality of
  heat-kernel coefficients; it is **not** a first-principles evaluation of
  `Tr f(D/Lambda)` on the actual `S^3/T^* x S^1/Z_2` geometry with its Wilson
  line, which this gate does not perform;
- it is scoped to the fermionic colour channel, as Gates 633 and 637 were;
- the reason the charged sectors are not exponentially suppressed — Poisson
  resummation would suppress them for a smooth summand — is the logarithm's
  own singularity, i.e. an infrared sensitivity of exactly the kind Ghilencea
  flags at Wilson-line points where massless Kaluza--Klein states appear.
  The certificate must record this as the argument's soft spot.

## 7. Scope

No metric, profile or Gate-583 observable.  No edit to Script 198, Gates
633--637, the monolith, or any predictions-ledger row.  **If this gate reaches
a verdict, acting on it — including discharging row 7's resolution condition —
remains an author decision.**

## 8. Registered exits

1. **EXIT S — SPECTRAL ACTION MANDATES THE CUTOFF READING:** the logarithm is
   carried entirely by holonomy-charged sectors, the neutral sector
   contributes exactly zero, and all three routes agree.  Row 7's resolution
   condition is met in the `zeta`-is-not-mandated direction.
2. **EXIT Z — SPECTRAL ACTION MANDATES ZETA:** the logarithm is carried by the
   holonomy-neutral sector, hence is local, hence belongs in `a_4` — and a
   local invariant cannot carry `ln(Lambda/M_KK)`, so the coefficient must
   vanish and the committed value is vindicated.
3. **EXIT N — UNDECIDED:** the decomposition is mixed, or the three routes
   disagree, so the structural argument does not select a prescription.
4. **EXIT C — ANCHOR FAILURE.**
5. **EXIT P — PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 9. Audited evaluation record (2026-08-17)

```text
21/21 checks passed
EXIT S -- SPECTRAL ACTION MANDATES THE CUTOFF READING
COMMON_ID=sc638-493eeb619beb6853d321
PAYLOAD_SHA256=493eeb619beb6853d321fee837f36c2f57a54e9a01cfc766ea18f07b8ee13827
```

### 9.1 The coefficient, three ways

```text
Fourier / holonomy sum   sum_{k!=0} chat_k/(1-omega^k)   1.8518518519
closed form (derived)    -(sum_j j c_j)/P = 50/27        1.8518518519
numerical Abel limit     lim_{r->1} sum_l c_l r^l        1.851854
Gate 637's measured |A|                                  1.8518518519
```

Route 2 is derived in the certificate by L'Hopital on
`(sum_j c_j r^j)/(1-r^P)`, not asserted, and is exact.  The numerical Abel
limit is shown converging (`1.85203704 -> 1.85187037 -> 1.85185370`).

### 9.2 The decisive decomposition

```text
holonomy-NEUTRAL amplitude |chat_0| = 0.00e+00      <- carries NOTHING
holonomy-CHARGED support   k = {2, 4, 8, 10}
   k = 2    +0.694444
   k = 4    +0.231481   (Z_3 sublattice, k a multiple of P/3 = 4)
   k = 8    +0.231481   (Z_3)
   k = 10   +0.694444
charged total = 1.8518518519 = the whole coefficient
```

**The logarithm is carried entirely by holonomy-charged sectors.  The
holonomy-neutral sector — the part of the spectrum blind to the Wilson line —
contributes exactly zero.**

### 9.3 The verdict

1. A flat Wilson line has zero field strength, so it contributes to **no**
   local heat-kernel invariant.  The logarithm being holonomy-carried means it
   is **absent from `a_4` by construction**.
2. **The locality argument for `zeta` is therefore true and decides nothing.**
   `a_4` really cannot carry `ln(Lambda/M_KK)` — and the logarithm was never in
   `a_4`.  The asymptotic expansion is not the trace, and what the expansion
   misses is still in `Tr f(D/Lambda)`.
3. `Tr f(D/Lambda)` is by construction a **cutoff trace, a function of
   `Lambda`**.  `zeta`-continuation defines a different object, one that
   discards `Lambda`-dependence by analytic continuation — a step the spectral
   action does not license.

**Hence the spectral action mandates the `Lambda`-carrying reading**, and the
committed `delta_split = +0.0174` is not what its own regulator returns.

### 9.4 What this does not establish

- It argues from the **structure** of the trace and the locality of
  heat-kernel coefficients.  It is **not** a first-principles evaluation of
  `Tr f(D/Lambda)` on the actual `S^3/T^* x S^1/Z_2` geometry with its Wilson
  line, which this gate does not perform.
- It is scoped to the fermionic colour channel, as Gates 633 and 637 were.
- **The argument's soft spot, recorded rather than buried:** Poisson
  resummation would suppress the holonomy-charged sectors exponentially for a
  *smooth* summand.  What defeats that suppression here is the logarithm's own
  singularity — an infrared sensitivity of exactly the kind flagged in the
  literature at Wilson-line points where massless Kaluza--Klein states appear.
  A sharper treatment of that infrared region could change the coefficient; it
  is unlikely to restore a `Lambda`-independent answer, but this gate does not
  exclude it.

### 9.5 Scope

Row 7's resolution condition is **met in the direction that `zeta` is not
mandated**, but the row is **not** discharged here: no predictions-ledger row,
no monolith text and no gate is edited by this certificate.  Acting on the
verdict is an author decision.

Process note: the first run passed all 21 checks and then crashed in payload
serialization on a `numpy.bool_`; the cast was added and the run repeated.  No
check, tolerance or exit was altered.
