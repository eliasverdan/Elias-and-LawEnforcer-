# Gate 634: the L/R channel — does the Z3 grading source a non-universal log where row 11 needs one? (v94)

**Planned certificate:** `scripts/634_lr_channel_split.py`

**Registration frozen on 2026-08-17 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Gate
633, Script 198, Gates 426 and 446, their notes, the predictions ledger and
the monolith are read-only inputs.

**A hand scout preceded this registration and is disclosed in full in §2.**
Everything the scout established is stated there so that no obligation below
can be read as a blind confirmation.  **What is NOT scouted and is registered
blind: every `SU(2)_R` quantity, the value of `A_R - A_L`, and the comparison
against Gate 446's `21.3`.**

## 1. Question

Gate 633 established that the Z3-split deviation sums carry a genuine,
exactly-derived logarithmic dependence on `Lambda` in the **colour** channel,
which the committed matching removes by prescription.  It explicitly declined
the channel that matters for predictions row 11 — `alpha_R^-1 - alpha_L^-1`,
where Gate 446 records a requirement of **21.3** units against a committed
supply of **1.3** — for want of `SU(2)` Dynkin data in Script 198's frozen
table.

This gate supplies that data, or proves it cannot be supplied.

> Does the committed Z3 grading source a non-universal logarithm in the
> `L/R` channel, and if so, how large is it against the 21.3 that row 11
> would need?

## 2. Disclosed scout

By hand, before this registration:

1. **The grading is identified.** Script 198's frozen colour table is exactly
   reproduced by `q = X mod 3`, where `X` is the `SO(10) -> SU(5) x U(1)`
   charge in the normalisation `16 = 10_1 + 5bar_{-3} + 1_5` and
   `45 = 24_0 + 1_0 + 10_4 + 10bar_{-4}`:

   ```text
   16: q=0 -> 5bar (T3 = 1/2)   q=1 -> 10 (3/2)   q=2 -> 1 (0)
   45: q=0 -> 24+1 (T3 = 5)     q=1 -> 10 (3/2)   q=2 -> 10bar (3/2)
   ```

   Both rows match 198 exactly.  **Consequence: each `q`-sector is a complete
   `SU(5)` irrep.**

2. **`T_L` equals `T_3` sector by sector** (`1/2, 3/2, 0` and `5, 3/2, 3/2`),
   because the `SU(3)` and `SU(2)_L` indices of an `SU(5)` irrep in the
   standard embedding coincide.  So the scout expects `A_L = A_4` and a
   **zero** non-universal log in the `SU(4)`/`SU(2)_L` difference — the
   equal-shift theorem reappearing.

3. **`SU(2)_R` is not inside that `SU(5)`, and its doublets are split across
   `q`-sectors:**

   ```text
   (u^c, d^c):  u^c in 10 (q=1),  d^c in 5bar (q=0)   -- SPLIT
   (nu^c, e^c): nu^c in 1 (q=2),  e^c in 10  (q=1)    -- SPLIT
   ```

   **The grading respects `SU(3)` and `SU(2)_L` but breaks `SU(2)_R`.**  This
   is the structural reason the `L/R` channel is the one that *can* carry a
   non-universal log, and it is why this gate exists.

4. **The required magnitude, pre-registered.**  A log coefficient `A`
   contributes `-(A/2pi) ln(N/12)` with `ln(N/12) = ln(11059) = 9.311` at the
   committed window.  Reaching Gate 446's `21.3` therefore needs

   \[
     |A_R - A_L| \;=\; \frac{21.3 \times 2\pi}{9.311} \;=\; \mathbf{14.37}.
   \]

   For scale, Gate 633's coefficients were `A_ferm = -50/27 = -1.85`,
   `A_vec = +110/27 = +4.07`, `A_total = +20/9 = +2.22`.  **14.37 is about
   3.5x the largest coefficient the machinery has produced.**  This number is
   frozen here so that the comparison cannot be adjusted after the fact.

## 3. Obligation 1 — rederive 198's colour table (anchor)

The certificate must build the `SU(5)` branching from scratch — `5bar`, `10`,
`1`, `24` in `(SU(3), SU(2))` content with `T(fund) = 1/2`, `T(adj_3) = 3`,
`T(adj_2) = 2` — assign `q = X mod 3` from the declared normalisation, and
**reproduce `T3_16` and `T3_45` exactly as Script 198 froze them.**

Failure is `EXIT C`.  Without this the sector identification is unvalidated
and no `SU(2)` number computed downstream may be believed.

## 4. Obligation 2 — the `SU(2)_L` table and the equal-shift anchor

Compute `T_L` per sector by the same machinery and form the deviation
sequence and log coefficient `A_L`.

The scout expects `A_L = A_4` exactly, hence **zero** non-universal log in the
`SU(4)`/`SU(2)_L` difference.  If that holds it is a **second anchor**: the
gate has independently reproduced Gate 446's equal-shift/no-content theorem
from a completely different construction.  If it fails, the machinery
contradicts a committed theorem and the gate must stop — `EXIT C`.

## 5. Obligation 3 — exhibit the `SU(2)_R` splitting

The certificate must **derive**, not assert, that each `SU(2)_R` doublet has
its two components in different `q`-sectors, by tracking the `X` charge of
every one of the sixteen states of one generation and grouping them into
`SU(2)_R` doublets.  It must print the resulting split explicitly.

If, contrary to the scout, the doublets turn out `q`-homogeneous, then
`A_R = A_L` and the `L/R` channel carries no non-universal log at all — a
clean negative that closes this route.  That is `EXIT Z`.

## 6. Obligation 4 — the index problem, honestly

A Dynkin index is defined for a representation.  **Half a doublet is not one.**
The certificate may not quietly assign an index to a split sector.  It must
do exactly one of:

- **(a)** derive a well-defined `SU(2)_R` beta-function contribution for the
  split content, stating the precise sense in which it is defined — the
  natural candidate is the Cartan `T^3_R` normalisation, in which each doublet
  component carries `1/4` and a complete doublet recovers `1/2` — **together
  with an explicit statement of what is lost**, namely that the off-diagonal
  generators require the full doublet, so the object computed is the
  `U(1)_{T^3_R}` running and coincides with `SU(2)_R` running only where the
  tower is doublet-complete; or
- **(b)** declare the assignment underivable from committed content and
  return `EXIT H`, naming the missing object.

**Route (a) is permitted only with its caveat stated in the certificate's own
output**, not only in this note.  A number produced under (a) is conditional
on that reading and must be labelled so everywhere it appears.

## 7. Obligation 5 — the comparison, and the anti-tuning clause

Compute `A_R`, `A_L`, `A_R - A_L`, and the implied contribution over the
committed window.  Compare against the **14.37** frozen in §2.4.

**Anti-tuning clause, binding:**

1. The sector index tables must be fixed by the derivation and **validated
   against the Obligations 1 and 2 anchors before any `SU(2)_R` number is
   computed**.  The certificate must order its checks that way.
2. No normalisation, sign or content choice may be revisited after the
   `A_R - A_L` value is known.  If the first run produces a value and a later
   run changes it, both runs must be reported, as in Gate 633 §10.7.
3. **A result near 14.37 would be a rescue of predictions row 11 and is
   therefore the outcome requiring the most scrutiny, not the least.**  The
   certificate must, in that case, additionally report how much of the value
   comes from route (a)'s Cartan reading, and must not present the row as
   rescued — promotion remains an author decision on a conditional number.
4. Order-of-magnitude agreement is not agreement.  The certificate reports the
   ratio to 14.37 and nothing is inferred from proximity alone.

## 8. Scope

The gate computes no metric, no profile, no Gate-583 observable and nothing in
the solar sector.  It does **not** re-adjudicate Gate 633's prescription
question, which remains open.  It does **not** edit Script 198, the monolith,
or any predictions-ledger row.  Whatever it finds, promotion, retirement and
un-parking remain author decisions.

Arithmetic note: branching, indices, sector tables and log coefficients are
exact rationals and must be reported as such.  Only the window arithmetic and
the ratio to 14.37 are floating point.

## 9. Registered exits

1. **EXIT A — NON-UNIVERSAL LOG PRESENT, BELOW REQUIREMENT:** both anchors
   hold, the splitting is derived, `A_R - A_L != 0`, and its magnitude is
   materially below 14.37.  The `L/R` channel carries a real non-universal log
   that the committed matching removes, but it does not account for row 11's
   deficit.
2. **EXIT R — NON-UNIVERSAL LOG AT THE REQUIRED SCALE:** as EXIT A, but the
   magnitude reaches 14.37 within a stated tolerance.  Reported as a
   **conditional** result under §6(a) with the full scrutiny of §7.3; no row is
   promoted by the certificate.
3. **EXIT Z — NO SPLITTING:** the `SU(2)_R` doublets are `q`-homogeneous,
   `A_R = A_L`, and the channel carries no non-universal log.  Route closed
   negative.
4. **EXIT H — INDEX UNDERIVABLE:** route (b) of Obligation 4.
5. **EXIT C — ANCHOR FAILURE:** 198's colour table is not reproduced, or
   `A_L != A_4` contradicting equal-shift.
6. **EXIT P — PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 10. Audited evaluation record (2026-08-17)

```text
26/26 checks passed
EXIT A -- NON-UNIVERSAL LOG PRESENT, BELOW REQUIREMENT
COMMON_ID=sc634-a3a4fa00d12bfc1bcbd8
PAYLOAD_SHA256=a3a4fa00d12bfc1bcbd809c669d2b3ba7ae0620aca7712ef25d3a5f67aee1335
```

*(As in Gate 633, the payload embeds its input inventory, so appending this
record changes the common ID; the physics is unaffected.)*

### 10.1 Both anchors hold

**Obligation 1.**  Script 198's frozen colour table is **rederived** from
`SU(5)` branching with `q = X mod 3`: `T3_16 = (1/2, 3/2, 0)` and
`T3_45 = (5, 3/2, 3/2)`, exactly as frozen.  The grading is therefore
identified, and each `q`-sector is a complete `SU(5)` irrep.

**Obligation 2.**  `T_L` equals `T_3` sector by sector, hence
`A_L = A_4 = -50/27` and the `SU(4)`/`SU(2)_L` difference carries **zero**
non-universal log.  **Gate 446's equal-shift/no-content theorem is thereby
reproduced from a construction that shares nothing with it**, and the
coefficient regresses against Gate 633's `-50/27`.

A third, independent check: the `SO(10)` weight route reproduces both
`SU(2)_L` sector tables.  Only after all of this did the certificate compute
any `SU(2)_R` quantity, per the binding clause of §7.

### 10.2 The splitting is real (Obligation 3)

```text
                     q=0     q=1     q=2
   colour  16        1/2     3/2       0
   SU(2)L  16        1/2     3/2       0
   SU(2)R  16        3/4       1     1/4     <-- differs
   colour  45          5     3/2     3/2
   SU(2)R  45          3     5/2     5/2     <-- differs
```

Totals are correct (`2` and `8`), so the difference is a redistribution across
sectors, not a miscount.  **All four `SU(2)_R` doublets of the 16 are split**,
into sector pairs `(0,1)` and `(1,2)`.

The vector sector is more asymmetric still: the `SU(2)_L` adjoint sits
**entirely** at `q=0` (`2, 0, 0`) while the `SU(2)_R` adjoint is spread over
`q=1,2` (`0, 1, 1`).

### 10.3 The answer (Obligation 5)

```text
A_R(ferm) = -11/27          dA_ferm = +13/9   = +1.4444
                            dA_vec  = -44/9   = -4.8889
                            dA_TOTAL= -31/9   = -3.4444
```

The fermionic and vector contributions have **opposite signs and partly
cancel**, with the vector piece dominating.

| | |
|---|---|
| obtained `|A_R - A_L|` | **3.4444** |
| required (frozen in §2.4) | **14.3735** |
| ratio | **0.2396** |
| implied `alpha_R^-1 - alpha_L^-1` | **+5.104** |
| required (Gate 446) | **21.3** |

### 10.4 Reading

**Row 11 is not rescued.**  The Z3 grading does source a genuine, exactly
computed non-universal logarithm in precisely the channel row 11 needs — the
structural expectation was right — but it is **about four times too small**.
Even added to the committed `1.3` from the `Delta` multiplet, the total `6.4`
falls `3.3x` short of `21.3`.  The rescue route opened by Gate 633 is
therefore **closed by computation**, not by assumption.

What survives is smaller but not nothing: **the committed matching sets to
zero a contribution of about `5.1` units in the `L/R` channel** — roughly four
times the size of the only `L/R`-asymmetric effect the programme had
previously identified.  That is a statement about the completeness of the
committed matching, not about row 11.

**Conditionality, stated as required.**  Every `SU(2)_R` number here is
computed in the Cartan `T^3_R` normalisation (§6 route (a)).  Off-diagonal
`SU(2)_R` generators require the full doublet, so the object computed is
`U(1)_{T^3_R}` running, coinciding with `SU(2)_R` running only where the tower
is doublet-complete.  Since the finding is a **negative** — the value is too
small — this caveat cannot be doing favourable work: a reading that restored
the off-diagonal generators would have to increase the result fourfold to
matter, and no such mechanism is exhibited.

### 10.5 Disclosed correction (first run, 24/26)

The first run returned **EXIT P** on two provenance checks that matched note
prose across markdown line wraps — **the same defect class that failed Gate
633's first run**, whose lesson I did not carry over.  Whitespace
normalisation fixed both.  **No physics check failed in either run, and every
number in §10.1–10.3 is identical between the two runs.**

### 10.6 Scope

No predictions-ledger row is promoted, retired, un-parked or rescoped; no
monolith text is edited; Script 198 and Gate 633 are unmodified.  Gate 633's
prescription question is untouched and remains open.  All promotions are
author decisions on this evidence.
