# Gate 635: is the prescription question observable at all? (v94)

**Planned certificate:** `scripts/635_prescription_absorbability.py`

**Registration frozen on 2026-08-17 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Gates
633 and 634, Scripts 197, 198, 426, 446, their notes, the predictions ledger
and the monolith are read-only inputs.

**A hand scout preceded this registration and is disclosed in §2.**  **What is
registered blind: the verdict of Obligation 3, and therefore the exit.**

## 1. Question

Gate 633 established that the committed PS matching `delta_split` is a finite
part chosen by prescription from an object carrying genuine `Lambda`
dependence, and flagged the two-scale gap — which carries predictions row 7
(`m_mu/m_e` at `+0.3%`) and the `Lambda_det` normalisation — as exposed at the
`10-11 sd` level.

Gate 634 then supplied something that changes the shape of that flag:
**`A_L = A_4` exactly.**  Only *differences* of couplings are observable in a
coupling ratio, and a shift common to every gauge factor is absorbed into the
bare coupling.  So the colour-channel logarithm Gate 633 found may be a pure
common shift, and pure common shifts are not observable in ratios.

> Does the `Lambda`-dependent logarithm have **any** observable consequence in
> the committed chain, or is it absorbed by the committed normalisations?

If it is absorbed everywhere, the prescription question is **moot** and Gate
633's alarm about row 7 was misplaced.  If it survives somewhere, that place
is named and quantified.

## 2. Disclosed scout

1. Gate 634's difference matrix gives `A_L - A_4 = 0` and
   `A_R - A_L = -31/9`.  So in coupling *ratios* the entire non-universal
   content sits in the `R` channel, and Gate 634 already showed it is `4x`
   too small for row 11.
2. The two-scale gap is **not** a coupling ratio.  Script 197 lines 447--457
   compute

   ```text
   A_DET = 28.621                      # determinant-side alpha_4^-1 at M_3
   A_fl  = (12/pi) * (S_EFF - dS)      # flavour-ladder side, instanton action
   gap   = A_DET - A_fl
   ```

   and Script 198 line 275 adds `delta_split` to the `alpha_4^-1` side.  The
   two sides are anchored by **different physics** — a determinant and an
   instanton action — so a common shift has no *a priori* reason to cancel.
3. **The decisive unresolved fact:** whether `A_DET` is *calibrated* (in which
   case a common shift is absorbed by recalibration and the gap is invariant)
   or *derived* (in which case the shift is real and the gap moves).  Gate 446
   contains the sentence *"the colour normalization was always calibrated,
   never derived from the equality"*, which points toward calibrated but is
   about the `N_g = 12` equality, not about `A_DET`'s provenance.
4. **Not scouted:** how that adjudicates.  I do not know whether committed
   sources determine `A_DET`'s provenance sharply enough to decide.

## 3. Obligation 1 — anchors

Reproduce from the committed certificates, not from this note:

- Gate 633's `A_4(ferm) = -50/27` and combined `A_total = +20/9`;
- Gate 634's `A_L - A_4 = 0` and `A_R - A_L = -31/9`;
- Script 197's `A_DET`, `S_EFF`, `TO_A` and the committed `gap = +0.283`;
- Script 198's `delta_split = +0.0174` and its entry point into the gap.

Failure is `EXIT C`.

## 4. Obligation 2 — the observable decomposition

Report the full `3x3` difference matrix `A_i - A_j` over `{4, L, R}` for the
fermionic, vector and combined content, and state explicitly:

1. which part is a **common shift** (unobservable in ratios), and
2. which part is **non-universal** (observable in ratios).

The certificate must derive, not assert, that a common shift cancels in every
coupling *ratio*, by exhibiting the cancellation algebraically.

## 5. Obligation 3 — the two-scale gap invariance test (BLIND)

This is the crux and the certificate must not decide it by preference.

Model the gap as a function of a common shift `delta` applied to
`alpha_4^-1(M_3)`, and determine `d(gap)/d(delta)` under each of the two
readings of `A_DET`'s provenance:

- **(i) `A_DET` calibrated:** the determinant normalisation is fixed by
  matching to data or to a chosen reference, so it absorbs `delta` and
  `d(gap)/d(delta) = 0`.  The gap is invariant and row 7 is **not** exposed.
- **(ii) `A_DET` derived:** the determinant side is computed independently of
  `alpha_4`, so `d(gap)/d(delta) = 1` and the gap moves by the full shift.
  Row 7 **is** exposed at the magnitude Gate 633 reported.

The certificate must then attempt to **adjudicate** between (i) and (ii) from
committed sources only.  It must:

1. locate and quote verbatim every committed statement bearing on `A_DET`'s
   provenance, including Gate 446's calibration sentence and Script 197's own
   surrounding text;
2. state whether those statements determine the reading **uniquely**;
3. if they do not, return `EXIT H` and name precisely the missing
   documentation — **this is a permitted and expected outcome, not a
   failure**, and the certificate may not break the tie by argument.

**Binding:** the certificate may not select a reading because it yields a
tidier verdict.  If the sources are silent or contradictory, that is the
finding.

## 6. Obligation 4 — the observable ledger

For each committed observable that could see `delta_split`, label it
`ABSORBED`, `EXPOSED`, or `UNDETERMINED`, with the reason:

- predictions row 11 (gauge relation) — via the `R` channel only;
- the two-scale gap and predictions row 7 (`m_mu/m_e`) — per Obligation 3;
- the `Lambda_det` normalisation;
- predictions row 1 (`m_H` chain) — the certificate must first establish
  whether `delta_split` enters it at all, and say so either way.

## 7. Scope

No metric, profile or Gate-583 observable.  The gate does **not** choose a
regularisation prescription — Gate 633 left that open and this gate leaves it
open.  It asks only whether the choice has consequences.  It does not edit
Script 197, Script 198, Gate 633, Gate 634, the monolith, or any
predictions-ledger row.  Promotion, retirement and un-parking remain author
decisions.

Arithmetic note: the coefficients and the difference matrix are exact
rationals; the gap arithmetic is floating point, as in Scripts 197 and 198.

## 8. Registered exits

1. **EXIT M — MOOT:** every committed observable is `ABSORBED`.  The
   prescription question has no consequence and Gate 633's row-7 flag is
   withdrawn by computation.
2. **EXIT E — EXPOSED:** at least one committed observable is `EXPOSED`, named
   and quantified.
3. **EXIT S — SPLIT:** some `ABSORBED`, some `EXPOSED`, none `UNDETERMINED`.
4. **EXIT H — UNDETERMINED:** the committed record does not fix `A_DET`'s
   provenance, so the two-scale gap's exposure cannot be decided.  The missing
   documentation is named.  **This is a legitimate result.**
5. **EXIT C — ANCHOR FAILURE.**
6. **EXIT P — PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 9. Audited evaluation record (2026-08-17)

Final report, first run, no correction required:

```text
23/23 checks passed
EXIT H -- UNDETERMINED: A_DET's PROVENANCE NOT FIXED BY THE RECORD
COMMON_ID=sc635-4f8173ffe034567142e5
PAYLOAD_SHA256=4f8173ffe034567142e5f678a574edd88e48bd105ecdf9cfe7da2022527744f4
```

### 9.1 Obligation 2 — the decomposition, and a real simplification

```text
A_L - A_4 = 0        COMMON SHIFT -- cancels identically in every coupling
                     difference, exhibited algebraically
A_R - A_L = -31/9    fermion + vector; the ONLY non-universal content
```

**Gate 633's colour-channel logarithm is a pure common shift.**  Common shifts
are absorbed into the bare coupling and are unobservable in any coupling
ratio.  So for ratio observables the whole prescription question reduces to
the `R` channel — which Gate 634 already measured at `4x` too small for row
11.  **Row 11 is now fully adjudicated by Gates 633 and 634 together, and the
prescription question does not reopen it.**

### 9.2 Obligation 3 — the crux, undecided

The two readings are cleanly distinguishable:

```text
d(gap)/d(delta):   A_DET calibrated -> 0      A_DET derived -> 1
```

So the two-scale gap is either completely invariant or moves by the full
shift.  There is no middle case, and Gate 633's `10-11 sd` figure is correct
under exactly one of them.

**The committed record does not choose.**  Three statements bear on `A_DET`'s
provenance and none fixes it:

1. Gate 446's *"the colour normalization was always calibrated, never derived
   from the equality"* — but this is about the `N_g = 12` equality, not about
   `A_DET`;
2. Script 197's *"normalisation is anchored downstream (D_req/Lambda_det), not
   derived"* — about the `V_CW` normalisation, again not `A_DET`;
3. **`A_DET = 28.621` in Script 197 is a bare numeric literal with no
   provenance comment and no derivation in the script.**

The certificate is bound by §5 not to break the tie by argument, and did not.

### 9.3 Obligation 4 — the observable ledger

| observable | status | reason |
|---|---|---|
| row 11 (gauge relation) | **ABSORBED** (common part) / **EXPOSED** (`R` only) | `R` log is real but `4x` short — Gate 634 |
| two-scale gap + row 7 (`m_mu/m_e`) | **UNDETERMINED** | turns entirely on `A_DET`'s provenance |
| `Lambda_det` normalisation | **UNDETERMINED** | same dependency |
| row 1 (`m_H` chain) | **ABSORBED** | checked, not assumed: `delta_split` is a gauge-sector matching correction and the `m_H` chain consumes `lambda_PS` boundary data, not `delta_split` |

### 9.4 Reading

The prescription question is **narrower than Gate 633 implied and sharper than
it looks.**  Three of the four exposed surfaces close — two absorbed, one
already quantified and too small.  Everything now rests on a single
undocumented number.

**The finding is that `A_DET = 28.621` is load-bearing and undocumented.**  Its
provenance decides whether predictions row 7's `+0.3%` `m_mu/m_e` result is
untouched or sits at `10-11 sd`, and the committed record cannot say which.
This connects to the standing script-debt item recorded in the 2026-07-04 gap
evaluation (hard-coded constants, never actioned, classified
MAJOR-verification): **that debt is now demonstrated to be load-bearing rather
than cosmetic, at one specific location.**

The missing documentation is named precisely: *how `A_DET = 28.621` is
obtained — whether by calibration against measured `alpha_s`, or derived from
the determinant chain independently of gauge data.*  One sentence of
provenance, or one line of derivation, converts this `EXIT H` into `EXIT M` or
`EXIT E`.  Nothing else is required.

### 9.5 Scope

No prescription was chosen; Gate 633's regularisation question remains open
and untouched.  No row promoted, retired, un-parked or rescoped; no monolith
edit; Scripts 197, 198 and Gates 633, 634 unmodified.  All promotions are
author decisions.
