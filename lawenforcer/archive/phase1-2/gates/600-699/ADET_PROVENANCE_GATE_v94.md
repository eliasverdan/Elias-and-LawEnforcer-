# Gate 636: the provenance of `A_DET = 28.621`, and the resolution of Gate 635's EXIT H (v94)

**Planned certificate:** `scripts/636_adet_provenance.py`

**Registration frozen on 2026-08-17 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Scripts
188, 196, 197, 198, Gates 633--635 and their notes, the monolith and the
predictions ledger are read-only inputs.

**THIS GATE IS NOT BLIND.**  Gate 635 returned `EXIT H` naming one missing
item — the provenance of `A_DET = 28.621` — and that item was then located by
hand.  The answer is stated in §2 before any obligation is written.  **The
value of this certificate is machine-checkable reproduction and structural
proof, not discovery**, and it must not be read or presented as an independent
confirmation of its own scout.

## 1. Question

Gate 635 established that the two-scale gap — carrying predictions row 7
(`m_mu/m_e` at `+0.3%`) and the `Lambda_det` normalisation — moves by
`d(gap)/d(delta) = 0` if `A_DET` can absorb a matching shift and by `= 1` if
it cannot, with no middle case, and that the committed record did not decide
which.

> Can `A_DET = 28.621` absorb a shift in the PS matching correction, or not?

## 2. The answer, stated up front

`A_DET` is **measured `alpha_s(M_Z)` propagated by QCD running to `M_3`**:

```text
1/alpha_s(M_Z) = 1/0.1180 = 8.4746          PDG input (Script 188 line 66)
  run to M_3 = 5.61e9, b = 7 flat                    = 28.456
  + n_f = 5 band below m_t                           = +0.068
  + two-loop QCD                                     = +0.364
  + the framework's own coloured soft scalars        = -0.267
                                                     = 28.621
```

Script 188 lines 90--92 (`a1_flat`) and 133--151 (`run_A`); the corrected value
is carried into Script 196 line 159 as `A_DET_CORR = 28.621  # sc.188` and
into Script 197 line 447 as the bare literal Gate 635 could not trace.

**The name is a misnomer.**  "DET" refers to the determinant-slaved *scale*
`M_3`, not to a determinant-derived coupling.  The determinant supplies the
endpoint of the running; the *normalisation* is a PDG measurement.

A measured input propagated by known running has **no freedom to absorb** a
theory-side correction.  Hence `d(gap)/d(delta) = 1` and row 7 is **exposed**.

## 3. Obligation 1 — reproduce the construction

Rebuild the running from Script 188's own source and reproduce, to stated
tolerance:

1. the flat `b = 7` value `28.456` and the corrected `28.621`;
2. the three correction deltas `+0.068`, `+0.364`, `-0.267`, which Script 188
   asserts in its own checks B1, B2 and B3;
3. `g(M_3) = 0.6626` at the corrected value.

Failure is `EXIT C`.

## 4. Obligation 2 — the structural proof (the load-bearing one)

Reproduction alone shows the number is *consistent* with a data run-up.  It
does not show the computation *cannot* absorb a shift.  The certificate must
therefore prove structurally, by parsing Script 188's abstract syntax tree:

1. that the initial condition of `run_A` is `1.0 / alphas_mz`, whose default
   is the module-level measured input `ALPHAS_MZ`;
2. that the transitive set of module-level names reachable from `run_A`,
   `a1_flat`, `b0_qcd` and `b1_qcd` contains **no determinant-side quantity**
   — specifically none of `LAMBDA_DET`, `DS_TWOINST`, `G_FROZEN`, `SEFF_FLAV`;
3. and, stated honestly rather than hidden, that `M_3` **is** determinant-slaved
   and does enter — as the integration endpoint only, not as a normalisation.

The distinction in (3) is the whole content of the gate and must be reported
explicitly, not buried: the determinant fixes *where* the running stops, and
the measurement fixes *what is running*.

## 5. Obligation 3 — the slope, from the committed record

The certificate must verify that Script 198 **already implements slope one**,
at line 275, as `gap_new = GAP_197 + delta_central` with its own comment that
the correction enters the `alpha_4^-1` side.  If so, the committed record was
never ambiguous about the slope — only about whether `A_DET` could compensate,
which Obligation 2 settles.

## 6. Obligation 4 — the paper

Verify that `28.621` appears in **no** `.tex` source: the number that decides
row 7's status is script-level only and never reached the monolith.  Report
either way.

## 7. Obligation 5 — the disclosure

Gate 635's §5 dichotomy was **mislabelled by me**, and the certificate must
record it.  Reading (i) was written as *"`A_DET` calibrated: fixed by matching
to data or to a chosen reference, so it absorbs `delta`"*.  That conflates two
different things:

- a **free normalisation fitted to data**, which does absorb a shift;
- a **measured input propagated by known running**, which cannot.

`A_DET` is the second.  Gate 635's `EXIT H` was nonetheless correct on its own
terms — the record genuinely did not fix the provenance — but its labels would
have mapped the true answer onto the wrong branch had the tie been broken by
argument, which §5 of that registration explicitly forbade.  **The prohibition
worked.**

## 8. Obligation 6 — the exposure, quantified

Report the two-scale gap under all three prescription readings from Gate 633
with the committed band, and state that the prescription question itself
remains **open** — this gate decides only that the choice has a consequence.

## 9. Scope

No prescription is chosen.  No metric, profile or Gate-583 observable.  No
edit to Scripts 188/196/197/198, to Gates 633--635, to the monolith, or to any
predictions-ledger row.  Promotion, retirement and un-parking remain author
decisions.

## 10. Registered exits

1. **EXIT E — EXPOSED; GATE 635's EXIT H RESOLVED:** the construction
   reproduces, the structural proof holds, `A_DET` carries no determinant
   normalisation and cannot absorb, and Script 198's slope one is confirmed.
2. **EXIT M — MOOT:** contrary to §2, the structural proof fails — a
   determinant-side quantity does enter the normalisation, or Script 198 does
   not implement slope one — so the gap is invariant after all and Gate 633's
   row-7 flag is withdrawn.
3. **EXIT C — ANCHOR FAILURE:** Script 188's own numbers cannot be reproduced.
4. **EXIT P — PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 11. Audited evaluation record (2026-08-17)

Final report, first run, no correction required:

```text
22/22 checks passed
EXIT E -- EXPOSED; GATE 635's EXIT H RESOLVED
COMMON_ID=sc636-02bf36b6de7883f76039
PAYLOAD_SHA256=02bf36b6de7883f76039cdee8fece552b4a30076ad0eb35a8482a67d425024cb
```

### 11.1 The construction reproduces exactly

```text
1/alpha_s(M_Z) = 8.4746   ->   run to M_3 = 5.61e9
  b = 7 flat                28.456
  + n_f = 5 band            +0.068
  + two-loop QCD            +0.364
  + coloured soft scalars   -0.267
  = A_DET                   28.621        g(M_3) = 0.6626
```

All three deltas reproduce Script 188's own checks B1/B2/B3, and the literal
is confirmed carried into Scripts 196, 197 and 198.

### 11.2 The structural proof

- `run_A`'s initial condition is `1.0 / alphas_mz`, defaulting to the
  module-level `ALPHAS_MZ = 0.1180`, which Script 188 line 66 labels *"paper
  input"*.
- The transitive module-level names reachable from `run_A`, `a1_flat`,
  `b0_qcd`, `b1_qcd` are exactly `{ALPHAS_MZ, MZ, MT, COLOURED_SOFT}`.
  **Determinant contaminants: NONE.**
- `M_3` is determinant-slaved and does enter — but `run_A` never references
  it; it arrives as `mu_end` from the caller.  **The determinant fixes where
  the running stops; the measurement fixes what is running.**

A measured input propagated by known running has no free parameter to
compensate a theory-side shift.  **`A_DET` cannot absorb.**

### 11.3 The slope was never actually ambiguous

Script 198 line 275 reads `gap_new = GAP_197 + delta_central`, with its own
comment that the correction *"enters the alpha_4^-1 side"*.  **The committed
record already implements slope one.**  Gate 635's open question was never
about the slope — only about whether `A_DET` could compensate, which §11.2
settles.

### 11.4 The number is not in the paper

42 `.tex` sources scanned; `28.621` appears in **none** of them.  The constant
that decides predictions row 7's status is script-level only and never reached
the monolith.

### 11.5 The exposure

| prescription | two-scale gap | |
|---|---|---|
| zeta (committed) | `+0.283` | `+0.8 sd` |
| sharp, fermion | `+3.760` | `+10.9 sd` |
| sharp, fermion + vector | `-3.927` | `-11.4 sd` |

**Gate 633's row-7 flag stands.**  The prescription question is load-bearing:
nothing in the chain absorbs the difference between these readings.

### 11.6 Disclosure — my own mislabelling in Gate 635

Gate 635 §5 wrote reading (i) as *"`A_DET` calibrated: fixed by matching to
data or to a chosen reference, so it absorbs `delta`"*.  That conflates a
**free normalisation fitted to data** (which absorbs) with a **measured input
propagated by known running** (which cannot).  `A_DET` is the second, so the
true answer would have mapped onto the wrong branch of my own dichotomy.

Gate 635's `EXIT H` was nonetheless correct on its own terms — the record
genuinely did not fix the provenance — and its §5 clause forbidding the
certificate from breaking the tie by argument is precisely what stopped the
mislabelling from propagating into a wrong verdict.  **The prohibition
worked**, and that is the process point worth keeping.

### 11.7 Scope

No prescription chosen; Gate 633's regularisation question remains open and is
now demonstrably load-bearing.  No row promoted, retired, un-parked or
rescoped; no monolith edit; Scripts 188/196/197/198 and Gates 633--635
unmodified.  All promotions are author decisions.
