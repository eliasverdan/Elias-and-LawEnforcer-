# Gate 637: the two-regulator test — is the Z3-split logarithm scheme-independent? (v94)

**Planned certificate:** `scripts/637_two_regulator_test.py`

**Registration frozen on 2026-08-17 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Gates
633--636, Script 198, their notes, the monolith and the predictions ledger are
read-only inputs.

**A hand scout preceded this registration and is disclosed in §2.**  **What is
registered blind: every numerical result of Obligations 2--5, and therefore
the exit.**

## 1. Question

Gates 633--636 established that the committed matching `delta_split = +0.0174`
is a prescription-chosen finite part of an object carrying `Lambda`
dependence, that nothing in the chain absorbs the difference, and that
predictions row 7 (`m_mu/m_e` at `+0.3%`) therefore turns on the prescription.

Gate 633 did **not** settle which prescription is right, and neither did the
literature survey: the standard KK statement — power-law terms are
scheme-dependent, logarithmic terms universal — is asserted in sources read
only at abstract level, is drawn largely from 4D `N=1` supersymmetric
settings that do not apply here, and carries an explicit warning that
special Wilson-line points where massless KK states appear are where the
subtleties live.  The committed model sits at exactly such a point.

So the question is settled internally, not bibliographically:

> Is the `ln Lambda` coefficient of the Z3-split sum the **same** across
> genuinely different ultraviolet regulators?

If it is, the logarithm is regulator-independent and the committed
zeta prescription — which returns a `Lambda`-independent constant — discards a
physical term.  If it is not, the logarithm is scheme-dependent and the
committed choice is defensible.

## 2. Disclosed scout

An analytic argument, worked out before this registration:

By Abel summation, for a period-`P` zero-mean sequence `c_l` weighted by a
smooth cutoff profile, the coefficient of `ln Lambda` is the **mean of the
partial-sum sequence** `C(L) = sum_{l<L} c_l`, not the first moment directly.
For the committed fermionic sequence

```text
c   = (25/9, 0, 0, 0, -25/9, 0, 25/9, 0, 0, 0, -25/9, 0)
C(L) = (0, 25/9, 25/9, 25/9, 25/9, 0, 0, 25/9, 25/9, 25/9, 25/9, 0)
mean of C over one period = (8 x 25/9)/12 = 50/27
```

which equals `|A|` from Gate 633 (`A = -50/27`).  **So the scout expects a
smooth cutoff to reproduce the same logarithm the sharp cutoff gave**, by a
route that shares nothing with the sharp-truncation calculation.

**This is an expectation, not a result.**  It is disclosed so no obligation
below can be presented as an independent confirmation of it.  Nothing about
the actual regulator-by-regulator numbers, their agreement or disagreement,
their tolerances, or the oscillation behaviour was computed before this note
was frozen.

## 3. The regulator family

For a state of mass `M = x*Lambda`, write its one-loop contribution as
`L_rho(x)`, the regulated form of `ln(1/x)`.  Four genuinely different
ultraviolet treatments:

```text
(1) sharp momentum cutoff :  L(x) = -ln x  for x < 1,  0 for x >= 1
(2) proper-time / heat kernel: L(x) = (1/2) Gamma(0, x^2)
(3) Pauli-Villars         :  L(x) = (1/2) ln(1 + 1/x^2)
(4) double Pauli-Villars  :  L(x) = ln(1 + 1/x^2) - (1/2) ln(1 + 2/x^2)
```

and the committed zeta continuation, which returns a constant with no
`Lambda` argument at all.

Shape (2) is the framework-native one: the spectral action is `Tr f(D/Lambda)`,
a smooth cutoff at `Lambda`, and the heat-kernel form is its proper-time
representation.

The certificate defines

```text
S_rho(Lambda) = (1/2 pi) sum_l c_l L_rho(M_l / Lambda),   M_l = (l + 3/2) M_KK
```

normalised so that shape (1) at period-aligned cutoffs **reproduces Gate 633's
`delta_sharp` exactly**.  That identity is Obligation 1 and is the anchor.

## 4. Obligation 1 — anchor on Gate 633

Shape (1) must reproduce Gate 633's `delta_sharp` at period-aligned cutoffs
and its slope `+0.294731` per e-fold, to stated tolerance.  Failure is
`EXIT C`: without it the normalisation is not the committed one and no
comparison means anything.

## 5. Obligation 2 — the slopes (BLIND)

Evaluate `S_rho(Lambda)` for all four shapes over a ladder spanning at least
two decades in `Lambda`, summing far enough above the cutoff that the smooth
tails are numerically converged, and report the converged
`dS/d(ln Lambda)` for each with its numerical uncertainty.

The certificate must state its summation range and demonstrate tail
convergence, not assume it.

## 6. Obligation 3 — the universality test (BLIND)

Compare the four slopes.  Report whether they agree, and to what tolerance.
The comparison target `-A/(2 pi) = +0.294731` is fixed by Gate 633 and may not
be adjusted.

## 7. Obligation 4 — the complement (BLIND)

The literature claim has two halves and only one is about the logarithm.  The
certificate must also report the **constants** — `S_rho` at a common reference
`Lambda` minus the common log piece — and state whether they **differ** across
shapes.  Agreement of the logs *together with* disagreement of the constants
is the signature of a scheme-independent log; agreement of both would mean the
shapes are not genuinely independent and the test is weaker than claimed.

## 8. Obligation 5 — the oscillation (BLIND)

Gate 633 found the sharp sum swings `5.2150` units across the twelve residue
classes of the cutoff.  Report the corresponding spread for the smooth shapes.
If smooth regulators suppress it, that independently confirms Gate 633's
reading that the oscillation is a sharp-truncation artifact rather than
physics.

## 9. Obligation 6 — the honest reading

The certificate must state:

1. that agreement of the log across cutoff-type regulators does **not** by
   itself prove zeta wrong — zeta is not a cutoff scheme, and the finding is
   that it is the outlier among regulators that carry a scale;
2. that this gate computes the committed **fermionic colour-channel**
   sequence, and does not extend to the `R` channel or re-open row 11;
3. that no predictions-ledger row is promoted, retired, un-parked or
   rescoped, and no monolith text is edited.

Arithmetic note: `c_l` and `A` are exact rationals; the regulator sums and
slopes are floating point and must be reported as such with their convergence
evidence.

## 10. Registered exits

1. **EXIT U — LOG UNIVERSAL:** all four cutoff shapes agree on a nonzero
   `dS/d(ln Lambda)` matching `-A/(2 pi)`, while their constants differ.  The
   logarithm is regulator-independent, zeta is the outlier, and the committed
   `+0.0174` discards a term the regulators agree on.
2. **EXIT V — LOG NOT UNIVERSAL:** the shapes disagree on the slope beyond
   the stated tolerance.  The logarithm is scheme-dependent and the committed
   zeta choice is defensible on these grounds.
3. **EXIT Z — NO LOG:** the smooth shapes give slope consistent with zero,
   agreeing with zeta.  Gate 633's sharp logarithm was itself a truncation
   artifact and the committed value is **vindicated** — Gate 633's row-7 flag
   would then be withdrawn by computation.
4. **EXIT H — NOT CONVERGED:** tail convergence cannot be demonstrated.
5. **EXIT C — ANCHOR FAILURE.**
6. **EXIT P — PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 11. Audited evaluation record (2026-08-17)

```text
17/17 checks passed
EXIT U -- LOG UNIVERSAL
COMMON_ID=sc637-e5045cdb21972749033d
PAYLOAD_SHA256=e5045cdb21972749033d592038741370a774890bc736dd97033f04c0f305a483
```

### 11.1 The result

| regulator | `dS/d(ln Lambda)` | constant | oscillation |
|---|---:|---:|---:|
| sharp momentum cutoff | `+0.294772` | `+0.0173` | `~0` |
| proper-time / heat kernel | `+0.294731` | `-0.0676` | `~0` |
| Pauli--Villars | `+0.294731` | `+0.0175` | `~0` |
| double Pauli--Villars | `+0.294731` | `-0.0847` | `~0` |
| **zeta (committed)** | **`0.000000`** | `+0.0174` | — |

**Slope spread across four genuinely different ultraviolet regulators:
`4.03e-05`.  Constant spread: `0.1022`.**

Tail convergence is demonstrated rather than assumed: deltas fall by `~4` per
doubling of the summation range (`1/TAIL^2`), residual `~1e-5`, three orders
below the smallest effect measured.

### 11.2 The reading

This is the literature's claim, reproduced inside the committed model: **the
logarithm is regulator-independent and the constant is not.**  Four
regulators that share no construction agree on the `ln Lambda` coefficient to
five decimal places, and disagree on the constant at the `0.1` level.

**Zeta is the outlier, and precisely so:** its constant `+0.0174` sits right on
the sharp and Pauli--Villars constants (`+0.0173`, `+0.0175`), so it computes
the scheme-dependent constant correctly — **and has no logarithm at all.**
Zeta gives the constant and misses the running.

The physical value at the committed cutoff follows:

```text
S(Lambda_det) = 0.0173 + 0.294731 x ln(132709) = 0.0173 + 3.4768 = 3.494
```

which reproduces Gate 633's period-aligned `+3.4941` exactly, now by four
independent routes rather than one.

### 11.3 A correction to Gate 633's framing, and to this gate's own registration

Obligation 5 was registered expecting smooth shapes to suppress an oscillation
the sharp shape keeps.  **That expectation is false**, and the truth is
sharper: written in the physical per-state form `sum_l c_l ln(Lambda/M_l)`,
**no shape oscillates — including the sharp one** (all spreads `< 2e-4`).

The certificate then exhibits the exact identity

```text
S_sharp(N) - delta_633(N) = C(N) ln(N) / (2 pi),      C(N) = sum_{l<N} c_l
```

to a residual of `1.7e-6` (relative `3e-7`).  At `C = 25/9` this term is
`5.2149` — **exactly Gate 633's 5.2150 swing.**

So Gate 633's oscillation was never about sharp cutting.  It came from writing
the sum as `sum_l c_l ln(l + 3/2)`, which omits the `ln(Lambda) C(N)` piece
that makes the object cutoff-position independent.  **Gate 633 was right to
reject its raw sharp sum and right that its own stated reason was wrong; the
actual reason is now exact, and it is a third distinct reason from either of
the two previously on the record.**

### 11.4 Consequence

With `delta_split` at `+3.494` rather than `+0.0174`, and Gate 636 having shown
nothing absorbs it, the two-scale gap moves to `+3.760` — **`10.9 sd`**.

This gate does not promote that.  It establishes that among regulators
carrying a scale the logarithm is universal, that the committed prescription
uniquely lacks it, and that the difference is not absorbable.  **Whether to
act on that is an author decision.**

### 11.5 Scope and limits

Computed for the committed **fermionic colour-channel** sequence only; the `R`
channel is untouched and row 11 is not reopened.  Zeta is not a cutoff scheme,
so this is not a proof that zeta is *wrong as mathematics* — it is a
demonstration that zeta is the outlier among regulators that carry a cutoff,
in a setting where the cutoff `Lambda_det` is physical and committed.  The
framework-native regulator is shape (2): the spectral action is
`Tr f(D/Lambda)`, whose proper-time representation is exactly that row, and it
carries the logarithm.

No predictions-ledger row promoted, retired, un-parked or rescoped; no monolith
edit; Script 198 and Gates 633--636 unmodified.
