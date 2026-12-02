# Gate 639: auditing clause (D5) and the cutoff-moment ledger (v94)

**Planned certificate:** `scripts/639_d5_moment_ledger_audit.py`

**Registration frozen on 2026-08-17 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  The
monolith, `LOGICAL_CHAIN_v94.md`, `BPP_SCHEME_AUDIT_GATE_v94.md`,
`FREE_MEFF_SECTOR_GATE_v94.md` and the ledger are read-only inputs.

**A hand scout preceded this registration and is disclosed in §2.**  **What is
registered blind: the adjudication of Obligations 2 and 4, and therefore the
exit.**

## 1. Question

`LOGICAL_CHAIN_v94.md` flags two Kind-4 entries as the least examined inputs
in the programme:

> clause (D5), fixed local counterterm scheme — **load-bearing and
> under-advertised** — it is what makes `M_eff` derived and the inflation
> closure hold. g.486 never cited it; g.533/534 were retracted for missing it.

> cutoff-function moments — declared; `f_6/f_5 = 1.29606(10)` **is** computed
> and rigid.

The monolith records the sharpest available attack on the inflation closure in
its own text: *"if (D5) were found not to govern the `R^2` channel --- it is
stated for a degeneration sequence, not for the cosmological effective action
--- the sector would reopen immediately as a one-parameter model with
`r = 0.0037`."*

Two questions, which the scout finds are **the same question**:

> Does (D5) actually determine `b''`, or does it only require that whatever
> ledger is used be the *same* one across representatives?  And is the cutoff
> moment ledger declared, or computed?

## 2. Disclosed scout

Established by reading before this registration:

1. **(D5)'s home.** It is not a free-standing postulate.  It is *built into*
   `def:global-SA-det-moduli`, whose action is

   ```text
   S^{APS/F}_Lambda(x) = sum_{k<=14} Lambda^{14-k} f_{14-k} a_k(D_Y^2, B)
                         - log|det_{zeta,rel} D_BV,x| + Theta_APS/F(x)
   ```

   and it is invoked in the proof of the determinant-line semicontinuity
   criterion, for a degeneration sequence `x_j -> x_infty`, as: *"the local
   heat coefficients are not renormalised along the sequence but are fixed by
   the same local counterterm ledger used for all representatives."*

2. **Therefore (D5)'s content is the moment ledger.**  The `f_j` are the
   local counterterm ledger.  The two audit targets are one target.

3. **The moments are computed, not declared.**
   `prop:physical-spinor-moments` gives, by direct quadrature of four exact
   Plancherel densities, `f_5 = 2.13955(8)`, `f_6 = 2.7729915(20)`,
   `f_7 = 9.5457351(30)`, convergent exactly for `k > 9/2`, with the boxed
   ratio `f_6/f_5 = 1.2961(1)`.

4. **A tension, not yet adjudicated.**  `rem:cutoff-function` states that the
   residual freedom *is* `f_6/f_5`, that it is "not a free parameter" because
   the cutoff function is "**in principle** determined", and that "this
   freedom does not reach the inflationary sector, since with the dynamical
   `R^2` coefficient vanishing at `a_4` no shape of `f` produces a Starobinsky
   term".  But Gate 533's *surviving* correction states that `gamma = 0` kills
   the Plancherel route and **does not reach the tower route**, which carries
   its `R^2` in `Gamma_anom` rather than at `a_4`.

**Not scouted and registered blind:** whether the semicontinuity proof needs
the ledger's *value* or only its constancy; whether the computed moments in
fact fix `b''`; and how the `rem:cutoff-function` tension adjudicates.

## 3. Obligation 1 — anchors

Verify from the committed text, quoting rather than paraphrasing:

1. (D5)'s statement and that its home is `def:global-SA-det-moduli`;
2. the action's moment-weighted form displayed above;
3. `prop:physical-spinor-moments`' three values, the convergence threshold
   `k > 9/2`, and the boxed ratio;
4. that the published ratios are **arithmetically consistent** with the
   published moments (`f_6/f_5` and `f_7/f_6` recomputed from the values);
5. that Gates 533 and 534 retain their RETRACTED banners.

Failure is `EXIT C`.

## 4. Obligation 2 — uniformity or determination (BLIND)

The decisive question.  A semicontinuity argument over a degeneration sequence
needs the subtraction to be *the same* at every representative; it does not
obviously need to know *which* subtraction.  If (D5) is only a uniformity
condition, it fixes differences and not absolute values, and `b''` remains a
renormalisation condition.

The certificate must determine, from the committed statement and the proof
that uses it, which of these (D5) asserts, and must report the sentence it
adjudicates on.  It may not decide the question by preference; if the text
does not settle it, that is `EXIT H`.

## 5. Obligation 3 — the moment ledger, enumerated

Enumerate every `f_j` the committed text uses, and mark each **computed** or
**declared**, with the locus.  Report explicitly whether any moment that
carries a physical normalisation is declared rather than computed, and whether
`LOGICAL_CHAIN_v94.md`'s Kind-4 entry ("declared") is consistent with
`prop:physical-spinor-moments`.

## 6. Obligation 4 — the `rem:cutoff-function` tension (BLIND)

Adjudicate §2.4.  Either

- `rem:cutoff-function`'s inflationary-sector clause is **correct as stated**
  and Gate 533's surviving correction does not bear on it; or
- the clause is **too strong**: it establishes only that the cutoff shape
  cannot reach the *Plancherel/`a_4`* route, while the tower route carries its
  `R^2` elsewhere and is closed by a different mechanism, namely (D5) fixing
  `b''`.

If the latter, the remark states one of the two kills and omits the other, and
the certificate must say so and name the missing sentence.

## 7. Obligation 5 — what actually fixes `b''`

Trace the licence chain end to end and report its terminal object: whether
`b''` is fixed by a computed moment, a declared moment, a uniformity condition
that fixes no value, or something else.  State which, and cite the locus.

## 8. Obligation 6 — the consequence, as a fork

Report the standing of predictions row 22 under each adjudication --- `r = 0`
if the licence holds, `r = 0.0037` (a one-parameter model, detectable this
decade) if it does not --- as a **fork**, and state that no row is promoted,
retired, un-parked or rescoped by this certificate, and no monolith text
edited.  Any repair is an author decision.

## 9. Registered exits

1. **EXIT S — LICENCE SOUND, AND STRONGER THAN ADVERTISED:** (D5) determines
   rather than merely uniformises, and the ledger it fixes is **computed**, so
   `M_eff` is derived on firmer ground than the Kind-4 entry states.  The
   "declared" classification and any "in principle determined" wording are
   then stale and owed a correction.
2. **EXIT U — UNIFORMITY ONLY:** (D5) fixes differences and not values, `b''`
   remains a renormalisation condition, `M_eff` is not derived, and the
   inflation sector reopens at `r = 0.0037`.  The monolith's own registered
   attack fires.
3. **EXIT M — DETERMINED, BUT BY A DECLARATION:** (D5) fixes `b''`, but the
   terminal object is a declared rather than computed moment, so "derived"
   must read "derived given the declared ledger" --- a labelling correction,
   not a reopening.
4. **EXIT H — NOT ADJUDICABLE** from the committed text; the missing statement
   is named.
5. **EXIT C — ANCHOR FAILURE.**
6. **EXIT P — PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 10. Audited evaluation record (2026-08-17)

Final report, first run, no correction required:

```text
20/20 checks passed
EXIT S -- LICENCE SOUND, AND STRONGER THAN ADVERTISED
COMMON_ID=sc639-ba097be6af8f12578550
PAYLOAD_SHA256=ba097be6af8f125785509fd02296f297f2510a6ca85c16ba3dbbe4643cbac4c2
```

### 10.1 The structure of the licence

```text
(D5) home                : def:global-SA-det-moduli, inside the
                           determinant-line semicontinuity proof
the clause asserts       : SAMENESS of the ledger across representatives
                           -- it does not name or value the ledger
determination comes from : a SEPARATE framework-level fiat,
                           "no counterterm can be tuned"
the ledger itself        : COMPUTED by quadrature
b'' is fixed by          : that fiat, applied to a computed ledger
```

The scout's central finding is confirmed: **(D5)'s "local counterterm ledger"
*is* the moment ledger of the APS/Feynman action.  The two audit targets were
one target.**

The semicontinuity clause alone would be a *uniformity* condition — enough for
the proof it serves, which needs only that the subtraction is common along the
degeneration sequence, never which subtraction it is.  The determination is
supplied elsewhere, by declaration.  So `EXIT U` does not fire: the framework
does fix `b''`, but the sentence usually cited for it is not the sentence that
does the work.

### 10.2 The moments are computed, not declared

`prop:physical-spinor-moments` gives, by direct quadrature of four exact
Plancherel densities and convergent exactly for `k > 9/2`:

```text
f_5 = 2.13955(8)     f_6 = 2.7729915(20)     f_7 = 9.5457351(30)
```

The certificate recomputes the ratios from those values rather than quoting
them: `f_6/f_5 = 1.296063` against the boxed `1.2961(1)`, and
`f_7/f_6 = 3.442396` against `3.44240(2)`.  Both consistent.  The scalar-route
ratios `0.259` and `0.0221` are likewise present and computed.

**`LOGICAL_CHAIN_v94.md`'s Kind-4 entry, which classifies the cutoff-function
moments as "declared", is stale — and contradicts its own footnote**, which
already records `f_6/f_5` as computed and rigid.

### 10.3 A second stale statement, and a missing sentence

`rem:cutoff-function` says the residual freedom is `f_6/f_5`, that it is "not a
free parameter" because the cutoff function is "**in principle** determined",
and that "this freedom does not reach the inflationary sector, since with the
dynamical `R^2` coefficient vanishing at `a_4` no shape of `f` produces a
Starobinsky term".

Two defects, both confirmed:

1. **"in principle determined" is stale.**  It is determined *in fact*, by
   `prop:physical-spinor-moments`.
2. **The inflationary clause states one of two kills and omits the other.**  It
   argues only from the vanishing `R^2` at `a_4` — the Plancherel route.  The
   monolith states elsewhere, in the same remark chain, that *"the tower route
   needs one in `Gamma_anom` and has it"*.  So the tower route is not closed by
   `f`-shape irrelevance at all; it is closed by (D5) fixing `b''`.  **The
   missing sentence is that the tower route is closed by (D5), not by
   `gamma = 0`.**

### 10.4 Consequence — a fork that does not fire

Row 22 stands as it is: **`r = 0`, a scoped no-source census.**  The licence
holds, so the monolith's own registered attack — *"if (D5) were found not to
govern the `R^2` channel … the sector would reopen immediately as a
one-parameter model with `r = 0.0037`"* — **does not fire.**

The inflation closure rests on firmer ground than the Kind-4 classification
suggested: a *computed* ledger, not a declared one.

### 10.5 What is still an input, stated precisely

The fiat remains.  `b''` is fixed by the declaration that no counterterm may
be tuned, applied to a ledger that is itself computed.  That is a materially
better position than "declared moments" — the numbers are derived, and only
the *scheme discipline* is asserted — but it is not zero-input, and the
programme should not describe it as though the value were forced by
computation alone.

### 10.6 Corrections owed (author decisions, not made here)

1. `LOGICAL_CHAIN_v94.md` Kind-4: reclassify the cutoff-function moments from
   **declared** to **computed**, citing `prop:physical-spinor-moments`.
2. `rem:cutoff-function`: retire "in principle determined"; add the missing
   sentence that the tower route is closed by (D5) rather than by
   `gamma = 0`.
3. Wherever (D5) is cited as fixing `b''`, cite the fiat alongside it — the
   semicontinuity clause is a sameness condition and does not by itself value
   the ledger.

### 10.7 Scope

No predictions-ledger row promoted, retired, un-parked or rescoped; no
monolith or chain text edited; Gates 533 and 534 retain their retractions.
