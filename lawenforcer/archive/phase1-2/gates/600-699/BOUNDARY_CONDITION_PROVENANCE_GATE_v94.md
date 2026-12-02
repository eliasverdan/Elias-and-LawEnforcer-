# Gate 640: is `B_APS/F` an input, or a theorem in disguise? (v94)

**Planned certificate:** `scripts/640_boundary_condition_provenance.py`

**Registration frozen on 2026-08-17 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  The
monolith, `FOUNDATION_CONTRACT_v94.md`, `LOGICAL_CHAIN_v94.md` and the ledger
are read-only inputs.

**A hand scout preceded this registration and is disclosed in full in §2.**
It is substantially complete.  **What is registered blind: the adjudication of
Obligations 4 and 5, and therefore the exit.**

## 1. Question

Gate 639 removed one AX-SA sub-item by showing it was computed rather than
declared.  `S1-SA` names five more: the operator, the fundamental
symmetry/Hilbert topology and closed domain, the cutoff data, **the boundary
conditions**, and the trace or relative-determinant prescription.

`def:global-SA-det-moduli` describes the boundary condition as

> the APS/Feynman boundary condition **inherited from** the causal relative
> determinant bridge of
> Theorem~`thm:lorentzian-causal-relative-determinant-measure`

which reads as though a theorem supplies it.  Gate 639's moments had exactly
this shape and turned out to be genuinely computed.

> Is `B_APS/F` derived, or is it an input relocated behind a citation?

## 2. Disclosed scout

Read before this registration:

1. **The cited theorem carries the boundary projector in its HYPOTHESIS, not
   its conclusion.**  Its opening reads: *"Let `Y^14 -> X^4` be the Lorentzian
   metric bundle restricted to the stationary fractional-instanton background
   …, with compact spatial link `S^3/T^*`, trace sector governed by the
   Morse--Witten complex, **and APS boundary projector on the primitive `E_6`
   cap**."*
2. **Its conclusions are about consistency, not selection**: no unpaired
   spectral flow (`sf_unp = 0`), well-definedness of the causal relative
   determinant, the causal/zeta-APS equality up to a phase, and equality of
   moduli.  It closes: *"its scheme dependence is exactly the already-fixed
   local spectral-action counterterm ledger plus the APS/Chern--Simons phase
   ledger."*
3. **Further upstream, the choice is an explicit lettered assumption.**  The
   parametrix proof states: *"(A1) fixes the Calderon/APS principal boundary
   projection"*, and its scope clause reads *"the determinant-active
   APS/Feynman atlas with fixed boundary symbol"*.
4. **A rival boundary problem is live and gives different answers.**
   `GEN3-NOWALL` and Gate 605: the selected outward-APS wall operator gives
   index one per sector, actual dimensions `(1+r_a, r_a)`, while *"the
   rigid-root `(1,0)` theorem belongs to a different cap-Calderon transmission
   domain"*, and transfer between them *"requires metric/connection
   no-crossing and boundary-domain comparison"*.

So the scout expects: **not derived; relocated twice** — from `AX-SA` to a
theorem's hypothesis to assumption (A1) — with a *nil* scheme-dependence
consequence in the determinant sector and a *live* consequence in the
wall/kernel sector.

**Not scouted:** whether the nil-consequence claim survives inspection, and
whether the APS/transmission fork is genuinely consequential or merely
differently parametrised.

## 3. Obligation 1 — anchors

Verify by quotation, not paraphrase: the definition's "inherited from" clause;
the cited theorem's hypothesis list; its conclusion list; the (A1) sentence;
and `GEN3-NOWALL`'s transmission clause.  Failure is `EXIT C`.

## 4. Obligation 2 — hypothesis or conclusion (decisive)

Determine mechanically whether the APS boundary projector appears in the
theorem's hypothesis or among its conclusions.  If in the hypothesis, the
"inherited from" phrasing transfers **compatibility**, not **choice**, and the
certificate must say so in those words.

## 5. Obligation 3 — decompose `B_APS/F`

The condition has two components: the **APS boundary projector** and the
**Feynman/positive-frequency continuation** (the `-i0` prescription visible in
the causal determinant formula).  Classify each as derived, declared, or
forced by causality, and report which carries the content.

## 6. Obligation 4 — the nil-consequence claim (BLIND)

Test the theorem's closing claim that the Lorentzian measure "introduces no
new phenomenological scale" and that its scheme dependence reduces to the
already-fixed ledgers.  If it holds, the choice is **consequence-free for the
determinant sector** even though it is an input.  Report whether the reduction
is to ledgers Gate 639 established as computed, or to something still open.

## 7. Obligation 5 — the rival boundary problem (BLIND)

Determine whether the APS-versus-cap-Calderon fork is **consequential** — i.e.
whether the two boundary problems give different physical answers — or whether
they are equivalent parametrisations.  Report the specific divergence if one
exists, with its locus.

## 8. Obligation 6 — the honest classification

State which of the following `B_APS/F` is, and do not blur them:

- **derived** (remove from `AX-SA`);
- **an input, but consequence-free** (retain in form, note that nothing
  observable depends on it);
- **an input with live consequences** (retain, and name where the choice
  bites);
- **split**: consequence-free in one sector, consequential in another.

## 9. Scope

No metric, profile or Gate-583 observable.  No edit to the monolith, the
contract, the chain, or any predictions-ledger row.  Any reclassification is
an author decision.

## 10. Registered exits

1. **EXIT T — THEOREM IN DISGUISE:** the boundary condition is derived; the
   `AX-SA` sub-item is removable, as Gate 639's moments were.
2. **EXIT R — RELOCATED, CONSEQUENCE-FREE:** assumed rather than derived, but
   with no live downstream dependence anywhere tested.
3. **EXIT S — SPLIT:** consequence-free for the determinant's scheme
   dependence, consequential in the wall/kernel sector.
4. **EXIT I — GENUINE INPUT WITH CONSEQUENCES** throughout.
5. **EXIT H — NOT ADJUDICABLE** from the committed text.
6. **EXIT C — ANCHOR FAILURE.**
7. **EXIT P — PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 11. Audited evaluation record (2026-08-17)

```text
19/19 checks passed
EXIT S -- SPLIT: CONSEQUENCE-FREE FOR THE DETERMINANT, LIVE AT THE WALL
COMMON_ID=sc640-74defc2fa39a0c133db0
PAYLOAD_SHA256=74defc2fa39a0c133db0e9e6d9be5439b42579c51694265b3e77caad10ca0dc0
```

### 11.1 The decisive fact

**The APS boundary projector sits in the cited theorem's HYPOTHESIS, not among
its conclusions.**  The theorem's conclusions are `sf_unp = 0`,
well-definedness of the causal relative determinant, the causal/zeta-APS
equality up to a phase, and equality of moduli — all statements of
*consistency*, none of *selection*.

Therefore the definition's phrase *"inherited from the causal relative
determinant bridge"* transfers **compatibility, not choice**.  It reads as a
derivation and is not one.

**The choice is actually fixed by assumption (A1)**: *"(A1) fixes the
Calderon/APS principal boundary projection"*, with the surrounding scope clause
*"the determinant-active APS/Feynman atlas with fixed boundary symbol"*.

So `B_APS/F` is an input relocated twice — from `AX-SA`, to a theorem's
hypothesis, to a lettered assumption — and derived nowhere.  This is the
**opposite** of Gate 639's outcome for the moments.

### 11.2 Decomposition

| component | status |
|---|---|
| APS boundary projector | **declared** — (A1), and a hypothesis of the cited theorem |
| Feynman/positive-frequency continuation | causal prescription; the `-i0` contour appears in the causal determinant formula |

The choice content sits entirely in the projector.

### 11.3 Consequence — genuinely split

**Determinant sector: consequence-free.**  The theorem's closing claim holds —
*"the Lorentzian measure introduces no new phenomenological scale: its scheme
dependence is exactly the already-fixed local spectral-action counterterm
ledger plus the APS/Chern--Simons phase ledger."*  And that counterterm ledger
is precisely the one Gate 639 established as **computed**, so the reduction
lands on derived rather than declared data.  **Named residual: the
APS/Chern--Simons phase ledger, which this gate does not audit.**

**Wall/kernel sector: live.**  The APS/cap-Calderon fork is consequential.  The
selected outward-APS wall operator gives index one per sector, actual
dimensions `(1+r_a, r_a)`, while *"the rigid-root `(1,0)` theorem belongs to a
different cap-Calderon transmission domain"*, and the two are not
interchangeable — *"APS-to-transmission transfer requires metric/connection
no-crossing and boundary-domain comparison"*.  Different boundary problems,
different kernel dimensions.

### 11.4 Disclosed near-miss — a string bug produced a FAVOURABLE false verdict

The first run returned **`EXIT T — THEOREM IN DISGUISE`** at 16/19, with
`verdict = "derived"`.  That was wrong.  The hypothesis test matched
`"APS boundary projector on the primitive $E_6$ cap"`, but the source writes
`\(E_6\)`, not `$E_6$`.  The match returned False, the certificate concluded
the projector was absent from the hypothesis, and the exit logic read that as
*derived*.

**The failure mode is the dangerous direction:** a delimiter typo produced the
result an author would most want — "this input can be removed from `AX-SA`" —
and it would have been propagated as a second removal on the back of Gate 639.
Three checks failed alongside it, which is what surfaced the problem; had the
bug sat in a less cross-checked place it would have passed silently.

Repaired by matching a delimiter-free substring.  No obligation, tolerance or
exit was altered, and every other number is identical between the two runs.

### 11.5 Classification and what is owed

`B_APS/F` is **an input, not a theorem in disguise** — retained in `AX-SA`,
with its consequence split by sector.  Two things are owed, both author
decisions and neither made here:

1. The definition's *"inherited from"* phrasing should say what is inherited —
   compatibility — and cite **(A1)** as the locus of the choice.
2. The `AX-SA` sub-item should record the split: no consequence for the
   determinant's scheme dependence, live consequence at the wall via the
   APS/cap-Calderon fork.

### 11.6 Scope

No monolith, contract, chain or predictions-ledger edit.  The APS/Chern--Simons
phase ledger is named as unaudited and is the obvious successor target.
