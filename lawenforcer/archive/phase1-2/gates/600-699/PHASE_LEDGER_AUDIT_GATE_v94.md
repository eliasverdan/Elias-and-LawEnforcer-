# Gate 641: the APS/Chern--Simons phase ledger — chosen, fixed, or a gap at strong CP? (v94)

**Planned certificate:** `scripts/641_phase_ledger_audit.py`

**Registration frozen on 2026-08-17 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  The
monolith, `FOUNDATION_CONTRACT_v94.md`, `LOGICAL_CHAIN_v94.md`, the
predictions ledger and the Gate 639/640 notes are read-only inputs.

**A hand scout preceded this registration and is disclosed in §2.**  **What is
registered blind: the adjudications of Obligations 3 and 4, and therefore the
exit.**

## 1. Question

Gate 640 closed with one named residual.  The determinant sector's
consequence-free claim reduces its scheme dependence to two ledgers: the local
counterterm ledger, which Gate 639 showed is **computed**, and **the
APS/Chern--Simons phase ledger, which nobody has audited.**

`def:global-SA-det-moduli` introduces it as *"the real APS eta/spectral-flow
phase ledger **chosen** in the causal relative determinant line"*.  That word
is the reason this gate exists.

Two questions, the second sharper than the first:

> Is the phase ledger a free choice, or is it fixed?  And does it reach
> `theta_phys`?

The second matters because `thm:theta-phys` — the strong-CP theorem behind
predictions **row 5**, one of only two surviving forward predictions — proves
`theta_phys = theta_gauge + arg det M_q = 0` and **its proof addresses only
those two terms.**  An `eta`/Chern--Simons phase is CP-odd in general.  If the
ledger contributes to `theta_phys` and is not covered, row 5 has an unstated
dependency.

## 2. Disclosed scout

Read before this registration:

1. **The definition calls it "chosen".**
2. **But the record says it is fixed.**  The neck-stretching proof states:
   *"The eta/Chern--Simons phase is also fixed: by
   Proposition~`prop:E6-eta-spectral-flow-pairing` all contour crossings not in
   the quotient occur in paired conjugate sectors."*
3. **And its residual is accounted, not floating:** *"its non-zero crossings
   are paired after charge conjugation and deck-`Z_3` pairing, while its
   residual phase is the Chern--Simons/APS phase already included in
   `S_frac`."*
4. **Chern--Simons values in the record are computed rationals**, e.g.
   `CS_{SU(4)}(W_4) = 1/24`.
5. **The cutoff theorem is immune by construction:** it *"uses only"* the
   modulus `|Sdet_{F,rel}| = |Sdet_{zeta,APS,rel}|`, so `Lambda_det` cannot see
   the phase.
6. **`thm:theta-phys`'s proof covers `theta_gauge` (parity-odd Pontryagin
   density under `sigma`) and `arg det M_q` (Hermiticity under `sigma`).  It
   does not mention `Theta_APS/F`.**

So the scout expects the ledger to be **fixed rather than chosen**, with the
definition's wording understating it — the mirror of Gate 640, where
"inherited from" overstated.  **The strong-CP coverage question is genuinely
open to the scout.**

## 3. Obligation 1 — anchors

Verify by quotation: the definition's "chosen" wording; the "is also fixed"
sentence and its citation of the pairing proposition; the "already included in
`S_frac`" clause; the modulus-only clause of the cutoff theorem; at least one
computed Chern--Simons rational; and `thm:theta-phys`'s statement and the two
terms its proof treats.  Failure is `EXIT C`.

## 4. Obligation 2 — enumerate the consumers

List every consumer of the determinant **phase** (as opposed to its modulus)
that the committed text exhibits, and mark each immune, accounted, or exposed.
The scout has identified `Lambda_det` (immune — modulus only), `S_frac`
(accounted), and the `L`/`R` and `SU(2)_R` holonomy sector.  The certificate
must not treat that list as complete without checking.

## 5. Obligation 3 — chosen or fixed (BLIND)

Adjudicate.  If `prop:E6-eta-spectral-flow-pairing` fixes the phase and the
residual is a computed Chern--Simons rational, the ledger is **determined**,
the definition's "chosen" is misleading, and the `AX-SA` sub-item is
removable — as Gate 639's moments were.  If the pairing leaves a genuinely
free phase, it is not.

State which, and quote the sentence adjudicated on.

## 6. Obligation 4 — does the phase reach `theta_phys`? (BLIND, high stakes)

Determine whether the residual Chern--Simons/APS phase contributes to
`theta_phys`, and whether `thm:theta-phys` covers it.  Three outcomes, all
live:

- **covered** — `sigma`-parity kills the `eta`/CS phase by the same argument
  that kills the Pontryagin term, and the text says so;
- **immune** — the residual phase is CP-even, or enters only where
  `theta_phys` does not;
- **gap** — the phase is CP-odd, reaches `theta_phys`, and the theorem's proof
  does not address it.

**If the outcome is `gap`, the certificate must say so plainly and must not
soften it.**  Row 5 is one of two surviving forward predictions and a
`theta_gauge`-class contribution it does not account for would be a material
finding.  Equally, the certificate must not manufacture a gap: absence of a
sentence is not by itself a defect if the contribution provably vanishes.

## 7. Obligation 5 — classification

State which of the following the phase ledger is, without blurring:
**determined** (removable from `AX-SA`); **a genuine free choice**;
**determined but with an unstated consumer**.

## 8. Scope

No metric, profile or Gate-583 observable.  No edit to the monolith, contract,
chain or predictions ledger.  Any reclassification or repair is an author
decision.  This gate does not audit `prop:E6-eta-spectral-flow-pairing`'s own
proof; it takes that proposition as committed and asks what it delivers.

## 9. Registered exits

1. **EXIT F — FIXED, NOT CHOSEN:** the pairing proposition determines the
   phase, the residual is computed, no consumer is exposed, and the `AX-SA`
   sub-item is removable.  The definition's "chosen" is owed a correction.
2. **EXIT G — GAP AT STRONG CP:** the phase is fixed, but it reaches
   `theta_phys` and `thm:theta-phys` does not address it.  Row 5 carries an
   unstated dependency.
3. **EXIT V — GENUINELY CHOSEN:** the pairing leaves a free phase; the item
   stays in `AX-SA` as a real input.
4. **EXIT H — NOT ADJUDICABLE** from the committed text.
5. **EXIT C — ANCHOR FAILURE.**
6. **EXIT P — PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 10. Audited evaluation record (2026-08-17)

```text
21/21 checks passed
EXIT F -- FIXED, NOT CHOSEN
COMMON_ID=sc641-c1d3423ec32389d50954
PAYLOAD_SHA256=c1d3423ec32389d509549cb121c52d2bbf30e2ea03ea90eb8e6fc78c1c603a92
```

### 10.1 Chosen or fixed — fixed

`def:global-SA-det-moduli` calls the ledger *"chosen"*.  The record contradicts
that word.  The neck-stretching proof states *"The eta/Chern--Simons phase is
also **fixed**: by Proposition~`prop:E6-eta-spectral-flow-pairing` all contour
crossings not in the quotient occur in paired conjugate sectors"*, and the
residual is *"the Chern--Simons/APS phase **already included in** `S_frac`"*,
with Chern--Simons values appearing as computed rationals
(`CS_{SU(4)}(W_4) = 1/24`).

**The ledger is determined, and the definition's "chosen" understates it** —
the mirror image of Gate 640, where *"inherited from"* overstated.

### 10.2 Consumers

| consumer | status |
|---|---|
| `Lambda_det` / cutoff theorem | **immune** — the theorem *"uses only"* the modulus |
| `S_frac` (fractional-instanton action) | **accounted** — residual phase already included |
| relative determinant line | **accounted** — crossings pair, anomaly term cancels |
| `L`/`R` and `SU(2)_R` holonomy sector | **present** — boundary CS invariant of the order-three flat holonomy |

### 10.3 Does it reach `theta_phys`?  No — but not because the theorem says so

`thm:theta-phys` proves `theta_phys = theta_gauge + arg det M_q = 0` and its
proof treats exactly those two terms.  **It does not mention the
`eta`/Chern--Simons phase at all.**

The closure nevertheless exists in the committed record, by two independent
routes:

1. **The boundary `eta`-ledger is *real*** (script 523), and the Galois-`Z_2`
   reality result covers *"all McKay profiles, all APS `eta`"*.  A real ledger
   is CP-even and contributes nothing to `arg det`.
2. **The Chern--Simons term is *parity-odd*** — *"the 3D Chern--Simons term of
   the effective action on `L(3,1)`, which is parity-odd and topological"* — so
   `sigma`-invariance kills it by exactly the mechanism that kills
   `theta_gauge`.

**Verdict: IMMUNE.  The deficiency is documentary, not physical.**  Row 5 is
not exposed; `thm:theta-phys`'s proof is incomplete as written, and the missing
step is a citation rather than a derivation.

### 10.4 Disclosed corrections — three string-matching repairs, and a pattern

This certificate required two repairs, and the arc required a third at Gate
640.  All three were in the same direction and are recorded together because
the pattern matters more than any one of them.

1. **Gate 640:** the hypothesis test matched `$E_6$` where the source writes
   `\(E_6\)`; the projector read as absent and the exit became
   *"theorem in disguise"* — the removal an author would most want.
2. **Here, first run:** the coverage test used a loose regex in which **`eta`
   matched as a substring of `theta`**.  All five hits were `\theta`
   sentences, none about the `eta` invariant.  The check returned `True` and
   `EXIT F` — the right verdict **for the wrong reason**.
3. **Here, second run:** the repaired regex still returned `True` without a
   verified match, so the pattern was abandoned entirely for direct substring
   tests against the two sentences that actually do the work.  Only at that
   point was the immunity claim *justified* rather than *accidental*.

**In every case the defect pointed toward the favourable answer**, and in case
(2) it produced the correct exit with no supporting evidence — the failure mode
hardest to notice, because nothing looks wrong.  The lesson recorded for
successors: **on TeX prose, match delimiter-free and never let a short token
alternate inside a regex where it can be a substring of a common macro; prefer
explicit substring tests against quoted sentences.**

A stale detail string in the Obligation-4 message, which still asserted that no
committed sentence addressed the phase's CP parity, was corrected in the final
run.

### 10.5 Classification and what is owed

The phase ledger is **determined; removable from `AX-SA`** — the third AX-SA
sub-item to fall, after the moments (Gate 639) and the trace prescription
(Gate 638).

Owed, both author decisions and neither made here:

1. `def:global-SA-det-moduli`: replace *"chosen"* with *"fixed"*, citing
   `prop:E6-eta-spectral-flow-pairing`.
2. `thm:theta-phys`: add the missing step — the `eta`/CS phase is CP-even by
   the reality of the boundary `eta`-ledger and `sigma`-odd via the parity-odd
   CS term — so the theorem's proof is complete on its face.

### 10.6 Scope

No monolith, contract, chain or predictions-ledger edit.  This gate did not
audit `prop:E6-eta-spectral-flow-pairing`'s own proof; it took the proposition
as committed and asked what it delivers.

## 11. 2026-09-07 correction — exponentiated phase and strong-CP status

**The historical EXIT F is withdrawn.** Sections 1–10 above are preserved as the
2026-08-17 registration and evaluation record, including their invalid conclusions.
The present correction controls the live scientific status. It is authorized by
the whole-construction repair and registered in
`audits/STRONG_CP_REPAIR_REGISTRATION_2026-09-07.md`; it is not a new blind outcome.

### 11.1 Why the former adjudication fails

A real eta invariant need not have a real or unit exponentiated phase. In the
illustrative complex-fermion convention `exp(-i*pi*eta/2)`, real `eta=1/2` gives
`exp(-i*pi/4)`. Thus the first argument of section 10.3 is invalid. A computed
Chern-Simons rational can also have nontrivial exponential: `CS=1/24` with unit
level gives `exp(2*pi*i/24)`, not one. Neither example computes the physical
programme's actual coefficients; each disproves a purported general implication.

The second argument did not establish that the internal fibre reflection lifts
to spacetime parity or antiunitary time reversal on the complete physical theory.
Internal conjugation preserves the gauge invariant trace pairing and does not
reverse the base orientation. Even genuine parity invariance permits theta-zero
and theta-pi branches for integral charges; periodic topological terms are not
annihilated solely because their densities are parity odd.

The quoted pairing proposition's occurrence in the source was also not a proof
of equal multiplicities, compatible domains, regulator signs or a global
trivialization on every physical bundle. Section 8 explicitly excluded audit of
that proposition's proof. Consequently the old textual checks do not establish
either a uniquely fixed phase or its immunity at strong CP. The later insertion
of those claims in `thm:theta-phys` did not repair the implication.

### 11.2 Current adjudication

**EXIT H — NOT ADJUDICABLE: complete exponentiated physical phase remains OPEN.**
The issue is a physical proof obligation, not a missing citation. Row 5 must be
conditional/open. Removal of the phase input from AX-SA is unsupported by this
gate. This does not prove that the phase is freely adjustable, that it necessarily
shifts QCD theta, or that every completion violates strong CP.

| Consumer | Corrected scope |
|---|---|
| A theorem explicitly using only a determinant modulus | Insensitive to a pure phase by definition; its other premises are not validated here. |
| Fractional-instanton amplitudes / `S_frac` | A residual has been named, but correct weighted exponentiation, branch and double-counting conventions require verification. A phase is not a suppression modulus. |
| Relative determinant / Pfaffian line | Pairing must be proved for the full physical category, including holonomy around loops and domains. |
| `L/R` and `SU(2)_R` holonomy sectors | Rational CS values are data; their levels, weights and physical matching are still required. |
| QCD theta and strong CP | Match the background-dependent relative phase to the low-energy QCD topological character, separating light-quark mass phases. A constant overall phase is not QCD theta. |

The physical tuple must include the manifold, every quotient gauge bundle, the
symmetry lift, self-adjoint domains, regulator signs, multiplicity weights, chosen
vacuum and a compatible anomalous mass convention. The global phase must be
exponentiated with the actual determinant/Pfaffian weights before a cancellation
or a QCD-theta contribution is claimed.

### 11.3 Corrected evaluator

`scripts/641_phase_ledger_audit.py` now performs explicit phase counterexamples
and limited conditional identities, using the relocated `paper/`, `topics/` and
`gates/600-699/` paths. It does not infer proof from source phrases or treat the
absence of a derivation as evidence that a free physical parameter exists.

Exit status zero means that these corrective regression checks passed. The
machine-readable scientific verdict remains `scientific_closure: false` and
`EXIT H`; it never reports `EXIT F` as the current result. The historical code
and note were snapshotted before replacement. The revised topic note states the
sufficient conditional tree theorem and additional radiative/vacuum obligations.
