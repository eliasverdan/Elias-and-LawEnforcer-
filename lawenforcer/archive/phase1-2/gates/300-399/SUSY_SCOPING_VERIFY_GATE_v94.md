# The SUSY scoping cluster is closed: A21/A24/B19 verified repaired (v94)

**Gate 381 - 2026-07-30**
**Certificate:** `scripts/381_susy_scoping_verify.py` (12/12)
**Addresses:** 2026-07-16 ledger items **A21** (the SUSY premise — the ledger's
largest author-judgment item), **A24** (split-susy residual), **B19**
(`prop:str-eta-zero`)
**Session:** audit session (second session of 2026-07-30), executing avenue A3 of
`PROGRAMME_AUDIT_2026-07-30.md`

---

## What the ledger alleged

A21: the Hosotani soft-mass/EWSB chain (`prop:S3T-killing-spinors`,
`rem:S3T-N1-not-N2`, `rem:soft-mass-justification`, the paragraph before
`prop:radiative-ewsb`) asserted a bulk 4-supercharge N=1 and its
non-renormalisation theorems, citing `rem:exact-susy` — which itself says the
186=186 match is representational only, while the paper elsewhere says "No
supercharge is postulated". A24: `app:split-susy` still said "all fields are
massless (exact N=1 SUSY)". B19: `prop:str-eta-zero`'s proof invoked "within
each N=1 multiplet", contradicted by `rem:cc-extended`(4).

## Finding: already repaired — by exactly the recommended route

The audit's A3 recommendation was **rescope-as-conditional**. The current
monolith already implements it at every site:

| site | current state |
|---|---|
| `prop:S3T-killing-spinors` | Killing spinors = "the geometric data that a rigid 4D N=1 SUSY **would** require"; "No supercharge is postulated on the bulk fields"; "not an installed supersymmetry algebra" — in the statement itself |
| `rem:S3T-N1-not-N2` | non-renormalisation theorems "are **not** implied by the geometry"; `prop:soft-spectrum` + `prop:radiative-ewsb` declared **conditional** on the MSSM-like-running assumption |
| `rem:soft-mass-justification` | restructured as "two geometric facts (ii, iii) and **one assumption (i)**", conditionality explicit |
| pre-EWSB paragraph | opens "**We now assume**"; boundary values unconditional, running assumed |
| `prop:radiative-ewsb` | carries "[Rigour: conditional on the MSSM-like-running assumption …]" |
| `app:split-susy` (A24) | "the label 'split SUSY' in this subsection is a **naming fossil** rather than a claim of exact N=1" |
| `prop:str-eta-zero` (B19) | rescoped to the **field-independent representation-level piece only**; the former N=1-multiplet argument "is therefore **retracted**"; "the full boundary eta-invariant … does not vanish by any general mechanism" |

The phrase "bulk emergent SUSY" — quoted verbatim by the finding at four
sites — occurs **zero** times in the current text (S1).

## Completed this session: the consumer flags

The one missing piece was downstream. `prop:soft-spectrum` has exactly five
references: two inside the conditional apparatus, one that consumes only the
geometric boundary **values** (the nu-field scale estimate — unconditional per
the scoping paragraph's own split), and **two that feed load-bearing numbers**
outside the cluster: the coloured-soft-scalar term (−0.27) in the
alpha_4^{-1}(M_3) budget, and the same term in the two-scale input-band
remark. Both now carry explicit conditionality flags pointing at
`rem:soft-mass-justification`(i). That completes the propagation the 07-16
finding demanded ("the consuming sites carry no conditional flag").

## Consequences

- The EW-hierarchy posture (audit GAP-7) is now internally consistent: the
  radiative-EWSB story and mu_c ≈ 5.6e7 GeV are model-conditional
  illustrations, not derivations; the geometric soft-mass boundary values and
  ratios remain unconditional.
- The alpha_4^{-1}(M_3) = 28.6 ± 0.2 budget keeps its central value; one of
  its four correction terms is now visibly conditional.
- Of the 2026-07-16 ledger there now remain: **11 author-judgment items**
  (A25 LR-exact is the largest survivor), the M-series text items
  (M3/M4/M6/M8/M11/M12/M13 needs-reading, M9 live), and R1 (restructure).
  The needs-computation series (C1–C6) closed earlier today
  (gates 377/378/379/380).

**Companion edits this session:** the `prop:coset-killing-norms` proof-prose
residual from gate 378 (the mixed-convention "G = −2 … partners keep G = +2"
sentence) rewritten to raw −16 = 16(1+4λ) / eigenvalues ∓4, citing gate 380's
exact certificate. Backup:
`sm_from_lorentzian_metrics_standalone_clean.bak_20260730_pre_susy_scoping.tex`.
