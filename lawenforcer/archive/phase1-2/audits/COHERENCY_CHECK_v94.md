# Full-paper coherency / relevancy / completeness check

**v94, 2026-06-28.** Start-to-finish review of whether the generic framing sections (abstract,
introduction, summary, scope, internal-note ledger) coherently and completely cover the claims the
paper actually makes — checked against the body (Summary §, prediction tables) and the maintained
ground-truth ledger (`PROGRAMME_STOCKTAKE_v94_CURRENT.md`). Method: direct read of the abstract +
section skeleton, three parallel section-distillation passes (intro / summary+tables / scope+ledger),
cross-referenced against the stocktake.

---

## Overall verdict

**The body is coherent and honestly stratified; the *framing* sections had drifted out of sync with
the (more current) body and the recent de-noting + GJ-obstruction work.** The Summary (31 steps) and
the consolidated prediction tables pass every stratification red-flag check: `m_H` is labelled
*conditional* (not forward-parameter-free), the GJ factor is an *anchor* (not a geometric output),
strong-CP *sign* is distinguished from *magnitude*, `|V_us|`/`m_s/m_d` are consistently *anchors*, the
scale tower is *slaved* to one `Λ_det`, and the `Λ_det` fourth figure is flagged *target-calibrated*.
So the internal honesty discipline holds where it matters most.

The issues were all in the **generic sections lagging the body**. Four were found; the two most
important (and a direct consequence of completed work) are **fixed**; two are **recommended** with
exact text below.

---

## What's coherent (no action needed)

- **Summary § + prediction tables**: current, complete, internally consistent labels. The full
  retrodiction/prediction ledger (scale tower, `m_H`, gauge, proton decay, DM, neutrinos, CKM, strong
  CP, inflation, null results) is present and stratified.
- **Stratification scheme**: the status keys (foundational / derived / branch-local / consistency
  check / prediction) are defined in the reader-guide and applied consistently downstream.
- **Body ↔ Summary mapping**: solid — every body theorem has a Summary-step reflection.

---

## Findings

### 1. [FIXED] Internal-note dependency ledger (Appendix) was stale — the highest-priority issue.

The ledger still presented **LRParityNote** ("35 cites, *by far the most load-bearing single
note*"), **HiggsHierarchyNote** (11), **OrbifoldNote** (10) and **SeesawLowScaleNote** (4) as
load-bearing — directly contradicting the de-noting campaign (sc. 134/138/139/141) that reproduced
their content in-repo. A referee reading the appendix would have concluded the paper rests on
unrefereed notes for strong CP, the Higgs protection, B−L breaking, and the PMNS — when those are now
script-backed. **Fixed:** each of the four rows now carries a *De-noted* marker pointing to its
reproducing script, plus a "De-noting campaign (status update)" paragraph after the table stating that
the four are retained as provenance only and that `CosmoConstNote` is non-load-bearing (CC no-go).

### 2. [FIXED] Scope § omitted the GJ clean-obstruction (this session's result).

Scope §13.4 stated "the Georgi–Jarlskog prediction `m_μ/m_e = 9 m_s/m_d` is confirmed at 15%" with no
indication that the factor 9 is the **imported SU(4) B−L Clebsch, not a geometric output** — the very
result established this session (sc. 144–147: the exact T\* overlaps give √2, not 9; a clean
obstruction). **Fixed:** the sentence now flags the factor 9 as the imported Clebsch with the √2
obstruction (`scripts/147`, `rem:GJ-status`), and lists the GJ magnitude as an open question.

### 3. [RECOMMENDED] Abstract undersells headline forward results.

The abstract is current on the scale tower / `Λ_det` (it has the forward Casimir result), but at the
"high-level coverage" standard you asked for it **omits four flagship retrodictions that are in the
body**: (i) **`m_H ≈ 125 GeV`** (the abstract says only "a Higgs quartic threshold" — but a
125 GeV boson-mass retrodiction is arguably the single most striking result); (ii) the **de Sitter CC
sign** (`R_F=−36`); (iii) **strong-CP `θ̄_tree=0`** with forward `θ̄~9×10⁻²²`; (iv) the **forward PMNS
structure** (maximal `θ₂₃`, reactor `θ₁₃`). *Recommended insertion* (after the prediction-ledger
sentence, before "Remaining limitations"):

> *Among the forward outputs are a Higgs mass `m_H≈125` GeV given the electroweak VEV (a
> conformal-weight-four quartic threshold run to low energy), a de Sitter cosmological-constant
> **sign** (`R_F=−36`), a geometric strong-CP solution (`θ̄_tree=0` with radiative `θ̄~10⁻²¹`), and
> the leading PMNS structure (maximal atmospheric angle, reactor–Cabibbo `θ₁₃`).*

### 4. [RECOMMENDED] Introduction's generation-count framing is stale.

The intro frames three generations as "the colour placement that is *equivalent* to three chiral
generations" (an input) and "an output of the K3/ADE theorem stack." The sharper result (sc. 121) is
that the **count** is a fixed group invariant, `n_gen = disc(E₆) = |T*/Q₈| = 3` (with `E₇→2`, `E₈→1`,
`A_n→n+1`), now cited in-text at the order-three-cap remark. *Recommended:* add one clause to the
intro's generation sentence — "…and the count itself is the discriminant invariant `disc(E₆)=3`
(`scripts/121`)" — so the intro matches the body.

### 5. [MINOR] Scope completeness.

The single-functional matter-kinetic theorem (only the bosonic sector is one functional; stocktake
Tier-3 #10) is discussed as established (O'Neill) but not explicitly listed among "what is not
established." Low priority; a one-line addition would complete the open-items list.

---

## Net

After the two applied fixes, the paper's **honesty appendix and scope section now match the completed
de-noting and GJ-obstruction work**, and the body remains coherent and well-stratified. The two
recommended framing edits (abstract headline-results sentence; intro generation-count clause) are the
only remaining items for the generic sections to fully "cover the claims at a high level." Braces
balance (23365 = 23365); all referenced labels resolve.
