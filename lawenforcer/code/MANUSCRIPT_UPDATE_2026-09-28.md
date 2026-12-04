# Manuscript update: the gauge-field-origin revision (28 September 2026)

The restatement (`../restatement_paper/`) and Reading A (`paper_reading_A/`) now carry the results of 27–28 September:
- the KK line, five frozen protocols on Kaluza–Klein gauge fields from the null-direction space;
- Test FVS, the stability of the two-flux vacuum;
- Test M's status with Test LD and its addendum LD-P, the PS-covariant Majorana carrier;
- Test HLS, composite gauge fields from the majorant.

Page counts:
- the restatement goes from 29 to **38 pages** ("revised 26, 27 and 28 September 2026");
- Reading A goes from 77 to **82 pages**. Its delivered copy `finite_geometry_reading_A_draft.pdf` is byte-identical
  to the build.

## How it was made

- **Workflow.** A write-up workflow (`notes/writeup_2026-09-28/`) ran one drafter per paper. Each drafter wrote an
  edit plan of exact anchor replacements.
- **Referees.** One adversarial referee per paper checked every number and label against the RESULTS files, removed
  overclaims and test-compiled the result. Both returned APPROVE-WITH-FIXES and wrote corrected plans
  (`*_edits_refereed.txt`).
- **Referee fixes, restatement:**
  - the appendix table was split, since it overflowed the page by 278 pt;
  - "no stable vacuum" was limited to the tested flux vacua;
  - LD-P's frozen method is now separated from its one declared deviation;
  - the scored (k_tr, n) window (10^16.25–10^17.77 GeV) is separated from the recorded finer edge;
  - a closing sentence that contradicted Test M's standing pass for its own content was removed.
- **Referee fixes, Reading A:**
  - the HLS prefix-hash tail was corrected;
  - the ε = ±i content was corrected;
  - the labels (INCONCLUSIVE, OUTSIDE CONTROL, CONTROL SUB-PLANCKIAN) were attached to the right quantities;
  - "no stable vacuum" was limited to the tested vacua;
  - the Test M paragraph was moved from "established" to "failures and superseded conclusions".
- **Application.** `scripts/paper_edits_2026-09-28_apply.py` applies both plans after writing pre-edit snapshots:
  - `../restatement_paper/before_2026-09-28/`;
  - `results/paper_edits_2026-09-28_before/`, with a manifest in `results/paper_edits_2026-09-28_manifest.json`.
  - I/O preserves line endings.
  - The edited sources are identical to the referees' test builds.
- **Delivery checks.** `scripts/paper_edits_2026-09-28_delivery.py` passes **17/17**
  (`results/paper_edits_2026-09-28_delivery_output.txt`). It checks:
  - the snapshots and the plans;
  - that every edit is present;
  - the cited RESULTS files and the uniqueness of the new labels;
  - the key facts;
  - the builds: pages, no errors, no undefined references;
  - the delivered PDF.

## What changed in the restatement

- **Abstract, main results C and G, the scope statement, the conclusion's "does not supply" and closed routes,
  declared input (vii), open problem (c), and the one-sentence summary:** the gauge fields are elementary, with
  declared kinetic terms, and Test M does not survive the covariant carrier.
- **New §5.1, "Where the gauge fields could come from"** (label `sec:gaugeorigin`, items numbered from 5.6, so
  nothing is renumbered):
  - Kaluza–Klein on N = (S⁵ × S³)/ℤ₂ gives the PS isometries, a neutral graviton and g_L = g_R, with the flux-doubled
    couplings. The finite family, as Killing spinors, gets universal couplings.
  - The index is zero, so there are no chiral zero modes.
  - The control identity (M_D ℓ_K)² V_P f = 2/g² (marked exploratory) puts the radii below the 12D Planck length
    (M₁₂a = 0.85). Label OUTSIDE CONTROL.
  - No geometric Higgs: the Yukawa channels are Λ⁰ ⊕ Λ⁴₊, and the Majorana (10,1,3) is never light. The
    finite-Higgs hybrid is DEAD.
  - The tested flux vacua are unstable:
    - Freund–Rubin is below the Breitenlohner–Freedman bound;
    - the two-flux vacuum has the lumpy (2,0) tachyon, m²a² = −2.632 at a/b = 1.327 and negative at every ratio.
      It survives N and N3 (Test FVS, disclosed as not blind).
  - Composite majorant vectors are excluded: any HLS tie breaks the photon or colour, and inducing the kinetic terms
    needs at least 13 vectorlike families (Test HLS, DEAD).
  - The gauge fields are elementary, and the majorant is a gauge label. The N3 partial repair is mentioned with its
    costs.
- **New §9.3** (label `sec:testM`):
  - Test M (PASS-SHARP at M̄_Pl);
  - T4 (FAIL at M_Pl);
  - the (k_tr, n) map (TARGET, edge-limited);
  - the covariant (10,1,3) carrier, whose legs add +15/4 f² to β_yt per coupled Δ;
  - Test LD with LD-P: R FAIL, P FAIL, so BROKEN. The paper says this verdict rests on declared numerical
    deviations, and that 37 grid points stay undecided.
  - §9.2's close records the third failure of the spectral sum rule.
- **Appendix rows A17–A22.** The range (A1)–(A12) is corrected to (A22).
- **Bibliography.** Five research-record entries and seven literature entries (Witten 1983, Freund–Rubin,
  Breitenlohner–Freedman, DeWolfe et al., Bousso–DeWolfe–Myers, Bando–Kugo–Yamawaki, Froggatt–Nielsen).
- **Notation.** M_Pl is the unreduced Planck mass in the new text; the reduced one is written M̄_Pl throughout.

## What changed in Reading A

- **`main.tex`:** the date line, and the bibliography for the KK chirality obstruction, the two flux-vacuum
  instabilities and hidden local symmetry.
- **`sec1_intro.tex`:**
  - the status sentence: the gauge fields are elementary, and Kaluza–Klein supplies them only kinematically;
  - the certificate pointer now covers A.33–A.40.
- **`sec8_status.tex`:**
  - the closed routes gain the KK line and Test HLS, with each label on the quantity it belongs to;
  - the vacuum claim is limited to the tested flux vacua;
  - a Test M / T4 / (k_tr, n) map / Test LD record is added under "Failures and superseded conclusions";
  - the open problems now state what a dynamical origin of the gauge fields would require.
- **`appA_numerics.tex`:** certificates A.33–A.40, one per new protocol, with hashes, scripts and labels.

No theorem, proposition or remark was renumbered in either paper.
