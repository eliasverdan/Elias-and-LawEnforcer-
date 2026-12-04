# Manuscript update: the Lorentzian-repair revision (26 September 2026)

`paper_reading_A/` now incorporates the three frozen protocols of 26 September.

- **`RESULTS_2026-09-26_lorentzian_spectral_action.md`.**
  - Job 1 is TACHYONIC-ν: reading A's own Lorentzian composition has tachyonic neutrinos.
  - Job 2 is formally INCONCLUSIVE; in substance the lock holds in Lorentzian signature.
- **`RESULTS_2026-09-26_reading_A_lorentzian_repair.md`.**
  - UNIQUE REPAIR: among eight finite data, only (J₋, γ_F) works.
  - REPAIR HEALTHY: the repaired composition, with D_F = χ₊D_L, passes every check at six points.

The draft goes from 69 to **75 pages** and is dated "26 September 2026 (Lorentzian-repair revision)". The delivered
copy `finite_geometry_reading_A_draft.pdf` is byte-identical to the build.

- **Computation.**
  - The physics was computed under the two frozen protocols (logs `results/lsa_*`, `results/rar_*`).
  - One further script certifies the exact identities that the new text states and that the protocols do not print:
    `scripts/lorentzian_repair_certificates.py`, log `results/lorentzian_repair_certificates_run1_output.txt`,
    ALL PASS. Its five checks:
    - C1: the join traces +32G, −32G and +32Q_E;
    - C2: in reading A's menu, the Hermitian part equals the colour-odd part (144), and the anti-Hermitian part the
      colour-even part (128);
    - C3: χ₊W₆₆ = iW_E = the (J₋, γ_F) menu (272);
    - C4: the Weyl-space forms of the two compositions;
    - C5: the closed-form neutrino shells against both records, with m_D = 0.25.
- **QA.** `scripts/lorentzian_repair_delivery.py` passes 15/15 and writes `results/lorentzian_repair_manifest.json`.
  - The log is clean: no error, undefined reference, overfull box or LaTeX warning. There are underfull boxes, as
    before, mostly in the certificate paragraphs.
  - Labels are unique; references and citations resolve; the delivered copy matches the build.
  - No withdrawn phrase survives. Each of the eleven was checked to be present in the pre-edit sources, so the check
    is not vacuous.
  - A.27–A.29 exist, and all 18 single-file paths they name exist.
  - The quoted numbers match the records, the certificates pass, and only the nine revised sources changed.
- **Snapshot.** The pre-edit sources, `main.pdf`, `main.log` and the 23 Sep manifest are in
  `results/lorentzian_repair_before/`.
- **Not changed.** `appB_dynamics.tex` (its "Revision provenance" still describes the 18 Sep integration, as it did
  after the 22 and 23 Sep revisions); every section not listed below.

## What changed, by file

**`sec4_lorentzian.tex` (the Lorentzian finite space): rewritten around two new theorems.**
- **§4.1.** One sentence restricts BBB's admissible list to the *uniform* fundamental symmetries. A new paragraph
  introduces γ_F = χ₊χ₋ as a third fundamental symmetry:
  - it commutes with the algebra and is outside BBB's uniform class;
  - it is invariant under Spin(6) × Spin(4), not under the mixed rotations of Spin(6,4).
- **Prop. `prop:readings`**, now *The six readings*. Table `tab:readings` gains the rows (J₊, γ_F) → (2,6) and
  (J₋, γ_F) → (6,2), labelled "non-uniform".
- **Thm. `thm:menu`** holds "for each of the six readings". One closing sentence notes that the proof never uses the
  uniformity of β.
- **Prop. `prop:vectors`** gains: in the (J₋, γ_F) reading, Γ(v) is not in the menu and χ₊Γ(v) is, for every
  v ∈ V. The proof says why.
- **Thm. `thm:physical` (six readings):**
  - (a) all six totals;
  - (b) the kinetic metric is definite on particles exactly for β_F ∈ {χ₋, γ_F}, and on the whole Weyl space only
    for γ_F; εκ is decoupled from definiteness;
  - (c) (J₋, γ_F) has the Clifford-compatible J, and its Krein form is Spin⁺(1,3) × Spin(6) × Spin(4)-invariant
    but not uniform.

  A new bridging sentence says that a definite kinetic metric is not enough: the earlier revisions accepted
  reading A's own composition without computing its shells.
- **New Thm. `thm:shells` (Mass shells):**
  - (i) every menu element has real shells iff β_F anticommutes with the menu, which among the six readings holds
    only for γ_F;
  - (ii) reading A's Hermitian menu part is its colour-odd part (144). Every colour-odd direction is tachyonic; the
    neutrino shells are E² = −((M_R ± √(M_R² − 4m_D²))/2)² for M_R ≥ 2m_D, and a complex pair below;
  - (iii) the no-go for Lorentz-invariant mass terms with reading A's J and β.

  Full proof; certificates A.27, A.28.
- **New Thm. `thm:repair` (The repaired composition):** (J₋, γ_F) with D_F = χ₊D_L.
  - (a) The bijection D ↦ χ₊D; the menu equals i𝒟_E; γ_F D_F = D_E.
  - (b) Total signs (1,1,−1,−1), (m,n) = (2,0): Majorana–Weyl.
  - (c) On the Weyl space D = p̸ ⊗ 1 − 1 ⊗ D_E (new equation `eq:weyl-form`), so all shells are real with spec D_E².
  - (d) The kinetic metric is −1.
  - (e) Algebra, order zero, equalizers and Ω¹ are unchanged.
  - (f) Uniqueness among the eight data.
  - (g) The V = exp(iπγ_F/4) equivalence with Barrett's encoding.

  Full proof; certificate A.28.
- **New Remark `rem:repair` (What the repair is).** The repaired composition is the standard Lorentzian form
  (Barrett). What the construction adds is that it is reading A under BBB's product rule, forced by the shells. The
  old composition acts on Weyl space as p̸ − χ₊D_E, whose Majorana block has the wrong phase.
- **Thm. `thm:fermionic`:**
  - (a) adds (J₋, γ_F), which keeps all three terms and alone has real shells, and (J₊, γ_F), which vanishes;
  - (b) adds that in the repaired composition s = −1, so the Grassmann reconstruction keeps every term and is exactly
    the Majorana–Weyl condition.

  The paragraph after the proof changes the adopted prescription: in the repaired composition, the Grassmann action
  on the Majorana–Weyl field. The unrestricted Weyl bilinear of the earlier revisions contains it.
- **§4.5 `sec:adopted`, rewritten:**
  - the selection chain (b) → (i) → m_F = 6 → (J₋, γ_F);
  - reading A's (J₊, χ₋) kept as the finite geometry;
  - a three-way comparison of (2,2), (6,6) (superseded) and (J₋, γ_F) (adopted);
  - ass:A unaffected, and the fibre-vector identification restated (it holds for D_L; in D_F it agrees on
    particles). What excludes (2,2) is its missing Majorana line and vanishing bilinear.
- **Prop. `prop:wick`** gains (iv): γ_F(χ₊D_L) = D_E. The closing paragraph adds that, in the repaired composition,
  D_E is the mass matrix of the Lorentzian fermion action.

**`sec1_intro.tex`.**
- The paragraph after Assumption `ass:A` is rewritten. The old dichotomy "(2,2) or (6,6), and ass:A is the statement
  that we take the second" is replaced by:
  - the shell criterion;
  - the unique composition (J₋, γ_F) and what it keeps and costs;
  - the superseding of reading A's own composition;
  - ass:A made independent of the choice.
- Results item (iii) is rewritten to match.
- The certificate sentence points to A.27–A.29.

**`main.tex`.**
- The date line.
- The abstract gains three sentences: the tachyonic literal composition, the unique repair, and what it keeps.
- `\InputConventions` now names the Majorana–Weyl Grassmann action of the repaired composition.
- Two bibliography entries: `Barrett2007` (J. Math. Phys. 48 (2007) 012303) and `DangWrochna` (JEMS 27 (2025) 971,
  arXiv:2012.00712).

**`sec6_dirac.tex` (the one-family Lagrangian).**
- The total space is that of the repaired composition (J = J_M ⊗ J₋γ_F, β = β_M ⊗ 1, D = … + χ_M ⊗ χ₊D_L).
- The kinetic metric is definite on particles and antiparticles alike.
- A new paragraph adopts the Majorana–Weyl restriction ζ = ψ̄, which keeps every term (mass term −1 ⊗ D_E, shells
  = masses of D_E). It says why the substitution failed in the old composition.

**`sec9_dynamics.tex`.** In `eq:eft-fermions`, χ_M ⊗ D_L becomes χ_M ⊗ χ₊D_L, with
J_tot = J_M ⊗ (J₋γ_F) and β_tot = β_M ⊗ 1. The text notes the mass term −1 ⊗ D_E and the Majorana–Weyl restriction.

**`sec7_spectral.tex`.**
- **Opening paragraph.** "In reading A the fibre is finite, so the only Lorentzian issue is the base" was false for
  the literal composition. It now says this holds for the repaired composition, and that reading A's own composition
  would not qualify.
- **The lock's scope sentence** no longer lists "the Lorentzian or Krein setting" as unextended. It points to a new
  remark, `rem:lorentzian-lock` (Lorentzian signature):
  - Lemma W's content, and the real-part rules reduced to thm:lock with a real cutoff;
  - Job 2's 0 counterexamples in 90 000, with the formal label INCONCLUSIVE and its reason stated;
  - the reflected-arena loophole, confined to the literal Krein square (7 715 cases, none at the physical scale);
  - its absence in the repaired composition.

**`sec7c_join.tex`.**
- Prop. `prop:signs` (ii) now defines the trace, Re Tr(ηA†ηB), and adds the fibre factor 1 of the repaired
  composition: +32 Q_E, positive definite.
- (iii) is restated. Gravity is G. Matter was −G in reading A's own composition and is Q_E in the repaired one. The
  two agree on V₊ and are opposite on V₋, so the polarisation separates the agreeing block from the disagreeing one.
  The "halves" remain an interpretation.
- The remark after `prop:curv` now reads "opposite quadratic signs on V₋, where the Higgs bidoublet lies".

**`sec8_status.tex`.**
- "What has been established" adds the mass-shell criterion and the repaired composition.
- The input list loses "the finite Krein form". A new sentence says it was fixed by a consistency requirement, real
  Lorentzian shells, not by a dynamical mechanism.
- "The reading decision": the old "A second decision remains open: the finite Krein form…" is replaced. The decision
  is now fixed:
  - reading A's own Krein form gives imaginary colour-odd shells, the fermionic counterpart of the frozen or ghost CLE
    Majorana line;
  - (J₋, γ_F) is healthy and keeps the finite Wick rotation;
  - the CLE consequences are as recorded for η_F = γ_F, and CLE is not the adopted bosonic action;
  - with J₊, γ_F would lose the Majorana mass.
- "Failures and superseded conclusions" opens with the superseded 17–23 Sep composition: accepted on its kinetic
  metric, shells never computed, tachyonic, no mass term repairs it, superseded; Euclidean results unaffected.

**`appA_numerics.tex`.**
- A.17 gains the +32 Q_E trace.
- Three new entries:
  - **A.27**, Job 1: controls, the six points and the recorded items;
  - **A.28**, the repair: controls, eight data, the repaired battery, the recorded items and the exact identities;
  - **A.29**, Job 2: runs 1–3, N0, N1 with its diagnostic, N2b, the scan and the reflected arena.

## What the revision does not do

- **No new dynamics.** The Euclidean spectral action, its lock theorem and every vacuum verdict are unchanged. The
  Lorentzian remark reports a scan whose formal label is INCONCLUSIVE.
- **No change to the restatement paper** (`restatement_paper/restatement.tex`). Its input "the choice of finite
  Krein form in the Lorentzian formulation" (l.1756–1757) and its open problem (b)'s "Lorentzian spectral action"
  (l.1772–1773) need the corresponding edits (PAPERS.md, pending list).
- **ass:A's content** (X × F) is unchanged. Only the rationale that tied it to the (6,6) reading is restated.
- **No claim beyond the candidate set.** The uniqueness of the repair holds among J_F ∈ {J₊, J₋} and
  β_F ∈ {1, γ_F, χ₊, χ₋}. The healthy check covers Job 1's six parameter points and, for the shell criterion, the
  whole menu.
