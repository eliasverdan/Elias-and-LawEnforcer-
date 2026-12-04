# Scoping: the constraint-sector idea (27 October 2026)

*The author's request (27 Oct): "Scope the constraint-sector idea: record checks first, then a literature pass on gauge
redundancies that remove wrong-sign internal directions while leaving a propagating scalar, and on Lambda-fixing
mechanisms read through the dictionary. Report before any computation."*
- *Not a frozen protocol, and unrefereed. Nothing was computed.*
- *Literature: `working/B_literature.txt`, by a subagent. Each claim there is tagged [L-checked], [L-memory] or
  [ANALYSIS].*
- *Aliases: COS = `../cosmology_2026-10-10/BRAINSTORM.md`; H9 = `../door_h9_redundancy_2026-10-15/NOTE.md`;
  BP = `../dynamics_blueprint_2026-10/NOTE.md`; OIA = `../old_ideas_audit_2026-10-25/working/kill_audit_K3_ew_cc_cosmo.txt`;
  FD = `../framework_design_2026-10-26/NOTE.md`.*

## 0. The idea, as proposed in chat

COS §2.2 has a type dictionary between gravity's constraint sector and the electroweak sector:
- shifts ↔ eaten Goldstones;
- conformal mode ↔ physical Higgs;
- Λ's tadpole along √(−g) ↔ the electroweak vev;
- Λ and m_H² in one slot.

The proposal was that a cascade could sit here. The matter copy of V₋ is ghostly because it lacks gravity's
constraint, so a result of the form "the matter copy carries a constraint analogue" would bear on three things at once:
Trap 1, the observer datum, and the two fine-tunings.

Two halves were scoped:
- **(I)** a gauge redundancy that removes the wrong-sign directions while leaving a propagating scalar;
- **(II)** a single mechanism fixing Λ and m_H² together.

## 1. Bottom line

**The idea is closed, by the record and the literature together. Nothing reopens.**
- **(I) is door H9, already closed by theorem on 15 Oct.**
  - A finite scalar multiplet with an so(6,4)-invariant kinetic form can contain no BRST-exact state. The reason is
    that θ = diag(1₆, −1₄) is the image of a central element of gauged PS (q = 4 is even), so it commutes with every
    covariant BRST charge.
  - GR escapes only because its involution τ_u T_g is not a BRST symmetry.
  - The literature confirms H9 rather than escaping it. Margolin–Strazhev's BRST quantisation of non-compact Yang–Mills
    keeps an indefinite physical space, by the same mechanism (a Cartan involution commuting with Q).
- **(II) is the dictionary read as dynamics, already screened.**
  - "Type locking" (COS E1) was dropped under Trap 3.
  - Sequestering and anomaly-induced conformal dynamics (E4) and Henneaux–Teitelboim unimodular gravity (§2.5) were
    rated compatible, with no number.
  - D5 as a constant of integration (§10.2) changes the bit's status, not the input count, and fails FD axiom 5.
  - The literature has joint Λ/m_H² mechanisms. All of them select or scan, none predicts a relation, and none is
    sensitive to PS or so(6,4) in a bundle-specific way.
- **The one place where the "one slot" is literal** is the gauged-Weyl Standard Model (Ghilencea; Ghilencea–Hill).
  There one compensator vev sets M_Pl, Λ and the Higgs mass term. But the ratio of couplings carries the whole
  cosmological-constant hierarchy (about 10⁸⁸ by the subagent's estimate, [ANALYSIS]). The tuning moves; it does not
  go away.

## 2. Record checks

| check | finding | source |
|---|---|---|
| the dictionary's status | groups and representations only. "In the separated reading nothing physical connects the two columns." Read as an identification it is Trap 3 | COS §2.2, §2.5 |
| type locking Λ ↔ v as a principle | dropped (Trap 3; the carrier would be the dead metric-valued Higgs) | COS E1, §10.3 |
| sequestering; anomaly-induced conformal-mode dynamics | recorded, not kept; compatible, predicts nothing here | COS E4; OIA (residual = ⟨T⟩/4) |
| unimodular gravity | Henneaux–Teitelboim compatible, no number. The v82 unimodular kill was invalid; fixed-determinant gravity gives the vector-like (6,3) | COS §2.5; OIA |
| D5 as a constant of integration (the internal unimodular analogue) | framing only; fails axiom 5 | COS §10.2; VBL CLOSED; FD |
| **a GR-type constraint on matter's V₋** | **H9 CLOSED by theorem.** Escapes: p and q both odd (not the fibre); the identified reading (EXCLUDED, NG-G2 and the charged graviton); infinitely many fields (H8: scalars CLOSED, fermions OPEN-GENERIC); deletion with declared partners (Parisi–Sourlas pair, auxiliary vectors as in MacDowell–Mansouri, a multiplier, the SO(6,4)/K sigma model), which is the separated reading | H9 §0, §5; BP NG-G2, NG-G3 |
| Sylvester at lower scales | the negative blocks of the symmetric phase cannot turn healthy below it | H9 §4 (R6) |
| trace-mode Higgs / metric-section Higgs | dead. "For a trace-mode Higgs, the 'protection' and the cosmological-constant problem are one problem" | OIA E2, E3 |
| an orienting frame (aether) to supply the foliation | EXCLUDED (c₁ against GW170817) | BP NG-G2 doors |
| the Higgs-mechanism lock | the electroweak bidoublet is θ-odd and the (10,1,3) θ-even; evaded only at the declared sign choice (σ₁₀, σ₁₂₆) = (−1, +1) | H9 §6; KG K2(b) |

**What the chat proposal overlooked.** It was already H9's question. BP framed door H9 as exactly "a GR-type
constraint on matter's V₋", and the theorem says why the matter copy cannot carry one: its involution is central in the
gauged group, while GR's is not.

## 3. Literature (summary of `working/B_literature.txt`)

**Part I: removing wrong-sign directions.**
- **Non-compact Yang–Mills under BRST** (Margolin–Strazhev 1990/92; Alexander–Manton 2212.05069). The S-matrix is
  unitary, but the physical space stays indefinite: a Cartan involution commutes with Q. This is published prior art
  for H9's obstruction, worth a citation in H9.
- **Cahill–Ozenli 1983.** A dynamical internal metric field gauges non-compact groups unitarily. This is H9's SO(6,4)/K
  sigma-model escape, which is already listed (dynamics declared, CCWZ).
- **Weyl compensators** (Kallosh–Linde; 't Hooft; Bars–Steinhardt–Turok). These remove one direction, the radial one,
  so (6,4) → (6,3): the vector-like type, as in COS A5.
- **Two-time physics** (Bars). Sp(2,R) gauging removes only balanced (k,k) blocks, and more than two times leaves
  ghosts. It cannot remove (0,4). Removing (4,4) leaves (2,0) and loses su(4) ([L-checked] for Bars' statement,
  [ANALYSIS] for the block count).
- **Gauging translations along V₋** (the subagent's own analysis, [ANALYSIS]). Here θ is not central, so BRST can
  delete V₋. But this is H9 §5(b), the enlarged gauge algebra with auxiliary vectors, i.e. deletion. Eating the
  conformal direction deletes the would-be Higgs, against the dictionary. Eating only the shifts leaves it wrong-signed.

**Part II: Λ and m_H² from one mechanism.**
- **4-form and selection mechanisms:**
  - Kaloper–Westphal 1907.05837;
  - Giudice–Kehagias–Riotto 1907.05370 and 1910.09171;
  - Giudice–McCullough–You 2105.08617;
  - Arkani-Hamed–D'Agnolo–Kim 2012.04652;
  - Strumia–Teresi 2002.02463;
  - Graham–Kaplan–Rajendran 1902.06793;
  - also Lee, Moretti–Pedro, and Liu–Padilla–Pedro.

  All of them scan or select, none predicts a relation, and all need extra sectors (membranes, or light scalars with
  inflation). By S4 they are generic, not bundle-specific.
- **A constraint fixing the electroweak vev.** The only hit is Pervushin's Hamiltonian reduction. It is fringe, and it
  amounts to the identified reading.
- **Gauged-Weyl SM** (Ghilencea 1812.08613, 2104.15118; Ghilencea–Hill 2303.02515). The literal "one slot", with the
  hierarchy moved into a coupling ratio (§1).
- **2024–2026.** Oda 2401.04712 (GL(4) and the conformal factor) has no internal link.
  - The subagent also found a non-arXiv Zenodo series, "Metric Bundle Programme" (2026), which claims DeWitt signature
    (6,4) with PS as maximal compact.
  - **Provenance to check with the author:** it is most likely the programme's own deposit.

## 4. Verdict and what it adds

- **Verdict: CLOSED (record + literature).** The constraint-sector idea is door H9 for half (I), and COS E1/E4/§10.2
  for half (II). No literature item escapes either, outside the escape lists already in the record.
- **What it adds** (small, for the record if the author wants):
  1. Prior art for H9's obstruction: Margolin–Strazhev, and the Alexander–Manton summary.
  2. Two named literature instances of escapes already listed: Cahill–Ozenli for the sigma-model escape, and the Weyl
     compensator for (6,4) → (6,3).
  3. The gauged-Weyl SM as the literal realisation of the "one slot", with the tuning moved and not removed. It is a
     one-line addition to COS E1's row.
- **The structural reading.** The dictionary is accurate as kinematics. As dynamics it asks matter to inherit a
  redundancy whose involution is not central, and the fibre's centre forbids exactly that. So the dictionary's two
  columns are aligned by type and separated by the centre. This is the same fact as Trap 1, seen from the constraint
  side.

## 5. Files

- `NOTE.md` (this file).
- `working/B_literature.txt`, the literature subagent's report.
- Committed 766e264 (27 Oct).
