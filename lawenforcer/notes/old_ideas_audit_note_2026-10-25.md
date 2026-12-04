# Old and untried ideas on the open problems: no old idea revives, and few open leads are bundle-specific

*25 Oct 2026. Exploratory and unrefereed: agent reports from one session, kept as written; the 25 Oct notes in the
record cite them. No referee has read them, and nothing in them is a result of the programme.*
- *The author's briefs, 25 Oct: look for what has not been fully tried on the open problems (the generation number,
  the mass hierarchies, the electroweak hierarchy, dark matter, dark energy and the cosmological constant), asking
  whether recent results give "another avenue of attack" and revisiting old ideas, "especially in the monolith";
  then "check the old ideas that died and check if they are really dead"; then, on the outcome, no errata for the
  superseded papers, but "we should make sure that our record is accurate".*
- *The idea search ran three surveys: A, the old ideas (the inventory); B, the recent record; C, the literature. The
  kill audits K1–K3 then re-checked A's dead ideas and the arguments that killed them.*
- *Tags in the reports: [R] the record says so, [I] the agent's inference, [C] or [I, computed] the agent's own
  computation, [L] literature with a reference (C), [X] an external datum quoted from memory (K2 only; check it
  before citing).*

## Short answer

- **No old idea revives.** K2 reopens none of its 25 ideas (generations G1–G9, flavour and neutrinos F1–F10, dark
  matter D1–D6). K3 finds none of its 30 reopened or unclear: 25 are dead, and E9, C6, I3, S1 and B1 are dead but
  narrow. Every narrow survivor, K2's G4, G5, F4 and F6 included, is a conditional mechanism on a declared input that
  a generic left–right Pati–Salam model with the same input reproduces.
- **The structural killers hold, some more narrowly than credited** (K1). Fact 3 never reached the monolith's T*/ℤ₃,
  which came from the K3/ADE boundary sector and the spatial sections, not from the fibre. Fact 2 does not reach
  uncharged uses of the trace mode, separate metric-valued fields or global (w₂) ties. Fact 4 has one misstatement
  (λ > −1/4), and Gate 690 is the wrong citation for Y¹⁴'s spectral action being undefined in Lorentzian signature
  (the claim holds by the monolith's prop:euclidean-sector). Every idea in these gaps has a killer of its own.
- **Some kills were argued wrongly; none of those ideas revives.** G1, G2, G7 and D1 (K2 §0); E7, I2, I3 and C6
  (K3 §0). E7's "exactly zero" fermionic Λ²|H|² coefficient, for instance, is a γ_F-graded trace that vanishes on
  every J-even operator, so it protects nothing.
- **Few open leads are bundle-specific** (B, C). B finds no open item in the record that could derive anything from
  the bundle on flavour, the cosmological constant or dark matter. On the generation number, the one record-named,
  unrun check that could give a bundle-specific constraint is GBM B7.1, the gauged D-parity anomaly on one 16 (low
  prior). The electroweak hierarchy's open work, led by the unrefereed su(16) Gildener–Weinberg race, is
  model-building (B §0, §9). C adds five leads that use the programme's structures, none on generations or flavour:
  CCM volume quantisation from the fibre's Clifford data (accommodation only), asymptotic-safety "resurgence" of the
  Higgs mass term (low prior), the vacuum energy of the one string class strict K2 leaves (months; no such model
  exists yet), Higgs–dilaton TDiff gravity (data lean against it) and vorton relics of the ℤ₂ strings (a
  constraint; null expected) (C §3).
- **Errors in superseded documents** (the monolith and v67/v93, phase-I gates and topics, the predictions ledger,
  the May Higgs-kinetic paper) are listed as errata candidates in K1 §8, K2 §5 and K3 §5. By the author's decision
  they are not applied. The same lists correct the inventory in places (K1 §8 item 1, K2 §5 E6, K3 §5 item 6);
  where the two disagree, the audits are the later word.

## What changed in the record

Notes dated 25 Oct, where the current record leaned on a point the audits correct (K1 §8 items 2, 3 and 6; K2 §5
E2; K3 §0 items 2 and 3):
- `../design_report.md`: under Fact 4, and item 3 of §7 (the definite branch λ > −1/4);
- `../topology_cosmology_2026-09-29/SCOPING.md`: the Y¹⁴ premise (Gate 690), the ρ₃ row, the de Sitter sign (the
  density-weighted metric) and the grounds of the R² closure;
- `../bundle_predictions_2026-10/NOTE.md`: the de Sitter sign, and the line of the cited SPEC sentence.

Before writing the notes the session checked at source what the current record says and what CC7 C10 and C11
withdrew. It also reran the four scripts behind the notes (`K1_work/weighted_dewitt_check.py`,
`k2work/d1_tstar_reps.py`, `K3_work/e7_graded_trace_check.py`, `K3_work/i1_i2_i3_checks.py`); each reproduces its
saved output. Nothing else in the reports was re-checked.

B and C were not propagated, with one exception. C §5 lists citation- and note-level gaps in the current record, none
of which reopens a closed route. One of them, Maldacena 2412.14014, missing from the gauge-metric paper's sphere-phase
remarks, was added there on 25 Oct with its follow-up, Chen–Stanford–Tang–Yang 2511.01400
(`gauge_metric_paper/submission_draft_2026-10-21/CHANGES.md` §11). C gives its journal reference wrongly ("JHEP 07
(2025) 123"); it is Int. J. Mod. Phys. A 41 (2026) 2647010. The other gaps are left as they are.

## Files (all in `working/`)

- `A_phase1_2_ideas.txt`: survey A, the inventory (the audits' SURV, or "survey") of old ideas on six open problems
  from the pre-v94 papers, phase I and phase II, with their fates; §9 ranks five worth re-examining. Its three
  read-only sub-surveys sit beside it: `sub_pre_v94_parent.txt`, `sub_phase1_gates.txt` and
  `sub_monolith_audits.txt`.
- `B_recent_record.txt`: survey B, the recent record (14 Sep – 24 Oct) on the same problems, with the follow-ups it
  leaves open, ranked (§9).
- `C_literature.txt`: survey C, published mechanisms that could use the programme's own structures, each checked
  against the record: ranked leads in §3, back-of-envelope derivations in §4 (`C_work/quick_checks.py`), the
  record's gaps and what not to re-propose in §5. `C_work/` also holds the grep term lists and hit lists.
- `kill_audit_K1_killers.txt`: the structural killers (the design report's Facts 2–4, the 10 Sep reconstruction,
  the 14 Aug reset, the topology review's corrections), with scripts and run-1 outputs in `K1_work/`.
- `kill_audit_K2_gen_flavour_dm.txt`: generations, flavour and neutrinos, dark matter, with scripts in `k2work/` and
  their combined log `all_outputs_run1.txt`.
- `kill_audit_K3_ew_cc_cosmo.txt`: the electroweak hierarchy and the Higgs mass, the cosmological constant and dark
  energy, inflation, strong CP, baryogenesis, with scripts and outputs in `K3_work/`.

The reports name these files by their scratchpad paths (`...\scratchpad\ideas\<name>`, or `scratchpad/ideas/<name>`
in C); each is here as `working/<name>`. Their other pointers (R = the repository, P = its parent folder, M = the
monolith, and so on) are defined at the top of each report, with line numbers as of 25 Oct; `MEM:x` in A and
memory "x" in C name session memory notes outside the repository. The Python scripts need Python 3 with NumPy,
SciPy and SymPy; `C_work/grepterms.sh` greps the repository at a fixed path.
