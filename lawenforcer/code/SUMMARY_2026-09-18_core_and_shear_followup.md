# Core mathematics and shear dynamics — return summary, 2026-09-18

The mathematical core is stronger. The unmodified shear proposal is locally consistent, but it is not ready to support a cosmology. A broader matter check also found an exact limitation that changes the proposal's motivation.

## What changed in simple terms

Several statements previously supported mainly by numerical tests now have exact arguments. We proved that the observer construction has no additional nearby solutions after its trivial scalings are removed. We derived the curvature formula directly. We repaired the charge conventions so that the same definitions give the usual quark and lepton charges, and added the short particle-representation branching proof. These are conditional mathematical results; the existing physical/framework inputs remain inputs.

We also proved that adding arbitrary finite matter blocks cannot alter the volume part of the pointwise identity. However, the stronger statement that a constant weak map removes EVERY matter correction is false in general. Allowing quarks and leptons to have different Yukawa couplings produces a surviving current, with an exact coefficient 1/18 in a concrete admissible example. The old colour-universal example remains correct; its generalization does not.

For shear we went beyond the previous kinematic construction. A local analytic observer field exists on exactly flat spacetime that satisfies the constraint and every field equation on the zero-multiplier branch. But this also shows that the constraint can largely restrict the choice of observers without producing spacetime curvature or a dark-matter source. The action leaves observer functions freely specifiable on this branch. Its normalized shear has no continuous limit when shear vanishes, so ordinary perturbation theory around a perfectly isotropic observer is unavailable.

This is not a proof that every anisotropic solution is unstable. It is a concrete reason to stop short of calling the present action a predictive cosmological model. We need a specified physical/gauge status for the observer, a treatment of zero shear, and an exact condition on the surviving matter currents before doing cosmological simulations.

## Frozen outcomes and evidence

| Item | Outcome | Evidence |
|---|---|---|
| K1 exact local rigidity | PASS | core_exact_followup.py run2: rank 15, kernel 5, nonzero exact minor 486. Full differential plus implicit-function proof written. |
| K2 undensitized fibre curvature | PASS | core_exact_followup.py: zero residual on 1000 basis triples; Lorentz span rank 6. General analytic connection proof written. |
| K3 charge dictionary | INFORMATIVE, resolved exactly in stated conventions | core_exact_followup.py: selected spin weights 3/2 and 1/2, exact identity L=Q-2(B-L)+C, usual particle charge table. Physical normalization is calibrated on the lepton. |
| K4 volume-coefficient protection | PASS | core_exact_followup.py: 625 Clifford words; no grade-four term with a matter insertion. Proof covers arbitrary finite matrices/family size in the product model. |
| K5 / V3 broader matter check | INFORMATIVE, negative for universality | core_matter_followup.py: generic split one-family correction 0.05555555555555556; two-family correction 0.013888888888888892. Special equator/pole samples vanish at numerical precision. |
| V5 exact matter counterexample | PASS for the counterexample | core_matter_exact_counterexample.py run4: correction (gamma^1-gamma^3)/18; every finite-operator admissibility residual exactly 0. |
| D1 full local shear-action solution | PASS, local analytic existence | shear_dynamics_followup.py: J=1, dJ/d(v1,11)=-1/(sqrt(2)r). The written noncharacteristic analytic-existence argument supplies a neighbourhood solution with flat metric and zero multipliers. |
| V4 next-order shear check | PASS | shear_prolongation_followup.py: all four derivatives of J vanish after the recorded third-order continuation. |
| D2 observer evolution | INFORMATIVE, unresolved predictivity | shear_dynamics_followup.py: observer/multiplier principal block rank 2 out of 4 at the tested generic covector; exact branch retains two freely prescribed observer functions. No ghost or stability theorem claimed. |
| D3 regular zero-shear limit | FAIL, as predicted | shear_dynamics_followup.py: four normalization-derivative eigenvalues 1/r and two distinct limits at zero shear. |
| D4 fixed/dynamical observer comparison | INFORMATIVE | External data in the fixed case; unsupplied physical evolution or gauge interpretation in the dynamical case. No dark-matter stress is forced by the flat branch. |
| P7 paper verification | PASS | core_followup_final_audit.py run3: 26 formal statements, 0 missing references/citations, 0 TeX errors, 0 overfull boxes, unchanged input inventory and matching PDF hashes. core_followup_pdf_qa.py: 27 pages, all visually inspected. |

The local-existence theorem is used with analytic data on a timelike surface, not a physical-time Cauchy-stability theorem. Its precise hypotheses, reference, explicit velocity data and all field-equation checks are in the results note.

## Deliverables

- RESULTS_2026-09-18_core_and_shear_followup.md: frozen blocks, complete proofs, exact counterexample, explicit shear solution-existence construction, dynamics diagnosis and full run history.
- PROMOTION_MEMO_2026-09-18_followup.md: revised classifications and review recommendations. The earlier memo remains unchanged.
- paper_reading_A/: updated non-canonical research manuscript, including the core proofs and counterexample. Shear dynamics were not inserted into the paper.
- finite_geometry_reading_A_draft.pdf: corrected delivery PDF, matching paper_reading_A/main.pdf.
- scripts/: new exact-core, matter, shear, prolongation, integration and audit scripts. results/: full printed outputs, rational matrices, polynomial coefficients, NPZ data, hashes and PDF QA.
- results/core_followup_original_sources/: the prior manuscript sources and PDF, preserved before integration.

New-script defects were recorded rather than hidden: a factor-of-two charge normalization, symbolic structural-equality/expression-growth problems, and an audit macro-delimiter assumption. Their stopped/failed outputs remain on disk; successful runs retain the frozen mathematical tests. The actual runtime is recorded separately from the historical environment.

## Where this leaves the programme

Continue the core mathematics. The next unresolved proof packages are the complete equalizer/fluctuation classification and the full product fermionic action. Global uniqueness remains unproved. Family count, Yukawa values, vacuum inputs and the other stated framework choices remain inputs.

Hold phenomenological development of the present shear action. Before modifying it, classify when the complete matter correction vanishes, decide what supplies or removes observer dynamics, and state how a shear-free limit should be handled. Those are substantive new hypotheses, not routine numerical improvements.

Nothing was promoted. No numbered gate, canonical directory or predictions ledger was changed.
