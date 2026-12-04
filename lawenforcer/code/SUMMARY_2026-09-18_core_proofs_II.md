# Core proofs II — return summary, 2026-09-18

The finite-geometry core is on firmer mathematical ground. Several results that were previously supported mainly by matrix calculations now have explicit proofs in the paper. Two stronger interpretations failed scrutiny and have been removed. The chosen reading remains available with a precise Grassmann fermion-action prescription.

## What is now proved

- The two stated colour assignments satisfy order zero; the stated left/right assignment does not. `core_blocks_II.py`: 576 exact basis-pair checks per colour assignment, zero residual; counterexample entry 1.
- The first-order condition produces the shared-complex Standard Model algebra for the chosen nonzero Majorana line. The proof explains equalizer dimensions 40, 24, 13 and 24, including the distinct Schmidt-rank-two algebra. `core_blocks_II.py`.
- The fluctuation spaces have complex dimensions 24 and 128, projected real dimensions 24 and 72, and invariant sum 80. The proof specifies what projection is being taken and distinguishes the conjugate representation conventions. `core_blocks_II.py`.
- The symmetric and antisymmetric menus, their tensor decompositions, the four Lorentzian sign tables, fibre-vector selection and finite Wick map now have explicit algebraic proofs. Real menu dimensions are 272 and 240. `core_actions_II.py` and Section 4.
- With independent positive-Weyl Grassmann coefficients, the (6,6) action has nonzero kinetic, Dirac and right-handed Majorana terms. The kinetic matrix has rank 64 and the nonzero Majorana block rank 4. All six Lorentz-generator identities were checked exactly. `core_actions_II.py`.

## Two corrections that matter

The first-order Majorana fluctuation space is not a rank-one slice: an explicit matrix in it has rank 2. The composite scalar scenario used in the running calculations is now clearly an extra restriction, not something derived from the field-space dimensions.

The earlier statement that the Grassmann and reconstructed sesquilinear fermionic actions were both complete mixed two different rules for multiplying fields. Under the tested reconstruction, commuting fields retain kinetic/Dirac terms but lose Majorana; Grassmann fields do the reverse in (6,6). The unrestricted Weyl Grassmann bilinear retains all three. `core_exterior_II.py` independently confirms the correction by expanding the actual field in exterior-algebra monomials and applying integration by parts. This narrows the working prescription; it is not a claim that every alternative quantization is impossible.

## Frozen checks and delivery

A1–A3, A5, F1, F3 and the supplementary F4 passed. Informative A4 and F2 refuted the older interpretations just described. P1 passed after a LaTeX macro typo and an appendix line overflow were fixed; failed logs are preserved. Integration also emitted harmless Python backslash SyntaxWarnings, recorded in the results note.

The final PDF has 31 pages and 26 formal statements. `core_proofs_II_final_audit.py` reports zero TeX errors, undefined references, unresolved citations, duplicate labels or overfull boxes. All 31 pages were rendered and visually reviewed. The baseline input inventory is unchanged; the action prescription and composite-model restriction are explicitly qualified alongside it. Earlier TeX/PDF sources, historical notes and results are preserved.

Files:
- `finite_geometry_reading_A_draft.pdf`: revised research paper.
- `RESULTS_2026-09-18_core_proofs_II.md`: frozen tests, full proof record, failures and verification.
- `PROMOTION_MEMO_2026-09-18_core_proofs_II.md`: updated statement classifications and limits.
- `results/core_II_*.json`: exact matrices, kernels, span bases, provenance and exterior coefficients.

## Where the programme stands

There is a stronger conditional reconstruction of the finite particle algebra and allowed field spaces. There is a consistent classical quadratic fermion action under the selected prescription. This still does not supply the dynamical vacuum, an interacting quantum theory, the number of families, a Higgs-mass prediction or a derived gauge connection. The shear programme was not reopened.

The next core work should finish the remaining compound pure-spinor/stabiliser claims and classify the multi-family menu, including antisymmetric-family channels. Phenomenology should then be revisited with a clearly chosen scalar sector. Nothing was promoted to canon; narrow proved results are ready for human review as listed in the new memo.
