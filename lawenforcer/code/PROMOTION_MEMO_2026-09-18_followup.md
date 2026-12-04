# Promotion memo follow-up — 2026-09-18

Non-canonical decision support. Nothing promoted; no gate. Read alongside PROMOTION_MEMO_2026-09-18.md, which is preserved as the historical audit. The full new proofs, frozen checks and failed-run history are in RESULTS_2026-09-18_core_and_shear_followup.md.

## Changes to the previous classification

| Statement | New status | Scope and evidence |
|---|---|---|
| prop:unique | Analytic local theorem with exact algebra certificate | core_exact_followup.py run2: rank 15, nullity 5, minor 486. The manuscript now includes the actual differential and implicit-function argument. Two scalings are removed; global uniqueness remains open. |
| prop:16 | Analytic | Replaced the Casimir-only proof by the half-spin branching of the graded tensor product. Casimir values follow from the fundamental formula. No family count is inferred. |
| prop:framed | Analytic in the declared frame, chirality and physical-charge conventions, with exact matrix certificate | Quaternionic/plane arguments prove the axis and eight-choice claims; the Fock-weight argument fixes the selected line and charge normalization. core_exact_followup.py: exact charge residual 0, spin weights 3/2 and 1/2. Physical labelling is calibrated, not predicted without inputs. |
| prop:curv | Analytic | Levi-Civita metric-compatibility proof gives R=-rho_V(w)/4 for every lambda other than -1/4, for the undensitized fibre metric. Exact check: 1000 basis triples, residual 0, Lorentz span rank 6. Claim restricted holonomy algebra, not a new particle gauge connection. |
| prop:volumeprotection (new) | Analytic | Clifford degree proves the four-form coefficient is independent of arbitrary finite matter matrices in the pointwise product model. Exact enumeration: 625 words, no grade-four word with a matter factor. Pure even-K traces vanish by anticommutation/cyclicity. |
| prop:frozenweaklimit (new) | Exact algebraic counterexample | core_matter_exact_counterexample.py run4 gives (gamma^1-gamma^3)/18 for admissible quark/lepton-split one-family Yukawas despite constant weak map. Every operator admissibility residual is exactly 0. |
| prop:ccmmatter | Still numerical as a whole, explicitly restricted | The protected coefficient is now split into a proved statement. The full universal extension of frozen-weak exactness is false; the historical colour-universal block results remain valid within their tested scope. |
| thm:sm and remaining unchanged packages | Retain previous classifications | Correct charges do not by themselves prove the complete block equalizer or fluctuation classification. A complete product fermionic-action proof is still required. |

The revised manuscript has 26 formal propositions/theorems/corollaries: the prior 24 plus the two explicitly separated matter statements. See the final audit output for the mechanical count.

## What can be considered for promotion

In addition to the narrow items already recommended, the local rigidity theorem, the half-spin branching, undensitized curvature, framed representation dictionary, arbitrary-matter volume-coefficient protection, and the exact limit on frozen-weak exactness are now reviewable. The exact algebra has no floating-point tolerance. A human should review their stated domains and the matrix certificate before choosing canonical placement.

Do not promote a global uniqueness theorem, a full general matter operator identity, universal vacuum-selection conclusions, a family number, viable Higgs mass, Lorentzian bosonic spectral action, or derived gauge connection. None has been established.

## Shear programme decision

A new local analytic solution of all the proposed shear-action equations exists on Minkowski spacetime, with a nontrivial dynamical observer and lambda=tau=0. The explicit two-jet has J=1 and derivative dJ/d(v1,11)=-1/(sqrt(2)r); Cauchy–Kovalevskaya supplies the local solution. This is more than the previous kinematic metric construction, but is a local vacuum existence theorem only.

The same analysis reveals unresolved observer evolution: one scalar constraint leaves two freely prescribable observer functions on this branch. The principal observer/multiplier block has generic rank 2 out of 4; this is not, by itself, a ghost proof. The normalized shear also has no continuous zero-shear extension, and its derivative grows as 1/r. The proposal is therefore not ready for stability or cosmology claims. The stronger matter motivation needs repair because weak constancy alone is insufficient once the Yukawas split.

Recommendation: continue the core mathematics; hold phenomenological development of this unmodified shear action. Specify extra observer dynamics or a justified gauge interpretation and a zero-shear treatment before new evolution calculations. Those would be new hypotheses, not consequences of the results here.
