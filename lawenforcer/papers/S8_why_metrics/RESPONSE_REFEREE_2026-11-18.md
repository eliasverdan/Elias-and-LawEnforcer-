# Response to the external referee report of 18 November 2026

The report was pasted by the author on 18 Nov and is not stored here. It was written on the 42 pp version. Numbers below
are those of the present build (52 pp); Theorem A is still 4.5 and Theorem B is now 4.15. Drafted for the author's use;
not sent to anyone. Every change was read by a separate model instance acting as referee (`REFEREE6_S8_2026-11-18.txt`,
MINOR REVISION, all items applied), which is not independent peer review.

## The four revision items

1. **Make the outlined proofs behind Theorem B and Theorem 4.3 self-contained.** Done. New Appendix A:
   - Proposition 4.14 (Feynman structures on the space of metrics) proved in full: the five covariant maps, their
     multiplication table, the six equations, the solution family, the rank, the image and the symmetry condition.
   - The eleven modules, with weight spaces, helicity sectors, signatures, the criterion and one gauge family for each
     passing form.
   - The bounds of Theorem 4.15 and the intertwiners of Lemma 4.4.
   Every entry was recomputed in exact arithmetic by the drafter and spot-checked independently by the referee instance.
   No statement of the paper needed correcting.
2. **State the tension between (N0) and internal symmetry.** Done, in one paragraph of Section 1.5 and one in the
   conclusion: the Lorentz action that selects the space of metrics is what severs its link to the gauge group.
3. **Present Theorem B as the main result.** Done in the abstract, the introduction and the conclusion. The two theorem
   boxes keep their order and their letters, so that "Theorem A" and "Theorem B" mean what they meant in the report.
   The text says that neither is a corollary of the other, and that (A5) is close to its conclusion.
4. **Trim material imported from companion work.** Not done. Sections 5 to 7 are unchanged. This is a decision about
   the paper's shape and is left to the author.

## The main concerns

- **3.2 (Theorem A is close to its conclusion).** Accepted. See item 3.
- **3.3 (the premises of Theorem B; gauge dependence).** Addressed in part by the new Section 2.3 and its Theorem 2.8
  (below). Irreducibility stays a premise, and the paper says why it cannot be traded for a condition on the exchange.
- **3.4 (scope).** The abstract now says that both statements concern symbols or free fields at a flat point.
- **3.5 (verifiability).** Item 1. The Record identifier is still to be assigned, and four companion works are still
  unpublished.
- **3.6 (independence of verification).** Unchanged, and the point stands. No human expert has checked Section 4.

## The suggested routes

- **4.2 (fix λ on shell through the exchange).** The suggested result holds and is proved: Theorem 2.8. For n ≥ 4,
  exactly one bilinear form on the sources, independent of k and not assumed symmetric or invariant, restricts on the
  conserved sources of every light-like k to the helicity sum; it is T·T′ − tr T tr T′/(n−2), and its inverse is G₋½.
  Proposition 2.7 gives the duality: (P) holds exactly when the inverse form has rank n(n−3)/2 on those sources. Three
  limits are stated: the values are needed, not only rank and sign; positivity without the rank admits every λ ≤ −½;
  and the uniqueness is special to symmetric tensors. The theorem characterises the form through on-shell data. It
  does not derive that the internal form must be that form.
- **4.1 (couple to the conserved translation current).** Worked out and not adopted as a replacement. Remark 4.8
  states it and says why: it is premise (iv) on the dual space, it names the module and the planes outright, and by
  Weinberg (who assumes helicity two and derives universal coupling) and Deser it assumes the graviton. A count of
  Noether currents leaves two ten-dimensional source spaces, the second being that of the Maxwell field with a
  two-form. A premise of helicity two selects the module at once but leaves λ < −¼ free.
- **4.3 (drop irreducibility).** Does not go through. The Maxwell field with a two-form passes the source-side
  condition with rank three (Remark 4.16). On the source side irreducibility is the count dim T − 2 dim P_k, and that
  count is nullness.
- **4.4 (interaction consistency).** Not attempted.
- **4.5 (economy principle).** Already in Remark 4.7; unchanged.

## Minor points

- tr Y⁵ = 5/9 is now written inline.
- The sentence before Theorem 4.3 now says that four of the eleven modules carry no form.
- "The nature of the vacuum": not addressed.
- References: the 2026 references were not re-verified in this round.

## What the referee instance added

- "λ = −½" is defined only together with the gauge planes: all forms a·G_λ with λ < −¼ are one quadratic Lorentz
  module, related by automorphisms. The introduction, the abstract and Theorem 4.3 now say so.
- The sentence in Definition 4.10 that the on-shell limit does not depend on the direction of approach is true and
  now has its proof.
- Lemma 4.4 now states that it uses the standing hypothesis.

## The second set of suggestions (same day)

Numbers are those of the 57 pp build.

1. **Rebuild on Theorem 2.8; rerun the rival analysis on the source side.** Done as a pre-registered test, refereed.
   - The condition "the conserved on-shell sources determine the momentum-independent form" holds for the space of
     metrics and fails for every admissible gauge family on every rival (Appendix A.6). Thirty predictions frozen
     before the run were met.
   - It is now Theorem 4.19, with a hand proof: under one family, null gauge planes and positive physical modes, the
     space of metrics is equivalent to that condition, and also to indecomposability of the internal space with its
     form and gauge planes.
   - It does not make (P) a theorem. Without nullness the space of metrics with parameter below −½ passes. So the
     premise of Theorem B does not become an on-shell statement; a third sufficient premise does.
   - The paper says plainly that this is an irreducibility premise in a weak form.
   - "Justify ultralocality physically": not attempted.
2. **A BRST origin of the spinor module.** Checked, negative. At −½ the unphysical part of the field space is a (4,4)
   space whose Clifford algebra is that of four ghost and antighost pairs, and the de Donder conditions are the form
   paired with the gauge directions. But this holds for any quadratic space with a maximal null subspace, the ghosts
   of BRST are extra variables and not field directions, cohomology leaves two states, and the grading is not Lorentz
   invariant. Stated in the Clifford remark of Section 2.
3. **Coleman–Mandula.** All three ways out are in the programme's record as closed: twisting (only the trivial
   frame-associated structure gives sixteen fields of spin ½; Proposition 8.4 and the text after it), a dynamical
   observer (closed on data), a dynamical soldering field (its Goldstone and ghost content was computed: an
   indefinite kinetic form and a tachyon). Not added to the paper beyond what Section 8 already says.
4. **Predictions.** The record's standing result is that the bundle alone gives none. The parity type is fixed by the
   geometry and its exactness is declared; the gauged fermion parity is the global form of Section 7 and adds no
   selection rule for local operators; no relation between gravitational and gauge couplings was found; the family
   number is declared.
5. **Robustness beyond a flat point.** Done for the free theory on a fixed background (61 pp build, Section 4.6).
   - The selection of Theorem B holds in every fibre, on any background, for operators whose principal symbols are
     Lorentz covariant. No condition on the background is needed for this part.
   - For a homogeneous theory (no dimensionful coefficients beyond the curvature), exact gauge invariance holds if and
     only if the background is Einstein, and the operator is then the linearised Einstein operator with cosmological
     constant; in the de Donder gauge it is of Laplace type with the same form. The statement about the background is
     known (Aragone–Deser; Deser–Henneaux); what is added is its place after the classification of the module.
   - Without homogeneity it is false: linearised gravity on a background conformal to an Einstein metric, rewritten,
     is a counterexample. The paper states it.
   - The rival free theories exist on every background.
   - The third form extends verbatim. Theorem A extends for sections algebraic in the metric.
   - The nonlinear theory, the BV field-space metric and loops: not done.
