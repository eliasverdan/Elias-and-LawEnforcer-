# Review of the common-parent operator audit

9 September 2026. Review of the new [registration](PARENT_OPERATOR_RESTRICTION_2026-09-09_REGISTRATION.md), [exact checker](PARENT_OPERATOR_RESTRICTION_2026-09-09_CHECKS.py), [result](PARENT_OPERATOR_RESTRICTION_2026-09-09_RESULT.json), [representation construction](PARENT_OPERATOR_RESTRICTION_2026-09-09_REPRESENTATIONS.md), and [boundary-closure analysis](PARENT_OPERATOR_RESTRICTION_2026-09-09_CLOSURE.md). This reviewer developed the separate representation construction and subsequently inspected the independently written root checker and closure argument. No scientific suite or vacuum comparison was rerun for this review. Only this review artifact was written during the review.

**Disposition: no blocking error found in the stated conclusion.** The common H-invariant internal core exists, while the actual retained boundary symmetry admits additional local operators that depart from its ties. This is not a no-go theorem for all ultraviolet parents and is not a computation of a graph beta function. No necessary source/result correction was identified.

## 1. Registration and provenance

The checker follows the frozen algebraic controls: exact Clifford/representation matrices, canonical regrouping, centre tests, H/K/G commutants, source-projector obstruction, six local projectors, sigma dressing, gauge contraction tensors, independent copy/mass parameters, and reuse of the separately registered physical witness. It does not search a changed parent action for a vacuum.

The result reports thirty-three passed checks: twenty-seven algebraic/transcription/reused-witness controls and six preservation controls. The current source SHA256 agrees with the result, and each of the six protected input hashes agrees with its current file. This confirms the manifest's present integrity; it is not an independent historical timestamp proof or thirty-three separate continuum theorems.

The physical witness is read from the preserved residual result, not imported by executing its top-level checker. Consequently its prior experiment is not rerun or retuned. The result continues to identify its tree-spectrum/one-loop-static scope explicitly.

## 2. Exact generators, embeddings and the common core

The five gamma matrices satisfy the Euclidean Clifford algebra exactly over SymPy, and i gamma_a gamma_b/2 gives ten Hermitian Spin(5) generators. The SU(4) matrices give the standard full traceless Hermitian fundamental generator space. The differing normalizations of some Cartans do not affect the algebra/commutant arguments. The separate colour and weak generators used for quadratic Casimirs have the conventional normalization needed for the displayed 4/3 and 3/4 values.

The map T0 is the actual permutation between short ordering (two eight-dimensional Spin(4) blocks) and long ordering (one twelve-dimensional quark block and one four-dimensional lepton block). Its orthogonality and the short/long block support checks match the physical unprojected branching.

The check `(T0 t T0^T) T0 = T0 t` is an exact basis-transcription identity once the short representation has been defined by conjugation. It should not be interpreted in isolation as discovering an independent physical H symmetry. The nontrivial content is the separately specified common carrier and the branching/source audit. The accompanying notes maintain that distinction.

The centre enumeration correctly finds only (1,1) and (-I4,-I4) in the kernel of 4 tensor 4. The tested long Z6 generator maps to that diagonal kernel and has order six; the short Z2 generator also maps to it. The full-kernel and injectivity arguments require the analytic scalar-factor reasoning given in the representation note, beyond checking the stated generator. That reasoning is sound: identity of a tensor product forces scalar factors, and the long embedding's lower SU(4) entry requires z^3=epsilon, giving exactly the six displayed kernel elements. Thus the faithful quotient conclusion is supported by the analytic argument and its exact transcription together.

## 3. Why the commutant count is exact

The checker does not estimate a floating matrix rank. For each algebra it selects diagonal Cartans with sixteen distinct joint weight tuples. Any matrix commuting with those Cartans must be diagonal in this basis. Commutation with any nonzero off-diagonal generator entry then equates the two corresponding diagonal values. Connected components of the union of those entries give exactly the independent scalar blocks.

The selected H Cartans lie in the generated algebra, even though the two Spin(4) Cartans are written separately as SL3 and SR3. In the checker's gamma convention, writing S_ab=i gamma_a gamma_b/2, they are

    SL3=(-S_12+S_34)/2,
    SR3=(-S_12-S_34)/2,

with the gamma indices here numbered one through five. The K and G Cartans are explicit members or linear combinations of the corresponding listed generators. Hence their use does not impose an extra unrelated diagonality condition.

The resulting exact component sizes are

    H: 16;
    K: 6,6,2,2;
    G: 6,3,3,2,1,1.

They give commutant complex dimensions 1,4,6. Since the short and long unprojected carriers are identified by T0, the same dimensions hold for their intertwiner spaces. The groups at issue are connected; passing to the specified central quotients does not invalidate the Lie-algebra commutant calculation on these descended representations.

These are physical **internal** carrier counts. They are not counts of direct maps between the all-left chiral carriers. The representation note correctly distinguishes those carriers and their bilinear mass pairing, including the conjugated doublet coefficients and the neutral Dirac cross block.

## 4. Source projection exposes the missing parent symmetry

PiS and PiL represent the two opposite choices of Lorentz chirality on the internal Spin(4) summands. They are complementary idempotents and commute with all actual K generators. The chosen broken Spin(5) generator mixes those summands, giving a nonzero commutator with PiS. The recorded rank32 and squared Frobenius norm8 refer to the thirty-two-dimensional internal-by-Lorentz-chirality-label matrix; ordinary Weyl spin components are not newly counted physical modes.

This is an explicit obstruction to treating the existing source space as a pointwise H module. It is sufficient to invalidate the naive inference that an H-scalar core automatically supplies H Ward identities for the retained boundary problem. It does not prove that no larger theory could transform or replace the projectors as fields; that broader question is explicitly left open.

The symbolic core also correctly retains independent k_s, k_l and complex lambda. They commute with H on the two-copy internal space without any equation linking them. The trace controls are checks on that explicit parameter family. They are not a classification of every possible higher-derivative parent operator, but one such independent allowed family already suffices to show that the stated internal symmetry alone does not fix a kinetic/mass relation.

## 5. Six admissible local directions and sigma covariance

The six projectors are exact orthogonal Hermitian idempotents with ranks q6, ell2, u3, d3, e1 and N1, and sum to I16. Their colour, weak and hypercharge values agree with the actual source representations. The normalization Y=X/6+T_R^3 is the physical hypercharge convention used in the closure note; it is not an erroneous use of 6Y in the polynomial coefficients.

The up projector is G-equivariant, fails K and H covariance, and is linearly independent of the identity. Delta=T0 P_up therefore supplies a genuine independent bridge direction between the admitted source spaces. It does not introduce a new family direction and does not rely on a far-end field or Wilson transport. The difference in the coefficient's support is physical input freedom already permitted by the current local G reduction.

The finite sigma representative test uses valid K-valued representatives and a valid G element. Its equality verifies one transcription. Independence under every allowed right G representative follows from the all-generator G-intertwining identity together with the analytic dressing law. Thus the argument correctly retains independent K_s x K_l gauge values rather than silently replacing the junction gauge group with diagonal G.

The notes also preserve the crucial stabilizer distinction. Replacing sigma by (H_s x H_l)/G_diag would still allow all six G intertwiners. A proposal for actual local H protection must instead supply an H stabilizer and compatible domains, or another demonstrated matching mechanism. The suggested H-diagonal junction with breaking a positive distance away is appropriately conditional. The short/long full-edge gauge increments +4/+6, changes to source projections and reduction data, and the possibility of different interface implementations are all stated as changes to the theory rather than properties already established here.

## 6. Closure versus an actual quantum calculation

The Casimir contractions are exact available tensor structures: colour acts on q,u,d but not ell,e,N; weak acts on q,ell; Y^2 distinguishes all six supports. Acting on a universal identity therefore leaves its one-dimensional internal span at the algebraic level. This correctly shows that the actual boundary tensor algebra contains additional invariant structures.

It does **not** prove that any specified graph loop has a nonzero divergent coefficient in those directions. The closure note explicitly requires the actual propagators, vertices, regulator, subtraction and full diagram sum before making that stronger claim. No beta-function value, noncancellation theorem or numerical running rate is reported in the result.

The cited external precedent is accurately scoped. In [Georgi, Grant and Hailu, Brane Couplings from Bulk Loops](https://arxiv.org/pdf/hep-ph/0012379), equations (3.6)-(3.7) contain the divergent fermion correction and its boundary kinetic contribution in a five-dimensional Yukawa orbifold theory. That is a different model and supplies no coefficient for this graph. The second [orbifold gauge paper](https://arxiv.org/abs/hep-th/0204223) likewise distinguishes bulk and brane renormalization effects in its own reduced-boundary gauge theory. Neither citation closes the graph-specific quantum calculation.

An explicit ultraviolet parent could fix allowed boundary coefficients through matching even when the low-energy symmetry does not forbid those operators. Therefore the report must continue to say that the current graph lacks symmetry protection, not that every ultraviolet parent necessarily has arbitrary independent matching data. The notes and result currently make the correct narrower claim.

## 7. Validity and limits of the reused physical witness

At the already selected common core kappa=.1 and lambda=1, adding epsilon T0 P_up is exactly the previous deformation lambda_u=1+epsilon, with every other bridge and the neutral Dirac action fixed. No graph operator or weight needs changing to interpret the old experiment as this witness.

The preserved rows epsilon=-.25,0,.25 retain positive static pi curvatures approximately .1469242,.1591370,.1680974 and first up/lepton pole ratios .8400327,1,1. Their physical interpretation remains the one established in the earlier [independent review](SYMMETRY_RESTRICTED_WILSON_2026-09-09_REVIEW.md): full classical graph characteristic poles, correct first-channel ordering, exact family multiplicity and accidental two-channel coincidences, combined with a one-loop static endpoint diagnostic. The first-pole plateau at positive epsilon does not remove the varying second channel. Pi is an electroweak enhancement endpoint, and lowest sampled energy is not a global minimum certificate.

This is a counterexample to the claim that the **existing symmetry and local endpoint vacuum condition** enforce the common-core ratio. It is not a counterexample inside an additional axiom that explicitly forbids the projector deformation by definition; rather, the algebraic result shows why the existing physical symmetry does not derive or protect that extra axiom. The closure note spells out this boundary of the argument.

No new changed-parent vacuum, quantum pole, realistic flavour fit or observed relation is obtained by reusing these rows. Their use is valid for the stated purpose and avoids an unnecessary repeated numerical experiment.

## 8. Reporting disposition

The supported conclusion is constructive and limited: a precise common internal parent core exists; its intended relative representation coefficients are not enforced by the actual retained boundary problem; an explicit allowed local projector variation has a previously checked physical spectral effect at the same locally stable endpoint. The route to a stronger theory must address the stabilizer/projector completion or supply calculable ultraviolet matching, while retaining the independent derivative-order/copy-space question.

No blocking correction is required provided that wording is retained. The present result is not a full parent action, a quantum closure theorem, a no-go theorem for ultraviolet completions, or the desired new realistic observable relation.

The completed [main report](PARENT_OPERATOR_RESTRICTION_2026-09-09.md) was also read after this review was drafted. It matches the construction, the 26+1+6 control count, the boundary obstruction and the reused witness's physical scope. For maximal precision, the conclusion should refer to the tested spectral relation and absent protection rather than suggest a theorem excluding every conceivable observable relation.
