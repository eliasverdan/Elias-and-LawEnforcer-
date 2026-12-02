# Metric-bundle framework: review of the whole construction

7 September 2026. Independent, noncanonical review; no existing gate, Card, manuscript or ledger has been changed.

## Assessment and scope

The programme contains useful conditional mathematics, but several surviving claims fail at the transitions between mathematical objects. The most consequential findings are a factor-four curvature normalization mismatch; use of tangent-frame symmetries as fibre isometries; an incomplete strong-CP theorem; and incompatible spectral-action moment and truncation conventions. These are more fundamental than the numerical certification issues identified in the earlier tractability review.

This is a review across the construction's dependency chain, not a claim to have independently proved every proposition or reproduced every numerical gate. I inspected the foundation and prediction ledgers, the main manuscript's foundational and downstream arguments, the finite-algebra reconstruction, and relevant gate/audit sources. The current physical frontier includes the September 761A/B successor work, beyond the generated August STATUS snapshot. The bounded new calculations are exact arithmetic checks, documented below.

In the references below, **M** means `paper/sm_from_lorentzian_metrics_standalone_clean.tex`; line numbers refer to the source inspected on this date. **F** means `canon/FOUNDATION_CONTRACT_v94.md`; **P** means `canon/PREDICTIONS_LEDGER_v94.md`. These are source references, not manuscript page numbers.

| Layer examined | Assessment after this review |
|---|---|
| Metric bundle, DeWitt signature and curvature | Signature calculation survives; the printed metric and curvature use incompatible scales. |
| Compact Lie algebra, spin branching and global group | The algebraic Pati–Salam type and half-spin branching remain useful. They do not establish an isometric fibre action or a physical gauge theory. |
| Trace reduction, compactification and total-space reduction | Moving a direction between factors does not by itself preserve the gauge action, domains, spectrum or quantum action. An explicit group inclusion in the manuscript is impossible. |
| Finite algebra and physical fermion carrier | The conditional classification is useful; several selection principles remain inputs, and the physical module is explicitly inequivalent to the initial Cartan module. |
| K3/ADE, discrete sectors and family counting | The current contract already records auxiliary-cap status, family primitivity/factorization premises and domain dependence. This review does not newly resolve those issues. |
| Dirac operators, positivity, traces and phases | The contract correctly retains major analytic qualifications. The strong-CP phase closure does not follow from the argument cited for it. |
| Spectral action, normalization and gravity | Missing Mellin/Gamma conversions and invalid exact-truncation reasoning need repair before downstream numerical reuse. |
| Scalar potential, symmetry breaking and protection | Homogeneity of a fixed fibre does not establish protection for the full extended and reduced physical model. |
| Wilson-Higgs successor, thresholds and observables | The recent conditional EFT work remains worth pursuing, subject to the already identified continuum, phase, matching and numerical-bound obligations. |

## 1. The printed fibre metric has scalar curvature -9, not -36

**Classification: verified normalization inconsistency. High priority.**

M:971–975 defines the metric on actual symmetric-matrix variations:

\[
G_{\lambda,q}(h,k)=\operatorname{tr}(q^{-1}h q^{-1}k)
 +\lambda\operatorname{tr}(q^{-1}h)\operatorname{tr}(q^{-1}k).
\]

M:22162–22233 instead calculates on symmetric-pair generators with metric `Tr(ST)` and curvature `-[[S,T],U]`, obtaining -36. The coordinate conversion is load-bearing. For the orbit map \(g\mapsto g^Tqg\), a q-self-adjoint generator S gives

\[
h=S^Tq+qS=2qS.
\]

Consequently the pullback of the printed metric is **four times** the generator metric used in that calculation. In actual variation coordinates the curvature has the corresponding factor 1/4. The result is

\[
R_F=-\frac{n(n-1)(n+2)}8,
\qquad R_F=-9\quad(n=4).
\]

This is independently supported by Dolcetti–Pertici, *Differential properties of spaces of symmetric real matrices*, Proposition 2.4, which treats the same trace metric in every signature. Their result is for lambda=0; the flat trace direction explains extension to every nondegenerate lambda. [Primary source](https://arxiv.org/pdf/1807.01113).

I also checked this directly from the coordinate Levi-Civita connection

\[
\nabla_HK=dK[H]-\tfrac12(Hq^{-1}K+Kq^{-1}H).
\]

The new script verifies its Koszul identity and contracts its curvature, without importing the existing commutator normalization. Exact results for n=4, in both Euclidean and Lorentzian signatures, are:

| Quantity | Manuscript value | Value for the printed metric |
|---|---:|---:|
| Scalar curvature | -36 | -9 |
| Ricci tensor squared | 144 | 9 |
| Riemann tensor squared | 216 | 27/2 |
| `R² - 4 Ric² + Riem²` | 936 | 117/2 |
| Lichnerowicz curvature term `R/4` | -9 | -9/4 |

The scalar result was checked at lambda=0, -1/2 and 1. The squared invariants were directly contracted at lambda=0; the parallel flat trace direction makes them lambda-independent. In dimension two the independent scalar result is -1, whereas the generator-normalized result is -4.

**Why existing checks missed it:** scripts 108, 515 and the series S06 curvature check reuse the generator curvature formula. Agreement across dimensions and signatures tests that formula, not its identification with M:974. The manuscript's own Killing-vector norm calculation at M:25956–25961 already exhibits the factor-four conversion.

**What follows:** choose one normalization and transport it consistently. It is possible to retain -36 by explicitly defining the physical metric to be one quarter of the currently printed metric. That is a convention repair, but every use of length, Laplacian eigenvalues, curvature shifts, Plancherel gaps, heat coefficients and dimensionful reduction must then use it. Do not mechanically multiply final physical predictions by four: consistently matched scale conventions can cancel. F:114 currently marks the incompatible -36 statement as a theorem.

## 2. Tangent-frame rotations are being used as fibre isometries

**Classification: explicit counterexamples to intermediate claims; missing geometric action. High priority.**

The metric on a tangent space has orthogonal group O(6,4). Its maximal compact Lie algebra has Pati–Salam type. This does not mean those rotations act as isometries of the curved fibre manifold.

There is a direct obstruction visible in the programme's own Ricci decomposition. The Ricci tensor has a one-dimensional kernel: the trace direction. An isometry must preserve this intrinsic distribution. The negative SO(4) factor of the tangent-frame compact group can rotate that direction into a traceless negative direction, and therefore need not preserve Ricci.

An exact witness at q=diag(1,-1,-1,-1), lambda=-1/2 is:

\[
h_0=q,\qquad
h_1=E_{01}+E_{10}+E_{02}+E_{20}.
\]

Both have DeWitt norm -4, but their Ricci contractions are respectively 0 and 4 in the printed normalization. They lie in the negative four-plane and can be related by an SO(4) rotation. Thus that frame rotation is not the differential of a fibre isometry fixing q. This obstruction is independent of the factor-four choice.

Two further conflations occur in the reduction arguments:

* **A stabilizer at one point is not the kernel of the global Killing-field action.** M:25931–25935 describes the map from gl(4) to Killing fields as having kernel o(3,1). That is the kernel of evaluation at eta. A spatial rotation has zero Killing vector at eta but a nonzero field elsewhere.
* **Homogeneity does not make each fixed Killing field's norm constant.** M:25727–25729 and M:26378–26381 use precisely that implication. Take X to be the unit rotation in the first two spatial coordinates and \(\xi_X(q)=X^Tq+qX\). Its DeWitt norm is 0 at diag(1,-1,-1,-1) and 1 at diag(1,-2,-1,-1). Both points belong to the same homogeneous Lorentzian fibre. These values were checked exactly.

The intended gravitational threshold calculation at M:26365–26387 also moves from `Tr(T_a)=0` for a matrix in a gauge representation to a statement about the trace of a tangent vector to the metric fibre. That requires an actual map from gauge generators to fibre vector fields. It is not supplied by tracelessness in an unrelated representation.

**A related decisive check:** M:22462 asserts

\[
SU(4)\times SU(2)_L\times SU(2)_R\subset SO(5,4).
\]

The left side has dimension 21; the maximal compact subgroup of SO(5,4) has dimension 10+6=16. No such compact Lie-algebra inclusion exists. The actual trace-free DeWitt signature earlier stated at M:1088–1090 is (6,3); replacing (5,4) by (6,3) does not repair it, since its maximal compact dimension is 15+3=18. Equivalently, fixing the removed negative trace line reduces the negative SO(4) factor to SO(3).

**Tractable repair:** explicitly distinguish a coefficient-bundle gauge action, a tangent-frame action and a fibre-isometry action. The independent physical gauge connection in AX-PHYS can support a conditional gauge theory, but it does not retroactively prove a Pati–Salam Killing action needed for the proposed O'Neill reduction. If the 5+9 theory retains the full ten-dimensional coefficient representation independently, say so and supply that bundle and its action; it is not the asserted nine-dimensional orthogonal inclusion. Recompute any threshold claimed to follow from constant Killing norms, or prove the relevant integrated identity using an actual action and regulator.

## 3. The strong-CP theorem needs reopening

**Classification: invalid implications in the printed proof. This does not establish a nonzero physical prediction. High priority.**

M:25358–25389 claims tree-level \(\bar\theta=0\). P:203 still lists this as a forward prediction. Three distinct points need repair.

### 3.1 Hermiticity does not select the determinant sign

For example, take real VEVs and

\[
Y_u=\operatorname{diag}(-1,2,3),\qquad
Y_d=\operatorname{diag}(4,5,6).
\]

Both matrices are Hermitian. Their physical singular masses are positive. But

\[
\det(Y_uY_d)=-720,\qquad
\arg\det(Y_uY_d)=\pi\pmod{2\pi}.
\]

At theta-gauge=0 this gives theta-bar=pi, contradicting the printed inference from Hermiticity and positive physical masses. An anomalous chiral redefinition making eigenvalues positive shifts the gauge theta angle and leaves theta-bar unchanged. Singular-value conventions cannot choose its branch.

The existing test silently strengthens the premise: `scripts/138_strong_cp_denote.py:222–227` constructs each Yukawa as `B @ B.conj().T`, enforcing positive definiteness. That verifies a sufficient extra assumption, not general Hermiticity. Positive determinant product in a fixed ultraviolet parity convention would suffice; positive definiteness of each matrix is stronger than necessary.

### 3.2 Internal fibre reflection is not automatically physical spacetime parity

M:25366–25369 transfers the determinant of a reflection in the internal negative four-plane to the spacetime epsilon tensor in `Tr(F wedge F)`. For an internal gauge automorphism over the identity of spacetime, preserving the invariant quadratic form,

\[
\operatorname{Tr}(\sigma(F)\wedge\sigma(F))=
\operatorname{Tr}(F\wedge F).
\]

A physical orientation-reversing parity, or a suitable antiunitary time-reversal implementation, requires an action on the base, fermions, bundle lifts, domains and quantum state. The algebraic L/R exchange alone does not provide this. Moreover, even a genuine parity symmetry of the exponentiated action gives the discrete possibility theta=0 or pi modulo 2pi; choosing the zero branch needs an additional argument.

The prediction ledger's row 11 also reports a failed parity gauge-coupling relation while saying strong CP survives because real gauge couplings are CP-even. Real unequal L/R couplings do not restore an L/R exchange symmetry. A consistent ultraviolet parity theory followed by spontaneous breaking and controlled matching may address this, but that history must be supplied before its Ward identities can be used.

### 3.3 A real eta invariant can give a complex phase

M:25379–25384 and Gate 641, section 10.3, infer CP-evenness and zero determinant-phase contribution from the reality of the eta ledger. But a fermion determinant phase can contain

\[
\exp(-i\pi\eta/2).
\]

Reality of eta does not make this exponential real or invariant under parity. For example eta=1 gives -i. Cancellation needs the weighted exponentiated eta invariant, its allowed shifts, spectral flow and symmetry action. Witten's *Fermion Path Integrals And Topological Phases* explicitly uses this phase, including the additional conditions needed for cancellation. [Primary source](https://arxiv.org/abs/1508.04715).

Gate 641's conclusion that this was merely a documentary omission is therefore too strong. Its source-presence checks cannot discharge the phase theorem. M:26395–26397 elsewhere correctly recognizes that eta can shift theta, reinforcing the need to reconcile these statements.

**Tractable successor:** prove a narrower theorem with explicit physical parity/antiunitary lift, a specified invariant vacuum and determinant-sign branch, a positive determinant product in that convention, and a vanishing weighted relative phase modulo the correct period. Then derive the radiative contribution in that completion. An estimate introduced as an upper bound must also remain a bound rather than becoming a definite forward value. The counterexample here disproves the stated implication; it does not demonstrate that every completion has theta-bar=pi, nor determine its neutron EDM.

## 4. Mellin moments and heat coefficients are normalized inconsistently

**Classification: verified convention error in the displayed formulas. High priority for numerical reuse.**

M:13355–13357 explicitly defines

\[
f_k=\int_0^\infty u^{k-1}f(u)\,du,
\qquad S=\operatorname{Tr}f(D_Y^2/\Lambda^2).
\]

For standard integrated heat coefficients

\[
\operatorname{Tr}e^{-tP}\sim\sum_n a_{2n}(P)t^{n-7},
\]

the positive-order spectral-action coefficients are

\[
\frac{f_{7-n}}{\Gamma(7-n)}\Lambda^{14-2n}a_{2n}(P),
\qquad n<7,
\]

subject to the usual analytic hypotheses. The denominator follows from the Mellin relation between the heat trace and the spectral zeta function. The original spectral-action paper gives that relation explicitly in equation (2.12). [Chamseddine–Connes](https://arxiv.org/pdf/hep-th/9606001).

M:13368 and M:13723–13727 instead multiply ordinary heat coefficients directly by f6 and f5, while retaining their usual local factors 1/6 and 1/360. This is not repaired by a single overall normalization.

An immediate check is f(u)=exp(-u). Its moments are Gamma(k). The spectral action is then exactly the heat trace at t=Lambda^-2, so every heat coefficient has weight one. The printed convention would weight the a0, a2 and a4 slots by 720, 120 and 24 respectively.

In particular,

\[
\frac{f_6/\Gamma(6)}{f_5/\Gamma(5)}
=\frac15\frac{f_6}{f_5}.
\]

One can consistently define normalized moments instead, but the Plancherel formula at M:11279–11281 explicitly includes Gamma(k), so the two uses must be reconciled. The hypothetical scalaron formula at M:13352 would acquire a factor 1/5 from this conversion alone under its other displayed conventions. The manuscript has already withdrawn that scalaron as a physical prediction because its stated dynamical R² coefficient vanishes; this normalization finding does not reinstate it.

There is also a remaining sign inconsistency nearby: M:25722 derives the spinor a2 integrand as -R/12, whereas M:25703–25711 displays +C R with C positive as defined. The earlier scalar-versus-spinor caveat at M:25675 recognizes the required -1/2 conversion, but the equation has not been fully reconciled with its proof. A declared Lorentzian continuation must be written into the equality if it changes what is being compared.

**Tractable repair:** maintain a single convention table for P, E, ordinary versus weighted trace, integrated heat coefficients, Mellin moments, normalized moments and continuation factors. Derive each consumer from that table, using the exponential-cutoff identity as a simple regression test.

## 5. Divergent higher moments do not prove an exact three-term action

**Classification: invalid inference; singular-cutoff definition also unresolved.**

M:13718–13759 claims that because the chosen moments converge only for k>9/2, the spectral action is an exact three-term expansion. The divergence of coefficients in a proposed expansion does not imply that those terms are absent. It signals that the termwise expansion or its interchange with the spectral integral is not justified. A finite-part prescription, additional nonlocal terms, a different asymptotic expansion or a different admissible cutoff may be necessary.

This is not just old language already withdrawn everywhere: `topics/GRAVITY_RENORM_AVENUES_v94.md:15` repeats that divergent moments imply structural absence.

The proposed scalar-spherical profile has a second problem. M:13455–13461 defines

\[
f(u)=p_{u/\Lambda^2}(e)/p_0(e).
\]

For the positive nine-dimensional heat kernel, p_t(e) grows as a positive multiple of t^-9/2 as t approaches zero. Thus p0(e) is infinite, not a finite normalizing constant. An unnormalized profile proportional to p_u(e) can yield finite ratios of high Mellin moments, but it is singular at u=0 and is not the normalized cutoff displayed. Regularizing p0 and taking a limit does not by itself produce the claimed nontrivial normalized function.

A model calculation makes the missing structure visible. For the analogous singular profile f(u)=u^-9/2 exp(-u), its Mellin transform is Gamma(s-9/2). On a suitable positive elliptic compact benchmark, Mellin inversion introduces a pole at s=9/2 as well as the ordinary heat poles. Its contribution can be proportional to Lambda^9 zeta_P(9/2), a global spectral term between the Lambda^10 and Lambda^8 local orders. This example illustrates why divergent higher local moments cannot be interpreted as an exact truncation; it is not asserted to be the completed metric-bundle action.

The manuscript's later full-carrier caveat at M:11266–11271 is useful: the four-channel moments are only minimal-principal diagnostics, and the complete carrier loses the uniform gap. But M:13424–13433 still presents their ratio as the physical cutoff freedom being determined. Those claims should be reconciled.

**Tractable successor:** first define an admissible profile and trace on a positive, gapped, compact benchmark. State separately whether a profile is an extra prescription or is derived from an operator. Prove the asymptotic expansion, including the remainder and any singular-profile terms. Only then transfer it to a selected relative/noncompact setting. Accurate Plancherel quadrature by itself does not establish that transfer.

## 6. Homogeneity is being asked to protect more than it proves

**Classification: missing hypotheses for physical protection; explicit overstatement about frame changes.**

M:22313–22337 correctly observes that the scalar curvature of a fixed homogeneous fibre is constant. It then concludes that the entire coset potential vanishes and that any Higgs potential must be radiative. M:22379–22396 similarly concludes xi=0, with an all-loop trace-sector claim from passing to Einstein frame.

Three different operations must be distinguished:

1. Moving a point on a fixed homogeneous target.
2. Varying the fibre metric, scale, compactification, regulator, boundary conditions or reduction projector.
3. Varying an independent physical scalar/Higgs field in AX-PHYS or the successor Card.

Transitivity controls invariant functions in the first problem. It does not make the regulated action independent of the fields in the other two. A chosen compact subgroup, connection, cap or boundary can break the relevant transitive symmetry. One must also justify which scalar variable is being identified with the homogeneous coordinate. The recent Wilson Higgs has its own gauge protection and domain data; these are not automatically inherited from the constancy of R_F.

Likewise, rewriting F(sigma)R in Einstein frame moves its effects into scalar kinetic terms, potential and matter couplings. It is a field redefinition, not an all-loop theorem that the physical interaction is absent. The claim at M:22395–22396 should not be used as a radiative protection argument.

The current canonical scalar ledger already makes substantial progress in admitting this distinction: S55 records the missing common scalar action; S60–S61 show the elementary portal sensitivity and why ordinary internal symmetries do not forbid the norm portal; S70 leaves the neutral activation mass sign free. Those findings should control the earlier broad protection claims.

**Tractable successor:** name one scalar and derive its complete reduced action with its measure, domain and symmetry transformations. Establish the relevant Ward identity for that action and verify that the regulator and matching preserve it. For the Wilson branch, finish the gauge-consistent coupled potential and residue calculation identified in the earlier review. For the elementary branch, retain the existing naturalness obstruction.

## 7. Equivalent characterizations are sometimes counted as removed inputs

**Classification: logical scope/selection issue, not a refutation of the finite-dimensional classifications.**

The newer `spectral_algebra_paper/y14_cartan_spin_finite_algebra.tex` is explicit enough to expose the remaining premises, but its abstract and summary compress them too far.

* Lines 147–150 require a KO-six-compatible real structure and characterize it by the negative DeWitt ray. An equivalence does not remove the requirement to select either side.
* Lines 157–163 replace a minimality clause by carrier nondegeneracy. Lines 172–180 correctly retain the restricted representation category and nondegeneracy axiom. Their reformulation should not then be counted as an input disappearing.
* Lines 164–167 explicitly instruct us to maximize the first-order equalizer dimension. Proving which lines maximize it derives the optimizer conditional on that principle. It does not derive the physical maximization principle itself.
* Lines 73–74 and 152–156 call a contractible space of Cartan choices gauge fixing. Conjugation-covariance can justify an algebraic equivalence of the finite data, as the paper subsequently defines. Contractibility alone does not make an observer choice physically unobservable in an action or quantum state. F:S0-KREIN correctly retains that distinction.
* The abstract at lines 90–94 and the later dressing theorem explicitly show no unitary intertwiner between the initial Cartan carrier and the standard one-family KO-six module. Requiring nonzero Yukawas can select a module within a declared class, but it supplies a physical selection condition. The resulting physical module has not been obtained by a harmless basis change of the original carrier.

Therefore the abstract's “conditional only on a nonzero Majorana coefficient” at lines 82–85 understates the full dependency chain when read as a reconstruction from the metric data alone. The classification may be sound under D1–D6; the conclusion needs those premises attached.

**Tractable successor:** write a dependency statement that distinguishes mathematical equivalences, algebraic conventions, category restrictions and physical selection principles. Then either accept a principle as a model input or derive it from a specified variational/operator problem. The dynamic selection of a decomposable/rank-one vacuum is especially consequential because the scalar audits already find rank-two or zero minima in some earlier actions.

## 8. What is already known, and what this review does not claim

The following are existing programme limitations, not new discoveries here:

* AX-PHYS and AX-SA supply the physical bundle, connection, propagating fields, operator/domain and analytic prescription. The metric bundle alone does not generate them.
* The positive Hilbert majorant is not Lorentz-natural, and a general absolute Lorentzian spectral trace is not available.
* A net index does not establish the exact kernel or absence of vectorlike pairs. Family primitivity and the full T-star factorization are separate assumptions in F:GEN3-COV and GEN3-FAC.
* The induced vertical-frame bundle is a restricted topological sector. The September `GATE761B_INDUCED_BUNDLE_CATEGORY_AND_WILSON_CLOSURE_AUDIT.md` already gives the mapping-torus obstruction to identifying it with the whole physical gauge category.
* The K3/ALE cap is auxiliary; the activation, scale and physical mode maps remain additional problems. F:S74 expressly records this.
* The current uncoupled Wilson core minimizes at the unbroken point, while viability of the full coupled model remains a separate question. The September successor calculations are conditional models, not a replacement derivation of the whole framework.
* The gauge-unification and lepton-ratio negative results should remain negative under their stated prescriptions. None of this review's normalization findings automatically rescues them. Flavour fits/calibrations do not acquire predictive surplus because a compatible factorization exists.

The earlier `PROGRAMME_TRACTABILITY_REVIEW_2026-09-07.md` documents additional numerical issues: sampled maxima promoted to uniform UV bounds; sampled large-W hypotheses; the corrected gauge action and unconverged residue calculation; partial NLO mass extraction; and the remaining determinant-line phase. They should be addressed alongside, rather than substituted for, the foundational issues above.

## 9. Why the audit machinery missed these issues

The repeated pattern is verification after an unjustified identification:

| Check performed | Identification left untested |
|---|---|
| Recompute a double-commutator curvature | Generator metric versus actual metric-variation metric |
| Check positive-definite Hermitian random matrices | General Hermitian Yukawas versus a positive determinant branch |
| Find a real eta statement in a source | Real eta value versus a trivial exponentiated phase |
| Compute inverse spectral moments accurately | Those moments versus correctly normalized coefficients of the physical action |
| Show a maximal-dimensional equalizer is unique | Mathematical optimum versus physically selected configuration |
| Verify finite samples at high precision | Sampled behavior versus continuous/unbounded-domain bounds |

Some gates openly distinguish computed checks from sourced assertions; that distinction should be maintained throughout. A sourced theorem cannot become independently verified merely because a script finds its wording. Multiple scripts sharing the same formula are valuable consistency checks but are not independent tests of that formula's identification with the physical object.

The practical improvement is a small set of checks across definitions: actual tangent coordinates to homogeneous generators; heat trace to Mellin coefficients; general Hermitian matrices to phase-invariant masses; internal parity to its action on spacetime and domains; and geometric spin carrier to physical coefficient module.

## 10. Recommended order of work

| Order | Bounded task | Completion criterion |
|---:|---|---|
| 1 | Normalize the fibre geometry consistently | A single metric convention reproduces direct coordinate curvature, Killing-vector norms and every retained curvature-dependent formula. |
| 2 | Rebuild the strong-CP statement | A theorem with explicit symmetry lift, determinant branch, vacuum and exponentiated-phase hypotheses; the counterexample is excluded by an identified premise. |
| 3 | Separate frame, fibre-isometry and coefficient gauge actions | Explicit bundle maps/action laws; remove the impossible nine-dimensional compact inclusion and unsupported Killing-norm universality. |
| 4 | Repair spectral-action conventions and profile | Exponential-cutoff check, admissible normalization, justified expansion and remainder; no inference from divergence to absence. |
| 5 | Consolidate physical scalar protection | One scalar action and symmetry identity, including the domain/regulator and threshold effects. |
| 6 | Complete the current Wilson-Higgs model test | Full coupled potential, continuous bounds, pole/residue control and robust open parameter region under a frozen Card. |
| 7 | Rewrite the input/dependency summary | Every selection principle and module change remains visible in downstream claims. |

The first four tasks are tractable, specific and capable of changing the programme's assessment. Further precision phenomenology should follow their resolution. The algebraic branching and conditional operator calculations remain useful material for a more narrowly and consistently stated research programme.

## Reproducibility and limits

New files accompanying this report:

* `audits/WHOLE_CONSTRUCTION_REVIEW_CHECKS_REGISTRATION_2026-09-07.md`
* `audits/WHOLE_CONSTRUCTION_REVIEW_CHECKS_2026-09-07.py`
* `audits/WHOLE_CONSTRUCTION_REVIEW_CHECKS_2026-09-07.json`

The checks use NumPy object arrays and standard-library rational arithmetic. All registered coordinate/Koszul/Ricci identities passed; both extra isometry counterexamples passed. No tolerances or fitted constants were used. The initial missing-SymPy import and the subsequent exact-arithmetic implementation change are disclosed in the registration. The exponential-profile and determinant-sign checks are elementary identities, not numerical evidence for the physical theory.

The report's group-dimension, symmetry and Mellin arguments are analytic review findings; they were not added to the existing programme's PASS counts. Long numerical certificates, all lattice classifications and every manuscript theorem have not been independently rerun. Line references identify the concrete claims challenged, and already recorded limitations are separated from the new findings.
