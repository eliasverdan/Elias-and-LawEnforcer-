# Independent matching review by the action-selection workstream

Date: 2026-09-08. Reviewer: independent action-selection workstream, reviewing the coordinating workstream's matching derivation and implementation. This does not count as independent review of the reviewer's own selection theorem. No canon/monolith or frozen benchmark edits were made.

**Outcome: PASS in the stated conditional synthetic scope.** No material error was found in the inverse Jacobian, parity family, omitted-tail bound, probe normalization or quartic sensitivity. The derivation establishes conditional identifiability and underdetermination inside selected S2. It does not identify an observed radion or provide a quantum correction bound.

## Files and evidence

Reviewed [matching note](RESEARCH_MATCHING_2026-09-08.md), [workbench](../benchmarks/classical_reference/matching_workbench.py), [registration](../benchmarks/classical_reference/matching_registration_2026-09-08.json), [reported result](../benchmarks/classical_reference/matching_result_2026-09-08.json), and the inherited directed arithmetic in [radion_messenger.py](../benchmarks/classical_reference/radion_messenger.py). The exact normalization and boundary rows were compared with [the written full-tower proof](FOUNDATION_REFERENCE_BENCHMARK_2026-09-08.md) and [current S2 specification](../canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md).

Independently reran the workbench using a separate output, [RESEARCH_MATCHING_REVIEW_RERUN_2026-09-08.json](RESEARCH_MATCHING_REVIEW_RERUN_2026-09-08.json). All 11 executable controls passed, reproducing the reported intervals. This rerun uses the same kernel; independence is in the mathematical/implementation review, not an assertion of an independent numerical algorithm. The written checks below supply the relevant mathematical scrutiny.

## 1. Exact inverse and Jacobian

Write q=J², p=mr², B=1/Z-1. The reconstructed variables are q=B/K and p=s(1+qH). Since K=H+sH', differentiation gives

q_Z=-1/(Z²K), q_s=-qK'/K,
p_s=1+qK+sHq_s=1/Z+sHq_s, p_Z=sHq_Z.

Thus det d(p,q)/d(s,Z)=q_Z/Z=-1/(Z³K), as claimed. The signs of ds/dp=Z and ds/dq=-ZsH follow independently from the implicit secular equation and D'/A=-1-qK. The image condition mr²<m² rearranges to the displayed strict lower bound for Z, with 0<s<m² and 0<Z<1. Positivity of the constant messenger overlap and strict monotonicity of D below m² make the reconstructed root the light root. The theorem does not identify m, M, L0 or an uncalibrated source coupling.

## 2. Mode coefficients, domain and omitted tail

At L0=1, projecting the sourced messenger onto normalized Neumann cosine modes gives
w_n = sqrt(2)[J0 e_n(0)+J1 e_n(1)] [(n pi)²-m²]/[m²+(n pi)²]².
For J0=J1=J, the squared coefficient per J² is 8(t-a)²/(t+a)^4 at n=0 and 16(t-a)²/(t+a)^4 for positive even n, where t=(n pi)², a=m². The odd sequence per Jminus² has the same factor 16. These match the implementation. The constant mode is retained; dark odd modes in the equal-source model have not been removed from the physical tower.

For n>0, (t-a)²<= (t+a)² and t+a>=t imply h_n²<=16/(pi^4 n^4). Hence summing all omitted indices, which safely overestimates either parity, gives 16/(3 pi^4 N^3). Below threshold, nu/(nu-s) decreases in nu for s>0; bounding it at the smallest possible omitted nu and at the calibration upper endpoint is safe. For s<=0 the ratio is at most one. The K multiplier is the square of this bound. Every omitted summand is positive, so adding [0,tail_upper] encloses both kernels.

Interval operations in the imported implementation use directed floor/ceiling contexts; square roots expand correctly rounded Decimal square roots by adjacent representable values. The pi enclosure comes from rational alternating-series bounds. Correlations between the old calibration intervals are deliberately discarded, making the inverse intervals larger rather than too small. No finite cutoff is represented as the exact tower.

The Neumann row is imposed on z=q-beta w, not q. The implementation uses the cosine representation of the shifted form problem and does not falsely apply the Neumann operator to the nonsatisfying profile derivative w. This retains the primitive sourced boundary row through each declared parameter choice.

## 3. Unequal-source family and holdout

With Jplus=(J0+J1)/2 and Jminus=(J0-J1)/2, parity makes all cross terms vanish in the quadratic scalar response. Setting Jminus²=r Jplus² yields K_total=Jplus²(Kplus+r Kminus), and similarly for H. The supplied formulas therefore preserve exactly the same pole and norm. Positivity of both sources follows from r<1; the sign of Jminus gives a separate source-exchange ambiguity of this block only. The full graph need not have an endpoint-exchange symmetry.

At r=0.81 the interval for G(-1) lies strictly below the equal-source interval by about 7.55e-4, vastly greater than the directed tail/calibration interval widths. This proves separation of the displayed candidates by a third ideal response. It does not prove global injectivity after adding that response, a qualification already stated in the note.

At each parameter point the source-energy three-jet subtraction changes according to the same expressly declared S2 matching rule. This is ordinary matching within an action family, not a momentum-dependent counterterm retuning. The frozen reference benchmark is unchanged.

## 4. Source normalization and quartic response

For the defined canonical source sigma=sqrt(A) beta, G_sigma,sigma=A/D=1/[mr²-s(1+J²H)]. Its Euclidean continuation gives precisely the workbench denominator. A physical measurement requires the separately calibrated coupling of such a probe. The note explicitly retains that independent premise and does not claim that an unknown residue is directly an observed mixing angle.

The positive spectral weight is Z=A/N in the denominator convention 1/(s_i-s); the complex-analysis residue has the opposite sign. With beta=phi_i/sqrt(N_i), the first nonzero jet of U_B=t beta^4/(1+beta)^4 is 24t. Therefore the fourth-order normalized vertex sensitivity is 24/N_i²=24Z_i²/A². Lower jets, cubic exchange vertices and propagators do not depend on t at this reference, so the connected tree difference is a pure contact insertion. This remains a vertex/response statement; an asymptotic S matrix on compact T3 with gravity has not been constructed.

The light sensitivity interval [5.54863627774314,5.54863627803529] is dimensionally correct for differentiation with respect to t L0^4. The entire quadratic spectrum is insensitive to t, establishing a missing datum already in S2 without adding a new field or operator.

## Acceptance limits and review communication

The external experimental layer is intentionally empty: calibration and holdouts are synthetic. The 11 controls are finite verification of the implementation, not proofs of all PDE or quantum claims. The low-sector stationary calculation retains integrated Einstein stress, the messenger profile and its source terms; it does not impose unvaried five-dimensional Einstein equations.

During coordination, the reviewer explicitly requested retaining the distinction between a normalized tree vertex and a compact-space scattering matrix; the delivered matching note does so. The selection note independently supplies the same quartic witness and an explicit smooth negative-bump potential counterexample away from the reference, with its gravitational/global limitations stated. Independent review of the selection note itself is assigned to another workstream.
