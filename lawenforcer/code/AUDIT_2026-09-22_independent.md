# Independent audit of the spectral route (22 September 2026)

Scope: the three notes of 2026-09-21 (`CORRELATED_FLUCTUATIONS`, `VACUUM_PRIORITIES`, `TWISTED_EXTENSION`), their scripts, the research handoff, and the primary sources they cite. New computations are frozen in `RESULTS_2026-09-22_independent_audit.md` (Stages A, B, C) with scripts `audit_exact_cutoff.py`, `audit_kinetic_sign_momentum.py`, `audit_shape_running.py`. Candidate mechanisms are in `CANDIDATES_2026-09-22.md`; the plain-language return is `SUMMARY_2026-09-22_return.md`. Nothing canonical was changed; no manuscript file was edited.

## 1. Assumption and dependency map

| Layer | Content | Status in this audit |
|---|---|---|
| L0: from the metric fibre | `V = Sym^2(T*X)`, DeWitt inertia (6,4) for lambda < -1/4, observer polarisation into 6+4, compact block algebra su(4)+su(2)+su(2), Clifford data | Not re-derived here; classified by the promotion memos as proved with stated scalings. UNREVIEWED in this pass. |
| L1: after choosing an observer, representation and seed | Real algebra `M4(C)+H_L+H_R`; Chamseddine-Connes bimodule (input); framed-observer complex structure and neutral pure-spinor line giving the SM stabiliser; seed `D_F` form; the correlated fluctuation image | Image CONFIRMED by an independent derivation (section 2, item 1). The choice of the neutrino line by the framed observer is a convention-level input, as the manuscript inventory already states. |
| L2: axioms and framework inputs | Almost-commutative product, unimodularity, KO-dimension, family number, Yukawa values, cutoff density `f`, Euclidean signature, `Tr f(D^2/Lambda^2)` as the bosonic principle | Unchanged. One consequence of `Tr f(D^2)` was not drawn before: its exact flat homogeneous form is monotone in `D_F` (Stage A). |
| L3: dynamical prescriptions added on top | (a) tree-level minimisation of the a_2/a_4 polynomial as "vacuum selection"; (b) the 80-field EFT potential and its scales; (c) the twisted action `Tr f(D^dagger D)` on the Hermitian slice; (d) one-loop prescriptions | (a) is the decisive error of interpretation found here; (b) is an admitted input; (c) is one admissible choice among unsettled ones; (d) is where the viable candidate lives. |

The geometric core (L0-L1) and the dynamical verdicts (L3) have different evidential status, as the handoff says. The audit's main result is that the negative dynamical verdicts rest on L3(a), which is not a valid use of the spectral action.

## 2. Findings

| # | Claim (source) | Verdict | Basis |
|---|---|---|---|
| 1 | Exact 20-coordinate image `H_(Ia,Jb) = X_(Ja) X_(Ib)` for the quaternionic/Segre seed (`CORRELATED_FLUCTUATIONS` section 1) | CONFIRMED | Independent derivation: with `D_P = sum a_i hat(a_j) D hat(b_j) b_i`, the Majorana block is `sum_ij (mbar_j e4 e4^T n_i) x (q_Ri e0 e0^T pbar_Rj)`, and tensor selfadjointness identifies the two factors, giving the crossed rank-one form. CCvS (1304.8050) describe the same composite case and defer its quantum stability. |
| 2 | Traces, kinetic metric, Hessian at the rank-one point (`-7c_2/4 x4, -2c_2 x6, 0 x9, 4c_2 x1`) | CONFIRMED as algebra | Re-derived by hand from `V = c_4(32u^2+8uz^2+2p_2^2)-c_2(32u+2z^2)` and `K`. |
| 3 | "Strict spectral vacuum: global minimum at X = 0 with SU(4) x SU(2)_diag" (B1) and "rank-one saddle" (B2) | CORRECTED (overclaimed as physics) | Stage A: the truncated polynomial's stationary values sit at `D_F^2 = (f_2/f_0) Lambda^2`, at the cutoff, where the a_4 truncation is invalid; the exact density `sum_i F(lambda_i/Lambda^2)` is strictly decreasing along every ray. The sum-of-squares certificate is correct algebra about a polynomial that is not the potential there. Neither the truncated nor the exact tree action selects any vacuum. |
| 4 | General-seed 40-coordinate image (Prop. 1) and family-independent obstruction (Prop. 2) (`VACUUM_PRIORITIES` sections 1-2) | Image: CONFIRMED in structure (not re-run). Obstruction: CONFIRMED as algebra, CORRECTED in scope | Same truncation issue as item 3. The `-2c_2` shape mass is the single-trace quartic's preference for spread condensates, which here break colour and charge (`X -> X + eps e_i e_1^T`). It is a vacuum-alignment question decided by the quartic couplings at the condensate scale, not at Lambda. |
| 5 | Exact positive-cutoff shape theorem (section 4.1) | CONFIRMED; scope CORRECTED | Stage A5 re-derives `V'(0) = -4z sum_j lambda_j int_0^(lambda_j z^2) f`. But the exact action also has no finite `z`: the theorem cannot serve as a vacuum no-go, and the sentence "adding heat-kernel terms is not an escape" is beside the point; running is required. |
| 6 | Dilaton alone, rank-one restriction alone, universal rescaling: FAIL (section 4) | CONFIRMED within the truncation; moot after item 3 | No re-run. |
| 7 | Twist on the unchanged representation is unbounded; full-grading twist bounded; diagonal PS first-order obstruction (section 3) | UNREVIEWED | Symbol argument read and plausible; not re-run. |
| 8 | Twisted extension: section of the perturbation map, `omega = i gamma S`, `E = 3S^2 - P^2 - gamma_5{S,P} + i gamma gamma_5 dP`, a_4 traces (`TWISTED_EXTENSION` sections 2-3) | CONFIRMED | Hand re-derivation of `omega`, `E`, `Omega`; Stage B momentum-space Dyson computation gives P-type `+1`, S-type `-1` per `eps^2 k^2/(16 pi^2)` and the a_2 mass terms `-2`, `+6`, all matching. |
| 9 | P1: "physical kinetic test FAIL" for the extension | CONFIRMED within the tested Hermitian slice and `Tr f(D^dagger D)`; UNRESOLVED as a verdict on the extension | Stage B3: anti-Hermitian `S` gives `+1` and an ordinary symmetry-breaking mass term under the same action. The sign is a property of the reality pairing. The survey (2301.08346, sections 3-4) states the twisted bosonic action "has not been stabilised" and that twisted fluctuations are rho-selfadjoint with respect to `<psi, R phi>`, `R` a single gamma matrix, an indefinite form. The constructed semigroup family yields Hermitian `S` automatically because `D_M(X)` is Hermitian, so the anti-Hermitian sector needs a different tensor pairing; none was supplied by either side. |
| 10 | P2: no stable neutral twisted vacuum | CORRECTED (same as item 3) | Tree-level a_4 minimisation at the cutoff. |
| 11 | Gauge-orthogonality of the relative shape modes (528 pairings) | CONFIRMED by reading | Structural argument sound; not re-run. |
| 12 | "Closure failure": gauge loops generate `x^6 y^2` outside the two spectral coefficients (`CORRELATED_FLUCTUATIONS` section 4) | CONFIRMED and RE-INTERPRETED | Loops generate the restricted shape invariants; Stage C computes their coefficients and signs (gauge `-264 g^4`, fermion `+512 g^4 rho`, scalar `-336 lambda^2`). This is the mechanism, not a failure. |
| 13 | "The 80-field EFT is a different theory from the geometric branch" | PARTIALLY CORRECTED | At tree level, yes. At the quantum level the composite cone is not protected by any symmetry (CCvS explicitly deferred this), so the linear `Sym^2(C^8)` field is the natural arena for loops with the spectral data as boundary conditions. The 20-coordinate result fixes the tree seed configuration, not the quantum field content. The 80-field potential terms remain inputs. |
| 14 | 80-field vacuum theorem, `2.75e18` ratio, `f_D = 260` | UNREVIEWED | Different theory; not re-run. |
| 15 | Fermionic prescription, Grassmann statistics, Wick/Krein, observer-variation consistency (Stage 1 items 4-5) | UNREVIEWED in this pass | Budget went to the decisive dynamical steps. |

## 3. Errors and their consequences

E1 (interpretation, decisive). Tree-level minimisation of the a_2/a_4 polynomial was used as vacuum selection at field values `D_F^2 ~ (f_2/f_0) Lambda^2`. Stage A shows no cutoff function supports a finite tree vacuum. Consequence: every "vacuum FAIL" of 2026-09-21 (B1, B2, general-seed A2, twisted P2) downgrades to "not decided". The research decision of `VACUUM_PRIORITIES` section 5, route (ii), becomes the main line, and it is not a fallback: it is the standard use of the spectral action (boundary conditions at Lambda, running below), as in CCvS 2015.

E2 (scope). The exact-cutoff shape theorem is correct but was framed as showing that more heat-kernel terms cannot help. The right statement is that no static tree potential exists; the shape is decided by running couplings, and Stage C finds that they run in the stabilising direction.

E3 (framing). P1 is a fact about the Hermitian slice of one admissible action; the physical sector of the twisted extension is unresolved in the literature itself.

Script defects in this audit: three, all in my own scripts, all repaired with the failed logs and sources retained (`results/audit_*_run1_*`, `..._run2_*`). No physical number changed by a repair.

## 4. Proposed manuscript change list (not applied)

1. `sec3b_correlated.tex`, `sec8_status.tex`: replace "the strict trace potential selects X = 0 / fails to stabilise the desired vacuum" with "the a_2/a_4 truncation has no valid stationary point below the cutoff and the exact homogeneous action is monotone; vacuum selection is a renormalisation-group question with spectral boundary data".
2. Add the derived boundary relations for this representation: `g_4 = g_L = g_R`, `g^2 = pi^2/(2 f_0)` (C = 12 for three families), `lambda = 8 g^2 rho`, Majorana loop weight `64 g^4 rho`, `rho = b/a^2`.
3. Twist section: state P1 as "confirmed within the Hermitian slice; physical sector open", cite the survey's statement that the twisted bosonic action is unsettled.
4. Quantum section: replace the "closure failure" narrative by "one-loop generation of the restricted shape invariants with computed signs", and record the leading-log result and its caveats from `CANDIDATES_2026-09-22.md`.
5. Keep the composite image as a tree-level statement; say explicitly that the quantum field space is the linear symmetric field unless a protecting symmetry is exhibited.

## 5. Stage D update (later on 22 September 2026)

The candidate selected in Stage C was run through the coupled one-loop flow (`RESULTS_2026-09-22_coupled_running.md`).
It fails: eta/alpha moves away from rank-one preference and the linear-H potential becomes unbounded along the
maximally spread decuplet after 2.25 e-folds, inside nominal one-loop control. Consequences for the table above:
item 12 stands (loops generate the shape invariants with the computed signs), the hypothesis of item 13 (linear
quantum field space) is now the decisive open assumption, and the Stage C sign result is correct but not
sufficient. The error of interpretation E1 (tree-level vacua at the cutoff) is unaffected. New finding E4: the
spectral single-trace quartic has near-flat maximally spread directions whose one-loop running is negative; any
linear extension of the composite field inherits this instability unless the constraint is protected or the
boundary values change.

## 6. Stage F update (later on 22 September 2026)

The RG-improved flow of the constrained cone model (`RESULTS_2026-09-22_cone_rg_flow.md`) also fails to select
the Standard-Model-preserving shape: no crossing at any scale for any boundary value or variant, while it is far
more stable than the linear field (spread quartic to zero at Lambda/mu of order 700 rather than 10). This resolves
the open assumption of item 13: the field-space choice decides stability but not the shape. New finding E5: the
obstruction is the spectral boundary data (single-trace quartic with eta = -4 alpha, vector-loop shape structure),
not the field space or the truncation order. Numerical note for future work: a one-loop leading-log flow of a
potential as a function is anti-diffusive towards the infrared and must be represented by a low-order projection,
not by collocation.

## 7. Stage G update (later on 22 September 2026)

The Krein sector of the twisted extension (`RESULTS_2026-09-22_krein_sector.md`) exists as a twisted fluctuation
family and is kinetically healthy, which upgrades item 9 of the table: P1 is a statement about the Hermitian
pairing only, and the physical sector question is now answered for the vacuum problem in the negative direction,
because the Krein sector has the same tree shape coefficient. New finding E6 (structural): the a_4 coefficient of
any Laplace-type D^dagger D is a single trace over the finite space, so eta(Lambda) = -4 alpha(Lambda) for the
composite in every reality sector, pairing or twist. The obstruction identified in E5 is therefore not removable
within the spectral action principle.

## 8. Stage H update (later on 22 September 2026)

The two cheap checks proposed after Stage G were run: the a_6 Clifford-curvature splitting of the composite is
identically zero (C_R proportional to the identity; `RESULTS_2026-09-22_a6_curvature_splitting.md`), and the
charged-graviton argument admits no composite-only loophole because a Clifford-compatible gauge action on the fibre
spinor bundle is induced from spin(6,4) and acts on V. New finding E7: the fibre geometry communicates with the
finite space through the Lorentz holonomy only, so no derivable geometric coupling is shape-sensitive. Item 9 of the
findings table and E5-E6 stand; the list of routes inside the construction is exhausted.

## Erratum (30 October 2026, spectral-action audit; not part of the original record)

Source: `notes/spectral_action_audit_2026-10-30/NOTE.md` §3 (finding F-1), confirmed by a verifier.
No verdict, label or grade changes. Appended below everything else; the bytes above are unchanged.

- **"Strictly decreasing" (F-1).** Item 3's "the exact density ... is strictly decreasing along every ray" (l.22)
  holds for f ≥ 0 while some nonzero eigenvalue of t²D_F²/Λ² lies below the upper end of f's support. A compactly
  supported cutoff leaves the density constant beyond that, and a sign-changing f allows stationary points below the
  cutoff. Every use in the record is for f ≥ 0; the corrected statement is the restatement's `prop:notree`.
