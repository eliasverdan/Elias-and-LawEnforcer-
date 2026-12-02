# Stable portal vacuum and full-field Pati–Salam one-loop tests — 2026-09-21

This is a new effective-theory construction. It does not change the previous failure of the strict spectral potential. Work remains in this workplan; no promotion or prediction is claimed.

## Frozen stage A: vacuum and threshold

Fields and kinetic terms are exactly phi in (1,2,2), H=Delta+S in (10,1,3)+(6,1,1), with Tr|Dphi|^2+Tr|DH|^2, 80 real scalar coordinates. Let p=Tr(phi†phi), t=Tr(HH†), q=Tr[(HH†)^2], R=tr_colour(HH†). Test

V = a(p-f0^2)^2 + b(t-w0^2)^2 + 2c(p-f0^2)(t-w0^2) + k(t^2-q) + eta ||S||^2 + d[tp-Tr(phi†phi R)].

A1 expected PASS: for a,b,k,eta,d>0 and ab>c^2, prove nonnegativity and classify its zero set as one gauge orbit, represented by phi=diag(f0,0), H=w0 e6 e6^T. Compute its exact Hessian rank 68, gauge rank 12, and Hessian times gauge orbit zero. At (f0,w0,a,b,c,k,eta,d)=(1,3,1,2,1/2,1,1,1), require canonical inertia (68 positive,12 gauge zero,0 negative). Verify at least 8 independent directional polynomial derivatives exactly. A numerical certificate alone does not prove the stated global classification.

A2 expected PASS: under h=sqrt(2) phi00, s=sqrt(2) H66, verify lambda_h=a, lambda_s=b, lambda_hs=c, lambda_SM=a-c^2/b and a heavy orthogonal-doublet mass squared d w0^2 at leading order. Portal remains nonzero as f0/w0 tends to zero. State which terms and parameters depart from the strict spectral potential and which fermion masses vanish in this rank-one bidoublet limit.

## Frozen stage B: complete one-loop system in a declared symmetry sector

Use the entire PS scalar spectrum and three chiral families for gauge running. For a first tractable test impose perturbative independent phi/H phase symmetries and CP, with one nonzero family Yukawa: Dirac y, independent Majorana Delta and S couplings fD,fS. The other two families remain gauge charged. This omits realistic flavour and the second bidoublet Yukawa; no full phenomenological viability claim is possible. These symmetries forbid left-Majorana couplings. Verify their allowed coupling space rather than assume a small potential is closed.

B1 expected PASS: construct the complete CP-real phase-neutral quartic basis (expected 16 real couplings: 11 H,2 phi,3 mixed), using irreducible pair projectors and the two allowed real intertwiners. Require full numerical basis rank and gauge invariance residual below 1e-9. Derive one-loop beta functions from the general real-scalar/two-component-fermion equations (Luo,Wang,Xiao hep-ph/0211440, including product groups), or an equivalently verified package. Require projection residuals below 1e-8 on an independent overdetermined field sample. Keep all generated allowed couplings. If the expected basis count or closure fails, preserve the failure, repair the construction transparently, and do not run an unclosed system.

B2 expected PASS: independently reproduce the SM one-loop gauge/top/quartic limits, a single real scalar with one Majorana Weyl fermion, and the O(N) scalar beta function, with convention residuals below 1e-9. Derive group traces and gauge coefficients from the actual representations. A successful scalar-only closure is not the full PS test.

B3 INFORMATIVE: evolve a stable matching-scale point upward with all these couplings; use tree PS gauge matching g3=g4, g2=gL, 1/gY^2=1/gR^2+2/(3g4^2). Fit or specify low-energy Higgs/top proxies transparently. If possible solve a simultaneous matching-scale/seesaw point. Report every instability, pole, tuning and fitted input. Compare independent ODE solvers and analytic gauge evolution. Report the scale range actually certified. A tree threshold with one-loop running is leading-log accuracy, not one-loop finite matching.

B4 INFORMATIVE: test preservation of the rank-one vacuum, portal and heavy-light ordering after quantum running and matching. At a minimum evaluate necessary quartic/vacuum diagnostics and full matching-scale Hessian, and compute nondegenerate mass ratios. Do not infer absolute stability from finitely sampled fields or a positive radial determinant. If realistic neutrino/flavour targets or finite threshold control fail, record that failure and its precise scope.

Primary references: https://arxiv.org/abs/hep-ph/0211440 ; https://arxiv.org/abs/1809.06797 ; https://arxiv.org/abs/1208.1030 ; https://arxiv.org/abs/2007.12700 . The computation and its actual limitations, not the desired outcome, determine the verdict.

(Results follow below; nothing above this line was edited after the run.)

Stage B first launch stopped at Python parsing: a missing closing parenthesis in the projection-residual calculation. No physics computation ran. The original source and log are preserved as ps_portal_beta_run1_source.py and ps_portal_beta_output.txt; the corrected run uses a new log. This is an implementation defect, not a failed physical criterion.

## Frozen stage C: concrete matching and hierarchy tests

Stage A passed its exact local tests; Stage B produced a closed 16-quartic system with independent residuals below 1e-8. Fix the next benchmark protocol before solving it.

Use MZ=91.1876 GeV, v=246.22 GeV, inverse alpha=127.951, sin^2 thetaW=.23121, alpha_s=.118. At mu=172.6 GeV set the Higgs running/tree proxy to125.2 GeV and infer y_top from the one-loop QCD pole proxy172.6 GeV. These are approximate fitted mass targets, not a precision on-shell analysis. Include leading Weinberg-operator evolution d log kappa/d log mu=(4 lambda_h-3g2^2+6yt^2)/(16pi^2), from Antusch et al hep-ph/0501272 D.33a and its lambda_source=4lambda_h convention; cross-check against Ibarra,Leister,Zhang arXiv:2411.08011 Eq23. This is the top-only flavour limit.

C1 INFORMATIVE: all heavy fields matched at mu=w0. Test w0=1e6 GeV and the w0 solving mnu(low)=.05 eV with fD=.8. Choose b=.2,c=.15,k=.1,d=.2,eta=.2w0^2; set a=lambda_SM(w0)+c^2/b. Report mixed determinant, global sufficient inequalities and neutrino mass. The high-scale case may fail even though a remains positive. Use full PS evolution above w0, not altered SM coefficients.

C2 INFORMATIVE: separated thresholds, real radial singlet mass Ms=1e4 GeV. At Ms set b=Ms^2/(4w0^2), c=sqrt(.08*b), a=lambda_SM(Ms)+.08. Evolve the complete SM+real-singlet quartics below PS, without a propagating heavy neutrino; match neutrino and other PS states at common mu=w0, retaining the known MN/w0=.8 mismatch as a limitation. Solve the same .05eV low-scale neutrino target. Set k=.1,d=.2,eta=.2w0^2 at PS. This deliberately tests a light singlet hierarchy and must not be called natural or spectral. Match all16 PS quartics to the candidate at w0 and evolve to1e16 GeV, or stop when any dimensionless coupling reaches4pi. Track sampled quartics, radial Schur complement, scalar spectra, gauge spread and generated couplings. Tiny b and c require logarithmic/rescaled EFT variables and exact rational candidate-basis coefficients; numerical cancellation must not substitute for the small input.

C3 PASS/FAIL (numerical): require independent DOP853/RK45 endpoints and analytic gauge solutions to agree to1e-7 for successful trajectories. Check the exact candidate decomposition on fresh fields and preserve numerical source errors transparently. Positive field samples are only a diagnostic, not a global stability proof.

C4 INFORMATIVE (quantum robustness): for the split benchmark compute the heavy-field Coleman-Weinberg potential in Landau gauge/MSbar with scalar/fermion constant3/2 and vector constant5/6. Remove the light Higgs, radial singlet and Goldstone modes. At fixed renormalized tree coefficients and mu=w0 calculate the radial curvature correction after subtracting the tadpole, delta m_s^2/w0^2 = (V1''(r)-V1'(r))/2 at H=r w0 e6e6^T. Repeat derivative steps to test convergence. Compare with4b and print the cancellation required if the correction is large. This is a scheme-dependent necessary robustness test, not complete finite matching or a pole mass. Do not treat a hierarchy failure as a universal no-go, or a tunable cancellation as an unexplained prediction.

(Results follow below; nothing above this line was edited after the run.)

## Frozen stage D: strengthen the portal and enforce the gauge boundary

C2 with threshold shift .08 did NOT retain a positive radial determinant at the PS matching scale. Its heavy-loop curvature was about3.26e18 times its tree radial mass squared. Preserve that result. Test whether increasing the freely fitted threshold shift cures the tree determinant, without assuming it cures the hierarchy.

D1 INFORMATIVE: at fixed Ms=1e4 GeV, fD=fS=.8,k=.1,d=.2,eta=.2w0^2 scan delta(Ms)=.10,.12,.15,.18,.20,.25. For each solve mnu(low)=.05eV with the same Weinberg evolution and preserve every trial. Select the first point with a positive radial Schur complement at PS and all dimensionless EFT couplings below1; run the full PS system to1e16 or the4pi stopping surface and repeat the heavy-loop curvature test. If none qualifies, report failure rather than relaxing criteria after inspecting results.

D2 INFORMATIVE: solve the analytic one-loop gauge equations with the actual b_PS=(-22/3,-3,11/3), tree PS matching, and g4=gL=gR at one cutoff. Require w0>MZ and cutoff>w0. Since the light radial singlet is gauge neutral, this gauge solution also applies to the split scalar threshold at this accuracy. At this w0 use the selected D1 scalar solution (or delta=.15 if none selected) to calculate the required fD for .05eV. Report whether fD<sqrt(4pi), and the neutrino mass if fD=.8 instead. Do not evolve an explicitly nonperturbative Yukawa as though trustworthy. No finite threshold uncertainties or additional representations are silently absorbed into the gauge solution.

D3 INFORMATIVE: check all successful trajectories against the possibility of a generated negative quartic along the rank-one Majorana ray, and distinguish finite field sampling from global proof. A leading-log tree fit is not a complete quantum vacuum. Even a successful D1 result remains outside the strict spectral boundary conditions and omits realistic flavour.

(Results follow below; nothing above this line was edited after the run.)

Stage D delta=.25 encountered an actual EFT integration failure, but its first report displayed a secondary Python None/float error instead of the integration diagnostic. Preserve the initial JSON/source/log and rerun with failure reporting corrected. The numerical equations and acceptance criteria are unchanged.

## Frozen stage E: finite one-loop gauge matching

D1 found a positive global tree candidate at delta(Ms)=.12, but the radial hierarchy needs a cancellation of about2.75e18. D2's degenerate/tree gauge boundary required a nonperturbative Majorana Yukawa. Before interpreting the gauge mismatch, include the actual nondegenerate heavy spectrum.

E1 expected PASS: construct unbroken SU3,SU2L,Y generators on all real scalars and on the gauge adjoint. Verify heavy mass matrices commute with them, heavy-vector traces (1,0,14/3) and physical-heavy-scalar traces (19,1,149/3), in the order SU3,SU2L,Y. Require the threshold logarithm slope to reproduce b_high(projected)-b_SM to1e-9. Use the one-loop MSbar matching of Bertolini,DiLuzio,Malinsky arXiv:1302.3401v2 Eqs21–24: delta(1/g_i^2)=[21Tr(T_V^2 log(MV/mu))-Tr(T_S^2 log(MS/mu))-Tr(T_V^2)]/(48pi^2), with Goldstones included with massive vectors. The heavy neutrino is gauge neutral and contributes no gauge threshold.

E2 INFORMATIVE: solve the three finite-matched gauge equations for w0, cutoff and unified coupling with the selected D1 potential shape, actual tree heavy masses, and mu=w0. Require equation residual below1e-9. Report the required one-family Majorana coupling for .05eV and compare with the perturbative criterion. If it remains large, this specific spectrum fails; do not claim all allowed spectra or flavour textures are excluded. Scalar/Yukawa finite matching and physical pole masses remain separate outstanding work; finite gauge matching alone does not complete them.

(Results follow below; nothing above this line was edited after the run.)

## Frozen stage F: research record and manuscript delivery

F1 PASS/FAIL: write the analytic nonnegativity, zero-orbit and tangent-kernel proof; report each numerical criterion with the actual script and output. Preserve all failed trials and distinguish scheme-dependent curvature sensitivity from physical pole matching. Generate the summary and figure from saved results, never re-fit to improve a failed result.

F2 PASS/FAIL: preserve the current TeX sources and both PDFs before changing the manuscript. Add the stable-portal theorem and the full-sector RG/matching results, update superseded status statements, and keep all extra phase/CP/flavour assumptions visible. Compile at least twice; require zero errors, undefined references/citations and overfull boxes in the final log. Render the revised PDF, visually inspect all-page contact sheets and new/changed pages, then deliver the PDF and a concise research note. Historical result files and frozen protocols remain unchanged.

(Results follow below; nothing above this line was edited after the run.)


## Completed results, proof and verdict

# Stable portal vacuum and Pati–Salam tests — 21 September 2026

The classical obstruction can be repaired by an explicitly changed scalar potential. A full-field one-loop system is now derived in a stated symmetry/flavour sector. A fitted leading-log point exists, but it does not pass the quantum hierarchy or unified-gauge/neutrino tests. The strict spectral model remains unfixed.

| Test | Outcome | Evidence |
|---|---|---|
| Global classical vacuum and portal | PASS under stated positive-coupling inequalities | Exact Hessian68 positive,12 gauge zero,0 negative;8 exact directional checks |
| Complete one-loop system in sector | PASS |16 quartics; largest held-out closure residual 9.77e-15 |
| Higgs/top/neutrino mass proxies plus classical vacuum | Conditional PASS after fitting a stronger portal | Values below; no spectral boundary or full flavour fit |
| Light-singlet quantum robustness | FAIL without retuning | Heavy-loop/tree radial mass-squared ratio 2.74698e+18 |
| Unified gauges plus one-family neutrino target | FAIL for tested spectrum | Finite matching requires formal fD=260.43, far beyond sqrt(4pi) |
| Complete finite quantum matching | NOT COMPLETE | Gauge matching done; scalar/Yukawa finite matching, tadpole prescription and pole spectrum remain |

## Analytic stable-vacuum result

Use the full complex bidoublet phi and symmetric8x8 H=Delta+S, with canonical Frobenius kinetic terms. Define P=phi†phi, p=tr P, G=HH†, t=tr G, q=tr G², R=tr_colour G. The new potential is

V = a(p-f0²)²+b(t-w0²)²+2c(p-f0²)(t-w0²)+k(t²-q)+eta||S||²+d(tp-tr(PR)).

For a,b,k,eta,d>0 and ab>c², all terms are nonnegative. The first three terms are a positive-definite quadratic form in p-f0²,t-w0². Since G is positive semidefinite, t²-q is twice the sum of products of its distinct nonnegative eigenvalues. Also R>=0 and tr R=t imply R<=tI and tr(PR)<=tp. Thus the global minimum is zero.

At a zero, p=f0²,t=w0², H has rank one and S=0. Write H=u u^T. The sextet condition is precisely the vanishing of the2x2 minors of the4x2 array u_Ia; hence u=c_colour tensor r_right. Equality tr(PR)=tp forces P to be supported on r_right. Therefore phi=f0 l_left r_right† up to phases. SU4,SU2L,SU2R move every such zero to H=w0 e6e6^T, phi=diag(f0,0); the phases can also be removed. The zero set is one gauge orbit with stabilizer SU3 x U1_Q.

The Hessian is a sum of positive Gram forms. Its radial block is positive precisely when ab>c². The rank penalty removes Q deltaH Q; the sextet term restricts the remaining variation to the tangent of the decomposable rank-one cone. Fixing t removes its radial direction, leaving nine high-scale gauge directions. The orientation term fixes the second bidoublet column to the variation of r_right. Fixing p leaves three additional electroweak gauge directions. Thus the common kernel has dimension12 for every f0,w0>0 under the strict inequalities: there are68 positive physical directions. The exact rational80-coordinate certificate verifies the kernel and eight independent directional polynomial derivatives at the preregistered point, not just a floating-point eigenvalue scan.

On the surviving aligned doublet, h=sqrt(2)phi00, s=sqrt(2)H66 give lambda_h=a, lambda_s=b, lambda_hs=c. Eliminating the heavy radial field at tree level gives lambda_SM=a-c²/b. The orthogonal doublet has leading mass squared d w0². There is no forced suppression of c by f0/w0. This is the desired classical counterexample to the claim that a stable PS vacuum must lose its portal.

It is an independent EFT construction. The strict spectral trace potential instead has the wrong rank and orientation preferences. The new -kq and -d tr(PR) terms and the independently chosen norm terms are extra dynamical assumptions. The rank-one bidoublet and single Dirac Yukawa leave down-type quarks and charged leptons massless; two families have zero Yukawas in this test. No observed-flavour or full viability claim follows.

## Complete one-loop system in the stated sector

Independent perturbative phi and H phase symmetries and CP leave3 quadratic and16 real quartic coefficients:2 phi,11 H,3 mixed. The full phase-neutral complex H space has13 real quartics; CP removes the imaginary parts of its two off-diagonal pair intertwiners. The five DD channels are (20',1),(20',5),(45,3),(35,1),(35,5); SS contributes (1,1),(20',1); DS contributes (15,3),(45,3). The repeated (20',1) and (45,3) channels each add one CP-real intertwiner. Orthogonal pair projectors fix normalization unambiguously. This basis and its coefficient tensors are saved, including every coupling generated by renormalization.

All three chiral families contribute to gauge running. Only one has nonzero y,fD,fS. The fermion mass matrix in the all-left-handed convention has off-diagonal y phi* (colour identity) and right-Majorana block fD Delta+fS S. Then m_top=y f0 and MN=fD w0. The two global phase assignments can be extended to the fermions; they forbid the second bidoublet Yukawa and the left-handed sextet coupling in perturbation theory. No nonperturbative global-symmetry claim is made.

Using the general real-scalar/Weyl equations, the one-loop quartic beta potential is

16pi² beta(V4) = 1/2 tr[(V4'')²] - tr[(M_F†M_F)²] + 3/2 tr[(M_V²)²] + (gamma x).grad(V4),

gamma=Re tr(Y_a†Y_b)-3 sum g_i² C_i(S). Independent field samples project the complete polynomial onto all16 invariants; separate mass and Yukawa projections close as well. The script reproduces the SM top, gauge-quartic and fermion-quartic coefficients, O(N) scalar result, and real-Majorana convention before using the PS equations. The gauge coefficients are(-22/3,-3,11/3), ordered SU4,SU2L,SU2R. All25 one-loop equations (16 quartic,3 Yukawa,3 gauge,3 mass) are provided as machine-readable tensors; all16 quartic and3 Yukawa equations are also printed in results/ps_portal_beta_equations.md.

Sources and conventions: Luo,Wang,Xiao, https://arxiv.org/abs/hep-ph/0211440 Eqs22,30,33,38; the product-group sums are explicit. Leading Weinberg running uses Antusch et al https://arxiv.org/abs/hep-ph/0501272 D.33a with lambda_source=4lambda_h, consistent with https://arxiv.org/abs/2411.08011 Eq23. Finite gauge thresholds use https://arxiv.org/abs/1302.3401 Eqs21–24. These sources supply general equations; the matrices, invariant projection and numbers here are this workplan's calculations.

## Numerical results and their scope

Inputs: Higgs running/tree proxy125.2 GeV; top one-loop-QCD proxy172.6 GeV; neutrino target.05 eV; v246.22 GeV. These targets are inputs, not predictions. The Weinberg coefficient runs below the common heavy-neutrino/PS matching scale, unlike the earlier control study. Heavy-neutrino MN=.8w0 is integrated at w0; its finite unequal-mass threshold remains omitted.

With all new particles near one scale, the low-scale point w0=1e6 GeV has positive matched lambda_SM but neutrino15.56 MeV. The high-scale neutrino fit has w0=1.3476455e14 GeV, lambda_SM=-.03846493 and radial determinant=-.00769299. Both hit the declared4pi coupling-coordinate stop before1e16 GeV; this stopping surface is not the mathematical Landau pole.

For a separate10 TeV radial singlet, the initial shift.08 fails the positive PS determinant. The stronger-portal scan preserved all trials:

| Shift at Ms | PS Schur complement | Qualified |
|---:|---:|---|
| 0.10 | -0.013427033 | False |
| 0.12 | 0.0058698406 | True |
| 0.15 | 0.060432984 | True |
| 0.18 | 0.18889481 | True |
| 0.20 | 0.3961206 | False |
| 0.25 | integration bracket failed | no completed test |

The first qualifying shift is.12; it is selected by the frozen rule, not by a claim of uniqueness. Its positive classical potential can be certified by the theorem even though the enormous hierarchy prevents a reliable naive80x80 floating-point eigenvalue count of all tiny masses.

| Quantity | Value |
|---|---:|
| PS vev w0 (GeV) | 1.206757234e+14 |
| MN (GeV) | 9.654057868e+13 |
| a at PS | 0.2274874812 |
| b at PS | 2.102218788e-21 |
| c at PS | 2.158445662e-11 |
| a-c²/b at PS | 0.005869840589 |
| Full PS endpoint (GeV) | 1e+16 |
| Largest dimensionless coefficient on PS trajectory | 0.8 |
| PS solver endpoint disagreement | 5.478950627e-14 |
| PS analytic gauge disagreement | 3.330669074e-16 |

The full PS trajectory retains a positive radial Schur diagnostic and no negative quartic on302 sampled field directions at201 scales. This is not a proof of global quantum stability. At the input scale the global classical proof is exact. Coupling projection and gauge residuals are independently checked, not estimated from the successful fit.

The heavy-field Landau-gauge/MSbar Coleman-Weinberg calculation gives a tadpole-subtracted radial curvature correction delta m_s²/w0²=0.02309902041, versus tree4b=8.408875152e-21. The ratio is2.746981016e+18; retaining the light state requires cancellation at roughly one part in this ratio in this prescription. Four derivative steps agree to about1e-11 in absolute dimensionless curvature. This is a calculable heavy-sector sensitivity, not a physical pole mass or an all-schemes no-go. Without compensation it lifts the singlet toward the high scale and destroys the intended low-threshold repair.

Gauge unification is a separate additional condition. Tree gauge matching gives w0=3.1634042e11 GeV and cutoff2.2558397e16 GeV. Its formal neutrino fit requires fD390.916. Using the actual nondegenerate heavy masses and finite one-loop MSbar gauge thresholds gives:

- w0 (GeV): 4.667789643e+11
- cutoff (GeV): 2.674663353e+16
- unified gauge coupling: 0.5223238632
- neutrino mass at fD=.8 (eV): 16.27689702
- formal fD for .05 eV: 260.4303523
- neutrino at fD=sqrt(4pi), same leading estimate (eV): 3.6733023

The formal large fD is outside perturbation theory and would also put MN well above the common matching scale; it is an inconsistency diagnostic, not an accepted parameter fit. No RG prediction is made there. The heavy scalar/vector index traces reproduce the beta-function jump to5.33e-15, and the finite gauge equations close to8.89e-16. Threshold shifts move the scale but do not repair this particular gauge/neutrino conflict. Other scalar spectra or protected family structures are not excluded.

## Evidence and remaining work

- scripts/ps_portal_vacuum.py; printed output results/ps_portal_vacuum_output.txt.
- scripts/ps_portal_model.py; printed output results/ps_portal_basis_output.txt.
- scripts/ps_portal_beta.py; printed output results/ps_portal_beta_run2_output.txt.
- scripts/ps_portal_running.py; printed output results/ps_portal_running_output.txt.
- scripts/ps_portal_followup.py; printed output results/ps_portal_followup_run2_output.txt.
- scripts/ps_portal_gauge_thresholds.py; printed output results/ps_portal_gauge_thresholds_output.txt.

The next physical work is a mechanism protecting the light radial mass, and a flavour/threshold construction compatible with the gauge scale. Full finite scalar/Yukawa matching and a physical quantum-vacuum calculation are still required. A further Higgs mass fit alone would not meet these requirements. The16-coupling calculation is complete for its declared CP/phase and one-family-Yukawa sector; it is not the unrestricted46-quartic, general-flavour theory. No files in canon/, gates/, root paper/ or the predictions ledger were changed.

F1 final proof review clarified that a nonzero portal requires c != 0. The vacuum positivity theorem itself permits c=0; every portal benchmark used c>0. This is a statement-of-scope correction, not a change to any computation or frozen criterion.

## Delivery verification

A1/A2 PASS: the analytic global-vacuum/tangent proof, exact68/12/0 certificate and retained nonzero portal are in the research note and Theorem10.4. B1/B2 PASS in the declared CP/phase/one-family-Yukawa sector: all25 one-loop equations close, with independent SM/Majorana/O(N) checks. C3 and E1 PASS: independent solvers, analytic gauges, mass-generator commutators and threshold beta-jump checks pass. C1/C2/D1–D3/E2 are reported as informative physical tests: the common high-scale fit fails the radial determinant; the stronger split point passes classical tests, fails radiative robustness, and cannot meet the unified-gauge/neutrino target perturbatively for this spectrum. Finite scalar/Yukawa and physical pole matching remain uncompleted; no successful quantum vacuum is claimed.

F1/F2 PASS: the new Section10.6, Theorem10.4 and AppendixA.21 record the proof and numerical outcomes. Abstract, introduction, canonical-control discussion and status were updated. Pre-edit TeX and both PDFs are in results/ps_portal_before. Final manuscript50 pages; final LaTeX logs runs4/5 have zero errors, undefined references/citations, overfull boxes or warnings. All50 pages were visually reviewed in five contact sheets; pages1,32,33,40,45 and the standalone scientific figure were inspected at readable resolution. The final nonzero-portal clarification on page32 was re-rendered and checked. No clipping, overlap or missing glyphs found. Machine-readable equations, trajectories, failed-launch source snapshots and every printed numerical output are preserved. The final hashes are in results/ps_portal_delivery_manifest.json. No result was promoted.

The final manifest rerun exposed a delivery-only encoding defect: a default Windows cp1252 read in the summary-formatting routine had re-encoded the UTF-8 summary incorrectly. The affected summary and delivery source are preserved in results/ps_portal_summary_encoding_error.md and ps_portal_delivery_run2_source.py. Restore the summary from the clean UTF-8 copy already appended in this results note, specify encoding explicitly, and rerun delivery checks. This did not affect any physics result, TeX source or PDF.
