# Canonical Higgs–singlet route: preregistered investigation, 2026-09-21

Non-canonical research; no promotion or numbered gate. The question is whether the Chamseddine–Connes singlet remedy has been tested correctly and can apply to the declared finite-geometry scalar sector. Historical scripts and results remain unchanged.

## Scope and sources

CC2012: https://arxiv.org/abs/1208.1030, equations (13)–(20), (22), (24), (29), (35). Threshold reference: https://arxiv.org/abs/1203.0237, equations (4)–(7); its displayed beta functions concern a COMPLEX singlet and will NOT replace the real-singlet CC2012 equations. Geometry: existing `scripts/dynamics_model_III.py`, `paper_reading_A/sec9_dynamics.tex`, and `RESULTS_2026-09-18_alignment_doublet_identity.md`.

Use canonical real fields and V4=(lambda_h h^4+2 lambda_hs h^2 s^2+lambda_s s^4)/4, h^2=2 Hdagger H. The matching is lambda_SM=lambda_h-lambda_hs^2/lambda_s. Gauge gY is the ordinary (not GUT-normalized) hypercharge coupling. Spectral boundary n=y_nu^2/y_t^2, yt=2g/sqrt(3+n), lambda_h=4g^2(3+n^2)/(3+n)^2, lambda_hs=8g^2 n/(3+n), lambda_s=8g^2.

## FROZEN BLOCK (before any new research calculation)

### PASS/FAIL

A1. Symbolic matching and normalization: derive the singlet equation of motion, reduced quartic and stationary-point Hessian; require exact equality of the Schur complement with 2v^2(lambda_h-lambda_hs^2/lambda_s). Recover the old boundary expression 4g^2(3-n^2)/(3+n)^2 exactly. Do not confuse copositivity of the quartic with positivity of the mixed-vacuum Hessian.

A2. Code controls: the full beta system must reduce to the SM when portal and neutrino are zero; analytic one-loop gauge running must agree with the numerical integrator to 1e-8 absolute. At one representative fitted control point compare DOP853 and RK45 with tight tolerances; require mass difference <1e-4 GeV and maximum endpoint coupling difference <1e-7.

B1. Literature control: implement CC2012 equations literally, including its omission of dynamical Majorana-Yukawa terms and absence of decoupling. Use MZ=91.1876 GeV, alpha_em^-1=127.951, sin^2(theta_W)=0.23121, alpha_s=0.118, v=246.22 GeV. Run measured SM gauge couplings, choose g=g2 at the cutoff explicitly because SM couplings do not unify exactly. For log(Lambda/MZ)=25,30,35 seek n in [0.1,5] giving the CC mass proxy 125.5 GeV within 1e-4 GeV, positive low-scale mixed-vacuum determinant, and positive three quartics along the sampled trajectory. Expected: PASS, reproducing the qualitative remedy, not exact historical plot digits or a pole-mass prediction. Print gauge mismatch and top running-mass proxy separately.

D1. Geometry mapping: using the existing matrix model, verify exactly on real neutral bidoublet coordinates a,b and rank-one Majorana coordinate z that Tr(D^2)=16(a^2+b^2)+2z^2 and Tr(D^4)=16(a^4+b^4)+8a^2 z^2+2z^4. Require portal to b identically zero and positive portal to a. Derive canonical normalization explicitly, without assuming the independent EFT kinetic normalization equals the spectral one.

D2. Strict-potential obstruction: with positive c2,c4, verify a transverse Majorana perturbation has coefficient -2c2 at the rank-one stationary point, and verify the universal quadratic term cannot make the portal-coupled doublet light while leaving its uncoupled partner non-tachyonic. Expected: obstruction persists at tree level in the declared strict model. This is not a theorem excluding radiative repair, other scalar potentials, general family matrices or composite restrictions.

### INFORMATIVE (no desired outcome imposed)

B2. Print n=1 and n=2.07 results under coupled running. Compare running the effective quartic alone with running all three quartics using otherwise identical SM gauge/Yukawa evolution; report the discrepancy without calling the surrogate a PS calculation.

C1. Decoupling diagnostic: in the same SM+real-singlet CC beta truncation, run to a COMMON externally chosen singlet/neutrino threshold M=10^3,10^6,10^9,10^12,4.23e13 GeV (below Lambda), match lambda_SM there, remove singlet and neutrino from beta functions and run to 172.6 GeV. At log(Lambda/MZ)=30 seek n in [0.1,5] for the Higgs running/tree proxy 125.20 GeV. Print successful roots, no-root cases, matching quartic, minimum SM quartic below threshold, minimum copositivity margin above, top running proxy and leading-QCD pole proxy. No phenomenological exclusion or full stability certificate follows: Majorana Yukawa loops, one-loop finite threshold terms, two-loop evolution, electroweak pole matching and all PS multiplets are omitted. Thresholds and the singlet vev are inputs. This diagnostic must not be presented as the RG evolution of our 80-field PS model.

C2. At M=10^9 GeV vary matching location by factors 1/2 and 2 with fixed fitted n. Treat the mass spread as a truncation diagnostic, not a complete theoretical error estimate. Print the required w=M/sqrt(2lambda_s(M)), and the leading singlet mixing angle for a fitted point only when the local mixed vacuum is positive. These are conditional two-field quantities, not geometry predictions.

D3. List the missing information needed for a valid PS application: an actual stable vacuum and surviving Higgs direction, scalar spectrum/thresholds, canonical kinetic normalization, full invariant quartic basis and beta functions, Majorana Yukawa interactions and their thresholds, matching to low-energy couplings. Establish what can and cannot be inherited from the independent EFT branch. Do not tune rho using 125.20 and call it a derived Higgs mass.

All scripts go in scripts/, all stdout/stderr and machine-readable results in results/. Every run is foreground from scripts/ with PYTHONIOENCODING=utf-8 and unbuffered Python. Numerical claims will name their script and saved output. Failures and corrections will be recorded below. No frozen text will be edited after the first run.

(Results follow below; nothing above this line was edited after the run.)

## Execution log

The first `canonical_higgs_running.py` launch stopped at import before any numerical calculation: `ModuleNotFoundError: scipy`. Full output is `results/canonical_higgs_running_output.txt`; the original source is saved as `results/canonical_higgs_running_run1_source.py`. This is an environment/import-path defect, not a physical test failure. Corrected by explicitly prepending the existing `scripts/_deps` packages before scientific imports. The rerun uses a distinct output file and identical frozen equations and criteria.

The first exact-geometry run caught a symbolic-substitution defect: SymPy's algebraic `subs(s**4,...)` also transforms powers of `s**2`, corrupting the reduced quartic. Its nonzero residual was `2*lambda_hs**2/lambda_s`; the independently derived Hessian/Schur complement and all geometry identities passed. Corrected to simultaneous exact-expression replacement (`xreplace`) of `s**2` and `s**4`. The initial source, JSON and full stdout are preserved with run1 identifiers (the first stdout retains its original filename).

The second running launch completed all three canonical control fits, then stopped when a high-n threshold trial could not be integrated to the infrared (`Required step size is less than spacing between numbers`). The initial scan did not handle non-finite/strong-running trials. Corrected root-search bookkeeping to preserve each such failure and its parameter as an inadmissible trial, and only bracket roots between successful finite evaluations. This does not change any beta function or discard the failure silently. Run2 source, partial JSON and stdout are preserved; run3 repeats the full protocol.

## Stage E: dynamical Majorana coupling — additional frozen block

Motivation from completed stage C: fits need singlet-Majorana Yukawa couplings of order unity if the two heavy masses are comparable; omission is not parametrically justified. This stage is a new conditional SM+real-singlet+one-dominant-Majorana model, not the full PS geometry. Source: Haba, Ishida, Okada, Yamaguchi, arXiv:1608.00087, potential (1), interaction (19), beta functions (39)–(44). Adopt no explicit unbroken-phase Majorana mass and no odd scalar terms. In our notation f is defined by -f s NN/2+h.c.; the source's Y_N=f/2 and (lambda_H,lambda_HS,lambda_S)_source=2(lambda_h,lambda_hs,lambda_s). Therefore additions to 16pi^2 beta are: delta beta_y_nu=(f^2/2)y_nu; beta_f=f(4f^2+2y_nu^2); delta beta_lambda_hs=2f^2 lambda_hs-4f^2 y_nu^2; delta beta_lambda_s=4f^2 lambda_s-4f^4. Other beta terms remain those in the CC control. The canonical single-Majorana normalization gives f(Lambda)=2g from the rescaling of the original Majorana field in CC2012 (8),(11). This is conditional on interpreting that scalar as a dynamical Majorana Yukawa field.

E1 PASS/FAIL: independently encode and transform the source beta functions; require exact equality with the stated added terms. At f=0 require exact reduction to the previous CC beta system. At one fitted point compare RK45/DOP853 endpoints <1e-7 and Higgs proxy <1e-4 GeV. Expected PASS.

E2 INFORMATIVE: at u=30, for the same heavy scalar matching scales as C, fit n in [0.1,5] to Higgs running/tree proxy 125.20 GeV with all three quartics, Dirac Yukawa and Majorana Yukawa running. Integrate scalar and neutrino out together at M_S, fixing w=M_S/sqrt(2lambda_s(M_S)) and reporting the actual inferred M_N=f(M_S)w and log(M_N/M_S). This is a common-scale TREE matching approximation, with finite one-loop thresholds and logarithms of the unequal masses omitted. Print minimum quartics/copotivity above, minimum SM quartic below, local matching determinant, top leading-QCD proxy at 172.6 GeV, and matching-scale seesaw estimate m_nu=y_nu(M_S)^2 v^2/(2M_N) converted to eV. The latter omits Weinberg-operator running; it is not a precision neutrino observable. Report f=0 control comparisons but do not identify its neutrino mass with a dynamical-scalar result.

E3 INFORMATIVE: seek a simultaneous fit of the Higgs proxy 125.20 GeV and matching-scale seesaw proxy 0.05 eV by varying n in [0.1,5] and M_S in [1e3,0.8Lambda] at u=30. Starting at (n,log(M_S/GeV))=(2,log(1e14)), solve with bounded least squares. Report convergence and both residuals; a fit is only successful if |delta m_h|<1e-3 GeV and |delta log(m_nu/0.05 eV)|<1e-4. Also report stability diagnostics independently. Do not reject metastability as a universal exclusion, or infer longevity without a tunnelling calculation. Do not call a simultaneous fit a prediction.

E4 INFORMATIVE: derive the beta function of L=lambda_h-lambda_hs^2/lambda_s from the coupled system, and compare to the reduced Higgs beta function with the same light fields. This explicitly tests the invalid commutation of early elimination and RG running. Preserve failed numerical trajectories and all output.

(Results follow below; nothing above this line was edited after the run.)

## Stage F: follow-up diagnostics and delivery — frozen block

E completed: the Majorana-coupled common-matching model fits both selected mass proxies at u=30, but has a negative matched quartic. This motivates the following targeted checks; they do not enlarge the result into a global exclusion.

F1 INFORMATIVE: on the same E model at u=30, solve simultaneously for Higgs proxy 125.20 GeV and lambda_SM(M_S)=0, starting at n=1.65, M_S=1e7 GeV with the same parameter bounds as E3. This locates a candidate boundary of the positive-quartic branch, not a proof that all other branches are absent. Print its seesaw proxy and the Higgs-fit solutions at half and twice the located M_S to check the direction of the crossing.

F2 INFORMATIVE: at the E3 joint-fit parameters locate every zero of lambda_SM below M_S on a 1000-point log-scale grid followed by bracketing. State the first zero reached running upward from 172.6 GeV. No tunnelling lifetime or absolute physical exclusion is inferred.

F3 PASS/FAIL (delivery): render a standalone scientific PNG comparing the CC u=30 coupled quartics and the E3 below-threshold quartic; annotate the matching scale and negative interval, and visually inspect it. Generate a report table directly from saved JSON. Review the manuscript's old overshoot/repair claims, preserve a pre-edit snapshot, qualify them and add a short explicitly conditional account of this control study. Compile the corrected manuscript at least twice; require zero LaTeX errors, undefined references/citations, and overfull boxes in the final log; render and inspect altered pages. Preserve the existing historical numerical results. No claim of full PS running, Higgs prediction, or completed quantum vacuum may be introduced.

C2 reporting correction: the raw stage-C output included a formal leading mixing expression even when its local tree mass matrix was not positive. Those entries are not physical mixing angles. Correct the script to emit null in those cases and rerun unchanged physics; retain run3 output. This repairs compliance with the frozen reporting criterion, not a beta function or fitted value.

(Results follow below; nothing above this line was edited after the run.)

Stage F completed the boundary and quartic-zero calculations, then stopped during figure creation because Matplotlib was not present in the bundled Python runtime. Its numerical output and JSON are retained. This is a plotting-dependency failure, not a change to the physics. Install the missing plotting package locally in `scripts/_plotdeps`, then rerun to a new log. At the located zero-quartic boundary, the raw positive-test flag reflects roundoff (~3e-16): interpret it as a marginal boundary, not a strictly positive certified vacuum.

## Results and verdict

### What the calculations establish

The canonical singlet remedy is reproduced as a conditional SM-plus-real-singlet control. It was NOT fully tested by the historical 171 GeV calculation. The present extension includes the missing three-coupling running, distinguishes threshold matching from early elimination, and adds the dynamical Majorana interaction in a separately declared model. It finds mass fits, but does not produce a stable, realistic parameter point of the full 80-field Pati–Salam geometry.

The historical code audit is concrete: `scan_x.py` constructs lambda_eff using cutoff values, carries it unchanged through its PS gauge/Yukawa running, and then evolves only the SM quartic; `potential.py` has the same scalar-running omission. Historical files remain unchanged. Their numerical outputs are not a controlled test of the coupled canonical mechanism.

### Exact certificates: A1, D1, D2 PASS; D3 informative

`canonical_higgs_geometry.py`, `results/canonical_higgs_geometry_run2_output.txt`: all 12 exact residual tests vanish. For V=-(mu_h^2 h^2+mu_s^2 s^2)/2+(lambda_h h^4+2lambda_hs h^2s^2+lambda_s s^4)/4, singlet elimination gives lambda_eff=lambda_h-lambda_hs^2/lambda_s. The stationary Hessian is 2[[lambda_h v^2,lambda_hs vw],[lambda_hs vw,lambda_s w^2]], with determinant 4v^2w^2(lambda_h lambda_s-lambda_hs^2).

Positive self-couplings and lambda_hs > -sqrt(lambda_h lambda_s) give strict quartic copositivity. A positive portal therefore permits a negative formal Schur complement without an unbounded two-field quartic. This must not be confused with a positive mixed stationary Hessian, or with the sign of the physical SM quartic in the EFT below a genuine heavy threshold. None of these tree/running diagnostics computes a quantum tunnelling lifetime.

The actual matrix model gives Tr D^2=16(a^2+b^2)+2z^2 and Tr D^4=16(a^4+b^4)+8a^2z^2+2z^4. With a=h/4, b=k/4, z=s/sqrt(2), the established spectral trace-kinetic convention gives V4=g^2(h^4+k^4)/4+g^2 h^2s^2+2g^2s^4. Thus lambda_h=lambda_k=g^2, lambda_hs=2g^2, lambda_ks=0, lambda_s=8g^2 at the colour-universal point. These are the n=1 canonical relations on the coupled doublet. They are not the positive independent EFT's freely chosen couplings.

At a fixed singlet condensate, m_h^2=m_common^2+2g^2w^2, m_k^2=m_common^2. Making the portal-coupled h direction light by a common mass adjustment leaves k tachyonic for w much larger than the electroweak scale. The rank-one Majorana saddle independently has transverse coefficient -2c2. These are tree-level facts about the declared strict potential, not all-orders impossibility theorems. A changed light-doublet direction with squared overlap q has portal 2g^2q and tree threshold shift g^2q^2/2 in this neutral restriction; q is additional mass/vacuum information, not a freely available geometric prediction.

### Literature control: A2 and B1 PASS; B2 informative

`canonical_higgs_running.py`, `results/canonical_higgs_running_run4_output.txt`:

| log(Lambda/MZ) | fitted n | Higgs proxy (GeV) | top running proxy at MZ (GeV) | low-scale singlet reduction factor |
|---:|---:|---:|---:|---:|
| 25 | 1.667675993 | 125.5 | 163.867346 | 0.780090 |
| 30 | 1.934909961 | 125.5 | 164.512771 | 0.789706 |
| 35 | 2.227965611 | 125.5 | 164.627687 | 0.798033 |

All three scalar quartics are positive on the sampled trajectories and the endpoint mixed determinant is positive. The scale-dependent formal Schur complement need not remain positive in this non-decoupled calculation. The explicit choice g=g2(Lambda) gives maximum relative normalized-gauge mismatches 0.0837507, 0.0645766 and 0.145016; this is not successful gauge unification. Couplings are checked on 501-point trajectories, not rigorously bounded over all continuous scales by interval arithmetic.

The SM beta reduction residual is 6.93889e-18; maximum analytic-gauge endpoint error is 3.10862e-15. Independent DOP853/RK45 endpoints differ by 5.60441e-13 and the Higgs proxy by 4.32294e-11 GeV. These certify numerical integration, not the size of omitted physics.

At u=30,n=1, the coupled Higgs proxy is 156.703093 GeV versus 165.963923 GeV if the effective quartic is eliminated at the cutoff and evolved alone with otherwise identical gauge/Dirac-Yukawa running. At n=2.07 the corresponding pair is 121.402805 versus 130.612463 GeV. These are explicitly SM control comparisons, not recalculated PS predictions. They demonstrate why the historical approximation cannot settle the canonical remedy.

### Tree threshold diagnostics: C1/C2 informative

With the original CC equations, a common scalar/neutrino threshold and u=30, all five frozen scales admit a 125.20 GeV mass-proxy fit. Positive-quartic diagnostics pass for the sampled thresholds 1e3 and 1e6 GeV and fail for 1e9,1e12,4.23e13 GeV. The fitted n values and all matching couplings are in `canonical_higgs_running.json`. This alone is not a physical neutrino model: matching two heavy masses in the dynamical interpretation needs a non-negligible Majorana Yukawa, omitted by these equations.

At M=1e9 GeV and fixed n=1.926170436, matching at M/2,M,2M gives Higgs proxies 125.167386,125.200000,125.217475 GeV. The matched quartic changes sign across these choices; the small mass spread is not a full theoretical error or a stability certificate. Run4 suppresses the formal mixing-angle output when the local matching Hessian is not positive; run3 is retained as the documented reporting correction.

### Dynamical Majorana extension: E1 PASS; E2/E3 informative

`canonical_higgs_majorana.py`, `results/canonical_higgs_majorana_output.txt`: all five source-conversion residuals are zero. The f=0 reduction residual is zero; solver endpoint/mass differences are 7.70772e-13 and 8.87752e-11 GeV. The source uses lambda_H=2lambda_h,lambda_HS=2lambda_hs,lambda_S=2lambda_s,Y_N=f/2; missing those factors would change the results. The scalar rescaling in the single-Majorana canonical model fixes f(Lambda)=2g; this is an additional declared interpretation of the scalar as a dynamical Majorana Yukawa field.

All five frozen scalar matching scales still admit Higgs-proxy fits. The low thresholds that pass the necessary quartic diagnostics have enormous one-neutrino seesaw masses: 7.96667e9 eV at M_s=1e3 GeV and 1.00032e7 eV at M_s=1e6 GeV. Those are unacceptable as realistic light-neutrino masses in this one-dominant-neutrino ansatz. This does not exclude protected three-family cancellations or inverse-seesaw-type mechanisms under different assumptions.

The joint fit is:

| Quantity | Value | Role |
|---|---:|---|
| cutoff Lambda | 9.744739696e14 GeV | fixed by u=30, input |
| n=y_nu^2/y_t^2 | 1.958875257 | fitted |
| heavy scalar M_s | 4.972124260e14 GeV | fitted |
| Majorana M_N | 2.657196957e14 GeV | f(M_s)w |
| singlet vev w | 2.562884598e14 GeV | mass parameter choice |
| Higgs proxy | 125.200000 GeV | fitted target |
| leading seesaw proxy | 0.050000 eV | fitted target; no Weinberg running |
| top leading-QCD pole proxy | 173.536615 GeV | output; no precision pole claim |
| matched lambda_SM | -0.046084322 | negative |
| local matching determinant | -0.086725947 | negative tree diagnostic |

The Higgs residual is 8.52651e-13 GeV and the log-neutrino residual 4.30767e-14. The two selected mass targets therefore fit numerically, but positive-quartic stability does not. At this point M_N/M_s=0.534419 and log(M_N/M_s)=-0.626575; integrating them together is a common-scale approximation, not exact finite threshold matching. No physical metastability lifetime or experimental likelihood was calculated. The one-loop top conversion and tree Higgs mass are too approximate for a precision joint mass claim.

### Why early elimination and running do not commute: E4

Writing h=lambda_h,p=lambda_hs,s=lambda_s and L=h-p^2/s, the exact symbolic calculation gives

16pi^2[beta_L - beta_reduced(L)] = 8p^2(3hs-2p^2-2ps+s^2)/s^2

for the CC system with the same gauge and Dirac-Yukawa fields. The dynamical Majorana terms additionally contribute 4f^2p(2s y_nu^2-f^2p)/s^2. These expressions are generally nonzero. A reduced EFT must be matched where the heavy particle is removed; the high-energy effective combination is not an autonomous SM coupling.

### Refined tension: F1/F2 informative

`canonical_higgs_followup.py`, `results/canonical_higgs_followup_run2_output.txt`: on the fitted branch at u=30, lambda_SM(M_s)=0 occurs at M_s=3.314083283e7 GeV,n=1.658161404. Its seesaw proxy is 334234.089 eV (about 0.334 MeV). The raw residual 3.33e-16 is a marginal boundary, not evidence for a strictly positive vacuum. Fitting the Higgs at half that scalar mass gives matched lambda_SM=+0.00389407; at twice it gives -0.00368400. This locates a boundary on the tested branch, not a global proof covering all parameters or all cutoffs.

The high-scale joint Higgs/neutrino fit crosses lambda_SM=0 at 1.505966788e7 GeV, far below its scalar threshold. The figure `results/canonical_higgs_route.png` displays this negative interval. Numerical tables are generated directly from saved JSON in `CANONICAL_HIGGS_TABLES_2026-09-21.md`.

### What is now the next decisive PS test?

The canonical control is established, and the old numerical dismissal is withdrawn. The next model-specific task is to obtain a stable vacuum with a specified light doublet that actually retains the Majorana-scalar portal, then derive and run the complete PS invariant quartic/Yukawa system with its full spectrum and thresholds. The current strict potential does not provide that vacuum. Merely rerunning the SM singlet equations with PS gauge coefficients would be an inconsistent shortcut.

There are identifiable options, each requiring new work rather than an assumption of success: a justified change to the scalar potential or composite restriction; a different derived light-doublet projection; or a protected multi-family neutrino construction permitting a lower scalar threshold. The independent positive EFT proves a classical vacuum under new inputs, but its 125.20 GeV benchmark fixes rho and does not furnish spectral boundary conditions. Its previously tested flavour/protection failures remain in force.

An eventual viable point must fit Higgs, top and neutrino data in one matching scheme, have a controlled vacuum/metastability analysis, and pass the broader flavour and spectrum constraints. This session establishes neither full viability nor a no-go theorem for the programme.

## Manuscript and delivery checks (F3)

The manuscript's abstract, introduction, spectral-action section, status and Appendix A were corrected; new material is Section 7.4 and evidence item A.20. The statement that the canonical repair was already fully tested, and the inference that it is structurally insufficient from 171 GeV, are withdrawn. The older mass numbers remain labelled as historical reduced-running outputs. New sources cover scalar threshold matching and the Majorana beta functions. Five original TeX sources and both previous PDFs are preserved in `results/canonical_higgs_before/`; historical research outputs are unchanged.

Visual review of all 47 pages in four contact sheets, plus detailed inspection of pages 1,5,21–23,37–38,43,47 and the standalone figure, found no clipping or overlap. The review caught an existing missing space between expanded input macros; explicit spaces were added and the affected pages rebuilt. All 12 geometry/matching identities and five beta-conversion identities pass. The independent integrator checks pass; the physical quartic failures remain labelled as failures. The first six compile logs are preserved; final post-spacing builds are runs 7–9. Final render and SHA-256 manifest are in `results/canonical_higgs_delivery_manifest.json` and `results/canonical_higgs_delivery_output.txt`. No numerical calculation was rerun to alter a failed physical result.
