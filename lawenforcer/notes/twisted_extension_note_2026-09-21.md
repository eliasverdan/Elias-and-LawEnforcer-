# One independently motivated extension: full-grading twist

## Frozen protocol — 21 September 2026

Question: can the minimal algebra doubling associated with the existing full grading derive a healthy interaction stabilising the Standard-Model-preserving Majorana vacuum? This is a new test of nonzero additional fields, not a repeat of the old untwisted-slice test.

Candidate fixed before computation: retain the finite fermion representation and seed, replace A by A plus A represented on the two eigenspaces of Gamma = gamma5 tensor gammaF, and flip the copies. Use twisted normalized perturbations over the REAL finite algebra, including the quadratic correction; do not impose the first-order condition that already fails on the diagonal Pati–Salam seed. For the bosons take the positive, twisted-gauge-covariant candidate Tr f(D_A^dagger D_A / Lambda^2), with positive cutoff moments. This choice is motivated by D_A -> rho(U) D_A U^dagger, which conjugates D_A^dagger D_A by U. It is an explicit action assumption, not a claimed unique consequence of twisted geometry. On the selfadjoint slice it equals Tr f(D_A^2). Work in flat Euclidean four-space, through the two-derivative a4 expansion. No Lorentzian action is claimed.

The independently motivated ingredient is the minimal twist of a graded geometry, not a scalar coefficient selected to fix the previous vacuum. References: https://arxiv.org/html/2301.08346v2 (sections 4–5 and the stated bosonic-action ambiguity); https://arxiv.org/html/2103.15643v1 (sections 3–5, especially twisted normalization and the two-sided perturbation map).

Conventions: D = -i gamma_mu partial_mu + diag_spin(A,B) = -i gamma_mu partial_mu + S + gamma5 P, where S=(A+B)/2 and P=(A-B)/2; A,B are Hermitian internal matrices on the exhibited slice. The untwisted restriction is A=D_F, B=-D_F. Normalize the action so that this restriction has V=c4 tr D_F^4 - c2 tr D_F^2, with c2,c4>0. The normalization fixes the two-derivative term; do not impose the old kinetic formula on the new fields.

### Mathematical PASS/FAIL checks

T1. Construct twisted normalized perturbations whose finite output is A=D_M(X_plus), B=-D_M(X_minus), with independently chosen X_plus,X_minus in C^(4x2). Expected: exact normalization, selfadjointness, reality, and both output identities. Verify generic complex examples and a nonconstant shape tangent; show the cross-sector terms do not force a spacetime gauge field. PASS only if these are genuinely reachable fluctuations. Do not claim this slice exhausts the entire image.

T2. Derive the Laplace connection, endomorphism and heat-kernel coefficients including the first-order terms of D^2. Expected: omega_mu=i gamma_mu S, E=3S^2-P^2-gamma5{S,P}+i gamma_mu gamma5 partial_mu P; potential V=(c2/2)tr(A^2+B^2+4AB)+c4 tr(ABAB), and derivative term K=c4 tr[(partial P)^2-(partial S)^2]. These are predictions to verify, not presumed results. PASS requires exact Clifford/matrix checks and recovery of the old action when A=-B.

T3. Check six real colour/isospin shape tangents in each relative combination of X_plus and X_minus at X_plus=X_minus=r e_lepton e_neutral^T. Expected: six positive and six negative two-derivative directions for c4>0; negative directions orthogonal to all twisted unitary gauge tangents. PASS is correctness of the certificate, not physical success. Use an explicit full doubled gauge basis, with no unimodularity restriction, so failure cannot be an omitted gauge redundancy.

T4. Derive the neutral potential for arbitrary nonzero symmetric family matrix R using a=tr(R^dagger R)>0 and b=tr((R^dagger R)^2)>0. Expected: V=c2 a(|alpha|^2+|beta|^2-4 Re(alpha beta*)) + 2 c4 b Re((alpha beta*)^2). Solve all stationary points in this neutral selfadjoint two-amplitude slice. Expected: the only nonzero stationary branch has alpha=beta and |alpha|^2=c2 a/(2c4 b); it retains the old negative colour/isospin shape curvature. Check an allowed relative-phase ray for the quartic sign. Do not infer unboundedness of the exact positive-cutoff action from its quartic truncation.

### Physical PASS/FAIL and stopping rule

P1 (necessary): positive two-derivative kinetic form on physical shape modes. FAIL on any reachable, non-gauge negative direction. A Euclidean sign failure is an obstruction to the proposed conventional scalar effective theory, not a completed Lorentzian ghost theorem.

P2 (necessary): a stationary, stable, Standard-Model-preserving high-scale vacuum with nonzero Majorana condensate in the tested selfadjoint branch. FAIL if all neutral stationary candidates have a reachable negative curvature. A different non-selfadjoint phase, different bosonic action, additional constraints, or Lorentz-breaking vector background is outside this fixed candidate and is not silently added to repair it.

P3 (conditional): only if P1 and P2 pass, derive the light-Higgs portal, a realistic matching benchmark, and quantum consistency. If either necessary check fails, record P3 as NOT REACHED; do not run matching or claim a Higgs-mass prediction on an unhealthy vacuum.

INFORMATIVE: report the quartic runaway of the truncated action if present, the action ambiguity, and precisely which stronger general claims the test does not establish. Expected overall result is failure of this concrete candidate; successful algebra checks must not be described as successful physics.

Scripts: scripts/twisted_extension.py; complete foreground output and JSON in results/. Save any failed output and script snapshot before repairing defects. The final proof note will identify exact results separately from assumptions and untested alternatives.

(Results follow below; nothing above this line was edited after the run.)

## First run

`twisted_extension.py`, `results/twisted_extension_run1_output.txt`: completed normally; 26 exact mathematical checks PASS. No script repairs. Frozen-prefix SHA256: `f174d3d1443f93a2fec0d68ade6c12cd26fc3bbf59d83ce726566a311c766982`.

The constructive perturbation has 14 terms and independently generates the two Majorana composites. The universal Clifford calculation gives K=c4 tr[(dP)^2-(dS)^2]. The twelve exhibited shape directions have kinetic metric eigenvalues +8 (six) and -8 (six), with c4=r=a=1 and K=(1/2)G_ij dxi dxj. All 528 complex pairings with the full doubled unitary gauge generators vanish. At c2=2,c4=1 the six common shape curvatures are -16; the relative six have curvature +48 but negative kinetic coefficients. These are certificates of physical failure, not a successful spectrum.

For a general family seed the neutral potential is expressed through a=tr(R^dagger R) and b=tr((R^dagger R)^2); the nontrivial complex three-family control has a=18,b=194. The neutral stationary classification has only the aligned nonzero branch. The relative-phase ray has quartic truncation 2 C rho^2 - 2 L rho^4. This is not a claim that the exact positive spectral trace is unbounded.

P1 FAIL; P2 FAIL in the stated selfadjoint neutral branch; P3 NOT REACHED.

## Frozen scope check — before the second computation

The initial computation already defeats the proposed conventional two-derivative extension. Close two possible scope gaps before writing the final proof note:

T5a. Check the neutral Majorana invariant subspace using right-handed hypercharges (2/3,-1/3) for each quark colour and (0,-1) for the lepton row. Expected: the symmetric 8x8 Majorana matrix has exactly one complex hypercharge-neutral entry, the neutrino-neutrino entry. With the fixed family seed and no new seed slots, this makes the two-amplitude description exhaustive for Lorentz-invariant, Standard-Model-preserving selfadjoint scalar backgrounds; it does not classify non-selfadjoint or Lorentz-breaking phases. PASS: exact one-dimensional kernel, with the predicted matrix unit.

T5b. Check that the six shape tangent trace norms for the nontrivial three-family control are multiplied by a, and that the common-shape potential curvature remains -8 c2 a r^2 for symbolic positive c2,c4,r. Expected: the kinetic obstruction and saddle are not a one-family artifact. PASS: exact trace identities; otherwise narrow the claim and record the failure.

T5c. Check the anti-aligned phase excluded in the stationary classification and the zero-amplitude origin without relying on a numerical search. Expected: the origin has a negative aligned quadratic direction, and the anti-aligned radial equation has a negative squared radius. PASS: exact symbolic signs as stated.

Script: scripts/twisted_extension_scope.py, full log and JSON in results/. These are scope checks, not attempts to rescue the failed candidate or broaden quantum testing.

(Results follow below; nothing above this line was edited after the run.)

## Scope results and final verdict

`twisted_extension_scope.py`, run 2: 7 exact checks PASS. The one complex neutral slot is (6,6) in zero-based right-Majorana coordinates. The three-family shape Gram diagonal is 72 r^2, and the potential curvature is -144 c2 r^2; these are exactly 4 a r^2 and -8 c2 a r^2 at a=18. The origin and anti-aligned cases have the predicted signs.

Scope run 1 failed its last assertion because it compared factored and expanded symbolic expressions structurally. The corrected assertion expands their difference and tests for zero. This was a script defect, not a changed physical prediction. The first source snapshot, complete failed log and failed JSON were retained. The frozen prefix through this scope protocol has SHA256 `84116a84c9a4dd63b354ded9d07da957fa3e75ca5794834c7361dbf80211f5c7` and was not changed by the correction.

Total: 33 exact mathematical checks in the successful main and scope runs. Physical P1 FAIL; P2 FAIL for the neutral selfadjoint scalar branch of the specified seed/action; P3 NOT REACHED. The full derivation, conventions, gauge-removal check, source links and limitations are recorded in `TWISTED_EXTENSION_2026-09-21.md`. In particular, the negative Euclidean kinetic subspace is not claimed as a completed Lorentzian ghost theorem, and the negative quartic ray is not claimed to make the exact positive-cutoff trace unbounded.
