# A positive scalar repair and the remaining hierarchy obstruction — 2026-09-18

Research proposal V fixes the specific light-charged-scalar problem found in benchmark IV while preserving the classical vacuum theorem on all 80 real scalar fields. It also specifies and counts the complete flat-space, degree<=4 scalar-potential space, with and without an additional phase selection rule. The restricted attempt to lower the high scale fails at the previously chosen EFT expansion parameter. A viable full quantum theory has not been obtained.

The earlier model and failed benchmark remain unchanged. Frozen predictions, script defects and results are in RESULTS_2026-09-18_repair_V.md. All script and output names below refer to scripts/ and results/ in this workplan.

## 1. A repair that preserves the global vacuum

Use the previous definitions P=phi†phi, p=tr P, G=HH†, t=tr G, R=Tr_colour G, and f²=u²+v², with u>v>0 and w>0. Add a new independent positive input M² through

\[
V_{\rm dec}={M^2\over f^2w^2}
\left[u^2tp-(u^2-v^2)\operatorname{tr}(PR)
-2uvt\,\operatorname{Re}\det\phi\right].
\]

This is a renormalisable quartic interaction in the fields: its coefficients are dimensionless. It is a new model-building choice, not a consequence of the spectral action. M controls an extra-doublet mass after H condenses. Decoupling of extra scalars is familiar in general two-doublet models; the point here is an explicit gauge-invariant construction that retains this model's global vacuum proof. [Gunion–Haber, primary analysis of decoupling](https://arxiv.org/abs/hep-ph/0207010).

All terms are gauge invariant. More strongly, V_dec>=0 for every independent complex phi and symmetric H, including the sextet. To prove this, write

\[
C=u^2t1_2-(u^2-v^2)R.
\]

R is positive semidefinite with trace t, so C>=v²t1. If r1,r2 are the eigenvalues of R,

\[
\det C=u^2v^2t^2+(u^2-v^2)^2\det R.
\]

For positive P,C, the two-dimensional trace/determinant inequality gives

\[
\operatorname{tr}(PC)\geq2\sqrt{\det P\det C}
\geq2uvt|\det\phi|\geq2uvt\operatorname{Re}\det\phi.
\]

The t=0 case is immediate. Therefore V_dec is nonnegative everywhere. It vanishes at the previous vacuum H0=w ell ell^T, phi0=diag(u,v). Since the old V_new was nonnegative and had exactly one orbit of global minima, V_new+V_dec has precisely that same orbit. No new vacuum is asserted by minimising only a neutral slice.

The old Hessian is strictly positive transverse to its twelve-dimensional gauge kernel. The added Hessian is positive semidefinite at this common zero and annihilates the gauge orbit. Hence the full classical positivity and kernel theorem survives for all positive parameters, not just the numerical point.

`repair_scalar_V.py` verifies the determinant identity and an exact 80-field certificate at w=3,u=2,v=1, lambda_H=kappa=eta=rho=1, lambda_d=2, M²=4. The full Hessian has rank68, the gauge orbit has rank12, and their product vanishes exactly. Its canonical inertia is 68positive/12zero/0negative, with numerical zero residual1.363e-14. Eight direct polynomial expansions independently match the added Hessian and zero gradient. The added Hessian alone has rank54. Exact Hessians and its Jacobian Gram representation are saved.

## 2. Why the extra Higgs particles can now be heavy

At H0 define A=phi_column1, B=epsilon2 conjugate(phi_column2), epsilon2=[[0,1],[-1,0]], and

\[
h_1={uA+vB\over f},\qquad h_2={vA-uB\over f}.
\]

This preserves the kinetic norm. h1 has vacuum norm f and h2 has zero vacuum expectation value. Choosing lambda_d=2rho yields the exact fixed-H identity

\[
V_{\rm low}=\rho\left(|h_1|^2+|h_2|^2-f^2\right)^2
+(M^2+2\rho f^2)|h_2|^2.
\]

The identity is verified as a polynomial in all eight real phi components in `repair_scalar_V.py`. Its consequences are

\[
m_h^2=4\rho f^2,\qquad
m_{H^0}^2=m_A^2=m_{H^\pm}^2=M^2+2\rho f^2.
\]

The light CP-even scalar lies exactly along the vacuum direction. Its tree-level vector and charged-fermion couplings equal those of the Standard Model, including absence of flavour-changing light-Higgs couplings. These properties refer to the chosen boundary relation lambda_d=2rho and the hierarchy limit; that relation is not claimed to be radiatively protected.

Freeze vEW=sqrt(2)f=246.22 GeV, v/u=.02, w=1e15 GeV and M=2000 GeV. Fit rho to the input mh=125.20 GeV. The unchanged IV flavour inputs then give:

| Quantity | `repair_scalar_V.py` |
|---|---:|
| rho | 0.1292801979 |
| lambda_d | 0.2585603957 |
| light Higgs mass, input | 125.20 GeV |
| four real extra-doublet masses | 2001.9584 GeV each |
| light vector-coupling ratio | 1 to floating-point precision |
| all diagonal charged-fermion light-Higgs Yukawa ratios | 1 within3.4e-16 |
| largest full Yukawa-matrix relative residual | 3.129e-16 |
| BR(top -> b charged Higgs) | 0, kinematically closed |

The old 88.6-GeV charged scalar and its excluded top-decay channel have therefore been removed. This is passage of that specific obstruction, not of all collider and flavour constraints. Searches for a heavy charged/neutral Higgs, meson mixing, loop-induced flavour transitions, electroweak precision quantities and the full RG evolution remain to be tested. The prior search was [ATLAS arXiv:2412.17584](https://arxiv.org/abs/2412.17584); closing top decay does not replace a heavy-Higgs analysis.

Finite-w charged mixing can be included exactly in the charged quadratic block. Its nonzero eigenvalue is

\[
(M^2+2\rho f^2)
\left[1+{(u^2-v^2)^2\over2w^2f^2}\right].
\]

The relative squared-mass correction here is1.51318e-26. Neutral radial-H mixing from the original alignment term is also hierarchy suppressed; V_dec introduces no radial-H/light-H quadratic mixing at this vacuum. The global 80-field theorem does not rely on dropping either type of mixing.

## 3. The new TeV doublet does not itself reproduce the huge hierarchy problem

Along p1=|h1|²,h2=0 at fixed H0, all four heavy real doublet modes have field-dependent squared mass z=M²+2rho p1. In the MSbar effective-potential convention,

\[
V_{1,\rm doublet}={4z^2\over64\pi^2}
\left[\ln(z/\mu^2)-3/2\right],
\]
\[
\delta m_1^2={\rho M^2\over4\pi^2}
\left[\ln(M^2/\mu^2)-1\right].
\]

This is the expansion coefficient of p1 about p1=0, not a pole-mass shift. The scalar convention is from [Martin's general effective potential](https://arxiv.org/html/hep-ph/0111209). `repair_scalar_V.py` differentiates the expression symbolically and verifies the formula exactly.

At mu=M the correction is -13098.82 GeV². Its magnitude divided by the reference mh²/2 is1.67130; the logarithmic scale-derivative ratio is3.34259. Both pass the previously chosen diagnostic<=10. This says the additional2-TeV doublet does not by itself require a huge electroweak cancellation. It does not include the high-scale H multiplet, heavy gauge bosons, fermions, or every other quantum correction.

In fact the high-scale gauge problem remains: using the updated threshold prescription in Section6 at w=1e15 GeV gives delta m_phi,g²=-1.41269e27 GeV² and a ratio1.80247e23. The scalar repair is not a cancellation mechanism for that effect.

## 4. The complete flat-space scalar-potential space

A quantum calculation should not pretend that the positive seed's coefficient relations form a closed family. Let q_A denote the80 real scalar coordinates and T_a their21 gauge-generator matrices, saved exactly in repair_V_real_scalar_generators.json. The complete gauge-invariant potential of degree<=4 can be specified without guessing contractions:

\[
V_4=V_0+\frac12 m_{AB}q_Aq_B
+\frac1{4!}\lambda_{ABCD}q_Aq_Bq_Cq_D,
\]

where m is real symmetric, lambda real fully symmetric, and

\[
T_a^Tm+mT_a=0,
\]
\[
\sum_E\left[(T_a)_{EA}\lambda_{EBCD}
+(T_a)_{EB}\lambda_{AECD}
+(T_a)_{EC}\lambda_{ABED}
+(T_a)_{ED}\lambda_{ABCE}\right]=0.
\]

These linear constraints are a complete implicit parametrisation, not just a list of selected interactions. There are no invariant linear or cubic terms. With no additional symmetry, the dimensions are **7 real quadratic coefficients and46 real quartic coefficients**, plus the constant. These counts precede field redefinitions; they are not counts of measurable physical parameters.

The exact character calculation uses

\[
V_{\mathbb C}=2(1,2,2)+(10,1,3)+(\overline{10},1,3)+2(6,1,1).
\]

`repair_operators_V.py` constructs Sym^n(V) by integer weight multiplicities and extracts singlets using the Weyl-denominator constant term. The character dimensions match the appropriate binomial coefficients; three elementary SU2 test cases also pass. Results are:

| Sector | Quadratics | Quartics |
|---|---:|---:|
| phi only | 3 | 6 |
| H only | 4 | 27 |
| mixed phi²H² | — | 13 |
| total | 7 | 46 |

All integer weight characters and the Weyl denominator are saved. The complex dimension of invariant tensors of the complexified real representation equals the number of real invariant coefficients here.

An explicit basis is available for all mixed quartics. Let S_{Ia,Jb}=A_{IJ}epsilon_ab, so A is antisymmetric, and define zS=Pf(A)=A12 A34-A13 A24+A14 A23, with indices1...4. The H quadratics are

\[
q_H=(\|\Delta\|^2,\|S\|^2,\operatorname{Re}z_S,\operatorname{Im}z_S),
\]

and q_phi=(p,Re det phi,Im det phi). The twelve products q_phi,i q_H,j, together with

\[
\operatorname{tr}[(P-p1_2/2)R_\Delta],
\qquad R_\Delta=\operatorname{Tr}_{\rm colour}(\Delta\Delta^\dagger),
\]

form the thirteen-dimensional mixed space. Their gauge invariance follows from the transformation laws; the script additionally verifies273 infinitesimal identities at a saved integer point with zero residual. A saved13x13 evaluation minor has exact determinant2362557015088580788913401275, proving their independence. Combined with the dimension count, this proves completeness of the mixed basis.

In particular, the previously generated p||Delta||² portal now has an independent coefficient. Its value is not forced to track the coefficient of tr(PR). The positive scalar repair remains a special choice inside this larger space, not a claim that gauge loops preserve its parameter relations.

The27 pure-H quartics have not all been written as a minimal list of named contractions. The exact generator constraints and dimension certificate specify their complete space. A useful smaller case is explicit in the next section.

## 5. Optional phase selection rule:5 quadratic and26 quartic coefficients

The chosen seed has a common phase symmetry H->exp(i alpha)H. In the upper-block fermion convention, extending this by F_L,F_R->exp(i alpha/2)F_L,F_R leaves the displayed Dirac and Majorana vertices invariant. Tracking this charge flow restricts ordinary perturbative counterterms. The global current has mixed electroweak gauge anomalies, so it is not being asserted as an exact nonperturbative symmetry.

With that specified perturbative selection rule, `repair_phase_V.py` gives **5 quadratic and26 quartic coefficients**. The quartics split into6 pure-phi,13 pure-H and7 mixed. The seven mixed terms are the six products of q_phi with ||Delta||² and ||S||², and the same triplet contraction above. The needed gauge-induced portal remains allowed. In this basis the repair itself is V_dec=M² tp/(2w²)-M²(u²-v²)tr[(P-pI/2)R_Delta]/(f²w²)-2M²uvt Re(det phi)/(f²w²), because R_S=(||S||²/2)I and the partial colour trace of the Delta/S cross term vanishes. Thus its two p||Delta||² and p||S||² coefficients start equal, while the gauge correction splits them; they must be allowed to renormalise independently. The full gauge-only46 count is retained; the charged sectors contain7 operators at each H charge±2 and3 at each charge±4.

There is also a compact complete parametrisation of the13 phase-neutral pure-H quartics. Let W=(10,3)+(6,1), the36-complex-dimensional H representation under SU4 x SU2R. Its symmetric square has the channels

| SU4 representation; SU2R dimension | Multiplicity in Sym² W |
|---|---:|
| 35;5 | 1 |
| 35;1 | 1 |
| 20-prime;5 | 1 |
| 20-prime;1 | 2 |
| 45;3 | 2 |
| 15;3 | 1 |
| 1;1 | 1 |

This follows from Sym²10=35+20-prime, exterior²10=45, 10 tensor6=45+15, and Sym²6=20-prime+1, combined with Sym²3=5+1 and exterior²3=3. The channel dimensions sum to666=36*37/2. If Q_R,alpha is the projection of H tensor H onto channel R with multiplicity alpha, the general neutral quartic is

\[
V_{H,4}^{\rm neutral}=\sum_R\sum_{\alpha,\beta}
 c^{R}_{\alpha\beta}\langle Q_{R,\alpha},Q_{R,\beta}\rangle,
\qquad c^R=(c^R)^\dagger.
\]

The five single channels contribute five real coefficients and the two multiplicity-two channels contribute two Hermitian2x2 matrices, eight more:13 in total. This is an irreducible-projector parametrisation; component Clebsch–Gordan matrices have not been tabulated in this pass. The independent charge-graded character computation verifies the same count.

Either stated symmetry choice supplies a finite scalar-potential space closed under symmetry-respecting dimension-four potential counterterms. Canonical scalar kinetic terms also require invariant wave-function counterterms/field redefinitions; fixed canonical normalisation does not mean their divergences vanish. Curved-space work additionally requires curvature-scalar and gravitational counterterms. The dimension-six flavour operators generate a larger EFT operator problem. Nothing here supplies that complete EFT basis, its full beta functions, or a quantisation of gravity.

## 6. Can the high scale be lowered without losing coefficient control?

Test a deliberately restricted family, keeping all IV quark/lepton mass inputs, light-neutrino matrix, u/v and phases fixed, but taking Mnu_D=k Mu for real0<k<=1. Then MR=k² MR_IV at the same matching scale. This is an algebraic stress test, not a low-to-high-scale Yukawa fit or a universal seesaw theorem.

For each epsilon=w²/Lambda², invert all four Yukawa matrices as before and require norms(Y1,Y2,Z1,Z2)<=sqrt(4pi). Also impose norm(f_Delta)<=sqrt(4pi) and MNmax<=Lambda. The implied lower bound is

\[
w\geq\max\left({M_{N,\max}\over\sqrt{4\pi}},
\sqrt{\epsilon}\,M_{N,\max}\right).
\]

The cutoff-saturating endpoint is only an infimum, not a well-separated EFT matching point. `repair_scale_V.py` saves all boundary matrices and a1001-point scan for epsilon=.1:

| epsilon | smallest allowed k / infimum | lower bound on w |
|---|---:|---:|
| .1, previous benchmark choice | .63328575 | 2.06981e14 GeV |
| .2, sensitivity probe | .26670320 | 5.19162e13 GeV |
| .3, sensitivity probe | k can approach0 | no positive bound from these conditions alone |

At epsilon=.1, reducing the Dirac neutrino mass much further forces Z1 beyond the declared norm limit. The lightest possible high-scale point within this family still has a gauge-threshold/reference ratio7.05745e21 and scale-slope ratio2.05030e22. Lowering w within that family does not solve the hierarchy problem.

The gauge calculation now treats the extra doublet at2001.9584 GeV: one-loop coefficients (bY,b2,b3)=(41/6,-19/6,-7) below that threshold and(7,-3,-7) above it. The matching is g4=g3, 1/gR²=1/gY²-2/(3g4²), as in IV. Within the declared domain w>=3M=6000 GeV, the gauge-only diagnostic requiring both mass-correction and logarithmic-derivative ratios<=10 gives

\[
6000\leq w\leq9620.19\ {\rm GeV}.
\]

The lower endpoint is our chosen domain restriction, not a physical lower bound. This interval has no overlap with the epsilon=.1 flavour/coefficient bound. At the original w=1e15 GeV, the heavy-gauge correction remains of order10^23 electroweak reference units.

At epsilon=.3, k=0 is only a limiting value and is not used as an invertible seesaw point. The absence of this particular lower bound is not evidence for a viable low-scale theory: it changes the earlier EFT expansion assumption, allows larger higher-operator uncertainty, and can move some neutrino states into regimes requiring new phenomenological checks. Complex flavour textures, protected approximate lepton number, other operator coefficients or extra fields could change the conclusion. None has been excluded here.

Nor has the6–9.6-TeV gauge-only interval been tested against heavy-vector searches or vector-leptoquark flavour constraints. It is a naturalness diagnostic interval, not an experimentally allowed window. Full Yukawa running and threshold matching remain essential before presenting any low-scale point as realistic.

## 7. What has improved and what remains

The present repair makes three concrete advances:

- A nonnegative gauge-invariant interaction removes the previous charged-mass obstruction while preserving the all-field classical vacuum theorem.
- A2-TeV extra-doublet benchmark restores Standard Model tree-level light-Higgs couplings and closes the excluded top-decay channel. Its own leading scalar threshold is moderate.
- The scalar counterterm problem is now specified as a complete finite-dimensional invariant space:7/46 coefficients with gauge symmetry alone, or5/26 with the stated perturbative phase selection rule. The mixed-portal basis is explicit and complete.

The high-scale hierarchy remains unresolved. The old five-coefficient potential and the new positive seed are not invariant under general quantum running. The next physics decision is the flavour/neutrino structure or a mechanism protecting the weak scale, accompanied by a full operator and RG treatment. Merely increasing the extra-Higgs mass does not answer that question. A full collider/flavour fit and quantum-corrected vacuum analysis are also outstanding.

All earlier files are retained. The scalar script's initial run stopped during its pre-computation integrity check because the older IV manifest had hashed its own unfinished output log. The completed historical log was verified by its final marker and snapshotted; all other historical hashes matched. The failed run and pre-fix helper are preserved. The corrected scalar run and the operator, scale and phase-selection runs completed; the negative hierarchy result is a physical screening outcome, not a code failure.

