# Benchmark and leading quantum corrections — 2026-09-18

The first mass-matched benchmark fails a charged-scalar collider screen. Independently, gauge loops generate a scalar portal absent from the proposed potential and expose an enormous sensitivity of the weak scale to the chosen high scale. These are negative results for the proposed dynamical model. They do not invalidate the earlier finite-geometry algebra or the classical vacuum theorem, and they do not exclude every possible flavour choice or enlarged action.

The definitions of fields and the original action are in DYNAMICAL_MODEL_2026-09-18.md. Preregistration, including supplementary checks and a script-defect record, is in RESULTS_2026-09-18_benchmark_IV.md. The Higgs mass, family count, gauge connections and input fermion data are supplied, not predicted. All calculations are reproducible from scripts/benchmark_*_IV.py and results/benchmark_IV_*.

## 1. What was actually tested

This is a leading-order weak-scale mass-matching and phenomenological screen, followed by leading heavy-particle quantum corrections. It is not a full renormalisation-group fit from the weak scale to the Pati–Salam scale. A tree-level point already excluded by a necessary collider test is not promoted to a precision fit.

We keep the independent 80-real-scalar field content and the previously chosen nonnegative V_new. Fix

\[
v_{\rm EW}=\sqrt{2(u^2+v^2)}=246.22\ {\rm GeV},\quad v/u=0.02,
\quad w=10^{15}\ {\rm GeV},\quad \Lambda=\sqrt{10}\,w,
\]
\[
\lambda_H=\kappa=0.2,\quad \eta=0.2w^2,\quad \lambda_d=2,
\quad f_S=0.
\]

Only rho is fitted, to make the lighter CP-even neutral scalar 125.20 GeV. This is a fixed-edition experimental input, not a Higgs-mass prediction. [PDG2025 gauge/Higgs table](https://pdg.lbl.gov/2025/tables/rpp2025-sum-gauge-higgs-bosons.pdf).

The common-scale effective running masses at mu=MZ, in GeV, are up=(0.00123,0.620,168.26), down=(0.00267,0.05316,2.839), charged leptons=(0.00048307,0.101766,1.72856). Low-scale gauge inputs are (g3,g2,gY)=(1.2104,0.65100,0.357254). These are the full-SM MZ rows of Huang–Zhou Tables2,3,5, used here as leading matching inputs; the new scalar thresholds are not part of their extraction. [Primary calculation](https://arxiv.org/html/2009.04851).

Representative quark angles are s12=.225,s23=.041,s13=.0037,delta=1.20 radians. We choose Mu=diag(mu,mc,mt), Md=V_CKM diag(md,ms,mb), Me diagonal and Mnu_D=Mu, with right-handed quark mixing equal to the identity. The last two choices are model assumptions; in particular, the Dirac neutrino matrix is not measured. The standard mixing convention is that of the [PDG2025 CKM review](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-ckm-matrix.pdf).

For the light-neutrino example we choose normal ordering, m1=.01 eV, dm21²=7.49e-5 eV², dm31²=2.459e-3 eV², sin²(theta12,theta23,theta13)=(.307,.561,.02195), delta=177 degrees and zero Majorana phases. This is a representative oscillation-compatible input set; the absolute mass and Majorana phases are assumed. [PDG2025 neutrino review](https://pdgweb.lbl.gov/2025/reviews/rpp2025-rev-neutrino-mixing.pdf).

## 2. A structural charged-scalar constraint

Set f²=u²+v². With the trace kinetic term used in the action, neutral real fluctuations are delta phi_ii=h_i/sqrt(2). At fixed H0 the exact CP-even squared-mass matrix is

\[
M_{\rm even}^2=\begin{pmatrix}
4\rho u^2+\lambda_d v^2&\lambda_d uv\\
\lambda_d uv&4\rho v^2+\lambda_d u^2
\end{pmatrix}.
\]

There is one physical CP-odd scalar, m_A²=lambda_d f², and one charged complex scalar, m_C²=2rho f²; the other three bidoublet directions are electroweak Goldstones. For a unit CP-even eigenvector r, the coupling to weak vector bosons relative to the Standard Model is kappa_V=(u r1+v r2)/f. Directly,

\[
m_h^2-m_C^2\kappa_V^2
=2\rho(ur_1-vr_2)^2+\lambda_d(vr_1+ur_2)^2\geq0.
\]

Thus a 125.20-GeV neutral state with |kappa_V|>=.95 requires m_C<=131.79 GeV in this hierarchy limit. The .95 threshold is our screening choice, not a quoted experimental confidence interval. This applies to either CP-even eigenstate, provided its vector coupling meets that condition. It prevents decoupling the charged scalar while retaining that Higgs state within this particular positive-square potential. It does not alone exclude every possible light charged scalar.

`benchmark_tree_IV.py` derives the full 8x8 canonical Hessian from the polynomial potential and verifies the displayed identity exactly, with zero symbolic residual (B1 PASS). `benchmark_hierarchy_IV.py` verifies finite-w mixing: the exact charged eigenvalue is 2rho f²+rho b²w², with b=(u²-v²)/w². Its relative correction at the benchmark is 1.51318e-26. The neutral radial-H mixing entry is -4rho u b w, with H-radial diagonal 4lambda_H w²+4rho b²w². The Schur-complement bound on the light neutral squared-mass shift is 9.30874e-48 GeV², or 5.93858e-52 relative. The hierarchy approximation cannot rescue the collider result.

## 3. What the parameter choice achieves

`benchmark_tree_IV.py`, results/benchmark_IV_tree.json:

| Quantity | Result |
|---|---:|
| u, v | 174.0690, 3.48138 GeV |
| rho | 0.1294016554 |
| b | 3.02879e-26 |
| neutral CP-even masses | 125.20, 246.2499 GeV |
| CP-odd mass | 246.22 GeV |
| charged mass | 88.57135 GeV |
| light-state kappa_V | 0.9988973 |
| norms of Y1, Y2 | 0.966721, 0.00465750 |
| norms of Z1, Z2 | 0.00128070, 0.0640349 |
| norm of f_Delta | 1.63204 |

With xq=-epsilon/4, xl=3epsilon/4 and epsilon=.1, invert the existing Yukawa map by first setting

\[
Y_{q1}=(uM_u-vM_d)/(u^2-v^2),\quad
Y_{q2}=(uM_d-vM_u)/(u^2-v^2),
\]

and the corresponding lepton expressions. Then Zi=(Yli-Yqi)/epsilon and Yi=(3Yqi+Yli)/4. The maximum relative mass reconstruction residual is 1.305e-16; both mixing matrices are unitary to 3.834e-16 or better. The modest coefficients show that the earlier algebraic freedom can reproduce this set of mass inputs without immediately requiring enormous Wilson coefficients. It is not a prediction of those inputs.

Define mnu=U* diag(mi) U† and MR=-Mnu_D^T mnu^-1 Mnu_D, with MR=w f_Delta by convention. A 90-digit calculation gives heavy Majorana masses

\[
M_N=(1.27631\times10^5,\ 1.18151\times10^{10},\ 1.63204\times10^{15})\ {\rm GeV}.
\]

The light masses are (.01000,.013225,.050587) eV. The seesaw reconstruction residual is 1.177e-91; the Takagi residual is 2.236e-91. These tiny residuals certify an algebraic construction, not experimental precision. The heavy-light mixing norm is 1.08002e-8. All heavy masses lie below the chosen cutoff, but the largest is only about a factor two below it. No complete higher-operator error bound follows.

B2 passes its specified coefficient-size screen: all displayed quartics <4pi and Yukawa/Wilson spectral norms <sqrt(4pi). This does not establish partial-wave unitarity, perturbativity throughout the full scale interval, absence of Landau poles or a controlled full UV completion. No full Yukawa running has been performed; MR/f_Delta and subsequent neutrino-loop numbers are conditional one-scale constructions.

## 4. Why the benchmark fails phenomenology

Let x=phi01, y=conjugate(phi10). To leading order the physical charged field is H+=(u x+v y)/f and the Goldstone is proportional to v x-u y. The original phi and tilde-phi Yukawa vertices therefore give, in the chosen quark mass basis,

\[
C_R={A D_u-BV D_d\over f},\qquad
C_L={B D_u V-A D_d\over f},\qquad
A={u^2+v^2\over u^2-v^2},\quad B={2uv\over u^2-v^2}.
\]

Here the convention is -H+ bar(u)(C_L P_L+C_R P_R)d+h.c. The light-neutrino/charged-lepton vertex is C_Rl=(A Mnu_D-B Me)/f before the light-neutrino unitary rotation. Its inclusive norm is unaffected by that rotation. These are derived vertices of this model, not borrowed type-I/type-II two-Higgs-doublet relations. The top-sized entry of Mnu_D makes H+ -> tau nu dominant for the selected flavour point.

The leading two-body calculation uses running masses in the vertices and mt=172.5,mb=4.8,MW=80.379 GeV in top phase space. It includes finite mb and interference in top decay, all accessible charged-scalar quark channels, and the lepton channels with physical lepton phase space. Heavy-neutrino and scalar two-body channels are closed. The top W width is the leading GF formula summed over down flavours; higher-order QCD corrections are not fitted.

| Quantity | `benchmark_tree_IV.py` |
|---|---:|
| Gamma(t -> b H+) | 0.872047 GeV |
| Gamma(t -> W + down flavours) | 1.480684 GeV |
| BR(t -> b H+) | 0.370653 |
| total charged-scalar two-body width | 1.645812 GeV |
| BR(H+ -> tau nu), two-body approximation | 0.999946 |
| product branching fraction | 0.370633 |

ATLAS reports 95%-CL product limits between .0027 and .0002 over charged masses 80–160 GeV, assuming the SM top-pair production cross section. Our 88.57-GeV point exceeds even the weakest bound by **137.27**. [ATLAS primary paper, arXiv:2412.17584](https://arxiv.org/abs/2412.17584).

This is a decisive failure of the frozen screening criterion, not a new detector-likelihood recast. Off-shell and loop-induced charged-scalar decays are omitted from the leading width estimate. Neutral-Higgs couplings also raise problems: the benchmark gives bottom and tau coupling ratios -1.78158 and -3.57286, despite kappa_V near one. A vector-coupling check alone was never a full Higgs-signal fit. We have not assigned a separate likelihood or confidence level to those ratios.

This result excludes the chosen benchmark at the stated screening level. We have not proved that every right-handed flavour rotation, neutrino Dirac matrix or coefficient point in the entire action family is experimentally excluded. The mass inequality is the broader result; a global collider/flavour exclusion would require further work.

## 5. Leading gauge quantum correction

For a useful independent hierarchy diagnostic, evolve the gauge couplings using the two-complex-doublet one-loop coefficients (bY,b2,b3)=(7,-3,-7), derived from the declared light representations in `benchmark_loops_IV.py`. Right-handed neutrinos are gauge singlets below w. Use

\[
g_i^{-2}(w)=g_i^{-2}(M_Z)-{b_i\over8\pi^2}\ln(w/M_Z),
\quad g_4=g_3(w),\quad {1\over g_R^2}={1\over g_Y^2}-{2\over3g_4^2}.
\]

This is a step-threshold approximation with the two doublets active from MZ and high-scale charged fields decoupled at w; nondegenerate threshold corrections are not included. No grand-unification condition is imposed. It gives (g4,gL,gR,gY)=(.546805,.534489,.582869,.439666).

With generators tr(Ta Tb)=delta_ab/2 and canonical vector kinetic terms, the mass matrix is twice the real Gram matrix of scalar gauge variations. At phi=0,H=H0 the heavy spectrum is

\[
6\times M_X^2=g_4^2w^2,\quad 2\times M_{W_R}^2=g_R^2w^2,
\quad 1\times M_{Z_R}^2=(3g_4^2+2g_R^2)w^2.
\]

The notation denotes degeneracies, not multiplication of one mass by the degeneracy. There are twelve massless vectors at this stage. The numerical masses are (5.46805e14,5.82869e14,1.25557e15) GeV. The saved 21x21 matrix agrees with this spectrum to 2.22045e-16 in units of w².

For p=tr(phi†phi), first-order heavy squared-mass shifts are zero for X, (gR²/2)p for each WR and [gR^4/(3g4²+2gR²)]p for ZR. These follow from degenerate eigenspace projections of the full mass matrix; two inequivalent phi orientations give the same coefficients. Direct small-background eigenvalue differences agree within 1.112e-8 for the saved dimensionless step.

Use the MSbar Landau-gauge vector potential

\[
V_{1g}={3\over64\pi^2}\sum_a M_a^4
 [\ln(M_a^2/\mu^2)-5/6].
\]

The convention and the Weyl-fermion constant 3/2 used below are those of [Martin, one-loop terms in the general effective potential](https://arxiv.org/html/hep-ph/0111209).

Writing D=3g4²+2gR², the induced coefficient of p is

\[
\delta m_{\phi,g}^2={3g_R^4w^2\over32\pi^2}
\left[\ln{g_R^2w^2\over\mu^2}
+\ln{Dw^2\over\mu^2}-{2\over3}\right].
\]

At mu=w, `benchmark_loops_IV.py` gives

\[
\delta m_{\phi,g}^2=-1.41549\times10^{27}\ {\rm GeV}^2,
\quad {|\delta m_{\phi,g}^2|\over m_h^2/2}=1.80604\times10^{23}.
\]

An 80-digit differentiation of the full heavy vector spectrum agrees with the analytic coefficient -0.00141548684738 w² to the saved double-precision output (printed residual zero). Varying mu/w=(.5,1,2) gives delta m²=(+1.62429,-1.41549,-4.45526)e27 GeV². The sign change illustrates why this finite contribution is not a physical pole-mass prediction or proof of a tachyon.

At fixed couplings its logarithmic scale derivative is -3gR^4 w²/(8pi²)=-4.38546e27 GeV²; divided by m_h²/2 this is 5.59547e23. At the chosen subtraction scale, maintaining an electroweak-sized coefficient entails cancellations at roughly the 5.54e-24 relative level in this diagnostic. Counterterms can arrange them. No protective symmetry or mechanism in this action explains them. Our preregistered no-large-cancellation criterion fails; this is a naturalness assessment, not an experimental exclusion or a scheme-independent fine-tuning observable.

## 6. A new operator is required

The stronger structural result concerns the logarithmic divergence. For a general H=Delta+S background, the SU2_R action has Casimir two on Delta and zero on S. Since the phi contribution to the right-right vector mass block is (gR² p/2)delta_ab,

\[
\left.\operatorname{Tr}(M_V^4)\right|_{H^2\phi^2}
=4g_R^4\,\|\Delta\|^2\,\operatorname{tr}P.
\]

`benchmark_loops_IV.py` verifies the Casimir identity on all 72 real H basis vectors and their entire bilinear Gram matrix, residual zero. At S=0 this becomes 4gR^4 t p. The explicit coefficient at the benchmark is .4616832049 for both saved phi orientations, while tr(PR) is respectively one and zero in unit backgrounds.

The original potential's only mixed quartic is -2rho b tr(PR). It cannot absorb this independent operator by renormalising its existing parameters. The term required globally is p||Delta||²=p(t-||S||²), rather than a claim of only p*t on every background. A mass counterterm proportional to p can cancel a number at one fixed H background but cannot cancel this quartic functional dependence for arbitrary H.

Consequently the restricted positive-square potential is not closed under gauge renormalisation. A consistent EFT must add at least this independent portal counterterm, and generally all other symmetry-allowed operators at its chosen order. This calculation does not enumerate the full basis. New coefficients require matching conditions; the original classical sum-of-squares vacuum proof does not establish stability of their quantum-corrected potential. Renormalising the action is possible, but quantum predictivity does not follow from the original five-coefficient ansatz.

## 7. Conditional heavy-neutrino contribution

In the Takagi basis T^T MR T=diag(Mi), take YD=(Mnu_D/f)T and follow the neutral radial background phi=sqrt(p)diag(u,v)/f with H fixed. At leading order,

\[
\delta m_{\phi,N}^2=-{1\over8\pi^2}\sum_i M_i^2(Y_D^\dagger Y_D)_{ii}
[\ln(M_i^2/\mu^2)-1].
\]

The script derives the coefficient independently from the exact one-family eigenvalue of [[0,y sqrt(p)],[y sqrt(p),M]] and the Majorana/Weyl effective potential; the symbolic difference vanishes. For the constructed flavour point, the weights are (6.26822e-11,1.62175e-5,.933993). At the common scale mu=w the contributions are (.602165,6.79320e14,6.40718e26) GeV². Their sum is 6.40718e26 GeV², or 8.17501e22 times m_h²/2.

These numbers are conditional on using the specified one-scale Dirac and Majorana matrices at that scale; full threshold-by-threshold Yukawa running was not performed. This limitation is particularly relevant across the large neutrino mass hierarchy. The individually evaluated mu=Mi threshold terms are also saved but must not be added as if already evolved to a common scale. No cancellation among gauge, neutrino and omitted scalar contributions is claimed, and no complete one-loop vacuum or pole spectrum is reported.

## 8. Consequence for the programme

Three separate conclusions survive:

1. The finite-geometry/core algebra and the classical existence/stability proof retain their previously stated domains.
2. The chosen action can match representative fermion masses with moderate algebraic coefficients, but this particular benchmark fails collider screening; a viable realistic point has not been demonstrated.
3. The restricted scalar potential needs additional quantum counterterms. Its chosen high scale also produces an unprotected weak-scale hierarchy. Merely fitting tree masses does not solve either problem.

The next action-building step is therefore a renormalisation-closed scalar/EFT operator basis with independent matching coefficients, followed by a vacuum and spectrum analysis that allows unwanted scalar masses to separate from the observed Higgs mass. A protective explanation or an explicit acceptance and accounting of tuning is separately needed for the hierarchy. Neither repair has been silently added in this test. Flavour constraints, full RG evolution, pole matching, vacuum lifetime and gravitational quantum consistency remain open.

All work stays in this research workplan; there is no promotion to the manuscript or canon. The successful main tree and loop runs are preserved. A supplementary hierarchy script initially used structural rather than algebraic equality for a factorised SymPy expression; its run1 failure and script copy are retained, and the corrected run2 passes without changing the model or predictions.
