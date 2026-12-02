# Low-scale neutrinos and the full-model obstruction — 2026-09-18

Pass VI constructs a low-scale neutrino mass pattern with the existing fields and then finds why this particular embedding is not yet viable. The construction removes the need for an enormous Majorana scale imposed by the earlier proportional-Dirac ansatz. It does not remove the need for a coherent flavour sector.

The frozen criteria and outcomes are in `RESULTS_2026-09-18_neutrinos_VI.md`. Numerical claims here are from `scripts/neutrinos_VI.py` and `scripts/flavour_symmetry_VI.py`, whose full printed logs are `results/neutrinos_VI_run1_output.txt` and `results/flavour_symmetry_VI_run1_output.txt`. Original IV/V inputs are retained except for the explicitly specified neutrino matrices, unmeasured Majorana phases and breaking scale. No prior paper or result has been edited.

## A constructive leading-seesaw solution

Use three right-handed neutrinos already present in the three input families. In GeV let

MR = [[0,0,M],[0,M0,0],[M,0,0]],    MD = (e,f,d),
M=M0=3000,    d=(0,0,108)^T,    w=8000,    epsilon=.1.

Then

mnu = -MD MR^{-1} MD^T = -(e d^T+d e^T)/M - f f^T/M0.

The desired light mass matrix is mnu=U* diag(m1,m2,m3) U^dagger. The earlier light masses and mixing angles/Dirac phase are retained, but the two unknown Majorana phases are fitted. Write U=V diag(exp(i alpha_i/2)), with alpha3=0. The equation

(mnu^{-1})_tau,tau = sum_i V_tau,i^2 exp(i alpha_i)/mi = 0

is a complex triangle problem. The side lengths from the specified mixing inputs are 24.6637914972,24.4989575748 and8.4877080872 inverse eV, satisfying the strict triangle inequalities. Choosing the positive opening gives alpha=(-100.0490413782,98.2706802411,0) degrees. The relative triangle residual is 1.52325823415e-91 (`neutrinos_VI.py`).

Since mnu is invertible, the tau,tau cofactor vanishes if and only if its upper 2x2 minor vanishes. Call that block A. For A_ee nonzero choose

f_e=sqrt(-M0 A_ee),   f_mu=-M0 A_e,mu/f_e,   f_tau=0,
e_e=-M mnu_e,tau/108,   e_mu=-M mnu_mu,tau/108,
e_tau=-M mnu_tau,tau/(2*108).

The rank-one identity A_ee A_mu,mu=A_e,mu^2 proves that -ff^T/M0 reproduces A. The symmetric ed^T term then reproduces exactly its tau row and column. This proves the construction, beyond a numerical search. The nonzero branch choices are saved at 90 digits in `results/neutrinos_VI_high_precision.json`.

The calculated relative leading-seesaw residual is 2.22227142406e-91. The small-column norms are 8.14449214900e-10 and3.00079504242e-4 GeV. There is no numerical claim that these small values are explained by the full PS theory (`neutrinos_VI.py`).

The full symmetric6x6 matrix [[0,MD],[MD^T,MR]] is independently Takagi-diagonalised at 90 digits, with relative residual 6.06514021391e-77. Its light masses are(.00999680502809,.01321942661537,.05055844710423) eV, versus leading targets(.01,.01322497637049,.05058655947977) eV. The largest relative change is .000555728158362, or0.0555728%. The heavy masses are(3000.00000000003,3001.94337055181,3001.94337055183) GeV (`neutrinos_VI.py`). An exact fit of full charged-current mixing and oscillation observables has not been performed.

Using the earlier flavour inversion, the operator norms of (Y1,Y2,Z1,Z2,f_Delta) are(.880139896035,.00294251202846,3.46195685430,.00915992695470,.375), below the chosen sqrt(4pi)=3.54490770181 screen. The old charged masses and new Dirac matrix reconstruct with maximum absolute Frobenius residual 2.84217538336e-14 GeV. The cutoff is 25298.2212813 GeV, above the heavy states (`neutrinos_VI.py`). This establishes a fixed-scale EFT construction; the proximity of Z1 to the chosen ceiling is not a proof of good higher-order convergence. Running all Yukawa/Wilson matrices and completing the dimension-six operator basis remain open.

## What the isolated symmetry does and does not protect

Set e=f=0 exactly. Assign charge+1 to all SM leptons and charge(-1,0,+1) to the three right-handed neutrinos; the low-energy Higgs is neutral. The large third-column Dirac coupling, the MR_13 entry and MR_22 entry all preserve this U(1). In the left-handed 6-state basis the charge is diag(1,1,1,1,0,-1), and Q^T M+M Q=0 exactly (`flavour_symmetry_VI.py`, residual 0).

The exact characteristic polynomial is x^3(x-3000)(x^2-9011664). Therefore the symmetry-limit spectrum has three zero modes, a decoupled Majorana state at 3000 GeV, and two opposite signed eigenvalues with magnitude sqrt(3000^2+108^2), which form one Dirac state (`neutrinos_VI.py`). Nonzero masses arise only after adding the small symmetry-breaking columns within this subsystem. Perturbative lepton-number selection in this subsystem is the relevant claim; no nonperturbative anomaly-free global symmetry is claimed.

For the full fixed PS embedding, one cannot assign a new independent family charge to the neutrino component alone. Consider Hermitian family generators QL and QR commuting with the PS gauge action, a neutral bidoublet, neutral vacuum expectation values, and fixed coefficient matrices. Necessary conditions from charged quark masses are

QL Mu=Mu QR,    QL Md=Md QR.

Put Mu=D_u with positive distinct entries. The first equation and its adjoint imply [QL,D_u^2]=[QR,D_u^2]=0, hence both generators are diagonal; the first equation then sets their diagonal entries equal. Write Md=V_CKM D_d. Since QR is diagonal it commutes with D_d, so QL V_CKM=V_CKM QR. Thus (q_i-q_j)V_ij=0. For the retained CKM pattern its nonzero entries connect every family, so QL=QR=qI. This is an analytic commutant proof.

The neutral Majorana condition QR^T MR+MR QR=0 becomes2q MR=0. Since MR is nonzero, q=0. Numerical real constraint ranks are 17 and18 on 18 Hermitian-charge variables, respectively. The last charged singular value is 2.97577815658e-17, the smallest nonzero one is .00100412458592, and the smallest value after adding MR is .00345360540342 (rank tolerance 1e-10). The charged null-vector overlap with the common charge is .9999999999999998 (`flavour_symmetry_VI.py`).

Consequently this class of exact unbroken family symmetries does not protect the proposed cancellation in the complete fixed theory. A common H phase with compensating common fermion phase, as discussed in V, cannot supply the different family charges of the pair; a family-independent gauge compensation does not alter that difference. This statement does not exclude approximate symmetries with explicitly tracked quark spurions, different flavour textures, discrete protection or extended field content. It also does not compute the size or loop order of a radiatively induced neutrino mass. Such a calculation must use the complete chosen interactions and counterterms.

## Mixing and conditional quantum corrections

Theta=MD MR^{-1} and eta=Theta Theta^dagger/2 give eta_tau,tau=.000648. Half of the exact heavy-state projector is .000647161278982 in that entry (`neutrinos_VI.py`). The indicative comparison value8.9e-4 is the95%-CL tau upper bound in the general-heavy-neutrino fit of [Blennow et al., Table 6 and Eq. 54](https://arxiv.org/html/2306.01040). That fit does not include our extra gauge/scalar states; its preferred electron interval and correlations are not being fitted here. Passing this one upper-bound screen is not a global experimental acceptance.

With fEW=vEW/sqrt2 and TR^T MR TR=diag(Mi), define YD=(MD/fEW)TR. The conditional MSbar heavy-neutrino contribution to the light-doublet mass coefficient is the same diagnostic used in IV:

delta m1^2_N = -sum_i Mi^2 (YD^dagger YD)_ii [log(Mi^2/mu^2)-1]/(8 pi^2).

The reference magnitude is mh^2/2=7837.52 GeV^2. The normalized coefficient and its derivative with respect to log(mu), at fixed couplings, are:

| Contribution and scale | delta m1^2 in GeV^2 | absolute coefficient/reference | absolute derivative/reference |
|---|---:|---:|---:|
| Heavy neutrinos, mu=8000 GeV |129902.829403|16.5744813924|11.1927025744|
| Heavy neutrinos, mu=3000 GeV |43861.5151404|5.59635128719|11.1927025744|
| Heavy gauge bosons, mu=w=8000 GeV |−19469.0787843|2.48408664786|6.85939792910|

All entries are printed by `neutrinos_VI.py`. The gauge calculation retains V's one-loop gauge running with its heavy-doublet threshold. The chosen neutrino point misses the frozen requirement that both coefficient and derivative ratios be at most10. Moving the subtraction scale reduces a finite coefficient but leaves that derivative screen failed. This is a declared hierarchy diagnostic, not an observable exclusion or a pole-mass calculation. No cancellation between sectors is used to pass it, and no total quantum-corrected vacuum is claimed.

Lowering w also calls for a new full scalar-spectrum and mixing evaluation if a viable flavour point is found. The positive-potential proof of V survives positive parameters, but its fixed-H physical scalar fit has not been repeated with all 80 modes at this lower scale. The present flavour exclusion already prevents promoting this point as realistic.

## A decisive rare-kaon screen for the retained alignment

In the saved charged-fermion basis the left/right down-quark–charged-lepton rotations are L=V_CKM^dagger and R=I. We evaluate the vector-leptoquark width using [Iguro et al., Eq(B.1)](https://arxiv.org/html/2103.11889), with couplings g4 L/sqrt2 and g4 R/sqrt2 and our mass relation MX=g4 w. Their Eq(2.21) supplies a normalization cross-check. Both charge assignments are included exactly once. The experimental comparison is the4.7e-12 upper limit at 90% confidence from [E871](https://arxiv.org/abs/hep-ex/9811038).

At w=8000 GeV, g4=.962591943697 and MX=7700.73554958 GeV. The summed branching estimate is .00305802146176, or650642864.204 times that limit . It scales as w^{-4}, because the gauge coupling cancels between four vertex factors and MX^4. The corresponding lower bound for this alignment is w>1277690.46784 GeV. The earlier gauge-only hierarchy interval is 6000–9620.19198632 GeV, so there is no overlap (`flavour_symmetry_VI.py`).

The two width terms are 9.30538354019e-10 and.00305802053122. Doubling w gives the exact ratio .0625. Setting both rotation matrices to identity at w=1 PeV gives1.32051289420e-11, close to the published approximate1.4e-11 normalization (`flavour_symmetry_VI.py`). Full complex amplitudes and couplings are saved in `results/neutrinos_VI_kaon.json` and `results/neutrinos_VI_kaon_couplings.npz`.

This is a leading flavour-specific estimate without scalar-operator QCD running or cancellations against other exchanges. It is already incompatible by a very large margin within that stated screen. It is not a universal lower bound for arbitrary leptoquark rotations or models with vectorlike matter. The source's vectorlike benchmark and historical flavour-anomaly motivation are not adopted here.

## What follows for the programme

The constructive result matters: the previous enormous scale was not forced by the light neutrino masses alone. A general three-singlet texture can give the chosen light spectrum at low scale with the original field count and finite EFT coefficients. The previous proportional-Dirac lower bound remains correct within its stated restricted family.

The complete candidate still fails the retained rare-decay alignment and lacks the demonstrated full-model protection needed to regard its tiny neutrino parameters as technically natural. The next useful calculation is a joint flavour construction: vary the physical quark–lepton rotations, identify a symmetry/spurion assignment compatible with charged masses, and calculate radiative breaking of that assignment. Suppressing one kaon amplitude alone would not be sufficient; other rare meson/lepton processes and the full scalar Yukawa structure must be included. If the existing multiplets cannot achieve that, an explicit field extension would be a separate model assumption with a new action and anomaly audit.

No promotion is proposed for a realistic dynamical theory. The analytic matrix construction and the restricted-family symmetry obstruction are reviewable mathematical results. The phenomenological screen and the one-loop coefficients have the approximations stated above. Complete renormalisation, the full dimension-six EFT and a quantum-corrected viable vacuum remain unfinished.

