# A concrete classical dynamical model — 2026-09-18

Research proposal III. This note fixes fields, an action and a vacuum in one model. It contains a proved classical vacuum result for a newly chosen effective potential. It is not a derivation of that potential from the spectral action, a realistic parameter fit, or a quantum completion. The existing finite-geometry manuscript is unchanged. All frozen tests, outputs and failures are recorded in RESULTS_2026-09-18_dynamics_III.md.

## 1. What is being chosen

Work on a four-dimensional Lorentzian spin spacetime, with signature (+---), in units hbar=c=1. Choose the curvature convention in which the displayed Einstein term has the conventional positive-energy graviton sign. The gauge Lie algebra is su(4)+su(2)_L+su(2)_R; this note works with its simply connected covering group SU(4) x SU(2)_L x SU(2)_R. A quotient by a common centre and its global bundle/topological consequences require separate specification before nonperturbative claims.

The independent dynamical fields are:

| Field | Representation / role | Independent components |
|---|---|---|
| g_mu nu | Spacetime metric | Subject to diffeomorphism constraints |
| A4, AL, AR | Pati–Salam gauge connections | 15+3+3 gauge generators |
| phi | Complex (1,2,2) bidoublet | 8 real scalar coordinates |
| H=Delta+S | Complex symmetric matrix on C4 tensor C2_R | 72 real scalar coordinates |
| Delta | (10,1,3) | 60 real coordinates |
| S | (6,1,1) | 12 real coordinates |
| F_L, F_R | (4,2,1) and (4,1,2) Weyl fermions | N_f=3 families, chosen as input |

The complex-conjugate convention for H gives the same real field space; here H is the upper particle–antiparticle block. All 80 scalar coordinates fluctuate independently. Rank one will be a property of the vacuum, not a constraint on the fields. We do not impose a left/right parity symmetry and do not include a left-handed Majorana scalar.

No new dynamical observer or spatial-axis field appears in this model. The finite tensors are used as fixed representation data, and the action below has no explicit framed-observer dependence. This is a choice for the effective model. It does not prove that changing the framed observer in the original metric construction is always a gauge transformation, nor that the action follows from the metric alone.

## 2. Representations and covariant derivatives

For V=U4 tensor UR,

\[
\phi\longmapsto U_L\phi U_R^\dagger,\qquad H\longmapsto VHV^T.
\]

Writing indices as (I,a), I=1,...,4 and a=up,down, define

\[
S_{Ia,Jb}=\frac12(H_{Ia,Jb}-H_{Ib,Ja}),\qquad \Delta=H-S.
\]

Because H is symmetric in its combined indices, S is antisymmetric in colour and in weak indices separately; Delta is symmetric in each. The two projections are orthogonal for the Frobenius inner product. Exact projection ranks are 12 and 60 real (`dynamics_covariance_III.py`).

Use anti-Hermitian connections A_r=-i g_r A_r^a T_r^a, with Hermitian generators normalised by tr(T_r^a T_r^b)=delta_ab/2. Then

\[
D_\mu\phi=\partial_\mu\phi+A_{L\mu}\phi-\phi A_{R\mu},
\]
\[
D_\mu H=\partial_\mu H+A_{E\mu}H+HA_{E\mu}^T,
\qquad A_E=A_4\otimes1_2+1_4\otimes A_R.
\]

The fermionic derivatives carry the spin connection and the corresponding colour/weak connection. Define

\[
G=HH^\dagger,\quad t=\mathrm{tr}G,\quad q=\mathrm{tr}G^2,
\quad P=\phi^\dagger\phi,
\quad R_H=\mathrm{tr}_{\mathrm{colour}}G,
\quad K_c=\mathrm{tr}_{\mathrm{weak}}G.
\]

R_H transforms by UR conjugation and K_c by U4 conjugation. These are ordinary partial traces, with no normalising division. They satisfy tr R_H=tr K_c=t. All field maps and the Delta/S projections intertwine the 21 infinitesimal gauge generators exactly.

## 3. The complete action for the declared classical truncation

Take

\[
S=\int d^4x\sqrt{-g}\left[
\frac{M_P^2}{2}\mathcal R-\Lambda_0
-\frac14\sum_{r=4,L,R} F^a_{r\mu\nu}F_r^{a\mu\nu}
+\mathrm{tr}(D_\mu\phi)^\dagger D^\mu\phi
+\mathrm{tr}(D_\mu H)^\dagger D^\mu H
-V(\phi,H)\right]+S_F.
\]

The gauge couplings are included in F and the covariant derivatives. The positive trace scalar metrics are choices of normalisation; rescaling fields transfers constants into the potential and Yukawa coefficients. Curvature-scalar couplings and higher-curvature terms are set to zero in this classical truncation. Their absence is not protected against quantum corrections. Lambda_0 is an independent cosmological-constant parameter; choosing Lambda_0=0 gives a Minkowski vacuum for the nonnegative potential below.

For the fermions use the corrected reading-(6,6) prescription,

\[
S_F=\frac12\int d^4x\sqrt{-g}\,
\widetilde\Psi^T C_{\mathrm{tot}}^\dagger\beta_{\mathrm{tot}}
\left(i\gamma^\mu\nabla^{\mathrm{gauge}}_\mu
+\chi_M\otimes D_L(\phi,H)\right)\widetilde\Psi.
\]

The coefficients of the positive-total-chirality field tilde-Psi are independent Grassmann generators; no substitution tilde-Psi=(1+J)Psi_p is made. The conventional common sign of the fermionic action is chosen consistently with its particle kinetic term. The matrix conditions are those proved in core proofs II: J_tot=C_tot K=J_M tensor (J_F chi_F), beta_tot=beta_M tensor (chi_- chi_F), and D_L=chi_- D_E. Minimal gauge coupling commutes with the real structure, grading and fundamental symmetry in the required way. Therefore the earlier bilinear proof extends to the interacting classical operator. This statement does not define the quantum integration measure or prove unitarity.

Here is an explicit definition of D_E, so the Yukawa terms are not left implicit. In the particle sector write the colour/weak/family left-to-right map as Ycal. Let

\[
D_p=\begin{pmatrix}0&\mathcal Y\\\mathcal Y^\dagger&0\end{pmatrix},
\quad
D_E=\begin{pmatrix}D_p&\mathcal H_R\\
\mathcal H_R^\dagger&\overline{D_p}\end{pmatrix},
\]

where Hcal_R has only a right-to-conjugate-right block

\[
\mathcal H_R|_R=\Delta\otimes f_\Delta+S\otimes f_S,
\qquad f_\Delta^T=f_\Delta,\quad f_S^T=f_S.
\]

Both finite scalar tensors are symmetric in their combined spinor indices, so both family coefficients must be symmetric. They may be independent. No claim is made that this fixed field content exhausts the menu on a larger family space.

The renormalisable Dirac map is

\[
\mathcal Y_4=1_4\otimes\phi\otimes Y_1+
1_4\otimes\widetilde\phi\otimes Y_2,
\qquad\widetilde\phi=\epsilon_2\bar\phi\epsilon_2^{-1},
\quad\epsilon_2=\begin{pmatrix}0&1\\-1&0\end{pmatrix}.
\]

Y1,Y2 are arbitrary complex family matrices. This already specifies a classical gauge-invariant interacting model, but imposes unacceptable generic quark/lepton mass equalities. For the explicitly enlarged effective model in Section 7, replace it by

\[
\mathcal Y=\mathcal Y_4+\Lambda_{\rm EFT}^{-2}
\left(X_c\otimes\phi\otimes Z_1+
X_c\otimes\widetilde\phi\otimes Z_2\right),
\qquad X_c=K_c-\frac{t}{4}1_4.
\]

This displayed choice fixes the classical action, including its higher-dimensional scalar–fermion interactions. Z1,Z2 are new arbitrary complex family matrices; these terms are assumptions, not consequences of the linear inner-fluctuation calculation. This is a specified truncation, not the complete basis of all operators through dimension six. Quantum use would require counterterms and a power-counting prescription.

## 4. What happens if we keep the strict spectral potential

In the one-family unit-Yukawa normalisation, let D_E(phi,H) use the colour identity in the Dirac block and H in the Majorana block. Direct block multiplication gives

\[
\mathrm{Tr}D_E^2=16\,\mathrm{tr}P+2t,
\qquad
\mathrm{Tr}D_E^4=16\,\mathrm{tr}P^2+8\,\mathrm{tr}(PR_H)+2q.
\]

The dense exact certificate gives Tr D_E²=1162 and Tr D_E⁴=116622, with zero residual against these formulas (`dynamics_covariance_III.py`). These numbers only check the algebra at the saved point. The identity itself follows by multiplying the particle/antiparticle blocks: the pure Dirac term occurs in four colours and both charge-conjugate sectors, the pure Majorana term occurs twice, and the mixed paths supply the coefficient eight.

The potential with positive c2,c4 is

\[
V_{\rm sp}=c_4\mathrm{Tr}D_E^4-c_2\mathrm{Tr}D_E^2.
\]

At phi=0 its H part is 2c4 q-2c2 t. A rank-one candidate H0=w ell ell^T is stationary when w²=c2/(2c4). Choose ell=e4 tensor e_up. With Q=1-ell ell†, every perturbation Z=QZQ^T has no overlap with the occupied singular direction. Along it,

\[
V_{\rm sp}(H_0+\epsilon Z)
=V_{\rm sp}(H_0)-2c_2\epsilon^2\|Z\|^2+O(\epsilon^4).
\]

There are 28 complex, hence 56 real, such perturbations. Thus the desired high-scale candidate is a saddle, even before analysing bidoublet perturbations. The entire H Hessian has one positive, fifteen zero and fifty-six negative directions. Nine zeros are gauge directions; the remaining six are accidental flat directions of the H-only spectral expression at this saddle.

At fixed t, q>=t²/8, with equality for eight equal singular values, whereas rank one gives q=t². The positive spectral coefficient of q favours spreading the condensate rather than the rank-one vacuum. This explains the instability without relying on an optimisation scan. It is a result for this declared fundamental-H potential, not a theorem excluding every spectral model or every constrained scalar prescription.

At w=3,c4=1,c2=18 the exact coordinate Hessian eigenvalues are -72 (14), -144 (42), 0 (15), +144 (1). Coordinate normalisations differ between diagonal and off-diagonal H entries, so these numbers are not canonical particle masses. `dynamics_vacuum_III.py` saves the kinetic Gram matrix separately.

## 5. A new potential with an analytically controlled vacuum

Choose positive coefficients lambda_H,kappa,eta,rho,lambda_d, and real w>0,u>v>0. Define a=v², b=(u²-v²)/w², d=uv, and

\[
\begin{split}
V_{\rm new}={}&\lambda_H(t-w^2)^2+\kappa(t^2-q)+\eta\|S\|^2\\
&+\rho\|P-a1_2-bR_H\|^2+
\lambda_d|\det\phi-d|^2.
\end{split}
\]

All norms are Frobenius norms. H and phi have mass dimension one; eta,a,d,w² have dimension two; the remaining coefficients, including b, are dimensionless. Every term is gauge invariant and of degree at most four in the fields. The determinant is invariant because the weak gauge groups are SU(2), not U(2).

This is a constructive, independently chosen potential. In the H sector it changes the quartic combination to (lambda_H+kappa)t²-kappa q. In particular the coefficient of q is negative, unlike the strict spectral expression; the positive t² term keeps the whole combination bounded. Calling this a result of the unchanged spectral action would be incorrect. The large scale w, the small scales u,v and their hierarchy are put into the coefficients. No naturalness explanation has been found.

**Vacuum theorem.** For the stated strictly positive coefficients, all global minima are gauge-equivalent to

\[
H_0=w(e_4\otimes e_\uparrow)(e_4\otimes e_\uparrow)^T,
\qquad \phi_0=\operatorname{diag}(u,v).
\]

**Proof.** Let s_i be the nonnegative eigenvalues of HH†. Then

\[
t^2-q=2\sum_{i<j}s_i s_j\ge0.
\]

All five terms in V_new are nonnegative, and the displayed configuration makes them zero. Every minimum therefore satisfies t=w² and t²=q, so H is a nonzero symmetric rank-one matrix. A Takagi factorisation writes it as w zz^T for a unit vector z, with its phase absorbed in z. The condition S=0 says all 2x2 minors of the 4x2 reshaping of z vanish. Hence z=c tensor r is a Segre vector. SU(4) and SU(2)_R take c and r to the selected unit vectors, including the relevant phase; H becomes H0.

At H0, R_H=w² diag(1,0). The alignment square then requires phi†phi=diag(u²,v²). Thus phi=U diag(u,v) for U unitary. Its determinant condition gives det U=1, and SU(2)_L removes U. This proves a single gauge orbit of global minima; there is no additional physically distinct discrete minimum in this scalar configuration space.

The connected stabiliser of H0 is SU(3) x SU(2)_L x U(1)_Y, with Y=T3R+(B-L)/2. The joint stabiliser is SU(3) x U(1)_Q, Q=T3L+Y: the diagonal bidoublet is neutral. This statement concerns the Lie algebras/connected action, not a classification of residual discrete gauge groups. Neither the choice of the coordinate called e4 nor its colour orientation appears in V_new; these are gauge choices of the vacuum representative.

The H-only potential exhibits the Standard Model stabiliser, and the joint vacuum exhibits the electromagnetic stabiliser. These stabilisers do not prove a thermal two-stage phase transition. In particular the H-only extremum need not remain an extremum at phi=0 after the alignment term is restored.

## 6. Stability on the whole scalar space

Write h=delta H and p=delta phi at the vacuum, let Q=1-ell ell†, and b=(u²-v²)/w². The quadratic Taylor coefficient of V_new is

\[
\begin{split}
V^{(2)}={}&\lambda_H[2w\,\mathrm{Re}(h_{\ell\ell})]^2
+2\kappa w^2\|QhQ^T\|^2+\eta\|S(h)\|^2\\
&+\rho\|p^\dagger\phi_0+\phi_0^\dagger p
-b\,\mathrm{tr}_c(hH_0^\dagger+H_0h^\dagger)\|^2\\
&+\lambda_d|v p_{11}+u p_{22}|^2.
\end{split}
\]

This is a sum of positive squares for every parameter choice in the stated domain. To identify its kernel, the first three terms force h to be tangent to the fixed-norm Segre rank-one orbit: nine real gauge directions. Subtract such a gauge variation, leaving h=0. The fourth term then says p=K phi0 with K anti-Hermitian; the fifth says tr K=0. These are exactly the three SU(2)_L gauge directions. There are therefore exactly twelve null directions and no negative directions. The remaining 80-12=68 real scalar modes have strictly positive quadratic curvature. This is a tree-level local stability theorem, supplemented by the global-minimum argument above.

At w=3,u=2,v=1 and all five positive coefficients equal to one in the declared units, `dynamics_vacuum_III.py` gives exact Hessian rank 68 and gauge-orbit rank 12, with their nullspaces equal. The H-only positive potential has rank 63 and nine gauge zeros. Twelve independent polynomial expansions verify the assembled Hessian and zero gradient exactly. The gauge-boson mass Gram matrix has rank 12 and nullity 9; all nonzero eigenvalues are positive for positive gauge couplings.

The kinetic convention is L_kin=(Dq)^T G_kin(Dq) in real coordinates. Thus canonical scalar squared masses are the eigenvalues of (2G_kin)^(-1/2) Hess(V) (2G_kin)^(-1/2). The illustrative point gives a minimum positive eigenvalue about 0.48612 and maximum about 42.51934; twelve numerical zeros have residual below 1.1e-14. They are checks of the exact rank/positivity proof, not particle-mass predictions. At the joint vacuum twelve scalar directions are eaten by massive gauge bosons, leaving 68 physical scalar modes and nine massless gauge bosons (eight gluons and the photon).

These results do not yet prove a global Hamiltonian theorem for coupled gravity, nonlinear evolution, absence of all quantum instabilities, cosmological history, or agreement with particle masses.

## 7. Flavour: what the small field content can and cannot do

At phi0=diag(u,v), tilde-phi0=diag(v,u), the renormalisable Dirac map gives

\[
M_u=M_\nu=uY_1+vY_2,\qquad
M_d=M_e=vY_1+uY_2.
\]

Here M_nu denotes the neutrino Dirac matrix, not the observed light-neutrino Majorana matrix. No numerical seesaw fit is performed. These are equalities at the matching scale in this model, not equalities of measured low-energy masses. They make the minimal colour-singlet model unsuitable as a general realistic flavour theory. Keeping the 80-field content while removing these algebraic equalities requires extra operator coefficients; adding an independent (15,2,2) scalar is a different possible model, not done here.

For the displayed dimension-six extension,

\[
X_c(H_0)=w^2\operatorname{diag}(-1/4,-1/4,-1/4,3/4).
\]

Let x_q=-w²/(4 Lambda_EFT²), x_l=3w²/(4 Lambda_EFT²), and define K=[[u,v],[v,u]]. For each entry of the family matrices,

\[
\begin{pmatrix}M_u\\M_d\\M_\nu\\M_e\end{pmatrix}
=\begin{pmatrix}K&x_q K\\K&x_l K\end{pmatrix}
\begin{pmatrix}Y_1\\Y_2\\Z_1\\Z_2\end{pmatrix},
\qquad
\det=\frac{w^4}{\Lambda_{\rm EFT}^4}(u^2-v^2)^2.
\]

Thus arbitrary four complex mass matrices can be represented algebraically when w is nonzero and u² differs from v². This does not predict them. It does not establish a perturbative fit: if w/Lambda_EFT is very small, large quark/lepton splitting can require large Z coefficients and spoil a controlled expansion. Wilson-coefficient sizes, scattering bounds, loop corrections and flavour constraints remain to be tested. At the vacuum the Majorana coefficient is proportional to w f_Delta on the right-handed neutrino slot; f_S does not give a vacuum mass because S0=0.

With all fermions written left-handed, each family has (4,2,1)+(bar4,1,2). The SU(4) cubic anomaly coefficient cancels as 2-2=0 per family. Each SU(2) sees four doublets per family, so the three-family model has twelve for each factor and passes the usual even-doublet global-anomaly count. Mixed simple-factor traces vanish. These are necessary representation checks, not proof of the entire quantum theory.

## 8. Equations of motion and meaning of the result

This action supplies equations, not merely a list of representations. In real scalar coordinates q with the kinetic Gram matrix fixed above,

\[
2(G_{\rm kin})_{AB}(D_\mu D^\mu q)^B+\partial_A V
=\partial_A\mathcal L_F.
\]

The fermion equation is the projected bilinear operator K_F tilde-Psi=0. Gauge variation gives the Yang–Mills equations with the scalar and fermion currents obtained by varying the explicitly specified covariant derivatives. Metric variation gives the Einstein equations with the stress tensor of these matter terms. The precise current signs follow the connection convention in Section 2. No extra field or unvaried multiplier is being used to force the vacuum. At vanishing fermions and gauge fields, the constant scalar vacuum solves the matter equations; with Lambda0=0 it also gives a Minkowski solution under the chosen Einstein convention.

What is established is the existence of a gauge-invariant classical effective action on this field content with a global colour- and charge-preserving vacuum and a positive scalar Hessian modulo gauge. What failed is the same vacuum test for the original strict trace potential. The new potential is deliberately designed to pass; a principle selecting its coefficients is still absent.

Next tests should be: a controlled hierarchy and flavour parameter point; the masses and couplings of the extra scalars, including baryon/flavour constraints; one-loop stability and the counterterms required by the chosen truncation; and the relation of the effective-model assumptions to the original spectral/observer construction. The old running-coupling numbers cannot simply be carried over, because the scalar prescription and its couplings have changed.

## Sources and exact evidence

The primary literature already distinguishes composite and fundamental scalar choices: Chamseddine, Connes and van Suijlekom, [Grand Unification in the Spectral Pati–Salam Model](https://arxiv.org/abs/1507.08161). Karimi, [Symmetry Breaking and Proton Decay in Spectral Pati–Salam Model](https://arxiv.org/abs/1905.04533), analyses difficulties with the prescribed spectral potential. These provide context; the 80-coordinate Hessians and the constructed positive potential above are independently derived in this workplan. No novelty claim is made.

Exact evidence: `scripts/dynamics_model_III.py`, `scripts/dynamics_vacuum_III.py`, `scripts/dynamics_covariance_III.py`; full logs `results/dynamics_vacuum_III_output.txt` and `results/dynamics_covariance_III_output.txt`. Matrices, bases, kinetic metric, Hessian terms, nullspaces and gauge mass Gram are saved in `results/dynamics_III_*.json`; illustrative canonical eigenvalues are in `results/dynamics_III_mass_spectrum.npz`.
