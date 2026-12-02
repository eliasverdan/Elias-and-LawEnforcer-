# Corrected vector amplitudes and neutral-scalar sensitivity — 2026-09-18

Pass VIII replaces the preliminary meson prescription by a derivation from the stated vector interaction. It rejects the previously saved flavour candidates and quantifies a separate neutrino-mass sensitivity to the existing heavy Higgs doublet. The original neutrino point is not ruled out by the particular additional quantum terms evaluated here. A phenomenologically viable, fully renormalised theory remains unestablished.

All tests were frozen before calculation in `RESULTS_2026-09-18_matching_VIII.md`, including a supplementary block for the finite-w neutral spectrum and a selected leading-log probe. Every prior result and manuscript is preserved. Scripts are in `scripts/`, data and complete foreground logs in `results/`.

## The vector interaction fixes the normalization and relative signs

Write the complex vector interaction as

\[
\mathcal L_X={g_4\over\sqrt2}X_\mu\sum_{ai}\bar d_a\gamma^\mu(L_{ai}P_L+R_{ai}P_R)\ell_i+\mathrm{h.c.},\qquad M_X=g_4w.
\]

Integrating out X gives the current-current Hamiltonian up to one irrelevant overall sign. For the oriented meson matrix element of \(\bar q_a\Gamma q_b\), and final \(\ell_i^-\ell_j^+\), define dimensionless products

\[
C_{XY}^{ab;ij}=X_{aj}Y_{bi}^*/2,\qquad X,Y\in\{L,R\}.
\]

The resulting operators are

\[
\mathcal H_{ab;ij}={1\over w^2}\{C_{LL}(\bar q_a\gamma_\mu P_Lq_b)(\bar\ell_i\gamma^\mu P_L\ell_j)
+C_{RR}(\bar q_a\gamma_\mu P_Rq_b)(\bar\ell_i\gamma^\mu P_R\ell_j)
-2C_{LR}(\bar q_aP_Rq_b)(\bar\ell_iP_L\ell_j)
-2C_{RL}(\bar q_aP_Lq_b)(\bar\ell_iP_R\ell_j)\}.
\]

`matching_algebra_VIII.py` checks all 256 components of each of four gamma-matrix identities exactly: residuals **0,0,0,0**. The raw matrix identity has sign -1 for LL/RR and +2 for LR/RL; the Grassmann reordering supplies the additional minus sign giving the operator coefficients displayed above. This prevents using a commuting-spinor Fierz sign in the fermionic Hamiltonian.

Use metric (+---), \(P_{L,R}=(1\mp\gamma_5)/2\), and

\[
\langle0|\bar q_a\gamma_\mu\gamma_5q_b|P_{ab}(p)\rangle=if_Pp_\mu,
\quad
\langle0|\bar q_a\gamma_5q_b|P_{ab}\rangle=-if_P{m_P^2\over m_a+m_b}.
\]

With \(H_P=m_P^2/(m_a+m_b)\) and scalar running factor r, the amplitude is

\[
\mathcal M_{ab;ij}={if_P\over4w^2}\bar u_i(s_{ab;ij}+p_{ab;ij}\gamma_5)v_j,
\]
\[
s=(m_i-m_j)(C_{RR}-C_{LL})+2rH_P(C_{LR}-C_{RL}),
\qquad
p=(m_i+m_j)(C_{LL}+C_{RR})-2rH_P(C_{LR}+C_{RL}).
\]

The first scalar term is indispensable for unequal masses. The exact independent spinor traces are

\[
\sum|\bar u_iv_j|^2=2[m_P^2-(m_i+m_j)^2],\qquad
\sum|\bar u_i\gamma_5v_j|^2=2[m_P^2-(m_i-m_j)^2],
\]

with both scalar/pseudoscalar interference traces zero (`matching_algebra_VIII.py`). Thus, setting \(f_\pm=1-(m_i\pm m_j)^2/m_P^2\),

\[
\Gamma(P_{ab}\to\ell_i^-\ell_j^+)
={f_P^2m_P\over128\pi w^4}\sqrt{f_+f_-}
\left[f_+|s|^2+f_-|p|^2\right].
\]

This includes all four tree-level dimension-six X-exchange chiral structures. Longitudinal-propagator higher-dimension terms, additional scalar exchange, electroweak/QED running and loop matching are not included. The general operator-level unequal-mass structure agrees with [Becirevic, Sumensari and Zukanovich Funchal, Eqs(2)–(5)](https://arxiv.org/pdf/1602.00881).

## Coherent kaons are a different observable from an oriented meson

For equal positive axial decay constants, choose \(CP|P_{ab}\rangle=-|P_{ba}\rangle\). In that convention the CP-odd state is the plus combination. The familiar minus combination uses a different antikaon phase; changing that phase must also change its matrix elements. With general normalized pK,qK,

\[
s_L=p_Ks_{sd}+q_Ks_{ds},\qquad p_L=p_Kp_{sd}+q_Kp_{ds}.
\]

Square these coherent sums, then add the two distinct lepton charge assignments once each. Using the two oriented rates without their interference is generally incorrect. The default here is pK=qK=1/sqrt(2); indirect CP violation is only probed separately. New-physics contributions to kaon mixing remain uncomputed.

`matching_algebra_VIII.py` checks simultaneous quark/lepton rephasings, compensating state coefficients, and norm conservation between orthogonal kaon combinations in 20 deterministic cases. The largest residual is **5.591352372704048e-16**. In the massless-lepton identity-coupling limit the charge-summed rate is

\[
\mathrm{BR}(K_L\to e\mu)={\tau_Kf_K^2m_K^5r^2\over32\pi w^4(m_s+m_d)^2}.
\]

The independently published vector normalization in [Smirnov, Eq(12)](https://arxiv.org/pdf/1801.02895) agrees, with checked ratio **0.9999999999999998**. In the comparison using exactly VII's old masses and no QCD factor, the new identity-coupling rate is **4.000000000000002 times** VII's value (`matching_recheck_VIII.py`). The earlier prescription therefore had a normalization mismatch for our specified interaction, in addition to its omitted unequal-mass term and missing general coherent-kaon treatment. We correct our calculation explicitly; no claim about an error in every convention of the source paper is needed.

For B mesons the saved comparison is the CP-averaged rate at production, summing distinct charge assignments. A complete experimental comparison still needs the applicable B_s time evolution and acceptance. The historical per-channel screens retain their differing assumptions and confidence levels; they are not a combined likelihood.

## Leading QCD and the saved parameter choices

At leading QCD, scalar coefficients and quark masses have the same multiplicative running:

\[
r(\mu,M_X)=\prod_{\rm intervals}\left[{\alpha_s(\mu_{\rm low})\over\alpha_s(\mu_{\rm high})}\right]^{4/(11-2n_f/3)},
\qquad {C_S(\mu)\over m_q(\mu)}=\mathrm{constant}.
\]

Nonsinglet vector coefficients do not run at this order. The scalar anomalous dimension agrees with the QCD terms in [Jenkins, Manohar and Stoffer](https://arxiv.org/pdf/1711.05270). This pass uses the frozen gauge input alpha_s(mZ)=1.2104^2/(4pi), top/bottom thresholds 172.5/4.18 GeV, and a common heavy matching scale; it is not a full model-specific sequence of coloured thresholds.

`matching_algebra_VIII.py` obtains **MX=7681.6039931077285 GeV**, **r(2 GeV)=1.9512891281779252**, and **r(4.18 GeV)=1.7499222526021647**. Composition and invariant checks agree within **4.44e-16**. Light-quark masses are run from their declared 2-GeV values before constructing the B-meson pseudoscalar matrix elements.

For gold conversion the coefficient of the mass-weighted scalar density uses r(2)/m_d,s(2), and the bottom term uses r(mb)/mb(mb) before its leading heavy-quark matching. It would be incorrect to apply a second running factor to an already invariant mass-weighted coefficient. The nuclear conventions remain those in [Iguro et al., Eqs(B.2)–(B.7)](https://arxiv.org/html/2103.11889); no-QCD conversion agrees with VII to the required numerical precision.

`matching_recheck_VIII.py` evaluates **77 saved cases** without fitting: 36 permutation pairs, 24 initial search endpoints, 16 joint-search endpoints and the analytic example. All **11** formerly meson-accepted endpoints now fail the meson screen and gold conversion independently. Their kaon/limit ratios lie between **1.08736 million and 1.19613 million**; their conversion/limit ratios are about **2.86432 billion**. No saved point passes all stated tests. These are tests of specific matrices under the stated approximations, not a proof excluding all unitary flavour choices or cancellations involving further interactions.

The old analytic example makes the change particularly transparent:

\[
L=\begin{pmatrix}s&c&0\\-c&s&0\\0&0&1\end{pmatrix},\quad
R=\begin{pmatrix}c&s&0\\-s&c&0\\0&0&1\end{pmatrix}.
\]

Its CP-odd coherent pseudoscalar coefficient is zero, but

\[
s_L={(m_i-m_j)(c^2-s^2)\over\sqrt2}.
\]

This survives independently of r; the old relation 2 B_K s c=1 does not cancel it. The exact algebra is certified in `matching_algebra_VIII.py`. At VII's saved s,c, `matching_recheck_VIII.py` obtains **BR=5.697279345840002e-6**, compared with the named E871 screen 4.7e-12. The exploratory epsilonK=.002 exp(i pi/4) changes it to **5.6972769966369184e-6**. The original tentative physical acceptance is withdrawn; the historical solver records remain intact.

## The existing heavy doublet brings a sensitive neutrino cancellation

The bidoublet's Higgs-basis transformation also fixes its heavy-doublet neutrino Yukawa matrix. In the charged-lepton left basis, while retaining the original right-handed neutrino basis,

\[
\rho_\nu={2uvM_D-f^2D_eR^\dagger\over f(u^2-v^2)},\qquad f=v_{EW}/\sqrt2.
\]

This differs from the light-doublet matrix M_D/f. In particular, sending the small columns of M_D to zero does not remove the charged-lepton contribution to rho_nu. It is a concrete way that the full bidoublet Yukawa sector can defeat an inference based on the light-Higgs subsystem alone.

For the leading seesaw calculation with degenerate Majorana singular masses M=3000 GeV, let T^T MR T=M I and Y=rho_nu T. In the fixed-H aligned limit the additional neutral-pair contribution is

\[
\delta m_\nu^{H,A}={Y Y^T M\over32\pi^2}\left[F(m_H^2)-F(m_A^2)\right],\qquad
F(x)={x\log(M^2/x)\over M^2-x}.
\]

The relative minus sign follows from the i at the CP-odd vertex. This specializes the finite neutral-scalar kernels of [Grimus–Lavoura, Eqs(39),(45),(48)](https://arxiv.org/pdf/hep-ph/0207229). The equal-mass cancellation is exact for arbitrary rho_nu; this is not an assumption that rho_nu is proportional to M_D.

At the original VI embedding, `neutral_doublet_VIII.py` reconstructs rho_nu with residual **3.296e-83**. The equal-mass kernel sum is exactly **0**. The two individual finite matrices have norms **2141.655677837631 eV**, with opposite signs; only the appropriate complete contribution has physical significance, not either isolated finite piece. Their sensitivity to unequal masses is substantial:

| Fractional squared-mass splitting d | Net matrix norm, eV | Ratio to tree norm |
|---:|---:|---:|
| 1e-6 | .001213655280561686 | .02279833281144 |
| 1e-4 | .1213620698086465 | 2.279768318482 |
| .01 | 12.10178274744 | 227.3301777753 |
| .1 | 118.0243927874 | 2217.070555150 |

The linearised tree-sized threshold is **d=4.386284385066329e-5**. Some saved flavour rotations reduce it to **6.98171012644187e-7**. These are Frobenius matrix-norm sensitivities, not fits to corrected neutrino eigenvalues, predictions of the scalar splitting, or separate exclusions of already rejected flavour points.

## The scalar degeneracy is not protected against the charged sector

Let kappa_f=M_f/f. The heavy-doublet charged Yukawa matrices obey

\[
\rho_f={2uvM_f-f^2M_{\rm partner}\over f(u^2-v^2)}.
\]

On neutral backgrounds, up masses involve H1,H2 and down/lepton masses involve their conjugates. For the potential convention

\[
V\supset {Z_5\over2}(h_1^\dagger h_2)^2+\mathrm{h.c.},
\]

the charged-fermion Coleman–Weinberg logarithm gives the source

\[
\beta_{Z_5}^{\rm charged}=-{4\over16\pi^2}\left\{3\mathrm{Tr}[(\kappa_u^\dagger\rho_u)^2]
+3\mathrm{Tr}[(\kappa_d^\dagger\rho_d)^2]^*
+\mathrm{Tr}[(\kappa_e^\dagger\rho_e)^2]^*\right\}.
\]

The derivation uses \(V_{1,f}=-N_c\mathrm{Tr}[(\mathcal M_f^\dagger\mathcal M_f)^2(\log(\mathcal M_f^\dagger\mathcal M_f/\mu^2)-3/2)]/(16\pi^2)\). Its explicit logarithmic scale derivative fixes the counterterm source. This expression gives the quartic source; it is not the complete beta function, including all wave-function, neutrino, scalar and gauge terms.

`neutral_doublet_VIII.py` checks the matrix-polynomial coefficient exactly, residual **0**, and obtains

\[
\beta_{Z_5}^{\rm charged}=-5.531447482863088\times10^{-5}
+1.6584548534816084\times10^{-13}i.
\]

Thus exact degeneracy of the chosen seed is not protected by these charged Yukawas. Possible cancellations in the full running require calculation; they have not been assumed absent or established.

## The actual neutral tree spectrum at 8 TeV

The frozen-H approximation can be checked against the specified tree potential. The complete colour-singlet electrically neutral block has phi=diag(x,y), H66=z: three complex fields, or six canonical real coordinates. Two neutral gauge directions remain zero. In the CP-even Higgs basis (h1,h2,radial H), its exact mass-squared matrix is

\[
\begin{pmatrix}
4\rho f^2&0&-4\rho u^2D/(fw)\\
0&M^2+2\rho f^2&-4\rho uvD/(fw)\\
-4\rho u^2D/(fw)&-4\rho uvD/(fw)&4\lambda_Hw^2+4\rho D^2/w^2
\end{pmatrix},\qquad D=u^2-v^2.
\]

The physical CP-odd squared mass is exactly M^2+2rho f^2. `neutral_spectrum_VIII.py`, corrected run 2, certifies these statements symbolically and diagonalises at 80 digits:

| Neutral physical scalar | Mass, GeV |
|---|---:|
| Light CP-even | 125.19999094183117 |
| Predominantly heavy-doublet CP-even | 2001.9584211464073 |
| Predominantly radial-H CP-even | 7155.4180461050755 |
| Physical CP-odd | 2001.958421146653 |

All four are positive. The heavy-even/odd fractional squared-mass splitting is **-2.455227276278904e-13**; the light scalar shifts by **-9.05816882458451e-6 GeV** from the fixed-H input. The eigenvalue residual is **1.434e-81**. The classical finite-w splitting is therefore much smaller than the N1 sensitivity thresholds. This does not by itself evaluate the full loop: the mode couplings, H-dependent flavour operators and other interactions also matter. No Higgs-mass prediction is claimed; its reference mass was supplied as input.

Run 1 failed because three 3-by-1 eigenvector residuals were compared to 3-by-3 zero matrices. The script and failed log are retained; the correction changed only assertion shapes. All physics formulas and frozen criteria were preserved.

## One deliberately partial leading-log probe

With the additional boundary choice Z5(w)=0, keeping only the charged-fermion source at the original VI point gives delta Z5=beta_Z5 log(mA/w). `neutral_spectrum_VIII.py` obtains **7.662800652656434e-5 - 2.297483429614377e-13 i** and a real splitting probe **d=1.1591084578657068e-6**. Applying that splitting to the finite neutral-pair kernel gives **.0014067580362069005 eV**, or **2.642573917675791%** of the tree matrix norm at the original point.

The same splitting is used as a common sensitivity probe for all eleven saved rotations; their individual beta functions were not recalculated. Responses range from **.0281823 to 1.66021** times the tree norm. This illustrates why different relative flavour embeddings can have very different stability even while retaining the same tree neutrino masses.

This calculation inserts a one-loop generated quartic into a one-loop mass term. It is a selected leading-log contribution of two-loop order, not a complete two-loop prediction or a guaranteed minimum correction. Other graphs, running, mixing, threshold matching and CP effects at the same order are missing. The 2.64% value must not simply be added to VII's 2.86% as a certified total physical mass shift: the matrices, perturbative orders and omitted contributions must be treated consistently.

## What is established and what remains

The calculational basis has improved: exact chiral matching, an independently normalized width, coherent neutral kaons, consistent leading QCD, and an actual finite-w neutral tree spectrum. The prior tentative meson solutions are now explicitly rejected by the corrected calculation. The existing heavy doublet supplies an additional, calculable vulnerability in neutrino stability; the particular original boundary point survives the limited tests performed here.

The next flavour work can use `matching_model_VIII.py` for a search with genuinely enforced coefficient bounds, while extending the observable set and matching accuracy. Such a search must not be called a full fit on the basis of the present channel list alone. On the quantum side, the missing work is the full beta functions and threshold matching with the charged-sector breaking matrices retained, followed by all relevant PS gauge/Goldstone, scalar and neutrino self-energy terms and a refit of the vacuum and masses. The H-dependent dimension-six flavour operators must be expanded as interactions, not treated as fixed Yukawas in that full calculation.

A stable classical neutral block and a modest selected loop term do not establish a viable quantum vacuum. The earlier Higgs mass-parameter diagnostic remains failed, and no new fields, promotions or claims about cosmology, family number, gauge-connection derivation or a Lorentzian spectral action have been introduced.
