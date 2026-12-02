# Flavour holdouts for restrictive one-spurion candidates

Date: 2026-09-08. New candidate audit; no change to the frozen Card, canon, or manuscript. Companion: `FLAVOUR_HOLDOUT_2026-09-08_CHECKS.py` and `_RESULT.json` (16 passing checks).

## 1. Main outcome and scope

A single **shared, aligned** family spurion, with one identified light state per family in each charge sector, gives a useful unfitted test that does not require fitting any quark masses: its charged-current matrix has at most one nonzero entry per row. Consequently it predicts

\[
 |V_{ud}V_{us}|=0.
\]

The observed product is about 0.2184. Arbitrary diagonal mass coefficients, positive kinetic matching, and symmetry-preserving quantum corrections cannot change the zero. This rejects this restrictive aligned candidate under the light-state and current-identification assumptions below. It is not a rejection of the metric graph framework, nor of a theory with two independently oriented flavour spurions.

The secondary two-input localization experiment gives an unfitted geometric-limit tau mass of **21.8468 GeV**, compared with 1.77693 GeV. That relation needs additional localization assumptions and is not protected by the one-spurion symmetry: an allowed coefficient multiplying \(F^2\) changes it. It is therefore a diagnostic for a registered restricted texture, not a universal one-spurion prediction.

## 2. The actual graph factorizes by family

Let the selected Hermitian spurion have distinct eigenvalues \((-a,0,a)\), \(a>0\). Assume all bulk masses, endpoint and junction kinetic matrices, and bridge matrices in a given shared family space are functions of this same \(F\). The ansatz \(M_e=M_{0,e}I+y_e F\), with family-universal kinetic and bridge coefficients, is a special case. Graph and gauge matrices act on different tensor factors. All transfer functions, inverses, Schur complements, and canonical normalization matrices therefore preserve the spectral projectors \(P_i(F)\).

The actual 24-dimensional physical matching operator takes the form

\[
 {\cal M}(\lambda)=\sum_{i=1}^3 {\cal M}_i(\lambda)\otimes P_i,
 \qquad \det {\cal M}=\prod_{i=1}^3\det {\cal M}_i,
\]

where each family matching matrix is 8-dimensional. This is an exact algebraic statement, including the full graph transfer functions, not a truncation to three light modes. The checker verifies the permutation and determinant algebra on exact rational block matrices; it does not present that algebra test as a separate numerical solution of the graph spectrum.

Positive family-dependent kinetic coefficients do not provide new eigenvectors. If \(K=K(F)>0\), \(K^{-1/2}\) commutes with \(F\). The same is true for any analytic effective inverse propagator that respects the surviving family symmetry. For the selected spectrum, Cayley–Hamilton gives \(F^3=a^2F\), so any matrix function reduces to a linear combination of \(I,F,F^2\). Its coefficients need not be universal or small for the factorization argument.

## 3. A protected zero and an unused charged-current test

The current assumption is that the up and down sectors share this family decomposition and that each observed light up-type or down-type quark is the sole identified state of its charge type in one of the three family eigenspaces. The family part of the elementary weak current is the identity. Integrating graph profiles produces a diagonal matrix of current overlaps in that common basis. Ordering physical masses and rephasing states gives

\[
 V=P_u\,\operatorname{diag}(c_1,c_2,c_3)\,P_d^\dagger
\]

up to diagonal phases. The overlap coefficients need not equal one; no assumption of exact three-state unitarity is needed. Every row still has at most one nonzero element. Relabelling which family is called up, down, or strange cannot make both the \(ud\) and \(us\) entries nonzero. The checker tests all 36 pairs of ordering permutations with arbitrary symbolic overlap coefficients.

For a single aligned bifundamental spurion, the same conclusion holds if the up and down left-handed operators are functions of the same \(YY^\dagger\). A model with independently oriented \(Y_u\) and \(Y_d\) does not meet this hypothesis.

The residual family phase symmetry forbids an off-diagonal fermion bilinear or weak-current coefficient without an additional compensating flavour-breaking insertion. Thus the zero survives counterterms and loops that preserve this symmetry and its vacuum. This is a conditional quantum selection rule, not a claim to have constructed the full regulator or proved every anomaly absent. A family-breaking vacuum, a misaligned spurion, or an extra light-state identification outside one state per eigenspace changes the test. With exactly degenerate physical states, an arbitrary basis rotation is not an independently measurable mixing angle; observed nondegenerate quarks avoid that loophole.

The current PDG review reports \(|V_{ud}|=0.97367\pm0.00032\) and \(|V_{us}|=0.22431\pm0.00085\), equations (12.7)–(12.8). These are determinations within the standard charged-current interpretation. Their central product is 0.2184039177; even lowering each by five reported errors gives a positive product 0.2139137242. The latter is a robustness box, **not** a joint significance or a Gaussian confidence claim. Neither CKM input is calibrated in the candidate. [PDG 2026 CKM review](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-ckm-matrix.pdf)

This test is independent of whether the allowed diagonal mass parameters can actually fit the quark masses. Conditional on any successful such calibration, the current prediction remains zero. A model seeking to interpret the same decays through new interactions must explicitly provide them and their flavour charge assignments; they cannot simply be absorbed into diagonal mass matching.

## 4. Secondary experiment: derive the geometric limit from graph norms

This subsection adds hypotheses beyond single-spurion alignment. Take short-edge length \(\ell\), masses \(M_L=x/\ell\), \(M_R=-x/\ell\), common positive junction and far kinetic weights \(K_J,K_F\), family-independent long-edge data, and weak family-universal bridges. The opposite signs and common weights are candidate restrictions; the graph alone has not been shown to protect them quantum mechanically.

At zero bridge, the left short-edge zero profile is \(e^{xr/\ell}\), and the right profile with \(M_R=-M_L\) is identical. Their norm relative to the junction source is exactly

\[
 N(x)=K_J+K_F e^{2x}+\int_0^\ell e^{2xr/\ell}\,dr
 =K_J+K_F e^{2x}+\ell\frac{e^{2x}-1}{2x}.
\]

The expression has the continuous value \(K_J+K_F+\ell\) at \(x=0\). Eliminating the family-independent, gapped long block at zero momentum gives the same bridge mass numerator \(C\) for each family. Degenerate perturbation theory in the bridges therefore gives

\[
 m(x)=\frac{C}{N(x)}\,[1+\text{higher bridge corrections}].
\]

Here \(C\) is proportional to the product of the two bridge strengths. Its precise value is unnecessary for the ratio relation and is to be computed from the actual long block in the separate numerical experiment. The expansion requires a gapped eliminated block; a finite error bound for the higher bridge terms has not been supplied by this checker.

For \(x\ge x_{\min}>0\), the exact norm is

\[
 N(x)=K_F e^{2x}[1+\delta(x)],\quad
 0\le\delta(x)=\frac{\ell}{2xK_F}(1-e^{-2x})+
 \frac{K_J}{K_F}e^{-2x}\le
 D=\frac{\ell}{2x_{\min}K_F}+\frac{K_J}{K_F}e^{-2x_{\min}}.
\]

For family arguments \((x_0+a,x_0,x_0-a)\), neglecting these controlled norm remainders and the separate bridge corrections yields

\[
 (m_e,m_\mu,m_\tau)_{\rm leading}
 =(m_0e^{-A},m_0,m_0e^A),\qquad A=2a.
\]

This relation was derived from the universal graph profiles. It was not imposed on three independent masses. However, the localization region, sign relation, universal kinetic coefficients, and weak bridges are extra input restrictions. The parent's chosen \(x_0,\ell,K_J,K_F,\theta\) and bridge strength are fixed candidate postulates, not consequences of this derivation.

Calibrate only \(m_0=m_\mu\) and \(A=\log(m_\mu/m_e)\). With the CODATA 2022 inputs \(m_e=0.51099895069\) MeV and \(m_\mu/m_e=206.7682827\), these are \(m_0=105.65837550\) MeV and \(A=5.331598759\). The unused leading prediction is

\[
 m_\tau^{\rm pred}=m_\mu^2/m_e=21846.80085\ {\rm MeV}.
\]

The current tau mass is \(1776.93\pm0.09\) MeV. [NIST constants table](https://physics.nist.gov/cuu/Constants/Table/allascii.txt); [PDG live tau listing](https://pdglive.lbl.gov/Particle.action?node=S035)

The observed invariant is \(H=m_em_\tau/m_\mu^2=0.08133593618\). If each mass differs from a geometric texture by a relative correction bounded by \(\epsilon<1\), then

\[
 H\ge\left(\frac{1-\epsilon}{1+\epsilon}\right)^2,
 \qquad \epsilon\ge\frac{1-\sqrt H}{1+\sqrt H}
 =0.5561846.
\]

Thus at least a 55.6% uniform correction allowance is necessary. This inequality permits the two calibrated texture parameters to move; it is not obtained by freezing their leading values after calibration. No computed quantum correction bound is claimed.

As a conditional localization check, \(\ell=1/4\), \(K_J=K_F=1\), and \(x_{\min}\ge3.33\) imply \(D<0.038819\). The exact norm corrections alone then give \(H\ge(1+D)^{-2}>0.92666\), far above the observed value. These numbers certify the norm estimate if that localization region holds. They do not certify a numerical root search, its calibration, or the omitted bridge/loop errors. The full finite-localization weak-bridge family is broader than its geometric limit: since \(N(x)\) is a positive Laplace transform, \(\log N\) is convex and its exact invariant obeys \(H\le1\), which by itself does not exclude the observed \(H<1\).

### 4.1 Independent review of the actual graph calculation

The new `FLAVOUR_GRAPH_LOCALIZATION_2026-09-08.py` evaluates the complete 8-dimensional matching determinant per family; its dimension counts endpoint source coordinates, not retained KK modes. Its registration fixes \(x_0=6\), short length \(1/4\), long length 1, all endpoint and junction kinetic weights 1, long bulk mass 0, \(\theta=1\), and both bridges \(\epsilon=0.05\). The two calibrated parameters are \(a\), from the muon/electron ratio, and \(L_0\), from the electron mass. The tau value is unused in that calibration. This is a pre-registered numerical holdout within a declared ansatz, **not a blind test**: the measured tau value was already known when the candidate was developed.

The independent review confirms the physical transfer convention

\[
 T(\lambda,m,\ell)=
 \begin{pmatrix}C+mS&\lambda S\\-\lambda S&C-mS\end{pmatrix},
 \quad C=\cosh(\ell k),\quad S=\sinh(\ell k)/k,
 \quad k^2=m^2-\lambda^2.
\]

It is entire in \(k^2\), with its continuous value at \(k=0\), and has the expected real sine/cosine continuation when \(\lambda^2>m^2\). Under the opposite short masses, the left and right polarized transfers are identical. Their scalar endpoint coefficients obey

\[
 d=-C+(m+\lambda^2)S,\qquad
 h=n+\lambda d=-\lambda[2C+(1-\lambda^2)S],\quad m=4x.
\]

For the long edge, multiply the two far rows by \(\operatorname{diag}(1,-1)\), then use the symmetric and antisymmetric internal combinations \(\eta=\pm1\). Define

\[
 A=\cos\lambda-\lambda\sin\lambda,\quad
 B=\lambda\cos\lambda+\sin\lambda,\quad
 c=\cos(1/2),\ s=\sin(1/2).
\]

The two long coefficients and full scalar characteristics are

\[
 N_\eta=cA-\eta sB,\quad D_\eta=-cB-\eta sA,\qquad
 f_\eta=h(N_\eta+\lambda D_\eta)-\epsilon^2dD_\eta.
\]

Direct row elimination gives \(\det{\cal M}_8=-f_+f_-\), including its constant sign. The independent checker confirms this against the unreduced determinant at four momenta in each family. At zero momentum \(f_\eta(0)=-\eta\epsilon^2e^{-x}s\); the positive branch is \(\eta=-1\). Its leading zero is exactly the previously derived \(\epsilon^2\tan(1/2)/N(x)\). Thus the transfer conventions, bridge numerator, source normalization, and tracked light-root identity agree.

The numerical two-input calibration gives

\[
 a=2.668953825856\ldots,\quad
 (x_e,x_\mu,x_\tau)=(8.668953825856\ldots,6,3.331046174144\ldots),
\]

\[
 (m_eL_0,m_\mu L_0,m_\tau L_0)
 \simeq(3.975557726\times10^{-11},8.220192438\times10^{-9},
 1.680914906\times10^{-6}).
\]

The unused actual-determinant tau prediction is **21605.66674 MeV**. The norm bound is \(D<0.03880422\). Halving the bridge parameter to 0.025 and recalibrating the same two mass inputs gives **21605.80969 MeV**. The 0.143 MeV shift is a check within a family of weak-bridge candidates, not an error bar for the fixed candidate, a regulator limit, or an interacting quantum estimate. The fitted \(a\) agrees between 40- and 65-digit computations; normalized unreduced determinant residuals are below \(1.3\times10^{-59}\). These are multiprecision diagnostics, not directed calibration enclosures.

The independent review goes further on possible missing light branches. `FLAVOUR_GRAPH_LOCALIZATION_2026-09-08_REVIEW_CHECKS.py` and `_REVIEW_RESULT.json` contain **21 passing checks**, including directed real interval evaluations at 60 decimal digits. For every \(x\) in each declared rational interval of radius \(10^{-10}\) around the displayed calibrated value, and at exact \(\theta=1,\epsilon=0.05\), both \(f_\eta\) are strictly decreasing on \(0\le\lambda\le0.001\). The \(\eta=-1\) branch starts positive and ends negative, while the other starts negative. Each family therefore has exactly one positive root in this range. Each unique root lies within the reported central root times \([0.999999,1.000001]\), throughout its parameter box. Exact binary interval endpoints are saved. The stable identity

\[
 d=-e^{-k/4}+\lambda^2\left(1+\frac1{m+k}\right)S
\]

avoids subtracting exponentially large quantities in these checks. There are no poles of these scalar characteristics in the checked range. Their factorization covers the unreduced matching determinant, so this excludes a missed second light branch in any one family under those parameter-box assumptions. It does **not** certify that the nonlinear two-input calibration has its solution inside the boxes; that remains supported by the separate multiprecision computation. It also does not count all higher poles or supply any quantum/vacuum bound. The candidate is numerically inconsistent with the unused tau mass by a factor above twelve, under its stated classical identification and matching restrictions.

## 5. Why the mass relation is not protected, and what rank one protects

An allowed positive family-covariant endpoint coefficient provides a direct counterexample to protection:

\[
 K_F(F)=k_0\exp(\zeta F^2/a^2),\quad k_0>0.
\]

It is even under \(F\mapsto-F\) and compatible with conjugation symmetry. In the localization limit it multiplies the two outer-family norms by \(e^\zeta\), leaving the central norm unchanged. Consequently \(m_em_\tau/m_\mu^2=e^{-2\zeta}\). No tau-based value of \(\zeta\) is selected here: its existence proves that symmetry alone leaves a third shape coefficient. More generally, the symmetry permits independent coefficients of \(I,F,F^2\). Protecting just a target-free even potential for \(F\) does not eliminate these matter counterterms. The linear ansatz \(M_0I+yF\) must therefore be treated as an additional matching restriction unless a further symmetry closes it under renormalization.

A different candidate with one **rank-one bifundamental chiral-breaking spurion** has a stronger protected statement: two masses vanish. If \(Y=\operatorname{diag}(0,0,y)\) is the only source of light-sector chirality breaking, every symmetry-preserving mass correction has the form \(Y f(Y^\dagger Y)\), up to equivalent left multiplication, and has rank at most one. The unbroken chiral symmetry of the two-dimensional null space protects the zeros. Positive kinetic normalization preserves rank. This assumes the regulator and vacuum preserve that symmetry and excludes an independent identity chirality-breaking bridge. It cannot calibrate two nonzero charged-lepton masses, or two nonzero up-quark masses. Adding that missing breaking source changes the candidate rather than completing a fit within it.

## 6. What this completes

The audit supplies a restrictive candidate, an exact all-parameter unfitted structural test, and a distinction between a protected zero and an unprotected numerical mass relation. The aligned-current candidate fails its charged-current holdout under the declared identification. The rank-one-only candidate fails the two-nonzero-mass input requirement. The graph-localization candidate can be tested quantitatively with two calibrated mass inputs, but its geometric relation requires explicit higher-order and matching control.

A viable next candidate needs at least one independent source of flavour orientation to obtain mixing and sufficient independent chiral breaking to generate the observed nonzero masses. Such an extension must be registered before testing its holdouts; neither a tau-mass counterterm nor a CKM rotation has been fitted in this audit. These are scoped negative results, not an interacting regulator, a coupled physical vacuum, or a UV completion.
