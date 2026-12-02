> # PARTLY STALE — the recorded RMS is SUPERSEDED by the matched-effort re-audit
> **Withdrawn:** the recorded figure. Under the corrected effort-matched rule
> this gate's number moves 321.93 → 121.25 — of the re-audited set
> (343/346/347) only gate 347 is superseded. **Stands:** the two-branch
> verdict and the conclusion, which the correction does not touch: 121.25 is
> still catastrophic and still the worst of the set. **Successor:**
> `MATCHED_EFFORT_REAUDIT_GATE_v94.md`.

# Renormalizable \(H_{15}\)/second-bidoublet completion gate (v94)

**Gate 347 — 2026-07-22**

## Result

The renormalizable Pati–Salam completion has a sharp two-branch verdict.

1. The unrestricted
   \((1,2,2)\oplus(15,2,2)\) Yukawa sector is tree-surjective onto
   \((Y_u,Y_d,Y_\nu,Y_e)\).  It can therefore reproduce any four boundary
   matrices, but it does so by introducing four arbitrary complex
   \(3\times3\) spurions: 72 raw real Yukawa entries before scalar-potential
   and threshold data.  This is a consistent EFT completion, not a flavour
   explanation.
2. The smallest predictive parity/PQ-style branch contains two Hermitian
   generation matrices and two complex light-doublet ratios.  After the
   common family-basis quotient it has fourteen physical real inputs.  It
   obeys exact Pati–Salam matrix sum rules.
3. With the tiny Dirac-neutrino Yukawas used in Gates 343 and 346, those sum
   rules force the down-quark and charged-lepton matrices to be almost
   proportional to the up matrix.  Their observed singular-value shapes
   require deformations more than \(10^8\) larger than the perturbatively
   allowed Dirac-neutrino contribution.
4. A bounded full-matrix RGE fit confirms the analytic obstruction:

\[
\boxed{\chi^2_{\rm bench}=2.07\times10^6,\qquad
       {\rm RMS}_{\rm standardized}=321.93,\qquad
       \Delta_{\rm mass}^{\max}=2.2781\ {\rm dex}.}
\]

The three fitted CKM sines are

\[
(8.88\times10^{-12},\ 2.13\times10^{-13},\ 8.20\times10^{-14}).
\]

Thus the predictive Dirac branch fails much more strongly than Gate 346.  The
physical lesson is not to abandon \(H_{15}\), but to stop treating Majorana
activation as an optional downstream refinement.  In the two-spurion
renormalizable Pati–Salam route, the neutrino Dirac matrix must remain at the
up-sector scale and the light neutrino masses must arise from a declared
Majorana/seesaw sector.

## 1. Field content and adjoint Clebsch

Extend Gate 342 by

\[
H\equiv H_{15}\in(15,2,2)
\]

beside \(\Phi\in(1,2,2)\) and the existing
\(\Delta\in(4,1,2)\).  In the Gate-342 generator convention
\(\operatorname{Tr}T^AT^B=\delta^{AB}/2\), the colour-singlet adjoint
direction is

\[
T_{15}={1\over2\sqrt6}\operatorname{diag}(1,1,1,-3).
\]

It gives the exact quark/lepton Clebsch ratio \(1:-3\).  The use of
\((1,2,2)\) and \((15,2,2)\) to correct the colour-blind Pati–Salam mass
relations, and the reduction to two Yukawa matrices under an additional PQ
symmetry, are standard in explicit renormalizable models; see
[Saad, *Nucl. Phys. B* **943** (2019) 114630](https://doi.org/10.1016/j.nuclphysb.2019.114630).
This gate imports the field-theory construction, not the paper's different
\((10,1,3)\) breaking sector.

## 2. Complete matching-relevant scalar sector

After \(\Delta_0=w\,e_{R,+}\otimes e_\ell\), the colour-singlet pieces of
\(\Phi\) and \(H\) supply four hypercharge-\(+1/2\) doublets.  Package them as

\[
\mathbb H=(\phi_u,\widetilde\phi_d,h_u,\widetilde h_d)^T.
\]

The complete renormalizable four-doublet potential can be written without
hiding coefficients as

\[
V_D=\mathbb H_i^\dagger(\mathcal M_D^2)_{ij}\mathbb H_j
+{1\over2}\lambda_{ij,kl}
(\mathbb H_i^\dagger\mathbb H_j)
(\mathbb H_k^\dagger\mathbb H_l),
\]

with

\[
(\mathcal M_D^2)_{ij}=(\mathcal M_D^2)^*_{ji},\qquad
\lambda_{ij,kl}=\lambda_{kl,ij}=\lambda^*_{ji,lk}.
\]

This tensor form is the full dimension-four scalar basis in the matching-
relevant colour-singlet sector.  At the Pati–Salam level its entries descend
from the quadratic \(\Phi,H\) invariants, their conjugate-bidoublet bilinears,
the complete quartic \(\Phi/H\) invariants, and the renormalizable portals

\[
(\Delta^\dagger\Delta)\,\Phi^\dagger\Phi,qquad
(\Delta^\dagger\Delta)\,H^\dagger H,qquad
\Delta^\dagger H^\dagger\Phi\Delta+\mathrm{h.c.}
\]

with the two inequivalent right-index contractions.  These portals generate
the required \(SU(4)\) and \(SU(2)_R\) splittings.  The coloured components
of \(H\) receive independent positive masses from the same
\(\Delta^\dagger H^\dagger H\Delta\) contractions.

For the existence and matching calculation it is enough to choose the
manifest decoupling ray

\[
\mathcal M_D^2=U_D\,
\operatorname{diag}(-m_h^2,M_1^2,M_2^2,M_3^2)\,U_D^\dagger,
\qquad M_A^2>0,
\]

and a positive quartic along every field direction.  Gate 347 uses the
explicit witness

\[
(M_1,M_2,M_3)=(0.8,1.1,1.4)\times10^9\ {m GeV}.
\]

The negative light eigenvalue produces electroweak breaking; the positive
quartic stabilizes it.  The three orthogonal eigenvectors are the physical
heavy doublets.  The executable verifies the unitary decomposition and the
rank-three heavy projector.

This is a complete declared matching potential, not a claim that its many
coefficients are derived by the metric bundle.  Taking the fully general
parent Pati–Salam potential would only add coefficients that are irrelevant
to the flavour-rank conclusion below.

## 3. Light/heavy rotation

Let the first column of \(U_D\) be the normalized light vector

\[
\ell=(c_u,c_d,s_u,s_d)^T,
\qquad \ell^\dagger\ell=1,
\]

and let \(e_A\), \(A=1,2,3\), be the heavy columns.  Then

\[
\mathbb H=\ell\,h+\sum_{A=1}^3e_AH_A,
\qquad
\ell\ell^\dagger+\sum_Ae_Ae_A^\dagger=I_4.
\]

Once \(U_D\) is declared, the heavy Yukawa matrices \(K_{A,f}\) are not
independent: they are the same linear combinations of the parent spurions
with \(\ell\) replaced by \(e_A\).  This closes the light/heavy definition
that was absent at Gate 345.

## 4. General branch: existence without predictivity

Without a chiral/PQ restriction, the renormalizable Yukawa action is

\[
\mathcal L_Y=-\bar F_L(
Y_1\Phi+\widetilde Y_1\widetilde\Phi
+Y_{15}H+\widetilde Y_{15}\widetilde H)F_R+\mathrm{h.c.}
\]

The four low-energy matrices are scalar linear combinations of

\[
Y_1,\quad\widetilde Y_1,\quad Y_{15},\quad\widetilde Y_{15},
\]

with the adjoint columns multiplied by \(-3\) in leptons.  For the explicit
normalized overlap witness used in the executable, the \(4\times4\)
coefficient matrix has nonzero determinant and rank four.  Therefore

\[
\boxed{(Y_1,\widetilde Y_1,Y_{15},\widetilde Y_{15})
\longleftrightarrow(Y_u,Y_d,Y_\nu,Y_e)}
\]

is generically invertible entry by entry.

This branch can fit the benchmark exactly at the matching surface because it
has already promoted the four desired matrices to input data.  Its raw
Yukawa cost is

\[
4\times(3\times3\text{ complex})=72\text{ real entries}.
\]

It is useful as an existence completion for Gate 6, but it contains no
generation or flavour prediction.

## 5. Predictive branch and exact sum rules

Impose the smallest parity/PQ-style reduction

\[
\mathcal L_Y=-\bar F_L(H_0\Phi+F_{15}H)F_R+\mathrm{h.c.},
\qquad H_0=H_0^\dagger,quad F_{15}=F_{15}^\dagger.
\]

At the matching surface,

\[
\begin{aligned}
Y_u&=c_uH_0+s_uF_{15},&
Y_\nu&=c_uH_0-3s_uF_{15},\\
Y_d&=c_dH_0+s_dF_{15},&
Y_e&=c_dH_0-3s_dF_{15}.
\end{aligned}
\]

Defining \(r_h=c_d/c_u\) and \(r_f=s_d/s_u\) gives the exact matrix
relations

\[
\boxed{3Y_d+Y_e=r_h(3Y_u+Y_\nu),}
\]

\[
\boxed{Y_d-Y_e=r_f(Y_u-Y_\nu).}
\]

Equivalently,

\[
\begin{aligned}
Y_d&={1\over4}\big[(3r_h+r_f)Y_u+(r_h-r_f)Y_\nu\big],\\
Y_e&={1\over4}\big[(3r_h-3r_f)Y_u+(r_h+3r_f)Y_\nu\big].
\end{aligned}
\]

The parameter count is

\[
2\times9+2\times2-8=14:
\]

two Hermitian matrices, two complex ratios, and the quotient by the common
\(PU(3)\) family basis.  These are not the same fourteen inputs as Gate 343:
the two Hermitian matrices are new flavour data unless another metric-bundle
principle fixes them.

## 6. Dirac-neutrino obstruction

Normalize the up overlaps into \(Y_u,Y_\nu\).  Perturbativity of the parent
spurions, \(\|H_0\|,\|F_{15}\|\le\sqrt{4\pi}\), and normalization of the
light vector give

\[
|r_h|\le5.05,
\qquad |r_f|\le15.15.
\]

For the Gate-343 Dirac-neutrino scale, the largest possible neutrino-induced
deformations of the down and charged-lepton matrices are then

\[
\epsilon_d\le1.46\times10^{-12},
\qquad
\epsilon_e\le3.64\times10^{-12}.
\]

By contrast, the best proportional approximations to the target up spectrum
miss the down and charged-lepton singular values by

\[
2.58\times10^{-4},qquad5.68\times10^{-4},
\]

respectively.  Weyl's singular-value bound therefore makes the mismatch
basis independent: the required shape deformations exceed the available
ones by about \(1.8\times10^8\) and \(1.6\times10^8\).

This also explains the CKM collapse.  Up to the negligible \(Y_\nu\) term,
\(Y_d\) is proportional to \(Y_u\), so their left Gram matrices commute.

## 7. Full-matrix RGE stress test

The numerical test gauge-fixes \(Y_u\) diagonal and parameterizes the second
Hermitian matrix with seven rephasing-fixed real coordinates.  It scans the
four inequivalent signs of the up eigenvalues, screens the best two branches
with full-matrix RGEs, and refines the winner with bounded evaluations.

The best point has

\[
|r_h|=0.01155,qquad |r_f|=0.003303,
\]

and fitted-to-target mass ratios

| species | generation 1 | generation 2 | generation 3 |
|---|---:|---:|---:|
| \(u\) | 1.237 | 2.146 | 0.893 |
| \(d\) | 0.00527 | 0.225 | 0.553 |
| \(\nu\) | 0.955 | 3.756 | 3.197 |
| \(e\) | 0.0104 | 0.0429 | 0.294 |

The Jacobian rank is \(13/14\).  The phase-free 40-to-80-step integration
change is \(0.0127\) standardized units, below \(4\times10^{-5}\) of the
failed-fit RMS; the Jarlskog change is \(6.94\times10^{-18}\).  The failure
is not an integration artifact.

## 8. Finite matching

For each heavy doublet \(H_A\), the matched Yukawa has the scheme-complete
form

\[
Y_f^-=Y_f^++\Delta\Gamma_f
-{1\over2}\Delta Z_{L,f}Y_f^+
-{1\over2}Y_f^+\Delta Z_{R,f}
-{1\over2}\Delta Z_hY_f^+.
\]

After the declared rotation, its generation tensors reduce to

\[
\Delta Y_f^{(A)}={1\over16\pi^2}
\left[a_AK_{A}K_A^\dagger Y_f
+b_AY_fK_A^\dagger K_A
+c_AK_AY_f^\dagger K_A\right]
\]

plus species mixing fixed by the Pati–Salam contractions.  The scalar masses,
quartics, tadpole prescription and finite angle counterterms determine
\(a_A,b_A,c_A\).  This is precisely the heavy/light matching information
that must be declared in a renormalizable completion; see
[Braathen, Goodsell and Slavich, *Eur. Phys. J. C* **79** (2019) 669](https://doi.org/10.1140/epjc/s10052-019-7093-9)
and the heavy-light effective-action analysis of
[Ellis et al., *JHEP* **08** (2017) 054](https://doi.org/10.1007/JHEP08(2017)054).

In the two-spurion branch, every \(K_A\) is fixed by \(H_0,F_{15},U_D\).
The loop curves the fourteen-dimensional image but does not create a third
independently normalized generation spurion.  A controlled one-loop
correction cannot repair a tree-level shape deficit of eight orders relative
to the only nonproportional Dirac-neutrino term.  In the unrestricted branch,
the loops are calculable after the many scalar inputs are chosen, but the
tree theory was already nonpredictive.

## 9. Programme consequence

Gate 347 replaces the previous “try \(H_{15}\)” instruction by a more precise
dichotomy:

\[
\boxed{
\begin{array}{ll}
\text{general four-spurion branch:}&\text{viable but flavour-input complete},\\
\text{predictive two-spurion Dirac branch:}&\text{closed negative},\\
\text{predictive two-spurion seesaw branch:}&\text{the next live route}.
\end{array}}
\]

The next gate should therefore introduce the smallest physically sourced
symmetric right-handed Majorana matrix, keep \(Y_\nu^D\) at the up-sector
scale, perform sequential seesaw matching, and rerun the combined
quark/charged-lepton/light-neutrino fit.  The parameter audit must distinguish
the source and scale of \(M_R\) from the already counted \(H_0,F_{15}\) data.

## 10. Reproducibility

Run

```text
scripts/347_h15_second_bidoublet_completion.py
```

The executable closes with

```text
Summary : 22 PASS, 0 FAIL
```

and checks the adjoint Clebsch, light/heavy rotation, general-branch
surjectivity, raw parameter cost, exact reduced-branch sum rules,
perturbative Dirac obstruction, full-matrix RGE fit and numerical stability.
