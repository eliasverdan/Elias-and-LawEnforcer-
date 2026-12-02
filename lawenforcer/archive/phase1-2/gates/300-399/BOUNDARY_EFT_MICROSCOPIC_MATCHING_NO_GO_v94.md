> # PARTLY STALE — the original θ₁₃ framing is SUPERSEDED
> **Withdrawn:** SC310's original framing of θ₁₃-activation as a *positive
> prediction*; the current script replaces it with the discriminator framing.
> **Stands:** the executive result — the conditional coefficient computation,
> and the negative close of the minimal microscopic `Y^14` matching.
> **Successor:** `y14_session_ledger.md`.

# Microscopic matching of the boundary generation field

## Executive result

The coefficient computation can be completed conditionally, but the minimal
microscopic \(Y^{14}\) matching closes negatively.

For a nonzero attractive ALE-exchange operator, canonical
Hubbard--Stratonovich localization fixes

\[
 m_{0,\mathrm{tree}}^2=M_\partial^2,
 \qquad
 y_R=g_\partial,
 \qquad
 G_4=\frac{g_\partial^2}{M_\partial^2},
 \qquad
 \lambda_{R,\mathrm{tree}}=0.
\]

The fermion determinant then computes the running mass, quartic, exact gap
equation and critical coupling. However, in the strictly audited bare
construction:

\[
 G_4^{\mathrm{bare}}=0,
 \qquad y_R^{\mathrm{bare}}=0.
\]

The reason is structural: exact collar conjugation kills the relative DtN
source, and the existing field content contains no elementary Majorana
vertex that could source the ALE propagator. At zero \(G_4\), the
Hubbard--Stratonovich field decouples; it does not acquire a finite predicted
mass.

A deliberately generous universal gravitational benchmark,
\(G_4=1/(M_{\rm Pl}^{\rm red})^2\), is also decisively subcritical. At the
paper's \(M_X=1.03\times10^{16}\,\mathrm{GeV}\), its dimensionless strength
misses the critical value by

\[
 9.4479\times10^6.
\]

The neutral and Dirac computations also close negatively: the neutral
Majorana sector has two independent reduced coefficients and does not predict
\(\beta/\alpha\); two independent nonproportional Dirac tensors can lift the
degeneracies, but their species weights are not selected by the current
geometry.

Thus SC309 remains a correct conditional boundary-EFT field construction.
SC310 proves that the presently audited bare \(Y^{14}\) channel does not
activate it. A positive microscopic completion would require a new strong
boundary interaction or a new source channel.

The audit is scripts/310_boundary_eft_microscopic_matching.py
(58/58 PASS).

## 1. Canonical localized action

The normalized charged Majorana tensor from SC309 is

\[
 T_{0L}=\sqrt{\frac{39}{334}}\,C_{0L}.
\]

Since \(C_{0L}\) has two nonzero eigenvalues \(\pm\sqrt2\),

\[
 T_{0L}^{\dagger}T_{0L}
 \sim
 \operatorname{diag}
 \left(\frac{39}{167},\frac{39}{167},0\right),
\]

and

\[
 \operatorname{tr}(T_{0L}^{\dagger}T_{0L})
 =\frac{78}{167}.
\]

Let \(\rho\) be the canonically normalized charged collective field. The
localized boundary action is

\[
 \mathcal L_{\rm HS}
 =
 \frac12(\partial\rho)^2
 \frac12M_\partial^2\rho^2
 \frac{g_\partial}{2}\rho\,
 \nu_R^TC T_{0L}\nu_R+\mathrm{h.c.}
\]

up to the wavefunction convention at the matching scale. Eliminating
\(\rho\) gives the four-fermion coefficient

\[
 G_4=\frac{g_\partial^2}{M_\partial^2}.
\]

Consequently the exact tree matching relations are

\[
 \boxed{
 m_{0,\mathrm{tree}}^2=M_\partial^2,
 \qquad
 y_R=g_\partial,
 \qquad
 \lambda_{R,\mathrm{tree}}=0.
 }
\]

The four quantities listed as independent in SC309 are therefore not
independent after an exchange operator is specified. The genuine remaining
microscopic datum is \(G_4\), together with the matching scale and
renormalization prescription.

## 2. Wilsonian mass and quartic

Let

\[
 t^2=\frac{39}{167}
\]

be the squared nonzero eigenvalue of \(T_{0L}\). Integrating the two massive
Majorana eigenchannels over the shell
\(\mu<|p|<\Lambda\) gives, in the sharp Euclidean cutoff convention,

\[
 m_R^2(\mu)
 =
 M_\partial^2
 -
 \frac{g_\partial^2t^2}{4\pi^2}
 \left(\Lambda^2-\mu^2\right),
\]

and

\[
 \boxed{
 \lambda_R(\mu)
 =
 \frac{g_\partial^4t^4}{2\pi^2}
 \log\frac{\Lambda}{\mu}
 =
 \frac{g_\partial^4}{2\pi^2}
 \left(\frac{39}{167}\right)^2
 \log\frac{\Lambda}{\mu}>0.
 }
\]

The logarithmic coefficient is the Wilsonian one-loop coefficient in this
normalization; finite terms depend on the subtraction convention. The
criticality result below is more robustly expressed through the unexpanded
fermion determinant.

## 3. Exact determinant and gap equation

For

\[
 x=g_\partial^2t^2\rho^2,
\]

define

\[
 I_\Lambda(x)
 =
 \int_{|p|<\Lambda}\frac{d^4p}{(2\pi)^4}
 \log\left(1+\frac{x}{p^2}\right).
\]

The exact integral is

\[
 I_\Lambda(x)
 =
 \frac{1}{32\pi^2}
 \left[
 \Lambda^2x
 +\Lambda^4\log\left(1+\frac{x}{\Lambda^2}\right)
 -x^2\log\left(1+\frac{\Lambda^2}{x}\right)
 \right].
\]

The two nonzero Majorana eigenchannels give

\[
 V_{\rm eff}(\rho)
 =
 \frac12M_\partial^2\rho^2
 -2I_\Lambda(g_\partial^2t^2\rho^2).
\]

Its curvature at the origin is

\[
 V_{\rm eff}''(0)
 =
 M_\partial^2
 -
 \frac{g_\partial^2t^2\Lambda^2}{4\pi^2}.
\]

Writing

\[
 \gamma=G_4\Lambda^2
 =\frac{g_\partial^2\Lambda^2}{M_\partial^2},
\]

the exact critical strength is

\[
 \boxed{
 \gamma_c
 =
 \frac{4\pi^2}{t^2}
 =
 4\pi^2\frac{167}{39}
 =
 169.048608716095\ldots .
 }
\]

For \(\gamma>\gamma_c\), put

\[
 r=\frac{g_\partial^2t^2\rho_\star^2}{\Lambda^2}.
\]

The nonzero gap is the unique positive solution of

\[
 1
 =
 \frac{\gamma}{\gamma_c}
 \left[
 1-r\log\left(1+\frac1r\right)
 \right].
\]

The exact potential is bounded at large \(\rho\), and the two nonzero
solutions \(\pm\rho_\star\) lie below the symmetric point. Thus the
supercritical phase is not an artifact of the quartic truncation.

## 4. Strict bare matching

The relative boundary construction has two previously proved properties:

1. the exact conjugate DtN defect vanishes;
2. no elementary Majorana source vertex exists in the transferred finite
   field content.

The affine-\(E_6\) Green tensor is therefore a propagator with no linear
source in this channel. The strict matching coefficient is

\[
 \boxed{
 G_4^{\rm bare}=0,
 \qquad
 y_R^{\rm bare}=0.
 }
\]

At \(G_4=0\), the Gaussian localization should not be interpreted as a new
finite-mass field. Formally \(M_\partial/g_\partial\to\infty\): the collective
field decouples. Hence the bare theory supplies neither a finite
\(m_0^2\) nor a nonzero \(\lambda_R\) for this field; those coefficients only
exist after a nonzero exchange operator has been added or derived.

This refines the earlier wording “not yet computed.” In the strictly audited
minimal channel, the coefficient is computed and equals zero. An undiscovered
different \(Y^{14}\) source channel could change the result, but would be new
structure relative to the present construction.

## 5. Universal gravitational benchmark

As a generous upper benchmark, ignore the chirality and Majorana-channel
obstructions and assign the universal Planck-suppressed strength

\[
 G_4^{\rm grav}
 =
 \frac{1}{(M_{\rm Pl}^{\rm red})^2},
 \qquad
 M_{\rm Pl}^{\rm red}=2.435\times10^{18}\ {\rm GeV}.
\]

At the two existing \(Y^{14}\) scales,

\[
 M_X=1.03\times10^{16}\ {\rm GeV},
 \qquad
 \Lambda_{\det}=7.46\times10^{14}\ {\rm GeV},
\]

one obtains

\[
 G_4^{\rm grav}M_X^2
 =1.78927\times10^{-5},
\]

\[
 G_4^{\rm grav}\Lambda_{\det}^2
 =9.38598\times10^{-8}.
\]

Compared with \(\gamma_c=169.0486\), the strength deficits are

\[
 \frac{\gamma_c}
 {G_4^{\rm grav}M_X^2}
 =9.44790\times10^6,
\]

and

\[
 \frac{\gamma_c}
 {G_4^{\rm grav}\Lambda_{\det}^2}
 =1.80110\times10^9.
\]

Equivalently, at \(M_X\) the required exchange amplitude is

\[
 \left(\frac{g_\partial}{M_\partial}\right)_{\rm crit}
 =
 \frac{\sqrt{\gamma_c}}{M_X},
\]

which is

\[
 3073.74
\]

times \(1/M_{\rm Pl}^{\rm red}\). Order-one geometric factors cannot bridge
this gap. Even the formal strong value \(g_\partial=4\pi\) with
\(\Lambda=M_\partial\) gives \(g_\partial^2=157.91<\gamma_c\).

## 6. Neutral Majorana sector

The bilinear charge-zero sector is

\[
 \operatorname{span}_{\mathbb C}
 \left\{
 E_{00},
 E_{12}+E_{21}
 \right\}.
\]

Both tensors are pointed/Galois admissible and Frobenius orthogonal.
Therefore the symmetry leaves two independent neutral reduced coefficients.
There is no unique neutral diagonal field.

The common affine kernel supplies

\[
 M_0
 =
 D E_{00}+O(E_{12}+E_{21}),
\]

and

\[
 M_C=M_1+M_2
 =
 O C_{0L}+D(E_{11}+E_{22}),
\]

with

\[
 \|M_C\|_F^2=2\|M_0\|_F^2.
\]

The three immediate normalization prescriptions give

\[
 \left(\frac{\beta}{\alpha}\right)_{\rm common}=1,
\]

\[
 \left(\frac{\beta}{\alpha}\right)_{\rm unit\ Frobenius}
 =\frac1{\sqrt2}=0.707106\ldots,
\]

and

\[
 \left(\frac{\beta}{\alpha}\right)_{\rm equal\ canonical\ line}
 =\sqrt{\frac{71}{167}}
 =0.652035\ldots .
\]

The required value is

\[
 \left(\frac{\beta}{\alpha}\right)_\star
 =0.976379819303\ldots .
\]

None of the intrinsic normalizations produces it. More fundamentally, the
two neutral reduced coefficients can be varied independently without
violating the stated symmetries. Therefore \(\beta/\alpha\) is not a
prediction of the current boundary data.

## 7. Dirac intertwiners

Each individual projected kernel \(M_s\), \(s=0,1,2\), has singular values

\[
 \{|D|,|O|,|O|\}.
\]

Scalar rescaling cannot lift the repeated pair. The one-sector
charged-lepton and Dirac-neutrino Hermitian Grams commute.

Two linearly independent tensors are sufficient algebraically. For example,

\[
 M_e=M_0+a_eM_1,
\qquad
 m_D=M_2+a_\nu M_1
\]

has nondegenerate singular values and

\[
 [M_eM_e^\dagger,m_Dm_D^\dagger]\ne0
\]

for generic \(a_e\ne a_\nu\). SC310 checks this explicitly.

This is an existence statement, not a prediction. The exact boundary
geometry supplies the supports \(M_0,M_1,M_2\), but it supplies no rule
selecting the nonproportional species coefficients \(a_e,a_\nu\). A common
coefficient vector makes the species matrices proportional and their Grams
commute.

The minimal Dirac completion therefore requires:

\[
 \boxed{
 \text{two independent tensor supports per relevant species}
 +
 \text{nonproportional species matching coefficients}.
 }
\]

The second item is new Wilson data in the present construction.

## 8. Microscopic matching theorem

### Minimal-channel matching no-go

Assume:

1. the pointed regular coefficient datum and affine-\(E_6\) Green form;
2. the exact conjugate collar/DtN matching;
3. the currently recovered finite spectral field content;
4. no additional boundary source or species-dependent Wilson vertex.

Then:

1. conditional localization of a nonzero exchange operator would give
   \(m_{0,\rm tree}^2=M_\partial^2\), \(y_R=g_\partial\), zero tree quartic,
   and the loop coefficients above;
2. its exact supercritical threshold is
   \(G_4\Lambda^2>169.048608716095\ldots\);
3. the strict intrinsic exchange coefficient in the audited channel is zero;
4. even universal Planck exchange is many orders of magnitude subcritical;
5. the neutral sector does not determine \(\beta/\alpha\);
6. Dirac degeneracy lifting requires nonproportional species coefficients
   not fixed by the geometry.

Therefore the current \(Y^{14}\) construction does not microscopically
activate the SC309 boundary generation field and does not complete the
Majorana/Dirac flavour operators. A positive completion requires an
additional strong boundary interaction or a genuinely new geometric source
channel.
