# Fermions from a common smooth origin: transparent propagation fixes the vacuum sign

9 September 2026. Analytic supplement for a common-origin restriction on the protected full-H interval. It uses the original mixed far sources \(P_+L/P_-R\) at both far endpoints, transparent interior interfaces, optionally separated by a finite central connector, and no independently adjustable fermion junction or endpoint delta operators. No numerical vacuum scan is performed.

**Result.** Let the canonically normalized Euclidean Dirac transfer across the complete oriented interval be
\[
 {\cal T}(p)=
 \begin{pmatrix}a(p)&b(p)\\c(p)&d(p)\end{pmatrix},
 \qquad ad-bc=1.
\]
For any finite real H-scalar mass profile and positive propagation speed, \(a,b,c,d>0\) at \(p>0\). The complete physical characteristic of each plus/minus internal pair, with its fixed overall sign chosen positive, is
\[
 {\cal D}(p,x)=bc+x,\qquad x=\sin^2(\theta/2).            \tag{1}
\]
Thus its endpoint ratio is \(ad/(bc)=1+1/(bc)>1\). Every pair strictly lowers its fermion angular energy towards the enhanced \(\pi\) endpoint. Any minimal gauge contribution nonnegative relative to its equal endpoint values reinforces that endpoint selection. Overall kinetic-weight profiles, transparent seams, real scalar mass profiles and finite source-preserving collars do not supply an escape.

The sign statement concerns the specified leading angular energy. It does not establish a quantum completion, calibrate an observable, or include extra boundary matter and independently chosen local operators.

## 1. What the common-weight construction actually fixes

For illustration, write the normal-direction part of a symmetrized Dirac action in the form
\[
 S_D=\int dy\,w(y)\left[
 \frac{i}{2}\bar\Psi\Gamma^y\overleftrightarrow{D_y}\Psi
 +v(y)i\bar\Psi\Gamma^\mu D_\mu\Psi
 -M(y)\bar\Psi\Psi\right],                              \tag{2}
\]
where \(w>0\), \(v>0\), and M is real and proportional to the identity in the full H representation and the common family space. The literal common-overall-weight model has \(v=1\). A positive lapse or relative propagation speed is accommodated by v.

For positive piecewise smooth w, the canonical field
\[
 \Phi=\sqrt{w}\,\Psi
\]
removes w from the symmetrized normal kinetic term: the two terms containing \(w'/w\) cancel. It also gives the positive four-dimensional kinetic norm \(\int dy\,v|\Phi|^2\). A varying overall w therefore does not, by itself, generate a freely chosen scalar Dirac mass, independent junction kinetic length or bridge magnitude.

At a smooth seam the canonical field is continuous. In the limit of a finite jump of w, the inherited gluing is continuity of \(\sqrt{w}\Psi\), with the fixed spin-frame orientation conversion if both edge coordinates are written outward from the seam. It is not an independent choice to keep the unnormalized field continuous across unequal weights. The normal Green current is the canonical one.

Use one global oriented interval for the derivation below. This avoids treating the fixed chirality signs caused by reversing an outward edge coordinate as tunable bridge data. In the earlier outward-source notation, the massless transparent seam is represented by \(k_{Js}=k_{Jl}=0\) and a unit-modulus bridge, with its phase fixed by the chosen canonical frames. This is a transparent-domain construction, not a singular boundary Hilbert space defined by deleting a positive norm from an unrelated boundary-dynamical theory.

All profiles here are finite on a finite interval, with integrable M, finite positive optical length, and nonsingular positive canonical norms. Singular profiles that change the domain are outside this construction.

## 2. Positive unimodular transfer for arbitrary scalar mass profiles

Let \(u\) denote the canonical left chiral amplitude and \(v_R=i\Phi_R\) the corresponding real Euclidean right amplitude, after a fixed Pauli-spin choice. Up to a fixed common sign convention for M, their transfer satisfies
\[
 \frac{d}{dy}
 \begin{pmatrix}u\\v_R\end{pmatrix}
 =
 \begin{pmatrix}
   M(y)&p\,v(y)\\p\,v(y)&-M(y)
 \end{pmatrix}
 \begin{pmatrix}u\\v_R\end{pmatrix}.                    \tag{3}
\]
The same matrix acts on every internal component. The Wilson rotation can consequently be placed entirely in the long-far projector; it commutes with this scalar transfer.

The generator has trace zero, so Liouville's determinant identity gives
\[
 \det{\cal T}=ad-bc=1.
\]
Its off-diagonal entries are positive for \(p>0\). Positivity of the associated first-order system, or its positive integral expansion after removing the diagonal M term, gives
\[
 a,d>0,\qquad b,c>0
\]
after any nonzero positive optical length. No assumption that M has one sign, is constant, or is small is required.

A useful stronger inequality controls the full momentum integral. Let
\(Z(y)=b(y)c(y)\) for the partial transfer from the short far endpoint to y. Equation (3) gives
\[
 Z'=p\,v(cd+ab)
 \ge2p\,v\sqrt{abcd}
 =2p\,v\sqrt{Z(1+Z)}.
\]
Integrating the derivative of \(\operatorname{arsinh}\sqrt Z\), with its limiting value zero at the initial endpoint, gives
\[
 bc\ge\sinh^2(p{\cal L}),\qquad
 {\cal L}=\int dy\,v(y)>0.                             \tag{4}
\]
The massless profile saturates this bound: all generators then commute and
\[
 {\cal T}_0=
 \begin{pmatrix}
  \cosh(p{\cal L})&\sinh(p{\cal L})\\
  \sinh(p{\cal L})&\cosh(p{\cal L})
 \end{pmatrix}.
\]
This direct differential inequality is valid for arbitrary finite real scalar M profiles.

## 3. Endpoint matching, including the physical half angle

Choose the short-far internal plus/minus basis \(e_+,e_-\). The original physical far source selection means that its forbidden complementary traces vanish:
\[
 \Phi_L(0)=Ue_+,\qquad i\Phi_R(0)=Ve_-.
\]
After the full interval transfer,
\[
 \Phi_L({\cal I})=aUe_++bVe_-,
 \qquad i\Phi_R({\cal I})=cUe_++dVe_-.
\]
At the long far endpoint use
\[
 e_+^\theta=
 \begin{pmatrix}\cos(\theta/2)\\\sin(\theta/2)\end{pmatrix},
 \qquad
 e_-^\theta=
 \begin{pmatrix}-\sin(\theta/2)\\\cos(\theta/2)\end{pmatrix}.
\]
The physical long-far forbidden traces are
\((e_-^\theta)^\dagger\Phi_L=0\) and
\((e_+^\theta)^\dagger i\Phi_R=0\). They give the exact two-amplitude matching matrix
\[
 \begin{pmatrix}
  -a\sin(\theta/2)&b\cos(\theta/2)\\
  c\cos(\theta/2)&d\sin(\theta/2)
 \end{pmatrix}
 \begin{pmatrix}U\\V\end{pmatrix}=0.                   \tag{5}
\]
Its determinant is
\[
 -ad\,\sin^2(\theta/2)-bc\,\cos^2(\theta/2)
 =-[bc+(ad-bc)x]=-(bc+x).
\]
This proves (1) directly in the global physical domain. It does not infer a determinant from a kinetic-only response or replace the spinor half angle by the adjoint angle.

There are no response denominators in (5). It is an initial-value characteristic built from the full transfer and the physical endpoint constraints. A fixed angle-independent normalization and orientation sign may be chosen once. In a paired relative determinant prescription its angular ratio is
\[
 \frac{{\cal D}(p,x)}{{\cal D}(p,x_r)}
 =\frac{bc+x}{bc+x_r}.                                \tag{6}
\]
If the interval is split into collars and an interior seam, every eliminated cap must be restored before comparing the absolute characteristic. The checks below show this explicitly in the massless case.

## 4. Transparent-seam and finite-connector cap checks

Take zero scalar mass and unit speed, with edge lengths \(L_s,L_l\), and put
\(t_s=\tanh(pL_s),t_l=\tanh(pL_l)\). In the preceding protected-junction response notation, the transparent seam has
\[
 s_+=t_s,\quad s_-=t_s^{-1},\qquad
 l_+=t_l^{-1},\quad l_-=t_l,\qquad g=1.
\]
The two endpoint determinants before restoring far caps are
\[
 A=\frac{(t_s+t_l)^2}{t_st_l},\qquad
 B=\frac{(1+t_st_l)^2}{t_st_l}.
\]
The full four-cap product is
\[
 C_{\rm far}=\cosh^2(pL_s)\cosh^2(pL_l)t_st_l.
\]
Therefore
\[
 C_{\rm far}[(1-x)A+xB]
 =\sinh^2[p(L_s+L_l)]+x,                              \tag{7}
\]
exactly as (1) requires. In particular the endpoint ratio is
\(\coth^2[p(L_s+L_l)]\).

A genuine free connector of positive length d has linked effective responses
\[
 pk_J(p)=\tanh(pd),\qquad
 |\lambda(p)|=\operatorname{sech}(pd),\qquad
 (pk_J)^2+|\lambda|^2=1.                              \tag{8}
\]
These are the two ends of one finite transfer, not independent local coefficients. Let \(t_d=\tanh(pd)\). The reduced endpoints become
\[
 A=\frac{[t_s+t_l+t_d(1+t_st_l)]^2}{t_st_l},
\]
\[
 B=\frac{[1+t_st_l+t_d(t_s+t_l)]^2}{t_st_l}.
\]
There is an additional connector cap \(\cosh^2(pd)\) per internal plus/minus pair. Multiplying by it and by \(C_{\rm far}\) gives
\[
 {\cal D}(p,x)=\sinh^2[p(L_s+L_l+d)]+x.                \tag{9}
\]
The fixed off-diagonal phase in a connector's polarized kernel can be absorbed into the canonical seam frames; its magnitude and cap in (8)–(9) cannot be varied independently.

An additional massless far collar with the same final source polarization likewise adds its positive length to the total interval. Its exact same-source response is \(\tanh(p\delta)\), so an effective kinetic notation would be \(k_{\rm eff}(p)=\tanh(p\delta)/p\), not a constant valid at arbitrary momentum. With scalar mass profiles, multiply the positive unimodular transfer matrices instead; sections 2–3 still apply.

In particular, replacing a complete finite collar by only its first low-momentum kinetic coefficient while treating the remaining junction or endpoint numbers independently can manufacture an apparent sign-changing momentum band at momenta where that truncation is no longer valid. The common-origin restriction must retain the linked momentum dependence or use the actual collar fields.

## 5. Zero modes, full counting and the fermion sign

Let
\[
 {\cal A}(y)=\int_0^y M(s)\,ds,\qquad
 I_\pm=\int dy\,v(y)e^{\pm2{\cal A}(y)}.
\]
The small-p transfer has
\[
 b=p\,e^{{\cal A}({\cal I})}I_-+O(p^3),\qquad
 c=p\,e^{-{\cal A}({\cal I})}I_++O(p^3).
\]
Consequently
\[
 {\cal D}(p,x)=x+p^2I_+I_-+O(p^4).                    \tag{10}
\]
At alignment there are exactly the two allowed opposite-chirality zero amplitudes per internal pair, with canonical profiles proportional to
\(e^{\cal A}e_+\) and \(e^{-{\cal A}}e_-\). Their positive norms are finite under the stated profile assumptions. They form one massless four-dimensional Dirac pair after ordinary Pauli-spin counting. For every \(x>0\), including the gauge-enhanced \(\pi\) endpoint, (10) is nonzero at p=0 and those zero modes are absent.

For the massless constant-speed interval, timelike continuation of (7) gives
\[
 {\cal D}(im,x)=x-\sin^2(m{\cal L}).
\]
Thus the complete normal characteristic has the integer towers at x=0, the half-integer towers at x=1, and the split roots
\(m{\cal L}=n\pi\pm\theta/2\) in between, with the ordinary signed-root and endpoint degeneracy conventions. This is a check on the full characteristic; no physical masses have been fitted.

There are eight internal pairs per family: three colour-up, three colour-down, one neutral and one charged-lepton pair. For three common families,
\[
 V_F(x)-V_F(x_r)
 =-\frac{24}{4\pi^2}\int_0^\infty dp\,p^3
             \log\frac{bc+x}{bc+x_r}.                 \tag{11}
\]
There is no extra Majorana half, unconstrained Nambu copy or additional spin multiplier. Equation (4) implies
\[
 0<\log\frac{bc+x}{bc}\le
       \log[1+x\,\operatorname{csch}^2(p{\cal L})]
\]
for \(x>0\), giving integrable infrared logarithms and exponentially decreasing ultraviolet angular dependence. The first x derivative is also integrable at x=0. The endpoint second x derivative can have the usual infrared logarithm and is not used.

Since \(bc>0\),
\[
 V_F'(x)=-\frac6{\pi^2}\int_0^\infty
                  dp\,\frac{p^3}{bc+x}<0.             \tag{12}
\]
Thus
\[
 V_F(x)>V_F(1)\qquad(0\le x<1).                        \tag{13}
\]
This all-momentum sign is independent of the overall positive weight profile, the real scalar mass profile, the positive speed, and any number of transparent finite collars.

## 6. Consequence for a minimal common-origin gauge-plus-fermion module

The [minimal hard-weld gauge determinant](PROTECTED_PARENT_VACUUM_2026-09-09_GAUGE.md) is nonnegative relative to its equal endpoint energies for every finite positive piecewise-constant simple-factor gauge density:
\[
 V_G(x)\ge V_G(1)=V_G(0).
\]
For a more general gauge-weight profile, the same conclusion can be used once it is proved for that gauge operator; the fermion argument does not substitute for a gauge-domain calculation.

Whenever this gauge premise holds, (13) gives
\[
 V_F(x)+V_G(x)>V_F(1)+V_G(1)
                   \qquad(0\le x<1).                 \tag{14}
\]
The \(\pi\) endpoint is therefore the strict global minimum of the specified leading angular energy. In particular this conclusion holds for arbitrary positive edge-density contrasts already covered by the minimal gauge calculation. Suppressing the gauge barrier cannot change the sign of the transparently generated fermion force.

A common positive geometry can therefore impose a real cross-sector restriction while still selecting an enhanced endpoint. Arbitrary real parent-scalar mass profiles do not evade this result. They modify \(bc\), spectra and normalization, but the coefficient of x remains exactly \(ad-bc=1\).

## 7. A local boundary mediator changes the assumptions without inserting an angle

One elementary way to leave this transparent common-origin class is to add a physical vectorlike fermion at a far boundary and mix one of its chiral components locally with the selected bulk source. For a positive canonical mediator norm, real mass \(M_B>0\), and mixing \(\mu\), the exact Gaussian Schur complement of its Dirac operator produces a positive source kinetic response
\[
 k_{\rm eff}(p^2)=\frac{|\mu|^2}{p^2+M_B^2}.            \tag{15}
\]
This follows by projecting the mediator inverse onto the two opposite chiral factors in the mixing: its scalar numerator is killed by the chiral projectors, while its momentum numerator supplies the kinetic term. The result is a tree-level Gaussian elimination, not a claimed loop beta function.

The dimensionless boundary response
\[
 z_{\rm eff}(p)=pk_{\rm eff}(p^2)
\]
has maximum \( |\mu|^2/(2M_B)\) at \(p=M_B\). It can exceed one for finite positive-norm inputs. In contrast, a massless source-preserving collar gives \(z=\tanh(p\delta)<1\). More generally, the two source responses inherited from one common scalar collar remain correlated by its unimodular transfer; they cannot be replaced by independent functions that ignore that relation.

If suitable boundary mediator channels make the short and long source-product signs differ over a momentum band, the preceding all-momentum alignment proof no longer applies. This identifies an algebraic way to remove the obstruction without a primitive Wilson-angle potential. It does not prove a broken minimum, nor explain the mediator parameters or protect a desired relation. Weak mediator mixing that leaves both relevant source products below one retains the aligned sign and does not suffice.

The full mediator determinant, its angle-independent far cap, its multiplicity and its actual residual-gauge representation must be retained. A far-local vectorlike mediator can be specified covariantly under the actual far group; an H-parent completion and any symmetry tying its parameters require an explicit construction. This adds physical boundary degrees of freedom and new data, so it is not an automatic consequence of the original common positive weight.

## 8. Scope and next test

The transparent common-origin scalar-profile class has an exact negative verdict for an interior global angular vacuum under the stated nonnegative gauge premise. This result is analytic and does not need a parameter scan.

A substantive successor must change an assumption responsible for (1), such as the internal or chiral transfer structure, the physical boundary matter or the endpoint domain. Merely changing a real scalar mass profile, a positive common kinetic weight, a finite collar length or a positive gauge-density contrast within the analyzed class cannot do it. Any proposed successor should derive its full transfer and caps before reducing it to a few local coefficients; otherwise the essential common-origin constraints can be lost.
