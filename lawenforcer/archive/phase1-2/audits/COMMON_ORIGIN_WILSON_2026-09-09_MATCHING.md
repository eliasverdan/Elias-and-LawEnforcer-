# Common-origin Wilson target: microscopic matching audit

Date: 2026-09-09. Analytic audit only; no numerical vacuum scan. This is a new module proposal, not an identification of additional fields inside the audited original action.

**Result.** One heavy vectorlike junction multiplet produces a genuine single-pole relation between its induced fermion kinetic terms and bridge. The same field produces a common-trace contribution to a **junction-local** gauge kinetic term. This is a conditional cross-sector matching construction, but it neither derives the four bulk gauge densities nor removes the allowed far-boundary freedom. With the minimal tree gauge block retained, the exact heavy-field Schur kernel still admits the matched-far-product counterexample whose strict global angular minimum is the enhanced pi endpoint. Independent symmetry-allowed bare terms, the free heavy mass and higher matching data prevent promotion of the induced relation to an unavoidable relation among total coefficients or observables.

## 1. Fixed domain and the historical matching lesson

The starting domain is the protected hard weld described in [the junction coefficient audit](PROTECTED_PARENT_JUNCTION_2026-09-09_COEFFICIENTS.md): actual diagonal

\[
H=(SU(4)\times\mathrm{Spin}(5))/\mathbb Z_2,
\qquad R=(\mathbf4,\mathbf4),\qquad \dim_{\mathbb C}R=16.
\]

The full short trace at the junction is left-sourced, the full long trace right-sourced. Denote these independent traces by \(\chi_{sL},\chi_{lR}\). A common physical family U(3) is retained. At fixed scalar background, the first-derivative boundary fermion action permits positive \(k_s,k_l\), a complex common Dirac bridge \(\lambda\), two short-far kinetic weights, and six long-far weights: twelve real inputs before phase quotients. The minimal Wilson calculation has four positive bulk gauge densities and omits localized gauge kinetic terms. Those omissions are matching conditions, not consequences of H.

The historical [boundary EFT microscopic matching no-go](../gates/300-399/BOUNDARY_EFT_MICROSCOPIC_MATCHING_NO_GO_v94.md) explicitly retains its negative microscopic result despite withdrawing its original theta13 prediction framing. A nonzero attractive exchange would conditionally permit Hubbard--Stratonovich matching, but the audited bare Y14 channel has zero exchange source: exact collar conjugation removes the relative DtN defect, and the requisite elementary source vertex is absent. A propagator or auxiliary-field rewrite cannot supply a missing interaction. Its old numerical scales are not inputs here. Introducing the heavy field below is a real change of field content and source couplings.

## 2. Exact one-heavy-Dirac Schur matching

Add one four-dimensional Dirac field Q in R at the welded junction, with a family triplet when retaining U(3). It couples to the actual single H connection at J. Write the CP-even heavy mass convention as \(M>0\); changing its complex mass phase can also shift topological matching data and is not an argument fixing those data. The quadratic additions are

\[
\bar Q(i\!\not\!D_J+M)Q
 +\mu_s\bar\chi_{sL}Q_R
 +\mu_l\bar Q_L\chi_{lR}+\mathrm{h.c.}
\tag{1}
\]

All internal and family maps in (1) are fixed identities. Gauge covariance does not fix the two complex mixing coefficients or M. Using \(\chi=\chi_{sL}+\chi_{lR}\) as notation does not identify the independent edge traces.

At a flat Euclidean background, let

\[
A=\mu_sP_R+\mu_l^*P_L,
\qquad B=\mu_s^*P_L+\mu_lP_R,
\qquad D_Q^{-1}=\frac{-i\!\not\!p+M}{p^2+M^2}.
\]

The exact Schur contribution is

\[
\begin{aligned}
\delta D_\chi&=-A D_Q^{-1}B\\
&=\frac{i\!\not\!p}{p^2+M^2}
 \bigl(|\mu_s|^2P_L+|\mu_l|^2P_R\bigr)
 -\frac{M}{p^2+M^2}
 \bigl(\mu_s\mu_lP_R+(\mu_s\mu_l)^*P_L\bigr).
\end{aligned}
\tag{2}
\]

Thus, with a bridge sign convention fixed by (1),

\[
\delta k_s(p)=\frac{|\mu_s|^2}{p^2+M^2},\qquad
\delta k_l(p)=\frac{|\mu_l|^2}{p^2+M^2},\qquad
\delta\lambda(p)=-\frac{M\mu_s\mu_l}{p^2+M^2}.
\tag{3}
\]

In particular,

\[
\boxed{|\delta\lambda(p)|^2=M^2\delta k_s(p)\delta k_l(p)}.
\tag{4}
\]

This is an identity among induced terms, including their full momentum dependence. It is not a freely imposed numerical equality. With the original five-dimensional trace normalization, \([\chi]=2\), \([Q]=3/2\), \([\mu]=1/2\), \([k]=-1\), \([\lambda]=0\); (4) is dimensionally consistent.

For \(p^2\ll M^2\), the leading local coefficients are

\[
\delta k_s=\frac{|\mu_s|^2}{M^2},\qquad
\delta k_l=\frac{|\mu_l|^2}{M^2},\qquad
\delta\lambda=-\frac{\mu_s\mu_l}{M}.
\tag{5}
\]

The higher derivative coefficients are fixed by expansion of the same denominator. Replacing (3) by (5) throughout a momentum integral extending to infinity is not an exact matching calculation.

At a separately fixed heavy mass and with no independent bare terms, (4) removes one real low-energy boundary parameter. If M itself is free, the three positive magnitudes \(M,|\mu_s|,|\mu_l|\) reproduce any positive \(k_s,k_l,|\lambda|\):

\[
M=\frac{|\lambda|}{\sqrt{k_sk_l}},\qquad
|\mu_s|=M\sqrt{k_s},\qquad |\mu_l|=M\sqrt{k_l}.
\tag{6}
\]

The resulting M must actually satisfy the assumed decoupling hierarchy. Equation (6) shows why simply naming a mediator does not reduce the physical infrared freedom when its scale is another unrestricted input.

## 3. Bare terms and additional heavy copies

H and family U(3) allow independently

\[
k_s=k_s^{(0)}+\delta k_s,\quad
k_l=k_l^{(0)}+\delta k_l,\quad
\lambda=\lambda^{(0)}+\delta\lambda.
\tag{7}
\]

Consequently the total coefficients do not satisfy (4). Setting all three bare pieces to zero at a specified ultraviolet matching scale is an additional microscopic boundary condition. Neither H covariance nor the vectorlike character of Q enforces it. Gauge and other allowed interactions require a renormalized matching prescription; the single-pole tree identity is not an asserted all-order closed family.

For several mediators of equal mass M, the induced coefficients are sums of mixing products. Cauchy--Schwarz gives

\[
|\delta\lambda(p)|^2\le M^2\delta k_s(p)\delta k_l(p),
\tag{8}
\]

with equality only for aligned rank-one mixing data. Unequal masses add distinct poles. H fixes the identity on R, but permits arbitrary masses and mixing matrices in heavy-copy space. Family U(3) similarly does not constrain that copy space.

The two short-far and six long-far coefficients are untouched by the local tree elimination in (2). A model also placing identical heavy fields and identical mixings at every far source would tend to generate identical far kinetics, which is itself a matched-product example. Different boundary mixings or masses can produce different products, but those differences would be new physical inputs requiring an origin.

## 4. What the same heavy field induces in the gauge sector

In the registered normalization

\[
b_4=2\operatorname{tr}_{\mathbf4,SU(4)},\qquad
b_5=2\operatorname{tr}_{\mathbf4,Spin(5)},\qquad
\operatorname{Tr}_R(F^2)=2b_4(F_4,F_4)+2b_5(F_5,F_5).
\tag{9}
\]

The index of R on either ideal is therefore 2 when \(b_a(T^A,T^B)=\delta^{AB}\). Let a localized gauge action be normalized as
\(\sum_a(z_{J,a}/4)b_a(F_{\mu\nu},F^{\mu\nu})\).
The pure-Q determinant yields equal ideal contributions. For \(N_Q\) identical Dirac copies of R, its leading logarithmic threshold in this convention is

\[
\delta z_{J,4}=\delta z_{J,5}
=\frac{N_Q}{6\pi^2}\log\frac{\Lambda^2}{M^2}
 +\hbox{finite scheme-dependent matching}.
\tag{10}
\]

Here \(N_Q=3\) for one family triplet. The coefficient follows from the ordinary Dirac index contribution \(b_f=(4/3)T(R)=8/3\) to the inverse-coupling logarithm. Equivalently the pure-Q vacuum-polarization logarithm has coefficient \(N_QT(R)/(2\pi^2)\int_0^1du\,u(1-u)\). Equation (10) describes this pure heavy determinant contribution, not the full threshold of an arbitrarily strongly mixed heavy-light system. Covariant heavy-fermion matching also generates other operators and their associated vertices; see [Ellis et al., The Fermionic Universal One-Loop Effective Action](https://arxiv.org/abs/2006.16260).

Because Q is four-dimensional and confined to J, (10) is **junction-local**. It is not a constant bulk density \(\rho_{e,a}\), nor can it be substituted for one in the old gauge determinant. An admitted nonzero localized gauge coefficient changes the flux boundary equation and must be included in a new Gaussian domain.

If the bare gauge terms are additionally set to zero in a declared scheme, eliminating M between (4) at zero momentum and (10) gives the conditional cross-sector expression

\[
\delta z_{J,a}=
\frac{N_Q}{6\pi^2}
\log\!\left(\frac{\Lambda^2\delta k_s\delta k_l}
{|\delta\lambda|^2}\right)
+\hbox{finite matching}.
\tag{11}
\]

This is a legitimate relation among specified induced contributions at different perturbative orders. It contains a cutoff/matching scale and scheme data, concerns a new boundary gauge operator, and is not an observable identity. H allows independent \(z^{(0)}_{J,4},z^{(0)}_{J,5}\), as well as the original four bulk density coefficients and far-localized gauge terms. The common representation trace of one matter loop does not remove these operators. The role of independent boundary gauge couplings despite known heavy spectra is illustrated directly in [Contino et al., Running and Matching from 5 to 4 Dimensions](https://arxiv.org/abs/hep-ph/0108102).

To induce an actual five-dimensional bulk density, the inducing field must propagate in the bulk or arise from an explicitly reduced higher-dimensional construction. For a massive five-dimensional field, the local heat-kernel factor multiplying its bulk F-squared coefficient contains, in a proper-time cutoff scheme,

\[
\begin{aligned}
\int_{\Lambda^{-2}}^\infty dt\,t^{-3/2}e^{-M_e^2t}
&=2\Lambda e^{-M_e^2/\Lambda^2}
 -2\sqrt\pi |M_e|\operatorname{erfc}(|M_e|/\Lambda)\\
&=2\Lambda-2\sqrt\pi|M_e|+O(M_e^2/\Lambda).
\end{aligned}
\tag{12}
\]

The overall spin and group coefficient is separate. Equation (12) displays the dimension-one, power-sensitive local coefficient, whose absolute value requires a bulk counterterm and ultraviolet matching. Identical local content, masses, regulator and proper geometry on the two edges give identical leading local contributions, regardless of unequal integration lengths. A density contrast requires additional local mass, multiplicity, volume or background differences. Boundary mixing then depends on the heavy boundary Green function,
\(\Sigma=\mu^\dagger G_{\rm heavy}(p;\partial,\partial)\mu\),
with independent mixings and boundary-domain data. H alone does not equate those data with the gauge coefficient. Such a proposal introduces new bulk towers and has a new full determinant.

## 5. Exact Gaussian inventory and loop-order bookkeeping

The block determinant identity is

\[
\det D_{\rm full}
=\det D_Q\,\det(D_{\rm light}-A D_Q^{-1}B).
\tag{13}
\]

At the flat Wilson background, a field confined to the H-preserving junction and coupled only to its tangential connection has a theta-independent \(\det D_Q\). Its theta dependence after mixing with graph matter is encoded in the Schur determinant. Counting the full mixed determinant and then adding another heavy determinant would double count. Conversely, discarding the heavy factor is justified only for the relative angular energy in this background, not as an identity of full physical spectra: timelike poles and cancellations must be assessed from (13).

One family-triplet Q adds 48 ordinary four-dimensional Dirac internal components before mixing. Its two Lorentz chiralities cancel its local gauge anomaly. These are new fields; there is no Majorana half-weight or extra Nambu copy. The old 24 physical graph Dirac-pair factors are still a useful internal decomposition of the Schur block, but they are not by themselves the Gaussian inventory of the enlarged theory.

Gauge-covariant completion of (2) includes the vertices accompanying the derivative form factor and commutator/higher operators. Keeping only a free momentum kernel for a loop calculation with external gauge fields would omit necessary matching data. Separating hard matching from light-field contributions is a standard part of functional matching, rather than counting the same infrared loop twice; see [Fuentes-Martin, Portoles and Ruiz-Femenia, Integrating out heavy particles with functional methods](https://arxiv.org/abs/1607.02142).

There is also a loop-order distinction. With an ordinary nonzero tree gauge action, (10) is of order hbar. Inserting that correction into the gauge one-loop vacuum determinant first changes the vacuum at order hbar squared. The exact tree Schur kernel (2), by contrast, belongs in the enlarged fermion one-loop determinant. Treating an induced gauge term as a leading kernel requires a declared Wilsonian or resummed power counting, and a purely induced gauge action needs an additional ultraviolet premise and control of its expansion. These alternatives cannot be silently combined.

For a local low-energy truncation, the coupled system must have the required physical heavy gap, not merely a large bare block mass M. The Wilson scale suggests \(MT\gg1\), where \(T=L_s+L_l\), but this is a necessary scale separation to check, not a proof of that gap. Use either the full rational kernel with (13), or a controlled low-energy region together with full-theory matching; do not integrate a truncated polynomial beyond its validity.

## 6. The matched-far-product counterexample survives this mediator

At each positive Euclidean momentum, (3) adds a positive scalar identity to each junction kinetic response and a common bridge. It does not change the difference between the plus/minus responses on the same edge. The physical pair determinant retains the affine angular form

\[
D(p,x)=A(p)+x\Delta(p),\qquad
x=\sin^2(\theta/2),\qquad
\Delta=|\lambda(p)|^2(s_+-s_-)(l_--l_+).
\tag{14}
\]

The [previous fermion theorem](GAUGE_RESTRICTION_VACUUM_2026-09-09_FERMIONS.md), section 5, identifies the response-difference signs through the factors \(p^2k_ak_b-1\), also for arbitrary real constant H-scalar bulk masses. Therefore positive far coefficients obeying

\[
k_{s+}k_{s-}=k_{lD}k_{lS}
\tag{15}
\]

for each pair give \(\Delta\ge0\), strictly away from isolated momenta when both mixings are nonzero. Equal positive far kinetics are a finite admissible example. This argument uses only the pointwise positivity and common internal form of the junction terms, so it applies to the exact momentum-dependent (3), not merely (5).

The heavy cap in (13) is theta independent. Consequently its fermion contribution satisfies \(F(x)>F(1)\) for \(x<1\). With the current minimal tree gauge block, every positive gauge-density tuple obeys \(G(x)\ge0=G(1)\), giving

\[
F(x)+G(x)>F(1)+G(1),\qquad 0\le x<1.
\tag{16}
\]

Thus this genuine one-pole restriction on the junction fermion action does not eliminate the strict enhanced pi vacuum while the far products remain free. A restriction on the gauge densities plus (4), by itself, still admits this example. It does not require vanishing mixing, singular coefficients, or a low-momentum approximation.

Equation (16) is stated for the minimal gauge block, including the consistent leading one-loop interpretation above. If a localized gauge term such as (10) is promoted to a leading domain input, its new determinant must be derived before extending the gauge inequality. This note supplies no unperformed calculation for that altered domain.

## 7. Common measures and collars: what must actually be supplied

A common positive geometric weight can multiply a gauge action and a fermion bulk measure. Canonical normalization of the fermion then changes the numerical coefficients used for its boundary traces. This is a normalization relationship once an action and domain are specified. It does not alone generate a bridge source, choose its coefficient, or force unequal far response products.

A coordinate reparametrization does not create physical local density contrast; proper length and the transformed normal kinetic operator must be treated together. Likewise exact transport/conjugation of a collar DtN map cannot be interpreted as a new relative defect term. This is precisely the structural limitation identified by the historical matching audit, not a rule forbidding real new collars or fields.

A physical collar construction can be substantive if it specifies its local gauge and fermion action, transverse normalization, source polarizations, and junction matching. Eliminating it then determines an actual response kernel, its induced gauge operators and its physical tower. To claim a common origin, the same microscopic data must produce both quantities in the same normalization and approximation. Any independent endpoint mixing, bare localized term, different factor-specific gauge metric or heavy threshold remains part of the coefficient freedom until explicitly restricted. Smooth gluing and absence of all defect operators are stronger premises than the present hard gauge weld.

The parallel geometry calculation can test a specified collar module. The present matching result neither presupposes its answer nor imports an unexplained relation between bulk density and boundary kinetic length into (14).

## 8. Sharp outcome and next criterion

The useful constructive output is the exact rank-one matching identity (4), the associated higher derivative form factor, and the conditional localized gauge threshold (10). The obstruction is equally concrete: a four-dimensional junction mediator does not determine bulk gauge contrast or far response products, its mass and allowed bare terms remain inputs, and the matched-product symmetric vacuum survives its exact Schur kernel.

A stronger common-origin successor must specify a finite microscopic module that maps the same declared data to both the gauge density/profile and the relevant far-boundary response products. It must also state the allowed bare matching terms, include the added Gaussian spectrum, and demonstrate the heavy-gap and loop-order approximation used. Excluding (15) by a derived domain or coefficient relation would then be a substantive new test. Merely setting those products unequal, or setting bare counterterms to zero because that gives a useful vacuum, would add the desired restriction as an input. No unavoidable observable relation or positive Wilson-vacuum result is asserted by this audit.
