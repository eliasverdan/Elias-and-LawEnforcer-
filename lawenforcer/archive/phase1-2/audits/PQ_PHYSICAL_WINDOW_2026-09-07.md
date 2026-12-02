# Physical PQ window: a bounded exclusion and a conditional Wilson replacement

7 September 2026. This successor preserves the earlier construction and all
frozen programme artifacts. The original two-scalar spectrum fails a deliberately
optimistic physical-input quality/running test. A product-gauge extension that
initially looked promising also fails its full Abelian and Yukawa tests. Those
negative results are retained. A different, explicitly specified five-dimensional
Wilson axion has a conditional numerical quality window with substantial margins.
Its UV locality/gap assumption, radius stabilization and cosmological history are
new inputs; it is not a verified window of the frozen metric-bundle graph or a
quantum-gravity completion.

## 1. Inputs and what is being tested

Use \(\alpha_s(M_Z)=0.1180\pm0.0009\), the
[PDG 2025 QCD average, equation (9.25)](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-qcd.pdf),
\(M_Z=91.1876\) GeV and a sharp top matching scale 172.5 GeV. The executable
integrates the two-loop QCD equation below any new threshold. For hypercharge it
uses \(g_Y(m_t)=0.3583\), the reference NNLO matching value in
[Buttazzo et al., equation (59)](https://arxiv.org/pdf/1307.3536), followed by
one-loop threshold running. That older electroweak matching reference is used at
the precision needed here, not mislabelled a new 2026 precision fit; percent
matching variations must be included before a precision model claim.

The susceptibility is tied to real QCD, not chosen independently of its measured
coupling: \(\chi^{1/4}=75.6(1.8)(0.9)\) MeV from
[Borsanyi et al., page 3](https://arxiv.org/pdf/1606.07494). The exclusion uses
the generous upper value 85 MeV and \(|c|\ge1/3\); the constructive quality bound
uses the conservative lower value 70 MeV. The target is a **phase-independent**
new-breaking contribution below \(10^{-10}\). A deliberately aligned breaking
phase can evade such a bound, but its alignment would be further strong-CP input.

The physical normalization matters. For the old equal-VEV slice F=f,
\[
 f_a=\frac{f}{3\sqrt{N^2+1}},\qquad m_a^2f_a^2=\chi.       \tag{1}
\]
It is incorrect to call f itself the physical axion decay constant. All scales
and masses below are in GeV unless indicated otherwise.

There is also a programme-specific restriction. The frozen graph has KK towers
and a boundary cutoff. SM-only running above those thresholds would not be its
running. Sections 2–3 test a **supplied four-dimensional SM/PQ continuation**;
sections 4–8 supply a different five-dimensional continuation and include its
gauge towers. Neither is silently identified with the frozen graph. Their
integration would require an action/domain/scale rematch.

## 2. Bounded exclusion of the original spectrum

For even \(6\le N\le20\), \(10^9\le f=F\le10^{12}\), ordinary heavy
thresholds at or below f, and the old field content without a new colour gauge
completion, let \(L_M=\log(M/f)\). The first allowed scalar monomial gives
\[
 \Lambda_b^4=|c|f^4\,2^{-(N-1)/2}e^{-(N-3)L_M}.              \tag{2}
\]
The sqrt(2) factor is included. To guarantee the leading phase-independent
quality bound requires
\[
 L_M\ge L_Q=
 \frac{\log[|c|f^4/(3\epsilon\chi)]-(N-1)\log2/2}{N-3}.     \tag{3}
\]

For an intentionally optimistic running comparison, remove the mirror coloured
pack entirely and delay every ordinary triplet to f. Both changes enlarge the
allowed window. Above f the remaining 3N Dirac triplets give
\(b_0=7-2N\). Use the generous SM inverse-coupling envelope
\[
 U(f)=\frac1{4\pi(0.1180-3\cdot0.0009)}
 +\frac{23/3}{8\pi^2}\log\frac{172.5}{91.1876}
 +\frac7{8\pi^2}\log\frac f{172.5}+0.15.                    \tag{4}
\]
The added 0.15 is much larger than the integrated two-loop SM correction over
this range: with \(g_s^2\le4\pi(0.1207)\), its simple upper estimate is below
0.071. Thus (4) is a stated, conservative perturbative/matching envelope, not an
all-orders theorem about arbitrary UV dynamics. In the one-loop new-matter test
even avoiding a Landau pole requires
\[
 L_M< L_{\mathrm{pole}}=\frac{8\pi^2U(f)}{2N-7}.                 \tag{5}
\]

The difference \(L_Q-L_{\rm pole}\) is affine in \(\log f\), with slope
\((N-7)/[(N-3)(2N-7)]\). Its minimum is therefore at an endpoint of the f
interval, not at a sampled interior point. With the favourable \(|c|=1/3\)
and \(\chi^{1/4}=85\) MeV the endpoint minima are:

| N | Minimum gap \(L_Q-L_{\rm pole}\) | Endpoint f |
|---:|---:|---:|
| 6 | 0.7755 | 10^12 |
| 8 | 2.2051 | 10^9 |
| 10 | 1.9162 | 10^9 |
| 12 | 1.5946 | 10^9 |
| 14 | 1.3334 | 10^9 |
| 16 | 1.1278 | 10^9 |
| 18 | 0.9644 | 10^9 |
| 20 | 0.8323 | 10^9 |

Thus no cutoff, even above Planck, satisfies these two optimistic tests in the
stated class. The actual mirror and sub-f thresholds worsen the one-loop result.
The standard two-loop gauge coefficient \(b_1=26-38N\) also increases the UV
growth. This conclusion is not extrapolated to arbitrary large Yukawas, a
nonperturbative fixed point, unequal VEVs or a changed gauge sector.

Increasing N without checking multiplicities is not a controlled escape. If
\(3Ng_s^2(M)/(16\pi^2)\le1/4\), still discarding the mirror, (5) becomes
\[
 L_M\le\frac{8\pi^2[U(f)-3N/(4\pi^2)]}{2N-7}.             \tag{6}
\]
The same endpoint argument and exact finite N list exclude every even N from 6
to 100 in this registered envelope. Negative right sides already violate the
coupling criterion at f. In fact \(U(f)<2.90\) throughout the stated f range,
whereas \(3N/(4\pi^2)>3.03\) for N>=40. Thus all larger N already fail the
initial multiplicity criterion, without any scan of an infinite family.
This is a bounded exclusion with specified running
assumptions, not a universal theorem excluding every possible axion model.

## 3. The product-gauge repair fails an additional joint test

A gauge-covariant attempted repair is
\(G_{\rm SM}\times U(K)\times U(1)_X\times U(1)_V\), with a rank-three
link in \(E_K\otimes E_3^*\) and K−3 U(K)-fundamental Higgs columns. All link
fields have X=V=0. Their combined matrix H has potential
\(\lambda_H\operatorname{Tr}(H^\dagger H-v^2I_K)^2\) and vacuum \(H=vI_K\),
locking U3 to the appropriate subgroup of U(K). The original chiral SM remains
in its original gauge factor; it is not incorrectly treated as incomplete U(K)
matter. Each generalized PQ pack contains three fundamental Diracs, one det(E_K)
Dirac and 3K−1 sterile Diracs, with the old X and V charge pattern. The index
\(3I(E_K)-I(\det E_K)-(3K-1)I(1)=c_1^2-3c_2\), local anomaly cancellation,
representation-target spin-bordism proof and polynomial selection rule survive.

There are 6K Dirac components per pack. H has \(2K^2\) real components; locking
eats \(K^2\), leaving \(K^2\) physical radial modes and \(K^2\) massive gauge
vectors. These are major new physical inputs. They do not belong in the retained
programme's spectrum unless this alternative is actually adopted.

The colour matching is
\(g_s^{-2}=g_{3,\rm UV}^{-2}+g_K^{-2}\), not equality with one parent coupling.
For central U(K) charge C=1 on its fundamental, the unbroken hypercharge embedding
is \(e=(-1/K,1,0,0)\) in the Abelian basis (C,Y_SM,V,X), plus a traceless
SU(K) contribution \(2(1/3-1/K)/g_K^2\). One-loop charge sums, including the
link scalars, are
\[
 B_{CC}=\tfrac43(N+1)(K^2+3K)+K^2/3,\quad
 B_{YY}=41/6+K/9,\quad B_{CY}=K/3,
\]
\[
 B_{CV}=8K(N+1)/3,\quad B_{VV}=8K(N+1),\quad
 B_{XX}=8KN(N+1)+4(1+N^2)/3.                                \tag{7}
\]
In particular the mixed entries cannot be dropped. For any positive cutoff
kinetic matrix K_UV, a necessary hypercharge condition is
\[
 g_Y^{-2}(\mu_*)\ge\frac{2(1/3-1/K)}{g_K^2(\mu_*)}
 +\frac{\log(M/\mu_*)}{8\pi^2}\,e^TBe,                    \tag{8}
\]
up to the explicitly included, negligible V Schur correction for the tiny V
coupling in the witness. A negative remaining quadratic form cannot be repaired
by reallocating diagonal C/Y couplings or inventing kinetic mixing.

The tested point N=14,K=20, \(f_a=3\cdot10^9\),
\(f=F=1.26321\cdot10^{11}\), y=0.5, \(\mu_*=f\), \(M=4\cdot10^{16}\)
has a favourable polynomial-quality contribution \(1.22\cdot10^{-14}\).
Nevertheless measured QCD running gives \(g_s^2(\mu_*)=0.4625\), and measured
hypercharge running including its lower PQ threshold gives
\(g_Y^{-2}(\mu_*)=5.4962\). With an equal inverse colour split, the SU(K)
piece is 0.6126. The remaining Abelian quadratic form at M is negative:
the proportional C/Y solution has coefficient −0.006463 and negative kinetic
eigenvalues. This is a failed model, not a viable point.

Independently, its ordinary scalar Yukawa trace is
\(6KNy^2/(16\pi^2)=2.66\), already uncontrolled. Reducing y improves that
trace but lowers the heavy thresholds and worsens the running window. The
executable preserves the failed point and a 10% beta stress test. We do not
claim a no-go for every product-gauge variant, but this candidate cannot be
advertised as a physical PQ solution.

Replacing U(K) by a traceless larger group can move the Abelian obstruction,
but changes the matched PQ character. A product colour theory can also have
independent parent theta angles and small-instanton potentials. Their alignment
must be proved, not assumed from positive perturbative beta functions. These
issues are reasons to stop escalating this particular spectrum.

## 4. A different replacement: an interval Wilson axion

Supply a standalone five-dimensional local EFT on \(X^4\times[0,\ell]\).
The faithful SM gauge fields propagate in this interval, with all light chiral
SM fermions and the ordinary Higgs on one boundary. Add a compact U(1)_PQ
connection B. Use absolute gauge boundary conditions for SM fields: A_mu has
Neumann conditions and its A5 partner has no zero mode. Use relative conditions
for B: its tangential boundary connection B_mu is fixed to zero. In a relative
Hodge gauge, B5 has the Neumann representative and a physical zero mode. The
Neumann condition on B5 is gauge fixing, not a claimed invariant restriction
under every allowed gauge map.

Allowed PQ gauge maps are identity at both boundaries. Their connected lifts
have zero endpoint values, but disconnected relative maps can have
\(\lambda(\ell)-\lambda(0)=2\pi n\). Thus
\[
 \theta(x)=\int_0^\ell B_5(x,y)\,dy,\qquad\theta\sim\theta+2\pi. \tag{9}
\]
There is no extra massless PQ vector. Relative gauge invariance also forbids
local bulk or boundary potentials for B5: the normal derivative of an endpoint
identity gauge parameter is unrestricted. A local boundary term B5² is not
gauge invariant.

Supply the quantized mixed term
\[
 S_{\rm mix}=\int_{X\times I}B\wedge\mathcal C_3(F),\qquad
 \mathcal C_3=c_1(E_3)^2-3c_2(E_3)=3Q_3.                    \tag{10}
\]
Globally its exponential is the relative differential-character product using
the specified boundary trivializations. \(\mathcal C_3\) has integral periods;
large relative gauge maps shift the action by \(2\pi\) times an integer.
Using bare Q3 would fail on faithful quotient bundles. The general differential
character framework is described in [Freed, Classical Chern-Simons theory II](https://web.ma.utexas.edu/users/dafr/cs2.pdf).
The five-dimensional U1/CS axion mechanism is an established possibility; see
[Choi, A QCD axion from higher dimensional gauge field](https://arxiv.org/abs/hep-ph/0308024).
Here the boundary data and coefficient are explicitly supplied new inputs.

Every smooth SM bundle on X×I is isomorphic to a pullback from X. Since
\(d\mathcal C_3=0\), its integral over a slice is independent of y. For constant
theta and B5=theta/ell, (10) equals \(3\theta Q_3\), even for nonconstant
smooth bulk gauge fields. Endpoint theta terms enter through their sum. Hence
smooth colour-instanton sectors have the **same** matched constant angle
\(\Theta=\theta_{\rm colour}+3\theta\); there is no independent product-gauge
relative-theta potential. For spacetime-dependent theta retain the full bulk
and transgression action. Singular cutoff-scale events or additional endpoint
sectors require a UV rule and are not covered by this smooth-bundle argument.
An independent narrow review by the global-phase agent checked these statements.

With diagonal bulk kinetic terms and no boundary kinetic term in the witness,
\[
 f_\theta^2=\frac1{g_{5P}^2\ell},\qquad f_a=f_\theta/3,
 \qquad g_{5c}^2=\ell g_s^2\quad\hbox{at matching}.          \tag{11}
\]
PQ/hypercharge kinetic mixing is matched to zero for this witness. No field is
charged under both groups, so the elementary matter one-loop mixing is zero;
this is not a proof of vanishing every higher-order threshold. A general positive
kinetic matrix changes (11) by its appropriate Schur coefficient and must be
matched together with the self-adjoint boundary form. The small PQ coupling and
large quality margin allow such matching; it is not claimed to be automatic.

## 5. An explicit nonlocal breaking term and continuous bound

Add one **uncoloured**, hypercharge-neutral complex bulk scalar Q of PQ charge
one with positive mass m. At the two boundaries supply linear sources
\(J_0^*Q(0)+J_\ell^*Q(\ell)+\mathrm{h.c.}\). They use the fixed boundary
trivializations and are gauge invariant under the endpoint-identity group.
Their dimension is \([J]=5/2\). Fluctuations obey covariant Neumann conditions;
the background conditions include the source.

For the Gaussian positive scalar action the zero-four-momentum Green function
is exactly
\[
 G(0,\ell)=\frac1{m\sinh(m\ell)}.
\]
Gauging B5 to zero in the interior transports the relative source phase by
theta. Integrating Q therefore gives a genuinely misaligned possible term with
\[
 |V_{\rm end}'(\theta)|\le A_J
 =\frac{2|J_0J_\ell|}{m\sinh(m\ell)}
 =\frac{4|J_0J_\ell|}{m}\frac{e^{-m\ell}}{1-e^{-2m\ell}}.   \tag{12}
\]
This is a continuous analytic result, not a sampled winding sum. The one-loop
Gaussian determinant is independent of the relative source phase. Positive local
quartic terms need not destabilize the classical bound: their real-component
Hessian is at least \(m^2I\). Heat-kernel domination of the associated one-
dimensional Hessian operator bounds its source-to-source inverse kernel by
\(G_m\). Integrating the mixed source response gives the same classical
derivative bound (12). This is not promoted to an all-orders interacting quantum
theorem without a matched correlation-length bound.

The Gaussian formula is compatible with a common **local** cutoff. For the
Neumann endpoint heat kernel, the image sum implies, for s<=Lambda^-2,
\[
 K_N(s;0,\ell)\le\frac{2}{\sqrt{\pi s}}
 \frac{e^{-\ell^2/(4s)}}{1-e^{-2\Lambda^2\ell^2}}.
\]
Consequently removing proper times below Lambda^-2 changes the endpoint
propagator by at most
\[
 |\delta G|\le\frac4{\sqrt\pi\Lambda}
 \frac{e^{-(\Lambda\ell)^2/4}}{1-e^{-2(\Lambda\ell)^2}}.      \tag{12a}
\]
The mass factor only decreases this bound. With Lambda ell=200 the suppression
is exp(-10000). Thus the displayed nonlocal effect is not an artifact of summing
unregulated momenta. A sharp KK truncation is spatially nonlocal and can create
power tails; it is not used to prove (12). The sharp-threshold gauge running in
section 6 is a declared coupling-matching scheme, whose finite local matching
terms require the usual regulator conversion in a full common-action calculation.

For \(|J_i|=\eta\Lambda^{5/2}\), the Gaussian boundary profile obeys
\[
 |Q|/\Lambda^{3/2}\le\eta(\Lambda/m)\coth(m\ell/2).          \tag{13}
\]
This bound includes both endpoint sources and follows by maximizing the sum of
their positive Neumann kernels. Its difference from the single-end expression
is exponentially small at the numerical point.
Taking eta=0.1 controls the profile; the quality conclusion does not depend on
fine tuning a tiny breaking coefficient. The UV assumption below permits a
weighted coefficient sum as large as a million.

Locality forbids local B5 potentials but does **not** by itself bound every
UV end-spanning amplitude. The explicit matching hypothesis used for the
numerical point is
\[
 \sum_{n\ne0}|nA_n^{\rm UV}|\le10^6\Lambda^4e^{-128}.       \tag{14}
\]
These are unmatched nonlocal harmonics after the smooth QCD character is kept
separately. Equation (14) is an assumption about the total spectrum, charges,
couplings and propagation gap, not just the displayed Q field. The number 128
allows a 20% degradation of its nominal m ell=160. One possible sufficient UV
description is a local gapped mediator sector with that transfer exponent and
the stated weighted coefficient bound. It excludes unsuppressed nonlocal
quantum-gravity terms; no proof of their absence is supplied.

Since the nominal m/Lambda is 0.8, a generic derivative expansion in that ratio
is not parametrically accurate. The 20% gap allowance is therefore a stipulated
**renormalized transfer-gap condition**, not a universal error estimate derived
from power counting. The Gaussian cutoff estimate (12a) is proved for the stated
quadratic operator; a UV completion must establish the corresponding actual
gap/weighted bound when it changes that operator.

This restriction is substantive. [Hor et al.](https://arxiv.org/abs/2606.02728)
discuss bulk/boundary breaking and UV instanton-size limitations of extra-
dimensional axion protection. A continuum suppression formula cannot be used
as a theorem about events above its own cutoff.

## 6. A numerical conditional window including the gauge towers

Choose
\[
 \ell^{-1}=10^5,\quad\Lambda\ell=200,\quad m\ell=160,
 \quad f_a=10^{11},\quad |J_i|=0.1\Lambda^{5/2}.             \tag{15}
\]
Thus \(\Lambda=2\cdot10^7\), \(m=1.6\cdot10^7\), and the first gauge KK
mass is \(\pi/\ell=3.1416\cdot10^5\). There are 63 gauge KK levels below the
cutoff. Scalar KK masses are \(\sqrt{m^2+n^2\pi^2/\ell^2}\). There are no
coloured PQ fermion packs, X/V fields or S/T radial fields in this replacement.
Its extra zero mode is the axion; radius stabilization is supplied separately.

Running measured QCD to the first KK threshold gives \(g_s^2=0.7044\).
Above it the light SM remains on the boundary and the KK gauge sector is pure
Yang-Mills. In the declared sharp-KK threshold scheme,
\[
 u(E)=\frac1{g_s^2(m_1)}+\frac7{8\pi^2}\log\frac E{m_1}
 +\frac{21/2}{8\pi^2}\sum_{j\pi/\ell\le E}
                       \log\frac{E\ell}{j\pi}.              \tag{16}
\]
Each massive adjoint vector level, including the gauge/Goldstone/ghost accounting,
contributes \(7C_A/2\) to the positive b0 convention. The corresponding
non-supersymmetric KK gauge coefficients appear in
[Dimopoulos, Kaplan and Weiner](https://arxiv.org/abs/hep-ph/0202136).
We are specifying a cutoff EFT/matching scheme, not claiming universal
scheme-independent power-law running.

The one-loop result at the cutoff is \(g_s^2(\Lambda)=0.1015\). Two control
measures are reported, including the less favourable one:

| Check | Value |
|---|---:|
| Conservative \(C_Ag_{5c}^2\Lambda/(24\pi^3)\) using the IR coupling throughout | 0.568 |
| Maximum of the KK-RG-improved version over the full interval | 0.0819 |
| Maximum \(3(n_{\rm KK}+1)g_s^2(E)/(16\pi^2)\) | 0.1245 |
| PQ five-dimensional loop parameter | 2.99×10^-14 |
| Conservative dimensionless mixed-CS vertex estimate | 2.53×10^-5 |

The first number is below one but only moderately so; this is not a precision
five-dimensional UV calculation. The improved numbers include the actual gauge
towers. Their all-scale maximum is checked by finitely many **exact threshold
endpoints**: between thresholds \(u=a+b\log E\), and E/u has no interior
maximum. The staircase multiplicity ratio decreases between thresholds. Hence
this reduction is an analytic bound for (16), not a sampled momentum maximum.
An uncomputed order-one modification of the gauge matching would require a new
test; it is not hidden by the one-loop numbers.
As a sensitivity check, simultaneously increasing alpha_s(MZ) by three quoted
standard deviations and reducing the gauge KK beta contribution by 20% leaves
the three colour measures below 0.58, 0.11 and 0.16 respectively. This is an
explicit variation of the approximation, not a bound on every missing correction.

There is no hypercharged bulk matter in the replacement. With the standard SM
hypercharge beta coefficient and Abelian gauge towers having no charged adjoint
self-interactions, \(g_Y^2\) rises only from 0.1401 to 0.1475 over this interval.
The weak non-Abelian gauge tower is also asymptotically free. The singlet Q has
only the extremely weak PQ coupling. An explicit two-loop full threshold fit is
still a further calculation, not replaced by these control estimates.

The source profile bound is 0.125 in cutoff units. A natural positive quartic
\(|Q|^4/\Lambda\) changes the local curvature by only a few percent at that
profile; a renormalized positive transfer gap is the parameter used in (12).
The profile also adds a small axion kinetic term. The trial profiles have phases
y theta/ell and (y−ell)theta/ell near the two ends. Their leading correction is
\(\sum_i|J_i|^2/(2m^5\ell^2)\). Allowing a conservative factor for their
exponentially small overlap, the fractional correction is below 1.36×10^-14.
For fixed holonomy, Cauchy-Schwarz bounds the gauge kinetic energy below by its
bare value; minimizing the full positive kinetic form and comparing with this
trial profile therefore bounds the effective coefficient between the bare value
and this upper correction. Thus (11) fixes the physical decay constant to far
better precision than the physical inputs require. The induced local vector
mass-squared is bounded by \(2g_{5P}^2|Q|^2<278\) GeV², less than 3×10^-9 of
the first KK mass-squared. The free KK masses listed above are Gaussian
benchmarks with these controlled profile perturbations, not an assertion that
the nonzero scalar background has no effect.

The nominal Gaussian amplitude is \(2.606\cdot10^{-42}\) GeV^4. Even after a
20% mass-gap reduction it is \(2.573\cdot10^{-28}\) GeV^4. The much larger
allowed total UV derivative (14) is \(4.116\cdot10^{-21}\) GeV^4. Therefore
\[
 |\delta\Theta|_{\rm new\ breaking}
 \le\frac{A_J^{\rm stressed}+\sum|nA_n^{\rm UV}|}{3(0.070)^4}
 <5.72\cdot10^{-17}.                                       \tag{17}
\]
This leaves a factor 1.75 million relative to \(10^{-10}\). The standard weak-CP
tadpole and other matched phase sectors must be added separately; (17) is the
new PQ-quality contribution. The point uses the measured QCD susceptibility and
coupling consistently. Its nominal axion mass is 57.15 micro-eV and its pure-
colour anomaly photon coupling is \(2.23\cdot10^{-14}\) GeV^-1, using the
chiral-QCD coefficient in [di Cortona et al.](https://arxiv.org/pdf/1511.02867).
No relic-density fit or exhaustive direct-search claim follows from these two
numbers alone.

For a standalone five-dimensional Einstein interval, imposing
\(M_5^3\ell=M_{\rm Pl}^2\) gives \(M_5=8.40\cdot10^{13}\), well above this
cutoff. A conservative count of 2724 gauge/scalar/SM degrees of freedom gives
\(N_{\rm eff}\Lambda^2/(16\pi^2M_{\rm Pl}^2)=1.17\cdot10^{-21}\). This is a
loop estimate, not a claimed universal species bound. A positive radion mass,
for example 10^4 GeV, and matched boundary vacuum energies are additional input.
The physical axion range exceeds the cutoff because the compact gauge coupling
is tiny; it is not an elementary scalar VEV above its assumed polynomial cutoff.

## 7. Relics and the necessary cosmological assumptions

The old X/V model has a massless V vector and potentially stable coloured
particles; no generic relic theorem was obtained for it. The Wilson replacement
removes those fields. Its gauge KK modes and Q can still be produced if the
universe is hot enough, and the axion has the usual domain-wall/isocurvature
questions. A concrete controlled history is supplied rather than suppressed
from the discussion:

\[
 H_{\rm inf}\le10^{-10},\quad T_R=100,\quad T_{\max}\le2000,
 \quad m_{\rm inflaton}=10^4,\quad\theta_i=0.1.              \tag{18}
\]

Assume the radius and Wilson phase are established before inflation, no later
restoration, adiabatic heavy-field tracking and no direct nonadiabatic preheating
into the new sector. The lightest gauge KK mass divided by Tmax exceeds 157;
the Q ratio is 8000. Ordinary thermal production is exponentially suppressed,
and perturbative inflaton decay cannot make these pairs. The axion fluctuation
\(H_{\rm inf}/(2\pi f_a)\) is tiny. Pre-inflation selection avoids producing
the three-domain-wall network in the observable patch. No claim that the axion
makes all dark matter is needed or made. The inflation potential, its CMB fit,
and any other dark matter are new cosmological inputs. These low temperatures
are compatible with an ordinary hot epoch above nucleosynthesis, but do not
derive baryogenesis or a reheating mechanism.

The on-shell source contribution to the effective potential is negative:
\[
 -\frac{(|J_0|^2+|J_\ell|^2)\coth(m\ell)
       +2\operatorname{Re}(J_0^*J_\ell e^{i\theta})\operatorname{csch}(m\ell)}{m}.
\]
Its phase-independent threshold has absolute size
\(2\eta^2\Lambda^5/m\simeq0.025\Lambda^4\). This is included in the
boundary vacuum-energy and radion matching. For a canonically normalized radion
whose fractional length displacement is of order delta-r/M_Pl, even the
conservative estimate \(|\delta\ell|/\ell\lesssim
|V_{\mathrm{source}}|/(m_r^2M_{\mathrm{Pl}}^2)\) is below 10^-16 at
m_r=10^4 GeV. The precise coefficient depends on the supplied stabilization
action. This small backreaction estimate does not solve the absolute
cosmological-constant cancellation.

The gauge-invariant boundary Higgs portal \(|Q|^2H^\dagger H/\Lambda\) is also
allowed. In this witness it and the Higgs mass are renormalized matching data;
they are not radiatively protected. An order-one portal evaluated on (13) would
give a Higgs mass-squared correction of order 10^12 GeV². A low-energy Higgs thus
requires explicit mass/portal matching. No Higgs-naturalness solution is claimed.

## 8. What the result does and does not establish

The old-content quality window is excluded in the stated physical-input RG
envelope; the attempted U(K) point fails full matching despite its good scalar
suppression. The Wilson replacement supplies an actual compact gauge action,
boundary conditions, quantized character, analytic continuous nonlocal bound and
a numerical parameter point satisfying its declared EFT/quality inequalities.
This is a viable **conditional local-EFT window**, not an unconditional UV or
phenomenological completion.

The remaining decisive condition is the total UV bound (14), including singular
cutoff events and additional endpoint sectors. Proving it from a specified UV
completion would remove the largest new assumption. The next integration tasks
are radius stabilization and phase matching, a common action/domain/scale match
to the original graph if that graph is retained, and controlled threshold and
cosmological matching. No earlier frozen claim is promoted by this note.

In particular this standalone witness has a boundary SM Higgs, whereas the old
graph has a Wilson Higgs. Adopting the PQ interval into that programme requires
altering or matching the colour domains/towers and the Higgs interface. Its
conditional numerical window does not establish viability of the full existing
construction.
