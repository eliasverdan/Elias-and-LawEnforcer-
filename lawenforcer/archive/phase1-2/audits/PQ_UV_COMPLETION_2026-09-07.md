# PQ ultraviolet completion: an exact messenger bound and a gauge-sector obstruction

7 September 2026. New successor only; earlier artifacts remain unchanged.

The previously assumed total UV harmonic bound is **not derived for a complete
gauge/gravity theory**. A smaller, precise result is now proved: a finite local
Gaussian messenger chain, with linear and quadratic endpoint breaking present
simultaneously, has an explicit bound on the sum of every weighted Fourier
harmonic. Its determinant integral includes arbitrarily high four-momentum and
has an analytic omitted-tail estimate. No numerical harmonic truncation or
sampled momentum maximum enters that theorem.

The attempted colour deconstruction has a separate obstruction. The site count
needed to reproduce the previous fine interval regulator makes at least one
parent instanton action small, even under favourable coupling matching. Reducing
the site count weakens the messenger suppression. Finite radial link fields also
admit unequal parent bundles and independent parent theta angles. Neither issue
is removed by the Gaussian theorem. Gauge-invariant gravity operators have
independent coefficients, so no universal quantum-gravity coefficient bound can
follow from the existing low-energy data.

## 1. The interface is the actual common graph

The phase agent's common-action construction places relative U(1)_PQ on the
existing long edge of length L. The long gauge group is
(SU(3) x Spin(5) x U(1)_(6X))/Z6, with the actual Spin(5) Wilson Higgs; the short
group is (SU(4) x SU(2)_L x SU(2)_R)/Z2. Their junction reductions induce the
common faithful SM bundle. This module adds no separate elementary boundary
Higgs and no duplicate light SM fermions.

The PQ mixed character remains

    C3 = c1(E)^2 - 3 c2(E),     integral_X C3 = 3 Q3 = 2c - 3a.       (1)

Relative PQ transformations are identity at both ends. On a smooth common
long-edge bundle, the slice integral of C3 is independent of position. This
gives the constant-angle coupling theta C3 and its correct 2pi periodicity on
faithful quotient bundles. It does not establish a theorem about independent
bundles in a four-dimensional product-gauge UV theory.

The finite transfer result below can be attached to that long-edge domain by
setting ell=L and matching its boundary source tensors and gauge trivializations.
The numerical scales used below are retained diagnostics from PQ_PHYSICAL_WINDOW,
whose boundary SM/pure-gauge KK running is different. Long Spin(5) fermions, the
short SU(4) sector, junction sigma fields and all their thresholds require new
common-action running. In particular the old g_s(Lambda) is not silently promoted
to the coupling of the common graph.

## 2. A finite local scalar theory and the exact scope of its Gaussian sector

Take n links and N=n+1 sites. Gauge the internal U(1) factors at sites 1,...,n-1;
endpoint transformations are fixed. Link Phi_j, j=1,...,n, has charges +1,-1
under its neighbouring sites, with missing endpoint factors omitted. Write

    Phi_j = (v+r_j)/sqrt(2) exp(i alpha_j),
    theta = sum_j alpha_j mod 2pi,       f_theta = v/sqrt(n).        (2)

Every gauge-invariant pure-link monomial carrying theta charge contains at least
n fields. To see this, let k_j be the exponent of Phi_j minus its conjugate.
Vanishing internal charge gives k_1=...=k_n. A nonzero common integer therefore
requires total degree at least n. For n>4, the polynomial renormalizable pure-link
potential has an accidental continuous shift symmetry. Bosonic gauge/radial
loops preserve it when there are no breaking sources; this is an exact change
of variables, not a perturbative estimate. Adding the anomaly sector changes
the Ward identity and must be specified separately.

Introduce complex scalar messengers Q_j, j=0,...,n, charged only under their
site. An explicitly nonnegative, power-counting-renormalizable bulk potential is

    V_Q = m^2 sum_j |Q_j|^2
        + t sum_(j=1)^n |Q_(j-1) - sqrt(2) Phi_j Q_j/v|^2,
    V_Phi = lambda sum_j (|Phi_j|^2-v^2/2)^2.                       (3)

Here m,t,lambda are positive, [t]=2; expansion gives cubic and quartic scalar
terms of dimension at most four. Endpoint terms are

    J_0* Q_0 + J_n* Q_n + h.c.
      + (b_0 Q_0^2 + b_n Q_n^2 + h.c.)/2,                         (4)

where [J_j]=3 and [b_j]=2. The b symbols are coefficients in the Nambu Hessian;
there is no missing factor of two. This bosonic gauge sector has no chiral gauge
anomalies. It does not generate (1): an anomaly/WZW sector is additional input.

At fixed link moduli v/sqrt(2), fixed constant theta and vanishing four-dimensional
gauge backgrounds, site rephasings move the phase to an endpoint or the endpoint
Green function. The free momentum matrix is exactly

    A(p) = x I_N + t Delta_N^Neumann,       x=p^2+m^2,               (5)

whose endpoint diagonal entries are x+t, interior entries x+2t and nearest
off-diagonal entries -t. Taking |b_j|<=r m^2 with 0<=r<1 ensures the complete
Nambu Hessian is positive for every momentum and theta. Linear terms then give
a finite shifted Gaussian saddle. Equations (3)-(4) are also globally bounded
below as scalar potentials: the positive mass term dominates the endpoint
quadratic and linear terms independently of the positive squares in (3).

Integrating Q at these fixed backgrounds is an exact functional Gaussian
integration, including its entire determinant and source saddle. It is not an
all-loop integration of the fluctuating radial fields and gauge fields in (3).
Those fields can change the propagation measure and generate endpoint operators.
The finite theorem below states exactly which contribution has been computed.

The deconstruction mechanism and the appearance of endpoint breaking are discussed
in [Choi](https://arxiv.org/abs/hep-ph/0308024) and
[Hor, Nakai, Suzuki and Xu](https://arxiv.org/html/2606.02728v1). The following
finite-chain inequalities and the diagonal Green correction are derived directly
from (5), rather than importing a continuum approximation.

## 3. Exact transfer, including a published-formula negative control

For N>=2, x,t>0 define beta by

    beta=2 asinh(sqrt(x/t)/2),      cosh beta=1+x/(2t).

The endpoint entries of G=A^-1 are

    h=G_(0n)=sinh(beta)/[x sinh(N beta)],
    f=G_(00)=G_(nn)
      = h cosh[(N-1/2)beta]/cosh(beta/2).                         (6)

Solve the homogeneous interior recurrence
(x+2t)u_j-t u_(j-1)-t u_(j+1)=0 with characteristic roots exp(+-beta), and impose
the two endpoint rows with diagonal x+t. Their discrete Wronskian gives h; the
left endpoint numerator is cosh[(N-1/2)beta]. This proves (6) for every N, not
just the continuum limit. It also follows by the determinant recurrence for
this tridiagonal matrix. Since A>=x I, its endpoint compression satisfies

    0<h<=f,       f+h<=1/x.                                      (7)

For comparison, equation (5.76) of the cited deconstruction paper prints the
diagonal ratio f/h as cosh[(N-1)beta] for its displayed Neumann matrix. That
formula is not exact for that matrix. Already N=2,x=t=1 gives

    A=[[2,-1],[-1,2]],        f=2/3, h=1/3,

whereas the printed diagonal formula gives f=1/2. Its off-diagonal expression
h is correct. The executable retains this exact small-matrix negative control
and independently compares (6) against larger matrix inverses. This observation
does not invalidate the paper's qualitative continuum-suppression discussion.
The same matrix gives h=t^(N-1)/x^N+O(x^(-N-1)) at large x: the first
off-diagonal term in its Neumann expansion must traverse all N-1 links once.
The factor (2t)^(N-1) in the paper's equation (5.83), with its declared t, is
also inconsistent with that matrix. The exact formula (6) and tail proof below
avoid both transcription issues.

For only linear endpoint sources with equal absolute magnitude j, the exact
nonconstant potential is one harmonic with amplitude

    W_linear = 2 j^2 h(0).                                       (8)

The determinant of (5) is theta-independent. Equation (8) includes all Gaussian
fluctuations; no uncomputed Gaussian multi-loop correction exists.

## 4. Every harmonic from simultaneous linear and quadratic sources

For a real periodic potential write

    V(theta)=sum_(k in Z) V_k exp(i k theta),
    W(V)=sum_(k != 0) |k| |V_k|.                                 (9)

Thus |V'|<=W(V), and a real cosine of amplitude a and frequency k contributes
|k a|. This fixes the convention for the required weighted UV harmonic sum.

First consider the determinant. At each momentum let F=[[f,h],[h,f]] and
B=diag(b_0,b_n exp(-2i theta)). The full relative Nambu determinant is

    D(theta)=det(I_2-F B F B*)=d-c cos(2theta+delta),
    d=1-f^2(|b_0|^2+|b_n|^2)+|b_0 b_n|^2(f^2-h^2)^2,
    c=2 |b_0 b_n| h^2.                                          (10)

Here B* denotes the Hermitian adjoint. The omitted determinant factor det(A)^2
is theta-independent. The two singular values of F^(1/2) B F^(1/2) are at most
r by (7); hence

    d-c <= D(theta),       d-c >= (1-r^2)^2 = delta_0 > 0.          (11)

The first inequality means d-c is the minimum over theta. Define
zeta=c/[d+sqrt(d^2-c^2)]<1 (zeta=0 if c=0). Exact factorization gives

    log D = constant -2 sum_(k>=1) zeta^k cos[k(2theta+delta)]/k.

The Gaussian potential is (1/2) integral d^4p/(2pi)^4 log D. All its harmonics
therefore obey, by nonnegative summation and
2 zeta/(1-zeta)=2c/[sqrt(d^2-c^2)+(d-c)]<=c/(d-c),

    W(V_det) <= 2 |b_0 b_n| I_h / (1-r^2)^2,
    I_h = integral d^4p/(2pi)^4 h(p)^2.                           (12)

This sums the complete geometric series, including arbitrarily high harmonics.

The source saddle can be bounded with both b terms present. Use the frame in
which the sources and local b terms are constant while the off-diagonal endpoint
Green entries carry exp(+-i theta). For a matrix Fourier series define the row
Wiener norm as max_i sum_(j,k) |M_(ij,k)|; it is submultiplicative. Its weighted
version replaces each coefficient by |k| times that coefficient, and obeys the
product derivative inequality. In the four-dimensional endpoint Nambu space,
the free covariance F_tilde has norm f+h and weighted norm h. The local Nambu
quadratic perturbation B_tilde has norm b=max|b_j| and weighted norm zero.

The full endpoint covariance is

    C=(I+F_tilde B_tilde)^-1 F_tilde.

Its Neumann series converges in this norm because b(f+h)<=r<1. Differentiate
that series, or use
dC=(I+F_tilde B_tilde)^-1 dF_tilde (I+B_tilde F_tilde)^-1. Thus

    weighted_norm(C) <= h/(1-r)^2.

For four endpoint Nambu source components of common absolute magnitude j,
the source contribution is -J_N* C J_N/2. Taking its coefficientwise absolute
value and summing the rows proves

    W(V_tree) <= 2 j^2 h(0)/(1-r)^2.                              (13)

This is a bound on the combined linear/quadratic-source Gaussian theory, not
an addition of inconsistent source restrictions. At r=0 it reduces to the exact
linear result. Unequal sources can use
(|J_0|+|J_n|) max(|J_0|,|J_n|) in place of 2j^2.

Equations (12)-(13) are the promised derived full weighted bound for this
specified messenger contribution. If the positivity restriction is dropped,
the statement fails: the executable includes an endpoint quadratic perturbation
that makes the Nambu Hessian indefinite.

## 5. Continuous momentum integration and the analytic UV tail

No momentum cutoff is needed for the theta-dependent determinant when N>=2.
The following bound also controls any omitted continuous momentum tail. Let
beta_P=2 asinh(sqrt(P^2+m^2)/(2sqrt(t))), define

    E_k(P)=exp[-(2N-k) beta_P]/(2N-k),
    D_P=1-exp(-2N beta_P).

Then

    integral_(|p|>=P) d^4p/(2pi)^4 h(p)^2
       <= { [E_2-E_(-2)]/4 + [E_1-E_(-1)]/2 }
          / [4 pi^2 D_P^2] = H_N(P).                            (14)

Proof: set x=p^2+m^2=2t(cosh beta-1). The radial measure is
p^3 dp=t(x-m^2)sinh(beta) d beta. Use (x-m^2)/x^2<=1/x and
1/sinh^2(N beta)<=4 exp(-2N beta)/D_P^2. The integral is bounded by

    [4 pi^2 D_P^2]^-1 integral_(beta_P)^infinity
                 exp(-2N beta) sinh(beta)[cosh(beta)+1] d beta.

Integrating the four elementary exponentials yields (14). Every exponent has
positive decay for N>=2. In particular H_N(0) is a bound on I_h and H_N(P)
gives its UV tail. The absolute convergence justifies the Fourier/momentum
interchange in (12), including all omitted harmonics and momenta. Independent
quadrature in the checker is only a diagnostic of this analytic proof.

This result integrates the four-dimensional momenta above the former five-
dimensional cutoff within the explicitly specified Gaussian theory. It does not
declare the entire interacting gauge/gravity theory valid there. Adding a
different UV propagator or another charged sector requires its own bound.

## 6. A numerical messenger completion and the site-number tradeoff

Retain the former diagnostic values ell=1e-5 GeV^-1, Lambda=2e7 GeV,
m=1.6e7 GeV and |J_5D|=0.1 Lambda^(5/2). For n links set

    a=ell/n,     t=a^-2,     j=|J_5D|/sqrt(a).                    (15)

The source rescaling follows Q_4D=sqrt(a) Q_5D. The exact transfer exponent is

    (n+1) beta_0 = 2(n+1) asinh(m ell/(2n)),                      (16)

not m ell at finite n. The exponential alone is not the bound; (6), (13)-(15)
also include the normalization and source prefactors.

For n=200 the nominal exponent is 156.7942 rather than 160. With r=0.1 the
derived source bound is 8.551e-41 GeV^4 and the full determinant bound is
1.094e-113 GeV^4. Reducing m by 20% and enlarging r to 0.2 gives exponent
126.5399, source bound 1.818e-27 GeV^4 and determinant bound 2.683e-87 GeV^4.
The determinant momentum tail above the former Lambda is below 1.077e-173 GeV^4.
Using chi>=(0.070 GeV)^4, the added strong-angle bound from this entire Gaussian
source/determinant sector is below 2.523e-23 in the stressed case. The previous
assumed million-times-Lambda^4 term has not been used to obtain these numbers.

The scalar U(1) chain alone does not require many coloured fermions. With
f_theta=3e11 GeV and n=200, v=f_theta sqrt(n)=4.243e12 GeV and the site PQ
coupling needed for sqrt(t)=g_P v is about 4.72e-6. The large radial scale and
its threshold action are new matching inputs, even though the vector hopping
scale is only 2e7 GeV. Equation (3) supplies the interaction, not a claim that
these high radial/gauge quantum thresholds have already been integrated.

Deconstructing colour is different. Let K=n+1 colour sites lock to the common
diagonal colour group. Positive tree-level kinetic matching gives

    1/g_s^2 = sum_(i=1)^K 1/g_i^2.                              (17)

At least one g_i^2 is at least K g_s^2; therefore its classical instanton action
satisfies

    min_i S_i <= 8pi^2/(K g_s^2).                               (18)

This conclusion does not assume equal site couplings. Equality holds for equal
sites, the most favourable choice for maximizing the smallest instanton action.
Using even the favourable old KK-improved g_s^2(Lambda)=0.101465, n=200 gives
min S_i<=3.872. This is outside a dilute-instanton calculation at every site.
The old bare-coupling estimate is less favourable, not a rescue.

All couplings in (17) must be defined at the same matching scale in the stated
canonical convention. Equation (17) is tree-level matching. If the actual
threshold calculation instead gives g_s^-2=sum_i g_i^-2+Delta, the corresponding
bound is min S_i<=8pi^2(g_s^-2-Delta)/K, provided the parent kinetic terms are
positive. Finite link, heavy-fermion and gauge thresholds and higher operators
can change Delta; the old sharp-KK running has not computed them. The numerical
tradeoff below assumes Delta=0 and must be recomputed for a specified corrected
matching, rather than mixing parent and diagonal couplings at different scales.

For a precise bounded comparison choose the explicit semiclassical control
requirement S_i>=25 at every site. It is a declared expansion criterion, not a
universal boundary between sensible and impossible gauge theories. Equations
(17)-(18) then allow at most K=31 sites, or n=30 links. In the stressed scalar
theory the first n for which the all-source Gaussian bound is below 1e-10 is
35. Already the exact linear-only slice at n=30 has strong-angle amplitude above
1.19e-8. Checking the complete finite integer set 2<=n<=30 gives failure for
every n in this allowed set; this is not a sampled continuous-parameter claim.
Consequently no robust source-class guarantee meets both registered criteria.
Equivalently the first passing stressed chain would require g_s^2<=0.08773
to have every site action at least 25. This is below the diagnostic value used
here. The checker varies both that coupling and the chosen action threshold.
For example, relaxing the action threshold to 20 permits some coarse passing
chains. Thus the result is a controlled-expansion obstruction with stated
criteria, not a theorem that every smaller-action gauge theory is impossible.

Selected stressed values (the middle column is the proved Gaussian bound):

| Links n | Added angle bound | Best possible minimum site action |
|---:|---:|---:|
| 26 | 2.933e-6 | 28.821 |
| 30 | 1.874e-8 | 25.102 |
| 34 | 2.605e-10 | 22.233 |
| 35 | 9.926e-11 | 21.616 |
| 40 | 1.359e-12 | 18.980 |
| 64 | 5.321e-18 | 11.972 |
| 200 | 2.523e-23 | 3.872 |

Without the gap stress, some coarser chains can meet the two numerical criteria;
the checker does not claim their universal exclusion. Such a chain is not the
old fine regulator: n<=30 has fewer than the 63 gauge levels below the previous
cutoff and a Lambda=200/n>6.6. A fine a Lambda<=1 discretization needs n>=200.
Even demanding the old mode count needs substantially more sites than the
registered dilute criterion permits. Different link/gauge lattices, phases,
running, matching or control thresholds are new theories to examine.

These numerical exclusions apply to the specified old matching diagnostic. In
the actual common graph, (18) remains a useful tree-level matching constraint, but
the relevant g_s and all thresholds must be recomputed. Keeping colour as a
five-dimensional EFT while deconstructing only PQ avoids this site-count test;
it leaves colour's ultraviolet completion and its singular sectors unclosed.

## 7. Why smooth slice alignment does not close the parent instantons

A finite invertible colour link is a bundle isomorphism. If it were constrained
to be invertible everywhere, adjacent parent bundles would have equal Chern
classes, reproducing the smooth common-slice condition. A renormalizable radial
potential does not impose that condition. The field can vanish on a localized
region with finite action. Independent parent bundles and their theta terms
remain in the path integral. Excluding these configurations would be an added
infinite constraint on the field/domain, not a consequence of a positive finite
radial mass.

The constrained instanton discussion in section 5.1.2 of
[Hor et al.](https://arxiv.org/html/2606.02728v1) exhibits a link-Higgs action
proportional to rho^2 v_c^2. Its suppression disappears as rho v_c tends to
zero, and the paper leaves the more ultraviolet regime unresolved. This supplies
no rigorous upper bound on the complete instanton measure at the point where
(18) is small. The fermion zero modes, their mass insertions and the anomaly/WZW
regulator must all be included before even a semiclassical amplitude is usable.

Independent parent phases are another issue even if a prefactor is small enough
to estimate. A globally allowed two-parent example can place the theta C3
character on the first parent only. On the diagonal bundle the low-energy angle
is 3theta+theta_1+theta_2, while a first-parent instanton can depend on
3theta+theta_1. Nothing in the low-energy diagonal anomaly fixes theta_1-theta_2.
For theta_1=pi/2, theta_2=-pi/2, consider the allowed effective potential

    V=-chi cos(3theta)-A cos(3theta+pi/2).                         (19)

At A=chi its unique minimum modulo the residual threefold degeneracy has the
physical low-energy angle 3theta=-pi/4. This exact negative control demonstrates
the need to bound or align the independent contribution; it does not assign
A=chi to an uncomputed site-instanton integral. Character integrality alone
permits (19), and cannot rule it out. Different WZW distributions change which
independent parent combinations appear and must be calculated explicitly.

An axion coupling written only as a WZW effective term is not yet a complete
renormalizable fermion theory. The heavy chiral representation, its mass matrix,
all mixed/global anomaly cancellations and its determinant on configurations
with vanishing colour/link Higgs fields must be specified. The prior finite
spectator anomaly proof does not automatically provide those new site fields.

## 8. Gravity and other allowed local ultraviolet operators

Gauge invariance permits

    Delta V = c M^(4-n) product_(j=1)^n Phi_j + h.c.,
    W(Delta V)=2 |c| M^4 [v/(sqrt(2) M)]^n.                      (20)

This is four-dimensional local, although it spans the theory-space chain.
For the n=200 point, M equal to the reduced Planck mass and |c|=1 makes this
particular polynomial fantastically small. That is a meaningful selection rule,
not a derivation of c from gravity or proof that all possible gravitational
contributions have this form. The Planck scale is an extra scale assignment for
this operator; using the former five-dimensional cutoff as M would be invalid
as a small-v/M expansion because v is much larger than that cutoff.

There is a direct underdetermination proof. Holding fixed the gauge group,
kinetic data, frozen constant-background operators and quantized character,
one can change the complex coefficient c in (20). It is not fixed by any of
those data or by the Gaussian computation. A bounded smooth radial envelope
times cos(theta+delta) is also allowed in the Higgs EFT. Choosing its amplitude
above the quality target changes the axion minimum while leaving the specified
gauge/kinetic input intact. An appropriate positive high-degree radial potential
keeps the EFT stable. Specifying such operators is not a proposed natural UV
model; their freedom proves that the premises alone cannot imply the desired
universal numerical bound.

Likewise, declaring a finite mediator field list does not prohibit another
allowed charged sector or renormalizable messenger chain at a different mass.
Its determinant adds another contribution with its own mass/source parameters.
One can either specify and bound those sectors, or impose a symmetry/UV rule
that excludes them. There is no theorem that every unknown sector has the
previously selected transfer gap. Renormalizability is power-counting control of
specified interactions, not a theorem of quantum gravity or of asymptotic safety.

## 9. What has closed, and the shortest remaining route

The finite Gaussian contribution is closed analytically: exact endpoint
propagation, simultaneous sources, all harmonics, continuous momentum, UV tails,
coercivity and source normalization have explicit checkable bounds. The proposed
colour deconstruction has a quantitative site-count/instanton-action limitation,
and common-slice topology does not remove its radial-zero sectors. The allowed
operator and independent-phase counterexamples show why no full UV-quality
certificate follows from the current programme data.

To close the requested full bound requires a selected interacting UV action
and domain which supplies all of the following:

1. The faithful anomaly/WZW fermion completion and a controlled treatment of
   radial-link zeros and every parent instanton sector, including its phase.
2. A proof or controlled calculation of the interacting endpoint correlators
   after gauge/radial integration, not the conditional Gaussian determinant alone.
3. The actual common graph/Higgs running and threshold matching, with no duplicate
   SM species and a shared regulator and physical scale.
4. A stated gravity completion or explicit additional assumptions fixing the
   independent Wilson coefficients and any nonpolynomial/nonlocal terms.

The exact messenger formulas can be used in that calculation now. The other
conditions are not replaced by calling their coefficients small, by truncating
the instanton integral at the old cutoff, or by excluding finite-action link
zeros without an explicit change of theory.
