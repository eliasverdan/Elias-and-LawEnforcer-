# Exact internal trace and scalar/gravity matching on the graph

7 September 2026. Uses the augmented operator in [the common-domain construction](COMMON_GRAPH_OPERATOR_DOMAIN_2026-09-07.md), a specified minimal covariant coupling to four-dimensional gravity, and the existing action-based fermion multiplicities. The first part gives exact relative-trace identities under the stated full spectral identification. A solvable Wilson tower independently evaluates them in closed form and checks the infrared obstruction. No fourteen-dimensional heat weights are imported into this five-dimensional carrier.

## 1. From the matching determinant to the complete relative KK trace

For a charged block let D_theta be the self-adjoint augmented KK operator, with the chirality pairing and Hilbert norm specified in the domain note. Denote its complete trace by K_theta(t)=Tr_KK exp(-tD_theta^2). This trace includes both signs of each nonzero KK mass and every genuine zero mode; it is not a sum over an arbitrarily selected low tower.

The current R_e(q,theta) is the relative logarithm of the first-order matching characteristic. With its ultraviolet normalization R_e(q,theta)->0 and the action-derived cap factors retained, the spectral identity is

R_e(q,theta)=1/2 Tr_KK log[(D_theta^2+q^2)/(D_0^2+q^2)]
            =-1/2 integral_0^infinity dt/t exp(-q^2t) Delta K(t),
partial_q R_e=q Tr_KK[(D_theta^2+q^2)^-1-(D_0^2+q^2)^-1]. (1)

The trace difference is well defined for the relative boundary problem. The [spectral-identification supplement](COMMON_GRAPH_SPECTRAL_IDENTIFICATION_2026-09-07.md) proves (1) for the actual charged v2 matrices at every fixed s>0. It displays the cap plus Schur factorization, derives F'(z)=-Gamma(z)^dagger Gamma(z) in the norm including far and junction kinetic states, and derives the cap-reference trace by its explicit resolvent kernel. The logarithmic derivative counts the physical eigenvalues with their multiplicities. The ultraviolet relative normalization fixes the integration constant. The notation Tr log of a ratio in (1) means a relative difference of logarithms, without assuming the operators commute. A raw Schur determinant that discards its cap, or a coordinate determinant retaining a theta-dependent Hilbert-Gram factor, need not satisfy (1).

For the neutral block, define K_N,KK as the spin-reduced trace, one half of the full trace of the D_N construction in the domain note: that full construction already includes epsilon_2 and therefore both Pauli spin states. Equation (1) holds with K_N,KK and R_N. Equivalently, using the full spinful Nambu trace, R_N=(1/4)Tr_full log of the positive-square ratio and R_N=-(1/4)integral dt/t exp(-q^2t)Delta K_N,full. A single massive Majorana mode has full spectrum +m,-m each twice, whereas the reduced engine has R_N=log(q^2+m^2); this fixes the factor. Do not apply the charged one-half formula to that full neutral trace and then multiply its spin twice.

The neutral mass pencil alone is insufficient for the spectral identification: its bulk, conjugate domain, reference measure and particle-hole frame must be those of the common-domain construction. This is an explicit local magnitude convention, not a choice of its global phase. Equation (1) for the original abstract Card is conditional on this complete domain identification, rather than on the opaque domain identifier alone.

Equation (1) also determines the complete relative heat trace: the Laplace transform of Delta K(t) at z=q^2 is (partial_q R_e)/q. Thus the supplied matching problem fixes all relative internal spectral orders in this domain. It does not fix an absolute theta-independent trace subtraction, a different transverse ultraviolet spectrum, or arbitrary curvature couplings invisible on a flat background. The literal s=0 response and convergent integrals are proved separately; identifying them with a collapsed-graph heat operator still requires its own domain construction.

## 2. Minimal gravitational covariantization and spin counting

Assume theta is constant on spacetime, the Euclidean base is smooth, closed and boundaryless, base gauge curvature vanishes, and the boundary kinetic action is covariantized with the ordinary four-dimensional Weyl/Dirac derivative. Add no independent curvature-dependent fermion endomorphism. This is a declared minimal EFT coupling; the flat Card cannot forbid additional curvature operators.

The parity-even heat coefficients of a four-dimensional Dirac square, per spin state, through base curvature squared are

1-t R_X/12+t^2 G4+...,
G4=[5R_X^2/4-2|Ric_X|^2-7|Riem_X|^2/4]/360
  =[-18 C_Weyl^2+11 E_GB]/1440.                           (2)

The coefficients follow from the Laplace-type trace identities checked in the previous action calculation; see [Vassilevich, equation 4.28](https://arxiv.org/pdf/hep-th/0306138). The local coefficient also contains -Delta_X R_X/120 per spin state. It integrates to zero on the declared closed base at constant theta; with boundaries, include it together with the boundary heat coefficients. A charged KK left/right pair already appears twice in K_theta. Its remaining spin multiplicity is two, giving the usual four states of a massive four-dimensional Dirac field. A chiral zero mode has two states. A full neutral Nambu trace carries the additional Pfaffian factor one half. Possible parity-odd index densities and determinant phases are outside this parity-even calculation.

Let

Xi_F(q,theta)=-2 sum_Dirac R_D(q,theta)-sum_Majorana R_N(q,theta),

including physical colour multiplicities in the sums. For the established lepton slice this is precisely -2R_e-R_N. Replacing this by a sum of unweighted doubled determinants changes the theory.

## 3. Exact internal resummation through base curvature squared

Introduce one common infrared mass regulator mu/L, mu>0, in every positive square. This is a regulator for the calculation, not a physical mass prediction or a claim to have integrated out a massless particle. The relative one-loop coefficients are

Delta V_mu(theta)=1/(8pi^2 L^4)
                  integral_mu^infinity dq q(q^2-mu^2) Xi_F(q,theta),
Delta F_mu(theta)=1/(48pi^2 L^2)
                  integral_mu^infinity dq q Xi_F(q,theta),
Delta L_E,curv2=G4 Xi_F(mu,theta)/(16pi^2).                 (3)

The Einstein convention is L_E=-F R_X/2+V+..., as fixed previously. Equations (3) contain every internal KK mode and every internal spectral order in the declared graph realization. Only the expansion in base curvature has been truncated.

For a charged field the proper-time action is +(16pi^2)^-1 integral dt t^-3 exp(-mu^2t) Delta K(t). Its Einstein term is -(192pi^2)^-1 R_X integral dt t^-2 exp(-mu^2t) Delta K(t). Inserting (1), using integral_0^infinity p dp exp(-tp^2)=1/(2t), and setting q^2=p^2+mu^2 gives the first two formulas. The curvature-squared integral is integral dt/t exp(-mu^2t) Delta K=-2R_e(mu), giving the third. The Majorana contribution is half the corresponding full Nambu determinant contribution. This derivation fixes all factors in (3).

The proved lepton bounds make Delta V_0 and Delta F_0 ordinary convergent integrals. For example,

|Delta F_0-Delta F_mu|
 <= mu^2[330+108 log(1/mu)]/(48pi^2 L^2), 0<mu<=1,       (4)

using |Xi_F|<=552+216log(1/q) for the lepton family. The bound holds uniformly in theta and the exact W trajectory. The UV tail of Delta F beyond Q>=24 is at most

4480 exp(-2Q)(Q/2+1/4)/(48pi^2 L^2).                     (5)

Consequently the full internal contribution to the relative Einstein coefficient is now computable from the same matrices as the potential; it does not require truncating the KK tower at a guessed mass.

The power q in (3) matters. Integrable bounds for q^3 partial_theta^2 Xi do not automatically bound q partial_theta^2 Xi. A scalar potential can be C2 while the second angular derivative of its induced Einstein coefficient is singular at a massless threshold.

## 4. Why the full local curvature expansion fails across kernel changes

The last formula in (3) samples Xi_F at the infrared regulator scale. If a sector's number of zero modes changes with theta, its characteristic contains different powers of q and hence a log q term in its relative logarithm. If the action-weighted net zero-mode multiplicity changes, Xi_F(mu) diverges logarithmically as mu->0. Neither ultraviolet finiteness of the Wilson potential nor positive-q invertibility removes this massless infrared effect. A sector theorem alone does not exclude cancellation in a separately computed total trace.

The actual charged Card has zero modes at theta=0 modulo2pi and is gapped at generic angles; the angular-control derivation establishes this separately. Its own contribution therefore has this threshold obstruction. No cancellation with an uncomputed neutral, gauge or scalar curvature trace is established. One must not declare a single finite local curvature-squared effective action after integrating out every mode through those angles without resolving these thresholds. Keep light fields explicitly at a Wilsonian matching scale or retain the corresponding nonlocal curvature form factors. A finite counterterm fixed at all angles cannot cancel a field-dependent infrared logarithm.

This is not a proof that gravitational observables diverge. It is a failure of the all-modes-integrated, local derivative expansion near a gapless sector. The original positive operator and its regulated trace remain defined.

## 5. A complete solvable internal trace

To evaluate the formulas independently, use one massless five-dimensional Dirac fermion on a circle of circumference2L with antiperiodic spin structure and a unit Wilson charge. This is a benchmark within the graph operator class, not the full synthetic Card. Its masses and complete internal trace are

m_n(theta)=[pi(n+1/2)+theta/2]/L, n in Z,
K_circ(t,theta)=sum_n exp{-t[pi(n+1/2)+theta/2]^2},        (6)

where t is measured in L^2. Poisson summation gives the exact alternative

K_circ(t,theta)=1/sqrt(pi t)
               sum_k exp(-k^2/t)(-1)^k exp(ik theta).     (7)

Use (6) at large t and (7) at small t. They are the same trace; their complementary exponentially convergent tails permit controlled evaluation at every positive t. A double KK-profile display would have K_KK=2K_circ, with the two-Pauli-spin convention of section2; equivalently use the circle's four Dirac spin states directly.

The full relative characteristic is

R_circ(q,theta)=log[(cosh(2q)+cos theta)/(cosh(2q)+1)].    (8)

An overflow-safe equivalent uses r=exp(-2q): log[1+2r cos theta+r^2]-2log(1+r). Its Fourier expansion is 2 sum_(k>=1) (-1)^(k+1)(cos ktheta-1) exp(-2kq)/k.

Substituting (8) in (3), without truncating the internal trace, gives

Delta V(theta)=3/(16pi^2 L^4)
               sum_(k>=1) (-1)^k(cos ktheta-1)/k^5,
Delta F(theta)=1/(48pi^2 L^2)
               sum_(k>=1) (-1)^k(cos ktheta-1)/k^3,
Delta L_E,curv2=-G4 log|cos(theta/2)|/(4pi^2),             (9)

with the last formula restricted away from theta=pi modulo2pi. The winding derivation integrates each exp(-k^2/t) term using Gamma(5/2), Gamma(3/2) and Gamma(1/2); it includes the entire tower. At theta=pi,

Delta V=93 zeta(5)/(256pi^2 L^4),
Delta F=7 zeta(3)/(192pi^2 L^2),

while the local curvature-squared coefficient diverges. The potential has three continuous angular derivatives; its fourth derivative is

partial_theta^4 Delta V=-3 log[2|cos(theta/2)|]/(16pi^2 L^4),

away from the gapless angle, and diverges there. Similarly the second derivative of Delta F is logarithmically singular. These are explicit witnesses for the limits of derivative interchange, not an assumption about every Card's precise zero-mode slopes.

The finite winding tail bounds after k=N are 3/(32pi^2 L^4 N^4) for Delta V and 1/(48pi^2 L^2 N^2) for Delta F. They follow from |cos ktheta-1|<=2 and the integral test; the potential bound is deliberately loose. The checker compares the spectral and Poisson heat sums, the closed characteristic, direct radial integrals and the winding sums.

## 6. A trace on a curved compact base without a base-curvature expansion

For the same benchmark on a round Euclidean S4 of radius r, the Dirac-square eigenvalues are (n+2)^2/r^2, n>=0, with total two-sign multiplicity d_n=4(n+1)(n+2)(n+3)/3. Thus the complete positive spectral-action trace for the declared heat profile f(z)=exp(-z) is

S_spec(theta;r,L,Lambda)=c_spec sum_(n>=0,m in Z) d_n
 exp{-(n+2)^2/(r^2 Lambda^2)
      -[pi(m+1/2)+theta/2]^2/(L^2 Lambda^2)}.             (10)

This is an exact convergent trace at finite cutoff, including all base and internal curvature orders on this background. The spin multiplicity is already in d_n. See [Camporesi and Higuchi](https://arxiv.org/abs/gr-qc/9505009) for the sphere Dirac spectrum. Equation (10) is a specified positive spectral action, not the one-loop logarithm used in (3) and (9).

This exact background trace is not a local action for arbitrary spacetime-dependent theta and metric. Such a functional requires their full operator, including derivative couplings and nonlocal terms. A finite list of heat coefficients cannot replace it.

## 7. Specify the remaining finite coefficients as matching data

Here is one concrete conditional matching prescription, with no coefficient concealed:

- Matching scale mu_star=1/L and reference angle theta_ref=0.
- Retain a common positive infrared regulator mu while matching the all-modes trace, or retain the light fields explicitly in a Wilsonian action. Do not take the local curvature-squared limit through a zero mode.
- Set V(theta_ref)=0, F(theta_ref)=M_*^2>0 and K_theta(theta_ref)=2/L^2. M_*L is a supplied dimensionless gravity parameter; the first condition selects a flat reference vacuum energy. Neither value is derived from the Card.
- Set the independent parity-even local C_Weyl^2, R_X^2 and Euler coefficients to zero at the reference in this subtraction prescription. These are explicit finite matching choices. Their theta-dependent quantum contributions remain those computed from the specified operator.
- Choose minimal fermion curvature coupling as in section2. Higher local operators, additional scalar interactions and finite nonminimal couplings have to be named when they are included; they cannot be valued by the flat determinant.

For example, through base curvature squared and at constant theta, the fermionic contribution in this scheme is

L_E=-[M_*^2+Delta F_mu(theta)]R_X/2+Delta V_mu(theta)
    +G4 Xi_F(mu,theta)/(16pi^2)
    +[K_theta(theta)/2](partial theta)^2+... .             (11)

Equation (11) fixes the displayed constant-angle coefficients, including their reference values. An Einstein-frame interpretation is restricted to backgrounds with M_*^2+Delta F_mu(theta)>0; positivity at the reference alone is insufficient. It does not compute K_theta(theta) away from the reference: that requires the genuinely varying-background two-point function and its gauge/measure matching. Bosonic, ghost, scalar, axion and heavy-spectator contributions must be added from their own minimally covariantized actions, with the same scheme; their curvature endomorphisms are not those of a Dirac spinor.

This gives a reviewable conditional action with explicit supplied coefficients. The full physical scalar/gravity action is still not selected. The charged relative internal trace identification, conditional neutral extension, finite Einstein variation, solvable complete trace and massless-threshold obstruction are new results within the declared graph construction.
