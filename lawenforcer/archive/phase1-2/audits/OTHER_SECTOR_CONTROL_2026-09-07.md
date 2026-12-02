# Continuous control of the current quark and gauge sectors

7 September 2026. New successor derivation; frozen sources are read-only. The companion script and JSON implement the actual limits and verify transcription. Exact rational Card inequalities and the algebra below establish the bounds; finite samples do not establish suprema.

There are two constructive results and one newly exposed omission. The explicitly transported v2 quark blocks admit continuous uniform bounds and actual large-W limits. The current transverse gauge determinant reduces to a positive 14-dimensional matrix, giving continuous bounds and a uniform C2 limit in the Wilson angle. The old finite-lattice statement that the consistent quartet equals three transverse polarizations exactly omitted a field-space measure determinant. Section 6 derives the raw determinant identity and defines one explicit Gaussian measure for which the cancellation holds. Selecting that measure from the parent quantum theory remains a separate matching requirement.

## 1. Which operators are actually available

| Object | Actual source and scope |
|---|---|
| Frozen coloured response | `GATE761A_COLOURED_BOUNDARY_RESPONSE_ENGINE.py`; two three-family 24-dimensional matching matrices, still using the old charged v1 signs |
| Quark successor here | Same Q/u/d coefficients and common lambda_q, with the explicitly declared v2 chirality signs; frozen v1 output is retained as a distinct object |
| Continuum transverse gauge | `GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY.py`; 47-dimensional electroweak Route-H matching problem with the no-fit generator sidecar |
| Consistent flat lattice quartet | `GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_CERTIFICATE.py`; longitudinal connection has the transverse boundary states, fifth component has no independent p^2 C term |
| Variable-background lattice action | `GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_CERTIFICATE.py`; corrected Cartesian mode Hessian, separately requiring continuum/regulator and residue control |

The frozen coloured engine's old sampled PASS cannot be reused as a v2 theorem. The new wrapper explicitly changes the signs of `Z_short_PsiR`, `Z_long_Lm_1_2`, `Z_junction_long_ell`, and `Z_junction_high_e` in the charged L/R frame. This is the same chirality rule used in the repaired lepton construction. The wrapper preserves the shared quark-doublet mass, kinetics and lambda_q arrays. Numerical comparisons confirm that v1 and v2 give different determinants; this is not a relabelling of the historical output.

Throughout, q=L p_E, s=W0/W, ell_s=s/4 and L=1 in the serialized Card. The theorem uses the exact mathematical scaling trajectory of the loaded base matrices. Repeatedly rounded family Cards are diagnostics. The present finite entries obey the same conservative rational inequalities in either their intended decimal or loaded binary interpretation.

## 2. Explicit quark response and determinant limit

For a=u,d use the charged construction of `LARGE_W_ACTUAL_LIMIT_2026-09-07.md`, replacing the long lepton multiplet by Q and the bridges by

\[
 \Lambda_a=\operatorname{diag}(\lambda_q,\lambda_a).
\]

The short masses and far kinetic matrices are identical to those in the lepton proof. Consequently its exact short responses a_L(t), a_R(t), t=sq, and

\[
 \|a_{L,R}(t)-a_{L,R}(0)\|\le\tfrac35t^2,
 \qquad0\le t\le1/10,                                  \tag{1}
\]

apply unchanged. The actual 24-dimensional limiting matrix is obtained by the same theta-blind high row/column scaling and literal t=0 branch; no large finite W defines it. The implementation exposes `Quark.charged_matrix(0,q,theta)`.

Exact rational checks establish all four far matrices between I/12 and I/4, all four junction matrices between I/10 and I/4, bridge norm at most 1/8, and long mass norm at most 1/2. The actual Q mass eigenvalues are -0.2, 0.1, 0.4. The signed high response is

\[
 H_a(t)=\operatorname{diag}(Z_{hq}+a_L(t),-Z_{ha}-a_R(t)).
\]

The bulk term in a(0) is at least 3/40, so sigma_min H_a(0)>=1/10+3/40>=1/6. On t<=1/10, (1) gives ||H_a(t)^(-1)||<=7 and ||H_a(0)^(-1)||<=6. The inverse difference is at most 26t^2. Thus the long-edge-free Schur response obeys

\[
 \boxed{\|\Sigma_a(s,q)-\Sigma_a(0,q)\|
                      \le\tfrac{13}{32}s^2q.}           \tag{2}
\]

The fixed 1/q high-mode self-energy remains present in the limit. It is not correct to delete the shrinking short edge.

The passivity and charged chirality-sign argument of `CONTINUOUS_DETERMINANT_PROOF_2026-09-07.md` now gives a complete and long-Schur inverse bound 10/q, uniformly in s and theta. Both determinants are nonzero for q>0. The fixed long-edge transfer estimate remains |R_D|<=224e^(-2q), ||Delta W_l||<=112e^(-2q) for q>=24. Using dimension 12 gives

\[
 |R_a(s,q,\theta)|\le1344e^{-2q}\quad(q\ge24),
\]
\[
 |R_a(s,q,\theta)|\le138+54\log(1/q)\quad(0<q\le1).      \tag{3}
\]

For the latter, the same cap bound applies and the inverse/response product is at most 800/q^3; log(1+800/q^3)<=7+3log(1/q). These are continuous estimates, independent of s and theta.

Let U_a=(8pi^2)^(-1) integral q^3 R_a dq, with its literal limiting determinant at s=0. For this comparison, factor the reduced charged determinant as det(q H_a(sq)) det S_a(s,q,theta). The high factor is theta-independent and cancels from each relative character; the long cap is independent of s and cancels from R_a(s)-R_a(0). Thus the relevant S_a is the **six-dimensional long Schur matrix**, not the twelve-dimensional reduced matrix used for the conservative ultraviolet bound in (3). Equation (2) and ||S_a(0,q,theta)^(-1)||<=10/q give

\[
 \|S_a(0,q,\theta)^{-1}[S_a(s,q,\theta)-S_a(0,q,\theta)]\|
 \le\varepsilon_s:=65s^2/16.
\]

For epsilon_s<=1/2, each angle contributes at most 6[-log(1-epsilon_s)] to the absolute log-determinant difference. Subtracting the reference angle contributes a second copy. Therefore

\[
 |R_a(s,q,\theta)-R_a(0,q,\theta)|
 \le12[-\log(1-\varepsilon_s)]
 \le24\varepsilon_s=195s^2/2.
\]

This bound holds on the whole band 0<q<=Q when sQ<=1/10. It uses the Neumann logarithm bound; no interpolation through intermediate operators is required. For Q>=24, integration gives

\[
 \sup_\theta|U_a(s)-U_a(0)|\le
 \frac{195}{64\pi^2}s^2Q^4
 +\frac{336}{\pi^2}e^{-2Q}
       (Q^3/2+3Q^2/4+3Q/4+3/8).                         \tag{4}
\]

Taking Q=max(24,log(1/s)) proves O(s^2 log^4(1/s)) uniform convergence. Any fixed spin/colour weights preserve this result; an independent multiplier must not be inferred from the matrix dimension. The current Dirac/colour bookkeeping would multiply each charge block by -6.

The positive 36-dimensional charged endpoint extension in [the angular derivative proof](ANGULAR_DERIVATIVE_CONTROL_2026-09-07.md), sections 3–7, also applies to each v2 quark block. Its new variables have kinetic lower bounds q/12 or q/102; the present junction bound q/10 exceeds both required bounds. Short-edge passivity and the signed bridge anticommutation are unchanged. Therefore, for either quark charge, angular derivatives through order three exist and pass through the radial integral. For q>=24, a conservative transport of the return estimate gives

\[
 |R_a^{(j)}|\le(280,322,434)_j e^{-2q},\qquad j=1,2,3.  \tag{4a}
\]

For 0<q<=24 the extension has inverse norm at most 102/q and j-th angular vertex at most sqrt(51)/2^j. With K=816>102sqrt(51), a common bound on the third derivative of U_a is explicitly

\[
 M_a=\frac{36}{8\pi^2}
 [K24^3/24+3K^2 24^2/16+K^3 24/4]
 +\frac{434e^{-48}}{8\pi^2}P_3(24),
\]

where P_3(Q)=Q^3/2+3Q^2/4+3Q/4+3/8. This follows directly from the third logarithmic derivative trace; it is a conservative finite constant, not a practical numerical estimate of curvature. If E_a(s) is (4), the same centered-difference interpolation gives

\[
 \|U_a'(s)-U_a'(0)\|_\infty
       \le\tfrac43 M_a^{1/3}E_a(s)^{2/3},\qquad
 \|U_a''(s)-U_a''(0)\|_\infty
       \le\tfrac{14}3 M_a^{2/3}E_a(s)^{1/3}.             \tag{4b}
\]

Their rates are O(s^(4/3) log^(8/3)(1/s)) and O(s^(2/3) log^(4/3)(1/s)). The third derivatives also converge uniformly by the endpoint representation and its integrable q^(-3) infrared bound, without a rate claimed here. This transport concerns the explicitly corrected quark successor; it supplies no derivative theorem for the historical v1 matrices.

## 3. Positive compression of the actual continuum transverse gauge block

This section uses the actual synthetic successor coefficients, not a general Card. Every tangential gauge coefficient and every far normal coefficient is exactly zero. Only the positive semidefinite junction normal action form survives. The declared trace sidecar gives nu_PS=2/3. The seven short integrated bulk coefficients k_i lie between 5/8 and 1; the eleven long densities equal one. Exact loaded Gershgorin checks prove the lifted normal action N is PSD with ||N||<=1. The density inverse is a contraction, so the base shear Z_1 is PSD with ||Z_1||<=1.

Eliminating the far caps at fixed q>0 gives positive junction Dirichlet-to-Neumann matrices

\[
 H_s=\operatorname{diag}\{\rho_{s,i}q\tanh(qs\ell_0)\},
 \quad\rho_{s,i}=k_i/(s\ell_0),\quad\ell_0=1/4,
\]
\[
 H_l=q[P_N\tanh q+P_D\coth q],\qquad
 P_N=\operatorname{diag}(I_6,0_4,1),\quad P_D=I-P_N.      \tag{5}
\]

Let j_0 be the 18-by-4 common SU(2)_L/Y junction embedding in the existing assembly. Let W be any 18-by-14 orthonormal frame for ker(j_0^dagger). Put R_theta=diag(I_7,U_theta), using the actual eleven-dimensional adjoint Wilson rotation. The theta-dependent junction data are j_theta=R_theta j_0 and Z_theta=R_theta Z_s R_theta^dagger, where

\[
 Z_s=D_s Z_1D_s,\qquad D_s=\operatorname{diag}(sI_7,I_{11}).
\]

The junction equations are a+Z_theta E=j_theta eta and j_theta^dagger E=0, with E=Ha. Their matching determinant, up to factors independent of theta, is

\[
 \det(H^{-1}+Z_\theta)
 \det[j_\theta^\dagger(H^{-1}+Z_\theta)^{-1}j_\theta].
\]

Jacobi's complementary-minor identity converts this product into the determinant of the compression to ker(j_theta^dagger), times the fixed Gram determinant det(j_0^dagger j_0). Therefore the **exact** relative transverse determinant is

\[
 R_T(s,q,\theta)=\log\det C_s(q,\theta)-\log\det C_s(q,0),
\]
\[
 \boxed{C_s=W^\dagger
 \{\operatorname{diag}(H_s^{-1},U_\theta^\dagger H_l^{-1}U_\theta)+Z_s\}W>0.} \tag{6}
\]

All eliminated cap determinants are theta-independent in this gauge. The 14-dimensional formula agrees with the independently assembled 47-dimensional matching ratio to below 8e-13 on the validation set. The algebra, not this sample, proves (6).

This electroweak block contains all theta-dependence of the present gauge Card. The colour octet acts on two intervals but commutes with the Wilson generator; the leptoquark block lives only on the short interval. Their existing matching functions have no theta argument. Their relative determinants, all angular derivatives and all corresponding ghost relative terms are therefore identically zero, for every s and q; no cancellation between an uncontrolled colour tail and an electroweak tail is used.

## 4. Actual gauge limit and continuous bounds

The short inverse is

\[
 H_{s,i}^{-1}=\frac{x\coth x}{k_iq^2},\qquad x=s\ell_0q.
\]

Its literal limit is 1/(k_iq^2). The limiting shear keeps only the long-long block of Z_1. Thus (6) defines C_0 explicitly by these replacements. The shrinking gauge edge retains a pointlike kinetic state H_s->diag(k_iq^2); dropping the short interval without this state changes the limiting operator.

The elementary power-series comparison x coth x-1<=x^2/3 holds for every x>=0. Together with the block scaling of Z_s it gives the global bound

\[
 \boxed{\|C_s-C_0\|\le\delta(s):=2s+s^2/24
                       \quad\hbox{for every }q>0,\theta.} \tag{7}
\]

The difference in (7) is exactly theta-independent in this rotated-back frame. Positivity supplies

\[
 \|C_s^{-1}\|\le2\quad(0<q\le1),\qquad
 \|C_s^{-1}\|\le2q^2\quad(q\ge1),                       \tag{8}
\]

uniformly in s including zero. For example H_s^(-1)>=I/q^2, while tanh(q)/q>=1/2 for q<=1 and >=1/(2q) for q>=1. On q<=1, x<=1/4 and x coth x<=1+x<=5/4; k_i>=5/8 gives ||H_s^(-1)||<=2/q^2. Hence ||C_s||<=3/q^2 and

\[
 |R_T|\le28+28\log(1/q),\quad0<q\le1.                  \tag{9}
\]

For q>=4 only the exponentially small non-scalar part of H_l^(-1) changes with theta. Its difference has norm at most 4/[q(e^(2q)-1)]. With (8) the determinant perturbation parameter is at most 8q/(e^(2q)-1)<1/2, giving

\[
                       |R_T|\le448q e^{-2q}.             \tag{10}
\]

Thus the current continuum transverse determinant has a uniform integrable infrared and ultraviolet majorant, independently of the short-width limit.

## 5. Angular derivatives and a uniform C2 gauge limit

These are derivatives of the constant-angle determinant. They are not external-momentum derivatives and do not determine the kinetic residue of theta(x).

The long inverse can be written b(q)I+a(q)P_N, where

\[
 b(q)=\tanh q/q,\qquad a(q)=\frac2{q\sinh(2q)}.
\]

Consequently C_s=B_s+a E_theta^dagger E_theta with B_s theta-independent and E_theta=P_N U_theta W_l. The generator of U_theta has norm one: ad(M45) rotates three orthogonal two-planes and vanishes on its complement. Hence ||E||,||E'||,||E''||<=1.

For q<=1, B_s>=I/2 and a<=1/q^2. If r=a/(1/2), Cauchy-Schwarz gives

\[
 \|C^{-1/2}C'C^{-1/2}\|\le2\sqrt r,
\]
\[
 |(\log\det C)''|\le14(6r+2\sqrt r).
\]

The first estimate uses the positive square E^dagger E. Bounding C' and C^(-1) separately would incorrectly suggest a nonintegrable q^(-4) second derivative. Explicitly,

\[
 |R_T'|\le56/q,\qquad |R_T''|\le224/q^2,
                                  \quad0<q\le1.         \tag{11}
\]

For q>=4, direct bounds on a, C' and C'' yield

\[
 |R_T'|\le448q e^{-2q},\qquad
 |R_T''|\le1344q e^{-2q}.                               \tag{12}
\]

For instance a<=8e^(-2q)/q, and the relative first-derivative norm is at most 32q e^(-2q)<1; its square is bounded by itself. Equations (11)-(12) are uniform in theta, s and at enhancement angles. They justify twice differentiating the integrated transverse functional.

Let U_G=(8pi^2)^(-1) integral q^3 (3R_T/2)dq, conditional on the explicitly chosen flat-quartet measure in section 6. The transverse determinant theorem itself needs no quartet measure choice. From (7), the first and second C derivatives are independent of s, and the resolvent identity gives uniform convergence of both logarithmic derivatives on compact positive-q bands. Equations (11)-(12) provide uniform integrable tails, proving uniform C2 convergence to the literal C_0 functional.

There is a quantified version. For 0<epsilon<=1 and Q>=4, put

\[
 P_4(Q)=Q^4/2+Q^3+3Q^2/2+3Q/2+3/4.
\]

The resolvent difference is at most 4delta on q<=1 and 4delta q^4 on q>=1. Applying it to tr(C^(-1)C''-C^(-1)C'C^(-1)C') and integrating gives

\[
 \sup_\theta|U_G''(s)-U_G''(0)|\le\frac1{\pi^2}
 \{42\epsilon^2+\delta(s)[21+168\log(1/\epsilon)+35Q^6]
                         +504e^{-2Q}P_4(Q)\}.           \tag{13}
\]

Taking epsilon=sqrt(s), Q=max(4,log(1/s)) yields O(s log^6(1/s)). Periodicity and U_G(s,0)=0 control the first derivative and function by the second-derivative difference, so the same conservative rate holds in C2. No nonzero-angular gap or sampled derivative is used.

## 6. Ward cancellation: a newly identified finite-measure omission

The correct flat lattice invariant action is

\[
 S_{\rm inv}=\tfrac12\|P_t\sigma-iq a_5\|_{m_1}^2
                       +\tfrac12\sigma^\dagger P\sigma.
\]

The ghost inclusion iota obeys P_t iota=P_0 and P iota=0. Gauge transformations are delta sigma=iq iota phi, delta a5=P_0 phi. With Pi iota=I and

\[
 G=iq\Pi\sigma-m_0^{-1}P_0^\dagger m_1a_5,
 \quad K_{gh}=P_0^\dagger m_1P_0+q^2m_0,
\]

direct multiplication proves S_inv'' D=0 and GD=-m_0^(-1)K_gh, for every q, mesh and twist. Therefore the gauge-parameter dependence of the raw Hessian determinant is exactly xi^(-n0). The old independent +q^2 C term on a5 does not obey this identity and must not be reused.

However, the stronger old assertion that the raw consistent quartet's relative logarithm is exactly zero is incomplete. Split sigma=iota u+S v into ghost coordinates and the boundary-state coordinates used by the actual code, and write P_b for the positive penalty on v. The triangular substitution

\[
                 a_5=P_t\sigma/(iq)+b
\]

reduces the invariant action to q^2 b^dagger m1 b/2+v^dagger P_b v/2. A further shift of u removes its cross terms from G. These substitutions have unit determinant. On u, G has matrix proportional to m0^(-1)K_gh/q. Exact Gaussian elimination therefore gives

\[
 \tfrac12\log\det H_\xi-\log\det K_{gh}
 =-\tfrac{n_0}2\log\xi+(n_1-n_0)\log q
 +\tfrac12\log\det m_1+\tfrac12\log\det P_b
 -\tfrac12\log\det m_0.                                \tag{14}
\]

The ghost mass Gram matrix m0=e0^dagger mraw e0 is slightly theta-dependent for the actual finite-element coordinate map. P_b has theta-independent eigenvalues under the exact rotated shear; m1 is also fixed. Thus the raw relative quartet contains

\[
            \tfrac12\Delta\log\det P_b
                         -\tfrac12\Delta\log\det m_0.   \tag{15}
\]

At ns=2,nl=6,theta=0.71 this is -5.23615995e-8. The independently computed raw quartet differs from 3R_T/2 by precisely this amount for q=0.5 and 2, and xi=1/2,1,3; after (15) is removed the residual is below 5e-13. This was initially a failed check, not a tolerance chosen to hide the discrepancy.

The omission is small but structural: it is independent of q, so integrating the raw finite-lattice discrepancy on an unbounded momentum domain diverges. Taking a seven-digit cancellation as an exact identity is not justified. Equations (14)-(15) are exact algebra for the coordinate measures used by the raw determinants. They do not select a physical functional measure.

Here is one explicit successor choice. After the unit-Jacobian splitting above, use the Hilbert measure (det m0)^(1/2) du on the gauge coordinate u. For the ghost and antighost choose the corresponding orthonormal Grassmann coordinates c_hat=m0^(1/2)c and bar_c_hat=bar_c m0^(1/2). Their combined Berezin measure is (det m0)^(-1) dbar_c dc. Thus this boson/ghost coordinate-Gram convention multiplies the raw partition function by (det m0)^(-1/2). The opposite bosonic and Berezin Jacobians follow from the change of coordinates; they are not a consequence of the Ward identity.

Treat the released boundary variables v as normalized auxiliary penalty variables, with r=dim v and measure

\[
 d\mu_b(v)=\frac{(\det P_b)^{1/2}}{(2\pi)^{r/2}}d^rv,
 \qquad\int d\mu_b(v)\,e^{-v^\dagger P_bv/2}=1.
\]

This is a chosen unit Gaussian insertion. It supplies the second multiplier (det P_b)^(1/2). A Hilbert measure for the link coordinate b could also supply (det m1)^(1/2); m1 is theta-independent here, so that convention does not change a relative character. Up to such theta-independent factors, this definition is

\[
 Z_{\rm quartet}^{\rm normalized}
 =\frac{(\det P_b)^{1/2}}{(\det m_0)^{1/2}}
   Z_{\rm quartet}^{\rm raw}.
\]

Since Gamma=-log Z, the resulting logarithm is

\[
 \Gamma^{\rm normalized}_{\rm quartet}
 =\tfrac12\log\det H_\xi-\log\det K_{gh}
             -\tfrac12\log\det P_b+\tfrac12\log\det m_0.
                                                               \tag{16}
\]

With this declared measure its relative value vanishes exactly; the remaining q, xi and m1 factors in (14) are theta-independent. The normalized successor therefore has the flat gauge contribution 3R_T/2. The finite changes of variables prove that statement for the specified measure. They do not prove that the parent Hilbert measure, the retained B-field normalization or a continuum BRST regulator selects it. In particular, Ward identities permit multiplication of the partition function by a xi-independent background factor. If v is instead assigned a physical dynamical boundary-state measure, its penalty integral must be retained and matched; normalization to one is not automatic. Equation (16) is part of this successor's measure definition and must travel with its operator when comparing regulators. The new checker records both raw and normalized quantities and this conditional scope; frozen quartet files are unedited.

The count of fourteen extra finite-lattice coordinates does not by itself prove fourteen propagating boundary particles. In (14) their determinant is the algebraic penalty determinant. Any physical degree-of-freedom claim needs the dynamical spectrum and constraint reduction, not a parameter count.

## 7. Common domains and what is still missing

For the bosonic transverse sector, the positive shear has a closed form realization without taking a normal derivative trace on an H1 domain. Introduce the finite endpoint variable eta and require j eta-gamma f to lie in Ran Z. The boundary form is

\[
 (j\eta-\gamma f)^\dagger Z^+(j\eta-\gamma f),
\]

plus integral rho |f'|^2. The kernel constraint is P_kerZ(j eta-gamma f)=0. Eliminating the algebraic eta at zero tangential kinetic coefficient gives the Route-H relation gamma f+ZE=j eta, j^dagger E=0. On a finite graph the trace map from H1 is continuous, so these finite-dimensional constraints and PSD penalties give a closed, nonnegative form and its self-adjoint realization. General nonzero tangential K requires the additional weighted boundary Hilbert state; it is not present in this synthetic gauge Card.

The short gauge space can be put on a fixed interval by x=s u: rho_s dx=rho_1 du, while the gradient form scales as s^(-2). The constant short mode survives, explaining the k q^2 term in (5). The limit changes the rank of the shear and is not a naive deletion of a Hilbert component.

The response and determinant limit is proved here. Norm-resolvent convergence of the entire shrinking-edge operator, including the identification of its surviving finite state, is a further operator theorem; it is not inferred merely from the finite determinant limit.

The root construction supplies the corresponding augmented first-order fermion space L2(edges) plus positive boundary kinetic spaces, with the actual v2 charged signs obtained from its spectral equation at lambda=iq. This gives a concrete common realization for the nonneutral slices once the surviving-chirality trace, outward complementary trace, bridge orientation and weights are fixed together. The neutral Real/Pfaffian lift still needs its own domain comparison; a complex nonneutral self-adjointness proof does not determine a global Real determinant line.

For a constant flat Wilson background, the explicit finite Ward identities and the continuum transverse construction above control the relative magnitudes of the successor with the specified normalized quartet measure. They do not supply the full background-field quantum theory. Specifically:

- The varying-background V2 lattice action includes the curvature terms and correct cross-mode adjoints absent from earlier pilots. Its exact action is an available starting point; finite meshes, fitted UV asymptotes and sampled Nielsen averages do not prove a continuum renormalized residue.
- Off shell, the Ward identity is S'' R+S' R'=0. The term involving the background equation of motion does not vanish for theta(x); replacing it by S'' R=0 is incorrect. The later exact-action audit states this correctly.
- Differentiation with respect to a constant theta is not an insertion of external momentum. The C2 results here determine potential curvature, not the kinetic coefficient or pole mass.
- The boundary Hilbert measures, algebraic-state Jacobians, ghosts and retained B field must use one regulator. Equation (15) is a concrete reason this requirement matters.
- Anomaly/eta phases, the q=0 residual/collective-coordinate measure, a full non-Abelian Slavnov-Taylor identity and the physical scalar/gravity matching are not established by these positive radial determinants.

The unresolved items are now explicit construction requirements. No missing numerical quark or transverse-gauge coefficient prevents the results above; the remaining derivative-background and phase problems require operator, domain and regulator matching rather than another momentum grid.

## 8. Executable evidence and consumer status

The companion script verifies exact loaded-Card inequalities; common quark frame sharing; reconstruction of the new v2 quark matching; genuine disagreement with frozen v1; literal limits; the six-dimensional quark band-bound prefactor; the 14/47-dimensional gauge determinant identity; analytic angular derivatives; and the finite Gaussian cancellation with the explicitly chosen measure. Its JSON pins inputs and records negative controls. Floating reconstructions are diagnostics, not substitutes for the proofs above.

Downstream consumers must select the v2 coloured successor explicitly and use the consistent gauge action without its historical independent a5 C term. To use the normalized gauge successor defined here, they must include (16); a different physical measure requires its own determinant comparison and matching. Old derivative-background outputs must be identified by the corrected V2 Hessian and a proved regulator prescription before they can be used as a physical residue. No frozen source, Card, manuscript or canonical record was changed by this task.
