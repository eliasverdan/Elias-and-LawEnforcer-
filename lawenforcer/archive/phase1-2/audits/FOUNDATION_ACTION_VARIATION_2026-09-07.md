# Relative PQ action, boundary variation and the radius equation

7 September 2026. Independent variational audit for the selected reduced
graph action. Only this note is added. It uses the same long edge, colour
bundle, charge-one messenger and endpoint sources as the current foundation
configuration. It does not append a second PQ theory, a new Higgs, the Bott
module or an already-integrated graph determinant.

**Main findings.** The endpoint sources contribute an exact negative
radius-dependent energy, including self-energy terms. Its first two jets
can be cancelled by supplied finite matching terms, but that cancellation
does not remove the small-radius collapse. The proposed positive barrier
controls the displayed tree source potential; it need not control a later
negative quantum graph potential. Fixed physical boundary kinetic matrices
do not scale with the radius, and therefore do not belong to the earlier
common-scale propagation family. Finally, the reduced four-dimensional
action can satisfy its own diffeomorphism identity without being a
consistent truncation of five-dimensional Einstein equations.

## 1. Variables held fixed in a variation

Use r in [0,1], ell(x)=L0 b(x)>0, and

\[
 G_{MN}dx^Mdx^N=g_{\mu\nu}(x)dx^\mu dx^\nu+\ell(x)^2dr^2,
 \qquad \sqrt{-G}=\ell\sqrt{-g}.
\tag{1}
\]

The signature is (-,+,+,+,+). Hold the dimensional g5P>0, m>0, complex
endpoint sources J0,J1 and L0 fixed. Components of connection one-forms
in these fixed unit-interval coordinates, and the primitive fields Q and
graph boundary traces, are independent variables. Holding A_r fixed is
different from holding A_y=A_r/ell fixed in a length-dependent proper
coordinate. Those two differentiation conventions must not be mixed.

Write D_M Q=(partial_M-iB_M)Q and F_B=dB. At each endpoint the prescribed
trivialization gives the Dirichlet datum B_mu=0. Gauge maps are identity
at both endpoints. Their infinitesimal parameter alpha vanishes there;
their normal derivative need not vanish. Sources use the convention

\[
 S_J=\sum_{a=0,1}\int_X\sqrt{-g}
                 (J_a Q_a+\overline{J_a Q_a}).
\tag{2}
\]

Thus the natural source in the equation for Q is bar J_a, not J_a for a
general complex source. The distinction disappears in the aligned real
branch. In mass units [Q]=3/2, [J]=5/2, [g5P]=-1/2 and [ell]=-1; all
four-dimensional densities below have dimension four.

## 2. The complete selected PQ action and its local variations

The Lorentzian bulk plus source action is

\[
 S_{PQ}=\int_{X\times I}\sqrt{-G}
 \left[-\frac{F_{B,MN}F_B^{MN}}{4g_{5P}^2}
             -(D_MQ)^*D^M Q-m^2|Q|^2\right]+S_J+S_{top}.
\tag{3}
\]

Its non-topological bulk density in the fixed chart is explicitly

\[
 \sqrt{-g}\left[
 -\frac{\ell}{4g_{5P}^2}F_{\mu\nu}F^{\mu\nu}
 -\frac{1}{2g_{5P}^2\ell}F_{\mu r}F^{\mu}{}_{r}
 -\ell(D_\mu Q)^*D^\mu Q
 -\frac{|D_rQ|^2}{\ell}-\ell m^2|Q|^2\right].
\tag{4}
\]

Here four-dimensional indices are raised with g; the subscript r in the
second term is not raised a second time. Both the measure and inverse
interval metric have been retained.

Variation with respect to Q* gives

\[
 \frac{1}{\ell\sqrt{-g}}D_\mu
      (\ell\sqrt{-g}\,g^{\mu\nu}D_\nu Q)
       +\ell^{-2}D_r^2Q-m^2Q=0,
 \qquad \epsilon_a\ell^{-1}D_rQ|_a=\bar J_a,
\tag{5}
\]

where epsilon_0=-1 and epsilon_1=+1. The boundary equation follows from
the outward normal derivative. Imposing homogeneous Neumann Q data while
retaining nonzero J would be a different variational problem.

For clarity define the bulk matter current by

\[
 j_Q^M=i[Q^*D^MQ-(D^MQ)^*Q].
\tag{6}
\]

With this convention delta_B S_matter=-integral sqrt(-G) j_Q^M delta B_M.
If t_3 is defined by delta B wedge C3=sqrt(-G)t_3^M delta B_M d^5x, the
gauge equation is

\[
 \frac1{g_{5P}^2}\nabla_M F_B^{MN}-j_Q^N+t_3^N=0.
\tag{7}
\]

The Maxwell boundary variation is
-integral_boundary sqrt(-g) n_M F_B^{MN} delta B_N/g5P^2.
It vanishes for the fixed tangential B_mu data; its N=r term is zero by
antisymmetry. There is no further ungauge-fixed natural condition on
B_r from that term. A Neumann/Robin condition on B5 obtained after gauge
fixing is not an extra restriction on the true nonlinear gauge group.
The profile-dependent gauge-fixed domain in
[the causal note](FOUNDATION_PROPAGATION_CAUSAL_2026-09-07.md), equations
(27a–e), is consistent with precisely this distinction.

The current in (6) is conserved in the bulk on the scalar equation. Its
outward endpoint flux, however, is

\[
 n_Mj_Q^M|_a=2\operatorname{Im}(J_aQ_a).
\tag{8}
\]

Fixed charged sources can exchange this global charge with the interval.
They are invariant under the actual endpoint-identity gauge maps. A
constant arbitrary endpoint phase is not among those gauge maps, and
cannot be used to align J0,J1 or a physical QCD phase without changing
data. The integrated Gauss equation balances bulk charge and the
topological current against normal electric flux at the ends. Dirichlet
B_0 fixes its value, not that flux; imposing zero normal electric flux
as well would require an additional compatibility condition. There is no
automatic zero-total-charge theorem for this open sourced interval.

## 3. The mixed integral colour character must also be varied

Let A be the anti-Hermitian connection on the genuine long-edge rank-three
bundle E_l, F_A=dA+A wedge A. In its defining trace convention,

\[
 C_3=c_1(E_l)^2-3c_2(E_l)
   =\frac{(\operatorname{Tr}F_A)^2-3\operatorname{Tr}(F_A\wedge F_A)}
          {8\pi^2}=3Q_3,
 \qquad S_{top}=\int B\wedge C_3.
\tag{9}
\]

The last action means its already-selected differential-character
refinement with endpoint trivializations. It enters exp(iS) in Lorentzian
signature, or as -i integral B wedge C3 in the positive Euclidean action.
It is not the level-one pure-colour Q3 coupling on arbitrary faithful
bundles. The primitive topological term has no metric or explicit b
variation at fixed connections and boundary trivializations.

For a connection variation define

\[
 T_3(\delta A)=\frac1{4\pi^2}
 [\operatorname{Tr}F_A\wedge\operatorname{Tr}\delta A
                         -3\operatorname{Tr}(\delta A\wedge F_A)].
\tag{10}
\]

The Bianchi identity gives delta C3=dT3, and therefore

\[
 \delta S_{top}=
 \int\delta B\wedge C_3+\int F_B\wedge T_3(\delta A)
                 -\int_{\partial}B\wedge T_3(\delta A).
\tag{11}
\]

The endpoint term vanishes for the prescribed pullback B|boundary=0;
variations at other boundaries or infinity require their stated support
conditions. The second bulk term is a real contribution to the colour
equation. Omitting it while retaining the axion equation from the first
term would not be variation of one common action.

The C3 form is closed, so the associated topological current is identically
conserved. Small relative PQ transformations change (9) by the boundary
term integral alpha C3, which vanishes. Its integral normalization controls
the allowed large transformations. This classical statement does not
replace the full graph quantum anomaly/inflow audit. The general need to
treat a topological action and its boundary theory together is discussed
in the primary work of
[Hsieh, Tachikawa and Yonekura](https://arxiv.org/abs/2003.11550);
their result is not imported as a completion of this graph's regulator.

The relative PQ bundle may have nonzero class in
H^2(X times I,X times boundary I;Z)=H^1(X;Z). Its holonomy is then a
winding circle-valued field without a global real angle. Equations
(9)–(11) are local variational formulas for the intrinsic global action;
they do not authorize dropping endpoint transition data. The aligned
constant-holonomy example below lies in the trivial relative sector.

## 4. The explicit radius force and the boundary terms

At fixed primitive fields and g, differentiating (4) with respect to
rho=ln b gives

\[
 \frac{\delta S_{PQ}}{\delta\rho(x)}=
 \sqrt{-g}\int_0^1dr\left[
 -\frac{\ell}{4g_{5P}^2}F_{\mu\nu}F^{\mu\nu}
 +\frac{1}{2g_{5P}^2\ell}F_{\mu r}F^{\mu}{}_{r}
 -\ell|D_\mu Q|_g^2+\frac{|D_rQ|^2}{\ell}
 -\ell m^2|Q|^2\right].
\tag{12}
\]

Equivalently this is integral dr sqrt(-G) T^r{}_r for this bulk sector.
The source action (2) has zero **explicit** rho derivative at fixed Q_a,
since the endpoint induced metric is g. This does not mean that its energy
or its on-shell radius dependence vanishes.

The same bookkeeping must be applied to every graph endpoint term.
In the root's selected dimensional prescription,

\[
 K_{phys,a}=L_0 e^{H_a},\qquad
 \partial_\rho K_{phys,a}|_{H_a}=0.
\tag{13}
\]

The seventeen positive kinetic blocks, their five Dirac bridges and one
sterile Majorana matrix are the existing 23 coefficient fields; no block
is removed by this prescription. In primitive trace fields the boundary
action contains all of their symmetrized kinetic bilinears, Dirac and
Majorana bilinears, the coefficient scalar kinetic term and selector,
the dressed sigma couplings and its fixed positive stiffness. Provided
these physical coefficients are held fixed as declared, these local
boundary terms have no explicit Jordan-frame rho derivative. They still
have metric stress, coefficient and sigma equations, and affect every
profile and spectral problem used in an on-shell reduction.

For example a variation of H in its kinetic bilinear requires

\[
 \delta K_{phys}=L_0\int_0^1
               e^{(1-t)H}\delta H e^{tH}\,dt,
\tag{14}
\]

not e^H delta H for a noncommuting variation. Differentiating the dressed
maps also supplies sigma currents and the other boundary vertices.
Setting these equations to zero by freezing their former Card numbers
after declaring them fields would omit actual Euler equations.

In bulk-normalized fields chi=sqrt(ell) psi the same endpoint metric is

\[
 \widetilde K_l=K_{phys}/\ell=e^H/b,
 \qquad \widetilde K_s=K_{phys}/\ell_s=4e^H/(sb)
\tag{15}
\]

when each edge is expressed in its own proper-length units. Consequently
d K-tilde includes -K-tilde d ln b, and its symmetrized metric connection
includes -d ln b/2 times the identity. This central part is flat; it does
not manufacture a new coefficient-space curvature. It must nevertheless
be retained in the normalization and domain transport. Boundary mass
forms and source traces transform at the same time. The total action
variation is coordinate-independent only after all these terms and the
bulk density/spin-connection terms are included.

Thus (13) differs from the earlier solved common-scale causal family with
K_phys proportional to ell. That earlier propagator theorem cannot be
transferred to (13) by leaving out the derivative of (15).

Under g_E=b g the endpoint potential and ordinary scalar/sigma kinetic
metric become U_E=b^-2 V_J and G_E,boundary=b^-1 G_J,boundary.
At unrescaled boundary spinors the kinetic density has the Weyl factor
b^-3/2. A canonical spinor rescaling changes the associated mass and
domain maps too. A zero explicit Jordan-frame radius derivative is
therefore not permission to discard those terms in Einstein-frame
matching. At a zero-fermion background their tree fermion tadpoles vanish;
their loop and fluctuating-field couplings do not vanish for that reason.

## 5. Wilson variation is a graph current, not a second Higgs equation

In anti-Hermitian long-edge connection notation let
partial_r U(r,0)=-A_r U(r,0), U(0,0)=1 and W=U(1,0). Then

\[
 \delta W=-\int_0^1 U(1,r)\delta A_r(r)U(r,0)\,dr.
\tag{16}
\]

For the selected finite functional S_W=-integral_X sqrt(-g) V_W(W,Sigma,b),
equation (16) distributes its variation along the actual edge as a
parallel-transported adjoint current. Its endpoint variations are tied to
the sigma and endpoint-reduction variations. It is not consistent to
vary an additional independent Higgs angle and the same A_r without
also imposing the constraint equating that angle with W.

The root's supplied tree term is

\[
 V_W=\kappa(L_0b)^{-4}(w(W,\Sigma)-w_*)^2,\qquad\kappa>0.
\tag{17}
\]

At fixed W,Sigma it gives partial_rho V_W=-4V_W, hence +4V_W in the
action's rho variation. Its Einstein potential scales as b^-6 and is
nonnegative. This is a chosen finite nonlocal-in-r interaction; it is
local on the four-dimensional base. Wilson-line Higgs potentials are the
physical setting of, for example,
[Hosotani, Noda and Takenaga](https://arxiv.org/abs/hep-ph/0410193),
but that work does not determine the finite coefficient or target in
(17). Formula (16) is obtained directly by varying the transport equation.

A quantum graph potential of the form ell^-4 W(dimless masses, K/ell,...)
also requires derivatives of those dimensionless arguments when dimensional
inputs are fixed. It is not generically a constant W times b^-4. Moreover,
the full old determinant must not be appended and its retained graph
fields then integrated out a second time. The selected tree term (17)
does not make that double counting legitimate.

## 6. Exact sourced messenger energy and its derivatives

Choose m>0, J0,J1>0 real, zero relative holonomy and constant b. In proper
coordinate y in [0,ell], the real stationary profile is

\[
 Q_0=v/\sqrt2,\qquad
 v(y)=\frac{\sqrt2[J_0\cosh m(\ell-y)+J_1\cosh my]}
                         {m\sinh(m\ell)}.
\tag{18}
\]

It obeys v''=m^2v, -v'(0)=sqrt(2)J0 and v'(ell)=sqrt(2)J1.
The zero gauge background solves its gauge equation in this colour-zero
branch. The full static energy, including the sources, is

\[
 E_Q=\frac12\int_0^\ell(v'^2+m^2v^2)dy
                       -\sqrt2[J_0v(0)+J_1v(\ell)].
\tag{19}
\]

The bulk integral is one half of the positive source pairing, by
integration by parts. Therefore

\[
 E_Q(b)=-\frac1m[A\coth x+B\operatorname{csch}x],\quad
 x=mL_0b,\quad A=J_0^2+J_1^2,\quad B=2J_0J_1.
\tag{20}
\]

This contains the self terms A coth x as well as the endpoint-to-endpoint
term B csch x. For fixed general source phases and constant holonomy theta,
replace A by |J0|^2+|J1|^2 and B by
2 Re(bar J0 J1 exp(i theta)). The aligned branch minimizes that energy
over theta. This is an explicit source choice and classical minimum,
not alignment of every quantum contribution to strong CP.

At fixed dimensional data the derivatives are

\[
 E'_Q(b)=L_0[A\operatorname{csch}^2x+
                    B\operatorname{csch}x\coth x]>0,
\tag{21}
\]
\[
 E''_Q(b)=-mL_0^2[2A\operatorname{csch}^2x\coth x+
 B\operatorname{csch}x(\coth^2x+\operatorname{csch}^2x)]<0.
\tag{22}
\]

Their values and E_Q(1) are given by x=mL0. These are derivatives with
respect to b; at b=1 the second derivative with respect to ln b is
E''_Q(1)+E'_Q(1), not E''_Q(1).

The envelope theorem here has a direct variational proof: the derivative
through Q_b vanishes against the full scalar Euler equation **and its
inhomogeneous source boundary equation**. Thus differentiating the full
energy at its stationary profile leaves only its explicit fixed-chart
radius variation,

\[
 bE'_Q(b)=\frac12\int_0^1
       [-\ell^{-1}(\partial_rv)^2+\ell m^2v^2]dr.
\tag{23}
\]

The bulk functional by itself is not stationary under those boundary
variations, so dropping the sources invalidates this argument. A relative
quantity E_Q(theta)-E_Q(0) would vanish at the aligned reference while
missing the entire negative energy (20), its stress and its radius force.

As a secondary check, direct Simpson integration of (19),(23) and centred
first/second differences of (20) were compared at b=0.3,1,2 for
(m,L0,J0,J1)=(1.3,0.8,0.4,0.7). The energy/envelope discrepancies were
below 4e-15; finite-difference discrepancies were below 1.1e-6 and 7.4e-6.
The formulas follow from the displayed exact integration and differentiation,
not those three numerical witnesses.

## 7. Local vacuum matching, collapse and the supplied barrier

Let T2 E denote the quadratic Taylor polynomial of (20) at b=1. The
finite Jordan-frame choice

\[
 \delta V_J(b)=-E_Q(1)-E'_Q(1)(b-1)
                          -\tfrac12E''_Q(1)(b-1)^2
\tag{24}
\]

cancels the value, first derivative and second derivative of this source
energy there. Multiplication by b^-2 leaves those three zero jets zero
in Einstein frame. Adding a supplied positive local radion well can
therefore set the desired **potential** curvature of the displayed
reference vacuum. These coefficients are finite matching inputs.

The small-radius expansion shows why this is not global stabilization:

\[
 E_Q(b)=-\frac{(J_0+J_1)^2}{m^2L_0 b}
          -\frac{L_0(2A-B)}6 b+O(b^3).
\tag{25}
\]

Consequently U_Q=b^-2 E_Q diverges as -const/b^3. The polynomial (24)
contributes at worst b^-2 after the Weyl change and cannot remove it.
The proposed new finite Einstein-frame term

\[
 U_{bar}=\lambda\mu_r^4\frac{(b-1)^4}{b^4},\qquad
                       \lambda>0,
\tag{26}
\]

has zero value, gradient and Hessian at b=1 and dominates the negative
b^-3 source divergence. In Jordan frame it is the local scalar function
lambda mu_r^4 (b-1)^4/b^2. It is a supplied interaction, not a source-free
prediction. For the source-plus-matching subsystem, E_Q tends to -A/m at
infinity, and b^-2(E_Q-T2E_Q) tends to -E''_Q(1)/2>0. Adding (26) is
therefore bounded below if the separately supplied radion well is bounded
below and introduces no faster negative divergence. In particular, the
tree potential with nonnegative coefficient/Wilson terms (17) has no
new negative collapse from those terms.

Boundedness does not alone make b=1 the unique global minimum. There is,
however, a precise source-only sufficient condition for the same selected
reference well U0=k(log b)^2, k=3M^2 m_r^2/4>0. No alternative radius
potential is added in this illustration. The expansions
coth x=1+2 sum_{n>=1} exp(-2nx) and
csch x=2 sum_{n>=0} exp(-(2n+1)x) imply E'''_Q>0.
Thus E_Q-T2E_Q is positive for b>1 and negative for 0<b<1. Define

\[
 \lambda_* =\sup_{0<b<1}
 \frac{\big[-b^2(E_Q-T_2E_Q)-k b^4(\log b)^2\big]_+}
                         {\mu_r^4(b-1)^4}.
\tag{27}
\]

This supremum is finite: the ratio tends to zero as b->0, and its positive
part vanishes in a neighbourhood of b=1 because U0=k(b-1)^2+O((b-1)^3)
dominates the cubic Taylor remainder. At large b the logarithmic well
also grows while the source-plus-matching Einstein term tends to its
positive finite limit. For lambda>lambda_* the
displayed source-corrected potential U0+b^-2(E_Q-T2E_Q)+U_bar is strictly
positive away from b=1 and zero there. This is a conditional one-variable
bound with specified coefficients, not a uniqueness theorem for every
field, topological sector or quantum correction of the full model.

In particular, a later negative scale-free graph term V_J=-|W|b^-4 would
give U_E=-|W|b^-6. Barrier (26) would **not** dominate it. A quantum
global-stability claim needs a bound on the actual total potential or
additional supplied interactions. Neither extrapolation to b=0 nor the
mathematical barrier is an assertion of EFT validity at arbitrarily short
lengths.

## 8. Profile kinetics and the coupled Hessian

The static profile also changes the radial kinetic coefficient. In the
unit chart put v_b(r)=v(y=ell r) from (18). A slowly varying radius gives

\[
 \Delta L_{kin,J}=-\tfrac12Z_{Q,J}(b)(\partial b)^2,
 \qquad Z_{Q,J}=\ell\int_0^1(\partial_b v_b(r))^2dr\ge0.
\tag{28}
\]

For the Einstein metric g_E=b g,

\[
 Z_{Q,E}=L_0\int_0^1(\partial_bv_b)^2dr,
\tag{29}
\]

in addition to any gravitational, coefficient and other profile terms.
For example the conventional reduced Einstein term gives
Z_grav=3M4^2/(2b^2). Formula (28) is the leading derivative contribution
in a regime with a gapped heavy profile Hessian and a justified derivative
expansion. It does not extend such an expansion through an unexamined
threshold.

For the isolated aligned PQ branch the scalar Hessian is positive, as
shown by the completed factorization in the causal note. At b=1, if H_QQ
denotes its invertible physical/gauge-fixed heavy block, the local effective
radial Hessian is

\[
 H_{bb}^{eff}=H_{bb}-H_{bQ}H_{QQ}^{-1}H_{Qb}
                  =\frac{d^2 V_{on-shell}}{db^2}.
\tag{30}
\]

This is why the derivatives of (20), rather than a partial derivative
with a frozen profile, enter matching. Positive H_QQ and a positive
Schur complement imply positivity of that coupled potential block.
The physical radial frequency additionally depends on the full kinetic
metric, including (28)–(29), and on retained mixing and constraints.
No physical radion pole mass follows just by labelling the reference
potential coefficient m_r^2.

## 9. Noether consistency and the five-dimensional truncation boundary

All these terms can be assembled as a reduced four-dimensional covariant
action. Denote E_b=(1/sqrt(-g)) delta S/delta b. Its diffeomorphism
identity, on the other matter/gauge equations and their natural boundary
conditions, is

\[
 \nabla_\mu T^{\mu}{}_{\nu}=E_b\partial_\nu b.
\tag{31}
\]

Off shell there are the corresponding coefficient, sigma, Q and gauge
Euler terms. If prescribed source functions vary over X, their background
variations and external-force terms must also be included. With the fixed
constant sources selected here they add no such external gradient.
Omitting (20) from E_b while retaining the sourced fields and their stress
would violate the identity required alongside the Einstein equations.

This is not a proof that the metric ansatz (1) is a consistent truncation
of an unrestricted five-dimensional gravitational theory. A direct
counterexample is a radius-dependent real profile Q=v(b(x),r)/sqrt(2):

\[
 T^Q_{\mu r}=(\partial_bv)(\partial_rv)\partial_\mu b,
\tag{32}
\]

which is generally nonzero. The block-diagonal, r-independent warped
product (1) has Einstein tensor component G_{mu r}=0. Its omitted mixed
Einstein equation is therefore not automatically solved. Even for
constant b the source energy density is generally r-dependent and may
require warp/brane metric profiles beyond (1). Other stress contributions
could compensate, but that must be derived rather than assumed.

The precise result is consequently a variationally specified reduced
action and an explicit sourced reference construction. The remaining
common-action work includes all graph boundary and coefficient equations,
their gauge/diffeomorphism constraints, the variable-background domain,
and quantum matching without double counting. A complete five-dimensional
backreaction or ultraviolet theory remains a separate problem.
