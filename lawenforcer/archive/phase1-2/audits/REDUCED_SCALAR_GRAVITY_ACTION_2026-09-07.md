# Reduced scalar/gravity action: computed coefficients and an exact obstruction

7 September 2026. Uses [the declared operator and matching convention](OPERATOR_UNITS_MATCHING_CONVENTION_2026-09-07.md). This supplies the complete bulk a0+a2+a4 reduction of one specified Dirac-scalar class, and an untruncated constant-scalar result. It is not labelled the complete physical action of the metric-bundle programme.

## 1. Operator calculation

Let d=14, d_S=128, and let tr denote only the rank-r coefficient trace. Use the reference operator and E defined in the convention note. Clifford traces give

tr_spin,coeff E = d_S(-r R_Y/4-tr Phi^2),

tr_spin,coeff E^2 = d_S[r R_Y^2/16 + (R_Y/2)tr Phi^2 + tr Phi^4 + tr(D_A Phi D^A Phi) - tr(F_AB F^AB)/2],

tr_spin,coeff Omega_AB Omega^AB = d_S[-r |Riem_Y|^2/8 + tr(F_AB F^AB)].

Insert these into the universal Laplace-type bulk coefficients ([Vassilevich, equation 4.28](https://arxiv.org/pdf/hep-th/0306138)). Up to integrated total divergences on a closed reference, the coefficient densities divided by d_S/(4pi)^7 are

- a0: r;
- a2: -r R_Y/12-tr Phi^2;
- a4: r[5 R_Y^2/4-2|Ric_Y|^2-7|Riem_Y|^2/4]/360 + R_Y tr Phi^2/12 + tr(D Phi)^2/2 + tr Phi^4/2 - tr(F_AB F^AB)/6.

These formulas include the scalar kinetic, quadratic, quartic, non-minimal and gauge terms simultaneously. In particular the scalar-curvature cross term does not vanish. Anti-Hermitian F makes -tr F^2 positive in Euclidean signature. The coefficient identities are checked by explicit Clifford matrices in dimensions 4 and 14 in the accompanying script.

## 2. Fixed-product reduction, retaining all terms through a4

Assume a fixed physical fibre volume V_F, no warping, base-only coefficient gauge field, and Phi pulled back from X. Suppose the specified reference fibre has the corrected local invariants

u=R_F/ell_F^2=-9/ell_F^2,
v=|Ric_F|^2/ell_F^4=9/ell_F^4,
w=|Riem_F|^2/ell_F^4=27/(2 ell_F^4).

Existence of the required global elliptic realization and regulated volume is an explicit premise. If a reference has different invariants, keep u,v,w symbolic instead of importing these numbers.

Set A=fhat6 Lambda12, B=fhat5 Lambda10, C=fhat7 Lambda14 and N=c_spec d_S V_F/(4pi)^7, where c_spec>0 is the common spectral-action multiplier. The resulting Euclidean density is

L_E/N = r C - A[r(R_X+u)/12+tr Phi^2]
 + B{r[5(R_X+u)^2/4-2(|Ric_X|^2+v)-7(|Riem_X|^2+w)/4]/360
       +(R_X+u)tr Phi^2/12 + tr(D Phi)^2/2 + tr Phi^4/2 - tr F^2/6}.

Thus every bulk term at these three heat orders is displayed. Boundary/domain terms, higher heat coefficients and finite renormalization terms are additional; no divergent moment has been used to delete them.

The four-dimensional Einstein, potential and scalar kinetic coefficients are

F(Phi) = N [r A/6-r B u/72-B tr Phi^2/6],

V(Phi) = N{r[C-Au/12+B(5u^2/4-2v-7w/4)/360]
             -(A-Bu/12)tr Phi^2 + (B/2)tr Phi^4},

L_E,kin = (N B/2)tr(D Phi)^2.

For the stated corrected fibre, the purely internal a4 number is exactly

(5u^2/4-2v-7w/4)/360 = 53/(320 ell_F^4).

The base curvature-squared term is

N r B (-18 C_Weyl^2+11 E_GB)/1440,

using the four-dimensional Weyl/Euler identities. It has no independent R_X^2 at this order. Higher-dimensional cross terms and higher heat orders have already contributed to F and V and are not excluded at later orders.

If tr(T_A T_B)=I_AB for Hermitian coefficient generators, the Euclidean gauge term gives H_AB=(2 N B/3) I_AB in the convention H_AB F^A F^B/4. This matching formula is for this coefficient action; it is not a formula for the independent graph gauge coefficients without a bridge between the two operators.

## 3. Canonical scalar and a warning from the formal quartic minimum

For Phi=phi Y with constant Hermitian Y, let t2=tr Y^2>0, t4=tr Y^4 and h=sqrt(N B t2) phi. Assume B>0. The non-minimal coupling becomes xi=1/6 at this heat order:

F(h)=F(0)-h^2/6,
V(h)=V0-(A/B-u/12)h^2+[t4/(2 N B t2^2)]h^4.

This is a concrete counterexample to universal xi=0. With K normalized to one, the formal polynomial stationary point satisfies

h_v^2=N(A-Bu/12)t2^2/t4,
F(h_v)=N(A-Bu/12)[r-t2^2/t4]/6.

Cauchy-Schwarz gives t2^2<=r t4. If Y^2 is proportional to the identity, equality holds and F(h_v)=0. The simplest equal-Yukawa quartic minimum therefore has a degenerate Einstein coefficient in this model; it is not a healthy Einstein vacuum. Unequal eigenvalue magnitudes can avoid this equality, but do not establish a full physical vacuum. These statements concern the formal polynomial truncation; the next section tests whether its minimum survives the full spectral function.

On a region F>0, the two-derivative Einstein-frame metric is g_E=(F/M_Pl^2)g_L. If F0=F(0)>0, its scalar kinetic coefficient and potential are

K_E(h)=M_Pl^2[1/F+3(F')^2/(2F^2)]=M_Pl^2 F0/F^2,
V_E(h)=M_Pl^4 V(h)/F(h)^2.

An exactly canonical coordinate for this two-derivative truncation is chi=sqrt(6)M_Pl artanh[h/sqrt(6F0)]. The surface F=0 lies at infinite chi and is excluded from this Einstein chart. This transformation does not delete the curvature-squared terms or their effects.

A self-consistent constant-field curved vacuum must satisfy V'F-2VF'=0, not merely V'=0. For V=V0-mu2 h^2+lambda4 h^4 and z=h^2, a nonzero stationary point, when the denominator is nonzero, obeys

z=(mu2 F0-V0/3)/(2 lambda4 F0-mu2/6).

It must additionally lie in z>=0 and F>0 and pass a stability check. The absolute vacuum coefficient V0 therefore affects even the scalar stationary point after gravity is included. For a flat vacuum one also needs V=0; the flat polynomial minimum alone supplies neither condition. Higher heat orders and quantum terms change these formulas.

## 4. Exact constant-field potential and the missing minimum

Here no heat truncation is made. Take flat Euclidean X per unit volume with trivial base gauge background, a specified internal Dirac-square operator P_F on internal spinors and the coefficient bundle, and a constant, covariantly constant Phi=phi Y. Require a genuine product operator and product self-adjoint domain, P_0=P_X tensor I+I tensor P_F; boundary or Wentzell domains need not have this property. In particular Y commutes with the internal unperturbed Dirac operator. Let the cutoff have a positive Laplace representation f(z)=integral exp(-tz) dnu(t), with sufficient convergence. The corrected heat-kernel profile family f_tau belongs to this class on its stated positive measure.

Because the odd scalar term anticommutes with the unperturbed Dirac operator when Phi is constant and covariantly constant, P_Phi=P_0+phi^2 Y^2. Heat factorization gives the exact spectral potential density

V_exact(z) = [4 c_spec/(4pi)^2] integral dnu(t) (t/Lambda^2)^(-2)
              Tr_(F,E){exp[-(t/Lambda^2)P_F] exp[-(t/Lambda^2) z Y^2]},
z=phi^2.

The joint trace includes internal spin and coefficient indices once. Only when P_F acts trivially on the coefficient factor may it be split into an internal heat trace times a separate coefficient trace. This distinction also applies to the resummed coefficients below.

For every finite z with convergent differentiated trace,

dV_exact/dz = -[4 c_spec/(4pi)^2] integral dnu(t) (t/Lambda^2)^(-1)
       Tr_(F,E){exp[-(t/Lambda^2)P_F] Y^2 exp[-(t/Lambda^2) z Y^2]} < 0,

provided Y acts nontrivially on the traced Hilbert space and the positive measure has nonzero support at t>0. A retained-sector projection must preserve the product/domain and commutation assumptions; scalar modes discarded by that projection cannot make this inequality strict. Thus this minimal commuting, positive-profile scalar completion has **no finite nonzero stationary minimum** of its exact constant-field spectral potential. A field-independent vacuum subtraction cannot change this result. If Y has a kernel, an asymptotic constant can remain; it still produces no finite stationary minimum.

The one-eigenvalue example is decisive: f(z)=exp(-z) gives exp(-phi^2/Lambda^2), whereas its quartic expansion 1-phi^2/Lambda^2+phi^4/(2 Lambda^4) has a spurious minimum at phi^2=Lambda^2. At that point the discarded terms are not parametrically small. The alleged minimum comes from using a small-field expansion at the cutoff scale.

This is an obstruction for the explicitly supplied minimal Dirac-scalar class, not a theorem against every Higgs or Wilson-line mechanism. It does not apply to a general noncommuting scalar/background, a fluctuating volume, a different field-dependent measure, the quantum determinant with its statistics signs, or an action with independently matched scalar terms. The Wilson angle changes boundary conditions and cannot be substituted for the commuting additive Phi of this proof.

The monotonicity statement holds for the exact flat-base spectral potential. It is not by itself a no-go theorem for a self-consistent curved vacuum: that question includes the scalar dependence of the gravitational coefficients, as the Einstein-frame condition above demonstrates.

## 5. Internal resummation of the gravitational coefficients

The same product operator/domain with trivial base coefficient gauge background gives a useful formula without truncating internal curvature. For Phi=0 define

I_j = integral dnu(t) (t/Lambda^2)^(j-2) K_F(t/Lambda^2).

Expanding only the base heat kernel gives, through base curvature squared,

S_E = [4 c_spec/(4pi)^2] integral_X {I_0-I_1 R_X/12
                 +I_2[5 R_X^2/4-2|Ric_X|^2-7|Riem_X|^2/4]/360+...}.

K_F includes the internal spin and coefficient trace, so they are not multiplied a second time. These formulas retain all internal spectral orders, conditional on the trace and its convergence. For constant commuting Phi, insert exp[-(t/Lambda^2)Phi^2] in K_F. They are not an evaluation of the programme's still-unspecified physical internal heat trace.

For that constant scalar define the resulting weighted traces as I_j(z). With c4=4c_spec/(4pi)^2, the exact-in-internal-spectrum coefficients at leading base curvature are V(z)=c4 I_0(z) and F(z)=c4 I_1(z)/6>0 at finite z, under the same positive-measure and convergence assumptions. Thus the zero of the polynomial F found in section 3 is not a zero of this resummed positive-profile coefficient.

For the special case Y^2=y^2 I, y^2>0, and no independently added vacuum or Einstein term, I_j'(z)=-y^2 I_(j+1)(z). Cauchy-Schwarz on the positive weighted heat measure gives I_0 I_2>=I_1^2. Consequently

d[I_0/I_1^2]/dz=y^2(2I_0 I_2-I_1^2)/I_1^3>0.

Since the corresponding two-derivative Einstein-frame potential is 36 M_Pl^4 I_0/(c4 I_1^2), it increases with z in this equal-magnitude case; its minimum over z>=0 is at zero. This is an additional obstruction to a finite nonzero scalar vacuum in that restricted completion. It is exact in internal spectral orders but does not omit the need to check higher base-curvature terms, scalar derivative terms, quantum corrections or new matching coefficients in any proposed physical vacuum.

## 6. What the calculation settles

The bulk a4 reduction, canonical normalization, finite-dimensional matching identities and exact monotonicity obstruction are explicit results. The parent programme still lacks the full positive operator/domain and physical scalar map needed to evaluate its complete reduced action. The flat graph Card leaves gravitational counterterms and the absolute vacuum constant undetermined. Supplying a stabilizing scalar interaction or changing the operator class is therefore a new physical input to be displayed and tested, not a consequence of the corrected curvature alone.
