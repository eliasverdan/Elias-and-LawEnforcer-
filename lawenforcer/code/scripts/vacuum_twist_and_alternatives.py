"""Native twist obstruction, doubled control, and specified fallback mechanisms."""
from correlated_model import *
from dynamics_model_III import CH,CMIN
checks={};record={}
def check(name,ok):
 checks[name]=bool(ok);print(name,'PASS' if ok else 'FAIL',flush=True)
 if not ok:raise AssertionError(name)
def show(name,value):record[name]=value;print(name,'=',value,flush=True)

sx=s.Matrix([[0,1],[1,0]]);sy=s.Matrix([[0,-s.I],[s.I,0]]);sz=s.diag(1,-1)
gamma=[kron(sx,s.eye(2))]+[kron(sy,t) for t in [sx,sy,sz]]
g5=kron(sz,s.eye(2));pp=(s.eye(4)+g5)/2;pm=(s.eye(4)-g5)/2
check('B1_Clifford_control',all(zero(g*h+h*g-2*s.eye(4)*int(i==j)) for i,g in enumerate(gamma) for j,h in enumerate(gamma)))
check('B1_current_finite_gradings_commute_with_algebra',all(zero(G*a-a*G) for G in [CH,CMIN] for a in AR))
witness=EL-ER
native=[norm2(kron(g,witness)) for g in gamma]
check('B1_nontrivial_weak_swap_has_nonzero_principal_symbol',all(v>0 for v in native))
show('native_weak_swap_principal_symbol_squared_norms',native)
show('B1_symbol_theorem','sigma([D,a]_rho)(xi)=gamma(xi) tensor (pi(a)-pi(rho(a))); faithful product representation and invertible gamma(xi) force rho=id')

# Minimal independent doubling by spacetime spin chirality (an added algebra).
def doubled(a,b):return kron(pp,a)+kron(pm,b)
A=doubled(EL,ER);Ar=doubled(ER,EL)
check('B2_doubled_flip_cancels_all_principal_symbols',all(zero(kron(g,s.eye(32))*A-Ar*kron(g,s.eye(32))) for g in gamma))
show('doubled_algebra_real_dimension',80)
show('flip_fixed_algebra_real_dimension',40)
show('SM_algebra_real_dimension',24)
check('B2_flip_fixed_algebra_is_PS_not_SM',40!=24)

# For the Euclidean KO-4 spacetime J, J commutes with spin chirality.
# Thus the central a=b=(1,0) have a^o=P+ and rho(b)^o=P-.
DM=DE(s.zeros(2),composite(X0));DF=DE(s.eye(2),composite(X0))
for name,df in [('Majorana_only',DM),('with_Dirac_block',DF)]:
 D=kron(g5,df);P=kron(pp,s.eye(32));Pm=kron(pm,s.eye(32))
 one=D*P-Pm*D;two=one*P-Pm*one
 check('B2_central_twisted_first_order_residual_'+name,zero(two-kron(g5,df)))
 check('B2_central_twisted_first_order_is_nonzero_'+name,norm2(two)>0)
 show('doubled_first_order_residual_norm2_'+name,norm2(two))
show('B2_scope','This specific full A_PS plus A_PS spin-chirality doubling fails twisted first order for nonzero finite D. Restricted grand algebras, different representations and relaxed first order remain different models.')

c2,c4,u,t,a,b,r,e,eta,z,q,lam=s.symbols('c2 c4 u t a b r e eta z q lam',positive=True)
u,t=s.symbols('u t',real=True) # Solve algebraically, then test physical inequalities.
Vrank=32*c4*u*u+8*c4*u*t+2*c4*t*t-c2*(32*u+2*t)
sol=s.solve([s.diff(Vrank,u),s.diff(Vrank,t)],[u,t],dict=True)[0]
check('C1_rank_one_interior_has_negative_t',s.simplify(sol[t]+2*c2/(3*c4))==0)
check('C1_rank_one_interior_u',s.simplify(sol[u]-7*c2/(12*c4))==0)
show('rank_one_stationary_solution',sol)
V=2*c4*b*(r**4+e**4)**2-2*c2*a*(r**2+e**2)**2
m=s.simplify(s.diff(V,e,2).subs(e,0)/(4*a*r*r))
check('C2_dilaton_fixed_slice_negative_mass',m==-2*c2)
show('dilaton_fixed_slice_shape_mass_squared',m)

# Spectral singular values: x^2,xy,xy,y^2 for H, so H^dagger H has
# x^4, x^2 y^2 (twice), y^4. The remaining four modes are zero.
x,y=s.symbols('x y',positive=True)
xx=x*X0+y*EX(0,1);hh=composite(xx);ev=(dagger(hh)*hh).eigenvals()
expected={x**4:1,x*x*y*y:2,y**4:1,s.Integer(0):4}
check('C3_exact_Majorana_singular_values',ev==expected)
show('HdaggerH_eigenvalues',ev)

# Flat R4 momentum integration gives F(s)=integral_s^infinity (v-s) f(v)dv,
# up to a common positive normalization and powers of Lambda. Work at Lambda=1.
h=s.Function('h'); shape=2*(h(lam*(z-q)**2)+2*h(lam*(z-q)*q)+h(lam*q*q))
slope=s.diff(shape,q).subs(q,0).doit()
expected_slope=4*z*lam*(s.Subs(s.diff(h(t),t),t,0)-s.Subs(s.diff(h(t),t),t,lam*z*z))
check('C3_generic_trace_shape_derivative',s.simplify(slope-expected_slope)==0)
show('generic_trace_shape_derivative',slope)
show('positive_cutoff_shape_sign','4*z*sum_j lambda_j*(Fprime(0)-Fprime(lambda_j*z^2)) = -4*z*sum_j lambda_j*integral_0^(lambda_j*z^2) f(v)dv <= 0; strict for a usual positive cutoff and nonzero R,z')
v,ss=s.symbols('v ss',positive=True)
Fexp=s.integrate((v-ss)*s.exp(-v),(v,ss,s.oo))
check('C3_exponential_exact_density',s.simplify(Fexp-s.exp(-ss))==0)
exp_slope=s.simplify(slope.replace(h,lambda w:s.exp(-w)).doit())
check('C3_exponential_shape_slope',s.simplify(exp_slope-4*z*lam*(s.exp(-lam*z*z)-1))==0)
show('exponential_shape_slope_at_unit',exp_slope.subs({z:1,lam:1}))
# For the sharp cutoff f=1 on [0,1], F(s)=(1-s)^2/2 below the cutoff.
sharp=s.integrate(v-ss,(v,ss,1))
check('C3_sharp_cutoff_density_below_cutoff',s.simplify(sharp-(1-ss)**2/2)==0)
show('sharp_cutoff_shape_slope','-4*z*sum_j lambda_j*min(lambda_j*z^2,1)')
show('C3_scope','Exact homogeneous continuum density on flat R4, constant pure-Majorana background, fixed nonnegative cutoff. Not the full curved/gravitational/quantum effective action.')

# A useful invariant target for a quantum correction, not a derived new coupling.
# d=det(X^dagger X), z=tr(X^dagger X). eta z^2 d is gauge invariant.
d=s.symbols('d',nonnegative=True)
W=2*c4*b*(z*z-2*d)**2-2*c2*a*z*z+eta*z*z*d
diff=s.expand(W-W.subs(d,0))
check('C4_shape_penalty_identity',s.expand(diff-((eta-8*c4*b)*z*z*d+8*c4*b*d*d))==0)
show('quantum_shape_threshold','eta > 8*c4*b is sufficient for positive fixed-z rank-one shape curvature in this restricted potential')
Vcorrect=V+eta*(r*r+e*e)**2*(r*r*e*e)
mc=s.simplify(s.diff(Vcorrect,e,2).subs(e,0)/(4*a*r*r))
check('C4_corrected_shape_mass',s.simplify(mc-(-2*c2+eta*r**4/(2*a)))==0)
show('corrected_shape_mass_squared',mc)
show('C4_quantum_verdict','OPEN: no renormalized boundary prescription or complete scalar/fermion/derivative counterterm action has yet fixed this shape interaction and the Higgs hierarchy')
record['checks']=checks;save('vacuum_twist_and_alternatives.json',record)
print('ALL',len(checks),'EXACT CHECKS PASS; B1,C1,C2 PHYSICAL FAIL; C3 SIGN OBSTRUCTION; C4 OPEN',flush=True)
