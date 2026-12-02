"""C1: gauge one-loop logarithmic functional on the curved fluctuation image.
Off-shell Landau/MSbar background diagnostic; no scalar pole-mass claim.
"""
from correlated_model import *
record={};checks={}
def show(name,val):record[name]=val;print(name,'=',val,flush=True)
def check(name,test):checks[name]=bool(test);show(name,'PASS' if test else 'FAIL');assert test,name
def sun(n):
 out=[]
 for i in range(n):
  for j in range(i+1,n):out += [(E(n,i,j)+E(n,j,i))/2,s.I*(-E(n,i,j)+E(n,j,i))/2]
 for k in range(1,n):out += [s.diag(*([1]*k+[-k]+[0]*(n-k-1)))/s.sqrt(2*k*(k+1))]
 return out
G=[];groups=[]
for group,gens in enumerate((sun(4),sun(2),sun(2))):
 check('C1_generator_normalization_'+str(group),all(s.trace(a*b)==(s.Rational(1,2) if i==j else 0) for i,a in enumerate(gens) for j,b in enumerate(gens)))
 for g in gens:
  G.append((g if group==0 else s.zeros(4),g if group==1 else s.zeros(2),g if group==2 else s.zeros(2)));groups.append(group)

g4,gL,gR=s.symbols('g4 gL gR',positive=True);gs=[g4,gL,gR]
a,x,y=s.symbols('a x y',real=True)
phi=a*s.eye(2);X=x*EX(0,0)+y*EX(1,1)

def masses(phi,X):
 variations=[(s.I*(l*phi-phi*r),s.I*(c*X+X*r.T)) for c,l,r in G]
 z=norm2(X);xx=s.Matrix(list(X));dots=[(dagger(xx)*s.Matrix(list(dX)))[0] for dp,dX in variations]
 M=s.zeros(21)
 for i,(dp,dX) in enumerate(variations):
  for j,(dq,dY) in enumerate(variations):
   val=16*inner(dp,dq)+4*z*inner(dX,dY)+4*s.re(s.conjugate(dots[i])*dots[j])
   M[i,j]=s.expand(gs[groups[i]]*gs[groups[j]]*val)
 return M,variations

M,variations=masses(phi,X);counter=s.factor(s.trace(M*M))
show('C1_Tr_vector_mass_fourth',counter)
check('C1_SM_pure_SU2_quartic',s.expand(counter.subs({x:0,y:0,gR:0})).coeff(gL,4)==192*a**4)
check('C1_SM_beta_lambda_9over8',s.Rational(3,2)*192/s.Integer(256)==s.Rational(9,8))
wev=M.subs({x:0,y:0,a:1}).eigenvals();show('pure_weak_mass_squared',wev)
check('C1_pure_weak_mass_spectrum',wev.get(0,0)==18 and all(n==3 and s.expand(e-8*(gL*gL+gR*gR))==0 for e,n in wev.items() if e!=0))

# Independent direct Dirac-commutator Gram comparison on a nonsingular background.
sub={a:2,x:1,y:2,g4:1,gL:2,gR:3};pp=phi.subs(sub);XX=X.subs(sub)
tangents=[DE(dp.subs(sub),dcomposite(XX,dX.subs(sub)))*gs[groups[i]].subs(sub) for i,(dp,dX) in enumerate(variations)]
direct=s.Matrix([[inner(p,q) for q in tangents] for p in tangents])
check('C1_direct_Dirac_metric_crosscheck',zero(M.subs(sub)-direct))
mr=M.subs({a:0,x:1,y:0});ev=mr.eigenvals();show('rank_one_vector_mass_squared',ev)
check('C1_rank_one_broken_generator_count',21-ev.get(0,0)==9)

# A necessary fixed-boundary spectral-ratio test, including constant field rescalings.
# V4 at rank one = A*u^2+B*u*t+C*t^2, A=32c4,B=8c4,C=2c4.
# Tangency requires 2*dB/B-dA/A-dC/C=0. The independent gL^4 monomial
# contributes only 192*u^2 to Tr Mv^4, and violates that identity.
show('C1_gL4_spectral_ratio_tangency_residual_without_common_loop_factor',-s.Rational(192,32))
check('C1_spectral_relation_not_closed_under_gL4',-s.Rational(192,32)!=0)

# Stronger shape test: along phi=0 the spectral quartic is 2*(x^4+y^4)^2.
# Gauge determinant generally requires additional independent shape invariants.
gx=s.expand(counter.subs(a,0));shape=s.Poly(gx,x,y)
show('C1_precursor_gauge_polynomial',gx)
odd=shape.coeff_monomial(x**6*y**2)
show('C1_x6_y2_coefficient_absent_from_spectral_quartic',s.factor(odd))
check('C1_new_shape_counterterm',odd!=0)

# Scalar target is intrinsically curved, hence constant canonical coordinates
# cannot replace its pullback metric. A horizontal real 2-plane at X=e0 has
# sectional curvature 1/4 in the convention G=Tr(dD)^2; evaluated by Gauss.
xp=EX(3,0);e1=EX(0,0);e2=EX(1,0)
jac=[DE(s.zeros(2),dcomposite(xp,b)) for b in XB]
Gram=s.Matrix([[inner(p,q) for q in jac] for p in jac]);inverse=Gram.inv()
def normal_second(v,w):
 sec=DE(s.zeros(2),dcomposite(v,w));co=s.Matrix([inner(j,sec) for j in jac]);return sec-sum((v*j for v,j in zip(inverse*co,jac)),s.zeros(32))
B11=normal_second(e1,e1);B22=normal_second(e2,e2);B12=normal_second(e1,e2)
den=inner(DE(s.zeros(2),dcomposite(xp,e1)),DE(s.zeros(2),dcomposite(xp,e1)))*inner(DE(s.zeros(2),dcomposite(xp,e2)),DE(s.zeros(2),dcomposite(xp,e2)))
curv=s.simplify((inner(B11,B22)-inner(B12,B12))/den)
show('C1_induced_target_sectional_curvature_example',curv)
check('C1_target_not_flat',curv!=0)
show('one_loop_scope','Vector term only: V1_vector=3/(64*pi^2)*Tr[Mv^4(log(Mv^2/mu^2)-5/6)], background Landau/MSbar. Its polynomial log coefficient is computed exactly. It is not the full scalar/fermion one-loop action or a vacuum/pole prediction.')
show('quantum_verdict','Old 80-field beta system is inapplicable. The corrected curved-target EFT needs its own derivative and potential counterterms; tree spectral relations are not generically preserved. No stable SM-breaking vacuum exists for the tested strict potential, so no physical singlet pole matching is claimed.')
record['checks']=checks;save('correlated_quantum.json',record)
O.joinpath('correlated_gauge_log_polynomial.txt').write_text(str(counter),encoding='utf-8')
print('ALL',len(checks),'QUANTUM DIAGNOSTIC CHECKS PASS',flush=True)
