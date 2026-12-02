"""B1--B2: strict spectral potential on the actual fluctuation image."""
from correlated_model import *
record={};checks={}
def show(name,val):record[name]=val;print(name,'=',val,flush=True)
def check(name,test):checks[name]=bool(test);show(name,'PASS' if test else 'FAIL');assert test,name

u,t=s.symbols('u t',real=True)
chi,c2,c4=s.symbols('chi c2 c4',positive=True)
V=c4*(32*u*u+8*u*t+2*chi*chi*t*t)-c2*(32*u+2*t)
certificate=32*c4*(u-c2/(2*c4)+t/8)**2+2*c2*t+c4*(2*chi**2-s.Rational(1,2))*t*t
check('B1_global_square_certificate',s.expand(V+8*c2*c2/c4-certificate)==0)
show('global_minimum','u=c2/(2*c4), X=0, Vmin=-8*c2^2/c4; chi in [1/2,1]')
show('global_unbroken_group','SU(4) x SU(2)_diagonal, locally; not the Standard Model')
station=s.solve([s.diff(V,u).subs(chi,1),s.diff(V,t).subs(chi,1)],(u,t))
show('rank_one_mixed_stationary_solution',station)
check('B1_no_positive_mixed_stationary',s.simplify(station[t]+2*c2/(3*c4))==0)

# At c2=2,c4=1 the two nonzero precursor backgrounds below are stationary.
for name,p0,x0 in [('PS_rank_one',s.zeros(2),X0),('equal_rank_two',s.zeros(2),EX(0,0)+EX(1,1)),('global_vertex',s.eye(2),s.zeros(4,2))]:
 # Differentiate the three scalar invariants first, avoiding expansion of a
 # degree-eight polynomial in sixteen real variables.
 u0=norm2(p0)/2;z0=norm2(x0);Q=dagger(x0)*x0;p=s.trace(Q*Q)
 vs=s.Matrix([64*u0+8*z0*z0-64,16*u0*z0-8*z0,4*p])
 vss=s.Matrix([[64,16*z0,0],[16*z0,16*u0-8,0],[0,0,4]])
 Ju=[inner(p0,q) for q in QB]+[0]*16
 Jz=[0]*4+[2*inner(x0,b) for b in XB]
 dQ=[dagger(b)*x0+dagger(x0)*b for b in XB]
 Jp=[0]*4+[2*s.trace(Q*d) for d in dQ]
 Jac=s.Matrix([Ju,Jz,Jp]);Hu=s.diag(*([2]*4+[0]*16));Hz=s.diag(*([0]*4+[2]*16));Hp=s.zeros(20)
 for i,bi in enumerate(XB):
  for j,bj in enumerate(XB):Hp[4+i,4+j]=s.expand(2*s.trace(dQ[i]*dQ[j])+2*s.trace(Q*(dagger(bi)*bj+dagger(bj)*bi)))
 grad=Jac.T*vs;hess=Jac.T*vss*Jac+vs[0]*Hu+vs[1]*Hz+vs[2]*Hp
 check('stationary_'+name,zero(grad))
 # Cross-check the chain-rule Hessian by all twenty exact directional polynomials.
 ep=s.symbols('ep',real=True)
 for i,(dp,dx) in enumerate([(q,s.zeros(4,2)) for q in QB]+[(s.zeros(2),b) for b in XB]):
  pp=p0+ep*dp;xx=x0+ep*dx;u1=norm2(pp)/2;z1=norm2(xx);q1=dagger(xx)*xx
  v1=s.expand(32*u1*u1+8*u1*z1*z1+2*s.trace(q1*q1)**2-64*u1-4*z1*z1)
  assert s.expand(2*v1.coeff(ep,2)-hess[i,i])==0
 check('directional_Hessian_'+name,True)
 tangent=[DE(q,s.zeros(8)) for q in QB]+[DE(s.zeros(2),dcomposite(x0,b)) for b in XB]
 metric=s.Matrix([[inner(a,b) for b in tangent] for a in tangent]);show('metric_rank_'+name,metric.rank())
 if metric.det()!=0:
  ev=metric.inv()*hess;eigs=ev.eigenvals();show('canonical_mass_squared_'+name,eigs)
  inertia=[sum(n for e,n in eigs.items() if e<0),sum(n for e,n in eigs.items() if e==0),sum(n for e,n in eigs.items() if e>0)]
  show('physical_inertia_negative_zero_positive_'+name,inertia)
  if name=='PS_rank_one':check('B2_rank_one_inertia',inertia==[10,9,1])
 else:
  show('global_vertex_weak_mass_squared',(metric[:4,:4].inv()*hess[:4,:4]).eigenvals())
  show('global_vertex_warning','The sixteen X coordinates have zero kinetic metric here; their zero coordinate Hessian is NOT a massless-particle count.')
 save('correlated_vacuum_'+name+'.json',dict(metric=metric.tolist(),hessian=hess.tolist(),gradient=list(grad)))

eps=s.symbols('epsilon',real=True);xp=X0+eps*EX(0,1);qp=dagger(xp)*xp;zz=norm2(xp)
vx=s.expand(2*s.trace(qp*qp)**2-4*zz*zz)
show('PS_rank_one_accessible_path_potential',vx)
check('B2_accessible_negative_direction',vx.coeff(eps,2)==-8)
show('Higgs_portal','8*c4*u*(Xdagger X trace)^2; present for the single quaternionic Higgs. There is no independent orthogonal bidoublet to discard.')
show('strict_spectral_verdict','FAIL: corrected field space still has a PS-breaking rank-one saddle and its global minimum has the wrong unbroken group.')
record['checks']=checks;save('correlated_vacuum.json',record)
print('ALL',len(checks),'EXACT VACUUM CHECKS PASS; PHYSICAL VACUUM TEST FAIL',flush=True)
