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
coords=s.symbols('x0:20',real=True)
phi=quat(coords[:4]);X=sum((v*b for v,b in zip(coords[4:],XB)),s.zeros(4,2))
z=norm2(X);Q=dagger(X)*X;uu=sum(v*v for v in coords[:4])
vv=s.expand(32*uu*uu+8*uu*z*z+2*s.trace(Q*Q)**2-2*(32*uu+2*z*z))

for name,p0,x0 in [('PS_rank_one',s.zeros(2),X0),('equal_rank_two',s.zeros(2),EX(0,0)+EX(1,1)),('global_vertex',s.eye(2),s.zeros(4,2))]:
 pcoords=[s.re(p0[0,0]),s.im(p0[0,0]),s.re(p0[0,1]),s.im(p0[0,1])]
 xx=[a for val in x0 for a in (s.re(val),s.im(val))];sub=dict(zip(coords,pcoords+xx))
 grad=s.Matrix([s.diff(vv,v).subs(sub) for v in coords]);check('stationary_'+name,zero(grad))
 hess=s.Matrix(20,20,lambda i,j:s.diff(vv,coords[i],coords[j]).subs(sub))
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
