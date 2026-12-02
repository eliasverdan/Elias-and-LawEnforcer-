"""Independent exact review: generic gauge singular pair and scalar divergence."""
from pathlib import Path
import json
import sympy as sp
p,s=sp.symbols('p s',positive=True,real=True)
R=sp.Matrix([p,s]);ell=p*p+s*s;E=ell*sp.eye(2)-R*R.T
Q=sp.zeros(6);Q[1:3,0:1]=R;Q[3:5,1:3]=E;Q[5:6,3:5]=-R.T
J=sp.zeros(6);J[0,5]=1;J[5,0]=-1;J[1:3,3:5]=-sp.eye(2);J[3:5,1:3]=sp.eye(2)
Omega=-J;parity=sp.diag(-1,1,1,-1,-1,1)
H=Q*Q.T+Q.T*Q
zero=lambda a:all(sp.factor(x)==0 for x in a)
checks={
 'exact_actual_singular_pair_Noether':zero(E*R),
 'exact_BV_nilpotence':zero(Q*Q),
 'exact_odd_pairing_cyclicity':zero(Q.T*Omega+parity*Omega*Q),
 'exact_paired_heat_generator':zero(H*J-J*H.T)}
P=sp.simplify(Q.T*H.inv()*J)
v=sp.Matrix([-s,p])
checks['exact_positive_physical_covariance']=sp.factor((v.T*P[1:3,1:3]*v)[0]/ell-1/ell)==0
bits=[1,0,0,1,1,0]
checks['exact_graded_symmetry']=all(sp.factor(P[i,j]-(-1)**(bits[i]*bits[j])*P[j,i])==0 for i in range(6) for j in range(6))
r=sp.symbols('r',positive=True)
radial=sp.diff(r**12,r,2);transverse=sp.diff(r**12,r)/r
checks['independent_312_field_degree20']=sp.expand((radial**2+311*transverse**2)/4)==15552*r**20
checks['log_heat_prefactor']=sp.Rational(15552,64)==243
assert all(checks.values())
out={'status':'PASS','checks':checks,'count':len(checks),
 'scope':'Independent exact algebra for one generic singular pair and highest-degree scalar Hessian. Continuum domains and quantum limits reviewed in prose.'}
Path(__file__).with_name('INTERACTING_REGULATOR_CONSTRUCTION_2026-09-08_REVIEW_RESULT.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
