from pathlib import Path
import sympy as s, json
e=s.symbols("epsilon",positive=True)
v=s.symbols("v11 v22 v33 v12 v13 v23",real=True)
V=s.Matrix([[v[0],v[3],v[4]],[v[3],v[1],v[5]],[v[4],v[5],v[2]]])
B=[s.Matrix([[0,1,0],[1,0,0],[0,0,0]])/s.sqrt(2),s.Matrix([[0,0,1],[0,0,0],[1,0,0]])/s.sqrt(2),s.Matrix([[0,0,0],[0,0,1],[0,1,0]])/s.sqrt(2),s.diag(1,-1,0)/s.sqrt(2),s.diag(1,1,-2)/s.sqrt(6)]
sigma=-V/2+s.trace(V)*s.eye(3)/6
sig=s.Matrix([s.trace(b*sigma) for b in B])
Yn=sig/s.sqrt(sig.dot(sig))
back=-2*e*B[4]
values={v[0]:back[0,0],v[1]:back[1,1],v[2]:back[2,2],v[3]:0,v[4]:0,v[5]:0}
# Wdot=-e_1 and E_q=-Wdot_A dY_A/dqdot.
Eq=[s.simplify(s.diff(Yn[0],vi).subs(values)) for vi in v]
T=s.Matrix([[-2*Eq[0],-Eq[3],-Eq[4]],[-Eq[3],-2*Eq[1],-Eq[5]],[-Eq[4],-Eq[5],-2*Eq[2]]])
res=s.simplify(T-B[0]/e)
print("V1 symbolic differentiated stress =",T)
print("V1 residual =",res,"PASS =",res==s.zeros(3))
l=s.symbols("lambda",real=True)
Ge=s.Matrix([[1+l,-s.sqrt(3)*l],[-s.sqrt(3)*l,1+3*l]])
# For lambda < -1/4, the Euclidean trace eigenvalue 1+4lambda is negative.
Pd=s.Matrix([[1,s.sqrt(3)],[s.sqrt(3),3]])/4
Q=s.eye(2)-(2+4*l)*Pd
R=Ge.inv()*Q
trres=s.simplify(s.trace(R)+6*l*(1+2*l)/(1+4*l))
detres=s.simplify(R.det()+1)
print("V2 trace residual =",trres,"determinant residual =",detres,"PASS =",trres==detres==0)
Path("../results/quanta_shear_variation_check_numbers.json").write_text(json.dumps(dict(V1=bool(res==s.zeros(3)),V2=bool(trres==detres==0),stress=str(T),trace=str(s.factor(s.trace(R))),determinant=str(s.factor(R.det()))),indent=2))
assert res==s.zeros(3) and trres==detres==0

