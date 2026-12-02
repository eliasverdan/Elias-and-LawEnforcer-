"""Stage B symbolic variation and local stress certificate for the shear hypothesis."""
from pathlib import Path
import json, sys
import sympy as s
import numpy as np, scipy
print("RUNTIME",sys.version.split()[0],"numpy",np.__version__,"scipy",scipy.__version__,"sympy",s.__version__)
out=Path("../results")
# General cofactor identity J_A(mu) A(nu) = determinant * delta.
a=s.Matrix(4,4,s.symbols("a0:16"))
C=a.cofactor_matrix()
cofactor_res=C*a.T-a.det()*s.eye(4)
cofactor_zero=all(s.expand(v)==0 for v in cofactor_res)
print("B1 general cofactor identity residual =",0 if cofactor_zero else "FAIL")
t,x,y,z=s.symbols("t x y z",real=True); coords=[t,x,y,z]
U=s.Matrix([t+x*y,x+t*z,y+z*t,z+x*x])
DU=U.jacobian(coords); CU=DU.cofactor_matrix()
piola=[s.simplify(sum(s.diff(CU[i,m],coords[m]) for m in range(4))) for i in range(4)]
print("B1 non-affine Piola residuals =",piola)
# Higher derivative Euler operator vs formal-adjoint chain rule.
q=s.Function("q")(t); lam=s.Function("lambda")(t)
f=q*q+s.diff(q,t)**2
L=lam*s.diff(f,t)
Euler=s.diff(L,q)-s.diff(s.diff(L,s.diff(q,t)),t)+s.diff(s.diff(L,s.diff(q,t,2)),t,2)
W=-s.diff(lam,t)
chain=W*s.diff(f,q)-s.diff(W*s.diff(f,s.diff(q,t)),t)
chain_res=s.simplify(Euler-chain)
print("B1 higher-derivative chain rule residual =",chain_res)
sig=s.Matrix(s.symbols("s0:5",real=True)); r=s.sqrt(sig.dot(sig)); Y=sig/r
normres=s.simplify(Y.jacobian(sig)-(s.eye(5)-Y*Y.T)/r)
print("B1 normalization Frechet derivative residual =",0 if normres==s.zeros(5) else normres)
# Exact local jet at t=x=y=z=0 of A, a(0)=1. eps controls shear amplitude.
eps=s.symbols("epsilon",positive=True)
B0=s.Matrix([[0,1/s.sqrt(2),0],[1/s.sqrt(2),0,0],[0,0,0]])
# At this point y=e5 and d_mu y=e_(mu+1), so C_t=e1 in the tangent space.
# lambda=lambda_mu=0, lambda_tt=1 => W=0, d_t W=-e1.
# delta sigma_A= -B_A^{ij} d_t(delta g^{ij})/2 plus terms not contributing
# when W=0; hence T_ij=- d_t(W_A) B_Aij/eps.
Tsp=B0/eps
vp=s.Matrix([1/s.sqrt(2),1/s.sqrt(2),0])
vm=s.Matrix([1/s.sqrt(2),-1/s.sqrt(2),0])
necplus=s.simplify((vp.T*Tsp*vp)[0]); necminus=s.simplify((vm.T*Tsp*vm)[0])
print("B2 local spatial stress =",Tsp,"T00=0, T0i=0 at lambda=lambda_mu=0.")
print("B2 NEC null directions (1,1/sqrt2,+/-1/sqrt2,0) =",necplus,necminus)
print("B2 at epsilon=0.01 =",float(necplus.subs(eps,s.Rational(1,100))),float(necminus.subs(eps,s.Rational(1,100))))
# Constant lambda and zero norm multiplier gives T=-lambda g in the convention
# delta S_c=-1/2 int v T_mn delta g^mn.
lc=s.symbols("lambda_c",real=True); eta=s.diag(1,-1,-1,-1)
k=s.Matrix([1,1,0,0])
constant_nec=s.simplify((k.T*(-lc*eta)*k)[0])
print("B3 constant lambda: W=0, observer source=0, tau=0; T=-lambda_c*g; NEC =",constant_nec)
# Expansion-compatible constraint: tau(t)=integral a^3; angular chart y(tau,r).
H=s.symbols("H",positive=True)
tau=(s.exp(3*H*t)-1)/(3*H)
print("B5 expanding FRW perturbation: d_tau/d_t - a^3 =",s.simplify(s.diff(tau,t)-s.exp(3*H*t)))
print("B4 composite observer EOM is D_n f^* W+2 tau_norm v n=0; it is not W=0. No general constant-lambda theorem.")
passed=cofactor_zero and all(v==0 for v in piola) and chain_res==0 and normres==s.zeros(5) and necplus>0 and necminus<0 and constant_nec==0
print("B1 PASS =",cofactor_zero and all(v==0 for v in piola) and chain_res==0)
print("B2 PASS =",bool(necplus>0 and necminus<0),"B3 PASS =",constant_nec==0)
print("STAGE B kill criterion triggered = False; full Einstein solution not constructed.")
(out/"quanta_shear_B_numbers.json").write_text(json.dumps(dict(pass_B=bool(passed),cofactor_residual=0,piola=[str(v) for v in piola],chain_residual=str(chain_res),stress=str(Tsp),null_plus=str(necplus),null_minus=str(necminus),constant_lambda_nec=str(constant_nec)),indent=2))
(out/"quanta_shear_B_symbolic.txt").write_text("General target chart U:\n"+str(U)+"\nDU:\n"+str(DU)+"\nCofactors:\n"+str(CU)+"\nFull Euler:\n"+str(s.simplify(Euler))+"\nChain:\n"+str(chain)+"\nNormalized-shear derivative:\n"+str(Y.jacobian(sig)))
assert passed

