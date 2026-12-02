"""Independent exact canonical-frame contraction of the selector Hessian."""
from pathlib import Path
import json
import sympy as s
HERE=Path(__file__).resolve().parent
t=s.symbols('theta',real=True)
def M(i,j):
    a=s.zeros(5);a[i,j]=1;a[j,i]=-1;return a
rt=s.sqrt(2)
E=[(M(1,2)+M(0,3))/rt,(-M(0,2)+M(1,3))/rt,(M(0,1)+M(2,3))/rt,
   (M(1,2)-M(0,3))/rt,(-M(0,2)-M(1,3))/rt,(M(0,1)-M(2,3))/rt,
   M(0,4),M(1,4),M(2,4),M(3,4)]
Q=M(0,1)
ad=s.Matrix(10,10,lambda i,j:-s.trace(E[i]*(Q*E[j]-E[j]*Q))/2)
P=(s.eye(10)+s.I*ad)/2
V=rt*P[:,[0,3,6]]
U=s.eye(5);U[3,3]=U[4,4]=s.cos(t);U[3,4]=s.sin(t);U[4,3]=-s.sin(t)
RU=s.Matrix(10,10,lambda i,j:s.simplify(-s.trace(E[i]*U*E[j]*U.T)/2))
F=s.simplify(V.H*RU*V[:,:2]);n=s.simplify(V.H*RU*V[:,2])
u=s.Matrix([1,0,0]);erow=-n.H/(n.H*u)[0]
S=F.H.col_join(u.T)
A0=s.simplify(S.inv()*(F.H*(u*erow+s.eye(3))).col_join(-erow))
A1=s.simplify(S.inv()*(-F.H).col_join(s.zeros(1,3)))
B=-u*erow
e5=s.eye(5)[:,4]
# Each physical unit generator is E/sqrt(2), so the Hessian is half auxiliary.
K=s.Matrix(10,10,lambda i,j:(e5.T*U.T*E[i]*E[j]*e5)[0]/2)
Kp=s.simplify(V.H*K*V)
tri=A0/2+(A1+s.eye(3))/6+(B-s.eye(3))/3
trace=s.trigsimp(s.simplify(2*s.re(s.trace(tri*Kp.H))))
def zero(a):
    return all(s.trigsimp(s.simplify(x))==0 for x in a) if isinstance(a,s.MatrixBase) else s.trigsimp(s.simplify(a))==0
checks={
    'physical_E_over_sqrt2_Gram_identity':zero(s.Matrix(10,10,lambda i,j:-s.trace(E[i]*E[j])/2)-s.eye(10)),
    'geometric_M45_physical_norm_two':zero(-s.trace(M(3,4)**2)-2),
    'positive_charge_frame_orthonormal':zero(V.H*V-s.eye(3)),
    'positive_charge_eigenframe':zero(s.I*ad*V-V),
    'far_frame_completeness':zero(F*F.H+n*n.H-s.eye(3)),
    'exact_canonical_trace':zero(trace+2*s.cos(t)/s.sin(t)**2),
    'selector_coefficient':zero(s.sin(t)*trace/(24*s.pi**2)+s.cot(t)/(12*s.pi**2)),
}
out={'status':'PASS' if all(checks.values()) else 'FAIL','control_count':len(checks),
     'checks':{k:bool(v) for k,v in checks.items()},'exact_trace':str(trace),
     'method':'Exact SymPy matrices from explicit Mij and canonical -Tr5; no author Green or Hessian matrix imported.'}
(HERE/'SCALAR_PHOTON_COMPLETION_2026-09-08_REVIEW_RESULT.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps(out,indent=2));assert all(checks.values())
