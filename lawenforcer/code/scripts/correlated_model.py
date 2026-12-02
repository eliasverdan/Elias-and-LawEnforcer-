"""Correlated real-algebra fluctuations of the precise quaternionic/Segre seed."""
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent/'_deps'))
import sympy as s
from dynamics_model_III import DE,T,C0,kron,dagger,E,norm2,inner,vec
O=Path('../results')
QB=[s.eye(2),s.diag(s.I,-s.I),s.Matrix([[0,1],[-1,0]]),s.Matrix([[0,s.I],[s.I,0]])]
def EX(i,a):return s.SparseMatrix(4,2,{(i,a):1})
XB=[phase*EX(i,a) for i in range(4) for a in range(2) for phase in (1,s.I)]

def quat(u):return sum((v*b for v,b in zip(u,QB)),s.zeros(2))
def composite(X):return s.SparseMatrix(8,8,lambda i,j:X[j//2,i%2]*X[i//2,j%2])
def realign(H):return s.SparseMatrix(8,8,lambda i,j:H[2*(j//2)+i%2,2*(i//2)+j%2])
def dcomposite(X,Y):return s.SparseMatrix(8,8,lambda i,j:Y[j//2,i%2]*X[i//2,j%2]+X[j//2,i%2]*Y[i//2,j%2])
def alg(m=None,l=None,r=None):
 m=s.zeros(4) if m is None else m;l=s.zeros(2) if l is None else l;r=s.zeros(2) if r is None else r
 return s.SparseMatrix(s.diag(kron(s.eye(4),s.diag(l,r)),kron(m,s.eye(4))))
def hat(a):return C0*a.conjugate()*C0
def comm(a,b):return a*b-b*a
def clean(A):return A.applyfunc(s.expand)
def zero(A):return all(s.expand(v)==0 for v in A)
EC,EL,ER=alg(m=s.eye(4)),alg(l=s.eye(2)),alg(r=s.eye(2))
X0=EX(3,0);D0=DE(s.eye(2),composite(X0))

def perturbation(phi,X):
 """Constructive section of Pert(A)->H x C^(4x2); all coefficients real-algebra."""
 terms=[(e,e) for e in (EC,EL,ER)]
 a,b=alg(l=phi),ER;terms.extend([(a,b),(dagger(b),dagger(a))])
 for j,q in enumerate((QB[0],-QB[2])):
  n=s.zeros(4)
  for i in range(4):n[3,i]=X[i,j]
  a,b=alg(r=q),alg(m=n);terms.extend([(a,b),(dagger(b),dagger(a))])
 return terms

def apply(terms,D):
 first=clean(sum((a*D*b for a,b in terms),s.zeros(32)))
 return clean(sum((hat(a)*first*hat(b) for a,b in terms),s.zeros(32)))

def three_terms(terms,D):
 A=clean(sum((a*comm(D,b) for a,b in terms),s.zeros(32)))
 B=clean(sum((hat(a)*comm(A,hat(b)) for a,b in terms),s.zeros(32)))
 return clean(D+A+hat(A)+B)

def algebra_coordinates(A):
 m=A[16:20,16:20] # replaced below: anti block is m tensor I4
 m=s.Matrix(4,4,lambda i,j:A[16+4*i,16+4*j])
 q=A[:4,:4];out=[v for z in m for v in (s.re(z),s.im(z))]
 for k in (0,2):
  out += [s.re(q[k,k]),s.im(q[k,k]),s.re(q[k,k+1]),s.im(q[k,k+1])]
 return s.Matrix(out)

AR=[alg(m=phase*E(4,i,j)) for i in range(4) for j in range(4) for phase in (1,s.I)]
AR += [alg(l=q) for q in QB]+[alg(r=q) for q in QB]
STAR=s.Matrix.hstack(*[algebra_coordinates(dagger(a)) for a in AR])

def tensor_checks(terms):
 W=sum((algebra_coordinates(a)*algebra_coordinates(b).T for a,b in terms),s.zeros(40))
 normalization=clean(sum((a*b for a,b in terms),s.zeros(32))-s.eye(32))
 return zero(normalization),zero(W-STAR*W.T*STAR.T)

def extract(D):return D[:2,2:4],T.T*D[:16,16:]*T
def jsonable(data):
 if isinstance(data,dict):return {str(k):jsonable(v) for k,v in data.items()}
 if isinstance(data,(list,tuple)):return [jsonable(v) for v in data]
 return data
def save(name,data):O.joinpath(name).write_text(json.dumps(jsonable(data),indent=2,default=str),encoding='utf-8')
