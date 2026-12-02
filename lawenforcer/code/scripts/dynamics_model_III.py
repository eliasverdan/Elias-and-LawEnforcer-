"""Canonical 80-real-field model, exact matrices, no historical module side effects."""
from core_model_II import s,np,json,pathlib,itertools,kron,unit,zero,sparse_record,dump
O=pathlib.Path('../results')
def E(n,i,j):return s.SparseMatrix(n,n,{(i,j):1})
def dagger(A):return A.conjugate().T
def norm2(A):return s.expand(s.trace(dagger(A)*A))
def inner(A,B):return s.expand(s.re(s.trace(dagger(A)*B)))
def symbasis(n):
 return [phase*(E(n,i,j)+(E(n,j,i) if i!=j else s.zeros(n))) for i in range(n) for j in range(i,n) for phase in (1,s.I)]
HB=[s.SparseMatrix(x) for x in symbasis(8)]
PB=[phase*E(2,i,j) for i in range(2) for j in range(2) for phase in (1,s.I)]
B=[(p,s.zeros(8)) for p in PB]+[(s.zeros(2),h) for h in HB]
def HS(H):return s.SparseMatrix(8,8,lambda i,j:(H[i,j]-H[2*(i//2)+(j%2),2*(j//2)+(i%2)])/2)
def partial_c(G):return s.SparseMatrix(2,2,lambda a,b:sum(G[2*i+a,2*i+b] for i in range(4)))
def partial_w(G):return s.SparseMatrix(4,4,lambda i,j:sum(G[2*i+a,2*j+a] for a in range(2)))
def invariants(phi,H):
 G=H*dagger(H);P=dagger(phi)*phi;t=s.trace(G);q=s.trace(G*G);R=partial_c(G)
 return P,G,t,q,R

def Vnew(phi,H,w=3,u=2,v=1,lam=1,kappa=1,eta=1,rho=1,ld=1):
 P,G,t,q,R=invariants(phi,H);a=v*v;b=s.Rational(u*u-v*v,w*w);d=u*v
 return s.expand(lam*(t-w*w)**2+kappa*(t*t-q)+eta*norm2(HS(H))+rho*norm2(P-a*s.eye(2)-b*R)+ld*s.expand_complex(abs(phi.det()-d)**2))

def sun(n):
 return [E(n,i,j)-E(n,j,i) for i in range(n) for j in range(i+1,n)]+[s.I*(E(n,i,j)+E(n,j,i)) for i in range(n) for j in range(i+1,n)]+[s.I*(E(n,i,i)-E(n,i+1,i+1)) for i in range(n-1)]
GG=[(a,s.zeros(2),s.zeros(2)) for a in sun(4)]+[(s.zeros(4),a,s.zeros(2)) for a in sun(2)]+[(s.zeros(4),s.zeros(2),a) for a in sun(2)]
def variation(phi,H,g):
 c,l,r=g;A=kron(c,s.eye(2))+kron(s.eye(4),r)
 return l*phi-phi*r,A*H+H*A.T

def coord(phi,H):
 return s.Matrix([a for p in [(s.re(phi[i,j]),s.im(phi[i,j])) for i in range(2) for j in range(2)] for a in p]+[a for p in [(s.re(H[i,j]),s.im(H[i,j])) for i in range(8) for j in range(i,8)] for a in p])
def vec(A):return s.Matrix([v for z in A for v in (s.re(z),s.im(z))])
def gram(mats):return s.Matrix([[inner(a,b) for b in mats] for a in mats])
T=s.SparseMatrix(16,8,{(4*i+2+a,2*i+a):1 for i in range(4) for a in range(2)})
weakchi=s.diag(1,1,-1,-1);W=kron(s.eye(4),weakchi)
C0=s.SparseMatrix(s.BlockMatrix([[s.zeros(16),s.eye(16)],[s.eye(16),s.zeros(16)]]).as_explicit())
CH=s.diag(W,-W);CMIN=s.diag(W,W)
def DE(phi,H):
 h=s.SparseMatrix(s.BlockMatrix([[s.zeros(2),phi],[dagger(phi),s.zeros(2)]]).as_explicit());A=kron(s.eye(4),h);M=T*H*T.T
 return s.SparseMatrix(s.BlockMatrix([[A,M],[dagger(M),A.conjugate()]]).as_explicit())
def finitegen(g):
 c,l,r=g;p=kron(c,s.eye(4))+kron(s.eye(4),s.diag(l,r));return s.SparseMatrix(s.diag(p,p.conjugate()))

def save_matrix(name,M):dump(name,sparse_record(s.SparseMatrix(M)))
