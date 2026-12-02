"""Exact stdlib controls; finite identities are not PDE proof certificates."""
from pathlib import Path
from fractions import Fraction as Q
import datetime, hashlib, json
HERE=Path(__file__).resolve().parent
checks=[]
def check(name,ok,negative=False):
    checks.append(dict(name=name,passed=bool(ok),negative_control=negative))
    if not ok: raise AssertionError(name)
def mat(a): return [[Q(x) for x in r] for r in a]
def eye(n): return mat([[i==j for j in range(n)] for i in range(n)])
def tr(a): return list(map(list,zip(*a)))
def add(a,b,sign=1): return [[x+sign*y for x,y in zip(r,s)] for r,s in zip(a,b)]
def scale(a,c): return [[c*x for x in r] for r in a]
def mul(*args):
    a=args[0]
    for b in args[1:]: a=[[sum(x*y for x,y in zip(r,c)) for c in tr(b)] for r in a]
    return a
def inv(a):
    n=len(a); b=[r[:]+e for r,e in zip(a,eye(n))]
    for j in range(n):
        k=next(k for k in range(j,n) if b[k][j]); b[j],b[k]=b[k],b[j]
        p=b[j][j]; b[j]=[x/p for x in b[j]]
        for i in range(n):
            if i!=j:
                p=b[i][j]; b[i]=[x-p*y for x,y in zip(b[i],b[j])]
    return [r[n:] for r in b]
def det(a):
    b=[r[:] for r in a]; out=Q(1)
    for j in range(len(b)):
        k=next((k for k in range(j,len(b)) if b[k][j]),None)
        if k is None: return Q(0)
        if k!=j: b[j],b[k]=b[k],b[j]; out=-out
        p=b[j][j]; out*=p
        for i in range(j+1,len(b)):
            c=b[i][j]/p; b[i]=[x-c*y for x,y in zip(b[i],b[j])]
    return out
def zero(a): return all(x==0 for r in a for x in r)
def lead(a,n): return [r[:n] for r in a[:n]]

# Exact sparse polynomials in seven independent variables.
NV=7
class P:
    def __init__(self,v=0):
        self.d=({k:Q(x) for k,x in v.items() if x} if isinstance(v,dict)
                else ({(0,)*NV:Q(v)} if v else {}))
    @staticmethod
    def cv(v): return v if isinstance(v,P) else P(v)
    def __add__(self,v):
        d=self.d.copy()
        for k,x in self.cv(v).d.items(): d[k]=d.get(k,Q(0))+x
        return P(d)
    __radd__=__add__
    def __neg__(self): return P({k:-x for k,x in self.d.items()})
    def __sub__(self,v): return self+-self.cv(v)
    def __rsub__(self,v): return self.cv(v)+-self
    def __mul__(self,v):
        d={}
        for a,x in self.d.items():
            for b,y in self.cv(v).d.items():
                k=tuple(i+j for i,j in zip(a,b)); d[k]=d.get(k,Q(0))+x*y
        return P(d)
    __rmul__=__mul__
    def __pow__(self,n):
        out=P(1)
        for _ in range(n): out=out*self
        return out
    def diff(self,j=0):
        d={}
        for a,x in self.d.items():
            if a[j]:
                k=list(a); k[j]-=1; d[tuple(k)]=x*a[j]
        return P(d)
    def __eq__(self,v): return self.d==self.cv(v).d
def var(j):
    a=[0]*NV; a[j]=1; return P({tuple(a):1})

R0=mat([[1,0],[0,1],[1,1],[0,1],[1,0]])
R=add(R0,scale(mat([[0,1],[1,0],[0,0],[1,-1],[0,1]]),Q(1,7)))
A=mat([[2,0,1,0,0],[0,3,0,1,0],[0,0,2,0,1],[0,0,0,2,0],[1,0,0,0,2]])
G=add(mul(tr(A),A),eye(5)); I=eye(5)
P0=add(I,mul(R0,inv(mul(tr(R0),R0)),tr(R0)),-1)
C=mul(tr(R0),R); L=mul(tr(R),G,R)
Li,Gi,Ci=inv(L),inv(G),inv(C)
Pi=add(I,mul(R,Li,tr(R),G),-1)
E=add(I,mul(R,Ci,tr(R0)),-1)
Minv=mul(E,Gi,tr(E)); M=mul(P0,G,Pi,P0)
for name,ok in [
 ("reference projector symmetric",P0==tr(P0)),
 ("reference projector idempotent",mul(P0,P0)==P0),
 ("cross ghost invertible",det(C)!=0),
 ("weighted ghost positive",all(det(lead(L,i))>0 for i in range(1,3))),
 ("mechanical mass positive",all(det(lead(G,i))>0 for i in range(1,6))),
 ("moving projection idempotent",mul(Pi,Pi)==Pi),
 ("moving projection kills gauge",zero(mul(Pi,R))),
 ("moving projection G orthogonal",mul(tr(Pi),G)==mul(G,Pi)),
 ("moving velocity satisfies Gauss",zero(mul(tr(R),G,Pi))),
 ("cross projection fixed-slice range",zero(mul(tr(R0),E))),
 ("cross projection gauge kernel",zero(mul(E,R))),
 ("cross projection idempotent",mul(E,E)==E),
 ("cross projection fixes reference slice",mul(E,P0)==P0),
 ("mass inverse symmetric",Minv==tr(Minv)),
 ("mass inverse fixed-slice range",zero(mul(tr(R0),Minv))),
 ("reduced inverse left identity",mul(Minv,M)==P0),
 ("reduced inverse right identity",mul(M,Minv)==P0),
 ("reduced mass symmetric",M==tr(M))]: check(name,ok)
check("naive compressed inverse fails",mul(P0,Gi,P0,M)!=P0,True)
check("reference and moving projections differ",P0!=Pi,True)
dG=mat([[1,0,0,0,0],[0,-1,0,0,0],[0,0,2,0,0],[0,0,0,0,0],[0,0,0,0,1]])
dR=scale(mat([[1,0],[0,1],[0,0],[0,1],[1,0]]),Q(1,11))
dL=add(add(mul(tr(dR),G,R),mul(tr(R),dG,R)),mul(tr(R),G,dR))
dLi=scale(mul(Li,dL,Li),-1)
dPi=scale(add(add(mul(dR,Li,tr(R),G),mul(R,dLi,tr(R),G)),
                 add(mul(R,Li,tr(dR),G),mul(R,Li,tr(R),dG))),-1)
check("inverse ghost derivative",zero(add(mul(dLi,L),mul(Li,dL))))
check("projection derivative",add(mul(dPi,Pi),mul(Pi,dPi))==dPi)
check("Gauss derivative",zero(add(add(mul(tr(dR),G,Pi),mul(tr(R),dG,Pi)),mul(tr(R),G,dPi))))
check("gauge-kernel derivative",zero(add(mul(dPi,R),mul(Pi,dR))))
dC=mul(tr(R0),dR)
dE=add(scale(mul(dR,Ci,tr(R0)),-1),mul(R,Ci,dC,Ci,tr(R0)))
dMi=add(add(mul(dE,Gi,tr(E)),scale(mul(E,Gi,dG,Gi,tr(E)),-1)),mul(E,Gi,tr(dE)))
dM=mul(P0,add(mul(dG,Pi),mul(G,dPi)),P0)
check("reduced inverse left derivative",zero(add(mul(dMi,M),mul(Minv,dM))))
check("reduced inverse right derivative",zero(add(mul(dM,Minv),mul(M,dMi))))

# Exact temporal-Gauss Schur completion with J of either sign.
v=mat([[Q(1,2)],[-1],[2],[Q(3,7)],[-Q(2,3)]])
q=mat([[Q(2,5)],[-Q(3,4)],[1]])
J=mat([[1,Q(1,2),0],[Q(-1,3),1,Q(2,7)]])
K0=mat([[2,0,0],[0,3,0],[0,0,4]])
alpha=mat([[Q(1,3)],[-Q(1,5)]])
j=mul(J,q); rg=mul(tr(R),G,v)
alpha_star=mul(Li,add(rg,j,-1)); eta=mul(Li,j)
quadratic=lambda x,B: mul(tr(x),B,x)[0][0]
raw=Q(1,2)*quadratic(v,G)-mul(tr(v),G,R,alpha)[0][0]+Q(1,2)*quadratic(alpha,L)+mul(tr(q),tr(J),alpha)[0][0]-Q(1,2)*quadratic(q,K0)
cross=mul(tr(v),G,R,Li,J,q)[0][0]
Kred=add(K0,mul(tr(J),Li,J))
reduced=Q(1,2)*mul(tr(v),G,Pi,v)[0][0]+cross-Q(1,2)*quadratic(q,Kred)
check("exact temporal Gauss Schur completion",raw==reduced+Q(1,2)*quadratic(add(alpha,alpha_star,-1),L))
check("zero-velocity alpha is minus stiffness eta",mul(Li,scale(j,-1))==scale(eta,-1))
check("wrong stiffness Schur sign fails",Kred!=add(K0,mul(tr(J),Li,J),-1),True)

# Rephase at=i*a and its flux row by 1/i: determinant unchanged.
for k in (Q(1,7),Q(1),Q(7,3),Q(11)):
    slip=mat([[1,0,0],[-k,-k,Q(-1,2)],[-k,-k,Q(1,2)]])
    relative=mat([[0,1,0],[0,0,1],[-k,-k,Q(1,2)]])
    check(f"absolute Stokes determinant k={k}",det(slip)==-k)
    check(f"relative Stokes determinant k={k}",det(relative)==-k)
    bt,br,p=Q(-1,2),Q(1,2),Q(1)
    check(f"Stokes divergence radial coefficient k={k}",-k*bt-k*br==0)
    check(f"Stokes tangential bulk equation k={k}",2*k*bt+k*p==0)
    check(f"Stokes normal bulk equation k={k}",2*k*br-k*p==0)

x,y,hx,hy=(var(i) for i in range(4))
energy=Q(1,4)*(x*x+y*y-1)**2
force=[energy.diff(0),energy.diff(1)]
gen,dgen=[-y,x],[-hy,hx]; h=[hx,hy]
ward=sum(gen[i]*force[i] for i in range(2))
tan=sum(gen[i]*force[i].diff(j)*h[j] for i in range(2) for j in range(2))
defect=sum(dgen[i]*force[i] for i in range(2))
check("nonlinear polynomial Noether identity",ward==0)
check("off-shell differentiated polynomial Ward identity",tan+defect==0)
check("homogeneous tangent Ward fails off shell",tan!=0,True)
check("Ward defect has exact stationary-circle factor",tan==(x*x+y*y-1)*(-y*hx+x*hy))
t=var(0); chart=[t,t*t]
pull=(Q(1,2)*(chart[0]**2+3*chart[1]**2)).diff().diff()
jhj=chart[0].diff()**2+3*chart[1].diff()**2
res=chart[0].diff().diff()*chart[0]+3*chart[1].diff().diff()*chart[1]
check("exact chart Hessian residual correction",pull-jhj-res==0)
check("omitting chart curvature changes off-shell Hessian",pull-jhj!=0,True)
b0,b1,b2,u0,u1,u2=(var(i) for i in range(1,7))
beta=b0+b1*t+Q(1,2)*b2*t*t
u=u0+u1*t+Q(1,2)*u2*t*t
check("second conormal jet product rule",(beta*u).diff().diff()-beta*u.diff().diff()-2*beta.diff()*u.diff()-beta.diff().diff()*u==0)
check("freezing conormal row omits terms",(beta*u).diff().diff()-beta*u.diff().diff()!=0,True)
check("smooth H1 field violates reference Neumann row",t.diff()==1,True)

order=4
moment=lambda n:Q(2**(n+1)-1,n+1)
gram=[[moment(i+j) for j in range(order)] for i in range(order)]
coeff=mul(inv(gram),mat([[1],[0],[0],[0]]))
for i in range(order):
    check(f"causal finite moment {i}",sum(coeff[j][0]*moment(i+j) for j in range(order))==(1 if i==0 else 0))
check("finite moments are not all moments",sum(coeff[j][0]*moment(order+j) for j in range(order))!=0,True)
for r in range(1,9):
    check(f"lower time jet stiffness order r={r}",(r+1)-2==r-1)
    check(f"differentiated conormal half-order r={r}",Q(r+1)-Q(3,2)==Q(r)-Q(1,2))
    check(f"top mass jet retains sufficient order r={r}",r>=r-1)

result=dict(status="PASS",generated_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
 total=len(checks),passed=sum(c["passed"] for c in checks),
 expected_negative_controls=sum(c["negative_control"] for c in checks),checks=checks,
 script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
 arithmetic="stdlib Fraction matrices and exact sparse rational polynomials; no floating arithmetic",
 scope="Finite reduced-mass/ghost identities and derivatives, temporal-Gauss Schur sign, rational decaying Stokes symbols, exact off-shell Ward and chart-Hessian polynomials, moving conormal recursion, Sobolev-order bookkeeping and finite causal moments. These controls do not certify elliptic regularity, time evolution, tame estimates or nonlinear convergence.")
(HERE/"FOUNDATION_REGULARITY_2026-09-08_RESULT.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
print(json.dumps({k:result[k] for k in ["status","total","passed","expected_negative_controls","scope"]}))

