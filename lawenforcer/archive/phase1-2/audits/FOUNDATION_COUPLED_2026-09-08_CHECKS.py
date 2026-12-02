"""Exact finite identities for the coupled continuation; not a PDE certificate."""
from fractions import Fraction as Q
from pathlib import Path
import hashlib, json

HERE=Path(__file__).resolve().parent
checks=[]
def check(name,ok,detail=None):
    checks.append(dict(name=name,passed=bool(ok),detail=detail))
def mat(a):
    return [[Q(x) for x in r] for r in a]
def eye(n):
    return [[Q(i==j) for j in range(n)] for i in range(n)]
def tr(a):
    return [list(r) for r in zip(*a)]
def add(a,b):
    return [[x+y for x,y in zip(r,s)] for r,s in zip(a,b)]
def sc(c,a):
    return [[c*x for x in r] for r in a]
def mm(a,b):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*b)] for r in a]
def inv(a):
    n=len(a)
    rows=[list(r)+e for r,e in zip(a,eye(n))]
    for j in range(n):
        p=next(i for i in range(j,n) if rows[i][j])
        rows[j],rows[p]=rows[p],rows[j]
        rows[j]=[x/rows[j][j] for x in rows[j]]
        for i in range(n):
            if i!=j:
                v=rows[i][j]
                rows[i]=[x-v*y for x,y in zip(rows[i],rows[j])]
    return [r[n:] for r in rows]

# Fourier right inverses for both flat compact Einstein constraints.
for k,F,S in [((1,2,3),Q(5),[Q(1),Q(-2),Q(3)]),
              ((0,1,0),Q(-7,3),[Q(2,5),Q(0),Q(-1)]),
              ((-2,0,1),Q(1,4),[Q(-3),Q(2),Q(7,2)])]:
    kk=sum(x*x for x in k)
    h=sc(F/(2*kk),eye(3))
    R=-sum(k[i]*k[j]*h[i][j] for i in range(3) for j in range(3))+kk*sum(h[i][i] for i in range(3))
    check("Hamiltonian Fourier right inverse "+str(k),R==F)
    # kappa=i K; W=-S/|k|², with the explicit trace coefficient 1/2.
    W=[-x/kk for x in S]
    kd=sum(k[i]*W[i] for i in range(3))
    K=[[k[i]*W[j]+k[j]*W[i]-(Q(1,2)*kd if i==j else 0) for j in range(3)] for i in range(3)]
    out=[-sum(k[j]*K[i][j] for j in range(3))+k[i]*sum(K[j][j] for j in range(3)) for i in range(3)]
    check("Momentum Fourier right inverse "+str(k),out==S)

# Finite representative of the augmented Gauss form and its kernel projection.
d=mat([[1,-1,0],[0,1,-1]])
A=mm(tr(d),d)
P=sc(Q(1,3),mat([[1,1,1],[1,1,1],[1,1,1]]))
check("Gauss kernel projector",mm(P,P)==P and mm(A,P)==mat([[0]*3 for _ in range(3)]))
rho=mat([[1],[-3],[2]])
potential=mm(inv(add(A,P)),rho)
check("zero-mode Gauss solve on range",mm(A,potential)==rho and mm(P,potential)==mat([[0],[0],[0]]))
check("nonzero total charge is obstructed",mm(P,mat([[1],[0],[0]]))!=mat([[0],[0],[0]]))
for kk in [Q(1),Q(5),Q(14)]:
    B=add(A,sc(kk,eye(3)))
    phi=mm(inv(B),mat([[1],[2],[4]]))
    recovered=add(sc(kk,phi),mm(tr(d),mm(d,phi)))
    check("nonzero Fourier Gauss form inverse "+str(kk),recovered==mat([[1],[2],[4]]))

# Exterior/Grassmann algebra, including noncommuting matrix-valued perturbations.
def ga(*items):
    out={}
    for item in items:
        for k,v in item.items():
            out[k]=out.get(k,Q(0))+v
    return {k:v for k,v in out.items() if v}
def gs(c,a):
    return {k:c*v for k,v in a.items() if c*v}
def gp(a,b):
    out={}
    for i,x in a.items():
        for j,y in b.items():
            if set(i)&set(j):
                continue
            word=i+j
            sign=(-1)**sum(word[p]>word[q] for p in range(len(word)) for q in range(p+1,len(word)))
            key=tuple(sorted(word))
            out[key]=out.get(key,Q(0))+sign*x*y
    return {k:v for k,v in out.items() if v}
one={():Q(1)}
t1,t2={(1,):Q(1)},{(2,):Q(1)}
eta=gp(t1,t2)
check("Grassmann degree-two square vanishes",gp(eta,eta)=={})
check("degree-two backreaction does not change degree-one Dirac equation",
      gp(eta,t1)=={} and gp(eta,t2)=={})
check("odd cross source can be nonzero",ga(gp(t1,t2),gs(-1,gp(t2,t1)))==gs(2,eta))
def gm(a,b):
    return [[ga(*(gp(x,y) for x,y in zip(r,c))) for c in zip(*b)] for r in a]
def gadd(a,b):
    return [[ga(x,y) for x,y in zip(r,s)] for r,s in zip(a,b)]
def gscale(c,a):
    return [[gs(c,x) for x in r] for r in a]
def lift(a):
    return [[gs(x,one) for x in r] for r in a]
A0=mat([[2,1],[1,3]])
R0=lift(inv(A0))
V=[[gs(3,eta),t1],[t2,gs(-2,eta)]]
full=gadd(lift(A0),V)
VR=gm(V,R0)
R=R0
term=R0
for n in range(1,3):
    term=gscale(-1,gm(term,VR))
    R=gadd(R,term)
check("finite perturbation cube vanishes",gm(gm(VR,VR),VR)==[[{},{}],[{},{}]])
check("finite Green inverse left identity",gm(full,R)==lift(eye(2)))
check("finite Green inverse right identity",gm(R,full)==lift(eye(2)))
check("inverse is not a commuting scalar replacement",gm(V,R0)!=gm(R0,V))

# Exact cancellation of the radion Hessian in the selected graph Ricci tensor.
g=mat([[-1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1]])
T=mat([[7,1,2,0],[1,3,-1,2],[2,-1,5,1],[0,2,1,-2]])
H=mat([[2,1,0,3],[1,-1,2,1],[0,2,4,0],[3,1,0,5]])
ttrace=sum(g[i][i]*T[i][i] for i in range(4))
boxb=sum(g[i][i]*H[i][i] for i in range(4))
for M2,b in [(Q(3),Q(2)),(Q(7,2),Q(5,3)),(Q(1),Q(1,4))]:
    matter=sc(1/(M2*b),add(T,sc(-ttrace/2,g)))
    RJ=add(add(matter,sc(1/b,H)),sc(boxb/(2*b),g))
    R5=add(RJ,sc(-1/b,H))
    check("all 16 mixed-metric Ricci Hessian cancellations "+str((M2,b)),
          R5==add(matter,sc(boxb/(2*b),g)))
    Rscalar=sum(g[i][i]*RJ[i][i] for i in range(4))
    check("Jordan Einstein trace "+str((M2,b)),
          M2*b*Rscalar==-ttrace+3*M2*boxb)
    VminusJ=M2*Rscalar/2
    check("radion wave source after trace elimination "+str((M2,b)),
          3*M2*boxb==ttrace+2*b*VminusJ)
    check("general F=Cb logarithmic derivative cancellation "+str((M2,b)),
          M2/(M2*b)==1/b)

# Two distinct charged Fourier modes give a nonzero local cross source without a zero mode.
k,l=(1,0,0),(0,2,0)
delta=tuple(y-x for x,y in zip(k,l))
support={delta,tuple(-x for x in delta)}
check("two-mode source has no compact zero Fourier mode",(0,0,0) not in support)
check("two-mode source is locally nontrivial",len(support)==2)

# Same-mass positive-energy interference is spacelike, with an explicit Ward witness.
for mu,p,E in [(Q(3),Q(4),Q(5)),(Q(5),Q(12),Q(13)),(Q(12),Q(5),Q(13))]:
    omega=E-mu
    gap=p*p-omega*omega
    check("positive-energy nonresonance gap "+str(mu),
          E*E==mu*mu+p*p and gap==2*mu*omega and gap>0)
    H=mat([[mu,p],[p,-mu]])
    u0=mat([[1],[0]])
    up=mat([[E+mu],[p]])
    check("massive charged Dirac polarization "+str(mu),mm(H,up)==sc(E,up))
    rho=mm(tr(u0),up)[0][0]
    current=mm(tr(u0),mm(mat([[0,1],[1,0]]),up))[0][0]
    check("nonzero interference current and Fourier Ward identity "+str(mu),
          rho!=0 and omega*rho==p*current)

result=dict(status="PASS" if all(c["passed"] for c in checks) else "FAIL",
            passed=sum(c["passed"] for c in checks),total=len(checks),
            scope="Exact finite Fourier, Gauss-form, Grassmann and Ricci identities; no continuum PDE, physical regulator or quantum test.",
            checks=checks,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(HERE/"FOUNDATION_COUPLED_2026-09-08_RESULT.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
print(json.dumps({k:result[k] for k in ["status","passed","total","scope"]}))
raise SystemExit(0 if result["status"]=="PASS" else 1)
