# Referee FD recomputation. EXPECTATION (before first run):
# (1) Sym^k V*, V(x)Sym^k V* (k<=3) decompose with (1/2,1/2) multiplicity 0; all summands (j1,j2) have j1,j2 integer.
# (2) Element (-1,+1) of SL2xSL2 (NOT the centre -1 of SL(2,C), which acts trivially on (1/2,1/2)) acts trivially on V
#     and as -1 on (1/2,1/2): this is the correct invariant.
# (3) DeWitt G_lambda on V at eta: (7,3) for lambda>-1/4, (6,4) at lambda=-1/2 and lambda=-1; Sym^2: (31,24).
# (4) Non-polynomial covariant: future unit timelike eigenvector u(h) of eta^{-1}h satisfies u(L h L^T)=L^{-T}-type
#     covariance -> a Lorentz VECTOR from a second V-valued field (requires time orientation).
import numpy as np, itertools
from collections import Counter
def wV():  # weights (m1,m2) of (1,1)+(0,0)
    return [(a,b) for a in (-1,0,1) for b in (-1,0,1)]+[(0,0)]
def symk(w,k): return [tuple(map(sum,zip(*c))) for c in itertools.combinations_with_replacement(w,k)]
def tens(a,b): return [(x[0]+y[0],x[1]+y[1]) for x in a for y in b]
def dec(ws):
    c=Counter(ws); out=Counter()
    while c:
        j1=max(k[0] for k in c if c[k]>0); j2=max(k[1] for k in c if c[k]>0 and k[0]==j1)
        n=c[(j1,j2)]; out[(j1/1,j2/1)]+=n
        for m1 in np.arange(-j1,j1+1):
            for m2 in np.arange(-j2,j2+1):
                c[(m1,m2)]-=n
        c=Counter({k:v for k,v in c.items() if v!=0})
        assert all(v>0 for v in c.values())
    return out
V=wV()
for k in (1,2,3):
    d=dec(symk(V,k)); print("Sym^%d V*:"%k, sum(symk(V,k).__len__() for _ in [0]), dict(d), "vec:",d.get((0.5,0.5),0),
          "all integer j1:", all(float(a).is_integer() for a,b in d))
for k in (1,2):
    d=dec(tens(V,symk(V,k))); print("V x Sym^%d V*:"%k, dict(d), "vec:",d.get((0.5,0.5),0))
print("(-1,+1) acts on (j1,j2) by (-1)^{2 j1}: V ->",[(-1)**int(2*a) for a,b in [(1,1),(0,0)]],"; vector ->",(-1)**1)
print("centre -1 of SL(2,C) acts on (1/2,1/2) by (-1)^{2j1+2j2} =",(-1)**2,"(trivial) -> report's centre proof is invalid")
eta=np.diag([-1.,1,1,1]); ei=np.linalg.inv(eta)
basis=[]
for i in range(4):
    for j in range(i,4):
        E=np.zeros((4,4)); E[i,j]=E[j,i]=1; basis.append(E)
for lam in (0.0,-0.3,-0.5,-1.0):
    Gm=np.array([[np.trace(ei@A@ei@B)+lam*np.trace(ei@A)*np.trace(ei@B) for B in basis] for A in basis])
    ev=np.linalg.eigvalsh(Gm); p,n=(ev>1e-9).sum(),(ev<-1e-9).sum()
    print("lambda",lam,"G inertia",(p,n),"Sym2 inertia",(p*(p+1)//2+n*(n+1)//2, p*n))
# (4) eigenvector covariance
rng=np.random.default_rng(1)
def boost(r):
    X=np.zeros((4,4)); X[0,1:]=r[:3]; X[1:,0]=r[:3]; X[1,2]=r[3]; X[2,1]=-r[3]; X[2,3]=r[4]; X[3,2]=-r[4]; X[1,3]=r[5]; X[3,1]=-r[5]
    from scipy.linalg import expm
    return expm(X@np.eye(4))  # generator in so(1,3) for eta=diag(-1,1,1,1) acting on vectors
def ufut(h):  # h covariant symmetric; eigen of eta^{-1}h, pick timelike eigenvector, future, unit
    w,U=np.linalg.eig(ei@h); best=None
    for i in range(4):
        u=np.real(U[:,i]); nn=u@eta@u
        if nn<0: best=u/np.sqrt(-nn)
    return best*np.sign(best[0])
h=eta+0.2*np.diag([0.3,0.1,-0.2,0.4]); h_complex=h+0.05*(lambda M:M+M.T)(rng.normal(size=(4,4)))  # generic: may be Segre type with complex pair
M0=boost(rng.normal(size=6)*0.4); h=M0.T@h@M0   # Segre type I (real diagonalisable) by construction
L=boost(rng.normal(size=6)*0.5); print("L in O(1,3):",np.allclose(L.T@eta@L,eta), "orthochronous:",L[0,0]>0)
Li=np.linalg.inv(L); hp=Li.T@h@Li   # h transforms covariantly under x->Lx
print("u(h') == L u(h):",np.allclose(ufut(hp),L@ufut(h)))
print("eig eta^-1 h:",np.linalg.eigvals(ei@h)); print(ufut(h), ufut(hp), L@ufut(h))
