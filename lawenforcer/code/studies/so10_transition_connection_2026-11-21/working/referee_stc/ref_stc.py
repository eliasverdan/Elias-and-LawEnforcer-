# Referee STC independent check (py -3.11).
# EXPECTATIONS (written before run):
#  E1 DeWitt form on Sym^2 R^4 at Euclidean g=I: definite iff lam>-1/4; lam=-1/2 -> (9,1). Lorentzian eta, lam=-1/2 -> (6,4).
#  E2 rho(so(4)) dim 6, centraliser in so(10) 0, meet with so(6)+so(4) (V+/V- block) dim 3.
#  E3 densitised fibre LC (metric det^s G_lam): s=0 curvature algebra = rho(so(4)) dim 6; s!=0 generated algebra dim 45
#     (all of so(10) when definite, so(9,1) at lam=-1/2 Euclidean, so(6,4) Lorentzian) - restates the form, as FH.
import numpy as np, itertools
np.set_printoptions(precision=4, suppress=True)
n=4
basis=[]
for i in range(n):
    for j in range(i,n):
        E=np.zeros((n,n)); E[i,j]=E[j,i]=1.0 if i!=j else 1.0
        if i!=j: E/=np.sqrt(2)
        basis.append(E)
N=len(basis)
def mat(x): return sum(c*B for c,B in zip(x,basis))
def G(g,lam,s):
    gi=np.linalg.inv(g); d=abs(np.linalg.det(g))**s
    M=np.zeros((N,N))
    for a in range(N):
        for b in range(N):
            A=gi@basis[a]; B=gi@basis[b]
            M[a,b]=d*(np.trace(A@B)+lam*np.trace(A)*np.trace(B))
    return M
def dG(g,lam,s,h=1e-6):
    return np.array([(G(g+h*basis[c],lam,s)-G(g-h*basis[c],lam,s))/(2*h) for c in range(N)])  # [c,a,b]
def Gam(g,lam,s):
    D=dG(g,lam,s); Gi=np.linalg.inv(G(g,lam,s))
    # Gamma^k_{ab} = 1/2 G^{kl}(d_a G_lb + d_b G_la - d_l G_ab)
    T=0.5*(np.einsum('alb->lab',D)+np.einsum('bla->lab',D.transpose(0,1,2))-D)
    T=0.5*(D.transpose(1,0,2)+D.transpose(1,2,0)-D)  # T[l,a,b]: D[a,l,b]+D[b,l,a]-D[l,a,b]
    T=0.5*(np.einsum('alb->lab',D)+np.einsum('bla->lab',D)-D)
    return np.einsum('kl,lab->kab',Gi,T)
def Riem(g,lam,s,h=1e-3):
    G0=Gam(g,lam,s)
    dGam=np.array([(Gam(g+h*basis[c],lam,s)-Gam(g-h*basis[c],lam,s))/(2*h) for c in range(N)])  # [c,k,a,b]
    # R^k_{l a b} = d_a Gam^k_{bl} - d_b Gam^k_{al} + Gam^k_{am}Gam^m_{bl} - Gam^k_{bm}Gam^m_{al}
    R=np.einsum('akbl->klab',dGam)-np.einsum('bkal->klab',dGam)+np.einsum('kam,mbl->klab',G0,G0)-np.einsum('kbm,mal->klab',G0,G0)
    return R
def span_dim(mats,tol=1e-5):
    if not mats: return 0,[]
    A=np.array([m.ravel() for m in mats]); u,sv,vt=np.linalg.svd(A)
    r=int((sv>tol*max(1,sv[0])).sum()); return r,[v.reshape(N,N) for v in vt[:r]]
def lie_closure(mats):
    r,B=span_dim(mats)
    while True:
        new=B+[X@Y-Y@X for X,Y in itertools.combinations(B,2)]
        r2,B2=span_dim(new)
        if r2==r: return r
        r,B=r2,B2
def sig(M):
    e=np.linalg.eigvalsh((M+M.T)/2); return (int((e>1e-9).sum()),int((e<-1e-9).sum()),int((abs(e)<=1e-9).sum()))
I=np.eye(4); eta=np.diag([-1.,1,1,1])
print("E1 signatures")
for lam in [-1,-0.5,-0.3,-0.25,-0.2,0,1]:
    print(f" Eucl lam={lam}: {sig(G(I,lam,0))}   Lor lam={lam}: {sig(G(eta,lam,0))}")
# tetrad slice: Wick on Lorentzian form at lam=-1/2: multiply V- (negative directions) by i -> flips sign
Gl=G(eta,-0.5,0); e,v=np.linalg.eigh(Gl); print(" tetrad slice V+ + iV-: (10,0) by construction:", sig(v@np.diag(abs(e))@v.T))
print("E2 rho(so(4)) on Sym^2 (Euclidean, lam=0 frame)")
gens=[]
for i in range(n):
    for j in range(i+1,n):
        L=np.zeros((n,n)); L[i,j]=1; L[j,i]=-1
        M=np.array([[np.sum(basis[a]*(L@basis[b]-basis[b]@L)) for b in range(N)] for a in range(N)])
        gens.append(M)
print(" dim rho:",span_dim(gens)[0], " skew wrt orthonormal basis:",max(abs(M+M.T).max() for M in gens))
so10=[]
for a in range(N):
    for b in range(a+1,N):
        X=np.zeros((N,N)); X[a,b]=1; X[b,a]=-1; so10.append(X)
A=np.array([np.concatenate([(X@M-M@X).ravel() for M in gens]) for X in so10])
print(" centraliser dim in so(10):", N*(N-1)//2-np.linalg.matrix_rank(A,1e-9))
# V+/V- at Lorentzian lam=-1/2 in same basis (eta-adapted): projector onto negative eigenspace of G(eta,-1/2)
P=v[:,e<0]@v[:,e<0].T
blk=[X for X in so10]
PS=[X for X in so10]; Am=np.array([(X@P-P@X).ravel() for X in so10]); ns=np.linalg.svd(Am.T)[2][np.linalg.matrix_rank(Am,1e-9):]
PSb=[sum(c*X for c,X in zip(w,so10)) for w in ns]
print(" dim PS block:",len(PSb), " dim(rho cap PS):", len(gens)+len(PSb)-span_dim(gens+PSb)[0])
print("E3 densitised fibre Levi-Civita curvature algebra")
def test(g,lam,s):
    R=Riem(g,lam,s); Gm=G(g,lam,s)
    w,V=np.linalg.eigh(Gm); S=V@np.diag(np.sqrt(abs(w)))@V.T; Si=np.linalg.inv(S); J=V@np.diag(np.sign(w))@V.T
    mats=[S@R[:,:,a,b]@Si for a in range(N) for b in range(a+1,N)]
    mats=[0.5*(M-J@M.T@J) for M in mats]
    skew=max(abs(Gm@R[:,:,a,b]+(Gm@R[:,:,a,b]).T).max() for a in range(N) for b in range(N))/max(1e-12,abs(R).max())
    return span_dim(mats)[0], lie_closure(mats), skew
for (lab,g,lam) in [("Eucl",I,0.0),("Eucl",I,1.0),("Eucl",I,-0.2),("Eucl",I,-0.5),("Lor",eta,-0.5)]:
    for s in [0.0,0.5,-0.3]:
        r,c,sk=test(g,lam,s); print(f" {lab} lam={lam} s={s}: span(R)={r} generated={c} G-skew err={sk:.1e}")
# also at a non-identity Euclidean base point
g2=np.diag([1.,2,3,0.5])+0.1*np.ones((4,4))
r,c,sk=test(g2,0.0,0.5); print(f" Eucl generic point lam=0 s=0.5: span={r} gen={c} skew={sk:.1e}")
