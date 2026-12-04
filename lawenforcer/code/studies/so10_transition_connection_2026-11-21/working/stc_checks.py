# STC checks. EXPECTED before first run:
# (a) DeWitt fibre form at lambda=-1/2: Euclidean base (9,1); Lorentzian (6,4); definite (10,0) only for Euclidean base
#     with lambda>-1/4, or the tetrad slice V+ + iV- (Lorentzian form with V- multiplied by i).
# (b) Compact isotropy so(4) acts on Sym^2 R^4 as 1+9; image dim 6; centraliser in so(10) = so(1)+... small (dim ~0-1).
# (c) rho(so(4)) intersect PS block so(6)+so(4) (V+/V- split of the tetrad slice) = so(3) (rotations), dim 3.
# (d) Symmetric-space (fibre Levi-Civita) holonomy = [p,p] acting on p = rho(so(4)), dim 6, not so(10).
import numpy as np, itertools
n=4
def sym_basis():
    B=[]
    for i in range(n):
        for j in range(i,n):
            E=np.zeros((n,n)); E[i,j]=E[j,i]=1 if i!=j else 1; B.append(E if i==j else E/np.sqrt(2))
    return B
B=sym_basis()
def dewitt(g,lam):
    gi=np.linalg.inv(g)
    return np.array([[np.trace(gi@h@gi@k)+lam*np.trace(gi@h)*np.trace(gi@k) for k in B] for h in B])
def sig(M):
    w=np.linalg.eigvalsh(M); return (int((w>1e-9).sum()),int((w<-1e-9).sum()))
eta=np.diag([-1,1,1,1.]); E4=np.eye(4)
for lam in [-0.5,-0.25,0.0]:
    print("lam",lam,"Euclid",sig(dewitt(E4,lam)),"Lorentz",sig(dewitt(eta,lam)))
G=dewitt(eta,-0.5); w,U=np.linalg.eigh(G)
Vp=U[:,w>0]; Vm=U[:,w<0]
print("V+ dim",Vp.shape[1],"V- dim",Vm.shape[1])
# tetrad slice form: G restricted, V- multiplied by i -> -G on V-: majorant
P=Vp@Vp.T; M=Vm@Vm.T; Gt=G@(P-M)
print("tetrad slice form sig",sig((Gt+Gt.T)/2))
# so(4) compact isotropy of E4 acting on Sym^2 (orthonormal basis for Euclid tr form)
def gen(i,j):
    X=np.zeros((n,n)); X[i,j]=1; X[j,i]=-1; return X
def rep(X):  # h -> Xh + hX^T
    return np.array([[np.sum(Bk*(X@Bl+Bl@X.T)) for Bl in B] for Bk in B])
so4=[gen(i,j) for i,j in itertools.combinations(range(4),2)]
R=[rep(X) for X in so4]
def span_dim(Ms): return np.linalg.matrix_rank(np.array([m.ravel() for m in Ms]),1e-9)
print("image dim rho(so4)",span_dim(R))
# irreducible pieces: Casimir eigenvalues
C=sum(r@r for r in R); print("Casimir eig",np.round(np.unique(np.round(np.linalg.eigvalsh((C+C.T)/2),6)),4))
# centraliser in so(10)
so10=[]
for a,b in itertools.combinations(range(10),2):
    X=np.zeros((10,10)); X[a,b]=1; X[b,a]=-1; so10.append(X)
A=np.array([np.concatenate([(Y@r-r@Y).ravel() for r in R]) for Y in so10]).T
print("centraliser dim in so(10)",10*9//2-np.linalg.matrix_rank(A,1e-9))
# Wick-rotated compact group on tetrad slice: so(3) rotations + i*boosts; acting on Sym^2 with Euclidean basis.
# In Euclidean coordinates the V+/V- split of the Lorentzian slice becomes: V+ = span of positive part of G (Lorentz),
# transported by x0 -> i x0: h_00 (sign +), h_0i (sign -), h_ij. Build the split in Euclidean basis via the same labels.
Wick=np.diag([1j,1,1,1])
# map Euclidean symmetric h to Lorentzian h_L = W h W (complex); V+/V- labels from G
T=np.array([[np.sum(Bk*(Wick@Bl@Wick)) for Bl in B] for Bk in B])  # matrix of h->WhW in B basis
# Euclidean element h corresponds to Lorentzian T h; tetrad-slice real point = T h with h real.
# projector onto V+ pulled back
Pe=np.linalg.inv(T)@P@T; Me=np.linalg.inv(T)@M@T
print("pulled-back projectors real?",np.allclose(Pe.imag,0),np.allclose(Me.imag,0))
Pe=Pe.real
ps=[Y for Y in so10]  # PS block = commutant of Pe in so(10) (Euclidean form is identity in B basis)
Aps=np.array([(Y@Pe-Pe@Y).ravel() for Y in so10]).T
ker=np.linalg.svd(Aps)[2][np.linalg.matrix_rank(Aps,1e-9):]
print("PS block dim",len(ker))
PSb=[sum(c*Y for c,Y in zip(v,so10)) for v in ker]
# intersection rho(so4) cap PS: rho elements commuting with Pe
Ar=np.array([(r@Pe-Pe@r).ravel() for r in R]).T
print("dim rho(so4) cap PS",6-np.linalg.matrix_rank(Ar,1e-9))
print("Pe rank",np.linalg.matrix_rank(Pe))
# (d) symmetric space GL4/O4: p = Sym^2 (B), k = so(4); [p,p] in k; holonomy = ad([p,p]) on p
brk=[X@Y-Y@X for X,Y in itertools.combinations(B,2)]
print("dim [p,p]",span_dim(brk),"holonomy dim",span_dim([rep(b) for b in brk]))
# Lorentzian zero-centraliser check: so(3,1) on Sym^2 R^{3,1}, centraliser in so(6,4)
def Lgen(i,j):
    X=np.zeros((4,4)); X[i,j]=1; X[j,i]=-1 if (i>0 and j>0) else 1; return X
RL=[]
for i,j in itertools.combinations(range(4),2):
    X=Lgen(i,j); RL.append(np.array([[np.sum(Bk*(X@Bl+Bl@X.T)) for Bl in B] for Bk in B]))
# so(6,4) w.r.t. G: Y with G Y antisymmetric
basis=[]
for a in range(10):
    for b in range(10):
        Z=np.zeros((10,10)); Z[a,b]=1; basis.append(Z)
Acon=np.array([(G@Z+Z.T@G).ravel() for Z in basis]).T
K=np.linalg.svd(Acon)[2][np.linalg.matrix_rank(Acon,1e-9):]; so64=[k.reshape(10,10) for k in K]
print("so(6,4) dim",len(so64))
Ac=np.array([np.concatenate([(Y@r-r@Y).ravel() for r in RL]) for Y in so64]).T
print("Lorentz centraliser dim in so(6,4)",len(so64)-np.linalg.matrix_rank(Ac,1e-9))
