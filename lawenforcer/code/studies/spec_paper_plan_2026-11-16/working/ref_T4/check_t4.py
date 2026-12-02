import os; os.environ["OMP_NUM_THREADS"]="2"
import numpy as np, itertools
rng=np.random.default_rng(1); lam=-0.5
def basis():
    B=[]
    for i in range(4):
        for j in range(i,4):
            E=np.zeros((4,4)); E[i,j]=E[j,i]=1 if i!=j else 1; B.append(E/ (np.sqrt(2) if i!=j else 1))
    return B
B=basis()
def G(g):
    gi=np.linalg.inv(g)
    return np.array([[np.trace(gi@a@gi@b)+lam*np.trace(gi@a)*np.trace(gi@b) for b in B] for a in B])
def sig(M):
    e=np.linalg.eigvalsh(M); return (int((e>1e-9).sum()),int((e<-1e-9).sum()))
for name,g in [("Lor",np.diag([-1,1,1,1.])),("Euc",np.eye(4)),("split",np.diag([-1,-1,1,1.]))]:
    print(name,sig(G(g)))
g=np.diag([-1,1,1,1.]); Gm=G(g); vec=lambda h: np.array([np.sum(h*b) for b in B])  # B orthonormal in Frobenius
u=np.array([1,0,0,0.]); gu=g@u
gh=vec(g/2); l=vec(g+4*np.outer(gu,gu))/np.sqrt(12)
print("G(gh,gh)",gh@Gm@gh,"G(l,l)",l@Gm@l,"G(gh,l)",gh@Gm@l)
# u-induced V-: gh and h_0i
Vm=[gh]+[vec((np.outer(np.eye(4)[0],np.eye(4)[i])+np.outer(np.eye(4)[i],np.eye(4)[0]))/np.sqrt(2)) for i in (1,2,3)]
Vm=np.array(Vm).T
# V+ = G-orth complement
def null_space(M):
    u,s,vt=np.linalg.svd(M); r=(s>1e-9).sum(); return vt[r:].T
Vp=null_space((Gm@Vm).T)
print("Vm Gram",np.round(Vm.T@Gm@Vm,8).diagonal(),"Vp sig",sig(Vp.T@Gm@Vp))
def onb(V,s):
    M=V.T@Gm@V*s; L=np.linalg.cholesky(M); return V@np.linalg.inv(L).T
Vm=onb(Vm,-1); Vp=onb(Vp,1)
def randJ(n):
    A=rng.normal(size=(n,n)); Q,_=np.linalg.qr(A); J0=np.kron(np.eye(n//2),[[0,-1],[1,0]]); return Q@J0@Q.T
P=np.hstack([Vp,Vm]); Pinv=np.linalg.inv(P)
theta=P@np.diag([1]*6+[-1]*4)@Pinv
Rsp=lambda R: np.block([[np.eye(1),np.zeros((1,3))],[np.zeros((3,1)),R]])
def act(L):  # action on Sym2 coords: h -> L^-T h L^-1
    Li=np.linalg.inv(L); return np.array([[np.sum(b*(Li.T@a@Li)) for a in B] for b in B])
def randR():
    Q,_=np.linalg.qr(rng.normal(size=(3,3))); return Q*np.sign(np.linalg.det(Q))
def expm(X):
    w,V=np.linalg.eig(X); return (V@np.diag(np.exp(w))@np.linalg.inv(V)).real
mx=[0,0,0,0,0]
for t in range(50):
    J=P@np.block([[randJ(6),np.zeros((6,4))],[np.zeros((4,6)),randJ(4)]])@Pinv
    assert np.allclose(J@J,-np.eye(10)) and np.allclose(J.T@Gm@J,Gm) and np.allclose(J@theta,theta@J)
    n=J@gh; s=J@l
    # n spatial: in span h_0i ; s traceless spatial
    nm=sum(b*c for b,c in zip(B,n)); sm=sum(b*c for b,c in zip(B,s))
    mx[0]=max(mx[0],abs(nm[0,0]),np.abs(nm[1:,1:]).max(),abs(n@Gm@n+1))
    mx[1]=max(mx[1],np.abs(sm[0,:]).max(),abs(np.trace(sm[1:,1:])),abs(s@Gm@s-1))
    R=randR(); A=act(Rsp(R)); J2=A@J@np.linalg.inv(A)
    mx[2]=max(mx[2],np.abs(J2@gh-A@n).max(),np.abs(J2@l-A@s).max())
    # stabiliser: so(3) generators X with [act-gen,J]=0
    gens=[]
    for (i,j) in [(1,2),(1,3),(2,3)]:
        X=np.zeros((4,4)); X[i,j]=1; X[j,i]=-1
        eps=1e-6; gens.append((act(expm(eps*X))-act(expm(-eps*X)))/(2*eps))
    C=np.array([(Xa@J-J@Xa).ravel() for Xa in gens]).T
    d=3-np.linalg.matrix_rank(C,1e-6); mx[3]=max(mx[3],d)
print("max dev n spatial/unit",mx[0],"sigma shear/unit",mx[1],"covariance",mx[2],"max stab dim",mx[3])
# axisymmetric J: build J with stabiliser SO(2)_z: check exists dim1
