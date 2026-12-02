# Referee checks for S7 Lemma 5.3 (affinity), Lemma 5.10 / Theorem 5.11 (signatures, normalisations, axis/shear),
# Theorem 5.16 (quadrics). numpy only.
import numpy as np, itertools
rng=np.random.default_rng(3)
print("=== Lemma 5.3 ===")
# K = colour(4x4) (x) W, W a 2x2 (SU(2)_R index x Higgs/L column) (x) family; SU(4) acts by commutator on the colour factor,
# SU(2)_R by left multiplication on W. Take W generic complex 2x2 (R index first).
T15=np.diag([1,1,1,-3.]); one=np.eye(4)
def K(W1,W15): return np.kron(one,W1)+np.kron(T15,W15)
def f15(W1,W15): return np.linalg.norm(np.kron(T15,W15))**2/np.linalg.norm(K(W1,W15))**2
pa=[np.array([[0,1],[1,0]],complex)/2,np.array([[0,-1j],[1j,0]])/2,np.diag([.5,-.5]).astype(complex)]
def n2(X): return np.linalg.norm(X)**2
def E(i,j):
    m=np.zeros((4,4),complex); m[i,j]=1; return m
lq=[]   # hermitian leptoquark generators, tr T^2 = 1/2
for c in range(3):
    lq.append((E(c,3)+E(3,c))/2); lq.append(-1j*(E(c,3)-E(3,c))/2)
gl=[]   # su(3) generators + T15 normalised
for i in range(3):
    for j in range(i+1,3):
        gl.append((E(i,j)+E(j,i))/2); gl.append(-1j*(E(i,j)-E(j,i))/2)
gl+= [np.diag([1,-1,0,0.])/2, np.diag([1,1,-2,0.])/np.sqrt(12)]
t15n=T15/np.sqrt(24)
def colour_comm(T,Km): TT=np.kron(T,np.eye(2)); return TT@Km-Km@TT
def Rmul(a,Km): return np.kron(one,pa[a])@Km
ok=True
for trial in range(5):
    W1=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)); W15=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
    Km=K(W1,W15); f=f15(W1,W15); nk=n2(Km)
    wr=sum(n2(Rmul(a,Km)) for a in (0,1))/nk
    t3=n2(Rmul(2,Km))/nk
    z15=n2(colour_comm(t15n,Km))/nk
    lqs=sum(n2(colour_comm(T,Km)) for T in lq)/nk
    gls=sum(n2(colour_comm(T,Km)) for T in gl)/nk
    su4=sum(n2(colour_comm(T,Km)) for T in lq+gl+[t15n])/nk
    print(f"f15={f:.4f}  W_R sum={wr:.4f} (1/2)  T3R={t3:.4f} (1/4)  [T15,K]={z15:.1e}  gluons={gls:.1e}  "
          f"leptoquarks={lqs:.4f} = {lqs/f:.4f} f15   SU(4) Casimir on K={su4:.4f} = 4 f15 -> C2={0.75+0.75+su4:.4f} vs 3/2+4f15={1.5+4*f:.4f}")
top=np.diag([1,1,1,0.]); p15=np.trace(top@T15)/np.trace(T15@T15)*T15; p1=np.trace(top)/4*one
print("top colour factor diag(1,1,1,0): f15 =",n2(p15)/n2(top),"; check decomposition",np.allclose(p1+p15,top))
# N0 compression: three doublets with different Higgs columns / colour factors are mutually orthogonal under P15
print("=== Lemma 5.10 / Theorem 5.11 ===")
idx=[(i,j) for i in range(4) for j in range(i,4)]
def basis():
    B=[]
    for (i,j) in idx:
        m=np.zeros((4,4)); m[i,j]=m[j,i]=1; B.append(m)
    return B
def G(h,k,g,lam):
    gi=np.linalg.inv(g); return np.trace(gi@h@gi@k)+lam*np.trace(gi@h)*np.trace(gi@k)
def sig(g,lam):
    B=basis(); M=np.array([[G(x,y,g,lam) for y in B] for x in B]); w=np.linalg.eigvalsh(M)
    return int((w>1e-9).sum()),int((w<-1e-9).sum())
for lam in (-0.5,-0.3,-1.0,-0.2,0.0):
    print("lambda",lam,"Lorentzian",sig(np.diag([-1,1,1,1.]),lam),"Euclidean",sig(np.eye(4),lam),"split",sig(np.diag([-1,-1,1,1.]),lam),
          " G(g,g)=",G(np.diag([-1,1,1,1.]),np.diag([-1,1,1,1.]),np.diag([-1,1,1,1.]),lam),"vs 4(1+4lam)=",4*(1+4*lam))
g=np.diag([-1,1,1,1.]); u=np.array([1,0,0,0.]); ub=g@u
for lam in (-0.5,-0.3,-1.0):
    gh=g/2; lh=(g+4*np.outer(ub,ub))/np.sqrt(12)
    print("lambda",lam,": G(ghat,ghat)=",round(G(gh,gh,g,lam),6),"(=1+4lam)","G(lhat,lhat)=",round(G(lh,lh,g,lam),6),"G(ghat,lhat)=",round(G(gh,lh,g,lam),6),"tr g^-1 lhat=",np.trace(np.linalg.inv(g)@lh))
# random orthogonal J commuting with theta_u at lambda=-1/2
lam=-0.5; B=basis(); M=np.array([[G(x,y,g,lam) for y in B] for x in B])
def vec(h): return np.array([h[i,j] for (i,j) in idx])
def mat(v):
    m=np.zeros((4,4))
    for a,(i,j) in enumerate(idx): m[i,j]=m[j,i]=v[a]
    return m
def h0(i):
    m=np.zeros((4,4)); m[0,i]=m[i,0]=1/np.sqrt(2); return m
neg=[g/2]+[h0(i) for i in (1,2,3)]
lh=(g+4*np.outer(ub,ub))/np.sqrt(12)
sp=[np.diag([0,1,-1,0.])/np.sqrt(2),np.diag([0,1,1,-2.])/np.sqrt(6)]
for (i,j) in ((1,2),(1,3),(2,3)):
    m=np.zeros((4,4)); m[i,j]=m[j,i]=1/np.sqrt(2); sp.append(m)
pos=[lh]+sp
fr=neg+pos; Gram=np.array([[G(x,y,g,lam) for y in fr] for x in fr])
print("adapted frame Gram = diag(-1x4,+1x6):",np.allclose(Gram,np.diag([-1]*4+[1]*6)))
def randO(n):
    q,r=np.linalg.qr(rng.normal(size=(n,n))); return q
J2=np.array([[0,-1],[1,0.]])
worst=0
for t in range(200):
    O4=randO(4); O6=randO(6)
    Jm=O4@np.kron(np.eye(2),J2)@O4.T; Jp=O6@np.kron(np.eye(3),J2)@O6.T
    # n = J ghat : components along neg frame
    ncoef=Jm[:,0]; scoef=Jp[:,0]
    worst=max(worst,abs(ncoef[0]),abs(scoef[0]),abs(np.linalg.norm(ncoef)-1),abs(np.linalg.norm(scoef)-1))
    sigma=sum(c*x for c,x in zip(scoef,pos))
    worst=max(worst,abs(np.trace(np.linalg.inv(g)@sigma)),np.abs(sigma[0,:]).max())
print("200 random J commuting with theta_u: max deviation of [n in span h_0i, |n|=1, sigma unit, traceless, spatial] =",worst)
print("=== Theorem 5.16 ===")
# q^{ij} = eps_ab z^{ia} z^{jb}: span inside Sym^2 (36-dim) ; Lambda^2 V content
def qform(i,j):
    m=np.zeros((8,8))
    for a,b,e in ((0,1,1),(1,0,-1)):
        m[2*i+a,2*j+b]+=e/2; m[2*j+b,2*i+a]+=e/2
    return m
Q=[qform(i,j) for i in range(4) for j in range(i+1,4)]
print("rank of the six quadrics in Sym^2:",np.linalg.matrix_rank(np.array([q.ravel() for q in Q])),"; symmetric:",all(np.allclose(q,q.T) for q in Q))
# zero set: z = c (x) r ; and a non-product z gives q != 0
c=rng.normal(size=4)+1j*rng.normal(size=4); r=rng.normal(size=2)+1j*rng.normal(size=2); z=np.kron(c,r)
print("q on product:",max(abs(z@q@z) for q in Q)); z=rng.normal(size=8)+1j*rng.normal(size=8); print("q on generic:",max(abs(z@q@z) for q in Q))
# eps_ab P_ij with P antisymmetric is symmetric under (ia)<->(jb); eps (x) antisym is NOT in Lambda^2 V:
# Lambda^2(4x2) = Lambda^2 4 x Sym^2 2 + Sym^2 4 x Lambda^2 2 = (6,3)+(10,1): dims
print("dims: Sym^2 V =",8*9//2,"= 10*3+6*1 =",30+6,"; Lambda^2 V =",8*7//2,"= 6*3+10*1 =",18+10)
# five generic combinations cut out the cone set-theoretically? (Newton on random starts is overkill; check Pluecker relation)
z=rng.normal(size=8)+1j*rng.normal(size=8); Z=z.reshape(4,2)
qq={ (i,j): Z[i,0]*Z[j,1]-Z[i,1]*Z[j,0] for i in range(4) for j in range(i+1,4)}
print("Pluecker q12 q34 - q13 q24 + q14 q23 =",abs(qq[(0,1)]*qq[(2,3)]-qq[(0,2)]*qq[(1,3)]+qq[(0,3)]*qq[(1,2)]))
