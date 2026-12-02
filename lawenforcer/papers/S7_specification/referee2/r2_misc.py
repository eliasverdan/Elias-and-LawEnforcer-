# Referee 2, S7: (1) Lemma 5.3 norms; (2) spinor-valued d: where (6,1,1) sits in Sym^2(S x V); (3) Lemma 5.10 signatures.
import numpy as np, itertools
rng=np.random.default_rng(3)
# ---------- (1) K = 1_4 x W1 + T15 x W15, a colour-singlet doublet. Index order: colour(4) x R-isospin(2) | colour(4) x L-isospin(2) x family
sig=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1]).astype(complex)]
T15=np.diag([1,1,1,-3.])/np.sqrt(12)
def rnd(*s): return rng.normal(size=s)+1j*rng.normal(size=s)
def mkK(doublet=True):
    # K[c,a ; c',al, fam-pair]: colour matrix (4x4) x isospin (R index a, L index al) x family 3x3
    W1=rnd(2,2,3,3); W15=rnd(2,2,3,3)
    if doublet:                       # definite T3R: only R-index a=0
        W1[1]=0; W15[1]=0
    K=np.einsum('cd,alfg->cdalfg',np.eye(4),W1)+np.einsum('cd,alfg->cdalfg',T15,W15)
    f15=np.linalg.norm(np.einsum('cd,alfg->cdalfg',T15,W15))**2/np.linalg.norm(K)**2
    return K,f15
def n2(X): return np.linalg.norm(X)**2
for trial in range(3):
    K,f15=mkK(trial<2); N=n2(K)
    TL=sum(n2(np.einsum('cdalfg,lm->cdamfg',K,s/2)) for s in sig)/N
    TR12=sum(n2(np.einsum('ab,cdblfg->cdalfg',s/2,K)) for s in sig[:2])/N
    T3R=n2(np.einsum('ab,cdblfg->cdalfg',sig[2]/2,K))/N
    lam=[]                                  # su(4) by commutator on colour
    comm=lambda T: np.einsum('ce,edalfg->cdalfg',T,K)-np.einsum('cealfg,ed->cdalfg',K,T)
    gl=0
    for i in range(3):
        for j in range(3):
            if i!=j:
                E=np.zeros((4,4)); E[i,j]=1; gl+=n2(comm(E))
    for d in (np.diag([1,-1,0,0.]),np.diag([1,1,-2,0.])): gl+=n2(comm(d))
    X=0
    for c in range(3):
        E=np.zeros((4,4)); E[c,3]=1; X+=n2(comm(E))+n2(comm(E.T))
    mix=n2(0.3*comm(T15)+0.7*np.einsum('ab,cdblfg->cdalfg',sig[2]/2,K))/N
    print("doublet" if trial<2 else "generic bidoublet","f15=%.4f  |T_L K|^2/|K|^2=%.4f  sum_{1,2}|T_R K|^2=%.4f  |T3R K|^2=%.4f  gluons=%.1e  [T15,K]=%.1e  Z'-mix/(0.49/4)=%.4f  leptoquarks/(f15|K|^2)=%.4f"%(
        f15,TL,TR12,T3R,gl/N,n2(comm(T15))/N,mix/(0.49/4),X/N/f15))
print("C2 = 3/2 + 4 f15: (1,2,2): 3/4+3/4 = 1.5; (15,2,2): 4+3/2 = 5.5")
# top doublet colour factor diag(1,1,1,0) = (3/4) 1 + (1/4) diag(1,1,1,-3): f15
c=np.diag([1,1,1,0.]); a=np.trace(c)/4; t=c-a*np.eye(4); print("f15 of diag(1,1,1,0):",np.linalg.norm(t)**2/np.linalg.norm(c)**2)
# ---------- (2) Sym^2(S x V), S = Weyl 2 of sl(2,C), V = (4,1,2).  Projector onto (6,1,1)=Lambda^2(4) x Lambda^2(2) of V x V,
# tensored with Lorentz symmetric / antisymmetric; intersect with total-symmetric space.
def asym(n):
    P=np.zeros((n*n,n*n))
    for i in range(n):
        for j in range(n):
            P[i*n+j,i*n+j]+=0.5; P[i*n+j,j*n+i]-=0.5
    return P
A4,A2=asym(4),asym(2); S2=np.eye(4)-A2
# index order (alpha,i,a)(beta,j,b) -> reorder to alpha beta | i j | a b
def proj(Plor,Pcol,Piso): return np.kron(np.kron(Plor,Pcol),Piso)
dim=2*4*2
# total swap on (alpha i a)(beta j b) in the ordering alpha,beta,i,j,a,b:
def swap(n):
    Sw=np.zeros((n*n,n*n))
    for i in range(n):
        for j in range(n): Sw[i*n+j,j*n+i]=1
    return Sw
SWtot=np.kron(np.kron(swap(2),swap(4)),swap(2)); Psym=(np.eye(256)+SWtot)/2
print("dim Sym^2(S x V) =",round(np.trace(Psym)), " (136)")
for nm,Pl in (("Lorentz scalar eps_{alpha beta}",A2),("Lorentz (1,0), symmetric in alpha beta",S2)):
    P=proj(Pl,A4,A2)             # internal (6,1,1)
    print("  (6,1,1) with",nm,": dim in Sym^2 =",round(np.trace(P@Psym)),"; dim in Lambda^2 =",round(np.trace(P@(np.eye(256)-Psym))))
S4=np.eye(16)-A4
print("  Lorentz scalar part of Sym^2(S x V) is Lambda^2(V) = (6,1,3)+(10,1,1): dims",
      round(np.trace(proj(A2,A4,S2)@Psym)),"+",round(np.trace(proj(A2,S4,A2)@Psym)))
# ---------- (3) DeWitt form signatures
def dewitt_sig(g,lam):
    gi=np.linalg.inv(g); basis=[]
    for i in range(4):
        for j in range(i,4):
            h=np.zeros((4,4)); h[i,j]=h[j,i]=1; basis.append(h)
    G=np.array([[np.trace(gi@h@gi@k)+lam*np.trace(gi@h)*np.trace(gi@k) for k in basis] for h in basis])
    w=np.linalg.eigvalsh(G); return (int((w>1e-9).sum()),int((w<-1e-9).sum()))
for nm,g in (("Lorentzian",np.diag([-1,1,1,1.])),("Euclidean",np.eye(4)),("split (2,2)",np.diag([-1,-1,1,1.]))):
    print(nm,"lambda=-1/2:",dewitt_sig(g,-0.5)," lambda=-0.3:",dewitt_sig(g,-0.3)," lambda=0:",dewitt_sig(g,0.0))
g=np.diag([-1,1,1,1.]); gi=np.linalg.inv(g)
G=lambda h,k,lam=-0.5: np.trace(gi@h@gi@k)+lam*np.trace(gi@h)*np.trace(gi@k)
u=np.array([1,0,0,0.]); ub=g@u; l=(g+4*np.outer(ub,ub))/np.sqrt(12)
print("G(g/2,g/2)=",G(g/2,g/2)," G(l,l)=",G(l,l)," G(g,l)=",G(g,l), " G(g,g)=4(1+4lam)=",G(g,g))
for lam in (-0.5,-1.0,-0.3):
    gh=g/(2*np.sqrt(abs(1+4*lam))); print(" lam",lam,": G(ghat,ghat)=",G(gh,gh,lam)," G(l,l)=",G(l,l,lam)," G(g,l)=",G(g,l,lam))
print("dim majorant space SO(6,4)/(SO(6)xSO(4)) =",45-15-6)
