# Referee 2, S7: channel Casimirs of so(10) > su(4)+su(2)L+su(2)R on Sym^2(16), Lambda^2(16); R-only sextet.
# Own build: Cl(10) from Pauli tensor products. Normalisation as S7 sec. 5.3.
import numpy as np, itertools
np.set_printoptions(linewidth=150, suppress=True)
s0=np.eye(2); sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1]).astype(complex)
def kron(*a):
    r=np.eye(1)
    for x in a: r=np.kron(r,x)
    return r
g=[]
for k in range(5):
    g.append(kron(*([sz]*k+[sx]+[s0]*(4-k))))
    g.append(kron(*([sz]*k+[sy]+[s0]*(4-k))))
for i in range(10):
    for j in range(10):
        assert np.allclose(g[i]@g[j]+g[j]@g[i], 2*(i==j)*np.eye(32))
chi=np.eye(32,dtype=complex)
for x in g: chi=chi@x
chi=chi*(1j)**5 if not np.allclose((chi@chi),np.eye(32)) else chi
assert np.allclose(chi@chi,np.eye(32))
w,v=np.linalg.eigh(chi); P=v[:,w>0]            # 32x16 isometry onto one chirality
Sig={}
for i in range(10):
    for j in range(i+1,10):
        S=0.25*(g[i]@g[j]-g[j]@g[i]); Sig[(i,j)]=P.conj().T@S@P
def sig(i,j):
    return Sig[(i,j)] if i<j else -Sig[(j,i)]
# so(4) on indices 6..9 -> su(2)+ and su(2)-  (Hermitian spin ops S=-i Sigma)
a,b,c,d=6,7,8,9
def Sh(i,j): return -1j*sig(i,j)
Jp=[0.5*(Sh(b,c)+Sh(a,d)),0.5*(Sh(c,a)+Sh(b,d)),0.5*(Sh(a,b)+Sh(c,d))]
Jm=[0.5*(Sh(b,c)-Sh(a,d)),0.5*(Sh(c,a)-Sh(b,d)),0.5*(Sh(a,b)-Sh(c,d))]
I16=np.eye(16)
def two(X): return np.kron(X,I16)+np.kron(I16,X)
def cas(gens,rep): return sum(rep(X)@rep(X) for X in gens)
one=lambda X:X
# single-particle checks
Ctot1=-sum(Sig[k]@Sig[k] for k in Sig); print("C_tot on 16:",np.unique(np.round(np.linalg.eigvalsh(Ctot1),8)))
CL1=4*cas(Jp,one); CR1=4*cas(Jm,one)
print("C_L on 16:",np.unique(np.round(np.linalg.eigvalsh(CL1),8)),"C_R on 16:",np.unique(np.round(np.linalg.eigvalsh(CR1),8)))
# vector rep normalisation: C_tot on vector = 9 with generators (M_ij)_{kl}=d_ik d_jl - d_il d_jk
Cv=np.zeros((10,10))
for i in range(10):
    for j in range(i+1,10):
        M=np.zeros((10,10)); M[i,j]=1; M[j,i]=-1; Cv-=M@M
print("C_tot on vector:",np.unique(np.round(np.diag(Cv),8)))
# two-particle operators on 16x16
Ctot=-sum(two(Sig[k])@two(Sig[k]) for k in Sig)
C6=-sum(two(Sig[k])@two(Sig[k]) for k in Sig if k[1]<=5)
Cmix=-sum(two(Sig[k])@two(Sig[k]) for k in Sig if k[0]<=5 and k[1]>=6)
CL=4*cas(Jp,two); CR=4*cas(Jm,two)
Cp=Ctot-C6-0.5*(CL+CR)
print("C_p == Casimir of mixed (6,2,2) generators:",np.allclose(Cp,Cmix))
# swap operator
SW=np.zeros((256,256))
for i in range(16):
    for j in range(16): SW[i*16+j,j*16+i]=1
for name,sgn in (("Sym^2(16)",1),("Lambda^2(16)",-1)):
    w,v=np.linalg.eigh(SW); B=v[:,np.isclose(w,sgn)]
    ops=[B.conj().T@X@B for X in (C6,CL,CR,Cp,Ctot)]
    rng=np.random.default_rng(1); co=rng.normal(size=5)
    Hm=sum(c*o for c,o in zip(co,ops)); Hm=(Hm+Hm.conj().T)/2
    ww,vv=np.linalg.eigh(Hm)
    rows={}
    for k in range(len(ww)):
        x=vv[:,k]; key=tuple(int(round((x.conj()@o@x).real)) for o in ops)
        # verify eigenvector of each
        assert all(np.allclose(o@x,(x.conj()@o@x)*x,atol=1e-7) for o in ops)
        rows[key]=rows.get(key,0)+1
    print(name,"dim",B.shape[1],": (C6,CL,CR,Cp,Ctot) -> multiplicity")
    for k in sorted(rows): print("   ",k,rows[k])
# R-only sextet: right-handed 8 = C_L=0 subspace of the 16
w,v=np.linalg.eigh(CL1); R8=v[:,np.isclose(w,0)]; print("dim R8:",R8.shape[1])
BR=np.kron(R8,R8)                                # 64-dim R x R
w,v=np.linalg.eigh(SW); S=v[:,np.isclose(w,1)]
# Sym^2(R8) = range(BR) cap Sym
PR=BR@BR.conj().T; PS=S@S.conj().T
M=PR@PS@PR; w,v=np.linalg.eigh((M+M.conj().T)/2); SR=v[:,w>0.5]; print("dim Sym^2(R8):",SR.shape[1])
cr=SR.conj().T@CR@SR; w,v=np.linalg.eigh((cr+cr.conj().T)/2); print("C_R on Sym^2(R8):",np.unique(np.round(w,6),return_counts=True))
X6=SR@v[:,np.isclose(w,0)]; print("dim R-only sextet:",X6.shape[1])
for nm,O in (("C6",C6),("CL",CL),("CR",CR),("Cp",Cp),("Cp^2",Cp@Cp),("Ctot",Ctot)):
    m=X6.conj().T@O@X6; print("  compression of",nm,"eigs:",np.unique(np.round(np.linalg.eigvalsh((m+m.conj().T)/2),6)))
r=Cp@X6-X6@(X6.conj().T@Cp@X6); print("  sextet invariant under C_p?  residual norm",np.linalg.norm(r))
# full spectrum of Cp on the 12-dim (6,1,1) isotypic part of Sym^2(16)
B=S; ops=[B.conj().T@X@B for X in (C6,CL,CR)]
Hm=(ops[0]-5*np.eye(136))@(ops[0]-5*np.eye(136))+ops[1]@ops[1]+ops[2]@ops[2]
w,v=np.linalg.eigh((Hm+Hm.conj().T)/2); iso=B@v[:,np.isclose(w,0)]; print("dim (6,1,1) isotypic in Sym^2(16):",iso.shape[1])
m=iso.conj().T@Cp@iso; print("  C_p eigenvalues there:",np.unique(np.round(np.linalg.eigvalsh((m+m.conj().T)/2),6),return_counts=True))
print("decuplet f=Cp^2: 12^2 =",144,"; (15,2,2)_126: 14^2 =",196,"; (1,2,2)_10: 6^2 =",36)
