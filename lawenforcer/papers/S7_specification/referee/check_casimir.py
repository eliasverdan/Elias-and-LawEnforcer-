# Referee check of S7 Table 4 (channel vectors) and Theorem 5.7. Independent Cl(10) build. numpy only.
import numpy as np, itertools
np.set_printoptions(precision=6, suppress=True)
s0=np.eye(2); sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1]).astype(complex)
def kron(*a):
    m=np.eye(1)
    for x in a: m=np.kron(m,x)
    return m
g=[]
for k in range(5):
    g.append(kron(*([sz]*k+[sx]+[s0]*(4-k))))
    g.append(kron(*([sz]*k+[sy]+[s0]*(4-k))))
chi=kron(sz,sz,sz,sz,sz)
for a in range(10):
    for b in range(10):
        assert np.allclose(g[a]@g[b]+g[b]@g[a],2*(a==b)*np.eye(32))
w,v=np.linalg.eigh(chi); P=v[:,w>0]            # 32x16 isometry onto one chirality
def Sig(i,j): return P.conj().T@(0.25*(g[i]@g[j]-g[j]@g[i]))@P
S={(i,j):Sig(i,j) for i in range(10) for j in range(10) if i!=j}
I16=np.eye(16)
def rho(X): return np.kron(X,I16)+np.kron(I16,X)
R={k:rho(x) for k,x in S.items()}
Ctot=-sum(R[(i,j)]@R[(i,j)] for i in range(10) for j in range(i+1,10))
C6=-sum(R[(i,j)]@R[(i,j)] for i in range(6) for j in range(i+1,6))
# so(4) on indices 6..9: self-dual / anti-self-dual halves
a,b,c,d=6,7,8,9
A=[0.5*(R[(b,c)]+R[(a,d)]),0.5*(R[(c,a)]+R[(b,d)]),0.5*(R[(a,b)]+R[(c,d)])]
B=[0.5*(R[(b,c)]-R[(a,d)]),0.5*(R[(c,a)]-R[(b,d)]),0.5*(R[(a,b)]-R[(c,d)])]
CA=-4*sum(x@x for x in A); CB=-4*sum(x@x for x in B)
Cso4=-sum(R[(i,j)]@R[(i,j)] for i in range(6,10) for j in range(i+1,10))
assert np.allclose(Cso4,0.5*(CA+CB))
Cp=Ctot-C6-0.5*(CA+CB)
# swap operator
SW=np.zeros((256,256))
for i in range(16):
    for j in range(16): SW[i*16+j,j*16+i]=1
def joint(proj,name):
    w,v=np.linalg.eigh(proj); V=v[:,w>0.5]
    ops=[V.conj().T@X@V for X in (C6,CA,CB,Cp,Ctot)]
    for X in ops: assert np.allclose(X,X.conj().T,atol=1e-9)
    for X,Y in itertools.combinations(ops,2): assert np.allclose(X@Y,Y@X,atol=1e-8)
    rng=np.random.default_rng(1); co=rng.normal(size=5)
    M=sum(c*X for c,X in zip(co,ops)); ww,vv=np.linalg.eigh(M)
    vals={}
    for k in range(len(ww)):
        t=tuple(int(round((vv[:,k].conj()@X@vv[:,k]).real)) for X in ops)
        # verify eigenvector of each
        for X,tt in zip(ops,t): assert np.linalg.norm(X@vv[:,k]-tt*vv[:,k])<1e-6
        vals[t]=vals.get(t,0)+1
    print(name,"(C6,CA,CB,Cp,Ctot): multiplicity")
    for t,m in sorted(vals.items()): print("   ",t,m)
    return V,ops
Vs,ops_s=joint(0.5*(np.eye(256)+SW),"Sym^2(16)")
Va,ops_a=joint(0.5*(np.eye(256)-SW),"Lambda^2(16)")
# R-only sextet: 16 = (4,2,1)+(4bar,1,2). Find the 8-dim subspace with CA=0 on the 16 (singlet of A), take Sym^2 of it,
# pick the C6=5, CB=0 part (the sextet Lambda^2 4 x Lambda^2 2), and compute <Cp>.
a16=[0.5*(S[(b,c)]+S[(a,d)]),0.5*(S[(c,a)]+S[(b,d)]),0.5*(S[(a,b)]+S[(c,d)])]
cA16=-4*sum(x@x for x in a16); w,v=np.linalg.eigh(cA16); E=v[:,np.abs(w)<1e-8]; assert E.shape[1]==8
EE=np.kron(E,E)                                   # 64-dim, product states of the A-singlet octet
sym=0.5*(np.eye(256)+SW); Vr=sym@EE
u,sv,_=np.linalg.svd(Vr,full_matrices=False); Vr=u[:,sv>1e-8]; assert Vr.shape[1]==36
c6r=Vr.conj().T@C6@Vr; cpr=Vr.conj().T@Cp@Vr; cbr=Vr.conj().T@CB@Vr
w,v=np.linalg.eigh(c6r+0.1*cbr)
print("R-only Sym^2(C^8): (C6,CB) eigen, <Cp>, Cp variance on each state (nonzero variance = compression, not eigenvalue)")
seen={}
for k in range(36):
    x=Vr@v[:,k]; t=(round((x.conj()@C6@x).real,4),round((x.conj()@CB@x).real,4))
    m=(x.conj()@Cp@x).real; var=(x.conj()@Cp@Cp@x).real-m*m
    seen.setdefault(t,[]).append((round(m,4),round(var,4)))
for t,l in seen.items(): print("   ",t,len(l),sorted(set(l)))
# Theorem 5.7 dominance differences
dec=np.array([9,0,8,12]); s10=np.array([5,0,0,4]); s126=np.array([5,0,0,20]); sRR=np.array([5,0,0,12])
A10=np.array([0,3,3,6]); C126=np.array([8,3,3,14]); B120=np.array([0,3,3,18]); D120=np.array([8,3,3,10])
print("dec-s10",dec-s10,"dec-sRR",dec-sRR,"dec-s126",dec-s126,"C126-A10",C126-A10)
print("w=(0,0,0,1): dec",dec[3],"s126",s126[3],"s10",s10[3],"(iv)",C126[3]-A10[3])
wm=np.array([-1,-1,-1,1.2]); print("w=(-1,-1,-1,1.2): dec-s10",wm@(dec-s10),"dec-s126",wm@(dec-s126),"dec-sRR",wm@(dec-sRR),"(iv)",wm@(C126-A10))
# Prop 5.9 quick random test of the stated inequalities (linear, w<=0)
rng=np.random.default_rng(7); bad=0; feas=0
for _ in range(400000):
    aw=rng.exponential(size=4)*rng.choice([1,0.1,3],size=4); w=-aw
    order=(w@dec<w@s10) and (w@dec<w@s126)
    mA,mB,mC,mD=w@A10,w@B120,w@C126,w@D120
    iv=(min(mA,mB)<min(mC,mD))
    both=order and iv
    pred=(2*aw[0]<aw[3]<aw[2]+0.5*aw[0])
    feas+=both; bad+=(both!=pred)
    if both and not (mB<mA): bad+=1
print("Prop 5.9(a): feasible",feas,"mismatches",bad)
bad=0; feas=0
for _ in range(400000):
    aw=rng.exponential(size=4)*rng.choice([1,0.1,3],size=4); w=-aw; a1,a15=rng.uniform(size=2)
    order=(w@dec<w@s10) and (w@dec<w@s126)
    c1=np.array([0,3,3,6+12*a1]); c15=np.array([8,3,3,14-4*a15])
    both=order and (w@c15>w@c1); kap=12*a1+4*a15-8
    pred=(kap>0) and (aw[3]*kap>8*aw[0]) and (aw[3]<aw[2]+0.5*aw[0])
    feas+=both; bad+=(both!=pred)
print("Prop 5.9(b): feasible",feas,"mismatches",bad)
