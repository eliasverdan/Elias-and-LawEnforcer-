import numpy as np
rng = np.random.default_rng(7)
s0=np.eye(2);s1=np.array([[0,1],[1,0]],complex);s2=np.array([[0,-1j],[1j,0]]);s3=np.diag([1.,-1]).astype(complex)
def K(*m):
    r=np.eye(1)
    for x in m: r=np.kron(r,x)
    return r
# 10 Hermitian anticommuting gammas on C^32 (Jordan-Wigner), then make 4 of them anti-Hermitian
H=[]
for k in range(5):
    pre=[s3]*k; post=[s0]*(4-k)
    H.append(K(*(pre+[s1]+post))); H.append(K(*(pre+[s2]+post)))
# random unitary change of basis to be independent of any normal form
X=rng.normal(size=(32,32))+1j*rng.normal(size=(32,32)); Uq,_=np.linalg.qr(X)
G=[Uq@h@Uq.conj().T for h in H[:6]]+[1j*Uq@h@Uq.conj().T for h in H[6:]]
I=np.eye(32)
for a in range(10):
    for b in range(10):
        t=G[a]@G[b]+G[b]@G[a]; e=(1 if a<6 else -1)*2*I if a==b else 0*I
        assert np.allclose(t,e)
P6=1j*np.linalg.multi_dot(G[:6]); P4=np.linalg.multi_dot(G[6:])
chip,chim=P6,P4; gF=chip@chim
assert np.allclose(gF,1j*np.linalg.multi_dot(G))
# antilinear intertwiners J=C K: C conj(G) = eta G C
def interp(eta):
    rows=[np.kron(np.eye(32),Gk)-eta*np.kron(np.conj(Gk).T,np.eye(32)) for Gk in G]  # vec(G C) - eta vec(C conj G)
    A=np.vstack(rows)
    # vec convention: vec(A X B) = (B^T kron A) vec X (column-major)
    rows=[np.kron(np.eye(32),Gk)-eta*np.kron(np.conj(Gk).T,np.eye(32)) for Gk in G]
    u,s,vh=np.linalg.svd(np.vstack([np.kron(np.eye(32),Gk) - eta*np.kron(np.conj(Gk).T,np.eye(32)) for Gk in G]))
    return s[-3:], vh[-1].conj()
def solve(eta):
    # want G C = eta C conj(G)  <=>  C conj(G) C^-1 = eta G ... use J G J^-1 = C conj(G) C^-1 = eta G -> C conj(G) = eta G C
    M=np.vstack([np.kron(np.conj(Gk).T,np.eye(32)) - eta*np.kron(np.eye(32),Gk) for Gk in G])
    u,s,vh=np.linalg.svd(M)
    C=vh[-1].conj().reshape(32,32,order='F')
    Uu,ss,Vv=np.linalg.svd(C); C=Uu@Vv
    return C,s[-2:]
Cp,sp=solve(+1); Cm,sm=solve(-1)
print('null sv (one-dim each):',sp,sm)
for C,eta in ((Cp,1),(Cm,-1)):
    for Gk in G: assert np.allclose(C@np.conj(Gk)@C.conj().T, eta*Gk)
print('J+^2 sign',np.round((Cp@np.conj(Cp))[0,0],6),' J-^2 sign',np.round((Cm@np.conj(Cm))[0,0],6))
def sgn(C,X):
    Y=C@np.conj(X)@C.conj().T
    return 1 if np.allclose(Y,X) else (-1 if np.allclose(Y,-X) else 0)
print('J+ vs chip,chim,gF:',[sgn(Cp,x) for x in (chip,chim,gF)],' J-:',[sgn(Cm,x) for x in (chip,chim,gF)])
# menus: real-linear conditions on D in M_32(C)
def realbasis_constraints(C,beta):
    n=32*32*2
    def ops(v):
        D=(v[:1024]+1j*v[1024:]).reshape(32,32)
        r1=gF@D+D@gF
        r2=C@np.conj(D)@C.conj().T-D
        r3=beta@D.conj().T@beta-D
        return np.concatenate([np.r_[x.real.ravel(),x.imag.ravel()] for x in (r1,r2,r3)])
    A=np.array([ops(e) for e in np.eye(n)]).T
    return A
def nullsp(A,tol=1e-8):
    u,s,vh=np.linalg.svd(A); r=(s>tol).sum(); return vh[r:]
res={}
for jn,C in (('J+',Cp),('J-',Cm)):
    for bn,b in (('1',I),('gF',gF),('chip',chip),('chim',chim)):
        N=nullsp(realbasis_constraints(C,b))
        Ds=[(v[:1024]+1j*v[1024:]).reshape(32,32) for v in N]
        # Hermitian part dim: menu closed under adjoint; dim of {D: D=D^dag}
        hv=np.array([np.r_[(D-D.conj().T).real.ravel(),(D-D.conj().T).imag.ravel()] for D in Ds]).T
        sh=np.linalg.svd(hv,compute_uv=False); herm=len(Ds)-(sh>1e-8).sum()
        res[(jn,bn)]=(len(Ds),herm,Ds)
        print(jn,bn,'menu',len(Ds),'herm',herm)
# P1 check: random element of each menu, shells
I4=np.eye(4)
g0=K(s1,s0); gm=[g0]+[1j*K(s2,s) for s in (s1,s2,s3)]
chiM=-1j*np.linalg.multi_dot(gm)
chit=np.kron(chiM,gF); w,V=np.linalg.eigh(chit); Bp=V[:,w>0]
def shells(DF):
    T=Bp.conj().T@np.kron(g0@chiM,DF)@Bp
    return np.linalg.eigvals(T)
for key,(d,h,Ds) in res.items():
    c=rng.normal(size=len(Ds)); D=sum(ci*Di for ci,Di in zip(c,Ds))
    ev=shells(D); print(key,'max|Im shell| of random element =',np.round(np.abs(ev.imag).max(),4))
# neutrino closed forms (Prop 6.4)
for mD,MR in ((0.25,0.05),(0.25,0.7),(0.25,20.)):
    DE=np.array([[0,mD,0,0],[mD,0,0,MR],[0,0,0,mD],[0,MR,mD,0]],float)
    DF=np.diag([1,-1,1,-1])@DE
    lam=np.sort_complex(np.linalg.eigvals(DF@DF))
    pred=np.sort_complex(np.array([((MR+s*np.sqrt(complex(MR**2-4*mD**2)))/2)**2 for s in (1,-1)]*2))
    see=np.sort(np.abs(np.linalg.eigvals(DE))); sp_=np.sort([(np.sqrt(MR**2+4*mD**2)+s*MR)/2 for s in (1,-1)]*2)
    print('nu',mD,MR,np.allclose(lam,pred),np.allclose(see,sp_))
# Thm 7.1(h)
DE=res[('J+','1')][2]; c=rng.normal(size=len(DE)); DE=sum(ci*Di for ci,Di in zip(c,DE))
V=(I+1j*gF)/np.sqrt(2)
print('V iDE V^dag = -gF DE:',np.allclose(V@(1j*DE)@V.conj().T,-gF@DE), ' V J- inv:',np.allclose(Cm@np.conj(V)@Cm.conj().T,V))
# mixed element of (J+,chim) menu: Hermitian (Majorana) + antiHermitian (Dirac): is T normal?
d,h,Ds=res[('J+','chim')]
Hm=[D for D in Ds]; c=rng.normal(size=len(Ds)); D=sum(ci*Di for ci,Di in zip(c,Ds))
T=Bp.conj().T@np.kron(g0@chiM,D)@Bp; print('mixed T normal?',np.allclose(T@T.conj().T,T.conj().T@T))
# KO table for p+q=10 via algebra type is analytic; skip.
