# Referee T3: channel Casimir vectors (C6, C_L, C_R, Cp) on Sym^2(16) and Lambda^2(16) of so(10), built from Cl(10).
import numpy as np, itertools
np.set_printoptions(precision=4, suppress=True)
s=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]])]; I2=np.eye(2)
def kron(*a):
    r=np.eye(1)
    for x in a: r=np.kron(r,x)
    return r
g=[]
for k in range(5):
    g.append(kron(*([s[2]]*k+[s[0]]+[I2]*(4-k)))); g.append(kron(*([s[2]]*k+[s[1]]+[I2]*(4-k))))
chi=np.eye(32)
for x in g: chi=chi@x
chi=chi*(1j)**(-5)  # chirality, squares to 1
w,v=np.linalg.eigh((chi+chi.conj().T)/2); P=v[:,w>0]; assert P.shape[1]==16
M={(i,j):P.conj().T@(0.25*(g[i]@g[j]-g[j]@g[i]))@P for i in range(10) for j in range(10) if i<j}
def cas(pairs,ops=M): return -sum(ops[p]@ops[p] for p in pairs)
six=[(i,j) for i in range(6) for j in range(i+1,6)]
four=[(i,j) for i in range(6,10) for j in range(i+1,10)]
allp=list(M)
def m(a,b): return M[(a,b)] if a<b else -M[(b,a)]
a0,a1,a2,a3=6,7,8,9
A=[0.5*(m(a1,a2)+m(a0,a3)),0.5*(m(a2,a0)+m(a1,a3)),0.5*(m(a0,a1)+m(a2,a3))]
B=[0.5*(m(a1,a2)-m(a0,a3)),0.5*(m(a2,a0)-m(a1,a3)),0.5*(m(a0,a1)-m(a2,a3))]
# check su(2) x su(2)
for X in A:
    for Y in B: assert np.allclose(X@Y,Y@X)
def two(O): return np.kron(O,np.eye(16))+np.kron(np.eye(16),O)
SW=np.zeros((256,256))
for i in range(16):
    for j in range(16): SW[i*16+j,j*16+i]=1
def sub(sign):
    w,v=np.linalg.eigh((np.eye(256)+sign*SW)/2); return v[:,w>0.5]
def ops_on(Q):
    L2=lambda O: Q.conj().T@two(O)@Q
    tot=-sum(L2(M[p])@L2(M[p]) for p in allp)
    C6=-sum(L2(M[p])@L2(M[p]) for p in six)
    CL=4*(-sum(L2(X)@L2(X) for X in A)); CR=4*(-sum(L2(X)@L2(X) for X in B))
    Cp=tot-C6-(CL+CR)/2
    return C6,CL,CR,Cp,tot
for name,sg in [("Sym2(16)",1),("Lambda2(16)",-1)]:
    Q=sub(sg); C6,CL,CR,Cp,tot=ops_on(Q)
    rng=np.random.default_rng(1); c=rng.normal(size=5)
    H=c[0]*C6+c[1]*CL+c[2]*CR+c[3]*Cp+c[4]*tot; H=(H+H.conj().T)/2
    ev,U=np.linalg.eigh(H)
    groups=[]
    for k,e in enumerate(ev):
        if groups and abs(e-groups[-1][0])<1e-6: groups[-1][1].append(k)
        else: groups.append([e,[k]])
    print(name, Q.shape[1])
    for e,ks in groups:
        Uk=U[:,ks]; vec=[np.real(np.trace(Uk.conj().T@O@Uk))/len(ks) for O in (C6,CL,CR,Cp,tot)]
        print("  dim %3d  (C6,CL,CR,Cp)=(%5.2f,%5.2f,%5.2f,%5.2f)  total %5.2f"%(len(ks),*vec))
# R-only Majorana sextet compression: Sym^2 of the su(2)_L-singlet half of 16
Q=sub(1); C6,CL,CR,Cp,tot=ops_on(Q)
wL,vL=np.linalg.eigh(np.real_if_close(4*(-sum(X@X for X in A)))); PR16=vL[:,np.abs(wL)<1e-8]  # CL=0 half: (4b,1,2)
QR=Q.conj().T@np.kron(PR16,PR16); u_,s_,_=np.linalg.svd(QR,full_matrices=False); QR=u_[:,s_>1e-8]  # Sym^2 of R-half inside Sym2 basis
w6,v6=np.linalg.eigh(QR.conj().T@C6@QR); S=QR@v6[:,np.abs(w6-5)<1e-6]
print("R-only sextet dim",S.shape[1]," <Cp> =",np.real(np.trace(S.conj().T@Cp@S))/S.shape[1])
print("R-half Sym2 dim",QR.shape[1])
# Dominance and monotone-rule tests
V={"dec(10,1,3)":(9,0,8,12),"sexRR":(5,0,0,12),"sex10":(5,0,0,4),"sex126":(5,0,0,20),
   "bid10":(0,3,3,6),"b15_126":(8,3,3,14),"bid120":(0,3,3,18),"b15_120":(8,3,3,10)}
V={k:np.array(x,float) for k,x in V.items()}
dom=lambda a,b: bool(np.all(V[a]>=V[b]))
for a,b in [("dec(10,1,3)","sexRR"),("dec(10,1,3)","sex10"),("dec(10,1,3)","sex126"),("b15_126","bid10"),
            ("b15_120","bid10"),("b15_120","bid120"),("b15_126","bid120")]:
    print("dominates",a,b,dom(a,b))
rng=np.random.default_rng(7); bad=0
for t in range(200000):
    wv=rng.normal(size=4)
    if np.all(wv>=0) or np.all(wv<=0):
        f=lambda k: V[k]@wv
        okord=f("dec(10,1,3)")<min(f("sex10"),f("sex126"))   # parity-complete: decuplet below every sextet
        okordR=f("dec(10,1,3)")<f("sexRR")
        okiv=f("b15_126")>f("bid10")
        if (okord or okordR) and okiv: bad+=1
print("one-signed linear counterexamples:",bad)
# nonlinear monotone: random f = sum c_i phi_i(x_i) + c * prod-like increasing
cnt=0
for t in range(20000):
    c=rng.random(4); p=rng.random(4)*3+0.2
    f=lambda k: np.sum(c*V[k]**p)+rng.random()*0  # increasing
    if f("dec(10,1,3)")<f("sex10"): cnt+=1
print("nonlinear increasing rules with dec<sex10:",cnt)
w=np.array([-1,-1,-1,1.2]); print("(-1,-1,-1,1.2): dec-sex10",V["dec(10,1,3)"]@w-V["sex10"]@w,"dec-sexRR",V["dec(10,1,3)"]@w-V["sexRR"]@w,"b15-bid",V["b15_126"]@w-V["bid10"]@w)
a,b=0.37,0.81; w=np.array([b-a,b-a,b-a,a+b])
print("DT add-on, a=%.2f b=%.2f: iv=%.4f (8b=%.4f); sex126-dec=%.4f sex10-dec=%.4f sexRR-dec=%.4f (8a=%.4f)"%(a,b,(V["b15_126"]-V["bid10"])@w,8*b,(V["sex126"]-V["dec(10,1,3)"])@w,(V["sex10"]-V["dec(10,1,3)"])@w,(V["sexRR"]-V["dec(10,1,3)"])@w,8*a))
