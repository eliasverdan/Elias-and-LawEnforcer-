"""Classicality screen check (30 Oct 2026).
Carrier H in Sym^2(C^8), C^8 = C^4 (x) C^2, G = SU(4) x SU(2) acting H -> X H + H X^T.
Computes |mu_G|^2/|H|^4 (moment-map norm; Kirwan-Ness function) and the G-variance
Delta = sum_a <X_a^2> - sum_a <X_a>^2 for: D5 (rank-one product), E (rank-one maximally
entangled), S6 (highest weight of (6,1)), and the global max/min over unit H (random restarts).
Weights w4, w2 multiply the su(4) and su(2) parts (tr T_a T_b = delta/2)."""
import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(1)
def gm(n):
    out=[]
    for i in range(n):
        for j in range(i+1,n):
            M=np.zeros((n,n),complex);M[i,j]=M[j,i]=.5;out.append(M)
            M=np.zeros((n,n),complex);M[i,j]=-.5j;M[j,i]=.5j;out.append(M)
    for k in range(1,n):
        d=np.zeros(n);d[:k]=1;d[k]=-k;out.append(np.diag(d)/np.sqrt(2*k*(k+1)))
    return out
I4,I2=np.eye(4),np.eye(2)
G4=[np.kron(t,I2) for t in gm(4)]; G2=[np.kron(I4,t) for t in gm(2)]
def act(X,H): return X@H+H@X.T
def ip(A,B): return np.vdot(A,B)
def stats(H,w4,w2):
    H=H/np.linalg.norm(H); mu2=0; var=0
    for w,Gs in ((w4,G4),(w2,G2)):
        for X in Gs:
            m=ip(H,act(X,H)).real; q=ip(act(X,H),act(X,H)).real
            mu2+=w*m*m; var+=w*(q-m*m)
    return mu2,var
e=np.eye(4);f=np.eye(2)
v5=np.kron(e[0],f[0]); vE=(np.kron(e[0],f[0])+np.kron(e[1],f[1]))/np.sqrt(2)
D5=np.outer(v5,v5); E=np.outer(vE,vE)
eps=np.array([[0,1],[-1,0]]); A=np.outer(e[0],e[1])-np.outer(e[1],e[0]); S6=np.kron(A,eps)
def sym(x):
    M=(x[:64]+1j*x[64:]).reshape(8,8); return M+M.T
for w4,w2 in ((1,1),(1,0.2),(1,5)):
    print(f"w4={w4} w2={w2}")
    for name,H in (("D5",D5),("E",E),("S6",S6)):
        print("  %-3s |mu|^2=%.4f  var=%.4f"%((name,)+stats(H,w4,w2)))
    best=-1;worst=9
    for t in range(12):
        x=rng.normal(size=128)
        r=minimize(lambda x:-stats(sym(x),w4,w2)[0],x,method="BFGS");best=max(best,-r.fun)
        r=minimize(lambda x:stats(sym(x),w4,w2)[0],x,method="BFGS");worst=min(worst,r.fun)
    print("  global max |mu|^2 over unit Sym^2: %.4f ; global min: %.2e"%(best,worst))
    # max over rank one only: Schmidt angle scan
    for th in (0,0.3,0.6,np.pi/4):
        v=np.cos(th)*np.kron(e[0],f[0])+np.sin(th)*np.kron(e[1],f[1])
        print("   rank-one theta=%.2f |mu|^2=%.4f"%(th,stats(np.outer(v,v),w4,w2)[0]))
