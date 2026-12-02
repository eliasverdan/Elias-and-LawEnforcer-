import os
os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(5)
sig=[np.array([[0,1],[1,0]],complex)/2,np.array([[0,-1j],[1j,0]])/2,np.array([[1,0],[0,-1]],complex)/2]
def trM4_bid(P,gL,gR):
    d=[gL*(s@P) for s in sig]+[-gR*(P@s) for s in sig]
    v=np.array([q.ravel() for q in d]); M2=2*np.real(v.conj()@v.T)
    return np.sum(M2**2), np.sort(np.linalg.eigvalsh(M2))
def f(z,gL,gR):
    P=(z[:4]+1j*z[4:]).reshape(2,2); P=P/np.linalg.norm(P)
    return -trM4_bid(P,gL,gR)[0]
for gL,gR in [(1,1),(0.541,0.541),(1,1.3)]:
    best=0
    for _ in range(40):
        r=minimize(f,rng.normal(size=8),args=(gL,gR),method='BFGS')
        best=max(best,-r.fun)
    y=gR**2
    print(f"gL={gL} gR={gR}: max trM4 on bidoublet = {best:.6f} ; 3y^2 = {3*y*y:.6f} ; (gL^2+gR^2)^2*3/4 = {0.75*(gL**2+gR**2)**2:.6f}")
Pu=np.eye(2,dtype=complex)/np.sqrt(2); P1=np.array([[1,0],[0,0]],complex)
print("Phi~1 :",trM4_bid(Pu,1,1)); print("diag(1,0):",trM4_bid(P1,1,1))
