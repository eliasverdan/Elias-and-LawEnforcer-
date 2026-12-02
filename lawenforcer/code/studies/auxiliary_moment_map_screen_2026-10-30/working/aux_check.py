"""Auxiliary moment-map screen (30 Oct 2026).
Spin(6,4) on the 16 via Cl(10). Compact k = so(6)+so(4) (anti-Hermitian Sigma_ij), non-compact p = (6,4)
directions realised as i*Sigma_ij (Hermitian). Checks:
 (1) p maps C^8=(4,2,1) to (4b,1,2): P8 X_p P8 = 0, so mu_p == 0 on C^8 and on Sym^2(C^8).
 (2) eliminating an auxiliary D^a with Killing metric eta gives V = (g^2/2) mu^T eta^{-1} mu
     = (g^2/2)(|mu_k|^2 - |mu_p|^2) (signs: + on k, - on p), here evaluated on Sym^2(C^8): = +|mu_k|^2 only.
 (3) on the full 16 (outside the carrier) the signed form takes negative values -> quartic unbounded below.
"""
import numpy as np, itertools
from scipy.optimize import minimize
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1]).astype(complex); I2=np.eye(2)
def kr(*a):
    out=np.eye(1)
    for x in a: out=np.kron(out,x)
    return out
g=[]
for k in range(5):
    g.append(kr(*([sz]*k+[sx]+[I2]*(4-k)))); g.append(kr(*([sz]*k+[sy]+[I2]*(4-k))))
G5=np.eye(32,dtype=complex)
for x in g: G5=G5@x
G5=G5*(1j)**(-5) if np.allclose((G5*(1j)**(-5))@(G5*(1j)**(-5)),np.eye(32)) else G5
w,v=np.linalg.eigh((G5+G5.conj().T)/2); S16=v[:,w>0]       # one chirality, 16-dim
def red(X): return S16.conj().T@X@S16
Sig=lambda i,j: 0.25*(g[i]@g[j]-g[j]@g[i])
comp=[red(Sig(i,j)) for i,j in itertools.combinations(range(10),2) if (i<6)==(j<6)]
nonc=[red(1j*Sig(i,j)) for i in range(6) for j in range(6,10)]
print("dim k, p:",len(comp),len(nonc), " k anti-Herm:",all(np.allclose(X,-X.conj().T) for X in comp),
      " p Herm:",all(np.allclose(X,X.conj().T) for X in nonc))
G4=red(g[6]@g[7]@g[8]@g[9]); w,v=np.linalg.eigh((G4+G4.conj().T)/2); P8=v[:,w>0]
print("C^8 dim:",P8.shape[1])
print("(1) max |P8^+ X_p P8| =",max(np.abs(P8.conj().T@X@P8).max() for X in nonc))
print("    max |P8^+ X_k Q8| (k preserves C^8) =",max(np.abs(P8.conj().T@X@v[:,w<0]).max() for X in comp))
# moment maps with Hermitian generators: k -> i*X (Hermitian), p -> X
Hk=[1j*X for X in comp]; Hp=nonc
def V(psi):  # Killing-signed (k:+, p:-), unit normalised
    psi=psi/np.linalg.norm(psi)
    return sum(np.vdot(psi,X@psi).real**2 for X in Hk)-sum(np.vdot(psi,X@psi).real**2 for X in Hp)
# (2) on Sym^2(C^8): the p-part. Act on symmetric 8x8 H via X H + H X^T in the 16x16 picture
def mu_sym(Hm,Xs):
    return [np.vdot(Hm,X@Hm+Hm@X.T).real for X in Xs]
rng=np.random.default_rng(0); mx=0
for t in range(200):
    a=rng.normal(size=(8,8))+1j*rng.normal(size=(8,8)); a=a+a.T; Hm=P8@a@P8.T; Hm/=np.linalg.norm(Hm)
    mx=max(mx,max(abs(m) for m in mu_sym(Hm,Hp)))
print("(2) max |mu_p| over 200 random Sym^2(C^8) states:",mx)
# (3) signed form on the 16 (vector level)
c8=P8[:,0]; print("(3) V at a C^8 vector (k-part only):",round(V(c8),4))
best=min(minimize(lambda x:V(x[:16]+1j*x[16:]),rng.normal(size=32)).fun for _ in range(10))
print("    min of Killing-signed V over unit 16:",round(best,4),"(negative => -|phi|^4 direction)")
