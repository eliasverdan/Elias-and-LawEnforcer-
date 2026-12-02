import numpy as np
rng=np.random.default_rng(1)
def rand_O(m,det):
    Q,R=np.linalg.qr(rng.normal(size=(m,m))); Q=Q@np.diag(np.sign(np.diag(R)))
    if np.sign(np.linalg.det(Q))!=det: Q[:,0]*=-1
    return Q
# 1. orientation-reversing isometries of S^n (det=-1 in O(n+1)) : free (no eigenvalue +1) possible?
for n in range(1,9):
    free=0
    for _ in range(4000):
        Q=rand_O(n+1,-1); ev=np.linalg.eigvals(Q)
        if np.min(np.abs(ev-1))>1e-6: free+=1
    print(f"S^{n}: orientation-reversing isometries with no fixed point: {free}/4000 random samples"
          + ("   (-I qualifies)" if n%2==0 else "   (odd n: always a fixed point -> no non-orientable round quotient)"))
# 2. free involutions of S^4 in O(5): involution = diag(+-1) up to conjugation; free iff no +1
import itertools
fr=[s for s in itertools.product([1,-1],repeat=5) if 1 not in s]
print("free isometric involutions of S^4 (signatures):",fr,"-> only -I")
# 3. Euclidean on-shell actions (G=1, Lambda=1): I=-(Lambda/8 pi G) Vol, Vol(S^4, r^2=3/Lambda)=24 pi^2/Lambda^2
VolS4=24*np.pi**2; I_S4=-VolS4/(8*np.pi); print(f"I(S^4) = {I_S4:.4f} (= -3pi = {-3*np.pi:.4f}),  I(RP^4) = {I_S4/2:.4f}")
