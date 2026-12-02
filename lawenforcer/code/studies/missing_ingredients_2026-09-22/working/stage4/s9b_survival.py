"""S9b: survival-hypothesis count on the line arena (phi = 0): the unbroken group K = stab(z z^T) in su4+su2R; the K-invariant
Majorana bilinears Sym^2(C^8)^K; the span of their ranges = right-handed states whose Majorana mass is symmetry-allowed.
Random lines by Schmidt ratio."""
from p_common import *
rng = np.random.default_rng(12)
Sbasis = []
for i in range(8):
    for j in range(i, 8):
        E = np.zeros((8, 8), complex); E[i, j] = 1; E[j, i] = 1; Sbasis.append(E)
def invariants(z):
    M = np.array([np.concatenate([(t @ z).real, (t @ z).imag]) for t in GEN8]).T
    U, s, Vt = np.linalg.svd(M); r = int(np.sum(s > 1e-9*max(1, s.max()))); Sb = Vt[r:]
    ops = [sum(c[k]*GEN8[k] for k in range(18)) for c in Sb]
    basis = Sbasis + [1j*E for E in Sbasis]
    cols = [np.concatenate([np.concatenate([(X @ E + E @ X.T).real.ravel(), (X @ E + E @ X.T).imag.ravel()]) for X in ops]) for E in basis]
    Mm = np.array(cols).T
    U, s, Vt = np.linalg.svd(Mm); r = int(np.sum(s > 1e-9*max(1, s.max())))
    null = Vt[r:]
    Hs = [sum(v[k]*basis[k] for k in range(72)) for v in null]
    return len(ops), Hs
for nm, Z in (('product', np.outer(e4[LEP], f2[UP])),
              ('Schmidt ratio 0.1', np.outer(e4[LEP], f2[UP]) + 0.1*np.outer(e4[0], f2[DN])),
              ('Schmidt ratio 0.5', np.outer(e4[LEP], f2[UP]) + 0.5*np.outer(e4[0], f2[DN])),
              ('Schmidt ratio 1 (max)', np.outer(e4[LEP], f2[UP]) + np.outer(e4[0], f2[DN])),
              ('random entangled', rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2)))):
    z = vecZ(Z.astype(complex)); z /= np.linalg.norm(z)
    nK, Hs = invariants(z)
    R = np.hstack(Hs) if Hs else np.zeros((8, 1))
    rng_dim = np.linalg.matrix_rank(R, tol=1e-8)
    print("%-22s dim K = %2d   real dim Sym^2(C^8)^K = %d (complex %.1f)   states with symmetry-allowed Majorana mass: %d of 8"
          % (nm, nK, len(Hs), len(Hs)/2, rng_dim))
