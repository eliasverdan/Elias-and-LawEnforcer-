"""S9c: technical-naturalness ('t Hooft) / survival-hypothesis test.  After the Majorana line z condenses (phi = 0, SU(2)_L unbroken),
which fermion masses does the unbroken group K = stab(z z^T) (x SU(2)_L) still FORBID?
  right-handed carrier C^8 = C^4 (x) C^2_R: K-invariant Majorana matrices H in Sym^2(C^8); protected states = kernel of a GENERIC
  invariant H (random combination), i.e. states whose masslessness is symmetry-protected.
  left-handed carrier C^4 (x) C^2_L: SU(2)_L-invariant Majorana bilinears are (antisym colour) (x) eps_L, i.e. Lambda^2(C^4);
  K acts through its colour part.  Protected left states = kernel of a generic K-invariant element of Lambda^2(C^4) (x) eps_L.
"""
from p_common import *
rng = np.random.default_rng(13)
def stab_ops(z):
    M = np.array([np.concatenate([(t @ z).real, (t @ z).imag]) for t in GEN8]).T
    U, s, Vt = np.linalg.svd(M); r = int(np.sum(s > 1e-9*max(1, s.max())))
    return [sum(c[k]*GEN8[k] for k in range(18)) for c in Vt[r:]], [sum(c[k]*T4[k] for k in range(15)) for c in Vt[r:]]
def invariant_space(ops, basis, act):
    cols = [np.concatenate([np.concatenate([act(X, E).real.ravel(), act(X, E).imag.ravel()]) for X in ops]) for E in basis]
    Mm = np.array(cols).T
    U, s, Vt = np.linalg.svd(Mm); r = int(np.sum(s > 1e-9*max(1, s.max())))
    return [sum(v[k]*basis[k] for k in range(len(basis))) for v in Vt[r:]]
S8 = []
for i in range(8):
    for j in range(i, 8):
        E = np.zeros((8, 8), complex); E[i, j] = 1; E[j, i] = 1; S8.append(E); S8.append(1j*E)
L4 = []
for i in range(4):
    for j in range(i+1, 4):
        E = np.zeros((4, 4), complex); E[i, j] = 1; E[j, i] = -1; L4.append(E); L4.append(1j*E)
act_sym = lambda X, E: X @ E + E @ X.T
def kernel_dim(Mx): s = np.linalg.svd(Mx, compute_uv=False); return int(np.sum(s < 1e-8*max(1, s.max())))
print("line                   dim K(su4+su2R)  R-handed: invariant Majorana dim / protected massless (of 8)   L-handed (colour): invariant dim / protected (of 8)")
for nm, Z in (('product (D5)', np.outer(e4[LEP], f2[UP])),
              ('Schmidt ratio 0.1', np.outer(e4[LEP], f2[UP]) + 0.1*np.outer(e4[0], f2[DN])),
              ('Schmidt ratio 1 (max)', np.outer(e4[LEP], f2[UP]) + np.outer(e4[0], f2[DN])),
              ('random entangled', rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2)))):
    z = vecZ(Z.astype(complex)); z /= np.linalg.norm(z)
    ops8, ops4 = stab_ops(z)
    invR = invariant_space(ops8, S8, act_sym)
    HR = sum(rng.normal()*H for H in invR)
    # left-handed: colour part acts on C^4 in the conjugate rep of the R carrier's colour -> use -X^T (invariant dims unaffected)
    for sign, lab in ((1, 'same'), (-1, 'conj')):
        opsL = [X if sign == 1 else -X.conj() for X in ops4]
        invL = invariant_space(opsL, L4, act_sym)
        HL = sum(rng.normal()*H for H in invL) if invL else np.zeros((4, 4), complex)
        kL = kernel_dim(np.kron(HL, np.array([[0, 1], [-1, 0]])))
        if sign == 1: out = (len(invL)//2, kL)
        else: out2 = (len(invL)//2, kL)
    print("%-22s %2d               %d / %d                                                        %d / %d (same colour rep), %d / %d (conj)" %
          (nm, len(ops8), len(invR)//2, kernel_dim(HR), out[0], out[1], out2[0], out2[1]))
print("\n'protected' = kernel of a generic K-invariant Majorana matrix (states that K keeps exactly massless).")
