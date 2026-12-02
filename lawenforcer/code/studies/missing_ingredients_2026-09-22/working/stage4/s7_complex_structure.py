"""S7 (P6): complex-structure requirements.
 A. Positive-frequency complex structure of the finite fermion space: J_D = i sign(D_F) is defined iff ker D_F = 0
    (Ashtekar-Magnon / Wald type: a vacuum = a compatible complex structure on the real solution space).  Kernel dims for
    Majorana vacua, without and with a generic order-one-compatible (colour-diagonal) bidoublet.
 B. The framed-observer J: Q_J = 2 T3R - (3/2)(B-L) (Hermitian form of rho(J_l), Reading A thm:sm(ii)) on the R block.
    Which Q_J-eigenlines are pure?  (non-degenerate eigenvalue <=> Fock vacuum; degenerate eigenspaces contain entangled lines)
 C. Identified reading (PS acting on V): spatial SO(3) sits as spin 3/2 on colour (6 = 5 + 1) and the diagonal SU(2) on the
    weak doublets.  Is any Majorana line z z^T rotation invariant?  Which Sym^2 directions are?  (Lorentz invariance of the vacuum)
"""
from p_common import *
rng = np.random.default_rng(8)
def line(Z): z = vecZ(Z.astype(complex)); z = z/np.linalg.norm(z); return np.outer(z, z)
def composite(X): return np.einsum('ja,ib->iajb', X, X).reshape(8, 8)
def D_bidoublet(phis):
    A = np.zeros((16, 16), complex)
    for c in range(4):
        hh = np.block([[np.zeros((2, 2)), phis[c]], [dag(phis[c]), np.zeros((2, 2))]])
        P = np.zeros((4, 4)); P[c, c] = 1; A += np.kron(P, hh)
    return np.block([[A, np.zeros((16, 16))], [np.zeros((16, 16)), A.conj()]])
def kerdim(D): s = np.linalg.svd(D, compute_uv=False); return int(np.sum(s < 1e-9*max(1, s.max())))
print("A. dim ker D_F (32-dim H_F); J_D = i sign(D_F) exists iff 0")
vac = {'rank-one line (nu_R, D5)': line(np.outer(e4[LEP], f2[UP])),
       'Schmidt-two line': line(np.outer(e4[LEP], f2[UP]) + 0.4*np.outer(e4[0], f2[DN])),
       'cone max-spread (rank 4)': composite(np.outer(e4[LEP], f2[UP]) + np.outer(e4[2], f2[DN]) + 0j),
       '1_8 (rank 8)': np.eye(8, dtype=complex)}
phi_lep = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2)); phi_q = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2))
for nm, H in vac.items():
    D0 = D_of(H); D1 = D0 + D_bidoublet([phi_q, phi_q, phi_q, phi_lep])
    print("   %-28s Majorana only: %2d    + generic bidoublet: %2d" % (nm, kerdim(D0), kerdim(D1)))

print("\nB. Q_J = 2 T3R - (3/2)(B-L) on X = colour (q1,q2,q3,lep) x R-weak (up, down)")
T3R = np.array([0.5, -0.5]); BL = np.array([1/3, 1/3, 1/3, -1.0])
QJ = np.array([[2*T3R[a] - 1.5*BL[I] for a in range(2)] for I in range(4)])
print("   eigenvalues:\n", QJ)
vals, cnt = np.unique(np.round(QJ.ravel(), 6), return_counts=True)
for v, c in zip(vals, cnt):
    idx = np.argwhere(np.abs(QJ - v) < 1e-9)
    # most entangled unit vector in the eigenspace: equal superposition of entries with distinct colour AND distinct weak index
    Z = np.zeros((4, 2), complex)
    rows_used, cols_used = set(), set()
    for (I, a) in idx:
        if I not in rows_used and a not in cols_used:
            Z[I, a] = 1; rows_used.add(I); cols_used.add(a)
    sr = int(np.linalg.matrix_rank(Z, tol=1e-9))
    print("   Q_J = %+.2f  multiplicity %d  entries %s  -> max Schmidt rank of an eigenline: %d %s" % (
        v, c, [tuple(map(int, x)) for x in idx], sr, '(pure only)' if sr == 1 else '(contains entangled eigenlines)'))

print("\nC. identified reading: spatial so(3) on colour 4 = spin 3/2, weak 2_R = spin 1/2")
def spin_mats(j):
    m = np.arange(j, -j-1, -1); n = len(m)
    Jz = np.diag(m).astype(complex); Jp = np.zeros((n, n), complex)
    for k in range(1, n): Jp[k-1, k] = np.sqrt(j*(j+1) - m[k]*(m[k]+1))
    return [(Jp + dag(Jp))/2, (Jp - dag(Jp))/(2j), Jz]
S32 = spin_mats(1.5); S12 = spin_mats(0.5)
L = [np.kron(S32[k], np.eye(2)) + np.kron(np.eye(4), S12[k]) for k in range(3)]   # on C^8 = 4 (x) 2
# invariant vectors z (spin content of 3/2 x 1/2 = 2 + 1)
Mz = np.vstack([l for l in L]); sz = np.linalg.svd(Mz, compute_uv=False)
print("   rotation-invariant z in C^8: dim %d  (3/2 x 1/2 = 2 + 1: none)" % int(np.sum(sz < 1e-9)))
# invariant H in Sym^2(C^8): l H + H l^T = 0 (with the conjugate-free action g H g^T)
basis = []
for i in range(8):
    for j in range(i, 8):
        E = np.zeros((8, 8), complex); E[i, j] = E[j, i] = 1; basis.append(E)
Mh = np.array([np.concatenate([(l @ E + E @ l.T).ravel() for l in L]) for E in basis]).T
U, s, Vt = np.linalg.svd(Mh)
null = Vt[int(np.sum(s > 1e-9)):]
print("   rotation-invariant H in Sym^2(C^8): complex dim %d" % null.shape[0])
for v in null:
    H = sum(v[k]*basis[k] for k in range(len(basis)))
    sv = np.linalg.svd(H, compute_uv=False)
    Ht = H.reshape(4, 2, 4, 2); P6 = (Ht - Ht.transpose(2, 1, 0, 3))/2
    print("     invariant H: rank %d, singular values %s, sextet fraction %.3f" % (int(np.sum(sv > 1e-9)), np.round(sv/sv.max(), 3), np.linalg.norm(P6)**2/np.linalg.norm(H)**2))
print("   -> in the identified reading a Lorentz(rotation)-invariant vacuum needs a SPREAD Majorana matrix; every Majorana"
      " line (and in particular the D5 line) breaks spatial rotations.")
