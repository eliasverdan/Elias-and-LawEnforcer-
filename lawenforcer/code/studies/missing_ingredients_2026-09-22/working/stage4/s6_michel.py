"""S6 (P5): Michel-type principles on the LINEAR Majorana arena Sym^2(C^8) = (10,1,3) + (6,1,1) (real dim 72).
For a battery of 'inert' candidate vacua compute
  - the Lie stabiliser in PS (Michel-Radicati 'maximal little group' ranking),
  - Michel isolation: dimension of the stabiliser-fixed part of the normal slice in the unit sphere (0 = isolated in its
    stratum = critical for EVERY PS-invariant smooth potential, Michel 1971),
  - the NCG commutant {a in A_PS : [D(H), pi(a)] = 0} (the algebra-maximality ranking behind D5),
  - Fix(K) dimension (K-invariant Majorana directions = what the residual symmetry allows radiatively; 't Hooft naturalness).
Conventions and the fixed-slice routine follow stage3/o1_orbits.py (H -> g H g^T, g in SU(4) x SU(2)_R; SU(2)_L adds 3).
"""
from p_common import *
IU = np.triu_indices(8)
WT = np.where(IU[0] == IU[1], 1.0, np.sqrt(2.0))
def rH(H): u = H[IU]*WT; return np.concatenate([u.real, u.imag])
def cH(v):
    u = (v[:36] + 1j*v[36:])/WT
    H = np.zeros((8, 8), complex); H[IU] = u; H = H + H.T - np.diag(np.diag(H)); return H
def actH(k, H): t = GEN8[k]; return -1j*(t @ H + H @ t.T)
def stab_fixed(H):
    v = rH(H); n = len(v)
    M = np.array([rH(actH(k, H)) for k in range(18)]).T
    U, s, Vt = np.linalg.svd(M)
    rank = int(np.sum(s > 1e-9*max(1, s.max())))
    stab = Vt[rank:].T
    B = np.column_stack([U[:, :rank], v/np.linalg.norm(v)]); Qb, _ = np.linalg.qr(B)
    Pn = np.eye(n) - Qb @ Qb.T
    if stab.shape[1] == 0:
        return 18 - rank, int(np.linalg.matrix_rank(Pn, tol=1e-8)), n
    mats = []
    for cvec in stab.T:
        L = np.zeros((n, n))
        for j in range(n):
            e = np.zeros(n); e[j] = 1
            L[:, j] = rH(sum(cvec[k]*actH(k, cH(e)) for k in range(18)))
        mats.append(L)
    K = np.vstack(mats); _, sk, Vk = np.linalg.svd(K)
    rk = int(np.sum(sk > 1e-9*max(1, sk.max())))
    F = Vk[rk:].T
    return 18 - rank, int(np.linalg.matrix_rank(Pn @ F, tol=1e-8)) if F.shape[1] else 0, F.shape[1]
def P6(H):
    Ht = H.reshape(4, 2, 4, 2); return ((Ht - Ht.transpose(2, 1, 0, 3))/2).reshape(8, 8)
def kron(a, b): return np.kron(a, b).astype(complex)
def composite(X): return np.einsum('ja,ib->iajb', X, X).reshape(8, 8)
eps = np.array([[0, 1], [-1, 0]], complex)
up = np.outer(f2[UP], f2[UP]); one2 = np.eye(2); gen2 = np.diag([1, 0.5])
Cl = {'lep': np.diag([0, 0, 0, 1.]), 'q1': np.diag([1., 0, 0, 0]), 'P2': np.diag([1., 1, 0, 0]), 'P3q': np.diag([1., 1, 1, 0]),
      '1_4': np.eye(4), 'P2(q1,lep)': np.diag([1., 0, 0, 1])}
cands = {}
for cn, C in Cl.items():
    for wn, W in (('null r r^T', up), ('real 1_2', one2), ('generic diag(1,.5)', gen2)):
        cands['(10,1,3): %-10s x %s' % (cn, wn)] = kron(C, W)
m_null = np.zeros((4, 4), complex); m_null[0, 1], m_null[1, 0] = 1, -1
m_real = np.zeros((4, 4), complex); m_real[0, 1], m_real[1, 0], m_real[2, 3], m_real[3, 2] = 1, -1, 1, -1
cands['(6,1,1): null e1^e2 x eps'] = np.kron(m_null, eps)
cands['(6,1,1): real e12+e34 x eps'] = np.kron(m_real, eps)
z_ent = (vecZ(np.outer(e4[LEP], f2[UP])) + vecZ(np.outer(e4[0], f2[DN])))/np.sqrt(2)
cands['rank-one entangled w w^T (max)'] = np.outer(z_ent, z_ent)
cands['cone max-spread H(X)'] = composite(np.outer(e4[LEP], f2[UP]) + np.outer(e4[2], f2[DN]) + 0j)
cands['SM + 0.5 null sextet (e1^e2 x eps)'] = kron(Cl['lep'], up) + 0.5*np.kron(m_null, eps)
cands['CFL-like sum_I (e_I f_I)^2 on 2x2 block'] = kron(np.diag([1., 0, 0, 0]), up) + kron(np.diag([0, 0, 0, 1.]), np.outer(f2[DN], f2[DN]))
print("%-50s  PSstab  fixedSlice  dimFix(K)  NCGcomm  sextetFrac   isolated?" % 'candidate (normalised)')
rows = []
for nm, H in cands.items():
    H = H/np.linalg.norm(H)
    sd, fx, dF = stab_fixed(H)
    nc = len(comm_basis(D_of(H)))
    rows.append((nm, sd+3, fx, dF, nc))
    print("%-50s  %4d    %4d        %4d      %4d     %.3f       %s" % (nm, sd+3, fx, dF, nc, np.linalg.norm(P6(H))**2, 'ISOLATED' if fx == 0 else ''))
iso = [r for r in rows if r[2] == 0]
print("\nIsolated (Michel-critical for every invariant potential):", [r[0] for r in iso])
print("Max Lie stabiliser:", max(rows, key=lambda r: r[1])[:2], "  Max NCG commutant (nonzero H):", max(rows, key=lambda r: r[4])[0::4])
