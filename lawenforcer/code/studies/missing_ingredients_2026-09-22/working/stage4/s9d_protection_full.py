"""S9d: technical-naturalness test with the ACCIDENTAL fermion number included.
Protected right-handed states = kernel of a generic Majorana matrix M in Sym^2(C^8) invariant under the unbroken group of the
vacuum H, computed (i) with K = stab_PS(H) (gauge only) and (ii) with K_F = stab of H in PS x U(1)_F (psi_R -> e^{i a} psi_R,
H -> e^{2 i a} H; the spectral / Yukawa sector has this accidental symmetry, anomalous under PS so broken only non-perturbatively).
Which states are protected is listed (colour q1,q2,q3,lep x R up,dn).  Candidates: lines, linear-arena vacua (as s6), cone.
"""
from p_common import *
rng = np.random.default_rng(14)
def kron(a, b): return np.kron(a, b).astype(complex)
def composite(X): return np.einsum('ja,ib->iajb', X, X).reshape(8, 8)
eps = np.array([[0, 1], [-1, 0]], complex)
up = np.outer(f2[UP], f2[UP]); one2 = np.eye(2)
S8 = []
for i in range(8):
    for j in range(i, 8):
        E = np.zeros((8, 8), complex); E[i, j] = 1; E[j, i] = 1; S8.append(E); S8.append(1j*E)
def stab(H, gens):
    M = np.array([np.concatenate([(t @ H + H @ t.T).real.ravel(), (t @ H + H @ t.T).imag.ravel()]) for t in gens]).T
    U, s, Vt = np.linalg.svd(M); r = int(np.sum(s > 1e-9*max(1, s.max())))
    return [sum(c[k]*gens[k] for k in range(len(gens))) for c in Vt[r:]]
def invariants(ops):
    if not ops: return S8
    cols = [np.concatenate([np.concatenate([(X @ E + E @ X.T).real.ravel(), (X @ E + E @ X.T).imag.ravel()]) for X in ops]) for E in S8]
    Mm = np.array(cols).T; U, s, Vt = np.linalg.svd(Mm); r = int(np.sum(s > 1e-9*max(1, s.max())))
    return [sum(v[k]*S8[k] for k in range(72)) for v in Vt[r:]]
names = [f'{c}{a}' for c in ('q1', 'q2', 'q3', 'l') for a in ('u', 'd')]
def protected(H, gens):
    ops = stab(H, gens); inv = invariants(ops)
    M = sum(rng.normal()*X for X in inv)
    U, s, Vt = np.linalg.svd(M); ker = Vt.conj()[s < 1e-8*max(1, s.max())] if len(s) else np.eye(8)
    # identify protected basis states: diagonal weight of the kernel projector
    P = ker.T @ ker.conj() if len(ker) else np.zeros((8, 8))
    w = np.real(np.diag(P))
    return len(ops), len(inv)//2, len(ker), [names[k] for k in range(8) if w[k] > 0.5]
def line(Z): z = vecZ(Z.astype(complex)); z /= np.linalg.norm(z); return np.outer(z, z)
m_real = np.zeros((4, 4), complex); m_real[0, 1], m_real[1, 0], m_real[2, 3], m_real[3, 2] = 1, -1, 1, -1
m_null = np.zeros((4, 4), complex); m_null[0, 1], m_null[1, 0] = 1, -1
cands = {
    'line product nu_R nu_R (D5)': line(np.outer(e4[LEP], f2[UP])),
    'line Schmidt ratio 0.3': line(np.outer(e4[LEP], f2[UP]) + 0.3*np.outer(e4[0], f2[DN])),
    'line maximally entangled': line(np.outer(e4[LEP], f2[UP]) + np.outer(e4[0], f2[DN])),
    'lin: lep x real 1_2 (nu nu + e e)': kron(np.diag([0, 0, 0, 1.]), one2),
    'lin: lep x sigma1 (nu_R e_R)': kron(np.diag([0, 0, 0, 1.]), np.array([[0, 1], [1, 0]])),
    'lin: P2(q1,lep) x null': kron(np.diag([1., 0, 0, 1]), up),
    'lin: P3q x null (colour-breaking)': kron(np.diag([1., 1, 1, 0]), up),
    'lin: 1_4 x null': kron(np.eye(4), up),
    'lin: (6,1,1) real sextet': np.kron(m_real, eps),
    'lin: (6,1,1) null sextet': np.kron(m_null, eps),
    'cone max-spread H(X)': composite(np.outer(e4[LEP], f2[UP]) + np.outer(e4[2], f2[DN]) + 0j),
}
GF = GEN8 + [np.eye(8, dtype=complex)]
print("%-36s | gauge K: dimK  #inv  #protected  protected states | with U(1)_F: dimK  #inv  #protected  protected states" % 'vacuum')
for nm, H in cands.items():
    a = protected(H, GEN8); b = protected(H, GF)
    print("%-36s | %2d  %2d  %d  %-28s | %2d  %2d  %d  %s" % (nm, a[0], a[1], a[2], ','.join(a[3]), b[0], b[1], b[2], ','.join(b[3])))
