# Follow-up to brst_check.py (18 Nov 2026): the two states left by the gauge directions are pure spinors.
# Are they of the class of the declared vacuum datum (D5: a pure spinor in the right-handed Pati-Salam block, i.e. an
# orthogonal complex structure commuting with the majorant, real index 0; Scoping EMJ, DISPOSITIONS S3)?
# Exploratory, not registered. Run: py -3.11 brst_pure.py > brst_pure_output.txt
import itertools, numpy as np
np.set_printoptions(linewidth=150, suppress=True, precision=4)
eta = np.diag([-1.0, 1, 1, 1])
idx = [(i, j) for i in range(4) for j in range(i, 4)]
def Emat(i, j):
    M = np.zeros((4, 4)); M[i, j] = 1; M[j, i] = 1; return M
E = [Emat(i, j) for (i, j) in idx]
def Gf(h, hp): return np.trace(eta @ h @ eta @ hp) - 0.5 * np.trace(eta @ h) * np.trace(eta @ hp)
def sym(a, b): return np.outer(a, b) + np.outer(b, a)
def rk(M, tol=1e-9):
    s = np.linalg.svd(M, compute_uv=False); return int((s > tol * max(1, s[0])).sum())
def nullsp(A, tol=1e-9):
    u, s, vh = np.linalg.svd(A); r = int((s > tol).sum()); return vh[r:].conj().T
# observer u = e0 and the majorant: V- = shifts u(.)e_i and the conformal mode g; V+ = spatial traceless and g + 4uu
u = np.array([1.0, 0, 0, 0]); sp = [np.array([0.0, 1, 0, 0]), np.array([0.0, 0, 1, 0]), np.array([0.0, 0, 0, 1])]
g = eta.copy()
Vm = [sym(u, e) for e in sp] + [g]
Vp = [np.outer(sp[0], sp[0]) - np.outer(sp[1], sp[1]), np.outer(sp[0], sp[0]) + np.outer(sp[1], sp[1]) - 2 * np.outer(sp[2], sp[2]),
      sym(sp[0], sp[1]), sym(sp[0], sp[2]), sym(sp[1], sp[2]), g + 4 * np.outer(u, u)]
basis = Vp + Vm
Gram = np.array([[Gf(a, b) for b in basis] for a in basis])
assert np.allclose(Gram, np.diag(np.diag(Gram))), Gram
sg = np.sign(np.diag(Gram)); print('orthogonal basis adapted to the observer: signs', sg.astype(int))
f = [basis[c] / np.sqrt(abs(Gram[c, c])) for c in range(10)]
s0 = np.eye(2, dtype=complex); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
def kron(*a):
    m = np.eye(1, dtype=complex)
    for x in a: m = np.kron(m, x)
    return m
Gam = []
for j in range(5):
    Gam.append(kron(*([sz] * j + [sx] + [s0] * (4 - j)))); Gam.append(kron(*([sz] * j + [sy] + [s0] * (4 - j))))
gam = [Gam[c] if sg[c] > 0 else 1j * Gam[c] for c in range(10)]
def comp(v): return np.array([sg[c] * (np.trace(eta @ f[c] @ eta @ v) - 0.5 * np.trace(eta @ f[c]) * np.trace(eta @ v)) for c in range(10)])
def cl(v): return sum(x * gm for x, gm in zip(comp(v), gam))
chi = np.eye(32, dtype=complex)
for c in range(10): chi = chi @ gam[c]
chi = chi / np.sqrt((chi @ chi)[0, 0])
# K = so(6)+so(4): generators gam_a gam_b / 2 within blocks; su(2)_L, su(2)_R from the so(4) of V-
S = lambda a, b: gam[a] @ gam[b] / 2
m = [6, 7, 8, 9]
L = [(S(m[0], m[1]) + S(m[2], m[3])) / 2, (S(m[0], m[2]) - S(m[1], m[3])) / 2, (S(m[0], m[3]) + S(m[1], m[2])) / 2]
R = [(S(m[0], m[1]) - S(m[2], m[3])) / 2, (S(m[0], m[2]) + S(m[1], m[3])) / 2, (S(m[0], m[3]) - S(m[1], m[2])) / 2]
casL = sum(x @ x for x in L); casR = sum(x @ x for x in R)        # note: gam_a for a in V- squares to -1
evL = np.round(np.linalg.eigvals(casL).real, 6); print('Casimir of the first su(2) factor, eigenvalues:', sorted(set(evL)))
def proj(cas):
    w, v = np.linalg.eig(cas); w = w.real
    nz = np.abs(w) > 1e-6
    P = v[:, nz] @ np.linalg.pinv(v)[nz, :]
    return P
PL, PR = proj(casL), proj(casR)
print('rank of the doublet projectors:', rk(PL), rk(PR), ' sum is the identity:', np.allclose(PL + PR, np.eye(32)))
Mmaj = np.diag([1.0] * 6 + [-1.0] * 4)                                # majorant on V in the adapted basis

def report(name, W):
    """W: list of five complex symmetric 4x4 matrices spanning an isotropic five-plane of V (x) C."""
    Wc = np.array([comp(w) for w in W]).T                             # 10 x 5 complex
    Gd = np.diag(sg)
    print(f'--- {name}')
    print('    isotropic:', np.allclose(Wc.T @ Gd @ Wc, 0, atol=1e-9), ' dimension:', rk(Wc))
    real_index = 5 + 5 - rk(np.hstack([Wc, Wc.conj()]))
    print('    real index dim(W cap Wbar):', real_index)
    psi = nullsp(np.vstack([cl(w) for w in W]))
    print('    joint kernel of c(W) (the pure spinor line): dimension', psi.shape[1])
    p = psi[:, 0]
    ch = (p.conj() @ chi @ p).real / (p.conj() @ p).real
    print('    chirality:', round(ch, 6), ' weight in the first / second doublet block: %.4f / %.4f' %
          ((p.conj() @ PL @ p).real / (p.conj() @ p).real, (p.conj() @ PR @ p).real / (p.conj() @ p).real))
    if real_index == 0:
        # complex structure J = i on W, -i on Wbar; does it commute with the majorant?
        Bm = np.hstack([Wc, Wc.conj()]); J = Bm @ np.diag([1j] * 5 + [-1j] * 5) @ np.linalg.inv(Bm)
        print('    J real:', np.allclose(J.imag, 0, atol=1e-8), ' J commutes with the majorant:', np.allclose(J @ Mmaj, Mmaj @ J, atol=1e-8))
    else:
        print('    no orthogonal complex structure: W meets its conjugate.')
    # stabiliser of the line in K = so(6)+so(4): generators X with X psi proportional to psi
    Kgen = [S(a, b) for a in range(6) for b in range(a + 1, 6)] + [S(a, b) for a in range(6, 10) for b in range(a + 1, 10)]
    A = np.array([Xg @ p for Xg in Kgen]).T                           # 32 x 21
    A = np.hstack([A, p.reshape(-1, 1)])                              # allow a multiple of psi
    Ar = np.vstack([A.real, A.imag]); Ar2 = np.hstack([Ar, np.vstack([-(p.imag).reshape(-1, 1), p.real.reshape(-1, 1)])])
    # real combinations sum x_a X_a psi = (alpha + i beta) psi
    Mr = np.hstack([np.vstack([np.array([Xg @ p for Xg in Kgen]).T.real, np.array([Xg @ p for Xg in Kgen]).T.imag]),
                    -np.vstack([p.real.reshape(-1, 1), p.imag.reshape(-1, 1)]), -np.vstack([-(p.imag).reshape(-1, 1), p.real.reshape(-1, 1)])])
    print('    stabiliser of the line in Lie(K): dimension', Mr.shape[1] - rk(Mr) , '(the Standard Model algebra with B-L would be 13 = 8 + 3 + 1 + 1)')
    return p

k = np.array([1.0, 0, 0, 1]); l = np.array([-0.5, 0, 0, 0.5]); e1 = np.array([0.0, 1, 0, 0]); e2 = np.array([0.0, 0, 1, 0])
N = [sym(k, k) / 2, sym(k, e1), sym(k, e2), sym(k, l)]
ep = e1 + 1j * e2; em = e1 - 1j * e2
pol_p = np.outer(ep, ep); pol_m = np.outer(em, em)
p1 = report('gauge plane N_k with the helicity +2 polarisation', N + [pol_p])
p2 = report('gauge plane N_k with the helicity -2 polarisation', N + [pol_m])

# a pure spinor of the declared vacuum class: a majorant-commuting orthogonal complex structure.
# Build one from complex structures on V+ (6) and V- (4): pair the adapted basis vectors.
def Wfrom(pairs_p, pairs_m):
    return [f[a] + 1j * f[b] for (a, b) in pairs_p] + [f[a] + 1j * f[b] for (a, b) in pairs_m]
found = []
for signs in itertools.product([1, -1], repeat=5):
    Wd = [f[0] + 1j * signs[0] * f[1], f[2] + 1j * signs[1] * f[3], f[4] + 1j * signs[2] * f[5], f[6] + 1j * signs[3] * f[7], f[8] + 1j * signs[4] * f[9]]
    Wc = np.array([comp(w) for w in Wd]).T
    psi = nullsp(np.vstack([cl(w) for w in Wd]))[:, 0]
    wl = (psi.conj() @ PL @ psi).real / (psi.conj() @ psi).real
    ch = (psi.conj() @ chi @ psi).real / (psi.conj() @ psi).real
    found.append((signs, round(ch), round(wl, 4)))
print('--- majorant-commuting complex structures (32 sign choices): (chirality, weight in the first doublet block) counts:',
      sorted({(c, w): sum(1 for x in found if (x[1], x[2]) == (c, w)) for (_, c, w) in found}.items()))
pick = next(x for x in found if x[2] in (0.0, 1.0))
Wd = [f[0] + 1j * pick[0][0] * f[1], f[2] + 1j * pick[0][1] * f[3], f[4] + 1j * pick[0][2] * f[5], f[6] + 1j * pick[0][3] * f[7], f[8] + 1j * pick[0][4] * f[9]]
pd = report('a majorant-commuting complex structure (vacuum class candidate)', Wd)

# boost the vacuum-class pure spinor along k's spatial axis: where does its ray go?
def lorentz_gen(mu, nu):
    Lg = np.zeros((4, 4)); Lg[mu, nu] = eta[nu, nu]; Lg[nu, mu] = -eta[mu, mu]; return Lg
def act(Lg, h): return Lg @ h + h @ Lg.T
def spin_lift(Lg):
    X = np.array([[sg[c] * Gf(f[c], act(Lg, f[d])) for d in range(10)] for c in range(10)])       # (X)^c_d
    return sum(X[c, d] * sg[d] * gam[c] @ gam[d] for c in range(10) for d in range(10)) / 4
Hb = spin_lift(lorentz_gen(0, 3))
w, v = np.linalg.eig(Hb)
print('--- boost along the axis of k: eigenvalues on the spinors', sorted(set(np.round(w.real, 4))), '(imaginary parts zero:', np.allclose(w.imag, 0, atol=1e-8), ')')
for name, q in (('p1', p1), ('p2', p2)):
    lam = (q.conj() @ Hb @ q) / (q.conj() @ q)
    print(f'    boost weight of {name}: {lam.real:+.4f}; eigenvector: {np.allclose(Hb @ q, lam * q, atol=1e-8)}')
from scipy.linalg import expm
for sgn in (+1, -1):
    q = expm(sgn * 12.0 * Hb) @ pd; q = q / np.linalg.norm(q)
    ov1 = abs(p1.conj() @ q) / np.linalg.norm(p1); ov2 = abs(p2.conj() @ q) / np.linalg.norm(p2)
    print(f'    vacuum-class spinor boosted by rapidity {sgn * 12:+d}: overlap with p1 {ov1:.4f}, with p2 {ov2:.4f}')
print('    chirality of the vacuum-class spinor and of p1, p2:', [round(((x.conj() @ chi @ x) / (x.conj() @ x)).real) for x in (pd, p1, p2)])
