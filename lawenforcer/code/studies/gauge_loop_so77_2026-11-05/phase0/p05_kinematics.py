"""P0.5: kinematics for Workstream 2.
(a) total signatures base + fibre and Majorana-Weyl existence (p - q = 0 mod 8);
(b) a half-spinor of so(V, G_lambda) ~ so(6,4) under the Lorentz algebra acting on V = Sym^2 through h -> a^T h a;
(c) block determinants of the frame part of P (and of T, PT) on R^{7,7} = base + V for the polarisation
    W+ = base time + V+, W- = base space + V-.
"""
import sys, itertools, json
import numpy as np
from fractions import Fraction as Fr
sys.stdout.reconfigure(encoding='utf-8')
out = {}

# ---------------- (a) ----------------
print('(a) total signatures (base + s * fibre); Majorana-Weyl iff p - q = 0 mod 8 (and p + q even)')
fibre = {('Lorentzian', 'lambda<-1/4'): (6, 4), ('Lorentzian', 'lambda>-1/4'): (7, 3),
         ('Euclidean', 'lambda<-1/4'): (9, 1), ('Euclidean', 'lambda>-1/4'): (10, 0)}
base = {'Lorentzian': [(1, 3), (3, 1)], 'Euclidean': [(4, 0), (0, 4)]}
rows = []
for (bt, lam), (fp, fq) in fibre.items():
    for (bp, bq) in base[bt]:
        for conf in (+1, -1):            # overall sign of the fibre form (conformal sign convention)
            F = (fp, fq) if conf > 0 else (fq, fp)
            for rel in (+1, -1):         # relative sign base vs fibre
                Ft = F if rel > 0 else (F[1], F[0])
                p, q = bp + Ft[0], bq + Ft[1]
                mw = ((p - q) % 8 == 0)
                rows.append(dict(base=f'{bt} {(bp,bq)}', lam=lam, fibre_sign=conf, rel=rel, total=(p, q),
                                 p_minus_q_mod8=(p - q) % 8, MW=mw))
mw_rows = [r for r in rows if r['MW']]
for r in rows:
    if r['MW']:
        print('   MW:', r)
totals = sorted(set(r['total'] for r in rows))
print('   all totals with p-q mod 8:', [(t, (t[0] - t[1]) % 8) for t in totals])
print('   MW totals:', sorted(set(r['total'] for r in mw_rows)), '; bases:', sorted(set(r['base'] for r in mw_rows)),
      '; lambda:', sorted(set(r['lam'] for r in mw_rows)))
out['a'] = dict(MW_rows=mw_rows, n_rows=len(rows))

# ---------------- (b) ----------------
eta = np.diag([1.0, -1, -1, -1])
# basis of V = Sym^2 (4x4 symmetric), orthonormal for tr(eta h eta h') up to signs
Vb = []
for i in range(4):
    for j in range(i, 4):
        m = np.zeros((4, 4))
        if i == j: m[i, i] = 1.0
        else: m[i, j] = m[j, i] = 1 / np.sqrt(2)
        Vb.append(m)
Vb = np.array(Vb)
def G(h, k, lam=-0.5):
    gi = eta  # g^{-1} = eta in an orthonormal frame
    return np.trace(gi @ h @ gi @ k) + lam * np.trace(gi @ h) * np.trace(gi @ k)
Gm = np.array([[G(a, b) for b in Vb] for a in Vb])
w, U = np.linalg.eigh(Gm)
print('(b) inertia of G_{-1/2} on V:', int((w > 0).sum()), int((w < 0).sum()))
# orthonormal basis f_i with G(f_i,f_i) = +-1
Fb = np.array([np.tensordot(U[:, k] / np.sqrt(abs(w[k])), Vb, axes=1) for k in range(10)])
etaV = np.sign(w)
# Lorentz generators X (so(1,3)): X^T eta + eta X = 0 ; action on h: dh = X^T h + h X (from h -> a^T h a)
def lorentz_gens():
    J, Kb = [], []
    for (i, j) in [(2, 3), (3, 1), (1, 2)]:
        X = np.zeros((4, 4)); X[i, j] = -1; X[j, i] = 1; J.append(X)
    for k in (1, 2, 3):
        X = np.zeros((4, 4)); X[0, k] = 1; X[k, 0] = 1; Kb.append(X)
    return J, Kb
J, Kb = lorentz_gens()
for X in J + Kb:
    assert np.allclose(X.T @ eta + eta @ X, 0)
def on_V(X):
    """matrix of h -> X^T h + h X in the G-orthonormal basis Fb: L_{ij} with L f_j = sum_i L_ij f_i."""
    L = np.zeros((10, 10))
    for j in range(10):
        img = X.T @ Fb[j] + Fb[j] @ X
        for i in range(10):
            L[i, j] = etaV[i] * G(Fb[i], img)
    return L
LJ = [on_V(X) for X in J]; LK = [on_V(X) for X in Kb]
for L in LJ + LK:   # skew for G
    assert np.allclose((np.diag(etaV) @ L).T, -(np.diag(etaV) @ L), atol=1e-12)
# complex Clifford algebra of C^10 with Gamma_i^2 = etaV_i
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0 + 0j, -1]); I2 = np.eye(2)
def kron(*ms):
    r = np.array([[1.0 + 0j]])
    for m in ms: r = np.kron(r, m)
    return r
gam = []
for k in range(5):
    gam.append(kron(*([s3] * k + [s1] + [I2] * (4 - k))))
    gam.append(kron(*([s3] * k + [s2] + [I2] * (4 - k))))
gam = [g * (1 if e > 0 else 1j) for g, e in zip(gam, etaV)]
for a in range(10):
    for b in range(10):
        assert np.allclose(gam[a] @ gam[b] + gam[b] @ gam[a], 2 * etaV[a] * (a == b) * np.eye(32))
def spin(L):
    """sigma(L) = 1/4 sum_{ij} (eta L)_{ij}... solved so that [sigma, Gamma_k] = sum_i L_ik Gamma_i."""
    S = np.zeros((32, 32), complex)
    for i in range(10):
        for j in range(10):
            S += 0.25 * L[i, j] * etaV[j] * gam[i] @ gam[j]
    return S
for L in LJ + LK:
    S = spin(L)
    for k in range(10):
        assert np.allclose(S @ gam[k] - gam[k] @ S, sum(L[i, k] * gam[i] for i in range(10)), atol=1e-12)
chir = np.eye(32, dtype=complex)
for g in gam: chir = chir @ g
chir = chir / np.sqrt((chir @ chir)[0, 0])
w_c, U_c = np.linalg.eig(chir)
half = U_c[:, np.abs(w_c - 1) < 1e-8]
SJ = [spin(L) for L in LJ]; SK = [spin(L) for L in LK]
A = [(SJ[k] + 1j * SK[k]) / 2 for k in range(3)]
B = [(SJ[k] - 1j * SK[k]) / 2 for k in range(3)]
CA = -sum(a @ a for a in A); CB = -sum(b @ b for b in B)
P = np.linalg.pinv(half)
CAh = P @ CA @ half; CBh = P @ CB @ half
pair = np.round(np.real(np.linalg.eigvals(CAh + 100 * CBh)), 6)
vals = {}
for v in pair:
    ja = None
vals_A = np.round(np.real(np.linalg.eigvals(CAh)), 6); vals_B = np.round(np.real(np.linalg.eigvals(CBh)), 6)
# joint labels by simultaneous diagonalisation of CAh + 100 CBh
wj, Vj = np.linalg.eig(CAh + 1000 * CBh)
labs = []
for k in range(len(wj)):
    v = Vj[:, k]; a = np.real(v.conj() @ CAh @ v / (v.conj() @ v)); b = np.real(v.conj() @ CBh @ v / (v.conj() @ v))
    labs.append((round(a, 6), round(b, 6)))
from collections import Counter
cnt = Counter(labs)
def j_of(c):
    return (-1 + np.sqrt(1 + 4 * c)) / 2
print('(b) half-spinor (16) under complexified Lorentz: (C_A, C_B): multiplicity ->',
      {k: v for k, v in cnt.items()}, ' i.e. (j1,j2) =', sorted(set((round(j_of(a), 3), round(j_of(b), 3)) for a, b in cnt)))
out['b'] = {str(k): v for k, v in cnt.items()}

# ---------------- (c) ----------------
# R^{7,7} = base (eta, signature (1,3)) + V (G_{-1/2}, signature (6,4)); observer polarisation of V:
# V- = span(shifts h_0i, conformal mode g), V+ = G-orthogonal complement.
def sym(i, j):
    m = np.zeros((4, 4)); m[i, j] = m[j, i] = 1.0; return m
shifts = [sym(0, k) for k in (1, 2, 3)]
Vminus = shifts + [eta.copy()]
# V+ : G-orthogonal complement of V- in V
Mm = np.array([[G(a, b) for b in Vb] for a in Vminus])
_, _, vh = np.linalg.svd(Mm)
Vplus = [np.tensordot(vh[k], Vb, axes=1) for k in range(4, 10)]
gp = np.array([[G(a, b) for b in Vplus] for a in Vplus]); gm = np.array([[G(a, b) for b in Vminus] for a in Vminus])
print('(c) G on V+ eigenvalues > 0:', bool(np.all(np.linalg.eigvalsh(gp) > 0)), '; on V- < 0:', bool(np.all(np.linalg.eigvalsh(gm) < 0)))
def rho(Aa, h): return Aa.T @ h @ Aa
def coords(h, basis):
    M = np.array([b.reshape(-1) for b in basis]).T
    c, res, *_ = np.linalg.lstsq(M, h.reshape(-1), rcond=None)
    assert np.allclose(M @ c, h.reshape(-1), atol=1e-10)
    return c
results = {}
for name, Aa in {'P': np.diag([1.0, -1, -1, -1]), 'T': np.diag([-1.0, 1, 1, 1]), 'PT': -np.eye(4)}.items():
    # base blocks: time (index 0), space (1..3)
    det_bt = Aa[0, 0]; det_bs = np.linalg.det(Aa[1:, 1:])
    Mp = np.array([coords(rho(Aa, h), Vplus) for h in Vplus]).T
    Mmn = np.array([coords(rho(Aa, h), Vminus) for h in Vminus]).T
    dWp = det_bt * np.linalg.det(Mp); dWm = det_bs * np.linalg.det(Mmn)
    results[name] = (round(float(dWp), 10), round(float(dWm), 10))
    print(f'    {name}: block dets on (W+, W-) = {results[name]}  (base time {det_bt:+.0f}, base space {det_bs:+.0f}, '
          f'V+ {np.linalg.det(Mp):+.0f}, V- {np.linalg.det(Mmn):+.0f})')
out['c'] = results
json.dump(out, open('p05_output.json', 'w'), indent=1, default=str)
