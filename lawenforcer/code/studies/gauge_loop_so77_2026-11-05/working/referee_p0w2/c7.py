"""Claim 7 (P0.5): (a) signature enumeration, (b) half-spinor of so(10,C) under the Lorentz algebra acting on
V = Sym^2 C^4 (exact weight count + explicit matrices), (c) block determinants of the frame parts of P, T, PT."""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
import itertools
import numpy as np
from fractions import Fraction as Fr
from collections import Counter

print('=== (a) enumeration ===')
# DeWitt metric G_l(h,k) = tr(g^-1 h g^-1 k) + l tr(g^-1 h) tr(g^-1 k): signature on V = Sym^2 R^4
def dewitt_sig(g, lam):
    B = []
    for i in range(4):
        for j in range(i, 4):
            m = np.zeros((4, 4)); m[i, j] = m[j, i] = 1.0; B.append(m)
    gi = np.linalg.inv(g)
    G = np.array([[np.trace(gi @ a @ gi @ b) + lam * np.trace(gi @ a) * np.trace(gi @ b) for b in B] for a in B])
    w = np.linalg.eigvalsh(G)
    return int((w > 1e-9).sum()), int((w < -1e-9).sum())
cases = {}
for gname, g in [('(1,3)', np.diag([1., -1, -1, -1])), ('(3,1)', np.diag([-1., 1, 1, 1])), ('(4,0)', np.eye(4)), ('(0,4)', -np.eye(4))]:
    bp = int((np.diag(g) > 0).sum()); bq = 4 - bp
    for lam in (-0.5, -0.3, -0.2, 0.0, 1.0):
        fp, fq = dewitt_sig(g, lam)
        for sgn in (+1, -1):       # overall sign of the fibre form relative to the base form
            F = (fp, fq) if sgn > 0 else (fq, fp)
            tot = (bp + F[0], bq + F[1])
            cases.setdefault(tot, set()).add((gname, 'lam<-1/4' if lam < -0.25 else 'lam>-1/4', F))
for tot in sorted(cases):
    print(f'  total {tot}: p-q mod 8 = {(tot[0]-tot[1]) % 8}  from {sorted(cases[tot])}')
mw = [t for t in cases if (t[0] - t[1]) % 8 == 0]
print('  totals with p - q = 0 mod 8:', mw, '; distinct (base, fibre) configurations giving it:', sorted(cases[(7, 7)]))
print('  note: (1,3)+(6,4) and (3,1)+(4,6) are overall negatives of each other -> ONE configuration up to the overall sign')

print('\n=== (b) weights: half-spinor of so(10,C) restricted via V = Sym^2((2,2)) = (3,3)+(1,1) ===')
# weights (m1, m2) of (3,3) and (1,1); choose "positive" half of the 10 weights
Vw = [(a, b) for a in (-1, 0, 1) for b in (-1, 0, 1)] + [(0, 0)]
pos = [(1, 1), (1, 0), (1, -1), (0, 1), (0, 0)]       # with negatives this exhausts Vw (two zero weights pair up)
assert Counter([w for w in pos] + [(-a, -b) for a, b in pos]) == Counter(Vw)
for chir in (0, 1):
    wts = []
    for signs in itertools.product((1, -1), repeat=5):
        if (signs.count(-1) % 2) != chir: continue
        wts.append((sum(Fr(s * p[0], 2) for s, p in zip(signs, pos)), sum(Fr(s * p[1], 2) for s, p in zip(signs, pos))))
    cnt = Counter(wts)
    # decompose into (j1, j2) by peeling highest weights
    reps = []
    c = Counter(cnt)
    while sum(c.values()) > 0:
        hw = max((w for w in c if c[w] > 0), key=lambda w: (w[0] + w[1], w[0]))
        j1, j2 = hw
        reps.append((j1, j2))
        m1s = [j1 - k for k in range(int(2 * j1) + 1)]; m2s = [j2 - k for k in range(int(2 * j2) + 1)]
        for m1 in m1s:
            for m2 in m2s:
                c[(m1, m2)] -= 1
        assert all(v >= 0 for v in c.values())
    print(f'  half-spinor #{chir}: (j1,j2) =', sorted(reps), ' dims', [int((2*a+1)*(2*b+1)) for a, b in sorted(reps)])

print('\n=== (b) explicit matrices (own construction, G_{-1/2}, Lorentz acting by h -> a^T h a) ===')
eta = np.diag([-1., 1, 1, 1])     # opposite sign convention to the authors (mostly plus)
Vb = []
for i in range(4):
    for j in range(i, 4):
        m = np.zeros((4, 4)); m[i, j] = m[j, i] = 1.0; Vb.append(m)
Vb = np.array(Vb)
def G(h, k, lam=-0.5):
    return np.trace(eta @ h @ eta @ k) + lam * np.trace(eta @ h) * np.trace(eta @ k)
Gm = np.array([[G(a, b) for b in Vb] for a in Vb])
w, U = np.linalg.eigh(Gm)
print('  inertia of G_{-1/2}:', int((w > 0).sum()), int((w < 0).sum()))
Fb = np.array([np.tensordot(U[:, k] / np.sqrt(abs(w[k])), Vb, axes=1) for k in range(10)]); sV = np.sign(w)
def lor(i, j):
    X = np.zeros((4, 4)); X[i, j] = 1.0; X[j, i] = -eta[i, i] * eta[j, j]; return X
gens = {'J1': lor(2, 3), 'J2': lor(3, 1), 'J3': lor(1, 2), 'K1': lor(0, 1), 'K2': lor(0, 2), 'K3': lor(0, 3)}
for X in gens.values(): assert np.allclose(X.T @ eta + eta @ X, 0)
def onV(X):
    L = np.zeros((10, 10))
    for j in range(10):
        img = X.T @ Fb[j] + Fb[j] @ X
        for i in range(10): L[i, j] = sV[i] * G(Fb[i], img)
    return L
# complex Clifford algebra of C^10 with the Euclidean form after the Weyl trick e_i -> sqrt(sV_i) e_i
p1 = np.array([[0, 1], [1, 0]], complex); p2 = np.array([[0, -1j], [1j, 0]]); p3 = np.diag([1, -1]).astype(complex); I2 = np.eye(2)
def kr(ms):
    r = np.array([[1.0 + 0j]])
    for m in ms: r = np.kron(r, m)
    return r
gam = []
for k in range(5):
    gam.append(kr([p3] * k + [p1] + [I2] * (4 - k))); gam.append(kr([p3] * k + [p2] + [I2] * (4 - k)))
gam = [g if s > 0 else 1j * g for g, s in zip(gam, sV)]    # Gamma_i^2 = sV_i
def spin(L):
    # sigma(L) = 1/4 sum_ij (L eta)_ij ... determined by [sigma, Gamma_k] = sum_i L_ik Gamma_i
    S = sum(0.25 * L[i, j] * sV[j] * gam[i] @ gam[j] for i in range(10) for j in range(10))
    for k in range(10):
        assert np.allclose(S @ gam[k] - gam[k] @ S, sum(L[i, k] * gam[i] for i in range(10)))
    return S
Sg = {k: spin(onV(X)) for k, X in gens.items()}
chir = np.eye(32, dtype=complex)
for g in gam: chir = chir @ g
chir = chir / np.sqrt((chir @ chir)[0, 0])
for sgn in (+1, -1):
    wc, Uc = np.linalg.eig(chir); Ph = Uc[:, np.abs(wc - sgn) < 1e-8]; Pinv = np.linalg.pinv(Ph)
    Jm = [Pinv @ Sg[k] @ Ph for k in ('J1', 'J2', 'J3')]; Km = [Pinv @ Sg[k] @ Ph for k in ('K1', 'K2', 'K3')]
    A = [(j + 1j * k) / 2 for j, k in zip(Jm, Km)]; B = [(j - 1j * k) / 2 for j, k in zip(Jm, Km)]
    CA = -sum(a @ a for a in A); CB = -sum(b @ b for b in B)
    # check commuting sl2's
    comm = max(np.max(np.abs(a @ b - b @ a)) for a in A for b in B)
    wj, Vj = np.linalg.eig(CA + 1000 * CB)
    labs = Counter()
    for k in range(len(wj)):
        v = Vj[:, k]; v = v / np.linalg.norm(v)
        labs[(round(float(np.real(v.conj() @ CA @ v)), 5), round(float(np.real(v.conj() @ CB @ v)), 5))] += 1
    print(f'  chirality {sgn:+d}: [A,B] max {comm:.1e}; (C_A, C_B) multiplicities {dict(labs)}  (3/4 <-> 1/2, 15/4 <-> 3/2)')

print('\n=== (c) block determinants of the frame parts of P, T, PT ===')
def sym(i, j):
    m = np.zeros((4, 4)); m[i, j] = m[j, i] = 1.0; return m
# eta = diag(-1,1,1,1) (mostly plus): with the fibre form G (6,4) we need total (7,7): base form here has (3,1);
# W+ = base space (+) + V+ ; W- = base time (-) + V-  [overall sign flipped relative to the authors: same pairing]
Vm = [sym(0, k) for k in (1, 2, 3)] + [eta.copy()]
Mm = np.array([[G(a, b) for b in Vb] for a in Vm]); _, _, vh = np.linalg.svd(Mm)
Vp = [np.tensordot(vh[k], Vb, axes=1) for k in range(4, 10)]
gp = np.array([[G(a, b) for b in Vp] for a in Vp]); gm = np.array([[G(a, b) for b in Vm] for a in Vm])
print('  G on V+ > 0:', np.all(np.linalg.eigvalsh(gp) > 0), ' G on V- < 0:', np.all(np.linalg.eigvalsh(gm) < 0),
      ' G(V+,V-) = 0:', np.allclose([[G(a, b) for b in Vm] for a in Vp], 0))
print('  base eta = diag(-1,1,1,1) is (3,1); (7,7) needs fibre sign -1: then space and V- are positive, time and V+ negative,'
      ' so the two halves are again {time + V+} and {space + V-} (same pairing as the authors)')
def coords(h, basis):
    M = np.array([b.reshape(-1) for b in basis]).T
    c = np.linalg.lstsq(M, h.reshape(-1), rcond=None)[0]; assert np.allclose(M @ c, h.reshape(-1)); return c
for name, a in {'P': np.diag([1., -1, -1, -1]), 'T': np.diag([-1., 1, 1, 1]), 'PT': -np.eye(4)}.items():
    rp = np.array([coords(a.T @ h @ a, Vp) for h in Vp]).T; rm = np.array([coords(a.T @ h @ a, Vm) for h in Vm]).T
    dt, ds = a[0, 0], np.linalg.det(a[1:, 1:]); dVp, dVm = np.linalg.det(rp), np.linalg.det(rm)
    # authors' pairing: (time with V+, space with V-); here with the overall sign flipped the pairing is the same
    # because the (7,7) total requires time and V+ on the same side of the total form:
    print(f'  {name}: time {dt:+.0f}, space {ds:+.0f}, V+ {dVp:+.0f}, V- {dVm:+.0f} -> (det on time+V+, det on space+V-) = ({dt*dVp:+.0f}, {ds*dVm:+.0f})')
