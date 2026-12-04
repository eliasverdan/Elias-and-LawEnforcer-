"""Scoping MSC, step S2: tree level. No data.
T1 modular covariance of the texture;  T2 det M = -|a|^2 b for every tau;  T3 P covariance M(tau) = M(-tau*)^dag;
T4 theta-bar_tree = arg det(M_u M_d) in the benchmark's Yukawa form with the real light doublet;
T5 charged-current CP violation (Im det [M_u M_u^dag, M_d M_d^dag]) for: k = 6 real couplings at Re tau != 0 and = 0,
   k = 6 Hermitian complex couplings at Re tau = 0, k = 4 real couplings;
T6 response of theta-bar to a phase of the light doublet (the texture does not protect against it);
T7 level 3 (A4): number of independent forms in each one-dimensional representation, weights 2 ... 16.
Usage: python msc_tree.py > msc_tree_run1_output.txt"""
import sys
import math
import itertools
import pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
import msc_lib as L

rng = np.random.default_rng(20261130)


def rtau():
    return complex(rng.uniform(-0.5, 0.5), math.exp(rng.uniform(math.log(0.6), math.log(2.5))))


def rc(cplx=False):
    c = list(rng.normal(size=5))
    if cplx:
        c[0] = c[0] * np.exp(1j * rng.uniform(0, 2 * math.pi))
        c[2] = c[2] * np.exp(1j * rng.uniform(0, 2 * math.pi))
    return c


# ---------------------------------------------------------------------------------------------------------- T1
w = []
kw = np.array([-6, 0, 6])
for _ in range(50):
    tau, c = rtau(), rc(True)
    for (a_, b_, c_, d_) in ((0, -1, 1, 0), (1, 1, 0, 1), (0, -1, 1, 1), (1, 0, 1, 1)):
        g = (a_ * tau + b_) / (c_ * tau + d_)
        D = np.diag((c_ * tau + d_) ** kw.astype(float))
        w.append(np.abs(L.tex(c, g) - D @ L.tex(c, tau) @ D).max() / np.abs(L.tex(c, g)).max())
print(f'T1 modular covariance M(g tau) = D M(tau) D, D = diag((c tau + d)^k_i), k = (-6, 0, 6): max rel. dev. {max(w):.1e}')

# ---------------------------------------------------------------------------------------------------------- T2
w = []
for _ in range(200):
    tau, c = rtau(), rc(True)
    w.append(abs(np.linalg.det(L.tex(c, tau)) + abs(c[0]) ** 2 * c[1]) / (abs(c[0]) ** 2 * abs(c[1])))
print(f'T2 det M + |a|^2 b = 0 for random tau and Hermitian couplings: max rel. dev. {max(w):.1e}')

# ---------------------------------------------------------------------------------------------------------- T3
w, wn = [], []
for _ in range(200):
    tau, c = rtau(), rc(True)
    M, Mp = L.tex(c, tau), L.tex(c, -np.conj(tau)).conj().T
    w.append(np.abs(M - Mp).max() / np.abs(M).max())
    wn.append(np.abs(M - M.conj().T).max() / np.abs(M).max())
print(f'T3 P covariance M(tau) = M(-tau*)^dag: max rel. dev. {max(w):.1e}; M itself non-Hermitian at Re tau != 0: '
      f'median |M - M^dag| / |M| = {np.median(wn):.2f}')
w = []
for _ in range(50):
    c = rc(True)
    M = L.tex(c, complex(0, rng.uniform(0.6, 2.5)))
    w.append(np.abs(M - M.conj().T).max() / np.abs(M).max())
print(f'   on Re tau = 0 the matrix is Hermitian: max rel. dev. {max(w):.1e}')

# ---------------------------------------------------------------------------------------------------------- T4
for lab, cplx in (('P and CP (real couplings)', False), ('P only (Hermitian couplings)', True)):
    th = []
    for _ in range(500):
        tau = rtau()
        Yp, Ys = L.tex(rc(cplx), tau), L.tex(rc(cplx), tau)
        t = L.wrap(L.theta_bar(Yp, Ys, L.H_B))
        th.append(min(abs(t), abs(abs(t) - math.pi)))
    print(f'T4 {lab}: theta-bar_tree in the benchmark form, real light doublet, 500 random points: '
          f'max distance from {{0, pi}} = {max(th):.1e}')
# sign: fraction with theta-bar = pi
npi = 0
for _ in range(2000):
    tau = rtau()
    t = L.wrap(L.theta_bar(L.tex(rc(), tau), L.tex(rc(), tau), L.H_B))
    npi += abs(t) > 1.0
print(f'   theta-bar = pi (not 0) at {npi / 2000:.2f} of random real-coupling points: the sign of '
      f'b_u b_d must be chosen (one discrete condition)')

# ---------------------------------------------------------------------------------------------------------- T5
def jstat(k, cplx, re0):
    out = []
    for _ in range(300):
        tau = rtau()
        if re0:
            tau = complex(0, tau.imag)
        Yp, Ys = L.tex(rc(cplx), tau, k), L.tex(rc(cplx), tau, k)
        Mu, Md, _ = L.quark_masses(Yp, Ys, L.H_B)
        out.append(abs(L.jarlskog_inv(Mu, Md)))
    return np.median(out), max(out)


for lab, k, cplx, re0 in (('k = 6, real couplings, Re tau != 0', 6, False, False),
                          ('k = 6, real couplings, Re tau = 0', 6, False, True),
                          ('k = 6, Hermitian complex couplings, Re tau = 0', 6, True, True),
                          ('k = 4, real couplings, Re tau != 0', 4, False, False),
                          ('k = 4, Hermitian complex couplings, Re tau != 0', 4, True, False)):
    med, mx = jstat(k, cplx, re0)
    print(f'T5 {lab:48s}: |Im det[Hu, Hd]| (normalised) median {med:.2e}, max {mx:.2e}')

# ---------------------------------------------------------------------------------------------------------- T6
resp = []
for _ in range(300):
    tau = rtau()
    Yp, Ys = L.tex(rc(), tau), L.tex(rc(), tau)
    t0 = L.wrap(L.theta_bar(Yp, Ys, L.H_B))
    row = []
    for j in range(4):
        h = L.H_B.astype(complex).copy()
        h[j] *= np.exp(1e-7j)
        row.append(L.wrap(L.theta_bar(Yp, Ys, h) - t0) / 1e-7)      # referee m1: wrap the difference
    resp.append(row)
resp = np.array(resp)
print('T6 d theta-bar / d phase(h0, h1, h2, h3), random real couplings (median |.|): '
      + ', '.join(f'{v:.2f}' for v in np.median(np.abs(resp), axis=0))
      + f'; sum over components (median) {np.median(resp.sum(axis=1)):+.3f}')

# ---------------------------------------------------------------------------------------------------------- T7
OM = np.exp(2j * np.pi / 3)
RS = np.array([[-1, 2, 2], [2, -1, 2], [2, 2, -1]], complex) / 3.0
RT = np.diag([1.0, OM, OM ** 2])
grp = [(np.eye(3, dtype=complex), 0)]
front = list(grp)
while front:
    new = []
    for g, r in front:
        for h, dr in ((RS, 0), (RT, 1)):
            x = h @ g
            if not any(np.abs(x - y).max() < 1e-9 for y, _ in grp):
                grp.append((x, (r + dr) % 3)); new.append((x, (r + dr) % 3))
    front = new
assert len(grp) == 12


def sig1(n):
    s = np.zeros(n + 1)
    for d in range(1, n + 1):
        s[d::d] += d
    return s


S1 = sig1(120)


def E2(tau):
    q = np.exp(2j * np.pi * tau)
    return 1.0 - 24.0 * np.sum(S1[1:] * q ** np.arange(1, 121))


def Y2(tau):
    e = [E2((tau + k) / 3.0) for k in range(3)]
    e3 = E2(3.0 * tau)
    return np.array([-(e[0] + e[1] + e[2] - 27.0 * e3) / 24.0, (e[0] + OM ** 2 * e[1] + OM * e[2]) / 12.0,
                     (e[0] + OM * e[1] + OM ** 2 * e[2]) / 12.0])


taus = [complex(rng.uniform(-0.5, 0.5), rng.uniform(0.7, 1.6)) for _ in range(120)]
Ys = np.array([Y2(t) for t in taus])
print('T7 level 3: independent holomorphic forms per one-dimensional representation (r = power of omega under T):')
print('   weight   total   r=0 (1)   r=1   r=2')
for n in range(1, 9):
    mons = [m for m in itertools.product(range(n + 1), repeat=3) if sum(m) == n]
    tot = np.linalg.matrix_rank(np.array([[np.prod(y ** np.array(m)) for m in mons] for y in Ys]), tol=1e-8)
    cnt = []
    for chi in range(3):
        V = np.zeros((len(taus), len(mons)), complex)
        for g, r in grp:
            Yg = Ys @ g.T
            V += OM ** (-chi * r) * np.array([[np.prod(y ** np.array(m)) for m in mons] for y in Yg])
        V /= 12.0
        sv = np.linalg.svd(V, compute_uv=False)
        cnt.append(int((sv > 1e-8 * max(sv[0], 1e-300)).sum()) if sv[0] > 1e-10 else 0)
    print(f'   {2 * n:5d}   {tot:5d}   {cnt[0]:5d}   {cnt[1]:5d}   {cnt[2]:5d}')
