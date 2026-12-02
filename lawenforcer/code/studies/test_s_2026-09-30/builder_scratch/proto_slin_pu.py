"""Prototype: S-lin (linear (10,1,3) arena in the W_B sector) and the P_U card (Cl(10) block copied from qs_U_purity.py).
Run here ONLY with a synthetic holonomy (Z2 = diag(-1,-1,1,1)) to exercise the code; the W_B evaluation is left to the run."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math
from functools import reduce
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.linalg import null_space

SYN = np.array([-1.0, -1.0, 1.0, 1.0], complex)       # synthetic holonomy on the colour-lepton index (NOT W_B)

# ------------------------------------------------------------ S-lin on a generic holonomy
C2, C4 = 1.0, 0.5
pairs = [(i, j) for i in range(8) for j in range(i, 8)]      # upper triangle of the symmetric 8x8, index i = 2I + a


def H_of(x):
    H = np.zeros((8, 8), complex)
    for k, (i, j) in enumerate(pairs):
        z = x[2 * k] + 1j * x[2 * k + 1]
        H[i, j] = z; H[j, i] = z
    return H


def in_10_1_3(i, j):
    return True        # both Sym^2(4)(x)Sym^2(2) and Lambda^2(4)(x)Lambda^2(2) coordinates enter via the projector below


def Vlin(x):
    H = H_of(x)
    HH = H @ H.conj().T
    return 2 * C4 * np.trace(HH @ HH).real - 2 * C2 * np.sum(np.abs(H) ** 2)


NODES = np.cos(np.pi * (np.arange(11) + 0.5) / 11)


def hess_dirs(f, q, dirs, tau=0.1):
    def d2(d):
        vals = np.array([f(q + tau * t * d) for t in NODES])
        c = np.polynomial.polynomial.polyfit(NODES, vals, 8)
        return 2 * c[2] / tau ** 2, c[1] / tau
    n = len(dirs)
    Q = np.zeros(n); g = np.zeros(n)
    for i in range(n):
        Q[i], g[i] = d2(dirs[i])
    Hm = np.diag(Q)
    for i in range(n):
        for j in range(i + 1, n):
            Hm[i, j] = Hm[j, i] = 0.5 * (d2(dirs[i] + dirs[j])[0] - Q[i] - Q[j])
    return g, Hm


def slin(hol):
    h = (C2 / (2 * C4)) ** 0.5
    x0 = np.zeros(2 * len(pairs))
    k0 = pairs.index((6, 6))                                  # (I,a) = (3,0): the nu_R nu_R entry
    x0[2 * k0] = h
    un, tw = [], []
    for k, (i, j) in enumerate(pairs):
        ph = hol[i // 2] * hol[j // 2]
        for p in (0, 1):
            (un if abs(ph - 1) < 1e-12 else tw).append(2 * k + p)
    E = np.eye(2 * len(pairs))
    dirs = [E[k] for k in un]
    g, Hm = hess_dirs(Vlin, x0, dirs)
    Gm = np.array([[2 * np.real(np.vdot(H_of(a), H_of(b))) for b in dirs] for a in dirs])
    w_, U = np.linalg.eigh(Gm)
    P = U / np.sqrt(w_)
    lam = np.sort(np.linalg.eigvalsh(P.T @ Hm @ P))
    return len(un), len(tw), float(np.max(np.abs(g))), lam


nu, nt, gmax, lam = slin(SYN)
print('S-lin SYNTHETIC holonomy: untwisted %d twisted %d |grad| %.1e ; untwisted spectrum %s' % (nu, nt, gmax, np.round(lam, 8)))

# ------------------------------------------------------------ Cl(10), copied from qs_U_purity.py
s0 = np.eye(2, dtype=complex); s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0, -1.0]).astype(complex)
kr = lambda *a: reduce(np.kron, a)
GE = []
for k in range(5):
    pre = [s3] * k; post = [s0] * (4 - k)
    GE.append(kr(*(pre + [s1] + post))); GE.append(kr(*(pre + [s2] + post)))
g7 = kr(s3, s3, s3, s0, s0); r5 = kr(s0, s0, s0, s3, s3)
d7, d5 = np.diag(g7).real, np.diag(r5).real
idx16 = np.where(d7 * d5 > 0)[0]
idxC = np.where((d7 < 0) & (d5 < 0))[0]
idxLp = np.where((d7 > 0) & (d5 > 0))[0]
# B-L = (2/3) * (1/2) sum_{k<3} s3^(k) on the spinor (from i rho(J_+), J_+ = the V_+ block of std_J)
BL = (2.0 / 3.0) * 0.5 * (np.diag(kr(s3, s0, s0, s0, s0)).real + np.diag(kr(s0, s3, s0, s0, s0)).real + np.diag(kr(s0, s0, s3, s0, s0)).real)
print('B-L on the carrier (-,-):', np.round(BL[idxC], 6), '; on (+,+):', np.round(BL[idxLp], 6))
WBspin = np.exp(2j * np.pi * BL)
print('W_B on carrier rows (reshape 4x2):', np.round(WBspin[idxC].reshape(4, 2), 4))
