"""Derivation-stage diagnostic: where does the reconstruction lose precision, and does an mpmath Takagi fix it?
No baryon asymmetry is computed."""
import sys
import pathlib
import itertools

HERE = pathlib.Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3] / 'scripts' / '_deps'))
sys.path.insert(0, str(HERE.parent))
import numpy as np  # noqa: E402
import mpmath as mp  # noqa: E402
from proto_reconstruction import takagi, roots, random_csym, residual  # noqa: E402

RNG = np.random.default_rng(7)
mp.mp.dps = 50


def takagi_mp(Z):
    """Takagi via the real 6x6 embedding in mpmath (dps 50)."""
    X = mp.matrix(Z.real.tolist())
    Y = mp.matrix(Z.imag.tolist())
    H = mp.zeros(6, 6)
    for i in range(3):
        for j in range(3):
            H[i, j] = X[i, j]
            H[i, j + 3] = Y[i, j]
            H[i + 3, j] = Y[i, j]
            H[i + 3, j + 3] = -X[i, j]
    E, Q = mp.eigsy(H)
    idx = sorted(range(6), key=lambda k: E[k])[3:]
    sig = [E[k] for k in idx]
    U = mp.matrix(3, 3)
    for c, k in enumerate(idx):
        for r in range(3):
            U[r, c] = Q[r, k] + 1j * Q[r + 3, k]
    return sig, U


def reconstruct_mp(mhat, D, V, vt, w):
    Dh = [mp.sqrt(mp.mpf(d)) for d in D]
    Vm = mp.matrix(V.tolist())
    Mm = mp.matrix(mhat.tolist())
    Zm = Vm * Mm * Vm.T
    for i in range(3):
        for j in range(3):
            Zm[i, j] = Zm[i, j] / (Dh[i] * Dh[j])
    Zc = np.array([[complex(Zm[i, j]) for j in range(3)] for i in range(3)])
    sig, U = takagi_mp(np.array([[complex(Zm[i, j]) for j in range(3)] for i in range(3)]))
    rts = roots([float(s) for s in sig], vt, w)
    out = []
    for ch in itertools.product(*[range(len(r)) for r in rts]):
        y = [mp.mpc(rts[k][ch[k]]) for k in range(3)]
        Ym = U.conjugate() * mp.diag(y) * U.transpose_conj()
        G = Vm.T * mp.matrix([[Dh[i] * Ym[i, j] * Dh[j] for j in range(3)] for i in range(3)]) * Vm
        out.append((ch, np.array([[complex(G[i, j]) for j in range(3)] for i in range(3)])))
    return out, Zc


worst = []
for t in range(300):
    D = np.sort(10 ** RNG.uniform(-3, 2, 3))
    V, _ = np.linalg.qr(RNG.standard_normal((3, 3)) + 1j * RNG.standard_normal((3, 3)))
    mhat = random_csym(scale=10 ** RNG.uniform(-11.5, -10))
    vt = 10 ** RNG.uniform(-13, -9) * np.exp(2j * np.pi * RNG.uniform())
    w = 1.18e14
    Dh = np.sqrt(D)
    Z = (V @ mhat @ V.T) / np.outer(Dh, Dh)
    sig, UZ = takagi(Z)
    rts = roots(sig, vt, w)
    for ch in itertools.product(*[range(len(r)) for r in rts]):
        y = np.array([rts[k][ch[k]] for k in range(3)])
        Y = UZ.conj() @ np.diag(y) @ UZ.conj().T
        G = V.T @ (np.outer(Dh, Dh) * Y) @ V
        worst.append((residual(G, mhat, D, V, vt, w), t, ch, sig[2] / sig[0], D, V, mhat, vt))
worst.sort(key=lambda r: -r[0])
print('five worst double-precision residuals:')
for r in worst[:5]:
    print('  res %.2e  point %d branch %s  cond(Z) = sigma_max/sigma_min = %.2e  D-range %.1e'
          % (r[0], r[1], r[2], r[3], r[4][2] / r[4][0]))
print('correlation check: residual vs cond(Z) quantiles')
arr = np.array([(r[0], r[3]) for r in worst])
for q in (1e3, 1e6, 1e9, 1e12):
    sel = arr[:, 1] < q
    print('  cond < %.0e : max residual %.2e over %d branch-points' % (q, arr[sel, 0].max() if sel.any() else np.nan, sel.sum()))
print('mpmath (dps 50) re-solve of the three worst:')
for r in worst[:3]:
    _, t, ch, cond, D, V, mhat, vt = r
    sols, Zc = reconstruct_mp(mhat, D, V, vt, 1.18e14)
    G = [G for c, G in sols if c == ch][0]
    print('  point %d branch %s : double %.2e -> mpmath %.2e' % (t, ch, r[0], residual(G, mhat, D, V, vt, 1.18e14)))
