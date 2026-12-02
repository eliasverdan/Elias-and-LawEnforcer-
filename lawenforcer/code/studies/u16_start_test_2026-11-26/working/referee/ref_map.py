"""Referee check 1: map normalisations, invariants vs engine basis, phase sensitivity, boundedness."""
import sys, pathlib, time
sys.dont_write_bytecode = True
import numpy as np
W = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(W))
import fg_rg as R
import u16map as um

fo = R.FG('RLPSXY'); C = fo.C
rng = np.random.default_rng(12345)
J = um.jac(C)                       # (512, 272) real
G = J.T @ J
print('Gram - I/2 max', np.abs(G - 0.5 * np.eye(C.n)).max())
# per-block weight
for nm in C.nc:
    m = C.mask(nm); print(' block', nm, 'diag mean', G[np.ix_(m, m)].diagonal().mean(), 'offblock max', np.abs(G[np.ix_(m, ~m)]).max())

def I1(S): return np.real(np.trace(S @ S.conj().T))**2
def I2(S): H = S @ S.conj().T; return np.real(np.trace(H @ H))
w1 = w2 = w2m = wn = 0
for k in range(20):
    p = rng.normal(size=C.n) * rng.uniform(0.2, 3)
    v = fo.M.B.val(p)
    S = um.S_of(C, p); Sm = um.S_of(C, p, -1.0)
    w1 = max(w1, abs(v @ fo.NN['I1'] - I1(S)) / I1(S))
    w2 = max(w2, abs(v @ fo.NN['I2'] - I2(S)) / I2(S))
    w2m = max(w2m, abs(v @ fo.NN['I2m'] - I2(Sm)) / I2(Sm))
    wn = max(wn, abs(I1(S) - sum(C.norm2(p, nm) for nm in C.nc)**2) / I1(S))
print('I1 basis vs direct', w1, ' I2', w2, ' I2m', w2m, ' I1 vs (sum|z|^2)^2', wn)
# norm start equivalence
c_norm = fo.norm_start(1.0, 'RLPSXY')
print('NN[I1] vs norm_start(1, all)', np.abs(fo.NN['I1'] - c_norm).max())

# independent equivariance incl. U(1)s: U = exp(i a) on psi_L, exp(i b) on psi_c
def phase_check(a, b):
    U = np.diag([np.exp(1j * a)] * 8 + [np.exp(1j * b)] * 8)
    p = rng.normal(size=C.n); S = um.S_of(C, p); S2 = U @ S @ U.T
    p2 = um.phi_of(C, S2)
    return abs(fo.M.B.val(p2) @ fo.NN['I2'] - fo.M.B.val(p) @ fo.NN['I2'])
print('U(1) phase invariance of engine I2', max(phase_check(*rng.uniform(0, 6, 2)) for _ in range(3)))

# sensitivity to independent block rephasings (field redefinitions not in U(16)):
def rephase(p, nm, al):
    q = p.copy(); z = C.z(p, nm) * np.exp(1j * al); o = C.off[nm]; nc = C.nc[nm]
    q[o:o + nc] = np.sqrt(2) * z.real; q[o + nc:o + 2 * nc] = np.sqrt(2) * z.imag; return q
for nm in C.nc:
    d = 0
    for _ in range(5):
        p = rng.normal(size=C.n); S = um.S_of(C, p); S2 = um.S_of(C, rephase(p, nm, 0.7))
        d = max(d, abs(I2(S2) - I2(S)) / I2(S))
    print(' I2 change under rephasing', nm, 'by 0.7:', d)

# boundedness: sharp ratio extremes
ratios = []
for k in range(3):
    U = np.linalg.qr(rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16)))[0]
    for h in (np.eye(16)[0], np.ones(16) / 16):
        S = U @ np.diag(np.sqrt(h)) @ U.T; ratios.append(I2(S) / I1(S))
print('ratio at rank one / identity', sorted(set(np.round(ratios, 12))))
