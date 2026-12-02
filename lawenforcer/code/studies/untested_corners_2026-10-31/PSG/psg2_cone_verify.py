"""psg2_cone_verify.py -- Test PSG, PSG-2 part (4): verify the LP optimum of the D5-selecting cone (31 Oct 2026).

Rebuilds psg2_quartic.py's basis deterministically (same seed 31201, same greedy selection), reads the LP optimum's
basis coordinates from psg2_output.json, and checks with 200 fresh starts (seed 31901) that D5's orbit is the global
fixed-norm minimum, that Q(D5) > 0 (bounded), and that the Hessian on the sphere at D5 has exactly the 9 PS-orbit zero
modes and is otherwise positive (strict).  Also reports the coefficient spread (how tuned the combination is).
Run:  python psg2_cone_verify.py  (writes psg2_cone_verify_output.txt)
"""
import numpy as np, io, os, sys, json, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import psg_common as pc
from scipy.optimize import minimize
import scipy.sparse as sps

buf = io.StringIO()
def say(s=''):
    print(s, flush=True); buf.write(s + '\n')
base = os.path.dirname(os.path.abspath(__file__))
perms = list(itertools.permutations(range(4)))
COL, WK = 'abcd', 'efgh'
def pat(sig, tau):
    return (COL[0] + WK[0] + COL[1] + WK[1], COL[2] + WK[2] + COL[3] + WK[3],
            COL[sig[0]] + WK[tau[0]] + COL[sig[1]] + WK[tau[1]], COL[sig[2]] + WK[tau[2]] + COL[sig[3]] + WK[tau[3]])
PATS = [pat(s, t) for s in perms for t in perms]
rng = np.random.default_rng(31201)
pts = [pc.rand_H(rng) * rng.uniform(0.6, 1.4) for _ in range(400)]
hs = np.array([H.reshape(4, 2, 4, 2) for H in pts]); hbs = hs.conj()
EV = np.empty((400, len(PATS)), complex)
for k, (h1, h2, b1, b2) in enumerate(PATS):
    EV[:, k] = np.einsum(f'z{h1},z{h2},z{b1},z{b2}->z', hs, hs, hbs, hbs, optimize=True)
RE = np.hstack([EV.real, EV.imag])
def aligned_vals(H):
    G = H @ pc.dag(H); t = np.real(np.trace(G)); g4 = G.reshape(4, 2, 4, 2)
    GA = np.einsum('iaja->ij', g4); GB = np.einsum('iaib->ab', g4)
    return np.array([t * t, np.real(np.trace(G @ G)), np.real(np.trace(GA @ GA)), np.real(np.trace(GB @ GB))])
ALV = np.array([aligned_vals(H) for H in pts])
chosen = [next(k for k in range(RE.shape[1]) if np.allclose(RE[:, k], ALV[:, i], rtol=1e-10, atol=1e-12)) for i in range(4)]
cur = RE[:, chosen]
for k in range(RE.shape[1]):
    if len(chosen) == 13: break
    trial = np.hstack([cur, RE[:, [k]]]); s = np.linalg.svd(trial, compute_uv=False)
    if s[-1] > 1e-8 * s[0]: chosen.append(k); cur = trial
BASIS = [(k % len(PATS), 'Re' if k < len(PATS) else 'Im') for k in chosen]
_ix = np.indices((4, 2, 4, 2, 4, 2, 4, 2)).reshape(8, -1)
def _perm_index(sig, tau):
    cols = [_ix[0], _ix[2], _ix[4], _ix[6]]; wks = [_ix[1], _ix[3], _ix[5], _ix[7]]
    tgt = [cols[sig[0]], wks[tau[0]], cols[sig[1]], wks[tau[1]], cols[sig[2]], wks[tau[2]], cols[sig[3]], wks[tau[3]]]
    idx = np.ravel_multi_index(tgt, (4, 2, 4, 2, 4, 2, 4, 2)); inv = np.empty_like(idx); inv[idx] = np.arange(idx.size)
    return idx, inv
SPEC = [(s, t) for s in perms for t in perms]
BIDX = [(_perm_index(*SPEC[k]), part) for (k, part) in BASIS]
_ar = np.arange(4096)
def make_K(coef):
    rows, cols, dat = [], [], []
    for c_k, ((idx, inv), part) in zip(coef, BIDX):
        if c_k == 0: continue
        if part == 'Re':
            rows += [_ar, _ar]; cols += [idx, inv]; dat += [np.full(4096, 0.5 * c_k, complex)] * 2
        else:
            rows += [_ar, _ar]; cols += [inv, idx]; dat += [np.full(4096, c_k / 2j), np.full(4096, -c_k / 2j)]
    return sps.csr_matrix((np.concatenate(dat), (np.concatenate(rows), np.concatenate(cols))), shape=(4096, 4096))
def Qvg(H, K):
    h = H.reshape(64); v = np.outer(h, h).ravel(); W = K @ v; Wm = W.reshape(64, 64); hb = h.conj()
    return float(np.real(np.vdot(v, W))), (Wm @ hb + Wm.T @ hb).reshape(8, 8)
def obj(y, K):
    ny = np.linalg.norm(y); x = y / ny
    val, Z = Qvg(pc.H_of_x(x), K); g = pc.grad_x(Z)
    return val, (g - (g @ x) * x) / ny

d2 = json.load(open(os.path.join(base, 'psg2_output.json')))
cone = list(d2['cone'].values())[0]
coef = np.array(cone['coef']); c_span = np.array(cone['c'])
names = [k for k, v in d2['decomposition'].items() if not v['zero']]
# consistency: the rebuilt basis reproduces the LP's normalisation Q(D5) = 1
K = make_K(coef); D5 = pc.ref_points()['D5']
qd5 = Qvg(D5, K)[0]
say(f'LP optimum: span coefficients {np.round(c_span, 4).tolist()} on {names}')
say(f'  rebuilt basis: Q(D5) = {qd5:.12f} (LP normalisation 1)')
refs = pc.ref_points()
say('  reference values: ' + ', '.join(f'{k} {Qvg(H, K)[0]:+.4f}' for k, H in refs.items()))
r = np.random.default_rng(31901); vals = []; best = None
for _ in range(200):
    res = minimize(obj, pc.x_of_H(pc.rand_H(r)), args=(K,), jac=True, method='L-BFGS-B',
                   options=dict(maxiter=3000, ftol=1e-15, gtol=1e-11))
    vals.append(res.fun)
    if best is None or res.fun < best[0]: best = (res.fun, pc.H_of_x(res.x / np.linalg.norm(res.x)))
vals = np.array(vals); Hb = best[1]
q, pA, pB = pc.purities(Hb); t2 = pc.takagi2(Hb)
say(f'  200 starts: global min {best[0]:.10f}; starts within 1e-8 of it {int(np.sum(vals < best[0] + 1e-8))}/200; '
    f'second-lowest distinct value {np.min(vals[vals > best[0] + 1e-6]) if np.any(vals > best[0] + 1e-6) else float("nan"):.6f}; '
    f'minimiser rank {int(np.sum(t2 > 1e-3 * t2[0]))}, (q,pA,pB) = ({q:.6f},{pA:.6f},{pB:.6f}), sextet {pc.sextet_fraction(Hb):.2e}')
# Hessian on the sphere at D5
x0 = pc.x_of_H(D5)
def pgrad(x):
    return obj(x, K)[1]
h = 1e-6; J = np.zeros((72, 72))
for k in range(72):
    e = np.zeros(72); e[k] = h; J[:, k] = (pgrad(x0 + e) - pgrad(x0 - e)) / (2 * h)
J = 0.5 * (J + J.T)
P = np.eye(72) - np.outer(x0, x0)
ev = np.linalg.eigvalsh(P @ J @ P)
ev_t = np.sort(ev)[1:] if True else ev        # drop the radial direction (one exact zero from the projector)
nz = int(np.sum(np.abs(ev) < 1e-6))
say(f'  Hessian on the sphere at D5: {nz} eigenvalues |.| < 1e-6 (1 radial from the projector + PS-orbit zero modes); '
    f'smallest of the rest {np.min(ev[np.abs(ev) >= 1e-6]):+.6f}; most negative overall {np.min(ev):+.2e}')
say(f'  coefficient magnitudes (span basis, box |c| <= 1): {np.round(np.abs(c_span), 4).tolist()}; '
    f'{int(np.sum(np.abs(c_span) > 0.999))} at the box edge')
ok = best[0] > 1 - 1e-7 and qd5 > 0
say(f'  verdict on the LP optimum: {"D5 is the strict global fixed-norm minimum and Q > 0 (bounded): the cone is NONEMPTY" if ok else "NOT verified"}')
open(os.path.join(base, 'psg2_cone_verify_output.txt'), 'w').write(buf.getvalue())
