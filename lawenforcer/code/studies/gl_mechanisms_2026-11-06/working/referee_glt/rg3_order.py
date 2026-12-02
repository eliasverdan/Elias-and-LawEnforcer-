"""Referee check 4 (GL-T): ORDER near the window's lower edge with the referee's own multistart on the full 248-sphere.
V_4(phi) = c . I(phi) at m_R; values and gradients from GL-S's FastVS evaluator (record model code, read-only); the
objective, the starts and the optimiser are new: minimise g(x) = V_4(x/|x|) (gradient P_perp grad V_4(q)/|x|) with
scipy BFGS (run 2: gtol 1e-9, maxiter 1500) from 65 starts (24 Gaussian on the whole space; 8 inside Phi, 8 inside
Sigma, 6 inside Phi+Sigma; 4 each inside Delta_R, Delta_L, Delta_R+Phi; 4 near n_D5; Phi = 1 (the stabiliser-18
direction), Phi_up, Phi_dn). Run 1 (112 starts, gtol 1e-11) was stopped: no point finished in 26 min under load. Distinct minima are
classified by their stabiliser dimension and block norms; the restricted minimum inside the bidoublet block is also
found. Points: the lowest window Lambda_b of (1e-5, H) (5.744 m_R) at three compositions, of (0.4, D) (5.845 m_R), and
the (0.4, D) grid bottom (4.787 m_R) where GL-T's ORDER (b) failed.
Usage: python rg3_order.py"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.optimize import minimize
import rg_lib as R

Mo = R.Model(); C = Mo.C; N = Mo.N; S = Mo.S
BL = {g: np.arange(C.off[g], C.off[g] + 2 * C.nc[g]) for g in ('R', 'L', 'P', 'S')}
allrecs = []
for f in ('SCAN_w0.jsonl', 'SCAN_w1.jsonl'):
    allrecs += [json.loads(l) for l in open(R.GLMF / 'glt' / 'out' / f, encoding='utf-8') if l.strip()]


def find(key, LbmR, y=None, s=None):
    c = [r for r in allrecs if r.get('kind') == 'solution' and r['key'] == key and abs(r['Lb'] / R.MR - LbmR) < 3e-3
         and (y is None or (abs(r['y'] - y) < 1e-4 and abs(r['s'] - s) < 1e-4))]
    return c[0]


def stab(phi, tol=1e-6):
    U = np.einsum('aij,j->ai', C.t, phi)
    sv = np.linalg.svd(U, compute_uv=False)
    return int((sv < tol * max(1.0, sv.max())).sum())


def blocknorms(phi):
    return {g: float(np.linalg.norm(phi[v])) for g, v in BL.items()}


def starts(rng):
    # run 2: 65 starts (run 1, 112 starts at gtol 1e-11, did not finish its first point in 26 min under load)
    out = []
    for _ in range(24):
        out.append(('gauss', rng.normal(size=N)))
    for g, k in (('P', 8), ('S', 8), ('PS', 6), ('R', 4), ('L', 4), ('RP', 4)):
        for _ in range(k):
            x = np.zeros(N)
            for gg in g:
                x[BL[gg]] = rng.normal(size=len(BL[gg]))
            out.append((g, x))
    for _ in range(4):
        out.append(('nD5+', Mo.n + 0.15 * rng.normal(size=N)))
    out.append(('Phi=1', C.assemble({'P': np.eye(2, dtype=complex)})))
    out.append(('Phi_up', C.assemble({'P': np.array([[1, 0], [0, 0]], complex)})))
    out.append(('Phi_dn', C.assemble({'P': np.array([[0, 0], [0, 1]], complex)})))
    return out


def run_point(lab, key, LbmR, y=None, s=None):
    rec = find(key, LbmR, y, s)
    t0 = time.time()
    p = Mo.point(key, rec['Lb'], rec['y'], rec['s'])
    c = p['c']
    fv = R.gr.FastVS(S, c)
    tb = time.time() - t0
    lD = float(c @ S.vD5)
    v0, g0 = fv.val_grad(Mo.n[None, :])
    def obj(x, mask=None):
        r = math.sqrt(x @ x); q = x / r
        v, gr = fv.val_grad(q[None, :]); v = float(v[0]); gr = gr[0]
        gp = (gr - (gr @ q) * q) / r
        if mask is not None:
            gp = gp * mask
        return v, gp
    rng = np.random.default_rng(20261108)
    res = []
    t1 = time.time()
    for i, (tag, x0) in enumerate(starts(rng)):
        m = minimize(obj, x0 / np.linalg.norm(x0), jac=True, method='BFGS', options=dict(gtol=1e-9, maxiter=1500))
        q = m.x / np.linalg.norm(m.x)
        res.append((float(m.fun), tag, q, stab(q)))
        if i % 16 == 15:
            print(f'   ... {i + 1} starts done ({time.time() - t1:.0f} s); lowest so far {min(r[0] for r in res):.6f}', flush=True)
    res.sort(key=lambda z: z[0])
    # restricted to the bidoublet block
    mask = np.zeros(N); mask[BL['P']] = 1.0
    best_P = None
    for _ in range(8):
        x0 = np.zeros(N); x0[BL['P']] = rng.normal(size=8)
        m = minimize(lambda x: obj(x, mask), x0, jac=True, method='BFGS', options=dict(gtol=1e-10, maxiter=1500))
        q = m.x / np.linalg.norm(m.x)
        if best_P is None or m.fun < best_P[0]:
            best_P = (float(m.fun), q, stab(q))
    tm = time.time() - t1
    # distinct minima by value
    dist = []
    for v, tag, q, st in res:
        if not dist or abs(v - dist[-1][0]) > 1e-7:
            dist.append([v, tag, st, blocknorms(q), 1])
        else:
            dist[-1][4] += 1
    print(f'{lab}: {key} Lb {rec["Lb"]:.4e} ({rec["Lb"] / R.MR:.3f} m_R), composition y {rec["y"]:.5f} s {rec["s"]:.5f}; V_4(D5) {lD:.6f} '
          f'(FastVS {float(v0[0]):.6f}); FastVS {tb:.0f} s, multistart {tm:.0f} s', flush=True)
    for v, tag, st, bn, cnt in dist[:6]:
        print(f'   min {v:.6f} (x{cnt}, first from {tag}) stabiliser {st} norms ' + ' '.join(f'{g} {bn[g]:.3f}' for g in bn)
              + f' | minus V_4(D5): {v - lD:+.6f}', flush=True)
    print(f'   bidoublet-block restricted minimum {best_P[0]:.6f} stabiliser {best_P[2]}; minus V_4(D5) {best_P[0] - lD:+.6f} '
          f'({(best_P[0] - lD) / lD * 100:+.2f} %)', flush=True)
    glob = res[0]
    isD5 = abs(glob[0] - lD) < 1e-7 and glob[3] == 12
    return dict(lab=lab, Lb=rec['Lb'], y=rec['y'], s=rec['s'], lamD5=lD, global_min=glob[0], global_stab=glob[3], D5_global=bool(isD5),
                minima=[(v, tag, st, bn, cnt) for v, tag, st, bn, cnt in dist[:8]], P_block_min=best_P[0], P_block_stab=best_P[2])


out = []
for args in (('(1e-5, H) lowest window Lb, multistart composition', '1e-05H_mR', 5.744, 0.45857, 0.24005),
             ('(0.4, D) lowest window Lb', '0.4D_mR', 5.845, 0.47866, 0.01041),
             ('(0.4, D) grid bottom', '0.4D_mR', 4.787),
             ('(1e-5, H) lowest window Lb, tb 0.5 branch + composition', '1e-05H_mR', 5.744, 0.51260, 0.00668),
             ('(1e-5, H) lowest window Lb, tb 0.02 branch - (s 0.72)', '1e-05H_mR', 5.744, 0.45834, 0.71950)):
    out.append(run_point(*args))
    json.dump(R.G.clean(out), open(HERE / 'rg3_order.json', 'w'), indent=1)
print('done', flush=True)
