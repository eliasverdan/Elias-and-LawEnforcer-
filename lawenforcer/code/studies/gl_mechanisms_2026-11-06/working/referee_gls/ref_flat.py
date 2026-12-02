"""Referee (GL-S), item 4 follow-up: is D5 flat first at mu* (protocol s.3 criterion) at the admissible fits between
F(0.7) and F(0.9) that give Delta_iv(mu*) > 0? Own batched evaluator (value and gradient of V_4 = c . I on many
points), projected gradient descent on the unit sphere of all 248 fields from special and random starts, then L-BFGS
polish of the best starts. Criterion as frozen: min V_4 on the sphere >= -1e-9, or the minimiser is D5 up to parity
and colour-singlet doublets.
Usage: python ref_flat.py  -> ref_flat_output.txt"""
import sys, math, time, json, pathlib
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import minimize
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_lib as rl

M = rl.Model(with_sigma=True, beta_cache=HERE / 'ref_beta_sigma.pkl', verbose=False)
C = M.C; inv = M.inv
PATHS = {}

def val_grad_batch(c, X):
    P = X.shape[0]
    V = np.zeros(P); G = np.zeros((P, C.n))
    T = {f: C.tensor(X, f) for f in inv.groups}
    for m, (slots, spec, neps, part) in enumerate(inv.terms):
        if c[m] == 0:
            continue
        lhs = spec.split('->')[0].split(',')
        b, a = inv._free(spec, 2)
        ns = len(slots)
        ops = [T[f].conj() if cj else T[f] for f, cj in slots] + [rl.EPS2] * neps
        sub = [b + lhs[k] if k < ns else lhs[k] for k in range(len(lhs))]
        sp = ','.join(sub) + '->' + b
        key = (m, 'v', P)
        if key not in PATHS:
            PATHS[key] = np.einsum_path(sp, *ops, optimize='greedy')[0]
        v = np.einsum(sp, *ops, optimize=PATHS[key])
        V += c[m] * (v.real if part == 're' else v.imag)
        for s, (f, cj) in enumerate(slots):
            o2 = list(ops); o2[s] = inv.D[f].conj() if cj else inv.D[f]
            s2 = list(sub); s2[s] = a + lhs[s]
            sp2 = ','.join(s2) + '->' + b + a
            key = (m, s, P)
            if key not in PATHS:
                PATHS[key] = np.einsum_path(sp2, *o2, optimize='greedy')[0]
            g = np.einsum(sp2, *o2, optimize=PATHS[key])
            G[:, C.sl(f)] += c[m] * (g.real if part == 're' else g.imag)
    return V, G

def starts():
    out = {}
    out['D5_R'] = M.nD5
    e = np.zeros(8); e[6] = 1.0
    out['D5_L'] = C.assemble({'L': np.outer(e, e).reshape(4, 2, 4, 2)})
    out['Phi_up'] = C.assemble({'P': np.array([[1, 0], [0, 0]], complex)})
    out['Phi_dn'] = C.assemble({'P': np.array([[0, 1], [0, 0]], complex)})
    out['Phi_diag'] = C.assemble({'P': np.eye(2, dtype=complex)})
    d15 = np.diag([1, 1, 1, -3]) / np.sqrt(12)
    out['Sig15_up'] = C.assemble({'S': np.einsum('ij,ab->ijab', d15, np.array([[1, 0], [0, 0]]))})
    out['Sig15_dn'] = C.assemble({'S': np.einsum('ij,ab->ijab', d15, np.array([[0, 1], [0, 0]]))})
    T = np.zeros((4, 4, 2, 2), complex); T[3, 0, 0, 1] = 1.0; out['Sig_LQ2_a1'] = C.assemble({'S': T})
    T = np.zeros((4, 4, 2, 2), complex); T[0, 3, 0, 0] = 1.0; out['Sig_LQ1_a0'] = C.assemble({'S': T})
    T = np.zeros((4, 4, 2, 2), complex); T[0, 1, 0, 0] = 1.0; out['Sig_oct'] = C.assemble({'S': T})
    e3 = np.zeros(4); e3[3] = 1
    out['Sinv_R'] = C.assemble({'R': np.einsum('ij,ab->iajb', np.outer(e3, e3), np.eye(2))})
    for nm in ('Phi_dn', 'Phi_up', 'Sig15_dn', 'Sig_LQ2_a1'):
        v = out[nm] / np.linalg.norm(out[nm])
        out['D5+' + nm] = M.nD5 + 0.3 * v
    rng = np.random.default_rng(91)
    for k in range(14):
        out[f'rand{k}'] = rng.normal(size=C.n)
    return {k: v / np.linalg.norm(v) for k, v in out.items()}

def sphere_descent(c, X, iters=1500):
    X = X / np.linalg.norm(X, axis=1, keepdims=True)
    eta = np.full(len(X), 0.05)
    f, g = val_grad_batch(c, X)
    for it in range(iters):
        rg = g - np.sum(g * X, axis=1, keepdims=True) * X
        Y = X - eta[:, None] * rg
        Y /= np.linalg.norm(Y, axis=1, keepdims=True)
        fy, gy = val_grad_batch(c, Y)
        ok = fy <= f
        X[ok] = Y[ok]; f[ok] = fy[ok]; g[ok] = gy[ok]
        eta[ok] = np.minimum(eta[ok] * 1.2, 0.5); eta[~ok] *= 0.5
        eta = np.maximum(eta, 1e-12)
        if it % 100 == 99 and np.max(np.linalg.norm(rg, axis=1)) < 1e-10:
            break
    return X, f

def polish(c, x):
    def obj(p):
        r = math.sqrt(p @ p); q = p / r
        v, gr = val_grad_batch(c, q[None, :]); v = v[0]; gr = gr[0]
        gp = (gr - (gr @ q) * q) / r
        return v + (r * r - 1) ** 2, gp + 4 * (r * r - 1) * p
    res = minimize(obj, x, jac=True, method='L-BFGS-B', options=dict(maxiter=5000, gtol=1e-11, ftol=1e-15))
    q = res.x / np.linalg.norm(res.x)
    return val_grad_batch(c, q[None, :])[0][0], q

def orbit(x):
    HR = C.tensor(x, 'R').reshape(8, 8); HL = C.tensor(x, 'L').reshape(8, 8)
    nR, nL = np.linalg.norm(HR), np.linalg.norm(HL)
    nP = np.linalg.norm(C.tensor(x, 'P')); Sg = C.tensor(x, 'S')
    d15 = np.diag([1, 1, 1, -3]) / np.sqrt(12)
    sing = np.einsum('ijab,ij->ab', Sg, d15)                     # colour-singlet part of Sigma
    ncol = math.sqrt(max(np.linalg.norm(Sg) ** 2 - np.linalg.norm(sing) ** 2, 0.0))
    big = HR if nR >= nL else HL
    tk = np.linalg.svd(big, compute_uv=False)
    rank = int((tk > 1e-4 * tk.max()).sum()) if tk.max() > 0 else 0
    U = C.t @ x; sv = np.linalg.svd(U, compute_uv=False); stab = int((sv < 1e-6 * max(1, sv.max())).sum())
    return dict(normR=float(nR), normL=float(nL), normP=float(nP), normS_col=float(ncol), normS_sing=float(np.linalg.norm(sing)),
                rank=rank, stab=stab)

jobs = [(1e16, 0.6219327719, 0.5681, 'D', 0.75), (1e16, 0.6219327719, 0.5681, 'D', 0.8), (1e16, 0.6219327719, 0.5681, 'D', 0.85),
        (1e16, 1.0, 0.5681, 'S', 0.8)]
if len(sys.argv) > 1 and sys.argv[1] == 'speedtest':
    rng = np.random.default_rng(1)
    c = rng.normal(size=M.K); X = rng.normal(size=(26, C.n))
    t = time.time(); V, G = val_grad_batch(c, X); t1 = time.time() - t
    t = time.time(); V, G = val_grad_batch(c, X); t2 = time.time() - t
    Vr = np.array([c @ inv.val(x) for x in X[:2]]); Gr = np.array([c @ inv.grad(x) for x in X[:2]])
    print(f'batched val/grad on 26 points: first {t1:.2f} s, second {t2:.2f} s; check vs Invariants: val {np.abs(V[:2] - Vr).max() / np.abs(Vr).max():.1e}, '
          f'grad {np.abs(G[:2] - Gr).max() / np.abs(Gr).max():.1e}')
    raise SystemExit
t0 = time.time()
out = []
for Lb, lN, fm, pat, s2 in jobs:
    t1 = time.time()
    fit = rl.fit_general(s2, s2)
    fam0 = [{'f': fm * rl.PATS[pat][i], 'y': (fit['y'] if i == 2 else 0.0), 's': (fit['s'] if i == 2 else 0.0)} for i in range(3)]
    su = M.run_up(fam0, Lb); sd = M.run_down(su, lN * M.cN, Lb); G = M.gw(sd, su, Lb)
    c = G['cs']
    st = starts()
    names = list(st)
    X, f = sphere_descent(c, np.array([st[k] for k in names]))
    order = np.argsort(f)
    pol = [polish(c, X[i]) + (names[i],) for i in order[:4]]
    pol.sort(key=lambda z: z[0])
    vbest, xbest, nmb = pol[0]
    info = orbit(xbest)
    sv = {k: float(val_grad_batch(c, st[k][None, :])[0][0]) for k in names if not k.startswith('rand')}
    d5like = (info['rank'] == 1 and min(info['normR'], info['normL']) < 1e-5 * max(info['normR'], info['normL'])
              and info['normS_col'] < 1e-5 * max(info['normR'], info['normL']))
    flat_first = bool(vbest >= -1e-9 or d5like)
    rec = dict(Lb=Lb, lambdaN=lN, fmax=fm, pattern=pat, sin2=s2, y=fit['y'], mustar=G['mustar'], minV=float(vbest),
               from_start=nmb, minimiser=info, D5_like=bool(d5like), flat_first=flat_first, V_at_special_starts=sv,
               best_descent=[(names[i], float(f[i])) for i in order[:6]], sec=round(time.time() - t1, 1))
    out.append(rec)
    print(f"Lb {Lb:.0e} lN {lN} ({fm},{pat}) F({s2}) y {fit['y']:.3f}: mu* {G['mustar']:.4e}; min V_4 on the sphere {vbest:+.3e} "
          f"(from {nmb}); minimiser {info}; D5-like {d5like}; FLAT FIRST {flat_first}  ({rec['sec']} s)", flush=True)
    print('   V_4 at special starts: ' + ', '.join(f'{k} {v:+.4f}' for k, v in sv.items()), flush=True)
    print('   best descent values: ' + ', '.join(f'{k} {v:+.3e}' for k, v in rec['best_descent']), flush=True)
json.dump(out, open(HERE / 'ref_flat.json', 'w'), indent=1, default=float)
print(f'done in {time.time() - t0:.0f} s')
