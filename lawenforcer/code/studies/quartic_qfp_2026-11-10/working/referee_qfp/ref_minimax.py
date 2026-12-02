"""Referee check 2, continued: the best certificate from CONVEX COMBINATIONS of field directions.
For weights w_j >= 0 the vector p = sum_j w_j I(phi_j) still has A(p) = sum_j w_j A(phi_j) positive semidefinite, so
m(p) = min_c p.F(c) > 0 still proves that F has no real zero. m is concave in p (a minimum of linear functions), and
   max over the hull of m(p) = min over c of max_j p_j.F(c)      (minimax),
so Frank-Wolfe gives a lower bound L = m(p_k) (a certificate if positive) and an upper bound U = max_j p_j.F(c_k)
(if negative: no combination of these directions can certify, and c_k is a coupling vector whose potential rises
towards the infrared along every sampled direction).
Usage: python ref_minimax.py"""
import sys, json, time, math
import numpy as np
from ref_lib import Ref, G0, Y3, fam_of
sys.stdout.reconfigure(encoding='utf-8')
r = Ref(); K = r.K; t0 = time.time()
P = lambda *a: print(*a, flush=True)
D = np.load('ref_scan_dirs.npz', allow_pickle=True); Pm = D['Pm']; kind = D['kind']; ND = len(Pm)
generic = np.where((kind == 'gauss'))[0]


def mfun(p, s, d):
    A = r.A_fit(p); w, V = np.linalg.eigh(A); null = w < 1e-9 * w[-1]
    b = p * d; bt = V.T @ b
    if null.any() and np.abs(bt[null]).max() > 1e-8 * np.linalg.norm(b):
        return -np.inf, None, w[0]
    c = -V[:, ~null] @ (bt[~null] / w[~null])
    return float(p @ s + 0.5 * b @ c), c, float(w[~null].min())


def fw(g, fam, shift=0.0, iters=400, tol=1e-4):
    s, d = r.sd(g, fam); d = d + shift
    Fq = lambda c: 0.5 * np.einsum('mkl,k,l->m', r.Gm, c, c) + d * c + s
    # start: the best single generic direction
    best = (-np.inf, None)
    for j in generic[:400]:
        m, c, _ = mfun(Pm[j], s, d)
        if m > best[0]: best = (m, j)
    p = Pm[best[1]].copy(); L, c, lam = mfun(p, s, d); U = np.inf; wts = {int(best[1]): 1.0}
    for it in range(iters):
        vals = Pm @ Fq(c); j = int(np.argmax(vals)); U = min(U, float(vals[j]))
        if U < 0 or U - L < tol * max(1.0, abs(L)): break
        # line search on gamma in [0, 0.98] (concave)
        lo, hi = 0.0, 0.98; f = lambda gm: mfun((1 - gm) * p + gm * Pm[j], s, d)[0]
        gr = (math.sqrt(5) - 1) / 2; a, b_ = hi - gr * (hi - lo), lo + gr * (hi - lo); fa, fb = f(a), f(b_)
        for _ in range(40):
            if fa < fb: lo, a, fa = a, b_, fb; b_ = lo + gr * (hi - lo); fb = f(b_)
            else: hi, b_, fb = b_, a, fa; a = hi - gr * (hi - lo); fa = f(a)
        gm = 0.5 * (lo + hi); Lnew, cnew, lamnew = mfun((1 - gm) * p + gm * Pm[j], s, d)
        if Lnew <= L + 1e-14: break
        p = (1 - gm) * p + gm * Pm[j]; L, c, lam = Lnew, cnew, lamnew
        wts = {k_: v * (1 - gm) for k_, v in wts.items()}; wts[j] = wts.get(j, 0.0) + gm
    # engine check of the final certificate
    eng = float(p @ (r.F(c, g, fam) + shift * c))
    kinds = {}
    for k_, v in wts.items(): kinds[str(kind[k_]).split(':')[0]] = kinds.get(str(kind[k_]).split(':')[0], 0.0) + v
    return dict(L=L, U=U, engine=eng, lam_min=lam, n_active=len(wts), it=it, kinds={k_: round(v, 3) for k_, v in kinds.items()}, c=c.tolist(), cnorm=float(np.linalg.norm(c)))


out = {}
def run(tag, g, fam, shift=0.0):
    res = fw(g, fam, shift); out[tag] = res
    word = 'CERTIFIED' if res['L'] > 0 else ('NO CERTIFICATE POSSIBLE on this direction set' if res['U'] < 0 else 'undecided')
    P(f"{tag}: lower {res['L']:+.4f} (engine {res['engine']:+.4f}), upper {res['U']:+.4f}; {res['n_active']} directions, weights by kind {res['kinds']}; lowest eigenvalue {res['lam_min']:.2e}; |c| {res['cnorm']:.2f}: {word}")
    return res

run('P1', dict(G0), fam_of(0.5, 'D'))
run('P0', dict(G0), fam_of(0.0, 'D', 0.0))
run('P3', dict(G0), fam_of(0.9, 'D'))
run('scan:1.2', dict(G0), fam_of(1.2, 'D'))
for pat in ('D', 'S'):
    for y in (0.458, 0.65, 0.8, 1.0, 1.5):
        for f in (1.5, 2.0, 2.5, 3.0, 3.5):
            run(f'f{f}{pat}_y{y}', dict(G0), fam_of(f, pat, y))
for k in (0.2, 0.25, 0.3, 0.35):
    run(f'joint gauge scale {k} at P1 Yukawas', {a: k * v for a, v in G0.items()}, fam_of(0.5, 'D'))
run('box point g 0.48 f1.27D y1.31', {'4': 0.48, 'L': 0.48, 'R': 0.48}, fam_of(1.27, 'D', 1.31))
run('box point g4 0.43 gR 0.51 f1.49D y1.11', {'4': 0.43, 'L': 0.51, 'R': 0.51}, fam_of(1.49, 'D', 1.11))
for x in (-15, -17.5, -20, -25, -30, -40, 60, 80, 100):
    run(f'P1 uniform shift {x}', dict(G0), fam_of(0.5, 'D'), float(x))
for x in (-15, -17.5, -20, -25):
    run(f'P0 uniform shift {x}', dict(G0), fam_of(0.0, 'D', 0.0), float(x))
json.dump(out, open('ref_minimax.json', 'w'))
P('sec', round(time.time() - t0, 1))
