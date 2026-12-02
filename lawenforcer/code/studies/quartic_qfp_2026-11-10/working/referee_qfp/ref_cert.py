"""Referee check 1: the certificate. Own code; engine = W1.beta_c; direct functional = model at phi.
Usage: python ref_cert.py"""
import sys, json, time, math
import numpy as np
from ref_lib import Ref, margin, G0, fam_of, MR, IRUDIR, K16
sys.stdout.reconfigure(encoding='utf-8')
r = Ref(); K = r.K; n = r.n
out = {}
t0 = time.time()

# ---- (a) c^T A c >= 0: A(phi) = Gram matrix of the 37 Hessians; compare with sum_m p_m Gm[m] ----
rng = np.random.default_rng(424242)
worst_fit = 0.0; worst_low = np.inf; low_rel = []
kinds = []
for i in range(60):
    phi = rng.normal(size=n)
    if i % 4 == 1: phi[60:] = 0                       # Delta_R only
    if i % 4 == 2: phi[120:] *= 5.0                   # Phi enhanced
    if i % 4 == 3: phi[60:120] = 0                    # Delta_R + Phi
    phi /= np.linalg.norm(phi)
    p = r.p(phi); Ad = r.A_direct(phi); Af = r.A_fit(p)
    worst_fit = max(worst_fit, np.abs(Ad - Af).max() / np.abs(Ad).max())
    lam = np.linalg.eigvalsh(Af); worst_low = min(worst_low, lam[0] / lam[-1]); low_rel.append((i % 4, lam[0], lam[-1]))
print(f'(a) 60 field points (four kinds): A from the fitted Gm against the Gram matrix of the Hessians, worst relative '
      f'difference {worst_fit:.2e}; lowest eigenvalue / largest, worst {worst_low:.3e}')
for kind, name in enumerate(('generic', 'Delta_R only', 'Phi enhanced', 'Delta_R + Phi')):
    ls = [(a, b) for k, a, b in low_rel if k == kind]
    print(f'      {name}: lowest eigenvalue {min(a for a, b in ls):.3e} to {max(a for a, b in ls):.3e}; largest {max(b for a, b in ls):.3e}')
# finite-difference Hessian of V_c at one point, independent of Basis.hess
phi = rng.normal(size=n); phi /= np.linalg.norm(phi); c = rng.normal(size=K)
h = 1e-5; Hfd = np.zeros((n, n))
for a in range(n):
    e = np.zeros(n); e[a] = h
    Hfd[:, a] = (c @ r.B.grad(phi + e) - c @ r.B.grad(phi - e)) / (2 * h)
Han = np.einsum('m,mab->ab', c, r.B.hess(phi))
# gradient against values
v = rng.normal(size=n); gfd = (c @ r.B.val(phi + 1e-6 * v) - c @ r.B.val(phi - 1e-6 * v)) / 2e-6
print(f'    Hessian of V_c: analytic against finite differences of the gradient, relative {np.abs(Hfd - Han).max() / np.abs(Han).max():.2e}; '
      f'gradient against values {abs(gfd - (c @ r.B.grad(phi)) @ v) / abs(gfd):.2e}')
qa = 0.5 * c @ r.A_fit(r.p(phi)) @ c; qb = 0.5 * np.sum(Hfd * Hfd)
print(f'    1/2 c A c = {qa:.10f}; 1/2 tr(V_c\'\'^2) from the finite-difference Hessian = {qb:.10f}')
# engine: the quadratic part of p.F is 1/2 c A c for random phi, c
g, fam = dict(G0), fam_of(0.5, 'D')
s, d = r.sd(g, fam)
wq = 0.0; negs = 0; ntest = 0
for i in range(300):
    phi = rng.normal(size=n); phi /= np.linalg.norm(phi); p = r.p(phi)
    for j in range(20):
        c = rng.normal(size=K) * 10 ** rng.uniform(-2, 1)
        quad = p @ (r.F(c, g, fam) + r.F(-c, g, fam) - 2 * s) / 2
        negs += quad < 0; ntest += 1
print(f'    engine: even part of p.F(c) minus p.s (= 1/2 c A c) negative in {negs} of {ntest} random (phi, c)')
out['a'] = dict(worst_fit=worst_fit, worst_low=worst_low, negs=int(negs), ntest=ntest)

# ---- (b) m at P1: the library direction QFP used, found again here; and directions of my own ----
lib = np.load(IRUDIR / 'iru_cache.npz'); LibX = lib['LibX']
P = np.array([r.p(x) for x in LibX[:3011]])            # the 11 special directions and the first 3000 random ones
print(f'(b) invariants of {len(P)} library directions recomputed here; against the cache: {np.abs(P - lib["LibI"][:len(P)]).max():.2e}')
PI = lib['LibI']
def best_over(Pset, s, d):
    best = (-1e99, -1)
    for j, p in enumerate(Pset):
        A = r.A_fit(p); m, cm, lam = margin(A, p * d, float(p @ s))
        if m is not None and m > best[0]: best = (m, j)
    return best
mB, jB = best_over(PI, s, d)
print(f'    P1: best library direction index {jB}, m = {mB:.6f} (QFP: 0.2488)')
phiB = LibX[jB]
p, A, b, s0 = r.quad_direct(phiB, g, fam)
m_dir, cmin, lam = margin(A, b, s0)
Ae, be, s0e = r.quad_engine(r.p(phiB), g, fam)
m_eng, cmin_e, lam_e = margin(Ae, be, s0e)
print(f'    that direction, straight from the model (no fitted tensor): s0 = {s0:.6f} (gauge {r.gauge_src(phiB, g):.6f}, Yukawa {r.yuk_src(phiB, fam):.6f}), '
      f'm = {m_dir:.8f}; from the engine: s0 = {s0e:.6f}, m = {m_eng:.8f}')
print(f'    field norms^2 (R, L, P): {np.sum(phiB[:60]**2):.3f}, {np.sum(phiB[60:120]**2):.3f}, {np.sum(phiB[120:]**2):.3f}')
print(f'    eigenvalues of A: lowest {lam[0]:.4e}, second {lam[1]:.4e}, third {lam[2]:.4e}, largest {lam[-1]:.4e}; condition number {lam[-1] / lam[0]:.3e}')
print(f'    minimiser: |cmin| = {np.linalg.norm(cmin):.3f}; engine p.F(cmin) = {p @ r.F(cmin, g, fam):.8f}; 1/2 b A^-1 b = {s0 - m_dir:.6f}')
# my own directions: fresh random ones, fraction certified
rng2 = np.random.default_rng(777)
ms = []
for i in range(2000):
    x = rng2.normal(size=n); x /= np.linalg.norm(x); pp = r.p(x)
    m, _, _ = margin(r.A_fit(pp), pp * d, float(pp @ s)); ms.append(m if m is not None else np.nan)
ms = np.array(ms)
print(f'    2000 fresh random unit directions (seed 777): m > 0 for {int(np.sum(ms > 0))}; m from {np.nanmin(ms):.4f} to {np.nanmax(ms):.4f}, median {np.nanmedian(ms):.4f}')
out['b'] = dict(jB=int(jB), m_direct=m_dir, m_engine=m_eng, lam_low=float(lam[0]), lam_high=float(lam[-1]), cmin_norm=float(np.linalg.norm(cmin)),
                fresh_pos=int(np.sum(ms > 0)), fresh_min=float(np.nanmin(ms)), fresh_max=float(np.nanmax(ms)))

# ---- (c) conditioning: a posteriori bound, and 60-digit arithmetic ----
resid = A @ cmin + b
q_at = 0.5 * cmin @ A @ cmin + b @ cmin + s0
print(f'(c) gradient residual at cmin |A cmin + b| = {np.linalg.norm(resid):.3e}; for a convex quadratic the true minimum is at least '
      f'q(cmin) - |r|^2 / (2 lam_min) = {q_at:.10f} - {np.linalg.norm(resid)**2 / (2 * lam[0]):.3e}')
import mpmath as mp
mp.mp.dps = 60
Am = mp.matrix(A.tolist()); bm = mp.matrix(b.tolist())
xm = mp.lu_solve(Am, -bm)
m_mp = mp.mpf(s0) + mp.mpf('0.5') * sum(bm[i] * xm[i] for i in range(K))
print(f'    60-digit solve with the same (double) A, b: m = {mp.nstr(m_mp, 15)}; double: {m_dir:.15f}')
# sensitivity to errors in A: dm = 1/2 cmin^T dA cmin; the fitted and direct A differ by dA
dA = Ae - A
print(f'    A (fit) - A (direct): max |dA| = {np.abs(dA).max():.2e}; 1/2 cmin dA cmin = {0.5 * cmin @ dA @ cmin:.3e}; bound 1/2 |cmin|^2 |dA|_2 = {0.5 * np.linalg.norm(cmin)**2 * np.linalg.norm(dA, 2):.3e}')
# regularised lower bound that needs no inverse of small eigenvalues: drop directions with eigenvalue < eps and check b there
w_, V_ = np.linalg.eigh(A); bt = V_.T @ b
contrib = 0.5 * bt ** 2 / w_
order = np.argsort(-contrib)
print('    1/2 b A^-1 b by eigen-direction (largest five): ' + ', '.join(f'lam {w_[i]:.3e}: {contrib[i]:.5f}' for i in order[:5]))
print(f'    share of the three lowest eigen-directions in 1/2 b A^-1 b: {contrib[:3].sum():.3e} of {contrib.sum():.5f}')
out['c'] = dict(resid=float(np.linalg.norm(resid)), m_mp=float(m_mp), low3=float(contrib[:3].sum()), total=float(contrib.sum()))

# ---- all twelve coupling sets: engine and direct, at QFP's direction ----
w = r.w
su = w.run_up(MR, dict(G0), fam_of(0.5, 'D'), 1.0e16); g4_, fam4_ = w.unpack(su.sol(math.log(1.0e16)))
sets = {'P1': (dict(G0), fam_of(0.5, 'D')), 'P2': (dict(G0), fam_of(0.3, 'H')), 'P3': (dict(G0), fam_of(0.9, 'D')),
        'P4': ({k: float(v) for k, v in g4_.items()}, [{k: float(v) for k, v in f_.items()} for f_ in fam4_]),
        'P0': (dict(G0), fam_of(0.0, 'D', 0.0))}
for fm in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2):
    sets[f'scan:{fm}'] = (dict(G0), fam_of(fm, 'D'))
print('twelve coupling sets, direction index', jB, ': m straight from the model | best m over the whole library (engine)')
out['sets'] = {}
for name, (g_, fam_) in sets.items():
    p, A, b, s0 = r.quad_direct(phiB, g_, fam_); m1, cm, lam = margin(A, b, s0)
    s_, d_ = r.sd(g_, fam_); mb, jb = best_over(PI, s_, d_)
    chk = p @ r.F(cm, g_, fam_)
    print(f'   {name:9s} s0 {s0:.4f}  m {m1:.4f}  engine at minimiser {chk:.4f} | best {mb:.4f} at index {jb}')
    out['sets'][name] = dict(s0=s0, m=m1, best=mb, jbest=int(jb))
print('P4 couplings:', sets['P4'])
json.dump(out, open('ref_cert.json', 'w'), indent=1)
print('sec', round(time.time() - t0, 1))
