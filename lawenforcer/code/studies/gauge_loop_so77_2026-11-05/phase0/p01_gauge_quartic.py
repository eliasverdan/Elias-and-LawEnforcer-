"""P0.1: tr M^2, tr M^4 at the special points (two implementations) and multi-start maxima of tr M^4."""
import sys, json, time
import numpy as np
from scipy.optimize import minimize
sys.stdout.reconfigure(encoding='utf-8')
from pscore import *

np.random.seed(20261105)
out = {}

def unit(H):
    return H / np.linalg.norm(H)

e_nu = e8(3, 0)
z_E = (e8(0, 0) + e8(1, 1)) / np.sqrt(2)
c3 = np.zeros(4); c3[3] = 1
c0 = np.zeros(4); c0[0] = 1; c1 = np.zeros(4); c1[1] = 1
u0 = np.zeros(2); u0[0] = 1
points = {
    'D5': unit(np.outer(e_nu, e_nu)),
    'S-invertible decuplet': unit(np.kron(np.outer(c3, c3), np.eye(2))),
    'rank-two colour point': unit(np.kron(np.outer(c0, c0) + np.outer(c1, c1), np.outer(u0, u0))),
    'S8': unit(np.eye(8, dtype=complex)),
    'E': unit(np.outer(z_E, z_E)),
}
B10 = sym_basis('10'); Ball = sym_basis('all'); B6 = sym_basis('6')
print('dims: decuplet', len(B10), 'sextet', len(B6), 'all', len(Ball))
toH10, tophi10, t10 = real_rep(B10)
toHall, tophiall, tall = real_rep(Ball)

print('\n== special points at g4 = gR = 1 ==')
out['points'] = {}
for name, H in points.items():
    tm2, tm4 = trM2_trM4(H)
    phi = tophiall(H)
    f_real, M = trM4_real(phi, tall)
    in10 = np.linalg.norm(P6(H)) < 1e-12
    rec = dict(trM2=float(tm2), trM4_complex=float(tm4), trM4_real=float(f_real), trM2_real=float(np.trace(M)),
               sextet_norm2=float(np.linalg.norm(P6(H))**2), takagi=[float(x) for x in takagi_values(H) if x > 1e-12],
               stab_dim=stabiliser_dim(H), in_decuplet=bool(in10))
    out['points'][name] = rec
    print(f"{name:24s} trM2 = {tm2:.10f}  trM4 = {tm4:.10f}  (real rep: {f_real:.10f}, {np.trace(M):.10f})"
          f"  |P6 H|^2 = {rec['sextet_norm2']:.4f}  stab = {rec['stab_dim']}")

# closed form at D5
def d5_closed(g4, gR):
    x, y = g4**2, gR**2
    return 15*x*x + 12*x*y + 6*y*y

def maximise(t, n, g4, gR, nstart, extra_starts=()):
    best = (-1, None)
    vals = []
    def obj(p):
        r = np.sqrt(p @ p)
        q = p / r
        f, gr = trM4_real_grad(q, t, g4, gR)
        gp = (gr - (gr @ q) * q) / r          # gradient of f(p/|p|)
        return -f + (r * r - 1.0)**2, -gp + 4.0 * (r * r - 1.0) * p
    starts = [v / np.linalg.norm(v) for v in [np.random.randn(n) for _ in range(nstart)] + list(extra_starts)]
    for s in starts:
        res = minimize(obj, s, jac=True, method='L-BFGS-B', options=dict(maxiter=5000, gtol=1e-12, ftol=1e-15))
        q = res.x / np.linalg.norm(res.x)
        v = trM4_real(q, t, g4, gR)[0]
        vals.append(v)
        if v > best[0]:
            best = (v, res.x / np.linalg.norm(res.x))
    return best, np.array(vals)

out['maxima'] = {}
couplings = [(1, 1), (1.06, 1), (1, 1.2), (1.2, 1)]
for space, (t, toH, tophi, n) in {'decuplet': (t10, toH10, tophi10, 2 * len(B10)),
                                  'Sym2(C8)': (tall, toHall, tophiall, 2 * len(Ball))}.items():
    for (g4, gR) in couplings:
        t0 = time.time()
        extra = [tophi(H) for H in points.values() if (space == 'Sym2(C8)' or np.linalg.norm(P6(H)) < 1e-12)]
        (vmax, phimax), vals = maximise(t, n, g4, gR, 200, extra)
        # value is f/|phi|^8 with |phi|^2 = 2 |H|^2  -> convert to unit Frobenius norm: multiply by 2^4
        vmax_unitH = vmax * 4.0  # f at |phi| = 1 equals trM4 at |H| = 1/sqrt2 (quartic in H)
        H = toH(phimax); H = H / np.linalg.norm(H)
        tv = takagi_values(H)
        rank = int((tv > 1e-6 * tv.max()).sum())
        rec = dict(max_trM4=float(vmax_unitH), D5_closed=float(d5_closed(g4, gR)), takagi_rank=rank,
                   sextet_norm2=float(np.linalg.norm(P6(H))**2), stab_dim=stabiliser_dim(H),
                   n_starts=len(vals), n_within_1em6_of_max=int((np.abs(vals*4 - vmax_unitH) < 1e-6).sum()),
                   seconds=round(time.time() - t0, 1))
        out['maxima'][f'{space} g4={g4} gR={gR}'] = rec
        print(f"{space:9s} (g4,gR)=({g4},{gR}): max trM4 = {vmax_unitH:.6f}  D5 closed form = {d5_closed(g4,gR):.6f}"
              f"  rank {rank}, |P6|^2 = {rec['sextet_norm2']:.2e}, stab {rec['stab_dim']}, "
              f"{rec['n_within_1em6_of_max']}/{len(vals)} starts reach it")

json.dump(out, open('p01_output.json', 'w'), indent=1)
print('\nwritten p01_output.json')
