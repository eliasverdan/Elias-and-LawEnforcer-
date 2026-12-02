"""Referee check 2 (reach) and 3 (shifts): the best certificate margin over my own direction set, scanned over the
couplings. The direction data (p_j and a factor of A_j^+) do not depend on the couplings, so a coupling set costs
milliseconds. Singular A (special directions) is handled with the pseudo-inverse: the bound holds iff b is in the
range of A; a component of b in the null space gives no certificate (m = -inf).
Usage: python ref_scan.py"""
import sys, json, time, math
import numpy as np
from ref_lib import Ref, G0, Y3, fam_of, MR, PATS
import w1_rg
sys.stdout.reconfigure(encoding='utf-8')
r = Ref(); K = r.K; n = r.n; t0 = time.time()
P = lambda *a: print(*a, flush=True)

# ---------------- directions ----------------
rng = np.random.default_rng(31337)
sp = w1_rg.special_starts(r.w); names = list(sp)
X = [sp[k] for k in names]
kind = ['special:' + k for k in names]
def unit(x): return x / np.linalg.norm(x)
for i in range(2500):
    X.append(unit(rng.normal(size=n))); kind.append('gauss')
for i in range(2500):                                     # field weights spread over the simplex
    w = rng.dirichlet((1, 1, 1)); x = rng.normal(size=n)
    for (a, b_), wt in zip(((0, 60), (60, 120), (120, 128)), w):
        x[a:b_] *= math.sqrt(wt) / np.linalg.norm(x[a:b_])
    X.append(x); kind.append('simplex')
for i in range(400):                                      # Delta_R + Phi, Delta_L = 0
    w = rng.dirichlet((1, 1)); x = rng.normal(size=n); x[60:120] = 0
    x[:60] *= math.sqrt(w[0]) / np.linalg.norm(x[:60]); x[120:] *= math.sqrt(w[1]) / np.linalg.norm(x[120:])
    X.append(x); kind.append('RP')
for i in range(300):
    x = rng.normal(size=n); x[60:] = 0; X.append(unit(x)); kind.append('R')
for i in range(300):
    x = rng.normal(size=n); x[120:] = 0; X.append(unit(x)); kind.append('RL')
for i in range(100):
    x = rng.normal(size=n); x[:120] = 0; X.append(unit(x)); kind.append('P')
X = np.array(X); kind = np.array(kind); ND = len(X)
Pm = np.array([r.p(x) for x in X])
WP = np.zeros((ND, K, K)); nnull = np.zeros(ND, int); lamlow = np.zeros(ND)
BIG = 1e8
for j in range(ND):
    A = r.A_fit(Pm[j]); w, V = np.linalg.eigh(A)
    null = w < 1e-9 * w[-1]; nnull[j] = null.sum(); lamlow[j] = w[~null].min()
    sc = np.where(null, BIG, 1.0 / np.sqrt(np.where(null, 1.0, w)))
    WP[j] = Pm[j][:, None] * (V * sc[None, :])
P(f'{ND} directions prepared in {time.time() - t0:.0f} s; kinds: ' + ', '.join(f'{k} {int((kind == k).sum())}' for k in ('gauss', 'simplex', 'RP', 'R', 'RL', 'P')) + f', special {len(names)}')
P('null-space dimension of A by kind: ' + ', '.join(f'{k} {sorted(set(nnull[kind == k].tolist()))}' for k in ('gauss', 'simplex', 'RP', 'R', 'RL', 'P')))

def margins(s, d):
    q = np.einsum('jkl,k->jl', WP, d)
    return Pm @ s - 0.5 * np.sum(q * q, axis=1)

def best(g, fam, shift=0.0):
    s, d = r.sd(g, fam); m = margins(s, d + shift)
    j = int(np.argmax(m)); return float(m[j]), j, s, d, m

out = {}
# ---------------- P1: who certifies ----------------
g, fam = dict(G0), fam_of(0.5, 'D'); mb, jb, s, d, m = best(g, fam)
P(f'P1: best m {mb:.4f} at direction {jb} ({kind[jb]}); by kind (max m, share with m > 0):')
for k in ('gauss', 'simplex', 'RP', 'R', 'RL', 'P'):
    sel = kind == k; P(f'    {k:8s} max {m[sel].max():+.4f}  min {m[sel].min():+.4e}  share m > 0: {np.mean(m[sel] > 0):.3f}')
P('  special directions (pseudo-inverse; -inf-like values mean b is not in the range of A):')
for i, k in enumerate(names):
    P(f'    {k:16s} p.s {Pm[i] @ s:+.4f}  m {m[i]:+.4e}  null dim {nnull[i]}')
# check the pseudo-inverse bound against the engine for the best special / restricted directions
rngc = np.random.default_rng(5)
for j in [int(np.argmax(np.where(kind == k, m, -np.inf))) for k in ('R', 'RP', 'RL')] + list(range(len(names))):
    if m[j] < -1e3: continue
    vals = [Pm[j] @ r.F(rngc.normal(size=K) * 10 ** rngc.uniform(-2, 1.5), g, fam) for _ in range(4000)]
    A = r.A_fit(Pm[j]); cm = -np.linalg.pinv(A, rcond=1e-9) @ (Pm[j] * d)
    P(f'    engine check, direction {j} ({kind[j]}): m {m[j]:.6f}; p.F at the pseudo-inverse minimiser {Pm[j] @ r.F(cm, g, fam):.6f}; lowest of 4000 random c {min(vals):.6f}')
out['P1'] = dict(best=mb, jbest=jb, kind=str(kind[jb]), special={k: float(m[i]) for i, k in enumerate(names)})

# ---------------- scans ----------------
def line(tag, g, fam, shift=0.0):
    mb, jb, s, d, m = best(g, fam, shift)
    return dict(tag=tag, m=mb, j=jb, kind=str(kind[jb]), frac_pos=float(np.mean(m > 0)), ps=float(Pm[jb] @ s))

def scan(title, items):
    P(title); res = []
    for tag, g, fam in items:
        res.append(line(tag, g, fam))
    P('   ' + '  '.join(f"{x['tag']}:{x['m']:+.3f}" for x in res))
    # first sign change
    for a, b_ in zip(res, res[1:]):
        if (a['m'] > 0) != (b_['m'] > 0):
            P(f"   sign change between {a['tag']} and {b_['tag']}")
    return res

fs = [round(0.1 * i, 2) for i in range(0, 36)]
for pat in ('D', 'H', 'S'):
    out[f'f_{pat}'] = scan(f'f_max scan, pattern {pat}, W1 gauge couplings, y3 = {Y3}: tag = f_max', [(f'{f}', dict(G0), fam_of(f, pat)) for f in fs])
for pat in ('D',):
    fine = [round(1.2 + 0.02 * i, 2) for i in range(0, 41)]
    out['f_D_fine'] = scan('fine f_max scan, pattern D', [(f'{f}', dict(G0), fam_of(f, pat)) for f in fine])
ys = [round(0.1 * i, 2) for i in range(0, 31)]
out['y_f0.5'] = scan('y3 scan at f = 0.5 D: tag = y3', [(f'{y}', dict(G0), fam_of(0.5, 'D', y)) for y in ys])
out['y_f0'] = scan('y3 scan at f = 0: tag = y3', [(f'{y}', dict(G0), fam_of(0.0, 'D', y)) for y in ys])
ks = [0.25, 0.35, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5, 2.0, 3.0, 4.0]
out['joint'] = scan('gauge couplings scaled jointly by k at P1 Yukawas (f 0.5 D, y3): tag = k', [(f'{k}', {a: k * v for a, v in G0.items()}, fam_of(0.5, 'D')) for k in ks])
out['g4'] = scan('g4 scaled by k, gL = gR fixed (P1 Yukawas): tag = k', [(f'{k}', {'4': k * G0['4'], 'L': G0['L'], 'R': G0['R']}, fam_of(0.5, 'D')) for k in ks])
out['gLR'] = scan('gL = gR scaled by k, g4 fixed (P1 Yukawas): tag = k', [(f'{k}', {'4': G0['4'], 'L': k * G0['L'], 'R': k * G0['R']}, fam_of(0.5, 'D')) for k in ks])
out['gR_only'] = scan('gR scaled by k, g4 and gL fixed (parity broken; P1 Yukawas): tag = k', [(f'{k}', {'4': G0['4'], 'L': G0['L'], 'R': k * G0['R']}, fam_of(0.5, 'D')) for k in ks])
out['g4_gauge_only'] = scan('gauge only (f = y = 0), g4 scaled by k: tag = k', [(f'{k}', {'4': k * G0['4'], 'L': G0['L'], 'R': G0['R']}, fam_of(0.0, 'D', 0.0)) for k in ks + [0.0, 0.1, 6.0, 10.0, 30.0]])
out['gLR_zero'] = scan('gauge only, gL = gR = k x 0.540755 with g4 fixed: tag = k', [(f'{k}', {'4': G0['4'], 'L': k * G0['L'], 'R': k * G0['R']}, fam_of(0.0, 'D', 0.0)) for k in [0.0, 0.01, 0.03, 0.1, 0.2, 0.3]])

# random box
rngb = np.random.default_rng(99); box = []
for i in range(4000):
    g = {'4': rngb.uniform(0.3, 1.2)}; g['L'] = g['R'] = rngb.uniform(0.3, 1.2)
    fm = rngb.uniform(0, 1.5); pat = ('D', 'H', 'S')[rngb.integers(3)]; y = rngb.uniform(0, 1.5)
    mb, jb, s, d, m = best(g, fam_of(fm, pat, y))
    box.append((g['4'], g['R'], fm, pat, y, mb))
neg = [b_ for b_ in box if b_[5] <= 0]
P(f'random box (g4, gL = gR in [0.3, 1.2]; f_max in [0, 1.5], pattern D/H/S; y3 in [0, 1.5]): best m <= 0 at {len(neg)} of {len(box)} points')
if neg:
    P('   Yukawa-to-gauge ratios at the negative points: f_max/gbar from %.2f, y3/gbar from %.2f (gbar = sqrt(g4 gR)); by pattern %s'
      % (min(b_[2] / math.sqrt(b_[0] * b_[1]) for b_ in neg), min(b_[4] / math.sqrt(b_[0] * b_[1]) for b_ in neg),
         {p_: sum(1 for b_ in neg if b_[3] == p_) for p_ in 'DHS'}))
    P('   lowest (f_max/gbar)^4 + (y3/gbar)^4-like indicators among negative points: ' +
      '; '.join(f'g4 {b_[0]:.2f} gR {b_[1]:.2f} f {b_[2]:.2f}{b_[3]} y {b_[4]:.2f} m {b_[5]:+.3f}' for b_ in sorted(neg, key=lambda z: max(z[2], z[4]) / math.sqrt(z[0] * z[1]))[:8]))
out['box'] = dict(n=len(box), neg=len(neg), pts=[[float(a) if not isinstance(a, str) else a for a in b_] for b_ in box])

# ---------------- reduction: shifts ----------------
P('gauge b:', {k_: round(float(v), 4) for k_, v in r.w.b.items()})
g, fam = dict(G0), fam_of(0.5, 'D')
dg, dfam, _ = r.w.beta_gy(g, fam)
K16 = 16 * math.pi ** 2
sh = {f'g{a}': 2 * r.w.b[a] * g[a] ** 2 for a in ('4', 'R')}
sh['f(fam 1)'] = -2 * K16 * dfam[0]['f'] / fam[0]['f']; sh['f(fam 3)'] = -2 * K16 * dfam[2]['f'] / fam[2]['f']; sh['y3'] = -2 * K16 * dfam[2]['y'] / fam[2]['y']
P('P1: shift x = -16 pi^2 d ln h / dt for c = rho h, h = g4^2, gR^2, f^2, y3^2: ' + ', '.join(f'{k_} {v:+.3f}' for k_, v in sh.items()))
P('   16 pi^2 beta_f / f = %.4f (family 1), %.4f (family 3); 16 pi^2 beta_y / y = %.4f' % (K16 * dfam[0]['f'] / fam[0]['f'], K16 * dfam[2]['f'] / fam[2]['f'], K16 * dfam[2]['y'] / fam[2]['y']))
out['shifts_P1'] = {k_: float(v) for k_, v in sh.items()}
for k_, v in sh.items():
    P(f'   shift {k_} ({v:+.3f}): best m {best(g, fam, v)[0]:+.4f}')
xs = [-40, -30, -25, -20, -17.5, -15, -12.5, -10, -5, 0, 5, 10, 25, 40, 60, 100]
P('P1, uniform shift x: ' + '  '.join(f'{x}:{best(g, fam, x)[0]:+.3f}' for x in xs))
P('P0, uniform shift x: ' + '  '.join(f'{x}:{best(dict(G0), fam_of(0.0, "D", 0.0), x)[0]:+.3f}' for x in xs))
out['uniform_P1'] = {str(x): best(g, fam, x)[0] for x in xs}
# non-uniform shifts: each quartic tied to its own reference coupling, x_m in [lo, hi]; vertices and random points
s, d = r.sd(g, fam)
for lo, hi in ((-2.2, 3.1), (-5.0, 5.0), (-10.0, 10.0)):
    worst = np.inf
    for trial in range(400):
        x = rngb.choice([lo, hi], size=K) if trial % 2 == 0 else rngb.uniform(lo, hi, size=K)
        worst = min(worst, float(margins(s, d + x).max()))
    # by field type: shift depends on the degrees (R, L, P): x_m = deg . xi
    worst2 = np.inf
    for trial in range(400):
        xi = rngb.uniform(lo, hi, size=3) / 4.0; xi[1] = xi[0] if trial % 2 == 0 else xi[1]
        worst2 = min(worst2, float(margins(s, d + r.deg @ xi).max()))
    P(f'P1, non-uniform shifts x_m in [{lo}, {hi}]: lowest best-m over 400 draws {worst:+.4f}; shifts by field type (x_m = deg_m . xi) lowest {worst2:+.4f}')
    out[f'nonuniform_{lo}_{hi}'] = dict(worst=worst, worst_type=worst2)
# partial reduction, leading order: the other gauge coupling and the Yukawas switched off
for tag, gg, a in (('g4 only (gL = gR = 0)', {'4': G0['4'], 'L': 0.0, 'R': 0.0}, '4'), ('gL = gR only (g4 = 0)', {'4': 0.0, 'L': G0['L'], 'R': G0['R']}, 'R')):
    fam0 = fam_of(0.0, 'D', 0.0)
    for shift in (0.0, 2 * r.w.b[a] * G0[a] ** 2):
        mb, jb, s_, d_, m_ = best(gg, fam0, shift)
        P(f'partial reduction, {tag}, shift {shift:+.3f}: best m {mb:+.4e} at direction {jb} ({kind[jb]}); share of directions with m > 0: {np.mean(m_ > 0):.3f}; '
          f'best by kind: ' + ', '.join(f'{k_} {m_[kind == k_].max():+.3e}' for k_ in ('gauss', 'simplex', 'RP', 'R', 'RL', 'P')))
        out[f'partial_{a}_{shift:.3f}'] = dict(best=mb, kind=str(kind[jb]))
json.dump(out, open('ref_scan.json', 'w'))
np.savez('ref_scan_dirs.npz', X=X, kind=kind, Pm=Pm)
P('sec', round(time.time() - t0, 1))
