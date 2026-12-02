"""W5C information run (deviation D2, added after the frozen verdict; cannot change it): where exactly is the lower
edge of W5's window with the class-N threshold, Delta b = (-10,-15,-15) at M_b = 8.6312e14, at lambda_N = 300?
For every W1 f case: the smallest Lambda_b with a D5 crossing above m_R (bisection in [5e15, 1.3e16]), with one-loop
gauge running (baseline) and with V-2L (two-loop PS terms as w1/v2l.py plus the one-loop step); and M_WR/m_R at the
soft unitarity scale 3.5 f = 7.690e15 under both."""
import sys, math, json, hashlib, pathlib, time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent; ROOT = HERE.parent
sys.path.insert(0, str(ROOT / 'w1'))
from w1_rg import W1, special_starts
from ps_model import fermion_C2
from betacore import yukawa_beta_matrices
from fractions import Fraction as F
T0 = time.time()
def log(*a): print(f'[{time.time() - T0:7.1f} s]', *a, flush=True)
PI = math.pi; KK = 16 * PI * PI
MR = 4.518000e13; G0d = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}; Y3 = 0.458480; LMAX = 2.435e18
DB = np.array([-10.0, -15.0, -15.0]); Mb = 8.6312e14; LUsoft = 7.690e15
w = W1(); C = w.C; sp_ = special_starts(w); nD5 = sp_['D5_R']
H_D5 = np.array(w.M.B.hess(nD5)); vD5 = w.M.B.val(nD5); BV = np.array([w.b['4'], w.b['L'], w.b['R']], float)
def rep4(r): return {'1': (1, F(0), F(0)), '4': (4, F(1, 2), F(15, 8)), '10': (10, F(3), F(9, 2))}[r]
def rep2(r): return {'1': (1, F(0), F(0)), '2': (2, F(1, 2), F(3, 4)), '3': (3, F(2), F(2))}[r]
groups = [('4', F(4)), ('L', F(2)), ('R', F(2))]
weyl = [([rep4('4'), rep2('2'), rep2('1')], 3), ([rep4('4'), rep2('1'), rep2('2')], 3)]
csc = [([rep4('10'), rep2('1'), rep2('3')], 1), ([rep4('10'), rep2('3'), rep2('1')], 1), ([rep4('1'), rep2('2'), rep2('2')], 1)]
def S2(rep, a):
    p = F(1)
    for bb, (dd, T, Cc) in enumerate(rep):
        if bb != a: p *= dd
    return rep[a][1] * p
B2 = np.zeros((3, 3))
for a, (na, CG) in enumerate(groups):
    for c, (nc, CGc) in enumerate(groups):
        v = (-F(34, 3) * CG * CG + sum(m * S2(r, a) * (F(10, 3) * CG + 2 * r[a][2]) for r, m in weyl)
             + sum(m * S2(r, a) * (F(2, 3) * CG + 4 * r[a][2]) for r, m in csc)) if a == c else \
            (sum(m * S2(r, a) * 2 * r[c][2] for r, m in weyl) + sum(m * S2(r, a) * 4 * r[c][2] for r, m in csc))
        B2[a, c] = float(v)
class Piecewise:
    def __init__(self, segs): self.segs = segs
    def sol(self, t):
        for s in self.segs:
            if s.t[0] - 1e-12 <= t <= s.t[-1] + 1e-12: return s.sol(t)
        raise ValueError(t)
def pack(g, fam): return np.array([g['4'], g['L'], g['R']] + [fam[i][s] for i in range(len(fam)) for s in ('f', 'y')])
def unpack(v): return {'4': v[0], 'L': v[1], 'R': v[2]}, [{'f': v[3 + 2 * i], 'y': v[4 + 2 * i]} for i in range((len(v) - 3) // 2)]
def run_up(fam0, loops):
    def rhs(t, v, above):
        g, fam = unpack(v); gv = np.array([g['4'], g['L'], g['R']])
        dg = -(BV + (DB if above else 0.0)) * gv**3 / KK
        if loops == 2:
            dg = dg + gv**3 * (B2 @ (gv * gv) - 4.0 * sum(cp['y']**2 for cp in fam)) / KK**2
        by, res = yukawa_beta_matrices(w.M.Ya, fam, fermion_C2(w.M, g))
        return pack(dict(zip(['4', 'L', 'R'], dg)), [{s: x / KK for s, x in d.items()} for d in by])
    t0, t1, tb = math.log(MR), math.log(LMAX), math.log(Mb)
    s1 = solve_ivp(rhs, (t0, tb), pack(G0d, fam0), args=(False,), method='RK45', rtol=1e-9, atol=1e-12, dense_output=True)
    s2 = solve_ivp(rhs, (tb, t1), s1.y[:, -1], args=(True,), method='RK45', rtol=1e-9, atol=1e-12, dense_output=True)
    w.unpack = unpack
    return Piecewise([s1, s2])
def lam_mR(su, Lb):      # D5 quartic at m_R (negative <=> crossing above m_R)
    w.unpack = unpack
    sd = w.run_down(su, 300.0 * w.cN, Lb, MR)
    vals = np.array([sd.y[:, k] @ vD5 for k in range(len(sd.t))])
    return float(vals.min()), sd
def MWR(su, Lb):
    lm, sd = lam_mR(su, Lb)
    vals = np.array([sd.y[:, k] @ vD5 for k in range(len(sd.t))]); neg = np.where(vals <= 0)[0]
    if not len(neg): return None
    k = neg[0]; ts = sd.t
    tstar = ts[0] if k == 0 else brentq(lambda t: sd.sol(t) @ vD5, ts[k], ts[k - 1], xtol=1e-12)
    cs = sd.sol(tstar); g, fam = unpack(su.sol(tstar))
    ms = np.linalg.eigvalsh(np.tensordot(cs, H_D5, axes=1)); MV = np.linalg.eigvalsh(C.mass2(nD5, {0: g['4'], 1: g['L'], 2: g['R']}))
    mf = []
    for cp in fam: mf += list(np.linalg.svd(cp['f'] * w.M.ys['f'](nD5) + cp['y'] * w.M.ys['y'](nD5), compute_uv=False)**2)
    A = Bc = 0.0
    for m2, n, cst in zip((ms, MV, np.array(mf)), (1.0, 3.0, -2.0), (1.5, 5 / 6, 1.5)):
        m2 = m2[np.abs(m2) > 1e-14]; Bc += n * np.sum(m2**2); A += n * np.sum(m2**2 * (np.log(np.abs(m2)) - cst))
    A /= 64 * PI * PI; Bc /= 64 * PI * PI
    v = math.exp(tstar - A / (2 * Bc) - 0.25)
    return math.sqrt(C.mass2(v * nD5, {0: g['4'], 1: g['L'], 2: g['R']})[18, 18]) / MR
FMAX = [1e-5, 1e-3, 0.03, 0.1, 0.2, 0.3, 0.4, 0.5, 0.5681]; PATS = {'S': (0, 0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}
out = {}
for loops in (1, 2):
    edges = []
    for fm in FMAX:
        for pat in ('S', 'H', 'D'):
            if fm == 1e-5 and pat != 'H':      # the three patterns coincide at f = 1e-5
                continue
            fam0 = [{'f': fm * PATS[pat][i], 'y': (Y3 if i == 2 else 0.0)} for i in range(3)]
            su = run_up(fam0, loops)
            fn = lambda lnL: lam_mR(su, math.exp(lnL))[0]
            lo, hi = math.log(5e15), math.log(1.3e16)
            edge = math.exp(brentq(fn, lo, hi, xtol=1e-4)) if fn(lo) > 0 > fn(hi) else None
            m_soft = MWR(su, LUsoft)
            edges.append(edge)
            out[f'{loops}loop|{fm:g}|{pat}'] = dict(edge=edge, MWR_at_soft=m_soft)
            log(f'{loops}-loop {fm:g} {pat}: lowest Lambda_b with a crossing = {edge:.4e} GeV '
                f'({edge / LUsoft:.3f} x soft Lambda_U); M_WR/m_R at 3.5 f = {m_soft}')
    log(f'{loops}-loop: lower edge range {min(edges):.4e} .. {max(edges):.4e} GeV; soft unitarity scale {LUsoft:.4e}; '
        f'hard (2.5 f) 5.508e15')
json.dump(out, open(HERE / 'w5c_edge_output.json', 'w'), indent=1, default=float)
log('done')
