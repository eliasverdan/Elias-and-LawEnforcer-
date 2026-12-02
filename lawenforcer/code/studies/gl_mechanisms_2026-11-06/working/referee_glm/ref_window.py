"""Referee GL-M, check 2: the strong-limit window with Sigma inside the norm and the class-N boost step, with the
referee's own step and edge finding on GL-S's engine (gls/gls_rg.py: model, quartic beta_c (GL-S's original, not GL-M's
vectorised copy), Yukawa beta, cw_AB; imported read-only, no bytecode written).
Own parts:
  - gauge couplings at one loop in closed form, with the step b -> b + c T above M_b (T = (4, 6, 6)), b from
    ref_coeffs.py (-2/3, -26/3, -26/3);
  - Yukawas integrated with those gauge couplings (DOP853, rtol 1e-11);
  - quartics run down from lambda_N c_N at Lambda_b (DOP853, rtol 1e-10);
  - crossing edge: brentq on lambda_D5(m_R) as a function of ln Lambda_b (W1's convention: mu* > m_R);
  - upper edge: brentq on ln M_WR(mu*) - ln(1.7 m_R); M_WR from the vector mass matrix (index checked against the
    eigenvalues), method 1 (mu*) and method 2 (2 mu*) as W1.
Usage: python ref_window.py <job> [<job> ...]   jobs: PA_1e-5_H, PA_0.5681_D, PC_1e-5_H, ... ; output ref_window.jsonl"""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
HERE = pathlib.Path(__file__).resolve().parent
GLS = HERE.parents[1] / 'gls'
sys.path.insert(0, str(GLS))
import gls_rg as gr          # noqa: E402  (GL-S engine, read-only)

PI = math.pi; K = 16 * PI * PI
MR = 4.518e13; BAND = (0.6 * MR, 1.7 * MR)
G0 = np.array([0.568090, 0.540755, 0.540755])
B1L = np.array([-2 / 3, -26 / 3, -26 / 3]); TV = np.array([4.0, 6.0, 6.0])
PATS = {'S': (0, 0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}
POINTS = {'PA': dict(M_b=1.003331e15, f=2.459737e15), 'PC': dict(M_b=5.08277e13, f=1.29432e14)}

S = gr.GLS('sigma')
assert np.allclose([S.b['4'], S.b['L'], S.b['R']], B1L, atol=1e-10), S.b

# index of W_R in the vector mass matrix: check once
_M2 = S.C.mass2(1.0 * S.nD5, {0: 0.6, 1: 0.5, 2: 0.55})
_ev = np.linalg.eigvalsh(_M2)
IDX_WR = 18
assert np.abs(np.delete(_M2[IDX_WR], IDX_WR)).max() < 1e-12 and np.min(np.abs(_ev - _M2[IDX_WR, IDX_WR])) < 1e-12
_M2b = S.C.mass2(1.0 * S.nD5, {0: 0.9, 1: 0.3, 2: 0.55})
assert abs(_M2b[IDX_WR, IDX_WR] - _M2[IDX_WR, IDX_WR]) < 1e-14     # depends on g_R only
print('W_R index check: M2[18,18]/g_R^2 per unit vev^2 =', _M2[IDX_WR, IDX_WR] / 0.55 ** 2, flush=True)


class UpRun:
    def __init__(self, fam0, Mb, c, top=1e17):
        self.tR = math.log(MR); self.tb = math.log(Mb); self.c = c
        self.inv0 = 1 / G0 ** 2
        self.invb = self.inv0 + 2 * B1L * (max(self.tb, self.tR) - self.tR) / K
        names = S.names; self.names = names; nf = len(fam0)
        y0 = np.array([fam0[i][s] for i in range(nf) for s in names])

        def unpack(v):
            return [{s: v[len(names) * i + j] for j, s in enumerate(names)} for i in range(nf)]
        self.unpack_y = unpack

        def rhs(t, v):
            g = self.g(t)
            _, dfam, res = S.beta_gy(g, unpack(v))
            return np.array([d[s] for d in dfam for s in names])
        self.sol = solve_ivp(rhs, (self.tR, math.log(top)), y0, method='DOP853', rtol=1e-11, atol=1e-13, dense_output=True)
        assert self.sol.status == 0

    def g(self, t):
        if t <= self.tb:
            inv = self.inv0 + 2 * B1L * (t - self.tR) / K
        else:
            inv = self.invb + 2 * (B1L + self.c * TV) * (t - self.tb) / K
        gv = 1 / np.sqrt(inv)
        return {'4': gv[0], 'L': gv[1], 'R': gv[2]}

    def fam(self, t):
        return self.unpack_y(self.sol.sol(t))


def down(up, Lb, lN):
    c0 = lN * S.cN

    def rhs(t, c):
        return S.beta_c(c, up.g(t), up.fam(t))
    return solve_ivp(rhs, (math.log(Lb), math.log(MR)), c0, method='DOP853', rtol=1e-10, atol=1e-12, dense_output=True)


def lamD5(sd, t):
    return float(sd.sol(t) @ S.vD5)


def gw(up, Lb, lN=1e4, facs=(1.0, 2.0)):
    sd = down(up, Lb, lN)
    tR, tL = math.log(MR), math.log(Lb)
    ts = np.linspace(tL, tR, 600)
    v = np.array([lamD5(sd, t) for t in ts])
    out = dict(lam_mR=float(v[-1]), monotone=bool(np.all(np.diff(v) <= 1e-12 * max(1, np.abs(v).max()))))
    neg = np.where(v <= 0)[0]
    if not len(neg):
        out['cross'] = False
        return out
    k = neg[0]
    ts_ = ts[0] if k == 0 else brentq(lambda t: lamD5(sd, t), ts[k], ts[k - 1], xtol=1e-13)
    cs = sd.sol(ts_); g = up.g(ts_); fam = up.fam(ts_)
    A, B, _ = S.cw_AB(cs, g, fam)
    out.update(cross=True, mustar=math.exp(ts_), A=A, B=B)
    M = {}
    for fac in facs:
        tmu = min(max(ts_ + math.log(fac), tR), tL)
        c = sd.sol(tmu); gg = up.g(tmu); ff = up.fam(tmu); lam = c @ S.vD5
        A2, B2, _ = S.cw_AB(c, gg, ff)
        phi = math.exp(tmu - (lam + A2) / (2 * B2) - 0.25)
        M2 = S.C.mass2(phi * S.nD5, {0: gg['4'], 1: gg['L'], 2: gg['R']})
        M[fac] = math.sqrt(M2[IDX_WR, IDX_WR])
    out['MWR'] = M
    return out


def window(up, lN=1e4, xtol=1e-6, scan=(1.0e15, 1.25e15, 1.6e15, 2.0e15, 2.5e15, 3.2e15, 4.0e15)):
    cache = {}

    def P(x):
        key = round(x, 10)
        if key not in cache:
            cache[key] = gw(up, math.exp(x), lN)
        return cache[key]
    xs = [math.log(s) for s in scan]
    recs = [P(x) for x in xs]
    # crossing edge: lambda_D5(m_R) changes sign
    lam = [r['lam_mR'] for r in recs]
    i = next(j for j in range(1, len(xs)) if lam[j - 1] > 0 >= lam[j])
    xc = brentq(lambda x: P(x)['lam_mR'], xs[i - 1], xs[i], xtol=xtol)
    res = dict(L_cross=math.exp(xc))
    xa = xc + 1e-5
    res['MWR_edge_over_mR'] = P(xa)['MWR'][1.0] / MR
    for fac in (1.0, 2.0):
        fn = lambda x: math.log(P(x)['MWR'][fac] / BAND[1])
        js = [j for j in range(len(xs)) if xs[j] > xa]
        pts = [xa] + [xs[j] for j in js]
        hi = None
        for a, b in zip(pts[:-1], pts[1:]):
            if fn(a) < 0 <= fn(b):
                hi = math.exp(brentq(fn, a, b, xtol=xtol)); break
        res[f'L_hi_{fac}'] = hi
    res['n_evals'] = len(cache)
    res['B_edge'] = P(xa)['B']; res['monotone_all'] = all(r.get('monotone', True) for r in cache.values())
    return res


if __name__ == '__main__':
    fit = gr.fit_F(0.5)
    out = open(HERE / 'ref_window.jsonl', 'a', encoding='utf-8')
    for job in sys.argv[1:]:
        pname, fm, pat = job.split('_'); fm = float(fm)
        p = POINTS[pname]
        fam = [{'f': fm * PATS[pat][i], 'y': fit['y'] if i == 2 else 0.0, 's': fit['s'] if i == 2 else 0.0} for i in range(3)]
        t0 = time.time()
        top = 1e17 if fm <= 0.5681 else 4e16        # beyond W1's grid (referee exploration): run up only past the scan
        up = UpRun(fam, p['M_b'], -2.5, top=top)
        fmax_top = max(abs(d['f']) for d in up.fam(math.log(top)))
        if fm <= 0.5681:
            W = window(up)
        else:
            W = window(up, scan=(1.0e15, 1.6e15, 2.5e15, 3.2e15, 4.0e15, 6.3e15, 1.0e16, 1.6e16, 2.5e16))
        W['f_max_at_top'] = fmax_top; W['top'] = top
        f = p['f']
        word = ('MEETS' if (W['L_cross'] <= 2.507 * f and W['L_hi_1.0'] >= 1.357 * f) else
                'MISS-BELOW' if W['L_hi_1.0'] < 1.357 * f else 'ABOVE')
        conv = {}
        for nm, Lb in (('hi', W['L_hi_1.0']),):
            m = {lN: gw(up, Lb, lN)['MWR'][1.0] for lN in (1e3, 1e4, 1e5)}
            conv[nm] = {str(k): v / MR for k, v in m.items()}
        rec = dict(job=job, M_b=p['M_b'], f=f, window=W, word=word, factor_below=1.357 * f / W['L_hi_1.0'], conv=conv,
                   sec=round(time.time() - t0, 1))
        out.write(json.dumps(rec, default=float) + '\n'); out.flush()
        print(json.dumps(rec, default=float), flush=True)
