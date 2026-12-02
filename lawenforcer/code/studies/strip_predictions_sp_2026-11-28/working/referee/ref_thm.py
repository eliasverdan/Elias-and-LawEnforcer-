"""Referee (Test SP): xi_eff(x_k) re-derived from the raw outputs (ld_ri F at RI's two-loop vacua; Part A delta_thr at
x = 0.5, 1, 2 from inf_xi; my own Lagrange quadratic in ln x), then M_t* with my own brentq around THM2's NNLO code
(read-only import), at (0.2, 1.0), (0.33, 1.25), (0.2, 1.4); plus the sensitivity of M_t* to xi near 0 (xi = 0, +0.005,
+0.01 at x = 0.87). Writes only referee/ref_thm_out.json. Usage: py -3.11 -B ref_thm.py"""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
H = pathlib.Path(__file__).resolve().parents[1]
NOTES = H.parents[1]
THW = NOTES / 'test_thm_nnlo_2026-11-26' / 'working'
sys.path.insert(0, str(THW))
import thm2_budget as B            # noqa (read-only)
from scipy.optimize import brentq  # noqa
T = B.T
rel4 = -(0.195 / 163.643) / (1 + (7.557 + 1.617 + 0.501) / 163.643) * (0.1180 / 0.1185) ** 4
yt = 0.93690 + 0.00556 * (172.45 - 173.34) - 0.00042 * (0.1180 - 0.1184) / 0.0007
DYT = rel4 * yt
print('DYT', DYT, 'ALS0', T.ALS0, 'MH0', T.MH0, 'H_K1', T.H_K1)


def mts(x, xi, als=None, dyt=DYT, Mh=None):
    als = T.ALS0 if als is None else als
    Mh = T.MH0 if Mh is None else Mh
    return brentq(lambda mt: B.lnB(B.Profile2(x, xi, mt, als, Mh, dyt=dyt)), 168.0, 178.0, xtol=1e-4)


def L(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


def lag(xs, ys, x):
    u = [math.log(v) for v in xs]; t = math.log(x); s = 0.0
    for i in range(3):
        w = 1.0
        for j in range(3):
            if j != i:
                w *= (t - u[j]) / (u[i] - u[j])
        s += w * ys[i]
    return s


out = {}
for P in ('f0200_s1000', 'f0330_s1250', 'f0200_s1400'):
    a1 = L(H / 'inflation' / 'out' / f'inf_xi_{P}.json')['x']
    a2 = L(H / 'inflation' / 'out' / f'inf_xi_{P}_0.5_2.json')['x']
    A = {**a1, **a2}
    xa = sorted(float(k) for k in A)
    dth = {float(k): e['delta_thr'] for k, e in A.items()}
    inp = L(H / 'inflation' / f'inputs_{P}_F.json')['IHR']
    stored = L(H / 'out' / f'SP_{P}_thm_F.json')['rows']
    r = {}
    for k in ('0.5', '1', '2'):
        F = L(H / 'out' / 'tl' / f'ld_ri_{P}_k{k}.json')['F']
        x = math.exp(F['tau']); k2b = F['K'] / (2 * F['B'])
        d = lag(xa, [dth[v] for v in xa], x)
        xi = (1 - k2b) / 6 + d
        m = mts(x, xi)
        r[k] = dict(x=x, K2B=k2b, dthr=d, xi=xi, Mt=m, inputs_xi=(1 - inp[k]['K2B']) / 6 + inp[k]['delta_thr'],
                    stored_Mt=stored[k]['Mt_star'])
        r[k]['d_xi'] = r[k]['xi'] - r[k]['inputs_xi']; r[k]['d_Mt'] = m - stored[k]['Mt_star']
        print(P, k, {q: (round(v, 6) if isinstance(v, float) else v) for q, v in r[k].items()}, flush=True)
    out[P] = r
# sensitivity near xi = 0
sens = {}
for xi in (-0.02, -0.01, 0.0, 0.005, 0.01, 0.02):
    sens[xi] = mts(0.87, xi)
    print('x 0.87 xi', xi, 'M_t*', round(sens[xi], 4), flush=True)
out['sens_x0.87'] = sens
# K1 control (THM2 central)
F = T.ri_F(1.0)
out['K1_control'] = mts(F['x'], T.xi_eff(1.0))
print('K1 control', out['K1_control'])
(H / 'referee' / 'ref_thm_out.json').write_text(json.dumps(out, indent=1, default=str), encoding='utf-8')
