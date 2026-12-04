"""Referee check r13 (second pass): A3's Test BAU admissions under Q8's D5 scale (N1, ray criteria at kappa_ref).

For every A3 texture with RC(1.07) true: the N1 ray contractions assembled from the engine tensors' own contractions
(P-H, B(0), A(1), A(0.5); the referee's (rho_M, c) weights, as r4/r12), the portal c x P-H's, the mass factors from
B_rs linear in rho_M, fhat from A3's JSON. RC at kappa_ref with F5's r_w = w/yhat_max (must reproduce A3) and with Q8's
r_w = w/(sqrt8 g); the N1 upper edge under both (scan 1.06-1.09, bisected to 2e-4).
Usage: python r13_a3_d5_scale.py <run_id>
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import r_common as R  # noqa: E402
import numpy as np  # noqa: E402

R.RAY_N = 200
T0 = time.time()
RUN = sys.argv[1] if len(sys.argv) > 1 else '1'
JS = HERE/f'r13_a3_d5_scale_run{RUN}.json'
OUT = dict(numpy=np.__version__, textures={})
A3 = json.loads((R.WORK/'e3f_a3_reduction_scan_run1.json').read_text(encoding='utf-8'))['textures']
BASIS = ['P-H', 'B(0)', 'A(1)', 'A(0.5)']
rcb = {n: R.own_texture(n)[1:] for n in BASIS}
Minv = np.linalg.inv(np.array([[rcb[n][0]**2, rcb[n][1]**2, 1.0, rcb[n][0]] for n in BASIS]))
M2inv = np.linalg.inv(np.array([[1.0, 1.0], [rcb['A(1)'][0]**2, rcb['A(1)'][0]]]))
CB = {n: R.contractions(n) for n in BASIS}
B0h, dBh = R.engine_B('P-H')
B0a, dBa = R.engine_B('A(1)')
ra = rcb['A(1)'][0]
w = R.CFG['R'][1]


def log(s):
    print(f'{s}  [{time.time() - T0:.0f} s]', flush=True)


def combine(rho, c):
    """Contractions of the texture's spec, X, P, Q, R (dict like r_common.contractions)."""
    wP = np.array([rho**2, c**2, 1.0, rho]) @ Minv
    wQ = np.array([rho**2, rho]) @ M2inv
    out = {}
    for tn in ('spec_H', 'X_H', 'P_H', 'Q_H', 'R_H'):
        out[tn] = {}
    for d in ['D5'] + R.RAYS:
        out['spec_H'][d] = tuple(rho*x for x in CB['P-H']['spec_H'][d])
        out['X_H'][d] = tuple(rho*x for x in CB['P-H']['X_H'][d])
        out['P_H'][d] = (sum(wk*CB[n]['P_H'][d][0] for wk, n in zip(wP, BASIS)),
                         sum(wk*CB[n]['P_H'][d][1] for wk, n in zip(wP, BASIS)))
        out['Q_H'][d] = (wQ[0]*CB['P-H']['Q_H'][d][0] + wQ[1]*CB['A(1)']['Q_H'][d][0],
                         wQ[0]*CB['P-H']['Q_H'][d][1] + wQ[1]*CB['A(1)']['Q_H'][d][1])
        out['R_H'][d] = tuple(rho**2*x for x in CB['P-H']['R_H'][d])
    out['portal_mu'] = {d: c*np.array(CB['P-H']['portal_mu'][d]) for d in ['D5'] + R.RAYS}
    return out


def Bmat(rho):
    B0, dB = np.zeros((3, 3)), np.zeros((3, 3))
    for Bh, Ba, tgt in ((B0h, B0a, B0), (dBh, dBa, dB)):
        X = (Bh[:2, :2] - Ba[:2, :2])/(1.0 - ra)
        tgt[:2, :2] = rho*X + (Bh[:2, :2] - X)
    return B0, dB


class Tex:
    """Registers a BAU texture's fhat with r_common.own_texture for N1Ray."""

    def __init__(self, name, fhat, rho, c):
        self.name, self.fhat, self.rho, self.c = name, np.sort(np.asarray(fhat, float))[::-1], rho, c


_orig = R.own_texture
REG = {}


def own_texture_patched(name):
    if name in REG:
        t = REG[name]
        return t.fhat, float(np.sum(t.fhat**4)), t.c
    return _orig(name)


R.own_texture = own_texture_patched


def upper_edge(name, contr, B0, dB, r_w):
    ks = [round(1.06 + 0.0025*i, 6) for i in range(13)]
    res = {k: R.rc(name, 'R', k, contr, B0, dB, r_w=r_w)['RC'] for k in ks}
    tr = [(ks[i], ks[i + 1]) for i in range(len(ks) - 1) if res[ks[i]] and not res[ks[i + 1]]]
    if not tr:
        return None
    a, b = tr[-1]
    while b - a > 2e-4:
        m = (a + b)/2
        if R.rc(name, 'R', m, contr, B0, dB, r_w=r_w)['RC']:
            a = m
        else:
            b = m
    return a


r_alt = w/(np.sqrt(8)*R.g)
for name, v in A3.items():
    if not v['RC_kref']:
        continue
    REG[name] = Tex(name, v['fhat'], v['rho_M'], v['c'])
    contr = combine(v['rho_M'], v['c'])
    B0, dB = Bmat(v['rho_M'])
    rF5 = R.rc(name, 'R', 1.07, contr, B0, dB)
    rQ8 = R.rc(name, 'R', 1.07, contr, B0, dB, r_w=r_alt)
    eF5 = upper_edge(name, contr, B0, dB, None)
    eQ8 = upper_edge(name, contr, B0, dB, r_alt)
    dev = abs(rF5['m0sq'] - v['kref']['m0sq'])/abs(v['kref']['m0sq'])
    OUT['textures'][name] = dict(rho_M=v['rho_M'], c=v['c'], fhat_max=float(max(v['fhat'])), A3_band=v['ray_band'],
                                 RC_F5=rF5['RC'], RC_Q8=rQ8['RC'], m0sq_dev_vs_A3=dev, upper_F5=eF5, upper_Q8=eQ8,
                                 fail_Q8=rQ8.get('fail'))
    log(f"{name}: rho {v['rho_M']:.3f} c {v['c']:.3f} fhat_max {max(v['fhat']):.3f}: RC(1.07) F5 {rF5['RC']} (m0^2 vs A3 "
        f"{dev:.1e}; upper edge {eF5} vs A3 {v['ray_band'][1]}), Q8 scale {rQ8['RC']} (upper edge {eQ8})")
    JS.write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
n5 = sum(1 for t in OUT['textures'].values() if t['RC_F5'])
n8 = sum(1 for t in OUT['textures'].values() if t['RC_Q8'])
OUT['summary'] = dict(n=len(OUT['textures']), RC_F5=n5, RC_Q8=n8)
JS.write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
log(f'A3 admissions: {n5} of {len(OUT["textures"])} at F5 (reproduced), {n8} with Q8 D5 scale')
