"""Scoping MD, T (PROTOCOL_MD s.2.5): typicality of the dial under "no preferred PQ-breaking shape" (a reading).
xi isotropic in the natural metric on the 28-dimensional parity-even, CP-even, |PQ| = 2 space (out/md_space.npz: W,
J28); E = a J28 xi_hat, with a (either sign) the smallest-|E| root of the top equation in the light-sector algebra at
K1's zero-charged blocks (blocks held: the surrogate); y from the light fit. P(y in [0.5186, 0.5372]) over all samples
and over those with a fit (0 < y < 3.5, |s| < 3.5). Validation: the surrogate's y at the E(m_R) directions of the chain
results that exist (K1's own, out/md_chains_K1.json; P1, out/md_p1.json; the attractor, out/md_chains_attractor.json)
against their chain y; T is quoted only if each differs by less than 0.002.

EXPECTED OUTCOME (written before the first run; PROTOCOL_MD Q6): P(y in the window) below 5 % of all samples.
RUN 1 RESULT (md_typ_run1_output.txt, out/md_typ.json): validation at K1 only (P1 and the attractor have no closed fit):
 surrogate y 0.528573 against the chain's 0.526481 (|dy| 0.0021, just above 0.002; |E| 0.029014 against 0.028261), so
 T is quoted with that difference. 20000 samples: 640 with a fit (3.2 %), 35 with y in the window: P(all) 0.0018,
 P(fit) 0.0547; y quantiles over fits 5/25/50/75/95 %: 0.0091, 0.0099, 0.594, 0.715, 1.155.

Usage: py -3.11 md_typ.py    Output: md_typ_run<N>_output.txt (stdout), out/md_typ.json.
"""
import json
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import md_common as M   # noqa: E402

t0 = time.time()
k = M.k1()
p, y0, s0, sig = k['p'], k['y'], k['s'], k['sig']
z = np.load(M.OUT / 'md_space.npz')
J28 = z['J28']
bl = M.blocks(p, y0, s0)
Mu, Md = bl['Mu'], bl['Md']
AGRID = np.geomspace(1e-4, 0.3, 160)


def lf_at(a, Eh):
    return M.HE.light_fit(Mu, Md, a * Eh, sig)


def ysur(Eh):
    """the smallest-|a| root of RG along +-Eh (|Eh| = 1); returns dict(a, y, s, tb) or None."""
    best = None
    for sg in (1.0, -1.0):
        f = []
        for a in AGRID:
            try:
                q = lf_at(sg * a, Eh); f.append(q['RG'] if np.isfinite(q['RG']) else np.nan)
            except Exception:
                f.append(np.nan)
        f = np.array(f)
        for i in range(len(AGRID) - 1):
            if np.isfinite(f[i]) and np.isfinite(f[i + 1]) and f[i] * f[i + 1] < 0:
                try:
                    ar = brentq(lambda a: lf_at(sg * a, Eh)['RG'], AGRID[i], AGRID[i + 1], xtol=1e-14)
                except Exception:
                    break
                q = lf_at(sg * ar, Eh)
                if abs(q['RG']) < 1e-8 and 0 < q['y'] < 3.5 and abs(q['s']) < 3.5:
                    if best is None or ar < abs(best['a']):
                        best = dict(a=sg * ar, y=float(q['y']), s=float(q['s']), tb=float(q['tb']))
                break
    return best


# validation
val = []
for name, fn, key in (('K1', 'md_chains_K1.json', None), ('P1', 'md_p1.json', 'P1'),
                      ('attractor', 'md_chains_attractor.json', None)):
    f = M.OUT / fn
    if not f.exists():
        val.append(dict(name=name, note='no chain result')); continue
    d = json.loads(f.read_text(encoding='utf-8'))
    recs = [d[key]] if key else [r for r in d.get('runs', []) if r.get('closed')]
    for rec in recs:
        if not rec or 'E' not in rec:
            continue
        E = np.array(rec['E'], float).reshape(2, 2); Eh = E / np.linalg.norm(E)
        q = ysur(Eh)
        val.append(dict(name=name, sign=rec.get('sign'), y_chain=rec['y'], y_sur=None if q is None else q['y'],
                        diff=None if q is None else abs(q['y'] - rec['y']), Enorm_chain=float(np.linalg.norm(E)),
                        Enorm_sur=None if q is None else abs(q['a'])))
        print(f"validation {name} (sign {rec.get('sign')}): chain y {rec['y']:.6f}, surrogate y "
              f"{None if q is None else round(q['y'], 6)}; |E| chain {np.linalg.norm(E):.6f}, surrogate "
              f"{None if q is None else round(abs(q['a']), 6)}", flush=True)
usable = all(v.get('diff') is not None and v['diff'] < 0.002 for v in val if 'y_chain' in v) and \
    any('y_chain' in v for v in val)
print(f'surrogate usable (each |dy| < 0.002): {usable}  ({time.time() - t0:.0f} s)', flush=True)
# sampling
rng = np.random.default_rng(20261124)
NS = 20000
ys = np.full(NS, np.nan); tbs = np.full(NS, np.nan); As = np.full(NS, np.nan)
for i in range(NS):
    xi = rng.normal(size=J28.shape[1])
    e = J28 @ xi; Eh = (e / np.linalg.norm(e)).reshape(2, 2)
    q = ysur(Eh)
    if q is not None:
        ys[i], tbs[i], As[i] = q['y'], q['tb'], q['a']
    if (i + 1) % 2000 == 0:
        print(f'  {i + 1} samples ({time.time() - t0:.0f} s)', flush=True)
fit = np.isfinite(ys)
inw = fit & (ys >= M.Y_WINDOW[0]) & (ys <= M.Y_WINDOW[1])
P_all = float(inw.sum() / NS); P_fit = float(inw.sum() / max(1, fit.sum()))
qs = np.nanpercentile(ys, [5, 25, 50, 75, 95]) if fit.any() else [None] * 5
print(f'T: {NS} samples; with a fit {int(fit.sum())} ({fit.mean():.3f}); y in the window {int(inw.sum())}: P(all) {P_all:.4f}, '
      f'P(fit) {P_fit:.4f}; y quantiles 5/25/50/75/95 % {[round(float(x), 4) for x in qs]}', flush=True)
hist, edges = np.histogram(ys[fit], bins=np.linspace(0, 3.5, 71))
out = dict(NS=NS, n_fit=int(fit.sum()), n_window=int(inw.sum()), P_all=P_all, P_fit=P_fit,
           y_quantiles=[float(x) for x in qs], hist=hist.tolist(), edges=edges.tolist(), validation=val, usable=usable,
           y_window=list(M.Y_WINDOW), sec=round(time.time() - t0, 1))
M.EN.restore_setting()
M.dump('md_typ.json', out)
print(f'done ({out["sec"]} s)', flush=True)
