"""Referee check 2 of Scoping MD's T: the surrogate with each direction's own charged blocks.

md_typ holds the PQ-neutral blocks at their zero-charged values; at K1 that gives y 0.528573 against the chain's
0.526481. Here, for every sample whose md_typ surrogate y lies in [0.50, 0.555] (same seed and rule as md_typ,
regenerated), the boundary vector b = W xi (a / |J28 xi|) is put into the engine once at K1's (y, s); the blocks
M_u, M_d and E(m_R) it gives are then held, and the light-sector root along E's own direction nearest |E| is solved
again. This removes, at K1's (y, s), the second-order block shift that the K1 validation measured.
At K1's own boundary it must return the chain's y to ~1e-8 (control). Window counts before and after.
EXPECTED (written before the run): the control returns 0.526481; the window count changes by a few (35 -> 25-45).
Usage: py -3.11 ref_md_typ2.py   Output: ref_md_typ2_output.txt (stdout), ref_md_typ2.json (this folder).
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
WORK = HERE.parent
sys.path.insert(0, str(WORK))
import md_common as M   # noqa: E402

t0 = time.time()
k = M.k1()
p, y0, s0, sig = k['p'], k['y'], k['s'], k['sig']
z = np.load(M.OUT / 'md_space.npz')
J28 = z['J28']; W = z['W']
bl = M.blocks(p, y0, s0)
Mu0, Md0 = bl['Mu'], bl['Md']
AGRID = np.geomspace(1e-4, 0.3, 160)


def roots(Mu, Md, Eh):
    """every root of RG along +-Eh (a in AGRID), with validity."""
    out = []
    for sg in (1.0, -1.0):
        f = np.array([M.HE.light_fit(Mu, Md, sg * a * Eh, sig)['RG'] for a in AGRID])
        for i in range(len(AGRID) - 1):
            if np.isfinite(f[i]) and np.isfinite(f[i + 1]) and f[i] * f[i + 1] < 0:
                try:
                    ar = brentq(lambda a: M.HE.light_fit(Mu, Md, sg * a * Eh, sig)['RG'], AGRID[i], AGRID[i + 1], xtol=1e-14)
                except Exception:
                    break                       # md_typ breaks here too
                q = M.HE.light_fit(Mu, Md, sg * ar * Eh, sig)
                out.append(dict(a=sg * ar, y=float(q['y']), s=float(q['s']), tb=float(q['tb']),
                                first=(len([r for r in out if np.sign(r['a']) == sg]) == 0),
                                valid=bool(abs(q['RG']) < 1e-8 and 0 < q['y'] < 3.5 and abs(q['s']) < 3.5)))
    return out


def ysur(Eh):
    """md_typ.ysur's rule: per sign the first root only; keep it if valid; the smaller |a|."""
    best = None
    for q in roots(Mu0, Md0, Eh):
        if q['first'] and q['valid'] and (best is None or abs(q['a']) < abs(best['a'])):
            best = q
    return best


def own_blocks_y(b108):
    r = M.blocks(p, y0, s0, b108)
    if r is None:
        return None
    E = r['E']; En = float(np.linalg.norm(E)); Eh = E / En
    rr = [q for q in roots(r['Mu'], r['Md'], Eh) if q['valid'] and q['a'] > 0]
    if not rr:
        return dict(E_own=En, y=None)
    q = min(rr, key=lambda q: abs(q['a'] - En))
    return dict(E_own=En, a=q['a'], t=q['a'] / En, y=q['y'], s=q['s'], tb=q['tb'])


bK = np.asarray(k['b_dir'], float) * k['a']
ctl = own_blocks_y(bK)
print(f'control (K1 own boundary): {ctl}  ({time.time() - t0:.0f} s)', flush=True)
rng = np.random.default_rng(20261124)
NS = 20000
sel = []
n_fit = 0; n_win = 0
for i in range(NS):
    xi = rng.normal(size=J28.shape[1])
    e = J28 @ xi; Eh = (e / np.linalg.norm(e)).reshape(2, 2)
    q = ysur(Eh)
    if q is None:
        continue
    n_fit += 1
    if M.Y_WINDOW[0] <= q['y'] <= M.Y_WINDOW[1]:
        n_win += 1
    if 0.50 <= q['y'] <= 0.555:
        b108 = (W @ xi)[M.NN:] * (q['a'] / np.linalg.norm(e))
        sel.append(dict(i=i, y_sur=q['y'], s_sur=q['s'], a=q['a'], b=b108, bnorm=float(np.linalg.norm(b108))))
print(f'regenerated: n_fit {n_fit}, n_window {n_win}; samples with surrogate y in [0.50, 0.555]: {len(sel)}  '
      f'({time.time() - t0:.0f} s)', flush=True)
rows = []
for r in sel:
    o = own_blocks_y(r['b'])
    yo = None if (o is None or o.get('y') is None) else o['y']
    rows.append(dict(i=r['i'], y_sur=r['y_sur'], s_sur=r['s_sur'], bnorm=r['bnorm'], y_own=yo,
                     t=None if yo is None else o['t'], dy=None if yo is None else yo - r['y_sur']))
    print(f"  sample {r['i']:5d}: y_sur {r['y_sur']:.5f} |b| {r['bnorm']:.4f} -> y_own "
          f"{'none' if yo is None else round(yo, 5)} (t {'-' if yo is None else round(o['t'], 4)})", flush=True)
W0, W1 = M.Y_WINDOW
before = sum(1 for r in rows if W0 <= r['y_sur'] <= W1)
after = sum(1 for r in rows if r['y_own'] is not None and W0 <= r['y_own'] <= W1)
dys = np.array([r['dy'] for r in rows if r['dy'] is not None])
out = dict(control=ctl, n_fit=n_fit, n_window=n_win, n_selected=len(sel), window_before=before, window_after=after,
           dy_stats=dict(mean=float(dys.mean()), std=float(dys.std()), min=float(dys.min()), max=float(dys.max()),
                         median=float(np.median(dys))) if len(dys) else None,
           bnorm_range=[float(min(r['bnorm'] for r in rows)), float(max(r['bnorm'] for r in rows))] if rows else None,
           rows=rows, sec=round(time.time() - t0, 1))
print(f'window count among the selected: surrogate {before}, with own blocks {after}; dy = y_own - y_sur: '
      f'{out["dy_stats"]}; |b| range {out["bnorm_range"]}', flush=True)
M.EN.restore_setting()
(HERE / 'ref_md_typ2.json').write_text(json.dumps(M.clean(out), indent=1), encoding='utf-8')
print(f'done ({out["sec"]} s)', flush=True)
