"""Referee check 3 of Scoping MD's T, without the engine: classify md_typ's fits.

The zero-charged blocks at K1's (y, s) are md_p1_diag's printout (md_p1_diag_run1_output.txt l.2, 17 digits); J28 is
out/md_space.npz; light_fit is GL-HE's (glhe_lib.light_fit, re-typed here: 15 lines), with XD, YD, YT, KQ as the engine
prints them (ref_md_engine_output.txt l.2). md_typ's sampling (seed 20261124) and root rule are copied. For every fit:
y, s, tan b, the light eigenvalue lam, the gap to the second doublet, and the class:
  LOW   y < 0.05 (the low cluster);
  CROSS the root sits at a level crossing: gap < 1e-4 (a second doublet degenerate with the light one);
  PROPER otherwise.
EXPECTED (written before the run): 640 fits and 35 in the window reproduced (to +-1 from the 9-digit XD, YD); the low
cluster has |s| near 3.5; some fits are CROSS (as u86 alone in ref_md_engine R3); the window members are PROPER.
Usage: py -3.11 ref_md_typ3.py   Output: ref_md_typ3_output.txt (stdout), ref_md_typ3.json (this folder).
"""
import json
import math
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent / 'out'
Mu = np.array([[0.052740639723043395, -2.0412629184535947e-05], [-2.0412629184535947e-05, 0.08668863500786142]])
Md = np.array([[0.05077900231586999, -8.782881689471331e-08], [-8.782881689471331e-08, 0.08668842349041837]])
XD, YD, YT, KQ = -2.98602280e-03, 7.17938703e-03, 0.45848, 1.0 / math.sqrt(12.0)
J28 = np.load(OUT / 'md_space.npz')['J28']
AGRID = np.geomspace(1e-4, 0.3, 160)


def light_fit(E):
    M4 = np.block([[Mu, E], [E.T, Md]])
    w, U = np.linalg.eigh(M4); h = U[:, 0].copy()
    hu, hd = h[:2], h[2:]
    cb, sb = float(np.linalg.norm(hu)), float(np.linalg.norm(hd))
    d = hd / sb; u = hu / cb
    if d[0] * YD < 0:
        d = -d
    with np.errstate(divide='ignore', invalid='ignore'):
        y = YD / (sb * d[0]); s = XD / (sb * d[1])
        yuk = y * u[0] + KQ * s * u[1]
    if yuk < 0:
        u = -u; yuk = -yuk
    return dict(y=float(y), s=float(s), RG=float(cb * yuk - YT), tb=sb / cb, u=u, d=d, lam=float(w[0]),
                gap=float(w[1] - w[0]))


def ysur(Eh):
    best = None
    for sg in (1.0, -1.0):
        f = np.array([light_fit(sg * a * Eh)['RG'] for a in AGRID])
        for i in range(len(AGRID) - 1):
            if np.isfinite(f[i]) and np.isfinite(f[i + 1]) and f[i] * f[i + 1] < 0:
                try:
                    ar = brentq(lambda a: light_fit(sg * a * Eh)['RG'], AGRID[i], AGRID[i + 1], xtol=1e-14)
                except Exception:
                    break
                q = light_fit(sg * ar * Eh)
                if abs(q['RG']) < 1e-8 and 0 < q['y'] < 3.5 and abs(q['s']) < 3.5:
                    if best is None or ar < abs(best['a']):
                        best = dict(a=sg * ar, y=q['y'], s=q['s'], tb=q['tb'], lam=q['lam'], gap=q['gap'],
                                    u=q['u'].tolist(), d=q['d'].tolist(), E=(sg * ar * Eh).reshape(-1).tolist())
                break
    return best


rng = np.random.default_rng(20261124)
NS = 20000
fits = []
for i in range(NS):
    xi = rng.normal(size=J28.shape[1])
    e = J28 @ xi; Eh = (e / np.linalg.norm(e)).reshape(2, 2)
    q = ysur(Eh)
    if q is not None:
        q['i'] = i
        fits.append(q)
W0, W1 = 0.5186, 0.5372


def cls(q):
    if q['y'] < 0.05:
        return 'LOW'
    if q['gap'] < 1e-4:
        return 'CROSS'
    return 'PROPER'


for q in fits:
    q['cls'] = cls(q)
inw = [q for q in fits if W0 <= q['y'] <= W1]
summ = {}
for c in ('LOW', 'CROSS', 'PROPER'):
    sel = [q for q in fits if q['cls'] == c]
    if not sel:
        summ[c] = dict(n=0); continue
    ys = np.array([q['y'] for q in sel]); ss = np.array([q['s'] for q in sel]); gs = np.array([q['gap'] for q in sel])
    summ[c] = dict(n=len(sel), n_window=sum(1 for q in sel if W0 <= q['y'] <= W1),
                   y_q=[float(v) for v in np.percentile(ys, [0, 5, 50, 95, 100])],
                   abs_s_q=[float(v) for v in np.percentile(np.abs(ss), [0, 5, 50, 95, 100])],
                   gap_q=[float(v) for v in np.percentile(gs, [0, 5, 50, 95, 100])],
                   u_sigma_share_max=float(max(q['u'][1] ** 2 for q in sel)),
                   u_sigma_share_median=float(np.median([q['u'][1] ** 2 for q in sel])))
    print(f'{c}: {json.dumps(summ[c])}', flush=True)
wm = dict(n=len(inw), classes={c: sum(1 for q in inw if q['cls'] == c) for c in ('LOW', 'CROSS', 'PROPER')})
if inw:
    E = np.array([q['E'] for q in inw])
    wm.update(gap_min=float(min(q['gap'] for q in inw)), lam_range=[float(min(q['lam'] for q in inw)), float(max(q['lam'] for q in inw))],
              s_range=[float(min(q['s'] for q in inw)), float(max(q['s'] for q in inw))],
              tb_range=[float(min(q['tb'] for q in inw)), float(max(q['tb'] for q in inw))],
              u_sigma_share_max=float(max(q['u'][1] ** 2 for q in inw)),
              E00_over_E01_range=[float((E[:, 0] / E[:, 1]).min()), float((E[:, 0] / E[:, 1]).max())],
              E10_over_E01_absmax=float(np.abs(E[:, 2] / E[:, 1]).max()), E11_over_E01_absmax=float(np.abs(E[:, 3] / E[:, 1]).max()),
              Enorm_range=[float(np.linalg.norm(E, axis=1).min()), float(np.linalg.norm(E, axis=1).max())])
print(f'window members: {json.dumps(wm)}', flush=True)
n_fit = len(fits); n_win = len(inw); n_prop = summ['PROPER']['n'] if summ['PROPER'] else 0
res = dict(n_fit=n_fit, n_window=n_win, classes=summ, window=wm,
           P_all=n_win / NS, P_fit=n_win / max(1, n_fit), P_fit_proper=n_win / max(1, n_prop),
           P_all_poisson_68=[(n_win - math.sqrt(n_win)) / NS, (n_win + math.sqrt(n_win)) / NS])
print(f'n_fit {n_fit} (md_typ 640); n_window {n_win} (md_typ 35); P(fit) {res["P_fit"]:.4f}; '
      f'P(window | PROPER fit) {res["P_fit_proper"]:.4f}; P(all) {res["P_all"]:.5f} '
      f'(+-1 sigma Poisson {res["P_all_poisson_68"][0]:.5f}-{res["P_all_poisson_68"][1]:.5f})', flush=True)
(HERE / 'ref_md_typ3.json').write_text(json.dumps(res, indent=1), encoding='utf-8')
print('done', flush=True)
