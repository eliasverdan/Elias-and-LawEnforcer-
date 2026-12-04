"""Referee check of Scoping MD's T (md_typ.py), read-only on everything outside working/referee_md/.

Re-runs md_typ's surrogate with the same seed and the same root rule (copied, not imported: md_typ runs on import),
and records per sample what md_typ did not: s, tan b, the light state's u and d, the sign and amplitude, whether the
smallest root on the other sign was invalid. Then:
 - reproduces n_fit 640 and n_window 35;
 - characterises the low cluster of fitted y near 0.01 (its s, u, d);
 - P(window) with the window shifted by the measured K1 offset (+0.00209 in surrogate y);
 - P(fit) with fits at |s| > 1 removed (outside the regime where blocks held at s = 0.006 mean anything);
 - the protocol's "smallest-|E| root (either sign)" read strictly (overall smallest root must be valid).
EXPECTED (written before the run): 640 / 35 reproduced exactly; the low cluster has |s| near the 3.5 cut and a
Sigma_u-rich up part; P(all) moves by less than a factor 2 under the shift.
Usage: py -3.11 ref_md_typ.py   Output: ref_md_typ_output.txt (stdout), ref_md_typ.json (this folder).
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
J28 = z['J28']
bl = M.blocks(p, y0, s0)
Mu, Md = bl['Mu'], bl['Md']
AGRID = np.geomspace(1e-4, 0.3, 160)


def lf_at(a, Eh):
    return M.HE.light_fit(Mu, Md, a * Eh, sig)


def first_roots(Eh):
    """md_typ.ysur's scan, but returning the first root of each sign with its validity (and every root per sign)."""
    per = {}
    for sg in (1.0, -1.0):
        f = []
        for a in AGRID:
            try:
                q = lf_at(sg * a, Eh); f.append(q['RG'] if np.isfinite(q['RG']) else np.nan)
            except Exception:
                f.append(np.nan)
        f = np.array(f)
        roots = []
        for i in range(len(AGRID) - 1):
            if np.isfinite(f[i]) and np.isfinite(f[i + 1]) and f[i] * f[i + 1] < 0:
                try:
                    ar = brentq(lambda a: lf_at(sg * a, Eh)['RG'], AGRID[i], AGRID[i + 1], xtol=1e-14)
                except Exception:
                    roots.append(None); break
                q = lf_at(sg * ar, Eh)
                ok = abs(q['RG']) < 1e-8
                roots.append(dict(a=sg * ar, y=float(q['y']), s=float(q['s']), tb=float(q['tb']), u=[float(v) for v in q['u']],
                                  d=[float(v) for v in q['d']], root=bool(ok),
                                  valid=bool(ok and 0 < q['y'] < 3.5 and abs(q['s']) < 3.5)))
        per[sg] = roots
    return per


def ysur_md(per):
    """md_typ's rule: per sign, the first root only (break after it); keep it if valid; the smaller |a| of the two."""
    best = None
    for sg in (1.0, -1.0):
        rr = per[sg]
        if not rr or rr[0] is None:
            continue
        q = rr[0]
        if q['valid'] and (best is None or abs(q['a']) < abs(best['a'])):
            best = q
    return best


def ysur_strict(per):
    """the protocol read strictly: the overall smallest-|a| root (first of each sign, compared); a fit only if valid."""
    cand = [rr[0] for rr in per.values() if rr and rr[0] is not None and rr[0]['root']]
    if not cand:
        return None
    q = min(cand, key=lambda r: abs(r['a']))
    return q if q['valid'] else None


rng = np.random.default_rng(20261124)
NS = 20000
recs = []
for i in range(NS):
    xi = rng.normal(size=J28.shape[1])
    e = J28 @ xi; Eh = (e / np.linalg.norm(e)).reshape(2, 2)
    per = first_roots(Eh)
    b = ysur_md(per); st = ysur_strict(per)
    anyv = [q for rr in per.values() for q in rr if q is not None and q['valid']]
    recs.append(dict(e=(e / np.linalg.norm(e)).tolist(), md=b, strict=st,
                     any_valid=[(q['y'], q['s']) for q in anyv]))
    if (i + 1) % 4000 == 0:
        print(f'  {i + 1} samples ({time.time() - t0:.0f} s)', flush=True)

Y0W = M.Y_WINDOW
OFF = 0.528573 - 0.526481


def stats(sel, label):
    ys = np.array([r['y'] if r else np.nan for r in sel])
    ss = np.array([r['s'] if r else np.nan for r in sel])
    fit = np.isfinite(ys)
    inw = fit & (ys >= Y0W[0]) & (ys <= Y0W[1])
    inw_sh = fit & (ys >= Y0W[0] + OFF) & (ys <= Y0W[1] + OFF)
    small_s = fit & (np.abs(ss) <= 1.0)
    out = dict(n_fit=int(fit.sum()), n_window=int(inw.sum()), n_window_shifted=int(inw_sh.sum()),
               n_fit_abs_s_le_1=int(small_s.sum()), n_window_abs_s_le_1=int((inw & small_s).sum()),
               P_all=float(inw.sum() / NS), P_fit=float(inw.sum() / max(1, fit.sum())),
               P_all_shifted=float(inw_sh.sum() / NS),
               P_fit_abs_s_le_1=float((inw & small_s).sum() / max(1, small_s.sum())),
               y_quantiles=[float(v) for v in np.nanpercentile(ys, [5, 25, 50, 75, 95])] if fit.any() else None)
    low = fit & (ys < 0.05)
    if low.any():
        lr = [sel[i] for i in np.where(low)[0]]
        out['low_cluster'] = dict(n=int(low.sum()), y_range=[float(np.nanmin(ys[low])), float(np.nanmax(ys[low]))],
                                  s_range=[float(np.nanmin(ss[low])), float(np.nanmax(ss[low]))],
                                  abs_s_min=float(np.nanmin(np.abs(ss[low]))),
                                  u_sigma_share_range=[float(min(r['u'][1] ** 2 for r in lr)), float(max(r['u'][1] ** 2 for r in lr))],
                                  d_phi_share_range=[float(min(r['d'][0] ** 2 for r in lr)), float(max(r['d'][0] ** 2 for r in lr))],
                                  tb_range=[float(min(r['tb'] for r in lr)), float(max(r['tb'] for r in lr))])
    body = fit & (ys >= 0.05)
    if body.any():
        out['body'] = dict(n=int(body.sum()), s_range=[float(np.nanmin(ss[body])), float(np.nanmax(ss[body]))],
                           abs_s_quantiles=[float(v) for v in np.nanpercentile(np.abs(ss[body]), [5, 50, 95])])
    wsel = [sel[i] for i in np.where(inw)[0]]
    if wsel:
        out['window_members'] = dict(s_range=[float(min(r['s'] for r in wsel)), float(max(r['s'] for r in wsel))],
                                     tb_range=[float(min(r['tb'] for r in wsel)), float(max(r['tb'] for r in wsel))],
                                     u_sigma_share_max=float(max(r['u'][1] ** 2 for r in wsel)))
    print(f'{label}: {json.dumps(out)}', flush=True)
    return out


res = dict(NS=NS, offset=OFF)
res['md_rule'] = stats([r['md'] for r in recs], 'md_typ rule')
res['strict_rule'] = stats([r['strict'] for r in recs], 'strict rule')
n_any = sum(1 for r in recs if r['any_valid'])
n_any_w = sum(1 for r in recs if any(Y0W[0] <= y <= Y0W[1] for y, s in r['any_valid']))
res['any_valid_root'] = dict(n_fit=n_any, n_window=n_any_w)
print(f'any valid root (all roots of both signs): directions with a fit {n_any}, with a root in the window {n_any_w}', flush=True)
# E-composition of the window members (md rule)
wm = [r for r in recs if r['md'] and Y0W[0] <= r['md']['y'] <= Y0W[1]]
if wm:
    E = np.array([r['e'] for r in wm])
    res['window_E'] = dict(E00_over_E01=[float(v) for v in E[:, 0] / E[:, 1]],
                           E10_over_E01_absmax=float(np.abs(E[:, 2] / E[:, 1]).max()),
                           E11_over_E01_absmax=float(np.abs(E[:, 3] / E[:, 1]).max()))
    print(f"window members' E00/E01: min {min(res['window_E']['E00_over_E01']):+.5f} max "
          f"{max(res['window_E']['E00_over_E01']):+.5f}; |E10/E01| max {res['window_E']['E10_over_E01_absmax']:.3f}; "
          f"|E11/E01| max {res['window_E']['E11_over_E01_absmax']:.3f}", flush=True)
M.EN.restore_setting()
res['sec'] = round(time.time() - t0, 1)
(HERE / 'ref_md_typ.json').write_text(json.dumps(M.clean(res), indent=1), encoding='utf-8')
print(f'done ({res["sec"]} s)', flush=True)
