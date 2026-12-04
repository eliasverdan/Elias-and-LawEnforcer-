"""Referee check 4 of Scoping MD's T, without the engine: are T's 35 window members K1-like?

Same blocks, light_fit and sampling as ref_md_typ3.py. On K1's own line (model G: E's Sigma_u row negligible) the light
eigenvalue lam (K = lam/2, the term that moves M_h) is a function of y through the closed form of glhr_lib.light_eval:
tan b = sqrt((y/YT)^2 - 1), d_Phi = (YD/YT)/tan b, lam = (sb^2 d.Md.d - cb^2 w_u)/(sb^2 - cb^2). For every window
member (y in [0.5186, 0.5372]) this script lists y, lam, lam_line(y), the Sigma_u share of u, tan b and E's entries,
and counts members whose lam lies within the line's lam range over the window (a second, independent proxy).
EXPECTED (written before the run): most members are K1-like (lam within the line's range, Sigma_u share < 1e-3).
Usage: py -3.11 ref_md_typ4.py   Output: ref_md_typ4_output.txt (stdout), ref_md_typ4.json (this folder).
"""
import json
import math
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_md_typ3 as T3   # noqa: E402  (runs T3's sampling on import; its json is rewritten identically)

Mu, Md, XD, YD, YT = T3.Mu, T3.Md, T3.XD, T3.YD, T3.YT
wu = np.linalg.eigvalsh(Mu)


def lam_line(y):
    tb = math.sqrt((y / YT) ** 2 - 1.0)
    dphi = (YD / YT) / tb; d = np.array([dphi, -math.sqrt(1 - dphi * dphi)])
    sb2 = tb * tb / (1 + tb * tb); cb2 = 1 - sb2
    return (sb2 * (d @ Md @ d) - cb2 * wu[0]) / (sb2 - cb2)


W0, W1 = T3.W0, T3.W1
lo, hi = sorted((lam_line(W0), lam_line(W1)))
mem = [q for q in T3.fits if W0 <= q['y'] <= W1]
rows = []
for q in mem:
    E = np.array(q['E']); En = float(np.linalg.norm(E))
    ll = lam_line(q['y'])
    rows.append(dict(i=q['i'], y=q['y'], lam=q['lam'], lam_line=ll, dlam=q['lam'] - ll, tb=q['tb'],
                     u_sigma_share=q['u'][1] ** 2, Enorm=En, E_over_E01=(E / E[1]).tolist(), in_lam_range=bool(lo <= q['lam'] <= hi)))
rows.sort(key=lambda r: abs(r['dlam']))
for r in rows:
    print(f"  {r['i']:5d}: y {r['y']:.5f} lam {r['lam']:.5f} (line {r['lam_line']:.5f}, d {r['dlam']:+.5f}) tan b "
          f"{r['tb']:.4f} Sigma_u share {r['u_sigma_share']:.2e} |E| {r['Enorm']:.4f} E/E01 "
          f"{np.round(r['E_over_E01'], 4).tolist()} in lam range {r['in_lam_range']}", flush=True)
prop = [q for q in T3.fits if q['cls'] == 'PROPER']
n_lam = sum(1 for q in prop if lo <= q['lam'] <= hi)
n_both = sum(1 for r in rows if r['in_lam_range'])
n_k1like = sum(1 for r in rows if abs(r['dlam']) < 1e-3 and r['u_sigma_share'] < 1e-3)
out = dict(lam_range_on_line=[lo, hi], lam_K1_line=lam_line(0.526481), n_members=len(rows), n_members_in_lam_range=n_both,
           n_members_K1like=n_k1like, n_proper_in_lam_range=n_lam, rows=rows)
print(f'line: lam over the y window {lo:.5f}-{hi:.5f} (K1 {lam_line(0.526481):.5f}); members {len(rows)}, with lam in that '
      f'range {n_both}, K1-like (|dlam| < 1e-3 and Sigma_u share < 1e-3) {n_k1like}; PROPER fits with lam in the range '
      f'{n_lam}', flush=True)
(HERE / 'ref_md_typ4.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
print('done', flush=True)
