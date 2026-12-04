"""Scoping MD, desk read-outs D2 and the gauge-Yukawa reading (PROTOCOL_MD s.2.1, s.2.6), at K1.
 - D2: the light-sector numbers a principle for the dial must reproduce: the light state's composition (u, d, tan b),
   d.M_d.d, |E|, |E|/tan b, lam_h/2 (the tree K), GL-HS's K = (d.M_d.d - |E|/tan b)/2 for comparison, the GW B.
 - The gauge-Yukawa reading: g_4, g_L, g_R and the third family's couplings at m_R and at Lambda_b on K1's up-run,
   against y(m_R) = 0.526481 and the y window [0.5186, 0.5372].

EXPECTED OUTCOME (written before the first run; PROTOCOL_MD Q8): g_L(m_R) about 0.53-0.54, at or above the window's upper
edge (in the window: 35 %).
RUN 1 RESULT (md_d2_run1_output.txt, out/md_d2.json): d.M_d.d 0.086513; |E| 0.028261; |E|/tan b 0.050066 (57.9 % of
 d.M_d.d); lam_h/2 0.018229 = GL-HS's K 0.018224; B 0.008073. At m_R g_4 0.568090, g_L = g_R 0.540755 (y/g_L 0.9736;
 g_L above the y window's upper edge 0.5372); at Lambda_b g_L 0.5740, y 0.4935.

Usage: py -3.11 md_d2.py    Output: md_d2_run<N>_output.txt (stdout), out/md_d2.json.
"""
import math
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import md_common as M   # noqa: E402

k = M.k1()
p, y, s, sig = k['p'], k['y'], k['s'], k['sig']
c0 = M.E4.c0_of(M.R, k['fb'])
lr = M.light_read(p, c0, y, s, sig)
lf = lr['lf']
Md = np.real(lr['r']['Md']); Mu = np.real(lr['r']['Mu'])
d = np.asarray(lf['d'], float); u = np.asarray(lf['u'], float)
dMd = float(d @ Md @ d)
En = lr['Enorm']; tb = lr['tb']
K_glhs = (dMd - En / tb) / 2
wu, Uu = np.linalg.eigh(Mu); wd, Ud = np.linalg.eigh(Md)
r = M.HE.evaluate(M.R, c0, y, s, want_gw=True)
out = dict(u=u.tolist(), d=d.tolist(), tb=tb, dMd=dMd, Enorm=En, E_over_tb=En / tb, K_tree=lr['lam_h'] / 2,
           K_glhs=K_glhs, lam_h=lr['lam_h'], wu=wu.tolist(), wd=wd.tolist(), u0=Uu[:, 0].tolist(), d0=Ud[:, 0].tolist(),
           RP=lr['RP'], B=float(r['gw']['B']), cancellation=(En / tb) / dMd)
print(f"D2 at K1: u {u.tolist()} d {d.tolist()} tan b {tb:.6f}; d.M_d.d {dMd:.6f}; |E| {En:.6f}; |E|/tan b {En / tb:.6f} "
      f"({100 * (En / tb) / dMd:.1f} % of d.M_d.d); lam_h/2 {lr['lam_h'] / 2:.6f}; GL-HS K {K_glhs:.6f}; B {r['gw']['B']:.6f}",
      flush=True)
print(f"     M_u eigenvalues {wu.tolist()} (u0 {Uu[:, 0].tolist()}); M_d eigenvalues {wd.tolist()} (d0 {Ud[:, 0].tolist()}); "
      f"RP (d vs d0) {lr['RP']:+.4f} rad", flush=True)
rows = {}
for nm, t in (('m_R', math.log(M.MR)), ('Lambda_b', math.log(M.HE.LB))):
    v = np.asarray(r['su'].sol(t), float)
    g, fam = M.hs.unpack(v)
    f3 = {kk: float(np.real(fam[2][kk])) for kk in fam[2]}
    rows[nm] = dict(g4=float(g['4']), gL=float(g['L']), gR=float(g['R']), fam3=f3)
    print(f"  {nm}: g_4 {g['4']:.6f} g_L {g['L']:.6f} g_R {g['R']:.6f}; third family {f3}", flush=True)
gm = rows['m_R']
read = {kk: dict(g=gm[kk], y_over_g=y / gm[kk], in_window=bool(M.Y_WINDOW[0] <= gm[kk] <= M.Y_WINDOW[1]))
        for kk in ('g4', 'gL', 'gR')}
out.update(couplings=rows, y=y, y_window=list(M.Y_WINDOW), reading=read)
print('gauge-Yukawa reading at m_R: ' + '; '.join(f"{kk} {v['g']:.6f} (y/g {v['y_over_g']:.4f}, in the y window "
                                                    f"{v['in_window']})" for kk, v in read.items()), flush=True)
M.EN.restore_setting()
M.dump('md_d2.json', out)
