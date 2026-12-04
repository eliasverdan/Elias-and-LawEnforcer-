"""Scoping MD, diagnostic for P1 run 1 ("NO-FIT (fitP)" at the first iteration): the zero-charged blocks at K1's (y, s),
their eigenvectors, and fitP's intermediate quantities (T, tan b, y, s), on both branches of the sign; and the same at
K1's own (charged) blocks. Machinery check only: is NO-FIT physics or a bug?

EXPECTED OUTCOME (written before the first run): none (a diagnostic).

Usage: py -3.11 md_p1_diag.py    Output: md_p1_diag_run<N>_output.txt (stdout).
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
XD, YD = M.RL.branch(sig)
print(f'sig {sig}; XD {XD:+.6e} YD {YD:+.6e} YT {M.HE.YT:.6f} KQ {M.HE.KQ} KL {M.HE.KL}', flush=True)
for tag, b in (('zero charged', None), ("K1's charged boundary", k['a'] * k['b_dir'])):
    bl = M.blocks(p, y, s, b)
    Mu, Md = bl['Mu'], bl['Md']
    wu, Uu = np.linalg.eigh(Mu); wd, Ud = np.linalg.eigh(Md)
    print(f'--- {tag}: M_u {Mu.tolist()}  M_d {Md.tolist()}', flush=True)
    print(f'    M_u eigenvalues {wu.tolist()} vectors (columns) {Uu.tolist()}', flush=True)
    print(f'    M_d eigenvalues {wd.tolist()} vectors (columns) {Ud.tolist()}', flush=True)
    for nm, (cu, su), (cd, sd) in (('lowest up, lowest down', Uu[:, 0], Ud[:, 0]),
                                   ('lowest up, second down', Uu[:, 0], Ud[:, 1])):
        if abs(cd) < 1e-14 or abs(sd) < 1e-14:
            print(f'    {nm}: a zero component in d (cd {cd:+.3e}, sd {sd:+.3e})', flush=True); continue
        T = YD * cu / cd + M.HE.KQ * XD * su / sd
        Ta = abs(T); bet = math.atan(Ta / M.HE.YT); sb = math.sin(bet)
        sgn = 1.0 if T >= 0 else -1.0
        yv = YD / (sb * sgn * cd); sv = XD / (sb * sgn * sd)
        print(f'    {nm}: u ({cu:+.6f}, {su:+.6f}) d ({cd:+.6f}, {sd:+.6f}); T {T:+.6e}; tan b {Ta / M.HE.YT:.6f}; '
              f'y {yv:+.6f} s {sv:+.6e}', flush=True)
    fp = M.RL.fitP(Mu, Md, y, sig)
    print(f'    fitP: {fp}', flush=True)
    if b is not None:
        lf = M.HE.light_fit(bl['Mu'] * 0 + np.real(bl['r']['Mu']), np.real(bl['r']['Md']), np.real(bl['r']['E']), sig)
        print(f"    K1's light state: u {np.asarray(lf['u']).tolist()} d {np.asarray(lf['d']).tolist()} tan b {lf['tb']:.6f} "
              f"y {lf['y']:.6f} s {lf['s']:.6e} RG {lf['RG']:+.2e}", flush=True)
M.EN.restore_setting()
