"""Computation CB, engineering only: where one V2 evaluation spends its time (cProfile), at point 1, mu_m, near the
one-loop vacuum, on the D5 axis and at h = 0.01 s0. No physics output. Writes cb_profile_output.txt.
"""
import cProfile
import io
import math
import pathlib
import pstats
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cb_run as RUN   # noqa: E402

L = RUN.L
k = 1
sol = RUN.pick(k); rec = sol['rec']; st, lN = RUN.setting_of(sol)
rr = RUN.ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
mu, c, g, fam, r, E, v_ext, dl_mf = RUN.scale_setup(rr, rec, st, 1.0)
t0 = time.time()
P = L.PlanePotential(RUN.cp, c, g, fam, r, E, 0.0, two_loop=True)
P.state = 0
out = [f'build {time.time() - t0:.1f} s']
s0 = 2.1667
RUN.set_vacuum(P, s0)
P.mt2 = -(2 * P.v4[2] + P.eE) * s0 * s0
for h in (0.0, 0.01 * s0):
    pr = cProfile.Profile()
    t1 = time.time()
    pr.enable()
    v, parts = P.V2(s0, h, parts=True)
    pr.disable()
    out.append(f'V2(s0, {h:.4f}) = {v:+.10e} in {time.time() - t1:.1f} s; parts {parts}')
    sio = io.StringIO()
    pstats.Stats(pr, stream=sio).sort_stats('cumulative').print_stats(22)
    out.append(sio.getvalue())
text = '\n'.join(out)
print(text)
(HERE / 'cb_profile_output.txt').write_text(text + '\n', encoding='utf-8', newline='\n')
