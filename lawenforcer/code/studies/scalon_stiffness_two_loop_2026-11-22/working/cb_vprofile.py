"""Computation CB, diagnostic: the profile of V(s, 0) = V0 + V1 + V2 near the one-loop vacuum, at point k and scale
fac x mend, with the one-loop tuning (cb_run.one_loop). Written after point 0's two-loop vacuum fit failed (run 1): no
real stationary point in the +-0.5 % cubic fit. Prints V0, V1, V2 and their s-derivatives on a grid, and V2's parts and
the tachyon flag at a few s. No physics claim of its own.

Usage: py -3.11 cb_vprofile.py <k> <fac> [lo hi n]    Output: stdout (cb_vprofile_<k>_<fac>_run<N>_output.txt).
(lo, hi, n: the grid s/s1 in [lo, hi] with n points; default 0.85, 1.15, 31. Added for run 3, after cb_run run 2's 4 mu_m
vacuum fits failed.)
"""
import math
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cb_run as RUN   # noqa: E402

L = RUN.L
k = int(sys.argv[1]); fac = float(sys.argv[2])
sol = RUN.pick(k); rec = sol['rec']; st, lN = RUN.setting_of(sol)
rr = RUN.ev.at(st, rec['Lb'], tuple(rec['cfg']), rec['y'], rec['s'], want_gw=True, lN=lN)
mu, c, g, fam, r, E, v_ext, dl_mf = RUN.scale_setup(rr, rec, st, fac)
P = L.PlanePotential(RUN.cp, c, g, fam, r, E, 0.0, two_loop=True)
P.state = 0
one = RUN.one_loop(P, v_ext / mu, mu, dl_mf)
s1 = one['s0']
print(f'point {k}, mu {fac:g} mend: one-loop s0 {s1:.8f}, m_t^2 {P.mt2:+.6e}, B1 {one["B_eff"]:.6f}', flush=True)
rows = []
lo, hi, npt = (float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 5 else (0.85, 1.15, 31)
for f in np.linspace(lo, hi, npt):
    s = s1 * f
    v0 = P.V0(s, 0.0); v1 = P.V1(s, 0.0); v2, parts = P.V2g(s, 0.0, parts=True)
    rows.append((s, v0, v1, v2, parts))
for i, (s, v0, v1, v2, parts) in enumerate(rows):
    line = f'  s/s1 {s / s1:.3f}: V0 {v0:+.8e}  V1 {v1:+.8e}  V2 {v2:+.8e}  V0+V1 {v0 + v1:+.8e}  V {v0 + v1 + v2:+.8e}'
    if 0 < i < len(rows) - 1:
        ds = rows[i + 1][0] - rows[i - 1][0]
        d01 = ((rows[i + 1][1] + rows[i + 1][2]) - (rows[i - 1][1] + rows[i - 1][2])) / ds
        d2_ = (rows[i + 1][3] - rows[i - 1][3]) / ds
        line += f'  d(V0+V1)/ds {d01:+.4e}  dV2/ds {d2_:+.4e}'
    line += f'  tachyon {parts["tachyon_min_m2"]:+.2e}  levels {parts["n_levels_S"]}'
    print(line, flush=True)
