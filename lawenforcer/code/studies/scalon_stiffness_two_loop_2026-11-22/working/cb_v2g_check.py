"""Computation CB, control for the level-summed two-loop potential (cb_lib.V2g) against the per-state reference
(cb_lib.V2, the one control V3 validated), and their timings.
 - Matching mode (light subtraction on), point 1, mu_m, near its one-loop vacuum (s0 = 2.1667, tree-tuned m_t^2), at
   h = 0, 0.01 s0, 0.035 s0;
 - full mode (m_t^2 = 0, E = 0) at the two control-V3 points (s, h) = (1, 0), (1, 0.2), where V2 at Q2 = 1 was
   +7.5595695145e-03 and +7.8527909370e-03 (cb_v3_run1_output.txt).

EXPECTED OUTCOME (written before the first run): V2g = V2 to 1e-10 relative, in total and per term, at every point; V2g
at least 5x faster.
RUN 1 RESULT (cb_v2g_check_run1_output.txt): PASS, worst 1.2e-12; V2 2.7-12.8 s, V2g 1.6-3.4 s (old matching mode).
RUN 2 (after deviation D3: matching mode in block bases with massless light lines; full mode unchanged). EXPECTED
OUTCOME (written before it): the same tolerance in the new matching mode; the full-mode lines repeat run 1.

Usage: py -3.11 cb_v2g_check.py    Output: cb_v2g_check_run<N>_output.txt (stdout).
"""
import math
import pathlib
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
print(f'build {time.time() - t0:.1f} s', flush=True)
s0 = 2.1667
RUN.set_vacuum(P, s0)
P.mt2 = -(2 * P.v4[2] + P.eE) * s0 * s0
worst = 0.0


def compare(Pp, s, h, full, ref_total=None):
    global worst
    t1 = time.time(); v1, p1 = Pp.V2(s, h, parts=True, full=full); t_a = time.time() - t1
    t1 = time.time(); v2, p2 = Pp.V2g(s, h, parts=True, full=full); t_b = time.time() - t1
    rel = abs(v2 - v1) / abs(v1)
    worst = max(worst, rel)
    pr = []
    for kk in ('SSS', 'SS', 'VS', 'SSV', 'VVS', 'gauge', 'FFS', 'FFbarS', 'FFV', 'FFbarV'):
        d = abs(p2[kk] - p1[kk]) / max(abs(p1[kk]), 1e-300)
        if abs(p1[kk]) > 1e-12 * abs(v1) * L.K16 ** 2:
            worst = max(worst, d)
        pr.append(f'{kk} {d:.1e}')
    extra = f'; control-V3 value {ref_total:+.10e}, rel {abs(v2 - ref_total) / abs(ref_total):.1e}' if ref_total else ''
    print(f'  (s, h) = ({s:.4f}, {h:.5f}) full={full}: V2 {v1:+.12e} ({t_a:.1f} s)  V2g {v2:+.12e} ({t_b:.1f} s)  rel {rel:.1e};'
          f' levels S {p2["n_levels_S"]} V {p2["n_levels_V"]}{extra}', flush=True)
    print('    per term rel: ' + '  '.join(pr), flush=True)


print('matching mode, point 1, mu_m:', flush=True)
for h in (0.0, 0.01 * s0, 0.035 * s0):
    compare(P, s0, h, False)
P0 = L.PlanePotential(RUN.cp, c, g, fam, r, np.zeros_like(E), 0.0, two_loop=True)
P0.state = 0
print('full mode, m_t^2 = 0, E = 0 (control-V3 points):', flush=True)
compare(P0, 1.0, 0.0, True, 7.5595695145e-03)
compare(P0, 1.0, 0.2, True, 7.8527909370e-03)
print(f'worst relative difference V2g vs V2: {worst:.2e} -> {"PASS" if worst <= 1e-10 else "FAIL"} (tolerance 1e-10)', flush=True)
