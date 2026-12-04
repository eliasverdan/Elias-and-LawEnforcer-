"""RR5 control CTL-GLW (protocol s.6): GL-W's point computation for one point, with glw_lib imported read-only.
The lines are glw_points.py's for one row (su from glw.up to 3e16; p = glw.point(su, Lb, 1e4); W-B: flat_first at
p['c']). Point: (0.5, D), F:0.5, L_c. Usage: python ctl_glw_run.py"""
import sys, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
NOTES = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(NOTES / 'gl_mechanisms_2026-11-06' / 'glw'))
import glw_lib as L
print('GL-W frozen prefix', L.assert_frozen(L.FROZEN), flush=True)
WIN = json.load(open(L.HERE / 'glw_windows.json'))
row = [r for r in WIN['rows'] if r['case'] == [0.5, 'D'] and r['fit'] == 'F:0.5'][0]; rec = row['window']['pt_Lc']
t0 = time.time(); glw = L.GLW('sigma'); fit = L.fit_by_label('F:0.5')
su, info = glw.up(0.5, 'D', fit, 3e16); Lb = row['window']['L_c']
p = glw.point(su, Lb, 1e4)
print(f"(0.5, D) F:0.5 Lc Lb {Lb:.12e}: crossing {p['crossing']}; M_WR {p['MWR']:.10e} (recorded {rec['MWR']:.10e}, rel {p['MWR'] / rec['MWR'] - 1:+.1e}); "
      f"mu* {p['mustar']:.10e} (recorded {rec['mustar']:.10e}, rel {p['mustar'] / rec['mustar'] - 1:+.1e}); B {p['B']:.10f} (recorded {rec['B']:.10f}, "
      f"rel {p['B'] / rec['B'] - 1:+.1e}); sec {time.time() - t0:.0f}", flush=True)
t0 = time.time(); ff = L.flat_first(glw, p['c'])
print(f"W-B multistart at mu*: {ff['nstarts']} starts; flat first {ff['flat_first']}; minV {ff['minV']:+.1e}; second {ff['second']:+.3e}; "
      f"D5 up to doublets {ff['D5_up_to_doublets']}; strict D5 {ff['isD5_strict']}; sec {time.time() - t0:.0f}", flush=True)
print("recorded (glw_points_slow_w0_run1_output.txt l.18): (0.5, D) F:0.5 Lc Lb 1.9555e+15: M_WR 6.2355e+13 (1.380 m_R) ratio 31.36 B 0.00809 | "
      "flat first True (minV +2.1e-17) (73 s)")
