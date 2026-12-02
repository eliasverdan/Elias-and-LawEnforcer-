"""Referee check 6 (Test MP): the run's M_WR at all 24 points against GL-W's own scan (6 Nov, lambda_N = 1e4, grid
points 9.28e14 and 1.125e15 GeV bracket both meeting scales), by log-log interpolation and by a quadratic through three
grid points. Also lambda_D5(m_R). Reads only (GL-W's glw_scan_out/worker*.json). No engine.
Usage: py -3.11 ref_scan_interp.py > ref_scan_interp_output.txt"""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
MR = 4.518e13
rows = [json.loads(l) for l in open(HERE.parent / 'mp_points.jsonl', encoding='utf-8')]
grid = {}
for p in sorted((NOTES / 'gl_mechanisms_2026-11-06' / 'glw' / 'glw_scan_out').glob('worker*.json')):
    for cb in json.load(open(p, encoding='utf-8'))['combos']:
        grid[(tuple(cb['case']), cb['fit'])] = [(q['Lb'], q['10000.0']) for q in cb['points'] if q.get('10000.0')]
worst = 0.0; worst_q = 0.0
for r in rows:
    pts = sorted(grid[(tuple(r['case']), r['fit'])])
    L = np.array([math.log(a) for a, _ in pts]); M = np.array([math.log(b['MWR']) for _, b in pts])
    lam = np.array([b.get('lam_mR', np.nan) if not b['crossing'] else np.nan for _, b in pts])
    x = math.log(r['Lb'])
    k = int(np.searchsorted(L, x)) - 1
    lin = math.exp(np.interp(x, L, M)) / MR
    q = np.polyfit(L[k - 1:k + 2], M[k - 1:k + 2], 2)
    quad = math.exp(np.polyval(q, x)) / MR
    laml = float(np.interp(x, L[k - 1:k + 3], lam[k - 1:k + 3]))
    worst = max(worst, abs(lin / r['MWR_over_mR'] - 1)); worst_q = max(worst_q, abs(quad / r['MWR_over_mR'] - 1))
    print(f"{tuple(r['case'])} {r['fit']:7s} {r['which']}: Lb {r['Lb']:.4e} between grid {math.exp(L[k]):.4e} and "
          f"{math.exp(L[k + 1]):.4e} (crossing there: {pts[k][1]['crossing']}, {pts[k + 1][1]['crossing']}); "
          f"run M_WR/m_R {r['MWR_over_mR']:.5f}; GL-W grid interp: linear {lin:.5f}, quadratic {quad:.5f}; "
          f"lam_D5(m_R) run {r['lam_D5_at_eval']:.5f}, grid interp {laml:.5f}")
print(f'largest |grid/run - 1|: linear {worst:.2e}, quadratic {worst_q:.2e}')
