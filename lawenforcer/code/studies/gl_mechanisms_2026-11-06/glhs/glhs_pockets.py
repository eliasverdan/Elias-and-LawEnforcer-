"""Test GL-HS EXPLORATORY reading D3 (protocol below the marker; asserts the frozen prefix hash; cannot change a verdict).
For every B1 (point, sig) whose model-G family (the 'family' records of out/B1_w*.jsonl) passes S1 and S2 on the
interpolant at tan b values outside the grid T_G: the passing values are grouped into intervals (consecutive values
within 15 % of each other); for every interval that contains no T_G value, its geometric midpoint is solved exactly as
model G (roots on the saved map's interpolant, exact refinement) and put through glhs_run.py's chain.
Usage: python glhs_pockets.py <worker> <nworkers> -> out/POCKET_w<worker>.jsonl, glhs_pockets_w<worker>_run<N>_output.txt
(jobs ordered with the f >= 0.3 points first, then split j % nworkers == worker)."""
import sys, math, json, glob, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glhs_lib as G
FROZEN = G.assert_frozen()
src = (HERE / 'glhs_run.py').read_text(encoding='utf-8').split('\nT0 = time.time()\nF8 = ')[0]
WK, NW = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (0, 1)
sys.argv = ['glhs_run.py', str(WK), '1', 'POCKET']
ns = {'__file__': str(HERE / 'glhs_run.py'), '__name__': 'glhs_run_pocket'}
exec(compile(src, 'glhs_run.py', 'exec'), ns)
SETTINGS = {s[0]: (s[1], dict(s[2])) for s in ns['settings']()}
TG = G.TB_GRID
fams = []
for f in sorted(glob.glob(str(HERE / 'out' / 'B1_w*.jsonl'))):
    for line in open(f, encoding='utf-8'):
        r = json.loads(line)
        if r.get('kind') == 'family' and r.get('tanb_pass'):
            fams.append(r)
jobs = []
for r in fams:
    vals = sorted(r['tanb_pass'])
    groups = [[vals[0]]]
    for v in vals[1:]:
        if v <= groups[-1][-1] * 1.15:
            groups[-1].append(v)
        else:
            groups.append([v])
    for g in groups:
        lo, hi = g[0], g[-1]
        if any(lo / 1.15 <= t <= hi * 1.15 for t in TG):
            continue
        jobs.append((r['setting'], r['point'], tuple(r['cfg']), r['sig'], math.sqrt(lo * hi), lo, hi))
jobs.sort(key=lambda j: (j[0].startswith('1e-05'), j[0], j[1], j[3]))          # f >= 0.3 points first
njobs = len(jobs)
jobs = [j for i, j in enumerate(jobs) if i % NW == WK]
print(f'frozen {FROZEN[:16]}; {njobs} pocket jobs, {len(jobs)} for worker {WK}/{NW}', flush=True)
T0 = time.time()
maps = {}
for (sname, plabel, cfg, sig, tb, lo, hi) in jobs:
    st, pts = SETTINGS[sname]; Lb = pts[plabel]
    if sname not in maps:
        d = np.load(HERE / 'maps' / f'{sname}_B1.npz', allow_pickle=True)
        maps[sname] = {k: d[k] for k in d.files}
    mp = maps[sname]
    k = [i for i, c in enumerate(mp['combos']) if abs(c[0] / Lb - 1) < 1e-9 and (c[1], c[2]) == cfg][0]
    ip = G.InterpLocal(mp, k)
    brs = G.roots_G(ip, sig, tb, Lb, st.yt, st.yb, st.ytau)
    print(f'{sname} {plabel} sig {sig:+d} pocket [{lo:.4f}, {hi:.4f}] -> tan b {tb:.5f}: {len(brs)} interpolant roots', flush=True)
    for (ua, ub, flag) in brs:
        yy = G.refine_G(ns['ev'], st, Lb, cfg, sig, tb, ua, ub, 1e4, flag=flag)
        if yy is None:
            print('   refinement failed', flush=True)
            continue
        rec = ns['chain'](st, sname, plabel, Lb, cfg, sig, yy[0], yy[1], 'G', tb)
        rec['pocket'] = [lo, hi]; ns['emit'](rec)
        m = rec.get('match', {})
        print(f"   y {yy[0]:.5f} s {yy[1]:.5f} SC {rec.get('self_consistent')} (S1 {rec.get('S1')} |E| {rec.get('Enorm', float('nan')):.2e}) "
              f"band {rec.get('band')} ORDER {(rec.get('ORDER') or {}).get('ok')} lam_mR {m.get('lam_mR')} Mh {m.get('Mh')} "
              f"iv {rec.get('iv', {}).get('Delta_iv_CW')} adm {rec.get('admissible')} ({rec.get('sec')} s)", flush=True)
print(f'done {time.time() - T0:.0f} s', flush=True)
