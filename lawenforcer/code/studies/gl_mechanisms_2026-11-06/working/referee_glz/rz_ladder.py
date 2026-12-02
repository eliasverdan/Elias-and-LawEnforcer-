"""Referee recomputation of GL-Z grid statuses and windows with the D5 zero located on the dense output (an event),
so that a zero that occurs between the last of GL-Z's 200 save points and the runaway stop is not missed.
Usage: python rz_ladder.py <job> [<n grid points>]   jobs: see JOBS. Output: rz_ladder_<job>.json (+ printed log).
For each grid Lambda_b (GL-Z's 41-point grid, or every k-th point): my trajectory, my down-run (DOP853, cap 1e9),
the first D5 zero before the stop, B, M_WR (W1 convention), the probe minimum at mu*, and whether GL-Z's save grid
(linspace(ln Lambda_b, ln m_R, 200)) has a point between the zero and the stop (if not, GL-Z's code cannot see it).
Then the band edges by brentq on ln M_WR between neighbouring points with a W1 value, and GL-M's comparison word."""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '2'
import sys, math, time, json, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.optimize import brentq
import rz_common as R
import rz_point as P

POLE = (1.0, 1 / math.sqrt(8), 1 / math.sqrt(2))
JOBS = {
    'D400': ('ZA', 'D', 'F:0.5', 1e4, 400.0, None),
    'D1000': ('ZA', 'D', 'F:0.5', 1e4, 1000.0, None),
    'S400': ('ZA', 'S', 'F:0.5', 1e4, 400.0, None),
    'S1000': ('ZA', 'S', 'F:0.5', 1e4, 1000.0, None),
    'F400': ('ZF', 'S', None, 1e4, 400.0, POLE),
    'F1000': ('ZF', 'S', None, 1e4, 1000.0, POLE),
    'D100': ('ZA', 'D', 'F:0.5', 1e4, 100.0, None),
    'S100': ('ZA', 'S', 'F:0.5', 1e4, 100.0, None),
    'F100': ('ZF', 'S', None, 1e4, 100.0, POLE),
    'D400L7': ('ZA', 'D', 'F:0.5', 1e7, 400.0, None),
    'D100L7': ('ZA', 'D', 'F:0.5', 1e7, 100.0, None),
    'E100': ('ZF', 'S', None, 1e4, 100.0, (1.0, 1.0, 1.0)),
    'E1000': ('ZF', 'S', None, 1e4, 1000.0, (1.0, 1.0, 1.0)),
    'S07': ('ZA', 'S', 'F:0.7', 1e4, 100.0, None),
    'S08': ('ZA', 'S', 'F:0.8', 1e4, 100.0, None),
    'S20': ('ZA', 'S', 'F:0.5', 1e4, 20.0, None),
    'S40': ('ZA', 'S', 'F:0.5', 1e4, 40.0, None),
    'S4pi': ('ZA', 'S', 'F:0.5', 1e4, 4 * math.pi, None),
    'E4pi': ('ZF', 'S', None, 1e4, 4 * math.pi, (1.0, 1.0, 1.0)),
}
job = sys.argv[1]
stride = int(sys.argv[2]) if len(sys.argv) > 2 else 1
lo_hi = (float(sys.argv[3]), float(sys.argv[4])) if len(sys.argv) > 4 else None
variant, pattern, fitlab, lN, FUV, ratios = JOBS[job]
ctx = P.Ctx()
fit = None
if fitlab:
    fit = R.gr.fit_F(float(fitlab.split(':')[1])) if fitlab.startswith('F:') else R.gr.fit_Fp(float(fitlab.split(':')[1]))
grid = list(np.logspace(14, math.log10(2.4e18), 41))
if lo_hi:
    grid = [x for x in grid if lo_hi[0] <= x <= lo_hi[1]]
grid = grid[::stride]
cache = {}


def evaluate(Lb):
    key = round(math.log(Lb), 10)
    if key in cache:
        return cache[key]
    t0 = time.time()
    try:
        if variant == 'ZA':
            tr = P.traj_ZA(ctx, Lb, pattern, fit, FUV)
        else:
            tr = P.traj_ZF(ctx, Lb, FUV, ratios=ratios)
    except Exception as e:                                       # noqa: BLE001
        rec = dict(Lb=Lb, traj_ok=False, err=str(e)); cache[key] = rec; return rec
    Ym = tr.Y(R.TR)
    p, sol = P.gw(ctx, tr, Lb, lN)
    tb = math.log(Lb)
    rec = dict(Lb=Lb, traj_ok=True, f_mR=[float(x) for x in Ym[:, 0]], y3_mR=float(Ym[2, 1]), s3_mR=float(Ym[2, 2]),
               Y_top=[float(x) for x in tr.Y(tb)[2]], sec=0.0)
    rec.update({k: v for k, v in p.items() if k[0] != '_'})
    # would GL-Z's save grid see the zero? (a save point in [t_stop, t*])
    if p.get('mustar'):
        tsv = np.linspace(tb, R.TR, 200)
        tstar = math.log(p['mustar']); tstop = math.log(p['mu_stop'])
        rec['seen_by_save_grid'] = bool(np.any((tsv <= tstar + 1e-12) & (tsv >= tstop - 1e-12)))
    rec['sec'] = round(time.time() - t0, 2)
    cache[key] = rec
    return rec


def MWR(Lb):
    r = evaluate(Lb)
    return r.get('MWR') if r.get('w1') else None


t00 = time.time()
recs = []
for Lb in grid:
    r = evaluate(Lb)
    recs.append(r)
    print(f"{Lb:.4e}: traj {r['traj_ok']} f3(mR) {r.get('f_mR', [None]*3)[2]} stop/Lb {r.get('stop_over_Lb', float('nan')):.5f} "
          f"runaway {r.get('runaway')} zero {r.get('n_d5_zeros')} mu*/Lb {r.get('mustar_over_Lb')} B {r.get('B')} "
          f"MWR/mR {(r.get('MWR') or float('nan')) / R.MR:.4f} pmin {r.get('probe_min')} seen {r.get('seen_by_save_grid')} "
          f"{r['sec']} s", flush=True)
# windows on the evaluated grid: band crossings between neighbours with a W1 value
lnb = (math.log(R.BAND[0]), math.log(R.BAND[1]))
wins = []; cur = None
xs = [math.log(r['Lb']) for r in recs]
for i, r in enumerate(recs):
    m = MWR(r['Lb'])
    inb = m is not None and R.BAND[0] <= m <= R.BAND[1]
    if i > 0:
        mp = MWR(recs[i - 1]['Lb'])
        if mp is not None and m is not None:
            for k_, e in enumerate(lnb):
                if (math.log(mp) - e) * (math.log(m) - e) < 0:
                    xr = brentq(lambda x: math.log(MWR(math.exp(x)) or 1e-300) - e, xs[i - 1], xs[i], xtol=1e-4)
                    if k_ == 0:
                        cur = [math.exp(xr), 'band 0.6']
                    elif cur is not None:
                        wins.append(dict(L_lo=cur[0], L_hi=math.exp(xr), lo_by=cur[1], hi_by='band 1.7')); cur = None
                    else:
                        wins.append(dict(L_lo=None, L_hi=math.exp(xr), lo_by='open', hi_by='band 1.7'))
        elif inb and cur is None:
            cur = [r['Lb'], 'defined edge (grid)']
        elif (not inb) and m is None and cur is not None:
            wins.append(dict(L_lo=cur[0], L_hi=recs[i - 1]['Lb'], lo_by=cur[1], hi_by='defined edge (grid)')); cur = None
    elif inb:
        cur = [r['Lb'], 'grid end']
if cur is not None:
    wins.append(dict(L_lo=cur[0], L_hi=recs[-1]['Lb'], lo_by=cur[1], hi_by='grid end'))
words = []
for w in wins:
    if w['L_lo'] is None:
        words.append('n/a'); continue
    words.append(R.G.compare(w['L_lo'], w['L_hi'], R.FB))
st = {}
for r in recs:
    s = 'NO-TRAJ' if not r['traj_ok'] else ('W1' if r.get('w1') else ('RUNAWAY' if r.get('runaway') else
                                                                         ('STOP' if not r.get('reached') else 'NO-VALUE')))
    st[s] = st.get(s, 0) + 1
missed = [r['Lb'] for r in recs if r.get('w1') and r.get('seen_by_save_grid') is False]
print(f'\n{job}: statuses {st}; W1 points that GL-Z\'s save grid cannot see: {len(missed)}; windows {wins} -> {words}; '
      f'{time.time() - t00:.0f} s', flush=True)
json.dump(dict(job=job, spec=JOBS[job], stride=stride, recs=recs, windows=wins, words=words, statuses=st,
               missed_by_save_grid=missed), open(HERE / f'rz_ladder_{job}.json', 'w'), indent=1, default=float)
