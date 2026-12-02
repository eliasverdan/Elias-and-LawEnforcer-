"""Referee of Test HSM, script 3: the off-grid pockets at f = 0.5681 and the tan b -> 1 end of case H.

For a setting and branch it
 1. rebuilds GL-HS's interpolant from the run's saved map (maps/<setting>.npz; glhs_lib.InterpLocal, read-only);
 2. scans tan b around the pocket (or towards 1) with glhs_lib.roots_G on the interpolant and prints, per root, the
    interpolant's S1 margin and |E| (GL-HS's own functions);
 3. refines the passing roots exactly (glhs_lib.refine_G at the run's lambda_0) and puts each through the record's
    chain: hsm_run.py's chain(), executed from its source (nothing of hsm_run.py's run or output code is executed;
    its two mkdir lines are skipped), plus this referee's own evaluation (r2_reproduce.evaluate).
Writes nothing but stdout.
Usage (from this folder): py -3.11 r3_pockets.py <job> [<job> ...]   jobs: P1, P2, P3, Q0, Q1
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np   # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
WK = HERE.parent
sys.path.insert(0, str(HERE))
import r2_reproduce as R   # noqa: E402
G = R.G

src = (WK / 'hsm_run.py').read_text(encoding='utf-8').split('\nmode = sys.argv[1]')[0]
assert "(HERE / 'maps').mkdir(exist_ok=True)" in src and "(HERE / 'out').mkdir(exist_ok=True)" in src
src = src.replace("(HERE / 'maps').mkdir(exist_ok=True)", 'pass').replace("(HERE / 'out').mkdir(exist_ok=True)", 'pass')
ns = {'__file__': str(HERE / 'hsm_run_exec_copy.py'), '__name__': 'hsm_run_referee'}
T0 = time.time()
exec(compile(src, 'hsm_run.py', 'exec'), ns)
hs, ev, chain = ns['hs'], ns['ev'], ns['chain']
print(f'hsm_run.py chain() loaded; engine built in {time.time() - T0:.0f} s', flush=True)

JOBS = {
    'P1': ('0.5681D_mpsc_t0', 1, 0.0168, 'pocket'),
    'P2': ('0.5681S_mpsc_t1', -1, 0.0300, 'pocket'),
    'P3': ('0.5681D_mpsc_t0', -1, 0.0233, 'pocket'),
    'Q0': ('1e-05H_mpsc_t0', 1, None, 'tb1'),
    'Q1': ('1e-05H_mpsc_t1', -1, None, 'tb1'),
}


def interp_for(name):
    d = np.load(WK / 'maps' / f'{name}.npz', allow_pickle=True)
    mp = {k: d[k] for k in d.files}
    return G.InterpLocal(mp, 0)


def scan(ip, st, Lb, sig, tbs):
    rows = []
    for tb in tbs:
        for (ua, ub, flag) in G.roots_G(ip, sig, tb, Lb, st.yt, st.yb, st.ytau):
            um = math.sqrt(ua * ub)
            yv, sv = G.yt_s_of_u(sig, tb, um, st.yb, st.ytau)
            Mu, Md = ip.blocks(np.array([float(yv)]), np.array([float(sv)]))
            c = G.conditions(Mu, Md, np.array([float(yv)]), np.array([float(sv)]), sig, st.yt, st.yb, st.ytau)
            rows.append(dict(tb=tb, ua=ua, ub=ub, flag=flag, y=float(yv), s=float(sv), S1m=float(c['S1_margin'][0]),
                             S1=bool(c['S1'][0]), E=float(c['Enorm'][0]), su=float(c['su'][0] ** 2)))
            r = rows[-1]
            print(f"   interp tb {tb:.5f}: y {r['y']:.5f} s {r['s']:.5f} S1 {int(r['S1'])} margin {r['S1m']:+.2e} |E| {r['E']:.2e} "
                  f"sigma_u {r['su']:.3f} [{flag}]", flush=True)
    return rows


def through_chain(name, st, Lb, lN, sig, tb, row):
    yy = G.refine_G(ev, st, Lb, (1.0, 1.0), sig, tb, row['ua'], row['ub'], lN, flag=row['flag'])
    if yy is None:
        print('   exact refinement failed', flush=True); return
    t1 = time.time()
    rec = chain(st, name, 'MPSC', Lb, (1.0, 1.0), sig, yy[0], yy[1], 'G', tb, lN)
    m = rec.get('match') or {}; gw = rec.get('GW') or {}
    eig = sorted(rec.get('M4_eig') or [float('nan')] * 4)
    print(f"   CHAIN tb {tb:.5f}: y {yy[0]:.6f} s {yy[1]:.6f} tanb {rec.get('tanb')} S1 {rec.get('S1')} S2 {rec.get('S2')} "
          f"S3 {rec.get('S3')} (RG {rec.get('RG', float('nan')):+.1e}) SC {rec.get('self_consistent')} |E| "
          f"{rec.get('Enorm', float('nan')):.2e} lam_h {rec.get('lam_h')} M4 {np.round(eig, 8).tolist()} sigma_u "
          f"{rec.get('sigma_u')} | GW {gw.get('conv')} MWR/mu_m {(gw.get('MWR') or float('nan')) / st.mend:.4f} band "
          f"{rec.get('band')} ORDER {(rec.get('ORDER') or {}).get('ok')} | two_field {m.get('two_field')} lam_mR "
          f"{m.get('lam_mR')} Mh {m.get('Mh')} stability {m.get('stability')} iv {(rec.get('iv') or {}).get('Delta_iv_CW')} "
          f"admissible {rec.get('admissible')} ({time.time() - t1:.0f} s)", flush=True)
    R.evaluate(hs, ev, name, sig, 'G', yy[0], yy[1], rec=rec, full=True, label=f'own@tb{tb:.5f}')


for job in sys.argv[1:]:
    name, sig, tbc, kind = JOBS[job]
    st, Lb, lN = R.setting(name)
    ip = interp_for(name)
    print(f'##### {job}: {name} sig {sig:+d} ({kind}); lambda_0 {lN:.6g}', flush=True)
    if kind == 'pocket':
        tbs = list(np.geomspace(0.85 * tbc, 1.15 * tbc, 31))
        rows = scan(ip, st, Lb, sig, tbs)
        pas = [r for r in rows if r['S1'] and r['E'] <= 0.01]
        print(f'   interpolant: {len(pas)} passing roots at tan b {sorted(set(round(r["tb"], 5) for r in pas))}', flush=True)
        pick = []
        if pas:
            tmid = math.sqrt(min(r['tb'] for r in pas) * max(r['tb'] for r in pas))
            print(f'   pocket midpoint tan b {tmid:.6f}', flush=True)
            rows2 = scan(ip, st, Lb, sig, [tmid])
            pick = [(tmid, r) for r in rows2 if r['S1m'] > -1e-4 and r['E'] < 0.0105]
            if not pick:
                pick = [(r['tb'], r) for r in pas[:1]]
        else:
            # the run's own family point: take the root with the largest interpolant S1 margin near tbc
            cand = sorted(rows, key=lambda r: -r['S1m'])[:1]
            pick = [(r['tb'], r) for r in cand]
        for tb, r in pick[:2]:
            through_chain(name, st, Lb, lN, sig, tb, r)
    else:
        for line in open(WK / 'out' / f'{name}.jsonl', encoding='utf-8'):
            q = json.loads(line)
            if q['kind'] == 'family' and q['sig'] == sig:
                hi = sorted([p for p in q['pts'] if 0.75 <= p['tanb'] <= 1.05], key=lambda p: p['tanb'])
                print(f'   family points with 0.75 <= tan b <= 1.05: {len(hi)}', flush=True)
                for p in hi[::max(1, len(hi) // 25)]:
                    print(f"     tb {p['tanb']:.4f} y {p['y']:.4f} s {p['s']:.5f} S1 {int(p['S1'])} margin {p['S1_margin']:+.2e} "
                          f"|E| {p['E']:.2e} sigma_u {p['sigma_u']:.3f}", flush=True)
        tbs = [0.84, 0.88, 0.92, 0.95, 0.97, 0.98, 0.99]
        rows = scan(ip, st, Lb, sig, tbs)
        pas = [r for r in rows if r['S1m'] > -1e-4 and r['E'] < 0.0105]
        print(f'   interpolant: {len(pas)} candidates (S1 margin > -1e-4, |E| < 0.0105) at tan b '
              f'{[round(r["tb"], 3) for r in pas]}', flush=True)
        for r in pas[-2:]:
            through_chain(name, st, Lb, lN, sig, r['tb'], r)
print(f'done in {time.time() - T0:.0f} s', flush=True)
