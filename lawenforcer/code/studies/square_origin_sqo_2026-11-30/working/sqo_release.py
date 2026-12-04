"""Scoping SQO, computation 6 (D1 of REPORT_SQO.txt s.4): RELEASE THE LEVER.
Test PM holds the up-down mixing E_ud(m_R) at H_b's value (Rule S) and finds that off-square portal points fail the
M_h window and usually nothing else.  Here, at such a point, the mixing is NOT held: the b84 factor t84 is used as the
free knob (as the record's lever), the third-family fit (a, y, s) is re-solved at each t84 (Check ST-E's first three
equations, unchanged), and t84 is moved until M_h(dK1) equals H_b's value.  Then Test PM's own record, flags, standing
and ORDER are run at that point, and E_ud is recorded against its declared band.
Exploratory, not part of Test PM; unrefereed.  Test PM's pm_run (and through it Test WR's wr_lib) is imported
read-only; nothing outside this folder is written.  Results: working/release_<name>.json and release_<name>_log.txt.
py -3.11 -B working/sqo_release.py NAME"""
import sys, os, json, time, math, pathlib, traceback
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
PMW = NOTES / 'start_map_pm_2026-11-30' / 'working'
sys.path.insert(0, str(PMW))
_argv = sys.argv[:]; sys.argv = sys.argv[:1]
import pm_run as PM                                  # noqa: E402 (read-only; patches wr_lib.pdict / setting in-process)
sys.argv = _argv
import numpy as np                                   # noqa: E402
from scipy.optimize import root                      # noqa: E402
W = PM.W

# name -> (spec, Test PM's stored file with the mixing held, used only for the starting values)
POINTS = {
    'AF095': ((1.0, 0.3, 0.9, 0.95, 1.0, 1.0), 'PM_L1000_f0300_s0900_p0950_1000_1000.json'),
    'FS095': ((1.0, 0.3, 0.9, 1.0, 1.0, 0.95), 'PM_L1000_f0300_s0900_p1000_1000_0950.json'),
    'AS095': ((1.0, 0.3, 0.9, 1.0, 0.95, 1.0), 'PM_L1000_f0300_s0900_p1000_0950_1000.json'),
    'AF105': ((1.0, 0.3, 0.9, 1.05, 1.0, 1.0), 'PM_L1000_f0300_s0900_p1050_1000_1000.json'),
    'AF090': ((1.0, 0.3, 0.9, 0.90, 1.0, 1.0), 'PM_L1000_f0300_s0900_p0900_1000_1000.json'),
}
MH_TOL = 0.03                                        # GeV
SC3 = np.array([1.0, 100.0, 1.0])
K1_E = None                                          # filled below: K1's E_ud(m_R), from H_b's -3.7 % (status summary 4.2)


def solve3(spec, t84, x0):
    """(a, y, s) at fixed t84: y_fit = y, s_fit = s, RG = 0 (the first three of wr_lib.res4's equations)."""
    def f(x):
        r = W.res4(spec, (x[0], x[1], x[2], t84))
        return np.array([1e3] * 3) if r is None else r[:3] * SC3
    sol = root(f, np.array(x0, float), method='hybr', options=dict(xtol=1e-13, factor=0.1))
    r = W.res4(spec, (sol.x[0], sol.x[1], sol.x[2], t84))
    ok = bool(r is not None and np.abs(r[:3]).max() <= 1e-10)
    return tuple(float(q) for q in sol.x), ok, (None if r is None else float(r[3])), int(sol.nfev)


def mh_of(spec, x4):
    fb = W.boundary(spec, x4)
    c0 = W.E4.c0_of(W.R, fb)
    rec = W.EN.record(W.R, c0, W.SIG, fb['y'], fb['s'], do_order=False, do_iv=False, do_t2=False)
    return rec.get('Mh_dK1'), rec.get('MWR_over_mR')


def run(name):
    spec, pmfile = POINTS[name]
    lf = open(HERE / f'release_{name}_log.txt', 'a', encoding='utf-8')

    def log(*a):
        s = time.strftime('%H:%M:%S', time.gmtime()) + ' ' + ' '.join(str(q) for q in a)
        print(s, flush=True); lf.write(s + '\n'); lf.flush()
    W.log = log; PM.log = log
    out = dict(name=name, spec=list(spec), target_Mh=W.MH_HB, E_target_held_by_PM=W.E_TGT, steps=[])
    t0 = time.time()
    W.load_engine(); PM.CUR_LN = 1.0; W.setting()
    log(f'engine loaded [{time.time() - t0:.0f} s]; point {name} spec {spec}')
    pm = json.loads((PMW / 'out' / pmfile).read_text(encoding='utf-8'))
    s0 = pm['solve']; x = (s0['a'], s0['y'], s0['s']); tA = float(s0['t84']); mA = float(pm['Mh_dK1'])
    out['pm_point'] = dict(label=pm['label'], Mh_dK1=mA, t84=tA, a=s0['a'], y=s0['y'], s=s0['s'], k=pm.get('k'))
    log(f"Test PM (mixing held): {pm['label']} M_h {mA:.4f} t84 {tA:.6f}")
    # control: this path reproduces Test PM's M_h at its own solution
    mc, kc = mh_of(spec, (x[0], x[1], x[2], tA))
    out['control'] = dict(Mh_dK1=mc, diff=(None if mc is None else mc - mA), k=kc)
    log(f'control: M_h at Test PM\'s solution through this path {mc} (difference {None if mc is None else mc - mA:+.2e})')
    pts = [(tA, mA, x)]
    tB = math.sqrt(tA * 1.0) if abs(tA - 1.0) > 0.02 else tA * 1.1       # first step: towards H_b's t84 = 1
    done = None
    for it in range(9):
        xs, ok, dE, nfev = solve3(spec, tB, pts[-1][2])
        if not ok:
            log(f'  t84 {tB:.6f}: the three-equation fit did not close; step halved')
            tB = 0.5 * (tB + pts[-1][0]); out['steps'].append(dict(t84=tB, fit=False)); continue
        mB, kB = mh_of(spec, (xs[0], xs[1], xs[2], tB))
        log(f'  t84 {tB:.6f}: a {xs[0]:.8f} y {xs[1]:.8f} s {xs[2]:.8f} -> M_h {mB} k {kB} E_ud - E_Hb {dE:+.6e} [nfev {nfev}]')
        out['steps'].append(dict(t84=tB, a=xs[0], y=xs[1], s=xs[2], Mh_dK1=mB, k=kB, dE=dE))
        if mB is None:
            tB = 0.5 * (tB + pts[-1][0]); continue
        pts.append((tB, mB, xs))
        if abs(mB - W.MH_HB) <= MH_TOL:
            done = (tB, mB, xs, dE); break
        (ta, ma, _), (tb_, mb, _) = pts[-2], pts[-1]
        if abs(mb - ma) < 1e-9:
            break
        tn = tb_ + (W.MH_HB - mb) * (tb_ - ta) / (mb - ma)             # secant in t84
        tn = min(max(tn, 0.5 * min(ta, tb_)), 2.0 * max(ta, tb_))       # no wild steps
        if tn <= 0:
            tn = 0.5 * tb_
        tB = tn
    if done is None:
        out['label'] = 'NO-RELEASE-SOLUTION'
        out['reason'] = 'M_h could not be brought to H_b\'s value by t84 with the fit closed'
        log(out['label']); return out
    t84, mh, xs, dE = done
    E_ud = W.E_TGT + dE
    out['released'] = dict(t84=t84, a=xs[0], y=xs[1], s=xs[2], Mh_dK1=mh, E_ud=E_ud, E_rel_to_Hb=E_ud / W.E_TGT - 1.0)
    # K1's value: H_b's E_ud is -3.7 % from K1 (status summary 4.2), flag band at K1 -12 % .. +16 %, standing +-3 %
    E_k1 = W.E_TGT / (1.0 - 0.037)
    out['released']['E_rel_to_K1'] = E_ud / E_k1 - 1.0
    out['released']['in_K1_flag_band'] = bool(-0.12 <= E_ud / E_k1 - 1.0 <= 0.16)
    log(f"released: t84 {t84:.6f} M_h {mh:.4f} E_ud {E_ud:+.8f} ({100 * (E_ud / W.E_TGT - 1):+.2f} % from H_b, "
        f"{100 * (E_ud / E_k1 - 1):+.2f} % from K1; flag band -12..+16 %: {out['released']['in_K1_flag_band']})")
    fb = W.boundary(spec, (xs[0], xs[1], xs[2], t84))
    t1 = time.time()
    rec, flags = W.record_flags(spec, fb)
    out['flags'] = flags; out['Mh_dK1'] = rec.get('Mh_dK1'); out['k'] = rec.get('MWR_over_mR')
    out['iv'] = (rec.get('iv_full') or {}).get('CW'); out['long_lived'] = rec.get('N3_longlived')
    lo = rec.get('lowE') or {}
    out['E_ud_record'] = float(lo['E'][0][1]) if lo.get('E') else None
    log(f"record [{time.time() - t1:.0f} s]: M_h {out['Mh_dK1']} k {out['k']} flags {flags}")
    bad = [k for k in ('F', 'N1', 'N2_hess', 'N3', 'N4', 'parity_ok') if not flags.get(k)]
    if bad:
        out['label'] = 'FAILS-' + '+'.join(bad); log(out['label']); return out
    t1 = time.time(); m = W.margin(fb); out['standing'] = W.standing(m)
    log(f"standing {out['standing']['STANDING']} margin {out['standing']['margin']:+.4f} at {out['standing']['margin_at']} "
        f"[{time.time() - t1:.0f} s]")
    t1 = time.time(); o = W.order(fb, 'R', log_rows=False)
    out['order'] = dict(n_run=o['n_run'], n_starts=o['n_starts'], OR=o['OR'], lowest_nonD5=o['lowest_nonD5'], V_D5=o['V_D5'])
    log(f"ORDER ({o['n_run']} of {o['n_starts']}) OR {o['OR']} lowest non-D5 {o['lowest_nonD5']} [{time.time() - t1:.0f} s]")
    if not o['OR']:
        out['label'] = 'FAILS-OR'
    else:
        out['label'] = 'WORKS-STANDING' if out['standing']['STANDING'] else 'WORKS-FLAGS'
    log(f"=== {name}: {out['label']} (mixing released)")
    return out


if __name__ == '__main__':
    nm = sys.argv[1]
    f = HERE / f'release_{nm}.json'
    try:
        out = run(nm)
    except Exception as e:                            # noqa: BLE001
        out = dict(name=nm, label='ERROR', error=repr(e), traceback=traceback.format_exc())
        print(out['traceback'], flush=True)
    out['utc'] = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
    f.write_text(json.dumps(W.C4.clean(out), indent=1, default=float), encoding='utf-8')
