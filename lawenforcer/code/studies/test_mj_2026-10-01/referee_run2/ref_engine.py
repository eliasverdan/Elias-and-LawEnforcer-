# Referee of Test M-J run 2: my own driver around the FROZEN engine (imports scripts/msj_common.py; no startup(),
# no save(), nothing written outside this folder). It never calls msj_run.py, msj_controls.py or msj_drive.py.
#
# usage:  python ref_engine.py <jobfile.json> <outfile.jsonl>
# A job file is a list of jobs:
#   {"job": "replay", "curve": "Z5", "logk": 16.25, "from": "16.50", "item2": true}
#       the run's own step: M-Sigma's fit rule at logk from the STORED snapshot and n* of the curve point "from".
#   {"job": "nscan", "curve": "Z5", "logk": 16.25, "from": "16.25", "ns": [...], "refine": true, "tag": "..."}
#       Q solves at fixed n (continuation in the listed order, from the STORED snapshot of point "from", or
#       "from": "last" = the state left by the previous job of this process); with refine, every sign change of
#       M_h - 125.20 between adjacent solved n (same sign of lambda_s) is refined by brentq and validated with the
#       engine's own P._valid, as msig_common's scan does.
#       Optional: "xtol" (brentq; the engine's scan uses 1e-7), "target" (a seesaw target in eV other than the
#       curve's: POST HOC sensitivity only), "keep": "first_root"|"last_root" (the state handed to the next job).
#   {"job": "census", "curve": "F5", "logk": 16.25, "from": "16.25"}
#       the engine's own census_scan at one point (full n range), started from the curve's stored solution there.
# POST HOC wherever logk is not a grid point of the run or the n range goes beyond the run's own step.
import os, sys, json, math, time, hashlib

for _k in ('MSJ_DRY', 'MSJ_NO_SIGMA', 'MSJ_GRID', 'MSJ_THETA0_SIGMA', 'MSJ_FORCE_PATH', 'MSIG_DRY', 'MSIG_NO_SIGMA',
           'MSIG_GRID'):
    if os.environ.get(_k):
        sys.exit('development switch %s is set: refused' % _k)
for _k in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    if os.environ.get(_k) != '1':
        sys.exit('%s must be 1' % _k)

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
SCR = os.path.join(SR, 'scripts')
RES = os.path.join(SR, 'results')
sys.dont_write_bytecode = True
sys.path.insert(0, SCR)
os.chdir(SCR)                                    # the run was started from scripts/

import msj_common as MJ                          # frozen; installs R1-R13; opens no file for writing. Imported
                                                 # first: it puts scripts/_deps on sys.path, as in the run
import numpy as np
import scipy
from scipy.optimize import brentq

S, P, M, J, E, C = MJ.S, MJ.P, MJ.M, MJ.J, MJ.E, MJ.C
MH_T = MJ.MH_T
FROZEN = {'msj_common.py': '015031b7dfc7564961b3185569ae05ca4460c2ecc96f8d82d732be4053f3bf5f',
          'msj_run.py': '997e398a535904469051e242e87da224c3db2b460b2e9b4427055c04afa5b7ad'}


def say(*a):
    print(*a, flush=True)


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.ndarray):
        return [jsonable(v) for v in o.tolist()]
    if isinstance(o, float) and not math.isfinite(o):
        return repr(o)
    if isinstance(o, (str, int, float, bool)) or o is None:
        return o
    return repr(o)[:200]


def integrity():
    out = {}
    for f, h in FROZEN.items():
        out[f] = (sha(os.path.join(SCR, f)) == h)
    out['prefix'] = (MJ.prefix_hash()[0] == MJ.EXPECTED_SHA)
    out['pins'] = all(sha(os.path.join(SCR, f)) == h for f, h in MJ.PINS.items())
    out['inputs'] = all(sha(os.path.join(SR, f)) == h for f, h in MJ.INPUT_PINS.items())
    rb = MJ.rebinding_status()
    out['rebindings_ok'] = bool(MJ.rebindings_ok(rb))
    out['switches'] = dict(DRY=MJ.DRY, NO_SIGMA=MJ.NO_SIGMA, GRID=MJ.GRID_ENV, THETA0=MJ.THETA0_SIGMA,
                           FORCE=MJ.FORCE_PATH, S_DRY=S.DRY, S_NO_SIGMA=S.NO_SIGMA)
    out['content'] = MJ.member()['content']
    out['versions'] = dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__,
                           numpy_file=np.__file__, scipy_file=scipy.__file__)
    return out


_CUR = {}


def stored(curve):
    if curve not in _CUR:
        _CUR[curve] = json.load(open(os.path.join(RES, 'msj_curve_%s_run2.json' % curve)))
    return _CUR[curve]


def spec_of(curve):
    cur = stored(curve)
    spec = MJ.curve_spec(curve, bstar=cur['curve'].get('bstar'))
    for k in ('s2', 'fl', 'kappa_H', 'match', 'mpp', 'target'):
        if spec[k] != cur['curve'][k]:
            raise SystemExit('declaration mismatch for %s: %s' % (curve, k))
    return spec


def ctx(spec, target=None):
    return MJ.mj_ctx(spec['s2'], spec['fl'], spec['kappa_H'], spec.get('match'), spec.get('mpp'),
                     spec.get('target') if target is None else target)


def entry(curve, pt):
    cur = stored(curve)
    return cur['anchor'] if pt == 'anchor' else cur['points'][pt]


def brief(pr):
    c = pr.get('consistency') or {}
    mj = pr.get('mj') or {}
    return dict(Mh=pr.get('Mh'), Mt=pr.get('Mt'), mR=pr.get('mR'), Lambda=pr.get('Lambda'),
                consistent=pr.get('consistent'), a=c.get('a'), b=c.get('b'), c=c.get('c'), d=c.get('d'),
                f_ktr=c.get('f_ktr'), lam_s=c.get('lam_s_removal'), PS_min_lam_h=c.get('PS_min_lam_h'),
                c_light=c.get('c_light'), PS_min_lam_light_tree=c.get('PS_min_lam_light_tree'),
                lam_light=mj.get('lam_light'), lam_tree=mj.get('lam_tree'), lam_hs_eff=mj.get('lam_hs_eff'),
                gR_mR=mj.get('gR_mR'), pi2R=(mj.get('c22_m') or {}).get('pi2R'),
                phid=mj.get('phid_m2_over_mR2'), kHpos=mj.get('kappa_H_phid_positive'),
                PS_min_XL=mj.get('PS_min_XL'), dipXL=mj.get('light_dip_over_XL_min'),
                m_nu3_phys_eV=mj.get('m_nu3_phys_eV'), target_eV=mj.get('target_eV'),
                beta_Phi1_ktr=(mj.get('light_betas_ktr') or {}).get('beta_Phi1_ktr'),
                y_ktr=pr.get('y_ktr'))


LAST = dict(snap=None, n=None)


def job_replay(mem, g0, j):
    curve, lk = j['curve'], float(j['logk'])
    spec = spec_of(curve)
    src = entry(curve, j['from'])
    start, n0 = src['snap'], float(j.get('n0', src['n']))
    t0 = time.time()
    with ctx(spec, j.get('target')):
        if j.get('item2', True):
            r, s = S.fit_point(mem, 10.0 ** lk, start, g0, n0, say)
        else:                                    # the rule and its validation, without item 2's record-only scan
            S.reset_stats()
            with S.member_ctx(mem), S.q_guard():
                r, s = S.fit_nstar(mem['content'], 10.0 ** lk, start, g0, n0, say, None, S.N_HI, False)
    out = dict(job='replay', curve=curve, logk=lk, start_from=j['from'], n0=n0, item2=j.get('item2', True),
               target_override=j.get('target'), status=S.status_of(r), n=r.get('n'), error=r.get('error'),
               fit=(r.get('fit') or {}).get('method'), iterations=(r.get('fit') or {}).get('iterations'),
               wall_s=round(time.time() - t0, 1), rec=brief(r) if 'Mt' in r else None)
    key = 'anchor' if abs(lk - MJ.LMPLR) < 1e-9 else '%.2f' % lk
    ref = stored(curve)['points'].get(key) if key != 'anchor' else stored(curve)['anchor']
    if ref is not None and j.get('target') is None:
        out['stored'] = dict(status=ref.get('status'), n=ref.get('n'), **(brief(ref) if 'Mt' in ref else {}))
        if 'Mt' in r and 'Mt' in ref:
            out['diff'] = dict(dn=r['n'] - ref['n'], dMt=r['Mt'] - ref['Mt'], dMh=r['Mh'] - ref['Mh'],
                               dlam_s=r['consistency']['lam_s_removal'] - ref['consistency']['lam_s_removal'],
                               same_flags=all(r['consistency'].get(x) == ref['consistency'].get(x) for x in 'abcd'))
    if s is not None:
        LAST.update(snap=s, n=r.get('n'))
    return out


def job_nscan(mem, g0, j):
    curve, lk = j['curve'], float(j['logk'])
    spec = spec_of(curve)
    if j['from'] == 'last':
        start = LAST['snap']
    else:
        start = entry(curve, j['from'])['snap']
    kw = P.kw_of(10.0 ** lk)
    rows, roots = [], []
    t0 = time.time()
    with ctx(spec, j.get('target')), S.member_ctx(mem), S.q_guard():
        with J.swap_content(M.CONTENTS[mem['content']]):
            fb = (np.array(g0['u'], float), g0['Mt'])
            st = P.mkstate(start)
            for n in j['ns']:
                t1 = time.time()
                try:
                    s = M.q_at(float(n), kw, st, fb)
                    pr = S.point_record_x(s, kw)
                    row = dict(n=float(n), snap=P.snap(st), **brief(pr))
                    say('    n = %.4f: M_h = %.4f, M_t = %.4f, consistent %s (a %s b %s c %s d %s), lam_s %+.5f, '
                        'f(k) %.3f, phid %+.3f  [%.1f s]' % (n, pr['Mh'], pr['Mt'], pr['consistent'], row['a'], row['b'],
                                                            row['c'], row['d'], row['lam_s'], row['f_ktr'],
                                                            row['phid'] if row['phid'] is not None else float('nan'),
                                                            time.time() - t1))
                except Exception as ex:
                    row = dict(n=float(n), error=str(ex)[:200])
                    say('    n = %.4f: no Q solution (%s)  [%.1f s]' % (n, str(ex)[:100], time.time() - t1))
                rows.append(row)
            if j.get('refine', True):
                ok = sorted([r for r in rows if 'error' not in r], key=lambda r: r['n'])
                for ra, rb in zip(ok[:-1], ok[1:]):
                    ha, hb = ra['Mh'] - MH_T, rb['Mh'] - MH_T
                    if ha * hb > 0 or np.sign(ra['lam_s']) != np.sign(rb['lam_s']):
                        continue
                    st2 = P.mkstate(ra['snap'])

                    def hh(n):
                        return M.q_at(n, kw, st2, fb)['point']['Mh'] - MH_T
                    try:
                        r = brentq(hh, ra['n'], rb['n'], xtol=float(j.get('xtol', 1e-7)))
                        good, s = P._valid(kw, st2, fb, r)
                    except Exception as ex:
                        roots.append(dict(bracket=[ra['n'], rb['n']], error=str(ex)[:200]))
                        continue
                    pr = S.point_record_x(s, kw)
                    q = dict(n=float(r), valid=bool(good), bracket=[ra['n'], rb['n']], snap=P.snap(st2), **brief(pr))
                    roots.append(q)
                    say('    ROOT n = %.6f: M_h = %.4f, M_t = %.4f (%+.3f), valid %s, consistent %s (a %s b %s c %s d %s), '
                        'lam_s %+.5f, f(k) %.3f, phid %+.3f, kHpos %s' % (
                            r, pr['Mh'], pr['Mt'], pr['Mt'] - 172.57, good, pr['consistent'], q['a'], q['b'], q['c'],
                            q['d'], q['lam_s'], q['f_ktr'], q['phid'] if q['phid'] is not None else float('nan'),
                            q['kHpos']))
    solved = [r for r in rows if 'error' not in r]
    if solved:
        LAST.update(snap=solved[-1]['snap'], n=solved[-1]['n'])
    if roots and j.get('keep') in ('first_root', 'last_root'):
        good = [q for q in roots if 'snap' in q]
        if good:
            q = good[0] if j['keep'] == 'first_root' else good[-1]
            LAST.update(snap=q['snap'], n=q['n'])
    return dict(job='nscan', curve=curve, logk=lk, start_from=j['from'], tag=j.get('tag'),
                target_override=j.get('target'), rows=rows, roots=roots, wall_s=round(time.time() - t0, 1))


def job_census(mem, g0, j):
    """The engine's own census at one point (msig_common.census_scan, the function a census part of the FAIL path
    calls): the full scan over n in [0.25, 6.0], every bracket refined and validated; started as the real census
    starts, from the curve's stored solution at the point. POST HOC: no census ran in run 2."""
    curve, lk = j['curve'], float(j['logk'])
    spec = spec_of(curve)
    src = entry(curve, j['from'])
    t0 = time.time()
    with ctx(spec):
        out = S.census_scan(mem, 10.0 ** lk, src['snap'], g0, float(src['n']), say)
    roots = [dict(n=q['n'], Mh=q['Mh'], Mt=q['Mt'], consistent=q['consistent'], failing=q.get('failing'),
                  f_ktr=q.get('f_ktr'), lam_s=q.get('lam_s_removal'), bracket=q.get('bracket')) for q in out['roots']]
    return dict(job='census', curve=curve, logk=lk, start_from=j['from'], n0=float(src['n']), roots=roots,
                rejected=out.get('rejected'), brackets=out.get('brackets'), n_grid=out.get('n_grid'),
                n_grid_solved=out.get('n_grid_solved'), coverage=out.get('coverage'),
                max_Mh_consistent_grid=out.get('max_Mh_consistent_grid'), grid=out.get('grid'),
                wall_s=round(time.time() - t0, 1))


def main():
    jobs = json.load(open(os.path.join(HERE, sys.argv[1])))
    outp = os.path.join(HERE, sys.argv[2])
    if os.path.exists(outp):
        sys.exit('output %s exists: refused (nothing is overwritten)' % outp)
    integ = integrity()
    say('integrity:', json.dumps(integ))
    if not (integ['prefix'] and integ['pins'] and integ['inputs'] and integ['rebindings_ok']
            and all(integ[f] for f in FROZEN) and integ['content'] == 'LRT+S'
            and not any(integ['switches'].values())):
        sys.exit('integrity check failed')
    mem = MJ.member()
    t0 = time.time()
    g0, note = S.start_guess(mem, say)           # outside the M-J context, as run_curve does
    ref = stored('Z1')['starting_guess']
    dg = max(abs(a - b) for a, b in zip(list(g0['u']) + [g0['Mt']], list(ref['u']) + [ref['Mt']]))
    say('starting guess: %s ; max |difference| from the stored one %.3e ; %.1f s' % (note, dg, time.time() - t0))
    with open(outp, 'w', encoding='ascii', newline='\n') as f:
        f.write(json.dumps(jsonable(dict(job='header', integrity=integ, start_guess_diff=dg, note=note,
                                         started=time.strftime('%Y-%m-%d %H:%M:%S')))) + '\n')
        for j in jobs:
            say('\n=== %s' % json.dumps(j))
            t1 = time.time()
            try:
                out = (job_replay(mem, g0, j) if j['job'] == 'replay' else
                       job_census(mem, g0, j) if j['job'] == 'census' else job_nscan(mem, g0, j))
            except Exception as ex:
                import traceback
                out = dict(job=j['job'], curve=j.get('curve'), logk=j.get('logk'), exception=str(ex)[:300],
                           traceback=traceback.format_exc()[-1500:])
            out['spec'] = j
            out['seconds'] = round(time.time() - t1, 1)
            f.write(json.dumps(jsonable(out)) + '\n')
            f.flush()
            d = {k: v for k, v in out.items() if k not in ('rows', 'roots', 'spec', 'grid') or j['job'] == 'census' and k == 'roots'}
            say('--- result: %s' % json.dumps(jsonable(d))[:1500])
    say('\nDONE in %.0f s' % (time.time() - t0))


if __name__ == '__main__':
    main()
