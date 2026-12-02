"""Referee of scoping FNS, engine side, second job (one process; run after ref_engine.py has ended).
Question: the report says that N = 4 does not close with sAF alone at Lambda_b = 1.5e15 because the band N1 fails by
2.8 % (k 1.747 against 1.7). Is that inside the effect of the declared-unphysical threshold convention?
  D2  N = 4, Lambda_b = 1.5e15 GeV, the added family switched on at 1 TeV (fns_sm.MZ = 1000 in this process only),
      sAF from the stored trial (out/final_N4_s2b_lb15_noorder_run1.json), fit re-solved; then sAF moved by secant
      steps (slope -550 GeV per unit, the report's) until |M_h(dK1) - 125| <= 1 GeV, as GL-JN's S2b does;
      GL-JN's record without ORDER at each step; then order_check (GL-JN's routine, its own seeds) at the last one.
Writes only ref_engine2_out.txt and ref_engine2.json in this folder."""
import sys, os, time, json, math, pathlib, traceback
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
HERE = pathlib.Path(__file__).resolve().parent
WORK = HERE.parent
NOTES = WORK.parents[1]
GLMF = NOTES / 'gl_mechanisms_2026-11-06'
GLJN = NOTES / 'gl_joint_nt_2026-11-10' / 'gljn'
sys.path.insert(0, str(GLJN)); sys.path.insert(0, str(GLMF / 'glhe')); sys.path.insert(0, str(WORK))
LOG = open(HERE / 'ref_engine2_out.txt', 'a', encoding='utf-8', newline='\n', buffering=1)


def log(*a):
    s = time.strftime('%H:%M:%S', time.gmtime()) + ' ' + ' '.join(str(x) for x in a)
    LOG.write(s + '\n'); LOG.flush(); print(s, flush=True)


import numpy as np
t0 = time.time()
import glhe_lib as HE
import gljn_eng as EN
import fns_sm as FS
import fns_eng as FE
R = HE.make_HR('191')
log(f'=== referee engine job 2 start; engine loaded {time.time() - t0:.0f} s')
RES = dict(steps=[])


def save():
    (HERE / 'ref_engine2.json').write_text(json.dumps(HE.clean(RES), indent=1, default=float), encoding='utf-8',
                                           newline='\n')


KEYS = ('conv', 'k', 'B', 'RG', 'Mh', 'Mh_dK1', 'dK1_over_K', 'long_lived', 'iv_CW', 'N1', 'N3', 'N4', 'S3')
try:
    d = json.loads((WORK / 'out' / 'final_N4_s2b_lb15_noorder_run1.json').read_text(encoding='utf-8'))
    C1 = FE.c1_boundary()
    sAF = float(d['sAF']); cur = dict(a=float(d['solved']['a']), y=float(d['solved']['y']), s=float(d['solved']['s']))
    log('stored trial (thresholds at M_Z): sAF %.6f' % sAF, {k: d['solved'].get(k) for k in KEYS})
    FS.MZ = 1000.0; FS._REF.clear()
    pt = FS.point(4)
    st, p = FE.setup(R, 4, C1['f'], Lb=1.5e15, point=pt)
    log('point (1 TeV):', {k: pt[k] for k in ('mR', 'g0', 'yt', 'yb', 'ytau')}, 'b', dict(R.hs.b))
    last = None
    for it in range(4):
        pp = dict(C1['p']); pp['sAF'] = sAF
        sol = EN.solve(R, pp, C1['bhat'], 1, cur['a'], cur['y'], cur['s'])
        if 'a' not in sol:
            log('sAF %.6f: no solution' % sAF, {k: v for k, v in sol.items() if k != 'c0'}); break
        cur = dict(a=sol['a'], y=sol['y'], s=sol['s'])
        rec = EN.record(R, sol['c0'], 1, sol['y'], sol['s'], do_order=False)
        b = FE.brief(rec)
        row = dict(sAF=sAF, a=sol['a'], y=sol['y'], s=sol['s'], **{k: b.get(k) for k in KEYS})
        RES['steps'].append(row); save()
        log('sAF %.6f a %.6f:' % (sAF, sol['a']), json.dumps(HE.clean({k: b.get(k) for k in KEYS})))
        last = (sol, rec, row)
        if b.get('Mh_dK1') is None or abs(b['Mh_dK1'] - 125.0) <= 1.0:
            break
        sAF = sAF + (b['Mh_dK1'] - 125.0) / 550.0
    if last is not None and last[2].get('Mh_dK1') is not None and abs(last[2]['Mh_dK1'] - 125.0) <= 1.0:
        sol, rec, row = last
        ce = HE.evaluate(R, sol['c0'], sol['y'], sol['s'])['gw']['c_e']
        log('order_check at the last step (GL-JN routine, its own seeds, 16 random starts) ...')
        o = EN.order_check(R, ce, nrand=16)
        RES['order'] = {k: v for k, v in o.items() if k != 'kicks'}
        RES['order']['kicks'] = [(k['block'], k['value'], k['isD5']) for k in o['kicks']]
        RES['order']['Lh_min'] = rec['base'].get('Lh_min')
        log('ORDER:', json.dumps(HE.clean(RES['order'])))
except Exception:
    log('FAILED\n' + traceback.format_exc())
finally:
    FS.MZ = 91.1880; FS._REF.clear()
    FE.restore(R)
save()
log(f'=== referee engine job 2 done ({time.time() - t0:.0f} s)')
