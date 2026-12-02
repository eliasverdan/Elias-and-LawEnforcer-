"""r3_search.py -- referee searches (items 5 and the Lambda_b reading), with the record's search algorithm
(bau_common.run_card), Test BAU-S's P_F rule wrappers (sign and size), the start selector without the per-decade cap,
and the referee's frame (rlib.Frame) with the window cap M_3 <= m3max(k).
Jobs (index: description):
  Set A, reading (ii) (Lambda_beta = the window's Lambda_b(k), absolute band, H2), sizes (15, 16, 4, 16, 2, A/B):
    0: k 1.70 BF   1: k 1.70 FREE   2: k 1.40 BF   3: k 1.40 FREE
  Set B, item 5 (moving band, the record's Lambda_beta band, H2, Test BAU-D cells: delta bin x m_1 bin, s23 free,
  sizes as Test BAU-D stage 1):
    4: k 1.15 D4 M3   5: k 1.25 D4 M3   6: k 1.35 D4 M3   7: k 1.25 D5 M3   8: k 1.25 D4 M2   9: k 1.25 D5 M2
Seeds: S_SCAN A = 20261108200000, B = 20261108300000 (disjoint from GL-NR's, its C5 and the record's).
Usage: python r3_search.py WORKER NWORKERS.  Output: r3_out/rjob_XX.json, r3_search_w<W>_run1_output.txt."""
import sys
import json
import time
import pickle
import traceback
sys.dont_write_bytecode = True
import rlib as L
import r1_lib_lb as LB

B, S, R, D, np = L.B, L.S, L.R, L.D, L.np
worker, nw = int(sys.argv[1]), int(sys.argv[2])
OUT = L.HERE / 'r3_out'
OUT.mkdir(exist_ok=True)
sys.stdout = L.Tee(L.HERE / ('r3_search_w%d_run1_output.txt' % worker))
SEEDS = dict(A=20261108200000, B=20261108300000)
SIZES = (15, 16, 4, 16, 2, ('A', 'B'))
JOBS = [dict(k=1.70, ang='BF', band='abs', lam='Lb'), dict(k=1.70, ang='FREE', band='abs', lam='Lb'),
        dict(k=1.40, ang='BF', band='abs', lam='Lb'), dict(k=1.40, ang='FREE', band='abs', lam='Lb'),
        dict(k=1.15, ang='CELL', band='mov', lam=None, cell=(4, 3)),
        dict(k=1.25, ang='CELL', band='mov', lam=None, cell=(4, 3)),
        dict(k=1.35, ang='CELL', band='mov', lam=None, cell=(4, 3)),
        dict(k=1.25, ang='CELL', band='mov', lam=None, cell=(5, 3)),
        dict(k=1.25, ang='CELL', band='mov', lam=None, cell=(4, 2)),
        dict(k=1.25, ang='CELL', band='mov', lam=None, cell=(5, 2))]
for i, j in enumerate(JOBS):
    j['idx'] = i
    j['hist'] = 'H2'

with open(L.HERE / 'r_kappa_tables.pkl', 'rb') as f:
    TABS = pickle.load(f)
R._init(TABS)
ORIG = dict(fast=B.fast_eval, exact=B.exact_eval, top=B._diverse_top, mlmin=B.ML_MIN, mlmax=dict(B.ML_MAX),
            osc=B.OSC_NO_3S, sscan=dict(B.S_SCAN))


def put_back():
    B.fast_eval, B.exact_eval, B._diverse_top = ORIG['fast'], ORIG['exact'], ORIG['top']
    B.ML_MIN, B.ML_MAX, B.OSC_NO_3S, B.S_SCAN = ORIG['mlmin'], dict(ORIG['mlmax']), ORIG['osc'], dict(ORIG['sscan'])
    S._MODE['rule'] = None


def run(j):
    t0 = time.time()
    lines = []
    lam = LB.lb_range(j['k']) if j['lam'] == 'Lb' else None
    try:
        B.S_SCAN = dict(SEEDS)
        B.fast_eval, B.exact_eval = S.wrapped_fast_eval, S.wrapped_exact_eval
        B._diverse_top = S._top_nocap
        S._MODE['rule'] = 'pf'
        free = j['ang'] != 'BF'
        sizes = SIZES
        if j['ang'] == 'CELL':
            dj, mk = j['cell']
            d0, d1 = D.DELTA_BINS[dj]
            lo, hi = D.M1_BINS[mk]
            B.ML_MIN = lo
            B.ML_MAX = dict(ORIG['mlmax'], NO=hi)
            B.OSC_NO_3S = dict(s23=D.S23_RANGE, delta_deg=(d0, d1))
            sizes = D.sizes_for(mk, 1)
        with L.Frame(j['k'], j['band'], 'mov', cap=L.m3max(j['k']), lam=lam):
            card = B.Card('T0-P(real)', 'R', history=j['hist'], free_osc=free)
            res = B.run_card(card, TABS, 0, 5 + (j['idx'] % 3), j['idx'], sizes, log=lines.append)
            lab, dg = B.label_of(res)
            ex = res['exact']
            st = [e for e in ex if e.get('accepted') and L.strict(L.num(e))]
            adm = [e for e in st if e['sgn'] > 0 and (e.get('pf') or {}).get('pf_consistent')]
            win = [e for e in adm if e['M'][2] <= L.m3max(j['k'])]
        out = dict(job=j, lam=lam, label=lab, diagnostics=dg, n_exact=len(ex),
                   n_acc=sum(1 for e in ex if e.get('accepted')), n_strict=len(st), n_adm=len(adm), n_win=len(win),
                   best=[dict(M=e['M'], R_lo=e['R_lo'], R_core_lo=e['R_core_lo'], ml=e['ml'], delta=e['delta'],
                              s23=e['s23'], vt=e['sgn'] * e['avt'], pf=e.get('pf'), u=e['u'], cls=e['cls'])
                         for e in sorted(st, key=lambda e: -e['R_lo'])[:6]],
                   maxR=[max([e['R_hi'] for e in ex if e.get('accepted')], default=None),
                         max([e['R_lo'] for e in ex if e.get('accepted')], default=None)],
                   res=res, lines=lines, seconds=time.time() - t0, failed=False)
    except Exception:
        out = dict(job=j, failed=True, error=traceback.format_exc(), lines=lines, seconds=time.time() - t0)
    finally:
        put_back()
        L.restore()
    return out


print('referee search worker %d/%d start %s' % (worker, nw, L.utc()))
for j in JOBS:
    if j['idx'] % nw != worker:
        continue
    p = OUT / ('rjob_%02d.json' % j['idx'])
    if p.exists():
        print('job %d exists' % j['idx'])
        continue
    print('job %(idx)d: k %(k).2f %(hist)s band %(band)s %(ang)s lam %(lam)s %(cell)s ...' % dict(j, cell=j.get('cell')),
          flush=True)
    o = run(j)
    p.write_text(json.dumps(B._jsonable(o)), encoding='utf-8')
    if o['failed']:
        print('  FAILED: %s' % o['error'].strip().splitlines()[-1])
    else:
        print('  %.0f s ; label %s ; exact %d accepted %d strict %d admitted %d window %d ; max R_hi %s max R_lo %s ; %s'
              % (o['seconds'], o['label'], o['n_exact'], o['n_acc'], o['n_strict'], o['n_adm'], o['n_win'],
                 o['maxR'][0], o['maxR'][1], L.utc()), flush=True)
        for b in o['best'][:3]:
            print('     strict: M_3 %.4e ratio %.4f R_lo %.4f m_1 %.2f meV delta %.1f s23 %.3f vt %.3e P_F %s win %s'
                  % (b['M'][2], b['M'][2] / L.m3max(j['k']), b['R_lo'], 1e3 * b['ml'], np.degrees(b['delta']),
                     b['s23'], b['vt'], (b['pf'] or {}).get('verdict'), (b['pf'] or {}).get('window_abs_vt')))
print('worker %d done %s' % (worker, L.utc()))
