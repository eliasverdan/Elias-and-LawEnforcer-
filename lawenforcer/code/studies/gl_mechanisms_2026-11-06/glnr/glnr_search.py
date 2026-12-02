"""glnr_search.py -- Test GL-NR decisive targeted searches (protocol s.4.3).  DECISIVE: asserts the frozen prefix hash
first.

One job = (k, history, band, angle setting).  The record's card T0-P(real), normal ordering, all 16 classes, Test BAU-S's
P_F rule (sign and size; card S), the record's search algorithm (bau_common.run_card) with Test BAU's variant sizes
(15, 16, 4, 16, 2; seeds A and B), the start selector without the per-decade cap (Test BAU-S profile, Test BAU-D), and
the overrides of glnr_lib.set_k(k, band, tail='mov', cap='window'): the acceptance cap is the window's largest M_3,
m3max(k) = 0.5681 k m_R / 0.540755.

Usage: python glnr_search.py WORKER NWORKERS   (worker w runs the jobs with index % NWORKERS == w, in order; a job
whose result file exists is skipped).  Output: search_out/job_XX.json, glnr_search_w<W>_run<N>_output.txt.
"""
import sys
import json
import time
import traceback
sys.dont_write_bytecode = True
import glnr_lib as L

H = L.assert_frozen()
B, S, R, np = L.B, L.S, L.R, L.np
worker = int(sys.argv[1])
nw = int(sys.argv[2])
run = int(sys.argv[3]) if len(sys.argv) > 3 else 1
OUT = L.GLNR / 'search_out'
OUT.mkdir(exist_ok=True)
logp = L.GLNR / ('glnr_search_w%d_run%d_output.txt' % (worker, run))
if logp.exists():
    raise SystemExit('ABORT: %s exists' % logp)
sys.stdout = L.Tee(logp)

K_S = (1.14, 1.40, 1.70)
SIZES = (15, 16, 4, 16, 2, ('A', 'B'))
S_SCAN_NR = dict(A=20261108000000, B=20261108500000)


def job_list():
    jobs = []
    for ang in ('FREE', 'BF'):
        for h in ('H1', 'H2'):
            for band in ('mov', 'abs'):
                for ik, k in enumerate(K_S):
                    jobs.append(dict(k=k, ik=ik, hist=h, band=band, ang=ang))
    for i, j in enumerate(jobs):
        j['idx'] = i
        j['variant'] = 2 * (j['band'] == 'mov') + (j['ang'] == 'FREE')
    return jobs


def run_job(j, tabs):
    t0 = time.time()
    lines = []
    B.S_SCAN = dict(S_SCAN_NR)
    B.fast_eval, B.exact_eval = S.wrapped_fast_eval, S.wrapped_exact_eval
    B._diverse_top = S._top_nocap
    S._MODE['rule'] = 'pf'
    try:
        L.set_k(j['k'], j['band'], tail='mov', cap='window')
        snap = L.overrides_snapshot()
        card = B.Card('T0-P(real)', 'R', history=j['hist'], free_osc=(j['ang'] == 'FREE'))
        res = B.run_card(card, tabs, 0, j['variant'], j['ik'], SIZES, log=lines.append)
        summary = R.summarise('GL-NR job %d' % j['idx'], res, log=lines.append)
        extra = S.strict_extra(res, card.T_c)
        lab, dg = B.label_of(res)
        out = dict(job=j, overrides=snap, res=res, summary=summary, extra=extra, label=lab, diagnostics=dg,
                   lines=lines, seconds=time.time() - t0, prefix_sha256=H, failed=False)
    except Exception:
        out = dict(job=j, failed=True, error=traceback.format_exc(), lines=lines, seconds=time.time() - t0,
                   prefix_sha256=H)
    finally:
        L.restore_k()
        S._restore()
        B.S_SCAN = dict(L._ORIG['S_SCAN'])
    return out


def main():
    print('GL-NR search worker %d/%d run %d, start %s, prefix %s' % (worker, nw, run, L.utc(), H))
    tabs = L.tables()
    R._init(tabs)
    for j in job_list():
        if j['idx'] % nw != worker:
            continue
        p = OUT / ('job_%02d.json' % j['idx'])
        if p.exists():
            print('job %d exists, skipped' % j['idx'])
            continue
        print('job %(idx)d: k %(k).2f %(hist)s band %(band)s angles %(ang)s ...' % j, flush=True)
        out = run_job(j, tabs)
        p.write_text(json.dumps(L.jsonable(out)), encoding='utf-8')
        if out['failed']:
            print('  JOB FAILED: %s' % out['error'].strip().splitlines()[-1])
        else:
            ex = out['extra']
            print('  %.0f s ; label %s ; exact %d accepted %d passing %d strict %d ; rule-rejected %d ; %s' % (
                out['seconds'], out['label'], ex['n_exact'], ex['n_accepted'], ex['n_passing'], ex['n_strict'],
                ex['n_rule_rejected'], L.utc()), flush=True)
    print('worker %d done %s' % (worker, L.utc()))


if __name__ == '__main__':
    main()
