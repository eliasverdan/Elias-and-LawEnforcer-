"""glnt_h3.py -- Test GL-NT, history H3 (DECISIVE; asserts the frozen prefix hash).  Runs only for the (k, angle setting)
jobs where gate K0 found exact fits (k0_out/k0_job_XX_run<K0RUN>.json).

Per such job (protocol s.4.4), at the job's frame (band 'x2', Lambda_beta 'lb', tail 'mov', window cap):
glnt_search.h3_search with H3_SIZES (Sobol 2^14, FREE 2^15; NPOL 8; NFIT 4; NSEARCH 8; NALL 12; maxiter 400), seeds
A = 20261109200000, B = 20261109700000, every vt > 0 class; exact H3 (glnt_engine.h3_point: every producer, every T_RH of
the z grid Z_EXACT that meets T_RH <= T_g and T_RH >= T_RH_MIN) at the candidates.
Usage: py -3.11 -B glnt_h3.py WORKER NWORKERS RUN K0RUN.  Output: h3_out/h3_job_XX_run<R>.json, glnt_h3_w<W>_run<R>_output.txt.
"""
import sys
import json
import pickle
import traceback

sys.dont_write_bytecode = True
import glnt_lib as L                                    # noqa: E402
import glnt_search as GS                                # noqa: E402

B, np = L.B, L.np
worker, nworkers, run, k0run = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
HASH = L.assert_frozen()
OUT = L.GLNT / 'h3_out'
OUT.mkdir(exist_ok=True)
sys.stdout = L.Tee(L.out_path('glnt_h3_w%d_run%d_output.txt' % (worker, run)))
with open(L.GLNR_DIR / 'kappa_tables.pkl', 'rb') as f:
    TABS = pickle.load(f)
SEEDS = dict(A=20261109200000, B=20261109700000)


def run_job(k0rec):
    job = k0rec['job']
    L.set_frame(job['k'], band='x2', lam='lb', tail='mov', cap='window')
    frame = dict(L.FRAME)
    try:
        card = B.Card('T0-P(real)', 'R', history='H2', free_osc=(job['ang'] == 'FREE'))
        fits = [e for e in k0rec['exact'] if e.get('fit')]
        res = GS.h3_search(card, job['idx'], fits, SEEDS, TABS, log=lambda s: print(s, flush=True),
                           tag='job %d k %.4f %s' % (job['idx'], job['k'], job['ang']))
    finally:
        L.restore()
    res.update(job=job, frame=frame, frozen_prefix_sha256=HASH, failed=False)
    return res


print('GL-NT H3 worker %d/%d run %d (K0 run %d) start %s ; prefix %s' % (worker, nworkers, run, k0run, L.utc(), HASH))
recs = [json.loads(p.read_text(encoding='utf-8')) for p in sorted((L.GLNT / 'k0_out').glob('k0_job_*_run%d.json'
                                                                                             % k0run))]
todo = [r for r in recs if not r.get('failed') and r.get('n_fits', 0) > 0]
print('K0 jobs read: %d ; with fits: %s' % (len(recs), [r['job']['idx'] for r in todo]), flush=True)
for r in todo:
    idx = r['job']['idx']
    if idx % nworkers != worker:
        continue
    p = OUT / ('h3_job_%02d_run%d.json' % (idx, run))
    if p.exists():
        print('job %d exists, skipped' % idx)
        continue
    print('job %d: k %.4f %s, K0 fits %d ... %s' % (idx, r['job']['k'], r['job']['ang'], r['n_fits'], L.utc()),
          flush=True)
    try:
        o = run_job(r)
    except Exception:
        L.restore()
        o = dict(job=r['job'], failed=True, error=traceback.format_exc(), frozen_prefix_sha256=HASH)
    p.write_text(json.dumps(L.jsonable(o)), encoding='utf-8')
    print('  job %d %s (%s)' % (idx, ('FAILED: ' + o['error'].strip().splitlines()[-1]) if o.get('failed') else
                                'done in %.0f s' % o['seconds'], L.utc()), flush=True)
print('worker %d done %s ; restored %s' % (worker, L.utc(), L.is_restored()))
