"""glnt_k0.py -- Test GL-NT gate K0 (DECISIVE; asserts the frozen prefix hash): under X1 + X2, do fits exist inside the
window?  A fit (protocol s.4.2): the record's card T0-P(real) (normal ordering) accepts the point with the window's cap
M_3 <= m3max(k), vt > 0, Delta <= 10, and it is P_F-consistent (sign and size) with Lambda_beta in [Lambda_b,min(k),
Lambda_b,max(k)] (X1) and M_Delta in [FLOOR M_WR, 3 M_WR] (X2); exact = mpmath reconstruction and S.pf_record.

Jobs: k in K0_GRID x angle setting (BF: delta 212 deg, s23^2 0.47; FREE: Test BAU's V3 chart, delta in [124, 364] deg,
s23^2 in [0.435, 0.585]); 12 jobs; job index = 2 i_k + i_angle.  Search: glnt_search.k0_search with the default sizes
(Sobol 2^15, FREE 2^16; NPOL 16; NEX 4; NOVER 8; NFEAS 4; maxiter 600), seeds A = 20261109100000, B = 20261109600000.
Usage: py -3.11 -B glnt_k0.py WORKER NWORKERS RUN.  Output: k0_out/k0_job_XX_run<R>.json, glnt_k0_w<W>_run<R>_output.txt.
"""
import sys
import json
import traceback

sys.dont_write_bytecode = True
import glnt_lib as L                                    # noqa: E402
import glnt_search as GS                                # noqa: E402

B, np = L.B, L.np
worker, nworkers, run = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
HASH = L.assert_frozen()
OUT = L.GLNT / 'k0_out'
OUT.mkdir(exist_ok=True)
sys.stdout = L.Tee(L.out_path('glnt_k0_w%d_run%d_output.txt' % (worker, run)))
K0_GRID = (1.1312, 1.14, 1.25, 1.40, 1.55, 1.70)
ANGLES = ('BF', 'FREE')
JOBS = [dict(idx=2 * i + a, k=k, ang=ang) for i, k in enumerate(K0_GRID) for a, ang in enumerate(ANGLES)]
SEEDS = dict(A=20261109100000, B=20261109600000)


def run_job(job):
    L.set_frame(job['k'], band='x2', lam='lb', tail='mov', cap='window')
    frame = dict(L.FRAME)
    try:
        card = B.Card('T0-P(real)', 'R', history='H2', free_osc=(job['ang'] == 'FREE'))
        res = GS.k0_search(card, job['idx'], SEEDS, log=lambda s: print(s, flush=True),
                           tag='job %d k %.4f %s' % (job['idx'], job['k'], job['ang']))
    finally:
        L.restore()
    res.update(job=job, frame=frame, frozen_prefix_sha256=HASH, failed=False)
    return res


print('GL-NT K0 worker %d/%d run %d start %s ; prefix %s' % (worker, nworkers, run, L.utc(), HASH))
print('environment: %s' % json.dumps(L.environment(), default=str))
for job in JOBS:
    if job['idx'] % nworkers != worker:
        continue
    p = OUT / ('k0_job_%02d_run%d.json' % (job['idx'], run))
    if p.exists():
        print('job %d exists, skipped' % job['idx'])
        continue
    print('job %(idx)d: k %(k).4f angles %(ang)s ...' % job, flush=True)
    try:
        o = run_job(job)
    except Exception:
        L.restore()
        o = dict(job=job, failed=True, error=traceback.format_exc(), frozen_prefix_sha256=HASH)
    p.write_text(json.dumps(L.jsonable(o)), encoding='utf-8')
    if o.get('failed'):
        print('  FAILED: %s' % o['error'].strip().splitlines()[-1], flush=True)
        continue
    b = o['best'] or {}
    print('  done %.0f s: exact %d, fits %d, F_exact max %.4f ; best: cls %s M_3 %s M_3/m3max %s vt %s f_hi %s f_lo %s '
          'f_cap %s ; diagnostics %s ; %s'
          % (o['seconds'], o['n_exact'], o['n_fits'], o['F_exact_max'], b.get('cls'),
             b.get('M', [None] * 3)[2] if b.get('M') else None, b.get('M3_over_m3max'), b.get('vt'), b.get('f_hi'),
             b.get('f_lo'), b.get('f_cap'), o['diagnostics'], L.utc()), flush=True)
print('worker %d done %s ; restored %s' % (worker, L.utc(), L.is_restored()))
