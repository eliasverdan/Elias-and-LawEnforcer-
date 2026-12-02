"""glnt_thermal.py -- Test GL-NT cross-check (not a verdict; asserts the frozen prefix hash): the K0 fits under the record's
thermal histories H1 and H2 with X1 + X2 (the frame of the K0 job: band 'x2', Lambda_beta 'lb', tail 'mov', window cap).
Per K0 job with fits: up to NTH fits (largest F first) evaluated by the record's exact_from_mhat in H1 (T_g band,
thermal start) and H2 (T_RH = 1e12 GeV, zero start); strict = the record's rule (R_lo >= R_thr, R_core_lo >= R_thr/2,
not DL2, HIERARCHICAL, Delta <= 10).
Usage: py -3.11 -B glnt_thermal.py WORKER NWORKERS RUN K0RUN.  Output: thermal_out/thermal_job_XX_run<R>.json and
glnt_thermal_w<W>_run<R>_output.txt.
"""
import sys
import json
import time
import traceback

sys.dont_write_bytecode = True
import glnt_lib as L                                    # noqa: E402

B, np = L.B, L.np
worker, nworkers, run, k0run = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
HASH = L.assert_frozen()
OUT = L.GLNT / 'thermal_out'
OUT.mkdir(exist_ok=True)
sys.stdout = L.Tee(L.out_path('glnt_thermal_w%d_run%d_output.txt' % (worker, run)))
NTH = 12
FIELDS = ('R_lo', 'R_hi', 'R_core_lo', 'R_core_hi', 'DL2_max', 'hierarchical', 'Delta', 'tail', 'staged', 'M')


def strict(o):
    return bool(o.get('accepted') and o['R_lo'] >= B.R_THR and o['R_core_lo'] >= B.R_THR / 2 and not o['DL2']
                and o['hierarchical'] and o['Delta'] <= B.TUNE)


print('GL-NT thermal cross-check worker %d/%d run %d (K0 run %d) start %s ; prefix %s' % (worker, nworkers, run, k0run,
                                                                                         L.utc(), HASH))
recs = [json.loads(p.read_text(encoding='utf-8')) for p in sorted((L.GLNT / 'k0_out').glob('k0_job_*_run%d.json'
                                                                                             % k0run))]
todo = [r for r in recs if not r.get('failed') and r.get('n_fits', 0) > 0]
print('K0 jobs with fits: %s' % [r['job']['idx'] for r in todo])
for r in todo:
    job = r['job']
    if job['idx'] % nworkers != worker:
        continue
    p = OUT / ('thermal_job_%02d_run%d.json' % (job['idx'], run))
    if p.exists():
        continue
    t0 = time.time()
    rows = []
    L.set_frame(job['k'], band='x2', lam='lb', tail='mov', cap='window')
    try:
        card = B.Card('T0-P(real)', 'R', history='H2', free_osc=(job['ang'] == 'FREE'))
        cmap = {c[0]: c for c in card.classes}
        fits = sorted([e for e in r['exact'] if e.get('fit')], key=lambda e: -e['F'])[:NTH]
        for e in fits:
            cls = cmap[int(e['cls'])]
            pt = card.point(np.atleast_2d(np.asarray(e['u'], float)), cls)
            spec = card.spec(pt, 0, cls)
            row = dict(u=e['u'], cls=int(e['cls']), F=e['F'], M=e.get('M'))
            for h in ('H1', 'H2'):
                try:
                    o = B.exact_from_mhat(pt['mh'][0], pt['V'][0], card.D, spec, cls[2], h, True)
                    row[h] = {k: o.get(k) for k in FIELDS}
                    row[h]['strict'] = strict(o)
                except Exception:
                    row[h] = dict(error=traceback.format_exc().strip().splitlines()[-1], strict=False)
            rows.append(row)
            print('  job %d k %.4f %s cls %d F %.3f M_3 %.4e: H1 R_lo %s R_hi %s strict %s | H2 R_lo %s R_hi %s strict %s'
                  % (job['idx'], job['k'], job['ang'], row['cls'], row['F'], (row['M'] or [0, 0, 0])[2],
                     row['H1'].get('R_lo'), row['H1'].get('R_hi'), row['H1']['strict'], row['H2'].get('R_lo'),
                     row['H2'].get('R_hi'), row['H2']['strict']), flush=True)
    finally:
        L.restore()
    out = dict(job=job, rows=rows, seconds=time.time() - t0, frozen_prefix_sha256=HASH)
    p.write_text(json.dumps(L.jsonable(out)), encoding='utf-8')
print('worker %d done %s ; restored %s' % (worker, L.utc(), L.is_restored()))
