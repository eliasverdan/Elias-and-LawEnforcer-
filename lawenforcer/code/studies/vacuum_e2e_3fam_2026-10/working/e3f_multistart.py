"""E3F multi-start D7 confirmation (E3F_FROZEN.txt F7; Q1k).

  python e3f_multistart.py <run_id> <workers> <bands_json> [<bands_json> ...] [--only=<texture>,...] [--tasks=<json>]

Collects the multi-start tasks written by e3f_bands.py (or a task list given with --tasks), runs D7 (54 starts:
e2e_run.STARTS + 20 Gaussian, seed 778) in worker processes with one BLAS thread each, and writes
e3f_multistart_run<id>.json incrementally. The H-block tensors are loaded from the scratchpad paths in each task.
"""
import os
for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '1'
import sys  # noqa: E402
import time  # noqa: E402
import json  # noqa: E402
import pathlib  # noqa: E402
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e3f_deps  # noqa: E402,F401  (numpy 2.5.3, scipy 1.18.1 from scripts/_deps; before numpy)


def work(task):
    import numpy as np
    import e3f_common as C
    LH = np.load(task['LH'])
    portal = np.load(task['portal'])
    pot = C.NLLPot(LH, task['u'], portal, task['g4'], task['gR'], task['yhat'], task['yhat0'], task['mu2'], task['mu02'])
    r = C.multistart_D7(pot, task['r_w'], task['yhat_max'], task['mu02'])
    rows = r.pop('rows', [])
    r['rows'] = [dict(start=x['start'], dV_rel=x['dV_rel'], nit=x['nit'], status=x['status'],
                      D5_orbit=x['cls']['D5_orbit'], wall=x['cls']['wall'], rank_one=x['cls']['rank_one'],
                      sigma=x['cls']['sigma_ratios'][:4], colour=x['cls']['colour_marg'], weak=x['cls']['weak_marg'],
                      sextet=x['cls']['sextet_frac']) for x in rows]
    if r.get('best_nonD5') is not None:
        b = r['best_nonD5']
        r['best_nonD5'] = dict(start=b['start'], dV_rel=b['dV_rel'], cls=b['cls'])
    r['task'] = {k: v for k, v in task.items() if k not in ('yhat', 'yhat0')}
    return r


def line(r):
    t = r['task']
    head = f"{t['texture']} {t['treatment']} {t['config']} k={t['kappa']:.5f} ({t['label']})"
    if not r.get('tuned'):
        return head + ': NOT TUNED'
    b = r['best_nonD5']
    bs = 'none' if b is None else (f"{b['start']} dV/|V| {b['dV_rel']:+.3e} rank1 {b['cls']['rank_one']} sigma "
                                   f"{b['cls']['sigma_ratios'][:4]} colour {b['cls']['colour_marg']} weak "
                                   f"{b['cls']['weak_marg']} sextet {b['cls']['sextet_frac']:.3f} wall {b['cls']['wall']}")
    return (f"{head}: D7 {r['D7']} vacuum {r['vacuum']} m0^2 {r['m0sq']:+.5e} V_D5 {r['V_D5']:+.5e} d2 {r['tune']['d2']:+.3e}; "
            f"{r['n_D5']}/{r['n']} on D5's orbit (spread {r['orbit_spread']:.1e}); bad {r['n_bad']} | best non-D5: {bs} "
            f"[{r['seconds']} s]")


if __name__ == '__main__':
    from concurrent.futures import ProcessPoolExecutor, as_completed
    import e3f_common as C
    T0 = time.time()
    RUN = sys.argv[1]
    NW = int(sys.argv[2])
    only = None
    tasks = []
    srcs = []
    for a in sys.argv[3:]:
        if a.startswith('--only='):
            only = set(a.split('=', 1)[1].split(','))
        elif a.startswith('--tasks='):
            tasks += json.loads(pathlib.Path(a.split('=', 1)[1]).read_text(encoding='utf-8'))
            srcs.append(a)
        else:
            d = json.loads((HERE / a).read_text(encoding='utf-8'))
            srcs.append(a)
            for nm, rec in d['textures'].items():
                tasks += rec.get('multistart_tasks', [])
    if only is not None:
        tasks = [t for t in tasks if t['texture'] in only]
    order = {'kref': 0, 'hi-0.003': 1, 'lo+0.003': 2, 'mid': 3}
    tasks.sort(key=lambda t: order.get(t['label'], 4))          # the deciding kappa_ref tasks first
    JS = HERE / f'e3f_multistart_run{RUN}.json'
    OUT = dict(protocol_sha256=C.protocol_sha(), sources=srcs, n_tasks=len(tasks), results=[])
    print(f'E3F multi-start run {RUN}: {len(tasks)} tasks, {NW} workers; protocol sha256 {OUT["protocol_sha256"]}',
          flush=True)
    with ProcessPoolExecutor(max_workers=NW) as ex:
        futs = {ex.submit(work, t): t for t in tasks}
        for f in as_completed(futs):
            try:
                r = f.result()
            except Exception as e:  # keep going; record the failure
                t = futs[f]
                r = dict(task=t, error=repr(e))
                print(f"{t['texture']} {t['treatment']} k={t['kappa']}: ERROR {e!r}", flush=True)
                OUT['results'].append(r)
                continue
            OUT['results'].append(r)
            print(line(r) + f'  [{round(time.time() - T0)} s]', flush=True)
            C.jdump(JS, OUT)
    C.jdump(JS, OUT)
    print(f'done [{round(time.time() - T0)} s]', flush=True)
