"""Gildener-Weinberg end-to-end test, run 2 (GW_FROZEN.txt post-run note N2): the upper edges with G7's refinement
applied at the grid end.

Run 1's radial_gw skipped G7's refinement when the best grid point was the last one (referee M1). Only the entries whose
radial potential was already rising at the grid end can change: T1 1.095625 and 1.09625, T2 1.101875. This script
reruns them, and their first NO-GW neighbours as controls (T1 1.0975, T2 1.10375), with the fixed gw_common, merges the
results into run 1's stores (every other entry unchanged: its grid minimum was interior, or dV/drho < 0 at the grid end),
continues each bisection to the frozen tolerance, and recomputes the intervals and the label.

Usage: python gw_run2_edges.py   (writes gw_run2.json; stdout captured to gw_run2_output.txt)
"""
import os
import sys
import json
import time
import pathlib
from concurrent.futures import ProcessPoolExecutor, as_completed
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gw_deps  # noqa: E402,F401
import gw_common as GC  # noqa: E402

JS = HERE/'gw_run2.json'
T0 = time.time()


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


def key(k):
    return f'{k:.6f}'


def run_pool(fn, args, workers, threads, label):
    os.environ['OPENBLAS_NUM_THREADS'] = str(threads)
    os.environ['OMP_NUM_THREADS'] = str(threads)
    out = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(fn, *a) for a in args]
        for f in as_completed(futs):
            r = f.result()
            out.append(r)
            rg = r.get('radial') or {}
            ar = r.get('arena') or {}
            log(f"{label} k={r['kappa']:.6f}: {r['reason']} | rho* {rg.get('rho')} V {rg.get('V')} interior "
                f"{rg.get('interior')} dVdr {rg.get('dVdr')} | arena {ar.get('n_D5')}/{ar.get('n')} bad {ar.get('n_bad')}")
    return out


def intervals(store):
    ks = sorted(float(k) for k in store)
    out, i = [], 0
    while i < len(ks):
        if store[key(ks[i])]['D7']:
            j = i
            while j + 1 < len(ks) and store[key(ks[j + 1])]['D7']:
                j += 1
            out.append(dict(low=ks[i], high=ks[j], width=ks[j] - ks[i],
                            fails_below=(ks[i - 1] if i > 0 else None), fails_above=(ks[j + 1] if j + 1 < len(ks) else None),
                            reason_below=(store[key(ks[i - 1])]['reason'] if i > 0 else None),
                            reason_above=(store[key(ks[j + 1])]['reason'] if j + 1 < len(ks) else None)))
            i = j + 1
        else:
            i += 1
    return out


if __name__ == '__main__':
    log(f'gw_run2_edges: protocol sha256 {GC.SHA}')
    R1 = json.loads((HERE/'gw_run1.json').read_text(encoding='utf-8'))
    OUT = dict(protocol_sha256=GC.SHA, note='GW_FROZEN.txt N2', reruns={'T1': {}, 'T2': {}})
    plan = {'T1': ([1.095625, 1.09625, 1.0975], GC.task_T1, (False,), 3, 4, GC.T1_TOL),
            'T2': ([1.101875, 1.10375], GC.task_T2, (GC.H_STEP, 16, False), 2, 6, GC.T2_TOL)}
    merged = {}
    for tr, (ks, fn, extra, w, th, tol) in plan.items():
        res = run_pool(fn, [(k,) + extra for k in ks], w, th, f'{tr} rerun')
        store = dict(R1[tr])
        for r in res:
            OUT['reruns'][tr][key(r['kappa'])] = r
            store[key(r['kappa'])] = r
        for rnd in range(12):
            kk = sorted(float(k) for k in store)
            pend = [round((a + b)/2, 7) for a, b in zip(kk[:-1], kk[1:])
                    if store[key(a)]['D7'] != store[key(b)]['D7'] and b - a > tol + 1e-12]
            if not pend:
                break
            res = run_pool(fn, [(k,) + extra for k in pend], w, th, f'{tr} bisect {rnd + 1}')
            for r in res:
                OUT['reruns'][tr][key(r['kappa'])] = r
                store[key(r['kappa'])] = r
        merged[tr] = store
        OUT[f'{tr}_intervals'] = intervals(store)
        JS.write_text(json.dumps(GC.jsonable(OUT), indent=1), encoding='utf-8')
        log(f"{tr} intervals after N2: {OUT[f'{tr}_intervals']}")
    lab = {}
    for tr in ('T1', 'T2'):
        iv = OUT[f'{tr}_intervals']
        inside = [x for x in iv if x['low'] - 1e-12 <= GC.KAP_REF <= x['high'] + 1e-12]
        lab[tr] = dict(kref_inside=bool(inside and inside[0]['width'] >= 0.005),
                       margins=([GC.KAP_REF - inside[0]['low'], inside[0]['high'] - GC.KAP_REF] if inside else None))
    n_in = sum(lab[t]['kref_inside'] for t in lab)
    OUT['labels'] = lab
    OUT['verdict'] = 'INSIDE' if n_in == 2 else 'TREATMENT-DEPENDENT' if n_in == 1 else 'OUTSIDE'
    JS.write_text(json.dumps(GC.jsonable(OUT), indent=1), encoding='utf-8')
    log(f"VERDICT after N2 (frozen rule): {OUT['verdict']}; {lab}")
    log('done')
