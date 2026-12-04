"""Test PT-A2: the runs (protocol ../PROTOCOL_PTA2.txt, frozen). Usage (engine's interpreter, thread pins set):
  python -u pta2_run.py > pta2_run_run1_output.txt
Appends one record per job to pta2_jobs.jsonl (resume: finished jobs are skipped)."""
import sys, json, math, time, hashlib, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pta2_models as A                    # imports ty_common first (vendored numpy, scipy)
import numpy as np
T = A.T

CLASSES = [((1, 1, 1), -1.0), ((1, 1, -1), -1.0), ((1, 1, 1), 1.0), ((1, 1, -1), 1.0)]
HOP_SEED = 20261117
FOUT = HERE / 'pta2_jobs.jsonl'


def cname(ci):
    sg, sII = CLASSES[ci]
    return '(' + ''.join('+' if s > 0 else '-' for s in sg) + f',{sII:+.0f})'


def mk(ci, scales='programme'):
    sg, sII = CLASSES[ci]
    return A.SignModel(premise='HA', form='V2', signs=sg, sII=sII, scales=scales)


def logit(u):
    u = min(max(u, 1e-12), 1 - 1e-12)
    return math.log(u / (1 - u))


def to_free(mprog, x):
    mm = mprog.matrices(np.asarray(x)[None, :])
    cI, cII = float(mm['cI'][0]), abs(float(mm['cII'][0]))
    y = np.array(x, float)
    lo, hi = math.log(T.CI_FREE[0]), math.log(T.CI_FREE[1])
    y[19] = logit((math.log(cI) - lo) / (hi - lo))
    lo, hi = math.log(T.CII_FREE[0]), math.log(T.CII_FREE[1])
    y[20] = logit((math.log(cII) - lo) / (hi - lo))
    return y


def hop(pool, model, data, x0, rounds=6, k=10, p=20, scales=(0.02, 0.05, 0.2, 0.5, 1.0)):
    rng = np.random.default_rng(HOP_SEED)
    keep = [r for r in A.fit_many(pool, model, data, [np.asarray(x0, float)], None, 3000)]
    hist = [float(keep[0]['chi2'])]
    for rnd in range(rounds):
        x0s = [T.perturb(model, r['x'], rng, scales[j % len(scales)]) for r in keep[:k] for j in range(p)]
        s2 = [r for r in A.fit_many(pool, model, data, x0s, None, 600) if T.admissible(r)]
        keep = T.distinct_best(keep + s2, k, key='chi2')
        hist.append(float(keep[0]['chi2']))
    pol = A.fit_many(pool, model, data, [r['x'] for r in keep[:5]], None, 3000)
    keep = T.distinct_best(keep + [r for r in pol if T.admissible(r)], k, key='chi2')
    return keep, hist


def row(model, x, data):
    sm = T.summary(model, x, data)
    mm = model.matrices(np.asarray(x)[None, :])
    return dict(chi2=sm['chi2'], max_pull=sm['max_pull'], viol=sm['viol'], label=T.fit_label(sm['chi2'], sm['max_pull']),
                theta_tree=float(mm['theta_tree'][0]), m_lightest_eV=sm['m_lightest_low_eV'],
                delta_pmns_deg=sm['delta_pmns_deg'], mbb_eV=sm['mbb_low_eV'], heavy_masses_GeV=sm['heavy_masses_GeV'],
                typeII_share=sm['typeII_share'], v126=sm['v126'], vt=sm['vt'], vwindow=sm['vwindow'],
                cI=sm['cI'], cII=sm['cII'], pulls=sm['pulls'], x=sm['x'])


def load():
    recs = []
    if FOUT.exists():
        recs = [json.loads(l) for l in open(FOUT, encoding='utf-8')]
    return recs


def put(rec):
    with open(FOUT, 'a', encoding='utf-8') as fh:
        fh.write(json.dumps(T._jsonable(rec)) + '\n')


def main():
    proto = (HERE.parent / 'PROTOCOL_PTA2.txt').read_bytes()
    mark = b'----- marker: everything above this line is frozen -----'
    ph = hashlib.sha256(proto[:proto.index(mark)]).hexdigest()
    print('PT-A2 protocol prefix sha256', ph, flush=True)
    rt = T.runtime_check()
    print('runtime pins pass:', rt['pass'], '| python', rt['python']['version'], '| numpy', rt['numpy']['version'],
          '| scipy', rt['scipy']['version'], flush=True)
    if not rt['pass']:
        raise SystemExit('runtime pins fail')
    h, _ = T.prefix_hash()
    print('Test Y frozen prefix check:', h == T.EXPECTED_SHA, flush=True)
    T.fit_many = A.fit_many
    pool = T.make_pool(T.N_WORKERS)
    data = {o: T.data_at(T.MR, o, 'SK', None, True) for o in ('NO', 'IO')}
    d61 = dict(data['NO'])
    d61['vals'], d61['sig'] = data['NO']['vals'].copy(), data['NO']['sig'].copy()
    k12 = T.OBS_NAMES.index('s12sq')
    d61['vals'][k12], d61['sig'][k12] = 0.3088, 0.0067
    t00 = time.time()
    key = lambda q: (q['stage'], q['cls'], q['ordering'], q['tag'])
    done = {key(q) for q in load()}

    # ---- stage 1
    jobs = [(ci, 'NO', 9601 + j + 10 * ci) for ci in range(4) for j in range(4)] + \
           [(ci, 'IO', 9701 + j + 10 * ci) for ci in range(4) for j in range(2)]
    for ci, ordr, seed in jobs:
        if (1, ci, ordr, str(seed)) in done:
            continue
        model = mk(ci)
        t0 = time.time()
        res = T.global_search(pool, model, data[ordr], T.BUDGET_PRIMARY, seed, log=False)
        ba = res['best_admissible']
        rec = dict(stage=1, cls=ci, cname=cname(ci), ordering=ordr, tag=str(seed), protocol_sha256=ph,
                   elapsed_s=res['elapsed_s'], s2_capped=res['s2_capped'], n_failed=res['n_failed'])
        if ba is None:
            rec.update(label='POOR', chi2=None)
        else:
            rec.update(row(model, ba['x'], data[ordr]))
        put(rec)
        print(f"stage 1 {cname(ci)} {ordr} seed {seed}: {rec['label']} chi2 "
              f"{rec['chi2'] if rec['chi2'] is None else round(rec['chi2'], 4)} capped {res['s2_capped']} "
              f"({time.time() - t0:.0f} s)", flush=True)

    # ---- stage 2
    s1 = [q for q in load() if q['stage'] == 1 and q['chi2'] is not None]
    for ci in range(4):
        for ordr, nsrc in (('NO', 2), ('IO', 1)):
            src = sorted([q for q in s1 if q['cls'] == ci and q['ordering'] == ordr], key=lambda q: q['chi2'])[:nsrc]
            for q in src:
                tag = 'hop-from-' + q['tag']
                if (2, ci, ordr, tag) in done:
                    continue
                model = mk(ci)
                t0 = time.time()
                keep, hist = hop(pool, model, data[ordr], q['x'])
                rec = dict(stage=2, cls=ci, cname=cname(ci), ordering=ordr, tag=tag, protocol_sha256=ph, history=hist,
                           others=[dict(chi2=float(r['chi2']), x=np.asarray(r['x']).tolist()) for r in keep[1:6]])
                rec.update(row(model, keep[0]['x'], data[ordr]))
                put(rec)
                print(f"stage 2 {cname(ci)} {ordr} {tag}: {rec['label']} chi2 {rec['chi2']:.4f} max pull "
                      f"{rec['max_pull']:.2f}; history {[round(v, 3) for v in hist]} ({time.time() - t0:.0f} s)",
                      flush=True)

    # ---- stage 3
    s2 = [q for q in load() if q['stage'] == 2 and q['ordering'] == 'NO']
    for ci in range(4):
        cand = sorted([q for q in s2 if q['cls'] == ci], key=lambda q: q['chi2'])
        if not cand or cand[0]['label'] == 'POOR':
            continue
        b = cand[0]
        for tag, scales, dat in (('free-scales', 'free', data['NO']), ('theta12-6.1', 'programme', d61)):
            if (3, ci, 'NO', tag) in done:
                continue
            model = mk(ci, scales)
            x0 = to_free(mk(ci), b['x']) if scales == 'free' else np.asarray(b['x'], float)
            t0 = time.time()
            keep, hist = hop(pool, model, dat, x0)
            rec = dict(stage=3, cls=ci, cname=cname(ci), ordering='NO', tag=tag, protocol_sha256=ph, history=hist)
            rec.update(row(model, keep[0]['x'], dat))
            put(rec)
            print(f"stage 3 {cname(ci)} NO {tag}: {rec['label']} chi2 {rec['chi2']:.4f} max pull {rec['max_pull']:.2f}; "
                  f"history {[round(v, 3) for v in hist]} ({time.time() - t0:.0f} s)", flush=True)
    pool.shutdown()
    print(f'done in {time.time() - t00:.0f} s', flush=True)


if __name__ == '__main__':
    main()
