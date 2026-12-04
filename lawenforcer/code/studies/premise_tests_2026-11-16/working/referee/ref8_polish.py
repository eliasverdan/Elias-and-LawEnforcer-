"""Referee: basin hopping around known minima, (i) deeper in the engine's 'programme' scale windows, (ii) with the
windows released (scales='free'; the stored point is converted to the free coordinates first)."""
import sys, json, math, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_models as R
import numpy as np
T = R.T
P = R.P


def logit(u):
    u = min(max(u, 1e-12), 1 - 1e-12)
    return math.log(u / (1 - u))


def to_free(model_prog, x):
    """coordinates 19, 20 of the free-scale model that reproduce the programme-scale point"""
    mm = model_prog.matrices(np.asarray(x)[None, :])
    cI, cII = float(mm['cI'][0]), abs(float(mm['cII'][0]))
    y = np.array(x, float)
    lo, hi = math.log(T.CI_FREE[0]), math.log(T.CI_FREE[1])
    y[19] = logit((math.log(cI) - lo) / (hi - lo))
    lo, hi = math.log(T.CII_FREE[0]), math.log(T.CII_FREE[1])
    y[20] = logit((math.log(cII) - lo) / (hi - lo))
    return y


def hop(pool, model, data, x0, seed, rounds=6, k=10, p=20, scales=(0.02, 0.05, 0.2, 0.5, 1.0)):
    rng = np.random.default_rng(seed)
    best = R.fit_many(pool, model, data, [x0], None, 3000)
    keep = list(best)
    hist = [keep[0]['chi2']]
    for rnd in range(rounds):
        x0s = [T.perturb(model, r['x'], rng, scales[j % len(scales)]) for r in keep[:k] for j in range(p)]
        s2 = [r for r in R.fit_many(pool, model, data, x0s, None, 600) if T.admissible(r)]
        keep = T.distinct_best(keep + s2, k, key='chi2')
        hist.append(keep[0]['chi2'])
        print(f'      round {rnd + 1}: best chi2 {keep[0]["chi2"]:.6g} (max pull {keep[0]["max_pull"]:.3f})', flush=True)
    pol = R.fit_many(pool, model, data, [r['x'] for r in keep[:5]], None, 3000)
    keep = T.distinct_best(keep + [r for r in pol if T.admissible(r)], k, key='chi2')
    return keep, hist


def main():
    T.fit_many = R.fit_many
    pool = T.make_pool(T.N_WORKERS)
    data = {o: T.data_at(T.MR, o, 'SK', None, True) for o in ('NO', 'IO')}
    ref2 = [json.loads(l) for l in open(HERE / 'ref2_signs_jobs.jsonl')]
    x22 = next(q for q in ref2 if q['signs'] == [1, 1, -1] and q['ordering'] == 'NO' and q['seed'] == 9301)['x']
    x49 = next(q for q in ref2 if q['signs'] == [1, 1, 1] and q['ordering'] == 'NO' and q['seed'] == 9301)['x']
    xmb = json.loads(open(HERE.parent / 'pt_jobs.jsonl', encoding='utf-8').readline())['top'][0]['x']
    CASES = [('A  HA-NO (+,+,-) programme, from chi2 22.06', 'HA', (1, 1, -1), 'programme', x22),
             ('B  HA-NO (+,+,-) free scales, from chi2 22.06', 'HA', (1, 1, -1), 'free', x22),
             ('C  HA-NO (+,+,+) free scales, from chi2 49.46', 'HA', (1, 1, 1), 'free', x49),
             ('D  Mb-NO free scales, from chi2 70.14', 'Mb', (1, 1, 1), 'free', xmb)]
    only = sys.argv[1:]
    for name, prem, sg, sc, x in CASES:
        if only and name[0] not in only:
            continue
        mprog = R.SignModel(premise=prem, form='V2', signs=sg)
        model = R.SignModel(premise=prem, form='V2', signs=sg, scales=sc)
        x0 = to_free(mprog, x) if sc == 'free' else np.asarray(x, float)
        r0 = T.residuals_batch(model, x0[None, :], data['NO'])[0]
        print(f'case {name}: chi2 at the converted start {float(np.sum(r0[:T.NOBS] ** 2)):.6g}', flush=True)
        t0 = time.time()
        keep, hist = hop(pool, model, data['NO'], x0, 20261116)
        b = keep[0]
        sm = T.summary(model, b['x'], data['NO'])
        big = sorted(sm['pulls'].items(), key=lambda kv: -abs(kv[1]))[:4]
        print(f"  -> {T.fit_label(b['chi2'], b['max_pull'])}: chi2 {b['chi2']:.6g}, max pull {b['max_pull']:.3f}, pulls "
              f"{[(k, round(v, 2)) for k, v in big]}; history {[round(h, 3) for h in hist]}; cI {sm['cI']:.3g}, cII {sm['cII']:.3g}, "
              f"v126 {sm['v126']:.3g}, vt {sm['vt']:.3g}, delta {sm['delta_pmns_deg']:.0f}, m_light {sm['m_lightest_low_eV']:.2e}; "
              f"{time.time() - t0:.0f} s", flush=True)
        with open(HERE / 'ref8_polish_jobs.jsonl', 'a', encoding='utf-8') as fh:
            fh.write(json.dumps(T._jsonable(dict(case=name, premise=prem, signs=sg, scales=sc, chi2=b['chi2'],
                     max_pull=b['max_pull'], pulls=sm['pulls'], x=sm['x'], history=hist))) + '\n')
    pool.shutdown()


if __name__ == '__main__':
    main()
