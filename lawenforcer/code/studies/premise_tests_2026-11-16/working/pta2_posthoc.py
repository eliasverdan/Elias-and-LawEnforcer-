"""Test PT-A2, POST HOC (not in the frozen protocol; written after the frozen run ended PT-A2 FAILS without finding
the referee's chi2 5.93 point, which exists: it was evaluated before the freeze). Direct tests of that point, class
(++-,-1), normal ordering:
 P1  basin hopping from it: record windows / NuFIT 6.0; scale windows released; theta_12 at 0.3088 +- 0.0067.
 P2  basin width: 100 restarts at each perturbation scale 0.05, 0.2, 0.5, 1.0; how many return to it.
 P3  hit rate of the global search: the referee's seed 9301 and six new seeds 9801-9806 at BUDGET_VARIANT, each
     followed by a hop from its best point.
Usage: python -u pta2_posthoc.py > pta2_posthoc_output.txt ; records appended to pta2_posthoc.jsonl"""
import sys, json, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pta2_run as R
import numpy as np
A = R.A
T = A.T
FOUT = HERE / 'pta2_posthoc.jsonl'
CI = 1


def put(rec):
    with open(FOUT, 'a', encoding='utf-8') as fh:
        fh.write(json.dumps(T._jsonable(rec)) + '\n')


def main():
    T.fit_many = A.fit_many
    pool = T.make_pool(T.N_WORKERS)
    d60 = T.data_at(T.MR, 'NO', 'SK', None, True)
    d61 = dict(d60); d61['vals'], d61['sig'] = d60['vals'].copy(), d60['sig'].copy()
    k12 = T.OBS_NAMES.index('s12sq'); d61['vals'][k12], d61['sig'][k12] = 0.3088, 0.0067
    xr = np.asarray([json.loads(l) for l in open(HERE / 'referee' / 'ref8_polish_jobs.jsonl')][0]['x'], float)
    mp, mf = R.mk(CI), R.mk(CI, 'free')
    best = {}
    for tag, model, dat, x0 in (('P1 record windows, NuFIT 6.0', mp, d60, xr),
                                ('P1 free scales, NuFIT 6.0', mf, d60, R.to_free(mp, xr)),
                                ('P1 record windows, theta12 6.1', mp, d61, xr),
                                ('P1 free scales, theta12 6.1', mf, d61, R.to_free(mp, xr))):
        t0 = time.time()
        keep, hist = R.hop(pool, model, dat, x0)
        rec = dict(tag=tag, history=hist); rec.update(R.row(model, keep[0]['x'], dat)); put(rec)
        best[tag] = rec
        pl = sorted(rec['pulls'].items(), key=lambda kv: -abs(kv[1]))[:5]
        print(f"{tag}: {rec['label']} chi2 {rec['chi2']:.4f} max pull {rec['max_pull']:.2f}; delta "
              f"{rec['delta_pmns_deg']:.1f}; m_light {rec['m_lightest_eV']:.3e}; pulls {[(k, round(v, 2)) for k, v in pl]}; "
              f"history {[round(v, 3) for v in hist]} ({time.time() - t0:.0f} s)", flush=True)
    xb = np.asarray(best['P1 record windows, NuFIT 6.0']['x'])
    cb = best['P1 record windows, NuFIT 6.0']['chi2']
    rng = np.random.default_rng(20261118)
    for sc in (0.05, 0.2, 0.5, 1.0):
        x0s = [T.perturb(mp, xb, rng, sc) for _ in range(100)]
        res = [r for r in A.fit_many(pool, mp, d60, x0s, None, 1500) if T.admissible(r)]
        c = np.array([r['chi2'] for r in res])
        back = int((c < cb + 0.5).sum()); lower = int((c < cb - 0.01).sum())
        put(dict(tag=f'P2 scale {sc}', n=len(res), back=back, lower=lower, chi2=sorted(c.tolist())[:20]))
        print(f"P2 perturbation scale {sc}: {len(res)} admissible of 100; back within 0.5 of {cb:.3f}: {back}; "
              f"lower: {lower}; quartiles {np.percentile(c, [25, 50, 75]).round(1).tolist() if len(c) else None}", flush=True)
    for seed in (9301, 9801, 9802, 9803, 9804, 9805, 9806):
        t0 = time.time()
        res = T.global_search(pool, mp, d60, T.BUDGET_VARIANT, seed, log=False)
        ba = res['best_admissible']
        if ba is None:
            print(f'P3 seed {seed}: no admissible fit', flush=True); continue
        keep, hist = R.hop(pool, mp, d60, ba['x'])
        rec = dict(tag=f'P3 seed {seed}', global_chi2=float(ba['chi2']), history=hist)
        rec.update(R.row(mp, keep[0]['x'], d60)); put(rec)
        print(f"P3 seed {seed}: global {ba['chi2']:.3f} -> after hop {rec['chi2']:.4f} ({rec['label']}); delta "
              f"{rec['delta_pmns_deg']:.1f}; m_light {rec['m_lightest_eV']:.3e} ({time.time() - t0:.0f} s)", flush=True)
    pool.shutdown()


if __name__ == '__main__':
    main()
