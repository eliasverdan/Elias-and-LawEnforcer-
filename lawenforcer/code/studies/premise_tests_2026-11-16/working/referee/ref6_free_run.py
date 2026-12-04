"""Referee: PT-A and PT-M with the engine's scale windows released (scales='free': c_I and |c_II| free)."""
import sys, json, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ref_models as R
import numpy as np
T = R.T
JOBS = [('HA', 'NO', 4711, (1, 1, -1), 'programme'), ('HA', 'NO', 4713, (1, 1, -1), 'programme'),
        ('HA', 'NO', 9301, (1, 1, -1), 'free'), ('HA', 'NO', 9302, (1, 1, -1), 'free'), ('HA', 'NO', 4711, (1, 1, -1), 'free'),
        ('HA', 'NO', 9301, (1, 1, 1), 'free'),
        ('HA', 'IO', 9401, (1, 1, 1), 'free'), ('HA', 'IO', 9401, (1, 1, -1), 'free'), ('Mb', 'NO', 8101, (1, 1, 1), 'free')]

def main():
    T.fit_many = R.fit_many
    pool = T.make_pool(T.N_WORKERS)
    data = {o: T.data_at(T.MR, o, 'SK', None, True) for o in ('NO', 'IO')}
    fout = HERE / 'ref6_free_jobs.jsonl'
    for prem, ordr, seed, sg, sc in JOBS:
        model = R.SignModel(premise=prem, form='V2', signs=sg, scales=sc)
        print(f'job {prem}-{ordr} seed {seed} signs {sg} scales {sc}', flush=True)
        res = T.global_search(pool, model, data[ordr], T.BUDGET_VARIANT, seed, log=True)
        ba = res['best_admissible']
        if ba is None:
            print('   no admissible fit', flush=True); continue
        sm = T.summary(model, ba['x'], data[ordr])
        big = sorted(sm['pulls'].items(), key=lambda kv: -abs(kv[1]))[:4]
        print(f"  -> {T.fit_label(ba['chi2'], ba['max_pull'])}: chi2 {ba['chi2']:.6g}, max pull {ba['max_pull']:.3f}; "
              f"largest pulls {[(k, round(v, 2)) for k, v in big]}; s2 history {[round(h, 3) for h in res['s2_history']]}; "
              f"capped {res['s2_capped']}", flush=True)
        with open(fout, 'a', encoding='utf-8') as fh:
            fh.write(json.dumps(T._jsonable(dict(premise=prem, ordering=ordr, seed=seed, signs=sg, scales=sc, chi2=ba['chi2'],
                     max_pull=ba['max_pull'], pulls=sm['pulls'], x=sm['x'], s2_history=res['s2_history'],
                     s2_capped=res['s2_capped'],
                     top=[dict(chi2=r['chi2'], max_pull=r['max_pull'], x=np.asarray(r['x']).tolist())
                          for r in res['top_admissible'][:20]]))) + '\n')
    pool.shutdown()

if __name__ == '__main__':
    main()
