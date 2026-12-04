"""Referee 3: fresh stage-A replicate (new seeds 40001/40002), 1000 informed + 1000 log-uniform starts per signature,
same generator and fit settings as pta3_run.py. Stores every end point with its start type. POST HOC, referee."""
import r3_common as C
import numpy as np, json, time
P, R, A, T = C.P, C.R, C.A, C.T
def main():
    data, dch = C.datas()
    pool = T.make_pool(8)
    out = open(C.HERE / 'r3_c_fresh.jsonl', 'w', encoding='utf-8')
    for sig in (1, 0):
        st = P.starts_A(sig, 40001 + sig, data['NO']['vals'])
        idx = list(range(1000)) + list(range(4000, 5000))
        t0 = time.time()
        res = A.fit_many(pool, R.mk(sig), dch, [st[i] for i in idx], None, 600, chunk=16)
        for i, r in zip(idx, res):
            out.write(json.dumps(dict(sig=sig, i=i, informed=i < 4000, chi2c=float(r['chi2']), adm=bool(T.admissible(r)),
                                      x=np.asarray(r['x']).tolist(), x0=np.asarray(st[i]).tolist())) + '\n')
        out.flush()
        print('sig', sig, 'done', time.time() - t0, flush=True)
    pool.shutdown()
if __name__ == '__main__':
    main()
