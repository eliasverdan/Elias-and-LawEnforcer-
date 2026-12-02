"""GL-SQ decisive run (protocol ../working/GLSQ_PROTOCOL.txt s.2). Usage: python glsq_run.py k m
Worker k of m takes jobs with index % m == k from the frozen priority-ordered job list and appends one summary line per
job to out/run_w<k>.jsonl (small records only). Restartable: jobs already in the file are skipped."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import glsq_lib as Q
HASH = Q.assert_frozen()
OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)
k, m = int(sys.argv[1]), int(sys.argv[2])
log = lambda *a: print(time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), *a, flush=True)

G5 = [0.3 * 10 ** e for e in (-0.5, -0.25, 0.0, 0.25, 0.5)]
Q5 = [3.0 * 10 ** e for e in (-0.5, -0.25, 0.0, 0.25, 0.5)]
G3, Q3 = G5[1:4], Q5[1:4]
BASE = dict(LN=1.0, sAF=1.0, sAS=1.0, sFS=1.0, fm=0.4, pat='D', sig=1, t86=1.0)


def jobs():
    J = []
    for pF in G5:                                   # P1
        for q in Q5:
            J.append(('P1', dict(BASE, pF=pF, q=q)))
    rng = np.random.default_rng(2611)               # C: free-portal control at matched (pF, q), one triple each
    trip = rng.uniform(0.8, 1.2, size=(9, 3))
    i = 0
    for pF in G3:
        for q in Q3:
            tr = trip[i]; i += 1
            J.append(('C', dict(BASE, pF=pF, q=q, sAF=float(tr[0]), sAS=float(tr[1]), sFS=float(tr[2]))))
    DIAG = [(G5[1], Q5[1]), (G5[2], Q5[2]), (G5[3], Q5[3])]
    for pF, q in DIAG:                              # P2: b86 grid
        for t in (0.7, 1.4):
            J.append(('P2', dict(BASE, pF=pF, q=q, t86=t)))
    for pF, q in DIAG:                              # P3: lambda_N
        for ln in (0.3, 3.0):
            J.append(('P3', dict(BASE, pF=pF, q=q, LN=ln)))
    for pF, q in DIAG:                              # P4: Majorana 0.5D
        J.append(('P4', dict(BASE, pF=pF, q=q, fm=0.5)))
    for pF, q in DIAG:                              # P5: sig = -1
        J.append(('P5', dict(BASE, pF=pF, q=q, sig=-1)))
    return J


if __name__ == '__main__':
    R = Q.E.make_HR('191')
    fn = OUT / f'run_w{k}.jsonl'
    done = set()
    if fn.exists():
        for l in open(fn):
            done.add(json.loads(l)['job'])
    JJ = jobs()
    log('hash', HASH, 'jobs', len(JJ), 'worker', k, m, 'done', len(done))
    for ji, (stg, pt) in enumerate(JJ):
        if ji % m != k or ji in done:
            continue
        try:
            res = Q.solve_point(R, pt)
        except Exception as e:                       # noqa
            res = dict(pt=pt, fail='exception:' + repr(e)[:120])
        res.update(job=ji, stage=stg, hash=HASH)
        with open(fn, 'a') as f:
            f.write(json.dumps(Q.clean(res)) + '\n')
        log(f'job {ji} {stg} pF {pt["pF"]:.4g} q {pt["q"]:.4g} LN {pt["LN"]} fm {pt["fm"]} sig {pt["sig"]} t {pt["t86"]} '
            f's=({pt["sAF"]:.3f},{pt["sAS"]:.3f},{pt["sFS"]:.3f}) fail {res.get("fail")} b84 {res.get("b84")} '
            f'S3 {res.get("S3")} ORDER {(res.get("ORDER") or {}).get("ok")} band {res.get("band")} '
            f'MWR {res.get("MWR")} Mh {res.get("Mh")} C123 {res.get("C123")} all {res.get("all")} sec {res.get("sec")}')
