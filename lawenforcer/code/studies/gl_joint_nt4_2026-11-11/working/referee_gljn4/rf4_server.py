"""Referee of Test GL-JN4: engine worker (machinery only). Same design as the GL-JN3 referee's rf3_server.py: loads
GL-HE's engine once (read-only import, no bytecode) and runs job files jobs/<name>_<worker>.py one after the other.
Outputs go to out/<name>_<worker>_run<N>_output.txt, never overwritten.
Nothing outside N/gl_joint_nt4_2026-11-11/working/referee_gljn4/ is written.

Usage: python -B rf4_server.py <worker>     (worker = r0 or r1)"""
import sys, os, time, json, pathlib, traceback, hashlib
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_k, '1')
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent          # N/gl_joint_nt4_2026-11-11/working/referee_gljn4
J4 = HERE.parents[1]
NOTES = HERE.parents[2]
GLMF = NOTES / 'gl_mechanisms_2026-11-06'
J1 = NOTES / 'gl_joint_nt_2026-11-10'
J2 = NOTES / 'gl_joint_nt2_2026-11-11'
J3 = NOTES / 'gl_joint_nt3_2026-11-11'
sys.path.insert(0, str(J3 / 'working' / 'referee_gljn3'))
sys.path.insert(0, str(J2 / 'working' / 'referee_gljn2'))
sys.path.insert(0, str(J1 / 'working' / 'referee_gljn'))
sys.path.insert(0, str(GLMF / 'glhe'))
sys.path.insert(0, str(HERE))
WORKER = sys.argv[1]
JOBS = HERE / 'jobs'; OUT = HERE / 'out'
JOBS.mkdir(exist_ok=True); OUT.mkdir(exist_ok=True)


def utc():
    return time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())


class Tee:
    def __init__(self, path, base):
        self.fh = open(path, 'w', encoding='utf-8', newline='\n', buffering=1); self.base = base

    def write(self, s):
        self.base.write(s); self.fh.write(s)

    def flush(self):
        self.base.flush(); self.fh.flush()

    def isatty(self):
        return False


print(f'GL-JN4 referee worker {WORKER} start {utc()} pid {os.getpid()} python {sys.version.split()[0]}', flush=True)
import numpy as np                      # noqa: E402
t0 = time.time()
import glhe_lib as HE                   # noqa: E402  (GL-HE, read-only)
print(f'glhe_lib imported {time.time() - t0:.0f} s; numpy {np.__version__} ({np.__file__})', flush=True)
R = HE.make_HR('191')
print(f'engine loaded {time.time() - t0:.0f} s ({utc()}); K {R.S.K}', flush=True)
(JOBS / f'READY_{WORKER}_{utc().replace(":", "")}').write_text(
    f'{utc()} load {time.time() - t0:.0f} s pid {os.getpid()}\n', encoding='utf-8')
CTX = {}
BASE = sys.stdout


def run_job(f):
    name = f.stem
    n = 1
    while (OUT / f'{name}_run{n}_output.txt').exists():
        n += 1
    code = f.read_bytes()
    sha = hashlib.sha256(code).hexdigest()
    tee = Tee(OUT / f'{name}_run{n}_output.txt', BASE)
    sys.stdout = tee
    t1 = time.time()
    print(f'=== job {name} run {n} worker {WORKER} start {utc()} sha256 {sha}', flush=True)
    ns = dict(R=R, HE=HE, np=np, CTX=CTX, WORKER=WORKER, JOBNAME=name, HERE=HERE, OUT=OUT, RUN=n,
              log=lambda *a: print(time.strftime('%H:%M:%S', time.gmtime()), *a, flush=True), __name__='__rf4_job__')
    try:
        exec(compile(code.decode('utf-8'), str(f), 'exec'), ns)
        ok = True; tb = ''
    except BaseException:
        ok = False; tb = traceback.format_exc()
        print(tb, flush=True)
    print(f'=== job {name} run {n} {"done" if ok else "FAILED"} {utc()} ({time.time() - t1:.0f} s)', flush=True)
    sys.stdout = BASE
    tee.fh.close()
    (JOBS / f'{name}.run{n}.{"done" if ok else "failed"}').write_text(
        json.dumps(dict(job=name, run=n, sha256=sha, ok=ok, utc=utc(), sec=round(time.time() - t1, 1), traceback=tb)),
        encoding='utf-8', newline='\n')


def finished(f):
    return any(JOBS.glob(f.stem + '.run*.done')) or any(JOBS.glob(f.stem + '.run*.failed'))


while True:
    todo = [f for f in sorted(JOBS.glob(f'*_{WORKER}.py')) if not finished(f)]
    if todo:
        run_job(todo[0])
        continue
    if (JOBS / f'STOP_{WORKER}').exists():
        break
    time.sleep(3)
print(f'worker {WORKER} stop {utc()}', flush=True)
