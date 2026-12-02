"""Test GL-JN2 engine worker (machinery only; no physics of its own). A copy of GL-JN's gljn_server.py
(N/gl_joint_nt_2026-11-10/gljn/gljn_server.py, sha256 a08e6c62...cb598) with this test's paths.

Loads GL-HE's engine once (glhe_lib.make_HR('191'); read-only import, no bytecode, nothing written outside gljn2/)
and then runs job scripts from gljn2/jobs/ one after the other. A job is a python file jobs/<name>_<worker>.py; it
is executed with the names R (the engine), HE (glhe_lib), np, CTX (a dict that persists between jobs of this
worker), WORKER, JOBNAME, HERE, RUN, log. Its printed output goes to out/<name>_<worker>_run<N>_output.txt (never
overwritten). On success jobs/<name>_<worker>.done is written (with the job's sha256), on an exception
jobs/<name>_<worker>.failed (with the traceback). The worker stops when jobs/STOP_<worker> exists.
Import path (read-only): GL-HE's folder, GL-JN's gljn/ (gljn_common, gljn_eng, gljn_s2) and GL-JN's referee folder
(ref_lib).

Usage: python gljn2_server.py <worker>     (worker = w0 or w1)"""
import sys, os, time, json, pathlib, traceback, hashlib
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_k, '1')
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
GLMF = NOTES / 'gl_mechanisms_2026-11-06'
J1 = NOTES / 'gl_joint_nt_2026-11-10'
sys.path.insert(0, str(J1 / 'working' / 'referee_gljn'))
sys.path.insert(0, str(J1 / 'gljn'))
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


print(f'GL-JN2 worker {WORKER} start {utc()} pid {os.getpid()} python {sys.version.split()[0]}', flush=True)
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
    ns = dict(R=R, HE=HE, np=np, CTX=CTX, WORKER=WORKER, JOBNAME=name, HERE=HERE, RUN=n,
              log=lambda *a: print(time.strftime('%H:%M:%S', time.gmtime()), *a, flush=True), __name__='__gljn2_job__')
    try:
        exec(compile(code.decode('utf-8'), str(f), 'exec'), ns)
        ok = True; tb = ''
    except BaseException:
        ok = False; tb = traceback.format_exc()
        print(tb, flush=True)
    print(f'=== job {name} run {n} {"done" if ok else "FAILED"} {utc()} ({time.time() - t1:.0f} s)', flush=True)
    sys.stdout = BASE
    tee.fh.close()
    (JOBS / f'{name}.{"done" if ok else "failed"}').write_text(
        json.dumps(dict(job=name, run=n, sha256=sha, ok=ok, utc=utc(), sec=round(time.time() - t1, 1), traceback=tb)),
        encoding='utf-8')


while True:
    todo = [f for f in sorted(JOBS.glob(f'*_{WORKER}.py'))
            if not f.with_suffix('.done').exists() and not f.with_suffix('.failed').exists()]
    if todo:
        run_job(todo[0])
        continue
    if (JOBS / f'STOP_{WORKER}').exists():
        break
    time.sleep(3)
print(f'worker {WORKER} stop {utc()}', flush=True)
