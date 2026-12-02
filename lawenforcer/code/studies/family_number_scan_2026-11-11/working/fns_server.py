"""Scoping FNS engine worker (machinery only). Adapted from N/gl_joint_nt_2026-11-10/gljn/gljn_server.py.

Loads GL-HE's engine once (glhe_lib.make_HR('191'); read-only import, no bytecode, nothing written outside this
folder) and runs job scripts from working/jobs/ one after the other. A job is jobs/<name>.py, executed with the names
R (engine), HE (glhe_lib), EN (gljn_eng), np, CTX (persists between jobs), HERE, log. Output goes to
out/<name>_run<N>_output.txt (never overwritten). The worker stops when jobs/STOP exists.
Usage: python fns_server.py"""
import sys, os, time, json, pathlib, traceback, hashlib
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_k, '1')
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
GLMF = NOTES / 'gl_mechanisms_2026-11-06'
GLJN = NOTES / 'gl_joint_nt_2026-11-10' / 'gljn'
sys.path.insert(0, str(GLJN))
sys.path.insert(0, str(GLMF / 'glhe'))
sys.path.insert(0, str(HERE))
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


print(f'FNS worker start {utc()} pid {os.getpid()} python {sys.version.split()[0]}', flush=True)
import numpy as np                      # noqa: E402
t0 = time.time()
import glhe_lib as HE                   # noqa: E402  (GL-HE, read-only)
import gljn_eng as EN                   # noqa: E402  (GL-JN, read-only)
print(f'glhe_lib imported {time.time() - t0:.0f} s; numpy {np.__version__}', flush=True)
R = HE.make_HR('191')
print(f'engine loaded {time.time() - t0:.0f} s ({utc()}); K {R.S.K}', flush=True)
(JOBS / 'READY').write_text(f'{utc()} load {time.time() - t0:.0f} s pid {os.getpid()}\n', encoding='utf-8')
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
    print(f'=== job {name} run {n} start {utc()} sha256 {sha}', flush=True)
    ns = dict(R=R, HE=HE, EN=EN, np=np, CTX=CTX, JOBNAME=name, HERE=HERE, OUT=OUT, RUN=n,
              log=lambda *a: print(time.strftime('%H:%M:%S', time.gmtime()), *a, flush=True), __name__='__fns_job__')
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
    todo = [f for f in sorted(JOBS.glob('*.py'))
            if not f.with_suffix('.done').exists() and not f.with_suffix('.failed').exists()]
    if todo:
        run_job(todo[0])
        continue
    if (JOBS / 'STOP').exists():
        break
    time.sleep(3)
print(f'worker stop {utc()}', flush=True)
