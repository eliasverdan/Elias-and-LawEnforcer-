"""E3F driver 3 (E3F_FROZEN.txt N8): the rest of driver 2's queue with two engine processes at a time (6 BLAS threads
each), the same jobs and order of dependencies.

  1. wait for P-U's n_RK4 = 4 flow at 1.07 (driver 2's running job, e3f_engine_n2_run3);
  2. engine jobs, two at a time: P-U's seven-kappa flow, then the kappa_ref-only flows (n_RK4 = 2 at 1.07) of B(0),
     T2(0), A(0.1), A(0.25), A(0.5), A(1), B(0.5), T2(0.023) and the path-A bisection textures;
  3. Q1i (after P-U's flows); the N2 ray bands of P-H and P-U and the kappa_ref-only N2 bands; the N2 multi-starts;
  4. Phase E: the full N2 flows of B(0) and T2(0) (in parallel), their bands and multi-starts.
Usage: python e3f_driver3.py <run_id>
"""
import os
import sys
import json
import time
import pathlib
import subprocess
HERE = pathlib.Path(__file__).resolve().parent
PY = sys.executable
RUN = sys.argv[1]
T0 = time.time()
JS = HERE / f'e3f_driver3_run{RUN}.json'
OUT = dict(argv=sys.argv[1:], steps=[])
BIS = ['A(0.375)', 'A(0.3125)', 'A(0.28125)', 'A(0.296875)']
K7 = '0.99,1.03,1.07,1.11,1.15,1.05,1.09'
K6 = '0.99,1.03,1.11,1.15,1.05,1.09'
ENV = dict(os.environ, OPENBLAS_NUM_THREADS='6', OMP_NUM_THREADS='6')


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


def dump():
    JS.write_text(json.dumps(OUT, indent=1), encoding='utf-8')


def done(fname):
    p = HERE / fname
    if not p.exists():
        return False
    lines = p.read_text(encoding='utf-8', errors='replace').strip().splitlines()
    return bool(lines) and lines[-1].startswith('done')


def next_run(prefix):
    ks = [int(p.stem.split('run')[1].split('_')[0]) for p in HERE.glob(prefix + '*_output.txt')
          if p.stem.split('run')[1].split('_')[0].isdigit()]
    return max(ks, default=0) + 1


def run(args, out, env=None):
    with open(HERE / out, 'w', encoding='utf-8') as f:
        rc = subprocess.run([PY] + args, stdout=f, stderr=subprocess.STDOUT, cwd=str(HERE), env=env).returncode
    OUT['steps'].append(dict(args=args, out=out, exit=rc, t=round(time.time() - T0)))
    dump()
    log(f'{" ".join(args)} -> {out} (exit {rc})')
    return rc


def run_parallel(jobs, slots=2):
    """jobs: list of (texture, kappas, nstep). Two engine subprocesses at a time."""
    pending = list(jobs)
    running = []
    while pending or running:
        while pending and len(running) < slots:
            nm, ks, ns = pending.pop(0)
            nr = next_run('e3f_engine_n2_run')
            out = f'e3f_engine_n2_run{nr}_output.txt'
            f = open(HERE / out, 'w', encoding='utf-8')
            p = subprocess.Popen([PY, 'e3f_engine.py', 'n2', str(nr), nm, ks, str(ns)], stdout=f, stderr=subprocess.STDOUT,
                                 cwd=str(HERE), env=ENV)
            running.append((p, f, nm, ks, ns, out))
            log(f'started n2 run {nr}: {nm} {ks} n_RK4={ns}')
            time.sleep(20)                      # stagger the two processes' memory peaks
        for item in list(running):
            p, f, nm, ks, ns, out = item
            if p.poll() is not None:
                f.close()
                running.remove(item)
                OUT['steps'].append(dict(args=['e3f_engine.py', 'n2', nm, ks, ns], out=out, exit=p.returncode,
                                         t=round(time.time() - T0)))
                dump()
                log(f'e3f_engine.py n2 {nm} {ks} {ns} -> {out} (exit {p.returncode})')
        time.sleep(10)


log('waiting for e3f_engine_n2_run3 (P-U, n_RK4 = 4)')
while not done('e3f_engine_n2_run3_output.txt'):
    time.sleep(20)
kref = ['B(0)', 'T2(0)', 'A(0.1)', 'A(0.25)', 'A(0.5)', 'A(1)', 'B(0.5)', 'T2(0.023)'] + BIS
run_parallel([('P-U', K7, 2)] + [(nm, '1.07', 2) for nm in kref])
qr = next_run('e3f_q1_n2_run')
run(['e3f_q1.py', str(qr), 'n2'], f'e3f_q1_n2_run{qr}_output.txt')
b1 = next_run('e3f_bands_N2_R_run')
run(['e3f_bands.py', str(b1), 'N2', 'R', 'P-H', 'P-U'], f'e3f_bands_N2_R_run{b1}_output.txt')
b2 = next_run('e3f_bands_N2_R_kref_run')
run(['e3f_bands.py', str(b2), 'N2', 'R'] + kref + ['--kref-only'], f'e3f_bands_N2_R_kref_run{b2}_output.txt')
mr = next_run('e3f_multistart_run')
run(['e3f_multistart.py', str(mr), '3', f'e3f_bands_N2_R_run{b1}.json', f'e3f_bands_N2_R_kref_run{b2}.json'],
    f'e3f_multistart_run{mr}_output.txt')
run_parallel([('B(0)', K6, 2), ('T2(0)', K6, 2)])
b3 = next_run('e3f_bands_N2_R_run')
run(['e3f_bands.py', str(b3), 'N2', 'R', 'B(0)', 'T2(0)'], f'e3f_bands_N2_R_run{b3}_output.txt')
mr = next_run('e3f_multistart_run')
run(['e3f_multistart.py', str(mr), '3', f'e3f_bands_N2_R_run{b3}.json'], f'e3f_multistart_run{mr}_output.txt')
log('done')
dump()
