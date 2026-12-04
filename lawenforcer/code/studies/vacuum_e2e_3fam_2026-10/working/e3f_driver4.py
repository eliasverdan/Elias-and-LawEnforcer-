"""E3F driver 4 (E3F_FROZEN.txt N9): P-H's N2 band edges by direct flows, in the engine slots that e3f_driver3 leaves free
after its kappa_ref-only flows. Two engine processes (6 BLAS threads each): P-H at kappa 1.0085, 1.0105 and at 1.0645,
1.0665 (n_RK4 = 2); then the ray criteria on each direct flow (e3f_bands.py --direct), with the interpolated values
alongside.
Usage: python e3f_driver4.py <run_id>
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
JS = HERE / f'e3f_driver4_run{RUN}.json'
OUT = dict(argv=sys.argv[1:], steps=[])
ENV = dict(os.environ, OPENBLAS_NUM_THREADS='6', OMP_NUM_THREADS='6')
JOBS = [('P-H', '1.0085,1.0105', 2), ('P-H', '1.0645,1.0665', 2)]


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


def dump():
    JS.write_text(json.dumps(OUT, indent=1), encoding='utf-8')


def next_run(prefix):
    ks = [int(p.stem.split('run')[1].split('_')[0]) for p in HERE.glob(prefix + '*_output.txt')
          if p.stem.split('run')[1].split('_')[0].isdigit()]
    return max(ks, default=0) + 1


log("waiting for e3f_driver3's last kappa_ref-only flow (A(0.296875))")
while True:
    txt = (HERE / 'e3f_driver3_run1_output.txt').read_text(encoding='utf-8', errors='replace')
    if 'A(0.296875) 1.07 2 -> ' in txt:
        break
    time.sleep(15)
procs = []
for nm, ks, ns in JOBS:
    nr = next_run('e3f_engine_n2_run')
    out = f'e3f_engine_n2_run{nr}_output.txt'
    f = open(HERE / out, 'w', encoding='utf-8')
    p = subprocess.Popen([PY, 'e3f_engine.py', 'n2', str(nr), nm, ks, str(ns)], stdout=f, stderr=subprocess.STDOUT,
                         cwd=str(HERE), env=ENV)
    procs.append((p, f, nm, ks, out))
    log(f'started n2 run {nr}: {nm} {ks}')
    time.sleep(20)
for p, f, nm, ks, out in procs:
    p.wait()
    f.close()
    OUT['steps'].append(dict(args=['e3f_engine.py', 'n2', nm, ks], out=out, exit=p.returncode, t=round(time.time() - T0)))
    dump()
    log(f'e3f_engine.py n2 {nm} {ks} -> {out} (exit {p.returncode})')
br = next_run('e3f_bands_N2_R_direct_run')
out = f'e3f_bands_N2_R_direct_run{br}_output.txt'
with open(HERE / out, 'w', encoding='utf-8') as f:
    rc = subprocess.run([PY, 'e3f_bands.py', str(br), 'N2', 'R', 'P-H', '--direct=1.0085,1.0105,1.0645,1.0665'],
                        stdout=f, stderr=subprocess.STDOUT, cwd=str(HERE)).returncode
OUT['steps'].append(dict(args=['e3f_bands.py', 'direct'], out=out, exit=rc, t=round(time.time() - T0)))
log(f'e3f_bands.py {br} N2 R P-H --direct -> {out} (exit {rc})')
log('done')
dump()
