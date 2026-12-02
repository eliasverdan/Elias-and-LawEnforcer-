"""Run a chain of (TL_POINT, script, args, log) jobs sequentially in this folder. Usage: py -3.11 tl_chain.py <chainfile>
chainfile lines: POINT|script|arg arg|logname   (# comments allowed)."""
import os, sys, subprocess, pathlib, time
HERE = pathlib.Path(__file__).resolve().parent
for line in (HERE / sys.argv[1]).read_text(encoding='utf-8').splitlines():
    line = line.strip()
    if not line or line.startswith('#'):
        continue
    pt, script, args, logn = [q.strip() for q in line.split('|')]
    env = dict(os.environ, TL_POINT=pt, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    t0 = time.time()
    with open(HERE / logn, 'w', encoding='utf-8') as f:
        rc = subprocess.call([sys.executable, '-u', '-B', script] + args.split(), cwd=str(HERE), env=env, stdout=f,
                             stderr=subprocess.STDOUT)
    with open(HERE / f'chain_{sys.argv[1]}.log', 'a', encoding='utf-8') as g:
        g.write(f'{time.strftime("%H:%M:%S")} {pt} {script} {args} -> rc {rc} ({time.time() - t0:.0f} s)\n')
