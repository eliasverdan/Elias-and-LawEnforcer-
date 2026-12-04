"""E3F driver 2 (E3F_FROZEN.txt N5, N6): takes over from e3f_driver.py, one engine process at a time.

Phase A' The rest of the path-A bisection (from the bracket (s_lo, s_hi] left by e3f_driver run 2), as e3f_driver.
Phase B' The N2 flows: P-U (n_RK4 = 4 at 1.07, then the seven kappa), Q1i, then kappa_ref-only flows (n_RK4 = 2 at
         1.07) for B(0), T2(0), A(0.1), A(0.25), A(0.5), A(1), B(0.5), T2(0.023) and the path-A bisection points.
Phase C  The N2 ray bands of P-H and P-U (full), and the kappa_ref-only N2 bands of the rest.
Phase D  The N2 multi-starts (3 workers).
Phase E  (after D) The full N2 flows and bands of B(0) and T2(0).
Usage: python e3f_driver2.py <run_id> <s_lo> <s_hi> <bisection names done, ';'-separated>
"""
import sys
import json
import time
import pathlib
import subprocess
HERE = pathlib.Path(__file__).resolve().parent
PY = sys.executable
RUN = sys.argv[1]
S_LO, S_HI = float(sys.argv[2]), float(sys.argv[3])
BIS = [x for x in sys.argv[4].split(';') if x]
T0 = time.time()
JS = HERE / f'e3f_driver2_run{RUN}.json'
OUT = dict(argv=sys.argv[1:], steps=[])


def log(s):
    print(f'{s}  [{round(time.time() - T0)} s]', flush=True)


def dump():
    JS.write_text(json.dumps(OUT, indent=1), encoding='utf-8')


def run(args, out):
    with open(HERE / out, 'w', encoding='utf-8') as f:
        rc = subprocess.run([PY] + args, stdout=f, stderr=subprocess.STDOUT, cwd=str(HERE)).returncode
    OUT['steps'].append(dict(args=args, out=out, exit=rc, t=round(time.time() - T0)))
    dump()
    log(f'{" ".join(args)} -> {out} (exit {rc})')
    return rc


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


OUT['bisection'] = []
s_lo, s_hi = S_LO, S_HI
while s_hi - s_lo > 0.02 + 1e-12:
    s = round((s_lo + s_hi)/2, 6)
    name = f'A({s:g})'
    er = next_run('e3f_engine_n1_run')
    run(['e3f_engine.py', 'n1', str(er), name], f'e3f_engine_n1_run{er}_output.txt')
    br = next_run('e3f_bands_N1_R_run')
    run(['e3f_bands.py', str(br), 'N1', 'R', name], f'e3f_bands_N1_R_run{br}_output.txt')
    rec = json.loads((HERE / f'e3f_bands_N1_R_run{br}.json').read_text(encoding='utf-8'))['textures'][name]
    rc = bool(rec['RC_at_kref'])
    OUT['bisection'].append(dict(s=s, name=name, rho_M=rec['family']['rho_M'], c=rec['family']['c'], RC_kref=rc,
                                 ray_band=rec['ray_band'], engine_run=er, bands_run=br))
    dump()
    log(f'bisection: s = {s} ({name}) rho_M {rec["family"]["rho_M"]:.4f} c {rec["family"]["c"]:.4f}: RC(1.07) {rc}; '
        f'ray band {rec["ray_band"]}')
    BIS.append(name)
    if rc:
        s_hi = s
    else:
        s_lo = s
OUT['bracket'] = [s_lo, s_hi]
dump()
log(f'path-A bracket on RC(1.07): ({s_lo}, {s_hi}]')
K7 = '0.99,1.03,1.07,1.11,1.15,1.05,1.09'
nr = next_run('e3f_engine_n2_run')
run(['e3f_engine.py', 'n2', str(nr), 'P-U', '1.07', '4'], f'e3f_engine_n2_run{nr}_output.txt')
nr = next_run('e3f_engine_n2_run')
run(['e3f_engine.py', 'n2', str(nr), 'P-U', K7, '2'], f'e3f_engine_n2_run{nr}_output.txt')
qr = next_run('e3f_q1_n2_run')
run(['e3f_q1.py', str(qr), 'n2'], f'e3f_q1_n2_run{qr}_output.txt')
kref = ['B(0)', 'T2(0)', 'A(0.1)', 'A(0.25)', 'A(0.5)', 'A(1)', 'B(0.5)', 'T2(0.023)'] + BIS
for nm in kref:
    nr = next_run('e3f_engine_n2_run')
    run(['e3f_engine.py', 'n2', str(nr), nm, '1.07', '2'], f'e3f_engine_n2_run{nr}_output.txt')
b1 = next_run('e3f_bands_N2_R_run')
run(['e3f_bands.py', str(b1), 'N2', 'R', 'P-H', 'P-U'], f'e3f_bands_N2_R_run{b1}_output.txt')
b2 = next_run('e3f_bands_N2_R_kref_run')
run(['e3f_bands.py', str(b2), 'N2', 'R'] + kref + ['--kref-only'], f'e3f_bands_N2_R_kref_run{b2}_output.txt')
mr = next_run('e3f_multistart_run')
run(['e3f_multistart.py', str(mr), '3', f'e3f_bands_N2_R_run{b1}.json', f'e3f_bands_N2_R_kref_run{b2}.json'],
    f'e3f_multistart_run{mr}_output.txt')
# Phase E
K6 = '0.99,1.03,1.11,1.15,1.05,1.09'
for nm in ('B(0)', 'T2(0)'):
    nr = next_run('e3f_engine_n2_run')
    run(['e3f_engine.py', 'n2', str(nr), nm, K6, '2'], f'e3f_engine_n2_run{nr}_output.txt')
b3 = next_run('e3f_bands_N2_R_run')
run(['e3f_bands.py', str(b3), 'N2', 'R', 'B(0)', 'T2(0)'], f'e3f_bands_N2_R_run{b3}_output.txt')
mr = next_run('e3f_multistart_run')
run(['e3f_multistart.py', str(mr), '3', f'e3f_bands_N2_R_run{b3}.json'], f'e3f_multistart_run{mr}_output.txt')
log('done')
dump()
