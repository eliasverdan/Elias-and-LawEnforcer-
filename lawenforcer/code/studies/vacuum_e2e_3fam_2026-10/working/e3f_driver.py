"""E3F driver (E3F_FROZEN.txt N3): one engine process at a time.

N4       The numpy 2.5.3 equivalence check (e3f_np_check.py).
Phase A  Q3's path-A bisection: s between s_lo (RC(1.07) fails in N1) and s_hi (it holds), to |ds| <= 0.02; each new
         s is a new texture A(s): engine n1 (Q1a, Q1b, Q1d) and its N1 ray band at R.
Phase B  The N2 flows: P-U (n_RK4 = 4 at 1.07, then the seven kappa), B(0), T2(0) (seven kappa), then kappa_ref-only
         flows (n_RK4 = 2) for the other record-class textures and the bisection points.
Phase C  Q1i (after P-U's flows), the N2 ray bands of P-H, P-U, B(0), T2(0), and the kappa_ref-only N2 bands.
Phase D  The N2 multi-starts (3 workers).
Usage: python e3f_driver.py <run_id> <s_lo> <s_hi>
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
T0 = time.time()
JS = HERE / f'e3f_driver_run{RUN}.json'
OUT = dict(argv=sys.argv[1:], steps=[], bisection=[])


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


log('waiting for e3f_engine_n2_run2 (P-H) and e3f_bands_N1_R_run6')
while not (done('e3f_engine_n2_run2_output.txt') and done('e3f_bands_N1_R_run6_output.txt')):
    time.sleep(30)
# ---------------- N4: the numpy 2.5.3 equivalence check (before any new engine job)
nc = next_run('e3f_np_check_run')
run(['e3f_np_check.py', str(nc)], f'e3f_np_check_run{nc}_output.txt')
# ---------------- Phase A
s_lo, s_hi = S_LO, S_HI
names = []
while s_hi - s_lo > 0.02 + 1e-12:
    s = round((s_lo + s_hi)/2, 6)
    name = f'A({s:g})'
    er = next_run('e3f_engine_n1_run')
    run(['e3f_engine.py', 'n1', str(er), name], f'e3f_engine_n1_run{er}_output.txt')
    br = next_run('e3f_bands_N1_R_run')
    run(['e3f_bands.py', str(br), 'N1', 'R', name], f'e3f_bands_N1_R_run{br}_output.txt')
    d = json.loads((HERE / f'e3f_bands_N1_R_run{br}.json').read_text(encoding='utf-8'))
    rec = d['textures'][name]
    rc = bool(rec['RC_at_kref'])
    OUT['bisection'].append(dict(s=s, name=name, rho_M=rec['family']['rho_M'], c=rec['family']['c'], RC_kref=rc,
                                 ray_band=rec['ray_band'], engine_run=er, bands_run=br))
    dump()
    log(f'bisection: s = {s} ({name}) rho_M {rec["family"]["rho_M"]:.4f} c {rec["family"]["c"]:.4f}: RC(1.07) {rc}; '
        f'ray band {rec["ray_band"]}')
    names.append(name)
    if rc:
        s_hi = s
    else:
        s_lo = s
OUT['bracket'] = [s_lo, s_hi]
dump()
log(f'path-A bracket on RC(1.07): ({s_lo}, {s_hi}]')
# ---------------- Phase B (and Q1i after P-U)
K7 = '0.99,1.03,1.07,1.11,1.15,1.05,1.09'
jobs = [('P-U', '1.07', 4), ('P-U', K7, 2), ('Q1i', None, None), ('B(0)', K7, 2), ('T2(0)', K7, 2)]
kref = ['A(0.1)', 'A(0.25)', 'A(0.5)', 'A(1)', 'B(0.5)', 'T2(0.023)'] + names
jobs += [(nm, '1.07', 2) for nm in kref]
for nm, ks, ns in jobs:
    if nm == 'Q1i':
        qr = next_run('e3f_q1_n2_run')
        run(['e3f_q1.py', str(qr), 'n2'], f'e3f_q1_n2_run{qr}_output.txt')
        continue
    nr = next_run('e3f_engine_n2_run')
    run(['e3f_engine.py', 'n2', str(nr), nm, ks, str(ns)], f'e3f_engine_n2_run{nr}_output.txt')
# ---------------- Phase C
b1 = next_run('e3f_bands_N2_R_run')
run(['e3f_bands.py', str(b1), 'N2', 'R', 'P-H', 'P-U', 'B(0)', 'T2(0)'], f'e3f_bands_N2_R_run{b1}_output.txt')
b2 = next_run('e3f_bands_N2_R_kref_run')
run(['e3f_bands.py', str(b2), 'N2', 'R'] + kref + ['--kref-only'], f'e3f_bands_N2_R_kref_run{b2}_output.txt')
# ---------------- Phase D
mr = next_run('e3f_multistart_run')
run(['e3f_multistart.py', str(mr), '3', f'e3f_bands_N2_R_run{b1}.json', f'e3f_bands_N2_R_kref_run{b2}.json'],
    f'e3f_multistart_run{mr}_output.txt')
log('done')
dump()
