"""Scoping XI, SM side: H_max(M_h, xi_eff) at x = 1 with Check IH's ih_sm_lib (read-only, unchanged), the same way-(ii)
profiles the rider INF used (inf_sm.prof_mh), extended to xi_eff >= -0.03 and to positive values; and xi_req(M_h), the
xi_eff(m_R) at which H_max = H_K1.
Usage: py -3.11 -u xi_sm.py   -> out/xi_sm.json"""
import json, math, os, pathlib, sys, time
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
IHW = NOTES / 'inflation_higgs_ih_2026-11-24' / 'working'
sys.path.insert(0, str(IHW))
t0 = time.time()
import ih_common as IC   # noqa: E402 (read-only)
import ih_sm_lib as SL   # noqa: E402 (read-only)
from scipy.optimize import brentq   # noqa: E402
H_K1 = IC.H_K1
OUT = HERE / 'out'; OUT.mkdir(exist_ok=True)
fn = OUT / 'xi_sm.json'


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def hmax(prof, kmu2=1.0, N=60):
    sc = SL.H_scan(prof, kmu2, True, 3 * N)
    h = sc['H_max'] if sc['H_max'] else (1e12 if 'H_max above grid' in sc['flags'] else 1e7)
    return h, sc


def prof(xi, Mh, x=1.0, Mt=IC.MT0, als=IC.ALS0):
    return SL.Profile(x, xi, 'ii', Mt=Mt, als=als, Mh=Mh)


out = dict(H_K1=H_K1, note='way-(ii) profiles at central M_t, alpha_s; xi fixed at x m_R (x = 1), one-loop xi running below')
# control: the rider's grid point xi -0.042, M_h 125.4 -> 0.72 H_K1
h, _ = hmax(prof(-0.042, 125.4))
out['control'] = dict(xi=-0.042, Mh=125.4, ratio=h / H_K1, rider=0.72)
log(f'control: {h / H_K1:.4f} (rider 0.72)')
IC.save(fn, out)
MHS = (125.035, 125.20, 125.347, 125.50, 125.60)
XIS = (-0.05, -0.04, -0.03, -0.02, -0.015, -0.01, -0.005, 0.0, 0.005, 0.01, 0.02, 0.03, 0.05, 0.08)
out['grid'] = {}
for Mh in MHS:
    for xi in XIS:
        h, sc = hmax(prof(xi, Mh))
        out['grid'][f'{Mh:g}|{xi:g}'] = dict(H_max=h, ratio=h / H_K1, flags=sc['flags'])
        log(f'M_h {Mh} xi {xi:+.3f}: H_max {h:.4e} ({h / H_K1:.3f} H_K1) {sc["flags"]}')
        IC.save(fn, out)
out['xi_req'] = {}
for Mh in MHS:
    f = lambda xi: math.log(hmax(prof(xi, Mh))[0] / H_K1)
    try:
        lo, hi = -0.08, 0.08
        flo, fhi = f(lo), f(hi)
        r = brentq(f, lo, hi, xtol=2e-5) if flo * fhi < 0 else None
    except Exception as e:   # noqa: BLE001
        r = f'error {e}'
    out['xi_req'][f'{Mh:g}'] = r
    log(f'xi_req at M_h {Mh}: {r}')
    IC.save(fn, out)
out['sec'] = round(time.time() - t0, 1)
IC.save(fn, out)
log('done')
