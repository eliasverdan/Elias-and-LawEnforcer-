"""Scoping XI, SM side part 2: M_h,req(xi_eff) (matched M_h at which H_max = H_K1, x = 1, central M_t, alpha_s) for the
xi_eff values the running gives (around -0.09) and for the common-xi(m_R) = 0 value (about -0.010); H_max at the
adopted point's M_h 125.347 GeV for strongly tachyonic xi. Same machinery as xi_sm.py (Check IH's ih_sm_lib,
read-only, unchanged). Output: out/xi_sm2.json"""
import math, os, pathlib, sys, time
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[1]
IHW = NOTES / 'inflation_higgs_ih_2026-11-24' / 'working'
sys.path.insert(0, str(IHW))
t0 = time.time()
import ih_common as IC   # noqa: E402
import ih_sm_lib as SL   # noqa: E402
from scipy.optimize import brentq   # noqa: E402
H_K1 = IC.H_K1
fn = HERE / 'out' / 'xi_sm2.json'


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def hmax(prof, N=60):
    sc = SL.H_scan(prof, 1.0, True, 3 * N)
    h = sc['H_max'] if sc['H_max'] else (1e12 if 'H_max above grid' in sc['flags'] else 1e7)
    return h, sc


def prof(xi, Mh):
    return SL.Profile(1.0, xi, 'ii', Mt=IC.MT0, als=IC.ALS0, Mh=Mh)


def mh_req(xi, lo=124.5, hi=127.0):
    f = lambda m: math.log(hmax(prof(xi, m))[0] / H_K1)
    flo, fhi = f(lo), f(hi)
    return brentq(f, lo, hi, xtol=1e-3) if flo * fhi < 0 else None


out = dict(H_K1=H_K1)
out['H_max_125.347'] = {}
for xi in (-0.07, -0.09, -0.10, -0.12):
    h, sc = hmax(prof(xi, 125.347))
    out['H_max_125.347'][f'{xi:g}'] = dict(H_max=h, ratio=h / H_K1, flags=sc['flags'])
    log(f'M_h 125.347 xi {xi:+.3f}: {h:.4e} ({h / H_K1:.3f} H_K1) {sc["flags"]}')
    IC.save(fn, out)
out['Mh_req'] = {}
for xi in (-0.12, -0.10, -0.09, -0.08, -0.0099, -0.005, 0.0):
    r = mh_req(xi)
    out['Mh_req'][f'{xi:g}'] = r
    log(f'M_h,req at xi {xi:+.4f}: {r}')
    IC.save(fn, out)
out['sec'] = round(time.time() - t0, 1)
IC.save(fn, out)
log('done')
