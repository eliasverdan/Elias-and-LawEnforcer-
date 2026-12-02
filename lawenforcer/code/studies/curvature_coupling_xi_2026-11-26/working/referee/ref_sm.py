"""Referee XI, check C: spot re-runs of the SM-side requirement with Check IH's ih_sm_lib (read-only), and a
sensitivity of H_max to the matching/profile choices the note did not vary (M_t, alpha_s, way (i) vs (ii))."""
import math, os, pathlib, sys, time
sys.dont_write_bytecode = True
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
NOTES = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(NOTES / 'inflation_higgs_ih_2026-11-24' / 'working'))
import ih_common as IC   # noqa: E402
import ih_sm_lib as SL   # noqa: E402
from scipy.optimize import brentq   # noqa: E402
t0 = time.time()
H_K1 = IC.H_K1


def hmax(xi, Mh, way='ii', Mt=None, als=None):
    p = SL.Profile(1.0, xi, way, Mt=IC.MT0 if Mt is None else Mt, als=IC.ALS0 if als is None else als, Mh=Mh)
    sc = SL.H_scan(p, 1.0, True, 180)
    h = sc['H_max'] if sc['H_max'] else (1e12 if 'H_max above grid' in sc['flags'] else 1e7)
    return h, sc['flags']


def pr(s):
    print(f'[{time.time() - t0:5.0f} s] {s}', flush=True)


print('MT0', IC.MT0, 'ALS0', IC.ALS0, 'H_K1', H_K1)
for xi, Mh in ((-0.0132, 125.347), (-0.03976, 125.347), (-0.0897, 125.347), (-0.0099, 125.347), (-0.0897, 125.74)):
    h, fl = hmax(xi, Mh)
    pr(f'xi {xi:+.5f} M_h {Mh}: H_max/H_K1 {h / H_K1:.4f} {fl}')
# xi_req at 125.347 re-derived with a coarser bracket
f = lambda x: math.log(hmax(x, 125.347)[0] / H_K1)
pr(f'xi_req(125.347) = {brentq(f, -0.03, 0.0, xtol=2e-5):+.5f} (note -0.0132)')
