"""Referee A, check for S3: are the engine's beta functions holomorphic in the couplings, as the arc needs?
No flow is run. W1's engine (content A) is loaded read-only and its beta functions are evaluated at one real point
and at nearby complex points. A holomorphic function F satisfies F(z + i e) = F(z) + i e F'(z) + O(e^2), with F'
from a real finite difference. Tested: the quartic beta function (W1.beta_c) in the quartics, in the gauge couplings
and in the Yukawa couplings; the gauge and Yukawa beta functions (W1.beta_gy -> betacore.yukawa_beta_matrices).
Run with the codex python, PYTHONPATH = scripts/_deps.
"""
import sys, math, pathlib
sys.dont_write_bytecode = True
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
W1DIR = HERE.parents[2] / 'gauge_loop_so77_2026-11-05' / 'w1'
sys.path.insert(0, str(W1DIR)); sys.path.insert(0, str(W1DIR.parent / 'phase0'))
from w1_rg import W1                              # noqa: E402

w = W1()
rng = np.random.default_rng(3)
g = {'4': 0.55, 'L': 0.56, 'R': 0.56}
fam = [{'f': 0.3, 'y': 0.0}, {'f': 0.4, 'y': 0.0}, {'f': 0.5, 'y': 0.46}]
c = 0.1 * rng.normal(size=w.K)
e = 1e-4


def test(name, F, shift_real, shift_imag):
    f0 = F(0.0); fp = (F(shift_real(+e)) - F(shift_real(-e))) / (2 * e) if False else None
    return None


def as_vec_gy(g_, fam_):
    dg, dfam, res = w.beta_gy(g_, fam_)
    return np.array([dg['4'], dg['L'], dg['R']] + [d[s] for d in dfam for s in ('f', 'y')]), res


def cr_defect(F):
    """Cauchy-Riemann test along one complex direction: for a holomorphic F,
    F(e) - F(-e) = [F(i e) - F(-i e)]/i up to O(e^3)."""
    a = np.asarray(F(e)) - np.asarray(F(-e))
    b = (np.asarray(F(1j * e)) - np.asarray(F(-1j * e))) / 1j
    return float(np.abs(a - b).max() / max(np.abs(a).max(), 1e-300))


cc = c.astype(complex)


def report(label, F):
    try:
        print(f'   {label}: {cr_defect(F):.1e}')
    except Exception as ex:                                  # noqa: BLE001
        print(f'   {label}: raises {type(ex).__name__}: {str(ex)[:90]}')


print('1. quartic beta function W1.beta_c(c, g, fam) with complex quartics: Cauchy-Riemann defect')
print('   (0 = holomorphic; order one = not holomorphic)')
d = rng.normal(size=w.K)
report('in the quartics        ', lambda z: w.beta_c(cc + z * d, g, fam))
report('in the gauge couplings ', lambda z: w.beta_c(cc, {k: v * (1 + z) for k, v in g.items()}, fam))
report('in the Yukawa couplings', lambda z: w.beta_c(cc, g, [{s_: v * (1 + z) for s_, v in cp.items()} for cp in fam]))
print('   [W1.beta_c and GLS.beta_c build gam = np.zeros(...), a real array, and assign into it; glw_lib.FastBeta, which')
print('    the draft uses, has no such assignment and no conjugation (read, not run).]')

print('2. gauge and Yukawa beta functions W1.beta_gy(g, fam) (betacore.yukawa_beta_matrices)')
report('in the gauge couplings ', lambda z: as_vec_gy({k: v * (1 + z) for k, v in g.items()}, fam)[0])
Fy = lambda z: as_vec_gy(g, [{s_: v * (1 + z) for s_, v in cp.items()} for cp in fam])
report('in the Yukawa couplings', lambda z: Fy(z)[0])
try:
    r, res = Fy(1j * e); r0, res0 = Fy(0.0)
    num = (Fy(e)[0] - Fy(-e)[0]) / (2 * e)
    print(f'   Yukawa betas at the point y (1 + i e), e = {e}: max |Im| = {np.abs(np.imag(np.asarray(r[3:], complex))).max():.1e}; '
          f'the holomorphic continuation has {np.abs(e * num[3:]).max():.1e}')
    print(f'   Yukawa projection residual: {res0:.1e} at the real point, {res:.1e} at the complex point')
except Exception as ex:                                      # noqa: BLE001
    print(f'   evaluation at a complex point raises {type(ex).__name__}: {str(ex)[:120]}')
