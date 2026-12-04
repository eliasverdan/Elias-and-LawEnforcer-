"""Referee PX2: independent check of T1 (heavy states' curved one-loop R-terms).

Own implementation on Check VC's engine (mass matrices only): own field-xi map, own curved CW formulas, and an
ALTERNATIVE heavy set (eigenvectors of the D5 scalar mass matrix with m^2 > thr, i.e. 'massive at D5', instead of the
record's Qs projection). Valley: own L-BFGS-B minimisation (tree valley as PIX/PX2: V_F + (R/2)(1/6)|doublets|^2).
Outputs c(R)/R at small a (Richardson, a = 0.01, 0.02), delta0, dxi(R) = c/R - delta0, and dxi_valley(a; R) at a = 0.5.
Writes only referee_px2/ref_t1_output.json.
"""
import json
import math
import os
import pathlib
import sys
import time

for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '1'
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
PIXD = HERE.parents[1] / 'post_inflation_pix_2026-12-03'
sys.path.insert(0, str(PIXD))
import pix_run2 as P  # noqa: E402
T0 = time.time()


def log(m):
    print(f'[{time.time() - T0:7.1f} s] {m}', flush=True)


P.engine_setup()
VC = P.VC
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

K64 = 1.0 / (64 * math.pi ** 2)
Sb = VC.Sub(1.0, log=log)
Sb.retune_joint('F')
DIM = VC.DIM; N = VC.N
y0 = Sb.y_fv.copy(); yl = Sb.y_light.copy()
wd, Ud = np.linalg.eigh(Sb.doublet_hessian('F'))
L4 = np.zeros((DIM, 4)); L4[2:, :] = Ud[:, :4]
Q = np.linalg.qr(np.column_stack([L4, np.eye(DIM)]))[0][:, 4:DIM]
wA = np.full(DIM, 1 / 6); wA[0] = wA[1] = 0.0
mu2 = Sb.mu2

# own field-xi map: blocks in VC.C.fields order, 2 n_c real components each
xi_f = np.zeros(N); o = 0; blocks = []
for nm, nc in VC.C.fields:
    xi_f[o:o + 2 * nc] = 0.0 if nm in ('R', 'L') else 1 / 6
    blocks.append((nm, nc, o)); o += 2 * nc
assert o == N
log(f'blocks {blocks}; N {N}')

# alternative heavy set: eigenvectors of the D5 scalar mass matrix with m^2 > 1e-6 m_R^2
w5, V5 = np.linalg.eigh(Sb.Ms(y0))
Hs_alt = V5[:, w5 > 1e-6]
log(f'D5 scalar levels: {np.sum(w5 > 1e-6)} massive (> 1e-6), {np.sum(np.abs(w5) <= 1e-6)} ~0, {np.sum(w5 < -1e-6)} negative; '
    f'record Qs has {Sb.Qs.shape[1]}')
U5 = Sb.Uv(y0); wv5, Vv5 = np.linalg.eigh(U5.T @ U5); Hv = Vv5[:, wv5 > 1e-8 * wv5.max()]
Hf = []
for F in Sb.MF(y0):
    wf, Uf = np.linalg.eigh(F @ F.conj().T); Hf.append(Uf[:, wf > 1e-8 * max(wf.max(), 1e-300)])


def F_(m2, c):
    m2 = np.asarray(m2, float); m2 = m2[np.abs(m2) > 1e-30]
    return float(np.sum(m2 * m2 * (np.log(np.abs(m2) / mu2) - c)))


def dVR_own(y, R, Hs):
    Ms = Sb.Ms(y)
    A0 = Hs.T @ Ms @ Hs
    AR = Hs.T @ (Ms + R * np.diag(xi_f - 1 / 6)) @ Hs
    s = F_(np.linalg.eigvalsh(0.5 * (AR + AR.T)), 1.5) - F_(np.linalg.eigvalsh(0.5 * (A0 + A0.T)), 1.5)
    U = Sb.Uv(y); Mv = Hv.T @ (U.T @ U) @ Hv; mv = np.linalg.eigvalsh(0.5 * (Mv + Mv.T))
    v = 3 * F_(mv + R / 12, 5 / 6) + F_(mv + R / 12, 1.5) - F_(mv - R / 6, 1.5) - 3 * F_(mv, 5 / 6)
    f = 0.0
    for Fm, q in zip(Sb.MF(y), Hf):
        A = q.conj().T @ (Fm @ Fm.conj().T) @ q; mf = np.linalg.eigvalsh(0.5 * (A + A.conj().T))
        f += -2 * (F_(mf + R / 12, 1.5) - F_(mf, 1.5))
    return K64 * np.array([s, v, f])


def fR(R):
    def f(y):
        v, g = Sb.V_and_grad(y, 'F')
        return v + 0.5 * R * float(wA @ (y * y)), g + R * wA * y
    return f


def solve(f, a, z):
    def fz(zz):
        v, g = f(y0 + a * yl + Q @ zz)
        return v, Q.T @ g
    r = minimize(fz, z, jac=True, method='L-BFGS-B', options=dict(gtol=1e-12, ftol=1e-16, maxiter=4000))
    return r.x, y0 + a * yl + Q @ r.x


out = dict(small={}, valley={})
for lab, Hs in (('Qs', Sb.Qs), ('alt', Hs_alt)):
    out['small'][lab] = {}
    for R in (-0.01, 0.01, 0.2, 2.4):
        z, yb = solve(fR(R), 0.0, np.zeros(DIM - 4)); b = dVR_own(yb, R, Hs)
        q = []
        for a in (0.01, 0.02):
            _, y = solve(fR(R), a, z); q.append((dVR_own(y, R, Hs) - b) / (0.5 * a * a))
        c = (4 * q[0] - q[1]) / 3
        out['small'][lab][f'{R:g}'] = c.tolist()
        log(f'{lab} small-a R {R:g}: c/R = {c.sum() / R:+.6e} (s {c[0] / R:+.3e}, v {c[1] / R:+.3e}, f {c[2] / R:+.3e})')
    sm = out['small'][lab]
    d0 = (np.array(sm['0.01']) - np.array(sm['-0.01'])) / 0.02
    out['small'][lab]['delta0'] = d0.tolist()
    for R in (0.2, 2.4):
        log(f'{lab}: delta0 {d0.sum():+.6e} (parts {d0}); dxi({R}) = {sum(sm[f"{R:g}"]) / R - d0.sum():+.3e}')
# valley at a = 0.5 (continuation), R = 0.2 and -0.1, record Qs and alt set
d0Q = sum(out['small']['Qs']['delta0'])
for R in (0.2, -0.1):
    z, yb = solve(fR(R), 0.0, np.zeros(DIM - 4))
    bQ = dVR_own(yb, R, Sb.Qs); bA = dVR_own(yb, R, Hs_alt)
    for a in np.linspace(0.05, 0.9, 18):
        z, y = solve(fR(R), a, z)
        if abs(a - 0.5) < 1e-9 or abs(a - 0.9) < 1e-9 or abs(a - 0.3) < 1e-9 or abs(a - 0.1) < 1e-9:
            dq = dVR_own(y, R, Sb.Qs) - bQ; da = dVR_own(y, R, Hs_alt) - bA
            xq = (dq.sum() - 0.5 * R * a * a * d0Q) / (0.5 * R * a * a)
            xa = (da.sum() - 0.5 * R * a * a * sum(out['small']['alt']['delta0'])) / (0.5 * R * a * a)
            out['valley'][f'R{R:g}_a{a:.2f}'] = dict(Qs=dq.tolist(), alt=da.tolist(), dxi_Qs=xq, dxi_alt=xa)
            log(f'valley R {R:g} a {a:.2f}: dxi_valley (Qs) {xq:+.3e}, (alt set) {xa:+.3e}; parts Qs {dq}')
(HERE / 'ref_t1_output.json').write_text(json.dumps(out, indent=1), encoding='utf-8', newline='\n')
log('done')
