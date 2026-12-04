"""Referee of Scoping HSL: shared set-up. Read-only import of Check VC's vc_common (the engine: V_F and its gradient on X).
G is read (never written) from HSL's ../cache by a loader that ignores the bitwise key (BLAS-thread differences).
Everything else (curvature term, Hessians, onsets, integrator, noise, classification) is the referee's own code."""
import os, sys, pathlib, time, math, json
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
HSL = HERE.parent
NOTES = HSL.parent
os.environ.pop('VC_CACHE', None)            # never let vc_common write a cache anywhere
sys.path.insert(0, str(NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working'))
T0 = time.time()
import numpy as np
import vc_common as VC


def log(m):
    print(f'[{time.time() - T0:7.1f} s] {m}', flush=True)


def _load_G(self, lg):
    fs = sorted((HSL / 'cache').glob(f'G_x{self.x:g}_*.npy'))
    assert len(fs) == 1, fs
    lg(f'G read from {fs[0].name}')
    return np.load(fs[0])


VC.Sub._hessian_bilinears = _load_G
DIM = VC.DIM
K64 = 1.0 / (64 * math.pi ** 2)
E_ODD = np.zeros(DIM); E_ODD[0] = 1 / math.sqrt(2); E_ODD[1] = -1 / math.sqrt(2)
E_EVEN = np.zeros(DIM); E_EVEN[0] = E_EVEN[1] = 1 / math.sqrt(2)


def setup(x):
    P = VC.Sub(x, log=log)
    tun = P.retune_joint('F')
    log(f'x = {x}: s {tun["s"]:.8f} sL {tun["sL"]:+.1e} mt2 {P.mt2:+.10f} grad {tun["grad"]:.1e}')
    return P, tun


def VR(P, xt, xd):
    """V_F + (R/2) [xi_t (y0^2 + y1^2) + xi_d |d|^2]  (referee's own curvature term)."""
    w = np.full(DIM, float(xd)); w[:2] = float(xt)

    def f(y, R):
        v, g = P.V_and_grad(y, 'F')
        return v + 0.5 * R * float(w @ (y * y)), g + R * w * y
    return f


def curv2(Vfun, y, e, h):
    """energy second difference along unit vector e (no gradients)."""
    return (Vfun(y + h * e) - 2 * Vfun(y) + Vfun(y - h * e)) / (h * h)


def jdump(fn, obj):
    def cv(o):
        if isinstance(o, np.ndarray): return o.tolist()
        if isinstance(o, (np.floating,)): return float(o)
        if isinstance(o, (np.integer,)): return int(o)
        if isinstance(o, (np.bool_,)): return bool(o)
        return str(o)
    (HERE / fn).write_text(json.dumps(obj, indent=1, default=cv), encoding='utf-8', newline='\n')
