"""Scoping LGV: engine access (read-only). Imports Check VC's vc_common; G read from HSL's cache (read-only, key ignored
as HSL's referee and SMR did). Nothing is written outside this folder."""
import os, sys, pathlib, time, math
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parent
os.environ.pop('VC_CACHE', None)
sys.path.insert(0, str(NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working'))
T0 = time.time()
import numpy as np
import vc_common as VC
HSLC = NOTES / 'history_selection_hsl_2026-12-02' / 'cache'


def log(m):
    print(f'[{time.time() - T0:7.1f} s] {m}', flush=True)


def _load_G(self, lg):
    fs = sorted(HSLC.glob(f'G_x{self.x:g}_*.npy'))
    assert len(fs) == 1, fs
    lg(f'G read (read-only) from HSL cache {fs[0].name}')
    return np.load(fs[0])


VC.Sub._hessian_bilinears = _load_G
DIM = VC.DIM


def setup(x):
    P = VC.Sub(x, log=log)
    tun = P.retune_joint('F')
    log(f'x = {x}: s {tun["s"]:.8f} sL {tun["sL"]:+.1e} mt2 {P.mt2:+.10f} grad {tun["grad"]:.1e}')
    return P, tun
