"""Scoping SYM, engineering probe (pre-protocol): wall time of VC's Sub.V_and_grad at x = 1, F, the sparsity of the
Hessian bilinears G, and the content class's parity attribute (existence only). Prints no Q1-Q3 quantity.
Read-only import of Check VC's vc_common."""
import sys, time, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
VCW = HERE.parent / 'vacuum_caveats_vc_2026-11-23' / 'working'
sys.path.insert(0, str(VCW))
t0 = time.time()
import numpy as np
import vc_common as VC
print(f'import {time.time() - t0:.1f} s', flush=True)
P = VC.Sub(1.0, log=print)
print('content class', type(VC.C).__name__, 'has parity', hasattr(VC.C, 'parity'), 'n', VC.N,
      'fields', getattr(VC.C, 'fields', None), flush=True)
print('families', len(P.fam), 'G nonzero fraction', float(np.mean(np.abs(P.G) > 0)), flush=True)
rng = np.random.default_rng(1)
y = rng.normal(size=VC.DIM)
t = time.time()
for _ in range(10):
    P.V_and_grad(y, 'F')
print(f'V_and_grad F: {(time.time() - t) / 10 * 1e3:.1f} ms', flush=True)
t = time.time()
for _ in range(10):
    P.V(y, 'F')
print(f'V F: {(time.time() - t) / 10 * 1e3:.1f} ms', flush=True)
