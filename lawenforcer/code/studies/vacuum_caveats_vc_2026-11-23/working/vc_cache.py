"""Check VC: builds the cached Hessian bilinears G_ab of vc_common.Sub for the given scales (machinery only; no
potential is evaluated). Needs VC_CACHE set.

Usage: py -3.11 vc_cache.py <x> [<x> ...]    Output: stdout; the cache files in $VC_CACHE.
"""
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
t0 = time.time()
import vc_common as VC   # noqa: E402

assert VC.CACHE is not None, 'set VC_CACHE'
for a in sys.argv[1:]:
    VC.Sub(float(a), log=lambda m: print(f'[{time.time() - t0:6.0f} s] {m}', flush=True))
VC.EN.restore_setting()
print(f'done {time.time() - t0:.0f} s', flush=True)
