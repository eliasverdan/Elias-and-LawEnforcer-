"""HSL set-up only (no results): build Check VC's Sub(x) for x = 1, 0.5, 2 with VC_CACHE -> ./cache so that the
Hessian bilinears G are cached. Pre-freeze, disclosed in HSL_FREEZE_WITNESS.txt. Reads other folders read-only."""
import os, pathlib, sys, time
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
os.environ['VC_CACHE'] = str(HERE / 'cache')
sys.path.insert(0, str(HERE.parent / 'vacuum_caveats_vc_2026-11-23' / 'working'))
t0 = time.time()
import vc_common as VC
print(f'import {time.time()-t0:.0f} s', flush=True)
import hashlib, numpy as np
for x in [float(a) for a in sys.argv[1:]] or [1.0, 2.0, 0.5]:
    c, g, fam = VC.RC.couplings(np.log(x))
    h = hashlib.sha256(np.ascontiguousarray(c).tobytes() + VC.E.tobytes()).hexdigest()[:16]
    print(f'x={x} key G_x{x:g}_{h}.npy exists={ (HERE/"cache"/f"G_x{x:g}_{h}.npy").exists() }', flush=True)
    t1 = time.time(); P = VC.Sub(x); print(f'x={x} Sub built in {time.time()-t1:.0f} s', flush=True)
t1 = time.time(); VC.B.hess(VC.E[:, 0]); print(f'one B.hess {time.time()-t1:.1f} s', flush=True)
